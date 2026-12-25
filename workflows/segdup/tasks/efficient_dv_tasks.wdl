version 1.0
import "structs.wdl" as Structs
task UGMakeExamples{
  input{
    Array[File] cram_files
    Array[File] cram_index_files
    File interval
    Float total_number_of_shards
    Float overall_calling_regions_length
    Float genome_length
    References references

    # Background sample inputs
    Array[File] background_cram_files
    Array[File] background_cram_index_files

    File? germline_vcf
    File? pangenome_haplotypes
    File? pangenome_haplotypes_index
    Int? haps_height  # Haplotype band size in read rows (excluding reference rows). Controls how many rows in the pileup image are allocated for pangenome haplotype reads. Set to 2 * the number of haplotypes in the pangenome CRAM (e.g., 16 for 8 haplotypes). Omit to use full band.

    Int min_base_quality
    Int min_mapq
    Int min_read_count_snps
    Int min_read_count_hmer_indels
    Int min_read_count_non_hmer_indels
    Float min_fraction_snps
    Float min_fraction_hmer_indels
    Float min_fraction_non_hmer_indels
    Float min_fraction_single_strand_non_snps
    Int? min_hmer_plus_one_candidate
    Int max_reads_per_partition
    Int assembly_min_base_quality
    Int active_areas_min_base_quality = 5
    Boolean prioritize_high_quality_reads = true
    Boolean trim_soft_clips = true
    Boolean make_gvcf
    Float p_error = 0
    Int gq_resolution = 5
    Array[Int]? gq_bins
    Boolean gvcf_disable_blocking = false
    Boolean prioritize_alt_supporting_reads    
    Array[Int] optimal_coverages
    Boolean cap_at_optimal_coverage
    Boolean is_somatic
    Boolean output_realignment = false
    Boolean single_strand_filter = false
    Boolean keep_duplicates = true
    Boolean add_ins_size_channel = true
    # Pileup image encoding: "compact" (lossless UG compact v1, image/encoded_ug_compact_v1) or "raw" (image/encoded).
    # "compact" needs a make_examples image with --image-encoding and a call_variants (ncv) that reads compact images.
    # A caller whose consumer can't read compact images (e.g. training) must set "raw".
    String image_encoding = "compact"
    String? extra_args
    Boolean log_progress = false
    Boolean count_candidates_with_dvtools = false
    Boolean normalize_strand_bias = false
    Array[Float]? strand_bias_normalization_thresholds

    # Pre-calculated median coverage values
    Int median_coverage
    Int background_median_coverage

    String docker
    File monitoring_script
    Float memory
    Int cpu
    Int preemptible_tries
    String cloud_provider
    Boolean no_address = true
  }
  # Estimate output_size that fits candidate generated parameters (assuming constant image size)
  #   More sensitive thresholds (such as used for somatic variant detection) yield more examples (images)
  #   which consume more disk-space, regardless of the input-size.
  Float min_fraction_hmer_indels_trimmed = if (min_fraction_hmer_indels < 0.12) then min_fraction_hmer_indels else 0.12
  Float min_fraction_non_hmer_indels_trimmed = if (min_fraction_non_hmer_indels < 0.12) then min_fraction_non_hmer_indels else 0.12
  Float min_fraction_snps_trimmed  = if (min_fraction_snps < 0.12) then min_fraction_snps else 0.12
  # We calculate the disk_size additivly on the 3 thresholds we have

  # min_fraction_hmer_indels
  Array[Float] min_fraction_hmer_indels_values = [15786, 7659, 3597, 2169, 1266, 879, 627, 487, 381, 306, 283, 243]
  Float min_fraction_hmer_indels_value = min_fraction_hmer_indels_values[
          if (min_fraction_hmer_indels_trimmed*100)-1 < 0
          then 0 else floor(min_fraction_hmer_indels_trimmed*100)-1]/1.5

  # min_fraction_hmer_indels
  Array[Float] min_fraction_snps_values = [9531, 5067, 2358, 1776, 1380, 1134, 948, 817, 708, 672, 650, 626]
  Float min_fraction_snps_value = min_fraction_snps_values[
        if (min_fraction_snps_trimmed*100)-1 < 0
        then 0 else floor(min_fraction_snps_trimmed*100)-1]/1.5

  # min_fraction_hmer_indels
  Array[Float] min_fraction_non_hmer_values = [5244, 2829, 1446, 1074, 798, 624, 483, 392, 314, 251, 217, 182]
  Float min_fraction_non_hmer_value = min_fraction_non_hmer_values[
        if (min_fraction_non_hmer_indels_trimmed*100)-1 < 0
        then 0 else floor(min_fraction_non_hmer_indels_trimmed*100)-1]/1.5

  Float expected_genome_wide_output_size = min_fraction_hmer_indels_value +
                                            min_fraction_snps_value +
                                            min_fraction_non_hmer_value
  Float shard_region_length = overall_calling_regions_length / total_number_of_shards
  Float shard_region_fraction_of_genome = shard_region_length / genome_length
  Int realigned_bam_size = if output_realignment then
                           7 * ceil(size(cram_files, "GB") / total_number_of_shards) else 0
  # Base-pair-resolution gVCF writes one gvcf record per position instead of reference blocks,
  # so the gvcf tfrecords scale with the shard length.
  Float gvcf_disable_blocking_bytes_per_position = 50
  Int gvcf_disable_blocking_size = if (make_gvcf && gvcf_disable_blocking) then
                                ceil(shard_region_length * gvcf_disable_blocking_bytes_per_position / 1000000000) else 0
  Int expected_output_size = ceil(expected_genome_wide_output_size * shard_region_fraction_of_genome + realigned_bam_size + gvcf_disable_blocking_size)
  Int inputs_size =  ceil(size(cram_files, "GB") / total_number_of_shards + size(references.ref_fasta, "GB"))

  Float c_i = 1.3  # inputs safety factor
  Float c_o = 1.3 # outputs safety factor
  Int disk_size = ceil(c_i * inputs_size + c_o * expected_output_size)

  String output_prefix = basename(interval, ".interval_list")
  Boolean defined_background = length(background_cram_files) > 0

  Array[Float] strand_bias_normalization_thresholds_defined = select_first([strand_bias_normalization_thresholds, [0.5,0.5]])
  Array[Int] gq_bins_defined = select_first([gq_bins, []])
  
  parameter_meta {
      cram_files: {
          localization_optional: true
      }
      background_cram_files: {
          localization_optional: true
      }
  }

  command <<<
    set -xeo pipefail

    bash ~{monitoring_script} | tee monitoring.log >&2 &

    if [[ "~{cloud_provider}" != "aws" ]]; then
      gatk --java-options "-Xms2G" PrintReads \
          -I ~{sep=' -I ' cram_files} \
          -O /dev/stdout \
          -L ~{interval} \
          -R ~{references.ref_fasta} |\
      samtools view -C -T ~{references.ref_fasta} -o input.cram --output-fmt-option embed_ref=1 -

      samtools index input.cram -@ ~{cpu}
      input=input.cram
      input_index=input.cram.crai

      background=''
      background_index=''
      if [[ "~{defined_background}" == "true" ]]; then
        gatk --java-options "-Xms2G" PrintReads \
            -I  ~{sep=' -I ' background_cram_files} \
            -O /dev/stdout \
            -L ~{interval} \
            -R ~{references.ref_fasta} |\
        samtools view -C -T ~{references.ref_fasta} -o background.cram --output-fmt-option embed_ref=1 -

        samtools index background.cram -@ ~{cpu}
        background=background.cram
        background_index=background.cram.crai
      fi

    else
      input=~{sep=',' cram_files}
      input_index=~{sep=',' cram_index_files}
      background=~{sep=',' background_cram_files}
      background_index=~{sep=',' background_cram_index_files}
    fi

    echo 'Input files are:'
    echo $input
    echo $input_index
    echo $background
    echo $background_index

    input_string="~{true='$input;$background' false='$input' defined_background}"
    input_index_string="~{true='$input_index;$background_index' false='$input_index' defined_background}"

    echo 'Input strings are:'
    echo $input_string
    echo $input_index_string

    # Create empty files such that outputs will still be valid even if cloud is aws
    touch input.cram
    touch input.cram.crai
    touch background.cram
    touch background.cram.crai

    # Link the haplotypes cram and index into the same directory, as the tool expects the haplotypes cram and index to be in the same directory with the same prefix as the input cram
    if [ "~{defined(pangenome_haplotypes)}" == "true" ]
    then
      ln -s "~{pangenome_haplotypes}" "$(basename ~{pangenome_haplotypes})"
      ln -s "~{pangenome_haplotypes_index}" "$(basename ~{pangenome_haplotypes_index})"
    fi

    # Process interval file
    grep -v @ ~{interval} | awk 'BEGIN{OFS="\t"}{print $1,$2-1,$3}' >> interval.bed

    # split the interval file into parts for parallel processing (number of parts as number of cpus)
    echo 'splitting interval into ~{cpu} parts'
    total_lines=$(wc -l < interval.bed)
    lines_per_file=$((total_lines / ~{cpu}))
    remainder=$((total_lines % ~{cpu}))
    if [ $remainder -ne 0 ]; then
      lines_per_file=$((lines_per_file + 1))
    fi

    split -l $lines_per_file -d --additional-suffix .bed interval.bed interval_ #should create files: interval_00.bed, interval_01.bed, etc.

    echo 'Splited interval.bed content:'
    for file in interval_*.bed; do
      echo "$file content:"
      cat "$file"
      echo -n "interval size is: "
      awk '{sum += $3 - $2} END {print sum}' "$file"
    done
    
    #shellcheck disable=SC2034
    st_bias_norm_thresholds_string="--strand-bias-threshold-to-normalize ~{sep=',' strand_bias_normalization_thresholds_defined}"

    gq_bins_str=' --gq-thresholds "~{sep=',' gq_bins_defined}"'
    gq_resolution_str="--gq-resolution ~{gq_resolution}"
    if ~{make_gvcf}; then
      if "~{defined(gq_bins)}" ; then
        gvcf_extra_args="$gq_bins_str"
      else
        gvcf_extra_args="$gq_resolution_str"
      fi
      if ~{gvcf_disable_blocking}; then
        gvcf_extra_args="$gvcf_extra_args --gvcf-bp-resolution"
      fi
    else
      gvcf_extra_args=""
    fi
    # parallel processing: run the tool in different process, each on a different interval part
    pids=()
    for interval_part in $(find . -name "interval_*.bed" | sort); do
      part_number=$(echo "$interval_part" | grep -o -E '[0-9]+') #extract the part number from the file name
      tool \
        --input "$input_string" \
        --cram-index "$input_index_string" \
        --output "~{output_prefix}_$part_number" \
        --reference ~{references.ref_fasta} \
        --bed "$interval_part" \
        --median-coverage ~{median_coverage} \
        --background-median-coverage ~{background_median_coverage} \
        --min-mapq ~{min_mapq} \
        --cgp-min-count-snps ~{min_read_count_snps} \
        --cgp-min-count-hmer-indels ~{min_read_count_hmer_indels} \
        --cgp-min-count-non-hmer-indels ~{min_read_count_non_hmer_indels} \
        --cgp-min-fraction-snps ~{min_fraction_snps} \
        --cgp-min-fraction-hmer-indels ~{min_fraction_hmer_indels} \
        --cgp-min-fraction-non-hmer-indels ~{min_fraction_non_hmer_indels} \
        --cgp-min-fraction-single-strand-non-snps ~{min_fraction_single_strand_non_snps} \
        --cgp-min-hmer-plus-one-candidate ~{if defined(min_hmer_plus_one_candidate) then min_hmer_plus_one_candidate else 7} \
        --max-reads-per-region ~{max_reads_per_partition} \
        --assembly-min-base-quality ~{assembly_min_base_quality} \
        --min-base-quality ~{min_base_quality} \
        --active-areas-min-base-quality ~{active_areas_min_base_quality} \
        ~{true="--prioritize-high-quality-reads" false="" prioritize_high_quality_reads} \
        ~{true="--trim-soft-clips" false="" trim_soft_clips} \
        ~{true="--realigned-sam" false="" output_realignment} \
        ~{true="--somatic" false="" is_somatic} \
        ~{if make_gvcf then "--gvcf --p-error ~{p_error} $gvcf_extra_args" else ""} \
        --optimal-coverages "~{sep=";" optimal_coverages}" \
        ~{true="--cap-at-optimal-coverage " false="" cap_at_optimal_coverage} \
        ~{true="--prioritize-alt-supporting-reads " false="" prioritize_alt_supporting_reads} \
        ~{true="--normalize-strand-bias" false="" normalize_strand_bias} \
        ~{true="$st_bias_norm_thresholds_string" false="" normalize_strand_bias } \
        --cycle-examples-min 100000 \
        --prefix-logging-with "${part_number}>> " \
        ~{true="--single-strand-filter" false="" single_strand_filter} \
        ~{true="--keep-duplicates" false="" keep_duplicates} \
        ~{true="--add-ins-size-channel" false="" add_ins_size_channel} \
        ~{if image_encoding != "raw" then "--image-encoding " + image_encoding else ""} \
        ~{extra_args} \
        ~{true="--progress" false="" log_progress} \
        ~{if defined(germline_vcf) then "--region-haplotypes-vcf ~{germline_vcf}" else ""} \
        ~{if defined(pangenome_haplotypes) then "--exp-pangenome-haps $(basename ~{pangenome_haplotypes})" else ""} \
        ~{if defined(pangenome_haplotypes) && defined(haps_height) then "--haps-height ~{haps_height}" else ""} \
         &
        
      # Save the PID of the process
      pids+=($!)
    done

  # Wait for the process running the tool to finish (don't wait for the process running the monitor log)
  # if one process is failed, kill all the other processes and exit with error
  for pid in "${pids[@]}"; do
    if ! wait "$pid"; then
      echo "ERROR occurred. View error using: *** for prefix in \"00>>\" \"01>>\"; do cat log | grep \"^\$prefix\" | tail; done; *** Killing all other processes and exiting."
      for other_pid in "${pids[@]}"; do
        if [ "$other_pid" != "$pid" ]; then
          kill "$other_pid"
        fi
      done
      exit 1
    fi
  done

  if [ ~{output_realignment} == "true" ]
  then
      # merge the output ~{output_prefix}_hap_out.sam files into one CRAM file
      samtools merge -@ ~{cpu} ~{output_prefix}_unsorted.bam ~{output_prefix}_*_hap_out.sam
      samtools sort -@ ~{cpu} -o ~{output_prefix}_realign.bam ~{output_prefix}_unsorted.bam
      samtools index ~{output_prefix}_realign.bam -@ ~{cpu}
      ls -lh ~{output_prefix}_realign.bam
  fi
  touch "~{output_prefix}_realign.bam"
  touch "~{output_prefix}_realign.bam.bai"

  ls -lh -- *tfrecord*

  if [ ~{count_candidates_with_dvtools} == "true" ]
  then
    for tfrec in $(find . -name '*tfrecord*' | sort); do
      dvtools --infile "$tfrec" --filetype dv --op vcf --outfile "$tfrec.vcf"
      echo "$tfrec: $(wc -l < "$tfrec.vcf")"
      rm "$tfrec.vcf"
    done
  fi

  >>>
  runtime {
    memory: "~{memory} GB"
    cpu: cpu
    disks: "local-disk " + disk_size + " HDD"
    docker: docker
    preemptible: preemptible_tries
    noAddress: no_address
  }
  output {
    File monitoring_log = "monitoring.log"
    File input_cram = "input.cram"
    File input_cram_index = "input.cram.crai"
    File background_cram  = "background.cram"
    File background_cram_index = "background.cram.crai"
    File realigned_cram = "~{output_prefix}_realign.bam"
    File realigned_cram_index = "~{output_prefix}_realign.bam.bai"
    Array[File] output_examples = glob("~{output_prefix}*[0-9].tfrecord.gz")
    Array[File?] gvcf_records = glob("~{output_prefix}*.gvcf.tfrecord.gz")
    Array[File] output_jsons = glob("~{output_prefix}*.json")
    Array[File] output_gatk = glob("~{output_prefix}*.gatk")
  }
}


task UGCallVariants{
  input{
    Array[File] examples
    # Model sources. ensemble_size >= 2 needs model_onnx (the model type is derived from it) or
    # model_serialized_second_pass (the second-pass engine, which implies a GPU-ensemble model).
    File? model_onnx
    File? model_serialized                # first-pass TensorRT engine
    File? model_serialized_second_pass    # GPU-ensemble second-pass engine (k = ensemble_size)
    String docker
    Int call_variants_uncompr_buf_size_gb
    # AWS HealthOmics GPU fallback list. Must have exactly 3 entries — the WDL
    # runtime block below is a literal Array (HealthOmics rejects
    # if/then/else expressions), so callers that want a single-tier
    # configuration should pass the same tier three times.
    Array[String] gpu_tier_order = ["nvidia-l4", "nvidia-tesla-a10g", "nvidia-tesla-t4"]
    # Per-tier capacity wait before falling to the next entry. Applied to entries 0..N-2.
    Int gpu_wait_timeout_min = 20
    # Wait cap on the final tier so a region-wide L4+A10G+T4 outage surfaces as
    # ALL_PROFILES_INSTANCE_RESERVATION_FAILED within one working day instead of hanging.
    Int gpu_final_tier_wait_timeout_min = 480
    Int num_gpus
    Int num_cpus
    Int num_threads
    File monitoring_script
    Int? call_variants_extra_mem
    Int? optimization_level
    Boolean is_somatic
    Boolean no_address = true

    # Ensemble parameters
    Int ensemble_size = 0
    Int reference_rows = 5
    Float strong_call_threshold = 0.995
    
    # Multi-sample parameters
    Array[Int] sample_heights  # Height of each sample (e.g., [100,100] or [100])
  }

  Int disk_size = ceil(1.05*size(examples, 'GB') + size(model_onnx, 'GB') + size(model_serialized, 'GB') + size(model_serialized_second_pass, 'GB') + 20)
  Int extra_mem = select_first([call_variants_extra_mem, 16])
  Int mem = num_threads * call_variants_uncompr_buf_size_gb + extra_mem
  Int builder_optimization_level = select_first([optimization_level, if is_somatic then 5 else 1])

  command <<<
    set -eo pipefail

    # The ensemble logic (validation, mode derivation, call_variants arguments) lives in the ncv image's call_variants_run.

    if [ "~{length(gpu_tier_order)}" != "3" ]; then
      echo "ERROR: gpu_tier_order must have exactly 3 entries (got ~{length(gpu_tier_order)}); pad by repeating a tier to force single-tier behavior." >&2
      exit 1
    fi

    # Diagnostic: HealthOmics sets AWS_HEALTHOMICS_RESOURCE_TYPE to the fallback tier it scheduled us on.
    echo "AWS_HEALTHOMICS_RESOURCE_TYPE=${AWS_HEALTHOMICS_RESOURCE_TYPE:-}"

    bash ~{monitoring_script} | tee monitoring.log >&2 &

    nvidia-smi --query-gpu=timestamp,name,driver_version,temperature.gpu,utilization.gpu,utilization.memory,memory.used,memory.total,memory.free --format=csv -l 10 2>&1 | tee ./nvidia-smi.log >&2 &

    cp ~{write_lines(examples)} examples.txt

    export NCV_TRT_BUILDER_OPTIMIZATION_LEVEL=~{builder_optimization_level}
    export NCV_TRT_WORKSPACE_BYTES=2147483648
    export NCV_BATCHES_PER_BUFFER=2

    ulimit -c 0
    # Writes ensemble_mode.log (off|local|gpu) and logs ENSEMBLE_MODE=... to stderr (captured in call_variants.log).
    call_variants_run call \
      ~{"--model-onnx \"" + model_onnx + "\""} \
      ~{"--model-serialized \"" + model_serialized + "\""} \
      ~{"--model-serialized-second-pass \"" + model_serialized_second_pass + "\""} \
      --ensemble-size ~{ensemble_size} \
      --strong-call-threshold ~{strong_call_threshold} \
      --reference-rows ~{reference_rows} \
      --sample-heights ~{sep="," sample_heights} \
      --examples-list examples.txt \
      -- \
      -o . \
      -n ~{num_threads} \
      --gpus ~{num_gpus} \
      --fp16 \
      --tfrecord-graph-capture \
      --tfrecord-graph-warmup 5 \
      2>&1 | tee call_variants.log

    num_candidates_val=$(grep -E 'Final processing summary:.*candidates=[0-9]+' call_variants.log | sed -E 's/.*candidates=([0-9]+).*/\1/') \
      || { echo "ERROR: 'candidates=<integer>' field not found in call_variants final summary" >&2; exit 1; }
    if [ "$(printf '%s\n' "$num_candidates_val" | grep -c .)" -ne 1 ]; then
      echo "ERROR: expected exactly one 'candidates=<integer>' field in call_variants final summary" >&2
      exit 1
    fi
    echo "$num_candidates_val" > "num_candidates_${num_candidates_val}"
    echo "$num_candidates_val" > nc.txt

  >>>
  runtime {
    disks: "local-disk " + disk_size + " LOCAL"
    docker: docker
    gpuType: "nvidia-tesla-t4"
    gpuCount: num_gpus
    omicsResourceFallbackOrder: [ #!UnknownRuntimeKey
      {"acceleratorType": gpu_tier_order[0], "acceleratorCount": num_gpus, "cpu": num_cpus, "memory": "~{mem} GB", "omicsResourceWaitTimeoutInMin": gpu_wait_timeout_min},
      {"acceleratorType": gpu_tier_order[1], "acceleratorCount": num_gpus, "cpu": num_cpus, "memory": "~{mem} GB", "omicsResourceWaitTimeoutInMin": gpu_wait_timeout_min},
      {"acceleratorType": gpu_tier_order[2], "acceleratorCount": num_gpus, "cpu": num_cpus, "memory": "~{mem} GB", "omicsResourceWaitTimeoutInMin": gpu_final_tier_wait_timeout_min}
    ]
    noAddress: no_address
  }
output {
    File monitoring_log = "monitoring.log"
    File nvidia_smi_log = "nvidia-smi.log"
    File log = "call_variants.log"
    String ensemble_mode = read_string("ensemble_mode.log")
    Array[File] output_records = glob('*_cvo.gz')
    Array[File] num_candidates = glob("num_candidates_*")
    Int num_candidates_as_int = read_int("nc.txt")
  }
}


task UGSerializeONNX {
  input {
    File model_onnx
    String base_file_name
    String docker
    File monitoring_script
    String gpu_type = "nvidia-tesla-t4"
    Int num_gpus
    Int num_cpus
    Int num_threads
    Int call_variants_uncompr_buf_size_gb
    Int? call_variants_extra_mem
    Int? optimization_level
    # >= 2 also builds the GPU-ensemble second-pass engine (k = ensemble_size) when the model has an 'ensemble_k' input
    Int ensemble_size = 0
    Boolean no_address = true
  }

  Int disk_size = ceil(size(model_onnx, 'GB') + 20)
  Int mem = num_threads * call_variants_uncompr_buf_size_gb + select_first([call_variants_extra_mem, 16])
  Int builder_optimization_level = select_first([optimization_level, 1])

  command <<<
    set -eo pipefail

    bash ~{monitoring_script} | tee monitoring.log >&2 &
    nvidia-smi --query-gpu=timestamp,name,driver_version,temperature.gpu,utilization.gpu,utilization.memory,memory.used,memory.total,memory.free --format=csv -l 10 2>&1 | tee ./nvidia-smi.log >&2 &

    export NCV_TRT_BUILDER_OPTIMIZATION_LEVEL=~{builder_optimization_level}
    export NCV_TRT_WORKSPACE_BYTES=2147483648

    # First-pass engine -> <base>.trt; for a GPU-ensemble model (ONNX 'ensemble_k' input) and ensemble_size >= 2 also the
    # second-pass engine (k = ensemble_size) -> <base>.second_pass.trt. Logic lives in the ncv image's call_variants_run.
    call_variants_run serialize \
      --model-onnx ~{model_onnx} \
      --base-name ~{base_file_name} \
      --gpus ~{num_gpus} \
      --ensemble-size ~{ensemble_size}
  >>>

  runtime {
    memory: "~{mem} GB"
    cpu: num_cpus
    disks: "local-disk " + disk_size + " LOCAL"
    docker: docker
    gpuType: "nvidia-tesla-t4"
    gpuCount: num_gpus
    acceleratorType: gpu_type #!UnknownRuntimeKey
    acceleratorCount: num_gpus #!UnknownRuntimeKey
    noAddress: no_address
  }

  output {
    File nvidia_smi_log = "nvidia-smi.log"
    File output_model_serialized = "~{base_file_name}.trt"
    # glob: the file exists only for GPU-ensemble models, and HealthOmics rejects a missing non-glob output
    Array[File] output_model_serialized_second_pass = glob("~{base_file_name}.second_pass.trt")
    File log = "call_variants.log"
  }
}


task UGPostProcessing{
  input{
    Array[File] called_records
    Array[File] cram_files
    Array[File] cram_index_files

    # Background sample inputs
    Array[File] background_cram_files
    Array[File] background_cram_index_files

    File ref
    File ref_index
    String docker
    String output_prefix
    File? exome_intervals
    Array[File]? annotation_intervals
    File? dbsnp
    File? dbsnp_index
    String flow_order
    Int qual_filter
    Array[File]? gvcf_records
    Boolean make_gvcf
    Boolean gvcf_disable_blocking = false
    Int hcr_gq_threshold = 20
    Boolean recalibrate_vaf
    Boolean is_somatic
    Int min_variant_quality_hmer_indels
    Int min_variant_quality_exome_hmer_indels
    Int min_variant_quality_non_hmer_indels
    Int min_variant_quality_snps
    Boolean show_bg_fields
    String extra_args = ""

    File monitoring_script

    Int disk_size = ceil(48 * size(called_records, "GB") +
                         size(ref, "GB") +
                         (if defined(dbsnp) then size(dbsnp, "GB") else 0) +
                         # gvcf records input; base-pair-resolution gvcf also needs room for the much larger g.vcf.gz output
                         (if make_gvcf then (if gvcf_disable_blocking then 3 else 1) * size(select_first([gvcf_records]), "GB") else 0) +
                         4 + (if make_gvcf then 5 else 0)) +
                         ceil(size(background_cram_files, "GB")) +
                         ceil(size(cram_files, "GB")) +
                         ceil(size(cram_index_files, "GB")) +
                         ceil(size(background_cram_index_files, "GB"))
    Boolean no_address = true
  }

  Int indel_threshold_for_recalibration = 30000

  String gvcf_args = if make_gvcf then "--gvcf_outfile ~{output_prefix}.g.vcf.gz --nonvariant_site_tfrecord_path @gvcf_records.txt --hcr_bed_file ~{output_prefix}.hcr.bed --hcr_gq_threshold ~{hcr_gq_threshold} " else ""
  Array[File] gvcf_records_not_opt = select_first([gvcf_records, []])
  Array[File] empty_array_of_files = []
  Array[File] annotation_intervals_or_empty = select_first([annotation_intervals, empty_array_of_files])
  Array[File] exome_and_annotations = flatten([select_all([exome_intervals]), annotation_intervals_or_empty])
  Boolean defined_background = length(background_cram_files) > 0

  command <<<
      bash ~{monitoring_script} | tee monitoring.log >&2 &
      set -xeo pipefail

      cp ~{write_lines(called_records)} called_records.txt

      echo 'Defining filters...' >&2
      printf "%b\n" "LowQualInExome" \
        "QUAL < ~{min_variant_quality_exome_hmer_indels} and VARIANT_TYPE=='h-indel' and not vc.isFiltered() and vc.hasAttribute('EXOME')" \
        "LowQual" \
        "QUAL < ~{min_variant_quality_hmer_indels} and VARIANT_TYPE=='h-indel' and not vc.isFiltered() and not vc.hasAttribute('EXOME')" \
        "LowQual" \
        "QUAL < ~{min_variant_quality_non_hmer_indels} and VARIANT_TYPE=='non-h-indel' and not vc.isFiltered()" \
        "LowQual" \
        "QUAL < ~{min_variant_quality_snps} and VARIANT_TYPE=='snp' and not vc.isFiltered()" \
        "LargeDeletion" \
        "REFLEN > 220 and vc.isFiltered()" \
        > filters.txt

      if [ ~{make_gvcf} == "true" ]
      then
        cp ~{write_lines(gvcf_records_not_opt)} gvcf_records.txt
      fi

      # shellcheck disable=SC2034
      foreground=~{sep=',' cram_files} 
      # shellcheck disable=SC2034
      background=~{sep=',' background_cram_files} 
      cram_string="~{true='$foreground;$background' false='$foreground' defined_background}"

      echo "Calculating approximate INDEL variant count" >&2
      ug_postproc \
          --infile @called_records.txt \
          --ref ~{ref} \
          --outfile "~{output_prefix}.vcf.gz" \
          --qual_filter ~{qual_filter} \
          --count_indels --group_variants false 2>&1 | tee indel.count.log >&2

      indel_count=$( grep indel_count indel.count.log | cut -d " " -f 4 )
      echo "Approximate INDEL variant count: $indel_count" >&2
      if [ "$indel_count" -gt ~{indel_threshold_for_recalibration} ]
      then
        echo "INDEL variant count is too high, skipping post-processing" >&2
        recalibration_string=""
      else 
        echo "INDEL variant count is low, recalibrating VAF" >&2
        # shellcheck disable=SC2034
        recalibration_string="--fix_allele_coverage --fix_allele_indels_only --fix_allele_crams $cram_string"
      fi
     

      echo 'Running UG post-processing...' >&2
      ug_postproc \
        --infile @called_records.txt \
        --ref ~{ref} \
        --outfile "~{output_prefix}.vcf.gz" \
        ~{gvcf_args} \
        --consider_strand_bias \
        --flow_order ~{flow_order} \
        --annotate \
        ~{true="--bed_annotation_files " false="" length(exome_and_annotations) > 0}~{sep="," exome_and_annotations} \
        --qual_filter ~{qual_filter} \
        --filter \
        --filters_file filters.txt \
        ~{if defined(dbsnp) then "--dbsnp " + dbsnp else ""} \
        ~{if show_bg_fields then "--consider_bg_fields" else ""} \
        ~{if recalibrate_vaf then '$recalibration_string' else ""} \
        ~{if is_somatic then "--ignore_multi_allelic_cvos" else ""} \
        ~{extra_args}

      bcftools index -t "~{output_prefix}.vcf.gz"
      if [ ~{make_gvcf} == "true" ]
      then
        bcftools index -t "~{output_prefix}.g.vcf.gz"
      fi

      touch "~{output_prefix}.g.vcf.gz"
      touch "~{output_prefix}.g.vcf.gz.tbi"
      touch "~{output_prefix}.hcr.bed"

      echo 'Saving header IDs to a file...' >&2
      export header_file=header.hdr
      export id_file=header.ID
      export all_ids=all_ids.txt
      touch $all_ids

      annotation_files="~{sep=" " exome_and_annotations}"
      if [ -n "$annotation_files" ]; then
        for f in $annotation_files
          do
            head -1 $f > $header_file
            sed 's/[<>]/ /' "$header_file" | sed 's/[=]/ /' | sed 's/[=]/ /' | sed 's/[,]/ /' | awk '{print $3}' > $id_file
            cat $id_file >> $all_ids
          done
      fi

  >>>
  runtime {
    memory: "8 GB"
    cpu: "1"
    disks: "local-disk " + disk_size + " HDD"
    docker: docker
    noAddress: no_address
  }
  output {
    File monitoring_log = "monitoring.log"
    File vcf_file  = '~{output_prefix}.vcf.gz'
    File vcf_index = '~{output_prefix}.vcf.gz.tbi'
    File gvcf_file = '~{output_prefix}.g.vcf.gz'
    File gvcf_file_index = '~{output_prefix}.g.vcf.gz.tbi'
    File gvcf_hcr = '~{output_prefix}.hcr.bed'
    Array[String] interval_annotation_names = read_lines('all_ids.txt')
  }
}


task QCReport{
  input{
    File input_vcf
    File input_vcf_index
    File? callable_bed
    String? karyotype
    String output_prefix
    File ref
    String docker
    File monitoring_script

    Int disk_size = ceil(2 * size(input_vcf, "GB") +
                         size(ref, "GB") + 4)
    Boolean no_address = true
  }

  command <<<
      bash ~{monitoring_script} | tee monitoring.log >&2 &
      set -eo pipefail

      echo 'Filtering PASS variants...'
      bcftools view -f PASS -O z ~{input_vcf} -o ~{output_prefix}.pass.vcf.gz
      bcftools index -t ~{output_prefix}.pass.vcf.gz

      echo 'Running QC reprort...'
      python /opt/deepvariant/qc_report/run_no_gt_report.py \
        --input_file "~{output_prefix}.pass.vcf.gz" \
        --reference ~{ref} \
        ~{"--hcr_bed " + callable_bed} \
        ~{"--karyotype " + karyotype} \
        --output_prefix "~{output_prefix}" \
        --output_metrics_h5

  >>>
  runtime {
    memory: "8 GB"
    cpu: 1
    disks: "local-disk " + disk_size + " HDD"
    docker: docker
    noAddress: no_address
  }
  output {
    File monitoring_log = "monitoring.log"
    File qc_h5     = '~{output_prefix}.h5'
    File qc_report = '~{output_prefix}_report.html'
    File qc_metrics_h5 = '~{output_prefix}_metrics.h5'
  }
}

task GenerateQuickCoverageBed {
  input {
    File target_intervals
    File ref_dict
    String docker
    File monitoring_script
    Int preemptible_tries
    Int num_points = 2000
  }

  Int disk_size = 10

  command <<<
    set -xeo pipefail
    bash ~{monitoring_script} | tee monitoring.log >&2 &

    # Convert interval list to BED format
    gatk IntervalListToBed -I ~{target_intervals} -O target_intervals.bed

    # Calculate total length of intervals
    total_length=$(awk '{sum += $3 - $2} END {printf "%.0f\n", sum}' target_intervals.bed)
    echo "Total interval length: $total_length"
    
    # Calculate average distance between points
    if [[ $total_length -eq 0 ]]; then
      echo "Error: No intervals found"
      exit 1
    fi
    
    avg_distance=$(echo "scale=0; $total_length / ~{num_points}" | bc -l)
    if [[ $avg_distance -eq 0 ]]; then
      avg_distance=1
    fi
    echo "Average distance between points: $avg_distance"
    
    # Generate uniformly distributed points
    export AVG_DISTANCE=$avg_distance
    export NUM_POINTS=~{num_points}
    
    python3 << 'EOF'
import os

avg_distance = max(1, int(os.environ['AVG_DISTANCE']))
num_points = int(os.environ['NUM_POINTS'])

points_generated = 0
with open('target_intervals.bed', 'r') as f, open('quick_coverage.bed', 'w') as out:
    for line in f:
        if line.strip():
            parts = line.strip().split('\t')
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            
            # Generate points at avg_distance intervals within this interval
            current_pos = start
            while current_pos < end and points_generated < num_points:
                # Write bed format: chr start end (where start = end - 1 for single position)
                out.write(f"{chrom}\t{current_pos}\t{current_pos + 1}\n")
                points_generated += 1
                current_pos += avg_distance
            
            if points_generated >= num_points:
                break

print(f"Generated {points_generated} coverage points")
EOF

    # Ensure we have a valid output file
    if [[ ! -s quick_coverage.bed ]]; then
      echo "Error: Failed to generate coverage bed file"
      exit 1
    fi
    
    echo "Successfully generated $(wc -l < quick_coverage.bed) coverage points"
  >>>

  runtime {
    docker: docker
    memory: "2 GB"
    cpu: 1
    disks: "local-disk " + disk_size + " HDD"
    preemptible: preemptible_tries
  }

  output {
    File quick_coverage_bed = "quick_coverage.bed"
    File monitoring_log = "monitoring.log"
  }
}
