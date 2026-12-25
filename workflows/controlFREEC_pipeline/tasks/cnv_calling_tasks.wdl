version 1.0
import "structs.wdl"

# TASK DEFINITIONS
task BuildCohortCounts {
    input {
        Array[File] bedgraphs
        Array[String] sample_names
        File fasta_index
        Array[String] chromosomes
        Int window_length
        String docker
        Int cpus = 4
        Int memory_gb = 16
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }
    Int disk_size = ceil(size(bedgraphs, "GB") + 20)
    command <<<
        bash ~{monitoring_script} | tee monitoring.log >&2 &
        set -exo pipefail

        build_cohort_counts \
            --bedgraphs-list ~{write_lines(bedgraphs)} \
            --sample-names-list ~{write_lines(sample_names)} \
            --fasta-index ~{fasta_index} \
            --chromosomes ~{sep=" " chromosomes} \
            --window-length ~{window_length} \
            --threads ~{cpus} \
            --output cohort.ReadsCount.parquet
    >>>
    runtime {
        preemptible: preemptible_tries
        memory: "~{memory_gb} GiB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: cpus
    }
    output {
        File cohort_reads_count = "cohort.ReadsCount.parquet"
        File monitoring_log = "monitoring.log"
    }
}

task CallCohortCnvs {
    input {
        File cohort_reads_count
        File? ploidy
        # the sample's per-base depth (several files: their bin means are summed); without it, cohort mode: every
        # sample of the cohort is called
        Array[File]? bedgraphs
        String? sample_name
        # .fai of the reference of the bedgraphs (required with them): their chromosomes, in their order
        File? fasta_index
        Int window_length
        String chrX_name
        String chrY_name
        Int min_width_value
        Boolean mod_cnv
        String docker
        Int cpus = 4
        Int memory_gb = 16
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }
    Array[File] bedgraphs_ = select_first([bedgraphs, []])
    Int disk_size = ceil(size(cohort_reads_count, "GB") + size(bedgraphs_, "GB") + 30)
    command <<<
        bash ~{monitoring_script} | tee monitoring.log >&2 &
        set -exo pipefail

        call_cohort_cnvs \
            --cohort ~{cohort_reads_count} \
            ~{"--ploidy " + ploidy} \
            ~{true="--bedgraph" false="" length(bedgraphs_) > 0} ~{sep=" " bedgraphs_} \
            ~{"--sample-name " + sample_name} \
            ~{"--fasta-index " + fasta_index} \
            --window-length ~{window_length} \
            --chrX-name ~{chrX_name} \
            --chrY-name ~{chrY_name} \
            --min-width ~{min_width_value} \
            ~{true="--mod-cnv" false="--no-mod-cnv" mod_cnv} \
            --threads ~{cpus} \
            --out-dir out

        # separate directories: the globs of the normalized and the raw coverage BEDs must not overlap
        mkdir raw
        mv out/*.raw.cov.bed raw/
        mv out/cohort.cov.bed coverage.cohort.bed
    >>>
    runtime {
        preemptible: preemptible_tries
        memory: "~{memory_gb} GiB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: cpus
    }
    output {
        Array[File] sample_cnvs_bed = glob("out/*.cnvs.bed")
        Array[File] sample_norm_coverage_bed = glob("out/*.cov.bed")
        Array[File] sample_raw_coverage_bed = glob("raw/*.raw.cov.bed")
        File cohort_norm_avg_coverage_bed = "coverage.cohort.bed"
        File monitoring_log = "monitoring.log"
    }
}

task ProcessCnmopsCnvs {
    input {
        Array[String] sample_names
        # the outputs of CallCohortCnvs, per sample S: S.cnvs.bed, S.cov.bed, S.raw.cov.bed
        Array[File] sample_cnvs_bed
        Array[File] sample_norm_coverage_file
        Array[File] sample_raw_coverage_file
        File cohort_norm_avg_coverage_file
        Int min_cnv_length
        Float? intersection_cutoff
        File? cnv_lcr_file
        File ref_genome_file
        String docker
        Boolean skip_figure_generation
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    Int disk_size = ceil(size(sample_norm_coverage_file, "GB") + size(sample_raw_coverage_file, "GB") + 25)

    command <<<
        set -xeo pipefail

        bash ~{monitoring_script} | tee monitoring.log >&2 &

        # the file of the list with the given basename
        find_file() {
            while read -r f; do
                if [[ "$(basename "$f")" == "$2" ]]; then echo "$f"; return; fi
            done < "$1"
        }

        for sample_name in ~{sep=" " sample_names}
        do
            cnvs_bed=$(find_file ~{write_lines(sample_cnvs_bed)} "$sample_name.cnvs.bed")
            if [[ -s "$cnvs_bed" ]]; then
                norm_cov=$(find_file ~{write_lines(sample_norm_coverage_file)} "$sample_name.cov.bed")
                raw_cov=$(find_file ~{write_lines(sample_raw_coverage_file)} "$sample_name.raw.cov.bed")
                echo "$sample_name coverage files: $norm_cov $raw_cov" >&2
                cp "$cnvs_bed" "$sample_name.cnvs.bed"
                #convert bed file to vcf
                process_cnvs \
                    --sample_name "$sample_name" \
                    --input_bed_file "$sample_name.cnvs.bed" \
                    --min_cnv_length ~{min_cnv_length} \
                    --out_directory . \
                    --sample_norm_coverage_file "$norm_cov" \
                    --cohort_avg_coverage_file ~{cohort_norm_avg_coverage_file} \
                    --fasta_index_file ~{ref_genome_file} \
                    ~{"--cnv_lcr_file " + cnv_lcr_file} \
                    ~{"--intersection_cutoff " + intersection_cutoff}

                bcftools view -i "INFO/SVTYPE='DEL'" "$sample_name".cnvs.annotate.vcf.gz | \
                bcftools query -f '%CHROM\t%POS0\t%INFO/END\t%INFO;FILTER=%FILTER\n' - > "$sample_name".DEL.bed

                bcftools view -i "INFO/SVTYPE='DUP'" "$sample_name".cnvs.annotate.vcf.gz | \
                bcftools query -f '%CHROM\t%POS0\t%INFO/END\t%INFO;FILTER=%FILTER\n' - > "$sample_name".DUP.bed

                #generate figure for each sample
                if ~{skip_figure_generation}; then
                    echo "skip figure generation";
                else
                    cut -f1-3,5 "$raw_cov" > "$sample_name".cov.for_plot.bed
                    plot_cnv_results \
                        --germline_coverage "$sample_name".cov.for_plot.bed \
                        --duplication_cnv_calls "$sample_name".DUP.bed \
                        --deletion_cnv_calls "$sample_name".DEL.bed \
                        --sample_name "$sample_name" \
                        --out_directory CNV_figures \
                        --vcf-like
                fi
            else
                echo "$sample_name: no CNV calls"
            fi
        done

    >>>
    runtime {
        preemptible: preemptible_tries
        memory: "8 GiB"
        disks: "local-disk " + ceil(disk_size) + " HDD"
        docker: docker
        noAddress: no_address
        cpu: 4
    }
    output {
        Array[File] sample_cnvs_vcf = glob("*.cnvs.annotate.vcf.gz")
        Array[File] sample_cnvs_vcf_index = glob("*.cnvs.annotate.vcf.gz.tbi")
        Array[File] coverage_plot = glob("*/*.CNV.coverage.jpeg")
        Array[File] dup_del_plot = glob("*/*.dup_del.calls.jpeg")
        Array[File] copy_number_plot = glob("*/*.CNV.calls.jpeg")
        File monitoring_log = "monitoring.log"
    }
}

task AddCIPOS {
    input {
        String base_file_name
        File input_vcf
        Int window_size 
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }
    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        add_cipos_to_vcf --input_vcf ~{input_vcf} \
                        --window_size ~{window_size} \
                        --output_vcf ~{base_file_name}.~{window_size}.cipos.vcf.gz
                                                                                                                                                                        
        bcftools index -t ~{base_file_name}.~{window_size}.cipos.vcf.gz                                                                                                                                  
    >>>

    runtime {
        preemptible: preemptible_tries
        memory: "4 GB"
        disks: "local-disk 4 HDD"
        docker: docker
        noAddress: no_address
        cpu: 1
    }
    output {
        File output_vcf = "~{base_file_name}.~{window_size}.cipos.vcf.gz"
        File output_vcf_index = "~{base_file_name}.~{window_size}.cipos.vcf.gz.tbi"
        File monitoring_log = "monitoring.log"
    }    
}



task UniqReads {
    input {
        String sampleId
        String tempPrefix = "~{sampleId}_"
        Array[String] tempSeqsPaths
        File finalBam
        File finalBam_index
        Int memoryGb
        String docker
    }
    Int diskSize = ceil( size(finalBam, "GB") ) + 100
    command {
        #adding first command to support cram as input
        samtools view -b -h ~{finalBam} | \
        /samtools-0.1.7a_getUnique-0.1.3/samtools \
        view \
        -U "BWA,~{tempPrefix},N,N" \
        -
    }

    output {
        Array[File] tempSeqs = tempSeqsPaths
    }

    runtime {
        mem: memoryGb + "G"
        disks: "local-disk " + diskSize + " HDD"
        memory : memoryGb + "GiB"
        docker : docker
        runtime_minutes: "500"
    }
}

task Bicseq2Norm {
    input {
        Int memoryGb
        Int readLength
        Int medianInsertSize
        String GCvsRDPath = "~{sampleId}.GCvsRD.pdf"
        String paramsPath = "~{sampleId}.params.out"
        String sampleId

        Array[File] tempSeqs
        Array[String] tempNormPaths

        File bicseq2ConfigFile
        String configFilePath = "~{sampleId}.bicseq2.config"

        Array[File] uniqCoordsFiles
        Array[File] chromFastasFiles
        Int diskSize = 70
        String docker
    }

    command {
        set -e -o pipefail

        python3 \
        /bicseq2_config_writer.py \
        --fa-files ~{sep=" " chromFastasFiles} \
        --mappability-files ~{sep=" " uniqCoordsFiles} \
        --temp-seqs ~{sep=" " tempSeqs} \
        --temp-norm-paths ~{sep=" " tempNormPaths} \
        --norm-bicseq2-config ~{bicseq2ConfigFile} \
        --sample-id ~{sampleId} \
        --out-file ~{configFilePath}

        mkdir -p ~{sampleId}

        /NBICseq-norm_v0.2.4/NBICseq-norm.pl \
        -l=~{readLength} \
        -s=~{medianInsertSize} \
        -fig=~{GCvsRDPath} \
        -tmp=~{sampleId} \
        ~{configFilePath} \
        ~{paramsPath}
    }

    output {
        Array[File] tempNorm = tempNormPaths
        File params = paramsPath
    }

    runtime {
        mem: memoryGb + "G"
        disks: "local-disk " + diskSize + " HDD"
        memory : memoryGb + "GiB"
        docker : docker
        runtime_minutes: "500"
    }
}


task Bicseq2Wgs {
    input {
        Int memoryGb
        String pairName
        String bicseq2PngPath = "~{pairName}.bicseq2.png"
        String bicseq2Path = "~{pairName}.bicseq2.txt"
        Array[File] tempTumorNorms
        Array[File] tempNormalNorms
        File bicseq2SegConfigFile
        String segConfigFilePath = "~{pairName}.bicseq2.seg.config"
        Int lambda = 4
        Int diskSize = 10
        String docker
    }

    command {
        set -e -o pipefail

        mkdir -p ~{pairName}

        python3 \
        /bicseq2_seg_config_writer.py \
        --tumor-norms ~{sep=" " tempTumorNorms} \
        --normal-norms ~{sep=" " tempNormalNorms} \
        --seg-bicseq2-config ~{bicseq2SegConfigFile} \
        --out-file ~{segConfigFilePath} \
        --pair-id ~{pairName}

        perl /NBICseq-seg_v0.7.2/NBICseq-seg.pl \
        --control \
        --tmp ~{pairName} \
        --fig=~{bicseq2PngPath} \
        --title=~{pairName} \
        --lambda=4 \
        ~{segConfigFilePath} \
        ~{bicseq2Path}

    }

    output {
        File bicseq2Png = "~{pairName}.bicseq2.png"
        File bicseq2 = "~{pairName}.bicseq2.txt"
    }

    runtime {
        mem: memoryGb + "G"
        disks: "local-disk " + diskSize + " HDD"
        memory : memoryGb + "GiB"
        docker : docker
        runtime_minutes: "60"
    }
}

task Bicseq2PostProcessing {
    input {
        File input_bicseq2_txt_file
        Float? ratio_DEL_cutoff
        Float? ratio_DUP_cutoff
        String docker
    }
    Int diskSize = ceil( size(input_bicseq2_txt_file, "GB") ) + 5
    String out_basename = basename(input_bicseq2_txt_file, ".txt")
    Int memoryGb = 8

    command {
        set -eo pipefail

        bicseq2_post_processing \
        --input_bicseq2_txt_file ~{input_bicseq2_txt_file} \
        ~{"--ratio_DUP_cutoff " + ratio_DUP_cutoff} \
        ~{"--ratio_DEL_cutoff " + ratio_DEL_cutoff}
    }

    output {
        File out_bed_file = "~{out_basename}.bed"
    }

    runtime {
        mem: memoryGb + "G"
        disks: "local-disk " + diskSize + " HDD"
        memory : memoryGb + "GiB"
        docker : docker
        runtime_minutes: "60"
    }
}


task CnvVcfToBed {
    input {
        File input_cnv_vcf
        String base_file_name

        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        # The BED end is taken from INFO/END. Breakends have no END (BND, CTX), so bcftools prints "." and awk
        # replaces it with POS: a 1 bp interval. bcftools' %END is not used because from bcftools 1.22 it is
        # computed from SVLEN, which gives CNV ends 1 bp larger than END.
        if bcftools view -h ~{input_cnv_vcf} | grep -q '^##FORMAT=<ID=CN,'; then
            query_format='%CHROM\t%POS0\t%INFO/END\t%INFO;FILTER=%FILTER;CN=[%CN]\n'
        else
            query_format='%CHROM\t%POS0\t%INFO/END\t%INFO;FILTER=%FILTER\n'
        fi
        bcftools query -f "${query_format}" ~{input_cnv_vcf} | \
            awk 'BEGIN { FS = OFS = "\t" } $3 == "." { $3 = $2 + 1 } { print }' > ~{base_file_name}.cnv.bed
    >>>
    runtime {
        preemptible: preemptible_tries
        memory: "4 GiB"
        disks: "local-disk 10 LOCAL"
        docker: docker
        noAddress: no_address
        cpu: 2
    }

    output {
        File output_cnv_bed = "~{base_file_name}.cnv.bed"
    }
}


task PlotCNVResults {
    input {
        File input_cnv_vcf
        File input_cnv_vcf_index
        File sample_norm_coverage_file
        String base_file_name

        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }
    
    Int disk_size = ceil(size(sample_norm_coverage_file, "GB") + size(input_cnv_vcf, "GB") + 10)
    
    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &
        query_str='%CHROM\t%POS0\t%INFO/END\t%INFO;FILTER=%FILTER\n'

        # Extract DEL and DUP calls from the VCF (PASS only)
        bcftools view -f "PASS" -i "INFO/SVTYPE='DEL'" ~{input_cnv_vcf} | \
            bcftools query -f "$query_str" - > ~{base_file_name}.DEL.bed
        
        bcftools view -f "PASS" -i "INFO/SVTYPE='DUP'" ~{input_cnv_vcf} | \
            bcftools query -f "$query_str" - > ~{base_file_name}.DUP.bed
        
        # Prepare coverage file for plotting (chrom, start, end, depth): main chromosomes only (1-22, X, Y, with or
        # without chr); the depth track covers every contig of the reference, and the plots number the chromosomes
        zcat -f ~{sample_norm_coverage_file} | grep -E '^(chr)?([0-9]+|X|Y)[[:space:]]' | cut -f1-4 > ~{base_file_name}.cov.for_plot.bed
        
        # Generate plots
        plot_cnv_results \
            --germline_coverage ~{base_file_name}.cov.for_plot.bed \
            --duplication_cnv_calls ~{base_file_name}.DUP.bed \
            --deletion_cnv_calls ~{base_file_name}.DEL.bed \
            --sample_name ~{base_file_name} \
            --out_directory CNV_figures \
            --vcf-like
    >>>
    
    runtime {
        preemptible: preemptible_tries
        memory: "8 GiB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: 2
    }
    
    output {
        File coverage_plot = "CNV_figures/~{base_file_name}.CNV.coverage.jpeg"
        File dup_del_plot = "CNV_figures/~{base_file_name}.dup_del.calls.jpeg"
        File copy_number_plot = "CNV_figures/~{base_file_name}.CNV.calls.jpeg"
        File monitoring_log = "monitoring.log"
    }
}

task AnnotateWithSplitReadsInfo {
    input {
        File input_cnv_vcf
        String base_file_name
        File input_cram_bam_file
        File input_cram_bam_file_index
        File reference_genome
        File reference_genome_index
        Int cushion_size
        Int? min_pair_span
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }
    Int disk_size = ceil(size(input_cram_bam_file, "GB") + size(input_cnv_vcf, "GB") + 10)
    Int cpus = 8  # chunks of calls are analyzed in parallel (--threads)

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        analyze_cnv_breakpoint_reads \
            --bam-file ~{input_cram_bam_file} \
            --vcf-file ~{input_cnv_vcf} \
            --reference-fasta ~{reference_genome} \
            --cushion ~{cushion_size} \
            ~{"--min-pair-span " + min_pair_span} \
            --threads ~{cpus} \
            --output-file ~{base_file_name}.split.annotated.vcf.gz \
            --output-bam ~{base_file_name}.split.annotated.bam
        
        bcftools index -t ~{base_file_name}.split.annotated.vcf.gz
        samtools sort -o ~{base_file_name}.split.annotated.sort.bam ~{base_file_name}.split.annotated.bam
        samtools index ~{base_file_name}.split.annotated.sort.bam
    >>>
    runtime {
        docker: docker
        cpu: cpus
        memory: "16 GiB"
        disks: "local-disk " + disk_size + " HDD"
        preemptible: preemptible_tries
        noAddress: no_address
    }
    output {
        File annotated_cnv_calls_vcf = "~{base_file_name}.split.annotated.vcf.gz"
        File annotated_cnv_calls_vcf_index = "~{base_file_name}.split.annotated.vcf.gz.tbi"
        File evidence_bam = "~{base_file_name}.split.annotated.sort.bam"
        File evidence_bam_index = "~{base_file_name}.split.annotated.sort.bam.bai"
        File monitoring_log = "monitoring.log"
    }
}

task CombineSVCNVCalls {
    input{
        File input_cnv_vcf
        File input_cnv_vcf_index
        File input_sv_vcf
        File input_sv_vcf_index
        File fasta_index
        Int  min_sv_length
        String output_base_name
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }
    Int disk_size = ceil(2*size(input_cnv_vcf, "GB") + 2*size(input_sv_vcf, "GB") + 2)
    String output_file = "~{output_base_name}.sv.cnv.merge.vcf.gz"
    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        merge_cnv_sv \
        --cnv_vcf ~{input_cnv_vcf} \
        --sv_vcf ~{input_sv_vcf} \
        --output_vcf ~{output_file} \
        --min_sv_length ~{min_sv_length} \
        --fasta_index ~{fasta_index} \
        --max_sv_length 5000000 \
        --min_sv_qual 600 
    >>>
    runtime {
        memory: "2 GiB"
        disks: "local-disk " + ceil(disk_size) + " HDD"
        docker: docker
        noAddress: no_address
        cpu: 1
        preemptible: preemptible_tries
    }
    output {
        File output_vcf = output_file
        File output_vcf_index = output_file + ".tbi"
        File monitoring_log = "monitoring.log"
    }
}


task ReferenceBinAnnotation {
    input {
        File ref_fasta
        File ref_fasta_index
        File low_mappability_bed
        File segmental_duplications_bed
        String chrX_name
        String chrY_name
        Array[String]? regions
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    Int disk_size = ceil(size(ref_fasta, "GB") + 10)

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        # autosomes and sex chromosomes of the reference, in its own naming (chr1.. or 1..)
        autosomes=$(cut -f1 ~{ref_fasta_index} | grep -E '^(chr)?[0-9]+$' | tr '\n' ' ')
        build_depth_annotation \
            --reference-fasta ~{ref_fasta} \
            --bed lowmap=~{low_mappability_bed} segdup=~{segmental_duplications_bed} \
            --contigs $autosomes ~{chrX_name} ~{chrY_name} \
            ~{true="--regions " false="" defined(regions)}~{sep=" " regions} \
            --output depth_annotation.parquet
    >>>

    runtime {
        preemptible: preemptible_tries
        memory: "8 GiB"  # ~5 GB peak (one contig at a time)
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: 1
    }

    output {
        File depth_annotation = "depth_annotation.parquet"
        File monitoring_log = "monitoring.log"
    }
}

task CallDepthCnvs {
    input {
        File depth_all
        File depth_all_index
        File depth_uniq
        File depth_uniq_index
        File depth_annotation
        String? sex_karyotype  # e.g. XX, XY, XXY; inferred from depth if not given
        File? par_regions  # pseudoautosomal regions: male chrX PARs keep 2 copies
        File ref_fasta_index
        String sample_name
        String base_file_name
        String chrX_name
        String chrY_name
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    Int disk_size = ceil(size(depth_all, "GB") + size(depth_uniq, "GB") + size(depth_annotation, "GB") + 10)

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        call_depth_cnvs \
            --depth-mq0 ~{depth_all} \
            --depth-mq20 ~{depth_uniq} \
            --annotation ~{depth_annotation} \
            ~{"--karyotype " + sex_karyotype} \
            ~{"--par-bed " + par_regions} \
            --sample-name "~{sample_name}" \
            --fasta-index ~{ref_fasta_index} \
            --chrx-name ~{chrX_name} \
            --chry-name ~{chrY_name} \
            --output-vcf ~{base_file_name}.depth.vcf.gz
    >>>

    runtime {
        preemptible: preemptible_tries
        memory: "16 GiB"  # ~12 GB peak on a 30x-56x genome (100 bp bins)
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: 2
    }

    output {
        File output_vcf = "~{base_file_name}.depth.vcf.gz"
        File output_vcf_index = "~{base_file_name}.depth.vcf.gz.tbi"
        File monitoring_log = "monitoring.log"
    }
}

task SplitReadCnvCandidates {
    input {
        File input_bam_file
        File input_bam_file_index
        File ref_fasta
        File ref_fasta_index
        File depth_vcf
        File depth_vcf_index
        File depth_all
        File depth_all_index
        File depth_uniq
        File depth_uniq_index
        File depth_annotation
        String base_file_name
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    Int cpus = 8
    Int disk_size = ceil(size(input_bam_file, "GB") + size(ref_fasta, "GB") + size(depth_all, "GB") + size(depth_annotation, "GB") + 10)

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        split_read_cnv_candidates \
            --alignment ~{input_bam_file} \
            --reference-fasta ~{ref_fasta} \
            --depth-vcf ~{depth_vcf} \
            --depth-mq0 ~{depth_all} \
            --depth-mq20 ~{depth_uniq} \
            --annotation ~{depth_annotation} \
            --threads ~{cpus} \
            --output-vcf ~{base_file_name}.cand.vcf.gz
    >>>

    runtime {
        preemptible: preemptible_tries
        memory: "16 GiB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: cpus
    }

    output {
        File output_vcf = "~{base_file_name}.cand.vcf.gz"
        File output_vcf_index = "~{base_file_name}.cand.vcf.gz.tbi"
        File monitoring_log = "monitoring.log"
    }
}

task CnmopsCnvCandidates {
    input {
        File input_vcf
        File input_vcf_index
        File cnmops_vcf
        File cnmops_vcf_index
        File depth_all
        File depth_all_index
        File depth_uniq
        File depth_uniq_index
        File depth_annotation
        String base_file_name
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    Int disk_size = ceil(size(depth_all, "GB") + size(depth_uniq, "GB") + size(depth_annotation, "GB") + 10)

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        # cn.mops calls the depth caller does not have, as candidates (CNV_SOURCE=cn.mops)
        cnmops_cnv_candidates \
            --input-vcf ~{input_vcf} \
            --cnmops-vcf ~{cnmops_vcf} \
            --depth-mq0 ~{depth_all} \
            --depth-mq20 ~{depth_uniq} \
            --annotation ~{depth_annotation} \
            --output-vcf ~{base_file_name}.cnmops_cand.vcf.gz
    >>>

    runtime {
        preemptible: preemptible_tries
        memory: "8 GiB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: 2
    }

    output {
        File output_vcf = "~{base_file_name}.cnmops_cand.vcf.gz"
        File output_vcf_index = "~{base_file_name}.cnmops_cand.vcf.gz.tbi"
        File monitoring_log = "monitoring.log"
    }
}

task PairCnvCandidates {
    input {
        File input_bam_file
        File input_bam_file_index
        File ref_fasta
        File ref_fasta_index
        File input_vcf
        File input_vcf_index
        File depth_all
        File depth_all_index
        File depth_uniq
        File depth_uniq_index
        File depth_annotation
        String base_file_name
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    Int cpus = 8
    Int disk_size = ceil(size(input_bam_file, "GB") + size(ref_fasta, "GB") + size(depth_all, "GB") + size(depth_annotation, "GB") + 10)

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        # discordant read pairs; single-end input: the calls are passed through unchanged
        pair_cnv_candidates \
            --alignment ~{input_bam_file} \
            --reference-fasta ~{ref_fasta} \
            --input-vcf ~{input_vcf} \
            --depth-mq0 ~{depth_all} \
            --depth-mq20 ~{depth_uniq} \
            --annotation ~{depth_annotation} \
            --threads ~{cpus} \
            --output-vcf ~{base_file_name}.pair_cand.vcf.gz
    >>>

    runtime {
        preemptible: preemptible_tries
        memory: "16 GiB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: cpus
    }

    output {
        File output_vcf = "~{base_file_name}.pair_cand.vcf.gz"
        File output_vcf_index = "~{base_file_name}.pair_cand.vcf.gz.tbi"
        File monitoring_log = "monitoring.log"
    }
}

task RefineCNVBreakpoints {
    input {
        File input_vcf
        File input_vcf_index
        File input_bam_file
        File input_bam_file_index
        File ref_fasta
        File ref_fasta_index
        String base_file_name
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    Int cpus = 8
    Int disk_size = ceil(size(input_bam_file, "GB") + size(ref_fasta, "GB") + 10)

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        refine_cnv_breakpoints \
            --input-vcf ~{input_vcf} \
            --alignment ~{input_bam_file} \
            --reference-fasta ~{ref_fasta} \
            --threads ~{cpus} \
            --output-vcf ~{base_file_name}.refine.vcf.gz

        # split-read, pair and cn.mops candidates nested in a same-type depth call, < 500 bp after refinement, or
        # duplicates are dropped
        filter_nested_cnv_candidates \
            --input-vcf ~{base_file_name}.refine.vcf.gz \
            --output-vcf ~{base_file_name}.refined.vcf.gz
    >>>

    runtime {
        preemptible: preemptible_tries
        memory: "8 GiB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: cpus
    }

    output {
        File output_vcf = "~{base_file_name}.refined.vcf.gz"
        File output_vcf_index = "~{base_file_name}.refined.vcf.gz.tbi"
        File monitoring_log = "monitoring.log"
    }
}

task CollapseCallset {
    input {
        File input_vcf
        File input_vcf_index
        String base_file_name
        String docker
        File monitoring_script
        Boolean no_address
        Int preemptible_tries
    }

    Int disk_size = ceil(3 * size(input_vcf, "GB") + 5)

    command <<<
        set -xeo pipefail
        bash ~{monitoring_script} | tee monitoring.log >&2 &

        # overlapping PASS calls of the same type become one call (DEL and DUP are not merged); a non-PASS call at least
        # half inside a PASS call of either type is dropped, the other non-PASS calls are kept
        collapse_cnv_calls \
            --input-vcf ~{input_vcf} \
            --output-vcf ~{base_file_name}.collapsed.vcf.gz
    >>>

    runtime {
        preemptible: preemptible_tries
        memory: "4 GiB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
        noAddress: no_address
        cpu: 1
    }

    output {
        File output_vcf = "~{base_file_name}.collapsed.vcf.gz"
        File output_vcf_index = "~{base_file_name}.collapsed.vcf.gz.tbi"
        File monitoring_log = "monitoring.log"
    }
}
