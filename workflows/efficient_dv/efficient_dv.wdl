version 1.0
# LICENSE
#   Copyright 2022 Ultima Genomics
#
#   Licensed under the Apache License, Version 2.0 (the "License");
#   you may not use this file except in compliance with the License.
#   You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
#   Unless required by applicable law or agreed to in writing, software
#   distributed under the License is distributed on an "AS IS" BASIS,
#   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#   See the License for the specific language governing permissions and
#   limitations under the License.

# DESCRIPTION
# Runs efficientDV variant calling pipeline for Ultima Genomics data.
#
# CHANGELOG
# 1.11.0 Bug fixes in somatic efficient DV, added post-processing tasks
# 1.10.3 Externalized hard cutoff on the quality
# 1.9.0 Initial release

import "tasks/structs.wdl" as Structs
import "tasks/general_tasks.wdl" as UGGeneralTasks
import "tasks/efficient_dv_tasks.wdl" as UGDVTasks
import "tasks/globals.wdl" as Globals
import "tasks/genome_resources.wdl" as GenomeResourcesLib
import "tasks/single_sample_vc_tasks.wdl" as VCTasks
import "tasks/vcf_postprocessing_tasks.wdl" as PostProcesTasks
import "tasks/ploidy_tasks.wdl" as PloidyTasks
import "haplotype_sampling.wdl" as HSampling

workflow EfficientDV {
  input {
    # Workflow args
    String pipeline_version = "1.39.0" # !UnusedDeclaration
    String base_file_name

    # Mandatory inputs
    Array[File] cram_files
    Array[File] cram_index_files

    # Genome resources
    String reference_genome = "hg38"

    Boolean make_gvcf
    Boolean recalibrate_vaf
    Boolean is_somatic  # Enable somatic calling mode
    Boolean show_bg_fields = is_somatic # Show background fields in the output vcf
    Boolean run_haplotype_sampling = false # Run haplotype sampling to create pangenome haplotypes

    # Scatter interval list args
    Int num_shards = 40
    Int scatter_intervals_break = 10000000 # Maximal resolution for scattering intervals
    File? override_target_intervals  # Override default genome-specific target intervals
    String? intervals_string

    # Make examples args
    Float min_fraction_hmer_indels = 0.12
    Float min_fraction_non_hmer_indels = 0.06
    Float min_fraction_snps = 0.12
    Float min_fraction_single_strand_non_snps = 0.15
    Int min_read_count_snps = 2
    Int min_read_count_hmer_indels = 2
    Int min_read_count_non_hmer_indels = 2
    Int min_base_quality = 5
    Int min_mapping_quality = 5
    Int min_hmer_plus_one_candidate = 7
    Int max_reads_per_partition = 1500
    Int dbg_min_base_quality = 0 # Minimal base quality during the assembly process
    Boolean prioritize_alt_supporting_reads = false
    Int active_areas_min_base_quality = 5
    Boolean prioritize_high_quality_reads = true
    Boolean trim_soft_clips = true
    Float p_error = 0.005
    Int? gq_resolution_override
    Array[Int]? gq_bins
    Boolean? gvcf_disable_blocking_override
    Int? hcr_gq_threshold_override
    Array[Int] optimal_coverages = [ 50 ]
    Boolean cap_at_optimal_coverage = false
    Boolean output_realignment = false
    Boolean single_strand_filter = false
    Boolean keep_duplicates
    Boolean add_ins_size_channel = true
    String? make_examples_image_encoding
    String? ug_make_examples_extra_args
    Boolean log_make_examples_progress = false
    Boolean normalize_strand_bias
    Array[Float]? strand_bias_normalization_thresholds

    File? germline_vcf
    File? pangenome_haplotypes
    File? pangenome_haplotypes_index
    File? haplotype_alignment_reference_fasta
    File? haplotype_alignment_reference_fasta_index
    String? haplotype_minimap_extra_args

    # Haplotype sampling parameters (required if run_haplotype_sampling is true)
    File? ref_gbz_for_haplotypes
    File? ref_hapl
    Int? num_haplotypes
    Boolean? include_reference_in_haplotypes
    Boolean? diploid_sampling_in_haplotypes

    # Background files (for somatic calling)
    Array[File] background_cram_files = []
    Array[File] background_cram_index_files = []

    # call_variants inference args
    File? model_onnx
    File? model_serialized
    File? model_serialized_second_pass
    #@wv defined(model_onnx) or defined(model_serialized)
    #@wv ensemble_size >= 2 -> (defined(model_onnx) or defined(model_serialized_second_pass))
    #@wv defined(model_serialized_second_pass) -> ensemble_size >= 2
    #@wv ensemble_size >= 2 -> (strong_call_threshold > 0 and strong_call_threshold <= 1)
    Int? optimization_level
    Boolean output_call_variants_tfrecords = false
    Boolean run_ploidy_estimation = false
    Array[String] sex_chromosomes = ["chrX", "chrY", "X", "Y"]
    
    # call_variants second-pass inference args
    Float strong_call_threshold = 0.995
    Int ensemble_size = 0 # Values <= 1 disable the second pass; values >= 2 set GPU ensemble k or local subpasses
    Int ensemble_reference_rows = 5

    # PostProcessing args
    Int min_variant_quality_hmer_indels = 5
    Int min_variant_quality_non_hmer_indels = 0
    Int min_variant_quality_snps = 0
    Int min_variant_quality_exome_hmer_indels = 20
    Int hard_qual_filter = 1
    Float? allele_frequency_ratio
    Float? h_indel_vaf_to_pass
    Float? h_indel_allele_frequency_ratio
    String ug_post_processing_extra_args = ""

    # Runs-of-homozygosity args
    Boolean run_roh = false
    File? roh_blacklist_override
    Float roh_af_default = 0.6

    String dummy_input_for_call_caching = ""

    # Annotation args
    String? input_flow_order
    Array[File]? annotation_intervals
    File? ref_dbsnp
    File? ref_dbsnp_index

    # Runtime args
    Float? ug_make_examples_memory_override
    Int? ug_make_examples_cpus_override
    Int preemptible_tries = 1
    Int? ug_call_variants_extra_mem
    String? call_variants_gpu_type_override
    Int call_variants_gpus = 1
    Int call_variants_cpus = 8
    Int call_variants_threads = 8
    Int call_variants_uncompr_buf_size_gb = 1
    Boolean? no_address_override

    # Used for running on other clouds (aws)
    String? cloud_provider_override
    File? monitoring_script_input


   # winval validations
   #@wv not(" " in base_file_name or "#" in base_file_name or ',' in base_file_name)
   #@wv min_fraction_hmer_indels <= 1.1 and min_fraction_hmer_indels >= 0
   #@wv min_fraction_non_hmer_indels <= 1.1 and min_fraction_non_hmer_indels >= 0
   #@wv min_fraction_snps <= 1.1 and min_fraction_snps >= 0
   #@wv min_fraction_single_strand_non_snps <= 1.1 and min_fraction_single_strand_non_snps >= 0
   #@mv min_read_count_snps >= 1
   #@mv min_read_count_hmer_indels >= 1
   #@mv min_read_count_non_hmer_indels >= 1
   #@wv suffix(cram_files) <= {".cram", ".bam"}
   #@wv suffix(cram_index_files) <= {".crai", ".csi", ".bai"}
   #@wv prefix(cram_index_files) == cram_files
   #@wv len(cram_files) >= 0
   #@wv reference_genome in {"hg38", "b37", "hg38_taps", "hg38_nist_v3", "hg38_nist_v3_with_decoy", "hg38_no_alt", "mm10", "mm39"}
   #@wv len(background_cram_files) == len(background_cram_index_files)
   #@wv len(background_cram_files) > 0 ->  suffix(background_cram_files) <= {".cram", ".bam"}
   #@wv len(background_cram_files) > 0 ->  suffix(background_cram_index_files) <= {".crai", ".csi", ".bai"}
   #@wv len(optimal_coverages) == 1 + (len(background_cram_files) > 0)
   #@wv is_somatic -> len(background_cram_files) > 0
   #@wv is_somatic -> defined(allele_frequency_ratio)
   #@wv defined(pangenome_haplotypes) <-> defined(pangenome_haplotypes_index)
   #@wv defined(haplotype_alignment_reference_fasta) <-> defined(haplotype_alignment_reference_fasta_index)
   #@wv defined(pangenome_haplotypes) -> defined(num_haplotypes)
   #@wv defined(num_haplotypes) -> num_haplotypes > 0
   #@wv defined(gq_bins) -> not defined(gq_resolution_override)
   #@wv defined(gq_resolution_override) -> not defined(gq_bins)
   #@wv defined(gvcf_disable_blocking_override) and gvcf_disable_blocking_override -> make_gvcf
   #@wv run_haplotype_sampling and not defined(pangenome_haplotypes) -> defined(ref_gbz_for_haplotypes)
   #@wv run_haplotype_sampling and not defined(pangenome_haplotypes) -> defined(ref_hapl)
   #@wv run_haplotype_sampling and not defined(pangenome_haplotypes) -> defined(num_haplotypes)
   #@wv run_haplotype_sampling and not defined(pangenome_haplotypes) -> defined(diploid_sampling_in_haplotypes)
   #@wv run_haplotype_sampling and not defined(pangenome_haplotypes) -> defined(include_reference_in_haplotypes)
   #@wv run_roh and not defined(roh_blacklist_override) -> reference_genome in {"hg38", "b37", "hg38_nist_v3", "hg38_nist_v3_with_decoy", "hg38_no_alt"}
   #@wv run_roh -> roh_af_default > 0 and roh_af_default < 1
   #@wv run_ploidy_estimation -> reference_genome in {"hg38", "b37", "hg38_taps", "hg38_nist_v3", "hg38_nist_v3_with_decoy", "hg38_no_alt"}
  }
  meta {
      description:"Performs variant calling on an input cram, using a re-write of (DeepVariant)[https://www.nature.com/articles/nbt.4235] which is adapted for Ultima Genomics data. There are three stages to the variant calling: (1) make_examples - Looks for “active regions” with potential candidates. Within these regions, it performs local assembly (haplotypes), re-aligns the reads, and defines candidate variant. Images of the reads in the vicinity of the candidates are saved as protos in a tfrecord format. (2) call_variants - Collects the images from make_examples and uses a deep learning model to infer the statistics of each variant (i.e. quality, genotype likelihoods etc.). (3) post_process - Uses the output of call_variants to generate a vcf and annotates it."
      author: "Ultima Genomics"
      WDL_AID: {
          exclude: ["pipeline_version",
              "cloud_provider_override",
              "monitoring_script_input",
              "dummy_input_for_call_caching",
              "UGPostProcessing.disk_size",
              "MergeRealignedCrams.cache_tarball",
              "Glob.glob",
              "QCReport.disk_size",
              "UGMakeExamples.count_candidates_with_dvtools",
              "CallVariants.gpu_wait_timeout_min",
              "CallVariants.gpu_final_tier_wait_timeout_min"
          ]}
  }

  parameter_meta {
    base_file_name: {
      type: "String",
      help: "Prefix for name of all output files",
      category: "input_required"
    }
    cram_files: {
      type: "Array[File]",
      help: "Input cram files. Multiple files are merged.",
      category: "input_required"
    }
    cram_index_files: {
      type: "Array[File]",
      help: "Input cram index files.",
      category: "input_required"
    }
    background_cram_files: {
      type: "Array[File]",
      help: "Background (normal sample) cram files for somatic calling",
      category: "input_optional"
    }
    background_cram_index_files: {
      type: "Array[File]",
      help: "Background (normal sample) cram index files for somatic calling",
      category: "input_optional"
    }

    reference_genome: {
      type: "String",
      help: "Genome selector: hg38, b37, hg38_taps, hg38_nist_v3, hg38_nist_v3_with_decoy, hg38_no_alt, mm10, mm39. Default to hg38",
      category: "input_optional"
    }
    run_haplotype_sampling: {
      type: "Boolean",
      help: "Whether to run haplotype sampling to create pangenome haplotypes. Default: false",
      category: "param_optional"
    }
    make_gvcf: {
      type: "Boolean",
      help: "Whether to generate a gvcf. Default: False",
      category: "param_required"
    }
    recalibrate_vaf: {
      type: "Boolean",
      help: "Whether to recalculate the variant allele frequency on the PASS variants, improves over the naive VAF calculate of DeepVariant (somatic calling only)",
      category: "param_advanced"
    }
    is_somatic: {
      help: "Enable somatic calling mode, which enables somatic-specific post-processing options",
      category: "param_required"
    }
    num_shards: {
      type: "Int",
      help: "Maximal number of intervals the genome is broken into when parallelizing the make_examples step",
      category: "param_advanced"
    }
    scatter_intervals_break: {
      type: "Int",
      help: "The length of the intervals for parallelization are multiples of scatter_intervals_break. This is also the maximal length of the intervals.",
      category: "param_optional"
    }
    override_target_intervals: {
      type: "File",
      help: "Override default genome-specific target intervals. If not provided, uses genome-specific default intervals.",
      category: "param_optional"
    }
    show_bg_fields: {
      help: "Show background fields in the output vcf. Default: false. Mostly relevant for somatic calling.",
      category: "param_optional"
    }
    intervals_string: {
      type: "String",
      help: "Regions for variant calling, in the format chrom:start-end. Multiple regions are separated by semi-colon. Takes precedence over override_target_intervals.",
      category: "param_optional"
    }
    min_fraction_snps: {
      type: "Float",
      help: "Minimal fraction of reads, that support a snp, required to  generate a candidate variant",
      category: "param_optional"
    }
    min_fraction_hmer_indels: {
      type: "Float",
      help: "Minimal fraction of reads, that support an h-mer indel, required to generate a candidate variant",
      category: "param_optional"
    }
    min_fraction_non_hmer_indels: {
      type: "Float",
      help: "Minimal fraction of reads, that support a non-h-mer indel, required to generate a candidate variant",
      category: "param_optional"
    }
    min_fraction_single_strand_non_snps: {
      help: "In active region detection, in case single_strand_filter is set to true, keep only non snps candidates that have at least min_fraction_single_strand_non_snps fraction",
      category: "param_advanced"
    }
    min_read_count_snps: {
      type: "Int",
      help: "Minimal number of reads, that support a snp, required to  generate a candidate variant",
      category: "param_optional"
    }
    min_read_count_hmer_indels: {
      type: "Int",
      help: "Minimal number of reads, that support an h-mer indel, required to generate a candidate variant",
      category: "param_optional"
    }
    min_read_count_non_hmer_indels: {
      type: "Int",
      help: "Minimal number of reads, that support a non-h-mer indel, required to generate a candidate variant",
      category: "param_optional"
    }
    min_base_quality: {
      type: "Int",
      help: "Minimal base quality for candidate generation",
      category: "param_optional"
    }
    min_mapping_quality: {
      type: "Int",
      help: "Minimum mapping quality for reads to appear in pileup images (input to CNN) and to be considered as supporting an alt-allele in candidate generation",
      category: "param_optional"
    }
    min_hmer_plus_one_candidate: {
       help: "Minimal hmer length, above which more 1-bp insertion candidates are generated, provided they also meet allele frequency conditions",
       category: "param_optional"
    }
    max_reads_per_partition: {
      type: "Int",
      help: "Maximal number of reads that are stored in memory when analyzing an active region",
      category: "param_optional"
    }
    dbg_min_base_quality: {
      type: "Int",
      help: "Minimal base quality for local assembly of haplotypes",
      category: "param_optional"
    }
    prioritize_alt_supporting_reads: {
      type: "Boolean",
      help: "Generate an image with all available alt-supporting reads, and only then add non-supporting reads",
      category: "param_optional"
    }
    active_areas_min_base_quality: {
      type: "Int",
      help: "Minimum base quality for active areas detection",
      category: "param_optional"
    }
    prioritize_high_quality_reads: {
      type: "Boolean",
      help: "When min-mapq=0, add mapq=0 reads last, only filling remaining image capacity after high-mapq reads",
      category: "param_optional"
    }
    trim_soft_clips: {
      type: "Boolean",
      help: "Trim soft-clipped bases from pileup images",
      category: "param_optional"
    }
    p_error: {
      type: "Float",
      help: "Basecalling error for reference confidence model in gvcf",
      category: "param_optional"
    }
    gq_resolution_override: {
      type: "Int",
      help: "Override for gq resolution (default: 5)",
      category: "param_optional"
    }
    gq_bins: {
      type: "Array[Int]",
      help: "GQ bins to use instead of a fixed resolution (overrides gq_resolution)",
      category: "param_optional"
    }
    gvcf_disable_blocking_override: {
      type: "Boolean",
      help: "Disable gVCF reference blocks: output a base-pair-resolution gVCF, one record per position (GT:DP:GQ:PL, unbinned GQ). gq_resolution_override and gq_bins are ignored. Much larger output (~35 GB for 30x WG). Requires make_gvcf. Default: false",
      category: "param_optional"
    }
    hcr_gq_threshold_override: {
      type: "Int",
      help: "Minimum GQ for a gVCF interval to enter the HCR BED, in post-processing and in the chrX/Y haploid conversion (default: 20)",
      category: "param_optional"
    }
    optimal_coverages: {
      type: "Array[Int]",
      help: "Each sample is downsampled to the \"optimal coverage\" (dictated by the coverage of the training set). Downsampling method is determined by cap_at_optimal_coverage.",
      category: "param_advanced"
    }
    cap_at_optimal_coverage: {
      type: "Boolean",
      help: "Defines downsampling behavior. When false, then the reads are downsampled such that the average coverage equals \"optimal coverage\". When true, each position is downsampled to \"optimal coverage\".",
      category: "param_advanced"
    }
    output_realignment: {
      type: "Boolean",
      help: "Output haplotypes and re-aligned reads to a bam file. Default: false.",
      category: "param_optional"
    }
    single_strand_filter : {
      type: "Boolean",
      help: "Whether to filter out non snp candidates that are on a single strand. Reduces the number of candidates and hence the cost. Most useful for somatic calling.",
      category: "param_advanced"
    }
    normalize_strand_bias: {
      type: "Boolean",
      help: "Whether to normalize the strand bias in the images. This is useful for WES calling, where target enrichment may introduce strand bias between alleles.",
      category: "param_advanced"
    }
    strand_bias_normalization_thresholds: {
      type: "Array[Float]",
      help: "Thresholds for strand bias normalization. The first value is the lowest strand bias (further from 1:1) to normalize, the second value is the highest strand bias (closest to 1:1) to normalize",
      category: "param_advanced"
    } 
    keep_duplicates : {
      type: "Boolean",
      help: "Keep duplicated reads in the images. Do not use in high depth samples (e.g. WES).",
      category: "param_advanced"
    }
    add_ins_size_channel : {
      type: "Boolean",
      help: "Use a channel with the insertion size (depends on the model).",
      category: "param_advanced"
    }
    make_examples_image_encoding: {
      type: "String",
      help: "Pileup image encoding written by make_examples: compact (lossless, smaller and faster) or raw. Optional, default compact. call_variants reads both",
      category: "param_advanced"
    }
    ug_make_examples_extra_args: {
      help: "Additional arguments for make-examples tool",
      category: "param_optional"
    }
    log_make_examples_progress: {
      help: "Cause make_examples to output detailed progress information (for debugging)",
      category: "param_optional"
    }
    germline_vcf:{
      help: "Germline vcf file in order to generate haplotypes that incorporate germline variants",
      category: "param_optional"
    }
    pangenome_haplotypes: {
        category: "param_optional",
        help: "Optional pangenome haplotypes cram file"
    }
    pangenome_haplotypes_index: {
        category: "param_optional",
        help: "Optional pangenome haplotypes cram index file"
    }
    haplotype_alignment_reference_fasta: {
        category: "ref_optional",
        help: "Reference FASTA that haplotype sampling aligns the sampled haplotypes to (default: the main reference). Use the reference the model's training haplotypes were aligned to (e.g. GRCh38_GIABv3.fasta)"
    }
    haplotype_alignment_reference_fasta_index: {
        category: "ref_optional",
        help: "Index (.fai) of haplotype_alignment_reference_fasta"
    }
    haplotype_minimap_extra_args: {
        category: "param_optional",
        help: "Extra minimap2 arguments for haplotype sampling, appended after -x asm5 (default: '-A2 -B6 -O6 -E1', the make_examples --haps-sw-params 10,-128,-30,-30,-5 scoring divided by 5). Set to '' for the plain asm5 scoring"
    }
    ref_gbz_for_haplotypes: {
        category: "ref_optional",
        help: "Pangenome GBZ index file for haplotype sampling (required if run_haplotype_sampling is true and pangenome_haplotypes is not provided)"
    }
    ref_hapl: {
        category: "ref_optional",
        help: "Pre-computed haplotype index file (.hapl) for haplotype sampling (required if run_haplotype_sampling is true and pangenome_haplotypes is not provided)"
    }
    num_haplotypes: {
        type: "Int",
        help: "Number of haplotypes in the pangenome haplotype CRAM. Also determines the haplotype band height in the pileup image.",
        category: "param_optional"
    }
    include_reference_in_haplotypes: {
        type: "Boolean",
        help: "Include the reference sequence in the sampled haplotypes",
        category: "param_optional"
    }
    diploid_sampling_in_haplotypes: {
        type: "Boolean",
        help: "Use diploid sampling strategy for haplotype selection",
        category: "param_optional"
    }
    model_onnx: {
      help: "ONNX model used to build the TensorRT engine. Required unless model_serialized is supplied (and, if ensemble_size >= 2, unless model_serialized_second_pass is). Ensemble mode is derived from it.",
      category: "ref_optional"
    }
    model_serialized: {
      help: "Prebuilt TensorRT first-pass engine matching the model, GPU and TensorRT version. Takes precedence over model_onnx for the first pass. For local second-pass subpasses (non-GPU-ensemble model) the same engine is reused for the second pass.",
      category: "ref_optional"
    }
    model_serialized_second_pass: {
      help: "Prebuilt TensorRT second-pass engine of a GPU ensemble model, built for k = ensemble_size on the same GPU/TensorRT version as model_serialized. Requires ensemble_size >= 2.",
      category: "ref_optional"
    }
    optimization_level: {
      type: "Int",
      help: "TensorRT builder optimization level (0-5) used by call_variants when building the engine. Defaults to 1 for germline and 5 for somatic runs.",
      category: "param_optional"
    }
    output_call_variants_tfrecords: {
      help: "Output TFRecords produced by call_variants",
      category: "param_optional"
    }
    run_ploidy_estimation: {
      help: "Run VCF-based ploidy estimation and chrX/Y haploid conversion for germline samples. Default: false; enabled by germline use cases.",
      category: "param_optional"
    }
    sex_chromosomes: {
      help: "Sex chromosome names to exclude from autosomal ploidy baseline and to convert to haploid outside the PARs for XY samples. Defaults support chr-prefixed and non-prefixed human references.",
      type: "Array[String]",
      category: "param_optional"
    }
    min_variant_quality_snps: {
      help: "Minimal snp variant quality in order to be labeled as PASS",
      category: "param_optional"
    }
    min_variant_quality_hmer_indels: {
      help: "Minimal h-mer indel quality in order to be labeled as PASS",
      category: "param_optional"
    }
    min_variant_quality_non_hmer_indels: {
      help: "Minimal non-h-mer indel quality in order to be labeled as PASS",
      category: "param_optional"
    }
    min_variant_quality_exome_hmer_indels: {
      help: "Minimal non-h-mer indel quality in order to be labeled as PASS",
      category: "param_optional"
    }
    allele_frequency_ratio: {
        type: "Float",
        help: "Minimal ratio between the allele frequency in tumor and normal for non h indels and snvs, for vcf filtering",
        category: "param_optional"
    }
    h_indel_vaf_to_pass: {
        type: "Float",
        help: "Minimal variant allele frequency for h-indels to not filter out by allele frequency ratio",
        category: "param_optional"
    }
    h_indel_allele_frequency_ratio: {
        type: "Float",
        help: "Minimal ratio between the allele frequency in tumor and normal for h-indels for vcf filtering",
        category: "param_optional"
    }
    hard_qual_filter: {
        help: "Any variant with QUAL < hard_qual_filter will be discarded from the VCF file",
        category: "param_optional"
    }
    input_flow_order: {
      help: "Flow order. If not provided, it will be extracted from the CRAM header",
      category: "param_optional"
    }
    annotation_intervals: {
      help: "List of bed files for VCF annotation",
      category: "ref_optional"
    }
    ref_dbsnp: {
      help: "DbSNP vcf for the annotation of known variants",
      category: "ref_optional"
    }
    ref_dbsnp_index: {
      help: "DbSNP vcf index",
      category: "ref_optional"
    }
    ug_post_processing_extra_args: {
      help: "Additional arguments for post-processing",
      category: "param_optional"
    }
    run_roh: {
      help: "Whether to call runs of homozygosity (ROH). Enabled by default in the germline WGS use-cases, off otherwise. Requires a reference genome that has a roh_blacklist resource (the hg38 builds and b37) unless roh_blacklist_override is given",
      type: "Boolean",
      category: "param_optional"
    }
    roh_blacklist_override: {
      help: "BED of alignment-artefact regions to exclude from the reported runs of homozygosity, overriding the genome default (ENCODE blacklist v2)",
      type: "File",
      category: "ref_optional"
    }
    roh_af_default: {
      help: "Alternate allele frequency assumed for every marker by the ROH caller, in place of a population frequency table",
      type: "Float",
      category: "param_optional"
    }
    ug_make_examples_memory_override: {
      help: "Memory override for make_examples step",
      category: "param_advanced"
    }
    ug_make_examples_cpus_override: {
      help: "CPU number override for make_examples step",
      category: "param_advanced"
    }
    preemptible_tries: {
      help: "Number of preemptible tries",
      category: "param_advanced"
    }
    no_address_override: {
      help: "Whether to disable assigning external IP addresses to VMs (relevant for Google)",
      category: "param_advanced"
    }
    monitoring_script_input: {
      help: "Monitoring script override for AWS HealthOmics workflow templates multi-region support",
      type: "File",
      category: "input_optional"
    }
    call_variants_uncompr_buf_size_gb: {
      help: "Memory-sizing factor in GB per inference thread. It is retained for task memory allocation and is not passed to call_variants.",
      category: "param_optional"
    }
    ug_call_variants_extra_mem: {
      help: "Additional task memory in GB for call_variants",
      category: "param_advanced"
    }
    call_variants_gpu_type_override: {
      help: "Pin AWS HealthOmics UGCallVariants to a single GPU tier (e.g. 'nvidia-tesla-t4', 'nvidia-tesla-a10g', 'nvidia-l4') instead of the L4->A10G->T4 fallback cascade; the pinned tier is retried up to 3 times for capacity. Leave unset for automatic fallback.",
      category: "param_optional"
    }
    call_variants_gpus: {
      help: "Number of GPUs for call_variants",
      category: "param_optional"
    }
    call_variants_cpus: {
      help: "Number of CPUs for call_variants",
      category: "param_optional"
    }
    call_variants_threads: {
      help: "Number of decompression threads for call_variants",
      category: "param_optional"
    }
    nvidia_smi_log: {
      help: "Nvidia System Management (nvidia-smi) log",
      category: "output"
    }
    output_vcf: {
      help: "Called variants in vcf format",
      category: "output"
    }
    output_vcf_index: {
      help: "vcf index",
      category: "output"
    }
    vcf_no_ref_calls: {
      help: "Called variants without reference calls",
      type: "File",
      category: "output"
    }
    vcf_no_ref_calls_index: {
      help: "vcf without references calls index",
      type: "File",
      category: "output"
    }
    roh_tsv: {
      help: "Runs of homozygosity, as the regions tsv of bcftools roh",
      type: "File",
      category: "output"
    }
    call_variants_output_tfrecords: {
      help: "The tfrecords that call_variants outputs",
      category: "output"
    }
    output_gvcf: {
      help: "Variant in each position (gvcf file)",
      category: "output"
    }
    output_gvcf_index: {
      help: "gvcf index",
      category: "output"
    }
    output_gvcf_hcr: {
      help: "HCR file - callability regions BED file defined from the gVCF",
      category: "output"
    }
    realigned_cram: {
      help: "Realigned reads cram from make_examples",
      category: "output"
    }
    realigned_cram_index: {
      help: "Realigned CRAM index",

      category: "output"
    }
    flow_order: {
      help: "Flow order",
      type: "String",
      category: "output"
    }
    report_html: {
      help: "QC report html",
      type: "File",
      category: "output"
    }
    qc_h5: {
      help: "QC stats in h5 file format",
      type: "File",
      category: "output"
    }
    qc_metrics_h5: {
      help: "QC stats in specific format for UGDV workflow",
      type: "File",
      category: "output"
    }
    custom_annotation_names: {
      help: "List of custom annotations added to the VCF by postprocessing (currently only through the annotation_intervals)",
      type: "Array[String]",
      category: "output"
    }
    num_candidates: {
      help: "First-pass candidate count reported by call_variants",
      type: "File",
      category: "output"
    }
    num_candidates_as_int: {
      help: "First-pass candidate count reported by call_variants (as an integer)",
      type: "Int",
      category: "output"
    }
    ploidy_report: {
      help: "Human-readable genome ploidy report with sex karyotype, per-chromosome ploidy, and BAF summary when available",
      type: "File?",
      category: "output"
    }

    strong_call_threshold: {
      type: "Float",
      help: "call_variants second-pass threshold, used only when ensemble_size >= 2, where it must satisfy 0 < threshold <= 1. Inputs whose maximal probability is <= this threshold are re-evaluated; higher-scoring inputs keep their first-pass result.",
      category: "param_optional"
    }
    ensemble_size: {
      type: "Int",
      help: "Enables second-pass (ensemble) inference when >= 2 (<= 1 disables). GPU ensemble model (ONNX with 'ensemble_k' input): ensemble k (max 20); otherwise: number of local shuffled second-pass subpasses.",
      category: "param_optional"
    }
    ensemble_reference_rows: {
      type: "Int", 
      help: "Reference rows per band, passed to call_variants as --second-pass-reference-lines",
      category: "param_optional"
    }
  }
  String cloud_provider = select_first([cloud_provider_override, 'gcp'])
  Float ug_make_examples_memory = select_first([ug_make_examples_memory_override, 4])
  Int ug_make_examples_cpus = select_first([ug_make_examples_cpus_override, 2])
  Boolean no_address = select_first([no_address_override, true])

  # UGCallVariants HealthOmics GPU cascade: L4 (20 min) -> A10G (20 min) -> T4 (no timeout).
  # Override pins one tier; the task requires a 3-entry list, so we repeat it (~3 retries on that tier).
  String single_gpu_tier = select_first([call_variants_gpu_type_override, ""])
  Array[String] call_variants_gpu_tier_order =
      if defined(call_variants_gpu_type_override)
      then [single_gpu_tier, single_gpu_tier, single_gpu_tier]
      else ["nvidia-l4", "nvidia-tesla-a10g", "nvidia-tesla-t4"]

  call Globals.Globals as Glob
  GlobalVariables global = Glob.global_dockers

  File monitoring_script = select_first([monitoring_script_input, global.monitoring_script])

  call GenomeResourcesLib.GenomeResourcesWorkflow as GenomeResources

  References references = object {
    ref_fasta: GenomeResources.resources[reference_genome].ref_fasta,
    ref_fasta_index: GenomeResources.resources[reference_genome].ref_fasta_index,
    ref_dict: GenomeResources.resources[reference_genome].ref_dict
  }

  File? exome_intervals = GenomeResources.resources[reference_genome].exome_intervals

  # Get target intervals: use override if provided, otherwise use genome-specific default
  File target_intervals = select_first([override_target_intervals, GenomeResources.resources[reference_genome].efficient_dv_target_intervals])

  if (defined(intervals_string)){
    call UGGeneralTasks.IntervalListFromString{
      input:
        intervals_string = select_first([intervals_string]),
        ref_fai = references.ref_fasta_index,
        ref_dict = references.ref_dict,
        disk_size = 1,
        preemptible_tries = preemptible_tries,
        docker = global.ubuntu_docker,
        monitoring_script = monitoring_script,
        no_address = no_address
    }
  }

  File interval_list = select_first([IntervalListFromString.interval_list, target_intervals])

  String output_prefix = base_file_name #basename(cram_files[0], ".cram")

   call UGGeneralTasks.IntervalListTotalLength as CallingIntervalsLength {
      input:
        interval_list = interval_list,
        docker = global.ubuntu_docker,
        no_address = no_address,
        monitoring_script = monitoring_script
    }

  call UGGeneralTasks.FastaLengthFromIndex as GenomeSize {
      input:
        fasta_index = references.ref_fasta_index,
        docker = global.ubuntu_docker,
        no_address = no_address,
        monitoring_script = monitoring_script
  }

  call UGGeneralTasks.ScatterIntervalList as ScatterIntervalList{
    input:
      interval_list = interval_list,
      scatter_count = num_shards,
      break_bands_at_multiples_of = scatter_intervals_break,
      dummy_input_for_call_caching = dummy_input_for_call_caching,
      docker = global.broad_gatk_docker,
      no_address = no_address,
      monitoring_script = monitoring_script
  }

  call UGDVTasks.GenerateQuickCoverageBed {
    input:
      target_intervals = interval_list,
      ref_dict = references.ref_dict,
      docker = global.broad_gatk_docker,
      monitoring_script = monitoring_script,
      preemptible_tries = preemptible_tries,
      num_points = 2000
  }

  call UGGeneralTasks.CalculateCoverage {
    input:
      ref = references.ref_fasta,
      ref_index = references.ref_fasta_index,
      ref_dict = references.ref_dict,
      crams = cram_files,
      cram_indices = cram_index_files,
      quick_coverage_bed = GenerateQuickCoverageBed.quick_coverage_bed,
      cloud_provider = cloud_provider,
      docker = global.broad_gatk_docker,
      monitoring_script = monitoring_script,
      preemptible_tries = preemptible_tries
  }

  if (length(background_cram_files) > 0) {
    call UGGeneralTasks.CalculateCoverage as CalculateBackgroundCoverage {
      input:
        ref = references.ref_fasta,
        ref_index = references.ref_fasta_index,
        ref_dict = references.ref_dict,
        crams = background_cram_files,
        cram_indices = background_cram_index_files,
        quick_coverage_bed = GenerateQuickCoverageBed.quick_coverage_bed,
        cloud_provider = cloud_provider,
        docker = global.broad_gatk_docker,
        monitoring_script = monitoring_script,
        preemptible_tries = preemptible_tries
    }
  }

  if (run_haplotype_sampling && !defined(pangenome_haplotypes)) {
      call HSampling.HaplotypeSampling as HaplotypeSampling {
          input:
              input_cram_bam_list = cram_files,
              cram_reference_fasta = references.ref_fasta,
              cram_reference_fasta_index = references.ref_fasta_index,
              gbz_file = select_first([ref_gbz_for_haplotypes]),
              hapl_file = select_first([ref_hapl]),
              num_haplotypes = select_first([num_haplotypes]),
              include_reference = select_first([include_reference_in_haplotypes]),
              diploid_sampling =  select_first([diploid_sampling_in_haplotypes]),
              alignment_reference_fasta = select_first([haplotype_alignment_reference_fasta, references.ref_fasta]),
              alignment_reference_fasta_index = select_first([haplotype_alignment_reference_fasta_index, references.ref_fasta_index]),
              minimap_extra_args = haplotype_minimap_extra_args,
              sample_name = base_file_name
      }
  }

  # Select pangenome haplotypes: use HaplotypeSampling output if generated, otherwise use input
  File? pangenome_haplotypes_to_use = if defined(HaplotypeSampling.output_cram) then HaplotypeSampling.output_cram else pangenome_haplotypes
  File? pangenome_haplotypes_index_to_use = if defined(HaplotypeSampling.output_cram_index) then HaplotypeSampling.output_cram_index else pangenome_haplotypes_index

  # Derive band heights consistently from ensemble_reference_rows
  Int main_band_height = 100  # total height of the main pileup band (read rows + reference rows)
  Int max_pileup_read_rows = main_band_height - ensemble_reference_rows  # 95 when ref_rows=5

  # Only pass --haps-height when num_haplotypes is explicitly set.
  # When undefined, don't pass the flag — the tool uses full band by default.
  Boolean use_custom_haps_height = defined(num_haplotypes) && select_first([num_haplotypes, 0]) > 0
  if (use_custom_haps_height) {
    Int raw_haps = select_first([num_haplotypes]) * 2
    Int computed_haps_read_rows = if raw_haps > 50 then max_pileup_read_rows else raw_haps
  }
  # hap_band_total_height for sample_heights: custom height + ref rows, or full main_band_height
  Int hap_band_total_height = select_first([computed_haps_read_rows, max_pileup_read_rows]) + ensemble_reference_rows

  Int gq_resolution = select_first([gq_resolution_override, 5])
  Boolean gvcf_disable_blocking = select_first([gvcf_disable_blocking_override, false])
  Int hcr_gq_threshold = select_first([hcr_gq_threshold_override, 20])
  scatter (interval in ScatterIntervalList.out){
    call UGDVTasks.UGMakeExamples {
      input:
        interval = interval,
        total_number_of_shards = ScatterIntervalList.interval_count,
        overall_calling_regions_length = CallingIntervalsLength.interval_list_length,
        is_somatic = is_somatic,
        genome_length = GenomeSize.fasta_length,
        references = references,
        cram_files = cram_files,
        cram_index_files = cram_index_files,
        background_cram_files = background_cram_files,
        background_cram_index_files = background_cram_index_files,
        median_coverage = CalculateCoverage.median_coverage,
        background_median_coverage = select_first([CalculateBackgroundCoverage.median_coverage, 0]),
        germline_vcf = germline_vcf,
        pangenome_haplotypes = pangenome_haplotypes_to_use,
        pangenome_haplotypes_index = pangenome_haplotypes_index_to_use,
        haps_height = computed_haps_read_rows,
        min_base_quality = min_base_quality,
        min_mapq = min_mapping_quality,
        min_read_count_snps = min_read_count_snps,
        min_read_count_hmer_indels = min_read_count_hmer_indels,
        min_read_count_non_hmer_indels = min_read_count_non_hmer_indels,
        min_fraction_snps = min_fraction_snps,
        min_fraction_hmer_indels = min_fraction_hmer_indels,
        min_fraction_non_hmer_indels = min_fraction_non_hmer_indels,
        min_hmer_plus_one_candidate = min_hmer_plus_one_candidate,
        max_reads_per_partition = max_reads_per_partition,
        assembly_min_base_quality  = dbg_min_base_quality,
        make_gvcf = make_gvcf,
        p_error = p_error,
        gq_resolution = gq_resolution,
        gq_bins = gq_bins,
        gvcf_disable_blocking = gvcf_disable_blocking,
        single_strand_filter = single_strand_filter,
        min_fraction_single_strand_non_snps = min_fraction_single_strand_non_snps,
        keep_duplicates = keep_duplicates,
        add_ins_size_channel = add_ins_size_channel,
        image_encoding = select_first([make_examples_image_encoding, "compact"]),
        extra_args = ug_make_examples_extra_args,
        prioritize_alt_supporting_reads = prioritize_alt_supporting_reads,
        active_areas_min_base_quality = active_areas_min_base_quality,
        prioritize_high_quality_reads = prioritize_high_quality_reads,
        trim_soft_clips = trim_soft_clips,
        normalize_strand_bias = normalize_strand_bias,
        strand_bias_normalization_thresholds = strand_bias_normalization_thresholds,
        log_progress = log_make_examples_progress,
        docker = global.ug_make_examples_docker,
        optimal_coverages = optimal_coverages,
        cap_at_optimal_coverage = cap_at_optimal_coverage,
        output_realignment = output_realignment,
        monitoring_script = monitoring_script,
        preemptible_tries = preemptible_tries,
        memory = ug_make_examples_memory,
        cpu = ug_make_examples_cpus,
        cloud_provider = cloud_provider,
        no_address = no_address
    }
  }

  Array[File] examples_array = flatten(UGMakeExamples.output_examples)

  call UGDVTasks.UGCallVariants as CallVariants{
    input:
      examples = examples_array,
      model_onnx = model_onnx,
      model_serialized = model_serialized,
      model_serialized_second_pass = model_serialized_second_pass,
      docker = global.ug_call_variants_docker,
      call_variants_uncompr_buf_size_gb = call_variants_uncompr_buf_size_gb,
      gpu_tier_order = call_variants_gpu_tier_order,
      num_gpus = call_variants_gpus,
      num_cpus = call_variants_cpus,
      num_threads = call_variants_threads,
      monitoring_script = monitoring_script,
      call_variants_extra_mem = ug_call_variants_extra_mem,
      optimization_level = optimization_level,
      is_somatic = is_somatic,
      no_address = no_address,
      ensemble_size = ensemble_size,
      strong_call_threshold = strong_call_threshold,
      reference_rows = ensemble_reference_rows,
      sample_heights = if defined(pangenome_haplotypes_to_use) then [main_band_height, hap_band_total_height]
                       else if length(background_cram_files) > 0 then [main_band_height, main_band_height]
                       else [main_band_height]
  }

  if (make_gvcf){
    Array[File] gvcf_records = select_all(flatten(UGMakeExamples.gvcf_records))
  }

  call UGGeneralTasks.ExtractSampleNameFlowOrder as ExtractSampleNameFlowOrder{
      input:
      input_bam         = cram_files[0],
      monitoring_script = monitoring_script,
      preemptible_tries = preemptible_tries,
      docker            = global.broad_gatk_docker,
      references         = references,
      no_address        =  true,
      cloud_provider_override = cloud_provider_override
  }

  String flow_order_ = select_first([input_flow_order, ExtractSampleNameFlowOrder.flow_order])
  Array[File] cram_files_for_post_processing = if recalibrate_vaf then cram_files else []
  Array[File] cram_index_files_for_post_processing = if recalibrate_vaf then cram_index_files else []
  Array[File] background_cram_files_for_post_processing = if  recalibrate_vaf then background_cram_files else []
  Array[File] background_cram_index_files_for_post_processing = if recalibrate_vaf then background_cram_index_files else []
  
  
  call UGDVTasks.UGPostProcessing {
    input:
      called_records = CallVariants.output_records,
      cram_files = cram_files_for_post_processing,
      cram_index_files = cram_index_files_for_post_processing,
      background_cram_files = background_cram_files_for_post_processing,
      background_cram_index_files = background_cram_index_files_for_post_processing,
      gvcf_records = gvcf_records,
      make_gvcf    = make_gvcf,
      gvcf_disable_blocking = gvcf_disable_blocking,
      hcr_gq_threshold = hcr_gq_threshold,
      recalibrate_vaf = recalibrate_vaf,
      is_somatic = is_somatic,
      ref = references.ref_fasta,
      ref_index = references.ref_fasta_index,
      flow_order = flow_order_,
      exome_intervals = exome_intervals,
      annotation_intervals = annotation_intervals,
      min_variant_quality_exome_hmer_indels = min_variant_quality_exome_hmer_indels,
      min_variant_quality_hmer_indels = min_variant_quality_hmer_indels,
      min_variant_quality_non_hmer_indels = min_variant_quality_non_hmer_indels,
      min_variant_quality_snps = min_variant_quality_snps,
      qual_filter = hard_qual_filter,
      show_bg_fields = show_bg_fields,
      docker = global.ug_make_examples_docker,
      output_prefix = output_prefix,
      dbsnp = ref_dbsnp,
      dbsnp_index = ref_dbsnp_index,
      extra_args = ug_post_processing_extra_args,
      monitoring_script = monitoring_script,
      no_address = no_address
  }

  if (output_realignment){
    call UGGeneralTasks.MergeCramFiles as MergeRealignedCrams{
      input:
        monitoring_script = monitoring_script,
        crams = UGMakeExamples.realigned_cram,
        output_base_name = output_prefix + "_realign",
        sample_name = "realigned",
        references = references,
        docker = global.broad_gatk_docker,
        no_address = no_address,
        cpus = 4,
        preemptible_tries = preemptible_tries
    }
  }

  File raw_output_vcf = UGPostProcessing.vcf_file
  File raw_output_vcf_index = UGPostProcessing.vcf_index

  if (length(background_cram_files) > 0) {
    call PostProcesTasks.ApplyAlleleFrequencyRatioFilter {
      input:
          input_vcf = raw_output_vcf,
          af_ratio = select_first([allele_frequency_ratio]),
          h_indel_vaf_to_pass = h_indel_vaf_to_pass,
          h_indel_vaf_ratio_to_pass = h_indel_allele_frequency_ratio,
          final_vcf_base_name = base_file_name,
          monitoring_script = monitoring_script,
          ugbio_filtering_docker =  global.ugbio_filtering_docker,
          no_address = no_address
    } 
  }


  if (run_ploidy_estimation && !is_somatic) {
    File par_regions = select_first([GenomeResources.resources[reference_genome].par_regions])
    File? ploidy_exclude_regions = GenomeResources.resources[reference_genome].ploidy_exclude_regions

    call PloidyTasks.EstimatePloidyFromVcf as EstimatePloidyTask {
      input:
        input_vcf = raw_output_vcf,
        input_vcf_index = raw_output_vcf_index,
        sample_id = ExtractSampleNameFlowOrder.sample_name,
        sex_chromosomes = sex_chromosomes,
        ploidy_exclude_regions_bed = ploidy_exclude_regions,
        docker = global.ugbio_cnv_docker,
        preemptibles = 1,
        monitoring_script = monitoring_script
    }

    if (select_first([EstimatePloidyTask.karyotype, "UNDETERMINED"]) == "XY") {
      call PostProcesTasks.SuppressHetOnSexChromosomes {
        input:
          input_vcf = raw_output_vcf,
          input_vcf_index = raw_output_vcf_index,
          sample_id = base_file_name,
          par_regions = par_regions,
          ref_fasta = references.ref_fasta,
          ref_fasta_index = references.ref_fasta_index,
          sex_chromosomes = sex_chromosomes,
          input_hcr = UGPostProcessing.gvcf_hcr,
          hcr_gq_threshold = hcr_gq_threshold,
          docker = global.ug_make_examples_docker,
          preemptibles = 1,
          monitoring_script = monitoring_script
      }

      if (make_gvcf) {
        call PostProcesTasks.SuppressHetOnSexChromosomes as SuppressHetOnSexChromosomesGvcf {
          input:
            input_vcf = UGPostProcessing.gvcf_file,
            input_vcf_index = UGPostProcessing.gvcf_file_index,
            input_hcr = UGPostProcessing.gvcf_hcr,
            hcr_gq_threshold = hcr_gq_threshold,
            sample_id = base_file_name,
            par_regions = par_regions,
            ref_fasta = references.ref_fasta,
            ref_fasta_index = references.ref_fasta_index,
            sex_chromosomes = sex_chromosomes,
            docker = global.ug_make_examples_docker,
            preemptibles = 1,
            monitoring_script = monitoring_script
        }
      }
    }
  }

  call PostProcesTasks.RemoveRefCalls as RemoveRefCalls {
       input:
      input_vcf = select_first([SuppressHetOnSexChromosomes.haploid_vcf, ApplyAlleleFrequencyRatioFilter.output_vcf, raw_output_vcf]),
          final_vcf_base_name = base_file_name,
          monitoring_script = monitoring_script,
          bcftools_docker =  global.bcftools_docker,
          no_address = no_address
  }

  if (run_roh) {
    call PostProcesTasks.CallROH as CallROH {
         input:
            input_vcf = RemoveRefCalls.output_vcf,
            input_vcf_index = RemoveRefCalls.output_vcf_index,
            calling_interval_list = interval_list,
            roh_blacklist = select_first([roh_blacklist_override, GenomeResources.resources[reference_genome].roh_blacklist]),
            af_default = roh_af_default,
            output_prefix = output_prefix,
            monitoring_script = monitoring_script,
            docker = global.broad_gatk_docker,
            no_address = no_address
    }
  }

  if (make_gvcf) {
    File gvcf_maybe = select_first([SuppressHetOnSexChromosomesGvcf.haploid_vcf, UGPostProcessing.gvcf_file])
    File gvcf_index_maybe = select_first([SuppressHetOnSexChromosomesGvcf.haploid_vcf_index, UGPostProcessing.gvcf_file_index])
    File gvcf_hcr_maybe = select_first([SuppressHetOnSexChromosomesGvcf.haploid_hcr, UGPostProcessing.gvcf_hcr])
  }

  call UGDVTasks.QCReport {
    input:
      input_vcf = RemoveRefCalls.output_vcf,
      input_vcf_index = RemoveRefCalls.output_vcf_index,
      callable_bed  = gvcf_hcr_maybe,
      karyotype = EstimatePloidyTask.karyotype,
      output_prefix = output_prefix,
      ref = references.ref_fasta,
      docker = global.ug_make_examples_docker,
      monitoring_script = monitoring_script,
      no_address = no_address
  }

  if (output_realignment) {
    File? realigned_cram_maybe = MergeRealignedCrams.output_cram
    File? realigned_cram_index_maybe = MergeRealignedCrams.output_cram_index
  }

  if (output_call_variants_tfrecords) {
    Array[File] call_variants_output_tfrecords_maybe = CallVariants.output_records
  }


  output 
  {
    File nvidia_smi_log     = CallVariants.nvidia_smi_log
    # File output_model_serialized   = UGCallVariants.output_model_serialized # uncomment to output the serilized model
    File output_vcf         = select_first([SuppressHetOnSexChromosomes.haploid_vcf, ApplyAlleleFrequencyRatioFilter.output_vcf, raw_output_vcf])
    File output_vcf_index   = select_first([SuppressHetOnSexChromosomes.haploid_vcf_index, ApplyAlleleFrequencyRatioFilter.output_vcf_index, raw_output_vcf_index])
    File vcf_no_ref_calls   = RemoveRefCalls.output_vcf
    File vcf_no_ref_calls_index = RemoveRefCalls.output_vcf_index
    File? roh_tsv           = CallROH.roh_tsv
    Array[File]? call_variants_output_tfrecords = call_variants_output_tfrecords_maybe
    File? output_gvcf       = gvcf_maybe
    File? output_gvcf_index = gvcf_index_maybe
    File? output_gvcf_hcr   = gvcf_hcr_maybe
    File? realigned_cram    = realigned_cram_maybe
    File? realigned_cram_index = realigned_cram_index_maybe
    String flow_order       = flow_order_
    File report_html        = QCReport.qc_report
    File qc_h5              = QCReport.qc_h5
    File qc_metrics_h5      = QCReport.qc_metrics_h5
    Array[File] num_candidates   = CallVariants.num_candidates
    Int num_candidates_as_int    = CallVariants.num_candidates_as_int
    # Ploidy estimation outputs
    File? ploidy_report          = EstimatePloidyTask.ploidy_report
  }
}
