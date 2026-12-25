# EfficientDV
Performs variant calling on an input cram, using a re-write of (DeepVariant)[https://www.nature.com/articles/nbt.4235] which is adapted for Ultima Genomics data. There are three stages to the variant calling: (1) make_examples - Looks for “active regions” with potential candidates. Within these regions, it performs local assembly (haplotypes), re-aligns the reads, and defines candidate variant. Images of the reads in the vicinity of the candidates are saved as protos in a tfrecord format. (2) call_variants - Collects the images from make_examples and uses a deep learning model to infer the statistics of each variant (i.e. quality, genotype likelihoods etc.). (3) post_process - Uses the output of call_variants to generate a vcf and annotates it.

## Inputs

### Required inputs
<p name="EfficientDV.base_file_name">
        <b>EfficientDV.base_file_name</b><br />
        <i>String </i> &mdash;
         Prefix for name of all output files <br />
</p>
<p name="EfficientDV.cram_files">
        <b>EfficientDV.cram_files</b><br />
        <i>Array[File] </i> &mdash;
         Input cram files. Multiple files are merged. <br />
</p>
<p name="EfficientDV.cram_index_files">
        <b>EfficientDV.cram_index_files</b><br />
        <i>Array[File] </i> &mdash;
         Input cram index files. <br />
</p>

### Required parameters
<p name="EfficientDV.make_gvcf">
        <b>EfficientDV.make_gvcf</b><br />
        <i>Boolean </i> &mdash;
         Whether to generate a gvcf. Default: False <br />
</p>
<p name="EfficientDV.is_somatic">
        <b>EfficientDV.is_somatic</b><br />
        <i>Boolean </i> &mdash;
         Enable somatic calling mode, which enables somatic-specific post-processing options <br />
</p>

### Optional inputs
<p name="EfficientDV.reference_genome">
        <b>EfficientDV.reference_genome</b><br />
        <i>String </i> &mdash;
         Genome selector: hg38, b37, hg38_taps, hg38_nist_v3, hg38_nist_v3_with_decoy, hg38_no_alt, mm10, mm39. Default to hg38 <br />
</p>
<p name="EfficientDV.background_cram_files">
        <b>EfficientDV.background_cram_files</b><br />
        <i>Array[File] </i> &mdash;
         Background (normal sample) cram files for somatic calling <br />
</p>
<p name="EfficientDV.background_cram_index_files">
        <b>EfficientDV.background_cram_index_files</b><br />
        <i>Array[File] </i> &mdash;
         Background (normal sample) cram index files for somatic calling <br />
</p>
<p name="EfficientDV.ScatterIntervalList.convert_to_bed">
        <b>EfficientDV.ScatterIntervalList.convert_to_bed</b><br />
        <i>Boolean? </i> &mdash;
         If true, convert interval_list files to BED format in addition to interval_list format <br />
</p>

### Optional parameters
<p name="EfficientDV.show_bg_fields">
        <b>EfficientDV.show_bg_fields</b><br />
        <i>Boolean </i> &mdash;
         Show background fields in the output vcf. Default: false. Mostly relevant for somatic calling. <br />
</p>
<p name="EfficientDV.run_haplotype_sampling">
        <b>EfficientDV.run_haplotype_sampling</b><br />
        <i>Boolean </i> &mdash;
         Whether to run haplotype sampling to create pangenome haplotypes. Default: false <br />
</p>
<p name="EfficientDV.scatter_intervals_break">
        <b>EfficientDV.scatter_intervals_break</b><br />
        <i>Int </i> &mdash;
         The length of the intervals for parallelization are multiples of scatter_intervals_break. This is also the maximal length of the intervals. <br />
</p>
<p name="EfficientDV.override_target_intervals">
        <b>EfficientDV.override_target_intervals</b><br />
        <i>File? </i> &mdash;
         Override default genome-specific target intervals. If not provided, uses genome-specific default intervals. <br />
</p>
<p name="EfficientDV.intervals_string">
        <b>EfficientDV.intervals_string</b><br />
        <i>String? </i> &mdash;
         Regions for variant calling, in the format chrom:start-end. Multiple regions are separated by semi-colon. Takes precedence over override_target_intervals. <br />
</p>
<p name="EfficientDV.min_fraction_hmer_indels">
        <b>EfficientDV.min_fraction_hmer_indels</b><br />
        <i>Float </i> &mdash;
         Minimal fraction of reads, that support an h-mer indel, required to generate a candidate variant <br />
</p>
<p name="EfficientDV.min_fraction_non_hmer_indels">
        <b>EfficientDV.min_fraction_non_hmer_indels</b><br />
        <i>Float </i> &mdash;
         Minimal fraction of reads, that support a non-h-mer indel, required to generate a candidate variant <br />
</p>
<p name="EfficientDV.min_fraction_snps">
        <b>EfficientDV.min_fraction_snps</b><br />
        <i>Float </i> &mdash;
         Minimal fraction of reads, that support a snp, required to  generate a candidate variant <br />
</p>
<p name="EfficientDV.min_read_count_snps">
        <b>EfficientDV.min_read_count_snps</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support a snp, required to  generate a candidate variant <br />
</p>
<p name="EfficientDV.min_read_count_hmer_indels">
        <b>EfficientDV.min_read_count_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support an h-mer indel, required to generate a candidate variant <br />
</p>
<p name="EfficientDV.min_read_count_non_hmer_indels">
        <b>EfficientDV.min_read_count_non_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support a non-h-mer indel, required to generate a candidate variant <br />
</p>
<p name="EfficientDV.min_base_quality">
        <b>EfficientDV.min_base_quality</b><br />
        <i>Int </i> &mdash;
         Minimal base quality for candidate generation <br />
</p>
<p name="EfficientDV.min_mapping_quality">
        <b>EfficientDV.min_mapping_quality</b><br />
        <i>Int </i> &mdash;
         Minimum mapping quality for reads to appear in pileup images (input to CNN) and to be considered as supporting an alt-allele in candidate generation <br />
</p>
<p name="EfficientDV.min_hmer_plus_one_candidate">
        <b>EfficientDV.min_hmer_plus_one_candidate</b><br />
        <i>Int </i> &mdash;
         Minimal hmer length, above which more 1-bp insertion candidates are generated, provided they also meet allele frequency conditions <br />
</p>
<p name="EfficientDV.max_reads_per_partition">
        <b>EfficientDV.max_reads_per_partition</b><br />
        <i>Int </i> &mdash;
         Maximal number of reads that are stored in memory when analyzing an active region <br />
</p>
<p name="EfficientDV.dbg_min_base_quality">
        <b>EfficientDV.dbg_min_base_quality</b><br />
        <i>Int </i> &mdash;
         Minimal base quality for local assembly of haplotypes <br />
</p>
<p name="EfficientDV.prioritize_alt_supporting_reads">
        <b>EfficientDV.prioritize_alt_supporting_reads</b><br />
        <i>Boolean </i> &mdash;
         Generate an image with all available alt-supporting reads, and only then add non-supporting reads <br />
</p>
<p name="EfficientDV.active_areas_min_base_quality">
        <b>EfficientDV.active_areas_min_base_quality</b><br />
        <i>Int </i> &mdash;
         Minimum base quality for active areas detection <br />
</p>
<p name="EfficientDV.prioritize_high_quality_reads">
        <b>EfficientDV.prioritize_high_quality_reads</b><br />
        <i>Boolean </i> &mdash;
         When min-mapq=0, add mapq=0 reads last, only filling remaining image capacity after high-mapq reads <br />
</p>
<p name="EfficientDV.trim_soft_clips">
        <b>EfficientDV.trim_soft_clips</b><br />
        <i>Boolean </i> &mdash;
         Trim soft-clipped bases from pileup images <br />
</p>
<p name="EfficientDV.p_error">
        <b>EfficientDV.p_error</b><br />
        <i>Float </i> &mdash;
         Basecalling error for reference confidence model in gvcf <br />
</p>
<p name="EfficientDV.gq_resolution_override">
        <b>EfficientDV.gq_resolution_override</b><br />
        <i>Int? </i> &mdash;
         Override for gq resolution (default: 5) <br />
</p>
<p name="EfficientDV.gq_bins">
        <b>EfficientDV.gq_bins</b><br />
        <i>Array[Int]? </i> &mdash;
         GQ bins to use instead of a fixed resolution (overrides gq_resolution) <br />
</p>
<p name="EfficientDV.gvcf_disable_blocking_override">
        <b>EfficientDV.gvcf_disable_blocking_override</b><br />
        <i>Boolean? </i> &mdash;
         Disable gVCF reference blocks: output a base-pair-resolution gVCF, one record per position (GT:DP:GQ:PL, unbinned GQ). gq_resolution_override and gq_bins are ignored. Much larger output (~35 GB for 30x WG). Requires make_gvcf. Default: false <br />
</p>
<p name="EfficientDV.hcr_gq_threshold_override">
        <b>EfficientDV.hcr_gq_threshold_override</b><br />
        <i>Int? </i> &mdash;
         Minimum GQ for a gVCF interval to enter the HCR BED, in post-processing and in the chrX/Y haploid conversion (default: 20) <br />
</p>
<p name="EfficientDV.output_realignment">
        <b>EfficientDV.output_realignment</b><br />
        <i>Boolean </i> &mdash;
         Output haplotypes and re-aligned reads to a bam file. Default: false. <br />
</p>
<p name="EfficientDV.ug_make_examples_extra_args">
        <b>EfficientDV.ug_make_examples_extra_args</b><br />
        <i>String? </i> &mdash;
         Additional arguments for make-examples tool <br />
</p>
<p name="EfficientDV.log_make_examples_progress">
        <b>EfficientDV.log_make_examples_progress</b><br />
        <i>Boolean </i> &mdash;
         Cause make_examples to output detailed progress information (for debugging) <br />
</p>
<p name="EfficientDV.germline_vcf">
        <b>EfficientDV.germline_vcf</b><br />
        <i>File? </i> &mdash;
         Germline vcf file in order to generate haplotypes that incorporate germline variants <br />
</p>
<p name="EfficientDV.pangenome_haplotypes">
        <b>EfficientDV.pangenome_haplotypes</b><br />
        <i>File? </i> &mdash;
         Optional pangenome haplotypes cram file <br />
</p>
<p name="EfficientDV.pangenome_haplotypes_index">
        <b>EfficientDV.pangenome_haplotypes_index</b><br />
        <i>File? </i> &mdash;
         Optional pangenome haplotypes cram index file <br />
</p>
<p name="EfficientDV.haplotype_minimap_extra_args">
        <b>EfficientDV.haplotype_minimap_extra_args</b><br />
        <i>String? </i> &mdash;
         Extra minimap2 arguments for haplotype sampling, appended after -x asm5 (default: '-A2 -B6 -O6 -E1', the make_examples --haps-sw-params 10,-128,-30,-30,-5 scoring divided by 5). Set to '' for the plain asm5 scoring <br />
</p>
<p name="EfficientDV.num_haplotypes">
        <b>EfficientDV.num_haplotypes</b><br />
        <i>Int? </i> &mdash;
         Number of haplotypes in the pangenome haplotype CRAM. Also determines the haplotype band height in the pileup image. <br />
</p>
<p name="EfficientDV.include_reference_in_haplotypes">
        <b>EfficientDV.include_reference_in_haplotypes</b><br />
        <i>Boolean? </i> &mdash;
         Include the reference sequence in the sampled haplotypes <br />
</p>
<p name="EfficientDV.diploid_sampling_in_haplotypes">
        <b>EfficientDV.diploid_sampling_in_haplotypes</b><br />
        <i>Boolean? </i> &mdash;
         Use diploid sampling strategy for haplotype selection <br />
</p>
<p name="EfficientDV.optimization_level">
        <b>EfficientDV.optimization_level</b><br />
        <i>Int? </i> &mdash;
         TensorRT builder optimization level (0-5) used by call_variants when building the engine. Defaults to 1 for germline and 5 for somatic runs. <br />
</p>
<p name="EfficientDV.output_call_variants_tfrecords">
        <b>EfficientDV.output_call_variants_tfrecords</b><br />
        <i>Boolean </i> &mdash;
         Output TFRecords produced by call_variants <br />
</p>
<p name="EfficientDV.run_ploidy_estimation">
        <b>EfficientDV.run_ploidy_estimation</b><br />
        <i>Boolean </i> &mdash;
         Run VCF-based ploidy estimation and chrX/Y haploid conversion for germline samples. Default: false; enabled by germline use cases. <br />
</p>
<p name="EfficientDV.sex_chromosomes">
        <b>EfficientDV.sex_chromosomes</b><br />
        <i>Array[String] </i> &mdash;
         Sex chromosome names to exclude from autosomal ploidy baseline and to convert to haploid outside the PARs for XY samples. Defaults support chr-prefixed and non-prefixed human references. <br />
</p>
<p name="EfficientDV.strong_call_threshold">
        <b>EfficientDV.strong_call_threshold</b><br />
        <i>Float </i> &mdash;
         call_variants second-pass threshold, used only when ensemble_size >= 2, where it must satisfy 0 < threshold <= 1. Inputs whose maximal probability is <= this threshold are re-evaluated; higher-scoring inputs keep their first-pass result. <br />
</p>
<p name="EfficientDV.ensemble_size">
        <b>EfficientDV.ensemble_size</b><br />
        <i>Int </i> &mdash;
         Enables second-pass (ensemble) inference when >= 2 (<= 1 disables). GPU ensemble model (ONNX with 'ensemble_k' input): ensemble k (max 20); otherwise: number of local shuffled second-pass subpasses. <br />
</p>
<p name="EfficientDV.ensemble_reference_rows">
        <b>EfficientDV.ensemble_reference_rows</b><br />
        <i>Int </i> &mdash;
         Reference rows per band, passed to call_variants as --second-pass-reference-lines <br />
</p>
<p name="EfficientDV.min_variant_quality_hmer_indels">
        <b>EfficientDV.min_variant_quality_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal h-mer indel quality in order to be labeled as PASS <br />
</p>
<p name="EfficientDV.min_variant_quality_non_hmer_indels">
        <b>EfficientDV.min_variant_quality_non_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal non-h-mer indel quality in order to be labeled as PASS <br />
</p>
<p name="EfficientDV.min_variant_quality_snps">
        <b>EfficientDV.min_variant_quality_snps</b><br />
        <i>Int </i> &mdash;
         Minimal snp variant quality in order to be labeled as PASS <br />
</p>
<p name="EfficientDV.min_variant_quality_exome_hmer_indels">
        <b>EfficientDV.min_variant_quality_exome_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal non-h-mer indel quality in order to be labeled as PASS <br />
</p>
<p name="EfficientDV.hard_qual_filter">
        <b>EfficientDV.hard_qual_filter</b><br />
        <i>Int </i> &mdash;
         Any variant with QUAL < hard_qual_filter will be discarded from the VCF file <br />
</p>
<p name="EfficientDV.allele_frequency_ratio">
        <b>EfficientDV.allele_frequency_ratio</b><br />
        <i>Float? </i> &mdash;
         Minimal ratio between the allele frequency in tumor and normal for non h indels and snvs, for vcf filtering <br />
</p>
<p name="EfficientDV.h_indel_vaf_to_pass">
        <b>EfficientDV.h_indel_vaf_to_pass</b><br />
        <i>Float? </i> &mdash;
         Minimal variant allele frequency for h-indels to not filter out by allele frequency ratio <br />
</p>
<p name="EfficientDV.h_indel_allele_frequency_ratio">
        <b>EfficientDV.h_indel_allele_frequency_ratio</b><br />
        <i>Float? </i> &mdash;
         Minimal ratio between the allele frequency in tumor and normal for h-indels for vcf filtering <br />
</p>
<p name="EfficientDV.ug_post_processing_extra_args">
        <b>EfficientDV.ug_post_processing_extra_args</b><br />
        <i>String </i> &mdash;
         Additional arguments for post-processing <br />
</p>
<p name="EfficientDV.run_roh">
        <b>EfficientDV.run_roh</b><br />
        <i>Boolean </i> &mdash;
         Whether to call runs of homozygosity (ROH). Enabled by default in the germline WGS use-cases, off otherwise. Requires a reference genome that has a roh_blacklist resource (the hg38 builds and b37) unless roh_blacklist_override is given <br />
</p>
<p name="EfficientDV.roh_af_default">
        <b>EfficientDV.roh_af_default</b><br />
        <i>Float </i> &mdash;
         Alternate allele frequency assumed for every marker by the ROH caller, in place of a population frequency table <br />
</p>
<p name="EfficientDV.input_flow_order">
        <b>EfficientDV.input_flow_order</b><br />
        <i>String? </i> &mdash;
         Flow order. If not provided, it will be extracted from the CRAM header <br />
</p>
<p name="EfficientDV.call_variants_gpu_type_override">
        <b>EfficientDV.call_variants_gpu_type_override</b><br />
        <i>String? </i> &mdash;
         Pin AWS HealthOmics UGCallVariants to a single GPU tier (e.g. 'nvidia-tesla-t4', 'nvidia-tesla-a10g', 'nvidia-l4') instead of the L4->A10G->T4 fallback cascade; the pinned tier is retried up to 3 times for capacity. Leave unset for automatic fallback. <br />
</p>
<p name="EfficientDV.call_variants_gpus">
        <b>EfficientDV.call_variants_gpus</b><br />
        <i>Int </i> &mdash;
         Number of GPUs for call_variants <br />
</p>
<p name="EfficientDV.call_variants_cpus">
        <b>EfficientDV.call_variants_cpus</b><br />
        <i>Int </i> &mdash;
         Number of CPUs for call_variants <br />
</p>
<p name="EfficientDV.call_variants_threads">
        <b>EfficientDV.call_variants_threads</b><br />
        <i>Int </i> &mdash;
         Number of decompression threads for call_variants <br />
</p>
<p name="EfficientDV.call_variants_uncompr_buf_size_gb">
        <b>EfficientDV.call_variants_uncompr_buf_size_gb</b><br />
        <i>Int </i> &mdash;
         Memory-sizing factor in GB per inference thread. It is retained for task memory allocation and is not passed to call_variants. <br />
</p>
<p name="EfficientDV.HaplotypeSampling.kmer_length">
        <b>EfficientDV.HaplotypeSampling.kmer_length</b><br />
        <i>Int </i> &mdash;
         K-mer length for KMC counting (default: 29) <br />
</p>
<p name="EfficientDV.HaplotypeSampling.min_kmer_count">
        <b>EfficientDV.HaplotypeSampling.min_kmer_count</b><br />
        <i>Int </i> &mdash;
         Minimum k-mer count threshold for sampling (default: 2) <br />
</p>
<p name="EfficientDV.HaplotypeSampling.window_size">
        <b>EfficientDV.HaplotypeSampling.window_size</b><br />
        <i>Int </i> &mdash;
         Sliding window size for seqkit (default: 50000) <br />
</p>
<p name="EfficientDV.HaplotypeSampling.step_size">
        <b>EfficientDV.HaplotypeSampling.step_size</b><br />
        <i>Int </i> &mdash;
         Sliding window step size for seqkit (default: 50000) <br />
</p>
<p name="EfficientDV.HaplotypeSampling.minimap2_preset">
        <b>EfficientDV.HaplotypeSampling.minimap2_preset</b><br />
        <i>String </i> &mdash;
         Minimap2 preset for alignment (default: asm5) <br />
</p>

### Optional reference files
<p name="EfficientDV.haplotype_alignment_reference_fasta">
        <b>EfficientDV.haplotype_alignment_reference_fasta</b><br />
        <i>File? </i> &mdash;
         Reference FASTA that haplotype sampling aligns the sampled haplotypes to (default: the main reference). Use the reference the model's training haplotypes were aligned to (e.g. GRCh38_GIABv3.fasta) <br />
</p>
<p name="EfficientDV.haplotype_alignment_reference_fasta_index">
        <b>EfficientDV.haplotype_alignment_reference_fasta_index</b><br />
        <i>File? </i> &mdash;
         Index (.fai) of haplotype_alignment_reference_fasta <br />
</p>
<p name="EfficientDV.ref_gbz_for_haplotypes">
        <b>EfficientDV.ref_gbz_for_haplotypes</b><br />
        <i>File? </i> &mdash;
         Pangenome GBZ index file for haplotype sampling (required if run_haplotype_sampling is true and pangenome_haplotypes is not provided) <br />
</p>
<p name="EfficientDV.ref_hapl">
        <b>EfficientDV.ref_hapl</b><br />
        <i>File? </i> &mdash;
         Pre-computed haplotype index file (.hapl) for haplotype sampling (required if run_haplotype_sampling is true and pangenome_haplotypes is not provided) <br />
</p>
<p name="EfficientDV.model_onnx">
        <b>EfficientDV.model_onnx</b><br />
        <i>File? </i> &mdash;
         ONNX model used to build the TensorRT engine. Required unless model_serialized is supplied (and, if ensemble_size >= 2, unless model_serialized_second_pass is). Ensemble mode is derived from it. <br />
</p>
<p name="EfficientDV.model_serialized">
        <b>EfficientDV.model_serialized</b><br />
        <i>File? </i> &mdash;
         Prebuilt TensorRT first-pass engine matching the model, GPU and TensorRT version. Takes precedence over model_onnx for the first pass. For local second-pass subpasses (non-GPU-ensemble model) the same engine is reused for the second pass. <br />
</p>
<p name="EfficientDV.model_serialized_second_pass">
        <b>EfficientDV.model_serialized_second_pass</b><br />
        <i>File? </i> &mdash;
         Prebuilt TensorRT second-pass engine of a GPU ensemble model, built for k = ensemble_size on the same GPU/TensorRT version as model_serialized. Requires ensemble_size >= 2. <br />
</p>
<p name="EfficientDV.roh_blacklist_override">
        <b>EfficientDV.roh_blacklist_override</b><br />
        <i>File? </i> &mdash;
         BED of alignment-artefact regions to exclude from the reported runs of homozygosity, overriding the genome default (ENCODE blacklist v2) <br />
</p>
<p name="EfficientDV.annotation_intervals">
        <b>EfficientDV.annotation_intervals</b><br />
        <i>Array[File]? </i> &mdash;
         List of bed files for VCF annotation <br />
</p>
<p name="EfficientDV.ref_dbsnp">
        <b>EfficientDV.ref_dbsnp</b><br />
        <i>File? </i> &mdash;
         DbSNP vcf for the annotation of known variants <br />
</p>
<p name="EfficientDV.ref_dbsnp_index">
        <b>EfficientDV.ref_dbsnp_index</b><br />
        <i>File? </i> &mdash;
         DbSNP vcf index <br />
</p>
</details>


## Outputs
<p name="EfficientDV.nvidia_smi_log">
        <b>EfficientDV.nvidia_smi_log</b><br />
        <i>File</i><br />
        Nvidia System Management (nvidia-smi) log
</p>
<p name="EfficientDV.output_vcf">
        <b>EfficientDV.output_vcf</b><br />
        <i>File</i><br />
        Called variants in vcf format
</p>
<p name="EfficientDV.output_vcf_index">
        <b>EfficientDV.output_vcf_index</b><br />
        <i>File</i><br />
        vcf index
</p>
<p name="EfficientDV.vcf_no_ref_calls">
        <b>EfficientDV.vcf_no_ref_calls</b><br />
        <i>File</i><br />
        Called variants without reference calls
</p>
<p name="EfficientDV.vcf_no_ref_calls_index">
        <b>EfficientDV.vcf_no_ref_calls_index</b><br />
        <i>File</i><br />
        vcf without references calls index
</p>
<p name="EfficientDV.roh_tsv">
        <b>EfficientDV.roh_tsv</b><br />
        <i>File?</i><br />
        Runs of homozygosity, as the regions tsv of bcftools roh
</p>
<p name="EfficientDV.call_variants_output_tfrecords">
        <b>EfficientDV.call_variants_output_tfrecords</b><br />
        <i>Array[File]?</i><br />
        The tfrecords that call_variants outputs
</p>
<p name="EfficientDV.output_gvcf">
        <b>EfficientDV.output_gvcf</b><br />
        <i>File?</i><br />
        Variant in each position (gvcf file)
</p>
<p name="EfficientDV.output_gvcf_index">
        <b>EfficientDV.output_gvcf_index</b><br />
        <i>File?</i><br />
        gvcf index
</p>
<p name="EfficientDV.output_gvcf_hcr">
        <b>EfficientDV.output_gvcf_hcr</b><br />
        <i>File?</i><br />
        HCR file - callability regions BED file defined from the gVCF
</p>
<p name="EfficientDV.realigned_cram">
        <b>EfficientDV.realigned_cram</b><br />
        <i>File?</i><br />
        Realigned reads cram from make_examples
</p>
<p name="EfficientDV.realigned_cram_index">
        <b>EfficientDV.realigned_cram_index</b><br />
        <i>File?</i><br />
        Realigned CRAM index
</p>
<p name="EfficientDV.flow_order">
        <b>EfficientDV.flow_order</b><br />
        <i>String</i><br />
        Flow order
</p>
<p name="EfficientDV.report_html">
        <b>EfficientDV.report_html</b><br />
        <i>File</i><br />
        QC report html
</p>
<p name="EfficientDV.qc_h5">
        <b>EfficientDV.qc_h5</b><br />
        <i>File</i><br />
        QC stats in h5 file format
</p>
<p name="EfficientDV.qc_metrics_h5">
        <b>EfficientDV.qc_metrics_h5</b><br />
        <i>File</i><br />
        QC stats in specific format for UGDV workflow
</p>
<p name="EfficientDV.num_candidates">
        <b>EfficientDV.num_candidates</b><br />
        <i>Array[File]</i><br />
        First-pass candidate count reported by call_variants
</p>
<p name="EfficientDV.num_candidates_as_int">
        <b>EfficientDV.num_candidates_as_int</b><br />
        <i>Int</i><br />
        First-pass candidate count reported by call_variants (as an integer)
</p>
<p name="EfficientDV.ploidy_report">
        <b>EfficientDV.ploidy_report</b><br />
        <i>File?</i><br />
        Human-readable genome ploidy report with sex karyotype, per-chromosome ploidy, and BAF summary when available
</p>

<hr />

> Generated using WDL AID (1.0.1)