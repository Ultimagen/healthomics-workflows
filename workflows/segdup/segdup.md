# SegDupAnalysis
Processes segmental duplications in the genome by collapsing all copies on a single copy of the segmental duplication

## Inputs

### Required inputs
<p name="SegDupAnalysis.base_file_name">
        <b>SegDupAnalysis.base_file_name</b><br />
        <i>String </i> &mdash;
         Prefix of the output files <br />
</p>
<p name="SegDupAnalysis.input_cram_bam">
        <b>SegDupAnalysis.input_cram_bam</b><br />
        <i>File </i> &mdash;
         Input CRAM/BAM file <br />
</p>
<p name="SegDupAnalysis.input_crai_bai">
        <b>SegDupAnalysis.input_crai_bai</b><br />
        <i>File </i> &mdash;
         Input CRAM/BAM index file <br />
</p>
<p name="SegDupAnalysis.reference_genome">
        <b>SegDupAnalysis.reference_genome</b><br />
        <i>String </i> &mdash;
         Genome type selector. The workflow currently supports hg38-like genomes (hg38, hg38_no_alt, hg38_nist_v3_with_decoy) <br />
</p>
<p name="SegDupAnalysis.n_threads">
        <b>SegDupAnalysis.n_threads</b><br />
        <i>Int </i> &mdash;
         Number of threads to use <br />
</p>

### Optional inputs
<p name="SegDupAnalysis.cloud_provider_override">
        <b>SegDupAnalysis.cloud_provider_override</b><br />
        <i>String? </i> &mdash;
         Cloud provider override (for running on other clouds): gcp or aws <br />
</p>
<p name="SegDupAnalysis.preemptible_tries">
        <b>SegDupAnalysis.preemptible_tries</b><br />
        <i>Int </i> &mdash;
         Number of preemptible tries <br />
</p>
<p name="SegDupAnalysis.DV.background_cram_files">
        <b>SegDupAnalysis.DV.background_cram_files</b><br />
        <i>Array[File] </i> &mdash;
         Background (normal sample) cram files for somatic calling <br />
</p>
<p name="SegDupAnalysis.DV.background_cram_index_files">
        <b>SegDupAnalysis.DV.background_cram_index_files</b><br />
        <i>Array[File] </i> &mdash;
         Background (normal sample) cram index files for somatic calling <br />
</p>
<p name="SegDupAnalysis.DV.ScatterIntervalList.convert_to_bed">
        <b>SegDupAnalysis.DV.ScatterIntervalList.convert_to_bed</b><br />
        <i>Boolean? </i> &mdash;
         If true, convert interval_list files to BED format in addition to interval_list format <br />
</p>

### Optional parameters
<p name="SegDupAnalysis.DV.show_bg_fields">
        <b>SegDupAnalysis.DV.show_bg_fields</b><br />
        <i>Boolean </i> &mdash;
         Show background fields in the output vcf. Default: false. Mostly relevant for somatic calling. <br />
</p>
<p name="SegDupAnalysis.DV.run_haplotype_sampling">
        <b>SegDupAnalysis.DV.run_haplotype_sampling</b><br />
        <i>Boolean </i> &mdash;
         Whether to run haplotype sampling to create pangenome haplotypes. Default: false <br />
</p>
<p name="SegDupAnalysis.DV.scatter_intervals_break">
        <b>SegDupAnalysis.DV.scatter_intervals_break</b><br />
        <i>Int </i> &mdash;
         The length of the intervals for parallelization are multiples of scatter_intervals_break. This is also the maximal length of the intervals. <br />
</p>
<p name="SegDupAnalysis.DV.intervals_string">
        <b>SegDupAnalysis.DV.intervals_string</b><br />
        <i>String? </i> &mdash;
         Regions for variant calling, in the format chrom:start-end. Multiple regions are separated by semi-colon. Takes precedence over override_target_intervals. <br />
</p>
<p name="SegDupAnalysis.DV.min_read_count_snps">
        <b>SegDupAnalysis.DV.min_read_count_snps</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support a snp, required to  generate a candidate variant <br />
</p>
<p name="SegDupAnalysis.DV.min_read_count_hmer_indels">
        <b>SegDupAnalysis.DV.min_read_count_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support an h-mer indel, required to generate a candidate variant <br />
</p>
<p name="SegDupAnalysis.DV.min_read_count_non_hmer_indels">
        <b>SegDupAnalysis.DV.min_read_count_non_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support a non-h-mer indel, required to generate a candidate variant <br />
</p>
<p name="SegDupAnalysis.DV.min_base_quality">
        <b>SegDupAnalysis.DV.min_base_quality</b><br />
        <i>Int </i> &mdash;
         Minimal base quality for candidate generation <br />
</p>
<p name="SegDupAnalysis.DV.min_mapping_quality">
        <b>SegDupAnalysis.DV.min_mapping_quality</b><br />
        <i>Int </i> &mdash;
         Minimum mapping quality for reads to appear in pileup images (input to CNN) and to be considered as supporting an alt-allele in candidate generation <br />
</p>
<p name="SegDupAnalysis.DV.min_hmer_plus_one_candidate">
        <b>SegDupAnalysis.DV.min_hmer_plus_one_candidate</b><br />
        <i>Int </i> &mdash;
         Minimal hmer length, above which more 1-bp insertion candidates are generated, provided they also meet allele frequency conditions <br />
</p>
<p name="SegDupAnalysis.DV.max_reads_per_partition">
        <b>SegDupAnalysis.DV.max_reads_per_partition</b><br />
        <i>Int </i> &mdash;
         Maximal number of reads that are stored in memory when analyzing an active region <br />
</p>
<p name="SegDupAnalysis.DV.dbg_min_base_quality">
        <b>SegDupAnalysis.DV.dbg_min_base_quality</b><br />
        <i>Int </i> &mdash;
         Minimal base quality for local assembly of haplotypes <br />
</p>
<p name="SegDupAnalysis.DV.prioritize_alt_supporting_reads">
        <b>SegDupAnalysis.DV.prioritize_alt_supporting_reads</b><br />
        <i>Boolean </i> &mdash;
         Generate an image with all available alt-supporting reads, and only then add non-supporting reads <br />
</p>
<p name="SegDupAnalysis.DV.active_areas_min_base_quality">
        <b>SegDupAnalysis.DV.active_areas_min_base_quality</b><br />
        <i>Int </i> &mdash;
         Minimum base quality for active areas detection <br />
</p>
<p name="SegDupAnalysis.DV.prioritize_high_quality_reads">
        <b>SegDupAnalysis.DV.prioritize_high_quality_reads</b><br />
        <i>Boolean </i> &mdash;
         When min-mapq=0, add mapq=0 reads last, only filling remaining image capacity after high-mapq reads <br />
</p>
<p name="SegDupAnalysis.DV.trim_soft_clips">
        <b>SegDupAnalysis.DV.trim_soft_clips</b><br />
        <i>Boolean </i> &mdash;
         Trim soft-clipped bases from pileup images <br />
</p>
<p name="SegDupAnalysis.DV.p_error">
        <b>SegDupAnalysis.DV.p_error</b><br />
        <i>Float </i> &mdash;
         Basecalling error for reference confidence model in gvcf <br />
</p>
<p name="SegDupAnalysis.DV.gq_resolution_override">
        <b>SegDupAnalysis.DV.gq_resolution_override</b><br />
        <i>Int? </i> &mdash;
         Override for gq resolution (default: 5) <br />
</p>
<p name="SegDupAnalysis.DV.gq_bins">
        <b>SegDupAnalysis.DV.gq_bins</b><br />
        <i>Array[Int]? </i> &mdash;
         GQ bins to use instead of a fixed resolution (overrides gq_resolution) <br />
</p>
<p name="SegDupAnalysis.DV.gvcf_disable_blocking_override">
        <b>SegDupAnalysis.DV.gvcf_disable_blocking_override</b><br />
        <i>Boolean? </i> &mdash;
         Disable gVCF reference blocks: output a base-pair-resolution gVCF, one record per position (GT:DP:GQ:PL, unbinned GQ). gq_resolution_override and gq_bins are ignored. Much larger output (~35 GB for 30x WG). Requires make_gvcf. Default: false <br />
</p>
<p name="SegDupAnalysis.DV.hcr_gq_threshold_override">
        <b>SegDupAnalysis.DV.hcr_gq_threshold_override</b><br />
        <i>Int? </i> &mdash;
         Minimum GQ for a gVCF interval to enter the HCR BED, in post-processing and in the chrX/Y haploid conversion (default: 20) <br />
</p>
<p name="SegDupAnalysis.DV.output_realignment">
        <b>SegDupAnalysis.DV.output_realignment</b><br />
        <i>Boolean </i> &mdash;
         Output haplotypes and re-aligned reads to a bam file. Default: false. <br />
</p>
<p name="SegDupAnalysis.DV.ug_make_examples_extra_args">
        <b>SegDupAnalysis.DV.ug_make_examples_extra_args</b><br />
        <i>String? </i> &mdash;
         Additional arguments for make-examples tool <br />
</p>
<p name="SegDupAnalysis.DV.log_make_examples_progress">
        <b>SegDupAnalysis.DV.log_make_examples_progress</b><br />
        <i>Boolean </i> &mdash;
         Cause make_examples to output detailed progress information (for debugging) <br />
</p>
<p name="SegDupAnalysis.DV.germline_vcf">
        <b>SegDupAnalysis.DV.germline_vcf</b><br />
        <i>File? </i> &mdash;
         Germline vcf file in order to generate haplotypes that incorporate germline variants <br />
</p>
<p name="SegDupAnalysis.DV.pangenome_haplotypes">
        <b>SegDupAnalysis.DV.pangenome_haplotypes</b><br />
        <i>File? </i> &mdash;
         Optional pangenome haplotypes cram file <br />
</p>
<p name="SegDupAnalysis.DV.pangenome_haplotypes_index">
        <b>SegDupAnalysis.DV.pangenome_haplotypes_index</b><br />
        <i>File? </i> &mdash;
         Optional pangenome haplotypes cram index file <br />
</p>
<p name="SegDupAnalysis.DV.haplotype_minimap_extra_args">
        <b>SegDupAnalysis.DV.haplotype_minimap_extra_args</b><br />
        <i>String? </i> &mdash;
         Extra minimap2 arguments for haplotype sampling, appended after -x asm5 (default: '-A2 -B6 -O6 -E1', the make_examples --haps-sw-params 10,-128,-30,-30,-5 scoring divided by 5). Set to '' for the plain asm5 scoring <br />
</p>
<p name="SegDupAnalysis.DV.num_haplotypes">
        <b>SegDupAnalysis.DV.num_haplotypes</b><br />
        <i>Int? </i> &mdash;
         Number of haplotypes in the pangenome haplotype CRAM. Also determines the haplotype band height in the pileup image. <br />
</p>
<p name="SegDupAnalysis.DV.include_reference_in_haplotypes">
        <b>SegDupAnalysis.DV.include_reference_in_haplotypes</b><br />
        <i>Boolean? </i> &mdash;
         Include the reference sequence in the sampled haplotypes <br />
</p>
<p name="SegDupAnalysis.DV.diploid_sampling_in_haplotypes">
        <b>SegDupAnalysis.DV.diploid_sampling_in_haplotypes</b><br />
        <i>Boolean? </i> &mdash;
         Use diploid sampling strategy for haplotype selection <br />
</p>
<p name="SegDupAnalysis.DV.optimization_level">
        <b>SegDupAnalysis.DV.optimization_level</b><br />
        <i>Int? </i> &mdash;
         TensorRT builder optimization level (0-5) used by call_variants when building the engine. Defaults to 1 for germline and 5 for somatic runs. <br />
</p>
<p name="SegDupAnalysis.DV.output_call_variants_tfrecords">
        <b>SegDupAnalysis.DV.output_call_variants_tfrecords</b><br />
        <i>Boolean </i> &mdash;
         Output TFRecords produced by call_variants <br />
</p>
<p name="SegDupAnalysis.DV.run_ploidy_estimation">
        <b>SegDupAnalysis.DV.run_ploidy_estimation</b><br />
        <i>Boolean </i> &mdash;
         Run VCF-based ploidy estimation and chrX/Y haploid conversion for germline samples. Default: false; enabled by germline use cases. <br />
</p>
<p name="SegDupAnalysis.DV.sex_chromosomes">
        <b>SegDupAnalysis.DV.sex_chromosomes</b><br />
        <i>Array[String] </i> &mdash;
         Sex chromosome names to exclude from autosomal ploidy baseline and to convert to haploid outside the PARs for XY samples. Defaults support chr-prefixed and non-prefixed human references. <br />
</p>
<p name="SegDupAnalysis.DV.strong_call_threshold">
        <b>SegDupAnalysis.DV.strong_call_threshold</b><br />
        <i>Float </i> &mdash;
         call_variants second-pass threshold, used only when ensemble_size >= 2, where it must satisfy 0 < threshold <= 1. Inputs whose maximal probability is <= this threshold are re-evaluated; higher-scoring inputs keep their first-pass result. <br />
</p>
<p name="SegDupAnalysis.DV.ensemble_size">
        <b>SegDupAnalysis.DV.ensemble_size</b><br />
        <i>Int </i> &mdash;
         Enables second-pass (ensemble) inference when >= 2 (<= 1 disables). GPU ensemble model (ONNX with 'ensemble_k' input): ensemble k (max 20); otherwise: number of local shuffled second-pass subpasses. <br />
</p>
<p name="SegDupAnalysis.DV.ensemble_reference_rows">
        <b>SegDupAnalysis.DV.ensemble_reference_rows</b><br />
        <i>Int </i> &mdash;
         Reference rows per band, passed to call_variants as --second-pass-reference-lines <br />
</p>
<p name="SegDupAnalysis.DV.min_variant_quality_hmer_indels">
        <b>SegDupAnalysis.DV.min_variant_quality_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal h-mer indel quality in order to be labeled as PASS <br />
</p>
<p name="SegDupAnalysis.DV.min_variant_quality_non_hmer_indels">
        <b>SegDupAnalysis.DV.min_variant_quality_non_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal non-h-mer indel quality in order to be labeled as PASS <br />
</p>
<p name="SegDupAnalysis.DV.min_variant_quality_snps">
        <b>SegDupAnalysis.DV.min_variant_quality_snps</b><br />
        <i>Int </i> &mdash;
         Minimal snp variant quality in order to be labeled as PASS <br />
</p>
<p name="SegDupAnalysis.DV.hard_qual_filter">
        <b>SegDupAnalysis.DV.hard_qual_filter</b><br />
        <i>Int </i> &mdash;
         Any variant with QUAL < hard_qual_filter will be discarded from the VCF file <br />
</p>
<p name="SegDupAnalysis.DV.allele_frequency_ratio">
        <b>SegDupAnalysis.DV.allele_frequency_ratio</b><br />
        <i>Float? </i> &mdash;
         Minimal ratio between the allele frequency in tumor and normal for non h indels and snvs, for vcf filtering <br />
</p>
<p name="SegDupAnalysis.DV.h_indel_vaf_to_pass">
        <b>SegDupAnalysis.DV.h_indel_vaf_to_pass</b><br />
        <i>Float? </i> &mdash;
         Minimal variant allele frequency for h-indels to not filter out by allele frequency ratio <br />
</p>
<p name="SegDupAnalysis.DV.h_indel_allele_frequency_ratio">
        <b>SegDupAnalysis.DV.h_indel_allele_frequency_ratio</b><br />
        <i>Float? </i> &mdash;
         Minimal ratio between the allele frequency in tumor and normal for h-indels for vcf filtering <br />
</p>
<p name="SegDupAnalysis.DV.ug_post_processing_extra_args">
        <b>SegDupAnalysis.DV.ug_post_processing_extra_args</b><br />
        <i>String </i> &mdash;
         Additional arguments for post-processing <br />
</p>
<p name="SegDupAnalysis.DV.run_roh">
        <b>SegDupAnalysis.DV.run_roh</b><br />
        <i>Boolean </i> &mdash;
         Whether to call runs of homozygosity (ROH). Enabled by default in the germline WGS use-cases, off otherwise. Requires a reference genome that has a roh_blacklist resource (the hg38 builds and b37) unless roh_blacklist_override is given <br />
</p>
<p name="SegDupAnalysis.DV.roh_af_default">
        <b>SegDupAnalysis.DV.roh_af_default</b><br />
        <i>Float </i> &mdash;
         Alternate allele frequency assumed for every marker by the ROH caller, in place of a population frequency table <br />
</p>
<p name="SegDupAnalysis.DV.input_flow_order">
        <b>SegDupAnalysis.DV.input_flow_order</b><br />
        <i>String? </i> &mdash;
         Flow order. If not provided, it will be extracted from the CRAM header <br />
</p>
<p name="SegDupAnalysis.DV.call_variants_gpu_type_override">
        <b>SegDupAnalysis.DV.call_variants_gpu_type_override</b><br />
        <i>String? </i> &mdash;
         Pin AWS HealthOmics UGCallVariants to a single GPU tier (e.g. 'nvidia-tesla-t4', 'nvidia-tesla-a10g', 'nvidia-l4') instead of the L4->A10G->T4 fallback cascade; the pinned tier is retried up to 3 times for capacity. Leave unset for automatic fallback. <br />
</p>
<p name="SegDupAnalysis.DV.call_variants_gpus">
        <b>SegDupAnalysis.DV.call_variants_gpus</b><br />
        <i>Int </i> &mdash;
         Number of GPUs for call_variants <br />
</p>
<p name="SegDupAnalysis.DV.call_variants_cpus">
        <b>SegDupAnalysis.DV.call_variants_cpus</b><br />
        <i>Int </i> &mdash;
         Number of CPUs for call_variants <br />
</p>
<p name="SegDupAnalysis.DV.call_variants_threads">
        <b>SegDupAnalysis.DV.call_variants_threads</b><br />
        <i>Int </i> &mdash;
         Number of decompression threads for call_variants <br />
</p>
<p name="SegDupAnalysis.DV.call_variants_uncompr_buf_size_gb">
        <b>SegDupAnalysis.DV.call_variants_uncompr_buf_size_gb</b><br />
        <i>Int </i> &mdash;
         Memory-sizing factor in GB per inference thread. It is retained for task memory allocation and is not passed to call_variants. <br />
</p>
<p name="SegDupAnalysis.DV.HaplotypeSampling.kmer_length">
        <b>SegDupAnalysis.DV.HaplotypeSampling.kmer_length</b><br />
        <i>Int </i> &mdash;
         K-mer length for KMC counting (default: 29) <br />
</p>
<p name="SegDupAnalysis.DV.HaplotypeSampling.min_kmer_count">
        <b>SegDupAnalysis.DV.HaplotypeSampling.min_kmer_count</b><br />
        <i>Int </i> &mdash;
         Minimum k-mer count threshold for sampling (default: 2) <br />
</p>
<p name="SegDupAnalysis.DV.HaplotypeSampling.window_size">
        <b>SegDupAnalysis.DV.HaplotypeSampling.window_size</b><br />
        <i>Int </i> &mdash;
         Sliding window size for seqkit (default: 50000) <br />
</p>
<p name="SegDupAnalysis.DV.HaplotypeSampling.step_size">
        <b>SegDupAnalysis.DV.HaplotypeSampling.step_size</b><br />
        <i>Int </i> &mdash;
         Sliding window step size for seqkit (default: 50000) <br />
</p>
<p name="SegDupAnalysis.DV.HaplotypeSampling.minimap2_preset">
        <b>SegDupAnalysis.DV.HaplotypeSampling.minimap2_preset</b><br />
        <i>String </i> &mdash;
         Minimap2 preset for alignment (default: asm5) <br />
</p>

### Optional reference files
<p name="SegDupAnalysis.DV.haplotype_alignment_reference_fasta">
        <b>SegDupAnalysis.DV.haplotype_alignment_reference_fasta</b><br />
        <i>File? </i> &mdash;
         Reference FASTA that haplotype sampling aligns the sampled haplotypes to (default: the main reference). Use the reference the model's training haplotypes were aligned to (e.g. GRCh38_GIABv3.fasta) <br />
</p>
<p name="SegDupAnalysis.DV.haplotype_alignment_reference_fasta_index">
        <b>SegDupAnalysis.DV.haplotype_alignment_reference_fasta_index</b><br />
        <i>File? </i> &mdash;
         Index (.fai) of haplotype_alignment_reference_fasta <br />
</p>
<p name="SegDupAnalysis.DV.ref_gbz_for_haplotypes">
        <b>SegDupAnalysis.DV.ref_gbz_for_haplotypes</b><br />
        <i>File? </i> &mdash;
         Pangenome GBZ index file for haplotype sampling (required if run_haplotype_sampling is true and pangenome_haplotypes is not provided) <br />
</p>
<p name="SegDupAnalysis.DV.ref_hapl">
        <b>SegDupAnalysis.DV.ref_hapl</b><br />
        <i>File? </i> &mdash;
         Pre-computed haplotype index file (.hapl) for haplotype sampling (required if run_haplotype_sampling is true and pangenome_haplotypes is not provided) <br />
</p>
<p name="SegDupAnalysis.DV.model_serialized_second_pass">
        <b>SegDupAnalysis.DV.model_serialized_second_pass</b><br />
        <i>File? </i> &mdash;
         Prebuilt TensorRT second-pass engine of a GPU ensemble model, built for k = ensemble_size on the same GPU/TensorRT version as model_serialized. Requires ensemble_size >= 2. <br />
</p>
<p name="SegDupAnalysis.DV.roh_blacklist_override">
        <b>SegDupAnalysis.DV.roh_blacklist_override</b><br />
        <i>File? </i> &mdash;
         BED of alignment-artefact regions to exclude from the reported runs of homozygosity, overriding the genome default (ENCODE blacklist v2) <br />
</p>
<p name="SegDupAnalysis.DV.annotation_intervals">
        <b>SegDupAnalysis.DV.annotation_intervals</b><br />
        <i>Array[File]? </i> &mdash;
         List of bed files for VCF annotation <br />
</p>
<p name="SegDupAnalysis.DV.ref_dbsnp">
        <b>SegDupAnalysis.DV.ref_dbsnp</b><br />
        <i>File? </i> &mdash;
         DbSNP vcf for the annotation of known variants <br />
</p>
<p name="SegDupAnalysis.DV.ref_dbsnp_index">
        <b>SegDupAnalysis.DV.ref_dbsnp_index</b><br />
        <i>File? </i> &mdash;
         DbSNP vcf index <br />
</p>
</details>


## Outputs
<p name="SegDupAnalysis.remap_bam">
        <b>SegDupAnalysis.remap_bam</b><br />
        <i>File</i><br />
        Remapped BAM file
</p>
<p name="SegDupAnalysis.remap_bam_index">
        <b>SegDupAnalysis.remap_bam_index</b><br />
        <i>File</i><br />
        Remapped BAM index file
</p>
<p name="SegDupAnalysis.acnv_calls">
        <b>SegDupAnalysis.acnv_calls</b><br />
        <i>File</i><br />
        CNV calls
</p>
<p name="SegDupAnalysis.pcnv_calls">
        <b>SegDupAnalysis.pcnv_calls</b><br />
        <i>File</i><br />
        Paralog CNV calls
</p>
<p name="SegDupAnalysis.small_variants">
        <b>SegDupAnalysis.small_variants</b><br />
        <i>File</i><br />
        Small variants (VCF) combining ParascopyCall output and LPA KIV-2 targeted small variants
</p>
<p name="SegDupAnalysis.small_variants_idx">
        <b>SegDupAnalysis.small_variants_idx</b><br />
        <i>File</i><br />
        Small variants index
</p>
<p name="SegDupAnalysis.lpa_vcf">
        <b>SegDupAnalysis.lpa_vcf</b><br />
        <i>File</i><br />
        LPA KIV-2 targeted caller VCF (full: KIV-2 CNV symbolic record + LPA small variants)
</p>
<p name="SegDupAnalysis.lpa_vcf_index">
        <b>SegDupAnalysis.lpa_vcf_index</b><br />
        <i>File</i><br />
        LPA KIV-2 targeted caller VCF index
</p>
<p name="SegDupAnalysis.lpa_json">
        <b>SegDupAnalysis.lpa_json</b><br />
        <i>File</i><br />
        LPA KIV-2 targeted caller JSON report
</p>

<hr />

> Generated using WDL AID (1.0.1)