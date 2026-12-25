# PyPGx
Runs pharmacogenomics analysis on several genes.

## Inputs

### Required inputs
<p name="PyPGx.base_file_name">
        <b>PyPGx.base_file_name</b><br />
        <i>String </i> &mdash;
         Prefix for name of all output files <br />
</p>
<p name="PyPGx.cram_file">
        <b>PyPGx.cram_file</b><br />
        <i>File </i> &mdash;
         Input (bam/cram) file <br />
</p>
<p name="PyPGx.cram_index_file">
        <b>PyPGx.cram_index_file</b><br />
        <i>File </i> &mdash;
         Input (bai/crai) index file <br />
</p>
<p name="PyPGx.gene_symbols">
        <b>PyPGx.gene_symbols</b><br />
        <i>Array[String] </i> &mdash;
         List of gene symbols to analyze <br />
</p>

### Required parameters
<p name="PyPGx.reference_genome">
        <b>PyPGx.reference_genome</b><br />
        <i>String </i> &mdash;
         Genome type selector. Supported values: hg38, hg38_no_alt, hg38_nist_v3_with_decoy <br />
</p>

### Optional inputs
<p name="PyPGx.input_vcf_file">
        <b>PyPGx.input_vcf_file</b><br />
        <i>File? </i> &mdash;
         Input VCF file with variants. Use of high quality variants (i.e. PASS). If not provided, Efficient DV will be run <br />
</p>
<p name="PyPGx.input_vcf_index_file">
        <b>PyPGx.input_vcf_index_file</b><br />
        <i>File? </i> &mdash;
         Input VCF index file <br />
</p>
<p name="PyPGx.model_onnx">
        <b>PyPGx.model_onnx</b><br />
        <i>File? </i> &mdash;
         TensorRT model for calling variants (onnx format) <br />
</p>
<p name="PyPGx.EfficientDV.ScatterIntervalList.convert_to_bed">
        <b>PyPGx.EfficientDV.ScatterIntervalList.convert_to_bed</b><br />
        <i>Boolean? </i> &mdash;
         If true, convert interval_list files to BED format in addition to interval_list format <br />
</p>

### Optional parameters
<p name="PyPGx.EfficientDV.show_bg_fields">
        <b>PyPGx.EfficientDV.show_bg_fields</b><br />
        <i>Boolean </i> &mdash;
         Show background fields in the output vcf. Default: false. Mostly relevant for somatic calling. <br />
</p>
<p name="PyPGx.EfficientDV.run_haplotype_sampling">
        <b>PyPGx.EfficientDV.run_haplotype_sampling</b><br />
        <i>Boolean </i> &mdash;
         Whether to run haplotype sampling to create pangenome haplotypes. Default: false <br />
</p>
<p name="PyPGx.EfficientDV.scatter_intervals_break">
        <b>PyPGx.EfficientDV.scatter_intervals_break</b><br />
        <i>Int </i> &mdash;
         The length of the intervals for parallelization are multiples of scatter_intervals_break. This is also the maximal length of the intervals. <br />
</p>
<p name="PyPGx.EfficientDV.intervals_string">
        <b>PyPGx.EfficientDV.intervals_string</b><br />
        <i>String? </i> &mdash;
         Regions for variant calling, in the format chrom:start-end. Multiple regions are separated by semi-colon. Takes precedence over override_target_intervals. <br />
</p>
<p name="PyPGx.EfficientDV.min_fraction_hmer_indels">
        <b>PyPGx.EfficientDV.min_fraction_hmer_indels</b><br />
        <i>Float </i> &mdash;
         Minimal fraction of reads, that support an h-mer indel, required to generate a candidate variant <br />
</p>
<p name="PyPGx.EfficientDV.min_fraction_non_hmer_indels">
        <b>PyPGx.EfficientDV.min_fraction_non_hmer_indels</b><br />
        <i>Float </i> &mdash;
         Minimal fraction of reads, that support a non-h-mer indel, required to generate a candidate variant <br />
</p>
<p name="PyPGx.EfficientDV.min_fraction_snps">
        <b>PyPGx.EfficientDV.min_fraction_snps</b><br />
        <i>Float </i> &mdash;
         Minimal fraction of reads, that support a snp, required to  generate a candidate variant <br />
</p>
<p name="PyPGx.EfficientDV.min_read_count_snps">
        <b>PyPGx.EfficientDV.min_read_count_snps</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support a snp, required to  generate a candidate variant <br />
</p>
<p name="PyPGx.EfficientDV.min_read_count_hmer_indels">
        <b>PyPGx.EfficientDV.min_read_count_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support an h-mer indel, required to generate a candidate variant <br />
</p>
<p name="PyPGx.EfficientDV.min_read_count_non_hmer_indels">
        <b>PyPGx.EfficientDV.min_read_count_non_hmer_indels</b><br />
        <i>Int </i> &mdash;
         Minimal number of reads, that support a non-h-mer indel, required to generate a candidate variant <br />
</p>
<p name="PyPGx.EfficientDV.min_hmer_plus_one_candidate">
        <b>PyPGx.EfficientDV.min_hmer_plus_one_candidate</b><br />
        <i>Int </i> &mdash;
         Minimal hmer length, above which more 1-bp insertion candidates are generated, provided they also meet allele frequency conditions <br />
</p>
<p name="PyPGx.EfficientDV.max_reads_per_partition">
        <b>PyPGx.EfficientDV.max_reads_per_partition</b><br />
        <i>Int </i> &mdash;
         Maximal number of reads that are stored in memory when analyzing an active region <br />
</p>
<p name="PyPGx.EfficientDV.dbg_min_base_quality">
        <b>PyPGx.EfficientDV.dbg_min_base_quality</b><br />
        <i>Int </i> &mdash;
         Minimal base quality for local assembly of haplotypes <br />
</p>
<p name="PyPGx.EfficientDV.prioritize_alt_supporting_reads">
        <b>PyPGx.EfficientDV.prioritize_alt_supporting_reads</b><br />
        <i>Boolean </i> &mdash;
         Generate an image with all available alt-supporting reads, and only then add non-supporting reads <br />
</p>
<p name="PyPGx.EfficientDV.active_areas_min_base_quality">
        <b>PyPGx.EfficientDV.active_areas_min_base_quality</b><br />
        <i>Int </i> &mdash;
         Minimum base quality for active areas detection <br />
</p>
<p name="PyPGx.EfficientDV.trim_soft_clips">
        <b>PyPGx.EfficientDV.trim_soft_clips</b><br />
        <i>Boolean </i> &mdash;
         Trim soft-clipped bases from pileup images <br />
</p>
<p name="PyPGx.EfficientDV.p_error">
        <b>PyPGx.EfficientDV.p_error</b><br />
        <i>Float </i> &mdash;
         Basecalling error for reference confidence model in gvcf <br />
</p>
<p name="PyPGx.EfficientDV.gq_resolution_override">
        <b>PyPGx.EfficientDV.gq_resolution_override</b><br />
        <i>Int? </i> &mdash;
         Override for gq resolution (default: 5) <br />
</p>
<p name="PyPGx.EfficientDV.gq_bins">
        <b>PyPGx.EfficientDV.gq_bins</b><br />
        <i>Array[Int]? </i> &mdash;
         GQ bins to use instead of a fixed resolution (overrides gq_resolution) <br />
</p>
<p name="PyPGx.EfficientDV.gvcf_disable_blocking_override">
        <b>PyPGx.EfficientDV.gvcf_disable_blocking_override</b><br />
        <i>Boolean? </i> &mdash;
         Disable gVCF reference blocks: output a base-pair-resolution gVCF, one record per position (GT:DP:GQ:PL, unbinned GQ). gq_resolution_override and gq_bins are ignored. Much larger output (~35 GB for 30x WG). Requires make_gvcf. Default: false <br />
</p>
<p name="PyPGx.EfficientDV.hcr_gq_threshold_override">
        <b>PyPGx.EfficientDV.hcr_gq_threshold_override</b><br />
        <i>Int? </i> &mdash;
         Minimum GQ for a gVCF interval to enter the HCR BED, in post-processing and in the chrX/Y haploid conversion (default: 20) <br />
</p>
<p name="PyPGx.EfficientDV.output_realignment">
        <b>PyPGx.EfficientDV.output_realignment</b><br />
        <i>Boolean </i> &mdash;
         Output haplotypes and re-aligned reads to a bam file. Default: false. <br />
</p>
<p name="PyPGx.EfficientDV.log_make_examples_progress">
        <b>PyPGx.EfficientDV.log_make_examples_progress</b><br />
        <i>Boolean </i> &mdash;
         Cause make_examples to output detailed progress information (for debugging) <br />
</p>
<p name="PyPGx.EfficientDV.germline_vcf">
        <b>PyPGx.EfficientDV.germline_vcf</b><br />
        <i>File? </i> &mdash;
         Germline vcf file in order to generate haplotypes that incorporate germline variants <br />
</p>
<p name="PyPGx.EfficientDV.pangenome_haplotypes">
        <b>PyPGx.EfficientDV.pangenome_haplotypes</b><br />
        <i>File? </i> &mdash;
         Optional pangenome haplotypes cram file <br />
</p>
<p name="PyPGx.EfficientDV.pangenome_haplotypes_index">
        <b>PyPGx.EfficientDV.pangenome_haplotypes_index</b><br />
        <i>File? </i> &mdash;
         Optional pangenome haplotypes cram index file <br />
</p>
<p name="PyPGx.EfficientDV.haplotype_minimap_extra_args">
        <b>PyPGx.EfficientDV.haplotype_minimap_extra_args</b><br />
        <i>String? </i> &mdash;
         Extra minimap2 arguments for haplotype sampling, appended after -x asm5 (default: '-A2 -B6 -O6 -E1', the make_examples --haps-sw-params 10,-128,-30,-30,-5 scoring divided by 5). Set to '' for the plain asm5 scoring <br />
</p>
<p name="PyPGx.EfficientDV.num_haplotypes">
        <b>PyPGx.EfficientDV.num_haplotypes</b><br />
        <i>Int? </i> &mdash;
         Number of haplotypes in the pangenome haplotype CRAM. Also determines the haplotype band height in the pileup image. <br />
</p>
<p name="PyPGx.EfficientDV.include_reference_in_haplotypes">
        <b>PyPGx.EfficientDV.include_reference_in_haplotypes</b><br />
        <i>Boolean? </i> &mdash;
         Include the reference sequence in the sampled haplotypes <br />
</p>
<p name="PyPGx.EfficientDV.diploid_sampling_in_haplotypes">
        <b>PyPGx.EfficientDV.diploid_sampling_in_haplotypes</b><br />
        <i>Boolean? </i> &mdash;
         Use diploid sampling strategy for haplotype selection <br />
</p>
<p name="PyPGx.EfficientDV.optimization_level">
        <b>PyPGx.EfficientDV.optimization_level</b><br />
        <i>Int? </i> &mdash;
         TensorRT builder optimization level (0-5) used by call_variants when building the engine. Defaults to 1 for germline and 5 for somatic runs. <br />
</p>
<p name="PyPGx.EfficientDV.output_call_variants_tfrecords">
        <b>PyPGx.EfficientDV.output_call_variants_tfrecords</b><br />
        <i>Boolean </i> &mdash;
         Output TFRecords produced by call_variants <br />
</p>
<p name="PyPGx.EfficientDV.run_ploidy_estimation">
        <b>PyPGx.EfficientDV.run_ploidy_estimation</b><br />
        <i>Boolean </i> &mdash;
         Run VCF-based ploidy estimation and chrX/Y haploid conversion for germline samples. Default: false; enabled by germline use cases. <br />
</p>
<p name="PyPGx.EfficientDV.sex_chromosomes">
        <b>PyPGx.EfficientDV.sex_chromosomes</b><br />
        <i>Array[String] </i> &mdash;
         Sex chromosome names to exclude from autosomal ploidy baseline and to convert to haploid outside the PARs for XY samples. Defaults support chr-prefixed and non-prefixed human references. <br />
</p>
<p name="PyPGx.EfficientDV.strong_call_threshold">
        <b>PyPGx.EfficientDV.strong_call_threshold</b><br />
        <i>Float </i> &mdash;
         call_variants second-pass threshold, used only when ensemble_size >= 2, where it must satisfy 0 < threshold <= 1. Inputs whose maximal probability is <= this threshold are re-evaluated; higher-scoring inputs keep their first-pass result. <br />
</p>
<p name="PyPGx.EfficientDV.ensemble_reference_rows">
        <b>PyPGx.EfficientDV.ensemble_reference_rows</b><br />
        <i>Int </i> &mdash;
         Reference rows per band, passed to call_variants as --second-pass-reference-lines <br />
</p>
<p name="PyPGx.EfficientDV.hard_qual_filter">
        <b>PyPGx.EfficientDV.hard_qual_filter</b><br />
        <i>Int </i> &mdash;
         Any variant with QUAL < hard_qual_filter will be discarded from the VCF file <br />
</p>
<p name="PyPGx.EfficientDV.allele_frequency_ratio">
        <b>PyPGx.EfficientDV.allele_frequency_ratio</b><br />
        <i>Float? </i> &mdash;
         Minimal ratio between the allele frequency in tumor and normal for non h indels and snvs, for vcf filtering <br />
</p>
<p name="PyPGx.EfficientDV.h_indel_vaf_to_pass">
        <b>PyPGx.EfficientDV.h_indel_vaf_to_pass</b><br />
        <i>Float? </i> &mdash;
         Minimal variant allele frequency for h-indels to not filter out by allele frequency ratio <br />
</p>
<p name="PyPGx.EfficientDV.h_indel_allele_frequency_ratio">
        <b>PyPGx.EfficientDV.h_indel_allele_frequency_ratio</b><br />
        <i>Float? </i> &mdash;
         Minimal ratio between the allele frequency in tumor and normal for h-indels for vcf filtering <br />
</p>
<p name="PyPGx.EfficientDV.ug_post_processing_extra_args">
        <b>PyPGx.EfficientDV.ug_post_processing_extra_args</b><br />
        <i>String </i> &mdash;
         Additional arguments for post-processing <br />
</p>
<p name="PyPGx.EfficientDV.run_roh">
        <b>PyPGx.EfficientDV.run_roh</b><br />
        <i>Boolean </i> &mdash;
         Whether to call runs of homozygosity (ROH). Enabled by default in the germline WGS use-cases, off otherwise. Requires a reference genome that has a roh_blacklist resource (the hg38 builds and b37) unless roh_blacklist_override is given <br />
</p>
<p name="PyPGx.EfficientDV.roh_af_default">
        <b>PyPGx.EfficientDV.roh_af_default</b><br />
        <i>Float </i> &mdash;
         Alternate allele frequency assumed for every marker by the ROH caller, in place of a population frequency table <br />
</p>
<p name="PyPGx.EfficientDV.input_flow_order">
        <b>PyPGx.EfficientDV.input_flow_order</b><br />
        <i>String? </i> &mdash;
         Flow order. If not provided, it will be extracted from the CRAM header <br />
</p>
<p name="PyPGx.EfficientDV.call_variants_gpu_type_override">
        <b>PyPGx.EfficientDV.call_variants_gpu_type_override</b><br />
        <i>String? </i> &mdash;
         Pin AWS HealthOmics UGCallVariants to a single GPU tier (e.g. 'nvidia-tesla-t4', 'nvidia-tesla-a10g', 'nvidia-l4') instead of the L4->A10G->T4 fallback cascade; the pinned tier is retried up to 3 times for capacity. Leave unset for automatic fallback. <br />
</p>
<p name="PyPGx.EfficientDV.call_variants_gpus">
        <b>PyPGx.EfficientDV.call_variants_gpus</b><br />
        <i>Int </i> &mdash;
         Number of GPUs for call_variants <br />
</p>
<p name="PyPGx.EfficientDV.call_variants_cpus">
        <b>PyPGx.EfficientDV.call_variants_cpus</b><br />
        <i>Int </i> &mdash;
         Number of CPUs for call_variants <br />
</p>
<p name="PyPGx.EfficientDV.call_variants_threads">
        <b>PyPGx.EfficientDV.call_variants_threads</b><br />
        <i>Int </i> &mdash;
         Number of decompression threads for call_variants <br />
</p>
<p name="PyPGx.EfficientDV.call_variants_uncompr_buf_size_gb">
        <b>PyPGx.EfficientDV.call_variants_uncompr_buf_size_gb</b><br />
        <i>Int </i> &mdash;
         Memory-sizing factor in GB per inference thread. It is retained for task memory allocation and is not passed to call_variants. <br />
</p>
<p name="PyPGx.EfficientDV.HaplotypeSampling.kmer_length">
        <b>PyPGx.EfficientDV.HaplotypeSampling.kmer_length</b><br />
        <i>Int </i> &mdash;
         K-mer length for KMC counting (default: 29) <br />
</p>
<p name="PyPGx.EfficientDV.HaplotypeSampling.min_kmer_count">
        <b>PyPGx.EfficientDV.HaplotypeSampling.min_kmer_count</b><br />
        <i>Int </i> &mdash;
         Minimum k-mer count threshold for sampling (default: 2) <br />
</p>
<p name="PyPGx.EfficientDV.HaplotypeSampling.window_size">
        <b>PyPGx.EfficientDV.HaplotypeSampling.window_size</b><br />
        <i>Int </i> &mdash;
         Sliding window size for seqkit (default: 50000) <br />
</p>
<p name="PyPGx.EfficientDV.HaplotypeSampling.step_size">
        <b>PyPGx.EfficientDV.HaplotypeSampling.step_size</b><br />
        <i>Int </i> &mdash;
         Sliding window step size for seqkit (default: 50000) <br />
</p>
<p name="PyPGx.EfficientDV.HaplotypeSampling.minimap2_preset">
        <b>PyPGx.EfficientDV.HaplotypeSampling.minimap2_preset</b><br />
        <i>String </i> &mdash;
         Minimap2 preset for alignment (default: asm5) <br />
</p>

### Optional reference files
<p name="PyPGx.EfficientDV.haplotype_alignment_reference_fasta">
        <b>PyPGx.EfficientDV.haplotype_alignment_reference_fasta</b><br />
        <i>File? </i> &mdash;
         Reference FASTA that haplotype sampling aligns the sampled haplotypes to (default: the main reference). Use the reference the model's training haplotypes were aligned to (e.g. GRCh38_GIABv3.fasta) <br />
</p>
<p name="PyPGx.EfficientDV.haplotype_alignment_reference_fasta_index">
        <b>PyPGx.EfficientDV.haplotype_alignment_reference_fasta_index</b><br />
        <i>File? </i> &mdash;
         Index (.fai) of haplotype_alignment_reference_fasta <br />
</p>
<p name="PyPGx.EfficientDV.ref_gbz_for_haplotypes">
        <b>PyPGx.EfficientDV.ref_gbz_for_haplotypes</b><br />
        <i>File? </i> &mdash;
         Pangenome GBZ index file for haplotype sampling (required if run_haplotype_sampling is true and pangenome_haplotypes is not provided) <br />
</p>
<p name="PyPGx.EfficientDV.ref_hapl">
        <b>PyPGx.EfficientDV.ref_hapl</b><br />
        <i>File? </i> &mdash;
         Pre-computed haplotype index file (.hapl) for haplotype sampling (required if run_haplotype_sampling is true and pangenome_haplotypes is not provided) <br />
</p>
<p name="PyPGx.EfficientDV.model_serialized">
        <b>PyPGx.EfficientDV.model_serialized</b><br />
        <i>File? </i> &mdash;
         Prebuilt TensorRT first-pass engine matching the model, GPU and TensorRT version. Takes precedence over model_onnx for the first pass. For local second-pass subpasses (non-GPU-ensemble model) the same engine is reused for the second pass. <br />
</p>
<p name="PyPGx.EfficientDV.model_serialized_second_pass">
        <b>PyPGx.EfficientDV.model_serialized_second_pass</b><br />
        <i>File? </i> &mdash;
         Prebuilt TensorRT second-pass engine of a GPU ensemble model, built for k = ensemble_size on the same GPU/TensorRT version as model_serialized. Requires ensemble_size >= 2. <br />
</p>
<p name="PyPGx.EfficientDV.roh_blacklist_override">
        <b>PyPGx.EfficientDV.roh_blacklist_override</b><br />
        <i>File? </i> &mdash;
         BED of alignment-artefact regions to exclude from the reported runs of homozygosity, overriding the genome default (ENCODE blacklist v2) <br />
</p>
<p name="PyPGx.EfficientDV.annotation_intervals">
        <b>PyPGx.EfficientDV.annotation_intervals</b><br />
        <i>Array[File]? </i> &mdash;
         List of bed files for VCF annotation <br />
</p>
<p name="PyPGx.EfficientDV.ref_dbsnp">
        <b>PyPGx.EfficientDV.ref_dbsnp</b><br />
        <i>File? </i> &mdash;
         DbSNP vcf for the annotation of known variants <br />
</p>
<p name="PyPGx.EfficientDV.ref_dbsnp_index">
        <b>PyPGx.EfficientDV.ref_dbsnp_index</b><br />
        <i>File? </i> &mdash;
         DbSNP vcf index <br />
</p>
</details>


## Outputs
<p name="PyPGx.allele_fraction_profiles">
        <b>PyPGx.allele_fraction_profiles</b><br />
        <i>Array[File]</i><br />
        Allele fraction profiles for each gene
</p>
<p name="PyPGx.alleles">
        <b>PyPGx.alleles</b><br />
        <i>Array[File]</i><br />
        Alleles for each gene
</p>
<p name="PyPGx.cnv_calls">
        <b>PyPGx.cnv_calls</b><br />
        <i>Array[File]</i><br />
        CNV calls for each gene
</p>
<p name="PyPGx.consolidated_variants">
        <b>PyPGx.consolidated_variants</b><br />
        <i>Array[File]</i><br />
        Consolidated variants for each gene
</p>
<p name="PyPGx.copy_number_profiles">
        <b>PyPGx.copy_number_profiles</b><br />
        <i>Array[File]</i><br />
        Copy number profiles for each gene
</p>
<p name="PyPGx.copy_numbers">
        <b>PyPGx.copy_numbers</b><br />
        <i>Array[File]</i><br />
        Copy numbers for each gene
</p>
<p name="PyPGx.genotypes">
        <b>PyPGx.genotypes</b><br />
        <i>Array[File]</i><br />
        Genotypes for each gene
</p>
<p name="PyPGx.imported_variants">
        <b>PyPGx.imported_variants</b><br />
        <i>Array[File]</i><br />
        Imported variants for each gene
</p>
<p name="PyPGx.phased_variants">
        <b>PyPGx.phased_variants</b><br />
        <i>Array[File]</i><br />
        Phased variants for each gene
</p>
<p name="PyPGx.phenotypes">
        <b>PyPGx.phenotypes</b><br />
        <i>Array[File]</i><br />
        Phenotypes for each gene
</p>
<p name="PyPGx.read_depths">
        <b>PyPGx.read_depths</b><br />
        <i>Array[File]</i><br />
        Read depths for each gene
</p>
<p name="PyPGx.output_vcf">
        <b>PyPGx.output_vcf</b><br />
        <i>File</i><br />
        Output VCF file (either the input VCF file or the one produced by Efficient DV if no input VCF file was provided)
</p>
<p name="PyPGx.output_vcf_index">
        <b>PyPGx.output_vcf_index</b><br />
        <i>File</i><br />
        Output VCF index file (either the input VCF index file or the one produced by Efficient DV if no input VCF index file was provided)
</p>
<p name="PyPGx.results">
        <b>PyPGx.results</b><br />
        <i>File</i><br />
        Results for each gene
</p>

<hr />

> Generated using WDL AID (1.0.1)