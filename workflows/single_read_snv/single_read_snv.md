# SingleReadSNV
The Single Read SNV (SRSNV) pipeline is a read-centric de-noising framework, developed to overcome the limitations of traditional locus-centric variant calling, particularly in scenarios where rare mutations may be supported by only a single read. These rare mutations need to be distinguished from artefactual SNVs, which can derive from sequencing, library or alignment errors. To achieve this, we employed a supervised machine learning model trained to classify actual SNVs (labelled True or TP) from noise (False or FP). First, a comprehensive dataset capturing every candidate SNV is generated, along with a rich suite of annotations that describe sequencing quality, local sequence motifs, fragment-specific features, and locus-specific information. Randomly selected bases in the data matching the reference genome are collected and annotated as True, while low VAF (<=5%) SNVs in high-coverage (>=20x) regions (SNVs with low support, indicating they are likely to be artifacts) are annotated as False SNVs. Using these curated sets, we train an XGBoost classifier to robustly distinguish between true and artifactual SNVs. Once trained, the classifier assigns a calibrated quality score to each SNV in the input CRAM, providing a precise estimate of the residual error rate. To avoid overfitting, an ensemble of models (3) are trained on different sets of chromosomes and applied using a cross-validation scheme. 

The following input templates are available for different kinds of input data: 

1) `single_read_snv_template-ppmSeq.json` | Use this template for ppmSeq data. The input CRAM file should be trimmed, aligned and sorted, and contain the ppmSeq tags (e.g. st, et). 

2) `single_read_snv_template-ppmSeq_legacy_v5.json` | Use this template for LEGACY v5 ppmSeq data. This is an older version of the ppmSeq adapters, generally not available since 2024. The input CRAM file should be trimmed, aligned and sorted, and contain the ppmSeq tags (e.g. as, ts). 

3) `single_read_snv_template-Standard-WG.json` | Use this template for any non-ppmSeq data. 

## Inputs

### Required inputs
<p name="SingleReadSNV.input_cram_bam_list">
        <b>SingleReadSNV.input_cram_bam_list</b><br />
        <i>Array[File] </i> &mdash;
         Input CRAM file/s <br />
</p>
<p name="SingleReadSNV.input_cram_bam_index_list">
        <b>SingleReadSNV.input_cram_bam_index_list</b><br />
        <i>Array[File] </i> &mdash;
         Input CRAM index file/s <br />
</p>
<p name="SingleReadSNV.base_file_name">
        <b>SingleReadSNV.base_file_name</b><br />
        <i>String </i> &mdash;
         Base file name for output files. The output files will be named [base_file_name].with_ml_qual.vcf.gz <br />
</p>
<p name="SingleReadSNV.num_shards_featuremap">
        <b>SingleReadSNV.num_shards_featuremap</b><br />
        <i>Int </i> &mdash;
         Number of genomic shards to scatter the snvfind (CreateFeatureMap) step across. Higher values reduce wall-clock time but add scatter overhead. <br />
</p>

### Required parameters
<p name="SingleReadSNV.train_on_gpu">
        <b>SingleReadSNV.train_on_gpu</b><br />
        <i>Boolean </i> &mdash;
         Train the ML model on GPU, default: false <br />
</p>
<p name="SingleReadSNV.featuremap_params">
        <b>SingleReadSNV.featuremap_params</b><br />
        <i>FeatureMapParams </i> &mdash;
         FeatureMap parameters, recommended value set in the template. <br />
</p>
<p name="SingleReadSNV.features">
        <b>SingleReadSNV.features</b><br />
        <i>Array[String] </i> &mdash;
         Features to be used for training the SNV quality model, should match pre trained model if one is given, recommended value set in the template. <br />
</p>
<p name="SingleReadSNV.xgboost_params_file">
        <b>SingleReadSNV.xgboost_params_file</b><br />
        <i>File </i> &mdash;
         XGBoost parameters file for training the SNV quality model, recommended value set in the template. <br />
</p>
<p name="SingleReadSNV.min_coverage_to_train_model">
        <b>SingleReadSNV.min_coverage_to_train_model</b><br />
        <i>Float </i> &mdash;
         Minimum coverage to train the ML model, needed as label assignment (true/false SNV) is unreliable at low coverages, the recommended value is set in the template <br />
</p>

### Optional inputs
<details>
<summary> Show/Hide </summary>
<p name="SingleReadSNV.pre_trained_model_files">
        <b>SingleReadSNV.pre_trained_model_files</b><br />
        <i>SingleReadSNVModel? &mdash; Default: None</i><br />
        Pre-trained ML model json files and .srsnv_metadata.json file. if provided the model will be used for inference and no self-trained model will be created. Use with care, the model must be trained on the same data type with the same features
</p>
<p name="SingleReadSNV.raise_exceptions_in_report">
        <b>SingleReadSNV.raise_exceptions_in_report</b><br />
        <i>Boolean &mdash; Default: None</i><br />
        Raise and exception and fail the pipeline if an error is raised in the QC report
</p>
<p name="SingleReadSNV.override_memory_gb_CreateFeatureMap">
        <b>SingleReadSNV.override_memory_gb_CreateFeatureMap</b><br />
        <i>Int? &mdash; Default: None</i><br />
        Override memory in GB for the CreateFeatureMap task, default: 2 (GiB). If an out of memory error occurs in the CreateFeatureMap task, try increasing this value, e.g. double it.
</p>
<p name="SingleReadSNV.override_memory_gb_PrepareRawFeatureMap">
        <b>SingleReadSNV.override_memory_gb_PrepareRawFeatureMap</b><br />
        <i>Int? &mdash; Default: None</i><br />
        Override memory in GB for the PrepareRawFeatureMap task, default: 128 (GiB). If an out of memory error occurs in the PrepareRawFeatureMap task, try increasing this value, e.g. double it.
</p>
<p name="SingleReadSNV.override_memory_gb_PrepareRandomSampleFeatureMap">
        <b>SingleReadSNV.override_memory_gb_PrepareRandomSampleFeatureMap</b><br />
        <i>Int? &mdash; Default: None</i><br />
        Override memory in GB for the PrepareRandomSampleFeatureMap task, default: 16 (GiB). If an out of memory error occurs in the PrepareRandomSampleFeatureMap task, try increasing this value, e.g. double it.
</p>
<p name="SingleReadSNV.override_memory_gb_MergeSnvfindStats">
        <b>SingleReadSNV.override_memory_gb_MergeSnvfindStats</b><br />
        <i>Int? &mdash; Default: None</i><br />
        Override memory in GB for the MergeSnvfindStats task, default: 4 (GiB). Deeply-sequenced samples produce many featuremap shards; if the merge stalls or runs out of memory, try increasing this value, e.g. double it.
</p>
<p name="SingleReadSNV.override_memory_gb_TrainModel">
        <b>SingleReadSNV.override_memory_gb_TrainModel</b><br />
        <i>Int? &mdash; Default: None</i><br />
        Override memory in GB for the TrainModel task, default: 32 (GiB). If an out of memory error occurs in the TrainModel task, try increasing this value, e.g. double it.
</p>

### Optional inputs
<p name="SingleReadSNV.sorter_json_stats_file_list">
        <b>SingleReadSNV.sorter_json_stats_file_list</b><br />
        <i>Array[File]? </i> &mdash;
         (Optional) Sorter json stats files. Provide EITHER these files OR both mean_coverage and total_aligned_bases. <br />
</p>
<p name="SingleReadSNV.reference_genome">
        <b>SingleReadSNV.reference_genome</b><br />
        <i>String </i> &mdash;
         Genome type selector, determines the reference genome and the genome-dependent annotation and interval resources. Supported values: hg38, hg38_nist_v3_with_decoy. <br />
</p>
<p name="SingleReadSNV.exclude_from_training_vcf_list">
        <b>SingleReadSNV.exclude_from_training_vcf_list</b><br />
        <i>Array[File]? </i> &mdash;
         (Optional) VCFs whose variants are annotated and excluded from model training, e.g. a matched germline call set. <br />
</p>
<p name="SingleReadSNV.exclude_from_training_vcf_index_list">
        <b>SingleReadSNV.exclude_from_training_vcf_index_list</b><br />
        <i>Array[File]? </i> &mdash;
         (Optional) Indices of exclude_from_training_vcf_list, in the same order. <br />
</p>
<p name="SingleReadSNV.include_in_inference_vcf_list">
        <b>SingleReadSNV.include_in_inference_vcf_list</b><br />
        <i>Array[File]? </i> &mdash;
         (Optional) VCFs whose variants are annotated and included in inference, e.g. a tumour signature. <br />
</p>
<p name="SingleReadSNV.include_in_inference_vcf_index_list">
        <b>SingleReadSNV.include_in_inference_vcf_index_list</b><br />
        <i>Array[File]? </i> &mdash;
         (Optional) Indices of include_in_inference_vcf_list, in the same order. <br />
</p>
<p name="SingleReadSNV.pcawg_vcf">
        <b>SingleReadSNV.pcawg_vcf</b><br />
        <i>File? </i> &mdash;
         (Optional) PCAWG somatic mutation VCF used to annotate the featuremap with the PCAWG field. <br />
</p>
<p name="SingleReadSNV.pcawg_vcf_index">
        <b>SingleReadSNV.pcawg_vcf_index</b><br />
        <i>File? </i> &mdash;
         (Optional) Index of pcawg_vcf. <br />
</p>
<p name="SingleReadSNV.random_sample_trinuc_freq">
        <b>SingleReadSNV.random_sample_trinuc_freq</b><br />
        <i>File? </i> &mdash;
         (Optional) CSV or TSV file with trinucleotide frequencies for the random sample, used to shape the sampling. Defaults to the reference trinucleotide frequencies of reference_genome. <br />
</p>
<p name="SingleReadSNV.exclude_from_training_field_name">
        <b>SingleReadSNV.exclude_from_training_field_name</b><br />
        <i>String </i> &mdash;
         INFO field name for the exclude-from-training annotation in the featuremap VCF. Default: EXCLUDE_TRAINING <br />
</p>
<p name="SingleReadSNV.include_in_inference_field_name">
        <b>SingleReadSNV.include_in_inference_field_name</b><br />
        <i>String </i> &mdash;
         INFO field name for the include-in-inference annotation in the featuremap VCF. Default: INCLUDE_INFERENCE <br />
</p>
<p name="SingleReadSNV.pcawg_field_name">
        <b>SingleReadSNV.pcawg_field_name</b><br />
        <i>String </i> &mdash;
         INFO field name for the PCAWG annotation in the featuremap VCF. Default: PCAWG <br />
</p>
<p name="SingleReadSNV.include_vcf_bcftools_filter_args">
        <b>SingleReadSNV.include_vcf_bcftools_filter_args</b><br />
        <i>String </i> &mdash;
         Bcftools filter arguments applied to include-in-inference VCFs before annotation. Default: '-f PASS --type snps -m2 -M2' (PASS biallelic SNPs only). Override if your VCFs lack a PASS filter. <br />
</p>
<p name="SingleReadSNV.create_md5_checksum_outputs">
        <b>SingleReadSNV.create_md5_checksum_outputs</b><br />
        <i>Boolean </i> &mdash;
         Create md5 checksum for requested output files <br />
</p>
<p name="SingleReadSNV.mean_coverage">
        <b>SingleReadSNV.mean_coverage</b><br />
        <i>Float? </i> &mdash;
         (Optional) Mean coverage value. Provide together with total_aligned_bases and without sorter_json_stats_file_list. <br />
</p>
<p name="SingleReadSNV.total_aligned_bases">
        <b>SingleReadSNV.total_aligned_bases</b><br />
        <i>String? </i> &mdash;
         (Optional) Total aligned bases used for downsampling rate calculation. Provide together with mean_coverage and without sorter_json_stats_file_list. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.base_file_name">
        <b>SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.base_file_name</b><br />
        <i>String? </i> &mdash;
         Base file name for output files. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.exclude_regions">
        <b>SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.exclude_regions</b><br />
        <i>Array[File]? </i> &mdash;
         Regions to exclude from the output vcf. Supported formats are bed, bed.gz, vcf, vcf.gz. VCF exclusion is done using bcftools view -T ^regions, by position and not by ref and alt. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.include_regions">
        <b>SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.include_regions</b><br />
        <i>Array[File]? </i> &mdash;
         Regions to include in the output vcf. Supported formats are bed, bed.gz. Inclusion is done using 'bcftools view -T'. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.disk_size">
        <b>SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.disk_size</b><br />
        <i>Int </i> &mdash;
         Size of the local disk to use for this task, in GB. By default it is calculated from the input file sizes. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.memory_gb">
        <b>SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.memory_gb</b><br />
        <i>Int </i> &mdash;
         Amount of memory to use for this task, in GB. Default is 4 (GB). <br />
</p>
<p name="SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.cpus">
        <b>SingleReadSNV.FeatureMapPrep.FilterIncludeVcf.cpus</b><br />
        <i>Int </i> &mdash;
         Number of cpus to use for this task. Default is 4. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.base_file_name">
        <b>SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.base_file_name</b><br />
        <i>String? </i> &mdash;
         Base file name for output files. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.exclude_regions">
        <b>SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.exclude_regions</b><br />
        <i>Array[File]? </i> &mdash;
         Regions to exclude from the output vcf. Supported formats are bed, bed.gz, vcf, vcf.gz. VCF exclusion is done using bcftools view -T ^regions, by position and not by ref and alt. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.include_regions">
        <b>SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.include_regions</b><br />
        <i>Array[File]? </i> &mdash;
         Regions to include in the output vcf. Supported formats are bed, bed.gz. Inclusion is done using 'bcftools view -T'. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.disk_size">
        <b>SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.disk_size</b><br />
        <i>Int </i> &mdash;
         Size of the local disk to use for this task, in GB. By default it is calculated from the input file sizes. <br />
</p>
<p name="SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.memory_gb">
        <b>SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.memory_gb</b><br />
        <i>Int </i> &mdash;
         Amount of memory to use for this task, in GB. Default is 4 (GB). <br />
</p>
<p name="SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.cpus">
        <b>SingleReadSNV.FeatureMapPrepPathB.FilterIncludeVcf.cpus</b><br />
        <i>Int </i> &mdash;
         Number of cpus to use for this task. Default is 4. <br />
</p>

### Optional parameters
<p name="SingleReadSNV.single_read_snv_params">
        <b>SingleReadSNV.single_read_snv_params</b><br />
        <i>SingleReadSNVParams? </i> &mdash;
         SingleReadSNV parameters, recommended value set in the template. <br />
</p>

### Optional reference files
<p name="SingleReadSNV.annotation_files">
        <b>SingleReadSNV.annotation_files</b><br />
        <i>FeaturemapAnnotationFiles? </i> &mdash;
         (Optional) Annotation files for featuremap generation: dbSNP, gnomAD, and UG High Confidence Regions with their indices. Defaults to the resources of reference_genome; provide this to override the whole set. <br />
</p>
<p name="SingleReadSNV.scatter_interval_list">
        <b>SingleReadSNV.scatter_interval_list</b><br />
        <i>File? </i> &mdash;
         (Optional) Interval list defining the genomic regions to scatter snvfind across. Defaults to the scatter interval list of reference_genome. <br />
</p>
</details>


## Outputs
<p name="SingleReadSNV.featuremap">
        <b>SingleReadSNV.featuremap</b><br />
        <i>File</i><br />
        FeatureMap VCF file with SNVQ values
</p>
<p name="SingleReadSNV.featuremap_index">
        <b>SingleReadSNV.featuremap_index</b><br />
        <i>File</i><br />
        FeatureMap VCF index file
</p>
<p name="SingleReadSNV.featuremap_random_sample">
        <b>SingleReadSNV.featuremap_random_sample</b><br />
        <i>File?</i><br />
        Downsampled FeatureMap VCF file for training
</p>
<p name="SingleReadSNV.featuremap_random_sample_index">
        <b>SingleReadSNV.featuremap_random_sample_index</b><br />
        <i>File?</i><br />
        Downsampled FeatureMap VCF index file
</p>
<p name="SingleReadSNV.downsampling_rate">
        <b>SingleReadSNV.downsampling_rate</b><br />
        <i>Float</i><br />
        The downsampling rate used to create the random sample featuremap
</p>
<p name="SingleReadSNV.snv_qualities_assigned">
        <b>SingleReadSNV.snv_qualities_assigned</b><br />
        <i>Boolean</i><br />
        Indicates whether SNV qualities were assigned (coverage was sufficient to train the model, over min_coverage_to_train_model), otherwise a FeatureMap with no quality scores is generated
</p>
<p name="SingleReadSNV.used_self_trained_model">
        <b>SingleReadSNV.used_self_trained_model</b><br />
        <i>Boolean</i><br />
        Indicates whether a self-trained model was used for inference, otherwise a pre-trained model was used (if snv_qualities_assigned) or no model was used
</p>
<p name="SingleReadSNV.md5_checksums_json">
        <b>SingleReadSNV.md5_checksums_json</b><br />
        <i>File?</i><br />
        json file that will contain md5 checksums for requested output files
</p>
<p name="SingleReadSNV.raw_filtered_featuremap_parquet">
        <b>SingleReadSNV.raw_filtered_featuremap_parquet</b><br />
        <i>File?</i><br />
        Filtered parquet dataframe of raw featuremap for training
</p>
<p name="SingleReadSNV.random_sample_trinuc_freq_stats">
        <b>SingleReadSNV.random_sample_trinuc_freq_stats</b><br />
        <i>File?</i><br />
        (Optional) CSV or TSV file with trinucleotide frequencies for the random sample.
</p>
<p name="SingleReadSNV.featuremap_df">
        <b>SingleReadSNV.featuremap_df</b><br />
        <i>File?</i><br />
        Parquet file with model data, including features and labels
</p>
<p name="SingleReadSNV.application_qc_h5">
        <b>SingleReadSNV.application_qc_h5</b><br />
        <i>File?</i><br />
        Application QC statistics h5 file
</p>
<p name="SingleReadSNV.report_html">
        <b>SingleReadSNV.report_html</b><br />
        <i>File?</i><br />
        SRSNV QC report html file
</p>
<p name="SingleReadSNV.srsnv_metadata_json">
        <b>SingleReadSNV.srsnv_metadata_json</b><br />
        <i>File?</i><br />
        Metadata JSON file for the SNV quality model, containing information about the model, features, and training parameters
</p>
<p name="SingleReadSNV.model_files">
        <b>SingleReadSNV.model_files</b><br />
        <i>Array[File]?</i><br />
        Array of model files, each file should be used for a specific set of chromosome
</p>

<hr />

> Generated using WDL AID (1.0.1)