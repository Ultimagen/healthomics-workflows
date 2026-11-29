# GermlineCNVPipeline
Runs single sample germline CNV calling without a cohort: <br>1. 100 bp read depth (all reads and MAPQ>=20)<br>2. depth CNV calling: GC correction on the sample, sex chromosome copy numbers from depth, change-point segmentation and one call per event<br>3. split-read and discordant-pair candidates for short events (pairs: paired-end only), split-read and discordant-pair evidence and breakpoint refinement<br>4. Optional (run_cnmops): cn.mops calls with the genome's cohort, added as candidates<br>5. Applies ML model to estimate quality of the CNV, and merges overlapping PASS calls of the same type<br>6. If given - combines the CNV calls with SV calls

## Inputs

### Required inputs
<p name="GermlineCNVPipeline.base_file_name">
        <b>GermlineCNVPipeline.base_file_name</b><br />
        <i>String </i> &mdash;
         Sample name <br />
</p>
<p name="GermlineCNVPipeline.input_bam_file">
        <b>GermlineCNVPipeline.input_bam_file</b><br />
        <i>File </i> &mdash;
         Input sample BAM/CRAM file <br />
</p>
<p name="GermlineCNVPipeline.input_bam_file_index">
        <b>GermlineCNVPipeline.input_bam_file_index</b><br />
        <i>File </i> &mdash;
         Input sample BAI/CRAI index file <br />
</p>

### Required parameters
<p name="GermlineCNVPipeline.skip_filtering">
        <b>GermlineCNVPipeline.skip_filtering</b><br />
        <i>Boolean </i> &mdash;
         Whether to skip CNV filtering step, default is False <br />
</p>
<p name="GermlineCNVPipeline.cushion_size">
        <b>GermlineCNVPipeline.cushion_size</b><br />
        <i>Int </i> &mdash;
         Cushion size around CNV breakpoints for split-read and discordant-pair analysis <br />
</p>

### Required references
<p name="GermlineCNVPipeline.reference_genome">
        <b>GermlineCNVPipeline.reference_genome</b><br />
        <i>String </i> &mdash;
         Genome selector. Supported values are hg38, b37, hg38_nist_v3_with_decoy and hg38_no_alt.  <br />
</p>

### Optional inputs
<p name="GermlineCNVPipeline.filtering_model">
        <b>GermlineCNVPipeline.filtering_model</b><br />
        <i>File? </i> &mdash;
         CNV filtering model, default in template, calls are not filtered if not provided <br />
</p>
<p name="GermlineCNVPipeline.depth_annotation_override">
        <b>GermlineCNVPipeline.depth_annotation_override</b><br />
        <i>File? </i> &mdash;
         Prebuilt reference annotation for the depth CNV caller (parquet from build_depth_annotation: GC, N, low-mappability and segdup fraction per 100 bp). Default: built in the run from the reference and the GIAB stratification BEDs <br />
</p>
<p name="GermlineCNVPipeline.ploidy_file">
        <b>GermlineCNVPipeline.ploidy_file</b><br />
        <i>File? </i> &mdash;
         cn.mops ploidy file of the cohort plus this sample (plus_male / plus_female), required with run_cnmops <br />
</p>
<p name="GermlineCNVPipeline.cohort_reads_count_matrix_override">
        <b>GermlineCNVPipeline.cohort_reads_count_matrix_override</b><br />
        <i>File? </i> &mdash;
         cn.mops cohort reads count matrix (rds) instead of the genome's cnv_normalization_cohort, e.g. an updated cohort <br />
</p>
<p name="GermlineCNVPipeline.sv_calls_vcf">
        <b>GermlineCNVPipeline.sv_calls_vcf</b><br />
        <i>File? </i> &mdash;
         SV calls in VCF format (MANTA-like, single record per SV call) to be used for annotation of combined CNV calls, default is empty and annotation is not performed.<br> The input tested is the output of structrual_variant_pipeline.wdl <br />
</p>
<p name="GermlineCNVPipeline.sv_calls_vcf_index">
        <b>GermlineCNVPipeline.sv_calls_vcf_index</b><br />
        <i>File? </i> &mdash;
         Index file for the SV calls VCF <br />
</p>
<p name="GermlineCNVPipeline.create_md5_checksum_outputs">
        <b>GermlineCNVPipeline.create_md5_checksum_outputs</b><br />
        <i>Boolean </i> &mdash;
         Create md5 checksum for requested output files <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCNVCalling.input_bam_file">
        <b>GermlineCNVPipeline.CnmopsCNVCalling.input_bam_file</b><br />
        <i>File? </i> &mdash;
         Input sample BAM/CRAM file. one of the `input_bam_file`, `input_sample_reads_count` or `bed_graph` must be set <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCNVCalling.input_bam_file_index">
        <b>GermlineCNVPipeline.CnmopsCNVCalling.input_bam_file_index</b><br />
        <i>File? </i> &mdash;
         Input sample BAI/CRAI index file <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCNVCalling.input_sample_reads_count">
        <b>GermlineCNVPipeline.CnmopsCNVCalling.input_sample_reads_count</b><br />
        <i>File? </i> &mdash;
         Inputs sample windowed coverage stored as GenomicRanges object in rds file. can be calculated using cn.mops::getReadCountsFromBAM R function.  one of the `input_bam_file`, `input_sample_reads_count` or `bed_graph` must be set <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCNVCalling.SingleSampleReadsCount.ref_seq_names">
        <b>GermlineCNVPipeline.CnmopsCNVCalling.SingleSampleReadsCount.ref_seq_names</b><br />
        <i>Array[String]? </i> &mdash;
         Chromosome names for which reads counts will be calculated. Mutually exclusive with genome_windows <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCNVCalling.SingleSampleReadsCount.window_length">
        <b>GermlineCNVPipeline.CnmopsCNVCalling.SingleSampleReadsCount.window_length</b><br />
        <i>Int? </i> &mdash;
         Window lenght for which reads counts will be calculated for. Mutually exclusive with genome_windows <br />
</p>

### Optional parameters
<p name="GermlineCNVPipeline.filtering_model_decision_threshold">
        <b>GermlineCNVPipeline.filtering_model_decision_threshold</b><br />
        <i>Int? </i> &mdash;
         Decision threshold for the filtering model, default is set in template. Lower- less stringent, Higher- more stringent <br />
</p>
<p name="GermlineCNVPipeline.sex_karyotype">
        <b>GermlineCNVPipeline.sex_karyotype</b><br />
        <i>String? </i> &mdash;
         Sex karyotype (XX, XY, XXY, XYY, X0, XXX, XXXY): one X makes chrX haploid, a Y makes chrY haploid, no Y leaves chrY not called. Default: inferred from depth; if ambiguous, chrX and chrY are not called <br />
</p>
<p name="GermlineCNVPipeline.min_pair_span">
        <b>GermlineCNVPipeline.min_pair_span</b><br />
        <i>Int? </i> &mdash;
         Minimum span (template length) of a discordant read pair for it to count as duplication or deletion evidence. Defaults to 800 in the tool <br />
</p>
<p name="GermlineCNVPipeline.is_paired_end">
        <b>GermlineCNVPipeline.is_paired_end</b><br />
        <i>Boolean </i> &mdash;
         Input reads are paired-end; adds discordant-pair CNV candidates (PairCnvCandidates) <br />
</p>
<p name="GermlineCNVPipeline.run_cnmops">
        <b>GermlineCNVPipeline.run_cnmops</b><br />
        <i>Boolean </i> &mdash;
         Also run cn.mops with the genome's cohort and add its calls as candidates, default false <br />
</p>
<p name="GermlineCNVPipeline.min_sv_length_to_integrate">
        <b>GermlineCNVPipeline.min_sv_length_to_integrate</b><br />
        <i>Int </i> &mdash;
         Minimum length (bp) of the SV DEL / DUP calls merged with the CNV calls when sv_calls_vcf is given; shorter SV calls are kept unmerged. Default is 500, the minimum CNV call length <br />
</p>
<p name="GermlineCNVPipeline.skip_figure_generation">
        <b>GermlineCNVPipeline.skip_figure_generation</b><br />
        <i>Boolean? </i> &mdash;
         Skip CNV calls figure generation. Default is: False <br />
</p>
<p name="GermlineCNVPipeline.DepthTrack.merged_loci_bed">
        <b>GermlineCNVPipeline.DepthTrack.merged_loci_bed</b><br />
        <i>File? </i> &mdash;
         Loci for coverage extraction (BED or Picard interval list). Required unless window_size is given. <br />
</p>
<p name="GermlineCNVPipeline.DepthTrack.per_base_bedgraph">
        <b>GermlineCNVPipeline.DepthTrack.per_base_bedgraph</b><br />
        <i>Boolean </i> &mdash;
         Also output the per-base depth as a bedGraph without the zero-depth intervals (e.g. for cn.mops); needs no_per_base false. Default false <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCoverage.merged_loci_bed">
        <b>GermlineCNVPipeline.CnmopsCoverage.merged_loci_bed</b><br />
        <i>File? </i> &mdash;
         Loci for coverage extraction (BED or Picard interval list). Required unless window_size is given. <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCoverage.no_per_base">
        <b>GermlineCNVPipeline.CnmopsCoverage.no_per_base</b><br />
        <i>Boolean </i> &mdash;
         When true, pass --no-per-base to mosdepth. This skips per-base depth output while preserving regions and summary outputs. <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCNVCalling.cap_coverage_override">
        <b>GermlineCNVPipeline.CnmopsCNVCalling.cap_coverage_override</b><br />
        <i>Boolean? </i> &mdash;
         whether to cap extremely high average coverage windows to 2*cohort's average coverage quantile 99.9% value <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCNVCalling.save_hdf_override">
        <b>GermlineCNVPipeline.CnmopsCNVCalling.save_hdf_override</b><br />
        <i>Boolean? </i> &mdash;
         Whether to save sample reads counts/cohort including sample/cnmops output data in hdf5 format (additionally to RDS format). Default is: False. <br />
</p>
<p name="GermlineCNVPipeline.CnmopsCNVCalling.save_csv_override">
        <b>GermlineCNVPipeline.CnmopsCNVCalling.save_csv_override</b><br />
        <i>Boolean? </i> &mdash;
         Whether to save sample reads counts/cohort including sample/cnmops output data in csv format (additionally to RDS format). Default is: False. <br />
</p>
</details>


## Outputs
<p name="GermlineCNVPipeline.cnmops_cnv_calls_bed">
        <b>GermlineCNVPipeline.cnmops_cnv_calls_bed</b><br />
        <i>File?</i><br />
        CNMOPS CNV calls in bed format (only with run_cnmops)
</p>
<p name="GermlineCNVPipeline.cnmops_cnv_calls_vcf">
        <b>GermlineCNVPipeline.cnmops_cnv_calls_vcf</b><br />
        <i>File?</i><br />
        CNMOPS CNV calls in VCF format (only with run_cnmops)
</p>
<p name="GermlineCNVPipeline.cnmops_cnv_calls_vcf_index">
        <b>GermlineCNVPipeline.cnmops_cnv_calls_vcf_index</b><br />
        <i>File?</i><br />
        Index file for the CNMOPS CNV calls VCF (only with run_cnmops)
</p>
<p name="GermlineCNVPipeline.depth_cnv_calls_vcf">
        <b>GermlineCNVPipeline.depth_cnv_calls_vcf</b><br />
        <i>File</i><br />
        Depth CNV calls before split-read candidates, evidence and filtering, in VCF format
</p>
<p name="GermlineCNVPipeline.depth_cnv_calls_vcf_index">
        <b>GermlineCNVPipeline.depth_cnv_calls_vcf_index</b><br />
        <i>File</i><br />
        Index file for the depth CNV calls VCF
</p>
<p name="GermlineCNVPipeline.combined_cnv_calls_bed">
        <b>GermlineCNVPipeline.combined_cnv_calls_bed</b><br />
        <i>File</i><br />
        Final CNV calls in bed format
</p>
<p name="GermlineCNVPipeline.combined_cnv_calls_bed_vcf">
        <b>GermlineCNVPipeline.combined_cnv_calls_bed_vcf</b><br />
        <i>File</i><br />
        Final CNV calls in vcf format
</p>
<p name="GermlineCNVPipeline.combined_cnv_calls_bed_vcf_index">
        <b>GermlineCNVPipeline.combined_cnv_calls_bed_vcf_index</b><br />
        <i>File</i><br />
        Index of the final CNV calls in vcf format
</p>
<p name="GermlineCNVPipeline.split_read_evidence">
        <b>GermlineCNVPipeline.split_read_evidence</b><br />
        <i>File</i><br />
        BAM file with split read and discordant pair evidence supporting the CNV calls
</p>
<p name="GermlineCNVPipeline.split_read_evidence_index">
        <b>GermlineCNVPipeline.split_read_evidence_index</b><br />
        <i>File</i><br />
        Index file for the BAM with split read evidence supporting the CNV calls
</p>
<p name="GermlineCNVPipeline.depth_coverage">
        <b>GermlineCNVPipeline.depth_coverage</b><br />
        <i>File</i><br />
        100 bp read depth of the sample (mosdepth regions, all reads)
</p>
<p name="GermlineCNVPipeline.combined_coverage_plot">
        <b>GermlineCNVPipeline.combined_coverage_plot</b><br />
        <i>File?</i><br />
        CNV coverage plot in JPEG format (only generated if skip_figure_generation is false and sv_calls_vcf is not given)
</p>
<p name="GermlineCNVPipeline.combined_dup_del_plot">
        <b>GermlineCNVPipeline.combined_dup_del_plot</b><br />
        <i>File?</i><br />
        Duplication and deletion calls plot in JPEG format (only generated if skip_figure_generation is false and sv_calls_vcf is not given)
</p>
<p name="GermlineCNVPipeline.combined_copy_number_plot">
        <b>GermlineCNVPipeline.combined_copy_number_plot</b><br />
        <i>File?</i><br />
        Copy number calls plot in JPEG format (only generated if skip_figure_generation is false and sv_calls_vcf is not given)
</p>
<p name="GermlineCNVPipeline.md5_checksums_json">
        <b>GermlineCNVPipeline.md5_checksums_json</b><br />
        <i>File?</i><br />
        json file that will contain md5 checksums for requested output files
</p>

<hr />

> Generated using WDL AID (1.0.1)