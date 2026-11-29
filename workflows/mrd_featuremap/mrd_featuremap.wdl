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
#

# DESCRIPTION
# Runs substitution error analysis for Ultima Genomics data. Includes three parts:
# 1. Substitution error analysis, including FeatureMap generation
# 2. Optional generation of a new MRD somatic signature using the somatic_mutations_pipeline.wdl
# 3. Intersection of signature from #2 and any other input signatures with FeatureMap from #1 and prepartion of data
#    for MRD analysis

# CHANGELOG in reverse chronological order
# 1.9.0 Removed the option to generate new signature
# 1.7.0 Now using SingleReadSNV pipeline instead of SubstitutionAnalysis, added a GenerateControlSignaturesFromDatabase task
# 1.3.1 Initial release

import "tasks/general_tasks.wdl" as UGGeneralTasks
import "tasks/mrd.wdl" as UGMrdTasks
import "tasks/structs.wdl" as Structs  # !UnusedImport
import "tasks/globals.wdl" as Globals
import "tasks/genome_resources.wdl" as GenomeResourcesLib

workflow MRDFeatureMap {
    input {
        String pipeline_version = "1.38.0" # !UnusedDeclaration
        String base_file_name
        # Outputs from single_read_snv.wdl (cfDNA sample)
        File cfdna_featuremap
        File cfdna_featuremap_index
        File featuremap_df_file
        File srsnv_metadata_json
        # for coverage collection with gatk DepthOfCoverage (cfDNA sample)
        File cfdna_cram_bam
        File cfdna_cram_bam_index
        # Somatic signature files, matched from the same patient as the cfDNA sample, or control signatures
        File? external_matched_signature
        Array[File]? external_control_signatures
        # filter signatures
        String? bcftools_extra_args
        # Region filters. All four default to the resources of reference_genome; they are declared
        # without a WDL default so that an explicit [] still means "no filtering of this kind".
        Array[File]? include_regions
        Array[File]? exclude_regions_bed
        Array[File]? exclude_regions_vcf
        Array[File]? exclude_regions_vcf_indices
        # diluent germline vcfs
        Array[File]? diluent_germline_vcfs
        # final-analysis-level filters
        MrdAnalysisParams mrd_analysis_params
        # for generating db control signatures
        File? snv_database
        Int? n_synthetic_signatures
        # option to increase memory for the specific tasks
        Int? override_memory_gb_ExtractCoverageOverVcfFiles
        Int? override_memory_gb_FeatureMapIntersect
        Int? override_memory_gb_MrdDataAnalysis

        String reference_genome = "hg38"
        # Whole-struct override for the reference; defaults to the resources of reference_genome.
        References? references

        Int? preemptible_tries
        Boolean? no_address_override
        # Used for running on other clouds (aws)
        String? cloud_provider_override
        File? monitoring_script_input

        Boolean create_md5_checksum_outputs = false

        # When running on Terra, use workspace.name as this input to ensure that all tasks will only cache hit to runs in your
        # own workspace. This will prevent call caching from failing with "Cache Miss (10 failed copy attempts)". Outside of
        # Terra this can be left as the default empty String. This dummy input is only needed for tasks that have no inputs
        # specific to the sample being run (such as GetBwaVersion which does not take in any sample data).
        String dummy_input_for_call_caching = ""

        # winval validations
        #@wv not(" " in base_file_name or "#" in base_file_name or ',' in base_file_name)

        # signatures
        #@wv defined(external_matched_signature) or defined(external_control_signatures)
        #@wv defined(external_control_signatures) -> len(external_control_signatures) > 0
        # snv_database only matters when synthetic control signatures are requested; when
        # n_synthetic_signatures > 0 and snv_database is left out it defaults to reference_genome's.
        #@wv defined(snv_database) -> defined(n_synthetic_signatures)

        # reference genome
        #@wv reference_genome in {"hg38", "hg38_nist_v3_with_decoy"}
        #@wv defined(references) -> len(references) == 3
        #@wv defined(references) -> suffix(references['ref_fasta']) in {'.fasta', '.fa'}
        #@wv defined(references) -> suffix(references['ref_dict']) == '.dict'
        #@wv defined(references) -> suffix(references['ref_fasta_index']) == '.fai'
        #@wv defined(references) -> prefix(references['ref_fasta_index']) == references['ref_fasta']

        # input suffixes
        #@wv prefix(basename(cfdna_cram_bam_index)) == basename(cfdna_cram_bam)
        #@wv suffix(cfdna_cram_bam) in {'.bam', '.cram'}
        #@wv suffix(cfdna_cram_bam_index) in {'.bai', '.crai'}
        #@wv defined(include_regions) -> suffix(include_regions) <= {'.bed', '.gz'}
        #@wv defined(exclude_regions_bed) -> suffix(exclude_regions_bed) <= {'.bed', '.gz'}
        #@wv defined(exclude_regions_vcf) -> suffix(exclude_regions_vcf) <= {'.vcf', '.vcf.gz', '.gz'}
        #@wv defined(exclude_regions_vcf_indices) -> suffix(exclude_regions_vcf_indices) <= {'.tbi'}
        #@wv defined(exclude_regions_vcf_indices) -> defined(exclude_regions_vcf)
        #@wv defined(exclude_regions_vcf) and len(exclude_regions_vcf) > 0 -> defined(exclude_regions_vcf_indices)
        #@wv defined(exclude_regions_vcf) and defined(exclude_regions_vcf_indices) -> len(exclude_regions_vcf) == len(exclude_regions_vcf_indices)
        #@wv defined(snv_database) -> suffix(snv_database) in {'.gz'}
        #@wv defined(snv_database) -> suffix(prefix(snv_database)) in {'.vcf', '.vcf.gz'}
        #@wv suffix(featuremap_df_file) in {'.parquet'}
        ##@wv defined(diluent_germline_vcfs) and len(diluent_germline_vcfs)>0 -> suffix(diluent_germline_vcfs) <= {'.vcf', '.vcf.gz'}
    }

  meta {
      description : "The UG pipeline for tumor informed MRD measures the ctDNA variant allele fraction in cfDNA from the presence of tumor-specific SNVs. The input data is generally 3 aligned cram files:\n\n- cfDNA (plasma)\n\n- Tumor tissue (FFPE / FF)\n\n- Normal tissue (buffy coat / PBMCs)\n\n\n\nIt is possible to provide the cfDNA cram file only with an existing somatic vcf file.\n\n\n\nThe analysis of this MRD data is composed of three parts:\n\n1. Tumor signature mutation calling, where the tumor and normal tissues are used for finding the tumor somatic mutations signature with somatic variant calling (by default UG Somatic DeepVariant, though these can be provided from other callers).\n\n2. Single Read SNV pipeline, where all the SNV candidates compared to the reference genome are extracted from the cfDNA cram file to a FeatureMap vcf, annotated and assigned a quality score (SNVQ).\n\n3. Intersection and MRD data analysis, where the FeatureMap and signature are intersected and filtered, then reads supporting the tumor mutations are counted and a ctDNA variant allele fraction is measured. Control signatures can be added to estimate the background noise, e.g. from other cohort patients, and in addition control signatures are generated from a somatic mutation database. \n\n\n\nThis pipeline describes step #3, the intersection and MRD data analysis, once #1 and #2 are completed. The following input templates are available for different kinds of input data: 1) `mrd_featuremap_template-Matched-signature-with-cohort-with-quality-filtering.json` | Use this template to run MRD using a matched signature, including cohort controls (non-matched mutation signature vcf). Quality filtering is applied to matched and control signatures (suitable for EfficientDV output). 2) `mrd_featuremap_template-Matched-signature-without-cohort-with-quality-filtering.json` | Use this template to run MRD using a matched signature, without cohort controls (non-matched mutation signature vcf). Quality filtering is applied to matched and signature (suitable for EfficientDV output). 3) `mrd_featuremap_template-Matched-signature-with-cohort-without-quality-filtering.json` | Use this template to run MRD using a matched signature, with cohort controls (non-matched mutation signature vcf). Quality filtering is not applied to matched and signature (suitable for vcf files without a QUAL field). 4) `mrd_featuremap_template-Healthy-without-matched-with-cohort-with-quality-filtering.json` | Use this template to run MRD on a healthy control plasma without a matched signature, with cohort controls (non-matched mutation signature vcf). Quality filtering is applied to matched and signature (suitable for EfficientDV output)."
      author: "Ultima Genomics"
      WDL_AID: { exclude: [
          "pipeline_version",
          "cloud_provider_override",
          "no_address_override",
          "preemptible_tries",
          "dummy_input_for_call_caching",
          "monitoring_script_input",
          "Globals.glob",
          "Sentieon.Globals.glob",
          "AnnotateVCF.Globals.glob",
          "SingleSampleQC.Globals.glob",
          "VariantCallingEvaluation.Globals.glob",
          "MergeVcfsIntoBed.disk_size",
          "PadDiluentVcf.disk_size",
          "PadDiluentVcf.memory_gb",
          "PadDiluentVcf.cpus",
          "FilterMatchedOnExactAltAllele.disk_size",
          "FilterMatchedOnExactAltAllele.memory_gb",
          "FilterMatchedOnExactAltAllele.cpus",
          "FilterControlOnExactAltAllele.disk_size",
          "FilterControlOnExactAltAllele.memory_gb",
          "FilterControlOnExactAltAllele.cpus",
          "FilterDbOnExactAltAllele.disk_size",
          "FilterDbOnExactAltAllele.memory_gb",
          "FilterDbOnExactAltAllele.cpus",
          "MergeMd5sToJson.output_json"
      ]}
  }    

  parameter_meta {
      base_file_name: {
          help: "Base file name for output files.",
          type: "String", 
          category: "input_required"
      }
      cfdna_featuremap: {
          help: "FeatureMap file generated from the cfDNA CRAM file by the SingleReadSNV pipeline",
          type: "File",
          category: "input_required"
      }
      cfdna_featuremap_index: {
          help: "Respective index",
          type: "File",
          category: "input_required"
      }
      featuremap_df_file: {
          help: "Parquet file of the FeatureMap model data generated by the SingleReadSNV pipeline",
          type: "File",
          category: "input_required"
      }
      srsnv_metadata_json: {
          help: "Metadata json file output by the SingleReadSNV pipeline",
          type: "File",
          category: "input_required"
      }
      cfdna_cram_bam: {
          help: "CRAM or BAM file of cfDNA sample, must be equal to the input used for the SingleReadSNV pipeline that generated cfdna_featuremap",
          type: "File",
          category: "input_required"
      }
      cfdna_cram_bam_index: {
          help: "Respective index",
          type: "File",
          category: "input_required"
      }
      external_matched_signature: {
          help: "Optional signature matched to the patient from whom the cfDNA sample was taken, to be used as matched signature in the MRD analysis, leave blank if running a healthy control donor",
          type: "File",
          category: "input_optional"
      }
      external_control_signatures: {
          help: "Optional signatures from other individuals to be used as controls in the MRD analysis",
          type: "Array[File]",
          category: "input_optional"
      }
      bcftools_extra_args: {
          help: "Extra argument given after the 'bcftools view' command that filters the matched and control signatures. E.g. '-f PASS' to filter only PASS variants.",
          type: "String",
          category: "input_required"
      }
      include_regions: {
          help: "(Optional) Genomic regions to include in the analysis, bed files are accepted. Defaults to the UG High Confidence Regions of reference_genome. Pass an empty list to disable.",
          type: "Array[File]",
          category: "ref_optional"
      }
      exclude_regions_bed: {
          help: "(Optional) BED regions to exclude from the analysis (position-based filtering). Defaults to the MRD blacklist of reference_genome. Pass an empty list to disable.",
          type: "Array[File]",
          category: "ref_optional"
      }
      exclude_regions_vcf: {
          help: "(Optional) VCFs (bgzipped, tabix-indexed) to exclude from signatures by exact locus and alt allele. Defaults to the gnomAD common SNPs, dbSNP SNPs and panel of normals of reference_genome. Pass an empty list to disable.",
          type: "Array[File]",
          category: "ref_optional"
      }
      exclude_regions_vcf_indices: {
          help: "(Optional) Respective tabix indices for exclude_regions_vcf (same order). Required whenever exclude_regions_vcf is a non-empty list; must be omitted when exclude_regions_vcf is omitted (the genome's default indices are used then).",
          type: "Array[File]",
          category: "ref_optional"
      }
      diluent_germline_vcfs: {
          help: "Optional germline VCF files from diluent samples to pad and exclude from analysis",
          type: "Array[File]",
          category: "input_optional"
      }
      mrd_analysis_params: {
          help: "MRD analysis params. Required: signature_filter_query, read_filter_query. Optional: mrd_detection_fpr, lod_fpr, lod_recall, thresh_noise_lq_reads, thresh_multi_read_pvalue, multi_read_skip_min_vaf, multi_read_skip_min_supported_fraction.",
          type: "MrdAnalysisParams",
          category: "input_required"
      }
      snv_database: {
          help: "(Optional) Somatic mutation database to use for generating control signatures. Defaults to the somatic mutation database of reference_genome when n_synthetic_signatures > 0.",
          type: "File",
          category: "ref_optional"
      }
      n_synthetic_signatures: {
          help: "Number of synthetic signatures to generate from the somatic mutation database. Set to 0 to disable generation of control signatures from the database.",
          type: "Int",
          category: "input_optional"
      }
      override_memory_gb_ExtractCoverageOverVcfFiles: {
        help: "Override memory in GB for the ExtractCoverageOverVcfFiles task, default: 8 (GiB). If an out of memory error occurs in the ExtractCoverageOverVcfFiles task, try increasing this value, e.g. double it.",
        type: "Int",
        category: "input_optional"
      }
      override_memory_gb_FeatureMapIntersect: {
        type: "Int",
        help: "Override memory in GB for the FeatureMapIntersectXXXX tasks, default: 4 (GiB). If an out of memory error occurs in the these tasks, try increasing this value, e.g. double it.",
        category: "input_optional"
      }
      override_memory_gb_MrdDataAnalysis: {
        help: "Override memory in GB for the MrdDataAnalysis (report generation) task. Default: 16 (GiB), or 32 (GiB) if the intersected parquet files total over 30 MB. On out of memory errors, increase this value, e.g. double it.",
        type: "Int",
        category: "input_optional"
      }
      create_md5_checksum_outputs: {
           help: "Create md5 checksum for requested output files",
           type: "Boolean",
           category: "input_optional"
      }
      monitoring_script_input: {
          help: "Monitoring script override for AWS HealthOmics workflow templates multi-region support",
          type: "File",
          category: "input_optional"
      }
      reference_genome: {
          help: "Genome type selector, determines the reference genome and the genome-dependent region filters and somatic mutation database. Supported values: hg38, hg38_nist_v3_with_decoy.",
          type: "String",
          category: "input_optional"
      }
      references: {
          help: "(Optional) Reference files: fasta, fai and dict. Defaults to the reference of reference_genome.",
          type: "References",
          category: "ref_optional"
      }
      features_dataframe: {
          help: "Parquet file of the FeatureMap dataframe after intersection with the matched and control signatures",
          type: "File",
          category: "output"
      }
      signatures_dataframe: {
          help: "Parquet file of the matched and control signatures dataframe",
          type: "File",
          category: "output"
      }
      mrd_analysis_notebook: {
          help: "Jupyter notebook of the MRD analysis",
          type: "File",
          category: "output"
      }
      report_html: {
          help: "HTML report of the MRD analysis",
          type: "File",
          category: "output"
      }
      mrd_qc_html: {
          help: "QC HTML report of the MRD analysis",
          type: "File",
          category: "output"
      }
      detection_result_json: {
          help: "JSON file with MRD detection results",
          type: "File",
          category: "output"
      }
      ctdna_vaf_h5: {
          help: "HDF5 file of the ctDNA VAF and other results of the MRD analysis",
          type: "File",
          category: "output"
      }
      intersected_featuremaps_parquet: {
          help: "Parquet file of the intersected FeatureMap",
          type: "Array[File]",
          category: "output"
      }
      intersected_featuremaps: {
          help: "VCF file of the intersected FeatureMap",
          type: "Array[File]",
          category: "output"
      }
      intersected_featuremaps_indices: {
          help: "Respective indices",
          type: "Array[File]",
          category: "output"
      }
      control_signatures_vcf: {
          help: "VCF file of the filtered control signatures",
          type: "Array[File]",
          category: "output"
      }
      matched_signature_vcf: {
          help: "VCF file of the filtered matched signature",
          type: "File",
          category: "output"
      }
      db_signatures_vcf: {
          help: "VCF file of the filtered db control signatures",
          type: "Array[File]",
          category: "output"
      }
      coverage_bed: {
        help: "Coverage bed file",
        type: "File",
        category: "output"
      }
      coverage_bed_index: {
        help: "Respective index",
        type: "File",
        category: "output"
      }
      filter_funnel_json: {
        help: "JSON file with step-by-step filter funnel counts for the matched signature",
        type: "File",
        category: "output"
      }
      md5_checksums_json: {
        help: "json file that will contain md5 checksums for requested output files",
        type: "File",
        category: "output"
    }
  }

  Int preemptibles = select_first([preemptible_tries, 1])

  call Globals.Globals as Globals
  GlobalVariables global = Globals.global_dockers

  call GenomeResourcesLib.GenomeResourcesWorkflow as GenomeResources

  References references_ = select_first([references, object {
    ref_fasta: GenomeResources.resources[reference_genome].ref_fasta,
    ref_fasta_index: GenomeResources.resources[reference_genome].ref_fasta_index,
    ref_dict: GenomeResources.resources[reference_genome].ref_dict
  }])

  # Region filters default to the resources of reference_genome. Declaring the inputs without a WDL
  # default keeps an explicitly passed [] meaningful ("do not filter"), which some tests rely on.
  Array[File] include_regions_ = select_first([include_regions, [GenomeResources.resources[reference_genome].mrd_include_regions]])
  Array[File] exclude_regions_bed_ = select_first([exclude_regions_bed, [GenomeResources.resources[reference_genome].mrd_blacklist]])
  Array[File] exclude_regions_vcf_ = select_first([exclude_regions_vcf, [
    GenomeResources.resources[reference_genome].mrd_exclude_gnomad_snps,
    GenomeResources.resources[reference_genome].mrd_exclude_dbsnp_snps,
    GenomeResources.resources[reference_genome].mrd_pon
  ]])
  # The default indices belong to the default VCFs: once exclude_regions_vcf is given (even as []),
  # only the indices passed alongside it are used.
  Array[File] exclude_regions_vcf_indices_ = if defined(exclude_regions_vcf) then select_first([exclude_regions_vcf_indices, []]) else [
    GenomeResources.resources[reference_genome].mrd_exclude_gnomad_snps_index,
    GenomeResources.resources[reference_genome].mrd_exclude_dbsnp_snps_index,
    GenomeResources.resources[reference_genome].mrd_pon_index
  ]

  Boolean defined_external_matched_signature = defined(external_matched_signature)
  Boolean defined_external_control_signatures = defined(external_control_signatures)
  # The somatic database is only read when synthetic control signatures are requested, so it is
  # resolved from reference_genome only in that case.
  Boolean defined_somatic_snv_database = select_first([n_synthetic_signatures, 0]) > 0
  if (defined_somatic_snv_database) {
    File snv_database_ = select_first([snv_database, GenomeResources.resources[reference_genome].mrd_snv_database])
  }
  Boolean defined_diluent_germline_vcfs = defined(diluent_germline_vcfs)
  Boolean has_exclude_regions_vcf = length(exclude_regions_vcf_) > 0
  File monitoring_script = select_first([monitoring_script_input, global.monitoring_script])

  # Part 1 - Filter signatures
  # Process diluent germline VCFs if provided
  if (defined_diluent_germline_vcfs) {
    Array[File] diluent_vcfs = select_first([diluent_germline_vcfs])
    scatter (vcf_path in diluent_vcfs) {
      call UGMrdTasks.PadVcf as PadDiluentVcf {
        input:
          input_vcf = vcf_path,
          ref_fai = references_.ref_fasta_index,
          pad_size = 2,
          docker = global.ugbio_core_docker,
          preemptible_tries = preemptibles,
          monitoring_script = monitoring_script
      }
    }
  }

  if (defined_external_matched_signature) {
    Array[Array[File]] matched_exclude_regions_array = select_all([exclude_regions_bed_, PadDiluentVcf.padded_bed])
    Array[File] matched_exclude_regions = flatten(matched_exclude_regions_array)
    call UGGeneralTasks.FilterVcfWithBcftools as FilterMatched {
      input:
        input_vcf = select_first([external_matched_signature]),
        docker = global.bcftools_docker,
        bcftools_extra_args = bcftools_extra_args,
        exclude_regions = matched_exclude_regions,
        include_regions = include_regions_,
        preemptible_tries = preemptibles,
        monitoring_script = monitoring_script, #!FileCoercion
    }
    if (has_exclude_regions_vcf) {
      call UGMrdTasks.FilterSignatureOnExactAltAllele as FilterMatchedOnExactAltAllele {
        input:
          signature_vcf = FilterMatched.output_vcf,
          signature_vcf_index = FilterMatched.output_vcf_index,
          exclude_vcfs = exclude_regions_vcf_,
          exclude_vcf_indices = exclude_regions_vcf_indices_,
          docker = global.bcftools_docker,
          preemptible_tries = preemptibles,
          monitoring_script = monitoring_script,
      }
    }
    File matched_filtered_vcf_file = select_first([FilterMatchedOnExactAltAllele.output_vcf, FilterMatched.output_vcf])
    File matched_filtered_vcf_index_file = select_first([FilterMatchedOnExactAltAllele.output_vcf_index, FilterMatched.output_vcf_index])
  }

  # for the external and db controls, exclude the regions from the matched signatures
  Array[Array[File]] control_exclude_regions_array = select_all([exclude_regions_bed_, select_all([external_matched_signature]), PadDiluentVcf.padded_bed])
  Array[File] control_exclude_regions = flatten(control_exclude_regions_array)
  if (defined_external_control_signatures) {
    Array[File] external_control_signatures_array = select_first([external_control_signatures,])
    scatter (i in range(length(external_control_signatures_array))) {
      call UGGeneralTasks.FilterVcfWithBcftools as FilterControlSignatures {
        input:
          input_vcf = external_control_signatures_array[i],
          docker = global.bcftools_docker,
          bcftools_extra_args = bcftools_extra_args,
          exclude_regions = control_exclude_regions,
          include_regions = include_regions_,
          preemptible_tries = preemptibles,
          monitoring_script = monitoring_script, #!FileCoercion
      }
      if (has_exclude_regions_vcf) {
        call UGMrdTasks.FilterSignatureOnExactAltAllele as FilterControlOnExactAltAllele {
          input:
            signature_vcf = FilterControlSignatures.output_vcf,
            signature_vcf_index = FilterControlSignatures.output_vcf_index,
            exclude_vcfs = exclude_regions_vcf_,
            exclude_vcf_indices = exclude_regions_vcf_indices_,
            docker = global.bcftools_docker,
            preemptible_tries = preemptibles,
            monitoring_script = monitoring_script,
        }
      }
      File control_filtered_vcf = select_first([FilterControlOnExactAltAllele.output_vcf, FilterControlSignatures.output_vcf])
      File control_filtered_vcf_index = select_first([FilterControlOnExactAltAllele.output_vcf_index, FilterControlSignatures.output_vcf_index])
    }
  }

  if (defined_somatic_snv_database) {
    call UGGeneralTasks.FilterVcfWithBcftools as FilterDb {
      input:
        input_vcf = select_first([snv_database_]),
        docker = global.bcftools_docker,
        exclude_regions = control_exclude_regions,
        include_regions = include_regions_,
        preemptible_tries = preemptibles,
        monitoring_script = monitoring_script, #!FileCoercion
    }

    # Filter DB on exact alt allele before generating synthetic signatures (consistent with matched/control treatment)
    if (has_exclude_regions_vcf) {
      call UGMrdTasks.FilterSignatureOnExactAltAllele as FilterDbOnExactAltAllele {
        input:
          signature_vcf = FilterDb.output_vcf,
          signature_vcf_index = FilterDb.output_vcf_index,
          exclude_vcfs = exclude_regions_vcf_,
          exclude_vcf_indices = exclude_regions_vcf_indices_,
          docker = global.bcftools_docker,
          preemptible_tries = preemptibles,
          monitoring_script = monitoring_script,
      }
    }
    File db_filtered_vcf = select_first([FilterDbOnExactAltAllele.output_vcf, FilterDb.output_vcf])

    # use the matched signature as the reference for the db signatures, unless it is not given, then use the first control signature
    File filtered_signature_file = if defined(matched_filtered_vcf_file)
                                   then select_first([matched_filtered_vcf_file])
                                   else select_first([control_filtered_vcf])[0]
    call UGMrdTasks.GenerateControlSignaturesFromDatabase as GenerateControlSignaturesFromDatabase {
      input:
        signature_file = filtered_signature_file,
        snv_database = db_filtered_vcf,
        n_synthetic_signatures = select_first([n_synthetic_signatures]),
        ref_fasta = references_.ref_fasta,
        ref_fasta_index = references_.ref_fasta_index,
        ref_dict = references_.ref_dict,
        docker = global.ugbio_mrd_docker,
        disk_size = 2 * (size(snv_database_, "GB") + size(db_filtered_vcf, "GB")) + 10,
        memory_gb = 8,
        cpus = 2,
        monitoring_script = monitoring_script #!FileCoercion
    }
  }

  Array[File]? filtered_external_control_signatures = control_filtered_vcf
  Array[File]? filtered_db_control_signatures = GenerateControlSignaturesFromDatabase.db_signatures

  # Part 2 - Collect coverage over signatures
  Array[File] all_vcf_files = flatten([select_all([matched_filtered_vcf_file]), select_first([filtered_external_control_signatures, []]), select_first([filtered_db_control_signatures, []])])
  Int memory_extract_coverage = select_first([override_memory_gb_ExtractCoverageOverVcfFiles, 8])

  call UGMrdTasks.MergeVcfsIntoBed as MergeVcfsIntoBed {
    input:
      vcf_files = all_vcf_files,
      docker = global.ugbio_core_docker,
      disk_size = ceil(size(all_vcf_files, "GB") * 2 + 20),
      memory_gb = memory_extract_coverage,
      cpus = 2,
      preemptibles = preemptibles,
      monitoring_script = monitoring_script #!FileCoercion
  }

  call UGGeneralTasks.ExtractCoverageOverCramByLoci as ExtractCoverageOverVcfFiles{
    input:
      merged_loci_bed = MergeVcfsIntoBed.merged_loci_bed,
      input_cram_bam = cfdna_cram_bam,
      input_cram_bam_index = cfdna_cram_bam_index,
      base_file_name = base_file_name,
      mapping_quality_threshold = 0,
      references = references_,
      docker = global.mosdepth_docker,
      memory_gb = memory_extract_coverage,
      cpus = 2,
      preemptibles = preemptibles,
      monitoring_script = monitoring_script  #!FileCoercion
  }

  # Part 3 - Intersect FeatureMap with signatures (one small task per signature: 2 CPU, 4 GiB)
  Float featuremap_size = size(cfdna_featuremap, "GB")
  Array[File] control_sigs = select_first([filtered_external_control_signatures, []])
  Array[File] control_idxs = select_first([control_filtered_vcf_index, []])
  Array[File] db_sigs = select_first([filtered_db_control_signatures, []])
  Array[File] db_idxs = select_first([GenerateControlSignaturesFromDatabase.db_signatures_indices, []])
  Array[Int] control_indices = range(length(control_sigs))
  Array[Int] db_indices = range(length(db_sigs))
  Int memory_gb_featuremap_intersect = select_first([override_memory_gb_FeatureMapIntersect, 4])

  if (defined_external_matched_signature) {
    call UGMrdTasks.FeatureMapIntersectWithSignatures as FeatureMapIntersectMatched {
      input:
        featuremap = cfdna_featuremap,
        featuremap_index = cfdna_featuremap_index,
        signature = select_first([matched_filtered_vcf_file]),
        signature_index = select_first([matched_filtered_vcf_index_file]),
        signature_type = "matched",
        docker = global.ugbio_featuremap_docker,
        disk_size = 2 * featuremap_size + size(select_first([matched_filtered_vcf_file]), "GB") + 10,
        memory_gb = memory_gb_featuremap_intersect,
        cpus = 2,
        monitoring_script = monitoring_script  #!FileCoercion
    }
  }
  scatter (i in control_indices) {
    call UGMrdTasks.FeatureMapIntersectWithSignatures as FeatureMapIntersectControl {
      input:
        featuremap = cfdna_featuremap,
        featuremap_index = cfdna_featuremap_index,
        signature = control_sigs[i],
        signature_index = control_idxs[i],
        signature_type = "control",
        docker = global.ugbio_featuremap_docker,
        disk_size = 2 * featuremap_size + size(control_sigs[i], "GB") + 10,
        memory_gb = memory_gb_featuremap_intersect,
        cpus = 2,
        monitoring_script = monitoring_script  #!FileCoercion
    }
  }
  scatter (i in db_indices) {
    call UGMrdTasks.FeatureMapIntersectWithSignatures as FeatureMapIntersectDb {
      input:
        featuremap = cfdna_featuremap,
        featuremap_index = cfdna_featuremap_index,
        signature = db_sigs[i],
        signature_index = db_idxs[i],
        signature_type = "db_control",
        docker = global.ugbio_featuremap_docker,
        disk_size = 2 * featuremap_size + size(db_sigs[i], "GB") + 10,
        memory_gb = memory_gb_featuremap_intersect,
        cpus = 2,
        monitoring_script = monitoring_script  #!FileCoercion
    }
  }

  Array[File] intersected_featuremaps_parquet_all = flatten([select_all([FeatureMapIntersectMatched.intersected_featuremap_parquet]), FeatureMapIntersectControl.intersected_featuremap_parquet, FeatureMapIntersectDb.intersected_featuremap_parquet])
  # Report-generation memory grows with the number of supporting reads: tasks with < 30 MB of intersected parquet peaked at 7 GiB,
  # while a ~1M-read sample (53 MB) needed ~15 GiB.
  Float intersected_parquet_size_mb = size(intersected_featuremaps_parquet_all, "MB")
  Int memory_mrd_report = select_first([override_memory_gb_MrdDataAnalysis, if intersected_parquet_size_mb > 30 then 32 else 16])
  Array[File] intersected_featuremaps_all = flatten([select_all([FeatureMapIntersectMatched.intersected_featuremap]), FeatureMapIntersectControl.intersected_featuremap, FeatureMapIntersectDb.intersected_featuremap])
  Array[File] intersected_featuremaps_indices_all = flatten([select_all([FeatureMapIntersectMatched.intersected_featuremap_index]), FeatureMapIntersectControl.intersected_featuremap_index, FeatureMapIntersectDb.intersected_featuremap_index])

  # Part 3b - Collect filter funnel for matched signatures
  if (defined_external_matched_signature) {
    Array[File] matched_filter_funnels = select_all([FilterMatched.filter_funnel_json])
    Array[File] matched_intersection_funnels = select_all([FeatureMapIntersectMatched.intersection_funnel_json])

    call UGMrdTasks.CollectFilterFunnel as CollectFilterFunnel {
      input:
        filter_funnel_jsons = matched_filter_funnels,
        exact_alt_funnel_jsons = [FilterMatchedOnExactAltAllele.exact_alt_funnel_json],
        intersection_funnel_jsons = matched_intersection_funnels,
        bcftools_extra_args = bcftools_extra_args,
        include_region_names = include_regions_,
        exclude_region_names = matched_exclude_regions,
        exact_alt_region_names = exclude_regions_vcf_,
        docker = global.ugbio_mrd_docker,
    }
  }

  # Part 4 - Integrate all the processed data in the MRD data analysis
  call UGMrdTasks.MrdDataAnalysis as MrdDataAnalysis{
    input:
      intersected_featuremaps_parquet = intersected_featuremaps_parquet_all,
      matched_signature_vcf = matched_filtered_vcf_file,
      control_signatures_vcf = filtered_external_control_signatures,
      db_signatures_vcf = filtered_db_control_signatures,
      coverage_bed = ExtractCoverageOverVcfFiles.coverage_bed,
      mrd_analysis_params = mrd_analysis_params,
      basename = base_file_name,
      featuremap_df_file = featuremap_df_file,
      srsnv_metadata_json = srsnv_metadata_json,
      filter_funnel_json = CollectFilterFunnel.collected_funnel_json,  # optional — only defined when matched signatures exist
      docker = global.ugbio_mrd_docker,
      disk_size = 3 * featuremap_size + 30,
      memory_gb = memory_mrd_report,
      cpus = 4,
      monitoring_script = monitoring_script  #!FileCoercion
  }

    File features_dataframe_ = MrdDataAnalysis.features
    File signatures_dataframe_ = MrdDataAnalysis.signatures
    File report_html_ = MrdDataAnalysis.mrd_analysis_html
    File mrd_qc_html_ = MrdDataAnalysis.mrd_qc_html
    File detection_result_json_ = MrdDataAnalysis.detection_result_json
    File ctdna_vaf_h5_ = MrdDataAnalysis.ctdna_vaf_h5
    # Optional: only produced when a matched signature is present.
    File? filter_funnel_json_ = MrdDataAnalysis.output_filter_funnel_json

    if (create_md5_checksum_outputs) {

        Array[File] output_files = select_all(flatten([
                                                      select_first([[features_dataframe_], []]),
                                                      select_first([[signatures_dataframe_], []]),
                                                      select_first([[report_html_], []]),
                                                      select_first([[mrd_qc_html_], []]),
                                                      select_first([[detection_result_json_], []]),
                                                      select_first([[ctdna_vaf_h5_], []]),
                                                      select_first([[filter_funnel_json_], []]),
                                                      ]))

        scatter (file in output_files) {
            call UGGeneralTasks.ComputeMd5 as compute_md5 {
                input:
                    input_file = file,
                    docker = global.ubuntu_docker,
            }
        }

        call UGGeneralTasks.MergeMd5sToJson {
            input:
                md5_files = compute_md5.checksum,
                docker = global.ugbio_core_docker
        }
    }
  output {
    # MRD analysis results
    File features_dataframe = features_dataframe_
    File signatures_dataframe = signatures_dataframe_
    File report_html = report_html_
    File mrd_qc_html = mrd_qc_html_
    File detection_result_json = detection_result_json_
    File ctdna_vaf_h5 = ctdna_vaf_h5_
    File? filter_funnel_json = filter_funnel_json_
    # Intersected featuremaps
    Array[File] intersected_featuremaps_parquet = intersected_featuremaps_parquet_all
    Array[File] intersected_featuremaps = intersected_featuremaps_all
    Array[File] intersected_featuremaps_indices = intersected_featuremaps_indices_all
    # filtered signatures
    Array[File]? control_signatures_vcf = filtered_external_control_signatures
    File? matched_signature_vcf = matched_filtered_vcf_file
    Array[File]? db_signatures_vcf = filtered_db_control_signatures
    # Coverage stats
    File coverage_bed = ExtractCoverageOverVcfFiles.coverage_bed
    File coverage_bed_index = ExtractCoverageOverVcfFiles.coverage_bed_index

    File? md5_checksums_json = MergeMd5sToJson.md5_json
  }
}
