version 1.0
# LICENSE
#   Copyright 2025 Ultima Genomics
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
# Runs the Copy Number Variation calling pipeline for Ultima Genomics data, cohort-free. Includes the following main steps:
# 1. 100 bp read depth of the sample (all reads and MAPQ >= 20).
# 2. Depth CNV calling: GC correction on the sample, sex chromosome copy numbers from chrX / chrY depth,
#    change-point segmentation, one call per event.
# 3. Split-read and discordant-pair candidates for short events (pairs: paired-end only), split-read / discordant-pair
#    evidence and breakpoint refinement.
# 4. ML filtering, merging of overlapping PASS calls of the same type and, if given, combination with SV calls.


# CHANGELOG in reverse chronological order
# 1.38.0: cohort-free depth CNV caller replaces cn.mops, CNVpytor and jalign as the default: no cohort, bedGraph or
#        ploidy file needed; new filtering model; CNVpytor and jalign outputs removed (cn.mops outputs only with run_cnmops).
#        The depth caller infers the sex chromosomes from depth, or takes the optional sex_karyotype.
#        Discordant-pair CNV candidates (PairCnvCandidates) when is_paired_end is true.
#        Optional cn.mops (run_cnmops): its calls not called by the depth caller are added as candidates; cn.mops needs
#        ploidy_file, and cohort_reads_count_matrix_override overrides the genome's cohort (now optional inputs, used
#        only with run_cnmops). Its coverage bedGraph is computed from the CRAM (mosdepth, MAPQ >= 1): the bed_graph
#        input was removed.
#        RefineCNVBreakpoints refines the breakpoints with split-read junctions and discordant pairs (no jalign).
#        CollapseCallset merges overlapping PASS calls of the same type and drops non-PASS calls inside a PASS call.
# 1.37.0 Added hg38_no_alt to the supported reference_genome values
# 1.35.0 UG-CNV-LCR is no longer used
#        The intervals and the chromosome list are taken from the cohort reads count matrix, ref_seq_names was removed
#        The reference is selected with reference_genome (hg38, b37, hg38_nist_v3_with_decoy) instead of a References object
#        The cohort reads count matrix comes from the genome resources and can be overridden with cohort_reads_count_matrix_override
#        The sex chromosome names are derived from reference_genome so the ploidy file takes effect on b37
# 1.26.0 - Updated annotations and filtering model, quality significantly improved
# 1.24.0 - Removed filtering on UG-CNV-LCR, updated filtering model

import "tasks/globals.wdl" as Globals
import "tasks/general_tasks.wdl" as UGGeneralTasks
import "tasks/cnv_calling_tasks.wdl" as CnvTasks
import "tasks/single_sample_vc_tasks.wdl" as Filtering
import "tasks/genome_resources.wdl" as GenomeResourcesLib
import "single_sample_cnmops_CNV_calling.wdl" as SingleSampleCnmopsCNVCalling

workflow GermlineCNVPipeline {

    input {
        String pipeline_version = "1.38.0" # !UnusedDeclaration

        String base_file_name
        File input_bam_file
        File input_bam_file_index
        String reference_genome = "hg38"

        Boolean skip_filtering
        File? filtering_model
        Int? filtering_model_decision_threshold
        String? sex_karyotype
        File? depth_annotation_override
        Array[String]? depth_calling_regions
        String? chrX_name_override
        String? chrY_name_override

        Int cushion_size

        # breakpoint read evidence params
        Int? min_pair_span
        Boolean is_paired_end = false

        # optional cn.mops (cohort caller): finds losses in low-mappability / segdup sequence
        Boolean run_cnmops = false
        File? ploidy_file
        File? cohort_reads_count_matrix_override
        Int? cnmops_mapq_override
        Int? cnmops_window_length_override
        Int? cnmops_parallel_override
        Int? cnmops_min_width_value_override
        Int? cnmops_min_cnv_length_override
        Boolean? enable_mod_cnv

        File? sv_calls_vcf
        File? sv_calls_vcf_index
        Int min_sv_length_to_integrate = 500

        Boolean? skip_figure_generation
        Boolean? no_address_override
        Int? preemptible_tries_override
        String? cloud_provider_override
        File? monitoring_script_input
        Boolean create_md5_checksum_outputs = false

        # winval validations
        #@wv reference_genome in {"hg38", "b37", "hg38_nist_v3_with_decoy", "hg38_no_alt"}
        #@wv not(" " in base_file_name or "#" in base_file_name or ',' in base_file_name)
        #@wv prefix(input_bam_file_index) == input_bam_file
        #@wv suffix(input_bam_file) in {".bam", ".cram"}
        #@wv suffix(input_bam_file_index) in {".bai", ".crai"}
        #@wv defined(filtering_model) -> suffix(filtering_model) == '.pkl'
        #@wv defined(sv_calls_vcf) -> defined(sv_calls_vcf_index)
        #@wv defined(depth_calling_regions) -> not(defined(depth_annotation_override))
        #@wv defined(sex_karyotype) -> sex_karyotype in {"XX", "XY", "XXY", "XYY", "X0", "XXX", "XXXY"}
        #@wv run_cnmops -> defined(ploidy_file)
    }

    meta {
        description: "Runs single sample germline CNV calling without a cohort: <br>1. 100 bp read depth (all reads and MAPQ>=20)<br>2. depth CNV calling: GC correction on the sample, sex chromosome copy numbers from depth, change-point segmentation and one call per event<br>3. split-read and discordant-pair candidates for short events (pairs: paired-end only), split-read and discordant-pair evidence and breakpoint refinement<br>4. Optional (run_cnmops): cn.mops calls with the genome's cohort, added as candidates<br>5. Applies ML model to estimate quality of the CNV, and merges overlapping PASS calls of the same type<br>6. If given - combines the CNV calls with SV calls"
        author: "Ultima Genomics"
        WDL_AID: {
            exclude: [
                "cloud_provider_override",
                "pipeline_version",
                "monitoring_script_input",
                "no_address_override",
                "preemptible_tries_override",
                "Glob.glob",
                "MergeMd5sToJson.output_json",
                'FilterVCF.ref_fasta',
                'FilterVCF.ref_fasta_idx',
                'FilterVCF.blacklist_file',
                'FilterVCF.custom_annotations',
                'FilterVCF.disk_size',
                "SingleSampleReadsCount.monitoring_script_input",
                "SingleSampleReadsCount.Globals.glob",
                'CnmopsCNVCalling.ProcessCnmopsCnvs.intersection_cutoff',
                'CnmopsCNVCalling.ProcessCnmopsCnvs.cnv_lcr_file'
        ]}
    }
    parameter_meta {
        base_file_name: {
            help: "Sample name",
            type: "String",
            category: "input_required"
        }
        input_bam_file:{
            help: "Input sample BAM/CRAM file",
            type: "File",
            category: "input_required"
        }
        input_bam_file_index: {
            help:"Input sample BAI/CRAI index file",
            type: "File",
            category: "input_required"
        }
        reference_genome: {
            help: "Genome selector. Supported values are hg38, b37, hg38_nist_v3_with_decoy and hg38_no_alt. ",
            type: "String",
            category: "ref_required"
        }
        filtering_model: {
            help: "CNV filtering model, default in template, calls are not filtered if not provided",
            type: "File",
            category: "input_optional"
        }
        filtering_model_decision_threshold: {
            help: "Decision threshold for the filtering model, default is set in template. Lower- less stringent, Higher- more stringent",
            type: "Int",
            category: "param_optional"
        }
        skip_filtering: {
            help: "Whether to skip CNV filtering step, default is False",
            type: "Boolean",
            category: "param_required"
        }
        sex_karyotype: {
            help: "Sex karyotype (XX, XY, XXY, XYY, X0, XXX, XXXY): one X makes chrX haploid, a Y makes chrY haploid, no Y leaves chrY not called. Default: inferred from depth; if ambiguous, chrX and chrY are not called",
            type: "String",
            category: "param_optional"
        }
        depth_annotation_override: {
            help: "Prebuilt reference annotation for the depth CNV caller (parquet from build_depth_annotation: GC, N, low-mappability and segdup fraction per 100 bp). Default: built in the run from the reference and the GIAB stratification BEDs",
            type: "File",
            category: "input_optional"
        }
        depth_calling_regions: {
            help: "Call CNVs only in these regions, e.g. [\"chr1:1-12950000\"] (1-based, inclusive) or [\"chr9\"], for an input that covers only part of the genome. By default the whole genome (autosomes, chrX and chrY) is called",
            type: "Array[String]",
            category: "param_advanced"
        }
        chrX_name_override: {
            help: "Name of the X chromosome. By default derived from reference_genome ('X' for b37, 'chrX' otherwise)",
            type: "String",
            category: "param_advanced"
        }
        chrY_name_override: {
            help: "Name of the Y chromosome. By default derived from reference_genome ('Y' for b37, 'chrY' otherwise)",
            type: "String",
            category: "param_advanced"
        }
        cushion_size: {
            help: "Cushion size around CNV breakpoints for split-read and discordant-pair analysis",
            type: "Int",
            category: "param_required"
        }
        min_pair_span: {
            help: "Minimum span (template length) of a discordant read pair for it to count as duplication or deletion evidence. Defaults to 800 in the tool",
            type: "Int",
            category: "param_optional"
        }
        is_paired_end: {
            help: "Input reads are paired-end; adds discordant-pair CNV candidates (PairCnvCandidates)",
            type: "Boolean",
            category: "param_optional"
        }
        run_cnmops: {
            help: "Also run cn.mops with the genome's cohort and add its calls as candidates, default false",
            type: "Boolean",
            category: "param_optional"
        }
        ploidy_file: {
            help: "cn.mops ploidy file of the cohort plus this sample (plus_male / plus_female), required with run_cnmops",
            type: "File",
            category: "input_optional"
        }
        cohort_reads_count_matrix_override: {
            help: "cn.mops cohort reads count matrix (rds) instead of the genome's cnv_normalization_cohort, e.g. an updated cohort",
            type: "File",
            category: "input_optional"
        }
        cnmops_mapq_override: {
            help : "Minimum mapping quality of the reads in the cn.mops coverage bedGraph, default value is 1",
            type: "Int",
            category: "param_advanced"
        }
        cnmops_window_length_override: {
            help: "Window length on which the read counts will be aggregated, default value is 1000",
            type: "Int",
            category: "param_advanced"
        }
        cnmops_parallel_override: {
            help: "Number of cpus for cn.mops run. Default value is 4",
            type: "Int",
            category: "param_advanced"
        }
        cnmops_min_width_value_override: {
            help: "Minimum of consecutive windows with a significant signal to consider for CNV reporting. Default is: 2",
            type: "Int",
            category: "param_advanced"
        }
        cnmops_min_cnv_length_override: {
            help: "Minimum length for reporting CNV. Default is: 0",
            type: "Int",
            category: "param_advanced"
        }
        enable_mod_cnv:
        {
            help: "With run_cnmops: also call moderate CNVs in cn.mops (fold change ~0.7 tagged as CN1.5, ~1.5 as CN2.5). Default is: true",
            type: "Boolean",
            category: "param_advanced"
        }
        sv_calls_vcf: {
            help: "SV calls in VCF format (MANTA-like, single record per SV call) to be used for annotation of combined CNV calls, default is empty and annotation is not performed.<br> The input tested is the output of structrual_variant_pipeline.wdl",
            type: "File",
            category: "input_optional"
        }
        sv_calls_vcf_index: {
            help: "Index file for the SV calls VCF",
            type: "File",
            category: "input_optional"
        }
        min_sv_length_to_integrate: {
            help: "Minimum length (bp) of the SV DEL / DUP calls merged with the CNV calls when sv_calls_vcf is given; shorter SV calls are kept unmerged. Default is 500, the minimum CNV call length",
            type: "Int",
            category: "param_optional"
        }
        skip_figure_generation: {
            help: "Skip CNV calls figure generation. Default is: False",
            type: "Boolean",
            category: "param_optional"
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
        cnmops_cnv_calls_bed: {
            help: "CNMOPS CNV calls in bed format (only with run_cnmops)",
            type: "File",
            category: "output"
        }
        cnmops_cnv_calls_vcf: {
            help: "CNMOPS CNV calls in VCF format (only with run_cnmops)",
            type: "File",
            category: "output"
        }
        cnmops_cnv_calls_vcf_index: {
            help: "Index file for the CNMOPS CNV calls VCF (only with run_cnmops)",
            type: "File",
            category: "output"
        }
        depth_cnv_calls_vcf: {
            help: "Depth CNV calls before split-read candidates, evidence and filtering, in VCF format",
            type: "File",
            category: "output"
        }
        depth_cnv_calls_vcf_index: {
            help: "Index file for the depth CNV calls VCF",
            type: "File",
            category: "output"
        }
        combined_cnv_calls_bed: {
            help: "Final CNV calls in bed format",
            type: "File",
            category: "output"
        }
        combined_cnv_calls_bed_vcf: {
            help: "Final CNV calls in vcf format",
            type: "File",
            category: "output"
        }
        combined_cnv_calls_bed_vcf_index: {
            help: "Index of the final CNV calls in vcf format",
            type: "File",
            category: "output"
        }
        split_read_evidence: {
            help: "BAM file with split read and discordant pair evidence supporting the CNV calls",
            type: "File",
            category: "output"
        }
        split_read_evidence_index: {
            help: "Index file for the BAM with split read evidence supporting the CNV calls",
            type: "File",
            category: "output"
        }
        depth_coverage: {
            help: "100 bp read depth of the sample (mosdepth regions, all reads)",
            type: "File",
            category: "output"
        }
        combined_coverage_plot: {
            help: "CNV coverage plot in JPEG format (only generated if skip_figure_generation is false and sv_calls_vcf is not given)",
            type: "File",
            category: "output"
        }
        combined_dup_del_plot: {
            help: "Duplication and deletion calls plot in JPEG format (only generated if skip_figure_generation is false and sv_calls_vcf is not given)",
            type: "File",
            category: "output"
        }
        combined_copy_number_plot: {
            help: "Copy number calls plot in JPEG format (only generated if skip_figure_generation is false and sv_calls_vcf is not given)",
            type: "File",
            category: "output"
        }
        md5_checksums_json: {
            help: "json file that will contain md5 checksums for requested output files",
            type: "File",
            category: "output"
        }
    }

    Int preemptible_tries = select_first([preemptible_tries_override, 1])
    Boolean no_address = select_first([no_address_override, true ])
    Boolean skip_figure_generation_value = select_first([skip_figure_generation, false])
    Int cnmops_mapq = select_first([cnmops_mapq_override, 1])
    Int cnmops_window_length = select_first([cnmops_window_length_override, 1000])
    Int cnmops_parallel = select_first([cnmops_parallel_override, 4])
    Int cnmops_min_width_value = select_first([cnmops_min_width_value_override, 2])
    Int cnmops_min_cnv_length = select_first([cnmops_min_cnv_length_override, 0])
    Boolean cnmops_enable_mod_cnv = select_first([enable_mod_cnv, true])

    call Globals.Globals as Glob
    GlobalVariables global = Glob.global_dockers

    File monitoring_script = select_first([monitoring_script_input, global.monitoring_script]) #!FileCoercion
    String cloud_provider = select_first([cloud_provider_override, 'gcp'])

    # Get genome resources based on reference_genome
    call GenomeResourcesLib.GenomeResourcesWorkflow as GenomeResources

    # Construct References struct from genome resources for tasks that still need it
    References reference = object {
        ref_fasta: GenomeResources.resources[reference_genome].ref_fasta,
        ref_fasta_index: GenomeResources.resources[reference_genome].ref_fasta_index,
        ref_dict: GenomeResources.resources[reference_genome].ref_dict
    }

    # TODO(BIOIN-3021): move these into genome_resources once it supports String/Array[String]
    # values (today it only holds cloud-path File values, so the derivation stays inline here).
    String chrX_name = select_first([chrX_name_override, if reference_genome == "b37" then "X" else "chrX"])
    String chrY_name = select_first([chrY_name_override, if reference_genome == "b37" then "Y" else "chrY"])

    call UGGeneralTasks.ExtractSampleNameFlowOrder {
        input:
            input_bam = input_bam_file,
            monitoring_script = monitoring_script,
            preemptible_tries = preemptible_tries,
            docker = global.broad_gatk_docker,
            references = reference,
            no_address = no_address,
            cloud_provider_override = cloud_provider
    }

    # Per-100 bp reference annotation (GC, N, low-mappability, segmental duplications), built from this run's FASTA
    if (!defined(depth_annotation_override)) {
        call CnvTasks.ReferenceBinAnnotation {
            input:
                ref_fasta = reference.ref_fasta,
                ref_fasta_index = reference.ref_fasta_index,
                low_mappability_bed = select_first([GenomeResources.resources[reference_genome].giab_low_mappability_bed]),
                segmental_duplications_bed = select_first([GenomeResources.resources[reference_genome].giab_segmental_duplications_bed]),
                chrX_name = chrX_name,
                chrY_name = chrY_name,
                regions = depth_calling_regions,
                docker = global.ugbio_cnv_docker,
                monitoring_script = monitoring_script,
                no_address = no_address,
                preemptible_tries = preemptible_tries
        }
    }
    File depth_annotation = select_first([depth_annotation_override, ReferenceBinAnnotation.depth_annotation])

    # 100 bp depth (the depth caller's bins) of all reads and of reads with MAPQ >= 20
    scatter (mapq in [0, 20]) {
        call UGGeneralTasks.ExtractCoverageOverCramByLoci as DepthTrack {
            input:
                window_size = 100,
                input_cram_bam = input_bam_file,
                input_cram_bam_index = input_bam_file_index,
                base_file_name = base_file_name + ".q" + mapq,
                mapping_quality_threshold = mapq,
                references = reference,
                docker = global.mosdepth_docker,
                memory_gb = 8,
                cpus = 2,
                threads = 2,
                no_per_base = true,
                fast_mode = false,
                preemptibles = preemptible_tries,
                no_address = no_address,
                monitoring_script = monitoring_script
        }
    }
    File depth_all = DepthTrack.coverage_bed[0]
    File depth_all_index = DepthTrack.coverage_bed_index[0]
    File depth_uniq = DepthTrack.coverage_bed[1]
    File depth_uniq_index = DepthTrack.coverage_bed_index[1]

    call CnvTasks.CallDepthCnvs {
        input:
            depth_all = depth_all,
            depth_all_index = depth_all_index,
            depth_uniq = depth_uniq,
            depth_uniq_index = depth_uniq_index,
            depth_annotation = depth_annotation,
            sex_karyotype = sex_karyotype,
            par_regions = GenomeResources.resources[reference_genome].par_regions,
            ref_fasta_index = reference.ref_fasta_index,
            sample_name = ExtractSampleNameFlowOrder.sample_name,
            base_file_name = base_file_name,
            chrX_name = chrX_name,
            chrY_name = chrY_name,
            docker = global.ugbio_cnv_docker,
            monitoring_script = monitoring_script,
            no_address = no_address,
            preemptible_tries = preemptible_tries
    }

    call CnvTasks.SplitReadCnvCandidates {
        input:
            input_bam_file = input_bam_file,
            input_bam_file_index = input_bam_file_index,
            ref_fasta = reference.ref_fasta,
            ref_fasta_index = reference.ref_fasta_index,
            depth_vcf = CallDepthCnvs.output_vcf,
            depth_vcf_index = CallDepthCnvs.output_vcf_index,
            depth_all = depth_all,
            depth_all_index = depth_all_index,
            depth_uniq = depth_uniq,
            depth_uniq_index = depth_uniq_index,
            depth_annotation = depth_annotation,
            base_file_name = base_file_name,
            docker = global.ugbio_cnv_docker,
            monitoring_script = monitoring_script,
            no_address = no_address,
            preemptible_tries = preemptible_tries
    }

    if (is_paired_end) {
        call CnvTasks.PairCnvCandidates {
            input:
                input_bam_file = input_bam_file,
                input_bam_file_index = input_bam_file_index,
                ref_fasta = reference.ref_fasta,
                ref_fasta_index = reference.ref_fasta_index,
                input_vcf = SplitReadCnvCandidates.output_vcf,
                input_vcf_index = SplitReadCnvCandidates.output_vcf_index,
                depth_all = depth_all,
                depth_all_index = depth_all_index,
                depth_uniq = depth_uniq,
                depth_uniq_index = depth_uniq_index,
                depth_annotation = depth_annotation,
                base_file_name = base_file_name,
                docker = global.ugbio_cnv_docker,
                monitoring_script = monitoring_script,
                no_address = no_address,
                preemptible_tries = preemptible_tries
        }
    }

    if (run_cnmops) {
        # cn.mops coverage: per-base depth of the reads with MAPQ >= cnmops_mapq (mate overlaps counted once), without
        # the zero-depth intervals, as the coverage bedGraph of the sequencing data (the windowed output is not used)
        call UGGeneralTasks.ExtractCoverageOverCramByLoci as CnmopsCoverage {
            input:
                window_size = 100000,
                input_cram_bam = input_bam_file,
                input_cram_bam_index = input_bam_file_index,
                base_file_name = base_file_name + ".cnmops",
                mapping_quality_threshold = cnmops_mapq,
                references = reference,
                docker = global.mosdepth_docker,
                memory_gb = 8,
                cpus = 4,
                threads = 4,
                fast_mode = false,
                per_base_bedgraph = true,
                preemptibles = preemptible_tries,
                no_address = no_address,
                monitoring_script = monitoring_script
        }

        call SingleSampleCnmopsCNVCalling.SingleSampleCnmopsCNVCalling as CnmopsCNVCalling {
            input:
                base_file_name = base_file_name,
                bed_graph = [select_first([CnmopsCoverage.per_base_bedgraph_file])],
                cohort_reads_count_matrix_override = cohort_reads_count_matrix_override,
                sample_name = ExtractSampleNameFlowOrder.sample_name,
                reference_genome = reference_genome,
                mapq = cnmops_mapq,
                window_length = cnmops_window_length,
                parallel = cnmops_parallel,
                ploidy_file = select_first([ploidy_file]),
                chrX_name_override = chrX_name,
                chrY_name_override = chrY_name,
                min_width_value = cnmops_min_width_value,
                min_cnv_length = cnmops_min_cnv_length,
                enable_mod_cnv_override = cnmops_enable_mod_cnv,
                skip_figure_generation = skip_figure_generation_value,
                preemptible_tries_override = preemptible_tries,
                no_address_override = no_address,
                monitoring_script_input = monitoring_script
        }

        call CnvTasks.CnmopsCnvCandidates {
            input:
                input_vcf = select_first([PairCnvCandidates.output_vcf, SplitReadCnvCandidates.output_vcf]),
                input_vcf_index = select_first([PairCnvCandidates.output_vcf_index, SplitReadCnvCandidates.output_vcf_index]),
                cnmops_vcf = CnmopsCNVCalling.out_sample_cnvs_vcf,
                cnmops_vcf_index = CnmopsCNVCalling.out_sample_cnvs_vcf_index,
                depth_all = depth_all,
                depth_all_index = depth_all_index,
                depth_uniq = depth_uniq,
                depth_uniq_index = depth_uniq_index,
                depth_annotation = depth_annotation,
                base_file_name = base_file_name,
                docker = global.ugbio_cnv_docker,
                monitoring_script = monitoring_script,
                no_address = no_address,
                preemptible_tries = preemptible_tries
        }
    }

    call CnvTasks.AnnotateWithSplitReadsInfo {
        input:
            input_cnv_vcf = select_first([CnmopsCnvCandidates.output_vcf, PairCnvCandidates.output_vcf, SplitReadCnvCandidates.output_vcf]),
            base_file_name = base_file_name,
            input_cram_bam_file = input_bam_file,
            input_cram_bam_file_index = input_bam_file_index,
            reference_genome = reference.ref_fasta,
            reference_genome_index = reference.ref_fasta_index,
            cushion_size = cushion_size,
            min_pair_span = min_pair_span,
            docker = global.ugbio_cnv_docker,
            monitoring_script = monitoring_script,
            no_address = no_address,
            preemptible_tries = preemptible_tries
    }

    call CnvTasks.RefineCNVBreakpoints {
        input:
            input_vcf = AnnotateWithSplitReadsInfo.annotated_cnv_calls_vcf,
            input_vcf_index = AnnotateWithSplitReadsInfo.annotated_cnv_calls_vcf_index,
            input_bam_file = input_bam_file,
            input_bam_file_index = input_bam_file_index,
            ref_fasta = reference.ref_fasta,
            ref_fasta_index = reference.ref_fasta_index,
            base_file_name = base_file_name,
            docker = global.ugbio_cnv_docker,
            monitoring_script = monitoring_script,
            no_address = no_address,
            preemptible_tries = preemptible_tries
    }

    # INFO fields read by the depth CNV filtering model (ugbio_filtering.transformers.CNV_INFO_FIELDS)
    Array[String] custom_annotations = [
        "SVTYPE", "SVLEN", "CN_MEAN", "BASE_CN", "Z", "N_MERGED", "UNIQ_FRAC", "CNV_SOURCE",
        "CLUSTER_SUPPORT", "BREAKPOINT_SOURCE", "BREAKPOINT_SUPPORT", "DEPTH_START", "DEPTH_END", "CNV_DEL_READS",
        "CNV_DUP_READS", "CNV_TOTAL_READS", "CNV_DEL_FRAC", "CNV_DUP_FRAC", "CNV_DEL_PAIRS", "CNV_DUP_PAIRS",
        "CNV_DEL_PAIRS_FRAC", "CNV_DUP_PAIRS_FRAC", "DEL_READS_MEDIAN_INSERT_SIZE", "DUP_READS_MEDIAN_INSERT_SIZE",
        "DEL_PAIRS_MEDIAN_SPAN", "DUP_PAIRS_MEDIAN_SPAN"
    ]
    if (defined(filtering_model) && !skip_filtering) {
        call Filtering.FilterVCF {
            input:
                input_vcf = RefineCNVBreakpoints.output_vcf,
                input_vcf_index = RefineCNVBreakpoints.output_vcf_index,
                input_model = filtering_model,
                filter_cg_insertions = false,
                final_vcf_base_name = base_file_name,
                recalibrate_gt = false,
                custom_annotations = custom_annotations,
                decision_threshold = filtering_model_decision_threshold,
                overwrite_quality = true,
                monitoring_script = monitoring_script,
                preemptible_tries = preemptible_tries,
                docker = global.ugbio_filtering_docker,
                no_address = no_address
        }

        call CnvTasks.CollapseCallset {
            input:
                input_vcf = FilterVCF.output_vcf_filtered,
                input_vcf_index = FilterVCF.output_vcf_filtered_index,
                base_file_name = base_file_name,
                docker = global.ugbio_cnv_docker,
                monitoring_script = monitoring_script,
                no_address = no_address,
                preemptible_tries = preemptible_tries
        }

        if (defined(sv_calls_vcf)) {
            call CnvTasks.CombineSVCNVCalls {
                input:
                    input_cnv_vcf = CollapseCallset.output_vcf,
                    input_cnv_vcf_index = CollapseCallset.output_vcf_index,
                    input_sv_vcf = select_first([sv_calls_vcf]),
                    input_sv_vcf_index = select_first([sv_calls_vcf_index]),
                    fasta_index = reference.ref_fasta_index,
                    output_base_name = base_file_name,
                    min_sv_length = min_sv_length_to_integrate,
                    docker = global.ugbio_cnv_docker,
                    monitoring_script = monitoring_script,
                    no_address = no_address,
                    preemptible_tries = preemptible_tries
            }
        }
    }

    File combined_cnv_calls_bed_vcf_ = select_first([CombineSVCNVCalls.output_vcf, CollapseCallset.output_vcf, RefineCNVBreakpoints.output_vcf])
    File combined_cnv_calls_bed_vcf_index_ = select_first([CombineSVCNVCalls.output_vcf_index, CollapseCallset.output_vcf_index, RefineCNVBreakpoints.output_vcf_index])

    call CnvTasks.CnvVcfToBed {
        input:
            input_cnv_vcf = combined_cnv_calls_bed_vcf_,
            base_file_name = base_file_name,
            docker = global.bcftools_docker,
            monitoring_script = monitoring_script,
            no_address = no_address,
            preemptible_tries = preemptible_tries
    }

    # Generate CNV plots after filtering and BED output (only if not skipped)
    # Plotting figures does not work when SV calls are integrated
    if (!skip_figure_generation_value && !defined(sv_calls_vcf)) {
        call CnvTasks.PlotCNVResults {
            input:
                input_cnv_vcf = combined_cnv_calls_bed_vcf_,
                input_cnv_vcf_index = combined_cnv_calls_bed_vcf_index_,
                sample_norm_coverage_file = depth_all,
                base_file_name = base_file_name,
                docker = global.ugbio_cnv_docker,
                monitoring_script = monitoring_script,
                no_address = no_address,
                preemptible_tries = preemptible_tries
        }
    }

    if (create_md5_checksum_outputs) {
        Array[File] output_files = [combined_cnv_calls_bed_vcf_, combined_cnv_calls_bed_vcf_index_]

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
        File? cnmops_cnv_calls_bed = CnmopsCNVCalling.out_sample_cnvs_bed
        File? cnmops_cnv_calls_vcf = CnmopsCNVCalling.out_sample_cnvs_vcf
        File? cnmops_cnv_calls_vcf_index = CnmopsCNVCalling.out_sample_cnvs_vcf_index
        File depth_cnv_calls_vcf = CallDepthCnvs.output_vcf
        File depth_cnv_calls_vcf_index = CallDepthCnvs.output_vcf_index
        File combined_cnv_calls_bed = CnvVcfToBed.output_cnv_bed
        File combined_cnv_calls_bed_vcf = combined_cnv_calls_bed_vcf_
        File combined_cnv_calls_bed_vcf_index = combined_cnv_calls_bed_vcf_index_
        File split_read_evidence = AnnotateWithSplitReadsInfo.evidence_bam
        File split_read_evidence_index = AnnotateWithSplitReadsInfo.evidence_bam_index
        File depth_coverage = depth_all
        File? combined_coverage_plot = PlotCNVResults.coverage_plot
        File? combined_dup_del_plot = PlotCNVResults.dup_del_plot
        File? combined_copy_number_plot = PlotCNVResults.copy_number_plot
        File? md5_checksums_json = MergeMd5sToJson.md5_json
    }
}
