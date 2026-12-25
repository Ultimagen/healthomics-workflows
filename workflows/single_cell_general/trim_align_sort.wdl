version 1.0
# LICENSE
#   Copyright 2023 Ultima Genomics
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
#   This workflow allows to perform trimming, alignemnt and sorting to mark duplicates, togheter or as seperate steps.
# CHANGELOG
# 1.10.4 Trimmer profiles (trimmer_parameters.profile, profile_files); trimmer 2.5.9
# 1.10.3 Works now when the input is realigned to a different reference genome
# 1.9.2 Added STAR use-case and migrated to omics
# 1.9.0 Aggregates sorter metrics in QC report
# 1.6.0 More trimmer formats [BIOIN-1105]
# 1.5.0 Initial commit

import "tasks/globals.wdl" as Globals
import "tasks/genome_resources.wdl" as GenomeResourcesLib
import "tasks/structs.wdl" as Structs
import "tasks/general_tasks.wdl" as UGGeneralTasks
import "tasks/alignment_tasks.wdl" as UGAlignment
import "tasks/trimming_tasks.wdl" as TrimmingTasks
import "ua_align.wdl" as UaAlignWorkflow
import "ua_meth_align.wdl" as UaMethAlignWorkflow
import "star_align_gene_count.wdl" as StarAlignWorkflow
import "tasks/sorting_tasks.wdl" as SortTasks
import "tasks/qc_tasks.wdl" as QCTasks

workflow TrimAlignSort {
    input {
        String pipeline_version = "1.39.0" # !UnusedDeclaration
        Array[File] input_cram_bam_list
        Array[File]? ref_fastas_cram
        String base_file_name
        TrimAlignSortSteps steps

        # Reference genome selector
        String reference_genome = "hg38"

        # trimmer parameters
        TrimmerParameters? trimmer_parameters

        # alignment parameters
        String? aligner # ua, ua-meth, star, giraffe
        Boolean? is_paired_end
        Boolean? run_name_sort
        UaParameters? ua_parameters
        UaMethParameters? ua_meth_parameters
        GiraffeParameters? giraffe_parameters

        ## STAR param
        File? star_genome
        StarGenomeGenerateParams? star_genome_generate_params
        String? star_align_extra_args
        File? star_align_gtf_override

        # sorter parameters (for marking duplicates)
        SorterParams? sorter_params

        # general parameters
        Boolean no_address = true
        Int preemptible_tries = 0
        Int cpu

        # Used for running on other clouds (aws)
        File? monitoring_script_input
        String dummy_input_for_call_caching = ""

        Boolean create_md5_checksum_outputs = false


        #@wv not(" " in base_file_name or "#" in base_file_name or ',' in base_file_name or 'sample' in base_file_name)
        #@wv not("_sample" in base_file_name or "_unmatched" in base_file_name)
        #@wv not("_sample" in base_file_name or "_unmatched" in base_file_name)
        #@wv len(input_cram_bam_list) > 0
        #@wv suffix(input_cram_bam_list) <= {".bam", ".cram"}
        #@wv 'trim' in steps or 'align' in steps or 'sort' in steps -> (steps['trim'] or steps['align'] or steps['sort'])
        #@wv reference_genome in {"hg38", "b37", "b37_ancient_dna", "hg38_taps", "hg38_nist_v3", "hg38_no_alt", "mm10", "mm10_methyl", "mm39", "hg38_rna_seq", "hg38_nist_v3_with_decoy", "hg38_nist_v3_with_decoy_taps"}

        ## Trimmer checks
        #@wv 'trim' in steps and steps['trim'] -> defined(trimmer_parameters)
        #@wv defined(trimmer_parameters) and not 'formats_description' in trimmer_parameters and not 'profile' in trimmer_parameters -> 'format' in trimmer_parameters
        #@wv defined(trimmer_parameters) and 'profile' in trimmer_parameters -> not('failure_read_group' in trimmer_parameters) and not('format' in trimmer_parameters)
        ##@wv 'formats_description' in trimmer_parameters -> not('local_formats_description' in trimmer_parameters)
        ##@wv 'local_formats_description' in trimmer_parameters -> not('formats_description' in trimmer_parameters)
        #@wv defined(trimmer_parameters) and ('failure_read_group_args' in trimmer_parameters) -> not('output_trimmed_failed_file_name' in trimmer_parameters)

        ## Align checks
        #@wv 'align' in steps and steps['align'] -> defined(aligner) and aligner in {"ua", "ua-meth", "star", "giraffe"}
        ## UA
        #@wv 'align' in steps and steps['align'] and aligner == "ua" -> defined(ua_parameters)
        ## UA-meth
        #@wv 'align' in steps and steps['align'] and aligner == "ua-meth" and defined(ua_meth_parameters) and 'index_g2a' in ua_meth_parameters -> suffix(ua_meth_parameters['index_g2a']) == '.g2a'
        #@wv 'align' in steps and steps['align'] and aligner == "ua-meth" and defined(ua_meth_parameters) and 'index_c2t' in ua_meth_parameters -> suffix(ua_meth_parameters['index_c2t']) == '.c2t'
        ## Giraffe
        #@wv 'align' in steps and steps['align'] and aligner == "giraffe" -> defined(giraffe_parameters)
        #@wv 'align' in steps and steps['align'] and aligner in {"ua", "giraffe"} -> defined(is_paired_end)
        ## STAR
        #@wv 'align' in steps and steps['align'] and aligner == "star" -> defined(star_genome) or defined(star_genome_generate_params)
        #@wv 'align' in steps and steps['align'] and aligner == "star" and defined(star_genome) -> suffix(star_genome) == '.zip'
        #@wv 'align' in steps and steps['align'] and aligner == "star" and defined(star_genome_generate_params) -> suffix(star_genome_generate_params['fasta_files']) <= {'.fasta','.fa'}
        #@wv 'align' in steps and steps['align'] and aligner == "star" and defined(star_genome_generate_params) -> suffix(star_genome_generate_params['gtf_file']) == '.gtf'

        ## Sort checks
        #@wv 'sort' in steps and steps['sort'] <-> defined(sorter_params)

        ## Integration checks
        #@wv 'trim' in steps and steps['trim'] and 'align' in steps and not(steps['align']) -> not('sort' in steps and steps['sort'] and defined(sorter_params) and 'aligned' in sorter_params and sorter_params['aligned'])

        ## Downsample checks
        #@wv defined(sorter_params) and defined(sorter_params['downsample_frac']) -> sorter_params['downsample_frac'] >= 0.0 and sorter_params['downsample_frac'] <= 1.0
        #@wv defined(sorter_params) and defined(sorter_params['downsample_seed']) -> defined(sorter_params['downsample_frac'])
    }


    meta {
        description : "Pipeline for trimming, aligning and sorting Ultima data in a fast, cost-effective, and easier-to-maintain way, similiar to the way it is done on-tool. It can be used to run the entire pipeline or just a subset of the steps."
        author: "Ultima Genomics"
        WDL_AID: { exclude: [
            "pipeline_version",
            "no_address",
            "preemptible_tries",
            "dummy_input_for_call_caching",
            "monitoring_script_input",
            "Globals.glob",
            "CreateReferenceCache.disk_size",
            "CreateReferenceCache.cache_populate_script_path",
            "Trimmer.disk_size",
            "UAAlignment.Globals.glob",
            "UAAlignment.BuildUaIndex.disk_size",
            "UAAlignment.AlignWithUA.v_aware_vcf",
            "UAAlignment.AlignWithUA.disk_size",
            "UAAlignment.AlignWithUA.cpu",
            "UAAlignment.monitoring_script_input",
            "UAMethAlignment.monitoring_script_input",
            "UAMethAlignment.UaMethIntensiveMode",
            "UAMethAlignment.Globals.glob",
            "UAMethAlignment.BuildUaMethIndex.disk_size",
            "UAMethAlignment.AlignWithUAMeth.disk_size",
            "UAMethAlignment.AlignWithUAMeth.v_aware_vcf",
            "UAMethAlignment.AlignWithUAMeth.disk_size",
            "UAMethAlignment.AlignWithUAMeth.cpu",
            "StarAlignment.monitoring_script_input",
            "StarAlignment.Globals.glob",
            "StarAlignment.StarGenomeGenerate.disk_size",
            "StarAlignment.StarAlign.disk_size",
            "StarAlignment.StarAlignStats.disk_size",
            "Sorter.mapq_override",
            "ConvertSorterStatsToH5.disk_size",
            "ConvertSorterStatsToH5.metric_mapping_file",
            "CreateReport.notebook_file_in",
            "CreateReport.top_metrics_file",
            "Demux.mapq_override",
            "MergeMd5sToJson.output_json",
            "SortByNameAndKeepPaired.disk_size",
            "UGGiraffeAlignment.memory_gb"
        ]}
    }

    parameter_meta {
        input_cram_bam_list: {
            help: "List of input cram or bam files to be processed.",
            type: "String",
            category: "input_required"
        }
        ref_fastas_cram: {
            help: "List of references for CreateReferenceCache task. Optional - if not provided, the pre-made reference cache from globals (reference_cache_tarball) is used.",
            type: "Array[File]",
            category: "input_optional"
        }
        base_file_name: {
            help: "Base name for the output files.",
            type: "String",
            category: "input_required"
        }
        steps: {
            help: "Steps to be executed in the pipeline.Options are: trim, align, sort",
            type: "String",
            category: "input_required"
        }
        reference_genome: {
            type: "String",
            help: "Reference genome selector (hg38, b37, b37_ancient_dna, hg38_taps, hg38_nist_v3, hg38_nist_v3_with_decoy, hg38_no_alt, mm10, mm10_methyl, mm39, hg38_rna_seq). Defaults to hg38",
            category: "input_optional"
        }
        trimmer_parameters: {
            help: "Parameters for the trimmer task. Mandatory if trim step is selected.",
            type: "String",
            category: "input_optional"
        }
        aligner: {
            help: "Aligner to be used. Options are: ua, ua-meth, star, giraffe. Mandatory if align step is selected.",
            type: "String",
            category: "input_optional"
        }
        is_paired_end: {
            help: "Whether the input reads are paired-end. Mandatory if aligner is ua or giraffe.",
            type: "Boolean",
            category: "input_optional"
        }
        run_name_sort: {
            help: "Whether to run name-sort/pairing preprocessing (SortByNameAndKeepPaired) before Giraffe alignment. If undefined and is_paired_end is true, the sort order is auto-detected from the input headers (GetSortOrder) to decide. Only relevant if aligner is giraffe.",
            type: "Boolean",
            category: "input_optional"
        }
        ua_parameters: {
            help: "Parameters for the UA aligner. Mandatory if aligner is ua.",
            type: "String",
            category: "input_optional"
        }
        ua_meth_parameters: {
            help: "Parameters for the UA meth aligner. Mandatory if aligner is ua-meth.",
            type: "String",
            category: "input_optional"
        }
        giraffe_parameters: {
            help: "Graph reference bundle for the Giraffe aligner + extra parameters for vg giraffe. Mandatory if aligner is giraffe.",
            type: "String",
            category: "input_optional"
        }
        star_genome: {
            help: "Star genome file. If aligner is star, supllay either star genome file or generate new genome index.",
            type: "String",
            category: "input_optional"
        }
        star_genome_generate_params: {
            help: "Parameters for generating the star genome. Mandatory if aligner is star and not given star genome file.",
            type: "String",
            category: "input_optional"
        }
        star_align_extra_args: {
            help: "Extra arguments for the STAR aligner.",
            type: "String",
            category: "input_optional"
        }
        star_align_gtf_override: {
            help: "GTF file to be used for STAR aligner.",
            type: "String",
            category: "input_optional"
        }
        sorter_params: {
            help: "Parameters for the sorter task. Mandatory if sort step is selected.",
            type: "String",
            category: "input_optional"
        }
        cpu: {
            help: "Number of cpus to be used for the tasks.",
            type: "Int",
            category: "input_required"
        }
        monitoring_script_input: {
            help: "Monitoring script override for AWS HealthOmics workflow templates multi-region support",
            type: "File",
            category: "input_optional"
        }
        create_md5_checksum_outputs: {
            help: "Create md5 checksum for requested output files",
            type: "Boolean",
            category: "input_optional"
        }
        md5_checksums_json: {
            help: "json file that will contain md5 checksums for requested output files",
            type: "File",
            category: "output"
        }
        output_cram_bam: {
            help: "Output file after the pipeline is executed.",
            type: "File",
            category: "output"
        }
        output_cram_bam_index: {
            help: "Index file for the output cram file.",
            type: "File",
            category: "output"
        }
        aggregated_metrics_h5: {
            help: "Aggregated metrics in h5 format.",
            type: "File",
            category: "output"
        }
        aggregated_metrics_json: {
            help: "Aggregated metrics in json format.",
            type: "File",
            category: "output"
        }
        report_html: {
            help: "Report in html format.",
            type: "File",
            category: "output"
        }
        trimmer_stats: {
            help: "Trimmer stats file.",
            type: "File",
            category: "output"
        }
        trimmer_failure_codes_csv: {
            help: "Trimmer failure codes in csv format.",
            type: "File",
            category: "output"
        }
        trimmer_histogram: {
            help: "Trimmer histogram files.",
            type: "Array[File]",
            category: "output"
        }
        trimmer_histogram_extra: {
            help: "Trimmer histogram extra files.",
            type: "Array[File]",
            category: "output"
        }
        align_star_reads_per_gene_file: {
            help: "STAR reads per gene file.",
            type: "File",
            category: "output"
        }
        align_star_stats: {
            help: "STAR stats file.",
            type: "File",
            category: "output"
        }
        sorter_stats_csv: {
            help: "Sorter stats in csv format.",
            type: "File",
            category: "output"
        }
        sorter_stats_json: {
            help: "Sorter stats in json format.",
            type: "File",
            category: "output"
        }
        bedgraph_mapq0: {
            help: "Bedgraph mapq0 file.",
            type: "File",
            category: "output"
        }
        bedgraph_mapq1: {
            help: "Bedgraph mapq1 file.",
            type: "File",
            category: "output"
        }
        fastq_file: {
            help: "Sorter output in Fastq format.",
            type: "File",
            category: "output"
        }
        fastq_file_list: {
            help: "Sorter output in Fastq format (allow multiple files for applications like single-cell).",
            type: "Array[File]",
            category: "output"
        }
        sub_sampled_output: {
            help: "Sub-sampling files as part of sorter output.",
            type: "Array[File]",
            category: "output"
        }
        unmatched_cram: {
            help: "Unmatched cram file output from sorter (if defined).",
            type: "File",
            category: "output"
        }
        unmatched_sorter_stats_csv: {
            help: "Unmatched output cram files sorter stats in csv format (if defined).",
            type: "File",
            category: "output"
        }
        unmatched_sorter_stats_json: {
            help: "Unmatched output cram files sorter stats in json format (if defined).",
            type: "File",
            category: "output"
        }
        ua_stats_jsons: {
            help: "Statistics file in json format from UA.",
            type: "Array[File]",
            category: "output"
        }
        output_cram_bam_list: {
            help: "Output file list after the pipeline is executed in multiple outputs mode",
            type: "Array[File]",
            category: "output"
        }
        output_cram_bam_index_list: {
            help: "Index files for the output cram files (when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        sorter_stats_csv_list: {
            help: "Sorter stats in csv format (when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        sorter_stats_json_list: {
            help: "Sorter stats in json format (when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        bedgraph_mapq0_list: {
            help: "Bedgraph mapq0 files (when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        bedgraph_mapq1_list: {
            help: "Bedgraph mapq1 files (when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        unmatched_cram_list: {
            help: "Unmatched cram file output from sorter (if defined, when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        unmatched_sorter_stats_csv_list: {
            help: "Unmatched output cram files sorter stats in csv format (if defined, when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        unmatched_sorter_stats_json_list: {
            help: "Unmatched output cram files sorter stats in json format (if defined, when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        aggregated_metrics_h5_list: {
            help: "Aggregated metrics in h5 format (if defined, when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        aggregated_metrics_json_list: {
            help: "Aggregated metrics in json format (if defined, when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        report_html_list: {
            help: "Reports in html format (if defined, when running in multiple outputs mode).",
            type: "Array[File]",
            category: "output"
        }
        downsampling_seed: {
            help: "Seed used for downsampling (if downsampling_frac is set).",
            type: "File",
            category: "output"
        }
        ua_index_build: {
            help: "UA index files if UA alignment is used and index is built as part of the workflow.",
            type: "File",
            category: "output"
        }
        ua_index_c2t_build: {
            help: "UA-meth index C2T files if UA-meth alignment is used and index is built as part of the workflow.",
            type: "File",
            category: "output"
        }
        ua_index_g2a_build: {
            help: "UA-meth index G2A files if UA-meth alignment is used and index is built as part of the workflow.",
            type: "File",
            category: "output"
        }
    }
    call Globals.Globals as Globals
    GlobalVariables global = Globals.global_dockers

    File monitoring_script = select_first([monitoring_script_input, global.monitoring_script])

    call GenomeResourcesLib.GenomeResourcesWorkflow as GenomeResources

    References references = object {
        ref_fasta: GenomeResources.resources[reference_genome].ref_fasta,
        ref_fasta_index: GenomeResources.resources[reference_genome].ref_fasta_index,
        ref_dict: GenomeResources.resources[reference_genome].ref_dict,
        ref_alt: GenomeResources.resources[reference_genome].ref_alt
    }

    File? genome_ua_index = GenomeResources.resources[reference_genome].ua_index

    Boolean trim = select_first([steps.trim, false])
    Boolean align = select_first([steps.align, false])
    Boolean sort = select_first([steps.sort, false])

    # Create a new reference cache if ref_fastas_cram is provided, otherwise use the pre-made one from globals
    if (defined(ref_fastas_cram)) {
        call UGAlignment.CreateReferenceCache {
            input:
                references = select_first([ref_fastas_cram]),
                preemptible_tries = preemptible_tries,
                docker = global.ugbio_core_docker,
                dummy_input_for_call_caching = dummy_input_for_call_caching
        }
    }
    File reference_cache = select_first([CreateReferenceCache.cache_tarball, global.reference_cache_tarball]) # !FileCoercion

    if (trim) {
        call TrimmingTasks.Trimmer {
            input:
                input_cram_bam_list = input_cram_bam_list,
                cache_tarball       = reference_cache,
                parameters  = select_first([trimmer_parameters]),
                base_file_name      = base_file_name,
                docker              = global.trimmer_docker,
                preemptible_tries   = preemptible_tries,
                monitoring_script   = monitoring_script,  # !FileCoercion
                no_address          = no_address,
                cpus                = cpu
        }
        # trimmer output should be one file (trimming tasks allow multiple outputs in case trimmer is 
        # doing demultiplexing, but this is not a valid option for this workflow)
        Array[File] trimmer_output_ucram_list = Trimmer.trimmed_ucram_list
    }

    if (align) {
        Array[File] input_for_alignment_list = select_first([trimmer_output_ucram_list, input_cram_bam_list])
        String aligner_override  = select_first([aligner])
        Boolean is_paired_end_resolved = select_first([is_paired_end, false])

        if (!defined(run_name_sort) && is_paired_end_resolved) {
            call UGGeneralTasks.GetSortOrder {
                input:
                    input_files       = input_for_alignment_list,
                    references        = references,
                    preemptible_tries = preemptible_tries,
                    docker            = global.ugbio_core_docker,
                    monitoring_script = global.monitoring_script, # !FileCoercion
                    no_address        = no_address,
            }
        }

        # Name-sort only ever runs for paired-end input. Within that, run_name_sort (if explicitly
        # set) takes precedence; otherwise fall back to the GetSortOrder-detected order, sorting
        # only when the input isn't already queryname-sorted.
        Boolean detected_needs_name_sort = select_first([GetSortOrder.sort_order, "queryname"]) != "queryname"
        Boolean run_name_sort_resolved = is_paired_end_resolved && select_first([run_name_sort, detected_needs_name_sort])

        if (run_name_sort_resolved) {
            scatter (input_cram in input_for_alignment_list) {
                call UGAlignment.SortByNameAndKeepPaired {
                    input:
                        input_bam           = input_cram,
                        output_bam_basename = basename(input_cram, ".cram") + ".collated",
                        preemptible_tries   = preemptible_tries,
                        cache_tarball       = reference_cache,
                        docker              = global.ugbio_core_docker,
                        monitoring_script   = global.monitoring_script, # !FileCoercion
                        no_address          = no_address,
                }
            }
        }

        Array[File] bams_to_align = select_first([SortByNameAndKeepPaired.output_bam, input_for_alignment_list])

        if (aligner_override == "ua" ){
            call UaAlignWorkflow.UAAlignment {
                input:
                    input_files             = bams_to_align,
                    base_file_name          = base_file_name,
                    ua_index_input          = genome_ua_index,
                    cache_tarball           = reference_cache,
                    ua_parameters           = select_first([ua_parameters]),
                    references              = references,
                    is_paired_end           = is_paired_end_resolved,
                    preemptible_tries       = preemptible_tries,
                    no_address              = no_address,
                    monitoring_script_input = monitoring_script_input,
            }
        }

        if (aligner_override == "ua-meth"){
            # Get optional methylation indices from selected genome resources
            File? ua_meth_c2t_file = GenomeResources.resources[reference_genome].ua_meth_index_c2t
            File? ua_meth_g2a_file = GenomeResources.resources[reference_genome].ua_meth_index_g2a

            call UaMethAlignWorkflow.UAMethAlignment {
                input:
                    input_files                 = bams_to_align,
                    base_file_name              = base_file_name,
                    ua_meth_index_c2t_input     = ua_meth_c2t_file,
                    ua_meth_index_g2a_input     = ua_meth_g2a_file,
                    ua_meth_parameters          = select_first([ua_meth_parameters]),
                    references                  = references,
                    cache_tarball               = reference_cache,
                    preemptible_tries           = preemptible_tries,
                    no_address                  = no_address,
                    monitoring_script_input = monitoring_script_input,
            }
        }

        if (aligner_override == "giraffe") {
            GiraffeParameters gp = select_first([giraffe_parameters])

            call UGAlignment.UGGiraffeAlignment {
                input:
                    input_bams          = bams_to_align,
                    cache_tarball       = reference_cache,
                    output_bam_basename = base_file_name,
                    giraffe_indices     = gp,
                    ref_dict            = references.ref_dict,
                    is_paired_end       = is_paired_end_resolved,
                    preemptible_tries   = preemptible_tries,
                    vg_docker           = global.ug_vg_docker,
                    monitoring_script   = monitoring_script,
                    no_address          = no_address,
                    cpu                 = cpu,
            }
        }

        if (aligner_override == "star" ){
            call StarAlignWorkflow.StarAlignment {
                input:
                    genome                  = star_genome,
                    genome_generate_params  = star_genome_generate_params,
                    star_align_extra_args   = star_align_extra_args,
                    star_align_gtf_override = star_align_gtf_override,
                    input_bams_or_fastqs    = bams_to_align,
                    base_file_name          = base_file_name + ".star.aln",
                    preemptible_tries       = preemptible_tries,
                    no_address              = no_address,
                    cpu                     = cpu,
                    monitoring_script_input = monitoring_script_input,
            }
        }
        Array[File] align_output_list = [select_first([UAAlignment.ua_output_bam, UAMethAlignment.ua_output_bam, UGGiraffeAlignment.output_bam, StarAlignment.output_bam])]
    }

    Array[File] input_for_sort_list = select_first([align_output_list, trimmer_output_ucram_list, input_cram_bam_list])
    if (!sort) {
        if (length(input_for_sort_list) == 1) {
            File output_cram_bam_without_sorter_ = select_first(input_for_sort_list)
        }
        if (length(input_for_sort_list) > 1) {
            Array[File] output_cram_bam_list_without_sorter_ = select_all(select_first([input_for_sort_list]))
        }
    }
    if (sort) {
        # Get optional coverage_intervals from selected genome resources
        File? coverage_intervals_file = GenomeResources.resources[reference_genome].trim_align_sort_coverage_intervals

        call SortTasks.Demux {
            input:
                input_cram_bam_list= input_for_sort_list,
                cache_tarball      = reference_cache,
                base_file_name     = base_file_name,
                reference_fasta    = references.ref_fasta,
                coverage_intervals = coverage_intervals_file,
                sorter_params      = select_first([sorter_params]),
                monitoring_script  = monitoring_script,  # !FileCoercion
                docker             = global.sorter_docker,
                preemptible_tries  = preemptible_tries,
                cpu_input         = cpu,
        }

        call SortTasks.Sorter {
            input:
                demux_output       = Demux.demux_output,
                max_region_size    = Demux.max_region_size,
                base_file_name     = base_file_name,
                reference_fasta    = references.ref_fasta,
                coverage_intervals = coverage_intervals_file,
                sorter_params      = select_first([sorter_params]),
                monitoring_script  = monitoring_script,  # !FileCoercion
                docker             = global.sorter_docker,
                preemptible_tries  = preemptible_tries,
        }

        # Set workflow output variables - a single file is there is just one, a list if there is more
        if (length(Sorter.sorted_cram) == 1) {
            File output_cram_bam_with_sorter_ = select_first(Sorter.sorted_cram)
        }
        if (length(Sorter.sorted_cram) > 1) {
            Array[File] output_cram_bam_list_with_sorter_ = select_all(select_first([Sorter.sorted_cram]))
        }

        if (length(Sorter.fastq_files) == 1) {
            File fastq_file_ = select_first(Sorter.fastq_files)
        }
        if (length(Sorter.fastq_files) > 1) {
            Array[File] fastq_file_list_ = select_all(select_first([Sorter.fastq_files]))
        }

        if (length(Sorter.sorted_cram_index) == 1) {
            File output_cram_bam_index_ = select_first(Sorter.sorted_cram_index)
        }
        if (length(Sorter.sorted_cram_index) > 1) {
            Array[File] output_cram_bam_index_list_ = select_all(select_first([Sorter.sorted_cram_index]))
        }

        if (length(Sorter.sorter_out_bedgraph_mapq0) == 1) {
            File bedgraph_mapq0_ = select_first(Sorter.sorter_out_bedgraph_mapq0)
        }
        if (length(Sorter.sorter_out_bedgraph_mapq0) > 1) {
            Array[File] bedgraph_mapq0_list_ = select_all(select_first([Sorter.sorter_out_bedgraph_mapq0]))
        }

        if (length(Sorter.sorter_out_bedgraph_mapq1) == 1) {
            File bedgraph_mapq1_ = select_first(Sorter.sorter_out_bedgraph_mapq1)
        }
        if (length(Sorter.sorter_out_bedgraph_mapq1) > 1) {
            Array[File] bedgraph_mapq1_list_ = select_all(select_first([Sorter.sorter_out_bedgraph_mapq1]))
        }

        if (length(Sorter.sorter_stats_json) == 1) {
            File sorter_stats_json_ = select_first(Sorter.sorter_stats_json)
        }
        if (length(Sorter.sorter_stats_json) > 1) {
            Array[File] sorter_stats_json_list_ = select_all(select_first([Sorter.sorter_stats_json]))
        }

        if (length(Sorter.sorter_stats_csv) == 1) {
            File sorter_stats_csv_ = select_first(Sorter.sorter_stats_csv)
        }
        if (length(Sorter.sorter_stats_csv) > 1) {
            Array[File] sorter_stats_csv_list_ = select_all(select_first([Sorter.sorter_stats_csv]))
        }

        if (length(Sorter.unmatched_cram) == 1) {
            File unmatched_cram_ = select_first(Sorter.unmatched_cram)
        }
        if (length(Sorter.unmatched_cram) > 1) {
            Array[File?] unmatched_cram_list_ = Sorter.unmatched_cram
        }

        if (length(Sorter.unmatched_sorter_stats_csv) == 1) {
            File unmatched_sorter_stats_csv_ = select_first(Sorter.unmatched_sorter_stats_csv)
        }
        if (length(Sorter.unmatched_sorter_stats_csv) > 1) {
            Array[File?] unmatched_sorter_stats_csv_list_ = Sorter.unmatched_sorter_stats_csv
        }

        if (length(Sorter.unmatched_sorter_stats_json) == 1) {
            File unmatched_sorter_stats_json_ = select_first(Sorter.unmatched_sorter_stats_json)
        }
        if (length(Sorter.unmatched_sorter_stats_json) > 1) {
            Array[File?] unmatched_sorter_stats_json_list_ = Sorter.unmatched_sorter_stats_json
        }

        Boolean create_qc_reports = length(Sorter.sorter_stats_csv) > 0
        if (create_qc_reports) {
            # If there are any output csvs, convert the sorter stats to h5 and create a report for each.
            scatter (i in range(length(Sorter.sorter_stats_csv))) {
                call UGGeneralTasks.ConvertSorterStatsToH5 {
                    input:
                        monitoring_script = monitoring_script,
                        file_name_suffix  = i,
                        preemptible_tries = preemptible_tries,
                        docker            = global.ugbio_core_docker,
                        no_address        = no_address,
                        input_csv_file    = Sorter.sorter_stats_csv[i],
                        input_json_file   = Sorter.sorter_stats_json[i]
                }

                call QCTasks.CreateReportSingleSampleQC as CreateReport {
                    input:
                        monitoring_script = monitoring_script,
                        base_file_name    = base_file_name,
                        preemptible_tries = preemptible_tries,
                        docker            = global.ugbio_core_docker,
                        disk_size         = 4,
                        input_h5_file     = ConvertSorterStatsToH5.aggregated_metrics_h5
                }
            }
            
            # Set workflow output variables - a single file is there is just one, a list if there is more
            if (length(ConvertSorterStatsToH5.aggregated_metrics_h5) == 1) {
                File aggregated_metrics_h5_ = select_first(ConvertSorterStatsToH5.aggregated_metrics_h5)
            }
            if (length(ConvertSorterStatsToH5.aggregated_metrics_h5) > 1) {
                Array[File] aggregated_metrics_h5_list_ = ConvertSorterStatsToH5.aggregated_metrics_h5
            }

            if (length(ConvertSorterStatsToH5.aggregated_metrics_json) == 1) {
                File aggregated_metrics_json_ = select_first(ConvertSorterStatsToH5.aggregated_metrics_json)
            }
            if (length(ConvertSorterStatsToH5.aggregated_metrics_json) > 1) {
                Array[File] aggregated_metrics_json_list_ = ConvertSorterStatsToH5.aggregated_metrics_json
            }

            if (length(CreateReport.report_html) == 1) {
                File report_html_ = select_first(CreateReport.report_html)
            }
            if (length(CreateReport.report_html) > 1) {
                Array[File] report_html_list_ = CreateReport.report_html
            }
        }
    }

    # define final output cram and index files
    if (defined(output_cram_bam_without_sorter_) || defined(output_cram_bam_with_sorter_)) {
        File output_cram_bam_ = select_first([output_cram_bam_with_sorter_, output_cram_bam_without_sorter_])
    }
    if (defined(output_cram_bam_list_without_sorter_) || defined(output_cram_bam_list_with_sorter_)) {
        Array[File] output_cram_bam_list_ = select_first([output_cram_bam_list_with_sorter_, output_cram_bam_list_without_sorter_])
    }

    if (create_md5_checksum_outputs) {

        Array[File] output_files = select_all(flatten([
            # Single-file outputs
            select_first([[output_cram_bam_], []]),
            select_first([[output_cram_bam_index_], []]),
            select_first([[fastq_file_], []]),
            select_first([[sorter_stats_csv_], []]),
            select_first([[sorter_stats_json_], []]),

            select_first([output_cram_bam_list_, []]),
            select_first([output_cram_bam_index_list_, []]),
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
        # single output mode outputs
        File? output_cram_bam               = output_cram_bam_
        File? output_cram_bam_index         = output_cram_bam_index_
        File? fastq_file                    = fastq_file_
        File? sorter_stats_csv              = sorter_stats_csv_
        File? sorter_stats_json             = sorter_stats_json_
        File? unmatched_cram                = unmatched_cram_
        File? unmatched_sorter_stats_csv    = unmatched_sorter_stats_csv_
        File? unmatched_sorter_stats_json   = unmatched_sorter_stats_json_
        File? bedgraph_mapq0                = bedgraph_mapq0_
        File? bedgraph_mapq1                = bedgraph_mapq1_
        File? downsampling_seed             = Demux.downsampling_seed
        # single sample qc outputs
        File? aggregated_metrics_h5         = aggregated_metrics_h5_
        File? aggregated_metrics_json       = aggregated_metrics_json_
        File? report_html                   = report_html_

        # FastQ output mode
        Array[File?]? fastq_file_list       = fastq_file_list_
        Array[File?]? sub_sampled_output = Sorter.sub_sampled_output

        # multiple output cram mode outputs
        Array[File?]? output_cram_bam_list       = output_cram_bam_list_
        Array[File?]? output_cram_bam_index_list = output_cram_bam_index_list_
        Array[File?]? sorter_stats_csv_list      = sorter_stats_csv_list_
        Array[File?]? sorter_stats_json_list     = sorter_stats_json_list_
        Array[File?]? unmatched_cram_list        = unmatched_cram_list_
        Array[File?]? unmatched_sorter_stats_csv_list = unmatched_sorter_stats_csv_list_
        Array[File?]? unmatched_sorter_stats_json_list = unmatched_sorter_stats_json_list_
        Array[File?]? bedgraph_mapq0_list        = bedgraph_mapq0_list_
        Array[File?]? bedgraph_mapq1_list        = bedgraph_mapq1_list_
#        # single sample qc outputs
        Array[File?]? aggregated_metrics_h5_list     = aggregated_metrics_h5_list_
        Array[File?]? aggregated_metrics_json_list   = aggregated_metrics_json_list_

        Array[File?]? report_html_list                = report_html_list_

        # trim outputs
        File? trimmer_stats                     = Trimmer.trimmer_stats
        File? trimmer_failure_codes_csv         = Trimmer.trimmer_failure_codes_csv
        Array[File?]? trimmer_histogram         = Trimmer.histogram
        Array[File?]? trimmer_histogram_extra   = Trimmer.histogram_extra

        ## UA outputs
        Array[File]? ua_stats_jsons             = UAAlignment.ua_output_json
        File? ua_index_build                    = UAAlignment.ua_index_build
        File? ua_index_c2t_build                = UAMethAlignment.ua_index_c2t_build
        File? ua_index_g2a_build                = UAMethAlignment.ua_index_g2a_build

        ## STAR outputs
        File? align_star_reads_per_gene_file    = StarAlignment.reads_per_gene_file
        File? align_star_stats                  = StarAlignment.star_stats

        ## md5 checksums
        File? md5_checksums_json = MergeMd5sToJson.md5_json
    }
}
