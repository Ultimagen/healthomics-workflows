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
#   This workflow align reads to a reference using the Ultima Alignment (UA) algorithm.
# CHANGELOG

import "tasks/globals.wdl" as Globals
import "tasks/structs.wdl" as Structs
import "tasks/alignment_tasks.wdl" as AlignTasks

workflow UAAlignment {
    input {
        Array[File] input_files
        String base_file_name
        File? ua_index_input  # Optional ua_index from genome resources
        UaParameters ua_parameters
        References? references
        File? cache_tarball
        Boolean is_paired_end
        Boolean no_address
        Int preemptible_tries

        # Used for running on other clouds (aws)
        File? monitoring_script_input

        #@wv not defined(ua_index_input) -> defined(references)
        #@wv defined(references) -> defined(references['ref_alt'])
    }
    call Globals.Globals as Globals
    GlobalVariables global = Globals.global_dockers

    File monitoring_script = select_first([monitoring_script_input, global.monitoring_script])

    if (! defined(ua_index_input)){
        call AlignTasks.BuildUaIndex {
            input :
                references          = select_first([references]),
                preemptible_tries   = preemptible_tries,
                ua_docker           = global.ua_docker,
                monitoring_script   = monitoring_script,
                no_address          = no_address,
                dummy_input_for_call_caching = "",
        }
    }

    File ua_index = select_first([ua_index_input, BuildUaIndex.ua_index])

    call AlignTasks.AlignWithUA {
        input :
            input_bams              = input_files,
            output_bam_basename     = base_file_name + ".ua.aln",
            ua_index                = ua_index,
            ref_alt                 = select_first([references]).ref_alt,
            reference_fasta         = select_first([references]).ref_fasta,
            reference_fasta_index   = select_first([references]).ref_fasta_index,
            extra_args              = ua_parameters.ua_extra_args,
            use_v_aware_alignment   = ua_parameters.v_aware_alignment_flag,
            is_paired_end           = is_paired_end,
            no_address              = no_address,
            cache_tarball           = cache_tarball,
            monitoring_script       = monitoring_script,
            preemptible_tries       = preemptible_tries,
            ua_docker               = global.ua_docker,
            cpu                     = ua_parameters.cpus,
            memory_gb               = ua_parameters.memory_gb,
    }
    output {
        Array[File] ua_output_json = AlignWithUA.ua_output_json
        File ua_output_bam         = AlignWithUA.ua_output_bam
        File? ua_index_build       = BuildUaIndex.ua_index
    }
}