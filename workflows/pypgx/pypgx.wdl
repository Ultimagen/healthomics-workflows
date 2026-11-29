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
# Runs PyPGx workflow for pharmacogenomics analysis.
#
# CHANGELOG
# 1.0 - Initial version

import "tasks/general_tasks.wdl" as UGGeneralTasks
import "tasks/structs.wdl" as Structs
import "efficient_dv.wdl" as UGEfficientDV
import "tasks/globals.wdl" as Globals
import "tasks/genome_resources.wdl" as GenomeResourcesLib
import "tasks/alignment_tasks.wdl" as UGAlignment

workflow PyPGx {
    input {
        String pipeline_version = "1.38.0" # !UnusedDeclaration
        String base_file_name
        File cram_file
        File cram_index_file
        Array[String] gene_symbols
        File? input_vcf_file
        File? input_vcf_index_file

        # Genome type selector (hg38)
        String reference_genome = "hg38"

        # EfficientDV parameters
        File? model_onnx
        # EfficientDV read-orientation params. Defaults reproduce the current
        # single-read (Ultima flow) behavior; the "Call variants using
        # EfficientDV PE" use-case overrides them for paired-end reads.
        # Optional-typed (not defaulted) so AWS HealthOmics treats them as
        # optional parameters; the current single-read (SE) values are applied
        # inside the EfficientDV call via select_first. The "Call variants using
        # EfficientDV PE" use-case overrides them for paired-end reads.
        Int ensemble_size = 5
        Boolean? single_strand_filter
        Int min_base_quality = 5
        Int min_mapping_quality = 0 # Default 0 so variants will be called also in regions of high homology such as CYP2D6
        Boolean? keep_duplicates
        Boolean add_ins_size_channel = true
        Float? min_fraction_single_strand_non_snps
        String? ug_make_examples_extra_args
        Array[Int] optimal_coverages = [ 50 ]
        Int min_variant_quality_hmer_indels = 5
        Int min_variant_quality_exome_hmer_indels = 7
        Int min_variant_quality_non_hmer_indels = 0
        Int min_variant_quality_snps = 0

        Boolean? no_address_override
        Int preemptible_tries = 1

        # Used for running on other clouds (aws)
        String? cloud_provider_override
        File? monitoring_script_input

        ##@wv suffix(cram_file) <= {".bam", ".cram"}
        ##@wv suffix(cram_index_file) <= {".bai", ".crai"}
        ##@wv reference_genome in {"hg38", "hg38_no_alt", "hg38_nist_v3_with_decoy"}

    }

    meta {
        description: "Runs pharmacogenomics analysis on several genes."
        author: "Ultima Genomics"
        version: "1.0"
        WDL_AID: {exclude: ["pipeline_version",
                "cloud_provider_override",
                "no_address_override",
                "monitoring_script_input",
                "DepthOfCoverage.disk_size",
                "Glob.glob",
                "preemptible_tries",
                "CreateReferenceCache.disk_size",
                "CreateReferenceCache.cache_populate_script_path"
                ]
        }
    }

    parameter_meta {
        base_file_name: {
            help: "Prefix for name of all output files",
            category: "input_required"
        }
        cram_file: {
            help: "Input (bam/cram) file",
            type: "File",
            category: "input_required"
        }
        cram_index_file: {
            help: "Input (bai/crai) index file",
            type: "File",
            category: "input_required"
        }
        gene_symbols: {
            help: "List of gene symbols to analyze",
            type: "Array[String]",
            category: "input_required"
        }
        reference_genome: {
            help: "Genome type selector. Supported values: hg38, hg38_no_alt, hg38_nist_v3_with_decoy", 
            category: "param_required"
        }
        input_vcf_file: {
            help: "Input VCF file with variants. Use of high quality variants (i.e. PASS). If not provided, Efficient DV will be run",
            type: "File",
            category: "input_optional"
        }
        input_vcf_index_file: {
            help: "Input VCF index file",
            type: "File",
            category: "input_optional"
        }
        preemptible_tries: {
            help: "Number of preemptible tries",
            category: "param_advanced"
        }
        model_onnx: {
            help: "TensorRT model for calling variants (onnx format)",
            category: "input_optional"
        }
        add_ins_size_channel: {
            help: "EfficientDV: use a channel with the insertion size (depends on the model)",
            type: "Boolean",
            category: "input_advanced"
        }
        optimal_coverages: {
            help: "EfficientDV: reads are downsampled to this coverage (dictated by the coverage of the model's training set)",
            type: "Array[Int]",
            category: "input_advanced"
        }
        min_variant_quality_hmer_indels: {
            help: "EfficientDV: minimal h-mer indel quality in order to be labeled as PASS",
            type: "Int",
            category: "input_advanced"
        }
        min_variant_quality_exome_hmer_indels: {
            help: "EfficientDV: minimal h-mer indel quality (exome) in order to be labeled as PASS",
            type: "Int",
            category: "input_advanced"
        }
        min_variant_quality_non_hmer_indels: {
            help: "EfficientDV: minimal non-h-mer indel quality in order to be labeled as PASS",
            type: "Int",
            category: "input_advanced"
        }
        min_variant_quality_snps: {
            help: "EfficientDV: minimal SNP quality in order to be labeled as PASS",
            type: "Int",
            category: "input_advanced"
        }
        ensemble_size: {
            help: "EfficientDV: number of augmented passes for ensemble inference (0 disables)",
            type: "Int",
            category: "input_advanced"
        }
        single_strand_filter: {
            help: "EfficientDV: enable single-strand filtering (default set by template)",
            type: "Boolean",
            category: "input_advanced"
        }
        min_base_quality: {
            help: "EfficientDV: minimum base quality (default 5)",
            type: "Int",
            category: "input_advanced"
        }
        min_mapping_quality: {
            help: "EfficientDV: minimum mapping quality (default 0 so variants are called in homologous regions such as CYP2D6)",
            type: "Int",
            category: "input_advanced"
        }
        keep_duplicates: {
            help: "EfficientDV: keep duplicate-marked reads (default false)",
            type: "Boolean",
            category: "input_advanced"
        }
        min_fraction_single_strand_non_snps: {
            help: "EfficientDV: minimum fraction of single-strand support for non-SNP variants",
            type: "Float",
            category: "input_advanced"
        }
        ug_make_examples_extra_args: {
            help: "EfficientDV: extra args passed to make_examples (channels / max-ins-size for PE)",
            type: "String",
            category: "input_advanced"
        }
        allele_fraction_profiles: {
            help: "Allele fraction profiles for each gene",
            category: "output"
        }
        alleles: {
            help: "Alleles for each gene",
            category: "output"
        }
        cnv_calls: {
            help: "CNV calls for each gene",
            category: "output"
        }
        consolidated_variants: {
            help: "Consolidated variants for each gene",
            category: "output"
        }
        copy_number_profiles: {
            help: "Copy number profiles for each gene",
            category: "output"
        }
        copy_numbers: {
            help: "Copy numbers for each gene",
            category: "output"
        }
        genotypes: {
            help: "Genotypes for each gene",
            category: "output"
        }
        imported_variants: {
            help: "Imported variants for each gene",
            category: "output"
        }
        phased_variants: {
            help: "Phased variants for each gene",
            category: "output"
        }
        phenotypes: {
            help: "Phenotypes for each gene",
            category: "output"
        }
        read_depths: {
            help: "Read depths for each gene",
            category: "output"
        }
        results: {
            help: "Results for each gene",
            category: "output"
        }
        monitoring_script_input: {
            help: "Monitoring script override for AWS HealthOmics workflow templates multi-region support",
            type: "File",
            category: "input_optional"
        }
        output_vcf: {
            help: "Output VCF file (either the input VCF file or the one produced by Efficient DV if no input VCF file was provided)",
            type: "File",
            category: "output"
        }
        output_vcf_index: {
            help: "Output VCF index file (either the input VCF index file or the one produced by Efficient DV if no input VCF index file was provided)",
            type: "File",
            category: "output"
        }
     }


    String cloud_provider = select_first([cloud_provider_override, 'gcp'])
    Boolean no_address = select_first([no_address_override, true ])

    call Globals.Globals as Glob
    GlobalVariables global = Glob.global_dockers

    File monitoring_script = select_first([monitoring_script_input, global.monitoring_script])

    # Get genome resources based on reference_genome
    call GenomeResourcesLib.GenomeResourcesWorkflow as GenomeResourcesCall

    call UGAlignment.CreateReferenceCache {
        input:
            references = [GenomeResourcesCall.resources[reference_genome].ref_fasta],
            preemptible_tries = preemptible_tries,
            docker = global.ugbio_core_docker,
            dummy_input_for_call_caching = ""
    }

    if (!defined(input_vcf_file)) {
        call ExtractGeneIntervals {
            input:
                gene_symbols = gene_symbols,
                ref_dict = GenomeResourcesCall.resources[reference_genome].ref_dict,
                monitoring_script = monitoring_script,
                no_address = no_address,
                docker = global.pypgx_docker,
                preemptible_tries = preemptible_tries
        }
        # PyPGx.preemptible_tries
        call UGEfficientDV.EfficientDV as EfficientDV {
        input:
            base_file_name = base_file_name,
            cram_files = [cram_file],
            cram_index_files = [cram_index_file],
            background_cram_files = [],
            background_cram_index_files = [],
            reference_genome = reference_genome,
            make_gvcf = false,
            recalibrate_vaf = false,
            is_somatic = false,
            min_mapping_quality = min_mapping_quality,
            prioritize_high_quality_reads = false, # Disable so mapq=0 reads are not deprioritized in homologous regions
            keep_duplicates = select_first([keep_duplicates, false]),
            override_target_intervals = ExtractGeneIntervals.interval_list,
            model_onnx = select_first([model_onnx]),
            min_variant_quality_hmer_indels = min_variant_quality_hmer_indels,
            min_variant_quality_non_hmer_indels = min_variant_quality_non_hmer_indels,
            min_variant_quality_snps = min_variant_quality_snps,
            min_variant_quality_exome_hmer_indels = min_variant_quality_exome_hmer_indels,
            optimal_coverages = optimal_coverages,
            cap_at_optimal_coverage = false,
            normalize_strand_bias = false,
            num_shards = 20,
            single_strand_filter = select_first([single_strand_filter, false]),
            min_fraction_single_strand_non_snps = select_first([min_fraction_single_strand_non_snps, 0.15]),
            min_base_quality = min_base_quality,
            ensemble_size = ensemble_size,
            ug_make_examples_extra_args = ug_make_examples_extra_args,
            add_ins_size_channel = add_ins_size_channel,
            cloud_provider_override = cloud_provider,
            monitoring_script_input = monitoring_script,
            preemptible_tries = preemptible_tries,
        }
    }

    File vcf_file = select_first([input_vcf_file, EfficientDV.vcf_no_ref_calls])
    File vcf_index_file = select_first([input_vcf_index_file, EfficientDV.vcf_no_ref_calls_index])

    call DepthOfCoverage{
        input:
            base_file_name = base_file_name,
            cram_file = cram_file,
            cram_index_file = cram_index_file,
            gene_symbols = gene_symbols,
            cache_tarball = CreateReferenceCache.cache_tarball,
            monitoring_script = monitoring_script,
            no_address_override = no_address,
            preemptible_tries = preemptible_tries,
            docker = global.pypgx_docker
    }

    scatter (gene in gene_symbols){
        call NGSPipeline {
            input:
                gene_symbol = gene,
                vcf_file = vcf_file,
                vcf_index_file = vcf_index_file,
                depth_of_coverage = DepthOfCoverage.depth_of_coverage,
                control_statistics = DepthOfCoverage.control_statistics,
                monitoring_script = monitoring_script,
                no_address_override = no_address,
                preemptible_tries = preemptible_tries,
                docker = global.pypgx_docker
        }
    }

    call ConcatResults{
        input:
            base_file_name = base_file_name,
            result_files = NGSPipeline.results,
            gene_symbols = gene_symbols,
            monitoring_script = monitoring_script,
            no_address_override = no_address,
            preemptible_tries = preemptible_tries,
            docker = global.pypgx_docker
    }

    output {
        Array[File] allele_fraction_profiles = NGSPipeline.allele_fraction_profile
        Array[File] alleles = NGSPipeline.alleles
        Array[File] cnv_calls = NGSPipeline.cnv_calls
        Array[File] consolidated_variants = NGSPipeline.consolidated_variants
        Array[File] copy_number_profiles = NGSPipeline.copy_number_profile
        Array[File] copy_numbers = NGSPipeline.copy_number
        Array[File] genotypes = NGSPipeline.genotypes
        Array[File] imported_variants = NGSPipeline.imported_variants
        Array[File] phased_variants = NGSPipeline.phased_variants
        Array[File] phenotypes = NGSPipeline.phenotypes
        Array[File] read_depths = NGSPipeline.read_depth
        File output_vcf = vcf_file
        File output_vcf_index = vcf_index_file
        File results = ConcatResults.results
    }
}

# ----- TASKS -----

task ExtractGeneIntervals {
    input {
        Array[String] gene_symbols
        File ref_dict
        File monitoring_script
        Boolean no_address = true
        String docker
        Int preemptible_tries
    }

    command <<<
    set -xeo pipefail

    bash ~{monitoring_script} | tee monitoring.log >&2 &

    pypgx create-regions-bed --assembly GRCh38 --add-chr-prefix --genes ~{sep=" " gene_symbols} > unsorted.bed

    gatk BedToIntervalList -I unsorted.bed -O genes.interval_list --SEQUENCE_DICTIONARY ~{ref_dict}

    >>>

    output {
        File interval_list = "genes.interval_list"
    }

  runtime {
    memory: "1 GB"
    cpu: 1
    disks: "local-disk 10 HDD"
    docker: docker
    preemptible: preemptible_tries
    noAddress: no_address
  }
}


task DepthOfCoverage {
    input {
        String base_file_name
        File cram_file
        File cram_index_file
        Array[String] gene_symbols
        File cache_tarball
        File monitoring_script
        Int disk_size = ceil(1.1*size(cram_file, 'GB') + size(cache_tarball, 'GB') + 11)
        Boolean no_address_override = true
        String docker
        Int preemptible_tries
    }
    command <<<
        set -xeo pipefail

        bash ~{monitoring_script} | tee monitoring.log >&2 &

        # When the genome reference is not embedded in the cram, it has to be provided (patch)
        ~{"tar -zxf "+cache_tarball}
        export REF_CACHE=cache/%2s/%2s/ 
        export REF_PATH='.' 

        pypgx prepare-depth-of-coverage ~{base_file_name}.coverage.zip ~{cram_file} --assembly GRCh38 --genes ~{sep=" " gene_symbols}
        pypgx compute-control-statistics --assembly GRCh38 VDR ~{base_file_name}_VDR_coverage.zip ~{cram_file}

    >>>

    output {
        File depth_of_coverage = "~{base_file_name}.coverage.zip"
        File control_statistics = "~{base_file_name}_VDR_coverage.zip"
    }

  runtime {
    memory: "4 GB"
    cpu: 2
    disks: "local-disk " + disk_size + " HDD"
    docker: docker
    preemptible: preemptible_tries
    noAddress: no_address_override
  }
}


task NGSPipeline {
    input {
        String gene_symbol
        File vcf_file
        File vcf_index_file
        File depth_of_coverage
        File control_statistics
        File monitoring_script
        Boolean no_address_override = true
        String docker
        Int preemptible_tries
    }

    command <<<
        set -xeo pipefail

        bash ~{monitoring_script} | tee monitoring.log >&2 &

        bcftools view -f PASS ~{vcf_file} -Oz -o filtered.vcf.gz
        bcftools index -t filtered.vcf.gz

        pypgx run-ngs-pipeline ~{gene_symbol} outputs  --assembly GRCh38 --variants filtered.vcf.gz --depth-of-coverage ~{depth_of_coverage} --control-statistics ~{control_statistics}

        # Some files do not get created, so I use touch to create empty files if they do not exist
        touch outputs/imported-variants.zip
        touch outputs/consolidated-variants.zip
        touch outputs/genotypes.zip
        touch outputs/phenotypes.zip
        touch outputs/alleles.zip
        touch outputs/cnv-calls.zip
        touch outputs/copy-number.zip
        touch outputs/read-depth.zip
        touch outputs/phased-variants.zip

        mv outputs/results.zip results.~{gene_symbol}.zip
        mv outputs/imported-variants.zip imported-variants.~{gene_symbol}.zip
        mv outputs/consolidated-variants.zip consolidated-variants.~{gene_symbol}.zip
        mv outputs/genotypes.zip genotypes.~{gene_symbol}.zip
        mv outputs/phenotypes.zip phenotypes.~{gene_symbol}.zip
        mv outputs/alleles.zip alleles.~{gene_symbol}.zip
        mv outputs/cnv-calls.zip cnv-calls.~{gene_symbol}.zip
        mv outputs/copy-number.zip copy-number.~{gene_symbol}.zip
        mv outputs/read-depth.zip read-depth.~{gene_symbol}.zip
        mv outputs/phased-variants.zip phased-variants.~{gene_symbol}.zip

        # Copy the png images in the subdirs only of the subdir copy-number-profile exists else touch an empty file
        if [ -d outputs/copy-number-profile ]; then
            src=$(ls outputs/copy-number-profile/*.png | head -n 1)
            cp "$src" "copy-number-profile.~{gene_symbol}.png"
        else
            touch "copy-number-profile.~{gene_symbol}.png"
        fi

        if [ -d outputs/allele-fraction-profile ]; then
            src=$(ls outputs/allele-fraction-profile/*.png | head -n 1)
            cp "$src" "allele-fraction-profile.~{gene_symbol}.png"
        else
            touch "allele-fraction-profile.~{gene_symbol}.png"
        fi

    >>>

    output {
        File alleles = "alleles.~{gene_symbol}.zip"
        File cnv_calls = "cnv-calls.~{gene_symbol}.zip"
        File consolidated_variants = "consolidated-variants.~{gene_symbol}.zip"
        File copy_number = "copy-number.~{gene_symbol}.zip"
        File genotypes = "genotypes.~{gene_symbol}.zip"
        File imported_variants = "imported-variants.~{gene_symbol}.zip"
        File phased_variants = "phased-variants.~{gene_symbol}.zip"
        File phenotypes = "phenotypes.~{gene_symbol}.zip"
        File read_depth = "read-depth.~{gene_symbol}.zip"
        File results = "results.~{gene_symbol}.zip"
        File allele_fraction_profile = "allele-fraction-profile.~{gene_symbol}.png"
        File copy_number_profile = "copy-number-profile.~{gene_symbol}.png"
    }

  runtime {
    memory: "16 GB"
    cpu: 2
    disks: "local-disk 10 HDD"
    docker: docker
    preemptible: preemptible_tries
    noAddress: no_address_override
  }
}


task ConcatResults {
    input {
        String base_file_name
        Array[File] result_files
        Array[String] gene_symbols
        File monitoring_script
        Boolean no_address_override = true
        String docker
        Int preemptible_tries
    }

    command <<<
        set -xeo pipefail

        bash ~{monitoring_script} | tee monitoring.log >&2 &

        # Write header line
        echo -e "Symbol\tSampleName\tGenotype\tPhenotype\tHaplotype1\tHaplotype2\tAlternativePhase\tVariantData\tCNV" > ~{base_file_name}.pypgx.tsv

        result_files_path=~{write_lines(result_files)}
        # Concat the contents of the results, with the gene symbol as the first column
        for gene_symbol in ~{sep=' ' gene_symbols}; do
            src=$(grep -w "$gene_symbol" $result_files_path)
            pypgx print-data "$src" | tail -1 | awk -v gs="$gene_symbol" '{print gs"\t"$0}' >> ~{base_file_name}.pypgx.tsv
        done

    >>>

    output {
        File results = "~{base_file_name}.pypgx.tsv"
    }
  runtime {
    memory: "2 GB"
    cpu: 2
    disks: "local-disk 10 HDD"
    docker: docker
    preemptible: preemptible_tries
    noAddress: no_address_override
  }

}