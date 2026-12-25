version 1.0

import "structs.wdl" as Structs

task ApplyQualFilters {
  input{
    File input_vcf
    File input_vcf_index
    Int min_variant_quality_hmer_indels
    Int min_variant_quality_exome_hmer_indels
    Int min_variant_quality_non_hmer_indels
    Int min_variant_quality_snps
    String final_vcf_base_name
    File monitoring_script
    String gatk_docker
    String gitc_path
  }
  Int disk_size = ceil(3 * size(input_vcf, "GB") + 1 )
  String output_file = "~{final_vcf_base_name}.annotated.qual_filters.vcf.gz"
  command <<<
    bash ~{monitoring_script} | tee monitoring.log >&2 &

    set -xeo pipefail

    java -XX:GCTimeLimit=50 -XX:GCHeapFreeLimit=10 -Xms10000m \
    -jar ~{gitc_path}/GATK_ultima.jar VariantFiltration \
      -V ~{input_vcf} \
      -O ~{output_file} \
      -filter "QUAL < ~{min_variant_quality_exome_hmer_indels} and VARIANT_TYPE=='h-indel' and not vc.isFiltered() and vc.hasAttribute('EXOME')" \
      --filter-name LowQualHmerIndelsInExome \
      -filter "QUAL < ~{min_variant_quality_hmer_indels} and VARIANT_TYPE=='h-indel' and not vc.isFiltered() and not vc.hasAttribute('EXOME')" \
      --filter-name LowQualHmerIndels \
      -filter "QUAL < ~{min_variant_quality_non_hmer_indels} and VARIANT_TYPE=='non-h-indel' and not vc.isFiltered()" \
      --filter-name LowQualNonHmerIndels \
      -filter "QUAL < ~{min_variant_quality_snps} and VARIANT_TYPE=='snp' and not vc.isFiltered()" \
      --filter-name LowQualSNVs 

  >>>
  runtime {
    memory: "15 GB"
    disks: "local-disk " + ceil(disk_size) + " HDD"
    docker: gatk_docker
    noAddress: true
    maxRetries: 1
  }
   output {
    File monitoring_log = "monitoring.log"
    File output_vcf = output_file
    File output_vcf_index = "~{output_file}.tbi"
  }
}

task ApplyAlleleFrequencyRatioFilter {
  input{
    File input_vcf
    Float af_ratio
    Float? h_indel_vaf_to_pass
    Float? h_indel_vaf_ratio_to_pass
    String final_vcf_base_name
    File monitoring_script
    String ugbio_filtering_docker
    Boolean no_address = true
  }
  Int disk_size = ceil(3 * size(input_vcf, "GB") + 1 )
  String output_file = "~{final_vcf_base_name}.annotated.filt.afRatio.vcf.gz"
  command <<<
    bash ~{monitoring_script} | tee monitoring.log >&2 &
 
    set -xeo pipefail
    filter_low_af_ratio_to_background --af_ratio_threshold ~{af_ratio} \
                                      --new_filter "LowAFRatioToBackground"  \
                                      ~{"--af_ratio_threshold_h_indels " + h_indel_vaf_ratio_to_pass} \
                                      ~{"--tumor_vaf_threshold_h_indels " + h_indel_vaf_to_pass} \
                                      ~{input_vcf} ~{output_file}
    
   >>>
  runtime {
    memory: "4 GB"
    disks: "local-disk " + ceil(disk_size) + " HDD"
    docker: ugbio_filtering_docker
    noAddress: no_address
    maxRetries: 1
  }
   output {
    File monitoring_log = "monitoring.log"
    File output_vcf = output_file
    File output_vcf_index = "~{output_file}.tbi"
  }
}

task RemoveRefCalls {
  input{
    File input_vcf
    String final_vcf_base_name
    File monitoring_script
    String bcftools_docker
    Boolean no_address = true
  }
  Int disk_size = ceil(3 * size(input_vcf, "GB") + 1 )
  String output_file = "~{final_vcf_base_name}.annotated.filt.vcf.gz"

  command <<<
    bash ~{monitoring_script} | tee monitoring.log >&2 &

    set -xeo pipefail

    bcftools view -i 'FILTER!="RefCall"' ~{input_vcf} -Oz -o ~{output_file}
    bcftools index -t ~{output_file}

  >>>
  runtime {
    memory: "4 GB"
    disks: "local-disk " + ceil(disk_size) + " HDD"
    docker: bcftools_docker
    noAddress: no_address
    maxRetries: 1
  }
   output {
    File monitoring_log = "monitoring.log"
    File output_vcf = output_file
    File output_vcf_index = "~{output_file}.tbi"
  }
}

task CallROH {
  input{
    File input_vcf
    File input_vcf_index
    File calling_interval_list
    File roh_blacklist
    Float af_default
    String output_prefix
    File monitoring_script
    String docker
    Boolean no_address = true
  }
  Int disk_size = ceil(3 * size(input_vcf, "GB") + 2)
  String output_file = "~{output_prefix}.roh.tsv"

  command <<<
    bash ~{monitoring_script} | tee monitoring.log >&2 &

    set -xeo pipefail

    marker_filter='FILTER="PASS" && TYPE="snp" && N_ALT=1'

    # Build the ROH calling whitelist: the regions this run called, minus the blacklist.
    gatk IntervalListToBed -I ~{calling_interval_list} -O calling_regions.bed
    bedtools subtract -a calling_regions.bed -b ~{roh_blacklist} | cut -f1-3 > regions.bed

    set +x  # one iteration per region, hundreds of them
    first=1
    : > ~{output_file}
    while read -r line; do
      echo "$line" > region.bed
      bcftools roh --AF-dflt ~{af_default} --include "$marker_filter" \
          --regions-file region.bed --output-type r ~{input_vcf} \
        | awk -v first=$first 'first && /^# RG/ {print} $1=="RG" {print}' >> ~{output_file}
      first=0
    done < regions.bed
    set -x

  >>>
  runtime {
    memory: "4 GB"
    disks: "local-disk " + ceil(disk_size) + " HDD"
    docker: docker
    noAddress: no_address
    maxRetries: 1
  }
   output {
    File monitoring_log = "monitoring.log"
    File roh_tsv = output_file
  }
}

task CalibrateBridgingSnvs {
    input{
        File input_vcf
        File input_vcf_index
        References references
        String final_vcf_base_name
        File monitoring_script
        String ugvc_docker
    }

    Int disk_size = ceil(3 * size(input_vcf, "GB") + size(references.ref_fasta, "GB") + 1 )
    String output_file = "~{final_vcf_base_name}.fix_bridge_snvs.vcf.gz"
    
    command <<<
      bash ~{monitoring_script} | tee monitoring.log >&2 &
      source ~/.bashrc
      conda activate genomics.py3
      set -xeo pipefail
      
      python /VariantCalling/ugvc calibrate_bridging_snvs \
      --vcf ~{input_vcf} \
      --reference ~{references.ref_fasta} \
      --output ~{output_file} 

    >>>
    runtime {
      memory: "4 GB"
      disks: "local-disk " + ceil(disk_size) + " HDD"
      docker: ugvc_docker
      noAddress: true
      maxRetries: 1
    }
    output {
      File monitoring_log = "monitoring.log"
      File output_vcf = output_file
      File output_vcf_index = "~{output_file}.tbi"
  }
}

task SuppressHetOnSexChromosomes {
    input {
        File input_vcf
        File input_vcf_index
        String sample_id
        File par_regions
        File ref_fasta  # REF base for gVCF blocks split at PAR boundaries
        File ref_fasta_index
        Array[String] sex_chromosomes  # contigs converted to haploid outside the PARs
        File? input_hcr  # HCR of a gVCF input: regenerated on the sex chromosomes
        Int hcr_gq_threshold = 20  # same as UGPostProcessing
        # Works for VCF and gVCF (blocks spanning a PAR boundary are split)
        String docker
        Int preemptibles
        File monitoring_script
    }
    # gVCF inputs keep the .g.vcf.gz ending so the VCF and gVCF outputs get different names
    Boolean is_gvcf = basename(input_vcf, ".g.vcf.gz") != basename(input_vcf)
    String output_suffix = if is_gvcf then "haploid_chrXY.g.vcf.gz" else "haploid_chrXY.vcf.gz"
    String output_vcf_name = "~{sample_id}.~{output_suffix}"
    String output_hcr_name = "~{sample_id}.haploid_chrXY.hcr.bed"
    Int vcf_size = ceil(size(input_vcf, "GB"))
    Int disk_size = 2 * vcf_size + ceil(size(ref_fasta, "GB")) + 10

    command <<<
        set -exo pipefail

        bash ~{monitoring_script} | tee monitoring.log >&2 &

        echo "******** Converting non-PAR chrX/Y to haploid genotypes ********"

        convert_haploid_regions \
            --input_vcf ~{input_vcf} \
            --par_regions ~{par_regions} \
            --reference ~{ref_fasta} \
            --sex_chromosomes ~{sep=" " sex_chromosomes} \
            --output_vcf ~{output_vcf_name} \
            ~{"--input_hcr " + input_hcr} ~{if defined(input_hcr) then "--output_hcr " + output_hcr_name + " --hcr_gq_threshold ~{hcr_gq_threshold}" else ""}

        bcftools index -t ~{output_vcf_name}
        echo "******** DONE ********"
    >>>

    output {
        File haploid_vcf = "~{output_vcf_name}"
        File haploid_vcf_index = "~{output_vcf_name}.tbi"
        File? haploid_hcr = "~{output_hcr_name}"
        File monitoring_log = "monitoring.log"
    }

    runtime {
        preemptible: "~{preemptibles}"
        cpu: 2
        memory: "4 GB"
        disks: "local-disk " + disk_size + " HDD"
        docker: docker
      noAddress: true
      maxRetries: 1
    }
}

