version 1.0

struct GlobalVariables {
  String ubuntu_docker
  String ug_gatk_picard_docker
  String broad_gatk_docker
  String ug_call_variants_docker
  String ug_make_examples_docker
  String ug_sv_assembly_docker
  String bcftools_docker
  String monitoring_script
  String ua_docker
  String rematching_docker
  String gridss_docker
  String gripss_docker
  String segdup_docker
  String ugbio_core_docker
  String ugbio_sv_docker
  String ugbio_cnv_docker
  String t1k_docker
  String ugbio_filtering_docker
  String mosdepth_docker
  String pypgx_docker
  String str_genotyper_docker
  String ug_vg_docker
}
workflow Globals {
  input {
  GlobalVariables glob ={
        "ubuntu_docker": "ubuntu:focal",
        "ug_gatk_picard_docker": "ultimagenomics/ug_gatk_picard:0.16_fixup",
        "broad_gatk_docker": "broadinstitute/gatk:4.6.0.0",
        "ug_call_variants_docker": "ultimagenomics/ncv:5.1.0",
        "ug_make_examples_docker": "ultimagenomics/make_examples:3.7.0",
        "ug_sv_assembly_docker": "ultimagenomics/svassembly:1.1.0",
        "bcftools_docker": "staphb/bcftools:1.19",
        "monitoring_script": "s3://ultimagen-workflow-resources-us-east-1/monitor_1.2.sh",
        "ua_docker": "ultimagenomics/alignment:4.1.8",
        "rematching_docker": "ultimagenomics/rematcher:1.2.1",
        "gridss_docker": "ultimagenomics/gridss:1.1.2",
        "gripss_docker": "ultimagenomics/gripss:2.4.2",
        "segdup_docker": "ultimagenomics/parascopy:1.4.0_afc280c",
        "ugbio_core_docker": "ultimagenomics/ugbio_core:1.37.0",
        "ugbio_sv_docker": "ultimagenomics/ugbio_sv:1.37.0",
        "ugbio_cnv_docker": "ultimagenomics/ugbio_cnv:1.37.0",
        "t1k_docker": "ultimagenomics/ugbio_t1k:1.30.0",
        "ugbio_filtering_docker": "ultimagenomics/ugbio_filtering:1.37.0",
        "mosdepth_docker": "quay.io/biocontainers/mosdepth:0.3.14--h87be163_2",
        "pypgx_docker": "ultimagenomics/ugbio_pypgx:1.36.0",
        "str_genotyper_docker": "ultimagenomics/str_genotyper:1.2.2",
        "ug_vg_docker": "ultimagenomics/vg:master_8aa31bb-bfx"
}
}

  output {
    GlobalVariables global_dockers = glob
  }
}