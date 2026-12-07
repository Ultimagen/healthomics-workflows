version 1.0

struct GlobalVariables {
  String ubuntu_docker
  String broad_gatk_docker
  String ug_call_variants_docker
  String ug_make_examples_docker
  String bcftools_docker
  String monitoring_script
  String segdup_docker
  String ugbio_core_docker
  String ugbio_cnv_docker
  String ugbio_filtering_docker
  String ug_vg_docker
}
workflow Globals {
  input {
  GlobalVariables glob ={
        "ubuntu_docker": "ubuntu:focal",
        "broad_gatk_docker": "broadinstitute/gatk:4.6.0.0",
        "ug_call_variants_docker": "ultimagenomics/ncv:5.0.0",
        "ug_make_examples_docker": "ultimagenomics/make_examples:3.6.2",
        "bcftools_docker": "staphb/bcftools:1.19",
        "monitoring_script": "s3://ultimagen-workflow-resources-us-east-1/monitor_1.2.sh",
        "segdup_docker": "ultimagenomics/parascopy:1.4.0_afc280c",
        "ugbio_core_docker": "ultimagenomics/ugbio_core:1.36.0",
        "ugbio_cnv_docker": "ultimagenomics/ugbio_cnv:1.36.1",
        "ugbio_filtering_docker": "ultimagenomics/ugbio_filtering:1.36.0",
        "ug_vg_docker": "ultimagenomics/vg:master_8aa31bb-bfx"
}
}

  output {
    GlobalVariables global_dockers = glob
  }
}