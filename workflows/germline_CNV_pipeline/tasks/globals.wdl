version 1.0

struct GlobalVariables {
  String ubuntu_docker
  String broad_gatk_docker
  String bcftools_docker
  String monitoring_script
  String ugbio_core_docker
  String ugbio_cnv_docker
  String ugbio_filtering_docker
  String mosdepth_docker
}
workflow Globals {
  input {
  GlobalVariables glob ={
        "ubuntu_docker": "ubuntu:focal",
        "broad_gatk_docker": "broadinstitute/gatk:4.6.0.0",
        "bcftools_docker": "staphb/bcftools:1.19",
        "monitoring_script": "s3://ultimagen-workflow-resources-us-east-1/monitor_1.2.sh",
        "ugbio_core_docker": "ultimagenomics/ugbio_core:1.36.0",
        "ugbio_cnv_docker": "ultimagenomics/ugbio_cnv:1.36.1",
        "ugbio_filtering_docker": "ultimagenomics/ugbio_filtering:1.36.0",
        "mosdepth_docker": "quay.io/biocontainers/mosdepth:0.3.14--h87be163_2"
}
}

  output {
    GlobalVariables global_dockers = glob
  }
}