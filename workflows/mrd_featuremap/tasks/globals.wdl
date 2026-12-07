version 1.0

struct GlobalVariables {
  String ubuntu_docker
  String bcftools_docker
  String monitoring_script
  String ugbio_core_docker
  String ugbio_mrd_docker
  String ugbio_featuremap_docker
  String mosdepth_docker
}
workflow Globals {
  input {
  GlobalVariables glob ={
        "ubuntu_docker": "ubuntu:focal",
        "bcftools_docker": "staphb/bcftools:1.19",
        "monitoring_script": "s3://ultimagen-workflow-resources-us-east-1/monitor_1.2.sh",
        "ugbio_core_docker": "ultimagenomics/ugbio_core:1.36.0",
        "ugbio_mrd_docker": "ultimagenomics/ugbio_mrd:1.36.0",
        "ugbio_featuremap_docker": "ultimagenomics/ugbio_featuremap:1.28.0",
        "mosdepth_docker": "quay.io/biocontainers/mosdepth:0.3.14--h87be163_2"
}
}

  output {
    GlobalVariables global_dockers = glob
  }
}