version 1.0

struct GlobalVariables {
  String monitoring_script
  String ugbio_cnv_docker
  String str_genotyper_docker
}
workflow Globals {
  input {
  GlobalVariables glob ={
        "monitoring_script": "s3://ultimagen-workflow-resources-us-east-1/monitor_1.2.sh",
        "ugbio_cnv_docker": "ultimagenomics/ugbio_cnv:1.37.0",
        "str_genotyper_docker": "ultimagenomics/str_genotyper:1.2.2"
}
}

  output {
    GlobalVariables global_dockers = glob
  }
}