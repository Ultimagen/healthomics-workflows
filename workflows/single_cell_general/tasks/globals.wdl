version 1.0

struct GlobalVariables {
  String ubuntu_docker
  String monitoring_script
  String reference_cache_tarball
  String ua_docker
  String trimmer_docker
  String star_docker
  String sorter_docker
  String single_cell_qc_docker
  String ugbio_core_docker
  String ug_vg_docker
}
workflow Globals {
  input {
  GlobalVariables glob ={
        "ubuntu_docker": "ubuntu:focal",
        "monitoring_script": "s3://ultimagen-workflow-resources-us-east-1/monitor_1.2.sh",
        "reference_cache_tarball": "s3://ultimagen-workflow-resources-us-east-1/reference_cache/v1/cache.tar.gz",
        "ua_docker": "ultimagenomics/alignment:4.1.8",
        "trimmer_docker": "ultimagenomics/trimmer:2.3.7",
        "star_docker": "ultimagenomics/star:2.7.10a",
        "sorter_docker": "ultimagenomics/sorter:1.6.12",
        "single_cell_qc_docker": "ultimagenomics/ugbio_single_cell:1.28.0",
        "ugbio_core_docker": "ultimagenomics/ugbio_core:1.36.0",
        "ug_vg_docker": "ultimagenomics/vg:master_8aa31bb-bfx"
}
}

  output {
    GlobalVariables global_dockers = glob
  }
}