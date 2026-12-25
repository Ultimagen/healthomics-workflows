version 1.0

struct GlobalVariables {
  String ubuntu_docker
  String ug_gatk_picard_docker
  String broad_gatk_docker
  String ug_sv_assembly_docker
  String monitoring_script
  String ua_docker
  String rematching_docker
  String gridss_docker
  String gripss_docker
  String ugbio_core_docker
  String ugbio_sv_docker
  String ug_vg_docker
}
workflow Globals {
  input {
  GlobalVariables glob ={
        "ubuntu_docker": "ubuntu:focal",
        "ug_gatk_picard_docker": "ultimagenomics/ug_gatk_picard:0.16_fixup",
        "broad_gatk_docker": "broadinstitute/gatk:4.6.0.0",
        "ug_sv_assembly_docker": "ultimagenomics/svassembly:1.1.0",
        "monitoring_script": "s3://ultimagen-workflow-resources-us-east-1/monitor_1.2.sh",
        "ua_docker": "ultimagenomics/alignment:4.1.8",
        "rematching_docker": "ultimagenomics/rematcher:1.2.1",
        "gridss_docker": "ultimagenomics/gridss:1.1.2",
        "gripss_docker": "ultimagenomics/gripss:2.4.2",
        "ugbio_core_docker": "ultimagenomics/ugbio_core:1.37.0",
        "ugbio_sv_docker": "ultimagenomics/ugbio_sv:1.37.0",
        "ug_vg_docker": "ultimagenomics/vg:master_8aa31bb-bfx"
}
}

  output {
    GlobalVariables global_dockers = glob
  }
}