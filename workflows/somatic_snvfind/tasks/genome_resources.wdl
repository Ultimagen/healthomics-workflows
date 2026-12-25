version 1.0

# Auto-generated genome resources file
# Do not edit manually - regenerate using: wdls make-genome-resources target=<target>

struct GenomeResources {
  File ref_dict
  File ref_fasta
  File ref_fasta_index
  File srsnv_dbsnp_bcf
  File srsnv_dbsnp_bcf_index
  File srsnv_gnomad_bcf
  File srsnv_gnomad_bcf_index
  File srsnv_scatter_interval_list
  File srsnv_ug_hcr
  File srsnv_ug_hcr_index
  File tandem_repeats_bed
}

workflow GenomeResourcesWorkflow {
  output {
    Map[String, GenomeResources] resources = {
      "hg38": {
        "ref_dict": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.dict",
        "ref_fasta": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta",
        "ref_fasta_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta.fai",
        "srsnv_dbsnp_bcf": "s3://ultimagen-workflow-resources-us-east-1/hg38/Homo_sapiens_assembly38.dbsnp138.bcf",
        "srsnv_dbsnp_bcf_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/Homo_sapiens_assembly38.dbsnp138.bcf.csi",
        "srsnv_gnomad_bcf": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.bcf",
        "srsnv_gnomad_bcf_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.bcf.csi",
        "srsnv_scatter_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/wgs_calling_regions.without_encode_blacklist.hg38.interval_list",
        "srsnv_ug_hcr": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v3.1/ug_hcr.bed.gz",
        "srsnv_ug_hcr_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v3.1/ug_hcr.bed.gz.tbi",
        "tandem_repeats_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/tandem_repeats.hg38.fai_sorted.bed"
},
      "hg38_nist_v3_with_decoy": {
        "ref_dict": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.dict",
        "ref_fasta": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.fasta",
        "ref_fasta_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.fasta.fai",
        "srsnv_dbsnp_bcf": "s3://ultimagen-workflow-resources-us-east-1/hg38/Homo_sapiens_assembly38.dbsnp138.bcf",
        "srsnv_dbsnp_bcf_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/Homo_sapiens_assembly38.dbsnp138.bcf.csi",
        "srsnv_gnomad_bcf": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.bcf",
        "srsnv_gnomad_bcf_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.bcf.csi",
        "srsnv_scatter_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/annotation_intervals/wgs_calling_regions.without_encode_blacklist.interval_list",
        "srsnv_ug_hcr": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v3.1/ug_hcr.bed.gz",
        "srsnv_ug_hcr_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v3.1/ug_hcr.bed.gz.tbi",
        "tandem_repeats_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/tandem_repeats.hg38.fai_sorted.bed"
}
    }
  }
}
