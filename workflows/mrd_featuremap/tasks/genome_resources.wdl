version 1.0

# Auto-generated genome resources file
# Do not edit manually - regenerate using: wdls make-genome-resources target=<target>

struct GenomeResources {
  File mrd_blacklist
  File mrd_exclude_dbsnp_snps
  File mrd_exclude_dbsnp_snps_index
  File mrd_exclude_gnomad_snps
  File mrd_exclude_gnomad_snps_index
  File mrd_include_regions
  File mrd_pon
  File mrd_pon_index
  File mrd_snv_database
  File ref_dict
  File ref_fasta
  File ref_fasta_index
}

workflow GenomeResourcesWorkflow {
  output {
    Map[String, GenomeResources] resources = {
      "hg38": {
        "mrd_blacklist": "s3://ultimagen-workflow-resources-us-east-1/hg38/annotation_intervals/UG_MRD_blacklist_v0.bed",
        "mrd_exclude_dbsnp_snps": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/Homo_sapiens_assembly38.dbsnp138.chr1-22XY.snps.vcf.gz",
        "mrd_exclude_dbsnp_snps_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/Homo_sapiens_assembly38.dbsnp138.chr1-22XY.snps.vcf.gz.tbi",
        "mrd_exclude_gnomad_snps": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.snps.AF_over_1e-3.vcf.gz",
        "mrd_exclude_gnomad_snps_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.snps.AF_over_1e-3.vcf.gz.tbi",
        "mrd_include_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v1.3/ug_hcr.bed",
        "mrd_pon": "s3://ultimagen-workflow-resources-us-east-1/hg38/mrd/pon.version1.vcf.gz",
        "mrd_pon_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/mrd/pon.version1.vcf.gz.tbi",
        "mrd_snv_database": "s3://ultimagen-workflow-resources-us-east-1/hg38/pcawg/pancan.filtered.vcf.gz",
        "ref_dict": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.dict",
        "ref_fasta": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta",
        "ref_fasta_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta.fai"
},
      "hg38_nist_v3_with_decoy": {
        "mrd_blacklist": "s3://ultimagen-workflow-resources-us-east-1/hg38/annotation_intervals/UG_MRD_blacklist_v0.bed",
        "mrd_exclude_dbsnp_snps": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/Homo_sapiens_assembly38.dbsnp138.chr1-22XY.snps.vcf.gz",
        "mrd_exclude_dbsnp_snps_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/Homo_sapiens_assembly38.dbsnp138.chr1-22XY.snps.vcf.gz.tbi",
        "mrd_exclude_gnomad_snps": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.snps.AF_over_1e-3.vcf.gz",
        "mrd_exclude_gnomad_snps_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.snps.AF_over_1e-3.vcf.gz.tbi",
        "mrd_include_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v1.3/ug_hcr.bed",
        "mrd_pon": "s3://ultimagen-workflow-resources-us-east-1/hg38/mrd/pon.version1.vcf.gz",
        "mrd_pon_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/mrd/pon.version1.vcf.gz.tbi",
        "mrd_snv_database": "s3://ultimagen-workflow-resources-us-east-1/hg38/pcawg/pancan.filtered.vcf.gz",
        "ref_dict": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.dict",
        "ref_fasta": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.fasta",
        "ref_fasta_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.fasta.fai"
}
    }
  }
}
