version 1.0

# Auto-generated genome resources file
# Do not edit manually - regenerate using: wdls make-genome-resources target=<target>

struct GenomeResources {
  File calling_interval_list_without_artefacts
  File cnv_normalization_cohort
  File coverage_collection_interval_list
  File efficient_dv_target_intervals
  File exome_intervals
  File giab_low_mappability_bed
  File giab_segmental_duplications_bed
  File? mrd_blacklist
  File? mrd_exclude_dbsnp_snps
  File? mrd_exclude_dbsnp_snps_index
  File? mrd_exclude_gnomad_snps
  File? mrd_exclude_gnomad_snps_index
  File? mrd_include_regions
  File? mrd_pon
  File? mrd_pon_index
  File? mrd_snv_database
  File par_regions
  File ploidy_exclude_regions
  File ref_alt
  File ref_dict
  File ref_fasta
  File ref_fasta_index
  File roh_blacklist
  File segdup_homology_table
  File segdup_homology_table_index
  File? srsnv_dbsnp_bcf
  File? srsnv_dbsnp_bcf_index
  File? srsnv_featuremap_bed
  File? srsnv_gnomad_bcf
  File? srsnv_gnomad_bcf_index
  File? srsnv_ref_trinuc_freq
  File? srsnv_scatter_interval_list
  File? srsnv_training_interval_list
  File? srsnv_ug_hcr
  File? srsnv_ug_hcr_index
  File sv_blacklist
  File? tandem_repeats_bed
  File trim_align_sort_coverage_intervals
  File ua_index
}

workflow GenomeResourcesWorkflow {
  output {
    Map[String, GenomeResources] resources = {
      "hg38": {
        "calling_interval_list_without_artefacts": "s3://ultimagen-workflow-resources-us-east-1/sv/wgs_calling_regions.hg38_no_cytoBandIdeo_acen.interval_list",
        "cnv_normalization_cohort": "s3://ultimagen-workflow-resources-us-east-1/hg38/germline_CNV_cohort/pe_v1.0/solaris_max_pe_66samples_cohort_v1.0.hg38.ReadsCount.parquet",
        "coverage_collection_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/wgs_coverage_regions.hg38.interval_list",
        "efficient_dv_target_intervals": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/wgs_calling_regions.hg38.interval_list",
        "exome_intervals": "s3://ultimagen-workflow-resources-us-east-1/hg38/annotation_intervals/exome.twist.bed",
        "giab_low_mappability_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/giab-stratificatons/mappability/GRCh38_lowmappabilityall.bed.gz",
        "giab_segmental_duplications_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/giab-stratificatons/SegmentalDuplications/GRCh38_segdups.bed.gz",
        "mrd_blacklist": "s3://ultimagen-workflow-resources-us-east-1/hg38/annotation_intervals/UG_MRD_blacklist_v0.bed",
        "mrd_exclude_dbsnp_snps": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/Homo_sapiens_assembly38.dbsnp138.chr1-22XY.snps.vcf.gz",
        "mrd_exclude_dbsnp_snps_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/Homo_sapiens_assembly38.dbsnp138.chr1-22XY.snps.vcf.gz.tbi",
        "mrd_exclude_gnomad_snps": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.snps.AF_over_1e-3.vcf.gz",
        "mrd_exclude_gnomad_snps_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.snps.AF_over_1e-3.vcf.gz.tbi",
        "mrd_include_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v1.3/ug_hcr.bed",
        "mrd_pon": "s3://ultimagen-workflow-resources-us-east-1/hg38/mrd/pon.version1.vcf.gz",
        "mrd_pon_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/mrd/pon.version1.vcf.gz.tbi",
        "mrd_snv_database": "s3://ultimagen-workflow-resources-us-east-1/hg38/pcawg/pancan.filtered.vcf.gz",
        "par_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/par_regions.hg38.bed",
        "ploidy_exclude_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/ploidy/chrY_low_confidence_regions.hg38.bed",
        "ref_alt": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta.64.alt",
        "ref_dict": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.dict",
        "ref_fasta": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta",
        "ref_fasta_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta.fai",
        "roh_blacklist": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38-blacklist.v2.bed",
        "segdup_homology_table": "s3://ultimagen-workflow-resources-us-east-1/hg38/segmental_duplications/hg38.bed.gz",
        "segdup_homology_table_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/segmental_duplications/hg38.bed.gz.tbi",
        "srsnv_dbsnp_bcf": "s3://ultimagen-workflow-resources-us-east-1/hg38/Homo_sapiens_assembly38.dbsnp138.bcf",
        "srsnv_dbsnp_bcf_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/Homo_sapiens_assembly38.dbsnp138.bcf.csi",
        "srsnv_featuremap_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/wgs_calling_regions.without_encode_blacklist.hg38.bed",
        "srsnv_gnomad_bcf": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.bcf",
        "srsnv_gnomad_bcf_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.bcf.csi",
        "srsnv_ref_trinuc_freq": "s3://ultimagen-workflow-resources-us-east-1/single_read_snv/ref_trinuc_freq.csv",
        "srsnv_scatter_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/wgs_calling_regions.without_encode_blacklist.hg38.interval_list",
        "srsnv_training_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/annotation_intervals/wgs_calling_regions.without_encode_blacklist.hg38.chr1_22.interval_list",
        "srsnv_ug_hcr": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v3.1/ug_hcr.bed.gz",
        "srsnv_ug_hcr_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v3.1/ug_hcr.bed.gz.tbi",
        "sv_blacklist": "s3://ultimagen-workflow-resources-us-east-1/sv/gridss/ENCFF356LFX.bed",
        "tandem_repeats_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/tandem_repeats.hg38.fai_sorted.bed",
        "trim_align_sort_coverage_intervals": "s3://ultimagen-workflow-resources-us-east-1/interval_lists/coverage_intervals.hg38.tar.gz",
        "ua_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/UA/b38-v45-79372c0.uai"
},
      "hg38_nist_v3_with_decoy": {
        "calling_interval_list_without_artefacts": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/wgs_calling_regions.hg38_no_cytoBandIdeo_acen.interval_list",
        "cnv_normalization_cohort": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/germline_CNV_cohort/pe_v1.0/solaris_max_pe_66samples_cohort_v1.0.GIABv3_hs38d1.ReadsCount.parquet",
        "coverage_collection_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/wgs_coverage_regions.hg38.interval_list",
        "efficient_dv_target_intervals": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/wgs_calling_regions.hg38.interval_list",
        "exome_intervals": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/annotation_intervals/exome.twist.bed",
        "giab_low_mappability_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/giab-stratificatons/mappability/GRCh38_lowmappabilityall.bed.gz",
        "giab_segmental_duplications_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/giab-stratificatons/SegmentalDuplications/GRCh38_segdups.bed.gz",
        "mrd_blacklist": "s3://ultimagen-workflow-resources-us-east-1/hg38/annotation_intervals/UG_MRD_blacklist_v0.bed",
        "mrd_exclude_dbsnp_snps": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/Homo_sapiens_assembly38.dbsnp138.chr1-22XY.snps.vcf.gz",
        "mrd_exclude_dbsnp_snps_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/Homo_sapiens_assembly38.dbsnp138.chr1-22XY.snps.vcf.gz.tbi",
        "mrd_exclude_gnomad_snps": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.snps.AF_over_1e-3.vcf.gz",
        "mrd_exclude_gnomad_snps_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.snps.AF_over_1e-3.vcf.gz.tbi",
        "mrd_include_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v1.3/ug_hcr.bed",
        "mrd_pon": "s3://ultimagen-workflow-resources-us-east-1/hg38/mrd/pon.version1.vcf.gz",
        "mrd_pon_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/mrd/pon.version1.vcf.gz.tbi",
        "mrd_snv_database": "s3://ultimagen-workflow-resources-us-east-1/hg38/pcawg/pancan.filtered.vcf.gz",
        "par_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/par_regions.hg38.bed",
        "ploidy_exclude_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/ploidy/chrY_low_confidence_regions.hg38.bed",
        "ref_alt": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.fasta.alt",
        "ref_dict": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.dict",
        "ref_fasta": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.fasta",
        "ref_fasta_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1.fasta.fai",
        "roh_blacklist": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38-blacklist.v2.bed",
        "segdup_homology_table": "s3://ultimagen-workflow-resources-us-east-1/hg38/segmental_duplications/hg38.bed.gz",
        "segdup_homology_table_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/segmental_duplications/hg38.bed.gz.tbi",
        "srsnv_dbsnp_bcf": "s3://ultimagen-workflow-resources-us-east-1/hg38/Homo_sapiens_assembly38.dbsnp138.bcf",
        "srsnv_dbsnp_bcf_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/Homo_sapiens_assembly38.dbsnp138.bcf.csi",
        "srsnv_featuremap_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/wgs_calling_regions.without_encode_blacklist.hg38.bed",
        "srsnv_gnomad_bcf": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.bcf",
        "srsnv_gnomad_bcf_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/somatic/af-only-gnomad.hg38.bcf.csi",
        "srsnv_ref_trinuc_freq": "s3://ultimagen-workflow-resources-us-east-1/single_read_snv/ref_trinuc_freq.csv",
        "srsnv_scatter_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/annotation_intervals/wgs_calling_regions.without_encode_blacklist.interval_list",
        "srsnv_training_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/annotation_intervals/wgs_calling_regions.without_encode_blacklist.chr1_22.interval_list",
        "srsnv_ug_hcr": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v3.1/ug_hcr.bed.gz",
        "srsnv_ug_hcr_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/UG-High-Confidence-Regions/v3.1/ug_hcr.bed.gz.tbi",
        "sv_blacklist": "s3://ultimagen-workflow-resources-us-east-1/sv/gridss/ENCFF356LFX.bed",
        "tandem_repeats_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/tandem_repeats.hg38.fai_sorted.bed",
        "trim_align_sort_coverage_intervals": "s3://ultimagen-workflow-resources-us-east-1/interval_lists/coverage_intervals.hg38.tar.gz",
        "ua_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/v3_hs38d1/GRCh38_GIABv3_hs38d1-v45-79372c0.uai"
},
      "hg38_no_alt": {
        "calling_interval_list_without_artefacts": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/wgs_calling_regions.hg38_no_cytoBandIdeo_acen.interval_list",
        "cnv_normalization_cohort": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/germline_CNV_cohort/pe_v1.0/solaris_max_pe_66samples_cohort_v1.0.hg38_no_alt.ReadsCount.parquet",
        "coverage_collection_interval_list": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/wgs_coverage_regions.hg38_no_alt.interval_list",
        "efficient_dv_target_intervals": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/wgs_calling_regions.hg38_no_alt.interval_list",
        "exome_intervals": "s3://ultimagen-workflow-resources-us-east-1/hg38/annotation_intervals/exome.twist.bed",
        "giab_low_mappability_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/giab-stratificatons/mappability/GRCh38_lowmappabilityall.bed.gz",
        "giab_segmental_duplications_bed": "s3://ultimagen-workflow-resources-us-east-1/hg38/giab-stratificatons/SegmentalDuplications/GRCh38_segdups.bed.gz",
        "par_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/par_regions.hg38.bed",
        "ploidy_exclude_regions": "s3://ultimagen-workflow-resources-us-east-1/hg38/v0/ploidy/chrY_low_confidence_regions.hg38.bed",
        "ref_alt": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/empty_file",
        "ref_dict": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/GCA_000001405.15_GRCh38_no_alt_analysis_set.dict",
        "ref_fasta": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna",
        "ref_fasta_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai",
        "roh_blacklist": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38-blacklist.v2.bed",
        "segdup_homology_table": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/segmental_duplications/hg38_no_alt.bed.gz",
        "segdup_homology_table_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/segmental_duplications/hg38_no_alt.bed.gz.tbi",
        "sv_blacklist": "s3://ultimagen-workflow-resources-us-east-1/sv/gridss/ENCFF356LFX.bed",
        "trim_align_sort_coverage_intervals": "s3://ultimagen-workflow-resources-us-east-1/interval_lists/coverage_intervals.hg38.tar.gz",
        "ua_index": "s3://ultimagen-workflow-resources-us-east-1/hg38/hg38_no_alt/hg38_no_alt_v45.uai"
}
    }
  }
}
