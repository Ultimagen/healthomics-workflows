# STRGenotyper
Alignment-based STR genotype caller using Smith-Waterman alignment

## Inputs

### Required inputs
<p name="STRGenotyper.base_file_name">
        <b>STRGenotyper.base_file_name</b><br />
        <i>String </i> &mdash;
         Prefix for name of all output files <br />
</p>
<p name="STRGenotyper.cram_file">
        <b>STRGenotyper.cram_file</b><br />
        <i>File </i> &mdash;
         Input CRAM file for STR genotyping <br />
</p>
<p name="STRGenotyper.cram_index">
        <b>STRGenotyper.cram_index</b><br />
        <i>File </i> &mdash;
         CRAM index file (.crai) <br />
</p>
<p name="STRGenotyper.reference_genome">
        <b>STRGenotyper.reference_genome</b><br />
        <i>String </i> &mdash;
         Reference genome name (supported: 'hg38', 'hg38_nist_v3_with_decoy'). Automatically loads genome-specific reference files. <br />
</p>

### Optional inputs
<p name="STRGenotyper.variant_catalog">
        <b>STRGenotyper.variant_catalog</b><br />
        <i>File </i> &mdash;
         Variant catalog (json). Example: https://github.com/broadinstitute/str-analysis/blob/main/str_analysis/variant_catalogs/variant_catalog_with_offtargets.GRCh38.json <br />
</p>
<p name="STRGenotyper.ref_padding">
        <b>STRGenotyper.ref_padding</b><br />
        <i>Int </i> &mdash;
         Number of bases to extend around the STR repeat region when building auxiliary references for alignment. Larger values provide more flanking sequence context for accurate alignment. <br />
</p>
<p name="STRGenotyper.min_repeat">
        <b>STRGenotyper.min_repeat</b><br />
        <i>Int </i> &mdash;
         Minimum number of repeat units to include in auxiliary reference sequences <br />
</p>
<p name="STRGenotyper.max_repeat">
        <b>STRGenotyper.max_repeat</b><br />
        <i>Int </i> &mdash;
         Maximum number of repeat units to include in auxiliary reference sequences <br />
</p>
<p name="STRGenotyper.min_score_ratio">
        <b>STRGenotyper.min_score_ratio</b><br />
        <i>Float </i> &mdash;
         Minimum ratio of alignment score to the theoretical maximum score (read_length * match_score). Alignments below this threshold are filtered out. Range: 0.0-1.0, where 1.0 requires perfect alignment. <br />
</p>
<p name="STRGenotyper.spanning_flank_bases">
        <b>STRGenotyper.spanning_flank_bases</b><br />
        <i>Int </i> &mdash;
         Minimum number of bases that must align on each side of the STR repeat region for a read to be considered 'spanning' the locus <br />
</p>
<p name="STRGenotyper.min_mapping_quality">
        <b>STRGenotyper.min_mapping_quality</b><br />
        <i>Int </i> &mdash;
         Minimum mapping quality for reads to be included in analysis <br />
</p>
<p name="STRGenotyper.output_summary_csv">
        <b>STRGenotyper.output_summary_csv</b><br />
        <i>Boolean </i> &mdash;
         Whether to output summary per-locus CSV file. Set to false for large catalogs to reduce I/O. <br />
</p>
<p name="STRGenotyper.is_paired_end">
        <b>STRGenotyper.is_paired_end</b><br />
        <i>Boolean </i> &mdash;
         Enable paired-end mode: reconcile the two mates of each fragment into a single genotyping value (spanning mate wins; else longer estimate) and recover mate-anchored reads. Use for paired-end data. Default: off (single-end). <br />
</p>
<p name="STRGenotyper.pcr_artefact_test">
        <b>STRGenotyper.pcr_artefact_test</b><br />
        <i>Boolean </i> &mdash;
         Per-allele PCR-artefact filter (diploid): drop candidate alleles shorter than the major whose support is noise-like (binomial test), then genotype survivors. Long/expansion alleles kept. Default: on. <br />
</p>
<p name="STRGenotyper.pcr_artefact_rate">
        <b>STRGenotyper.pcr_artefact_rate</b><br />
        <i>Float </i> &mdash;
         Per-read PCR-artefact (noise) rate for the artefact filter, 0 < rate < 1. Default: 0.02. <br />
</p>
<p name="STRGenotyper.pcr_artefact_pvalue">
        <b>STRGenotyper.pcr_artefact_pvalue</b><br />
        <i>Float </i> &mdash;
         Significance threshold for the artefact filter, 0 < pvalue < 1. Default: 0.01. <br />
</p>
<p name="STRGenotyper.report_micro_alleles">
        <b>STRGenotyper.report_micro_alleles</b><br />
        <i>Boolean </i> &mdash;
         Report micro-alleles (e.g. 15.3) for haploid loci when a partial-repeat insertion is present. REPCN stays the integer floor; the micro-allele decimal appears in the genotype (GT) and a new RCMA VCF/BED field. No-op for diploid loci. Default: off. <br />
</p>
<p name="STRGenotyper.micro_allele_consensus_ratio">
        <b>STRGenotyper.micro_allele_consensus_ratio</b><br />
        <i>Float </i> &mdash;
         Minimum fraction of supporting spanning reads required to report a micro-allele decimal. Only used when report_micro_alleles is true. Range 0.0-1.0. <br />
</p>
<p name="STRGenotyper.micro_allele_min_reads">
        <b>STRGenotyper.micro_allele_min_reads</b><br />
        <i>Int </i> &mdash;
         Minimum number of spanning reads supporting the consensus tract length required to report a micro-allele. Guards against low-coverage indel artifacts. Only used when report_micro_alleles is true. Default: 10. <br />
</p>
<p name="STRGenotyper.karyotype">
        <b>STRGenotyper.karyotype</b><br />
        <i>String? </i> &mdash;
         Sample karyotype (XX, XY, X0, XXY, XYY, XXX, XXXY or UNDETERMINED). Only XY makes loci haploid: those on sex_chromosomes outside the genome's PAR regions. Overrides run_ploidy_estimation. <br />
</p>
<p name="STRGenotyper.run_ploidy_estimation">
        <b>STRGenotyper.run_ploidy_estimation</b><br />
        <i>Boolean </i> &mdash;
         Estimate the karyotype from the CRAM (estimate_ploidy --sex-only) when karyotype is not given. Default: false, so every locus is diploid. <br />
</p>
<p name="STRGenotyper.sex_chromosomes">
        <b>STRGenotyper.sex_chromosomes</b><br />
        <i>Array[String] </i> &mdash;
         Sex chromosome names, used for ploidy estimation and haploid calling. Defaults support chr-prefixed and non-prefixed human references. <br />
</p>
</details>


## Outputs
<p name="STRGenotyper.detailed_csv_files">
        <b>STRGenotyper.detailed_csv_files</b><br />
        <i>Array[File]</i><br />
        Detailed per-read alignment results in CSV format, containing alignment scores, repeat counts, and read metadata for each alignment. Empty array if output_detailed_csv=false.
</p>
<p name="STRGenotyper.summary_csv_files">
        <b>STRGenotyper.summary_csv_files</b><br />
        <i>Array[File]</i><br />
        Per-locus summary statistics in CSV format, aggregating alignment results across all reads for each STR locus. Empty array if output_summary_csv=false.
</p>
<p name="STRGenotyper.genotypes_bed">
        <b>STRGenotyper.genotypes_bed</b><br />
        <i>File</i><br />
        Final genotype calls in BED format for visualization in genome browsers (IGV, UCSC). Contains chromosome, start, end, and genotype information
</p>
<p name="STRGenotyper.genotypes_vcf">
        <b>STRGenotyper.genotypes_vcf</b><br />
        <i>File</i><br />
        Final genotype calls in compressed VCF format with per-allele support counts (ADSP, ADFL). Compatible with standard VCF tools.
</p>
<p name="STRGenotyper.genotypes_vcf_index">
        <b>STRGenotyper.genotypes_vcf_index</b><br />
        <i>File</i><br />
        Tabix index for the genotypes VCF file
</p>
<p name="STRGenotyper.ploidy_report">
        <b>STRGenotyper.ploidy_report</b><br />
        <i>File?</i><br />
        Ploidy report with the estimated karyotype (only when run_ploidy_estimation ran)
</p>

<hr />

> Generated using WDL AID (1.0.1)