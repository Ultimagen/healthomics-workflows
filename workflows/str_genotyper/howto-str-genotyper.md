# STR Genotyping with Alignment-Based Caller

## Overview

The STR Genotyper workflow performs Short Tandem Repeat (STR) genotyping on whole-genome sequencing (WGS) data using an alignment-based approach. It uses Smith-Waterman alignment to accurately determine repeat lengths at targeted STR loci and generates genotype calls in multiple output formats.

**Key Features:**
- Alignment-based STR length calling using Smith-Waterman alignment
- Support for clinically relevant STR loci (e.g., AFF2, AR, ATN1, ATXN1-10, C9ORF72, etc.)
- Multiple output formats: VCF, BED, and detailed CSV reports
- Configurable quality filtering via alignment score thresholds

## Requirements

### Input Files

1. **CRAM File and Index**
   - WGS reads aligned to the GRCh38 reference genome
   - Must be sorted and duplicate-marked
   - Requires corresponding CRAI index file

2. **Variant Catalog**
   - JSON file containing STR locus definitions
   - Each locus entry includes LocusId, LocusStructure (repeat motif), ReferenceRegion, and VariantType

3. **Reference Genome Files**
   - FASTA file with GRCh38 reference genome
   - FAI index file
   
   **Example (publicly available hg38 reference):**
   ```
   gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta
   gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.fai
   gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dict
   or
   s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta
   s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta.fai
   s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.dict
   ```

### Docker Image

```
337532070941.dkr.ecr.us-east-1.amazonaws.com/str_genotyper:1.2.2
```

### Hardware Requirements

- **CPU**: 2 cores default (configurable via `threads` parameter)
- **Memory**: 4 GB default (can be overridden via `memory_gb_override`)
- **Disk**: Automatically calculated based on input file sizes plus 10 GB overhead

## Variant Catalog Format

The variant catalog is a JSON file containing an array of STR locus definitions. Each locus entry requires the following fields:

| Field | Description | Example |
| ----- | ----------- | ------- |
| LocusId | Unique identifier for the STR locus | "ATN1" |
| LocusStructure | Repeat motif pattern using regex syntax | "(CAG)*" |
| ReferenceRegion | Genomic coordinates (chr:start-end) | "chr12:6936716-6936773" |
| VariantType | Type of variant | "Repeat" |
| Haploid | (Optional) Per-locus haploid override | true/false |

**Example variant catalog entry:**
```json
[
    {
        "LocusId": "ATN1",
        "LocusStructure": "(CAG)*",
        "ReferenceRegion": "chr12:6936716-6936773",
        "VariantType": "Repeat"
    },
    {
        "LocusId": "ATXN7",
        "LocusStructure": "(GCA)*(GCC)+",
        "ReferenceRegion": [
            "chr3:63912684-63912714",
            "chr3:63912714-63912726"
        ],
        "VariantId": [
            "ATXN7",
            "ATXN7_GCC"
        ],
        "VariantType": [
            "Repeat",
            "Repeat"
        ]
    },
    {
        "LocusId": "FMR1",
        "LocusStructure": "(CGG)*",
        "ReferenceRegion": "chrX:147912050-147912110",
        "VariantType": "Repeat",
        "Haploid": true
    }
]
```

### Haploid Loci

By default every locus is diploid. Two inputs make loci haploid (one allele), in this order of precedence:

1. **The catalog `Haploid` field.** `"Haploid": true` makes the locus haploid and `"Haploid": false` keeps it diploid, whatever the karyotype.
2. **The sample's karyotype.** With an `XY` karyotype, a locus is haploid when every one of its reference regions is on a `sex_chromosomes` chromosome and overlaps none of the genome's PAR regions. Every other karyotype, `UNDETERMINED` included, keeps all loci diploid. Give the karyotype with `karyotype`, or set `run_ploidy_estimation` to estimate it from a small sample of the CRAM (`estimate_ploidy --sex-only`, with the genome's chrY low-confidence regions excluded).

## Workflow Steps

### Running via WDL

The STR genotyper is available as a WDL workflow (`str_genotyper.wdl`). Create an inputs JSON file:

```json
{
    "STRGenotyper.base_file_name": "sample_name",
    "STRGenotyper.cram_file": "s3://path/to/sample.cram",
    "STRGenotyper.cram_index": "s3://path/to/sample.cram.crai",
    "STRGenotyper.variant_catalog": "s3://path/to/variant_catalog.json",
    "STRGenotyper.references": {
        "ref_fasta": "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta",
        "ref_fasta_index": "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.fai",
        "ref_dict": "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dict"
    },
    "STRGenotyper.ref_padding": 500,
    "STRGenotyper.min_repeat": 1,
    "STRGenotyper.max_repeat": 100,
    "STRGenotyper.min_score_ratio": 0.85,
    "STRGenotyper.spanning_flank_bases": 5,
    "STRGenotyper.min_mapping_quality": 1,
    "STRGenotyper.threads": 2,
    "STRGenotyper.is_paired_end": false,
    "STRGenotyper.pcr_artefact_test": true,
    "STRGenotyper.pcr_artefact_rate": 0.02,
    "STRGenotyper.pcr_artefact_pvalue": 0.01,
    "STRGenotyper.report_micro_alleles": false,
    "STRGenotyper.micro_allele_consensus_ratio": 0.8,
    "STRGenotyper.micro_allele_min_reads": 10,
    "STRGenotyper.run_ploidy_estimation": true
}
```

For **paired-end** data set `"STRGenotyper.is_paired_end": true` (or use the `PE`
use case): the two mates of a fragment are reconciled into one genotyping value.
The per-allele **PCR-artefact filter** (`pcr_artefact_test`) is on by default for
diploid calling and removes spurious short alleles; set it to `false` to disable.

### Running via Command Line

The underlying tool can be run directly using:

```bash
python -m alignment_str_len_caller.main \
    --cram-file sample.cram \
    --cram-index sample.cram.crai \
    --reference Homo_sapiens_assembly38.fasta \
    --reference-index Homo_sapiens_assembly38.fasta.fai \
    --variant-catalog variant_catalog.json \
    --ref-padding 500 \
    --min-repeat 1 \
    --max-repeat 100 \
    --min-score-ratio 0.85 \
    --spanning-flank-bases 5 \
    --min-mapping-quality 1 \
    --threads 2 \
    --output-dir ./results \
    --output-prefix sample_name
```

## Parameters

| Parameter | Default | Description |
| --------- | ------- | ----------- |
| ref_padding | 500 | Number of bases to extend around the STR repeat region when building auxiliary references for alignment |
| min_repeat | 1 | Minimum number of repeat units to include in auxiliary reference sequences |
| max_repeat | 100 | Maximum number of repeat units to include in auxiliary reference sequences |
| min_score_ratio | 0.85 | Minimum ratio of alignment score to theoretical maximum (0.0-1.0). Lower values allow more alignments; 1.0 requires perfect alignment |
| spanning_flank_bases | 5 | Minimum number of bases that must align on each side of the STR repeat region for a read to be considered "spanning" |
| min_mapping_quality | 1 | Minimum mapping quality for reads to be included in analysis |
| threads | 2 | Number of threads for parallel processing |
| output_detailed_csv | true | Whether to output detailed per-read CSV file. Set to false for large catalogs to reduce I/O |
| output_summary_csv | true | Whether to output summary per-locus CSV file. Set to false for large catalogs to reduce I/O |
| is_paired_end | false | Enable paired-end mode: reconcile the two mates of each fragment into one genotyping value (spanning mate wins) and recover mate-anchored reads. Use for paired-end data |
| pcr_artefact_test | true | Per-allele PCR-artefact filter (diploid): drop candidate alleles shorter than the major allele whose support is noise-like, then genotype survivors. Long/expansion alleles are never pruned. No-op for haploid loci |
| pcr_artefact_rate | 0.02 | Per-read PCR-artefact (noise) rate for the artefact filter, 0 < rate < 1. Only used when `pcr_artefact_test` is true |
| pcr_artefact_pvalue | 0.01 | Significance threshold for the artefact filter, 0 < pvalue < 1. Only used when `pcr_artefact_test` is true |
| report_micro_alleles | false | Report micro-alleles (e.g. `15.3`) for haploid loci when a partial-repeat insertion is present. `REPCN` stays the integer floor; the decimal appears in `GT` and a new `RCMA` field. No-op for diploid loci. See [Micro-Alleles](#micro-alleles-haploid-loci) |
| micro_allele_consensus_ratio | 0.8 | Minimum fraction of supporting spanning reads required to report a micro-allele decimal. Only used when `report_micro_alleles` is true |
| micro_allele_min_reads | 10 | Minimum number of spanning reads supporting the consensus tract length required to report a micro-allele. Guards against low-coverage indel artifacts. Only used when `report_micro_alleles` is true |
| karyotype | none | Sample karyotype (`XX`, `XY`, `X0`, `XXY`, `XYY`, `XXX`, `XXXY`, `UNDETERMINED`). Only `XY` makes loci haploid: those on `sex_chromosomes` outside the PAR regions. Overrides `run_ploidy_estimation`. See [Haploid Loci](#haploid-loci) |
| run_ploidy_estimation | false | Estimate the karyotype from the CRAM when `karyotype` is not given. Without either, every locus is diploid |
| sex_chromosomes | `["chrX", "chrY", "X", "Y"]` | Sex chromosome names for ploidy estimation and haploid calling |

## Micro-Alleles (Haploid Loci)

A **micro-allele** is a repeat count with a partial-repeat remainder, written `N.r`
([ISOGG](https://isogg.org/wiki/Micro-allele)/forensic notation) where `r` is the number of
leftover base pairs beyond the last complete repeat unit (`0 <= r < period`). For example,
a period-4 locus with a measured repeat tract of 63 bp is `63 // 4 = 15`
complete units plus `63 % 4 = 3` leftover bp → **`15.3`**.

## Output Files

The workflow generates the following output files:

| File | Format | Description |
| ---- | ------ | ----------- |
| `{sample}_detailed.csv` | CSV | Per-read alignment results containing alignment scores, repeat counts, and read metadata (optional, controlled by `output_detailed_csv`) |
| `{sample}_summary.csv` | CSV | Per-locus summary statistics aggregated from detailed results (optional, controlled by `output_summary_csv`) |
| `{sample}_genotypes.bed` | BED | Final genotype calls for visualization in genome browsers (IGV, UCSC) |
| `{sample}_genotypes.vcf.gz` | VCF | Final genotype calls with per-allele support counts (ADSP, ADFL) |
| `{sample}_genotypes.vcf.gz.tbi` | TBI | Tabix index for the VCF file |
| `{sample}.ploidy_report.txt` | TXT | Ploidy report with the estimated karyotype (only when `run_ploidy_estimation` ran) |

> **Note:** For large variant catalogs, the detailed and summary CSV files can be very large and time-consuming to write. Set `output_detailed_csv` and/or `output_summary_csv` to `false` to skip generating these files and improve performance.

### Interpreting Results

The VCF output contains genotype calls with the following INFO/FORMAT fields:
- **ADSP**: Allele depth from spanning reads (reads that fully span the STR region)
- **ADFL**: Allele depth from flanking reads
- **RCMA**: (Optional, haploid only) Repeat Count Micro-Allele — the repeat count with a partial-repeat decimal (e.g. `15.3`), present only when `report_micro_alleles` is enabled and a micro-allele is detected. See [Micro-Alleles](#micro-alleles-haploid-loci)

The BED file can be loaded directly into genome browsers for visual inspection of STR calls alongside aligned reads.

## Clinically Relevant STR Loci

The variant catalog can include loci associated with various repeat expansion disorders:

| Gene | Associated Condition |
| ---- | -------------------- |
| AFF2 | Fragile XE syndrome |
| AR | Spinal and bulbar muscular atrophy |
| ATN1 | Dentatorubral-pallidoluysian atrophy |
| ATXN1-10 | Spinocerebellar ataxias |
| C9ORF72 | ALS/Frontotemporal dementia |
| FMR1 | Fragile X syndrome |
| HTT | Huntington disease |
| DMPK | Myotonic dystrophy type 1 |

