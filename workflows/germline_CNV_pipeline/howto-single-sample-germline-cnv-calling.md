# Single sample germline CNV Calling

CNV calling pipeline to detect CNVs from the read depth of a single sample, without a cohort.
It runs:
1. read depth - using [mosdepth](https://github.com/brentp/mosdepth)
2. depth CNV calling, with split-read candidates (and discordant-pair candidates on paired-end data)
3. (Optional) cn.mops pipeline - using [cn.mops](https://github.com/Ultimagen/cn.mops), its calls added as candidates
4. CNV candidates annotation with split-read and discordant-pair evidence, breakpoint refinement, ML filtering and merging of overlapping calls
5. (Optional) SV call integration - can merge with SV calls from [GRIDSS pipeline](https://github.com/Ultimagen/healthomics-workflows/tree/main/workflows/structural_variant_pipeline)

Outputs: 
- cnmops_cnv_calls_bed : cn.mops cnv calls in bed format (only with run_cnmops)
- depth_cnv_calls_vcf : depth cnv calls in vcf format
- depth_coverage : read depth of the sample in 100 bp windows
- combined_cnv_calls_bed : combined cnv calls in bed format
- combined_cnv_calls_vcf : combined cnv calls in vcf format

## Workflow Overview
The pipeline takes a single sample aligned file (bam/cram). No cohort is needed: the sample's read depth is normalized
on the sample itself (GC correction fitted on its own clean autosomal windows), and only a static per-reference
annotation is used to skip assembly gaps and extreme-GC windows and to weight segmental duplications and
low-mappability sequence by their own noise.
Copy number is segmented with a change-point search, segments are called as losses or gains, and same-direction calls
are merged so that each event is reported once; calls do not cross assembly gaps (centromeres) or the edges of the
pseudoautosomal regions. Clusters of split-read junctions add the short events depth alone misses, and on paired-end
data (`is_paired_end`) so do clusters of discordant read pairs. With `run_cnmops`, the cn.mops calls the depth caller
misses are added as candidates too.
The CNV calls are returned in bed and vcf format. 

## Requirements

The workflow assume that you have the following files: 
1. BAM/CRAM - an aligned, sorted, duplicate marked UG BAM/CRAM file.

### Files required for the analysis (download locally)
The following required files are publicly available:

    s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta
    s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta.fai

The GIAB v3 stratification files used to build the reference annotation (GRCh38 coordinates, used for all hg38 genomes):

    s3://ultimagen-workflow-resources-us-east-1/hg38/giab-stratificatons/mappability/GRCh38_lowmappabilityall.bed.gz
    s3://ultimagen-workflow-resources-us-east-1/hg38/giab-stratificatons/SegmentalDuplications/GRCh38_segdups.bed.gz

For b37 (GRCh37 coordinates):

    s3://ultimagen-workflow-resources-us-east-1/hg19/giab-stratifications/mappability/GRCh37_lowmappabilityall.bed.gz
    s3://ultimagen-workflow-resources-us-east-1/hg19/giab-stratifications/SegmentalDuplications/GRCh37_segdups.bed.gz

Only for the optional cn.mops (`run_cnmops`): the cohort reads count matrix for the default `hg38` genome is:

    s3://ultimagen-workflow-resources-us-east-1/hg38/germline_CNV_cohort/pe_v1.0/solaris_max_pe_66samples_cohort_v1.0.hg38.ReadsCount.parquet

The ploidy files are genome independent - the same files are used for every reference genome,
since all cohorts were built with the same sample order:

    s3://ultimagen-workflow-resources-us-east-1/hg38/germline_CNV_cohort/pe_v1.0/solaris_max_pe_66samples_cohort_v1.0.plus_female.ploidy
    s3://ultimagen-workflow-resources-us-east-1/hg38/germline_CNV_cohort/pe_v1.0/solaris_max_pe_66samples_cohort_v1.0.plus_male.ploidy
	
ML filtering model can be found here (single-end and paired-end data: decision threshold 28): 
    
    s3://ultimagen-workflow-resources-us-east-1/filtering_models/cnv_filtering_model_v2.1.0.pkl

## Generating Germline CNV calls for a single sample

In the pipeline we call CNVs from the read depth of the sample, add short candidates from split reads (and discordant read pairs on paired-end data), and optionally from cn.mops. The candidates are annotated with the split reads and discordant pairs that support their breakpoints, and the breakpoints are refined to split-read junctions. 

Finally, we apply an ML model to filter candidates according to the length, copy number, depth, the tool that proposed the candidate and the split-read and discordant-pair support.

### Installation
* for running the depth caller, the optional cn.mops, and post processing use ugbio_cnv docker: <br>
	Pull **ugbio_cnv** docker image :
	```
	docker pull ultimagenomics/ugbio_cnv:1.37.0
	```
	Run docker in interactive mode:
	```
	docker run -it -v /data:/data ultimagenomics/ugbio_cnv:1.37.0 /bin/bash
	```
* for the read depth use mosdepth docker:
	```
	docker pull quay.io/biocontainers/mosdepth:0.3.14--h87be163_2
	```
for latest docker version please see : (https://github.com/Ultimagen/healthomics-workflows/blob/main/workflows/germline_CNV_pipeline/tasks/globals.wdl)


* For running ML-based filtering - use **ugbio_filtering** docker image.
	```
	docker pull ultimagenomics/ugbio_filtering:1.37.0
	```
	Run docker in interactive mode:
	```
	docker run -it -v /data:/data ultimagenomics/ugbio_filtering:1.37.0 /bin/bash
	```	


### Reference annotation
GC and N fraction from the reference, and the fraction of each 100 bp window in low-mappability regions and
segmental duplications (ugbio_cnv docker, ~4 minutes, ~5 GB memory). It depends only on the reference, so it can be
built once and reused:
```
build_depth_annotation \
    --reference-fasta Homo_sapiens_assembly38.fasta \
    --bed lowmap=GRCh38_lowmappabilityall.bed.gz segdup=GRCh38_segdups.bed.gz \
    --output Homo_sapiens_assembly38.depth_annotation.100bp.parquet
```

### Read depth
100 bp windows, all reads and reads with MAPQ >= 20 (mosdepth docker):
```
mosdepth -t 2 -n -b 100 -f Homo_sapiens_assembly38.fasta -Q 0 {sample_name}.q0 {input_cram}
mosdepth -t 2 -n -b 100 -f Homo_sapiens_assembly38.fasta -Q 20 {sample_name}.q20 {input_cram}
```

### Depth CNV calls
```
call_depth_cnvs \
    --depth-mq0 {sample_name}.q0.regions.bed.gz \
    --depth-mq20 {sample_name}.q20.regions.bed.gz \
    --annotation Homo_sapiens_assembly38.depth_annotation.100bp.parquet \
    --sample-name {sample_name_in_cram} \
    --fasta-index Homo_sapiens_assembly38.fasta.fai \
    --par-bed par_regions.hg38.bed \
    --output-vcf {sample_name}.depth.vcf.gz
```
`--sample-name` is the name of the VCF's sample column. Any name works, but to merge the calls with SV calls (see
below) it must be the sample name in the SV VCF, which is the CRAM's `@RG SM`.

The sex chromosomes are inferred from the depth: the median depth of the unique chrX and chrY sequence relative to the
autosomes gives the number of copies (one chrX copy: chrX is haploid, two: diploid; chrY is haploid when present and
not called otherwise). If the depth is ambiguous, chrX and chrY are not called. Add `--sex male` or `--sex female` to
set it instead. In a male, the chrX pseudoautosomal regions (`--par-bed`, the `par_regions` genome resource) keep 2
copies: the reference masks their chrY copy, so all their reads map to chrX. The result is written to the VCF header (`##depth_cnv_karyotype`), and the split-read step reads it
from the depth VCF.

### Split-read candidates
```
split_read_cnv_candidates \
    --alignment {input_cram} \
    --reference-fasta Homo_sapiens_assembly38.fasta \
    --depth-vcf {sample_name}.depth.vcf.gz \
    --depth-mq0 {sample_name}.q0.regions.bed.gz \
    --depth-mq20 {sample_name}.q20.regions.bed.gz \
    --annotation Homo_sapiens_assembly38.depth_annotation.100bp.parquet \
    --output-vcf {sample_name}.cand.vcf.gz
```

### Discordant-pair candidates (paired-end data only)
Clusters of discordant read pairs: pairs spanning >= 800 bp give deletion candidates, everted pairs (mate > 50 bp after
the read) duplication candidates; candidates need the same depth change as the split-read candidates. Skip this step
for single-end data (the pipeline runs it when `is_paired_end` is true); the next step then reads
`{sample_name}.cand.vcf.gz`:
```
pair_cnv_candidates \
    --alignment {input_cram} \
    --reference-fasta Homo_sapiens_assembly38.fasta \
    --input-vcf {sample_name}.cand.vcf.gz \
    --depth-mq0 {sample_name}.q0.regions.bed.gz \
    --depth-mq20 {sample_name}.q20.regions.bed.gz \
    --annotation Homo_sapiens_assembly38.depth_annotation.100bp.parquet \
    --output-vcf {sample_name}.pair_cand.vcf.gz
```

### Optional: cn.mops candidates

cn.mops (cohort reads-count model, reimplemented in python: `ugbio_cnv call_cohort_cnvs`) finds
losses in low-mappability / segmental-duplication sequence where the sample's own read depth shows none. In the
pipeline it runs with `run_cnmops: true` (default false), the genome's cohort (`cnv_normalization_cohort`) and the
ploidy file of the cohort plus this sample (`ploidy_file`, plus_male / plus_female; required with `run_cnmops`).
cn.mops reads the sample's coverage computed from the CRAM: per-base depth of the
reads with MAPQ >= 1 (mosdepth default read filters; its zero-coverage records are skipped when it is read, as the
coverage bedGraph of the sequencing data has none):

```bash
mosdepth -t 4 --mapq 1 -f Homo_sapiens_assembly38.fasta {sample_name} {sample_name}.cram   # {sample_name}.per-base.bed.gz
```

`cohort_reads_count_matrix_override` replaces the genome's cohort
(e.g. an updated cohort). Its calls are added to the candidates:

```bash
cnmops_cnv_candidates --input-vcf {sample_name}.pair_cand.vcf.gz --cnmops-vcf {sample_name}.cnvs.annotate.vcf.gz \
    --depth-mq0 {sample_name}.q0.regions.bed.gz --depth-mq20 {sample_name}.q20.regions.bed.gz \
    --annotation Homo_sapiens_assembly38.depth_annotation.100bp.parquet \
    --output-vcf {sample_name}.cnmops_cand.vcf.gz
```

Every cn.mops call without a same-type call (>= 50% reciprocal overlap) becomes a `CNV_SOURCE=cn.mops` candidate and
goes through the evidence, refinement and filtering steps below, with the same filtering model as the other calls.
The cn.mops options are kept as before (`cnmops_mapq_override`,
`cnmops_window_length_override`, `cnmops_parallel_override`, `cnmops_min_width_value_override`,
`cnmops_min_cnv_length_override`; `disable_mod_cnv` is renamed `enable_mod_cnv`, the setting it always was), and the
cn.mops calls are output as `cnmops_cnv_calls_vcf` /
`cnmops_cnv_calls_bed`. The cn.mops steps themselves are described in
[howto-single-sample-cnmops-germline-cnv-calling.md](howto-single-sample-cnmops-germline-cnv-calling.md).

### Split-read and discordant-pair evidence
```
analyze_cnv_breakpoint_reads \
    --bam-file {input_cram} \
    --vcf-file {sample_name}.pair_cand.vcf.gz \
    --reference-fasta Homo_sapiens_assembly38.fasta \
    --cushion 1500 \
    --output-file {sample_name}.split.annotated.vcf.gz \
    --output-bam {sample_name}.split.annotated.bam
bcftools index -t {sample_name}.split.annotated.vcf.gz
samtools sort -o {sample_name}.split.annotated.sort.bam {sample_name}.split.annotated.bam
samtools index {sample_name}.split.annotated.sort.bam
```

### Breakpoint refinement
```
refine_cnv_breakpoints \
    --input-vcf {sample_name}.split.annotated.vcf.gz \
    --alignment {input_cram} \
    --reference-fasta Homo_sapiens_assembly38.fasta \
    --output-vcf {sample_name}.refine.vcf.gz
filter_nested_cnv_candidates \
    --input-vcf {sample_name}.refine.vcf.gz \
    --output-vcf {sample_name}.refined.vcf.gz
```

### Filter calls

The filtering process will annotate the callset with QUAL, and set LOW_SCORE/PASS filter string
Use `ugbio_filtering` docker to run it.

The following annotations list should be provided for the current model:

     [  "SVTYPE",
        "SVLEN",
        "CN_MEAN",
        "BASE_CN",
        "Z",
        "N_MERGED",
        "UNIQ_FRAC",
        "CNV_SOURCE",
        "CLUSTER_SUPPORT",
        "BREAKPOINT_SOURCE",
        "BREAKPOINT_SUPPORT",
        "DEPTH_START",
        "DEPTH_END",
        "CNV_DEL_READS",
        "CNV_DUP_READS",
        "CNV_TOTAL_READS",
        "CNV_DEL_FRAC",
        "CNV_DUP_FRAC",
        "CNV_DEL_PAIRS",
        "CNV_DUP_PAIRS",
        "CNV_DEL_PAIRS_FRAC",
        "CNV_DUP_PAIRS_FRAC",
        "DEL_READS_MEDIAN_INSERT_SIZE",
        "DUP_READS_MEDIAN_INSERT_SIZE",
        "DEL_PAIRS_MEDIAN_SPAN",
        "DUP_PAIRS_MEDIAN_SPAN",
        "REF_REPEAT_FRAC"
    ]

They should be provided in the following form:

	--custom_annotation SVTYPE --custom_annotation SVLEN .... --custom_annotation REF_REPEAT_FRAC

	filter_variants_pipeline --input_file {sample_name}.refined.vcf.gz \
			--model_file {input_model} \
            {custom_annotations}
			--decision_threshold {decision_threshold}  # 28
			--overwrite_qual_tag
			--output_file {sample_name}.filtered.vcf.gz

### Merge overlapping calls

Overlapping PASS calls of the same type become one call (DEL and DUP are not merged, so a position has at most two
PASS calls). A non-PASS call at least half inside a PASS call of either type is dropped; the other non-PASS calls are
kept.
Use `ugbio_cnv` docker.

```
collapse_cnv_calls \
    --input-vcf {sample_name}.filtered.vcf.gz \
    --output-vcf {sample_name}.collapsed.vcf.gz
```

#### Optional: Integrate SV calls

If you have structural variant (SV) calls available (e.g., from the GRIDSS pipeline: https://github.com/Ultimagen/healthomics-workflows/tree/main/workflows/structural_variant_pipeline), you can merge them with the CNV calls to improve breakpoint resolution.

This step should be performed after the merge step above. Use `ugbio_cnv` docker.

```
merge_cnv_sv \
    --cnv_vcf {sample_name}.collapsed.vcf.gz \
    --sv_vcf {sv_calls_vcf} \
    --output_vcf {sample_name}.sv.cnv.merge.vcf.gz \
    --min_sv_length {min_cnv_length} \
    --fasta_index Homo_sapiens_assembly38.fasta.fai \
    --max_sv_length 5000000 \
    --min_sv_qual 600
```

**Parameters:**
- `--min_sv_length`: Minimum SV length to consider for merging with CNV calls (pipeline default: 500)
- `--max_sv_length`: Maximum SV length to consider (default: 5000000)
- `--min_sv_qual`: Minimum SV quality score to consider (default: 600)

The resulting VCF will contain both CNV and SV calls, with improved breakpoint positions where CNV and SV calls overlap.

## Output Files and Interpretation

The germline CNV calling pipeline generates the following final output files:

### 1. Final VCF (`{sample_name}.collapsed.vcf.gz` or `{sample_name}.sv.cnv.merge.vcf.gz`)

Final CNV callset, one call per event. If SV calls were provided, the output will be `{sample_name}.sv.cnv.merge.vcf.gz` which includes integrated SV information. **This is the recommended file for downstream analysis and interpretation.**

**Processing:**
- Same-direction depth calls across noise and short masked gaps are merged into one call per event; calls do not
  cross assembly gaps (centromeres) or the edges of the pseudoautosomal regions
- Breakpoints are refined to split-read junctions where available (`BREAKPOINT_SOURCE`)
- FILTER annotates high confidence calls after ML filtering (FILTER=PASS)
- Overlapping PASS calls of the same type are merged into one call; the IDs of the merged calls are in `CNV_ID`
- If SV calls are provided, CNV breakpoints are refined using overlapping SV calls

**Key INFO Fields:**
- `SVTYPE`: DEL (deletion) or DUP (duplication)
- `SVLEN`: Length of the CNV in base pairs
- `CIPOS`, `CIEND`: Confidence intervals around the start and the end: ±10 bp from split reads, ±200 bp from discordant pairs, ±500 bp from depth or cn.mops (and from the SV call after SV integration)
- `CN_MEAN`: Estimated copy number (float); `BASE_CN`: expected copy number (2, or 1 on haploid chrX/chrY outside the pseudoautosomal regions)
- `CNV_SOURCE`: `depth` (depth segmentation), `split_read` (split-read candidate) `pair` (discordant-pair candidate, with `is_paired_end`) or `cn.mops` (cn.mops candidate, with `run_cnmops`); `split_read` with `gridss` after SV integration
- `Z`: z-score of the copy-number change; `N_MERGED`: number of depth segments merged into the call
- `SEGDUP_FRAC`, `UNIQ_FRAC`: segmental duplication fraction, and fraction of depth from MAPQ>=20 reads; `LOW_CONF`: mostly segdup / low-mappability sequence without a full copy change
- `CLUSTER_SUPPORT`: split reads or discordant pairs in the cluster that created a `split_read` or `pair` candidate
- `BREAKPOINT_SOURCE`: where the breakpoints come from: `split_read` (junction), `pair` (deletion shrunk by discordant pairs) or `depth`; `BREAKPOINT_SUPPORT`: the reads or pairs supporting them
- `DEPTH_START`, `DEPTH_END`: breakpoints from depth, before refinement
- `REF_REPEAT_FRAC`: share of the reference 12-mers in the depth interval that occur more than once in it (high in tandem repeats)
- `CNV_DUP_READS`, `CNV_DEL_READS`: Originally aligned split reads supporting duplication/deletion
- `CNV_DUP_PAIRS`, `CNV_DEL_PAIRS`: Discordant read pairs supporting duplication (everted pairs) / deletion (pairs spanning the deleted segment); `CNV_DUP_PAIRS_FRAC`, `CNV_DEL_PAIRS_FRAC` are their fractions of the fragments analyzed, and `DUP_PAIRS_MEDIAN_SPAN`, `DEL_PAIRS_MEDIAN_SPAN` their median span. Always present; 0 on single-end data
- `QUAL`: ML-based quality score, PHRED scale (0-100), above 28 is usually good

**FILTER Fields:**
- `PASS`: High-confidence call (QUAL > 28 with the default threshold)
- `LOW_SCORE`: Lower confidence call, may be false positive

**FORMAT Fields:**
- `GT`: Genotype
  - `0/1`: Heterozygous (single copy gain/loss)
  - `1/1`: Homozygous (two copy deletion or multi-copy gain)
  - `./1`: Unknown/variable state

### 2. Output Plots

The pipeline generates visualization plots to help interpret CNV calls. the plots are of high resolution and might not present short CNVs. :

#### Coverage Plot (`{sample_name}.CNV.coverage.jpeg`)

Shows normalized (log2 scale) 100 bp read depth, smoothed to 100 kb, along the genome for the germline sample to visually identify regions with coverage changes.

**Interpretation:**
- X-axis: Location along the genome (separated by chromosome)
- Y-axis: Log2-transformed normalized coverage
- Blue dots: Germline sample coverage
- Deviations from baseline (y=0) indicate coverage changes
- Vertical black lines separate chromosomes

#### Duplication and Deletion Plot (`{sample_name}.dup_del.calls.jpeg`)

Shows called duplications and deletions as horizontal lines along the genome for a quick overview of the CNV distribution.

**Interpretation:**
- X-axis: Location along the genome (separated by chromosome)
- Green lines: Duplication calls
- Red lines: Deletion calls
- Line length represents CNV size
- Vertical black lines separate chromosomes

#### Copy Number Plot (`{sample_name}.CNV.calls.jpeg`)

Shows the estimated copy number along the genome for all CNV calls.

**Interpretation:**
- X-axis: Location along the genome (separated by chromosome)
- Y-axis: Copy number (0-8+)
- Horizontal gray line marks as the neutral ploidy (2)
- Black horizontal lines represent CNV segments with their copy number
- Vertical black lines separate chromosomes

### 3. Additional Output Files

**Combined CNV Calls BED** (`{sample_name}.combined_cnv_calls.bed`)
- BED format file with all CNVs from the final VCF
- Format: `chr`, `start`, `end`, `cnv_info`
- Useful for downstream tools requiring BED format

**Depth CNV calls** (`{sample_name}.depth.vcf.gz`)
- Depth calls before split-read candidates, read evidence and filtering

**Read depth** (`{sample_name}.q0.regions.bed.gz`)
- 100 bp mean depth of the sample (all reads), also used for the coverage plot
