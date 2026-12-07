# Germline/Somatic Structural Variant (SV) Calling 

SV calling pipeline detects SVs using an in-house assembly tool, GRIDSS tool for SV detection and GRIPSS tool for filtering the output callset. The pipeline supports both germline and somatic modes. Germline calling is supported for both single-end and paired-end data (see [Paired-end germline calling](#paired-end-germline-calling)).


## Workflow Overview

The pipeline takes as input aligned BAM/CRAM files and outputs a filtered VCF containing annotated SV calls. The steps of the pipeline are as follows: assembly, realignment with Ultima Aligner, Choosing the best alignment out of the original local alignment or the ultima alignment, GRIDSS identification of SVs, GRIDSS annotation and SV filtering using GRIPSS for somatic runs and GermlineLinkVariants which links GRIDSS breakends to create an SV for germline runs. 

The pipeline is limited to data with a chimeric read rate (Picard `PCT_CHIMERAS`) below 5% for single-end data and below 10% for paired-end data (for paired-end data this rate also includes improperly paired reads).


## Requirements

1. Input CRAM files and respective indexes for germline or matched normal sample. **Note:** All CRAMs in the list should have the same sample name in `SM` tag in the header. 
2. Input CRAM files and respective indexes for the tumor (in case of matched T/N calling). **Note:** All CRAMs in the list should have the same sample name in `SM` tag in the header. 
3. For tumor only structural variant calling, Input CRAM and respective index from the tumor. 
4. Installation of picard and GATK tools.

### Files required for the analysis (download locally)
The following files are publicly available:

    gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta
    gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.fai
    gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dict
    gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.64.alt
    gs://gcp-public-data--broad-references/hg38/v0/wgs_calling_regions.hg38.interval_list
    or
    s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta
    s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta.fai
    s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.dict
    s3://ultimagen-workflow-resources-us-east-1/hg38/v0/Homo_sapiens_assembly38.fasta.64.alt
    s3://ultimagen-workflow-resources-us-east-1/hg38/v0/wgs_calling_regions.hg38.interval_list

The following file is required as input for UA realignment:
    
    gs://concordanz/hg38/UA/b38-v45-79372c0.uai
or 

    s3://ultimagen-workflow-resources-us-east-1/hg38/UA/b38-v45-79372c0.uai

### Pipeline steps 

#### Generate scattered intervals to run SV calling on a single interval

hg38 interval file can be downloaded from: 

    gs://concordanz/sv/wgs_calling_regions.hg38_no_cytoBandIdeo_acen.interval_list
or

    s3://ultimagen-workflow-resources-us-east-1/sv/wgs_calling_regions.hg38_no_cytoBandIdeo_acen.interval_list

Assembly is run on a small interval in the genome determined by an input bed file. This can be used to scatter the genome into small intervals, and then parallelize the workflow across these intervals. A convenient tool to generate scattered intervals is picard IntervalListTools. A typical command to scatter intervals provided below. Note that the input to this command is Picard's interval_list format, and not the simple bed format:

```
mkdir out && \
picard \
  IntervalListTools \
  SCATTER_COUNT=400 (for somatic, or 200 for germline) \
  SUBDIVISION_MODE=BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW \
  UNIQUE=true \
  SORT=true \
  BREAK_BANDS_AT_MULTIPLES_OF=10000000 \
  INPUT=wgs_calling_regions.hg38_no_cytoBandIdeo_acen.interval_list \
  OUTPUT=out
```

#### Run Assembly on a single resulting interval

Assembly docker:
```
ultimagenomics/make_examples:3.6.2
```

Generate interval bed : 
```
gatk IntervalListToBed -I out/001.scattered.interval_list -O interval.bed
```

T/N somatic calling: 
```
tool \
	--input input_tumor.cram\;input_germline.cram \
	--cram-index input_tumor.cram.crai\;input_germline.cram.crai \
	--somatic \
	--output output_basename_assembly \
	--ref Homo_sapiens_assembly38.fasta \
	--bed interval.bed \
	--min-base 0 \
	--min-mapq 5 \
	--min-feature-length '20;0' \
    --min-mismatch-count '5;0' \
	--max-num-haps 40 \
	--max-reads-per-region 1500 \
	--prog \
	--interval-target-nreads 10000 \
	--sv \
    --realigned-sam

samtools view -bS output_basename_assembly_hap_out.sam > output_basename_assembly_hap_out.bam
samtools sort output_basename_assembly_hap_out.bam -o output_basename_assembly_hap_out_sorted.bam
samtools index output_basename_assembly_hap_out_sorted.bam
```

Somatic calling (unmatched tumor)

```
tool \
	--input input_tumor.cram \
	--cram-index input_tumor.cram.crai \
	--output output_basename_assembly \
	--somatic \
	--ref Homo_sapiens_assembly38.fasta \
	--bed interval.bed \
	--min-base 0 \
	--min-mapq 5 \
	--min-feature-length '10' \
    --min-mismatch-count '5' \
	--max-num-haps 10 \
	--max-reads-per-region 1500 \
	--prog \
	--interval-target-nreads 10000 \
	--sv \
    --realigned-sam

samtools view -bS output_basename_assembly_hap_out.sam > output_basename_assembly_hap_out.bam
samtools sort output_basename_assembly_hap_out.bam -o output_basename_assembly_hap_out_sorted.bam
samtools index output_basename_assembly_hap_out_sorted.bam
```

Germline calling:

```
tool \
	--input input_germline.cram \
	--cram-index input_germline.cram.crai \
	--output output_basename_assembly \
	--ref Homo_sapiens_assembly38.fasta \
	--bed interval.bed \
	--min-base 0 \
	--min-mapq 5 \
	--min-feature-length '10' \
    --min-mismatch-count '5' \
	--max-num-haps 40 \
	--max-reads-per-region 1500 \
	--prog \
	--interval-target-nreads 10000 \
	--sv \
    --realigned-sam
    
samtools view -bS output_basename_assembly_hap_out.sam > output_basename_assembly_hap_out.bam
samtools sort output_basename_assembly_hap_out.bam -o output_basename_assembly_hap_out_sorted.bam
samtools index output_basename_assembly_hap_out_sorted.bam
```

<a id="paired-end-germline-calling"></a>
Germline calling, paired-end data:

For paired-end input, the assembly uses extended mate recovery (pulls in mates of reads that support the SV) together with a set of haplotype-graph options tuned for paired-end data: low-haplotype rescue, assembly over non-unique reference, minimal path cover of all contigs, merging of dangling haplotypes (for large insertions) and contig consensus.

```
tool \
	--input input_germline.cram \
	--cram-index input_germline.cram.crai \
	--output output_basename_assembly \
	--ref Homo_sapiens_assembly38.fasta \
	--bed interval.bed \
	--min-base 0 \
	--min-mapq 5 \
	--median-coverage 1 \
	--background-median-coverage 1 \
	--min-feature-length '5' \
	--min-mismatch-count '5' \
	--max-num-haps 40 \
	--max-reads-per-region 1500 \
	--haps-max-sv-events 1 \
	--haps-hp-dedup true \
	--haps-read-witness true \
	--haps-weight-boost false \
	--haps-low-haps-rescue true \
	--haps-chain-graph-add false \
	--haps-allow-nonunique-ref true \
	--haps-min-path-cover true \
	--haps-merge-dangling true \
	--haps-merge-dangling-min 8 \
	--haps-contig-consensus true \
	--haps-contig-consensus-trim-both smaller \
	--haps-contig-consensus-novel-only existing \
	--prog \
	--interval-target-nreads 10000 \
	--sv \
	--htslib \
	--extended-mate-recovery \
	--extended-mate-recovery-max-ref-span 500 \
	--realigned-sam

samtools view -bS output_basename_assembly_hap_out.sam > output_basename_assembly_hap_out.bam
samtools sort output_basename_assembly_hap_out.bam -o output_basename_assembly_hap_out_sorted.bam
samtools index output_basename_assembly_hap_out_sorted.bam
```

**Note:** `--extended-mate-recovery-max-ref-span` limits the reference span of an active area after mate recovery; `0` disables the limit and `-1` disables the expansion. 
The active-area detection can optionally be tuned with `--active-area-padding`, `--active-area-sigma` and `--active-area-filter-size`.

#### Realign with UA to imporves recall for deletions (optional)

UA Docker:

```
ultimagenomics/alignment:4.1.8
```
UA realignment command: (realignment is done on a merged bam consisting of a merge of all the BAMs produced in the scattered assembly)
```
samtools view -h -@ 40 output_basename_assembly_hap_out_sorted.bam | \
/ua/ua \
    --index Homo_sapiens_assembly38.fasta.uai \
    --align true \
    --progress \
    --tp reference \
    --alt=Homo_sapiens_assembly38.fasta.64.alt \
    --json=output_basename_assembly_file_ua_aligned.%s.json \
    --nthread max \
    --sam-input - \
    --sam-output - \
    --seed-score-ratio 0.5 --vector --soft-clipping --realignment-tag re --mismatch-cost -6 | \

samtools view -@ 40 -o output_basename_assembly_file_ua_aligned.bam -
samtools sort output_basename_assembly_file_ua_aligned.bam -o output_basename_assembly_file_ua_aligned_sorted.bam 
samtools index output_basename_assembly_file_ua_aligned_sorted.bam
```
#### Choose better alignment of the haplotype (on GRIDSS docker):

Docker:
```
ultimagenomics/gridss:1.1.2
```

Run: 
```
python3 /opt/gridss/choose_best_haplotype_realignment.py \
    --alignment_source merged_assembly.bam \
    --alignment_source output_basename_assembly_ua_realigned_unsorted.bam \
  	--output output_basename_assembly_ua_realigned_unsorted.bam \
    --min_mapping_quality 60 

samtools sort -o output_basename_assembly_ua_realigned.bam output_basename_assembly_ua_realigned_unsorted.bam
samtools index output_basename_assembly_ua_realigned.bam 
```

#### Fix alignment artifacts on homopolymers

Docker:

    ultimagenomics/gridss:1.1.2

```
    python3 /opt/gridss/align_long_homopolymers.py \
        --input output_basename_assembly_ua_realigned.bam \
        --output long_homopolymer_realigned.assembly.bam \
        --reference Homo_sapiens_assembly38.fasta \
        --homopolymer_length 10
```

#### Match reads to the haplotypes. 

For the whole genome run it is best to run this process scattered over genomic intervals as described in the assembly section. 
Here we assign the reads to the best supported haplotype.

Docker: 

    ultimagenomics/rematcher:1.2.1

```
    sv_rematch -b interval.bed \
    -j 2 -t -a -v \
    ~{"-l <dependent of somatic/germline>"} \
    ~{"-s <dependent of somatic/germline>"} \
    -m 5 \
    -L 50000 \
    <input_crams> \
    long_homopolymer_realigned.assembly.bam \
    Homo_sapiens_assembly38.fasta \
    rematched_hap.txt
```

**Note:** -L parameter determines the maximal number of reads per working area and primarily prevents 
memory overfill in the regions of exceptionally high coverage. 

* Germline SV calling: 
- `<input_crams>` - germline.cram
- `-l` - `'10'`
- `-s` - `'5'`

* Somatic Tumor-only SV calling: 
`<input_crams>` - tumor.cram
- `-l` - `'10'`
- `-s` - `'5'`

* Somatic T/N 
`<input_crams>` - tumor.cram;normal.cram
- `-l` - `'20;0'`
- `-s` - `'5;0'`

* Germline SV calling, paired-end data: 
- `<input_crams>` - germline.cram
- `-l` - `'5'`
- `-s` - `'5'`
- add `-p -I 350,50 -z 3` to enable read-pair scoring (`-p`), with the expected insert size mean,std (`-I`) 

This step will produce a set of TSV files with haplotype that is a best match for each read. 
To add these results to the assembly BAM as required by the GRIDSS downstream tools, run the following:

Concatenate all TSV files here: `all_read_haplotype_assignments.tsv` then: 

```
sv_rematch -M all_read_haplotype_assignments.tsv \
    long_homopolymer_realigned.assembly.bam \
    Homo_sapiens_assembly38.fasta \
    assembly.support.bam
```

Index the `assembly.support.bam` file

**Note:** 

In high coverage samples the last two steps could running out of memory, to avoid this, first concatenate 
the tsv files in a sorted order like this: 

```
 LC_ALL=C sort -T "." -m -k1,1 -k3,3rn <matched_reads_files space sep> | awk '$1 != prev { print; prev = $1 }'  | sort -T "." -k2,2 > sorted.all_matches_by_hap.txt
```

Second, name-sort realigned assembly

    samtools sort -N long_homopolymer_realigned.assembly.bam -o assembly.name.sorted.bam

Third, merge read support into the assembly

    sv_rematch -v -S -M  sorted.all_matches_by_hap.txt \
            assembly_name_sorted.bam \
            Homo_sapiens_assembly38.fasta \
            assembly.support.name_sorted.bam

Fourth, sort the assembly by coordinate. 

**Paired-end data:** the read-pair scoring needs both mates of a pair, so the TSV files are not pre-merged. 
Instead, pass all the per-interval TSV files (comma-separated) directly together with the paired-end flags:

    samtools sort -N long_homopolymer_realigned.assembly.bam -o assembly_name_sorted.bam
    sv_rematch -v -p -I 350,50 -z 3 -M rematched_hap.001.txt,rematched_hap.002.txt,... \
            assembly_name_sorted.bam \
            Homo_sapiens_assembly38.fasta \
            assembly.support.name_sorted.bam

and sort the result by coordinate as above.


#### GRIDSS Identify Variants

The gridss.config file we used was:

```
variantcalling.breakpointLowQuality = 120.0
variantcalling.breakendLowQuality = 120.0
variantcalling.writeFiltered = true
variantcalling.requireReadPair = false
variantcalling.requireSplitRead = false
variantcalling.callUnassembledBreakends = true
variantcalling.callUnassembledBreakpoints = true
variantcalling.breakendMaxAssemblySupportBias = 100
variantcalling.breakpointMaxAssemblySupportBias = 100
variantcalling.includeSingleAssemblyFilter = false
variantcalling.requiredReadAndAssemblyBreakpointOverlap = 5
``` 

Blacklist file (low confidence regions to avoid) can be downloaded from https://github.com/PapenfussLab/gridss/: 
```
example/ENCFF356LFX.bed
```

T/N IdentifyVariants:

```
java -Xmx10g -cp /opt/gridss/gridss--gridss-jar-with-dependencies.jar gridss.IdentifyVariants \
    SAMPLE_NAMES=~{tumor_sample_name} \
    SAMPLE_NAMES=~{germline_sample_name} \
    O={output_basename}.vcf \
    BLACKLIST=ENCFF356LFX.bed \
    ASSEMBLY=assembly.support.bam \ 
    C=gridss.config

bcftools view ~{output_basename}.vcf -Oz ~{output_basename}.vcf.gz
bcftools index ~{output_basename}.vcf.gz 
```

Tumor only IdentifyVariants:

```
java -Xmx10g -cp /opt/gridss/gridss--gridss-jar-with-dependencies.jar gridss.IdentifyVariants \
    SAMPLE_NAMES=~{tumor_sample_name} \
    O=~{output_basename}.vcf \
    BLACKLIST=ENCFF356LFX.bed \
    ASSEMBLY=assembly.support.bam \ 
    C=gridss.config

bcftools view ~{output_basename}.vcf -Oz ~{output_basename}.vcf.gz
bcftools index ~{output_basename}.vcf.gz 
```

Germline IdentifyVariants:

```
java -Xmx10g -cp /opt/gridss/gridss--gridss-jar-with-dependencies.jar gridss.IdentifyVariants \
    SAMPLE_NAMES=~{germline_sample_name} \
    O=output_basename.vcf \
    BLACKLIST=ENCFF356LFX.bed \
    ASSEMBLY=assembly.support.bam \ 
    C=gridss.config

bcftools view ~{output_basename}.vcf -Oz ~{output_basename}.vcf.gz
bcftools index ~{output_basename}.vcf.gz 

```

#### GRIDSS AnnotateVariants

Prefilter Candidates - Removal of variants with QUAL below 120 : 

```
# Prefilter VCF  

bcftools view -Oz -i "QUAL>120" ~{output_basename}.vcf.gz -o ~{output_basename.filtered}.vcf.gz

bcftools index -t ~{output_basename.filtered}.vcf.gz

bcftools view -R interval.bed ~{output_basename.filtered}.vcf.gz -o output_region.vcf 
input_vcf=output_region.vcf
```

Use the same gridss.config file for this step

T/N  AnnotateVariants 

Note that this step is run in a scatter mode using the intervals generated in the IntervalListTools task above

```
samtools view -b -L interval.bed input_tumor.cram -o input_partial_tumor.bam
samtools index input_partial_tumor.cram
samtools view -b -L interval.bed input_germline.cram -o input_partial_germline.bam
samtools index input_partial_germline.cram
samtools view -b -L interval.bed ~{output_basename_assembly}_ua_realigned.bam -o ~{output_basename_assembly}_partial_ua_realigned.bam
samtools index ~{output_basename_assembly}_partial_ua_realigned.bam
```


```
java -Xmx10g -cp /opt/gridss/gridss--gridss-jar-with-dependencies.jar gridss.AnnotateVariants \ 
    INPUT_VCF=output_region.vcf \
    R=Homo_sapiens_assembly38.fasta \
    I=input_partial_tumor.bam \
    I=input_partial_germline.bam \
    BLACKLIST=ENCFF356LFX.bed \
    ASSEMBLY=assembly.support.bam \
    C=gridss.config \
    OUTPUT_VCF=~{output_basename}.ann.vcf
```
Tumor only  AnnotateVariants:

```

java -Xmx10g -cp /opt/gridss/gridss--gridss-jar-with-dependencies.jar gridss.AnnotateVariants \ 
    INPUT_VCF=output_region.vcf \
    R=Homo_sapiens_assembly38.fasta \
    I=input_partial_tumor.bam \
    BLACKLIST=ENCFF356LFX.bed \
    ASSEMBLY=assembly.support.bam \
    C=gridss.config \
    OUTPUT_VCF=~{output_basename}.ann.vcf
```


Germline AnnotateVariants: 

```
java -Xmx10g -cp /opt/gridss/gridss--gridss-jar-with-dependencies.jar gridss.AnnotateVariants \ 
    INPUT_VCF=output_basename.vcf \
    R=Homo_sapiens_assembly38.fasta \
    I=input_partial_germline.bam \
    BLACKLIST=ENCFF356LFX.bed \
    ASSEMBLY=assembly.support.bam \
    C=gridss.config \
    OUTPUT_VCF=output_basename.ann.vcf

bcftools view output_basename.ann.vcf -oZ output_basename.ann.vcf.gz
bcftools index -t output_basename.ann.vcf.gz
```
#### Germline filtering:

For germline mode, run GermlineLinkVariants (on the GRIDSS docker) using :

```
Rscript /opt/gridss/link_breakpoints.R \
    --input  output_basename.ann.vcf.gz \
    --fulloutput output_basename_linked.vcf \
    --ref Homo_sapiens_assembly38.fasta \
    --scriptdir /opt/gridss/
```
#### GRIPSS filtering for somatic runs:

Download directory with necessary reference files with : 

```
aws s3 cp --recursive s3://ultimagen-workflow-resources-us-east-1/sv/gripss/ .
```

GRIPSS docker: (run on a merge of the vcfs produced in scatter by AnnotateVariants above)
```
ultimagenomics/gripss:2.4.2
```

T/N GRIPSS:

```
mkdir gripss_output

java -jar gripss.jar \
	-vcf output_basename.ann.vcf \
	-sample vcf_tumor_sample_name \
	-reference vcf_normal_sample_name \
	-ref_genome_version 38 \
	-ref_genome Homo_sapiens_assembly38.fasta \
	-pon_sgl_file sv/gripss/sgl_pon.38.bed.gz \
	-pon_sv_file sv/gripss/sv_pon.38.bedpe.gz \
	-known_hotspot_file sv/gripss/known_fusions.38.sorted.bedpe \
	-repeat_mask_file sv/gripss/repeat_mask_data.38.fa.gz \
	-exclude_filters SHORT_SR_NORMAL \
	-output_dir gripss_output
```
Tumor only GRIPSS:
```
java -jar gripss.jar \
	-vcf output_basename.ann.vcf \
	-sample vcf_tumor_sample_name \
	-ref_genome_version 38 \
	-ref_genome Homo_sapiens_assembly38.fasta \
	-pon_sgl_file sv/gripss/sgl_pon.38.bed.gz \
	-pon_sv_file sv/gripss/sv_pon.38.bedpe.gz \
	-known_hotspot_file sv/gripss/known_fusions.38.sorted.bedpe \
	-repeat_mask_file sv/gripss/repeat_mask_data.38.fa.gz \
	-min_normal_coverage 8 \
	-exclude_filters SHORT_SR_NORMAL \
	-output_dir gripss_output
```


#### Convert VCF format

This step converts GRIDSS-like VCF (each SV represented by the two breakpoint records) to MANTA-like VCF (each SV represented by a single interval record)

Run on the GRIDSS docker using :
```
Rscript /opt/gridss/convert_vcf_format.R \
    --input_vcf output_basename_linked.vcf.bgz \
    --output_vcf output_basename_linked_converted.vcf \
    --reference Homo_sapiens_assembly38.fasta \
    --n_jobs 8
```
