# nf-core/pacvar: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- Demultiplex and alignment
  - [lima](#lima) - Demultiplex samples
  - [pbmerge](#pbmerge) - Merge input BAM with failed BAM if specified in the sample sheet
  - [pbmm2](#pbmm2) - Align samples to reference genome
  - [SAMTools sort](#samtools) - Sort BAM files
  - [SAMTools index](#samtools) - Index BAM files
  - [Sex inference](#sex-inference) - Karyotype (XX / XY) per sample from coverage, or from the sample sheet
- WGS workflow
  - [DeepVariant](#deepvariant-rundeepvariant) - Variant call SNVs and small indels
  - [GATK4 Haplotypecaller](#gatk4-haplotypecaller) - Variant call SNVs and small indels
  - [pbsv](#pbsv) - Variant call SVs
  - [tabix](#tabix) - VCF zipping
  - [bcftools index](#bcftools-index) - Index VCF files
  - [Sawfish](#sawfish) - Variant call SVs and CNVs
  - [HiPHASE](#hiphase) - Phase VCF and BAM files
  - [SAMTools index](#samtools) - Index BAM file
  - [HiFiCNV](#hificnv) - Variant call CNVs
  - [pb-CpG-Tools](#pb-cpg-tools-alignedbamtocpgscores) - per-CpG methylation scores and pileup
  - [MethBat](#methbat) - 5mC / 5hmC methylation pileup (haplotype-resolved) and CpG-island profile (`--skip_methbat` to turn off)
  - [fibertools-rs](#fibertools-rs-m6a-prediction-and-add-nucleosomes) - Predict m6A or add nucleosome annotations to Fiber-seq BAM files
  - [Ensembl VEP](#ensembl-vep) - Ensembl Variant Effect Predictor used for SNVs, SVs, and CNVs annotation
  - [TRGT](#trgt) - Genotype known repeat-disease loci, disease-locus table and plots (`--skip_trgt` to turn off)
  - [Paraphase](#paraphase) - Paralogous genes (SMN1/SMN2, GBA, CYP21A2, HBA1/HBA2, ...) (`--skip_paraphase` to turn off)
  - [Kivvi](#kivvi) - LPA KIV2 and FSHD D4Z4 repeat copy number (`--skip_kivvi` to turn off)
  - [MitorSaw](#mitorsaw) - Mitochondrial variants with heteroplasmy (`--skip_mitorsaw` to turn off)
  - [pb-StarPhase](#pb-starphase) - Pharmacogenomic diplotypes (CPIC genes, CYP2D6, HLA) (`--starphase_db` needed; `--skip_starphase` to turn off)
  - [PGx coverage gate](#pgx-coverage-gate) - Per-gene depth over the pb-StarPhase genes; low-coverage genes are not callable
  - [PharmCAT](#pharmcat) - Phenotypes and CPIC / DPWG prescribing guidance from the pb-StarPhase diplotypes (`--skip_pharmcat` to turn off)
  - [Target QC](#target-qc-assay-capture) - `--assay capture` only: PCR duplicate table and coverage against the panel targets
- Repeat workflow
  - [TRGT](#trgt) - Genotype and plot tandem repeats
  - [SAMTools sort](#samtools) - Sort BAM files
  - [SAMTools index](#samtools) - Index BAM files
  - [bcftools index](#bcftools) - Index VCF files
- [MultiQC](#multiqc)
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

When `skip_demultiplexing: false` (default behavior)

### lima

<details markdown="1">
<summary>Output files</summary>

- `lima/`
  - `<sample><barcode-pair>.bam`: The demultiplexed bamfiles
  - `<basename>.bam.pbi`: The Pacbio index of bam files
  - `<sample>.lima.counts`: Counts of the number of reads found for each demultiplexed sample
  - `<sample>.lima.report`: Tab-separated file about each ZMW (Zero-Mode Waveguide), unfiltered
  - `<sample>.lima.summary`: File that shows how many ZMWs (Zero-Mode Waveguide) have been filtered, how ZMWs many are same/different

</details>

Note:

- If `skip_demultiplexing: true`:
  `<basename> = <sample>`
- If `skip_demultiplexing: false`:
  `<basename> = <sample>.<barcode-pair>`

[lima](https://lima.how) is a PacBio tool for **demultiplexing HiFi sequencing data** by identifying and trimming barcode sequences, producing per-sample BAM files and associated demultiplexing reports.

### pbmm2

<details markdown="1">
<summary>Output files</summary>

- `pbmm2/`
  - `<basename>.aligned.bam`: Aligned BAM

</details>

[pbmm2](https://github.com/PacificBiosciences/pbmm2) aligns PacBio HiFi reads to a reference genome using a minimap2-based algorithm optimized for long reads. pbmm2 26.2.99 runs with `--preset HIFI --strip-tags HP,PS,PC`, as PacBio HiFi-human-WGS-WDL v4.1.0: haplotags from an earlier phasing of the input are removed, so the haplotagged BAM only carries HiPhase's tags from this run.

### SAMTools

<details markdown="1">
<summary>Output files</summary>

- `samtools/`
  - `<basename>.sorted.bam`: The sorted BAM file.
  - `<basename>.sorted.bam.bai`: The indexed BAM file.

</details>

[SAMTools](https://github.com/samtools/samtools) Sort and index aligned bams.

### GATK4 HaplotypeCaller

<details markdown="1">
<summary>Output files</summary>

- `gatk4/`
  - `<basename>.snv.vcf.gz`: VCF of the SNV
  - `<basename>.snv.vcf.gz.tbi`: Associated indexes for the VCF files

</details>

[GATK4 HaplotypeCaller](https://github.com/broadinstitute/gatk/tree/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller) is a variant caller for identifying small variants (SNVs and small indels) from high-throughput sequencing data.

### DeepVariant (rundeepvariant)

<details markdown="1">
<summary>Output files</summary>

- `deepvariant/`
  - `<basename>.snv.vcf.gz`: Zipped VCF file
  - `<basename>.snv.vcf.gz.tbi`: Associated index to zipped VCF file

</details>

[DeepVariant](https://github.com/google/deepvariant) is a deep learning–based variant caller that identifies small variants (SNVs and small indels) from high-throughput sequencing data. In this workflow, we use the rundeepvariant wrapper provided by DeepVariant to perform variant calling in a standardized and reproducible manner.

### pbsv

<details markdown="1">
<summary>Output files</summary>

- `pbsv/`
  - `<basename>.sv.vcf`: VCF of SV
  - `<basename>.svsig.gz`: File containing signatures of structural variants

</details>

[pbsv](https://github.com/PacificBiosciences/pbsv) is a PacBio structural variant caller for long-read sequencing data. **Note**: In recent PacBio HiFi analysis workflows (HiFi WGS WDL pipeline 3.0.0), pbsv has been replaced by Sawfish, which integrates structural variant and copy number variant calling and is now the recommended SV caller for HiFi data.

### Sawfish

#### Sawfish discover

<details markdown="1">
<summary>Output files</summary>

- `sawfish/<basename>/<basename>_discovery`
  - `sv_candidates.vcf.gz`: Per-sample structural variant candidate calls from haplotype assembly.
  - `sv_candidates.vcf.gz.tbi`: Tabix index for SV candidates VCF.
  - `contig.alignment.bam`: Assembled haplotype contigs aligned to the reference genome.
  - `contig.alignment.bam.csi`: CSI index for the contig alignment BAM.
  - `assembly.regions.bed`: Genomic regions where local assembly was performed.
  - `copynum.bedgraph`: Preliminary copy number estimates in bedGraph format.
  - `copynum.mpack`: Copy number data in MessagePack binary format.
  - `depth.mpack`: Depth coverage data in MessagePack format.
  - `maf.mpack`: Minor allele frequency data in MessagePack format if `skip_snp=false`.
  - `expected.copy.number.bed`: Expected copy number for genomic regions (e.g., sex chromosomes).
  - `max.depth.bed`: Regions with maximum depth thresholds.
  - `genome.gclevels.mpack`: GC content levels across the genome.
  - `sample.gcbias.mpack`: Sample-specific GC bias correction data.
  - `discover.settings.json`: Configuration file with input paths and parameters.
  - `run.data.json`: Runtime data and statistics.
  - `run.stats.json`: Summary statistics from the discover run.
  - `sawfish.log`: Detailed log file from the discover step.
  - `debug.breakpoint_clusters.bed`: Debug output showing breakpoint cluster locations.
  - `debug.cluster.refinement.txt`: Debug output with cluster refinement details.

</details>

#### Sawfish joint-call

<details markdown="1">
<summary>Output files</summary>

- `sawfish/<basename>/<basename>_jointcall`
  - `genotyped.sv.vcf.gz`: Integrated structural variant and copy number variant calls in VCF format.
  - `genotyped.sv.vcf.gz.tbi`: Tabix index for the joint-called VCF.
  - `contig.alignment.bam`: Merged contig alignments from all samples.
  - `contig.alignment.bam.csi`: CSI index for the contig alignment BAM.
  - `run.stats.json`: Summary statistics from the joint-call run.
  - `sawfish.log`: Detailed log file from the joint-call step.
  - `samples/<sample>/depth.bw`, `gc_bias_corrected_depth.bw`: Per-sample depth tracks.
  - `samples/<sample>/copynum.bedgraph`, `copynum.summary.json`: Per-sample copy-number segments and summary.
  - `samples/<sample>/maf.bw`: Per-sample minor-allele-frequency track (only when the SNV VCF was given to discover).

</details>

[Sawfish](https://github.com/PacificBiosciences/sawfish) (2.3.1, as PacBio HiFi-human-WGS-WDL v4.1.0) is a joint structural variant (SV) and copy number variant (CNV) caller for mapped HiFi sequencing reads. It uses a two-step workflow: a per-sample **discover** step that identifies SV candidates through local haplotype assembly, followed by a **joint-call** step that merges, genotypes, and integrates SV and CNV calls across one or more samples.

### HiPhase

<details markdown="1">
<summary>Output files</summary>

- `hiphase/`
  - `<basename>.sorted_haplotagged.bam`: Haplotagged BAM generated by joint SNV/SV phasing
  - `<basename>.sorted_haplotagged.bam.bai`: Haplotagged BAM index
  - `<basename>_snv_phased.vcf.gz`: Phased SNV VCF (when SNV calling is enabled)
  - `<basename>_snv_phased.vcf.gz.tbi`: Phased SNV VCF index
  - `<basename>_sv_phased.vcf.gz`: Phased SV VCF (when SV calling is enabled)
  - `<basename>_sv_phased.vcf.gz.tbi`: Phased SV VCF index
  - `<basename>.stats.csv`: Phasing statistics for the jointly phased variants

</details>

[HiPhase](https://github.com/PacificBiosciences/HiPhase) (1.7.1; WDL v4.1.0 uses 1.7.0, 1.7.1 only fixes duplicate `@PG` IDs on re-haplotagged input) jointly phases all available small and structural variant calls from PacBio HiFi sequencing data in one invocation, generating separate phased VCFs and one haplotagged BAM for downstream haplotype-aware analyses.

### tabix

[tabix](https://github.com/samtools/htslib) VCF file handler - VCF zipping.

<details markdown="1">
<summary>Output files</summary>

- `pbsv/`
  - `<basename>.sv.vcf.gz`: Zipped PBSV VCF files

</details>

[tabix](https://github.com/samtools/htslib) VCF file handler - VCF zipping.

### bcftools index

<details markdown="1">
<summary>Output files</summary>

- `pbsv/`
  - `<basename>.sv.vcf.gz.csi`: Index of PBSV VCF files

- `hificnv/`
  - `<basename>.cnv.<sample_id>.vcf.gz.csi`: Index of HiFiCNV VCF files

- `bcftools/`
  - `<basename>.vcf.gz.csi`: Index of TRGT GENOTYPE VCF files

</details>

[bcftools](https://github.com/samtools/bcftools) manipulates VCF files including Indexes them

### Sex inference

Lidya addition, following PacBio HiFi-human-WGS-WDL v4.1.0: from the mosdepth summary of the
aligned BAM, the chrY mean depth is divided by the mean autosome (chr1 to chr22) depth. Above
`--max_norm_female_chry_depth` (default 0.1, the GRCh38 value) the sample is XY, else XX. A
sample-sheet `karyotype` (XX / XY) or `sex` (male / female) value overrides the inference. The
karyotype picks the sawfish and HiFiCNV expected copy-number BED (XX or XY; an explicit
`--expected_cn` is used for every sample instead) and is passed to TRGT as `--karyotype`.
It also sets the chrX / chrY ploidy of the DeepVariant calls (a Lidya choice; the PacBio WDL
calls every sample diploid): XY samples get `--haploid_contigs=chrX,chrY` and
`--par_regions_bed` (`assets/deepvariant/GRCh38_PAR.bed`, or `--deepvariant_par_bed`), so chrX
and chrY outside the pseudoautosomal regions have no heterozygous genotypes. XX samples get
neither flag. A sample whose sex is undetermined (no sample-sheet value and no coverage call)
is called diploid and a warning is logged. The mode used and its reason are in the `detail`
of the `snv` row of `pipeline_info/<sample>.branch_status.tsv`, for example
`ploidy: haploid chrX/chrY outside PAR (... karyotype XY, source inferred)`.

The coverage rule is for WGS only. In the `repeat` workflow (targeted PureTarget data) sex is
not inferred: the sample-sheet `karyotype` or `sex` is used, and without one TRGT gets XX and a
warning is logged. Nothing is written under `sex/` in that workflow.

<details markdown="1">
<summary>Output files</summary>

- `sex/`
  - `<sample>.sex.tsv` and `<sample>.sex.json`: `inferred_sex` (MALE, FEMALE or undetermined),
    `chrY_autosome_ratio`, `chrX_autosome_ratio`, the depths, the threshold, the sample-sheet
    value, the final `karyotype`, its `source` (inferred, samplesheet_karyotype, samplesheet_sex
    or default_xx_undetermined) and `samplesheet_inferred_mismatch` (yes / no when both exist).

</details>

### TRGT

[TRGT](https://github.com/PacificBiosciences/trgt) is a PacBio-developed software for genotyping and plot tandem repeats for HiFi long-read sequencing data.

In the WGS workflow (Lidya addition, following PacBio HiFi-human-WGS-WDL v4.1.0) TRGT 5.1.0
runs on the HiPhase haplotagged BAM (the aligned BAM when phasing is off) with the sample's
karyotype, `--max-depth 150 --min-read-quality=-1.0`, and the catalog from `--trgt_catalog`.
The genome-wide catalog is `adotto_strchive_v2.29.1` (937,204 loci: PacBio WDL v4.1.0's
`adotto_strchive_20250827` recipe with STRchive v2.29.1; see docs/usage.md for the build); the
`k8s` profile points `--trgt_catalog` at it on the reference volume. Without `--trgt_catalog`, or when that file does not exist (with a
warning), the 82 STRchive v2.29.1 disease loci shipped in `assets/repeats/` are used. With
either catalog a summary step then writes one row per known disease locus (the 82 STRchive
v2.29.1 loci, matched to the catalog by TRID; an older STRchive ID or coordinates only for
other catalogs such as PacBio's `adotto_strchive_20250827`), and
only the disease loci TRGT genotyped are plotted; the other catalog loci are in the VCF only.
In the `repeat` workflow the catalog is `--intervals` and the plots follow `repeat_id`; no
disease-locus table is written there.

The disease-locus table needs HiPhase. The dropout check reads the HiPhase haplotags (`HP`) on
the spanning reads; with `--skip_phase` (or with neither SNV nor SV calling) no read is
haplotagged, every covered diploid locus is a `PhasingDropout`, and every call at such a
locus becomes `no_call`. The pipeline warns at startup in that case.

<details markdown="1">
<summary>Output files</summary>

- `repeats/`
  - `<sample>.trgt.sorted.vcf.gz` and `.tbi`: TRGT genotypes, sorted and indexed
  - `<sample>.trgt.spanning.sorted.bam` and `.bai`: reads spanning each repeat
  - `<sample>.trgt.dropouts.txt` (WGS only): PacBio `find_trgt_dropouts.py` 0.3.0 output, as
    in the WDL (`--coverage 2`, the XX or XY ploidy BED): catalog loci where a haplotype has
    fewer than 2 spanning reads (`FullDropout`: too few reads in total; `HaplotypeDropout`:
    one HiPhase haplotype below 2; `PhasingDropout`: both haplotypes below 2 but enough
    unphased reads) or where low-quality reads were seen, with per-haplotype read counts.
    The script ships as a module template (`modules/local/trgt_dropouts/templates/`), so it
    runs on k8s without the pipeline's `bin/` directory. Optional: if it fails (after one
    retry) the file is missing, `pipeline_info/<sample>.optional_failures.tsv` says
    `trgt_dropouts failed`, and the table below is still written with every row flagged
    `dropout_check_unavailable`
  - `<sample>.disease_loci.tsv` (WGS only): one row per disease locus with `sample`,
    `karyotype`, `trid`, `gene`,
    `disease`, `inheritance`, coordinates, reference and pathogenic motifs, `genotype`, per
    allele `length_bp`, `repeat_count` (copies of the pathogenic motif, from TRGT `MC`),
    `support_reads` and `status`, the `normal_range`, `intermediate_range`,
    `premutation_range` and `pathogenic_range` (repeat units), the locus `status`
    (`normal`, `intermediate`, `premutation`, `full_mutation`, `no_call` or
    `not_in_catalog`), `flags`,
    `dropout` (the dropout type from the dropouts file, empty when none),
    `threshold_source`, `trgt_catalog` (file name of the catalog TRGT ran with) and
    `trgt_catalog_genome_wide` (`true` for `--trgt_catalog`, `false` for the shipped
    82-locus disease catalog). Flags: `range_not_defined` (no size-based threshold, status never
    computed), `motif_dependent_review`, `between_normal_and_pathogenic_ranges`,
    `count_from_length`, `low_support` (a called allele has fewer than
    `--trgt_min_support_reads` reads; checked per allele), `partial_genotype`,
    `possible_dropout`, `haplotype_dropout`, `phasing_dropout`, `dropout_check_unavailable`,
    `monoallelic_recessive`, `no_genotype`, `not_genotyped`, `matched_by_coordinates` (no
    catalog TRID matched; the catalog locus covering at least half of the disease locus was
    used), `coordinate_match_unverified` (a coordinate match whose catalog locus boundaries
    differ from the disease locus by more than 10 bp, for example a generic Adotto locus:
    status `no_call`), `catalog_boundaries_differ` (the catalog has the disease locus ID, or
    an older STRchive ID, with boundaries more than 10 bp away, for example `CCD_RUNX2` in
    STRchive v2.4.4: status `no_call`, a shorter locus can under-count an expansion),
    `pathogenic_motif_not_in_catalog` (the catalog locus MOTIFS lack the
    pathogenic motif, so TRGT `MC` has no pathogenic-motif count: status `no_call`, and
    `repeat_count` is only the length / motif length estimate with `count_from_length`),
    `matched_by_previous_id` (the catalog uses the older STRchive ID, for example
    `pre-MIR7-2_CHNG3` in PacBio's catalog's STRchive v2.4.4 for `CHNG3_MIR7-2`),
    `not_in_catalog`. `not_in_catalog` means the catalog has no such locus (for example the
    nine loci STRchive added after v2.4.4 when PacBio's `adotto_strchive_20250827` is used), so TRGT never
    looked at it: allele fields are empty and it is neither normal nor `no_call`. A
    `no_call` at a disease locus means not assessable (for example a possible large expansion
    that no read spans), never normal. The status is `no_call` when an allele is under the
    read threshold, the genotype is partial, the count is not a pathogenic-motif count of the
    disease locus (`coordinate_match_unverified`, `catalog_boundaries_differ`,
    `pathogenic_motif_not_in_catalog`; the
    ranges are in pathogenic-motif repeat units), or the dropouts file reports `FullDropout`
    (`possible_dropout`). Strict dropout rule (owner decision 2026-12-09): `HaplotypeDropout`
    and `PhasingDropout` also make the locus `no_call` whatever the genotype, heterozygous
    calls included, with `possible_dropout` plus the specific flag `haplotype_dropout` or
    `phasing_dropout`; the allele fields and allele statuses stay filled in for review. When the dropouts file is missing (`trgt_dropouts`
    failed), every row gets `dropout_check_unavailable` and calls that are not heterozygous
    at a diploid locus become `no_call` (`possible_dropout`). The status is allele level (the worst allele): at an AR locus, or an XR locus
    in an XX sample, exactly one allele in the pathogenic range is a carrier state and gets
    `monoallelic_recessive` while the status stays `full_mutation`. Read the status together
    with `inheritance` and `genotype`.
  - `plots/<sample>/`: TRGT plots per genotyped disease locus (`<sample>_<TRID>_motifs.png`,
    `<sample>_<TRID>_meth.png`). Plots are optional: a locus that fails to plot is skipped
    with a warning; a failed plot task is ignored at once (only an out-of-memory kill is retried, once, with more resources) (`trgt_plot failed` in
    `pipeline_info/<sample>.optional_failures.tsv`).

Ranges come from STRchive v2.29.1 (CC-BY-4.0; credit STRchive where results are shown). They are
curated literature estimates and need clinician sign-off before clinical display.

Example png output: sample1_C9ORF72.png
![example: sample1_C9ORF72.png](images/sample1_C9ORF72.png)

</details>

[TRGT](https://github.com/PacificBiosciences/trgt) is a PacBio-developed software for genotyping and plot tandem repeats for HiFi long-read sequencing data.

### Kivvi

[Kivvi](https://github.com/PacificBiosciences/kivvi) 1.1.0 measures two large repeats that
short repeat callers cannot size, by collecting the reads of the repeat region and assembling
the alleles. Lidya addition, as in PacBio HiFi-human-WGS-WDL v4.1.0: it runs twice on the
aligned BAM (not the haplotagged one), once per target, with 2 CPUs and 8 GB (doubled on the
retry), and the VCF is bgzipped and tabix-indexed. It needs whole-genome data at 25-30x or
more (30x or more for D4Z4); targeted data is not supported. Kivvi is under the PacBio
Software License. It is optional: a failed run (the WDL notes "presumably due to low
coverage") is ignored at once (only an out-of-memory kill is retried, once, with more resources) (`kivvi_kiv2 failed` or `kivvi_d4z4 failed` in
`pipeline_info/<sample>.optional_failures.tsv`). Whether Kivvi fails or still writes a copy
number at low coverage is not verified yet, so the pipeline checks the sample's mean depth
(mosdepth `total` mean): when it is under 25x (`kivvi_kiv2`) or 30x (`kivvi_d4z4`) the `ok`
row gets the detail `low_coverage: mean depth <n>x is under the <25|30>x Kivvi needs; treat
the copy number as low confidence`. Downstream must show such a result as low confidence.

| Target | Gene / disease | What the result means |
| ------ | -------------- | --------------------- |
| `kiv2` | LPA, lipoprotein(a) | LPA contains a 5.5 kb block, kringle IV type 2 (KIV2), repeated a different number of times on each chromosome (from about 1 to more than 40 copies). Kivvi reports how many KIV2 copies each allele has. Fewer copies make a smaller apolipoprotein(a), which the liver secretes more efficiently, so a low KIV2 copy number goes with high blood lipoprotein(a), an inherited risk factor for heart attack, stroke and aortic valve stenosis. A copy number is a risk marker, not a diagnosis: the Lp(a) blood level decides. |
| `d4z4` | D4Z4 at 4q35 (and the 10q26 copy), FSHD type 1 | D4Z4 is a 3.3 kb unit repeated in a row near the end of chromosome 4 (and a near-identical array on chromosome 10). Kivvi reports the number of repeat units per allele, which chromosome (4 or 10) the array is on, its distal haplotype (`qAIntactPolyA`, `qADisruptedPolyA` or `qB`; only `qAIntactPolyA` can express the DUX4 gene that causes the disease) and its methylation (low methylation of the short array also points to FSHD). Most people have more than 10 units on each chromosome 4. Facioscapulohumeral muscular dystrophy type 1 (FSHD1) is caused by a contracted chromosome 4 array of about 1 to 10 units on the permissive 4qA haplotype; 10q arrays do not cause FSHD1. A short array still needs clinical confirmation (and FSHD2, caused by SMCHD1 and other genes, is not tested here). |

<details markdown="1">
<summary>Output files</summary>

- `repeats/kivvi/`
  - `<sample>.kivvi.kiv2.vcf.gz` and `.tbi`, `<sample>.kivvi.d4z4.vcf.gz` and `.tbi`: small
    variants inside the repeat, called against one repeat unit (KIV2: GRCh38
    chr6:160613619-160619170; D4Z4: Kivvi's own unit reference), not the copy number
  - `<sample>.kivvi.kiv2.json`, `<sample>.kivvi.d4z4.json`: the result: `allele_cn` (KIV2
    copies or D4Z4 units per allele), complete and partial alleles, supporting reads, depth,
    variants per allele and unit; for D4Z4 also `allele_info` (chromosome, distal haplotype,
    allele size, methylation)
  - `<sample>.kivvi.<target>.bam` and `.bai`: the reads realigned to one repeat unit, with
    `HP` tags per allele (group by `HP` in IGV)
  - `<sample>.kivvi.<target>.svg`: allele plot, only when an allele was assembled

</details>

### Paraphase

[Paraphase](https://github.com/PacificBiosciences/paraphase) 4.1.0 resolves genes in segmental
duplications (paralogs) from HiFi reads: copy numbers of each gene and its paralog, phased
haplotypes, and variant calls per haplotype. Lidya addition, as in PacBio HiFi-human-WGS-WDL
v4.1.0: it runs on the aligned BAM (not the haplotagged one) with `--genome 38` and all 162
GRCh38 regions, among them SMN1/SMN2, RCCX (CYP21A2, TNXB, C4A/C4B), PMS2, STRC, IKBKG, NCF1,
NEB, F8 (intron 22 inversion), HBA1/HBA2, GBA, CYP11B1/CYP11B2, CFH/CFHR1-4, OPN1LW/OPN1MW,
CLCNKB and TPSAB1. WGS needs at least 20x, ideally 30x. Paraphase exits 0 when a single region
fails; such regions are missing from the JSON and logged as `Gene processing failed for`. As
in the WDL those lines are collected: `<sample>.paraphase.failed_regions.txt` here, and one
`paraphase_region failed` row each in `pipeline_info/<sample>.optional_failures.tsv`.
Paraphase is optional: a failed task is ignored at once (only an out-of-memory kill is retried, once, with more resources) (`paraphase failed`).

<details markdown="1">
<summary>Output files</summary>

- `paraphase/`
  - `<sample>.paraphase.json`: per region, total copy number, gene and paralog copy numbers,
    haplotypes, and region-specific calls (for example SMN1 / SMN2 copy numbers, the F8
    inversion, RCCX fusions) under `region_specific_info`
  - `<sample>.paraphase.bam` and `.bai`: reads realigned to each region, tagged by haplotype
    (for review in IGV)
  - `<sample>_paraphase_vcfs/<sample>_<region>.vcf.gz` and `.tbi`: variants per haplotype for
    each region
  - `<sample>.paraphase.log`: the Paraphase log (stdout and stderr)
  - `<sample>.paraphase.failed_regions.txt`: the `Gene processing failed for` log lines (empty
    when every region was processed)

</details>

Paraphase is under the PacBio Software License.

### pb-StarPhase

[pb-StarPhase](https://github.com/PacificBiosciences/pb-StarPhase) 2.3.0 calls
pharmacogenomic star-allele diplotypes. Lidya addition, as in PacBio HiFi-human-WGS-WDL v4.1.0:
it runs after HiPhase on the phased SNV VCF, the phased SV VCF and the haplotagged BAM (enables
HLA and CYP2D6 typing), with the database from `--starphase_db`. The SV VCF (SV-aware calls
such as CYP2C19 or CYP2D6 gene deletions) comes from sawfish, the WDL's SV caller. StarPhase
never runs without it: with `--sv_caller pbsv` or `--skip_sv` it does not run and the `pgx`
branch is `blocked` by `sv` (a diplotype that ignores gene deletions is never reported ok). pb-StarPhase is optional: a
failed task is ignored at once (only an out-of-memory kill is retried, once, with more resources) (`starphase failed` in
`pipeline_info/<sample>.optional_failures.tsv`). The database `pbstarphase_20261030.json.gz` covers 35
genes: 23 CPIC variant-based genes, 11 HLA genes and CYP2D6 (CPIC API 2026-10-30, PharmVar
6.2.29, IMGT/HLA 3.66.0). The TSV below is the outside-call input of [PharmCAT](#pharmcat).

<details markdown="1">
<summary>Output files</summary>

- `pgx/`
  - `<sample>.pbstarphase.json`: database metadata and, per gene, the diplotypes, inexact
    diplotypes, the variants that support them, and HLA / CYP2D6 mapping details
  - `<sample>.pbstarphase.tsv`: PharmCAT outside-call format (`#gene<TAB>diplotype`)

</details>

pb-StarPhase is under the PacBio Software License; the database carries CPIC, PharmVar and
IMGT/HLA terms.

### PGx coverage gate

Lidya addition (clinical safety). pb-StarPhase types most genes from the small-variant VCF
alone. A VCF without a record at a gene means "no variant" and "no reads" alike, so StarPhase
reports the reference diplotype (`*1/*1`, which PharmCAT turns into "Normal metabolizer") for a
gene that was never sequenced. Only CYP2D6 and HLA, typed from the BAM, say `NO_READS`. The
gate measures every VCF-typed StarPhase gene in the haplotagged BAM and says whether a call
there can be trusted:

1. `MOSDEPTH_PGX`: mosdepth `--by assets/pgx/starphase_genes.hg38.bed --thresholds <pgx_min_depth>`
   (exact per-base depth, no `--fast-mode`; default read filter: unmapped, secondary, QC-fail
   and duplicate reads excluded, MAPQ 0 kept, the same reads `samtools bedcov` counts for the
   PharmCAT position filter). The regions are the MANE v1.5 Select transcript spans (exons and
   introns) of the 23 StarPhase genes typed from the small-variant VCF, MT-RNR1 from rCRS;
   source and regeneration in `assets/pgx/README.md`. CYP2D6 and the 11 HLA genes are
   `not_gated`: StarPhase types them from the reads and reports `NO_READS` or `./.` itself when it
   cannot. For CYP2D6 a depth gate would be wrong, not only redundant: StarPhase calls the `*5`
   whole-gene deletion from the reads, so a `*5/*5` sample (Poor Metabolizer) has almost no reads
   over the CYP2D6 span and a `*5` carrier (`*4/*5`, Poor Metabolizer) about half the depth, and
   the gate would turn those calls into "not assessable". HLA-DRB3 and HLA-DRB4 are also on
   GRCh38 alternate loci only, which the primary-assembly BAM does not have.
2. `PGX_COVERAGE_GATE`: a gene is **callable** when its mean depth is at least
   `--pgx_min_mean_depth` (default 10) **and** at least `--pgx_min_fraction` (default 0.9) of
   its bases have `--pgx_min_depth` (default 10) or more reads. Otherwise it is **not
   callable**, and the row says which condition failed, with the numbers.

Why these defaults: 10x is the depth PacBio HiFi-human-WGS-WDL v3.3.1 required at each PharmCAT
position (`min_coverage` 10, kept here as `--pharmcat_min_coverage`), so the gene-level gate and
the position-level filter use the same depth. A mean alone can hide an uncovered part of a gene
(a gene at 20x mean can have a stretch with no reads where its defining variants sit), so the
breadth condition asks for 90% of the gene at that depth, the "% of bases at >= N x" form of the
usual clinical coverage metric. HiFi WGS for germline use is sequenced at 20x or more (PacBio's
germline designs target about 30x), so a gene that fails either condition is far below the run's own depth. Both
values are parameters; a change is a pipeline change and goes through review like any other.
Known consequence: chrX genes (G6PD) in an XY sample have half the autosomal depth, so at a
genome depth near 20x they can fall under the gate and are then reported not assessable rather
than typed from a thin hemizygous pileup.

What follows from a not-callable gene: PharmCAT does not receive its StarPhase diplotype as an
outside call (see [PharmCAT](#pharmcat) step 4), and libra shows the gene as not assessable,
never with a phenotype, whatever StarPhase or PharmCAT wrote for it. CYP2D6 and HLA are not
gated: their calls, deletions and `NO_READS` no-calls are StarPhase's own, unchanged. The gate is part of the `pgx` branch: a gate
failure (a StarPhase gene in neither asset file, a missing mosdepth region) fails `pgx`, and
`pgx_pharmcat` is then blocked; no StarPhase result is delivered without its gate file.

**`--assay capture`.** A capture panel targets selected exons and sites of a PGx gene, not the
whole gene span, so the whole-gene breadth condition would fail every partly targeted gene
(DPYD, CFTR, CACNA1S on the Twist PGx panel) however deep the panel coverage is. With
`--assay capture` the gate judges each gene over the panel targets inside it instead:
`PGX_PANEL_REGIONS` clips the `--targets` intervals (as given, merged, without
`--target_padding`) to each gated gene span, `MOSDEPTH_PGX` measures those intervals, and the
gate applies the same thresholds to them (mean depth is the length-weighted mean over the
targets; the fraction is over their bases). Variants outside the targets are not assessed by a
panel at all, which the target QC and the gene's coverage basis make visible. A gated gene
without any panel target is **not callable** ("not on the panel: no panel target in this
gene"), never a reference call. A panel whose targets miss every gated gene fails
`PGX_PANEL_REGIONS` (and the `pgx` branch).

<details markdown="1">
<summary>Output files</summary>

- `pgx/`
  - `<sample>.pgx_coverage.tsv`: one row per StarPhase gene, in StarPhase order: `gene`,
    `chrom`, `start`, `end` (BED, 0-based half-open), `length_bp`, `mean_depth`,
    `fraction_at_min_depth`, the three thresholds used (`min_mean_depth`, `min_depth`,
    `min_fraction`), `callable` (`yes`, `no`, `not_gated`) and `reason` (`.` when callable; the
    failed conditions with their numbers; the not-gated reason)
    With `--assay capture` three more columns: `coverage_basis` (`panel targets in the gene`),
    `panel_targets` (targets inside the gene) and `panel_target_bp` (bases judged); `mean_depth`
    and `fraction_at_min_depth` are then over those bases, while `start`, `end` and `length_bp`
    stay the gene span. The WGS file keeps the 12 columns above.

</details>

### PharmCAT

[PharmCAT](https://pharmcat.clinpgx.org) 3.4.0 turns diplotypes into phenotypes and prescribing
guidance (CPIC and DPWG guidelines, FDA labels). Lidya addition (owner decision 2026-12-09):
PacBio HiFi-human-WGS-WDL v4 dropped PharmCAT, so the method follows the WDL v3.3.1 PharmCAT
subworkflow on the current PharmCAT release. It runs only for samples whose pb-StarPhase
finished, in the official `pgkb/pharmcat:3.4.0` image:

1. `pharmcat_vcf_preprocessor --missing-to-ref` on the HiPhase-phased SNV VCF, with the GRCh38
   FASTA and PharmCAT positions VCF bundled in the image: keeps the PharmCAT positions, renames
   contigs to `chr##` and normalises. PGx positions absent from the VCF (DeepVariant writes
   variant sites only) are written as homozygous reference.
2. Positions whose mean depth in the haplotagged BAM is under `--pharmcat_min_coverage`
   (default 10) are removed, so a reference genotype is only assumed where reads were seen;
   PharmCAT treats removed positions as missing. Each position is judged by its own region
   only, so a low-depth SNV inside the span of a passing indel is removed (the WDL's
   `bcftools view --regions-file` kept any record overlapping a passing region). The WDL used mosdepth for this, here
   `samtools bedcov -j` (same read filter). When no position passes, PharmCAT fails and is
   ignored.
3. `pharmcat -po <outside calls>`: the pb-StarPhase TSV is passed as outside calls, without
   rows PharmCAT cannot use (`NO_MATCH`, `NO_READS` as in the WDL, and the `Multiple` /
   `Unknown` placeholders StarPhase writes for ambiguous calls). An outside call overrides
   PharmCAT's own VCF call for that gene (PharmCAT notes this in the report); genes without
   a usable outside call are called by PharmCAT from the VCF. For a gene StarPhase found
   ambiguous (`Multiple` / `Unknown`), the report therefore shows PharmCAT's own VCF call,
   which can look more certain than StarPhase was, or no call for genes PharmCAT cannot call
   from a VCF (CYP2D6, HLA-A, HLA-B). These genes are listed in
   `<sample>.pharmcat.starphase_ambiguous.tsv` so a reviewer can see them.
4. Genes the [PGx coverage gate](#pgx-coverage-gate) found not callable are left out of the
   outside calls (listed in `<sample>.pharmcat.low_coverage.tsv`), so StarPhase's reference
   diplotype for an unsequenced gene never reaches PharmCAT. PharmCAT then calls such a gene
   from the coverage-filtered VCF, which can still be a partial call: for these genes the gate
   file, not the PharmCAT report, decides (libra shows them as not assessable and ignores
   their PharmCAT phenotype and guidance).

PharmCAT is optional: a failed task is ignored at once (only an out-of-memory kill is retried,
once) (`pharmcat failed` in `pipeline_info/<sample>.optional_failures.tsv`; `not_run` when
pb-StarPhase did not run or did not finish). The BAM and VCF must use `chr##` contig names
(GRCh38 UCSC style), as the preprocessed VCF does.

<details markdown="1">
<summary>Output files</summary>

- `pgx/`
  - `<sample>.pharmcat.report.json`: per gene the diplotype, its source (outside call or VCF),
    phenotype / activity score, and per drug the CPIC, DPWG and FDA recommendations
  - `<sample>.pharmcat.report.html`: the same as a human-readable report
  - `<sample>.pharmcat.phenotype.json`: phenotyper output (genes, diplotypes, phenotypes)
  - `<sample>.pharmcat.match.json`: PharmCAT's own named-allele matches from the VCF
  - `<sample>.pharmcat.outside_calls.tsv`: the StarPhase rows actually passed to PharmCAT
  - `<sample>.pharmcat.starphase_ambiguous.tsv`: the StarPhase rows not passed because
    StarPhase found the gene ambiguous (`Multiple` / `Unknown`); the report shows PharmCAT's
    own VCF call (or no call) for these genes
  - `<sample>.pharmcat.low_coverage.tsv`: the StarPhase rows not passed because the coverage
    gate found the gene not callable

</details>

PharmCAT is under MPL-2.0. CPIC content is CC0 1.0 (attribution requested); DPWG and FDA
content come with the PharmCAT data, under their own terms.

### MitorSaw

[MitorSaw](https://github.com/PacificBiosciences/mitorsaw) 0.2.14 calls mitochondrial (chrM)
variants from HiFi reads, both homoplasmic and heteroplasmic, by building mtDNA haplotypes and
remapping reads away from nuclear mitochondrial segments (NUMTs). Lidya addition, as in PacBio
HiFi-human-WGS-WDL v4.1.0: it runs on the aligned BAM (not the haplotagged one) with the
default settings (heteroplasmy floor `--minimum-maf 0.10`, at least 3 reads per haplotype); the
reference must contain `chrM`. MitorSaw is marked pre-release / research use only by PacBio.
Resources as the WDL: 4 CPUs and 32 GB (NUMT remapping), doubled on the retry. MitorSaw is
optional: a failed task is ignored at once (only an out-of-memory kill is retried, once, with more resources) (`mitorsaw failed` in
`pipeline_info/<sample>.optional_failures.tsv`).

<details markdown="1">
<summary>Output files</summary>

- `mito/`
  - `<sample>.mitorsaw.vcf.gz` and `.tbi`: chrM variants with `GT`, `AD` and the heteroplasmy
    fraction `VAF` (= alternate AD / (reference AD + alternate AD))
  - `<sample>.mitorsaw.json`: haplotype statistics (haplotypes, their fractions and
    fingerprints, `unexplained_cost`)

</details>

MitorSaw is under the PacBio Software License.

### pbmerge

<details markdown="1">
<summary>Output files</summary>
- `pbmerge/`
  - `<basename>.merged.bam`: merged BAM
  - `<basename>.merged.bam.pbi`: PacBio BAM index

</details>

[pbmerge](https://github.com/PacificBiosciences/pbmerge) is a PacBio utility used to merge multiple BAM files into a single BAM file while preserving PacBio-specific metadata.

### HiFiCNV

<details markdown="1">
<summary>Output files</summary>

- `hificnv/`
  - `<basename>.cnv.<id>.vcf.gz`: Copy number variant calls in VCF format with copy number estimates, confidence intervals, and quality scores.
  - `<basename>.cnv.<id>.copynum.bedgraph`: Copy number segmentation results in bedGraph format with copy number values for each genomic region.
  - `<basename>.cnv.<id>.depth.bw`: Read depth coverage in BigWig format for genome browser visualization.

  If `skip_snp=false`, the SNV VCF output is used to derive minor allele frequencies, and HiFiCNV additionally produces:
  - `<basename>.cnv.<id>.maf.bw`: Minor allele frequency (MAF) in BigWig format for assessing allelic imbalance.

</details>

[HiFiCNV](https://github.com/PacificBiosciences/HiFiCNV) is a copy number variant (CNV) caller optimized for PacBio HiFi sequencing reads. The tool detects copy number variants using read depth analysis with optimizations specifically designed for the characteristics of HiFi data.

### pb-CpG-tools (aligned_bam_to_cpg_scores)

<details markdown="1">
<summary>Output files</summary>

- `pbcpgtools/`
  - `<basename>.cpgscores.combined.bed.gz`: Combined methylation scores across both haplotypes in BED format.
  - `<basename>.cpgscores.combined.bed.gz.tbi`: Index of the combined methylation scores across both haplotypes in BED format.
  - `<basename>.cpgscores.combined.bw`: Combined methylation scores in BigWig format for genome browser visualization.

  If `skip_phase=false`, haplotype-specific methylation outputs are also generated:
  - `<basename>.cpgscore.hap1.bed.gz`: Haplotype 1-specific methylation scores (only for haplotagged reads).
  - `<basename>.cpgscore.hap1.bed.gz.tbi`: Index of the haplotype 1-specific methylation scores (only for haplotagged reads).
  - `<basename>.cpgscores.hap2.bed.gz`: Haplotype 2-specific methylation scores (only for haplotagged reads).
  - `<basename>.cpgscores.hap2.bed.gz.tbi`: Index of the haplotype 2-specific methylation scores (only for haplotagged reads).
  - `<basename>.cpgscores.hap1.bw`: Haplotype 1-specific methylation scores in BigWig format.
  - `<basename>.cpgscores.hap2.bw`: Haplotype 2-specific methylation scores in BigWig format.

</details>

The `aligned_bam_to_cpg_scores` tool from [pb-CpG-tools](https://github.com/PacificBiosciences/pb-CpG-tools) generates site-level methylation probabilities from mapped HiFi reads with 5mC base modification tags. When reads are haplotagged, it provides haplotype-specific methylation scores.

### MethBat

<details markdown="1">
<summary>Output files</summary>

- `methbat/`
  - `<sample>.methbat.5mC.bed.gz` and `.tbi`: 5mC pileup, one BED for all CpG sites with a
    `type` column: `Total` (all reads), `hap1` and `hap2` (HiPhase haplotags, only at sites
    where one phase set holds at least 70% of the haplotagged reads). Replaces the
    pb-CpG-tools `combined` / `hap1` / `hap2` three-file layout.
  - `<sample>.methbat.5hmC.bed.gz` and `.tbi`: 5hmC pileup in the same layout, only when the
    reads carry 5hmC calls.
  - `<sample>.methbat.summary.json`: counts of profiled sites and other pileup metrics.
  - `<sample>.methbat.profile.tsv`: one row per CpG island (default regions file, see below)
    with the methylation per haplotype and a `summary_label` such as `Methylated`,
    `Unmethylated` or `AlleleSpecificMethylation`.

</details>

[MethBat](https://github.com/PacificBiosciences/MethBat) 1.2.0 is the methylation step of
PacBio HiFi-human-WGS-WDL v4.1.0, which replaced pb-CpG-tools with it in v4.0.0. By default
pacvar runs it next to pb-CpG-tools (`pbcpgtools/` is unchanged). The `k8s` profile runs MethBat
only: Genesus converts `<sample>.methbat.5mC.bed.gz` into the pb-CpG-tools per-site layout its
methylation screen reads, so `pbcpgtools/` is not written there unless `--skip_cpg false`.

`methbat pileup` runs on the HiPhase haplotagged BAM with the WDL settings: 5mC and 5hmC (6mA
skipped), MAPQ at least 1, at least 4 reads per site, 20 bp trimmed from each read end, phase
set dominance 0.7. Without HiPhase (`--skip_phase`, or no SNV and no SV calls) it runs on the
plain aligned BAM and writes `Total` rows only; the `methbat_pileup` status row then says so.
`methbat profile` summarises the 5mC pileup over the GRCh38 CpG islands shipped in
`assets/methbat/cpgIslandExt.sorted.hg38.tsv` (the WDL's regions file; source and checksum in
`assets/methbat/README.md`), or over `--methbat_regions`. MethBat 1.2.0 computes
`summary_label` and `compare_label` independently (1.1.0, the WDL version, tied them
together); with the blank CpG-island profile there is no background cohort, so only
`summary_label` is meaningful.

MethBat is optional: a task killed for memory is retried once with more resources; any other failure is ignored at once
(`methbat_pileup failed` or `methbat_profile failed` in
`pipeline_info/<sample>.optional_failures.tsv`); when the pileup failed the profile does not
run (`methbat_profile not_run`, detail `methbat_pileup failed`). Resources as the WDL: pileup 8
CPUs / 16 GB, profile 2 CPUs / 4 GB, doubled on the retry. MethBat is under the PacBio
Software License.

### fibertools-rs (m6A prediction and add-nucleosomes)

<details markdown="1">
<summary>Output files</summary>

- `fibertools/`
  - `<basename>.m6A.bam`: BAM file with m6A calls, nucleosome positions, and MSP annotations added by `ft predict-m6a` when `skip_m6A_predict: false`.
  - `<basename>.m6A.bam.bai`: Index for the m6A/nucleosome-annotated BAM file when `skip_m6A_predict: false`.
  - `<basename>.add_nuc.bam`: BAM file with nucleosome and MSP annotations added by `ft add-nucleosomes` when `skip_m6A_predict: true`.
  - `<basename>.add_nuc.bam.bai`: Index for the nucleosome-annotated BAM file when `skip_m6A_predict: true`.
  - `<basename>.m6A.bed.gz`: m6A positions extracted from the annotated BAM with `ft extract --m6a`.
  - `<basename>.nuc.bed.gz`: Nucleosome positions extracted from the annotated BAM with `ft extract --nuc`.

</details>

[`fibertools-rs`](https://github.com/fiberseq/fibertools-rs) provides tools for Fiber-seq data analysis. To enable Fiber-seq processing, set `skip_fiberseq: false` in a YAML parameter file and pass it to Nextflow with `-params-file`. The workflow uses the haplotagged BAM when HiPhase runs and the sorted BAM otherwise. In the same parameter file, set `skip_m6A_predict: false` to predict m6A and add nucleosome/MSP annotations with `ft predict-m6a`. Set `skip_m6A_predict: true` to use existing A+a m6A calls from the input BAM with `ft add-nucleosomes`. The m6A and nucleosome positions are then extracted to BED format with `ft extract --m6a` and `ft extract --nuc`.

### ensembl-vep

<details markdown="1">
<summary>Output files</summary>

- `annotation/vep/{snv,sv,cnv}`
  - `<basename>.vep.vcf.gz`: Compressed VCF file containing the original variants with added VEP annotations in the `CSQ` INFO field.
  - `<basename>.vep.vcf.gz.tbi`: Index file for the annotated VCF.
  - `<basename>.vep.txt`: (Only if `vep_out_format` is 'tab') A tab-delimited file containing annotation results.
  - `<basename>.vep.summary.html`: A summary report for the run, showing consequence distributions, coding effects, and quality metrics.

</details>

[Ensembl Variant Effect Predictor (VEP)](https://www.ensembl.org/info/docs/tools/vep/index.html) determines the effects of variants, including SNVs, small indels, SVs, and CNVs, on genes, transcripts, protein sequences, and regulatory regions. In this pipeline, `ensembl-vep` is used to annotate all supported variant types.

VEP runs in **offline mode** using a local cache to improve performance and ensure reference-version consistency. The cache can be staged from the default S3 bucket (`s3://annotation-cache/vep_cache/`), downloaded with the `ENSEMBLVEP_DOWNLOAD` module, or provided by the user as a local directory.

**Key Annotations Provided:**

- **Consequence:** The sequence ontology term for the variant effect (e.g., `stop_gained`, `missense_variant`).
- **Impact:** The predicted functional severity (HIGH, MODERATE, LOW, or MODIFIER).
- **Gene/Transcript/Feature:** The Ensembl stable IDs for affected genomic features.
- **BIOTYPE:** The classification of the transcript or regulatory feature (e.g., protein_coding).
- **SYMBOL:** The standardized gene symbol (e.g., BRCA2).
- **EXON:** The exon number affected by the variant.
- **SIFT/PolyPhen:** Computational predictions of whether an amino acid substitution affects protein structure or function (reported as both a qualitative rating and a numerical score).
- **Protein_position:** The relative position of the affected amino acid within the protein sequence.
- **CLIN_SIG:** ClinVar Significance based on NCBI ClinVar (e.g., `pathogenic`, `benign`, `uncertain_significance`).
- **HGVSc/HGVSp:** Standardized nomenclature for the variant at the coding and protein levels.

### Target QC (`--assay capture`)

<details markdown="1">
<summary>Output files</summary>

- `target_qc/`
  - `targets.bed`: the `--targets` intervals after checking, sorted, overlapping ones merged (names joined with `,`).
  - `targets.padded.bed`: the targets padded by `--target_padding` and merged: DeepVariant `--regions` and the SV call filter.
  - `targets.summary.tsv`: interval counts and bases before / after merging and padding.
  - `<sample>.markdup.pbmarkdup.txt`: the pbmarkdup table (reads, unique molecules, duplicate reads per library).
  - `<sample>.target_qc.tsv`: one `metric<TAB>value` row per metric (below).
  - `<sample>.target_coverage.tsv`: per target `chrom start end name length_bp mean_depth pct_bases_10x pct_bases_20x pct_bases_30x`.

</details>

The metric set follows PacBio SMRT Link Target Enrichment. Depths come from mosdepth over
`targets.bed` (unmapped, secondary, QC-fail and duplicate reads excluded). Read counts come
from the BAM:

| Metric | Meaning |
|---|---|
| `reads`, `mapped_reads` | primary records, and those mapped |
| `median_read_length` | median primary read length |
| `duplicate_reads`, `pct_duplicate_reads` | mapped primary reads flagged by pbmarkdup, and their share of mapped primary reads |
| `unique_mapped_reads` | mapped primary reads that are not duplicates (the on-target denominator, as SMRT Link since v25.2) |
| `on_target_reads`, `pct_on_target_reads` | unique mapped reads whose alignment overlaps a target |
| `on_target_reads_padded`, `pct_on_target_reads_padded` | the same against targets + padding |
| `pct_on_target_bases_padded` | aligned bases of unique mapped reads inside targets + padding |
| `targets`, `target_bases`, `mean_target_coverage` | merged targets, their bases, length-weighted mean depth |
| `pct_target_bases_10x` / `20x` / `30x` | target bases at or above each depth |
| `targets_mean_below_10x` / `20x` / `30x` | targets whose mean depth is below each depth |

`branch_status.tsv` gets `qc` rows for `MOSDEPTH_TARGETS` and `TARGET_QC`.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.
  - `<sample>.branch_status.tsv` (Lidya failure model): one row per branch step with
    `branch`, `step`, `status`, `blocked_by`, `exit`, `task_hash`, `detail`. Branches:
    `alignment`, `karyotype`, `snv`, `sv`, `phasing`, `methylation`, `methylation_profile`,
    `repeats`, `repeats_plots`, `kivvi_kiv2`, `kivvi_d4z4`, `paralogs` (plus one
    `paralogs_region` row per region Paraphase could not process), `mito`, `pgx`,
    `pgx_pharmcat`, `qc` (one row per QC step). Status `ok`, `failed` (the step ran and wrote
    nothing, or a configured input such as the TRGT catalog or the StarPhase database does
    not exist), `blocked` (an input branch is failed or blocked; `blocked_by` names it) or
    `not_requested` (a `--skip_*` flag or static configuration). Only core steps (alignment,
    sort, index, mosdepth, sex inference) end the run; every other failure is isolated to its
    branch and its dependents, which are reported as blocked. `exit` and `task_hash` are `.`
    here; Genesus reads them from the execution trace.
  - `<sample>.optional_failures.tsv` (Lidya, kept for one release; superseded by
    `branch_status.tsv`): one row per optional analysis with `step`,
    `status` and `detail`. Steps: `paraphase`, `mitorsaw`, `starphase`, `pharmcat`, `kivvi_kiv2`,
    `kivvi_d4z4`, `methbat_pileup`, `methbat_profile`, `trgt_dropouts`, `trgt_plot` (`repeat` workflow: `trgt_plot` only),
    `trgt_catalog` (WGS with TRGT: `ok` with the catalog name, or `failed` when the
    configured `--trgt_catalog` file was not found; no other catalog is used then), plus
    one `paraphase_region` row per
    region Paraphase could not process (detail = its log line). Status `ok`, `failed` (no
    output: the step failed, or its input step did not finish) or `not_run` (detail = why: a `--skip_*` flag, no
    `--starphase_db`, no disease locus genotyped, ...). Downstream reads this file to tell a
    failed analysis from one that was not run.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
