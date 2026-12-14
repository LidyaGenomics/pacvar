# nf-core/pacvar: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/pacvar/usage](https://nf-co.re/pacvar/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

The nf-core/pacvar pipeline has been designed to analyze data from multiple runs, gathering its input from a provided samplesheet.

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this `--input` parameter to specify its location. It has to be a comma-separated file with 3 columns, and a header row as shown in the examples below.

```bash
--input '[path to samplesheet file]'
```

| Column   | Description                                             |
| -------- | ------------------------------------------------------- |
| `sample` | Name of the sample.                                     |
| `bam`    | Path to the unaligned bam file.                         |
| `pbi`    | Path to the associated pbi - bam index file. (optional) |

Optional columns: `fail` (failed-reads BAM, repeat workflow), `repeat_id` (loci to plot, repeat
workflow), `karyotype` (`XX` / `XY`) and `sex` (`male` / `female`, also `M` / `F` / `XX` / `XY`).
`karyotype` or `sex` overrides the sex inferred from coverage (see `sex/` in the output docs);
`karyotype` wins when both are given. The `repeat` workflow (targeted data) does not infer sex:
give `karyotype` or `sex` there, otherwise TRGT treats the sample as XX (chrX loci such as FMR1
and AR are then genotyped as diploid) and a warning is logged.

### Example samplesheet

Each sample corresponds to a different run on PacBio revio machines. Each sample will (if not skipping demultiplexing) will be demultiplexed according to the input `barcodes.fasta`, therefore each sample in the samplesheet should have the same adapters.

```csv title="samplesheet.csv"
sample,bam,pbi
CONTROL_REP1,NA03697B2_01.bam,NA03697B2_01.bam, NA03697B2_01.bam,NA03697B2_01.pbi
CONTROL_REP1,NA03697B2_02.bam,NA03697B2_02.bam, NA03697B2_02.bam,NA03697B2_02.pbi
```

## Running the pipeline

> [!WARNING]
> Conda and Mamba are not supported when the WGS workflow uses DeepVariant
> (`--snv_caller deepvariant`). The nf-core DeepVariant modules require a
> supported container runtime such as Docker, Singularity/Apptainer, or Podman.
> Conda may still be used for pipeline routes that do not invoke DeepVariant.

The typical command for running the pipeline is as follows for the wgs workflow:

```bash
nextflow run nf-core/pacvar --input ./samplesheet.csv --outdir ./results --genome 'GATK.GRCh38' -profile <docker/singularity/apptainer/podman> --barcodes barcodes.fasta --intervals intervals.bed --workflow wgs --snv_caller deepvariant --sv_caller sawfish
nextflow run nf-core/pacvar --input ./samplesheet.csv --outdir ./results --genome  'GATK.GRCh38' -profile <docker/singularity/conda/apptainer/podman> --barcodes barcodes.fasta --intervals intervals.bed --workflow repeat --repeat_id repeat-id
```

> See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/pacvar -profile docker -params-file params.yaml
```

with:
with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GATK.GRCh38'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Tool versions (PacBio HiFi-human-WGS-WDL v4.1.0)

The PacBio tools follow the versions of PacBio HiFi-human-WGS-WDL v4.1.0, or a newer bug-fix
release:

| Tool        | pacvar  | WDL v4.1.0 | Note                                                                 |
| ----------- | ------- | ---------- | -------------------------------------------------------------------- |
| pbmm2       | 26.2.99 | 26.2.99    | `--preset HIFI --strip-tags HP,PS,PC`                                |
| mosdepth    | 0.3.14  | 0.3.14     | summary format unchanged (sex inference)                             |
| DeepVariant | 1.10.0  | 1.10.0     |                                                                      |
| sawfish     | 2.3.1   | 2.3.1      | discover ~4 GiB peak on 30x (72 GiB with 2.2.0)                      |
| HiPhase     | 1.7.1   | 1.7.0      | 1.7.1 only fixes duplicate `@PG` IDs                                 |
| TRGT        | 5.1.0   | 5.1.0      |                                                                      |
| Paraphase   | 4.1.0   | 4.1.0      |                                                                      |
| pb-StarPhase | 2.3.0  | 2.2.0      | newer database (20261030)                                            |
| PharmCAT    | 3.4.0   | removed    | WDL v3.3.1 method (2.15.4 there); owner decision 2026-12-09         |
| MitorSaw    | 0.2.14  | 0.2.13     |                                                                      |
| Kivvi       | 1.1.0   | 1.1.0      | `kiv2` and `d4z4`; VCF bgzipped and indexed                          |
| MethBat     | 1.2.0   | 1.1.0      | pileup and CpG-island profile; pb-CpG-tools 3.0.0 kept (off in k8s)  |

### TRGT repeat catalog

PacBio HiFi-human-WGS-WDL v4.1.0 genotypes the genome-wide catalog
`adotto_strchive_20250827.hg38.bed.gz` (937,195 loci). Its recipe (the `trgt/README.md` of the
PacBio reference bundle `hifi-wdl-resources-v4.0.0-GRCh38.tar`, doi:10.5281/zenodo.21517827)
concatenates the Adotto catalog (Zenodo 8329210, 937,122 loci, CC-BY-4.0) with STRchive
**v2.4.4** (73 loci, CC-BY-4.0), tags CANVAS_RFC1, FRDA_FXN and SCA27B_FGF14 with
`;INCLUDE_FAIL_READS` and sorts. With STRchive v2.4.4, 9 of the 82 STRchive v2.29.1 disease
loci are missing, 5 have older IDs and 2 have older boundaries (CCD_RUNX2 by 69 bp, CPEO_POLG
by 9 bp), and 62 of its 73 STRchive loci overlap an Adotto locus that stays in the file, so
TRGT genotypes those repeats twice with two definitions.

pacvar's genome-wide catalog is the same recipe with STRchive **v2.29.1**:
`adotto_strchive_v2.29.1.nofail.hg38.bed.gz`, built by `assets/repeats/build_trgt_catalog.sh`:

```bash
assets/repeats/build_trgt_catalog.sh <out_dir>
```

It downloads two pinned files (about 18 MB) and checks their sha256: Adotto
`adotto_repeats.hg38.bed.gz` (sha256 `c9deb43b5e80b7b50e42df4b5a23a06dc8c79d5309f04cb75b0307e4c16652c3`)
and STRchive v2.29.1 `data/catalogs/STRchive-disease-loci.hg38.TRGT.bed` at commit
`fc170ec35586a8d9a75ff5147a8adcc62b96ae15` (sha256
`723b51ae9ec013dc6cc29bdadea6821a49dd1cde02bea1e1ab74becbedef9077`, the same file as the shipped
82-locus catalog). Then `build_trgt_catalog.py`:

- concatenates Adotto and STRchive exactly as PacBio does: an Adotto locus that overlaps a
  STRchive locus is kept, so TRGT genotypes that repeat under both IDs and the disease summary
  reads the STRchive ID (71 Adotto loci; listed for the record in
  `adotto_strchive_v2.29.1.hg38.overlapping_adotto_loci.tsv`). The only difference from
  PacBio's file is STRchive v2.29.1 instead of v2.4.4;
- tags CANVAS_RFC1, FRDA_FXN and SCA27B_FGF14 with `;INCLUDE_FAIL_READS` as PacBio does
  (`adotto_strchive_v2.29.1.hg38.bed.gz`) and writes the copy without the tag
  (`adotto_strchive_v2.29.1.nofail.hg38.bed.gz`). The WDL strips the tag before the main TRGT
  run (the tag only asks for an optional fail-reads rescue, which pacvar does not run), so the
  `nofail` file is the one to pass as `--trgt_catalog`;
- sorts chr1..chr22, chrX, chrY (the GRCh38 no-alt FASTA order), then start, end, TRID, and
  bgzips. The same inputs give the same file;
- checks every line (4 columns, start < end, chr1-22/X/Y only, `ID`, `MOTIFS`, `STRUC` present,
  motifs of A/C/G/T/N, every `STRUC` motif listed in `MOTIFS`), unique TRIDs, no overlaps
  within Adotto or within STRchive, and that every TRID of `assets/repeats/disease_loci_thresholds.hg38.tsv` is in the
  catalog with the thresholds coordinates. Any failure stops the build without output;
- writes `adotto_strchive_v2.29.1.hg38.manifest.json`: input URLs, versions and sha256, tool
  versions, output sha256 (also of the uncompressed BED, which does not depend on the bgzip
  build) and locus counts.

Result of the build on 2026-12-09 (htslib 1.22.1 bgzip): 937,204 loci (937,122 Adotto, 71 of
them overlapping a STRchive locus, 82 STRchive), all 82 disease loci by ID with the thresholds
coordinates; `adotto_strchive_v2.29.1.nofail.hg38.bed.gz` sha256
`042da9dca06766416198178c4beda183a54dea396985dbb67287abcdfb0a7085`, uncompressed BED sha256
`f78172138e8b92470ad7119bd547b8512e109712af9e13c2d66ff165f40a1f1e`.
`trgt validate --genome <GRCh38 FASTA> --repeats <catalog>` (TRGT 5.x) checks the catalog
against the FASTA used for genotyping; run it once after staging (it was not run locally).

Stage the built catalog on the reference volume at the path the `k8s` profile sets,
`/opt/FASTA/pacbio/trgt/adotto_strchive_v2.29.1.nofail.hg38.bed.gz`. Task pods mount
`lidya-data-pvc`, subPath `datasets/FASTA`, read-only at `/opt/FASTA` (`k8s.config`), so the
file goes to `datasets/FASTA/pacbio/trgt/` on that volume, together with the manifest and the
tagged copy for the record:

```text
<lidya-data-pvc>/datasets/FASTA/pacbio/trgt/
    adotto_strchive_v2.29.1.nofail.hg38.bed.gz      <- --trgt_catalog
    adotto_strchive_v2.29.1.hg38.bed.gz
    adotto_strchive_v2.29.1.hg38.manifest.json
    adotto_strchive_v2.29.1.hg38.overlapping_adotto_loci.tsv
```

Copy them with whatever already writes to that volume (it is read-only in task pods), then
compare the sha256 of the staged `nofail` file with the manifest
(`outputs.nofail_bed.sha256`). Until the file is there, `k8s` runs report the `repeats` branch
as failed (`catalog not found`) and TRGT does not run; the rest of the run is not affected.

PacBio's own file still works: `assets/repeats/fetch_trgt_catalog.sh <dir>` downloads only
the `adotto_strchive_20250827.hg38.bed.gz` member of the 3.16 GB bundle (HTTP range request,
falling back to streaming the tar; 18,572,456 bytes, sha256
`e10bb3ba113749d08467ebfd6f2eb69a93c4b8187652c30121416deaeb37d56e`), strips the tag and writes
`<dir>/adotto_strchive_20250827.nofail.hg38.bed.gz` for `--trgt_catalog`. With it the disease
table matches 5 loci by their older ID, the 9 loci added after STRchive v2.4.4 only by
coordinates to generic Adotto loci with other boundaries (`no_call`,
`coordinate_match_unverified`), and CCD_RUNX2 by ID with older boundaries (`no_call`,
`catalog_boundaries_differ`).

Without `--trgt_catalog` TRGT uses the 82 STRchive v2.29.1 disease loci shipped in
`assets/repeats/`. A `--trgt_catalog` that does not exist fails the `repeats` branch
(`pipeline_info/<sample>.branch_status.tsv`); the shipped catalog never stands in for it. The disease-locus table works with
both: loci are matched by TRID (all 82 with the shipped and the `adotto_strchive_v2.29.1`
catalogs). For other catalogs older STRchive IDs and coordinates are the fallback: loci the
catalog lacks are `not_in_catalog`; a different Adotto locus over them, or the right ID with
boundaries more than 10 bp away, is `no_call` (`coordinate_match_unverified`,
`catalog_boundaries_differ`), because its boundaries or motifs are not the disease locus's. Which catalog ran is in the
`trgt_catalog` columns of `disease_loci.tsv` and in a `trgt_catalog` row of
`pipeline_info/<sample>.optional_failures.tsv`. TRGT plots are drawn for
the disease loci only. Resources: with the genome-wide catalog TRGT gets the WDL size (16
CPUs, 32 GB on the `k8s` profile, doubled on the retry); with the shipped catalog 4 CPUs and
16 GB.

### Pharmacogenomics database (pb-StarPhase)

pb-StarPhase needs its database, which the bioconda image does not contain. Download the file
released with the pb-StarPhase version in the container (2.3.0) and pass it with
`--starphase_db`; without it pb-StarPhase is skipped with a warning (the `k8s` profile turns it
off until the file is on a volume):

```bash
curl -L -o pbstarphase_20261030.json.gz \
  https://github.com/PacificBiosciences/pb-StarPhase/raw/refs/tags/v2.3.0/data/v2.3.0/pbstarphase_20261030.json.gz
# sha256 e36bc04b443ac594fa66b2b2b717fe889f140df1d563e0b52df59e46c0b1e875
```

pb-StarPhase runs after HiPhase, so phasing (`--skip_phase false`) and SNV calling must be on.
It gets the phased SV VCF only with `--sv_caller sawfish`, as the PacBio WDL (whose SV caller
is sawfish). With `--sv_caller pbsv` it runs without `--sv-vcf`: diplotypes then miss gene
deletions that only show up as SVs (for example CYP2C19 or CYP2D6 deletions).

PharmCAT 3.4.0 runs after pb-StarPhase for every sample whose StarPhase finished
(`--skip_pharmcat true` to turn it off). It needs no extra reference file: the `pgkb/pharmcat`
image bundles the GRCh38 FASTA and the PharmCAT positions VCF (the image is about 2 GB). PGx
positions with a mean depth under `--pharmcat_min_coverage` (default 10) in the haplotagged BAM
are not used. The reference and BAM must use `chr##` contig names.

### Methylation (MethBat and pb-CpG-tools)

PacBio HiFi-human-WGS-WDL v4.1.0 scores methylation with MethBat (`methbat pileup` then
`methbat profile` on CpG islands). pacvar runs MethBat 1.2.0 (`--skip_methbat` to turn it off)
and, by default, pb-CpG-tools 3.0.0 as well (`--skip_cpg` to turn that off). The `k8s` profile
runs MethBat only (`skip_cpg = true`): Genesus (pacbio_service `run_pacbio_methylation`)
converts the MethBat 5mC pileup into the pb-CpG-tools `combined` / `hap1` / `hap2` files its
methylation screen reads, and runs pb-CpG-tools itself only when the MethBat pileup is missing.
Both run on the HiPhase haplotagged BAM; without
phasing MethBat writes combined (`Total`) values only. The profile uses the GRCh38 CpG islands
in `assets/methbat/` unless `--methbat_regions` names another regions TSV. MethBat 1.2.0 instead
of the WDL's 1.1.0: the pileup is the same; 1.2.0 only changes how `methbat profile` computes
`compare_label` (independent of `summary_label`), which needs a background cohort pacvar does
not pass.

### Optional analyses

Paraphase, MitorSaw, pb-StarPhase, PharmCAT, Kivvi (`kiv2`, `d4z4`), MethBat (pileup, profile), the TRGT
dropout check and the TRGT plots are optional: a task killed for memory is retried once with more resources; any other failure is ignored at once, so the
run still finishes with the SNV, SV and TRGT results. Each sample gets
`<outdir>/pipeline_info/<sample>.optional_failures.tsv` with `ok`, `failed` or `not_run` per
step (and one row per Paraphase region that failed); see docs/output.md. A Kivvi result from
a sample under 25x mean depth (30x for D4Z4) keeps `ok` with a `low_coverage` detail.

### Repeats table and phasing

The TRGT disease-locus table (`repeats/<sample>.disease_loci.tsv`) needs HiPhase: the dropout
check uses the haplotags HiPhase writes on the reads. With `--skip_phase` every covered
diploid disease locus is a `PhasingDropout` and becomes `no_call` (strict dropout rule), and the pipeline warns at startup. Keep phasing on
whenever the repeats panel is used.

### Hybrid capture (`--assay capture`)

Lidya addition. `--assay capture` runs the WGS workflow on HiFi data from a hybrid capture
panel (Twist Alliance Long Read PGx, Twist Dark Genes, Agilent and similar probe panels with
post-capture PCR), following PacBio's SMRT Link "Target Enrichment" application and the
pb-StarPhase / sawfish user guides. The default is `--assay wgs`, which leaves the WGS run as it
was. Required with `capture`:

- `--targets <panel.bed>`: the panel target BED (primary contigs only). It is checked against
  the reference `.fai`; any malformed line, unknown or non-primary contig, or an empty BED stops
  the run with the line numbers. Overlapping targets are merged.
- `--sex XX` or `--sex XY`: whole-chromosome depth does not tell sex on a panel, so it is not
  inferred. A sample sheet `karyotype` / `sex` that disagrees stops the run.
- `--target_padding` (default 3000, the SMRT Link default) pads each target for DeepVariant and
  the SV filter.

`--intervals`, `--workflow repeat`, and `--targets` / `--sex` without `--assay capture` are
refused at launch.

| Step | WGS (`--assay wgs`) | Hybrid capture (`--assay capture`) |
|---|---|---|
| PCR duplicates | not marked | pbmarkdup 1.2.0 `--cross-library` on the reads before pbmm2 (an aligned upload is first turned back into its primary reads); pbmm2 keeps the flag |
| pbmm2 | `--preset HIFI` | same |
| DeepVariant | genome-wide, PACBIO model | PACBIO model, `--regions` = targets + padding |
| sawfish | SV + CNV | `--disable-cnv` (the CNV GC-bias / depth model needs WGS); calls kept where the record overlaps targets + padding |
| HiPhase | SNV + SV | same |
| pb-StarPhase | default | `--infer-connections --normalize-d6-only` (pb-StarPhase guide for targeted CYP2D6) |
| PGx coverage gate, PharmCAT | as WGS | same (duplicate reads are not counted) |
| Coverage QC | mosdepth (MultiQC) | plus `target_qc/<sample>.target_qc.tsv` and `.target_coverage.tsv` |
| Sex | inferred from chrY depth | `--sex` |
| TRGT, Kivvi, MitorSaw, Paraphase, HiFiCNV, MethBat, pb-CpG-tools, fibertools | as configured | not run: rows `not_requested`, detail `not run for this assay (--assay capture): <reason>` in `branch_status.tsv` |

Methylation is off because post-capture PCR copies are unmethylated: Revio / Vega reads still
carry MM/ML tags, which are ignored. Paraphase is off until a panel-matched `--targeted` config
exists. The image `quay.io/biocontainers/pbmarkdup:1.2.0--h9ee0642_0` must be mirrored to SWR
(`mirror_images_to_swr.sh`) before `-profile k8s` runs capture data.

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/pacvar
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/pacvar releases page](https://github.com/nf-core/pacvar/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend Docker or Singularity for full pipeline reproducibility.
> Conda may be used only for pipeline routes that do not invoke DeepVariant.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
