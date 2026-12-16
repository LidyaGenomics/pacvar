/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { optionalStepStatus     } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { optionalStepNotRun     } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { mosdepthMeanCoverage   } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { kivviCoverageNote      } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { branchStatus           } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { branchNotRequested     } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { branchConfigFailed     } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { branchStatusOverride   } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { branchStatusNote       } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { branchStatusSampleNote } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { kivviBranchCoverageNote } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'
include { writeBranchStatus      } from '../subworkflows/local/utils_nfcore_pacvar_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BAM_SNP_VARIANT_CALLING           } from '../subworkflows/local/bam_snp_variant_calling'
include { BAM_SV_VARIANT_CALLING            } from '../subworkflows/local/bam_sv_variant_calling'
include { BAM_CNV_VARIANT_CALLING           } from '../subworkflows/local/bam_cnv_variant_calling'
include { REPEAT_CHARACTERIZATION           } from '../subworkflows/local/repeat_characterization'
include { BAM_M6A_ADDNUCLEOSOMES_FIBERTOOLS } from '../subworkflows/local/bam_m6a_addnucleosomes_fibertools'
include { INFER_SEX                         } from '../modules/local/infer_sex/main'
include { CAPTURE_TARGETS                   } from '../modules/local/capture_targets/main'
include { CAPTURE_READS                     } from '../modules/local/capture_reads/main'
include { PBMARKDUP                         } from '../modules/local/pbmarkdup/main'
include { TARGET_QC                         } from '../modules/local/target_qc/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { VCF_ANNOTATE_ENSEMBLVEP as VCF_ANNOTATE_ENSEMBLVEP_SNP  } from '../subworkflows/nf-core/vcf_annotate_ensemblvep/main'
include { VCF_ANNOTATE_ENSEMBLVEP as VCF_ANNOTATE_ENSEMBLVEP_SV   } from '../subworkflows/nf-core/vcf_annotate_ensemblvep/main'
include { VCF_ANNOTATE_ENSEMBLVEP as VCF_ANNOTATE_ENSEMBLVEP_CNV  } from '../subworkflows/nf-core/vcf_annotate_ensemblvep/main'
include { LIMA                                                    } from '../modules/nf-core/lima/main'
include { PBTK_PBMERGE                                            } from '../modules/nf-core/pbtk/pbmerge/main'
include { SAMTOOLS_INDEX                                          } from '../modules/nf-core/samtools/index/main'
include { SAMTOOLS_SORT                                           } from '../modules/nf-core/samtools/sort/main'
include { PBMM2_ALIGN                                             } from '../modules/nf-core/pbmm2/align/main'
include { HIPHASE                                                 } from '../modules/nf-core/hiphase/main'
include { PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES                        } from '../modules/nf-core/pbcpgtools/alignedbamtocpgscores/main'
include { SAMTOOLS_STATS                                          } from '../modules/nf-core/samtools/stats/main'
include { SAMTOOLS_FLAGSTAT                                       } from '../modules/nf-core/samtools/flagstat/main'
include { MOSDEPTH                                                } from '../modules/nf-core/mosdepth/main'
include { BCFTOOLS_STATS                                          } from '../modules/nf-core/bcftools/stats/main'
include { PARAPHASE                                               } from '../modules/nf-core/paraphase/main'
include { PBSTARPHASE_DIPLOTYPE                                   } from '../modules/local/pbstarphase/diplotype/main'
include { PHARMCAT                                                } from '../modules/local/pharmcat/main'
include { MOSDEPTH as MOSDEPTH_PGX                                } from '../modules/nf-core/mosdepth/main'
include { PGX_COVERAGE_GATE                                       } from '../modules/local/pgx_coverage_gate/main'
include { PGX_PANEL_REGIONS                                       } from '../modules/local/pgx_panel_regions/main'
include { MITORSAW_HAPLOTYPE                                      } from '../modules/nf-core/mitorsaw/haplotype/main'
include { KIVVI as KIVVI_KIV2                                     } from '../modules/nf-core/kivvi/main'
include { KIVVI as KIVVI_D4Z4                                     } from '../modules/nf-core/kivvi/main'
include { BCFTOOLS_SORT as BCFTOOLS_SORT_KIVVI                    } from '../modules/nf-core/bcftools/sort/main'
include { METHBAT_PILEUP                                          } from '../modules/local/methbat/pileup/main'
include { METHBAT_PROFILE                                         } from '../modules/local/methbat/profile/main'
// Lidya --assay capture. Keep this include last: an alias of a module with eval outputs adds
// Nextflow eval variables, and included earlier it renumbers them in the WGS processes.
include { MOSDEPTH as MOSDEPTH_TARGETS                            } from '../modules/nf-core/mosdepth/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PACVAR {

    take:
    ch_samplesheet
    fasta
    fasta_fai
    dict
    dbsnp
    dbsnp_tbi
    intervals
    expected_cn
    cnv_excluded_regions
    vep_cache             // [meta, cache]
    vep_cache_version
    vep_genome
    vep_species
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:
    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()
    // Lidya: [meta, step, ok|failed|not_run, detail] for the optional analyses; written to
    // <outdir>/pipeline_info/<id>.optional_failures.tsv at the end
    ch_optional_status = channel.empty()
    // Lidya failure model: [meta, branch, step, status, blocked_by, detail] per sample, written
    // to <outdir>/pipeline_info/<id>.branch_status.tsv (pacbio_build/design/FAILURE_MODEL.md).
    // Core steps (alignment, sort, index, mosdepth, sex) end the run on failure; every other
    // step is a branch step: its failure is ignored, recorded here, and only the steps that
    // read its output stop (each reported as blocked).
    ch_branch_status = channel.empty()

    // Lidya: --assay capture (hybrid capture panel, e.g. Twist; checked at launch by
    // validateAssayParameters). Every capture difference below is behind `capture`; with
    // --assay wgs (the default) the run is the WGS run as before. Steps that do not apply to
    // capture data get a not_requested row whose detail starts "not run for this assay".
    def capture = params.assay == 'capture'
    def capture_off = { reason -> "not run for this assay (--assay capture): ${reason}".toString() }
    def capture_methylation_reason = 'post-capture PCR copies carry no methylation, so the MM/ML tags in the reads are ignored'

    // demultiplexing
    if (!params.skip_demultiplexing) {
        ch_barcode = channel.value(file(params.barcodes))
        LIMA(ch_samplesheet, ch_barcode)
        ch_versions = ch_versions.mix(LIMA.out.versions)

        ch_lima = LIMA.out.bam
            .flatMap{ meta, sampleBams ->
                //seperate samples
                sampleBams.collect { bam -> [meta, bam] }
            }
            .map{ meta, bam ->
                //change metadata to reflect demultiplexed barcode
                def new_meta = meta + [id: bam.baseName]
                [new_meta, bam]
            }

            pbmm2_input_ch = ch_lima
    }

    // align input directly (skipping demultiplexing phase)
    else {
        pbmm2_input_ch = ch_samplesheet
    }

    // filter input based on workflow type
    pbmm2_input_filter_ch = pbmm2_input_ch.filter { meta, bam ->
        if (params.workflow == 'wgs') {
            return meta.type == 'hifi'
        }
        else if (params.workflow == 'repeat') {
            return meta.type in ['hifi', 'fail']
        }
        else {
            return false
        }
    }

    // Lidya --assay capture: check and pad the target BED (core: an invalid BED stops the run),
    // then mark PCR duplicates on the reads before pbmm2, as PacBio SMRT Link Target
    // Enrichment does (pbmm2 keeps the 0x400 flag; DeepVariant, mosdepth, samtools bedcov skip
    // flagged reads). CAPTURE_READS turns an aligned upload back into its primary reads,
    // which pbmarkdup needs (one record per read).
    if (capture) {
        CAPTURE_TARGETS(
            file(params.targets, checkIfExists: true),
            fasta_fai.map { _meta, fai -> fai },
            params.target_padding)
        ch_capture_targets = CAPTURE_TARGETS.out.targets
        ch_capture_padded  = CAPTURE_TARGETS.out.padded

        CAPTURE_READS(pbmm2_input_filter_ch)
        PBMARKDUP(CAPTURE_READS.out.bam)
        pbmm2_reads_ch = PBMARKDUP.out.bam
    }
    else {
        pbmm2_reads_ch = pbmm2_input_filter_ch
    }

    PBMM2_ALIGN(pbmm2_reads_ch, fasta)

    // merge hifi and fail bams for repeat workflow
    if (params.workflow == 'wgs') {
        samtools_input_ch = PBMM2_ALIGN.out.bam
            .map { meta, bam -> [meta-meta.subMap('type'), bam] }
    }
    else if (params.workflow == 'repeat') {
        ch_bams = PBMM2_ALIGN.out.bam
            .map { meta, bam -> [meta-meta.subMap('type'), bam] }
            .groupTuple()

        // get samples with hifi and fail reads
        ch_to_merge = ch_bams
            .filter { meta, bams -> bams.size() > 1 }
            .map { meta, bams -> [meta, bams] }

        // get samples with only hifi reads
        ch_no_merge = ch_bams
            .filter { meta, bams -> bams.size() == 1 }
            .map { meta, bams -> [meta, bams[0]] }

        PBTK_PBMERGE(ch_to_merge)
        ch_versions = ch_versions.mix(PBTK_PBMERGE.out.versions)
        ch_merged = PBTK_PBMERGE.out.bam

        ch_no_merge
            .mix(ch_merged)
            .set { samtools_input_ch }
    }

    fasta_with_fai_ch = fasta
        .combine(fasta_fai)
        .map { meta_fasta, fasta_file, meta_fai, fai_file -> [meta_fasta, fasta_file, fai_file] }
        .first()

    SAMTOOLS_SORT(samtools_input_ch, fasta_with_fai_ch, '')
    SAMTOOLS_INDEX(SAMTOOLS_SORT.out.bam)

    //join the bam and index based off the meta id (ensure correct order)
    bam_bai_ch = SAMTOOLS_SORT.out.bam.join(SAMTOOLS_INDEX.out.index)
    ordered_bam_ch = bam_bai_ch.map { meta, bam, bai -> [meta, bam] }
    ordered_bai_ch = bam_bai_ch.map { meta, bam, bai -> [meta, bai] }
    ch_samples = bam_bai_ch.map { meta, _bam, _bai -> meta }

    //
    // Lidya QC: FastQC (reads) + samtools stats/flagstat + mosdepth (aligned BAM) into
    // MultiQC, so the report has read, alignment and coverage metrics. Best-effort: a
    // failing QC step never fails the run (errorStrategy 'ignore' in conf/modules.config).
    //
    FASTQC(pbmm2_input_filter_ch)
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect { it[1] })

    SAMTOOLS_STATS(bam_bai_ch, fasta)
    ch_versions = ch_versions.mix(SAMTOOLS_STATS.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_STATS.out.stats.collect { it[1] })

    SAMTOOLS_FLAGSTAT(bam_bai_ch)
    ch_versions = ch_versions.mix(SAMTOOLS_FLAGSTAT.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_FLAGSTAT.out.flagstat.collect { it[1] })

    ch_branch_status = ch_branch_status
        .mix(ch_samples.map { meta -> [meta, 'alignment', 'SAMTOOLS_INDEX', 'ok', '', ''] })
        .mix(branchStatus(ch_samples, FASTQC.out.zip.map { meta, zip -> [meta - meta.subMap('type'), zip] }.groupTuple(), 'qc', 'FASTQC'))
        .mix(branchStatus(ch_samples, SAMTOOLS_STATS.out.stats, 'qc', 'SAMTOOLS_STATS'))
        .mix(branchStatus(ch_samples, SAMTOOLS_FLAGSTAT.out.flagstat, 'qc', 'SAMTOOLS_FLAGSTAT'))

    // No capture BED: PacBio runs here are WGS.
    // MOSDEPTH also feeds sex inference below, so it is not best-effort any more.
    // mosdepth 0.3.14 module: version on the `versions` topic; no quantize labels.
    MOSDEPTH(bam_bai_ch.map { meta, bam, bai -> [meta, bam, bai, []] }, fasta, [])
    ch_multiqc_files = ch_multiqc_files.mix(MOSDEPTH.out.global_txt.collect { it[1] })
    ch_multiqc_files = ch_multiqc_files.mix(MOSDEPTH.out.summary_txt.collect { it[1] })

    // Lidya --assay capture: coverage QC against the targets (SMRT Link Target Enrichment
    // metrics), <outdir>/target_qc/<id>.target_qc.tsv and <id>.target_coverage.tsv. QC branch:
    // a failure is recorded, the run goes on.
    if (capture) {
        MOSDEPTH_TARGETS(bam_bai_ch.combine(ch_capture_targets), fasta, [])
        TARGET_QC(
            bam_bai_ch
                .join(MOSDEPTH_TARGETS.out.regions_bed)
                .join(MOSDEPTH_TARGETS.out.thresholds_bed),
            ch_capture_targets,
            ch_capture_padded)
        st_mosdepth_targets = branchStatus(ch_samples, MOSDEPTH_TARGETS.out.thresholds_bed, 'qc', 'MOSDEPTH_TARGETS')
        ch_branch_status = ch_branch_status
            .mix(st_mosdepth_targets)
            .mix(branchStatus(ch_samples, TARGET_QC.out.summary, 'qc', 'TARGET_QC', [st_mosdepth_targets]))
    }

    // A configured BED that does not exist fails the branches that read it (sv: sawfish,
    // repeats: TRGT ploidy), never the run (owner rule R3, FAILURE_MODEL.md 3.1.4).
    def expected_cn_xx_bed = file(params.expected_cn_xx ?: "${projectDir}/assets/sawfish/expected_cn/expected_cn.hg38.XX.bed")
    def expected_cn_xy_bed = file(params.expected_cn_xy ?: "${projectDir}/assets/sawfish/expected_cn/expected_cn.hg38.XY.bed")
    def ploidy_config_error = [expected_cn_xx_bed, expected_cn_xy_bed]
        .findAll { bed -> !bed.exists() }
        .collect { bed -> "expected copy-number BED not found: ${bed}".toString() }
        .join('; ')

    //
    // Lidya: sex / karyotype per sample. ch_karyotype keeps the BAM's meta, so it joins with
    // every per-sample channel.
    // wgs: as PacBio HiFi-human-WGS-WDL v4.1.0 does it (mosdepth chrY / autosome depth >
    //      max_norm_female_chry_depth = XY). A samplesheet `karyotype` or `sex` value
    //      overrides it. Published to <outdir>/sex/<id>.sex.{tsv,json}.
    // repeat: targeted (PureTarget) data, where the whole-chromosome depth rule is not
    //      valid, so only the samplesheet `karyotype` or `sex` is used. Without one TRGT
    //      gets XX (its default) and a warning is logged; nothing is published under sex/.
    //
    if (params.workflow == 'repeat') {
        def sex_to_karyotype = ['MALE': 'XY', 'M': 'XY', 'XY': 'XY', 'FEMALE': 'XX', 'F': 'XX', 'XX': 'XX']
        ch_karyotype_given = bam_bai_ch.map { meta, _bam, _bai ->
            def karyotype = sex_to_karyotype[(meta.karyotype ?: '').toString().toUpperCase()] ?:
                sex_to_karyotype[(meta.sex ?: '').toString().toUpperCase()]
            [meta, karyotype ?: '']
        }
        // one warning per run naming every sample without a value (not one per sample and consumer)
        ch_karyotype_given
            .filter { _meta, karyotype -> !karyotype }
            .map { meta, _karyotype -> meta.id }
            .collect()
            .subscribe { ids ->
                log.warn("No karyotype or sex in the sample sheet for ${ids.sort().join(', ')}: the repeat workflow does not infer sex from targeted data, so TRGT uses XX. chrX loci (FMR1, AR, ...) need the sample sheet value.")
            }
        ch_karyotype = ch_karyotype_given.map { meta, karyotype -> [meta, karyotype ?: 'XX'] }
        ch_karyotype_source = ch_karyotype_given.map { meta, karyotype -> [meta, karyotype ? 'samplesheet' : 'default_xx_undetermined'] }
    }
    else if (capture) {
        // Lidya --assay capture: whole-chromosome depth says nothing about sex on a panel, so
        // INFER_SEX does not run and --sex (required) is the karyotype of every sample. A
        // sample sheet karyotype / sex that disagrees with it stops the run (never a guess).
        def capture_sex_to_karyotype = ['MALE': 'XY', 'M': 'XY', 'XY': 'XY', 'FEMALE': 'XX', 'F': 'XX', 'XX': 'XX']
        ch_karyotype = bam_bai_ch.map { meta, _bam, _bai ->
            def given = capture_sex_to_karyotype[(meta.karyotype ?: '').toString().toUpperCase()] ?:
                capture_sex_to_karyotype[(meta.sex ?: '').toString().toUpperCase()]
            if (given && given != params.sex) {
                error("Sample ${meta.id}: sample sheet karyotype/sex ${given} disagrees with --sex ${params.sex}")
            }
            [meta, params.sex]
        }
        ch_karyotype_source = ch_karyotype.map { meta, _karyotype -> [meta, 'sex_parameter'] }
        ch_branch_status = ch_branch_status.mix(branchNotRequested(ch_samples, 'karyotype', 'INFER_SEX',
            capture_off("sex is not inferred from panel coverage; karyotype ${params.sex} from --sex")))
    }
    else {
        INFER_SEX(MOSDEPTH.out.summary_txt, params.max_norm_female_chry_depth)
        ch_karyotype = INFER_SEX.out.karyotype.map { meta, karyotype_file -> [meta, karyotype_file.text.trim()] }
        // where the karyotype came from (samplesheet_karyotype | samplesheet_sex | inferred |
        // default_xx_undetermined), the `source` column of <id>.sex.tsv
        ch_karyotype_source = INFER_SEX.out.report.map { meta, tsv, _json ->
            def lines = tsv.text.readLines()
            def header = lines[0].tokenize('\t')
            def values = lines[1].split('\t', -1).toList()
            [meta, values[header.indexOf('source')] ?: 'unknown']
        }
        ch_branch_status = ch_branch_status.mix(branchStatus(ch_samples, INFER_SEX.out.karyotype, 'karyotype', 'INFER_SEX'))
    }

    // XX or XY expected-copy-number BED per sample, by karyotype. It is the ploidy BED for
    // TRGT dropouts (must match TRGT --karyotype), and the sawfish / HiFiCNV BED below.
    ch_karyotype_ploidy = ch_karyotype.map { meta, karyotype ->
        [meta, karyotype, karyotype == 'XY' ? expected_cn_xy_bed : expected_cn_xx_bed]
    }

    // Expected copy number per sample for sawfish / HiFiCNV: an explicit --expected_cn wins
    // for every sample, else the XX or XY BED by karyotype.
    ch_expected_cn = ch_karyotype
        .combine(expected_cn)
        .map { meta, karyotype, _meta_cn, override_bed ->
            [meta, override_bed ?: (karyotype == 'XY' ? expected_cn_xy_bed : expected_cn_xx_bed)]
        }

    // TRGT catalog and disease-locus thresholds.
    // Catalog: --trgt_catalog, a genome-wide catalog: adotto_strchive_v2.29.1 (PacBio WDL
    // v4.1.0 recipe with STRchive v2.29.1, assets/repeats/build_trgt_catalog.sh) or PacBio's
    // adotto_strchive_20250827 (assets/repeats/fetch_trgt_catalog.sh); docs/usage.md.
    // Without --trgt_catalog (non-k8s profiles, tests) the shipped 82-locus STRchive v2.29.1
    // disease catalog is the configured catalog. A configured catalog that does not exist is a
    // `repeats` branch failure (TRGT does not run): never a substitute catalog (owner rule R1,
    // FAILURE_MODEL.md 3.1.4). Same for a missing thresholds file. meta.genome_wide sizes
    // TRGT_GENOTYPE.
    def shipped_trgt_catalog = file("${projectDir}/assets/repeats/STRchive-disease-loci.v2.29.1.hg38.TRGT.bed", checkIfExists: true)
    def trgt_catalog_file = params.trgt_catalog ? file(params.trgt_catalog) : shipped_trgt_catalog
    def trgt_thresholds_file = file(params.trgt_disease_thresholds ?: "${projectDir}/assets/repeats/disease_loci_thresholds.hg38.tsv")
    def trgt_config_error = ''
    if (!trgt_catalog_file.exists()) {
        trgt_config_error = "catalog not found: ${params.trgt_catalog}".toString()
    }
    else if (params.workflow == 'wgs' && !trgt_thresholds_file.exists()) {
        trgt_config_error = "disease thresholds not found: ${params.trgt_disease_thresholds}".toString()
    }
    else if (ploidy_config_error) {
        // TRGT reads the XX / XY BED as its ploidy BED (must match --karyotype)
        trgt_config_error = ploidy_config_error
    }
    if (!capture && trgt_config_error && (!params.skip_trgt || params.workflow == 'repeat')) {
        log.warn("TRGT not run (repeats branch failed): ${trgt_config_error}")
    }
    def trgt_catalog_ch = channel.value([[id: trgt_catalog_file.name, genome_wide: trgt_catalog_file != shipped_trgt_catalog], trgt_catalog_file])

    //if whole genome sequencing call CNV and SV call the WGS workflow + phase
    if (params.workflow == 'wgs') {

        if (!params.skip_snp) {
            // Lidya: chrX / chrY ploidy of the SNV calls per sample (owner decision 2026-12-11,
            // not in the PacBio WDL): DeepVariant calls XY samples haploid on chrX / chrY
            // outside the PARs and XX samples diploid. A sample whose sex could not be
            // determined (no sample sheet value, no coverage call) is called diploid, never
            // guessed haploid; the mode and its reason go into the detail of the snv row of
            // <outdir>/pipeline_info/<id>.branch_status.tsv. A --deepvariant_par_bed that does
            // not exist fails the snv branch, not the run (no haploid calling without PARs).
            def dv_par_bed_file = file(params.deepvariant_par_bed ?: "${projectDir}/assets/deepvariant/GRCh38_PAR.bed")
            def snv_config_error = params.snv_caller == 'deepvariant' && !dv_par_bed_file.exists()
                ? "DeepVariant PAR BED not found: ${dv_par_bed_file}".toString()
                : ''
            if (snv_config_error) {
                log.warn("DeepVariant not run (snv branch failed): ${snv_config_error}")
            }
            ch_snv_ploidy = ch_karyotype.join(ch_karyotype_source).map { meta, karyotype, source ->
                def note = params.snv_caller != 'deepvariant'
                    ? 'ploidy: diploid chrX/chrY (gatk4: haploid chrX/chrY calling is wired for DeepVariant only)'
                    : karyotype == 'XY'
                        ? "ploidy: haploid chrX/chrY outside PAR (DeepVariant --haploid_contigs=chrX,chrY --par_regions_bed=${dv_par_bed_file.name}; karyotype XY, source ${source})"
                        : source == 'default_xx_undetermined'
                            ? 'ploidy: diploid chrX/chrY (karyotype undetermined: no sample sheet value and no coverage call; haploid calling needs a known XY karyotype)'
                            : "ploidy: diploid chrX/chrY (karyotype XX, source ${source})"
                [meta, capture ? "${note}; regions: --targets + ${params.target_padding} bp padding".toString() : note.toString()]
            }
            ch_snv_ploidy
                .filter { _meta, note -> note.contains('undetermined') }
                .map { meta, _note -> meta.id }
                .collect()
                .subscribe { ids ->
                    log.warn("Sex undetermined for ${ids.sort().join(', ')}: DeepVariant calls chrX/chrY diploid for these samples. Give `karyotype` or `sex` in the sample sheet for haploid XY calling.")
                }

            //gatk or deepvariant snp calling
            BAM_SNP_VARIANT_CALLING(
                snv_config_error ? ordered_bam_ch.filter { _row -> false } : ordered_bam_ch,
                ordered_bai_ch,
                fasta,
                fasta_fai,
                dict,
                dbsnp,
                dbsnp_tbi,
                // --assay capture: DeepVariant on the targets + padding (SMRT Link Target Enrichment)
                capture ? ch_capture_padded.map { bed -> [[id: 'targets_padded'], bed] } : intervals,
                ch_karyotype,
                channel.value([[id: 'par_regions'], dv_par_bed_file]))

            ch_versions = ch_versions.mix(BAM_SNP_VARIANT_CALLING.out.versions)

            // Lidya QC: variant-level stats (counts, Ts/Tv, quality) into MultiQC
            BCFTOOLS_STATS(BAM_SNP_VARIANT_CALLING.out.vcf_ch,
                [[], []], [[], []], [[], []], [[], []], [[], []])
            ch_versions = ch_versions.mix(BCFTOOLS_STATS.out.versions)
            ch_multiqc_files = ch_multiqc_files.mix(BCFTOOLS_STATS.out.stats.collect { it[1] })

            //join the bam and bai and vcf based off the meta id (ensure correct order)
            bam_bai_vcf_snp_ch = bam_bai_ch.join(BAM_SNP_VARIANT_CALLING.out.vcf_ch)

            st_snv = snv_config_error
                ? branchConfigFailed(ch_samples, 'snv', 'DEEPVARIANT_RUNDEEPVARIANT', snv_config_error)
                : branchStatusSampleNote(
                    branchStatus(ch_samples, BAM_SNP_VARIANT_CALLING.out.vcf_ch, 'snv',
                        params.snv_caller == 'gatk4' ? 'GATK4_HAPLOTYPECALLER' : 'DEEPVARIANT_RUNDEEPVARIANT'),
                    ch_snv_ploidy)
            ch_branch_status = ch_branch_status
                .mix(st_snv)
                .mix(branchStatus(ch_samples, BCFTOOLS_STATS.out.stats, 'qc', 'BCFTOOLS_STATS', [st_snv]))
        }
        else {
            st_snv = branchNotRequested(ch_samples, 'snv', 'DEEPVARIANT_RUNDEEPVARIANT', '--skip_snp')
            ch_branch_status = ch_branch_status.mix(st_snv)
        }

        if (!params.skip_sv) {
            // sawfish inputs that do not exist (--expected_cn, the XX / XY BEDs,
            // --cnv_excluded_regions) fail the sv branch only: sawfish gets no sample, the
            // rest of the run goes on (owner rule R3; was a launch error that stopped the run).
            def sv_config_missing = []
            if (params.sv_caller == 'sawfish') {
                if (params.expected_cn) {
                    if (!file(params.expected_cn).exists()) {
                        sv_config_missing << "expected copy-number BED not found: ${params.expected_cn}".toString()
                    }
                }
                else if (ploidy_config_error) {
                    sv_config_missing << ploidy_config_error
                }
                // --assay capture runs sawfish with --disable-cnv: no CNV excluded regions
                if (!capture && params.cnv_excluded_regions && !file(params.cnv_excluded_regions).exists()) {
                    sv_config_missing << "CNV excluded regions not found: ${params.cnv_excluded_regions}".toString()
                }
            }
            def sv_config_error = sv_config_missing.join('; ')
            if (sv_config_error) {
                log.warn("sawfish not run (sv branch failed): ${sv_config_error}")
            }

            //pbsv or sawfish structural variant calling
            // Prepare MAF VCF input only for SAWFISH when SNV calls are available
            if (params.sv_caller == 'sawfish' && !params.skip_snp) {
                // Create all three channels from bam_bai_vcf_snp_ch
                (sv_input_bam_ch, sv_input_bai_ch, sv_input_maf_ch) = bam_bai_vcf_snp_ch.multiMap { meta, bam, bai, vcf, _tbi ->
                    bam: [meta, bam]
                    bai: [meta, bai]
                    maf: [meta, vcf]
                }
            } else {
                // Use ordered channels when:
                // 1) sv_caller is not 'sawfish', OR
                // 2) sv_caller is 'sawfish' but skip_snp is true
                sv_input_bam_ch = ordered_bam_ch
                sv_input_bai_ch = ordered_bai_ch
                // per sample, no MAF VCF (joined by meta inside the subworkflow)
                sv_input_maf_ch = ordered_bam_ch.map { meta, _bam -> [meta, []] }
            }

            BAM_SV_VARIANT_CALLING(
                // a missing sawfish input: no sample reaches sawfish (sv branch failed below)
                sv_config_error ? sv_input_bam_ch.filter { _row -> false } : sv_input_bam_ch,
                sv_input_bai_ch,
                fasta,
                fasta_fai,
                ch_expected_cn,
                sv_input_maf_ch,
                capture ? channel.value([[:], []]) : cnv_excluded_regions,
                // --assay capture: SV calls kept where they overlap the padded targets
                capture ? ch_capture_padded : [])

            ch_versions = ch_versions.mix(BAM_SV_VARIANT_CALLING.out.versions)

            // sawfish reads the DeepVariant VCF as its MAF source: no SNV calls, no sawfish
            // (running it without the MAF would be a different method)
            st_sv = sv_config_error
                ? branchConfigFailed(ch_samples, 'sv', 'SAWFISH_JOINTCALL', sv_config_error)
                : branchStatus(ch_samples, BAM_SV_VARIANT_CALLING.out.vcf_ch, 'sv',
                    params.sv_caller == 'sawfish' ? 'SAWFISH_JOINTCALL' : 'PBSV_CALL',
                    (params.sv_caller == 'sawfish' && !params.skip_snp) ? [st_snv] : [])
            if (capture) {
                st_sv = branchStatusNote(st_sv,
                    "assay capture: ${params.sv_caller == 'sawfish' ? 'sawfish --disable-cnv (no copy-number calls); ' : ''}calls kept where they overlap --targets + ${params.target_padding} bp".toString())
            }
        }
        else {
            st_sv = branchNotRequested(ch_samples, 'sv', 'SAWFISH_JOINTCALL', '--skip_sv')
        }
        ch_branch_status = ch_branch_status.mix(st_sv)

        //
        // Lidya: paralogous / segmental-duplication genes with Paraphase, as in PacBio
        // HiFi-human-WGS-WDL v4.1.0: on the plain aligned BAM (not haplotagged), all regions
        // (SMN1/SMN2, GBA, CYP21A2, HBA1/HBA2, PMS2, STRC, F8, ...). Carrier screening input.
        // Published under <outdir>/paraphase/.
        //
        // Optional: retried once, then ignored (conf/modules.config); the result per sample is
        // in optional_failures.tsv, with one paraphase_region row per region Paraphase logged as
        // "Gene processing failed for" (it exits 0 when a single region panics, as in the WDL).
        if (!capture && !params.skip_paraphase) {
            PARAPHASE(
                bam_bai_ch,
                fasta_with_fai_ch,
                [[:], []]  // no custom region config: Paraphase's built-in GRCh38 regions
            )
            ch_paraphase_regions = PARAPHASE.out.failed_regions.flatMap { meta, failed ->
                failed.readLines()
                    .findAll { line -> line.trim() }
                    .collect { line -> [meta, line.trim().replaceAll(/\s+/, ' ')] }
            }
            ch_optional_status = ch_optional_status
                .mix(optionalStepStatus(ch_samples, PARAPHASE.out.json, 'paraphase'))
                .mix(ch_paraphase_regions.map { meta, line -> [meta, 'paraphase_region', 'failed', line] })
            // per-region failures: rows of the paralogs branch (the branch stays ok for the others)
            ch_branch_status = ch_branch_status
                .mix(branchStatus(ch_samples, PARAPHASE.out.json, 'paralogs', 'PARAPHASE'))
                .mix(ch_paraphase_regions.map { meta, line -> [meta, 'paralogs_region', 'PARAPHASE', 'failed', '', line] })
        }
        else {
            def paraphase_off = capture ? capture_off('Paraphase on capture data needs --targeted and a panel-matched region config; none is set up yet') : '--skip_paraphase'
            ch_optional_status = ch_optional_status.mix(optionalStepNotRun(ch_samples, 'paraphase', paraphase_off))
            ch_branch_status = ch_branch_status.mix(branchNotRequested(ch_samples, 'paralogs', 'PARAPHASE', paraphase_off))
        }

        //
        // Lidya: mitochondrial variants with heteroplasmy (MitorSaw), as in PacBio
        // HiFi-human-WGS-WDL v4.1.0: on the plain aligned BAM; the reference must contain chrM.
        // Published under <outdir>/mito/.
        //
        if (!capture && !params.skip_mitorsaw) {
            MITORSAW_HAPLOTYPE(
                bam_bai_ch,
                fasta_with_fai_ch,
                true,   // haplotype statistics JSON (--output-hap-stats), as the WDL
                false   // no debug output
            )
            ch_optional_status = ch_optional_status.mix(optionalStepStatus(ch_samples, MITORSAW_HAPLOTYPE.out.vcf, 'mitorsaw'))
            ch_branch_status = ch_branch_status.mix(branchStatus(ch_samples, MITORSAW_HAPLOTYPE.out.vcf, 'mito', 'MITORSAW_HAPLOTYPE'))
        }
        else {
            def mitorsaw_off = capture ? capture_off('MitorSaw is a whole-genome mtDNA caller (heteroplasmy, NUMT remapping); a panel MT-RNR1 target is typed from the SNV calls by pb-StarPhase / PharmCAT') : '--skip_mitorsaw'
            ch_optional_status = ch_optional_status.mix(optionalStepNotRun(ch_samples, 'mitorsaw', mitorsaw_off))
            ch_branch_status = ch_branch_status.mix(branchNotRequested(ch_samples, 'mito', 'MITORSAW_HAPLOTYPE', mitorsaw_off))
        }

        //
        // Lidya: LPA KIV2 and FSHD D4Z4 repeat copy number with Kivvi 1.1.0, as in PacBio
        // HiFi-human-WGS-WDL v4.1.0: on the plain aligned BAM, one run per target, VCF bgzipped
        // and tabix-indexed. Needs 25-30x WGS (30x or more for D4Z4). Optional: retried once,
        // then ignored (the WDL logs "presumably due to low coverage" and goes on); the result
        // per sample and target is in optional_failures.tsv. Published under
        // <outdir>/repeats/kivvi/.
        //
        if (!capture && !params.skip_kivvi) {
            KIVVI_KIV2(bam_bai_ch, 'kiv2')
            KIVVI_D4Z4(bam_bai_ch, 'd4z4')

            BCFTOOLS_SORT_KIVVI(
                KIVVI_KIV2.out.vcf.map { meta, vcf -> [meta + [kivvi_target: 'kiv2'], vcf] }
                    .mix(KIVVI_D4Z4.out.vcf.map { meta, vcf -> [meta + [kivvi_target: 'd4z4'], vcf] })
            )
            ch_kivvi_vcf = BCFTOOLS_SORT_KIVVI.out.vcf
                .join(BCFTOOLS_SORT_KIVVI.out.index)
                .map { meta, vcf, tbi -> [meta - meta.subMap('kivvi_target'), meta.kivvi_target, vcf, tbi] }
            // a result below the coverage Kivvi needs (25x KIV2, 30x D4Z4) keeps status ok
            // with a low_coverage note in the detail
            ch_mean_cov = MOSDEPTH.out.summary_txt.map { meta, summary -> [meta, mosdepthMeanCoverage(summary)] }
            ch_optional_status = ch_optional_status
                .mix(kivviCoverageNote(optionalStepStatus(ch_samples, ch_kivvi_vcf.filter { row -> row[1] == 'kiv2' }, 'kivvi_kiv2'), ch_mean_cov, 25))
                .mix(kivviCoverageNote(optionalStepStatus(ch_samples, ch_kivvi_vcf.filter { row -> row[1] == 'd4z4' }, 'kivvi_d4z4'), ch_mean_cov, 30))
            ch_branch_status = ch_branch_status
                .mix(kivviBranchCoverageNote(branchStatus(ch_samples, ch_kivvi_vcf.filter { row -> row[1] == 'kiv2' }, 'kivvi_kiv2', 'KIVVI_KIV2'), ch_mean_cov, 25))
                .mix(kivviBranchCoverageNote(branchStatus(ch_samples, ch_kivvi_vcf.filter { row -> row[1] == 'd4z4' }, 'kivvi_d4z4', 'KIVVI_D4Z4'), ch_mean_cov, 30))
        }
        else {
            def kivvi_off = capture ? capture_off('Kivvi needs 25-30x whole-genome depth at LPA KIV-2 / D4Z4') : '--skip_kivvi'
            ch_optional_status = ch_optional_status
                .mix(optionalStepNotRun(ch_samples, 'kivvi_kiv2', kivvi_off))
                .mix(optionalStepNotRun(ch_samples, 'kivvi_d4z4', kivvi_off))
            ch_branch_status = ch_branch_status
                .mix(branchNotRequested(ch_samples, 'kivvi_kiv2', 'KIVVI_KIV2', kivvi_off))
                .mix(branchNotRequested(ch_samples, 'kivvi_d4z4', 'KIVVI_D4Z4', kivvi_off))
        }

        // Lidya (FAILURE_MODEL.md O-F4): --skip_phase is forbidden in the k8s (Genesus) profile.
        // MethBat, TRGT and StarPhase would run on the unphased BAM and report ok.
        if (params.skip_phase && workflow.profile.tokenize(',').contains('k8s')) {
            error("--skip_phase is not allowed with -profile k8s: methylation, repeats and PGx need the HiPhase-haplotagged BAM (FAILURE_MODEL.md O-F4)")
        }
        // Co-phase all available SNV and SV calls in a single HiPhase invocation.
        hiphase_enabled = !params.skip_phase && (!params.skip_snp || !params.skip_sv)
        // Configuration that runs methylation / repeats / PGx without phasing is static
        // (--skip_phase); the status rows say so. A HiPhase FAILURE never falls back to the
        // unphased BAM: those steps are then blocked by `phasing`.
        def unphased_note = hiphase_enabled ? '' : 'unphased by configuration (--skip_phase)'
        if (!capture && !params.skip_trgt && !hiphase_enabled) {
            log.warn("TRGT runs without HiPhase (--skip_phase, or no SNV and no SV calls): the spanning reads carry no haplotags, so the dropout check reports PhasingDropout at every covered diploid locus and every call at those loci in repeats/<id>.disease_loci.tsv becomes no_call (strict dropout rule). Keep phasing on for the repeats panel.")
        }
        if (hiphase_enabled) {
            hiphase_input_ch = bam_bai_ch

            if (!params.skip_snp) {
                hiphase_input_ch = hiphase_input_ch.join(BAM_SNP_VARIANT_CALLING.out.vcf_ch)
            }
            else {
                hiphase_input_ch = hiphase_input_ch.map { meta, bam, bai ->
                    [meta, bam, bai, [], []]
                }
            }

            if (!params.skip_sv) {
                // FAILURE_MODEL.md 3.1.3 (owner decision O-F2): a sample whose SV branch failed
                // is phased on its SNV calls only (HiPhase takes any number of --vcf inputs).
                // The join still waits for the SV branch to finish; co_phased_sv records it.
                hiphase_input_ch = hiphase_input_ch
                    .join(BAM_SV_VARIANT_CALLING.out.vcf_ch.map { meta, vcf, tbi -> [meta, [vcf, tbi]] }, remainder: true)
                    .filter { row -> row.size() == 6 && row[1] != null }
                    .map { meta, bam, bai, snv, snv_index, sv -> [meta, bam, bai, snv, snv_index, sv ? sv[0] : [], sv ? sv[1] : []] }
            }
            else {
                hiphase_input_ch = hiphase_input_ch.map { meta, bam, bai, snv, snv_index ->
                    [meta, bam, bai, snv, snv_index, [], []]
                }
            }

            hiphase_input_ch = hiphase_input_ch.map { meta, bam, bai, snv, snv_index, sv, sv_index ->
                [meta, bam, bai, snv, snv_index, sv, sv_index, []]
            }

            HIPHASE(
                hiphase_input_ch,
                fasta_with_fai_ch,
                true,  // output haplotagged BAM and its index
                true, // summary file
                true, // blocks file
                true,  // phasing statistics
                true, // haplotag assignments
                'csv'  // file format
            )

            phased_bam_bai_ch = HIPHASE.out.bams.join(HIPHASE.out.bams_indexes)

            st_phasing = branchStatus(ch_samples, phased_bam_bai_ch, 'phasing', 'HIPHASE',
                    params.skip_snp ? [] : [st_snv])
                .map { row -> [row[0], row] }
                .join(HIPHASE.out.sv_vcfs.map { meta, _vcf -> [meta, true] }, remainder: true)
                .filter { row -> row[1] != null }
                .map { _meta, row, co_phased ->
                    row[3] == 'ok'
                        ? row[0..4] + [params.skip_sv ? 'co_phased_sv=false (SV not requested)' : "co_phased_sv=${co_phased ? 'true' : 'false (sv branch did not finish)'}".toString()]
                        : row
                }
        }
        else {
            st_phasing = branchNotRequested(ch_samples, 'phasing', 'HIPHASE', '--skip_phase')
        }
        ch_branch_status = ch_branch_status.mix(st_phasing)
        // steps that need the haplotagged BAM: blocked when phasing failed or was blocked
        def phasing_upstream = hiphase_enabled ? [st_phasing] : []

        // Annotate SNVs only after the combined HiPhase stage has completed.
        if (!params.skip_snp && !params.skip_ensemblvep) {
            ch_snv_vcf_to_vep = hiphase_enabled
                ? HIPHASE.out.vcfs
                : BAM_SNP_VARIANT_CALLING.out.vcf_ch.map { meta, vcf, _tbi -> [meta, vcf] }

            VCF_ANNOTATE_ENSEMBLVEP_SNP (
                ch_snv_vcf_to_vep.map { meta, vcf -> [meta + [file_name: vcf.baseName - '.vcf'], vcf, []] }, // [meta, vcf, [custom files]]
                fasta,
                vep_genome,
                vep_species,
                vep_cache_version,
                vep_cache,
                []
            )
            // Lidya failure model: an ignored VEP failure gets a status row (never silent);
            // blocked, not failed, when the SNV calls or the phasing it reads did not finish.
            ch_branch_status = ch_branch_status.mix(branchStatus(ch_samples, VCF_ANNOTATE_ENSEMBLVEP_SNP.out.vcf_tbi.map { row -> [row[0] - row[0].subMap('file_name'), row[1]] }, 'vep_snv', 'ENSEMBLVEP_VEP', [st_snv] + phasing_upstream))
        }

        // Annotate SVs only after the combined HiPhase stage has completed.
        if (!params.skip_sv && !params.skip_ensemblvep) {
            ch_sv_vcf_to_vep = hiphase_enabled
                ? HIPHASE.out.sv_vcfs
                : BAM_SV_VARIANT_CALLING.out.vcf_ch.map { meta, vcf, _tbi -> [meta, vcf] }

            VCF_ANNOTATE_ENSEMBLVEP_SV (
                ch_sv_vcf_to_vep.map { meta, vcf -> [meta + [file_name: vcf.baseName - '.vcf'], vcf, []] }, // [meta, vcf, [custom files]]
                fasta,
                vep_genome,
                vep_species,
                vep_cache_version,
                vep_cache,
                []
            )
            ch_branch_status = ch_branch_status.mix(branchStatus(ch_samples, VCF_ANNOTATE_ENSEMBLVEP_SV.out.vcf_tbi.map { row -> [row[0] - row[0].subMap('file_name'), row[1]] }, 'vep_sv', 'ENSEMBLVEP_VEP', [st_sv] + phasing_upstream))
        }

        if (capture) {
            ch_branch_status = ch_branch_status.mix(branchNotRequested(ch_samples, 'hificnv', 'HIFICNV',
                capture_off('depth-based copy number assumes whole-genome coverage')))
        }
        else if (!params.skip_hificnv) {
            // Use phased alignments and phased SNV calls for minor-allele-frequency information  when HiPhase ran.
            if (hiphase_enabled && !params.skip_snp) {
                cnv_input_bam_bai_maf_ch = phased_bam_bai_ch
                    .join(HIPHASE.out.vcfs)
            }
            // HiPhase ran without SNV calls (SV-only): use the phased BAM/BAI and no MAF VCF.
            else if (hiphase_enabled) {
                cnv_input_bam_bai_maf_ch = phased_bam_bai_ch.map { meta, bam, bai ->
                    [meta, bam, bai, []]
                }
            }
            // HiPhase did not run, but SNV calls exist: use the original BAM/BAI and unphased SNV VCF.
            else if (!params.skip_snp) {
                cnv_input_bam_bai_maf_ch = bam_bai_vcf_snp_ch.map { meta, bam, bai, vcf, _tbi ->
                    [meta, bam, bai, vcf]
                }
            }
            // Neither HiPhase nor SNV calls are available: use the original BAM/BAI and no MAF VCF.
            else {
                cnv_input_bam_bai_maf_ch = bam_bai_ch.map { meta, bam, bai ->
                    [meta, bam, bai, []]
                }
            }

            BAM_CNV_VARIANT_CALLING(
                cnv_input_bam_bai_maf_ch
                    .join(ch_expected_cn)
                    .map { meta, bam, bai, vcf, cn_bed -> [meta + [file_name: bam.baseName], bam, bai, vcf, cn_bed] },
                fasta,
                cnv_excluded_regions
            )
            ch_versions = ch_versions.mix(BAM_CNV_VARIANT_CALLING.out.versions)
            ch_cnv_vcf = BAM_CNV_VARIANT_CALLING.out.vcf_indexed.map { meta, vcf, _tbi -> [meta, vcf] }
            // Lidya failure model: HiFiCNV is not a Genesus source (sawfish is); its ignored
            // failure still gets a status row so it is never silent when turned on.
            st_hificnv = branchStatus(ch_samples, ch_cnv_vcf.map { row -> [row[0] - row[0].subMap('file_name'), row[1]] }, 'hificnv', 'HIFICNV', (params.skip_snp ? [] : [st_snv]) + phasing_upstream)
            ch_branch_status = ch_branch_status.mix(st_hificnv)

            if (!params.skip_ensemblvep) {
                VCF_ANNOTATE_ENSEMBLVEP_CNV (
                    ch_cnv_vcf.map { meta, vcf -> [meta + [file_name: vcf.baseName - '.vcf'], vcf, []] }, // [meta, vcf, [custom files]]
                    fasta,
                    vep_genome,
                    vep_species,
                    vep_cache_version,
                    vep_cache,
                    []
                )
                ch_branch_status = ch_branch_status.mix(branchStatus(ch_samples, VCF_ANNOTATE_ENSEMBLVEP_CNV.out.vcf_tbi.map { row -> [row[0] - row[0].subMap('file_name'), row[1]] }, 'vep_cnv', 'ENSEMBLVEP_VEP', [st_hificnv]))
            }
        }

        // CpG methylation scoring with pbcpgtools
        if (capture) {
            ch_branch_status = ch_branch_status.mix(branchNotRequested(ch_samples, 'pbcpgtools', 'PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES',
                capture_off(capture_methylation_reason)))
        }
        else if (!params.skip_cpg) {
            cpg_bam_bai_ch = hiphase_enabled ? phased_bam_bai_ch : bam_bai_ch

            // Call pbcpgtools alignedbamtocpgscores
            PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES(
                cpg_bam_bai_ch.map { meta, bam, bai -> [meta + [file_name: bam.baseName], bam, bai] }
                )

            ch_versions = ch_versions.mix(PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES.out.versions)
            // Lidya failure model: pb-CpG-tools is not the Genesus methylation source (MethBat
            // is); its ignored failure still gets a status row.
            ch_branch_status = ch_branch_status.mix(branchStatus(ch_samples, PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES.out.combined_bed.map { row -> [row[0] - row[0].subMap('file_name'), row[1]] }, 'pbcpgtools', 'PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES', phasing_upstream))
        }

        //
        // Lidya: methylation with MethBat, as in PacBio HiFi-human-WGS-WDL v4.1.0 (which
        // replaced pb-CpG-tools with it in v4.0.0): pileup of 5mC and 5hmC, haplotype-resolved,
        // on the HiPhase haplotagged BAM, then `methbat profile` over CpG islands. Runs next to
        // pb-CpG-tools by default; the k8s profile turns pb-CpG-tools off (Genesus converts the
        // MethBat pileup into the per-site files its methylation screen reads).
        // Without HiPhase the pileup has Total rows only (no hap1 / hap2); the status row says
        // so. Optional: retried once, then ignored; the profile runs only for samples whose
        // pileup succeeded. Published under <outdir>/methbat/.
        //
        def methbat_regions_file = file(params.methbat_regions ?: "${projectDir}/assets/methbat/cpgIslandExt.sorted.hg38.tsv")
        if (!capture && !params.skip_methbat && !methbat_regions_file.exists()) {
            // a configured input that does not exist fails the branch, not the run
            log.warn("MethBat not run (methylation branch failed): regions file ${methbat_regions_file} not found")
            def methbat_missing = "MethBat regions not found: ${methbat_regions_file}".toString()
            ch_branch_status = ch_branch_status
                .mix(branchConfigFailed(ch_samples, 'methylation', 'METHBAT_PILEUP', methbat_missing))
                .mix(ch_samples.map { meta -> [meta, 'methylation_profile', 'METHBAT_PROFILE', 'blocked', 'methylation', 'not run: input branch methylation did not finish'] })
            ch_optional_status = ch_optional_status
                .mix(ch_samples.map { meta -> [meta, 'methbat_pileup', 'failed', methbat_missing] })
        }
        else if (!capture && !params.skip_methbat) {
            // HiPhase failed: no sample in phased_bam_bai_ch, so MethBat does not run (blocked)
            methbat_bam_bai_ch = hiphase_enabled ? phased_bam_bai_ch : bam_bai_ch

            METHBAT_PILEUP(methbat_bam_bai_ch)
            METHBAT_PROFILE(METHBAT_PILEUP.out.cpg, methbat_regions_file)

            def methbat_unphased_note = 'unphased BAM (no HiPhase): Total rows only, no hap1 / hap2'
            ch_optional_status = ch_optional_status
                .mix(optionalStepStatus(ch_samples, METHBAT_PILEUP.out.cpg, 'methbat_pileup')
                    .map { meta, step, status, detail ->
                        [meta, step, status, status == 'ok' && !hiphase_enabled ? methbat_unphased_note : detail]
                    })
                .mix(optionalStepStatus(METHBAT_PILEUP.out.cpg.map { row -> row[0] }, METHBAT_PROFILE.out.profile, 'methbat_profile'))
                // no 5mC pileup (pileup failed): the profile did not run
                .mix(ch_samples
                    .map { meta -> [meta, 'methbat_profile'] }
                    .join(METHBAT_PILEUP.out.cpg.map { meta, _bed, _tbi -> [meta, 'ok'] }, remainder: true)
                    .filter { _meta, step, pileup -> step != null && pileup == null }
                    .map { meta, step, _pileup -> [meta, step, 'not_run', 'methbat_pileup failed'] })

            st_methylation = branchStatusNote(
                branchStatus(ch_samples, METHBAT_PILEUP.out.cpg, 'methylation', 'METHBAT_PILEUP', phasing_upstream),
                unphased_note)
            ch_branch_status = ch_branch_status
                .mix(st_methylation)
                .mix(branchStatus(ch_samples, METHBAT_PROFILE.out.profile, 'methylation_profile', 'METHBAT_PROFILE', [st_methylation]))
        }
        else {
            def methbat_off = capture ? capture_off(capture_methylation_reason) : '--skip_methbat'
            ch_optional_status = ch_optional_status
                .mix(optionalStepNotRun(ch_samples, 'methbat_pileup', methbat_off))
                .mix(optionalStepNotRun(ch_samples, 'methbat_profile', methbat_off))
            ch_branch_status = ch_branch_status
                .mix(branchNotRequested(ch_samples, 'methylation', 'METHBAT_PILEUP', methbat_off))
                .mix(branchNotRequested(ch_samples, 'methylation_profile', 'METHBAT_PROFILE', methbat_off))
        }

        //
        // Lidya: tandem repeats with TRGT, as in PacBio HiFi-human-WGS-WDL v4.1.0: on the
        // HiPhase haplotagged BAM when phasing ran, with the sample's karyotype. Adds the
        // per-sample disease-locus table and plots of the genotyped disease loci.
        // Published under <outdir>/repeats/.
        //
        if (!capture && !params.skip_trgt && trgt_config_error) {
            ch_optional_status = ch_optional_status
                .mix(ch_samples.map { meta -> [meta, 'trgt_catalog', 'failed', trgt_config_error] })
            ch_branch_status = ch_branch_status
                .mix(branchConfigFailed(ch_samples, 'repeats', 'TRGT_GENOTYPE', trgt_config_error))
                .mix(ch_samples.map { meta -> [meta, 'repeats_plots', 'TRGT_PLOT', 'blocked', 'repeats', 'not run: input branch repeats did not finish'] })
        }
        else if (!capture && !params.skip_trgt) {
            // HiPhase failed: no sample in phased_bam_bai_ch, so TRGT does not run (blocked)
            trgt_bam_bai_ch = hiphase_enabled ? phased_bam_bai_ch : bam_bai_ch

            REPEAT_CHARACTERIZATION(
                trgt_bam_bai_ch.join(ch_karyotype_ploidy),
                fasta,
                fasta_fai,
                trgt_catalog_ch,
                trgt_thresholds_file,
                params.trgt_min_support_reads)
            ch_optional_status = ch_optional_status.mix(REPEAT_CHARACTERIZATION.out.optional_status)
            // which TRGT catalog ran (also in the trgt_catalog columns of disease_loci.tsv)
            ch_optional_status = ch_optional_status.mix(
                ch_samples.map { meta -> [meta, 'trgt_catalog', 'ok', "${trgt_catalog_file != shipped_trgt_catalog ? 'genome-wide' : 'shipped disease'} catalog ${trgt_catalog_file.name}".toString()] })

            st_repeats = branchStatusNote(
                branchStatus(ch_samples, REPEAT_CHARACTERIZATION.out.disease_tsv, 'repeats', 'TRGT_DISEASE_SUMMARY', phasing_upstream),
                unphased_note)
            ch_branch_status = ch_branch_status
                .mix(st_repeats)
                .mix(branchStatusOverride(
                    branchStatus(ch_samples, REPEAT_CHARACTERIZATION.out.plots, 'repeats_plots', 'TRGT_PLOT', [st_repeats]),
                    REPEAT_CHARACTERIZATION.out.no_plot, 'ok', 'no disease locus genotyped: nothing to plot'))
        }
        else {
            def trgt_off = capture ? capture_off('PacBio gives no TRGT guidance for hybrid capture and the genome-wide catalog loci are mostly off-panel') : '--skip_trgt'
            ch_optional_status = ch_optional_status
                .mix(optionalStepNotRun(ch_samples, 'trgt_dropouts', trgt_off))
                .mix(optionalStepNotRun(ch_samples, 'trgt_plot', trgt_off))
            ch_branch_status = ch_branch_status
                .mix(branchNotRequested(ch_samples, 'repeats', 'TRGT_GENOTYPE', trgt_off))
                .mix(branchNotRequested(ch_samples, 'repeats_plots', 'TRGT_PLOT', trgt_off))
        }

        //
        // Lidya: pharmacogenomic diplotypes with pb-StarPhase, as in PacBio HiFi-human-WGS-WDL
        // v4.1.0: after HiPhase, on the phased SNV VCF, the phased sawfish SV VCF and the
        // haplotagged BAM (HLA, CYP2D6). The SV VCF is passed only when sv_caller is sawfish,
        // as the WDL (sawfish is its only SV caller). When SV calling was requested with sawfish
        // and the sv branch failed, StarPhase does not run (pgx blocked by sv): never a
        // StarPhase without the SV calls it was configured to use (FAILURE_MODEL.md 3.1.4).
        // No sawfish SV calls at all (--skip_sv, or sv_caller pbsv): StarPhase does not run and
        // pgx is blocked by sv (FAILURE_MODEL.md O-F3). It never reports ok without the SV
        // calls, since CYP2D6 / CYP2C19 deletions would go unassessed. Genesus never sends
        // --skip_sv (pacbio_service runs sawfish for PGx even when SV is not delivered).
        // Needs --starphase_db; a configured database path that does not exist is a pgx branch
        // failure (not a launch error, so a missing PGx DB cannot stop SNV). Without
        // --starphase_db the branch is not requested. Published under <outdir>/pgx/.
        //
        def starphase_not_run = ''
        def starphase_db_file = params.starphase_db ? file(params.starphase_db) : null
        if (params.skip_starphase) {
            starphase_not_run = '--skip_starphase'
        }
        else if (!params.starphase_db) {
            starphase_not_run = 'no --starphase_db'
            log.warn("pb-StarPhase skipped: no --starphase_db (pbstarphase_<date>.json.gz, see docs/usage.md). Pass it, or --skip_starphase true to silence this.")
        }
        else if (!hiphase_enabled || params.skip_snp) {
            starphase_not_run = 'needs HiPhase and SNV calling'
            log.warn("pb-StarPhase skipped: it needs the HiPhase-phased SNV VCF (phasing and SNV calling must be on).")
        }
        else if (params.skip_sv || params.sv_caller != 'sawfish') {
            def no_sv = params.skip_sv ? 'SV calling is off (--skip_sv)' : "sv_caller ${params.sv_caller} (StarPhase reads sawfish SV calls)".toString()
            def why = "not run: pb-StarPhase needs the sawfish SV calls (CYP2D6/CYP2C19 deletions); ${no_sv}".toString()
            log.warn("pb-StarPhase not run (pgx blocked by sv): ${no_sv}")
            ch_optional_status = ch_optional_status
                .mix(ch_samples.map { meta -> [meta, 'starphase', 'not_run', why] })
                .mix(ch_samples.map { meta -> [meta, 'pharmcat', 'not_run', 'pb-StarPhase did not run'] })
            ch_branch_status = ch_branch_status
                .mix(ch_samples.map { meta -> [meta, 'pgx', 'PBSTARPHASE_DIPLOTYPE', 'blocked', 'sv', why] })
                .mix(params.skip_pharmcat
                    ? branchNotRequested(ch_samples, 'pgx_pharmcat', 'PHARMCAT', '--skip_pharmcat')
                    : ch_samples.map { meta -> [meta, 'pgx_pharmcat', 'PHARMCAT', 'blocked', 'pgx', 'not run: input branch pgx did not finish'] })
        }
        else if (!starphase_db_file.exists()) {
            def db_missing = "pb-StarPhase database not found: ${params.starphase_db}".toString()
            log.warn("pb-StarPhase not run (pgx branch failed): ${db_missing}")
            ch_optional_status = ch_optional_status
                .mix(ch_samples.map { meta -> [meta, 'starphase', 'failed', db_missing] })
                .mix(ch_samples.map { meta -> [meta, 'pharmcat', 'not_run', 'pb-StarPhase did not run'] })
            ch_branch_status = ch_branch_status
                .mix(branchConfigFailed(ch_samples, 'pgx', 'PBSTARPHASE_DIPLOTYPE', db_missing))
                .mix(params.skip_pharmcat
                    ? branchNotRequested(ch_samples, 'pgx_pharmcat', 'PHARMCAT', '--skip_pharmcat')
                    : ch_samples.map { meta -> [meta, 'pgx_pharmcat', 'PHARMCAT', 'blocked', 'pgx', 'not run: input branch pgx did not finish'] })
        }
        else {
            // Reached only with sawfish SV calling on (the branch above blocks pgx otherwise).
            starphase_sv_ch = HIPHASE.out.sv_vcfs.join(HIPHASE.out.sv_vcfs_indexes)

            starphase_input_ch = HIPHASE.out.vcfs
                .join(HIPHASE.out.vcfs_indexes)
                .join(starphase_sv_ch)
                .join(phased_bam_bai_ch)

            PBSTARPHASE_DIPLOTYPE(
                starphase_input_ch,
                fasta_with_fai_ch,
                starphase_db_file
            )
            ch_optional_status = ch_optional_status.mix(
                optionalStepStatus(starphase_input_ch.map { row -> row[0] }, PBSTARPHASE_DIPLOTYPE.out.json, 'starphase'))

            //
            // Lidya: PGx coverage gate (clinical). StarPhase reports the reference diplotype
            // (*1/*1, Normal metabolizer) for VCF-typed genes with no reads. mosdepth --by over
            // the StarPhase gene regions (MANE v1.5 Select spans, assets/pgx) on the haplotagged
            // BAM, then PGX_COVERAGE_GATE marks each StarPhase gene callable / not callable
            // (mean depth >= --pgx_min_mean_depth and >= --pgx_min_fraction of the gene at
            // >= --pgx_min_depth reads) in <outdir>/pgx/<id>.pgx_coverage.tsv. Part of the pgx
            // branch: pgx is ok only with the gate file, so no StarPhase result is delivered
            // without it. PharmCAT leaves the not-callable genes out of its outside calls.
            //
            // --assay capture: a panel targets parts of each PGx gene, so the gate judges each
            // gene over the panel targets inside it (PGX_PANEL_REGIONS, unpadded targets),
            // with the same thresholds; the gate TSV says so (coverage_basis, panel_targets,
            // panel_target_bp) and a gene without a panel target is not callable.
            //
            def pgx_genes_bed = file("${projectDir}/assets/pgx/starphase_genes.hg38.bed", checkIfExists: true)
            if (capture) {
                PGX_PANEL_REGIONS(pgx_genes_bed, ch_capture_targets)
                pgx_gate_regions = PGX_PANEL_REGIONS.out.bed
                pgx_gate_basis   = 'panel_targets'
            }
            else {
                pgx_gate_regions = channel.value(pgx_genes_bed)
                pgx_gate_basis   = 'whole_gene'
            }
            MOSDEPTH_PGX(
                phased_bam_bai_ch.combine(pgx_gate_regions),
                fasta,
                []
            )
            PGX_COVERAGE_GATE(
                PBSTARPHASE_DIPLOTYPE.out.json
                    .join(MOSDEPTH_PGX.out.regions_bed)
                    .join(MOSDEPTH_PGX.out.thresholds_bed),
                pgx_genes_bed,
                file("${projectDir}/assets/pgx/starphase_genes_not_gated.tsv", checkIfExists: true),
                params.pgx_min_mean_depth,
                params.pgx_min_depth,
                params.pgx_min_fraction,
                pgx_gate_basis,
                capture ? PGX_PANEL_REGIONS.out.bed : []
            )
            st_pgx = branchStatus(ch_samples, PGX_COVERAGE_GATE.out.tsv, 'pgx', 'PBSTARPHASE_DIPLOTYPE',
                [st_phasing, st_sv])
            ch_branch_status = ch_branch_status.mix(st_pgx)

            //
            // Lidya: PharmCAT 3.4.0 (owner decision 2026-12-09) on the StarPhase PharmCAT TSV as
            // outside calls plus the phased SNV VCF (preprocessed, PGx sites below
            // --pharmcat_min_coverage in the haplotagged BAM removed; WDL v3.3.1 method):
            // phenotypes and CPIC / DPWG / FDA guidance, under <outdir>/pgx/. Runs only for
            // samples whose StarPhase finished. Optional: ignored on failure.
            //
            if (params.skip_pharmcat) {
                ch_optional_status = ch_optional_status.mix(optionalStepNotRun(ch_samples, 'pharmcat', '--skip_pharmcat'))
                ch_branch_status = ch_branch_status.mix(branchNotRequested(ch_samples, 'pgx_pharmcat', 'PHARMCAT', '--skip_pharmcat'))
            }
            else {
                pharmcat_input_ch = HIPHASE.out.vcfs
                    .join(HIPHASE.out.vcfs_indexes)
                    .join(PBSTARPHASE_DIPLOTYPE.out.pharmcat_tsv)
                    .join(PGX_COVERAGE_GATE.out.tsv)
                    .join(phased_bam_bai_ch)

                PHARMCAT(
                    pharmcat_input_ch,
                    params.pharmcat_min_coverage
                )
                ch_optional_status = ch_optional_status
                    .mix(optionalStepStatus(pharmcat_input_ch.map { row -> row[0] }, PHARMCAT.out.report_json, 'pharmcat'))
                    .mix(optionalStepNotRun(
                        starphase_input_ch.map { row -> [row[0], 'expected'] }
                            .join(PGX_COVERAGE_GATE.out.tsv.map { row -> [row[0], 'done'] }, remainder: true)
                            .filter { _meta, expected, done -> expected != null && done == null }
                            .map { row -> row[0] },
                        'pharmcat', 'pb-StarPhase or the PGx coverage gate did not finish'))
                ch_branch_status = ch_branch_status.mix(
                    branchStatus(ch_samples, PHARMCAT.out.report_json, 'pgx_pharmcat', 'PHARMCAT', [st_pgx]))
            }
        }
        if (starphase_not_run) {
            ch_optional_status = ch_optional_status
                .mix(optionalStepNotRun(ch_samples, 'starphase', starphase_not_run))
                .mix(optionalStepNotRun(ch_samples, 'pharmcat', params.skip_pharmcat ? '--skip_pharmcat' : "pb-StarPhase not run (${starphase_not_run})".toString()))
            ch_branch_status = ch_branch_status
                .mix(branchNotRequested(ch_samples, 'pgx', 'PBSTARPHASE_DIPLOTYPE', starphase_not_run))
                .mix(branchNotRequested(ch_samples, 'pgx_pharmcat', 'PHARMCAT', params.skip_pharmcat ? '--skip_pharmcat' : "pb-StarPhase not requested (${starphase_not_run})".toString()))
        }

        if (capture && !params.skip_fiberseq) {
            ch_branch_status = ch_branch_status.mix(branchNotRequested(ch_samples, 'fibertools', 'FIBERTOOLSRS_EXTRACT_NUC',
                capture_off(capture_methylation_reason)))
        }
        else if (!params.skip_fiberseq) {
            fiberseq_bam_ch = hiphase_enabled ? HIPHASE.out.bams : ordered_bam_ch

            BAM_M6A_ADDNUCLEOSOMES_FIBERTOOLS(
                fiberseq_bam_ch,
                !params.skip_m6A_predict
            )
            // Lidya failure model: status row for the ignored fibertools steps.
            ch_branch_status = ch_branch_status.mix(branchStatus(ch_samples, BAM_M6A_ADDNUCLEOSOMES_FIBERTOOLS.out.nuc_bed.map { row -> [row[0] - row[0].subMap('file_name'), row[1]] }, 'fibertools', 'FIBERTOOLSRS_EXTRACT_NUC', phasing_upstream))
        }
    }

    if (params.workflow == 'repeat') {
        // characterize repeats: panel catalog from --intervals (else the TRGT catalog),
        // karyotype from the samplesheet only (see above), no disease-locus table
        repeat_catalog_ch = params.intervals ? intervals : trgt_catalog_ch

        if (!params.intervals && trgt_config_error) {
            ch_branch_status = ch_branch_status
                .mix(branchConfigFailed(ch_samples, 'repeats', 'TRGT_GENOTYPE', trgt_config_error))
                .mix(ch_samples.map { meta -> [meta, 'repeats_plots', 'TRGT_PLOT', 'blocked', 'repeats', 'not run: input branch repeats did not finish'] })
        }
        else {
            REPEAT_CHARACTERIZATION(
                bam_bai_ch.join(ch_karyotype_ploidy),
                fasta,
                fasta_fai,
                repeat_catalog_ch,
                [],
                params.trgt_min_support_reads)
            ch_optional_status = ch_optional_status.mix(REPEAT_CHARACTERIZATION.out.optional_status)
            st_repeats = branchStatus(ch_samples, REPEAT_CHARACTERIZATION.out.vcf, 'repeats', 'TRGT_GENOTYPE')
            ch_branch_status = ch_branch_status
                .mix(st_repeats)
                .mix(branchStatus(ch_samples, REPEAT_CHARACTERIZATION.out.plots, 'repeats_plots', 'TRGT_PLOT', [st_repeats]))
        }
    }

    //
    // Lidya: <outdir>/pipeline_info/<id>.optional_failures.tsv, one row per optional analysis
    // (and per failed Paraphase region): step, status (ok | failed | not_run), detail. An
    // ignored failure leaves no output, so this file is how downstream tells "failed" from
    // "not run". Header first, rows sorted.
    //
    ch_optional_status
        .map { meta, step, status, detail -> [meta.id, "${step}\t${status}\t${detail}".toString()] }
        .groupTuple()
        .map { id, rows -> ["${id}.optional_failures.tsv", (['step\tstatus\tdetail'] + rows.sort()).join('\n') + '\n'] }
        .collectFile(storeDir: "${outdir}/pipeline_info")

    // MODULE: MultiQC
    // Lidya: ch_multiqc_files is initialised at the top and already carries the QC
    // outputs. Do NOT reset it here or those reports are dropped.

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'pacvar_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'pacvar'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    //
    // Lidya: <outdir>/pipeline_info/<id>.branch_status.tsv (FAILURE_MODEL.md 3.1.2), with the
    // MultiQC report as the last qc row.
    //
    ch_branch_status = ch_branch_status.mix(
        branchStatus(ch_samples, ch_samples.combine(MULTIQC.out.report.map { _meta, report -> report }), 'qc', 'MULTIQC'))
    writeBranchStatus(ch_branch_status, outdir)

    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
