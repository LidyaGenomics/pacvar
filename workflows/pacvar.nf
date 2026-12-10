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
include { MITORSAW_HAPLOTYPE                                      } from '../modules/nf-core/mitorsaw/haplotype/main'
include { KIVVI as KIVVI_KIV2                                     } from '../modules/nf-core/kivvi/main'
include { KIVVI as KIVVI_D4Z4                                     } from '../modules/nf-core/kivvi/main'
include { BCFTOOLS_SORT as BCFTOOLS_SORT_KIVVI                    } from '../modules/nf-core/bcftools/sort/main'
include { METHBAT_PILEUP                                          } from '../modules/local/methbat/pileup/main'
include { METHBAT_PROFILE                                         } from '../modules/local/methbat/profile/main'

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

    PBMM2_ALIGN(pbmm2_input_filter_ch, fasta)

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

    // No capture BED: PacBio runs here are WGS.
    // MOSDEPTH also feeds sex inference below, so it is not best-effort any more.
    // mosdepth 0.3.14 module: version on the `versions` topic; no quantize labels.
    MOSDEPTH(bam_bai_ch.map { meta, bam, bai -> [meta, bam, bai, []] }, fasta, [])
    ch_multiqc_files = ch_multiqc_files.mix(MOSDEPTH.out.global_txt.collect { it[1] })
    ch_multiqc_files = ch_multiqc_files.mix(MOSDEPTH.out.summary_txt.collect { it[1] })

    def expected_cn_xx_bed = file(params.expected_cn_xx ?: "${projectDir}/assets/sawfish/expected_cn/expected_cn.hg38.XX.bed", checkIfExists: true)
    def expected_cn_xy_bed = file(params.expected_cn_xy ?: "${projectDir}/assets/sawfish/expected_cn/expected_cn.hg38.XY.bed", checkIfExists: true)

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
    }
    else {
        INFER_SEX(MOSDEPTH.out.summary_txt, params.max_norm_female_chry_depth)
        ch_karyotype = INFER_SEX.out.karyotype.map { meta, karyotype_file -> [meta, karyotype_file.text.trim()] }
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
    // Without it, or when the file is not there (the
    // k8s profile names a PVC path that may not be staged yet), the shipped 82-locus STRchive
    // v2.29.1 disease catalog is used, with a warning. meta.genome_wide sizes TRGT_GENOTYPE.
    def shipped_trgt_catalog = file("${projectDir}/assets/repeats/STRchive-disease-loci.v2.29.1.hg38.TRGT.bed", checkIfExists: true)
    def trgt_catalog_file = shipped_trgt_catalog
    // why the shipped catalog was used: a trgt_catalog not_run row in optional_failures.tsv
    def trgt_catalog_fallback = "no --trgt_catalog: used the shipped 82-locus STRchive v2.29.1 disease catalog"
    if (params.trgt_catalog) {
        def given_catalog = file(params.trgt_catalog)
        if (given_catalog.exists()) {
            trgt_catalog_file = given_catalog
        }
        else {
            trgt_catalog_fallback = "genome-wide catalog ${params.trgt_catalog} not found: used the shipped 82-locus STRchive v2.29.1 disease catalog".toString()
        }
        if (!given_catalog.exists() && (!params.skip_trgt || params.workflow == 'repeat')) {
            log.warn("TRGT catalog ${params.trgt_catalog} not found: using the shipped 82-locus STRchive disease catalog instead (assets/repeats/build_trgt_catalog.sh builds the genome-wide one, see docs/usage.md).")
        }
    }
    def trgt_catalog_ch = channel.value([[id: trgt_catalog_file.name, genome_wide: trgt_catalog_file != shipped_trgt_catalog], trgt_catalog_file])
    def trgt_thresholds_file = file(params.trgt_disease_thresholds ?: "${projectDir}/assets/repeats/disease_loci_thresholds.hg38.tsv", checkIfExists: true)

    //if whole genome sequencing call CNV and SV call the WGS workflow + phase
    if (params.workflow == 'wgs') {

        if (!params.skip_snp) {
            //gatk or deepvariant snp calling
            BAM_SNP_VARIANT_CALLING(ordered_bam_ch,
                ordered_bai_ch,
                fasta,
                fasta_fai,
                dict,
                dbsnp,
                dbsnp_tbi,
                intervals)

            ch_versions = ch_versions.mix(BAM_SNP_VARIANT_CALLING.out.versions)

            // Lidya QC: variant-level stats (counts, Ts/Tv, quality) into MultiQC
            BCFTOOLS_STATS(BAM_SNP_VARIANT_CALLING.out.vcf_ch,
                [[], []], [[], []], [[], []], [[], []], [[], []])
            ch_versions = ch_versions.mix(BCFTOOLS_STATS.out.versions)
            ch_multiqc_files = ch_multiqc_files.mix(BCFTOOLS_STATS.out.stats.collect { it[1] })

            //join the bam and bai and vcf based off the meta id (ensure correct order)
            bam_bai_vcf_snp_ch = bam_bai_ch.join(BAM_SNP_VARIANT_CALLING.out.vcf_ch)
        }

        if (!params.skip_sv) {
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
                sv_input_bam_ch,
                sv_input_bai_ch,
                fasta,
                fasta_fai,
                ch_expected_cn,
                sv_input_maf_ch,
                cnv_excluded_regions)

            ch_versions = ch_versions.mix(BAM_SV_VARIANT_CALLING.out.versions)

        }

        //
        // Lidya: paralogous / segmental-duplication genes with Paraphase, as in PacBio
        // HiFi-human-WGS-WDL v4.1.0: on the plain aligned BAM (not haplotagged), all regions
        // (SMN1/SMN2, GBA, CYP21A2, HBA1/HBA2, PMS2, STRC, F8, ...). Carrier screening input.
        // Published under <outdir>/paraphase/.
        //
        // Optional: retried once, then ignored (conf/modules.config); the result per sample is
        // in optional_failures.tsv, with one paraphase_region row per region Paraphase logged as
        // "Gene processing failed for" (it exits 0 when a single region panics, as in the WDL).
        if (!params.skip_paraphase) {
            PARAPHASE(
                bam_bai_ch,
                fasta_with_fai_ch,
                [[:], []]  // no custom region config: Paraphase's built-in GRCh38 regions
            )
            ch_optional_status = ch_optional_status
                .mix(optionalStepStatus(ch_samples, PARAPHASE.out.json, 'paraphase'))
                .mix(PARAPHASE.out.failed_regions.flatMap { meta, failed ->
                    failed.readLines()
                        .findAll { line -> line.trim() }
                        .collect { line -> [meta, 'paraphase_region', 'failed', line.trim().replaceAll(/\s+/, ' ')] }
                })
        }
        else {
            ch_optional_status = ch_optional_status.mix(optionalStepNotRun(ch_samples, 'paraphase', '--skip_paraphase'))
        }

        //
        // Lidya: mitochondrial variants with heteroplasmy (MitorSaw), as in PacBio
        // HiFi-human-WGS-WDL v4.1.0: on the plain aligned BAM; the reference must contain chrM.
        // Published under <outdir>/mito/.
        //
        if (!params.skip_mitorsaw) {
            MITORSAW_HAPLOTYPE(
                bam_bai_ch,
                fasta_with_fai_ch,
                true,   // haplotype statistics JSON (--output-hap-stats), as the WDL
                false   // no debug output
            )
            ch_optional_status = ch_optional_status.mix(optionalStepStatus(ch_samples, MITORSAW_HAPLOTYPE.out.vcf, 'mitorsaw'))
        }
        else {
            ch_optional_status = ch_optional_status.mix(optionalStepNotRun(ch_samples, 'mitorsaw', '--skip_mitorsaw'))
        }

        //
        // Lidya: LPA KIV2 and FSHD D4Z4 repeat copy number with Kivvi 1.1.0, as in PacBio
        // HiFi-human-WGS-WDL v4.1.0: on the plain aligned BAM, one run per target, VCF bgzipped
        // and tabix-indexed. Needs 25-30x WGS (30x or more for D4Z4). Optional: retried once,
        // then ignored (the WDL logs "presumably due to low coverage" and goes on); the result
        // per sample and target is in optional_failures.tsv. Published under
        // <outdir>/repeats/kivvi/.
        //
        if (!params.skip_kivvi) {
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
        }
        else {
            ch_optional_status = ch_optional_status
                .mix(optionalStepNotRun(ch_samples, 'kivvi_kiv2', '--skip_kivvi'))
                .mix(optionalStepNotRun(ch_samples, 'kivvi_d4z4', '--skip_kivvi'))
        }

        // Co-phase all available SNV and SV calls in a single HiPhase invocation.
        hiphase_enabled = !params.skip_phase && (!params.skip_snp || !params.skip_sv)
        if (!params.skip_trgt && !hiphase_enabled) {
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
                hiphase_input_ch = hiphase_input_ch.join(BAM_SV_VARIANT_CALLING.out.vcf_ch)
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
        }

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
        }

        if (!params.skip_hificnv) {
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
            }
        }

        // CpG methylation scoring with pbcpgtools
        if (!params.skip_cpg) {
            cpg_bam_bai_ch = hiphase_enabled ? phased_bam_bai_ch : bam_bai_ch

            // Call pbcpgtools alignedbamtocpgscores
            PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES(
                cpg_bam_bai_ch.map { meta, bam, bai -> [meta + [file_name: bam.baseName], bam, bai] }
                )

            ch_versions = ch_versions.mix(PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES.out.versions)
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
        if (!params.skip_methbat) {
            methbat_bam_bai_ch = hiphase_enabled ? phased_bam_bai_ch : bam_bai_ch
            def methbat_regions_file = file(params.methbat_regions ?: "${projectDir}/assets/methbat/cpgIslandExt.sorted.hg38.tsv", checkIfExists: true)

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
        }
        else {
            ch_optional_status = ch_optional_status
                .mix(optionalStepNotRun(ch_samples, 'methbat_pileup', '--skip_methbat'))
                .mix(optionalStepNotRun(ch_samples, 'methbat_profile', '--skip_methbat'))
        }

        //
        // Lidya: tandem repeats with TRGT, as in PacBio HiFi-human-WGS-WDL v4.1.0: on the
        // HiPhase haplotagged BAM when phasing ran, with the sample's karyotype. Adds the
        // per-sample disease-locus table and plots of the genotyped disease loci.
        // Published under <outdir>/repeats/.
        //
        if (!params.skip_trgt) {
            trgt_bam_bai_ch = hiphase_enabled ? phased_bam_bai_ch : bam_bai_ch

            REPEAT_CHARACTERIZATION(
                trgt_bam_bai_ch.join(ch_karyotype_ploidy),
                fasta,
                fasta_fai,
                trgt_catalog_ch,
                trgt_thresholds_file,
                params.trgt_min_support_reads)
            ch_optional_status = ch_optional_status.mix(REPEAT_CHARACTERIZATION.out.optional_status)
            // which TRGT catalog ran (also in the trgt_catalog columns of disease_loci.tsv):
            // ok = the genome-wide --trgt_catalog, not_run = the shipped disease catalog
            ch_optional_status = ch_optional_status.mix(
                trgt_catalog_file != shipped_trgt_catalog
                    ? ch_samples.map { meta -> [meta, 'trgt_catalog', 'ok', "genome-wide catalog ${trgt_catalog_file.name}".toString()] }
                    : optionalStepNotRun(ch_samples, 'trgt_catalog', trgt_catalog_fallback))
        }
        else {
            ch_optional_status = ch_optional_status
                .mix(optionalStepNotRun(ch_samples, 'trgt_dropouts', '--skip_trgt'))
                .mix(optionalStepNotRun(ch_samples, 'trgt_plot', '--skip_trgt'))
        }

        //
        // Lidya: pharmacogenomic diplotypes with pb-StarPhase, as in PacBio HiFi-human-WGS-WDL
        // v4.1.0: after HiPhase, on the phased SNV VCF, the phased sawfish SV VCF and the
        // haplotagged BAM (HLA, CYP2D6). The SV VCF is passed only when sv_caller is sawfish,
        // as the WDL (sawfish is its only SV caller); with pbsv StarPhase runs without
        // --sv-vcf. Needs --starphase_db (the PacBio container bakes the database in; the
        // bioconda one does not). Without it the step is skipped with a warning, so runs and
        // test profiles without PGx keep working. Optional: retried once, then ignored.
        // Published under <outdir>/pgx/.
        //
        def starphase_not_run = ''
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
        else {
            starphase_sv_ch = (params.skip_sv || params.sv_caller != 'sawfish')
                ? HIPHASE.out.vcfs.map { meta, _vcf -> [meta, [], []] }
                : HIPHASE.out.sv_vcfs.join(HIPHASE.out.sv_vcfs_indexes)

            starphase_input_ch = HIPHASE.out.vcfs
                .join(HIPHASE.out.vcfs_indexes)
                .join(starphase_sv_ch)
                .join(phased_bam_bai_ch)

            PBSTARPHASE_DIPLOTYPE(
                starphase_input_ch,
                fasta_with_fai_ch,
                file(params.starphase_db, checkIfExists: true)
            )
            ch_optional_status = ch_optional_status.mix(
                optionalStepStatus(starphase_input_ch.map { row -> row[0] }, PBSTARPHASE_DIPLOTYPE.out.json, 'starphase'))

            //
            // Lidya: PharmCAT 3.4.0 (owner decision 2026-12-09) on the StarPhase PharmCAT TSV as
            // outside calls plus the phased SNV VCF (preprocessed, PGx sites below
            // --pharmcat_min_coverage in the haplotagged BAM removed; WDL v3.3.1 method):
            // phenotypes and CPIC / DPWG / FDA guidance, under <outdir>/pgx/. Runs only for
            // samples whose StarPhase finished. Optional: ignored on failure.
            //
            if (params.skip_pharmcat) {
                ch_optional_status = ch_optional_status.mix(optionalStepNotRun(ch_samples, 'pharmcat', '--skip_pharmcat'))
            }
            else {
                pharmcat_input_ch = HIPHASE.out.vcfs
                    .join(HIPHASE.out.vcfs_indexes)
                    .join(PBSTARPHASE_DIPLOTYPE.out.pharmcat_tsv)
                    .join(phased_bam_bai_ch)

                PHARMCAT(
                    pharmcat_input_ch,
                    params.pharmcat_min_coverage
                )
                ch_optional_status = ch_optional_status
                    .mix(optionalStepStatus(pharmcat_input_ch.map { row -> row[0] }, PHARMCAT.out.report_json, 'pharmcat'))
                    .mix(optionalStepNotRun(
                        starphase_input_ch.map { row -> [row[0], 'expected'] }
                            .join(PBSTARPHASE_DIPLOTYPE.out.pharmcat_tsv.map { row -> [row[0], 'done'] }, remainder: true)
                            .filter { _meta, expected, done -> expected != null && done == null }
                            .map { row -> row[0] },
                        'pharmcat', 'pb-StarPhase did not finish'))
            }
        }
        if (starphase_not_run) {
            ch_optional_status = ch_optional_status
                .mix(optionalStepNotRun(ch_samples, 'starphase', starphase_not_run))
                .mix(optionalStepNotRun(ch_samples, 'pharmcat', params.skip_pharmcat ? '--skip_pharmcat' : "pb-StarPhase not run (${starphase_not_run})".toString()))
        }

        if (!params.skip_fiberseq) {
            fiberseq_bam_ch = hiphase_enabled ? HIPHASE.out.bams : ordered_bam_ch

            BAM_M6A_ADDNUCLEOSOMES_FIBERTOOLS(
                fiberseq_bam_ch,
                !params.skip_m6A_predict
            )
        }
    }

    if (params.workflow == 'repeat') {
        // characterize repeats: panel catalog from --intervals (else the TRGT catalog),
        // karyotype from the samplesheet only (see above), no disease-locus table
        repeat_catalog_ch = params.intervals ? intervals : trgt_catalog_ch

        REPEAT_CHARACTERIZATION(
            bam_bai_ch.join(ch_karyotype_ploidy),
            fasta,
            fasta_fai,
            repeat_catalog_ch,
            [],
            params.trgt_min_support_reads)
        ch_optional_status = ch_optional_status.mix(REPEAT_CHARACTERIZATION.out.optional_status)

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
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
