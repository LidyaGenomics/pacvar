include { TRGT_GENOTYPE                          } from '../../../modules/nf-core/trgt/genotype'
include { TRGT_PLOT                              } from '../../../modules/nf-core/trgt/plot'
include { BCFTOOLS_SORT                          } from '../../../modules/nf-core/bcftools/sort/main'
include { BCFTOOLS_INDEX                         } from '../../../modules/nf-core/bcftools/index/main'
include { SAMTOOLS_SORT  as SAMTOOLS_SORT_TRGT   } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_TRGT  } from '../../../modules/nf-core/samtools/index/main'
include { TRGT_DROPOUTS                          } from '../../../modules/local/trgt_dropouts/main'
include { TRGT_DISEASE_SUMMARY                   } from '../../../modules/local/trgt_disease_summary/main'
include { optionalStepStatus                     } from '../utils_nfcore_pacvar_pipeline'
include { optionalStepNotRun                     } from '../utils_nfcore_pacvar_pipeline'

//
// TRGT genotype, sorted and indexed VCF and spanning BAM, plots.
// Used by both workflows:
//   wgs:    catalog = params.trgt_catalog (STRchive disease loci by default), the disease-locus
//           table is written and only the disease loci TRGT genotyped are plotted. PacBio's
//           find_trgt_dropouts.py (--coverage 2, XX / XY ploidy BED, as in WDL v4.1.0) runs
//           on the spanning BAM and feeds the table, so a dropped allele is never "normal".
//   repeat: catalog = params.intervals (PureTarget panel), no table, plots for
//           meta.repeat_id / params.repeat_id (every catalog locus when both are empty).
// Every step is a `repeats` branch step: retried only after an infrastructure kill (137 / 143),
// otherwise ignored (conf/modules.config) so the rest of the run goes on. The disease-locus
// table needs the dropout check (no table without it). optional_status says ok / failed /
// not_run per sample and step (kept one release); `no_plot` lists the samples with no
// genotyped disease locus (nothing to plot, not a failure).
//
workflow REPEAT_CHARACTERIZATION {

    take:
    bam_bai_karyotype   // channel: [ val(meta), path(bam), path(bai), val(karyotype XX|XY), path(ploidy bed XX|XY) ]
    fasta               // channel: [ val(meta), path(fasta) ]
    fasta_fai           // channel: [ val(meta), path(fai) ]
    catalog             // channel: [ val(meta), path(bed) ] TRGT repeat catalog
    disease_thresholds  // path(tsv) or [] : disease-locus thresholds; [] = no table
    min_support         // val: minimum supporting reads for a disease-locus call

    main:
    // no fail-reads rescue yet: [meta, bam, bai, fail_bam, fail_bai, karyotype]
    TRGT_GENOTYPE(
        bam_bai_karyotype.map { meta, bam, bai, karyotype, _ploidy_bed -> [meta, bam, bai, [], [], karyotype] },
        fasta,
        fasta_fai,
        catalog)

    fasta_with_fai_ch = fasta
        .combine(fasta_fai)
        .map { meta_fasta, fasta_file, _meta_fai, fai_file -> [meta_fasta, fasta_file, fai_file] }
        .first()

    //sort the resulting spanning bam
    SAMTOOLS_SORT_TRGT(TRGT_GENOTYPE.out.bam,
        fasta_with_fai_ch, '')

    //index the resulting bam
    SAMTOOLS_INDEX_TRGT(SAMTOOLS_SORT_TRGT.out.bam)

    //sort the resulting vcf
    BCFTOOLS_SORT(TRGT_GENOTYPE.out.vcf)

    //index the VCF file
    BCFTOOLS_INDEX(BCFTOOLS_SORT.out.vcf)

    vcf_tbi_ch = BCFTOOLS_SORT.out.vcf.join(BCFTOOLS_INDEX.out.index)
    spanning_bam_bai_ch = SAMTOOLS_SORT_TRGT.out.bam.join(SAMTOOLS_INDEX_TRGT.out.index)
    bam_bai_vcf_tbi_ch = spanning_bam_bai_ch.join(vcf_tbi_ch)

    ch_optional_status = channel.empty()

    if (disease_thresholds) {
        // Lidya: coverage dropouts (PacBio WDL v4.1.0: --coverage 2, sample ploidy BED)
        dropouts_input_ch = spanning_bam_bai_ch.join(bam_bai_karyotype.map { meta, _bam, _bai, _karyotype, ploidy_bed -> [meta, ploidy_bed] })
        TRGT_DROPOUTS(
            dropouts_input_ch,
            catalog,
            2)
        ch_optional_status = ch_optional_status.mix(
            optionalStepStatus(dropouts_input_ch.map { meta, _bam, _bai, _bed -> meta }, TRGT_DROPOUTS.out.dropouts, 'trgt_dropouts'))

        // Lidya: per-sample disease-locus table; plot only the disease loci TRGT genotyped.
        // The strict no_call rule needs the dropouts, so the table is written only with them:
        // a failed dropout check leaves no table (repeats branch failed, FAILURE_MODEL.md
        // 3.1.4), never a table without the check.
        TRGT_DISEASE_SUMMARY(
            vcf_tbi_ch
                .join(TRGT_DROPOUTS.out.dropouts)
                .join(bam_bai_karyotype.map { meta, _bam, _bai, karyotype, _ploidy_bed -> [meta, karyotype] }),
            disease_thresholds,
            min_support,
            catalog)
        disease_tsv_ch = TRGT_DISEASE_SUMMARY.out.tsv
        dropouts_ch = TRGT_DROPOUTS.out.dropouts

        plot_ids_ch = TRGT_DISEASE_SUMMARY.out.plot_ids.map { meta, ids -> [meta, ids.text.trim()] }
        plot_input_ch = bam_bai_vcf_tbi_ch
            .join(plot_ids_ch)
            .filter { _meta, _bam, _bai, _vcf, _tbi, ids -> ids }
        no_plot_ch = plot_ids_ch.filter { _meta, ids -> !ids }.map { meta, _ids -> meta }
        ch_optional_status = ch_optional_status.mix(
            optionalStepNotRun(no_plot_ch, 'trgt_plot', 'no disease locus genotyped'))
    }
    else {
        disease_tsv_ch = channel.empty()
        dropouts_ch = channel.empty()
        no_plot_ch = channel.empty()

        //add repeat_id to channel: sample sheet first, then params.repeat_id, else every locus
        plot_input_ch = bam_bai_vcf_tbi_ch.map { meta, bam, bai, vcf, tbi ->
            [meta, bam, bai, vcf, tbi, meta.repeat_id ?: (params.repeat_id ?: '')]
        }
    }

    TRGT_PLOT(plot_input_ch,
        fasta,
        fasta_fai,
        catalog)
    ch_optional_status = ch_optional_status.mix(
        optionalStepStatus(plot_input_ch.map { meta, _bam, _bai, _vcf, _tbi, _ids -> meta }, TRGT_PLOT.out.plot, 'trgt_plot'))

    emit:
    vcf          = vcf_tbi_ch            // channel: [ val(meta), path(vcf.gz), path(tbi) ]
    spanning_bam = spanning_bam_bai_ch   // channel: [ val(meta), path(bam), path(bai) ]
    disease_tsv  = disease_tsv_ch        // channel: [ val(meta), path(tsv) ]
    dropouts     = dropouts_ch           // channel: [ val(meta), path(txt) ]
    plots        = TRGT_PLOT.out.plot    // channel: [ val(meta), path(png) ]
    optional_status = ch_optional_status // channel: [ val(meta), val(step), val(ok|failed|not_run), val(detail) ]
    no_plot      = no_plot_ch            // channel: [ val(meta) ] samples with no genotyped disease locus
}
