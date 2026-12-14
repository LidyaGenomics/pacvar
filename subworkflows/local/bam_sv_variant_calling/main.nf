
include { PBSV_DISCOVER     } from '../../../modules/nf-core/pbsv/discover/main'
include { PBSV_CALL         } from '../../../modules/nf-core/pbsv/call/main'
include { SAWFISH_DISCOVER  } from '../../../modules/nf-core/sawfish/discover/main'
include { SAWFISH_JOINTCALL } from '../../../modules/nf-core/sawfish/jointcall/main'
include { BCFTOOLS_INDEX    } from '../../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_VIEW     } from '../../../modules/nf-core/bcftools/view/main'
include { VCF_STRIP_NUL     } from '../../../modules/local/vcf_strip_nul/main'


workflow BAM_SV_VARIANT_CALLING {
    take:
    sorted_bam              // tuple val(meta), path(bam)
    sorted_bai              // tuple val(meta), path(bai)
    fasta                   // tuple val(meta), path(ref)
    fasta_fai               // tuple val(meta), path(fai)
    expected_cn             // tuple val(meta), path(bed) per sample (XX or XY BED) - for SAWFISH
    maf_vcf                 // tuple val(meta), path(vcf) per sample, [] when none - for SAWFISH
    cnv_excluded_regions    // tuple val(meta), path(bed) - for SAWFISH
    sv_targets              // path(bed) or [] - --assay capture: keep calls on the padded targets


    main:
    ch_versions   = channel.empty()
    vcf_ch        = channel.empty()
    ch_raw_sv_vcf = channel.empty()

    // Validate sv_caller parameter
    if (!(params.sv_caller in ['pbsv', 'sawfish'])) {
        error "Invalid sv_caller: ${params.sv_caller}. Must be 'pbsv' or 'sawfish'"
    }

    //call the structural variants
    if (params.sv_caller == 'pbsv') {
        PBSV_DISCOVER(sorted_bam, fasta)
        PBSV_CALL(PBSV_DISCOVER.out.svsig, fasta)

        // Lidya: pbsv can write a NUL byte into a record, which breaks every bcftools
        // step after it; strip those before the shared filter below.
        VCF_STRIP_NUL(PBSV_CALL.out.vcf)
        ch_raw_sv_vcf = VCF_STRIP_NUL.out.vcf

        ch_versions = ch_versions.mix(PBSV_DISCOVER.out.versions)
        ch_versions = ch_versions.mix(PBSV_CALL.out.versions)
        ch_versions = ch_versions.mix(VCF_STRIP_NUL.out.versions)
    }

    if (params.sv_caller == 'sawfish') {
        // SAWFISH workflow
        // Lidya: join everything per sample by meta, then split, so each sample gets its own
        // expected-CN BED (XX or XY, from INFER_SEX) and its own MAF VCF in the same order.
        ch_sawfish_input = sorted_bam
            .join(sorted_bai, by: 0)
            .join(expected_cn, by: 0)
            .join(maf_vcf, by: 0)
            .multiMap { meta, bam, bai, cn_bed, maf ->
                bam_bai: [meta, bam, bai]
                expected_cn: [meta, cn_bed]
                maf: [meta, maf]
            }
        ch_sorted_bam_bai = ch_sawfish_input.bam_bai

        // Lidya: FASTA and its .fai together (see the module input note)
        ch_fasta_with_fai = fasta
            .combine(fasta_fai)
            .map { meta_fasta, fasta_file, meta_fai, fai_file -> [meta_fasta, fasta_file, fai_file] }
            .first()

        SAWFISH_DISCOVER(
            ch_sorted_bam_bai,
            ch_fasta_with_fai,
            ch_sawfish_input.expected_cn,
            ch_sawfish_input.maf,
            cnv_excluded_regions
        )

        // ensure bam_bai and discovery_dir share matched meta.id
        ch_discover_bam_bai = SAWFISH_DISCOVER.out.discover_dir
            .join(ch_sorted_bam_bai, by: 0)

        SAWFISH_JOINTCALL(
            ch_discover_bam_bai.map { meta, discover_dir, bam, bai -> [meta, discover_dir] },
            fasta,
            ch_discover_bam_bai.map { meta, discover_dir, bam, bai -> [meta, bam, bai] },
            [[:], []]
        )

        // sawfish 2.3.1 modules report their version on the `versions` topic
        ch_raw_sv_vcf = SAWFISH_JOINTCALL.out.vcf
    }

    // Lidya: keep primary contigs only (chr1-22, X, Y, M; list in conf/modules.config),
    // bgzip and index, for either caller. pbsv wrote records past the end of short
    // chrUn_* contigs, which fail `bcftools index` ("end < begin"); downstream Genesus
    // annotation handles primary contigs only. --targets streams, no index needed.
    // The result is published to <outdir>/sv/<id>.sv.vcf.gz whatever the caller: the
    // one path pacbio_service reads.
    // --assay capture: sv_targets is the padded target BED (primary contigs only) and the
    // records that overlap it are kept (--targets-file, --targets-overlap record in
    // conf/modules.config); WGS passes [] and keeps the contig list.
    BCFTOOLS_VIEW(ch_raw_sv_vcf.map { meta, vcf -> [ meta, vcf, [] ] }, [], sv_targets, [])
    BCFTOOLS_INDEX(BCFTOOLS_VIEW.out.vcf)

    vcf_ch = BCFTOOLS_VIEW.out.vcf.join(BCFTOOLS_INDEX.out.index)

    ch_versions = ch_versions.mix(BCFTOOLS_VIEW.out.versions)

    emit:
    vcf_ch
    versions   = ch_versions
}
