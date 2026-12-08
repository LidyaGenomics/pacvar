include { HIFICNV        } from '../../../modules/nf-core/hificnv/main'
include { BCFTOOLS_INDEX } from '../../../modules/nf-core/bcftools/index/main'

workflow BAM_CNV_VARIANT_CALLING {

    take:
    sorted_bam_bai_maf_cn // channel: tuple val(meta), path(bam), path(bai), path(maf), path(expected_cn) per sample
    fasta                 // channel: tuple val(meta), path(ref)
    cnv_excluded_regions  // channel: tuple val(meta), path(cnv_excluded_regions)

    main:
    ch_versions = channel.empty()

    // Lidya: expected-CN BED is per sample (XX or XY, from INFER_SEX); split in step
    ch_hificnv_input = sorted_bam_bai_maf_cn.multiMap { meta, bam, bai, maf, cn_bed ->
        bam_bai_maf: [meta, bam, bai, maf]
        expected_cn: [meta, cn_bed]
    }

    // Run HiFiCNV
    HIFICNV(
        ch_hificnv_input.bam_bai_maf,
        fasta,
        cnv_excluded_regions,
        ch_hificnv_input.expected_cn
    )

    BCFTOOLS_INDEX(HIFICNV.out.vcf)
    // Join VCF with its index
    ch_vcf_indexed = HIFICNV.out.vcf.join(BCFTOOLS_INDEX.out.index)

    ch_versions = ch_versions.mix(HIFICNV.out.versions)

    emit:
    vcf_indexed    = ch_vcf_indexed          // channel: tuple val(meta), path("*.vcf.gz"), path("*.vcf.gz.csi")
    versions       = ch_versions             // channel: path(versions.yml)
}
