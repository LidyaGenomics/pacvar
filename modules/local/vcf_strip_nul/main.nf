// Lidya: remove NUL bytes from a VCF before any bcftools step.
// pbsv emitted a record with a NUL byte in ALT (chrUn_KI270337v1:1139); bcftools then
// fails to parse the file ("VCF parse error", exit 8) and the whole run is terminated.
// A contig filter cannot help: bcftools must parse every line to read CHROM.
process VCF_STRIP_NUL {
    tag "$meta.id"
    label 'process_single'

    container 'quay.io/nf-core/ubuntu:22.04'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("${prefix}.vcf"), emit: vcf
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.clean"
    def reader = vcf.name.endsWith('.gz') ? "gzip -cd ${vcf}" : "cat ${vcf}"
    """
    ${reader} | tr -d '\\000' > ${prefix}.vcf
    removed=\$(( \$(${reader} | wc -c) - \$(wc -c < ${prefix}.vcf) ))
    echo "VCF_STRIP_NUL: removed \${removed} NUL byte(s) from ${vcf}" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coreutils: \$(tr --version | head -n1 | sed 's/^.* //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.clean"
    """
    touch ${prefix}.vcf
    echo '"${task.process}": {coreutils: stub}' > versions.yml
    """
}
