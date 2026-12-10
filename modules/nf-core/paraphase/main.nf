// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PARAPHASE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/de/de44130118e18c30320d86f99095e5029b0df286554893c5406013276e4b8e45/data'
        : 'community.wave.seqera.io/library/minimap2_paraphase_samtools:a8b6d83e5ede5c2a'}"

    input:
    tuple val(meta), path(bam), path(bai)
    // Lidya: the .fai is staged next to the FASTA. Without it the tool builds the index in the
    // task dir at run time; with several threads one thread can read the half-written file
    // (Paraphase crashed this way on staging, 2026-12-10, exit 139).
    tuple val(meta2), path(fasta), path(fai)
    tuple val(meta3), path(config)

    output:
    tuple val(meta), path("*.paraphase.json"), emit: json
    tuple val(meta), path("*.paraphase.bam"), emit: bam
    tuple val(meta), path("*.paraphase.bam.bai"), emit: bai
    tuple val(meta), path("${prefix}_paraphase_vcfs/*.vcf.gz"), emit: vcf, optional: true
    tuple val(meta), path("${prefix}_paraphase_vcfs/*.vcf.gz.{csi,tbi}"), emit: vcf_index, optional: true
    tuple val(meta), path("*.paraphase.log"), emit: log
    tuple val(meta), path("*.paraphase.failed_regions.txt"), emit: failed_regions
    tuple val("${task.process}"), val('minimap2'), eval("minimap2 --version"), topic: versions, emit: versions_minimap2
    tuple val("${task.process}"), val('paraphase'), eval("paraphase --version | sed '1!d;s/.* //'"), topic: versions, emit: versions_paraphase
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def args3 = task.ext.args3 ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def config_file = config ? "--config ${config}" : ""
    """
    paraphase \\
        ${args} \\
        --threads ${task.cpus} \\
        --bam ${bam} \\
        --reference ${fasta} \\
        --prefix ${prefix} \\
        ${config_file} \\
        --out . \\
        2>&1 | tee ${prefix}.paraphase.log

    # Lidya, as PacBio HiFi-human-WGS-WDL v4.1.0: Paraphase catches a panic in one region
    # and exits 0, so per-region failures are only in its log.
    grep "Gene processing failed for" ${prefix}.paraphase.log > ${prefix}.paraphase.failed_regions.txt || true

    if compgen -G "${prefix}_paraphase_vcfs/*.vcf" > /dev/null; then
        for vcf in ${prefix}_paraphase_vcfs/*.vcf;
        do
            bgzip \\
                ${args2} \\
                --threads ${task.cpus} \\
                \$vcf;
            tabix \\
                ${args3} \\
                --threads ${task.cpus} \\
                \$vcf.gz;
        done
    fi
    """

    stub:
    def args3 = task.ext.args3 ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

    def index = args3.contains('--csi') ? 'csi' : 'tbi'
    """
    mkdir ${prefix}_paraphase_vcfs

    touch ${prefix}.paraphase.json
    touch ${prefix}.paraphase.log
    touch ${prefix}.paraphase.failed_regions.txt
    touch ${prefix}.paraphase.bam
    touch ${prefix}.paraphase.bam.bai
    echo "" | gzip > ${prefix}_paraphase_vcfs/${prefix}_stub.vcf.gz
    touch ${prefix}_paraphase_vcfs/${prefix}_stub.vcf.gz.${index}
    """
}
