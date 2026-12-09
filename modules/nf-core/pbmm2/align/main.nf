process PBMM2_ALIGN {
    tag "$meta.id"
    label 'process_high'


    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pbmm2:26.2.99--h9ee0642_0':
        'biocontainers/pbmm2:26.2.99--h9ee0642_0' }"

    input:
    tuple val(meta), path(bam)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path("*.bam"), emit: bam
    tuple val(meta), path("*.{bai,csi}"), emit: index, optional: true
    tuple val("${task.process}"), val('pbmm2'), eval("pbmm2 --version  | sed '1s/pbmm2 //;q'"), topic: versions, emit: versions_pbmm2

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    fasta="${fasta}"
    if [[ \${fasta} == *.fna ]]; then
        new_name=\${fasta%.fna}.fa
        mv \${fasta} \${new_name}
        fasta=\${new_name}
    elif [[ \${fasta} == *.fna.gz ]]; then
        new_name=\${fasta%.fna.gz}.fa.gz
        mv \${fasta} \${new_name}
        fasta=\${new_name}
    fi

    pbmm2 \\
        align \\
        $args \\
        \${fasta} \\
        $bam \\
        ${prefix}.bam \\
        --num-threads ${task.cpus}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bam
    touch ${prefix}.bai
    """
}
