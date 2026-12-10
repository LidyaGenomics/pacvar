// Lidya: sex / karyotype per sample from the mosdepth summary of the aligned BAM, as in
// PacBio HiFi-human-WGS-WDL v4.1.0 (chrY / autosome depth above 0.1 = MALE). A samplesheet
// `karyotype` or `sex` value overrides the inference. The karyotype (XX / XY) picks the
// sawfish / HiFiCNV expected-copy-number BED and TRGT --karyotype.
// Logic in templates/infer_sex.py (unit test in tests/).
process INFER_SEX {
    tag "$meta.id"
    label 'process_single'

    container 'biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(summary)
    val(threshold)

    output:
    tuple val(meta), path("*.sex.tsv"), path("*.sex.json"), emit: report
    tuple val(meta), path("karyotype.txt")                , emit: karyotype
    // written by the Python template: Nextflow allows eval outputs only with Bash scripts
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // prefix, given_karyotype and given_sex are read by the template
    prefix = task.ext.prefix ?: "${meta.id}"
    given_karyotype = meta.karyotype ?: ''
    given_sex = meta.sex ?: ''
    template 'infer_sex.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def sex_karyo = ['MALE': 'XY', 'M': 'XY', 'XY': 'XY', 'FEMALE': 'XX', 'F': 'XX', 'XX': 'XX']
    def karyo = meta.karyotype ?: (sex_karyo[(meta.sex ?: '').toString().toUpperCase()] ?: 'XX')
    // same source values as the template (no coverage call in a stub)
    def source = meta.karyotype ? 'samplesheet_karyotype' : (sex_karyo[(meta.sex ?: '').toString().toUpperCase()] ? 'samplesheet_sex' : 'default_xx_undetermined')
    """
    printf 'sample\\tinferred_sex\\tkaryotype\\tsource\\n${meta.id}\\tundetermined\\t${karyo}\\t${source}\\n' > ${prefix}.sex.tsv
    echo '{"sample": "${meta.id}", "karyotype": "${karyo}", "source": "${source}"}' > ${prefix}.sex.json
    echo '${karyo}' > karyotype.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
