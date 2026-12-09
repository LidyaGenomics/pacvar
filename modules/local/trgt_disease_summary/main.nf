// Lidya: per-sample table of known repeat-disease loci from a TRGT VCF.
// One row per locus in the thresholds TSV (assets/repeats/disease_loci_thresholds.hg38.tsv):
// allele lengths, pathogenic-motif repeat counts, support reads, the STRchive ranges and a
// status (normal, intermediate, premutation, full_mutation, no_call, not_in_catalog). Genesus
// shows this table. Disease loci are matched to the TRGT catalog by TRID (also older STRchive
// IDs) or coordinates, so the shipped STRchive catalog and PacBio's genome-wide
// adotto_strchive catalog both work; a locus the catalog lacks is not_in_catalog.
// A disease locus listed by TRGT_DROPOUTS (find_trgt_dropouts.py) or with an allele below
// min_support reads is never reported as normal.
// The logic lives in templates/trgt_disease_summary.py (unit test in tests/).
process TRGT_DISEASE_SUMMARY {
    tag "$meta.id"
    label 'process_single'

    container 'biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(vcf), path(tbi), path(dropouts), val(karyotype)
    path(thresholds)
    val(min_support)
    tuple val(meta2), path(catalog)

    output:
    tuple val(meta), path("*.disease_loci.tsv")         , emit: tsv
    tuple val(meta), path("*.disease_loci.plot_ids.txt"), emit: plot_ids
    // written by the Python template: Nextflow allows eval outputs only with Bash scripts
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'trgt_disease_summary.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\tkaryotype\\ttrid\\tgene\\tstatus\\n${meta.id}\\t${karyotype}\\tHD_HTT\\tHTT\\tnormal\\n' > ${prefix}.disease_loci.tsv
    echo 'HD_HTT,FXS_FMR1' > ${prefix}.disease_loci.plot_ids.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
