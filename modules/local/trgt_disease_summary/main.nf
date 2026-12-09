// Lidya: per-sample table of known repeat-disease loci from a TRGT VCF.
// One row per locus in the thresholds TSV (assets/repeats/disease_loci_thresholds.hg38.tsv):
// allele lengths, pathogenic-motif repeat counts, support reads, the STRchive ranges and a
// status (normal, intermediate, premutation, full_mutation, no_call, not_in_catalog). Genesus
// shows this table. Disease loci are matched to the TRGT catalog by TRID; the shipped STRchive
// catalog and the genome-wide adotto_strchive_v2.29.1 hold all of them by TRID. Older STRchive
// IDs and coordinates are the fallback for other catalogs (PacBio's adotto_strchive_20250827);
// a locus the catalog lacks is not_in_catalog. A match whose boundaries differ by more than
// 10 bp, or a catalog locus without the pathogenic motif in MOTIFS, is no_call
// (coordinate_match_unverified, catalog_boundaries_differ, pathogenic_motif_not_in_catalog):
// the status needs the pathogenic-motif count. The catalog name and genome_wide (meta2) are
// written to the trgt_catalog columns.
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
    printf 'sample\\tkaryotype\\ttrid\\tgene\\tstatus\\ttrgt_catalog\\ttrgt_catalog_genome_wide\\n${meta.id}\\t${karyotype}\\tHD_HTT\\tHTT\\tnormal\\t${meta2.id}\\t${meta2.genome_wide}\\n' > ${prefix}.disease_loci.tsv
    echo 'HD_HTT,FXS_FMR1' > ${prefix}.disease_loci.plot_ids.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
