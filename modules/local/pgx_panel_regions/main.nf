// Lidya --assay capture: the parts of each gated pb-StarPhase gene that the panel targets.
// A capture panel covers selected exons and sites of a PGx gene, not the whole gene, so on a
// panel the PGx coverage gate judges each gene over the panel targets inside it (the targets
// as given in --targets, merged, without --target_padding) instead of the whole gene span.
// Writes pgx_panel_regions.bed: one row per (target within a gene) with the target clipped to
// the gene span and the gene name in column 4; MOSDEPTH_PGX measures it and
// PGX_COVERAGE_GATE sums the rows of each gene. A gene without a target has no row (the gate
// reports it as not on the panel). No gated gene overlapping any target fails the step (the
// pgx branch): a panel without PGx genes has nothing the gate could judge.
// Logic in templates/pgx_panel_regions.py (unit test in tests/).
process PGX_PANEL_REGIONS {
    tag "${targets.name}"
    label 'process_single'

    container 'biocontainers/python:3.12.12'

    input:
    path(genes)
    path(targets)

    output:
    path("pgx_panel_regions.bed"), emit: bed
    // written by the Python template: Nextflow allows eval outputs only with Bash scripts
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'pgx_panel_regions.py'

    stub:
    """
    touch pgx_panel_regions.bed
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
