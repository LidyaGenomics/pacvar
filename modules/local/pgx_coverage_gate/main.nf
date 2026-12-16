// Lidya: PGx coverage gate. pb-StarPhase reports the reference diplotype (*1/*1, Normal
// metabolizer) for VCF-typed genes that have no reads, which is false reassurance. From the
// mosdepth --by / --thresholds output over the StarPhase gene regions (MOSDEPTH_PGX on the
// haplotagged BAM, assets/pgx/starphase_genes.hg38.bed) this step marks every StarPhase gene
// callable (yes), not callable (no: low coverage) or not_gated (genes outside the GRCh38
// primary assembly, assets/pgx/starphase_genes_not_gated.tsv), in <prefix>.pgx_coverage.tsv
// under <outdir>/pgx/. PHARMCAT leaves the not-callable genes out of its outside calls, and
// libra shows them as not assessable. Logic in templates/pgx_coverage_gate.py (unit test in
// tests/). A StarPhase gene in neither asset file fails the step (and the pgx branch).
// basis: whole_gene (WGS, panel_regions []) or panel_targets (--assay capture): each gene is
// judged over the panel targets inside it (PGX_PANEL_REGIONS), the same thresholds, and the
// TSV gets the columns coverage_basis, panel_targets and panel_target_bp; a gated gene with
// no panel target is not callable ("not on the panel").
process PGX_COVERAGE_GATE {
    tag "$meta.id"
    label 'process_single'

    container 'biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(starphase_json), path(regions_bed), path(thresholds_bed)
    path(bed)
    path(not_gated)
    val(min_mean_depth)
    val(min_depth)
    val(min_fraction)
    val(basis)
    path(panel_regions)

    output:
    tuple val(meta), path("*.pgx_coverage.tsv"), emit: tsv
    // written by the Python template: Nextflow allows eval outputs only with Bash scripts
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // prefix is read by the template
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'pgx_coverage_gate.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'gene\\tchrom\\tstart\\tend\\tlength_bp\\tmean_depth\\tfraction_at_min_depth\\tmin_mean_depth\\tmin_depth\\tmin_fraction\\tcallable\\treason${basis == 'panel_targets' ? '\\tcoverage_basis\\tpanel_targets\\tpanel_target_bp' : ''}\\n' > ${prefix}.pgx_coverage.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
