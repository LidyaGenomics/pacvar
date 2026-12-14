// Lidya: hybrid capture (--assay capture). Checks the panel target BED (--targets) against the
// reference .fai and writes the two BEDs the capture run uses:
//   targets.bed        the targets, sorted, overlapping or touching targets merged (names
//                      joined with ','), 4 columns; coverage QC (TARGET_QC) reads it
//   targets.padded.bed the targets padded by --target_padding bp (PacBio SMRT Link Target
//                      Enrichment default 3000) on each side, clipped to the contig, merged;
//                      DeepVariant --regions and the sawfish SV call filter read it
// A malformed BED, a contig missing from the reference, a non-primary contig (the SV call
// filter keeps chr1-22, X, Y, M only) or an empty BED fails the step, which is CORE: the run
// stops with the reason in the error (no capture analysis without valid targets).
// Logic in templates/capture_targets.py (unit test in tests/).
process CAPTURE_TARGETS {
    tag "${bed.name}"
    label 'process_single'

    container 'biocontainers/python:3.12.12'

    input:
    path(bed)
    path(fai)
    val(padding)

    output:
    path("targets.bed")       , emit: targets
    path("targets.padded.bed"), emit: padded
    path("targets.summary.tsv"), emit: summary
    // written by the Python template: Nextflow allows eval outputs only with Bash scripts
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'capture_targets.py'

    stub:
    """
    awk 'BEGIN { OFS = "\\t" } NF >= 3 && \$1 !~ /^(#|track|browser)/ { print \$1, \$2, \$3, (NF >= 4 ? \$4 : \$1 ":" \$2 "-" \$3) }' ${bed} > targets.bed
    awk -v p=${padding} 'BEGIN { OFS = "\\t" } { s = \$2 - p; if (s < 0) s = 0; print \$1, s, \$3 + p }' targets.bed > targets.padded.bed
    printf 'metric\\tvalue\\ntargets\\t0\\n' > targets.summary.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
