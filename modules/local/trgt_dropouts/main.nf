// Lidya: TRGT coverage dropouts, as in PacBio HiFi-human-WGS-WDL v4.1.0 (tasks/trgt.wdl):
// find_trgt_dropouts.py 0.3.0 (templates/, from PacificBiosciences/wdl-dockerfiles commit
// 1d99ff2f, BSD-3-Clause-Clear, licence next to it) on the sorted spanning BAM, with the
// sample's XX / XY expected-copy-number BED as --ploidybed. Lists every catalog locus where a
// haplotype has fewer than `coverage` spanning reads (FullDropout, HaplotypeDropout,
// PhasingDropout) or where low-quality (rq < 0.99) reads were seen. Feeds TRGT_DISEASE_SUMMARY,
// which never reports a dropped-out disease locus as normal.
// The script is a module template (inlined into .command.sh), so it runs on k8s without
// projectDir/bin on the task's volume. Haplotypes are the HiPhase HP tags: without phasing
// every covered diploid locus is a PhasingDropout.
process TRGT_DROPOUTS {
    tag "$meta.id"
    label 'process_single'

    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path(bam), path(bai), path(ploidy_bed)
    tuple val(meta2), path(catalog)
    val(coverage)

    output:
    tuple val(meta), path("*.dropouts.txt"), emit: dropouts
    // written by the Python template: Nextflow allows eval outputs only with Bash scripts
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // prefix and argv are read by the template; argv is a Python list body of quoted strings
    prefix = task.ext.prefix ?: "${meta.id}.trgt"
    def extra = (task.ext.args ?: '').tokenize(' ')
    argv = (extra + ['--ploidybed', "${ploidy_bed}", '--coverage', "${coverage}", "${catalog}", "${bam}"])
        .collect { arg -> "'${arg}'" }
        .join(', ')
    template 'find_trgt_dropouts.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.trgt"
    """
    printf 'chrom\\tstart\\tend\\ttrid\\texpected_ploidy\\thap1_count\\thap2_count\\tunphased_count\\tfail_read_count\\tdropout\\n' > ${prefix}.dropouts.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
