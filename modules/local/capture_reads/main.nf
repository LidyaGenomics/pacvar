// Lidya: hybrid capture (--assay capture). pbmarkdup marks PCR duplicates on the reads before
// alignment, as PacBio SMRT Link Target Enrichment runs it (pbmarkdup, then pbmm2; pbmm2 keeps
// the duplicate flag). pbmarkdup needs one record per read: an aligned input BAM repeats a
// read name in its supplementary records and pbmarkdup stops ("Read name ... is not unique").
// So an aligned input (a header with @SQ lines) is turned back into reads: primary records
// only (-F 0x900), alignment removed with `samtools reset` (reverse-strand reads restored to
// their sequenced orientation, old duplicate flags cleared, pbmarkdup sets them again). An
// unaligned input only loses secondary / supplementary records, which it does not have.
// The mode is written to <prefix>.capture_reads.txt.
process CAPTURE_READS {
    tag "$meta.id"
    label 'process_low'

    container 'biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${prefix}.bam")              , emit: bam
    tuple val(meta), path("${prefix}.capture_reads.txt"), emit: report
    // versions.yml, not an eval output: a new eval output renumbers Nextflow's internal eval
    // variables in every later process and changes the WGS task hashes
    path("versions.yml"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.reads"
    """
    if samtools view -H ${bam} | grep -q '^@SQ'; then
        samtools view -@ ${task.cpus} -u -F 0x900 ${bam} | samtools reset -@ ${task.cpus} -o ${prefix}.bam -
        mode='aligned input: primary records, alignment removed (samtools reset)'
    else
        samtools view -@ ${task.cpus} -b -F 0x900 -o ${prefix}.bam ${bam}
        mode='unaligned input: reads kept as they are'
    fi
    n_in=\$(samtools view -c -F 0x900 ${bam})
    n_out=\$(samtools view -c ${prefix}.bam)
    if [ "\$n_in" != "\$n_out" ]; then
        echo "read count changed: \$n_in primary records in, \$n_out reads out" >&2
        exit 1
    fi
    printf 'mode\\t%s\\nreads\\t%s\\n' "\$mode" "\$n_out" > ${prefix}.capture_reads.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.reads"
    """
    touch ${prefix}.bam
    printf 'mode\\tstub\\nreads\\t0\\n' > ${prefix}.capture_reads.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
