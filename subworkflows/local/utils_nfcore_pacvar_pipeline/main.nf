//
// Subworkflow with functionality specific to the nf-core/pacvar pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message


    main:
    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/pacvar ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/pacvar/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )


    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //

    channel
        .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
        .map {
            meta, bam, pbi, fail ->
                def repeat_id = meta.repeat_id ?: params.repeat_id ?: ""
                def new_meta = meta + [ 'repeat_id': repeat_id ]
                return [new_meta, bam, fail]
        }
        .flatMap { meta, bam, fail ->
            def items = []
            if (bam) items << [meta + [type: 'hifi'], bam]
            if (fail) items << [meta + [type: 'fail'], fail]
            return items
        }
        .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet

    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

        // Lidya failure model (3.1.2): failed branch rows name the failed task with its exit
        // code and work-dir hash (from failed_tasks.tsv, written by the branch errorStrategy).
        fillBranchStatusFailures(outdir)

        // Lidya failure model (FAILURE_MODEL.md 3.1.2): on a core failure the status rows never
        // reach writeBranchStatus, so write the core row here (branch_status.tsv is always
        // written) with the failed step, exit code and work-dir hash.
        writeCoreFailureStatus(outdir)
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
        // Lidya failure model: write the core row here as well, so branch_status.tsv and
        // core_failure.tsv exist even when the run ends before onComplete can run (a
        // terminated run, a failing completion email). Idempotent: an existing
        // branch_status.tsv is kept, core_failure.tsv gets the same row again.
        writeCoreFailureStatus(outdir)
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Lidya: status rows for optional analyses (Paraphase, MitorSaw, pb-StarPhase, PharmCAT, TRGT dropouts,
// TRGT plots, Kivvi later). Kept for one release for pacbio_service pins that read
// optional_failures.tsv; branch_status.tsv (branchStatus below) replaces it and tells a failed
// step from one whose input branch failed.
// expected: [meta] per sample the step ran for; output: [meta, ...] per sample that finished.
// Returns [meta, step, status (ok | failed), detail].
//
def optionalStepStatus(expected, output, step) {
    return expected
        .map { meta -> [meta, step] }
        .join(output.map { row -> [row[0], 'ok'] }, remainder: true)
        .filter { _meta, step_name, _status -> step_name != null }
        .map { meta, step_name, status ->
            status
                ? [meta, step_name, 'ok', '']
                : [meta, step_name, 'failed', 'no output: the step failed or its input step did not finish; see <id>.branch_status.tsv']
        }
}

//
// Lidya failure model (pacbio_build/design/FAILURE_MODEL.md section 3.1.2): one status row per
// sample, branch and step for <outdir>/pipeline_info/<id>.branch_status.tsv.
// Row: [meta, branch, step, status, blocked_by, detail]
//   status: ok | failed (the step ran and wrote nothing) | blocked (an input branch is failed
//           or blocked; blocked_by names it) | not_requested (--skip_* or static config)
// Branch steps are `ignore`d on failure (conf/modules.config), so a failed step leaves no
// output; the status says which branch is missing and why. Exit code and work-dir hash are
// not known here: fillBranchStatusFailures adds them when the run completes.
//
// samples:   [meta] per sample
// output:    [meta, ...] per sample whose step finished
// upstreams: list of status-row channels of the branches this step reads; an upstream row
//            that is failed / blocked makes this row blocked (not_requested upstreams do not
//            block: that is the static configuration, reported on its own row)
//
def branchStatus(samples, output, branch, step, upstreams = []) {
    def ch = samples.map { meta -> [meta, []] }
    upstreams.each { up ->
        ch = ch
            .join(up.map { row -> [row[0], row[3] in ['failed', 'blocked'] ? row[1] : ''] }, remainder: true)
            .filter { row -> row[1] != null }
            .map { meta, blocked, up_branch -> [meta, up_branch ? (blocked + [up_branch]).unique() : blocked] }
    }
    return ch
        .join(output.map { row -> [row[0], 'done'] }, remainder: true)
        .filter { row -> row[1] != null }
        .map { meta, blocked, done ->
            done
                ? [meta, branch, step, 'ok', '', '']
                : blocked
                    ? [meta, branch, step, 'blocked', blocked.join(','), "not run: input branch ${blocked.join(',')} did not finish".toString()]
                    : [meta, branch, step, 'failed', '', 'the step failed and wrote no output (branch isolated, run continued)']
        }
}

//
// Lidya: status rows for a branch that was not requested (--skip_* or static configuration).
//
def branchNotRequested(samples, branch, step, reason) {
    return samples.map { meta -> [meta, branch, step, 'not_requested', '', reason] }
}

//
// Lidya: status rows for a branch whose configured input is missing (a catalog or database
// path that does not exist). The branch fails; the rest of the run goes on (no substitute file).
//
def branchConfigFailed(samples, branch, step, detail) {
    return samples.map { meta -> [meta, branch, step, 'failed', '', detail] }
}

//
// Lidya: replace the status of the rows whose sample is in `metas` ([meta] channel).
//
def branchStatusOverride(rows, metas, status, detail) {
    return rows
        .map { row -> [row[0], row] }
        .join(metas.map { meta -> [meta, true] }, remainder: true)
        .filter { row -> row[1] != null }
        .map { _meta, row, hit -> hit ? row[0..2] + [status, '', detail] : row }
}

//
// Lidya: add `note` to the detail of the ok rows.
//
def branchStatusNote(rows, note) {
    return rows.map { row -> row[3] == 'ok' && note ? row[0..4] + [note] : row }
}

//
// Lidya: per-sample note ([meta, note] channel) on the ok rows, e.g. the chrX / chrY ploidy
// DeepVariant used for the snv row.
//
def branchStatusSampleNote(rows, notes) {
    return rows
        .join(notes, remainder: true)
        .filter { row -> row[1] != null }
        .map { meta, branch, step, status, blocked, detail, note ->
            status == 'ok' && note
                ? [meta, branch, step, status, blocked, detail ? "${detail}; ${note}".toString() : note]
                : [meta, branch, step, status, blocked, detail]
        }
}

//
// Lidya: Kivvi low-coverage note on an ok branch row (see kivviCoverageNote).
//
def kivviBranchCoverageNote(rows, mean_cov, min_cov) {
    return rows
        .join(mean_cov)
        .map { meta, branch, step, status, blocked, detail, cov ->
            status == 'ok' && cov != null && cov < min_cov
                ? [meta, branch, step, status, blocked, "low_coverage: mean depth ${String.format('%.1f', cov)}x is under the ${min_cov}x Kivvi needs; treat the copy number as low confidence".toString()]
                : [meta, branch, step, status, blocked, detail]
        }
}

//
// Lidya: <outdir>/pipeline_info/<id>.branch_status.tsv from the status rows, header first,
// rows sorted. Columns: branch step status blocked_by exit task_hash detail (exit and
// task_hash are '.' here; fillBranchStatusFailures sets them, and the failed task as step, in
// the completion handler).
//
def writeBranchStatus(rows, outdir) {
    return rows
        .map { meta, branch, step, status, blocked, detail ->
            def clean = (detail ?: '').toString().replaceAll(/[\t\r\n]+/, ' ')
            [meta.id, "${branch}\t${step}\t${status}\t${blocked ?: ''}\t.\t.\t${clean}".toString()]
        }
        .groupTuple()
        .map { id, lines -> ["${id}.branch_status.tsv", (['branch\tstep\tstatus\tblocked_by\texit\ttask_hash\tdetail'] + lines.sort()).join('\n') + '\n'] }
        .collectFile(storeDir: "${outdir}/pipeline_info")
}

//
// Lidya failure model (3.1.2): the branch of a failed task, by its process name (simple name or
// the full path for subworkflow steps). Same table as pacbio_service pacvar_outputs.PROCESS_BRANCH.
//
def failedTaskBranch(String full) {
    def simple = full.tokenize(':') ? full.tokenize(':')[-1] : full
    def table = [
        [/.*:VCF_ANNOTATE_ENSEMBLVEP_SNP:.*/, 'vep_snv'],
        [/.*:VCF_ANNOTATE_ENSEMBLVEP_SV:.*/, 'vep_sv'],
        [/.*:VCF_ANNOTATE_ENSEMBLVEP_CNV:.*/, 'vep_cnv'],
        [/^HIFICNV$/, 'hificnv'],
        [/^PBCPGTOOLS_.*$/, 'pbcpgtools'],
        [/.*:BAM_M6A_ADDNUCLEOSOMES_FIBERTOOLS:.*|^FIBERTOOLSRS_.*$/, 'fibertools'],
        [/^(DEEPVARIANT_.*|GATK4_HAPLOTYPECALLER)$/, 'snv'],
        [/.*:BAM_SV_VARIANT_CALLING:.*|^(SAWFISH_.*|PBSV_.*|VCF_STRIP_NUL)$/, 'sv'],
        [/^HIPHASE$/, 'phasing'],
        [/^METHBAT_PILEUP$/, 'methylation'],
        [/^METHBAT_PROFILE$/, 'methylation_profile'],
        [/^TRGT_PLOT$/, 'repeats_plots'],
        [/.*:REPEAT_CHARACTERIZATION:.*|^(TRGT_.*|SAMTOOLS_(SORT|INDEX)_TRGT)$/, 'repeats'],
        [/^KIVVI_KIV2$/, 'kivvi_kiv2'],
        [/^KIVVI_D4Z4$/, 'kivvi_d4z4'],
        [/^PARAPHASE$/, 'paralogs'],
        [/^MITORSAW_HAPLOTYPE$/, 'mito'],
        [/^(PBSTARPHASE_DIPLOTYPE|PGX_PANEL_REGIONS|MOSDEPTH_PGX|PGX_COVERAGE_GATE)$/, 'pgx'],
        [/^PHARMCAT$/, 'pgx_pharmcat'],
        [/^(FASTQC|SAMTOOLS_STATS|SAMTOOLS_FLAGSTAT|BCFTOOLS_STATS|MULTIQC|MOSDEPTH_TARGETS|TARGET_QC)$/, 'qc'],
    ]
    def hit = table.find { pair -> simple ==~ pair[0] || full ==~ pair[0] }
    return hit ? hit[1] : null
}

//
// Lidya failure model (3.1.2): fill the failed rows of every <id>.branch_status.tsv with the
// failed task (step = the process that failed, not the branch's last step), its exit code and
// its work-dir hash, from <outdir>/pipeline_info/failed_tasks.tsv (one line per ignored task,
// written by the branch errorStrategy in conf/modules.config: name, exit, hash). A row whose
// step failed without a task (a missing configured input) keeps '.'. Never raises (a
// completion handler); pacbio_service still reads the execution trace when a row has no hash.
//
def fillBranchStatusFailures(outdir) {
    try {
        def info_dir = file("${outdir}/pipeline_info")
        def record = file("${outdir}/pipeline_info/failed_tasks.tsv")
        if (!record.exists()) {
            return
        }
        def tasks = record.readLines().findAll { line -> line.trim() }.collect { line ->
            def cols = line.split('\t', -1)
            def name = cols[0]
            def full = name.contains(' (') ? name.substring(0, name.indexOf(' (')) : name
            def tag = name.contains(' (') && name.endsWith(')') ? name.substring(name.indexOf(' (') + 2, name.length() - 1) : ''
            [full: full, simple: full.tokenize(':')[-1], tag: tag, branch: failedTaskBranch(full),
             exit: cols.size() > 1 && cols[1] ? cols[1] : '.', hash: cols.size() > 2 && cols[2] ? cols[2] : '.']
        }
        info_dir.listFiles().findAll { f -> f.name.endsWith('.branch_status.tsv') }.each { status ->
            def id = status.name - '.branch_status.tsv'
            def lines = status.readLines()
            def changed = false
            def out = lines.collect { line ->
                def cols = line.split('\t', -1)
                if (cols.size() < 7 || cols[2] != 'failed' || (cols[4] != '.' && cols[5] != '.')) {
                    return line
                }
                def mine = tasks.findAll { t -> t.branch == cols[0] && (t.tag == id || t.tag == 'pacvar') }
                def task = mine.find { t -> t.simple == cols[1] } ?: (mine ? mine[0] : null)
                if (!task) {
                    return line
                }
                changed = true
                return ([cols[0], task.simple, cols[2], cols[3], task.exit, task.hash] + cols[6..-1]).join('\t')
            }
            if (changed) {
                status.text = out.join('\n') + '\n'
            }
        }
    }
    catch (Exception e) {
        log.error "Could not add the failed tasks to branch_status.tsv: ${e.message}"
    }
}

//
// Lidya failure model: the core failure row, from the run's error report. Core steps map to
// the core branch they belong to (INFER_SEX -> karyotype, the others -> alignment); a step
// outside the branch list (it ends the run by the default rule) is reported under `core`.
// Returns [step, exit, task_hash, detail].
//
def coreFailureInfo(String report) {
    def proc = (report =~ /Error executing process > '([^']+)'/)
    def full = proc.find() ? proc.group(1) : ''
    def step = full ? full.tokenize(' ')[0].tokenize(':')[-1] : 'unknown'
    def code = (report =~ /exit status \((-?\d+)\)/)
    def exit = code.find() ? code.group(1) : '.'
    def work = (report =~ /\/work\/([0-9a-f]{2})\/([0-9a-f]{6,})/)
    def hash = work.find() ? "${work.group(1)}/${work.group(2).substring(0, 6)}".toString() : '.'
    def detail = (report =~ /Caused by:\s*\n\s*([^\n]+)/)
    def text = detail.find() ? detail.group(1).trim() : (report.readLines().find { line -> line.trim() } ?: 'run failed')
    return [step, exit, hash, text.replaceAll(/[\t\r\n]+/, ' ').take(300)]
}

def coreFailureBranch(String step) {
    if (step == 'INFER_SEX') { return 'karyotype' }
    if (step in ['PBMM2_ALIGN', 'SAMTOOLS_SORT', 'SAMTOOLS_INDEX', 'MOSDEPTH', 'LIMA', 'PBTK_PBMERGE', 'CAPTURE_TARGETS', 'CAPTURE_READS', 'PBMARKDUP']) { return 'alignment' }
    return 'core'
}

//
// Lidya failure model: <outdir>/pipeline_info/<id>.branch_status.tsv for each sample of the
// sample sheet whose file was not written (the run ended on a core failure), with the core
// row only; the branch rows of an ended run are unknown. Never raises (a completion handler).
//
def writeCoreFailureStatus(outdir) {
    if (workflow.success) {
        return
    }
    try {
        def report = (workflow.errorReport ?: workflow.errorMessage ?: '').toString()
        def info = coreFailureInfo(report)
        def header = 'branch\tstep\tstatus\tblocked_by\texit\ttask_hash\tdetail'
        def row = "${coreFailureBranch(info[0])}\t${info[0]}\tfailed\t\t${info[1]}\t${info[2]}\t${info[3]}".toString()
        def info_dir = file("${outdir}/pipeline_info")
        info_dir.mkdirs()
        def ids = []
        if (params.input && file(params.input).exists()) {
            def lines = file(params.input).readLines().findAll { line -> line.trim() }
            if (lines) {
                def cols = lines[0].split(',').collect { col -> col.trim() }
                def idx = cols.indexOf('sample')
                if (idx >= 0) {
                    ids = lines.drop(1).collect { line -> line.split(',', -1)[idx].trim() }.findAll { id -> id }.unique()
                }
            }
        }
        ids.each { id ->
            def status = file("${outdir}/pipeline_info/${id}.branch_status.tsv")
            if (!status.exists()) {
                status.text = header + '\n' + row + '\n'
            }
        }
        file("${outdir}/pipeline_info/core_failure.tsv").text = header + '\n' + row + '\n'
    }
    catch (Exception e) {
        log.error "Could not write the core failure status: ${e.message}"
    }
}

//
// Lidya: status rows for an optional analysis that did not run for any sample.
// samples: [meta] per sample. Returns [meta, step, 'not_run', reason].
//
def optionalStepNotRun(samples, step, reason) {
    return samples.map { meta -> [meta, step, 'not_run', reason] }
}

//
// Lidya: mean whole-genome depth from a mosdepth summary (the `total` row), null when absent.
//
def mosdepthMeanCoverage(summary) {
    def total = summary.text.readLines().find { line -> line.startsWith('total\t') }
    def cols = total ? total.tokenize('\t') : []
    return cols.size() > 3 && cols[3].isNumber() ? cols[3].toDouble() : null
}

//
// Lidya: Kivvi needs 25-30x WGS (30x for D4Z4) but may still write a copy number below
// that. An ok status row gets a low-coverage note in its detail when the sample's mean
// depth (mosdepthMeanCoverage) is under min_cov.
// status: [meta, step, status, detail]; mean_cov: [meta, mean depth or null].
//
def kivviCoverageNote(status, mean_cov, min_cov) {
    return status
        .join(mean_cov)
        .map { meta, step, step_status, detail, cov ->
            step_status == 'ok' && cov != null && cov < min_cov
                ? [meta, step, step_status, "low_coverage: mean depth ${String.format('%.1f', cov)}x is under the ${min_cov}x Kivvi needs; treat the copy number as low confidence".toString()]
                : [meta, step, step_status, detail]
        }
}

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()
    validateAssayParameters()
}

//
// Lidya: --assay capture (hybrid capture) needs a target BED and the sample sex; the capture
// parameters mean nothing without it. Every problem stops the run at launch with the reason:
// no silent fallback to WGS behaviour, no ignored parameter.
//
def validateAssayParameters() {
    def assay = (params.assay ?: 'wgs').toString()
    if (!(assay in ['wgs', 'capture'])) {
        error("--assay must be wgs or capture, got '${assay}'")
    }
    if (assay != 'capture') {
        def stray = [targets: params.targets, sex: params.sex].findAll { _k, v -> v }.keySet()
        if (stray) {
            error("${stray.collect { k -> "--${k}" }.join(', ')}: used only with --assay capture (this run is --assay ${assay}). Remove them, or add --assay capture.")
        }
        return
    }
    def problems = []
    if (params.workflow != 'wgs') {
        problems << "--assay capture runs with --workflow wgs only (got --workflow ${params.workflow})"
    }
    if (!params.targets) {
        problems << '--targets <panel target BED> is required with --assay capture (DeepVariant regions, SV call filter and coverage QC are all taken from it)'
    }
    else if (!file(params.targets).exists()) {
        problems << "--targets file not found: ${params.targets}"
    }
    if (!(params.sex in ['XX', 'XY'])) {
        problems << "--sex XX or --sex XY is required with --assay capture (sex is not inferred from panel coverage; got '${params.sex ?: ''}')"
    }
    if (params.intervals) {
        problems << '--intervals cannot be combined with --assay capture: DeepVariant regions come from --targets plus --target_padding'
    }
    if (!(params.target_padding instanceof Integer) || params.target_padding < 0) {
        problems << "--target_padding must be a whole number >= 0 (got '${params.target_padding}')"
    }
    if (problems) {
        error("--assay capture:\n  " + problems.join('\n  '))
    }
}

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    return [ metas[0], fastqs ]
}
//
// Get attribute from genome config file e.g. fasta
//
def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[ params.genome ].containsKey(attribute)) {
            return params.genomes[ params.genome ][ attribute ]
        }
    }
    return null
}

//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
            "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
            "  Currently, the available genome keys are:\n" +
            "  ${params.genomes.keySet().join(", ")}\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def citation_text = [
            "Tools used in the workflow included:",
            "MultiQC (Ewels et al. 2016)",
            "SAMtools (Li et al. 2009)",
            "BCFtools (Danecek et al. 2021)",
            "TRGT (Dolzhenko et al. 2024)",
            "HiPhase (Holt et al. 2024)",
            "Deepvariant (Poplin et al. 2018)",
            "HaplotypeCaller (Poplin et al. 2017)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>",
            "<li>Li H, Handsaker B, Wysoker A et al. The Sequence Alignment/Map format and SAMtools. Bioinformatics 2009;25:2078–9.</li>",
            "<li>Danecek P, Bonfield JK, Liddle J et al. Twelve years of SAMtools and BCFtools. Gigascience 2021;10, DOI: 10.1093/gigascience/giab008.</li>",
            "<li>Dolzhenko E, English A, Dashnow H et al. Characterization and visualization of tandem repeats at genome scale. Nat Biotechnol 2024;42:1606–14.</li>",
            "<li>Holt JM, Saunders CT, Rowell WJ et al. HiPhase: jointly phasing small, structural, and tandem repeat variants from HiFi sequencing. Bioinformatics 2024;40, DOI: 10.1093/bioinformatics/btae042.</li>",
            "<li>Poplin R, Chang P-C, Alexander D et al. A universal SNP and small-indel variant caller using deep neural networks. Nat Biotechnol 2018;36:983–7.</li>",
            "<li>Poplin R, Ruano-Rubio V, DePristo MA et al. Scaling accurate genetic variant discovery to tens of thousands of samples. BioRxiv 2017, DOI: 10.1101/201178.</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
