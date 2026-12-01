
nextflow.enable.dsl = 2

include { JUNCTION_EXTRACT; JUNCTION_DJU } from '../modules/local/junction_analysis/main'
include { JAFFAL } from '../modules/local/jaffal/main'
include { FUSION_MERGE } from '../modules/local/fusion_merge/main'


/*
 * ============================================================
 * Shared samplesheet validation
 *
 * Supports CSV and TSV.
 * Validates sample IDs, conditions and cohort size.
 * ============================================================
 */

def publishedSampleRows(boolean requireComparisonGroups) {

    // Detect CSV / TSV delimiter.

    def delimiter = params.samplesheet
        .toString()
        .toLowerCase()
        .endsWith('.tsv') ? '\t' : ','

    return Channel
        .fromPath(
            params.samplesheet,
            checkIfExists: true
        )
        .splitCsv(
            header: true,
            sep: delimiter
        )
        .toList()
        .map { rows ->

            // Reject an empty samplesheet.

            if (rows.isEmpty()) {
                error "Samplesheet is empty"
            }

            // Validate expected cohort size if provided.

            if (
                params.containsKey('expected_samples') &&
                params.expected_samples != null &&
                rows.size() != (params.expected_samples as Integer)
            ) {
                error(
                    "Expected ${params.expected_samples} samples, " +
                    "found ${rows.size()}"
                )
            }

            // Validate sample IDs.

            def samples = rows.collect {
                it.sample?.toString()?.trim()
            }

            if (samples.any {
                !it || !(it ==~ /[A-Za-z0-9._-]+/)
            }) {
                error "Invalid sample ID in samplesheet"
            }

            if (samples.size() != samples.toSet().size()) {
                error "Duplicate sample IDs"
            }

            // Validate condition labels.

            def groups = rows.collect {
                it.condition?.toString()?.trim()
            }

            if (groups.any { !it }) {
                error "Missing condition in samplesheet"
            }

            // Require HR and control for comparative analyses.

            if (requireComparisonGroups) {

                if (groups.toSet() != ['HR', 'control'].toSet()) {
                    error "This analysis requires HR and control"
                }

                if (
                    groups.count('HR') < 2 ||
                    groups.count('control') < 2
                ) {
                    error(
                        "This analysis requires at least " +
                        "two samples per group"
                    )
                }
            }

            // Print cohort validation summary.

            log.info "===================================="
            log.info "KRILL SAMPLE VALIDATION"
            log.info "===================================="
            log.info "Stage: ${params.stage}"
            log.info "Samples: ${rows.size()}"
            log.info "HR: ${groups.count('HR')}"
            log.info "Control: ${groups.count('control')}"
            log.info "===================================="

            // Deterministic sample order.

            rows.sort {
                a, b ->
                    a.sample.toString() <=>
                    b.sample.toString()
            }
        }
}


/*
 * ============================================================
 * JUNCTION_MODE
 *
 * Existing sorted BAM files
 *   -> JUNCTION_EXTRACT
 *   -> JUNCTION_DJU
 * ============================================================
 */

workflow JUNCTION_MODE {

    // Validate required parameters.

    for (name in [
        'samplesheet',
        'outdir',
        'bam_dir',
        'ref_annotation'
    ]) {
        if (!params[name]) {
            error "Missing --${name}"
        }
    }

    samplesheet_ch = Channel.value(
        file(
            params.samplesheet,
            checkIfExists: true
        )
    )

    // Junction/DJU requires HR and control.

    rows_ch = publishedSampleRows(true)

    // Match BAM files to samplesheet.

    bam_ch = rows_ch.map { rows ->

        rows.collect { row ->

            def sample = row.sample.toString().trim()

            def bam = file(
                "${params.bam_dir}/${sample}/${sample}.sorted.bam",
                checkIfExists: true
            )

            // Reject missing or empty BAM files.

            if (!bam.isFile() || bam.size() == 0) {
                error(
                    "Missing or empty BAM for sample " +
                    "${sample}: ${bam}"
                )
            }

            bam
        }
    }

    // Extract splice junctions.

    JUNCTION_EXTRACT(
        bam_ch,
        samplesheet_ch,
        Channel.value(
            file(
                params.ref_annotation,
                checkIfExists: true
            )
        ),
        Channel.value(
            file(
                "${projectDir}/bin/run_junction_analysis.py",
                checkIfExists: true
            )
        )
    )

    // Differential junction usage.

    JUNCTION_DJU(
        JUNCTION_EXTRACT.out.results,
        samplesheet_ch,
        Channel.value(
            file(
                "${projectDir}/bin/run_differential_junction_usage.R",
                checkIfExists: true
            )
        )
    )
}


/*
 * ============================================================
 * FUSION_MODE
 *
 * Existing merged FASTQ files
 *   -> JAFFAL
 *   -> FUSION_MERGE
 * ============================================================
 */

workflow FUSION_MODE {

    // Resolve merged FASTQ root.

    def fastq_input_dir = (
        params.merged_fastq_dir ?: params.fastq_dir
    )

    // Validate required parameters.

    for (name in [
        'samplesheet',
        'outdir'
    ]) {
        if (!params[name]) {
            error "Missing --${name}"
        }
    }

    if (!fastq_input_dir) {
        error(
            "Fusion stage requires --merged_fastq_dir " +
            "(or legacy --fastq_dir)"
        )
    }

    samplesheet_ch = Channel.value(
        file(
            params.samplesheet,
            checkIfExists: true
        )
    )

    // Validate HR/control labels before launching JAFFAL.

    rows_ch = publishedSampleRows(true)

    // Create one FASTQ tuple per sample.

    fastq_ch = rows_ch.flatMap { rows ->

        rows.collect { row ->

            def sample = row.sample.toString().trim()

            def meta = [
                sample: sample,
                condition: row.condition.toString().trim()
            ]

            // Expected FASTCAT published structure:
            // fastcat/sampleX/merged_fastq/sampleX.fastq.gz

            def fastq = file(
                "${fastq_input_dir}/${sample}/merged_fastq/${sample}.fastq.gz",
                checkIfExists: true
            )

            // Reject missing or empty FASTQ files.

            if (!fastq.isFile() || fastq.size() == 0) {
                error(
                    "Missing or empty FASTQ for sample " +
                    "${sample}: ${fastq}"
                )
            }

            tuple(meta, fastq)
        }
    }

    // Run JAFFAL independently for each sample.

    JAFFAL(fastq_ch)

    // Collect all per-sample JAFFAL CSV outputs.

    fusion_csv_ch = JAFFAL.out.calls
        .map { meta, csv -> csv }
        .collect()

    // Merge fusion calls across the cohort.

    FUSION_MERGE(
        fusion_csv_ch,
        samplesheet_ch,
        Channel.value(
            file(
                "${projectDir}/bin/merge_fusions.py",
                checkIfExists: true
            )
        )
    )
}
