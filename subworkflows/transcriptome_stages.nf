nextflow.enable.dsl = 2

include { BAMBU_JOINT } from '../modules/local/bambu_joint/main'
include { SQANTI3_QC } from '../modules/local/sqanti3_qc/main'
include { GENE_EXPRESSION_EXPORT } from '../modules/local/gene_expression_export/main'


/*
 * ============================================================
 * BAMBU_MODE
 *
 * Run joint Bambu analysis using existing alignment BAMs.
 *
 * Validates:
 *   - Samplesheet sample IDs
 *   - Expected cohort size
 *   - BAM/sample matching
 *   - Duplicate sample IDs
 *   - BAM and BAI file integrity
 *
 * Input:
 *   Published alignment BAMs
 *   Samplesheet CSV/TSV
 *   Reference GTF
 *   Reference FASTA
 *
 * Output:
 *   BAMBU_JOINT results
 * ============================================================
 */

workflow BAMBU_MODE {

    /*
     * 1. Validate required parameters
     */

    if (!params.bam_dir)
        error "Missing --bam_dir"

    if (!params.samplesheet)
        error "Missing --samplesheet"

    if (!params.ref_annotation)
        error "Missing --ref_annotation"

    if (!params.ref_genome)
        error "Missing --ref_genome"

    if (!params.outdir)
        error "Missing --outdir"


    /*
     * 2. Load expected sample IDs from the samplesheet
     *
     * Supports CSV and TSV.
     */

    def delimiter = params.samplesheet
        .toString()
        .toLowerCase()
        .endsWith('.tsv') ? '\t' : ','

    expected_samples_ch = Channel
        .fromPath(
            params.samplesheet,
            checkIfExists: true
        )
        .splitCsv(
            header: true,
            sep: delimiter
        )
        .map { row ->

            def sample = row.sample?.toString()?.trim()

            if (
                !sample ||
                !(sample ==~ /[A-Za-z0-9._-]+/) ||
                sample in ['.', '..']
            ) {
                error(
                    "Invalid sample ID in samplesheet: " +
                    "${sample}"
                )
            }

            sample
        }
        .toList()
        .map { samples ->

            if (samples.isEmpty()) {
                error "Samplesheet is empty"
            }

            if (samples.size() != samples.toSet().size()) {
                error "Duplicate sample IDs in samplesheet"
            }

            if (
                params.expected_samples != null &&
                samples.size() !=
                (params.expected_samples as Integer)
            ) {
                error(
                    "Expected ${params.expected_samples} samples, " +
                    "found ${samples.size()} in samplesheet"
                )
            }

            log.info "===================================="
            log.info "BAMBU SAMPLESHEET VALIDATION"
            log.info "===================================="
            log.info "Samples: ${samples.size()}"
            log.info "Samplesheet: ${params.samplesheet}"
            log.info "===================================="

            // Wrap the list in a map to preserve it
            // as one value when combining channels.

            [samples: samples]
        }


    /*
     * 3. Find all published alignment BAMs
     *
     * Expected directory structure:
     *
     * bam_dir/
     *   sample1/sample1.sorted.bam
     *   sample2/sample2.sorted.bam
     */

    indexed_bams_ch = Channel
        .fromPath(
            "${params.bam_dir}/*/*.sorted.bam",
            checkIfExists: true
        )
        .toSortedList { a, b ->
            a.getFileName().toString() <=>
            b.getFileName().toString()
        }
        .map { bams ->

            // Preserve the BAM list as one value.

            [bams: bams]
        }
        .combine(expected_samples_ch)
        .map { bam_data, sample_data ->

            def bams = bam_data.bams
            def expected_samples = sample_data.samples

            /*
             * Validate BAM count.
             */

            if (
                params.expected_samples != null &&
                bams.size() !=
                (params.expected_samples as Integer)
            ) {
                error(
                    "Expected ${params.expected_samples} BAMs, " +
                    "found ${bams.size()}"
                )
            }

            /*
             * Validate BAM files.
             */

            bams.each { bam ->

                if (
                    !java.nio.file.Files.isRegularFile(bam) ||
                    java.nio.file.Files.size(bam) == 0
                ) {
                    error "Missing or empty BAM: ${bam}"
                }
            }

            /*
             * Extract sample IDs from BAM filenames.
             */

            def sample_names = bams.collect { bam ->

                bam.getFileName()
                   .toString()
                   .replaceFirst(/\.sorted\.bam$/, '')
            }

            /*
             * Validate BAM sample IDs.
             */

            if (sample_names.any {
                !it ||
                !(it ==~ /[A-Za-z0-9._-]+/) ||
                it in ['.', '..']
            }) {
                error "Invalid BAM sample ID"
            }

            /*
             * Reject duplicate BAM sample IDs.
             */

            if (
                sample_names.size() !=
                sample_names.toSet().size()
            ) {
                error "Duplicate BAM sample IDs"
            }

            /*
             * Require exact BAM/samplesheet matching.
             */

            def expected_set = expected_samples.toSet()
            def observed_set = sample_names.toSet()

            if (observed_set != expected_set) {

                def missing = expected_set - observed_set

                def unexpected = observed_set - expected_set

                error(
                    "BAM/sample mismatch.\n" +
                    "Missing BAMs: ${missing}\n" +
                    "Unexpected BAMs: ${unexpected}"
                )
            }

            /*
             * Verify each BAM is stored in its
             * corresponding sample directory.
             */

            bams.each { bam ->

                def sample = bam.getFileName()
                    .toString()
                    .replaceFirst(/\.sorted\.bam$/, '')

                def directory_name = bam.getParent()
                    .getFileName()
                    .toString()

                if (directory_name != sample) {
                    error(
                        "BAM directory/sample mismatch: " +
                        "${bam}"
                    )
                }
            }

            /*
             * Print validation summary.
             */

            log.info "===================================="
            log.info "Krill Renew - BAMBU JOINT"
            log.info "===================================="
            log.info "BAM samples: ${bams.size()}"
            log.info "Expected samples: ${expected_samples.size()}"
            log.info "BAM input: ${params.bam_dir}"
            log.info "BAM/sample matching validated"
            log.info "===================================="

            // Return the validated BAM list.

            bams
        }


    /*
     * 4. Match each BAM to its existing BAI index
     */

    indexed_bais_ch = indexed_bams_ch.map { bams ->

        bams.collect { bam ->

            def bai = file(
                "${bam}.bai",
                checkIfExists: true
            )

            if (
                !java.nio.file.Files.isRegularFile(bai) ||
                java.nio.file.Files.size(bai) == 0
            ) {
                error "Missing or empty BAI: ${bai}"
            }

            bai
        }
    }


    /*
     * 5. Load reference annotation
     */

    annotation_ch = Channel.value(
        file(
            params.ref_annotation,
            checkIfExists: true
        )
    )


    /*
     * 6. Load reference genome
     */

    genome_ch = Channel.value(
        file(
            params.ref_genome,
            checkIfExists: true
        )
    )


    /*
     * 7. Load Bambu R script
     */

    bambu_script_ch = Channel.value(
        file(
            "${projectDir}/bin/run_bambu.R",
            checkIfExists: true
        )
    )


    /*
     * 8. Run joint Bambu analysis
     *
     * BAM and BAI inputs retain their original
     * module interface.
     */

    BAMBU_JOINT(
        indexed_bams_ch,
        indexed_bais_ch,
        annotation_ch,
        genome_ch,
        bambu_script_ch
    )
}


/*
 * ============================================================
 * POST_BAMBU_MODE
 *
 * Run downstream transcriptome annotation
 * using existing Bambu results.
 *
 * Includes:
 *   - SQANTI3 structural QC
 *   - Gene expression export
 *
 * Does not rerun Bambu.
 * ============================================================
 */

workflow POST_BAMBU_MODE {

    /*
     * 1. Validate required parameters
     */

    if (!params.bambu_dir)
        error "Missing --bambu_dir"

    if (!params.ref_annotation)
        error "Missing --ref_annotation"

    if (!params.ref_genome)
        error "Missing --ref_genome"

    if (!params.outdir)
        error "Missing --outdir"


    /*
     * 2. Load existing Bambu results
     */

    def bambu_dir = file(
        params.bambu_dir,
        checkIfExists: true
    )


    /*
     * 3. Validate completed Bambu outputs
     */

    [
        'bambu_transcripts.rds',
        'extended_annotations.gtf',
        'counts_transcript.txt',
        'counts_gene.txt',
        'uniqueCounts_transcript.txt',
        'sample_manifest.tsv'
    ].each { filename ->

        def target = file(
            "${params.bambu_dir}/${filename}"
        )

        if (!target.isFile() || target.size() == 0) {
            error "Missing or empty Bambu output: ${target}"
        }
    }


    /*
     * 4. Create Bambu channel
     */

    bambu_ch = Channel.value(bambu_dir)


    /*
     * 5. Load reference annotation
     */

    annotation_ch = Channel.value(
        file(
            params.ref_annotation,
            checkIfExists: true
        )
    )


    /*
     * 6. Load reference genome
     */

    genome_ch = Channel.value(
        file(
            params.ref_genome,
            checkIfExists: true
        )
    )


    /*
     * 7. Load gene expression export script
     */

    export_script_ch = Channel.value(
        file(
            "${projectDir}/bin/export_gene_expression.py",
            checkIfExists: true
        )
    )


    /*
     * 8. Print configuration
     */

    log.info "===================================="
    log.info "Krill Renew - POST BAMBU"
    log.info "===================================="
    log.info "Bambu: ${params.bambu_dir}"
    log.info "Output: ${params.outdir}"
    log.info "Running SQANTI3 and Gene Expression Export"


    /*
     * 9. Run independent downstream modules
     *
     * Both modules can run concurrently
     * when HPC resources permit.
     */

    SQANTI3_QC(
        bambu_ch,
        annotation_ch,
        genome_ch
    )

    GENE_EXPRESSION_EXPORT(
        bambu_ch,
        annotation_ch,
        export_script_ch
    )
}
