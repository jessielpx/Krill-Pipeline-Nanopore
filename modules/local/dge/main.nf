/*
 * Krill Renew - DGE (Gene-Level Differential Expression Analysis via DESeq2)
 *
 * Performs gene-level differential expression testing on cohort-wide bambu gene counts using Bioconductor `DESeq2`, supporting customizable multi-factor design formulas and low-count pre-filtering thresholds.
 *
 * Input:
 *    - path bambu_results: Directory containing `counts_gene.txt`
 *    - path samplesheet: Cohort metadata CSV with sample IDs & covariates
 *    - path dge_script: Driver R script (`run_dge.R`)
 *
 *  Configurable Parameters (passed via `KRILL_DGE_*` environment variables):
 *    - params.dge_design: GLM formula (default: "~ condition"; for full 91-sample cohort use "~ run + subtype + condition")
 *    - params.dge_min_count: Minimum read count threshold (default: 10)
 *    - params.dge_min_samples: Minimum samples meeting count threshold (optional; defaults to smallest group size inside `run_dge.R`)
 *
 *  Output (published to `05_dge/dge_results`):
 *    - dge_HR_vs_control.tsv: DESeq2 differential expression results table
 *    - normalized_gene_counts.tsv: Size-factor normalized gene count matrix
 *    - dge_sample_qc.tsv: Sample-level library size & dispersion QC
 *    - dge_input_qc.tsv: Pre-filtering & sample matching summary
 *    - dge_design_matrix.tsv: Exact model matrix used by DESeq2
 *    - deseq2_dds.rds: Serialized `DESeqDataSet` object
 *    - R_session_info.txt: Complete R/Bioconductor provenance
 */

process DGE {

    tag "HR_vs_control"

    cpus 2
    memory '16 GB'
    time '4h'

    publishDir "${params.outdir}/05_dge",
        mode: 'copy'

    input:
    path bambu_results
    path samplesheet
    path dge_script

    output:
    path 'dge_results', emit: results

    shell:
    '''
    set -euo pipefail

    # ========================================================
    # 1. Load R environment
    # ========================================================

    module --force purge

    module load StdEnv/2023
    module load r/4.6.1

    export R_LIBS_USER="!{params.r_libs_user ?: ''}"

    export BIOCONDUCTOR_CONFIG_FILE="!{params.bioconductor_config_file ?: ''}"

    export BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS=FALSE

    if [[ -z "$R_LIBS_USER" ]]; then
        echo "ERROR: Set r_libs_user in params.yaml" >&2
        exit 1
    fi

    if [[ ! -d "$R_LIBS_USER" ]]; then
        echo "ERROR: R library directory not found: $R_LIBS_USER" >&2
        exit 1
    fi

    if [[ -z "${BIOCONDUCTOR_CONFIG_FILE:-}" ]]; then
        echo "ERROR: Set bioconductor_config_file in params.yaml" >&2
        exit 1
    fi

    BIOC_CONFIG_PATH="${BIOCONDUCTOR_CONFIG_FILE#file://}"

    if [[ ! -s "$BIOC_CONFIG_PATH" ]]; then
        echo "ERROR: Bioconductor config not found: $BIOC_CONFIG_PATH" >&2
        exit 1
    fi


    # ========================================================
    # 2. DGE configuration
    # ========================================================

    export KRILL_DGE_DESIGN='!{params.dge_design ?: "~ condition"}'

    export KRILL_DGE_MIN_COUNT='!{params.dge_min_count != null ? params.dge_min_count : 10}'

    DGE_MIN_SAMPLES='!{params.dge_min_samples != null ? params.dge_min_samples : ""}'

    if [[ -n "$DGE_MIN_SAMPLES" ]]; then
        export KRILL_DGE_MIN_SAMPLES="$DGE_MIN_SAMPLES"
    else
        unset KRILL_DGE_MIN_SAMPLES
    fi

    echo "========================================"
    echo "Krill Renew - DGE / DESeq2"
    echo "Design: $KRILL_DGE_DESIGN"
    echo "Minimum count: $KRILL_DGE_MIN_COUNT"
    echo "Minimum samples: ${KRILL_DGE_MIN_SAMPLES:-group minimum}"
    echo "========================================"

    # ========================================================
    # 3. Validate inputs
    # ========================================================

    COUNTS="!{bambu_results}/counts_gene.txt"
    SAMPLESHEET="!{samplesheet}"
    SCRIPT="!{dge_script}"

    for required in \
        "$COUNTS" \
        "$SAMPLESHEET" \
        "$SCRIPT"
    do
        if [[ ! -s "$required" ]]; then
            echo "ERROR: Missing input: $required" >&2
            exit 1
        fi
    done

    # ========================================================
    # 4. Validate DESeq2
    # ========================================================

    Rscript --vanilla -e '
        stopifnot(
            requireNamespace("DESeq2", quietly = TRUE)
        )

        cat(
            "DESeq2 version:",
            as.character(packageVersion("DESeq2")),
            "\\n"
        )
    '

    # ========================================================
    # 5. Run DGE
    # ========================================================

    echo "===== RUNNING KRILL DGE ====="

    Rscript --vanilla "$SCRIPT" \
        "$COUNTS" \
        "$SAMPLESHEET" \
        dge_results

    # ========================================================
    # 6. Validate output files
    # ========================================================

    for output in \
        dge_results/dge_HR_vs_control.tsv \
        dge_results/normalized_gene_counts.tsv \
        dge_results/dge_sample_qc.tsv \
        dge_results/dge_input_qc.tsv \
        dge_results/dge_design_matrix.tsv \
        dge_results/deseq2_dds.rds \
        dge_results/R_session_info.txt
    do

        if [[ ! -s "$output" ]]; then
            echo "ERROR: Missing output: $output" >&2
            exit 1
        fi

    done

    echo "========================================"
    echo "Krill DGE completed successfully"
    echo "Design: $KRILL_DGE_DESIGN"
    echo "========================================"

    '''
}
