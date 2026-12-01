/*
 * Krill Renew - Unified_QC
 *
 * Aggregates per-sample read QC (FASTCAT), alignment metrics (samtools flagstat), isoform quantification QC (bambu), and transcript structural classifications (SQANTI3) into unified cohort-level summary tables and a plain-text QC report.
 *
 *  Input:
 *    - path fastcat_stats_dirs, stageAs: 'fastcat/sample???/*': Per-sample `fastcat_stats` directories (staged into numbered subdirs to prevent filename collisions across up to 999 samples)
 *    - path alignment_flagstats, stageAs: 'alignment/*': Per-sample `${sample}.flagstat.txt` files
 *    - path bambu_results: Directory containing `bambu_sample_qc.tsv`
 *    - path sqanti3_results: Directory containing `bambu_sqanti3_classification.txt`
 *    - path qc_script: Python aggregation script
 *
 *  Output (published to `04_unified_qc`):
 *    - sample_qc_summary.tsv: Merged per-sample read/align/quant metrics
 *    - sqanti3_category_summary.tsv: Structural category breakdown (FSM/ISM/NIC/NNC)
 *    - qc_summary.txt: Human-readable cohort QC executive summary
 */

process UNIFIED_QC {

    tag "cohort"

    cpus 1
    memory '4 GB'
    time '1h'

    publishDir "${params.outdir}/04_unified_qc",
        mode: 'copy'

    input:
    // Each FASTCAT output directory has the same name.
    // Stage in separate subdirectories to avoid collisions.
    path fastcat_stats_dirs, stageAs: 'fastcat/sample???/*'

    // Flagstat filenames contain unique sample IDs.
    path alignment_flagstats, stageAs: 'alignment/*'

    path bambu_results
    path sqanti3_results
    path qc_script

    output:
    tuple path('sample_qc_summary.tsv'),
          path('sqanti3_category_summary.tsv'),
          path('qc_summary.txt'),
          emit: results

    shell:
    '''
    set -euo pipefail

    # Use the previously verified Python environment.
    PYTHON="!{params.sqanti_env ?: ''}/bin/python"

    if [[ "$PYTHON" == "/bin/python" ]]; then
        echo "ERROR: Configure sqanti_env in params.yaml" >&2
        exit 1
    fi

    unset PYTHONHOME PYTHONPATH PYTHONUSERBASE

    test -x "$PYTHON"
    test -s "!{qc_script}"
    test -s "!{bambu_results}/bambu_sample_qc.tsv"
    test -s "!{sqanti3_results}/bambu_sqanti3_classification.txt"

    echo "===== UNIFIED CORE QC ====="

    "$PYTHON" "!{qc_script}" \
        --fastcat fastcat \
        --alignment alignment \
        --bambu "!{bambu_results}" \
        --sqanti "!{sqanti3_results}" \
        --out .

    test -s sample_qc_summary.tsv
    test -s sqanti3_category_summary.tsv
    test -s qc_summary.txt

    echo "Unified Core QC completed."
    '''
}
