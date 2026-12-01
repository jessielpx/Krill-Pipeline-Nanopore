/*
 * Krill Renew - FUNCTIONAL_CONSEQUENCES
 *
 * Integrates differential transcript usage (`06_dtu`), isoform fraction shifts (`07_isoform_usage`), and exon/CDS structure annotations (`08_isoform_structure_all`) to evaluate functional consequences of reciprocal isoform switches (CDS length shifts, UTR changes, coding-to-noncoding transitions, etc.).
 * 
 *  Input:
 *    - path usage_results: Directory containing `isoform_usage_supported.tsv`
 *    - path structure_results: Directory containing `isoform_structure_annotations.tsv`
 *    - path dtu_results: Directory containing `dtu_gene_results.tsv`
 *    - path samplesheet: Cohort metadata file (CSV or TSV)
 *    - path reference_gtf: Contig-matched reference GTF
 *    - path analysis_script: Python functional consequences script
 *
 *  Configurable Parameters:
 *    - params.functional_min_reads: Minimum read support per isoform (default: 3)
 *    - params.functional_min_supported_samples: Minimum supported samples floor (default: 2)
 *    - params.functional_group_fraction: Group sample support fraction (default: 0.25)
 *
 *  Output (published to `09_functional_consequences/functional_results`):
 *    - all_isoform_pairs.tsv: All evaluated switching isoform pairs
 *    - pair_qc_pass_pairs.tsv: High-confidence pairs passing support QC
 *    - functional_qc_summary.tsv: Cohort-level pair & consequence summary
 */

process FUNCTIONAL_CONSEQUENCES {

    tag "cohort"

    cpus 2
    memory '8 GB'
    time '4h'

    publishDir "${params.outdir}/09_functional_consequences",
        mode: 'copy'

    input:
    path usage_results
    path structure_results
    path dtu_results
    path samplesheet
    path reference_gtf
    path analysis_script

    output:
    path 'functional_results', emit: results

    shell:
    '''
    set -euo pipefail

    module --force purge
    module load StdEnv/2023
    module load python/3.11.5

    unset PYTHONHOME PYTHONPATH PYTHONUSERBASE
    export PYTHONNOUSERSITE=1

    hash -r

    USAGE="!{usage_results}/isoform_usage_supported.tsv"
    STRUCTURE="!{structure_results}/isoform_structure_annotations.tsv"
    DTU="!{dtu_results}/dtu_gene_results.tsv"
    SAMPLESHEET="!{samplesheet}"
    REFERENCE="!{reference_gtf}"
    SCRIPT="!{analysis_script}"

    for required in \
        "$USAGE" \
        "$STRUCTURE" \
        "$DTU" \
        "$SAMPLESHEET" \
        "$REFERENCE" \
        "$SCRIPT"
    do
        test -s "$required" || {
            echo "ERROR: Missing input: $required" >&2
            exit 1
        }
    done

    echo "===== KRILL FUNCTIONAL CONSEQUENCES ====="

    python3 "$SCRIPT" \
        --samplesheet "$SAMPLESHEET" \
        --usage "$USAGE" \
        --structure "$STRUCTURE" \
        --dtu "$DTU" \
        --reference-gtf "$REFERENCE" \
        --outdir functional_results \
        --min-reads !{params.functional_min_reads != null ? params.functional_min_reads : 3} \
        --min-supported-samples !{params.functional_min_supported_samples != null ? params.functional_min_supported_samples : 2} \
        --group-fraction !{params.functional_group_fraction != null ? params.functional_group_fraction : 0.25}

    test -s functional_results/all_isoform_pairs.tsv

    test -s functional_results/pair_qc_pass_pairs.tsv

    test -s functional_results/functional_qc_summary.tsv

    echo "===== FUNCTIONAL QC ====="

    cat functional_results/functional_qc_summary.tsv

    echo "Krill FUNCTIONAL_CONSEQUENCES completed."
    '''
}
