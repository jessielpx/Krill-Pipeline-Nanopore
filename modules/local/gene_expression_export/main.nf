/*
 * Krill Renew - Gene Expression Export
 *
 * Converts cohort-level bambu gene and transcript count matrices into analysis-ready Ensembl ID (`ENSG`) and Gene Symbol tables (both raw counts and transcript-derived gene TPMs), alongside an ID mapping table and export QC summary.
 *
 *  Input:
 *    - path bambu_results: Directory containing `counts_gene.txt`, `counts_transcript.txt`, and `extended_annotations.gtf`
 *    - path reference_gtf: Contig-matched reference GTF for ENSG -> Symbol mapping
 *    - path export_script: Python formatting & TPM calculation script
 *
 *  Output (published to `02_gene_expression/gene_expression_results`):
 *    - gene_counts_ENSG.tsv: Raw gene count matrix indexed by Ensembl ID
 *    - gene_counts_symbols.tsv: Raw gene count matrix indexed by Gene Symbol
 *    - gene_TPM_ENSG.tsv: Transcript-derived gene TPM matrix (Ensembl ID)
 *    - gene_TPM_symbols.tsv: Transcript-derived gene TPM matrix (Gene Symbol)
 *    - gene_id_mapping.tsv: ENSG-to-Gene-Symbol lookup & biotype table
 *    - export_qc_summary.tsv: Summary of mapped IDs, novel genes, & matrix dims
 */

process GENE_EXPRESSION_EXPORT {

    tag "cohort"

    cpus 2
    memory '16 GB'
    time '4h'

    publishDir "${params.outdir}/02_gene_expression",
        mode: 'copy'

    input:
    path bambu_results
    path reference_gtf
    path export_script

    output:
    path "gene_expression_results", emit: results

    shell:
    '''
    set -euo pipefail

    module --force purge
    module load StdEnv/2023
    module load python/3.11.5

    unset PYTHONHOME PYTHONPATH PYTHONUSERBASE
    export PYTHONNOUSERSITE=1

    echo "===== GENE EXPRESSION EXPORT ====="

    python3 --version

    test -s "!{bambu_results}/counts_gene.txt"
    test -s "!{bambu_results}/counts_transcript.txt"
    test -s "!{bambu_results}/extended_annotations.gtf"
    test -s "!{reference_gtf}"
    test -s "!{export_script}"

    python3 "!{export_script}" \
        "!{bambu_results}" \
        "!{reference_gtf}" \
        gene_expression_results

    echo "===== VALIDATE EXPORT ====="

    for filename in \
        gene_counts_ENSG.tsv \
        gene_counts_symbols.tsv \
        gene_TPM_ENSG.tsv \
        gene_TPM_symbols.tsv \
        gene_id_mapping.tsv \
        export_qc_summary.tsv
    do
        test -s "gene_expression_results/$filename"
    done

    echo "GENE_EXPRESSION_EXPORT completed."
    '''
}
