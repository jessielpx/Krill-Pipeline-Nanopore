/*
 * Krill Renew - ISOFORM_STRUCTURE_ALL
 *
 * Extracts and annotates exon-intron architecture, transcript lengths, and reference structural comparisons across all bambu-assembled isoforms (`extended_annotations.gtf`).
 *
 *  Input:
 *    - path bambu_results: Directory containing `extended_annotations.gtf`
 *    - path reference_gtf: Contig-matched reference GTF
 *    - path structure_script: Python transcript structure annotation script
 *
 *  Output (published to `08_isoform_structure_all/isoform_structure_results`):
 *    - isoform_structure_annotations.tsv: Per-transcript exon/intron & structural feature annotation table
 *    - isoform_structure_qc.tsv: Cohort transcript architecture QC
 */

process ISOFORM_STRUCTURE_ALL {

    tag "all_transcripts"

    cpus 2
    memory '16 GB'
    time '8h'

    publishDir "${params.outdir}/08_isoform_structure_all",
        mode: 'copy'

    input:
    path bambu_results
    path reference_gtf
    path structure_script

    output:
    path 'isoform_structure_results', emit: results

    shell:
    '''
    set -euo pipefail

    module --force purge
    module load StdEnv/2023
    module load python/3.11.5

    unset PYTHONHOME PYTHONPATH PYTHONUSERBASE
    export PYTHONNOUSERSITE=1

    hash -r

    BAMBU_GTF="!{bambu_results}/extended_annotations.gtf"
    REF_GTF="!{reference_gtf}"
    SCRIPT="!{structure_script}"

    for required in \
        "$BAMBU_GTF" \
        "$REF_GTF" \
        "$SCRIPT"
    do
        test -s "$required" || {
            echo "Missing input: $required" >&2
            exit 1
        }
    done

    python3 "$SCRIPT" \
        --bambu-gtf "$BAMBU_GTF" \
        --reference-gtf "$REF_GTF" \
        --outdir isoform_structure_results

    test -s \
        isoform_structure_results/isoform_structure_annotations.tsv

    test -s \
        isoform_structure_results/isoform_structure_qc.tsv

    echo "ISOFORM_STRUCTURE_ALL completed"
    '''
}
