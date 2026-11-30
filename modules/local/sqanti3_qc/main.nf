/*
 * ============================================================================
 *  PROCESS: SQANTI3_QC (Long-Read Transcript Structural Classification & ORF)
 * ============================================================================
 *  Pipeline    : Krill Renew (Nanopore cDNA RNA-seq)
 *  Description : Classifies bambu-assembled isoforms against reference gene
 *                annotations into structural categories (FSM, ISM, NIC, NNC,
 *                etc.), evaluates splice junctions, predicts ORFs via TD2, and
 *                generates an interactive HTML QC report.
 *  Environment : Native execution on Rorqual HPC using a dedicated micromamba
 *                environment (`params.sqanti_env`) and SQANTI3 v6.0.2 source
 *                (`params.sqanti_dir`) — no containers required.
 *
 *  Input:
 *    - path bambu_results   : Directory containing `extended_annotations.gtf`
 *                             and `counts_transcript.txt`
 *    - path reference_gtf   : Contig-matched reference GTF
 *    - path reference_fasta : Reference genome FASTA
 *
 *  Output (published to `03_sqanti3/sqanti3_results`):
 *    - bambu_sqanti3_classification.txt : Per-isoform structural & ORF table
 *    - bambu_sqanti3_junctions.txt      : Splice junction canonicality & QC
 *    - bambu_sqanti3_corrected.gtf/.faa : Corrected isoforms & predicted ORFs
 *    - bambu_sqanti3_*report*.html      : Interactive cohort QC summary report
 *
 *  Notes / Caveats:
 *    - Explicitly scrubs external `PYTHONPATH`/`R_LIBS_USER` and prepends
 *      `$SQANTI_ENV/lib` to `LD_LIBRARY_PATH` so SciPy and TD2 resolve the
 *      micromamba C++ runtime (`libstdc++.so.6`) rather than system libraries.
 *    - Strips column 2 (`GENEID`) and renames column 1 to `ID` in bambu's
 *      `counts_transcript.txt` to match SQANTI3's `--expression` matrix format.
 *    - Uses `--chunks 1` to avoid multi-chunk merge overhead within 64 GB RAM,
 *      and `--report html` to avoid headless R PDF font rendering failures.
 * ============================================================================
 */

process SQANTI3_QC {

    tag "cohort"

    cpus 8
    memory '64 GB'
    time '48h'

    publishDir "${params.outdir}/03_sqanti3",
        mode: 'copy'

    input:
    path bambu_results
    path reference_gtf
    path reference_fasta

    output:
    path "sqanti3_results", emit: results

    shell:
    '''
    set -euo pipefail

    # ==========================================
    # 1. SQANTI3 installation
    # ==========================================

    SQANTI_DIR="!{params.sqanti_dir ?: ''}"
    SQANTI_ENV="!{params.sqanti_env ?: ''}"

    if [[ -z "$SQANTI_DIR" || -z "$SQANTI_ENV" ]]; then
        echo "ERROR: Configure sqanti_dir and sqanti_env" >&2
        exit 1
    fi

    # ==========================================
    # 2. Clean Python and R environment
    # ==========================================

    unset PYTHONHOME PYTHONPATH PYTHONUSERBASE
    unset R_LIBS_USER R_HOME

    export PATH="$SQANTI_ENV/bin:$PATH"
    export PYTHONNOUSERSITE=1

    # Prefer micromamba C++ runtime over system /lib64/libstdc++.so.6.
    # Required for scipy.optimize._highs_wrapper and TD2 ORF prediction.
    export LD_LIBRARY_PATH="$SQANTI_ENV/lib:${LD_LIBRARY_PATH:-}"

    # ==========================================
    # 3. Validate inputs and software
    # ==========================================

    test -s "$SQANTI_DIR/sqanti3_qc.py"
    test -x "$SQANTI_ENV/bin/python"
    test -e "$SQANTI_ENV/lib/libstdc++.so.6"

    test -s "bambu_results/extended_annotations.gtf"
    test -s "bambu_results/counts_transcript.txt"
    test -s "!{reference_gtf}"
    test -s "!{reference_fasta}"

    echo "===== SQANTI3 ENVIRONMENT ====="

    "$SQANTI_ENV/bin/python" \
        "$SQANTI_DIR/sqanti3_qc.py" \
        --version

    echo "===== SCIPY DEPENDENCY CHECK ====="

    "$SQANTI_ENV/bin/python" -c \
        'from scipy import stats, optimize; print("SciPy dependencies OK")'

    # ==========================================
    # 4. Prepare expression matrix & run SQANTI3
    # ==========================================

    echo "===== PREPARING BAMBU EXPRESSION MATRIX ====="

    # SQANTI3 requires col 1 header to be "ID" followed strictly by sample
    # expression columns (strip Bambu's GENEID column 2).
    awk 'BEGIN {FS=OFS="\t"} {
        if (NR == 1) {
            if ($2 != "GENEID") {
                print "ERROR: Expected GENEID in column 2, got: " $2 > "/dev/stderr"
                exit 1
            }
            $1 = "ID"
        }
        printf "%s", $1
        for (i = 3; i <= NF; i++) {
            printf "\t%s", $i
        }
        printf "\n"
    }' bambu_results/counts_transcript.txt > sqanti_expression.tsv

    test -s sqanti_expression.tsv

    echo "===== SQANTI3 QC + ORF ====="

    mkdir -p sqanti3_results

    "$SQANTI_ENV/bin/python" \
        "$SQANTI_DIR/sqanti3_qc.py" \
        --isoforms bambu_results/extended_annotations.gtf \
        --refGTF "!{reference_gtf}" \
        --refFasta "!{reference_fasta}" \
        --expression sqanti_expression.tsv \
        --include_ORF \
        --output bambu_sqanti3 \
        --dir sqanti3_results \
        --cpus !{task.cpus} \
        --chunks 1 \
        --report html

    # ==========================================
    # 5. Validate essential outputs
    # ==========================================

    echo "===== VALIDATING OUTPUTS ====="

    # Structural classification
    test -s sqanti3_results/bambu_sqanti3_classification.txt
    test -s sqanti3_results/bambu_sqanti3_junctions.txt

    # TD2 ORF prediction
    test -s sqanti3_results/bambu_sqanti3_corrected.faa

    # HTML QC report
    find sqanti3_results \
        -maxdepth 1 \
        -type f \
        -name '*report*.html' \
        -size +0c \
        | grep -q .

    echo "SQANTI3 structural classification completed."
    echo "SQANTI3 ORF protein FASTA validated."
    echo "SQANTI3 HTML report validated."
    echo "===== SQANTI3 QC COMPLETED ====="
    '''
}
