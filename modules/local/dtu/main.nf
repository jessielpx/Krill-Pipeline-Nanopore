/*
 * Krill Renew - DTU (Differential Transcript Usage Analysis via DRIMSeq)
 *
 * Tests for differential isoform usage (transcript proportion shifts between HR and control) using Bioconductor `DRIMSeq` on unique transcript-level read counts (`uniqueCounts_transcript.txt`).
 *
 * Input:
 *    - path bambu_results: Directory containing `uniqueCounts_transcript.txt`
 *    - path samplesheet: Cohort metadata file (CSV or TSV) containing at least `sample` and `condition` (`HR` / `control`)
 *    - path dtu_script: Driver R script (`run_dtu.R`)
 *
 *  Configurable Parameters (passed via `KRILL_DTU_*` environment variables):
 *    - params.dtu_mode: "pilot" (Batch17-compatible) or "cohort" (group-aware coverage filtering; default: "pilot")
 *    - params.dtu_design: GLM formula using `group` for condition (default: "~ group"; full cohort example: "~ run + subtype + group")
 *    - params.dtu_coverage_min: Minimum total gene count threshold (default: 10)
 *    - params.dtu_group_fraction: Fraction of samples per group meeting coverage in `cohort` mode (default: 0.25)
 *
 *  Output (published to `06_dtu/dtu_results`):
 *    - dtu_gene_results.tsv: Gene-level DTU likelihood-ratio test results
 *    - dtu_transcript_results.tsv: Transcript-level proportion & testing results
 *    - dtu_filtered_counts.tsv: Post-filtering unique transcript count matrix
 *    - dtu_gene_coverage_qc.tsv: Per-gene filtering & feature retention metrics
 *    - dtu_input_qc.tsv: Input cohort & filtering summary
 *    - dtu_design_matrix.tsv: Exact model matrix used by DRIMSeq
 *    - dtu_samples.tsv: Normalized metadata table passed to DRIMSeq
 *    - drimseq_fit.rds: Serialized `dmDSdata` / fitted DRIMSeq object
 *    - R_session_info.txt: Complete R/Bioconductor provenance
 */

process DTU {

    tag "cohort"

    cpus 4
    memory '32 GB'
    time '12h'

    publishDir "${params.outdir}/06_dtu",
        mode: 'copy'

    input:
    path bambu_results
    path samplesheet
    path dtu_script

    output:
    path 'dtu_results', emit: results

    shell:
    '''
    set -euo pipefail

    # ========================================================
    # 1. Load environment
    # ========================================================

    module --force purge

    module load StdEnv/2023
    module load r/4.6.1
    module load python/3.11.5

    unset PYTHONHOME PYTHONPATH
    hash -r

    export R_LIBS_USER="!{params.r_libs_user ?: ''}"

    export BIOCONDUCTOR_CONFIG_FILE="!{params.bioconductor_config_file ?: ''}"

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
    # 2. DTU configuration
    # ========================================================

    export KRILL_DTU_MODE='!{params.dtu_mode ?: "pilot"}'

    export KRILL_DTU_DESIGN='!{params.dtu_design ?: "~ group"}'

    export KRILL_DTU_COVERAGE_MIN='!{params.dtu_coverage_min != null ? params.dtu_coverage_min : 10}'

    export KRILL_DTU_GROUP_FRACTION='!{params.dtu_group_fraction != null ? params.dtu_group_fraction : 0.25}'

    export KRILL_DTU_CORES='!{task.cpus}'

    echo "========================================"
    echo "Krill Renew - DTU"
    echo "Mode: $KRILL_DTU_MODE"
    echo "Design: $KRILL_DTU_DESIGN"
    echo "Minimum gene coverage: $KRILL_DTU_COVERAGE_MIN"
    echo "Group fraction: $KRILL_DTU_GROUP_FRACTION"
    echo "========================================"

    if [[ "$KRILL_DTU_MODE" != "pilot" &&
          "$KRILL_DTU_MODE" != "cohort" ]]; then

        echo "ERROR: Invalid DTU mode" >&2
        exit 1
    fi

    # ========================================================
    # 3. Validate inputs
    # ========================================================

    COUNTS="!{bambu_results}/uniqueCounts_transcript.txt"
    SAMPLESHEET="!{samplesheet}"
    SCRIPT="!{dtu_script}"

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

    Rscript --vanilla -e '
        stopifnot(
            requireNamespace("DRIMSeq", quietly=TRUE),
            requireNamespace("BiocParallel", quietly=TRUE)
        )

        cat(
            "DRIMSeq version:",
            as.character(packageVersion("DRIMSeq")),
            "\\n"
        )
    '

    # ========================================================
    # 4. Prepare metadata
    #
    # Preserve ALL samplesheet columns.
    #
    # The original module only exported:
    #   sample, condition
    #
    # This version also retains:
    #   run, subtype, patient, etc.
    #
    # run_dtu.R uses selected covariates according
    # to KRILL_DTU_DESIGN.
    # ========================================================

    python3 - "$SAMPLESHEET" <<'PY'
import csv
import sys

source = sys.argv[1]

with open(source, newline="") as handle:
    first_line = handle.readline()

delimiter = chr(9) if chr(9) in first_line else ","

with open(source, newline="") as handle:
    reader = csv.DictReader(
        handle,
        delimiter=delimiter
    )

    columns = reader.fieldnames or []

    if not {"sample", "condition"}.issubset(columns):
        raise SystemExit(
            "ERROR: samplesheet must contain "
            "sample and condition"
        )

    rows = list(reader)

if not rows:
    raise SystemExit("ERROR: Empty samplesheet")

if any(None in row for row in rows):
    raise SystemExit(
        "ERROR: Samplesheet has more fields "
        "than its header"
    )

samples = []
conditions = []

for row in rows:
    sample = (row.get("sample") or "").strip()
    condition = (row.get("condition") or "").strip()

    if not sample:
        raise SystemExit("ERROR: Empty sample ID")

    if condition not in {"HR", "control"}:
        raise SystemExit(
            f"ERROR: Invalid condition: {condition}"
        )

    samples.append(sample)
    conditions.append(condition)

if len(samples) != len(set(samples)):
    raise SystemExit("ERROR: Duplicate sample IDs")

for condition in ("HR", "control"):
    if conditions.count(condition) < 2:
        raise SystemExit(
            "ERROR: At least two samples required "
            f"for {condition}"
        )

# Write TSV while preserving additional metadata.

with open("metadata.tsv", "w", newline="") as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=columns,
        delimiter=chr(9),
        extrasaction="ignore"
    )

    writer.writeheader()

    for row in rows:
        writer.writerow({
            column: (
                row.get(column) or ""
            ).strip()
            for column in columns
        })

print("===== DTU METADATA =====")
print("Samples:", len(samples))
print("HR:", conditions.count("HR"))
print("Control:", conditions.count("control"))
print("Columns:", ", ".join(columns))
print("Metadata written to metadata.tsv")
PY

    # ========================================================
    # 5. Run DRIMSeq
    # ========================================================

    mkdir -p dtu_results

    Rscript --vanilla "$SCRIPT" \
        "$COUNTS" \
        metadata.tsv \
        dtu_results

    # ========================================================
    # 6. Validate output files
    # ========================================================

    for output in \
        dtu_results/dtu_gene_results.tsv \
        dtu_results/dtu_transcript_results.tsv \
        dtu_results/dtu_filtered_counts.tsv \
        dtu_results/dtu_gene_coverage_qc.tsv \
        dtu_results/dtu_input_qc.tsv \
        dtu_results/dtu_design_matrix.tsv \
        dtu_results/dtu_samples.tsv \
        dtu_results/drimseq_fit.rds \
        dtu_results/R_session_info.txt
    do

        if [[ ! -s "$output" ]]; then
            echo "ERROR: Missing output: $output" >&2
            exit 1
        fi

    done

    echo "========================================"
    echo "Krill DTU completed successfully"
    echo "Mode: $KRILL_DTU_MODE"
    echo "Design: $KRILL_DTU_DESIGN"
    echo "========================================"

    '''
}
