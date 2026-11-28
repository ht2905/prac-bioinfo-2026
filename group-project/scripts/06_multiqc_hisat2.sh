#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "${SCRIPT_DIR}")"

LOG_DIR="${PROJECT_DIR}/logs"
MULTIQC_HISAT2_DIR="${PROJECT_DIR}/multiqc-hisat2"
REPORT_NAME="group-04_hisat2_multiqc_report"
REPORT_TITLE="BT338IU Group 04 — HISAT2 Alignment QC (PRJNA964723)"

mkdir -p "${MULTIQC_HISAT2_DIR}"

printf "\n=== Aggregating HISAT2 alignment summaries with MultiQC ===\n"

# MultiQC parses the --summary-file logs written by 05_align_hisat2.sh
# (logs/*_hisat2.log) to compare paired alignment rates across all 6 libraries.
#   --module bowtie2 --module hisat2 : HISAT2's default summary uses Bowtie 2 format
#                                      ("reads; of these:"), while MultiQC's hisat2
#                                      module expects --new-summary; enabling both
#                                      handles either format while ignoring other logs
#   --filename                       : pin clean output names instead of slugifying --title
#   --export                         : render static PNG/SVG/PDF plots alongside HTML
#   --force                          : overwrite on re-runs instead of numbering outputs
mamba run -n ngs multiqc \
    --module bowtie2 \
    --module hisat2 \
    --title "${REPORT_TITLE}" \
    --filename "${REPORT_NAME}.html" \
    --outdir "${MULTIQC_HISAT2_DIR}" \
    --export \
    --force \
    "${LOG_DIR}"/*_hisat2.log

printf "\nHTML report : %s/%s.html\n" "${MULTIQC_HISAT2_DIR}" "${REPORT_NAME}"
printf "Parsed data : %s/%s_data/\n" "${MULTIQC_HISAT2_DIR}" "${REPORT_NAME}"
printf "Static plots: %s/%s_plots/\n" "${MULTIQC_HISAT2_DIR}" "${REPORT_NAME}"
