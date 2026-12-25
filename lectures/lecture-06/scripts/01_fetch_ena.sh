#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
LECTURE_DIR="$(dirname "${SCRIPT_DIR}")"
DATA_DIR="${LECTURE_DIR}/data"
RESULTS_DIR="${LECTURE_DIR}/results"

SRR_FILE="${DATA_DIR}/srr-list.txt"
THREADS=8
FASTQ_DIR="${DATA_DIR}/fastq"
QC_DIR="${RESULTS_DIR}/qc"

mkdir -p "${FASTQ_DIR}" "${QC_DIR}"
mapfile -t SRR_IDS < "${SRR_FILE}"

total=${#SRR_IDS[@]}
i=0

for srr_id in "${SRR_IDS[@]}"; do
    [[ -z "${srr_id}" ]] && continue
    printf "\n=== [%d/%d] %s ===\n" "$((++i))" "${total}" "${srr_id}"

    curl -fsS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${srr_id}&result=read_run&fields=fastq_ftp" \
        | awk -F'\t' 'NR==2 { n = split($2, urls, ";"); for (k = 1; k <= n; k++) print "https://" urls[k] }' \
        | aria2c -x 8 -s 8 -c --summary-interval=0 -d "${FASTQ_DIR}" -i -
done

printf "\n=== Running FastQC (%d samples) ===\n" "${total}"
mamba run -n ngs fastqc \
    --threads "${THREADS}" \
    --outdir "${QC_DIR}" \
    "${FASTQ_DIR}"/*.fastq.gz
