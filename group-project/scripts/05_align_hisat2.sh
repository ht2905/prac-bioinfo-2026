#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "${SCRIPT_DIR}")"

SRR_FILE="${PROJECT_DIR}/srr-list.txt"
THREADS=8
SORT_THREADS=4
REF_DIR="${PROJECT_DIR}/ref"
GENOME_FA="${REF_DIR}/genomic.fna"
INDEX_DIR="${REF_DIR}/hisat2_idx"
INDEX_PREFIX="${INDEX_DIR}/ljn_n62"
TRIM_DIR="${PROJECT_DIR}/trimmed"
ALIGN_DIR="${PROJECT_DIR}/align"
LOG_DIR="${PROJECT_DIR}/logs"

mkdir -p "${INDEX_DIR}" "${ALIGN_DIR}" "${LOG_DIR}"
mapfile -t SRR_IDS < "${SRR_FILE}"

# Resolve ngs bin directory once so piped hisat2 | samtools do not launch two
# concurrent mamba processes that race on ~/.cache/mamba/proc
NGS_BIN="$(mamba run -n ngs printenv CONDA_PREFIX)/bin"
export PATH="${NGS_BIN}:${PATH}"

# Build the FM-index once from the L. johnsonii N6.2 reference genome (GCF_000498675.1)
if [[ ! -f "${INDEX_PREFIX}.1.ht2" ]]; then
    printf "\n=== Building HISAT2 index from %s ===\n" "${GENOME_FA}"
    hisat2-build \
        -p "${THREADS}" \
        "${GENOME_FA}" \
        "${INDEX_PREFIX}"
fi

total=${#SRR_IDS[@]}
i=0

for srr_id in "${SRR_IDS[@]}"; do
    printf "\n=== [%d/%d] Aligning %s ===\n" "$((++i))" "${total}" "${srr_id}"

    # Stream SAM directly into samtools sort to avoid multi-GB intermediate SAM files:
    #   --no-spliced-alignment : L. johnsonii N6.2 is prokaryotic (no introns), so disable
    #                            spliced alignment to prevent spurious splice junctions
    #   --summary-file         : save per-sample mapping rates without polluting SAM stdout
    hisat2 \
        -p "${THREADS}" \
        --no-spliced-alignment \
        --summary-file "${LOG_DIR}/${srr_id}_hisat2.log" \
        -x "${INDEX_PREFIX}" \
        -1 "${TRIM_DIR}/${srr_id}_1_paired.fastq.gz" \
        -2 "${TRIM_DIR}/${srr_id}_2_paired.fastq.gz" \
        | samtools sort \
            -@ "${SORT_THREADS}" \
            -o "${ALIGN_DIR}/${srr_id}.sorted.bam" \
            -

    # Create .bai index so IGV and downstream tools can seek directly to gene coordinates
    samtools index "${ALIGN_DIR}/${srr_id}.sorted.bam"
done

printf "\nHISAT2 index : %s.*.ht2\n" "${INDEX_PREFIX}"
printf "Sorted BAMs  : %s/\n" "${ALIGN_DIR}"
printf "Align logs   : %s/\n" "${LOG_DIR}"
