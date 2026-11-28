#!/usr/bin/env bash
set -euo pipefail

# End-to-end RNA-seq pipeline for BT338IU Group 04 (PRJNA964723: L. johnsonii N6.2).
# Chains stages 01 through 08 in strict execution order.

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

printf "\n========== [Stage 1/8] Fetching raw SRA reads & running FastQC ==========\n"
"${SCRIPT_DIR}/01_fetch_sra.sh"

printf "\n========== [Stage 2/8] Aggregating raw FastQC with MultiQC ==========\n"
"${SCRIPT_DIR}/02_multiqc_raw.sh"

printf "\n========== [Stage 3/8] Trimming paired-end reads with Trimmomatic ==========\n"
"${SCRIPT_DIR}/03_trim_reads.sh"

printf "\n========== [Stage 4/8] Running post-trimming FastQC & MultiQC ==========\n"
"${SCRIPT_DIR}/04_qc_trimmed.sh"

printf "\n========== [Stage 5/8] Aligning reads with HISAT2 & sorting BAMs ==========\n"
"${SCRIPT_DIR}/05_align_hisat2.sh"

printf "\n========== [Stage 6/8] Aggregating HISAT2 logs with MultiQC ==========\n"
"${SCRIPT_DIR}/06_multiqc_hisat2.sh"

printf "\n========== [Stage 7/8] Counting gene fragments with featureCounts ==========\n"
"${SCRIPT_DIR}/07_count_features.sh"

printf "\n========== [Stage 8/8] Running DESeq2 differential expression ==========\n"
# --no-init-file prevents repo .Rprofile/renv from shadowing the ngs R library
mamba run -n ngs Rscript --no-init-file "${SCRIPT_DIR}/08_deseq2_dge.R"

printf "\n========== Pipeline complete (Stages 1-8) ==========\n"
