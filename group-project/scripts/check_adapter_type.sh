#!/usr/bin/env bash
set -euo pipefail

mamba run -n ngs fastp \
  -i group-project/fastq/SRR24376031_1.fastq \
  -I group-project/fastq/SRR24376031_2.fastq \
  --detect_adapter_for_pe \
  --reads_to_process 200000 \
  -j /dev/null -h /dev/null
