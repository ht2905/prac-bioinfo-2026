# BT338IU: Practice in Bioinformatics (`prac-bioinfo-2026`)

Coursework, laboratory guides, and reproducible local RNA-seq workflows for **BT338IU – Practice in Bioinformatics** at International University – VNUHCM (School of Biotechnology; Instructor: Tran Minh Nhựt, PhD).

---

## Repository Layout

```text
prac-bioinfo-2026/
├── AGENTS.md                        # Workspace, scripting & report guidelines
├── pyproject.toml                   # uv Python dependencies & tooling
├── renv.lock                        # Locked R / Bioconductor environment
├── references/                      # Course-wide references (lab manual, dataset sheet)
│   ├── group-datasets.xlsx
│   ├── lab-manual.pdf
│   └── lab-manual_overview.md
├── lectures/                        # Lecture slides, guides, exercises & lab work
│   ├── lecture-01/                  # Slides, Exercise 1 review, report & screenshots
│   ├── lecture-02-03/               # Combined Lecture 2 & 3 slides & PyMOL scripts
│   ├── lecture-04/                  # Slides, prep PDF & CachyOS local setup guide
│   ├── lecture-05/                  # Lecture 5 slides
│   └── lecture-06/                  # E. coli MMC vs. water case study (PRJNA910221)
│       ├── report/                  # Quarto sources, _extensions, screenshots & out/ PDFs
│       ├── results/                 # qc/, align/, counts/, deseq2/, figures/, structures/
│       ├── scripts/                 # Fetch, DESeq2 summary & figure scripts
│       ├── audits/                  # Dated pipeline & report audits
│       └── data/                    # SRR lists + gitignored fastq/, trimmed/, ref/, af3_raw/
├── prelabs/                         # Pre-lab notes, figures & assignment prompts
├── final-exam/                      # Final exam questions & answers (2026-12-30)
├── final-exam-prep/                 # Final exam preparation materials & dry-run outputs
├── group-project/                   # Cross-lesson Group 04 RNA-seq project (PRJNA964723)
│   ├── docs/                        # Guides, plans, pipeline figures & reports/
│   │   └── reports/                 # Lab report 1 PDF & Week 1 QC report/figures
│   ├── report-02/                   # Report 2 BLAST, GO, PyMOL & compact AF3 outputs
│   ├── scripts/                     # Sequential fetch, QC, trim, align, count & DESeq2 scripts
│   ├── workflows/                   # Exported Galaxy workflow (.ga)
│   ├── fastqc/, fastqc-trimmed/     # Pre- and post-trimming FastQC reports
│   ├── multiqc/, multiqc-trimmed/, multiqc-hisat2/
│   ├── counts/, dge/, logs/         # featureCounts matrix, DESeq2 results & logs
│   └── fastq/, trimmed/, ref/, align/  # Heavy sequencing/alignment data (gitignored)
├── renv/                            # R environment activation & library metadata
└── scripts/                         # Utility scripts (remove_blast2go.sh)
```

---

## Environments

- **Python (`uv`):** `uv run python3 <script>.py`
- **NGS & Phylogeny (`mamba` `ngs`):** `fastqc`, `fastp`, `trimmomatic`, `hisat2`, `star`, `salmon`, `samtools`, `bcftools`, `subread` (`featureCounts`), `htseq`, `multiqc`, `sra-tools`, `mafft`, `fasttree`, `blast`
- **R / Bioconductor (`mamba` `ngs` + `renv`):** `DESeq2`, `edgeR`, `GEOquery`, `clusterProfiler`, `enrichplot`, `ggtree`, `ape`
- **Structural Bioinformatics (`mamba` `sbvs`):** `pymol-open-source`, `pdb2pqr`, `apbs`, `modeller`, `biopython`

---

## Key Links

- [galaxy-rnaseq_master-guide.md](group-project/docs/galaxy-rnaseq_master-guide.md) — Galaxy & local RNA-seq execution guide
- [plain-english-report.md](group-project/docs/plain-english-report.md) — Group 04 pipeline summary report
- [lab-report-01_group-04.pdf](group-project/docs/reports/lab-report-01_group-04.pdf) — Group 04 Lab Report 1
- [group-04-qc.md](group-project/docs/reports/week-01-qc/group-04-qc.md) — Group 04 Week 1 FastQC report
- [workflow-guide.md](lectures/lecture-06/workflow-guide.md) — Lecture 06 E. coli MMC vs. water workflow guide
- [Case_Study_TranQuocHoang_BTBTWE24036.pdf](lectures/lecture-06/report/out/Case_Study_TranQuocHoang_BTBTWE24036.pdf) — Lecture 06 illustrated report PDF
- [lecture-06_report.pdf](lectures/lecture-06/report/out/lecture-06_report.pdf) — Lecture 06 concise report PDF

> Script-generated figures write to `figures/generated/` and intermediate/compiled build outputs write to `build/` (both gitignored via `**/figures/generated/` and `**/build/`). Final submitted PDFs in `lectures/lecture-06/report/out/`, slow PyMOL renders, static inputs, and raw data stay tracked.
