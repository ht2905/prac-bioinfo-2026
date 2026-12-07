# BT338IU: Practice in Bioinformatics (`prac-bioinfo-2026`)

Local, reproducible Python and R automation suite for **BT338IU – Practice in Bioinformatics** at International University – VNUHCM (School of Biotechnology; Instructor: Tran Minh Nhựt, PhD).

Designed to replace slow web-queue bottlenecks (UseGalaxy, PDB2PQR server, AlphaFold Server) and repetitive GUI clicking with fast, customizable local pipelines whose outputs match Dr. Nhựt's lecture slides and submission checklists 1:1.

---

## Repository Layout

```text
prac-bioinfo-2026/
├── AGENTS.md                                  # Workspace, scripting & report guidelines
├── pyproject.toml                             # uv Python dependencies & tooling
├── renv.lock                                  # Locked R / Bioconductor environment
├── docs/
│   ├── group-project_plain-english-report.md  # Group 04 RNA-seq report
│   ├── lecture-04_cachyos-setup.md            # CachyOS local setup guide
│   └── outdated/                              # Archived superseded guides
├── group-project/                             # Cross-lesson Group 04 RNA-seq project (PRJNA964723)
│   ├── srr-list.txt                           # SRA run accessions for Group 04
│   ├── scripts/                               # Sequential fetch, QC, trim & count shell scripts
│   ├── fastqc/, fastqc-trimmed/               # Pre- and post-trimming FastQC reports
│   ├── multiqc/, multiqc-trimmed/             # Aggregated MultiQC reports & plots
│   ├── counts/, logs/                         # featureCounts matrix & Trimmomatic/HISAT2 logs
│   └── fastq/, trimmed/, ref/, align/         # Heavy sequencing/alignment data (gitignored)
├── lectures/
│   └── lecture-01/                            # Slides, exercises, screenshots & lab reports
├── homework/
│   └── week-01/                               # Weekly homework guidelines, reports & figures
├── planning/
│   └── galaxy-rnaseq_master-guide.md          # Galaxy & local RNA-seq execution master guide
├── prelabs/                                   # Pre-lab preparation notes, figures & prompts
├── references/                                # Lab manuals, overview notes & dataset sheets
├── renv/                                      # R environment activation & library metadata
├── scripts/                                   # Utility shell scripts
└── tests/                                     # CLI contract & offline unit tests
```

---

## Tooling Matrix

| Lecture(s) | Manual Workflow | Local Accelerated CLI | Runtime Environment |
| :--- | :--- | :--- | :--- |
| **1** | Manual NCBI/UniProt/PubChem/PDB browsing | `uv run python3 src/db_miner.py` (+ `ncbi-fetch`) | `uv` + `$PATH` |
| **1** | Web BLAST + MEGA GUI | `uv run python3 src/phylo_pipeline.py` | `uv` + `ngs` (`mafft`, `FastTree`, `blast`) |
| **1–2** | UseGalaxy web queues (`FastQC → HISAT2 → HTSeq`) | `uv run python3 src/rnaseq_pipeline.py` | `uv` + `ngs` (`fastp`, `Salmon`/`STAR`/`HISAT2`, `featureCounts`) |
| **2, 5** | Manual RStudio `DESeq2` + commercial `Blast2GO` | `mamba run -n ngs Rscript src/dge_analysis.R` | `ngs` + `renv` (`DESeq2`, `GEOquery`, `clusterProfiler`) |
| **3** | PyMOL GUI + PDB2PQR web server | `uv run python3 src/structure_viz.py` | `uv` + `sbvs` (`pymol`, `pdb2pqr`, `apbs`) |
| **4A** | Windows PowerShell `mod10.7` (15 manual runs) | `uv run python3 src/homology_model.py` | `uv` + `sbvs` (`modeller`, `pymol`) |
| **4B** | `alphafoldserver.com` wait queues | `uv run python3 src/alphafold_client.py` | `uv` + `sbvs` (`pymol`) |

---

## Quickstart

```bash
# Run verification tests
uv run ruff check tests
uv run pytest tests/
```

See [galaxy-rnaseq_master-guide.md](planning/galaxy-rnaseq_master-guide.md) and [group-project_plain-english-report.md](docs/group-project_plain-english-report.md) for the RNA-seq execution guide and Group 04 report.
