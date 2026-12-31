# Audit: Final Exam PDF Requirements vs. Completed Galaxy Run (`final-exam-prep/`)

**Date:** 2026-12-30  
**Sources compared:**
- Exam PDF: [2026-12-30_final-exam-questions.pdf](2026-12-30_final-exam-questions.pdf)
- Completed Galaxy screenshots & outputs: [final-exam-prep/screenshots/](../final-exam-prep/screenshots/), [final-exam-prep/results/](../final-exam-prep/results/), [workflow-guide.md](../final-exam-prep/workflow-guide.md)
- Prep report & exam draft: [final-exam_report.qmd](../final-exam-prep/report/final-exam_report.qmd), [2026-12-30_final-exam-answers.md](2026-12-30_final-exam-answers.md)

---

## Summary Table

| # | Severity | Exam Section | Requirement in PDF | What the Galaxy Run / Prep Did | Impact |
| :-: | :--- | :--- | :--- | :--- | :--- |
| 1 | **[Blocker \| High]** | Part 2, 2(b) | `featureCounts` filter: **`"CDS"`** | **`gene`** (`4,651` features vs. `4,340` `CDS`) | **4 of Top 20 UP genes are tRNAs** (`glnV`, `glnU`, `thrT`, `hisR`); re-running with `CDS` changes total tested genes, DEG counts, and Top 20 UP ranking |
| 2 | **[Blocker \| High]** | Part 2, 1(b) | `NCBI Datasets Genomes`: **`Decompress FASTA` = `Yes`** | **`Decompress FASTA` = `No`** (downloaded `fasta.gz`) | Direct parameter mismatch; also contradicts `2026-12-30_final-exam-answers.md`, which says decompression was enabled |
| 3 | **[Blocker \| Medium]** | Part 2, 4(b) | Extract gene sequence and run **ORF finder** to get amino acid sequence | Fetched canonical protein sequences directly from **UniProtKB/Swiss-Prot** (`P0ACH5`, `P17854`) | Missing required ORF Finder step/evidence |
| 4 | **[Blocker \| Medium]** | Part 2, 3(a)–(b) | **Top 20** UP & **Top 20** DOWN with **gene product description** column | Galaxy `Annotate DESeq2/DEXSeq` only added `gene_biotype, gene`; prep report shows **Top 10** with no description | Fixed to Top 20 + descriptions in `2026-12-30_final-exam-answers.md`, still based on `gene` counts |
| 5 | **[Risk \| Medium]** | Part 2, 2(d) | Threshold: **`|log2FC| ≥ 1 or < -1`** | `Filter1` used strict **`c3 > 1`** and **`c3 < -1`** | **0 genes** sit at exact `|log2FC| == 1.0`, so counts are unchanged (`1,003` up / `724` down / `1,727` total) |
| 6 | **[Risk \| Medium]** | Part 2, 5 | Hydrophobicity scale (*"for example Kyte–Doolittle"*) | Used **Eisenberg (1984)** scale (`color_h.py`) | Valid as an example scale; must be labeled clearly |
| 7 | **[Risk \| Medium]** | Part 2, 5 | **Three separate figures** per protein in PyMOL | One combined 3-panel composite figure per protein | Same content, but splitting/explicitly labeling Panels A/B/C avoids strict rubric issues |
| 8 | **[Risk \| Low]** | Part 2, 1–2 | Include **software versions** for every task | `answers.md` omits Galaxy versions for `fasterq-dump`, `NCBI Datasets Genomes`, `FastQC`, `Annotate`, `Filter`, `Sort`, `Volcano Plot`, and `+galaxy8` on `MultiQC` | Easy fix using verified versions from screenshots below |
| 9 | **[Risk \| Low]** | Part 2, 1(c) | Report read count, read length, mean quality in one table | Combined raw + trimmed **read pairs** in one table | Clarify column header (`Read Pairs` vs. total individual reads) |
| 10 | **[Risk \| Low]** | Submission | One PDF named **`StudentID_FullName_Class (Thur or Sat).pdf`** | Prep PDF named `Final_Exam_TranQuocHoang_BTBTWE24036.pdf` | Rename before submitting (add class `Thur` or `Sat`) |

---

## Detailed Findings

### Blockers

#### 1. `[Blocker | High]` `featureCounts` used `gene` instead of `CDS` — Part 2, Task 2(b)
- **Exam PDF (p. 2):** `Generate a gene-level count matrix for all six samples using “CDS” as feature to be filter. (Featurecounts)`
- **Galaxy run evidence:** [step-5a_featurecounts-params-01.png](../final-exam-prep/screenshots/step-5a_featurecounts-params-01.png) shows `GFF feature type filter = gene` (and [step-7a_annotate-deseq2-params-01.png](../final-exam-prep/screenshots/step-7a_annotate-deseq2-params-01.png) also uses `gene`).
- **Verified downstream impact** (checked directly against [deseq2_annotated.tsv](../final-exam-prep/results/deseq2/deseq2_annotated.tsv)):
  - Current run (`gene`): **4,651** total features (`4,599` tested, `1,003` up, `724` down, `1,727` total DEGs).
  - Switching to `CDS` (`4,340` features per [workflow-guide.md](../final-exam-prep/workflow-guide.md)) excludes `tRNA`, `rRNA`, `ncRNA`, `pseudogene`, and `other` (`ssrA`).
  - **4 of the current Top 20 UP-regulated genes are tRNAs** and will drop out under `CDS`:
    - Rank #3: `b0665` (*glnV*, `tRNA`)
    - Rank #6: `b0670` (*glnU*, `tRNA`)
    - Rank #19: `b3979` (*thrT*, `tRNA`)
    - Rank #20: `b3797` (*hisR*, `tRNA`)
  - All Top 20 DOWN-regulated genes are `protein_coding` (`20/20`).
  - Both AlphaFold 3 targets (`marA`/`b1531` and `cysH`/`b2762`) are `protein_coding` and remain eligible.
- **Fix:** Either re-run `featureCounts` → `DESeq2` → `Annotate DESeq2/DEXSeq` → `Filter` → `Sort` → `Volcano Plot` using **`CDS`** (and verify that `gene_id` / `gene` attributes exist on `CDS` rows in `genomic.gtf`), **or** explicitly acknowledge the `gene` vs. `CDS` discrepancy if keeping the existing run.

#### 2. `[Blocker | High]` `NCBI Datasets Genomes` left `Decompress FASTA` = `No` — Part 2, Task 1(b)
- **Exam PDF (p. 2):** `Remember to check “Decompress FASTA” to yes`
- **Galaxy run evidence:** [step-0b_ncbi-datasets-mg1655-02.png](../final-exam-prep/screenshots/step-0b_ncbi-datasets-mg1655-02.png) shows `Decompress FASTA` toggled to **`No`**, producing dataset `6` as a `fasta.gz` list (later converted/decompressed to hidden dataset `9` for `HISAT2`).
- **Doc mismatch:** [2026-12-30_final-exam-answers.md](2026-12-30_final-exam-answers.md) (Part 2, Task 1) states *"with FASTA decompression enabled"*, which contradicts the screenshot.
- **Fix:** If re-running in Galaxy, toggle **`Decompress FASTA` = `Yes`**. Otherwise, correct the sentence in `2026-12-30_final-exam-answers.md` so it accurately reflects what was run (or replace the screenshot after re-running).

#### 3. `[Blocker | Medium]` Protein sequences fetched from UniProt instead of using ORF Finder — Part 2, Task 4(b)
- **Exam PDF (p. 3):** `Extract the sequence of ONE up-regulated gene and ONE down-regulated gene and use the ORF finder to obtain amino acid sequence.`
- **Galaxy/prep evidence:** [step-8_uniprot-mara-p0ach5-function.png](../final-exam-prep/screenshots/step-8_uniprot-mara-p0ach5-function.png), [step-8_uniprot-cysh-p17854-function.png](../final-exam-prep/screenshots/step-8_uniprot-cysh-p17854-function.png), and [final-exam_report.qmd](../final-exam-prep/report/final-exam_report.qmd) show sequences were retrieved directly from UniProtKB/Swiss-Prot (`P0ACH5`, 127 aa; `P17854`, 244 aa).
- **Fix:** Extract the nucleotide sequences for `b1531` (*marA*) and `b2762` (*cysH*) from `GCF_000005845.2`, run NCBI ORF Finder, verify they yield the exact same 127 aa / 244 aa ORFs, and include the ORF Finder output/screenshot.

#### 4. `[Blocker | Medium]` Top 10 vs. Top 20 and missing gene product descriptions in prep outputs — Part 2, Task 3(a)–(b)
- **Exam PDF (p. 3):** List **top 20 UP** and **top 20 DOWN** ranked by `padj`, with columns: `gene ID`, `gene name or symbol`, `log₂ fold change`, `adjusted p-value`, and `short description of the gene product`.
- **Galaxy/prep evidence:**
  - [step-7a_annotate-deseq2-params-01.png](../final-exam-prep/screenshots/step-7a_annotate-deseq2-params-01.png) appended `gene_biotype, gene` only (no product description).
  - [final-exam_report.qmd](../final-exam-prep/report/final-exam_report.qmd) shows only **Top 10** tables without product descriptions.
- **Status:** Already expanded to **Top 20** with descriptions in [2026-12-30_final-exam-answers.md](2026-12-30_final-exam-answers.md), **but** needs updating if `featureCounts` is re-run with `CDS`.

---

### Risks & Documentation Gaps

#### 5. `[Risk | Medium]` Strict vs. inclusive `|log2FC|` cutoff — Part 2, Task 2(d)
- **Exam PDF (p. 3):** `adjusted p-value < 0.05 and |log₂ fold change| ≥ 1 or < -1`
- **Galaxy run evidence:** [step-7b_filter-degs-up.png](../final-exam-prep/screenshots/step-7b_filter-degs-up.png) uses `c7 < 0.05 and c3 > 1`; [step-7b_filter-degs-down.png](../final-exam-prep/screenshots/step-7b_filter-degs-down.png) uses `c7 < 0.05 and c3 < -1`.
- **Verified impact:** Checking [deseq2_annotated.tsv](../final-exam-prep/results/deseq2/deseq2_annotated.tsv) shows **0 genes** with exact `|log2FC| == 1.0`. Counts are identical (`1,003` up, `724` down, `1,727` total).
- **Fix:** State `> 1` / `< -1` (or `>= 1` / `< -1`) consistently and note that zero genes fall exactly on `1.0`.

#### 6. `[Risk | Medium]` Hydrophobicity scale differs from exam example — Part 2, Task 5
- **Exam PDF (p. 3):** `molecular surface coloured by a hydrophobicity scale (for example Kyte–Doolittle).`
- **Prep evidence:** [fig_mara_p0ach5_3views.png](../final-exam-prep/results/figures/fig_mara_p0ach5_3views.png) and [fig_cysh_p17854_3views.png](../final-exam-prep/results/figures/fig_cysh_p17854_3views.png) use the **Eisenberg (1984)** scale (`color_h.py`).
- **Fix:** Acceptable because the PDF writes *"for example"*; keep the Eisenberg (1984) label and colorbar visible.

#### 7. `[Risk | Medium]` Combined 3-panel PyMOL figures vs. three separate figures — Part 2, Task 5
- **Exam PDF (p. 3):** `For EACH of the two proteins, produce three figures using PyMOL`
- **Prep evidence:** Rendered as 1 composite image (Panels A, B, C) per protein.
- **Fix:** Either insert the three individual PNGs per protein (`pymol_raw/`) or explicitly caption Panels A, B, and C as the three required views.

#### 8. `[Risk | Low]` Incomplete Galaxy tool versions in `2026-12-30_final-exam-answers.md`
Exact versions verified directly from the Galaxy screenshots (server was **`usegalaxy.org`**, per `/corral4/main/objects/...` in the history preview — note [workflow-guide.md](../final-exam-prep/workflow-guide.md) recommends `usegalaxy.eu`):

| Tool | Verified Galaxy Version | Screenshot Source |
| :--- | :--- | :--- |
| `fasterq-dump` | `3.1.1+galaxy2` | [step-0a_fasterq-dump-srr-list.png](../final-exam-prep/screenshots/step-0a_fasterq-dump-srr-list.png) |
| `NCBI Datasets Genomes` | `18.42.0+galaxy0` | [step-0b_ncbi-datasets-mg1655-01.png](../final-exam-prep/screenshots/step-0b_ncbi-datasets-mg1655-01.png) |
| `FastQC` | `0.74+galaxy1` | [step-1b_fastqc-raw-params.png](../final-exam-prep/screenshots/step-1b_fastqc-raw-params.png) |
| `MultiQC` | `1.35+galaxy8` | [step-1c_multiqc-raw-params-01.png](../final-exam-prep/screenshots/step-1c_multiqc-raw-params-01.png) |
| `Trimmomatic` | `0.42+galaxy1` | [step-2_trimmomatic-params-01.png](../final-exam-prep/screenshots/step-2_trimmomatic-params-01.png) |
| `HISAT2` | `2.2.3+galaxy1` | [step-4a_hisat2-params-01.png](../final-exam-prep/screenshots/step-4a_hisat2-params-01.png) |
| `featureCounts` | `2.1.1+galaxy4` | [step-5a_featurecounts-params-01.png](../final-exam-prep/screenshots/step-5a_featurecounts-params-01.png) |
| `DESeq2` | `2.11.40.8+galaxy7` | [step-6b_deseq2-params-01.png](../final-exam-prep/screenshots/step-6b_deseq2-params-01.png) |
| `Annotate DESeq2/DEXSeq` | `1.1.0+galaxy1` | [step-7a_annotate-deseq2-params-01.png](../final-exam-prep/screenshots/step-7a_annotate-deseq2-params-01.png) |
| `Filter` (`Filter1`) | `1.1.1` | [step-7b_filter-deseq2-tested.png](../final-exam-prep/screenshots/step-7b_filter-deseq2-tested.png) |
| `Sort` | `9.12+galaxy0` | [step-7c_sort-degs-up-params-01.png](../final-exam-prep/screenshots/step-7c_sort-degs-up-params-01.png) |
| `Volcano Plot` | `4.0.5+galaxy0` | [step-7d_volcano-plot-params-02.png](../final-exam-prep/screenshots/step-7d_volcano-plot-params-02.png) |

#### 9. `[Risk | Low]` Read-count column wording — Part 2, Task 1(c)
- The prep/answers table reports **read pairs** (`6.29M–8.26M` raw pairs) alongside both raw and trimmed metrics in one table. That is clear and accurate; just keep `Read Pairs` labeled explicitly so it is not confused with total R1+R2 reads (`2×`).

#### 10. `[Risk | Low]` PDF submission filename & AI-check requirement — Page 1
- **Exam PDF (p. 1):** Submit **ONE PDF** named **`StudentID_FullName_Class (Thur or Sat).pdf`**.
- The prep build in `final-exam-prep/report/build/` is named `Final_Exam_TranQuocHoang_BTBTWE24036.pdf` (wrong field order and missing `Thur` or `Sat`).
- Also note the **≤ 30% AI-generated content (Turnitin)** limit on the exam cover sheet.

---

## Verify / Possibly Intentional (Confirmed Matches)

- **SRA accessions & groups:** `SRR22578513`, `SRR22578514`, `SRR22578515` (Water control) and `SRR22578533`, `SRR22578534`, `SRR22578536` (Ciprofloxacin) **match** the exam PDF.
- **Reference genome ID:** `GCF_000005845.2` (*E. coli* K-12 MG1655) **matches**.
- **Trimming & alignment tools:** `Trimmomatic` (`ILLUMINACLIP:TruSeq3-PE-2:2:30:10:8:true`, `LEADING:3`, `TRAILING:3`, `SLIDINGWINDOW:4:15`, `MINLEN:36`) and `HISAT2` (`Reverse (RF)`, spliced alignment disabled) **match**.
- **`DESeq2` contrast direction:** `cip` (level 1, treatment) vs. `water` (level 2, control) **matches** Task 2(c).
- **Required DE plots:** PCA (`rlog`) + sample distance heatmap + Galaxy `Volcano Plot` **match** Task 2(e).
- **AlphaFold 3 scores:** MarA (`pTM = 0.86`, mean pLDDT `91.40`) and CysH (`pTM = 0.95`, mean pLDDT `95.67`) **match** `summary_confidences_0.json` and AF3 UI screenshots.
- **PyMOL electrostatic potential:** `PDB2PQR` + `APBS` (pH 7.4, 0.15 M salt) with color scale and units (`−5` to `+5 k_B T/e`) **matches** Task 5.
- **Part 1 (Written test, Q1–Q4):** Not part of the Galaxy run; covered separately in [2026-12-30_final-exam-answers.md](2026-12-30_final-exam-answers.md).
