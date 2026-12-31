# Step-by-Step Fix Checklist for Unsolved Audit Issues

**Date:** 2026-12-30  
**Based on:** [2026-12-30_exam-vs-galaxy-audit.md](2026-12-30_exam-vs-galaxy-audit.md)  
**Target document:** [2026-12-30_final-exam-answer.docx](2026-12-30_final-exam-answer.docx) (export to PDF at the end)

---

## Already Resolved (Quick Swap Only)

- **Audit #2 — `Decompress FASTA = Yes` (`GCF_000005845.2`) [FIXED]:**  
  Verified screenshots are ready in `final-exam/screenshots/`:
  - [step-0b_ncbi-datasets-mg1655-01.png](screenshots/step-0b_ncbi-datasets-mg1655-01.png)
  - [step-0b_ncbi-datasets-mg1655-02.png](screenshots/step-0b_ncbi-datasets-mg1655-02.png)  
  **Action:** Replace the old Task 1(b) parameter screenshots in your `.docx` with these two.

- **Audit #1 (screenshots only) — `featureCounts` with `CDS` [HALF-FIXED]:**  
  The new `CDS` parameter screenshots are ready in [step-5a_featurecounts-params-01.png](screenshots/step-5a_featurecounts-params-01.png)–`03.png`, **but** your downstream numbers/tables/plots are still from the `gene` run. Follow **Fix 1** below.

---

## Fix 1 — Audit #1 `[Blocker | High]`: Downstream `CDS` vs. `gene` Consistency (Part 2, Tasks 2b–3b)

Pick **one** option so your screenshots, numbers, and Top 20 tables all match:

### Option A — Re-run downstream with `CDS` *(strictest match to exam PDF)*
1. In Galaxy (`usegalaxy.org`), wait for/locate the `featureCounts` (`CDS`) output collection (6 count files, ~`4,340` features instead of `4,651`).
2. Run **Filter collection** using `srr-cip.txt` (`Remove if identifiers are absent`) → `filtered` (`cip`: `SRR22578533`, `34`, `36`) and `discarded` (`water`: `SRR22578513`, `14`, `15`).
3. Run **DESeq2 (`2.11.40.8+galaxy7`)**: `condition` = `cip` (level 1, treatment) vs. `water` (level 2, control), `Files have header? = Yes`, `alpha_ma = 0.05`, output plots PDF + normalized counts.
4. Run **Annotate DESeq2/DEXSeq (`1.1.0+galaxy1`)**: `GFF feature type = CDS`, `GFF feature identifier = gene_id`, `GFF attributes to include = gene_biotype, gene` *(if `gene_biotype` is absent on `CDS` rows, use `gene` or `gene, product`)*.
5. Run **Filter (`1.1.1`)** three times (`Number of header lines to skip = 0`):
   - `c7 != 'NA'` → `deseq2_tested_cds`
   - `c7 < 0.05 and c3 >= 1` → `DEGs_up_cds`
   - `c7 < 0.05 and c3 <= -1` *(or `< -1`)* → `DEGs_down_cds`
6. Run **Sort (`9.12+galaxy0`)** twice (`c7` ascending, general numeric `-g`; tie-break `c3` descending for UP, ascending for DOWN).
7. Run **Volcano Plot (`4.0.5+galaxy0`)** on the annotated table (`FDR = c7`, `P value = c6`, `LogFC = c3`, `Labels = c13`, threshold `0.05` / `1.0`).
8. Replace the DEG counts, PCA plot, Volcano plot, and Top 20 UP/DOWN tables in your `.docx` (the 4 tRNAs `glnV`, `glnU`, `thrT`, `hisR` will disappear from Top 20 UP; `marA` and `cysH` stay eligible).

### Option B — Keep existing `gene` results *(fastest if short on time)*
1. Only swap in the new `featureCounts` screenshot if you actually re-run and report those numbers — **do not** show `CDS` in the screenshot while reporting `gene` counts (`4,651` / `4,599` / `1,727`) without explaining it.
2. Add a 2-sentence note under Task 2(b) stating that `gene` (`4,651` features) was used for the reported DEG counts so non-coding genes are retained, and noting that 4 of the Top 20 UP genes (`glnV`, `glnU`, `thrT`, `hisR`) are `tRNA`s rather than `CDS`.

---

## Fix 2 — Audit #3 `[Blocker | Medium]`: Add NCBI ORF Finder Step (Part 2, Task 4b)

1. Retrieve the nucleotide coding/gene sequences for your two chosen genes from `GCF_000005845.2` (*E. coli* K-12 MG1655):
   - **Up-regulated:** `marA` (`b1531`, expected translation = **127 aa**, UniProt `P0ACH5`)
   - **Down-regulated:** `cysH` (`b2762`, expected translation = **244 aa**, UniProt `P17854`)
   *(Quickest source: open NCBI Gene for `b1531` and `b2762` → `Go to nucleotide: FASTA`, or copy the exact locus range from `GCF_000005845.2`.)*
2. Open **NCBI ORF Finder** (`https://www.ncbi.nlm.nih.gov/orffinder/`).
3. Paste the `marA` (`b1531`) nucleotide sequence → set genetic code to **`11. Bacterial, Archaeal and Plant Plastid`** → click **Submit**.
4. Confirm the longest matching ORF translates to **127 aa** starting with `M` (matching UniProt `P0ACH5`), and take a screenshot showing both the ORF graphic and the amino acid sequence.
5. Repeat for `cysH` (`b2762`), confirming **244 aa** (matching UniProt `P17854`), and take a screenshot.
6. Insert both screenshots (or ORF Finder summary + confirmation sentence) into **Task 4(b)** of your `.docx`, explicitly noting that the ORF Finder translations match UniProtKB/Swiss-Prot `P0ACH5` and `P17854` identically.

---

## Fix 3 — Audit #4 `[Blocker | Medium]`: Verify Top 20 UP & DOWN Table Columns (Part 2, Task 3a–b)

1. Confirm your `.docx` has **20 rows** in the UP table and **20 rows** in the DOWN table (not the Top 10 tables from `final-exam_report.qmd`).
2. Confirm both tables are ranked by **ascending adjusted *p*-value (`padj`)**.
3. Confirm all **5 required columns** are present:
   - `Gene ID` (e.g., `b2616`)
   - `Gene name / symbol` (e.g., *recN*)
   - `log₂ fold change`
   - `Adjusted p-value`
   - `Short description of the gene product`
4. If you chose **Option A** in Fix 1, rebuild both Top 20 tables from the new `CDS` run before finalizing.

---

## Fix 4 — Audit #5 `[Risk | Medium]`: Reconcile `Filter1` Inequality Wording (Part 2, Task 2d)

1. Keep your Task 2(d) threshold statement aligned with the actual Galaxy `Filter1` screenshots (`c7 < 0.05 and c3 > 1` / `c3 < -1`).
2. Add one sentence right below the threshold bullets:
   > *"In Galaxy `Filter`, strict inequalities (`log₂FC > 1` and `log₂FC < −1`) were applied. Because zero genes had an exact `|log₂FC| = 1.0`, the resulting counts are identical to using `≥ 1` / `≤ −1` (1,003 up, 724 down, 1,727 total)."*

---

## Fix 5 — Audit #6 `[Risk | Medium]`: Label the Hydrophobicity Scale Clearly (Part 2, Task 5)

1. Keep your existing PyMOL hydrophobicity views (Eisenberg 1984 is valid because the exam PDF says *"for example Kyte–Doolittle"*).
2. In your Task 5 Methods/caption, explicitly write:
   > *"Hydrophobicity was mapped onto the molecular surface using the Eisenberg (1984) normalized consensus scale (`color_h.py`, white = hydrophilic to red = hydrophobic)."*
3. Make sure the color scale legend stays visible in the pasted figure.

---

## Fix 6 — Audit #7 `[Risk | Medium]`: Present Three Clearly Identified PyMOL Views per Protein (Part 2, Task 5)

Choose **one** layout:
- **Layout A (safest for strict graders):** Insert the **6 individual PNGs** already saved in `final-exam-prep/results/figures/pymol_raw/`:
  - MarA: `mara_p0ach5_secondary.png`, `mara_p0ach5_hydrophobic.png`, `mara_p0ach5_electrostatic.png`
  - CysH: `cysh_p17854_secondary.png`, `cysh_p17854_hydrophobic.png`, `cysh_p17854_electrostatic.png`
  *(Note: these raw PNGs lack the composed colorbars, so include the scale ranges in each caption.)*
- **Layout B (cleaner visual presentation):** Keep the 2 composite 3-panel figures (`fig_mara_p0ach5_3views.png` and `fig_cysh_p17854_3views.png`), and caption each panel explicitly as **Figure Xa (Secondary structure)**, **Figure Xb (Hydrophobicity)**, and **Figure Xc (Electrostatic potential, −5 to +5 $k_BT/e$)**.

---

## Fix 7 — Audit #8 `[Risk | Low]`: Add Complete Galaxy Software Versions & Server Name (Part 2, Tasks 1–2)

Add the exact server (`usegalaxy.org`) and copy these verified versions into your Methods/Task descriptions:

| Tool | Exact Version |
| :--- | :--- |
| `fasterq-dump` | `3.1.1+galaxy2` |
| `NCBI Datasets Genomes` | `18.42.0+galaxy0` |
| `FastQC` | `0.74+galaxy1` |
| `MultiQC` | `1.35+galaxy8` |
| `Trimmomatic` | `0.42+galaxy1` |
| `HISAT2` | `2.2.3+galaxy1` |
| `featureCounts` | `2.1.1+galaxy4` |
| `DESeq2` | `2.11.40.8+galaxy7` |
| `Annotate DESeq2/DEXSeq` | `1.1.0+galaxy1` |
| `Filter` (`Filter1`) | `1.1.1` |
| `Sort` | `9.12+galaxy0` |
| `Volcano Plot` | `4.0.5+galaxy0` |

---

## Fix 8 — Audit #9 `[Risk | Low]`: Keep QC Read-Count Unit Unambiguous (Part 2, Task 1c)

1. In your Task 1(c) table, keep the column header explicitly labeled **`Raw Read Pairs`** (and **`Trimmed Read Pairs`**), not just `Reads`, so `6.29M–8.26M` is unambiguously read pairs (`2×` individual R1/R2 reads).

---

## Fix 9 — Audit #10 `[Risk | Low]`: Final PDF Naming & Pre-Submission Check (Exam Cover Sheet)

1. Check every page, table width, caption, and figure after editing [2026-12-30_final-exam-answer.docx](2026-12-30_final-exam-answer.docx).
2. Export **ONE PDF** named strictly:
   ```text
   BTBTWE24036_TranQuocHoang_Thur.pdf
   ```
   *(Replace `Thur` with `Sat` if you are enrolled in the Saturday section.)*
3. Confirm the final prose passes the exam's **≤ 30% AI-generated content (Turnitin)** requirement.
