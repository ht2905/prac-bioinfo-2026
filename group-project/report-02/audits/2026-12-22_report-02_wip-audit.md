# Audit — WIP Lab Report 2 (`bioinformatics lab_report 2_group 4.pdf`)

- **Audited file:** `/home/ht2905/agent-chat/temp/bioinformatics lab_report 2_group 4.pdf` (22 pages, 26.4 MB)
- **Date:** 2026-12-22
- **Deadline (per `report-02-plan.md`):** 2026-12-22, 1:00 PM (target filename: `Report2_Group4.pdf`)
- **Cross-checked against:**
  - `group-project/dge/group-04_deseq2_significant.tsv`
  - `group-project/report-02/fasta/degs_108_proteins.faa` & `degs_101_proteins.faa`
  - `group-project/report-02/blast/degs_vs_ncbi_clustered_nr.csv`, `degs_clustered_nr_top_hits.tsv`, `degs_swissprot_top_hits.tsv`
  - `group-project/report-02/go/uniprot_go_refseq.tsv`
  - `group-project/report-02/structures/af3_*/` (`*summary_confidences_0.json`, `*full_data_0.json`, `*job_request.json`)
  - `group-project/docs/report-02-plan.md` & `group-project/docs/reports/lab-report-01_group-04.pdf` (page 1)

---

## Executive Summary

The scientific core and nearly all quantitative values in the WIP PDF are **verified accurate** against the repository outputs. However, the PDF is **not ready to submit** because Section 3 (`Discussion`) cuts off mid-sentence on page 22, the **Conclusion** and **References** sections are missing, the **Table of Contents** is out of sync with the body, the **submission date** is blank, and most figures/tables lack numbers, captions, and biological interpretation.

---

## Blockers (Fix Before Submitting)

### 1. `[Blocker | Critical]` Discussion cuts off mid-sentence on page 22
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.22` (`3. Discussion`, last line)
- **Confidence:** High
- **Issue:** The final paragraph terminates abruptly mid-sentence:
  > `Bedtools getfasta extracts nucleotide sequences from genomic intervals, so a separate translation step would be needed, and minus-strand`
- **Fix:** Complete the sentence (e.g., minus-strand coding regions require reverse-complementation before translation, which `gffread -y` handles automatically) and finish the remaining Discussion points.

### 2. `[Blocker | Critical]` Missing Conclusion and References sections
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.2, p.22`
- **Confidence:** High
- **Issue:** Neither the TOC nor the body contains a **Conclusion** (tying Report 1 DEGs, GO themes, and 3D structure findings back to *L. johnsonii* N6.2 bile stress adaptation) or a **References** section.
- **Fix:** Add a concise Conclusion (1 short paragraph) and References covering PRJNA964723 / *L. johnsonii* N6.2, RefSeq `GCF_000498675.1`, `DESeq2`, `gffread`, NCBI `BLAST+`/`ClusteredNR`, UniProt, AlphaFold 3, PyMOL, Eisenberg (1984) (`color_h.py`), and `PDB2PQR`/`APBS`.

### 3. `[Blocker | High]` Table of Contents is out of sync with body headings and page numbers
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.2`
- **Confidence:** High
- **Discrepancies:**
  - TOC lists `2. Materials and Method` (p. 3), but body heading is **`2. Methods and Results`**.
  - TOC lists `2.3 Stage B: 3D Structure Prediction and Evaluation`, but body heading is **`2.3 Stage B: 3D Structure Prediction and PyMOL Visualization (All Four Members)`**.
  - **`2.3.2 Four-View PyMOL Analysis on AlphaFold 3 Models`** (p. 17) is **missing** from the TOC.
  - TOC lists **`3. Analysis Workflow + Result` (p. 15)**, which **does not exist** in the body.
  - TOC lists **`4. Discussion` (p. 17)**, but in the body it is **`3. Discussion`** on **p. 22**.
- **Fix:** Regenerate the Google Docs Table of Contents after all edits and final pagination (include Conclusion & References).

### 4. `[Blocker | High]` Missing submission date and non-final filename
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.1` (and filename)
- **Confidence:** High
- **Issue:** `Date of Submission:` is blank. The exported PDF is named `bioinformatics lab_report 2_group 4.pdf` instead of `Report2_Group4.pdf` (specified in `report-02-plan.md`).
- **Fix:** Fill in `2026-12-22` on the cover page and export/rename the final submission as `Report2_Group4.pdf`.

---

## Risks (Fix If Time Permits — High Impact on Grade)

### 5. `[Risk | High]` Missing biological interpretation for GO chart and PyMOL 4-view figures
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.13, p.18–21`
- **Confidence:** High
- **Issue:**
  - Page 13 embeds the GO BP/MF/CC bar chart (`go_bp_mf_cc_refseq.png`) with only a description of what the Python scripts do — **no summary of the enriched biological themes** under bile stress.
  - Pages 18–21 show the 4-member × 4-view PyMOL grids with **no interpretation** of secondary-structure fold, hydrophobic surface patches, electrostatic charge distribution, or specific H-bond residues/distances observed in polar contacts.
- **Fix:** Add 2–4 sentences interpreting the top GO terms (p. 13) and 2–4 sentences comparing structural features of `T285_RS04560` (phosphomevalonate kinase) and `T285_RS02655` (C1 family peptidase) beneath the PyMOL grids (p. 19 & p. 21).

### 6. `[Risk | High]` Missing figure/table numbers and captions across most of the report
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.3–21`
- **Confidence:** High
- **Issue:**
  - Prose references `Figure 1` (p. 3) and `Figure 2` (p. 5), yet **only `Table 1` (p. 15) has a caption**.
  - Missing captions for: pipeline diagram (p. 3), Galaxy screenshots (p. 4–8), NCBI `blastp` parameter/result screenshots (p. 10–12), GO BP/MF/CC chart (p. 13), AlphaFold 3 comparison table (p. 16–17, should be `Table 2`), and both PyMOL comparison grids (p. 18–21).
- **Fix:** Add sequential captions (`Figure 1`, `Figure 2`, …, `Table 1`, `Table 2`) and align every in-text reference.

### 7. `[Risk | Medium]` Missing AlphaFold 3 Server screenshots (PAE / pLDDT plots)
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.15–17`
- **Confidence:** High
- **Issue:** Section `2.3.1` reports summary numbers for the AlphaFold 3 models, but includes no PAE heatmaps or pLDDT-colored 3D structure screenshots from AlphaFold Server (even though `group-project/report-02/screenshots/step-4_af3-submit-*.png` and `step-4_af3-result-*.png` already exist in the repo).
- **Fix:** Embed at least one representative AF3 result screenshot (showing pLDDT colors and PAE heatmap) for each target (`T285_RS04560` and `T285_RS02655`).

### 8. `[Risk | Medium]` Severe text wrapping in Table 1 and AlphaFold 3 table; awkward PyMOL grid splits
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.15, p.16–17, p.18–21`
- **Confidence:** High
- **Issue:**
  - **Table 1 (p. 15):** Narrow columns split words mid-token (`Directio/n`, `Leng/th`, `log2/FC`, `T285_RS0/4560`, `Phosphom/evalonate`, `WP_09449598/1.1`, `2.54e-/176`).
  - **AlphaFold 3 table (p. 16–17):** Splits across pages and breaks headers/IDs (`Rando/m Seed`, `RMS/D vs. Hoàn/g (Å)`, `T285_RS04/560`, `43.22–98.4/2`).
  - **PyMOL grids (p. 18–21):** Each protein's 4-row grid splits awkwardly across two pages, labels say only `Upregulated`/`Downregulated` (without locus tag or protein name), text headers shift horizontally across columns, and polar-contact distance labels are too small to read at page scale.
- **Fix:** Widen columns / reduce font size slightly (or use landscape page for wide tables), repeat header rows if splitting, keep each protein's PyMOL grid labeled with locus tag + product name, and enlarge/crop zoomed polar-contact panels if possible.

### 9. `[Risk | Medium]` Inconsistent PyMOL backgrounds and electrostatic potential scales across members
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.18–21`
- **Confidence:** High
- **Issue:** Quốc Hoàng's renders use a white background while teammates' renders use dark/black backgrounds; electrostatic potential color bars differ (or are absent) across members (e.g., different `kT/e` ranges such as `±5` vs. `±50`), which can visually exaggerate charge differences. The Discussion already notes this honestly, which helps, but captions should explicitly state the `kT/e` range used by each member or re-render on a unified scale (`[-10, 0, +10]`).

### 10. `[Risk | Low]` Successful ClusteredNR RID (`JHD73FCD014`) omitted; Swiss-Prot search lacks parameter note
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.10–12`
- **Confidence:** High
- **Issue:** Section `2.2.6` records the **failed** full-`nr` request ID (`JHCRN0NE014`) but omits the **successful** ClusteredNR request ID (`JHD73FCD014`, recorded in `report-02-plan.md`), even though `3. Discussion` explicitly claims `"The recorded database, parameters and request ID also make the workflow easy to trace."`
- **Fix:** Add `RID: JHD73FCD014` in Section `2.2.6` and add one sentence noting how the supplementary Swiss-Prot search (`72/101` hits) was run.

### 11. `[Risk | Low]` Minor biological phrasing and grammar polish
- **Location:** `bioinformatics lab_report 2_group 4.pdf:p.13, p.14, p.22`
- **Confidence:** High
- **Issues:**
  - **p. 13:** `(published as a GitHub Gist)` shows no visible URL (verify if a clickable hyperlink exists in the Google Doc, or print the URL/footnote).
  - **p. 14 (`2.2.7`):** Calling `T285_RS04555–T285_RS04570` "lipid-synthesis genes" is slightly loose; they are **mevalonate-pathway (isoprenoid/membrane lipid precursor)** genes (`type 2 IPP delta-isomerase`, `phosphomevalonate kinase`, `diphosphomevalonate decarboxylase`, `mevalonate kinase`).
  - **p. 22 (`3. Discussion`):** Minor typos — `"uses diffusion-based architecture"` → `"uses a diffusion-based architecture"`; `"slightly different structure"` → `"slightly different structures"`; `"color scale, therefore should not"` → `"color scale, and therefore should not"`.

---

## Verify / Possibly Intentional

- **Semester label (`p. 1`):** Reads `Semester 1: 2025 - 2026`, identical to `lab-report-01_group-04.pdf` (p. 1), while the submission date is in December 2026. Confirm with the instructor/TA whether `2025 - 2026` is the intended course template label or a carryover typo.
- **AF3 table columns (`p. 16–17`):** Prose states `zero atomic clashes` and `0.162–0.394 Å when forcing every backbone carbon into the calculation`, but the table omits a `Clashes` column and the all-Cα RMSD column (fine as prose if noted clearly).
- **External `RMSD`, `pLDDT`, and `Residues ≥ 90 / ≥ 70` values (`p. 16–17`):** Not recomputed from the `.cif` files during this quick audit — marked **`Unverified`** below.

---

## Verified Numbers Checklist

| Claim in Report PDF | Page | Verified Against Repo File | Status |
| :--- | :---: | :--- | :---: |
| `111` DEGs (`87` Up, `24` Down) at `padj < 0.05`, `\|log2FC\| > 2` | p. 3, 5 | `dge/group-04_deseq2_significant.tsv` (`111`, `87` up, `24` down) | Verified |
| Biotypes: `101` `protein_coding`, `7` `pseudogene`, `3` `tRNA` | p. 3, 5 | `dge/group-04_deseq2_significant.tsv` | Verified |
| `degs_108_proteins.faa`: `108` records, `86` internal `.` stops | p. 10 | `report-02/fasta/degs_108_proteins.faa` (`108` recs, `86` dots) | Verified |
| `degs_101_proteins.faa`: `101` records, `39,320` aa, range `41–1,204` aa, median `325` aa | p. 10 | `report-02/fasta/degs_101_proteins.faa` | Verified |
| ClusteredNR hit table: `6,113` rows, `101/101` top hits | p. 11 | `report-02/blast/degs_vs_ncbi_clustered_nr.csv` (`6,115` lines incl. 2 trailing blank lines) & `degs_clustered_nr_top_hits.tsv` (`101`) | Verified |
| Swiss-Prot top hits: `72/101` | p. 11, 22 | `report-02/blast/degs_swissprot_top_hits.tsv` (`72`) | Verified |
| UniProt GO RefSeq: `93/101` matched (`87` N6.2, `5` La1/NCC 533, `1` *L. johnsonii*; `88` TrEMBL, `5` Swiss-Prot); `71` with GO (`BP=43`, `MF=68`, `CC=51`) | p. 13 | `report-02/go/uniprot_go_refseq.tsv` (exact match) | Verified |
| `T285_RS04560` (`WP_011162036.1`, `357` aa, `+3.26`, `2.54e-176`, top hit `WP_094495981.1`, `96.4%`, `E=0.0`) | p. 15 | `deseq2_significant.tsv` + `degs_clustered_nr_top_hits.tsv` | Verified |
| `T285_RS02655` (`WP_023599350.1`, `441` aa, `-2.11`, `1.08e-155`, top hit `WP_300591902.1`, `99.3%`, `E=0.0`) | p. 15 | `deseq2_significant.tsv` + `degs_clustered_nr_top_hits.tsv` | Verified |
| Neighboring `T285_RS04555–T285_RS04570` (`+3.1` to `+3.4` `log2FC`) | p. 14 | `deseq2_significant.tsv` (`+3.08`, `+3.26`, `+3.37`, `+3.25`) | Verified |
| `addA` (`T285_RS04580`, `1,204` aa, `+3.03`, `5.94e-183`) | p. 14 | `deseq2_significant.tsv` | Verified |
| AF3 `random seed`, `pTM`, `has_clash = 0`, `PAE mean/max` (all 8 jobs) | p. 16–17 | `report-02/structures/af3_*/*_confidences_0.json` & `*job_request.json` | Verified |
| AF3 `pLDDT mean/range`, `Residues ≥ 90 / ≥ 70`, and PyMOL `RMSD vs. Hoàng` | p. 16–17 | Not recomputed from `.cif` / PyMOL in this pass | Unverified |
