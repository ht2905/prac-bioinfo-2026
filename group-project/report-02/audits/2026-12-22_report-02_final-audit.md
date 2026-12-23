# Final Pre-Submission Audit — Lab Report 2 (`Report2_Group4_BioinformaticsLab.pdf.docx`)

- **Audited file:** `/home/ht2905/agent-chat/temp/Report2_Group4_BioinformaticsLab.pdf.docx` (21.6 MB; renders to **25 pages** via LibreOffice Writer)
- **Date / Time:** 2026-12-22, 12:32 ICT
- **Deadline (per `report-02-plan.md`):** 2026-12-22, **1:00 PM** — target submission is **1 PDF** named **`Report2_Group4.pdf`**
- **Verified against:**
  - Rendered PDF pages (`p-01`–`p-25`, inspected visually with LibreOffice + `pdftoppm`)
  - `format-docx -c` (preset: `hcmiu-sbt`)
  - `group-project/ref/genomic.gtf`, `dge/group-04_deseq2_significant.tsv`
  - `group-project/report-02/go/uniprot_go_refseq.tsv`
  - `group-project/report-02/structures/af3_*/*_model_0.cif`, `*_summary_confidences_0.json`, `*_full_data_0.json`, `*_job_request.json`

---

## Executive Summary

**Big progress since the WIP audit:** the submission date (`2026-12-22`) is filled in, `3. Discussion` is complete, `4. Conclusion` is present, GO biological interpretation is written, AF3 pLDDT/PAE screenshots are embedded, and **every single AlphaFold 3 number** (`seed`, `pTM`, `has_clash`, `pLDDT` mean/range, `≥ 90 / ≥ 70` counts, and `PAE` mean/max) is now **100% verified against the `.cif` and `.json` files**.

However, **do not submit yet** — there are several quick **layout/export blockers** and **1 missing section (`References`)** plus **1 missing figure (`Figure 1`)** that will visibly cost points if left as-is. All of them can be fixed in ~10–15 minutes before the 1:00 PM deadline.

---

## Blockers (Fix Before Submitting)

### 1. `[Blocker | Critical]` Cover-page member table splits across Pages 1–2
- **Location:** `p. 1–2` (cover page member table)
- **Confidence:** High
- **Issue:** `Phạm Ý Nhi | BTBTWE24043` spills onto **Page 2** completely alone, creating a nearly blank page before the TOC.
- **Fix:** Reduce vertical spacing / logo size slightly on Page 1 (or tighten cell padding in the member table) so all 4 members fit on Page 1.

### 2. `[Blocker | Critical]` Wrong filename & file format (`.pdf.docx` instead of `.pdf`)
- **Location:** `/home/ht2905/agent-chat/temp/Report2_Group4_BioinformaticsLab.pdf.docx`
- **Confidence:** High
- **Issue:** The file is a **Word `.docx`** with a double extension (`.pdf.docx`). `report-02-plan.md` requires **1 PDF file named `Report2_Group4.pdf`**.
- **Fix:** Export from Word / Google Docs as PDF and rename to **`Report2_Group4.pdf`**.

### 3. `[Blocker | High]` Missing `References` section
- **Location:** `p. 3` (TOC) and `p. 25` (end of `4. Conclusion`)
- **Confidence:** High
- **Issue:** The report ends right after `4. Conclusion` with **no `References` section** (and none listed in the TOC).
- **Fix:** Add `5. References` after `4. Conclusion` (BioProject `PRJNA964723`, RefSeq `GCF_000498675.1`, `DESeq2`, `gffread`, NCBI `BLAST+`/`ClusteredNR`, UniProt, AlphaFold 3, PyMOL, Eisenberg 1984 / `color_h.py`, `PDB2PQR`/`APBS`).

### 4. `[Blocker | High]` Table of Contents right-side page numbers are clipped off-page
- **Location:** `p. 3` (`Table of contents`)
- **Confidence:** High
- **Issue:** Every TOC line extends past the right margin, cutting off all page numbers in the rendered PDF (`1. Introduction....`, `2. Methods and Results....`, etc.). Also `2.3 Stage B: ...` wraps clumsily onto a blank dot-leader line.
- **Fix:** Rebuild/update the TOC in Google Docs/Word **after** fixing pagination, or adjust the right tab stop to sit inside the printable width (`≤ 14.5 cm` for A4 `hcmiu-sbt`, or `≤ 16.5 cm` for Letter).

### 5. `[Blocker | High]` `Figure 1` is referenced in prose but missing from the document
- **Location:** `p. 4` (`2. Methods and Results`, first paragraph)
- **Confidence:** High
- **Issue:** Prose states: *"Figure 1 summarizes the seven-step pipeline from DEG filtering through functional annotation, 3D structure prediction, and PyMOL visualization."* — but **no pipeline diagram image appears anywhere** before `2.1` or `2.2.1`.
- **Fix:** Insert the pipeline diagram (`group-project/docs/figures/` if saved, or export from `report-02-plan.md`'s Mermaid diagram) with a `Figure 1.` caption right after that paragraph, **or** delete/reword the sentence.

### 6. `[Blocker | Medium]` GO biological interpretation appears *before* Section `2.2.7` and the GO chart
- **Location:** `p. 15–17` (`2.2.6` → `2.2.7`)
- **Confidence:** High
- **Issue:** The 4 paragraphs interpreting the GO chart (*"Out of the 101 protein-coding DEGs, 93 matched..."*) are placed at the end of `2.2.6 Homology Search with NCBI Web blastp` (p. 15–16), **before** the heading `2.2.7 Gene Ontology Mapping and Interpretation` (p. 16) and the actual GO bar chart (`p. 17`).
- **Fix:** Cut-and-paste those 4 paragraphs so they sit **below** the GO bar chart on p. 17 (right after the scripts description and figure).

### 7. `[Blocker | Medium]` Corrupted sentence in `3. Discussion` (gffread paragraph)
- **Location:** `p. 24` (`3. Discussion`, 3rd paragraph, lines 5–7)
- **Confidence:** High
- **Issue:** Incomplete/garbled edit with a double space:
  > `which will reduce manual processing and the risk of  strand or required curation: headers were remapped to locus tags, pseudogenes were removed and alternative start codons were corrected to methionine.`
- **Fix:** Replace with:
  > `which reduces manual processing and the risk of strand or reading-frame errors. However, the output still required curation: headers were remapped to locus tags, pseudogenes were removed, and alternative start codons were corrected to methionine.`

---

## Risks (Fix If Time Permits)

### 8. `[Risk | High]` PyMOL grid table splits an orphan label across pages + unreadable polar-contact text
- **Location:** `p. 21–23` (`2.3.2 Four-View PyMOL Analysis`)
- **Confidence:** High
- **Issue:**
  - The text label **`Hydrophobic Surface`** for Quốc Hoàng's `Upregulated` cell splits onto the top of **p. 22** as an orphan row above `Electrostatic Potential`.
  - The `Downregulated` protein starts halfway through the same grid on p. 22 with no locus tag (`T285_RS04560` / `T285_RS02655`) or product name, and member headers (`Ý Nhi`, `Ánh Trúc`, `Đông Trúc`, `Quốc Hoàng`) do not repeat on p. 22–23.
  - Polar-contact residue labels and legends are too small to read at page scale.
  - **2-sentence structural takeaway** below each grid is still absent (no mention of specific fold, charge patch, or H-bond residues/distances).
- **Fix:** Set `Prevent row split across pages` + repeat header row (or split `T285_RS04560` and `T285_RS02655` into two separate tables with locus tags in the captions), and add 2–3 lines of structural interpretation under each.

### 9. `[Risk | High]` Missing figure/table numbers & captions + `Table 1` severe word wrapping
- **Location:** `p. 4–23` (especially `p. 18` target table & `p. 19–20` AF3 table)
- **Confidence:** High
- **Issue:**
  - `p. 18` target table caption reads `***S**elected upregulated and downregulated...*` (only the `S` is bold, no `Table 1.` prefix). Narrow columns split tokens mid-word: `Directio/n`, `Leng/th`, `WP_01116/2036.1`, `2.54e-17/6`, `Phosphomeva/lonate kinase`, `WP_09449598/1.1`.
  - `p. 19–20` AF3 table has **no caption** (`Table 2.`) and leaves only 1 data row on p. 19 with the other 7 on p. 20 without repeating the header row.
  - Screenshots and the GO bar chart (`p. 6–17`) have no `Figure N.` captions.
- **Fix:** Add `Table 1.` and `Table 2.` captions, widen columns or drop font size to 9 pt inside wide tables, and add `Figure N.` captions to at least the key figures (Pipeline, Filter1, BLAST ClusteredNR, GO chart, PyMOL grids).

### 10. `[Risk | Medium]` `format-docx -c` (`hcmiu-sbt`) formatting deviations
- **Location:** Whole document (`format-docx -c` reported **10 ERRORs, 0 warnings**)
- **Confidence:** High
- **Summary:**
  - Page size is US Letter (`21.59 × 27.94 cm`) instead of A4 (`21.00 × 29.70 cm`).
  - Margins are `2.54 cm` all around instead of `L=4.00, R=2.50, T=2.50, B=2.50 cm`.
  - Single Word section (no separate front-matter page-number suppression).
  - Tables #1–#4 exceed `14.50 cm` printable width (`15.24`, `18.94`, `19.02`, `16.51 cm`) and Tables #2–#4 use vertical border rules instead of 3-line booktabs.
- **Note:** If you export directly from Google Docs with the existing Report 1 layout, fixing just the Letter/A4 overflow + vertical borders won't block grading — prioritize Blockers #1–#7 first before the 1:00 PM deadline.

### 11. `[Risk | Low]` Minor prose & reproducibility polish
- **Location:** `p. 11–12` (`2.2.6`), `p. 18` (`2.2.8`), `p. 24` (`3. Discussion`)
- **Confidence:** High
- **Issues:**
  - `p. 11`: Mention **`RID: JHD73FCD014`** in the `2.2.6` prose (it's visible in the p. 13–14 screenshots, but the text only prints the failed full-`nr` RID `JHCRN0NE014`).
  - `p. 18`: `"four neighboring lipid-synthesis genes"` → more accurately *"mevalonate-pathway (isoprenoid/membrane lipid precursor) genes"* (Conclusion on p. 25 already phrases this accurately).
  - `p. 24`: `"uses diffusion-based architecture"` → `"uses a diffusion-based architecture"`; `"slightly different structure"` → `"slightly different structures"`; `"electrostatic color scale, therefore should not"` → `"electrostatic color scale, and therefore should not"`.
  - **Cover page (`p. 1`):** `Semester 1: 2025 - 2026` — double-check if intentional (matches Report 1 template) vs. `2026 - 2027`.

---

## Verified Numbers Checklist

| Claim in Report | Page | Verified Against | Status |
| :--- | :---: | :--- | :---: |
| `111` DEGs (`87` Up, `24` Down; `101` protein-coding, `7` pseudogene, `3` tRNA) | p. 4, 6 | `dge/group-04_deseq2_significant.tsv` | **Verified** |
| `genomic.gtf` CDS count: `1,720` rows | p. 7 | `ref/genomic.gtf` (`1,720` `CDS` rows) | **Verified** |
| `degs_108_proteins.faa` → `degs_101_proteins.faa` (`39,320` aa, `41–1,204` aa, median `325`) | p. 11 | `report-02/fasta/*.faa` (from prior audit) | **Verified** |
| `ClusteredNR`: `101/101`, `6,113` rows; `Swiss-Prot`: `72/101` | p. 12, 23 | `report-02/blast/*` | **Verified** |
| UniProt GO RefSeq: `93/101` matched, `71` with GO (`BP=43`, `MF=68`, `CC=51`) | p. 15–16 | `report-02/go/uniprot_go_refseq.tsv` (`93` rows) | **Verified** |
| Target genes (`T285_RS04560` `+3.26`, `2.54e-176`; `T285_RS02655` `-2.11`, `1.08e-155`) | p. 18 | `deseq2_significant.tsv` + `degs_clustered_nr_top_hits.tsv` | **Verified** |
| All 8 AF3 runs: `seed`, `pTM`, `has_clash=0`, **`pLDDT` mean/range**, **`≥90 / ≥70`**, **`PAE` mean/max** | p. 19–20 | All 8 `af3_*/*_model_0.cif` + `*.json` (exact match to 2 decimals) | **Verified** |
| PyMOL `RMSD vs. Hoàng` (`0.070–0.164 Å` default) | p. 19–20 | Not recomputed in PyMOL during this pass | *Unverified* |
