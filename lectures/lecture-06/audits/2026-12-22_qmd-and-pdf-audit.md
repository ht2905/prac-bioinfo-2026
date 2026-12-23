# Audit — Lecture 06 Quarto Source (`lecture-06_report.qmd`) & Rendered PDF (`lecture-06_report.pdf`)

- **Date:** 2026-12-22
- **Auditor Scope:**
  - Source: [lecture-06_report.qmd](../lecture-06_report.qmd) (`253` lines, `arxiv-typst` format)
  - Rendered PDF: [lecture-06_report.pdf](../lecture-06_report.pdf) (`12` pages, A4, `595.276 × 841.89 pts`, visually inspected **all 12 pages** as rendered images)
  - Assignment spec: [slides.pdf](../slides.pdf) (6 pages; Slides 3–5 deliverables)
  - Prior audits: [2026-12-22_pre-quarto-submission-audit.md](2026-12-22_pre-quarto-submission-audit.md), [2026-12-22_results-and-pipeline-audit.md](2026-12-22_results-and-pipeline-audit.md)
  - Background context: `/home/ht2905/OneDrive/obsidian-vault_main/plans/00_career-master-brief.md`
- **Overall Verdict:** **NOT submission-ready as rendered (`4` Blockers, `5` Risks).** All scientific content, statistics, figures, and Slide 3–5 deliverables pass, **but the compiled PDF contains severe Typst table-column overlaps on Pages 2, 4, and 10, and Page 1 omits the student's actual name / ID.** Fix the 4 blockers and re-render before submitting.

---

## Ranked Findings

### 1. `[Blocker | Critical]` Table 1 (`@tbl-samples`) has severe overlapping columns — unreadable on PDF Page 2
- **Location:** [lecture-06_report.qmd:49-58](../lecture-06_report.qmd#L49-L58), PDF **Page 2**
- **Confidence:** High (visually inspected Page 2 render)
- **Evidence:** Because no `tbl-colwidths` is set, `arxiv-typst` squeezes all 9 columns across A4 width without wrapping monospace strings, causing physical collisions:
  - `SRR22578513` overlaps `GSM6806892` overlaps `water` (`SRR22578513GSM6806892water`) on all 6 rows.
  - `99.63%` overlaps `6.91M (92.21%)` on all 6 rows.
- **Fix:** Add explicit `tbl-colwidths`, shorten header labels, and remove backticks from wide numeric/ID strings (or use `footnotesize`/smaller font via a Typst show rule for tables):
  ```markdown
  : Summary of the six `PRJNA910221` RNA-seq libraries across raw QC, `Trimmomatic` trimming, `HISAT2` alignment, and `featureCounts` assignment. {#tbl-samples tbl-colwidths="[16,15,9,5,12,8,12,9,14]"}
  ```
  *(If it still feels tight, add a Typst rule `#show table: set text(size: 7.5pt)` in the preamble or put `Assigned Frags (%)` on two lines / drop redundant `%GC` from the table since it is already stated in prose.)*

### 2. `[Blocker | High]` Author metadata uses generic placeholder instead of your name (and Student ID)
- **Location:** [lecture-06_report.qmd:5-12](../lecture-06_report.qmd#L5-L12), PDF **Page 1**
- **Confidence:** High (directly read YAML and Page 1)
- **Evidence:** Page 1 displays **`Individual Report Submission`** as the author. Per `slides.pdf` Slide 3 (*"each student must prepare and submit their own report"*), a graded individual report must identify you.
- **Note on Student ID:** No student ID for **Tran Quoc Hoang** was found in `/home/ht2905/OneDrive/obsidian-vault_main/plans/` (only Han's ID `BTBTWE24003` appeared in `relationship/master-dossier.md` — **do not** use that one). Insert your own IU student ID before submitting.
- **Fix:** Replace the YAML `author` block (and optionally `notice`) with verified info from Section 3 below.

### 3. `[Blocker | High]` Table 2 (`@tbl-params`) text collision on PDF Page 4
- **Location:** [lecture-06_report.qmd:68-77](../lecture-06_report.qmd#L68-L77), PDF **Page 4**
- **Confidence:** High (visually inspected Page 4 render)
- **Evidence:** In row 2 (`Adapter file`), the unbreakable monospace string `` `fastp --detect_adapter_for_pe` `` overflows column 2 and collides directly with `TruSeq R1/R2 detected;` in column 3.
- **Fix:** Give column 2 more width via `tbl-colwidths` (e.g., `tbl-colwidths="[17,24,33,26]"`) and break or shorten the command flag (e.g., `` `fastp` `--detect_adapter_for_pe` `` on two tokens with a space instead of one long code span, or add a small `#show table: set text(size: 8.2pt)`).

### 4. `[Blocker | High]` Table 5 (`@tbl-sos`) header collision on PDF Page 10
- **Location:** [lecture-06_report.qmd:194-204](../lecture-06_report.qmd#L194-L204), PDF **Page 10**
- **Confidence:** High (visually inspected Page 10 render)
- **Evidence:** Line 204 sets `tbl-colwidths="[10,9,41,11,9,9,11]"`, giving only `9%` each to `log2FC` and `Fold Change`. In the rendered header on Page 10, they collide into **`log2FFold Change`**.
- **Fix:** Rebalance `tbl-colwidths` to give columns 5 and 6 breathing room while trimming `Role` slightly:
  ```markdown
  : Differential expression of the six canonical *E. coli* SOS DNA-damage response genes under MMC versus water. {#tbl-sos tbl-colwidths="[9,8,35,12,11,12,13]"}
  ```

### 5. `[Risk | Medium]` Table 6 (`@tbl-af3`) has stretched, justified column-1 text on PDF Page 11
- **Location:** [lecture-06_report.qmd:214-226](../lecture-06_report.qmd#L214-L226), PDF **Page 11**
- **Confidence:** High (visually inspected Page 11 render)
- **Evidence:** Because `arxiv-typst` inherits full-justified paragraph alignment inside narrow table cells, `Global pTM / ranking_score` and `fraction_disordered / has_clash` stretch awkwardly across huge whitespace gaps.
- **Fix:** Add `#show table.cell: set par(justify: false)` (via `header-includes` or `include-in-header`) and left-align column 1 cleanly with explicit widths, e.g. `tbl-colwidths="[34,33,33]"`.

### 6. `[Risk | Medium]` No References section despite inline paper/method mentions (`natbib.csl` sits unused)
- **Location:** [lecture-06_report.qmd:25-253](../lecture-06_report.qmd#L25-L253) (end of report, PDF **Page 12**)
- **Confidence:** High
- **Evidence:** Prose references `spectrum.00317-23` (PMC10100721), `GSE220559` / `PRJNA910221`, `Eisenberg (1984)`, `AlphaFold 3`, `DESeq2`, `HISAT2`, `featureCounts`, `Trimmomatic`, `FastQC`, `MultiQC`, `PDB2PQR`, `APBS`, and `PyMOL`, yet there is no `# References` section at the end. Meanwhile `natbib.csl` is present in `lectures/lecture-06/`.
- **Fix:** Add a compact `# References` section (6–8 key entries: primary paper `spectrum.00317-23`, Love et al. 2014 `DESeq2`, Kim et al. 2019 `HISAT2`, Liao et al. 2014 `featureCounts`, Abramson et al. 2024 `AlphaFold 3`, Eisenberg et al. 1984, Jurrus et al. 2018 `APBS`) for academic rigor and completeness.

### 7. `[Risk | Low]` Large dead whitespace around Figure 1 (Page 3) and MA plot (Page 7)
- **Location:** [lecture-06_report.qmd:62](../lecture-06_report.qmd#L62) (`width=36%`), [lecture-06_report.qmd:139-145](../lecture-06_report.qmd#L139-L145)
- **Confidence:** High (visually inspected Pages 3 and 7)
- **Evidence:**
  - **Page 3:** The tall portrait Galaxy history screenshot (`width=36%`) consumes ~60% of the vertical page height, leaving wide blank side margins and stranding just 2 lines of Section 2.2 at the bottom. Shrinking to `width=26%`–`28%` (or cropping to the relevant datasets `214–228` / pairing side-by-side with `step-6b_deseq2-params-01.png` or Section 2.2 text) eliminates an almost-empty page.
  - **Page 7:** Figure 6 (`fig1_ma_expression_bias.pdf`, `width=92%`) floats onto Page 8, leaving the bottom ~40% of Page 7 blank. Setting `width=82%–86%` on Figures 5 and 6 helps them pair cleanly without awkward gaps.

### 8. `[Risk | Low]` Figure 4(a) PCA labels are very small in the 3-column layout (PDF Page 6)
- **Location:** [lecture-06_report.qmd:127-135](../lecture-06_report.qmd#L127-L135), PDF **Page 6**
- **Confidence:** Medium-High (visually inspected Page 6)
- **Evidence:** `deseq2_pca.png` exported from Galaxy has small sample ID labels (`SRR22578513`–`23`) that become hard to read at 1/3 page width inside `layout-ncol=3`.
- **Fix:** Either switch `@fig-deseq-diag` to a 2-column top row (`PCA` + `sample distances`) with `p-value histogram` slightly smaller below, or mention the exact sample grouping in the caption (`water`: left cluster; `mmc`: right cluster; lower PC2: `SRR22578514`, `SRR22578523`).

### 9. `[Risk | Low]` Unjustified `file` naming & minor prose polish checks
- **Location:** [lecture-06_report.qmd:238-253](../lecture-06_report.qmd#L238-L253)
- **Confidence:** Medium
- **Notes:**
  - `Table 4` footnote on Page 9 uses `*Floating-point underflow (< 1e-300); asr is the only gene with padj == 0.` Accurate and clear.
  - `Figure 1`–`Figure 11` captions match the actual embedded plots (`fig1`–`fig5`, `volcano`, `deseq2_*`, `step-*`).
  - Double-check whether your instructor expects **`.docx`** in addition to **`.pdf`** (note repo `AGENTS.md`: *"Always apply `/humanize` to prose in course reports before rendering to Word (`.docx`) via `format-docx -m render -p hcmiu-sbt`"*). The prose already reads cleanly and concisely, with strong authentic undergraduate biomedical science tone.

---

## Recommended Author Metadata & Personal Positioning (From Your Plans)

Pulled from `/home/ht2905/OneDrive/obsidian-vault_main/plans/00_career-master-brief.md` (strictly academic/professional fields — **no** DOB, home address, financial targets, or partner info included):

### Recommended YAML Frontmatter Drop-In for `lecture-06_report.qmd`

```yaml
author:
  - name: "Tran Quoc Hoang"
    email: "contact@hoangqtran.com"
    affiliations:
      - id: iu
        department: "School of Biotechnology (Applied Biomedical Science, K.2024)"
        name: "International University, VNU-HCM (UWE Bristol 4+0 Program)"
        city: "Ho Chi Minh City"
        country: "Vietnam"
notice: "Individual Report — BT338IU Practice in Bioinformatics (Instructor: Dr. Tran Minh Nhựt) | Student ID: <YOUR_STUDENT_ID>"
```

> [!NOTE]
> Replace `<YOUR_STUDENT_ID>` with your own IU student ID (we did **not** find yours in `plans/`; the only ID present there belongs to someone else).

### Why This Report Fits Your Longer-Term Profile (Worth Keeping Polished for Portfolio/CV)
Your master brief defines your core identity as the **"Target-to-Lead" AI Discovery Bridge** — combining **NGS / transcriptomics** (target ID, stress/resistance biology) with **structural biology / CADD** (druggability, modeling, electrostatics). This Lecture 06 report is a concise, real-data end-to-end mini-portfolio piece showing that exact bridge:
1. Raw FASTQ QC & empirical parameter verification (`fastp`, `HISAT2`, `featureCounts` strandedness & GTF audit) → reproducible Galaxy + Python post-processing.
2. Expression-bias-aware `DESeq2` target selection (explicitly catching low-count unshrunken `log2FC` inflation and confirming `ssrA`/`rnpB` stability).
3. AlphaFold 3 structural modeling + PyMOL secondary/hydrophobicity/APBS electrostatic analysis on biologically complementary soluble targets (`recA` and `cysP`).

If you ever link this PDF on a personal site, GitHub portfolio, or M.Sc./internship application (e.g., Summer 2027 outreach or German M.Sc. portals in 2028), **fixing the 3 table collisions, adding your name/email, and adding a short References section** immediately moves it from "rough class PDF" to "clean, shareable technical artifact."

---

## Verify / Possibly Intentional

- **Unshrunken `log2FC` (`lfc_shrinkage_type = none`):** Well-justified in prose (preserves Wald `stat` & 7-column schema; low-count bias directly shown in Figure 6 MA plot).
- **Single-chain AF3 monomers & full-length `cysP` precursor (`1–24` signal peptide):** Clearly disclosed in both Methods, Table 6, Results, and Figure 11 caption.
- **No `Heatmap2` or ORA/GSEA:** Intentional; not requested by `slides.pdf`, and sample-distance clustering is included in Figure 4(b).
- **No `BT338IU` / `UWE` prose mentions in the body:** Appropriate — keep the body focused strictly on the scientific case study.

---

## Verified Clean Checks

- **Assignment coverage (`slides.pdf` Slides 3–5):**
  - Case & comparison (`MMC` `SRR22578521–23` vs `water` `SRR22578513–15`, right solvent control) — ✅
  - Top 10 up & down tables (`@tbl-top-up`, `@tbl-top-down`) plus unshrunken `log2FC` sensitivity discussion — ✅
  - DNA repair / SOS activation (`recA`, `lexA`, `sulA`, `dinB`, `umuC`, `umuD`, plus `recN`, `tisB`, `dinQ`, `yebG`) — ✅
  - 1 up (`recA`, `P0A7G6`) and 1 down (`cysP`, `P16700`) modeled with AlphaFold 3 and analyzed structurally — ✅
  - Secondary structure, Eisenberg hydrophobicity, and APBS electrostatic potential visualized for **both** proteins (exceeds slide requirement of one) — ✅
- **Quantitative consistency:** All metrics in abstract, prose, and tables match the ground-truth audit (`2026-12-22_pre-quarto-submission-audit.md`) — `1,577` DEGs (`936` up, `641` down), `4,598` tested genes, `asr` `padj` underflow, `99.62–99.77%` alignment, `90.64–93.41%` assigned, `pTM` `0.88` / `0.86`, median `pLDDT` `96.05` / `97.32`.
- **Visual figure quality (PDF Pages 5, 7, 8, 10, 11, 12):** Figures 2, 3, 5, 6, 7, 8, 9, 10, and 11 all render sharply with opaque white backgrounds, readable legends, zero overlapping plot labels, and accurate captions.
