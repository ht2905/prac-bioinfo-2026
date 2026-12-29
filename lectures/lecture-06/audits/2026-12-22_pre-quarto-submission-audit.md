# Pre-Quarto Submission Audit — Lecture 06 (*E. coli* MMC vs. Water)

- **Date:** 2026-12-22
- **Auditor Scope:** Independent verification of `lectures/lecture-06/` pipeline, scripts, outputs, figures, and documentation ahead of Quarto PDF report drafting:
  - Specs & guide: [slides.pdf](../slides.pdf), [chosen-srr.md](../chosen-srr.md), [workflow-guide.md](../workflow-guide.md)
  - Scripts: [01_fetch_ena.sh](../scripts/01_fetch_ena.sh), [02_summarize_deseq2.py](../scripts/02_summarize_deseq2.py), [plot_deseq2_figures.py](../scripts/figures/plot_deseq2_figures.py), [render_af3_pymol.py](../scripts/figures/render_af3_pymol.py), [compose_pymol_panels.py](../scripts/figures/compose_pymol_panels.py)
  - Data & QC: `work/qc/` (raw 12-file MultiQC), `work/qc/trimmed/` (trimmed 12-file MultiQC), `work/align/multiqc_hisat2_stats.tabular`, `work/counts/multiqc_featurecounts_stats.tabular`, `work/results/deseq2_results.tsv`, `work/results/deseq2_annotated.csv`, `work/results/deseq2_plots.pdf`
  - Structures & screenshots: `work/structures/fold_reca_p0a7g6/`, `work/structures/fold_cysp_p16700/`, `work/structures/apbs/`, `work/results/figures/*.png` (visually inspected all 6 composed figures + `deseq2_pca.png` + `deseq2_pvalue_hist.png`), `screenshots/` (**40 PNGs** verified on disk)
- **Overall Verdict:** **Ready for Quarto PDF drafting (`0` Blockers, `0` Open Risks — all 5 findings resolved on 2026-12-22).** All quantitative outputs, alignment/counting rates, `DESeq2` diagnostics, AF3 confidences, updated figures, and required Slide 3–5 deliverables check out independently.

---

## Ranked Findings

### 1. `[Resolved]` Rank-spaced `color_h.py` palette aligned on Eisenberg colorbar
- **Location:** [compose_pymol_panels.py:29-37](../scripts/figures/compose_pymol_panels.py#L29-L37), [compose_pymol_panels.py:118-123](../scripts/figures/compose_pymol_panels.py#L118-L123)
- **Fix applied:** Updated `CMAP_HPHOB` and colorbar normalization to the exact `color_h.py` rank scale (`0.0 = Arg`, `8/19 ≈ 0.421 = Thr`, `1.0 = Ile`), regenerated `fig4_reca_pymol_3views.{pdf,png}` and `fig5_cysp_pymol_3views.{pdf,png}`, and visually verified both PNGs.

### 2. `[Resolved]` `rnpB` label touch cleared in `fig1_ma_expression_bias.png`
- **Location:** [plot_deseq2_figures.py:205](../scripts/figures/plot_deseq2_figures.py#L205), [fig1_ma_expression_bias.png](../results/figures/generated/fig1_ma_expression_bias.png)
- **Fix applied:** Shifted `rnpB` annotation from `(-10, -17)` to `(-10, -23)`, regenerated `fig1_ma_expression_bias.{pdf,png}` (plus sibling plots), and visually verified clean clearance below `log2FC = -1`.

### 3. `[Resolved]` APBS default parameters & CysP N-terminal tip documented
- **Location:** [workflow-guide.md](../workflow-guide.md) (Step 10)
- **Fix applied:** Recorded exact APBS settings (`PARSE`, `pH 7.4`, `lpbe`, `pdie = 2.0`, `sdie = 78.54`, `298.15 K`, default `0 M` ionic strength) and noted that CysP's blue tip (`1–24`) reflects the unblocked N-terminus/basic residues on the uncleaved signal peptide, not the anion-binding cleft. *(Note: `work/structures/apbs/*/*.in` still contains `pdb2pqr`'s generated absolute `write pot dx` path — harmless for local rendering and Quarto.)*

### 4. `[Resolved]` Duplicate gene symbol (`insI2`) documented for `gene_id` joins
- **Location:** `work/results/deseq2_annotated.csv`, [workflow-guide.md](../workflow-guide.md) (Step 7)
- **Fix applied:** Left `deseq2_annotated.csv` intact (`b4708` and `b1404` are real RefSeq loci) and added an explicit note in `workflow-guide.md` to always join/lookup by `gene_id`, not `gene_symbol`.

### 5. `[Resolved]` Prior audit metadata & post-trim tile/DESeq2/PC2 notes synced
- **Location:** [2026-12-22_results-and-pipeline-audit.md](2026-12-22_results-and-pipeline-audit.md), [workflow-guide.md](../workflow-guide.md)
- **Fix applied:** Corrected `36 PNGs` → `40 PNGs` in the prior audit's Scope line, and added `DESeq2 2.11.40.8+galaxy8`, the `PC2 = 8%` sequencing-depth note (`SRR22578514`, `SRR22578523`), and the trimmed `per_tile_sequence_quality` status (`513_1`/`514_1` pass post-trim; `521_1`/`522_1`/`523_1` stay `fail`) to `workflow-guide.md`.

---

## Verify / Possibly Intentional (Document Explicitly in Report)

- **Unshrunken `log2FoldChange` (`lfc_shrinkage_type = none`):** Intentional to preserve the Wald `stat` column and 7-column schema. Explain in the report why all Top 10 Up genes by `log2FC` (`ompG` through `matA`) sit in the low-count zone (`baseMean = 7.3–18.0`), motivating selection of `recA` (`baseMean = 34,325.7`, `log2FC = +3.45`, `padj = 3.38e-41`) for AlphaFold3.
- **Full-length `cysP` precursor & monomeric `recA`:** Intentional and appropriate for this assignment. Explicitly state that `cysP` residues `1–24` represent the uncleaved periplasmic signal peptide (assigned as loop/coil by PyMOL DSSP in Figure 5A, strongly hydrophobic in Figure 5B) and that `recA` assembles into ATP/ssDNA-bound helical filaments *in vivo*.
- **PC2 (`8%` variance) in `deseq2_pca.png`:** Both lower-PC2 samples — `SRR22578514` (`water`, `7.73M` assigned) and `SRR22578523` (`mmc`, `7.88M` assigned) — are the two highest-depth libraries (~10% deeper than the other four at `6.55–7.01M`), so PC2 reflects minor library-depth variation rather than a condition outlier. Mention briefly in the PCA paragraph.
- **Pre-`DESeq2` `rRNA`/`tmRNA` retained (`-t gene`):** `ssrA` (`b2621`, `baseMean = 1,061,711.2`, `log2FC = +0.05`, `padj = 0.833`) and `rnpB` (`b3123`, `baseMean = 172,747.4`, `log2FC = -0.11`, `padj = 0.622`) are confirmed non-DE background ncRNAs.
- **No `Heatmap2` & no ORA/GSEA:** Not required by [slides.pdf](../slides.pdf); `deseq2_sample_distances.png` provides the sample-level distance heatmap.

---

## Verified Clean Metrics (Ground Truth for Quarto Agents)

| Stage / Metric | Verified Value |
| :--- | :--- |
| **Galaxy `DESeq2` version & factor polarity** | `2.11.40.8+galaxy8`; Level 1 = `mmc` (`221: filtered`), Level 2 = `water` (`225: discarded`) → `+log2FC` = up in MMC |
| **Raw & trimmed MultiQC** | `12` files each (`work/qc/`, `work/qc/trimmed/`); raw `7.03–8.39M` pairs, `51–52%` GC, `150 bp`; trimmed `36–150 bp`, all `adapter_content = pass` |
| **`HISAT2` overall alignment** | `99.62–99.77%` (`513`: `99.63%`, `514`: `99.62%`, `515`: `99.63%`, `521`: `99.68%`, `522`: `99.67%`, `523`: `99.77%`) |
| **`featureCounts` assigned (`-t gene -g gene_id -s 2`)** | `90.64–93.41%` (`6.55–7.88M` fragments; `513`: `92.21%`, `514`: `92.62%`, `515`: `92.57%`, `521`: `91.67%`, `522`: `90.64%`, `523`: `93.41%`) |
| **`DESeq2` schema & `NA` breakdown** | `4,651` genes (exact 7 cols on every row); `NA` `log2FC = 44`, `NA` `pvalue = 53`, `NA` `padj = 53` (`0` independent-filtering-only `NA`s); `4,598` tested |
| **Significant DEGs (`padj < 0.05`)** | `|log2FC| > 1`: **`1,577`** (`936` up, `641` down); `|log2FC| > 2`: **`603`** (`463` up, `140` down); `|log2FC| > 0`: **`2,440`** (`1,281` up, `1,159` down) |
| **DEG biotypes (`|log2FC| > 1`)** | `protein_coding`: `1,451` (`92.0%`), `pseudogene`: `58`, `tRNA`: `49`, `ncRNA`: `18`, `rRNA`: `1` |
| **`padj == 0` underflow** | Only `asr` (`b1597`, `baseMean = 20,046.6`, `log2FC = -9.45`, `stat = -42.83`); next smallest nonzero `padj` = `7.05e-119` (`cysW`) |
| **SOS genes** | `recA` `+3.45` (`3.38e-41`), `lexA` `+2.24` (`7.15e-25`), `sulA` `+3.75` (`4.26e-37`), `dinB` `+2.57` (`1.44e-28`), `umuC` `+2.97` (`4.13e-22`), `umuD` `+2.94` (`1.47e-15`) |
| **Other highlighted hits** | `tisB` `+5.93`, `recN` `+5.51`, `dgcZ` `+4.30`, `cspI` `+3.60`, `cysP` `-4.93` (`2.16e-68`), `ydgU` `-8.27` (`4.69e-68`), `ybaT` `-3.96` (`2.52e-105`), `tsuB` `-4.46` (`1.86e-100`) |
| **AF3 `recA` (`P0A7G6`, `353 aa`)** | `pTM = 0.88`, `ranking_score = 0.94`, `fraction_disordered = 0.12`, `has_clash = 0.0`, Cα `pLDDT` mean `87.95` / median `96.05` (`12.44–98.68`); `<70`: `1–4, 25–26, 31, 33–36, 163–164, 330–353` |
| **AF3 `cysP` (`P16700`, `338 aa`)** | `pTM = 0.86`, `ranking_score = 0.89`, `fraction_disordered = 0.07`, `has_clash = 0.0`, Cα `pLDDT` mean `92.11` / median `97.32` (`37.40–98.91`); `<70`: `1–24` only |
| **`deseq2_pca` & `deseq2_pvalue_hist`** | PC1 = `82%`, PC2 = `8%`; clean left peak near `p = 0` (~2,300 genes) with uniform null tail across `0.2–1.0` |
| **Rendered figures (visually checked)** | All 6 composed figures (`volcano`, `fig1`–`fig5`) clean, readable, opaque white background, Okabe-Ito palette |
