# Audit — Lecture 06 Results & Pipeline (Pre-Quarto PDF Submission)

- **Date:** 2026-12-22
- **Scope:** End-to-end audit of `lectures/lecture-06/` deliverables before drafting the Quarto PDF report:
  - [workflow-guide.md](../workflow-guide.md), [slides.pdf](../slides.pdf), [chosen-srr.md](../chosen-srr.md)
  - Scripts: [01_fetch_ena.sh](../scripts/01_fetch_ena.sh), [02_summarize_deseq2.py](../scripts/02_summarize_deseq2.py), [plot_deseq2_figures.py](../scripts/figures/plot_deseq2_figures.py), [render_af3_pymol.py](../scripts/figures/render_af3_pymol.py), [compose_pymol_panels.py](../scripts/figures/compose_pymol_panels.py)
  - Results: `work/results/deseq2_results.tsv`, `work/results/deseq2_annotated.csv`, all 6 composed figures in `work/results/figures/`, AF3 outputs (`fold_reca_p0a7g6/`, `fold_cysp_p16700/`), APBS inputs/logs (`work/structures/apbs/`), and `screenshots/` inventory (40 PNGs).
- **Overall Verdict:** **Ready for Quarto PDF drafting (0 data blockers).** All `DESeq2` counts, diagnostic plots (`PC1 = 82%`), `HISAT2` alignment (`99.62–99.77%`), `featureCounts` assignment (`90.64–93.41%`), Top 10 / SOS statistics, AlphaFold3 `pLDDT`/`pTM` metrics, and **both 12-file raw & trimmed MultiQC reports** are verified locally. **6 minor Risks** remain (2 Medium, 4 Low) — purely report-writing/caption accuracy notes.

---

## Findings (Ranked)

### 1. `[Resolved]` Galaxy raw (`77`) & trimmed (`157`) MultiQC reports replaced with exact 12-file local reports
- **Location:** `work/qc/l06_multiqc_report.html` (raw), `work/qc/trimmed/l06_trimmed_multiqc_report.html` (trimmed), documented in [workflow-guide.md](../workflow-guide.md)
- **Confidence:** High (verified exact single-read parity with Galaxy `Trimmomatic 0.41` output: `SRR22578513` = `7,360,656` pairs, `SRR22578521` = `7,538,299` pairs)
- **Summary:** The two collapsed Galaxy MultiQC directories (`galaxy_raw/`, `galaxy_trimmed/`) were trashed. Both raw and post-trim QC now have complete 12-file local `FastQC` + `MultiQC v1.35` reports (`98.94–99.35%` both surviving across all 6 pairs). The root cause and fix (flatten FASTQ paired collection *before* `FastQC`, not after) are documented in [workflow-guide.md](../workflow-guide.md). The green completed Galaxy History screenshot is also saved at [step-0_galaxy-history-overview.png](../screenshots/step-0_galaxy-history-overview.png) (40 screenshots total).

### 2. `[Risk | Medium]` CysP N-terminal signal peptide described as a "helix", contradicting Figure 5 Panel A
- **Location:** [workflow-guide.md:276](../workflow-guide.md#L276), [workflow-guide.md:315](../workflow-guide.md#L315), [fig5_cysp_pymol_3views.png](../work/results/figures/fig5_cysp_pymol_3views.png), [step-9b_af3-result-cysp-p16700.png](../screenshots/step-9b_af3-result-cysp-p16700.png)
- **Confidence:** High (visually inspected both rendered PNGs side by side)
- **Evidence:**
  - `workflow-guide.md:315` calls CysP residues `1–24` *"a hydrophobic orange low-`pLDDT` **helix** projecting from the rigid two-lobe Venus-flytrap core."*
  - In AlphaFold Server's Mol* viewer (`step-9b_af3-result-cysp-p16700.png`), residues `1–24` appear as a loose orange **helical coil**, whereas **PyMOL** (`fig5_cysp_pymol_3views.png`, Panel A) assigns them as **loop/coil** (thin straight gray ribbon).
  - Also, `workflow-guide.md` mentions `1–24` (the `< 70` `pLDDT` residues verified from `model_0.cif`), while the `MAVNLLKKNSLALVASLLLAGHVQA` motif up to the classic `A-X-A` signal-peptidase motif spans 25 residues — double-check the exact signal-peptide boundary on UniProt `P16700` Features before citing the cleavage site in prose.
- **Fix:** In the Quarto report, describe CysP `1–24` accurately: *low-`pLDDT` N-terminal periplasmic signal peptide (modeled as a loose orange helical coil in AF3, assigned as loop/coil by PyMOL DSSP in Figure 5A, and strongly hydrophobic in Figure 5B).*

### 3. `[Risk | Medium]` Hydrophobicity colorbar uses linear spacing for a rank-spaced `color_h.py` palette
- **Location:** [compose_pymol_panels.py:29-36](../scripts/figures/compose_pymol_panels.py#L29-L36), [compose_pymol_panels.py:118-123](../scripts/figures/compose_pymol_panels.py#L118-L123) vs. [color_h.py:39-58](../lectures/lecture-02-03/scripts/color_h.py#L39-L58)
- **Confidence:** High (verified exact RGB definitions and Eisenberg 1984 values)
- **Evidence:** `color_h.py` assigns 20 evenly spaced color steps by **rank** (e.g., `Arg = -2.53` at index 0, `Thr = -0.05` at index 8/19 ≈ `0.42`, `Ile = +1.38` at index 19/19), whereas `compose_pymol_panels.py` places `Thr/neutral (~0)` at `0.5` on a linear `Normalize(vmin=-2.53, vmax=1.38)` scale (where `0.0` sits at fraction `0.647`). The visual red–white–cyan polarity is completely right, so it won't mislead qualitatively, but the numerical tick placement is slightly approximate.
- **Fix:** Either label the colorbar qualitatively (`Hydrophilic (Arg)` → `Neutral` → `Hydrophobic (Ile)`) without implying exact linear tick positions, or note *"Eisenberg (1984) normalized consensus scale (rank-ordered palette via PyMOL `color_h.py`)"* in the figure caption.

### 4. `[Risk | Low]` `fig1_ma_expression_bias.png` minor label touch on `rnpB`
- **Location:** [plot_deseq2_figures.py:194](../scripts/figures/plot_deseq2_figures.py#L194), [fig1_ma_expression_bias.png](../work/results/figures/fig1_ma_expression_bias.png)
- **Confidence:** High (visually inspected rendered PNG)
- **Evidence:** The top of the `rnpB` annotation (`xytext=(-10, -17)`) very slightly touches the dashed `log2FC = -1` threshold line.
- **Fix:** Shift `rnpB` slightly down (e.g., `xytext=(-10, -22)`) if re-running figures before Quarto compilation.

### 5. `[Risk | Low]` `workflow-guide.md` Step 6a differs slightly from the actual Galaxy run (`filtered` + `discarded`)
- **Location:** [workflow-guide.md:208-211](../workflow-guide.md#L208-L211) vs. [step-6b_deseq2-params-01.png](../screenshots/step-6b_deseq2-params-01.png)
- **Confidence:** High (visually inspected screenshot)
- **Evidence:** `workflow-guide.md` describes running `Filter collection` **twice** (using `srr-mmc.txt` and `srr-water.txt`). In the actual Galaxy screenshot (`DESeq2 2.11.40.8+galaxy8`), you used the cleaner single-pass approach: Factor level 1 (`mmc`) = `221: dataset 216 and collection 200 (filtered)`, Factor level 2 (`water`) = `225: dataset 216 and collection 200 (discarded)`.
- **Fix:** Describe the actual single-pass `filtered` (`mmc`) / `discarded` (`water`) split in the Quarto Methods section so prose matches the embedded screenshot. Also cite the exact tool version shown (`2.11.40.8+galaxy8`).

### 6. `[Risk | Low]` APBS default parameters (0 M ionic strength & absolute path in `.in`)
- **Location:** [render_af3_pymol.py:48-68](../scripts/figures/render_af3_pymol.py#L48-L68), `work/structures/apbs/*/*.in`
- **Confidence:** High (read both `.in` and `.log` files)
- **Evidence:** `pdb2pqr --ff=PARSE --with-ph=7.4 --apbs-input` ran cleanly for both proteins (no repair needed; 353 aa / 2,662 atoms for RecA, 338 aa / 2,659 atoms for CysP), but the generated APBS `.in` files use `lpbe` with `pdie 2.0`, `sdie 78.54`, `temp 298.15 K`, and **no explicit `ion` concentration** (0 M salt; standard `pdb2pqr` default), plus an absolute output path for `write pot dx`.
- **Fix:** Report exact APBS settings (`PARSE` force field, `pH 7.4`, `lpbe`, `pdie = 2.0`, `sdie = 78.54`, `298.15 K`, default 0 M ionic strength) in the Methods section for transparency.

### 7. `[Risk | Low]` 1 duplicate gene symbol (`insI2`) in `deseq2_annotated.csv`
- **Location:** `work/results/deseq2_annotated.csv`
- **Confidence:** High (checked programmatically)
- **Evidence:** `4,651` unique `gene_id` rows map to `4,650` unique `gene_symbol` values because **`insI2`** appears twice in RefSeq `genomic.gtf` (two insertion-sequence loci). Neither copy is in the Top 10, SOS list, or any plot label, so `plot_deseq2_figures.py`'s `by_sym` lookup is unaffected for all plotted genes.
- **Fix:** No action required unless writing new Quarto R/Python code that joins by `gene_symbol` instead of `gene_id`. Always join on `gene_id`.

---

## Verify / Possibly Intentional

- **Unshrunken `log2FoldChange` in `DESeq2` (`lfc_shrinkage_type = none`):** Intentional so `stat` is retained and Galaxy's 7-column schema is preserved. This explains why Top 10 Up by `log2FC` (`ompG` to `matA`) all sit at low `baseMean` (`7.3–18.0`), and why choosing `recA` (`baseMean = 34,325.7`, `log2FC = +3.45`, `padj = 3.38e-41`) instead of `ompG` for AlphaFold3 is scientifically stronger. Make sure the Quarto report explicitly notes this rationale when presenting the required Top 10 Up table.
- **Single-chain AF3 monomers & full-length `cysP` precursor:** Intentional and well-suited for the assignment, provided the report explicitly notes that (a) RecA forms ATP/ssDNA-bound helical filaments *in vivo* (explaining the flexible N-term arm and disordered C-term tail `330–353`), and (b) CysP was modeled with its uncleaved N-terminal signal peptide (`1–24`).
- **No `Heatmap2`:** Intentional — not required by [slides.pdf](../slides.pdf), and `DESeq2`'s built-in diagnostic PDF includes a sample distance heatmap (once exported from Galaxy per Blocker #1).

---

## Verified / Clean Checks

- **Previous audit remediation ([2026-12-20_workflow-guide-audit.md](2026-12-20_workflow-guide-audit.md)):** All 5 earlier findings (ssrA/rnpB attribution, `lfc_shrinkage_type = none` warning, strandedness denominators & `GB`/`GiB` units, AF3 `50–70` `pLDDT` band & oligomerization caveat, `Per-Base Content` table column) are resolved in the current `workflow-guide.md`.
- **`DESeq2` raw & annotated outputs:** `4,651` lines, exact 7-column schema on every row, `53` `NA` `padj` (`44` `NA` `log2FC`), `4,598` valid tested genes.
  - DEGs (`padj < 0.05`, `|log2FC| > 1`): **`1,577`** (`936` up, `641` down) — exact match to `volcano_mmc_vs_water`, `fig1`, and `fig3`.
  - DEGs (`padj < 0.05`, `|log2FC| > 2`): **`603`** (`463` up, `140` down).
  - Magnitude tiers: `2×–4×` (`473` up / `501` down), `4×–16×` (`350` / `129`), `>16×` (`113` / `11`).
  - Biotypes: `protein_coding` (`1,451`, `92.0%`), `pseudogene` (`58`, `3.7%`), `tRNA` (`49`, `3.1%`), `ncRNA` (`18`, `1.1%`), `rRNA` (`1`, `0.1%`).
  - Underflow: only `asr` (`b1597`, `baseMean = 20,046.6`, `log2FC = -9.45`, `stat = -42.83`, `padj = 0.0`); next smallest nonzero `padj` is `cysW` (`7.05e-119`).
  - Background ncRNAs verified non-DE: `ssrA` (`b2621`, `baseMean = 1,061,711.2`, `log2FC = +0.05`, `padj = 0.833`), `rnpB` (`b3123`, `baseMean = 172,747.4`, `log2FC = -0.11`, `padj = 0.622`).
- **SOS gene table & key Top 10 genes:** All values (`recA +3.45`, `lexA +2.24`, `sulA +3.75`, `dinB +2.57`, `umuC +2.97`, `umuD +2.94`, `tisB +5.93`, `recN +5.51`, `cysP -4.93`, `asr -9.45`, `ydgU -8.27`) match `deseq2_annotated.csv` exactly.
- **`DESeq2` factor polarity:** Confirmed in `step-6b_deseq2-params-01.png` — `mmc` is Factor Level 1, `water` is Factor Level 2, so positive `log2FC` = upregulated in mitomycin C.
- **AlphaFold3 metrics (`model_0.cif` & `summary_confidences_0.json`):**
  - `recA` (`P0A7G6`, `353` Cα): `pTM = 0.88`, `ranking_score = 0.94`, `fraction_disordered = 0.12`, `has_clash = 0.0`, `mean = 87.95`, `median = 96.05`, `min–max = 12.44–98.68`; `>90`: `262` (`74.2%`), `70–90`: `54` (`15.3%`), `50–70`: `14` (`4.0%`), `<50`: `23` (`6.5%`); low `<70` residues: `1–4`, `25–26`, `31`, `33–36`, `163–164`, `330–353`.
  - `cysP` (`P16700`, `338` Cα): `pTM = 0.86`, `ranking_score = 0.89`, `fraction_disordered = 0.07`, `has_clash = 0.0`, `mean = 92.11`, `median = 97.31`, `min–max = 37.40–98.91`; `>90`: `284` (`84.0%`), `70–90`: `30` (`8.9%`), `50–70`: `4` (`1.2%`), `<50`: `20` (`5.9%`); low `<70` residues: `1–24`.
- **Visual inspection of all 6 figures (`work/results/figures/*.png`):** Clean typography, opaque white canvas, Okabe-Ito colorblind-safe palette, no clipping or severe overlaps (`rnpB` tiny touch noted above).
- **Assignment deliverables (`slides.pdf`):** All Slide 4 questions and Slide 5 items (Top 10 up/down, SOS activation, 2 AF3 structures, structure analysis, 3-view PyMOL visualization) are covered.
- **Galaxy `HISAT2` MultiQC (`work/align/multiqc_hisat2_stats.tabular`):** All 6 SRRs present — overall alignment rate **`99.62–99.77%`** (`SRR22578513`: `99.63%`, `514`: `99.62%`, `515`: `99.63%`, `521`: `99.68%`, `522`: `99.67%`, `523`: `99.77%`).
- **Galaxy `featureCounts` MultiQC (`work/counts/multiqc_featurecounts_stats.tabular`):** All 6 SRRs present — assigned fragments **`6.55M–7.88M`** (**`90.64–93.41%`**: `513`: `92.21%`, `514`: `92.62%`, `515`: `92.57%`, `521`: `91.67%`, `522`: `90.64%`, `523`: `93.41%`).
- **Galaxy `DESeq2` diagnostic PDF (`work/results/deseq2_plots.pdf`, split into `work/results/figures/deseq2/*.{pdf,png}`):**
  - **PCA (`deseq2_pca`):** **PC1 = `82%` variance** cleanly separates `water` vs. `mmc`; **PC2 = `8%` variance** (worth noting briefly: `SRR22578514` and `SRR22578523` sit lower on PC2 around `−7` vs. `+2.5` to `+3.8` for the other 4 samples, tiny compared to the `82%` treatment effect).
  - **Sample-to-sample distances (`deseq2_sample_distances`):** Clean two-block hierarchical clustering (`water` 3×3 vs. `mmc` 3×3).
  - **Dispersion estimates (`deseq2_dispersion`):** Textbook decreasing parametric curve converging near `~0.03` at high counts.
  - **p-value histogram (`deseq2_pvalue_hist`):** Strong enrichment near `0` (~2,300 genes) with a flat uniform tail across `0.2–1.0`.
  - **MA plot (`deseq2_ma_plot`):** Consistent with our custom `fig1_ma_expression_bias.png`.
