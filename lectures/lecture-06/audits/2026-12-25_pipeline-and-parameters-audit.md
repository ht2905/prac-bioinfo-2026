# Pipeline & Parameters Audit — Assignment 06 (*E. coli* K-12 MG1655 MMC vs. Water, `PRJNA910221`)

- **Date:** 2026-12-25
- **Scope:** End-to-end technical audit of the executed Galaxy pipeline, local post-processing scripts, AlphaFold 3 & APBS/PyMOL parameters, screenshots, and Quarto reports for Lecture 06:
  - Reports & guides: [lecture-06_report.qmd](../lecture-06_report.qmd), [lecture-06_report_illustrated.qmd](../lecture-06_report_illustrated.qmd), [workflow-guide.md](../workflow-guide.md), [slides.pdf](../slides.pdf)
  - Scripts: [02_summarize_deseq2.py](../scripts/02_summarize_deseq2.py), [plot_deseq2_figures.py](../scripts/figures/plot_deseq2_figures.py), [render_af3_pymol.py](../scripts/figures/render_af3_pymol.py), [compose_pymol_panels.py](../scripts/figures/compose_pymol_panels.py), [extract_multiqc_figures.py](../scripts/figures/extract_multiqc_figures.py)
  - Artifacts & screenshots: `screenshots/step-{2,4a,5a,6b}*.png`, `work/results/deseq2_annotated.csv`, `work/structures/fold_*/*`, and `work/structures/apbs/*/*.{in,pdb,pqr}`
- **Overall Verdict:** **2 Blockers, 3 Risks.** The core RNA-seq alignment (`HISAT2`), strand-specific gene counting (`featureCounts`), `DESeq2` contrast polarity (`1,577` DEGs, all 6 SOS markers), and AlphaFold 3 monomer predictions are scientifically solid, but PyMOL maps the APBS electrostatic grid onto unprotonated `.pdb` files with `surface_ramp_above_mode = 0` (at `0 M` salt), multiple Galaxy parameter screenshots are mismatched with their captions, `Trimmomatic` ran with inverted operation order (`SLIDINGWINDOW` before `LEADING`/`TRAILING`) and a misreported Galaxy version (`0.42+galaxy1` vs. `0.41`), and `DESeq2` PCA is misdescribed as VST instead of `rlog` while omitting `9` Cook's-distance-filtered genes (`prpBCDE`, `tdcBCDE`, `hmp`).

---

## Blockers

### 1. `[Blocker | High]` APBS electrostatic potential mapped onto unprotonated `.pdb` with `surface_ramp_above_mode = 0` (and `0 M` salt)
- **Location:** [render_af3_pymol.py:48-68](../scripts/figures/render_af3_pymol.py#L48-L68), [render_af3_pymol.py:115-155](../scripts/figures/render_af3_pymol.py#L115-L155), [reca_p0a7g6.in](../work/structures/apbs/reca_p0a7g6/reca_p0a7g6.in), [cysp_p16700.in](../work/structures/apbs/cysp_p16700/cysp_p16700.in)
- **Confidence:** High
- **Evidence:** `pdb2pqr --ff=PARSE --with-ph=7.4` protonates both models (`reca_p0a7g6`: `2,662 → 5,363` atoms, `+2,701` H; `cysp_p16700`: `2,659 → 5,292` atoms, `+2,633` H) and APBS solves the potential grid on those `.pqr` structures. However, `render_af3_pymol.py:115` loads the **unprotonated `pdb_path`** (not `pqr_path`) and leaves PyMOL's `surface_ramp_above_mode` at its default **`0`** (unlike Report 02's `render_pymol_views.py:362-372`, which loads `pqr_path` and sets `surface_ramp_above_mode = 1`). Mapping the `.dx` potential at the bare heavy-atom molecular surface places the surface inside the PQR hydrogen shell right near point charges, distorting local potential magnitudes. Additionally, `pdb2pqr --apbs-input` omits `ion` lines (**`0 M` ionic strength**, unscreened Debye length), exaggerating long-range surface potentials relative to physiological `0.15 M` NaCl.
- **Fix:** Load `pqr_path` for View C in `render_af3_pymol.py`, set `cmd.set("surface_ramp_above_mode", 1)`, add `ion charge +1 conc 0.15 radius 2.0` / `ion charge -1 conc 0.15 radius 2.0` to the APBS input, and re-compose Figures 4–5.

### 2. `[Blocker | Medium]` Multiple Galaxy screenshot-to-caption mismatches across both QMD reports
- **Location:** [lecture-06_report_illustrated.qmd:154-182](../lecture-06_report_illustrated.qmd#L154-L182), [lecture-06_report.qmd:105-107](../lecture-06_report.qmd#L105-L107)
- **Confidence:** High (verified visually against every screenshot PNG)
- **Evidence:**
  - In `lecture-06_report_illustrated.qmd` (`@fig-step4`), **5 of 6 HISAT2 subcaptions describe the wrong screenshot**:
    - `step-4a_hisat2-params-02.png` shows Summary + Advanced options (captioned *"HISAT2 paired-end input options"*).
    - `step-4a_hisat2-params-03.png` shows splice-site penalties (captioned *"HISAT2 alignment summary output"*).
    - `step-4a_hisat2-params-04.png` shows **`Disable spliced alignment: True`** and `minins`/`maxins` (captioned *"HISAT2 scoring and penalty defaults"*).
    - `step-4a_hisat2-params-05.png` shows transcriptome assembly/SAM/reporting options (captioned *"HISAT2 splicing disabled"*).
    - `step-4a_hisat2-params-06.png` shows Additional options (captioned *"HISAT2 output format options"*).
  - In `lecture-06_report_illustrated.qmd` (`@fig-step5`), `-01.png` shows input BAMs, **strand (`Stranded (Reverse)`)**, GTF, **feature type (`gene`)**, and **gene ID (`gene_id`)**; `-02.png` shows paired-end fragment options (not strand); `-03.png` shows only collapsed Advanced/Additional sections (captioned *"Feature type and gene identifier options"*).
  - In `lecture-06_report.qmd` (`@fig-hisat-fc`), `step-4a_hisat2-params-01.png` is captioned *"strand and splicing settings"* (splicing is in `-04.png`), and `step-5a_featurecounts-params-02.png` is captioned *"paired-end and strand options"* (strand is in `-01.png`).
- **Fix:** Align every subcaption to the exact UI controls visible in each image, and in `lecture-06_report.qmd` swap in `-04.png` / `-01.png` or update the two captions.

---

## Risks

### 3. `[Risk | High]` `Trimmomatic` operation order is inverted (`SLIDINGWINDOW` before `LEADING`/`TRAILING`) and Galaxy version is misreported
- **Location:** [step-2_trimmomatic-params-01.png](../screenshots/step-2_trimmomatic-params-01.png) – [04.png](../screenshots/step-2_trimmomatic-params-04.png), [lecture-06_report.qmd:95](../lecture-06_report.qmd#L95), [lecture-06_report_illustrated.qmd:113,129](../lecture-06_report_illustrated.qmd#L113), [workflow-guide.md:148,161-165,176](../workflow-guide.md#L161-L165)
- **Confidence:** High
- **Evidence:**
  - **Inverted order:** Galaxy ran `1: SLIDINGWINDOW:4:15` → `2: LEADING:3` → `3: TRAILING:3` → `4: MINLEN:36`. Because Trimmomatic applies operations strictly sequentially, putting `SLIDINGWINDOW` before `LEADING` allows a low-quality 5' tip (`Q < 3`) to fail the first 4-bp window and discard the entire read instead of clipping leading bases first (and makes `TRAILING:3` largely redundant after `SLIDINGWINDOW:4:15`). High raw base quality (`>98.3% ≥ Q20`, `98.94–99.35%` surviving pairs) kept practical read loss small, but the order is reversed compared to standard practice and Report 1 (`LEADING → TRAILING → SLIDINGWINDOW → MINLEN`).
  - **Version mismatch:** Galaxy executed **`Trimmomatic 0.42+galaxy1`** (`step-2_trimmomatic-params-01.png`), whereas both QMDs and `workflow-guide.md` cite **`Trimmomatic 0.41`** (the local `mamba` `ngs` version used to rebuild the 12-file MultiQC).
- **Fix:** Report Galaxy `Trimmomatic 0.42+galaxy1` (and local `0.41` for the rebuilt MultiQC) in prose, and fix the `LEADING`/`TRAILING` → `SLIDINGWINDOW` order in `workflow-guide.md` for future runs.

### 4. `[Risk | Medium]` `DESeq2` PCA transform is misstated (`VST` vs. `rlog`) and `9` Cook's-distance outlier genes are omitted
- **Location:** [step-6b_deseq2-params-03.png](../screenshots/step-6b_deseq2-params-03.png), [lecture-06_report.qmd:153-155](../lecture-06_report.qmd#L153-L155), [deseq2_annotated.csv](../work/results/deseq2_annotated.csv)
- **Confidence:** High
- **Evidence:**
  - `lecture-06_report.qmd:153` states *"Variance-stabilized PCA..."*, but Galaxy `DESeq2 2.11.40.8+galaxy8` (`step-6b_deseq2-params-03.png`) explicitly uses **`rlog` for `≤ 30` samples** (`n = 6` here; VST is only used when `n > 30`).
  - `lecture-06_report.qmd:155` accounts for only `44` of `53` `NA` `padj` genes (*"44 with NA log2FoldChange from all-zero counts; 0 removed solely by independent filtering"*). The remaining **`9` genes** are highly expressed `protein_coding` genes removed by DESeq2's default Cook's-distance outlier filter (`Turn off outliers filtering = No`):
    - Complete propionate-catabolism operon **`prpBCDE`** (`b0331`, `b0333–b0335`; `baseMean` `2,000.5–6,440.4`, `log2FC` `-0.58` to `-4.37`)
    - Complete anaerobic threonine/serine dehydratase operon **`tdcBCDE`** (`b3114–b3117`; `baseMean` `991.9–2,282.8`, `log2FC` `+0.64` to `+4.34`)
    - Nitric oxide dioxygenase **`hmp`** (`b2552`; `baseMean` `2,608.5`, `log2FC` `+0.87`)
    Filtering two entire operons indicates a replicate-level count outlier in one sample.
- **Fix:** Replace *"Variance-stabilized PCA"* with *"`rlog`-transformed PCA"* and explicitly report the `9` Cook's-distance-filtered genes (`prpBCDE`, `tdcBCDE`, `hmp`) in the `53` `NA` breakdown.

### 5. `[Risk | Low]` Minor technical inaccuracies in PyMOL surface type, CysP signal-peptide boundary, and `pLDDT` rounding
- **Location:** [lecture-06_report.qmd:123,220,227,237](../lecture-06_report.qmd#L123), [render_af3_pymol.py:88](../scripts/figures/render_af3_pymol.py#L88), [workflow-guide.md:308](../workflow-guide.md#L308)
- **Confidence:** High
- **Evidence:**
  - `lecture-06_report.qmd:123` calls View B the *"solvent-accessible surface"*, but `render_af3_pymol.py:88` sets `surface_solvent = 0` (**molecular / solvent-excluded Connolly surface**, not SAS).
  - CysP's signal peptide (`MAVNLLKKNSLALVASLLLAGHVQA|TELLN`) spans residues **`1–25`** (cleaved after `Ala25`, which has `pLDDT = 80.55`); `1–24` is only the `pLDDT < 70` span.
  - Exact median C$\alpha$ `pLDDT` of CysP is `97.315` (`workflow-guide.md:308` prints `97.31` via round-half-to-even; both QMDs print `97.32`).
- **Fix:** Change *"solvent-accessible surface"* to *"molecular surface"*, distinguish the `1–25` signal peptide from the `1–24` low-`pLDDT` span, and harmonize `97.32` across docs.

---

## Verify / Possibly Intentional

- **Unshrunken `DESeq2` `log2FC` (`lfc_shrinkage_type = none`) & `alpha_ma = 0.1`:** Intentionally preserves Galaxy's 7-column schema and Wald `stat`, and the report explicitly diagnoses low-count unshrunken inflation (`ompG`–`matA`, `baseMean < 20`) in the MA plot. Keeping `alpha = 0.1` vs. `0.05` had zero effect on `padj` because `0` genes were dropped by independent filtering.
- **Full-length `cysP` precursor & monomeric `recA`:** Appropriately disclosed with biological caveats (uncleaved signal peptide and *in vivo* RecA nucleoprotein filament).
- **Local `FastQC` / `MultiQC` rebuild:** Necessary workaround for Galaxy `MultiQC 1.35+galaxy8` collapsing post-FastQC flattened paired collections into 2 rows; downstream Galaxy alignment, counting, and `DESeq2` were unaffected.

---

## Verified Clean

- **HISAT2 & `featureCounts` bacterial parameters:** Verified directly in screenshots — `HISAT2 2.2.3+galaxy1` (`Reverse (RF)`, `--no-spliced-alignment = True`, `minins = 0`, `maxins = 500`, `99.62–99.77%` overall alignment); `featureCounts 2.1.1+galaxy4` (`-s 2`, `-t gene`, `-g gene_id`, paired-end fragments, `-B`, `-C`, `90.64–93.41%` assigned).
- **`DESeq2` factor polarity & counts:** Factor level 1 = `mmc` (`221: filtered`), level 2 = `water` (`225: discarded`); `4,651` genes (`4,598` tested), `1,577` DEGs (`936` up, `641` down) at `padj < 0.05`, `|log2FC| > 1`; all 6 canonical SOS markers (`recA`, `sulA`, `dinB`, `lexA`, `umuC`, `umuD`) and background `ssrA`/`rnpB` stability verified against [deseq2_annotated.csv](../work/results/deseq2_annotated.csv).
- **AF3 scores & APBS grid spacing:** `recA` (`pTM = 0.88`, mean `87.95`, median `96.05`, `0` clashes) and `cysP` (`pTM = 0.86`, mean `92.11`, median `97.315`, `0` clashes) verified directly from `model_0.cif` and `summary_confidences_0.json`; `pdb2pqr --apbs-input` fine-grid spacings are `0.47–0.55 Å`.
