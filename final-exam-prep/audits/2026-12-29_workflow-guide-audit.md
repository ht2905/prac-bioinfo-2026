# Workflow Guide Audit — BT338IU Final Exam (*E. coli* Ciprofloxacin vs. Water, `PRJNA910221`)

- **Date:** 2026-12-29
- **Scope:** Technical, requirements, and script-compatibility audit of [workflow-guide.md](../workflow-guide.md) against [final-exam-requirements.md](../final-exam-requirements.md), [pymol_presets.py](../pymol_presets.py), [pymol-presets_cheatsheet.md](../pymol-presets_cheatsheet.md), [slides.pdf](../../lectures/lecture-06/slides.pdf), [02_summarize_deseq2.py](../../lectures/lecture-06/scripts/02_summarize_deseq2.py), [render_af3_pymol.py](../../lectures/lecture-06/scripts/figures/render_af3_pymol.py), [compose_pymol_panels.py](../../lectures/lecture-06/scripts/figures/compose_pymol_panels.py), local RefSeq `GCF_000005845.2` `genomic.gtf`, and live ENA Portal API metadata (`PRJNA910221`).
- **Overall Verdict:** **2 Blockers, 4 Risks.** The RNA-seq accessions, GTF invariants, and Galaxy parameter fixes (Steps 0–6) are verified and sound, but the Step 10 PyMOL copy-paste recipe will silently produce corrupted figures due to an object-name mismatch and dual-surface overlay, `p_apbs` silently loads stale `.dx` files on re-runs, the exam date/venue in `workflow-guide.md` is outdated (Dec 26 vs. rescheduled **Wed Dec 30, 13:00 ICT, Room A1.603**), and reusing `02_summarize_deseq2.py` as-is drops the `|log2FC|` tie-breaker for `padj == 0` ties.

---

## Blockers

### 1. `[Blocker | High]` Step 10 PyMOL copy-paste recipe has an object-name mismatch and dual-surface overlay bug
- **Location:** [workflow-guide.md:265-275](../workflow-guide.md#L265-L275), [pymol_presets.py:69-74,399-403](../pymol_presets.py#L69-L74), [pymol-presets_cheatsheet.md:30-39](../pymol-presets_cheatsheet.md#L30-L39)
- **Confidence:** High
- **Evidence:**
  1. Launching PyMOL with `pymol -r final-exam/pymol_presets.py path/to/model_0.cif` loads the CIF under the filename stem **`model_0`**, not `my_prot`.
  2. `_default_obj(obj)` ([pymol_presets.py:69-74](../pymol_presets.py#L69-L74)) returns any non-empty string without verifying that `obj` exists in `cmd.get_object_list("(all)")`.
  3. Executing the recipe verbatim runs `p_plddt` (colors `model_0` by `pLDDT`), then `p_3views my_prot, final-exam/fig_my_prot` — which sends all `hide`/`show`/`color` calls to nonexistent `my_prot` while `model_0` stays visible in `pLDDT` colors, silently saving the **`pLDDT` cartoon** as both `_secondary.png` and `_hydrophobic.png`.
  4. Even if the user passes `model_0` to `p_3views`, running `p_apbs my_prot, path/to/model_0.cif` deletes only `my_prot` and loads `my_prot.pqr` as `my_prot`, **leaving `model_0` still visible as the hydrophobicity surface**. Running `p_apply` + `p_shot` then renders `model_0` (hydrophobicity) and `my_prot` (APBS electrostatic) **superimposed/z-fighting** in `_electrostatic.png`.
- **Fix:** Use one consistent object name across all commands (e.g., pass `model_0` to both `p_3views` and `p_apbs`, or rename the loaded CIF with `set_name model_0, my_prot` first). In [pymol_presets.py](../pymol_presets.py), assert `obj in cmd.get_object_list("(all)")` inside `_default_obj()` so mistyped object names fail fast, and have `p_apbs` hide/disable other polymer objects before calling `p_esp`.

### 2. `[Blocker | Medium]` `p_apbs` silently loads a stale `.dx` grid on any re-run with the same protein name
- **Location:** [pymol_presets.py:394-397](../pymol_presets.py#L394-L397), [workflow-guide.md:290](../workflow-guide.md#L290)
- **Confidence:** High (verified against [reca_p0a7g6.in](../../lectures/lecture-06/results/structures/apbs/reca_p0a7g6/reca_p0a7g6.in), which emits `write pot dx .../reca_p0a7g6.pqr`)
- **Evidence:** `pdb2pqr --apbs-input` configures APBS to write `{name}.pqr.dx`. On run #1, `p_apbs` renames `{name}.pqr.dx` → `{name}.dx`. On any second run with the same `name` (e.g., after changing `ph`/`salt` or troubleshooting), `work` contains both the old `{name}.dx` and the new `{name}.pqr.dx`. Because `'d' < 'p'`, `sorted(work.glob("*.dx"))[0]` selects the **old `{name}.dx`**, `dx_files[0] != dx_path` evaluates to `False`, and PyMOL silently loads the stale potential grid.
- **Fix:** Delete existing `*.dx` files in `work` before invoking `apbs` (or explicitly move `work / f"{name}.pqr.dx"` with `.replace(dx_path)`).

---

## Risks

### 3. `[Risk | High]` Exam date, venue, and pre-exam checklist are outdated relative to `final-exam-requirements.md`
- **Location:** [workflow-guide.md:11,25,29-30,299](../workflow-guide.md#L11), [final-exam-requirements.md:10-12,22-26](../final-exam-requirements.md#L10-L12)
- **Confidence:** High
- **Evidence:** `workflow-guide.md` still lists **Saturday, December 26, 2026, 13:00 ICT** in four places (`lines 11, 25, 29-30, 299`) and omits the room and laptop/arrival checklist. The Dec 29 announcement in `final-exam-requirements.md` rescheduled the exam to **Wednesday, December 30, 2026, 13:00 ICT** in **Room A1.603**, and requires bringing a **fully charged laptop**, arriving on time, and verifying Galaxy access beforehand.
- **Fix:** Update all four dates in `workflow-guide.md` to **Wednesday, December 30, 2026, 13:00 ICT**, add **Room A1.603**, and include the pre-exam checklist from `final-exam-requirements.md`.

### 4. `[Risk | Medium]` Reusing `02_summarize_deseq2.py` as-is drops the `|log2FC|` tie-breaker, biotype filter, and CIP target checks
- **Location:** [workflow-guide.md:218,230-233](../workflow-guide.md#L218), [02_summarize_deseq2.py:34,114,124-127](../../lectures/lecture-06/scripts/02_summarize_deseq2.py#L114)
- **Confidence:** High
- **Evidence:**
  - `workflow-guide.md:230` states Top 10 Up/Down tables should be sorted by `padj` with a **`|log2FC|` tie-breaker** and verified `protein_coding`. However, `02_summarize_deseq2.py:114` sorts only by `(math.isnan(r["padj"]), r["padj"])`. Under CIP's massive SOS response, genes underflowing to `padj = 0.0` (or sharing identical `padj`) will remain in **genomic `b####` order** instead of `|log2FC|` order.
  - `02_summarize_deseq2.py` does not filter `protein_coding` for Top 10, does not print the extra CIP targets (`gyrA`, `gyrB`, `parC`, `parE`, `topA`) or `ssrA`/`rnpB` required by `lines 231-233`, and editing it in-place would mutate Lecture 06's script.
- **Fix:** Copy `02_summarize_deseq2.py` to `final-exam/scripts/summarize_deseq2_cip.py`, update the sort key to `(math.isnan(r["padj"]), r["padj"], -abs(r["log2FoldChange"]))`, integrate the 3-way `NA` `padj` breakdown, add the CIP drug-target and `ssrA`/`rnpB` lookup table, and filter/flag non-`protein_coding` genes explicitly.

### 5. `[Risk | Medium]` Manual APBS `dime` adjustments cannot be re-run through `p_apbs`
- **Location:** [workflow-guide.md:290](../workflow-guide.md#L290), [pymol_presets.py:369-391](../pymol_presets.py#L369-L391)
- **Confidence:** High
- **Evidence:** `workflow-guide.md:290` advises bumping `dime` (e.g., `161 → 193 → 225`) if fine-grid spacing exceeds `0.50 Å`, and `pymol_presets.py:390` warns *"increase dime in .in"*. Because `p_apbs` unconditionally regenerates `{name}.in` via `pdb2pqr --apbs-input`, calling `p_apbs` again overwrites any manual `dime` edit (and triggers Blocker #2).
- **Fix:** Document running `mamba run -n sbvs apbs <name>.in` directly inside `.scratch/apbs_exam/<name>/` after editing `dime` (then loading the new `.dx` via `p_esp`), or add an optional auto-bump loop inside `p_apbs` when `max(spacings) > 0.50`.

### 6. `[Risk | Low]` Minor parameter & reuse gaps (`alpha_ma`, `p_plddt` boundary, `compose_pymol_panels.py`, `SRR22578535` gap)
- **Location:** [workflow-guide.md:205,274,277,309](../workflow-guide.md#L205), [pymol_presets.py:224-228](../pymol_presets.py#L224-L228), [compose_pymol_panels.py:21-56](../../lectures/lecture-06/scripts/figures/compose_pymol_panels.py#L21-L56)
- **Confidence:** High
- **Evidence:**
  - **`DESeq2` `alpha_ma = 0.1` (`workflow-guide.md:205`):** Galaxy passes `alpha_ma` to `results(dds, alpha = alpha_ma)` for independent-filtering optimization. Unlike MMC (`0` filtered), CIP's broader expression shifts and shallower `SRR22578533` may trigger non-zero independent filtering; setting `alpha_ma = 0.05` aligns optimization with the `padj < 0.05` cutoff.
  - **`p_plddt` boundary (`pymol_presets.py:225-228`):** `lo` counts `50 < v <= 70` and colors `b <= 70` yellow, whereas `low_resis` collects `v < 70` (minor mismatch if a residue has exact `pLDDT == 70.00`).
  - **`compose_pymol_panels.py` (`workflow-guide.md:277`):** Hardcodes Lecture 06 directories, `reca_p0a7g6`/`cysp_p16700`, `mode='rank'` (`color_h.py`), and `±5 kBT/e` limits — it must be copied and adapted for CIP targets (and updated if using `cont` hydrophobicity or `±10 kBT/e`). Also, `workflow-guide.md:274` reloads `.dx` from disk unnecessarily right after `p_apbs` already loaded it (`p_esp my_prot, , 5, 1` reuses the loaded map).
  - **`SRR22578535` trap (`workflow-guide.md:309`):** ENA confirms `SRR22578535` (`GSM6806888`) is **tetracycline replicate 2**, sitting numerically between CIP replicates `534` and `536`. Gotcha #2 warns against MMC (`521–523`) but should also warn not to enter `533–535`.
- **Fix:** Set `alpha_ma = 0.05` in Galaxy `DESeq2` (or confirm `ind_filt == 0`), make `p_plddt` consistent (`< 70` vs `<= 70`), note that `compose_pymol_panels.py` requires copying/adapting, and add the `SRR22578535` warning to Gotcha #2.

---

## Verify / Possibly Intentional

- **Completing Steps 0–10 at home vs. instructor minimum (Steps 0–7):** `final-exam-requirements.md` only requires finishing through DEGs beforehand; pre-running AlphaFold 3 and PyMOL at home is a sound buffer, and the guide retains an exam-day fallback in case the exam prompt mandates specific genes.
- **Unshrunken `DESeq2` `log2FC` (`lfcShrink = none`):** Intentionally preserves Galaxy's 7-column output (`stat` column) while instructing an explicit `baseMean < 20` inflation check.
- **Local tool readiness:** Verified `format-docx` (`/home/ht2905/.local/bin/format-docx`) and `mamba` `sbvs` binaries (`pymol`, `pdb2pqr`, `apbs`) are installed and accessible.

---

## Verified Clean

- **ENA Portal API metadata (`PRJNA910221`):** Verified all 6 accessions (`SRR22578513–15` water; `SRR22578533`, `534`, `536` ciprofloxacin), GEO IDs (`GSM6806890–92`, `GSM6806869–71`), `PAIRED` `Illumina HiSeq 2500` layout, read counts, base counts, and total gzipped size (`5,760,680,139` bytes = `5.76 GB` / `5.37 GiB`).
- **RefSeq `GCF_000005845.2` files & GTF invariants:** Verified local `.fna` and `genomic.gtf` exist; verified all feature counts (`4,651` `gene`, `4,290` `protein_coding`, `145` `pseudogene`, `107` `ncRNA`, `86` `tRNA`, `22` `rRNA`, `1` `other`, `4,340` `CDS`, `216` `exon`), duplicate `insI2` (`b4708`, `b1404`), and all 17 cited gene IDs (`recA`, `lexA`, `sulA`, `dinB`, `umuC`, `umuD`, `recN`, `tisB`, `dinQ`, `yebG`, `gyrA`, `gyrB`, `parC`, `parE`, `topA`, `ssrA`, `rnpB`).
- **Galaxy RNA-seq pipeline parameters (Steps 1–6):** Flatten-before-FastQC, `Trimmomatic` order (`LEADING:3 → TRAILING:3 → SLIDINGWINDOW:4:15 → MINLEN:36`), `HISAT2` (`Reverse (RF)`, `--no-spliced-alignment = True`), `featureCounts` (`-s 2`, `-t gene`, `-g gene_id`, PE fragments, `-B`, `-C`), `DESeq2` polarity (`cip` first, `water` second), and `rlog` PCA description (`n = 6 ≤ 30`) all correctly implement the Lecture 06 audit fixes.
- **Core deliverables & Lecture 06 script warning:** Deliverables align with `final-exam-requirements.md` and `lectures/lecture-06/slides.pdf` (Slides 3–6), and `render_af3_pymol.py` was verified to still contain Lecture 06 Audit Blocker #1 (loads `.pdb`, omits `surface_ramp_above_mode = 1`, `0 M` salt).
- **Unverified:** `PMC10100721` Table 1 DEG counts (`1,177` up, `1,135` down, `2,312` total; `41,592,902` clean reads) and paper pathway/solvent quotes were not re-fetched from PMC XML in this audit (`Unverified`).
