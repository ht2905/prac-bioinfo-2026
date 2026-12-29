# Pipeline & Parameters Audit — Report 02 (*L. johnsonii* N6.2 Bile Stress, `PRJNA964723`)

- **Date:** 2026-12-25
- **Scope:** End-to-end technical audit of the executed pipeline, scripts, Galaxy/BLAST/AF3/APBS parameters, and documentation for Group 04 Lab Report 2:
  - Docs & diagrams: [report-02-methods-and-conclusion.md](../../docs/report-02-methods-and-conclusion.md), [report-02-workflow-guide.md](../../docs/report-02-workflow-guide.md), [report-02-plan.md](../../docs/report-02-plan.md), [report_02_pipeline.d2](../../scripts/figures/report_02_pipeline.d2)
  - Scripts: [clean_deg_proteins.py](../scripts/clean_deg_proteins.py), [fetch_uniprot_go.py](../scripts/fetch_uniprot_go.py), [plot_go_summary.py](../scripts/plot_go_summary.py), [render_pymol_views.py](../scripts/render_pymol_views.py), [08_deseq2_dge.R](../../scripts/08_deseq2_dge.R), [03_trim_reads.sh](../../scripts/03_trim_reads.sh), [prokaryotic-rnaseq_group-04.ga](../../workflows/prokaryotic-rnaseq_group-04.ga)
  - Artifacts & screenshots: `screenshots/step-9*.png`, `screenshots/step-2*.png`, `fasta/degs_{108,101}_proteins.faa`, `blast/*`, `go/uniprot_go_refseq.tsv`, `structures/af3_*/*`, and `.scratch/apbs/*.in`
- **Overall Verdict:** **2 Blockers, 4 Risks.** Core upstream DEG extraction (`111` DEGs → `101` cleaned `protein_coding` sequences with verified Table-11 start codons) and all 8 AlphaFold 3 monomer predictions are quantitatively sound, but the report misstates the provenance of the UniProt GO lookup (`ClusteredNR` hits were bypassed), embeds an outdated 7-step diagram (`MODELLER`/`R`), reports unenriched pooled GO frequencies, and uses a coarse APBS fine grid (`0.63–0.78 Å`).

---

## Blockers

### 1. `[Blocker | High]` GO annotation provenance is misstated — `ClusteredNR` BLAST hits were bypassed
- **Location:** [report-02-methods-and-conclusion.md:117](../../docs/report-02-methods-and-conclusion.md#L117), [fetch_uniprot_go.py:160-165](../scripts/fetch_uniprot_go.py#L160-L165), [refseq_protein_accessions.txt](../blast/refseq_protein_accessions.txt), [degs_clustered_nr_top_hits.tsv](../blast/degs_clustered_nr_top_hits.tsv)
- **Confidence:** High
- **Evidence:** Methods §2.2.7 states that `fetch_uniprot_go.py` *"looks up the `101` RefSeq protein IDs (`WP_*`) from `ClusteredNR` in UniProt."* Direct comparison shows that `refseq_protein_accessions.txt` is the exact `101`-ID set of **query RefSeq `WP_*` accessions from `genomic.gtf` / `degs_101_proteins.faa`**, sharing only **`7/101`** accessions with `cnr_hit_acc` (the `ClusteredNR` top hits). Querying the native *L. johnsonii* `WP_*` IDs directly is actually *better* biologically (yielding 93/93 *L. johnsonii* UniProt matches instead of cross-species cluster representatives), but the prose and pipeline diagram misstate the actual data flow.
- **Fix:** State explicitly in §2.2.7 that `ClusteredNR` `blastp` confirmed sequence homology (`101/101` hits) and guided target selection, while `fetch_uniprot_go.py` queried UniProt directly via the `101` native RefSeq `WP_*` accessions from `GCF_000498675.1`.

### 2. `[Blocker | Medium]` Pipeline diagram (`Figure 1`) contradicts Methods prose and actual execution
- **Location:** [report-02-methods-and-conclusion.md:3-5](../../docs/report-02-methods-and-conclusion.md#L3-L5), [report_02_pipeline.d2:93-155](../../scripts/figures/report_02_pipeline.d2#L93-L155)
- **Confidence:** High
- **Evidence:** Methods prose references a *"five-step pipeline"*, but the rendered `report_02_pipeline.png` (generated from `report_02_pipeline.d2`) still depicts **7 steps**, including unexecuted **MODELLER + PDBsum** (Step 5) and **PyMOL `align` MODELLER vs. AF3** (Step 7), and labels Step 2 as `UniProt ID Mapping -> BP/MF/CC (R)` even though the executed pipeline used Python `/uniprotkb/search` (`fetch_uniprot_go.py`) + `matplotlib` (`plot_go_summary.py`).
- **Fix:** Update `report_02_pipeline.d2` to match the executed 5-step workflow (removing Steps 5 & 7, showing direct RefSeq → Python UniProt REST + `matplotlib` GO mapping) and re-render `report_02_pipeline.{png,pdf,svg}`.

---

## Risks

### 3. `[Risk | High]` GO summary reports pooled raw term frequencies instead of statistical enrichment (ORA)
- **Location:** [plot_go_summary.py:52-84](../scripts/plot_go_summary.py#L52-L84), [report-02-methods-and-conclusion.md:122-128](../../docs/report-02-methods-and-conclusion.md#L122-L128)
- **Confidence:** High
- **Evidence:** `plot_go_summary.py` counts raw GO term occurrences across the `71` annotated DEGs without (a) an over-representation test (hypergeometric / Fisher's exact test) against the expressed coding-gene background (`1,715` unique `protein_coding` / `CDS` genes in `GCF_000498675.1`) or (b) separating the `87` upregulated and `24` downregulated DEGs. High-count generic terms (`ATP binding` = 18, `cytoplasm` = 17) reflect genome-wide baseline abundance rather than statistically enriched bile-stress pathways.
- **Fix:** Label the chart explicitly as *"descriptive GO term frequency counts (not statistical ORA)"*, and—if re-running—split Up vs. Down counts or run `clusterProfiler::enricher()` against all `1,715` coding genes as the background universe.

### 4. `[Risk | Medium]` APBS fine-grid spacing (`0.63–0.78 Å`) is coarser than recommended (`≤ 0.50 Å`)
- **Location:** [render_pymol_views.py:217-219](../scripts/render_pymol_views.py#L217-L219)
- **Confidence:** High
- **Evidence:** `dime 129 129 129` is hardcoded regardless of protein dimensions. Verified fine-grid spacings in `.scratch/apbs/*.in` are:
  - `T285_RS04560` (`fglen` `82.91 × 82.18 × 82.87 Å`): **`0.648 × 0.642 × 0.647 Å`**
  - `T285_RS02655` (`fglen` `97.14 × 81.00 × 99.41 Å`): **`0.759 × 0.633 × 0.777 Å`**
  Both exceed APBS's standard `≤ 0.50 Å` fine-grid target for quantitative surface potentials.
- **Fix:** Compute `dime` dynamically from `fglen` (using `pdb2pqr --apbs-input` or `161`/`193` grid points so `fglen / (dime - 1) <= 0.50 Å`), or report the exact `0.63–0.78 Å` grid resolution in Methods.

### 5. `[Risk | Medium]` Polar-contact analysis runs on unprotonated AF3 `.cif` files and non-catalytic 4-aa loops
- **Location:** [render_pymol_views.py:35-36](../scripts/render_pymol_views.py#L35-L36), [render_pymol_views.py:251-293](../scripts/render_pymol_views.py#L251-L293)
- **Confidence:** High
- **Evidence:** AF3 `model_0.cif` files contain `0` hydrogen atoms. Running `cmd.distance(..., mode=2)` without hydrogens falls back to heavy-atom proximity heuristics; adding hydrogens via `cmd.h_add` shifts `T285_RS02655` mean polar-contact distance from `2.962 Å` to `2.928 Å` (`T285_RS04560` remains `3.080 Å`). In addition, the chosen focus windows (`Asn265–Asn268` `NEKN` in `T285_RS04560`; `Asp371–Asp374` `DLHD` in `T285_RS02655`) are generic local backbone turns rather than mapped catalytic or ATP-binding active-site residues.
- **Fix:** Compute polar contacts on the protonated `.pqr` structure (or after `cmd.h_add`) and clarify in captions that the 4-aa motifs illustrate representative local H-bond geometry rather than experimentally validated active sites.

### 6. `[Risk | Low]` Minor schema and documentation drift in Report 02 artifacts
- **Location:** [degs_clustered_nr_top_hits.tsv](../blast/degs_clustered_nr_top_hits.tsv), [report-02-workflow-guide.md:278](../../docs/report-02-workflow-guide.md#L278)
- **Confidence:** High
- **Evidence:**
  - In `degs_clustered_nr_top_hits.tsv`, the column labeled `symbol` actually contains expression direction (`Up`: `80`, `Down`: `21`) rather than gene symbols.
  - `report-02-workflow-guide.md:278` (Gotchas #3) lists protein lengths off by `-1 aa` (`1,203`, `356`, `202`, `340`, `440`) relative to the verified lengths (`1,204`, `357`, `203`, `341`, `441`) in §2–§3 and `degs_101_proteins.faa`.
- **Fix:** Rename the `symbol` column to `direction` in `degs_clustered_nr_top_hits.tsv` and fix the five lengths in `report-02-workflow-guide.md:278`.

---

## Verify / Possibly Intentional

- **Single-chain monomers & `ClusteredNR` without low-complexity masking:** Appropriate for the course scope. `ClusteredNR` (`max_target_seqs = 50`, `E = 1e-5`, `BLOSUM62`, word size `5`, conditional compositional score matrix adjustment) avoids NCBI full-`nr` CPU throttling and `max_target_seqs = 1` early-stopping bias.
- **APBS parameters (`pH 7.0`, `0.15 M` salt, `±10 kBT/e`, `surface_ramp_above_mode = 1` on `.pqr`):** Internally consistent and physically well-configured (proper PQR protonation + physiological ionic screening + solvent-accessible projection), though different from Assignment 06 (`pH 7.4`, `0 M` salt, `±5 kBT/e`).

---

## Verified Clean

- **Galaxy vs. local `DESeq2` parity:** Galaxy Step 9a (`1,784` rows, `c7 < 0.05 and (c3 > 2 or c3 < -2)`) and local R [08_deseq2_dge.R](../../scripts/08_deseq2_dge.R) (`1,764` rows after `rowSums >= 10`, `alpha = 0.05`) yield the **exact same `108` CDS DEGs** (`101` `protein_coding` + `7` `pseudogene`; `0` multi-CDS DEGs).
- **Upstream Report 1 Trimmomatic ordering:** Both [03_trim_reads.sh](../../scripts/03_trim_reads.sh) and [prokaryotic-rnaseq_group-04.ga](../../workflows/prokaryotic-rnaseq_group-04.ga) apply the standard sequential order (`ILLUMINACLIP` → `LEADING:3` → `TRAILING:3` → `SLIDINGWINDOW:4:15` → `MINLEN:36`).
- **Alternative start-codon correction ([clean_deg_proteins.py](../scripts/clean_deg_proteins.py)):** All `11` corrected `protein_coding` start codons were verified directly against `group-project/ref/genomic.fna` as valid bacterial Table-11 alternative start codons (`7 GTG`, `3 TTG`, `1 ATT`).
- **AlphaFold 3 inputs & confidences:** All 8 `job_request.json` files use the exact `M`-start sequences from [degs_101_proteins.faa](../fasta/degs_101_proteins.faa) (`357` aa / `441` aa), 8 distinct random seeds, deep MSAs (`9,800` / `10,702` sequences), `0` steric clashes, and verified `pTM` (`0.88–0.90` for `T285_RS04560`; `0.95` for `T285_RS02655`).
- **UniProt GO Cellular Component check:** Only `GO:0030288` (`outer membrane-bounded periplasmic space`, 1 protein) is Gram-negative-specific in [uniprot_go_refseq.tsv](../go/uniprot_go_refseq.tsv); all other 13 CC terms are biologically valid for Gram-positive *L. johnsonii*.
