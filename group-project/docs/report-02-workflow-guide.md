---
title: "Report 2 Workflow Guide — Group 04 (L. johnsonii N6.2 Bile Stress)"
doc-type: guide
created: 2026-12-21
aliases: []
tags:
  - bt338iu
  - report-2
  - group-04
  - workflow-guide
---

# Report 2 Workflow Guide — Group 04 (*L. johnsonii* N6.2, `PRJNA964723`)

This is a step-by-step execution guide for **Lab Report 2 (`Report2_Group4.pdf`)**, following the exact 7-step pipeline visualized in [report_02_pipeline.png](figures/generated/report_02_pipeline.png) (source: [report_02_pipeline.d2](../scripts/figures/report_02_pipeline.d2)) and scoped in [report-02-plan.md](report-02-plan.md).

![Report 2 Pipeline — Group 04](figures/generated/report_02_pipeline.png)

Every file path, gene count, RefSeq accession, protein ID, and length below was **verified directly** against [group-04_deseq2_significant.tsv](../dge/group-04_deseq2_significant.tsv) and `group-project/ref/genomic.gtf` (`GCF_000498675.1`).

---

## 1. Assignment Overview & Execution Modes

- **Course:** BT338IU – Practice in Bioinformatics (Instructor: Dr. Tran Minh Nhựt; TA: Tham Le)
- **Deliverable:** 1 PDF file named **`Report2_Group4.pdf`** (100 points)
- **Deadline:** **Tuesday, December 22, 2026, 1:00 PM**
- **Dataset (from Report 1):** *Lactobacillus johnsonii* N6.2 bile stress (`PRJNA964723`), reference genome RefSeq **`GCF_000498675.1`** (`ASM49867v1`, `NC_022909.1`)
- **Group 04 Members:** Trần Quốc Hoàng (`BTBTWE24036`), Trần Lê Đông Trúc (`BTBTWE24047`), Nguyễn Ánh Trúc (`BTBTWE24046`), Phạm Ý Nhi (`BTBTWE24043`)

### Execution Mode Legend (Matches Pipeline Diagram)

| Mode (Diagram Color) | Steps | Who Runs It | Why |
| :--- | :---: | :--- | :--- |
| **Run Once** *(blue)* | Steps **1–2** | **Hoàng** | Deterministic lookup & annotation; running once avoids ID mismatches and keeps one shared annotation across all 4 members. |
| **Shared Decision** *(amber)* | Step **3** | **Whole group** | Pick the same Up + Down soluble enzyme target(s) so downstream 3D models and comparisons line up cleanly. |
| **Run Separately** *(green)* | Steps **4, 6** | **All 4 members** | Core hands-on & stochastic modeling (`AlphaFold 3` sampling, personal `PyMOL` renders & interpretation). |
| **Optional — Run Once** *(purple, dashed)* | Steps **5, 7** | **Hoàng only** | Extra homology-modeling baseline (`MODELLER` + `PDBsum` + `align` vs. AF3), not covered in class. |

---

## 2. Empirically Verified Inputs & Candidate Genes

Before running Stage A, verify your exact Report 1 output counts:

| Check | Source File | Verified Result | Implication for Stage A–C |
| :--- | :--- | :--- | :--- |
| **Total rows in `group-04_deseq2_significant.tsv`** | [group-04_deseq2_significant.tsv](../dge/group-04_deseq2_significant.tsv) | **`444` rows** (445 lines incl. header) | Report 1's TSV contains a broader threshold; **filter explicitly** to `\|log2FoldChange\| >= 2.0` and `padj < 0.05` first! |
| **Filtered DEGs (`\|log2FC\| >= 2.0`, `padj < 0.05`)** | Col `7` (`log2FoldChange`), Col `11` (`padj`) | **`111` DEGs** (**`87` Up**, **`24` Down**) | Exact DEG set for Report 2 Stage A |
| **Biotype breakdown of the `111` DEGs** | Col `3` (`gene_biotype`) | **`101` `protein_coding`**, `7` `pseudogene`, `3` `tRNA` | Expect **`101` protein sequences** in your `.faa` output (not 111!) — report both numbers honestly |
| **Local reference files** | `group-project/ref/` | `genomic.fna`, `genomic.gtf` (`GCF_000498675.1`) | `genomic.gtf` already contains `protein_id` (`WP_*`) and some RefSeq `Ontology_term` (`GO:*`) tags for quick cross-checks |
| **Local CLI tools** | `mamba` envs `ngs` & `sbvs` | `ngs`: `blastp`, `makeblastdb`<br>`sbvs`: `pymol`, `pdb2pqr`, `apbs` | Ready to run locally; `mod10.7` (MODELLER) is not yet installed |

### Verified Candidate Genes (from the 111 DEGs)

Protein IDs and lengths were verified directly against `group-project/ref/genomic.gtf` (`CDS` span `÷ 3`, since RefSeq `GCF_000498675.1` excludes the separate `stop_codon` feature from `CDS`) and [degs_101_proteins.faa](../report-02/fasta/degs_101_proteins.faa):

| Direction | Locus Tag | Symbol | RefSeq Protein ID | Length | Product | `log2FC` | `padj` | Modeling Suitability |
| :---: | :--- | :---: | :--- | ---: | :--- | ---: | ---: | :--- |
| **Up** | `T285_RS04580` | `addA` | `WP_023599599.1` | **1,204 aa** | Helicase-exonuclease AddAB subunit AddA | `+3.03` | `5.94e-183` | Top-ranked hit, but **very large** (slower in AF3/MODELLER/APBS) |
| **Up** | `T285_RS04560` | — | `WP_011162036.1` | **357 aa** | Phosphomevalonate kinase | `+3.26` | `2.54e-176` | **Recommended Up:** compact, soluble metabolic enzyme |
| **Up** | `T285_RS04630` | `recU` | `WP_004894883.1` | **203 aa** | Holliday junction resolvase RecU | `+3.66` | `5.34e-115` | **Recommended Up:** very compact, clean DNA-repair fold |
| **Down** | `T285_RS02655` | — | `WP_023599350.1` | **441 aa** | C1 family peptidase | `-2.11` | `1.08e-155` | **Recommended Down:** strongly downregulated soluble peptidase |
| **Down** | `T285_RS01215` | — | `WP_023599170.1` | **341 aa** | Zinc-binding alcohol dehydrogenase family protein | `-2.90` | `1.29e-37` | **Recommended Down:** strong `log2FC`, compact, classic fold |

> [!IMPORTANT]
> **Screenshot & Deliverable Checklist (for `Report2_Group4.pdf`):**
> Save (1) **Step 1 Galaxy History** (`usegalaxy.eu`, continuing straight from Report 1's Step 8 `Volcano Plot` / `Heatmap2` history) showing **Steps 9a–9d** (`Filter1` on raw `DESeq2` → `Filter1` on `genomic.gtf` → `Filter GTF by attribute values_list` → `gffread` / `bedtools getfasta`), (2) Step 2 `blastp` summary & Python-generated GO chart (**BP / MF / CC**, [go_bp_mf_cc_refseq.png](../report-02/figures/generated/go_bp_mf_cc_refseq.png)), (3) Step 4 **AlphaFold 3** structure + confidence (`pLDDT`, `PAE`, `pTM`/`ipTM`) screenshots **from all 4 members**, (4) Step 5 **MODELLER** `DOPE`/`GA341` log + **PDBsum** Ramachandran plot & G-factors *(Hoàng, optional)*, (5) Step 6 **PyMOL** 4-view renders (secondary structure, hydrophobicity, APBS electrostatics, polar contacts/H-bonds) **from all 4 members**, and (6) Step 7 **PyMOL `align`** overlay + RMSD readout *(Hoàng, optional)*.

---

## 3. Stage A — Functional Annotation *(Run Once + Shared Decision)*

### Step 1 — `[RUN ONCE — Hoàng]` Continue from Report 1 Step 8 in Galaxy (`usegalaxy.eu`) → DEG FASTA Extraction

**Starting point (exact end of Report 1):** Open your existing Report 1 Galaxy history (`Group04_L_johnsonii_RNAseq` from [galaxy-rnaseq_master-guide.md](galaxy-rnaseq_master-guide.md)), right after **Step 8 (`Volcano Plot` & `Heatmap2`)**. You already have these three datasets in your history:

- **Raw (unannotated) `DESeq2` result file** (`0` header lines; `c1` = `gene_id` `T285_RS*`, `c3` = `log2FoldChange`, `c6` = `pvalue`, `c7` = `padj`)
- **`genomic.gtf`** (`GCF_000498675.1`, datatype: `gtf`)
- **`genomic.fna`** (`GCF_000498675.1`, uncompressed, datatype: `fasta`)

Continue in the **same Galaxy history** as **Steps 9a → 9d** (matching Report 1's master guide and fixing the TA PDF's missing `-s` strandedness flag):

1. **Step 9a — Filter raw `DESeq2` output to the `111` DEGs:**
   - Tool: **Filter data on any column using simple expressions** (`Filter1`)
   - **Filter:** your **raw (unannotated) `DESeq2` result file**
   - **Number of header lines to skip:** **`0`** *(raw Galaxy `DESeq2` has no header! Only use `1` if you uploaded the local `group-04_deseq2_significant.tsv` table instead — its columns are shifted: `c11 < 0.05 and (c7 >= 2 or c7 <= -2)`.)*
   - **With following condition:**
     ```text
     c7 < 0.05 and (c3 >= 2 or c3 <= -2)
     ```
   - *Expected output:* **`111` rows** (`87` `Up`, `24` `Down`: `101` `protein_coding`, `7` `pseudogene`, `3` `tRNA`). Rename it **`Step9a_DESeq2_111_DEGs.tsv`**.

2. **Step 9b — Filter `genomic.gtf` to `CDS` features:**
   - Tool: **Filter data on any column using simple expressions** (`Filter1`)
   - **Filter:** **`genomic.gtf`** (from Report 1)
   - **Number of header lines to skip:** **`0`**
   - **With following condition:**
     ```text
     c3 == "CDS"
     ```
   - *Expected output:* **`1,720` CDS rows** (`1,715` unique `gene_id`s). Verify its datatype is still **`gtf`** (if Galaxy resets it to `tabular`, click **`✎` → Datatypes → `gtf`**). Rename it **`Step9b_CDS_only.gtf`**.
   - *Why `CDS` (even though Report 1 `featureCounts` used `gene`):* `CDS` keeps all coding sequences (`protein_coding` + `pseudogene`) and cleanly drops the `3` non-coding `tRNA`s. Never use `exon` on a bacterial RefSeq GTF.

3. **Step 9c — Keep only the `CDS` rows belonging to your `111` DEGs:**
   - Tool: **Filter GTF data by attribute values_list**
   - **GTF file to filter:** **`Step9b_CDS_only.gtf`**
   - **Attribute values list:** **`Step9a_DESeq2_111_DEGs.tsv`**
   - **Using attribute name:** **`gene_id`** *(matches `c1` `T285_RS*` in Step 9a)*
   - *Expected output:* **`108` CDS rows** (`101` `protein_coding` + `7` `pseudogene`; `3` `tRNA`s excluded). Rename it **`Step9c_DEGs_108_CDS.gtf`**.

4. **Step 9d — Extract FASTA sequences in Galaxy & download:**
   - **First, verify `genomic.fna` datatype:** If your history shows **`genomic.fna (as tabular)`**, click the pencil icon **`✎` → Datatypes → `fasta` → Change datatype** before running `gffread` (otherwise it will not appear in the reference dropdown).
   - **For Step 2 local `blastp` (Recommended — Protein FASTA):**
     - Tool: **`gffread`** (`2.2.1.4+galaxy0`)
     - **Input BED, GFF3 or GTF feature file:** **`Step9c_DEGs_108_CDS.gtf`**
     - **filters *(optional)*:**
       - Check **`filter out records matching the 'pseudo' keyword (--no-pseudo)`** if you want to drop the `7` pseudogenes and extract **`101` protein-coding DEGs** *(leave unchecked to keep all `108` CDS rows)*.
       - **Leave `-U` (`discard single-exon transcripts`) UNCHECKED** — bacterial CDS are all single-exon!
     - **Filter by genome region:** `No` | **Transcript merging:** `none`
     - **Reference Genome:** switch from **`none`** → **`From your history`** → select **`genomic.fna`** *(this reveals the conditional FASTA output checkboxes, as noted by `Required for fasta outputs`)*.
     - **Select the FASTA output(s):** choose **`-y` (protein FASTA, `tr_cds.fa`)** for Step 2 `blastp` *(and optionally **`-x` (`cds.fa`)** if you also want nucleotide CDS FASTA for Blast2GO `blastx`)*.
     - **Feature File Output:** `none` | **`-F` / `-D` / `-E`:** `No`.
     - Rename the output **`degs_101_proteins.faa`** (or **`degs_108_proteins.faa`** if `--no-pseudo` was left unchecked), save a screenshot of your completed Galaxy history, and download to `group-project/report-02/fasta/`.
     - *(Exact RefSeq alternative: fetch `GCF_000498675.1` `protein.faa` via **NCBI Datasets Genomes**, join the `101` `protein_coding` locus tags to `WP_*` IDs from `Step9c_DEGs_108_CDS.gtf`, and run **Filter FASTA** by ID list → `101` exact RefSeq proteins.)*
   - **If also running Blast2GO Basic (`blastx` — TA PDF nucleotide CDS FASTA):**
     - Tool: **`bedtools getfasta`** on **`Step9c_DEGs_108_CDS.gtf`** + uncompressed **`genomic.fna`** (`fasta`)
     - **CRITICAL fix (missing from TA PDF):** set **`Force strandedness (-s)` = `Yes`** so minus-strand genes (~41%) are reverse-complemented into true `5' → 3'` orientation instead of starting backwards (`...CAT`).

5. **Local cleanup & sanity check after downloading from Galaxy (completed):**
   - Galaxy downloaded the raw `gffread` output as `degs_108_proteins.faa.fasta`; rename it to `group-project/report-02/fasta/degs_108_proteins.faa` and run the auditable cleanup script [clean_deg_proteins.py](../report-02/scripts/clean_deg_proteins.py):
     ```bash
     uv run python3 group-project/report-02/scripts/clean_deg_proteins.py
     ```
   - What [clean_deg_proteins.py](../report-02/scripts/clean_deg_proteins.py) fixes & asserts (producing [degs_101_proteins.faa](../report-02/fasta/degs_101_proteins.faa)):
     1. Remaps Galaxy `unassigned_transcript_*` headers → `T285_RS* WP_* <product> [old_id=...]`.
     2. Drops the **`7` `pseudogene` records** (`T285_RS04510`, `T285_RS04650`, `T285_RS04930`, `T285_RS09035`, `T285_RS09085`, `T285_RS09260`, `T285_RS09270`), removing all **`86` internal `.` stop codons**.
     3. Corrects **`11` bacterial table-11 alternative start codons** (`GTG`/`TTG`/`ATT` → `V`/`L`/`I` under `gffread` genetic code 1, incl. `T285_RS04560` and `T285_RS04580`) to initiator **`M`**.
   - **Verified output:** **`101` `protein_coding` sequences**, `0` internal/trailing stops, `0` non-standard residues, length `41–1,204` aa (median `325` aa). Share [degs_101_proteins.faa](../report-02/fasta/degs_101_proteins.faa) with all 3 teammates.
   - *Optional local cross-check against Report 1's exported TSV:*
     ```bash
     awk -F'\t' 'NR>1 {fc=$7+0; p=$11+0; if ((fc>=2 || fc<=-2) && p<0.05) print $1"\t"$3"\t"$7"\t"$11"\t"$12}' \
       group-project/dge/group-04_deseq2_significant.tsv \
       > group-project/report-02/fasta/degs_111_ids.tsv
     wc -l group-project/report-02/fasta/degs_111_ids.tsv
     ```

---

### Step 2 — `[RUN ONCE — Hoàng]` NCBI Web `blastp` vs. `ClusteredNR` *(Completed — `101 / 101` DEGs Matched)*

**Completed run (`RID: JHD73FCD014`, `2026-12-21`):**
- **Input:** [degs_101_proteins.faa](../report-02/fasta/degs_101_proteins.faa) (`101` `protein_coding` DEGs, `39,320` aa total — under NCBI's `100,000` aa hard limit).
- **Database:** **`ClusteredNR (clustered_nr)`** *(full `nr` hit NCBI's CPU usage limit)*.
- **Parameters:** `Max target sequences = 50`, `Expect threshold = 1e-5`, `BLOSUM62`, `Word size = 5`.
- **Saved outputs & screenshots:**
  - Full hit table (`6,113` rows): [degs_vs_ncbi_clustered_nr.csv](../report-02/blast/degs_vs_ncbi_clustered_nr.csv)
  - Best hit per DEG (`101` rows, sorted by lowest `evalue`, tie-break highest `bitscore`): [degs_clustered_nr_top_hits.tsv](../report-02/blast/degs_clustered_nr_top_hits.tsv)
  - Screenshots: [params-01](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-params-01.png), [params-02](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-params-02.png), [RS00300](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs00300.png), [RS04560](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs04560.png), [RS02655](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs02655.png)
- **Verified hit summary:** **`101 / 101` (`100.0%`)** DEGs matched (`0` misses at `E <= 1e-5`); top-hit identity min **`84.4%`**, median **`97.3%`**, max **`100.0%`**; top-hit `E-value` max **`2.96e-19`** (median **`0.0`**).
  - *Honest Methods note:* `ClusteredNR` includes *L. johnsonii* and close *Lactobacillus* clusters, so top hits are near-identical (~97% median identity).

**Completed sub-step — GO Mapping & Plotting (Python):**
Published scripts: [fetch_uniprot_go.py](../report-02/scripts/fetch_uniprot_go.py) and [plot_go_summary.py](../report-02/scripts/plot_go_summary.py) ([GitHub Gist](https://gist.github.com/ht2905/da477d1a84e35e1af25ea06d6f24a4e1)).
```bash
uv run python3 group-project/report-02/scripts/fetch_uniprot_go.py
uv run python3 group-project/report-02/scripts/plot_go_summary.py
```
- **UniProt lookup:** `fetch_uniprot_go.py` pulls GO terms for the `101` RefSeq `WP_*` protein IDs from `refseq_protein_accessions.txt` and writes [uniprot_go_refseq.tsv](../report-02/go/uniprot_go_refseq.tsv). It matched **`93/101`** proteins (**`71`** with at least one GO term: `BP = 43`, `MF = 68`, `CC = 51`), while `8` had no UniProt entry.
- **GO summary chart:** `plot_go_summary.py` plots the top 10 BP, MF, and CC terms as horizontal bar charts and hides one misleading Cellular Component label (*outer membrane-bounded periplasmic space*, `GO:0030288`, on `WP_023599601.1`) without changing the raw table, because *L. johnsonii* is Gram-positive.
  - Outputs: [go_bp_mf_cc_refseq.png](../report-02/figures/generated/go_bp_mf_cc_refseq.png) and [go_bp_mf_cc_refseq.pdf](../report-02/figures/generated/go_bp_mf_cc_refseq.pdf).

---

### Step 3 — `[SHARED DECISION — Locked In]` Selected Gene(s) of Interest

**Chosen target pair** (compact soluble enzymes from the `101 / 101` `ClusteredNR` hits; both avoid transmembrane regions and `addA`'s `1,204` aa size):

| Direction | Locus Tag | RefSeq Protein ID | Length | `log2FC` | `padj` | `ClusteredNR` Top Hit | Identity | `E-value` | Biological Context |
| :---: | :--- | :--- | ---: | ---: | ---: | :--- | ---: | ---: | :--- |
| **Up** | **`T285_RS04560`** | `WP_011162036.1` | **`357` aa** | **`+3.26`** | **`2.54e-176`** | `WP_094495981.1` *(L. taiwanensis)* | `96.4%` (`100%` cov) | `0.0` | **Phosphomevalonate kinase** — part of a co-upregulated **mevalonate operon** (`RS04555`–`RS04570`, all `+3.1` to `+3.4`) under bile stress |
| **Down** | **`T285_RS02655`** | `WP_023599350.1` | **`441` aa** | **`-2.11`** | **`1.08e-155`** | `WP_300591902.1` *(Lactobacillus sp.)* | `99.3%` (`100%` cov) | `0.0` | **C1 family peptidase** — lowest `padj` among downregulated soluble enzymes |

- **Sequences to paste into AlphaFold 3 (Step 4):** Pull exact `M`-start sequences for **`T285_RS04560`** and **`T285_RS02655`** from [degs_101_proteins.faa](../report-02/fasta/degs_101_proteins.faa).
- **Backup compact pair (if extra quota):** `T285_RS04630` (`recU`, `203` aa, `+3.66`) and `T285_RS01215` (zinc-binding alcohol dehydrogenase, `341` aa, `-2.90`).

---

## 4. Stage B — 3D Structure Prediction & Evaluation *(Lecture 4)*

### Step 4 — `[SEPARATE — All 4 Members]` AlphaFold 3 Server

**Goal:** Independently predict the 3D structure of the agreed target gene(s) to check `pLDDT`, `PAE`, `pTM`/`ipTM`, and cross-member reproducibility.

1. Open **[AlphaFold Server](https://alphafoldserver.com/)** and sign in. *(Start early — free daily quota and queues tighten near deadlines.)*
2. Paste the exact shared amino acid sequence(s) from `degs_101_proteins.faa` (Step 1).
   - Either **(a)** 2 members run the shared **Up** gene + 2 members run the shared **Down** gene *(ideal for checking seed-to-seed reproducibility)*, **or (b)** every member runs **both** genes if quota allows.
   - Start as **monomer** unless a required cofactor/oligomer is discussed; state the monomer assumption explicitly in your Results/Discussion.
3. Submit and download the output `.zip` archive into `group-project/report-02/structures/af3_<member>_<locus_tag>/`.
4. **Record all key metrics** (from `summary_confidences_0.json`, `model_0.cif` B-factor column, and web UI):
   - **Global `pTM`** (`> 0.5` likely similar overall fold; `> 0.7` conservative working cutoff; `> 0.8` high confidence)
   - **`ipTM`** (if multi-chain/ligand; otherwise note `N/A — monomer`)
   - **Mean & range `pLDDT`** (`> 90` very high, `70–90` confident, `50–70` low, `< 50` very low / likely disordered)
   - **PAE plot** screenshot — identify rigid globular domains vs. flexible loops/linkers
5. **Cross-member check (for Sec 2.1):** Collect all 4 members' `pTM`, mean `pLDDT`, and `seed` numbers into one summary table.

---

### Step 5 — `[OPTIONAL · Hoàng Only]` MODELLER (`mod10.7`) + PDBsum Benchmark

**Goal:** Generate one classical homology-modeling baseline on the same target protein(s) as AlphaFold 3 to compare AI vs. template-based modeling.

1. **Install MODELLER (`mod10.7`):** Register for the free academic license key (`MODELIRANJE` at [salilab.org/modeller](https://salilab.org/modeller/)) and install into your environment before running.
2. **Standard 4-script MODELLER workflow** (use the same single target FASTA from Step 3):
   - `build_profile.py` → search target sequence against PDB profile (`pdb_95.pir`) to find homologous templates
   - `compare.py` → cluster & compare candidate template structures by resolution and sequence identity
   - `align2d.py` → align target sequence onto the chosen best template PDB
   - `model-single.py` → build e.g. 5 candidate models and inspect `model-single.log`
   - **Record:** template PDB ID, resolution (Å), sequence identity (%), and best model's **`DOPE` score** (more negative = better) & **`GA341` score** (`0–1`, `> 0.7` generally reliable).
3. **Evaluate stereochemistry with [PDBsum Generate](https://www.ebi.ac.uk/thornton-srv/databases/pdbsum/Generate.html):**
   - Upload your lowest-`DOPE` `.pdb` model.
   - Save the **Ramachandran plot** PNG and record `%` residues in **most favored**, **additional allowed**, **generously allowed**, and **disallowed** regions, plus overall **G-factor** (typical good threshold: `> -0.5`).

---

## 5. Stage C — PyMOL 3D Analysis & Comparison *(Lecture 5)*

### Step 6 — `[SEPARATE — All 4 Members]` PyMOL on Your Own AlphaFold 3 Model

Launch PyMOL from `sbvs` (prepend `QT_QPA_PLATFORM=xcb` if the viewport renders blank on Wayland):

```bash
QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol
```

Open your own `model_0.cif` from Step 4, set `bg_color white`, pick one clear orientation, and **save the camera view** (`get_view`) so all 4 figures share the exact same angle (`set_view (...)`):

1. **Secondary structure (`secondary.png`):**
   - `S → cartoon`, `C → by ss` (helix / sheet / loop; optionally color helices, sheets, and loops with high-contrast distinct colors).
   - Export via `File → Export Image As → PNG` (enable Ray tracing for crisp report images).
2. **Hydrophobicity (`hydrophobic.png`):**
   - Load [color_h.py](../../lectures/lecture-02-03/scripts/color_h.py) (`run lectures/lecture-02-03/scripts/color_h.py` — uses the **Eisenberg 1984 normalized consensus hydrophobicity scale**; cite this scale in your caption!).
   - Run `color_h`, show `S → surface`, verify hydrophobic patches vs. polar exterior, export PNG.
3. **Electrostatic potential (`electrostatic.png`):**
   - Export `model_0.cif` as `.pdb` (`File → Export Molecule...`), then open `Plugin → APBS Electrostatics` (uses `pdb2pqr` + `apbs`) → **Run**.
   - Display surface colored on the **`[-10, 0, +10]` $k_BT/e$** scale (red = negative/acidic, white = neutral, blue = positive/basic) — keep the same range across members so panels are directly comparable. Export PNG.
4. **Polar contacts / H-bonds (`hbonds.png`):**
   - Show sticks for a notable catalytic site, cofactor pocket, or domain-stabilizing loop, then use `A → find → polar contacts → within selection` (or `to other atoms in object`).
   - Show dashed yellow H-bonds and label key residues/distances (Å); export PNG.

*(If Lecture 5 standard PDB exercises are also required for Section 3.2, split the PDB codes once across the group — 4 Structural Levels: `1A3N`, `1GZX`, `3NIR`, `2MNR`, `1QTI`; Properties: `1MOE`, `1A2C`, `1HCL`, `4HHB`; Interface using [InterfaceResidues.py](../../lectures/lecture-02-03/scripts/InterfaceResidues.py): `1H4G`.)*

---

### Step 7 — `[OPTIONAL · Hoàng Only]` PyMOL `align`: MODELLER vs. AlphaFold 3

1. Load both models into the same PyMOL session: your AlphaFold 3 `model_0.cif` (e.g. object `af3`) and your lowest-`DOPE` MODELLER `.pdb` (e.g. object `modeller`).
2. Color them distinctly (e.g., `color teal, af3` and `color orange, modeller`), display both as `cartoon`, and run:
   ```text
   align modeller, af3
   ```
   *(For Cα-only comparison across all residues without outlier rejection, you can also check `align modeller and name CA, af3 and name CA, cycles=0`.)*
3. **Record from the PyMOL console:** final **RMSD (Å)** and **number of aligned atoms** (plus which flexible loops deviate most between homology and AI predictions).
4. Export the superposed PNG (`align_modeller_vs_af3.png`) for **Section 2.3 / 3.1**.

---

## 6. Final Merge & Common Gotchas Checklist

### Merging into `Report2_Group4.pdf` (Target: Dec 22, 11:00 AM; Submit by 12:30 PM)

- Follow the outline in [report-02-plan.md](report-02-plan.md) §4 (Title/TOC → Intro → Sec 1 GO Annotation → Sec 2 AF3 + optional MODELLER/PDBsum → Sec 3 PyMOL → Sec 4 Discussion/Conclusion → References).
- Apply `/humanize` to report prose before rendering to Word (`.docx`) via `format-docx -m render -p hcmiu-sbt`, then export **`Report2_Group4.pdf`**.

### Common Gotchas Checklist

1. **Mixing up raw Galaxy `DESeq2` vs. local `group-04_deseq2_significant.tsv` columns/headers:** Raw Galaxy `DESeq2` has **0 headers** (`c3` = `log2FC`, `c7` = `padj`), whereas the local exported TSV has **1 header row** (`c7` = `log2FC`, `c11` = `padj`, `444` data rows). Filter explicitly to `|log2FC| >= 2.0` and `padj < 0.05` to get the exact **`111` DEGs** (`87` Up, `24` Down).
2. **Expecting `111` sequences in your CDS/protein FASTA (or forgetting `-s` / `fasta` datatype / `-U`):** Of the `111` DEGs, **`108` have `CDS` rows** (`101` `protein_coding`, `7` `pseudogene`; `3` `tRNA`s excluded). In `gffread`, switch **Reference Genome** to **`From your history`** (fix `genomic.fna` from `tabular` → `fasta` if missing!) and **never check `-U`** (bacteria are single-exon). If using `bedtools getfasta`, **always enable `Force strandedness (-s) = Yes`**.
3. **Picking `addA` (`1,203 aa`) as a quick benchmark:** It is the #1 hit by `padj`, but 3–6× larger than `T285_RS04560` (`356 aa`), `recU` (`202 aa`), `T285_RS01215` (`340 aa`), or `T285_RS02655` (`440 aa`). Prefer the compact soluble enzymes for cleaner runs.
4. **Blank PyMOL viewport on Wayland:** Launch with `QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol`.
5. **Inconsistent PyMOL views or APBS color scales:** Reuse the exact `get_view`/`set_view` matrix across all 4 renders and keep APBS fixed at **`[-10, 0, +10]` $k_BT/e$** across all group members.
