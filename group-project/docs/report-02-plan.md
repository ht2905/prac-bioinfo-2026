---
title: "Lab Report 2 Plan — Group 04 (Report2_Group4.pdf)"
doc-type: guide
created: 2026-12-20
aliases: []
tags:
  - bt338iu
  - report-2
  - group-04
  - plan
---

# Lab Report 2 Plan — Group 04 (`Report2_Group4.pdf`)

- **Course:** BT338IU – Practice in Bioinformatics (Instructor: Tran Minh Nhựt, PhD; TA: Tham Le)
- **Submission:** **1 PDF file** named **`Report2_Group4.pdf`** (100 points)
- **Deadline:** **Tuesday, December 22, 2026, 1:00 PM**
- **Scope:** *All content studied after Report 1 up to the end of the course (confirmed by Group 4 below).*
- **Group 4 Members:**
  - Trần Quốc Hoàng (`BTBTWE24036`)
  - Trần Lê Đông Trúc (`BTBTWE24047`)
  - Nguyễn Ánh Trúc (`BTBTWE24046`)
  - Phạm Ý Nhi (`BTBTWE24043`)

---

## 1. Confirmed Scope (Included vs. Excluded)

Based on [lab-report-01_group-04.pdf](../reports/lab-report-01_group-04.pdf) (66 pages, submitted `2026-12-05`) and what was actually taught in class:

| Module | Status in Report 2 | Notes |
| :--- | :---: | :--- |
| **DEG FASTA extraction + Blast2GO** *(end of Lecture 2–3)* | **Included** | Continues directly from Report 1's filtered `DESeq2` output (`group-04_deseq2_significant.tsv`) |
| **FreeBayes variant calling + IGV** *(Lecture 2–3)* | **Excluded** | Likely skipped in class; omit unless TA asks otherwise |
| **MODELLER (`mod10.7`) + PDBsum** *(Lecture 4)* | **Excluded (Skipped)** | Skipped in class (no GUI); omitted so the pipeline stays `blastp → AlphaFold 3 → PyMOL` |
| **AlphaFold 3 Server** *(Lecture 4)* | **Included (Core)** | Required 3D prediction + `pLDDT`, `PAE`, `pTM`/`ipTM` analysis |
| **PyMOL 3D visualization** *(Lecture 5)* | **Included (Core)** | 4 structural levels, hydrophobicity (`color_h.py`), electrostatics (`PDB2PQR`/`APBS`), H-bonds, interfaces, `align` |
| **Lecture 6 (`GSE220559` / *E. coli*)** | **Excluded** | Separate individual assignment; unrelated to Group Report 2 |

---

## 2. Run Once (Shared) vs. Run Separately (Per Member)

Like Report 1, the goal is to show individual execution **only where results can meaningfully differ or prove hands-on skill**, while avoiding redundant runs where outputs would be identical or waste cloud quota/time before the Dec 22 deadline.

| Step | Mode | Who Runs It | Why |
| :--- | :---: | :--- | :--- |
| **1. DEG FASTA extraction** (`111` DEGs → **`101` `protein_coding`**) | **Run Once** | Hoàng | **Done (Galaxy Steps 9a–9d + [clean_deg_proteins.py](../report-02/scripts/clean_deg_proteins.py)).** Excluded `3` `tRNA`s and `7` `pseudogene`s (86 internal `.` stops), remapped `T285_RS*`/`WP_*` headers, fixed `11` table-11 start codons to `M` → [degs_101_proteins.faa](../report-02/fasta/degs_101_proteins.faa) (`39,320` aa). |
| **2. NCBI web `blastp` vs. `ClusteredNR` → GO annotation** *(§2.1)* | **Run Once** | Hoàng | **Done (`RID: JHD73FCD014`, `101 / 101` DEGs matched, median `97.3%` identity, median `E = 0.0`) + Python GO pipeline (`fetch_uniprot_go.py` → `plot_go_summary.py`; `93/101` RefSeq DEGs matched, `71` with GO).** |
| **3. Gene(s) of interest selection** | **Shared Decision** | Whole group | **Locked in:** Up = **`T285_RS04560`** (`WP_011162036.1`, phosphomevalonate kinase, `357` aa) + Down = **`T285_RS02655`** (`WP_023599350.1`, C1 family peptidase, `441` aa). |
| **4. AlphaFold 3 Server** (`alphafoldserver.com`) | **Run Separately** | **All 4 members** | AlphaFold 3 is stochastic (seed/sampling differences) and core to Lecture 4. Each member runs **at least 1 gene** — either (a) **2 members on the shared Up gene + 2 on the shared Down gene** (great for checking `pLDDT`/`PAE`/`pTM` reproducibility!) or (b) each member on a distinct top DEG. |
| **5. PyMOL on Group 04 AlphaFold 3 model(s)** | **Run Separately** | **All 4 members** | Personal visualization & structural interpretation (secondary structure, hydrophobicity, electrostatics, polar contacts/H-bonds). Each member renders their own AlphaFold 3 output. |

> **Summary rule:** Deterministic lookups (`FASTA`, functional annotation, `RCSB PDB` exercises) = **run once / split**; core hands-on & stochastic modeling (`AlphaFold 3`, `PyMOL` on predicted models) = **run separately**.

### 2.1 Blast2GO Bottleneck & Fast Alternatives (for All `101` Protein-Coding DEGs)

Blast2GO Basic queries the full NCBI `nr` database over throttled public queues (hours to a full day on laptops). **NCBI web `blastp` itself accepts up to `100,000` total residues** (`degs_101_proteins.faa` is **`39,320` aa**), though submitting all `101` proteins at once can trigger NCBI's *"CPU Usage limit exceeded"* throttle (split into **2–3 batches of ~35–50 sequences** if needed).

| Tool | Runtime (`101` proteins) | Output | Best For | Caveat |
| :--- | :---: | :--- | :--- | :--- |
| **NCBI web `blastp` (`swissprot` or `nr`)** | **~2–10 min** *(2–3 batches)* | Hit table (CSV/TSV) + native NCBI screenshots | **Primary trial (Step 2 Option A)** — official NCBI BLAST output | Can hit CPU-limit throttle; switch to 2–3 smaller batches or local `blastp` if throttled |
| **Local `blastp` vs. UniProt Swiss-Prot** (`ngs` env) | **< 1 min** | Clean TSV (`-outfmt 6`) for R GO charts | **Fast reproducible fallback (Step 2 Option B)** — zero queues | Swiss-Prot is smaller than `nr`; uncharacterized *L. johnsonii* proteins may lack hits |
| **eggNOG-mapper web** (`eggnog-mapper.embl.de`) | **~1–5 min** | GO terms (BP/MF/CC), COG categories, KEGG pathways, EC, PFAM, gene names | **Best annotation cross-check** for unmapped hypothetical proteins | Produces a `.tsv`/`.xlsx` table; plot GO charts with `clusterProfiler`/`ggplot2` |
| **UniProt ID Mapping** (`uniprot.org/id-mapping`) | **< 1 min** | Curated GO terms (BP/MF/CC), protein names, PDB / AlphaFold DB links | Converting `blastp` hit accessions → GO terms | Uncharacterized locus tags may return sparse GO terms |
| **Galaxy `eggNOG Mapper` / `InterProScan`** (`usegalaxy.eu`) | **~5–15 min** (cloud queue) | GO terms, domains, pathways (with full Galaxy job history) | Matches Report 1's Galaxy workflow with reproducible screenshots | Queue times vary near deadlines |
| **R `clusterProfiler` + `enricher()`** (local `ngs` env) | **< 10 sec** | Publication-grade BP/MF/CC barplots & dotplots | Turning BLAST/GO tables into clean report figures | Needs mapped GO terms |
| **Blast2GO Basic (reduced subset)** | **~10–30 min** | Native Blast2GO UI screenshots + GO summary | **Optional fallback** on the **top 10–20 DEGs** if the TA expects Blast2GO screenshots | Not representative of all `101` proteins — state clearly in Methods |

> **Chosen Step 2 strategy (completed):** **NCBI web `blastp` vs. `ClusteredNR`** (`RID: JHD73FCD014`, `Max target seqs = 50`, `E = 1e-5`) matched **`101 / 101` (`100.0%`)** proteins (`median 97.3%` identity, `median E = 0.0`; full `nr` hit the CPU limit). We used two short Python scripts, [fetch_uniprot_go.py](../report-02/scripts/fetch_uniprot_go.py) and [plot_go_summary.py](../report-02/scripts/plot_go_summary.py) ([GitHub Gist](https://gist.github.com/ht2905/da477d1a84e35e1af25ea06d6f24a4e1)), to fetch RefSeq GO terms from UniProt and plot the BP, MF, and CC bar charts (`go_bp_mf_cc_refseq.png` / `.pdf`).

---

## 3. End-to-End Pipeline (Report 1 → Report 2)

```mermaid
flowchart TD
  R1["Report 1 Output<br/>group-04_deseq2_significant.tsv<br/>(111 DEGs: 87 Up, 24 Down at |log2FC| >= 2, padj < 0.05)"]

  subgraph SA["Stage A — Lecture 2-3 Continuation (Run Once, Shared)"]
    FASTA["1. Galaxy Steps 9a-9d + clean_deg_proteins.py<br/>101 protein_coding DEGs (39,320 aa; 3 tRNA + 7 pseudogene dropped)"]
    B2G["2. NCBI web blastp vs ClusteredNR (DONE: 101/101)<br/>-> fetch_uniprot_go.py + plot_go_summary.py<br/>(BP / MF / CC PNG + PDF)"]
    GO["3. Selected Targets:<br/>Up: T285_RS04560 (357 aa) | Down: T285_RS02655 (441 aa)"]
    FASTA --> B2G --> GO
  end

  subgraph SB["Stage B — Lectures 4-5: 3D Prediction & PyMOL (All 4 Members)"]
    AF3["AlphaFold 3 Server<br/>Length, pLDDT, PAE, pTM / ipTM"]
    PYM["PyMOL on Own AF3 Model<br/>Secondary structure (ss H/S/L+), Hydrophobicity (color_h.py),<br/>Electrostatics (PDB2PQR + APBS), Polar contacts / H-bonds"]
    AF3 --> PYM
  end

  R1 --> FASTA
  GO --> AF3
```

### Verified Candidate Genes from Group 04's Report 1 Output

From [group-04_deseq2_significant.tsv](../dge/group-04_deseq2_significant.tsv) (`|log2FC| >= 2.0`, `padj < 0.05`), [genomic.gtf](../ref/genomic.gtf) (`CDS` span `÷ 3`, since `stop_codon` is separate), and [degs_101_proteins.faa](../report-02/fasta/degs_101_proteins.faa):

| Direction | Locus Tag | Symbol | RefSeq Protein ID | Length | Product | `log2FC` | `padj` | Why Good for Modeling |
| :---: | :--- | :--- | :--- | ---: | :--- | ---: | ---: | :--- |
| **Up** | `T285_RS04580` | `addA` | `WP_023599599.1` | **1,204 aa** | Helicase-exonuclease AddAB subunit AddA | `+3.03` | `5.94e-183` | Top-ranked hit, but **very large** (slower in AF3/APBS) |
| **Up** | **`T285_RS04560`** *(SELECTED)* | — | `WP_011162036.1` | **357 aa** | Phosphomevalonate kinase | `+3.26` | `2.54e-176` | **Chosen Up:** compact soluble enzyme; part of four neighboring lipid-synthesis genes (`T285_RS04555`–`T285_RS04570`) all upregulated together |
| **Up** | `T285_RS04630` | `recU` | `WP_004894883.1` | **203 aa** | Holliday junction resolvase RecU | `+3.66` | `5.34e-115` | Backup Up: very compact, clean DNA-repair fold |
| **Down** | **`T285_RS02655`** *(SELECTED)* | — | `WP_023599350.1` | **441 aa** | C1 family peptidase | `-2.11` | `1.08e-155` | **Chosen Down:** lowest `padj` among downregulated soluble enzymes |
| **Down** | `T285_RS01215` | — | `WP_023599170.1` | **341 aa** | Zinc-binding alcohol dehydrogenase family protein | `-2.90` | `1.29e-37` | **Recommended Down:** strong `log2FC`, compact, classic fold |

> **Tip:** Avoid transmembrane transporters (like `T285_RS00300`, MFS transporter) for your main comparison — water-soluble enzymes avoid membrane artifacts in `PDB2PQR`/`APBS` electrostatics and give cleaner `AlphaFold 3` confidence scores.

---

## 4. Recommended Report 2 Outline (`Report2_Group4.pdf`)

1. **Title Page & Table of Contents** (matching Report 1: Group 4 member table, submission date `2026-12-22`).
2. **Introduction & Link to Report 1**
   - Recap of *L. johnsonii* N6.2 bile stress dataset (`PRJNA964723`) and filtered DEG count (`111`: `87` Up, `24` Down).
   - Report 2 objectives: functional annotation (`blastp` + GO), AlphaFold 3 structure prediction, and PyMOL visualization.
3. **Section 1: Functional Annotation (Run Once — Shared)**
   - Galaxy Steps 9a–9d FASTA extraction (`111` DEGs → `108` CDS → **`101` `protein_coding`** via [clean_deg_proteins.py](../report-02/scripts/clean_deg_proteins.py)).
   - `blastp` screenshots & parameters (**NCBI web `blastp`** primary trial, or local `blastp` vs. Swiss-Prot fallback), UniProt GO Mapping, and R BP / MF / CC charts.
   - Biological interpretation under bile stress.
4. **Section 2: 3D Structure Prediction & Evaluation**
   - Selected Group 04 DEG(s) of interest (table with locus tag, symbol, product, `log2FC`, `padj`, UniProt/RefSeq ID, length).
   - **2.1 AlphaFold 3 Predictions (All 4 Members):** `pLDDT`, `PAE`, `pTM`/`ipTM` summary table comparing runs across members (consistency/seed variation), plus screenshots of predicted structures and confidence plots.
5. **Section 3: PyMOL 3D Visualization & Analysis**
   - **3.1 Group 04 Predicted Protein(s) (All 4 Members):** Secondary structure (`ss H/S/L+`), hydrophobicity (`color_h.py`), electrostatic potential (`PDB2PQR`/`APBS`, `[-10, 0, 10]`), and polar contacts/H-bonds.
   - **3.2 Lecture 5 Standard PDB Exercises (Split Once Across Group):** *(include if assigned)*
     - 4 Structural Levels: `1A3N`, `1GZX`, `3NIR`, `2MNR`, `1QTI`
     - Properties (`color_h`, electrostatics, H-bonds, `align`): `1MOE`, `1A2C`, `1HCL`, `4HHB`
     - Interface (`InterfaceResidues.py`): `1H4G`
6. **Section 4: Discussion & Conclusion**
   - Connect Report 1 DEGs → Blast2GO functional themes → 3D protein structure/function in bile stress.
   - Briefly note cross-member AlphaFold 3 consistency (mirroring Report 1's cross-member comparison) and limitations.
7. **References**

---

## 5. Local Tool Status (verified `2026-12-21`)

- **Installed in `mamba` env `ngs`:** `blastp`, `makeblastdb`
- **Installed in `mamba` env `sbvs`:** `pymol`, `pdb2pqr`, `apbs`
- **Repo scripts:** [clean_deg_proteins.py](../report-02/scripts/clean_deg_proteins.py) (done), [color_h.py](../../lectures/lecture-02-03/scripts/color_h.py), [InterfaceResidues.py](../../lectures/lecture-02-03/scripts/InterfaceResidues.py)
- **Web services:**
  - **NCBI web BLAST (`blastp`):** <https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins> *(primary Step 2 trial; `39,320` aa total)*
  - **AlphaFold Server:** <https://alphafoldserver.com/> *(start jobs early!)*
  - **UniProt ID Mapping:** <https://www.uniprot.org/id-mapping> *(hit accessions → BP / MF / CC)*
  - **eggNOG-mapper web (cross-check):** <http://eggnog-mapper.embl.de/>
  - **Blast2GO Basic (optional subset):** <https://www.biobam.com/blast2go-basic/> *(use on top 10–20 DEGs only if TA asks for native Blast2GO screenshots)*

---

## 6. Fast-Track 4-Person Schedule (Dec 20 → Dec 22, 1:00 PM)

| Window | Hoàng | Đông Trúc | Ánh Trúc | Ý Nhi |
| :--- | :--- | :--- | :--- | :--- |
| **Dec 21 AM (Now)** | **Done:** Galaxy Steps 9a–9d + `degs_101_proteins.faa` + NCBI web `blastp` (`ClusteredNR`). **Next:** GO Mapping → R charts. **Own:** submit **AlphaFold 3** | **Own:** submit **AlphaFold 3**; help draft **Sec 1 (GO annotation)** from Hoàng's shared export | **Own:** submit **AlphaFold 3** | **Own:** submit **AlphaFold 3** |
| **Dec 21 PM** | **Own:** **PyMOL** (own AF3). Draft **Sec 2.1** | **Own:** **PyMOL** (own AF3). Draft **Sec 1 (GO)** prose + captions | **Own:** **PyMOL** (own AF3). Draft **Intro + Sec 3.2 (first half)** | **Own:** **PyMOL** (own AF3). Draft **Sec 3.2 (second half) + Conclusion + Refs** |
| **Dec 22 AM (by 11:00)** | Merge all sections into one doc, build **AF3 cross-member comparison table**, export `Report2_Group4.pdf` | Proofread Blast2GO metrics & DEG numbers | Proofread PDB exercise captions & formatting | Final TOC page numbers & **submit by 12:30 PM** |
