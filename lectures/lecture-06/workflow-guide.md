# Lecture 6 Workflow Guide — *E. coli* Mitomycin C Response (Galaxy GUI + AlphaFold3)

This is a step-by-step **GUI replication guide** for the Lecture 6 individual assignment ([slides.pdf](slides.pdf)), structured so you can follow it directly in **Galaxy ([usegalaxy.eu](https://usegalaxy.eu/))**, **UniProt**, **AlphaFold Server**, and **PyMOL** — and capture every screenshot needed for the report.

Every parameter below was **empirically verified** against your chosen `PRJNA910221` FASTQs and the *E. coli* K-12 MG1655 reference (`GCF_000005845.2`) downloaded by [scripts/01_fetch_ena.sh](scripts/01_fetch_ena.sh).

---

## 1. Assignment Overview & Experimental Design

- **Paper:** [PMC10100721 (`spectrum.00317-23`)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10100721/pdf/spectrum.00317-23.pdf) — *E. coli* K-12 MG1655 exposed to 9 antibiotics.
- **BioProject / GEO:** **PRJNA910221** / **GSE220559**
- **Comparison:** **Water (vehicle control)** vs. **Mitomycin C (treatment)**
  - **Solvent check:** Mitomycin C is dissolved in **water** (unlike EM/CHL which require ethanol control) — valid pairing.
  - **Why this pair is great:** Mitomycin C crosslinks DNA and strongly induces the *E. coli* **SOS DNA-damage response** (*recA*, *lexA*, *sulA*, *dinB*, *umuC*, *umuD*).
- **Reference Genome:** *E. coli* K-12 MG1655 — RefSeq **`GCF_000005845.2`** (`ASM584v2`, `NC_000913.3`)

### Your 6 Chosen Samples (`PRJNA910221`)

All 6 runs are **Illumina HiSeq 2500, `PAIRED`, 150 bp × 2** (`5.86 GB` decimal / `5.46 GiB` binary total gzipped).

| SRR Accession | GEO Sample | Condition | Replicate | Read Pairs | Total Bases | Gzipped Size (R1 + R2) |
| :--- | :--- | :--- | :---: | ---: | ---: | ---: |
| `SRR22578513` | `GSM6806892` | `water` (control) | Rep 3 | 7,416,478 | 2,224,943,400 | 444 + 454 MiB |
| `SRR22578514` | `GSM6806891` | `water` (control) | Rep 2 | 8,264,965 | 2,479,489,500 | 490 + 497 MiB |
| `SRR22578515` | `GSM6806890` | `water` (control) | Rep 1 | 7,026,050 | 2,107,815,000 | 424 + 462 MiB |
| `SRR22578521` | `GSM6806883` | `mmc` (treatment) | Rep 3 | 7,589,886 | 2,276,965,800 | ~439 + 463 MiB |
| `SRR22578522` | `GSM6806882` | `mmc` (treatment) | Rep 2 | 7,630,376 | 2,289,112,800 | ~446 + 471 MiB |
| `SRR22578523` | `GSM6806881` | `mmc` (treatment) | Rep 1 | 8,393,472 | 2,518,041,600 | ~489 + 509 MiB |

### Required Deliverables (Slides 3–5)

1. Answer the research questions: *What is your case? What are you comparing? How does mitomycin C change gene expression in E. coli, and which cellular responses are associated with that change?*
2. Full RNA-seq pipeline in Galaxy (`FASTQ` → QC → trim → align → count → `DESeq2` → annotate → filter → volcano/heatmap/PCA) **with screenshots**.
3. Report the **top 10 significantly upregulated** and **top 10 significantly downregulated** genes.
4. Check whether **DNA repair / SOS response genes** (*recA*, *lexA*, *sulA*, *dinB*, *umuC*, *umuD*) are activated.
5. Pick **1 upregulated AND 1 downregulated gene** and predict both 3D protein structures with **AlphaFold3** ([alphafoldserver.com](https://alphafoldserver.com/)).
6. Analyze both 3D structures (`pLDDT`, `PAE`, `pTM`, fold/domains, functional sites).
7. Visualize **at least one** of the two structures in PyMOL with all three views:
   - **Secondary structure** (cartoon colored by helix/sheet/loop)
   - **Hydrophobicity** (surface)
   - **Electrostatic potential** (APBS / `pdb2pqr` surface in $k_BT/e$)

---

## 2. Empirical Parameter Verification (Why These Exact Settings)

Like in `group-project/reports/lab-report-01_group-04.pdf`, every key Galaxy parameter was verified locally on **`SRR22578513`** (first 200,000 read pairs) before setting up the Galaxy run:

| Check | Tool / Method | Observed Result | Optimal Galaxy Setting |
| :--- | :--- | :--- | :--- |
| **Library layout** | ENA API metadata | All 6 runs are `PAIRED`, 150 bp × 2 (`HiSeq 2500`) | **List of Dataset Pairs** (`Paired-end`) |
| **Adapter type** | `fastp --detect_adapter_for_pe` | R1: `AGATCGGAAGAGCACACGTCTGAACTCCAGTCA` (TruSeq Read 1)<br>R2: `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT` (TruSeq Read 2)<br>9,492 / 400,000 reads (`2.37%`) had adapter bases trimmed; insert-size peak = `226 bp` | Trimmomatic **`TruSeq3 (additional seqs) (paired-ended, for MiSeq and HiSeq)`** (`TruSeq3-PE-2`) |
| **Raw read quality** | `fastp` pre-filter | R1: `98.38%` ≥ Q20, `95.10%` ≥ Q30<br>R2: `98.36%` ≥ Q20, `94.78%` ≥ Q30<br>`99.82%` passed; dup rate `16.71%` | Gentle trimming: `SLIDINGWINDOW:4:15`, `LEADING:3`, `TRAILING:3`, `MINLEN:36` |
| **Reference & splicing** | `HISAT2 --no-spliced-alignment` vs. `GCF_000005845.2` | **`98.95%` overall alignment rate** (`96.59%` concordant unique, `1.18%` concordant multi, `2.23%` discordant/unmapped) | Upload `GCF_000005845.2` `.fna` + `.gtf`; **Disable spliced alignment** |
| **Strandedness** | `featureCounts -t gene -g gene_id -p --countReadPairs` | `-s 0` (Unstranded): `189,940` assigned (`93.3%` of `203,571` total)<br>`-s 1` (Forward): `5,251` assigned (`2.6%` of total; `2.7%` of strand-assigned)<br>`-s 2` (Reverse): **`187,709` assigned** (**`92.2%` of total**; **`97.3%` strand specificity** vs. `s1 + s2`) | HISAT2: **`Reverse (RF)`**<br>featureCounts: **`Stranded (Reverse)` (`-s 2`)** |
| **GTF feature type** | `genomic.gtf` inspection + `featureCounts` comparison | `4,651` `gene` (`4,290` `protein_coding`, `145` `pseudogene`, `107` `ncRNA`, `86` `tRNA`, `22` `rRNA`, `1` `other` = `ssrA`), `4,340` `CDS`, `216` `exon`<br>`-t gene`: `187,709` assigned (`3,507` `NoFeatures`)<br>`-t CDS`: `157,728` assigned (`34,342` `NoFeatures` — extra `30,835` are mostly `ssrA` tmRNA [`23,543`] and `ncRNA` [`5,955`], not rRNA) | **`gene`** (NOT `exon` or `CDS`; check whether `ssrA`/ncRNAs dominate top `DESeq2` rows or size factors) |
| **GTF attribute IDs** | `genomic.gtf` col 9 inspection | `gene_id "b0001"; ... gene "thrL"; locus_tag "b0001";` | featureCounts: **`gene_id`**<br>Annotate DESeq2: feature **`gene`**, attribute **`gene`** |

### Full 12-File Raw FastQC / MultiQC Summary

Generated locally with `MultiQC` ([l06_multiqc_report.html](work/qc/l06_multiqc_report.html)) across all 12 downloaded `.fastq.gz` files:

- **Uniform read length:** `150 bp` across all 12 files; **`per_base_sequence_quality`**, **`per_sequence_quality_scores`**, **`per_base_n_content`**, and **`adapter_content`** all **`pass`**.
- **GC content:** `51–52%` (matches *E. coli* K-12 MG1655 genome ~`50.8%`).
- **Expected bacterial RNA-seq flags:** `sequence_duplication_levels` (`fail`, only `16.3–21.5%` unique), `overrepresented_sequences` (`warn`/`fail`), and `per_base_sequence_content` (`warn`/`fail` from random hexamer priming) are normal for prokaryotic RNA-seq and persist after trimming.
- **Minor flags to mention in your report:** `per_tile_sequence_quality` (`fail` on R1 of 5/6 samples — HiSeq 2500 tile artifact, acceptable because overall base quality passes) and `per_sequence_gc_content` (`warn`/`fail`, strongest on `SRR22578521_1` and `SRR22578522_1` — driven by abundant non-coding RNAs that remain after rRNA depletion: **18/20** top overrepresented sequences map to **`ssrA`** [`b2621`, tmRNA, `12.54%` of assigned fragments] and **2/20** map to **`rnpB`** [`b3123`, RNase P RNA, `2.19%`], while `rRNA` is `3 / 187,709` [`0.00%`]).

| File | Read Pairs | %GC | % Unique | Per-Base Qual | Per-Tile Qual | Per-Base Content | Per-Seq GC | Adapter | Overrep. |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `SRR22578513_1` | 7,416,478 | 52% | 20.1% | `pass` | `fail` | `warn` | `warn` | `pass` | `fail` |
| `SRR22578513_2` | 7,416,478 | 51% | 17.2% | `pass` | `pass` | `fail` | `pass` | `pass` | `warn` |
| `SRR22578514_1` | 8,264,965 | 52% | 19.4% | `pass` | `fail` | `warn` | `warn` | `pass` | `fail` |
| `SRR22578514_2` | 8,264,965 | 52% | 16.3% | `pass` | `pass` | `fail` | `warn` | `pass` | `warn` |
| `SRR22578515_1` | 7,026,050 | 52% | 20.8% | `pass` | `pass` | `fail` | `warn` | `pass` | `fail` |
| `SRR22578515_2` | 7,026,050 | 52% | 20.3% | `pass` | `pass` | `fail` | `pass` | `pass` | `warn` |
| `SRR22578521_1` | 7,589,886 | 51% | 20.6% | `pass` | `fail` | `fail` | `fail` | `pass` | `fail` |
| `SRR22578521_2` | 7,589,886 | 51% | 19.3% | `pass` | `pass` | `fail` | `warn` | `pass` | `fail` |
| `SRR22578522_1` | 7,630,376 | 51% | 21.5% | `pass` | `fail` | `fail` | `fail` | `pass` | `fail` |
| `SRR22578522_2` | 7,630,376 | 51% | 19.9% | `pass` | `pass` | `fail` | `warn` | `pass` | `fail` |
| `SRR22578523_1` | 8,393,472 | 51% | 18.7% | `pass` | `fail` | `fail` | `warn` | `pass` | `fail` |
| `SRR22578523_2` | 8,393,472 | 51% | 16.6% | `pass` | `pass` | `fail` | `warn` | `pass` | `fail` |

---

## 3. End-to-End Galaxy GUI Pipeline (`usegalaxy.eu`)

> [!IMPORTANT]
> **Screenshot checklist (for your report):** Save screenshots of (1) Galaxy History with the paired collection & completed tools, (2) MultiQC #1 (raw), (3) MultiQC #2 (post-Trimmomatic), (4) MultiQC #3 (HISAT2 mapping), (5) MultiQC #4 (featureCounts), (6) DESeq2 diagnostic PDF (PCA, dispersion, MA, p-value histogram), (7) Volcano Plot, (8) Filtered DEG table, and (9) your AlphaFold3 + PyMOL figures.

### Step 0 — Create History, Fetch Reads & Reference

1. Open [usegalaxy.eu](https://usegalaxy.eu/) and create a new history named **`L06_Ecoli_MMC_vs_Water`**.
2. **Download the 6 paired SRRs into Galaxy:**
   - Tool: **Faster Download and Extract Reads in FASTQ** (`fasterq-dump`)
   - **Select input type:** `List of SRA accession, one per line`
   - Paste (or upload [work/srr-list.txt](work/srr-list.txt)):
     ```text
     SRR22578513
     SRR22578514
     SRR22578515
     SRR22578521
     SRR22578522
     SRR22578523
     ```
   - This automatically produces a **Paired-end data** collection (6 pairs = 12 `.fastq.gz` files). Verify all 6 SRRs appear inside the paired collection!
3. **Fetch the *E. coli* K-12 MG1655 reference (`GCF_000005845.2`):**
   - Tool: **NCBI Datasets Genomes** (or upload `GCF_000005845.2_ASM584v2_genomic.fna` and `genomic.gtf` from your local `work/ref/ncbi_dataset/data/GCF_000005845.2/`)
   - Input accession: **`GCF_000005845.2`**
   - File type to download: check **`Genome sequence (FASTA)`** and **`GTF annotation`** (keep `genomic.gtf` — NOT `genomic.gff`).
   - Rename the two datasets clearly in your history: `MG1655_genomic.fna` and `MG1655_genomic.gtf`.
   - **If `NCBI Datasets Genomes` outputs 1-element collections** instead of standalone datasets (causing HISAT2 to fail with `Received 6 inputs for 'library|input_1' and 1 inputs for 'reference_genome|history_item', these should be of equal length`), collapse both before Step 4 / Step 5:
     - Tool: **Collapse Collection** (*into single dataset*)
     - **Collection of files to collapse:** select `MG1655_genomic.fna` (repeat for `MG1655_genomic.gtf`)
     - When selecting the reference in HISAT2 (with the **single-page dataset icon**), open the collapsed output and pick its **only element** (it may appear as `<id>: (hidden) Collapse Collection`).
     - If the output is still `fasta.gz` and doesn't appear under HISAT2's single-dataset dropdown, click **pencil icon → Convert → Decompress** (`fasta.gz` → `fasta`).

### Step 1 — Initial QC: `FastQC` → `Flatten collection` → `MultiQC`

1. Tool: **FastQC**
   - **Raw read data from your current history:** select the **Paired** collection from Step 0 (click the folder icon).
   - Leave all other options at default.
2. **Critical bug fix (same as Group 04 report §2.2.1):**
   - Tool: **Flatten collection**
   - **Input Collection:** select FastQC's **`RawData`** collection (output of Step 1.1).
   - *Why:* Without flattening, Paired FastQC outputs datasets named `forward` and `reverse` for every sample, so MultiQC overwrites them and only shows 2 rows instead of 12!
3. Tool: **MultiQC**
   - **Which tool was used generate logs?:** `FastQC`
   - **FastQC output:** `Raw data` → select the **flattened** collection from Step 1.2.
   - **Title:** `Lecture 06 — Raw Read QC (PRJNA910221)`
   - Inspect the HTML report: confirm all **12 rows** (6 × R1/R2) appear, Phred scores are high (Q35+), and note any adapter content / duplication / 5' hexamer bias.

### Step 2 — Adapter & Quality Trimming: `Trimmomatic`

- Tool: **Trimmomatic**
- **Single-end or paired-end reads?:** `Paired-end (as collection)`
- **Input FASTQ files (R1/R2 pair):** select the raw **Paired** collection from Step 0.
- **Perform initial ILLUMINACLIP step?:** **`Yes`**
  - **Select standard adapter sequences:** **`TruSeq3 (additional seqs) (paired-ended, for MiSeq and HiSeq)`**
  - Leave default thresholds (`seed_mismatches = 2`, `palindrome_clip_threshold = 30`, `simple_clip_threshold = 10`, `min_adapter_len = 8`, `keep_both_reads = True`).
- **Trimmomatic Operations:**
  1. `Sliding window trimming (SLIDINGWINDOW)` — Number of bases to average across: **`4`**, Average quality required: **`15`**
  2. `Cut bases off the start of a read, if below a threshold quality (LEADING)` — Minimum quality: **`3`**
  3. `Cut bases off the end of a read, if below a threshold quality (TRAILING)` — Minimum quality: **`3`**
  4. `Drop reads below a specified length (MINLEN)` — Minimum length: **`36`**
- **Note the output:** Trimmomatic produces a **`paired`** collection (use this downstream) and an **`unpaired`** collection (ignore).

### Step 3 — Post-Trim QC: `FastQC` → `Flatten collection` → `MultiQC`

1. Run **FastQC** on Trimmomatic's **`paired`** output collection.
2. Run **Flatten collection** on the new **`RawData`** collection.
3. Run **MultiQC** (`FastQC` → `Raw data` → new flattened collection).
   - **Sanity check:** Adapter content drops below `0.1%`, sequence length distribution shows a minor warning (expected after trimming), and per-base quality stays high across all 12 files.

### Step 4 — Alignment: `HISAT2` → `MultiQC`

1. Tool: **HISAT2**
   - **Source for the reference genome:** **`Use a genome from history`** → select the single element from `Collapse Collection` (e.g., `168: (hidden) Collapse Collection`) using the **single-page dataset icon**, NOT the folder/collection icon — confirm *"mapped over this tool"* only appears under **`Paired Collection *`**.
   - **Is this a single or paired library:** **`Paired-end Dataset Collection`** → Trimmomatic's **`paired`** output collection
   - **Specify strand information:** **`Reverse (RF)`**
   - **Spliced alignment options → Advanced options:** **`Disable spliced alignment`** (check `Yes` / `--no-spliced-alignment` — **bacteria have no introns!** Defaults to off; when enabled, `maxins` defaults to `500`, which suits the observed `226 bp` insert-size peak.)
   - **Summary Options:** check **`Output alignment summary in a more machine-readable way`** (for MultiQC) and **`Print alignment summary`**.
2. Tool: **MultiQC**
   - **Which tool was used generate logs?:** `HISAT2`
   - **HISAT2 output:** select the HISAT2 **summary** collection.
   - **Sanity check:** Expect **~98–99% overall alignment rate** across all 6 samples.

### Step 5 — Read Counting: `featureCounts` → `MultiQC`

1. Tool: **featureCounts**
   - **Alignment file:** select the **HISAT2 BAM collection**
   - **Specify strand information:** **`Stranded (Reverse)`** (`-s 2`)
   - **Gene annotation file:** **`A GFF/GTF file in your history`** → `MG1655_genomic.gtf`
   - **GFF feature type filter:** **`gene`** *(NOT `exon`, NOT `CDS` — keeps rRNA/ncRNA/gene counts cleanly aligned with `4,651` gene rows)*
   - **GFF gene identifier:** **`gene_id`**
   - **Options for paired-end reads:**
     - **Count fragments instead of reads:** **`Enabled; count fragments (or templates) instead of reads`**
     - **Only allow fragments with both reads aligned:** **`Yes`**
     - **Exclude chimeric fragments:** **`Yes`**
2. Tool: **MultiQC**
   - **Which tool was used generate logs?:** `featureCounts`
   - **Output of featureCounts:** select the featureCounts **summary** collection.
   - **Sanity check:** Expect **~90–94% Assigned** fragments across all 6 samples (and `4,651` rows in each count table).

### Step 6 — Differential Expression: `DESeq2`

*(Note: `group-project/docs/reports/lab-report-01_group-04.pdf` §2.2.5 assigns the 3 treatment and 3 control count files to Factor Level 1 and Level 2, without documenting the collection-splitting step.)*

#### Step 6a — Split `featureCounts: Counts` into Two Collections (Control & Treatment)

Because `featureCounts` outputs a single 6-element **Counts** collection, split it before running `DESeq2`:

1. **Upload the two 3-line accession lists** (or paste via **Upload Data → Paste/Fetch data**):
   - [work/srr-mmc.txt](work/srr-mmc.txt):
     ```text
     SRR22578521
     SRR22578522
     SRR22578523
     ```
   - [work/srr-water.txt](work/srr-water.txt):
     ```text
     SRR22578513
     SRR22578514
     SRR22578515
     ```
2. Run **Filter collection** (*Filter list* / `Filter from collection`) **twice** on your `featureCounts: Counts` collection:
   - **Run 1 (`mmc`):** supply `srr-mmc.txt` → choose **`Remove if identifiers are absent`** (keeps only the 3 `mmc` count files). Rename the output collection `counts_mmc`.
   - **Run 2 (`water`):** supply `srr-water.txt` → choose **`Remove if identifiers are absent`** (keeps only the 3 `water` count files). Rename the output collection `counts_water`.

*(Alternative: in modern Galaxy versions you can also click the `featureCounts: Counts` collection, tag each element `#mmc` / `#water`, and select those tags directly in `DESeq2` without creating two new collections.)*

#### Step 6b — Run `DESeq2`

- Tool: **DESeq2**
- **1: Factor:**
  - **Factor name:** **`condition`**
  - **1: Factor level:** **`mmc`** (treatment — **FIRST** so positive $\log_2\text{FC}$ = **upregulated in mitomycin C**)
    - Select the **`counts_mmc`** collection (or the 3 Mitomycin C count files: **`SRR22578521`**, **`SRR22578522`**, **`SRR22578523`**)
  - **2: Factor level:** **`water`** (control — **SECOND**)
    - Select the **`counts_water`** collection (or the 3 Water count files: **`SRR22578513`**, **`SRR22578514`**, **`SRR22578515`**)
- **Files have header?:** **`Yes`**
- **Choice of Input data:** `Count data (from featureCounts or similar)`
- **Advanced options:** keep **`lfc_shrinkage_type` = `none`** (default) so `DESeq2` retains all 7 columns (`c3` = `log2FoldChange`, `c6` = `pvalue`, `c7` = `padj`). Enabling `apeglm`/`ashr` drops the Wald `stat` column and shifts `pvalue`/`padj` to `c5`/`c6`, which breaks the `Filter1` and `Volcano Plot` column indices below.
- **Output options** (multi-select):
  - Select **`Output normalized counts table`** (`normCounts`) *(for `Heatmap2`)*
  - Select **`Generate plots for visualizing the analysis results`** (`pdf`) *(produces PCA, sample distance heatmap, dispersion plot, MA plot, p-value histogram)*
- **Sanity check:** In the PCA PDF, `water` (3 replicates) and `mmc` (3 replicates) should separate strongly along **PC1**.

### Step 7 — Annotate, Filter & Plot DEGs

1. **Annotate DESeq2 output with *E. coli* gene symbols** (so plots show `recA`, `sulA`, etc. instead of `b2699`, `b0958`):
   - Tool: **Annotate DESeq2/DEXSeq output tables**
   - **Tabular output of DESeq2/DEXSeq:** select the `DESeq2 result file`
   - **Mode (`mode`):** `degseq` *(for DESeq2 output)*
   - **Reference annotation in GFF/GTF format:** `MG1655_genomic.gtf`
   - **GFF feature type:** **`gene`**
   - **GFF feature attribute:** **`gene_id`** *(matches column 1 of `DESeq2`)*
   - **Additional GFF attributes:** **`gene`** *(NOT `gene_name` — bacterial RefSeq GTF uses `gene`! Appended as column **`c8`**)*
2. **Filter significantly differentially expressed genes (copy-paste):**
   - Tool: **Filter data on any column using simple expressions**
   - **Filter:** select the **annotated** DESeq2 table (keep **`Number of header lines to skip` = `0`** — Galaxy `DESeq2` output has no header)
   - **With following condition:**
     - Strict (|FC| ≥ 4×, matches Group 04 report §2.2.8):
       ```text
       c7 < 0.05 and (c3 > 2 or c3 < -2)
       ```
     - Standard (|FC| ≥ 2×, if you want more genes in the list):
       ```text
       c7 < 0.05 and (c3 > 1 or c3 < -1)
       ```
   - *(Note: column `c3` = `log2FoldChange`, `c7` = `padj`. In Galaxy's Filter tool, `"NA"` strings are excluded when numeric comparison runs, or double-check the top rows contain real numbers.)*
3. **Find Top 10 Up & Top 10 Down:**
   - Tool: **Sort** on the filtered table by column `3` (`log2FoldChange`), **Numerical sort**:
     - `Descending` → top 10 rows = **Top 10 Upregulated**
     - `Ascending` → top 10 rows = **Top 10 Downregulated**
4. **Check the SOS response genes (Slide 5 #2):**
   Use **Filter data** or inspect the annotated DESeq2 table directly for these exact IDs (verified in `MG1655_genomic.gtf`):

   | `gene_id` | `gene` Symbol | Role in *E. coli* SOS Response |
   | :--- | :--- | :--- |
   | `b2699` | **`recA`** | Master DNA-damage sensor & LexA co-protease activator |
   | `b4043` | **`lexA`** | Transcriptional repressor of the SOS regulon (autoregulated) |
   | `b0958` | **`sulA`** | Cell-division inhibitor (blocks FtsZ ring while DNA repairs) |
   | `b0231` | **`dinB`** | DNA polymerase IV (translesion synthesis) |
   | `b1184` | **`umuC`** | DNA polymerase V subunit (mutagenic repair) |
   | `b1183` | **`umuD`** | DNA polymerase V regulatory subunit |

5. **Volcano Plot:**
   - Tool: **Volcano Plot**
   - Input: **annotated** DESeq2 table
   - FDR (`padj`) column: `7`, P-value column: `6`, Log2FC column: `3`, Labels column: **`8`** (the appended `gene` symbol column)
   - Significance threshold: **`0.05`**, LogFC threshold: **`1.0`** (or **`2.0`** to match your filter)
6. **Heatmap (optional bonus, matches Group 04):**
   - Tool: **Heatmap2** using the normalized counts table from DESeq2, filtered to your top 30–50 DEGs (log-transformed / Z-scored by row).

---

## 4. Downstream 3D Structure Prediction & Visualization (GUI)

### Step 8 — Pick 1 Upregulated + 1 Downregulated Gene & Fetch Sequences

1. From your **Top 10 Up** and **Top 10 Down** tables, pick **1 upregulated** (e.g., `recA` or `sulA` if in top hits) and **1 downregulated** protein-coding gene.
   - Prefer **single-chain soluble proteins** of reasonable length (`100–600 aa`) for clean AlphaFold3 models and clear electrostatic surfaces. *(If you pick a protein that functions as an oligomer or nucleoprotein complex in vivo — e.g., `recA` forms ATP/ssDNA-bound helical filaments and `sulA` acts as a dimer/complex with FtsZ — note the monomer assumption in your structural analysis.)*
2. Search each gene on [UniProt](https://www.uniprot.org/) with query e.g. `gene:recA AND organism_id:83333 AND reviewed:true`:
   - Confirm **Reviewed (Swiss-Prot)** and organism ***Escherichia coli* (strain K12)** (taxon ID **`83333`**).
   - Copy the canonical **FASTA** amino acid sequence.

### Step 9 — Predict 3D Structures with AlphaFold3

1. Open [AlphaFold Server](https://alphafoldserver.com/) and sign in.
2. Run **2 separate jobs** (1 upregulated protein, 1 downregulated protein; keep monomer unless a cofactor/oligomer is essential and note it).
3. Download both output `.zip` archives into `lectures/lecture-06/work/structures/`.
4. Record and analyze all **Slide 5 #4 metrics**:
   - **Global `pTM`** (from `summary_confidences_0.json`; standard AF3 cutoff `> 0.5` indicates a likely similar overall fold, `> 0.7` conservative working cutoff, `> 0.8` high confidence)
   - **Mean & range `pLDDT`** (B-factor column of `model_0.cif`: `> 90` very high, `70–90` confident, `50–70` low, `< 50` very low / likely disordered)
   - **PAE plot** (from the web UI or `full_data_0.json`) — identify rigid domains vs. flexible loops
   - Compare active-site / binding motifs against UniProt annotations.

### Step 10 — PyMOL GUI Figures (Secondary Structure, Hydrophobicity, Electrostatics)

Launch PyMOL from your `sbvs` environment (prepend `QT_QPA_PLATFORM=xcb` if the viewport renders blank on Wayland):

```bash
QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol
```

Do all three required views on **at least one** of your two AlphaFold3 models (`model_0.cif`):

1. **Secondary structure:** `S → cartoon`, `C → by ss` (helix/sheet/loop), `bg_color white`, then `File → Export Image As → PNG` (save as `secondary.png`).
2. **Hydrophobicity:** Load `color_h` (e.g., [lectures/lecture-02-03/scripts/color_h.py](../lecture-02-03/scripts/color_h.py), which uses the **Eisenberg 1984 normalized consensus hydrophobicity scale** — cite this scale in your figure caption), run `color_h`, show `S → surface`, export `hydrophobic.png`.
3. **Electrostatic potential:** Convert/save `model_0.cif` as `model_0.pdb` (`File → Export Molecule...`), open `Plugin → APBS Electrostatics` → **Run** → red (−5 $k_BT/e$, negative) to blue (+5 $k_BT/e$, positive) surface → export `electrostatic.png`.
   - Tip: keep the exact same camera angle across all 3 renders (`get_view` → paste `set_view`).

---

## 5. Common Gotchas Checklist

1. **Forgetting `Flatten collection` after FastQC:** MultiQC silently overwrites R1/R2 files and shows only 2 rows instead of 12.
2. **Leaving `HISAT2` splicing ON:** Bacteria have no introns — always **Disable spliced alignment**.
3. **Wrong `featureCounts` feature type (`exon` or `CDS`):** Always use **`gene`** (4,651 rows vs. 216 `exon` rows; avoids losing ~30k non-CDS reads per 200k pairs — mostly `ssrA` tmRNA and `ncRNA`, not rRNA). Note that `DESeq2` will include `ssrA`/`ncRNA` rows alongside protein-coding genes, so inspect whether they dominate your top hits.
4. **Wrong strandedness (`Unstranded` or `Forward`):** Empirically verified as **`Reverse (RF)`** in HISAT2 and **`Stranded (Reverse)` (`-s 2`)** in `featureCounts` (`92.2%` total `Assigned`, `97.3%` strand specificity).
5. **Inverted `DESeq2` factor order:** Put **`mmc` FIRST** and **`water` SECOND** so upregulated genes in mitomycin C have positive $\log_2\text{FC}$.
6. **Using `gene_name` instead of `gene` in Annotate DESeq2:** RefSeq bacterial GTF uses **`gene`** for gene symbols (like `recA`, `sulA`).
7. **`NCBI Datasets Genomes` outputs 1-element collections:** Run **Collapse Collection** (*into single dataset*) on `MG1655_genomic.fna` (and `MG1655_genomic.gtf` if needed), decompress `fasta.gz` → `fasta` if needed, and select its **single element** (may show as `(hidden) Collapse Collection`) via the **single-page icon** in HISAT2 / `featureCounts` — otherwise Galaxy tries to batch-map 1 reference against 6 paired reads and errors out.
