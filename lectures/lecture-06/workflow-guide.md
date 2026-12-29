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

Like in `group-project/docs/reports/lab-report-01_group-04.pdf`, every key Galaxy parameter was verified locally on **`SRR22578513`** (first 200,000 read pairs) before setting up the Galaxy run:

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

Generated locally with `MultiQC` ([l06_multiqc_report.html](results/qc/l06_multiqc_report.html)) across all 12 downloaded `.fastq.gz` files:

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
> **Screenshot checklist (for your report):** Save screenshots of (1) Galaxy History with the paired collection & completed tools ([step-0_galaxy-history-overview.png](report/screenshots/step-0_galaxy-history-overview.png)), (2) MultiQC #1 (raw), (3) MultiQC #2 (post-Trimmomatic), (4) MultiQC #3 (HISAT2 mapping), (5) MultiQC #4 (featureCounts), (6) DESeq2 diagnostic PDF (PCA, dispersion, MA, p-value histogram), (7) the 4 standardized Step 7 figures in `results/figures/`, (8) Filtered DEG / SOS tables, and (9) your AlphaFold3 + PyMOL figures.

### Step 0 — Create History, Fetch Reads & Reference

1. Open [usegalaxy.eu](https://usegalaxy.eu/) and create a new history named **`L06_Ecoli_MMC_vs_Water`**.
2. **Download the 6 paired SRRs into Galaxy:**
   - Tool: **Faster Download and Extract Reads in FASTQ** (`fasterq-dump`)
   - **Select input type:** `List of SRA accession, one per line`
   - Paste (or upload [data/srr-list.txt](data/srr-list.txt)):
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
   - Tool: **NCBI Datasets Genomes** (or upload `GCF_000005845.2_ASM584v2_genomic.fna` and `genomic.gtf` from your local `data/ref/ncbi_dataset/data/GCF_000005845.2/`)
   - Input accession: **`GCF_000005845.2`**
   - File type to download: check **`Genome sequence (FASTA)`** and **`GTF annotation`** (keep `genomic.gtf` — NOT `genomic.gff`).
   - Rename the two datasets clearly in your history: `MG1655_genomic.fna` and `MG1655_genomic.gtf`.
   - **If `NCBI Datasets Genomes` outputs 1-element collections** instead of standalone datasets (causing HISAT2 to fail with `Received 6 inputs for 'library|input_1' and 1 inputs for 'reference_genome|history_item', these should be of equal length`), collapse both before Step 4 / Step 5:
     - Tool: **Collapse Collection** (*into single dataset*)
     - **Collection of files to collapse:** select `MG1655_genomic.fna` (repeat for `MG1655_genomic.gtf`)
     - When selecting the reference in HISAT2 (with the **single-page dataset icon**), open the collapsed output and pick its **only element** (it may appear as `<id>: (hidden) Collapse Collection`).
     - If the output is still `fasta.gz` and doesn't appear under HISAT2's single-dataset dropdown, click **pencil icon → Convert → Decompress** (`fasta.gz` → `fasta`).

### Step 1 — Initial QC: `Flatten collection` → `FastQC` → `MultiQC`

1. **Critical bug fix (flatten *before* FastQC, NOT after):**
   - Tool: **Flatten collection**
   - **Input Collection:** select the raw **Paired** collection from Step 0 (e.g., collection `23`).
   - **Join collection identifiers using:** `underscore ( _ )`
   - *Why (problem encountered in Galaxy `MultiQC 1.35+galaxy8`):* Running `FastQC` on a paired collection and flattening *afterward* (as in the original Group 04 report) failed to prevent overwriting: `FastQC` wrote generic `forward` / `reverse` strings into the `Filename` line **inside** each `fastqc_data.txt`, and `MultiQC` reads that internal `Filename` field rather than the outer collection identifier. As a result, both Galaxy raw (`77`) and trimmed (`157`) MultiQC reports collapsed all 12 files into just **2 rows (`forward` and `reverse`)**. Flattening the FASTQ paired collection *first* as a side branch (it does not duplicate disk space) produces unique names (`SRR22578513_forward` … `SRR22578523_reverse`) **before** `FastQC` runs, keeping your original paired collection intact for `Trimmomatic` and `HISAT2`.
   - *How handled for this report:* The two collapsed Galaxy MultiQC reports (`77` and `157`) were discarded and replaced with complete 12-file local `FastQC` + `MultiQC` reports ([l06_multiqc_report.html](results/qc/l06_multiqc_report.html) for raw reads and `results/qc/trimmed/l06_trimmed_multiqc_report.html` for trimmed reads) run with identical `Trimmomatic 0.41` parameters. Downstream Galaxy `HISAT2`, `featureCounts`, and `DESeq2` were completely unaffected.
2. Tool: **FastQC**
   - **Raw read data from your current history:** select the **flattened** 12-file list from Step 1.1.
   - Leave all other options at default.
3. Tool: **MultiQC**
   - **Which tool was used generate logs?:** `FastQC / Falco`
   - **FastQC output:** `Raw data` → select the `FastQC` **`RawData`** collection directly (no second flatten needed).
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

### Step 3 — Post-Trim QC: `Flatten collection` → `FastQC` → `MultiQC`

1. Run **Flatten collection** on Trimmomatic's **`paired`** output collection (separator `underscore ( _ )`) — keeps the original paired collection intact for `HISAT2`.
2. Run **FastQC** on that flattened 12-file list.
3. Run **MultiQC** (`FastQC / Falco` → `Raw data` → new `RawData` collection, no second flatten needed).
   - **Sanity check:** All **12 rows** appear, adapter content drops below `0.1%`, sequence length distribution shows a minor warning (expected after trimming), and per-base quality stays high across all 12 files.
   - **Verified output:** [l06_trimmed_multiqc_report.html](results/qc/trimmed/l06_trimmed_multiqc_report.html) (`98.94–99.35%` both surviving across all 6 pairs; exact single-read parity with Galaxy `Trimmomatic 0.41`). All 12 trimmed files pass `adapter_content` and overall base quality; `per_tile_sequence_quality` flips from `fail` → `pass` on `SRR22578513_1_paired` and `SRR22578514_1_paired`, while remaining `fail` on the three MMC R1 files (`SRR22578521_1`, `SRR22578522_1`, `SRR22578523_1`).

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
   - **Verified output:** [l06_hisat2_multiqc_report.html](results/align/l06_hisat2_multiqc_report.html) · [stats](results/align/multiqc_hisat2_stats.tabular) (**`99.62–99.77%`** overall alignment across all 6 SRRs).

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
   - **Verified output:** [l06_featurecounts_multiqc_report.html](results/counts/l06_featurecounts_multiqc_report.html) · [stats](results/counts/multiqc_featurecounts_stats.tabular) (**`90.64–93.41%`** assigned, `6.55M–7.88M` fragments).

### Step 6 — Differential Expression: `DESeq2`

*(Note: `group-project/docs/reports/lab-report-01_group-04.pdf` §2.2.5 assigns the 3 treatment and 3 control count files to Factor Level 1 and Level 2, without documenting the collection-splitting step.)*

#### Step 6a — Split `featureCounts: Counts` into Two Collections (Control & Treatment)

Because `featureCounts` outputs a single 6-element **Counts** collection, split it before running `DESeq2`:

1. **Upload the two 3-line accession lists** (or paste via **Upload Data → Paste/Fetch data**):
   - [data/srr-mmc.txt](data/srr-mmc.txt):
     ```text
     SRR22578521
     SRR22578522
     SRR22578523
     ```
   - [data/srr-water.txt](data/srr-water.txt):
     ```text
     SRR22578513
     SRR22578514
     SRR22578515
     ```
2. Run **Filter collection** (*Filter list* / `Filter from collection`) on your `featureCounts: Counts` collection:
   - Supply `srr-mmc.txt` → choose **`Remove if identifiers are absent`**.
   - Use the **`filtered`** output (`counts_mmc`, the 3 `mmc` count files) for Factor level 1, and the **`discarded`** output (`counts_water`, the 3 `water` count files) for Factor level 2 — single-pass split with zero duplication (matches our actual Galaxy run: `221: filtered` and `225: discarded` in `DESeq2 2.11.40.8+galaxy8`).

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
- **Advanced options:** keep **`lfc_shrinkage_type` = `none`** (default) so `DESeq2` retains all 7 columns (`c3` = `log2FoldChange`, `c6` = `pvalue`, `c7` = `padj`). Enabling `apeglm`/`ashr` drops the Wald `stat` column and shifts `pvalue`/`padj` to `c5`/`c6`, which trips the 7-column assertion in `02_summarize_deseq2.py` (and breaks the optional Galaxy `Volcano Plot` column indices at the end of Step 7).
- **Output options** (multi-select):
  - Select **`Generate plots for visualizing the analysis results`** (`pdf`) *(produces PCA, sample distance heatmap, dispersion plot, MA plot, p-value histogram)*
  - *(Optional: `Output normalized counts table` if you ever want to plot custom heatmaps)*
- **Sanity check:** In the PCA PDF, `water` (3 replicates) and `mmc` (3 replicates) should separate strongly along **PC1**.
- **Verified output:** [deseq2_plots.pdf](results/deseq2/deseq2_plots.pdf) (split into vector PDFs + 300 DPI PNGs in [results/figures/deseq2/](results/figures/deseq2/): `deseq2_pca` [`PC1 = 82%`, `PC2 = 8%` — the two lower-PC2 samples `SRR22578514` and `SRR22578523` are the two ~10% deeper libraries], `deseq2_sample_distances`, `deseq2_dispersion`, `deseq2_pvalue_hist`, `deseq2_ma_plot`). Run with Galaxy **`DESeq2 2.11.40.8+galaxy8`**.

### Step 7 — Annotate, Filter & Plot DEGs (Automated Local Script)

**Why Step 7 was moved out of Galaxy:** Performing this stage in the Galaxy GUI requires chaining up to **7 separate, repetitive jobs** (`Annotate DESeq2/DEXSeq`, `Filter1`, `Sort` descending, `Sort` ascending, an SOS-gene filter, `Volcano Plot`, and optional `Heatmap2`). Every link in that chain adds queue wait time, manual clicking, and fragile positional column indexing (`c3`/`c6`/`c7`/`c8`, `header_lines = 0`) that silently breaks if an upstream setting shifts columns. Moving Step 7 into two flat Python scripts ([scripts/02_summarize_deseq2.py](scripts/02_summarize_deseq2.py), also published as a [public GitHub Gist](https://gist.github.com/ht2905/9147167c55dfd7e52ac9503a0f34866b), for annotation/tables and [scripts/figures/plot_deseq2_figures.py](scripts/figures/plot_deseq2_figures.py) for figures) makes the post-`DESeq2` summary faster, fully reproducible, and strictly better for downstream analysis:

- **Two-command automation:** Replaces all chained Galaxy filtering, sorting, and plotting tools in under a second.
- **Biotype awareness:** Joins `gene_id` against the local RefSeq [genomic.gtf](data/ref/ncbi_dataset/data/GCF_000005845.2/genomic.gtf) to attach both `gene_symbol` and `gene_biotype`, verifying that Top 10 candidates are `protein_coding` (not `ssrA`/`ncRNA`/`pseudogene`) before selecting AlphaFold3 targets.
- **Built-in invariant checks:** Asserts the expected 7-column schema (`lfc_shrinkage_type = none`), checks `padj` bounds `[0, 1]`, and confirms all 6 SOS genes are present.
- **Publication-ready plotting:** `plot_deseq2_figures.py` generates 4 standardized vector `.pdf` + 300 DPI `.png` figures (Volcano with custom labels and capped `padj = 0` triangle marker for `asr`, MA expression-level context, diverging SOS vs. repressed lollipop, and magnitude/biotype breakdown).
- **No `Heatmap2` overhead:** Drops Galaxy `Heatmap2` because Slides 3–5 do not require it and the `DESeq2` PDF from Step 6b already includes a sample-to-sample distance heatmap.

**How to run:** Download the raw **`DESeq2 result file`** from Step 6b to `lectures/lecture-06/results/deseq2/deseq2_results.tsv`, then execute both scripts:

```bash
uv run python3 lectures/lecture-06/scripts/02_summarize_deseq2.py
uv run python3 lectures/lecture-06/scripts/figures/plot_deseq2_figures.py
```

`02_summarize_deseq2.py` prints:

1. Total DEG counts at `padj < 0.05` for both `|log2FC| > 1` (≥ 2×) and `|log2FC| > 2` (≥ 4×).
2. **Top 10 Upregulated** and **Top 10 Downregulated** tables (with `gene_biotype`; note that unshrunken Top 10 Up hits can have low `baseMean`, and `padj = 0.00e+00` such as `asr` reflects floating-point underflow `< 1e-300`).
3. The **SOS DNA-damage response** gene table (Slide 5 #2):

   | `gene_id` | `gene` Symbol | Role in *E. coli* SOS Response |
   | :--- | :--- | :--- |
   | `b2699` | **`recA`** | Master DNA-damage sensor & LexA co-protease activator |
   | `b4043` | **`lexA`** | Transcriptional repressor of the SOS regulon (autoregulated) |
   | `b0958` | **`sulA`** | Cell-division inhibitor (blocks FtsZ ring while DNA repairs) |
   | `b0231` | **`dinB`** | DNA polymerase IV (translesion synthesis) |
   | `b1184` | **`umuC`** | DNA polymerase V subunit (mutagenic repair) |
   | `b1183` | **`umuD`** | DNA polymerase V regulatory subunit |

**Outputs written:**
- `results/deseq2/deseq2_annotated.csv` — full annotated table (`4,651` genes) sorted by `padj` *(always join/lookup by `gene_id`, not `gene_symbol`, because `insI2` maps to two insertion-sequence loci: `b4708` and `b1404`)*

**Standardized figures (`results/figures/`, vector `.pdf` + 300 DPI `.png`, Okabe-Ito colorblind-safe palette, opaque white canvas):**

All 4 figures are generated by [scripts/figures/plot_deseq2_figures.py](scripts/figures/plot_deseq2_figures.py) with uniform typography (`pub_journal.mplstyle`) so they drop straight into the Quarto PDF report:

1. **Volcano Plot** — [volcano_mmc_vs_water.pdf](results/figures/generated/volcano_mmc_vs_water.pdf) / [PNG](results/figures/generated/volcano_mmc_vs_water.png)
   - *What it shows:* Global differential expression (`log2FoldChange` vs. `-log10(padj)`) across `4,598` tested genes (`53` excluded as `NA` `padj`), with cutoffs at `padj < 0.05` and `|log2FC| > 1` (`936` up, `641` down, `3,021` NS). Labels highlight the 6 SOS genes (`recA`, `sulA`, `lexA`, `dinB`, `umuC`, `umuD`) plus the top 4 upregulated (`dgcZ`, `recN`, `tisB`, `cspI`) and top 4 downregulated (`asr`, `cysW`, `ybaT`, `tsuB`) genes by `padj`. `asr` (`padj = 0.0` underflow, `stat = -42.83`) is capped at half the smallest nonzero `padj` and marked with `^`.
   - *Key takeaway:* Mitomycin C produces a broad, high-significance transcriptional shift dominated by DNA-damage/SOS induction and strong repression of `asr` and sulfur-assimilation genes.
2. **MA Plot (Expression-Level Context)** — [fig1_ma_expression_bias.pdf](results/figures/generated/fig1_ma_expression_bias.pdf) / [PNG](results/figures/generated/fig1_ma_expression_bias.png)
   - *What it shows:* Mean normalized count (`baseMean`, log scale) vs. unshrunken `log2FoldChange`, with a shaded low-count zone (`baseMean < 20`).
   - *Key takeaway:* Explains why unshrunken Top 10 Up genes (`ompG`, `ydiN`, `baseMean` 7–18) sit in the noisy low-count corner, whereas biologically robust SOS/stress hits (`recA`, `sulA`, `recN`, `tisB`, `asr`, `cysW`) sit cleanly at `baseMean` 10²–10⁵ — guiding rational AlphaFold3 target selection. Also confirms that highly abundant `ssrA` (`baseMean` 1.06M, `log2FC` `+0.05`, `padj` 0.83) and `rnpB` (`baseMean` 173k, `log2FC` `-0.11`, `padj` 0.62) are constant background, not DEGs.
3. **Diverging Lollipop (Key Cellular Responses)** — [fig2_sos_vs_repressed_responses.pdf](results/figures/generated/fig2_sos_vs_repressed_responses.pdf) / [PNG](results/figures/generated/fig2_sos_vs_repressed_responses.png)
   - *What it shows:* Exact `log2FoldChange` values comparing induced **SOS / DNA-damage response** genes (`tisB` `+5.93`, `recN` `+5.51`, `sulA` `+3.75`, `recA` `+3.45`, `umuC` `+2.97`, `umuD` `+2.94`, `dinB` `+2.57`, `lexA` `+2.24`) against strongly repressed **acid-stress (`asr`, `yhiM`), sulfate/cysteine assimilation (`cysP/W/A/U/D/I`, `tsuB`), and uncharacterized `ydgU` (`b4601`, 27 aa peptide)** genes (`-4.13` to `-9.45`).
   - *Key takeaway:* Directly answers Slide 4 #3 and Slide 5 #2 in one glance — coordinated activation of DNA repair and cell-division arrest alongside shutdown of acid-stress and sulfate-transport operons.
4. **DEG Magnitude & Biotype Summary (2-Panel)** — [fig3_deg_magnitude_biotype.pdf](results/figures/generated/fig3_deg_magnitude_biotype.pdf) / [PNG](results/figures/generated/fig3_deg_magnitude_biotype.png)
   - *What it shows:* **Panel A** splits the `1,577` significant DEGs into fold-change tiers (`2×–4×`, `4×–16×`, `>16×`); **Panel B** breaks them down by RefSeq `gene_biotype`.
   - *Key takeaway:* Expression changes are **asymmetrically skewed toward strong induction** — moderate changes (`2×–4×`) are balanced (`473` up vs. `501` down), but strong (`4×–16×`: `350` vs. `129`) and extreme (`>16×`: `113` vs. `11`) DEGs are overwhelmingly upregulated. `1,451 / 1,577` (`92.0%`) significant DEGs are `protein_coding` (`pseudogene`: `58`, `tRNA`: `49`, `ncRNA`: `18`, `rRNA`: `1`).

*(Optional Galaxy fallback: if an extra Galaxy Volcano Plot screenshot is ever desired, run `Annotate DESeq2/DEXSeq` with `mode = degseq`, feature `gene`, attribute `gene_id`, additional attribute `gene`, then `Volcano Plot` with FDR `7`, p-value `6`, log2FC `3`, label `8`.)*

---

## 4. Downstream 3D Structure Prediction & Visualization (GUI)

### Step 8 — Selected Targets (`recA` & `cysP`) & Sequence Retrieval

**Selected pair** (chosen using `baseMean`-aware / `padj`-ranked selection rather than unshrunken Top 10 Up by `log2FC`, where all 10 hits sit at `baseMean` `7.3–18.0`):

| Role | Gene | `gene_id` | UniProt (Swiss-Prot) | Length (CDS) | `baseMean` | `log2FC` | `padj` | Product |
| :--- | :--- | :---: | :---: | ---: | ---: | ---: | ---: | :--- |
| **Upregulated** | **`recA`** | `b2699` | **`P0A7G6`** | 353 aa | 34,325.7 | **+3.45** | `3.38e-41` | DNA recombination/repair protein RecA |
| **Downregulated** | **`cysP`** | `b2425` | **`P16700`** | 338 aa | 2,180.6 | **−4.93** | `2.16e-68` | Thiosulfate/sulfate ABC transporter periplasmic binding protein CysP |

**Selection rationale:**
- **`recA` (upregulated):** Central SOS DNA-damage sensor/recombinase directly answering Slide 5 #2. Well-characterized soluble fold (~353 aa; central RecA/ATPase domain, Walker A/B motifs, DNA-binding loops L1/L2) that yields high `pLDDT` and a clear positively charged DNA-binding electrostatic surface. *(Document the monomer assumption in Step 9: in vivo, RecA forms ATP/ssDNA-bound helical filaments.)*
- **`cysP` (downregulated):** **#3 most downregulated** gene overall and a **soluble periplasmic substrate-binding protein** (two-lobe Venus-flytrap fold with a sulfate/thiosulfate-binding cleft). Unlike inner-membrane proteins (`cysW`, `cysU`, `yhiM`, `ybaT`), tiny uncharacterized peptides (`ydgU`, 27 aa), or small partially disordered chaperones (`asr`, 102 aa), `cysP` yields a clean, high-confidence AF3 monomer and interpretable aqueous APBS electrostatics.

**Fetch both canonical FASTA sequences from [UniProt](https://www.uniprot.org/):**
- `accession:P0A7G6` (or `gene:recA AND organism_id:83333 AND reviewed:true`) — *E. coli* K-12, `353 aa`
- `accession:P16700` (or `gene:cysP AND organism_id:83333 AND reviewed:true`) — *E. coli* K-12, `338 aa` *(note: check UniProt's Features tab for the N-terminal periplasmic signal peptide; report whether you modeled the full-length precursor or mature chain, as an uncleaved signal peptide typically appears as a low-`pLDDT` N-terminal helix)*

### Step 9 — Predict 3D Structures with AlphaFold3 (Completed)

Both monomer jobs were run on [AlphaFold Server](https://alphafoldserver.com/), downloaded to `lectures/lecture-06/results/structures/`, and verified from `summary_confidences_0.json` and `model_0.cif` (Cα B-factor column = `pLDDT`):

| Metric | **`recA` (`P0A7G6`, 353 aa)** | **`cysP` (`P16700`, 338 aa)** |
| :--- | :---: | :---: |
| **Directory** | [fold_reca_p0a7g6/](results/structures/fold_reca_p0a7g6/) | [fold_cysp_p16700/](results/structures/fold_cysp_p16700/) |
| **Screenshots** | [step-9a submit](report/screenshots/step-9a_af3-submit-reca-p0a7g6.png) · [step-9b result/PAE](report/screenshots/step-9b_af3-result-reca-p0a7g6.png) | [step-9b result/PAE](report/screenshots/step-9b_af3-result-cysp-p16700.png) |
| **Global `pTM` / `ranking_score`** | **`0.88`** / `0.94` | **`0.86`** / `0.89` |
| **`fraction_disordered` / `has_clash`** | `0.12` / `0.0` | `0.07` / `0.0` |
| **Mean / Median `pLDDT` (Cα)** | **`87.95`** / `96.05` | **`92.11`** / `97.31` |
| **`pLDDT` Range (min–max)** | `12.44–98.68` | `37.40–98.91` |
| **Very high (`> 90`)** | 262 aa (`74.2%`) | 284 aa (`84.0%`) |
| **Confident (`70–90`)** | 54 aa (`15.3%`) | 30 aa (`8.9%`) |
| **Low (`50–70`)** | 14 aa (`4.0%`) | 4 aa (`1.2%`) |
| **Very low (`≤ 50`)** | 23 aa (`6.5%`) | 20 aa (`5.9%`) |
| **Low-confidence regions (`< 70`)** | `1–4`, `25–26`, `31`, `33–36` (N-term filament arm/linker), `163–164` (loop), `330–353` (acidic C-term tail) | **`1–24` only** (uncleaved N-terminal periplasmic signal peptide) |

- **Interpretation & caveats to mention in the report:**
  - Both cores are high-confidence folds (`pTM > 0.85`, median `pLDDT > 96`).
  - **`recA`:** Modeled as a monomer; in vivo it assembles into ATP/ssDNA-bound helical filaments (explaining the flexible N-terminal helix and disordered C-terminal regulatory tail).
  - **`cysP`:** Modeled as the full-length precursor; residues `1–24` correspond to the uncleaved N-terminal periplasmic signal peptide (modeled as a loose low-`pLDDT` orange helical coil in AlphaFold Server's Mol* viewer, assigned as loop/coil by PyMOL DSSP in Figure 5A, and strongly hydrophobic in Figure 5B).

### Step 10 — PyMOL Structural Figures (Completed — Both Proteins)

All three required views (**secondary structure**, **Eisenberg 1984 hydrophobicity** via rank-ordered `color_h.py`, and **APBS electrostatic potential** at `pH 7.4`, `±5 kBT/e`; `pdb2pqr --ff=PARSE --with-ph=7.4`, `lpbe`, `pdie = 2.0`, `sdie = 78.54`, `298.15 K`, default `0 M` ionic strength) were generated reproducibly for **both** proteins at locked camera orientations using headless `PyMOL` + `pdb2pqr` + `apbs`:

- **Scripts:**
  - [scripts/figures/render_af3_pymol.py](scripts/figures/render_af3_pymol.py) — converts `.cif` → `.pdb`, runs `pdb2pqr --ff=PARSE --with-ph=7.4` + `apbs`, and ray-traces 3 views per protein into `results/figures/pymol_raw/`.
  - [scripts/figures/compose_pymol_panels.py](scripts/figures/compose_pymol_panels.py) — auto-crops margins and composes 3-panel figures with vector legends and colorbars on opaque `#FFFFFF`.
- **Re-run commands:**
  ```bash
  mamba run -n sbvs python3 lectures/lecture-06/scripts/figures/render_af3_pymol.py
  uv run python3 lectures/lecture-06/scripts/figures/compose_pymol_panels.py
  ```
- **Composed figures (`results/figures/`, vector `.pdf` + 300 DPI `.png`):**
  1. **`recA` (`P0A7G6`)** — [fig4_reca_pymol_3views.pdf](results/figures/fig4_reca_pymol_3views.pdf) / [PNG](results/figures/fig4_reca_pymol_3views.png)
     - *Key observations:* Classic RecA/ATPase α/β core (blue helices, amber central β-sheet), exposed N-terminal filament arm, strongly acidic overall monomer surface (red patches) with localized basic (blue) patches along the binding groove.
  2. **`cysP` (`P16700`)** — [fig5_cysp_pymol_3views.pdf](results/figures/fig5_cysp_pymol_3views.pdf) / [PNG](results/figures/fig5_cysp_pymol_3views.png)
     - *Key observations:* Compact two-lobe periplasmic binding core with a distinctly hydrophobic projecting N-terminal signal peptide (`1–24`, bright red in Panel B; its blue tip in Panel C reflects the unblocked N-terminus and basic residues, not the binding cleft) and a prominent positively charged (blue) patch at the anion-binding cleft (matching its $\text{SO}_4^{2-} / \text{S}_2\text{O}_3^{2-}$ substrates).

*(For interactive GUI inspection if desired: `QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol`.)*

---

## 5. Common Gotchas Checklist

1. **Flattening *after* FastQC instead of *before*:** In Galaxy `MultiQC 1.35+galaxy8`, running `FastQC` on a paired collection writes generic `forward`/`reverse` into the internal `Filename` field of `fastqc_data.txt`, so flattening *after* `FastQC` still collapses all 12 files into 2 overwritten rows. Always run **Flatten collection** on the FASTQ paired collection *before* `FastQC` (as a side branch).
2. **Leaving `HISAT2` splicing ON:** Bacteria have no introns — always **Disable spliced alignment**.
3. **Wrong `featureCounts` feature type (`exon` or `CDS`):** Always use **`gene`** (4,651 rows vs. 216 `exon` rows; avoids losing ~30k non-CDS reads per 200k pairs — mostly `ssrA` tmRNA and `ncRNA`, not rRNA). Note that `DESeq2` will include `ssrA`/`ncRNA` rows alongside protein-coding genes, so inspect whether they dominate your top hits.
4. **Wrong strandedness (`Unstranded` or `Forward`):** Empirically verified as **`Reverse (RF)`** in HISAT2 and **`Stranded (Reverse)` (`-s 2`)** in `featureCounts` (`92.2%` total `Assigned`, `97.3%` strand specificity).
5. **Inverted `DESeq2` factor order:** Put **`mmc` FIRST** and **`water` SECOND** so upregulated genes in mitomycin C have positive $\log_2\text{FC}$.
6. **Using `gene_name` instead of `gene` in Annotate DESeq2:** RefSeq bacterial GTF uses **`gene`** for gene symbols (like `recA`, `sulA`).
7. **`NCBI Datasets Genomes` outputs 1-element collections:** Run **Collapse Collection** (*into single dataset*) on `MG1655_genomic.fna` (and `MG1655_genomic.gtf` if needed), decompress `fasta.gz` → `fasta` if needed, and select its **single element** (may show as `(hidden) Collapse Collection`) via the **single-page icon** in HISAT2 / `featureCounts` — otherwise Galaxy tries to batch-map 1 reference against 6 paired reads and errors out.
