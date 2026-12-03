# BT338IU Galaxy RNA-Seq Master Guide: Pipeline Audit, Parameter Rationale, Automation & Exam Walkthrough

- **Course:** BT338IU – Practice in Bioinformatics (HCMIU – VNUHCM, School of Biotechnology)
- **Target Platform:** [usegalaxy.eu](https://usegalaxy.eu/)
- **Reference Dataset (Group 04):** `PRJNA964723` — *Lactobacillus johnsonii* N6.2 (`GCF_000498675.1`), 3 Control (MRS broth) vs. 3 Bile Stress (0.2% bovine bile), paired-end Illumina RNA-seq
- **Sources Cross-Checked:** [lab-manual.pdf](../references/lab-manual.pdf) (Lectures 1–2, pp. 14–25), TA guide [filter-fasta-guide.pdf](../references/filter-fasta-guide.pdf) (DEG FASTA extraction + Blast2GO/Modeller/PyMOL setup), & verified local Group 04 pipeline in [group-project/scripts/](../group-project/scripts/)

---

## 1. Pipeline Gap-Check: What You Missed & Why the Lab Manual Feels Disconnected

Your professor's live Galaxy demo follows the **Galaxy Training Network (GTN)** *Reference-based RNA-Seq data analysis* tutorial (linked on p. 25 of [lab-manual.pdf](../references/lab-manual.pdf)), whereas the printed text of Lecture 2 (pp. 21–24) describes an older CLI/RStudio hybrid (`HTSeq` + local `DESeq2` + `Blast2GO`). That mismatch—combined with clicking tools one by one without Dataset Collections—is why the steps felt disconnected.

### What Was Missing From Your Recalled Chain

You recalled:
> `FastQC → MultiQC → Trimmomatic → MultiQC → HISAT2 → featureCounts → MultiQC → Plotting → Volcano plot`

Here are the **5 exact pieces** that were missing or compressed:

| # | Stage | Your Recall | Printed Lab Manual (pp. 14–25) | Professor's Galaxy Demo (`usegalaxy.eu`) | Status / Fix |
| :-: | :--- | :---: | :---: | :---: | :--- |
| 0 | **Data Ingestion & Paired Collection** | Missed | Local upload (p. 14) | Fetch/upload + **Build List of Dataset Pairs** | **Critical missing step**—collections let you run each tool *once* instead of 6–12 times |
| 1 | **Raw QC** | `FastQC → MultiQC` | `FastQC` only (pp. 17–18) | `FastQC → MultiQC` | Matched |
| 2 | **Trimming** | `Trimmomatic` | `Trimmomatic` (pp. 18–19) | `Trimmomatic` (paired-end collection mode) | Matched |
| 3 | **Post-Trim QC** | `MultiQC` only *(missing `FastQC`!)* | Not listed | **`FastQC` (on trimmed reads) → `MultiQC`** | **Missing step**—MultiQC needs post-trim FastQC reports to verify trimming worked |
| 4 | **Alignment + Sort** | `HISAT2` | `HISAT2 → SAMtools` (pp. 22–23) | `HISAT2` *(outputs sorted `.bam` directly)* → **`MultiQC`** | **Missing `MultiQC`** after HISAT2 (to check mapping rates across all 6 samples) |
| 5 | **Quantification** | `featureCounts → MultiQC` | `HTSeq` (p. 23) | `featureCounts → MultiQC` | Matched *(must fix prokaryotic `-t gene` and `-s 2`!)* |
| 6 | **Statistical DGE** | **Missed completely** | `DESeq2` in RStudio (p. 24) | **Galaxy `DESeq2`** | **Major missing step**—computes `log2FoldChange` and `padj` needed for Volcano/Heatmap |
| 7 | **Annotation & Filtering** | Blurred into "Plotting" | Not listed | **`Annotate DESeq2`** (join GTF gene names) + **`Filter`** (`padj < 0.05`, `|log2FC| >= 1`) | **Missing glue steps**—without them, plots show cryptic `T285_RS*` IDs instead of gene names |
| 8 | **Visualization** | `Plotting → Volcano plot` | Not listed | **Galaxy `Volcano Plot`**, **`Heatmap2`**, **PCA** *(from DESeq2 PDF)* | Matched (Core Exam Pipeline stops here) |
| 9 | **DEG FASTA & Functional Enrichment** | Not covered in class | `Blast2GO` / `ShinyGO` (p. 24) | **TA Guide (Parts 1–2):** `Filter DESeq2 → Filter GTF (CDS) → Filter GTF by gene_id → bedtools getfasta (-s) → Blast2GO Basic 6.0` | **Extension A** (now active—see audit & fixes in §7!) |
| 10 | **Variant Calling** | Not covered in class | `SAMtools`/`BCFtools → IGV` (p. 25) | Skipped in class | **Extension B** (complete picture) |

### End-to-End Pipeline Architecture

```mermaid
flowchart TD
  S0["Stage 0: Fetch 6 Paired SRRs + Upload Reference (genomic.fna, genomic.gtf)"]
  COL["Build Paired Dataset Collection (6 pairs = 1 object)"]
  F1["Stage 1: FastQC (Raw)"]
  M1["MultiQC #1 (Raw Read Quality)"]
  TR["Stage 2: Trimmomatic (Adapters + Q-trim)"]
  F2["Stage 3: FastQC (Trimmed Paired)"]
  M2["MultiQC #2 (Post-Trim Check)"]
  HI["Stage 4: HISAT2 (Custom Genome, --no-spliced-alignment)"]
  M3["MultiQC #3 (Alignment Rate Check)"]
  FC["Stage 5: featureCounts (gene, gene_id, Reverse-stranded)"]
  M4["MultiQC #4 (Assignment Rate Check)"]
  DE["Stage 6: Galaxy DESeq2 (Bile vs. Control)"]
  AN["Stage 7: Annotate + Filter DEGs (padj < 0.05, |log2FC| >= 1)"]
  PL["Stage 8: Volcano Plot + Heatmap2 + PCA"]
  EXA["Extension A: DEG CDS FASTA (Filter GTF + bedtools getfasta -s) -> Blast2GO Basic 6.0"]
  EXB["Extension B: Variant Calling (BCFtools mpileup/call -> VCF -> IGV)"]

  S0 --> COL
  COL --> F1 --> M1
  COL --> TR --> F2 --> M2
  TR --> HI --> M3
  HI --> FC --> M4
  FC --> DE --> AN --> PL
  DE -.-> EXA
  HI -.-> EXB
```

---

## 2. Plain-English Mental Model (For a Wet-Lab / SBDD Bioinformatician)

If you come from structure-based drug design (PDB files, docking grids, RMSD, binding energy), RNA-seq feels alien mostly because of unfamiliar file extensions. Here is the plain-English translation:

### The 5 File Formats You Actually Need to Know

| Format | Plain-English Meaning | SBDD Analogy | Where It Appears |
| :--- | :--- | :--- | :--- |
| **`FASTQ` (`.fastq.gz`)** | Raw DNA/RNA sequencing reads *plus* a per-letter confidence score (Phred score) for every base. | Raw experimental X-ray diffraction frames with per-spot signal-to-noise. | Input to `FastQC`, `Trimmomatic`, `HISAT2`. |
| **`FASTA` (`.fna`)** | Plain reference genome sequence (no quality scores)—the "master map" of the organism's chromosome. | The apo target protein structure (`.pdb`) you dock against. | Reference genome input to `HISAT2`. |
| **`GTF` (`.gtf`)** | A coordinate table telling you *where each gene starts and ends* on the FASTA genome, plus its ID and name. | Binding-site residue definitions / chain annotations. | Gene map input to `featureCounts` and `Annotate DESeq2`. |
| **`SAM` / `BAM` (`.bam`)** | Aligned reads—each read now has an exact chromosome coordinate and mapping quality. `BAM` is just the compressed binary version of `SAM` (and `.bai` is its index). | Docked ligand poses placed into the protein pocket. | Output of `HISAT2`, input to `featureCounts` and `BCFtools`. |
| **`VCF` (`.vcf`)** | A compact table listing only the positions where your sample's sequence *differs* from the reference genome (SNPs and small indels). | A mutation table (e.g., `T790M`, `L858R`) relative to wild-type. | Output of `BCFtools`, viewed in `IGV`. |

### The 4 Core NGS Concepts Explained Without Jargon

1. **Phred Quality Score (`Q`):** A logarithmic confidence score for each sequenced letter: $Q = -10 \log_{10}(P_{\text{error}})$.
   - `Q20` = 99% accurate (1 error in 100 bases).
   - `Q30` = 99.9% accurate (1 error in 1,000 bases).
   - Modern Illumina runs hover around `Q35–Q38` in the middle and dip slightly at the 3' tail, which is why we trim low-quality tails.
2. **Paired-End Reads (`_1` / Forward and `_2` / Reverse):** Instead of reading a cDNA fragment from just one end, the sequencer reads *both* ends of the same physical molecule. When counting genes, you must count **fragments (pairs)** once—not each mate separately—otherwise you double-count every transcript.
3. **Strand-Specificity (`Unstranded` vs. `Forward` vs. `Reverse`):** DNA has two strands (`+` and `-`). Most modern RNA-seq kits (like Illumina dUTP) preserve which original strand the mRNA came from, typically producing **reverse-stranded** reads (Read 1 is antisense to the gene, Read 2 is sense). Telling `featureCounts` the wrong strand discards ~95% of your real reads!
4. **`DESeq2` (`log2FoldChange`, `padj`, Dispersion):**
   - You cannot just run a t-test on raw read counts because sample A might have 10M total reads while sample B has 6M (sequencing depth bias), and RNA counts are discrete integers with variance that scales with the mean.
   - `DESeq2` normalizes library sizes (median-of-ratios), models count variance with a **negative binomial distribution** (borrowing information across genes to estimate biological **dispersion** when you only have $n = 3$ replicates), and tests whether each gene changed between Bile and Control.
   - **`log2FoldChange` ($\log_2\text{FC}$):** Effect size. `+1` = 2× higher in Bile; `-1` = 2× lower in Bile; `+3` = 8× higher.
   - **`padj` (Benjamini–Hochberg FDR):** The $p$-value adjusted for testing ~1,800 genes simultaneously. Using raw $p < 0.05$ across 1,800 genes would give ~90 false positives by pure chance; `padj < 0.05` caps the expected false-discovery rate at 5%.

---

## 3. Why the Professor's Generic Settings Fail on Group 04 (The 4 Prokaryotic Traps)

Most Galaxy RNA-seq tutorials (including the GTN tutorial your professor copies) are written for **eukaryotes** (fruit fly, mouse, human). Your Group 04 organism—*Lactobacillus johnsonii* N6.2—is a **prokaryote** (bacterium). If you blindly click Galaxy defaults, **your pipeline will silently produce garbage**. Here are the 4 mandatory fixes and the biological proof for each:

| Trap | Generic Galaxy Default (Eukaryotic) | Required Setting for *L. johnsonii* N6.2 | Why It Matters (Plain English) |
| :--- | :--- | :--- | :--- |
| **1. Reference Genome** | Select built-in genome (`hg38`, `dm6`, `mm10`) | **Use a genome from history** (`genomic.fna` + `genomic.gtf` from `GCF_000498675.1`) | *L. johnsonii* N6.2 is not pre-indexed on `usegalaxy.eu`. You must upload its FASTA and GTF into your history. |
| **2. Spliced Alignment (`HISAT2`)** | Spliced alignment **ON** (searches for introns) | **Disable spliced alignment** (`--no-spliced-alignment`) | Bacteria do **not** have spliceosomal introns. Leaving splicing on allows HISAT2 to invent fake exon–intron jumps across adjacent genes. |
| **3. Feature Type (`featureCounts`)** | GFF feature type = **`exon`** | GFF feature type = **`gene`** (attribute: **`gene_id`**) | In bacterial RefSeq GTFs (`genomic.gtf`), protein-coding loci are annotated as `gene` and `CDS`—only rRNA/tRNA rows have `exon`! Using `exon` misses virtually all protein-coding genes. |
| **4. Strandedness (`featureCounts`)** | `Unstranded` (`0`) or `Stranded (Forward)` (`1`) | **`Stranded (Reverse)` (`2`)** | Empirically verified on `SRR24376036`: `-s 2` assigns **7.20M** pairs vs. only **0.19M** for `-s 1`. Leaving it unstranded mixes antisense noise with real transcripts; choosing Forward destroys 97% of your counts. |

---

## 4. Stage-by-Stage Parameter Rationale & Sanity-Check Benchmarks

Use this table to understand (and explain on the exam) **why** every parameter exists and what numbers prove your Group 04 run worked.

### Dataset Design (Group 04 — `PRJNA964723`)

| SRR Accession | Sample Name | Condition | Expected HISAT2 Alignment | Expected `featureCounts` Assigned Pairs |
| :--- | :--- | :--- | :---: | :---: |
| `SRR24376036` | `Ljn_CNTRL_01` | Control (MRS broth) | 99.20% | 7,196,372 |
| `SRR24376035` | `Ljn_CNTRL_02` | Control (MRS broth) | 99.01% | 6,357,956 |
| `SRR24376033` | `Ljn_CNTRL_03` | Control (MRS broth) | 99.17% | 8,591,692 |
| `SRR24376032` | `Ljn_BILE_01` | 0.2% Bovine Bile | 99.08% | 6,549,109 |
| `SRR24376034` | `Ljn_BILE_02` | 0.2% Bovine Bile | 99.25% | 6,719,084 |
| `SRR24376031` | `Ljn_BILE_03` | 0.2% Bovine Bile | 99.07% | 8,304,353 |

---

### Stage 0 — Data Ingestion & Paired Dataset Collection
- **Galaxy Tools:** `Faster Download and Extract Reads in FASTQ` (for project SRRs) or `Upload Data` (for local exam files + `genomic.fna` & `genomic.gtf`).
- **Why Dataset Collections:** Instead of running FastQC 12 times, Trimmomatic 6 times, HISAT2 6 times, and featureCounts 6 times (30 manual job submissions), bundling the 6 pairs into a **List of Dataset Pairs** lets Galaxy fan out every tool across all 6 samples in **1 click** and preserves sample names automatically.

### Stage 1 — Raw Read Quality Control (`FastQC` → `MultiQC #1`)
- **What it does:** Scans every raw FASTQ file for sequencing errors, leftover Illumina adapters, GC-content anomalies, and read-length issues, then `MultiQC` merges all 12 reports into one interactive dashboard.
- **Parameters (`usegalaxy.eu`):** Default settings on the raw paired collection; pass FastQC's **RawData** output (not HTML!) into `MultiQC` (selecting *FastQC* as tool type).
- **Why this matters:** You must inspect raw data *before* choosing trimming rules. Note the lab manual's own warning (p. 18): don't panic over yellow/red flags in *Per Base Sequence Content* (normal random-hexamer priming bias in the first 10–12 bp of RNA-seq) or *Sequence Duplication Levels* (highly expressed bacterial genes naturally produce identical reads).

### Stage 2 — Adapter & Quality Trimming (`Trimmomatic`)
- **What it does:** Strips artificial Illumina sequencing adapters and cuts off low-quality bases at the ends of reads, discarding fragments that become too short to map uniquely.
- **Exact Parameters & Why Each Was Chosen** (matching [03_trim_reads.sh](../group-project/scripts/03_trim_reads.sh)):
  1. **Paired-end mode:** `Paired-end (as collection)` — keeps `_1` and `_2` mates synchronized; if one mate is discarded, the survivor goes to an *unpaired* bucket rather than breaking pair order.
  2. **Initial `ILLUMINACLIP` = Yes (`TruSeq3-PE-2` adapters, `2:30:10:2:true`):**
     - `2` (seed mismatches): allows up to 2 sequencing errors when detecting the adapter seed.
     - `30` (palindrome clip threshold): strict score for paired-end read-through (when the cDNA insert is shorter than the read length, R1 and R2 overlap and read into each other's adapters).
     - `10` (simple clip threshold): catches partial adapters at the 3' end.
     - `2` (minAdapterLength) + `true` (keepBothReads): retains both mates after palindrome clipping so you don't throw away good insert sequence.
     - *Why first:* Always remove adapters *before* quality trimming, because adapters can have high quality scores and otherwise survive.
  3. **`LEADING:3` & `TRAILING:3`:** Removes only genuinely garbage bases (`Q < 3`, >50% error rate) from the 5' and 3' ends without aggressively chewing off valid bases.
  4. **`SLIDINGWINDOW:4:15`:** Scans a 4-base window from 5' → 3' and cuts once the window average drops below `Q15` (~97% accuracy). Gentle enough to preserve high-coverage RNA-seq reads while clipping decaying 3' tails.
  5. **`MINLEN:36`:** Drops any read trimmed shorter than 36 bp—shorter sequences match multiple places in a genome ambiguously and inflate multi-mapping noise.
- **Galaxy Output to Use Downstream:** Use Trimmomatic's **`paired` output collection** (ignore the `unpaired` collection for paired-end alignment).

### Stage 3 — Post-Trimming QC (`FastQC` → `MultiQC #2`)
- **What it does:** Re-runs `FastQC` on Trimmomatic's `paired` output collection and aggregates with `MultiQC` (optionally including Trimmomatic log files).
- **Why it is required:** Proves your trimming parameters actually removed adapters and low-quality tails without accidentally wiping out your dataset (you want >90% surviving paired reads).

### Stage 4 — Reference-Based Alignment (`HISAT2` → `MultiQC #3`)
- **What it does:** Maps every trimmed read pair onto the *L. johnsonii* N6.2 reference genome (`genomic.fna`), producing coordinate-sorted `BAM` files and per-sample alignment summaries.
- **Exact Parameters & Why Each Was Chosen** (matching [05_align_hisat2.sh](../group-project/scripts/05_align_hisat2.sh)):
  - **Source for reference genome:** `Use a genome from history` → select `genomic.fna` (Galaxy builds the FM-index automatically on the fly).
  - **Input reads:** `Paired-end Dataset Collection` → Trimmomatic's `paired` output.
  - **Spliced alignment options → Disable spliced alignment:** **`Yes` (`--no-spliced-alignment`)** — *prokaryotic fix* (bacteria lack introns).
  - **Summary options → Output alignment summary in a more machine-friendly style:** **`Yes`** — generates the text log that `MultiQC #3` reads.
- **Note on `SAMtools` (Lab Manual p. 23):** On the CLI, HISAT2 outputs uncompressed `.sam` so you pipe it into `samtools sort`. **Galaxy's HISAT2 wrapper automatically runs `samtools sort` internally** and outputs a sorted, indexed `.bam`—so you do *not* need a separate SAMtools step in Galaxy.
- **Sanity-Check Benchmark:** Overall alignment rate should be **`99.0%–99.25%`** across all 6 samples. If it drops below ~80%, check that you selected the right reference FASTA or paired collection.

### Stage 5 — Gene Expression Quantification (`featureCounts` → `MultiQC #4`)
- **What it does:** Counts how many aligned cDNA fragments overlap each annotated gene in `genomic.gtf`, producing one 2-column count table (`Geneid`, `Count`) per sample.
- **Exact Parameters & Why Each Was Chosen** (matching [07_count_features.sh](../group-project/scripts/07_count_features.sh)):
  - **Alignment file:** HISAT2 sorted `.bam` collection.
  - **Specify strand information:** **`Stranded (Reverse)` (`-s 2`)** — empirically confirmed dUTP library orientation.
  - **Gene annotation file:** `In your history` → select `genomic.gtf`.
  - **GFF feature type filter:** **`gene`** (NOT `exon`!) — bacterial RefSeq GTFs annotate protein-coding loci as `gene`/`CDS`.
  - **GFF gene identifier:** **`gene_id`** — groups reads by unique RefSeq locus tag (`T285_RS*`).
  - **Options for paired-end reads:**
    - `Count fragments instead of reads` (`-p --countReadPairs`): **`Yes`** — prevents double-counting every pair.
    - `Only allow fragments with both reads aligned` (`-B`): **`Yes`** — removes broken/singleton alignments.
    - `Exclude chimeric fragments` (`-C`): **`Yes`** — excludes mates mapping to opposite/impossible orientations.
- **Sanity-Check Benchmark:** `MultiQC #4` (fed featureCounts' **Summary** collection) should show **`6.36M–8.59M` Assigned fragments (~83–88%)** per sample. If `Unassigned_NoFeatures` is >90%, you forgot to change `exon` → `gene` or set the wrong strand!

### Stage 6 — Statistical Differential Expression (`Galaxy DESeq2`)
- **What it does:** Takes the 6 individual `featureCounts` count tables (grouped into `Bile` vs. `Control`), normalizes sequencing depth, estimates gene-wise dispersion, and tests every gene for significant differential expression.
- **Exact Parameters & Why Each Was Chosen:**
  - **Factor Name:** `condition`
  - **Factor Level 1 (Treatment — numerator!):** `bile` → select the 3 Bile count files (`SRR24376031`, `SRR24376032`, `SRR24376034`).
  - **Factor Level 2 (Control — denominator/baseline!):** `control` → select the 3 Control count files (`SRR24376033`, `SRR24376035`, `SRR24376036`).
  - **Critical Galaxy `DESeq2` Quirk:** Galaxy computes `Level 1 / Level 2`. Putting **`bile` as Level 1** and **`control` as Level 2** guarantees that **positive $\log_2\text{FC}$ = Upregulated in Bile** (matching [08_deseq2_dge.R](../group-project/scripts/08_deseq2_dge.R)). If you swap them, all signs flip!
  - **Files have header:** **`Yes`** (Galaxy `featureCounts` tables include a header row).
  - **Output selector:** Enable **`Generate plots for visualizing the analysis results`** (this automatically generates your **PCA plot**, sample-to-sample distance heatmap, dispersion plot, and MA plot in one PDF!) and **`Output normalized counts table`** (needed for `Heatmap2`).
- **Sanity-Check Benchmark:** Expect **`~1,764` genes tested** and **`~444` significant DEGs** at `padj < 0.05` and `|log2FC| >= 1.0`. Top upregulated genes include DNA repair (`addA`, `recU`) and mevalonate/lipid synthesis (`mvk`, `fni`); top downregulated includes the conjugated bile salt MFS transporter (`T285_RS00300`).

### Stage 7 — Annotation & Filtering (`Annotate DESeq2/DEXSeq output tables` + `Filter`)
- **What it does:**
  1. `Annotate DESeq2/DEXSeq output tables` joins your `DESeq2` result table with `genomic.gtf` (matching `gene_id`) to append genomic coordinates, strand, biotype (`protein_coding`/`pseudogene`), and gene symbols (`addA`, `ppc`, `mvk`, `carB`) alongside `T285_RS*` locus tags.
     - **RefSeq bacterial GTF quirk:** Galaxy's `Annotate DESeq2` defaults to looking for `gene_name` (used in human/mouse GENCODE/Ensembl GTFs), which makes Column 13 `NA` for every row on bacterial RefSeq GTFs. Change the name/additional tag from `gene_name` to **`gene`** to pull symbols like `addA`, `ppc`, `mvk`, `carB`.
     - Even with `gene`, only **25.5% (455 / 1,784)** of *L. johnsonii* N6.2 genes have a short symbol in `genomic.gtf` (the remaining ~75%—including top DEGs like `T285_RS00300`, `T285_RS04560`, `T285_RS02655`—still show `NA`), which is why **`Volcano Plot` should still use `Labels = Column: 1` (`T285_RS*`)**.
  2. `Filter data on any column using simple expressions` extracts the significant DEG list using `c7 < 0.05 and abs(c3) >= 1` (or `c7 < 0.05 and (c3 > 2 or c3 < -2)` for the TA's 4-fold cutoff; check exact column numbers with `👁`—by default: Col 1 = GeneID, Col 2 = baseMean, Col 3 = log2FC, Col 6 = pvalue, Col 7 = padj).

### Stage 8 — Visualization (`Volcano Plot`, `Heatmap2`, `PCA`)
- **PCA Plot:** Already generated inside the **`DESeq2` plots PDF**—check that the 3 Control samples cluster tightly on one side of PC1 and the 3 Bile samples on the other.
- **`Volcano Plot` (Galaxy tool — exact parameters):**
  - You can feed **either** the **raw Galaxy `DESeq2` result file** (fastest—no extra annotation step needed) **or** the **Annotated `DESeq2` table** from Stage 7. Use the exact settings below:

  | Galaxy `Volcano Plot` Parameter | Raw `DESeq2` Result File *(recommended quick path)* | Annotated `DESeq2` Table *(Stage 7 output)* |
  | :--- | :--- | :--- |
  | **Specify an input file** | `DESeq2 result file` (7 cols, no header) | `Annotate DESeq2` output (13 cols, no header) |
  | **File has header?** | **`No`** | **`No`** *(row 1 starts directly with `T285_RS*`)* |
  | **FDR (adjusted P value)** | **`Column: 7`** (`padj`) | **`Column: 7`** (`padj`) |
  | **P value (raw)** | **`Column: 6`** (`pvalue`) | **`Column: 6`** (`pvalue`) |
  | **Log Fold Change** | **`Column: 3`** (`log2FC`) | **`Column: 3`** (`log2FC`) |
  | **Labels** | **`Column: 1`** (`gene_id`, `T285_RS*`) | **`Column: 1`** (`gene_id`, `T285_RS*` — **do NOT use `Column: 13`**, which is `NA` because RefSeq bacterial GTFs use `gene` instead of `gene_name`) |
  | **Significance threshold** | **`0.05`** | **`0.05`** |
  | **LogFC threshold to colour** | **`2.0`** *(matches TA's `\|log2FC\| > 2` 4-fold cutoff)* or **`1.0`** *(standard 2-fold)* | **`2.0`** or **`1.0`** |
  | **Points to label** | **`Significant`** → **Only label top most significant:** **`10`** *(or `15`)* | **`Significant`** → **Top:** **`10`** *(or `15`)* |

  - **Plot Options (optional, makes the figure report-ready):**
    - **Plot title:** `Bile vs. Control (L. johnsonii N6.2)`
    - **Label for x axis:** `log2(Fold Change)` · **Label for y axis:** `-log10(P-value)`
    - **Label for Up / Down / NotSig:** `Upregulated in Bile` / `Downregulated in Bile` / `Not Significant`
    - **Label boxes:** `Yes` *(prevents overlapping text)*
  - **Plain-English reading:** X-axis = how big the change is ($\log_2\text{FC}$); Y-axis = how statistically confident you are ($-\log_{10}(\text{p-value})$). Genes in the upper-right are strongly upregulated in bile; upper-left are strongly downregulated.
- **`Heatmap2` (Galaxy tool):**
  - Join your filtered Top-30 DEG IDs with the `DESeq2` **normalized counts table** (using `Join two Datasets`), then run `Heatmap2` with **Data transformation = `Log2(value+1)`** and **Enable data clustering = `Yes`**, **Scale data by row (Z-score)** so each gene's relative pattern across the 6 samples pops out cleanly.

---

## 5. Track A (For You): Automating Galaxy with an Importable `.ga` Workflow

Instead of clicking through 10 tools every time you test or verify the project, you should run the pipeline **once** on `usegalaxy.eu` (or assemble it in the Galaxy Workflow Editor) and export a reusable **`.ga` (Galaxy Workflow JSON)** file.

### Why Collections Make a `.ga` Workflow 10× Cleaner

If you wire individual files into a `.ga` workflow, it only works for 6 hardcoded files. If you wire **Dataset Collections** as the workflow inputs, the *same* `.ga` file works for **any number of samples** (Group 04's 6 samples, or any other group's 4 or 12 samples) in one click!

### The Smart Two-Collection Input Pattern (Solving the `DESeq2` Split)

Galaxy `DESeq2` requires you to explicitly tell it which count files belong to **Treatment (`bile`)** and which belong to **Control (`control`)**. The cleanest way to automate this inside a single `.ga` workflow is **Option 1 (Two Input Collections)**:

1. **Workflow Inputs (4 nodes total):**
   - `Input 1`: **Control Paired Collection** (`list:paired` — `SRR24376033`, `SRR24376035`, `SRR24376036`)
   - `Input 2`: **Treatment (Bile) Paired Collection** (`list:paired` — `SRR24376031`, `SRR24376032`, `SRR24376034`)
   - `Input 3`: **Reference Genome FASTA** (`genomic.fna`, datatype `fasta`)
   - `Input 4`: **Reference Annotation GTF** (`genomic.gtf`, datatype `gtf`)
2. **Parallel QC → Trim → Align → Count Branches (or Merge + Split via Group Tags):**
   - *Simplest to build & debug:* Run `Merge Collections` on `Input 1 + Input 2` for `MultiQC #1–#4`, while keeping the two branches (`Control` and `Bile`) running through identical `FastQC → Trimmomatic → FastQC → HISAT2 → featureCounts` nodes—then plug `Bile featureCounts` directly into `DESeq2 Factor Level 1` and `Control featureCounts` directly into `DESeq2 Factor Level 2`!
   - *Even cleaner (Pro trick):* Tag `Input 1` with `#control` and `Input 2` with `#bile` using Galaxy **Group Tags** (`#`), merge them into **one** collection so you only wire **one** copy of `FastQC → Trimmomatic → HISAT2 → featureCounts`, and then use `Filter collection` (or `Split` by tag) right before `DESeq2`.
3. **Downstream Convergence (Single Path):**
   - `DESeq2` (`Level 1 = Bile counts`, `Level 2 = Control counts`)
   - → `Annotate DESeq2/DEXSeq output tables` (wired to `Input 4: genomic.gtf`)
   - → `Filter` (`padj < 0.05` and `abs(log2FC) >= 1`)
   - → `Volcano Plot` (wired to Annotated DESeq2 table)
   - → `Join` (`Filtered top DEGs` + `DESeq2 Normalized Counts`) → `Heatmap2`

### How to Create & Export Your `.ga` File in 5 Minutes

1. **Option 1 — Extract from History (matches lab manual p. 16):**
   - Run the pipeline once cleanly on `usegalaxy.eu` using Paired Collections.
   - Delete any failed (red) jobs so the history graph is spotless.
   - Click **History Options (`≡`) → `Extract Workflow`**.
   - Name it `BT338IU_Prokaryotic_RNAseq_Group04`, verify all checkboxes are ticked, and click **`Create Workflow`**.
   - Go to **Workflows → Workflow Actions (`▾`) → `Download`** to save `BT338IU_Prokaryotic_RNAseq_Group04.ga` into this repository.
2. **Share a "Clean Starting History" with Teammates:**
   - Create a separate history containing *only* the 6 raw paired FASTQs (already bundled into `Control_Pairs` and `Bile_Pairs`) + `genomic.fna` + `genomic.gtf`.
   - Click **History Options (`≡`) → `Share or Publish` → `Make History accessible`** and send the link to your teammates. They click **Import this history** and skip the 20-minute download step while still practicing every GUI tool manually!

---

## 6. Track B (For Your Teammates): Exam-Ready Manual Galaxy GUI Walkthrough

Give your teammates this exact step-by-step checklist. It teaches them **what to click**, **what to check**, and **how to survive an exam** without clicking 60 separate times.

### Step 0: Get Data Into `usegalaxy.eu`

- **For the Group Project (Remote Fetch — Fast, No Wi-Fi Upload):**
  1. Name your history: click the pencil icon next to `Unnamed history` → `Group04_L_johnsonii_RNAseq`.
  2. In the left Tools panel, search **`Faster Download and Extract Reads in FASTQ`**.
  3. Set *select input type* → `List of SRA accession, one per line` → click `Upload Data` → `Paste/Fetch data`, paste the 6 SRR IDs (`SRR24376031`–`SRR24376036`), set name to `srr-list.txt`, click `Start`.
  4. Run `Faster Download and Extract Reads in FASTQ` on `srr-list.txt`. Galaxy automatically outputs a **Paired-end data collection** (`Pair-end data (fasterq-dump)`).
  5. Upload `genomic.fna` (set Type = `fasta`) and `genomic.gtf` (set Type = `gtf`) via **Upload Data → Choose local file**.
- **For the Exam (If Given Local `.fastq.gz` Files):**
  1. Click **Upload Data → Choose local files** → select all paired `.fastq.gz` files → `Start` → `Close`.
  2. Click the **Select items (checkbox icon)** at the top of the History panel → tick all FASTQ files → **`For all selected...` → `Build List of Dataset Pairs`**.
  3. Verify `_1` (Forward) matches `_2` (Reverse) for every sample, name the collection `Raw_Reads_Paired`, and click **`Create collection`**.

### Steps 1–8: The 10-Click Manual GUI Checklist

| Step | Search Tool in `usegalaxy.eu` | Input (Click the **Folder / Collection Icon** `📁`!) | Must-Change Parameters (Everything Else Default) | Verify Before Moving On |
| :-: | :--- | :--- | :--- | :--- |
| **1a** | `FastQC` | `Raw_Reads_Paired` (collection) | Default | All green; don't panic at red Per-Base Content |
| **1b** | `MultiQC` | `FastQC` **RawData** collection | Tool used: `FastQC` | Open HTML (`👁`): check Phred > Q30 & adapter level |
| **2** | `Trimmomatic` | `Raw_Reads_Paired` (collection) | Mode: `Paired-end (as collection)`; `ILLUMINACLIP` = `Yes` (`TruSeq3-PE-2`, `2:30:10:2:true`); Operations: `LEADING:3`, `TRAILING:3`, `SLIDINGWINDOW:4:15`, `MINLEN:36` | Confirm **`paired`** output collection is green |
| **3a** | `FastQC` | Trimmomatic **`paired`** collection | Default | All green |
| **3b** | `MultiQC` | Post-trim `FastQC` **RawData** collection | Tool used: `FastQC` | Open HTML (`👁`): adapters gone, Q-scores clean |
| **4a** | `HISAT2` | Trimmomatic **`paired`** collection | Reference: `Use a genome from history` → `genomic.fna`; Input: `Paired-end Dataset Collection`; **Spliced alignment → Disable spliced alignment = `Yes`** *(prokaryotes only!)*; **Summary → Machine-friendly = `Yes`** | All BAMs green |
| **4b** | `MultiQC` | `HISAT2` **mapping summary** collection | Tool used: `HISAT2` | Open HTML (`👁`): alignment rate ~`99%` |
| **5a** | `featureCounts` | `HISAT2` sorted BAM collection | Strand: **`Stranded (Reverse)`**; Annotation: `In your history` → `genomic.gtf`; **GFF feature type: `gene`** *(for bacteria; `exon` for eukaryotes!)*; **GFF gene ID: `gene_id`**; Paired-end: `Count fragments` + `Both reads aligned` + `Exclude chimeric` = `Yes` | Count tables green |
| **5b** | `MultiQC` | `featureCounts` **Summary** collection | Tool used: `featureCounts` | Open HTML (`👁`): **Assigned > 80%** (~6.3–8.6M pairs) |
| **6** | `DESeq2` | Individual count files (or split collections) | Factor: `condition`; **Level 1 (`bile`)** = `031, 032, 034`; **Level 2 (`control`)** = `033, 035, 036`; Header = `Yes`; **Output plots = `Yes`**; **Output normalized counts = `Yes`** | Open PDF (`👁`): check **PCA** separates Bile vs Control |
| **7** | `Annotate DESeq2/DEXSeq output tables` + `Filter` | `DESeq2` results table + `genomic.gtf` | Match `gene_id`; change symbol tag from `gene_name` → **`gene`** *(only 25.5% of bacterial genes have symbols; rest stay `NA`)*; `Filter` with `c7 < 0.05 and abs(c3) >= 1` | Expect ~`444` significant DEGs (13 cols, no header) |
| **8** | `Volcano Plot` & `Heatmap2` | Raw or Annotated `DESeq2` table (Volcano) / Top-30 normalized counts (Heatmap2) | Volcano: Header = **`No`**, **FDR = `c7`**, **P-val = `c6`**, **LogFC = `c3`**, **Labels = `c1`** (`T285_RS*`, since `c13` is `NA`), `FDR < 0.05`, `\|log2FC\| >= 2.0` *(or `1.0`)*, label top `10–15`; Heatmap2: `Log2(value+1)`, cluster rows/cols, scale by row | Inspect plots visually (`👁`): red/blue symmetry & readable labels |
| **9a** | `Filter data on any column using simple expressions` | **Raw (unannotated) `DESeq2` result file** | Condition: `c7 < 0.05 and (c3 >= 1 or c3 <= -1)` *(full 444 DEGs)* **or** `c7 < 0.05 and (c3 > 2 or c3 < -2)` *(TA's stricter 111-DEG subset for faster Blast2GO)*; Header lines to skip: **`0`** | Expect `444` rows (`|log2FC| >= 1`) or `111` rows (`|log2FC| > 2`) |
| **9b** | `Filter data on any column using simple expressions` | `genomic.gtf` | Condition: **`c3 == "CDS"`** *(use `CDS`—NOT `exon`—for Blast2GO coding sequences even though `featureCounts` used `gene`)*; Header lines to skip: **`0`** | Expect `1,720` CDS rows; confirm datatype is still `gtf` |
| **9c** | `Filter GTF data by attribute values_list` | Filter: **Step 9b output**; Attribute values: **Step 9a output** | Using attribute name: **`gene_id`** *(reads Col 1 `T285_RS*` from Step 9a)* | Expect `432` CDS rows (`|log2FC| >= 1`) or `108` (`|log2FC| > 2`) |
| **9d** | `bedtools getfasta` | BED/GFF: **Step 9c output**; FASTA: uncompressed `genomic.fna` (History) | **Force strandedness (`-s`) = `Yes`** *(CRITICAL fix missing from TA PDF!)*; `-name` = `No` *(keep Step 9c GTF to map coordinates back to `gene_id`)* | Open FASTA (`👁`): check `-` strand genes are reverse-complemented (`(-)` in header, start with `ATG`/`GTG`/`TTG`), then download for Blast2GO |

### Top 6 Exam-Day Galaxy Traps & Instant Fixes

1. **"My tool won't let me select my collection!"** → Click the **Folder icon (`📁` — Dataset collection)** next to the input dropdown. By default Galaxy only shows single datasets (`📄`).
2. **"My `featureCounts` Assigned rate is <5%!"** → You left either **feature type = `exon`** (on a bacterial GTF) or **strandedness = `Forward`** instead of `Reverse`. Click the re-run icon (`↻`) on `featureCounts` and fix both.
3. **"My Volcano plot has upregulated and downregulated genes backwards!"** → In Galaxy `DESeq2`, **Factor Level 1 is the numerator** and **Factor Level 2 is the denominator**. Put Treatment (`bile`) as Level 1 and Control (`control`) as Level 2.
4. **"My `genomic.gtf` (or Step 9b filtered GTF) isn't showing up in the GTF dropdown!"** → Galaxy auto-detected it as `tabular` or `gff`. Click the pencil icon (`✎`) on the dataset → **Datatypes** tab → change to **`gtf`** → `Change datatype`.
5. **"A job turned red (failed)!"** → Never blindly re-run. Click the **bug icon (`🐞`)** on the red dataset → read the last 5 lines of `stderr` (90% of the time it's a wrong datatype, mismatched paired-end reads, or missing GTF attribute).
6. **"Half my extracted DEG FASTA sequences don't start with `ATG` (they end in `CAT`)!"** → You forgot to enable **`Force strandedness (-s)` = `Yes`** in `bedtools getfasta` (omitted in the TA's screenshot). Without `-s`, all 178 minus-strand CDS DEGs (~41%) are extracted as antisense DNA!

---

## 7. Complete-Picture Downstream Extensions (Beyond the Professor's Cutoff)

Even though your class stopped at Volcano/Heatmap, a complete RNA-seq study answers two deeper questions: **"What biological pathways are these 444 DEGs turning on/off?"** (Extension A) and **"Are there expressed mutations/SNPs in this strain?"** (Extension B).

### Extension A: Functional Enrichment (DEG FASTA Extraction → Blast2GO Basic 6.0 / GO & KEGG)

- **Plain-English Goal:** Reading a list of 444 individual genes is overwhelming. Functional enrichment tests whether specific biological processes (e.g., *DNA repair*, *mevalonate biosynthesis*, *bile salt transport*) appear in your Up/Down gene lists far more often than expected by random chance (using Fisher's exact test / hypergeometric test with FDR correction).
- **The Bacterial ID-Mapping Catch:** Web tools like **ShinyGO 0.85** (mentioned in Lecture 1) work effortlessly for human, mouse, and *E. coli* K-12, but often **do not recognize custom RefSeq locus tags** like `T285_RS04580` for *L. johnsonii* N6.2. That is why the TA posted [filter-fasta-guide.pdf](../references/filter-fasta-guide.pdf): extracting the raw DEG nucleotide sequences as a `.fasta` file lets **Blast2GO Basic 6.0** annotate them directly via `blastx` + GO mapping regardless of organism ID format.

#### TA Guide Audit (`filter-fasta-guide.pdf`) — Validated Against Group 04 (`L. johnsonii` N6.2)

The TA's 4-step Galaxy chain (`Filter DESeq2` → `Filter GTF` → `Filter GTF by attribute values_list` → `bedtools getfasta`, demonstrated on *E. coli* K-12 `GCF_000005845.2`) is **structurally valid for Group 04**, because both our `genomic.gtf` and Galaxy `DESeq2` Col 1 share `gene_id` (`T285_RS*`). However, auditing her screenshots against our actual Group 04 files (`group-project/ref/genomic.gtf` and `group-project/dge/group-04_deseq2_significant.tsv`) revealed **1 critical bug and 4 important caveats** you must fix:

| Issue (Severity) | What the TA Guide Shows | Impact on Group 04 (*L. johnsonii* N6.2) | Required Fix |
| :--- | :--- | :--- | :--- |
| **1. Missing `-s` Strandedness in `bedtools getfasta`** *(High)* | Step 4 leaves `Force strandedness (-s)` OFF (visible on p. 4: seq 3 ends in `...CAT`, reverse-complement of `ATG`). | **178 / 432 CDS DEGs (41.2%)** (or 190 / 444 `gene` DEGs, 42.8%) are on the `-` strand and are extracted as **antisense DNA**. `blastx` can still hit frames `-1/-2/-3`, but `+1` ORF translation (e.g., for **MODELLER** in Part 3) will produce gibberish. | Set **`Force strandedness (-s)` = `Yes`** in `bedtools getfasta` (reverse-complements `-` strand genes into true `5' → 3'` coding orientation). |
| **2. `c3 == "CDS"` vs. `gene` vs. `exon`** *(Medium)* | Step 2 says *"CDS, exon, gene, depend on your feature-count setting"*. | Our `featureCounts` used `-t gene` (444 DEGs), **but** for Blast2GO you should **still use `c3 == "CDS"`**: it keeps all **432 coding DEGs** (418 `protein_coding` + 14 `pseudogene`, all single-CDS with 0 frameshift splits, excluding the 3-bp stop codon) and cleanly drops **12 non-coding RNAs** (11 `tRNA` + 1 `tmRNA`) that have no protein hits. Never use `c3 == "exon"` on bacterial RefSeq GTF (returns **0 protein-coding genes**!). | Use **`c3 == "CDS"`** for Blast2GO / protein analysis (or `c3 == "gene"` only if you intentionally want the 12 tRNA/tmRNA sequences included). |
| **3. Raw vs. Annotated DESeq2 Input + Threshold** *(Medium)* | Step 1 uses `c7<0.05 and (c3>2 or c3<-2)`, skip `0` headers, on raw Galaxy `DESeq2`. Step 3 text has a typo (*"And attribute name: Output DESeq filter"*), though the screenshot correctly sets `Using attribute name: gene_id`. | Running `c7`/`c3` with `0` skipped headers **only works on raw Galaxy `DESeq2` output** (0 headers, Col 1 = `gene_id`, Col 3 = `log2FC`, Col 7 = `padj`). Feeding an annotated table shifts columns and fails. Also, `|log2FC| > 2` yields **111 DEGs (108 CDS)** vs. our standard `|log2FC| >= 1` (**444 DEGs, 432 CDS**). | Feed the **raw Galaxy `DESeq2` output** into Step 1. Use `|log2FC| >= 1` (432 CDS) for complete enrichment, or the TA's `|log2FC| > 2` (108 CDS) if Blast2GO Basic cloud `blastx` is too slow for 432 sequences. |
| **4. Coordinate-Only FASTA Headers** *(Low–Medium)* | Step 4 outputs `>NC_000913.3:348681-349569` (no `gene_id`). Even with `-name = Yes`, `bedtools getfasta` on a GTF only prints Col 3 (`>CDS::NC_022909.1:...`). | Inside Blast2GO, you cannot immediately see which `T285_RS*` / `addA` / `mvk` gene each sequence is. | Keep **Step 9c's filtered GTF** as a coordinate-to-`gene_id` lookup table—or in Galaxy use **`gffread`** (on Step 9c GTF + `genomic.fna`) to get both automatic `-` strand reverse-complementation *and* informative IDs in the FASTA headers. |
| **5. Uncompressed FASTA & GTF Datatype** *(Low)* | Step 4 uses uncompressed FASTA (`fasta`), and `Filter1` on GTF skips the 5 `#` comment header lines automatically. | `bedtools getfasta` fails on `.fna.gz`; Step 9c won't see Step 9b's output if Galaxy resets its datatype to `tabular`. | Ensure `genomic.fna` is uncompressed (`fasta`) and Step 9b's output datatype is `gtf` (fix via `✎` if needed). |

- **Other Enrichment Options for *L. johnsonii* N6.2:**
  1. **TA's Tool (`Blast2GO Basic 6.0`, Part 2 of PDF):** Upload the Step 9d DEG CDS FASTA → run `blastx` + InterProScan + GO Mapping + Annotation → generate Biological Process, Molecular Function, and Cellular Component charts. *(Bonus: our RefSeq `genomic.gtf` CDS rows already embed `Ontology_term "GO:..."` and `protein_id "WP_..."` attributes, which you can use to cross-check Blast2GO's output!)*
  2. **Fastest Web Path (`eggNOG-mapper` / `BlastKOALA`):** Upload the same DEG CDS FASTA (or translated protein FASTA from `GCF_000498675.1`) to get GO terms and KEGG K-numbers without Blast2GO's rate limits.
  3. **Inside Galaxy (`goseq`):** Requires (1) a 2-column DEG status table (`gene_id`, `True/False`), (2) gene lengths (from `featureCounts` column 6), and (3) a gene-to-GO mapping table. `goseq` corrects for **gene-length bias** (longer genes accumulate more reads and have more statistical power to appear significant).

#### Upcoming Course Software Setup (Parts 2–4 of `filter-fasta-guide.pdf`)

The second half of the TA's PDF prepares the class for Functional Annotation (Lecture 2 finish) and the upcoming **Structural Bioinformatics** lectures:

- **Part 2 — Blast2GO Basic 6.0:** Download from [biobam.com/blast2go-previous-versions/](https://www.biobam.com/blast2go-previous-versions/) and register a free Basic account at [biobam.com/blast2go-basic/](https://www.biobam.com/blast2go-basic/).
- **Part 3 — MODELLER (Homology Modeling):** Download from [salilab.org/modeller/download_installation.html](https://salilab.org/modeller/download_installation.html) and register with your **HCMIU student email** at [salilab.org/modeller/registration.html](https://salilab.org/modeller/registration.html) to receive the academic license key. *(Local note: `mod10.7` is already installed in your `mamba` `sbvs` environment; teammates on Windows/macOS should follow Part 3.)*
- **Part 4 — PyMOL 3.1 (Molecular Visualization):** Download from [pymol.org](https://pymol.org/) (bundles Python 3.10). *(Local note: `pymol-open-source` is already installed in your `mamba` `sbvs` environment.)*

### Extension B: Transcriptome Variant Calling (`SAMtools` / `BCFtools` → `VCF` → `IGV`)

From Lecture 2 §3 (p. 25 of [lab-manual.pdf](../references/lab-manual.pdf)), you can reuse the exact same **sorted `.bam` files from `HISAT2` (Stage 4)** to detect SNPs and small insertions/deletions (indels) in expressed genes.

- **Exact Galaxy (`usegalaxy.eu`) Tool Chain:**
  1. **`bcftools mpileup`** (Input: HISAT2 sorted `.bam` + Reference: `genomic.fna` from history) — piles up all aligned reads at every genomic position and calculates genotype likelihoods.
  2. **`bcftools call`** (Input: `mpileup` output; Consensus/multiallelic caller = **`-m`**, Ploidy = **`1` (haploid)** for bacteria!) — calls actual variant sites into a `.vcf` file.
  3. **`bcftools filter`** (e.g., `QUAL >= 30 && DP >= 10`) — removes low-confidence sequencing errors where quality or read depth is too low.
  4. **Visualize in `IGV`:** Download a sorted `.bam` + `.bai` index, `genomic.fna`, `genomic.gtf`, and the filtered `.vcf`, then load them into IGV to inspect individual SNPs visually against read pileups.
- **Plain-English Scientific Caveats (RNA-seq vs. DNA-seq Variant Calling):**
  - You can **only** detect variants in **expressed genes** (silent genes and intergenic promoters have zero reads).
  - Reverse transcription during cDNA library prep introduces occasional false SNPs, and bacterial polycistronic transcripts can have uneven coverage. Treat RNA-seq variants as *candidates* to confirm with genomic DNA sequencing or Sanger sequencing.

---

## 8. 60-Minute Peer-Teaching Agenda (Teaching This Back to Your Teammates)

Do not lecture them on algorithms—teach them the **story of the data** and let them click through one clean run together:

1. **Minutes 0–15 — The 5-File Story (Whiteboard / Screen):**
   - Draw the 1-line flow: `FASTQ (raw reads) → Trimmed FASTQ → BAM (mapped to genome) → Counts Table → DESeq2 (stats) → Volcano/Heatmap`.
   - Explain the **4 Prokaryotic Traps** (custom genome, no splicing, `gene` not `exon`, reverse-stranded) so they never get stuck with 0% assigned counts.
2. **Minutes 15–35 — Live Hands-On Run (Shared Raw History):**
   - Have every teammate import your **Clean Raw History** on `usegalaxy.eu`.
   - Walk them together through `FastQC → MultiQC → Trimmomatic → FastQC → MultiQC → HISAT2 → MultiQC → featureCounts → MultiQC` using the **Folder (`📁`) collection icon**. Emphasize how to read the 4 MultiQC checkpoints.
3. **Minutes 35–50 — `DESeq2`, Annotation & Volcano Plot:**
   - Run `DESeq2` live, emphasizing **Level 1 = Treatment (`bile`) / Level 2 = Control (`control`)**.
   - Open the PCA plot and Volcano plot together and connect 2–3 real Group 04 hits (`addA`/`recU` DNA repair under bile stress, `mvk`/`fni` cell-envelope lipid remodeling, `T285_RS00300` bile transporter) back to microbiology so it feels meaningful to wet-lab scientists.
4. **Minutes 50–60 — Exam-Day Trap Drill:**
   - Quiz them on the **5 Exam Traps** (Section 6 above): *"What if featureCounts says 2% assigned?"*, *"What if your GTF isn't in the dropdown?"*, *"Which factor level goes first in DESeq2?"*.
