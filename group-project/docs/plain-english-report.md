---
title: Group 04 RNA-seq Project — Plain-English Progress Report
doc-type: report
created: 2026-11-28
tags:
  - group-project
  - rnaseq
  - layman-report
  - lactobacillus-johnsonii
---

# Group 04 Project Report: A Plain-English Guide to What We Have Done

**Course:** BT338IU – Practice in Bioinformatics  
**Group:** 04 | **Dataset:** `PRJNA964723` (*Lactobacillus johnsonii* N6.2)  
**Source Folder:** `group-project/`

---

## 1. The Big Picture (In 30 Seconds)

We are studying how a helpful gut bacterium—***Lactobacillus johnsonii* N6.2**, a probiotic commonly associated with digestive and immune health—reacts when it encounters **bile**, the harsh digestive fluid found in the human small intestine.

In a 2024 study (Beliakoff et al.), researchers discovered that exposing this probiotic to bile causes it to release roughly **100 times more microscopic bubbles** (called *extracellular vesicles*) that help calm and regulate human immune cells. To figure out *which internal genes* the bacterium switches on or off to survive bile and produce these bubbles, the researchers measured its active genetic messages (RNA) under normal conditions versus bile stress.

So far, inside `group-project/`, we have completed the entire **data preparation and measurement pipeline**: we downloaded **35 GB** of raw genetic sequencing data (nearly **48 million pairs** of short genetic snippets), checked their quality, cleaned out laboratory artifacts, matched them back to the bacterium's complete DNA blueprint with **>99% accuracy**, and distilled all of that raw data into a clean **132 KB spreadsheet** measuring the activity level of **1,784 genes** across 6 lab samples.

> [!NOTE]
> **Where we are right now:** The heavy lifting of turning raw sequencing machine output into a clean gene-activity table is **100% complete**. The next stage (not yet run in `group-project/`) will be statistical analysis to pinpoint exactly which genes increased or decreased in response to bile.

---

## 2. The Biological Story & Our 6 Lab Samples

Every living cell has a permanent DNA instruction manual (its **genome**). Whenever a cell wants to build a protein or respond to stress, it makes temporary working copies of specific instructions—these working copies are called **RNA**.

**RNA sequencing (RNA-seq)** is like taking a snapshot of a busy factory floor and counting how many copies of each instruction sheet are currently being printed. If a gene has 10,000 RNA copies under bile stress and only 500 in normal broth, that gene is working overtime to help the bacterium cope with bile.

Our dataset (`PRJNA964723`) contains **6 biological samples**—3 grown in normal nutrient broth (**Control**) and 3 grown in broth containing **0.2% bovine bile** (**Bile**). Having 3 independent repeats per condition lets scientists separate real biological changes from random lab variation.

| Experimental Group | Replicate | Public Run ID | Lab Sample Name | Raw Read Pairs Downloaded |
| :--- | :---: | :--- | :--- | ---: |
| Control (normal broth) | 1 | `SRR24376036` | `Ljn_CNTRL_01` | 7,859,010 |
| Control (normal broth) | 2 | `SRR24376035` | `Ljn_CNTRL_02` | 6,995,853 |
| Control (normal broth) | 3 | `SRR24376033` | `Ljn_CNTRL_03` | 9,385,497 |
| Bile Stress (0.2% bile) | 1 | `SRR24376032` | `Ljn_BILE_01` | 7,157,456 |
| Bile Stress (0.2% bile) | 2 | `SRR24376034` | `Ljn_BILE_02` | 7,312,110 |
| Bile Stress (0.2% bile) | 3 | `SRR24376031` | `Ljn_BILE_03` | 9,266,307 |
| **Total (6 samples)** | — | — | — | **47,976,233** |

---

## 3. How the Workflow Fits Together

Think of our pipeline as taking millions of shredded strips of text from a bacterial cell, checking if the print is legible, trimming off frayed edges, matching each strip to the master reference book, and tallying how many times each chapter (gene) appeared.

```mermaid
flowchart LR
    S1["1. Download Data<br/>47.98M read pairs<br/>(35 GB raw text)"]
    S2["2. Raw Health Check<br/>FastQC + MultiQC<br/>(12 files inspected)"]
    S3["3. Clean & Trim<br/>Trimmomatic<br/>47.42M pairs kept (98.8%)"]
    S4["4. Post-Trim Check<br/>FastQC + MultiQC<br/>(verify cleanup)"]
    S5["5. Map to Genome<br/>HISAT2 + SAMtools<br/>99.0%–99.3% matched"]
    S6["6. Count Genes<br/>featureCounts<br/>43.72M pairs counted<br/>(1,784 genes, 132 KB)"]

    S1 --> S2 --> S3 --> S4 --> S5 --> S6
```

---

## 4. Step-by-Step Walkthrough of Everything We Did

### Stage 1: Downloading the Raw Genetic Data

- **Scripts used:** `group-project/scripts/01_fetch_sra.sh` (primary NCBI download) and `01_fetch_ena.sh` (European mirror alternative)
- **Output folder:** `group-project/fastq/` (35 GB across 12 files)

**What we did in plain English:**  
Sequencing machines cannot read an entire RNA molecule from start to finish in one go. Instead, they chop RNA into small fragments and read **150 genetic letters (`A`, `T`, `G`, `C`) from both ends** of every fragment. This is called **paired-end sequencing**, which is why each of our 6 samples produces two files: a forward read (`_1.fastq`) and a reverse read (`_2.fastq`), making **12 files** in total.

We automated downloading all 6 samples listed in `srr-list.txt` using a high-speed multi-connection downloader (`aria2c`) and unpacked them into standard text files (`FASTQ` format) that store both the genetic letters and a confidence score for every single letter.

---

### Stage 2: First Health Check on the Raw Data

- **Script used:** `group-project/scripts/02_multiqc_raw.sh` (plus `FastQC` run at the end of `01_fetch_sra.sh`)
- **Output folders:** `group-project/fastqc/` (4.0 MB) and `group-project/multiqc/` (6.1 MB)

**What we did in plain English:**  
Before trusting 35 GB of raw data, we ran **FastQC** (an automated diagnostic tool) on all 12 files and combined all 12 report cards into one side-by-side dashboard using **MultiQC** (`group-04_multiqc_report.html`).

**What we found:**
- **Read accuracy was excellent:** Sequencing machines grade each letter on a **Phred quality scale**, where `Q30` means 99.9% accuracy (1 error in 1,000 letters). Across all 12 files, **95.9%–98.5% of reads averaged Q30 or higher** (peaking around `Q36`, or ~99.97% accuracy), with practically zero unreadable letters (`N`).
- **No contamination from other organisms:** Different species have distinct proportions of `G` and `C` letters in their DNA. Every sample showed one smooth, single bell curve centered at **36%–38% GC**, closely matching *L. johnsonii* N6.2's known genome (~34.5% GC). No second bump appeared, confirming our samples are pure.
- **Very little leftover lab packaging ("adapters"):** During lab prep, short artificial DNA tags called *adapters* are glued to the ends of each fragment so the machine can grab them. Only a tiny trace appeared at the very tail of reads (up to ~0.6% in Control and ~2.4% in Bile), well below FastQC's 5% warning threshold.

> [!TIP]
> **Why did FastQC still show red/yellow flags on 3 checks?**  
> FastQC was originally designed for whole-genome *DNA* sequencing, where every piece of DNA is expected to appear roughly equally. In *bacterial RNA* sequencing, three flags appear even on spotless data:
> 1. **Per Base Sequence Content (first ~10 letters wobble):** Caused by the chemical primers used to convert RNA into DNA in the lab—a known, harmless signature of RNA-seq.
> 2. **Sequence Duplication Levels (~83%–87% duplicates):** Bacteria have compact genomes, and heavily active genes produce thousands of identical RNA copies. Seeing duplicates is actually the biological signal we want to measure.
> 3. **Overrepresented Sequences:** A few abundant native bacterial RNAs (each <0.6% of the file) showed up repeatedly—none matched synthetic lab adapter contamination.

---

### Stage 3: Cleaning and Trimming the Reads

- **Script used:** `group-project/scripts/03_trim_reads.sh`
- **Output folders:** `group-project/trimmed/` (6.2 GB, compressed) and `group-project/logs/*_trimmomatic.summary`

**What we did in plain English:**  
Even though the raw data looked strong, we ran **Trimmomatic** as a careful proofreader to remove any leftover lab adapter tags and snip off blurry, low-confidence letters at the ends of reads. Specifically, Trimmomatic performed four steps in strict order:

1. **Snip off Illumina adapter tags** (`ILLUMINACLIP` using `TruSeq3-PE-2.fa`).
2. **Trim very low-quality letters** (`< Q3`) from the start and end of each read.
3. **Scan with a 4-letter sliding window** and cut off the tail if the average quality drops below `Q15` (~96.8% accuracy).
4. **Discard fragments shorter than 36 letters**, because very short snippets are too ambiguous to place accurately on the genome.

Only pairs where **both** the forward and reverse reads survived were passed to the next stage (`*_paired.fastq.gz`). Across all 6 samples, **98.47% to 99.10%** of read pairs survived completely intact—a sign of very clean starting material:

| Sample | Condition | Raw Pairs | Surviving Pairs | Survival Rate | Dropped Pairs |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `SRR24376036` | Control 1 | 7,859,010 | 7,788,118 | 99.10% | 5,152 (0.07%) |
| `SRR24376035` | Control 2 | 6,995,853 | 6,890,820 | 98.50% | 7,295 (0.10%) |
| `SRR24376033` | Control 3 | 9,385,497 | 9,291,826 | 99.00% | 6,638 (0.07%) |
| `SRR24376032` | Bile 1 | 7,157,456 | 7,047,600 | 98.47% | 8,164 (0.11%) |
| `SRR24376034` | Bile 2 | 7,312,110 | 7,229,110 | 98.86% | 4,777 (0.07%) |
| `SRR24376031` | Bile 3 | 9,266,307 | 9,167,929 | 98.94% | 6,934 (0.07%) |
| **Total** | — | **47,976,233** | **47,415,403** | **98.83%** | **38,960 (0.08%)** |

*(The remaining ~0.9%–1.4% per sample were "singletons" where only one half of a pair survived; those were saved separately and excluded from paired mapping.)*

---

### Stage 4: Second Health Check (Verifying the Cleanup)

- **Script used:** `group-project/scripts/04_qc_trimmed.sh`
- **Output folders:** `group-project/fastqc-trimmed/` (3.9 MB) and `group-project/multiqc-trimmed/` (5.9 MB)

**What we did in plain English:**  
We ran **FastQC** and **MultiQC** a second time on the cleaned paired files—saving the results in separate folders so we can compare "before" and "after" side by side.

**What changed:**
- Average read length dipped only slightly from exactly **150 bp** to **147.3–149.2 bp** (median stayed at 150 bp), proving only tiny frayed tails and rare adapter read-throughs were snipped off.
- `Sequence Length Distribution` shifted from `PASS` to `WARN` simply because reads are no longer all identically 150 bp after trimming—which is expected and desired after a cleanup step.
- Quality scores remained high across every sample, confirming the reads were ready for mapping.

---

### Stage 5: Matching Snippets to the Bacterial Genome (Alignment)

- **Reference files:** `group-project/ref/` (`GCF_000498675.1` — *Lactobacillus johnsonii* N6.2 complete genome, **1,887,251 DNA letters** / 1.89 Mb, indexed in `ref/hisat2_idx/`)
- **Outputs:** `group-project/align/SRR24376031–36.sorted.bam` + `.bai` index files (3.1 GB total) and `group-project/logs/*_hisat2.log`

**What we did in plain English:**  
Next, we took the official reference DNA blueprint of *L. johnsonii* N6.2 (`genomic.fna`, RefSeq `GCF_000498675.1`) and built a fast search index for it. Then we used **HISAT2** to figure out the exact genomic address where each of our 47.4 million cleaned read pairs originated, and sorted/indexed those map files (`BAM` format) using **SAMtools** so downstream tools can jump to any gene instantly.

**What we found:**  
The match rates were remarkably high across every single sample:
- **Overall alignment rate:** **99.01% to 99.25%** of reads mapped cleanly to the *L. johnsonii* N6.2 genome.
- **Uniquely placed pairs:** **96.04% to 97.94%** of read pairs landed cleanly in **one exact, unambiguous location** with both ends facing the expected way (`aligned concordantly exactly 1 time`).

In plain terms, virtually every snippet in our dataset truly came from our target probiotic bacterium, with almost no mystery DNA or sequencing garbage.

---

### Stage 6: Counting How Active Each Gene Is

- **Script used:** `group-project/scripts/05_count_features.sh`
- **Outputs:** `group-project/counts/group-04_featurecounts.tsv` (132 KB gene-by-sample spreadsheet) and `group-04_featurecounts.tsv.summary`

**What we did in plain English:**  
Knowing *where* each snippet landed on the chromosome is only half the puzzle—we also need to know *which gene* lives at that address. Using the genome's official map of gene coordinates (`genomic.gtf`, which catalogs **1,784 genes**: 1,674 protein-coding genes, 54 tRNAs, 41 pseudogenes, 12 rRNAs, and 3 small functional RNAs), we ran **featureCounts** to tally how many cleaned read pairs fell inside each gene across all 6 samples in one pass.

**Two important technical catches our script got right:**
1. **Checking the reading direction (strand-specificity):** DNA is a double helix—like a two-way street where some genes are written on the "eastbound" lane and others on the "westbound" lane. Before counting, we verified which direction this lab kit recorded RNA: testing on `SRR24376036` showed **~7.20 million** matches in the reverse direction (`-s 2`) versus only **0.19 million** in the forward direction (`-s 1`). Setting `STRAND=2` ensured we counted true gene activity rather than accidental opposite-strand noise.
2. **Using bacterial gene labels (`-t gene` instead of `-t exon`):** Standard human RNA-seq tutorials tell `featureCounts` to count `exon` entries. However, bacterial genes do not have introns/exons, and NCBI's bacterial GTF files only use `exon` labels for rRNA/tRNA—not protein-coding genes! Counting by `-t gene` ensured all **1,674 protein-coding genes** were properly captured.
3. **Strict counting rules (`-p --countReadPairs -B -C`):** Each paired-end fragment was counted once (not twice for its two ends), both ends had to map cleanly, and mismatched ("chimeric") pairs were excluded.

**What we found:**
- **43,718,566 paired fragments** were cleanly assigned to specific genes across the 6 samples (**89.77%** of all alignment records; **90.0%–91.5%** in five samples and **86.5%** in `SRR24376031`).
- The small remainder (~8.5%–13.5%) consisted mainly of reads mapping to repeated regions like ribosomal RNA copies (`MultiMapping`, 2.1%–6.0%), reads overlapping two neighboring genes (`Ambiguity`, 2.4%–3.3%), or reads landing between genes (`NoFeatures`, 2.0%–2.6%).
- Out of **1,784 cataloged genes**, **1,777 genes (99.6%)** were detected in at least one sample, and **1,755 genes (98.4%)** were active in all 6 samples!

**A quick peek at the most active genes in our count table:**  
Even before running formal statistics, the top-counted genes make complete biological sense for a thriving gut probiotic:
- `gap` (1.92M counts) and `eno` (554K) — core sugar-breakdown enzymes that power the cell.
- `tuf` (1.08M) — elongation factor Tu, essential for building proteins.
- `T285_RS08930` (854K) — a **mucin-binding protein** that helps *L. johnsonii* cling to the protective mucus lining of the human gut.
- `rpoC` (528K) and `rpoB` (528K) — the molecular machinery that copies DNA into RNA.
- `T285_RS01385` (479K) — L-lactate dehydrogenase, the enzyme that produces lactic acid (the signature trait of *Lactobacillus*).

---

## 5. Master Scorecard Across All 6 Samples

| Sample | Group | Raw Pairs | Clean Pairs (% Kept) | HISAT2 Alignment | Uniquely Mapped Pairs | Assigned to Genes | Assignment Rate* |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `SRR24376036` | Control 1 | 7,859,010 | 7,788,118 (99.10%) | 99.20% | 97.50% | 7,196,372 | 90.01% |
| `SRR24376035` | Control 2 | 6,995,853 | 6,890,820 (98.50%) | 99.01% | 97.23% | 6,357,956 | 90.03% |
| `SRR24376033` | Control 3 | 9,385,497 | 9,291,826 (99.00%) | 99.17% | 97.51% | 8,591,692 | 90.19% |
| `SRR24376032` | Bile 1 | 7,157,456 | 7,047,600 (98.47%) | 99.08% | 97.62% | 6,549,109 | 91.50% |
| `SRR24376034` | Bile 2 | 7,312,110 | 7,229,110 (98.86%) | 99.25% | 97.94% | 6,719,084 | 91.30% |
| `SRR24376031` | Bile 3 | 9,266,307 | 9,167,929 (98.94%) | 99.07% | 96.04% | 8,304,353 | 86.49% |
| **Total** | — | **47,976,233** | **47,415,403 (98.83%)** | **>99.0%** | **96.0%–97.9%** | **43,718,566** | **89.77%** |

*\*Assignment rate is calculated by `featureCounts` as Assigned fragments divided by total alignment records evaluated (including multi-mapping alignment records).*

---

## 6. Folder Guide: Where Everything Lives in `group-project/`

Over the course of the pipeline, we compressed **35 GB** of raw genetic text into a **132 KB** gene-count spreadsheet (a >260,000-fold reduction in file size!).

| Folder / File | Size on Disk | What It Contains (Plain English) |
| :--- | ---: | :--- |
| `srr-list.txt` | 4 KB | The 6 public dataset IDs assigned to Group 04 |
| `scripts/` | 24 KB | 6 step-by-step Bash scripts (`01` through `05`) automating download, QC, trimming, and counting |
| `fastq/` | 35 GB | Raw, uncompressed genetic sequencing files (12 files: forward & reverse for 6 samples) |
| `fastqc/` & `multiqc/` | 10.1 MB | Individual and combined "before-cleaning" quality report cards and plots |
| `trimmed/` | 6.2 GB | Cleaned, compressed sequencing files ready for mapping (paired + unpaired) |
| `fastqc-trimmed/` & `multiqc-trimmed/` | 9.8 MB | Individual and combined "after-cleaning" quality report cards and plots |
| `ref/` | 18 MB | Official *L. johnsonii* N6.2 DNA blueprint (`genomic.fna`), gene map (`genomic.gtf`), and HISAT2 search index |
| `align/` | 3.1 GB | Sorted and indexed map files (`*.sorted.bam`, `*.bai`) showing where every read landed on the genome |
| `logs/` | 48 KB | Audit logs from Trimmomatic (survival stats) and HISAT2 (alignment percentages) |
| `counts/` | 132 KB | **Final deliverable so far:** `group-04_featurecounts.tsv` (1,784 genes × 6 samples) and its summary log |

*(Heavy intermediate folders—`fastq/`, `trimmed/`, `ref/`, and `align/`—are kept locally and excluded from Git so the repository stays fast and lightweight, while all scripts, reports, logs, and the final count matrix are tracked.)*

---

## 7. What Comes Next?

Everything in `group-project/` has brought us to the **starting line of biological discovery**. Because we now have a verified, clean count matrix (`group-project/counts/group-04_featurecounts.tsv`), the upcoming downstream steps are:

1. **Differential Gene Expression (DGE) Analysis (e.g., `DESeq2` in R):** Statistically compare the 3 Control samples against the 3 Bile samples to account for differences in total sequencing depth (6.4M–8.6M assigned counts per sample) and identify which genes changed significantly under bile stress.
2. **Visualizing the Results:** Generate sample clustering plots (PCA / heatmaps) to confirm Control and Bile samples separate cleanly, plus volcano plots highlighting the biggest gene movers.
3. **Biological Interpretation & Pathway Enrichment:** Check whether our results reproduce the published findings of Beliakoff et al. (2024)—such as turning *up* cell-wall remodeling enzymes (`murV`, `sdp`, `pepD`) and fatty-acid uptake genes (`fakT`, `fakB1`, `fakB4`), while turning *down* bile salt transporters (`cbsT1`, `cbsT2`) and bile salt hydrolase (`bsh`).

---

## 8. Quick Plain-English Glossary

- **Adapter:** A short, artificial tag of DNA glued onto RNA fragments during lab preparation so the sequencing machine can hold onto them; trimmed away before mapping.
- **Alignment (Mapping):** Matching millions of short genetic snippets back to their exact location on the organism's complete reference genome.
- **BAM / BAI file:** A compact, computer-friendly file (`BAM`) storing all mapped reads and their exact chromosome coordinates, paired with a table-of-contents index (`BAI`) for fast lookup.
- **Extracellular Vesicles (EVs):** Tiny membrane-wrapped bubbles released by bacteria that carry proteins and signals to interact with host cells (like the human immune system).
- **FASTQ file:** A plain-text file from a sequencing machine containing millions of short genetic sequences along with a letter-by-letter accuracy score.
- **GC Content:** The percentage of `G` and `C` letters in a genetic sequence; acts as a species "fingerprint" to check for contamination.
- **GTF file:** A coordinate table acting like a book's table of contents, listing the exact start and end positions of every gene on the reference genome.
- **Paired-End Sequencing:** Reading 150 letters from *both* ends of each genetic fragment, which makes it much easier to place the fragment accurately on the genome.
- **Phred Score (`Q20`, `Q30`):** A logarithmic accuracy grade for each sequenced letter (`Q20` = 99% accurate; `Q30` = 99.9% accurate).
- **RNA-seq:** A technique that counts active RNA molecules in a cell to measure how strongly every gene is turned on or off under different conditions.
- **Strand-Specificity:** Tracking which of the two complementary DNA strands an RNA message was copied from, preventing opposite-strand genes from being miscounted.
