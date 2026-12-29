# Final Exam Workflow Guide — *E. coli* Ciprofloxacin Response (Galaxy GUI + AlphaFold 3 + PyMOL)

This is a step-by-step **GUI execution guide** for the **BT338IU Practical Bioinformatics Final Examination** ([final-exam-requirements.md](final-exam-requirements.md)), adapted from [lectures/lecture-06/workflow-guide.md](../lectures/lecture-06/workflow-guide.md) for **Water (control) vs. Ciprofloxacin (treatment)** — with all fixes from the [2026-12-25 Lecture 06 pipeline & parameters audit](../lectures/lecture-06/audits/2026-12-25_pipeline-and-parameters-audit.md) baked in and ready to **complete end-to-end (Steps 0 → 10) at home before the exam**.

Every SRR accession, GEO sample ID, read count, and gzipped file size below was **verified directly** against the ENA Portal API (`PRJNA910221`), and experimental/literature context was verified against the PMC XML of `PMC10100721` (`spectrum.00317-23`).

---

## 1. Exam Logistics, Design & Required Deliverables

- **Exam Date, Time & Venue:** **Wednesday, December 30, 2026, 13:00 ICT — Room A1.603** *(rescheduled from Saturday, December 26, 2026; open-book per Lecture 06 [slides.pdf](../lectures/lecture-06/slides.pdf) Slide 6)*
- **Exam-Day Readiness ([final-exam-requirements.md](final-exam-requirements.md)):** Bring your own **fully charged laptop**, arrive on time, and verify your **Galaxy** login beforehand.
- **Paper:** [PMC10100721 (`10.1128/spectrum.00317-23`)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10100721/pdf/spectrum.00317-23.pdf) — Bie *et al.* (2023), *E. coli* K-12 MG1655 exposed to 9 antibiotics
- **BioProject / GEO:** **`PRJNA910221`** / **`GSE220559`**
- **Comparison:** **Water (vehicle control)** vs. **Ciprofloxacin (CIP, treatment)**
  - **Solvent check (verified in PMC10100721 Materials & Methods):** Only erythromycin and chloramphenicol were dissolved in 100% ethanol; *all seven other antibiotics (including ciprofloxacin) were dissolved in sterile double-distilled water.* Water is the valid vehicle control.
  - **Mechanism & expected biology:** Ciprofloxacin is a fluoroquinolone that inhibits **DNA gyrase** (`gyrA`/`gyrB`) and **topoisomerase IV** (`parC`/`parE`), generating DNA double-strand breaks and stalling replication forks. According to `PMC10100721`, CIP triggers the **SOS DNA-damage response** (`GO:0009432`; *recA*, *lexA*, *sulA*, *dinB*, *umuC*, *umuD*), along with broad transcriptomic shifts (**Table 1 benchmark:** `1,177` up, `1,135` down, `2,312` total DEGs = `51.4%` of genome across `41,592,902` combined clean reads — expect close but non-identical counts from our `HISAT2`/`featureCounts`/`DESeq2` pipeline).
  - **Other pathways reported for CIP in `PMC10100721` (watch for these in your Top 10 / enrichment):**
    - *Upregulated:* SOS response (`GO:0009432`), ATP biosynthesis, dNTP biosynthesis, nucleobase transport (`GO:0015292`), glycine betaine uptake (osmotic stress), galactarate/glucarate and glycolate/glyoxylate metabolism, pilus (`GO:0009289`), biofilm/colanic acid (`GO:0042710`), flagellar filament & stator.
    - *Downregulated:* Respiratory complex I, quorum sensing (autoinducer-2 biosynthesis), ethanolamine metabolism, NTP precursor biosynthesis.
- **Reference Genome:** *E. coli* K-12 MG1655 — RefSeq **`GCF_000005845.2`** (`ASM584v2`, `NC_000913.3`)
- **Final Report Format:** **Microsoft Word (`.docx`) converted to PDF** before submission *(note workspace rule: apply `/humanize` to prose before rendering via `format-docx -m render -p hcmiu-sbt`, then export PDF)*.

### Complete At-Home Plan vs. Exam-Day Buffer

> **Instructor minimum vs. your plan:** [final-exam-requirements.md](final-exam-requirements.md) only requires finishing Steps **0 → 7** (through DEGs) beforehand. To avoid AlphaFold Server queues, APBS debugging, and PyMOL scrambling under time pressure, **complete the entire pipeline (Steps 0 → 10) at home before Wednesday, Dec 30, 13:00** so exam time goes strictly to answering the paper's specific questions and polishing the final Word → PDF submission.

| Phase | Target Timing | Complete Steps | Why |
| :--- | :--- | :--- | :--- |
| **At-Home Full Run** | **Before Wed Dec 30, 13:00** | **Steps 0 → 10** (upload → QC → trim → align → count → `DESeq2` → DEG table → target selection → AlphaFold 3 → PyMOL 3-view renders + draft report figures/tables) | Eliminates Galaxy *and* AlphaFold Server queue risk, verifies every screenshot and APBS render cleanly, and lets you draft Methods/Results ahead of time. |
| **Exam-Day Buffer** | **Wed Dec 30, 13:00+ (Room A1.603)** | Read exam prompt, answer all exam-specific questions, swap/add a protein *only* if the prompt asks for a specific gene you didn't model, run final prose/table checks, export Word → PDF | Calm, low-risk execution focused on biological interpretation rather than tool troubleshooting. |

### Your 6 Verified Samples (`PRJNA910221` — Water vs. Ciprofloxacin)

All 6 runs are **Illumina HiSeq 2500, `PAIRED`, 150 bp × 2** (**`5.76 GB` decimal / `5.37 GiB` binary** total gzipped).

| SRR Accession | GEO Sample | Condition | Replicate | Read Pairs | Total Bases | Gzipped Size (R1 + R2) |
| :--- | :--- | :--- | :---: | ---: | ---: | ---: |
| `SRR22578513` | `GSM6806892` | `water` (control) | Rep 3 | 7,416,478 | 2,224,943,400 | 443.6 + 453.5 MiB |
| `SRR22578514` | `GSM6806891` | `water` (control) | Rep 2 | 8,264,965 | 2,479,489,500 | 489.3 + 496.3 MiB |
| `SRR22578515` | `GSM6806890` | `water` (control) | Rep 1 | 7,026,050 | 2,107,815,000 | 423.9 + 461.5 MiB |
| `SRR22578533` | `GSM6806871` | `cip` (treatment) | Rep 3 | 6,285,574 | 1,885,672,200 | 394.8 + 410.8 MiB |
| `SRR22578534` | `GSM6806870` | `cip` (treatment) | Rep 2 | 7,648,023 | 2,294,406,900 | 485.0 + 507.8 MiB |
| `SRR22578536` | `GSM6806869` | `cip` (treatment) | Rep 1 | 7,186,509 | 2,155,952,700 | 450.2 + 477.2 MiB |

> **Important note:** The three **water controls (`SRR22578513–15`)** are identical to Lecture 06, while the three **ciprofloxacin runs (`SRR22578533`, `SRR22578534`, `SRR22578536`)** are **new** — do **not** assume or copy MMC numbers! Note that `SRR22578533` has `~6.29M` pairs (~15–24% shallower than the other samples), so inspect library depth and PCA (`PC2`) carefully after `DESeq2`.

### Core Deliverables (from Lecture 06 Slides 3–5 + `final-exam-requirements.md`)

1. Answer the research questions: *What is your case? What are you comparing? How does ciprofloxacin change gene expression in E. coli, and which cellular responses are associated with that change?*
2. Full RNA-seq pipeline in Galaxy (`FASTQ` → QC → trim → align → count → `DESeq2` → annotate → filter → plots) **with screenshots matching each exact caption**.
3. Report the **top 10 significantly upregulated** and **top 10 significantly downregulated** genes (rank by `padj`, note any low-count unshrunken `log2FC` inflation).
4. Check whether **DNA repair / SOS response genes** (*recA*, *lexA*, *sulA*, *dinB*, *umuC*, *umuD*) — and optionally CIP targets (*gyrA*, *gyrB*, *parC*, *parE*) — change significantly.
5. Pick **1 upregulated AND 1 downregulated `protein_coding` soluble gene** and predict both 3D structures with **AlphaFold 3** ([alphafoldserver.com](https://alphafoldserver.com/)).
6. Analyze both 3D structures (`pTM`, `pLDDT` mean/median/range/bands, `PAE`, folds/domains, functional sites, signal peptides/oligomerization caveats).
7. Visualize **at least one** (ideally both) in PyMOL with all three views:
   - **Secondary structure** (DSSP cartoon: helix / sheet / loop)
   - **Hydrophobicity** (molecular surface, Eisenberg 1984 scale)
   - **Electrostatic potential** (`pdb2pqr` + `apbs` surface in $k_BT/e$, physiological `0.15 M` salt)
8. Prepare report in **Microsoft Word (`.docx`)** and export to **PDF** *(double-check any extra/specific questions handed out during the exam)*.

---

## 2. Empirical Parameter Verification (Reuse Water Control + Re-Verify on CIP)

Because all 6 runs come from the same `PRJNA910221` study and `Illumina HiSeq 2500` library prep, the reference/strandedness checks run locally in Lecture 06 on **`SRR22578513`** (200,000 pairs) apply directly to your Galaxy setup — **still re-verify adapter content, GC, and per-tile quality on `SRR22578533/34/36` in Step 1 MultiQC.**

| Check | Tool / Method | Observed Result (`SRR22578513`, Lecture 06) | Optimal Galaxy Setting |
| :--- | :--- | :--- | :--- |
| **Library layout** | ENA API metadata | All 6 Water + CIP runs are `PAIRED`, 150 bp × 2 (`HiSeq 2500`) | **List of Dataset Pairs** (`Paired-end`) |
| **Adapter type** | `fastp --detect_adapter_for_pe` | TruSeq R1/R2 (`2.37%` reads had adapter bases trimmed; insert peak `226 bp`) | Trimmomatic **`TruSeq3 (additional seqs) (paired-ended, for MiSeq and HiSeq)`** (`TruSeq3-PE-2`) |
| **Raw read quality** | `fastp` pre-filter | R1: `98.38% ≥ Q20`, `95.10% ≥ Q30`; R2: `98.36% ≥ Q20`, `94.78% ≥ Q30` | Gentle trimming in **standard order**: `LEADING:3` → `TRAILING:3` → `SLIDINGWINDOW:4:15` → `MINLEN:36` |
| **Reference & splicing** | `HISAT2 --no-spliced-alignment` vs. `GCF_000005845.2` | `98.95%` overall alignment (`96.59%` unique concordant) on test slice | `GCF_000005845.2` `.fna` + `.gtf`; **Disable spliced alignment (`True`)** |
| **Strandedness** | `featureCounts -t gene -g gene_id -p --countReadPairs` | `-s 0`: `93.3%` assigned; `-s 1`: `2.6%`; **`-s 2`: `92.2%` (`97.3%` strand-specific)** | HISAT2: **`Reverse (RF)`**<br>featureCounts: **`Stranded (Reverse)` (`-s 2`)** |
| **GTF feature type** | `genomic.gtf` + `featureCounts` | `4,651` `gene` (`4,290` `protein_coding`, `145` `pseudogene`, `107` `ncRNA`, `86` `tRNA`, `22` `rRNA`, `1` `other` [`ssrA`]), `4,340` `CDS`, `216` `exon` | Feature type: **`gene`** (NOT `exon` or `CDS`) |
| **GTF attribute IDs** | `genomic.gtf` col 9 | `gene_id "b0001"; ... gene "thrL";` (`4,651/4,651` = `100%` have `gene` & `gene_biotype`) | featureCounts: **`gene_id`**<br>Annotate DESeq2: feature **`gene`**, ID **`gene_id`**, additional attribute **`gene`** *(join downstream by `gene_id`, NOT `gene`, because `insI2` duplicates across `b4708` and `b1404`!)* |

> **Shortcut for raw water-control QC:** `SRR22578513–15` are already known to have normal bacterial RNA-seq flags (high duplication, 5' hexamer bias, `ssrA`/`rnpB` overrepresentation, minor HiSeq R1 tile flag on `513`/`514`). Focus extra inspection on `SRR22578533–36` in your new MultiQC reports.

---

## 3. Galaxy GUI Pipeline (`usegalaxy.eu` — Complete at Home)

> [!IMPORTANT]
> **Screenshot checklist (capture all 7 sets cleanly at home before the exam):**
> 1. Completed green Galaxy History (`L06_Ecoli_CIP_vs_Water` — capture top-to-bottom strips)
> 2. **MultiQC #1 (raw, 12 distinct rows)** and **MultiQC #2 (post-Trimmomatic, 12 distinct rows)**
> 3. **Tool parameter screenshots** — verify every caption matches the *exact* UI controls visible in each image (in Lecture 06, 5/6 `HISAT2` subcaptions and `featureCounts` strand vs. PE subcaptions were swapped — see **Audit Fix #2** in Gotcha #10 below):
>    - `HISAT2`: strand (`Reverse (RF)`) is on the top screen; **`Disable spliced alignment: True`** + `minins`/`maxins` are lower down under Advanced → Spliced alignment options.
>    - `featureCounts`: strand (`Stranded (Reverse)`), GTF, **`gene`**, and **`gene_id`** are on the top screen; paired-end fragment options (`-p`, `-B`, `-C`) are on the next screen down.
> 4. **MultiQC #3 (`HISAT2` mapping)** and **MultiQC #4 (`featureCounts` assignment)**
> 5. **`DESeq2` diagnostic PDF** (PCA, sample distance heatmap, dispersion, MA, p-value histogram)
> 6. **Step 7 Galaxy outputs** (`Annotate DESeq2/DEXSeq`, `Filter1`/`Sort` Top 10 Up & Down previews, `Grep1` SOS + CIP-target table, Galaxy **`Volcano Plot`**, and optional **`Heatmap2`**)
> 7. **Steps 9–10 AlphaFold 3 UI/PAE + PyMOL 3-view & `pLDDT` figures** (complete at home before the exam!)

### Step 0 — Create History, Fetch Reads & Reference

1. Open [usegalaxy.eu](https://usegalaxy.eu/) and create a new history named **`L06_Ecoli_CIP_vs_Water`**.
2. **Download the 6 paired SRRs into Galaxy:**
   - Tool: **Faster Download and Extract Reads in FASTQ** (`fasterq-dump`)
   - **Select input type:** `List of SRA accession, one per line`
   - Paste these **exact 6 accessions** (Water + Ciprofloxacin):
     ```text
     SRR22578513
     SRR22578514
     SRR22578515
     SRR22578533
     SRR22578534
     SRR22578536
     ```
   - Confirm the output is a **Paired-end data** collection containing all **6 pairs (12 files)**.
3. **Fetch *E. coli* K-12 MG1655 reference (`GCF_000005845.2`):**
   - Tool: **NCBI Datasets Genomes** *(or upload local `lectures/lecture-06/data/ref/ncbi_dataset/data/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna` and `genomic.gtf` directly to save queue time!)*
   - Accession: **`GCF_000005845.2`** → download **`Genome sequence (FASTA)`** + **`GTF annotation`** (`genomic.gtf`, NOT `.gff`).
   - **If `NCBI Datasets Genomes` outputs 1-element collections:** run **Collapse Collection** (*into single dataset*) on both FASTA and GTF, decompress `fasta.gz` → `fasta` if needed, and verify you pick the **single element** via the **single-page dataset icon** in `HISAT2` / `featureCounts` (NOT the folder icon).

### Step 1 — Initial QC: `Flatten collection` → `FastQC` → `MultiQC`

1. **CRITICAL — Flatten *BEFORE* `FastQC` (prevents 12→2 row collapse in `MultiQC 1.35+galaxy8`):**
   - Tool: **Flatten collection** on the raw **Paired** collection from Step 0 (join identifiers using **`underscore ( _ )`**).
   - *Why:* Running `FastQC` on a paired collection writes generic `forward`/`reverse` into the internal `Filename` field of `fastqc_data.txt`, causing `MultiQC` to collapse all 12 files into 2 overwritten rows. Flattening first preserves unique names (`SRR22578513_forward` … `SRR22578536_reverse`) while leaving your original paired collection untouched for `Trimmomatic` and `HISAT2`.
2. Tool: **FastQC** on the **flattened 12-file list** (defaults).
3. Tool: **MultiQC** (`FastQC / Falco` → `Raw data` → `FastQC` **`RawData`** collection directly; title: `Final Exam — Raw Read QC (PRJNA910221, Water vs CIP)`).
   - **Sanity check:** Confirm **all 12 distinct rows** appear (`SRR22578513`–`15`, `SRR22578533`, `34`, `36` × R1/R2). Record `%GC`, `% Unique`, `adapter_content`, `per_tile_sequence_quality`, and `overrepresented_sequences`.

### Step 2 — Adapter & Quality Trimming: `Trimmomatic` (`0.42+galaxy1`)

- Tool: **Trimmomatic** *(record the exact tool version shown in your Galaxy UI — e.g., `0.42+galaxy1`!)*
- **Single-end or paired-end reads?:** `Paired-end (as collection)` → raw **Paired** collection from Step 0.
- **Perform initial ILLUMINACLIP step?:** **`Yes`**
  - **Adapter sequences:** **`TruSeq3 (additional seqs) (paired-ended, for MiSeq and HiSeq)`**
  - Defaults: `seed_mismatches = 2`, `palindrome_clip_threshold = 30`, `simple_clip_threshold = 10`, `min_adapter_len = 8`, `keep_both_reads = Yes`.
- **Trimmomatic Operations — IN THIS EXACT ORDER *(fixes Lecture 06 audit finding #3!)*:**
  1. **`LEADING`** — Minimum quality: **`3`** *(clip low-quality 5' bases FIRST)*
  2. **`TRAILING`** — Minimum quality: **`3`** *(clip low-quality 3' bases)*
  3. **`SLIDINGWINDOW`** — Window: **`4`**, Average quality: **`15`** *(then scan interior)*
  4. **`MINLEN`** — Minimum length: **`36`** *(drop reads shortened below 36 bp)*
  - *(Why order matters: placing `SLIDINGWINDOW` before `LEADING` lets a bad 5' tip fail the first 4-bp window and chop the whole read instead of trimming just the leading tip first.)*
- **Optional:** Toggle **Output trimmomatic log messages?** = `Yes` if you want Trimmomatic survival rates inside MultiQC.
- **Version reporting (Audit Fix #3):** Record the exact Galaxy tool version shown in the UI (e.g., **`0.42+galaxy1`**) in your Methods section.
- **Output to keep downstream:** **`paired`** collection *(ignore `unpaired`)*.

### Step 3 — Post-Trim QC: `Flatten collection` → `FastQC` → `MultiQC`

1. **Flatten collection** on `Trimmomatic` **`paired`** output (`underscore ( _ )`).
2. **FastQC** on the flattened 12-file list.
3. **MultiQC** (`FastQC / Falco` → `Raw data` → new `RawData` collection; title: `Final Exam — Trimmed Read QC (Water vs CIP)`).
   - **Sanity check:** All **12 rows** present, `adapter_content` = **`pass`** (< 0.1%), overall Phred scores high, `sequence_length_distribution` = `warn` (expected after trimming).

### Step 4 — Alignment: `HISAT2` (`2.2.3+galaxy1`) → `MultiQC`

1. Tool: **HISAT2**
   - **Source for the reference genome:** **`Use a genome from history`** → select single element from collapsed `GCF_000005845.2` FASTA (single-page dataset icon).
   - **Library:** **`Paired-end Dataset Collection`** → `Trimmomatic` **`paired`** collection.
   - **Specify strand information:** **`Reverse (RF)`**
   - **Summary Options:** check **`Output alignment summary in a more machine-friendly style (--new-summary)`** and **`Print alignment summary to a file`**.
   - **Advanced Options → Spliced alignment options → Specify spliced alignment options:**
     - **Disable spliced alignment:** **`True`** (`--no-spliced-alignment` — *bacteria have no introns!*)
     - Keep `minins = 0`, `maxins = 500`.
2. Tool: **MultiQC** (`HISAT2` → summary collection).
   - **Sanity check:** Expect **~98–99%+ overall alignment rate** across all 6 samples.

### Step 5 — Read Counting: `featureCounts` (`2.1.1+galaxy4`) → `MultiQC`

1. Tool: **featureCounts**
   - **Alignment file:** `HISAT2` BAM collection.
   - **Specify strand information:** **`Stranded (Reverse)`** (`-s 2`).
   - **Gene annotation file:** **`A GFF/GTF file in your history`** → collapsed `genomic.gtf`.
   - **GFF feature type filter:** **`gene`** *(4,651 rows; NOT `exon` [216] or `CDS` [misses `ssrA`/ncRNAs])*
   - **GFF gene identifier:** **`gene_id`**
   - **Does the input have read pairs?:** **`Yes, paired-end and count them as 1 single fragment.`**
   - **Only allow fragments with both reads aligned:** **`Yes`** (`-B`)
   - **Exclude chimeric fragments:** **`Yes`** (`-C`)
2. Tool: **MultiQC** (`featureCounts` → summary collection).
   - **Sanity check:** Expect **~90–94% Assigned** fragments and `4,651` gene rows per count file.

### Step 6 — Differential Expression: `DESeq2` (`2.11.40.8+galaxy8`)

#### Step 6a — Single-Pass Split of `featureCounts: Counts`

1. Paste/upload a 3-line CIP accession list (`srr-cip.txt`) via **Upload Data → Paste/Fetch data**:
   ```text
   SRR22578533
   SRR22578534
   SRR22578536
   ```
2. Run **Filter collection** on your `featureCounts: Counts` collection:
   - Identifiers file: `srr-cip.txt` → **`Remove if identifiers are absent`**.
   - **`filtered` output** = 3 **CIP** count files (`SRR22578533`, `34`, `36`).
   - **`discarded` output** = 3 **Water** count files (`SRR22578513`, `14`, `15`).

#### Step 6b — Run `DESeq2`

- Tool: **DESeq2** *(record exact Galaxy version)*
- **1: Factor name:** **`condition`**
  - **1: Factor level:** **`cip`** (treatment **FIRST** → positive $\log_2\text{FC}$ = **upregulated in ciprofloxacin**) → select **`filtered`** collection (`SRR22578533`, `34`, `36`).
  - **2: Factor level:** **`water`** (control **SECOND**) → select **`discarded`** collection (`SRR22578513`, `14`, `15`).
- **Files have header?:** **`Yes`**
- **Choice of Input data:** `Count data (e.g. from HTSeq-count, featureCounts or StringTie)`
- **Advanced options:**
  - Keep **`Log2 fold-change shrinkage after DESeq2`** = **`Do not apply lfcShrink`** (`none`) so all 7 columns (`gene_id`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`) are preserved.
  - Keep default `estimateSizeFactors` (`ratio`), `fit_type = parametric`, outlier filtering ON (`No` to turn off), independent filtering ON (`No` to turn off). Set **`Alpha value for MA-plot`** (`alpha_ma`) = **`0.05`** (instead of Galaxy's default `0.1`) so DESeq2's independent-filtering optimization aligns with your `padj < 0.05` DEG cutoff.
- **Output selector:** select **`Generate plots for visualizing the analysis results`** (`pdf`) **AND** **`Output normalised counts`**.
- **Diagnostic checks (remember Audit Fix #4!):**
  - Galaxy `DESeq2` uses **`rlog` transformation** for PCA and sample distances when **`n ≤ 30` samples** (`n = 6` here — do **NOT** call it VST!).
  - Check **PC1** separation (`water` vs. `cip`) and **PC2** (watch whether shallower `SRR22578533` drives PC2).
  - Check the **dispersion plot** (smooth decreasing curve) and **p-value histogram** (spike near 0 + flat tail `0.2–1.0`).
  - **Download as backup:** Save the **`DESeq2 plots`** PDF, **`DESeq2 result file`**, and **`Normalized counts`** table to your laptop at home for offline writing/Word insertion, while keeping all downstream Step 7 filtering, sorting, and plotting **inside Galaxy**.

### Step 7 — Annotate, Filter, Inspect & Plot DEGs (100% Galaxy GUI)

All post-`DESeq2` annotation, QC auditing, DEG filtering, Top 10 ranking, SOS/target lookup, and plotting are performed **entirely inside Galaxy** (no R or Python scripts).

#### Step 7a — Annotate `DESeq2` Results (`Annotate DESeq2/DEXSeq output tables`)

- Tool: **Annotate DESeq2/DEXSeq output tables**
- **Tabular output of DESeq2 or DEXSeq:** `DESeq2 result file` from Step 6b (7 columns, no header).
- **Input file has header line?:** **`No`**
- **Reference annotation in GTF format:** collapsed `genomic.gtf` (`GCF_000005845.2`).
- **Feature type to use:** **`gene`**
- **Attribute to use as ID:** **`gene_id`**
- **Additional attribute:** change default `gene_name` → **`gene`** *(verified: `4,651/4,651` = `100%` of *E. coli* K-12 MG1655 `gene` entries have a `gene` symbol in `genomic.gtf`; leaving `gene_name` makes Column 13 `NA` for every row!)*.
- **Output (`deseq2_annotated`, 13 columns, no header):** click the eye icon (`👁`) to confirm column positions before filtering:
  - `c1` = `gene_id` (`b####`), `c2` = `baseMean`, `c3` = `log2FC`, `c4` = `lfcSE`, `c5` = `stat`, `c6` = `pvalue`, `c7` = `padj`
  - `c8` = `chr`, `c9` = `start`, `c10` = `end`, `c11` = `strand`, `c12` = `feature`, `c13` = **`gene` (symbol)**

#### Step 7b — `NA` / Cook's-Outlier Audit & Tested-Gene Split (`Filter1`)

Run **Filter data on any column using simple expressions** (`Filter1`, **`Number of header lines to skip: 0`**) on `deseq2_annotated`. Galaxy prints the exact line count on each history dataset card — record all 3 `NA` categories for your Methods/Results:

| Dataset Name | `Filter1` Condition (`0` header lines) | What It Counts / Checks |
| :--- | :--- | :--- |
| **`deseq2_tested`** | `c7 != 'NA'` | All genes with a valid `padj` (**use this clean numeric dataset for Step 7c!**) |
| `na_all_zero` | `c3 == 'NA' and c6 == 'NA' and c7 == 'NA'` | Unexpressed / all-zero genes |
| `na_cooks_outliers` | `c3 != 'NA' and c6 == 'NA' and c7 == 'NA'` | **Cook's-distance outliers** — click `👁` to inspect which operons were dropped! |
| `na_indep_filtered` | `c6 != 'NA' and c7 == 'NA'` | Low-`baseMean` genes removed by independent filtering (`alpha = 0.05`) |

> **Why split `deseq2_tested` (`c7 != 'NA'`) first:** Filtering out `'NA'` rows before running numeric comparisons (`c7 < 0.05`) prevents string-vs-float comparison errors in Galaxy `Filter1`.

#### Step 7c — Filter Significant DEGs (`Filter1`)

Run **`Filter data on any column using simple expressions`** (`Filter1`, `0` header lines) on **`deseq2_tested`**:

1. **Upregulated DEGs (`padj < 0.05`, `log2FC > 1`, $\ge 2\times$):**
   `c7 < 0.05 and c3 > 1` → rename **`DEGs_up_2x`**
2. **Downregulated DEGs (`padj < 0.05`, `log2FC < -1`, $\ge 2\times$):**
   `c7 < 0.05 and c3 < -1` → rename **`DEGs_down_2x`**
3. *(Optional 4× stringency check, `|log2FC| > 2`):* `c7 < 0.05 and abs(c3) > 2` (or split `c3 > 2` / `c3 < -2`).
4. **Sanity check:** Read the exact Up and Down line counts from Galaxy's history cards and compare qualitatively with `PMC10100721` Table 1 (`1,177` up, `1,135` down, `2,312` total DEGs).

#### Step 7d — Top 10 Upregulated & Top 10 Downregulated Tables (`Sort` + `Select first`)

1. Tool: **Sort data in ascending or descending order** (`Sort1`, `0` header lines):
   - On **`DEGs_up_2x`**:
     - Key 1: **`Column 7` (`padj`)**, **Numerical sort**, **Ascending**
     - Key 2 *(Insert Column selection)*: **`Column 3` (`log2FC`)**, **Numerical sort**, **Descending** *(tie-breaks `padj = 0.0` underflow genes by largest fold-change instead of genomic `b####` order)*
   - On **`DEGs_down_2x`**:
     - Key 1: **`Column 7` (`padj`)**, **Numerical sort**, **Ascending**
     - Key 2 *(Insert Column selection)*: **`Column 3` (`log2FC`)**, **Numerical sort**, **Ascending** *(most negative `log2FC` first when `padj = 0.0`)*
2. Tool: **Select first lines from a dataset (`head`)** — extract the top **10** (or **20** to inspect candidate targets) from each sorted table.
3. **Manual sanity checks in Galaxy preview (`👁`):**
   - Check **`c2` (`baseMean`)**: flag any Top 10 hit with `baseMean < 20` (unshrunken `log2FC` inflation).
   - Confirm Top 10 / AlphaFold 3 candidates are `protein_coding` (not `ncRNA`/`tRNA`/`pseudogene`) via UniProt or `genomic.gtf`, and confirm `ssrA`/`rnpB` did not sit in Top 10.
   - **Join invariant:** Always track genes by **`c1` (`gene_id`, `b####`)**, never `c13` (`gene` symbol) alone, because `insI2` duplicates across `b4708` and `b1404`.

#### Step 7e — SOS Regulon & Ciprofloxacin Target Lookup (`Select lines that match an expression`)

Run **Select lines that match an expression** (`Grep1`, **`Matching`**) on **`deseq2_annotated`** using `gene_id` (`b####`) anchors so partial names or `insI2` duplicates never collide:

- **Canonical SOS regulon + key SOS hits** (`recA`, `lexA`, `sulA`, `dinB`, `umuC`, `umuD` + `recN`, `tisB`, `dinQ`, `yebG`):
  ```text
  ^(b2699|b4043|b0958|b0231|b1184|b1183|b2616|b4618|b4613|b1848)\s
  ```
- **Ciprofloxacin primary targets + topoisomerase I + ncRNA controls** (`gyrA`, `gyrB`, `parC`, `parE`, `topA` + `ssrA`, `rnpB`):
  ```text
  ^(b2231|b3699|b3019|b3030|b1274|b2621|b3123)\s
  ```
  *(Per `PMC10100721`, CIP induces DNA gyrase and represses topoisomerase I; `ssrA` and `rnpB` confirm abundant non-coding RNAs remained stable background rather than driving DEGs.)*

#### Step 7f — Galaxy RNA-seq Plots (`Volcano Plot` & Optional `Heatmap2`)

- **Already done in Step 6b (`DESeq2 plots` PDF):** PCA (`rlog`), sample-to-sample distance heatmap, dispersion plot, MA plot, and p-value histogram.
- **Tool: `Volcano Plot`**
  - **Specify an input file:** **`deseq2_annotated`** (13 cols, no header)
  - **File has header?:** **`No`**
  - **FDR (adjusted P value):** **`Column: 7`** (`padj`)
  - **P value (raw):** **`Column: 6`** (`pvalue`)
  - **Log Fold Change:** **`Column: 3`** (`log2FC`)
  - **Labels:** **`Column: 13`** (`gene` symbol — verified `100%` populated in *E. coli* K-12 MG1655)
  - **Significance threshold:** **`0.05`**
  - **LogFC threshold to colour:** **`1.0`** *(or **`2.0`** if the exam prompt asks for 4-fold)*
  - **Points to label:** **`Significant`** → **Only label top most significant:** **`10`** *(or **`15`**; optionally upload a small list of SOS gene symbols under `Input from file` to label SOS genes specifically)*
  - **Plot Options:** Title `E. coli K-12: Ciprofloxacin vs. Water`, X-axis `log2(Fold Change)`, Y-axis `-log10(P-value)`, Up/Down/NotSig labels (`Upregulated in CIP`, `Downregulated in CIP`, `Not Significant`), **Label boxes:** **`Yes`**.
- **Optional — Tool: `Heatmap2`** *(only if you want a gene-level Top-30 expression heatmap in addition to `DESeq2`'s sample-distance heatmap)*:
  1. **Concatenate datasets tail-to-head:** Top 15 Up (`head` on sorted `DEGs_up_2x`) + Top 15 Down (`head` on sorted `DEGs_down_2x`).
  2. **Join two Datasets side by side on a specified field:** join Top-30 table (`c1` = `gene_id`) with Step 6b **`Normalized counts`** (`c1` = `gene_id`).
  3. **Cut columns from a table:** keep **`c13`** (`gene` symbol) + the 6 sample count columns (`c15,c16,c17,c18,c19,c20` — verify with `👁`).
  4. **`Heatmap2`:** Data transformation = **`Log2(value+1)`**, Enable data clustering = **`Yes`**, Scale data by row = **`Z-score`** (`row`).

---

## 4. Target Selection, AlphaFold 3 & PyMOL (Complete at Home)

### Step 8 — Choose 1 Upregulated + 1 Downregulated Target (After Checking CIP DEGs)

Pick **compact, soluble, well-expressed (`baseMean > 100`), `protein_coding`** enzymes/binding proteins — **avoid**:
- Low-count unshrunken `log2FC` artifacts (`baseMean < 20`)
- Integral inner-membrane transporters (e.g., `cysW`, `cysU`, `yhiM`, `ybaT`) — poor fit for aqueous APBS
- Tiny peptides (`< 50` aa, e.g., `ydgU` = `27` aa) or mostly disordered proteins (`asr` = `102` aa)
- Very large multi-domain complexes (`> 800–1,000` aa) that slow down AF3/APBS

**Fetch canonical *E. coli* K-12 sequences from [UniProt](https://www.uniprot.org/) (`organism_id:83333 AND reviewed:true`):**
- Check the **Features** tab on UniProt for any **N-terminal signal peptide** (e.g., periplasmic proteins) and **oligomeric state / cofactors** — explicitly state whether you modeled the full-length precursor or mature chain, and note any monomer assumption.
- *(If `recA` `P0A7G6` is strongly upregulated again under CIP, it is an excellent soluble SOS target; verify against your actual CIP DEG table before locking it in!)*
- **Contingency:** Keep AlphaFold Server logged in with daily quota checked in case the exam prompt asks for a *specific* protein you didn't pre-model.

### Step 9 — AlphaFold 3 Server (`alphafoldserver.com`)

1. Submit both canonical FASTA sequences as single-chain monomers (unless an exam prompt specifies otherwise).
2. Download each `.zip` archive and extract **`model_0.cif`**, **`summary_confidences_0.json`**, and **`full_data_0.json`**.
3. Save **UI screenshots** showing both the 3D colored ribbon and the **PAE plot**.
4. Record and verify directly from the downloaded files:
   - `pTM` (`> 0.7` reliable fold, `> 0.8` high confidence), `ranking_score`, `fraction_disordered`, `has_clash`, random `seed` (`job_request.json`)
   - C$\alpha$ `pLDDT`: mean, **median** *(consistent rounding across tables/prose)*, min–max, counts & % in `> 90`, `70–90`, `50–70`, `≤ 50`
   - Exact residue ranges with `pLDDT < 70` (separate any true **signal peptide cleavage site**, e.g. `1–25`, from the `< 70` `pLDDT` span)
   - `PAE` mean & max (Å)

### Step 10 — PyMOL 3-View Analysis *(Use Premade Presets + Audit Fixes!)*

Launch PyMOL with your premade [pymol_presets.py](pymol_presets.py) kit (quick reference: [pymol-presets_cheatsheet.md](pymol-presets_cheatsheet.md)) so all matte white screenshot defaults, `color_h.py`, `InterfaceResidues.py`, and audit fixes load automatically:

```bash
QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol -r final-exam/pymol_presets.py path/to/model_0.cif
```

**Fast workflow inside PyMOL (locks one camera view across all panels):**
```text
# 1) Orient the loaded model_0 nicely in the GUI, inspect pLDDT, and export Views A & B:
p_plddt                                        # F3: AF3 bands + prints mean/median/range/% & <=70 spans
p_3views , final-exam/fig_my_prot              # Uses loaded object (model_0), locks view, saves _secondary & _hydrophobic

# 2) Run PDB2PQR + APBS (0.15 M NaCl, auto-bumps dime <= 0.50 A, disables model_0, loads protonated .pqr + .dx):
p_apbs my_prot, path/to/model_0.cif

# 3) Restore exact locked view, toggle built-in colorbar if desired (no disk reload), and shoot View C:
p_apply
p_esp my_prot, , 5, 1                          # +/-5 kBT/e with built-in colorbar (omit if composing vector panels)
p_shot final-exam/fig_my_prot_electrostatic.png
```

*(Insert the 3 exported PNGs directly into Word side-by-side with clear panel labels A/B/C and scale/colorbar notes — no Python figure-composition script needed!)*

**What the presets enforce automatically (all Lecture 06 Audit Fixes baked in):**
1. **View A — Secondary structure (`p_ss` / `F1`):** `cartoon`, colored by DSSP (`ss h` / `ss s` / `ss l+''`) using a colorblind-safe Okabe-Ito palette (blue helix, amber sheet, gray loop).
2. **View B — Hydrophobicity (`p_hphob` / `F2`):** **`molecular (solvent-excluded) surface`** (`surface_solvent = 0` — do **NOT** call it solvent-accessible surface!), colored with the **Eisenberg (1984)** scale (`color_h.py` rank-ordered palette, *or* `p_hphob , cont` for continuous teal–cream–ochre).
3. **View C — Electrostatic potential (`p_apbs` + `p_esp`):**
   - Runs `pdb2pqr --ff=PARSE --with-ph=7.4` (protonates the model!).
   - **CRITICAL Audit Fix #1 — Injects physiological salt (`0.15 M`)** into the APBS `.in` file (do **NOT** rely on bare `pdb2pqr --apbs-input`, which leaves `0 M` salt!).
   - **Auto-enforces fine-grid spacing `≤ 0.50 Å`** by bumping `dime` to the next valid APBS multigrid size (`32k + 1`, e.g., `161 → 193 → 225`) before running APBS, and clears stale `.dx` files so re-runs always load the fresh grid.
   - **CRITICAL Audit Fix #1 — Disables other loaded objects (preventing CIF/PQR surface overlay), loads the protonated `.pqr` file (NOT the unprotonated `.pdb`!),** and sets **`surface_ramp_above_mode = 1`** (`p_esp` warns loudly if `H atoms == 0`).
   - Uses a **fixed symmetric color scale** (`[-5, 0, +5]` or `[-10, 0, +10]` $k_BT/e$, red = negative, white = neutral, blue = positive). Report exact `pH`, `ion conc`, `pdie`, `sdie`, `temp`, and `kBT/e` range in Methods and captions.

---

## 5. Exam-Day Workflow (Buffer Only)

Assuming **Steps 0 → 10** are done before Wednesday, Dec 30, 13:00 (Room A1.603), your exam-day checklist is just:
1. **Read the exam handout end-to-end** — flag any specific genes, comparisons, pathways, or questions not already covered.
2. **Check pre-modeled targets** — if the prompt specifies different protein(s), run Steps **8 → 10** using [pymol_presets.py](pymol_presets.py) (keep Galaxy + AlphaFold Server logged in).
3. **Draft / finalize answers** using your verified DEG tables, Cook's-outlier breakdown, SOS + `gyr`/`par`/`topA` checks, AF3 stats (`p_plddt` console output), and 3-view PyMOL PNGs.
4. **Polish & export:** Apply `/humanize` to prose → render `.docx` via `format-docx -m render -p hcmiu-sbt` → export PDF → visually check every page, table width, caption, and figure before submitting!

---

## 6. Final Exam Gotchas Checklist

1. **Wrong solvent control:** Always use **Water** (`SRR22578513–15`), NOT Ethanol (`SRR22578510–12`), for Ciprofloxacin.
2. **Wrong SRR IDs:** Double-check CIP is **`SRR22578533`, `SRR22578534`, `SRR22578536`** — do NOT accidentally leave MMC (`SRR22578521–23`) in your list, and do NOT type contiguous `533–535` (**`SRR22578535`** / `GSM6806888` is **tetracycline replicate 2**!).
3. **Flattening *after* FastQC:** Always run **Flatten collection** on the paired FASTQs *before* `FastQC` so `MultiQC 1.35+galaxy8` keeps all 12 rows.
4. **Inverted Trimmomatic order:** Use **`LEADING:3` → `TRAILING:3` → `SLIDINGWINDOW:4:15` → `MINLEN:36`** (and record exact Galaxy version `0.42+galaxy1`).
5. **`HISAT2` splicing ON or wrong strand:** Set **`Reverse (RF)`** and **`Disable spliced alignment = True`**.
6. **`featureCounts` wrong feature type or strand:** Use **`-t gene`**, **`-g gene_id`**, **`Stranded (Reverse)` (`-s 2`)**, PE fragments, `-B`, `-C`.
7. **Inverted `DESeq2` contrast:** Put **`cip` FIRST** and **`water` SECOND** so positive $\log_2\text{FC}$ = **upregulated in ciprofloxacin**.
8. **Calling Galaxy PCA "VST" or hiding Cook's outliers:** With `n = 6`, Galaxy `DESeq2` uses **`rlog`**. Always break down `NA` `padj` into *all-zero*, *Cook's-distance outlier*, and *independent filtering* (Step 7b `Filter1`).
9. **Annotate DESeq2 `gene_name` vs. `gene` & `Filter1` `'NA'` trap:** Always change `Additional attribute` from `gene_name` to **`gene`** in `Annotate DESeq2/DEXSeq` (otherwise `c13` is `NA` on RefSeq bacterial GTFs), and filter `c7 != 'NA'` into `deseq2_tested` *before* running numeric filters (`c7 < 0.05`).
10. **APBS electrostatic distortion:** Load **`.pqr`**, set **`surface_ramp_above_mode = 1`**, include **`0.15 M` salt**, and keep fine-grid spacing **`≤ 0.50 Å`**.
11. **Screenshot-to-caption mismatch:** Verify every Galaxy screenshot shows the exact parameter named in its caption (especially `HISAT2` splicing toggle vs. `featureCounts` strand vs. `featureCounts` PE options).
12. **Exam deliverable format:** Save as **Microsoft Word (`.docx`)** and convert to **PDF** *(apply `/humanize` before `format-docx -m render -p hcmiu-sbt`)*. Check every table width after exporting to PDF so no columns collide or wrap mid-word!
