# Final Exam Workflow Guide — *E. coli* Ciprofloxacin Response (Galaxy GUI + AlphaFold 3 + PyMOL)

This is a step-by-step GUI guide for the **BT338IU Practical Bioinformatics Final Examination** ([final-exam-requirements.md](final-exam-requirements.md)), adapted from [lectures/lecture-06/workflow-guide.md](../lectures/lecture-06/workflow-guide.md) for **Water (control) vs. Ciprofloxacin (treatment)**. It incorporates fixes from the [2026-12-25 Lecture 06 pipeline & parameters audit](../lectures/lecture-06/audits/2026-12-25_pipeline-and-parameters-audit.md) so Steps 0–10 can be completed before the exam.

Every SRR accession, GEO sample ID, read count, and gzipped file size below was verified against the ENA Portal API (`PRJNA910221`), and experimental context was verified against the PMC XML of `PMC10100721` (`spectrum.00317-23`).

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

> **Instructor minimum vs. at-home target:** [final-exam-requirements.md](final-exam-requirements.md) only requires finishing Steps 0–7 (through DEGs) before the exam. Finishing Steps 0–10 ahead of time avoids AlphaFold Server queues, APBS debugging, and PyMOL troubleshooting during the exam window.

| Phase | Target Timing | Complete Steps | Purpose |
| :--- | :--- | :--- | :--- |
| **At-Home Full Run** | Before Wed Dec 30, 13:00 | Steps 0–10 (upload, QC, trim, align, count, `DESeq2`, DEG table, target selection, AlphaFold 3, PyMOL 3-view renders, draft figures/tables) | Avoids Galaxy and AlphaFold Server queues; lets Methods and Results be drafted ahead of time. |
| **Exam-Day Buffer** | Wed Dec 30, 13:00+ (Room A1.603) | Read exam prompt, answer exam-specific questions, swap or add a protein if prompted, verify prose/tables, export Word to PDF | Keeps exam time focused on biological interpretation and final formatting. |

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

> **Important note:** The three water controls (`SRR22578513–15`) are identical to Lecture 06, while the three ciprofloxacin runs (`SRR22578533`, `SRR22578534`, `SRR22578536`) are new. Do not reuse MMC numbers from Lecture 06. Because `SRR22578533` has `~6.29M` pairs (~15–24% shallower than the other samples), inspect library depth and PCA (`PC2`) after `DESeq2`.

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

> [!TIP]
> **Server Choice:** Use **[usegalaxy.eu](https://usegalaxy.eu/)** as primary (**250 GB** quota, broadest tool catalog, matches all tool versions in this guide — fastest queues in the morning ICT before EU peak hours). Keep a logged-in backup on **[usegalaxy.org](https://usegalaxy.org/)** (**250 GB**; quietest queues during the **13:00 ICT** exam window). **[usegalaxy.org.au](https://usegalaxy.org.au/)** has lower latency from Vietnam but caps non-AU accounts at **100 GB** (purge deleted/unpaired intermediates if used; 1-year retention). If switching mirrors, re-verify exact tool version strings in the UI.

> [!IMPORTANT]
> **Screenshot checklist (capture all 7 sets cleanly at home before the exam):**
> 1. Completed green Galaxy History (`L06_Ecoli_CIP_vs_Water` — capture top-to-bottom strips)
> 2. **MultiQC #1 (raw, 12 distinct rows)** and **MultiQC #2 (post-Trimmomatic, 12 distinct rows)**
> 3. **Tool parameter screenshots** — verify every caption matches the *exact* UI controls visible in each image (in Lecture 06, 5/6 `HISAT2` subcaptions and `featureCounts` strand vs. PE subcaptions were swapped — see **Audit Fix #2** in Gotcha #10 below):
>    - `HISAT2`: strand (`Reverse (RF)`) is on the top screen; **`Disable spliced alignment: True`** + `minins`/`maxins` are lower down under Advanced → Spliced alignment options.
>    - `featureCounts`: strand (`Stranded (Reverse)`), GTF, **`gene`**, and **`gene_id`** are on the top screen; paired-end fragment options (`-p`, `-B`, `-C`) are on the next screen down.
> 4. **MultiQC #3 (`HISAT2` mapping)** and **MultiQC #4 (`featureCounts` assignment)**
> 5. **`DESeq2` diagnostic PDF** (PCA, sample distance heatmap, dispersion, MA, p-value histogram)
> 6. **Step 7 Galaxy outputs** (`Annotate DESeq2/DEXSeq`, `Filter1` Up/Down counts, `Sort` Top 10 Up & Down previews, and Galaxy **`Volcano Plot`**)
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
   - Accession: **`GCF_000005845.2`** → download **`Genome sequence (FASTA)`** + **`GTF annotation`** (`genomic.gtf`, not `.gff`: GTF uses flat `key "value"` attributes matching `featureCounts` and `Annotate DESeq2/DEXSeq` defaults without GFF3 hierarchy/ID-parsing mismatches).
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
  - Defaults: `seed_mismatches = 2` (tolerates up to 2 sequencing errors in the 16-bp adapter seed), `palindrome_clip_threshold = 30` and `simple_clip_threshold = 10` (score cutoffs to cut read-through adapters in paired vs. single-end mode without false clips), `min_adapter_len = 8` (minimum overlap length for palindrome clipping), `keep_both_reads = Yes` (retains R2 even when R1 read through an adapter, preserving pair sync for `HISAT2`).
- **Trimmomatic Operations — IN THIS EXACT ORDER *(fixes Lecture 06 audit finding #3!)*:**
  1. **`LEADING`** — Minimum quality: **`3`** *(clips near-unreadable Phred 0–2 5' bases first without stripping usable Q10–Q19 reads)*
  2. **`TRAILING`** — Minimum quality: **`3`** *(clips near-unreadable Phred 0–2 3' bases)*
  3. **`SLIDINGWINDOW`** — Window: **`4`**, Average quality: **`15`** *(cuts once a 4-bp window drops below ~97% base accuracy, Q15; gentle enough for reads that are already >94% Q30)*
  4. **`MINLEN`** — Minimum length: **`36`** *(drops short fragments likely to map ambiguously to multiple genomic loci)*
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
   - **Summary Options:** check **`Output alignment summary in a more machine-friendly style (--new-summary)`** and **`Print alignment summary to a file`** *(writes the structured mapping log that `MultiQC` parses into alignment rate plots)*.
   - **Advanced Options → Spliced alignment options → Specify spliced alignment options:**
     - **Disable spliced alignment:** **`True`** (`--no-spliced-alignment` — *bacteria have no introns!*)
     - Keep `minins = 0`, `maxins = 500` *(bounds concordant paired-end insert size; the measured insert peak on `SRR22578513` is `226 bp`, so `0–500 bp` keeps real fragments while blocking spurious distant pairs)*.
2. Tool: **MultiQC** (`HISAT2` → summary collection).
   - **Sanity check:** Expect **~98–99%+ overall alignment rate** across all 6 samples.

### Step 5 — Read Counting: `featureCounts` (`2.1.1+galaxy4`) → `MultiQC`

1. Tool: **featureCounts**
   - **Alignment file:** `HISAT2` BAM collection.
   - **Specify strand information:** **`Stranded (Reverse)`** (`-s 2`).
   - **Gene annotation file:** **`A GFF/GTF file in your history`** → collapsed `genomic.gtf`.
   - **GFF feature type filter:** **`gene`** *(4,651 rows; NOT `exon` [216] or `CDS` [misses `ssrA`/ncRNAs])*
   - **GFF gene identifier:** **`gene_id`**
   - **Does the input have read pairs?:** **`Yes, paired-end and count them as 1 single fragment.`** *(`-p --countReadPairs`: counts each cDNA molecule once instead of double-counting R1 and R2 as independent observations in `DESeq2`)*
   - **Only allow fragments with both reads aligned:** **`Yes`** (`-B`, *drops half-mapped singleton pairs with weaker placement confidence*)
   - **Exclude chimeric fragments:** **`Yes`** (`-C`, *drops pairs whose mates map far apart or on incompatible strands*)
2. Tool: **MultiQC** (`featureCounts` → summary collection).
   - **Sanity check:** Expect **~90–94% Assigned** fragments and `4,651` gene rows per count file.

### Step 6 — Differential Expression: `DESeq2` (`2.11.40.8+galaxy7`)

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
  - Keep **`Log2 fold-change shrinkage after DESeq2`** = **`Do not apply lfcShrink`** (`none`) so all 7 columns (`gene_id`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`) are preserved (screen low-count genes by `baseMean` since unshrunken `log2FC` can inflate at low counts).
  - Keep default `estimateSizeFactors` (`ratio` — median-of-ratios corrects both sequencing depth and RNA composition bias), `fit_type = parametric` (models the standard inverse mean–variance dispersion curve), outlier filtering ON (`No` to turn off — Cook's distance prevents a single aberrant replicate from driving false positives), and independent filtering ON (`No` to turn off — removes very low-count genes before BH adjustment to preserve power). Set **`Alpha value for MA-plot`** (`alpha_ma`) = **`0.05`** (instead of Galaxy's default `0.1`) so `DESeq2`'s independent-filtering optimization matches the `padj < 0.05` DEG cutoff.
- **Output selector:** select **`Generate plots for visualizing the analysis results`** (`pdf`) **AND** **`Output normalised counts`**.
- **Diagnostic checks (verified in `results/deseq2/deseq2_plots.pdf` & `deseq2_annotated.tsv`):**
  - Galaxy `DESeq2` uses **`rlog` transformation** for PCA and sample distances when **`n ≤ 30` samples** (`n = 6` here — do **NOT** call it VST!).
  - **PCA (`rlog`):** **PC1 (`88%` variance)** cleanly separates `water` vs. `cip`; **PC2 (`8%` variance)** reflects within-control variance driven by `water` Rep 2 (`SRR22578514`), confirming that shallower `cip` Rep 3 (`SRR22578533`) clusters tightly with `SRR22578534`/`36` and did not distort the `cip` group.
  - **Dispersion & p-value diagnostics:** Smooth decreasing parametric fit and sharp p-value spike near `0` with a flat uniform null tail (`0.2–1.0`).
  - **`NA` `padj` breakdown (`52` of `4,651` genes; `4,599` tested):** `48` all-zero genes, **`4` Cook's-distance outliers** (`prpB` `b0331`, `prpC` `b0333`, `prpD` `b0334`, `prpE` `b0335`; `baseMean = 1,259–6,363`, `log2FC = −5.61 to −7.91`, visible as the 4 gray high-mean points on the MA plot), and `0` independently filtered.
  - **Download:** Save the **`DESeq2 plots`** PDF and **`DESeq2 result file`** to your laptop for your report, then finish Step 7 inside Galaxy using only the 4 standard tools from the lecture slides and Lab Report 1.

### Step 7 — Annotate, Filter, Sort & Plot DEGs (Galaxy-Only, Minimal 4 Tools)

Only **4 standard Galaxy tools** from the lecture slides and Lab Report 1 are needed after `DESeq2` (`Annotate DESeq2/DEXSeq`, `Filter1`, `Sort`, and `Volcano Plot` — no R/Python scripts and no extra `Grep`/`Heatmap2` chains).

#### Step 7a — Annotate (`Annotate DESeq2/DEXSeq output tables`, `1.1.0+galaxy1`)

- **Tabular output of DESeq2/edgeR/limma/DEXSeq:** `DESeq2 result file` from Step 6b (`4,651` lines, `7` columns, no header).
- **Input file type:** `DESeq2/edgeR/limma` (Galaxy `DESeq2` writes no header row; choosing a headered mode drops the top-ranked gene row as a fake header).
- **Reference annotation in GFF/GTF format:** collapsed `genomic.gtf` (`GCF_000005845.2`).
- **Advanced options:**
  - **GFF feature type:** `gene`
  - **GFF feature identifier:** `gene_id`
  - **GFF attributes to include:** change default `gene_name` → **`gene_biotype, gene`** (verified: `4,651/4,651` = `100%` of *E. coli* K-12 MG1655 `gene` entries have both attributes; leaving `gene_name` leaves `c13` as `NA`).
- **Output (`deseq2_annotated`, `4,651` lines, `13` columns, no header):**
  `c1` = `gene_id`, `c2` = `baseMean`, `c3` = `log2FC`, `c4` = `lfcSE`, `c5` = `stat`, `c6` = `pvalue`, `c7` = `padj`, `c8`–`c11` = `chr/start/end/strand`, `c12` = `gene_biotype` (`protein_coding`, `tRNA`, `ncRNA`, etc.), `c13` = `gene` symbol.

#### Step 7b — Filter Significant DEGs (`Filter data on any column using simple expressions`, `Filter1`)

Set **`Number of header lines to skip: 0`** on every run:

1. On `deseq2_annotated`, remove `NA` rows first so numeric comparisons do not fail:
   - Expression: **`c7 != 'NA'`** → rename output **`deseq2_tested`**
2. On `deseq2_tested`, split upregulated and downregulated DEGs (`padj < 0.05`, `|log2FC| > 1`, at least 2-fold change — controls false discovery rate at 5% while excluding small, statistically significant shifts below 2×):
   - Upregulated: **`c7 < 0.05 and c3 > 1`** → rename output **`DEGs_up`**
   - Downregulated: **`c7 < 0.05 and c3 < -1`** → rename output **`DEGs_down`**
3. **Count DEGs from the Galaxy History panel:**
   - Click each green card (`DEGs_up` and `DEGs_down`) to expand it and read the line count shown under the title.
   - Because there is no header row, 1 line equals 1 gene: `DEGs_up` lines = upregulated count, `DEGs_down` lines = downregulated count, and their sum = total DEGs.
4. **Compare qualitatively with `PMC10100721` Table 1 (`1,177` up, `1,135` down, `2,312` total):**
   - Write 1–2 sentences noting whether the counts fall in a similar range and show a similar up/down balance. Exact numbers will differ because the paper used a different tool chain and preprocessing than `HISAT2` / `featureCounts` / `DESeq2`.

#### Step 7c — Rank Top 10 Up & Top 10 Down (`Sort`)

Run **`Sort data in ascending or descending order`** (`Galaxy Version 9.12+galaxy0`) twice. On both runs, set **`Number of header lines`**: **`0`** and leave `considering its characters from`, `to and including`, `ignoring case` (`No`), `ignoring leading blanks` (`No`), and `Output unique values` (`No`) at their defaults (numeric columns need no text trimming or case folding, and keeping `Output unique values = No` prevents dropping genes that share a tied `padj` or `log2FC`).

- **On `Sort Query`: `DEGs_up`**
  - `1: Column selections`
    - Sort on column: `Column: 7` (`padj`)
    - In: `Ascending order`
    - Using sort flavor: `General numeric sort ( scientific notation -g)`
  - Click `+ Insert Column selections` → `2: Column selections`
    - Sort on column: `Column: 3` (`log2FC`)
    - In: `Descending order` (breaks `padj = 0.0` ties by largest positive fold change)
    - Using sort flavor: `General numeric sort ( scientific notation -g)`

- **On `Sort Query`: `DEGs_down`**
  - `1: Column selections`
    - Sort on column: `Column: 7` (`padj`)
    - In: `Ascending order`
    - Using sort flavor: `General numeric sort ( scientific notation -g)`
  - Click `+ Insert Column selections` → `2: Column selections`
    - Sort on column: `Column: 3` (`log2FC`)
    - In: `Ascending order` (breaks ties by most negative fold change)
    - Using sort flavor: `General numeric sort ( scientific notation -g)`

Do not keep the default `Fast numeric sort (-n)`: it ignores scientific notation (for example, `5.99e-219`), which scrambles `padj` ranking.

Click the **eye icon** on each sorted dataset to inspect the first 10 rows. Record `c13` (`gene`), `c1` (`gene_id`), `c2` (`baseMean`), `c3` (`log2FC`), and `c7` (`padj`). Flag any gene with `baseMean < 20` (unshrunken `log2FC` can be inflated at low counts), and confirm `c12` is `protein_coding` before picking AlphaFold 3 candidates.

#### Step 7d — Volcano Plot & SOS / CIP-Target Lookup

- **Already in Step 6b (`DESeq2 plots` PDF):** PCA (`rlog`), sample-to-sample distance heatmap, dispersion plot, MA plot, and p-value histogram.
- **Galaxy `Volcano Plot` tool** on `deseq2_annotated` (Header = `No`):
  - FDR: `Column: 7` (`padj`)
  - P value: `Column: 6` (`pvalue`)
  - LogFC: `Column: 3` (`log2FC`)
  - Labels: `Column: 13` (`gene` symbol)
  - Significance threshold: `0.05`
  - LogFC threshold to colour: `1.0` (or `2.0` if the exam asks for 4-fold)
  - Points to label: `Significant` → Top `10` (or `15`)
  - Label boxes: `Yes`
  - Title: `E. coli K-12: Ciprofloxacin vs. Water`
- **SOS & CIP-target lookup (Excel / LibreOffice Calc):** Download `deseq2_annotated` (tab-separated) and search (`Ctrl+F`) by `gene_id` (`c1`) to record `log2FC` (`c3`) and `padj` (`c7`):
  - **SOS regulon:** `recA` (`b2699`), `lexA` (`b4043`), `sulA` (`b0958`), `dinB` (`b0231`), `umuC` (`b1184`), `umuD` (`b1183`)
  - **CIP targets & background check:** `gyrA` (`b2231`), `gyrB` (`b3699`), `parC` (`b3019`), `parE` (`b3030`), `topA` (`b1274`), plus `ssrA` (`b2621`) / `rnpB` (`b3123`)
  - **Optional `NA` breakdown:** Filter `c7 == NA` in Excel/Calc to separate all-zero genes (`baseMean == 0`), Cook's-distance outliers (`c3 != NA`, `c6 == NA`), and independently filtered genes (`c6 != NA`, `c7 == NA`). Always track genes by `c1` (`gene_id`), because `insI2` duplicates on `b4708` and `b1404`.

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
- **Contingency:** Keep AlphaFold Server logged in with daily quota checked in case the exam prompt asks for a *specific* protein you didn't pre-model.

#### Selected Targets (Locked from DESeq2 Output)

| Direction | Gene (`gene_id`) | UniProt | Length | Rank (All / `protein_coding`) | `baseMean` | $\log_2\text{FC}$ | `padj` | Location / Oligomer |
| :--- | :--- | :--- | :---: | :---: | ---: | ---: | :---: | :--- |
| **Upregulated** | `marA` (`b1531`) | `P0ACH5` | 127 aa | #4 / #3 | 2,489.1 | +5.55 | `5.48e-164` | Cytoplasmic / Monomer |
| **Downregulated** | `cysH` (`b2762`) | `P17854` | 244 aa | #3 / #3 | 924.9 | −5.30 | `3.31e-132` | Cytoplasmic / Homodimer |

- **Upregulated — `marA` (`b1531`, `P0ACH5`):** `marA` encodes the multiple antibiotic resistance transcriptional dual regulator MarA (~47-fold induction). Higher-ranked entries in `results/deseq2/degs_up_sorted.tsv` were excluded because `recN` (`b2616`, #1, 553 aa) is a large coiled-coil SMC-like ATPase that slows APBS grid calculations, `tisB` (`b4618`, #2, 29 aa) is an inner-membrane peptide below 50 aa, and `glnV` (`b0665`, #3) is a `tRNA`. MarA activates the AcrAB-TolC efflux pump and represses the OmpF porin via *micF*, which lowers intracellular ciprofloxacin levels. It is a compact, soluble cytoplasmic monomer with no signal peptide or transmembrane helices, so a single-chain AlphaFold 3 model of the full-length sequence needs no oligomerization assumption, and its two helix-turn-helix motifs form a positively charged DNA-binding surface for APBS. *(SOS backup if required by the exam prompt: `sulA` [`b0958`, `P0AFZ5`, 169 aa, #8, `baseMean = 3,548.3`, $\log_2\text{FC} = +3.33$, `padj = 3.68e-139`] or `recA` [`b2699`, `P0A7G6`, 353 aa, #16, `baseMean = 19,114.0`, $\log_2\text{FC} = +2.43$, `padj = 1.08e-60`].)*
- **Downregulated — `cysH` (`b2762`, `P17854`):** `cysH` encodes phosphoadenosine phosphosulfate (PAPS) reductase (~39-fold repression). Higher-ranked genes in `results/deseq2/degs_down_sorted.tsv` were excluded because `asr` (`b1597`, #1, 102 aa) is largely disordered and `cysA` (`b2422`, #2, 365 aa) is a peripheral inner-membrane subunit of the CysUWA2/CysP ABC transporter; ranks #4–10 (`rmf`, `cysI`, `cysW`, `ybaT`, `gadC`, `yhiM`, `cysU`) are either near the 50 aa cutoff, cofactor-dependent multi-subunit complexes, or integral membrane proteins. CysH reduces PAPS to sulfite in assimilatory sulfate reduction for cysteine biosynthesis, and its repression alongside `cysA/W/U/P` and `cysI/J` indicates reduced sulfur assimilation during ciprofloxacin-induced growth arrest. It is a soluble 244-residue cytoplasmic enzyme with no signal peptide or transmembrane helices, a mixed $\alpha/\beta$ fold, and a positively charged PAPS-binding pocket. Modeling note: native CysH is a homodimer, so a single-chain AlphaFold 3 prediction models one protomer with an exposed dimer interface.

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
QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol -r final-exam-prep/pymol_presets.py path/to/model_0.cif
```

**Fast workflow inside PyMOL (locks one camera view across all panels):**
```text
# 1) Orient the loaded model_0 nicely in the GUI, inspect pLDDT, and export Views A & B:
p_plddt                                        # F3: AF3 bands + prints mean/median/range/% & <=70 spans
p_3views , final-exam-prep/fig_my_prot              # Uses loaded object (model_0), locks view, saves _secondary & _hydrophobic

# 2) Run PDB2PQR + APBS (0.15 M NaCl, auto-bumps dime <= 0.50 A, disables model_0, loads protonated .pqr + .dx):
p_apbs my_prot, path/to/model_0.cif

# 3) Restore exact locked view, toggle built-in colorbar if desired (no disk reload), and shoot View C:
p_apply
p_esp my_prot, , 5, 1                          # +/-5 kBT/e with built-in colorbar (omit if composing vector panels)
p_shot final-exam-prep/fig_my_prot_electrostatic.png
```

*(For multi-panel report figures with vector colorbars, omit `p_esp my_prot, , 5, 1` so `show_ramp=0` stays off. Copy and adapt [compose_pymol_panels.py](../lectures/lecture-06/scripts/figures/compose_pymol_panels.py) for the CIP targets; its paths, protein names, `mode='rank'` hydrophobicity ramp, and `±5 kBT/e` limits are hardcoded to Lecture 06. Do not run [render_af3_pymol.py](../lectures/lecture-06/scripts/figures/render_af3_pymol.py) unmodified, because it still loads `.pdb`, omits `surface_ramp_above_mode = 1`, and leaves APBS at `0 M` salt.)*

**Settings applied automatically by `pymol_presets.py`:**
1. **View A — Secondary structure (`p_ss` / `F1`):** `cartoon`, colored by DSSP (`ss h` / `ss s` / `ss l+''`) in an Okabe-Ito palette (blue helix, amber sheet, gray loop).
2. **View B — Hydrophobicity (`p_hphob` / `F2`):** molecular (solvent-excluded) surface (`surface_solvent = 0`, not solvent-accessible surface), colored with the Eisenberg (1984) scale (`color_h.py` rank-ordered palette, or `p_hphob , cont` for continuous teal–cream–ochre).
3. **View C — Electrostatic potential (`p_apbs` + `p_esp`):**
   - Runs `pdb2pqr --ff=PARSE --with-ph=7.4` to protonate the model (`pH 7.4` reflects standard physiological/buffer protonation states).
   - Injects physiological salt (`0.15 M`) into the APBS `.in` file (bare `pdb2pqr --apbs-input` leaves `0 M` salt, which exaggerates electrostatic potential by omitting Debye ionic screening).
   - Bumps `dime` to the next valid APBS multigrid size (`32k + 1`, e.g., `161 → 193 → 225`) until fine-grid spacing is `≤ 0.50 Å`, and clears stale `.dx` files before running APBS.
   - Disables other loaded objects to prevent CIF/PQR surface overlap, loads the protonated `.pqr` file instead of `.pdb`, and sets `surface_ramp_above_mode = 1` (`p_esp` warns if `H atoms == 0`).
   - Uses a fixed symmetric color scale (`[-5, 0, +5]` or `[-10, 0, +10]` $k_BT/e$, red = negative, white = neutral, blue = positive) so surface patches stay visually comparable across proteins. Report exact `pH`, `ion conc`, `pdie`, `sdie`, `temp`, and `kBT/e` range in Methods and captions.

---

## 5. Exam-Day Workflow (Buffer Only)

With Steps 0–10 finished before Wednesday, Dec 30, 13:00 (Room A1.603), the exam-day checklist is:
1. Read the exam handout and flag any specific genes, comparisons, pathways, or questions not already covered.
2. Check pre-modeled targets. If the prompt asks for different proteins, run Steps 8–10 with [pymol_presets.py](pymol_presets.py) while keeping Galaxy and AlphaFold Server logged in.
3. Draft and finalize answers using verified DEG tables, Cook's-outlier breakdown, SOS and `gyr`/`par`/`topA` checks, AF3 stats (`p_plddt` console output), and 3-view PyMOL PNGs.
4. Apply `/humanize` to prose, render `.docx` via `format-docx -m render -p hcmiu-sbt`, export PDF, and check every page, table width, caption, and figure before submitting.

---

## 6. Final Exam Gotchas Checklist

1. **Wrong solvent control:** Use Water (`SRR22578513–15`), not Ethanol (`SRR22578510–12`), for Ciprofloxacin.
2. **Wrong SRR IDs:** CIP is `SRR22578533`, `SRR22578534`, and `SRR22578536`. Exclude MMC (`SRR22578521–23`) and `SRR22578535` (`GSM6806888`, tetracycline replicate 2).
3. **Flattening after FastQC:** Run **Flatten collection** on the paired FASTQs before `FastQC` so `MultiQC 1.35+galaxy8` keeps all 12 rows.
4. **Inverted Trimmomatic order:** Use `LEADING:3` → `TRAILING:3` → `SLIDINGWINDOW:4:15` → `MINLEN:36` and record the exact Galaxy version (`0.42+galaxy1`).
5. **`HISAT2` splicing ON or wrong strand:** Set `Reverse (RF)` and `Disable spliced alignment = True`.
6. **`featureCounts` wrong feature type or strand:** Use `-t gene`, `-g gene_id`, `Stranded (Reverse)` (`-s 2`), PE fragments, `-B`, and `-C`.
7. **Inverted `DESeq2` contrast:** Put `cip` first and `water` second so positive $\log_2\text{FC}$ means upregulated in ciprofloxacin.
8. **Calling Galaxy PCA "VST" or hiding Cook's outliers:** With `n = 6`, Galaxy `DESeq2` uses `rlog`. Check `NA` `padj` rows in `deseq2_annotated` to separate all-zero genes, Cook's-distance outliers, and independent filtering.
9. **Annotate DESeq2 `gene_name` vs. `gene_biotype, gene` & `Filter1` `'NA'` trap:** Change `GFF attributes to include` from `gene_name` to `gene_biotype, gene` in `Annotate DESeq2/DEXSeq` (otherwise `c13` is `NA` on RefSeq bacterial GTFs and `c12` lacks biotype), and filter `c7 != 'NA'` into `deseq2_tested` before numeric filters (`c7 < 0.05`).
10. **APBS electrostatic distortion:** Load `.pqr`, set `surface_ramp_above_mode = 1`, include `0.15 M` salt, and keep fine-grid spacing `≤ 0.50 Å`.
11. **Screenshot-to-caption mismatch:** Check that each Galaxy screenshot shows the exact parameter named in its caption (especially `HISAT2` splicing toggle, `featureCounts` strand, and `featureCounts` PE options).
12. **Exam deliverable format:** Save as Microsoft Word (`.docx`) and export to PDF (apply `/humanize` before `format-docx -m render -p hcmiu-sbt`). Check table widths after exporting so columns do not collide or wrap mid-word.
