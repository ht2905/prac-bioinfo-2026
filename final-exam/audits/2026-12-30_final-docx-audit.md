# Final Pre-Submission Audit: `2026-12-30_final-exam-answer.docx`

**Date:** 2026-12-30  
**Audited file:** [2026-12-30_final-exam-answer.docx](../2026-12-30_final-exam-answer.docx) (`200` paragraphs incl. empty, `6` tables, `37` body images + `3` header/footer template logos)  
**Checked against:** [2026-12-30_final-exam-questions.pdf](../2026-12-30_final-exam-questions.pdf), embedded image SHA256 hashes matched to `final-exam/` and `final-exam-prep/`, and [hisat2_multiqc_report.html](../../final-exam-prep/results/align/hisat2_multiqc_report.html).

---

## Executive Summary

| Status | Count | Headline |
| :--- | :-: | :--- |
| **[Blocker \| High]** | **2** | Missing **HISAT2 per-sample alignment rates** (Task 2a); **`CDS` screenshot vs. `gene` downstream results contradiction** (Task 2b–3b) |
| **[Blocker \| Medium]** | **1** | **Task 1(b)** never names the organism (*E. coli* K-12 MG1655), `GCF_000005845.2`, or `NCBI Datasets Genomes 18.42.0+galaxy0` in prose |
| **[Risk \| Medium]** | **4** | `rDNA` → `rRNA` term error (Part 1 Q3); missing ORF Finder text confirmation (Task 4b); missing `Filter1` strict-inequality note + helper tool versions (Task 2d); missing Panel A/B/C & electrostatic range/units in captions (Task 5) |
| **[Risk \| Low]** | **2** | PDF export naming (`StudentID_FullName_Class (Thur or Sat).pdf`) + Turnitin AI ≤ 30% check; ~12 typos/spacing issues |

> **Verdict:** **Do not export and submit yet.** Fix the **2 High Blockers** and **1 Medium Blocker** (plus `rDNA` → `rRNA`) first — all of them take under 10 minutes unless you decide to re-run Galaxy downstream with `CDS`.

---

## Ranked Findings

### Blockers

#### 1. `[Blocker | High]` Missing HISAT2 Per-Sample Overall Alignment Rates — Part 2, Task 2(a)
- **Location:** `2026-12-30_final-exam-answer.docx`, paragraphs `P100–P112` (Task 2a)
- **Confidence:** High (checked all body text and all 6 tables)
- **Exam requirement (p. 2):** *"State the tool and the overall alignment or mapping rate for each sample. (HISAT2)"*
- **What is in the DOCX:** States `HISAT2 (2.2.3+galaxy1)` in reverse-stranded `(RF)` mode with splicing disabled and embeds 5 parameter screenshots (`image13–17`), **but reports zero alignment/mapping rates anywhere in the text or tables.**
- **Fix:** Add a compact 6-row table (or bullet list) under Task 2(a) using the verified values from [hisat2_multiqc_report.html](../../final-exam-prep/results/align/hisat2_multiqc_report.html):

  | Sample | Group | Overall Alignment Rate |
  | :--- | :--- | :-: |
  | `SRR22578513` | Water (control) | `99.63%` |
  | `SRR22578514` | Water (control) | `99.62%` |
  | `SRR22578515` | Water (control) | `99.63%` |
  | `SRR22578533` | Ciprofloxacin | `99.72%` |
  | `SRR22578534` | Ciprofloxacin | `99.64%` |
  | `SRR22578536` | Ciprofloxacin | `99.21%` |

---

#### 2. `[Blocker | High]` Internal Contradiction: `CDS` Screenshots vs. `gene`-Level Downstream Results — Part 2, Tasks 2(b)–3(b)
- **Location:** `P117–P119` (`image18–20`) vs. `P139–P144` (`image26`), `P150` (`image27`), `P152` (`image28`), `P155`, **Table 4**
- **Confidence:** High (verified via SHA256 hashes and image inspection)
- **What is in the DOCX:**
  - `image18–20` are the **new** [step-5a_featurecounts-params-01.png](../screenshots/step-5a_featurecounts-params-01.png)–`03.png` showing `GFF feature type filter = CDS`.
  - Every downstream output is still from the **`gene`-level run** (`4,651` features, `4,599` tested):
    - `image26` (`step-7b_galaxy-history-degs-counts.png`): `1,003` UP / `724` DOWN / `1,727` total DEGs
    - `image27` (`deseq2_pca.png`) and `image28` (Volcano Plot, visibly labeling **`glnV`** and **`glnU`**, which are tRNAs)
    - **Table 4** (Top 20 UP) and `P155` prose: explicitly include **4 tRNAs** (`#3 glnV`, `#6 glnU`, `#19 thrT`, `#20 hisR`), which `CDS` excludes.
- **Fix (pick one so the report is internally consistent):**
  - **Option A (strictest match to exam PDF):** Re-run downstream of `featureCounts (CDS)` in Galaxy (`Filter collection` → `DESeq2` → `Annotate` → `Filter` → `Sort` → `Volcano Plot`) and replace `image26–28`, the DEG counts, Tables 4–5, and the `marA` rank (`#4` → `#3`).
  - **Option B (fastest before deadline):** Do **not** leave `CDS` screenshots unexplained next to `gene` numbers. Add a 2-sentence note directly under Task 2(b) stating that `gene` (`4,651` features) was used for the reported DEG counts/tables so non-coding genes are retained, explaining why 4 tRNAs appear in Top 20 UP (and swap `image18–20` back to the `gene` parameter screenshots if you want exact provenance match).

---

#### 3. `[Blocker | Medium]` Task 1(b) Omits Organism Name, Reference ID, and Tool Version in Prose — Part 2, Task 1(b)
- **Location:** `P066–P070` (Task 1b)
- **Confidence:** High
- **Exam requirement (p. 2):** *"From the SRA record, identify the organism studied and download genome reference ID: GCF_000005845.2 (NCBI dataset genome…for fasta file, and gtf file). Remember to check 'Decompress FASTA' to yes"* + global *"include... method and software version you used."*
- **What is in the DOCX:** `P067` only writes *"As per the question requirements, I downloaded the organism genome and GTF annotation file using the parameters below:"* — never naming the organism, assembly accession, or Galaxy tool version in text (even though `image3–4` correctly show `GCF_000005845.2` and `Decompress FASTA = Yes`).
- **Fix:** Replace `P067` with one clear sentence:
  > *"From the SRA record, the organism studied is Escherichia coli K-12 substr. MG1655. Using NCBI Datasets Genomes (18.42.0+galaxy0) on Galaxy, I downloaded the genomic FASTA and GTF annotation for reference assembly GCF_000005845.2 with 'Decompress FASTA' set to Yes (screenshots below)."*

---

### Risks

#### 4. `[Risk | Medium]` Substantive Term Error: `rDNA depletion` Instead of `rRNA depletion` — Part 1, Q3
- **Location:** `P014` (Part 1, Question 3)
- **Confidence:** High
- **Issue:** Writes **`rDNA depletion / poly (A) selection: rRNA makes up a large percentage...`** (`rDNA` is ribosomal DNA in the genome; the library-prep step removes ribosomal **RNA**, **`rRNA`**).
- **Fix:** Change `rDNA depletion` → **`rRNA depletion`**.

#### 5. `[Risk | Medium]` Missing Text Confirmation of ORF Finder Results — Part 2, Task 4(b)
- **Location:** `P174–P178` (Task 4b)
- **Confidence:** High
- **Issue:** Screenshots (`image31–34`) correctly show both NCBI ORF Finder submissions and outputs, **but prose never states the obtained amino acid lengths or matches.**
- **Fix:** Add 1–2 sentences after `image34`:
  > *"For marA (b1531, 384 nt), ORF1 encodes a 127-aa protein matching UniProtKB/Swiss-Prot P0ACH5. For cysH (b2762, 735 nt), ORF1 encodes a 244-aa protein matching UniProtKB/Swiss-Prot P17854."*

#### 6. `[Risk | Medium]` Strict `Filter1` Inequality & Missing Helper Tool Versions — Part 2, Task 2(d)
- **Location:** `P135–P144` (Task 2d)
- **Confidence:** High
- **Issue:**
  1. Exam asks for `|log2FC| ≥ 1 or < -1`; Galaxy `Filter1` used strict `c3 > 1` / `c3 < -1`. Zero genes sit at exact `|log2FC| = 1.0`, so counts are unchanged (`1,003` up / `724` down / `1,727` total), but stating this prevents strict-rubric questions.
  2. Prose omits verified versions for downstream Galaxy helper tools visible in screenshots: `Annotate DESeq2/DEXSeq (1.1.0+galaxy1)`, `Filter (1.1.1)`, and `Sort (9.12+galaxy0)`.
- **Fix:** Add one short sentence below `P142` mentioning those three versions and noting that strict `> 1` / `< −1` yields the same counts as `≥ 1` / `≤ −1` (0 genes at exact `±1.0`).

#### 7. `[Risk | Medium]` PyMOL Composite Panel Labels & Electrostatic Scale/Units in Text — Part 2, Task 5
- **Location:** `P190–P197` (`image36–37`)
- **Confidence:** High
- **Exam requirement (p. 3):** *"For EACH of the two proteins, produce three figures using PyMOL... Electrostatic potential — molecular surface coloured by electrostatic potential, with the colour scale and its units shown."*
- **Issue:** The colorbars are inside the composite PNGs (good), and the Eisenberg (1984) scale is properly cited. However, the prose/captions do **not** explicitly label **Panel A (Secondary structure)**, **Panel B (Hydrophobicity)**, **Panel C (Electrostatic potential)**, and do **not** state the electrostatic scale range/units (**`−5 to +5 k_B T/e`**).
- **Fix:** Add one short caption line under each image naming Panels A, B, and C and stating `(pH 7.4, 0.15 M salt; scale −5 to +5 k_B T/e)`.

#### 8. `[Risk | Low]` Submission Filename, Class Field & Turnitin AI Check — Cover Sheet
- **Location:** **Table 1** (`Class:` row) and final PDF export
- **Issue:**
  - Table 1 `Class:` says `Practice in Bioinformatics` (adding `Thur` or `Sat` avoids ambiguity).
  - Exam PDF (p. 1) requires **ONE PDF** named strictly **`StudentID_FullName_Class (Thur or Sat).pdf`** (e.g., `BTBTWE24036_TranQuocHoang_Thur.pdf`).
  - Verify Turnitin **AI-generated content ≤ 30%**.

#### 9. `[Risk | Low]` Typos & Formatting Polish
| Location | Current Text | Suggested Fix |
| :--- | :--- | :--- |
| `P003` | `Anwser session:` | `Answer session:` *(inherited from PDF template)* |
| `P006` | `gene ontologo (GO)` | `gene ontology (GO)` |
| `P016` | `paired-end read in FASTQ` | `paired-end reads in FASTQ` |
| `P022` | `gives us curated, normalized list` | `gives us a curated, normalized list` |
| `P137` | `\|log2⁡foldchange\| ≥1` *(invisible Unicode math spacing)* | `\|log₂ fold change\| ≥ 1` |
| `P146` | `Principle Component Analysis` | `Principal Component Analysis` |
| `P154`, `P157` | `(a and b)Top 20` | `(a and b) Top 20` |
| `P161` | `The E. Coli also activated` | `E. coli also activated` |
| `P168` | `important role in in sulfate assimilation` | `important role in sulfate assimilation` |
| `P190` | `models (model_0) for each chosen gene/protein was rendered` | `were rendered` |
| `P191` | `amber,loop/coil` | `amber, loop/coil` |
| `P192` | `color_h.py ,white` | `color_h.py, white` |

*(Optional polish: add `Figure X:` / `Table X:` captions if desired; note `P081`–`P197` currently have inline text descriptions rather than numbered captions.)*

---

## Verified Clean (Matches Exam PDF & Source Files)

- **Student identity (`Table 1`):** `Trần Quốc Hoàng`, `BTBTWE24036`, `Semester I, 2026-2027`, `30/12/2026`.
- **Part 1 (Q1, Q2, Q4):** All present, concise, and scientifically accurate (9 drug classes, 2 controls — water & ethanol, `n = 3`; two 3-sentence RNA-seq applications).
- **Task 1(a):** `image1` (`srr-list.txt` with exact 6 SRR accessions) + `image2` (`fasterq-dump 3.1.1+galaxy2` on `usegalaxy.org`).
- **Task 1(b) screenshots:** `image3–4` match verified [step-0b_ncbi-datasets-mg1655-01.png](../screenshots/step-0b_ncbi-datasets-mg1655-01.png)–`02.png` (`GCF_000005845.2`, `Decompress FASTA = Yes`).
- **Task 1(c):** `FastQC (0.74+galaxy1)` + `MultiQC (1.35+galaxy8)`; **Table 2** clearly labels `Number of Read Pairs` and `Total Reads (R1 + R2)` with read length (`150 PE`) and mean Phred scores for all 6 samples.
- **Task 1(d):** `Trimmomatic (0.42+galaxy1)` exact parameters + **Table 3** (`Raw Read Pairs`, `Retained Read Pairs`, `Retained (%)`, post-trim Phred).
- **Task 2(c):** `DESeq2 (2.11.40.8+galaxy7)`, Water control vs. Ciprofloxacin treatment, `Filter Collection` screenshot included.
- **Task 2(e):** PCA (`image27`) and Galaxy Volcano Plot (`image28`, `Volcano Plot 4.0.5+galaxy0`) both embedded and legible.
- **Task 3(a)–(b):** **Table 4** (20 UP rows) and **Table 5** (20 DOWN rows), ranked by ascending `padj`, containing all 5 required columns + `Rank`.
- **Task 3(c):** Accurate biological interpretation of SOS response (`recN`, `recA`, `sulA`, `dinI`, `tisB`), `marRAB` operon, sulfur assimilation (`cys*`), acid resistance (`asr`, `gad*`), and `rmf`.
- **Task 4(a), (c), (d):** Valid target choices (`marA`, `cysH`), AF3 results plate (`image35`), **Table 6** exact match to `summary_confidences_0.json` (`MarA`: `91.40` / `0.86`; `CysH`: `95.67` / `0.95`), and two 1-sentence reliability judgments.
- **Task 5 figures:** Both composite 3-panel PyMOL PNGs (`image36–37`) match `final-exam/figures/` byte-for-byte, with PyMOL `3.1.0`, PDB2PQR `3.8.0`, APBS `3.4.1`, and Eisenberg (1984) scale stated.
- **Unreferenced media:** `image38–40` are properly referenced by `header2/3.xml.rels` and `footer2/3.xml.rels` (exam template logos). No orphaned images inside the DOCX.
