# Lecture 6 Workflow Guide — *E. coli* Antibiotic Response (RNA-seq + AlphaFold3)

This guide breaks down the individual assignment in [slides.pdf](slides.pdf) step by step across two parallel tracks:

- **Track A — GUI (Course Default):** Galaxy web server, NCBI/UniProt web portals, AlphaFold Server, and PyMOL GUI.
- **Track B — CLI ("Real" Bioinformatics):** Local reproducible commands using your installed `mamba` environments (`ngs` and `sbvs`) and R/`DESeq2`, producing the **same deliverables** (counts, DEG table, plots, structures, and figures).

> [!NOTE]
> **Can you use Track B?** The slides specify *what* to run and *what* to submit (not that you must click through Galaxy). Two exceptions worth respecting literally:
> 1. **Slide 5 explicitly names AlphaFold3** for 3D structure prediction—use the AlphaFold Server (AlphaFold 3) even on Track B rather than substituting MODELLER unless Dr. Nhựt approves it.
> 2. Confirm with the instructor if the grading rubric expects Galaxy history screenshots. If it does, run Track A for the screenshots or verify beforehand that CLI logs/outputs are accepted.

---

## 1. Assignment Requirements (From the Slides)

- **Paper:** [PMC10100721 (`spectrum.00317-23`)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10100721/pdf/spectrum.00317-23.pdf) — *E. coli* K-12 MG1655 exposed to 9 antibiotics across representative classes.
- **Dataset:** GEO **GSE220559** / BioProject **PRJNA910221** ([SRA Run Selector](https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA910221&o=acc_s%3Aa), **33 runs** visible in Slide 2 = 11 conditions × 3 replicates, verify exact replicate counts in the selector).
  - **Shared class dataset (separate from `group-project`):** Unlike `group-project` (where each team receives its own dataset from `references/group-datasets.xlsx`), every student here pulls from the **same** `PRJNA910221` dataset and works inside `lectures/lecture-06/work/`.
- **Task A (Pair selection):** Pick **1 control vs. 1 antibiotic** pair for RNA-seq differential expression. *(On Slide 3, "Group – Treated (antibodies)" means experimental condition groups, and "antibodies" is a typo for antibiotics. Check class announcements if Dr. Nhựt asks students to avoid duplicate pairs.)*
- **Task B (Deliverables — Slide 3 & Slide 5):**
  1. Answer the research questions (Slide 4): *What is your case? What are you comparing? How does antibiotic exposure change gene expression in E. coli, and which cellular responses are associated with that change?*
  2. Run the full RNA-seq pipeline (`FASTQ` → QC → trim → align → count → `DESeq2`).
  3. Report the **top 10 significantly upregulated** and **top 10 significantly downregulated** genes.
  4. Check whether **DNA repair and SOS response genes** (e.g., *recA*, *lexA*, *sulA*) are activated in your comparison.
  5. Pick **1 upregulated AND 1 downregulated gene** and predict both 3D protein structures with **AlphaFold3**.
  6. Analyze both 3D structures (`pLDDT`, `PAE`, `pTM`, fold/domains, functional sites).
  7. Visualize **at least one** of the two structures with figures of:
     - **Secondary structure** (helices/sheets/loops)
     - **Hydrophobicity** (surface polarity / hydrophobic patches)
     - **Electrostatic potential** (APBS / `pdb2pqr` surface charge in $k_BT/e$)
- **Task C (Format & Exam):** Individual report due by the end of the week. **Slide 6:** the final exam will randomly pick from this case study and is **open book**, so keep clean notes and tables.

### 1.1 Key Terms & Jargon Decoder

| Term / Format | Plain-English Meaning | Why It Matters Here |
| --- | --- | --- |
| **Vehicle / solvent control** | The liquid used to dissolve the antibiotic (water or ethanol) | Comparing an ethanol-dissolved drug to water measures **ethanol stress** as a confounder |
| **FASTQ (`.fastq.gz`)** | Raw DNA sequencing reads + per-base Phred quality scores | Starting input from SRA; `QC` checks adapter contamination and tail quality |
| **SAM / BAM / `.bai`** | Text / binary read alignments to the reference genome + index | Output of `HISAT2` / `samtools`; feeds into `featureCounts` |
| **GTF / GFF** | Genome annotation table giving coordinates of every gene/CDS | Maps aligned reads to *E. coli* gene IDs during counting |
| **Count matrix** | Genes × samples integer table of mapped reads | Raw input required by `DESeq2` (never pass TPM/FPKM to `DESeq2`) |
| **$\log_2\text{FC}$ & `padj`** | Log2 fold-change (treatment / control) & FDR-adjusted p-value | Standard DEG cutoffs: e.g., `padj < 0.05` and `|log2FC| > 1` (or `> 2`) |
| **mmCIF (`.cif`) / PDB (`.pdb`)** | Atomic 3D coordinate files | AlphaFold Server outputs `.cif`; PyMOL reads both, `pdb2pqr` usually prefers `.pdb` |
| **`pLDDT` / `PAE` / `pTM`** | Per-residue confidence (`0–100`), pairwise alignment error (Å), and global fold confidence (`0–1`) | Tells you which regions of the AlphaFold3 model are trustworthy vs. disordered |
| **`.pqr` & `.dx`** | PDB with assigned partial charges/radii (`.pqr`) and 3D electrostatic potential grid (`.dx`) | Generated by `pdb2pqr` → `apbs` for surface electrostatic coloring in PyMOL |

---

## 2. Step 0 — Pick the Right Control–Treatment Pair

**Important solvent rule (from the paper / GSE220559):**

- **Ethanol control** must be paired with **Erythromycin (EM)** or **Chloramphenicol (CHL)** (their stocks are dissolved in 100% ethanol).
- **Water control** must be paired with the other 7 antibiotics: **Tetracycline (TET)**, **Polymyxin E (PME)**, **Mitomycin C (MMC)**, **Kanamycin (KAN)**, **Imipenem (IPM)**, **Ciprofloxacin (CIP)**, or **Ceftazidime (CAZ)**.

> [!TIP]
> **Which pair is easiest to interpret for the SOS question (Slide 5 #2)?**
> **Water vs. Ciprofloxacin (CIP)** (the professor's example) or **Water vs. Mitomycin C (MMC)** strongly damage DNA and robustly induce the SOS regulon (*recA*, *lexA*, *sulA*). If you choose a translation inhibitor (e.g., `TET`, `CHL`, `EM`, `KAN`), *recA*/*lexA*/*sulA* may be unchanged or weakly changed—that is still a valid scientific answer ("not activated under this antibiotic class").

Before downloading reads on either track, open the [SRA Run Selector for PRJNA910221](https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA910221&o=acc_s%3Aa), filter to your control and treatment rows, and note:
1. The exact **6 `SRR` accessions** (3 control + 3 treatment; double-check slide 2 shows only 2 tetracycline runs in that truncated screenshot).
2. The **`LibraryLayout`** column (`SINGLE` vs. `PAIRED`) — your trimming, alignment, and counting flags depend on this.

---

## 3. Local Tool Readiness (Verified on This Machine)

| Tool | Track B Environment | Status |
| --- | --- | --- |
| `fasterq-dump`, `fastqc`, `fastp`, `multiqc` | `mamba run -n ngs` | Installed |
| `hisat2`, `samtools`, `featureCounts` | `mamba run -n ngs` | Installed |
| `datasets`, `esearch`, `efetch` | `mamba run -n ngs` | Installed |
| `Rscript` (`DESeq2`) | `mamba run -n ngs` / project `renv` | **Not installed yet** (install command in Step 5) |
| `pymol`, `pdb2pqr`, `apbs` | `mamba run -n sbvs` | Installed |

---

## 4. End-to-End Pipeline (Track A vs. Track B)

### Stage 1 — Download Raw Reads (`FASTQ`)

- **Track A (Galaxy GUI):**
  1. Upload a 1-column text file listing your 6 `SRR` IDs, or paste them directly.
  2. Run **Faster Download and Extract Reads in FASTQ** (`fasterq-dump`).
  3. Group the outputs into a **List** (single-end) or **List of Pairs** (paired-end) collection so downstream tools run across all 6 samples in one click.
- **Track B (CLI):**
  ```bash
  mkdir -p lectures/lecture-06/work/{fastq,qc,trimmed,align,counts,results,structures}
  cd lectures/lecture-06/work

  # Replace with your 6 verified SRR IDs (3 control + 3 treatment)
  SRRS=(SRR_CTRL_1 SRR_CTRL_2 SRR_CTRL_3 SRR_TRT_1 SRR_TRT_2 SRR_TRT_3)
  for srr in "${SRRS[@]}"; do
    mamba run -n ngs fasterq-dump --split-files -e 4 -O fastq "$srr"
  done
  ls -lh fastq/
  ```
  *Note:* `--split-files` outputs `SRR_1.fastq` and `SRR_2.fastq` for paired-end data, or a single `SRR.fastq` for single-end data. Compress afterwards (`gzip fastq/*.fastq`) if disk space matters.

### Stage 2 — Quality Control & Trimming

- **Track A (Galaxy GUI):**
  1. Run **FastQC** on the raw collection and inspect **MultiQC**.
  2. Run **fastp** (or **Trimmomatic**) to trim adapters and low-quality bases (`Q < 20`).
  3. Re-run **FastQC** + **MultiQC** on the trimmed reads to verify improvement.
- **Track B (CLI — example shown for single-end; swap to `-i`/`-I`/`-o`/`-O` for paired-end):**
  ```bash
  mamba run -n ngs fastqc fastq/*.fastq -o qc/
  for fq in fastq/*.fastq; do
    base=$(basename "$fq" .fastq)
    mamba run -n ngs fastp -i "$fq" -o "trimmed/${base}.trim.fastq.gz" \
      -q 20 --length_required 30 --html "qc/${base}_fastp.html" --json "qc/${base}_fastp.json"
  done
  mamba run -n ngs multiqc qc/ -o qc/
  ```

### Stage 3 — Reference Genome & Alignment (*E. coli* K-12 MG1655)

- **Track A (Galaxy GUI):**
  1. Fetch *E. coli* K-12 MG1655 (`GCF_000005845.2_ASM584v2`) genome `.fna` and annotation `.gtf` via **Upload Data** / NCBI link (or built-in if available).
  2. Run **HISAT2** (or **Bowtie2**) on the trimmed collection against the `.fna` genome.
  3. In **HISAT2**, **disable spliced alignment** if available (bacterial genes lack introns).
- **Track B (CLI):**
  ```bash
  # Download reference genome + GTF once using NCBI datasets CLI (or curl from NCBI FTP)
  mamba run -n ngs datasets download genome accession GCF_000005845.2 \
    --include genome,gtf --filename ref_ecoli.zip
  unzip -o ref_ecoli.zip -d ref_ecoli/

  GENOME=$(find ref_ecoli -name "*_genomic.fna" | head -n 1)
  GTF=$(find ref_ecoli -name "*.gtf" | head -n 1)

  mkdir -p ref_ecoli/hisat2_idx
  mamba run -n ngs hisat2-build "$GENOME" ref_ecoli/hisat2_idx/mg1655

  # Align each sample (use -1/-2 instead of -U if PAIRED)
  for fq in trimmed/*.trim.fastq.gz; do
    base=$(basename "$fq" .trim.fastq.gz)
    mamba run -n ngs hisat2 -p 4 --no-spliced-alignment \
      -x ref_ecoli/hisat2_idx/mg1655 -U "$fq" \
      | mamba run -n ngs samtools sort -@ 2 -o "align/${base}.bam"
    mamba run -n ngs samtools index "align/${base}.bam"
  done
  mamba run -n ngs samtools flagstat align/*.bam | head -n 30
  ```
  *Quick sanity check:* typical *E. coli* K-12 RNA-seq alignment rate should be **> 85–95%**.

### Stage 4 — Read Counting (`featureCounts`)

- **Track A (Galaxy GUI):**
  1. Run **featureCounts** on the BAM collection using the MG1655 `.gtf`.
  2. Use feature type `CDS` (or `gene` / `exon` matching bacterial GTF rows—inspect the GTF's column 3 first) and attribute `gene_id` (or `locus_tag`).
  3. Confirm **paired-end mode** is toggled on only if `LibraryLayout == PAIRED`.
- **Track B (CLI):**
  ```bash
  # Check which feature types exist in your GTF (column 3)
  grep -v '^#' "$GTF" | cut -f3 | sort | uniq -c

  # Count reads per gene/CDS (add -p --countReadPairs if PAIRED)
  mamba run -n ngs featureCounts -T 4 -t CDS -g gene_id \
    -a "$GTF" -o counts/counts.txt align/*.bam
  head -n 6 counts/counts.txt
  ```

### Stage 5 — Differential Expression (`DESeq2`)

- **Track A (Galaxy GUI):**
  1. Run **DESeq2** with Factor = `condition`, Levels = `treatment` (first) vs. `control` (second) — so positive $\log_2\text{FC}$ means **upregulated in antibiotic**.
  2. Download the tabular results file (no header: `gene_id`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`) and the diagnostic plots (PCA, MA, dispersion).
- **Track B (CLI / R):**
  First install `DESeq2` once if missing (it is not currently installed in `ngs` or `renv` on this machine):
  ```bash
  mamba install -n ngs -c bioconda -c conda-forge bioconductor-deseq2
  ```
  Then write a minimal flat script `run_deseq2.R`:
  ```r
  library(DESeq2)

  raw <- read.delim("counts/counts.txt", comment.char = "#", check.names = FALSE)
  counts <- as.matrix(raw[, 7:ncol(raw)])
  rownames(counts) <- raw$Geneid
  colnames(counts) <- sub("\\.bam$", "", basename(colnames(counts)))

  # Match column order EXACTLY to your 6 sample names
  coldata <- data.frame(
    row.names = colnames(counts),
    condition = factor(c("control", "control", "control", "treatment", "treatment", "treatment"),
                       levels = c("control", "treatment"))
  )

  dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds)

  res <- as.data.frame(results(dds, contrast = c("condition", "treatment", "control")))
  res$gene_id <- rownames(res)
  res <- res[order(res$padj, -abs(res$log2FoldChange)), ]
  write.table(res, "results/deseq2_results.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

  # Top 10 up / down (padj < 0.05)
  sig <- subset(res, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)
  write.table(head(sig[order(-sig$log2FoldChange), ], 10), "results/top10_up.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(head(sig[order(sig$log2FoldChange), ], 10), "results/top10_down.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

  # Check SOS response genes (Slide 5 #2)
  print(subset(res, gene_id %in% c("recA", "lexA", "sulA", "dinB", "umuC", "umuD")))
  ```
  Run it: `mamba run -n ngs Rscript run_deseq2.R`.

### Stage 6 — Select 1 Up + 1 Down Gene & Retrieve Protein Sequences

1. Inspect `results/top10_up.tsv` and `results/top10_down.tsv`. Pick **1 biologically interesting upregulated gene** and **1 downregulated gene** (prefer single-chain soluble proteins of reasonable length, e.g., `100–600 aa`, for fast AlphaFold3 jobs and clean figures).
2. **Track A (GUI):** Search the gene symbol (e.g., `recA Escherichia coli K12`) on [UniProt](https://www.uniprot.org/) (filter to **Reviewed / Swiss-Prot**, strain K-12 MG1655) and copy the **FASTA** amino acid sequence.
3. **Track B (CLI):** Query UniProt REST API directly:
   ```bash
   GENE="recA"
   curl -s "https://rest.uniprot.org/uniprotkb/search?query=gene_exact:${GENE}+AND+organism_id:83333+AND+reviewed:true&format=fasta" \
     > "structures/${GENE}.fasta"
   cat "structures/${GENE}.fasta"
   ```
   *(Taxon `83333` = *E. coli* K-12; double-check the header says `MG1655` / `ECOLI`.)*

### Stage 7 — Predict 3D Structures with AlphaFold3 (Both Tracks)

Because Slide 5 explicitly asks for **AlphaFold3**, both tracks use the free academic web server:

1. Open [AlphaFold Server](https://alphafoldserver.com/) and sign in with your Google account.
2. Create **2 separate jobs**: one for your upregulated protein, one for your downregulated protein (add oligomeric state/cofactors only if biologically essential and note it in your report).
3. Download the output `.zip` for each job into `lectures/lecture-06/work/structures/`.
4. Inside each zip, record and discuss these **Slide 5 #4 analysis metrics**:
   - **Global `pTM`** (from `summary_confidences_0.json`; `> 0.7` = reliable global fold).
   - **Mean/range `pLDDT`** (from the B-factor column of `model_0.cif` — `> 90` very high, `70–90` confident, `< 50` likely disordered).
   - **PAE plot** (from the server UI or `full_data_0.json`) — identify well-packed domains vs. flexible linkers.
   - Compare briefly to UniProt feature annotations (active site, DNA/ATP-binding motifs, transmembrane helices if any).

### Stage 8 — Visualize Secondary Structure, Hydrophobicity & Electrostatic Potential

Slide 5 #5 requires **all three figures for at least one** of your two modeled proteins.

- **Track A (PyMOL GUI):**
  Launch via `mamba run -n sbvs pymol` (prepend `QT_QPA_PLATFORM=xcb` if the viewport renders blank on Wayland):
  1. **Open** `model_0.cif` (or convert to `.pdb` for `pdb2pqr`/APBS).
  2. **Secondary structure:** `S → cartoon`, color by secondary structure (`C → by ss`), `bg_color white`, save via `File → Export Image As → PNG`.
  3. **Hydrophobicity:** Run PyMOL's `color_h` script (or Eisenberg scale in Python/PyMOL), show `S → surface`, save PNG.
  4. **Electrostatic potential:** `Plugin → APBS Electrostatics` → **Run** (uses `pdb2pqr` + `apbs` under the hood) → saves red (−5 $k_BT/e$, negative) to blue (+5 $k_BT/e$, positive) surface.
- **Track B (CLI — `pdb2pqr` + `apbs` + PyMOL script, all installed in `sbvs`):**
  1. Convert `model_0.cif` → `model_0.pdb` in PyMOL (`pymol -cq -d "load model_0.cif; save model_0.pdb"`).
  2. Generate partial charges and radii with `pdb2pqr` and compute the 3D electrostatic grid with `apbs`:
     ```bash
     cd lectures/lecture-06/work/structures
     mamba run -n sbvs pdb2pqr --ff=PARSE --apbs-input=model.in model_0.pdb model.pqr
     mamba run -n sbvs apbs model.in
     ```
     *Note:* `--apbs-input=model.in` automatically writes a valid APBS input deck pointing to `model.pqr` and outputs `model.pqr.dx` (check exact output filename printed by `apbs`).
  3. Load `model_0.pdb` + `model.pqr.dx` in a short `.pml` script to render all 3 views cleanly (`secondary.png`, `hydrophobic.png`, `electrostatic.png`) with consistent camera angle (`get_view` / `set_view`) and white background (`bg_color white; ray 1600, 1200`).

---

## 5. Common Gotchas (Where This Breaks)

1. **Wrong solvent control:** Comparing `EM` or `CHL` against **Water** instead of **Ethanol** conflates antibiotic action with ethanol shock.
2. **Inverted `DESeq2` contrast:** Always put `treatment` first and `control` second (`contrast = c("condition", "treatment", "control")`). Otherwise every upregulated gene appears negative.
3. **Treating `PAIRED` reads as `SINGLE` (or vice versa):** Verify `LibraryLayout` on SRA Run Selector before running `fastp`, `hisat2`, and `featureCounts`.
4. **Spliced alignment on bacteria:** Leave `--no-spliced-alignment` on for *E. coli* in `HISAT2`.
5. **String `"NA"` bugs when filtering DEGs:** If filtering with `awk` or Excel, drop `padj == "NA"` rows first (in `awk`, `"NA" < 0.05` evaluates by ASCII string comparison unless coerced).
6. **Submitting wrong organism/strain to AlphaFold3:** Verify UniProt taxon ID `83333` (*E. coli* K-12 MG1655), not a pathogen strain or unrelated paralog.
