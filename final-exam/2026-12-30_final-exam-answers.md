# Practice in Bioinformatics — Final Examination Answers

**Course:** BT338IU – Practice in Bioinformatics  
**Instructor:** Tran Minh Nhut  
**Student Name:** Tran Quoc Hoang  
**Student ID:** BTBTWE24036  
**Date:** 30/12/2026

## Part 1: Written Test

### 1. Main Objective of the Study

Bie et al. (2023) compared the global transcriptional responses of *Escherichia coli* K-12 MG1655 to nine representative classes of antibiotics using RNA-seq. The authors set out to identify both antibiotic-specific expression changes and shared stress pathways triggered across different mechanisms of action. Their goal was to map how bacterial cells reorganize metabolism, DNA repair, efflux, and stress defenses under sub-inhibitory antibiotic exposure.

### 2. Treatments, Controls, and Biological Replicates

The study exposed *E. coli* K-12 MG1655 to nine antibiotic treatments representing nine drug classes:

1. Ciprofloxacin (fluoroquinolone)
2. Mitomycin C (mitomycin / DNA cross-linker)
3. Tetracycline (tetracycline)
4. Imipenem (carbapenem)
5. Ceftazidime (cephalosporin)
6. Kanamycin (aminoglycoside)
7. Polymyxin E / colistin (polymyxin)
8. Erythromycin (macrolide)
9. Chloramphenicol (phenicol)

Two vehicle control groups were included to match the antibiotic solvents: sterile double-distilled water (control for ciprofloxacin, mitomycin C, tetracycline, imipenem, ceftazidime, kanamycin, and polymyxin E) and ethanol (control for erythromycin and chloramphenicol). Every treatment and control group had **three biological replicates** ($n = 3$).

### 3. Main Steps of an RNA-seq Experiment

```text
Sample collection -> RNA extraction -> RNA QC & rRNA depletion -> Library prep -> Sequencing
        -> Read QC (FastQC/MultiQC) -> Trimming -> Alignment -> Read counting -> Normalization & DE testing -> DEG list
```

**Laboratory steps:**

1. **Sample collection and RNA stabilization:** Cells or tissues are harvested under defined control and treatment conditions and immediately stabilized to stop transcription and prevent RNase degradation. This preserves the true RNA levels present at the time of sampling.
2. **RNA extraction:** Cells are lysed and total RNA is isolated from DNA, proteins, and cellular debris, usually with a DNase digestion step. Removing genomic DNA prevents DNA fragments from being sequenced as false transcript reads.
3. **RNA quality assessment:** RNA concentration, purity (A260/A280 and A260/A230 ratios), and integrity (RIN score) are measured before library preparation. Low-integrity RNA produces fragmented, biased libraries that distort transcript abundance estimates.
4. **rRNA depletion (or poly(A) selection):** Ribosomal RNA makes up over 80–90% of total RNA, so it is removed by rRNA depletion in bacteria (or mRNA is enriched via poly(A) tails in eukaryotes). Without this step, most sequencing reads would be wasted on rRNA instead of protein-coding transcripts.
5. **Library preparation:** Purified RNA is fragmented, reverse-transcribed into complementary DNA (cDNA), ligated to sequencing adapters, and amplified by PCR. Adapters allow fragments to bind the sequencing flow cell and let multiple samples be multiplexed with sample barcodes.
6. **High-throughput sequencing:** Libraries are sequenced on a short-read platform (such as Illumina) to generate millions of single-end or paired-end reads in FASTQ format. High read depth gives the statistical power needed to quantify both abundant and low-expression genes.

**Computational steps:**

7. **Raw read quality control:** Tools such as FastQC and MultiQC inspect per-base Phred quality scores, GC content, adapter contamination, and read duplication. This identifies sequencing errors or library artifacts before downstream mapping.
8. **Adapter and quality trimming:** Trimmers such as Trimmomatic or fastp remove adapter sequences, low-quality bases at read ends, and very short reads. Clean reads align more accurately and avoid false mismatches against the reference genome.
9. **Alignment (or pseudo-alignment):** Trimmed reads are mapped to a reference genome with an aligner such as HISAT2 or STAR (or quantified directly against a reference transcriptome with Salmon). Mapping determines which genomic locus each read came from.
10. **Read counting:** Tools such as featureCounts assign aligned reads or paired-end fragments to annotated genes from a GTF/GFF file, producing a gene-by-sample count matrix. Raw integer counts are required by count-based differential expression models.
11. **Normalization and differential expression testing:** Statistical packages such as DESeq2 or edgeR normalize for library size, model count dispersion across biological replicates, and test each gene for expression changes with multiple-testing correction (Benjamini–Hochberg adjusted *p*-value). Filtering by adjusted *p*-value and $\log_2$ fold change yields the final list of differentially expressed genes (DEGs).

### 4. Two Practical Applications of RNA-seq

**1. Clinical oncology and cancer subtyping:** Tumors that look similar under a microscope often respond differently to chemotherapy or targeted drugs because they carry distinct transcriptional programs and gene fusions. RNA-seq profiles the full transcriptome of patient tumor biopsies to detect expressed fusion transcripts, aberrant splicing, and pathway activation that standard DNA panels miss. It produces gene expression signatures and fusion calls that classify tumors into molecular subtypes, predict prognosis, and guide selection of targeted therapies.

**2. Crop improvement and agricultural stress breeding:** Breeders need to identify which genes allow crops such as rice or maize to survive drought, salinity, or pathogen infection before developing resilient varieties. RNA-seq compares stressed plants against well-watered or uninfected controls across tissues and time points without requiring prior knowledge of candidate genes. It produces ranked lists of stress-responsive genes, transcription factors, and metabolic pathways that point breeders to specific markers and target loci for marker-assisted selection or gene editing.

## Part 2: Practice Test

### Task 1: Data Retrieval and Quality Control

**Method and software versions:** All six paired-end Illumina HiSeq 2500 runs (`SRR22578513`, `SRR22578514`, `SRR22578515` for water control; `SRR22578533`, `SRR22578534`, `SRR22578536` for ciprofloxacin treatment; BioProject `PRJNA910221`, GEO `GSE220559`) were downloaded into Galaxy (`usegalaxy.org`) with `fasterq-dump`. From the SRA metadata, the organism is *Escherichia coli* K-12 substr. MG1655. The reference genome FASTA and RefSeq GTF annotation (`GCF_000005845.2`, assembly `ASM584v2`) were retrieved with NCBI Datasets Genomes with FASTA decompression enabled. Paired collections were flattened before running FastQC so MultiQC (`v1.35`) displayed all 12 read files separately. Reads were trimmed with Trimmomatic (`0.42+galaxy1`) using `ILLUMINACLIP:TruSeq3-PE-2:2:30:10:8:true`, `LEADING:3`, `TRAILING:3`, `SLIDINGWINDOW:4:15`, and `MINLEN:36`, followed by a second FastQC and MultiQC pass on the surviving paired reads.

**Quality-control summary (raw vs. trimmed):**

| Sample | Group | Raw Read Pairs | Read Length (bp) | Raw Mean Phred (R1 / R2) | Trimmed Read Pairs | Retained (%) | Post-Trim Mean Phred (R1 / R2) |
| :--- | :--- | ---: | :---: | :---: | ---: | ---: | :---: |
| `SRR22578513` | Water (control) | 7,416,478 | 150 (PE) | 35.60 / 35.57 | 7,360,684 | 99.25% | 35.68 / 35.65 |
| `SRR22578514` | Water (control) | 8,264,965 | 150 (PE) | 35.60 / 35.62 | 8,203,078 | 99.25% | 35.69 / 35.70 |
| `SRR22578515` | Water (control) | 7,026,050 | 150 (PE) | 35.66 / 35.15 | 6,951,762 | 98.94% | 35.74 / 35.28 |
| `SRR22578533` | Ciprofloxacin | 6,285,574 | 150 (PE) | 35.62 / 35.42 | 6,233,194 | 99.17% | 35.70 / 35.53 |
| `SRR22578534` | Ciprofloxacin | 7,648,023 | 150 (PE) | 35.54 / 35.28 | 7,574,732 | 99.04% | 35.63 / 35.39 |
| `SRR22578536` | Ciprofloxacin | 7,186,509 | 150 (PE) | 35.65 / 35.32 | 7,120,721 | 99.08% | 35.73 / 35.43 |

**Was trimming necessary?** Overall base quality was already high (mean Phred 35.15–35.66 across all 12 raw files), but light trimming was still necessary because raw FastQC detected 3' Illumina Universal Adapter read-through in short fragments. Trimmomatic (`0.42+galaxy1`) reduced adapter content to below 0.1% across all 12 files while retaining 98.94–99.25% of read pairs (6.23–8.20 million pairs per sample).

### Task 2: Differential Expression Analysis

**Method and software versions:**

- **Alignment:** Trimmed paired-end reads were aligned to *E. coli* K-12 MG1655 (`GCF_000005845.2`) using HISAT2 (`2.2.3+galaxy1`) in reverse-stranded mode (`Reverse (RF)`) with spliced alignment disabled (`--no-spliced-alignment`, because bacterial genes lack introns) and insert size bounds of 0–500 bp.
- **Read counting:** Gene-level counts were generated with featureCounts (`2.1.1+galaxy4`) in reverse-stranded (`-s 2`), paired-end fragment mode (`-p --countReadPairs -B -C`), grouped by `gene_id` against the RefSeq GTF. *(Note: the completed Galaxy run counted on the `gene` feature [4,651 annotated genes]; if restricted strictly to `CDS` [4,340 features], non-coding genes such as tRNAs are excluded.)*
- **Differential expression:** Count tables were tested with DESeq2 (`2.11.40.8+galaxy7`), setting **water** (`SRR22578513–15`) as the **control** (reference level) and **ciprofloxacin** (`SRR22578533`, `SRR22578534`, `SRR22578536`) as the **treatment** level, so positive $\log_2\text{FC}$ values indicate upregulation under ciprofloxacin.

**Alignment and fragment assignment rates:**

| Sample | Group | HISAT2 Overall Alignment Rate | featureCounts Assigned Fragments | Assignment Rate |
| :--- | :--- | ---: | ---: | ---: |
| `SRR22578513` | Water (control) | 99.63% | 6,910,024 | 92.21% |
| `SRR22578514` | Water (control) | 99.62% | 7,726,271 | 92.62% |
| `SRR22578515` | Water (control) | 99.63% | 6,546,466 | 92.57% |
| `SRR22578533` | Ciprofloxacin | 99.72% | 5,734,674 | 90.79% |
| `SRR22578534` | Ciprofloxacin | 99.64% | 7,034,439 | 91.78% |
| `SRR22578536` | Ciprofloxacin | 99.21% | 6,574,856 | 91.21% |

**DEG summary:** Using explicit significance thresholds of **adjusted *p*-value (`padj`) < 0.05** and **$|\log_2\text{fold change}| \ge 1$** ($\log_2\text{FC} \ge 1$ for upregulated, $\log_2\text{FC} \le -1$ for downregulated), **1,727 significantly differentially expressed genes** were identified out of 4,599 tested genes (4,651 total annotated genes): **1,003 upregulated** and **724 downregulated**.

**PCA plot and volcano plot:**

The DESeq2 rlog PCA plot separates ciprofloxacin-treated replicates cleanly from water controls along PC1, which explains 88% of total variance. The volcano plot displays the broad bidirectional shift across the genome, with extreme significance among SOS DNA-repair, multidrug-resistance, and sulfur-metabolism genes.

![DESeq2 rlog PCA plot separating ciprofloxacin and water control groups.](../final-exam-prep/results/deseq2/deseq2_pca.png)

![Volcano plot of ciprofloxacin versus water differential expression (padj < 0.05, |log2FC| >= 1).](../final-exam-prep/results/deseq2/volcano_plot.png)

### Task 3: Top 20 Up-Regulated and Down-Regulated Genes

**Method:** DESeq2 results were annotated against `GCF_000005845.2` `genomic.gtf` using `Annotate DESeq2/DEXSeq` and `summarize_deseq2_cip.py`, filtered at `padj < 0.05` and $|\log_2\text{FC}| \ge 1$, and ranked in ascending order of `padj` (ties broken by $|\log_2\text{FC}|$).

#### Top 20 Up-Regulated Genes (Ciprofloxacin vs. Water)

| Rank | Gene ID | Symbol | $\log_2\text{FC}$ | Adjusted *p*-value | Gene Product Description |
| :---: | :--- | :--- | ---: | ---: | :--- |
| 1 | `b2616` | *recN* | +4.82 | 6.00e-219 | DNA repair protein RecN |
| 2 | `b4618` | *tisB* | +4.53 | 8.49e-189 | Membrane-depolarizing toxin TisB |
| 3 | `b0665` | *glnV* | +5.18 | 3.89e-184 | tRNA-Gln |
| 4 | `b1531` | *marA* | +5.55 | 5.48e-164 | DNA-binding transcriptional dual regulator MarA |
| 5 | `b1530` | *marR* | +6.78 | 1.15e-157 | DNA-binding transcriptional repressor MarR |
| 6 | `b0670` | *glnU* | +5.37 | 1.26e-157 | tRNA-Gln |
| 7 | `b3127` | *garP* | +7.38 | 7.44e-143 | Galactarate/D-glucarate transporter GarP |
| 8 | `b0958` | *sulA* | +3.33 | 3.68e-139 | Cell division inhibitor SulA |
| 9 | `b1532` | *marB* | +5.68 | 1.96e-113 | Multiple antibiotic resistance protein MarB |
| 10 | `b3128` | *garD* | +5.37 | 4.68e-108 | Galactarate dehydratase |
| 11 | `b1061` | *dinI* | +3.71 | 1.90e-92 | DNA damage-inducible protein I |
| 12 | `b3126` | *garL* | +6.06 | 7.77e-91 | Alpha-dehydro-beta-deoxy-D-glucarate aldolase |
| 13 | `b2975` | *glcA* | +4.89 | 4.79e-90 | Glycolate/lactate:H(+) symporter GlcA |
| 14 | `b3125` | *garR* | +5.03 | 2.99e-72 | Tartronate semialdehyde reductase |
| 15 | `b1024` | *pgaA* | +4.31 | 1.68e-63 | Poly-beta-1,6-N-acetyl-D-glucosamine export outer membrane porin |
| 16 | `b2699` | *recA* | +2.43 | 1.08e-60 | DNA recombination/repair protein RecA |
| 17 | `b3124` | *garK* | +4.13 | 5.37e-56 | Glycerate 2-kinase 1 |
| 18 | `b3707` | *tnaC* | +3.48 | 6.45e-55 | *tnaAB* operon leader peptide |
| 19 | `b3979` | *thrT* | +2.82 | 1.57e-51 | tRNA-Thr |
| 20 | `b3797` | *hisR* | +3.51 | 6.01e-51 | tRNA-His |

#### Top 20 Down-Regulated Genes (Ciprofloxacin vs. Water)

| Rank | Gene ID | Symbol | $\log_2\text{FC}$ | Adjusted *p*-value | Gene Product Description |
| :---: | :--- | :--- | ---: | ---: | :--- |
| 1 | `b1597` | *asr* | −9.78 | 5.37e-297 | Periplasmic chaperone Asr |
| 2 | `b2422` | *cysA* | −5.26 | 1.45e-170 | Sulfate/thiosulfate ABC transporter ATP-binding subunit |
| 3 | `b2762` | *cysH* | −5.30 | 3.31e-132 | Phosphoadenosine phosphosulfate reductase |
| 4 | `b0953` | *rmf* | −5.52 | 1.10e-121 | Ribosome modulation factor |
| 5 | `b2763` | *cysI* | −5.73 | 1.44e-121 | Sulfite reductase, hemoprotein subunit |
| 6 | `b2423` | *cysW* | −5.38 | 1.57e-121 | Sulfate/thiosulfate ABC transporter inner membrane subunit CysW |
| 7 | `b0486` | *ybaT* | −4.45 | 3.40e-121 | Putative transporter YbaT |
| 8 | `b1492` | *gadC* | −5.42 | 9.08e-114 | L-glutamate:4-aminobutyrate antiporter |
| 9 | `b3491` | *yhiM* | −5.12 | 8.02e-111 | Inner membrane protein YhiM |
| 10 | `b2424` | *cysU* | −5.55 | 1.02e-109 | Sulfate/thiosulfate ABC transporter inner membrane subunit CysU |
| 11 | `b1493` | *gadB* | −4.97 | 1.17e-107 | Glutamate decarboxylase B |
| 12 | `b3517` | *gadA* | −4.82 | 2.02e-104 | Glutamate decarboxylase A |
| 13 | `b2425` | *cysP* | −5.65 | 1.56e-87 | Thiosulfate/sulfate ABC transporter periplasmic binding protein CysP |
| 14 | `b2012` | *tsuB* | −3.86 | 7.57e-83 | Putative thiosulfate sulfurtransferase |
| 15 | `b2579` | *grcA* | −3.55 | 1.19e-74 | Stress-induced alternate pyruvate formate-lyase subunit |
| 16 | `b2764` | *cysJ* | −5.41 | 3.18e-74 | Sulfite reductase, flavoprotein subunit |
| 17 | `b1598` | *ydgD* | −2.81 | 5.89e-71 | Putative serine protease YdgD |
| 18 | `b0836` | *bssR* | −4.11 | 5.12e-69 | Regulator of biofilm formation |
| 19 | `b3514` | *mdtF* | −3.76 | 9.06e-68 | Multidrug efflux pump RND permease MdtF |
| 20 | `b4187` | *aidB* | −3.94 | 3.01e-66 | Isovaleryl-CoA dehydrogenase and DNA-binding transcriptional repressor |

**Biological interpretation:** These expression changes fit the DNA-damaging mechanism of ciprofloxacin directly. Because ciprofloxacin traps DNA gyrase and topoisomerase IV on DNA and creates double-strand breaks, *E. coli* strongly induced core SOS DNA-repair and cell-division arrest genes (*recN*, *recA*, *sulA*, *dinI*, and the persister toxin *tisB*). At the same time, cells activated the entire *marRAB* multidrug resistance operon (*marA*, *marR*, *marB*) to promote drug efflux and lower outer-membrane permeability. On the downregulated side, cells repressed sulfur assimilation (*cysA*, *cysH*, *cysI*, *cysJ*, *cysP*, *cysU*, *cysW*), acid-resistance genes (*asr*, *gadA*, *gadB*, *gadC*), and ribosome hibernation (*rmf*), shifting resources away from stationary-phase maintenance toward DNA repair and antibiotic defense.

### Task 4: 3D Protein Structure Prediction with AlphaFold 3

**Target selection:**

- **Up-regulated target (*marA*, `b1531`, UniProt `P0ACH5`, 127 aa):** MarA ranked fourth among upregulated genes ($\log_2\text{FC} = +5.55$, $\text{padj} = 5.48 \times 10^{-164}$) and is a compact, soluble cytoplasmic transcriptional activator that drives multidrug efflux and porin repression under fluoroquinolone stress. Higher-ranked hits were a large ATPase (*recN*), a short membrane-embedded toxin (*tisB*), and a tRNA (*glnV*).
- **Down-regulated target (*cysH*, `b2762`, UniProt `P17854`, 244 aa):** CysH ranked third among downregulated genes ($\log_2\text{FC} = -5.30$, $\text{padj} = 3.31 \times 10^{-132}$) and is a soluble cytoplasmic enzyme (phosphoadenosine phosphosulfate reductase) in sulfate assimilation. Higher-ranked hits were a disordered periplasmic chaperone (*asr*) and a membrane-associated ABC transporter subunit (*cysA*).

**Sequence extraction and prediction method:** Canonical *E. coli* K-12 MG1655 amino acid sequences matching the open reading frames of `b1531` (*marA*, 127 aa) and `b2762` (*cysH*, 244 aa) were obtained from UniProtKB/Swiss-Prot (`P0ACH5` and `P17854`) and submitted as single-chain protein jobs to the AlphaFold Server (AlphaFold 3, default parameters).

**Confidence scores:**

| Protein | Direction | Length (aa) | Mean C$\alpha$ pLDDT (Range) | pTM | Fraction Disordered |
| :--- | :--- | :---: | :---: | :---: | :---: |
| MarA (`P0ACH5`) | Up-regulated | 127 | 91.40 (47.18–98.68) | 0.86 | 0.02 |
| CysH (`P17854`) | Down-regulated | 244 | 95.67 (63.39–98.99) | 0.95 | 0.00 |

- **MarA reliability:** The MarA model is highly reliable (mean pLDDT 91.40, pTM 0.86), with very high backbone confidence across its two helix-turn-helix motifs and lower confidence restricted to the short flexible C-terminal tail.
- **CysH reliability:** The CysH monomer model is very reliable (mean pLDDT 95.67, pTM 0.95), with well-ordered secondary structure and high confidence across the entire catalytic domain (native CysH is a homodimer in vivo).

### Task 5: PyMOL Structural Visualization

**Method and software versions:** The top-ranked AlphaFold 3 `.cif` models (`model_0`) for MarA and CysH were rendered from locked camera angles in PyMOL `3.1.0` Open-Source. Secondary structure was displayed as cartoon colored by helix, sheet, and loop. Surface hydrophobicity was mapped onto the molecular surface using the course `color_h.py` script (Eisenberg 1984 normalized hydrophobicity scale, red = hydrophobic to white = hydrophilic). Electrostatic potential (in $k_BT/e$, −5 to +5 scale) was calculated at pH 7.4 with 0.15 M monovalent salt using PDB2PQR `3.8.0` and APBS `3.4.1`, then projected onto the molecular surface in PyMOL (red = negative, white = neutral, blue = positive).

![PyMOL three-view visualization of upregulated MarA (P0ACH5): secondary structure, surface hydrophobicity, and APBS electrostatic potential at pH 7.4.](../final-exam-prep/results/figures/fig_mara_p0ach5_3views.png)

![PyMOL three-view visualization of downregulated CysH (P17854, single subunit): secondary structure, surface hydrophobicity, and APBS electrostatic potential at pH 7.4.](../final-exam-prep/results/figures/fig_cysh_p17854_3views.png)

**Structural observations:** MarA is an all-$\alpha$-helical monomer composed of two helix-turn-helix domains, with hydrophobic side chains packed into the interior and a broad positively charged (blue) surface patch along its DNA-binding face that matches the negatively charged DNA phosphate backbone. CysH adopts an $\alpha/\beta$ fold with a mostly negatively charged outer surface surrounding a positively charged central pocket that binds its negatively charged substrate, phosphoadenosine phosphosulfate (PAPS).
