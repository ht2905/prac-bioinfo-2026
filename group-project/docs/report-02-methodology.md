# 2. Materials and Methods

This section continues directly from the RNA-seq differential expression workflow in Report 1 (`PRJNA964723`, RefSeq `GCF_000498675.1`). Figure 1 summarizes the five-step pipeline from DEG filtering through functional annotation, 3D structure prediction, and PyMOL visualization.

![Figure 1. End-to-end Group 04 workflow for Lab Report 2, showing execution modes across the four group members.](figures/report_02_pipeline.png)

## 2.1 Dataset and Execution Split

Report 1 compared *Lactobacillus johnsonii* N6.2 grown under bile stress (`SRR24376032`, `SRR24376034`, `SRR24376031`) against control conditions (`SRR24376036`, `SRR24376035`, `SRR24376033`) on `usegalaxy.eu`. We started Report 2 from the same Galaxy history right after Step 8 (`Volcano Plot` and `Heatmap2`), using three existing datasets:

- Raw, unannotated `DESeq2` output table (`0` header lines; `c1` = `gene_id`, `c3` = `log2FoldChange`, `c6` = `pvalue`, `c7` = `padj`)
- Reference annotation `genomic.gtf` (`GCF_000498675.1`, datatype `gtf`)
- Uncompressed reference genome `genomic.fna` (`GCF_000498675.1`, datatype `fasta`)

To avoid redundant runs that produce identical files, we split the workflow into shared and individual steps:

- **Run once (Hoàng):** DEG FASTA extraction (Step 1), local FASTA cleanup, and `blastp` functional annotation (Step 2). One shared annotation keeps gene IDs and sequence headers consistent across all four members.
- **Shared decision (all four members):** Selecting the upregulated and downregulated protein targets for modeling (Step 3).
- **Run separately (all four members):** AlphaFold 3 Server predictions (Step 4) and PyMOL 3D visualization (Step 5), because AlphaFold 3 uses stochastic sampling and PyMOL interpretation is individual work.

## 2.2 Stage A: DEG FASTA Extraction and Functional Annotation

### 2.2.1 Filter DESeq2 Results to 111 DEGs (Step 9a)

We ran **Filter data on any column using simple expressions** (`Filter1`) on the raw `DESeq2` output table with `0` header lines skipped and the expression:

```text
c7 < 0.05 and (c3 > 2 or c3 < -2)
```

![Figure 2. Galaxy Step 9a parameters for filtering the raw DESeq2 output to 111 significant DEGs.](../report-02/screenshots/step-9a_filter-deseq2-111-degs.png)

Why:
- **Raw Galaxy `DESeq2` table has no header row**, so skipping `0` lines keeps the first gene record. (Our local exported table, `group-04_deseq2_significant.tsv`, has a header row and shifted columns: `444` rows total, filtered with `c11 < 0.05` and `|c7| >= 2`.)
- `padj < 0.05` and `|log2FC| > 2` matches the executed Galaxy filter in Figure 2 (at least a 4-fold change in expression after Benjamini–Hochberg correction; no gene has exact `|log2FC| == 2.0`, so `>` and `>=` both yield 111 DEGs): `87` upregulated and `24` downregulated. By biotype, these include `101` `protein_coding` genes, `7` `pseudogene` records, and `3` `tRNA` genes.

### 2.2.2 Filter `genomic.gtf` to `CDS` Features (Step 9b)

We ran `Filter1` on `genomic.gtf` (`0` header lines skipped) with the condition:

```text
c3 == "CDS"
```

![Figure 3. Galaxy Step 9b parameters for retaining CDS features from genomic.gtf.](../report-02/screenshots/step-9b_filter-gtf-cds.png)

Why:
- Report 1 used `featureCounts` on `gene` features, which works for read counting but fails in `gffread` because `gene` rows do not define translatable coding coordinates. Filtering to `CDS` outputs `1,720` rows (`1,715` unique `gene_id` values), retains coding sequences for protein translation, and removes the `3` non-coding `tRNA` genes automatically.
- We kept the output datatype as `gtf` so the next tool could parse its attribute column.

### 2.2.3 Filter `CDS` Rows by DEG Locus Tags (Step 9c)

We ran **Filter GTF data by attribute values_list** using `Step9b_CDS_only.gtf` as the GTF input, `Step9a_DESeq2_111_DEGs.tsv` as the value list, and `gene_id` as the attribute name.

![Figure 4. Galaxy Step 9c parameters for subsetting CDS rows to the 111 DEG locus tags.](../report-02/screenshots/step-9c_filter-gtf-by-deg-ids.png)

Why:
- Matching on `gene_id` joins column 1 (`T285_RS*`) of the filtered DEG list directly to the RefSeq GTF attributes. The output (`Step9c_DEGs_108_CDS.gtf`) contains 108 CDS rows: `101` `protein_coding` genes and `7` `pseudogene` records.

### 2.2.4 Protein FASTA Extraction with `gffread` (Step 9d)

We extracted translated protein sequences from `Step9c_DEGs_108_CDS.gtf` using **`gffread` (`2.2.1.4+galaxy0`)** on `usegalaxy.eu` with `genomic.fna` selected from history as the reference genome. Unlike the `bedtools getfasta` step used for `blastx` in the course guide, `gffread` outputs translated amino acid sequences directly for `blastp` and AlphaFold 3, reverse-complements minus-strand genes automatically, and keeps transcript IDs in the FASTA headers.

![Figure 5. Galaxy Step 9d (part 1): gffread input GTF and optional feature filters.](../report-02/screenshots/step-9d_gffread-params-01.png)

![Figure 6. Galaxy Step 9d (part 2): gffread reference genome selection and protein FASTA output option (-y).](../report-02/screenshots/step-9d_gffread-params-02.png)

![Figure 7. Galaxy Step 9d (part 3): remaining gffread output settings.](../report-02/screenshots/step-9d_gffread-params-03.png)

Why:
- **Reference genome set to `From your history` (`genomic.fna`):** `gffread` only shows its FASTA output checkboxes after a reference genome is supplied. Before running the tool, we verified `genomic.fna` had the `fasta` datatype (not `tabular`).
- **Option `-y` selected:** writes translated protein sequences directly from each `CDS` record for downstream `blastp`.
- **Option `-U` left unchecked:** `-U` discards single-exon transcripts. Bacterial coding sequences have no introns, so checking `-U` would drop every sequence.
- **Transcript merging set to `none`:** preserves one output record per `CDS` entry.
- **`--no-pseudo` left unchecked:** we kept all `108` records in the raw Galaxy download (`degs_108_proteins.faa`) and filtered pseudogenes locally in Python so the cleanup steps are logged and auditable.

### 2.2.5 Post-Download FASTA Cleanup (`clean_deg_proteins.py`)

Raw `gffread` output on bacterial RefSeq GTF files has three quirks that break or confuse downstream `blastp` and AlphaFold 3 runs. After renaming Galaxy's download from `degs_108_proteins.faa.fasta` to `degs_108_proteins.faa`, we ran `group-project/report-02/scripts/clean_deg_proteins.py` (`uv run python3`):

1. **Header remapping:** Galaxy labels records as `unassigned_transcript_*`. The script cross-references `genomic.gtf` to rewrite each header as `T285_RS* WP_* <product> [old_id=...]`.
2. **Pseudogene removal:** Drops the `7` `pseudogene` records (`T285_RS04510`, `T285_RS04650`, `T285_RS04930`, `T285_RS09035`, `T285_RS09085`, `T285_RS09260`, `T285_RS09270`) and removes all `86` internal `.` stop codons.
3. **Alternative start codon correction:** `gffread` translates using standard genetic code 1 instead of bacterial genetic code 11, so `GTG`, `TTG`, and `ATT` start codons appear as `V`, `L`, or `I`. The script converts these `11` start residues (including `T285_RS04560` and `T285_RS04580`) to initiator methionine (`M`).

The script asserts exact input/output counts (`108` input → `101` `protein_coding` output) and standard 20-letter amino acid composition with zero internal or trailing stop symbols. The final shared file, `degs_101_proteins.faa`, totals 39,320 aa (range `41–1,204` aa, median `325` aa).

### 2.2.6 Homology Search with NCBI Web `blastp` (`ClusteredNR`)

We skipped Blast2GO Basic against full NCBI `nr` because its public queue takes hours, and submitted `degs_101_proteins.faa` directly to NCBI web `blastp` (`RID: JHD73FCD014`). At `39,320` aa total, the query fits well below NCBI's `100,000` aa upload limit. An initial attempt against full `nr` (`RID: JHCRN0NE014`) failed with a CPU usage limit error, so we switched to `ClusteredNR (clustered_nr)`. We also ran `UniProtKB/Swiss-Prot` (`RID: JHDA702K014`) as a smaller curated reference.

![Figure 8. NCBI web blastp query upload and database selection (ClusteredNR).](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-params-01.png)

![Figure 9. NCBI web blastp algorithm, scoring, and filtering parameters.](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-params-02.png)

Why these parameters:
- **`ClusteredNR (clustered_nr)`:** groups near-identical proteins into representative clusters so all `101` queries finish without hitting the CPU limit, while keeping *Lactobacillus* coverage (`101/101` hits; `swissprot` matched only `72/101` and missed specialized transporters such as `T285_RS00300`).
- **Max target sequences = `50`:** BLAST+ applies early-stopping heuristics when `max_target_seqs` is set to `1`, which can return a suboptimal hit. Keeping `50` targets per query lets us download the full Hit Table (`degs_vs_ncbi_clustered_nr.csv`, `6,113` rows) and sort post-hoc by lowest `evalue` and highest `bitscore` (`degs_clustered_nr_top_hits.tsv`).
- **Expect threshold = `1e-5`:** filters out weak random alignments while retaining homologous bacterial enzymes and transporters.
- **Word size = `5`, `BLOSUM62`, Gap Costs `11 / 1`, Conditional compositional score matrix adjustment, Short queries enabled:** standard sensitive settings for medium-divergence bacterial protein searches without low-complexity masking (`Filter` unchecked).

![Figure 10. Example ClusteredNR blastp result for T285_RS00300 (conjugated bile salt MFS transporter), which had no hit in UniProtKB/Swiss-Prot.](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs00300.png)

![Figure 11. ClusteredNR blastp result for the selected upregulated target T285_RS04560 (phosphomevalonate kinase).](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs04560.png)

![Figure 12. ClusteredNR blastp result for the selected downregulated target T285_RS02655 (C1 family peptidase).](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs02655.png)

For Gene Ontology (GO) charts, the top-hit RefSeq accessions (`WP_*`) from `degs_clustered_nr_top_hits.tsv` (alongside the `69` unique UniProt accessions from the `swissprot` backup run, `top_hit_uniprot_accessions.txt`) can be mapped to Biological Process (BP), Molecular Function (MF), and Cellular Component (CC) terms via UniProt ID Mapping and plotted in R (`mamba run -n ngs Rscript`). Unmapped proteins can be checked against `Ontology_term` tags in `genomic.gtf` or eggNOG-mapper web.

### 2.2.7 Target Gene Selection

From the `101` annotated DEGs, we picked one upregulated and one downregulated compact soluble enzyme for 3D modeling:

| Direction | Locus Tag | RefSeq Protein ID | Length (aa) | `log2FC` | `padj` | Product | `ClusteredNR` Top Hit |
| :---: | :--- | :--- | ---: | ---: | ---: | :--- | :--- |
| Up | `T285_RS04560` | `WP_011162036.1` | 357 | +3.26 | `2.54e-176` | Phosphomevalonate kinase | `WP_094495981.1` (96.4% id, `E = 0.0`) |
| Down | `T285_RS02655` | `WP_023599350.1` | 441 | -2.11 | `1.08e-155` | C1 family peptidase | `WP_300591902.1` (99.3% id, `E = 0.0`) |

Why these two:
- Both proteins are annotated as water-soluble enzymes, not membrane proteins. APBS assumes a water-like environment when mapping surface charge, so soluble proteins avoid membrane artifacts and give cleaner electrostatic maps across AlphaFold 3 predictions.
- We skipped the top-ranked upregulated gene, `addA` (`T285_RS04580`, `1,204` aa), because its length slows down AlphaFold 3 and APBS runs.
- `T285_RS04560` sits inside a group of four neighboring lipid-synthesis genes (`T285_RS04555`–`T285_RS04570`) that are all upregulated together (`+3.1` to `+3.4` $\log_2\text{FC}$). These genes make building blocks for adjusting and repairing the cell membrane under bile stress. Among downregulated soluble enzymes, `T285_RS02655` has the lowest `padj` (strongest statistical support).
- If we have leftover server quota, our backup targets are `T285_RS04630` (`recU`, `203` aa, `+3.66`) and `T285_RS01215` (zinc-binding alcohol dehydrogenase, `341` aa, `-2.90`).

## 2.3 Stage B: 3D Structure Prediction and PyMOL Visualization (All Four Members)

### 2.3.1 AlphaFold 3 Server (All Four Members)

Each member submits the exact `M`-start sequences for `T285_RS04560` (`357` aa) and `T285_RS02655` (`441` aa) from `degs_101_proteins.faa` to the AlphaFold Server (`https://alphafoldserver.com/`). Proteins are modeled as monomers unless a required ligand or oligomeric state is specified. From each downloaded archive (`model_0.cif` and `summary_confidences_0.json`), we record:

- **Global `pTM`** (`> 0.5` indicates a similar overall fold; `> 0.7` is our working cutoff) and **`ipTM`** (reported as `N/A` for monomers)
- **Mean and range `pLDDT`** (`> 90` very high, `70–90` confident, `50–70` low, `< 50` likely disordered)
- **PAE plot** to separate rigid domains from flexible loops or linkers
- **Random seed** across members to compare run-to-run consistency

### 2.3.2 Four-View PyMOL Analysis on AlphaFold 3 Models

Each member opens their own `model_0.cif` in PyMOL and captures images of four views:

1. **Secondary structure:** cartoon view colored by secondary structure (`by ss`) to show $\alpha$-helices, $\beta$-sheets, and loops.
2. **Hydrophobicity:** surface colored with `color_h.py` using the Eisenberg (1984) normalized consensus hydrophobicity scale to tell hydrophobic patches apart from polar regions.
3. **Electrostatic potential:** surface charge calculated with the APBS Electrostatics plugin (`pdb2pqr` + `apbs`) to show negatively charged (red), neutral (white), and positively charged (blue) regions.
4. **Polar contacts / H-bonds:** sticks displayed for a selected active-site pocket or stabilizing loop, with dashed yellow hydrogen bonds and distance labels (Å) generated via `find → polar contacts`.
