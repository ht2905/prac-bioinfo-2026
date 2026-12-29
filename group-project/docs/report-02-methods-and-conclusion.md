# 2. Materials and Methods

This section continues directly from the RNA-seq differential expression workflow in Report 1 (`PRJNA964723`, RefSeq `GCF_000498675.1`). Figure 1 summarizes the five-step pipeline from DEG filtering through functional annotation, 3D structure prediction, and PyMOL visualization.

![Figure 1. End-to-end Group 04 workflow for Lab Report 2, showing execution modes across the four group members.](figures/generated/report_02_pipeline.png)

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

Running Blast2GO Basic as taught in class would take hours to days over the public queue for full NCBI `nr`, so we used NCBI web `blastp` paired with Python GO mapping scripts instead. We submitted `degs_101_proteins.faa` (`39,320` aa total, well under NCBI's `100,000` aa upload limit) directly to NCBI web `blastp` (`RID: JHD73FCD014`). An initial attempt against full `nr` (`RID: JHCRN0NE014`) failed with a CPU usage limit error, so we switched to `ClusteredNR (clustered_nr)`.

![Figure 8. NCBI web blastp query upload and database selection (ClusteredNR).](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-params-01.png)

![Figure 9. NCBI web blastp algorithm, scoring, and filtering parameters.](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-params-02.png)

Why these parameters:
- **`ClusteredNR (clustered_nr)`:** groups near-identical proteins into representative clusters so all `101` queries finish without hitting the CPU limit, while keeping *Lactobacillus* coverage (`101/101` hits, including specialized transporters such as `T285_RS00300`).
- **Max target sequences = `50`:** BLAST+ applies early-stopping heuristics when `max_target_seqs` is set to `1`, which can return a suboptimal hit. Keeping `50` targets per query lets us download the full Hit Table (`degs_vs_ncbi_clustered_nr.csv`, `6,113` rows) and sort post-hoc by lowest `evalue` and highest `bitscore` (`degs_clustered_nr_top_hits.tsv`).
- **Expect threshold = `1e-5`:** filters out weak random alignments while retaining homologous bacterial enzymes and transporters.
- **Word size = `5`, `BLOSUM62`, Gap Costs `11 / 1`, Conditional compositional score matrix adjustment, Short queries enabled:** standard sensitive settings for medium-divergence bacterial protein searches without low-complexity masking (`Filter` unchecked).

![Figure 10. Example ClusteredNR blastp result for T285_RS00300 (conjugated bile salt MFS transporter).](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs00300.png)

![Figure 11. ClusteredNR blastp result for the selected upregulated target T285_RS04560 (phosphomevalonate kinase).](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs04560.png)

![Figure 12. ClusteredNR blastp result for the selected downregulated target T285_RS02655 (C1 family peptidase).](../report-02/screenshots/step-2_ncbi-blastp-clustered-nr-results-rs02655.png)

### 2.2.7 Gene Ontology Mapping and Interpretation

To summarize the roles of our `101` differentially expressed proteins, we used two short Python scripts (published as a [GitHub Gist](https://gist.github.com/ht2905/da477d1a84e35e1af25ea06d6f24a4e1)) to pull Gene Ontology (GO) terms from UniProt and plot them:

1. **`fetch_uniprot_go.py`** looks up the `101` RefSeq protein IDs (`WP_*`) from `ClusteredNR` in UniProt and saves the results to `uniprot_go_refseq.tsv`. It matched **`93/101`** proteins (`87` *L. johnsonii* N6.2, `5` *L. johnsonii* La1/NCC 533, and `1` *L. johnsonii*; `88` unreviewed TrEMBL and `5` reviewed Swiss-Prot entries). Of those `93`, **`71`** had at least one GO term across Biological Process (`43`), Molecular Function (`68`), and Cellular Component (`51`), while `8` had no UniProt entry.
2. **`plot_go_summary.py`** plots the top 10 terms for Biological Process, Molecular Function, and Cellular Component as horizontal bar charts (`go_bp_mf_cc_refseq.png` and `go_bp_mf_cc_refseq.pdf`). It hides one misleading Cellular Component label from the plot without touching the raw table: *outer membrane-bounded periplasmic space* (`GO:0030288`), inherited from penicillin-binding protein 1A (`WP_023599601.1`), which does not fit a Gram-positive bacterium like *L. johnsonii*.

![Figure 13. Top 10 Gene Ontology terms across Biological Process, Molecular Function, and Cellular Component for the 93/101 RefSeq protein DEGs mapped to UniProt (71 with GO annotations).](../report-02/figures/generated/go_bp_mf_cc_refseq.png)

Out of the 101 protein-coding DEGs, 93 matched an entry in UniProt and 71 had at least one Gene Ontology (GO) label. Those labels split the proteins into three questions: what pathway they work in (Biological Process), what job the protein itself does (Molecular Function), and where it sits in the cell (Cellular Component).

In the **Biological Process** panel (43 annotated proteins), the largest cluster covers making pyrimidine DNA/RNA building blocks: 7 proteins are involved in `'de novo' UMP biosynthetic process`, 3 in `'de novo' pyrimidine nucleobase biosynthetic process`, and 3 in `L-glutamine metabolic process` (glutamine donates nitrogen for those same reactions). Two other small groups stand out under bile stress. Three proteins sit in the mevalonate pathway (`isopentenyl diphosphate biosynthetic process`), which makes building blocks used in bacterial cell wall and membrane maintenance, and our upregulated target `T285_RS04560` (phosphomevalonate kinase) is part of that pathway. Four entries cover DNA repair and recombination (2 in double-strand break repair via homologous recombination and 2 in DNA recombination), which fits with bile salts damaging DNA inside the cell.

In the **Molecular Function** panel (68 proteins), the top two labels are `ATP binding` (18 proteins) and `transmembrane transporter activity` (11 proteins). In plain terms, many of the changing genes are energy-using enzymes or membrane pumps and carriers that move molecules in and out of the cell, including bile-salt efflux and nutrient transport. Below those, `DNA binding` (6), `RNA binding` (5), and `nucleic acid binding` (3) point to gene regulation, translation, and DNA repair. Smaller counts cover metal cofactors (`magnesium ion binding`, 4; `zinc ion binding`, 3), redox reactions (`oxidoreductase activity`, 3), `ATP hydrolysis activity` (3), and protein-cutting enzymes (`catalytic activity, acting on a protein`, 3).

In the **Cellular Component** panel (51 proteins), most mapped proteins sit inside the cell (`cytoplasm`, 17; `cytosol`, 13) or inside the cell membrane (`plasma membrane`, 15), with smaller counts in membrane complexes (`membrane protein complex`, 2; `ABC transporter complex`, 1). That split matches the Molecular Function chart: *L. johnsonii* N6.2 is adjusting both its internal metabolic pathways and the membrane proteins that form its barrier against bile salts. We also hid one incorrect automated label from the chart (`outer membrane-bounded periplasmic space`, `GO:0030288`), because *L. johnsonii* is Gram-positive and has no outer membrane.

### 2.2.8 Target Gene Selection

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

### 2.3.1 AlphaFold 3 Server and Model Checks (All Four Members)

Each member submitted the exact `M`-start sequences for `T285_RS04560` (`357` aa) and `T285_RS02655` (`441` aa) from `degs_101_proteins.faa` to the AlphaFold Server (`https://alphafoldserver.com/`). Both proteins were modeled as single chains (monomers).

From each member's top-ranked prediction (`model_0.cif` and its confidence report), we checked five numbers to see how trustworthy and repeatable the models were:

- **`pTM` (overall fold score, 0–1):** scores above `0.7` mean the overall 3D shape is reliable (`ipTM` applies only to multi-chain complexes, so it is `N/A` here).
- **`pLDDT` (per-residue confidence, 0–100):** scores of `90+` are very high, `70–90` are confident, and scores below `50` usually mark flexible ends or loops.
- **`PAE` (predicted position error, Å):** lower values mean different parts of the protein sit at reliable distances from one another.
- **Clashes and random seed:** `0` clashes means no atoms overlapped, and each member got a different random seed so the four runs were independent.
- **RMSD vs. Hoàng (Å):** measures how closely each teammate's 3D structure overlaps Hoàng's reference model in PyMOL (`0 Å` is identical).

All four independent runs per protein produced nearly the same structure, with zero atomic clashes (`0.070–0.164 Å` in PyMOL's default alignment, and `0.162–0.394 Å` when forcing every backbone carbon into the calculation):

| Protein | Member | Random Seed | `pTM` | `pLDDT` Mean (Range) | Residues `≥ 90` / `≥ 70` | `PAE` Mean / Max (Å) | RMSD vs. Hoàng (Å) |
| :--- | :--- | ---: | ---: | :---: | :---: | :---: | ---: |
| `T285_RS04560` (`357` aa) | Hoàng | `337968029` | 0.90 | 91.13 (43.22–98.42) | 257 / 347 | 5.15 / 25.70 | ref |
| `T285_RS04560` (`357` aa) | Ánh Trúc | `1272320729` | 0.89 | 91.24 (44.12–98.32) | 255 / 347 | 5.31 / 24.90 | 0.071 |
| `T285_RS04560` (`357` aa) | Đông Trúc | `738994824` | 0.88 | 90.68 (42.92–98.26) | 250 / 347 | 5.92 / 25.90 | 0.070 |
| `T285_RS04560` (`357` aa) | Ý Nhi | `808600884` | 0.90 | 90.94 (41.52–98.36) | 255 / 347 | 5.38 / 26.00 | 0.103 |
| `T285_RS02655` (`441` aa) | Hoàng | `66612644` | 0.95 | 96.91 (43.68–98.99) | 427 / 438 | 3.01 / 27.80 | ref |
| `T285_RS02655` (`441` aa) | Ánh Trúc | `404256346` | 0.95 | 96.68 (39.88–98.99) | 426 / 438 | 3.05 / 28.10 | 0.151 |
| `T285_RS02655` (`441` aa) | Đông Trúc | `453204874` | 0.95 | 96.65 (34.88–98.99) | 425 / 437 | 3.05 / 28.90 | 0.124 |
| `T285_RS02655` (`441` aa) | Ý Nhi | `2059734944` | 0.95 | 96.57 (40.28–98.99) | 421 / 436 | 3.05 / 28.50 | 0.164 |

### 2.3.2 Four-View PyMOL Analysis on AlphaFold 3 Models

We used a short script (`group-project/report-02/scripts/render_pymol_views.py`) to draw consistent PyMOL views from the saved models (`14` PNGs in `group-project/report-02/pymol/`: all four views for Hoàng, plus matching polar-contact close-ups for Ánh Trúc, Đông Trúc, and Ý Nhi):

1. **Secondary structure:** cartoon view coloring α-helices (blue), β-sheets (amber), and loops (grey).
2. **Hydrophobicity:** surface colored on the Eisenberg (1984) scale from polar, water-loving patches (teal) to hydrophobic, water-fearing patches (ochre).
3. **Electrostatic potential:** surface charge calculated at pH `7.0` with `pdb2pqr` and `apbs` under salt-water conditions, colored from negative (red) through neutral (white) to positive (blue) on a fixed `-10` to `+10` scale.
4. **Polar contacts / H-bonds:** close-up of a short motif (`Asn265–Asn268` in `T285_RS04560`; `Asp371–Asp374` in `T285_RS02655`) and neighboring atoms within `3.3 Å`, showing dashed yellow hydrogen bonds and their average distance. Teammate models were rotated onto Hoàng's reference first so every panel shares the same camera angle.

# 4. Conclusion

Starting from the 111 differentially expressed genes identified in Report 1 (`PRJNA964723`; 87 upregulated and 24 downregulated at `padj < 0.05` and `|log2FC| > 2`), we filtered out 3 tRNA genes and 7 pseudogenes to recover 101 clean, full-length `protein_coding` sequences (39,320 aa total) for downstream annotation. Using NCBI web `blastp` against `ClusteredNR` (`RID: JHD73FCD014`) returned homologous hits for all 101 proteins, and mapping their RefSeq accessions through UniProt linked 93 proteins to database entries (71 with Gene Ontology terms across Biological Process, Molecular Function, and Cellular Component). This workflow gave us a practical, reproducible alternative to Blast2GO Basic while keeping full Lactobacillus coverage.

From the annotated list, we modeled two compact, water-soluble enzymes in AlphaFold 3 across all four group members: the upregulated phosphomevalonate kinase `T285_RS04560` (357 aa, `+3.26` $\log_2\text{FC}$, part of a co-upregulated four-gene mevalonate-pathway cluster linked to membrane lipid precursor synthesis under bile stress) and the downregulated C1 family peptidase `T285_RS02655` (441 aa, `-2.11` $\log_2\text{FC}$). All eight independent monomer predictions showed high confidence (`pTM` `0.88–0.90` for `T285_RS04560` and `0.95` for `T285_RS02655`), zero atomic clashes, and tight backbone agreement (`0.070–0.164 Å` RMSD in PyMOL's default alignment against Hoàng's reference). Visualizing secondary structure, hydrophobicity, electrostatic surface potential, and polar contacts in PyMOL completed the link from differential transcript expression to 3D protein structure. Overall, these findings support the idea that *L. johnsonii* N6.2 responds to bile stress by remodeling pathways that help maintain cell envelope integrity while dialing down selected proteolytic functions.
