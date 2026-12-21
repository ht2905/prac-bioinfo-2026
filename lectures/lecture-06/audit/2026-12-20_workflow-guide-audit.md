# Audit — `lectures/lecture-06/workflow-guide.md`

- **Date:** 2026-12-20
- **Target:** [workflow-guide.md](../workflow-guide.md) (lines 1–289)
- **Overall verdict:** No blocking pipeline errors found; **4 medium/high risks** and **1 low-severity gap** identified (primarily one falsified QC/biotype interpretation, Galaxy tool parameter/UI drift that could shift `DESeq2` columns, and mixed denominators/units).

---

## Findings (Ranked)

### 1. `[Risk | High]` Overrepresented sequences & GC flag misattributed to rRNA
- **Location:** [workflow-guide.md:70](../workflow-guide.md#L70) (and context at [workflow-guide.md:59](../workflow-guide.md#L59))
- **Confidence:** High (empirically verified against `genomic.fna`, `genomic.gtf`, MultiQC data, and `.scratch/l06_strand/fc_s2.txt`)
- **Problem:** Line 70 attributes the `per_sequence_gc_content` warnings/fails to *"likely abundant rRNA/stress transcripts"*, and line 59 notes `-t CDS` loses `30,835` more fragments than `-t gene` (`34,342 - 3,507`) without identifying what those reads actually are.
- **Evidence:**
  - Exact genome mapping of all 20 entries in [fastqc_top_overrepresented_sequences_table.txt](../work/qc/l06_multiqc_report_data/fastqc_top_overrepresented_sequences_table.txt) against `GCF_000005845.2_ASM584v2_genomic.fna`:
    - **18 / 20** map to **`ssrA` (`b2621`, `gene_biotype "other"`, tmRNA)**
    - **2 / 20** map to **`rnpB` (`b3123`, `gene_biotype "ncRNA"`, RNase P catalytic RNA component)**
    - **0 / 20** map to rRNA
  - Biotype breakdown of all `187,709` assigned fragments in `.scratch/l06_strand/fc_s2.txt`:
    - `protein_coding`: `156,648` (`83.45%`)
    - `other` (**`ssrA` only**): `23,543` (`12.54%`)
    - `ncRNA` (`rnpB` = `4,120`, `csrB` = `1,294`, etc.): `5,955` (`3.17%`)
    - `pseudogene`: `1,471` (`0.78%`)
    - `tRNA`: `89` (`0.05%`)
    - **`rRNA`: `3` (`0.00%`)**
- **Fix:** Replace *"likely abundant rRNA/stress transcripts"* with *"abundant non-coding RNAs that remain after rRNA depletion — predominantly tmRNA (`ssrA`, `b2621`, 12.54% of assigned fragments) and RNase P RNA (`rnpB`, `b3123`, 2.19%), while rRNA is 0.00%."* Also warn that `-t gene` includes `ssrA`, `ncRNA`, `tRNA`, `rRNA`, and `pseudogene` rows inside `DESeq2`, so verify whether `ssrA` dominates the top-DEG list or library-size normalization.

### 2. `[Risk | Medium]` Missing `DESeq2` LFC-shrinkage warning & Galaxy UI label drift
- **Location:** [workflow-guide.md:140-156](../workflow-guide.md#L140-L156), [workflow-guide.md:187-206](../workflow-guide.md#L187-L206), [workflow-guide.md:235](../workflow-guide.md#L235)
- **Confidence:** High (checked against cached Galaxy tool schemas in `.scratch/galaxy-schemas-summary.txt` and `iuc/deseq2` documentation)
- **Problems:**
  - **`DESeq2` (`deseq2 2.11.40.8+galaxy6`):** The guide refers to *"Output normalized counts table: Yes"* and *"Generate plots for visualizing the analysis results: Yes"*, whereas in Galaxy those are multi-select items under **Output options** (`normCounts`, `pdf`, etc.). More importantly, it does not state to keep **`lfc_shrinkage_type = none`** (default). Enabling `apeglm` or `ashr` drops the Wald `stat` column, shifting `pvalue`/`padj` from `c6`/`c7` to `c5`/`c6` and silently breaking the `c7 < 0.05` Filter1 expression and Volcano Plot column settings.
  - **`Annotate DESeq2/DEXSeq` (`deg_annotate 1.1.0+galaxy1`):** Lists *"Input format: GTF"*, whereas the schema uses **`mode = degseq` / `dexseq`**. Also leaves **`gff_feature_attribute = gene_id`** unstated, and line 235 does not explicitly name the appended `gene` column as **`c8`**.
  - **`HISAT2` (`hisat2 2.2.3+galaxy1`):** `--no-spliced-alignment` is nested under **Spliced alignment options → Advanced options → Disable spliced alignment** (defaults to off). When enabled, `maxins` defaults to `500` (appropriate for the observed `226 bp` insert-size peak, worth noting).
  - **`Trimmomatic` (`trimmomatic 0.41+galaxy0`):** `ILLUMINACLIP` has two additional Galaxy defaults beyond `2:30:10` (`min_adapter_len = 8`, `keep_both_reads = True`).
- **Fix:** Update the Galaxy UI labels to match the current tool forms, explicitly note `lfc_shrinkage_type = none` and `header_lines = 0` for `Filter1`, and specify `c8` as the appended `gene` symbol column for `Volcano Plot`.

### 3. `[Risk | Medium]` Mixed denominators in strandedness table & binary/decimal size units
- **Location:** [workflow-guide.md:20](../workflow-guide.md#L20), [workflow-guide.md:58](../workflow-guide.md#L58)
- **Confidence:** High (arithmetic verified directly from `.scratch/l06_strand/fc_*.summary` and FASTQ byte sizes)
- **Problems:**
  - **Line 58 (`featureCounts` strandedness):** Reports `-s 1`: `5,251` (`2.6%`) and `-s 2`: `187,709` (`97.3% strand specificity`). These use **two different denominators** in the same cell:
    - `5,251 / 203,571 = 2.58%` (fraction of *all* fragments, incl. unmapped/multi-mapped/ambiguous/NoFeatures)
    - `187,709 / (187,709 + 5,251) = 97.28%` (strand specificity among *strand-assigned* fragments)
    - Total MultiQC `Assigned %` for `-s 2` is **`187,709 / 203,571 = 92.21%`** (which matches Step 5's `~90–94%`).
  - **Line 20 (file size units):** States `~5.86 GB total gzipped` (decimal: `5,865,372,598` bytes = **`5.46 GiB`** binary), while the table immediately below reports per-file sizes in binary **`MiB`**.
- **Fix:** Report both `Assigned %` (`92.2%`) and strand-specificity ratio (`97.3%` sense/antisense) explicitly in line 58, and label line 20 as `5.86 GB (5.46 GiB)`.

### 4. `[Risk | Medium]` Incomplete `AlphaFold3` confidence bands & missing oligomeric/scale caveats
- **Location:** [workflow-guide.md:247](../workflow-guide.md#L247), [workflow-guide.md:257-258](../workflow-guide.md#L257-L258), [workflow-guide.md:273](../workflow-guide.md#L273)
- **Confidence:** High
- **Problems:**
  - Line 257 writes `pTM > 0.7 = reliable global fold` without noting that standard AlphaFold/AF3 interpretation treats `pTM > 0.5` as indicative of a likely correct overall fold (`> 0.8` high confidence); `> 0.7` is a conservative working cutoff rather than an official threshold.
  - Line 258 omits the **`50–70` low-confidence `pLDDT` band** (lists only `> 90`, `70–90`, `< 50`).
  - Line 247 suggests predicting `recA` or `sulA` as monomers; in vivo, `recA` forms ATP/ssDNA-bound helical filaments and `sulA` acts as a dimer/complex with FtsZ, so students should explicitly document the monomer assumption when analyzing predicted interfaces/active sites.
  - Line 273 cites [color_h.py](../../lecture-02-03/scripts/color_h.py) without mentioning it uses the **Eisenberg (1984) normalized consensus hydrophobicity scale** (not Kyte–Doolittle), which should be stated in the PyMOL figure caption.
- **Fix:** Add the `50–70` `pLDDT` band, clarify the `pTM` threshold convention, mention documenting native oligomerization/cofactors, and name the Eisenberg scale for `color_h.py`.

### 5. `[Risk | Low]` Minor omission of `per_base_sequence_content` status breakdown
- **Location:** [workflow-guide.md:72-85](../workflow-guide.md#L72-L85)
- **Confidence:** High
- **Problem:** The prose at line 69 correctly notes `per_base_sequence_content` is `warn`/`fail`, but the 12-row summary table omits that column (`SRR22578513_1` and `SRR22578514_1` are `warn`; the remaining 10 files are `fail`).
- **Fix:** Optionally add a `Per-Base Content` column to the summary table if citing per-file statuses in the report.

---

## Verified / Clean Checks

- **Experimental design & solvent pairing:** `PRJNA910221` / `GSE220559`, Mitomycin C is dissolved in sterile double-distilled water in *Microbiology Spectrum* (`10.1128/spectrum.00317-23`), so `mmc` vs. `water` is valid.
- **Sample table (`workflow-guide.md:22-30`):** All 6 `SRR` ↔ `GSM` ↔ condition ↔ replicate ↔ read pair ↔ total base mappings match the ENA API (`filereport?accession=PRJNA910221`).
- **`work/srr-list.txt` & `01_fetch_ena.sh`:** Exact 6 SRR accessions match `chosen-srr.md`.
- **Reference genome (`GCF_000005845.2`):** Verified locally — `4,641,652 bp`, GC `50.79%`, `NC_000913.3`; `genomic.gtf` contains `4,651` `gene`, `4,340` `CDS`, `216` `exon` features, with `4,651/4,651` having both `gene_id` and `gene` attributes.
- **SOS gene coordinates/IDs:** All 6 table entries match `genomic.gtf` (`b2699 recA`, `b4043 lexA`, `b0958 sulA`, `b0231 dinB`, `b1184 umuC`, `b1183 umuD`).
- **FastQC / MultiQC table (`workflow-guide.md:72-85`):** All `%GC`, `% Unique` (`total_deduplicated_percentage`), and pass/warn/fail statuses match `multiqc_fastqc.txt` exactly.
- **`HISAT2` & `fastp` subset checks:** `.scratch/l06_strand/hisat2.log` confirms `98.95%` overall alignment (`96.59%` concordant unique, `1.18%` concordant multi, `2.23%` discordant/unmapped). Re-running `fastp --detect_adapter_for_pe` on the first 200k read pairs of `SRR22578513` reproduced both TruSeq adapter sequences, `9,492` adapter-trimmed reads, `399,290/400,000` (`99.82%`) passed, `16.71%` duplication rate, and `226 bp` insert-size peak.
- **Slide deliverables (`slides.pdf`):** All Slide 4 research questions and Slide 5 deliverables are covered.
- **`color_h.py` path:** `lectures/lecture-02-03/scripts/color_h.py` exists and defines `color_h`.
