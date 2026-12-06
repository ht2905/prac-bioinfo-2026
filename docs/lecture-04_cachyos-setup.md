# Lecture 04 Preparation — CachyOS Setup Guide

This guide translates the steps in [lecture-04_preparation.pdf](../references/lecture-04_preparation.pdf) into exact commands for your CachyOS laptop (KDE Plasma on Wayland, with `miniforge3` environments `ngs` and `sbvs`).

## Current Status on This Machine

| Part | Tool / Task | Status on CachyOS | Action Needed |
| --- | --- | --- | --- |
| **Part 1** | Extract DEGs FASTA (`bedtools getfasta`) | `bedtools v2.31.1` installed in `mamba` env `ngs` | Run the CLI pipeline below (or run in Galaxy if your history is there) |
| **Part 2** | Blast2GO Basic 6.0 | Not installed | Download Linux `.sh` installer, register, and install to `~/Blast2GO` |
| **Part 3** | MODELLER | `MODELLER 10.8` installed in `mamba` env `sbvs` | Register with student email and paste license key into `config.py` |
| **Part 4** | PyMOL | `PyMOL 3.1.0 Open-Source` installed in `mamba` env `sbvs` | Ready to launch (use `QT_QPA_PLATFORM=xcb` if the 3D viewport is blank) |

---

## Part 1: Extract DEGs FASTA

In the PDF, Part 1 uses four Galaxy steps to turn a `DESeq2` result table, a genome annotation (`GTF`), and a reference genome (`FASTA`) into a FASTA file of differentially expressed coding sequences.

> [!NOTE]
> If your `DESeq2` output, GTF, and genome FASTA are already in a Galaxy history, you can follow the four Galaxy screenshots directly and download the final `bedtools getfasta` FASTA. If you are working locally on CachyOS, the four steps below reproduce the exact same workflow with `awk` and `bedtools v2.31.1` (the same version shown in the PDF).

### Galaxy-to-CLI Mapping

1. **Filter `DESeq2` results** (`c7 < 0.05` and `(c3 > 2 or c3 < -2)`): keeps statistically significant genes with $\text{padj} < 0.05$ and $|\log_2\text{FC}| > 2$ (more than 4-fold up- or down-regulated).
   - Galaxy `DESeq2` tabular output has **no header** and 7 columns: `c1` = gene ID, `c2` = baseMean, `c3` = $\log_2\text{FC}$, `c4` = lfcSE, `c5` = stat, `c6` = pvalue, `c7` = padj.
2. **Filter GTF by feature type** (`c3 == "CDS"`): keeps only coding sequence intervals (use `"exon"` or `"gene"` instead if that matches your `featureCounts` setting).
3. **Filter GTF by `gene_id` list**: keeps only GTF rows whose `gene_id` attribute in column 9 matches one of the filtered DEG IDs.
4. **Extract FASTA sequences** (`bedtools getfasta`): slices those genomic coordinates out of the uncompressed reference genome FASTA.

### Local Commands (CachyOS)

Replace the three input paths at the top with your actual files (e.g., for *E. coli* K-12 MG1655 `GCF_000005845.2_ASM584v2`):

```bash
DESEQ="deseq2_results.tsv"
GTF="GCF_000005845.2_ASM584v2_genomic.gtf"
GENOME="GCF_000005845.2_ASM584v2_genomic.fna"

# Step 1: Filter DEGs (padj < 0.05 and |log2FC| > 2), excluding NA rows
# If your DESeq2 file has a header line (e.g., exported from R), add `NR > 1 &&` before `$7 != "NA"`.
awk -F'\t' '$7 != "NA" && $3 != "NA" && ($7 + 0) < 0.05 && (($3 + 0) > 2 || ($3 + 0) < -2) { print $1 }' \
  "$DESEQ" > deg_ids.txt

# Steps 2 & 3: Keep CDS entries in the GTF whose gene_id is in deg_ids.txt
awk -F'\t' '
  NR == FNR { ids[$1] = 1; next }
  !/^#/ && $3 == "CDS" {
    if (match($9, /gene_id "([^"]+)"/, m) && (m[1] in ids)) print
  }
' deg_ids.txt "$GTF" > deg_cds.gtf

# Step 4: Extract sequences from the uncompressed reference genome FASTA
mamba run -n ngs bedtools getfasta -fi "$GENOME" -bed deg_cds.gtf -fo degs.fasta
```

### Quick Sanity Checks & Caveats

- **Verify output count and headers:**
  ```bash
  grep -c '^>' degs.fasta
  head -n 6 degs.fasta
  ```
  Headers will match the PDF output format (`>NC_000913.3:348681-349569`).
- **Uncompressed FASTA required:** `bedtools getfasta` needs an uncompressed `.fna`/`.fa` file (and writes a `.fai` index beside it). If your genome is gzipped, decompress it first with `gunzip -k genome.fna.gz`.
- **Strand orientation (`-s`):** The Galaxy screenshot leaves strand-forcing off, so minus-strand genes are extracted on the `+` strand as written in the genome. For downstream `BLASTX`/Blast2GO this still works (BLAST searches all 6 reading frames), but if you want true 5'→3' coding sequences on the minus strand, add `-s` to `bedtools getfasta`.
- **Avoiding `NA` bugs in `awk`:** Explicitly checking `$7 != "NA" && $3 != "NA"` and forcing numeric coercion (`+ 0`) prevents `awk` from mis-evaluating `"NA" > 2` as true via string comparison.

---

## Part 2: Install Blast2GO Basic 6.0 and Register

BioBam moved newer releases into OmicsBox, so the course uses **Blast2GO Basic 6.0** from their archive page.

### Step 1: Register for a Free Basic License

1. Open <https://www.biobam.com/blast2go-basic/> in your browser.
2. Fill out the registration form (use your student/academic email).
3. Keep the activation/license key emailed to you for Step 3.

### Step 2: Download and Run the Linux Installer

1. Open <https://www.biobam.com/blast2go-previous-versions/>.
2. Under **Latest Versions 6.0 - Blast2GO Basic**, download **Linux 64 bit (.sh)** (typically saved to `~/Downloads/Blast2GO_unix_6_0_3.sh` or similar).
3. Make the installer executable and run it as your normal user (do **not** use `sudo`):

```bash
cd ~/Downloads
chmod +x Blast2GO_unix_*.sh
./Blast2GO_unix_*.sh
```

4. In the GUI wizard, install into your home directory (e.g., `~/Blast2GO` or `~/.local/opt/Blast2GO`) and allow it to create a desktop launcher if offered.

### Step 3: Launch and Activate on KDE Wayland

Launch from your application menu or terminal:

```bash
~/Blast2GO/Blast2GO
```

On first launch, enter the license key from Step 1.

> [!TIP]
> **KDE Wayland / HiDPI troubleshooting:** Blast2GO is a Java GUI application that runs via XWayland. If the window renders blank or looks tiny on a HiDPI display, launch it with:
> ```bash
> _JAVA_AWT_WM_NONREPARENTING=1 ~/Blast2GO/Blast2GO
> ```
> If scaling is too small, edit `~/Blast2GO/Blast2GO.vmoptions` and add `-Dsun.java2d.uiScale=1.5` (adjust to `1.25` or `2.0` as needed).

---

## Part 3: Activate MODELLER

You do **not** need to download the Windows/macOS installers from the PDF—**MODELLER 10.8** is already installed in your `sbvs` mamba environment. It only needs your academic license key.

### Step 1: Register for a License Key

1. Open <https://salilab.org/modeller/registration.html>.
2. Register using your **student email** (`@hcmiu.edu.vn` / `@student.hcmiu.edu.vn`).
3. Copy the license key from the confirmation email.

### Step 2: Add the License Key to `config.py`

Open the MODELLER config file inside your `sbvs` environment:

```bash
# Path to MODELLER 10.8 config in your sbvs env:
/home/ht2905/miniforge3/envs/sbvs/lib/modeller-10.8/modlib/modeller/config.py
```

Replace `XXXX` with your actual key (or run this one-liner, substituting `YOUR_KEY`):

```bash
sed -i "s/license = r'XXXX'/license = r'YOUR_KEY'/" \
  /home/ht2905/miniforge3/envs/sbvs/lib/modeller-10.8/modlib/modeller/config.py
```

### Step 3: Verify MODELLER

```bash
mamba run -n sbvs python3 -c "import modeller; print('MODELLER OK:', modeller.__version__)"
```

Expected output: `MODELLER OK: 10.8` (with no `Invalid license key` error). You can run MODELLER scripts with either `mamba run -n sbvs python3 script.py` or `mamba run -n sbvs mod10.8 script.py`.

---

## Part 4: Run PyMOL

You do **not** need to download the trial `.tar.bz2` archive from `pymol.org`—**PyMOL 3.1.0 Open-Source** is already installed in your `sbvs` mamba environment with no license expiration.

### Launch PyMOL

```bash
mamba run -n sbvs pymol
```

> [!TIP]
> **KDE Wayland OpenGL fix:** If PyMOL opens with a black 3D viewport or Qt/Wayland OpenGL errors, force it onto XWayland:
> ```bash
> QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol
> ```

### Optional: Official Schrödinger PyMOL 3.1 Tarball

Only if an assignment specifically requires Incentive PyMOL features (not usually needed for BT338IU):

1. Download the **Linux TAR.BZ2 Archive** from <https://pymol.org/>.
2. Extract it into `~/.local/opt/` (no `sudo` needed):
   ```bash
   mkdir -p ~/.local/opt
   tar -xjf ~/Downloads/PyMOL-*.tar.bz2 -C ~/.local/opt/
   QT_QPA_PLATFORM=xcb ~/.local/opt/pymol/pymol
   ```

---

## Final Readiness Checklist

Run this once after completing the registrations and Blast2GO install:

```bash
# 1. bedtools (Part 1)
mamba run -n ngs bedtools --version

# 2. Blast2GO (Part 2)
ls -l ~/Blast2GO/Blast2GO

# 3. MODELLER license check (Part 3)
mamba run -n sbvs python3 -c "import modeller; print('MODELLER OK:', modeller.__version__)"

# 4. PyMOL check (Part 4)
mamba run -n sbvs pymol --version
```
