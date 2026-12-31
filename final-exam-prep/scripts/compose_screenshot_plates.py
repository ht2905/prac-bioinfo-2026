#!/usr/bin/env python3
"""Compose all 66 Galaxy, UniProt, and AlphaFold 3 screenshots into clean multi-panel plates."""

from __future__ import annotations

from pathlib import Path
from PIL import Image, ImageDraw, ImageFont, ImageOps

EXAM_DIR = Path(__file__).resolve().parent.parent
SHOT_DIR = EXAM_DIR / "screenshots"
DESEQ_DIR = EXAM_DIR / "results/deseq2"
OUT_DIR = EXAM_DIR / "results/figures/plates"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def get_font(size: int):
    for p in (
        "/usr/share/fonts/TTF/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/dejavu/DejaVuSans-Bold.ttf",
    ):
        if Path(p).exists():
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()


def make_grid(
    paths: list[Path],
    out_name: str,
    ncols: int = 2,
    cell_w: int = 1200,
    gap: int = 24,
    pad: int = 16,
    label_panels: bool = True,
) -> None:
    imgs: list[Image.Image] = []
    for p in paths:
        im = Image.open(p).convert("RGB")
        # Scale to uniform width while preserving aspect ratio (cap extreme height)
        new_h = int(round(im.height * (cell_w / im.width)))
        im = im.resize((cell_w, new_h), Image.Resampling.LANCZOS)
        im = ImageOps.expand(im, border=2, fill=(190, 190, 190))
        imgs.append(im)

    nrows = (len(imgs) + ncols - 1) // ncols
    row_heights = []
    for r in range(nrows):
        row_imgs = imgs[r * ncols : (r + 1) * ncols]
        row_heights.append(max(i.height for i in row_imgs))

    total_w = ncols * (cell_w + 4) + (ncols - 1) * gap + 2 * pad
    total_h = sum(row_heights) + (nrows - 1) * gap + 2 * pad
    canvas = Image.new("RGB", (total_w, total_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    font = get_font(34)

    y = pad
    idx = 0
    for r in range(nrows):
        row_imgs = imgs[r * ncols : (r + 1) * ncols]
        # Center partial last row horizontally
        row_w = len(row_imgs) * (cell_w + 4) + (len(row_imgs) - 1) * gap
        x = (total_w - row_w) // 2
        for im in row_imgs:
            y_off = y + (row_heights[r] - im.height) // 2
            canvas.paste(im, (x, y_off))
            if label_panels and len(imgs) > 1:
                lbl = chr(ord("A") + idx)
                bx, by = x + 10, y_off + 10
                draw.rounded_rectangle([bx, by, bx + 44, by + 44], radius=6, fill=(20, 20, 20))
                draw.text((bx + 10, by + 3), lbl, fill=(255, 255, 255), font=font)
            x += (cell_w + 4) + gap
            idx += 1
        y += row_heights[r] + gap

    out_path = OUT_DIR / out_name
    canvas.save(out_path, dpi=(300, 300))
    print(f"Saved {out_name:<38} ({len(paths)} panels) -> {canvas.size}")


def main() -> None:
    s = lambda name: SHOT_DIR / name

    # 1. Complete 5-strip Galaxy History
    make_grid([s(f"galaxy-history-0{i}.png") for i in range(1, 6)], "plate_01_galaxy_history.png", ncols=5, cell_w=340, gap=14)

    # 2. Step 0: fasterq-dump & NCBI Datasets
    make_grid(
        [s("step-0a_fasterq-dump-srr-list.png"), s("step-0b_ncbi-datasets-mg1655-01.png"), s("step-0b_ncbi-datasets-mg1655-02.png")],
        "plate_02_step0_inputs.png",
        ncols=2,
        cell_w=1100,
    )

    # 3. Step 1: Raw QC parameters (Flatten, FastQC, MultiQC)
    make_grid(
        [
            s("step-1a_flatten-collection-raw.png"),
            s("step-1b_fastqc-raw-params.png"),
            s("step-1c_multiqc-raw-params-01.png"),
            s("step-1c_multiqc-raw-params-02.png"),
        ],
        "plate_03_step1_raw_qc_params.png",
        ncols=2,
        cell_w=1100,
    )

    # 4. Step 2: Trimmomatic parameters (all 4 screens)
    make_grid(
        [s(f"step-2_trimmomatic-params-0{i}.png") for i in range(1, 5)],
        "plate_04_step2_trimmomatic.png",
        ncols=2,
        cell_w=1100,
    )

    # 5. Step 3: Post-trim QC parameters
    make_grid(
        [
            s("step-3a_flatten-collection-trimmed.png"),
            s("step-3b_fastqc-trimmed-params.png"),
            s("step-3c_multiqc-trimmed-params-01.png"),
            s("step-3c_multiqc-trimmed-params-02.png"),
        ],
        "plate_05_step3_trimmed_qc_params.png",
        ncols=2,
        cell_w=1100,
    )

    # 6. Step 4a: HISAT2 parameters (all 5 screens)
    make_grid(
        [s(f"step-4a_hisat2-params-0{i}.png") for i in range(1, 6)],
        "plate_06_step4_hisat2_params.png",
        ncols=2,
        cell_w=1100,
    )

    # 7. Step 5a: featureCounts parameters (all 3 screens)
    make_grid(
        [s(f"step-5a_featurecounts-params-0{i}.png") for i in range(1, 4)],
        "plate_07_step5_featurecounts_params.png",
        ncols=2,
        cell_w=1100,
    )

    # 8. Step 4b & 5b: MultiQC parameters for HISAT2 and featureCounts
    make_grid(
        [
            s("step-4b_multiqc-hisat2-params-01.png"),
            s("step-4b_multiqc-hisat2-params-02.png"),
            s("step-5b_multiqc-featurecounts-params-01.png"),
            s("step-5b_multiqc-featurecounts-params-02.png"),
        ],
        "plate_08_multiqc_align_fc_params.png",
        ncols=2,
        cell_w=1100,
    )

    # 9. Step 6: Split collection + DESeq2 parameters (all 6 screens)
    make_grid(
        [
            s("step-6a_srr-cip-txt.png"),
            s("step-6a_filter-collection-counts.png"),
            s("step-6b_deseq2-params-01.png"),
            s("step-6b_deseq2-params-02.png"),
            s("step-6b_deseq2-params-03.png"),
            s("step-6b_deseq2-params-04.png"),
        ],
        "plate_09_step6_deseq2_params.png",
        ncols=2,
        cell_w=1100,
    )

    # 10. Step 7a & 7b: Annotate DESeq2 + Filter1 (all 5 screens)
    make_grid(
        [
            s("step-7a_annotate-deseq2-params-01.png"),
            s("step-7a_annotate-deseq2-params-02.png"),
            s("step-7b_filter-deseq2-tested.png"),
            s("step-7b_filter-degs-up.png"),
            s("step-7b_filter-degs-down.png"),
        ],
        "plate_10_step7ab_annotate_filter.png",
        ncols=2,
        cell_w=1100,
    )

    # 11. Step 7c: Sort DEGs_up and DEGs_down (all 6 screens)
    make_grid(
        [
            s("step-7c_sort-degs-up-params-01.png"),
            s("step-7c_sort-degs-up-params-02.png"),
            s("step-7c_sort-degs-up-params-03.png"),
            s("step-7c_sort-degs-down-params-01.png"),
            s("step-7c_sort-degs-down-params-02.png"),
            s("step-7c_sort-degs-down-params-03.png"),
        ],
        "plate_11_step7c_sort_params.png",
        ncols=2,
        cell_w=1100,
    )

    # 12. Step 7d: Volcano Plot parameters (all 3 screens)
    make_grid(
        [s(f"step-7d_volcano-plot-params-0{i}.png") for i in range(1, 4)],
        "plate_12_step7d_volcano_params.png",
        ncols=2,
        cell_w=1100,
    )

    # 13. DESeq2 Dispersion + MA + p-value (all 3 remaining Galaxy DESeq2 plots together!)
    make_grid(
        [
            DESEQ_DIR / "deseq2_dispersion.png",
            DESEQ_DIR / "deseq2_ma_plot.png",
            DESEQ_DIR / "deseq2_pvalue_hist.png",
        ],
        "plate_13_deseq2_disp_ma_pval.png",
        ncols=3,
        cell_w=760,
    )

    # 14. Step 8: UniProt MarA (all 3 screens)
    make_grid(
        [
            s("step-8_uniprot-mara-p0ach5-function.png"),
            s("step-8_uniprot-mara-p0ach5-features.png"),
            s("step-8_uniprot-mara-p0ach5-pdb-preview.png"),
        ],
        "plate_14_step8_uniprot_mara.png",
        ncols=2,
        cell_w=1150,
    )

    # 15. Step 8: UniProt CysH (all 7 screens)
    make_grid(
        [
            s("step-8_uniprot-cysh-p17854-function.png"),
            s("step-8_uniprot-cysh-p17854-reaction.png"),
            s("step-8_uniprot-cysh-p17854-kinetics.png"),
            s("step-8_uniprot-cysh-p17854-active-site.png"),
            s("step-8_uniprot-cysh-p17854-features.png"),
            s("step-8_uniprot-cysh-p17854-pdb-preview.png"),
            s("step-8_uniprot-cysh-p17854-pdb-table.png"),
        ],
        "plate_15_step8_uniprot_cysh.png",
        ncols=2,
        cell_w=1150,
    )

    # 16. Step 9: AlphaFold 3 submission & queue (all 3 screens)
    make_grid(
        [
            s("step-9_af3-submit-mara-p0ach5.png"),
            s("step-9_af3-submit-cysh-p17854.png"),
            s("step-9_af3-queue-status.png"),
        ],
        "plate_16_step9_af3_submit.png",
        ncols=2,
        cell_w=1150,
    )

    # 17. Step 9: AlphaFold 3 results (all 4 screens)
    make_grid(
        [
            s("step-9_af3-result-mara-p0ach5-01.png"),
            s("step-9_af3-result-mara-p0ach5-02.png"),
            s("step-9_af3-result-cysh-p17854-01.png"),
            s("step-9_af3-result-cysh-p17854-02.png"),
        ],
        "plate_17_step9_af3_results.png",
        ncols=2,
        cell_w=1150,
    )


if __name__ == "__main__":
    main()
