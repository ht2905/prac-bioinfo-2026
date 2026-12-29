"""Extract publication-grade summary figures from the four Lecture 6 MultiQC HTML reports.

Reads:  lectures/lecture-06/results/qc/l06_multiqc_report.html
        lectures/lecture-06/results/qc/trimmed/l06_trimmed_multiqc_report.html
        lectures/lecture-06/results/align/l06_hisat2_multiqc_report.html
        lectures/lecture-06/results/counts/l06_featurecounts_multiqc_report.html
Writes: lectures/lecture-06/results/figures/generated/multiqc_status_raw_vs_trimmed.{pdf,png}
        lectures/lecture-06/results/figures/generated/multiqc_fastqc_qc.{pdf,png}
        lectures/lecture-06/results/figures/generated/multiqc_align_and_counts.{pdf,png}
"""

from pathlib import Path
import base64
import gzip
import json
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np


L06_DIR = Path(__file__).resolve().parent.parent.parent
OUT_DIR = L06_DIR / "results/figures/generated"
STYLE_PATH = Path.home() / ".gemini/config/skills/scientific-figures/resources/pub_journal.mplstyle"

RAW_HTML = L06_DIR / "results/qc/l06_multiqc_report.html"
TRIM_HTML = L06_DIR / "results/qc/trimmed/l06_trimmed_multiqc_report.html"
HISAT_HTML = L06_DIR / "results/align/l06_hisat2_multiqc_report.html"
FC_HTML = L06_DIR / "results/counts/l06_featurecounts_multiqc_report.html"

WATER_SRRS = ("SRR22578513", "SRR22578514", "SRR22578515")
SAMPLE_ORDER = [
    "SRR22578515", "SRR22578514", "SRR22578513",
    "SRR22578523", "SRR22578522", "SRR22578521",
]
SAMPLE_LABELS = {
    "SRR22578515": "SRR22578515 (Water 1)",
    "SRR22578514": "SRR22578514 (Water 2)",
    "SRR22578513": "SRR22578513 (Water 3)",
    "SRR22578523": "SRR22578523 (MMC 1)",
    "SRR22578522": "SRR22578522 (MMC 2)",
    "SRR22578521": "SRR22578521 (MMC 3)",
}

# Okabe-Ito colorblind-safe matte ink palette
COL_WATER = "#0072B2"
COL_MMC = "#D55E00"
COL_INK = "#111827"
COL_MUTED = "#4B5563"


def load_mqc_data(html_path: Path) -> dict:
    txt = html_path.read_text(errors="ignore")
    m = re.search(r'<script[^>]*id="mqc_compressed_plotdata"[^>]*>(.*?)</script>', txt, re.S)
    assert m is not None, f"Missing mqc_compressed_plotdata in {html_path}"
    raw = gzip.decompress(base64.b64decode(m.group(1).strip()))
    return json.loads(raw)


def save_both(fig: plt.Figure, stem: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}", dpi=300, facecolor="white", transparent=False)
    plt.close(fig)
    print(f"Saved {OUT_DIR / stem}.{{pdf,png}}")


def is_water(name: str) -> bool:
    return any(s in name for s in WATER_SRRS)


def plot_status_heatmap(raw_data: dict, trim_data: dict) -> None:
    short_cols = [
        "Basic\nStats", "Per-Base\nQuality", "Per-Tile\nQuality", "Seq.\nQuality",
        "Per-Base\nContent", "GC\nContent", "N\nContent", "Seq.\nLength",
        "Duplic.\nLevels", "Overrep.\nSeqs", "Adapter\nContent",
    ]
    cmap = mcolors.ListedColormap(["#DC2626", "#F59E0B", "#16A34A"])
    norm = mcolors.BoundaryNorm([0.0, 0.375, 0.75, 1.25], cmap.N)

    fig, axes = plt.subplots(1, 2, figsize=(8.2, 4.35), sharey=True, layout="none")
    panels = [
        (axes[0], raw_data, "A  Raw FastQC Status (12 files)"),
        (axes[1], trim_data, "B  Trimmed FastQC Status (12 paired files)"),
    ]
    for ax, data, title in panels:
        ds = data["fastqc-status-check-heatmap"]["datasets"][0]
        mat = np.array(ds["rows"], dtype=float)
        assert mat.shape == (12, len(short_cols)), f"Unexpected heatmap shape: {mat.shape}"
        ax.imshow(mat, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
        ax.set_xticks(range(len(short_cols)))
        ax.set_xticklabels(short_cols, fontsize=6.0, rotation=45, ha="right", rotation_mode="anchor")
        if ax is axes[0]:
            ylabels = [
                f"{y} ({'W' if is_water(y) else 'M'})" for y in ds["ycats"]
            ]
            ax.set_yticks(range(len(ylabels)))
            ax.set_yticklabels(ylabels, fontsize=6.5)
        ax.set_xticks(np.arange(-0.5, len(short_cols), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, 12, 1), minor=True)
        ax.grid(which="minor", color="white", linestyle="-", linewidth=1.1)
        ax.tick_params(which="minor", bottom=False, left=False)
        ax.axhline(5.5, color=COL_INK, linewidth=1.3)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(title, fontsize=8.5, fontweight="bold", loc="left", pad=8)

    # Highlight the two per-tile cells that improved from Fail to Pass after trimming
    for r in (0, 2):
        rect = mpatches.Rectangle((2 - 0.48, r - 0.48), 0.96, 0.96,
                                  fill=False, edgecolor=COL_INK, linewidth=1.4)
        axes[1].add_patch(rect)

    legend_handles = [
        mpatches.Patch(color="#16A34A", label="Pass"),
        mpatches.Patch(color="#F59E0B", label="Warn"),
        mpatches.Patch(color="#DC2626", label="Fail"),
        mpatches.Patch(facecolor="none", edgecolor=COL_INK, linewidth=1.3, label="Tile Fail→Pass"),
    ]
    fig.legend(handles=legend_handles, loc="upper center", ncol=4, frameon=False,
               fontsize=7.3, bbox_to_anchor=(0.56, 0.995))
    fig.subplots_adjust(left=0.14, right=0.99, top=0.80, bottom=0.18, wspace=0.06)
    save_both(fig, "multiqc_status_raw_vs_trimmed")


def plot_fastqc_panels(raw_data: dict, trim_data: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(8.0, 5.75), layout="none")

    # A: Trimmed Mean Per-Base Quality
    ax = axes[0, 0]
    ax.axhspan(28, 42, color="#DCFCE7", alpha=0.55, zorder=0)
    ax.axhspan(20, 28, color="#FEF3C7", alpha=0.55, zorder=0)
    ax.axhspan(0, 20, color="#FEE2E2", alpha=0.45, zorder=0)
    lines = trim_data["fastqc_per_base_sequence_quality_plot"]["datasets"][0]["lines"]
    q_min, q_max = 99.0, 0.0
    for ln in lines:
        xs = [p[0] for p in ln["pairs"]]
        ys = [p[1] for p in ln["pairs"]]
        q_min, q_max = min(q_min, min(ys)), max(q_max, max(ys))
        col = COL_WATER if is_water(ln["name"]) else COL_MMC
        ax.plot(xs, ys, color=col, linewidth=1.0, alpha=0.78)
    ax.set_xlim(0, 152)
    ax.set_ylim(24, 39)
    ax.set_xlabel("Read position (bp)", fontsize=7.5)
    ax.set_ylabel("Mean Phred score", fontsize=7.5)
    ax.set_title("A  Trimmed Mean Quality Scores", fontsize=8.5, fontweight="bold", loc="left")
    print(f"Trimmed mean Phred range: {q_min:.2f}–{q_max:.2f}")

    # B: Raw Adapter Content
    ax = axes[0, 1]
    ad_lines = raw_data["fastqc_adapter_content_plot"]["datasets"][0]["lines"]
    ad_max = 0.0
    for ln in ad_lines:
        xs = [p[0] for p in ln["pairs"]]
        ys = [p[1] for p in ln["pairs"]]
        ad_max = max(ad_max, max(ys))
        col = COL_WATER if is_water(ln["name"]) else COL_MMC
        ax.plot(xs, ys, color=col, linewidth=1.0, alpha=0.78)
    ax.axhline(5.0, color="#DC2626", linestyle="--", linewidth=0.8, alpha=0.7)
    ax.text(4, 4.6, "FastQC warn threshold (5%)", fontsize=6.2, color="#B91C1C", va="top")
    ax.set_xlim(0, 140)
    ax.set_ylim(-0.1, 5.4)
    ax.set_xlabel("Read position (bp)", fontsize=7.5)
    ax.set_ylabel("Adapter reads (%)", fontsize=7.5)
    ax.set_title("B  Raw Illumina Adapter Content", fontsize=8.5, fontweight="bold", loc="left")
    print(f"Raw max adapter content: {ad_max:.2f}%")

    # C: Trimmed Per-Sequence GC Content
    ax = axes[1, 0]
    gc_lines = trim_data["fastqc_per_sequence_gc_content_plot"]["datasets"][0]["lines"]
    for ln in gc_lines:
        xs = [p[0] for p in ln["pairs"]]
        ys = [p[1] for p in ln["pairs"]]
        col = COL_WATER if is_water(ln["name"]) else COL_MMC
        ax.plot(xs, ys, color=col, linewidth=1.0, alpha=0.78)
    ax.set_xlim(20, 80)
    ax.set_ylim(0, 9.5)
    ax.axvline(50.8, color=COL_INK, linestyle="--", linewidth=0.9, alpha=0.75)
    ax.text(49.2, 8.95, "E. coli K-12\n~50.8% GC", fontsize=6.4,
            color=COL_INK, va="top", ha="right")
    ax.set_xlabel("GC content (%)", fontsize=7.5)
    ax.set_ylabel("Share of reads (%)", fontsize=7.5)
    ax.set_title("C  Trimmed Per-Sequence GC Content", fontsize=8.5, fontweight="bold", loc="left")

    # D: Trimmed Sequence Duplication Levels
    ax = axes[1, 1]
    dup_lines = trim_data["fastqc_sequence_duplication_levels_plot"]["datasets"][0]["lines"]
    xlabels = [str(p[0]) for p in dup_lines[0]["pairs"]]
    xidx = np.arange(len(xlabels))
    for ln in dup_lines:
        ys = [p[1] for p in ln["pairs"]]
        col = COL_WATER if is_water(ln["name"]) else COL_MMC
        ax.plot(xidx, ys, color=col, linewidth=1.0, alpha=0.78)
    tick_idx = list(range(0, len(xlabels), 2))
    ax.set_xticks(tick_idx)
    ax.set_xticklabels([xlabels[i] for i in tick_idx], fontsize=6.3, rotation=35, ha="right")
    ax.set_xlabel("Sequence duplication level", fontsize=7.5)
    ax.set_ylabel("Share of library (%)", fontsize=7.5)
    ax.set_title("D  Trimmed Sequence Duplication Levels", fontsize=8.5, fontweight="bold", loc="left")

    for ax in axes.flat:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#E5E7EB", linewidth=0.5, zorder=0)

    handles = [
        plt.Line2D([0], [0], color=COL_WATER, lw=1.6, label="Water controls (n = 3 pairs)"),
        plt.Line2D([0], [0], color=COL_MMC, lw=1.6, label="Mitomycin C (n = 3 pairs)"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False,
               fontsize=7.5, bbox_to_anchor=(0.53, 0.995))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.83, bottom=0.10, hspace=0.42, wspace=0.24)
    save_both(fig, "multiqc_fastqc_qc")


def _plot_stacked_bars(ax: plt.Axes, ds: dict, cat_specs: list[tuple[str, str, str]], title: str) -> None:
    src_samples = ds["samples"]
    idx = [src_samples.index(s) for s in SAMPLE_ORDER]
    cat_map = {c["name"]: np.array([c["data"][i] for i in idx], dtype=float) for c in ds["cats"]}
    totals = sum(cat_map.values())
    assert np.all(totals > 0), "Zero total in stacked bar chart"

    y = np.arange(len(SAMPLE_ORDER))[::-1]
    left = np.zeros(len(SAMPLE_ORDER))
    for raw_name, label, color in cat_specs:
        if raw_name not in cat_map:
            continue
        pct = 100.0 * cat_map[raw_name] / totals
        if np.max(pct) <= 0:
            continue
        ax.barh(y, pct, left=left, height=0.64, color=color, edgecolor="white", linewidth=0.5, label=label)
        left += pct

    # Print exact first-category percentage range and annotate inside main bar
    first_raw = cat_specs[0][0]
    first_pct = 100.0 * cat_map[first_raw] / totals
    for yi, p in zip(y, first_pct):
        ax.text(p / 2.0, yi, f"{p:.1f}%", va="center", ha="center",
                color="white", fontsize=6.4, fontweight="bold")
    print(f"{title}: {cat_specs[0][1]} range = {first_pct.min():.2f}%–{first_pct.max():.2f}%")

    ax.set_yticks(y)
    ax.set_yticklabels([SAMPLE_LABELS[s] for s in SAMPLE_ORDER], fontsize=7.0)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Percentage of reads / fragments (%)", fontsize=7.4)
    ax.set_title(title, fontsize=8.5, fontweight="bold", loc="left", pad=8)
    ax.axhline(2.5, color=COL_INK, linestyle="--", linewidth=0.7, alpha=0.55)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_align_and_counts(hisat_data: dict, fc_data: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.35), sharey=True, layout="none")

    hisat_specs = [
        ("PE mapped uniquely", "Uniquely mapped", "#1F5A96"),
        ("PE mapped discordantly uniquely", "Discordant unique", "#6BA3D6"),
        ("PE one mate mapped uniquely", "One mate unique", "#B4D4EE"),
        ("PE multimapped", "Multimapped", "#E69F00"),
        ("PE one mate multimapped", "One mate multi", "#F6D55C"),
        ("PE neither mate aligned", "Unaligned", "#B91C1C"),
    ]
    _plot_stacked_bars(ax1, hisat_data["hisat2_pe_plot"]["datasets"][0], hisat_specs,
                       "A  HISAT2 Paired-End Alignment")

    fc_specs = [
        ("Assigned", "Assigned", "#0072B2"),
        ("Unassigned: Ambiguity", "Ambiguity", "#E69F00"),
        ("Unassigned: No Features", "No features", "#6B7280"),
        ("Unassigned: Multi Mapping", "Multi-mapping", "#D55E00"),
        ("Unassigned: Singleton", "Singleton", "#CC79A7"),
        ("Unassigned: Unmapped", "Unmapped", "#374151"),
        ("Unassigned: Chimera", "Chimera", "#B91C1C"),
    ]
    _plot_stacked_bars(ax2, fc_data["featureCounts_assignment_plot"]["datasets"][0], fc_specs,
                       "B  featureCounts Fragment Assignment")

    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.24), ncol=3, frameon=False, fontsize=6.4)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.24), ncol=4, frameon=False, fontsize=6.3)
    fig.subplots_adjust(left=0.19, right=0.98, top=0.87, bottom=0.31, wspace=0.10)
    save_both(fig, "multiqc_align_and_counts")


def main() -> None:
    if STYLE_PATH.exists():
        plt.style.use(str(STYLE_PATH))
    plt.rcParams["figure.constrained_layout.use"] = False
    raw_data = load_mqc_data(RAW_HTML)
    trim_data = load_mqc_data(TRIM_HTML)
    hisat_data = load_mqc_data(HISAT_HTML)
    fc_data = load_mqc_data(FC_HTML)

    plot_status_heatmap(raw_data, trim_data)
    plot_fastqc_panels(raw_data, trim_data)
    plot_align_and_counts(hisat_data, fc_data)


if __name__ == "__main__":
    main()
