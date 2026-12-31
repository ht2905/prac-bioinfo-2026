#!/usr/bin/env python3
"""Extract exact metrics and plot clean MultiQC diagrams from the 4 Galaxy MultiQC HTML reports.

Outputs:
  - final-exam-prep/results/figures/fig_multiqc_qc.png (Raw quality, Raw adapter content, Raw/Trimmed status checks)
  - final-exam-prep/results/figures/fig_multiqc_align_counts.png (HISAT2 alignment + featureCounts assignment)
"""

from __future__ import annotations

import base64
import gzip
import json
import re
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

EXAM_DIR = Path(__file__).resolve().parent.parent
RES_DIR = EXAM_DIR / "results"
OUT_DIR = RES_DIR / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def load_mqc_plotdata(html_path: Path) -> dict:
    txt = html_path.read_text(encoding="utf-8", errors="ignore")
    m = re.search(r'id="mqc_compressed_plotdata"[^>]*>([^<]+)<', txt)
    assert m is not None, f"Could not find mqc_compressed_plotdata in {html_path}"
    return json.loads(gzip.decompress(base64.b64decode(m.group(1).strip())).decode("utf-8"))


def print_verified_table(raw_d: dict, trim_d: dict, hisat_d: dict, fc_d: dict) -> None:
    def seq_map(d: dict) -> dict[str, int]:
        ds = d["fastqc_sequence_counts_plot"]["datasets"][0]
        uniq = ds["cats"][0]["data"]
        dups = ds["cats"][1]["data"]
        return {s: int(round(u + dp)) for s, u, dp in zip(ds["samples"], uniq, dups)}

    raw_s = seq_map(raw_d)
    trim_s = seq_map(trim_d)

    hs_ds = hisat_d["hisat2_pe_plot"]["datasets"][0]
    hs_samples = hs_ds["samples"]
    hs_cats = {c["name"]: c["data"] for c in hs_ds["cats"]}

    fc_ds = fc_d["featureCounts_assignment_plot"]["datasets"][0]
    fc_samples = fc_ds["samples"]
    fc_cats = {c["name"]: c["data"] for c in fc_ds["cats"]}

    print("=== Per-Sample Verified MultiQC Metrics ===")
    print(f"{'Sample':<12} {'RawPairs':>10} {'TrimPairs':>10} {'Retain%':>8} {'Align%':>8} {'Assigned':>10} {'Assign%':>8}")
    for srr in ["SRR22578513", "SRR22578514", "SRR22578515", "SRR22578533", "SRR22578534", "SRR22578536"]:
        rp = raw_s[f"{srr}_forward"]
        tp = trim_s[f"{srr}_forward"]
        ret = tp / rp * 100.0
        hi = hs_samples.index(srr)
        tot_h = sum(hs_cats[k][hi] for k in hs_cats)
        unmapped_h = hs_cats["PE neither mate aligned"][hi]
        align_pct = (tot_h - unmapped_h) / tot_h * 100.0
        fi = fc_samples.index(srr)
        tot_f = sum(fc_cats[k][fi] for k in fc_cats)
        assigned_f = fc_cats["Assigned"][fi]
        assign_pct = assigned_f / tot_f * 100.0
        print(f"{srr:<12} {rp:>10,d} {tp:>10,d} {ret:>7.2f}% {align_pct:>7.2f}% {int(assigned_f):>10,d} {assign_pct:>7.2f}%")

    # Status check summary
    for tag, d in [("RAW", raw_d), ("TRIMMED", trim_d)]:
        hm = d["fastqc-status-check-heatmap"]["datasets"][0]
        print(f"\n=== {tag} FastQC Status Checks ===")
        print("Modules:", hm["xcats"])
        for y, row in zip(hm["ycats"], hm["rows"]):
            fails = [m for m, v in zip(hm["xcats"], row) if v <= 0.3]
            warns = [m for m, v in zip(hm["xcats"], row) if 0.3 < v < 0.8]
            print(f"  {y:<22} FAIL={fails} | WARN={warns}")


def plot_qc_figure(raw_d: dict, trim_d: dict) -> None:
    fig = plt.figure(figsize=(10.5, 6.8), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.38, wspace=0.26)

    # Panel A: Per-base sequence quality (Trimmed, with raw mean reference)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axhspan(28, 42, color="#e8f5e9", zorder=0)
    ax_a.axhspan(20, 28, color="#fff8e1", zorder=0)
    ax_a.axhspan(0, 20, color="#ffebee", zorder=0)
    for line in trim_d["fastqc_per_base_sequence_quality_plot"]["datasets"][0]["lines"]:
        xs = [p[0] for p in line["pairs"]]
        ys = [p[1] for p in line["pairs"]]
        is_cip = any(s in line["name"] for s in ("533", "534", "536"))
        color = "#0072B2" if is_cip else "#D55E00"
        ax_a.plot(xs, ys, color=color, lw=1.1, alpha=0.8)
    ax_a.set_xlim(1, 150)
    ax_a.set_ylim(24, 39)
    ax_a.set_xlabel("Position in read (bp)")
    ax_a.set_ylabel("Mean Phred score")
    ax_a.set_title("A. Post-Trim Per-Base Sequence Quality (MultiQC)")
    ax_a.legend(
        handles=[
            mpatches.Patch(color="#D55E00", label="Water (SRR22578513–15, R1/R2)"),
            mpatches.Patch(color="#0072B2", label="CIP (SRR22578533/34/36, R1/R2)"),
        ],
        loc="lower left",
        frameon=True,
        facecolor="white",
        framealpha=0.9,
    )

    # Panel B: Raw Adapter Content (before Trimmomatic; post-trim all <0.1%)
    ax_b = fig.add_subplot(gs[0, 1])
    max_ad = 0.0
    for line in raw_d["fastqc_adapter_content_plot"]["datasets"][0]["lines"]:
        xs = [p[0] for p in line["pairs"]]
        ys = [p[1] for p in line["pairs"]]
        max_ad = max(max_ad, max(ys))
        is_cip = any(s in line["name"] for s in ("533", "534", "536"))
        color = "#0072B2" if is_cip else "#D55E00"
        ax_b.plot(xs, ys, color=color, lw=1.1, alpha=0.8)
    ax_b.axhline(0.1, color="#555555", ls="--", lw=0.9)
    ax_b.text(8, 0.25, "Post-Trimmomatic: all 12 files < 0.1%", fontsize=7.2, color="#333333")
    ax_b.set_xlim(1, 150)
    ax_b.set_ylim(0, max(5.0, max_ad * 1.15))
    ax_b.set_xlabel("Position in read (bp)")
    ax_b.set_ylabel("Illumina Universal Adapter (%)")
    ax_b.set_title("B. Raw Adapter Content (Pre-Trim)")

    # Panel C: Trimmed FastQC Status Check Heatmap (all 12 files)
    ax_c = fig.add_subplot(gs[1, :])
    hm = trim_d["fastqc-status-check-heatmap"]["datasets"][0]
    xcats = hm["xcats"]
    ycats = hm["ycats"]
    short_x = [
        x.replace("Per Base Sequence ", "Per-Base ")
         .replace("Per Tile Sequence ", "Per-Tile ")
         .replace("Per Sequence ", "Per-Seq ")
         .replace("Sequence Length Distribution", "Length Dist.")
         .replace("Sequence Duplication Levels", "Duplication")
         .replace("Overrepresented Sequences", "Overrep. Seqs")
         .replace("Basic Statistics", "Basic Stats")
         .replace("Adapter Content", "Adapters")
        for x in xcats
    ]
    mat = np.array(hm["rows"], dtype=float)
    # Map 1.0 -> green, 0.5 -> amber, 0.25 -> red
    rgb = np.zeros((mat.shape[0], mat.shape[1], 3))
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if v >= 0.8:
                rgb[i, j] = [0.36, 0.72, 0.36]   # pass
            elif v >= 0.4:
                rgb[i, j] = [0.94, 0.68, 0.31]   # warn
            else:
                rgb[i, j] = [0.85, 0.33, 0.31]   # fail

    ax_c.imshow(rgb, aspect="auto")
    ax_c.set_xticks(range(len(short_x)))
    ax_c.set_xticklabels(short_x, rotation=22, ha="right")
    ax_c.set_yticks(range(len(ycats)))
    ax_c.set_yticklabels([y.replace("_forward", " (R1)").replace("_reverse", " (R2)") for y in ycats])
    for x in np.arange(-0.5, len(short_x), 1):
        ax_c.axvline(x, color="white", lw=1.0)
    for y in np.arange(-0.5, len(ycats), 1):
        ax_c.axhline(y, color="white", lw=1.0)
    ax_c.set_title("C. Post-Trim FastQC Module Status Checks Across All 12 Files (MultiQC)")
    ax_c.legend(
        handles=[
            mpatches.Patch(color=(0.36, 0.72, 0.36), label="Pass"),
            mpatches.Patch(color=(0.94, 0.68, 0.31), label="Warn"),
            mpatches.Patch(color=(0.85, 0.33, 0.31), label="Fail"),
        ],
        loc="upper right",
        bbox_to_anchor=(1.0, 1.18),
        ncol=3,
        frameon=False,
    )

    out_path = OUT_DIR / "fig_multiqc_qc.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_path}")


def plot_align_counts_figure(hisat_d: dict, fc_d: dict) -> None:
    order = ["SRR22578515", "SRR22578514", "SRR22578513", "SRR22578536", "SRR22578534", "SRR22578533"]
    labels = [
        "SRR22578515 (Water R1)",
        "SRR22578514 (Water R2)",
        "SRR22578513 (Water R3)",
        "SRR22578536 (CIP R1)",
        "SRR22578534 (CIP R2)",
        "SRR22578533 (CIP R3)",
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.0), dpi=300, sharey=True)
    y = np.arange(len(order))

    # Panel A: HISAT2
    hs_ds = hisat_d["hisat2_pe_plot"]["datasets"][0]
    hs_idx = {s: i for i, s in enumerate(hs_ds["samples"])}
    hs_cats = {c["name"]: c["data"] for c in hs_ds["cats"]}
    hs_groups = [
        ("Concordant unique", "PE mapped uniquely", "#2b6cb0"),
        ("Discordant unique", "PE mapped discordantly uniquely", "#63b3ed"),
        ("Multimapped", "PE multimapped", "#ed8936"),
        ("One mate only", "PE one mate mapped uniquely", "#ecc94b"),
        ("Unaligned", "PE neither mate aligned", "#c53030"),
    ]
    left = np.zeros(len(order))
    totals_h = np.array([sum(hs_cats[k][hs_idx[s]] for k in hs_cats) for s in order])
    for lbl, key, col in hs_groups:
        vals = np.array([hs_cats[key][hs_idx[s]] for s in order]) / 1e6
        if lbl == "One mate only":
            vals += np.array([hs_cats["PE one mate multimapped"][hs_idx[s]] for s in order]) / 1e6
        ax1.barh(y, vals, left=left, color=col, height=0.62, label=lbl)
        left += vals
    for i, s in enumerate(order):
        tot = totals_h[i]
        unm = hs_cats["PE neither mate aligned"][hs_idx[s]]
        pct = (tot - unm) / tot * 100.0
        ax1.text(left[i] + 0.12, y[i], f"{pct:.2f}%", va="center", fontsize=7.5, fontweight="bold")
    ax1.set_xlim(0, left.max() * 1.18)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels)
    ax1.invert_yaxis()
    ax1.set_xlabel("Read pairs (millions)")
    ax1.set_title("A. HISAT2 Paired-End Alignment (MultiQC)")
    ax1.legend(loc="lower center", bbox_to_anchor=(0.48, -0.34), ncol=3, frameon=False)

    # Panel B: featureCounts
    fc_ds = fc_d["featureCounts_assignment_plot"]["datasets"][0]
    fc_idx = {s: i for i, s in enumerate(fc_ds["samples"])}
    fc_cats = {c["name"]: c["data"] for c in fc_ds["cats"]}
    fc_groups = [
        ("Assigned", ["Assigned"], "#2f855a"),
        ("Ambiguity", ["Unassigned: Ambiguity"], "#dd6b20"),
        ("No features", ["Unassigned: No Features"], "#d69e2e"),
        ("Multi-mapping", ["Unassigned: Multi Mapping"], "#805ad5"),
        ("Other unassigned", ["Unassigned: Singleton", "Unassigned: Unmapped", "Unassigned: Chimera"], "#a0aec0"),
    ]
    left2 = np.zeros(len(order))
    totals_f = np.array([sum(fc_cats[k][fc_idx[s]] for k in fc_cats) for s in order])
    for lbl, keys, col in fc_groups:
        vals = np.array([sum(fc_cats[k][fc_idx[s]] for k in keys) for s in order]) / 1e6
        ax2.barh(y, vals, left=left2, color=col, height=0.62, label=lbl)
        left2 += vals
    for i, s in enumerate(order):
        pct = fc_cats["Assigned"][fc_idx[s]] / totals_f[i] * 100.0
        ax2.text(left2[i] + 0.12, y[i], f"{pct:.2f}%", va="center", fontsize=7.5, fontweight="bold")
    ax2.set_xlim(0, left2.max() * 1.18)
    ax2.set_xlabel("Fragments (millions)")
    ax2.set_title("B. featureCounts Gene Assignment (MultiQC)")
    ax2.legend(loc="lower center", bbox_to_anchor=(0.48, -0.34), ncol=3, frameon=False)

    fig.subplots_adjust(wspace=0.12, bottom=0.24)
    out_path = OUT_DIR / "fig_multiqc_align_counts.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_path}")


def main() -> None:
    raw_d = load_mqc_plotdata(RES_DIR / "qc/raw_multiqc_report.html")
    trim_d = load_mqc_plotdata(RES_DIR / "qc/trimmed_multiqc_report.html")
    hisat_d = load_mqc_plotdata(RES_DIR / "align/hisat2_multiqc_report.html")
    fc_d = load_mqc_plotdata(RES_DIR / "counts/featurecounts_multiqc_report.html")

    print_verified_table(raw_d, trim_d, hisat_d, fc_d)
    plot_qc_figure(raw_d, trim_d)
    plot_align_counts_figure(hisat_d, fc_d)


if __name__ == "__main__":
    main()
