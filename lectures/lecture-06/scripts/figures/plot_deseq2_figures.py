"""Generate publication-grade summary figures for Lecture 6 (E. coli MMC vs. Water).

Reads:  lectures/lecture-06/results/deseq2/deseq2_annotated.csv
Writes: lectures/lecture-06/results/figures/generated/volcano_mmc_vs_water.{pdf,png}
        lectures/lecture-06/results/figures/generated/fig1_ma_expression_bias.{pdf,png}
        lectures/lecture-06/results/figures/generated/fig2_sos_vs_repressed_responses.{pdf,png}
        lectures/lecture-06/results/figures/generated/fig3_deg_magnitude_biotype.{pdf,png}
"""

from collections import Counter
from pathlib import Path
import csv
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


L06_DIR = Path(__file__).resolve().parent.parent.parent
IN_CSV = L06_DIR / "results/deseq2/deseq2_annotated.csv"
OUT_DIR = L06_DIR / "results/figures/generated"
STYLE_PATH = Path.home() / ".gemini/config/skills/scientific-figures/resources/pub_journal.mplstyle"

# Okabe-Ito colorblind-safe matte ink palette
COL_UP = "#D55E00"      # vermilion
COL_DN = "#0072B2"      # blue
COL_NS = "#9CA3AF"      # muted gray
COL_INK = "#111827"     # charcoal ink
COL_MUTED = "#4B5563"   # slate
COL_TEAL = "#009E73"    # teal accent
COL_AMBER = "#E69F00"   # amber accent

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0


def load_rows(path: Path) -> list[dict]:
    rows = []
    with path.open() as fh:
        for r in csv.DictReader(fh):
            def f(k: str) -> float:
                v = r[k]
                return math.nan if v in ("", "NA", "NaN", "nan") else float(v)
            rows.append(
                {
                    "gene_id": r["gene_id"],
                    "symbol": r["gene_symbol"],
                    "biotype": r["gene_biotype"],
                    "baseMean": f("baseMean"),
                    "log2FC": f("log2FoldChange"),
                    "padj": f("padj"),
                }
            )
    assert len(rows) > 4000, f"Unexpected row count: {len(rows)}"
    return rows


def save_both(fig: plt.Figure, stem: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(
            OUT_DIR / f"{stem}.{ext}",
            dpi=300,
            facecolor="white",
            transparent=False,
        )
    plt.close(fig)
    print(f"Saved {OUT_DIR / stem}.{{pdf,png}}")


SOS_GENES = ("b2699", "b4043", "b0958", "b0231", "b1184", "b1183")


def plot_volcano(rows: list[dict]) -> None:
    valid = [r for r in rows if not math.isnan(r["log2FC"]) and not math.isnan(r["padj"])]
    min_nonzero_padj = min((r["padj"] for r in valid if r["padj"] > 0), default=1e-300)
    floor = min_nonzero_padj * 0.5

    def neg_log10(p: float) -> float:
        return -math.log10(max(p, floor))

    up, dn, ns = [], [], []
    for r in valid:
        if r["padj"] < PADJ_CUTOFF and r["log2FC"] > LFC_CUTOFF:
            up.append(r)
        elif r["padj"] < PADJ_CUTOFF and r["log2FC"] < -LFC_CUTOFF:
            dn.append(r)
        else:
            ns.append(r)

    dn_regular = [r for r in dn if r["padj"] > 0]
    dn_capped = [r for r in dn if r["padj"] == 0]
    up_regular = [r for r in up if r["padj"] > 0]
    up_capped = [r for r in up if r["padj"] == 0]

    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    ax.scatter([r["log2FC"] for r in ns], [neg_log10(r["padj"]) for r in ns],
               s=6, c=COL_NS, alpha=0.40, linewidths=0, rasterized=True, label=f"NS ({len(ns)})")
    ax.scatter([r["log2FC"] for r in dn_regular], [neg_log10(r["padj"]) for r in dn_regular],
               s=10, c=COL_DN, alpha=0.72, linewidths=0, rasterized=True, label=f"Down ({len(dn)})")
    if dn_capped:
        ax.scatter([r["log2FC"] for r in dn_capped], [neg_log10(r["padj"]) for r in dn_capped],
                   s=26, c=COL_DN, marker="^", edgecolors=COL_INK, linewidths=0.45, zorder=4)
    ax.scatter([r["log2FC"] for r in up_regular], [neg_log10(r["padj"]) for r in up_regular],
               s=10, c=COL_UP, alpha=0.72, linewidths=0, rasterized=True, label=f"Up ({len(up)})")
    if up_capped:
        ax.scatter([r["log2FC"] for r in up_capped], [neg_log10(r["padj"]) for r in up_capped],
                   s=26, c=COL_UP, marker="^", edgecolors=COL_INK, linewidths=0.45, zorder=4)

    ax.axvline(LFC_CUTOFF, color=COL_MUTED, ls="--", lw=0.65)
    ax.axvline(-LFC_CUTOFF, color=COL_MUTED, ls="--", lw=0.65)
    ax.axhline(-math.log10(PADJ_CUTOFF), color=COL_MUTED, ls="--", lw=0.65)

    label_ids = set(SOS_GENES)
    label_ids |= {r["gene_id"] for r in sorted(up, key=lambda x: x["padj"])[:4]}
    label_ids |= {r["gene_id"] for r in sorted(dn, key=lambda x: x["padj"])[:4]}
    offsets = {
        "asr": (7, -2),
        "cysW": (5, -2),
        "ybaT": (5, 3),
        "tsuB": (-10, -10),
        "dgcZ": (5, 3),
        "recN": (-24, 3),
        "tisB": (5, 3),
        "cspI": (5, -2),
        "recA": (5, 3),
        "sulA": (5, -7),
        "lexA": (-23, 2),
        "dinB": (-14, 5),
        "umuC": (5, 2),
        "umuD": (22, 6),
    }
    for r in valid:
        if r["gene_id"] in label_ids:
            sym = r["symbol"]
            text = f"{sym} (padj ≈ 0; capped)" if r["padj"] == 0 else sym
            dx, dy = offsets.get(sym, (5, 3))
            arrow = dict(arrowstyle="-", color=COL_MUTED, lw=0.6) if sym == "umuD" else None
            ax.annotate(
                text,
                (r["log2FC"], neg_log10(r["padj"])),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.2,
                color=COL_INK,
                fontweight="bold" if sym in ("recA", "sulA", "asr", "cysW") else "normal",
                arrowprops=arrow,
            )

    ax.set_xlabel("log2 Fold Change (MMC vs. Water)")
    ax.set_ylabel("-log10(adjusted p-value)")
    ax.set_title("Differential expression overview: E. coli K-12 MG1655 (MMC vs. Water)")
    ax.legend(loc="upper right", frameon=False, fontsize=7.6)
    save_both(fig, "volcano_mmc_vs_water")


def plot_ma(rows: list[dict]) -> None:
    valid = [r for r in rows if not math.isnan(r["log2FC"]) and not math.isnan(r["padj"]) and r["baseMean"] > 0]
    up, dn, ns = [], [], []
    for r in valid:
        if r["padj"] < PADJ_CUTOFF and r["log2FC"] > LFC_CUTOFF:
            up.append(r)
        elif r["padj"] < PADJ_CUTOFF and r["log2FC"] < -LFC_CUTOFF:
            dn.append(r)
        else:
            ns.append(r)

    fig, ax = plt.subplots(figsize=(7.2, 4.3))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    # Shade low-count zone where unshrunken log2FC can be inflated
    ax.axvspan(0.5, 20.0, color="#F3F4F6", zorder=0)
    ax.text(3.2, 8.3, "Low-count zone\n(baseMean < 20)", fontsize=7.0, color=COL_MUTED, ha="center", va="top")

    ax.scatter([r["baseMean"] for r in ns], [r["log2FC"] for r in ns],
               s=6, c=COL_NS, alpha=0.35, linewidths=0, rasterized=True, label=f"NS ({len(ns)})")
    ax.scatter([r["baseMean"] for r in dn], [r["log2FC"] for r in dn],
               s=9, c=COL_DN, alpha=0.65, linewidths=0, rasterized=True, label=f"Down ({len(dn)})")
    ax.scatter([r["baseMean"] for r in up], [r["log2FC"] for r in up],
               s=9, c=COL_UP, alpha=0.65, linewidths=0, rasterized=True, label=f"Up ({len(up)})")

    ax.axhline(0, color=COL_INK, lw=0.7, ls="-")
    ax.axhline(LFC_CUTOFF, color=COL_MUTED, lw=0.65, ls="--")
    ax.axhline(-LFC_CUTOFF, color=COL_MUTED, lw=0.65, ls="--")
    ax.set_xscale("log")
    ax.set_xlim(0.5, 2.5e6)
    ax.set_ylim(-10.6, 8.9)

    labels = {
        "ompG": (-4, 8),
        "ydiN": (6, 2),
        "recN": (-26, 7),
        "tisB": (6, 4),
        "dgcZ": (6, 6),
        "sulA": (5, -10),
        "recA": (6, 4),
        "lexA": (6, -9),
        "ssrA": (-26, 7),
        "rnpB": (-10, -23),
        "asr": (7, -2),
        "ydgU": (7, -2),
        "cysW": (-26, -10),
        "cysP": (7, -10),
    }
    by_sym = {r["symbol"]: r for r in valid}
    for sym, (dx, dy) in labels.items():
        if sym not in by_sym:
            continue
        r = by_sym[sym]
        ax.annotate(
            sym,
            (r["baseMean"], r["log2FC"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.2,
            color=COL_INK,
            fontweight="bold" if sym in ("recA", "sulA", "asr", "cysW", "ssrA") else "normal",
        )

    ax.set_xlabel("Mean normalized count (baseMean, log scale)")
    ax.set_ylabel("log2 Fold Change (MMC vs. Water)")
    ax.set_title("Expression-level context of unshrunken DESeq2 fold changes")
    ax.legend(loc="lower left", ncol=1, frameon=False, fontsize=7.6)
    save_both(fig, "fig1_ma_expression_bias")


def plot_responses(rows: list[dict]) -> None:
    by_sym = {r["symbol"]: r for r in rows}
    sos_syms = ["tisB", "recN", "sulA", "recA", "umuC", "umuD", "dinB", "lexA"]
    rep_syms = ["asr", "ydgU", "cysP", "cysW", "cysA", "cysU", "tsuB", "cysD", "yhiM", "cysI"]

    sos_rows = sorted([by_sym[s] for s in sos_syms], key=lambda r: r["log2FC"])
    rep_rows = sorted([by_sym[s] for s in rep_syms], key=lambda r: r["log2FC"])

    ordered = rep_rows + [None] + sos_rows  # None creates visual gap
    y_pos = []
    labels = []
    cur = 0
    for item in ordered:
        if item is None:
            cur += 0.9
            continue
        y_pos.append(cur)
        labels.append(item["symbol"])
        cur += 1

    vals = [item["log2FC"] for item in ordered if item is not None]
    cols = [COL_UP if v > 0 else COL_DN for v in vals]

    fig, ax = plt.subplots(figsize=(7.2, 4.9))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    ax.axvline(0, color=COL_INK, lw=0.8)
    ax.axvline(1, color=COL_MUTED, lw=0.6, ls="--", alpha=0.6)
    ax.axvline(-1, color=COL_MUTED, lw=0.6, ls="--", alpha=0.6)

    for y, v, c in zip(y_pos, vals, cols):
        ax.hlines(y, 0, v, color=c, lw=1.6)
        ax.scatter(v, y, color=c, s=36, zorder=3)
        pad = 0.25 if v > 0 else -0.25
        ha = "left" if v > 0 else "right"
        ax.text(v + pad, y, f"{v:+.2f}", va="center", ha=ha, fontsize=7.0, color=COL_INK)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontstyle="italic", fontsize=8.0)
    ax.set_xlim(-11.2, 7.6)
    ax.set_xlabel("log2 Fold Change (MMC vs. Water)")
    ax.set_title("Key SOS-induced and repressed genes under mitomycin C exposure")

    # Subtle group labels on open canvas
    ax.text(0.35, max(y_pos) + 0.55, "Induced: SOS / DNA-damage response",
            fontsize=7.6, fontweight="bold", color=COL_UP, ha="left", va="bottom")
    ax.text(-0.35, y_pos[len(rep_rows) - 1] + 0.55, "Repressed: Acid stress, sulfate/Cys assimilation & ydgU",
            fontsize=7.6, fontweight="bold", color=COL_DN, ha="right", va="bottom")

    ax.set_ylim(-0.8, max(y_pos) + 1.2)
    save_both(fig, "fig2_sos_vs_repressed_responses")


def plot_summary(rows: list[dict]) -> None:
    sig = [r for r in rows if not math.isnan(r["padj"]) and r["padj"] < PADJ_CUTOFF and abs(r["log2FC"]) > LFC_CUTOFF]

    # Panel A: magnitude tiers
    tiers = [
        ("1 < |log2FC| ≤ 2\n(2×–4×)", lambda x: 1.0 < x <= 2.0),
        ("2 < |log2FC| ≤ 4\n(4×–16×)", lambda x: 2.0 < x <= 4.0),
        ("|log2FC| > 4\n(>16×)", lambda x: x > 4.0),
    ]
    up_counts = [sum(1 for r in sig if r["log2FC"] > 0 and fn(abs(r["log2FC"]))) for _, fn in tiers]
    dn_counts = [sum(1 for r in sig if r["log2FC"] < 0 and fn(abs(r["log2FC"]))) for _, fn in tiers]

    # Panel B: biotypes
    bt_counts = Counter(r["biotype"] for r in sig)
    bt_items = sorted(bt_counts.items(), key=lambda kv: kv[1])
    bt_labels = [k for k, _ in bt_items]
    bt_vals = [v for _, v in bt_items]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.2))
    fig.patch.set_facecolor("white")
    for a in (ax1, ax2):
        a.set_facecolor("white")

    y1 = np.arange(len(tiers))
    ax1.barh(y1, [-c for c in dn_counts], height=0.55, color=COL_DN, alpha=0.85, label="Downregulated")
    ax1.barh(y1, up_counts, height=0.55, color=COL_UP, alpha=0.85, label="Upregulated")
    ax1.axvline(0, color=COL_INK, lw=0.75)

    for yi, dn, up in zip(y1, dn_counts, up_counts):
        ax1.text(-dn - 15, yi, str(dn), va="center", ha="right", fontsize=7.6, color=COL_INK)
        ax1.text(up + 15, yi, str(up), va="center", ha="left", fontsize=7.6, color=COL_INK)

    ax1.set_yticks(y1)
    ax1.set_yticklabels([t[0] for t in tiers], fontsize=7.8)
    ax1.set_xlim(-660, 640)
    ax1.xaxis.set_major_formatter(lambda x, pos: f"{int(abs(x))}")
    ax1.set_xlabel("Number of significant DEGs (padj < 0.05)")
    ax1.set_title("A. Fold-change magnitude distribution")
    ax1.legend(loc="upper left", frameon=False, fontsize=7.2)

    # Panel B
    y2 = np.arange(len(bt_labels))
    bar_cols = [COL_TEAL if b == "protein_coding" else "#64748B" for b in bt_labels]
    ax2.barh(y2, bt_vals, height=0.58, color=bar_cols, alpha=0.85)
    total_sig = sum(bt_vals)
    for yi, v in zip(y2, bt_vals):
        pct = 100.0 * v / total_sig
        ax2.text(v + 25, yi, f"{v} ({pct:.1f}%)", va="center", ha="left", fontsize=7.4, color=COL_INK)

    ax2.set_yticks(y2)
    ax2.set_yticklabels(bt_labels, fontsize=7.8)
    ax2.set_xlim(0, 2150)
    ax2.set_xlabel("Number of significant DEGs (|log2FC| > 1)")
    ax2.set_title("B. Biotype breakdown of DEGs")

    print(f"Summary: total sig={total_sig}, up_tiers={up_counts}, dn_tiers={dn_counts}, biotypes={dict(bt_counts)}")
    save_both(fig, "fig3_deg_magnitude_biotype")


def main() -> None:
    if STYLE_PATH.exists():
        plt.style.use(STYLE_PATH)
    rows = load_rows(IN_CSV)
    plot_volcano(rows)
    plot_ma(rows)
    plot_responses(rows)
    plot_summary(rows)


if __name__ == "__main__":
    main()
