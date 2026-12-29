"""Plot top GO Biological Process (BP), Molecular Function (MF), and
Cellular Component (CC) terms from Group 04's UniProt GO mapping TSVs.

Run: uv run python3 group-project/report-02/scripts/plot_go_summary.py
"""

from collections import Counter
import csv
import pathlib
import re

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

BASE = pathlib.Path(__file__).resolve().parent.parent
BLAST_DIR = BASE / "blast"
GO_DIR = BASE / "go"
FIG_OUT_DIR = BASE / "figures" / "generated"

GO_TERM_RE = re.compile(r"^(.*?)\s*\[(GO:\d+)\]$")
ONTOLOGIES = [
    ("go_bp", "Biological Process (BP)", "#1d4ed8"),
    ("go_mf", "Molecular Function (MF)", "#0f766e"),
    ("go_cc", "Cellular Component (CC)", "#b45309"),
]
# Biologically invalid CC terms for Gram-positive Lactobacillus johnsonii
# (eukaryotic Swiss-Prot cross-kingdom hits & inherited PBP1A Gram-negative term).
EXCLUDED_CC_IDS = {
    "GO:0009507": "chloroplast",
    "GO:0005774": "vacuolar membrane",
    "GO:0030288": "outer membrane-bounded periplasmic space",
}

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"


def read_tsv(path: pathlib.Path) -> list[dict]:
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def expand_swissprot_to_degs(go_rows: list[dict], hits_path: pathlib.Path) -> list[dict]:
    """Map unique UniProt GO rows back to individual DEG top hits."""
    by_acc = {r["uniprot_acc"]: r for r in go_rows}
    expanded: list[dict] = []
    for hit in read_tsv(hits_path):
        row = by_acc.get(hit["uniprot_acc"])
        assert row is not None, f"Missing GO row for {hit['uniprot_acc']}"
        expanded.append({**row, "deg_gene_id": hit["gene_id"]})
    return expanded


def count_terms(
    rows: list[dict],
    col: str,
    top_n: int = 10,
    excluded_ids: set[str] | None = None,
) -> tuple[list[tuple[str, int]], int, int, list[str]]:
    """Return (top_n_terms, cutoff_count, extra_tied_at_cutoff, excluded_labels)."""
    counts: Counter[str] = Counter()
    excluded_seen: set[str] = set()
    for row in rows:
        raw = row.get(col, "").strip()
        if not raw:
            continue
        # Deduplicate per DEG/protein so one gene counts at most once per term.
        terms: set[str] = set()
        for item in raw.split(";"):
            item = item.strip()
            if not item:
                continue
            m = GO_TERM_RE.match(item)
            if not m:
                continue
            label, go_id = m.group(1).strip(), m.group(2)
            if excluded_ids and go_id in excluded_ids:
                excluded_seen.add(f"{label} [{go_id}]")
                continue
            terms.add(label)
        counts.update(terms)

    top = counts.most_common(top_n)
    cutoff = top[-1][1] if len(top) == top_n else 0
    total_at_cutoff = sum(1 for _, v in counts.items() if v == cutoff)
    shown_at_cutoff = sum(1 for _, v in top if v == cutoff)
    extra_tied = max(0, total_at_cutoff - shown_at_cutoff)
    return top, cutoff, extra_tied, sorted(excluded_seen)


def plot_dataset(
    rows: list[dict],
    title: str,
    subtitle: str,
    out_name: str,
) -> None:
    n_go = sum(1 for r in rows if r["go_bp"] or r["go_mf"] or r["go_cc"])
    print(f"\n[{title}] {len(rows)} rows, {n_go} with >=1 GO term")

    fig, axes = plt.subplots(3, 1, figsize=(9.4, 9.3), constrained_layout=True)
    fig.get_layout_engine().set(rect=(0.0, 0.035, 1.0, 0.895), h_pad=0.14)

    fig.suptitle(
        f"Top GO Terms — {title}",
        fontsize=13,
        fontweight="bold",
        x=0.035,
        y=0.972,
        ha="left",
        color="#111827",
    )
    fig.text(
        0.035,
        0.936,
        subtitle,
        fontsize=9.2,
        color="#4b5563",
        ha="left",
    )

    all_excluded: list[str] = []
    for ax, (col, label, color) in zip(axes, ONTOLOGIES):
        excl = set(EXCLUDED_CC_IDS) if col == "go_cc" else None
        top, cutoff, extra_tied, excluded_seen = count_terms(
            rows, col, top_n=10, excluded_ids=excl
        )
        all_excluded.extend(excluded_seen)
        print(f"  {label}: {top[:5]} | +{extra_tied} tied at {cutoff} | excluded={excluded_seen}")

        # Reverse so highest count sits at the top.
        terms = [t for t, _ in reversed(top)]
        vals = [v for _, v in reversed(top)]

        bars = ax.barh(terms, vals, color=color, height=0.68)
        ax.set_title(label, loc="left", fontsize=10.5, fontweight="bold", pad=6, color="#111827")
        if extra_tied > 0:
            ax.set_title(
                f"top 10 shown; +{extra_tied} tied at count = {cutoff}",
                loc="right",
                fontsize=8,
                color="#6b7280",
                pad=6,
            )
        ax.set_xlim(0, max(vals) * 1.16 if vals else 1)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.grid(axis="x", linestyle="--", alpha=0.35, color="#9ca3af")
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", labelsize=9)
        ax.tick_params(axis="x", labelsize=8.5)

        for bar, val in zip(bars, vals):
            ax.text(
                val + max(vals) * 0.015,
                bar.get_y() + bar.get_height() / 2,
                str(val),
                va="center",
                ha="left",
                fontsize=8.5,
                color="#1f2937",
            )

    axes[-1].set_xlabel("Number of mapped DEG proteins", fontsize=10)
    if all_excluded:
        note = "Excluded non-Gram-positive CC artifacts: " + "; ".join(all_excluded)
        fig.text(0.035, 0.012, note, fontsize=7.6, color="#6b7280", ha="left")

    FIG_OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_png = FIG_OUT_DIR / f"{out_name}.png"
    out_pdf = FIG_OUT_DIR / f"{out_name}.pdf"
    fig.savefig(out_png, dpi=300, facecolor="white")
    fig.savefig(out_pdf, facecolor="white")
    plt.close(fig)
    print(f"Saved {out_png} and {out_pdf}")


def main() -> None:
    refseq_rows = read_tsv(GO_DIR / "uniprot_go_refseq.tsv")
    n_refseq_go = sum(1 for r in refseq_rows if r["go_bp"] or r["go_mf"] or r["go_cc"])
    plot_dataset(
        refseq_rows,
        "RefSeq Protein DEGs (93/101 mapped)",
        f"L. johnsonii N6.2 bile stress DEGs (93/101 cleaned DEGs mapped to UniProt; {n_refseq_go} with GO annotations)",
        "go_bp_mf_cc_refseq",
    )

    sp_unique_rows = read_tsv(GO_DIR / "uniprot_go_swissprot.tsv")
    sp_deg_rows = expand_swissprot_to_degs(
        sp_unique_rows, BLAST_DIR / "degs_swissprot_top_hits.tsv"
    )
    n_sp_go = sum(1 for r in sp_deg_rows if r["go_bp"] or r["go_mf"] or r["go_cc"])
    plot_dataset(
        sp_deg_rows,
        "Swiss-Prot Top Hits (72 DEGs across 69 entries)",
        f"L. johnsonii N6.2 bile stress DEGs (72 DEG hits across {len(sp_unique_rows)} unique Swiss-Prot entries; {n_sp_go} DEGs with GO annotations)",
        "go_bp_mf_cc_swissprot",
    )


if __name__ == "__main__":
    main()
