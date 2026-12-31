#!/usr/bin/env python3
"""Summarize and annotate raw Galaxy DESeq2 output for Final Exam (CIP vs. Water).

Case study: Ciprofloxacin vs. water vehicle (E. coli K-12 MG1655, PRJNA910221 / GSE220559).
Requires:   Python 3.10+ (standard library only).

Usage:
    uv run python3 final-exam-prep/scripts/summarize_deseq2_cip.py

Inputs:
    - Raw headerless 7-column Galaxy DESeq2 table (lfc_shrinkage_type = none):
      gene_id, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
      saved at final-exam-prep/results/deseq2/deseq2_results.tsv
    - RefSeq GTF annotation (GCF_000005845.2 / ASM584v2 genomic.gtf)

Output:
    - Annotated CSV at final-exam-prep/results/deseq2/deseq2_annotated.csv
      sorted by (padj, -|log2FoldChange|), joined strictly on gene_id.
"""

from pathlib import Path
import csv
import math
import re


SCRIPT_DIR = Path(__file__).resolve().parent
EXAM_DIR = SCRIPT_DIR.parent
REPO_ROOT = EXAM_DIR.parent

GTF_PATH = REPO_ROOT / "lectures/lecture-06/data/ref/ncbi_dataset/data/GCF_000005845.2/genomic.gtf"
DESEQ_PATH = EXAM_DIR / "results/deseq2/deseq2_results.tsv"
OUT_CSV = EXAM_DIR / "results/deseq2/deseq2_annotated.csv"

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0  # |FC| >= 2x (also reports |log2FC| > 2 for >= 4x)

SOS_GENES = ("b2699", "b4043", "b0958", "b0231", "b1184", "b1183", "b2616", "b4618", "b4613", "b1848")
CIP_TARGETS = ("b2231", "b3699", "b3019", "b3030", "b1274")  # gyrA, gyrB, parC, parE, topA
BG_NCRNAS = ("b2621", "b3123")  # ssrA, rnpB


def parse_float(val: str) -> float:
    return math.nan if val in ("", "NA", "NaN", "nan") else float(val)


def load_gtf_annotations(gtf_path: Path) -> dict[str, tuple[str, str]]:
    ann: dict[str, tuple[str, str]] = {}
    attr_re = re.compile(r'(\w+)\s+"([^"]*)"')
    with gtf_path.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            attrs = dict(attr_re.findall(parts[8]))
            gid = attrs["gene_id"]
            ann[gid] = (attrs.get("gene", gid), attrs.get("gene_biotype", "unknown"))
    assert len(ann) > 4000, f"Unexpected GTF gene count: {len(ann)}"
    return ann


def load_deseq2(path: Path, ann: dict[str, tuple[str, str]]) -> list[dict]:
    rows: list[dict] = []
    with path.open(encoding="utf-8") as fh:
        for i, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            if i == 1 and cols[1] == "baseMean":
                continue
            assert len(cols) == 7, (
                f"Expected 7 columns at line {i} (keep lfc_shrinkage_type=none), got {len(cols)}"
            )
            gid = cols[0]
            symbol, biotype = ann.get(gid, (gid, "unknown"))
            padj = parse_float(cols[6])
            if not math.isnan(padj):
                assert 0.0 <= padj <= 1.0, f"padj out of bounds for {gid}: {padj}"
            rows.append(
                {
                    "gene_id": gid,
                    "gene_symbol": symbol,
                    "gene_biotype": biotype,
                    "baseMean": parse_float(cols[1]),
                    "log2FoldChange": parse_float(cols[2]),
                    "lfcSE": parse_float(cols[3]),
                    "stat": parse_float(cols[4]),
                    "pvalue": parse_float(cols[5]),
                    "padj": padj,
                }
            )
    required = set(SOS_GENES[:6]) | set(CIP_TARGETS) | set(BG_NCRNAS)
    present = {r["gene_id"] for r in rows} & required
    assert present == required, f"Missing marker genes: {sorted(required - present)}"
    return rows


def sort_key(r: dict) -> tuple[bool, float, float]:
    padj = r["padj"]
    lfc = r["log2FoldChange"]
    return (
        math.isnan(padj),
        padj if not math.isnan(padj) else math.inf,
        -abs(lfc) if not math.isnan(lfc) else 0.0,
    )


def print_table(title: str, rows: list[dict]) -> None:
    print(f"\n=== {title} ===")
    print(f"{'gene_id':<8} {'symbol':<8} {'biotype':<15} {'baseMean':>10} {'log2FC':>8} {'padj':>11} {'flag':<8}")
    for r in rows:
        flag = "lowBM" if r["baseMean"] < 20 else ""
        print(
            f"{r['gene_id']:<8} {r['gene_symbol']:<8} {r['gene_biotype']:<15} "
            f"{r['baseMean']:>10.1f} {r['log2FoldChange']:>8.2f} {r['padj']:>11.2e} {flag:<8}"
        )


def main() -> None:
    if not DESEQ_PATH.exists():
        raise FileNotFoundError(
            f"Missing {DESEQ_PATH}. Download the raw DESeq2 result file from Galaxy "
            f"and save it to {DESEQ_PATH}."
        )
    ann = load_gtf_annotations(GTF_PATH)
    rows = load_deseq2(DESEQ_PATH, ann)
    rows.sort(key=sort_key)

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "gene_id", "gene_symbol", "gene_biotype", "baseMean",
        "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
    ]
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    all_zero = [r for r in rows if math.isnan(r["log2FoldChange"])]
    cooks = [r for r in rows if not math.isnan(r["log2FoldChange"]) and math.isnan(r["pvalue"])]
    ind_filt = [r for r in rows if not math.isnan(r["pvalue"]) and math.isnan(r["padj"])]
    tested = len(rows) - len(all_zero) - len(cooks) - len(ind_filt)

    sig_1 = [
        r for r in rows
        if not math.isnan(r["padj"]) and r["padj"] < PADJ_CUTOFF and abs(r["log2FoldChange"]) > LFC_CUTOFF
    ]
    sig_2 = [
        r for r in rows
        if not math.isnan(r["padj"]) and r["padj"] < PADJ_CUTOFF and abs(r["log2FoldChange"]) > 2.0
    ]
    up_all = [r for r in sig_1 if r["log2FoldChange"] > 0]
    dn_all = [r for r in sig_1 if r["log2FoldChange"] < 0]
    up_pc = [r for r in up_all if r["gene_biotype"] == "protein_coding"]
    dn_pc = [r for r in dn_all if r["gene_biotype"] == "protein_coding"]
    up_lfc = sorted(up_pc, key=lambda r: r["log2FoldChange"], reverse=True)
    dn_lfc = sorted(dn_pc, key=lambda r: r["log2FoldChange"])

    print(f"Loaded {len(rows)} genes from {DESEQ_PATH.name} (tested={tested})")
    print(f"NA padj breakdown: all_zero={len(all_zero)} | cooks_outliers={len(cooks)} | ind_filt={len(ind_filt)}")
    if cooks:
        print("Cook's-distance outliers:", ", ".join(f"{r['gene_symbol']}({r['gene_id']})" for r in cooks))

    print(f"DEGs (padj < {PADJ_CUTOFF}, |log2FC| > {LFC_CUTOFF:g}): {len(sig_1)} ({len(up_all)} up, {len(dn_all)} down)")
    print(
        f"DEGs (padj < {PADJ_CUTOFF}, |log2FC| > 2): {len(sig_2)} "
        f"({sum(r['log2FoldChange'] > 0 for r in sig_2)} up, {sum(r['log2FoldChange'] < 0 for r in sig_2)} down)"
    )

    print_table("Top 10 Upregulated (protein_coding, sorted by padj then |log2FC|)", up_pc[:10])
    print_table("Top 10 Downregulated (protein_coding, sorted by padj then |log2FC|)", dn_pc[:10])
    print_table("Top 10 Upregulated by |log2FC| (protein_coding, unshrunken check)", up_lfc[:10])
    print_table("Top 10 Downregulated by |log2FC| (protein_coding, unshrunken check)", dn_lfc[:10])

    by_id = {r["gene_id"]: r for r in rows}
    print_table("SOS DNA-Damage Response Genes", [by_id[g] for g in SOS_GENES if g in by_id])
    print_table("Ciprofloxacin Drug Targets & Topoisomerase I", [by_id[g] for g in CIP_TARGETS])
    print_table("Background ncRNA Stability Check (ssrA, rnpB)", [by_id[g] for g in BG_NCRNAS])

    print(f"\nWrote {OUT_CSV}")


if __name__ == "__main__":
    main()
