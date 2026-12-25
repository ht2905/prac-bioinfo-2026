#!/usr/bin/env python3
"""Summarize and annotate raw Galaxy DESeq2 output (E. coli K-12 MG1655).

Case study: Mitomycin C vs. water vehicle (PRJNA910221 / GSE220559).
Author:     Tran Quoc Hoang (BT338IU — Practice in Bioinformatics, Lecture 06)
Requires:   Python 3.10+ (standard library only; no third-party packages).

Usage (inside repo layout):
    python3 scripts/02_summarize_deseq2.py

Inputs (edit the path constants below if running standalone):
    - Raw headerless 7-column Galaxy DESeq2 table (`lfc_shrinkage_type = none`):
      gene_id, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
    - RefSeq GTF annotation (GCF_000005845.2 / ASM584v2 genomic.gtf)

Output:
    - Annotated CSV sorted by adjusted p-value (`padj`), joined strictly on
      `gene_id` (RefSeq contains duplicate gene symbol `insI2`).
"""

from pathlib import Path
import csv
import math
import re


L06_DIR = Path(__file__).resolve().parent.parent
GTF_PATH = L06_DIR / "data/ref/ncbi_dataset/data/GCF_000005845.2/genomic.gtf"
DESEQ_PATH = L06_DIR / "results/deseq2/deseq2_results.tsv"
OUT_CSV = L06_DIR / "results/deseq2/deseq2_annotated.csv"

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0  # |FC| >= 2x (use 2.0 for strict |FC| >= 4x)
SOS_GENES = ("b2699", "b4043", "b0958", "b0231", "b1184", "b1183")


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
                continue  # tolerate header row if exported with one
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
    present_sos = {r["gene_id"] for r in rows} & set(SOS_GENES)
    assert present_sos == set(SOS_GENES), f"Missing SOS genes: {set(SOS_GENES) - present_sos}"
    return rows


def print_table(title: str, rows: list[dict]) -> None:
    print(f"\n=== {title} ===")
    print(f"{'gene_id':<8} {'symbol':<8} {'biotype':<15} {'baseMean':>10} {'log2FC':>8} {'padj':>11}")
    for r in rows:
        print(
            f"{r['gene_id']:<8} {r['gene_symbol']:<8} {r['gene_biotype']:<15} "
            f"{r['baseMean']:>10.1f} {r['log2FoldChange']:>8.2f} {r['padj']:>11.2e}"
        )


def main() -> None:
    if not DESEQ_PATH.exists():
        raise FileNotFoundError(
            f"Missing {DESEQ_PATH}. Download the raw DESeq2 result file from Galaxy "
            f"and save it to {DESEQ_PATH}."
        )
    ann = load_gtf_annotations(GTF_PATH)
    rows = load_deseq2(DESEQ_PATH, ann)
    rows.sort(key=lambda r: (math.isnan(r["padj"]), r["padj"]))

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["gene_id", "gene_symbol", "gene_biotype", "baseMean",
                  "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    sig_1 = [
        r for r in rows
        if not math.isnan(r["padj"]) and r["padj"] < PADJ_CUTOFF and abs(r["log2FoldChange"]) > LFC_CUTOFF
    ]
    sig_2 = [r for r in rows if not math.isnan(r["padj"]) and r["padj"] < PADJ_CUTOFF and abs(r["log2FoldChange"]) > 2.0]
    up_padj = [r for r in sig_1 if r["log2FoldChange"] > 0]
    dn_padj = [r for r in sig_1 if r["log2FoldChange"] < 0]
    up_lfc = sorted(up_padj, key=lambda r: r["log2FoldChange"], reverse=True)
    dn_lfc = sorted(dn_padj, key=lambda r: r["log2FoldChange"])

    print(f"Loaded {len(rows)} genes from {DESEQ_PATH.name}")
    print(f"DEGs (padj < {PADJ_CUTOFF}, |log2FC| > {LFC_CUTOFF:g}): {len(sig_1)} ({len(up_padj)} up, {len(dn_padj)} down)")
    print(f"DEGs (padj < {PADJ_CUTOFF}, |log2FC| > 2): {len(sig_2)} "
          f"({sum(r['log2FoldChange'] > 0 for r in sig_2)} up, {sum(r['log2FoldChange'] < 0 for r in sig_2)} down)")

    print_table("Top 10 Upregulated by padj (padj < 0.05, log2FC > 1)", up_padj[:10])
    print_table("Top 10 Downregulated by padj (padj < 0.05, log2FC < -1)", dn_padj[:10])
    print_table("Top 10 Upregulated by |log2FC| (unshrunken check)", up_lfc[:10])
    print_table("Top 10 Downregulated by |log2FC| (unshrunken check)", dn_lfc[:10])

    by_id = {r["gene_id"]: r for r in rows}
    print_table("SOS DNA-Damage Response Genes", [by_id[g] for g in SOS_GENES])

    print(f"\nWrote {OUT_CSV}")


if __name__ == "__main__":
    main()
