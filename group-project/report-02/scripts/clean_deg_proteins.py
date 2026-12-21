"""Clean Galaxy gffread protein FASTA (108 CDS) for Report 2 BLAST & AlphaFold 3.

Dataset: Lactobacillus johnsonii N6.2 (PRJNA964723, RefSeq GCF_000498675.1),
         BT338IU Group 04 Lab Report 2.
Runtime: Python 3.10+, standard library only (`uv run python3 clean_deg_proteins.py`).

Expected inputs relative to this script (`<report-02>/scripts/clean_deg_proteins.py`):
- ../fasta/degs_108_proteins.faa   (raw Galaxy gffread -y output)
- ../../ref/genomic.gtf            (RefSeq GCF_000498675.1 annotation)
- ../../dge/group-04_deseq2_significant.tsv

Fixes three known gffread (2.2.1.4+galaxy0) quirks on RefSeq GCF_000498675.1:
1. Remaps `unassigned_transcript_*` headers to `gene_id` (`T285_RS*`) + `protein_id` (`WP_*`).
2. Drops the 7 `pseudogene` CDS records (which contain 86 internal `.` stop codons).
3. Corrects bacterial genetic-code-11 alternative start codons (GTG/TTG/ATT -> V/L/I
   under gffread's standard code 1) to initiator methionine (`M`).

Note: Count assertions (`108` -> `101`, `111`, `7`) are dataset-specific invariants
for Group 04's run, included for reproducibility auditing.
"""

import csv
from pathlib import Path
import re
import statistics

REPORT_DIR = Path(__file__).resolve().parent.parent
PROJECT_DIR = REPORT_DIR.parent

IN_FASTA = REPORT_DIR / "fasta" / "degs_108_proteins.faa"
OUT_FASTA = REPORT_DIR / "fasta" / "degs_101_proteins.faa"
GTF_PATH = PROJECT_DIR / "ref" / "genomic.gtf"
DESEQ_TSV = PROJECT_DIR / "dge" / "group-04_deseq2_significant.tsv"

STD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header, chunks = None, []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line[1:].split()[0], []
        else:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def load_deg_biotypes(tsv_path: Path) -> dict[str, str]:
    biotypes: dict[str, str] = {}
    with tsv_path.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fc = float(row["log2FoldChange"])
            padj = float(row["padj"])
            if (fc > 2.0 or fc < -2.0) and padj < 0.05:
                biotypes[row["gene_id"]] = row["gene_biotype"]
    return biotypes


def load_gtf_cds_meta(gtf_path: Path) -> dict[str, tuple[str, str, str]]:
    """Map transcript_id -> (gene_id, protein_id, product) from CDS rows."""
    meta: dict[str, tuple[str, str, str]] = {}
    for line in gtf_path.read_text().splitlines():
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] != "CDS":
            continue
        attr = cols[8]
        m_tid = re.search(r'transcript_id "([^"]+)"', attr)
        m_gid = re.search(r'gene_id "([^"]+)"', attr)
        if not (m_tid and m_gid):
            continue
        m_pid = re.search(r'protein_id "([^"]+)"', attr)
        m_prod = re.search(r'product "([^"]+)"', attr)
        meta[m_tid.group(1)] = (
            m_gid.group(1),
            m_pid.group(1) if m_pid else "no_protein_id",
            m_prod.group(1) if m_prod else "uncharacterized protein",
        )
    return meta


def wrap_seq(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def main() -> None:
    raw_records = read_fasta(IN_FASTA)
    biotypes = load_deg_biotypes(DESEQ_TSV)
    cds_meta = load_gtf_cds_meta(GTF_PATH)

    assert len(raw_records) == 108, f"Expected 108 input records, got {len(raw_records)}"
    assert len(biotypes) == 111, f"Expected 111 filtered DEGs, got {len(biotypes)}"

    dropped_pseudo: list[str] = []
    fixed_starts: list[tuple[str, str, str]] = []
    cleaned: list[tuple[str, str]] = []

    for old_id, seq in raw_records:
        assert old_id in cds_meta, f"Transcript ID not found in GTF CDS: {old_id}"
        gene_id, protein_id, product = cds_meta[old_id]
        biotype = biotypes[gene_id]

        if biotype == "pseudogene":
            dropped_pseudo.append(gene_id)
            continue
        assert biotype == "protein_coding", f"Unexpected biotype {biotype} for {gene_id}"

        # Fix bacterial table-11 alternative start codons translated by gffread (table 1)
        if seq[0] != "M":
            assert seq[0] in {"V", "L", "I"}, f"Unexpected start residue {seq[0]} in {gene_id}"
            fixed_starts.append((gene_id, protein_id, seq[0]))
            seq = "M" + seq[1:]

        assert set(seq) <= STD_AA, f"Non-standard residue in {gene_id}: {set(seq) - STD_AA}"
        header = f"{gene_id} {protein_id} {product} [old_id={old_id}]"
        cleaned.append((header, seq))

    assert len(dropped_pseudo) == 7, f"Expected 7 pseudogenes dropped, got {len(dropped_pseudo)}"
    assert len(cleaned) == 101, f"Expected 101 protein_coding outputs, got {len(cleaned)}"

    OUT_FASTA.write_text(
        "\n".join(f">{h}\n{wrap_seq(s)}" for h, s in cleaned) + "\n"
    )

    lengths = [len(s) for _, s in cleaned]
    print(f"Input:  {IN_FASTA.name} ({len(raw_records)} CDS records)")
    print(f"Output: {OUT_FASTA.name} ({len(cleaned)} protein_coding records)")
    print(f"Dropped pseudogenes ({len(dropped_pseudo)}): {', '.join(sorted(dropped_pseudo))}")
    print(f"Start codons corrected to M ({len(fixed_starts)}):")
    for gid, pid, orig in fixed_starts:
        print(f"  {gid} ({pid}): {orig} -> M")
    print(
        f"Length distribution (aa): min={min(lengths)}, "
        f"median={statistics.median(lengths)}, max={max(lengths)}"
    )
    print("\nFirst 5 cleaned headers:")
    for h, s in cleaned[:5]:
        print(f"  >{h} ({len(s)} aa, start={s[:6]}...)")


if __name__ == "__main__":
    main()
