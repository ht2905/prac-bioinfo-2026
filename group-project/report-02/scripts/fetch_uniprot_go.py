"""Fetch Gene Ontology (BP, MF, CC) annotations via UniProtKB REST API.

Uses direct lookup endpoints (avoiding UniProt's transiently empty /idmapping
backend observed on 2026-12-22):
  1. /uniprotkb/accessions  -> 69 UniProtKB ACs from Swiss-Prot blastp top hits
  2. /uniprotkb/search      -> 101 RefSeq WP_* IDs from Group 04 DEGs

Outputs clean TSV tables into group-project/report-02/go/.
"""

import json
import pathlib
import re
import urllib.parse
import urllib.request

BASE = pathlib.Path(__file__).resolve().parent.parent
BLAST_DIR = BASE / "blast"
GO_DIR = BASE / "go"
GO_DIR.mkdir(parents=True, exist_ok=True)

API = "https://rest.uniprot.org/uniprotkb"
FIELDS = "accession,id,reviewed,protein_name,gene_names,organism_name,go_p,go_f,go_c,xref_refseq"
NEXT_LINK_RE = re.compile(r'<([^>]+)>;\s*rel="next"')


def get_json(url: str) -> dict:
    with urllib.request.urlopen(url, timeout=60) as resp:
        return json.loads(resp.read().decode("utf-8"))


def get_paginated_results(url: str) -> list[dict]:
    results: list[dict] = []
    next_url: str | None = url
    while next_url:
        with urllib.request.urlopen(next_url, timeout=60) as resp:
            payload = json.loads(resp.read().decode("utf-8"))
            results.extend(payload.get("results", []))
            link = resp.headers.get("Link", "")
            m = NEXT_LINK_RE.search(link)
            next_url = m.group(1) if m else None
    return results


def fetch_by_accessions(accs: list[str]) -> dict[str, dict]:
    found: dict[str, dict] = {}
    for i in range(0, len(accs), 50):
        chunk = ",".join(accs[i : i + 50])
        url = f"{API}/accessions?accessions={urllib.parse.quote(chunk)}&fields={FIELDS}"
        for entry in get_json(url).get("results", []):
            found[entry["primaryAccession"]] = entry
    return found


def fetch_by_refseq(wp_ids: list[str]) -> dict[str, dict]:
    # Request xref_refseq so each returned UniProt entry maps back to its exact WP_* ID.
    wp_set = set(wp_ids)
    candidates: dict[str, list[dict]] = {wp: [] for wp in wp_ids}
    for i in range(0, len(wp_ids), 10):
        chunk = wp_ids[i : i + 10]
        query = " OR ".join(f"xref:refseq-{wp}" for wp in chunk)
        url = (
            f"{API}/search?query={urllib.parse.quote(query)}"
            f"&fields={FIELDS}&size=500"
        )
        for entry in get_paginated_results(url):
            for xref in entry.get("uniProtKBCrossReferences", []):
                if xref.get("database") == "RefSeq":
                    rid = xref.get("id", "")
                    if rid in wp_set:
                        candidates[rid].append(entry)

    # Prefer reviewed (Swiss-Prot), then L. johnsonii, then most GO terms.
    best: dict[str, dict] = {}
    for wp, entries in candidates.items():
        if not entries:
            continue
        def score(e: dict) -> tuple[int, int, int]:
            is_rev = 1 if "reviewed" in e.get("entryType", "").lower() and "unreviewed" not in e.get("entryType", "").lower() else 0
            org = e.get("organism", {}).get("scientificName", "")
            is_lj = 1 if "johnsonii" in org.lower() else 0
            n_go = sum(1 for x in e.get("uniProtKBCrossReferences", []) if x.get("database") == "GO")
            return (is_rev, is_lj, n_go)
        best[wp] = max(entries, key=score)
    return best


def extract_row(query_id: str, entry: dict) -> list[str]:
    acc = entry.get("primaryAccession", "")
    entry_name = entry.get("uniProtkbId", "")
    entry_type = entry.get("entryType", "")
    organism = entry.get("organism", {}).get("scientificName", "")

    pname = ""
    desc = entry.get("proteinDescription", {})
    rec = desc.get("recommendedName") or {}
    if rec.get("fullName"):
        pname = rec["fullName"].get("value", "")
    elif desc.get("submissionNames"):
        pname = desc["submissionNames"][0].get("fullName", {}).get("value", "")

    genes = "; ".join(
        g["geneName"]["value"]
        for g in entry.get("genes", [])
        if g.get("geneName", {}).get("value")
    )

    go_bp, go_mf, go_cc = [], [], []
    for xref in entry.get("uniProtKBCrossReferences", []):
        if xref.get("database") != "GO":
            continue
        go_id = xref.get("id", "")
        term = next(
            (p.get("value", "") for p in xref.get("properties", []) if p.get("key") == "GoTerm"),
            "",
        )
        if term.startswith("P:"):
            go_bp.append(f"{term[2:]} [{go_id}]")
        elif term.startswith("F:"):
            go_mf.append(f"{term[2:]} [{go_id}]")
        elif term.startswith("C:"):
            go_cc.append(f"{term[2:]} [{go_id}]")

    return [
        query_id, acc, entry_name, entry_type, organism, pname, genes,
        "; ".join(go_bp), "; ".join(go_mf), "; ".join(go_cc),
    ]


def save_tsv(query_ids: list[str], mapping: dict[str, dict], out_path: pathlib.Path) -> None:
    header = [
        "query_id", "uniprot_acc", "entry_name", "entry_type", "organism",
        "protein_name", "gene_names", "go_bp", "go_mf", "go_cc",
    ]
    rows = [extract_row(q, mapping[q]) for q in query_ids if q in mapping]
    with out_path.open("w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(s.replace("\t", " ") for s in r) + "\n")
    has_go = sum(1 for r in rows if r[7] or r[8] or r[9])
    has_bp = sum(1 for r in rows if r[7])
    has_mf = sum(1 for r in rows if r[8])
    has_cc = sum(1 for r in rows if r[9])
    print(
        f"{out_path.name}: {len(rows)}/{len(query_ids)} mapped, "
        f"{has_go} with >=1 GO (BP={has_bp}, MF={has_mf}, CC={has_cc})"
    )


def main() -> None:
    sp_ids = [
        line.strip()
        for line in (BLAST_DIR / "top_hit_uniprot_accessions.txt").read_text().splitlines()
        if line.strip()
    ]
    sp_map = fetch_by_accessions(sp_ids)
    save_tsv(sp_ids, sp_map, GO_DIR / "uniprot_go_swissprot.tsv")

    wp_ids = [
        line.strip()
        for line in (BLAST_DIR / "refseq_protein_accessions.txt").read_text().splitlines()
        if line.strip()
    ]
    wp_map = fetch_by_refseq(wp_ids)
    save_tsv(wp_ids, wp_map, GO_DIR / "uniprot_go_refseq.tsv")


if __name__ == "__main__":
    main()
