# -*- coding: utf-8 -*-
"""Discover selenium-pathway protein pQTL studies in GWAS Catalog studies TSV.

Scan gwas-catalog-studies.tsv for pQTL studies of selenoproteins / selenium
pathway proteins (SELENOP, GPX3, TXN, TXNRD1/2, SELENOS/K/F/W/T, DIO1/2/3 ...).
Output: results/pqtl_candidates.tsv (accession, trait, pubmed, note)

Download decisions happen separately (each full stats file is ~370MB).
"""
import csv, os, re, sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # sl/
TSV = os.path.join(BASE, "data", "ref", "gwas-catalog-studies.tsv")
OUT = os.path.join(BASE, "results", "pqtl_candidates.tsv")

PROTEINS = [
    "selenoprotein P", "selenoprotein", "selenop", "sepp1",
    "gpx3", "glutathione peroxidase 3",
    "gpx1", "gpx4", "glutathione peroxidase",
    "thioredoxin", "txnip", "txnrd1", "txnrd2",
    "selenos", "selenok", "selenof", "selenow", "selenot",
    "selenbp", "selenon", "selenoprotein t",
    "dio1", "dio2", "dio3", "iodothyronine deiodinase",
    "selenium",
]

def main():
    if not os.path.exists(TSV):
        print("TSV not found:", TSV); sys.exit(1)
    n_seen = 0
    hits = []
    with open(TSV, "r", encoding="utf-8-sig", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        fields = rd.fieldnames or []
        # identify column names robustly
        def col(*cands):
            for c in cands:
                for f in fields:
                    if f.lower() == c.lower():
                        return f
            return None
        c_study = col("study accession")
        c_trait = col("reported trait")
        c_trait_full = col("trait")
        c_pubmed = col("pubmed id", "pubmedid")
        c_note = col("notes")
        c_init = col("initial sample size")
        c_rep = col("replication sample size")
        for row in rd:
            n_seen += 1
            blob = " | ".join(filter(None, [row.get(c_trait, ""), row.get(c_trait_full, ""), row.get(c_note, "")])).lower()
            for p in PROTEINS:
                if re.search(r"\b" + re.escape(p) + r"\b", blob) and ("pqtl" in blob or "protein quantitative" in blob or "plasma protein" in blob or "serum protein" in blob or "blood protein" in blob):
                    hits.append({
                        "study": row.get(c_study, ""),
                        "trait": row.get(c_trait, ""),
                        "pubmed": row.get(c_pubmed, ""),
                        "n_initial": row.get(c_init, ""),
                        "n_rep": row.get(c_rep, ""),
                        "match": p,
                        "note_snip": row.get(c_note, "")[:160],
                    })
                    break
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["study", "trait", "pubmed", "n_initial", "n_rep", "match", "note_snip"], delimiter="\t")
        w.writeheader()
        for h in hits:
            w.writerow(h)
    print(f"scanned {n_seen} studies, hits: {len(hits)} -> {OUT}")
    for h in hits[:60]:
        print(h["study"], "|", h["trait"][:80], "| pmid", h["pubmed"], "| n", h["n_initial"], "| match", h["match"])

if __name__ == "__main__":
    main()
