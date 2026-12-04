# -*- coding: utf-8 -*-
"""Resolve GCST accessions for selenium-pathway pQTL studies by PMID (v1 API).

For each candidate PMID, query /gwas/rest/api/studies/search/findByPubmedId
and list accession, trait, sample size, full-stats availability.
Output: results/pqtl_accessions.tsv
"""
import csv, json, os, subprocess, sys, time

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results", "pqtl_accessions.tsv")

PMIDS = [
    ("40789849", "Yang2025"), ("40883583", "Kuliesius2025"),
    ("39528825", "Western2025"), ("42054495", "Western2025b"),
    ("34648354", "Pietzner2021"), ("29875488", "Sun2018_decode"),
    ("37794183", "Dhindsa2023"), ("39789286", "Loya2025"),
    ("41507467", "Soremekun2025"), ("35078996", "Gudjonsson2021"),
]

KW = ["selenop", "selenium", "gpx", "glutathione peroxidase", "thioredoxin",
      "txnr", "deiodinase", "15 kda selenoprotein", "sepsecs", "selenoprotein p",
      "pstk", "sep15", "vimp", "sepp1"]

def curl_json(url, timeout=90):
    r = subprocess.run(["curl.exe", "-s", "-m", str(timeout), url],
                       capture_output=True, text=True)
    return json.loads(r.stdout)

def main():
    rows = []
    for pmid, label in PMIDS:
        page = 0
        try:
            while True:
                url = (f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies"
                       f"?pubmedId={pmid}&size=100&page={page}")
                d = curl_json(url)
                emb = d.get("_embedded", {}).get("studies", [])
                if not emb:
                    break
                for s in emb:
                    trait = (s.get("disease_trait") or "").strip()
                    tl = trait.lower()
                    acc = s.get("accession_id", "")
                    if not any(k in tl for k in KW):
                        continue
                    rows.append({
                        "study": label, "pmid": pmid, "accession": acc,
                        "trait": trait,
                        "n_initial": s.get("initial_sample_size", ""),
                        "full_stats": s.get("full_summary_stats_available", ""),
                        "stats_link": (s.get("full_summary_stats") or ""),
                    })
                page_info = d.get("page", {})
                if page + 1 >= page_info.get("totalPages", 1):
                    break
                page += 1
                time.sleep(0.5)
        except Exception as e:
            print("ERR", pmid, label, type(e).__name__, str(e)[:120], flush=True)
        print(label, pmid, "done, cumulative hits:", len(rows), flush=True)
        time.sleep(1)
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["study", "pmid", "accession", "trait", "n_initial", "full_stats", "stats_link"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print("total:", len(rows), "->", OUT)
    for r in rows:
        print(r["accession"], "|", r["trait"][:70], "|", r["study"], "| n=", r["n_initial"][:40], "| stats:", r["full_stats"])

if __name__ == "__main__":
    main()
