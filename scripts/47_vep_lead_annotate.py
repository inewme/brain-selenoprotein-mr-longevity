# -*- coding: utf-8 -*-
"""47_vep_lead_annotate.py — Ensembl VEP REST (GRCh37) annotation of the three
SELENOT GTEx cis-eQTL lead variants per region (rs2049227 cerebellum,
rs113159855 BA9, rs10935815 cerebellar hemisphere).
Uses rsID endpoint POST /vep/human/id; outputs results/vep_lead_snps.csv
plus raw JSON. curl TLS is broken in this env -> python urllib.
"""
import csv, json, os, time, urllib.request

BASE = r"d:/code/bioinformatics/life/sl"
OUT_CSV = os.path.join(BASE, "results", "vep_lead_snps.csv")
OUT_RAW = os.path.join(BASE, "results", "vep_lead_snps_raw.json")

LEADS = [
    {"snp": "rs2049227",   "region": "Brain_Cerebellum",           "pos_b37": "3:150346471"},
    {"snp": "rs113159855", "region": "Brain_Frontal_Cortex_BA9",   "pos_b37": "3:150271287"},
    {"snp": "rs10935815",  "region": "Brain_Cerebellar_Hemisphere","pos_b37": "3:150364102"},
]

URL = ("https://rest.ensembl.org/vep/human/id"
       "?assembly=GRCh37&regulatory=1&canonical=1&variant_class=1"
       "&sift=s&polyphen=s&hgvs=0&numbers=0&domains=0&protein=0&uniprot=0&xref_refseq=0"
       "&gene_phenotype=0&mane=0&tsl=0&bam_edit=0&check_ref=0&minimal=0&pick=0")

def vep_post(ids):
    req = urllib.request.Request(
        URL,
        data=json.dumps({"ids": ids}).encode("utf-8"),
        headers={"Content-Type": "application/json", "Accept": "application/json",
                 "User-Agent": "selenot-mr-pipeline/1.0"},
        method="POST")
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            print("attempt %d failed: %s" % (attempt + 1, e))
            time.sleep(10)
    raise SystemExit("VEP REST failed after 3 attempts")

res = vep_post([l["snp"] for l in LEADS])
with open(OUT_RAW, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)

rows = []
by_id = {}
for item in res if isinstance(res, list) else res.get("results", []):
    by_id[item["id"]] = item

for l in LEADS:
    item = by_id.get(l["snp"])
    if item is None:
        print("MISSING", l["snp"]); continue
    regs = []
    tc = item.get("transcript_consequences") or []
    canon = None
    for t in tc:
        if t.get("canonical") == 1 and canon is None:
            canon = t
        for rf in t.get("regulatory_feature_consequences") or []:
            regs.append("%s:%s" % (rf.get("biotype", "?"), ",".join(rf.get("consequence_terms", []))))
        for rf in t.get("motif_feature_consequences") or []:
            regs.append("motif:%s" % ",".join(rf.get("consequence_terms", [])))
    regs = sorted(set(regs))
    all_terms = sorted({c for t in tc for c in t.get("consequence_terms", [])} |
                       {c for c in [item.get("most_severe_consequence")] if c} |
                       {c for ic in item.get("intergenic_consequences") or [] for c in ic.get("consequence_terms", [])})
    rows.append({
        "rsid": l["snp"], "region": l["region"], "pos_b37": l["pos_b37"],
        "variant_class": item.get("variant_class", ""),
        "most_severe_consequence": item.get("most_severe_consequence", ""),
        "consequence_terms_all": ";".join(all_terms),
        "gene_canonical": (canon or {}).get("gene_symbol", ""),
        "biotype_canonical": (canon or {}).get("biotype", ""),
        "sift_canonical": (canon or {}).get("sift_prediction", ""),
        "polyphen_canonical": (canon or {}).get("polyphen_prediction", ""),
        "regulatory": ";".join(regs) if regs else "none",
        "nearest": ";".join(item.get("most_severe_consequence", "").split(","))
    })

with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    for r in rows:
        w.writerow(r)

print("\n=== VEP annotation (GRCh37) ===")
for r in rows:
    print("%s (%s, %s): %s | gene %s | SIFT %s | PolyPhen %s | regulatory: %s"
          % (r["rsid"], r["pos_b37"], r["region"], r["consequence_terms_all"],
             r["gene_canonical"], r["sift_canonical"] or "n/a",
             r["polyphen_canonical"] or "n/a", r["regulatory"]))
print("saved:", OUT_CSV)
