# -*- coding: utf-8 -*-
"""Scan selenium-pathway protein pQTL GWAS for genome-wide-significant cis
variants (gene ±1 Mb), liftOver GRCh38 -> GRCh37, write small TSVs for
45_selenium_pqtl_ext_mr.R.
Gene coords from Ensembl REST lookup (GRCh38), verified 2026-12-02.
Output columns: chr,pos37,pos38,ea,nea,beta,se,eaf,p,n,rs
"""
import gzip, os, csv
from liftover import ChainFile

BASE = r"D:\code\bioinformatics\life\sl"
CHAIN = os.path.join(BASE, "data", "ref", "hg38ToHg19.over.chain")
OUT_DIR = os.path.join(BASE, "results", "coloc_tmp", "pqtl_scan")
os.makedirs(OUT_DIR, exist_ok=True)
ch = ChainFile(CHAIN)
P_SIG = 5e-8

# protein -> (chr, start, end) GRCh38 (Ensembl REST)
COORDS = {
    "TXN":     ("9",  110243810, 110256636),
    "TXNRD1":  ("12", 104215773, 104352786),
    "SELENOW": ("19", 47778508,  47784686),
    "SELENOS": ("15", 101270329, 101277500),
    "GPX1":    ("3",  49357174,  49358605),
}

# dataset -> (protein, source, filename, n_total, build)
FILES = [
    ("TXN",     "Western2025",   "GCST90427482.tsv.gz",         3506, "GRCh38"),
    ("TXN",     "Sun2018_decode","GCST90242999_GRCh37.tsv.gz",  3301, "GRCh37"),
    ("TXNRD1",  "Sun2018_decode","GCST90243003_GRCh37.tsv.gz",  3301, "GRCh37"),
    ("SELENOW", "Western2025",   "GCST90423244.tsv.gz",         2721, "GRCh38"),
    ("SELENOS", "Western2025",   "GCST90421417.tsv.gz",         3506, "GRCh38"),
    ("SELENOS", "Sun2018_decode","GCST90242741_GRCh37.tsv.gz",  3301, "GRCh37"),
    ("GPX1",    "Western2025",   "GCST90422750.tsv.gz",         2721, "GRCh38"),
]

def find(cols, *cands):
    for c in cands:
        if c in cols:
            return cols[c]
    return None

for prot, source, fname, n_total, build in FILES:
    path = os.path.join(BASE, "data", "ref", fname)
    gchr, gstart, gend = COORDS[prot]
    out = os.path.join(OUT_DIR, f"{prot}_{source}_{fname.split('.')[0]}_sig_b37.tsv")
    n_in = n_sig = n_ok = n_drop = 0
    with gzip.open(path, "rt") as fh, open(out, "w", encoding="utf-8", newline="") as of:
        hdr = fh.readline().rstrip("\n").split("\t")
        cols = {c.strip().lower(): i for i, c in enumerate(hdr)}
        i_chr = find(cols, "chromosome", "chr")
        i_pos = find(cols, "base_pair_location", "base_pairs_location", "position", "pos", "snp_position")
        i_ea = find(cols, "effect_allele", "effect_allele_exposure", "reference_allele", "ea")
        i_nea = find(cols, "other_allele", "other_allele_exposure", "alternate_allele", "nea")
        i_b = find(cols, "beta", "effect", "beta_exposure")
        i_se = find(cols, "standard_error", "se", "standard_error_exposure")
        i_eaf = find(cols, "effect_allele_frequency", "baseline_allele_frequency", "eaf", "frequency")
        i_p = find(cols, "neg_log_10_p_value", "p_value", "pvalue", "p")
        i_n = find(cols, "n", "n_participants", "number_of_participants", "n_studies")
        i_rs = find(cols, "rs_id", "rsid", "variant_id", "snp", "marker")
        if None in (i_chr, i_pos, i_ea, i_nea, i_b, i_se, i_p):
            print(f"{prot}|{source}: MISSING COLUMNS, header={hdr}", flush=True)
            continue
        w = csv.writer(of, delimiter="\t")
        w.writerow(["chr", "pos37", "pos38", "ea", "nea", "beta", "se", "eaf", "p", "n", "rs"])
        is_nlp = "neg_log_10_p_value" in cols
        for line in fh:
            n_in += 1
            r = line.rstrip("\n").split("\t")
            if r[i_chr] not in (gchr, "chr" + gchr, "0" + gchr):
                continue
            try:
                pos38 = int(float(r[i_pos]))
                nlp = float(r[i_p])
            except (ValueError, IndexError):
                continue
            if not (gstart - 1_000_000 <= pos38 <= gend + 1_000_000):
                continue
            p = 10 ** (-nlp) if is_nlp else nlp
            if p >= P_SIG:
                continue
            n_sig += 1
            if build == "GRCh37":
                pos37 = pos38
                ok = True
            else:
                try:
                    hit = ch["chr" + gchr][pos38]
                except (KeyError, ValueError):
                    hit = []
                if not hit:
                    n_drop += 1
                    continue
                pos37 = hit[0][1]
                ok = True
            rs = r[i_rs].strip() if i_rs is not None else ""
            if rs.startswith("chr"):
                rs = ""  # position-style variant_id, not a real rsid
            w.writerow([gchr, pos37, pos38, r[i_ea], r[i_nea], r[i_b], r[i_se],
                        r[i_eaf] if i_eaf is not None else "", repr(p),
                        r[i_n] if i_n is not None else n_total, rs])
            n_ok += 1
    print(f"{prot}|{source}({build}): in={n_in} sig_cis={n_sig} lifted={n_ok} drop={n_drop} -> {out}", flush=True)
