# -*- coding: utf-8 -*-
"""Filter GPX3 cis-window genome-wide-significant SNPs from two pQTL GWAS,
liftOver GRCh38 -> GRCh37, write small TSVs for 44_gpx3_pqtl_mr.R.
Result (2026-12-02): both datasets contain ZERO genome-wide-significant cis
variants (Western max p = 4.2e-7, Yang max p = 2.3e-4) -> GPX3 pQTL MR line
is untestable; recorded as a negative result.
Output columns: chr,pos37,pos38,ea,nea,beta,se,eaf,p,n,rs
"""
import gzip, os
from liftover import ChainFile

BASE = r"D:\code\bioinformatics\life\sl"
CHAIN = os.path.join(BASE, "data", "ref", "hg38ToHg19.over.chain")
OUT_DIR = os.path.join(BASE, "results", "coloc_tmp", "gpx3")
os.makedirs(OUT_DIR, exist_ok=True)
ch = ChainFile(CHAIN)

WIN_LO, WIN_HI = 150020438, 152028993  # GPX3 GRCh38 chr5:151,020,438-151,028,993 ±1Mb
P_SIG = 5e-8

FILES = [
    ("Western2025_GCST90424209",
     os.path.join(BASE, "data", "ref", "GCST90424209.tsv.gz"), "rs_id"),
    ("Yang2025_GCST90620008",
     os.path.join(BASE, "data", "ref", "GCST90620008.tsv.gz"), None),
]

for label, path, rscol in FILES:
    out = os.path.join(OUT_DIR, f"GPX3_{label}_sig_b37.tsv")
    n_in = n_sig = n_ok = n_drop = 0
    with gzip.open(path, "rt") as fh, open(out, "w", encoding="utf-8", newline="") as of:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        i_chr = ix["chromosome"]; i_pos = ix["base_pair_location"]
        i_ea = ix["effect_allele"]; i_nea = ix["other_allele"]
        i_b = ix["beta"]; i_se = ix["standard_error"]
        i_eaf = ix["effect_allele_frequency"]; i_p = ix["neg_log_10_p_value"]
        i_n = ix["n"]
        i_rs = ix[rscol] if rscol else None
        of.write("chr\tpos37\tpos38\tea\tnea\tbeta\tse\teaf\tp\tn\trs\n")
        for line in fh:
            n_in += 1
            r = line.rstrip("\n").split("\t")
            if r[i_chr] != "5":
                continue
            try:
                pos38 = int(r[i_pos]); nlp = float(r[i_p])
            except ValueError:
                continue
            if not (WIN_LO <= pos38 <= WIN_HI):
                continue
            p = 10 ** (-nlp)
            if p >= P_SIG:
                continue
            n_sig += 1
            try:
                hit = ch["chr5"][pos38]
            except (KeyError, ValueError):
                hit = []
            if not hit:
                n_drop += 1
                continue
            pos37 = hit[0][1]
            rs = r[i_rs].strip() if i_rs is not None else ""
            of.write("\t".join(["5", str(pos37), str(pos38), r[i_ea], r[i_nea],
                                r[i_b], r[i_se], r[i_eaf], repr(p), r[i_n], rs]) + "\n")
            n_ok += 1
    print(f"{label}: in={n_in} sig_cis={n_sig} lifted={n_ok} drop={n_drop} -> {out}", flush=True)
