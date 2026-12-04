import gzip
import os

# 32_filter_selenop.py — SELENOP/TXNRD1 UKB-PPP 全量统计过滤: 显著 (p<5e-8) + cis (±1Mb, p<1e-5)
SRC = r"D:\code\bioinformatics\life\sl\data\ref\decode_pqtl"
OUT = r"D:\code\bioinformatics\life\sl\results\coloc_tmp\ukbppp"
os.makedirs(OUT, exist_ok=True)

FILES = {
    "SELENOP": ("SELENOP_GCST90470565.tsv.gz", "5", 42799982, 42887494),
    "TXNRD1":  ("TXNRD1_GCST90470994.tsv.gz", "12", 104609557, 104744061),
}

for gene, (fn, gchr, gstart, gend) in FILES.items():
    src = os.path.join(SRC, fn)
    if not os.path.exists(src):
        print(gene, "SKIP (file not found:", fn + ")", flush=True)
        continue
    sig_out = os.path.join(OUT, f"{gene}_sig.tsv")
    cis_out = os.path.join(OUT, f"{gene}_cis.tsv")
    n_sig = n_cis = 0
    with gzip.open(src, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        with open(sig_out, "w") as sf, open(cis_out, "w") as cf:
            sf.write("chromosome\tpos\tea\toa\tbeta\tse\teaf\tp\trs\tiv_n\n")
            cf.write("chromosome\tpos\tea\toa\tbeta\tse\teaf\tp\trs\tiv_n\n")
            for line in f:
                r = line.rstrip("\n").split("\t")
                try:
                    p = float(r[idx["p_value"]])
                except (ValueError, IndexError):
                    continue
                if p >= 1e-5:
                    continue
                row = [r[idx["chromosome"]], r[idx["base_pair_location"]],
                       r[idx["effect_allele"]], r[idx["other_allele"]],
                       r[idx["beta"]], r[idx["standard_error"]],
                       r[idx["effect_allele_frequency"]], r[idx["p_value"]],
                       r[idx["rs_id"]], r[idx["n"]]]
                if p < 5e-8:
                    sf.write("\t".join(row) + "\n")
                    n_sig += 1
                if r[idx["chromosome"]] == gchr and gstart - 1000000 <= int(r[idx["base_pair_location"]]) <= gend + 1000000:
                    cf.write("\t".join(row) + "\n")
                    n_cis += 1
    print(gene, "sig:", n_sig, "cis(<1e-5):", n_cis, flush=True)
print("ALL DONE")
