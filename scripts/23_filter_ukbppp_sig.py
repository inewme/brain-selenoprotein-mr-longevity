import gzip
import os

# 流式过滤 UKB-PPP pQTL 全量统计: 全基因组显著 (p<5e-8) 行 + cis 窗口 (p<1e-5) 行
# 内存友好: 逐行读 gz, 不整表装载
SRC = r"D:\code\bioinformatics\life\sl\data\ref\decode_pqtl"
OUT = r"D:\code\bioinformatics\life\sl\results\coloc_tmp\ukbppp"
os.makedirs(OUT, exist_ok=True)

FILES = {
    "FCGR2A": ("FCGR2A_GCST90469200.tsv.gz", "1", 161535362, 161585167),
    "IL6ST": ("IL6ST_GCST90469603.tsv.gz", "5", 52445727, 52485554),
    "NAAA": ("NAAA_GCST90469991.tsv.gz", "4", 75919442, 75979738),
    "CD63": ("CD63_GCST90468642.tsv.gz", "12", 51866313, 51905289),
}

for gene, (fn, gchr, gstart, gend) in FILES.items():
    sig_out = os.path.join(OUT, f"{gene}_sig.tsv")
    cis_out = os.path.join(OUT, f"{gene}_cis.tsv")
    n_sig = n_cis = 0
    with gzip.open(os.path.join(SRC, fn), "rt") as f:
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
