import gzip
import os

SRC = r"D:\code\bioinformatics\life\sl\data\ref\decode_pqtl"
OUT = r"D:\code\bioinformatics\life\sl\results\coloc_tmp\ukbppp"

fn = "IL6ST_GCST90469603.tsv.gz"
gchr, gstart, gend = "5", 54323447, 54343682  # IL6ST GRCh37

sig_out = os.path.join(OUT, "IL6ST_sig.tsv")
cis_out = os.path.join(OUT, "IL6ST_cis.tsv")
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
print("IL6ST sig:", n_sig, "cis(<1e-5):", n_cis)
