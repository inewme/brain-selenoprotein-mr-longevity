# -*- coding: utf-8 -*-
"""49_renumber_refs_na.py — Renumber [KEY] citations in manuscript_nature_aging.md
by first-appearance order, rebuild the References section in Nature style, and
validate Nature Aging Article limits (abstract <=200 words, main text <=3,500
words, wording bans). Idempotent: if no [KEY] tokens remain, validation only."""
import re, sys, io, os

MD = sys.argv[1] if len(sys.argv) > 1 else r"d:\code\bioinformatics\life\sl\manuscript\manuscript_nature_aging.md"
TARGET_AC = "aging_cell" in os.path.basename(MD)

REFS = {
    "Deelen2019": "Deelen, J. et al. A meta-analysis of genome-wide association studies identifies multiple longevity genes. Nat. Commun. 10, 3669 (2019).",
    "Timmers2019": "Timmers, P. R. H. J. et al. Genomics of 1 million parent lifespans implicates novel pathways and common diseases and distinguishes survival chances. eLife 8, e39856 (2019).",
    "Pilling2017": "Pilling, L. C. et al. Human longevity: 25 genetic loci associated in 389,166 UK Biobank participants. Aging 9, 2504–2520 (2017).",
    "Hemani2018": "Hemani, G. et al. The MR-Base platform supports systematic causal inference across the human phenome. eLife 7, e34408 (2018).",
    "Vosa2021": "Võsa, U. et al. Large-scale cis- and trans-eQTL analyses identify thousands of genetic loci and polygenic scores that regulate blood gene expression. Nat. Genet. 53, 1300–1310 (2021).",
    "Kryukov2003": "Kryukov, G. V. et al. Characterization of mammalian selenoproteomes. Science 300, 1439–1443 (2003).",
    "Rayman2012": "Rayman, M. P. Selenium and human health. Lancet 379, 1256–1268 (2012).",
    "Grumolato2008": "Grumolato, L. et al. Selenoprotein T is a PACAP-regulated gene involved in intracellular Ca²⁺ mobilization and neuroendocrine secretion. FASEB J. 22, 1756–1768 (2008).",
    "Prevost2013": "Prévost, G. et al. The PACAP-regulated gene selenoprotein T is abundantly expressed in mouse and human β-cells and its targeted inactivation impairs glucose tolerance. Endocrinology 154, 3796–3806 (2013).",
    "Ritchie2015": "Ritchie, M. E. et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 43, e47 (2015).",
    "Langfelder2008": "Langfelder, P. & Horvath, S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics 9, 559 (2008).",
    "Giambartolomei2014": "Giambartolomei, C. et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. PLoS Genet. 10, e1004383 (2014).",
    "GTEx2020": "GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369, 1318–1330 (2020).",
    "Verbanck2018": "Verbanck, M., Chen, C.-Y., Neale, B. & Do, R. Detection of widespread horizontal pleiotropy in causal relationships inferred from Mendelian randomization between complex traits and diseases. Nat. Genet. 50, 693–695 (2018).",
    "Uhlen2010": "Uhlen, M. et al. Towards a knowledge-based Human Protein Atlas. Nat. Biotechnol. 28, 1248–1250 (2010).",
    "Uhlen2015": "Uhlen, M. et al. Tissue-based map of the human proteome. Science 350, 1262–1266 (2015).",
    "Karlsson2021": "Karlsson, M. et al. A single-cell type transcriptomics map of human tissues. Sci. Adv. 7, eabh2169 (2021).",
    "Cao2020": "Cao, J. et al. A human cell atlas of fetal gene expression. Science 370, eaba7721 (2020).",
    "Siletti2023": "Siletti, K. et al. Transcriptomic diversity of cell types across the adult human brain. Science 382, eadd7046 (2023).",
    "Sun2023": "Sun, B. B. et al. Plasma proteomic associations with genetics and health in the UK Biobank. Nature 622, 329–338 (2023).",
    "Chang2015": "Chang, C. C. et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. Gigascience 4, 7 (2015).",
    "1000G2015": "1000 Genomes Project Consortium. A global reference for human genetic variation. Nature 526, 68–74 (2015).",
    "Kerimov2023": "Kerimov, N. et al. eQTL Catalogue 2023: new datasets, X chromosome QTLs, and improved detection and visualisation of transcript-level QTLs. PLoS Genet. 19, e1010932 (2023).",
    "Davies2018": "Davies, G. et al. Study of 300,486 individuals identifies 148 independent genetic loci influencing general cognitive function. Nat. Commun. 9, 2098 (2018).",
    "McLaren2016": "McLaren, W. et al. The Ensembl Variant Effect Predictor. Genome Biol. 17, 122 (2016).",
}

with io.open(MD, "r", encoding="utf-8") as f:
    text = f.read()

has_refs_section = "## References" in text
if has_refs_section:
    split_at = text.index("## References")
    body, tail = text[:split_at], text[split_at:]
else:
    body, tail = text, ""
    split_at = text.find("## 内部 checklist")
    if split_at == -1:
        split_at = text.find("## Supporting Information")
    if split_at != -1:
        body = text[:split_at]
        tail = "## References\n\n" + text[split_at:]
    else:
        body, tail = text, "## References\n\n"

key_re = r"\[(" + "|".join(REFS.keys()) + r")\]"
order = []
for m in re.finditer(key_re, body):
    if m.group(1) not in order:
        order.append(m.group(1))

ok = True
if order:
    num = {k: i + 1 for i, k in enumerate(order)}
    body = re.sub(key_re, lambda m: "[" + str(num[m.group(1)]) + "]", body)
    body = re.sub(r"\[(\d+)\], \[(\d+)\]", r"[\1, \2]", body)
    new_refs = ["## References", ""]
    for k in order:
        new_refs.append("%d. %s" % (num[k], REFS[k]))
    parts = text.split("## 内部 checklist（不进入投稿包）", 1)
    tail_part = "## 内部 checklist（不进入投稿包）" + parts[1] if len(parts) > 1 else ""
    text = body + "\n".join(new_refs) + "\n\n" + tail_part
    with io.open(MD, "w", encoding="utf-8") as f:
        f.write(text)
    mode = "renumbered"
else:
    # validation-only: parse existing refs count
    mode = "validation-only"

# ---- validation on the (possibly rewritten) text ----
check = text

sec = "## Abstract" if "## Abstract" in check else "## Summary"
abs_txt = re.sub(sec, "", check[check.index(sec):check.index("---\n\n## Introduction") if "---\n\n## Introduction" in check else check.index("## Introduction")])
abs_words = re.findall(r"\S+", abs_txt)
_abs_lim = 250 if TARGET_AC else 150
print("Abstract words: %d (limit %d)" % (len(abs_words), _abs_lim))

# main text: Introduction .. end of Discussion (before ## Methods)
start = check.index("## Introduction")
end = check.index("## Methods")
main_plain = re.sub(r"[#*`>|]", "", check[start:end])
main_words = re.findall(r"[A-Za-z0-9][A-Za-z0-9'’\-–⁻¹²³⁴⁵⁶⁷⁸⁹⁰.,;:%+/()××—]*", main_plain)
main_words = re.findall(r"\S+", main_plain)
print("Main text words (Introduction -> Methods): %d (limit 3500)" % len(main_words))

# citation coverage
used = set(re.findall(key_re, body)) if order else None
if order:
    nums = set()
    for grp in re.findall(r"\[([\d,\s]+)\]", body):
        for n in grp.split(","):
            if n.strip():
                nums.add(int(n.strip()))
    cited = sorted(nums)
    if cited != list(range(1, len(order) + 1)):
        print("PROBLEM: citation numbers not 1..%d in order coverage: %s" % (len(order), cited)); ok = False
    missing_keys = [k for k in REFS if k not in order]
    if missing_keys:
        print("WARNING: keys never cited:", missing_keys)

leftover = re.findall(key_re, check)
if leftover:
    print("PROBLEM: leftover [KEY] tokens:", set(leftover)); ok = False

# wording bans (body only, exclude checklist if present)
_audit_end = check.index("## 内部 checklist") if "## 内部 checklist" in check else len(check)
audit_region = "\n".join(l for l in check[:_audit_end].splitlines()
                         if "placeholder" not in l.lower())
for bad, pat in [("confirm", r"\bconfirm(s|ed|ing|ation|atory)?\b"), ("prove", r"\bprove(n|s|d)?\b"),
                 ("certainly causal", r"certainly causal"), ("demonstrates caus", r"demonstrates caus")]:
    hits = re.findall(pat, audit_region, re.I)
    if hits:
        print("WORDING WARNING '%s': %d hit(s)" % (bad, len(hits))); ok = False

if len(abs_words) > _abs_lim:
    print("PROBLEM: abstract over %d words" % _abs_lim); ok = False
if TARGET_AC:
    main_chars = len(check[start:end])
    print("Main text chars (Introduction -> Methods): %d (limit 50000)" % main_chars)
    if main_chars > 50000:
        print("PROBLEM: main text over 50000 chars"); ok = False
elif len(main_words) > 3500:
    print("PROBLEM: main text over 3500 words"); ok = False

print("Mode: %s" % mode)
print("RESULT: %s" % ("OK - all Nature Aging checks passed" if ok else "FAILED"))
sys.exit(0 if ok else 1)
