# -*- coding: utf-8 -*-
"""Renumber [KEY] citations in manuscript_aging_cell.md by first-appearance order,
rewrite the References list in citation order, and validate Aging Cell limits.
Idempotent: if no [KEY] tokens remain, runs validation only."""
import re, sys, io

MD = r"d:\code\bioinformatics\life\sl\manuscript\manuscript_aging_cell.md"

KEYS = [
    "Deelen2019", "Timmers2019", "Pilling2017", "Hemani2018", "Vosa2021",
    "Kryukov2003", "Rayman2012", "Grumolato2008", "Prevost2013",
    "Ritchie2015", "Langfelder2008", "GTEx2020", "Giambartolomei2014",
    "Verbanck2018", "Uhlen2010", "Uhlen2015", "Karlsson2021",
    "Cao2020", "Siletti2023", "Sun2023", "Chang2015", "1000G2015", "Kerimov2023",
]

with io.open(MD, "r", encoding="utf-8") as f:
    text = f.read()

split_at = text.index("## References")
body, tail = text[:split_at], text[split_at:]

key_re = r"\[(" + "|".join(KEYS) + r")\]"
order = []
for m in re.finditer(key_re, body):
    if m.group(1) not in order:
        order.append(m.group(1))

if order:
    # replace [KEY] -> [n], merge adjacent "[1], [2]" -> "[1, 2]"
    num = {k: i + 1 for i, k in enumerate(order)}
    body = re.sub(key_re, lambda m: "[" + str(num[m.group(1)]) + "]", body)
    body = re.sub(r"\[(\d+)\], \[(\d+)\]", r"[\1, \2]", body)

    ref_entries = {}
    for line in tail.splitlines():
        m = re.match(r"^" + key_re + r"\s*(.+)$", line)
        if m:
            ref_entries[m.group(1)] = m.group(2)
    absent = [k for k in order if k not in ref_entries]
    if absent:
        print("ERROR - no reference entry for:", absent); sys.exit(1)

    last_key = order[-1]
    idx = tail.rindex(ref_entries[last_key])
    after = tail[idx + len(ref_entries[last_key]):]
    new_refs = ["## References", ""]
    for k in order:
        new_refs.append("%d. %s" % (num[k], ref_entries[k]))
    text_out = body + "\n".join(new_refs) + after
    with io.open(MD, "w", encoding="utf-8") as f:
        f.write(text_out)
    out = text_out
    mode = "renumbered"
else:
    out = text
    mode = "validation-only"

# ---- validation ----
abs_txt = re.sub(r"## Abstract", "", out[out.index("## Abstract"):out.index("**Keywords**")])
words = re.findall(r"\S+", abs_txt)
print("Abstract words: %d (limit 250)" % len(words))

main_txt = out[out.index("## 1. Introduction"):out.index("## Declarations")]
main_plain = re.sub(r"[#*`>|]", "", main_txt)
print("Main text characters (Intro -> Declarations): %d (limit 50,000)" % len(main_plain))

nums = set()
for grp in re.findall(r"\[([\d,\s]+)\]", body):
    for n in grp.split(","):
        if n.strip():
            nums.add(int(n.strip()))
cited = sorted(nums)
ref_lines = len(re.findall(r"^\d+\.\s", tail, re.M))
print("Mode: %s | citations used: %s | references listed: %d" % (mode, cited, ref_lines))

ok = True
if cited != list(range(1, len(KEYS) + 1)):
    print("PROBLEM: citations not exactly 1..23 in order-of-appearance coverage"); ok = False
if ref_lines != len(KEYS):
    print("PROBLEM: reference list count != 23"); ok = False
if len(words) > 250:
    print("PROBLEM: abstract over 250 words"); ok = False
if len(main_plain) > 50000:
    print("PROBLEM: main text over 50,000 characters"); ok = False
leftover = re.findall(key_re, out)
if leftover:
    print("PROBLEM: leftover [KEY] tokens:", set(leftover)); ok = False

audit_region = "\n".join(l for l in out[:out.index("## 内部 checklist")].splitlines()
                         if "placeholder" not in l.lower())
for bad, pat in [("confirm", r"\bconfirm(s|ed|ing|ation|atory)?\b"), ("prove", r"\bprove(n|s|d)?\b"),
                 ("certainly causal", r"certainly causal"), ("demonstrates caus", r"demonstrates caus")]:
    hits = re.findall(pat, audit_region, re.I)
    if hits:
        print("WORDING WARNING '%s': %d hit(s)" % (bad, len(hits))); ok = False

print("RESULT: %s" % ("OK - all Aging Cell checks passed" if ok else "FAILED"))
sys.exit(0 if ok else 1)
