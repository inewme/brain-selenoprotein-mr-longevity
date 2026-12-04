# -*- coding: utf-8 -*-
"""51_coverletter_na_docx.py — cover_letter_nature_aging.md -> docx (python-docx)."""
import re, io, os, sys
from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH

SRC = sys.argv[1] if len(sys.argv) > 1 else r"d:\code\bioinformatics\life\sl\manuscript\cover_letter_nature_aging.md"
DST = sys.argv[2] if len(sys.argv) > 2 else os.path.splitext(SRC)[0] + ".docx"

with io.open(SRC, "r", encoding="utf-8") as f:
    lines = f.read().splitlines()

doc = Document()
doc.styles["Normal"].font.name = "Times New Roman"
doc.styles["Normal"].font.size = Pt(11)

def add_runs(par, text):
    for i, seg in enumerate(re.split(r"\*\*(.+?)\*\*", text)):
        if seg == "":
            continue
        r = par.add_run(seg)
        if i % 2 == 1:
            r.bold = True

for line in lines:
    s = line.strip()
    if s == "" or s == "---":
        continue
    if s.startswith("# "):
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_runs(p, s[2:])
        for r in p.runs:
            r.bold = True; r.font.size = Pt(14)
    elif s.startswith("## "):
        h = doc.add_heading(s[3:], level=2)
        for r in h.runs:
            r.font.size = Pt(11); r.font.name = "Times New Roman"
    else:
        p = doc.add_paragraph()
        add_runs(p, s)
        p.paragraph_format.space_after = Pt(6)

doc.save(DST)
print("saved:", DST, os.path.getsize(DST), "bytes")
