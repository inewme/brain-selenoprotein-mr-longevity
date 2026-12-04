# -*- coding: utf-8 -*-
"""60_md2docx_embedded.py — 嵌图版 docx: 在每段 Figure legend 后插入对应图片 (审读用).
用法: python 60_md2docx_embedded.py [src.md] [dst.docx] [figures_dir]"""
import re, io, os, sys
from docx import Document
from docx.shared import Pt, Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH

SRC = sys.argv[1] if len(sys.argv) > 1 else r"d:\code\bioinformatics\life\sl\manuscript\manuscript_aging_cell.md"
DST = sys.argv[2] if len(sys.argv) > 2 else os.path.splitext(SRC)[0] + "_with_figures.docx"
FIGDIR = sys.argv[3] if len(sys.argv) > 3 else r"d:\code\bioinformatics\life\sl\manuscript\Aging_Cell"

FIGS = {
    1: ("fig1_design.png", None),  # svg 无法由 python-docx 嵌入, 显示占位
    2: ("fig2_forest_selenot_ldpruned.png", None),
    3: ("fig3_ukb_window_ldpruned.png", None),
    4: ("fig4_hpa_selenium.png", None),
    5: ("fig5_evidence_matrix.png", None),
}

with io.open(SRC, "r", encoding="utf-8") as f:
    lines = f.read().splitlines()

doc = Document()
style = doc.styles["Normal"]
style.font.name = "Times New Roman"
style.font.size = Pt(11)

def add_runs(par, text):
    for i, seg in enumerate(re.split(r"\*\*(.+?)\*\*", text)):
        if seg == "":
            continue
        if i % 2 == 1:
            par.add_run(seg).bold = True
        else:
            par.add_run(seg)

def add_figure(n):
    names = FIGS.get(n)
    if not names:
        return
    path = next((os.path.join(FIGDIR, c) for c in names if c and
                 os.path.exists(os.path.join(FIGDIR, c))), None)
    if not path:
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = p.add_run("[Figure %d — separate file: %s]" % (n, names[0]))
        r.italic = True
        print("  placeholder (no raster): fig", n)
        return
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run()
    run.add_picture(path, width=Mm(160))
    print("  embedded:", os.path.basename(path))

def flush_table(rows):
    if not rows:
        return
    ncols = max(len(r) for r in rows)
    t = doc.add_table(rows=len(rows), cols=ncols)
    t.style = "Table Grid"
    for i, row in enumerate(rows):
        for j in range(ncols):
            cell = t.cell(i, j)
            cell.text = ""
            add_runs(cell.paragraphs[0], row[j] if j < len(row) else "")
            for p in cell.paragraphs:
                p.paragraph_format.space_after = Pt(2)
    for row in t.rows:
        for cell in row.cells:
            for p in cell.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(9)
    doc.add_paragraph()

table_buf = []
fig_pat = re.compile(r"^\*\*Figure\s+(\d)\.")
i = 0
while i < len(lines):
    line = lines[i].rstrip()
    stripped = line.strip()
    if stripped.startswith("|"):
        if re.match(r"^\|[\s\-|:]+\|$", stripped):
            i += 1; continue
        cells = [c.strip() for c in stripped.strip("|").split("|")]
        table_buf.append(cells)
        i += 1; continue
    else:
        flush_table(table_buf); table_buf = []

    if stripped == "" or stripped == "---":
        i += 1; continue
    m = fig_pat.match(stripped)
    if stripped.startswith("# "):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_runs(p, stripped[2:])
        for r in p.runs:
            r.bold = True; r.font.size = Pt(16)
    elif stripped.startswith("## "):
        h = doc.add_heading(stripped[3:], level=1)
        for r in h.runs:
            r.font.size = Pt(13); r.font.name = "Times New Roman"
    elif stripped.startswith("### "):
        h = doc.add_heading(stripped[4:], level=2)
        for r in h.runs:
            r.font.size = Pt(11); r.font.name = "Times New Roman"
    elif m:
        p = doc.add_paragraph()
        add_runs(p, stripped)
        p.paragraph_format.space_after = Pt(6)
        add_figure(int(m.group(1)))  # legend 段后插图
    else:
        p = doc.add_paragraph()
        add_runs(p, stripped)
        p.paragraph_format.space_after = Pt(6)
    i += 1
flush_table(table_buf)

doc.save(DST)
print("saved:", DST, os.path.getsize(DST), "bytes")
