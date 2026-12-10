# -*- coding: utf-8 -*-
"""61_si_tables_docx.py — 把 SI 表 CSV 生成实物表格 docx（第三轮次要8: SI 实物自查）"""
import csv, os
from docx import Document
from docx.shared import Pt, Mm

RES = r"d:\code\bioinformatics\life\sl\results"
DST = r"d:\code\bioinformatics\life\sl\manuscript\Aging_Cell\SI_Tables_S4_S7.docx"

TITLES = {
    "si_table_s5_anchor.csv": "Supporting Information Table S5. Anchor-SNP encoding verification (rs4420638) — raw extraction outputs.",
    "si_table_s6_mde.csv": "Supporting Information Table S6. Minimum detectable effect at 80% power (MDE = 2.8 × SE) for the primary LD-pruned configuration.",
    "si_table_s7_phewas_pruned.csv": "Supporting Information Table S7. Pruned-configuration single-SNP phenome scan (raw SNP–outcome associations and single-SNP Wald ratios; 14 data rows — ieu-a-26 and ieu-a-1061 do not contain rs2049227 or rs10935815, so the T2D and small-cognition rows cover rs113159855 only).",
    "si_table_s4_tool_details.csv": "Supporting Information Table S4. Per-instrument detail for the primary LD-pruned configuration (SELENOT lead instruments × six outcome axes). The r² and Steiger columns are legacy diagnostics retained for transparency and support no primary claim; harmonisation used TwoSampleMR action = 2 and the EAF columns report effect-allele frequency after harmonisation.",
}
# S2: unpruned 敏感性配置实物（三份 unpruned 结果合并; 与图 3c 红点同源）
S2_PARTS = ["mr_gtex_signif.csv", "mr_gtex_signif_timmers.csv", "mr_ukb_pilling.csv"]
# S1: 表达-年龄 biomarker 层实物 (主表 + GTEx 供者水平 + 组成敏感性 + 供者区域组成)
S1_PARTS = [
    ("biomarker_selenium_expression_age.csv",
     "S1a. Selenoprotein-pathway expression–age associations in one discovery brain cohort (GSE11882) and four peripheral cohorts (GSE103232 blood, GSE262619 WBC, GSE203024 cancer-free blood, GTEx whole blood); the GTEx brain-region statistics are reported in S1b/S1c."),
    ("gtex_selenium_age_donorlevel.csv",
     "S1b. GTEx donor-level aggregation (per-donor mean across 13 brain regions, limma on 382 donors; the primary replication statistic)."),
    ("gtex_selenium_age_donorlevel_sensitivity.csv",
     "S1c. GTEx donor-level composition sensitivity: model adjusted for the number of brain regions sampled per donor, and the complete-coverage subset (donors sampled in all 13 regions, n = 10; uninformative at current power)."),
    ("gtex_donor_region_composition.csv",
     "S1d. Per-donor brain-region sampling composition (number of regions and samples per donor, 382 donors)."),
]
# S3: si_table_s3_tiers_current.csv 由 70_make_s3_current.py 生成 (当前配置分级, 不再用 evidence_grade.csv)

doc = Document()
doc.styles["Normal"].font.name = "Times New Roman"
doc.styles["Normal"].font.size = Pt(9)

def add_note(text):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.italic = True
    r.font.size = Pt(8.5)

def fill_table(tb, allrows, font_pt=7):
    # 性能关键: tb.cell(i,j)/_cells 每次访问都重建全表 cell 列表 (O(n^2) 爆炸),
    # 必须只取一次 cells 平铺列表, 再逐格写入
    ncols = len(allrows[0]) if allrows else 0
    cells = tb._cells
    idx = 0
    for i, row in enumerate(allrows):
        for j in range(ncols):
            v = row[j] if j < len(row) else ""
            if i > 0 and j > 0:
                try:
                    fv = float(v)
                    v = ("%g" % fv) if abs(fv) < 1e6 else v
                except ValueError:
                    pass
            cell = cells[idx]; idx += 1
            cell.text = v
            for p in cell.paragraphs:
                for r_ in p.runs:
                    r_.font.size = Pt(font_pt)
                    if i == 0: r_.bold = True

def add_csv_table(fname, title, max_rows=None, gene_col=None, keep_genes=None):
    path = os.path.join(RES, fname)
    if not os.path.exists(path):
        print("missing:", fname); return
    rows = list(csv.reader(open(path, encoding="utf-8")))
    hdr, data = rows[0], rows[1:]
    if keep_genes and gene_col and gene_col in hdr:
        gi = hdr.index(gene_col)
        data = [r for r in data if len(r) > gi and r[gi] in keep_genes]
        print("filtered", fname, "->", len(data), "rows for", sorted(set(r[gi] for r in data)))
    if max_rows:
        data = data[:max_rows]
    h = doc.add_heading(title, level=2)
    for r in h.runs: r.font.size = Pt(10.5)
    allrows = [hdr] + data
    ncols = max(len(x) for x in allrows)
    tb = doc.add_table(rows=len(allrows), cols=ncols)
    tb.style = "Table Grid"
    fill_table(tb, allrows, 7)
    doc.add_paragraph()
    print("added:", fname, len(data), "data rows")

# ---- S1: 表达-年龄 biomarker 层 (四部分) ----
for fname, sub in S1_PARTS:
    add_csv_table(fname, "Supporting Information Table S1. Expression–age biomarker layer (selenium pathway). " + sub)

# ---- S2 实物: unpruned 配置全表（列对齐合并三份来源） ----
import io
parts = []
cols_ref = None
for f in S2_PARTS:
    p = os.path.join(RES, f)
    if not os.path.exists(p):
        print("S2 part missing:", f); continue
    rows = list(csv.reader(io.open(p, encoding="utf-8")))
    hdr, data = rows[0], rows[1:]
    if cols_ref is None:
        cols_ref = hdr
    parts.append(data)
if parts:
    h = doc.add_heading("Supporting Information Table S2. Unpruned (LD-correlated) SELENOT brain cis-eQTL MR configuration — anticonservative sensitivity reference (IVW / weighted median / weighted mode / MR-Egger / Wald; mothers' lifespan, 90th-percentile survival, Timmers parental survival and the three UK Biobank attained-age axes; the same unpruned estimates plotted as red points in Figure 3c).", level=2)
    for r in h.runs: r.font.size = Pt(10.5)
    allrows = [cols_ref] + [r for d in parts for r in d]
    ncols = max(len(x) for x in allrows)
    tb = doc.add_table(rows=len(allrows), cols=ncols); tb.style = "Table Grid"
    fill_table(tb, allrows, 7)
    doc.add_paragraph()
    add_note("Note: the table contains the complete unpruned-configuration output for all qualifying gene–outcome pairs, not restricted to candidates; rows for genes outside the candidate set (e.g., PPEF2, ARF3) are part of the full record. Unpruned IVW p-values are anticonservative (LD-correlated instruments) and this configuration is used only to demonstrate LD-correlation inflation.")
    add_note("Correction history (second-round review): the fdr column in this table is a legacy value computed under the cross-outcome merged BH family (~84 tests from the earlier configuration), NOT the within-outcome family of 31–32 tests stated in Methods; it is retained verbatim for transparency and supports no inference. Within-outcome FDR for the primary pruned configuration is reported in the mr_*_ldpruned.csv outputs (fdr_family = 31–32).")
    print("added S2 composite:", sum(len(d) for d in parts), "data rows")

# ---- S3: 当前配置分级表 (剪枝主配置 + 更正 screen + signal-aware coloc; 70 脚本生成) ----
add_csv_table("si_table_s3_tiers_current.csv",
              "Supporting Information Table S3. Per-gene evidence grading under the current primary configuration — LD-pruned brain MR (mr_core_ldpruned / mr_ukb_pilling_ldpruned), the corrected genome-wide screen (gene-level windows; rank out of the per-outcome tested gene windows: 18,190 for GCST008598 and 18,391 for Timmers) and signal-aware colocalization. Tiers follow the manuscript overview: SELENOT tier A, NDUFA9 A−, KALRN and NDUFB3 B−, ATP2B1 retained and down-weighted; the remaining candidates are not separately letter-graded in the manuscript overview and their per-layer states are reported here as computed. The single-cell localization layer is descriptive and is not scored. The legacy grading output (evidence_grade.csv, generated under the earlier unpruned configuration) is superseded by this table and is no longer part of the SI.",
              )

for fname, title in TITLES.items():
    path = os.path.join(RES, fname)
    if not os.path.exists(path):
        print("missing:", fname); continue
    rows = list(csv.reader(open(path, encoding="utf-8")))
    h = doc.add_heading(title, level=2)
    for r in h.runs: r.font.size = Pt(10.5)
    ncols = max(len(x) for x in rows)
    tb = doc.add_table(rows=len(rows), cols=ncols)
    tb.style = "Table Grid"
    fill_table(tb, rows, 7)
    doc.add_paragraph()
    print("added:", fname, len(rows)-1, "data rows")

# ---- S8: Fig 5 编码规则表 ----
h = doc.add_heading("Supporting Information Table S8. Figure 5 encoding rules.", level=2)
for r in h.runs: r.font.size = Pt(10.5)
s8_rows = [
    ["Cell state", "Meaning", "Line-specific conventions"],
    ["significant (2)", "Layer-level support with replicated or FDR-controlled evidence.",
     "Expression–age scored significant only when replicated across two cohorts (SELENOT: GTEx donor-level FDR = 5.0e-5 and GSE11882 FDR = 3.9e-8)."],
    ["partial (1)", "Nominal or one-sided support within the layer.",
     "Brain MR (LD-pruned) is nominal-only for all genes (no BH-FDR survival); the ATP2B1 blood MR + colocalization cell is partial (MR-significant, colocalization uninformative — not candidate-grade); the SELENOT plasma-pQTL cell is pathway-level (SELENOP/TXNRD1/GPX1 opposite-direction nominal signals, not a SELENOT cis-pQTL); FCGR2A is not mediated."],
    ["none (0)", "No signal, or layer not applicable to this gene.",
     "Under the corrected screen implementation the genome-wide screen row is none for all candidate genes — the corrected screen nominates no candidate (top hits: HLA region)."],
    ["uninformative (3)", "The layer cannot test the hypothesis in current data.",
     "Brain colocalization for SELENOT and ATP2B1: the outcome window contains no genome-wide-significant association signal, so the shared-variant hypothesis is untested, not rejected (SELENOT maximum PP.H4 = 0.17)."],
    ["conflict (-1)", "Adverse-direction signal within the layer.",
     "e.g., SNTA1 brain colocalization (PP.H3-dominant); NDUFA9 Timmers replication direction-mixed."],
    ["Descriptive line", "Localization without an age or outcome contrast.",
     "Single-cell localization (HPA) carries a neutral 'desc.' marker in every gene cell and does not participate in the significant/partial scoring: it reports cell-type abundance only and carries no direction against longevity or age."],
]
tb = doc.add_table(rows=len(s8_rows), cols=3); tb.style = "Table Grid"
fill_table(tb, s8_rows, 8)
doc.add_paragraph()
print("added S8 encoding rules")

doc.save(DST)
print("saved:", DST, os.path.getsize(DST), "bytes")
