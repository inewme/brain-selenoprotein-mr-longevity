# -*- coding: utf-8 -*-
"""build_export.py — 组装 GitHub/Zenodo 导出仓库 (脚本 02-70 精选 + <5MB 结果表 + 图 + 稿件源)"""
import os, re, shutil, glob

SL = r"d:\code\bioinformatics\life\sl"
DST = r"d:\code\bioinformatics\life\repo-export"

for d in ["scripts", "results", "figures", "manuscript"]:
    os.makedirs(os.path.join(DST, d), exist_ok=True)

# 排除: 调试一次性脚本(diag/decode/旧版安装/引用清理一次性工具)
EXCLUDE_PAT = re.compile(r"^(diag|decode_probe|probe_decode|dl_decode_pqtl|clean_citations|"
                         r"fix_citations|convert_aging_cell_format|install_r_packages\.R|"
                         r"install_r_packages_v2)", re.I)

n_scripts = 0
for f in os.listdir(os.path.join(SL, "scripts")):
    full = os.path.join(SL, "scripts", f)
    if EXCLUDE_PAT.match(f) or os.path.isdir(full):
        continue
    shutil.copy2(full, os.path.join(DST, "scripts", f))
    n_scripts += 1

# results: 仅 <5MB (被占用的文件跳过并报告)
n_res = 0
skipped = []
for f in glob.glob(os.path.join(SL, "results", "*")):
    if os.path.isfile(f) and os.path.getsize(f) < 5 * 1024 * 1024:
        try:
            shutil.copy2(f, os.path.join(DST, "results", f))
            n_res += 1
        except PermissionError as e:
            skipped.append(os.path.basename(f))

# figures: png+pdf+svg (fig1 设计稿 + 5 张图)
n_fig = 0
for src in [os.path.join(SL, "manuscript", "figures", "*"),
            os.path.join(SL, "manuscript", "Aging_Cell", "fig1_design.svg")]:
    for f in glob.glob(src):
        if os.path.isfile(f) and f.lower().endswith((".png", ".pdf", ".svg")):
            try:
                shutil.copy2(f, os.path.join(DST, "figures", f))
                n_fig += 1
            except PermissionError:
                skipped.append(os.path.basename(f))

# manuscript 源
for f in ["manuscript_aging_cell.md"]:
    shutil.copy2(os.path.join(SL, "manuscript", f), os.path.join(DST, "manuscript", f))

print("scripts:", n_scripts, "| results:", n_res, "| figures:", n_fig)
if skipped:
    print("SKIPPED (locked):", skipped)
