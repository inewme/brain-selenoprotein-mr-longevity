# 28_hpa_singlecell.py — 四期: 公共单细胞/脑区/血液细胞定位 (Human Protein Atlas v23 API)
# 数据: HPA single-cell type RNA consensus (Cao 2020 + Siletti 2023 全人脑)
# 输出: results/hpa_celltype_localization.csv
# 措辞约束: 定位结果表述为"表达富集/驱动细胞类型候选", 不作"确证"
import gzip
import json
import ssl
import urllib.request

ctx = ssl._create_unverified_context()  # HPA 证书过期, 仅读公共库

GENES = ["SELENOT", "NDUFA9", "NAAA", "NDUFB3", "S100A8", "S100A9",
         "S100A12", "FCGR2A", "SNTA1", "KALRN"]

BRAIN_REGIONS = ["amygdala", "basal ganglia", "cerebellum", "cerebral cortex",
                 "hippocampal formation", "hypothalamus", "midbrain",
                 "spinal cord", "white matter", "choroid plexus"]
BRAIN_CELLTYPES = ["Microglial cells", "Astrocytes", "Excitatory neurons",
                   "Inhibitory neurons", "Endothelial cells", "Oligodendrocytes"]
BLOOD_CELLTYPES = ["classical monocyte", "intermediate monocyte",
                   "non-classical monocyte", "neutrophil", "basophil",
                   "eosinophil", "myeloid DC", "plasmacytoid DC", "total PBMC"]

cols = ["g", "eg", "rnats", "rnabrsm", "rnascsm", "rnascs"]
cols += [f"brain_RNA_{r.replace(' ', '_')}" for r in BRAIN_REGIONS]
cols += [f"sc_RNA_{c.replace(' ', '_')}" for c in BRAIN_CELLTYPES]
cols += [f"blood_RNA_{b.replace(' ', '_')}" for b in BLOOD_CELLTYPES]

url = ("https://www.proteinatlas.org/api/search_download.php?search="
       + "gene_name:" + ",".join(GENES) + "&format=json&columns="
       + ",".join(cols) + "&compress=no")
raw = urllib.request.urlopen(urllib.request.Request(url), context=ctx).read()
if raw[:2] == b"\x1f\x8b":
    raw = gzip.decompress(raw)
recs = json.loads(raw)
print("records:", len(recs))


def num(x):
    if x is None:
        return 0.0
    try:
        return float(x)
    except (TypeError, ValueError):
        return 0.0


rows = []
for r in recs:
    gene = r.get("Gene")
    if gene not in GENES:
        continue
    b = {"gene": gene, "ensembl": r.get("Ensembl"),
         "rna_tissue_spec": r.get("RNA tissue specificity"),
         "singlecell_spec": r.get("RNA single cell type specificity")}

    # 脑区 nTPM
    br = {lab: num(r.get(f"Brain RNA - {lab} [nTPM]")) for lab in BRAIN_REGIONS}
    br_o = sorted(br.items(), key=lambda kv: kv[1], reverse=True)
    # 脑细胞 nCPM (全器官 consensus, v23 单位列单位为 nCPM)
    bc = {lab: num(r.get(f"Single Cell Type RNA - {lab} [nCPM]")) for lab in BRAIN_CELLTYPES}
    bc_o = sorted(bc.items(), key=lambda kv: kv[1], reverse=True)
    # 血细胞
    bl = {lab: num(r.get(f"Blood RNA - {lab} [nTPM]")) for lab in BLOOD_CELLTYPES}
    bl_o = sorted(bl.items(), key=lambda kv: kv[1], reverse=True)
    # nCPM dict (全人脑/全身单细胞, 更细粒度)
    ncpm = r.get("RNA single cell type specific nCPM") or {}
    ncpm_o = sorted(ncpm.items(), key=lambda kv: num(kv[1]), reverse=True)[:6]

    for tag, ordered in [("brain_region", br_o), ("brain_celltype", bc_o),
                         ("blood_celltype", bl_o)]:
        for i in range(3):
            lab, v = ordered[i] if len(ordered) > i else ("", "")
            b[f"{tag}_top{i+1}"] = lab
            b[f"{tag}_top{i+1}_nTPM"] = v
    b["ncpm_top6"] = "; ".join(f"{k}={v}" for k, v in ncpm_o)
    for lab, v in br.items():
        b[f"brain_region_{lab.replace(' ', '_')}"] = v
    for lab, v in bc.items():
        b[f"brain_celltype_{lab.replace(' ', '_')}"] = v
    for lab, v in bl.items():
        b[f"blood_{lab.replace(' ', '-')}"] = v
    rows.append(b)

hdr = list(rows[0].keys())
out = r"D:\code\bioinformatics\life\sl\results\hpa_celltype_localization.csv"
with open(out, "w", encoding="utf-8", newline="") as f:
    f.write(",".join(hdr) + "\n")
    for b in rows:
        f.write(",".join(str(b[h]).replace(",", ";") for h in hdr) + "\n")
print("written:", out)

for b in rows:
    print(f"\n== {b['gene']} ==")
    print("  脑区 top3:", [(b[f"brain_region_top{i}"], b[f"brain_region_top{i}_nTPM"]) for i in (1, 2, 3)])
    print("  脑细胞 top3:", [(b[f"brain_celltype_top{i}"], b[f"brain_celltype_top{i}_nTPM"]) for i in (1, 2, 3)])
    print("  血细胞 top2:", [(b[f"blood_celltype_top{i}"], b[f"blood_celltype_top{i}_nTPM"]) for i in (1, 2)])
    print("  nCPM top6:", b["ncpm_top6"])
    print("  单细胞特异性:", b["singlecell_spec"])
