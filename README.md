# Brain selenoprotein MR longevity

Analysis code and result tables for the manuscript:

> **Genetically higher brain selenoprotein T expression shows direction-consistent associations with parental longevity**
> Lianqing Huang (2026)

A multilevel Mendelian-randomization pipeline (LD-pruned brain-region cis-eQTL instruments against
parental-lifespan and parental-attained-age outcomes) that evaluates SELENOT (selenoprotein T) and a
candidate panel of selenium-pathway and transcriptomic-aging genes. All genetic evidence is reported
transparently as nominal (hypothesis-generating); no estimate survives multiple-testing correction.

## Repository layout

```
scripts/    Analysis pipeline in execution order (R / Python / PowerShell)
results/    Result tables (< 5 MB each; large intermediates and raw GWAS files not included)
figures/    Figure files (PNG + PDF; fig1 also as editable SVG)
manuscript/ Manuscript source (Markdown)
```

## Data sources

| Dataset | Accession / source |
| --- | --- |
| Mother's age at death GWAS | GCST006699 |
| 90th-percentile survival GWAS | GCST008598 |
| Timmers et al. parental survival | eLife 8:e39856 (2019) summary statistics |
| UK Biobank parental attained age (Pilling) | Pilling et al. summary statistics |
| GTEx v8 brain cis-eQTL | GTEx Portal (V8, 13 brain regions) |
| eQTLGen whole-blood cis-eQTL | eQTLGen consortium (n = 31,684) |
| Brain expression–age cohorts | GEO GSE11882 (brain), GSE103232 (blood) |
| Skin expression cohort | GEO GSE226189 |
| Plasma pQTL | UK Biobank-PPP (Sun et al., Nature 2022) |
| eQTL Catalogue | EBI eQTL Catalogue |
| Single-cell localization | Human Protein Atlas |
| LD reference | 1000 Genomes EUR (phase 3) |

Raw GWAS/eQTL summary statistics are downloaded from the sources above; they are not redistributed
in this repository.

## Reproduction order

1. `install_r_packages_v3.R` — R package environment
2. `_simple_download.ps1` / `_parallel_download.ps1` / `dl_gtex_tar.py` / `eqtlcat_fetch.py` — fetch raw summary statistics
3. Expression–age layer: `02` → `03` → `04` → `10` → `36` → `37` → `58` → `64`
4. WGCNA + nomination: `06_wgcna.R` → `09_enrichment.R` → `11_l3_enrichment.R`
5. Blood benchmark MR + gate: `05_mr.R` → `07_evidence_grade.R` → `12_coloc.R` (+`12b`)
6. Genome-wide screen (corrected implementation): `17_gene_level_enrich.R` → `67_screen_corrected.R`
7. Brain-region MR: `13_gtex_brain_mr.R` → `22/27_gtex_signif_mr*.R` → `26_genelevel_timmers.R` →
   `52_ldpruned_core_mr.R` → `53_ukb_pilling_ldpruned_mr.R`
8. Robustness: `30_sensitivity_analysis.R` → `41_robustness_steiger.R` → `42_two_step_mr.R` →
   `54_reverse_window_1mb.R` → `55_anchor_6697.R` → `68_timmers_window_ld.R`
9. Colocalization: `21_brain_coloc.R` → `40_selenot_brain_coloc.R` → `19_newbatch_coloc_mr.R`
10. pQTL layer: `15`–`16` → `24_ukbppp_pqtl_mr.R` → `33_selenop_txnrd1_mr.R` → `45_selenium_pqtl_ext_mr.R`
11. Phenome scan: `29_ukb_pilling_mr.R` → `29c/29d` → `48_cognition_large_mr.R` → `69_s7_retry_phewas.R`
12. Figures + SI + manuscript: `34` → `35` → `56` → `59` → `70_make_s3_current.py` →
    `61_si_tables_docx.py` → `49_renumber_refs_na.py` → `50_md2docx_na.py` → `60_md2docx_embedded.py`

Script numbers are execution-order prefixes; lettered variants (`05b`, `12b`, `29b`–`29d`, `30b`,
`39b`, `41b`, `43b`, `44a`, `45a`) are configuration or iteration variants of their base script.

## Environment

- R 4.x (TwoSampleMR, coloc, limma, WGCNA, data.table, ggplot2; see `install_r_packages_v3.R`)
- Python 3.9+ (requests, pandas; docx build: python-docx)
- PLINK 1.9 for LD clumping / pruning
- All scripts were run on Windows; most contain **absolute paths** configured for the original
  analysis directory (`d:/code/bioinformatics/life/sl/...`). To re-run, adjust the `RES`/working
  paths at the top of each script to your local layout.

## Integrity

- `results/si_table_s3_tiers_current.csv` is the current per-gene evidence-tiering table (the
  legacy `evidence_grade.csv` extract is retained in `results/` for provenance and is superseded).
- The genome-wide screen was corrected during revision (window-definition error, eQTLGen coordinate
  columns → gene coordinates); `67_screen_corrected.R` is the corrected implementation and is the
  one referenced in the manuscript.

## License

Code: MIT. Result tables: CC-BY-4.0.
