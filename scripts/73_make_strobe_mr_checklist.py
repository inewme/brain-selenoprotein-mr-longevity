# -*- coding: utf-8 -*-
"""73_make_strobe_mr_checklist.py — completed STROBE-MR checklist for ACEL-26-02057.

Item texts abridged from the official STROBE-MR checklist (strobe-mr.org,
Skrivankova et al. 2021; checklist content CC BY 3.0, Equator Network).
Responses reference manuscript section names and SI tables.
"""
import os
from docx import Document
from docx.shared import Pt, Cm

TITLE = "Genetically higher brain selenoprotein T expression shows direction-consistent associations with parental longevity"
MID = "ACEL-26-02057"
DST = r"d:\code\bioinformatics\life\sl\manuscript\aging_cell\STROBE_MR_checklist_ACEL-26-02057.docx"

# (item_no, abridged item text, where reported / response)
ROWS = [
    ("1", "TITLE and ABSTRACT — Indicate MR as the study's design in the title and/or the abstract.",
     "Reported. The Summary states 'brain-region-resolved cis-eQTL Mendelian randomization with LD-pruned, quasi-independent instruments'; the running title and title emphasise the genetic-expression design. Summary, p. 1."),
    ("2", "INTRODUCTION — Background/rationale; is a potential causal relationship plausible; justify why MR is helpful.",
     "Reported. Introduction paras 1-3: longevity heritability, unexplained loci, tissue-mismatch failure mode of blood-derived instruments motivating brain-region-resolved cis-eQTL MR."),
    ("3", "INTRODUCTION — Objectives with pre-specified hypotheses; state MR intends to estimate causal effects under specific assumptions.",
     "Reported. Introduction final para: hypothesis that genetically regulated brain selenoprotein-T expression is associated with human lifespan; the manuscript states throughout that MR 'does not establish causality' and estimates are interpretable only as causal consistency under instrument assumptions."),
    ("4a", "METHODS — Setting: design, population, dates.",
     "Reported. Two-sample MR design; exposure GTEx v8 brain cis-eQTL (13 regions); outcomes GCST006699 (mother's lifespan, n=246,941), GCST008598 (90th-percentile survival, 11,262/25,483), Timmers parental-survival meta (n=1,012,240), three UK Biobank attained-age axes; European ancestry. Section 'Brain-region-resolved cis-eQTL MR nominates SELENOT' and Methods narrative."),
    ("4b", "METHODS — Participants: eligibility, selection, sample size, prior power calculations.",
     "Reported. 47 of 5,300 qualifying gene-region-outcome pairs retained after LD pruning (33 unique rsIDs); power quantified as minimum detectable effect at 80% power for every pruned estimate (SI Table S6)."),
    ("4c", "METHODS — Measurement, QC and selection of genetic variants.",
     "Reported. Independently significant GTEx v8 cis-eQTLs; LD pruning against 1000 Genomes EUR (r2 < 0.01, clumping p = 1); lead-variant window sanity checks; instrument lists in SI Table S4."),
    ("4d", "METHODS — Assessment/diagnostic criteria for exposure, outcome and other variables.",
     "Reported. Outcome encodings verified empirically with the APOE anchor SNP rs4420638 before directional interpretation (SI Table S5); expression-age layer uses linear age-continuous models (limma) and donor-level aggregation; screen windows gene body +/- 50 kb on gene coordinates."),
    ("4e", "METHODS — Ethics approval / informed consent, if relevant.",
     "Not applicable as new approval. All data are secondary, publicly available summary statistics or aggregate expression data from studies with their own ethics approval; stated in the Cover Letter."),
    ("5", "METHODS — Explicitly state the three core IV assumptions (relevance, independence, exclusion restriction) for main and sensitivity analyses.",
     "Reported. Relevance: instrument strength F = 41-196 (pQTL layer) and per-instrument detail (SI S4); independence: LD pruning to r2 < 0.01 plus disclosure of partial LD between the two lead blocks; exclusion restriction: colocalization, reverse-causation window scans, MR-Egger intercept, MR-PRESSO, leave-one-out. Discussion - Limitations."),
    ("6", "METHODS — Statistical methods: scale/units; variant handling and weights; MR estimator and covariates; missing data; multiple testing.",
     "Reported. Effect sizes on natural scales (lifespan years / attained age; expression SD); Wald ratio for single-instrument sets and IVW where >1 instrument; harmonisation with TwoSampleMR action = 2; MR-Egger, weighted median and MR-PRESSO as pleiotropy-robust comparisons; no individual-level missing data (summary statistics); BH correction within outcome family (31-32 tests) reported with explicit family-size caveats. Methods narrative; SI S2-S4."),
    ("7", "METHODS — Methods/prior knowledge used to assess the assumptions.",
     "Reported. Colocalization across 17 brain eQTL datasets and the extreme-longevity outcomes with an explicit signal-aware reading rule (uninformative outcome window = untested, not rejected); reverse-causation window scans (minimum p over all variants in each cis window); Egger intercept; Steiger directionality retained as legacy diagnostics (SI S4)."),
    ("8", "METHODS — Sensitivity and additional analyses (different estimators, replication, bias techniques, validation).",
     "Reported. Unpruned anticonservative configuration quantified and quarantined (SI S2); independent replication in Timmers and UK Biobank axes; pruned single-SNP phenome scan (SI S7); plasma selenium-pathway pQTL MR (SELENOP, TXNRD1, GPX1); GTEx donor-level composition sensitivity (SI S1c); corrected genome-wide screen reported transparently."),
    ("9a", "METHODS — Software, packages, versions.",
     "Reported. R with TwoSampleMR, limma and WGCNA; PLINK 1.9 for LD clumping. Exact package versions and full scripts (numbered pipeline, 01-72) are archived and versioned at GitHub (https://github.com/inewme/brain-selenoprotein-mr-longevity) and Zenodo (https://doi.org/10.5281/zenodo.25059608)."),
    ("9b", "METHODS — Pre-registration of protocol.",
     "Not pre-registered. This was an exploratory, hypothesis-generating analysis developed iteratively; the analysis record is fully disclosed through the versioned public code repository and the transparent reporting of the corrected genome-wide screen."),
    ("10a", "RESULTS — Numbers of individuals at each stage; reasons for exclusion; flow diagram.",
     "Reported. GTEx v8: 13 brain regions screened, 5,300 significant gene-region-outcome pairs qualifying, 47 retained after pruning (33 unique rsIDs); donor-level expression layer 382 donors; GSE11882 63 individuals/173 samples; one pathological screen window excluded by a span sanity check. Sections and Figure 1."),
    ("10b", "RESULTS — Summary statistics for exposure, outcome and other variables.",
     "Reported. Per-instrument b/se, EAF after harmonisation, F-statistics and legacy Steiger diagnostics (SI Table S4); expression-age coefficients with cohort-level statistics (SI Table S1); MDE per estimate (SI Table S6)."),
    ("10c", "RESULTS — Heterogeneity across meta-analysed previous studies.",
     "Not applicable. The parental-survival meta-analysis (Timmers et al.) is used as published; no new meta-analysis of previous studies was performed."),
    ("10d", "RESULTS — Two-sample MR: similarity of variant-exposure associations; sample overlap.",
     "Reported. Exposure (GTEx EUR) and outcome GWAS are European-ancestry; sample overlap is disclosed explicitly - the Timmers parental-survival meta partially includes UK Biobank, so the UKB attained-age axes are described as a triangulation within partially overlapping data rather than fully independent replication; the GCST006699/GCST008598 outcomes derive from UK Biobank-adjacent cohorts with overlap stated in Discussion - Limitations."),
    ("11a", "RESULTS — Variant-exposure and variant-outcome associations on an interpretable scale.",
     "Reported. Full per-instrument associations for the candidate panel (SI Table S4); anchor-SNP raw extraction verifying outcome encodings (SI Table S5)."),
    ("11b", "RESULTS — MR estimates with uncertainty, interpretable scale.",
     "Reported. All pruned estimates reported as b with SE and p (Figures 2-4; SI Table S3 current-tier extract); no conversion to OR/RR because outcomes are lifespan/attained-age traits."),
    ("11c", "RESULTS — Translation of relative risk into absolute risk, if relevant.",
     "Not applicable. Outcomes are continuous longevity traits (age at death / attained age); no clinical binary endpoints are modelled."),
    ("11d", "RESULTS — Plots to visualise results.",
     "Reported. Figure 2 (pruned forest/scatter with p annotations), Figure 3 (pruned vs unpruned comparison), Figure 4 (selenium-pathway pQTL CIs), Figure 5 (evidence-tier matrix)."),
    ("12a", "RESULTS — Assessment of the validity of the assumptions.",
     "Reported. Colocalization PP.H4 with explicit uninformative-window semantics; minimum outcome-window p from reverse-causation scans; Egger intercept (cerebellar caveat p = 0.011 disclosed); Figure 3c quantifies LD-correlation inflation."),
    ("12b", "RESULTS — Additional statistics (heterogeneity, I2, Q, E-value).",
     "Reported. IVW heterogeneity Q and Egger/PRESSO diagnostics are contained in the archived per-estimate result tables (GitHub/Zenodo); leave-one-out and PRESSO summaries in the manuscript narrative."),
    ("13", "RESULTS — Sensitivity analyses: robustness, directionality (bidirectional MR), comparison with non-MR analyses, additional plots.",
     "Reported. Robustness: pleiotropy-robust estimators and unpruned-vs-pruned comparison; directionality: reverse-causation window scans (a bounded scan of the outcome window rather than full bidirectional MR - stated); non-MR comparison: expression-age decline in two cohorts; Figure 3 visualises the LD-inflation contrast."),
    ("14", "DISCUSSION — Summarize key results with reference to objectives.",
     "Reported. Discussion and Summary: direction-consistent nominal evidence across five parameterizations; no estimate survives multiple-testing correction; hypothesis-generating."),
    ("15", "DISCUSSION — Limitations: IV assumptions, potential bias (direction and magnitude), imprecision.",
     "Reported. Enumerated Limitations section (nine items) covering nominal-only significance, power, partial sample overlap, uninformative colocalization windows, ancestry scope (EUR), the n_regions proxy limitation, and the corrected-screen history."),
    ("16", "DISCUSSION — Interpretation: cautious meaning; mechanism and gene-environment equivalence; clinical relevance.",
     "Reported. All causal language is 'direction-consistent'/'causal consistency, never confirmation'; mechanism section proposes the brain-selenium-homeostasis model as a hypothesis; clinical relevance is framed as target-engagement for future selenium/ER-stress interventions, with no intervention claim."),
    ("17", "DISCUSSION — Generalizability to other populations, exposure periods, exposure levels.",
     "Reported. European-ancestry summary statistics limit generalizability (Limitations); exposure is genetically determined adult brain expression; cis-expression levels span the natural range."),
    ("18", "OTHER — Funding and role of funders.",
     "Reported. No external funding was received; no funder role. Cover Letter and manuscript funding statement."),
    ("19", "OTHER — Data availability and statistical code accessibility.",
     "Reported. Data Availability section: all datasets are public (accession numbers listed); complete pipeline and result tables at GitHub (https://github.com/inewme/brain-selenoprotein-mr-longevity) and permanently versioned on Zenodo (https://doi.org/10.5281/zenodo.25059608); preprint at https://doi.org/10.21203/rs.3.rs-12029420/v1."),
    ("20", "OTHER — Conflicts of interest.",
     "Reported. The author declares no competing interests (manuscript declaration and Cover Letter)."),
]

doc = Document()
doc.styles["Normal"].font.name = "Times New Roman"
doc.styles["Normal"].font.size = Pt(10)

h = doc.add_paragraph()
r = h.add_run("Completed STROBE-MR Checklist")
r.bold = True; r.font.size = Pt(14)

for line in [
    "Manuscript: " + TITLE,
    "Manuscript ID: " + MID + "  (Aging Cell)",
    "Checklist reference: Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the Reporting of Observational Studies in Epidemiology using Mendelian Randomization (STROBE-MR) Statement. JAMA 2021;326(20):2050-2060; Explanation and Elaboration: BMJ 2021;375:n2233.",
    "Checklist content abridged from the official STROBE-MR checklist (www.strobe-mr.org), used under CC BY 3.0 (Equator Network). 20 items; item texts shortened for fit, full wording at the source link.",
]:
    p = doc.add_paragraph(); rr = p.add_run(line); rr.font.size = Pt(9.5)
    p.paragraph_format.space_after = Pt(4)

tb = doc.add_table(rows=len(ROWS) + 1, cols=3)
tb.style = "Table Grid"
hdr = ["Item", "STROBE-MR item (abridged)", "Where reported in the manuscript / response"]
for j, t in enumerate(hdr):
    c = tb.rows[0].cells[j]; c.text = t
    for pp in c.paragraphs:
        for rr in pp.runs: rr.bold = True; rr.font.size = Pt(8.5)

widths = [Cm(1.3), Cm(6.2), Cm(9.0)]
for i, (no, item, resp) in enumerate(ROWS, start=1):
    cells = tb.rows[i].cells
    for j, t in enumerate([no, item, resp]):
        cells[j].text = t
        for pp in cells[j].paragraphs:
            for rr in pp.runs: rr.font.size = Pt(8)

for row in tb.rows:
    for j, w in enumerate(widths):
        row.cells[j].width = w

doc.save(DST)
print("saved:", DST, os.path.getsize(DST), "bytes,", len(ROWS), "items")
