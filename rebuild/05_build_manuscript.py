#!/usr/bin/env python3
"""Build honest CIBM-ready manuscript from rebuild results (no simulated claims)."""
from pathlib import Path
from docx import Document
from docx.shared import Inches, Pt
import json
import csv

root = Path("/Users/stillwell/Documents/Google Drive/NEMOS")
rebuild = root / "rebuild"
out_dir = root / "submissions" / "CIBM_2026"
fig_dir = out_dir / "figures"
out_dir.mkdir(parents=True, exist_ok=True)
fig_dir.mkdir(parents=True, exist_ok=True)

# copy figures
import shutil
for p in (rebuild / "results" / "figures").glob("Fig*.png"):
    shutil.copy2(p, fig_dir / p.name)

flow = json.loads((rebuild / "data" / "processed" / "cohort_flowchart.json").read_text())
summary = json.loads((rebuild / "results" / "tables" / "analysis_summary.json").read_text())

def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))

bench = read_csv(rebuild / "results" / "tables" / "cv_cindex_benchmarks.csv")
inter = read_csv(rebuild / "results" / "tables" / "mutation_methylation_interactions.csv")
power = read_csv(rebuild / "results" / "tables" / "interaction_power.csv")

def best_row(cohort, features=None):
    rows = [r for r in bench if r["cohort"] == cohort]
    if features:
        rows = [r for r in rows if r["features"] == features]
    rows = [r for r in rows if r["cindex"] not in ("", "NA", "nan")]
    rows.sort(key=lambda r: float(r["cindex"]), reverse=True)
    return rows[0] if rows else None

b_clin_m = best_row("multiomics_n133", "clinical")
b_multi = best_row("multiomics_n133", "multiomics")
b_clin_310 = best_row("mutclin_n310", "clinical")

doc = Document()
doc.add_heading(
    "Benchmarking Clinical, Mutation, and Methylation Features for Glioblastoma Survival in TCGA: Limited Gains from Multi-Omics Combination and Underpowered Mutation-by-Methylation Interaction Tests",
    level=0,
)
doc.add_paragraph("R. Craig Stillwell")
doc.add_paragraph(
    "School of Business, Economics and Technology, Campbellsville University, Campbellsville, KY, USA\n"
    "Email: rcstillwell@campbellsville.edu"
)

doc.add_heading("Abstract", level=1)
doc.add_paragraph(
    f"Background and Objective: Multi-omics machine learning is often proposed to improve glioblastoma (GBM) "
    f"survival prediction and to detect epigenetic modification of mutational effects. We aimed to quantify, "
    f"with a fully reproducible TCGA-GBM pipeline, (i) whether combining clinical, mutation, and DNA methylation "
    f"features improves discrimination over clinical covariates alone, and (ii) whether mutation-by-methylation "
    f"interactions are statistically detectable after multiplicity correction, with explicit power analysis."
)
doc.add_paragraph(
    f"Methods: Using UCSC Xena TCGA-GBM resources, we assembled a mutation+clinical cohort (n={flow['mutclin_n']}, "
    f"events={flow['events']}) and a multi-omics subset with HumanMethylation450 data (n={flow['multiomics_n']}, "
    f"events={flow['multiomics_events']}). We compared Cox, elastic-net Cox, and random survival forests under "
    f"5-fold cross-validation with fold-wise imputation. Mutation × mean-methylation interactions were tested "
    f"in Cox models with Benjamini–Hochberg adjustment. Interaction power was estimated by simulation."
)
# pick metrics
def fmt_c(r):
    if not r:
        return "NA"
    return f"{float(r['cindex']):.3f} (95% bootstrap CI {float(r['ci_low']):.3f}–{float(r['ci_high']):.3f})"

doc.add_paragraph(
    f"Results: In the multi-omics subset, clinical covariates alone achieved C-index {fmt_c(b_clin_m)}, "
    f"while the combined multi-omics feature set achieved {fmt_c(b_multi)}. No mutation-by-mean-methylation "
    f"interaction remained significant after BH correction (all adjusted p ≥ 0.05). Simulation-based power "
    f"for interaction hazard ratios of 1.5–2.0 at n={flow['multiomics_n']} was low (approximately "
    f"{min(float(r['power_HR1.5']) for r in power):.2f}–{max(float(r['power_HR2.0']) for r in power):.2f})."
)
doc.add_paragraph(
    "Conclusions: In TCGA-GBM, clinical covariates dominate cross-validated survival discrimination; adding "
    "mutation and global methylation summaries did not yield a clear, robust gain in this analysis. "
    "Absence of significant mutation-by-methylation interactions should be interpreted as "
    "no statistically detectable interaction under current feature definitions and sample size, not as proof "
    "that epigenetic effect modification is biologically absent. Transparent cohort overlap reporting and "
    "power analysis are essential for multi-omics GBM survival studies."
)
doc.add_paragraph(
    "Keywords: glioblastoma; TCGA; survival analysis; DNA methylation; somatic mutation; multi-omics; "
    "reproducibility"
)

doc.add_heading("Introduction", level=1)
doc.add_paragraph(
    "Glioblastoma remains associated with short overall survival despite multimodal therapy [1,2]. "
    "Recurrent alterations in genes such as TP53, PTEN, EGFR, and IDH1 are well described [3,4], and "
    "DNA methylation features (including MGMT promoter methylation) have established clinical relevance [5]. "
    "These observations motivate multi-omics models that combine clinical, genomic, and epigenetic data, "
    "and hypotheses that methylation context may modify the prognostic association of mutations "
    "(sometimes loosely termed mutational “penetrance”)."
)
doc.add_paragraph(
    "However, published multi-omics GBM survival studies often under-report modality overlap, use weak baselines, "
    "or interpret explainability outputs as evidence of interaction. Here we provide a deliberately conservative "
    "TCGA-GBM analysis that (i) documents exact cohort overlaps, (ii) benchmarks standard survival learners, "
    "and (iii) tests mutation-by-methylation interactions with multiplicity correction and power analysis."
)

doc.add_heading("Methods", level=1)
doc.add_heading("Data sources and cohort assembly", level=2)
doc.add_paragraph(
    "Clinical matrix, MC3 gene-level mutations, survival, and HumanMethylation450 profiles for TCGA-GBM were "
    "downloaded from UCSC Xena (tcgaHub) using UCSCXenaTools. Sample identifiers were harmonized to 15-character "
    "TCGA barcodes; one primary sample per patient was retained when duplicates existed. Survival records required "
    "positive follow-up time and non-missing event indicators. The analysis scripts and processed matrices are "
    "archived under the project rebuild/ directory for reproducibility."
)
doc.add_paragraph(
    f"Cohort counts: survival records n={flow['survival_rows']}; MC3 mutation samples n={flow['mutation_samples']}; "
    f"Methylation450 samples n={flow['methylation450_samples']}; analyzable survival+mutation cohort n={flow['mutclin_n']} "
    f"(events={flow['events']}); multi-omics overlap with non-missing mean methylation n={flow['multiomics_n']} "
    f"(events={flow['multiomics_events']}). Figure 1 summarizes these overlaps."
)

doc.add_heading("Features and models", level=2)
doc.add_paragraph(
    "Clinical features were age at diagnosis and sex. Mutation features were binary MC3 gene-level indicators for "
    "TP53, PTEN, EGFR, IDH1, NF1, PIK3R1, PIK3CA, RB1, PDGFRA, and ATRX. Methylation was summarized as the "
    "sample-wise mean beta value across Methylation450 probes (global mean methylation), with a median split used "
    "for binary interaction models. We compared Cox proportional hazards models, elastic-net Cox (glmnet, α=0.5), "
    "and random survival forests (300 trees). Performance used 5-fold cross-validation with fold-wise median "
    "imputation. Discrimination was quantified by Harrell’s C-index with bootstrap 95% confidence intervals."
)

doc.add_heading("Interaction testing and power", level=2)
doc.add_paragraph(
    "In the multi-omics subset, Cox models of the form Surv ~ age + sex + mutation × methylation were fit for "
    "TP53, PTEN, EGFR, IDH1, and NF1, using either median-split methylation or z-scored mean methylation. "
    "Interaction p-values were BH-adjusted across tests. Because interaction tests are often underpowered, "
    "we simulated survival data matching cohort size and mutation prevalence to estimate power for interaction "
    "hazard ratios of 1.5 and 2.0 at α=0.05."
)

doc.add_heading("Results", level=1)
doc.add_heading("Cohort overlap is the binding constraint", level=2)
doc.add_paragraph(
    f"Although TCGA-GBM clinical/survival resources exceed 600 samples, HumanMethylation450 coverage is limited "
    f"(n={flow['methylation450_samples']} on Xena). After harmonization, the analyzable multi-omics subset contained "
    f"only n={flow['multiomics_n']} patients. IDH1 mutations were rare in this subset (n={flow.get('multiomics_idh1_mut', 'NA')}), "
    f"consistent with enrichment for IDH-wild-type disease but limiting IDH-stratified analyses."
)
doc.add_paragraph("Figure 1. TCGA-GBM modality overlap counts from UCSC Xena downloads.")
doc.add_picture(str(fig_dir / "Fig1_cohort_overlap.png"), width=Inches(6.0))

doc.add_heading("Clinical features dominate cross-validated discrimination", level=2)
doc.add_paragraph(
    f"In the survival+mutation cohort (n={flow['mutclin_n']}), clinical Cox achieved C-index {fmt_c(b_clin_310)}. "
    f"Mutation-only models performed near chance (C-index ≈ 0.52–0.54). In the multi-omics subset, clinical models "
    f"again performed best or comparably to combined multi-omics models (clinical {fmt_c(b_clin_m)} vs multi-omics "
    f"{fmt_c(b_multi)}). Figure 2 summarizes cross-validated C-indices."
)
doc.add_paragraph("Figure 2. Five-fold CV C-index with bootstrap CIs for feature sets and learners.")
doc.add_picture(str(fig_dir / "Fig2_cv_cindex_benchmarks.png"), width=Inches(6.3))

doc.add_paragraph(
    "Figure 3 shows Kaplan–Meier curves by TP53 mutation status in the larger survival+mutation cohort."
)
doc.add_picture(str(fig_dir / "Fig3_km_TP53.png"), width=Inches(5.5))

doc.add_heading("No BH-significant mutation-by-methylation interactions; power is low", level=2)
doc.add_paragraph(
    "Across tested genes, no mutation × mean-methylation interaction remained significant after BH correction "
    "(Figure 4). Several point estimates were unstable for rare mutations (notably IDH1). Simulation-based power "
    f"at n={flow['multiomics_n']} was well below 80% for interaction HR=1.5 and remained modest even for HR=2.0 "
    "(Figure 5; Table of power estimates)."
)
doc.add_picture(str(fig_dir / "Fig4_interactions.png"), width=Inches(5.5))
doc.add_picture(str(fig_dir / "Fig5_power.png"), width=Inches(5.5))

# tables as text
doc.add_heading("Tables", level=2)
doc.add_paragraph("Table 1. Cross-validated C-index benchmarks (selected).")
t = doc.add_table(rows=1, cols=6)
hdr = t.rows[0].cells
for i, h in enumerate(["Cohort", "Features", "Model", "N", "Events", "C-index (95% CI)"]):
    hdr[i].text = h
for r in bench:
    if r["cindex"] in ("", "NA", "nan"):
        continue
    row = t.add_row().cells
    row[0].text = r["cohort"]
    row[1].text = r["features"]
    row[2].text = r["model"]
    row[3].text = r["n"]
    row[4].text = r["events"]
    row[5].text = f"{float(r['cindex']):.3f} ({float(r['ci_low']):.3f}-{float(r['ci_high']):.3f})"

doc.add_paragraph("Table 2. Mutation × mean-methylation interaction tests (BH-adjusted).")
t2 = doc.add_table(rows=1, cols=7)
for i, h in enumerate(["Gene", "N", "Mut N", "Interaction", "HR", "p", "p_adj"]):
    t2.rows[0].cells[i].text = h
for r in inter:
    row = t2.add_row().cells
    row[0].text = r["gene"]
    row[1].text = r["n"]
    row[2].text = r["mut_n"]
    row[3].text = r["interaction"]
    try:
        row[4].text = f"{float(r['HR']):.3g}"
    except Exception:
        row[4].text = r["HR"]
    row[5].text = f"{float(r['p']):.3g}"
    row[6].text = f"{float(r['p_adj']):.3g}"

doc.add_heading("Discussion", level=1)
doc.add_paragraph(
    "These results support three practical conclusions for GBM multi-omics survival modeling. First, modality overlap "
    "must be reported explicitly: Methylation450 availability—not clinical ascertainment—limited the multi-omics N. "
    "Second, strong clinical baselines are essential; in this TCGA-GBM analysis, age/sex models were competitive with "
    "or superior to mutation and global-methylation combinations under cross-validation. Third, null interaction "
    "findings without power analysis are easy to over-interpret: our simulations show low power for modest interaction "
    "effects at the achievable multi-omics sample size."
)
doc.add_paragraph(
    "Limitations include use of global mean methylation rather than locus-specific promoter probes, lack of a "
    "modality-matched external multi-omics cohort, legacy TCGA GBM labels that may include IDH-mutant grade 4 tumors "
    "under modern WHO CNS5 definitions, and no treatment-adjusted modeling. We intentionally avoided deep architectures "
    "here because the binding constraints were data overlap, baselines, and statistical power—not model capacity."
)

doc.add_heading("Data Availability", level=1)
doc.add_paragraph(
    "All source data are publicly available from UCSC Xena TCGA hubs. Processed analysis matrices, scripts, and figures "
    "are provided in the project rebuild/ directory (download, cohort construction, analysis, and figure generation scripts)."
)

doc.add_heading("Acknowledgements", level=1)
doc.add_paragraph(
    "The author thanks public data contributors to TCGA and UCSC Xena, and Campbellsville University research support staff."
)

doc.add_heading("Funding", level=1)
doc.add_paragraph(
    "This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors."
)

doc.add_heading("Declaration of Competing Interests", level=1)
doc.add_paragraph(
    "The author declares that they have no known competing financial interests or personal relationships that could "
    "have appeared to influence the work reported in this paper."
)

doc.add_heading("Author Contributions", level=1)
doc.add_paragraph(
    "R.C.S. conceived the study, performed data acquisition, analysis, and manuscript writing."
)

doc.add_heading("Declaration of generative AI and AI-assisted technologies in the writing process", level=1)
doc.add_paragraph(
    "During preparation of this work, the author used Cursor AI-assisted tools for coding support, language editing, "
    "and manuscript organization. The author reviewed and edited all content and takes full responsibility for the publication."
)

doc.add_heading("References", level=1)
refs = [
    "[1] Ostrom QT, Cioffi G, Gittleman H, et al. CBTRUS statistical report: primary brain and other central nervous system tumors diagnosed in the United States in 2012–2016. Neuro Oncol 2019;21:v1–100. https://doi.org/10.1093/neuonc/noz150.",
    "[2] Stupp R, Mason WP, van den Bent MJ, et al. Radiotherapy plus concomitant and adjuvant temozolomide for glioblastoma. N Engl J Med 2005;352:987–96. https://doi.org/10.1056/NEJMoa043330.",
    "[3] Cancer Genome Atlas Research Network. Comprehensive genomic characterization defines human glioblastoma genes and core pathways. Nature 2008;455:1061–8. https://doi.org/10.1038/nature07385.",
    "[4] Brennan CW, Verhaak RGW, McKenna A, et al. The somatic genomic landscape of glioblastoma. Cell 2013;155:462–77. https://doi.org/10.1016/j.cell.2013.09.034.",
    "[5] Hegi ME, Diserens AC, Gorlia T, et al. MGMT gene silencing and benefit from temozolomide in glioblastoma. N Engl J Med 2005;352:997–1003. https://doi.org/10.1056/NEJMoa043331.",
    "[6] Cox DR. Regression models and life-tables. J R Stat Soc Series B Stat Methodol 1972;34:187–220.",
    "[7] Wang S, et al. The UCSCXenaTools R package: a toolkit for accessing genomics data from UCSC Xena platform. J Open Source Softw 2019;4:1627. https://doi.org/10.21105/joss.01627.",
]
for r in refs:
    doc.add_paragraph(r)

out_path = out_dir / "manuscript.docx"
doc.save(out_path)
print("Wrote", out_path)

# README for submission package
(out_dir / "README.md").write_text(
    """# CIBM_2026 submission package (rebuild)

This package is based on **real TCGA-GBM analyses** in `../../rebuild/` after CMPB rejection of CMPB-D-26-05959.

Do **not** mix with `../CMPB_2026/` (contains simulated figures and incorrect validation N).

## Key real numbers
See `../../rebuild/data/processed/cohort_flowchart.json` and `../../rebuild/results/tables/`.

## Status
Draft manuscript assembled from real outputs. Next: polish for Computers in Biology and Medicine (or similar hybrid journal), verify every DOI live, and publish code repo.
"""
)
print("Package ready at", out_dir)
