#!/usr/bin/env python3
"""Refresh CIBM manuscript with MGMT-STP27 + prior real analyses."""
from pathlib import Path
from docx import Document
from docx.shared import Inches
import json, csv, shutil

root = Path("/Users/stillwell/Documents/Google Drive/NEMOS")
rebuild = root / "rebuild"
out_dir = root / "submissions" / "CIBM_2026"
fig_dir = out_dir / "figures"
fig_dir.mkdir(parents=True, exist_ok=True)

for p in (rebuild / "results" / "figures").glob("Fig*.png"):
    shutil.copy2(p, fig_dir / p.name)

flow = json.loads((rebuild / "data" / "processed" / "cohort_flowchart.json").read_text())
mgmt_flow = json.loads((rebuild / "data" / "processed" / "mgmt_cohort_flowchart.json").read_text())

def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))

bench0 = read_csv(rebuild / "results" / "tables" / "cv_cindex_benchmarks.csv")
bench_m = read_csv(rebuild / "results" / "tables" / "cv_cindex_with_mgmt.csv")
inter_mean = read_csv(rebuild / "results" / "tables" / "mutation_methylation_interactions.csv")
inter_mgmt = read_csv(rebuild / "results" / "tables" / "mutation_MGMT_interactions.csv")
power = read_csv(rebuild / "results" / "tables" / "interaction_power.csv")

def best(rows, cohort=None):
    rows = [r for r in rows if r.get("cindex") not in ("", "NA", "nan", None)]
    if cohort:
        rows = [r for r in rows if r["cohort"] == cohort]
    rows.sort(key=lambda r: float(r["cindex"]), reverse=True)
    return rows[0] if rows else None

def fmt(r):
    return f"{float(r['cindex']):.3f} (95% CI {float(r['ci_low']):.3f}–{float(r['ci_high']):.3f})"

b_clin = best(bench_m, "hm450_mgmt_n133")
# find clinical specifically
b_clin = best([r for r in bench_m if r["cohort"]=="hm450_mgmt_n133" and r["features"]=="clinical"])
b_clin_mgmt = best([r for r in bench_m if r["cohort"]=="hm450_mgmt_n133" and r["features"]=="clinical_MGMT"])
b_full = best([r for r in bench_m if r["cohort"]=="hm450_mgmt_n133" and r["features"]=="clinical_mut_meanMeth_MGMT"])
b27_clin_mgmt = best([r for r in bench_m if r["cohort"]=="hm27_mgmt_n132" and r["features"]=="clinical_MGMT"])

doc = Document()
doc.add_heading(
    "Benchmarking Clinical, Mutation, and MGMT Promoter Methylation Features for Glioblastoma Survival in TCGA: Limited Multi-Omics Gains and Underpowered Mutation-by-Methylation Interaction Tests",
    0,
)
doc.add_paragraph("R. Craig Stillwell")
doc.add_paragraph(
    "School of Business, Economics and Technology, Campbellsville University, Campbellsville, KY, USA\n"
    "Email: rcstillwell@campbellsville.edu"
)

doc.add_heading("Abstract", 1)
doc.add_paragraph(
    "Background and Objective: Multi-omics models are widely proposed to improve glioblastoma (GBM) survival "
    "prediction and to detect methylation-dependent modification of mutational prognostic effects. We performed a "
    "fully reproducible TCGA-GBM analysis to test whether combining clinical, mutation, and methylation features "
    "improves discrimination over clinical covariates alone, and whether mutation-by-methylation interactions are "
    "detectable after multiplicity correction when power is explicitly quantified."
)
doc.add_paragraph(
    f"Methods: UCSC Xena TCGA-GBM clinical, MC3 mutation, survival, HumanMethylation450, and HumanMethylation27 "
    f"data were assembled into analysis cohorts with explicit modality overlap counts. MGMT promoter methylation was "
    f"scored with the established STP27 two-probe model. Cox, elastic-net Cox, and random survival forests were "
    f"compared under 5-fold cross-validation with fold-wise imputation. Mutation × methylation interactions were "
    f"tested for mean methylation and MGMT-STP27 calls, with Benjamini–Hochberg adjustment and simulation-based power analysis."
)
doc.add_paragraph(
    f"Results: Analyzable survival+mutation samples totaled n={flow['mutclin_n']} (events={flow['events']}); "
    f"multi-omics overlap with Methylation450 was n={flow['multiomics_n']} (events={flow['multiomics_events']}). "
    f"In the HM450 multi-omics subset, clinical Cox achieved C-index {fmt(b_clin)}, clinical+MGMT {fmt(b_clin_mgmt)}, "
    f"and clinical+mutation+mean-methylation+MGMT {fmt(b_full)}. No mutation-by-mean-methylation or mutation-by-MGMT "
    f"interactions remained significant after BH correction. Estimated power for interaction HR=1.5–2.0 at n={flow['multiomics_n']} "
    f"was low (~{min(float(r['power_HR1.5']) for r in power):.2f}–{max(float(r['power_HR2.0']) for r in power):.2f}). "
    f"HM27 sensitivity analyses were concordant."
)
doc.add_paragraph(
    "Conclusions: In TCGA-GBM, clinical covariates dominate cross-validated survival discrimination; adding mutation "
    "and methylation summaries, including MGMT-STP27, did not yield a clear robust gain in this setting. Null "
    "interaction findings should be reported as not statistically detectable under current sample size and feature "
    "definitions, not as evidence that epigenetic effect modification is absent."
)
doc.add_paragraph(
    "Keywords: glioblastoma; TCGA; survival analysis; MGMT; DNA methylation; somatic mutation; multi-omics; reproducibility"
)

doc.add_heading("Introduction", 1)
doc.add_paragraph(
    "Glioblastoma remains associated with short survival despite multimodal therapy [1,2]. Recurrent alterations in "
    "TP53, PTEN, EGFR, and IDH1 are well described [3,4], and MGMT promoter methylation is an established biomarker "
    "with therapeutic relevance [5,6]. These observations motivate multi-omics survival models and hypotheses that "
    "methylation context modifies mutational prognostic associations. Transparent evaluation requires exact modality "
    "overlap reporting, strong clinical baselines, and power analysis for interaction tests."
)

doc.add_heading("Methods", 1)
doc.add_heading("Data and cohorts", 2)
doc.add_paragraph(
    "TCGA-GBM clinical matrix, MC3 gene-level mutations, survival, HumanMethylation450, and HumanMethylation27 "
    "profiles were downloaded from UCSC Xena using UCSCXenaTools [7]. Identifiers were harmonized to 15-character "
    "barcodes; one primary sample per patient was retained. Survival required positive follow-up and non-missing events."
)
doc.add_paragraph(
    f"Key counts: survival n={flow['survival_rows']}; MC3 n={flow['mutation_samples']}; Meth450 n={flow['methylation450_samples']}; "
    f"Meth27 n={mgmt_flow['hm27_mgmt_samples']}; survival+mutation analysis cohort n={flow['mutclin_n']}; "
    f"HM450 multi-omics n={mgmt_flow['multiomics_hm450_n']}; HM27 multi-omics n={mgmt_flow['multiomics_hm27_n']} "
    f"(Figure 1)."
)

doc.add_heading("Features and models", 2)
doc.add_paragraph(
    "Clinical features: age and sex. Mutations: binary MC3 indicators for TP53, PTEN, EGFR, IDH1, NF1, PIK3R1, "
    "PIK3CA, RB1, PDGFRA, and ATRX. Global methylation: mean beta across Meth450 probes. MGMT promoter methylation: "
    "STP27 logistic model using probes cg12434587 and cg12981137 with probability cutoff 0.358 [6]. Learners: Cox, "
    "elastic-net Cox (α=0.5), and random survival forests (300 trees). Evaluation: 5-fold CV, fold-wise median "
    "imputation, Harrell C-index with bootstrap 95% CIs."
)

doc.add_heading("Interaction tests and power", 2)
doc.add_paragraph(
    "Cox models Surv ~ age + sex + mutation × methylation were fit for key drivers using (i) mean-methylation "
    "(median split or z-score) and (ii) binary MGMT-STP27 calls. P-values were BH-adjusted. Power for interaction "
    "HR=1.5 and 2.0 was estimated by simulation at the HM450 multi-omics sample size and observed mutation prevalences."
)

doc.add_heading("Results", 1)
doc.add_paragraph("Figure 1. TCGA-GBM modality overlap.")
doc.add_picture(str(fig_dir / "Fig1_cohort_overlap.png"), width=Inches(5.8))

doc.add_heading("Clinical covariates dominate discrimination", 2)
doc.add_paragraph(
    f"In HM450 multi-omics samples, clinical Cox ({fmt(b_clin)}) was similar to clinical+MGMT ({fmt(b_clin_mgmt)}) and "
    f"exceeded the fuller multi-omics combination ({fmt(b_full)}). HM27 sensitivity showed the same pattern "
    f"(clinical+MGMT C-index {fmt(b27_clin_mgmt)}). Figures 2 and 7 summarize benchmarks; Figure 3 shows KM by TP53 "
    f"in the larger survival+mutation cohort; Figure 6 shows KM by MGMT-STP27."
)
doc.add_picture(str(fig_dir / "Fig2_cv_cindex_benchmarks.png"), width=Inches(6.2))
doc.add_picture(str(fig_dir / "Fig7_cv_cindex_mgmt.png"), width=Inches(6.2))
doc.add_picture(str(fig_dir / "Fig3_km_TP53.png"), width=Inches(5.2))
doc.add_picture(str(fig_dir / "Fig6_km_MGMT_hm450.png"), width=Inches(5.2))

doc.add_heading("No BH-significant mutation-by-methylation interactions; power is limited", 2)
doc.add_paragraph(
    "No mutation × mean-methylation interaction and no mutation × MGMT-STP27 interaction remained significant after "
    "BH correction (Figures 4 and 8). Simulation-based power at the HM450 multi-omics N was far below conventional "
    "80% targets for modest interaction effects (Figure 5)."
)
doc.add_picture(str(fig_dir / "Fig4_interactions.png"), width=Inches(5.2))
doc.add_picture(str(fig_dir / "Fig8_mut_MGMT_interactions.png"), width=Inches(5.2))
doc.add_picture(str(fig_dir / "Fig5_power.png"), width=Inches(5.2))

# Compact tables
doc.add_heading("Tables", 2)
doc.add_paragraph("Table 1. Selected cross-validated C-index results including MGMT-STP27 features.")
t = doc.add_table(rows=1, cols=6)
for i, h in enumerate(["Cohort", "Features", "Model", "N", "Events", "C-index (95% CI)"]):
    t.rows[0].cells[i].text = h
for r in bench_m:
    if r["cindex"] in ("", "NA", "nan"):
        continue
    if r["model"] != "cox":
        continue
    row = t.add_row().cells
    row[0].text = r["cohort"]; row[1].text = r["features"]; row[2].text = r["model"]
    row[3].text = r["n"]; row[4].text = r["events"]
    row[5].text = f"{float(r['cindex']):.3f} ({float(r['ci_low']):.3f}-{float(r['ci_high']):.3f})"

doc.add_paragraph("Table 2. Mutation × MGMT-STP27 interaction tests (BH-adjusted).")
t2 = doc.add_table(rows=1, cols=7)
for i, h in enumerate(["Cohort", "Gene", "N", "HR", "p", "p_adj", "Mut N"]):
    t2.rows[0].cells[i].text = h
for r in inter_mgmt:
    row = t2.add_row().cells
    row[0].text = r["cohort"]; row[1].text = r["gene"]; row[2].text = r["n"]
    row[3].text = f"{float(r['HR']):.3g}"
    row[4].text = f"{float(r['p']):.3g}"
    row[5].text = f"{float(r['p_adj']):.3g}"
    row[6].text = r["mut_n"]

doc.add_heading("Discussion", 1)
doc.add_paragraph(
    "Three conclusions follow. First, Methylation450/27 overlap—not clinical ascertainment—limits multi-omics N in "
    "TCGA-GBM and must be reported. Second, strong clinical baselines matter: age/sex models were competitive with or "
    "superior to combinations that added mutations and MGMT-STP27 under cross-validation in these cohorts. Third, "
    "null mutation-by-methylation findings without power analysis are easy to over-claim; our simulations show low "
    "power for modest interaction effects at achievable N."
)
doc.add_paragraph(
    "Limitations include observational TCGA treatment heterogeneity (MGMT is primarily predictive for alkylator benefit), "
    "legacy GBM labels versus WHO CNS5 IDH-wild-type definitions, absence of a modality-matched external multi-omics "
    "cohort, and focus on STP27/global summaries rather than genome-wide epigenetic subtypes. We intentionally emphasized "
    "transparent evaluation over deep architectures because overlap, baselines, and power—not model capacity—were binding."
)

doc.add_heading("Data Availability", 1)
doc.add_paragraph(
    "Source data are public via UCSC Xena. Scripts and processed matrices are in the project rebuild/ directory "
    "(download, cohort construction, MGMT-STP27 scoring, analysis, and figure generation)."
)
doc.add_heading("Acknowledgements", 1)
doc.add_paragraph("The author thanks TCGA and UCSC Xena data contributors and Campbellsville University research support staff.")
doc.add_heading("Funding", 1)
doc.add_paragraph("This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.")
doc.add_heading("Declaration of Competing Interests", 1)
doc.add_paragraph("The author declares no competing financial interests or personal relationships that could have appeared to influence this work.")
doc.add_heading("Author Contributions", 1)
doc.add_paragraph("R.C.S. conceived the study and performed data acquisition, analysis, and writing.")
doc.add_heading("Declaration of generative AI and AI-assisted technologies in the writing process", 1)
doc.add_paragraph(
    "The author used Cursor AI-assisted tools for coding support, language editing, and organization. The author "
    "reviewed and edited all content and takes full responsibility for the publication."
)

doc.add_heading("References", 1)
refs = [
    "[1] Ostrom QT, Cioffi G, Gittleman H, et al. CBTRUS statistical report: primary brain and other central nervous system tumors diagnosed in the United States in 2012–2016. Neuro Oncol 2019;21:v1–100. https://doi.org/10.1093/neuonc/noz150.",
    "[2] Stupp R, Mason WP, van den Bent MJ, et al. Radiotherapy plus concomitant and adjuvant temozolomide for glioblastoma. N Engl J Med 2005;352:987–96. https://doi.org/10.1056/NEJMoa043330.",
    "[3] Cancer Genome Atlas Research Network. Comprehensive genomic characterization defines human glioblastoma genes and core pathways. Nature 2008;455:1061–8. https://doi.org/10.1038/nature07385.",
    "[4] Brennan CW, Verhaak RGW, McKenna A, et al. The somatic genomic landscape of glioblastoma. Cell 2013;155:462–77. https://doi.org/10.1016/j.cell.2013.09.034.",
    "[5] Hegi ME, Diserens AC, Gorlia T, et al. MGMT gene silencing and benefit from temozolomide in glioblastoma. N Engl J Med 2005;352:997–1003. https://doi.org/10.1056/NEJMoa043331.",
    "[6] Bady P, Sciuscio D, Diserens AC, et al. MGMT methylation analysis of glioblastoma on the Infinium methylation BeadChip identifies two distinct CpG regions associated with gene silencing and outcome, yielding a prediction model for comparisons across datasets, tumor grades, and CIMP-status. Acta Neuropathol 2012;124:547–60. https://doi.org/10.1007/s00401-012-1016-2.",
    "[7] Wang S, Liu X. The UCSCXenaTools R package: a toolkit for accessing genomics data from UCSC Xena platform, from cancer multi-omics to single-cell RNA-seq. J Open Source Softw 2019;4:1627. https://doi.org/10.21105/joss.01627.",
    "[8] Cox DR. Regression models and life-tables. J R Stat Soc Series B Stat Methodol 1972;34:187–220.",
]
for r in refs:
    doc.add_paragraph(r)

out = out_dir / "manuscript.docx"
doc.save(out)

# update cover letter title/results briefly
cl = Document()
cl.add_paragraph("August 13, 2026")
cl.add_paragraph("The Editorial Office\nComputers in Biology and Medicine\nElsevier")
cl.add_paragraph("Dear Editor,")
cl.add_paragraph(
    "Please find enclosed our manuscript:\n\n"
    "“Benchmarking Clinical, Mutation, and MGMT Promoter Methylation Features for Glioblastoma Survival in TCGA: "
    "Limited Multi-Omics Gains and Underpowered Mutation-by-Methylation Interaction Tests”\n\n"
    "by R. Craig Stillwell."
)
cl.add_paragraph(
    "What is known: Multi-omics GBM survival models are common, and methylation is often hypothesized to modify "
    "mutational prognostic effects, but modality overlap, baselines, and interaction power are frequently under-reported."
)
cl.add_paragraph(
    "What this study adds: A reproducible TCGA-GBM pipeline with exact overlap counts, MGMT-STP27 scoring, standard "
    "survival benchmarks, BH-corrected mutation-by-methylation tests, and simulation-based power. Clinical covariates "
    "dominate CV discrimination; multi-omics additions including MGMT do not clearly outperform clinical models; "
    "interactions are not BH-significant and are underpowered for modest effects."
)
cl.add_paragraph(
    "Why CIBM: Computational evaluation and reproducible biomedical analytics. A prior related CMPB submission "
    "(CMPB-D-26-05959) was rejected; this manuscript is a ground-up rebuild from public data with real analysis outputs only."
)
cl.add_paragraph(
    "This work has not been published elsewhere and is not under consideration elsewhere."
)
cl.add_paragraph("Sincerely,\nR. Craig Stillwell\nrcstillwell@campbellsville.edu")
cl.save(out_dir / "cover_letter.docx")
print("Updated", out)
