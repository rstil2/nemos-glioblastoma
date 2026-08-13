#!/usr/bin/env python3
"""Final CIBM manuscript assembly from all rebuild outputs."""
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
idh = json.loads((rebuild / "results" / "tables" / "idhwt_sensitivity_summary.json").read_text())

def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))

bench_m = read_csv(rebuild / "results" / "tables" / "cv_cindex_with_mgmt.csv")
inter_mgmt = read_csv(rebuild / "results" / "tables" / "mutation_MGMT_interactions.csv")
inter_idh = read_csv(rebuild / "results" / "tables" / "idhwt_mutation_MGMT_interactions.csv")
sens = read_csv(rebuild / "results" / "tables" / "idhwt_sensitivity_cindex.csv")
power = read_csv(rebuild / "results" / "tables" / "interaction_power.csv")

def pick(rows, **kw):
    out = rows
    for k, v in kw.items():
        out = [r for r in out if r.get(k) == v]
    out = [r for r in out if r.get("cindex") not in ("", "NA", "nan", None)]
    out.sort(key=lambda r: float(r["cindex"]), reverse=True)
    return out[0] if out else None

def fmt(r):
    return f"{float(r['cindex']):.3f} (95% CI {float(r['ci_low']):.3f}–{float(r['ci_high']):.3f})"

b_clin = pick(bench_m, cohort="hm450_mgmt_n133", features="clinical", model="cox")
b_clin_mgmt = pick(bench_m, cohort="hm450_mgmt_n133", features="clinical_MGMT", model="cox")
b_full = pick(bench_m, cohort="hm450_mgmt_n133", features="clinical_mut_meanMeth_MGMT", model="cox")
b27 = pick(bench_m, cohort="hm27_mgmt_n132", features="clinical_MGMT", model="cox")
s_all = pick(sens, cohort="hm450_all", features="clinical")
s_wt = pick(sens, cohort="hm450_IDH1wt", features="clinical")

doc = Document()
doc.add_heading(
    "Benchmarking Clinical, Mutation, and MGMT Promoter Methylation Features for Glioblastoma Survival in TCGA: "
    "Limited Multi-Omics Gains and Underpowered Mutation-by-Methylation Interaction Tests",
    0,
)
p = doc.add_paragraph()
run = p.add_run("R. Craig Stillwell")
run.bold = True
doc.add_paragraph(
    "School of Business, Economics and Technology, Campbellsville University, Campbellsville, KY, USA\n"
    "Correspondence: rcstillwell@campbellsville.edu"
)

doc.add_heading("Abstract", 1)
doc.add_paragraph(
    "Background and Objective: Multi-omics models are frequently proposed to improve glioblastoma (GBM) survival "
    "prediction and to detect methylation-dependent modification of mutational prognostic effects. We evaluated, "
    "in a fully reproducible TCGA-GBM pipeline, whether clinical, mutation, and methylation features (including "
    "MGMT-STP27) improve discrimination over clinical covariates alone, and whether mutation-by-methylation "
    "interactions are detectable after multiplicity correction when statistical power is quantified."
)
doc.add_paragraph(
    f"Methods: Clinical, MC3 mutation, survival, HumanMethylation450, and HumanMethylation27 data were obtained "
    f"from UCSC Xena. Cohorts were defined by explicit modality overlap. MGMT promoter methylation was scored with "
    f"STP27. Cox, elastic-net Cox, and random survival forests were compared under 5-fold cross-validation with "
    f"fold-wise imputation. Mutation × methylation interactions were tested with Benjamini–Hochberg adjustment. "
    f"Power was estimated by simulation. An IDH1-wild-type sensitivity analysis approximated a WHO CNS5-aligned GBM definition."
)
doc.add_paragraph(
    f"Results: Survival+mutation samples totaled n={flow['mutclin_n']} (events={flow['events']}); HM450 multi-omics "
    f"overlap was n={flow['multiomics_n']} (events={flow['multiomics_events']}). Clinical Cox achieved C-index "
    f"{fmt(b_clin)}; clinical+MGMT {fmt(b_clin_mgmt)}; and clinical+mutation+mean-methylation+MGMT {fmt(b_full)}. "
    f"HM27 results were concordant (clinical+MGMT {fmt(b27)}). No mutation-by-MGMT or mutation-by-mean-methylation "
    f"interactions remained BH-significant in full or IDH1-wild-type subsets. Estimated power for interaction "
    f"HR=1.5–2.0 at the HM450 multi-omics size was low "
    f"(~{min(float(r['power_HR1.5']) for r in power):.2f}–{max(float(r['power_HR2.0']) for r in power):.2f}). "
    f"IDH1-wild-type restriction (n={idh['hm450_IDH1wt_n']}) did not change the qualitative conclusions "
    f"(clinical C-index {fmt(s_wt)})."
)
doc.add_paragraph(
    "Conclusions: In TCGA-GBM, clinical covariates dominate cross-validated discrimination; adding mutation and "
    "methylation summaries including MGMT-STP27 did not yield a clear robust gain. Null interaction findings indicate "
    "no statistically detectable effect under current sample size and feature definitions, not proof that epigenetic "
    "effect modification is absent. Transparent overlap reporting and power analysis should be standard in multi-omics "
    "GBM survival studies."
)
doc.add_paragraph(
    "Keywords: glioblastoma; TCGA; survival analysis; MGMT; DNA methylation; somatic mutation; multi-omics; "
    "reproducibility; WHO CNS5"
)

doc.add_heading("1. Introduction", 1)
doc.add_paragraph(
    "Glioblastoma remains associated with short overall survival despite surgery, radiotherapy, and chemotherapy [1,2]. "
    "Recurrent alterations involving TP53, PTEN, EGFR, and IDH1 are well established [3,4], and MGMT promoter methylation "
    "is a clinically important biomarker for alkylating-agent benefit [5,6]. These observations motivate multi-omics "
    "survival models and hypotheses that methylation context modifies mutational prognostic associations."
)
doc.add_paragraph(
    "Under WHO CNS5, glioblastoma is defined as IDH-wild-type; IDH-mutant grade 4 tumors are classified separately [8]. "
    "Legacy TCGA “GBM” labels therefore require sensitivity analyses that restrict to IDH-wild-type cases when modern "
    "definitions are intended. Separately, multi-omics studies often under-report modality overlap, use weak baselines, "
    "or interpret null interaction tests without power analysis. This study addresses those gaps with a conservative, "
    "fully scripted TCGA-GBM evaluation."
)

doc.add_heading("2. Methods", 1)
doc.add_heading("2.1 Data sources and cohort construction", 2)
doc.add_paragraph(
    "TCGA-GBM clinical matrix, MC3 gene-level mutations, survival tables, HumanMethylation450, and HumanMethylation27 "
    "profiles were downloaded from UCSC Xena using UCSCXenaTools [7]. Sample IDs were harmonized to 15-character barcodes; "
    "one primary tumor aliquot per patient was retained when duplicates existed. Records required positive follow-up time "
    "and non-missing vital-status events. All scripts and processed matrices are provided in the project rebuild/ directory."
)
doc.add_paragraph(
    f"Figure 1 reports overlap counts. Analyzable survival+mutation cohort: n={flow['mutclin_n']} "
    f"(events={flow['events']}). HM450 multi-omics: n={mgmt_flow['multiomics_hm450_n']} "
    f"(events={mgmt_flow['multiomics_hm450_events']}). HM27 multi-omics with MGMT-STP27: "
    f"n={mgmt_flow['multiomics_hm27_n']} (events={mgmt_flow['multiomics_hm27_events']})."
)
doc.add_paragraph("Figure 1. TCGA-GBM modality overlap from UCSC Xena.")
doc.add_picture(str(fig_dir / "Fig1_cohort_overlap.png"), width=Inches(5.8))

doc.add_heading("2.2 Features", 2)
doc.add_paragraph(
    "Clinical features were age at diagnosis and sex. Mutation features were binary MC3 indicators for TP53, PTEN, EGFR, "
    "IDH1, NF1, PIK3R1, PIK3CA, RB1, PDGFRA, and ATRX. Global methylation was the sample-wise mean beta value across "
    "Meth450 probes. MGMT promoter methylation used the STP27 model on probes cg12434587 and cg12981137 with probability "
    "cutoff 0.358 [6]."
)

doc.add_heading("2.3 Predictive models and validation", 2)
doc.add_paragraph(
    "We compared Cox proportional hazards models, elastic-net Cox (glmnet, α = 0.5), and random survival forests "
    "(300 trees). Discrimination used 5-fold cross-validation with fold-wise median imputation for numeric features. "
    "Harrell’s C-index was reported with bootstrap 95% confidence intervals (200 resamples)."
)

doc.add_heading("2.4 Interaction testing, power, and IDH1-wild-type sensitivity", 2)
doc.add_paragraph(
    "Cox models of the form Surv ~ age + sex + mutation × methylation were fit for key drivers using mean-methylation "
    "summaries and binary MGMT-STP27 calls. P-values were BH-adjusted. Simulation-based power for interaction hazard "
    "ratios of 1.5 and 2.0 was estimated at the HM450 multi-omics sample size and observed mutation prevalences. "
    "As a WHO CNS5-aligned sensitivity analysis, primary HM450 benchmarks and MGMT interaction tests were repeated after "
    "excluding IDH1-mutant tumors (IDH2 was not assessed in this gene panel extract)."
)

doc.add_heading("3. Results", 1)
doc.add_heading("3.1 Clinical covariates dominate cross-validated discrimination", 2)
doc.add_paragraph(
    f"In the HM450 multi-omics subset, clinical Cox achieved C-index {fmt(b_clin)}. Adding MGMT-STP27 yielded "
    f"{fmt(b_clin_mgmt)}. The fuller combination of clinical, mutations, mean methylation, and MGMT achieved "
    f"{fmt(b_full)}, without improvement over clinical covariates alone. HM27 sensitivity was concordant "
    f"(clinical+MGMT {fmt(b27)}). Figures 2 and 7 summarize benchmarks."
)
doc.add_picture(str(fig_dir / "Fig2_cv_cindex_benchmarks.png"), width=Inches(6.1))
doc.add_picture(str(fig_dir / "Fig7_cv_cindex_mgmt.png"), width=Inches(6.1))
doc.add_paragraph("Figure 3. Kaplan–Meier curves by TP53 mutation in the survival+mutation cohort.")
doc.add_picture(str(fig_dir / "Fig3_km_TP53.png"), width=Inches(5.2))
doc.add_paragraph("Figure 6. Kaplan–Meier curves by MGMT-STP27 class in the HM450 multi-omics subset.")
doc.add_picture(str(fig_dir / "Fig6_km_MGMT_hm450.png"), width=Inches(5.2))

doc.add_heading("3.2 No BH-significant mutation-by-methylation interactions; power is low", 2)
doc.add_paragraph(
    "No mutation × mean-methylation interaction and no mutation × MGMT-STP27 interaction remained significant after "
    "BH correction (Figures 4 and 8). Simulation-based power at n = "
    f"{flow['multiomics_n']} was well below 80% for modest interaction effects (Figure 5)."
)
doc.add_picture(str(fig_dir / "Fig4_interactions.png"), width=Inches(5.2))
doc.add_picture(str(fig_dir / "Fig8_mut_MGMT_interactions.png"), width=Inches(5.2))
doc.add_picture(str(fig_dir / "Fig5_power.png"), width=Inches(5.2))

doc.add_heading("3.3 IDH1-wild-type sensitivity", 2)
doc.add_paragraph(
    f"Excluding IDH1-mutant cases left n={idh['hm450_IDH1wt_n']} HM450 multi-omics patients. Clinical discrimination "
    f"remained similar ({fmt(s_all)} overall vs {fmt(s_wt)} IDH1-wild-type). Mutation × MGMT interactions remained "
    f"non-significant after BH adjustment (Figure 9; Table 3)."
)
doc.add_picture(str(fig_dir / "Fig9_idhwt_sensitivity.png"), width=Inches(5.5))

doc.add_heading("4. Discussion", 1)
doc.add_paragraph(
    "Three practical conclusions follow. First, methylation-array overlap—not clinical ascertainment—limits multi-omics "
    "sample size in TCGA-GBM and must be reported explicitly. Second, strong clinical baselines are essential: age and sex "
    "were competitive with or superior to combinations that added mutations and MGMT-STP27 under cross-validation. Third, "
    "null mutation-by-methylation findings without power analysis are easy to over-interpret; at achievable N, power for "
    "modest interaction effects was low."
)
doc.add_paragraph(
    "Limitations include observational treatment heterogeneity (MGMT is primarily predictive for alkylator benefit), "
    "use of an IDH1-only wild-type proxy rather than complete WHO CNS5 molecular criteria, absence of a modality-matched "
    "external multi-omics cohort, and reliance on STP27/global summaries rather than genome-wide epigenetic subtypes. "
    "We intentionally emphasized transparent evaluation over deep architectures because overlap, baselines, and power—"
    "not model capacity—were the binding constraints."
)

doc.add_heading("5. Conclusions", 1)
doc.add_paragraph(
    "A reproducible TCGA-GBM analysis shows limited cross-validated gains from combining mutation and methylation "
    "summaries with clinical covariates, and no BH-significant mutation-by-methylation interactions under low power. "
    "Future multi-omics GBM survival claims should lead with cohort-overlap accounting, strong clinical baselines, and "
    "pre-specified power for interaction hypotheses."
)

doc.add_heading("Tables", 1)
doc.add_paragraph("Table 1. Selected HM450/HM27 cross-validated Cox C-index results.")
t = doc.add_table(rows=1, cols=5)
for i, h in enumerate(["Cohort", "Features", "N/Events", "C-index", "95% CI"]):
    t.rows[0].cells[i].text = h
for r in bench_m:
    if r["model"] != "cox" or r["cindex"] in ("", "NA", "nan"):
        continue
    if r["features"] not in ("clinical", "clinical_MGMT", "clinical_mut_MGMT", "clinical_mut_meanMeth_MGMT", "MGMT_STP27"):
        continue
    row = t.add_row().cells
    row[0].text = r["cohort"]
    row[1].text = r["features"]
    row[2].text = f"{r['n']}/{r['events']}"
    row[3].text = f"{float(r['cindex']):.3f}"
    row[4].text = f"{float(r['ci_low']):.3f}-{float(r['ci_high']):.3f}"

doc.add_paragraph("Table 2. Mutation × MGMT-STP27 interactions (BH-adjusted).")
t2 = doc.add_table(rows=1, cols=7)
for i, h in enumerate(["Cohort", "Gene", "N", "Mut N", "HR", "p", "p_adj"]):
    t2.rows[0].cells[i].text = h
for r in inter_mgmt:
    row = t2.add_row().cells
    row[0].text = r["cohort"]; row[1].text = r["gene"]; row[2].text = r["n"]; row[3].text = r["mut_n"]
    row[4].text = f"{float(r['HR']):.3g}"; row[5].text = f"{float(r['p']):.3g}"; row[6].text = f"{float(r['p_adj']):.3g}"

doc.add_paragraph("Table 3. IDH1-wild-type sensitivity (HM450).")
t3 = doc.add_table(rows=1, cols=5)
for i, h in enumerate(["Cohort", "Features", "N/Events", "C-index", "95% CI"]):
    t3.rows[0].cells[i].text = h
for r in sens:
    if "hm450" not in r["cohort"]:
        continue
    row = t3.add_row().cells
    row[0].text = r["cohort"]; row[1].text = r["features"]
    row[2].text = f"{r['n']}/{r['events']}"
    row[3].text = f"{float(r['cindex']):.3f}"
    row[4].text = f"{float(r['ci_low']):.3f}-{float(r['ci_high']):.3f}"

doc.add_paragraph("Table 3b. Mutation × MGMT interactions in IDH1-wild-type HM450 samples.")
t4 = doc.add_table(rows=1, cols=6)
for i, h in enumerate(["Gene", "N", "Mut N", "HR", "p", "p_adj"]):
    t4.rows[0].cells[i].text = h
for r in inter_idh:
    row = t4.add_row().cells
    row[0].text = r["gene"]; row[1].text = r["n"]; row[2].text = r["mut_n"]
    row[3].text = f"{float(r['HR']):.3g}"; row[4].text = f"{float(r['p']):.3g}"; row[5].text = f"{float(r['p_adj']):.3g}"

doc.add_heading("Data Availability", 1)
doc.add_paragraph(
    "Source data are publicly available from UCSC Xena. Analysis scripts, processed matrices, tables, and figures are "
    "in the project rebuild/ directory and accompanying GitHub repository."
)
doc.add_heading("Acknowledgements", 1)
doc.add_paragraph("The author thanks TCGA and UCSC Xena data contributors and Campbellsville University research support staff.")
doc.add_heading("Funding", 1)
doc.add_paragraph("This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.")
doc.add_heading("Declaration of Competing Interests", 1)
doc.add_paragraph("The author declares no known competing financial interests or personal relationships that could have appeared to influence this work.")
doc.add_heading("Author Contributions", 1)
doc.add_paragraph("R.C.S. conceived the study and performed data acquisition, analysis, and manuscript writing.")
doc.add_heading("Declaration of generative AI and AI-assisted technologies in the writing process", 1)
doc.add_paragraph(
    "The author used Cursor AI-assisted tools for coding support, language editing, and manuscript organization. "
    "The author reviewed and edited all content and takes full responsibility for the publication."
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
    "[8] Louis DN, Perry A, Wesseling P, et al. The 2021 WHO Classification of Tumors of the Central Nervous System: a summary. Neuro Oncol 2021;23:1231–51. https://doi.org/10.1093/neuonc/noab106.",
    "[9] Cox DR. Regression models and life-tables. J R Stat Soc Series B Stat Methodol 1972;34:187–220.",
]
for r in refs:
    doc.add_paragraph(r)

doc.save(out_dir / "manuscript.docx")

# Cover letter
cl = Document()
cl.add_paragraph("August 13, 2026")
cl.add_paragraph("The Editorial Office\nComputers in Biology and Medicine\nElsevier")
cl.add_paragraph("Dear Editor,")
cl.add_paragraph(
    "Please find enclosed our manuscript entitled:\n\n"
    "“Benchmarking Clinical, Mutation, and MGMT Promoter Methylation Features for Glioblastoma Survival in TCGA: "
    "Limited Multi-Omics Gains and Underpowered Mutation-by-Methylation Interaction Tests”\n\n"
    "by R. Craig Stillwell, submitted as an original research article."
)
cl.add_paragraph(
    "What is known. Multi-omics GBM survival models are common, and methylation is often hypothesized to modify "
    "mutational prognostic effects. Modality overlap, clinical baselines, WHO CNS5 alignment, and interaction power "
    "are frequently under-reported."
)
cl.add_paragraph(
    "What this study adds. A fully reproducible UCSC Xena TCGA-GBM pipeline with exact overlap counts, MGMT-STP27 "
    "scoring, standard survival benchmarks, BH-corrected mutation-by-methylation tests, simulation-based power, and "
    "an IDH1-wild-type sensitivity analysis. Clinical covariates dominate cross-validated discrimination; multi-omics "
    "additions do not clearly outperform clinical models; interactions are not BH-significant and are underpowered for "
    "modest effects."
)
cl.add_paragraph(
    "Why Computers in Biology and Medicine. The contribution is computational and evaluative: transparent cohort "
    "accounting, reproducible benchmarking, and disciplined interpretation of null interaction findings."
)
cl.add_paragraph(
    "A related earlier submission to Computer Methods and Programs in Biomedicine (CMPB-D-26-05959) was rejected. "
    "The present manuscript is a ground-up rebuild from public data with real analysis outputs only. This work is not "
    "published or under consideration elsewhere."
)
cl.add_paragraph("Sincerely,\n\nR. Craig Stillwell\nCorresponding Author\nrcstillwell@campbellsville.edu")
cl.save(out_dir / "cover_letter.docx")

# highlights + competing interests for EM-like readiness
h = Document()
h.add_heading("Highlights", 1)
bullets = [
    "TCGA-GBM Meth450 multi-omics overlap is n=133, not the full clinical cohort.",
    "Clinical covariates dominate cross-validated GBM survival discrimination.",
    "Adding mutations and MGMT-STP27 does not clearly beat clinical models.",
    "No BH-significant mutation-by-methylation interactions were detected.",
    "Interaction tests are underpowered for modest effects at this sample size.",
]
for b in bullets:
    assert len(b) <= 85, (len(b), b)
    h.add_paragraph(b, style="List Bullet")
h.save(out_dir / "highlights.docx")

c = Document()
c.add_heading("Declaration of Competing Interests", 1)
c.add_paragraph(
    "The author declares that they have no known competing financial interests or personal relationships "
    "that could have appeared to influence the work reported in this paper."
)
c.add_paragraph("Author: R. Craig Stillwell")
c.add_paragraph("Date: 13 August 2026")
c.save(out_dir / "declaration_of_competing_interests.docx")

(out_dir / "README.md").write_text(
    """# CIBM submission package

Built from real analyses in `../../rebuild/` (post CMPB-D-26-05959 rejection).

## Upload-ready files
- `manuscript.docx`
- `cover_letter.docx`
- `highlights.docx` (each bullet ≤85 characters)
- `declaration_of_competing_interests.docx`
- `figures/Fig1`–`Fig9` PNG files

## Reproduce
See `../../rebuild/README.md`.
"""
)

print("Final manuscript package written to", out_dir)
for b in bullets:
    print(len(b), b)
