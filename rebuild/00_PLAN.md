# NEMOS Rebuild Plan (post CMPB-D-26-05959 reject)

## Locked decisions (agent-led)

1. **Do not resubmit the CMPB package.** It contains simulated figures, incorrect validation N, and non-reproducible claims.
2. **Scientific product:** Honest TCGA-GBM computational paper:
   - Multi-omics survival benchmarking (clinical / mutation / methylation / combined)
   - Formal mutation × gene-promoter methylation interaction tests with **power analysis**
   - Transparent negative or positive results as the data show
3. **Drop until supported by real runs:** Transformer C-index 0.74/0.71, Columbia n=150, simulated SHAP/attention/calibration as Results, mouse transfer claims, inaccessible GitHub.
4. **Architecture:** Prefer strong classical + standard ML survival baselines first (Cox, elastic-net Cox, Random Survival Forest). Add a simple neural survival model only if it is fully specified, trained, and ablated — not as an unearned novelty claim.
5. **Cohorts:**
   - Discovery/analysis: TCGA-GBM from UCSC Xena (phenotype + mutect2 + methylation450), with explicit N after QC.
   - Validation: **internal held-out / nested CV** for multi-omics; optional secondary cohort only if modality-matched. Do **not** claim Columbia multi-omics validation.
   - Report IDH status and discuss WHO CNS5 (IDH-WT GBM vs IDH-mutant grade 4) as a sensitivity analysis.
6. **Target journal (after real results):** hybrid no-APC venue suited to reproducible biomedical computation (e.g. *Computers in Biology and Medicine* or similar). Final pick after we have real metrics.
7. **Integrity rules:** Every figure/table from frozen script outputs; every N from a cohort flowchart; every DOI verified; public repo with code+processed matrices before submission.

## Workstream

| Phase | Deliverable |
|---|---|
| A | Download + QC TCGA-GBM; write cohort flowchart counts |
| B | Feature engineering (drivers, promoter meth, clinical) |
| C | Prediction benchmarks + CV metrics with CIs |
| D | Interaction models + power analysis |
| E | Real figures/tables |
| F | New manuscript + cover letter in `submissions/` for chosen journal |
| G | GitHub public release |

## Non-negotiables from CMPB reviews

- No simulated Results figures
- No wrong external cohort N
- Nested/fold-wise preprocessing (no leakage)
- Stronger baselines
- Power for null interactions
- Accessible code
- Clean references
