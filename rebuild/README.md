# NEMOS rebuild — reproducible TCGA-GBM survival benchmarking

This directory is the **authoritative analysis tree** after rejection of CMPB-D-26-05959.

Do **not** use `submissions/CMPB_2026/` for new submissions (simulated figures / incorrect validation N).

## What this produces

Honest TCGA-GBM evaluation of:
- clinical vs mutation vs methylation (including **MGMT-STP27**) survival models
- mutation × methylation interaction tests with BH correction
- simulation-based power for interactions

## Key real cohort sizes

See `data/processed/cohort_flowchart.json` and `data/processed/mgmt_cohort_flowchart.json`.

Typical locked counts from the current freeze:
- Survival + mutations: **n=310** (237 events)
- HM450 multi-omics: **n=133** (89 events)
- HM27 multi-omics (MGMT): **n=132** (104 events)

## Reproduce

From repository root:

```bash
Rscript rebuild/01_download_tcga_gbm.R
Rscript rebuild/02_build_cohort.R
Rscript rebuild/03_analyze.R
Rscript rebuild/04_figures_and_power.R
Rscript rebuild/06_mgmt_stp27_features.R
Rscript rebuild/07_analyze_mgmt.R
Rscript rebuild/09_idhwt_sensitivity.R
python3 rebuild/10_final_manuscript.py
```

Raw Xena downloads are large and gitignored; re-fetch with step 01.

## Outputs

- `data/processed/` — analysis matrices
- `results/tables/` — C-index benchmarks, interactions, power
- `results/figures/` — manuscript figures
- `../submissions/CIBM_2026/` — draft journal package

## Integrity rules

- Every Results figure is generated from scripts above (no simulated Results plots)
- Every N comes from flowchart JSON
- Claims of external multi-omics validation are not made without modality-matched data
