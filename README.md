# NEMOS / glioblastoma multi-omics survival evaluation

Reproducible **TCGA-GBM** survival benchmarking after rejection of an earlier non-reproducible manuscript (CMPB-D-26-05959).

## Start here

- Analysis pipeline: [`rebuild/`](rebuild/)
- Journal draft package: [`submissions/CIBM_2026/`](submissions/CIBM_2026/)
- Status: [`rebuild/STATUS.md`](rebuild/STATUS.md)

## Do not use

- `submissions/CMPB_2026/` — rejected package with simulated figures and incorrect validation cohort claims (`DO_NOT_SUBMIT.txt`)

## Reproduce

```bash
Rscript rebuild/01_download_tcga_gbm.R
Rscript rebuild/02_build_cohort.R
Rscript rebuild/03_analyze.R
Rscript rebuild/04_figures_and_power.R
Rscript rebuild/06_mgmt_stp27_features.R
Rscript rebuild/07_analyze_mgmt.R
Rscript rebuild/09_idhwt_sensitivity.R
python3 rebuild/08_refresh_manuscript.py
python3 rebuild/10_final_manuscript.py
```

## License / data

TCGA/Xena data are public. Code in this repository is provided for reproducibility of the analyses described in `submissions/CIBM_2026/`.
