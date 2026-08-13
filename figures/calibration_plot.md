# Calibration Plot (for manuscript)

**Description:**
This figure should show a calibration plot comparing predicted survival probabilities from the model to observed outcomes (e.g., using deciles of predicted risk).

**To create:**
- Bin patients by predicted risk (e.g., deciles).
- Plot predicted vs. observed survival (e.g., Kaplan-Meier or observed event rate per bin).
- Use matplotlib/seaborn in Python.
- Save as PDF/PNG and include as `figures/calibration_plot.png` in the manuscript.

**Caption suggestion:**
"Calibration plot comparing predicted survival probabilities from the multi-modal Transformer to observed outcomes in the discovery cohort. Perfect calibration is indicated by the diagonal."
