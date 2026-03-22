# Feature Importance Comparison (for manuscript)

**Description:**
This figure should compare feature importance scores (e.g., SHAP values) for the top features in the multi-modal Transformer model, highlighting mutation, methylation, and CNV contributions.

**To create:**
- Extract SHAP values for all features from the model.
- Plot the top 10-20 features as a barplot or summary plot (matplotlib/seaborn).
- Save as PDF/PNG and include as `figures/feature_importance_comparison.png` in the manuscript.

**Caption suggestion:**
"Comparison of feature importance (SHAP values) for the top features in the multi-modal Transformer model, showing the relative contributions of mutation, methylation, and CNV features to survival prediction."
