import numpy as np
import matplotlib.pyplot as plt

# Simulate SHAP values for demonstration (replace with real SHAP values if available)
np.random.seed(0)
features = ['MGMT_promoter_meth','TP53_mut','Global_meth','PTEN_mut','IDH1_mut']
shap_values = np.abs(np.random.randn(5))

plt.figure(figsize=(7, 4))
plt.barh(features, shap_values, color='#1f77b4')
plt.xlabel('Mean(|SHAP value|)')
plt.title('Feature Importance (Simulated)')
plt.tight_layout()
plt.savefig('figures/feature_importance_comparison.png', dpi=300)
print('Feature importance plot saved as figures/feature_importance_comparison.png')
