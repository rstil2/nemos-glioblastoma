import numpy as np
import matplotlib.pyplot as plt
from sklearn.calibration import calibration_curve

# Simulate predictions and outcomes (replace with real data if available)
np.random.seed(0)
y_true = np.random.binomial(1, 0.5, 200)
y_pred = np.clip(np.random.beta(2, 2, 200), 0, 1)

prob_true, prob_pred = calibration_curve(y_true, y_pred, n_bins=10)

plt.figure(figsize=(6, 6))
plt.plot(prob_pred, prob_true, marker='o', label='Model')
plt.plot([0, 1], [0, 1], linestyle='--', color='gray', label='Perfectly calibrated')
plt.xlabel('Predicted probability')
plt.ylabel('Observed frequency')
plt.title('Calibration Plot (Simulated)')
plt.legend()
plt.tight_layout()
plt.savefig('figures/calibration_plot.png', dpi=300)
print('Calibration plot saved as figures/calibration_plot.png')
