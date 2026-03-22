import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# Simulate attention weights for demonstration (replace with real model output if available)
np.random.seed(0)
attention = np.abs(np.random.randn(10, 10))
attention = attention / attention.sum(axis=1, keepdims=True)

plt.figure(figsize=(7, 6))
sns.heatmap(attention, cmap='viridis', annot=False, cbar=True)
plt.title('Example Attention Map (Simulated)')
plt.xlabel('Feature Index')
plt.ylabel('Feature Index')
plt.tight_layout()
plt.savefig('figures/attention_map_example.png', dpi=300)
print('Attention map saved as figures/attention_map_example.png')
