import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

fig, ax = plt.subplots(figsize=(8, 5))

# Draw input blocks
ax.add_patch(mpatches.FancyBboxPatch((0.1, 0.7), 0.18, 0.15, boxstyle="round,pad=0.02", color="#a6cee3", label='Mutation'))
ax.text(0.19, 0.77, 'Mutation', ha='center', va='center', fontsize=10)
ax.add_patch(mpatches.FancyBboxPatch((0.1, 0.5), 0.18, 0.15, boxstyle="round,pad=0.02", color="#b2df8a", label='Methylation'))
ax.text(0.19, 0.57, 'Methylation', ha='center', va='center', fontsize=10)
ax.add_patch(mpatches.FancyBboxPatch((0.1, 0.3), 0.18, 0.15, boxstyle="round,pad=0.02", color="#fb9a99", label='CNV'))
ax.text(0.19, 0.37, 'CNV', ha='center', va='center', fontsize=10)

# Embedding layers
ax.arrow(0.28, 0.775, 0.12, 0, head_width=0.03, head_length=0.02, fc='k', ec='k')
ax.arrow(0.28, 0.575, 0.12, 0, head_width=0.03, head_length=0.02, fc='k', ec='k')
ax.arrow(0.28, 0.375, 0.12, 0, head_width=0.03, head_length=0.02, fc='k', ec='k')
ax.add_patch(mpatches.FancyBboxPatch((0.32, 0.25), 0.18, 0.7, boxstyle="round,pad=0.02", color="#fdbf6f", alpha=0.7))
ax.text(0.41, 0.65, 'Embedding\nLayers', ha='center', va='center', fontsize=10)

# Transformer encoder layers
ax.arrow(0.5, 0.65, 0.12, 0, head_width=0.03, head_length=0.02, fc='k', ec='k')
ax.add_patch(mpatches.FancyBboxPatch((0.54, 0.45), 0.18, 0.3, boxstyle="round,pad=0.02", color="#cab2d6", alpha=0.7))
ax.text(0.63, 0.6, 'Transformer\nEncoder\n(2 layers, 8 heads)', ha='center', va='center', fontsize=10)

# Output
ax.arrow(0.72, 0.6, 0.12, 0, head_width=0.03, head_length=0.02, fc='k', ec='k')
ax.add_patch(mpatches.FancyBboxPatch((0.76, 0.55), 0.14, 0.1, boxstyle="round,pad=0.02", color="#ffff99", alpha=0.7))
ax.text(0.83, 0.6, 'Survival\nPrediction', ha='center', va='center', fontsize=10)

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis('off')
plt.tight_layout()
plt.savefig('figures/model_architecture.png', dpi=300)
print('Model architecture diagram saved as figures/model_architecture.png')
