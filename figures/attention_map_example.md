# Attention Map Example (for manuscript)

**Description:**
This figure should display an example attention map from the Transformer model, highlighting how the model attends to different omics features (e.g., mutation and methylation) for a representative patient or feature set.

**To create:**
- Extract attention weights from the trained Transformer model (e.g., using PyTorch hooks or model outputs).
- Visualize as a heatmap (e.g., with matplotlib/seaborn in Python).
- Save as PDF/PNG and include as `figures/attention_map_example.png` in the manuscript.

**Caption suggestion:**
"Example attention map from the multi-modal Transformer, illustrating feature-level interactions between mutation and methylation inputs. Higher intensity indicates greater model attention."
