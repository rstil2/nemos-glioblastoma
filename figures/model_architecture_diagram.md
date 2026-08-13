# Model Architecture Diagram (for manuscript)

**Description:**
This figure illustrates the multi-modal Transformer architecture used in the study. It shows the input layers for mutation, methylation, and CNV features, modality-specific embeddings, Transformer encoder layers, and the output for survival prediction and interaction analysis.

**Suggested diagram elements:**
- Input blocks: Mutation, Methylation, CNV
- Embedding layers for each omics type
- Positional encoding
- Two stacked Transformer encoder layers (8 attention heads each)
- Output: Survival prediction, SHAP/attention interpretability

**To create:**
- Use PowerPoint, draw.io, or Python (matplotlib, graphviz) to generate a clean schematic.
- Save as PDF/PNG and include as `figures/model_architecture.png` in the manuscript.

**Caption suggestion:**
"Schematic of the multi-modal Transformer architecture integrating mutation, methylation, and copy number features for survival prediction and interaction analysis in glioblastoma."
