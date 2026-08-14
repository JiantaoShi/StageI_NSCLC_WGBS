# Figure 5 workflow

Figure 5 defines methylation-associated secreted-protein sets and tests their
activity across single-cell and spatial microenvironment data.

Workflow blocks:

1. `fourgroup_secreted.R` and `fourgroup_secreted_lollipop.R`: secreted-protein enrichment across promoter methylation and expression classes.
2. `01_prep_luca_reference.py`, `02_bayesprism_deconv.R`, `run_bayesprism_both.sh`, and `04b_intrinsic_direction.R`: estimate tumour-cell-intrinsic expression changes.
3. `05a_epidish_celldmc.R`, `run_celldmc_both.sh`, `05b_dmr_methyl_intrinsic.R`, and `06_double_intrinsic.R`: estimate epithelial methylation effects and define double-intrinsic gene sets.
4. `07a_luca_pseudobulk_bysample.py`, `07b_secact_deseq2_bycelltype.R`, and `08b_specificity_split.R`: infer secreted-protein activity across microenvironment cell types.
5. `32a_umap_export.py`, `32b_celltype_umap_boxplot.R`, `32c_setactivity_summary_boxplot.R`, and `32d_hypoup_gene_boxplot.R`: generate panels B-D.
6. `09b_spatial_gradient_optionB.R`, `10_spatial_gradient_all.R`, and `11_spatial_figures.R`: calculate the tumour-distance gradient and sham controls for panel E.
7. `figure5_composite.R`: assemble the final five-panel figure.

