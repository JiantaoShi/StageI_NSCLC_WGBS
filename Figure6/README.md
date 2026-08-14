# Figure 6 workflow

Figure 6 evaluates methylation-defined secreted-protein activity in the
GSE207422 neoadjuvant pembrolizumab plus platinum chemotherapy cohort.

Suggested order:

1. `25a_gse207422_bulk_limma.R`, `24c_secact_differential.py`, and `24d_export_protein_activity.py`: generate pretreatment responder-versus-non-responder activity scores.
2. `27b_gseapy_activity_gse207422.py`: build the running enrichment curves used for panel A visualization.
3. `26a_gse207422_annotate.py`, `26b_gse207422_pseudobulk.py`, and `26c_gse207422_deseq2.R`: annotate and aggregate the post-treatment single-cell cohort.
4. `export_umap_gse207422.py`: export the cell coordinates for panel B.
5. `gse207422_sc_hypoup_null.R`: perform the cell-type-level size-matched permutation tests for panel C.
6. `gse207422_sc_hypoup_tcell_bar.R`: resolve the T-cell result by protein for panel D.
7. `28_fig6E_activity_scatter.R`: compare treatment-naive microenvironment and treated T-cell activity for panel E.
8. `figure6_composite.R`: assemble the final five-panel figure.

