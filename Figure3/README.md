# Figure 3 workflow

Figure 3 connects stage I promoter methylation and differential expression with
proximal distal enhancer enrichment.

Suggested order:

1. `stageI_denovo_DMR_LUAD.R` and `stageI_denovo_DMR_LUSC.R`: call stage I array DMRs.
2. `stageI_DEG_LUAD.R` and `stageI_DEG_LUSC.R`: call stage I differential expression.
3. `stageI_promoter_DMR_DEG_LUAD.R` and `stageI_promoter_DMR_DEG_LUSC.R`: classify genes by promoter methylation and expression.
4. `stageI_forest_bubble.R`: calculate and plot promoter-class enrichment tests for panel A.
5. `fantom_distal_enrich.R` and `fantom_boxplot.R`: quantify FANTOM5 enhancer enrichment for panel B.
6. `fantom_windows_scan.R` and `fantom_window_plot.R`: repeat the analysis over increasing TSS windows for panel C.
7. `enh_persample_hg19.R` and `enh_summary_fig.R`: perform the per-sample SEdb super-enhancer and typical-enhancer analysis for panel D.
8. `figure3_composite.R`: assemble the final four-panel figure.

