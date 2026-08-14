# Figure 1 workflow

Figure 1 summarizes WGBS DMR counts, genomic annotations, and the behavior of
stage I DMRs across TCGA disease stages.

Suggested order:

1. `stage_DMR_wilcox_LUAD.R` and `stage_DMR_wilcox_LUSC.R`: project WGBS DMRs onto TCGA 450K data and test six stage contrasts.
2. `DMR_number_Bar.R`: summarize hypermethylated and hypomethylated DMR counts.
3. `DMR_annotation_Bar.R`: summarize DMR genomic annotations.
4. `Stage_dynamics_barplot.R`: plot the six-contrast stage patterns.
5. `figure1_style_revision.R`: assemble the final three-panel figure.

Directional DMR calls and ChIPseeker annotations are treated as upstream inputs.

