# Figure 2 workflow

Figure 2 evaluates methylation haplotype blocks (MHBs), their methylome-segment
context, promoter expression, and overlap with DMR classes.

Suggested order:

1. `MethylSeekR_segments.R` and `get_HMR.sh`: generate PMD, UMR, LMR, and HMR segment sets.
2. `run_stat_merged_promoters.sh`: calculate promoter-level methylation statistics from pooled mHap files.
3. `promoter_MM_MHB_expression.R`: integrate promoter methylation, MHB status, and TCGA expression.
4. `MHB_barplot.R`, `MHB_segment_distribution.R`, `promoter_MM_MHB_boxplot.R`, and `MHB_DMR_overlap.R`: generate panel-level summaries.
5. `figure2_style_revision.R`: assemble the final four-panel figure.

MHB calls generated with mHapSuite MHBDiscovery are treated as upstream inputs.

