# Figure 4 workflow

Figure 4 is restricted to LUSC promoters with no detectable change in mean
methylation. It tests whether promoter PDR change and MHB status are associated
with differential expression.

Suggested order:

1. `pdr_step1_great_LUSC.R`: remove genes assigned a WGBS or stage I array DMR and define TSS +/- 1 kb promoters.
2. `pdr_step2_stat_LUSC.sh`: calculate promoter MM, MCR, PDR, and CHALM with mHapSuite.
3. `pdr_step3_fisher_LUSC.R`: integrate promoter PDR with stage I expression classes.
4. `pdr_step4_dmm_filter.R` and `pdr_step4b_relax.R`: enforce the absolute mean-methylation-change threshold of 0.02 across TSS +/- 10 kb.
5. `pdr_metaprofile_strict.R`: generate the mean-methylation profile for panel A.
6. `mhb_expr_fisher.R`: test tumour MHB overlap against expression classes for panel C.
7. `figure4_lusc_composite.R`: assemble panels A-C.

The LUAD companion analysis is supplemental and is intentionally excluded.

