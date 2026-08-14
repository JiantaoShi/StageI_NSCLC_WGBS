#!/usr/bin/env Rscript
# =============================================================================
# GSE207422 scRNA (post-treatment, responders vs non-responders): the HypoUp
# permutation test of 24c, shown per cell type instead of as a table.
#
#   box    the null -- median activity z of NPERM random protein sets of the same
#          size (22), drawn without replacement from the same 1,170-protein
#          SecAct panel, exactly as 24c does
#   point  the observed HypoUp median
#   P      two-sided empirical p relative to the NULL'S OWN location (24c's
#          formula), which matters here because the nulls are not centred on 0
#
# Only 6 of the 10 annotated cell types appear: 26b drops Epithelium and
# Fibroblast/Endothelium as non-immune by design, and Plasma cell / pDC fail its
# ">= 3 patients per response group with >= 20 cells" testability filter.
#
# The recomputed p is checked against the published differential_activity.tsv
# and printed next to it; the figure labels the published values so the figure
# and the table can never drift apart.
# Env r46 (cairo_pdf: the default pdf device cannot encode the minus glyph).
# =============================================================================
suppressMessages({ library(data.table); library(ggplot2) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
SC  <- file.path(SCA, "ici_response", "gse207422_sc")
NPERM <- 2000
SET   <- "HypoUp"
COL_OBS <- "#B2182B"                                # HypoUp, as everywhere else

act <- as.matrix(read.delim(file.path(SC, "protein_activity_bycelltype.tsv"),
                            row.names = 1, check.names = FALSE))
colnames(act) <- sub("\\|RvsNR$", "", colnames(act))

di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
             stringsAsFactors = FALSE)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE")
di$is_secreted      <- di$is_secreted %in% c(TRUE, "TRUE")
genes <- intersect(unique(di$gene[di$grp == "Hypo->Up" & di$double_intrinsic & di$is_secreted]),
                   rownames(act))
cat(sprintf("panel: %d proteins x %d cell types | %s set: %d proteins\n",
            nrow(act), ncol(act), SET, length(genes)))

pub <- as.data.table(read.delim(file.path(SC, "differential_activity.tsv")))[set == SET]

set.seed(0)
res <- rbindlist(lapply(colnames(act), function(ct) {
  z <- act[, ct]; z <- z[is.finite(z)]
  obs  <- median(z[genes])
  null <- replicate(NPERM, median(sample(z, length(genes))))
  # two-sided empirical p against the null's own location (24c's formula)
  p_hi <- (1 + sum(null >= obs)) / (1 + NPERM)
  p_lo <- (1 + sum(null <= obs)) / (1 + NPERM)
  data.table(cell_type = ct, obs = obs, null = list(null),
             emp_p_recomputed = min(1, 2 * min(p_hi, p_lo)),
             emp_p = pub[cell_type == ct]$emp_p, fdr = pub[cell_type == ct]$fdr)
}))
setorder(res, obs)
cat("\nobserved vs published (emp_p recomputed here with NPERM =", NPERM, "):\n")
print(res[, .(cell_type, obs = round(obs, 2), emp_p_recomputed = signif(emp_p_recomputed, 3),
              emp_p_published = signif(emp_p, 3), fdr = signif(fdr, 3))], row.names = FALSE)

LV <- res$cell_type
nulls <- res[, .(cell_type = rep(cell_type, each = NPERM), z = unlist(null))]
nulls[, cell_type := factor(cell_type, levels = LV)]
res[, cell_type := factor(cell_type, levels = LV)]
res[, lab := sprintf("P = %s", ifelse(emp_p < 1e-3, "< 0.001", sprintf("%.3f", emp_p)))]
res[, lab2 := sprintf("FDR %.2f", fdr)]

ytop <- max(nulls$z, res$obs)
yrng <- diff(range(c(nulls$z, res$obs)))

p <- ggplot(nulls, aes(cell_type, z)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60", linewidth = .4) +
  geom_boxplot(width = .55, outlier.shape = NA, fill = "grey88", colour = "grey40",
               linewidth = .35) +
  geom_point(data = res, aes(cell_type, obs), shape = 23, size = 2.6,
             fill = COL_OBS, colour = "grey20", stroke = .4) +
  geom_text(data = res, aes(cell_type, ytop + yrng * .10, label = lab), size = 2.9,
            colour = "grey15") +
  geom_text(data = res, aes(cell_type, ytop + yrng * .035, label = lab2), size = 2.5,
            colour = "grey45") +
  scale_y_continuous(expand = expansion(mult = c(.05, .14))) +
  labs(x = NULL, y = "median SecAct activity z of a 22-protein set",
       title = sprintf("GSE207422 scRNA, post-treatment responders vs non-responders: %s", SET),
       subtitle = sprintf(paste("box = %s random size-matched protein sets drawn from the same 1,170-protein panel;",
                                "red diamond = observed %s\ntwo-sided empirical P against the null's own location;",
                                "FDR across all 24 tests of the dataset (4 sets x 6 cell types)"),
                          format(NPERM, big.mark = ","), SET)) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = .3),
        panel.border = element_rect(colour = "grey75", fill = NA, linewidth = .4),
        axis.text = element_text(size = 8.5, colour = "grey35"),
        axis.title = element_text(size = 9, colour = "grey25"),
        plot.title = element_text(size = 10, colour = "grey15"),
        plot.subtitle = element_text(size = 7.5, colour = "grey40", lineheight = 1.25))

f <- file.path(FIG, "GSE207422_sc_HypoUp_null_boxplot.pdf")
ggsave(f, p, width = 7.2, height = 4.0, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", f), p, width = 7.2, height = 4.0, dpi = 300)
cat("\nsaved", f, "\n")

fwrite(res[, .(cell_type, n_proteins = length(genes), observed_median_z = round(obs, 4),
               null_median = round(sapply(null, median), 4),
               null_q025 = round(sapply(null, quantile, .025), 4),
               null_q975 = round(sapply(null, quantile, .975), 4),
               emp_p, fdr)],
       file.path(ANA, "GSE207422_sc_HypoUp_null_summary.tsv"), sep = "\t")
