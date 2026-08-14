#!/usr/bin/env Rscript
# 32c_setactivity_summary_boxplot.R
# Summary of the per-cell-type panel (32b): collapse each set to ONE value per
# microenvironment cell type (mean activity z over the set's secreted proteins),
# so each box holds 22 points -- one per cell type.
#   boxes  HyperUp / HypoUp / silenced
#   dashed line  the same summary for the background secretome
#   p values  paired Wilcoxon across the 22 cell types (the sets share the cell
#             types, so the comparison must be paired)
# Numbers come straight from the 08b activity matrix; nothing is recomputed. r46
suppressMessages({ library(data.table); library(ggplot2) })

SCA <- path.expand("~/LungCancer/singleCell/Analysis"); FIG <- file.path(SCA, "figures")
act <- as.matrix(read.csv(file.path(SCA, "secact_me", "me_secact_activity_matrix.csv"),
                          row.names = 1, check.names = FALSE))
di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  transform(read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
                       stringsAsFactors = FALSE), cancer = ca)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE")
di$is_secreted      <- di$is_secreted %in% c(TRUE, "TRUE")
pick <- function(g) intersect(unique(di$gene[di$grp %in% g & di$double_intrinsic & di$is_secreted]),
                              rownames(act))
sets <- list(HyperUp = pick("Hyper->Up"), HypoUp = pick("Hypo->Up"),
             silenced = pick(c("Hyper->Dn", "Hypo->Dn")))
sets$background <- setdiff(rownames(act), unlist(sets))

# one value per set per cell type
m <- sapply(sets, function(g) colMeans(act[g, , drop = FALSE], na.rm = TRUE))
d <- as.data.table(m, keep.rownames = "cell_type")
fwrite(d, file.path(SCA, "secact_me", "setactivity_percelltype_means.tsv"), sep = "\t")
SETS <- c("HyperUp", "HypoUp", "silenced")
long <- melt(d, id.vars = "cell_type", measure.vars = SETS, variable.name = "set", value.name = "z")
long[, set := factor(set, levels = SETS)]
bg_line <- mean(d$background)

cat(sprintf("cell types: %d | set sizes: %s\n", nrow(d),
            paste(sprintf("%s=%d", names(sets), lengths(sets)), collapse = " ")))
cat("\nmean over cell types (and n cell types above background):\n")
for (s in c(SETS, "background"))
  cat(sprintf("  %-10s mean %+.2f  median %+.2f  %d/%d > background\n", s, mean(d[[s]]), median(d[[s]]),
              sum(d[[s]] > d$background), nrow(d)))

# paired Wilcoxon across cell types
cmp <- list(c("HypoUp", "HyperUp"), c("HypoUp", "silenced"), c("HyperUp", "silenced"))
pv <- sapply(cmp, function(k) wilcox.test(d[[k[1]]], d[[k[2]]], paired = TRUE)$p.value)
vsbg <- sapply(SETS, function(s) wilcox.test(d[[s]], d$background, paired = TRUE)$p.value)
cat("\npaired Wilcoxon across cell types:\n")
for (i in seq_along(cmp)) cat(sprintf("  %s vs %s : p=%.3g\n", cmp[[i]][1], cmp[[i]][2], pv[i]))
cat("  vs background:", paste(sprintf("%s p=%.3g", SETS, vsbg), collapse = " | "), "\n")

star <- function(p) ifelse(p < 1e-3, "***", ifelse(p < 1e-2, "**", ifelse(p < .05, "*", "ns")))
rng <- range(long$z); step <- diff(rng) * 0.11
br <- data.table(x = sapply(cmp, function(k) match(k[1], SETS)),
                 xend = sapply(cmp, function(k) match(k[2], SETS)),
                 y = max(rng) + step * seq_along(cmp),
                 lab = sprintf("%s  p = %.2g", star(pv), pv))
br[, xmid := (x + xend) / 2]
tick <- step * 0.18
COL <- c(HyperUp = "#F4A582", HypoUp = "#B2182B", silenced = "#4393C3")

p <- ggplot(long, aes(set, z, fill = set)) +
  geom_hline(yintercept = bg_line, linetype = 2, colour = "grey40") +
  geom_boxplot(width = .55, outlier.shape = NA, alpha = .55, linewidth = .35) +
  geom_jitter(width = .13, size = 1.5, alpha = .8) +
  geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = .35) +
  geom_segment(data = br, aes(x = x, xend = x, y = y, yend = y - tick), inherit.aes = FALSE, linewidth = .35) +
  geom_segment(data = br, aes(x = xend, xend = xend, y = y, yend = y - tick), inherit.aes = FALSE, linewidth = .35) +
  geom_text(data = br, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.35, size = 2.9) +
  scale_fill_manual(values = COL, guide = "none") +
  labs(x = NULL, y = "mean SecAct activity z (one point = one cell type)",
       title = "Secreted-protein activity across\n22 microenvironment cell types",
       subtitle = sprintf("one point = one cell type; dashed line = background\nsecretome (%.2f); paired Wilcoxon across cell types", bg_line)) +
  coord_cartesian(ylim = c(rng[1] - step * .4, max(br$y) + step * .9)) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(size = 10.5), plot.subtitle = element_text(size = 7.5))

ggsave(file.path(FIG, "MEcelltype_setactivity_summary_boxplot.pdf"), p, width = 5.6, height = 5.0)
ggsave(file.path(FIG, "MEcelltype_setactivity_summary_boxplot.png"), p, width = 5.6, height = 5.0, dpi = 150)
cat("\nsaved to", FIG, "\n")
