#!/usr/bin/env Rscript
# =============================================================================
# FANTOM5 distal enhancers, Hyper-promoter genes: BOXPLOT re-draw of fantom_plot.R
# -----------------------------------------------------------------------------
# Same data and same metric as the barplot (StageI_HyperUp_FANTOM_distal.pdf):
# per-gene number of FANTOM5 enhancers in the 2-10 kb flanks, both sides.
#
# Box = median / IQR / 1.5*IQR whiskers of n_enh per gene. n_enh is a small
# zero-inflated count (medians 0-1), so the boxes alone are nearly flat: the
# black diamond + bar overlays the MEAN with its 95% CI, which is where the
# group difference actually sits (and is what the barplot showed).
# Jittered points are drawn for the three Hyper groups only (bg has ~10k genes).
#
# P-values: one-sided Wilcoxon rank-sum ("greater"), i.e. the same test as
# wilcox_p_gt in {CANCER}_FANTOM_distal_enrich.tsv; recomputed here from the
# per-gene table so the brackets are self-consistent. Env r46.
# =============================================================================
suppressMessages({ library(ggplot2) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
lab <- c(HyperUp = "Hyper+Up", HyperDn = "Hyper+Dn", HyperNC = "Hyper+NC", bgNC = "bg (NC)")
LEV <- unname(lab)
COL <- c("Hyper+Up" = "#E41A1C", "Hyper+Dn" = "#377EB8", "Hyper+NC" = "#984EA3", "bg (NC)" = "grey65")

# comparisons to bracket (x = greater side, y = other side), bottom-to-top
CMP <- list(c("HyperUp", "bgNC"), c("HyperDn", "bgNC"), c("HyperUp", "HyperDn"))

YTOP <- 8.2                      # first bracket height ; boxes/whiskers reach ~5
YSTEP <- 1.15
YMAX  <- YTOP + YSTEP * length(CMP) + 0.6

pts <- list(); mn <- list(); brk <- list()
for (cc in c("LUAD", "LUSC")) {
  g <- read.table(file.path(ANA, paste0("stageI_integration_", cc),
                            paste0(cc, "_FANTOM_distal_pergene.tsv")),
                  header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  grp <- list(HyperUp = g$methyl == "Hyper" & g$expr == "Up",
              HyperDn = g$methyl == "Hyper" & g$expr == "Dn",
              HyperNC = g$methyl == "Hyper" & g$expr == "NC",
              bgNC    = g$expr == "NC")
  v <- lapply(grp, function(k) g$n_enh[k])

  pts[[cc]] <- do.call(rbind, lapply(names(v), function(nm)
    data.frame(cancer = cc, group = lab[nm], n_enh = v[[nm]], stringsAsFactors = FALSE)))

  mn[[cc]] <- do.call(rbind, lapply(names(v), function(nm) {
    x <- v[[nm]]; m <- mean(x); se <- sd(x) / sqrt(length(x))
    data.frame(cancer = cc, group = lab[nm], mean = m,
               lo = m - 1.96 * se, hi = m + 1.96 * se, n = length(x), stringsAsFactors = FALSE) }))

  brk[[cc]] <- do.call(rbind, lapply(seq_along(CMP), function(i) {
    a <- CMP[[i]][1]; b <- CMP[[i]][2]
    p <- wilcox.test(v[[a]], v[[b]], alternative = "greater")$p.value
    data.frame(cancer = cc, x = match(lab[a], LEV), xend = match(lab[b], LEV),
               y = YTOP + (i - 1) * YSTEP,
               txt = sprintf("P = %s", format(signif(p, 2), scientific = TRUE)),
               stringsAsFactors = FALSE) }))
}
pts <- do.call(rbind, pts); mnd <- do.call(rbind, mn); brd <- do.call(rbind, brk)
pts$group <- factor(pts$group, levels = LEV); mnd$group <- factor(mnd$group, levels = LEV)
brd$xmid <- (brd$x + brd$xend) / 2
tick <- 0.22                                        # bracket end-tick length

jit <- pts[pts$group != "bg (NC)", ]                # points only for the small groups

p <- ggplot(pts, aes(group, n_enh)) +
  geom_boxplot(aes(fill = group), width = 0.6, outlier.shape = NA,
               linewidth = 0.35, colour = "grey25", alpha = 0.75) +
  geom_jitter(data = jit, aes(colour = group), width = 0.17, height = 0.16,
              size = 0.5, alpha = 0.32, show.legend = FALSE) +
  geom_errorbar(data = mnd, aes(y = mean, ymin = lo, ymax = hi), width = 0.16, linewidth = 0.45) +
  geom_point(data = mnd, aes(y = mean), shape = 23, size = 2.1, fill = "white", stroke = 0.5) +
  geom_text(data = mnd, aes(y = -0.75, label = sprintf("%.2f\n(n=%d)", mean, n)),
            size = 2.4, lineheight = 0.85, colour = "grey25") +
  # p-value brackets
  geom_segment(data = brd, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.35, inherit.aes = FALSE) +
  geom_segment(data = brd, aes(x = x, xend = x, y = y, yend = y - tick), linewidth = 0.35, inherit.aes = FALSE) +
  geom_segment(data = brd, aes(x = xend, xend = xend, y = y, yend = y - tick), linewidth = 0.35, inherit.aes = FALSE) +
  geom_text(data = brd, aes(x = xmid, y = y + 0.12, label = txt), size = 2.5, vjust = 0, inherit.aes = FALSE) +
  facet_wrap(~ cancer) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_colour_manual(values = COL, guide = "none") +
  scale_y_continuous(breaks = seq(0, 8, 2)) +
  coord_cartesian(ylim = c(-1.1, YMAX)) +            # a few outliers > 8 are off-view
  labs(x = NULL, y = "#FANTOM5 enhancers per gene (both flanks 2-10 kb)",
       title = "Hyper-promoter UP genes carry distal enhancers (FANTOM5, both flanks 2-10 kb)",
       subtitle = "box = median/IQR; diamond = mean ± 95% CI; P = one-sided Wilcoxon rank-sum") +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(size = 10.5), plot.subtitle = element_text(size = 8),
        axis.text.x = element_text(size = 9))

ggsave(file.path(FIG, "StageI_HyperUp_FANTOM_distal_boxplot.pdf"), p, width = 9, height = 4.8)
ggsave(file.path(FIG, "StageI_HyperUp_FANTOM_distal_boxplot.png"), p, width = 9, height = 4.8, dpi = 150)

cat("=== group means (same numbers as the barplot) ===\n"); print(mnd, row.names = FALSE)
cat("\n=== bracket p-values (one-sided Wilcoxon, 'greater') ===\n")
print(brd[, c("cancer", "x", "xend", "txt")], row.names = FALSE)
cat("\nSaved boxplot to", FIG, "\n")
