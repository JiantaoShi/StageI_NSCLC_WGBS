#!/usr/bin/env Rscript
# =============================================================================
# GSE207422 scRNA, T cells, responders vs non-responders: the HypoUp set opened
# up to single proteins. One bar per protein (SecAct activity z), so it is
# visible whether the set-level shift is carried by the whole set or by a few
# proteins.
#
# The dashed horizontal line is the median of the 2,000 random size-matched
# protein sets used by the permutation test -- i.e. where a set of this size
# would sit in T cells by chance. It is read from the summary written by
# gse207422_sc_hypoup_null.R so the line and the boxplot figure cannot drift.
# Env r46 (cairo_pdf: the default pdf device cannot encode the minus glyph).
# =============================================================================
suppressMessages({ library(data.table); library(ggplot2) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
SC  <- file.path(SCA, "ici_response", "gse207422_sc")
CT  <- "T cell"
COL <- "#B2182B"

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

nul <- as.data.table(read.delim(file.path(ANA, "GSE207422_sc_HypoUp_null_summary.tsv")))[
  cell_type == CT]
d <- data.table(protein = genes, z = act[genes, CT])
setorder(d, z)                                         # lowest in responders first
d[, protein := factor(protein, levels = protein)]

cat(sprintf("%s: %d HypoUp proteins | observed median %.2f | random-set median %.2f | emp P %.3g\n",
            CT, nrow(d), nul$observed_median_z, nul$null_median, nul$emp_p))
cat(sprintf("proteins below the random-set median: %d/%d\n",
            sum(d$z < nul$null_median), nrow(d)))

rng <- range(c(d$z, nul$null_median))
pad <- diff(rng) * 0.06

p <- ggplot(d, aes(protein, z)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = .3) +
  geom_col(fill = COL, alpha = .85, width = .72) +
  geom_hline(yintercept = nul$null_median, linetype = 2, colour = "grey30", linewidth = .45) +
  # label goes on the right, where the bars are short and the space is free
  annotate("text", x = nrow(d) + .45, y = nul$null_median, hjust = 1, vjust = -0.6,
           size = 2.7, colour = "grey30",
           label = sprintf("random-set median  %.2f", nul$null_median)) +
  scale_y_continuous(limits = c(rng[1] - pad, rng[2] + pad),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "SecAct activity z (responders vs non-responders)",
       title = sprintf("GSE207422 scRNA, %ss: the HypoUp set protein by protein", CT),
       subtitle = sprintf(paste0("dashed = median of the 2,000 random size-matched protein sets used by the permutation test\n",
                                 "set median %.2f vs random-set median %.2f;  empirical P = %.3f, FDR = %.2f"),
                          nul$observed_median_z, nul$null_median, nul$emp_p, nul$fdr)) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = .3),
        panel.border = element_rect(colour = "grey75", fill = NA, linewidth = .4),
        axis.text.x = element_text(size = 8, colour = "grey25", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8.5, colour = "grey35"),
        axis.title = element_text(size = 9, colour = "grey25"),
        plot.title = element_text(size = 10, colour = "grey15"),
        plot.subtitle = element_text(size = 7.5, colour = "grey40", lineheight = 1.25))

f <- file.path(FIG, "GSE207422_sc_HypoUp_Tcell_barplot.pdf")
ggsave(f, p, width = 7.4, height = 4.0, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", f), p, width = 7.4, height = 4.0, dpi = 300)
cat("saved", f, "\n")

fwrite(d[, .(protein, activity_z = round(z, 4))],
       file.path(ANA, "GSE207422_sc_HypoUp_Tcell_pergene.tsv"), sep = "\t")
print(d[, .(protein, z = round(z, 2))], row.names = FALSE)
