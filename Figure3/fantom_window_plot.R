#!/usr/bin/env Rscript
# Enrichment fold (HyperUp vs bg, #FANTOM enhancers) decays with distal-window
# distance: strongest at 2-10kb, gone by >50kb. LUAD & LUSC. Env r46
suppressMessages({ library(ggplot2) })
ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
d <- read.table(file.path(ANA, "stageI_FANTOM_window_scan.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
lev <- c("up 2-10kb","both 2-10kb","both 2-50kb","both 2-100kb","both 10-100kb")
d$scheme <- factor(d$scheme, levels = lev)
d$sig <- ifelse(d$wilcox_vs_bg < 0.05, "P<0.05", "n.s.")

p <- ggplot(d, aes(scheme, fold_vs_bg, color = cancer, group = cancer)) +
  geom_hline(yintercept = 1, linetype = 2, color = "grey55") +
  geom_line(linewidth = 0.6) +
  geom_point(aes(shape = sig), size = 3) +
  geom_text(aes(label = sprintf("%.2f", fold_vs_bg)), vjust = -1.1, size = 2.6, show.legend = FALSE) +
  scale_shape_manual(values = c("P<0.05" = 16, "n.s." = 1), name = NULL) +
  scale_color_manual(values = c(LUAD = "#E41A1C", LUSC = "#377EB8"), name = NULL) +
  scale_y_continuous(limits = c(0.8, 2.15)) +
  labs(x = "distal window (relative to TSS)", y = "fold enrichment vs background (mean #enhancers)",
       title = "Hyper+Up escaper-gene enhancer enrichment is PROXIMAL (2-10kb), decays with distance",
       subtitle = "FANTOM5 enhancers; HyperUp vs unchanged-gene background; filled = Wilcoxon P<0.05") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        plot.title = element_text(size = 10.5), plot.subtitle = element_text(size = 8.5),
        axis.text.x = element_text(size = 9))
ggsave(file.path(FIG, "StageI_HyperUp_FANTOM_windowscan.pdf"), p, width = 8.5, height = 4.3)
ggsave(file.path(FIG, "StageI_HyperUp_FANTOM_windowscan.png"), p, width = 8.5, height = 4.3, dpi = 150)
cat("saved StageI_HyperUp_FANTOM_windowscan.*\n")
