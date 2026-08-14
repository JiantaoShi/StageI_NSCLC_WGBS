#!/usr/bin/env Rscript
# =============================================================================
# Figure 2E: stacked barplot of MHB x metilene-DMR overlap composition per cancer.
# For each cancer: count MHB–region overlap PAIRS by the region's type
# (Hyper / Hypo / NC), then show as proportions. Faithful to reference
# figure_E_New/1_plot.R (findOverlaps(mhb, dmr) -> table of DMR$type).
#   DMR : Data/DMR/{tag}_T_N_de_novo_DMR.bed  (metilene; col 11 = type)
#   MHB : Data/MHB/{tag}.txt                  (3-col BED)
# Env : r46
# =============================================================================
suppressMessages({library(GenomicRanges); library(ggplot2)})

DATA <- path.expand("~/LungCancer/Data")
FIG  <- path.expand("~/LungCancer/Analysis/out_figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
tags <- c("LUAD", "LUSC")

read_dmr <- function(tag) {
  d <- read.table(file.path(DATA, "DMR", paste0(tag, "_T_N_de_novo_DMR.bed")), sep = "\t")
  GRanges(d[[1]], IRanges(d[[2]], d[[3]]), type = d[[11]])
}
read_mhb <- function(tag) {
  m <- read.table(file.path(DATA, "MHB", paste0(tag, ".txt")), sep = "\t")
  GRanges(m[[1]], IRanges(m[[2]], m[[3]]))
}
count_overlap <- function(tag) {
  hits <- suppressWarnings(findOverlaps(read_mhb(tag), read_dmr(tag)))
  tab  <- as.data.frame(table(type = read_dmr(tag)$type[subjectHits(hits)]))
  tab$group <- tag
  tab
}

df <- do.call(rbind, lapply(tags, count_overlap))
colnames(df) <- c("type", "count", "group")
df$type <- factor(df$type, levels = c("Hyper", "Hypo", "NC"))
df$prop <- ave(df$count, df$group, FUN = function(x) x / sum(x))
cat("=== MHB x DMR-type overlap pairs ===\n"); print(df)

COL <- c(Hyper = "#E64B35", Hypo = "#3C5488", NC = "grey75")
p <- ggplot(df, aes(x = group, y = prop, fill = type)) +
  geom_col(width = 0.65) +
  scale_fill_manual(values = COL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Proportion", fill = NULL, title = "MHB overlap with DMR") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5, size = 13))

ggsave(file.path(FIG, "MHB_DMR_overlap_barplot.pdf"), p, width = 4, height = 4)
ggsave(file.path(FIG, "MHB_DMR_overlap_barplot.png"), p, width = 4, height = 4, dpi = 150)
cat("\nSaved MHB_DMR_overlap_barplot.{pdf,png} to", FIG, "\n")
