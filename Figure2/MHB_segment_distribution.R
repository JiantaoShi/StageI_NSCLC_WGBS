#!/usr/bin/env Rscript
# =============================================================================
# Figure 2B plot: genomic distribution of MHBs over the four methylation
# segment classes (HMR / PMD / LMR / UMR), per sample.
#
# For each sample: count the DISTINCT MHBs overlapping each class, then express
# each count as a share of the four counts summed (an MHB spanning a class
# boundary counts in both, as in the reference 3_plot.R). Stacked bars, no grid.
#
# Input : Data/MHB/{tag}.txt , Data/Segments/{tag}_{PMDs,HMRs,LMRs,UMRs}.bed
# Output: Analysis/out_figures/MHB_Overlap_LUAD_LUSC_normal.{pdf,png}
# Env   : r46
# =============================================================================
suppressMessages({library(GenomicRanges); library(ggplot2)})

DATA <- path.expand("~/LungCancer/Data")
FIG  <- path.expand("~/LungCancer/Analysis/out_figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

tags    <- c("LUAD", "LUSC", "normal")
classes <- c("PMD", "HMR", "LMR", "UMR")

read_bed <- function(f) {
  d <- read.table(f, sep = "\t", stringsAsFactors = FALSE)
  GRanges(d[[1]], IRanges(d[[2]], d[[3]]))
}

# distinct MHBs overlapping each segment class, per sample (rows = class, cols = sample)
counts <- sapply(tags, function(tag) {
  mhb <- read_bed(file.path(DATA, "MHB", paste0(tag, ".txt")))
  sapply(classes, function(cl) {
    seg <- read_bed(file.path(DATA, "Segments", sprintf("%s_%ss.bed", tag, cl)))
    length(unique(subjectHits(suppressWarnings(findOverlaps(seg, mhb, ignore.strand = TRUE)))))
  })
})
cat("=== distinct MHBs overlapping each class ===\n"); print(counts)
cat("=== total MHBs per sample ===\n")
print(sapply(tags, function(t) nrow(read.table(file.path(DATA, "MHB", paste0(t, ".txt"))))))

pct <- prop.table(counts, 2) * 100          # each sample's column sums to 100
cat("=== percent ===\n"); print(round(pct, 2))

d <- data.frame(sample = rep(tags, each = length(classes)),
                class  = factor(rep(classes, times = length(tags)),
                                levels = c("HMR", "PMD", "LMR", "UMR")),
                pct    = as.vector(pct))

p <- ggplot(d, aes(x = sample, y = pct, fill = class)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  scale_fill_brewer(palette = "Set1") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  ggtitle("Genomic distribution of MHBs") +
  labs(x = NULL, y = "Percent (%)") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),        # no grid lines
        axis.text.x = element_text(angle = 0, vjust = 0.5)) +
  guides(fill = guide_legend(title = NULL))

ggsave(file.path(FIG, "MHB_Overlap_LUAD_LUSC_normal.pdf"), p, width = 5, height = 5)
ggsave(file.path(FIG, "MHB_Overlap_LUAD_LUSC_normal.png"), p, width = 5, height = 5, dpi = 150)
cat("\nSaved MHB_Overlap_LUAD_LUSC_normal.{pdf,png} to", FIG, "\n")
