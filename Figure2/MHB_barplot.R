#!/usr/bin/env Rscript
# =============================================================================
# Figure 2A: number of Methylation Haplotype Blocks (MHBs) per sample type.
# Faithful to the reference Figure_A.R (base-R barplot), reading the HPC MHB
# BED files (Data/MHB/{LUAD,LUSC,normal}.txt, one MHB per line) and writing to
# Analysis/out_figures/.
# Env: r46 (base R only)
# =============================================================================

MHB <- path.expand("~/LungCancer/Data/MHB")
FIG <- path.expand("~/LungCancer/Analysis/out_figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

luad   <- read.table(file.path(MHB, "LUAD.txt"),   header = FALSE)
lusc   <- read.table(file.path(MHB, "LUSC.txt"),   header = FALSE)
normal <- read.table(file.path(MHB, "normal.txt"), header = FALSE)

# count = number of MHBs (rows) per sample type
counts <- c(LUAD = nrow(luad), LUSC = nrow(lusc), Normal = nrow(normal))
cat("MHB counts:\n"); print(counts)

draw <- function() {
  par(bty = "l", cex.main = 1.8, cex.lab = 1.5, cex.axis = 1.3, mar = c(5, 6, 4, 2))
  bp <- barplot(counts, col = c("red", "blue", "green"), main = "",
                ylab = "Count", xlab = "Sample Type",
                ylim = c(0, max(counts) * 1.3), border = "black", axes = TRUE)
  abline(h = 0)
  text(x = bp, y = counts, label = counts, pos = 3, cex = 1.2)
}

pdf(file.path(FIG, "MHB_barplot.pdf"), width = 4.5, height = 5); draw(); invisible(dev.off())
png(file.path(FIG, "MHB_barplot.png"), width = 4.5, height = 5, units = "in", res = 150); draw(); invisible(dev.off())
cat("Saved MHB_barplot.{pdf,png} to", FIG, "\n")
