#!/usr/bin/env Rscript
# =============================================================================
# Figure 2D (manuscript style): Stage-I expression by promoter MM group x MHB.
# Outline boxplots per cancer (red = With MHB, blue = Without MHB), Wilcoxon
# With-vs-Without p above each group. The HIGH group is DROPPED (High x With-MHB
# has n=1/cancer, no box). Data = our GREATv4 ±500 / mHapSuite pipeline, mean
# log2 expression over Stage I primary tumours.
# Output: Analysis/out_figures/Promoter_MM_MHB_StageI_boxplot.{pdf,png}
# Env   : r46
# =============================================================================
suppressMessages({library(GenomicRanges); library(ggplot2); library(patchwork)})

DATA <- path.expand("~/LungCancer/Data")
STAT <- path.expand("~/LungCancer/Analysis/stat_promoters_merged")
FIG  <- path.expand("~/LungCancer/Analysis/out_figures")
PROM <- path.expand("~/Mscore/Normal_17_Tissues/GREATv4.promoters.hg19.bed")
tags <- c("LUAD", "LUSC")

bed <- read.table(PROM, sep = "\t",
                  col.names = c("chr", "start", "end", "symbol"), stringsAsFactors = FALSE)

# ---- expression: mean log2 over Stage I primary tumours -------------------
load(file.path(DATA, "Firehose_Expression.RData"))
load(file.path(DATA, "Firehose_SampleSheet.RData"))
clin_of <- lapply(tags, function(tg) {
  e <- new.env(); load(file.path(DATA, paste0("TCGA_", tg, ".RData")), envir = e); get("clin", e)
})
names(clin_of) <- tags

mean_log2_stageI <- function(tag) {
  e  <- Firehose_Expression[[tag]]; ss <- Firehose_SampleSheet[[tag]]
  e  <- e[, !colnames(e) %in% rownames(ss)[ss$TypeNM == "Solid Tissue Normal"], drop = FALSE]
  pid  <- unique(clin_of[[tag]]$PID[clin_of[[tag]]$stage3 == "StageI"])
  keep <- substr(colnames(e), 1, 12) %in% pid & substr(colnames(e), 14, 15) == "01"
  rowMeans(e[, keep, drop = FALSE], na.rm = TRUE)          # matrix is already log2
}

build <- function(tag) {
  st <- read.table(file.path(STAT, paste0(tag, ".tsv")), header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, na.strings = c("NA", "NaN"))
  stopifnot(nrow(st) == nrow(bed), all(st$start == bed$start + 1L))
  d <- data.frame(symbol = bed$symbol, chr = bed$chr, start = bed$start, end = bed$end,
                  MM = st$MM, stringsAsFactors = FALSE)
  d <- d[!is.na(d$MM), ]
  d$MMgroup <- ifelse(d$MM < 0.2, "Low", ifelse(d$MM <= 0.8, "Intermediate", "High"))
  mhb <- read.table(file.path(DATA, "MHB", paste0(tag, ".txt")), sep = "\t")
  hit <- countOverlaps(GRanges(d$chr, IRanges(d$start, d$end)),
                       GRanges(mhb[[1]], IRanges(mhb[[2]], mhb[[3]])), ignore.strand = TRUE)
  d$MHB <- ifelse(hit > 0, "With MHB", "Without MHB")
  expr <- mean_log2_stageI(tag)
  d$expr <- expr[match(d$symbol, names(expr))]
  d <- d[!is.na(d$expr), ]; d$cancer <- tag
  d
}
dat <- do.call(rbind, lapply(tags, build))

# ---- drop High; order Intermediate then Low ------------------------------
dat <- dat[dat$MMgroup %in% c("Intermediate", "Low"), ]
dat$MMgroup <- factor(dat$MMgroup, levels = c("Intermediate", "Low"))
dat$MHB     <- factor(dat$MHB, levels = c("With MHB", "Without MHB"))

COL   <- c("With MHB" = "#E64B35", "Without MHB" = "#3C5488")
XLAB  <- c(Intermediate = "Intermediate\n([0.2, 0.8])", Low = "Low\n(< 0.2)")
ymax  <- max(dat$expr); br_y <- ymax + 0.5; lab_y <- ymax + 1.15; ytop <- ymax + 2

# ---- Wilcoxon With vs Without per cancer x group + plotmath label ---------
fmt <- function(p) {
  if (p < 2.2e-16) return("p < 2 %*% 10^-16")
  if (p >= 0.001)  return(paste0("p == ", signif(p, 2)))
  e <- floor(log10(p)); paste0("p == ", signif(p / 10^e, 1), " %*% 10^", e)
}
pvals <- do.call(rbind, lapply(tags, function(tg) {
  s <- dat[dat$cancer == tg, ]
  do.call(rbind, lapply(levels(s$MMgroup), function(g) {
    v1 <- s$expr[s$MMgroup == g & s$MHB == "With MHB"]
    v2 <- s$expr[s$MMgroup == g & s$MHB == "Without MHB"]
    p  <- suppressWarnings(wilcox.test(v1, v2)$p.value)
    data.frame(cancer = tg, x = match(g, levels(s$MMgroup)), p = p, lab = fmt(p),
               stringsAsFactors = FALSE)
  }))
}))
cat("=== Wilcoxon With vs Without ===\n"); print(pvals[, c("cancer", "x", "p")])

# ---- one styled panel per cancer -----------------------------------------
DG <- 0.18
panel <- function(tg) {
  s <- dat[dat$cancer == tg, ]; pv <- pvals[pvals$cancer == tg, ]
  ggplot(s, aes(MMgroup, expr, colour = MHB)) +
    geom_boxplot(fill = NA, width = 0.6, linewidth = 0.5,
                 outlier.shape = 1, outlier.size = 0.9, outlier.alpha = 0.7,
                 position = position_dodge(width = 0.7)) +
    geom_segment(data = pv, aes(x = x - DG, xend = x + DG, y = br_y, yend = br_y),
                 inherit.aes = FALSE, linewidth = 0.4) +
    geom_text(data = pv, aes(x = x, y = lab_y, label = lab), inherit.aes = FALSE,
              parse = TRUE, size = 3.1) +
    scale_colour_manual(values = COL) +
    scale_x_discrete(labels = XLAB) +
    scale_y_continuous(limits = c(0, ytop), breaks = seq(0, 16, 4),
                       expand = expansion(mult = c(0.02, 0))) +
    labs(title = tg, x = "Promoter methylation", y = "Expression", colour = NULL) +
    theme_classic(base_size = 13) +
    theme(plot.title   = element_text(hjust = 0.5, size = 15),
          axis.text    = element_text(colour = "black"),
          legend.position = "bottom")
}

fig <- panel("LUAD") + panel("LUSC") +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

ggsave(file.path(FIG, "Promoter_MM_MHB_StageI_boxplot.pdf"), fig, width = 8, height = 5)
ggsave(file.path(FIG, "Promoter_MM_MHB_StageI_boxplot.png"), fig, width = 8, height = 5, dpi = 150)
cat("\nSaved Promoter_MM_MHB_StageI_boxplot.{pdf,png} to", FIG, "\n")
