#!/usr/bin/env Rscript
# =============================================================================
# Figure 2D: Stage I expression distribution of genes grouped by promoter
# methylation (MM, from the MERGED per-cancer mHap) and MHB overlap.
#
#   promoter    = GREATv4 TSS +/- 500 bp  (Mscore/Normal_17_Tissues/GREATv4.promoters.hg19.bed,
#                 the same promoter file as the single-sample stat, for consistency)
#   MM groups   = Low (<0.2) | Intermediate ([0.2,0.8]) | High (>0.8)
#   MHB split   = promoter overlaps that cancer's MHB or not  -> 3 x 2 = 6 groups
#   expression  = mean log2 expression across Stage I primary tumours
#                 (Firehose matrix is already log2 -> no TPM step, by decision)
#
# Input : Analysis/stat_promoters_merged/{LUAD,LUSC}.tsv , Mscore GREATv4 promoter bed,
#         Data/MHB/{tag}.txt , Data/Firehose_{Expression,SampleSheet}.RData ,
#         Data/TCGA_{LUAD,LUSC}.RData (clin$stage3)
# Output: Analysis/out_figures/Promoter_MM_MHB_StageI_expression.{pdf,png}
#         Analysis/out_figures/Promoter_MM_MHB_StageI_expression_groups.tsv
# Env   : r46
# =============================================================================
suppressMessages({library(GenomicRanges); library(ggplot2)})

DATA <- path.expand("~/LungCancer/Data")
STAT <- path.expand("~/LungCancer/Analysis/stat_promoters_merged")
FIG  <- path.expand("~/LungCancer/Analysis/out_figures")
PROM <- path.expand("~/Mscore/Normal_17_Tissues/GREATv4.promoters.hg19.bed")  # shared w/ single-sample stat
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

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
  e  <- Firehose_Expression[[tag]]
  ss <- Firehose_SampleSheet[[tag]]
  e  <- e[, !colnames(e) %in% rownames(ss)[ss$TypeNM == "Solid Tissue Normal"], drop = FALSE]
  pid  <- unique(clin_of[[tag]]$PID[clin_of[[tag]]$stage3 == "StageI"])
  keep <- substr(colnames(e), 1, 12) %in% pid & substr(colnames(e), 14, 15) == "01"
  e <- e[, keep, drop = FALSE]
  message(sprintf("%s: Stage I primary tumour samples = %d", tag, ncol(e)))
  rowMeans(e, na.rm = TRUE)                      # matrix is already log2
}

# ---- assemble one cancer -------------------------------------------------
build <- function(tag) {
  st <- read.table(file.path(STAT, paste0(tag, ".tsv")), header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, na.strings = c("NA", "NaN"))
  # mHapSuite emits one row per BED region, in BED order, with 1-based starts
  stopifnot(nrow(st) == nrow(bed), all(st$start == bed$start + 1L))

  d <- data.frame(symbol = bed$symbol, chr = bed$chr, start = bed$start, end = bed$end,
                  MM = st$MM, stringsAsFactors = FALSE)
  n0 <- nrow(d); d <- d[!is.na(d$MM), ]          # drop promoters with no coverage
  message(sprintf("%s: promoters with MM = %d / %d", tag, nrow(d), n0))

  # MM groups exactly as specified: <0.2 | [0.2,0.8] | >0.8
  d$MMgroup <- factor(ifelse(d$MM < 0.2, "Low", ifelse(d$MM <= 0.8, "Intermediate", "High")),
                      levels = c("Low", "Intermediate", "High"))

  # MHB overlap (this cancer's own MHBs)
  mhb <- read.table(file.path(DATA, "MHB", paste0(tag, ".txt")), sep = "\t")
  hit <- countOverlaps(GRanges(d$chr, IRanges(d$start, d$end)),
                       GRanges(mhb[[1]], IRanges(mhb[[2]], mhb[[3]])), ignore.strand = TRUE)
  d$MHB <- factor(ifelse(hit > 0, "With MHB", "Without MHB"),
                  levels = c("With MHB", "Without MHB"))

  # expression
  expr <- mean_log2_stageI(tag)
  d$expr <- expr[match(d$symbol, names(expr))]
  n1 <- nrow(d); d <- d[!is.na(d$expr), ]
  message(sprintf("%s: genes with expression = %d / %d", tag, nrow(d), n1))
  d$cancer <- tag
  d
}

dat <- do.call(rbind, lapply(tags, build))

# ---- group sizes ---------------------------------------------------------
tab <- aggregate(expr ~ cancer + MMgroup + MHB, dat,
                 function(x) c(n = length(x), median = median(x)))
tab <- do.call(data.frame, tab)
colnames(tab)[4:5] <- c("n", "median_log2")
cat("\n===== group sizes / medians =====\n"); print(tab, row.names = FALSE)
write.table(tab, file.path(FIG, "Promoter_MM_MHB_StageI_expression_groups.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- plot ----------------------------------------------------------------
ncounts <- aggregate(expr ~ cancer + MMgroup + MHB, dat, length)
names(ncounts)[4] <- "n"; ncounts$y <- -1.2       # n labels sit just below the boxes
yr <- range(dat$expr, na.rm = TRUE)

p <- ggplot(dat, aes(x = MMgroup, y = expr, fill = MHB)) +
  geom_boxplot(outlier.size = 0.25, outlier.alpha = 0.3, width = 0.7,
               position = position_dodge(width = 0.7)) +
  geom_text(data = ncounts, aes(y = y, label = n), position = position_dodge(width = 0.7),
            size = 2.5, vjust = 1) +
  facet_wrap(~ cancer) +
  scale_fill_manual(values = c("With MHB" = "#E41A1C", "Without MHB" = "#377EB8")) +
  coord_cartesian(ylim = c(-2, yr[2] + 0.3), clip = "off") +
  labs(x = "Promoter methylation (MM) group", y = "Mean log2 expression (Stage I)", fill = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "top")

ggsave(file.path(FIG, "Promoter_MM_MHB_StageI_expression.pdf"), p, width = 7, height = 4.5)
ggsave(file.path(FIG, "Promoter_MM_MHB_StageI_expression.png"), p, width = 7, height = 4.5, dpi = 150)
cat("\nSaved Promoter_MM_MHB_StageI_expression.{pdf,png} to", FIG, "\n")
