# ============================================================
# Figure 1B - ChIPseeker genomic annotation of LUAD/LUSC DMRs
#   Annotate the 4 groups (LUAD/LUSC x Hyper/Hypo) separately and
#   draw a 100% stacked barplot (each bar = per-feature proportion,
#   summing to 100%).
#
# Usage (run inside Analysis/, conda env r46):
#   Rscript DMR_annotation_Bar.R
# Depends: ChIPseeker, TxDb.Hsapiens.UCSC.hg19.knownGene, org.Hs.eg.db
# Input : ../Data/DMR/{LUAD,LUSC}_T_N_de_novo_DMR.bed  (hg19, 11 cols, V11 = Hyper/Hypo/NC)
# Output: out_figures/DMR_annotation_barplot.{pdf,png}
#         out_figures/DMR_annotation_proportion.txt
# ============================================================

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg19.knownGene)
  library(org.Hs.eg.db)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(ggplot2)
})

txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene

dmr_files <- c(
  LUAD = "../Data/DMR/LUAD_T_N_de_novo_DMR.bed",
  LUSC = "../Data/DMR/LUSC_T_N_de_novo_DMR.bed"
)

# ---- read DMR bed (no header; cols 1-3 = chr/start/end, col 11 = Hyper/Hypo/NC) ----
read_dmr <- function(f) {
  d <- read.table(f, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  colnames(d)[1:3] <- c("chr", "start", "end")
  colnames(d)[11]  <- "class"
  d
}

# ---- annotate one group; return a feature-proportion table tagged with Cancer/Direction ----
annotate_group <- function(df, cancer, cls) {
  sub <- df[df$class == cls, c("chr", "start", "end")]
  gr  <- makeGRangesFromDataFrame(
    sub, seqnames.field = "chr",
    start.field = "start", end.field = "end",
    starts.in.df.are.0based = TRUE            # BED is 0-based; convert to 1-based
  )
  # keep standard chromosomes only (chr1-22, X, Y); drop *_random / chrUn_* scaffolds
  gr <- keepStandardChromosomes(gr, species = "Homo_sapiens",
                                pruning.mode = "coarse")

  ann <- annotatePeak(gr, TxDb = txdb, tssRegion = c(-2000, 2000),
                      annoDb = "org.Hs.eg.db", verbose = FALSE)

  st <- as.data.frame(ann@annoStat)           # Feature, Frequency (%, sums to 100)
  st$Feature <- as.character(st$Feature)
  # collapse 1st/Other Exon -> Exon and 1st/Other Intron -> Intron; normalize Downstream label
  st$Feature <- sub("^(1st|Other) Exon$",   "Exon",   st$Feature)
  st$Feature <- sub("^(1st|Other) Intron$", "Intron", st$Feature)
  st$Feature <- sub("^Downstream .*",       "Downstream (<=300bp)", st$Feature)
  st <- aggregate(Frequency ~ Feature, data = st, FUN = sum)

  st$Cancer    <- cancer
  st$Direction <- cls
  st
}

groups <- list(c("LUAD","Hyper"), c("LUAD","Hypo"),
               c("LUSC","Hyper"), c("LUSC","Hypo"))

dmr  <- lapply(dmr_files, read_dmr)
anno <- do.call(rbind, lapply(groups, function(g)
          annotate_group(dmr[[g[1]]], g[1], g[2])))

# ---- feature order and colors (identical to the manuscript New_1B.R palette) ----
feat_levels <- c("3' UTR", "5' UTR", "Distal Intergenic", "Downstream (<=300bp)",
                 "Exon", "Intron", "Promoter (<=1kb)", "Promoter (1-2kb)")
feat_colors <- c(
  "3' UTR"               = "#75E15A",
  "5' UTR"               = "#D5CE85",
  "Distal Intergenic"    = "#9F33D9",
  "Downstream (<=300bp)" = "#9BE2CF",
  "Exon"                 = "#69A5C8",
  "Intron"               = "#FC9500",
  "Promoter (<=1kb)"     = "red",
  "Promoter (1-2kb)"     = "darkred"
)

anno$Feature   <- factor(anno$Feature,   levels = feat_levels)
anno$Cancer    <- factor(anno$Cancer,    levels = c("LUAD", "LUSC"))
anno$Direction <- factor(anno$Direction, levels = c("Hyper", "Hypo"))

if (any(is.na(anno$Feature)))
  warning("Found feature(s) not in feat_levels; they were dropped")

# ---- write proportion table ----
dir.create("out_figures", showWarnings = FALSE)
write.table(anno[order(anno$Cancer, anno$Direction, anno$Feature), ],
            "out_figures/DMR_annotation_proportion.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- 100% stacked barplot (reproduces Figure 1B) ----
p <- ggplot(anno, aes(x = Direction, y = Frequency, fill = Feature)) +
  geom_col(width = 0.75) +
  facet_grid(~ Cancer, switch = "x") +
  scale_fill_manual(values = feat_colors, breaks = feat_levels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)),
                     labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Proportion", fill = NULL) +
  theme_classic(base_size = 13) +
  theme(
    strip.placement   = "outside",
    strip.background  = element_blank(),
    strip.text        = element_text(size = 12),
    panel.spacing     = unit(0.5, "lines"),
    axis.line.x       = element_blank(),
    axis.ticks.x      = element_blank(),
    axis.text         = element_text(color = "black"),
    legend.key.size   = unit(0.75, "lines"),
    legend.text       = element_text(size = 9)
  )

ggsave("out_figures/DMR_annotation_barplot.pdf", p, width = 6, height = 4)
ggsave("out_figures/DMR_annotation_barplot.png", p, width = 6, height = 4, dpi = 200)

cat("Done: out_figures/DMR_annotation_barplot.{pdf,png}, DMR_annotation_proportion.txt\n")
