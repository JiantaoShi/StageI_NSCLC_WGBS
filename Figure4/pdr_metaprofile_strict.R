#!/usr/bin/env Rscript
# Regenerate the MAIN TSS+/-10kb MM metaprofile on the 0.02-strict gene set
# (no-DMR genes with |dMM10|<=0.02). Overwrites StageI_noDMR_TSS_MMprofile.*. Env r46
suppressMessages({ library(GenomicRanges); library(ggplot2) })
ANA   <- path.expand("~/LungCancer/Analysis")
FIG   <- file.path(ANA, "out_figures")
FLANK <- 10000L; BIN <- 100L

profile_one <- function(cancer, cond) {
  DIR <- file.path(ANA, paste0("stageI_PDR_", cancer))
  tss <- read.table(file.path(DIR, paste0(cancer, "_remaining_tss.tsv")), header = TRUE,
                    sep = "\t", stringsAsFactors = FALSE)
  strict <- readRDS(file.path(DIR, paste0(cancer, "_strict_genes_0.02.rds")))
  tss <- tss[tss$symbol %in% strict, ]                                    # <-- 0.02 strict set
  bg <- read.table(file.path(DIR, "profile", paste0(cancer, "_", cond, ".MM.bedGraph")),
                   sep = "\t", na.strings = c("NA", "NaN"),
                   colClasses = c("character", "NULL", "integer", "numeric"),
                   col.names = c("chr", "x", "pos", "MM"))
  bg <- bg[!is.na(bg$MM), ]
  ov  <- findOverlaps(GRanges(bg$chr, IRanges(bg$pos, width = 1L)),
                      GRanges(tss$chr, IRanges(tss$pos - FLANK, tss$pos + FLANK)), ignore.strand = TRUE)
  qi <- queryHits(ov); si <- subjectHits(ov)
  off <- ifelse(tss$strand[si] == "+", bg$pos[qi] - tss$pos[si], tss$pos[si] - bg$pos[qi])
  bin <- round(off / BIN) * BIN; keep <- abs(bin) <= FLANK
  agg <- tapply(bg$MM[qi][keep], bin[keep], mean)
  data.frame(cancer = cancer, cond = cond, dist = as.integer(names(agg)), MM = as.numeric(agg),
             ngene = length(unique(tss$symbol)), stringsAsFactors = FALSE)
}

df <- rbind(profile_one("LUSC", "tumor"), profile_one("LUSC", "normal"))
df$cond <- factor(df$cond, levels = c("tumor", "normal"))
write.table(df, file.path(FIG, "StageI_noDMR_TSS_MMprofile.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ng <- tapply(df$ngene, df$cancer, max)
p <- ggplot(df, aes(dist, MM, color = cond)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ cancer) +
  scale_x_continuous(breaks = seq(-10000, 10000, 5000), labels = c("-10kb","-5kb","TSS","+5kb","+10kb")) +
  scale_color_manual(values = c(tumor = "#E41A1C", normal = "#377EB8"), name = NULL) +
  labs(x = "Distance from TSS", y = "Mean methylation (MM)",
       title = "Average methylation profile at promoters of no-DMR genes (TSS +/-10kb)",
       subtitle = "0.02-strict set: no-DMR genes also filtered |mean tumour-normal MM over +/-10kb| <= 0.02") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        plot.title = element_text(size = 11), plot.subtitle = element_text(size = 8.5))
ggsave(file.path(FIG, "StageI_noDMR_TSS_MMprofile.pdf"), p, width = 9, height = 4)
ggsave(file.path(FIG, "StageI_noDMR_TSS_MMprofile.png"), p, width = 9, height = 4, dpi = 150)

w <- reshape(df[, c("cancer","cond","dist","MM")], idvar = c("cancer","dist"),
             timevar = "cond", direction = "wide")
for (cc in "LUSC") { s <- w[w$cancer == cc, ]
  cat(sprintf("[%s] strict genes=%d ; mean|tumour-normal| MM over bins = %.4f ; TSS tumour=%.3f normal=%.3f\n",
      cc, ng[cc], mean(abs(s$MM.tumor - s$MM.normal)), s$MM.tumor[s$dist==0], s$MM.normal[s$dist==0])) }
cat("Overwrote StageI_noDMR_TSS_MMprofile.* (0.02 strict)\n")
