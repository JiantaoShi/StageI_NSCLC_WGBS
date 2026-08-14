#!/usr/bin/env Rscript
# Scan distal-region definitions for the Hyper+Up enhancer-enrichment signal.
# Feature = FANTOM5 enhancers. Metric = #enhancers per gene (count; robust to
# window size, unlike binary which saturates for wide windows). Contrasts:
# HyperUp vs bgNC and HyperUp vs HyperDn. Env r46
suppressMessages({ library(GenomicRanges) })
DATA <- path.expand("~/LungCancer/Data"); ANA <- path.expand("~/LungCancer/Analysis")
set.seed(1); NPERM <- 10000L

strand_tab <- read.table(file.path(DATA, "GREATv4.genes.hg19.tsv"), header = FALSE, sep = "\t",
                         skip = 1, comment.char = "", col.names = c("ensg","chr","pos","strand","symbol"),
                         stringsAsFactors = FALSE)
strand_tab <- strand_tab[!duplicated(strand_tab$symbol), ]
enh <- read.table(file.path(DATA, "enhancer", "hg19_enhancer.bed"), sep = "\t")
enh <- reduce(GRanges(enh[[1]], IRanges(enh[[2]] + 1L, enh[[3]])))

# scheme: inner/outer distance (bp), side = "up" | "both"
schemes <- list(
  c(name = "up 2-10kb",     inner = 2000,  outer = 10000,  side = "up"),
  c(name = "both 2-10kb",   inner = 2000,  outer = 10000,  side = "both"),
  c(name = "both 2-50kb",   inner = 2000,  outer = 50000,  side = "both"),
  c(name = "both 2-100kb",  inner = 2000,  outer = 100000, side = "both"),
  c(name = "both 10-100kb", inner = 10000, outer = 100000, side = "both"))

nenh_per_gene <- function(g, inner, outer, side) {
  inner <- as.integer(inner); outer <- as.integer(outer)
  if (side == "up") {
    s <- ifelse(g$strand == "+", g$pos - outer, g$pos + inner)
    e <- ifelse(g$strand == "+", g$pos - inner, g$pos + outer)
    gr <- GRanges(g$chr, IRanges(pmax(1L, s), e)); gi <- seq_len(nrow(g))
  } else {
    up <- GRanges(g$chr, IRanges(pmax(1L, g$pos - outer), g$pos - inner))
    dn <- GRanges(g$chr, IRanges(g$pos + inner, g$pos + outer))
    gr <- c(up, dn); gi <- c(seq_len(nrow(g)), seq_len(nrow(g)))
  }
  as.integer(tapply(countOverlaps(gr, enh), gi, sum)[as.character(seq_len(nrow(g)))])
}

out <- list()
for (CANCER in c("LUAD", "LUSC")) {
  g <- read.table(file.path(ANA, paste0("stageI_integration_", CANCER),
                  paste0(CANCER, "_promoter_DMR_DEG_genes.tsv")), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  g$strand <- strand_tab$strand[match(g$symbol, strand_tab$symbol)]; g <- g[!is.na(g$strand), ]
  iU <- which(g$methyl=="Hyper" & g$expr=="Up"); iD <- which(g$methyl=="Hyper" & g$expr=="Dn")
  iB <- which(g$expr=="NC")
  for (s in schemes) {
    n <- nenh_per_gene(g, s["inner"], s["outer"], s["side"])
    mU <- mean(n[iU]); mD <- mean(n[iD]); mB <- mean(n[iB])
    wpB <- suppressWarnings(wilcox.test(n[iU], n[iB], alternative = "greater")$p.value)
    wpD <- suppressWarnings(wilcox.test(n[iU], n[iD], alternative = "greater")$p.value)
    null <- replicate(NPERM, mean(sample(n[iB], length(iU)))); permp <- (sum(null >= mU) + 1)/(NPERM + 1)
    out[[length(out)+1]] <- data.frame(cancer = CANCER, scheme = s["name"],
      HyperUp_mean = round(mU,3), HyperDn_mean = round(mD,3), bg_mean = round(mB,3),
      fold_vs_bg = round(mU/mB,2), permp_vs_bg = signif(permp,3), wilcox_vs_bg = signif(wpB,3),
      fold_vs_Dn = round(mU/mD,2), wilcox_vs_Dn = signif(wpD,3))
  }
}
res <- do.call(rbind, out)
write.table(res, file.path(ANA, "stageI_FANTOM_window_scan.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("mean #FANTOM enhancers/gene by distal window; contrasts one-sided (HyperUp higher):\n\n")
for (cc in c("LUAD","LUSC")) { cat(sprintf("==== %s ====\n", cc))
  print(res[res$cancer==cc, -1], row.names = FALSE); cat("\n") }
