#!/usr/bin/env Rscript
# =============================================================================
# PDR-vs-expression, Part 1: rGREAT annotate DMRs -> genes, keep genes NOT
# implicated by any DMR (incl. distal), emit their TSS+/-1kb promoters as a BED.
# DMRs = union of WGBS T-vs-N (LUSC_T_N_de_novo_DMR.bed, Hyper+Hypo, drop NC)
#        and 450K Stage I (LUSC_StageI_N_de_novo_DMR.bed, Hyper+Hypo).
# GREAT basal-plus-extension (5kb up / 1kb down / 1Mb ext) via rGREAT::extendTSS,
# mirroring ~/Mscore/ESCC/metilene/great/step5a_great_assign.R. Fully local.
# Env: r46
# =============================================================================
suppressMessages({ library(rGREAT); library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene) })

CANCER    <- "LUSC"
PROM_HALF <- 1000L
DATA <- path.expand("~/LungCancer/Data")
OUT  <- path.expand(file.path("~/LungCancer/Analysis", paste0("stageI_PDR_", CANCER)))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 1. GREATv4 gene TSS (one per symbol) --------------------------------
g <- read.table(file.path(DATA, "GREATv4.genes.hg19.tsv"), header = FALSE, sep = "\t",
                skip = 1, comment.char = "",
                col.names = c("ensg", "chr", "pos", "strand", "symbol"), stringsAsFactors = FALSE)
g <- g[!duplicated(g$symbol), ]
sl <- seqlengths(TxDb.Hsapiens.UCSC.hg19.knownGene)
g <- g[g$chr %in% names(sl), ]                                 # keep standard hg19 chroms
tss <- GRanges(g$chr, IRanges(g$pos, width = 1L), strand = g$strand)
tss$gene_id <- g$symbol
sl <- sl[seqlevels(tss)]; seqlengths(tss) <- sl
cat(sprintf("[%s] GREATv4 TSS: %d genes on %d chroms\n", CANCER, length(tss), length(sl)))

# ---- 2. GREAT basal-plus-extension regulatory domains --------------------
regdom <- extendTSS(tss, seqlengths = sl, mode = "basalPlusExt",
                    basal_upstream = 5000, basal_downstream = 1000, extension = 1e6, verbose = FALSE)
gid <- if (!is.null(regdom$gene_id)) regdom$gene_id else names(regdom)
cat(sprintf("[%s] regulatory domains: %d (median %.0f kb)\n", CANCER, length(regdom), median(width(regdom))/1e3))

# ---- 3. DMR union (drop NC) ----------------------------------------------
readDMR <- function(file, label_col) {
  b <- read.table(file.path(DATA, "DMR", file), sep = "\t", stringsAsFactors = FALSE)
  b <- b[b[[label_col]] %in% c("Hyper", "Hypo"), ]
  GRanges(b[[1]], IRanges(b[[2]] + 1L, b[[3]]))                # BED 0-based -> 1-based
}
dmrWGBS <- readDMR(paste0(CANCER, "_T_N_de_novo_DMR.bed"), 11)
dmr450K <- readDMR(paste0(CANCER, "_StageI_N_de_novo_DMR.bed"), 4)
dmr <- c(dmrWGBS, dmr450K)
cat(sprintf("[%s] DMRs: WGBS(T_N)=%d + 450K(StageI)=%d = %d union\n",
            CANCER, length(dmrWGBS), length(dmr450K), length(dmr)))

# ---- 4. DMR -> genes (GREAT), remaining = genes with NO DMR --------------
ov    <- findOverlaps(dmr, regdom, ignore.strand = TRUE)
g_dmr <- sort(unique(gid[subjectHits(ov)]))
remaining <- setdiff(g$symbol, g_dmr)
cat(sprintf("[%s] genes implicated by >=1 DMR (GREAT, incl distal): %d / %d\n", CANCER, length(g_dmr), nrow(g)))
cat(sprintf("[%s] REMAINING genes (no average methylation change): %d\n", CANCER, length(remaining)))

# ---- 5. remaining promoters TSS+/-1kb -> BED (0-based, sorted) ------------
gr <- g[match(remaining, g$symbol), ]
bed <- data.frame(chr = gr$chr, start = pmax(0L, gr$pos - PROM_HALF), end = gr$pos + PROM_HALF,
                  symbol = gr$symbol, stringsAsFactors = FALSE)
ord <- order(factor(bed$chr, levels = names(sl)), bed$start)
bed <- bed[ord, ]
bedf <- file.path(OUT, paste0(CANCER, "_remaining_promoters_1kb.bed"))
write.table(bed, bedf, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
saveRDS(list(cancer = CANCER, g_dmr = g_dmr, remaining = remaining, bed = bed,
             n_dmr = length(dmr)), file.path(OUT, paste0(CANCER, "_great_remaining.rds")))
cat(sprintf("[%s] promoter BED (%d rows) -> %s\n", CANCER, nrow(bed), bedf))
