#!/usr/bin/env Rscript
# =============================================================================
# Stage I integration: promoter differential methylation x differential expression
# -----------------------------------------------------------------------------
# Promoter = TSS +/- 1 kb (GREATv4 gene TSS, one per gene symbol).
# Classify each promoter by overlap with this cancer's Stage-I de novo DMRs:
#   Hyper = overlaps a Hyper DMR only
#   Hypo  = overlaps a Hypo DMR only
#   UD    = overlaps BOTH a Hyper and a Hypo DMR
#   NC    = overlaps neither
# Gene class from the Stage-I DEG table: Up / Dn (=Down) / NC (=NS).
#
# Universe = genes present in BOTH the GREATv4 gene set (promoter definable) and
# the expression-tested DEG table. UD promoters are set aside (not used by the
# four Hyper/Hypo-vs-NC tests below).
#
# Four 2x2 Fisher tests (rows = methyl class vs NC ; cols = expr class vs NC):
#   Hyper x Up , Hyper x Dn , Hypo x Up , Hypo x Dn
# Biology: Hyper->silencing so Hyper x Dn and Hypo x Up expected OR>1 (enrichment);
#          Hyper x Up and Hypo x Dn expected OR<1 (depletion).
# LUAD / LUSC run separately (CANCER switch).  Conda env: r46
# =============================================================================

CANCER    <- "LUSC"           # <-- LUAD / LUSC switch
PROM_HALF <- 1000L            # TSS +/- 1 kb

suppressMessages({ library(GenomicRanges) })
DATA  <- path.expand("~/LungCancer/Data")
OUT   <- path.expand(file.path("~/LungCancer/Analysis", paste0("stageI_integration_", CANCER)))
GENES <- file.path(DATA, "GREATv4.genes.hg19.tsv")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
msg <- function(...) message(sprintf("[%s] %s", CANCER, sprintf(...)))

# ---- 1. Promoters: TSS +/- 1 kb, one per gene symbol ---------------------
g <- read.table(GENES, header = FALSE, sep = "\t", skip = 1, comment.char = "",
                col.names = c("ensg", "chr", "pos", "strand", "symbol"),
                stringsAsFactors = FALSE)
g <- g[!duplicated(g$symbol), ]                                  # one TSS per symbol
prom <- GRanges(g$chr, IRanges(g$pos - PROM_HALF, g$pos + PROM_HALF))
msg("Promoters (TSS +/-%dbp, unique symbols): %d", PROM_HALF, length(prom))

# ---- 2. Stage I DMRs (this cancer) ---------------------------------------
bed <- read.table(file.path(DATA, "DMR", paste0(CANCER, "_StageI_N_de_novo_DMR.bed")), sep = "\t")
colnames(bed)[1:4] <- c("chr", "start", "end", "label")         # start is 0-based (BED)
toGR <- function(lab) with(bed[bed$label == lab, ], GRanges(chr, IRanges(start + 1L, end)))
dmrH <- toGR("Hyper"); dmrL <- toGR("Hypo")
msg("DMRs: Hyper=%d, Hypo=%d", length(dmrH), length(dmrL))

# ---- 3. Promoter methylation class ---------------------------------------
hitH <- overlapsAny(prom, dmrH, ignore.strand = TRUE)
hitL <- overlapsAny(prom, dmrL, ignore.strand = TRUE)
g$methyl <- ifelse(hitH & hitL, "UD", ifelse(hitH, "Hyper", ifelse(hitL, "Hypo", "NC")))

# ---- 4. Expression class from DEG ----------------------------------------
deg <- read.table(file.path("~/LungCancer/Analysis", paste0("stageI_DEG_", CANCER),
                            paste0(CANCER, "_StageI_vs_Normal_DEG.tsv")),
                  header = TRUE, sep = "\t", stringsAsFactors = FALSE)
map <- c(Up = "Up", Down = "Dn", NS = "NC")
g$expr   <- map[deg$DE[match(g$symbol, deg$gene)]]
g$log2FC <- deg$log2FC[match(g$symbol, deg$gene)]
g$FDR    <- deg$FDR[match(g$symbol, deg$gene)]

# ---- 5. Universe & cross-tabulation --------------------------------------
u <- g[!is.na(g$expr), ]                                         # genes with an expression class
u$methyl <- factor(u$methyl, levels = c("Hyper", "Hypo", "UD", "NC"))
u$expr   <- factor(u$expr,   levels = c("Up", "Dn", "NC"))
msg("Universe (GREATv4 gene AND expression-tested): %d", nrow(u))
cat(sprintf("\n[%s] Promoter methylation class:\n", CANCER)); print(table(u$methyl))
cat(sprintf("[%s] Gene expression class:\n", CANCER));        print(table(u$expr))
cat(sprintf("[%s] Cross-tab methyl x expr:\n", CANCER));      print(table(u$methyl, u$expr))

# ---- 6. Four Fisher tests ------------------------------------------------
run_fisher <- function(mclass, eclass) {
  sub <- u[u$methyl %in% c(mclass, "NC") & u$expr %in% c(eclass, "NC"), ]
  m   <- factor(as.character(sub$methyl), levels = c(mclass, "NC"))
  e   <- factor(as.character(sub$expr),   levels = c(eclass, "NC"))
  tab <- table(m, e)                                            # [mclass/NC] x [eclass/NC]
  ft  <- fisher.test(tab)
  data.frame(methyl = mclass, expr = eclass,
             a_mm_ee = tab[1, 1], b_mm_NC = tab[1, 2], c_NC_ee = tab[2, 1], d_NC_NC = tab[2, 2],
             OR = unname(ft$estimate), CI_lo = ft$conf.int[1], CI_hi = ft$conf.int[2],
             p = ft$p.value, stringsAsFactors = FALSE)
}
res <- rbind(run_fisher("Hyper", "Up"), run_fisher("Hyper", "Dn"),
             run_fisher("Hypo",  "Up"), run_fisher("Hypo",  "Dn"))
res$expected  <- c("depletion (<1)", "ENRICH (>1)", "ENRICH (>1)", "depletion (<1)")
res$direction <- ifelse(res$OR > 1, "OR>1", "OR<1")
res$OR    <- round(res$OR, 3); res$CI_lo <- round(res$CI_lo, 3); res$CI_hi <- round(res$CI_hi, 3)
res$p     <- signif(res$p, 3)
res$cancer <- CANCER

# ---- 7. Write & report ---------------------------------------------------
write.table(u[, c("symbol", "chr", "pos", "methyl", "expr", "log2FC", "FDR")],
            file.path(OUT, paste0(CANCER, "_promoter_DMR_DEG_genes.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(res, file.path(OUT, paste0(CANCER, "_fisher_results.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(cancer = CANCER, prom_half = PROM_HALF, universe = u, fisher = res),
        file.path(OUT, paste0(CANCER, "_integration_result.rds")))

cat(sprintf("\n===== %s  promoter(TSS+/-1kb) DMR x DEG  Fisher =====\n", CANCER))
print(res[, c("methyl", "expr", "a_mm_ee", "b_mm_NC", "c_NC_ee", "d_NC_NC",
              "OR", "CI_lo", "CI_hi", "p", "expected", "direction")], row.names = FALSE)
cat("\nOutputs written to:", OUT, "\n")
