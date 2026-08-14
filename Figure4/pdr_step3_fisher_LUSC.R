#!/usr/bin/env Rscript
# =============================================================================
# PDR-vs-expression, Part 3: dPDR (tumour - normal) on the remaining-gene
# TSS+/-1kb promoters -> High/Low median split -> Fisher vs Stage I DEG.
# Hypothesis: among genes WITHOUT average methylation change (no DMR), promoters
# with a larger tumour PDR increase are still enriched for differential expression.
# Env: r46
# =============================================================================
CANCER   <- "LUSC"
K4PLUS   <- 10           # min reads covering >=4 CpGs, in BOTH tumour & normal
suppressMessages({})

ANA  <- path.expand("~/LungCancer/Analysis")
DIR  <- file.path(ANA, paste0("stageI_PDR_", CANCER))
bedf <- file.path(DIR, paste0(CANCER, "_remaining_promoters_1kb.bed"))

bed <- read.table(bedf, sep = "\t", col.names = c("chr", "start", "end", "symbol"),
                  stringsAsFactors = FALSE)
rd <- function(tag) read.table(file.path(DIR, paste0(tag, ".remaining_1kb.tsv")), header = TRUE,
                               sep = "\t", na.strings = c("NA", "NaN"), stringsAsFactors = FALSE)
tum <- rd(CANCER); nor <- rd("normal")

# stat emits 1 row/region in BED order (start = BED_start+1); verify alignment
stopifnot(nrow(tum) == nrow(bed), nrow(nor) == nrow(bed),
          all(tum$start == bed$start + 1L), all(nor$start == bed$start + 1L))

df <- data.frame(symbol = bed$symbol, chr = bed$chr, start = bed$start,
                 PDR_t = tum$PDR, PDR_n = nor$PDR, MM_t = tum$MM, MM_n = nor$MM,
                 K4_t = tum$K4plus, K4_n = nor$K4plus, stringsAsFactors = FALSE)

# ---- coverage filter: K4plus >= 10 in BOTH conditions --------------------
cov <- df[df$K4_t >= K4PLUS & df$K4_n >= K4PLUS & !is.na(df$PDR_t) & !is.na(df$PDR_n), ]
cat(sprintf("[%s] remaining promoters: %d ; K4plus>=%d in both (covered): %d\n",
            CANCER, nrow(df), K4PLUS, nrow(cov)))

# ---- dPDR + sanity: dMM should be ~0 (no average methylation change) ------
cov$dPDR <- cov$PDR_t - cov$PDR_n
cov$dMM  <- cov$MM_t  - cov$MM_n
cat(sprintf("[%s] dMM (remaining, sanity):  median=%+.4f  IQR=[%+.3f,%+.3f]  (expect ~0)\n",
            CANCER, median(cov$dMM), quantile(cov$dMM, .25), quantile(cov$dMM, .75)))
cat(sprintf("[%s] dPDR: median=%+.4f  IQR=[%+.3f,%+.3f]\n",
            CANCER, median(cov$dPDR), quantile(cov$dPDR, .25), quantile(cov$dPDR, .75)))

# ---- join Stage I DEG (Up / Dn / NC) -------------------------------------
deg <- read.table(file.path(ANA, paste0("stageI_DEG_", CANCER),
                            paste0(CANCER, "_StageI_vs_Normal_DEG.tsv")),
                  header = TRUE, sep = "\t", stringsAsFactors = FALSE)
map <- c(Up = "Up", Down = "Dn", NS = "NC")
cov$expr <- map[deg$DE[match(cov$symbol, deg$gene)]]
u <- cov[!is.na(cov$expr), ]                                    # Fisher universe: covered AND DEG-tested
cat(sprintf("[%s] Fisher universe (covered AND expression-tested): %d\n", CANCER, nrow(u)))

# ---- High/Low by dPDR median (within the tested universe) ----------------
med <- median(u$dPDR)
u$PDR_group <- factor(ifelse(u$dPDR >= med, "High", "Low"), levels = c("High", "Low"))
cat(sprintf("[%s] dPDR median split at %+.4f -> High=%d, Low=%d\n",
            CANCER, med, sum(u$PDR_group == "High"), sum(u$PDR_group == "Low")))
cat("expr x PDR_group:\n"); print(table(u$expr, u$PDR_group))

# ---- Fisher: (High/Low) x (expr-class vs NC) -----------------------------
fisher_one <- function(eclass) {
  if (eclass == "anyDE") sub <- u else sub <- u[u$expr %in% c(eclass, "NC"), ]
  ecol <- if (eclass == "anyDE") ifelse(sub$expr == "NC", "NC", "DE") else as.character(sub$expr)
  m <- factor(sub$PDR_group, levels = c("High", "Low"))
  e <- factor(ecol, levels = c(if (eclass == "anyDE") "DE" else eclass, "NC"))
  tab <- table(m, e); ft <- fisher.test(tab)
  data.frame(test = paste0("PDR High/Low x ", eclass, "|NC"),
             High_ee = tab[1,1], High_NC = tab[1,2], Low_ee = tab[2,1], Low_NC = tab[2,2],
             OR = unname(ft$estimate), CI_lo = ft$conf.int[1], CI_hi = ft$conf.int[2], p = ft$p.value)
}
res <- rbind(fisher_one("Up"), fisher_one("Dn"), fisher_one("anyDE"))
res[, c("OR","CI_lo","CI_hi")] <- round(res[, c("OR","CI_lo","CI_hi")], 3)
res$p <- signif(res$p, 3); res$cancer <- CANCER

# ---- write & report ------------------------------------------------------
write.table(u[, c("symbol","chr","start","PDR_t","PDR_n","dPDR","MM_t","MM_n","dMM","expr","PDR_group")],
            file.path(DIR, paste0(CANCER, "_PDR_DEG_genes.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(res, file.path(DIR, paste0(CANCER, "_PDR_fisher_results.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(cancer = CANCER, k4plus = K4PLUS, median_dPDR = med, universe = u, fisher = res),
        file.path(DIR, paste0(CANCER, "_PDR_result.rds")))

cat(sprintf("\n===== %s  no-DMR genes: promoter dPDR(High/Low) x Stage I DEG  Fisher =====\n", CANCER))
print(res[, c("test","High_ee","High_NC","Low_ee","Low_NC","OR","CI_lo","CI_hi","p")], row.names = FALSE)
cat("\nOutputs in:", DIR, "\n")
