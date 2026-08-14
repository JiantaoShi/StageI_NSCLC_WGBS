#!/usr/bin/env Rscript
# =============================================================================
# TCGA differential gene expression: Stage I tumour vs adjacent normal
# -----------------------------------------------------------------------------
# Firehose RNAseqV2 matrix is ALREADY log2(normalized RSEM + 1) (values 0..~20,
# non-integer) -> NOT raw counts, so DESeq2/edgeR are inappropriate here. We use
# the array-like limma-trend workflow (lmFit + eBayes(trend=TRUE)) and add a
# per-gene Wilcoxon rank-sum FDR as a non-parametric cross-check (robust at the
# large TCGA sample sizes here).
#
# Design (mirrors stageI_denovo_DMR_{CANCER}.R):
#   * Case  = Stage I primary tumour (barcode "01", clin$stage3 == "StageI")
#   * Ctrl  = adjacent normal (SampleSheet TypeNM == "Solid Tissue Normal")
#   * Model = ~ sex + group ; sex-adjusted (drops samples with unknown gender).
#   * log2FC = StageI - Normal ; Up = higher in tumour, Down = lower in tumour.
#
# Reuses exactly the inputs of promoter_MM_MHB_expression.R. LUAD / LUSC differ
# only in the CANCER line. Conda env: r46 (limma already installed; nothing new).
# =============================================================================

CANCER        <- "LUAD"        # <-- LUAD / LUSC switch
ADJUST_SEX    <- TRUE          # ~ sex + group (agreed, symmetric with the DMR run)
LFC_CUT       <- 1             # |log2FC| threshold to call a DEG
FDR_CUT       <- 0.05          # BH-adjusted p cutoff
EXPR_MIN_MEAN <- 1             # drop silent genes (mean log2 < this) before testing

suppressMessages({ library(limma) })

DATA <- path.expand("~/LungCancer/Data")
OUT  <- path.expand(file.path("~/LungCancer/Analysis", paste0("stageI_DEG_", CANCER)))
PROM <- path.expand("~/Mscore/Normal_17_Tissues/GREATv4.promoters.hg19.bed")  # symbol -> chr (for a sex-chr flag)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
msg <- function(...) message(sprintf("[%s] %s", CANCER, sprintf(...)))

# ---- 1. Load inputs ------------------------------------------------------
load(file.path(DATA, "Firehose_Expression.RData"))
load(file.path(DATA, "Firehose_SampleSheet.RData"))
ce <- new.env(); load(file.path(DATA, paste0("TCGA_", CANCER, ".RData")), envir = ce)
clin <- get("clin", ce)

E  <- Firehose_Expression[[CANCER]]          # genes x samples, log2 normalized RSEM
ss <- Firehose_SampleSheet[[CANCER]]
clin_u <- clin[!duplicated(clin$PID), c("PID", "stage3", "gender")]

# ---- 2. Sample groups ----------------------------------------------------
bc  <- colnames(E); pid <- substr(bc, 1, 12); typ <- substr(bc, 14, 15)
is_norm <- bc %in% rownames(ss)[ss$TypeNM == "Solid Tissue Normal"]
stage   <- clin_u$stage3[match(pid, clin_u$PID)]
sex     <- clin_u$gender[match(pid, clin_u$PID)]

grp <- rep(NA_character_, length(bc))
grp[is_norm] <- "Normal"
grp[typ == "01" & !is_norm & !is.na(stage) & stage == "StageI"] <- "StageI"

keepS <- which(!is.na(grp))
if (ADJUST_SEX) keepS <- keepS[!is.na(sex[keepS])]        # drop unknown-sex samples
grp <- factor(grp[keepS], levels = c("Normal", "StageI")) # Normal = reference
sex <- sex[keepS]
E   <- E[, keepS, drop = FALSE]
msg("Samples: Normal=%d, StageI=%d ; sex-adjust=%s", sum(grp == "Normal"), sum(grp == "StageI"), ADJUST_SEX)
if (ADJUST_SEX) { msg("Sex x group:"); print(table(sex, grp)) }

# ---- 3. Gene filter: drop silent genes -----------------------------------
keepG <- rowMeans(E) >= EXPR_MIN_MEAN
msg("Genes: total=%d, expressed(mean log2>=%.1f) kept=%d", nrow(E), EXPR_MIN_MEAN, sum(keepG))
E <- E[keepG, , drop = FALSE]

# ---- 4. limma-trend ------------------------------------------------------
design <- if (ADJUST_SEX) model.matrix(~ sex + grp) else model.matrix(~ grp)
coef   <- ncol(design)                                    # grpStageI (last) = StageI - Normal
msg("Design cols: %s ; coef=%d", paste(colnames(design), collapse = " | "), coef)
fit <- eBayes(lmFit(E, design), trend = TRUE)
tt  <- topTable(fit, coef = coef, number = Inf, sort.by = "none")   # logFC, AveExpr, t, P.Value, adj.P.Val

# ---- 5. per-gene Wilcoxon cross-check + group means ----------------------
iT <- which(grp == "StageI"); iN <- which(grp == "Normal")
wp <- apply(E, 1, function(x) suppressWarnings(wilcox.test(x[iT], x[iN])$p.value))
res <- data.frame(gene = rownames(E),
                  mean_Normal = round(rowMeans(E[, iN, drop = FALSE]), 4),
                  mean_StageI = round(rowMeans(E[, iT, drop = FALSE]), 4),
                  log2FC = round(tt$logFC, 4), AveExpr = round(tt$AveExpr, 4),
                  t = round(tt$t, 3), P = signif(tt$P.Value, 3), FDR = signif(tt$adj.P.Val, 3),
                  wilcox_P = signif(wp, 3), wilcox_FDR = signif(p.adjust(wp, "BH"), 3),
                  stringsAsFactors = FALSE)

# ---- 6. sex-chromosome flag (informational) + DE call --------------------
res$chr <- NA_character_; res$sex_chr <- FALSE
if (file.exists(PROM)) {
  pb <- read.table(PROM, sep = "\t", col.names = c("chr", "start", "end", "symbol"),
                   stringsAsFactors = FALSE)
  res$chr     <- pb$chr[match(res$gene, pb$symbol)]
  res$sex_chr <- res$chr %in% c("chrX", "chrY")
}
res$DE <- with(res, ifelse(FDR < FDR_CUT & log2FC >=  LFC_CUT, "Up",
                    ifelse(FDR < FDR_CUT & log2FC <= -LFC_CUT, "Down", "NS")))
res <- res[order(res$FDR, -abs(res$log2FC)), ]

# ---- 7. Write ------------------------------------------------------------
write.table(res, file.path(OUT, paste0(CANCER, "_StageI_vs_Normal_DEG.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(cancer = CANCER, adjust_sex = ADJUST_SEX,
             params = list(lfc = LFC_CUT, fdr = FDR_CUT, expr_min_mean = EXPR_MIN_MEAN),
             n = table(grp), fit = fit, table = res),
        file.path(OUT, paste0(CANCER, "_StageI_DEG_result.rds")))

# ---- 8. Summary ----------------------------------------------------------
cat(sprintf("\n=== %s Stage I vs Normal DEG (limma-trend, log2 RSEM) ===\n", CANCER))
cat(sprintf("Normal=%d StageI=%d | genes tested=%d\n", sum(grp == "Normal"), sum(grp == "StageI"), nrow(res)))
cat(sprintf("DE (|log2FC|>=%.1f & FDR<%.2g):  Up=%d  Down=%d  (of which sex-chr: %d)\n",
            LFC_CUT, FDR_CUT, sum(res$DE == "Up"), sum(res$DE == "Down"),
            sum(res$DE != "NS" & res$sex_chr)))
cat("limma vs Wilcoxon concordance (both FDR<0.05):",
    round(mean((res$FDR < FDR_CUT) == (res$wilcox_FDR < FDR_CUT)), 3), "\n")
cat("\nTop 8 by FDR:\n")
print(head(res[, c("gene", "chr", "mean_Normal", "mean_StageI", "log2FC", "FDR", "wilcox_FDR", "DE")], 8),
      row.names = FALSE)
cat("\nOutputs:\n  ", file.path(OUT, paste0(CANCER, "_StageI_vs_Normal_DEG.tsv")),
    "\n  ", file.path(OUT, paste0(CANCER, "_StageI_DEG_result.rds")), "\n")
