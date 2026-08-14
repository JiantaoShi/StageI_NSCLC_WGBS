#!/usr/bin/env Rscript
# =============================================================================
# TCGA-LUAD stage-wise differential methylation over de novo DMR regions
# -----------------------------------------------------------------------------
# For every Hyper / Hypo DMR (metilene de novo, Tumour vs Normal), collapse the
# QC-pass 450K beta values inside the region into a per-sample region mean, then
# run a Wilcoxon rank-sum test across sample groups.
#
# Comparisons (fixed order, Group1 listed first; same order as the manuscript
# Fig-1D reference so the 6-bit codes are position-comparable):
#   1 I_vs_N        Stage I    vs Normal
#   2 II_vs_N       Stage II   vs Normal
#   3 IIIplus_vs_N  Stage III+ vs Normal   (III+ = StageIII + StageIV)
#   4 II_vs_I       Stage II   vs Stage I
#   5 IIIplus_vs_I  Stage III+ vs Stage I
#   6 IIIplus_vs_II Stage III+ vs Stage II
#
# A comparison scores "1" when Group1 is significantly
#   HIGHER than Group2  (Hyper DMR set)  ->  median(G1)-median(G2) >  +cut
#   LOWER  than Group2  (Hypo  DMR set)  ->  median(G1)-median(G2) <  -cut
# with, in both cases, BH-adjusted p < 0.05.
#   padj = BH within each comparison, computed separately per DMR class.
# The six bits are concatenated into a 6-char code (e.g. "111000"). This keeps
# our stricter SIGNED-direction rule (vs the reference's direction-agnostic abs).
#
# Region eligibility: >= 1 overlapping QC-pass 450K probe. Regions with 0 probes
# (450K cannot measure them) are reported with code = NA, NOT "00000". A single
# comparison that lacks enough non-NA samples is reported as bit "N".
#
# The LUAD / LUSC scripts are identical except the CANCER line below.
# Conda env: r46
# =============================================================================

CANCER <- "LUAD"                                          # <-- LUAD / LUSC switch

suppressMessages(library(GenomicRanges))

DATA <- path.expand("~/LungCancer/Data")
OUT  <- path.expand(file.path("~/LungCancer/Analysis", paste0("stage_DMR_", CANCER)))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MEDIAN_DIFF <- 0.05   # min |median difference| on the beta scale
PADJ_CUT    <- 0.05   # BH-adjusted p-value cutoff
MIN_N       <- 3      # min non-NA samples per group to run a Wilcoxon test

# ---- 1. Load data --------------------------------------------------------
M  <- get(load(file.path(DATA, paste0(CANCER, ".RData"))))          # beta matrix (probes x samples)
pe <- new.env(); load(file.path(DATA, "RnBeads_450K_hg19_Probes_GR.RData"), envir = pe)
gr <- get(ls(pe)[1], pe)                                            # probe GRanges (hg19)
load(file.path(DATA, paste0("TCGA_", CANCER, ".RData")))           # -> clin, sampleT, ...

# ---- 2. Probe filter: QC-pass CpGs present in the RnBeads GR --------------
gr <- gr[gr$QC]                                           # keep QC==TRUE probes (manuscript reference)
keep <- intersect(rownames(M), names(gr))
message(sprintf("[%s] Probes: matrix=%d, GR(QC)=%d, kept=%d", CANCER, nrow(M), length(gr), length(keep)))
M   <- M[keep, , drop = FALSE]
grf <- gr[keep]                                          # coordinates for the kept QC probes

# ---- 3. Sample groups ----------------------------------------------------
st <- sampleT[colnames(M), , drop = FALSE]               # align annotation to matrix columns
stopifnot(!any(is.na(st$TypeID)))                        # every column must be annotated
clin_u <- clin[!duplicated(clin$PID), c("PID", "stage3")] # one stage per patient (stage3 = III+)
st$stage3 <- clin_u$stage3[match(st$PID, clin_u$PID)]

grp <- rep(NA_character_, nrow(st)); names(grp) <- rownames(st)
grp[st$TypeID == "NT"] <- "Normal"                        # all normal-tissue samples
sel <- st$TypeID == "TP" & st$stage3 %in% c("StageI", "StageII", "StageIII+")
grp[sel] <- st$stage3[sel]                                # primary tumour by AJCC stage
# Excluded (stay NA): TR (recurrent), unknown-stage TP ('--' / NA), unmatched samples
message("Group sizes:"); print(table(grp, useNA = "ifany"))

# ---- 4. Regions & probe overlap -----------------------------------------
bed <- read.table(file.path(DATA, "DMR", paste0(CANCER, "_T_N_de_novo_DMR.bed")),
                  sep = "\t", stringsAsFactors = FALSE)
colnames(bed)[c(1, 2, 3, 11)] <- c("chr", "start", "end", "label")
bed <- bed[bed$label %in% c("Hyper", "Hypo"), ]           # drop NC
rownames(bed) <- NULL                                     # use positional indices 1..n
# BED is 0-based half-open -> convert to 1-based GRanges
reg <- GRanges(bed$chr, IRanges(bed$start + 1L, bed$end))
ov  <- suppressWarnings(findOverlaps(reg, grf))           # seqinfo mismatch warning is cosmetic
probes_by_region <- split(subjectHits(ov), queryHits(ov))
bed$n_probes <- tabulate(queryHits(ov), nbins = length(reg))

# ---- 5. Per-region per-sample mean beta + Wilcoxon ----------------------
comparisons <- list(c("StageI", "Normal"), c("StageII", "Normal"),
                    c("StageIII+", "Normal"), c("StageII", "StageI"),
                    c("StageIII+", "StageI"), c("StageIII+", "StageII"))
comp_names <- c("I_vs_N", "II_vs_N", "IIIplus_vs_N", "II_vs_I", "IIIplus_vs_I", "IIIplus_vs_II")

n_reg <- nrow(bed); n_cmp <- length(comparisons)
pmat  <- matrix(NA_real_, n_reg, n_cmp, dimnames = list(NULL, comp_names))
mdmat <- matrix(NA_real_, n_reg, n_cmp, dimnames = list(NULL, comp_names))

grp_idx <- lapply(c("Normal", "StageI", "StageII", "StageIII+"),
                  function(g) which(grp == g))            # matrix column indices per group
names(grp_idx) <- c("Normal", "StageI", "StageII", "StageIII+")

testable <- which(bed$n_probes >= 1)
for (i in testable) {
  pr <- probes_by_region[[as.character(i)]]
  rv <- colMeans(M[pr, , drop = FALSE], na.rm = TRUE)     # per-sample region mean beta
  rv[is.nan(rv)] <- NA                                    # sample with all probes NA
  for (k in seq_len(n_cmp)) {
    v1 <- rv[grp_idx[[comparisons[[k]][1]]]]
    v2 <- rv[grp_idx[[comparisons[[k]][2]]]]
    v1 <- v1[!is.na(v1)]; v2 <- v2[!is.na(v2)]
    if (length(v1) >= MIN_N && length(v2) >= MIN_N) {
      pmat[i, k]  <- suppressWarnings(wilcox.test(v1, v2)$p.value)
      mdmat[i, k] <- median(v1) - median(v2)              # Group1 - Group2
    }
  }
}

# ---- 6. BH per comparison within DMR class; then bit calls ---------------
padjmat <- matrix(NA_real_, n_reg, n_cmp, dimnames = list(NULL, comp_names))
for (cls in c("Hyper", "Hypo")) {
  rows <- which(bed$label == cls)
  for (k in seq_len(n_cmp)) padjmat[rows, k] <- p.adjust(pmat[rows, k], method = "BH")
}

bitmat <- matrix(NA_integer_, n_reg, n_cmp, dimnames = list(NULL, comp_names))
hyper <- bed$label == "Hyper"; hypo <- bed$label == "Hypo"
sig <- padjmat < PADJ_CUT
# Hyper: score when Group1 higher; Hypo: score when Group1 lower
bitmat[hyper, ] <- ifelse(sig[hyper, ] & mdmat[hyper, ] >  MEDIAN_DIFF, 1L, 0L)
bitmat[hypo, ]  <- ifelse(sig[hypo, ]  & mdmat[hypo, ]  < -MEDIAN_DIFF, 1L, 0L)
bitmat[is.na(padjmat)] <- NA_integer_                     # untested comparison -> NA bit

# combined 6-bit code; NA bit -> "N"; fully untested region -> NA
code <- apply(bitmat, 1, function(b)
  if (all(is.na(b))) NA_character_ else paste(ifelse(is.na(b), "N", b), collapse = ""))

# ---- 7. Assemble & write -------------------------------------------------
out <- data.frame(bed[, c("chr", "start", "end", "label", "n_probes")],
                  code = code, stringsAsFactors = FALSE)
for (k in seq_len(n_cmp)) {
  out[[paste0("md_",   comp_names[k])]] <- round(mdmat[, k], 4)
  out[[paste0("padj_", comp_names[k])]] <- signif(padjmat[, k], 3)
  out[[paste0("bit_",  comp_names[k])]] <- bitmat[, k]
}
write.table(out[out$label == "Hyper", ], file.path(OUT, paste0("stage_DMR_", CANCER, "_Hyper.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(out[out$label == "Hypo", ], file.path(OUT, paste0("stage_DMR_", CANCER, "_Hypo.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(out, file.path(OUT, paste0("stage_DMR_", CANCER, "_all.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(cancer = CANCER, out = out, pmat = pmat, padjmat = padjmat, mdmat = mdmat,
             bitmat = bitmat, grp = grp, comparisons = comp_names),
        file.path(OUT, paste0("stage_DMR_", CANCER, "_result.rds")))

# ---- 8. Console summary --------------------------------------------------
summ <- function(cls) {
  m <- out$label == cls
  tested <- out[m & !is.na(out$code), ]
  cat(sprintf("\n=== %s %s: %d regions, %d testable (>=1 QC probe) ===\n",
              CANCER, cls, sum(m), nrow(tested)))
  cat("Top 6-bit codes (order = I_vs_N, II_vs_N, IIIplus_vs_N, II_vs_I, IIIplus_vs_I, IIIplus_vs_II):\n")
  print(head(sort(table(tested$code), decreasing = TRUE), 12))
  cat("Per-comparison # significant (bit = 1):\n")
  print(colSums(bitmat[m, , drop = FALSE] == 1, na.rm = TRUE))
}
summ("Hyper"); summ("Hypo")
cat("\nDone. Tables written to:", OUT, "\n")
