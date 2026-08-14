#!/usr/bin/env Rscript
# =============================================================================
# TCGA de novo DMR calling: Stage I tumour vs adjacent normal, 450K, DMRcate
# -----------------------------------------------------------------------------
# Unlike stage_DMR_wilcox_{LUAD,LUSC}.R (which tests pre-called metilene T-vs-N
# regions), this script calls DMRs DE NOVO from the 450K beta matrix for the
# Stage-I-vs-adjacent-normal contrast, using the array-native DMRcate workflow:
#   beta -> M-value -> limma moderated t (per CpG) -> Gaussian-kernel smoothing
#   -> agglomerated DMRs with region-level Stouffer / harmonic-mean FDR.
#
# Design choices (agreed):
#   * Case  = Stage I primary tumour (TypeID == "TP", stage3 == "StageI")
#   * Ctrl  = ALL adjacent-normal samples (TypeID == "NT")   [NORMAL_SET="all"]
#   * Model = ~ sex + group ; sex-adjusted to avoid chrX/Y confounding.
#   * Probes = RnBeads QC-pass (gr$QC, already excludes cross-reactive/SNP),
#              complete-case within the subset (NA is all-or-nothing on 450K).
#   * DMR params = DMRcate 450K defaults (lambda = 1000 bp, C = 2).
#   * A DMR is kept when HMFDR < HMFDR_CUT AND |meandiff| >= MEANDIFF, and is
#     labelled Hyper (meandiff > 0, tumour higher) / Hypo (meandiff < 0).
#
# LUAD / LUSC differ only in the CANCER line.  Conda env: r46
# =============================================================================

CANCER     <- "LUSC"          # <-- LUAD / LUSC switch
NORMAL_SET <- "all"           # "all" = every NT ; "matched" = NT from StageI patients
ADJUST_SEX <- TRUE            # add sex covariate to the design

# ---- tunables ----
FDR_CPG   <- 0.05             # per-CpG FDR used by cpg.annotate to seed regions
LAMBDA    <- 1000             # DMRcate Gaussian bandwidth (bp), 450K default
C_SCALE   <- 2                # DMRcate scaling factor, 450K default
HMFDR_CUT <- 0.05             # region-level harmonic-mean FDR cutoff
MEANDIFF  <- 0.10             # min |mean beta difference| to keep + label a DMR
BETA_CLIP <- 1e-4             # clip betas to [BETA_CLIP, 1-BETA_CLIP] before logit

suppressMessages({ library(GenomicRanges); library(DMRcate); library(limma) })

DATA <- path.expand("~/LungCancer/Data")
OUT  <- path.expand(file.path("~/LungCancer/Analysis", paste0("stageI_denovo_", CANCER)))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time()
msg <- function(...) message(sprintf("[%s] %s", CANCER, sprintf(...)))

# ---- 1. Load data --------------------------------------------------------
M  <- get(load(file.path(DATA, paste0(CANCER, ".RData"))))         # beta, probes x samples
pe <- new.env(); load(file.path(DATA, "RnBeads_450K_hg19_Probes_GR.RData"), envir = pe)
gr <- get(ls(pe)[1], pe)                                           # probe GRanges (hg19)
load(file.path(DATA, paste0("TCGA_", CANCER, ".RData")))          # -> clin, sampleT, ...

# ---- 2. Sample groups: StageI tumour vs adjacent normal ------------------
st <- sampleT[colnames(M), , drop = FALSE]
clin_u <- clin[!duplicated(clin$PID), c("PID", "stage3", "gender")]
st$stage3 <- clin_u$stage3[match(st$PID, clin_u$PID)]
st$sex    <- clin_u$gender[match(st$PID, clin_u$PID)]

grp <- rep(NA_character_, nrow(st))
grp[st$TypeID == "TP" & st$stage3 == "StageI"] <- "StageI"        # exact match only
if (NORMAL_SET == "matched") {
  grp[st$TypeID == "NT" & st$stage3 == "StageI"] <- "Normal"      # NT from StageI patients
} else {
  grp[st$TypeID == "NT"] <- "Normal"                             # all adjacent normal
}

keepS <- which(!is.na(grp))
if (ADJUST_SEX) keepS <- keepS[!is.na(st$sex[keepS])]            # drop unknown-sex samples
grp <- factor(grp[keepS], levels = c("Normal", "StageI"))       # Normal = reference
sex <- st$sex[keepS]
Ms  <- M[, keepS, drop = FALSE]
msg("Samples used: %d (Normal=%d, StageI=%d); sex-adjust=%s",
    length(grp), sum(grp == "Normal"), sum(grp == "StageI"), ADJUST_SEX)
if (ADJUST_SEX) { msg("Sex x group table:"); print(table(sex, grp)) }

# ---- 3. Probe filter: QC-pass + complete-case within the subset ----------
grQC  <- gr[gr$QC]
keepP <- intersect(rownames(Ms), names(grQC))
Ms    <- Ms[keepP, , drop = FALSE]
Ms    <- Ms[rowSums(is.na(Ms)) == 0, , drop = FALSE]            # DMRcate/limma need no NA
msg("Probes: QC-pass=%d, complete-case kept=%d", length(keepP), nrow(Ms))

# ---- 4. beta -> M-value --------------------------------------------------
Bc   <- pmin(pmax(Ms, BETA_CLIP), 1 - BETA_CLIP)
Mval <- log2(Bc / (1 - Bc))
rm(M, Ms, Bc); invisible(gc())

# ---- 5. Design & DMRcate -------------------------------------------------
design <- if (ADJUST_SEX) model.matrix(~ sex + grp) else model.matrix(~ grp)
coef   <- ncol(design)                                          # group term is last -> StageI vs Normal
msg("Design cols: %s ; coef=%d", paste(colnames(design), collapse = " | "), coef)

ann <- cpg.annotate(datatype = "array", object = Mval, what = "M",
                    arraytype = "450K", analysis.type = "differential",
                    design = design, coef = coef, fdr = FDR_CPG)
dmr <- dmrcate(ann, lambda = LAMBDA, C = C_SCALE)

# extractRanges needs the DMRcatedata hg19 resource (cached locally after 1st use);
# fall back to the DMResults slots (no gene names) if the ExperimentHub call fails.
res <- tryCatch(extractRanges(dmr, genome = "hg19"), error = function(e) {
  msg("extractRanges failed (%s); rebuilding coords from slots.", conditionMessage(e))
  g <- as(dmr@coord, "GRanges")
  mcols(g) <- DataFrame(no.cpgs = dmr@no.cpgs, min_smoothed_fdr = dmr@min_smoothed_fdr,
                        Stouffer = dmr@Stouffer, HMFDR = dmr@HMFDR, Fisher = dmr@Fisher,
                        maxdiff = dmr@maxdiff, meandiff = dmr@meandiff,
                        overlapping.genes = NA_character_)
  g
})
msg("Raw DMRs called: %d", length(res))

# ---- 6. Effect-size filter + Hyper/Hypo label ----------------------------
df <- as.data.frame(res, row.names = NULL)
df$label <- ifelse(df$meandiff >=  MEANDIFF, "Hyper",
             ifelse(df$meandiff <= -MEANDIFF, "Hypo", "NC"))     # tumour-vs-normal direction
df$pass  <- df$HMFDR < HMFDR_CUT & df$label != "NC"
sig <- df[df$pass, , drop = FALSE]
sig <- sig[order(-abs(sig$meandiff)), ]
msg("Passing DMRs (HMFDR<%.2g & |meandiff|>=%.2f): %d  (Hyper=%d, Hypo=%d)",
    HMFDR_CUT, MEANDIFF, nrow(sig), sum(sig$label == "Hyper"), sum(sig$label == "Hypo"))

# ---- 7. Write outputs ----------------------------------------------------
cols <- c("seqnames", "start", "end", "width", "no.cpgs", "min_smoothed_fdr",
          "Stouffer", "HMFDR", "Fisher", "maxdiff", "meandiff", "overlapping.genes",
          "label", "pass")
full <- df[, intersect(cols, colnames(df))]
write.table(full, file.path(OUT, paste0(CANCER, "_StageI_vs_Normal_DMRcate.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# BED of passing DMRs (0-based half-open, like the existing *_T_N_de_novo_DMR.bed)
bed <- data.frame(chr = as.character(sig$seqnames), start = sig$start - 1L, end = sig$end,
                  label = sig$label, no.cpgs = sig$no.cpgs,
                  meandiff = round(sig$meandiff, 4), HMFDR = signif(sig$HMFDR, 3),
                  genes = sig$overlapping.genes, stringsAsFactors = FALSE)
bedf <- file.path(DATA, "DMR", paste0(CANCER, "_StageI_N_de_novo_DMR.bed"))
write.table(bed, bedf, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

saveRDS(list(cancer = CANCER, normal_set = NORMAL_SET, adjust_sex = ADJUST_SEX,
             params = list(fdr_cpg = FDR_CPG, lambda = LAMBDA, C = C_SCALE,
                           hmfdr_cut = HMFDR_CUT, meandiff = MEANDIFF),
             n = table(grp), dmrs = res, table = df),
        file.path(OUT, paste0(CANCER, "_StageI_denovo_result.rds")))

# ---- 8. Summary ----------------------------------------------------------
cat(sprintf("\n=== %s Stage I de novo DMR (DMRcate) ===\n", CANCER))
cat(sprintf("Groups: Normal=%d, StageI=%d | probes=%d | raw DMRs=%d\n",
            sum(grp == "Normal"), sum(grp == "StageI"), nrow(Mval), length(res)))
cat(sprintf("Passing: %d  (Hyper=%d, Hypo=%d)\n",
            nrow(sig), sum(sig$label == "Hyper"), sum(sig$label == "Hypo")))
cat("Top 5 by |meandiff|:\n")
print(head(sig[, c("seqnames","start","end","no.cpgs","meandiff","HMFDR","label","overlapping.genes")], 5))
cat("\nOutputs:\n  ", file.path(OUT, paste0(CANCER, "_StageI_vs_Normal_DMRcate.tsv")),
    "\n  ", bedf, "\n  ", file.path(OUT, paste0(CANCER, "_StageI_denovo_result.rds")), "\n")
cat(sprintf("Elapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
