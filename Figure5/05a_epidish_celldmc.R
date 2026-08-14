#!/usr/bin/env Rscript
# 05a_epidish_celldmc.R  (env: CANCER, NCORES)
# Methylation-side symmetric validation of #2, on TCGA 450K (probe-level).
#   probe beta -> EpiDISH(centEpiFibIC) -> Epi/Fib/IC fractions
#              -> CellDMC(StageI tumour vs Normal, fractions) -> per-probe compartment-specific DM.
# "Epithelial (Epi) compartment DM" = the tumour/epithelial-INTRINSIC methylation change
# (the symmetric analog of RNA-side tumour-cell-intrinsic expression); IC/Fib DM = composition.
suppressMessages(library(EpiDISH))
CANCER <- Sys.getenv("CANCER", "LUAD")
NCORES <- as.integer(Sys.getenv("NCORES", "16"))
ROOT   <- path.expand("~/LungCancer"); SCA <- file.path(ROOT, "singleCell", "Analysis")
OUT    <- file.path(SCA, paste0("methyl_intrinsic_", CANCER)); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
message("== CANCER=", CANCER, " NCORES=", NCORES, " ==")

## ---- load probe beta + sample table + clinical --------------------------
load(file.path(ROOT, "Data", paste0("TCGA_", CANCER, ".RData")))   # clin, group, sampleT, MeM
load(file.path(ROOT, "Data", paste0(CANCER, ".RData")))            # object named <CANCER> = probe beta
beta <- get(CANCER)
stopifnot(all(colnames(beta) == rownames(sampleT)))

## ---- phenotype: StageI tumour (TP & stage3==StageI) vs Normal (NT) ------
clin1 <- clin[!duplicated(clin$PID), c("PID", "stage3")]
stage <- clin1$stage3[match(sampleT$PID, clin1$PID)]
is_normal <- sampleT$TypeID == "NT"
is_stage1 <- sampleT$TypeID == "TP" & !is.na(stage) & stage == "StageI"
keep  <- is_normal | is_stage1
pheno <- ifelse(is_normal[keep], 0L, 1L)          # 0 = Normal, 1 = StageI tumour
b <- beta[, keep, drop = FALSE]
message(sprintf("samples used: StageI tumour=%d, Normal=%d", sum(pheno == 1), sum(pheno == 0)))

## ---- NA handling: drop high-NA probes, mean-impute residual -------------
na_rate <- rowMeans(is.na(b))
b <- b[na_rate < 0.05, , drop = FALSE]
message(sprintf("probes kept (per-probe NA<5%%): %d of %d", nrow(b), length(na_rate)))
if (anyNA(b)) {                                   # vectorized mean-impute (row means)
  rmean <- rowMeans(b, na.rm = TRUE)
  ni <- which(is.na(b), arr.ind = TRUE)
  b[ni] <- rmean[ni[, 1]]
}
stopifnot(!anyNA(b))

## ---- EpiDISH -> Epi/Fib/IC fractions ------------------------------------
data(centEpiFibIC.m)
epi <- epidish(beta.m = b, ref.m = centEpiFibIC.m, method = "RPC")$estF
message("fraction medians: ", paste(sprintf("%s=%.2f", colnames(epi), apply(epi, 2, median)), collapse = "  "))
fr <- data.frame(sample = rownames(epi), pheno = pheno, round(epi, 4), check.names = FALSE)
write.csv(fr, file.path(OUT, paste0(CANCER, "_EpiFibIC_fractions.csv")), row.names = FALSE)

## ---- CellDMC -> per-probe compartment-specific DM -----------------------
message("running CellDMC on ", nrow(b), " probes x ", ncol(b), " samples (mc.cores=", NCORES, ") ...")
cdmc <- CellDMC(beta.m = b, pheno.v = pheno, frac.m = epi, mc.cores = NCORES)
saveRDS(cdmc, file.path(OUT, paste0(CANCER, "_CellDMC.rds")))    # save raw FIRST (protects the expensive compute)

## flatten per-probe: Estimate + p per compartment + overall DMC call
co  <- cdmc$coe                                   # named list per cell type: df(Estimate, SE, t, p)
res <- data.frame(probe = rownames(co[[1]]), stringsAsFactors = FALSE)
for (ct in names(co)) { res[[paste0(ct, "_est")]] <- co[[ct]]$Estimate; res[[paste0(ct, "_p")]] <- co[[ct]]$p }
res$DMC <- cdmc$dmct[, "DMC"]
write.table(res, file.path(OUT, paste0(CANCER, "_CellDMC_perprobe.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\ncompartment-specific significant DMCs (p<0.05):\n")
for (ct in names(co)) {
  sig <- co[[ct]]$p < 0.05
  cat(sprintf("  %-4s : sig=%d  hyper(+)=%d  hypo(-)=%d\n", ct, sum(sig, na.rm = TRUE),
              sum(sig & co[[ct]]$Estimate > 0, na.rm = TRUE), sum(sig & co[[ct]]$Estimate < 0, na.rm = TRUE)))
}
cat("DONE_CELLDMC\n")
