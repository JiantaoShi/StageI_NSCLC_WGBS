#!/usr/bin/env Rscript
# 09b_spatial_gradient_optionB.R  (env: TSEC, BSEC, NCORES)
# Option B (no SpaCET): per-spot secreted-protein activity via the BULK SecAct function with
# is.singleSampleLevel=TRUE — tumour-section spots as inputProfile, matched background-section spots as control.
# Then: does HypoUp (epigenetically-activated) activity DECAY with distance from tumour regions?
# HyperUp (escaper) and background secretome are negative controls.
suppressMessages({ library(rhdf5); library(Matrix); library(SecAct); library(ggplot2) })
TSEC   <- Sys.getenv("TSEC", "P17_T1")
BSEC   <- strsplit(Sys.getenv("BSEC", "P17_B1,P17_B2"), ",")[[1]]
NCORES <- as.integer(Sys.getenv("NCORES", "16"))
SP  <- path.expand("~/LungCancer/singleCell/Data/NSCLC_scST/spatial")
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
OUT <- file.path(SCA, "spatial_gradient"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
message("== tumour=", TSEC, " control=", paste(BSEC, collapse = "+"), " ==")

read10x <- function(sec, prefix = FALSE) {
  d <- h5read(file.path(SP, paste0(sec, "-filtered_feature_bc_matrix.h5")), "matrix")
  m <- sparseMatrix(i = as.integer(d$indices) + 1L, p = as.integer(d$indptr),
                    x = as.numeric(d$data), dims = as.integer(d$shape))
  rownames(m) <- as.character(d$features$name)
  colnames(m) <- if (prefix) paste0(sec, "|", as.character(d$barcodes)) else as.character(d$barcodes)
  rs <- Matrix::rowSums(m); m <- m[order(rownames(m), -rs), ]; m[!duplicated(rownames(m)), ]
}
mt  <- read10x(TSEC)
mbs <- lapply(BSEC, read10x, prefix = TRUE)
g <- Reduce(intersect, c(list(rownames(mt)), lapply(mbs, rownames)))
mt <- mt[g, ]; mb <- do.call(cbind, lapply(mbs, function(x) x[g, ]))
keep <- (Matrix::rowSums(mt > 0) + Matrix::rowSums(mb > 0)) >= 10
mt <- mt[keep, ]; mb <- mb[keep, ]
cat("genes:", nrow(mt), "| tumour spots:", ncol(mt), "| control spots:", ncol(mb), "\n")

## coordinates for the tumour section
pos <- read.csv(file.path(SP, "extracted", TSEC, "tissue_positions_list.csv"), header = FALSE,
                col.names = c("barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"))
pos <- pos[match(colnames(mt), pos$barcode), ]

## malignant score (LuCA malignant vs normal-epithelium signature) -> tumour spots
lu <- read.csv(file.path(SCA, "luca_epi_pseudobulk_cpm.csv"), stringsAsFactors = FALSE)
lu <- lu[lu$malignant_cpm > 20, ]; lu$lfc <- log2((lu$malignant_cpm + 1) / (lu$normal_epi_cpm + 1))
sig <- intersect(head(lu$gene[order(-lu$lfc)], 100), rownames(mt))
ln <- log1p(sweep(mt, 2, Matrix::colSums(mt), "/") * 1e4)
pos$mal <- as.numeric(scale(Matrix::colMeans(ln[sig, , drop = FALSE])))
pos$tumour <- pos$mal >= quantile(pos$mal, 0.75)
cat("malignant-signature genes:", length(sig), "| tumour spots:", sum(pos$tumour), "/", nrow(pos), "\n")

## distance to nearest tumour spot (px -> spot units)
tum <- as.matrix(pos[pos$tumour, c("pxl_row", "pxl_col")]); allp <- as.matrix(pos[, c("pxl_row", "pxl_col")])
nn <- apply(allp, 1, function(p) sqrt(min(colSums((t(tum) - p)^2))))
s <- allp[sample(nrow(allp), min(500, nrow(allp))), ]; d0 <- as.matrix(dist(s)); diag(d0) <- Inf
spacing <- median(apply(d0, 1, min)); pos$dist <- nn / spacing
cat("spot spacing(px):", round(spacing, 1), "| dist range(spots):", paste(round(range(pos$dist), 1), collapse = "-"), "\n")

## ---- per-spot activity: bulk SecAct, single-sample level, matched control ----
l2 <- function(x) log2(sweep(x, 2, Matrix::colSums(x), "/") * 1e6 + 1)
t0 <- Sys.time()
sa <- SecAct.activity.inference(inputProfile = as.matrix(l2(mt)), inputProfile_control = as.matrix(l2(mb)),
                                is.singleSampleLevel = TRUE, ncores = NCORES)
cat("SecAct time:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
act <- sa$zscore
cat("activity dim:", paste(dim(act), collapse = " x "), "| cols head:", paste(head(colnames(act), 2), collapse = ","), "\n")
stopifnot(ncol(act) == ncol(mt))
saveRDS(list(act = act, pos = pos), file.path(OUT, paste0(TSEC, "_optionB.rds")))

## ---- gene sets + gradient ----
di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  transform(read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
                       stringsAsFactors = FALSE), cancer = ca)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE"); di$is_secreted <- di$is_secreted %in% c(TRUE, "TRUE")
pk <- function(gr) intersect(unique(di$gene[di$grp %in% gr & di$double_intrinsic & di$is_secreted]), rownames(act))
hypoUp <- pk("Hypo->Up"); hyperUp <- pk("Hyper->Up"); bgs <- setdiff(rownames(act), c(hypoUp, hyperUp))
cat("sets: HypoUp", length(hypoUp), "| HyperUp", length(hyperUp), "| background", length(bgs), "\n")
pos$HypoUp <- colMeans(act[hypoUp, , drop = FALSE]); pos$HyperUp <- colMeans(act[hyperUp, , drop = FALSE])
pos$background <- colMeans(act[bgs, , drop = FALSE])

nt <- pos[!pos$tumour, ]
res <- do.call(rbind, lapply(c("HypoUp", "HyperUp", "background"), function(s) {
  ct <- cor.test(nt[[s]], nt$dist, method = "spearman")
  data.frame(section = TSEC, set = s, rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3),
             n_nontumour_spots = nrow(nt))
}))
cat("\n=== gradient on NON-tumour spots (negative rho = activity decays away from tumour) ===\n")
print(res, row.names = FALSE)
write.table(res, file.path(OUT, paste0(TSEC, "_gradient_optionB.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

## binned means (incl. tumour spots at distance 0)
pos$bin <- cut(pos$dist, c(-.1, .5, 1.5, 2.5, 3.5, 5, 7, 10, Inf),
               labels = c("0", "1", "2", "3", "4-5", "6-7", "8-10", ">10"))
long <- do.call(rbind, lapply(c("HypoUp", "HyperUp", "background"),
                              function(s) data.frame(bin = pos$bin, set = s, z = pos[[s]])))
ag <- aggregate(z ~ bin + set, long, function(x) c(m = mean(x), se = sd(x) / sqrt(length(x))))
ag <- data.frame(bin = ag$bin, set = ag$set, m = ag$z[, "m"], se = ag$z[, "se"])
cat("\n=== binned mean activity by distance ===\n"); print(ag, row.names = FALSE)
write.table(ag, file.path(OUT, paste0(TSEC, "_binned_optionB.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
p <- ggplot(ag, aes(bin, m, colour = set, group = set)) + geom_line() + geom_point() +
  geom_errorbar(aes(ymin = m - se, ymax = m + se), width = .2) +
  labs(title = paste0(TSEC, " (control: ", paste(BSEC, collapse = "+"), "): secreted-protein activity vs distance from tumour"),
       x = "distance from nearest tumour spot (spot units)", y = "mean SecAct activity z", colour = NULL) + theme_bw()
ggsave(file.path(OUT, paste0(TSEC, "_gradient_optionB.png")), p, width = 8, height = 4.5, dpi = 150)
cat("DONE_SPATIAL_B\n")
