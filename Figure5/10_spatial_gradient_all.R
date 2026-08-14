#!/usr/bin/env Rscript
# 10_spatial_gradient_all.R  (env: NCORES)
# Full replication of the spatial paracrine-gradient test across all Visium sections, plus SHAM controls.
#   tumour runs : each T section (input) vs its patient's B sections (control)          -> expect HypoUp rho < 0
#   sham runs   : each patient's B1 (input) vs B2 (control), same pipeline               -> expect NO gradient
# Per-spot activity via bulk SecAct (is.singleSampleLevel=TRUE). Results appended incrementally.
suppressMessages({ library(rhdf5); library(Matrix); library(SecAct) })
NCORES <- as.integer(Sys.getenv("NCORES", "16"))
SP  <- path.expand("~/LungCancer/singleCell/Data/NSCLC_scST/spatial")
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
OUT <- file.path(SCA, "spatial_gradient"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
RES <- file.path(OUT, "all_sections_gradient.tsv"); BIN <- file.path(OUT, "all_sections_binned.tsv")

## ---- shared references ----
lu <- read.csv(file.path(SCA, "luca_epi_pseudobulk_cpm.csv"), stringsAsFactors = FALSE)
lu <- lu[lu$malignant_cpm > 20, ]; lu$lfc <- log2((lu$malignant_cpm + 1) / (lu$normal_epi_cpm + 1))
MALSIG <- head(lu$gene[order(-lu$lfc)], 100)
di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  transform(read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
                       stringsAsFactors = FALSE), cancer = ca)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE"); di$is_secreted <- di$is_secreted %in% c(TRUE, "TRUE")
SET <- list(HypoUp  = unique(di$gene[di$grp == "Hypo->Up"  & di$double_intrinsic & di$is_secreted]),
            HyperUp = unique(di$gene[di$grp == "Hyper->Up" & di$double_intrinsic & di$is_secreted]))

read10x <- function(sec, prefix = FALSE) {
  d <- h5read(file.path(SP, paste0(sec, "-filtered_feature_bc_matrix.h5")), "matrix")
  m <- sparseMatrix(i = as.integer(d$indices) + 1L, p = as.integer(d$indptr),
                    x = as.numeric(d$data), dims = as.integer(d$shape))
  rownames(m) <- as.character(d$features$name)
  colnames(m) <- if (prefix) paste0(sec, "|", as.character(d$barcodes)) else as.character(d$barcodes)
  rs <- Matrix::rowSums(m); m <- m[order(rownames(m), -rs), ]; m[!duplicated(rownames(m)), ]
}
l2cpm <- function(x) as.matrix(log2(sweep(x, 2, Matrix::colSums(x), "/") * 1e6 + 1))

run_one <- function(inp, ctrl, type, patient) {
  mt <- read10x(inp); mbs <- lapply(ctrl, read10x, prefix = TRUE)
  g <- Reduce(intersect, c(list(rownames(mt)), lapply(mbs, rownames)))
  mt <- mt[g, ]; mb <- do.call(cbind, lapply(mbs, function(x) x[g, ]))
  keep <- (Matrix::rowSums(mt > 0) + Matrix::rowSums(mb > 0)) >= 10
  mt <- mt[keep, ]; mb <- mb[keep, ]
  pos <- read.csv(file.path(SP, "extracted", inp, "tissue_positions_list.csv"), header = FALSE,
                  col.names = c("barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"))
  pos <- pos[match(colnames(mt), pos$barcode), ]
  sig <- intersect(MALSIG, rownames(mt))
  ln <- log1p(sweep(mt, 2, Matrix::colSums(mt), "/") * 1e4)
  pos$mal <- as.numeric(scale(Matrix::colMeans(ln[sig, , drop = FALSE])))
  pos$tumour <- pos$mal >= quantile(pos$mal, 0.75)
  tum <- as.matrix(pos[pos$tumour, c("pxl_row", "pxl_col")]); allp <- as.matrix(pos[, c("pxl_row", "pxl_col")])
  nn <- apply(allp, 1, function(p) sqrt(min(colSums((t(tum) - p)^2))))
  s <- allp[sample(nrow(allp), min(500, nrow(allp))), ]; d0 <- as.matrix(dist(s)); diag(d0) <- Inf
  pos$dist <- nn / median(apply(d0, 1, min))
  sa <- SecAct.activity.inference(inputProfile = l2cpm(mt), inputProfile_control = l2cpm(mb),
                                  is.singleSampleLevel = TRUE, ncores = NCORES)
  act <- sa$zscore
  sets <- lapply(SET, function(v) intersect(v, rownames(act)))
  sets$background <- setdiff(rownames(act), unlist(sets))
  for (nm in names(sets)) pos[[nm]] <- colMeans(act[sets[[nm]], , drop = FALSE])
  nt <- pos[!pos$tumour, ]
  res <- do.call(rbind, lapply(names(sets), function(nm) {
    ct <- suppressWarnings(cor.test(nt[[nm]], nt$dist, method = "spearman"))
    data.frame(patient = patient, section = inp, type = type, set = nm,
               rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3),
               n_nontumour = nrow(nt), n_spots = nrow(pos))
  }))
  pos$bin <- cut(pos$dist, c(-.1, .5, 1.5, 2.5, 3.5, 5, 7, 10, Inf),
                 labels = c("0", "1", "2", "3", "4-5", "6-7", "8-10", ">10"))
  bl <- do.call(rbind, lapply(names(sets), function(nm) {
    a <- aggregate(pos[[nm]], list(bin = pos$bin), mean)
    data.frame(patient = patient, section = inp, type = type, set = nm, bin = a$bin, mean_z = round(a$x, 3))
  }))
  list(res = res, bin = bl)
}

## ---- build run list from available sections ----
secs <- sub("-filtered_feature_bc_matrix.h5$", "", list.files(SP, pattern = "-filtered_feature_bc_matrix.h5$"))
secs <- grep("^P[0-9]+_[TB][0-9]+$", secs, value = TRUE)
pats <- unique(sub("_[TB][0-9]+$", "", secs))
runs <- list()
for (p in pats) {
  ts <- sort(grep(paste0("^", p, "_T"), secs, value = TRUE)); bs <- sort(grep(paste0("^", p, "_B"), secs, value = TRUE))
  if (length(bs) >= 1) for (tt in ts) runs[[length(runs) + 1]] <- list(inp = tt, ctrl = bs, type = "tumour", pat = p)
  if (length(bs) >= 2) runs[[length(runs) + 1]] <- list(inp = bs[1], ctrl = bs[2], type = "sham", pat = p)
}
cat("runs:", length(runs), "(tumour", sum(sapply(runs, function(r) r$type == "tumour")),
    ", sham", sum(sapply(runs, function(r) r$type == "sham")), ")\n")

first <- TRUE
for (k in seq_along(runs)) {
  r <- runs[[k]]
  cat(sprintf("\n[%d/%d] %s  input=%s  control=%s\n", k, length(runs), r$type, r$inp, paste(r$ctrl, collapse = "+")))
  t0 <- Sys.time()
  out <- tryCatch(run_one(r$inp, r$ctrl, r$type, r$pat),
                  error = function(e) { cat("  FAILED:", conditionMessage(e), "\n"); NULL })
  if (is.null(out)) next
  write.table(out$res, RES, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = first && !file.exists(RES), append = file.exists(RES))
  write.table(out$bin, BIN, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = first && !file.exists(BIN), append = file.exists(BIN))
  first <- FALSE
  cat(sprintf("  done in %.1f min | HypoUp rho=%.3f\n", as.numeric(difftime(Sys.time(), t0, units = "mins")),
              out$res$rho[out$res$set == "HypoUp"]))
}
cat("\nDONE_SPATIAL_ALL\n")
