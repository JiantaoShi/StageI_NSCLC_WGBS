#!/usr/bin/env Rscript
# Stage 2 (R / conda env `r46`): BayesPrism deconvolution of TCGA bulk with the LuCA reference.
#
# Reference : Analysis/bayesprism_ref/{ref_counts.mtx, ref_genes.tsv, ref_cells.csv}
#             (from 01_prep_luca_reference.py; cells x genes RAW counts + type/state labels)
# Bulk      : Data/Firehose_Expression.RData -> Firehose_Expression[[CANCER]]
#             genes x samples, log2(RSEM+1); de-logged to RSEM count-scale + transposed to samples x genes.
# Output    : Analysis/bayesprism_<CANCER>/  prism.rds, fractions.csv, bp.rds, Z_tumor.csv
#
# Env knobs:  CANCER=LUAD|LUSC (default LUAD)   NCORES=<int> (default 16, keep <= half of machine cores)
#             RUN=1  -> actually call run.prism (HEAVY, minutes-hours). Unset -> stop after building the prism.
#
# WHY de-log: BayesPrism models count-like data; Firehose values are log2(RSEM+1). 2^x-1 recovers RSEM
#             (count-scale, non-integer). True raw counts would be ideal but Firehose only provides RSEM.

suppressWarnings(suppressMessages({ library(Matrix); library(BayesPrism) }))

CANCER <- Sys.getenv("CANCER", "LUAD")
NCORES <- as.integer(Sys.getenv("NCORES", "16"))
REFDIR <- path.expand("~/LungCancer/singleCell/Analysis/bayesprism_ref")
OUTDIR <- path.expand(file.path("~/LungCancer/singleCell/Analysis", paste0("bayesprism_", CANCER)))
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

## ---- reference: cells x genes raw counts + labels ----
ref <- as.matrix(Matrix::readMM(file.path(REFDIR, "ref_counts.mtx")))   # cells x genes
colnames(ref) <- readLines(file.path(REFDIR, "ref_genes.tsv"))
meta <- read.csv(file.path(REFDIR, "ref_cells.csv"), stringsAsFactors = FALSE)
rownames(ref) <- meta$barcode
cell.type.labels  <- meta$cell_type
cell.state.labels <- meta$cell_state
cat(sprintf("[ref] %d cells x %d genes | %d types | %d states\n",
            nrow(ref), ncol(ref), length(unique(cell.type.labels)), length(unique(cell.state.labels))))

## ---- TCGA bulk: samples x genes, de-logged to count-scale ----
load(path.expand("~/LungCancer/Data/Firehose_Expression.RData"))
stopifnot(CANCER %in% names(Firehose_Expression))
bulk <- t(2^Firehose_Expression[[CANCER]] - 1)        # samples x genes, RSEM count-scale
bulk[bulk < 0] <- 0
cat(sprintf("[bulk] %s: %d samples x %d genes (de-logged)\n", CANCER, nrow(bulk), ncol(bulk)))

## ---- gene cleanup (ribosomal / mito / sex / MALAT1) ----
ref.clean <- cleanup.genes(input = ref, input.type = "count.matrix", species = "hs",
                           gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"),
                           exp.cells = 5)
# Optional: restrict to protein-coding (uncomment if desired):
# ref.clean <- select.gene.type(ref.clean, gene.type = "protein_coding")
cat(sprintf("[cleanup] reference genes: %d -> %d\n", ncol(ref), ncol(ref.clean)))

## ---- build prism (key = malignant cell type so tumor heterogeneity is modeled per-sample) ----
KEY <- if ("Tumor cells" %in% cell.type.labels) "Tumor cells" else NULL
myPrism <- new.prism(reference = ref.clean, mixture = bulk, input.type = "count.matrix",
                     cell.type.labels = cell.type.labels, cell.state.labels = cell.state.labels,
                     key = KEY, outlier.cut = 0.01, outlier.fraction = 0.1)
saveRDS(myPrism, file.path(OUTDIR, "prism.rds"))
cat("[prism] built and saved prism.rds\n")

## ---- HEAVY: run.prism only when RUN=1 (confirm cores/RAM first) ----
if (Sys.getenv("RUN") != "1") {
  cat("[stop] prism ready. Set RUN=1 (and NCORES) to run.prism. Overlap genes:",
      length(intersect(colnames(ref.clean), colnames(bulk))), "\n")
  quit(save = "no")
}

cat(sprintf("[run] run.prism on %d cores ...\n", NCORES))
bp <- run.prism(prism = myPrism, n.cores = NCORES)
saveRDS(bp, file.path(OUTDIR, "bp.rds"))

## ---- outputs: fractions + tumor-cell-specific expression ----
theta <- get.fraction(bp = bp, which.theta = "final", state.or.type = "type")   # samples x cell types
write.csv(theta, file.path(OUTDIR, "fractions.csv"))
if (!is.null(KEY)) {
  Z <- get.exp(bp = bp, state.or.type = "type", cell.name = KEY)                 # samples x genes (tumor-specific)
  write.csv(Z, file.path(OUTDIR, "Z_tumor.csv"))
}
cat("[done] wrote fractions.csv / bp.rds", if (!is.null(KEY)) "/ Z_tumor.csv" else "", "to", OUTDIR, "\n")
