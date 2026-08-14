#!/usr/bin/env Rscript
# 26c: DESeq2 R-vs-NR per immune cell type on the GSE207422 Post-Tx pseudobulk,
# emitting logFC in the format 24c_secact_differential.py consumes.
#
# Only 4 responders vs 8 non-responders. The comparable contrast in GSE200996
# (11 vs 8) returned zero genes at padj<0.1 in T cells, so expect little here.
# The three positive-control sets are scored on each logFC vector for exactly
# that reason: with no DE genes, they are the only way to tell a contrast that
# carries real signal from one that does not.

suppressMessages({ library(DESeq2) })
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
DIR <- file.path(SCA, "ici_response", "gse207422_sc")

counts  <- as.matrix(read.delim(file.path(DIR, "pseudobulk_counts.tsv.gz"), row.names = 1,
                                check.names = FALSE))
coldata <- read.delim(file.path(DIR, "pseudobulk_coldata.tsv"), stringsAsFactors = FALSE)
rownames(coldata) <- coldata$group
coldata <- coldata[colnames(counts), ]
cat(sprintf("pseudobulk: %d genes x %d groups\n", nrow(counts), ncol(counts)))

POS <- list(CD8_infiltration = c("CD8A","CD8B","GZMK","CD3D","CD3E"),
            IFNg_Ayers       = c("IDO1","CXCL10","CXCL9","HLA-DRA","STAT1","IFNG"),
            proliferation    = c("MKI67","TOP2A","CCNB1","BIRC5","UBE2C","TPX2","NUSAP1","CENPF"))

all_res <- list(); pos_res <- list()
for (ct in unique(coldata$cell_type)) {
  cd <- coldata[coldata$cell_type == ct, ]
  cd$grp <- factor(cd$responder, levels = c("NR", "R"))
  cat(sprintf("\n=== %s: R=%d NR=%d ===\n", ct, sum(cd$grp == "R"), sum(cd$grp == "NR")))
  cnt <- counts[, cd$group, drop = FALSE]
  keep <- rowSums(cnt >= 10) >= max(2, floor(ncol(cnt) * 0.2))
  cnt <- cnt[keep, , drop = FALSE]
  if (nrow(cnt) < 1000) { cat("  too few genes, skip\n"); next }

  dds <- tryCatch(DESeq(DESeqDataSetFromMatrix(cnt, cd, ~ grp), quiet = TRUE),
                  error = function(e) NULL)
  if (is.null(dds)) { cat("  DESeq failed, skip\n"); next }
  # UNSHRUNK logFC on purpose. At 4 vs 8 apeglm collapses the whole vector to
  # ~zero (sd 0.02-0.09, and the CD8 control at +0.012), destroying the signal
  # SecAct needs to score. Unshrunk, the same control reads +0.233 (p=0.004 vs
  # background) and proliferation -1.081 (p=0.001) — both in the expected
  # direction and matching the bulk contrast. Low-count genes are already removed
  # by the rowSums(cnt >= 10) filter above, which is what shrinkage would guard.
  res <- results(dds, name = "grp_R_vs_NR")
  out <- data.frame(gene = rownames(res), log2FC = res$log2FoldChange, padj = res$padj,
                    cell_type = ct, contrast = "RvsNR", stringsAsFactors = FALSE)
  out <- out[is.finite(out$log2FC), ]
  cat(sprintf("  %d genes, %d with padj<0.1\n", nrow(out), sum(out$padj < 0.1, na.rm = TRUE)))

  # positive controls read directly off the logFC vector
  bg <- out$log2FC
  for (nm in names(POS)) {
    g <- intersect(POS[[nm]], out$gene)
    if (length(g) < 3) next
    v <- out$log2FC[out$gene %in% g]
    p <- suppressWarnings(wilcox.test(v, bg)$p.value)
    cat(sprintf("    [pos] %-17s n=%d mean logFC %+.3f (bg %+.3f) p=%.4f\n",
                nm, length(g), mean(v), mean(bg), p))
    pos_res[[length(pos_res) + 1]] <- data.frame(cell_type = ct, set = nm, n = length(g),
                                                 mean_logFC = mean(v), bg = mean(bg), p = p)
  }
  all_res[[length(all_res) + 1]] <- out
}

res <- do.call(rbind, all_res)
write.table(res, file.path(DIR, "deseq2_logFC.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, pos_res), file.path(DIR, "positive_controls.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== summary ===\n"); print(table(res$cell_type))
cat("\nwrote", file.path(DIR, "deseq2_logFC.tsv"), "\n")
