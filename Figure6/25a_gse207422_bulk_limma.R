#!/usr/bin/env Rscript
# 25a: differential expression for the GSE207422 baseline response contrast,
# in the same logFC format script 24c consumes.
#
# 24 PRE-TREATMENT NSCLC biopsies, 9 MPR/pCR vs 15 NMPR.
#
# limma-trend, not DESeq2: this matrix is log2 TPM, not counts (same situation as
# the TCGA Firehose data). Feeding already-logged data to DESeq2 would be wrong.
#
# Why this supersedes scripts 20 and 23: both scored each sample against the
# cohort mean, which is the reference mistake found and fixed in the TCGA work.
# A differential design needs no external reference at all — the contrast IS the
# reference — so it also sidesteps the fact that this cohort has no adjacent
# normal tissue.

suppressMessages({ library(limma); library(readxl) })
ROOT <- path.expand("~/LungCancer")
SCA  <- file.path(ROOT, "singleCell", "Analysis")
DAT  <- file.path(ROOT, "singleCell", "Data", "GSE207422")
OUT  <- file.path(SCA, "ici_response")

expr <- as.matrix(read.delim(file.path(DAT, "GSE207422_bulk_log2TPM.txt.gz"),
                             row.names = 1, check.names = FALSE))
meta <- as.data.frame(read_excel(file.path(DAT, "GSE207422_bulk_meta.xlsx")))
meta <- meta[!is.na(meta$Sample), ]
rownames(meta) <- meta$Sample
meta <- meta[colnames(expr), ]
stopifnot(all(grepl("^Pre", meta$Resource)))

resp <- grepl("MPR", meta$`Pathologic Response`) & !grepl("NMPR", meta$`Pathologic Response`)
cat(sprintf("%d pre-treatment samples: %d MPR/pCR vs %d NMPR\n",
            ncol(expr), sum(resp), sum(!resp)))

keep <- rowSums(expr > 0) >= 5 & apply(expr, 1, sd) > 0
expr <- expr[keep, ]
cat(sprintf("genes retained: %d\n", nrow(expr)))

grp <- factor(ifelse(resp, "R", "NR"), levels = c("NR", "R"))
design <- model.matrix(~ grp)
fit <- eBayes(lmFit(expr, design), trend = TRUE)
tt <- topTable(fit, coef = "grpR", number = Inf, sort.by = "none")

out <- data.frame(gene = rownames(tt), log2FC = tt$logFC, padj = tt$adj.P.Val,
                  cell_type = "bulk", contrast = "RvsNR", stringsAsFactors = FALSE)
out <- out[is.finite(out$log2FC), ]
cat(sprintf("logFC written for %d genes; %d with padj<0.1, %d with padj<0.25\n",
            nrow(out), sum(out$padj < 0.1, na.rm = TRUE), sum(out$padj < 0.25, na.rm = TRUE)))

write.table(out, file.path(OUT, "GSE207422_bulk_logFC.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", file.path(OUT, "GSE207422_bulk_logFC.tsv"), "\n")
