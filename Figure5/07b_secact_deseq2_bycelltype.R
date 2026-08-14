#!/usr/bin/env Rscript
# 07b_secact_deseq2_bycelltype.R  (env: NCORES)
# Per microenvironment (ME) cell type in LuCA pseudobulk (tumour vs normal):
#   - SecAct.activity.inference (log2 CPM+1, is.singleSampleLevel=FALSE) -> secreted-protein ACTIVITY change z (res$zscore[,"Change"])
#   - limma-voom ligand EXPRESSION change (fast pseudobulk DE; ~300 samples/celltype makes DESeq2 slow) -> logFC + adj.P
# Paracrine test for tumour-activated secreted proteins (#1 Up double-intrinsic secreted):
#   in ME cells the ligand EXPRESSION is unchanged but SecAct ACTIVITY increases (they receive, don't produce).
suppressMessages({ library(edgeR); library(limma); library(SecAct); library(data.table) })
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
NCORES <- as.integer(Sys.getenv("NCORES", "16"))
OUT <- file.path(SCA, "secact_me"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

dt <- fread(file.path(SCA, "luca_pseudobulk_counts.tsv.gz"))
counts <- as.matrix(dt[, -1]); rownames(counts) <- dt[[1]]
col <- read.delim(file.path(SCA, "luca_pseudobulk_coldata.tsv"), stringsAsFactors = FALSE)
counts <- counts[, col$group]
message("pseudobulk: ", nrow(counts), " genes x ", ncol(counts), " groups")

## tumour-activated secreted proteins to test (Up double-intrinsic secreted, union LUAD+LUSC)
di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  transform(read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
                       stringsAsFactors = FALSE), cancer = ca)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE"); di$is_secreted <- di$is_secreted %in% c(TRUE, "TRUE")
up_sec     <- unique(di$gene[di$grp %in% c("Hypo->Up", "Hyper->Up") & di$double_intrinsic & di$is_secreted])
hypoUp_sec <- unique(di$gene[di$grp == "Hypo->Up" & di$double_intrinsic & di$is_secreted])
message("tumour-activated secreted to test: ", length(up_sec), " (Hypo->Up ", length(hypoUp_sec), ")")

ct_tab <- table(col$cell_type, col$condition)
cts <- setdiff(rownames(ct_tab)[ct_tab[, "tumor"] >= 5 & ct_tab[, "normal"] >= 5], c("Tumor cells", "other"))
message("ME cell types: ", paste(cts, collapse = ", "))

rows <- list(); act_full <- list()
for (ct in cts) {
  cd <- col[col$cell_type == ct, ]; cd$condition <- factor(cd$condition, levels = c("normal", "tumor"))
  cc <- counts[, cd$group, drop = FALSE]; cc <- cc[rowSums(cc) > 0, , drop = FALSE]
  des <- model.matrix(~condition, cd)
  ## ligand expression (limma-voom)
  de <- tryCatch({
    dge <- DGEList(round(cc)); dge <- dge[filterByExpr(dge, group = cd$condition), , keep.lib.sizes = FALSE]
    dge <- calcNormFactors(dge); v <- voom(dge, des)
    topTable(eBayes(lmFit(v, des)), coef = "conditiontumor", number = Inf, sort.by = "none")
  }, error = function(e) { message("voom fail ", ct, ": ", conditionMessage(e)); NULL })
  ## SecAct activity (log2 CPM+1)
  cpm <- log2(sweep(cc, 2, colSums(cc), "/") * 1e6 + 1)
  z <- tryCatch({
    sa <- SecAct.activity.inference(inputProfile = cpm[, cd$condition == "tumor", drop = FALSE],
                                    inputProfile_control = cpm[, cd$condition == "normal", drop = FALSE],
                                    is.singleSampleLevel = FALSE, ncores = NCORES)
    sa$zscore[, "Change"]
  }, error = function(e) { message("SecAct fail ", ct, ": ", conditionMessage(e)); NULL })
  if (!is.null(z)) act_full[[ct]] <- z
  for (g in up_sec) rows[[length(rows) + 1]] <- data.frame(cell_type = ct, secreted = g,
      activity_z = if (!is.null(z) && g %in% names(z)) round(z[g], 3) else NA,
      lig_log2FC = if (!is.null(de) && g %in% rownames(de)) round(de[g, "logFC"], 3) else NA,
      lig_adjP   = if (!is.null(de) && g %in% rownames(de)) signif(de[g, "adj.P.Val"], 3) else NA,
      in_hypoUp  = g %in% hypoUp_sec)
  message("done ", ct)
}
R <- do.call(rbind, rows)
R$paracrine <- !is.na(R$activity_z) & R$activity_z > 2 &
               (is.na(R$lig_adjP) | R$lig_adjP > 0.05 | abs(R$lig_log2FC) < 1)
write.table(R, file.path(OUT, "me_secreted_activity_vs_expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (length(act_full)) {
  common <- Reduce(intersect, lapply(act_full, names))
  af <- sapply(act_full, function(v) v[common]); rownames(af) <- common
  write.csv(round(af, 3), file.path(OUT, "me_secact_activity_matrix.csv"))
}
cat("\n=== paracrine hits (ME SecAct activity z>2 + ligand expression unchanged there) ===\n")
ph <- R[R$paracrine, ]; ph <- ph[order(-ph$activity_z), ]
print(head(ph, 40), row.names = FALSE)
cat("\nby cell type:\n"); print(sort(table(ph$cell_type), decreasing = TRUE))
cat("\nby secreted protein (n ME cell types responding):\n"); print(sort(table(ph$secreted), decreasing = TRUE))
cat("DONE_SECACT_ME\n")
