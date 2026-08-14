#!/usr/bin/env Rscript
# 08b_specificity_split.R
# Split the "activated" set by MECHANISM: Hypo->Up (epigenetic activation) vs Hyper->Up (escaper),
# so the paracrine signal can be attributed to the right mechanism. Silenced + background as controls.
suppressMessages({ library(ggplot2) })
SCA <- path.expand("~/LungCancer/singleCell/Analysis"); OUT <- file.path(SCA, "secact_me")
act <- as.matrix(read.csv(file.path(OUT, "me_secact_activity_matrix.csv"), row.names = 1, check.names = FALSE))

di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  transform(read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
                       stringsAsFactors = FALSE), cancer = ca)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE"); di$is_secreted <- di$is_secreted %in% c(TRUE, "TRUE")
pick <- function(g) intersect(unique(di$gene[di$grp %in% g & di$double_intrinsic & di$is_secreted]), rownames(act))
hypoUp  <- pick("Hypo->Up"); hyperUp <- pick("Hyper->Up"); silenced <- pick(c("Hyper->Dn", "Hypo->Dn"))
ov <- intersect(hypoUp, hyperUp)
bg <- setdiff(rownames(act), c(hypoUp, hyperUp, silenced))
cat(sprintf("sets: HypoUp=%d  HyperUp=%d  (overlap=%d: %s)  silenced=%d  background=%d\n",
            length(hypoUp), length(hyperUp), length(ov), paste(ov, collapse = ","), length(silenced), length(bg)))

## pooled medians + tests + permutation per set
sets <- list(HypoUp = hypoUp, HyperUp = hyperUp, silenced = silenced)
pb <- as.vector(act[bg, ])
set.seed(1); nperm <- 2000
cat("\n===== pooled over 22 ME cell types (background median = ", round(median(pb), 2), ") =====\n", sep = "")
summ <- do.call(rbind, lapply(names(sets), function(nm) {
  v <- as.vector(act[sets[[nm]], ])
  null <- replicate(nperm, median(as.vector(act[sample(rownames(act), length(sets[[nm]])), ])))
  data.frame(set = nm, n = length(sets[[nm]]), median_z = round(median(v), 2),
             p_vs_background = signif(wilcox.test(v, pb)$p.value, 3),
             perm_p_higher = signif((1 + sum(null >= median(v))) / (1 + nperm), 3),
             perm_p_lower  = signif((1 + sum(null <= median(v))) / (1 + nperm), 3))
}))
print(summ, row.names = FALSE)
write.table(summ, file.path(OUT, "specificity_split_pooled.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## per cell type: HypoUp vs HyperUp vs background
per <- do.call(rbind, lapply(colnames(act), function(ct) {
  h <- act[hypoUp, ct]; y <- act[hyperUp, ct]; b <- act[bg, ct]
  data.frame(cell_type = ct, med_HypoUp = round(median(h), 2), med_HyperUp = round(median(y), 2),
             med_bg = round(median(b), 2),
             p_HypoUp_vs_bg  = signif(wilcox.test(h, b)$p.value, 3),
             p_HyperUp_vs_bg = signif(wilcox.test(y, b)$p.value, 3))
}))
per <- per[order(-per$med_HypoUp), ]
cat("\n===== per ME cell type =====\n"); print(per, row.names = FALSE)
write.table(per, file.path(OUT, "specificity_split_by_celltype.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\ncell types with HypoUp > bg (p<0.05): %d/%d | HyperUp > bg: %d/%d\n",
            sum(per$p_HypoUp_vs_bg < 0.05 & per$med_HypoUp > per$med_bg), nrow(per),
            sum(per$p_HyperUp_vs_bg < 0.05 & per$med_HyperUp > per$med_bg), nrow(per)))

## plot
df <- rbind(data.frame(set = "silenced", z = as.vector(act[silenced, ])),
            data.frame(set = "background", z = pb),
            data.frame(set = "HyperUp\n(escaper)", z = as.vector(act[hyperUp, ])),
            data.frame(set = "HypoUp\n(epigenetic activation)", z = as.vector(act[hypoUp, ])))
df$set <- factor(df$set, c("silenced", "background", "HyperUp\n(escaper)", "HypoUp\n(epigenetic activation)"))
p <- ggplot(df, aes(set, z, fill = set)) + geom_boxplot(outlier.size = .2) + geom_hline(yintercept = 0, lty = 2) +
  scale_fill_manual(values = c("#2166ac", "grey80", "#f4a582", "#b2182b")) +
  labs(title = "Paracrine activity in tumour microenvironment, split by mechanism",
       x = NULL, y = "SecAct activity change z (tumour vs normal)") + theme_bw() + theme(legend.position = "none")
ggsave(file.path(OUT, "specificity_split_boxplot.png"), p, width = 7, height = 4.5, dpi = 150)
cat("DONE_SPECIFICITY_SPLIT\n")
