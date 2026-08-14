#!/usr/bin/env Rscript
# 32d_hypoup_gene_boxplot.R
# Gene-level view of the HypoUp set: one box per secreted protein, holding its
# activity across all 22 microenvironment cell types (one point = one cell type),
# ordered by median. Shows whether the set-level signal is carried by a few
# proteins or by the whole set.
#   dashed line  background secretome level (same definition as 32c)
#   asterisks    per-protein paired Wilcoxon vs the background value of the same
#                cell type, BH-adjusted over the proteins in the set
# Numbers come straight from the 08b activity matrix; nothing is recomputed. r46
suppressMessages({ library(data.table); library(ggplot2) })

SET <- Sys.getenv("SET", "HypoUp")                 # HypoUp | HyperUp | silenced
SCA <- path.expand("~/LungCancer/singleCell/Analysis"); FIG <- file.path(SCA, "figures")
act <- as.matrix(read.csv(file.path(SCA, "secact_me", "me_secact_activity_matrix.csv"),
                          row.names = 1, check.names = FALSE))
di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  transform(read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
                       stringsAsFactors = FALSE), cancer = ca)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE")
di$is_secreted      <- di$is_secreted %in% c(TRUE, "TRUE")
pick <- function(g) intersect(unique(di$gene[di$grp %in% g & di$double_intrinsic & di$is_secreted]),
                              rownames(act))
sets <- list(HyperUp = pick("Hyper->Up"), HypoUp = pick("Hypo->Up"),
             silenced = pick(c("Hyper->Dn", "Hypo->Dn")))
genes <- sets[[SET]]
bg    <- setdiff(rownames(act), unlist(sets))
bg_ct <- colMeans(act[bg, , drop = FALSE], na.rm = TRUE)   # background per cell type
bg_line <- mean(bg_ct)
cat(sprintf("%s: %d proteins x %d cell types | background level %.2f\n",
            SET, length(genes), ncol(act), bg_line))

d <- data.table(protein = rep(genes, ncol(act)),
                cell_type = rep(colnames(act), each = length(genes)),
                z = as.vector(act[genes, , drop = FALSE]))
d[, bg := bg_ct[cell_type]]

st <- d[, .(med = median(z), mean = mean(z), n_above_bg = sum(z > bg),
            p = wilcox.test(z, bg, paired = TRUE)$p.value), by = protein]
st[, fdr := p.adjust(p, "BH")][order(-med)]
st[, star := ifelse(fdr < 1e-3, "***", ifelse(fdr < 1e-2, "**", ifelse(fdr < .05, "*", "")))]
fwrite(st[order(-med)], file.path(SCA, "secact_me", sprintf("%s_pergene_vs_background.tsv", SET)), sep = "\t")
cat("\nper-protein summary (ordered by median):\n")
print(st[order(-med), .(protein, med = round(med, 2), n_above_bg, fdr = signif(fdr, 2), star)],
      row.names = FALSE)
cat(sprintf("\nproteins with median > background: %d/%d ; FDR<0.05: %d\n",
            sum(st$med > bg_line), nrow(st), sum(st$fdr < .05)))

ord <- st[order(-med)]$protein
d[, protein := factor(protein, levels = ord)]
st[, protein := factor(protein, levels = ord)]
ytop <- d[, max(z)] + diff(range(d$z)) * .04

p <- ggplot(d, aes(protein, z)) +
  geom_hline(yintercept = bg_line, linetype = 2, colour = "grey40") +
  geom_boxplot(width = .62, outlier.shape = NA, fill = "#B2182B", alpha = .5, linewidth = .35) +
  geom_jitter(width = .14, size = .8, alpha = .6) +
  geom_text(data = st, aes(protein, ytop, label = star), size = 3, vjust = 0) +
  labs(x = NULL, y = "SecAct activity z (one point = one cell type)",
       title = sprintf("%s secreted proteins, gene level (%d proteins x %d microenvironment cell types)",
                       SET, length(genes), ncol(act)),
       subtitle = sprintf("dashed line = background secretome (%.2f); asterisks = paired Wilcoxon vs background across cell types (BH): *** FDR<0.001, ** <0.01, * <0.05",
                          bg_line)) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5),
        plot.title = element_text(size = 10.5), plot.subtitle = element_text(size = 7.5))

ggsave(file.path(FIG, sprintf("MEcelltype_%s_pergene_boxplot.pdf", SET)), p, width = 8.6, height = 4.6)
ggsave(file.path(FIG, sprintf("MEcelltype_%s_pergene_boxplot.png", SET)), p, width = 8.6, height = 4.6, dpi = 150)
cat("\nsaved to", FIG, "\n")
