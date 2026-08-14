#!/usr/bin/env Rscript
# 32b_celltype_umap_boxplot.R
#  A  LuCA cell-type annotation UMAP (names in a side legend, nothing written on
#     the cells themselves)
#  B  per-cell-type boxplot of secreted-protein activity, one point per secreted
#     protein, grouped by HyperUp / HypoUp / silenced.
#
# B reuses the 08b_specificity_split.R analysis unchanged: the activity matrix is
# the pseudobulk SecAct output of 07b (each cell type contrasted tumour vs normal),
# and the sets are the double-intrinsic secreted genes. The dashed line is the
# median of the BACKGROUND secretome (all other proteins in the same matrix) --
# background is a reference line, not a fourth box.  Env: r46
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })

SCA <- path.expand("~/LungCancer/singleCell/Analysis")
OUT <- file.path(SCA, "percell"); FIG <- file.path(SCA, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

## ---- B: activity matrix + sets (identical to 08b) -----------------------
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
bg <- setdiff(rownames(act), unlist(sets))
cat(sprintf("sets: HyperUp=%d HypoUp=%d silenced=%d | background=%d | cell types=%d\n",
            length(sets$HyperUp), length(sets$HypoUp), length(sets$silenced), length(bg), ncol(act)))

d <- rbindlist(lapply(names(sets), function(s)
  data.table(set = s, protein = rep(sets[[s]], ncol(act)),
             cell_type = rep(colnames(act), each = length(sets[[s]])),
             z = as.vector(act[sets[[s]], , drop = FALSE]))))
bg_med <- median(act[bg, ], na.rm = TRUE)
ord <- d[set == "HypoUp", .(m = median(z, na.rm = TRUE)), by = cell_type][order(-m)]$cell_type
d[, cell_type := factor(cell_type, levels = ord)]
d[, set := factor(set, levels = c("HyperUp", "HypoUp", "silenced"))]
COL <- c(HyperUp = "#F4A582", HypoUp = "#B2182B", silenced = "#4393C3")

pB <- ggplot(d, aes(cell_type, z, fill = set)) +
  geom_hline(yintercept = bg_med, linetype = 2, colour = "grey40") +
  geom_boxplot(width = .72, outlier.shape = NA, alpha = .55, linewidth = .3,
               position = position_dodge(width = .8)) +
  geom_point(size = .55, alpha = .5, position = position_jitterdodge(jitter.width = .22, dodge.width = .8)) +
  scale_fill_manual(values = COL, name = NULL) +
  labs(title = "B  Secreted-protein activity in each microenvironment cell type (tumour vs normal)",
       subtitle = sprintf("one point = one secreted protein; dashed line = background secretome median (%.2f, n = %d proteins)",
                          bg_med, length(bg)),
       x = NULL, y = "SecAct activity z") +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 40, hjust = 1, size = 8),
        legend.position = "top", plot.title = element_text(size = 10.5),
        plot.subtitle = element_text(size = 8))

## ---- A: annotation UMAP, labels in a side legend ------------------------
u <- fread(file.path(OUT, "luca_umap_subsample.tsv"))
set.seed(1); u <- u[sample(.N)]
u[, cell_type := factor(cell_type, levels = sort(unique(cell_type)))]
pal <- setNames(colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(nlevels(u$cell_type)),
                levels(u$cell_type))
pA <- ggplot(u, aes(umap1, umap2, colour = cell_type)) +
  geom_point(size = .15, alpha = .7) +
  scale_colour_manual(values = pal, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.6, alpha = 1), ncol = 1)) +
  coord_equal() +
  labs(title = sprintf("A  LuCA cell types (%s cells)", format(nrow(u), big.mark = ",")),
       x = "UMAP 1", y = "UMAP 2") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        legend.text = element_text(size = 7.5), legend.key.height = unit(.36, "cm"),
        plot.title = element_text(size = 10.5))

ggsave(file.path(FIG, "LuCA_celltype_umap.pdf"), pA, width = 7.6, height = 5.4)
ggsave(file.path(FIG, "MEcelltype_setactivity_boxplot.pdf"), pB, width = 10.5, height = 4.6)
fig <- pA / pB + plot_layout(heights = c(1.15, 1))
ggsave(file.path(FIG, "LuCA_umap_setactivity.pdf"), fig, width = 11, height = 10)
ggsave(file.path(FIG, "LuCA_umap_setactivity.png"), fig, width = 11, height = 10, dpi = 150)

cat("\nmedian z per set per cell type (ordered by HypoUp):\n")
print(dcast(d[, .(med = round(median(z, na.rm = TRUE), 2)), by = .(cell_type, set)],
            cell_type ~ set, value.var = "med"), row.names = FALSE)
cat("\nsaved to", FIG, "\n")
