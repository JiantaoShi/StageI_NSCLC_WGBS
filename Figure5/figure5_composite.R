#!/usr/bin/env Rscript
# =============================================================================
# Figure 5: methylation-driven secreted proteins, from the bulk gene sets to the
# microenvironment and then to space.
#
#   A  secreted-protein enrichment across the four promoter-methyl x expression
#      groups                                    (from fourgroup_secreted_lollipop.R)
#   B  LuCA cell-type annotation UMAP            (from 32b_celltype_umap_boxplot.R)
#   C  set-level SecAct activity, one point per microenvironment cell type
#                                                (from 32c_setactivity_summary_boxplot.R)
#   D  the HypoUp set resolved to single proteins
#                                                (from 32d_hypoup_gene_boxplot.R)
#   E  activity vs distance from the (pseudo-)tumour, panel B of the spatial
#      figure                                    (from 11_spatial_figures.R)
#
# Self-contained on purpose: this is the final assembly script, so it repeats
# each panel's plotting code rather than sourcing five scripts that would each
# re-save their own standalone figure. Only presentation is changed here. The
# artwork is sized to a 183-mm journal page width, with the complete legend kept
# in the manuscript rather than repeated inside the figure.
#
# B's 150,000 cells are rasterised (points only, 350 dpi) and placed back with
# annotation_raster, so its axes, labels and legend stay vector and the figure
# does not carry a 150k-point scatter through the PDF.
# Env r46 (cairo_pdf: the default pdf device cannot encode the minus/rho glyphs).
# =============================================================================
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
GD  <- file.path(SCA, "spatial_gradient")

# The set palette is shared by C, D and E. A uses a continuous significance
# scale and B a 22-colour categorical palette, both with their own legends.
SETCOL <- c(HyperUp = "#E69F00", HypoUp = "#CC3311",
            silenced = "#0072B2", background = "#777777")
INK <- "#252525"

TH <- theme_bw(base_size = 8.5, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = .25),
        panel.border = element_rect(colour = "grey65", fill = NA, linewidth = .35),
        strip.background = element_rect(fill = "#F1F1F1", colour = "grey70", linewidth = .3),
        strip.text = element_text(size = 7.8, face = "bold", colour = INK,
                                  margin = margin(2.5, 0, 2.5, 0)),
        axis.text = element_text(size = 7, colour = "grey25"),
        axis.title = element_text(size = 7.8, colour = INK),
        plot.title = element_text(size = 8.5, face = "bold", colour = INK,
                                  margin = margin(b = 3)),
        plot.tag = element_text(size = 11, face = "bold", colour = INK),
        plot.tag.position = c(0, 1),
        legend.title = element_text(size = 7.2, colour = INK),
        legend.text = element_text(size = 6.8),
        legend.key.size = unit(.30, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(4, 4, 4, 4))

# =============================== A =========================================
S <- fread(file.path(ANA, "stageI_fourgroup_secreted_summary.tsv"))
GRP <- c("Hyper+Up", "Hyper+Dn", "Hypo+Up", "Hypo+Dn")
bgA <- S[!group %in% GRP, .(cancer, bg_pct = pct)]
dA  <- S[group %in% GRP]
dA[, group := factor(group, levels = rev(GRP))]
dA[, negLogP := -log10(p)][, lab := sprintf("%s  OR %.1f", sig, OR)]

pA <- ggplot(dA, aes(pct, group)) +
  geom_vline(data = bgA, aes(xintercept = bg_pct), linetype = 2, colour = "grey55") +
  geom_text(data = bgA, aes(x = bg_pct, y = "Hyper+Up", label = sprintf("bg (NC) %.1f%%", bg_pct)),
            inherit.aes = FALSE, hjust = -0.06, vjust = 0, nudge_y = 0.45,
            size = 2.15, colour = "grey40") +
  geom_segment(aes(x = 0, xend = pct, y = group, yend = group), colour = "grey60", linewidth = 0.45) +
  geom_point(aes(size = OR, fill = negLogP), shape = 21, colour = INK, stroke = 0.35) +
  geom_text(aes(label = lab), hjust = -0.26, size = 2.25, colour = INK) +
  facet_wrap(~ cancer) +
  scale_size(range = c(2.3, 6.8), breaks = c(2.5, 4, 5.5), name = "Odds ratio") +
  scale_fill_viridis_c(option = "plasma", direction = -1, end = 0.92,
                       name = expression(-log[10](P))) +
  scale_x_continuous(limits = c(0, max(dA$pct) * 1.34),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_y_discrete(expand = expansion(add = c(0.55, 0.95))) +
  coord_cartesian(clip = "off") +
  labs(x = "Secreted-protein genes (%)", y = NULL, tag = "A",
       title = "Secreted proteins across promoter-methylation and expression groups") +
  guides(fill = guide_colourbar(order = 1, direction = "horizontal",
                                barwidth = 2.2, barheight = .20,
                                title.position = "top"),
         size = guide_legend(order = 2, nrow = 1, title.position = "top")) +
  TH + theme(panel.grid.major.y = element_blank(),
             legend.position = "top", legend.box = "horizontal")

# =============================== B =========================================
u <- fread(file.path(SCA, "percell", "luca_umap_subsample.tsv"))
set.seed(1); u <- u[sample(.N)]
u[, cell_type := factor(cell_type, levels = sort(unique(cell_type)))]
pal <- setNames(palette.colors(nlevels(u$cell_type), "Alphabet"), levels(u$cell_type))
rx <- range(u$umap1); ry <- range(u$umap2)
pad <- 0.02 * max(diff(rx), diff(ry)); rx <- rx + c(-pad, pad); ry <- ry + c(-pad, pad)

# points only, no axes or legend -> PNG -> back in as a raster layer
tmp <- tempfile(fileext = ".png")
ggsave(tmp,
       ggplot(u, aes(umap1, umap2, colour = cell_type)) +
         geom_point(size = .12, alpha = .7, show.legend = FALSE) +
         scale_colour_manual(values = pal) +
         scale_x_continuous(limits = rx, expand = c(0, 0)) +
         scale_y_continuous(limits = ry, expand = c(0, 0)) +
         theme_void() + theme(plot.margin = margin(0, 0, 0, 0), legend.position = "none"),
       width = 4.5, height = 4.5 * diff(ry) / diff(rx), dpi = 350,
       device = ragg::agg_png, bg = "transparent")
img <- png::readPNG(tmp)

lgd <- u[, .SD[1], by = cell_type]            # one invisible point per type, to build the legend
pB <- ggplot(lgd, aes(umap1, umap2, colour = cell_type)) +
  annotation_raster(img, xmin = rx[1], xmax = rx[2], ymin = ry[1], ymax = ry[2],
                    interpolate = TRUE) +
  geom_point(alpha = 0) +
  scale_colour_manual(values = pal, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.8, alpha = 1), ncol = 2,
                               byrow = FALSE)) +
  scale_x_continuous(limits = rx, expand = c(0, 0)) +
  scale_y_continuous(limits = ry, expand = c(0, 0)) +
  coord_equal(expand = FALSE) +
  labs(x = "UMAP 1", y = "UMAP 2", tag = "B",
       title = sprintf("LuCA atlas (%s cells, 22 cell types)",
                       format(nrow(u), big.mark = ","))) +
  TH + theme(panel.grid = element_blank(), axis.text = element_blank(),
             axis.ticks = element_blank(), legend.text = element_text(size = 5.7),
             legend.key.height = unit(.22, "cm"), legend.key.width = unit(.24, "cm"))

# ============================ C and D shared data ===========================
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
sets$background <- setdiff(rownames(act), unlist(sets[1:3]))

# =============================== C =========================================
m  <- sapply(sets, function(g) colMeans(act[g, , drop = FALSE], na.rm = TRUE))
dC <- as.data.table(m, keep.rownames = "cell_type")
SETS <- c("HyperUp", "HypoUp", "silenced")
longC <- melt(dC, id.vars = "cell_type", measure.vars = SETS,
              variable.name = "set", value.name = "z")
longC[, set := factor(set, levels = SETS)]
bg_line <- mean(dC$background)

# paired across cell types: the sets share the same 22 cell types
cmp <- list(c("HypoUp","HyperUp"), c("HypoUp","silenced"), c("HyperUp","silenced"))
pv  <- sapply(cmp, function(k) wilcox.test(dC[[k[1]]], dC[[k[2]]], paired = TRUE)$p.value)
star <- function(p) ifelse(p < 1e-3, "***", ifelse(p < 1e-2, "**", ifelse(p < .05, "*", "ns")))
format_p <- function(p, prefix = "") {
  if (p < 1e-3) {
    exponent <- floor(log10(p))
    mantissa <- p / 10^exponent
    core <- sprintf("italic(P)==%.1f%%*%%10^{%d}", mantissa, exponent)
  } else {
    core <- sprintf("italic(P)==%.3f", p)
  }
  if (nzchar(prefix)) sprintf("'%s'~%s", prefix, core) else core
}
rngC <- range(longC$z); stepC <- diff(rngC) * 0.13
brC <- data.table(x = sapply(cmp, function(k) match(k[1], SETS)),
                  xend = sapply(cmp, function(k) match(k[2], SETS)),
                  y = max(rngC) + stepC * seq_along(cmp),
                  lab = vapply(seq_along(pv), function(i) format_p(pv[i]),
                               character(1)))
brC[, xmid := (x + xend) / 2]
tickC <- stepC * 0.18

pC <- ggplot(longC, aes(set, z, fill = set)) +
  geom_hline(yintercept = bg_line, linetype = 2, colour = "grey45") +
  geom_boxplot(width = .55, outlier.shape = NA, alpha = .48, linewidth = .35, colour = INK) +
  geom_jitter(width = .13, size = .85, alpha = .72) +
  geom_segment(data = brC, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = .32) +
  geom_segment(data = brC, aes(x = x, xend = x, y = y, yend = y - tickC), inherit.aes = FALSE, linewidth = .32) +
  geom_segment(data = brC, aes(x = xend, xend = xend, y = y, yend = y - tickC), inherit.aes = FALSE, linewidth = .32) +
  geom_text(data = brC, aes(x = xmid, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.35, size = 2.05, parse = TRUE) +
  scale_fill_manual(values = SETCOL, guide = "none") +
  scale_x_discrete(labels = c(HyperUp = "Hyper+Up", HypoUp = "Hypo+Up",
                              silenced = "Silenced")) +
  coord_cartesian(ylim = c(rngC[1] - stepC * .4, max(brC$y) + stepC * 1.1)) +
  labs(x = NULL, y = "Mean SecAct activity z", tag = "C",
       title = "Secretome activity by cell type") +
  TH + theme(panel.grid.major.x = element_blank(),
             axis.text.x = element_text(size = 6.5))

# =============================== D =========================================
genes <- sets$HypoUp
bg_ct <- colMeans(act[sets$background, , drop = FALSE], na.rm = TRUE)
dD <- data.table(protein = rep(genes, ncol(act)),
                 cell_type = rep(colnames(act), each = length(genes)),
                 z = as.vector(act[genes, , drop = FALSE]))
dD[, bg := bg_ct[cell_type]]
stD <- dD[, .(med = median(z), p = wilcox.test(z, bg, paired = TRUE)$p.value), by = protein]
stD[, fdr := p.adjust(p, "BH")]
stD[, star := ifelse(fdr < 1e-3, "***", ifelse(fdr < 1e-2, "**", ifelse(fdr < .05, "*", "")))]
ordD <- stD[order(-med)]$protein
dD[, protein := factor(protein, levels = ordD)]; stD[, protein := factor(protein, levels = ordD)]
ytopD <- dD[, max(z)] + diff(range(dD$z)) * .04

pD <- ggplot(dD, aes(protein, z)) +
  geom_hline(yintercept = bg_line, linetype = 2, colour = "grey45") +
  geom_boxplot(width = .62, outlier.shape = NA, fill = SETCOL[["HypoUp"]], alpha = .5,
               linewidth = .32, colour = INK) +
  geom_jitter(width = .14, size = .48, alpha = .50) +
  geom_text(data = stD, aes(protein, ytopD, label = star), size = 2.25, vjust = 0) +
  scale_y_continuous(expand = expansion(mult = c(.05, .13))) +
  labs(x = NULL, y = "SecAct activity z", tag = "D",
       title = sprintf("Hypo+Up proteins across cell types (%d proteins, %d cell types)",
                       length(genes), ncol(act))) +
  TH + theme(panel.grid.major.x = element_blank(),
             axis.text.x = element_text(angle = 50, hjust = 1, size = 6.1))

# =============================== E =========================================
b <- read.delim(file.path(GD, "all_sections_binned.tsv"))
b$bin <- factor(b$bin, c("0","1","2","3","4-5","6-7","8-10",">10"))
ag <- aggregate(mean_z ~ type + set + bin, b, function(x) c(m = mean(x), se = sd(x)/sqrt(length(x))))
ag <- data.frame(ag[, 1:3], m = ag$mean_z[, "m"], se = ag$mean_z[, "se"])
ag$type <- factor(ag$type, c("tumour", "sham"),
                  labels = c("Tumour sections", "Sham (adjacent normal)"))

pE <- ggplot(ag, aes(bin, m, colour = set, group = set)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60", linewidth = .4) +
  geom_line(linewidth = .5) +
  geom_point(size = 1.3) +
  geom_errorbar(aes(ymin = m - se, ymax = m + se), width = .18, linewidth = .4) +
  facet_wrap(~ type) +
  scale_colour_manual(values = SETCOL, name = NULL,
                      breaks = c("HypoUp", "HyperUp", "background"),
                      labels = c("Hypo+Up", "Hyper+Up", "Background")) +
  labs(x = "Distance from tumour (100-um spot units)",
       y = "Mean SecAct activity z", tag = "E",
       title = "Spatial decay of secretome activity") +
  TH + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0),
             legend.box.spacing = unit(2, "pt"))

# =============================== assemble ===================================
design <- c(area(1, 1, 1, 12),                    # A
            area(2, 1, 2, 7), area(2, 8, 2, 12),  # B | C
            area(3, 1, 3, 12),                    # D
            area(4, 1, 4, 12))                    # E
fig <- pA + pB + pC + pD + pE +
  # Keep A-C at their previous physical height and increase D and E by 15%.
  plot_layout(design = design, heights = c(1.02, 1.30, 1.058, 1.173)) +
  plot_annotation(
    theme = theme(plot.margin = margin(5, 6, 5, 5)))

f <- file.path(FIG, "Figure5.pdf")
ggsave(f, fig, width = 7.2, height = 9.19, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", f), fig, width = 7.2, height = 9.19, dpi = 400)
unlink(tmp)
cat("saved", f, "\n")
