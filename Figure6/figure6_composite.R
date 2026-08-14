#!/usr/bin/env Rscript
# =============================================================================
# Figure 6: the methylation-driven secretome and response to checkpoint blockade,
# in GSE207422 (neoadjuvant pembrolizumab plus platinum chemotherapy).
#
#   A  bulk, BASELINE responders vs non-responders: where each set sits in the
#      SecAct activity ranking of the 1,170-protein secretome
#      (curves exported by 27b_gseapy_activity_gse207422.py, which must run
#       locally because gseapy is not installed on this machine)
#   B  the matched scRNA cohort: cell-type annotation
#      (26a_gse207422_annotate.py; coordinates exported by export_umap_gse207422.py)
#   C  scRNA, POST-treatment R vs NR: the HypoUp permutation test per cell type
#      (gse207422_sc_hypoup_null.R)
#   D  the same set opened up protein by protein in T cells
#      (gse207422_sc_hypoup_tcell_bar.R)
#   E  D against the treatment-naive microenvironment activity of Figure 5D
#      (28_fig6E_activity_scatter.R)
#
# A and C/D are different contrasts of the same trial: A is pre-treatment and
# predictive, C/D are post-treatment. The manuscript legend states this
# explicitly; they must not be read as one replicated result. E crosses cohorts
# as well: its x axis is the LuCA atlas, not this trial's baseline.
#
# B's 92,330 cells are rasterised (points only) and placed back with
# annotation_raster, so the axes and the side legend stay vector.
# Env r46 (cairo_pdf: the default pdf device cannot encode the minus glyph).
# =============================================================================
suppressMessages({ library(data.table); library(ggplot2); library(patchwork)
                   library(ggrepel) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
SC  <- file.path(SCA, "ici_response", "gse207422_sc")

SETCOL <- c(HypoUp = "#CC3311", HyperUp = "#E69F00", silenced = "#0072B2")
INK <- "#252525"
BASE <- 8.5

TH <- theme_bw(base_size = BASE, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = .25),
        panel.border = element_rect(colour = "grey65", fill = NA, linewidth = .35),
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
cur  <- fread(file.path(ANA, "gseapy_activity_running_ES.tsv"))
hit  <- fread(file.path(ANA, "gseapy_activity_hits.tsv"))
perm <- fread(file.path(ANA, "GSE207422_bulk_differential_activity.tsv"))[, .(set, emp_p, fdr)]
SETS <- c("HypoUp", "HyperUp", "silenced")
n <- nrow(cur)

es <- melt(cur, id.vars = c("rank", "activity_z"), measure.vars = SETS,
           variable.name = "set", value.name = "ES")
es[, set := factor(set, levels = SETS)]
hit[, set := factor(set, levels = SETS)]
setkey(perm, set)
lab <- perm[SETS][, .(set = factor(set, levels = SETS),
                      p = ifelse(emp_p < 1e-3, "< 0.001", sprintf("%.3f", emp_p)),
                      q = sprintf("%.3f", fdr))]

# rug rows sit below the curve panel, inside the same plot, one band per set
ES_LO <- min(es$ES); ES_HI <- max(es$ES)
BAND  <- (ES_HI - ES_LO) * 0.13                      # height of one rug band
GAP   <- (ES_HI - ES_LO) * 0.06
rug <- merge(hit, data.table(set = factor(SETS, levels = SETS),
                             y0 = ES_LO - GAP - BAND * seq_along(SETS),
                             y1 = ES_LO - GAP - BAND * (seq_along(SETS) - 1)), by = "set")
lab <- merge(lab, unique(rug[, .(set, y0, y1)]), by = "set")
lab[, ymid := (y0 + y1) / 2]

pA <- ggplot() +
  geom_ribbon(data = cur, aes(rank, ymin = 0, ymax = activity_z * (ES_HI / max(cur$activity_z))),
              fill = "grey88") +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = .35) +
  geom_line(data = es, aes(rank, ES, colour = set), linewidth = .7) +
  geom_segment(data = rug, aes(x = rank, xend = rank, y = y0, yend = y1, colour = set),
               linewidth = .35, alpha = .9) +
  geom_text(data = lab, aes(-0.012 * n, ymid, label = set, colour = set),
            hjust = 1, size = 2.45) +
  geom_text(data = lab, aes(1.02 * n, ymid, label = p), hjust = 0,
            size = 2.35, colour = INK) +
  geom_text(data = lab, aes(1.13 * n, ymid, label = q), hjust = 0,
            size = 2.35, colour = INK) +
  annotate("text", x = c(1.02, 1.13) * n, y = ES_HI, label = c("P", "FDR"),
           hjust = 0, size = 2.3, fontface = "bold", colour = "grey35") +
  scale_colour_manual(values = SETCOL, guide = "none") +
  scale_x_continuous(breaks = c(1, 250, 500, 750, 1000),
                     limits = c(-0.14 * n, 1.26 * n),
                     expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Activity rank (higher to lower in responders)",
       y = "Enrichment score", tag = "A",
       title = "Baseline bulk secretome ranking") +
  TH + theme(panel.border = element_blank(),
             panel.grid = element_blank(),
             axis.line.x = element_line(colour = "grey75", linewidth = .4),
             axis.line.y = element_line(colour = "grey75", linewidth = .4),
             plot.margin = margin(4, 4, 4, 4))

# =============================== B =========================================
u <- fread(file.path(SC, "umap_coords.tsv"))
set.seed(1); u <- u[sample(.N)]
u[, cell_type := factor(cell_type, levels = sort(unique(cell_type)))]
palB <- setNames(palette.colors(nlevels(u$cell_type), "Alphabet"), levels(u$cell_type))
rx <- range(u$umap1); ry <- range(u$umap2)
pad <- .02 * max(diff(rx), diff(ry)); rx <- rx + c(-pad, pad); ry <- ry + c(-pad, pad)

tmp <- tempfile(fileext = ".png")
ggsave(tmp,
       ggplot(u, aes(umap1, umap2, colour = cell_type)) +
         geom_point(size = .16, alpha = .75, show.legend = FALSE) +
         scale_colour_manual(values = palB) +
         scale_x_continuous(limits = rx, expand = c(0, 0)) +
         scale_y_continuous(limits = ry, expand = c(0, 0)) +
         theme_void() + theme(plot.margin = margin(0, 0, 0, 0), legend.position = "none"),
       width = 4.2, height = 4.2 * diff(ry) / diff(rx), dpi = 350,
       device = ragg::agg_png, bg = "transparent")
img <- png::readPNG(tmp)

pB <- ggplot(u[, .SD[1], by = cell_type], aes(umap1, umap2, colour = cell_type)) +
  annotation_raster(img, xmin = rx[1], xmax = rx[2], ymin = ry[1], ymax = ry[2],
                    interpolate = TRUE) +
  geom_point(alpha = 0) +
  scale_colour_manual(values = palB, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.9, alpha = 1),
                               ncol = 2, byrow = FALSE)) +
  scale_x_continuous(limits = rx, expand = c(0, 0)) +
  scale_y_continuous(limits = ry, expand = c(0, 0)) +
  coord_equal(expand = FALSE) +
  labs(x = "UMAP 1", y = "UMAP 2", tag = "B",
       title = sprintf("scRNA cohort (%s cells, %d cell types)",
                       format(nrow(u), big.mark = ","), nlevels(u$cell_type))) +
  TH + theme(panel.grid = element_blank(), axis.text = element_blank(),
             axis.ticks = element_blank(), legend.key.height = unit(.24, "cm"),
             legend.key.width = unit(.25, "cm"), legend.text = element_text(size = 6.1))

# =============================== C =========================================
NPERM <- 2000
act <- as.matrix(read.delim(file.path(SC, "protein_activity_bycelltype.tsv"),
                            row.names = 1, check.names = FALSE))
colnames(act) <- sub("\\|RvsNR$", "", colnames(act))
di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
             stringsAsFactors = FALSE)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE")
di$is_secreted      <- di$is_secreted %in% c(TRUE, "TRUE")
genes <- intersect(unique(di$gene[di$grp == "Hypo->Up" & di$double_intrinsic & di$is_secreted]),
                   rownames(act))
pubs <- as.data.table(read.delim(file.path(SC, "differential_activity.tsv")))[set == "HypoUp"]

set.seed(0)
resC <- rbindlist(lapply(colnames(act), function(ct) {
  z <- act[, ct]; z <- z[is.finite(z)]
  data.table(cell_type = ct, obs = median(z[genes]),
             null = list(replicate(NPERM, median(sample(z, length(genes))))),
             emp_p = pubs[cell_type == ct]$emp_p, fdr = pubs[cell_type == ct]$fdr)
}))
setorder(resC, obs)
LV <- resC$cell_type
nulls <- resC[, .(cell_type = factor(rep(cell_type, each = NPERM), levels = LV),
                  z = unlist(null))]
resC[, cell_type := factor(cell_type, levels = LV)]
resC[, ptxt := ifelse(emp_p < 1e-3, "<.001",
                      paste0("=", sub("^0", "", sprintf("%.3f", emp_p))))]
resC[, plab := sprintf("P%s\nFDR=%s", ptxt,
                       sub("^0", "", sprintf("%.2f", fdr)))]
ytopC <- max(nulls$z, resC$obs); yrngC <- diff(range(c(nulls$z, resC$obs)))

pC <- ggplot(nulls, aes(cell_type, z)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60", linewidth = .4) +
  geom_boxplot(width = .55, outlier.shape = NA, fill = "grey88", colour = "grey40",
               linewidth = .35) +
  geom_point(data = resC, aes(cell_type, obs), shape = 23, size = 2.8,
             fill = SETCOL[["HypoUp"]], colour = INK, stroke = .35) +
  geom_text(data = resC, aes(cell_type, ytopC + yrngC * .06, label = plab), size = 1.95,
            colour = INK, vjust = 0, lineheight = .93) +
  scale_y_continuous(expand = expansion(mult = c(.05, .22))) +
  labs(x = NULL, y = "Median activity z", tag = "C",
       title = "Post-treatment Hypo+Up activity") +
  TH + theme(panel.grid.major.x = element_blank(),
             axis.text.x = element_text(angle = 28, hjust = 1, size = 6.7),
             plot.margin = margin(4, 4, 4, 4))

# =============================== D =========================================
nulT <- as.data.table(read.delim(file.path(ANA, "GSE207422_sc_HypoUp_null_summary.tsv")))[
  cell_type == "T cell"]
dD <- data.table(protein = genes, z = act[genes, "T cell"])
setorder(dD, z)
dD[, protein := factor(protein, levels = protein)]

pD <- ggplot(dD, aes(protein, z)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = .3) +
  geom_col(fill = SETCOL[["HypoUp"]], alpha = .85, width = .72) +
  geom_hline(yintercept = nulT$null_median, linetype = 2, colour = "grey30", linewidth = .45) +
  annotate("text", x = nrow(dD) + .45, y = nulT$null_median, hjust = 1, vjust = -0.55,
           size = 2.3, colour = "grey30",
           label = sprintf("Random-set median %.2f", nulT$null_median)) +
  labs(x = NULL, y = "SecAct activity z", tag = "D",
       title = sprintf("T-cell Hypo+Up protein activity (set median %.2f)",
                       nulT$observed_median_z)) +
  # D now shares its row with E, so the labels tilt further and shrink a little
  TH + theme(panel.grid.major.x = element_blank(),
             axis.text.x = element_text(size = 5.8, angle = 45, hjust = 1))

# =============================== E =========================================
# x is Figure 5D's per-protein value, the mean over the 22 microenvironment cell
# types of the LuCA atlas; y is panel D. Different cohorts, platforms and
# contrasts, so the anticorrelation is not built in. Only the eight proteins
# that lead the Figure 5D ranking are labelled, the panel being too small to
# carry all 22; LAMB3/LAMC2 share a SecAct signature and one point.
me <- as.matrix(read.csv(file.path(SCA, "secact_me", "me_secact_activity_matrix.csv"),
                         row.names = 1, check.names = FALSE))
gE <- intersect(genes, rownames(me))
stopifnot(length(gE) == 22)
dE <- data.table(protein = gE, me_z = rowMeans(me[gE, , drop = FALSE]),
                 tc_z = act[gE, "T cell"])
ctE <- suppressWarnings(cor.test(dE$me_z, dE$tc_z, method = "spearman"))
dE[, rank_5D := frank(-me_z, ties.method = "min")]
labE <- dE[rank_5D <= 8, .(label = paste(sort(protein), collapse = "/")),
           by = .(me_z, tc_z)]
cat(sprintf("E: n=%d  Spearman rho=%.3f  P=%.4f  labelled marks=%d\n",
            nrow(dE), ctE$estimate, ctE$p.value, nrow(labE)))

xrE <- range(dE$me_z); yrE <- range(dE$tc_z)
xpE <- diff(xrE) * .12; ypE <- diff(yrE) * .12
annE <- sprintf("atop(Spearman~italic(rho)==%.3f, italic(P)==%.4f)",
                ctE$estimate, ctE$p.value)

pE <- ggplot(dE, aes(me_z, tc_z)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey70", linewidth = .3) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey70", linewidth = .3) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "grey45", linewidth = .4, linetype = 5) +
  geom_point(shape = 21, size = 1.5, fill = SETCOL[["HypoUp"]], colour = INK,
             stroke = .3, alpha = .9) +
  geom_text_repel(data = labE, aes(me_z, tc_z, label = label), size = 1.85,
                  colour = INK, segment.colour = "grey60", segment.size = .22,
                  min.segment.length = .15, box.padding = .42, point.padding = .22,
                  force = 6, force_pull = .4, max.iter = 20000, max.overlaps = Inf,
                  seed = 1) +
  # top right is the one empty corner: the cloud runs upper left to lower right
  annotate("text", x = xrE[2] + xpE, y = yrE[2] + ypE, label = annE, parse = TRUE,
           hjust = 1, vjust = 1, size = 2.05, colour = INK, lineheight = .95) +
  # extra room on the right: every labelled protein sits in the lower right, so
  # the labels are pushed outwards into whitespace rather than onto neighbours
  scale_x_continuous(limits = c(xrE[1] - xpE, xrE[2] + xpE * 1.5)) +
  scale_y_continuous(limits = c(yrE[1] - ypE * 1.3, yrE[2] + ypE)) +
  labs(x = "Microenvironment z (Fig. 5D)", y = "T-cell z, R vs NR", tag = "E",
       title = "Cross-cohort agreement") +
  # D's tilted labels set the height of the shared axis-title row, which would
  # otherwise strand E's x title half an inch below its own axis
  TH + theme(axis.text = element_text(size = 6.4),
             axis.title = element_text(size = 7.2),
             axis.title.x = element_text(size = 7.2, margin = margin(t = -13)))

# =============================== assemble ===================================
design <- c(area(1, 1, 1, 12),                     # A
            area(2, 1, 2, 5), area(2, 6, 2, 12),   # B | C
            area(3, 1, 3, 7), area(3, 8, 3, 12))   # D | E
fig <- pA + pB + pC + pD + pE +
  plot_layout(design = design, heights = c(1.05, 1.12, .90)) +
  plot_annotation(
    theme = theme(plot.margin = margin(5, 6, 5, 5)))

f <- file.path(FIG, "Figure6.pdf")
ggsave(f, fig, width = 7.2, height = 6.90, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", f), fig, width = 7.2, height = 6.90, dpi = 400)
unlink(tmp)
cat("saved", f, "\n")
