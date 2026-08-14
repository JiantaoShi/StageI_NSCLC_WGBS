#!/usr/bin/env Rscript
# =============================================================================
# Figure 3: four panels on the Hyper-promoter "escaper" genes.
#
#   A  promoter DMR x differential expression, six Fisher tests per cancer
#      (from stageI_forest_bubble.R)
#   B  FANTOM5 distal enhancers per gene, by DMR x DEG group
#      (from fantom_boxplot.R)
#   C  how that enhancer enrichment decays with distance from the TSS
#      (from fantom_window_plot.R)
#   D  LUAD super-enhancers vs typical enhancers, each sample tested separately
#      (from enh_summary_fig.R)
#
# Self-contained on purpose: this is the final assembly script, so it repeats
# each panel's plotting code rather than sourcing four scripts that would each
# re-save their own standalone figure. The panel scripts remain the reference
# for what the numbers mean; only presentation is changed here. The composite
# is sized to a 183-mm journal page width and leaves the full legend outside the
# artwork, where it belongs in the manuscript.
# Env r46 (cairo_pdf: the default pdf device cannot encode the en dash).
# =============================================================================
suppressMessages({ library(ggplot2); library(patchwork) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")

# Okabe-Ito-derived colours remain distinct in colour-vision deficiencies and
# reproduce cleanly in print.
RED <- "#D55E00"; BLUE <- "#0072B2"; PURPLE <- "#7B3294"; GREY <- "#A6A6A6"
INK <- "#252525"

TH <- theme_bw(base_size = 8.5, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = .25),
        panel.border = element_rect(colour = "grey65", fill = NA, linewidth = .35),
        strip.background = element_rect(fill = "#F1F1F1", colour = "grey70", linewidth = .3),
        strip.text = element_text(size = 8, face = "bold", colour = INK,
                                  margin = margin(2.5, 0, 2.5, 0)),
        axis.text = element_text(size = 7.2, colour = "grey25"),
        axis.title = element_text(size = 8, colour = INK),
        plot.title = element_text(size = 8.5, face = "bold", colour = INK,
                                  margin = margin(b = 3)),
        plot.tag = element_text(size = 11, face = "bold", colour = INK),
        plot.tag.position = c(0, 1),
        legend.title = element_text(size = 7.2, colour = INK),
        legend.text = element_text(size = 7),
        legend.key.size = unit(.30, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(4, 4, 4, 4))

# =============================== A =========================================
COL_A <- c("vs NC" = BLUE, "directional" = RED)

fish <- function(m, e, mlv, elv) {
  sub <- m %in% mlv & e %in% elv
  tab <- table(factor(m[sub], levels = mlv), factor(e[sub], levels = elv))
  ft  <- fisher.test(tab)
  data.frame(OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value)
}
spec <- list(
  list(type = "vs NC",       ml = c("Hyper","NC"), el = c("Dn","NC")),
  list(type = "vs NC",       ml = c("Hyper","NC"), el = c("Up","NC")),
  list(type = "vs NC",       ml = c("Hypo","NC"),  el = c("Up","NC")),
  list(type = "vs NC",       ml = c("Hypo","NC"),  el = c("Dn","NC")),
  list(type = "directional", ml = c("Hyper","NC"), el = c("Dn","Up")),
  list(type = "directional", ml = c("Hypo","NC"),  el = c("Up","Dn")))
NR <- length(spec)

buildA <- function(CANCER) {
  u <- readRDS(file.path(ANA, paste0("stageI_integration_", CANCER),
                         paste0(CANCER, "_integration_result.rds")))$universe
  m <- as.character(u$methyl); e <- as.character(u$expr)
  do.call(rbind, lapply(seq_along(spec), function(i) {
    t <- spec[[i]]
    data.frame(cancer = CANCER, row = NR - i + 1L, dmr = t$ml[1],
               tested = t$el[1], reference = t$el[2], type = t$type, fish(m, e, t$ml, t$el))
  }))
}
dA <- rbind(buildA("LUAD"), buildA("LUSC"))
dA$lor <- log2(dA$OR); dA$lor_lo <- log2(dA$lo); dA$lor_hi <- log2(dA$hi)
dA$type <- factor(dA$type, levels = names(COL_A))

# circle area proportional to log(-log10 P); non-significant drawn open at a
# fixed size so they read as "no effect", not as a vanishingly small bubble
sz <- function(p) log(-log10(p))
dA$sig <- dA$p < 0.05
dA$size_val <- ifelse(dA$sig, sz(dA$p), sz(1e-2))
leg_p <- c(1e-2, 1e-10, 1e-30, 1e-60)

YLIM <- c(0.30, NR + 1.0); YHEAD <- NR + 0.70; YRULE <- NR + 0.32
tabA <- dA[dA$cancer == "LUAD", c("row", "dmr", "tested", "reference")]
tabA$head <- "DEG"
X <- c(dmr = 1, tested = 2.15, reference = 3.35); XLIM <- c(0.55, 3.95)

pA_tab <- ggplot(tabA) +
  geom_vline(xintercept = mean(X[c("dmr","tested")]), linetype = 2,
             colour = "grey75", linewidth = .3) +
  geom_text(aes(X[["dmr"]],       row, label = dmr),       size = 2.45, colour = INK) +
  geom_text(aes(X[["tested"]],    row, label = tested),    size = 2.45, colour = INK) +
  geom_text(aes(X[["reference"]], row, label = reference), size = 2.45, colour = INK) +
  annotate("text", x = X, y = YHEAD, label = c("DMR", "tested", "reference"),
           size = 2.25, fontface = "bold", colour = "grey30") +
  annotate("segment", x = XLIM[1] + .05, xend = XLIM[2] - .05, y = YRULE, yend = YRULE,
           colour = "grey80", linewidth = .3) +
  facet_wrap(~ head) +                    # blank strip: matches the forest's strip height
  scale_x_continuous(limits = XLIM, expand = c(0, 0)) +
  scale_y_continuous(limits = YLIM, expand = c(0, 0)) +
  labs(x = NULL, y = NULL, tag = "A") +
  theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(size = 7.5, face = "bold", colour = "grey30",
                                  hjust = (mean(X[c("tested","reference")]) - XLIM[1]) / diff(XLIM),
                                  margin = margin(3, 0, 3, 0)),
        plot.tag = element_text(size = 11, face = "bold", colour = INK),
        plot.tag.position = c(0, 1), plot.margin = margin(4, 1, 4, 4))

pA_for <- ggplot(dA, aes(lor, row)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60", linewidth = .4) +
  geom_errorbar(aes(xmin = lor_lo, xmax = lor_hi, colour = type), orientation = "y",
                width = .18, linewidth = .6) +
  geom_point(data = dA[dA$sig, ], aes(size = size_val, fill = type),
             shape = 21, colour = "grey25", stroke = 0.3) +
  geom_point(data = dA[!dA$sig, ], aes(size = size_val, colour = type),
             shape = 21, fill = NA, stroke = 0.9) +
  facet_wrap(~ cancer) +
  scale_x_continuous(breaks = seq(0, 2.5, 0.5)) +
  scale_y_continuous(limits = YLIM, expand = c(0, 0)) +
  scale_size_area(max_size = 6.8, breaks = sz(leg_p),
                  labels = sprintf("%g", -log10(leg_p)), name = expression(-log[10](P))) +
  scale_fill_manual(values = COL_A, guide = "none") +
  scale_colour_manual(values = COL_A, guide = "none") +
  labs(x = expression(log[2]*"(odds ratio), 95% CI"), y = NULL) +
  guides(size = guide_legend(nrow = 1, title.position = "left",
                             override.aes = list(fill = "white", colour = INK))) +
  TH + theme(panel.grid.major.y = element_blank(), panel.spacing = unit(4, "pt"),
             axis.text.y = element_blank(), axis.ticks.y = element_blank(),
             legend.position = "top", legend.justification = "right",
             legend.key.width = unit(.32, "cm"),
             plot.margin = margin(0, 4, 4, 1))

# =============================== B =========================================
labB <- c(HyperUp = "Hyper+Up", HyperDn = "Hyper+Dn", HyperNC = "Hyper+NC", bgNC = "bg (NC)")
LEV  <- unname(labB)
COL_B <- setNames(c(RED, BLUE, PURPLE, GREY), LEV)
CMP <- list(c("HyperUp","HyperDn"), c("HyperDn","bgNC"), c("HyperUp","bgNC"))
YTOP <- 8.2; YSTEP <- 1.15; YMAX <- YTOP + YSTEP * length(CMP) + 0.6

format_p <- function(p) {
  if (p < 1e-3) {
    exponent <- floor(log10(p))
    mantissa <- p / 10^exponent
    sprintf("italic(P)==%.1f%%*%%10^{%d}", mantissa, exponent)
  } else {
    sprintf("italic(P)==%.3f", p)
  }
}

pts <- list(); mn <- list(); brk <- list()
for (cc in c("LUAD", "LUSC")) {
  g <- read.table(file.path(ANA, paste0("stageI_integration_", cc),
                            paste0(cc, "_FANTOM_distal_pergene.tsv")),
                  header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  v <- list(HyperUp = g$n_enh[g$methyl == "Hyper" & g$expr == "Up"],
            HyperDn = g$n_enh[g$methyl == "Hyper" & g$expr == "Dn"],
            HyperNC = g$n_enh[g$methyl == "Hyper" & g$expr == "NC"],
            bgNC    = g$n_enh[g$expr == "NC"])
  pts[[cc]] <- do.call(rbind, lapply(names(v), function(nm)
    data.frame(cancer = cc, group = unname(labB[nm]), n_enh = v[[nm]],
               stringsAsFactors = FALSE)))
  mn[[cc]] <- do.call(rbind, lapply(names(v), function(nm) {
    x <- v[[nm]]; m <- mean(x); se <- sd(x) / sqrt(length(x))
    data.frame(cancer = cc, group = unname(labB[nm]), mean = m,
               lo = m - 1.96*se, hi = m + 1.96*se,
               n = length(x), stringsAsFactors = FALSE) }))
  brk[[cc]] <- do.call(rbind, lapply(seq_along(CMP), function(i) {
    a <- CMP[[i]][1]; b <- CMP[[i]][2]
    p <- wilcox.test(v[[a]], v[[b]], alternative = "greater")$p.value
    data.frame(cancer = cc, x = match(labB[a], LEV), xend = match(labB[b], LEV),
               y = YTOP + (i-1)*YSTEP,
               txt = format_p(p),
               stringsAsFactors = FALSE) }))
}
pts <- do.call(rbind, pts); mnd <- do.call(rbind, mn); brd <- do.call(rbind, brk)
pts$group <- factor(pts$group, levels = LEV); mnd$group <- factor(mnd$group, levels = LEV)
brd$xmid <- (brd$x + brd$xend) / 2
TICK <- 0.22

pB <- ggplot(pts, aes(group, n_enh)) +
  geom_boxplot(aes(fill = group), width = 0.6, outlier.shape = NA,
               linewidth = 0.35, colour = INK, alpha = 0.68) +
  geom_jitter(data = pts[pts$group != "bg (NC)", ], aes(colour = group),
              width = 0.16, height = 0.12, size = 0.38, alpha = 0.35, show.legend = FALSE) +
  geom_errorbar(data = mnd, aes(y = mean, ymin = lo, ymax = hi), width = 0.16, linewidth = 0.45) +
  geom_point(data = mnd, aes(y = mean), shape = 23, size = 1.9, fill = "white", stroke = 0.5) +
  geom_text(data = mnd, aes(y = -0.75, label = sprintf("%.2f\n(n=%d)", mean, n)),
            size = 2.2, lineheight = 0.85, colour = "grey25") +
  geom_segment(data = brd, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.32, inherit.aes = FALSE) +
  geom_segment(data = brd, aes(x = x, xend = x, y = y, yend = y - TICK), linewidth = 0.32, inherit.aes = FALSE) +
  geom_segment(data = brd, aes(x = xend, xend = xend, y = y, yend = y - TICK), linewidth = 0.32, inherit.aes = FALSE) +
  geom_text(data = brd, aes(x = xmid, y = y + 0.12, label = txt), size = 2.15,
            vjust = 0, parse = TRUE, inherit.aes = FALSE) +
  facet_wrap(~ cancer) +
  scale_fill_manual(values = COL_B, guide = "none") +
  scale_colour_manual(values = COL_B, guide = "none") +
  scale_y_continuous(breaks = seq(0, 8, 2)) +
  coord_cartesian(ylim = c(-1.1, YMAX)) +
  labs(x = NULL, y = "FANTOM5 enhancers per gene", tag = "B",
       title = "Distal FANTOM5 enhancers near hypermethylated promoters") +
  TH + theme(panel.grid.major.x = element_blank(),
             axis.text.x = element_text(size = 7.1))

# =============================== C =========================================
dC <- read.table(file.path(ANA, "stageI_FANTOM_window_scan.tsv"), header = TRUE,
                 sep = "\t", stringsAsFactors = FALSE)
levC <- c("up 2-10kb","both 2-10kb","both 2-50kb","both 2-100kb","both 10-100kb")
dC$scheme <- factor(dC$scheme, levels = levC)
dC$sig <- ifelse(dC$wilcox_vs_bg < 0.05, "P < 0.05", "n.s.")
dC$upper <- ave(dC$fold_vs_bg, dC$scheme, FUN = function(x) x == max(x)) == 1

pC <- ggplot(dC, aes(scheme, fold_vs_bg, colour = cancer, group = cancer)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey60", linewidth = .4) +
  geom_line(linewidth = 0.55) +
  geom_point(aes(shape = sig), size = 2.2) +
  # the two lines nearly coincide (and cross) in the first two windows: within
  # each window the upper point is labelled above and the lower one below, which
  # keeps the numbers apart wherever the lines sit
  geom_text(aes(label = sprintf("%.2f", fold_vs_bg), vjust = ifelse(upper, -1.1, 1.9)),
            size = 2.2, show.legend = FALSE) +
  scale_shape_manual(values = c("P < 0.05" = 16, "n.s." = 1), name = NULL) +
  scale_colour_manual(values = c(LUAD = RED, LUSC = BLUE), name = NULL) +
  scale_x_discrete(labels = c("2-10\nupstream", "2-10", "2-50", "2-100", "10-100")) +
  scale_y_continuous(limits = c(0.75, 2.2)) +
  labs(x = "Distance from TSS (kb; both flanks unless noted)",
       y = "Fold enrichment vs background", tag = "C",
       title = "Enhancer enrichment is confined to 10 kb") +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  TH + theme(legend.position = "top", legend.box = "horizontal",
             axis.text.x = element_text(size = 6.6, lineheight = .9))

# =============================== D =========================================
dD <- read.table(file.path(ANA, "stageI_integration_LUAD", "LUAD_SE_typical_persample_hg19.tsv"),
                 header = TRUE, sep = "\t", stringsAsFactors = FALSE)
# A zero enrichment cannot be represented on a log axis; the same observation
# was implicitly dropped by ggplot in the original code, so make that explicit.
dD <- dD[is.finite(dD$effect) & dD$effect > 0, ]
dD$panel <- factor(ifelse(dD$feature == "super", "Super-enhancer (OR)",
                          "Typical enhancer (fold)"),
                   levels = c("Super-enhancer (OR)", "Typical enhancer (fold)"))
dD$cx <- factor(dD$contrast, levels = c("vs_bgNC","vs_HyperDn"),
                labels = c("vs bg (NC)", "vs Hyper+Dn"))

pD <- ggplot(dD, aes(cx, effect, fill = panel, colour = panel)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey60", linewidth = .4) +
  geom_boxplot(width = 0.52, outlier.shape = NA, alpha = 0.20,
               linewidth = 0.35, colour = INK) +
  geom_jitter(width = 0.11, size = 0.52, alpha = 0.46) +
  facet_wrap(~ panel, scales = "free_y") +
  scale_fill_manual(values = c("Super-enhancer (OR)" = RED,
                               "Typical enhancer (fold)" = BLUE), guide = "none") +
  scale_colour_manual(values = c("Super-enhancer (OR)" = RED,
                                 "Typical enhancer (fold)" = BLUE), guide = "none") +
  scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8, 16),
                labels = c("0.25", "0.5", "1", "2", "4", "8", "16")) +
  labs(x = NULL, y = "Per-sample enrichment (log scale)", tag = "D",
       title = "Per-sample enhancer enrichment in LUAD (n = 95)") +
  TH + theme(panel.grid.major.x = element_blank(),
             axis.text.x = element_text(size = 6.8))

# =============================== assemble ===================================
# a flat 9-column grid rather than nested patchworks, so every panel tag is
# placed against the same left edge and patchwork aligns all rows
design <- c(area(1, 1, 1, 2), area(1, 3, 1, 9),          # A: annotation table | forests
            area(2, 1, 2, 9),                            # B
            area(3, 1, 3, 4), area(3, 5, 3, 9))          # C | D
fig <- pA_tab + pA_for + pB + pC + pD +
  plot_layout(design = design, heights = c(1.02, 0.92, 0.82)) +
  plot_annotation(
    theme = theme(plot.margin = margin(5, 6, 5, 5)))

f <- file.path(FIG, "Figure3.pdf")
ggsave(f, fig, width = 7.2, height = 7.65, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", f), fig, width = 7.2, height = 7.65, dpi = 400)
cat("saved", f, "\n")
