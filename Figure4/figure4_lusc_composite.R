#!/usr/bin/env Rscript
# =============================================================================
# Figure 4 (LUSC): three panels on one gene set -- promoters whose
# average methylation does not change in the tumour.
#
#   A  mean-methylation metaprofile over TSS+/-10kb, tumour vs adjacent normal,
#      showing the set really is flat        (StageI_noDMR_TSS_MMprofile.tsv)
#   B  odds of promoter dPDR High by expression class, NC as reference
#                                            (LUSC_PDR_fisher_strict02.tsv)
#   C  odds of promoter tumour-MHB overlap by expression class, NC as reference
#                                            (StageI_MHB_expr_fisher.tsv)
#
# B and C share one universe and one set of class sizes, so the two marks are
# read off the same genes; the assertion below enforces that. Panel A is drawn
# over the full strict set, which is slightly larger than B/C because it does
# not need the read-coverage filter -- stated in the figure caption.
#
# Self-contained on purpose: this is the final assembly script for the figure,
# so it repeats the forest code from forest_lusc_vsNC.R rather than depending
# on it. The artwork is sized to a 183-mm journal page width; the complete
# legend is kept in the manuscript rather than repeated inside the figure.
# =============================================================================
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
cc  <- "LUSC"
COL_TUM <- "#D55E00"; COL_NOR <- "#0072B2"          # panel A: tumour vs normal
COL_ENRICH <- "#D55E00"; COL_DEPLETE <- "#0072B2"   # panels B/C: OR > 1 vs OR < 1
COL_REF <- "#8C8C8C"; INK <- "#252525"
PROM_HALF <- 1000                                   # the window PDR and MHB are scored on
BASE <- 8.5

# ---- A: metaprofile --------------------------------------------------------
prof <- fread(file.path(FIG, "StageI_noDMR_TSS_MMprofile.tsv"))[cancer == cc]
n_prof <- prof$ngene[1]
pA <- ggplot(prof, aes(dist, MM, colour = cond)) +
  geom_vline(xintercept = c(-PROM_HALF, PROM_HALF), linetype = 2,
             colour = "grey55", linewidth = .3) +
  geom_line(linewidth = .55) +
  annotate("text", x = 0, y = 0.94, label = "Promoter (-1 to +1 kb)",
           size = 2.35, colour = "grey35") +
  scale_colour_manual(values = c(tumor = COL_TUM, normal = COL_NOR),
                      breaks = c("tumor", "normal"),
                      labels = c("tumour", "adjacent normal"), name = NULL) +
  scale_x_continuous(breaks = c(-10000, -5000, 0, 5000, 10000),
                     labels = c("-10", "-5", "TSS", "+5", "+10"),
                     expand = expansion(mult = c(.01, .01))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
  labs(x = "Distance from TSS (kb)", y = "Mean methylation",
       title = sprintf("Mean methylation at unchanged promoters (n = %s)",
                       formatC(n_prof, big.mark = ",", format = "d"))) +
  theme_bw(base_size = BASE, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = .25),
        panel.border = element_rect(colour = "grey65", fill = NA, linewidth = .35),
        legend.position = c(0.015, 0.04), legend.justification = c(0, 0),
        legend.background = element_blank(), legend.direction = "horizontal",
        legend.key.size = unit(.30, "cm"), legend.text = element_text(size = 7),
        legend.margin = margin(0, 0, 0, 0),
        axis.text = element_text(size = 7.2, colour = "grey25"),
        axis.title = element_text(size = 8, colour = INK),
        plot.title = element_text(size = 8.5, face = "bold", colour = INK,
                                  margin = margin(b = 3)),
        plot.margin = margin(4, 4, 4, 4))

# ---- B / C: forests --------------------------------------------------------
build <- function(up, dn, n_up, n_nc, n_dn) data.table(
  class = c("Up", "NC", "Dn"),
  lab   = c("Up-regulated", "NC", "Down-regulated"),
  n     = c(n_up, n_nc, n_dn),
  OR    = c(up$OR, 1, dn$OR),
  CI_lo = c(up$CI_lo, NA, dn$CI_lo),
  CI_hi = c(up$CI_hi, NA, dn$CI_hi),
  p     = c(up$p, NA, dn$p))

format_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 1e-3) {
    exponent <- floor(log10(p))
    mantissa <- p / 10^exponent
    sprintf("italic(P)==%.1f%%*%%10^{%d}", mantissa, exponent)
  } else {
    sprintf("italic(P)==%.3f", p)
  }
}

forest <- function(d, title, breaks, limits, tag, show_y = TRUE) {
  d <- copy(d)
  lv <- sprintf("%s (n = %s)", d$lab, formatC(d$n, big.mark = ",", format = "d"))
  d[, ylab := factor(lv, levels = rev(lv))]
  d[, col := fifelse(class == "NC", COL_REF, fifelse(OR > 1, COL_ENRICH, COL_DEPLETE))]
  d[, plab := vapply(p, format_p, character(1))]
  d[, phjust := fifelse(OR < 1, 0.90, 0.10)]
  ggplot(d, aes(OR, ylab, colour = col)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey60", linewidth = .4) +
    geom_errorbar(aes(xmin = CI_lo, xmax = CI_hi), orientation = "y",
                  width = .15, linewidth = .6, na.rm = TRUE) +
    geom_point(aes(shape = class == "NC", size = class == "NC"),
               fill = COL_REF, stroke = .3, na.rm = TRUE) +
    geom_text(aes(label = plab, hjust = phjust), vjust = -1.25,
              size = 2.45, parse = TRUE,
              na.rm = TRUE, show.legend = FALSE) +
    annotate("text", x = 1, y = 2, label = "reference", hjust = -0.18, size = 2.3,
             colour = "grey45") +
    scale_shape_manual(values = c(`FALSE` = 19, `TRUE` = 22), guide = "none") +
    scale_size_manual(values = c(`FALSE` = 3, `TRUE` = 2.6), guide = "none") +
    scale_colour_identity() +
    scale_x_log10(breaks = breaks, labels = format(breaks, drop0trailing = TRUE),
                  limits = limits, expand = c(0, 0)) +
    labs(x = "Odds ratio vs NC (log scale)", y = NULL, title = title, tag = tag) +
    theme_minimal(base_size = BASE, base_family = "sans") +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = .25),
          axis.text.y = if (show_y) element_text(size = 7.6, colour = INK, hjust = 0)
                        else element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.x = element_text(size = 7, colour = "grey25"),
          axis.title.x = element_text(size = 7.8, colour = INK, margin = margin(t = 3)),
          axis.line.x = element_line(colour = "grey65", linewidth = .3),
          plot.title = element_text(size = 8.5, face = "bold", colour = INK,
                                    margin = margin(b = 3, l = if (show_y) 0 else 10)),
          plot.tag = element_text(size = 11, face = "bold", colour = INK),
          plot.tag.position = c(0, 1),
          plot.margin = margin(5, 5, 4, if (show_y) 4 else 2))
}

pf <- fread(file.path(ANA, paste0("stageI_PDR_", cc), paste0(cc, "_PDR_fisher_strict02.tsv")))
pu <- pf[test == "Up|NC"]; pd <- pf[test == "Dn|NC"]
stopifnot(pu$High_NC == pd$High_NC, pu$Low_NC == pd$Low_NC)
d_pdr <- build(pu, pd, pu$High_ee + pu$Low_ee, pu$High_NC + pu$Low_NC, pd$High_ee + pd$Low_ee)

mf <- fread(file.path(ANA, "StageI_MHB_expr_fisher.tsv"))[
  cancer == cc & mhb_set == "tumour" & universe == "strict02_covered"]
mu <- mf[test == "Up|NC"]; md <- mf[test == "Dn|NC"]
stopifnot(mu$MHB_ref == md$MHB_ref, mu$noMHB_ref == md$noMHB_ref)
d_mhb <- build(mu, md, mu$MHB_case + mu$noMHB_case, mu$MHB_ref + mu$noMHB_ref,
               md$MHB_case + md$noMHB_case)
stopifnot(d_pdr$n == d_mhb$n)              # B and C must be scored on the same genes

pB <- forest(d_pdr, "High promoter PDR change (tumour - normal)",
             c(0.5, 0.7, 1, 1.5, 2, 3), c(0.45, 3.6), "B", TRUE)
pC <- forest(d_mhb, "Promoter overlaps a tumour MHB",
             c(0.4, 0.5, 0.7, 1), c(0.33, 1.5), "C", FALSE)

# ---- assemble --------------------------------------------------------------
pA <- pA + labs(tag = "A") +
  theme(plot.tag = element_text(size = 11, face = "bold", colour = INK),
        plot.tag.position = c(0, 1))

bottom <- (pB | pC) + plot_layout(widths = c(1.06, .94))
fig <- pA / bottom +
  plot_layout(heights = c(1.08, 1)) +
  plot_annotation(theme = theme(plot.margin = margin(5, 6, 5, 5)))

f <- file.path(FIG, "Figure4_LUSC.pdf")
ggsave(f, fig, width = 7.2, height = 4.75, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", f), fig, width = 7.2, height = 4.75, dpi = 400)
cat("saved", f, "\n")
print(rbind(cbind(panel = "B", d_pdr[, .(class, n, OR, CI_lo, CI_hi, p)]),
            cbind(panel = "C", d_mhb[, .(class, n, OR, CI_lo, CI_hi, p)])), row.names = FALSE)
