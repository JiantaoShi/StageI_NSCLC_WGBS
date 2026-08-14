#!/usr/bin/env Rscript
# =============================================================================
# Figure 6E: the treatment-naive microenvironment against the treated T cell.
#
# x  each HypoUp protein's mean SecAct activity over the 22 microenvironment
#    cell types of the LuCA atlas, the per-protein value of Figure 5D
# y  the same protein's SecAct activity in T cells, responders against
#    non-responders after neoadjuvant anti-PD-1 in GSE207422, the value of
#    Figure 6D
#
# Two cohorts, two platforms and two contrasts, so the correlation is not built
# in. The statistic is Spearman, the fitted line is least squares and is drawn
# only to guide the eye.
#
# LAMB3/LAMC2 and A2ML1/KRTDAP carry identical SecAct signatures and therefore
# fall on exactly the same point; their labels are merged so that the panel
# shows 20 marks for 22 proteins without appearing to lose two.
#
# This standalone version labels all 22 proteins and is kept as the readable
# reference. The panel that goes into the manuscript is rebuilt inside
# figure6_composite.R, where the panel is a third of a page wide and only the
# eight proteins leading the Figure 5D ranking are labelled. The scatter data
# written below feeds both.
# Env r46 (cairo_pdf for the minus and rho glyphs).
# =============================================================================
suppressMessages({ library(data.table); library(ggplot2); library(ggrepel) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
SC  <- file.path(SCA, "ici_response", "gse207422_sc")

SETCOL <- c(HypoUp = "#CC3311", HyperUp = "#E69F00", silenced = "#0072B2")
INK <- "#252525"

TH <- theme_bw(base_size = 8.5, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = .25),
        panel.border = element_rect(colour = "grey65", fill = NA, linewidth = .35),
        axis.text = element_text(size = 7, colour = "grey25"),
        axis.title = element_text(size = 7.8, colour = INK),
        plot.title = element_text(size = 8.5, face = "bold", colour = INK,
                                  margin = margin(b = 3)),
        plot.tag = element_text(size = 11, face = "bold", colour = INK),
        plot.tag.position = c(0, 1),
        plot.margin = margin(4, 4, 4, 4))

## ---- the two activity vectors ---------------------------------------------
act <- as.matrix(read.delim(file.path(SC, "protein_activity_bycelltype.tsv"),
                            row.names = 1, check.names = FALSE))
colnames(act) <- sub("\\|RvsNR$", "", colnames(act))
me <- as.matrix(read.csv(file.path(SCA, "secact_me", "me_secact_activity_matrix.csv"),
                         row.names = 1, check.names = FALSE))
di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
             stringsAsFactors = FALSE)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE")
di$is_secreted      <- di$is_secreted %in% c(TRUE, "TRUE")
genes <- intersect(unique(di$gene[di$grp == "Hypo->Up" & di$double_intrinsic & di$is_secreted]),
                   rownames(act))
genes <- intersect(genes, rownames(me))
stopifnot(length(genes) == 22)

d <- data.table(protein = genes,
                me_z = rowMeans(me[genes, , drop = FALSE]),
                tc_z = act[genes, "T cell"])

ct <- suppressWarnings(cor.test(d$me_z, d$tc_z, method = "spearman"))
rho <- unname(ct$estimate); pv <- ct$p.value
cat(sprintf("n = %d   Spearman rho = %.4f   P = %.5f\n", nrow(d), rho, pv))
fwrite(d[order(-me_z)], file.path(ANA, "Fig6E_activity_scatter.tsv"), sep = "\t")

# proteins sharing a SecAct signature land on one point; merge their labels
lab <- d[, .(label = paste(sort(protein), collapse = "/")), by = .(me_z, tc_z)]
cat(sprintf("distinct points: %d\n", nrow(lab)))

## ---- panel -----------------------------------------------------------------
xr <- range(d$me_z); yr <- range(d$tc_z)
xpad <- diff(xr) * .13; ypad <- diff(yr) * .13
ann <- sprintf("atop(Spearman~italic(rho)==%.3f, italic(P)==%.4f)", rho, pv)

pE <- ggplot(d, aes(me_z, tc_z)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey70", linewidth = .35) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey70", linewidth = .35) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "grey45", linewidth = .45, linetype = 5) +
  geom_point(shape = 21, size = 2.1, fill = SETCOL[["HypoUp"]], colour = INK,
             stroke = .35, alpha = .9) +
  geom_text_repel(data = lab, aes(me_z, tc_z, label = label), size = 2.05,
                  colour = INK, segment.colour = "grey60", segment.size = .25,
                  min.segment.length = .18, box.padding = .28, max.overlaps = Inf,
                  seed = 1) +
  annotate("text", x = xr[2] + xpad, y = yr[2] + ypad, label = ann, parse = TRUE,
           hjust = 1, vjust = 1, size = 2.35, colour = INK, lineheight = .95) +
  scale_x_continuous(limits = c(xr[1] - xpad, xr[2] + xpad)) +
  scale_y_continuous(limits = c(yr[1] - ypad, yr[2] + ypad)) +
  labs(x = "Untreated microenvironment activity z (Fig. 5D)",
       y = "T-cell activity z, R vs NR (Fig. 6D)", tag = "E",
       # not "baseline": panel A's baseline is GSE207422 pre-treatment, whereas
       # x here is the treatment-naive LuCA atlas, a different cohort entirely
       title = "Microenvironment against treated T cells") +
  TH

f <- file.path(FIG, "Figure6E_scatter.pdf")
ggsave(f, pE, width = 3.5, height = 3.2, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", f), pE, width = 3.5, height = 3.2, dpi = 400)
cat("saved", f, "\n")
