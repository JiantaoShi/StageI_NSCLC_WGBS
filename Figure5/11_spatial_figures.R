#!/usr/bin/env Rscript
# 11_spatial_figures.R
# Manuscript figure for the spatial paracrine test.
#  A: background-corrected gradient Delta-rho (HypoUp - background) per section, tumour vs sham   [the key stat]
#  B: binned activity-vs-distance decay curves, averaged over tumour sections and over sham sections
#  C/D: spatial maps of per-spot HypoUp activity for a representative tumour section and a sham section
suppressMessages({ library(ggplot2); library(patchwork) })
SCA <- path.expand("~/LungCancer/singleCell/Analysis")
GD  <- file.path(SCA, "spatial_gradient")
TUM_SEC <- Sys.getenv("TUM_SEC", "P11_T1"); SHAM_SEC <- Sys.getenv("SHAM_SEC", "P17_B1")

## ---- gene sets (to recompute per-spot set means from saved activity) ----
di <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(ca)
  transform(read.delim(file.path(SCA, "double_intrinsic", paste0(ca, "_double_intrinsic_pergene.tsv")),
                       stringsAsFactors = FALSE), cancer = ca)))
di$double_intrinsic <- di$double_intrinsic %in% c(TRUE, "TRUE"); di$is_secreted <- di$is_secreted %in% c(TRUE, "TRUE")
gset <- list(HypoUp  = unique(di$gene[di$grp == "Hypo->Up"  & di$double_intrinsic & di$is_secreted]),
             HyperUp = unique(di$gene[di$grp == "Hyper->Up" & di$double_intrinsic & di$is_secreted]))

## ---- A: Delta-rho tumour vs sham ----
d <- read.delim(file.path(GD, "all_sections_gradient.tsv"))
w <- reshape(d[, c("patient", "section", "type", "set", "rho")],
             idvar = c("patient", "section", "type"), timevar = "set", direction = "wide")
names(w) <- sub("^rho\\.", "", names(w))
## both sets are shown against the same within-section background, so HyperUp
## acts as the negative-control set inside the main statistic panel
wl <- do.call(rbind, lapply(c("HypoUp", "HyperUp"), function(s)
  data.frame(w[, c("patient", "section", "type")], set = s, d_bg = w[[s]] - w$background)))
wl$type <- factor(wl$type, c("sham", "tumour")); wl$set <- factor(wl$set, c("HypoUp", "HyperUp"))
pv <- sapply(levels(wl$set), function(s)
  wilcox.test(d_bg ~ type, data = wl[wl$set == s, ])$p.value)
pdat <- data.frame(set = factor(levels(wl$set), levels(wl$set)),
                   lab = sprintf("p = %.2g", pv), y = max(wl$d_bg) + .12)
pA <- ggplot(wl, aes(set, d_bg, fill = type)) +
  geom_hline(yintercept = 0, lty = 2, colour = "grey50") +
  geom_boxplot(width = .6, outlier.shape = NA, alpha = .5,
               position = position_dodge(width = .7)) +
  geom_point(size = 1.7, alpha = .85,
             position = position_jitterdodge(jitter.width = .16, dodge.width = .7)) +
  geom_text(data = pdat, aes(set, y, label = lab), inherit.aes = FALSE, size = 3.4) +
  scale_fill_manual(values = c(sham = "grey70", tumour = "#b2182b"), name = NULL) +
  labs(title = "A  Background-corrected spatial gradient", x = NULL,
       y = expression(Delta*rho~"(set - background)")) +
  theme_bw() + theme(legend.position = "top")

## ---- B: decay curves averaged across sections ----
b <- read.delim(file.path(GD, "all_sections_binned.tsv"))
b$bin <- factor(b$bin, c("0", "1", "2", "3", "4-5", "6-7", "8-10", ">10"))
ag <- aggregate(mean_z ~ type + set + bin, b, function(x) c(m = mean(x), se = sd(x) / sqrt(length(x))))
ag <- data.frame(ag[, 1:3], m = ag$mean_z[, "m"], se = ag$mean_z[, "se"])
ag$type <- factor(ag$type, c("tumour", "sham"), labels = c("tumour sections", "sham (adjacent-normal)"))
pB <- ggplot(ag, aes(bin, m, colour = set, group = set)) +
  geom_hline(yintercept = 0, lty = 2, colour = "grey60") +
  geom_line() + geom_point(size = 1.4) +
  geom_errorbar(aes(ymin = m - se, ymax = m + se), width = .18) +
  facet_wrap(~type) +
  scale_colour_manual(values = c(HypoUp = "#b2182b", HyperUp = "#f4a582", background = "grey45")) +
  labs(title = "B  Activity vs distance from (pseudo-)tumour", x = "distance (spot units, 1 spot = 100 um)",
       y = "mean SecAct activity z", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom", axis.text.x = element_text(size = 7))

## ---- C/D: spatial maps ----
load_spatial <- function(sec) {
  f <- file.path(GD, paste0(sec, "_optionB.rds"))
  if (!file.exists(f)) return(NULL)
  o <- readRDS(f); pos <- o$pos
  pos$HypoUp <- colMeans(o$act[intersect(gset$HypoUp, rownames(o$act)), , drop = FALSE])
  pos
}
sC <- load_spatial(TUM_SEC); sD <- load_spatial(SHAM_SEC)
## SHARED colour scale across C and D so the comparison is honest (sham must look as weak as it is)
lim <- quantile(c(sC$HypoUp, sD$HypoUp), c(.02, .98), na.rm = TRUE)
spatial_panel <- function(pos, sec, tag, ttl) {
  if (is.null(pos)) return(ggplot() + labs(title = paste(tag, ttl, "(rds missing)")) + theme_void())
  ggplot(pos, aes(pxl_col, -pxl_row)) +
    geom_point(aes(colour = pmin(pmax(HypoUp, lim[1]), lim[2])), size = .9) +
    geom_point(data = pos[pos$tumour, ], shape = 21, colour = "black", fill = NA, size = 1.5, stroke = .25) +
    scale_colour_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                           limits = lim, name = "HypoUp\nactivity z") +
    coord_equal() + labs(title = paste(tag, ttl, "-", sec), x = NULL, y = NULL) +
    theme_void() + theme(legend.key.height = unit(.4, "cm"), plot.title = element_text(size = 10))
}
pC <- spatial_panel(sC, TUM_SEC,  "C", "tumour section")
pD <- spatial_panel(sD, SHAM_SEC, "D", "sham (adjacent-normal)")

fig <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1.15))
ggsave(file.path(GD, "Figure_spatial_paracrine.png"), fig, width = 13, height = 9.5, dpi = 200)
pdf_ok <- tryCatch({ ggsave(file.path(GD, "Figure_spatial_paracrine.pdf"), fig, width = 13, height = 9.5,
                            device = cairo_pdf); TRUE },
                   error = function(e) tryCatch({ ggsave(file.path(GD, "Figure_spatial_paracrine.pdf"), fig,
                            width = 13, height = 9.5); TRUE }, error = function(e2) FALSE))
cat("wrote PNG", if (pdf_ok) "+ PDF (vector)" else "(PDF FAILED)", "->", GD, "\n")
for (s in levels(wl$set)) {
  x <- wl[wl$set == s, ]
  cat(sprintf("A [%s]: tumour median dRho=%.3f (n=%d, %d/%d negative), sham median=%.3f (n=%d), p=%.3g\n",
              s, median(x$d_bg[x$type == "tumour"]), sum(x$type == "tumour"),
              sum(x$d_bg[x$type == "tumour"] < 0), sum(x$type == "tumour"),
              median(x$d_bg[x$type == "sham"]), sum(x$type == "sham"), pv[[s]]))
}
cat("DONE_FIGURES\n")
