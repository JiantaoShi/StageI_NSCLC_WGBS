#!/usr/bin/env Rscript
# =============================================================================
# Stage I promoter DMR x DEG: bubble-forest re-draw of StageI_forest.R
# -----------------------------------------------------------------------------
# Same six Fisher tests per cancer as stageI_forest.R (4 vs-NC + 2 directional),
# recomputed from the saved integration universe so the numbers are exact.
#
# Layout (changed on request):
#   LEFT   a three-column annotation table -- DMR | tested | reference -- with
#          the last two grouped under a DEG header, so each row states exactly
#          which 2x2 was run instead of packing it into one label string. A
#          dashed rule separates the DMR column from the two DEG columns.
#   RIGHT  one panel per cancer, styled like Figure 4A (light border, faint
#          grid, small grey type):
#            x = log2(odds ratio), linear axis, null at 0
#            the bar is the 95% CI, capped at both ends and NOT tied back to the
#            null, so the lower bound is readable; the circle sits at the point
#            estimate and its AREA is proportional to log(-log10(P)).
#            Colour = test class: blue = "vs NC", red = "directional".
#            Filled = significant ; OPEN circle at a fixed size = not significant.
#
# The two halves are separate ggplots sharing one continuous y scale, so the
# table rows line up with the forest rows; patchwork aligns the panels.
# Reads the saved integration universe; env r46.
# =============================================================================
suppressMessages({ library(ggplot2); library(patchwork) })

ANA <- path.expand("~/LungCancer/Analysis")
FIG <- file.path(ANA, "out_figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

COL <- c("vs NC" = "#3B6FB6", "directional" = "#D6301F")

# 2x2 Fisher: rows = mlv[1] vs mlv[2]; cols = elv[1] vs elv[2]
fish <- function(m, e, mlv, elv) {
  sub <- m %in% mlv & e %in% elv
  tab <- table(factor(m[sub], levels = mlv), factor(e[sub], levels = elv))
  ft  <- fisher.test(tab)
  data.frame(a = tab[1,1], b = tab[1,2], c = tab[2,1], d = tab[2,2],
             OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value)
}

spec <- list(
  list(type = "vs NC",       ml = c("Hyper","NC"), el = c("Dn","NC")),
  list(type = "vs NC",       ml = c("Hyper","NC"), el = c("Up","NC")),
  list(type = "vs NC",       ml = c("Hypo","NC"),  el = c("Up","NC")),
  list(type = "vs NC",       ml = c("Hypo","NC"),  el = c("Dn","NC")),
  list(type = "directional", ml = c("Hyper","NC"), el = c("Dn","Up")),
  list(type = "directional", ml = c("Hypo","NC"),  el = c("Up","Dn")))
NROW_ <- length(spec)

build <- function(CANCER) {
  u <- readRDS(file.path(ANA, paste0("stageI_integration_", CANCER),
                         paste0(CANCER, "_integration_result.rds")))$universe
  m <- as.character(u$methyl); e <- as.character(u$expr)
  do.call(rbind, lapply(seq_along(spec), function(i) {
    t <- spec[[i]]
    data.frame(cancer = CANCER, row = NROW_ - i + 1L,     # first spec entry on top
               dmr = t$ml[1], tested = t$el[1], reference = t$el[2],
               type = t$type, fish(m, e, t$ml, t$el))
  }))
}
df <- rbind(build("LUAD"), build("LUSC"))

df$lor <- log2(df$OR); df$lor_lo <- log2(df$lo); df$lor_hi <- log2(df$hi)
df$type <- factor(df$type, levels = names(COL))

# ---- circle size: area proportional to log(-log10(P)) --------------------
# Non-significant tests (P >= P_SIG) are drawn OPEN at the fixed size a
# P = NS_REF_P circle would get, so they read as "no effect" rather than as a
# vanishingly small (or undefined, -log10(P) < 1) bubble.
P_SIG    <- 0.05
NS_REF_P <- 1e-2                                   # reference size for open circles
sz       <- function(p) log(-log10(p))             # natural log of -log10(P)
df$sig   <- df$p < P_SIG
df$size_val <- ifelse(df$sig, sz(df$p), sz(NS_REF_P))

# One shared y range, so the table rows and the forest rows line up. The extra
# head room carries the table's column headers; both halves are faceted (the
# table with a single blank-looking strip) so patchwork aligns the panels exactly.
YLIM  <- c(0.30, NROW_ + 1.0)
YHEAD <- NROW_ + 0.70                              # column-header row
YRULE <- NROW_ + 0.32                              # rule under the headers
leg_p <- c(1e-2, 1e-10, 1e-30, 1e-60)              # size-legend anchors

# ---- LEFT: the annotation table -------------------------------------------
tab <- df[df$cancer == "LUAD", c("row", "dmr", "tested", "reference", "type")]
tab$head <- "DEG"                                  # facet label, positioned by hjust
X <- c(dmr = 1, tested = 2.15, reference = 3.35); XLIM <- c(0.55, 3.95)
SEP <- mean(c(X[["dmr"]], X[["tested"]]))          # dashed rule between DMR and DEG

pTab <- ggplot(tab) +
  geom_vline(xintercept = SEP, linetype = 2, colour = "grey75", linewidth = .3) +
  geom_text(aes(X[["dmr"]],       row, label = dmr),       size = 3.1, colour = "grey15") +
  geom_text(aes(X[["tested"]],    row, label = tested),    size = 3.1, colour = "grey15") +
  geom_text(aes(X[["reference"]], row, label = reference), size = 3.1, colour = "grey15") +
  annotate("text", x = X, y = YHEAD, label = c("DMR", "tested", "reference"),
           size = 2.9, colour = "grey30") +
  annotate("segment", x = XLIM[1] + .05, xend = XLIM[2] - .05, y = YRULE, yend = YRULE,
           colour = "grey80", linewidth = .3) +
  facet_wrap(~ head) +                             # blank strip: matches the forest's strip height
  scale_x_continuous(limits = XLIM, expand = c(0, 0)) +
  scale_y_continuous(limits = YLIM, expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(), axis.ticks = element_blank(),
        strip.background = element_blank(),
        # "DEG" is placed over the two DEG columns rather than over the whole table
        strip.text = element_text(size = 8.5, colour = "grey30",
                                  hjust = (mean(X[c("tested", "reference")]) - XLIM[1]) / diff(XLIM),
                                  margin = margin(3, 0, 3, 0)),
        plot.margin = margin(4, 2, 4, 4))

# ---- RIGHT: the forests ----------------------------------------------------
LW <- 0.6                                          # CI bar width
pFor <- ggplot(df, aes(lor, row)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60", linewidth = .4) +
  geom_errorbar(aes(xmin = lor_lo, xmax = lor_hi, colour = type), orientation = "y",
                width = .18, linewidth = LW) +
  geom_point(data = df[df$sig, ],
             aes(size = size_val, fill = type), shape = 21, colour = "grey25", stroke = 0.3) +
  geom_point(data = df[!df$sig, ],
             aes(size = size_val, colour = type), shape = 21, fill = NA, stroke = 0.9) +
  facet_wrap(~ cancer) +
  scale_x_continuous(breaks = seq(-1, 3, 0.5)) +
  scale_y_continuous(limits = YLIM, expand = c(0, 0)) +
  scale_size_area(max_size = 10, breaks = sz(leg_p),
                  labels = sprintf("%g", -log10(leg_p)), name = expression(-log[10](P))) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_colour_manual(values = COL, guide = "none") +
  labs(x = expression(log[2]*"(odds ratio), 95% CI"), y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey93", linewidth = .3),
        panel.border = element_rect(colour = "grey75", fill = NA, linewidth = .4),
        panel.spacing = unit(6, "pt"),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(size = 9, colour = "grey15", margin = margin(3, 0, 3, 0)),
        axis.text.x = element_text(size = 8.5, colour = "grey35"),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 9, colour = "grey25", margin = margin(t = 4)),
        legend.title = element_text(size = 8.5, colour = "grey25"),
        legend.text = element_text(size = 8),
        plot.margin = margin(4, 4, 4, 2))

fig <- (pTab | pFor) + plot_layout(widths = c(1, 3.5)) +
  plot_annotation(
    title = "Stage I promoter (TSS±1kb) methylation × differential expression",
    caption = paste("Blue, a DEG class tested against NC;  red, the two DEG directions tested against each other.",
                    "Circle area ∝ log(−log10 P); open circle = not significant (P ≥ 0.05).", sep = "\n"),
    theme = theme(plot.title = element_text(size = 11, face = "bold"),
                  plot.caption = element_text(size = 7.5, hjust = 0, colour = "grey40",
                                              lineheight = 1.25, margin = margin(t = 6))))

ggsave(file.path(FIG, "StageI_promoter_DMR_DEG_forest_bubble.pdf"), fig,
       width = 9.6, height = 3.6, device = cairo_pdf)
ggsave(file.path(FIG, "StageI_promoter_DMR_DEG_forest_bubble.png"), fig,
       width = 9.6, height = 3.6, dpi = 300)

cat("=== OR / log2OR / P / circle size ===\n")
print(data.frame(cancer = df$cancer, dmr = df$dmr, tested = df$tested, reference = df$reference,
                 type = df$type, OR = round(df$OR, 3), log2OR = round(df$lor, 3),
                 lo = round(df$lo, 3), hi = round(df$hi, 3),
                 p = signif(df$p, 3), sig = df$sig), row.names = FALSE)
cat("\nSaved bubble forest to", FIG, "\n")
