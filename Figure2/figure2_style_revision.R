#!/usr/bin/env Rscript
# =============================================================================
# Figure 2 style revision
#
# This script redraws and assembles Figure 2 from the existing input data.
# It changes visual presentation only. MHB definitions, segment overlaps,
# promoter methylation groups, expression summaries, Wilcoxon tests, and
# MHB-DMR overlap definitions are unchanged.
#
# Environment: r46
# Output:
#   ~/LungCancer/Analysis/out_figures/Figure_2_style_revision.pdf
#   ~/LungCancer/Analysis/out_figures/Figure_2_style_revision.png
# =============================================================================

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(scales)
})

data_dir <- path.expand("~/LungCancer/Data")
analysis_dir <- path.expand("~/LungCancer/Analysis")
output_dir <- file.path(analysis_dir, "out_figures")
promoter_stats_dir <- file.path(analysis_dir, "stat_promoters_merged")
promoter_bed <- path.expand("~/Mscore/Normal_17_Tissues/GREATv4.promoters.hg19.bed")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Stable semantic palette shared with the Figure 1 revision.
palette <- c(
  LUAD = "#B45A50",
  LUSC = "#4C78A8",
  Normal = "#8C8C8C",
  Hyper = "#D65A4A",
  Hypo = "#4F7899",
  NC = "#B7B7B7",
  Background = "#D9D9D9",
  Text = "#30343B",
  Purple = "#8C7AA8",
  Green = "#7F9E78",
  Gold = "#C5A55A",
  BlueGray = "#7F95A6"
)

segment_colors <- c(
  HMR = "#C5A55A",
  PMD = "#7F95A6",
  LMR = "#86A987",
  UMR = "#8C7AA8"
)

mhb_colors <- c(
  "With MHB" = "#8C7AA8",
  "Without MHB" = "#7F95A6"
)

theme_manuscript <- function(base_size = 8.5) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text = element_text(color = palette[["Text"]]),
      axis.text = element_text(color = palette[["Text"]]),
      axis.title = element_text(color = palette[["Text"]]),
      axis.line = element_line(color = "#55585D", linewidth = 0.35),
      axis.ticks = element_line(color = "#55585D", linewidth = 0.35),
      axis.ticks.length = unit(1.8, "pt"),
      legend.text = element_text(size = base_size - 0.8),
      legend.title = element_text(size = base_size),
      legend.key.height = unit(8.5, "pt"),
      legend.key.width = unit(8.5, "pt"),
      plot.title = element_text(face = "bold", size = base_size + 1.0),
      plot.tag = element_text(face = "bold", size = 13, color = "#202328"),
      plot.tag.position = c(0, 1),
      plot.margin = margin(5, 6, 5, 6)
    )
}

read_bed_granges <- function(path) {
  d <- read.table(path, sep = "\t", stringsAsFactors = FALSE)
  GRanges(d[[1]], IRanges(d[[2]], d[[3]]))
}

# ---- Panel A: total MHB count -------------------------------------------
sample_order <- c("LUAD", "LUSC", "Normal")
mhb_file_tag <- c(LUAD = "LUAD", LUSC = "LUSC", Normal = "normal")
mhb_counts <- sapply(sample_order, function(sample_name) {
  nrow(read.table(
    file.path(data_dir, "MHB", paste0(mhb_file_tag[[sample_name]], ".txt")),
    header = FALSE
  ))
})
count_df <- data.frame(
  Sample = factor(sample_order, levels = sample_order),
  Count = as.numeric(mhb_counts)
)

p_a <- ggplot(count_df, aes(Sample, Count, fill = Sample)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = comma(Count)),
    vjust = -0.48,
    size = 2.5,
    color = palette[["Text"]]
  ) +
  scale_fill_manual(values = palette[sample_order], guide = "none") +
  scale_y_continuous(
    labels = label_number(scale_cut = cut_short_scale()),
    breaks = c(0, 10000, 20000, 30000),
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(tag = "A", x = NULL, y = "Number of MHBs") +
  theme_manuscript() +
  theme(
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(face = "bold", size = 8.4),
    plot.margin = margin(7, 8, 5, 8)
  )

# ---- Panel B: genomic distribution of MHBs ------------------------------
segment_classes <- c("PMD", "HMR", "LMR", "UMR")
segment_counts <- sapply(sample_order, function(sample_name) {
  tag <- mhb_file_tag[[sample_name]]
  mhb <- read_bed_granges(file.path(data_dir, "MHB", paste0(tag, ".txt")))
  sapply(segment_classes, function(segment_class) {
    segment <- read_bed_granges(
      file.path(data_dir, "Segments", sprintf("%s_%ss.bed", tag, segment_class))
    )
    length(unique(subjectHits(
      suppressWarnings(findOverlaps(segment, mhb, ignore.strand = TRUE))
    )))
  })
})

segment_percent <- prop.table(segment_counts, 2) * 100
segment_df <- data.frame(
  Sample = rep(sample_order, each = length(segment_classes)),
  Segment = rep(segment_classes, times = length(sample_order)),
  Percent = as.vector(segment_percent)
) %>%
  mutate(
    Sample = factor(Sample, levels = sample_order),
    Segment = factor(Segment, levels = c("HMR", "PMD", "LMR", "UMR"))
  )

p_b <- ggplot(segment_df, aes(Sample, Percent, fill = Segment)) +
  geom_col(width = 0.66, color = "white", linewidth = 0.14) +
  scale_fill_manual(values = segment_colors, breaks = names(segment_colors)) +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    labels = label_percent(scale = 1),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(tag = "B", x = NULL, y = "Genomic distribution", fill = NULL) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_manuscript() +
  theme(
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(face = "bold", size = 8.4),
    legend.position = "top",
    legend.justification = "left",
    legend.box.just = "left",
    legend.margin = margin(0, 0, 1, 0),
    legend.spacing.x = unit(4, "pt"),
    plot.margin = margin(5, 8, 5, 8)
  )

# ---- Panel C: promoter methylation, MHB status, and expression -----------
promoters <- read.table(
  promoter_bed,
  sep = "\t",
  col.names = c("chr", "start", "end", "symbol"),
  stringsAsFactors = FALSE
)

load(file.path(data_dir, "Firehose_Expression.RData"))
load(file.path(data_dir, "Firehose_SampleSheet.RData"))

cancer_order <- c("LUAD", "LUSC")
clinical_data <- lapply(cancer_order, function(cancer) {
  env <- new.env()
  load(file.path(data_dir, paste0("TCGA_", cancer, ".RData")), envir = env)
  get("clin", envir = env)
})
names(clinical_data) <- cancer_order

mean_stage_i_expression <- function(cancer) {
  expression <- Firehose_Expression[[cancer]]
  sample_sheet <- Firehose_SampleSheet[[cancer]]
  expression <- expression[
    , !colnames(expression) %in% rownames(sample_sheet)[sample_sheet$TypeNM == "Solid Tissue Normal"],
    drop = FALSE
  ]
  stage_i_patient <- unique(
    clinical_data[[cancer]]$PID[clinical_data[[cancer]]$stage3 == "StageI"]
  )
  keep <- substr(colnames(expression), 1, 12) %in% stage_i_patient &
    substr(colnames(expression), 14, 15) == "01"
  rowMeans(expression[, keep, drop = FALSE], na.rm = TRUE)
}

build_expression_data <- function(cancer) {
  promoter_stats <- read.table(
    file.path(promoter_stats_dir, paste0(cancer, ".tsv")),
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    na.strings = c("NA", "NaN")
  )
  stopifnot(
    nrow(promoter_stats) == nrow(promoters),
    all(promoter_stats$start == promoters$start + 1L)
  )

  d <- data.frame(
    symbol = promoters$symbol,
    chr = promoters$chr,
    start = promoters$start,
    end = promoters$end,
    MM = promoter_stats$MM,
    stringsAsFactors = FALSE
  )
  d <- d[!is.na(d$MM), ]
  d$MMgroup <- ifelse(
    d$MM < 0.2,
    "Low",
    ifelse(d$MM <= 0.8, "Intermediate", "High")
  )

  mhb <- read.table(
    file.path(data_dir, "MHB", paste0(cancer, ".txt")),
    sep = "\t"
  )
  overlap_count <- countOverlaps(
    GRanges(d$chr, IRanges(d$start, d$end)),
    GRanges(mhb[[1]], IRanges(mhb[[2]], mhb[[3]])),
    ignore.strand = TRUE
  )
  d$MHB <- ifelse(overlap_count > 0, "With MHB", "Without MHB")

  mean_expression <- mean_stage_i_expression(cancer)
  d$Expression <- mean_expression[match(d$symbol, names(mean_expression))]
  d <- d[!is.na(d$Expression), ]
  d$Cancer <- cancer
  d
}

expression_df <- bind_rows(lapply(cancer_order, build_expression_data)) %>%
  filter(MMgroup %in% c("Intermediate", "Low")) %>%
  mutate(
    MMgroup = factor(MMgroup, levels = c("Intermediate", "Low")),
    MHB = factor(MHB, levels = c("With MHB", "Without MHB")),
    Cancer = factor(Cancer, levels = cancer_order)
  )

format_p_value <- function(p_value) {
  if (p_value < 2.2e-16) return("p < 2 %*% 10^-16")
  if (p_value >= 0.001) return(paste0("p == ", signif(p_value, 2)))
  exponent <- floor(log10(p_value))
  paste0("p == ", signif(p_value / 10^exponent, 1), " %*% 10^", exponent)
}

expression_max <- max(expression_df$Expression)
bracket_y <- expression_max + 0.45
label_y <- expression_max + 1.10
expression_top <- expression_max + 2.0

p_values <- bind_rows(lapply(cancer_order, function(cancer) {
  d <- expression_df %>% filter(Cancer == cancer)
  bind_rows(lapply(levels(d$MMgroup), function(group_name) {
    with_mhb <- d$Expression[d$MMgroup == group_name & d$MHB == "With MHB"]
    without_mhb <- d$Expression[d$MMgroup == group_name & d$MHB == "Without MHB"]
    p_value <- suppressWarnings(wilcox.test(with_mhb, without_mhb)$p.value)
    data.frame(
      Cancer = cancer,
      x = match(group_name, levels(d$MMgroup)),
      p_value = p_value,
      label = format_p_value(p_value)
    )
  }))
}))

mm_labels <- c(
  Intermediate = "Intermediate\n[0.2, 0.8]",
  Low = "Low\n< 0.2"
)

make_expression_panel <- function(cancer, add_tag = FALSE) {
  d <- expression_df %>% filter(Cancer == cancer)
  p <- p_values %>% filter(Cancer == cancer)
  cancer_color <- palette[[cancer]]

  ggplot(d, aes(MMgroup, Expression, fill = MHB, color = MHB)) +
    geom_boxplot(
      width = 0.62,
      linewidth = 0.45,
      alpha = 0.23,
      outlier.color = "#9A9A9A",
      outlier.fill = "#9A9A9A",
      outlier.shape = 16,
      outlier.size = 0.32,
      outlier.alpha = 0.20,
      position = position_dodge(width = 0.72)
    ) +
    geom_segment(
      data = p,
      aes(x = x - 0.18, xend = x + 0.18, y = bracket_y, yend = bracket_y),
      inherit.aes = FALSE,
      linewidth = 0.38,
      color = palette[["Text"]]
    ) +
    geom_text(
      data = p,
      aes(x = x, y = label_y, label = label),
      inherit.aes = FALSE,
      parse = TRUE,
      size = 2.45,
      color = palette[["Text"]]
    ) +
    scale_fill_manual(values = mhb_colors) +
    scale_color_manual(values = mhb_colors) +
    scale_x_discrete(labels = mm_labels) +
    scale_y_continuous(
      limits = c(0, expression_top),
      breaks = seq(0, 16, 4),
      expand = expansion(mult = c(0.01, 0))
    ) +
    labs(
      tag = if (add_tag) "C" else NULL,
      title = cancer,
      x = "Promoter methylation",
      y = if (cancer == "LUAD") "Stage I tumor expression" else NULL,
      fill = NULL,
      color = NULL
    ) +
    guides(
      fill = guide_legend(override.aes = list(alpha = 0.30)),
      color = "none"
    ) +
    theme_manuscript(base_size = 8.2) +
    theme(
      plot.title = element_text(color = cancer_color, hjust = 0.5, size = 9.5),
      axis.text.x = element_text(size = 7.5, lineheight = 0.92),
      legend.position = "bottom",
      legend.margin = margin(1, 0, 0, 0),
      legend.spacing.x = unit(5, "pt"),
      plot.margin = margin(6, 7, 4, 7)
    )
}

p_c <- make_expression_panel("LUAD", add_tag = TRUE) +
  make_expression_panel("LUSC") +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# Remove large objects that are no longer needed before assembling output.
rm(Firehose_Expression, Firehose_SampleSheet, clinical_data)
invisible(gc())

# ---- Panel D: composition of MHB-DMR overlaps ---------------------------
read_dmr <- function(cancer) {
  d <- read.table(
    file.path(data_dir, "DMR", paste0(cancer, "_T_N_de_novo_DMR.bed")),
    sep = "\t"
  )
  GRanges(d[[1]], IRanges(d[[2]], d[[3]]), type = d[[11]])
}

count_mhb_dmr_overlap <- function(cancer) {
  mhb <- read_bed_granges(file.path(data_dir, "MHB", paste0(cancer, ".txt")))
  dmr <- read_dmr(cancer)
  hits <- suppressWarnings(findOverlaps(mhb, dmr))
  as.data.frame(table(Type = dmr$type[subjectHits(hits)])) %>%
    mutate(Cancer = cancer)
}

overlap_df <- bind_rows(lapply(cancer_order, count_mhb_dmr_overlap)) %>%
  rename(Count = Freq) %>%
  mutate(
    Type = factor(Type, levels = c("Hyper", "Hypo", "NC")),
    Cancer = factor(Cancer, levels = cancer_order)
  ) %>%
  group_by(Cancer) %>%
  mutate(Proportion = Count / sum(Count), label = percent(Proportion, accuracy = 1)) %>%
  ungroup()

p_d <- ggplot(overlap_df, aes(Cancer, Proportion, fill = Type)) +
  geom_col(width = 0.64, color = "white", linewidth = 0.18) +
  geom_text(
    data = overlap_df %>% filter(Proportion >= 0.075),
    aes(label = label),
    position = position_stack(vjust = 0.5),
    color = "white",
    fontface = "bold",
    size = 2.25
  ) +
  scale_fill_manual(values = palette[c("Hyper", "Hypo", "NC")]) +
  scale_y_continuous(
    breaks = c(0, 0.25, 0.50, 0.75, 1),
    labels = label_percent(),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(tag = "D", x = NULL, y = "MHB-DMR overlap", fill = NULL) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_manuscript(base_size = 8.2) +
  theme(
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(face = "bold", size = 8.0),
    legend.position = "top",
    legend.justification = "left",
    legend.box.just = "left",
    legend.margin = margin(0, 0, 1, 0),
    legend.spacing.x = unit(3, "pt"),
    plot.margin = margin(5, 8, 4, 7)
  )

# ---- Assemble the complete figure ---------------------------------------
top_row <- p_a | p_b
top_row <- top_row + plot_layout(widths = c(0.43, 0.57))

bottom_row <- p_c | p_d
bottom_row <- bottom_row + plot_layout(widths = c(0.76, 0.24))

figure_2 <- top_row / bottom_row
figure_2 <- figure_2 +
  plot_layout(heights = c(0.38, 0.62)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

pdf_path <- file.path(output_dir, "Figure_2_style_revision.pdf")
png_path <- file.path(output_dir, "Figure_2_style_revision.png")

ggsave(
  pdf_path,
  figure_2,
  width = 7.8,
  height = 8.6,
  units = "in",
  device = cairo_pdf
)
ggsave(
  png_path,
  figure_2,
  width = 7.8,
  height = 8.6,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("Saved:", pdf_path, "\n")
cat("Saved:", png_path, "\n")
cat("MHB counts:\n")
print(count_df)
cat("Segment distribution (%):\n")
print(round(segment_percent, 2))
cat("Wilcoxon tests:\n")
print(p_values[, c("Cancer", "x", "p_value")])
cat("MHB-DMR overlap composition:\n")
print(overlap_df)
