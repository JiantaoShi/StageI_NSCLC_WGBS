#!/usr/bin/env Rscript
# =============================================================================
# Figure 1 style revision
#
# This script redraws and assembles Figure 1 from the existing statistical
# results. It changes only visual presentation. DMR calls, annotation
# proportions, TCGA stage tests, code ordering, and displayed percentages are
# unchanged.
#
# Environment: r46
# Output:
#   ~/LungCancer/Analysis/out_figures/Figure_1_style_revision.pdf
#   ~/LungCancer/Analysis/out_figures/Figure_1_style_revision.png
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(patchwork)
  library(scales)
})

analysis_dir <- path.expand("~/LungCancer/Analysis")
data_dir <- path.expand("~/LungCancer/Data")
output_dir <- file.path(analysis_dir, "out_figures")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Stable semantic palette used across the manuscript figures.
palette <- c(
  LUAD = "#B45A50",             # brick red
  LUSC = "#4C78A8",             # medium blue
  Normal = "#8C8C8C",           # neutral gray
  Hyper = "#D65A4A",            # warm red
  Hypo = "#4F7899",             # steel blue
  Up = "#D58A4C",               # warm direction
  Down = "#4C78A8",             # cool direction
  Background = "#D9D9D9",       # nonsignificant/background
  Text = "#30343B",
  Grid = "#E8E8E8",
  Purple = "#8C7AA8",
  Green = "#7F9E78",
  Gold = "#C5A55A"
)

feature_colors <- c(
  "3' UTR" = "#9DB68A",
  "5' UTR" = "#DDCC91",
  "Distal Intergenic" = "#758797",
  "Downstream (<=300bp)" = "#A9C8B7",
  "Exon" = "#7FA5B7",
  "Intron" = "#8C7AA8",
  "Promoter (<=1kb)" = "#C5A55A",
  "Promoter (1-2kb)" = "#9C7D3D"
)

theme_manuscript <- function(base_size = 8.2) {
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
      legend.key.height = unit(9, "pt"),
      legend.key.width = unit(9, "pt"),
      plot.tag = element_text(face = "bold", size = 13, color = "#202328"),
      plot.tag.position = c(0, 1),
      plot.margin = margin(5, 6, 5, 6)
    )
}

# ---- Panel A: number of de novo DMRs ------------------------------------
read_dmr_counts <- function(cancer) {
  d <- read.table(
    file.path(data_dir, "DMR", paste0(cancer, "_T_N_de_novo_DMR.bed")),
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE
  )
  d %>%
    filter(V11 %in% c("Hyper", "Hypo")) %>%
    count(DMR = V11, name = "Count") %>%
    mutate(Cancer = cancer)
}

count_df <- bind_rows(read_dmr_counts("LUAD"), read_dmr_counts("LUSC")) %>%
  mutate(
    Cancer = factor(Cancer, levels = c("LUAD", "LUSC")),
    DMR = factor(DMR, levels = c("Hyper", "Hypo"))
  )

p_a <- ggplot(count_df, aes(Cancer, Count, fill = DMR)) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.62,
    color = "white",
    linewidth = 0.25
  ) +
  geom_text(
    aes(label = comma(Count)),
    position = position_dodge(width = 0.72),
    vjust = -0.48,
    size = 2.35,
    color = palette[["Text"]]
  ) +
  scale_fill_manual(values = palette[c("Hyper", "Hypo")]) +
  scale_y_continuous(
    labels = label_number(scale_cut = cut_short_scale()),
    breaks = c(0, 5000, 10000),
    expand = expansion(mult = c(0, 0.14))
  ) +
  labs(tag = "A", x = NULL, y = "Number of DMRs", fill = NULL) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_manuscript() +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.box.just = "left",
    legend.margin = margin(0, 0, 0, 0),
    legend.spacing.x = unit(4, "pt"),
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(face = "bold", size = 8.3),
    plot.margin = margin(5, 10, 3, 7)
  )

# ---- Panel B: genomic annotation of DMRs --------------------------------
annotation_path <- file.path(output_dir, "DMR_annotation_proportion.txt")
annotation_df <- read.table(
  annotation_path,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  quote = "",
  check.names = FALSE
)

feature_levels <- names(feature_colors)
annotation_df <- annotation_df %>%
  mutate(
    Feature = factor(Feature, levels = feature_levels),
    Cancer = factor(Cancer, levels = c("LUAD", "LUSC")),
    Direction = factor(Direction, levels = c("Hyper", "Hypo")),
    Group = factor(
      paste(Cancer, Direction, sep = "\n"),
      levels = c("LUAD\nHyper", "LUAD\nHypo", "LUSC\nHyper", "LUSC\nHypo")
    )
  )

p_b <- ggplot(annotation_df, aes(Group, Frequency, fill = Feature)) +
  geom_col(width = 0.67, color = "white", linewidth = 0.12) +
  scale_fill_manual(values = feature_colors, breaks = rev(feature_levels)) +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    labels = label_percent(scale = 1),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(tag = "B", x = NULL, y = "Genomic annotation", fill = NULL) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  theme_manuscript() +
  theme(
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(size = 7.6, lineheight = 0.93),
    legend.position = "bottom",
    legend.justification = "left",
    legend.box.just = "left",
    legend.key.height = unit(7.5, "pt"),
    legend.key.width = unit(7.5, "pt"),
    legend.text = element_text(size = 6.6),
    legend.spacing.x = unit(3, "pt"),
    legend.spacing.y = unit(0, "pt"),
    legend.margin = margin(2, 0, 0, 0),
    plot.margin = margin(4, 7, 3, 7)
  )

# ---- Panel C: TCGA stage dynamics ---------------------------------------
get_stage_counts <- function(cancer) {
  result <- readRDS(
    file.path(analysis_dir, paste0("stage_DMR_", cancer),
              paste0("stage_DMR_", cancer, "_result.rds"))
  )$out
  result %>%
    filter(grepl("^[01]{6}$", code)) %>%
    count(code, DMR = label, name = "Count") %>%
    mutate(Cancer = cancer)
}

stage_df <- bind_rows(get_stage_counts("LUAD"), get_stage_counts("LUSC"))
all_codes <- stage_df %>%
  group_by(code) %>%
  summarise(Count = sum(Count), .groups = "drop") %>%
  arrange(desc(Count)) %>%
  pull(code)

stage_df <- stage_df %>%
  complete(
    code = all_codes,
    Cancer = c("LUAD", "LUSC"),
    DMR = c("Hyper", "Hypo"),
    fill = list(Count = 0)
  ) %>%
  group_by(Cancer, DMR) %>%
  mutate(Fraction = Count / sum(Count) * 100) %>%
  ungroup() %>%
  mutate(code = factor(code, levels = all_codes))

dominant_code <- "111000"
stage_groups <- list(
  c("LUAD", "Hyper"),
  c("LUAD", "Hypo"),
  c("LUSC", "Hyper"),
  c("LUSC", "Hypo")
)

make_stage_bar <- function(cancer_value, dmr_value, add_tag = FALSE) {
  d <- stage_df %>% filter(Cancer == cancer_value, DMR == dmr_value)
  dominant_fraction <- d$Fraction[as.character(d$code) == dominant_code]
  cancer_color <- palette[[cancer_value]]
  direction_color <- palette[[dmr_value]]

  ggplot(d, aes(code, Fraction)) +
    geom_col(
      aes(fill = as.character(code) == dominant_code),
      width = 0.70,
      color = "white",
      linewidth = 0.10
    ) +
    geom_text(
      data = d %>% filter(as.character(code) == dominant_code),
      aes(label = paste0(round(Fraction), "%")),
      vjust = -0.42,
      size = 2.45,
      color = palette[["Text"]]
    ) +
    annotate(
      "text",
      x = length(all_codes),
      y = Inf,
      label = paste0(cancer_value, "  |  ", dmr_value),
      hjust = 1,
      vjust = 1.25,
      size = 2.75,
      fontface = "bold",
      color = cancer_color
    ) +
    scale_fill_manual(
      values = c(`FALSE` = palette[["Background"]], `TRUE` = direction_color),
      guide = "none"
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(
      breaks = pretty_breaks(n = 3),
      labels = label_percent(scale = 1),
      expand = expansion(mult = c(0, 0.18))
    ) +
    labs(
      tag = if (add_tag) "C" else NULL,
      x = NULL,
      y = NULL
    ) +
    theme_manuscript(base_size = 7.6) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_line(color = "#55585D", linewidth = 0.30),
      plot.margin = margin(2, 5, 1, 4),
      plot.tag.position = c(-0.13, 1.02)
    )
}

comparison_labels <- c(
  "Stage I vs. normal",
  "Stage II vs. normal",
  "Stage III+ vs. normal",
  "Stage II vs. Stage I",
  "Stage III+ vs. Stage I",
  "Stage III+ vs. Stage II"
)

make_code_grid <- function() {
  code_grid <- tibble(code = all_codes) %>%
    mutate(x = seq_along(code)) %>%
    rowwise() %>%
    mutate(bits = list(strsplit(code, "")[[1]])) %>%
    unnest_longer(bits) %>%
    group_by(code) %>%
    mutate(row = row_number(), active = bits == "1") %>%
    ungroup() %>%
    mutate(y = -row)

  ggplot(code_grid, aes(x, y)) +
    geom_segment(
      aes(x = x - 0.23, xend = x + 0.23, yend = y, color = active),
      linewidth = 0.45
    ) +
    geom_segment(
      data = code_grid %>% filter(active),
      aes(x = x, xend = x, y = y - 0.26, yend = y + 0.26),
      color = palette[["Text"]],
      linewidth = 0.45
    ) +
    scale_color_manual(
      values = c(`FALSE` = "#C8C8C8", `TRUE` = palette[["Text"]]),
      guide = "none"
    ) +
    scale_x_continuous(
      limits = c(0.5, length(all_codes) + 0.5),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = -(seq_along(comparison_labels)),
      labels = comparison_labels,
      limits = c(-length(comparison_labels) - 0.55, -0.45),
      expand = c(0, 0)
    ) +
    labs(x = NULL, y = NULL) +
    theme_manuscript(base_size = 7.4) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = 6.9, hjust = 1),
      plot.margin = margin(1, 5, 2, 4)
    )
}

stage_bars <- map2(
  stage_groups,
  seq_along(stage_groups),
  ~ make_stage_bar(.x[1], .x[2], add_tag = .y == 1)
)
p_code_grid <- make_code_grid()

p_c_stack <- wrap_plots(
  c(stage_bars, list(p_code_grid)),
  ncol = 1,
  heights = c(1, 1, 1, 1, 1.20)
)

p_c_ylabel <- wrap_elements(
  full = grid::textGrob(
    "Fraction of DMRs significant in TCGA",
    rot = 90,
    gp = grid::gpar(fontfamily = "Arial", fontsize = 8.4, col = palette[["Text"]])
  )
)

p_c <- p_c_ylabel + p_c_stack + plot_layout(widths = c(0.042, 1))

# ---- Assemble the complete figure ---------------------------------------
left_column <- p_a / p_b + plot_layout(heights = c(0.39, 0.61))
figure_1 <- left_column | p_c
figure_1 <- figure_1 +
  plot_layout(widths = c(0.39, 0.61)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

pdf_path <- file.path(output_dir, "Figure_1_style_revision.pdf")
png_path <- file.path(output_dir, "Figure_1_style_revision.png")

ggsave(
  pdf_path,
  figure_1,
  width = 8.4,
  height = 5.6,
  units = "in",
  device = cairo_pdf
)
ggsave(
  png_path,
  figure_1,
  width = 8.4,
  height = 5.6,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("Saved:", pdf_path, "\n")
cat("Saved:", png_path, "\n")
cat("Panel A counts:\n")
print(count_df)
cat("Dominant TCGA stage code:", dominant_code, "\n")
cat("Code order:", paste(all_codes, collapse = " "), "\n")
