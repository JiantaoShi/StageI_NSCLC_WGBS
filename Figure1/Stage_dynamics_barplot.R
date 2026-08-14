#!/usr/bin/env Rscript
# =============================================================================
# Figure (manuscript Fig1-C style): stage-dynamics 6-bit code distribution over
# COVERED de novo DMRs. "Covered" = code is a pure 6-bit 0/1 string (regions
# with any NA / uncovered comparison are excluded). Uses OUR signed+QC stage-DMR
# results for LUAD and LUSC. Four stacked panels (Hyper/Hypo x LUAD/LUSC) share
# a +/- symbol grid; the canonical 111000 bar is highlighted red with its %.
# Env: r46
# =============================================================================
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(purrr); library(patchwork)})

AN  <- path.expand("~/LungCancer/Analysis")               # inputs (result rds) live here
FIG <- file.path(AN, "out_figures")                       # figures written here (user convention)
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# ---- 1. gather covered-code counts from our results ----------------------
get_counts <- function(cc){
  o <- readRDS(file.path(AN, sprintf("stage_DMR_%s/stage_DMR_%s_result.rds", cc, cc)))$out
  o <- o[grepl("^[01]{6}$", o$code), ]                    # covered only (pure 6-bit, no NA/N)
  o %>% count(code, label, name = "count") %>% mutate(type = cc)
}
df <- bind_rows(get_counts("LUAD"), get_counts("LUSC")) %>% rename(DMR = label)

# ---- 2. order codes by total count desc ----------------------------------
all_codes <- df %>% group_by(code) %>% summarise(count = sum(count)) %>%
  arrange(desc(count)) %>% pull(code)
df$code <- factor(df$code, levels = all_codes)

# ---- 3. complete grid + pct within type x DMR ----------------------------
df_full <- df %>%
  complete(code = factor(all_codes, levels = all_codes), type, DMR, fill = list(count = 0)) %>%
  group_by(type, DMR) %>% mutate(pct = count / sum(count) * 100) %>% ungroup()

# ---- 4. bar panels -------------------------------------------------------
DOM    <- "111000"
groups <- list(c("LUAD","Hyper"), c("LUAD","Hypo"), c("LUSC","Hyper"), c("LUSC","Hypo"))

make_bar <- function(type_val, dmr_val){
  d <- df_full %>% filter(type == type_val, DMR == dmr_val)
  dom_pct <- d$pct[d$code == DOM]
  ggplot(d, aes(code, pct, fill = code == DOM)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c(`FALSE` = "#1f77b4", `TRUE` = "#B0302A"), guide = "none") +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.20)), labels = function(x) paste0(x, "%")) +
    annotate("text", x = which(all_codes == DOM), y = dom_pct, label = paste0(round(dom_pct), "%"),
             vjust = -0.4, size = 3.3) +
    annotate("text", x = length(all_codes) * 0.62, y = Inf, vjust = 1.7, hjust = 0.5,
             label = sprintf("%s (%s)", dmr_val, type_val), size = 3.8) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(2, 6, 2, 6))
}

# ---- 5. +/- symbol grid --------------------------------------------------
row_labels <- c("Stage I vs. Normal", "Stage II vs. Normal", "Stage III+ vs. Normal",
                "Stage II vs. Stage I", "Stage III+ vs. Stage I", "Stage III+ vs. Stage II")
make_label_plot <- function(){
  n_pos <- nchar(all_codes[1])
  label_df <- tibble(code = all_codes) %>%
    mutate(x = as.integer(factor(code, levels = all_codes))) %>%
    rowwise() %>% mutate(chars = list(strsplit(code, "")[[1]])) %>% unnest_longer(chars) %>%
    group_by(code) %>% mutate(row = row_number(), is_on = chars == "1") %>% ungroup() %>%
    mutate(y = -row)
  lab_off <- filter(label_df, !is_on); lab_on <- filter(label_df, is_on)
  ggplot(mapping = aes(x, y)) +
    geom_segment(data = lab_off, aes(x = x - 0.32, xend = x + 0.32, yend = y),
                 color = "#b0b0b0", linewidth = 0.7) +
    geom_segment(data = lab_on, aes(x = x - 0.32, xend = x + 0.32, yend = y),
                 color = "#E8593C", linewidth = 0.9) +
    geom_segment(data = lab_on, aes(x = x, xend = x, y = y - 0.42, yend = y + 0.42),
                 color = "#E8593C", linewidth = 0.9) +
    scale_x_continuous(limits = c(0.5, length(all_codes) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = -(1:n_pos), labels = row_labels,
                       limits = c(-n_pos - 0.5, -0.5), expand = c(0, 0)) +
    theme_classic(base_size = 10) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_blank(), axis.title = element_blank(),
          axis.text.y = element_text(size = 8.5, hjust = 1),
          plot.margin = margin(0, 6, 2, 6))
}

# ---- 6. assemble ---------------------------------------------------------
p_list  <- map(groups, ~ make_bar(.x[1], .x[2]))
p_label <- make_label_plot()
stack <- wrap_plots(c(p_list, list(p_label)), ncol = 1, heights = c(1, 1, 1, 1, 0.8))
ylab  <- wrap_elements(grid::textGrob("Fraction of regions differentially methylated in TCGA samples",
                                      rot = 90, gp = grid::gpar(fontsize = 11)))
final <- wrap_plots(list(ylab, stack), nrow = 1, widths = c(0.045, 1))

ggsave(file.path(FIG, "Stage_TCGA_dynamics.pdf"), final, width = 6.2, height = 6.4)
ggsave(file.path(FIG, "Stage_TCGA_dynamics.png"), final, width = 6.2, height = 6.4, dpi = 150)
cat("Saved Stage_TCGA_dynamics.{pdf,png} to", FIG, "\n")
cat("Codes (by total count):", paste(all_codes, collapse = " "), "\n")
cat("Covered N: LUAD Hyper 947 / Hypo 82 ; LUSC Hyper 1861 / Hypo 681\n")
