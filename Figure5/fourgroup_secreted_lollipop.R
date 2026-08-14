#!/usr/bin/env Rscript
# =============================================================================
# Secreted-protein enrichment across the four promoter-methyl x expression groups
# -- lollipop re-draw of the barplot in fourgroup_secreted.R (same numbers, read
# from its summary table).
#
#   x        = % of the group's genes that are secreted proteins (SecAct)
#   y        = the four groups (Hyper/Hypo x Up/Dn)
#   circle   = size  -> Fisher odds ratio vs bg(NC)
#              colour -> -log10(P)
#   dashed vertical line = the bg(NC) percentage of that cancer (no NC lollipop)
#   asterisks next to each circle: *** P<0.001, ** P<0.01, * P<0.05
# LUAD and LUSC are drawn as separate panels (own bg line each).  Env r46.
# =============================================================================
suppressMessages({ library(data.table); library(ggplot2) })

ANA <- path.expand("~/LungCancer/Analysis"); FIG <- file.path(ANA, "out_figures")
S <- fread(file.path(ANA, "stageI_fourgroup_secreted_summary.tsv"))

GRP <- c("Hyper+Up", "Hyper+Dn", "Hypo+Up", "Hypo+Dn")
bg  <- S[!group %in% GRP, .(cancer, bg_pct = pct, bg_n = n)]      # the bg (NC) rows
d   <- S[group %in% GRP]
d[, group := factor(group, levels = rev(GRP))]
d[, negLogP := -log10(p)]
d[, lab := sprintf("%s  OR %.1f", sig, OR)]
print(merge(d[, .(cancer, group, n, n_sec, pct, OR, p, sig)], bg, by = "cancer"), row.names = FALSE)

xmax <- max(d$pct) * 1.38
p <- ggplot(d, aes(pct, group)) +
  geom_vline(data = bg, aes(xintercept = bg_pct), linetype = 2, colour = "grey45") +
  geom_text(data = bg, aes(x = bg_pct, y = "Hyper+Up", label = sprintf("bg (NC) %.1f%%", bg_pct)),
            inherit.aes = FALSE, hjust = -0.06, vjust = 0, nudge_y = 0.45,
            size = 2.7, colour = "grey35") +
  geom_segment(aes(x = 0, xend = pct, y = group, yend = group), colour = "grey55", linewidth = 0.5) +
  geom_point(aes(size = OR, fill = negLogP), shape = 21, colour = "grey25", stroke = 0.4) +
  geom_text(aes(label = lab), hjust = -0.28, size = 2.8, colour = "grey15") +
  facet_wrap(~ cancer) +
  scale_size(range = c(3, 10), breaks = c(2.5, 4, 5.5), name = "odds ratio") +
  scale_fill_viridis_c(option = "plasma", direction = -1, end = 0.92,
                       name = expression(-log[10](P))) +
  scale_x_continuous(limits = c(0, xmax), expand = expansion(mult = c(0, 0.02))) +
  scale_y_discrete(expand = expansion(add = c(0.55, 0.95))) +
  coord_cartesian(clip = "off") +
  labs(x = "% secreted-protein genes (SecAct)", y = NULL,
       title = "Secreted proteins across promoter-methylation × expression groups (Stage I)",
       subtitle = "circle size = Fisher OR vs bg(NC); colour = −log10 P; dashed line = bg(NC) level;  *** P<0.001, ** P<0.01, * P<0.05") +
  guides(fill = guide_colourbar(order = 1, barheight = 4), size = guide_legend(order = 2)) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        plot.title = element_text(size = 10.5), plot.subtitle = element_text(size = 7.5),
        strip.text = element_text(size = 10))

ggsave(file.path(FIG, "StageI_fourgroup_secreted_lollipop.pdf"), p, width = 9.2, height = 4.2)
ggsave(file.path(FIG, "StageI_fourgroup_secreted_lollipop.png"), p, width = 9.2, height = 4.2, dpi = 150)

# same plot, one file per cancer
for (cc in unique(d$cancer)) {
  pc <- p %+% d[cancer == cc] + facet_wrap(~ cancer)
  pc$layers[[1]]$data <- bg[cancer == cc]; pc$layers[[2]]$data <- bg[cancer == cc]
  ggsave(file.path(FIG, sprintf("StageI_fourgroup_secreted_lollipop_%s.pdf", cc)), pc,
         width = 5.6, height = 4.2)
}
cat("\nSaved lollipop (combined + one file per cancer) to", FIG, "\n")
