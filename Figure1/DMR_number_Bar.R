
library('tidyverse')

luad <- read.table(file = '../Data/DMR/LUAD_T_N_de_novo_DMR.bed', 
                   row.names = NULL, header = FALSE, sep = '\t')
lusc <- read.table(file = '../Data/DMR/LUSC_T_N_de_novo_DMR.bed', 
               row.names = NULL, header = FALSE, sep = '\t')

num <- c(filter(luad, V11 == 'Hyper') %>% nrow,
         filter(luad, V11 == 'Hypo') %>% nrow,
         filter(lusc, V11 == 'Hyper') %>% nrow,
         filter(lusc, V11 == 'Hypo') %>% nrow)
type <- c('LUAD', 'LUAD', 'LUSC', 'LUSC')
DMR <- c('Hyper', 'Hypo', 'Hyper', 'Hypo')
df <- data.frame(num, type, DMR)

# plot

dmr_colors <- c("Hypo" = "#1f77b4", "Hyper" = "#ff7f0e")

fig <- ggplot(df, aes(x = type, y = num, fill = DMR)) +
  geom_bar(
    stat     = "identity",
    position = position_dodge(width = 0.7),
    width    = 0.6
  ) +
  geom_text(
    aes(label = num),
    position = position_dodge(width = 0.7),
    vjust    = -0.4,
    size     = 3.5
  ) +
  scale_fill_manual(values = dmr_colors) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.1)),
    labels = scales::comma
  ) +
  labs(
    title = "",
    x     = "NSCLC Type",
    y     = "Count",
    fill  = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title      = element_text(hjust = 0.5),
    legend.position = c(0.2, 0.88),
    legend.background = element_rect(color = "black", linewidth = 0.4),
    legend.margin   = margin(4, 8, 4, 8),
    axis.text       = element_text(color = "black")
  )

ggsave('out_figures/DMR_numbers_barplot.pdf', width = 5, height = 4)
