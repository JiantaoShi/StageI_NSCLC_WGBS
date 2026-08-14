#!/usr/bin/env Rscript
# 06_double_intrinsic.R  (env: CANCER)
# Merge RNA-side #2 (tumour-cell-intrinsic expression) with methylation-side #2 (epithelial-intrinsic methylation),
# build the 4-quadrant map, flag "double-intrinsic" genes, and overlay secreted-protein enrichment (SecAct secretome).
#   x = Epi_eff  (CellDMC epithelial compartment DM: >0 hyper, <0 hypo)
#   y = intrinsic expression vs BACKGROUND (intrinsic_logFC_deconv - median(background))  (>0 up, <0 down in tumour cells)
suppressMessages({ library(ggplot2) })
CANCER <- Sys.getenv("CANCER", "LUAD")
ROOT <- path.expand("~/LungCancer"); SCA <- file.path(ROOT, "singleCell", "Analysis")
OUT  <- file.path(SCA, "double_intrinsic"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
message("== CANCER=", CANCER, " ==")

## ---- inputs ----
rna <- read.delim(file.path(SCA, paste0("intrinsic_", CANCER), paste0(CANCER, "_intrinsic_pergene.tsv")), stringsAsFactors = FALSE)
met <- read.delim(file.path(SCA, paste0("methyl_intrinsic_", CANCER), paste0(CANCER, "_gene_compartment_methyl.tsv")), stringsAsFactors = FALSE)
secretome <- colnames(read.delim(gzfile(file.path(ROOT, "Data", "SecAct.tsv.gz")), nrows = 1, check.names = FALSE))

## ---- merge (RNA gene <-> methyl symbol) ----
m <- merge(rna[, c("gene", "grp", "intrinsic_logFC_deconv", "intrinsic_logFC_luca", "purity_rho")],
           met[, c("symbol", "Epi_eff", "Fib_eff", "IC_eff", "log2FC", "FDR", "n_probe")],
           by.x = "gene", by.y = "symbol")
subs <- c("Hyper->Dn", "Hyper->Up", "Hypo->Up", "Hypo->Dn")
bg_med <- median(m$intrinsic_logFC_deconv[m$grp == "background"], na.rm = TRUE)
m$expr_intrinsic <- m$intrinsic_logFC_deconv - bg_med          # y: bg-centered tumour-cell intrinsic expression
m$is_secreted <- m$gene %in% secretome
message(sprintf("merged genes=%d | background-centred at logFC=%.2f | secretome overlap=%d", nrow(m), bg_med, sum(m$is_secreted)))

## ---- double-intrinsic flag: BOTH meth (Epi) and expr in the subset's expected direction ----
meth_sign <- ifelse(grepl("Hyper", m$grp), 1L, ifelse(grepl("Hypo", m$grp), -1L, 0L))
expr_sign <- ifelse(grepl("Up", m$grp), 1L, ifelse(grepl("Dn", m$grp), -1L, 0L))
m$double_intrinsic <- m$grp %in% subs & sign(m$Epi_eff) == meth_sign & sign(m$expr_intrinsic) == expr_sign
write.table(m, file.path(OUT, paste0(CANCER, "_double_intrinsic_pergene.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

## ---- per-subset summary + secreted enrichment (vs background) ----
bg_sec <- m$is_secreted[m$grp == "background"]
enr <- do.call(rbind, lapply(subs, function(g) {
  sg <- m[m$grp == g, ]; di <- sg[sg$double_intrinsic, ]
  ft <- fisher.test(matrix(c(sum(di$is_secreted), nrow(di) - sum(di$is_secreted),
                             sum(bg_sec), length(bg_sec) - sum(bg_sec)), 2))
  data.frame(subset = g, n = nrow(sg), n_double_intrinsic = nrow(di),
             pct_double = round(100 * nrow(di) / nrow(sg), 1),
             n_secreted_DI = sum(di$is_secreted),
             pct_secreted_DI = round(100 * mean(di$is_secreted), 1),
             secreted_OR = round(ft$estimate, 2), secreted_p = signif(ft$p.value, 3))
}))
cat("\n===== ", CANCER, " : double-intrinsic + secreted enrichment (vs background secreted rate ",
    round(100 * mean(bg_sec), 1), "%) =====\n", sep = ""); print(enr, row.names = FALSE)
write.table(enr, file.path(OUT, paste0(CANCER, "_secreted_enrichment.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

## ---- top secreted double-intrinsic genes in the two headline quadrants ----
top_di_sec <- function(g, ord) {
  d <- m[m$grp == g & m$double_intrinsic & m$is_secreted, ]
  d <- d[order(ord(d$expr_intrinsic)), ]; head(d$gene, 12)
}
cat("\nHyper->Up (escaper) double-intrinsic secreted:", paste(top_di_sec("Hyper->Up", function(x) -x), collapse = ", "), "\n")
cat("Hypo->Up (activation) double-intrinsic secreted:", paste(top_di_sec("Hypo->Up", function(x) -x), collapse = ", "), "\n")
cat("Hyper->Dn (silencing) double-intrinsic secreted:", paste(top_di_sec("Hyper->Dn", function(x) x), collapse = ", "), "\n")

## ---- 4-quadrant figure ----
pal <- c("Hyper->Dn" = "#d62728", "Hyper->Up" = "#ff7f0e", "Hypo->Up" = "#1f77b4", "Hypo->Dn" = "#2ca02c")
dm <- m[m$grp %in% subs, ]; dm$grp <- factor(dm$grp, names(pal))
p <- ggplot() +
  geom_point(data = m[m$grp == "background", ], aes(Epi_eff, expr_intrinsic), colour = "grey85", size = .3) +
  geom_hline(yintercept = 0, lty = 2, colour = "grey50") + geom_vline(xintercept = 0, lty = 2, colour = "grey50") +
  geom_point(data = dm, aes(Epi_eff, expr_intrinsic, colour = grp), size = .8, alpha = .8) +
  geom_point(data = dm[dm$is_secreted, ], aes(Epi_eff, expr_intrinsic), shape = 21, colour = "black", fill = NA, size = 2, stroke = .6) +
  scale_colour_manual(values = pal, name = "DMR-DEG class") +
  annotate("text", x = Inf, y = Inf, label = "escaper\n(hyper & up)", hjust = 1.05, vjust = 1.4, size = 3, colour = "grey30") +
  annotate("text", x = -Inf, y = Inf, label = "activation\n(hypo & up)", hjust = -.05, vjust = 1.4, size = 3, colour = "grey30") +
  annotate("text", x = Inf, y = -Inf, label = "silencing\n(hyper & down)", hjust = 1.05, vjust = -.4, size = 3, colour = "grey30") +
  labs(title = paste0(CANCER, ": double-intrinsic map (circled = secreted protein)"),
       x = "epithelial-intrinsic methylation (CellDMC Epi, tumour-normal)",
       y = "tumour-cell-intrinsic expression (vs background)") +
  coord_cartesian(xlim = quantile(dm$Epi_eff, c(.005, .995), na.rm = TRUE),
                  ylim = quantile(dm$expr_intrinsic, c(.005, .995), na.rm = TRUE)) +
  theme_bw()
ggsave(file.path(OUT, paste0(CANCER, "_quadrant.png")), p, width = 8, height = 6.5, dpi = 150)
cat("DONE_DOUBLE_INTRINSIC\n")
