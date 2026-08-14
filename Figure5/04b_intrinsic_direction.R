#!/usr/bin/env Rscript
# 04b_intrinsic_direction.R  (env: CANCER = LUAD|LUSC)
# Analysis #2: is each DMR-DEG subset a cell-INTRINSIC change within tumour cells?
# tumour-cell expr = per-sample-normalized Z_tumor (BayesPrism), averaged over tumours.
# intrinsic_logFC_deconv = log2(TCGA tumour-cell CPM / LuCA normal-epithelium CPM)  [primary, cross-dataset]
# intrinsic_logFC_luca   = log2(LuCA malignant CPM   / LuCA normal-epithelium CPM)  [batch-free cross-check]
# Read: Up-subset logFC>0 => real epigenetic activation IN tumour cells.
#       Dn-subset logFC<0  => intrinsic silencing of epithelial program;  ~0 => pure composition/dilution.
# Always judge subset-vs-BACKGROUND (controls global cross-dataset offset).
suppressMessages(library(ggplot2))
CANCER <- Sys.getenv("CANCER", "LUAD")
ROOT <- path.expand("~/LungCancer"); SCA <- file.path(ROOT, "singleCell", "Analysis")
OUT  <- file.path(SCA, paste0("intrinsic_", CANCER)); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
message("==== CANCER = ", CANCER, " ====")

## LuCA pseudobulk reference (Stage 1) ---------------------------------------
lu <- read.csv(file.path(SCA, "luca_epi_pseudobulk_cpm.csv"), stringsAsFactors = FALSE)

## Z_tumor -> per-sample CPM -> mean tumour-cell CPM (tumour samples only) ----
z <- as.matrix(read.csv(file.path(SCA, paste0("bayesprism_", CANCER), "Z_tumor.csv"),
                        row.names = 1, check.names = FALSE))
stype <- suppressWarnings(as.integer(substr(rownames(z), 14, 15)))
z <- z[!is.na(stype) & stype >= 1 & stype <= 9, , drop = FALSE]
message(sprintf("tumour samples used: %d", nrow(z)))
zc <- z / rowSums(z) * 1e6
tumorcell_cpm <- colMeans(zc)

## assemble per-gene table (match by symbol) --------------------------------
g <- intersect(names(tumorcell_cpm), lu$gene)
message(sprintf("genes matched (Z_tumor ∩ LuCA): %d", length(g)))
tab <- data.frame(gene = g,
  tumorcell_cpm  = tumorcell_cpm[g],
  normal_epi_cpm = lu$normal_epi_cpm[match(g, lu$gene)],
  malignant_cpm  = lu$malignant_cpm[match(g, lu$gene)], stringsAsFactors = FALSE)
tab$intrinsic_logFC_deconv <- log2((tab$tumorcell_cpm + 1) / (tab$normal_epi_cpm + 1))
tab$intrinsic_logFC_luca   <- log2((tab$malignant_cpm + 1) / (tab$normal_epi_cpm + 1))

## DMR-DEG subset labels + bring in #1 purity rho ---------------------------
integ <- read.delim(file.path(ROOT, "Analysis", paste0("stageI_integration_", CANCER),
                    paste0(CANCER, "_promoter_DMR_DEG_genes.tsv")), stringsAsFactors = FALSE)
integ$grp <- with(integ, ifelse(methyl == "Hyper" & expr == "Dn", "Hyper->Dn",
                         ifelse(methyl == "Hypo"  & expr == "Up", "Hypo->Up",
                         ifelse(methyl == "Hyper" & expr == "Up", "Hyper->Up",
                         ifelse(methyl == "Hypo"  & expr == "Dn", "Hypo->Dn",
                         ifelse(methyl == "NC"    & expr == "NC", "background", "other"))))))
tab$grp <- integ$grp[match(tab$gene, integ$symbol)]
rho_f <- file.path(SCA, paste0("purity_deg_corr_", CANCER), paste0(CANCER, "_pergene_rho_all.rds"))
if (file.exists(rho_f)) { rr <- readRDS(rho_f); tab$purity_rho <- rr$rho[match(tab$gene, rr$gene)] }
tab <- tab[!is.na(tab$grp), ]

## summarize by subset vs background ----------------------------------------
expect <- function(x) if (grepl("Up", x)) 1L else if (grepl("Dn|Down", x)) -1L else 0L
summ <- function(col) {
  bg <- tab[[col]][tab$grp == "background"]
  do.call(rbind, lapply(c("Hyper->Dn", "Hypo->Dn", "Hypo->Up", "Hyper->Up"), function(gg) {
    v <- tab[[col]][tab$grp == gg]; es <- expect(gg)
    data.frame(group = gg, n = length(v), median_logFC = round(median(v), 3),
      pct_up = round(mean(v > 0) * 100, 1),
      pct_expected = round(mean(sign(v) == es) * 100, 1),
      wilcox_p_vs0  = signif(suppressWarnings(wilcox.test(v, mu = 0)$p.value), 3),
      wilcox_p_vsBG = signif(suppressWarnings(wilcox.test(v, bg)$p.value), 3))
  }))
}
sD <- summ("intrinsic_logFC_deconv"); sL <- summ("intrinsic_logFC_luca")
cat("\n===== ", CANCER, " : intrinsic logFC = TCGA tumour-cell / LuCA normal-epi (primary) =====\n"); print(sD, row.names = FALSE)
cat("\n===== ", CANCER, " : intrinsic logFC = LuCA malignant / LuCA normal-epi (batch-free) =====\n"); print(sL, row.names = FALSE)
cat(sprintf("\nbackground median: deconv=%.2f  luca=%.2f\n",
            median(tab$intrinsic_logFC_deconv[tab$grp=="background"]),
            median(tab$intrinsic_logFC_luca[tab$grp=="background"])))

## outputs ------------------------------------------------------------------
write.table(tab, file.path(OUT, paste0(CANCER, "_intrinsic_pergene.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sD, file.path(OUT, paste0(CANCER, "_summary_deconv.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sL, file.path(OUT, paste0(CANCER, "_summary_luca.tsv")),   sep = "\t", quote = FALSE, row.names = FALSE)
lev <- c("Hyper->Dn", "Hypo->Dn", "background", "Hypo->Up", "Hyper->Up")
ds <- tab[tab$grp %in% lev, ]
for (v in c("deconv", "luca")) {
  col <- paste0("intrinsic_logFC_", v)
  p <- ggplot(ds, aes(factor(grp, lev), .data[[col]], fill = factor(grp, lev))) +
    geom_boxplot(outlier.size = .3) + geom_hline(yintercept = 0, lty = 2) +
    labs(title = sprintf("%s: intrinsic logFC (%s) by DMR-DEG class", CANCER, v),
         x = NULL, y = "log2(tumour-cell / normal-epithelium)") +
    theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
  ggsave(file.path(OUT, paste0(CANCER, "_intrinsic_", v, ".png")), p, width = 7, height = 4.5, dpi = 150)
}
if ("purity_rho" %in% names(tab)) {
  p2 <- ggplot(ds, aes(purity_rho, intrinsic_logFC_deconv, colour = factor(grp, lev))) +
    geom_point(size = .4, alpha = .5) + geom_hline(yintercept = 0, lty = 2) + geom_vline(xintercept = 0, lty = 2) +
    labs(title = paste0(CANCER, ": #1 purity rho vs #2 intrinsic logFC"),
         x = "within-tumour purity rho (#1)", y = "intrinsic logFC deconv (#2)", colour = NULL) + theme_bw()
  ggsave(file.path(OUT, paste0(CANCER, "_rho_vs_intrinsic.png")), p2, width = 7, height = 5, dpi = 150)
}
cat("DONE_INTRINSIC\n")
