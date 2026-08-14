#!/usr/bin/env Rscript
# 05b_dmr_methyl_intrinsic.R  (env: CANCER)
# Stage B of the methylation-side symmetric validation (#2), 450K.
# Map CellDMC per-probe compartment effects onto the 4 DMR-DEG subsets (promoter TSS +-2kb) and ask:
# is each subset's promoter methylation change EPITHELIAL-intrinsic (Epi effect, symmetric to RNA tumour-cell)
# or COMPOSITION (carried by Fib / IC instead, Epi ~ 0)?
suppressMessages({ library(GenomicRanges); library(ggplot2) })
CANCER <- Sys.getenv("CANCER", "LUAD")
ROOT <- path.expand("~/LungCancer"); SCA <- file.path(ROOT, "singleCell", "Analysis")
OUT  <- file.path(SCA, paste0("methyl_intrinsic_", CANCER)); WIN <- 2000L
message("== CANCER=", CANCER, " ==")

## per-probe CellDMC compartment effects
cd <- read.delim(file.path(OUT, paste0(CANCER, "_CellDMC_perprobe.tsv")), stringsAsFactors = FALSE)

## probe coords (hg19) + attach effects
load(file.path(ROOT, "Data", "RnBeads_450K_hg19_Probes_GR.RData"))
pg <- RnBeads_450K_hg19_GR
pg <- pg[names(pg) %in% cd$probe]
mm <- match(names(pg), cd$probe)
mcols(pg)$Epi <- cd$Epi_est[mm]; mcols(pg)$Fib <- cd$Fib_est[mm]; mcols(pg)$IC <- cd$IC_est[mm]

## integration gene list -> subset labels; ensure TSS coords present
integ <- read.delim(file.path(ROOT, "Analysis", paste0("stageI_integration_", CANCER),
                    paste0(CANCER, "_promoter_DMR_DEG_genes.tsv")), stringsAsFactors = FALSE)
if (!all(c("chr", "pos") %in% colnames(integ))) {
  gv <- read.delim(file.path(ROOT, "Data", "GREATv4.genes.hg19.tsv"))
  names(gv)[names(gv) %in% c("CHROM","POS","STRAND","Symbol")] <- c("chr","pos","strand","symbol")[
    match(names(gv)[names(gv) %in% c("CHROM","POS","STRAND","Symbol")], c("CHROM","POS","STRAND","Symbol"))]
  m <- match(integ$symbol, gv$symbol); integ$chr <- gv$chr[m]; integ$pos <- gv$pos[m]
}
integ <- integ[!is.na(integ$pos), ]
integ$grp <- with(integ, ifelse(methyl=="Hyper"&expr=="Dn","Hyper->Dn",
                         ifelse(methyl=="Hyper"&expr=="Up","Hyper->Up",
                         ifelse(methyl=="Hypo" &expr=="Up","Hypo->Up",
                         ifelse(methyl=="Hypo" &expr=="Dn","Hypo->Dn",
                         ifelse(methyl=="NC"   &expr=="NC","background","other"))))))

## promoter GR (TSS +- WIN) -> overlap probes -> gene-level mean compartment effect
prom <- GRanges(integ$chr, IRanges(pmax(1L, integ$pos - WIN), integ$pos + WIN))
ov <- findOverlaps(prom, pg)
ef <- data.frame(gi = queryHits(ov),
                 Epi = mcols(pg)$Epi[subjectHits(ov)],
                 Fib = mcols(pg)$Fib[subjectHits(ov)],
                 IC  = mcols(pg)$IC[subjectHits(ov)])
gm <- aggregate(cbind(Epi, Fib, IC) ~ gi, ef, mean)
integ$Epi_eff <- NA_real_; integ$Fib_eff <- NA_real_; integ$IC_eff <- NA_real_; integ$n_probe <- 0L
integ$Epi_eff[gm$gi] <- gm$Epi; integ$Fib_eff[gm$gi] <- gm$Fib; integ$IC_eff[gm$gi] <- gm$IC
tn <- table(queryHits(ov)); integ$n_probe[as.integer(names(tn))] <- as.integer(tn)

subs <- c("Hyper->Dn","Hyper->Up","Hypo->Up","Hypo->Dn","background")
tab <- integ[!is.na(integ$Epi_eff) & integ$grp %in% subs, ]
cat("genes with >=1 promoter 450K probe, by subset:\n"); print(table(tab$grp))

## summarize: expected epithelial-intrinsic direction (Hyper subsets +, Hypo subsets -)
exp_dir <- function(g) if (grepl("Hyper", g)) 1L else if (grepl("Hypo", g)) -1L else 0L
summ <- function(col) {
  bg <- tab[[col]][tab$grp == "background"]
  do.call(rbind, lapply(c("Hyper->Dn","Hyper->Up","Hypo->Up","Hypo->Dn"), function(g) {
    v <- tab[[col]][tab$grp == g]; es <- exp_dir(g)
    data.frame(group = g, n = length(v), median_eff = round(median(v), 4),
      pct_expected = round(mean(sign(v) == es) * 100, 1),
      p_vs0  = signif(suppressWarnings(wilcox.test(v, mu = 0)$p.value), 3),
      p_vsBG = signif(suppressWarnings(wilcox.test(v, bg)$p.value), 3))
  }))
}
cat("\n===== ", CANCER, " Epi (EPITHELIAL-intrinsic) promoter methylation effect =====\n"); print(summ("Epi_eff"), row.names = FALSE)
cat("\n===== Fib effect =====\n"); print(summ("Fib_eff"), row.names = FALSE)
cat("\n===== IC effect =====\n");  print(summ("IC_eff"),  row.names = FALSE)
cat(sprintf("background median Epi effect: %.4f\n", median(tab$Epi_eff[tab$grp=="background"])))

write.table(integ, file.path(OUT, paste0(CANCER, "_gene_compartment_methyl.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
lev <- c("Hyper->Dn","Hyper->Up","background","Hypo->Up","Hypo->Dn")
p <- ggplot(tab[tab$grp %in% lev, ], aes(factor(grp, lev), Epi_eff, fill = factor(grp, lev))) +
  geom_boxplot(outlier.size = .3) + geom_hline(yintercept = 0, lty = 2) +
  labs(title = paste0(CANCER, ": epithelial-intrinsic promoter methylation (CellDMC Epi)"),
       x = NULL, y = "Epi compartment DM (tumour - normal)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
ggsave(file.path(OUT, paste0(CANCER, "_Epi_intrinsic_by_subset.png")), p, width = 7, height = 4.5, dpi = 150)
cat("DONE_METHYL_INTRINSIC\n")
