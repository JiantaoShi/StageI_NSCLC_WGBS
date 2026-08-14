#!/usr/bin/env Rscript
# Re-run the strict dMM(+/-10kb) filter at a relaxed threshold (reuses saved
# per-gene dMM10; no bedGraph reload) and redo the dPDR High/Low x DEG Fisher.
DMM_CUT <- 0.02
MIN_CPG <- 20L
ANA <- path.expand("~/LungCancer/Analysis")

for (CANCER in "LUSC") {
  DIR <- file.path(ANA, paste0("stageI_PDR_", CANCER))
  d <- read.table(file.path(DIR, paste0(CANCER, "_gene_dMM10.tsv")), header = TRUE, sep = "\t",
                  stringsAsFactors = FALSE)
  strict <- d$symbol[!is.na(d$dMM10) & d$ncpg >= MIN_CPG & abs(d$dMM10) <= DMM_CUT]
  saveRDS(strict, file.path(DIR, paste0(CANCER, "_strict_genes_0.02.rds")))

  u  <- readRDS(file.path(DIR, paste0(CANCER, "_PDR_result.rds")))$universe
  us <- u[u$symbol %in% strict, ]
  med <- median(us$dPDR)
  us$PDR_group <- factor(ifelse(us$dPDR >= med, "High", "Low"), levels = c("High", "Low"))

  fisher_one <- function(eclass) {
    sub  <- if (eclass == "anyDE") us else us[us$expr %in% c(eclass, "NC"), ]
    ecol <- if (eclass == "anyDE") ifelse(sub$expr == "NC", "NC", "DE") else as.character(sub$expr)
    tab  <- table(factor(sub$PDR_group, c("High","Low")),
                  factor(ecol, c(if (eclass=="anyDE") "DE" else eclass, "NC")))
    ft <- fisher.test(tab)
    data.frame(cancer = CANCER, test = paste0(eclass, "|NC"),
               High_ee = tab[1,1], High_NC = tab[1,2], Low_ee = tab[2,1], Low_NC = tab[2,2],
               OR = round(unname(ft$estimate),3), CI_lo = round(ft$conf.int[1],3),
               CI_hi = round(ft$conf.int[2],3), p = signif(ft$p.value,3))
  }
  res <- rbind(fisher_one("Up"), fisher_one("Dn"), fisher_one("anyDE"))
  write.table(res, file.path(DIR, paste0(CANCER, "_PDR_fisher_strict02.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("\n===== %s  STRICT |dMM10|<=%.2f : %d genes -> Fisher universe %d (High=%d, Low=%d) =====\n",
              CANCER, DMM_CUT, length(strict), nrow(us), sum(us$PDR_group=="High"), sum(us$PDR_group=="Low")))
  print(res[, c("test","High_ee","High_NC","Low_ee","Low_NC","OR","CI_lo","CI_hi","p")], row.names = FALSE)
}
