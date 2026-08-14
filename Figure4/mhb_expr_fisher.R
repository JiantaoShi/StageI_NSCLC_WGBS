#!/usr/bin/env Rscript
# Figure 4C: promoter MHB overlap versus Stage I differential expression in LUSC.
# The analysis is restricted to promoters with no assigned DMR, absolute mean
# methylation change <= 0.02 over TSS +/- 10 kb, and sufficient read coverage.

suppressMessages({
  library(data.table)
  library(GenomicRanges)
})

ROOT <- Sys.getenv("LUNGCANCER_ROOT", path.expand("~/LungCancer"))
DATA <- file.path(ROOT, "Data")
ANA <- file.path(ROOT, "Analysis")
CANCER <- "LUSC"

bed_gr <- function(d) {
  GRanges(d[[1]], IRanges(d[[2]] + 1L, d[[3]]))
}

dir_path <- file.path(ANA, paste0("stageI_PDR_", CANCER))
prom <- fread(
  file.path(dir_path, paste0(CANCER, "_remaining_promoters_1kb.bed")),
  col.names = c("chr", "start", "end", "symbol")
)
prom_gr <- bed_gr(prom)
mhb <- bed_gr(fread(file.path(DATA, "MHB", paste0(CANCER, ".txt")), select = 1:3))
prom[, MHB := countOverlaps(prom_gr, mhb, ignore.strand = TRUE) > 0]

strict <- readRDS(file.path(dir_path, paste0(CANCER, "_strict_genes_0.02.rds")))
covered <- readRDS(file.path(dir_path, paste0(CANCER, "_PDR_result.rds")))$universe$symbol
deg <- fread(
  file.path(ANA, paste0("stageI_DEG_", CANCER),
            paste0(CANCER, "_StageI_vs_Normal_DEG.tsv")),
  select = c("gene", "DE")
)
prom[, expr := c(Up = "Up", Down = "Dn", NS = "NC")[deg$DE[match(symbol, deg$gene)]]]
prom <- prom[symbol %in% strict & symbol %in% covered & !is.na(expr)]

run_fisher <- function(case, ref = "NC") {
  d <- prom[expr %in% c(case, ref)]
  tab <- table(
    factor(ifelse(d$MHB, "MHB", "noMHB"), levels = c("MHB", "noMHB")),
    factor(d$expr, levels = c(case, ref))
  )
  fit <- fisher.test(tab)
  data.table(
    cancer = CANCER,
    mhb_set = "tumour",
    universe = "strict02_covered",
    test = paste(case, ref, sep = "|"),
    case = case,
    ref = ref,
    n = nrow(d),
    MHB_case = tab[1, 1],
    MHB_ref = tab[1, 2],
    noMHB_case = tab[2, 1],
    noMHB_ref = tab[2, 2],
    OR = unname(fit$estimate),
    CI_lo = fit$conf.int[1],
    CI_hi = fit$conf.int[2],
    p = fit$p.value
  )
}

result <- rbindlist(list(run_fisher("Up"), run_fisher("Dn")))
fwrite(result, file.path(ANA, "StageI_MHB_expr_fisher.tsv"), sep = "\t")
fwrite(
  prom[, .(symbol, chr, start, end, MHB, expr)],
  file.path(dir_path, paste0(CANCER, "_MHB_DEG_genes.tsv")),
  sep = "\t"
)
print(result)
