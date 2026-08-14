#!/usr/bin/env Rscript
# =============================================================================
# Extra "hidden-DMR" filter: among the no-DMR remaining genes, compute per-gene
# mean methylation difference (tumour - normal) over TSS+/-10kb from the per-CpG
# MM tracks; drop genes with |dMM(+/-10kb)| > DMM_CUT (potential broad/distal DMR
# the region-based calling missed). Then re-run the dPDR High/Low x DEG Fisher on
# the doubly-filtered set. Env: r46
# =============================================================================
suppressMessages({ library(GenomicRanges) })
ANA     <- path.expand("~/LungCancer/Analysis")
FLANK   <- 10000L
DMM_CUT <- 0.01      # |mean tumour-normal MM over +/-10kb| threshold to REMOVE
MIN_CPG <- 20L       # min shared CpGs in the window to assess a gene

rd_bg <- function(f) read.table(f, sep = "\t", na.strings = c("NA", "NaN"),
                                colClasses = c("character", "NULL", "integer", "numeric"),
                                col.names = c("chr", "x", "pos", "MM"))

for (CANCER in "LUSC") {
  DIR <- file.path(ANA, paste0("stageI_PDR_", CANCER))
  tss <- read.table(file.path(DIR, paste0(CANCER, "_remaining_tss.tsv")), header = TRUE,
                    sep = "\t", stringsAsFactors = FALSE)                # symbol chr pos strand
  rt <- rd_bg(file.path(DIR, "profile", paste0(CANCER, "_tumor.MM.bedGraph")))
  rn <- rd_bg(file.path(DIR, "profile", paste0(CANCER, "_normal.MM.bedGraph")))
  rt <- rt[!is.na(rt$MM), ]; rn <- rn[!is.na(rn$MM), ]

  # shared CpGs (present with cov>=10 in BOTH), per-CpG diff
  mi <- match(paste0(rt$chr, "_", rt$pos), paste0(rn$chr, "_", rn$pos))
  sh <- !is.na(mi)
  cpg <- data.frame(chr = rt$chr[sh], pos = rt$pos[sh], d = rt$MM[sh] - rn$MM[mi[sh]])

  # per-gene mean dMM over +/-10kb
  ov <- findOverlaps(GRanges(cpg$chr, IRanges(cpg$pos, width = 1L)),
                     GRanges(tss$chr, IRanges(tss$pos - FLANK, tss$pos + FLANK)), ignore.strand = TRUE)
  si <- subjectHits(ov)
  tss$dMM10 <- NA_real_; tss$ncpg <- 0L
  m <- tapply(cpg$d[queryHits(ov)], si, mean); n <- tabulate(si, nbins = nrow(tss))
  tss$dMM10[as.integer(names(m))] <- as.numeric(m); tss$ncpg <- n

  assess <- tss$ncpg >= MIN_CPG
  cat(sprintf("\n===== %s : per-gene dMM over TSS+/-10kb =====\n", CANCER))
  cat(sprintf("remaining genes: %d ; assessable (>=%d shared CpGs): %d\n", nrow(tss), MIN_CPG, sum(assess)))
  cat("distribution of dMM10 (assessable):\n"); print(round(quantile(tss$dMM10[assess],
      c(.05,.25,.5,.75,.95), na.rm = TRUE), 4))
  cat("retention |dMM10|<=thr:\n")
  for (thr in c(0.01, 0.02, 0.05)) cat(sprintf("   thr=%.2f -> keep %d (%.1f%% of assessable)\n",
      thr, sum(assess & abs(tss$dMM10) <= thr), 100*mean(abs(tss$dMM10[assess]) <= thr)))

  strict <- tss$symbol[assess & abs(tss$dMM10) <= DMM_CUT]
  write.table(tss[, c("symbol","chr","pos","strand","dMM10","ncpg")],
              file.path(DIR, paste0(CANCER, "_gene_dMM10.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(strict, file.path(DIR, paste0(CANCER, "_strict_genes.rds")))
  cat(sprintf("STRICT set (|dMM10|<=%.2f & assessable): %d genes\n", DMM_CUT, length(strict)))

  # ---- re-run dPDR High/Low x DEG Fisher on the STRICT set ----
  u <- readRDS(file.path(DIR, paste0(CANCER, "_PDR_result.rds")))$universe
  us <- u[u$symbol %in% strict, ]
  med <- median(us$dPDR)
  us$PDR_group <- factor(ifelse(us$dPDR >= med, "High", "Low"), levels = c("High", "Low"))
  fisher_one <- function(eclass) {
    sub <- if (eclass == "anyDE") us else us[us$expr %in% c(eclass, "NC"), ]
    ecol <- if (eclass == "anyDE") ifelse(sub$expr == "NC", "NC", "DE") else as.character(sub$expr)
    tab <- table(factor(sub$PDR_group, c("High","Low")),
                 factor(ecol, c(if (eclass=="anyDE") "DE" else eclass, "NC")))
    ft <- fisher.test(tab)
    data.frame(cancer = CANCER, test = paste0(eclass, "|NC"),
               High_ee = tab[1,1], High_NC = tab[1,2], Low_ee = tab[2,1], Low_NC = tab[2,2],
               OR = round(unname(ft$estimate),3), CI_lo = round(ft$conf.int[1],3),
               CI_hi = round(ft$conf.int[2],3), p = signif(ft$p.value,3))
  }
  res <- rbind(fisher_one("Up"), fisher_one("Dn"), fisher_one("anyDE"))
  write.table(res, file.path(DIR, paste0(CANCER, "_PDR_fisher_strict.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("STRICT Fisher universe: %d (High=%d, Low=%d)\n", nrow(us),
              sum(us$PDR_group=="High"), sum(us$PDR_group=="Low")))
  print(res[, c("test","High_ee","High_NC","Low_ee","Low_NC","OR","CI_lo","CI_hi","p")], row.names = FALSE)
}
