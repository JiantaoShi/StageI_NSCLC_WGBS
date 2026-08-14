#!/usr/bin/env Rscript
# =============================================================================
# Distal FANTOM5-enhancer enrichment for Hyper-promoter genes split by expression.
# OFFICIAL version: distal = BOTH flanks 2-10kb  (upstream [TSS-10k,TSS-2k] AND
# downstream [TSS+2k,TSS+10k]); promoter (+/-2kb) excluded. This window is the
# statistical optimum from the window scan (same ~1.9x effect, best p ~1e-7).
# Feature = Data/enhancer/hg19_enhancer.bed (shared). Env: r46
# =============================================================================
suppressMessages({ library(GenomicRanges) })
DATA <- path.expand("~/LungCancer/Data"); ANA <- path.expand("~/LungCancer/Analysis")
IN <- 2000L; OUT <- 10000L; SIDE <- "both"; set.seed(1); NPERM <- 10000L

strand_tab <- read.table(file.path(DATA, "GREATv4.genes.hg19.tsv"), header = FALSE, sep = "\t",
                         skip = 1, comment.char = "", col.names = c("ensg","chr","pos","strand","symbol"),
                         stringsAsFactors = FALSE)
strand_tab <- strand_tab[!duplicated(strand_tab$symbol), ]
enh <- read.table(file.path(DATA, "enhancer", "hg19_enhancer.bed"), sep = "\t")
enh <- reduce(GRanges(enh[[1]], IRanges(enh[[2]] + 1L, enh[[3]])))
cov_width <- function(reg, f) { h <- findOverlaps(reg, f); out <- integer(length(reg))
  if (length(h)) { w <- tapply(width(pintersect(reg[queryHits(h)], f[subjectHits(h)])), queryHits(h), sum)
                   out[as.integer(names(w))] <- as.integer(w) }; out }

# distal intervals (1 per gene for "up", 2 per gene for "both"); returns gr + gene index
distal_intervals <- function(g) {
  if (SIDE == "up") {
    s <- ifelse(g$strand=="+", g$pos-OUT, g$pos+IN); e <- ifelse(g$strand=="+", g$pos-IN, g$pos+OUT)
    list(gr = GRanges(g$chr, IRanges(pmax(1L,s), e)), gi = seq_len(nrow(g)))
  } else {
    up <- GRanges(g$chr, IRanges(pmax(1L, g$pos-OUT), g$pos-IN)); dn <- GRanges(g$chr, IRanges(g$pos+IN, g$pos+OUT))
    list(gr = c(up, dn), gi = c(seq_len(nrow(g)), seq_len(nrow(g))))
  }
}
by_gene <- function(x, gi, n) as.numeric(tapply(x, gi, sum)[as.character(seq_len(n))])

for (CANCER in c("LUAD", "LUSC")) {
  g <- read.table(file.path(ANA, paste0("stageI_integration_", CANCER),
                  paste0(CANCER, "_promoter_DMR_DEG_genes.tsv")), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  g$strand <- strand_tab$strand[match(g$symbol, strand_tab$symbol)]; g <- g[!is.na(g$strand), ]
  di <- distal_intervals(g); n <- nrow(g)
  g$n_enh   <- as.integer(by_gene(countOverlaps(di$gr, enh), di$gi, n))
  g$has_enh <- g$n_enh > 0
  g$covfrac <- by_gene(cov_width(di$gr, enh), di$gi, n) / by_gene(width(di$gr), di$gi, n)

  grp <- list(HyperUp = which(g$methyl=="Hyper"&g$expr=="Up"), HyperDn = which(g$methyl=="Hyper"&g$expr=="Dn"),
              HyperNC = which(g$methyl=="Hyper"&g$expr=="NC"), bgNC = which(g$expr=="NC"))
  bgv <- g$n_enh[grp$bgNC]
  cat(sprintf("\n=========== %s (distal = %s %d-%d kb ; enhancers=%d) ===========\n",
              CANCER, SIDE, IN/1000, OUT/1000, length(enh)))
  st <- data.frame(group=names(grp), n=sapply(grp,length),
                   pct_enh=sapply(grp,function(i) round(100*mean(g$has_enh[i]),1)),
                   mean_nenh=sapply(grp,function(i) round(mean(g$n_enh[i]),3)))
  print(st, row.names=FALSE)

  fisher_bin <- function(a,b){ tab <- rbind(table(factor(g$has_enh[a],c(TRUE,FALSE))), table(factor(g$has_enh[b],c(TRUE,FALSE))))
    ft <- fisher.test(tab); c(OR=unname(ft$estimate), p=ft$p.value) }
  perm <- function(i){ obs<-mean(g$n_enh[i]); null<-replicate(NPERM, mean(sample(bgv,length(i)))); c(fold=obs/mean(bgv), perm_p=(sum(null>=obs)+1)/(NPERM+1)) }
  contr <- function(nm,a,b,up){ fb<-fisher_bin(a,b)
    wp<-suppressWarnings(wilcox.test(g$n_enh[a],g$n_enh[b],alternative="greater")$p.value); pf<-if(up)perm(a)else c(fold=NA,perm_p=NA)
    data.frame(cancer=CANCER,contrast=nm,OR_enh=round(fb["OR"],3),fisher_p=signif(fb["p"],3),wilcox_p_gt=signif(wp,3),nenh_fold=round(pf["fold"],3),perm_p=signif(pf["perm_p"],3)) }
  res <- rbind(contr("HyperUp vs bgNC",grp$HyperUp,grp$bgNC,TRUE), contr("HyperDn vs bgNC",grp$HyperDn,grp$bgNC,TRUE), contr("HyperUp vs HyperDn",grp$HyperUp,grp$HyperDn,FALSE))
  cat("\n--- enrichment tests (one-sided) ---\n"); print(res, row.names=FALSE)
  write.table(res, file.path(ANA, paste0("stageI_integration_",CANCER), paste0(CANCER,"_FANTOM_distal_enrich.tsv")), sep="\t", quote=FALSE, row.names=FALSE)
  write.table(g[,c("symbol","chr","pos","strand","methyl","expr","has_enh","n_enh","covfrac")],
              file.path(ANA, paste0("stageI_integration_",CANCER), paste0(CANCER,"_FANTOM_distal_pergene.tsv")), sep="\t", quote=FALSE, row.names=FALSE)
}
cat("\nDone (both-flanks 2-10kb official version).\n")
