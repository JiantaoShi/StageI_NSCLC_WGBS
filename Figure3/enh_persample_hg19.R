#!/usr/bin/env Rscript
# Per-sample distal enrichment, LUAD, hg19 (lifted). CORRECTS the earlier super-
# enhancer run (which wrongly used hg38 coords) and adds typical enhancers.
# distal = both flanks 2-10kb. Super (sparse) -> binary overlap OR; Typical (dense
# H3K27ac peaks) -> #peaks/gene fold + Wilcoxon. Aggregate across 95 samples. r46
suppressMessages({ library(GenomicRanges); library(ggplot2) })
DATA <- path.expand("~/LungCancer/Data"); ANA <- path.expand("~/LungCancer/Analysis")
W <- file.path(ANA, "typical_enh_work"); IN <- 2000L; OUT <- 10000L

strand_tab <- read.table(file.path(DATA, "GREATv4.genes.hg19.tsv"), header=F, sep="\t", skip=1,
                         comment.char="", col.names=c("e","chr","pos","strand","sym"), stringsAsFactors=F)
strand_tab <- strand_tab[!duplicated(strand_tab$sym), ]
g <- read.table(file.path(ANA,"stageI_integration_LUAD","LUAD_promoter_DMR_DEG_genes.tsv"), header=T, sep="\t", stringsAsFactors=F)
g$strand <- strand_tab$strand[match(g$symbol, strand_tab$sym)]; g <- g[!is.na(g$strand), ]; n <- nrow(g)
up <- GRanges(g$chr, IRanges(pmax(1L,g$pos-OUT), g$pos-IN)); dn <- GRanges(g$chr, IRanges(g$pos+IN, g$pos+OUT))
gr <- c(up,dn); gi <- c(seq_len(n), seq_len(n))
idx <- list(HyperUp=which(g$methyl=="Hyper"&g$expr=="Up"), HyperDn=which(g$methyl=="Hyper"&g$expr=="Dn"), bgNC=which(g$expr=="NC"))
or_cc <- function(a,b,c,d) ((a+0.5)*(d+0.5))/((b+0.5)*(c+0.5))
ngene <- function(peaks) as.integer(tapply(countOverlaps(gr, peaks), gi, sum)[as.character(seq_len(n))])

read_bed <- function(f) read.table(f, sep="\t", colClasses=c("character","integer","integer","character"),
                                   col.names=c("chr","start","end","sample"))

## ---- SUPER (binary overlap OR) ----
sup <- read_bed(file.path(DATA,"cenhancer","LUAD_super_enhancer.hg19.bed")); sup_by <- split(sup, sup$sample)
srows <- list()
for (s in names(sup_by)) { se <- GRanges(sup_by[[s]]$chr, IRanges(sup_by[[s]]$start+1L, sup_by[[s]]$end))
  has <- as.logical(tapply(overlapsAny(gr, se), gi, any)[as.character(seq_len(n))])
  for (ct in c("vs_bgNC","vs_HyperDn")) { B <- if(ct=="vs_bgNC") idx$bgNC else idx$HyperDn
    a<-sum(has[idx$HyperUp]); b<-length(idx$HyperUp)-a; c<-sum(has[B]); d<-length(B)-c
    srows[[length(srows)+1]] <- data.frame(feature="super", sample=s, contrast=ct, effect=or_cc(a,b,c,d),
                                            p=fisher.test(matrix(c(a,c,b,d),2))$p.value) } }

## ---- TYPICAL (count fold + Wilcoxon) ----
typ <- read_bed(file.path(DATA,"cenhancer","LUAD_typical_enhancer.hg19.bed")); typ_by <- split(seq_len(nrow(typ)), typ$sample)
trows <- list()
for (s in names(typ_by)) { r <- typ[typ_by[[s]], ]; pk <- GRanges(r$chr, IRanges(r$start+1L, r$end))
  nv <- ngene(pk)
  for (ct in c("vs_bgNC","vs_HyperDn")) { B <- if(ct=="vs_bgNC") idx$bgNC else idx$HyperDn
    trows[[length(trows)+1]] <- data.frame(feature="typical", sample=s, contrast=ct,
      effect=mean(nv[idx$HyperUp])/mean(nv[B]),
      p=suppressWarnings(wilcox.test(nv[idx$HyperUp], nv[B], alternative="greater")$p.value)) } }

res <- rbind(do.call(rbind,srows), do.call(rbind,trows))
res$effect <- round(res$effect,3); res$p <- signif(res$p,3)
write.table(res, file.path(ANA,"stageI_integration_LUAD","LUAD_SE_typical_persample_hg19.tsv"), sep="\t", quote=F, row.names=F)

cat(sprintf("LUAD 95 samples, hg19. HyperUp=%d HyperDn=%d bg=%d\n", length(idx$HyperUp),length(idx$HyperDn),length(idx$bgNC)))
for (ft in c("super","typical")) for (ct in c("vs_bgNC","vs_HyperDn")) {
  d <- res[res$feature==ft & res$contrast==ct, ]; k <- sum(d$effect>1); bt <- binom.test(k, nrow(d), .5, alternative="greater")
  cat(sprintf("%-8s HyperUp %-11s: median %s=%.2f (IQR %.2f-%.2f); >1 in %d/%d (%.0f%%), sign p=%.2e; per-sample p<0.05 in %d\n",
      ft, ct, ifelse(ft=="super","OR","fold"), median(d$effect), quantile(d$effect,.25), quantile(d$effect,.75), k, nrow(d), 100*k/nrow(d), bt$p.value, sum(d$p<0.05))) }

## ---- figure ----
res$panel <- ifelse(res$feature=="super","super-enhancer (per-sample OR)","typical enhancer (per-sample fold)")
res$cx <- factor(res$contrast, levels=c("vs_bgNC","vs_HyperDn"), labels=c("vs bg (NC)","vs Hyper+Dn"))
p <- ggplot(res, aes(cx, effect)) +
  geom_hline(yintercept=1, linetype=2, color="grey55") +
  geom_boxplot(width=0.5, outlier.shape=NA, fill="#E41A1C", alpha=0.22) +
  geom_jitter(width=0.12, size=0.8, alpha=0.45, color="#E41A1C") +
  facet_wrap(~panel, scales="free_y") + scale_y_log10() +
  labs(x=NULL, y="per-sample enrichment of Hyper+Up distal region (log scale)",
       title="LUAD enhancers (hg19-lifted): Hyper+Up genes' distal regions, 95 samples each tested separately",
       subtitle="distal = both flanks 2-10kb; boxplot of 95 per-sample values; >1 = Hyper+Up enriched") +
  theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(), plot.title=element_text(size=9.5), plot.subtitle=element_text(size=8.5))
ggsave(file.path(ANA,"out_figures","StageI_HyperUp_SE_typical_persample.pdf"), p, width=9, height=4.4)
ggsave(file.path(ANA,"out_figures","StageI_HyperUp_SE_typical_persample.png"), p, width=9, height=4.4, dpi=150)
cat("\nSaved corrected super + typical per-sample tables + figure.\n")
