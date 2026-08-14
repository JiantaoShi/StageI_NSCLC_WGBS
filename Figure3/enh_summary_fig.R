#!/usr/bin/env Rscript
# Summary + figure from the saved per-sample table (fixes Inf/NaN handling).
suppressMessages({ library(ggplot2) })
ANA <- path.expand("~/LungCancer/Analysis")
res <- read.table(file.path(ANA,"stageI_integration_LUAD","LUAD_SE_typical_persample_hg19.tsv"),
                  header=TRUE, sep="\t", stringsAsFactors=FALSE)
res$effect[!is.finite(res$effect)] <- NA

cat("Per-sample enrichment of Hyper+Up distal region (95 LUAD samples, hg19):\n")
for (ft in c("super","typical")) for (ct in c("vs_bgNC","vs_HyperDn")) {
  d <- res[res$feature==ft & res$contrast==ct, ]; e <- d$effect[!is.na(d$effect)]
  k <- sum(e>1); nn <- length(e); bt <- binom.test(k, nn, .5, alternative="greater")
  cat(sprintf("%-8s %-11s: median %s=%.2f (IQR %.2f-%.2f); >1 in %d/%d (%.0f%%), sign p=%.2e; per-sample p<0.05 in %d\n",
      ft, ct, ifelse(ft=="super","OR","fold"), median(e), quantile(e,.25), quantile(e,.75), k, nn, 100*k/nn,
      bt$p.value, sum(d$p<0.05, na.rm=TRUE))) }

res$panel <- ifelse(res$feature=="super","super-enhancer (per-sample OR)","typical enhancer (per-sample fold)")
res$cx <- factor(res$contrast, levels=c("vs_bgNC","vs_HyperDn"), labels=c("vs bg (NC)","vs Hyper+Dn"))
res <- res[is.finite(res$effect), ]
p <- ggplot(res, aes(cx, effect)) +
  geom_hline(yintercept=1, linetype=2, color="grey55") +
  geom_boxplot(width=0.5, outlier.shape=NA, fill="#E41A1C", alpha=0.22) +
  geom_jitter(width=0.12, size=0.8, alpha=0.45, color="#E41A1C") +
  facet_wrap(~panel, scales="free_y") + scale_y_log10() +
  labs(x=NULL, y="per-sample enrichment of Hyper+Up distal region (log)",
       title="LUAD enhancers (hg19-lifted, 95 samples each tested separately)",
       subtitle="distal = both flanks 2-10kb; >1 = Hyper+Up enriched. Super-enhancers enriched; typical H3K27ac not (vs bg)") +
  theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(), plot.title=element_text(size=10), plot.subtitle=element_text(size=8))
ggsave(file.path(ANA,"out_figures","StageI_HyperUp_SE_typical_persample.pdf"), p, width=9, height=4.4)
ggsave(file.path(ANA,"out_figures","StageI_HyperUp_SE_typical_persample.png"), p, width=9, height=4.4, dpi=150)
cat("\nSaved figure.\n")
