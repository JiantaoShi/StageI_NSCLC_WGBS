#!/usr/bin/env Rscript
# Secreted-protein enrichment across all 4 promoter-methyl x expression groups
# (Hyper/Hypo x Up/Dn) vs bg(NC), LUAD & LUSC. Secreted set = SecAct column genes.
suppressMessages({ library(ggplot2) })
DATA <- path.expand("~/LungCancer/Data"); ANA <- path.expand("~/LungCancer/Analysis")
sec <- unique(strsplit(readLines(gzfile(file.path(DATA,"SecAct.tsv.gz")), n=1), "\t")[[1]])
sec <- sec[nzchar(sec)]
cat(sprintf("Secreted-protein genes: %d\n", length(sec)))
star <- function(p) ifelse(p<1e-3,"***",ifelse(p<1e-2,"**",ifelse(p<0.05,"*","")))
grp_def <- list("Hyper+Up"=c("Hyper","Up"), "Hyper+Dn"=c("Hyper","Dn"),
                "Hypo+Up"=c("Hypo","Up"),   "Hypo+Dn"=c("Hypo","Dn"))
glev <- c(names(grp_def), "bg (NC)")

summ <- list(); genes_out <- list()
for (CANCER in c("LUAD","LUSC")) {
  g <- read.table(file.path(ANA,paste0("stageI_integration_",CANCER),paste0(CANCER,"_promoter_DMR_DEG_genes.tsv")),
                  header=T, sep="\t", stringsAsFactors=F)
  g$is_sec <- g$symbol %in% sec
  bg <- g[g$expr=="NC", ]; bgsec <- sum(bg$is_sec); bgnon <- sum(!bg$is_sec)
  cat(sprintf("\n================ %s (bg NC secreted %.1f%%) ================\n", CANCER, 100*mean(bg$is_sec)))
  for (nm in names(grp_def)) {
    d <- g[g$methyl==grp_def[[nm]][1] & g$expr==grp_def[[nm]][2], ]
    a <- sum(d$is_sec); b <- sum(!d$is_sec)
    ft <- fisher.test(matrix(c(a,b,bgsec,bgnon),2))
    summ[[length(summ)+1]] <- data.frame(cancer=CANCER, group=nm, n=nrow(d), n_sec=a,
      pct=round(100*a/nrow(d),1), OR=round(unname(ft$estimate),2), p=signif(ft$p.value,3), sig=star(ft$p.value))
    ds <- d[d$is_sec, c("symbol","log2FC","FDR")]; ds <- ds[order(-ds$log2FC), ]
    if (nrow(ds)) genes_out[[length(genes_out)+1]] <- data.frame(cancer=CANCER, group=nm, ds)
    cat(sprintf("%-9s: n=%3d secreted=%2d (%.1f%%) OR=%.2f p=%.3g  %s\n", nm, nrow(d), a, 100*a/nrow(d), ft$estimate, ft$p.value, star(ft$p.value)))
  }
  # add bg row for plotting
  summ[[length(summ)+1]] <- data.frame(cancer=CANCER, group="bg (NC)", n=nrow(bg), n_sec=bgsec,
    pct=round(100*mean(bg$is_sec),1), OR=1, p=NA, sig="")
}
S <- do.call(rbind, summ); S$group <- factor(S$group, glev)
G <- do.call(rbind, genes_out)
write.table(S, file.path(ANA,"stageI_fourgroup_secreted_summary.tsv"), sep="\t", quote=F, row.names=F)
write.table(G, file.path(ANA,"stageI_fourgroup_secreted_genes.tsv"), sep="\t", quote=F, row.names=F)

cat("\n===== summary table =====\n"); print(S[,c("cancer","group","n","n_sec","pct","OR","p","sig")], row.names=F)

# ---- figure: secreted% by group x cancer ----
col <- c("Hyper+Up"="#E41A1C","Hyper+Dn"="#FB9A99","Hypo+Up"="#1F78B4","Hypo+Dn"="#A6CEE3","bg (NC)"="grey62")
p <- ggplot(S, aes(group, pct, fill=group)) +
  geom_col(width=.7) + geom_text(aes(label=ifelse(sig=="", sprintf("%.0f%%",pct), sprintf("%.0f%%\nOR %.1f%s",pct,OR,sig))), vjust=-.25, size=2.7, lineheight=.85) +
  facet_wrap(~cancer) + scale_fill_manual(values=col, guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0,.2))) +
  labs(x=NULL, y="% secreted-protein genes (SecAct)",
       title="Secreted proteins across promoter-methylation x expression groups (Stage I)",
       subtitle="secreted% and Fisher OR vs bg(NC); SecAct 1170 secreted genes. Hyper=red, Hypo=blue, dark=Up/light=Dn") +
  theme_bw(base_size=11) + theme(panel.grid.major.x=element_blank(), panel.grid.minor=element_blank(),
    plot.title=element_text(size=10.5), plot.subtitle=element_text(size=8), axis.text.x=element_text(size=8.5))
ggsave(file.path(ANA,"out_figures","StageI_fourgroup_secreted.pdf"), p, width=9, height=4.4)
ggsave(file.path(ANA,"out_figures","StageI_fourgroup_secreted.png"), p, width=9, height=4.4, dpi=150)
cat("\nSaved four-group secreted summary + genes + figure.\n")
