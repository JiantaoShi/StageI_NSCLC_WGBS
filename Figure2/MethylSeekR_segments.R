#!/usr/bin/env Rscript
# =============================================================================
# Figure 2B - step 1: identify PMDs, UMRs and LMRs per sample with MethylSeekR.
#
#   Input : Data/bedgraph/<tag>_Count_CpG.bedGraph.gz   (chr, start, end, M, Um)
#   Output: Data/Segments/<tag>_{PMDs,UMRs,LMRs}.bed    (chr, start, end)
#           Data/Segments/<tag>_segments.rds            (full segment objects)
#           Data/Segments/train/<tag>_{PMD,FDR,UMR_LMR}.pdf   (diagnostics)
#
# Workflow (standard MethylSeekR): PMD segmentation (HMM trained on chr22) ->
# FDR grid to pick the nCpG cutoff giving FDR < 5% at methylation 0.5 ->
# UMR/LMR segmentation. CpG islands (+/- flanks) are masked during FDR calc.
# Env: r46
# =============================================================================

suppressMessages({
  library(GenomicRanges)   # attaches GenomeInfoDb -> keepSeqlevels, seqlengths, etc.
  library(MethylSeekR)
  library(rtracklayer)
  library(regioneR)
  library(BSgenome.Hsapiens.UCSC.hg19)
})

DATA  <- path.expand("~/LungCancer/Data")
IN    <- file.path(DATA, "bedgraph")
OUT   <- file.path(DATA, "Segments")
TRAIN <- file.path(OUT, "train")
dir.create(TRAIN, showWarnings = FALSE, recursive = TRUE)

CORES       <- 12     # MethylSeekR parallelises over chromosomes (shared node -> stay modest)
FDR.CUTOFF  <- 5      # %, max false-discovery rate for LMR/UMR calling
METH.CUTOFF <- 0.5    # methylation level separating (un)methylated CpGs
set.seed(1)           # FDR estimation is randomised -> make it reproducible

genome   <- BSgenome.Hsapiens.UCSC.hg19
sLengths <- seqlengths(genome)
chr.main <- paste0("chr", c(1:22, "X", "Y", "M"))

# CpG islands -> 5 kb windows centred on each island (MethylSeekR vignette idiom)
CGI <- import(file.path(DATA, "hg19_cpgisland.bed"))
CGI <- suppressWarnings(resize(CGI, 5000, fix = "center"))

# ---- read one bedGraph into the (T, M)-per-CpG GRanges MethylSeekR wants ----
read_meth <- function(f) {
  x <- toGRanges(f)                                    # mcols = M (methylated), Um (unmethylated)
  seqlevels(x, pruning.mode = "coarse") <- chr.main[chr.main %in% seqlevels(x)]  # keep main chrs
  x <- sort(x)
  names(mcols(x)) <- c("M", "Um")
  ranges(x) <- IRanges(end(x), end(x))                 # one row per CpG position
  mcols(x)  <- DataFrame(T = x$M + x$Um, M = x$M)      # T = total coverage, M = methylated
  x
}

# ---- full segmentation for one sample ------------------------------------
segment_sample <- function(f) {
  tag  <- sub("_Count_CpG.bedGraph.gz$", "", basename(f))
  message("\n========== ", tag, " ==========")
  meth <- read_meth(f)
  message(tag, ": ", length(meth), " CpGs")

  # 1. PMDs
  PMDs <- segmentPMDs(m = meth, chr.sel = "chr22", seqLengths = sLengths,
                      num.cores = CORES,
                      pdfFilename = file.path(TRAIN, paste0(tag, "_PMD.pdf")))

  # 2. FDR grid -> smallest nCpG cutoff with FDR < FDR.CUTOFF at METH.CUTOFF
  stats <- suppressWarnings(calculateFDRs(m = meth, CGIs = CGI, PMDs = PMDs,
                          num.cores = CORES,
                          pdfFilename = file.path(TRAIN, paste0(tag, "_FDR.pdf"))))
  fdr.row     <- stats$FDRs[as.character(METH.CUTOFF), ]
  nCpG.cutoff <- as.integer(names(fdr.row)[fdr.row < FDR.CUTOFF][1])
  if (is.na(nCpG.cutoff))
    stop(tag, ": no nCpG cutoff reaches FDR < ", FDR.CUTOFF, "%")
  message(sprintf("%s: nCpG.cutoff = %d", tag, nCpG.cutoff))

  # 3. UMRs / LMRs
  #    num.cores = 1 on purpose: segmentUMRsLMRs merges its per-chromosome results
  #    with do.call(c, ...), which errors on mclapply-returned GRanges under this
  #    GenomicRanges version. The per-chromosome loop is cheap, so serial is fine.
  UL <- segmentUMRsLMRs(m = meth, meth.cutoff = METH.CUTOFF, nCpG.cutoff = nCpG.cutoff,
                        PMDs = PMDs, num.cores = 1L, myGenomeSeq = genome,
                        minCover = 5, seqLengths = sLengths,
                        pdfFilename = file.path(TRAIN, paste0(tag, "_UMR_LMR.pdf")))

  # 4. save full objects FIRST (so a downstream hiccup is debuggable without recompute)
  message(tag, ": saving segments rds")
  saveRDS(list(PMDs = PMDs, UMRsLMRs = UL, nCpG.cutoff = nCpG.cutoff),
          file.path(OUT, paste0(tag, "_segments.rds")))

  # 5. write BEDs (chr,start,end) by extracting coordinates directly
  #    (as.data.frame on these GRanges trips a colnames/subscript bug here)
  write_bed <- function(gr, suffix) {
    message(tag, ": writing ", suffix)
    write.table(data.frame(chr = as.character(seqnames(gr)), start = start(gr), end = end(gr)),
                file.path(OUT, paste0(tag, "_", suffix, ".bed")),
                sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
  }
  write_bed(PMDs[PMDs$type == "PMD"], "PMDs")
  write_bed(UL[UL$type == "UMR"],     "UMRs")
  write_bed(UL[UL$type == "LMR"],     "LMRs")
  message(tag, ": all beds written")

  data.frame(sample = tag,
             PMD = sum(PMDs$type == "PMD"),
             UMR = sum(UL$type == "UMR"),
             LMR = sum(UL$type == "LMR"))
}

files <- list.files(IN, pattern = "_Count_CpG.bedGraph.gz$", full.names = TRUE)
res   <- do.call(rbind, lapply(files, segment_sample))
message("\n===== segment counts =====")
print(res, row.names = FALSE)
message("Done. Outputs in ", OUT)
