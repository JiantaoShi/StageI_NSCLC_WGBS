#!/bin/bash
# =============================================================================
# Figure 2B - step 2: call HMRs (highly-methylated regions) per sample as the
# genome MINUS (PMD u UMR u LMR u N-gaps); keep pieces > 10 bp, drop chrM.
# Inputs : Data/Segments/{sample}_{PMDs,UMRs,LMRs}.bed  (from MethylSeekR step)
#          Data/hg19_chrom.bed  (main chromosomes chr1-22,X,Y,M)
#          Data/hg19_N_gaps.bed (UCSC assembly gaps)
# Output : Data/Segments/{sample}_HMRs.bed
# Env    : rmeth (bedtools)
# =============================================================================
set -euo pipefail

DATA="$HOME/LungCancer/Data"
SEG="$DATA/Segments"
CHROM="$DATA/hg19_chrom.bed"
GAPS="$DATA/hg19_N_gaps.bed"

for pmd in "$SEG"/*_PMDs.bed; do
  s="${pmd%_PMDs.bed}"                       # sample prefix (full path)
  tag="$(basename "$s")"

  # union of everything to remove (bedtools reads cols 1-3; gaps have extra cols)
  cat "${s}_PMDs.bed" "${s}_UMRs.bed" "${s}_LMRs.bed" <(cut -f1-3 "$GAPS") > "${s}_remove.tmp"

  bedtools subtract -a "$CHROM" -b "${s}_remove.tmp" \
    | awk 'BEGIN{OFS="\t"} $1!="chrM" && $3-$2>10 {print $1,$2,$3}' \
    > "${s}_HMRs.bed"

  rm -f "${s}_remove.tmp"
  echo "$tag HMRs: $(wc -l < "${s}_HMRs.bed")"
done
