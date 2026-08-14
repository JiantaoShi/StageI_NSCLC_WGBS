#!/usr/bin/env bash
# =============================================================================
# PDR-vs-expression, Part 2: mHapSuite stat over the REMAINING-gene TSS+/-1kb
# promoters, on BOTH the tumour and normal merged mHaps (for dPDR = tumour-normal).
# Mirrors run_stat_merged_promoters.sh (same JAR / CpG / JVM caps / metrics).
# =============================================================================
set -uo pipefail

CANCER="LUSC"
JAR="$HOME/software/mHapSuite-2.1-jar-with-dependencies.jar"
CPG="$HOME/idx/CpG/hg19_CpG.gz"
OUTDIR="$HOME/LungCancer/Analysis/stageI_PDR_${CANCER}"
BED="$OUTDIR/${CANCER}_remaining_promoters_1kb.bed"
MHAPDIR="$HOME/LungCancer/Data/mhap"
LOGDIR="$OUTDIR/logs"
XMX="-Xmx16g"
JVMOPTS="-XX:ActiveProcessorCount=2 -XX:+UseSerialGC"   # avoid "Cannot create VM thread" (ulimit -u=4096)
METRICS="MM MCR PDR CHALM"
mkdir -p "$LOGDIR"

# tumour merged mHap = ${CANCER}.mhap.gz ; adjacent normal = normal.mhap.gz
run_one() {
  local tag="$1"                          # LUSC (tumour) | normal
  local out="$OUTDIR/${tag}.remaining_1kb.tsv"
  if [ -s "$out" ]; then echo "[$(date '+%F %T')] SKIP  $tag (exists)"; return 0; fi
  echo "[$(date '+%F %T')] START $tag"
  java $XMX $JVMOPTS -jar "$JAR" stat -metrics $METRICS \
    -mhapPath "$MHAPDIR/${tag}.mhap.gz" -cpgPath "$CPG" -bedPath "$BED" \
    -outputFile "$out" > "$LOGDIR/${tag}.stat.log" 2>&1
  local rc=$?
  echo "[$(date '+%F %T')] $([ $rc -eq 0 ] && echo DONE || echo FAIL) $tag rc=$rc rows=$(wc -l < "$out" 2>/dev/null)"
}
export -f run_one; export JAR CPG BED MHAPDIR OUTDIR LOGDIR XMX JVMOPTS METRICS

echo "==== stat on remaining promoters: ${CANCER} + normal | $(wc -l < "$BED") regions | start $(date '+%F %T') ===="
printf '%s\n' "$CANCER" normal | xargs -P 2 -I {} bash -c 'run_one "$@"' _ {}
echo "==== ALL FINISHED $(date '+%F %T') ===="
