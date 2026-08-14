#!/usr/bin/env bash
# =============================================================================
# Figure 2D step 1: mHapSuite stat over GREATv4 promoters (TSS +/- 500 bp) on the
# MERGED per-cancer mHap files (Data/mhap/{LUAD,LUSC}.mhap.gz), not per-sample.
# Output: stat_promoters_merged/{LUAD,LUSC}.tsv  (1 row per BED region, BED order;
#         the BED name column is dropped by mHapSuite -> rejoin symbols by position)
# Env: any (java only). Mirrors run_stat_lung_promoters.sh.
# =============================================================================
set -uo pipefail

JAR="$HOME/software/mHapSuite-2.1-jar-with-dependencies.jar"
CPG="$HOME/idx/CpG/hg19_CpG.gz"
BED="$HOME/Mscore/Normal_17_Tissues/GREATv4.promoters.hg19.bed"
MHAPDIR="$HOME/LungCancer/Data/mhap"
OUTDIR="$HOME/LungCancer/Analysis/stat_promoters_merged"
LOGDIR="$OUTDIR/logs"
XMX="-Xmx16g"
# cap per-JVM threads: this box has ulimit -u 4096 and default JVMs open ~350 threads
JVMOPTS="-XX:ActiveProcessorCount=2 -XX:+UseSerialGC"
METRICS="MM MCR PDR CHALM"

mkdir -p "$OUTDIR" "$LOGDIR"

run_one() {
  local tag="$1"
  local out="$OUTDIR/${tag}.tsv"
  if [ -s "$out" ]; then echo "[$(date '+%F %T')] SKIP  $tag (exists)"; return 0; fi
  echo "[$(date '+%F %T')] START $tag"
  java $XMX $JVMOPTS -jar "$JAR" stat \
    -metrics $METRICS \
    -mhapPath "$MHAPDIR/${tag}.mhap.gz" \
    -cpgPath "$CPG" \
    -bedPath "$BED" \
    -outputFile "$out" \
    > "$LOGDIR/${tag}.log" 2>&1
  local rc=$?
  if [ "$rc" -eq 0 ]; then echo "[$(date '+%F %T')] DONE  $tag ($(wc -l < "$out") rows)"
  else echo "[$(date '+%F %T')] FAIL  $tag rc=$rc -- see $LOGDIR/${tag}.log"; fi
}
export -f run_one
export JAR CPG BED MHAPDIR OUTDIR LOGDIR XMX JVMOPTS METRICS

echo "==== mHapSuite stat on merged mHaps: LUAD LUSC | metrics: $METRICS ===="
echo "==== start $(date '+%F %T') ===="
printf '%s\n' LUAD LUSC | xargs -P 2 -I {} bash -c 'run_one "$@"' _ {}
echo "==== ALL FINISHED $(date '+%F %T') ===="
