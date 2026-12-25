#!/usr/bin/env bash
# Original GTree and KNN-Index fixed-object benchmark for ONE ATDHL region.
# Reuses graph BN-index across masks/k and GTree object index across k for same mask.
# Requires Windows export first: Run-E1-ATDHL-Region.ps1 -Mode export.
set -euo pipefail
BASE="$HOME/RoadKNN-Baselines"
ROOT="${ATDHL_ROOT:-$PWD}"
REGION=""
VERIFY=200
ONLY=""
FORCE=0
ALLOW_LARGE=0
while (($#)); do
 case "$1" in
  --region) REGION="${2:?}"; shift 2;;
  --verify) VERIFY="${2:?}"; shift 2;;
  --only) ONLY="${2:?}"; shift 2;;
  --root) ROOT="${2:?}"; shift 2;;
  --force) FORCE=1; shift;;
  --allow-large) ALLOW_LARGE=1; shift;;
  *) echo "Unknown option: $1" >&2; exit 2;;
 esac
done
[[ "$REGION" =~ ^(NY|BAY|COL|FLA|LKS|CTR)$ ]] || { echo 'Use --region NY|BAY|COL|FLA|LKS|CTR' >&2; exit 2; }
[[ "$VERIFY" =~ ^[0-9]+$ ]] && ((VERIFY>=1 && VERIFY<=1000)) || { echo 'Use --verify 1..1000' >&2; exit 2; }
if [[ -n "$ONLY" && ! "$ONLY" =~ ^(0|1|3):(5|20)$ ]]; then echo 'Use --only mask:k, e.g., --only 3:20' >&2; exit 2; fi
[[ "$REGION" != CTR || $ALLOW_LARGE -eq 1 ]] || { echo 'CTR is intentionally blocked for default batch. Use --allow-large after validating available RAM/disk and INT32 weights.' >&2; exit 2; }
for f in "$BASE/scripts/prepare_fixed_profile.py" "$BASE/scripts/verify_gtree_vs_dijkstra_tiesafe.py" "$BASE/scripts/verify_knnindex.py" "$BASE/scripts/run_gtree_profile.sh"; do
 [[ -s "$f" ]] || { echo "Missing $f" >&2; exit 2; }
done
for exe in "$BASE/KNN-Index/bng" "$BASE/KNN-Index/qu" "$BASE/KNN-Index/qu_verify" "$BASE/GTree/src/gtree/gtree_build" "$BASE/GTree/src/gtree/gtree_query"; do
 [[ -x "$exe" ]] || { echo "Missing executable $exe" >&2; exit 2; }
done
mkdir -p "$BASE/work"
shared="$BASE/work/${REGION}_shared_graph_index"
mkdir -p "$shared"
run_work() {
 local mask="$1" k="$2"
 local tag="${REGION}_mask${mask}_tau0_k${k}"
 local prefix="$ROOT/results/KNN_External/$tag"
 local work="$BASE/work/$tag"
 local capacity=$((k+1))
 echo "=========================================="
 echo "[START] $tag verify=$VERIFY"
 echo "=========================================="
 for ext in data object qu manifest.txt; do [[ -s "${prefix}.${ext}" ]] || { echo "Missing export ${prefix}.${ext}. Run PowerShell -Mode export first." >&2; exit 2; }; done
 if [[ $FORCE -eq 0 && -e "$work/gtree_query.log" ]]; then
  echo "Existing profile $work. To intentionally replace previous logs, pass --force." >&2; exit 2
 fi
 mkdir -p "$work"
 python3 "$BASE/scripts/prepare_fixed_profile.py" --prefix "$prefix" --out "$work" > "$work/prepare_stdout.json" 2> "$work/prepare_stderr.log" || { cat "$work/prepare_stderr.log"; exit 2; }
 local n
 n=$(head -n 1 "$work/knn.data" | awk '{print $1}')
 if ((n > 3000000 && ALLOW_LARGE == 0)); then
  echo "Graph has n=$n >3,000,000. Use --allow-large only after staged memory test; start with --only 3:20 --verify 20." >&2; exit 2
 fi
 if ((n > 3000000 && VERIFY > 100)); then
  echo "Large graph and --verify=$VERIFY can require huge full-Dijkstra RAM/time. Start with --verify 20 or 100." >&2; exit 2
 fi
 # Shared KNN BN-Graph is graph-dependent only. Check same exact sorted graph file across all profiles.
 local hash
 hash=$(sha256sum "$work/knn.data" | awk '{print $1}')
 if [[ -s "$shared/graph.sha256" ]]; then
  [[ "$(cat "$shared/graph.sha256")" == "$hash" ]] || { echo "Graph input SHA mismatch in $tag; refusing unsafe BN reuse" >&2; exit 2; }
 fi
 if [[ -s "$shared/knn.idx" ]]; then
  echo "[REUSE] Shared BN-Graph: $shared/knn.idx"
 else
  echo "[BUILD] Shared BN-Graph"
  (
   cd "$work"
   /usr/bin/time -v "$BASE/KNN-Index/bng" knn.data "$shared/knn.idx" > "$shared/bng.log" 2>&1
  )
  [[ -s "$shared/knn.idx" ]] || { echo 'BNGraph not built'; exit 2; }
  printf '%s\n' "$hash" > "$shared/graph.sha256"
 fi
 ln -sfn "$shared/knn.idx" "$work/knn.idx"
 # GTree's cal.gtree, cal.paths, cal.minds are reused for k=20 when object set is identical to k=5.
 local prev="$BASE/work/${REGION}_mask${mask}_tau0_k5"
 local reuse=0
 if ((k == 20)) && [[ -s "$prev/cal.gtree" && -s "$prev/cal.paths" && -s "$prev/cal.minds" ]]; then
  if [[ "$(sha256sum "$prev/cal.object" | awk '{print $1}')" == "$(sha256sum "$work/cal.object" | awk '{print $1}')" ]] && \
     [[ "$(sha256sum "$prev/cal.cedge" | awk '{print $1}')" == "$(sha256sum "$work/cal.cedge" | awk '{print $1}')" ]]; then
    reuse=1
  else
    echo '[ERROR] k=5/k=20 GTree object or graph inputs mismatch; cannot safely reuse.' >&2; exit 2
  fi
 fi
 if ((reuse == 1)); then
  echo "[REUSE] GTree same object+graph from $prev"
  for f in cal.gtree cal.paths cal.minds; do cp -f "$prev/$f" "$work/$f"; done
  printf 'reused_from=%s\n' "$prev" > "$work/gtree_build_resources.txt"
  printf 'Reused identical graph/object GTree built for k=5. No construction performed.\n' > "$work/gtree_build.log"
  (
   cd "$work"
   /usr/bin/time -f 'combined_load_and_query_wall_s=%e peak_rss_kb=%M' -o gtree_query_resources.txt \
    "$BASE/GTree/src/gtree/gtree_query" < gtree.queries > gtree_query.log 2>&1
  )
 else
  echo '[BUILD] GTree graph/object structure and query'
  bash "$BASE/scripts/run_gtree_profile.sh" "$work" > "$work/gtree_run_stdout.log" 2>&1 || { tail -n 30 "$work/gtree_build.log" "$work/gtree_query.log" 2>/dev/null || true; exit 2; }
 fi
 echo '[VERIFY] GTree vs independent original-graph Dijkstra (tie-safe)'
 python3 "$BASE/scripts/verify_gtree_vs_dijkstra_tiesafe.py" "$work" --limit "$VERIFY" \
  > "$work/gtree_tiesafe_verification.log" 2>&1 || { tail -n 30 "$work/gtree_tiesafe_verification.log"; exit 3; }
 tail -n 3 "$work/gtree_tiesafe_verification.log"
 echo '[TIMING] KNN-Index official qu (separate object-index build and online search)'
 (
  cd "$work"
  /usr/bin/time -v "$BASE/KNN-Index/qu" knn.idx knn.object -q knn.qu opt "$capacity" > knn.log 2>&1
  "$BASE/KNN-Index/qu_verify" knn.idx knn.object -q knn.qu opt "$capacity" > knn_verify.log 2>&1
  count=$(grep -c '^KNN_RESULT ' knn_verify.log || true)
  # Windows-exported knn.qu can use CRLF: trim all whitespace from its query-count header.
  nq=$(head -n 1 knn.qu | tr -d '[:space:]')
  if [[ ! "$nq" =~ ^[0-9]+$ || ! "$count" =~ ^[0-9]+$ ]]; then
   echo "Invalid KNN query counts: expected=[$nq] produced=[$count]" >&2
   exit 3
  fi
  [[ "$count" -eq "$nq" ]] || { echo "KNN qu_verify produced $count/$nq answers" >&2; exit 3; }
 )
 echo '[VERIFY] KNN-Index vs independent original-graph Dijkstra'
 python3 "$BASE/scripts/verify_knnindex.py" --work "$work" --k "$k" --limit "$VERIFY" --results "$work/knn_verify.log" \
  > "$work/knn_verification_stdout.log" 2>&1 || { tail -n 35 "$work/knn_verification_stdout.log"; exit 3; }
 tail -n 3 "$work/knn_verification_stdout.log"
 echo "[PASS] $tag"
}
if [[ -n "$ONLY" ]]; then
 IFS=: read -r mask k <<< "$ONLY"
 run_work "$mask" "$k"
else
 for mask in 0 1 3; do
  for k in 5 20; do run_work "$mask" "$k"; done
 done
fi
python3 "$(dirname "$(realpath "$0")")/Summarize-E1-External.py" --base "$BASE/work" --region "$REGION"
echo "[DONE] External $REGION benchmark finished. Work: $BASE/work/${REGION}_mask*_tau0_k*"
