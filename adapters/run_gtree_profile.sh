#!/usr/bin/env bash
set -euo pipefail
# Usage: bash run_gtree_profile.sh $HOME/RoadKNN-Baselines/work/NY_mask1_tau0
WORK="${1:?Pass converted profile working directory}"
WORK="$(realpath "$WORK")"
GT="$HOME/RoadKNN-Baselines/GTree/src/gtree"
for name in cal.cnode cal.cedge cal.object gtree.queries; do [ -s "$WORK/$name" ] || { echo "Missing $WORK/$name" >&2; exit 2; }; done
for cmd in gtree_build gtree_query; do [ -x "$GT/$cmd" ] || { echo "Compile $GT/$cmd first" >&2; exit 3; }; done
cd "$WORK"
/usr/bin/time -f 'wall_s=%e peak_rss_kb=%M' -o gtree_build_resources.txt "$GT/gtree_build" > gtree_build.log 2>&1
for name in cal.gtree cal.paths cal.minds; do [ -s "$name" ] || { echo "Missing GTree index $name; inspect gtree_build.log" >&2; exit 4; }; done
/usr/bin/time -f 'combined_load_and_query_wall_s=%e peak_rss_kb=%M' -o gtree_query_resources.txt "$GT/gtree_query" < gtree.queries > gtree_query.log 2>&1
printf 'Output: %s\n' "$WORK"
cat gtree_build_resources.txt gtree_query_resources.txt
printf 'IMPORTANT: query process wall time includes init/index loading; parse KNN_SEARCH per-query measurements or instrument and export raw results before publishing.\n'
