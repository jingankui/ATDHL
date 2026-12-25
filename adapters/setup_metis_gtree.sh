#!/usr/bin/env bash
set -euo pipefail
# Ubuntu 24.04; install METIS dev headers/library, build original GTree.
# Usage: bash setup_metis_gtree.sh
sudo apt-get update
sudo apt-get install -y build-essential libmetis-dev time
REPO="$HOME/RoadKNN-Baselines/GTree/src/gtree"
[ -f "$REPO/gtree_build.cpp" ] || { echo "Missing $REPO" >&2; exit 2; }
cd "$REPO"
# GTree default expects decimal geographic weights * 100000. ATDHL input uses integer units.
# Set 1 so both use exactly the SAME graph weights; no algorithm modifications.
for src in gtree_build.cpp gtree_query.cpp; do
  cp -n "$src" "${src}.original-before-weight-fix.bak"
  sed -i -E 's/(#define[[:space:]]+WEIGHT_INFLATE_FACTOR[[:space:]]+)100000/\11/' "$src"
  grep -q '^#define WEIGHT_INFLATE_FACTOR 1$' "$src" || { echo "Failed weight factor patch: $src" >&2; exit 3; }
done
make gtree_build gtree_query
ls -lh gtree_build gtree_query
printf 'Done. Use prepare_fixed_profile.py on ATDHL .data/.object/.qu and run GTree from converted working directory.\n'
