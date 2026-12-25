#!/usr/bin/env bash
set -euo pipefail
g=${1:?region}; mode=${2:?smoke or full}; L=${3:-8}
root=${4:-$PWD}
[[ $g =~ ^(NY|BAY|COL|FLA|LKS|EUS|CTR)$ && $mode =~ ^(smoke|full)$ && $L =~ ^[1-9][0-9]*$ ]] || exit 2
base="$HOME/RoadKNN-Baselines"
runner="$base/scripts/Run-E1-External-Region.sh"
[[ -f "$runner" ]] || { echo "Missing $runner"; exit 2; }
shopt -s nullglob
runs=("$root/results/OPT6_E1/L$L/"*_run/"$g/PASS.txt")
(( ${#runs[@]} )) || { echo "No formal Windows run"; exit 2; }
d=$(dirname "${runs[-1]}")
dest="$d/external/results/KNN_External"
[[ -d "$dest" ]] || { echo 'No export needed or available. Check comparison.csv'; exit 2; }
lab="$base/opt6_runs/L$L/$(basename "$(dirname "$d")")/$g"
mkdir -p "$lab"
free -h; df -h "$lab" "$dest"
args=(); verify=200
if [[ $g == CTR || $g == EUS ]]; then args+=(--allow-large); verify=50; fi
if [[ $mode == smoke ]]; then
  args+=(--only 3:20); verify=20
elif [[ ! -f "$lab/smoke.ok" ]]; then echo 'Run smoke first'; exit 2; fi
export OPT6_BASE
OPT6_BASE=$(mktemp -d "$lab/${mode}.XXXXXXXX")
echo "Working in $OPT6_BASE"
mkdir "$OPT6_BASE/scripts"
for f in GTree KNN-Index; do ln -s "$base/$f" "$OPT6_BASE/$f"; done
for f in "$base/scripts/"*.py "$base/scripts/run_gtree_profile.sh"; do ln -s "$f" "$OPT6_BASE/scripts/"; done
script="$OPT6_BASE/scripts/Run-E1-External-Region.sh"
sed 's/\r$//;s|^BASE="$HOME/RoadKNN-Baselines"$|BASE="${OPT6_BASE:?}"|' "$runner" > "$script"
[[ $(grep -c '^BASE=' "$script") == 1 ]] && grep -Fxq 'BASE="${OPT6_BASE:?}"' "$script" || { echo 'Unrecognized runner structure';exit 2; }
bash "$script" --root "$d/external" --region "$g" --verify "$verify" "${args[@]}" 2>&1 | tee "$OPT6_BASE/run.log"
file="${g}_External_E1_summary.csv"
python3 - "$OPT6_BASE/work/$file" "$mode" "$verify" <<'PY'
import csv,sys
r=list(csv.DictReader(open(sys.argv[1])))
cases={(3,20)} if sys.argv[2]=='smoke' else {(m,k) for m in [0,1,3] for k in [5,20]}
if len(r)!=len(cases) or {(int(a['mask']),int(a['k'])) for a in r}!=cases or any(int(a[t+'_independent_verified'])<int(sys.argv[3]) for a in r for t in ['gtree','knnindex']):sys.exit('Incomplete external verification')
PY
if [[ $mode == smoke ]]; then echo "$OPT6_BASE" > "$lab/smoke.ok"; else
  cp "$OPT6_BASE/work/$file" "$dest/$file"
  cp "$OPT6_BASE/run.log" "$d/external_full.log"
fi
echo "[PASS] $g $mode"
