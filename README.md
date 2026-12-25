# ATDHL

Exact nearest-neighbor search on weighted road networks with vertex attributes, service-quality thresholds and a local clustering coefficient (LCC) constraint. The distance layer uses boundary-augmented partitions and an overlay. The eligibility layer uses original adjacency. Fill edges and shortcuts do not change a vertex's LCC.

## Run a self-contained check

Use a 64-bit Linux environment with GNU Make, g++ with C++17 and OpenMP, and Python 3.9 or newer. From the repository root run

```sh
make -j4
OMP_NUM_THREADS=2 python3 smoke.py build
```

The test imports a sample KaHIP assignment, runs the Inertial Flow adapter, and generates a 4,096-vertex weighted graph in a temporary directory. It builds ECH and tests three synthetic partition layouts with MD and MD-Fill. Q3 answers are checked against INE and across all six builds. It also exercises the distance, fixed, stream, four-profile, FLS and ablation drivers. A successful run ends with `PASS synthetic graph`. The temporary files are removed automatically. These synthetic layouts exercise correctness and do not measure the relative performance of real partitioners.

An alternative build for an x64 Visual Studio developer shell with CMake 3.16+ and OpenMP is

```powershell
cmake -S . -B build-vs -A x64
cmake --build build-vs --config Release --parallel 4
py .\smoke.py .\build-vs\Release
```

The Windows commands are provided for local validation. Use a separate build directory for each toolchain.

## Build an index with a supplied partition

See [road inputs](data/README.md). The following shell example assumes NY distance data and a matching assignment in `data/NY.parts`. Each block starts with a line such as `partition 0:` followed by one original 1-based DIMACS vertex ID per line. Assign each vertex once. See [smoke.py](smoke.py) for a working generator. The example generates synthetic metadata with a fixed seed. Use matching metadata and parameters for comparisons.

```sh
set -eu
work=results/NY-demo
mkdir -p "$work"
build/ATDHL_BaseIndex --input-d data/USA-road-NY/USA-road-d.NY.gr \
  --out "$work/base" --density 1 --categories 8 --seed 20261201 \
  --ch --ch-order dynamic-ed --ch-threads 4
base="$work/base/ATDHL_BaseIndex.bin"
ch=$(find "$work/base" -name '*CH*distance*.bin' -print -quit)
test -f "$ch"
build/ATDHL_FullIndex --base "$base" --partition data/NY.parts \
  --backend ech --ch "$ch" --out "$work/full" --threads 4 \
  --td-order md-fill --verify 10 --verify-boundary 10 --verify-constraints 10
full="$work/full/ATDHL_FullIndex.bin"
python3 run.py fixed --base "$base" --full "$full" --out "$work/fixed-test" --smoke
python3 run.py fls --base "$base" --full "$full" --out "$work/fls-test" --smoke
```

## Experiment map

Run `python3 run.py --help`. Use a fresh output path for each run. Omit `--smoke` for the larger workload. On Windows add `--build build-vs/Release`. The root runner works on one matching base/full pair. Results, auxiliary caches and timings stay under the chosen output directory. Use `results/` to keep them out of Git.

| Study | Implementation | What it measures |
|---|---|---|
| distance | ExperimentB_v3 | Plain, Plain-Opt and AUG distances. Match --order to the built index. |
| fixed | ATDHL_OPT6 | L8 and INE under fixed predicates. Vary --landmarks across 4, 8, 16 and 32 for sensitivity. |
| streams | E1_Query | One changing predicate component at a time and joint changes |
| profiles | E1_D4 | L8 and INE on Q1–Q4 in mixed and grouped order |
| fls | FLS_D4 | Joint filtering, candidate landmark bounds and sparse evaluation |
| ablation | OPT7 | L8, F, FL, FS and FLS in one run |
| q3 | E2_FLS_Q3 | Portable Q3 diagnostic. Supply --vertices with the exact graph vertex count. |

The fixed and stream studies retain the L8 engine. FLS and its ablations use a separate engine. The root runner regenerates the profile baseline for each FLS or ablation run, verifies paired requests and creates replay jobs locally. Compare per-query times in summary.csv separately from this preparation. The four TSVs in experiments/query_inputs contain request identifiers and centers for auditing only.

For the seven-network partitioning study use experiments/E2_FLS_Q3/run.py with the original pipeline layout. Hold the query centers and metadata fixed while varying PUNCH, KaHIP and Inertial Flow with MD and MD-Fill. The portable diagnostic draws its own centers. The batch scripts under experiments retain project-specific paths and may require MSVC or WSL. Consult their --help and [external requirements](THIRD_PARTY.md) first.

## Scope

This source distribution includes test fixtures and input lists. Full networks, generated indexes, result archives, timing logs and third-party executables are excluded. The standalone build uses ECH. Paper-scale runs require separate data and external software. No redistribution license is assigned by this packaging step.
