# External software and reproducibility

The self-contained ECH test does not require any external research repository. For comparative experiments record the exact repository, commit, local changes, compiler, thread count and operating system for each run. The links below are project references. Historical checkouts cannot be identified from the uploaded sources alone.

| Component | Source or prerequisite | Integration |
|---|---|---|
| PUNCH | Original matching Filter.exe and Assemble.exe required | Supply both for the Windows pipeline or import an assignment directly into FullIndex. No PUNCH implementation is bundled. |
| KaHIP | [KaHIP](https://github.com/KaHIP/KaHIP) | The Windows runner invokes kaffpa in WSL Ubuntu-24.04. Set -KaHIPExe to its Linux path. The import adapter alone cannot generate KaHIP partitions. |
| Inertial Flow | Included partition adapter | Supply graph coordinates. |
| Traditional CH | Original Contraction-Hierarchies/CH/ch.h and its dependencies | Place the external tree at the repository root and configure CMake with -DATDHL_LEGACY_CH=ON. The default build raises an error if this backend is requested. |
| SPoCH | [Parallel-Contraction-Hierarchy](https://github.com/ucrparlay/Parallel-Contraction-Hierarchy) | Build build_pch separately with its submodules. See ATDHL-SPoCH-Bridge/Run-SPoCH-NY.ps1. |
| G-tree | [GTree](https://github.com/TsinghuaDatabaseGroup/GTree), [METIS](https://github.com/KarypisLab/METIS) | Review adapters/setup_metis_gtree.sh in a disposable checkout. It changes the weight scaling to 1 for integer inputs. |
| KNN-Index | [Candidate artifact](https://github.com/xiaoqi-7/knn) | Confirm availability and provenance against the local checkout before citing this URL as the tested implementation. The adapter expects bng, qu and qu_verify. |

## Windows pipeline

Copy the ATDHL executables into the expected directory from a Visual Studio build.

```powershell
New-Item -ItemType Directory -Force .\bin\Release\x64 | Out-Null
Copy-Item .\build-vs\Release\ATDHL_*.exe .\bin\Release\x64\
```

Inspect ATDHL-FullIndex/pipeline.config.json before enabling a real network. The sample alone is enabled initially. With both PUNCH executables installed, limit backends to those available locally.

```powershell
& .\ATDHL-FullIndex\Run-ATDHL-All.ps1 -Partitioner punch -Backends ech-dynamic -TdOrders md-fill -SkipSPoCH
```

## External nearest-neighbor comparisons

Use a separate WSL checkout under ~/RoadKNN-Baselines with GTree/src/gtree, KNN-Index and scripts. Place the Python and shell adapters in scripts. Review all patch scripts before applying them to external sources. Match the graph weights, vertex numbering, eligible IDs, requested depth and center exclusion. Use the tie-aware G-tree validator and the KNN-Index validator before interpreting timings.

The Windows batch export and experiments/ATDHL_OPT6/external.sh use an experiment-specific directory layout. A root run.py smoke run does not create the full external export. Report object selection, object-index preparation and online latency separately. Preserve the large-graph memory checks.

## Before publication

Confirm the upstream source and redistribution terms for all inherited files. Record the exact versions of PUNCH, traditional CH and both external KNN baselines from the experiment machine. No third-party licenses are granted here.
