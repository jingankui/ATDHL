param([string]$Root=(Resolve-Path (Join-Path $PSScriptRoot '../..')).Path)
$ErrorActionPreference='Stop'
$exe=Join-Path $Root 'bin\Release\x64\ATDHL_Partition_Adapter.exe'
$cpp=Join-Path $Root 'ATDHL-FullIndex\partitioners\partition_adapter.cpp'
if(-not(Test-Path $exe)){
  if(-not(Get-Command cl.exe -ErrorAction SilentlyContinue)){throw 'Please run in Visual Studio Developer PowerShell.'}
  & cl.exe /nologo /O2 /EHsc /std:c++17 "/Fe$exe" $cpp
  if($LASTEXITCODE -ne 0){throw 'Compile failed'}
}
$nodes=Join-Path $PSScriptRoot 'partitioners_grid_100.cnode'
$edges=Join-Path $PSScriptRoot 'partitioners_grid_100.cedge'
$out=Join-Path $Root 'results\ATDHL_PartitionAdapter_Smoke'
New-Item -ItemType Directory -Force -Path $out | Out-Null
& $exe --mode inertial-flow --nodes $nodes --edges $edges --U 22 --out (Join-Path $out 'inertial_clusters.txt') --metrics (Join-Path $out 'inertial_metrics.csv')
if($LASTEXITCODE -ne 0){throw 'Inertial smoke failed'}
& $exe --mode kahip --nodes $nodes --edges $edges --partition (Join-Path $PSScriptRoot 'partitioners_grid_100.kahip.parts') --U 22 --out (Join-Path $out 'kahip_clusters.txt') --metrics (Join-Path $out 'kahip_metrics.csv')
if($LASTEXITCODE -ne 0){throw 'KaHIP partition-file adapter smoke failed'}
Write-Host 'PASS: adapter smoke tests (this does NOT execute official KaHIP binary)' -ForegroundColor Green
