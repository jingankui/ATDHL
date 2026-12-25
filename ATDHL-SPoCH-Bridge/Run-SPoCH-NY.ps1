# PowerShell 7 / Windows PowerShell 5.1; invoke from any working directory.
# Runs the ORIGINAL SPoCH ICS'25 build under WSL2; not an approximation of it.
[CmdletBinding()]
param(
  [Parameter(Mandatory=$true)][string]$InputD,
  [Parameter(Mandatory=$true)][string]$Out,
  [string]$BridgeExe = "",
  [string]$RepoLinux = "",
  [ValidateSet('require','largest')][string]$Component = 'require',
  [ValidateSet('strict','min')][string]$Symmetry = 'strict',
  [int]$Threads = 8,
  [int]$MaxPop = 5000,
  [double]$SelectionFraction = 1.0,
  [int]$VerifyPairs = 1000,
  [int]$BenchmarkPairs = 1000,
  [switch]$ExportOnly
)
$ErrorActionPreference='Stop'
# Native build tools commonly write progress to stderr; do not treat such lines as PowerShell terminating errors.
if($Threads -lt 1 -or $MaxPop -lt 1 -or $VerifyPairs -lt 0 -or $BenchmarkPairs -lt 0){throw 'Invalid numeric argument'}
if($SelectionFraction -le 0 -or $SelectionFraction -gt 1){throw 'SelectionFraction must be in (0,1]'}
if(-not $BridgeExe){
  $BridgeExe = Join-Path $PSScriptRoot '..\bin\Release\x64\ATDHL_SPoCH_Bridge.exe'
}
$BridgeExe=(Resolve-Path -LiteralPath $BridgeExe).Path
$InputD=(Resolve-Path -LiteralPath $InputD).Path
New-Item -ItemType Directory -Path $Out -Force | Out-Null
$Out=(Resolve-Path -LiteralPath $Out).Path
Write-Host '[1/3] Normalize DIMACS with ATDHL and export weighted PBBS .adj...'
& $BridgeExe --input-d $InputD --out $Out --component $Component --symmetry $Symmetry --prefix spoch_distance
if($LASTEXITCODE -ne 0){ throw "Bridge failed with exit code $LASTEXITCODE" }
$adjWin=Join-Path $Out 'spoch_distance.adj'
if(-not(Test-Path -LiteralPath $adjWin)){throw 'Bridge produced no .adj'}
if($ExportOnly){Write-Host 'ExportOnly: no SPoCH execution requested.'; exit 0}
if(-not (Get-Command wsl.exe -ErrorAction SilentlyContinue)){throw 'WSL2/wsl.exe unavailable; install WSL2 first'}
if(-not $RepoLinux){
  $homeLinux = (& wsl.exe --exec bash -lc 'printf "%s" "$HOME"').Trim()
  if($LASTEXITCODE -ne 0 -or -not $homeLinux){throw 'Cannot resolve WSL home directory'}
  $RepoLinux = "$homeLinux/Parallel-Contraction-Hierarchy"
}
$adjLinux=(& wsl.exe --exec wslpath -a -u $adjWin).Trim()
$chWin=Join-Path $Out 'spoch_ch.bin'
$chLinux=(& wsl.exe --exec wslpath -a -u $chWin).Trim()
Write-Host "SPoCH repo in WSL: $RepoLinux"
& wsl.exe --cd $RepoLinux --exec test -x ./build_pch
if($LASTEXITCODE -ne 0){
  throw "Missing executable $RepoLinux/build_pch. In WSL: git clone --recurse-submodules https://github.com/ucrparlay/Parallel-Contraction-Hierarchy.git ; cd Parallel-Contraction-Hierarchy ; make"
}
Write-Host '[2/3] Official SPoCH build; timing excludes input export...'
$timer=[System.Diagnostics.Stopwatch]::StartNew()
$savedErrorPreference=$ErrorActionPreference
$ErrorActionPreference='Continue'
try {
  & wsl.exe --cd $RepoLinux --exec env "PARLAY_NUM_THREADS=$Threads" ./build_pch -i $adjLinux -o $chLinux -p $MaxPop -s $SelectionFraction -t $VerifyPairs 2>&1 | Tee-Object -FilePath (Join-Path $Out 'spoch_build.log')
  $exitCode=$LASTEXITCODE
} finally { $ErrorActionPreference=$savedErrorPreference }
$timer.Stop()
if($exitCode -ne 0){throw "Official build_pch failed with exit code $exitCode; inspect spoch_build.log"}
$buildWall=$timer.Elapsed.TotalSeconds
Write-Host "Official SPoCH process wall time: $([math]::Round($buildWall,3)) s"
# This wall time includes WSL process launch, file I/O, any built-in validation,
# and CH serialization. It is NOT identical to the paper's measured construction time.
if($BenchmarkPairs -gt 0){
  Write-Host '[3/3] Official SPoCH CH query check/benchmark...'
  & wsl.exe --cd $RepoLinux --exec test -x ./query
  if($LASTEXITCODE -eq 0){
    $savedErrorPreference=$ErrorActionPreference
    $ErrorActionPreference='Continue'
    try {
      & wsl.exe --cd $RepoLinux --exec env "PARLAY_NUM_THREADS=$Threads" ./query $adjLinux $chLinux $BenchmarkPairs 0 2>&1 | Tee-Object -FilePath (Join-Path $Out 'spoch_query.log')
      $qCode=$LASTEXITCODE
    } finally { $ErrorActionPreference=$savedErrorPreference }
    if($qCode -ne 0){Write-Warning "Official query failed, exit $qCode; inspect log"}
  }else{Write-Warning 'Official ./query executable not present. Try make query in WSL.'}
}
$meta=[ordered]@{
  backend='SPoCH-official-ICS2025-WSL2';
  threads=$Threads; max_pop=$MaxPop; selection_fraction=$SelectionFraction;
  verify_pairs=$VerifyPairs; query_pairs=$BenchmarkPairs;
  wsl_repo=$RepoLinux;
  original_input=$InputD;
  normalized_graph=$adjWin;
  ch_file=$chWin;
  process_wall_seconds=$buildWall;
  wall_time_scope='WSL process invocation including built-in checks and file IO';
  source='https://github.com/ucrparlay/Parallel-Contraction-Hierarchy';
}
$meta | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $Out 'spoch_run_manifest.json') -Encoding utf8
Write-Host "Results saved to: $Out"
