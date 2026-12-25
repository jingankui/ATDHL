# Read two independent experiment outputs without pretending the timing scopes are identical.
[CmdletBinding()]
param(
  [Parameter(Mandatory=$true)][string]$ECHDir,
  [Parameter(Mandatory=$true)][string]$SPoCHDir
)
$ErrorActionPreference='Stop'
$echCsv=Join-Path $ECHDir 'ch_metrics.csv'
$spochManifest=Join-Path $SPoCHDir 'spoch_run_manifest.json'
if(-not (Test-Path $echCsv)){throw "Cannot find $echCsv"}
if(-not (Test-Path $spochManifest)){throw "Cannot find $spochManifest"}
$ech=Import-Csv $echCsv | Where-Object {$_.metric -eq 'distance'} | Select-Object -First 1
if(-not $ech){throw 'No distance row in ECH ch_metrics.csv'}
$spoch=Get-Content -LiteralPath $spochManifest -Raw | ConvertFrom-Json
$echTotal=[double]$ech.ranking_s+[double]$ech.construction_s+[double]$ech.packing_s
$spochBin=Join-Path $SPoCHDir 'spoch_ch.bin'
$spochSize=if(Test-Path $spochBin){(Get-Item $spochBin).Length}else{'not verified'}
$rows=@(
  [pscustomobject]@{Backend='ECHCons-P'; Time_s=('{0:N4}' -f $echTotal); Time_scope='ranking+build+packing'; Index_bytes=$ech.index_bytes; Queries_mean_ms=$ech.query_mean_ms; Threads=$ech.threads_effective},
  [pscustomobject]@{Backend='SPoCH official'; Time_s=('{0:N4}' -f [double]$spoch.process_wall_seconds); Time_scope='WSL process including validation+IO'; Index_bytes=$spochSize; Queries_mean_ms='see spoch_query.log'; Threads=$spoch.threads}
)
$rows|Format-Table -AutoSize
Write-Host 'WARNING: time scopes differ; do not report this table as a scientific build-time speedup.' -ForegroundColor Yellow
Write-Host 'For fair CH-only build comparison, extract SPoCH internal construction time from official spoch_build.log.'
