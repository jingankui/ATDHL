# End-to-end ATDHL Section V experiment launcher (Windows PowerShell 5.1 / PowerShell 7).
# Run from any directory: & 'D:\...\ATDHL-FullIndex\Run-ATDHL-All.ps1'
# 1) Base graph once, 2) original PUNCH once, 3) each CH backend + full index,
# 4) save/reload & independent Dijkstra verification, 5) unified metrics.
[CmdletBinding()]
param(
  [string]$Config = (Join-Path $PSScriptRoot 'pipeline.config.json'),
  [string[]]$Regions = @(),
  [switch]$ReusePunch,
  [string]$TimingCsv='', # Optional matching report from the isolated timing run.
  [switch]$SkipSPoCH,
  [switch]$ReuseCH, # Reuse persistent CH from the canonical PUNCH dataset after exact BaseIndex SHA-256 validation.
  [ValidateSet('punch','kahip','inertial-flow')][string]$Partitioner = 'punch',
  [string]$KaHIPExe = 'kaffpa',
  [string[]]$Backends = @(), # optional: ech-dynamic,traditional,spoch
  [string[]]$TdOrders = @() # optional: md,md-fill
)
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
$cfg = Get-Content -LiteralPath $Config -Raw | ConvertFrom-Json
function Resolve-InRoot([string]$p) {
  if([IO.Path]::IsPathRooted($p)){return [IO.Path]::GetFullPath($p)}
  return [IO.Path]::GetFullPath((Join-Path $root $p))
}
function RunExe([string]$label,[string]$file,[string[]]$argv,[string]$log) {
  if(-not(Test-Path -LiteralPath $file)){throw "Missing executable: $file; build Release x64 in Visual Studio"}
  $watch=[System.Diagnostics.Stopwatch]::StartNew()
  Write-Host "`n>>> $label" -ForegroundColor Cyan
  $old=$ErrorActionPreference
  $ErrorActionPreference='Continue'
  try {
    # PowerShell 5.1 may wrap native stderr as NativeCommandError even when exit code is 0.
    & $file @argv 2>&1 | ForEach-Object { $_.ToString() } | Tee-Object -FilePath $log | Out-Host
    $rc=$LASTEXITCODE
  } finally {$ErrorActionPreference=$old}
  $watch.Stop()
  if($rc -ne 0){throw "$label failed ($rc). See $log"}
  return $watch.Elapsed.TotalSeconds
}
function RunScript([string]$label,[string]$file,[scriptblock]$action,[string]$log) {
  if(-not(Test-Path -LiteralPath $file)){throw "Missing script $file"}
  $watch=[System.Diagnostics.Stopwatch]::StartNew()
  Write-Host "`n>>> $label" -ForegroundColor Cyan
  & $action 2>&1 | Tee-Object -FilePath $log | Out-Host
  if(-not(Test-Path -LiteralPath $log)){throw "No log for $label"}
  $watch.Stop()
  return $watch.Elapsed.TotalSeconds
}
$exeDir=Join-Path $root 'bin\Release\x64'
$partitionExe=Join-Path $exeDir 'ATDHL_Partition_Adapter.exe'
function Ensure-PartitionExe {
  if(Test-Path -LiteralPath $partitionExe){return}
  $cpp=Join-Path $PSScriptRoot 'partitioners\partition_adapter.cpp'
  if(-not (Get-Command cl.exe -ErrorAction SilentlyContinue)){throw 'Adapter executable missing: start Visual Studio Developer PowerShell (cl.exe) and rerun.'}
  Write-Host 'Building standalone partition adapter (MSVC C++17)...' -ForegroundColor Cyan
  & cl.exe /nologo /O2 /EHsc /std:c++17 "/Fe$partitionExe" $cpp | Out-Host
  if($LASTEXITCODE -ne 0){throw 'ATDHL Partition Adapter compile failed'}
}
function WslPath([string]$p){
  # wslpath invoked through Windows PowerShell 5.1 may lose the backslashes in D:\... .
  # Translate a local Windows drive path without launching a Linux shell.
  $absolute=[IO.Path]::GetFullPath($p)
  if($absolute -notmatch '^([A-Za-z]):\\(.*)$'){
    throw "Expected local drive path, got: $absolute"
  }
  $drive=$Matches[1].ToLowerInvariant()
  $rest=$Matches[2].Replace('\','/')
  return "/mnt/$drive/$rest"
}
function PartitionWithAlternative([string]$name,[string]$baseDir,[string]$punchDir,[int]$u) {
  Ensure-PartitionExe
  $node=Join-Path $baseDir 'PUNCH_input.cnode'
  $edge=Join-Path $baseDir 'PUNCH_input.cedge'
  $target=Join-Path $punchDir 'node_clusters.txt'
  $metrics=Join-Path $punchDir 'partitioner_metrics.csv'
  $watch=[Diagnostics.Stopwatch]::StartNew()
  if($Partitioner -eq 'inertial-flow'){
    RunExe "${name}: Inertial Flow (four projections + mincut)" $partitionExe @('--mode','inertial-flow','--nodes',$node,'--edges',$edge,'--U',"$u",'--out',$target,'--metrics',$metrics) (Join-Path (Split-Path $baseDir -Parent) '02-partitioner.log') | Out-Null
  }elseif($Partitioner -eq 'kahip'){
    $metis=Join-Path $punchDir 'kahip.graph'
    $parts=Join-Path $punchDir 'kahip.parts'
    RunExe "${name}: KaHIP METIS export" $partitionExe @('--mode','metis-export','--nodes',$node,'--edges',$edge,'--out',$metis,'--U',"$u") (Join-Path (Split-Path $baseDir -Parent) '02-export-metis.log') | Out-Null
    $numVertices=[int]((Get-Content $node -TotalCount 1).Trim())
    $k=[int][math]::Ceiling($numVertices*1.03/$u)
    $k=[math]::Max(2,$k)
    $linuxMetis=WslPath $metis
    $linuxParts=WslPath $parts
    & wsl.exe -d Ubuntu-24.04 -- /usr/bin/test -f $linuxMetis
    if($LASTEXITCODE -ne 0){throw "WSL cannot see exported METIS file at $linuxMetis; verify /mnt/d mount"}
    Write-Host "KaHIP Strong + connected blocks; k=$k, imbalance=3%; output=$parts" -ForegroundColor Cyan
    # Keep official KaHIP stdout/stderr out of the PowerShell function return value.
    # Otherwise PartitionWithAlternative emits Object[] instead of one duration Double.
    $kahipLog=Join-Path (Split-Path $baseDir -Parent) '02-kahip-official.log'
    $oldPreference=$ErrorActionPreference
    $ErrorActionPreference='Continue'
    try {
      & wsl.exe -d Ubuntu-24.04 -- $KaHIPExe $linuxMetis --k "$k" --preconfiguration=strong --connected_blocks --imbalance=3 "--output_filename=$linuxParts" 2>&1 |
        ForEach-Object { $_.ToString() } | Tee-Object -FilePath $kahipLog | Out-Host
      $kahipExit=$LASTEXITCODE
    } finally {
      $ErrorActionPreference=$oldPreference
    }
    if($kahipExit -ne 0){throw "KaHIP failed ($kahipExit). See $kahipLog"}
    if(-not(Test-Path $parts)){throw "KaHIP did not produce partition file $parts"}
    RunExe "${name}: KaHIP connected/size adapter" $partitionExe @('--mode','kahip','--nodes',$node,'--edges',$edge,'--partition',$parts,'--U',"$u",'--out',$target,'--metrics',$metrics) (Join-Path (Split-Path $baseDir -Parent) '03-adapt-kahip.log') | Out-Null
  }
  $watch.Stop()
  if(-not(Test-Path -LiteralPath $target)){throw "Missing validated partition: $target"}
  return $watch.Elapsed.TotalSeconds
}

$baseExe=Join-Path $exeDir 'ATDHL_BaseIndex.exe'
$fullExe=Join-Path $exeDir 'ATDHL_FullIndex.exe'
$chExe=Join-Path $exeDir 'ATDHL_CH_Standalone.exe'
$filterExe=Join-Path $exeDir 'Filter.exe'
$assembleExe=Join-Path $exeDir 'Assemble.exe'
$spochScript=Join-Path $root 'ATDHL-SPoCH-Bridge\Run-SPoCH-NY.ps1'
$bridgeExe=Join-Path $exeDir 'ATDHL_SPoCH_Bridge.exe'
# Refuse to mix a new orchestration script with an older C++ executable.
# This runs before graph/PUNCH processing so a stale build fails fast.
$expectedFullBuild = 'ATDHL-FullIndex/MD-MDFill/2026-12-04-r3'
if(-not (Test-Path -LiteralPath $fullExe)){throw "Missing $fullExe. Rebuild ATDHL_FullIndex (Release|x64)."}
$fullHelp = (& $fullExe --help | Out-String)
if($LASTEXITCODE -ne 0 -or -not $fullHelp.Contains($expectedFullBuild)){
  throw "Stale ATDHL_FullIndex.exe. Required build $expectedFullBuild; rebuild ATDHL_FullIndex in Release|x64, then check --version."
}
$outRoot=Resolve-InRoot ([string]$cfg.output_root)
New-Item -ItemType Directory -Force -Path $outRoot | Out-Null
if($TimingCsv -and !$ReusePunch){throw 'Use -TimingCsv with -ReusePunch only.'}
if($TimingCsv){$TimingCsv=(Resolve-Path -LiteralPath $TimingCsv).Path}
$history=Join-Path $outRoot 'timing_history'
[void][IO.Directory]::CreateDirectory($history)
$session=(Get-Date -Format 'yyyyMMdd_HHmmss')+'_'+[guid]::NewGuid().ToString('N')
$lockPath=Join-Path $history 'summary.lock'
$lock=[IO.File]::Open($lockPath,[IO.FileMode]::OpenOrCreate,[IO.FileAccess]::ReadWrite,[IO.FileShare]::None)
try {
$summary=Join-Path $outRoot 'ATDHL_all_runs.csv'
if(Test-Path -LiteralPath $summary){Copy-Item -LiteralPath $summary -Destination (Join-Path $history "before_$session.csv")}
$collected=New-Object System.Collections.Generic.List[object]
$tdDetail=New-Object System.Collections.Generic.List[object]
$tdSummaries=New-Object System.Collections.Generic.List[object]
# Preserve new-schema summary rows across separate dataset/backend invocations.
# A pre-dual-strategy ATDHL_all_runs.csv had no td_order key; back it up once.
foreach($set in @(
    @{File='ATDHL_all_runs.csv';List=$collected},
    @{File='TD_widths_all.csv';List=$tdDetail},
    @{File='TD_summary_all.csv';List=$tdSummaries}
  )){
  $oldPath=Join-Path $outRoot $set.File
  if(-not(Test-Path -LiteralPath $oldPath)){continue}
  $existing=@(Import-Csv -LiteralPath $oldPath)
  if($existing.Count -gt 0 -and $existing[0].PSObject.Properties.Name -contains 'td_order'){
    foreach($row in $existing){
      if(-not ($row.PSObject.Properties.Name -contains 'partitioner')){$row | Add-Member -NotePropertyName partitioner -NotePropertyValue 'punch'}
      if($set.File -eq 'ATDHL_all_runs.csv'){
        foreach($field in @('timing_session','timing_origin','base_sha256','partition_sha256')){
          if($row.PSObject.Properties.Name -notcontains $field){$row | Add-Member -NotePropertyName $field -NotePropertyValue ''}
        }
        if(-not ($row.PSObject.Properties.Name -contains 'ch_reused')){$row | Add-Member -NotePropertyName ch_reused -NotePropertyValue 'False'}
        if(-not ($row.PSObject.Properties.Name -contains 'ch_reference_path')){$row | Add-Member -NotePropertyName ch_reference_path -NotePropertyValue ''}
        if(-not ($row.PSObject.Properties.Name -contains 'partition_wall_s')){
          $oldPartWall=[double]$row.punch_filter_wall_s+[double]$row.punch_assemble_wall_s
          $row | Add-Member -NotePropertyName partition_wall_s -NotePropertyValue $oldPartWall
        }
      }
      $set.List.Add($row)
    }
  }elseif($existing.Count -gt 0){
    $backup=$oldPath+'.pre-TD-backup.csv'
    if(-not(Test-Path -LiteralPath $backup)){Copy-Item -LiteralPath $oldPath -Destination $backup}
    Write-Host "Archived old-schema summary: $backup" -ForegroundColor Yellow
  }
}
$selectedBackends=if($Backends.Count -gt 0){@($Backends)}else{@($cfg.backends)}
$selectedTdOrders=if($TdOrders.Count -gt 0){@($TdOrders)}elseif($cfg.td_orders){@($cfg.td_orders)}else{@('md','md-fill')}
foreach($td in $selectedTdOrders){if($td -notin @('md','md-fill')){throw "Invalid TD order '$td'; choose md,md-fill"}}
foreach($b in $selectedBackends){if($b -notin @('ech-dynamic','ech-static','traditional','spoch')){throw "Invalid CH backend '$b'"}}
Write-Host "CH backends: $($selectedBackends -join ', '); TD strategies: $($selectedTdOrders -join ', ')" -ForegroundColor Cyan
foreach($dataset in $cfg.datasets){
  # Explicit -Regions selects a dataset even when enabled=false in the config.
  if($Regions.Count -eq 0 -and -not $dataset.enabled){continue}
  $regionName=[string]$dataset.name
  if($Regions.Count -gt 0 -and $Regions -notcontains $regionName){continue}
  $runBackends=@($selectedBackends | Where-Object { !($SkipSPoCH -and $_ -eq 'spoch') -and !($regionName -eq 'CTR' -and $_ -eq 'traditional') })
  if(!$runBackends.Count){Write-Warning "No eligible backend for $regionName. Traditional CH excluded on CTR.";continue}
  $name=if($Partitioner -eq 'punch'){$regionName}else{"${regionName}__${Partitioner}"}
  $graphInput=Resolve-InRoot ([string]$dataset.input_d)
  if(-not(Test-Path -LiteralPath $graphInput)){throw "Missing dataset file $graphInput"}
  $out=Join-Path $outRoot $name
  $baseDir=Join-Path $out 'base'
  $filterDir=Join-Path $out 'filter'
  $punchDir=Join-Path $out 'punch'
  foreach($d in @($out,$baseDir,$filterDir,$punchDir)){New-Item -ItemType Directory -Path $d -Force|Out-Null}
  $baseFile=Join-Path $baseDir 'ATDHL_BaseIndex.bin'
  $partsFile=Join-Path $punchDir 'node_clusters.txt'
  $coord=''
  if($dataset.coordinates){$candidate=Resolve-InRoot ([string]$dataset.coordinates);if(Test-Path -LiteralPath $candidate){$coord=$candidate}}
  if($Partitioner -eq 'inertial-flow' -and -not $coord){throw "Inertial Flow requires real .co coordinates for $regionName; check pipeline.config.json coordinates"}
  if($ReusePunch){
    if(!(Test-Path -LiteralPath $baseFile -PathType Leaf) -or !(Test-Path -LiteralPath $partsFile -PathType Leaf)){throw "Reuse requested but input files missing for $name"}
  }else{
    $argsBase=@('--input-d',$graphInput,'--out',$baseDir,'--component',([string]$cfg.component),'--symmetry',([string]$cfg.symmetry),'--density',([string]$cfg.density),'--categories',([string]$cfg.categories),'--mode',([string]$cfg.attribute_mode),'--seed',([string]$cfg.seed),'--export-punch')
    if($coord){$argsBase+=@('--coords',$coord)}
    $baseWall=RunExe "${name}: base CSR + attributes" $baseExe $argsBase (Join-Path $out '01-base.log')
    $cnode=Join-Path $baseDir 'PUNCH_input.cnode'
    $cedge=Join-Path $baseDir 'PUNCH_input.cedge'
    # The original PUNCH implementation simply concatenates output dir + filename.
    $filterArg=$filterDir.TrimEnd([char]92,[char]47)+[IO.Path]::DirectorySeparatorChar
    $punchArg=$punchDir.TrimEnd([char]92,[char]47)+[IO.Path]::DirectorySeparatorChar
    $filterArgs=@(([string]$dataset.punch_U),$cnode,$cedge,$filterArg,([string]$cfg.punch_C),([string]$cfg.punch_f))
    if($Partitioner -eq 'punch'){
    $filterWall=RunExe "${name}: original PUNCH Filter" $filterExe $filterArgs (Join-Path $out '02-filter.log')
    $anode=Join-Path $filterDir 'anode.txt';$aedge=Join-Path $filterDir 'aedge.txt'
    if(-not(Test-Path -LiteralPath $anode) -or -not(Test-Path -LiteralPath $aedge)){throw 'PUNCH Filter did not produce anode.txt/aedge.txt'}
    $assembleArgs=@(([string]$dataset.punch_U),$cnode,$cedge,$anode,$aedge,$punchArg,([string]$cfg.punch_FI),([string]$dataset.punch_M),'N')
    $assembleWall=RunExe "${name}: original PUNCH Assemble" $assembleExe $assembleArgs (Join-Path $out '03-assemble.log')
    if(-not(Test-Path -LiteralPath $partsFile)){throw 'PUNCH Assemble did not produce node_clusters.txt'}
    }else{
      $filterWall=PartitionWithAlternative $name $baseDir $punchDir ([int]$dataset.punch_U)
      if($filterWall -is [array] -or -not ($filterWall -is [ValueType])){
        throw "Partitioner returned non-scalar timing; check unwanted stdout from PartitionWithAlternative for $name"
      }
      $filterWall=[double]$filterWall
      $assembleWall=0
    }
  
  }
  $bh=(Get-FileHash -LiteralPath $baseFile -Algorithm SHA256).Hash
  $ph=(Get-FileHash -LiteralPath $partsFile -Algorithm SHA256).Hash
  $timingDir=Join-Path $history $name
  [void][IO.Directory]::CreateDirectory($timingDir)
  $origin='measured'
  $wall=[double]0
  if($ReusePunch){
    $baseWall=$filterWall=$assembleWall=$wall=$null
    $origin='unavailable'
    $hit=$null
    if($TimingCsv){
      $found=@(Import-Csv -LiteralPath $TimingCsv | Where-Object {$_.dataset -eq $name -and $_.partitioner -eq $Partitioner})
      if($found.Count -ne 1){throw "Expected exactly one $name row in $TimingCsv"}
      $hit=$found[0]
      if($hit.status -ne 'MATCH' -or $hit.reference_base_sha256 -ne $bh -or $hit.reference_partition_sha256 -ne $ph){throw "Rejected timing reference for $name"}
      $origin=$TimingCsv
    }else{
      foreach($record in (Get-ChildItem -LiteralPath $timingDir -Filter '*.json' -File | Sort-Object LastWriteTimeUtc -Descending)){
        $cand=Get-Content -LiteralPath $record.FullName -Raw | ConvertFrom-Json
        if($cand.dataset -eq $name -and $cand.partitioner -eq $Partitioner -and $cand.base_sha256 -eq $bh -and $cand.partition_sha256 -eq $ph -and $cand.partition_wall_s -gt 0){
          $hit=$cand
          $origin=$record.FullName
          break
        }
      }
    }
    if($hit){
      if($hit.base_sha256 -ne $bh -or $hit.partition_sha256 -ne $ph){throw "Timing hash mismatch for $name"}
      $baseWall=[double]$hit.base_process_wall_s
      $filterWall=[double]$hit.punch_filter_wall_s
      $assembleWall=[double]$hit.punch_assemble_wall_s
      $wall=[double]$hit.partition_wall_s
      foreach($v in @($baseWall,$filterWall,$assembleWall,$wall)){
        if([double]::IsNaN($v) -or [double]::IsInfinity($v) -or $v -lt 0){throw 'Invalid timing'}
      }
      if($baseWall -le 0 -or $filterWall -le 0 -or ($Partitioner -eq 'punch' -and $assembleWall -le 0) -or [math]::Abs($wall-$filterWall-$assembleWall) -gt 0.00001){throw "Invalid stage sum for $name"}
    }else{
      Write-Warning "No hash-bound timings for $name. Legacy summary archived. Unknown times remain blank."
    }
  }else{
    $wall=[double]$filterWall+[double]$assembleWall
  }
  Write-Host "Timing source for $name = $origin"
  [pscustomobject]@{
    dataset=$name;partitioner=$Partitioner;source=$origin;reused=[bool]$ReusePunch
    base_sha256=$bh;partition_sha256=$ph;utc=[datetime]::UtcNow.ToString('o')
    base_process_wall_s=$baseWall;punch_filter_wall_s=$filterWall;punch_assemble_wall_s=$assembleWall;partition_wall_s=$wall
  } | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $timingDir "$session.json") -Encoding UTF8
  foreach($b in $runBackends){
    $b=[string]$b
    if($SkipSPoCH -and $b -eq 'spoch'){continue}
    $bDir=Join-Path $out $b
    $chDir=Join-Path $bDir 'ch'
    foreach($d in @($bDir,$chDir)){New-Item -ItemType Directory -Path $d -Force|Out-Null}
    $backend='';$chPath='';$spochIds='';$chWall=0.0;$chBuildInternal=$null
    $chReused=$false;$chReferencePath=''
    if($ReuseCH -and $b -in @('ech-static','ech-dynamic','spoch')){
      $referenceDir=Join-Path $outRoot $regionName
      $referenceBase=Join-Path (Join-Path $referenceDir 'base') 'ATDHL_BaseIndex.bin'
      if(-not (Test-Path -LiteralPath $referenceBase)){throw "Missing canonical PUNCH BaseIndex: $referenceBase. Build PUNCH $regionName first."}
      if($Partitioner -ne 'punch'){
        # Require byte-for-byte identical BaseIndex: guards node remapping, weights and attribute/seed drift.
        $actualHash=(Get-FileHash -LiteralPath $baseFile -Algorithm SHA256).Hash
        $referenceHash=(Get-FileHash -LiteralPath $referenceBase -Algorithm SHA256).Hash
        if($actualHash -ne $referenceHash){throw "Refusing CH reuse: BaseIndex SHA-256 differs between $name and canonical PUNCH $regionName. Verify same dataset, density, categories, seed, and node mapping (do NOT reuse incompatible CH)."}
      }
      $referenceCHDir=Join-Path (Join-Path $referenceDir $b) 'ch'
      if($b -in @('ech-static','ech-dynamic')){
        $backend='ech'
        $chPath=Join-Path $referenceCHDir 'ATDHL_CH_distance.bin'
        if(-not (Test-Path -LiteralPath $chPath)){throw "Missing persistent CH for $b : $chPath"}
        $metricsPath=Join-Path $referenceCHDir 'ch_metrics.csv'
        if(Test-Path -LiteralPath $metricsPath){
          $chStats=Import-Csv -LiteralPath $metricsPath | Select-Object -First 1
          $chBuildInternal=[double]$chStats.ranking_s+[double]$chStats.construction_s+[double]$chStats.packing_s
        }
      }else{
        $backend='spoch'
        $chPath=Join-Path $referenceCHDir 'spoch_ch.bin'
        $spochIds=Join-Path $referenceCHDir 'spoch_distance_ids.csv'
        if(-not (Test-Path -LiteralPath $chPath) -or -not (Test-Path -LiteralPath $spochIds)){throw "Missing canonical SPoCH CH or ID map in $referenceCHDir"}
        $buildLog=Join-Path $referenceCHDir 'spoch_build.log'
        if(Test-Path -LiteralPath $buildLog){
          $match=Select-String -LiteralPath $buildLog -Pattern 'total_time:\s*([0-9.]+)' | Select-Object -Last 1
          if($match){$chBuildInternal=[double]::Parse($match.Matches[0].Groups[1].Value,[Globalization.CultureInfo]::InvariantCulture)}
        }
      }
      $chReused=$true
      $chReferencePath=$chPath
      Write-Host "Reusing canonical $regionName/$b CH: $chPath (no CH construction)" -ForegroundColor Cyan
      $chManifest=[ordered]@{
        reused=$true;canonical_dataset=$regionName;partition_dataset=$name;backend=$b
        reference_ch=$chPath;reference_base=$referenceBase;current_base=$baseFile
        basis='byte-identical BaseIndex for alternative partitioner (SHA256)'
        internal_reference_build_seconds=$chBuildInternal
        note='CH construction wall time excluded from current run. Add reference CH time once for a stand-alone pipeline total.'
      }
      $chManifest | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $bDir 'ch_reuse_manifest.json') -Encoding UTF8
    }elseif($b -eq 'ech-static' -or $b -eq 'ech-dynamic'){
      $order=if($b -eq 'ech-static'){'static'}else{'dynamic-ed'}
      $backend='ech'
      $chArgs=@('--base',$baseFile,'--out',$chDir,'--order',$order,'--threads',([string]$cfg.threads),'--verify',([string]$cfg.ch_verify),'--bench',([string]$cfg.ch_query_bench),'--seed',([string]$cfg.seed))
      $chWall=RunExe "$name/$b CH" $chExe $chArgs (Join-Path $bDir '04-ch.log')
      $chPath=Join-Path $chDir 'ATDHL_CH_distance.bin'
      $chStats=Import-Csv -LiteralPath (Join-Path $chDir 'ch_metrics.csv') | Select-Object -First 1
      $chBuildInternal=[double]$chStats.ranking_s+[double]$chStats.construction_s+[double]$chStats.packing_s
    }elseif($b -eq 'spoch'){
      $backend='spoch'
      if(-not(Test-Path -LiteralPath $bridgeExe)){throw "Missing SPoCH bridge: $bridgeExe"}
      $sw=[System.Diagnostics.Stopwatch]::StartNew()
      Write-Host "`n>>> $name/SPoCH official ParlayLib/WSL" -ForegroundColor Cyan
      & $spochScript -InputD $graphInput -Out $chDir -BridgeExe $bridgeExe -Component ([string]$cfg.component) -Symmetry ([string]$cfg.symmetry) -Threads ([int]$cfg.threads) -MaxPop ([int]$cfg.spoch_max_pop) -SelectionFraction ([double]$cfg.spoch_selection_fraction) -VerifyPairs ([int]$cfg.ch_verify) -BenchmarkPairs ([int]$cfg.ch_query_bench)
      $sw.Stop();$chWall=$sw.Elapsed.TotalSeconds
      $chPath=Join-Path $chDir 'spoch_ch.bin'
      if(-not(Test-Path -LiteralPath $chPath)){throw "SPoCH failed to produce CH index $chPath"}
      $spochIds=Join-Path $chDir 'spoch_distance_ids.csv'
      $match=Select-String -Path (Join-Path $chDir 'spoch_build.log') -Pattern 'total_time:\s*([0-9.]+)' | Select-Object -Last 1
      if($match){$chBuildInternal=[double]::Parse($match.Matches[0].Groups[1].Value,[Globalization.CultureInfo]::InvariantCulture)}
    }elseif($b -eq 'traditional'){
      if($ReuseCH){Write-Warning 'Traditional CH adapter has no persistent CH file. It will initialize inside FullIndex even with -ReuseCH.'}
      # Uses original Contraction-Hierarchies/CH/ch.h through an isolated adapter.
      # The old code has no persistent CH serialization, so ch size is reported N/A.
      $backend='legacy';$chPath=Join-Path $baseDir 'CH_legacy_graph.txt'
    }else{throw "Unsupported backend: $b"}
    # Construct CH once per backend, then reuse its exact boundary-distance oracle
    # for both TD elimination strategies. The old 'index' folder is not overwritten.
    foreach($td in $selectedTdOrders){
      $strategyDir=Join-Path $bDir ("td-"+$td)
      $indexDir=Join-Path $strategyDir 'index'
      New-Item -ItemType Directory -Force -Path $indexDir | Out-Null
      $indexArgs=@('--base',$baseFile,'--partition',$partsFile,'--backend',$backend,'--ch',$chPath,'--out',$indexDir,'--td-order',$td,'--threads',([string]$cfg.threads),'--verify',([string]$cfg.verify_same_pairs),'--verify-boundary',([string]$cfg.verify_boundary_pairs),'--verify-constraints',([string]$cfg.verify_constraint_filters),'--seed',([string]$cfg.seed),'--max-boundary-pairs',([string]$cfg.max_boundary_pairs),'--max-fill-edges',([string]$cfg.max_fill_edges_per_instance),'--max-label-entries',([string]$cfg.max_label_entries_per_instance))
      if($backend -eq 'spoch'){$indexArgs+=@('--spoch-ids',$spochIds)}
      $indexWall=RunExe "$name/$b TD=$td FULL ATDHL INDEX" $fullExe $indexArgs (Join-Path $strategyDir '05-full-index.log')
      $metrics=Get-Content (Join-Path $indexDir 'metrics.json') -Raw | ConvertFrom-Json
      if($b -eq 'traditional'){$chBuildInternal=[double]$metrics.times.oracle_init_s}
      $chBytes=if($b -eq 'traditional'){$null}else{(Get-Item $chPath).Length}
      $tdStats=Import-Csv -LiteralPath (Join-Path $indexDir 'td_summary.csv') | Select-Object -First 1
      $row=[ordered]@{
        dataset=$name;partitioner=$Partitioner;backend=$b;td_order=$td;original_vertices=$metrics.n;original_edges=$metrics.m_undirected;
        punch_partitions=$metrics.partitions;max_partition=$metrics.max_partition;
        disconnected_partitions=$metrics.disconnected_partitions;
        boundary_nodes=$metrics.boundary_vertices;cut_edges=$metrics.crossing_edges;overlay_edges=$metrics.overlay_edges;
        boundary_pairs=$metrics.boundary_pairs;
        partition_width_mean=$tdStats.partition_width_mean;partition_width_p50=$tdStats.partition_width_p50;partition_width_p95=$tdStats.partition_width_p95;partition_width_max=$tdStats.partition_width_max;
        overlay_width=$tdStats.overlay_width;td_fill_edges=$metrics.td_fill_edges;hub_entries=$metrics.hub_label_entries;
        td_labels_serialized_bytes=$tdStats.total_label_bytes;
        verified_all_pairs=$metrics.verification_all_pairs;verified_same=$metrics.verification_same_partition;verified_cross=$metrics.verification_cross_partition;verified_boundary=$metrics.verification_boundary;verified_constraint_filters=$metrics.verification_constraints;
        base_process_wall_s=$baseWall;punch_filter_wall_s=$filterWall;punch_assemble_wall_s=$assembleWall;
        partition_wall_s=$wall;
        ch_internal_build_s=$chBuildInternal;ch_process_wall_s=$chWall;
        ch_reused=$chReused;ch_reference_path=$chReferencePath;
        oracle_init_s=$metrics.times.oracle_init_s;overlay_s=$metrics.times.overlay_and_augmented_s;
        parallel_tdhl_wall_s=$metrics.times.parallel_td_hub_s;
        td_elimination_worker_seconds_sum=$tdStats.elimination_worker_seconds_sum;
        td_labeling_worker_seconds_sum=$tdStats.labeling_worker_seconds_sum;
        lcc_s=$metrics.times.original_lcc_s;constraint_index_s=$metrics.times.constraint_indexes_s;
        index_process_wall_s=$indexWall;
        base_file_bytes=$metrics.bytes_base_file;ch_file_bytes=$chBytes;derived_file_bytes=$metrics.bytes_derived_index;
        total_saved_bytes_known=if($b -eq 'traditional'){$null}else{[long]$metrics.bytes_base_file+[long]$chBytes+[long]$metrics.bytes_derived_index}
      }
      $row['timing_session']=$session
      $row['timing_origin']=$origin
      $row['base_sha256']=$bh
      $row['partition_sha256']=$ph
      [pscustomobject]$row | Export-Csv -LiteralPath (Join-Path $history "runs_$session.csv") -Append -NoTypeInformation -Encoding UTF8
      # Replace only this dataset/backend/TD combination, keeping previous datasets.
      for($i=$collected.Count-1;$i -ge 0;--$i){
        $previous=$collected[$i]
        if($previous.dataset -eq $name -and $previous.backend -eq $b -and $previous.td_order -eq $td){$collected.RemoveAt($i)}
      }
      for($i=$tdDetail.Count-1;$i -ge 0;--$i){
        $previous=$tdDetail[$i]
        if($previous.dataset -eq $name -and $previous.backend -eq $b -and $previous.td_order -eq $td){$tdDetail.RemoveAt($i)}
      }
      for($i=$tdSummaries.Count-1;$i -ge 0;--$i){
        $previous=$tdSummaries[$i]
        if($previous.dataset -eq $name -and $previous.backend -eq $b -and $previous.td_order -eq $td){$tdSummaries.RemoveAt($i)}
      }
      $collected.Add([pscustomobject]$row)
      $pending=Join-Path $history "pending_$session.csv"
      $collected | Export-Csv -LiteralPath $pending -NoTypeInformation -Encoding UTF8
      if(Test-Path -LiteralPath $summary){[IO.File]::Replace($pending,$summary,($pending+'.bak'))}else{[IO.File]::Move($pending,$summary)}
      foreach($r in @(Import-Csv -LiteralPath (Join-Path $indexDir 'td_widths.csv'))){
        $vals=[ordered]@{dataset=$name;partitioner=$Partitioner;backend=$b}
        foreach($prop in $r.PSObject.Properties){$vals[$prop.Name]=$prop.Value}
        $tdDetail.Add([pscustomobject]$vals)
      }
      $vals=[ordered]@{dataset=$name;partitioner=$Partitioner;backend=$b}
      foreach($prop in $tdStats.PSObject.Properties){$vals[$prop.Name]=$prop.Value}
      $tdSummaries.Add([pscustomobject]$vals)
      $tdDetail | Export-Csv -LiteralPath (Join-Path $outRoot 'TD_widths_all.csv') -NoTypeInformation -Encoding UTF8
      $tdSummaries | Export-Csv -LiteralPath (Join-Path $outRoot 'TD_summary_all.csv') -NoTypeInformation -Encoding UTF8
      Write-Host "COMPLETED $name/$b TD=$td : exact full index saved and verified" -ForegroundColor Green
    }
  }
}
# Pairwise MD vs MD-Fill comparisons; report differences without assuming a better strategy.
$comparison=New-Object System.Collections.Generic.List[object]
foreach($group in @($tdSummaries | Group-Object dataset,backend)){
  $md=@($group.Group | Where-Object { $_.td_order -eq 'md' } | Select-Object -First 1)
  $mf=@($group.Group | Where-Object { $_.td_order -eq 'md-fill' } | Select-Object -First 1)
  if($md.Count -eq 0 -or $mf.Count -eq 0){continue}
  $a=$md[0];$b=$mf[0]
  $comparison.Add([pscustomobject][ordered]@{
    dataset=$a.dataset;backend=$a.backend;
    md_part_p95_width=$a.partition_width_p95;md_fill_part_p95_width=$b.partition_width_p95;
    md_overlay_width=$a.overlay_width;md_fill_overlay_width=$b.overlay_width;
    md_total_fill_edges=$a.total_fill_edges;md_fill_total_fill_edges=$b.total_fill_edges;
    md_hub_entries=$a.total_hub_entries;md_fill_hub_entries=$b.total_hub_entries;
    md_td_wall_s=$a.parallel_tdhl_wall_s;md_fill_td_wall_s=$b.parallel_tdhl_wall_s;
    delta_p95_width=([double]$b.partition_width_p95-[double]$a.partition_width_p95);
    delta_overlay_width=([double]$b.overlay_width-[double]$a.overlay_width);
    delta_fill_edges=([long]$b.total_fill_edges-[long]$a.total_fill_edges);
    delta_hub_entries=([long]$b.total_hub_entries-[long]$a.total_hub_entries)
  })
}
# A per-instance paired report, including overlay, is convenient for plotting scatter/CDF.
$paired=New-Object System.Collections.Generic.List[object]
foreach($group in @($tdDetail | Group-Object dataset,backend,instance,partition_id)){
  $md=@($group.Group | Where-Object { $_.td_order -eq 'md' } | Select-Object -First 1)
  $mf=@($group.Group | Where-Object { $_.td_order -eq 'md-fill' } | Select-Object -First 1)
  if($md.Count -eq 0 -or $mf.Count -eq 0){continue}
  $a=$md[0];$b=$mf[0]
  if($a.vertices -ne $b.vertices -or $a.td_input_edges -ne $b.td_input_edges){throw "Inconsistent TD input graph in $($a.dataset)/$($a.backend)/$($a.instance)/$($a.partition_id)"}
  $paired.Add([pscustomobject][ordered]@{
    dataset=$a.dataset;backend=$a.backend;instance=$a.instance;partition_id=$a.partition_id;
    vertices=$a.vertices;td_input_edges=$a.td_input_edges;
    md_width=$a.treewidth;md_fill_width=$b.treewidth;delta_width=([long]$b.treewidth-[long]$a.treewidth);
    md_filled_edges=$a.fill_edges;md_fill_filled_edges=$b.fill_edges;delta_fill_edges=([long]$b.fill_edges-[long]$a.fill_edges);
    md_hub_entries=$a.hub_entries;md_fill_hub_entries=$b.hub_entries;delta_hub_entries=([long]$b.hub_entries-[long]$a.hub_entries);
    md_elimination_s=$a.elimination_s;md_fill_elimination_s=$b.elimination_s;
    md_labeling_s=$a.labeling_s;md_fill_labeling_s=$b.labeling_s
  })
}
if($paired.Count -gt 0){$paired | Export-Csv -LiteralPath (Join-Path $outRoot 'TD_partition_comparison.csv') -NoTypeInformation -Encoding UTF8}
if($comparison.Count -gt 0){$comparison | Export-Csv -LiteralPath (Join-Path $outRoot 'TD_strategy_comparison.csv') -NoTypeInformation -Encoding UTF8}
Write-Host "`nAll enabled datasets/backends completed. Summary: $(Join-Path $outRoot 'ATDHL_all_runs.csv')" -ForegroundColor Green

}finally{$lock.Dispose()}
