[CmdletBinding()]
param(
 [string]$Root=(Split-Path -Parent $PSScriptRoot),
 [string]$Config='',
 [ValidateSet('punch','kahip')][string[]]$Methods=@('punch','kahip'),
 [string]$KaHIPExe='kaffpa',
 [switch]$CheckOnly
)
$ErrorActionPreference='Stop'
$Root=(Resolve-Path -LiteralPath $Root).Path
if(!$Config){$Config=Join-Path $Root 'ATDHL-FullIndex\pipeline.config.json'}
$cfg=Get-Content -LiteralPath $Config -Raw | ConvertFrom-Json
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
$exeDir=Join-Path $root 'bin\Release\x64'
$partitionExe=Join-Path $exeDir 'ATDHL_Partition_Adapter.exe'
function Ensure-PartitionExe {
  if(!(Test-Path -LiteralPath $partitionExe -PathType Leaf)){throw "Missing $partitionExe"}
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
  if($Partitioner -eq 'kahip'){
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
$filterExe=Join-Path $exeDir 'Filter.exe'
$assembleExe=Join-Path $exeDir 'Assemble.exe'

function Get-Digest([string]$file){ (Get-FileHash -LiteralPath $file -Algorithm SHA256).Hash }
function Confirm-X64([string]$exe){
 $reader=[IO.BinaryReader]::new([IO.File]::OpenRead($exe))
 try{
   $reader.BaseStream.Position=60
   $reader.BaseStream.Position=$reader.ReadInt32()
   if($reader.ReadUInt32() -ne 17744 -or $reader.ReadUInt16() -ne 34404){throw "Expected x64 PE file: $exe"}
 }finally{$reader.Dispose()}
}
$dataset=@($cfg.datasets | Where-Object {$_.name -eq 'CTR'})
if($dataset.Count -ne 1){throw 'Expected exactly one CTR configuration'}
$dataset=$dataset[0]
if($dataset.punch_U -ne 4096 -or $dataset.punch_M -ne 16 -or $cfg.punch_C -ne 2 -or $cfg.punch_f -ne 10 -or $cfg.punch_FI -ne 16 -or $cfg.seed -ne 20261201 -or $cfg.categories -ne 8 -or $cfg.density -ne 1 -or $cfg.attribute_mode -ne 'uniform' -or $cfg.component -ne 'require' -or $cfg.symmetry -ne 'strict'){throw 'Configuration differs from CTR reference. Check pipeline.config.json.'}
$graphInput=Resolve-InRoot $dataset.input_d
$coord=Resolve-InRoot $dataset.coordinates
$refRoot=Resolve-InRoot $cfg.output_root
$methods=@($Methods | ForEach-Object {$_.ToLowerInvariant()} | Select-Object -Unique)
if(!$methods.Count){throw 'Select punch or kahip'}
$expected=@{punch='66FB7BD81BFD3853F4023B049CFC7CACD849C302FFCC8602A109378CDCD4EA57';kahip='E1C1A669383E0747697182AE2A1F6376E9DEE14BB96CF5E0DE99C8DB645D72F4'}
foreach($f in @($graphInput,$coord)){if(!(Test-Path -LiteralPath $f -PathType Leaf)){throw "Missing $f"}}
Confirm-X64 $baseExe
if($methods -contains 'punch'){Confirm-X64 $filterExe;Confirm-X64 $assembleExe}
if($methods -contains 'kahip'){
 Confirm-X64 $partitionExe
 & wsl.exe -d Ubuntu-24.04 -- /usr/bin/test -x $KaHIPExe
 if($LASTEXITCODE -ne 0){throw "Cannot execute $KaHIPExe in Ubuntu-24.04"}
 & wsl.exe -d Ubuntu-24.04 -- /usr/bin/test -r (WslPath $graphInput)
 if($LASTEXITCODE -ne 0){throw 'WSL drive mount check failed'}
}
$refs=@{}
foreach($method in $methods){
 $name=if($method -eq 'punch'){'CTR'}else{'CTR__kahip'}
 $ref=Join-Path $refRoot $name
 $h=Get-Digest (Join-Path $ref 'punch\node_clusters.txt')
 if($h -ne $expected[$method]){throw "Existing $name partition differs from December reference. Verify -Root."}
 $refs[$method]=Get-Digest (Join-Path $ref 'base\ATDHL_BaseIndex.bin')
 Write-Host "Verified reference $name $h"
}
if($CheckOnly){Write-Host 'CHECK OK. No experiment launched.' -ForegroundColor Green;return}
$tag=(Get-Date -Format 'yyyyMMdd_HHmmss')+'_'+[guid]::NewGuid().ToString('N').Substring(0,8)
$jobDir=Join-Path $Root "results\CTR_Timing_$tag"
$report=Join-Path $jobDir 'report'
[void][IO.Directory]::CreateDirectory($report)
Copy-Item -LiteralPath $Config -Destination (Join-Path $report 'pipeline.config.json')
$csv=Join-Path $report 'CTR_retimed.csv'
$failures=@()
Write-Host "New run: $jobDir"
foreach($Partitioner in $methods){
  $name=if($Partitioner -eq 'punch'){'CTR'}else{'CTR__kahip'}
  $out=Join-Path $jobDir $name
  $pack=Join-Path $report $name
  $baseDir=Join-Path $out 'base'
  $filterDir=Join-Path $out 'filter'
  $punchDir=Join-Path $out 'punch'
  foreach($d in @($baseDir,$filterDir,$punchDir,$pack)){[void][IO.Directory]::CreateDirectory($d)}
  $baseFile=Join-Path $baseDir 'ATDHL_BaseIndex.bin'
  $partsFile=Join-Path $punchDir 'node_clusters.txt'
  $started=[datetime]::UtcNow.ToString('o')
  $baseWall=$filterWall=$assembleWall=$null
  $bh=$ph=$null
  $status='ERROR'
  $why=''
  Push-Location -LiteralPath $out
  try{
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
  
    $bh=Get-Digest $baseFile
    $ph=Get-Digest $partsFile
    $status=if($bh -eq $refs[$Partitioner] -and $ph -eq $expected[$Partitioner]){'MATCH'}else{'MISMATCH'}
  }catch{$why=$_.Exception.Message}
  finally{Pop-Location}
  if($status -ne 'MATCH'){$failures+=$name;Write-Warning "$name $status $why"}
  $total=if($null -ne $filterWall -and $null -ne $assembleWall){[double]$filterWall+[double]$assembleWall}else{$null}
  [pscustomobject][ordered]@{
   dataset=$name;partitioner=$Partitioner;status=$status;started_utc=$started;finished_utc=[datetime]::UtcNow.ToString('o')
   base_process_wall_s=$baseWall;punch_filter_wall_s=$filterWall;punch_assemble_wall_s=$assembleWall;partition_wall_s=$total
   base_sha256=$bh;partition_sha256=$ph;reference_base_sha256=$refs[$Partitioner];reference_partition_sha256=$expected[$Partitioner];error=$why
  } | Export-Csv -LiteralPath $csv -Append -NoTypeInformation -Encoding UTF8
  Get-ChildItem -LiteralPath $out -File -Filter '*.log' | Copy-Item -Destination $pack
  foreach($file in @((Join-Path $baseDir 'metrics.json'),(Join-Path $punchDir 'partitioner_metrics.csv'))){
    if(Test-Path -LiteralPath $file){Copy-Item -LiteralPath $file -Destination $pack}
  }
  Write-Host "$name $status Base=$baseWall Partition=$total seconds"
}
$zip=Join-Path $jobDir "CTR_Timing_$tag.zip"
Compress-Archive -LiteralPath $report -DestinationPath $zip
Write-Host "Report: $zip" -ForegroundColor Cyan
if($failures.Count){throw "Do not merge unverified timings: $failures. See $csv"}
