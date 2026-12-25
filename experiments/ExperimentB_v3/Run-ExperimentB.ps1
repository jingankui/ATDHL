# Windows PowerShell 5.1 / PowerShell 7; independent Release x64 build.
[CmdletBinding()]
param(
 [string]$Root=(Join-Path $PSScriptRoot '../..'),
 [ValidatePattern('^[A-Za-z0-9_-]+$')][string]$Region='NY',
 [ValidateSet('punch','kahip','inertial-flow')][string]$Partitioner='punch',
 [ValidateSet('ech-dynamic','spoch','traditional','ech-static')][string]$Backend='ech-dynamic',
 [ValidateSet('md','md-fill')][string]$Order='md-fill',
 [ValidateRange(1,1000000)][int]$Pairs=100,
 [ValidateRange(1,100)][int]$Repeats=6,
 [ValidateRange(0,1000000)][int]$Stress=30,
 [uint32]$Seed=20261201,
 [string]$Pipeline='',
 [switch]$CheckOnly,
 [switch]$SelfTest
)
$ErrorActionPreference='Stop'
$root=(Resolve-Path -LiteralPath $Root).Path
$Order=$Order.ToLowerInvariant()
$src=Join-Path $root 'ATDHL-FullIndex\src'
$baseDir=Join-Path $root 'ATDHL-BaseIndex'
$inc=Join-Path $baseDir 'include'
$cpp=Join-Path $PSScriptRoot 'experiment_b.cpp'
$baseCpp=Join-Path $baseDir 'src\base.cpp'
$chCpp=Join-Path $baseDir 'src\parallel_ch.cpp'
$fullCpp=Join-Path $src 'full_index.cpp'
$files=@($cpp,$baseCpp,$chCpp,$fullCpp,(Join-Path $src 'full_index.hpp'),(Join-Path $inc 'atdhl\base.hpp'),(Join-Path $inc 'atdhl\parallel_ch.hpp'))
$tag=if($Partitioner -eq 'punch'){$Region}else{"$($Region)__$Partitioner"}
if(!$Pipeline){$Pipeline=Join-Path $root 'results\ATDHL_FullPipeline'}
if($SelfTest){
    $tag='DEMO';$base='DEMO';$full='DEMO';$Order='md-fill';$Stress=5;$Pairs=30
}else{
    $dir=Join-Path $Pipeline $tag
    $base=Join-Path $dir 'base\ATDHL_BaseIndex.bin'
    $id=Join-Path $dir "$Backend\td-$Order\index"
    $full=Join-Path $id 'ATDHL_FullIndex.bin'
    $files+=@($base,$full)
    $meta=Join-Path $id 'td_summary.csv'
    if(Test-Path -LiteralPath $meta){
        $td=Import-Csv -LiteralPath $meta | Select-Object -First 1
        if($td.td_order -ne $Order){throw 'Selected TD order differs from td_summary.csv'}
    }else{Write-Warning 'No td_summary.csv. Confirm the order using the original build log.'}
}
foreach($f in $files){if(!(Test-Path -LiteralPath $f -PathType Leaf)){throw "Missing input: $f"}}
foreach($token in @('tree_decompose','FullIndex::query','FullIndex::load')){
 if(!(Select-String -LiteralPath $fullCpp -Pattern $token -SimpleMatch -Quiet)){throw "Local source differs: missing $token"}
}
if($env:VSCMD_ARG_TGT_ARCH -ne 'x64' -or !(Get-Command cl.exe -ErrorAction SilentlyContinue)){
    $vswhere=Join-Path ([Environment]::GetFolderPath('ProgramFilesX86')) 'Microsoft Visual Studio\Installer\vswhere.exe'
    if(!(Test-Path -LiteralPath $vswhere)){throw 'Use x64 Native Tools Command Prompt or Developer PowerShell (x64), with MSVC C++ installed.'}
    $vs=& $vswhere -latest -prerelease -products '*' -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath
    if(!$vs){throw 'MSVC x64 tools not found.'}
    $dev=Join-Path $vs 'Common7\Tools\VsDevCmd.bat'
    $vars=& $env:ComSpec /d /c "call ""$dev"" -no_logo -arch=x64 -host_arch=x64 >nul && set"
    if($LASTEXITCODE -ne 0){throw 'VsDevCmd failed. Use Developer PowerShell (x64).'}
    foreach($line in $vars){
        if($line -match '^([^=]+)=(.*)$'){[Environment]::SetEnvironmentVariable($Matches[1],$Matches[2],'Process')}
    }
}
$cl=(Get-Command cl.exe -ErrorAction Stop).Source
if($env:VSCMD_ARG_TGT_ARCH -ne 'x64'){throw 'An x64 compiler environment is required.'}
$stamp=(Get-Date -Format 'yyyyMMdd_HHmmss')+'_'+[guid]::NewGuid().ToString('N').Substring(0,8)
$job=Join-Path $Root "results\ExperimentB_v3\$($tag)_$($Backend)_$($Order)_$stamp"
[void][IO.Directory]::CreateDirectory($job)
$exe=Join-Path $job 'expb.exe'
$out=Join-Path $job 'data'
Write-Host "Output directory: $job"
Push-Location -LiteralPath $job
try{
    & $cl /nologo /std:c++17 /O2 /EHsc /DNDEBUG /utf-8 /bigobj "/I$src" "/I$inc" $cpp $baseCpp $chCpp "/Fe$exe" /link Psapi.lib
    if($LASTEXITCODE -ne 0 -or !(Test-Path -LiteralPath $exe)){throw 'Experiment B build failed. Save the first compiler error.'}
    if($CheckOnly){Write-Host 'CHECK OK. Compiled only, no queries.';return}
    $hashes=foreach($f in $files){[pscustomobject]@{name=(Split-Path -Leaf $f);sha256=(Get-FileHash -Algorithm SHA256 -LiteralPath $f).Hash}}
    & $exe $base $full $Order "$Pairs" "$Repeats" "$Seed" "$Stress" $out
    $rc=$LASTEXITCODE
    if(!(Test-Path -LiteralPath $out)){throw "No report generated. Exit $rc"}
    [ordered]@{dataset=$tag;backend=$Backend;order=$Order;per_group=$Pairs;repeats=$Repeats;seed=$Seed;stress_limit=$Stress;version=3;partitioner=$Partitioner;verify_limit=$env:ATDHL_VERIFY;self_test=[bool]$SelfTest;exit_code=$rc;compiler=(Get-Item -LiteralPath $cl).VersionInfo.FileVersion;hashes=$hashes} |
        ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $out 'manifest.json') -Encoding UTF8
    $zip=Join-Path $job 'ExperimentB_v3_results.zip'
    $reports=@(Get-ChildItem -LiteralPath $out -File | Where-Object {$_.Extension -in @('.csv','.json')} | ForEach-Object {$_.FullName})
    Compress-Archive -LiteralPath $reports -DestinationPath $zip
    Write-Host "Report: $zip"
    if($rc -ne 0){throw "Incomplete or incorrect run. Exit $rc. Do not use these timings."}
    Import-Csv -LiteralPath (Join-Path $out 'summary.csv') | Format-Table group,method,n,mean_us,median_batch_us,mean_boundary_calls,matches,accuracy -AutoSize
}finally{Pop-Location}
