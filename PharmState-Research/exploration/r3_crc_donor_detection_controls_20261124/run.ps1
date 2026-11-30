[CmdletBinding()]
param([ValidateSet('Verify','Replay')][string]$Stage='Verify')
$ErrorActionPreference='Stop'
$project=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../../..')).Path
$computePy=Join-Path $project 'NEW/runtime/cadrres/venv/Scripts/python.exe'
$graphicsPy='D:/Env/python3/python.exe'
$rscript='D:/Env/R-4.4.0/bin/Rscript.exe'
function Invoke-Step([string]$binary,[string[]]$params) {
    & $binary @params
    if ($LASTEXITCODE -ne 0) { throw "Stage failed: $binary ($LASTEXITCODE)" }
}
$names=@('LC_ALL','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS','TMP','TEMP')
$previous=@{}
foreach ($name in $names) { $previous[$name]=[Environment]::GetEnvironmentVariable($name,'Process') }
Push-Location -LiteralPath $PSScriptRoot
try {
    $tmpFolder=[IO.Directory]::CreateDirectory((Join-Path $PSScriptRoot 'cache/tmp')).FullName
    $env:LC_ALL='C'
    foreach ($name in @('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')) {
        [Environment]::SetEnvironmentVariable($name,'1','Process')
    }
    $env:TMP=$tmpFolder
    $env:TEMP=$tmpFolder
    if ($Stage -eq 'Replay') {
        Invoke-Step $computePy @('-B','-X','utf8','scripts/freeze.py')
        Invoke-Step $computePy @('-B','-X','utf8','scripts/score_blind.py')
        Invoke-Step $computePy @('-B','-X','utf8','scripts/independent_checks.py','scores')
        Invoke-Step $rscript @('--vanilla','scripts/depth.R')
        Invoke-Step $computePy @('-B','-X','utf8','scripts/independent_checks.py','depth')
        Invoke-Step $computePy @('-B','-X','utf8','scripts/publish_tables.py')
        Invoke-Step $graphicsPy @('-B','-X','utf8','scripts/figure.py')
    }
    Invoke-Step $computePy @('-B','-X','utf8','scripts/audit_delivery.py')
} finally {
    foreach ($name in $names) { [Environment]::SetEnvironmentVariable($name,$previous[$name],'Process') }
    Pop-Location
}
