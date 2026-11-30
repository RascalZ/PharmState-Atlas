[CmdletBinding()]
param([ValidateSet('Verify','Replay')][string]$Stage='Verify')
$ErrorActionPreference='Stop'
$project=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../../..')).Path
$computePy=Join-Path $project 'NEW/runtime/cadrres/venv/Scripts/python.exe'
$graphicsPy='D:/Env/python3/python.exe'
$rscript='D:/Env/R-4.4.0/bin/Rscript.exe'
function Invoke-Checked([string]$exe,[string[]]$arguments) {
    & $exe @arguments
    if ($LASTEXITCODE -ne 0) { throw "Program failed with exit code $LASTEXITCODE ($exe)" }
}
$names=@('LC_ALL','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS','TMP','TEMP')
$previous=@{}
foreach ($name in $names) { $previous[$name]=[Environment]::GetEnvironmentVariable($name,'Process') }
Push-Location -LiteralPath $PSScriptRoot
try {
    $taskTemp=[IO.Directory]::CreateDirectory((Join-Path $PSScriptRoot 'cache/tmp')).FullName
    $env:LC_ALL='C'
    foreach ($name in @('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')) {
        [Environment]::SetEnvironmentVariable($name,'1','Process')
    }
    $env:TMP=$taskTemp
    $env:TEMP=$taskTemp
    if($Stage -eq 'Replay') {
        Invoke-Checked $computePy @('-B','-X','utf8','scripts/prepare.py')
        Invoke-Checked $rscript @('--vanilla','scripts/fit.R')
        Invoke-Checked $computePy @('-B','-X','utf8','scripts/rank.py')
        Invoke-Checked $computePy @('-B','-X','utf8','scripts/independent.py')
        Invoke-Checked $rscript @('--vanilla','scripts/verify_rank.R')
        Invoke-Checked $computePy @('-B','-X','utf8','scripts/package.py')
        Invoke-Checked $graphicsPy @('-B','-X','utf8','scripts/figure.py')
    }
    Invoke-Checked $computePy @('-B','-X','utf8','scripts/audit.py')
} finally {
    foreach ($name in $names) { [Environment]::SetEnvironmentVariable($name,$previous[$name],'Process') }
    Pop-Location
}
