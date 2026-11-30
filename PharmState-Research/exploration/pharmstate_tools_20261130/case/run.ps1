[CmdletBinding()]
param()
$ErrorActionPreference = 'Stop'
$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../../../..')).Path
$studyPython = Join-Path $projectRoot 'NEW/runtime/cadrres/venv/Scripts/python.exe'
$studyR = 'D:/Env/R-4.4.0/bin/Rscript.exe'
$previousLocale = $env:LC_ALL
Push-Location -LiteralPath $PSScriptRoot
try {
    $env:LC_ALL = 'English_United States.utf8'
    & $studyPython -B -X utf8 (Join-Path $PSScriptRoot 'prepare_case.py')
    if ($LASTEXITCODE -ne 0) { throw 'Input verification or readout construction failed' }
    & $studyR --vanilla (Join-Path $PSScriptRoot 'fit_case.R')
    if ($LASTEXITCODE -ne 0) { throw 'Donor models failed' }
    & $studyPython -B -X utf8 (Join-Path $PSScriptRoot 'summarize_case.py')
    if ($LASTEXITCODE -ne 0) { throw 'Donor and assay summaries failed' }
    & $studyPython -B -X utf8 (Join-Path $PSScriptRoot 'verify_case.py')
    if ($LASTEXITCODE -ne 0) { throw 'Independent audit failed' }
} finally {
    $env:LC_ALL = $previousLocale
    Pop-Location
}

