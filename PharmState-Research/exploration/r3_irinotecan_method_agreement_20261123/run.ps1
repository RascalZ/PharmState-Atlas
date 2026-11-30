[CmdletBinding()]
param(
    [ValidateSet("Prepare","Fit","Report","Replay","Verify","Query")]
    [string]$Stage = "Verify",
    [ValidateSet("point","unit","inherited")]
    [string]$Query = "point",
    [string]$Id
)
$ErrorActionPreference = "Stop"
$task = $PSScriptRoot
$project = (Resolve-Path -LiteralPath (Join-Path $task "../../..")).Path
$pyStudy = (Resolve-Path -LiteralPath (Join-Path $project "NEW/runtime/cadrres/venv/Scripts/python.exe")).Path
$rStudy = "D:/Env/R-4.4.0/bin/Rscript.exe"
$oldPlotDir=$env:MPLCONFIGDIR
$oldBlasThreads=$env:OPENBLAS_NUM_THREADS
$oldLocale=$env:LC_ALL
function Invoke-AnalysisPy {
    & $pyStudy -B -X utf8 @args
    if ($LASTEXITCODE -ne 0) { throw "Analysis Python step $($args[0]) exited $LASTEXITCODE" }
}
function Invoke-AnalysisR {
    & $rStudy --vanilla @args
    if ($LASTEXITCODE -ne 0) { throw "Analysis R step $($args[0]) exited $LASTEXITCODE" }
}
function Set-StudyGroups {
    Invoke-AnalysisPy scripts/initial_draft.py
    Invoke-AnalysisPy scripts/freeze.py
    Invoke-AnalysisPy scripts/membership.py
    if (-not (Test-Path -LiteralPath "checks/support_freeze.json")) {
        Invoke-AnalysisR scripts/models.R gate
    }
    Invoke-AnalysisPy scripts/match_support.py
    Invoke-AnalysisPy scripts/verify.py seals
}
function Fit-Study {
    Invoke-AnalysisPy scripts/verify.py seals
    Invoke-AnalysisR scripts/models.R fit
    Invoke-AnalysisR scripts/matched_fit.R
    Invoke-AnalysisR scripts/independent.R
    Invoke-AnalysisR scripts/independent_atac.R
}
function Write-StudyOutputs {
    Invoke-AnalysisPy scripts/summarize.py
    Invoke-AnalysisPy scripts/evidence.py
    Invoke-AnalysisPy scripts/figures.py
    Invoke-AnalysisPy scripts/manuscript.py
    Invoke-AnalysisPy scripts/database.py build
}
Push-Location -LiteralPath $task
try {
    $env:MPLCONFIGDIR = Join-Path $task "checks/matplotlib"
    $env:OPENBLAS_NUM_THREADS = "1"
    $env:LC_ALL = "C"
    switch ($Stage) {
        "Prepare" { Set-StudyGroups }
        "Fit" { Fit-Study }
        "Report" { Write-StudyOutputs; Invoke-AnalysisPy scripts/verify.py delivery }
        "Replay" { Set-StudyGroups; Fit-Study; Write-StudyOutputs; Invoke-AnalysisPy scripts/verify.py delivery }
        "Verify" { Invoke-AnalysisPy scripts/verify.py delivery }
        "Query" {
            if ($Id) { Invoke-AnalysisPy scripts/database.py $Query $Id }
            else { Invoke-AnalysisPy scripts/database.py $Query }
        }
    }
} finally {
    $env:MPLCONFIGDIR = $oldPlotDir
    $env:OPENBLAS_NUM_THREADS = $oldBlasThreads
    $env:LC_ALL = $oldLocale
    Pop-Location
}
