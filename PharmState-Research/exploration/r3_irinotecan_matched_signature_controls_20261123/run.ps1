[CmdletBinding()]
param(
    [ValidateSet("Replay","Prepare","Refit","Report","Verify","Trace","Query")][string]$Stage="Verify",
    [string]$Study="GSE294559",
    [string]$Set="C001",
    [string]$Donor=""
)
$ErrorActionPreference="Stop"
$task=$PSScriptRoot
$projectRoot=(Resolve-Path -LiteralPath (Join-Path $task "../../..")).Path
$studyPython=(Resolve-Path -LiteralPath (Join-Path $projectRoot "NEW/runtime/cadrres/venv/Scripts/python.exe")).Path
$studyR="D:/Env/R-4.4.0/bin/Rscript.exe"
$oldLC=$env:LC_ALL
$oldBlas=$env:OPENBLAS_NUM_THREADS
$oldOmp=$env:OMP_NUM_THREADS
$oldDataThreads=$env:R_DATATABLE_NUM_THREADS
$oldForce=$env:SG_FORCE_FIT
function Run-Python {
    & $studyPython -B -X utf8 @args
    if ($LASTEXITCODE -ne 0) { throw "Python step $($args[0]) exited $LASTEXITCODE" }
}
function Run-R {
    & $studyR --vanilla @args
    if ($LASTEXITCODE -ne 0) { throw "R step $($args[0]) exited $LASTEXITCODE" }
}
function Get-StudyDesign([string]$phase) {
    Run-Python scripts/prepare.py $phase
    Run-R scripts/ranks.R $phase
    Run-Python scripts/score.py $phase real
    Run-R scripts/model.R $phase real
    Run-Python scripts/replay.py $phase
    Run-Python scripts/match.py $phase
}
function Run-StudyPhase([string]$phase) {
    Get-StudyDesign $phase
    Run-Python scripts/seal.py $phase
    Run-Python scripts/score.py $phase controls
    Run-R scripts/official_fixture.R $phase
    Run-R scripts/model.R $phase controls
    Run-R scripts/independent.R $phase
    Run-Python scripts/evaluate.py $phase
}
function Write-StudyReport {
    Run-Python scripts/report.py
    Run-Python scripts/database.py
    Run-Python scripts/verify.py
}
Push-Location -LiteralPath $task
try {
    $env:LC_ALL="C"
    $env:OPENBLAS_NUM_THREADS="1"
    $env:OMP_NUM_THREADS="1"
    $env:R_DATATABLE_NUM_THREADS="1"
    switch ($Stage) {
        "Prepare" { Run-Python scripts/prepare.py plan; Get-StudyDesign primary }
        "Replay" {
            Run-Python scripts/prepare.py plan
            Run-StudyPhase primary
            $decision=Get-Content -Raw -Encoding utf8 -LiteralPath "checks/expansion_decision.json" | ConvertFrom-Json
            if ($decision.expand) { Run-StudyPhase extension }
            Write-StudyReport
        }
        "Refit" {
            $env:SG_FORCE_FIT="1"
            Run-R scripts/model.R primary real
            Run-Python scripts/replay.py primary
            Run-R scripts/model.R primary controls
            Run-R scripts/independent.R primary
            Run-Python scripts/evaluate.py primary
            $decision=Get-Content -Raw -Encoding utf8 -LiteralPath "checks/expansion_decision.json" | ConvertFrom-Json
            if ($decision.expand) {
                Run-R scripts/model.R extension real
                Run-Python scripts/replay.py extension
                Run-R scripts/model.R extension controls
                Run-R scripts/independent.R extension
                Run-Python scripts/evaluate.py extension
            }
            Write-StudyReport
        }
        "Report" { Write-StudyReport }
        "Verify" { Run-Python scripts/verify.py }
        "Query" { Run-Python scripts/database.py --readonly }
        "Trace" {
            if ($Donor) { Run-Python scripts/trace.py $Study $Set --donor $Donor }
            else { Run-Python scripts/trace.py $Study $Set }
        }
    }
} finally {
    $env:LC_ALL=$oldLC
    $env:OPENBLAS_NUM_THREADS=$oldBlas
    $env:OMP_NUM_THREADS=$oldOmp
    $env:R_DATATABLE_NUM_THREADS=$oldDataThreads
    $env:SG_FORCE_FIT=$oldForce
    Pop-Location
}
