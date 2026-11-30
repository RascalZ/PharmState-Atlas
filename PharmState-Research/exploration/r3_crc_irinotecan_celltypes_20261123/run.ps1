[CmdletBinding()]
param(
    [ValidateSet("Prepare","Refit","Report","Replay","Verify","Query")]
    [string]$Stage = "Verify",
    [string]$PointId = "P006_normal_ucell_signed"
)
$ErrorActionPreference = "Stop"
$task = $PSScriptRoot
$project = (Resolve-Path -LiteralPath (Join-Path $task "../../..")).Path
$python = (Resolve-Path -LiteralPath (Join-Path $project "NEW/runtime/cadrres/venv/Scripts/python.exe")).Path
$rscript = "D:/Env/R-4.4.0/bin/Rscript.exe"
$previousMpl = $env:MPLCONFIGDIR
$previousBlas = $env:OPENBLAS_NUM_THREADS

function Invoke-StudyPython {
    & $python -B -X utf8 @args
    if ($LASTEXITCODE -ne 0) { throw "Python step $($args[0]) exited $LASTEXITCODE" }
}

function Invoke-StudyR {
    & $rscript --vanilla @args
    if ($LASTEXITCODE -ne 0) { throw "R step $($args[0]) exited $LASTEXITCODE" }
}

function Set-StudyDenominators {
    if (Test-Path -LiteralPath "checks/type_support_freeze.json") {
        Invoke-StudyPython scripts/seal_types.py --verify
        return
    }
    Invoke-StudyPython scripts/freeze.py
    Invoke-StudyR scripts/replay.R
    Invoke-StudyPython scripts/native.py
    Invoke-StudyPython scripts/author_audit.py
    Invoke-StudyPython scripts/fetch_reference.py microwell
    Invoke-StudyPython scripts/fetch_reference.py injury
    Invoke-StudyR scripts/read_r_object.R inspect "GSM9367085_sunbio_3_donor_3_atlas.Robj.gz"
    Invoke-StudyR scripts/read_r_object.R inspect "GSE313368_Injury_Merge_Small.Robj.gz"
    Invoke-StudyPython scripts/freeze_reference.py
    Invoke-StudyR scripts/read_r_object.R panel "GSM9367085_sunbio_3_donor_3_atlas.Robj.gz"
    Invoke-StudyPython scripts/classify.py
    Invoke-StudyR scripts/count_types.R
    Invoke-StudyPython scripts/seal_types.py
}

function Invoke-StudyRefit {
    Invoke-StudyPython scripts/seal_types.py --verify
    Invoke-StudyR scripts/fit_types.R
    Invoke-StudyPython scripts/independent_raw_check.py
    Invoke-StudyR scripts/independent_lm.R
}

function Write-StudyReport {
    Invoke-StudyPython scripts/summarize.py
    Invoke-StudyPython scripts/plot_donors.py
    Invoke-StudyPython scripts/reference_sources.py
    Invoke-StudyPython scripts/build_db.py
    Invoke-StudyPython scripts/write_manuscript.py
    Invoke-StudyR scripts/runtime_receipt.R
}

Push-Location -LiteralPath $task
try {
    $env:OPENBLAS_NUM_THREADS = "1"
    $env:MPLCONFIGDIR = Join-Path $task "checks/matplotlib"
    switch ($Stage) {
        "Prepare" { Set-StudyDenominators }
        "Refit" { Invoke-StudyRefit }
        "Report" { Write-StudyReport }
        "Replay" {
            Set-StudyDenominators
            Invoke-StudyRefit
            Write-StudyReport
            Invoke-StudyPython scripts/verify_delivery.py
        }
        "Verify" { Invoke-StudyPython scripts/verify_delivery.py }
        "Query" { Invoke-StudyPython scripts/query_point.py $PointId }
    }
} finally {
    $env:OPENBLAS_NUM_THREADS = $previousBlas
    $env:MPLCONFIGDIR = $previousMpl
    Pop-Location
}
