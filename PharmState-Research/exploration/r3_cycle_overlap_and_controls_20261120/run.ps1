param(
    [ValidateSet("All","Models","Background","Deliver","Verify")]
    [string]$Stage = "All"
)

$ErrorActionPreference = "Stop"
$task = $PSScriptRoot
$project = (Resolve-Path -LiteralPath (Join-Path $task "../../..")).Path
$py = Join-Path $project "NEW/runtime/cadrres/venv/Scripts/python.exe"
$rscript = "D:/Env/R-4.4.0/bin/Rscript.exe"

function Invoke-TaskPython {
    param([string]$Script, [string[]]$Arguments)
    & $py -B -X utf8 (Join-Path $task "scripts/$Script") @Arguments
    if ($LASTEXITCODE -ne 0) { throw "$Script exited $LASTEXITCODE" }
}

Push-Location -LiteralPath $task
try {
    Invoke-TaskPython "freeze.py"
    if ($Stage -in @("All","Models")) {
        Invoke-TaskPython "verify_source_labels.py"
        & $rscript --vanilla "scripts/pair_cycle.R" "replay"
        if ($LASTEXITCODE -ne 0) { throw "312 replay exited $LASTEXITCODE" }
        & $rscript --vanilla "scripts/pair_cycle.R" "pair"
        if ($LASTEXITCODE -ne 0) { throw "164 fit or pairing exited $LASTEXITCODE" }
        Invoke-TaskPython "summarize_pairs.py"
    }
    if ($Stage -in @("All","Background")) {
        Invoke-TaskPython "match_controls.py"
        Invoke-TaskPython "evaluate_controls.py"
    }
    if ($Stage -in @("All","Deliver")) {
        Invoke-TaskPython "plot_comparison.py"
        Invoke-TaskPython "build_database.py" @("build")
        Invoke-TaskPython "write_manuscript.py"
    }
    if ($Stage -eq "Verify") {
        Invoke-TaskPython "build_database.py" @("query")
    }
    if ($Stage -in @("All","Verify")) {
        Invoke-TaskPython "verify_delivery.py"
    }
}
finally {
    Pop-Location
}
