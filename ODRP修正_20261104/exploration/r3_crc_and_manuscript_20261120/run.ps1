param(
    [ValidateSet("All","Fetch","Qualify","Score","Fit","Deliver","Verify")]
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
    if ($Stage -in @("All","Fetch")) {
        Invoke-TaskPython "fetch_public.py" @("metadata")
        Invoke-TaskPython "fetch_public.py" @("matrices")
    }
    if ($Stage -in @("All","Qualify")) {
        Invoke-TaskPython "qualify_crc.py"
    }
    if ($Stage -in @("All","Score")) {
        Invoke-TaskPython "score_crc.py"
    }
    if ($Stage -in @("All","Fit")) {
        & $rscript --vanilla "scripts/evaluate_crc.R"
        if ($LASTEXITCODE -ne 0) { throw "evaluate_crc.R exited $LASTEXITCODE" }
        Move-Item -LiteralPath (Join-Path $task "tables/crc_unit_effects.csv.part") -Destination (Join-Path $task "tables/crc_unit_effects.csv") -Force
    }
    if ($Stage -in @("All","Deliver")) {
        Invoke-TaskPython "compare_r3.py"
        Invoke-TaskPython "studies_and_figures.py"
        Invoke-TaskPython "query_database.py" @("build")
        Invoke-TaskPython "write_results.py"
    }
    if ($Stage -eq "Verify") {
        Invoke-TaskPython "query_database.py" @("query")
    }
    if ($Stage -in @("All","Verify")) {
        Invoke-TaskPython "verify_delivery.py"
    }
}
finally {
    Pop-Location
}
