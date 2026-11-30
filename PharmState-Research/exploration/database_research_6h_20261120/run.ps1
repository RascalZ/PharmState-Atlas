param(
    [ValidateSet('All','R3','R4Baseline','GSE214295','GSE296813','HCMI','Deliver','Queries','Verify')]
    [string]$Stage = 'All',
    [switch]$FetchGSE296813
)

$ErrorActionPreference = 'Stop'
$taskRoot = $PSScriptRoot
$projectRoot = (Resolve-Path -LiteralPath (Join-Path $taskRoot '../../..')).Path
$pythonExe = Join-Path $projectRoot 'NEW/runtime/cadrres/venv/Scripts/python.exe'
$rscriptExe = 'D:/Env/R-4.4.0/bin/Rscript.exe'

function Run-Python([string]$Script, [string[]]$Arguments = @()) {
    $target = Join-Path $taskRoot "scripts/$Script"
    & $pythonExe -B -X utf8 $target @Arguments
    if ($LASTEXITCODE -ne 0) { throw "$Script exited $LASTEXITCODE" }
}

function Run-R([string]$Script, [string[]]$Arguments = @()) {
    $target = Join-Path $taskRoot "scripts/$Script"
    & $rscriptExe --vanilla $target @Arguments
    if ($LASTEXITCODE -ne 0) { throw "$Script exited $LASTEXITCODE" }
}

function Publish-Table([string]$FileName) {
    $path = Join-Path $taskRoot "tables/$FileName.csv"
    Move-Item -LiteralPath "$path.part" -Destination $path -Force
}

Push-Location -LiteralPath $taskRoot
try {
    Run-Python 'freeze.py'
    if ($Stage -in 'All','R3') {
        Run-Python 'prepare_r3.py'
        Run-R 'r3.R'
        Publish-Table 'five_fu_units'
        Run-Python 'summarize_r3.py'
    }
    if ($Stage -in 'All','R4Baseline') {
        Run-Python 'prepare_colow.py' @('baseline')
        Run-R 'colow.R' @('baseline')
        Publish-Table 'colow_baseline'
        Publish-Table 'colow_version_pairs'
        Run-Python 'summarize_colow.py' @('baseline')
    }
    if ($Stage -in 'All','GSE214295') {
        Run-Python 'prepare_colow.py' @('gse214295')
        Run-R 'colow.R' @('gse214295')
        Publish-Table 'colow_gse214295'
        Publish-Table 'colow_gse214295_support'
    }
    if ($Stage -in 'All','GSE296813') {
        if ($FetchGSE296813) {
            Run-Python 'fetch_gse296813.py'
        }
        Run-Python 'prepare_gse296813.py'
        Run-R 'colow.R' @('gse296813')
        Publish-Table 'colow_gse296813'
        if (Test-Path -LiteralPath (Join-Path $taskRoot 'tables/colow_gse296813_support.csv.part')) {
            Publish-Table 'colow_gse296813_support'
        }
    }
    if ($Stage -in 'All','HCMI') {
        Run-Python 'hcmi_decompose.py'
    }
    if ($Stage -in 'All','Deliver') {
        Run-Python 'summarize_colow.py' @('all')
        Run-Python 'plot_results.py'
        Run-Python 'database.py' @('build')
    }
    if ($Stage -eq 'Queries') {
        Run-Python 'database.py' @('query', '--out', (Join-Path $taskRoot 'checks/readonly_replay'))
    }
    if ($Stage -in 'All','Deliver','Verify') {
        Run-Python 'verify_delivery.py'
    }
} finally {
    Pop-Location
}
