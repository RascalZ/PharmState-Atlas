[CmdletBinding()]
param(
    [ValidateSet("Preflight","Environment","Atlas","Genome","NormalFetch","FragmentFetch","B","Count","A","Report","Replay","ReplayP001","All")]
    [string]$Stage = "Report",
    [ValidatePattern("^P00[1-9]$")][string[]]$Donor = @(),
    [ValidateRange(1,7)][int]$DownloadWorkers = 3,
    [switch]$ReuseWholePrefix
)
$ErrorActionPreference = "Stop"
$task = $PSScriptRoot
$project = (Resolve-Path -LiteralPath (Join-Path $task "../../..")).Path
$python = (Resolve-Path -LiteralPath (Join-Path $project "NEW/runtime/cadrres/venv/Scripts/python.exe")).Path
$rscript = "D:/Env/R-4.4.0/bin/Rscript.exe"
$filters = foreach ($id in $Donor) { "--donor"; $id }
$resume = @()
if ($ReuseWholePrefix) { $resume += "--resume-whole-prefix" }

function Invoke-LocalPython {
    & $python -B -X utf8 @args
    if ($LASTEXITCODE -ne 0) { throw "Python step failed: $($args[0]) (exit $LASTEXITCODE)" }
}

function Invoke-LocalR {
    & $rscript --vanilla @args
    if ($LASTEXITCODE -ne 0) { throw "R step failed: $($args[0]) (exit $LASTEXITCODE)" }
}

function Get-TaskAtlas {
    if (-not (Test-Path -LiteralPath "checks/peak_atlas.json")) {
        Invoke-LocalPython scripts/fetch.py refs --workers $DownloadWorkers --skip-genome
        Invoke-LocalPython scripts/prepare_atac.py atlas
    }
}

function Get-TaskEnvironment {
    if (-not (Test-Path -LiteralPath "runtime/r_lib/TFMPvalue/DESCRIPTION")) {
        Invoke-LocalR scripts/install_bioc.R archive
        & "$task/scripts/build_windows.ps1" -Stage TFMPvalue
    }
    if (-not (Test-Path -LiteralPath "checks/R_atac_runtime.json")) {
        Invoke-LocalR scripts/install_bioc.R
    }
    if (-not (Test-Path -LiteralPath "runtime/count_fragments.exe")) {
        & "$task/scripts/build_windows.ps1" -Stage Counter
    }
    Invoke-LocalPython scripts/count_atac.py fixture
}

function Invoke-B {
    if ($Donor.Count) {
        Invoke-LocalPython scripts/normal_rna.py all @filters
        Invoke-LocalPython scripts/normal_rna.py report
    } else {
        Invoke-LocalPython scripts/normal_rna.py all
    }
    Invoke-LocalR scripts/normal_m1.R
}

function Invoke-ACount {
    Get-TaskAtlas
    Invoke-LocalPython scripts/count_atac.py count @filters
    Invoke-LocalPython scripts/count_atac.py report
    Invoke-LocalPython scripts/atac_manage.py assign
}

function Invoke-ATest {
    Invoke-ACount
    $genome = "inputs/public/hg38.2bit"
    if ((Test-Path -LiteralPath $genome) -and (Test-Path -LiteralPath "checks/downloads/hg38.2bit.json")) {
        Invoke-LocalPython scripts/atac_manage.py scan
    }
    Invoke-LocalPython scripts/atac_manage.py score
    Invoke-LocalR scripts/joint_A.R
}

function Write-Report {
    Invoke-LocalPython scripts/atac_diagnostics.py
    Invoke-LocalPython scripts/summarize.py
    Invoke-LocalPython scripts/plot_donors.py
    Invoke-LocalPython scripts/build_db.py build
    Invoke-LocalPython scripts/write_manuscript.py
    Invoke-LocalPython scripts/verify_delivery.py replay
}

Push-Location -LiteralPath $task
try {
    Invoke-LocalPython scripts/freeze.py
    switch ($Stage) {
        "Preflight" { Invoke-LocalPython scripts/identify.py }
        "Environment" { Get-TaskEnvironment }
        "Atlas" { Get-TaskAtlas }
        "Genome" {
            Invoke-LocalPython scripts/fetch.py refs --workers $DownloadWorkers --skip-genome
            Invoke-LocalPython scripts/fetch_ranges.py genome --workers $DownloadWorkers
        }
        "NormalFetch" { Invoke-LocalPython scripts/fetch_ranges.py normal --workers $DownloadWorkers @filters @resume }
        "FragmentFetch" { Invoke-LocalPython scripts/fetch_ranges.py fragments --workers $DownloadWorkers @filters @resume }
        "B" { Invoke-B }
        "Count" { Invoke-ACount }
        "A" { Invoke-ATest }
        "Report" { Write-Report }
        "Replay" { Invoke-LocalPython scripts/verify_delivery.py replay }
        "ReplayP001" { Invoke-LocalPython scripts/replay_P001_inputs.py }
        "All" {
            if ($Donor.Count) { throw "All uses the nine frozen donors. Use -Donor with an individual stage." }
            Invoke-LocalPython scripts/identify.py
            Invoke-LocalPython scripts/fetch.py refs --workers $DownloadWorkers --skip-genome
            Invoke-LocalPython scripts/fetch_ranges.py normal --workers $DownloadWorkers
            Invoke-B
            Get-TaskEnvironment
            Get-TaskAtlas
            Invoke-LocalPython scripts/fetch_ranges.py genome --workers $DownloadWorkers
            Invoke-LocalPython scripts/fetch_ranges.py fragments --workers $DownloadWorkers
            Invoke-ATest
            if ((Test-Path -LiteralPath "inputs/atac/P001/motif_provenance.json") -and
                (Test-Path -LiteralPath "checks/P001_normal_M1_independent.csv")) {
                Invoke-LocalPython scripts/replay_P001_inputs.py
            }
            Write-Report
        }
    }
} finally {
    Pop-Location
}
