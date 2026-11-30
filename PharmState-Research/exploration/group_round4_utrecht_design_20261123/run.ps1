param([string]$Python, [int]$BatchSize = 64)
$ErrorActionPreference = 'Stop'
if (-not $Python) {
    $projectRoot = (Get-Item -LiteralPath $PSScriptRoot).Parent.Parent.Parent.FullName
    $Python = Join-Path $projectRoot 'NEW/runtime/cadrres/venv/Scripts/python.exe'
    if (-not (Test-Path -LiteralPath $Python)) { $Python = (Get-Command python).Source }
}
$env:PYTHONDONTWRITEBYTECODE = '1'
& $Python -B -X utf8 (Join-Path $PSScriptRoot 'scripts/simulate.py') --batch-size $BatchSize
if ($LASTEXITCODE -ne 0) { throw "Simulation failed ($LASTEXITCODE)." }
& $Python -B -X utf8 (Join-Path $PSScriptRoot 'scripts/verify.py')
if ($LASTEXITCODE -ne 0) { throw "Independent readback failed ($LASTEXITCODE)." }
& $Python -B -X utf8 (Join-Path $PSScriptRoot 'scripts/report.py')
if ($LASTEXITCODE -ne 0) { throw "Report generation failed ($LASTEXITCODE)." }
