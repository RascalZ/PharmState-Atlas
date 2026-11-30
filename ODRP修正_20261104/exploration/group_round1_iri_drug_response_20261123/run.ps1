param(
    [string]$Python,
    [string]$Rscript = 'D:/Env/R-4.4.0/bin/Rscript.exe',
    [switch]$FetchMissing
)
$ErrorActionPreference = 'Stop'
$taskDir = $PSScriptRoot
if (-not $Python) {
    $bundle = Get-ChildItem -Path 'C:\Program Files\WindowsApps\OpenAI.CodexPrimaryRuntime*\dependencies\python\python.exe' -ErrorAction SilentlyContinue | Sort-Object LastWriteTime -Descending | Select-Object -First 1
    if ($bundle) { $Python = $bundle.FullName } else { $Python = (Get-Command python).Source }
}
$env:PDO_RSCRIPT = $Rscript
$env:PYTHONDONTWRITEBYTECODE = '1'
function Invoke-Stage {
    param([string]$Name, [string[]]$Options)
    & $Python -X utf8 (Join-Path $taskDir ('scripts/' + $Name)) @Options
    if ($LASTEXITCODE -ne 0) { throw "Stage failed ($LASTEXITCODE): $Name" }
}
Push-Location -LiteralPath $taskDir
try {
    if ($FetchMissing) {
        Invoke-Stage 'collect.py'
        Invoke-Stage 'assets.py'
        Invoke-Stage 'other_sources.py'
        Invoke-Stage 'geo_matrix.py'
        Invoke-Stage 'geo_platform.py'
        Invoke-Stage 'chip_annotation.py'
        Invoke-Stage 'extra_lookup.py'
        Invoke-Stage 'clinical_sources.py' @('--acquire')
        Invoke-Stage 'chemistry.py'
    }
    Invoke-Stage 'inspect_primary.py'
    Invoke-Stage 'inspect_alternatives.py'
    Invoke-Stage 'clinical_sources.py'
    Invoke-Stage 'evidence_checks.py'
    Invoke-Stage 'catalog.py'
    Invoke-Stage 'publish.py'
}
finally { Pop-Location }

