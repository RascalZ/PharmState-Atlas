param([string]$Python = 'D:/Env/python3/python.exe', [string]$Rscript = 'D:/Env/R-4.4.0/bin/Rscript.exe')
$ErrorActionPreference = 'Stop'
$priorLc = $env:LC_ALL
Push-Location -LiteralPath $PSScriptRoot
try {
    $env:LC_ALL = 'en_US.UTF-8'
    foreach ($scriptName in @('freeze.py','blind_scores.py')) {
        & $Python -B -X utf8 (Join-Path 'scripts' $scriptName)
        if ($LASTEXITCODE -ne 0) { throw "$scriptName failed" }
    }
    & $Rscript --vanilla 'scripts/verify_scores.R' '.'
    if ($LASTEXITCODE -ne 0) { throw 'Independent blind scoring failed' }
    & $Python -B -X utf8 'scripts/endpoint.py'
    if ($LASTEXITCODE -ne 0) { throw 'Endpoint-only audit failed' }
    & $Python -B -X utf8 'scripts/validation.py' --synthetic-check
    if ($LASTEXITCODE -ne 0) { throw 'Synthetic reference failed' }
    & $Python -B -X utf8 'scripts/validation.py'
    if ($LASTEXITCODE -ne 0) { throw 'Scoped validation failed' }
    $scope = Get-Content -Raw -Encoding utf8 -LiteralPath 'audit/scientific_scope.json' | ConvertFrom-Json
    if ($scope.decision -eq 'APPROVED_UTRECHT_EXPLORATORY' -and $scope.decision_source) {
        & $Rscript --vanilla 'scripts/verify_models.R' '.'
        if ($LASTEXITCODE -ne 0) { throw 'Independent validation failed' }
    }
    foreach ($scriptName in @('acceptance.py','figures.py','report.py')) {
        & $Python -B -X utf8 (Join-Path 'scripts' $scriptName)
        if ($LASTEXITCODE -ne 0) { throw "$scriptName failed" }
    }
} finally {
    $env:LC_ALL = $priorLc
    Pop-Location
}
