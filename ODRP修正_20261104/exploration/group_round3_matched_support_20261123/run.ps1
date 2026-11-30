[CmdletBinding()]
param([ValidateSet('Reserve','Prepare','Score','Official','Compare','Support','Verify','Report','Replay')][string]$Stage='Verify')

$ErrorActionPreference='Stop'
$projectRoot=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../../..')).Path
$studyPython=Join-Path $projectRoot 'NEW/runtime/cadrres/venv/Scripts/python.exe'
$studyR='D:/Env/R-4.4.0/bin/Rscript.exe'
$previousLocale=$env:LC_ALL
$previousOmp=$env:OMP_NUM_THREADS
$previousBlas=$env:OPENBLAS_NUM_THREADS
function Run-Stage([string]$name) {
    switch ($name) {
        'Reserve' { & $studyPython -B -X utf8 'scripts/freeze_selection.py' }
        'Prepare' { & $studyPython -B -X utf8 'scripts/score_preflight.py' 'prepare' }
        'Score' { & $studyPython -B -X utf8 'scripts/score_preflight.py' 'score' }
        'Official' { & $studyR --vanilla 'scripts/official.R' }
        'Compare' { & $studyPython -B -X utf8 'scripts/verify_support.py' 'compare' }
        'Support' { & $studyR --vanilla 'scripts/depth_support.R' }
        'Verify' { & $studyPython -B -X utf8 'scripts/verify_support.py' 'verify' }
        'Report' { & $studyPython -B -X utf8 'scripts/write_brief.py' }
    }
    if ($LASTEXITCODE -ne 0) { throw "Stage $name exited $LASTEXITCODE" }
}
Push-Location -LiteralPath $PSScriptRoot
try {
    $env:LC_ALL='C'
    $env:OMP_NUM_THREADS='1'
    $env:OPENBLAS_NUM_THREADS='1'
    if ($Stage -eq 'Replay') {
        foreach ($name in @('Reserve','Prepare','Score','Official','Compare','Support','Verify','Report')) { Run-Stage $name }
    } else { Run-Stage $Stage }
} finally {
    $env:LC_ALL=$previousLocale
    $env:OMP_NUM_THREADS=$previousOmp
    $env:OPENBLAS_NUM_THREADS=$previousBlas
    Pop-Location
}
