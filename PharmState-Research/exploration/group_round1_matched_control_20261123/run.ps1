[CmdletBinding()]
param([ValidateSet('Freeze','Diagnose','Verify')][string]$Stage = 'Verify')

$ErrorActionPreference = 'Stop'
$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../../..')).Path
$studyPython = Join-Path $projectRoot 'NEW/runtime/cadrres/venv/Scripts/python.exe'
$diagnosticScript = Join-Path $PSScriptRoot 'scripts/diagnose.py'
& $studyPython -B -X utf8 $diagnosticScript $Stage.ToLowerInvariant()
if ($LASTEXITCODE -ne 0) { throw "Matched bank diagnostic exited $LASTEXITCODE" }
