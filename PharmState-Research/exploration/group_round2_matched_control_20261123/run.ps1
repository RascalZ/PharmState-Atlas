[CmdletBinding()]
param([ValidateSet('Freeze','First','Second','Report','Verify')][string]$Stage = 'Verify')

$ErrorActionPreference = 'Stop'
$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../../..')).Path
$python = Join-Path $projectRoot 'NEW/runtime/cadrres/venv/Scripts/python.exe'
$script = if ($Stage -eq 'Report') { 'scripts/review.py' } else { 'scripts/blind_bank.py' }
& $python -B -X utf8 (Join-Path $PSScriptRoot $script) $Stage.ToLowerInvariant()
if ($LASTEXITCODE -ne 0) { throw "Blind matching stage $Stage failed with code $LASTEXITCODE" }
