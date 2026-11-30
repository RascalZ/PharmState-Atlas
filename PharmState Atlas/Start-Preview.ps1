[CmdletBinding()]
param([switch]$Restart)
$ErrorActionPreference = 'Stop'
$previewUrl = 'http://127.0.0.1:4177'
$instanceScript = Join-Path $PSScriptRoot 'database\instance.py'
$serverDir = Join-Path $PSScriptRoot 'server'
$build = Join-Path $PSScriptRoot 'web\dist\index.html'
if (-not (Test-Path -LiteralPath $build -PathType Leaf)) { throw 'Build the web application first (npm run build in web).' }
& (Get-Command python.exe).Source -B $instanceScript start
if ($LASTEXITCODE -ne 0) { throw 'The independent MySQL instance is unavailable.' }

function Test-AtlasPreview {
    try {
        $health = Invoke-RestMethod -Uri "$previewUrl/api/health" -TimeoutSec 2 -ErrorAction Stop
        return ($health.service -eq 'lumen-atlas' -and $health.ready -eq $true)
    } catch { return $false }
}
$runtimeDir = Join-Path $env:LOCALAPPDATA 'LumenAtlas\preview'
if (Test-AtlasPreview) {
    if (-not $Restart) { Write-Output $previewUrl; return }
    $record = Join-Path $runtimeDir 'server.pid'
    $active = Get-NetTCPConnection -LocalAddress '127.0.0.1' -LocalPort 4177 -State Listen
    if (-not (Test-Path -LiteralPath $record) -or
        [string]$active.OwningProcess -ne [IO.File]::ReadAllText($record).Trim()) {
        throw 'Cannot verify ownership of the running Lumen Atlas preview.'
    }
    $previous = Get-Process -Id $active.OwningProcess
    if ($previous.ProcessName -ne 'node') { throw 'Unexpected preview process.' }
    $previous.Kill()
    if (-not $previous.WaitForExit(5000)) { throw 'The preview could not be restarted.' }
}
$listener = Get-NetTCPConnection -LocalPort 4177 -State Listen -ErrorAction SilentlyContinue
if ($listener) { throw 'Port 4177 is already in use. Check the current listener and the local preview logs.' }
[IO.Directory]::CreateDirectory($runtimeDir) | Out-Null
$stamp = Get-Date -Format 'yyyyMMdd-HHmmss-fff'
$outLog = Join-Path $runtimeDir "$stamp-out.log"
$errLog = Join-Path $runtimeDir "$stamp-err.log"
$process = Start-Process -FilePath (Get-Command node.exe).Source -ArgumentList 'server.mjs' -WorkingDirectory $serverDir -WindowStyle Hidden -RedirectStandardOutput $outLog -RedirectStandardError $errLog -PassThru
foreach ($attempt in 1..30) {
    if ($process.HasExited) { throw "Preview exited. Check $errLog" }
    if (Test-AtlasPreview) {
        [IO.File]::WriteAllText((Join-Path $runtimeDir 'server.pid'), [string]$process.Id)
        Write-Output $previewUrl
        return
    }
    Start-Sleep -Milliseconds 300
}
throw "Preview did not become ready. Check $errLog"

