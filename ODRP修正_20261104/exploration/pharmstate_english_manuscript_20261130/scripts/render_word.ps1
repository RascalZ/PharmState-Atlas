param()
$ErrorActionPreference = 'Stop'
$task = Split-Path $PSScriptRoot -Parent
$draft = Join-Path $task 'audit/utrecht_revised.docx'
$pdf = [IO.Path]::ChangeExtension($draft,'pdf')
$app = New-Object -ComObject Word.Application
try {
    $app.Visible=$false
    $app.DisplayAlerts=0
    $doc=$app.Documents.Open($draft,$false,$true)
    try {
        $doc.Repaginate()
        $doc.ExportAsFixedFormat($pdf,17,$false,0,0,1,1,0,$true,$true,2,$true,$true,$false)
        Write-Output ("Rendered pages: " + $doc.ComputeStatistics(2))
    } finally {$doc.Close(0)}
} finally {$app.Quit()}
