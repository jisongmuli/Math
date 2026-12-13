$ErrorActionPreference='Stop'
$docPath=Join-Path $PSScriptRoot '充分大阶连通图的燃烧数精确上界.docx'
$dest=Join-Path $PSScriptRoot 'tmp/word/word_render.pdf'
$app=New-Object -ComObject Word.Application
$app.Visible=$false
$app.DisplayAlerts=0
try {
    $doc=$app.Documents.Open($docPath,$false,$true,$false)
    $doc.Repaginate()
    $doc.ExportAsFixedFormat($dest,17)
    Write-Output ("Pages: "+$doc.ComputeStatistics(2)+"; equations: "+$doc.OMaths.Count)
} finally {
    if ($null -ne $doc) {$doc.Close(0); [void][Runtime.InteropServices.Marshal]::FinalReleaseComObject($doc)}
    $app.Quit()
    [void][Runtime.InteropServices.Marshal]::FinalReleaseComObject($app)
}
