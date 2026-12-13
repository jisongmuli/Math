$ErrorActionPreference='Stop'
$source=Join-Path $PSScriptRoot '../../Dot-Business/2026-12-12_六席独立研究/05_compute'
$work=Join-Path $PSScriptRoot 'checker'
New-Item -ItemType Directory -Path $work -Force | Out-Null
Push-Location -LiteralPath $source
try {
    Get-FileHash -Algorithm SHA256 -LiteralPath (@('Check.java','有限闭包_100阶.md') + @(2..10 | ForEach-Object { "proof$_.bin" })) | ForEach-Object { $_.Hash+'  '+[IO.Path]::GetFileName($_.Path) } | Set-Content -LiteralPath (Join-Path $PSScriptRoot '证书输入指纹.txt') -Encoding utf8
    javac -proc:none -encoding UTF-8 -d $work Check.java
    if ($LASTEXITCODE -ne 0) {throw 'javac failed'}
    java -Xmx384m -cp $work Check 10 | Tee-Object -FilePath (Join-Path $PSScriptRoot '证书复算.log')
    if ($LASTEXITCODE -ne 0) {throw 'certificate rejected'}
} finally { Pop-Location }
