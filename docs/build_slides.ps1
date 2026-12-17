<#
.SYNOPSIS
    Tu dong bien dich docs/slide.tex ra docs/slide.pdf bang XeLaTeX (hoac LuaLaTeX / TinyTeX portable).
.EXAMPLE
    .\docs\build_slides.ps1
    .\docs\build_slides.ps1 -Watch
#>
param(
    [switch]$Watch
)

$ErrorActionPreference = 'Stop'
$DocsDir = $PSScriptRoot
$RepoRoot = Split-Path -Parent $DocsDir
$SlidesDir = Join-Path $RepoRoot 'slides'
if (Test-Path (Join-Path $SlidesDir 'slide.tex')) {
    $OutDir = $SlidesDir
} else {
    $OutDir = $DocsDir
}
$TexFile = Join-Path $OutDir 'slide.tex'
$TinyTexBase = Join-Path $env:LOCALAPPDATA 'TinyTeX'
$TinyTexUrl = 'https://github.com/rstudio/tinytex-releases/releases/download/v2026.12.04/TinyTeX-v2026.12.04.zip'

function Find-TinyTexBin {
    foreach ($sub in @('TinyTeX\bin\windows\xelatex.exe', 'bin\windows\xelatex.exe')) {
        $p = Join-Path $TinyTexBase $sub
        if (Test-Path $p) { return $p }
    }
    return $null
}

function Resolve-TeXEngine {
    foreach ($cmd in @('xelatex', 'lualatex')) {
        $found = Get-Command $cmd -ErrorAction SilentlyContinue
        if ($found) { return @{ Name = $cmd; Path = $found.Source } }
    }
    $localXe = Find-TinyTexBin
    if ($localXe) { return @{ Name = 'xelatex'; Path = $localXe } }

    Write-Host 'Chua co XeLaTeX tren may. Dang tai TinyTeX portable (~247 MB)...' -ForegroundColor Cyan
    New-Item -ItemType Directory -Force -Path $TinyTexBase | Out-Null
    $zip = Join-Path $env:TEMP 'tinytex-full.zip'
    $prevPref = $ProgressPreference
    $ProgressPreference = 'SilentlyContinue'
    Invoke-WebRequest -Uri $TinyTexUrl -OutFile $zip
    $ProgressPreference = $prevPref
    if (Get-Command tar.exe -ErrorAction SilentlyContinue) {
        & tar.exe -xf $zip -C $TinyTexBase
    } else {
        Expand-Archive -Path $zip -DestinationPath $TinyTexBase -Force
    }
    Remove-Item $zip -Force

    $localXe = Find-TinyTexBin
    if (-not $localXe) { throw "Khong tim thay xelatex.exe trong $TinyTexBase" }
    return @{ Name = 'xelatex'; Path = $localXe }
}

function Invoke-Build {
    param($Engine)
    Push-Location $RepoRoot
    try {
        $sw = [Diagnostics.Stopwatch]::StartNew()
        for ($pass = 1; $pass -le 2; $pass++) {
            $out = & $Engine.Path -interaction=nonstopmode -halt-on-error "-output-directory=$OutDir" $TexFile 2>&1
            if ($LASTEXITCODE -ne 0) {
                $sw.Stop()
                Write-Host "[LOI] Bien dich that bai o luot $pass (exit $LASTEXITCODE):" -ForegroundColor Red
                $out | Select-Object -Last 25 | ForEach-Object { Write-Host $_ }
                return
            }
        }
        $sw.Stop()
        foreach ($ext in @('aux', 'nav', 'out', 'snm', 'toc', 'vrb')) {
            Remove-Item (Join-Path $OutDir "slide.$ext") -ErrorAction SilentlyContinue
        }
        $pdf = Join-Path $OutDir 'slide.pdf'
        Write-Host ("[OK] Bien dich xong trong {0:n1}s -> {1}" -f $sw.Elapsed.TotalSeconds, $pdf) -ForegroundColor Green
    } finally {
        Pop-Location
    }
}

$engine = Resolve-TeXEngine
Write-Host ("Su dung engine: {0} ({1})" -f $engine.Name, $engine.Path) -ForegroundColor Gray
Invoke-Build -Engine $engine

if ($Watch) {
    Write-Host "Dang theo doi thay doi o $TexFile (Nhan Ctrl+C de dung)..." -ForegroundColor Yellow
    $lastWrite = (Get-Item $TexFile).LastWriteTimeUtc
    while ($true) {
        Start-Sleep -Milliseconds 800
        $currentWrite = (Get-Item $TexFile).LastWriteTimeUtc
        if ($currentWrite -ne $lastWrite) {
            $lastWrite = $currentWrite
            Invoke-Build -Engine $engine
        }
    }
}
