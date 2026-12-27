param(
    [string]$Repo = "$PSScriptRoot/..",
    [ValidateSet("cached","full")][string]$Mode = "cached",
    [string]$Output = "run-$(Get-Date -Format yyyyMMdd-HHmmss)",
    [string]$Rscript = "C:/Program Files/R/R-4.5.2/bin/Rscript.exe",
    [string]$Compiler = $env:CXX,
    [string]$Pilot = "",
    [string]$Library = "",
    [switch]$Verify
)
$ErrorActionPreference = "Stop"
$Repo = (Resolve-Path -LiteralPath $Repo).Path
$Output = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($Output)
if (Test-Path -LiteralPath $Output) { throw "Choose a new output folder." }
if ($Pilot) { $Pilot = (Resolve-Path -LiteralPath $Pilot).Path }
$lib = Join-Path $Repo "renv/library/windows/R-4.5/x86_64-w64-mingw32"
if ($Library) { $lib = (Resolve-Path -LiteralPath $Library).Path }
$before = @($env:R_LIBS_USER,$env:CXX,$env:LC_ALL)
function Invoke-TandemScript {
    param([string]$ScriptName,[string[]]$Parameters)
    & $Rscript --vanilla $ScriptName @Parameters
    if ($LASTEXITCODE -ne 0) { throw "Failed in $ScriptName" }
}
Push-Location $PSScriptRoot
try {
    if (Test-Path -LiteralPath $lib) { $env:R_LIBS_USER = $lib }
    $env:LC_ALL = "C"
    if (!$Compiler) {
        foreach ($version in "45","44") {
            $candidate = "C:/rtools$version/x86_64-w64-mingw32.static.posix/bin/g++.exe"
            if (Test-Path -LiteralPath $candidate) { $Compiler = $candidate; break }
        }
    }
    if ($Compiler) { $env:CXX = $Compiler }
    $cache = Join-Path $PSScriptRoot "full/grid.rds"
    if ($Mode -eq "full") {
        Invoke-TandemScript "test.R" @()
        Invoke-TandemScript "build.R" @($Repo,"$Output/cache")
        $cache = "$Output/cache/grid.rds"
    }
    $tables = "$Output/tables"
    Invoke-TandemScript "run.R" @($Repo,$tables,$cache)
    Invoke-TandemScript "statistics.R" @($tables)
    if ($Pilot) { Invoke-TandemScript "pilot.R" @($tables,$Pilot,$Repo) }
    if ($Mode -eq "full") {
        Invoke-TandemScript "format_trajectory.R" @($Repo,$tables)
        Invoke-TandemScript "corrections.R" @($Repo,$tables)
        Invoke-TandemScript "posture.R" @($Repo,$tables)
    }
    Get-ChildItem -LiteralPath $tables -File | Get-FileHash -Algorithm SHA256 | Select-Object @{Name="File";Expression={Split-Path $_.Path -Leaf}},Hash | Export-Csv -Path "$Output/checksums.csv"
    if ($Verify) {
        $expected = @{}
        foreach ($line in Get-Content -LiteralPath "$PSScriptRoot/SHA256SUMS.txt") {
            if ($line -notmatch '^([a-f0-9]{64})  verified/(.+\.csv)$') { continue }
            $name = $Matches[2]
            if (!$Pilot -and $name -eq "pilot_match.csv") { continue }
            if ($Mode -eq "cached" -and $name -in @("interpolation.csv","landmark_means.csv","landmarks.csv","matched_10hz.csv","provenance.csv","rate_medians.csv","rates.csv","roles.csv","roles_by_5min.csv","source_lengths.csv","straight_spacing.csv")) { continue }
            $expected[$name] = $Matches[1]
        }
        $actual = @(Import-Csv -LiteralPath "$Output/checksums.csv" | Where-Object File -like "*.csv")
        if (!$expected.Count -or $expected.Count -ne $actual.Count) { throw "Unexpected number of CSV files." }
        foreach ($row in $actual) {
            if ($expected[$row.File] -ne $row.Hash) { throw "CSV mismatch: $($row.File)" }
        }
        Write-Output "Verified $($actual.Count) CSV files."
    }
    Write-Output "Completed $tables"
} finally {
    $env:R_LIBS_USER,$env:CXX,$env:LC_ALL = $before
    Pop-Location
}

