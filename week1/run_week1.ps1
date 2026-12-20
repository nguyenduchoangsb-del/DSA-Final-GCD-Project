<#
.SYNOPSIS
    Compile and run all Week 1 advanced DSA C programs (gcc -O2 -Wall) on Windows PowerShell.
.DESCRIPTION
    Compiles lame_verify.c, bit_accounting.c, and extended_gcd.c with `gcc -O2 -Wall`,
    executes each program, and generates CSV reports inside the week1/ directory.
#>

$ErrorActionPreference = "Stop"

Push-Location $PSScriptRoot
try {
    Write-Host "============================================================" -ForegroundColor Cyan
    Write-Host " WEEK 1: COMPILING C PROGRAMS (gcc -O2 -Wall)" -ForegroundColor Cyan
    Write-Host "============================================================" -ForegroundColor Cyan

    $targets = @(
        @{ Name = "lame_verify";    Source = "lame_verify.c";    ExtraFlags = @("-lm") },
        @{ Name = "bit_accounting"; Source = "bit_accounting.c"; ExtraFlags = @() },
        @{ Name = "extended_gcd";   Source = "extended_gcd.c";   ExtraFlags = @() }
    )

    foreach ($t in $targets) {
        $exe = "$($t.Name).exe"
        $flags = @("-O2", "-Wall", "-o", $exe, $t.Source) + $t.ExtraFlags
        Write-Host "[BUILD] gcc $($flags -join ' ')" -ForegroundColor Yellow
        & gcc @flags
        if ($LASTEXITCODE -ne 0) {
            throw "Compilation failed for $($t.Source) (exit code $LASTEXITCODE)"
        }
    }

    Write-Host "`nAll 3 programs compiled successfully with zero errors!`n" -ForegroundColor Green

    foreach ($t in $targets) {
        $exe = ".\$($t.Name).exe"
        Write-Host "============================================================" -ForegroundColor Cyan
        Write-Host " RUNNING: $exe" -ForegroundColor Cyan
        Write-Host "============================================================" -ForegroundColor Cyan
        & $exe
        if ($LASTEXITCODE -ne 0) {
            throw "Execution failed for $exe (exit code $LASTEXITCODE)"
        }
        Write-Host ""
    }

    Write-Host "============================================================" -ForegroundColor Green
    Write-Host " WEEK 1 COMPLETE - GENERATED CSV FILES:" -ForegroundColor Green
    Write-Host "============================================================" -ForegroundColor Green
    Get-ChildItem -Filter "*.csv" | Select-Object Name, Length, LastWriteTime | Format-Table -AutoSize
}
finally {
    Pop-Location
}
