<#
.SYNOPSIS
  Build Texture2Par with gfortran (MSYS2 UCRT64) and optionally run the test suite.

.EXAMPLE
  .\build_gfortran\build.ps1                 # release -> bin\Texture2Par_gfortran.exe
  .\build_gfortran\build.ps1 -Config debug   # bounds/FP checks -> bin\Texture2Par_gfortran_debug.exe
  .\build_gfortran\build.ps1 -Rebuild -Test  # clean build, then pytest against it
#>
param(
    [ValidateSet('release', 'debug')] [string] $Config = 'release',
    [switch] $Rebuild,
    [switch] $Test,
    [string] $Msys2Root = $(if ($env:MSYS2_ROOT) { $env:MSYS2_ROOT } else { 'C:\msys64' })
)
$ErrorActionPreference = 'Stop'

$gfortran = Join-Path $Msys2Root 'ucrt64\bin\gfortran.exe'
if (-not (Test-Path $gfortran)) {
    throw "gfortran not found at $gfortran. Install MSYS2 and run in its shell: pacman -S mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-libgomp make"
}
$repo = Split-Path $PSScriptRoot -Parent
$target = if ($Rebuild) { 'rebuild' } else { 'all' }
$exeName = if ($Config -eq 'debug') { 'Texture2Par_gfortran_debug.exe' } else { 'Texture2Par_gfortran.exe' }
$exe = Join-Path $repo "bin\$exeName"

# MSYS2's usr\bin has its own cmd, find, sort, etc. that shadow the Windows ones, so put it
# on PATH only while make runs, and restore the caller's PATH afterward.
$callerPath = $env:PATH
$env:PATH = "$(Join-Path $Msys2Root 'ucrt64\bin');$(Join-Path $Msys2Root 'usr\bin');$env:PATH"
Push-Location $PSScriptRoot
try {
    & make -f makefile "CFG=$Config" $target
    if ($LASTEXITCODE -ne 0) { throw "make failed with exit code $LASTEXITCODE" }
} finally {
    Pop-Location
    $env:PATH = $callerPath
}
Write-Host "Built $exe"

if ($Test) {
    $python = Join-Path $repo '.venv-tests\Scripts\python.exe'
    if (-not (Test-Path $python)) { $python = 'python' }
    $callerExe = $env:T2P_EXE
    $env:T2P_EXE = $exe
    Push-Location $repo
    try {
        & $python -m pytest tests -p no:cacheprovider
        $testExit = $LASTEXITCODE
    } finally {
        Pop-Location
        $env:T2P_EXE = $callerExe
    }
    exit $testExit
}
