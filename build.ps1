# One-command build on Windows: micromamba, a pinned cmake, the dependency environments, configure, build.
#   powershell -ExecutionPolicy Bypass -File build.ps1 [preset]
# Needs git and Visual Studio or the Build Tools with the C++ workload; everything else lands in .mambaenv.
# Windows PowerShell 5.1 runs this (build.bat), so no &&, ?? or ternaries.
param([string]$Preset = '')
$ErrorActionPreference = 'Continue'
$ProgressPreference = 'SilentlyContinue'
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
$root = $PSScriptRoot
Set-Location $root
$arm = $env:PROCESSOR_ARCHITECTURE -eq 'ARM64'
if (-not $Preset) { if ($arm) { $Preset = 'release-windows-arm64' } else { $Preset = 'release-windows' } }
function Fail([string]$msg) { Write-Host "build.ps1: $msg" -ForegroundColor Red; exit 1 }
function Check([string]$step) { if ($LASTEXITCODE -ne 0) { Fail "$step failed (exit $LASTEXITCODE)" } }
#only the submodules never initialised; a blanket update would move checked-out ones back to their recorded commits
git -C $root rev-parse --git-dir 2>$null | Out-Null
if ($LASTEXITCODE -eq 0) {
	$missing = @(git -C $root submodule status | Where-Object { $_ -match '^-' } | ForEach-Object { ($_.Trim() -split '\s+')[1] })
	if ($missing.Count -gt 0) {
		git -C $root submodule update --init --recursive -- $missing
		Check 'git submodule update'
	}
}
if (-not ((Test-Path (Join-Path $root 'dusk\CMakeLists.txt')) -and (Test-Path (Join-Path $root 'bite\CMakeLists.txt')))) { Fail 'the submodules are missing: clone with git clone --recursive' }
#same path MicromambaEnvironment.cmake uses, so the bootstrap reuses this binary
$mm = Join-Path $root '.mambaenv\bootstrap\Library\bin\micromamba.exe'
if (-not (Test-Path $mm)) {
	if ($arm) { $plat = 'win-arm64' } else { $plat = 'win-64' }
	New-Item -ItemType Directory -Force (Split-Path $mm) | Out-Null
	Write-Host "Downloading micromamba ($plat)"
	try { Invoke-WebRequest -UseBasicParsing -Uri "https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-$plat" -OutFile $mm }
	catch { Remove-Item $mm -ErrorAction SilentlyContinue; Fail "micromamba download failed: $_" }
}
#cmake 4 refuses cmake_minimum_required below 3.5, which libxc still declares
$tools = Join-Path $root '.mambaenv\tools'
$cmake = Join-Path $tools 'Library\bin\cmake.exe'
if (-not (Test-Path $cmake)) {
	& $mm create -y -p $tools -r (Join-Path $root '.mambaenv\root') -c conda-forge 'cmake>=3.29,<4'
	Check 'micromamba create (cmake)'
	if (-not (Test-Path $cmake)) { Fail "no cmake at $cmake after micromamba create" }
}
if (-not $env:VSCMD_VER) {
	$inst = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer'
	$vswhere = Join-Path $inst 'vswhere.exe'
	if ($arm) { $comp = 'Microsoft.VisualStudio.Component.VC.Tools.ARM64'; $varch = 'arm64' } else { $comp = 'Microsoft.VisualStudio.Component.VC.Tools.x86.x64'; $varch = 'x64' }
	$vs = $null
	if (Test-Path $vswhere) { $vs = & $vswhere -latest -products * -requires $comp -property installationPath | Select-Object -First 1 }
	if (-not $vs) {
		Write-Host 'Visual Studio or the Build Tools with the C++ workload are needed (headers, Windows SDK, linker). Install them with:'
		Write-Host '  winget install Microsoft.VisualStudio.2022.BuildTools --override "--add Microsoft.VisualStudio.Workload.VCTools --includeRecommended --passive"'
		Fail 'no Visual Studio C++ tools found'
	}
	#vcvarsall fails quietly when vswhere is not on PATH
	$env:PATH = "$inst;$env:PATH"
	cmd /c "`"$vs\VC\Auxiliary\Build\vcvarsall.bat`" $varch >nul && set" | ForEach-Object { if ($_ -match '^([^=]+)=(.*)$') { Set-Item -Path "env:$($matches[1])" -Value $matches[2] } }
	if (-not $env:VSCMD_VER) { Fail "vcvarsall.bat $varch did not set up the environment" }
}
#cargo build scripts (metatensor-sys) look cmake up on PATH
$env:PATH = "$(Split-Path $cmake);$env:PATH"
& $cmake -P scripts/BootstrapMicromamba.cmake
Check 'dependency bootstrap'
& $cmake --preset $Preset
Check "configure ($Preset)"
& $cmake --build --preset $Preset
Check "build ($Preset)"
Write-Host "NoSpherA2 built: $root\build\$Preset\bin" -ForegroundColor Green
