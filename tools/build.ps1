# Builds SkySolve.exe. Usage: tools\build.ps1 -Python <python.exe with requirements.txt installed> -Work <short temp folder>
param([string]$Python = "python", [string]$Work = "$env:TEMP\skysolve-build")
$root = Split-Path $PSScriptRoot
$skip = "tkinter", "setuptools", "matplotlib", "IPython",
    "PySide6.QtNetwork", "PySide6.QtQml", "PySide6.QtQuick", "PySide6.QtOpenGL",
    "scipy.stats", "scipy.optimize", "scipy.integrate", "scipy.interpolate", "scipy.signal", "scipy.io", "scipy.fft",
    "scipy.cluster", "scipy.datasets", "scipy.odr", "scipy.differentiate"
$opts = "--noconfirm", "--log-level", "WARN", "--onefile", "--windowed", "--name", "SkySolve",
    "--icon", "$root\skysolve\data\icon.ico", "--add-data", "$root\skysolve\data;skysolve\data", "--paths", $root,
    "--distpath", "$Work\dist", "--workpath", "$Work\build", "--specpath", $Work
foreach ($m in $skip) { $opts += "--exclude-module", $m }
$t = Get-Date
& $Python -m PyInstaller @opts "$root\SkySolve.py"
if ($LASTEXITCODE) { exit $LASTEXITCODE }
Copy-Item "$Work\dist\SkySolve.exe" "$root\SkySolve.exe" -Force
"built in $([int]((Get-Date) - $t).TotalSeconds)s, $([math]::Round((Get-Item "$root\SkySolve.exe").Length / 1MB)) MB"
