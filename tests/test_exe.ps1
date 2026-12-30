# Runs the finished SkySolve.exe on every test photo with no Python on the path, from a folder with a space and an accent.
param([string]$Work = "$env:TEMP\skysolve-exe-test", [string[]]$Extra = @())
$root = Split-Path $PSScriptRoot
$d = "$Work\exe t$([char]0xE9)st"
New-Item -ItemType Directory -Force $d | Out-Null
Get-ChildItem $d | Remove-Item -Force -Confirm:$false
Copy-Item "$root\SkySolve.exe", "$root\testphotos\*.jpg" $d
foreach ($x in $Extra) { Copy-Item $x $d }
$env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
$t0 = Get-Date
$jobs = @(); $bad = 0
$todo = [System.Collections.Queue]@(Get-ChildItem $d -Exclude *.exe | Where-Object { -not $_.PSIsContainer })
while ($todo.Count -or @($jobs | Where-Object { -not $_.done }).Count) {
    while ($todo.Count -and @($jobs | Where-Object { -not $_.done }).Count -lt 3) {
        $f = $todo.Dequeue(); $b = $f.BaseName
        $p = Start-Process "$d\SkySolve.exe" -WorkingDirectory $d -PassThru -ArgumentList "$($f.Name) --out $b.out.png --data $b.json --log $b.log --timeout 45"
        $null = $p.Handle
        $jobs += [pscustomobject]@{ name = $f.Name; b = $b; p = $p; t = Get-Date; done = $false }
    }
    foreach ($j in $jobs | Where-Object { -not $_.done }) {
        $late = ((Get-Date) - $j.t).TotalSeconds -gt 75
        if ($late) { Stop-Process -Id $j.p.Id -Force -Confirm:$false }
        if ($j.p.HasExited -or $late) {
            $j.done = $true
            $ok = -not $late -and $j.p.ExitCode -eq 0 -and (Test-Path "$d\$($j.b).out.png") -and (Test-Path "$d\$($j.b).json")
            if (-not $ok) { $bad++ }
            "$(if ($ok) {'ok    '} else {'FAILED'}) $($j.name) $([int]((Get-Date) - $j.t).TotalSeconds)s $((Get-Content "$d\$($j.b).log" -Encoding utf8 -ErrorAction SilentlyContinue) -join ' ')"
        }
    }
    Start-Sleep -Milliseconds 150
}
"$($jobs.Count - $bad)/$($jobs.Count) ok in $([int]((Get-Date) - $t0).TotalSeconds)s"
exit $bad
