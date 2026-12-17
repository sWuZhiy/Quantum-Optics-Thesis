param(
    [string]$Python = 'D:\quantum-optics-env\python.exe',
    [ValidateRange(0.01, 1024)][double]$MinFreeGiB = 0.5,
    [Parameter(Mandatory=$true)][string]$CodeVersion,
    [Parameter(Mandatory=$true)][string]$OutputDir
)
# Direct scientific run, not a separate resource probe. Run from repository root.
$ErrorActionPreference = 'Stop'
if (Test-Path -LiteralPath $OutputDir) { throw 'Use a new output directory' }
New-Item -ItemType Directory -Path $OutputDir | Out-Null
$runPath = (Resolve-Path -LiteralPath $OutputDir).Path
$arguments = @('-u', 'code/src/ft_tc_displacement_refine.py', '--config',
    'code/configs/ft-tc-displacement-n18.json', '--output-dir',
    ('"' + $runPath + '"'), '--code-version', $CodeVersion)
$job = Start-Process -FilePath $Python -ArgumentList $arguments -WindowStyle Hidden `
    -RedirectStandardOutput (Join-Path $runPath 'stdout.log') `
    -RedirectStandardError (Join-Path $runPath 'stderr.log') -PassThru
$stoppedForMemory = $false
while (-not $job.HasExited) {
    $os = Get-CimInstance Win32_OperatingSystem
    $freeGiB = $os.FreePhysicalMemory / 1MB
    [pscustomobject]@{Time=(Get-Date -Format o); FreeGiB=$freeGiB; MinFreeGiB=$MinFreeGiB; PID=$job.Id} |
        ConvertTo-Json | Set-Content -LiteralPath (Join-Path $runPath 'memory.json') -Encoding utf8
    if ($freeGiB -lt $MinFreeGiB) {
        Stop-Process -Id $job.Id -Force -ErrorAction SilentlyContinue
        $stoppedForMemory = $true
        break
    }
    Start-Sleep -Seconds 2
    $job.Refresh()
}
$job.WaitForExit()
[pscustomobject]@{StoppedForMemory=$stoppedForMemory; ExitCode=$job.ExitCode; MinFreeGiB=$MinFreeGiB;
    Finished=(Get-Date -Format o); CodeVersion=$CodeVersion} |
    ConvertTo-Json | Set-Content -LiteralPath (Join-Path $runPath 'launcher-result.json') -Encoding utf8
if ($stoppedForMemory) { exit 2 }
exit $job.ExitCode
