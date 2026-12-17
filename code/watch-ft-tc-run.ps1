param(
    [Parameter(Mandatory=$true)][string]$RunDir,
    [ValidateRange(10,3600)][int]$IntervalSeconds=60
)
# Observation only: never starts, stops, or restarts a scientific calculation.
$ErrorActionPreference='Stop'
$ProgressPreference='SilentlyContinue'
$previousCPU=$null
$originalStart=$null
while ($true) {
    $sample=[ordered]@{Time=(Get-Date -Format o); IntervalSeconds=$IntervalSeconds}
    $terminal=$false
    try {
        $memory=Get-Content -LiteralPath (Join-Path $RunDir 'memory.json') -Raw | ConvertFrom-Json
        $target=Get-Process -Id $memory.PID -ErrorAction SilentlyContinue
        $finalPath=Join-Path $RunDir 'launcher-result.json'
        $final=if(Test-Path -LiteralPath $finalPath){Get-Content -LiteralPath $finalPath -Raw | ConvertFrom-Json}else{$null}
        $os=Get-CimInstance Win32_OperatingSystem
        $sample.PID=$memory.PID
        $sample.ProcessPresent=($null -ne $target)
        $sample.FreeGiB=$os.FreePhysicalMemory/1MB
        $sample.MinFreeGiB=$memory.MinFreeGiB
        $sample.GuardSampleTime=$memory.Time
        $sample.Final=$final
        if ($null -ne $target) {
            $started=$target.StartTime.ToString('o')
            if ($null -eq $originalStart) { $originalStart=$started }
            $sample.ProcessStart=$started
            $sample.CPUSeconds=$target.CPU
            $sample.CPUDeltaSeconds=if($null -eq $previousCPU){$null}else{$target.CPU-$previousCPU}
            $sample.WorkingSetGiB=$target.WorkingSet64/1GB
            $previousCPU=$target.CPU
            if ($started -ne $originalStart) { $sample.State='pid_reused'; $terminal=$true }
            else { $sample.State='running' }
        } else { $sample.State='process_absent'; $terminal=$true }
        if ($null -ne $final) {
            $terminal=$true
            $sample.State=if($final.StoppedForMemory){'stopped_for_memory'}elseif($final.ExitCode -eq 0){'completed'}else{'exited_check_logs'}
        }
        $sample.StdoutTail=@(Get-Content -LiteralPath (Join-Path $RunDir 'stdout.log') -Tail 5)
        $sample.StderrTail=@(Get-Content -LiteralPath (Join-Path $RunDir 'stderr.log') -Tail 8)
    } catch {
        $sample.State='monitor_read_error'
        $sample.Error=$_.Exception.Message
    }
    $sample | ConvertTo-Json -Depth 5 -Compress |
        Add-Content -LiteralPath (Join-Path $RunDir 'watch-history.jsonl') -Encoding utf8
    $sample | ConvertTo-Json -Depth 5 |
        Set-Content -LiteralPath (Join-Path $RunDir 'watch-latest.json') -Encoding utf8
    if ($terminal) { break }
    Start-Sleep -Seconds $IntervalSeconds
}
