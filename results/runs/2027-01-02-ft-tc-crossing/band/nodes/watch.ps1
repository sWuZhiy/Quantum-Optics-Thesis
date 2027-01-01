$ErrorActionPreference = "Stop"
foreach ($i in 0..7) {
   $job = Get-ScheduledTask -TaskName ("QuantumOptics-crossing-a45f41d-band1-" + $i)
   $code = (Get-ScheduledTaskInfo -InputObject $job).LastTaskResult
   $progress = "$PSScriptRoot\results\$($i+16)\status.txt"
   if (Test-Path -LiteralPath $progress) { $done = Get-Content -LiteralPath $progress } else { $done = '-' }
   Write-Output "$i $($job.State) $code $done"
}
