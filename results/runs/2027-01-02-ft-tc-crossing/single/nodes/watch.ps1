$ErrorActionPreference = "Stop"

foreach ($i in 0..3) {
   $job = Get-ScheduledTask -TaskName ("QuantumOptics-crossing-a45f41d-sg2-" + $i)
   $code = (Get-ScheduledTaskInfo -InputObject $job).LastTaskResult
   $sub=@('0','1','2','3')[$i]
   $progress = "$PSScriptRoot\results\$sub\status.txt"
   if (Test-Path -LiteralPath $progress) { $done = Get-Content -LiteralPath $progress } else { $done = '-' }
   Write-Output "$i $($job.State) $code $done"
}
