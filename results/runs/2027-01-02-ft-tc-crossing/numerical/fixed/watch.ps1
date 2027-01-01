$ErrorActionPreference = "Stop"

foreach ($i in 0..11) {
   $job = Get-ScheduledTask -TaskName ("QuantumOptics-crossing-a45f41d-fixed1-" + $i)
   $code = (Get-ScheduledTaskInfo -InputObject $job).LastTaskResult
   $sub=@('0','1','2','3','4','5','6','7','8','9','10','11')[$i]
   $progress = "$PSScriptRoot\results\$sub\status.txt"
   if (Test-Path -LiteralPath $progress) { $done = Get-Content -LiteralPath $progress } else { $done = '-' }
   Write-Output "$i $($job.State) $code $done"
}
