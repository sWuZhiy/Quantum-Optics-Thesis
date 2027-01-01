$ErrorActionPreference = "Stop"

foreach ($i in 0..5) {
   $job = Get-ScheduledTask -TaskName ("QuantumOptics-crossing-a45f41d-spectrum1-" + $i)
   $code = (Get-ScheduledTaskInfo -InputObject $job).LastTaskResult
   $sub=@('spin10','spin11','spin12','spin9','spin3','ed4')[$i]
   $progress = "$PSScriptRoot\results\$sub\status.txt"
   if (Test-Path -LiteralPath $progress) { $done = Get-Content -LiteralPath $progress } else { $done = '-' }
   Write-Output "$i $($job.State) $code $done"
}
