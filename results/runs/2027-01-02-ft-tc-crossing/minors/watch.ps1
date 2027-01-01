$ErrorActionPreference='Stop'
$id='QuantumOptics-crossing-a45f41d-minors1'
$t=Get-ScheduledTask -TaskName $id
$info=Get-ScheduledTaskInfo -TaskName $id
Write-Output "$id $($t.State) $($info.LastTaskResult)"
if (Test-Path "$PSScriptRoot\results\record.json") {
    Get-Content -LiteralPath "$PSScriptRoot\results\record.json"
}
