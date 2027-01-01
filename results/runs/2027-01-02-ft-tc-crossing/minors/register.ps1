$ErrorActionPreference='Stop'
$dir='D:\quantum-optics-setup\crossing-a45f41d-minors1'
$id='QuantumOptics-crossing-a45f41d-minors1'
$principal=New-ScheduledTaskPrincipal -UserId ([Security.Principal.WindowsIdentity]::GetCurrent().User.Value) -LogonType S4U -RunLevel Limited
$settings=New-ScheduledTaskSettingsSet -ExecutionTimeLimit (New-TimeSpan -Minutes 45) -MultipleInstances IgnoreNew
$act=New-ScheduledTaskAction -Execute 'D:\quantum-optics-env\python.exe' -Argument '-u ft_tc_crossing_minors.py --output results' -WorkingDirectory $dir
Register-ScheduledTask -TaskName $id -Action $act -Settings $settings -Principal $principal | Out-Null
Start-ScheduledTask -TaskName $id
Write-Output $id
