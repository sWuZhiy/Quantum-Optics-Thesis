$ErrorActionPreference='Stop'; $dir='D:\quantum-optics-setup\crossing-a45f41d-refine1'
$user=New-ScheduledTaskPrincipal -UserId ([Security.Principal.WindowsIdentity]::GetCurrent().User.Value) -LogonType S4U -RunLevel Limited
$settings=New-ScheduledTaskSettingsSet -ExecutionTimeLimit (New-TimeSpan -Minutes 100) -MultipleInstances IgnoreNew
foreach($name in '0','1','2','3','4','5','6','7','8','9'){
$id='QuantumOptics-crossing-a45f41d-refine1-'+$name
$arg='-u -X faulthandler ft_tc_crossing_refine.py --input ../crossing-a45f41d-spectrum1/results --id '+$name+' --output results'
$action=New-ScheduledTaskAction -Execute 'D:\quantum-optics-env\python.exe' -Argument $arg -WorkingDirectory $dir
[void](Register-ScheduledTask -TaskName $id -Action $action -Settings $settings -Principal $user)
Start-ScheduledTask -TaskName $id
Write-Output $id }
