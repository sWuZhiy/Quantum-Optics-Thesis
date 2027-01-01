$ErrorActionPreference='Stop'
$target='wuzhi@qopt-worker'
$sshArgs=@('-i',"$HOME\.ssh\id_ed25519",'-o','BatchMode=yes','-o','ConnectTimeout=8')
$root='D:/quantum-optics-setup/crossing-a45f41d-sg2'
$base=Join-Path $PSScriptRoot '..\..\..\..\..\code\src'
$src=@('scale_field','crossing_fredholm','crossing_moments','crossing_single_nodes','deep_trace','enclosure','global','global_report','open_trace','rectangle_nodes','sextic_box') | ForEach-Object {Join-Path $base ('ft_tc_'+$_+'.py')}
& ssh @sshArgs $target "powershell -NoProfile -Command New-Item -ItemType Directory -Path $root -ErrorAction Stop"
if ($LASTEXITCODE) { throw 'Use fresh output path' }
& scp @sshArgs $src ($target+':'+$root+'/')
if ($LASTEXITCODE) { throw 'Copy failed' }
& scp @sshArgs "$PSScriptRoot\register.ps1" "$PSScriptRoot\watch.ps1" ($target+':'+$root+'/')
if ($LASTEXITCODE) { throw 'Copy failed' }
& ssh @sshArgs $target "powershell -NoProfile -NonInteractive -ExecutionPolicy Bypass -File $root/register.ps1"
if ($LASTEXITCODE) { throw 'Failed to start' }
