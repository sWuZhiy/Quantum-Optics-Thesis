$ErrorActionPreference='Stop'
$target='wuzhi@qopt-worker'
$sshArgs=@('-i',"$HOME\.ssh\id_ed25519",'-o','BatchMode=yes','-o','ConnectTimeout=8')
$root='D:/quantum-optics-setup/crossing-a45f41d-exact1'
$base=Join-Path $PSScriptRoot '..\..\..\..\..\code\src'
$src=@('rectangle_nodes','global','open_trace','enclosure','sextic_box','crossing_roots_nodes','crossing_exact_nodes') | ForEach-Object {Join-Path $base ('ft_tc_'+$_+'.py')}
& ssh @sshArgs $target "powershell -NoProfile -Command New-Item -ItemType Directory -Path $root -ErrorAction Stop"
if ($LASTEXITCODE) { throw 'Use fresh output path' }
& scp @sshArgs $src ($target+':'+$root+'/')
if ($LASTEXITCODE) { throw 'Copy failed' }
& scp @sshArgs "$PSScriptRoot\register.ps1" "$PSScriptRoot\watch.ps1" ($target+':'+$root+'/')
if ($LASTEXITCODE) { throw 'Copy failed' }
& ssh @sshArgs $target "powershell -NoProfile -NonInteractive -ExecutionPolicy Bypass -File $root/register.ps1"
if ($LASTEXITCODE) { throw 'Failed to start' }
