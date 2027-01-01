$ErrorActionPreference='Stop'
$target='wuzhi@qopt-worker'
$sshArgs=@('-i',"$HOME\.ssh\id_ed25519",'-o','BatchMode=yes','-o','ConnectTimeout=8')
$root='D:/quantum-optics-setup/ftcrossing-channel-0102'
$base=Join-Path $PSScriptRoot '..\..\..\..\..\code\src'
$src=@('trace','channeltrace') | ForEach-Object {Join-Path $base ('ft_tc_crossing_roots_'+$_+'.py')}
& ssh @sshArgs $target "powershell -NoProfile -Command New-Item -ItemType Directory -Path $root -ErrorAction Stop"
if ($LASTEXITCODE) { throw 'Use fresh output path' }
& scp @sshArgs $src ($target+':'+$root+'/')
if ($LASTEXITCODE) { throw 'Copy failed' }
$reg=(Get-Content -Raw -LiteralPath "$PSScriptRoot\register.ps1").Trim()
& ssh @sshArgs $target ('powershell -NoProfile -NonInteractive -Command "'+$reg+'"')
if ($LASTEXITCODE) { throw 'Failed to start' }
