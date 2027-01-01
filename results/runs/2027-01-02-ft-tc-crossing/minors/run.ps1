# Optional, runs on the project worker in a fresh directory. For local replay see ../README.md.
$ErrorActionPreference = 'Stop'
$target = 'wuzhi@qopt-worker'
$sshArgs = @('-i',"$HOME\.ssh\id_ed25519",'-o','BatchMode=yes','-o','ConnectTimeout=8')
$root = 'D:/quantum-optics-setup/crossing-a45f41d-minors1'
$entry = Join-Path $PSScriptRoot '..\..\..\..\code\src'
& ssh @sshArgs $target "powershell -NoProfile -Command New-Item -ItemType Directory -Path $root -ErrorAction Stop"
if ($LASTEXITCODE) { throw 'Use a fresh worker directory.' }
& scp @sshArgs "$entry\ft_tc_deep_trace.py" "$entry\ft_tc_crossing_moments.py" "$entry\ft_tc_crossing_minors.py" ($target + ':' + $root + '/')
if ($LASTEXITCODE) { throw 'Upload failed' }
& scp @sshArgs "$PSScriptRoot\register.ps1" "$PSScriptRoot\watch.ps1" ($target + ':' + $root + '/')
if ($LASTEXITCODE) { throw 'Job script upload failed' }
& ssh @sshArgs $target "powershell -NoProfile -NonInteractive -ExecutionPolicy Bypass -File $root/register.ps1"
if ($LASTEXITCODE) { throw 'Task registration failed' }
