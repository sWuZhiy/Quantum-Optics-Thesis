# Optional, runs on the project worker in a fresh directory. For local replay see ../README.md.
$ErrorActionPreference = 'Stop'
$target = 'wuzhi@qopt-worker'
$sshArgs = @('-i',"$HOME\.ssh\id_ed25519",'-o','BatchMode=yes','-o','ConnectTimeout=8')
$root = 'D:/quantum-optics-setup/strong-d6bada4-a1'
$entry = Join-Path $PSScriptRoot '..\..\..\..\code\src'
& ssh @sshArgs $target "powershell -NoProfile -Command New-Item -ItemType Directory -Path $root -ErrorAction Stop"
if ($LASTEXITCODE) { throw 'Use a fresh worker directory.' }
& scp @sshArgs "$entry\ft_tc_deep_trace.py" "$entry\ft_tc_strong_trace.py" "$entry\ft_tc_strong_launch.py" ($target + ':' + $root + '/')
if ($LASTEXITCODE) { throw 'Upload failed' }
$registration = (Get-Content -Raw -LiteralPath "$PSScriptRoot\register.ps1").Trim()
& ssh @sshArgs $target ('powershell -NoProfile -NonInteractive -Command "' + $registration + '"')
if ($LASTEXITCODE) { throw 'Task registration failed' }
