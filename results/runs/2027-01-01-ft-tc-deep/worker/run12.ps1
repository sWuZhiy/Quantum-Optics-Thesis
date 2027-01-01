# Optional, runs on the project worker in a fresh directory. For local replay see ../README.md.
$ErrorActionPreference = 'Stop'
$target = 'wuzhi@qopt-worker'
$sshArgs = @('-i',"$HOME\.ssh\id_ed25519",'-o','BatchMode=yes','-o','ConnectTimeout=8')
$root = 'D:/quantum-optics-setup/deep-894047b-l3'
$entry = Join-Path $PSScriptRoot '..\..\..\..\code\src'
& ssh @sshArgs $target "powershell -NoProfile -Command New-Item -ItemType Directory -Path $root -ErrorAction Stop"
if ($LASTEXITCODE) { throw 'Use a fresh worker directory.' }
& scp @sshArgs "$entry\ft_tc_deep_launch12.py" "$entry\ft_tc_deep_light12.py" "$entry\ft_tc_deep_light12_safe.py" "$entry\ft_tc_deep_light12_plain.py" "$entry\ft_tc_deep_light.py" "$entry\ft_tc_low_photon.py" ($target + ':' + $root + '/')
if ($LASTEXITCODE) { throw 'Upload failed' }
$registration = (Get-Content -Raw -LiteralPath "$PSScriptRoot\register12.ps1").Trim()
& ssh @sshArgs $target ('powershell -NoProfile -NonInteractive -Command "' + $registration + '"')
if ($LASTEXITCODE) { throw 'Task registration failed' }
