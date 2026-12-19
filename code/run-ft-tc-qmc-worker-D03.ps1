# Sequential cluster-QMC campaign: second Delta point (Delta=0.3, T=.246682, h*=0.039180884990).
# Run from repo root. Writes JSON outputs to -OutDir.
param([string]$OutDir = "results\qmc-D03")
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$py = 'D:\quantum-optics-env\python.exe'
New-Item -ItemType Directory -Force $OutDir | Out-Null
$script = 'code/src/ft_tc_qmc_cluster_c.py'
$T = '0.246682'
$Delta = '0.3'
$hstar = '0.039180884990'

function Run-Qmc([string]$name, [string]$L, [string]$M, [string]$h, [string]$npp, [string]$seed) {
  Write-Output "=== $name (L=$L M=$M T=$T Delta=$Delta h=$h npp=$npp seed=$seed) $(Get-Date -Format o)"
  & $py -u $script --L $L --M $M --T $T --h $h --Delta $Delta --nprocs 16 --samples-per-proc $npp --seed-base $seed --nblocks 100 --out "$OutDir\$name.json"
  if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}

# 1) target high-precision (L=8, M=32): 16 x 5e8 = 8e9 samples
Run-Qmc 'D03_target_L8_M32_hi' '8' '32' $hstar '500000000' '5000'
# 2) Trotter anchors M=16, 48
Run-Qmc 'D03_anchor_M16' '8' '16' $hstar '100000000' '5100'
Run-Qmc 'D03_anchor_M48' '8' '48' $hstar '150000000' '5200'
# 3) thermodynamic-integration nodes h_k = k h*/8 (M=32 and M=16)
foreach ($k in 1..8) {
  $h = [string]([double]$hstar * $k / 8.0)
  Run-Qmc "D03_df_M32_k$k" '8' '32' $h '16000000' ($k + 5300)
}
foreach ($k in 1..8) {
  $h = [string]([double]$hstar * $k / 8.0)
  Run-Qmc "D03_df_M16_k$k" '8' '16' $h '10000000' ($k + 5400)
}
Write-Output "=== DONE $(Get-Date -Format o)"
