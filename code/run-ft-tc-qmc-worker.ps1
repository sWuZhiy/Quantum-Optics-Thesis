# Sequential cluster-QMC campaign for the FT-TC independent-method benchmark.
# Run from repo root (or via scheduled task with the clone root as cwd).
# Writes one JSON per run into -OutDir.
param([string]$OutDir = "results\qmc-cluster")
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$py = 'D:\quantum-optics-env\python.exe'
New-Item -ItemType Directory -Force $OutDir | Out-Null
$script = 'code/src/ft_tc_qmc_cluster_c.py'
$T = '0.2570'
$hstar = '0.036075769009898784'

function Run-Qmc([string]$name, [string]$L, [string]$M, [string]$h, [string]$npp, [string]$seed) {
  Write-Output "=== $name (L=$L M=$M T=$T h=$h npp=$npp seed=$seed) $(Get-Date -Format o)"
  & $py -u $script --L $L --M $M --T $T --h $h --nprocs 16 --samples-per-proc $npp --seed-base $seed --nblocks 100 --out "$OutDir\$name.json"
  if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}

# 1) high-precision target point (L=8, M=32): 16 x 1.25e9 = 2e10 samples
Run-Qmc 'target_L8_M32_hi' '8' '32' $hstar '1250000000' '2000'

# 2) thermodynamic-integration nodes h_k = k h*/8, k=1..8 (M=32 and M=16)
foreach ($k in 1..8) {
  $h = [string]([double]$hstar * $k / 8.0)
  Run-Qmc "df_M32_k$k" '8' '32' $h '16000000' ($k + 3000)
}
foreach ($k in 1..8) {
  $h = [string]([double]$hstar * $k / 8.0)
  Run-Qmc "df_M16_k$k" '8' '16' $h '10000000' ($k + 4000)
}

# 3) high-precision Trotter anchors M=48, 64, 96
Run-Qmc 'anchor_L8_M48_hi' '8' '48' $hstar '300000000' '2100'
Run-Qmc 'anchor_L8_M64_hi' '8' '64' $hstar '160000000' '2200'
Run-Qmc 'anchor_L8_M96_hi' '8' '96' $hstar '100000000' '2300'

Write-Output "=== DONE $(Get-Date -Format o)"
