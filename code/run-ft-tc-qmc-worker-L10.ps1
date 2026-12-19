# Cluster-QMC finite-size check: L=10 at the Delta=.2 representative point
# (T=.2570, h*=.036075769009898784). Run from repo root.
param([string]$OutDir = "results\qmc-L10")
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$py = 'D:\quantum-optics-env\python.exe'
New-Item -ItemType Directory -Force $OutDir | Out-Null
$script = 'code/src/ft_tc_qmc_cluster_c.py'
$T = '0.2570'
$Delta = '0.2'
$hstar = '0.036075769009898784'

function Run-Qmc([string]$name, [string]$L, [string]$M, [string]$npp, [string]$seed) {
  Write-Output "=== $name (L=$L M=$M T=$T Delta=$Delta h=$hstar npp=$npp seed=$seed) $(Get-Date -Format o)"
  & $py -u $script --L $L --M $M --T $T --h $hstar --Delta $Delta --nprocs 16 --samples-per-proc $npp --seed-base $seed --nblocks 100 --out "$OutDir\$name.json"
  if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}

Run-Qmc 'L10_target_M32_hi' '10' '32' '250000000' '6000'
Run-Qmc 'L10_anchor_M16' '10' '16' '100000000' '6100'
Run-Qmc 'L10_anchor_M48' '10' '48' '150000000' '6200'
Write-Output "=== DONE $(Get-Date -Format o)"
