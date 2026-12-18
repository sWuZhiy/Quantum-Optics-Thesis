# Sequential bracket-batch runner for the FT-TC transfer-slice pipeline.
# Runs slice -> precision -> report for each config in -Configs, writing to
# results/<tag>/ (tag = config basename without "ft-tc-transfer-"). Run from repo root.
param([Parameter(Mandatory=$true)][string[]]$Configs)
$ErrorActionPreference = 'Stop'
$env:PATH = 'D:\quantum-optics-env\Library\bin;' + $env:PATH
$py = 'D:\quantum-optics-env\python.exe'
foreach ($cfg in $Configs) {
  $base = [IO.Path]::GetFileNameWithoutExtension($cfg)
  $tag = $base -replace '^ft-tc-transfer-', ''
  $out = "results\$tag\run"
  Write-Output "=== $cfg -> $out"
  & $py -u code/src/ft_tc_transfer_slice.py --config $cfg --output $out
  if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
  & $py code/src/ft_tc_transfer_precision.py --run $out
  if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
  & $py code/src/ft_tc_transfer_report.py --run $out
  if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
