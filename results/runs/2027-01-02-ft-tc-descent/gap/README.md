# 低能带、极低温光子峰与有限环偏差

[推导、数值对照与适用条件](../../../../manuscript/theory/finite-t-descent-gap.md) · [单元测试](../../../../code/tests/test_ft_tc_descent_gap.py)

本组基线 `d936428c0795e8f384e37cf65675fd0e4776bb53`，加本批程序。每个 JSON 的 `hashes` 为实际程序和直接输入的 SHA-256，`base` 为运行时的基线提交，`seed=null`。本机单进程、单线程，无随机抽样。参数 $J=-.2,\ \hbar=k_B=\omega=1$。`n` 均为周期自旋环长，计算时没有截断腔的福克空间，也未模拟有限量子腔。不能将 `n` 或插值动量数用于估计光子读出所需自旋数。

| 记录 | 程序及检查 |
|---|---|
| [spectra.json](spectra.json) | [动量分块](../../../../code/src/ft_tc_descent_gap.py)重求零温正场驻点和带谱，与[已有零动量求解](../../2027-01-01-ft-tc-scaleup/field/gaps/)的隙斜率根对照。`spectrum` 是正动量各块的最低激发，`gap_x` 已减去基态的场导数。`root` 按环长独立求解 |
| [band.json](band.json) | [最低带估计](../../../../code/src/ft_tc_descent_gap_band.py)。`fit` 依次对能量和能量平方作余弦插值。`square` 用后者 2048 动量，`coarse` 用 1024 动量，`discrete` 使用实际环长的动量。`refinement` 固定 18 站谱改变积分点数 |
| [heat.json](heat.json) | [完整热谱变分](../../../../code/src/ft_tc_descent_gap_heat.py)复核每个最低带能级、导数和重数。`components_at_TP` 依次列有序单带、两支单带、只补正常支全谱、只补有序支全谱及两支全谱，每项为 $\kappa e^{\Gamma/T}(\delta P,T^2\partial_T\delta P)$。`null` 表示搜索中未定位峰。对照[已有正温驻点](../../2027-01-02-ft-tc-return/mechanism/ring.json) |
| [local.json](local.json) | [非线性余项](../../../../code/src/ft_tc_descent_gap_local.py)。`triplet` 的 `linear` 与 `error` 为提取激活因子的变分和非线性余量，`bracket` 检查三点间的统一驻点导数界。谱输入尚无舍入外包 |
| [cold.json](cold.json) | [冷端判据](../../../../code/src/ft_tc_descent_gap_cold.py)。`initial_only=true` 表示最初升高，`false` 表示在给定数值输入下局部正场支在低温段保持低于基准。`negative` 按重数统计相对斜率为负的激发态 |
| [survey.json](survey.json) | [独立的中温扫描](../../../../code/src/ft_tc_descent_gap_survey.py)。`rows` 保存所有温度的最优场、候选高度、相对零温跳幅、潜热、正实驻点数和右端余量。`difference` 为 10 站两种场分辨率下的差。离散温度数据不能排除两点之间的局部峰 |

## 重放

从仓库根目录运行。以下每层读取归档中的直接输入，在新目录复算该层。若要完全串联重算，在独立副本中只保留其他批次的输入，将 `$out` 指向该副本下尚无输出的 `results/runs/2027-01-02-ft-tc-descent/gap`。程序拒绝覆盖已有结果。不同线性代数实现可能改变谱的末位，应比较有物理意义的精度和收敛性。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/descent-gap-replay'
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:BLIS_NUM_THREADS='1'
& $py -B code/src/ft_tc_descent_gap.py --output "$out/spectra.json"
if ($LASTEXITCODE -ne 0) { throw 'spectra' }
foreach ($part in 'band','heat','local','cold','survey') {
    & $py -B "code/src/ft_tc_descent_gap_$part.py" --output "$out/$part.json"
    if ($LASTEXITCODE -ne 0) { throw $part }
}
& $py -B -m unittest discover -s code/tests -p test_ft_tc_descent_gap.py
```
