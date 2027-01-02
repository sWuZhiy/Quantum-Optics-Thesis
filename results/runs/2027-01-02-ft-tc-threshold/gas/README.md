# 低温激发谱与有限环全场冷峰

2027-01-02。物理定义、误差估计、数值结果和适用范围见[方法说明](../../../../manuscript/theory/finite-t-threshold-gas.md)。本目录只记录输入、输出和复算方式。

- 基线提交为 `974e06f63d066d1d65d8e63ac7b6775f9d427819`。新增脚本在当时的工作树运行。每份 JSON 的 `hashes` 给出所用脚本和上游输入的 SHA-256，`SHA256SUMS` 绑定本目录十份数值输出。
- 本机 Python 3.12.13、NumPy 2.5.3、SciPy 1.18.1，计算单线程。只有 `packet` 和 `profile` 的矩阵乘积态初始化调用随机数生成器，种子 1807。其他计算为确定性流程，稀疏求解器使用指定初始向量。
- 周期自旋环，$J=-.2$，$\omega=\hbar=k_B=1$。所有场、温度和能量均为同一无量纲约定。`n` 指自旋环站数，`D` 指变分键维，`packet` 的 `N` 是 $[0,\pi]$ 的等分数。`n` 和该 `N` 都不能用作完整量子腔的测量规模。

## 运行依赖

| 输出 | 输入及参数 | 检查对象 |
| --- | --- | --- |
| [spectrum](spectrum.json) | $n=10,12$，$d=.148$，$h=j/32$ 及 $.6542$ | 整数谱计数、全对称扇区第一隙及全空间第三能级下界 |
| [zero](zero.json) | spectrum，两个环各 9 个有理纵场，见 [AXES](../../../../code/src/ft_tc_threshold_gas_zero.py) | 本征对残差、响应残差、全场正定覆盖 |
| [peak](peak.json) | zero，$0<T\le .0006$ | 全热谱及位移余项、所有冷区最大点温度外包、回落根外包 |
| [turn](turn.json) | spectrum、zero，两个连续纵场窗口宽度各 $10^{-7}$ | 凸性插值、根唯一性、系数界 |
| [intensity](intensity.json) | zero，全部 18 个场点 | 均匀偶扇区前两条跃迁的能量和谱重外包 |
| [wall](wall.json) | turn，环长 10–18 | 第一激发的畴壁与极化能量分解，10、12 站另验严格导数界 |
| [poles](poles.json) | $d=.14769,.148,.175$，偶数 $n=8,\ldots,18$ | 动量低能级、谱重、和规则，18 站只取零动量 |
| [trace](trace.json) | poles，$n=10,12,14$ | 独立实对称全谱与动量两组匹配、热响应分解，保留高能级、归一化及正常支 |
| [packet](packet.json) | 与 poles 同纵场。块长 1–3，键维 4–16，色散取 64 或 128 个区间，$h^2$ 差分步长 $.0002,.0001$ | 均匀探针投影、总和、双激发参照、两投影带各自的热一阶响应 |
| [profile](profile.json) | poles，$d=.148,.175$，环长 10–18，键维 8、12、16、20 | 从距离 1 起的双自旋矩阵元、单体与最近邻恒等式、复动量延拓 |

前六项的界依赖[方法说明](../../../../manuscript/theory/finite-t-threshold-gas.md)中的解析步骤。`zero` 的分数是名义读数，真驻点和形状参数还需分别加入 `h_err`、`shape_err`，`F` 和 `fp` 为试探场上的驻点函数及其场导数。最后四项是双精度数值诊断。`trace` 的 `groups` 依次是最低动量组、次低动量组、其余全部状态，`response` 乘回 $e^{-\Gamma/T}/(n\kappa)$ 才是跳幅的一阶变分贡献。极小的项可能下溢为零，应直接读各组独立提取指数后的 `log10_abs_scaled`。`peak` 和 `turn` 结合全场验证与驻点非线性余项，给出有限环的冷区间结论。

## 复算

在仓库根目录运行 PowerShell。输出文件以排他方式创建，下面每次使用独立的临时目录。复算目录和提交号会进入输入路径与基线字段，比较科学量和区间覆盖时不要求重新生成的 JSON 与归档文件逐字节相同。

```powershell
$python = 'D:\codex\quantum-optics-env\python.exe'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:BLIS_NUM_THREADS = '1'
$out = Join-Path (Get-Location).Path ("tmp\threshold-gas-" + [guid]::NewGuid().ToString('N'))
$base = 'code/src/ft_tc_threshold_gas'
& $python -B "$($base)_spectrum.py" --output "$out\spectrum.json"
& $python -B "$($base)_zero.py" --spectrum "$out\spectrum.json" --output "$out\zero.json"
& $python -B "$($base)_peak.py" --zero "$out\zero.json" --output "$out\peak.json"
& $python -B "$($base)_turn.py" --spectrum "$out\spectrum.json" --zero "$out\zero.json" --output "$out\turn.json"
& $python -B "$($base)_intensity.py" --zero "$out\zero.json" --output "$out\intensity.json"
& $python -B "$($base)_wall.py" --turn "$out\turn.json" --output "$out\wall.json"
& $python -B "$($base)_poles.py" --output "$out\poles.json"
& $python -B "$($base)_trace.py" --poles "$out\poles.json" --output "$out\trace.json"
& $python -B "$($base)_packet.py" --output "$out\packet.json"
& $python -B "$($base)_profile.py" --poles "$out\poles.json" --output "$out\profile.json"
& $python -B -m unittest discover -s code/tests -p test_ft_tc_threshold_gas.py -v
```

[专项测试](../../../../code/tests/test_ft_tc_threshold_gas.py)覆盖小环完整基底与对称块对照、单调本征函数、正定与负例、线性响应、对数外包、温度包络、热迹分解、双自旋形状因子及已存数据的输入哈希。14 项通过。核对已存输出文件可运行

```powershell
$run = 'results/runs/2027-01-02-ft-tc-threshold/gas'
Get-Content "$run/SHA256SUMS" | ForEach-Object {
    $digest, $file = $_ -split '  ', 2
    if ((Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $run $file)).Hash -ne $digest) {
        throw "SHA-256 mismatch $file"
    }
}
```
