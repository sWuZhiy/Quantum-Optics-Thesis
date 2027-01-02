# FT-TC 低纵场连续区间的全场检查

本目录给出 $0.37\le\Delta\le0.38$ 的热力学极限区间计算。模型、结论、误差和证明按[推导](../../../../manuscript/theory/finite-t-threshold-strip.md)解释。各温度均重新定位共存耦合。峰的位置给区间，未假设峰唯一。

## 复现

计算使用项目 Python 3.12.13，NumPy 2.5.3，独立十站回归检查使用 SciPy 1.18.1。基准提交为 `974e06f63d066d1d65d8e63ac7b6775f9d427819`，新增脚本和输入按各 JSON 中的 `hashes` 字段锁定。没有随机采样，`seed=null`。区间网格为 $10^{-60}$，向外取整。浮点本征分解仅用于提议整数试探向量、七站基态能下界及独立有限环检查。复用的短环整数矩来自[上一阶段](../../2027-01-02-ft-tc-crossing/moments/traces/)。

在仓库根目录执行。先核对归档结果，不需要重新生成系数表。`SHA256SUMS` 在 `audit.json` 的 106 项输入之外还覆盖该审计文件、两份说明和独立十站对照另用的两个源码模块。

```powershell
$python = 'D:\codex\quantum-optics-env\python.exe'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:BLIS_NUM_THREADS = '1'
foreach ($line in Get-Content -LiteralPath 'results/runs/2027-01-02-ft-tc-threshold/strip/SHA256SUMS') {
    $sum, $file = $line -split '  ', 2
    if ((Get-FileHash -LiteralPath $file -Algorithm SHA256).Hash -ne $sum) { throw $file }
}
& $python -B -X utf8 -m unittest discover -s code/tests -p 'test_ft_tc_threshold_strip*.py'
& $python -B -X utf8 -c "import sys; sys.path.insert(0,'code/src'); from ft_tc_threshold_strip_audit import FIELD,verified; print(verified(FIELD/'audit.json')['passed'])"
```

全量重算使用单独工作副本，其中保留源码和上一阶段的输入，本目录各目标 JSON 和压缩表尚未生成。程序以排他模式创建文件，后续步骤按目录中的固定相对路径读取前面的记录。

```powershell
$out = 'results/runs/2027-01-02-ft-tc-threshold/strip'
foreach ($step in 'grid','bounds','hot','cold','far','witness','cover','gain','contrast','branch','window','audit') {
    & $python -B -X utf8 "code/src/ft_tc_threshold_strip_$step.py" --output "$out/$step.json"
    if ($LASTEXITCODE -ne 0) { throw "failed $step" }
}
```

### 文件关系

| 脚本尾名 | 输出与检查 |
| --- | --- |
| `grid`、`bounds` | `grid.jsonl.gz` 为双参数切比雪夫区间表。`grid.json` 记录原始节点流和压缩表的 SHA-256。`bounds.json` 记录椭圆预算与实轴子式系数上界。`field` 为共享模块。 |
| `hot`、`far` | 高温全场、中温大场。前者在内存中生成 2112 个节点，保存节点摘要及正性盒。后者使用五站迹和分片双线性补偿。 |
| `cold`、`witness` | 冷端和零温基准，三个温度的近场参照值。参照值与远场排除合并后才用于全局比较。 |
| `cover`、`gain` | 中温全部横场的接合检查。单独细化光子跳幅增长余量最小的纵场片。 |
| `contrast`、`branch`、`window` | 缩窄两种全局峰的温区，比较相对高度，在同一温区验证潜热符号及压强斜率的增长。 |
| `audit` | 汇集脚本、测试、原始整数矩和派生数据的 SHA-256，核对接合及核心不等式。它校验已保存的证据，完整重放需按顺序重算前述各步。 |

本轮专用测试 7 项通过，包括保留点以外的双轴插值、冷端整数瑞利商、温区与支撑价接合、峰高和分支正号复核。十站独立环对照在 $\Delta=.37,.375,.38$ 上各取三个参照温度。

重算时 `base` 取当时的 Git HEAD。若新的提交、工作区换行格式或 BLAS 的本征向量提议发生变化，输出字节可能不同。应分别核对输入来源、区间余量和最终不等式。独立十站环检查用于回归对照，未作为无限链误差界。
