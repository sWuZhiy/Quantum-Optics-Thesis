# FT-TC 热增量边缘的验证与复算

本次运行以 `974e06f63d066d1d65d8e63ac7b6775f9d427819` 为基线。程序在同批提交中，JSON 的 `hashes` 记录运行时实际源码和输入的 SHA-256。按同一标准比较建议查看[主张台账](../../../docs/claims.md#c04-低温反转边缘与有隙光子峰)。图为内部诊断，不能替代区间证明。

![按证据分级的纵场和温度覆盖](figures/coverage.png)

| 要核对的内容 | 推导 | 输入与输出 |
|---|---|---|
| 零温正场隔离 | [三站夹逼和相关试态](../../../manuscript/theory/finite-t-threshold-isolation.md) | 解析推导 |
| 候选两侧的中温竞争分支 | [中心邻域排除](../../../manuscript/theory/finite-t-threshold-exclude.md) | [专用运行说明](exclude/README.md) |
| 已核区间继续向下接 | [全局峰与横场收缩](../../../manuscript/theory/finite-t-threshold-strip.md) | [专用运行说明](strip/README.md) |
| 有限环谱、反转、畴壁及次峰 | [激发与正温最优性](../../../manuscript/theory/finite-t-threshold-gas.md) | [专用运行说明](gas/README.md) |
| 指数压低与次领系数 | [推导及比较表](../../../manuscript/theory/finite-t-threshold-laplace.md) | [共存支](band/branch.json)、[积分](band/laplace.json)、[指数修正](band/subleading.json) |
| 全场谱斜率和激发余项 | [充分条件](../../../manuscript/theory/finite-t-threshold-global.md) | [色散](band/cone.json)、[全环残差](band/residual.json) |
| 高温连续侧、冷端熵 | [短环比较](../../../manuscript/theory/finite-t-threshold-outer.md) | [热端](hot/positive.json)、[冷端](cold/entropy.json) |
| 连续参数和误差假定 | [适用范围与敏感性](../../../manuscript/theory/finite-t-threshold-corridor.md) | [热迹近似](transfer/fit.json)、[中温](transfer/corridor.json)、[正负条件](transfer/witness.json)、[重放](transfer/replay.json) |
| 微小信号的基准污染 | [反例](../../../manuscript/theory/finite-t-threshold-corridor.md#5-哪些数值可能误判反转) | [场导数插入](transfer/insertions.json)、[激发量](transfer/thermal.json) |

![谱斜率、峰温和异常小的光子峰](figures/threshold.png)

## 复现顺序

在项目根目录运行。小主机 SSH 公钥认证未通过，本机数值任务分组运行，各进程限制单线程。确定性网格不抽样；均匀态初始种子 1807。图 A–C 的变分谱和 D 的一阶读数不同，D 的两种压强截断取最高幂 12、14，扣基态方法取环长 14。图输入见[谱图记录](figures/plot.json)和[区间图记录](figures/coverage.json)。覆盖图的条件边界按正文列示，橙色左端的估计根不计入严格正增量区间。

原数据不可覆盖。完整再现用不含本批输出的工作副本，保留上一批证明输入，先按三个子目录的说明生成各自文件，再依次执行下列程序。仅审核现有量化系数可单独将 `replay` 输出指向一个新的项目内路径，如 `tmp/threshold-check.json`。源文件与表的字节校验依赖 Git 换行规则，程序比较的是实际文件内容。不同数值库再生成的压缩包或浮点数组不要求逐字节相同，检查上下界和符号。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$dir = 'results/runs/2027-01-02-ft-tc-threshold'
$env:MKL_NUM_THREADS = $env:OPENBLAS_NUM_THREADS = $env:BLIS_NUM_THREADS = $env:OMP_NUM_THREADS = '1'
function Invoke-ThresholdCalculation($name, $record) {
    & $py -B "code/src/ft_tc_threshold_$name.py" --output "$dir/$record.json"
    if ($LASTEXITCODE) { throw $name }
}
Invoke-ThresholdCalculation hot hot/positive
Invoke-ThresholdCalculation cold cold/entropy
Invoke-ThresholdCalculation band band/branch
foreach ($label in 'coarse','cold','fine') {
    & $py -B code/src/ft_tc_threshold_moments.py --label $label --output "$dir/transfer"
    if ($LASTEXITCODE) { throw $label }
}
Invoke-ThresholdCalculation ritz transfer/fit
foreach ($name in 'laplace','subleading','cone','residual') {
    Invoke-ThresholdCalculation $name "band/$name"
}
foreach ($name in 'corridor','witness','insertions','thermal','replay') {
    Invoke-ThresholdCalculation $name "transfer/$name"
}
Invoke-ThresholdCalculation plot figures/plot
Invoke-ThresholdCalculation evidence figures/coverage
& $py -m unittest discover -s code/tests -p 'test_ft_tc_threshold_*.py'
```
