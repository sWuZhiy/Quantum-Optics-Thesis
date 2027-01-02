# 低纵场的无限链场解、温区和共同读数

[推导](../../../../manuscript/theory/finite-t-return-field.md) · [整批入口](../README.md)

确定性计算，`seed=null`。基线为 `cd7bb03e3a5429990a30c8537a9323227088808a` 加本轮代码。`hashes` 保存实际输入和模块的 SHA-256，`payload` 另指压缩数据。`python`、`numpy`、`scipy` 记录相应版本。精确边界的字符串按十进制读取。`ramp.json` 的 `rings` 和 `magnet.json` 为浮点数值对照。

| 记录 | 检查内容 |
|---|---|
| [nodes.json](nodes.json) · [节点](nodes.jsonl.gz) | 由[一至八站表](../../2027-01-02-ft-tc-crossing/moments/traces/)生成子式，记录为纵场序号、逆温序号及各阶系数的区间。整数端点除以 $10^{60}$ |
| [curves.json](curves.json) · [插值](curves.jsonl.gz) | 移位后对每个场系数做二维变换。首行是 $\alpha$，其余按 $v$ 次数再按 $x$ 次数排列 |
| [majorants.json](majorants.json) | 两个插值椭圆的上界及每个逆温片的八阶子式，供[余项程序](../../../../code/src/ft_tc_return_bounds.py)使用 |
| [witness.json](witness.json) | 检查[冷端](../ice/README.md)、[零温](../../2027-01-02-ft-tc-excess/zero/zero.json)和四个参照温度。`margins` 前两项是与冷端上界的差，后两项是穿越窗两端与基准的有向间隔 |
| [cover.json](cover.json) | [连续场求解器](../../../../code/src/ft_tc_return_field.py)逐温度盒隔离最优点、排除外侧分支并比较峰高。`Pt` 与 `P_upper` 对应两种不同的排除条件 |
| [response.json](response.json) · [ramp.json](ramp.json) | 比较固定耦合和沿相界的导数。在六个纵场求回落点及局部调节比例，用自旋环谱和两种步长复核 |
| [join.json](join.json) | 重算早段潜热的绝对值界。检查[高温连接](../hot/README.md)与[远场](../../2027-01-02-ft-tc-excess/outer/)的端点。`margins` 依次给出两个冷端余量和两个热端余量 |
| [windows.json](windows.json) | 拼入[上一段的端点和导数](../../2027-01-02-ft-tc-excess/near/across.json)，检查两个共同温窗。`refined` 在需要时保存早窗右端的额外细分 |
| [magnet.json](magnet.json) | [完整直积基](../../../../code/src/ft_tc_return_magnet.py)对照分块自旋环。直接求参考横场、磁化和压强差分，不读取场解表。`marker` 和 `gain` 依次为磁化判据与光子热增量 |

## 复算

从仓库根目录在新路径中运行。第一组可从整数矩重建系数表，压缩包内时间戳可能不同，比较解压后的行和各数值字段。第二组会读取项目内已保存并校验哈希的输入，分别把结果写到临时路径，适用于按层重放。它们不自动改用临时目录中的上一步结果。要从头串联重建，应在独立工作副本将本目录的原输出另存，仅保留其他批次以及同批的冷、热端输入，把下列 `$out` 指向该副本的本目录。各层不要覆盖原始记录。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/return-replay/field'
& $py -B code/src/ft_tc_return_nodes.py --output $out
& $py -B code/src/ft_tc_return_tables.py --folder $out
& $py -B code/src/ft_tc_return_bounds.py --output "$out/majorants.json"
```

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/return-replay/field'
foreach ($step in 'witness','cover','response','ramp','join','windows','magnet') {
    & $py -B "code/src/ft_tc_return_$step.py" --output "$out/$step.json"
    if ($LASTEXITCODE -ne 0) { throw $step }
}
& $py -m unittest discover -s code/tests -p 'test_ft_tc_return_*.py'
```
