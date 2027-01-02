# 无限链的共存读数与峰序

[整批入口](../README.md) · [较高纵场的最优选温](../../../../manuscript/theory/finite-t-excess-balance.md) · [向低纵场延伸](../../../../manuscript/theory/finite-t-excess-lower.md)

## 运行表

- [mid](mid.json) 与 [cold](cold.json) 处理 $[.3975,.398]$ 的 738 个中温片及 50 个冷端纵场片。全局峰的判断需要[远场及所有高温](../outer/README.md)。
- [optimum](optimum.json) 在六个指定纵场分别夹住光子峰、潜热峰和两种等比例温度，读取[零温基准](../zero/README.md)。`fraction` 和 `retained` 分别是两种选温的光子热增量占其最大值的比例。
- [drift](drift.json) 保存连续纵场导数和唯一过零区间，`crossing.checks` 记录逐轮包含关系。[window](window.json) 记录峰高导数、热增量与潜热的共同窗口及偏导界。更窄窗口的保证由[共同温度的推论](../../../../manuscript/theory/finite-t-excess-balance.md#44-所有纵场共用一个温度时的最优保证)计算。
- [lower](lower.json) 保存 $[.395,.3975]$ 上的参照值和中段分区。[cool](cool.json)、[warm](warm.json)、[ice](ice.json) 分别处理较低温、较高温和极低温。`ice` 的 `P_max`、`abs_Q_max` 仅是该低温段的上界。
- [join](join.json) 检查温度接缝和参照值，再细分两峰中间的温度片。`minimum_separation` 是足够的下界，未求峰温差的精确下确界。[across](across.json) 在两个全局峰之间检查是否回到零温光子跳幅。`at136` 和 `at142` 是两端的光子热增量，`Tzero` 是片内过零温度的外包，`below` 是直接比较的负上界。

## 复算

项目根目录用 PowerShell。运行记录有基线提交、实际源码及输入文件 SHA-256、解释器版本与模型参数。各程序读取仓库中已保存的上游输入，向新目录输出供比较的复算结果。重新验证上游可另按零温、远场目录的步骤运行。无需改写原记录。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = Join-Path 'tmp' ('verify-excess-' + [guid]::NewGuid().ToString('N'))
foreach ($name in 'mid','cold','optimum','drift','window','lower','cool','warm','ice','join','across') {
    & $py "code/src/ft_tc_excess_$name.py" --output "$out/$name.json"
    if ($LASTEXITCODE -ne 0) { throw $name }
}
~~~

[公共算法](../../../../code/src/ft_tc_excess_near.py)没有单独的命令行入口。只对计算字段作数值比较，代码提交号会随复算版本改变。所有计算均无随机输入。
