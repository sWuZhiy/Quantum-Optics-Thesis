# 三项相互分开的复核

[推导和各自的前提](../../../../manuscript/theory/finite-t-review-determinant.md) · [计算总索引](../README.md)

- [minors.json](minors.json) 用[全基底整数递推](../../../../code/src/ft_tc_review_minors.py)重构周期热迹，反向检验先前的 [1 至 5 阶子式表](../../2027-01-02-ft-tc-crossing/minors/results/minors.z)。`terms` 为逐阶非零系数个数，`comparisons` 含零系数对应的比较。该步骤没有估计截断误差。
- [corners.json](corners.json) 经[对数坐标顶点检验](../../../../code/src/ft_tc_review_corners.py)重算旧矩形内的高阶项下界。`panels` 逐段保存端点、保留项和扣除后的结果。系数、`net`、`minimum_lower` 和 `discarded` 均以 `scale` 为分母。`minimum_index` 从零计数。适用范围是四次项非负的转向点。用[另一种余项估计](../tail/README.md)所得常数依赖原保留项下界，不能混合引用。
- [quartic.json](quartic.json) 的[翻转路径计算](../../../../code/src/ft_tc_review_quartic.py)重新求四次项。`segments` 为细分后的各片，`crossing` 记录变号片内两点的温度根、四次项及交点夹区。使用[独立二次响应](../cold/README.md)约束温度轨迹，四次核仍用项目既有区间实现。原矩形只提供候选范围。

从仓库根目录执行。前两条和后两条可分开运行。保留临时目录在仓库内，以便记录输入的相对路径。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = Join-Path 'tmp' ('verify-review-' + [guid]::NewGuid().ToString('N'))
& $py code/src/ft_tc_review_minors.py --output "$out/minors.json"
& $py code/src/ft_tc_review_corners.py --input "$out/minors.json" --output "$out/corners.json"
& $py code/src/ft_tc_review_cold.py --output "$out/cold.json"
& $py code/src/ft_tc_review_quartic.py --cold "$out/cold.json" --output "$out/quartic.json"
~~~
