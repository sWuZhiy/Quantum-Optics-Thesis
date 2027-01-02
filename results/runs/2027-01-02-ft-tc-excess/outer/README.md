# 连续纵场的大位移和高温检验

[方法与覆盖范围](../../../../manuscript/theory/finite-t-excess-outer.md) · [原有的高温和端点数据](../../2027-01-02-ft-tc-crossing/strip/README.md)

本批均为确定性单进程计算。记录包含运行基线、项目代码与数据输入的 SHA-256、解释器版本、模型参数及空随机种子。压缩节点按 60 位定点整数保存。复算时 gzip 时间戳、输出相对路径和提交号可能发生变化，可比较解压后内容和相应数值字段。

- [far](far.json) 和 [hot](hot.json) 在原区间下方检验最接近候选过零点的一段。前者重新计算两端的曲率余量。左端使用[新网格](grid.json)，右端加载 [原始网格](../../2027-01-02-ft-tc-crossing/strip/low/status.json)，不复用原始下界。
- [ring395](ring395.json) 和 [ring390](ring390.json) 的 `checks` 中每端的 `rows` 为五站环差分，`gap` 为扣除全部误差、除去一个场平方因子后的下界。`outer` 为三站环的剩余场区间，终点以上用算符范数。[.395](d395/grid.json) 和 [.39](d390/grid.json) 为对应网格。[tail395](tail395.json) 对较小的温区另用舒尔补复核。最初尝试以舒尔补单独接三站环，在低温和较低纵场有未决小区间，故不把该方法外推。
- [bridge](bridge.json) 逐格补验 $F<0$ 时的尾部，`adjustment` 是为四阶负项预留的修正。[heat](heat.json) 使用[九锚点网格](heatgrid.json)，全温度上端使用缩放场。精确零场的三临界条件没有用于代替大场平衡比较。

从仓库根目录复算。以下输出路径须在仓库内且从未使用。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = Join-Path 'tmp' ('far-' + [guid]::NewGuid().ToString('N'))
& $py code/src/ft_tc_excess_outer_grid.py --output $out
& $py code/src/ft_tc_excess_outer_hot.py --output "$out/hot.json"
& $py code/src/ft_tc_excess_outer_far.py --output "$out/far.json"
& $py code/src/ft_tc_excess_outer_grid.py --label 0.395 --output "$out/d395"
& $py code/src/ft_tc_excess_outer_grid.py --label 0.39 --output "$out/d390"
& $py code/src/ft_tc_excess_outer_extend.py --delta .395 .3975 --cut .03 --split .5 --stop .875 --output "$out/tail395.json"
& $py code/src/ft_tc_excess_outer_ring.py --delta .395 .3975 --cut .03 --split .7 --output "$out/ring395.json"
& $py code/src/ft_tc_excess_outer_ring.py --delta .39 .395 --cut .06 --split .7 --output "$out/ring390.json"
& $py code/src/ft_tc_excess_outer_bridge.py --output "$out/bridge.json"
& $py code/src/ft_tc_excess_outer_heatgrid.py --output $out
& $py code/src/ft_tc_excess_outer_heat.py --output "$out/heat.json"
& $py -m unittest discover -s code/tests -p test_ft_tc_excess_outer.py
~~~
