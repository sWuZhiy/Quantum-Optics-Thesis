# 双模三能级热跃迁对照

[模型、推导和论证范围](../../../../manuscript/theory/finite-t-excess-lambda.md) · [计算表](verified.json) · [程序](../../../../code/src/ft_tc_excess_lambda.py) · [单元测试](../../../../code/tests/test_ft_tc_excess_lambda.py)

确定性复算，无随机输入。原始文献为 [Hayn 与 Brandes，Phys. Rev. E 95, 012153](https://doi.org/10.1103/PhysRevE.95.012153)。使用预印本式 (6) 及图 8 的参数，固定第二模式的耦合，逐温改变第一模式的耦合。数值由本项目计算。归档表记录运行前的 Git 提交、源文件及区间运算模块的 SHA-256、参数和解释器。由仓库根目录执行，取新的文件名。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = Join-Path 'tmp' ('lambda-' + [guid]::NewGuid().ToString('N') + '.json')
& $py code/src/ft_tc_excess_lambda.py --output $out
& $py -m unittest discover -s code/tests -p test_ft_tc_excess_lambda.py
~~~

- `orientation.cover` 的 55 行为逆温变量的左右端、判值或判导数和符号。`roots` 依 $k$ 升序排列，故高温根在前。
- `peaks` 中 `P` 是第一模式光子密度跳幅，`heat` 是正常相进入超辐射相时的放热量。`ends` 含导数零点两侧的共存解及温度导数。各端点的函数值用于比较下界，不能由此直接当作峰高的上下界。
- `panels` 按温度从低到高排列。两端共 388 片 `heights` 给出温区、正场平方上界和两种峰高的上界。中间 512 片 `curvature` 给出温区、正场平方夹区和两个二阶温度导数的上界。这里的场平方是 $x=(2g_1y_1)^2$。复算时浮点试探场的末位可能因平台而异，判定仅依赖最后的区间符号。
