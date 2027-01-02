# 无限链的零温共存基准

[推导与覆盖范围](../../../../manuscript/theory/finite-t-excess-zero.md) · [计算脚本](../../../../code/src/ft_tc_excess_zero.py) · [输出](zero.json) · [独立测试](../../../../code/tests/test_ft_tc_excess_zero.py)

固定 $J=-0.2$、$\omega=\hbar=k_B=1$，同一纵场每次重新选择零温共存耦合。使用单进程整数区间及有理运算，无随机输入。记录中的 `base` 为运行时 Git 提交，`hashes` 给出脚本、依赖及[旧外包表](../../2027-01-02-ft-tc-review/peaks/baseline.json)的 SHA-256。旧表用于事后核对。复算请在仓库根目录选择新路径。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = Join-Path 'tmp' ('zero-' + [guid]::NewGuid().ToString('N'))
& $py code/src/ft_tc_excess_zero.py --output "$out/zero.json"
& $py -m unittest discover -s code/tests -p test_ft_tc_excess_zero.py
~~~

- `rows` 保存指定纵场的 $x_c,M,P_0$ 夹区及 $R$ 的前十个系数。`check` 以相邻周期环对照有理场点处的压强。复算比较区间字段时保留十进制字符串的有效位。
- `majorant` 为复参数收敛界。`singleton` 是单站奇次系数乘上半径相应次幂后的上界，`slack` 为总尾归纳的不等式裕量。
- `strips` 逐段保存全场覆盖。`band` 和 `focus` 在关心的两个子区间重新求界。`dP0` 是对纵场的一阶全导数，`curvature` 是 $R_{xx}$ 在内部场区的范围。`far` 的 `four_spin` 依次给出行列式在零点的阶数、排除正根的分段数及递归深度。
- 本表只处理 $T=0$。判定有限温度的热增量还须联合独立的正温共存解。
