# 量子环的双温均值与固定温度读出

2027-01-01。基线 `012d6d373903a877e8312bd5668531dc5ca9962d`，新增程序与数据同批提交。周期一维平衡量子 Dicke–Ising 链，$zz$ 交换 $J=-0.2$，$\omega=\hbar=k_B=1$。不截断振子，不使用随机抽样。每条记录的 `base`、`seed`、`hashes` 分别保留版本、空种子和源码及输入 SHA-256。

| 记录 | 目标及读取路径 | 理论依据 |
|---|---|---|
| [means.json](means.json) | `cases → stations → joint / P / Q → exact / drift → designs`。`factor` 是半温窗与前次基准的比值，`best.N` 是每次制备的自旋数充分界，`relative_P` 与 `relative_Q` 是同窗两项相对误差的上限。 | [热平均与割线](../../../../manuscript/theory/finite-t-scaleup-bound.md) |
| [readout.json](readout.json) | `cases → best` 维持原定位次数分配，`repeated` 中分别为每轮三次、五次。`prior_settings` 是不改变原偏移的重算。`best.design` 可以直接传给 [estimate](../../../../code/src/ft_tc_scaleup_bound_shots.py)。 | [单次尾概率和多数检验](../../../../manuscript/theory/finite-t-scaleup-bound-shots.md) |
| 两个文件的 `mode` 字段 | `factor` 是固定质心时保留桥与静态主根的乘数区间，`bad` 和 `pref` 用于补足整轴泄漏与远场。与温窗倍数同名但层级不同。 | [无截断振子的非零频率修正](../../../../manuscript/theory/finite-t-scaleup-bound-modes.md) |

双温均值要求两个温度处的热平均已经精确可知。固定温度的抽样方案只估计相干光子数跳幅，并规定每次独立重复制备的次数。它们采用不同的观测量和误差定义。两种充分界都允许比它们更小的系统实际通过。

## 复算

在工程根目录运行。下列命令只读[上次输入](../../2027-01-01-ft-tc-strong/README.md)，输出到新的临时目录。数值与原文件比较时排除当前 Git 提交号和 Python 版本两个元数据字段。六站整迹、开段矩阵幂和每个设计均在程序内重算。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$src = 'results/runs/2027-01-01-ft-tc-strong'
$check = Join-Path 'tmp' ('scaleup-bound-' + [guid]::NewGuid().ToString('N'))
& $py -B code/src/ft_tc_scaleup_bound.py --input $src --output "$check/means.json"
if ($LASTEXITCODE) { throw 'means' }
& $py -B code/src/ft_tc_scaleup_bound_shots.py --input $src --output "$check/readout.json"
if ($LASTEXITCODE) { throw 'readout' }
& $py -B -m unittest discover -s code/tests -p 'test_ft_tc_scaleup_bound.py'
~~~

[测试](../../../../code/tests/test_ft_tc_scaleup_bound.py)用独立稠密矩阵验证一到四站外邻固定的热迹导数、非零频响应与七站周期环，另用直接积分核验两个井的归一化界。又复核全部正式设计、整数放大、实际回调总数及多数尾预算。小矩阵和积分只作数值诊断，严格性来自说明中的解析条件与区间证书。

## 试算淘汰记录

早期本地 `shots.json` 用重新分配后的样本数同时计算了二项尾比较的两边，未保持原 101 份样本的置信基准。它未通过审查，不用于结论或对照，不随正式数据分发。[正式算法](../../../../code/src/ft_tc_scaleup_bound_shots.py)固定右边为 $B_{101}(0.24)$，左边随分配变化，并有单独的回归测试。
