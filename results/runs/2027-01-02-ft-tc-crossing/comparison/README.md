# 对照模型的根数

[公式、参数与证明](../../../../manuscript/theory/finite-t-crossing-comparison.md) · [文献及改参说明](../../../../literature/reading-list.md#三临界点与热相界转向的先例)

均为确定性计算。纵场、耦合及其他模型参数的含义依上文的各自约定。`base` 是本轮开发前的 Git 版本，`hashes` 锁定实际脚本与输入。`seed=null`。第一次引入 `four` 的调参由本项目完成。

| 记录 | 如何判读 |
|---|---|
| [curves](curves.json) | `chain`、`spin_one`、`four` 各项包含 $B_+$、$B_-$、$\Lambda$、$Q/P^2$ 的外包。`original_alpha_T` 检查原对照模型是否恰好满足双条件 |
| [triple](triple.json) | `one` 取 $r=1.13$，`four` 取 $d=0.0072$。两种模型各取两个固定 $m$。每个给出三个相邻全局根、有序态场和带符号热量 |
| [count](count.json) | 同四个截面。`cold` 补经典截面上较远的低温根。`count` 统计全部 $T>0$ 的正常态与有序态相界，未包括非零极小之间的交换 |

以下命令在仓库根目录执行，结果放入新的测试目录。两项输入分别取前次交点和四能级核对记录。三项输出有依赖关系，请按顺序运行。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$R = 'tmp/recheck-comparison'
New-Item -ItemType Directory -Path $R -ErrorAction Stop
& $py code/src/ft_tc_crossing_comparison.py --fold results/runs/2027-01-01-ft-tc-scaleup/field/fold.json --he results/runs/2027-01-01-ft-tc-peaks/he.json --output $R/curves.json
& $py code/src/ft_tc_crossing_triple.py --curves $R/curves.json --output $R/triple.json
& $py code/src/ft_tc_crossing_count.py --triple $R/triple.json --output $R/count.json
~~~
