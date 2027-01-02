# 连接高温连续侧

[推导和适用范围](../../../../manuscript/theory/finite-t-return-hot.md) · [运行程序](../../../../code/src/ft_tc_return_hot.py) · [区间结果](hot.json)

采用本地单进程确定性计算。输入为前批七、八站整数矩、[旧桥段](../../2027-01-02-ft-tc-excess/outer/bridge.json)和[冷端试探下界](../ice/cold.json)。`base` 记录运行时的基线提交，`hashes` 为实际脚本与输入的 SHA-256。运行时检查前批数据的来源以及脚本、输入哈希在运行前后一致。解释器见 `python`，未使用随机数。

`disks` 给出实纵场与复纵场的根隔离、场尾和插值预算。每个 `rows` 元素覆盖一个纵场闭片，`P_max`、`abs_Q_max`、`P0_min` 依次对应光子跳幅上界、潜热绝对值上界和零温跳幅下界。`cold_checks` 为两端各一条四站行列式检验，依次列原点因子次数、细分块数和最大深度。`cells` 覆盖三个温度子段，`ring_margin` 为八站迹排除较大位移的最小剩余量下界。

首次命令的输出为本目录的 hot.json。从仓库根目录复算时使用新路径。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
& $py -B -X utf8 code/src/ft_tc_return_hot.py --output tmp/return-hot/check.json
& $py -B -X utf8 -c "import json; a,b=[json.load(open(p,encoding='utf8')) for p in ('results/runs/2027-01-02-ft-tc-return/hot/hot.json','tmp/return-hot/check.json')]; assert a['passed'] and b['passed'] and all(a[k]==b[k] for k in ('disks','rows','hashes'))"
& $py -B -m unittest discover -s code/tests -p test_ft_tc_return_hot.py
```

三项单测通过，分别与独立零场公式核对二阶、四阶系数，复核切比雪夫归一化与导数，检查完整覆盖和每片的比较余量。
