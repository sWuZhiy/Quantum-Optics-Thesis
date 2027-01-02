# 低纵场的冷端复核

[推导与适用范围](../../../../manuscript/theory/finite-t-return-ice.md)给出各项不等式。使用 [ft_tc_return_ice.py](../../../../code/src/ft_tc_return_ice.py) 于本机单进程运行，纵场等分 200 片，未使用随机抽样。首轮采用下方的 `--generate`，将两个文件写入本目录。

- [cold.json](cold.json) 的 `base` 是运行时仓库基线，`hashes` 是实际脚本和输入的 SHA-256。版本见 `python` 和 `numpy`，`seed` 为 null。开头和结束时核对哈希一致。
- [trials.jsonl.gz](trials.jsonl.gz) 每行保存片号、七站八条试探向量的整数分子、六站基态端点和激发阈值的提议。向量公分母为 `frame_scale`，基态提议单位为 $10^{-15}$，激发提议单位为 $10^{-6}$。提议本身不作为能级证明。
- `uniform` 记录所有片共用的移位激发、行列式检验和热权重余量。`rows` 按纵场升序，`delta` 为闭区间，`edge` 为严格场界，`P_max` 和 `abs_Q_max` 为向上取整的读数上界。`gain_min` 是试探下界超过零场增益的最小余量下界。`trial.gram` 除以 `frame_scale` 的平方后才是实际绝对行和。`trial.thermal` 是该片所有逆温分段的最小热平衡余量下界。
- 每片 `checks` 依次列出纵场左右端的行列式检验，每端先列六站竞争场，再列四站测熵区间和三段远场。三元数组依次为零点因子次数、区间块数、最大二分深度。

已从存档提议独立重放全部 200 片，`uniform`、`rows` 和 `hashes` 与首次输出逐项相同。五项单测另用未分块的六站矩阵检查能级数，直接按自旋和翻转边重算七站瑞利商，并检验拒绝重复向量与错误基态提议。

在仓库根目录用 PowerShell 复核存档输入，输出取未使用过的路径。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$src = 'code/src/ft_tc_return_ice.py'
$ice = 'results/runs/2027-01-02-ft-tc-return/ice'
& $py -B -X utf8 $src --proposals "$ice/trials.jsonl.gz" --output tmp/return-ice/replay.json
& $py -B -X utf8 -c "import json; a,b=[json.load(open(p,encoding='utf8')) for p in ('$ice/cold.json','tmp/return-ice/replay.json')]; assert a['passed'] and b['passed'] and all(a[k]==b[k] for k in ('uniform','rows','hashes'))"
& $py -B -m unittest discover -s code/tests -p test_ft_tc_return_ice.py
```

如需重新生成试探输入，可在新目录运行下方命令。不同线性代数库可能给简并子空间选择不同向量，gzip 头也随运行变化。复核时应优先使用存档输入。

```powershell
& $py -B -X utf8 $src --generate --proposals tmp/return-ice/new/trials.jsonl.gz --output tmp/return-ice/new/cold.json
```
