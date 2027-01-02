# 三种量子腔读数的有限环判别

[推导、假设、误判对照和预算表](../../../../manuscript/theory/finite-t-descent-vote.md)

| 生成脚本 | 输出与审计位置 |
|---|---|
| [场积分](../../../../code/src/ft_tc_descent_vote_field.py) | [kernel.json](kernel.json) 读取[两温参考](../size/low.json)和[整数迹](../../2027-01-02-ft-tc-crossing/moments/traces/)，另算中间温度的全场符号。每个 `values` 条目按 `unit` 倍数存该场小区间的作用量上下端 |
| [自旋谱矩](../../../../code/src/ft_tc_descent_vote_modes.py) | [modes.json](modes.json) 中每个 `bands` 条目存两个端点的能量上界、整个区间的第一矩下界和第三矩上界 |
| [两温分类](../../../../code/src/ft_tc_descent_vote.py) | [votes.json](votes.json) 的 `cases` 按正向、负向两温存预算，`coarse` 为按对合并积分区间后的复查，`frozen` 保留未按耦合误差调权的对照，`negative_control` 检验第三温度上同一装置的误判 |
| [三温检查](../../../../code/src/ft_tc_descent_vote_transfer.py) | [transfer.json](transfer.json) 逐一检查三处已知符号和直接中位数。这里 `coarse` 为合并倍数，1 对应原始网格 |
| [零温及场积分细化](../../../../code/src/ft_tc_descent_vote_detail.py) | [detail.json](detail.json) 中 `cold` 为新的零温外包，`trials` 并列原、新基准和两级细分，`common` 是同样环长和误差设置的三温结果 |

`budget=null` 或缺少 `shots` 表示未得到充分预算。各脚本的 `passed` 标志表示计算和内部一致性检查完成，未要求所有对照都能判别。带权判读的 `classify` 只读取样本、门限和权重。三个温度的预算次序见 `order` 及各条记录的 `T`。

## 复算

基线提交 `d936428c0795e8f384e37cf65675fd0e4776bb53` 加本次脚本。输出记录实际代码及输入的 SHA-256、Python 版本、模型常数和参数。无随机抽样，`seed=null`。本次使用 Python 3.12.13 单进程、单线程，独立诊断使用 NumPy 2.5.3 和 SciPy 1.18.1。权重和指数倾斜参数可由浮点对数提出，最终由存档的十进制有向舍入运算验证。脚本不覆盖既有输出。以下命令在仓库根目录执行，使用新的临时输出目录，以仓库中已核验的上游记录作为各步输入。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/descent-vote-replay'
& $py -B -X utf8 code/src/ft_tc_descent_vote_field.py --output "$out/kernel.json"
& $py -B -X utf8 code/src/ft_tc_descent_vote_modes.py --output "$out/modes.json"
& $py -B -X utf8 code/src/ft_tc_descent_vote.py --output "$out/votes.json"
& $py -B -X utf8 code/src/ft_tc_descent_vote_transfer.py --output "$out/transfer.json"
& $py -B -X utf8 code/src/ft_tc_descent_vote_detail.py --output "$out/detail.json"
& $py -B -X utf8 -m unittest discover -s code/tests -p test_ft_tc_descent_vote.py -v
```

[专项测试](../../../../code/tests/test_ft_tc_descent_vote.py)用七站完整对角化核对两个谱矩及非零频率响应，用七、八站压强夹区独立检查场积分节点。另用对称基复查九、十站冷态能量、用独立积分检查自由桥的解析尾，从存档质量重新计算两个方向的误差预算。另以 NumPy 和 SciPy 对关键设置的耦合与增益端点独立做中点积分，复查质量上、下界方向。中点积分仅作诊断。跨提交复算时 `base` 随当前 HEAD 改变，应分别检查代码、输入摘要和数值字段。


## 存档校验

| 文件 | SHA-256 |
|---|---|
| kernel.json | `9f4239129b51319b483a5e712b4fc78e74b5dbc0ffd3eff02ac37e90a84212dc` |
| modes.json | `6ca1437c601ce77c715963820c3b57c6b48848a43ef5b33af01ae0c415592e93` |
| votes.json | `088464fcfeef7bc05fa2744dca2bc28fee218e753e8149dbfd22d2d360cb7d5e` |
| transfer.json | `77e80e0897162a6d075bb51e97461c3878178af4451ab334332bc70ff725df4e` |
| detail.json | `5e73e14ebc1a7db47ff192c0d754ac68e59b8b444098eab3f001d3341e988e23` |
| test_ft_tc_descent_vote.py | `80866a64ebd7d3faff690d0d65cfbfa3bd00960945cbea7d442f9655fe79b4d5` |
