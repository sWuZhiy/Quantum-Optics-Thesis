# 两温量子腔的判决窗口

[推导、条件、数值表与失效情形](../../../../manuscript/theory/finite-t-descent-size.md)

| 输入与脚本 | 记录 |
|---|---|
| [原两温基准](../../2027-01-02-ft-tc-return/size/quantum.json)、零温级数和[整数矩](../../2027-01-02-ft-tc-crossing/moments/traces/)，由[第一组脚本](../../../../code/src/ft_tc_descent_size.py)核对基准再换温度和判据 | [windows.json](windows.json)，纵场 $.39$。`designs` 给出配对门限与通过状态。`records` 的 `votes` 以序号索引两层积分 |
| [第二组脚本](../../../../code/src/ft_tc_descent_size_low.py)从整数矩和独立的环基态变分、惯性检验构造锚点，延伸连续场积分区间 | [low.json](low.json)，纵场 $.38$。`cold` 保存零温向量与行列式检查，`records` 的 `layers` 按网格层次保存各判决，`pairs` 按相同序号汇总两温 |

本机单进程，无随机抽样，`seed=null`。Git 基线 `d936428c0795e8f384e37cf65675fd0e4776bb53` 加本轮脚本。`hashes` 记录实际脚本及直接输入的 SHA-256，`python` 和使用时的 `numpy` 记录版本。零温浮点本征向量仅用于选择提议，最终取整数向量和精确瑞利商。检查命令以仓库根为起点，输出指定未使用的临时文件。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
& $py -B -X utf8 code/src/ft_tc_descent_size.py --output tmp/descent-replay/windows.json
& $py -B -X utf8 code/src/ft_tc_descent_size_low.py --output tmp/descent-replay/low.json
& $py -B -X utf8 -m unittest discover -s code/tests -p test_ft_tc_descent_size.py
```

- `minus`、`plus` 的单位为 $10^{-4}$，`gate` 使用实际幅度。`ideal_slack` 为允许增益下无展宽有序读数到最近正确窗口边界的下界。
- `correct`、`wrong`、`total` 依次为正确质量下界、错误质量上界与总质量上界。`majority` 只限制非弃权时的比例，制备次数按所有样本计算。`budget=null` 表示质量未分离或超过次数搜索上限。
- 两温共享窗口，判读函数 `classify` 不读取温度和正确方向。`baseline` 与 `tails` 保留未要求理想幅度通过的对照。`paired` 和 $.38$ 全部方案额外检查理想有序读数位于正确窗口。单元测试用直积基复查八站瑞利商，核对两温的无噪声幅度、标定、质量界和错误率。
