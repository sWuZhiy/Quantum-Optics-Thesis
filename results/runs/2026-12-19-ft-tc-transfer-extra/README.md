# Δ=.2 主截面一级边界的补充转移矩阵锚点：T=.2475 / .2525 / .256

2026-12-19。按投稿补强计划：把 Δ=.2 一级侧 `g_equal(T)` 从 5 个锚点加密到 8 个，
每个温度做完整的空间无限转移矩阵全域自由能最小化（`center=onset`）、固定 g 的 probes、
转移三窗口、NLCE（L=8..13）与 45 位 Decimal 复核。

- 配置：[`code/configs/ft-tc-transfer-extra.json`](../../../code/configs/ft-tc-transfer-extra.json)
  （提交 `4a91db2`；offsets/probes 大小按六阶 Landau 预估选取：±3e-6 / ±2e-6 / ±2e-7）。
- 小主机 `qopt-worker`，shallow clone `slice-extra-4a91db2`，
  任务 `QuantumOptics-Transfer-Extra-4a91db2`（slice→precision→report；`audit.json`: **passed**，
  `grid_replay=[]`，`main_field_counts=[521,621,545]`）。

## 结果（全部 resolved）

| T | g_equal（center） | g_local | a4 | 一级侧深度 g_local−g_equal | 深度比值 | h* | φ_eq | probes（−/+） | probe 比值 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .2475 | .489283630 | .489362533 | −3.607e-3 | 7.890e-5 | 1.55e5 | .216670 | .11071 | +1.488e-7 / −1.517e-7 | 5911 / 5819 |
| .2525 | .489031279 | .489050450 | −1.767e-3 | 1.917e-5 | 3.11e4 | .152514 | .07797 | +4.834e-8 / −5.097e-8 | 3291 / 3125 |
| .2560 | .488861727 | .488863094 | −4.694e-4 | 1.367e-6 | 2006 | .078986 | .04039 | +1.281e-9 / −1.380e-9 | 311 / 291 |

- 三个温度的 onset 深度与两侧探针全部 `resolved`（`ratio ≫ 10`）；偏差量级与六阶预测一致
  （例如 T=.2475 预测深度 7.81e-5 vs 实测 7.89e-5；probe ±3e-6 预测 ±1.5e-7 vs 实测 ±1.5e-7）。
- 与既有有限环锚点一致：T=.2475 的 N=12 `g_equal=.489283796`（与 transfer 差 1.7e-7），
  N12 φ=.110683；T=.2525 N=12 `g=.489031544`（差 2.6e-7），φ=.077937；
  T=.256 无 ED 锚点（新填补）。
- 至此 Δ=.2 一级侧的 transfer 等能边界锚点为 **T=.245, .2475, .250, .2525, .255, .256, .2565, .25702**
  共 8 个温度，与 N=12 ED 锚点（.245/.2475/.250/.2525/.255）互为校验；图 1（右）与图 2 已用这些锚点更新。

## 文件

- `run/T0.247500.json`、`run/T0.252500.json`、`run/T0.256000.json`、`run/calibration.json`、
  `run/status.json`、`precision.json`、`audit.json`、`branches.csv`、`landscapes.png`、`runner.log`。
- 复现：`python code/src/ft_tc_transfer_slice.py --config code/configs/ft-tc-transfer-extra.json --output results/extra/run`，
  随后 `ft_tc_transfer_precision.py --run results/extra/run` 与 `ft_tc_transfer_report.py --run results/extra/run`。
