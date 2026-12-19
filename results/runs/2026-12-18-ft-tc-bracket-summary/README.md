# 七个 Δ 的热三临界线 bracket 汇总（2026-12-18；2026-12-19 加入 Δ=.39）

把**七个 Δ** 的 bracket 汇总为 `(T, Δ)` 热三临界线的数据表与图：
[Δ=.15](../2026-12-18-ft-tc-transfer-bracket-D015/README.md)、
[Δ=.2](../2026-12-19-ft-tc-transfer-bracket-020tight/README.md)（旧 [.2570/.2575](../2026-12-18-ft-tc-transfer-bracket/README.md)）、
[Δ=.25](../2026-12-18-ft-tc-transfer-bracket-D025/README.md)、
[Δ=.30](../2026-12-18-ft-tc-transfer-bracket-D030/README.md)、
[Δ=.35](../2026-12-18-ft-tc-transfer-bracket-D035/README.md)、
[Δ=.38](../2026-12-18-ft-tc-transfer-bracket-D038/README.md)、
[Δ=.39](../2026-12-19-ft-tc-transfer-bracket-D039/README.md)。固定 `J=-0.2, ω=1`。

生成脚本：`code/src/ft_tc_bracket_summary.py`（表）、`code/src/ft_tc_bracket_plot.py`
（图）。数据：`summary.csv`、`summary.json`、`tricritical_line.png`。

## 表：七个 Δ 的 bracket

| Δ | T_upper（零场 a4 根） | 一级侧 T | 连续侧 T | 深度（一级侧） | 跳跃 φ | 最小 probe 比值（低/高） |
|---:|---:|---:|---:|---:|---:|---:|
| .15 | .2524650 | .252265 | .252665 | 5.09e-8（64.1，L=14/15） | .017133 | 13.8 / 15.5 |
| .20 | .2572636 | .25702 | .25728 | 5.10e-8（65.8） | .017759 | 12.2 / 446.4 |
| .25 | .2557267 | .255427 | .255927 | 4.91e-8（64.8） | .018253 | 17.8 / 36.2 |
| .30 | .2470824 | .246682 | .247282 | 4.95e-8（67.8） | .018852 | 18.6 / 43.6 |
| .35 | .2273219 | .226822 | .227522 | 3.13e-8（35.8） | .017468 | 10.2 / 54.3 |
| .38 | .2025477 | .201548 | .202748 | 3.85e-8（49.9） | .018736 | 12.0 / 65.5 |
| .39 | .1870800 | .185371 | .187580 | 4.50e-8（41.7） | .019771 | 12.9 / 59.1 |

- 每个 Δ 的零场 `T_upper`（`a4(T,Δ)=0` 的上支根）都落在各自 bracket `[T_low, T_high]` 内。
- 七条 bracket 的宽度 `2.6e-4–2.2e-3`：Δ=.2 于 2026-12-19 由 `[.2570,.2575]` 收窄到
  `[.25702,.25728]`（一级侧受亚稳 spinodal 随 `a4²` 收缩限制）；Δ=.39 因 `a4` 斜率小更宽。
  一级侧深度信号/诊断 `36–81`（.15 为 L=15）；最小 probe 比低侧 `10.2–19.4`、高侧 `15.5–446`。
- 所有七组 `audit.json` 均为 `passed`、`grid_replay=[]`。
- Δ=.15 的 resolved 来自额外阶数重算：连续侧 L=14（15.5/31/73/147），一级侧 L=15
  （probe 16.9/13.8、depth 64.1）；详见 [Δ=.15 README](../2026-12-18-ft-tc-transfer-bracket-D015/README.md)。
  Δ=.2 的加密见 [020tight README](../2026-12-19-ft-tc-transfer-bracket-020tight/README.md)。
  Δ=.39 的负侧探针 `−1.5e-8` 标 `missing branch`（仅 alternative 窗口给出内部极小），
  正侧与 onset 深度均 resolved；见 [Δ=.39 README](../2026-12-19-ft-tc-transfer-bracket-D039/README.md)。
- **尝试但未纳入的小 Δ 点**：Δ=.05/.10/.12 在
  [`2026-12-19-ft-tc-transfer-bracket-D005/D010/D012`](../2026-12-19-ft-tc-transfer-bracket-D012/README.md)
  本机 L=13 运行：结构 audit passed、深度与六阶预测一致（4.50e-8 等），但被 NLCE Aitken
  窗口差主导（比值仅 0.01–7），更高阶（L≥16）超出稠密 ED 可行范围，故不纳入。

![tricritical line](tricritical_line.png)

图中实线为零场 `a4(T,Δ)=0` 的数值根，竖条为七组 bracket 区间（一级侧 ↔ 连续侧），
圆点为零场 `T_upper`。

## 结论与边界

- **热三临界线在七个 Δ 上被 bracket 定位**：`T_upper(Δ)` 落在各自数值 bracket 内，
  一级侧深度按六阶预测塌缩（`a4` 变号处）。
- 这仍是**数值强支持**（离散网格 + NLCE/转移外推 + 经验诊断），不是严格误差界。
- 未做的：Δ>.4 的重入窄袋 / 切触端点；小 Δ 端（≤.12）因 NLCE 收敛不足未 bracket。
