# 六个 Δ 的热三临界线 bracket 汇总（2026-12-18）

把**六个 Δ** 的 bracket 汇总为 `(T, Δ)` 热三临界线的数据表与图：
[Δ=.15](../2026-12-18-ft-tc-transfer-bracket-D015/README.md)、
[Δ=.2](../2026-12-18-ft-tc-transfer-bracket/README.md)、
[Δ=.25](../2026-12-18-ft-tc-transfer-bracket-D025/README.md)、
[Δ=.30](../2026-12-18-ft-tc-transfer-bracket-D030/README.md)、
[Δ=.35](../2026-12-18-ft-tc-transfer-bracket-D035/README.md)、
[Δ=.38](../2026-12-18-ft-tc-transfer-bracket-D038/README.md)。固定 `J=-0.2, ω=1`。

生成脚本：`code/src/ft_tc_bracket_summary.py`（表）、`code/src/ft_tc_bracket_plot.py`
（图）。数据：`summary.csv`、`summary.json`、`tricritical_line.png`。

## 表：六个 Δ 的 bracket

| Δ | T_upper（零场 a4 根） | 一级侧 T | 连续侧 T | 深度（一级侧） | 跳跃 φ | 最小 probe 比值 |
|---:|---:|---:|---:|---:|---:|---:|
| .15 | .2524650 | .252265 | .252665 | 5.09e-8（64.1，L=14/15） | .017133 | 13.8 |
| .20 | .2572636 | .2570 | .2575 | 5.97e-8（81.2） | .018451 | 19.4 |
| .25 | .2557267 | .255427 | .255927 | 4.91e-8（64.8） | .018253 | 17.8 |
| .30 | .2470824 | .246682 | .247282 | 4.95e-8（67.8） | .018852 | 18.6 |
| .35 | .2273219 | .226822 | .227522 | 3.13e-8（35.8） | .017468 | 10.2 |
| .38 | .2025477 | .201548 | .202748 | 3.85e-8（49.9） | .018736 | 12.0 |

- 每个 Δ 的零场 `T_upper`（`a4(T,Δ)=0`）都落在各自 bracket `[T_low, T_high]` 内。
- 六条 bracket 的宽度 `4.0e-4–1.2e-3`；一级侧深度信号/诊断 `36–81`（.15 为 64.1，L=15），最小 probe 比 `10.2–19.4`。
- 所有六组的 `audit.json` 均为 `passed`、`grid_replay=[]`。
- Δ=.15 的 resolved 来自额外阶数重算：连续侧 L=14（比值 15.5/31/73/147），一级侧 L=15（probe 16.9/13.8、depth 64.1）；详见 [Δ=.15 README](../2026-12-18-ft-tc-transfer-bracket-D015/README.md)。其余五 Δ 用 L=13 即 resolved。

![tricritical line](tricritical_line.png)

图中实线为零场 `a4(T,Δ)=0` 的数值根，竖条为六组 bracket 区间（一级侧 ↔ 连续侧），
圆点为零场 `T_upper`。

## 结论与边界

- **热三临界线在六个 Δ 上被 bracket 定位**：`T_upper(Δ)` 落在各自数值 bracket 内，
  一级侧深度按六阶预测塌缩（`a4` 变号处）。
- 这仍是**数值强支持**（离散网格 + NLCE/转移外推 + 经验诊断），不是严格误差界。
- 未做的：Δ>.4 的重入区 / 切触端点；独立方法（SSE/MPS）。
