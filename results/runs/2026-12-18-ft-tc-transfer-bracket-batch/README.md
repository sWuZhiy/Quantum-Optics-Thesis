# Δ=.25 / .35 / .38 上支 bracket：单任务顺序批处理

2026-12-18。按用户要求把“逐个 Δ 单独起任务”合并为一个顺序批处理任务（同一
scheduled task 里依次 slice → precision → report 三个 Δ）。此前已用单独任务完成的
Δ=.2 与 Δ=.30 不受影响；Δ=.15 已本机跑出但未分辨。原 Δ=.25 的独立任务已按用户
指示终止（`QuantumOptics-Bracket-D025-0210284`，已注销，未产出完整结果），改由本批
重新执行。

## 配置与设计

公共判据/网格/预算同 [Δ=.2 bracket](../2026-12-18-ft-tc-transfer-bracket/README.md)：
`nlce_lengths=[8..13]`、`diagnostic_floor_D=1e-12`、`min_ratio=10`、112+64 网格、
`max_wall_seconds=3600`。每个 Δ 用零场 `a4(T,Δ)=0` 的根 `T_upper` 定位，两侧各取一点：

| Δ | `T_upper` | 一级侧 T（−dT） | 连续侧 T（+dT） | 配置 |
|---:|---:|---:|---:|---|
| .25 | .2557267 | .255427 (−3e-4，d≈4.9e-8) | .255927 (+2e-4，a4=+4.7e-5) | `ft-tc-transfer-bracket-D025.json` |
| .35 | .2273219 | .226822 (−5e-4，d≈3.1e-8) | .227522 (+2e-4，a4=+1.5e-5) | `ft-tc-transfer-bracket-D035.json` |
| .38 | .2025477 | .201548 (−1e-3，d≈3.9e-8) | .202748 (+2e-4，a4=+7.4e-6) | `ft-tc-transfer-bracket-D038.json` |

一级侧 offsets `±1e-7, −3e-8, ±1.5e-8, ±1e-8, ±5e-9, +5e-9, 2e-8, 3e-8, 5e-8`，
probes `−1e-8, 0, +1e-8`（Δ=.35/.38 的深度更小，探针取 ±1e-8）；连续侧 offsets
`−5e-7…1e-6`，probes `1e-7, 2e-7, 5e-7, 1e-6`。六阶预测（深度、h*、φ、flank D）
见各配置生成时的计算（T_upper 由 `infinite_coefficients` 的根给出）。

## 运行方式

- 通用顺序批处理脚本：`code/run-ft-tc-bracket-batch.ps1`（`-Configs` 列表；对每个
  config 跑 slice → precision → report，输出 `results/<config 去掉前缀>/run`）。
- 提交 `b5f8332` 的 shallow clone 部署到 worker
  `D:\quantum-optics-setup\bracket-batch-b5f8332`；一次性计划任务
  `QuantumOptics-Bracket-Batch-b5f8332`（PT0S 无时限）按 D025 → D035 → D038 顺序跑。
- 之前 Δ=.25 的独立试跑（`bracket-D025-0210284`）已停并注销。

## 状态

任务已启动（D025 的 calibration 已通过），三批结果待回传审计后追加。
