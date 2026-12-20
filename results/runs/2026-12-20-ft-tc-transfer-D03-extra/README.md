# Δ=.3 上支边界的补充转移矩阵切片：T=.2455 / .2460（一级侧）与 T=.2485（连续侧）

2026-12-20。按投稿补强计划，在第二个纵场 Δ=.3 上补 2 个一级侧与 1 个连续侧的完整
转移矩阵全区自由能最小化锚点，展示热三临界线两侧的边界"面"不只在一个 Δ 成立。
模型 `J=-0.2, Δ=0.3, ω=1`；`T_upper(.3)=.2470824`。

- 配置：[`code/configs/ft-tc-transfer-D03-extra.json`](../../../code/configs/ft-tc-transfer-D03-extra.json)
  （提交 `84d8492`；offsets/probes 由六阶 Landau 预估选取）。
- 小主机 `qopt-worker`，shallow clone `slice-D03extra-84d8492`，任务
  `QuantumOptics-Transfer-D03extra-84d8492`（slice→precision→report；
  `audit.json`: **passed**，`grid_replay=[]`，`main_field_counts=[549,549,549]`）。

## 结果

| T | 角色 | center（g_equal 或 g_local） | g_local | a4 | 深度 g_local−g_equal | 深度比 | h* | φ_eq | probes（比值） |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| .2455 | 一级侧 | .519642487 | .519643253 | −2.254e-4 | 7.662e-7 | 4136 | .077844 | .037451 | ±5e-8: 265 / 274（resolved） |
| .2460 | 一级侧 | .519619218 | .519619578 | −1.545e-4 | 3.600e-7 | 1332 | .064435 | .031001 | ±3e-8: 109 / 113（resolved） |
| .2485 | 连续侧 | .519503584（=g_local） | .519503584 | +2.044e-4 | — | — | — | 0 | 2e-7: 37.5（resolved）；5e-8: 2.4、1e-7: 9.5（未达 10） |

- 两个一级侧锚点全部 resolved（深度比 1332–4136，两侧探针 109–274）。
- 连续侧 T=.2485 的 onset 锚点为解析 `g_local`：最大探针 +2e-7 resolved（37.5）；
  更小偏移 5e-8/1e-7 低于 10 倍门槛（连续侧信号随偏移减小，该温区 2e-7 已足够）。
- 与既有 Δ=.3 bracket（`T=.246682` 一级侧、`T=.247282` 连续侧，[D030](../2026-12-18-ft-tc-transfer-bracket-D030/README.md)）
  连起来，Δ=.3 一级侧 `g_equal(T)` 锚点为 T=.2455/.2460/.246682（中心从 .519642→.519587），
  连续侧 `g_local` 锚点为 .247282/.2485；`g_equal<g_local` 且深度随 T→T_upper 单调减小
  （7.66e-7 → 3.60e-7 → 4.95e-8）与六阶预测一致（Landau 预测同量级）。

## 文件

`run/T0.245500.json`、`run/T0.246000.json`、`run/T0.248500.json`、`run/calibration.json`、
`run/status.json`、`precision.json`、`audit.json`、`branches.csv`、`landscapes.png`、`runner.log`。
