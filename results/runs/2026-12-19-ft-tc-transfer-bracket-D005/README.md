# Δ=0.05 上支两侧 bracket 尝试：T=0.217186 与 T=0.217514（L=13 未分辨）

2026-12-19。尝试把热三临界线的 bracket 向下延伸到更小 Δ；本机完成 slice → precision → report（`audit.json` 结构 `passed`），但在 `nlce_lengths=[8..13]` 下**未分辨**，不纳入七 Δ 汇总表。配置 [`ft-tc-transfer-bracket-D005.json`](../../../code/configs/ft-tc-transfer-bracket-D005.json)（提交 `995bf6c`）。

## 设定

- 零场 `a4(T,Δ)=0.05=0` 的上支根：**`T_upper=0.2173135208`**；`T_low=0.217186`（目标深度 4.5e-8）、`T_high=0.217514`；六阶预测 `a4=-2.19e-4`、`h*=.0254`、`φ=.0148`（`a6=.170`、`g_local=.4300`）。
- 实测：`T_low` 的 onset 深度 main = **4.504e-08**（与六阶预测一致），`a4` low = -2.193e-04、high = 3.437e-04；`φ_onset=0.01477`。

## 分辨诊断（L=13）

| 诊断 | main | resolution | 比值 | resolved |
|---|---:|---:|---:|---|
| onset depth | 4.504e-08 | 1.66e-06 | 0.03 | False |
| low probe -1.5e-08 | — | — | missing branch | — |
| low probe +1.5e-08 | -1.633e-11 | 1.91e-09 | 0.009 | False |
| high probe 1e-07 | -1.634e-11 | 5.18e-10 | 0.03 | False |
| high probe 2e-07 | -6.075e-11 | 9.19e-10 | 0.07 | False |
| high probe 5e-07 | -3.249e-10 | 1.89e-09 | 0.17 | False |
| high probe 1e-06 | -1.100e-09 | 3.08e-09 | 0.36 | False |

## 结论与原因

- 所有诊断都被 **NLCE Aitken 窗口差** 主导（`differences.nlce_window`；例如一级侧正探针 1.69e-9，onset 深度 1.66e-06）；同一 Δ 下正侧探针 main 与六阶预测同量级且符号正确。
- 与 Δ=.15（需要 L=14/15 才 resolved）相比，Δ 越小、温度越低，NLCE 的 Aitken 窗口越大（本量级下比值仅 0.01–7），需要再提高到 L≥16 才可能到 `ratio≥10`；而 `open_total_free_energy` 的稠密 ED 在 L=15（32768 维）已需 32GB 级机器，L=16 稠密矩阵 34GB 不可行，故停止该方向。
- 负侧 `−1.5e-8` 探针在三个窗口中未能都给出内部极小（`missing branch`），未进入判据。
- 该结果作为**方法可行性边界**记录：小 Δ 端的热三临界线定位需要非 NLCE 或更高级的展开。
