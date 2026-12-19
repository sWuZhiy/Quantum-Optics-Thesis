# Δ=0.10 上支两侧 bracket 尝试：T=0.240264 与 T=0.240618（L=13 未分辨）

2026-12-19。尝试把热三临界线的 bracket 向下延伸到更小 Δ；本机完成 slice → precision → report（`audit.json` 结构 `passed`），但在 `nlce_lengths=[8..13]` 下**未分辨**，不纳入七 Δ 汇总表。配置 [`ft-tc-transfer-bracket-D010.json`](../../../code/configs/ft-tc-transfer-bracket-D010.json)（提交 `995bf6c`）。

## 设定

- 零场 `a4(T,Δ)=0.10=0` 的上支根：**`T_upper=0.2404178531`**；`T_low=0.240264`（目标深度 4.5e-8）、`T_high=0.240618`；六阶预测 `a4=-1.51e-4`、`h*=.0284`、`φ=.0157`（`a6=.0936`、`g_local=.4522`）。
- 实测：`T_low` 的 onset 深度 main = **4.499e-08**（与六阶预测一致），`a4` low = -1.509e-04、high = 1.959e-04；`φ_onset=0.01572`。

## 分辨诊断（L=13）

| 诊断 | main | resolution | 比值 | resolved |
|---|---:|---:|---:|---|
| onset depth | 4.499e-08 | 2.28e-07 | 0.20 | False |
| low probe -1.5e-08 | — | — | missing branch | — |
| low probe +1.5e-08 | -1.754e-11 | 2.83e-10 | 0.062 | False |
| high probe 1e-07 | -2.045e-11 | 8.59e-11 | 0.24 | False |
| high probe 2e-07 | -7.458e-11 | 1.55e-10 | 0.48 | False |
| high probe 5e-07 | -3.869e-10 | 3.07e-10 | 1.26 | False |
| high probe 1e-06 | -1.280e-09 | 4.87e-10 | 2.63 | False |

## 结论与原因

- 所有诊断都被 **NLCE Aitken 窗口差** 主导（`differences.nlce_window`；例如一级侧正探针 2.83e-10，onset 深度 2.28e-07）；同一 Δ 下正侧探针 main 与六阶预测同量级且符号正确。
- 与 Δ=.15（需要 L=14/15 才 resolved）相比，Δ 越小、温度越低，NLCE 的 Aitken 窗口越大（本量级下比值仅 0.01–7），需要再提高到 L≥16 才可能到 `ratio≥10`；而 `open_total_free_energy` 的稠密 ED 在 L=15（32768 维）已需 32GB 级机器，L=16 稠密矩阵 34GB 不可行，故停止该方向。
- 负侧 `−1.5e-8` 探针在三个窗口中未能都给出内部极小（`missing branch`），未进入判据。
- 该结果作为**方法可行性边界**记录：小 Δ 端的热三临界线定位需要非 NLCE 或更高级的展开。
