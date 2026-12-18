# Δ=.15 上支两侧的 bracket 截面：T=.252265 与 T=.252665

## 计算前约定

2026-12-18，承接 [Δ=.2 bracket](../2026-12-18-ft-tc-transfer-bracket/README.md) 与
[Δ=.30 bracket](../2026-12-18-ft-tc-transfer-bracket-D030/README.md)。`J=-.2, ω=1`，
泡利矩阵、`ℏ=k_B=1`、`h=4gφ`。零场四次系数根 `a4(T,Δ=.15)=0` 给出 **`T_upper=.2524650`**。

- 配置：[`ft-tc-transfer-bracket-D015.json`](../../../code/configs/ft-tc-transfer-bracket-D015.json)，
  提交 `371b7d5`。`nlce_lengths=[8..13]`。
- **`T=.252265`（= T_upper − 2e-4，一级侧）**：`center=onset`；六阶预测
  `a4=-1.184e-4`、深度 `5.15e-8`、`h*≈.0322`、`φ≈.0171`；偏移
  `±1e-7, −3e-8, ±1.5e-8, ±1e-8, ±5e-9, +5e-9, 2e-8, 3e-8, 5e-8`；
  probes `−1.5e-8, 0, +1.5e-8`；`decimal_flanks=true`。
- **`T=.252665`（= T_upper + 2e-4，连续侧）**：`center=local`；六阶预测
  `a4=+1.183e-4`；偏移 `−5e-7, −2e-7, −1e-7, −5e-8, 0, 5e-8, 1e-7, 2e-7, 5e-7, 1e-6`；
  probes `1e-7, 2e-7, 5e-7, 1e-6`；`check_residuals=true`。
- 判据、网格、预算同 Δ=.2 bracket。按用户偏好**在本机**并行跑（小主机此时已完成
  Δ=.30 bracket）。

## 状态

本机后台运行 slice → precision → report，输出至 `run/`。结果与审计完成后追加。
