# Δ=.25 上支两侧的 bracket 截面：T=.255427 与 T=.255927

## 计算前约定

2026-12-18，承接 [Δ=.2](../2026-12-18-ft-tc-transfer-bracket/README.md)、
[Δ=.30](../2026-12-18-ft-tc-transfer-bracket-D030/README.md)、
[Δ=.15](../2026-12-18-ft-tc-transfer-bracket-D015/README.md)。`J=-.2, ω=1`，
泡利矩阵、`ℏ=k_B=1`、`h=4gφ`。零场四次系数根 `a4(T,Δ=.25)=0` 给出
**`T_upper=.2557267`**。

- 配置：[`ft-tc-transfer-bracket-D025.json`](../../../code/configs/ft-tc-transfer-bracket-D025.json)，
  提交 `0210284`。`nlce_lengths=[8..13]`。
- **`T=.255427`（= T_upper − 3e-4，一级侧）**：`center=onset`；六阶预测
  `a4=-7.04e-5`、深度 `4.91e-8`、`h*≈.0368`、`φ≈.0182`；偏移
  `±1e-7, −3e-8, ±1.5e-8, ±1e-8, ±5e-9, +5e-9, 2e-8, 3e-8, 5e-8`；
  probes `−1.5e-8, 0, +1.5e-8`；`decimal_flanks=true`。
- **`T=.255927`（= T_upper + 2e-4，连续侧）**：`center=local`；六阶预测
  `a4=+4.71e-5`；偏移 `−5e-7, −2e-7, −1e-7, −5e-8, 0, 5e-8, 1e-7, 2e-7, 5e-7, 1e-6`；
  probes `1e-7, 2e-7, 5e-7, 1e-6`；`check_residuals=true`。
- 判据、网格、预算同 Δ=.2 bracket。在**小主机**运行（提交 `0210284` 的 shallow clone
  `bracket-D025-0210284`），一次性计划任务 `QuantumOptics-Bracket-D025-0210284`，
  输出 `results/bracket-D025/run`，顺序 slice → precision → report。

## 状态

小主机任务 20:30 启动，校准已通过。结果与审计完成后追加。
