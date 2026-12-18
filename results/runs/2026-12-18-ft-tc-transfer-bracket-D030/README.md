# Δ=.30 上支两侧的 bracket 截面：T=.246682 与 T=.247282

## 计算前约定

2026-12-18，承接 [Δ=.2 主截面 bracket](../2026-12-18-ft-tc-transfer-bracket/README.md)
与[上支代表点](../2026-12-15-ft-tc-upperbranch-upgrade/README.md)。`J=-.2, ω=1`，
泡利矩阵、`ℏ=k_B=1`、`h=4gφ`。以零场四次系数根定位上支：
`a4(T,Δ=.3)=0` 的根为 **`T_upper=.2470823721`**（再核对与 `T_upper(Δ=.3)` 表一致）；
本批在根两侧各取一点，检验“热三临界线”在第二个 Δ 上的位置：

- 配置：[`ft-tc-transfer-bracket-D030.json`](../../../code/configs/ft-tc-transfer-bracket-D030.json)，
  提交 `927be34`。`nlce_lengths=[8..13]`（同上批）。
- **`T=.246682`（= T_upper − 4e-4，一级侧）**：`center=onset`；六阶预测
  `a4=-5.73e-5`、深度 `4.95e-8`、`h*≈.0393`、`φ≈.0189`；偏移
  `±1e-7, −3e-8, ±1.5e-8, ±1e-8, ±5e-9, +5e-9, 2e-8, 3e-8, 5e-8`；probes
  `−1.5e-8, 0, +1.5e-8`；`decimal_flanks=true`。
- **`T=.247282`（= T_upper + 2e-4，连续侧）**：`center=local`（解析 `g_local`）；
  六阶预测 `a4=+2.87e-5`；偏移 `−5e-7, −2e-7, −1e-7, −5e-8, 0, 5e-8, 1e-7, 2e-7, 5e-7, 1e-6`；
  probes `1e-7, 2e-7, 5e-7, 1e-6`；`check_residuals=true`。
- 判据、网格与预算同 [Δ=.2 bracket](../2026-12-18-ft-tc-transfer-bracket/README.md)：
  112+64 网格、三组窗口/搜索、可解基准校准、`diagnostic_floor_D=1e-12`、`min_ratio=10`。
- 运行放在小主机 `qopt-worker` 上（按用户偏好），工作副本为提交 `927be34` 的
  shallow clone（含 `.git`，worker 已用 conda-forge 安装 git 2.56.1，用于 provenance
  的 `git show` 校验），输出写入 `results/bracket-D030/run`，顺序为
  slice → precision → report。

## 状态

小主机任务 `QuantumOptics-Bracket-D030-927be34` 于 2026-12-18 19:40 启动（校准通过）。
结果与审计完成后追加；在此之前不提升任何证据等级。
