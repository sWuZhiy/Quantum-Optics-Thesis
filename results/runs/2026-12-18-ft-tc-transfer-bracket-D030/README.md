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

## 结果

小主机任务 `QuantumOptics-Bracket-D030-927be34` 于 19:40 启动、19:46 完成 slice+precision；
report 首次因 worker 缺 matplotlib 失败（LastTaskResult=1），装 matplotlib 3.11.2 后重跑成功。
`audit.json` 状态 `passed`，`grid_replay=[]`，`main_field_counts=[732,591]`。

### T=.246682（一级侧，T_upper−4e-4）

等能中心 `g_c=.5195874855561936`（`g_local=.5195875351003841`），`h*=.039181`、`φ=.018852`，
深度 `d=4.9544e-8`（信号/诊断 67.8，resolved）。a4=−5.73e-5（与六阶预测一致）。

| offset | h | φ | D | 分辨率 | 信号/诊断 |
|---:|---:|---:|---:|---:|---:|
| −1.5e-8 | .034523 | .016611 | +1.8628e-11 | 1.0e-12 | 18.6 |
| 0 | .039181 | .018852 | 0（等能） | 1.0e-12 | — |
| +1.5e-8 | .041826 | .020125 | −2.1961e-11 | 1.0e-12 | 22.0 |

45 位复核：−1.5e-8 → +1.86307e-11；+1.5e-8 → −2.19610e-11；共存点 D=+5.05e-15。

### T=.247282（连续侧，T_upper+2e-4）

中心为解析 `g_local=.5195595892531751`；a4=+2.86e-5。

| offset | h | φ | D | 信号/诊断 |
|---:|---:|---:|---:|---:|
| +1e-7 | .029200 | .014050 | −4.3641e-11 | 43.6 |
| +2e-7 | .036716 | .017667 | −1.4269e-10 | 142.7 |
| +5e-7 | .048602 | .023386 | −6.4779e-10 | 647.8 |
| +1e-6 | .059321 | .028544 | −1.9716e-9 | 1971.6 |

负侧/阈值处 45 位残差均为正（+2.7e-16 到 +2.3e-15）；阈值 `h=.003` D=+2.33e-15；
最近正侧 45 位 D=−4.36419e-11。所有 probe resolved；未检出可分辨的更低分支。

### 汇总

- 一级侧 `T=.246682` 分辨（深度 4.95e-8，比值 67.8）、连续侧 `T=.247282` 支持；
  `T_upper(Δ=.3)=.2470824` 落在该区间内（`[.246682,.247282]`）。
- 与 Δ=.2 的 bracket 一起：**热三临界线在第二个 Δ 上被 bracket 定位到 `T_upper±~3e-4`**。
- C04 等级不变（数值强支持候选）。

## 复现

小主机：`D:\quantum-optics-setup\bracket-D030-927be34`（提交 `927be34` 的 shallow clone，
worker 用 conda-forge 装 git 2.56.1 与 pip 装 matplotlib 3.11.2）。顺序：
slice（`ft_tc_transfer_slice.py --config code/configs/ft-tc-transfer-bracket-D030.json --output results/bracket-D030/run`）→
precision → report。结果已拉回本目录（`run/`、`audit.json`、`precision.json`、`branches.csv`、`landscapes.png`）。
