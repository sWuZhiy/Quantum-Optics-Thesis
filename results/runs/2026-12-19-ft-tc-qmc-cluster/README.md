# 独立方法试点四：世界线 Swendsen–Wang 团簇 QMC（C 加速）在 Δ=.2, T=.2570 代表点的基准

2026-12-19。第一版本机结果见 git 历史；本文件在**小主机 `qopt-worker` 上线（11:30）**后更新：
高精度生产点、Trotter 锚点、精确有限 Trotter 验证与热力学积分自由能差。全部实现/试验：

`code/src/ft_tc_qmc_cluster.py`（numpy 参考）、`ft_tc_qmc_cluster.c` + `ft_tc_qmc_cluster_c.py`
（ctypes，xoshiro256\*\*；单核 ~2 µs/sample，小主机 16 进程 6.5×10⁶ samples/s）、
`ft_tc_qmc_cluster_validate.py`、`ft_tc_qmc_cluster_mscan.py`、`ft_tc_qmc_cluster_analyze.py`、
`ft_tc_qmc_cluster_df.py`、`ft_tc_qmc_exact_trotter.py`，测试 `code/tests/test_ft_tc_qmc_cluster.py`
（全套 99 项通过）。代码提交 `31caf37`、`ffa55d1`、`e4e2b24`、`28fc0d6` 及随本文件提交的增量。

## 模型与算法

- 旋转基 `H~ = JΣσz_iσz_{i+1} + (Δ/2)Σσz_i − (h/2)Σσx_i`（`J=−.2, Δ=.2`，周期链 L=8，
  `T=.2570`，`h*=0.036075769009898784`）。
- Suzuki–Trotter M 切片（`dt=β/M, u=dt·h/2`）→ 2D 经典权重
  `W=exp(KsΣ_space ss' + KtΣ_time ss' + HfΣs)`，`Ks=dt|J|, Kt=½ln coth u, Hf=−dtΔ/2`
  （ghost spin=−1 的 Swendsen–Wang）。一次 sweep：时间键断裂 `tanh u`、空间键 `exp(−2Ks)`、
  ghost 键 `1−exp(−2|Hf|)`；列内循环段标签 + union-find；非 ghost 团簇以 ½ 翻转。
- 无偏估计量：`est_N = L tanh u + N(coth u − tanh u)/M`（N=时间 kink 数）与
  Rao–Blackwell 化的 `est_RB`（`RB=½·#{inactive temporal FK bonds with distinct endpoint
  clusters}`，误差约小 1.4×）。每链 100 块 block means，跨链逆方差合并。

## 正确性验证

1. **单元测试**（6 项）：Trotter 关系、估计量恒等式、2×2 精确分布、L=8 M=2 精确枚举等。
2. **精确 2D 枚举**（L=8, M=2）：精确 `N̄=0.0067512, est=0.3767414`；3 组大样本合并
   （9.6×10⁸ 样本）`est_RB=0.376761±0.000065`（`z=+0.31`）。`validate.json` 中单组 3.2×10⁷
   样本的 −2.5σ 已由大样本复核为涨落。
3. **精确有限 Trotter（空间转移矩阵）**：`ft_tc_qmc_exact_trotter.py` 直接算
   `Z=Tr[T^L]`、`⟨Σσx⟩_rot=(2/β)∂lnZ/∂h`（无采样）。L=8：M=8 `0.306890`、M=10 `0.305116`、
   M=12 `0.304150`（`exact_trotter_L8.json`）；与 QMC（每组 8×10⁷ 样本）对比：
   `0.30641±0.00036`（−1.3σ）、`0.30579±0.00037`（+1.8σ）、`0.30436±0.00037`（+0.6σ）。
   小 M 的 1/M² 拟合 `c≈0.316` 外推 `0.301959`（与 ED 相符）。
4. **ED**（`validate.json`）：L=4 T=1 h=.5 `0.94803±0.00063` vs `0.948334`；L=4 目标点
   `0.15142±0.00043` vs `0.150702`；L=8 M=32 `0.30266±0.00063` vs `0.301949`（+1.1σ）；
   L=10 M=32 `0.37944±0.00068` vs `0.377454`（+2.9σ，未单独做 M 外推）。
   ED L=8/L=10 值由稠密 ED 与平移分块 ED 两路一致（`0.301949481 / 0.377453692`）。

## 高精度生产结果（小主机）

### 代表点 M=32（`target_L8_M32_hi.json`）

16 链 × 1.25×10⁹ = **2×10¹⁰ 样本**，3073 s（6.51×10⁶ samples/s）；`χ²/dof=22.9/15`（RB），
`τ_N≈2.97`，`⟨N⟩=0.01997`。

| 估计量 | 总 ⟨Σσx⟩_rot | 每格点 |
|---|---:|---:|
| `est_N` | 0.3022552 ± 0.0000345 | — |
| `est_RB` | **0.3022625 ± 0.0000246** | **0.03778281 ± 0.00000307** |

比 ED L=8 `0.301949481` 高 `+3.13×10^-4`（+12.7σ）——这是 **M=32 的 Trotter 离散偏差**，不是抽样偏差。

### Trotter 锚点与 1/M² 外推（`analysis.json`）

小主机高精度锚点：M=16 `0.303374±0.000086`（1.6e9 样本，345 s）、M=48
`0.302200±0.000052`（4.8e9，1100 s）、M=64 `0.302164±0.000071`（2.56e9，717 s）、
M=96 `0.301990±0.000093`（1.6e9，651 s）。合并全部 L=8 同点运行：

| M | est_RB（合并） | 来源 |
|---:|---:|---|
| 16 | 0.303367 ± 0.000084 | anchor + m_scan |
| 32 | 0.302247 ± 0.000022 | 高精度 + 生产 + m_scan + validate |
| 48 | 0.302199 ± 0.000052 | 高精度 + m_scan |
| 64 | 0.302184 ± 0.000063 | 高精度 + 旧锚点 + m_scan |
| 96 | 0.301939 ± 0.000091 | 高精度 + m_scan |

加权 1/M² 拟合：**`a∞ = 0.301958 ± 0.000030`**（`c=0.336`，`χ²/dof=13.46/3`）——
与 ED L=8 `0.301949481` 差 **+0.28σ**，与转移矩阵无限链 `0.301968579` 差 **−0.35σ**。
即：**统计误差降到 2.5×10⁻⁵（相对 8×10⁻⁵），Trotter 外推后与 ED/转移矩阵一致到 3×10⁻⁵。**

## 热力学积分自由能差 Δf（`df_analysis.json`）

每格点 `Δf = f(h*)−f(0) = −(1/2L)∫₀^{h*}⟨Σσx⟩_rot(h) dh`，Simpson n=8 节点 `h_k=k h*/8`，
每节点 M=32（2.56×10⁸ 样本）与 M=16（1.6×10⁸ 样本），逐节点 1/M² 外推
`a=(4 b32−b16)/3`。积分结果（每格点）：

| 方法 | Δf（每格点） | 备注 |
|---|---:|---|
| QMC n=8，M 外推 | **−0.000340136 ± 0.000000251** | 主结果；总 −0.002721087±0.000002011 |
| QMC n=4（节点 0,2,4,6,8） | −0.000340054 ± 0.000000347 | 求积一致性检查 |
| QMC n=8，M=32 原始 | −0.000340451 ± 0.000000181 | 未做 M 外推 |
| 转移矩阵（main 窗口，45 位） | −0.00034042636 | 参照 |

- QMC 外推值比转移矩阵高 `2.9×10^-7`（**+1.16σ**），相对标准误约 0.074%，相对偏差约 0.085%。
- 对照：纯化 MPS 试点在同点的精度 ~`6×10^-6`（1.8%）；QMC 独立热力学积分好约 24 倍。
- 统计方法量级边界不变：误差 ∝ 1/√N，自由能差最优 ~10⁻⁷–10⁻⁶，远不足分辨 10⁻¹¹ 深度信号。

## 边界与下一步

- 残余系统误差：Trotter 离散（M=32 有 +3.1×10⁻⁴，已用 1/M² 外推去掉）、有限尺寸 L=8
  （相对无限链 ~2×10⁻⁵ 总 ⟨Σσx⟩）。1/M² 拟合 χ²=13.5/3 有轻微张力，说明高阶项/锚点
  统计涨落在 1–2σ 级；M=32 与 M=96 高精度点最稳。
- `qopt-worker` 11:30 上线后承担全部高精度任务（16 进程）；本机仅做验证与汇总。
- 后续已完成 [L=10 有限尺寸检查](../2026-12-19-ft-tc-qmc-L10/README.md)和 [Δ=.3 交叉](../2026-12-19-ft-tc-qmc-D03/README.md)。

## 文件与复现

- 小主机高精度输出（已拉回）：`target_L8_M32_hi.json`、`anchor_L8_M16.json`、
  `anchor_L8_M48_hi.json`、`anchor_L8_M64_hi.json`、`anchor_L8_M96_hi.json`、
  `df_M32_k1..8.json`、`df_M16_k1..8.json`；分析：`analysis.json`、`df_analysis.json`；
  验证：`validate.json`、`exact_2d_L8_M2.json`、`m_scan_L8.json`、`exact_trotter_L8.json`；
  首轮：`target_L8_M32.json`、`anchor_L8_M16.json`、`anchor_L8_M64.json`。
- 复现（小主机脚本 `code/run-ft-tc-qmc-worker.ps1`，输出目录 `results/qmc-cluster`）：
  `python code/src/ft_tc_qmc_cluster_c.py --L 8 --M 32 --T 0.2570 --h 0.036075769009898784 --nprocs 16 --samples-per-proc 1250000000 --seed-base 2000 --nblocks 100 --out target_L8_M32_hi.json`
  余同（见脚本）；分析：`ft_tc_qmc_cluster_analyze.py --run-dir . --out analysis.json`、
  `ft_tc_qmc_cluster_df.py --run-dir . --out df_analysis.json`。
- 前序阻塞记录：[worldline-mc-pilot](../2026-12-19-ft-tc-worldline-mc-pilot/README.md)（历史）。
