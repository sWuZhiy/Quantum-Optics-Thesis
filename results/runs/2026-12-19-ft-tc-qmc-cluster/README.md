# 独立方法试点四：世界线 Swendsen–Wang 团簇 QMC（C 加速）在 Δ=.2, T=.2570 代表点的基准

2026-12-19。按用户指示“上 SSE，把小主机能达到的上线精度搞上去”“继续尝试直到理想精度”，
在[路线图 §8 第 4 项](../../../docs/roadmap.md)的独立方法框架下，把上一轮“三种朴素世界线
更新均阻塞”的结论改写为**团簇（Swendsen–Wang）更新 + C 加速的连续/离散虚时间世界线 QMC**。
本试点通过精确 2D 枚举与 ED 验证，在代表点 `Δ=.2, T=.2570, h*=.036075769009898784`
做到统计误差 `5×10^-5`（总 `⟨Σσx⟩_rot ≈ 0.30`，相对 `1.7×10^-4`），并与 ED/转移矩阵在
Trotter 外推后一致到 `~2×10^-4`。**边界**：统计方法的误差量级（自由能差 `~10^-6`）远不能
分辨 `10^-10–10^-11` 深度信号；本试点只作粗尺度独立交叉，不改变 C04 等级
（见 [decisions 2026-12-19](../../../docs/decisions.md)）。

## 模型与算法

- 旋转基哈密顿量 `H~ = JΣσz_iσz_{i+1} + (Δ/2)Σσz_i − (h/2)Σσx_i`（`J=−.2, Δ=.2`，
  周期链 `L` 格点；`⟨Σσx⟩_rot = −⟨Σσx⟩_orig`）。
- Suzuki–Trotter `M` 个虚时间切片（`dt=β/M, u=dt·h/2`）给出 2D 经典权重
  `W(s) = exp(Ks Σ_space s·s' + Kt Σ_time s·s' + Hf Σ s)`，
  `Ks=dt|J|, Kt=½ln coth u, Hf=−dtΔ/2`；纵场用 ghost spin（`−1`）的 Swendsen–Wang 处理。
  该权重精确等于对称 Strang–Trotter 的 `Tr[(D^{1/2} X D^{1/2})^M]`，Trotter 误差 `O(1/M²)`。
- 一次 sweep：时间键断裂概率 `tanh u`（=1−pt）、空间键断裂 `exp(−2Ks)`、ghost 键
  `1−exp(−2|Hf|)`；每列按时间断裂做**循环段标签**（修掉了初版漏掉的周期回绕合并），
  段上做 union-find（含 ghost），非 ghost 团簇以 ½ 概率翻转。
- 观测量（同一配置的两个无偏估计量）：
  - `est_N = L tanh u + N·(coth u − tanh u)/M`，`N`=时间方向自旋 kink 数（≡ `T/M`）；
  - `est_RB = L tanh u + RB·(coth u − tanh u)/M`，
    `RB = ½·#{inactive temporal FK bonds with distinct endpoint clusters}`
    （Rao–Blackwell 化，条件于 FK 键；误差约为 `est_N` 的 1/1.4）。
- 实现：`code/src/ft_tc_qmc_cluster.py`（numpy 参考）与 `ft_tc_qmc_cluster.c` +
  `ft_tc_qmc_cluster_c.py`（ctypes，xoshiro256\*\* RNG；单核 `~2 µs/sample`，本机 16 进程
  吞吐 `2.6–5×10^6 samples/s`；numpy/scipy 初版约 0.2–0.45 ms/sweep）。错误棒用每链
  100 块的 block means，跨链逆方差加权；`chi2/dof` 检查链间一致性。
- 代码提交：`31caf37`（核心）、`ffa55d1`（验证/扫描）、`e4e2b24`（分析）。
  `sha256`（前 16 位）：`ft_tc_qmc_cluster.c 72a566ff20de9978`、`_c.dll ee99e60e012766fa`、
  `_c.py f908241e2e3c8bb2`、`_validate.py eb51a6ac6f051647`、`_analyze.py 2ae13d564a426110`。

## 正确性验证

1. **单元测试**（`code/tests/test_ft_tc_qmc_cluster.py`，6 项；全套 98 项测试通过）：
   Trotter 关系与估计量恒等式；2×2 精确 2D 分布；C 与 numpy 参考；L=8,M=2 精确枚举。
2. **精确 2D 枚举**（`L=8, M=2, T=.2570, h*`，枚举 `2^16` 个组态；`exact_2d_L8_M2.json`）：
   精确 `N̄=0.0067512`、`est=0.3767414`；3 组独立大样本（每组 `3.2×10^8`）
   `est_RB` 合并 = **0.376761 ± 0.000065**（`z=+0.31`）→ 团簇抽样与 RB 估计量无偏。
   （`validate.json` 中单组 `3.2×10^7` 样本的 −2.5σ 是统计涨落，已由上述大样本复核。）
3. **ED（精确量子，`M→∞`）**（`validate.json`；ED L=8 由稠密 ED 与平移分块 ED 两路一致）：

   | 工况 | M | QMC est_RB | ED | z |
   |---|---:|---:|---:|---:|
   | L=4, T=1.0, h=0.5 | 16 | 0.94803 ± 0.00063 | 0.948333578 | −0.5 |
   | L=4, T=.2570, h* | 16 | 0.15142 ± 0.00043 | 0.150701971 | +1.6 |
   | L=8, T=.2570, h* | 32 | 0.30266 ± 0.00063 | 0.301949481 | +1.1 |
   | L=10, T=.2570, h* | 32 | 0.37944 ± 0.00068 | 0.377453692 | +2.9 |

4. **Trotter 切片 M 收敛**（L=8，每点 `8×10^7` 样本；`m_scan_L8.json` + 两个锚点）：
   M=16 的偏差约 `+1.4×10^-3`（0.45%，1/M² 系数 `c≈0.38`），M=32 约 `+2.2×10^-4`；
   M=48/64/96 在其误差内与 ED 一致。L=4 的 M 扫描（`validate.json`）：M=8 偏高 1.7%，
   M=16/32/64 与 ED 一致（`0.15075/0.15098/0.15026 ± 0.00043–45` vs `0.150702`）。

## 生产结果（代表点 `L=8, M=32, T=.2570, h*=.036075769009898784`）

`target_L8_M32.json`：16 条独立链 × `3×10^8` = `4.8×10^9` 样本，`1816 s`
（`2.64×10^6 samples/s`，本机 16 进程）；`χ²/dof = 8.45/15`（N）、`6.38/15`（RB）；
`τ_N ≈ 3.1`；`⟨N⟩ = 0.019974`。

| 估计量 | 总 ⟨Σσx⟩_rot | 每格点 |
|---|---:|---:|
| `est_N` | 0.302136 ± 0.000072 | 0.037767 ± 0.000009 |
| `est_RB` | **0.302173 ± 0.000051** | **0.037772 ± 0.000006** |

对照：

- ED L=8 = `0.301949481`（差 `+2.23×10^-4`，`+4.3σ`，与 M=32 的 Trotter 偏差一致）；
- 转移矩阵无限链 = `8 × 0.037746072` = `0.301968579`（每格点 `0.0377461`，M=10..18 的
  1/M² 外推）；ED L=10 = `0.377453692`（每格点 `0.0377454`）；
- **1/M² Trotter 外推**（`analysis.json`；合并各 M 的 `est_RB`：
  M=16 `0.303367±0.000084`、M=32 `0.302182±0.000051`、M=48 `0.302162±0.000410`、
  M=64 `0.302262±0.000138`、M=96 `0.301026±0.000397`）：
  `a∞ = 0.301845 ± 0.000065`（`c=0.385`，`χ²/dof = 10.9/3`；仅 M≥32 为
  `0.302085±0.000167`）→ 与 ED L=8 差 `−1.6σ`、与转移矩阵无限链差 `−1.9σ`。

**结论**：团簇 QMC 作为与转移矩阵/NLCE/ED 不同的统计算法，在代表点独立确认
`⟨Σσx⟩_rot`（相对精度 `1.7×10^-4`）；Trotter 外推与 ED/转移矩阵一致到 `~2×10^-4`（0.07%）。

## 边界与下一步

- 统计误差 = `3.4/√N_samples`（RB，总 ⟨Σσx⟩）；本机 16 进程 30 min 达 `5×10^-5`。
  要压到 `10^-5` 需 ~4 小时本机；压到可分辨 `10^-11` 深度信号需 `~10^15` 样本，不可行。
  自由能差由 `Δf = −½∫⟨Σσx⟩dh` 积分，误差 `~h*·sem/2 ≈ 10^-6`——与 MPS 试点同量级，
  可作为代表点 Δf 的粗尺度独立交叉（未在本轮执行）。
- 残余系统误差：Trotter M（已用 1/M² 外推，`~2×10^-4`）与有限尺寸 L=8（相对无限链
  `~1.9×10^-5` 总 ⟨Σσx⟩，已在统计误差以下）。`M=32` 的 `+2.2×10^-4` 偏差提醒：高精度
  比较必须同时做 M 外推。
- `qopt-worker` 本轮全程离线（Tailscale `offline`，last seen >1 h，多次 SSH 超时），
  故所有计算在本机 16 逻辑核完成；脚本与 DLL 已入库，上小主机后可直接续压精度。

## 文件与复现

- `target_L8_M32.json`（生产点，4.8e9 样本），`anchor_L8_M16.json`、`anchor_L8_M64.json`
  （Trotter 锚点），`m_scan_L8.json`（M=16/32/48/64/96，`8×10^7`/点），
  `validate.json`（ED 检查、L=4 M 扫描、精确 2D 单组），`exact_2d_L8_M2.json`（精确枚举 +
  3 组大样本），`analysis.json`（合并与 1/M² 拟合）。
- 复现命令（本机）：
  - 生产点：`python code/src/ft_tc_qmc_cluster_c.py --L 8 --M 32 --T 0.2570 --h 0.036075769009898784 --nprocs 16 --samples-per-proc 300000000 --seed-base 1000 --out target_L8_M32.json`
  - 验证：`python code/src/ft_tc_qmc_cluster_validate.py --out validate.json`
  - M 扫描：`python code/src/ft_tc_qmc_cluster_mscan.py --L 8 --Ms 16 32 48 64 96 --samples-per-proc 5000000 --seed-base 1100 --out m_scan_L8.json`
  - 分析：`python code/src/ft_tc_qmc_cluster_analyze.py --run-dir . --out analysis.json`
  - 重新编译 C：`gcc -O3 -shared -o code/src/ft_tc_qmc_cluster_c.dll code/src/ft_tc_qmc_cluster.c`
- 前序阻塞记录见 [worldline-mc-pilot](../2026-12-19-ft-tc-worldline-mc-pilot/README.md)；
  本目录取代其“QMC 不可用”的结论（它的 `ft_tc_worldline_mc.py` 等仍保留为历史）。
