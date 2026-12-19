# 论文候选图

这里只放经过核对的候选图。文件名采用稳定的含义名称（英文小写连字符），每张图在
本页登记；探索版本留在对应运行目录。生成脚本：
[`code/src/ft_tc_figures.py`](../../code/src/ft_tc_figures.py)
（命令：仓库根目录 `python code/src/ft_tc_figures.py`；输出 PDF + PNG + `figures-manifest.json`，
其中记录脚本 sha256、输入清单与各输出 sha256；模型均为 `J=−0.2, ω=1, ℏ=k_B=1`，
平衡腔鞍点自由能 `D_∞(T,g;h)=ωh²/(16g²)+f_∞(T,h)−f_∞(T,0)`，`h=4gφ`）。

**状态说明**：以下四张是截至 2026-12-19 的候选图（已生成并核对版面），属“数值强支持”
级证据，尚非严格误差界；最终纳入论文前请用户/导师过目。C04 等级不变。

---

## 1. `ft-tc-free-energy-displacement`（自由能与平衡位移）

- **回答的问题**：一级侧的自由能曲线是否给出双极小/等能交换；平衡位移跳跃是否随升温
  按六阶预测塌缩到 `T*`。
- **输入**：`results/runs/2026-12-18-ft-tc-transfer-slice/run/T0.250000.json`
  （左图 `scans.fine.fixed_g` 的 `grid/values/branch`，offset `−5e-6, 0, +5e-6`）；
  右图 transfer 点为 `transfer-{star,extra,slice,extra,near,extra,close,bracket-020tight}`
  的运行 JSON 中 `probes[offset=0].tracks.fine.phi`
  （`T=.245,.2475,.250,.2525,.255,.256,.2565,.25702`）；空心圆为 N=12 ED
  等能锚点（`2026-12-17-ft-tc-main-slice/boundary-anchors.csv` 与
  `2026-12-17-ft-tc-main-slice-intermediate/README.md`：`T=.245,.2475,.250,.2525,.255`，
  `φ=h/(4g_equal)`）；预测曲线为 `infinite_coefficients(T,−.2,.2)` 的
  `φ*=sqrt(−a4/(2a6))/(4 g_local)`。
- **模型与参数**：`Δ=.2` 主截面；左图 `T=.250`（一级侧，等能中心 `g=0.489156026`）。
- **证据**：左图三条曲线对应 `g−g_ref=∓5e−6` 与 0（纵轴范围覆盖势垒顶 ~2.4–3.1e−7）：
  `−5e−6` 时正常态（h=0）为基态、有序极小为亚稳（+1.82e−7）；`0` 时两极小等能（h*=0.1876）；
  `+5e−6` 时有序极小为基态（−1.93e−7）。右图 transfer 与 N=12 ED 的共存位移
  （`T=.245…25702`）均落在六阶预测 `φ*(T)` 上，随 T→T* 连续趋零（误差为数值诊断级）。
- **允许支持的结论**：`Δ=.2,T=.250` 存在正常态与有限位移分支的近等能交换；一级侧平衡位移
  随 `T→T*` 连续缩小并与六阶 Landau 预测一致；支持“热三临界候选”而非证明完整相界。

## 2. `ft-tc-phase-diagram-delta02`（Δ=.2 主截面 (T,g) 锚点图）

- **回答的问题**：主截面上正常态、有限位移一级交叉与连续起始的相对位置。
- **输入**：`results/runs/2026-12-17-ft-tc-main-slice/boundary-anchors.csv` 与
  `2026-12-17-ft-tc-main-slice-intermediate/README.md`（N=12 等能锚点五个温度：
  `.245,.2475,.250,.2525,.255`）；`transfer-{star,slice,near,close,bracket}` 运行 JSON
  （`center/g_local`：一级侧 8 个温度 `.245,.2475,.250,.2525,.255,.256,.2565,.25702`
  与连续侧 `.25728,.2575,.258,.260,.265`）；
  `g_local(T)` 由 `ft_tc_normal_curvature.normal_curvature` 在 80 个温度点上解析计算。
  浅红/浅蓝底色仅按 `g>g_local(T)` 与 `g<g_local(T)` 区分并标为 “ordered branch”
  与 “normal locally stable”；一级交叉实际在标记的 `g_equal` 处（低于 `g_local`），
  图注说明：`T<T*` 时 `g>g_equal` 有序为全局、`g_local` 是正常态 spinodal 终点。
- **模型与参数**：`J=−.2, Δ=.2, ω=1`；`T∈[.2445,.267]`。
- **证据**：一级侧 `g_equal`（transfer）与 `N=12` 等能锚点（ED）相互一致（偏差 ≤~2e−7 量级，
  见各运行 README）；连续侧锚点为 `g_local`；`T*=(.2572636,.4888020)`。**图中只有锚点，
  不声称插值/连续边界**。
- **允许支持的结论**：主截面的分级证据布局（一级侧有限位移交叉、连续侧零场起始、
  热三临界候选位于其汇合温区）。

## 3. `ft-tc-tricritical-line`（七个 Δ 热三临界线 bracket）

- **回答的问题**：热三临界线上支 `T_upper(Δ)` 是否被各 Δ 的 bracket 区间夹住，区间宽度多大。
- **输入**：`results/runs/2026-12-18-ft-tc-bracket-summary/summary.csv`（七 Δ：`.15/.20/.25/
  .30/.35/.38/.39`，各 `audit passed`；`.20` 为 12-19 加密后的 `[.25702,.25728]`）；
  `results/runs/2026-12-19-ft-tc-delta0-exact/exact_delta0.json`（Δ=0 精确 1D TFIM 点，
  图中菱形）；曲线为 `infinite_coefficients` 的零场 `a4(T,Δ)=0` 上支根（`Δ∈[0,.395]`，23 点）；
  右子图为 bracket width（`T_high−T_low`，单位 1e−4）。
- **曲线特征**：`Δ∈[0,.395]` 上支根处 `a6>0, a2<0` 处处成立（`Δ→0` 端由精确 1D TFIM
  积分验证 `a6≈.219`；`infinite_coefficients` 在精确 `Δ=0` 处 `a6` 数值不稳定，a4 仍准确）；
  `T_upper` 在 `Δ≈.213` 取极大 `≈.257474`，`Δ=0` 端 `≈.17498`、`Δ=.395` 端 `≈.17449`
  （<.15 无 bracket）。
- **证据**：各 Δ 的 `T_upper` 均落在 bracket 内；一级侧深度信号/诊断 36–81，probe 比
  低侧 10.2–19.4、高侧 15.5–446；`Δ=.15` 用 L=14/15、`Δ=.39` L=13 resolved；
  Δ=.2 加密到宽 2.6e-4（一级侧受亚稳 spinodal 随 a4² 收缩限制）；
  小 Δ（`.05/.10/.12`）尝试因 NLCE 收敛不足未纳入（见 D005/D010/D012 README）。
- **允许支持的结论**：七个 Δ 的数值强支持 bracket；不涉及 `Δ>.4` 重入窄袋/切触端点。

## 4. `ft-tc-convergence-independent`（收敛与独立方法误差）

- **回答的问题**：(a) 上支代表片的有限环尺寸收敛；(b) QMC 的 Trotter 外推与 ED 的一致性
  （两个 Δ）；(c) 独立热力学积分 `Δf` 相对转移矩阵的偏差（QMC 与 MPS 精度对比）。
- **输入**：`2026-12-15-ft-tc-upperbranch-n18/README.md` 的 N=12/14/16/18 与 NLCE 序列
  （脚本内硬编码该表，注明出处）；`2026-12-19-ft-tc-qmc-cluster/{analysis,exact_trotter_L8,
  df_analysis}.json`；`2026-12-19-ft-tc-qmc-D03/{analysis,df_analysis}.json`；
  `2026-12-19-ft-tc-mps-pilot/README.md`（MPS 值 −3.34e−4 ±0.06e−4）。
- **模型与参数**：面板 (b) 画 `est_RB−ED_{L=8}`（单位 1e−4）对 `10³/M²`：
  `Δ=.2`（T=.2570, h*=.036075769, L=8）含 M=8/10/12 精确有限 Trotter、M=16…96 QMC 及
  1/M² 拟合 `a∞=0.301958±0.000030`；`Δ=.3`（T=.246682, h*=.039180884990, L=8）含
  M=16/32/48 与拟合 `a∞=0.290304±0.000045`。面板 (c) 为 `Δf−Δf_transfer`（每格点，单位
  1e−4）：Δ=.2 的 QMC n=8 外推 / n=4 / M=32 原始与 MPS；Δ=.3 的同三项（n=8 −3.55745e−4
  vs 转移 −3.55395e−4）。
- **证据**：上支 Δ=.38 的 N=14/16/18 在 1e−12 内波动，Δ=.30 每两站缩小 ~14×，NLCE 与 N=18
  差 ≤1e−12；QMC 外推 `a∞` 与 ED 差 Δ=.2 +0.28σ、Δ=.3 +0.92σ；Δf 偏差：Δ=.2 外推 +1.16σ
  （相对 7e−4），Δ=.3 −1.40σ（相对 1e−3）。
- **允许支持的结论**：有限尺寸与 Trotter 截断均收敛；QMC 作为与转移矩阵/NLCE/ED 不同的
  算法，在两个 Δ 为代表点 `⟨Σσx⟩` 与 `Δf` 提供统计独立交叉（~10⁻⁴ 相对，不涉及 10⁻¹¹
  深度信号）；L=10 有限尺寸检验见 `results/runs/2026-12-19-ft-tc-qmc-L10/`。
