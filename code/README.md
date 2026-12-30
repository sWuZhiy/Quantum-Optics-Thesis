# 代码

- `src/`：可复用的仿真、数据处理和绘图代码。
- `notebooks/`：探索性计算与可视化。
- `tests/`：针对解析极限、已知结果或数值收敛的验证。
- `configs/`：首次实现运行入口时建立；保存提交 Git 的小型输入配置。运行时将解析后的实际参数另存到对应运行目录，避免后来改配置失去历史依据。

## 已建立的 Python 环境

本机独立 Conda 环境位于 **`D:\codex\quantum-optics-env`**，与仓库分开存放。2026-12-30 在 Python 3.12.13 下核对了源码的直接导入和本机版本。下表按用途列出第三方包，版本为本机实测值。

| 包 | 版本 | 用途与入口 |
| --- | --- | --- |
| NumPy | 2.5.3 | 核心数值计算，见[转移矩阵](src/ft_tc_transfer.py)和[精确对角化](src/ft_tc_ed.py) |
| SciPy | 1.18.1 | [平移动量分块求谱](src/ft_tc_translation_ed.py)、[零纵场求根](src/ft_tc_delta0_exact.py)、[团簇连通分量](src/ft_tc_cluster_mc.py) |
| Matplotlib | 3.11.2 | [相图](src/ft_tc_figures.py)与[定温位移图](src/ft_tc_isotherm_plot.py)，见[绘图依赖](requirements-plot.txt) |
| physics-tenpy（导入名 `tenpy`） | 1.1.1 | 仅用于[有限温矩阵乘积态纯化试算](src/ft_tc_mps_pilot.py) |
| faster-whisper（导入名 `faster_whisper`） | 1.2.1 | 仅用于[录音转写](notebooks/transcribe_recording.py)，物理计算无需安装 |

[environment.yml](environment.yml) 只声明最小环境。运行[平移分块测试](tests/test_ft_tc_translation_ed.py)还需要 SciPy。小主机配置见 [environment-windows-worker.yml](environment-windows-worker.yml)。本机 NumPy 和 SciPy 的线性代数后端使用 OpenBLAS。高精度计算使用 Python 标准库 `decimal`，[量子蒙特卡洛加速版](src/ft_tc_qmc_cluster_c.py)通过标准库 `ctypes` 加载[本项目 C 代码](src/ft_tc_qmc_cluster.c)编译的动态库。

在 **Anaconda Prompt / cmd** 中运行：

```bat
call "D:\Anaconda\package\condabin\conda.bat" activate "D:\codex\quantum-optics-env"
python --version
python -c "import sys; print(sys.executable)"
```

在 **PowerShell 或 Codex 命令行** 中可直接调用解释器，不依赖 `conda init` 或当前 PATH：

```powershell
& 'D:\codex\quantum-optics-env\python.exe' --version
& 'D:\codex\quantum-optics-env\python.exe' -c 'print(sum(range(10)))'
```

本机的 `conda` 未加入普通 PowerShell 的 PATH。需要调用 Conda 时用 `& 'D:\Anaconda\package\Scripts\conda.exe' ...`，并用 `--prefix 'D:\codex\quantum-optics-env'` 指定环境；不能再用旧的 C 盘路径或仅凭环境名安装。项目专用包缓存已建立在 `D:\codex\quantum-optics-conda-pkgs`。**每次安装依赖前**，在该 PowerShell 会话设定 `$env:CONDA_PKGS_DIRS='D:\codex\quantum-optics-conda-pkgs'`，再运行 Conda 安装命令，避免新包缓存落到 C 盘。在 Codex 当前 Windows 沙箱里，Conda 的硬件探测或激活命令创建临时文件时可能遇到权限限制；直接使用上面的解释器绝对路径已验证可运行。GitHub 同步的是 `environment.yml`，不是环境本体。

P0 有限温试点可直接重跑：

```powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_transfer.py --T 0.5 --J -0.3 --Delta 1 --h 0.8 --M 10 12 14 16 18 20
& 'D:\codex\quantum-optics-env\python.exe' -m unittest discover -s code/tests -p 'test_ft_tc_transfer.py' -v
```

命令从仓库根目录运行。输出是固定虚时间片数 `M` 下的无限长混合场 Ising 链自由能，仍须 `M→∞` 外推。参数、验证和失败边界见[本次运行记录](../results/runs/2026-11-20-ft-tc-p0/README.md)。

2026-11-22 的 Z2 零温校准使用现有 NumPy，无新依赖：`ft_tc_zero_t.py` 给 `Δ=0` 可积链精确积分和 Koziol 三临界系数对照；`ft_tc_ground_state.py` 用矩阵自由 Lanczos 算 `N≤18` 物质链基态能、残差和可选交错磁序平方；`ft_tc_zero_t_scan.py` 扫横场的全局等能候选与指定 `g` 的腔位移能量。示例：

```powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_zero_t.py --J -0.2 --omega 1 --Delta 0.2 0.4 0.6
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_ground_state.py --J 0.2 --Delta 0.6625 --h 0.07 --N 12 16 18 --staggered-m2
& 'D:\codex\quantum-optics-env\python.exe' -m unittest discover -s code/tests -v
```

共 18 项自动基准通过；`N=18,maxiter=160` 的 Lanczos 基底默认最多预分配约 320 MiB，建议串行运行大尺寸。参数映射、已发表结果与所有实际运行命令见[Z2 记录](../results/runs/2026-11-22-ft-tc-z/README.md)。这仍是有限尺寸零温校准，完整相界和有限温研究未完成。

2026-11-22 已开始有界有限温预研。[`ft_tc_thermal_threshold.py`](src/ft_tc_thermal_threshold.py)按 `h=4gφ` 计算正常态与有限横场态的等能耦合，支持 `--method ed`（周期热 ED）或 `--method nlce`（开链簇展开）；同时输出解析正常态局部阈值、参数、源码哈希和耗时。示例：

```powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_thermal_threshold.py --T 0.1 --J -0.2 --Delta 0.2 --omega 1 --method ed --N 10 12 --h-values 0.605 0.61 0.615 0.62 0.625
& 'D:\codex\quantum-optics-env\python.exe' -m unittest discover -s code/tests -v
```

含新脚本共 20 项自动检查通过；全部已运行温度与误差限制见[热预研记录](../results/runs/2026-11-22-ft-tc-t-entry/README.md)。有限 `h` 网格最低值不是连续全局相界，`T≈.3` 的小场 NLCE 尚未收敛。

随后增加 [`ft_tc_thermal_refine.py`](src/ft_tc_thermal_refine.py)：在已由宽网格找到的单个 `h` 括区内，对 `g_equal(h)` 作黄金分割细化，输出每次评价的物质自由能和最终括区。示例：

```powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_thermal_refine.py --T 0.2 --J -0.2 --Delta 0.2 --omega 1 --method ed --N 12 --lo 0.42 --hi 0.54 --tol 0.003
& 'D:\codex\quantum-optics-env\python.exe' -m unittest discover -s code/tests -v
```

目前全套 22 项测试通过；`T=.1/.2` 预选括区和 `T=.3` 小场的误差记录分别见[连续细化](../results/runs/2026-11-22-ft-tc-t-continuous/README.md)与[小场核查](../results/runs/2026-11-22-ft-tc-t-smallfield/README.md)。单括区优化和加速 NLCE 一致性都不能单独证明全局热相界。

2026-11-23 新增 [`ft_tc_landau_paths.py`](src/ft_tc_landau_paths.py) 与
[`ft_tc_tricritical_validate.py`](src/ft_tc_tricritical_validate.py)：前者用合流 Hermite
差商枚举零横场二、四、六阶全部回返路径，后者对无限链 `a4(T)=0` 求根并计算
有限环 `a6` 收敛。同期修正 [`ft_tc_quartic.py`](src/ft_tc_quartic.py) 的最近邻
双翻中间能量，给阈值和转移矩阵 CLI 增加可追溯的 `--output` JSON 参数。示例：

```powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_tricritical_validate.py --J -0.2 --Delta 0.2 --omega 1 --T-bracket 0.25 0.27 --N 6 8 10 12 --output results/runs/2026-11-23-ft-tc-landau/local-landau-validation.json
& 'D:\codex\quantum-optics-env\python.exe' -m unittest discover -s code/tests -v
```

全套 **39 项测试通过**；修正候选、`a6>0`、小场 `h⁴` 标度、邻域两侧与有限域
粗扫见[六阶/下确界验收](../results/runs/2026-11-23-ft-tc-landau/README.md)。这些脚本给出
可复核的局部候选与全域诊断，不替代连续全部驻点搜索。

启动顺序：先完成 `manuscript/theory/model.md` 和 B1–B3 的解析基准，再实现 `model.py`、`ed.py` 及独立极限检查。通过后增加观测量和扫描入口；具体任务见[执行路线](../docs/roadmap.md)。不要用空模块或未执行的示例命令代表完成。

程序输出写到 `results/runs/<日期>-<任务编号>-<短名称>/`。同一脚本接收配置文件，避免为每组参数复制一份程序。探索 notebook 要能从保存的输入重跑；成为论文依据的计算和绘图流程整理到 `src/`，不依赖 notebook 的隐藏执行状态。

2026-12-17 主截面补算入口为 `src/ft_tc_main_slice.py` 与
`configs/ft-tc-main-slice.json`；独立定点复核为 `src/ft_tc_main_slice_crosscheck.py`。
两者都保存源码／配置哈希、状态与细化结果，细节和命令见
[主截面运行记录](../results/runs/2026-12-17-ft-tc-main-slice/README.md)。
`src/ft_tc_main_slice_report.py` 审计回传数据并绘图；仅绘图环境需要
`python -m pip install -r code/requirements-plot.txt`，计算主机无需安装 Matplotlib。
本机绘图库通过项目解释器安装，原 NumPy 与 BLAS 未替换。
