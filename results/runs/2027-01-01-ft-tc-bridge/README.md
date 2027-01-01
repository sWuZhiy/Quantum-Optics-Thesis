# FT-TC　三临界线的衔接和固定耦合的升温重入

2027-01-01。平衡量子 Dicke–Ising 链，泡利矩阵，$J=-0.2$，$\hbar=k_B=\omega=1$，$h=4g|\varphi|$。全部计算确定性，无随机种子。代码基线 `9c92642f4f39a3f3b163a1e92d8130ffd4efdaac`，新增程序的确切版本按各 JSON 中的源码 SHA-256 锁定。下列显示值按精度取舍，原始区间见链接。

## 1. 沿着变阶线走

![三个窗口和衔接处的放大](bridge.png)

图中橙色表示逐渐增大耦合时首次进入超辐射相的方式为一级。白色部分没有判阶。虚线只作示意，连续性由[单调性与重叠论证](../../../manuscript/theory/finite-t-bridge.md)给出。[绘图记录](bridge-plot.json)保存输入、插值抽查及成图哈希。

| 经过的位置 | $\Delta$ | $T$ | $g_c$ |
| --- | ---: | ---: | ---: |
| 旧上支右边 | 0.39000000 | 0.18707996 | 0.54470837 |
| 纵场 0.4 | 0.40000000 | 0.14112229 | 0.54762510 |
| 原计划下边 | 0.40004253 | 0.14000000 | 0.54764097 |
| 低温矩形较高温根 | 0.40010000 | 0.13823331 | 0.54766319 |
| 扩展下边 | 0.40013373 | 0.13700000 | 0.54767683 |

- [截面](sections.json)给出 11 条固定纵场和 7 条定温线的区间根、斜率、六阶系数及独立周期环留数复核。每个自由坐标的根框宽 $2\times10^{-30}$。90 与 130 位的结果差只用于诊断。
- [新窗节点](grid/nodes.json)在 qopt-worker 用 12 个进程计算 64×32 个节点，耗时约 178 秒。[状态](grid/status.json)与[清单](grid/SHA256SUMS)随压缩节点回传。本地逐点核对坐标，抽查重算节点。解析外包见[预算](analytic.json)与[推导](../../../manuscript/theory/finite-t-bridge-analytic.md)。
- [分区](proof.json)覆盖 $T\in[0.137,0.19]$，$\Delta\in[0.39,0.40026]$。$F_\beta<-2.1055\times10^{-6}$，$F_\Delta>0.04125$。92 个参数单元中 8 个严格负四阶，其余 84 个用 84 段舒尔补和 168 段周期迹覆盖 $0\le h^2\le1.6$，再接解析尾界。$H$ 下界大于 0.7300。
- [衔接审计](joined.json)重组[旧上支](../2027-01-01-ft-tc-upper/README.md)的证书并回放[低温区](../2027-01-01-ft-tc-global/README.md)原节点。低温较低根 $0.10254856$ 在新窗之外。不能把三区并集填成外接矩形。

## 2. 固定同一耦合升温

![同一耦合下的热重入](reentry.png)

此图橙色表示平衡超辐射相。纵轴是响应裕量。图中 NP 为正常相，SR 为超辐射相。[图源](reentry-plot.json)与[高温全场记录](hot.json)分开保存。以下限 $T\ge0.10$，不判 SR 内部变化。

| 固定 $g=0.54776$ | 进入 SR 的 $T$ | 退出 SR 的 $T$ | 进入和退出时 $\lvert\varphi\rvert^2$ 对温差的斜率绝对值 |
| --- | ---: | ---: | ---: |
| $\Delta=0.40024$ | 0.1166207609 | 0.3638521546 | 116.96，0.5534 |
| $\Delta=0.40026$ | 0.1194067750 | 0.3637940134 | 136.99，0.5531 |

[整带验证](thermal.json)给出 $\Delta\in[0.40024,0.40026]$、$g\in[0.54776,0.54777]$ 的两次连续跨越，包含切触纵场的两侧。低温 8 段验证响应递增，中间 28 段直接证实零位移失稳，高温 25 段验证响应递减。高温另用 43 个逆温单元排除非零场，$T\ge0.601$ 用解析界。[独立局部核对](thermal-check.json)的四个交点和斜率均落入对应区间。

## 3. 低温入口的可调阶数

在 $\Delta\in[0.40024,0.400241]$，$g\in[0.54773,0.54777]$，入口以 $g_\dagger(\Delta)$ 为界。下方一级，在阈值上三临界，上方普通连续，退出均为连续。以 $\Delta=0.40024$ 为例，阈值约 $0.54775456268725$，对应 $T_-\simeq0.1198830671$。精确取阈值时，$|\varphi|\sim0.21908(T-T_-)^{1/4}$。两端纵场的数值见 [switch.tricritical](thermal.json)。

**弱一级对照**取 $\Delta=0.40024,\ g=0.54773$。[全场夹定](jump.json)和[非零场交叉与熵界改进](rings.json)给出以下外包。

| 物理量 | 下界 | 上界 |
| --- | ---: | ---: |
| 实际进入温度 | 0.129667434688025 | 0.129667434688076 |
| 局部失稳比实际进入晚多少 | $7.54310\times10^{-10}$ | $7.54362\times10^{-10}$ |
| 平衡位移绝对值跳幅 | 0.00173082 | 0.00174581 |
| 每站熵跳 | $3.53968\times10^{-8}$ | $3.64724\times10^{-8}$ |
| 每站吸收潜热 | $4.58981\times10^{-9}$ | $4.72927\times10^{-9}$ |

六、七站量子环的完整配分函数在同一 $x=0.00001450275$ 分别验证两端的自由能差为正和负。计算用两种环长共同判每一个温度点。区间缩小后，熵和潜热界的宽度均缩小超过 47 倍。[推导](../../../manuscript/theory/finite-t-bridge-jump.md)区分单场核验、全场排除和共存温度唯一性。

## 4. 复算

在项目根目录用 PowerShell 和项目解释器。以下写入一个全新的仓库内临时目录，要求保留先前的 upper、global 和 enclosure 输入。首次执行前选空闲的目录名。计算较大的原始节点时可将第一条生成节点的命令交给小主机，按 [grid/nodes.json](grid/nodes.json) 的 source 列表同步六个文件，回传后核对清单。仅复核已有节点时将 `$grid` 指到本目录的 `grid`，跳过节点生成。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/bridge-replay'
$grid = "$out/grid"
$base = git rev-parse HEAD
& $py code/src/ft_tc_bridge_nodes.py --base $base --workers 12 --output $grid
& $py code/src/ft_tc_bridge_bounds.py --output "$out/analytic.json"
& $py code/src/ft_tc_bridge_sections.py --output "$out/sections.json"
& $py code/src/ft_tc_bridge.py --input $grid --output "$out/proof.json"
& $py code/src/ft_tc_bridge_join.py --input $out --output "$out/joined.json"
& $py code/src/ft_tc_bridge_hot.py --workers 4 --output "$out/hot.json"
& $py code/src/ft_tc_bridge_thermal_check.py --output "$out/thermal-check.json"
& $py code/src/ft_tc_bridge_thermal.py --input $out --output "$out/thermal.json"
& $py code/src/ft_tc_bridge_jump.py --input $out --output "$out/jump.json"
& $py code/src/ft_tc_bridge_rings.py --input $out --output "$out/rings.json"
& $py code/src/ft_tc_bridge_plot.py --output "$out/bridge.png"
& $py code/src/ft_tc_bridge_reentry_plot.py --output "$out/reentry.png"
~~~

绘图程序固定读取本次已审计的记录。复算时按数值区间、覆盖和符号比较，提交基线、路径、耗时和压缩头可能不同。程序读取的输入及调用方哈希见各输出。区间方向、漏段、解析预算、谱矩阈值及双键对照等回归检查随 `python -m unittest discover -s code/tests` 执行。
