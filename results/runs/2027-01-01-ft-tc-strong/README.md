# 两条强信号截面的全温相界与有限尺寸读出

2027-01-01。代码基线 `d6bada40314991b62e0dc9ec17f395e0974ac9aa`，新增程序、输入和结果同批提交。周期一维平衡 Dicke–Ising 链，泡利矩阵交换常数 $J=-0.2$，$\omega=k_B=\hbar=1$。确定性计算，无随机采样。以下表值经过舍入，精确界用链接的区间结果。对外表述见 [C04](../../../docs/claims.md#c04-强信号共存峰与有限尺寸辨识)。

![两个固定纵场的正常态边界、峰位分离、信号与精确均值尺寸界](plot.png)

[图源](../../../code/src/ft_tc_strong_plot.py)使用[十八阶曲线样点](curves.json)。A 的浅色冷段在图的比例下显示共存耦合包围，不意味着斜率为零。B 比较 0.3985 的归一化响应。C 从 $T=0.06$ 绘至变阶点。D 的空心点是必要条件，实心点是同窗充分条件，两点之间的区间尚未判定。

## 1. 固定耦合升温时看什么

**只想先跑一条线**，可选 $\Delta=0.3985,\ g=0.547294$。从零温升温，正常相在 $T\simeq0.1386728974$ 经一级跃迁进入超辐射相，约在 $0.3632718111$ 连续退出。入口的每站相干光子数跳幅 $P\simeq8.39633\times10^{-4}$，腔位移跳幅 $\sqrt P\simeq0.0289764$，每站吸收潜热 $Q\simeq2.17007\times10^{-6}$。这组数字来自固定耦合求根。[二十阶连接](join10.json)另验了两端的耦合偏移。

| 固定纵场 | 固定耦合的可用区间 | 入口温度范围，向外取整 | 入口的两项信号各自至少保留 | 同时满足的绝对门槛 |
|---|---|---|---:|---|
| 0.3985 | [0.547293, 0.547295] | [0.1384759, 0.1388682] | 89% | $P\ge0.0008,\ Q\ge0.000002$ |
| 0.3995 | [0.547543, 0.547547] | [0.1334381, 0.1344224] | 90% | $P\ge0.00035,\ Q\ge0.0000007$ |

每行选定一个耦合后温度由相界决定。表中的范围不能当成同时任意改变两个控制量的矩形。窗口为设计选择，未计实验噪声。较大的耦合容差足以选中一段强信号相界，**提取幅度**还要更精确地定位该相界。

### 两种峰的分离

在每个纵场上沿共存曲线改变 $T,g_c(T)$。两峰指不同响应各自最大的两个点，与单个光场分布中的双峰无关。折中点取 $\min(P/P_{\max},Q/Q_{\max})$ 最大处。

| $\Delta$ | 位置 | $T$ | $g_c$ | $10^3 P$ | $10^6 Q$ |
|---|---|---:|---:|---:|---:|
| 0.3985 | 光子峰 | 0.125074983 | 0.547345072 | 0.938463 | 1.107815 |
| | 折中 | 0.138621238 | 0.547294263 | 0.840515 | 2.166642 |
| | 潜热峰 | 0.145137801 | 0.547256132 | 0.685705 | 2.419129 |
| 0.3995 | 光子峰 | 0.125373329 | 0.547573234 | 0.404936 | 0.481653 |
| | 折中 | 0.133707049 | 0.547545926 | 0.372575 | 0.731561 |
| | 潜热峰 | 0.138399405 | 0.547524830 | 0.315107 | 0.795102 |

- 0.3985 的峰间温差约 0.020063，耦合差 $8.89394\times10^{-5}$。按各自峰值归一化，两个位置的光子反差为 26.93%，潜热反差为 54.21%。和 [0.40005 的两端基准](../2027-01-01-ft-tc-deep/series10.json)比较，$P_{\max},Q_{\max}$ 和耦合峰距分别为原来的 8.43、14.67、4.90 倍。
- 0.3985 的最佳共同保留率为 89.5629%，同时达到 90% 的区间为空。同时达到 85% 的入口温度约从 0.1370532 到 0.1408544。0.3995 的峰距为 $4.84040\times10^{-5}$，最佳共同保留率为 92.0084%。只看百分比会忽略第二行纵场的绝对信号更小。
- [十八阶峰](peaks9.json)、[联合窗口](trade9.json)、[全域连接](join9.json)覆盖两条截面。[二十阶峰](peaks10.json)和[窗口复算](trade10.json)覆盖 0.3985。耦合峰距区间宽度再缩小超过 38 倍。该次复核使用相邻环的多对消项，详见[谱与区间方法](../../../manuscript/theory/finite-t-strong-peaks.md)。只用 11、12 站消全部低阶项的试算没有通过低温导数检验，未用作结果。
- [相界斜率回算测试](../../../code/tests/test_ft_tc_strong_peaks.py)从每条一级曲线中剔除额外插入的三个目标点，只用 193 个等距节点及隔点保留的 97 个节点分别插值 $g_c$ 和 $P$。利用 $Q=-2TP(\mathrm{d}g_c/\mathrm{d}T)/g_c$ 回算光子峰、潜热峰与折中点的潜热，比较时才使用对应的 $Q$。这是对单位、符号和曲线取样的一致性检查，仍共用底层谱数据，不能替代区间误差分析。

### 全温覆盖的含义

| $\Delta$ | $g_c(0)$ | 正温变阶 $(T_+,g_*)$ | 连续边界最低点 $(T_m,g_m)$ |
|---|---:|---|---|
| 0.3985 | 0.547379952 | (0.158565897, 0.547141790) | (0.291660343, 0.544552413) |
| 0.3995 | 0.547608418 | (0.149543503, 0.547454346) | (0.291632920, 0.544803780) |

[冷段](cold.json)对 $0\le T\le0.06$ 的所有全局解排除零位移极限的抢先失稳，约束 $P,|Q|,M$。该段各最大值均不能超越内部峰。还未证明冷段有限位移解唯一或 $Q$ 在所有 $T>0$ 恒正。从 0.06 向上，[全场比较](window.json)与[共存极值](peaks9.json)证明一级边界处的非零位移在端点连续趋零，并验证此后的连续相界，包含 $\beta\to0$ 的高温极限。这里的全温覆盖指正常态边界，未分类任意两条非零位移支之间的竞争。

另在 $0<g-g_m\le10^{-6}$ 的双连续重入窗口，[温宽和光子峰位](window-fold.json)给出 $T_b<T_{\rm mid}<T_m$，$(T_{\rm mid}-T_b)/W^2>0.75$，$1.3<n_{\max}/W^2<1.4$。其中 $W$ 是两次连续相变的温度差，$T_b$ 为光子密度最大处，$T_{\rm mid}$ 为入口和出口的温度中点。这两次连续转变没有潜热。推导见[冷段](../../../manuscript/theory/finite-t-strong-cold.md)、[远场与高温](../../../manuscript/theory/finite-t-strong-window.md)、[窗口合并](../../../manuscript/theory/finite-t-strong-window-fold.md)。

## 2. 有限系统究竟测到了什么

### 能人为匹配一个跳幅的负对照

[有限谱](worker/)按六个设置分别在 $N=6,8,10,12$ 计算完整的投影量子热态。两个光子截止为 24 和 30 个能级。每个设置找两种半温窗，使原始光子差或原始内能差分别等于理论目标。以 [0.3985 光子峰](worker/3985-P/signal.json)的 12 自旋为例，得到下表。

| 选择半温窗的标准 | 半温窗 | 光子差 / $P$ | 内能差 / $Q$ |
|---|---:|---:|---:|
| 原始光子差匹配 | 0.0019781 | 1 | 209.11 |
| 原始内能差匹配 | 0.000009461 | 0.00478 | 1 |

前一行半窗减半后，光子差只剩原来的约 50.001%。另把两端标签遮住，仅靠一次完整能量读出的最优误判率约为 49.54%。在投影模型内，想把等先验误判率降至 5%，即使测完整能量，按亲和系数估计也至少要约 9451 份同标签独立样本。只测光子数时同一估计给出 66388 份。这些是浮点数值诊断。两截止核对和纵场间比较见[汇总](discrimination.json)及[推导](../../../manuscript/theory/finite-t-strong-discrimination.md)。不能从这个小环的差值或一次分布推断热力学跃迁阶数。

### 三项不同的资源问题

**① 同一耦合，两种温度的热均值。** 严格固定共存耦合，比较 $t\pm\tau$。光子数扣去空腔背景，内能扣去零横场自旋背景。对两项精确均值差同时要求 5% 精度。[必要与充分条件表](../../../manuscript/theory/finite-t-strong-cold-variance.md#1-得到的必要规模)列出六个设置逐项指标。

以 0.3985 折中点为例，$\tau=7.486\times10^{-7}$。由[响应积分与正规序光子矩](discrimination.json)先排除 $N<158832$，再由[位移尾概率与六环迹](cold_variance.json)把必要条件提高到 $N\ge5599851947$。[精确热均值](size_mean.json)的充分条件是 $N\ge1188966804862$。两者仍相隔约 212 倍。改变温窗需要重算。这里只处理热平均准确度，尚未加入抽样误差。

若问题改成从一个未知标签的样品判断冷热，已知理论 $Q$ 后可用总能量阈值。相同折中温窗内 $N\ge170517656954$ 可保证两类误判率各低于 5%。[八位小数的固定阈值](discrimination.json)也已复验。若还要求修正热均值正确，则 $N m\ge29616145327$，$m$ 为同一未知标签下独立制备的份数。[两温判别的条件](../../../manuscript/theory/finite-t-strong-thermometry.md)与[记录](thermometry.json)不可替代跳幅测量。

**② 固定温度，先定位再调耦合。** 同温基准 $\Delta=0.3985,T=0.125$ 下，采用 21 次定位和两侧各 101 次正交量读数，5% 光子跳幅的[原充分值](../2027-01-01-ft-tc-deep/center.json)为 $5\times10^{12}$。保持设置、仅收紧证明后为 $9.422\times10^{11}$，调节定位容许带和两侧偏移后为 $2.894\times10^{11}$。同一对比的充分规模降低约 17.3 倍。见[设计](size.json)和[推导](../../../manuscript/theory/finite-t-strong-size.md)。

把热力学预测的三个温度作为已知设置，加上每处左右两次斜率定位，使用[测量回调](../../../code/src/ft_tc_strong_size_slope.py)间接求潜热。[三点比较](size_slope.json)在 0.3985 的 `retuned` 档给出共同 $N\ge7.81\times10^{11}$，各 251 次，共 753 次。假设每次独立平衡制备，温度、耦合偏差分别不超过 $3\times10^{-8},10^{-10}$，两侧增益误差不超过 0.02%，定位时不超过 0.5%。任一保证失败的并界小于 $1.208\times10^{-7}$。这足以区分两种相反的三点排序，不能从三次设置发现全曲线峰位。放宽偏差和 0.3995 的条件另见[斜率协议](../../../manuscript/theory/finite-t-strong-size-slope.md)。尚无真实设备数据，未计热化时间或独立性损失。

**③ 在共存点数峰谷窗。** 0.3985 折中点准确共存，预设峰窗相对相邻谷窗的概率比至少为 8 的充分值为 $N=7.12\times10^9$。在该尺寸，按[计数检验](../../../manuscript/theory/finite-t-strong-size-bins.md)给出的独立制备预算为 3183 次。[各设置与误差带](size_bins.json)报告的是积分概率，不能据此证明概率密度有三个极大或推断跳幅已经能准确恢复。

先例、全文位置与未决问题见[文献对照](../../../literature/reading-list.md#有限尺寸伪信号与跳幅估计)。

## 3. 复算入口

在项目根目录运行。首选直接检查随仓库提交的结果和输入。输出写入新文件。以下 `--replay` 会从已保留的整数迹、热谱和远场节点重算 19 项确定性分析，逐字段比较（排除当前提交号和解释器版本）。省略此选项只核查来源和完成状态。审计本身不重新对角化 12 站振子系统，也不构成数学证明的独立复核。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$run = 'results/runs/2027-01-01-ft-tc-strong'
$check = Join-Path 'tmp' ('strong-audit-' + [guid]::NewGuid().ToString('N'))
& $py code/src/ft_tc_strong_audit.py --input $run --output "$check/audit.json" --replay
& $py -m unittest discover -s code/tests -p 'test_ft_tc_strong_*.py'
```

从头重算中间结果时，以旧结果为只读输入。上一阶段的 `series10.json`、`slice_refined.json` 和读出协议按各自的哈希保留。输出目录与旧记录同级，便于读取该基准。每步若失败应停下定位原因。单机重新生成整数迹和六组热谱开销较大，以下流程直接复制这些小主机输入。

```powershell
$d = 'results/runs/2027-01-01-ft-tc-deep'
$s = Join-Path 'results/runs' ('strong-check-' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $s -ErrorAction Stop | Out-Null
Copy-Item -LiteralPath "$run/worker" -Destination $s -Recurse
& $py code/src/ft_tc_strong_cold.py --reference "$d/slice_refined.json" --output "$s/cold.json"
& $py code/src/ft_tc_strong_window_nodes.py --output $s cold root warm hot neighbor neighbor-root
& $py code/src/ft_tc_strong_window_more.py --output $s
& $py code/src/ft_tc_strong_window.py --input $s --output "$s/window.json"
& $py code/src/ft_tc_strong_window_fold.py --input $s --output "$s/window-fold.json"
foreach ($k in 8,9) {
    & $py code/src/ft_tc_strong_moments.py --input $s --order $k --output "$s/moments$k.json"
    if ($LASTEXITCODE) { throw "moments $k" }
}
& $py code/src/ft_tc_strong_conditioned.py --input $s --output "$s/moments10.json"
foreach ($k in 9,10) {
    foreach ($name in 'peaks','trade','join') {
        & $py "code/src/ft_tc_strong_$name.py" --input $s --order $k --output "$s/$name$k.json"
        if ($LASTEXITCODE) { throw "$name $k" }
    }
}
foreach ($name in 'size','size_bins') {
    & $py "code/src/ft_tc_strong_$name.py" --input $d --peaks "$s/peaks9.json" --output "$s/$name.json"
    if ($LASTEXITCODE) { throw $name }
}
foreach ($name in 'size_mean','size_slope','thermometry','discrimination','cold_variance','curves','plot','audit') {
    & $py "code/src/ft_tc_strong_$name.py" --input $s --output "$s/$name.json"
    if ($LASTEXITCODE) { throw $name }
}
```

### 小主机与复核边界

两组调度都用 `qopt-worker` 上 D 盘项目解释器和独立目录。七个整数迹任务按[启动](worker/run.ps1)及[只读检查](worker/watch.ps1)的方式运行，六个完整量子热谱任务用[第二批启动](worker/signal.ps1)及[只读检查](worker/observe.ps1)。这些脚本保留原始任务标识。新作业需在副本中同时更换远端目录和任务名，旧目录不会被覆盖。每个任务回传独立结果、状态和输出日志。热谱采用实驻波基底与单线程 evr 求解。通用环境中可单独复算一组，使用空闲输出路径。

```powershell
& $py code/src/ft_tc_strong_trace.py --delta 0.3985 --n 12 --output "$check/trace.json"
& $py code/src/ft_tc_strong_signal.py --delta 0.3985 --station joint --output "$check/signal.json"
```

[汇总检查](audit.json)包括两组任务内原始结果与执行文件的 SHA-256 以及本轮分项记录。温区外推和光子截断策略的适用范围见各方法文档。尺寸界及作图均使用两个截面共有的十八阶证书，正文表值以可用的最高阶复核。
