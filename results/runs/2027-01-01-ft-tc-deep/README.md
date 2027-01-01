# 低纵场共存与有限量子光场读出

2027-01-01 · 基线 `894047b30871cb483e2f4f82dd1d74f0be1a599a`。程序与本次输出一同提交。单位 $\hbar=k_B=\omega=1$、$J=-0.2$，周期一维平衡链。证据边界统一见 [C04](../../../docs/claims.md#c04-热背景与跳幅提取)。下表的 $P$ 是每站相干光子密度跳幅，$Q$ 是每站潜热。$N$ 是系统自旋数，样本数是独立热平衡制备次数。

![升温入口、热背景、同温增益与抽样条件](plot.png)

[制图数据、源文件哈希和字体](plot.json) · [生成脚本](../../../code/src/ft_tc_deep_plot.py)

## 1. 仍有两个入口变阶点的截面

$\Delta=0.40005$，$g\in[0.547643,0.547733]$，从 $T=0.09$ 起升温。两个变阶点分别约为 $(T_-,g_R)=(0.0945368271,0.5477323367)$ 和 $(T_+,g_L)=(0.1397887892,0.5476438023)$。一级入口位于两个耦合值之间，高温连续退出。详见[全场排除](../../../manuscript/theory/finite-t-deep-window.md)与[共存支](../../../manuscript/theory/finite-t-deep-peaks.md)。

| 所在设置 | $T$ | $g_c$ | $P$ | $Q$ |
|---|---:|---:|---:|---:|
| 0.40005 光子跳幅最大 | 0.12553725002 | 0.547698617635 | 1.11337535e−4 | 1.3298203e−7 |
| 0.40005 潜热最大 | 0.13143812173 | 0.547680479675 | 9.61533632e−5 | 1.6495084e−7 |
| 0.4001 光子跳幅最大 | 0.12555214594 | 0.547710012403 | 8.46412485e−5 | 1.0113394e−7 |
| 0.4001 潜热最大 | 0.13042090648 | 0.547695464477 | 7.46087598e−5 | 1.2051161e−7 |

表内为便于阅读的近似值，不能作仪器设定误差界。峰距由 $1.454793\times10^{-5}$ 增至 $1.813796\times10^{-5}$，增长 24.66%。$P$ 最大值增大 31.54%，$Q$ 最大值增大 36.87%。两处峰间按各自峰值计算的相对反差由 11.85%、16.08% 增至 13.64%、19.38%。

- [窗口](window.json)与[节点](window_nodes.json)包含逆温、场覆盖和高温出口。[下根渐近](../../../manuscript/theory/finite-t-deep-edge.md)的独立证据见 [edge.json](edge.json)。$\Delta\downarrow0.4$ 时，低温局部四次根趋于零，不能从单温增强推断两个有限温变阶点仍存在。
- [十四阶](moments.json)和[峰值比较](peaks.json)之后，以 10、11 自旋整数迹求[十八阶](series9.json)。两场峰距区间相对十四阶分别收紧超过 9989、17140 倍。再用 11、12 自旋迹在 0.40005 求[二十阶](series10.json)，峰距区间再收紧超过 101 倍。有限量子态界保留经独立核对的十八阶输入，适用于两个纵场。

## 2. 固定温度寻找较强信号

$T=0.125$，每个纵场各用自己的共存耦合。相对同温 0.40005 的增益来自[六个截面](slice.json)和[强化全场检查](slice_refined.json)。下表的区间向外取整。

| 纵场 | 光子跳幅倍数 | 潜热倍数 | 位移跳幅倍数 | 静态势垒倍数 |
|---|---:|---:|---:|---:|
| 0.3995 | 3.638–3.642 | 3.661–3.666 | 1.907–1.909 | 48.28–48.34 |
| 0.3985 | 8.417–8.457 | 8.572–8.614 | 2.901–2.908 | 602.45–604.21 |

[单温推导](../../../manuscript/theory/finite-t-deep-slice.md)使用[十四阶输入](slice_nodes.json)及[最强点十六阶](slice_more.json)。[局部导数](slice_band.json)与[远场排除](slice_far.json)还覆盖 $T=0.125\pm10^{-6}$。两低场的峰位与完整拓扑待验。

## 3. 怎样辨别热背景

以 [0.40005 光子峰附近的 12 自旋记录](worker/40005-P/light12-40005-P.json)为例，取实际计算温度 $0.12553725$，从 fine.data 读取每站光子数 $0.0605792755$。扣除 $1/[12(\exp(1/T)-1)]$ 后为 $0.0605503366$，仅扣去原读数的 0.0478%。余下的单点均值仍约为对应热力学跳幅的 544 倍。这个比值说明直接比较一个有限环的均值与相界两支之差会错得很远，不能把余量全都归为热光子或相干光子。

- **小环负对照。** [直接全谱](light.json)覆盖 $N=4,6,8,10$，[独立基底复算](light_replay.json)覆盖 912 个温点。$N=12$ 的[四份记录](worker/)都通过 24 与 30 个光子能级的比较，约化光场最大迹距离小于 $1.35\times10^{-8}$。在 0.40005 的光子峰附近，原始光子差和原始内能差分别在半窗约 $2.35\times10^{-4}$ 与 $1.13\times10^{-6}$ 达到各自的目标量级。两者不能同时吻合。详见[有限环对照](../../../manuscript/theory/finite-t-deep-light.md)、[同窗](light_joint.json)、[排序](light_order.json)及 [12 自旋同窗](light_joint12.json)、[排序](light_order12.json)。
- **同一耦合下跨温点。** [裸腔占据和双正交量](../../../manuscript/theory/finite-t-deep-bound.md)区分空腔背景与物质相关涨落。校正总内能还需减去零横场自旋背景。[两温点精确热均值](bound.json)在 0.40005 的光子峰、潜热峰分别用半窗 $1.6\times10^{-8}$、$9\times10^{-9}$，两量联合 2% 的充分规模上取整为 $1.115\times10^{16}$、$1.750\times10^{16}$，不含采样噪声。
- **静态模型的条件对照。** [扫温包](static-survey.json)、[盲反演](static.json)及[抽样](static-shots.json)只用于[静态零模模型](../../../manuscript/theory/finite-t-deep-static.md)。忽略抖动可能在高精度数据上仍产生系统偏差。这里唯一的随机实验种子为 270101，其他任务为确定性计算。

## 4. 从观察峰谷到提取跳幅

[量子窗口证明](../../../manuscript/theory/finite-t-deep-bins.md)中，[共存峰设置](bins.json)与[同温比较](bins_slice.json)分别给出正交读数落入指定区间的概率。固定 $T=0.125$、准确共存、同一窗宽定义和标尺误差下，峰窗相对相邻谷窗的概率至少为两倍的充分 $N$，在 0.40005、0.3995 和 0.3985 依次是 $3.47\times10^{12}$、$7.54\times10^{10}$、$6.37\times10^9$。最后一个点即使温度和耦合误差分别达到 $10^{-6}$ 和 $10^{-9}$，$7.65\times10^9$ 也足够。这里检验的是积分窗反差，未数概率密度的极值。

[同点条件中位数](median.json)需精密调谐。优先使用[相界两侧](../../../manuscript/theory/finite-t-deep-readout.md)各 101 次的位移平方中位数之差。[固定设置](sides.json)与[先搜索再测量](center.json)的 5% 跳幅误差目标如下。下列 $N$ 都是充分值，实际最小值未知。

| 设置 | 已知中心并按容差设定 | 先自定位中心 | 定位加两侧取样的独立制备次数 |
|---|---:|---:|---:|
| 0.40005 光子峰 | 5.23e14 | 8e15 | 27+202 |
| 0.40005 潜热峰 | 8.24e14 | 8e15 | 27+202 |
| 0.4001 光子峰 | 1.19e15 | 8e15 | 27+202 |
| 0.4001 潜热峰 | 1.76e15 | 8e15 | 27+202 |
| 0.3995 定温 | 1.14e13 | 5e13 | 23+202 |
| 0.3985 定温 | 9.68e11 | 5e12 | 21+202 |

以 0.3985 为例，自定位的 $T$ 误差限 $3\times10^{-8}$，$g$ 控制误差限 $10^{-10}$，两侧的增益误差限 0.02%。只用[定位器](../../../manuscript/theory/finite-t-deep-center.md)时不必知道准确的共存耦合，仍需指定温度、阈值、两侧偏移和充分的再热化时间。四个峰设置另用[各两次 17 轮定位](adapt.json)求[相界斜率](infer.json)，从 $Q=-2TP g_c'/g_c$ 间接估计潜热。它不等同于直接量热。

[完整测量接口](../../../code/src/ft_tc_deep_protocol.py)的 `estimate(design, n, measure)` 接受[不含目标答案的参数](protocol.json)中的一行和返回有符号正交量的回调。回调的三个参数是步骤、目标温度、目标耦合。单做 5% 档四个峰共需 1052 次。六处设置、两档精度完全分开测量，包括重复测斜率时共 3011 次，条件失败并界小于 $7.82\times10^{-7}$。接口测试使用确定性阶跃核对逻辑。项目没有采集这批大系统实测数据，也没有模拟这些规模的完整波函数。

## 5. 复算顺序

在仓库根目录运行 PowerShell，保留[上次较低纵场结果](../2027-01-01-ft-tc-lower/README.md)。下面的工作目录须为新目录，输出文件存在时程序会拒绝覆盖。若只审查本次记录，可直接跑最后的测试。重算时 Git 基线、时间、路径、软件和字体可能改变文件哈希，比较数值及区间时应保留自己的版本信息。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$run = 'results/runs/2027-01-01-ft-tc-deep'
$out = 'tmp/deep-replay'
New-Item -ItemType Directory -Path $out -ErrorAction Stop
Copy-Item -LiteralPath "$run/worker" -Destination "$out/worker" -Recurse
& $py code/src/ft_tc_deep_window_nodes.py --workers 2 --output "$out/window_nodes.json"
& $py code/src/ft_tc_deep_window.py --input "$out/window_nodes.json" --output "$out/window.json"
& $py code/src/ft_tc_deep_moments.py --output "$out/moments.json"
& $py code/src/ft_tc_deep_peaks.py --input $out --output "$out/peaks.json"
foreach ($order in 9,10) {
    & $py code/src/ft_tc_deep_series.py --input $out --order $order --output "$out/series$order.json"
}
& $py code/src/ft_tc_deep_edge.py --output "$out/edge.json"
& $py code/src/ft_tc_deep_slice_nodes.py --workers 2 --output "$out/slice_nodes.json"
& $py code/src/ft_tc_deep_slice.py --input "$out/slice_nodes.json" --output "$out/slice.json"
& $py code/src/ft_tc_deep_slice_more.py --output "$out/slice_more.json"
& $py code/src/ft_tc_deep_slice_refined.py --input $out --output "$out/slice_refined.json"
& $py code/src/ft_tc_deep_slice_band.py --input $out --output "$out/slice_band.json"
& $py code/src/ft_tc_deep_slice_far.py --workers 2 --input $out --output "$out/slice_far.json"
foreach ($name in 'bound','median','sides','center','infer','adapt','protocol','bins','bins_slice') {
    & $py "code/src/ft_tc_deep_$name.py" --input $out --output "$out/$name.json"
    if ($LASTEXITCODE) { throw $name }
}
& $py code/src/ft_tc_deep_static.py --input $out --output $out
& $py code/src/ft_tc_deep_static_shots.py --input $out --output "$out/static-shots.json"
& $py code/src/ft_tc_deep_light.py --output "$out/light.json"
& $py code/src/ft_tc_deep_light_replay.py --input "$out/light.json" --output "$out/light_replay.json"
$records = Get-ChildItem -LiteralPath "$out/worker" -Recurse -Filter 'light12-*.json' |
    Sort-Object FullName | Select-Object -ExpandProperty FullName
foreach ($name in 'joint','order') {
    & $py "code/src/ft_tc_deep_light_$name.py" --input "$out/light.json" --output "$out/light_$name.json"
    & $py "code/src/ft_tc_deep_light_$name.py" --input $records --output "$out/light_${name}12.json"
}
& $py code/src/ft_tc_deep_plot.py --input $out --output "$out/plot.json"
& $py -m unittest discover -s code/tests -p 'test_ft_tc_deep_*.py'
```

### 小主机的原始输入

上述流程复用已回传的五份整数迹和四份全量子谱计算。小主机用 D 盘项目环境，每组一个独立的任务计划程序作业，回传每组的 status.json、日志和结果，对照 SHA-256。两种任务分别见 [run.ps1](worker/run.ps1)、[run12.ps1](worker/run12.ps1) 与只读 [watch.ps1](worker/watch.ps1)、[watch12.ps1](worker/watch12.ps1)。这几份脚本保留原任务标识。再次远程启动前应在脚本副本内同时更新工作路径和任务名，避免覆盖或重启旧作业。早期两次 12 自旋求解在工作机的数值库调用期间异常终止，没有取其数据。最终采用 evr、驻波基底和显式分块求和，保留成功批次。通用重算指令如下，输出另选空目录。

```powershell
$raw = 'tmp/deep-worker-replay'
$base = '894047b30871cb483e2f4f82dd1d74f0be1a599a'
foreach ($id in '40005','4001') {
    $lengths = if ($id -eq '40005') { 10,11,12 } else { 10,11 }
    foreach ($n in $lengths) {
        & $py code/src/ft_tc_deep_trace.py --delta "0.$id" --n $n --output "$raw/$id-$n/trace.json"
    }
    foreach ($tag in 'P','Q') {
        & $py code/src/ft_tc_deep_light12_plain.py --driver evr --delta "0.$id" --station $tag --base $base --output "$raw/$id-$tag/light12-$id-$tag.json"
    }
}
```

通用指令不产生调度器记录。若改用此流程，第一段用 `$raw` 替代 `"$run/worker"` 作为复制源。避免把重算数据和上次调度记录混合。第二套脚本中的 base 用于复现本次版本标签，改代码后须同步更新。
