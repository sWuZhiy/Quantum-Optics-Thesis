# FT-TC 低纵场三临界交点、有限环判读与共存峰

[主张与反证条件](../../../docs/claims.md#c04-低纵场交点与连续纵场的峰序) · [研究依据](../../../literature/reading-list.md#三临界点与热相界转向的先例) · [复核顺序](#复核顺序)

研究对象是[一维平衡单模量子链](../../../manuscript/theory/finite-t-crossing-fredholm.md#1-目标与记号)。取 $J=-0.2,\hbar=k_B=\omega=1$。纵场 $\Delta$ 与最近邻交换同轴，腔耦合到正交自旋分量。以下不同实验路径不能互相代用。带端点的区间是按模型假设、正则平衡和文中余项进行的计算机辅助检验。量子模拟器的模型读数与真实开放腔的输出还需单独建立关系。

## 1. 固定耦合，沿温度方向穿越几次

![固定耦合两种重入窗口中的位移及相对自由能](figures/phase.png)

[原图](figures/phase.svg) · [两端温度、跳幅和热量](roots/roots.json) · [全温根数及闭合律](../../../manuscript/theory/finite-t-crossing-roots.md) · [窗内 62 个温点](levels/profile.json)

横轴是温度。上排为平衡光子相干密度，一级边界有两个共存值。下排为正常态相对平衡态的每站自由能之差，正值意味着非零位移的平衡态更低。左右的数量级不同。各列的点来自独立的短环热迹及无限链行列式比较，连线仅引导视线。连续温区的覆盖另据 [roots](roots/README.md)。[双侧符号检验](levels/sides.json)独立夹住两窗宽度。

另取[上次定位的精确交点](../2027-01-01-ft-tc-scaleup/field/fold.json)参数。用 [scaling](scaling/README.md) 看局部相序、温窗宽度及共存热量的展开。用 [exact](exact/whole.json) 和 [band](band/cover.json) 看中心与整个参数带在小场区外有没有竞争谷。[阈值的极值轨迹](../../../manuscript/theory/finite-t-crossing-locus.md)分别使用[零场覆盖](locus/atlas.json)、[四次项](locus/sign.json)和[全场检验](locus/guard.json)。同样的相切在其他模型中可能给出不同穿越次数，见[对照组](comparison/README.md)。

## 2. 有真重入时，需要多大系统才能分辨

- [有限宽度](roots/detect/README.md)分别检验单次判断、固定阈值重复计数和分温区总能量读数。图示见[不同判决门限](roots/detect/thresholds.png)及[制备代价](roots/detect/resources.png)。
- [温窗闭合](../../../manuscript/theory/finite-t-crossing-roots-resources.md)令 $W=T_{\rm out}-T_{\rm in}$ 趋零，比较三温联合成功率和两根处直接读热的成本。
- [交点邻域](scaling/README.md)还有沿纵场路径抵消潜热首项的例子。这里的窗口与前两项描述的控制变量有区别。核对时先确定哪些量固定、哪些量随 $N$ 或 $W$ 改变。

## 3. 没有热力学相变时，光场会不会给出负四阶比

![单谷中真实光场的尺寸依赖及表观跳幅](figures/one_well.png)

[原图](figures/one_well.svg) · [单谷的连续证明](../../../manuscript/theory/finite-t-crossing-monotone.md) · [全量子环](quadrature/README.md) · [独立虚时抽样](numerical/README.md)

左图连续线使用非零模二次近似。圆点加入非线性重加权。竖条按单时刻光场的量子包围绘制，横坐标是实际的周期环长。右图把冷侧的二、四阶矩强行解释为已知空腔高斯加三点质量时，读取跳幅与四阶比的共同包围。矩形只表示各自区间的笛卡尔积。若要检验这类反演本身，用[有限分辨率检验](../../../manuscript/theory/finite-t-crossing-scaling-clip.md)。[参数漂移](single/calibration.json)、[衰减和附加噪声](single/loss.json)、[四路读数](single/split.json)采用各自的误差假设，不能直接叠加各项最大允许偏差。

对固定有限小数参数，另列[十二个量子环检查点](quadrature/snapshots/)与[整个测温区间的渐近定号](quadrature/window.json)。[有限环上的零点怎样移动](../../../manuscript/theory/finite-t-crossing-window.md)给出误差估计。两套算法比较的是同一物理量的有限尺寸与极限首项，不能用首项近似近零区域的小环数值。

![六次势的变号界与交点标度温扫](figures/family.png)

[原图](figures/family.svg) · [标度变量](../../../manuscript/theory/finite-t-crossing-binder.md) · [变号判据](../../../manuscript/theory/finite-t-crossing-family.md) · [有限环到极限](../../../manuscript/theory/finite-t-crossing-readout.md)

此图改为精确交点附近随尺寸移动的温度。左侧纵坐标含一个额外乘数 $b$，严格递减判据作用于未乘 $b$ 的函数 $s_c(b)$。虚线为本链的中心路径。右侧沿降温方向读取四阶比。绘图曲线使用浮点积分，给出根数、极小值以及余项的是 [limit](readout/limit.json)、[family](readout/family.json) 及[独立整数复算](readout/integer/)。另见[有限偏离](readout/tilted.json)与[侧谷的可见性](levels/well.json)。

## 4. 改沿共存线，怎样同时读光峰和热峰

![共存线两峰与可用的共同读数](figures/trade.png)

[原图](figures/trade.svg) · [全温峰序与连续纵场带](strip/README.md) · [优先级的影响](../../../manuscript/theory/finite-t-crossing-strip-priority.md) · [一个可用的温度与纵场窗口](strip/window.json)

此处的 $\Delta$ 在 $0.4$ 附近。每个温点都须相应改变 $g$ 以保持共存。左图取 $\Delta=0.398$ 并将两项各除以自己的峰值。右图对三种保留比例分别选首次可行的纵场，横纵轴用统一的绝对门槛归一化。图中标签的六位小数只用于识别方案，实际设定请用运行表的端点。本图中的“峰”指共存线上两种物理量的温度极大值，与光场分布直方图的峰数无关。

四张图均由[绘图脚本](../../../code/src/ft_tc_crossing_plot.py)读取同名 JSON 所列输入生成。图中连线与打印位数没有额外的认证精度。


## 复核顺序

从仓库根目录执行。使用项目环境的 Python（本轮为 3.12，运行记录含补丁号）。十分耗时的整表可直接用已归档文件，先检查其来源。`--index` 直接读取 Git 暂存内容，可识别 Windows 换行造成的签名变化。两次检查分别针对工作区和暂存区的已跟踪文件。脚本还检查压缩前后摘要、根的热量方向、图中 62 个全局比较点、六次标度族区间拼接和整数重算裕量。它不会代替数学推导的独立审阅。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$R = 'results/runs/2027-01-02-ft-tc-crossing'
& $py code/src/ft_tc_crossing_audit.py
& $py code/src/ft_tc_crossing_audit.py --index
& $py -m unittest discover -s code/tests
~~~

每项使用开发前的 Git 基线 `a45f41dfe9b1105a43522dcf8dd4f56da04bcb69`。新代码由记录内的 SHA-256 对应到随本报告提交的文件。此前的基线本身没有新增脚本。`seed=null` 的计算没有随机输入。请用新目录复算。程序会拒绝覆盖已存在的输出。节点脚本的 `--output` 是目录，计算汇总的输出一般是文件。不要把重算的文件放回原始记录。

### 用原始节点重新分析

复用归档的二进制热迹和节点，独立顺序见[根数](roots/README.md)、[温窗与判决](roots/detect/README.md)、[交点标度](scaling/README.md)、[量子界](quadrature/README.md)、[共存峰](strip/README.md)、[比较模型](comparison/README.md)与[非线性抽样](numerical/README.md)。下方命令从既有输入分别出发，各级可单独执行。测试输出在项目 `tmp/`。若需要从头逐级接力，第二级开始的 `--input` 等参数要相应替换成新目录。

~~~powershell
$out = 'tmp/check-crossing'
New-Item -ItemType Directory -Path $out -ErrorAction Stop
& $py code/src/ft_tc_crossing_atlas.py --output "$out/atlas.json"
& $py code/src/ft_tc_crossing_locus.py --fold results/runs/2027-01-01-ft-tc-scaleup/field/fold.json --atlas $R/locus/atlas.json --output "$out/locus.json"
& $py code/src/ft_tc_crossing_guard.py --input $R/minors/results --sign $R/locus/sign.json --output "$out/guard.json"
& $py code/src/ft_tc_crossing_exact.py --input $R/exact/nodes/results --region $R/scaling/region.json --fold results/runs/2027-01-01-ft-tc-scaleup/field/fold.json --output "$out/exact.json"
& $py code/src/ft_tc_crossing_band.py --input $R/band/nodes/results --output "$out/band.json"
& $py code/src/ft_tc_crossing_sides.py --input $R/moments/traces --output "$out/sides.json"
& $py code/src/ft_tc_crossing_well.py --input $R/moments/traces --fold results/runs/2027-01-01-ft-tc-scaleup/field/fold.json --output "$out/well.json"
& $py code/src/ft_tc_crossing_profile.py --input $R/moments/traces --anchors $R/roots/roots.json --output "$out/profile.json"
& $py code/src/ft_tc_crossing_binder.py --curves $R/comparison/curves.json --output "$out/binder.json"
& $py code/src/ft_tc_crossing_family.py --output "$out/family.json"
& $py code/src/ft_tc_crossing_monotone.py --input $R/moments/traces --output "$out/monotone.json"
& $py code/src/ft_tc_crossing_readout.py --limit $R/readout/limit.json --output "$out/readout.json"
& $py code/src/ft_tc_crossing_detune.py --limit $R/readout/limit.json --monotone $R/readout/monotone.json --output "$out/detune.json"
& $py code/src/ft_tc_crossing_single.py --input $R/moments/traces --band $R/band/cover.json --fold results/runs/2027-01-01-ft-tc-scaleup/field/fold.json --output "$out/single.json"
& $py code/src/ft_tc_crossing_single_band.py --input $R/single/nodes/results --traces $R/moments/traces --single $R/readout/single.json --output "$out/single_band.json"
& $py code/src/ft_tc_crossing_calibration.py --rounded $R/quadrature/rounded.json --band $R/single/thermal.json --guard $R/band/cover.json --fold results/runs/2027-01-01-ft-tc-scaleup/field/fold.json --output "$out/calibration.json"
& $py code/src/ft_tc_crossing_loss.py --rounded $R/quadrature/rounded.json --calib $R/single/calibration.json --output "$out/loss.json"
& $py code/src/ft_tc_crossing_split.py --rounded $R/quadrature/rounded.json --calib $R/single/calibration.json --output "$out/split.json"
& $py code/src/ft_tc_crossing_plot.py --input $R --output "$out/figures"
~~~

### 从原始程序再生热迹

下面是便携的串行命令。若要并行，可按任务号拆开。小主机上原命令保存在各子目录的 `register.ps1` 中，`watch.ps1` 为只读监督。旧脚本含原主机名、一次性任务名和工作目录，移机优先用 Python 入口。

~~~powershell
$w = 'tmp/rebuild-crossing'
New-Item -ItemType Directory -Path $w -ErrorAction Stop
foreach ($set in 'weak','strong') {
    & $py code/src/ft_tc_crossing_moments.py --label $set --n 1 2 3 4 5 6 7 8 --output "$w/traces"
}
& $py code/src/ft_tc_crossing_minors.py --output "$w/minors"
foreach ($j in 0..7) {
    & $py code/src/ft_tc_crossing_exact_nodes.py --panel $j --output "$w/exact/$j"
    & $py code/src/ft_tc_crossing_band_nodes.py --panel $j --output "$w/band"
}
foreach ($j in 0..3) {
    & $py code/src/ft_tc_crossing_single_nodes.py --id $j --input "$w/traces" --output "$w/single"
}
foreach ($j in 0..5) {
    & $py code/src/ft_tc_crossing_family_integer.py --input "$R/readout/family.json" --id $j --output "$w/integer"
}
~~~
