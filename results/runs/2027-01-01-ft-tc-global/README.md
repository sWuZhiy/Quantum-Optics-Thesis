# 2027-01-01　无限链全横场起始与低温转折

[主张边界](../../../docs/claims.md#c04-全场起始与低温切触) · [上轮零场根与符号](../2027-01-01-ft-tc-enclosure/README.md) · [理论起点](../../../manuscript/theory/finite-t-onset-component.md)

平衡单模量子 Dicke–Ising 链，泡利矩阵，$J=-0.2$，$\omega=\hbar=k_B=1$，$h=4g|\varphi|$。全文在每个 $(T,\Delta)$ 固定后单独增大 $g$。全场指连续扫描变量 $h$ 的范围。表中坐标和百分比为近似展示，取界时使用原始十进制端点。

## 1. 全场检验

在 $g=g_{\rm local}$ 处，比较 $D_g(h)=h^2/(16g^2)+f(h)-f(0)$ 与零。用[移位舒尔补（Schur complement）及三站周期迹](../../../manuscript/theory/finite-t-global-schur.md)给出无限链谱上界，验证至 $h=1/(4a)$，其中 $a=-a_2$。之后由范数界严格递增。对准确四阶根只在根上消去行列式二次项，不能把根框中所有参数都视作根。

| 批次 | 正四阶样本 | 精确四阶根 | 转折 | 仅限框内非负四阶子集 | 仅查 $h\ge .05$ |
|---|---:|---:|---:|---:|---:|
| [连续侧](continuous.json) | 13 | 16 | 1 | 2 | 0 |
| [低温侧](touch.json) | 2 | 11 | 1 | 1 | 4 |

截断阶数 $d=40$，以 [$d=46$ 连续侧](repeat/continuous.json)和[低温侧](repeat/touch.json)复核。每阶 51 项，各用 52 段舒尔补与 54 段周期迹。场幂余项按阶单独包围，复算的意义是改变截断后判定一致。原有小场截止不再留下有限场缺口。所有正下界均为各自充分条件的裕量，不能当作直接的自由能差。覆盖和校验见[合并记录](summary.json)。

| 截面或转折 | $T$ | $\Delta$ | $g_{\rm local}=g_c$ |
|---|---:|---:|---:|
| 主截面 | .25726361627468 | .2 | .488802043100 |
| 上支拱顶 | .25747411809959 | .21300378327717 | .493056856554 |
| 低温切触 | .12559936384997 | .40025851482673 | .547746133096 |

[直接矩阵指数](direct.json)独立用活跃格点子集容斥，检查五组参数的短段矩、双键量和周期迹。两种十进制精度下 100 项全部在包围内。这是短段实现的数值校验，不提供矩形全场证明。

## 2. 低温矩形

$T\in[.10,.14]$、$\Delta\in[.4001,.40026]$。从 [512 个节点](grid/nodes.json)按[解析余项及导数界](../../../manuscript/theory/finite-t-rectangle.md)验证节点之间的连续参数，结果在 [rectangle.json](rectangle.json)。运行时本机重算编号 0、256、511，逐项相同。

- 14 个逆温区间覆盖四阶系数 $F$ 的导数符号。$F_\Delta>0.04519$。两端 $F>0$，随 $\beta$ 增加先有 $F_\beta<0$，中间段 $F_{\beta\beta}>0$，最后 $F_\beta>0$。每个纵场恰有一个温度极小点，极小值随纵场严格上升。旧证书的切触框在凸段内，给出唯一汇合。
- 另 11 个逆温区间各自覆盖整个纵场范围。$x=h^2\in[0,1.6]$ 分为 26 个舒尔补和 28 个周期迹单元，已扣除统一的 $10^{-8}$ 插值误差。$a>0.20827$ 保证截止足够。舒尔补单元的三次余项 $H>0.1095$，周期迹单元的 $R_3>6.52\times10^{-6}$。含零单元都由舒尔补通过，因此在全部精确根上 $a_6>0$。
- 由负四阶充分条件和非负四阶子集上的全场排除，$F<0$ 恰对应一级起始。$F>0$ 为普通连续起始，$F=0$ 为六阶稳定的连续起始。三临界线在切触点光滑，投影到纵场轴时达到局部最大。切触框取自[先前独立定位](../2027-01-01-ft-tc-enclosure/certificate.json)，验收新增的是全场排除和矩形内唯一性。

![低温逐点增大耦合时的起始阶数](rectangle.png)

图中橙色竖线由四组根框夹定。虚线按插值多项式逐温浮点求根，仅示意轮廓。绘图前复核程序从归档的 512 个节点重新计算每个区间下界，结论不依赖绘图精度。

## 3. 一级共存

固定 $T=.12559936$。[小场夹定](pocket.json)从 $h^{10}$ 改进至 $h^{12}$，比较两次解的包含关系。用导数与凹性在 $[0,.05]$ 定位唯一最大点，另查 $.05\le h\le .08$。与从 $.05$ 起的[外场排除](touch.json)相交。详见[定位、余项与历史同坐标比较](../../../manuscript/theory/finite-t-pocket-numeric.md)。下表给出 [summary.json](summary.json) 中 joined 的圆整值，跳幅指 $|\varphi|$ 的单侧极限。深度直接用区间端点算，不能用表中舍入的耦合再相减。

| $\Delta$ | $g_c$ | $g_{\rm local}-g_c$ | 跳幅 |
|---:|---:|---:|---:|
| .4001 | .5477098891873 | $1.92389\times10^{-9}$ | .0092000 |
| .4002 | .5477327546160 | $2.62123\times10^{-10}$ | .00558979 |
| .40024 | .5477419000778 | $2.62413\times10^{-11}$ | .00314432 |
| .40025851 | .5477461320030 | $1.78336\times10^{-18}$ | .0000507685 |

## 4. 宽度修正

[两根间的负号证书](../2027-01-01-ft-tc-enclosure/certificate.json)保证内部一级，本次全场检验证明两根处为连续起始。因此两根之差就是该连通分支的宽度，无需假定整张图只有一块一级区。上支 7 个纵场宽度与低温 4 个温区宽度见 [summary.json](summary.json) 中 widths。

![两种投影的宽度及其相对首项的偏差](widths.png)

由[转折处的混合导数](../../../manuscript/theory/finite-t-fold-continuation.md#5-两个转折处的宽度修正怎样计算)计算 $W=C\sqrt{s}(1+Ks+O(s^2))$，全程未使用宽度拟合。[系数与逐条比较](correction.json)在上支给出 $K\in[-3.075210,-3.075209]$，低温给出 $K\in[694.8463,694.8470]$。下表取 $100(W/W_{\rm pred}-1)$。全部 11 条截面的修正后绝对偏差均小于首项的绝对偏差。没有给出适用于任意距离的统一高阶余项界。

| 截面 | 首项偏差 | 加入 $Ks$ 后 |
|---|---:|---:|
| $T=.247$ | −3.218% | +0.00317% |
| $T=.2572$ | −0.0843% | 约 +0.0000013% |
| $\Delta=.4001$ | +17.206% | +5.578% |
| $\Delta=.4002$ | +4.630% | +0.542% |
| $\Delta=.40024$ | +1.337% | +0.0496% |

## 5. 复算

基线 610a37b2fdaeff93fa181bd5dc73b9e5fed21b38 加本目录同次提交源码，运行时的源码与输入摘要保存在各记录中。无随机采样。短段、合并和插值复核在本机执行，节点在 qopt-worker 的一次性计划任务 fttc-rectangle-610a37b-v1 中以 10 进程运行。[回传清单](grid/SHA256SUMS)包含原始节点、元数据、状态和两份日志。压缩时间戳与运行版本等元数据在重跑时会变化。

三份历史 N14 对照输入在 Git 内使用 LF，本轮 Windows 工作区为 CRLF。pocket.json 保留读取时的文件摘要，合并器会核验原字节或只转换行尾后的摘要。新节点与本轮计算输入按字节校验。

在仓库根目录运行。以下示例用新目录写出复算结果。合并器和作图程序按固定路径校验已归档的输入。要从新计算结果重新合并，应在独立工作副本中按原目录结构放置结果，保留原始归档不动。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$run = 'results/runs/2027-01-01-ft-tc-global'
$out = 'tmp/ft-tc-global-replay'
New-Item -ItemType Directory -Path $out -ErrorAction Stop | Out-Null
foreach ($stage in 'continuous','touch') {
    & $py code/src/ft_tc_global_report.py --stage $stage --degree 40 --workers 2 --output "$out/$stage.json"
    & $py code/src/ft_tc_global_report.py --stage $stage --degree 46 --workers 2 --output "$out/repeat/$stage.json"
}
& $py code/src/ft_tc_pocket_numeric.py --output "$out/pocket.json"
& $py code/src/ft_tc_direct_audit.py --output "$out/direct.json"
& $py code/src/ft_tc_global_join.py --output "$out/summary.json"
& $py code/src/ft_tc_rectangle.py --input "$run/grid" --output "$out/rectangle.json"
& $py code/src/ft_tc_fold_correction.py --summary "$run/summary.json" --output "$out/correction.json"
& $py code/src/ft_tc_global_plot.py "$out/widths.png"
& $py code/src/ft_tc_rectangle_plot.py --output "$out/rectangle.png"
~~~

重生成 512 个节点时把对应源文件放在同一目录，以工作机的项目解释器运行。若在仓库中复算，可另用以下命令。

~~~powershell
& $py code/src/ft_tc_rectangle_nodes.py --output "$out/grid" --workers 10 --base (git rev-parse HEAD)
& $py code/src/ft_tc_rectangle.py --input "$out/grid" --output "$out/replayed.json"
~~~
