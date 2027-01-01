# 2027-01-01　上支变阶曲线的全场判定与独立复核

[证据范围](../../../docs/claims.md#c04-上支窗口与独立复核) · [全场拼接](../../../manuscript/theory/finite-t-upper.md) · [解析误差](../../../manuscript/theory/finite-t-upper-analytic.md) · [上一批低温结果](../2027-01-01-ft-tc-global/README.md)

平衡单模有效模型，泡利矩阵，$J=-.2$、$\hbar=k_B=\omega=1$，$h=4g|\varphi|$。每个点固定 $T,\Delta$，考察从小到大增加 $g$ 时的首次超辐射相变。以下均为热力学极限起始问题，数表按显示位数圆整。

## 1. 上支窗口

![上支变阶曲线和拱顶](upper.png)

$[.185,.26]_T\times[.12,.39]_\Delta$ 内，变阶温度 $U(\Delta)$ 在每个纵场上唯一。$T<U$ 为一级起始，$T>U$ 为普通连续起始。整个窗口内的唯一拱顶在 $(\Delta_p,T_p)\simeq(.213003783277169,.257474118099588)$。纵场为 $.213$ 的截面变阶温度比峰顶低约 $1.79\times10^{-11}$。图中虚线为数值求根和分段埃尔米特插值（Hermite interpolation）的示意，颜色表示起始阶数。相变阶数和唯一性来自全场检验，不能据此在没有给定 $g$ 时给系统指定实际平衡相。

[拼接审计](joined.json)核对参数覆盖、物理轴方向、场域接缝、原始文件摘要和转折范围。三个区域使用 [analytic.json](analytic.json) 中逐轴解析延拓和误差预算。每个区域的节点张量在逆温度、纵场两轴上变换，切比雪夫插值余项向外扣除。各组内再自适应验证连续参数。

| 参数区域 | 节点数 | 导数与符号检验子区间总数 | 全场检验 |
|---|---:|---:|---|
| [拱顶](cap-proof.json) | [2048](cap/nodes.json) | 163 | 297 个参数盒，另有 1 个外延盒。15 盒严格负四阶，283 盒用舒尔补 |
| [右侧](arm-proof.json) | [2048](arm/nodes.json) | 46 | 38 个参数盒，7 盒严格负四阶，31 盒用 68 个舒尔补场段和 67 个周期迹场段 |
| [左下](core-proof.json) | [4096](core.json) | 263 | 负号线向低温延伸，剩余小角由拱顶外延盒覆盖 |

左下所需的纵场上限为 $.138$，外延覆盖至 $.1384$，温度从 $.246$ 至 $.247$。右侧从 $.30$ 起，其余两块覆盖至 $.304$ 和 $.30$。在四阶非负子集上，零场单元必须通过舒尔补。场变量 $x=h^2$ 验证至拱顶 $1.2$、右侧 $1.45$。再大时用单调性，逐盒检查 $16a_{\min}^2x_{\rm end}>1$。严格负四阶只需一级起始充分条件，表内不对这些区域声称已求得共存耦合。

[九个截面](sections.json)用直接零场公式和端点异号夹住温度，每个温度框宽 $2\times10^{-24}$。这里的宽度是指定模型的求根区间，不代表物理参数精度。七个既有截面均通过[原始夹定范围](../2026-12-18-ft-tc-bracket-summary/summary.csv)检查。表中列出其代表值。

| $\Delta$ | $U(\Delta)$ | $g_{\rm TC}$ |
|---:|---:|---:|
| .15 | .252465012248 | .471485063876 |
| .20 | .257263616275 | .488802043100 |
| .25 | .255726659701 | .504706026725 |
| .30 | .247082372092 | .519568861489 |
| .35 | .227321896945 | .533682247815 |
| .38 | .202547708836 | .541941659526 |
| .39 | .187079963612 | .544708370515 |

## 2. 独立复核

- [周期环矩阵幂](independent.json)按[小环系数恢复](../../../manuscript/theory/finite-t-independent-check.md)复算 15 个正四阶点、27 个变号框和两个转折。四个低温共存点的场、耦合、深度及跳幅都在原区间内。这里独立检验小场最大点，沿用原远场排除。
- [留数积分](projection.json)用[另一种周期迹算法](../../../manuscript/theory/finite-t-projection-audit.md)在 114 和 146 位十进制精度复算旧的 27 根、11 个宽度和两个转折。两种算法共用周期环低阶谱关系，不能视作两个独立的全场证明。
- [有限横场直接对角化](finite-field.json)在九个舍入的上支变阶点和两个低温外侧对照上，各取九个非零试探横场，精确对角化（exact diagonalization）采用双精度，周期环长度 3 至 9。78 个点的下估值高于 $10^{-12}$，其余 21 个未分辨。没有点的上估值低于 $-10^{-12}$。数值阈值只用于诊断，未分辨项原样保留。

最后一项直接计算 $Z_n=\operatorname{Tr}\exp(-H_n/T)$，未使用小场展开。由[空间转移算子的正半定性](../../../manuscript/theory/finite-t-global-schur.md)，设其未归一化本征值为 $\lambda=\lambda_1\ge\lambda_2\ge\cdots\ge0$。$Z_n=\sum_j\lambda_j^n$，故 $Z_n/Z_{n-1}\le\lambda\le Z_n^{1/n}$。以 $\lambda_0$ 表示零场主本征值并令 $B=h^2/(16g^2)+T\log\lambda_0$，则精确算术下

$$
 B-\frac Tn\log Z_n\le D_g(h)\le B-T(\log Z_n-\log Z_{n-1}).
$$

随 $n$ 增大，两端由幂范数单调性及迹序列的对数凸性相向收敛。脚本检查了这一顺序。双精度迹、温度和耦合的舍入误差没有认证，因此不以这一抽查替代区间计算。

## 3. 宽度的第二次改进

将 $W=C\sqrt{s}(1+Ks+Hs^2+O(s^3))$ 的根展开到足够阶数。$s$ 为拱顶温差或低温切触的纵场差。这里 $H$ 专指宽度的相对二次修正系数。推导见[六权重展开](../../../manuscript/theory/finite-t-width-next.md)，输出见 [next-width.json](next-width.json)。上支 $H\simeq.1710735961$，低温 $H\simeq1.396912607\times10^6$。以下报告 $100|W/W_{\rm pred}-1|$。

| 截面 | 首项 | 加入 $Ks$ | 再加入 $Hs^2$ |
|---|---:|---:|---:|
| $T=.247$ | 3.218% | .003166% | .001227% |
| $\Delta=.4001$ | 17.206% | 5.578% | 2.342% |
| $\Delta=.4002$ | 4.630% | .542% | .08186% |
| $\Delta=.40024$ | 1.337% | .04963% | .002349% |

全部 11 条指定截面都逐次改善。对低温最宽的截面仍以直接夹根为准，不能将逐点改善外推为任意参数下的统一误差界。

## 4. 复算

基线 153013195d5836476517fc1ad24a164572397f66，加同次提交的代码。各输出保留源码及输入的 SHA-256，均无随机采样。拱顶和右侧两批分别在 qopt-worker 的独立目录 fttc-upper-cap-1530131-v1 和 fttc-upper-arm-1530131-v1 中由一次性任务执行，每批 12 进程。[拱顶清单](cap/SHA256SUMS)与[右侧清单](arm/SHA256SUMS)核对回传字节。其余在本机复核。压缩文件时间、进程号、版本和用时可随复算变化。

在根目录运行以下命令，输出目录须未占用。三块验证直接读存档节点并抽样重算。合并、独立检查、宽度和绘图读取对应归档输入，新输出单独保留。若只核对存档证书，可先执行合并命令。它不重做节点求迹和所有插值下界。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$run = 'results/runs/2027-01-01-ft-tc-upper'
$out = 'tmp/upper-replay'
New-Item -ItemType Directory -Path $out -ErrorAction Stop | Out-Null
& $py code/src/ft_tc_upper_bounds.py --output "$out/analytic.json"
& $py code/src/ft_tc_upper_sections.py --output "$out/sections.json"
foreach ($panel in 'core','cap','arm') {
    & $py code/src/ft_tc_upper.py --panel $panel --input $run --output "$out/$panel-proof.json"
}
& $py code/src/ft_tc_independent_rings.py --output "$out/independent.json"
& $py code/src/ft_tc_projection_audit.py --output "$out/projection.json"
& $py code/src/ft_tc_next_width.py --output "$out/next-width.json"
& $py code/src/ft_tc_upper_ed.py --output "$out/finite-field.json"
& $py code/src/ft_tc_upper_join.py --input $run --output "$out/joined.json"
& $py code/src/ft_tc_upper_plot.py --output "$out/upper.png"
~~~

从零重建节点时，可按下列命令运行。将上面三块验证的输入目录改成新节点目录即可检验新节点。旧的回传日志和清单仅适用于原批次。

~~~powershell
& $py code/src/ft_tc_upper_core.py --workers 2 --output "$out/core.json"
foreach ($panel in 'cap','arm') {
    & $py code/src/ft_tc_upper_nodes.py --panel $panel --base (git rev-parse HEAD) --workers 12 --output "$out/$panel"
}
~~~
