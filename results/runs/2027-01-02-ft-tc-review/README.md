# 热相界的转向与光子跳幅的温度增量

2027-01-02 · [主张与反证条件](../../../docs/claims.md#c04-交点独立复核与光学热增量) · [上一轮的相界与峰序](../2027-01-02-ft-tc-crossing/README.md)

研究对象为[平衡量子 Dicke–Ising 链](../../../manuscript/theory/model.md)，$J=-0.2,\ \omega=\hbar=k_B=1$。下面两组计算分别沿零位移失稳阈值的温度极小轨迹和一级相界进行。两者都需要随参数调节耦合。

| 要检验的问题 | 数据与复算 | 依据及适用范围 |
|---|---|---|
| 低温时怎样避免很小的响应差掩盖转向？ | [相邻自旋的条件响应](cold/README.md) | [全温覆盖和温度极大值](../../../manuscript/theory/finite-t-review-cold.md) |
| 原交点会不会是四阶符号或有限场多项式错误？ | [完整基底、四次项与对数坐标](determinant/README.md) | [逐项比较和独立下界](../../../manuscript/theory/finite-t-review-determinant.md) |
| 离开零位移后能给出多大的统一自由能下界？ | [奇数路径的余项](tail/README.md) | [带原保留项输入的加强界](../../../manuscript/theory/finite-t-review-tail.md) |
| 光、热两峰在较低纵场是否仍能分开？ | [开链和周期环](peaks/README.md) | [七个截面的数值诊断](../../../manuscript/theory/finite-t-review-peaks.md) |
| 若关心升温多带来了多少光子，应选哪个温度？ | [零温和正温对照](peaks/README.md#零温基准与定点全场检验) | [无限链区间结果和待验证阈值](../../../manuscript/theory/finite-t-review-baseline.md) |

![两种选温目标下的共同保留率](figures/retention.png)

左图固定 $\Delta=0.398$。蓝线是光子跳幅占峰值的比例，绿线是扣除同纵场零温共存跳幅后保留的增量比例，红线是潜热占其峰值的比例。各自与红线的交点给出两峰之间最大化较小比例的温度。绿线穿过零以后，光子跳幅已低于零温值。右图按两种目标逐纵场比较，白叉为周期环的复算。曲线用于展示离散数据，图中线段不承担连续区间的证明。

## 复算约定

基线为 `ca03378e5086206ef07757d3a488561c06e707fc`。各记录保存生成文件与输入的 SHA-256，固定参数、解释器版本和空随机种子。数值部分另记录数值库版本。请从项目根目录按分表命令在新的临时目录复算。直接比较数值和区间字段，重新运行时提交号和输入路径会变化。保留旧批次作为只读输入，禁止覆盖归档结果。

[绘图脚本](../../../code/src/ft_tc_review_plot.py)直接读取本批开链、周期环和零温表。[绘图记录](figures/record.json)提供三份输入及图像摘要。字体或软件版本不同可能改变图像文件的哈希。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = Join-Path 'tmp' ('review-plot-' + [guid]::NewGuid().ToString('N'))
$env:MPLCONFIGDIR = Join-Path $out 'mpl'
& $py code/src/ft_tc_review_plot.py --output "$out/figures"
& $py -m unittest discover -s code/tests
~~~
