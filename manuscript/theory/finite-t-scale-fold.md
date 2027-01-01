# 为什么跳幅和潜热的峰值分开，又怎样随切触消失

使用[同一平衡链和双阈值窗口](finite-t-scale-window.md)。取 $J=-1/5$，$\omega=\hbar=k_B=1$。$x=(4g|\varphi|)^2$，$R=[f(T,0)-f(T,\sqrt x)]/x$，$M=R(T,x_c)$，$x_c$ 为共存场的平方。这里的曲线比较不同 $g$ 各自升温跨越入口时的量，曲线的横向积分不代表任何单次升温的总热量。

## 1. 两个可观测量的最大值

由[共存条件](finite-t-scale-series.md)及 $R_{xx}<0$，沿共存线求导有
$$
x_c'=-R_{xT}/R_{xx},\qquad M'=R_T,\qquad
M''=R_{TT}-R_{xT}^2/R_{xx}.
$$
平方跳幅 $P=\Phi^2=x_c M$，每站潜热 $Q=T x_c M'$，比值 $S=Q/P=T M'/M$。因此
$$
P'=x_c'M+x_cM',\quad Q'=x_cM'+T(x_c'M'+x_cM''),\quad
S'=\frac{M'+TM''}M-T\left(\frac{M'}M\right)^2.
$$
在 $\Delta=0.40024$，[连续分段计算](../../code/src/ft_tc_scale_peaks.py)对每个温度区间包住对应的全部共存场，使用[场余项的导数界](finite-t-scale-series.md)，含临界点时仅取共存线一侧的延拓。计算得 $S'>0$。所以尽管两端的 $P,Q$ 都消失，比值沿升温入口的共存线严格增加。若 $P$ 在内部取最大，则 $Q'=S'P>0$，此处 $Q$ 还在增大。对于更低温的任何点，$P$ 至多等于最大值而 $S$ 更低，所以 $Q$ 的峰温严格更高。$g=1/(4\sqrt M)$ 随 $T$ 下降，故潜热的峰值在更小的耦合处。

[峰值记录](../../results/runs/2027-01-01-ft-tc-scaling/peaks.json)从两端分别排除严格单调段，剩下的区间包围各自的全部极大点。区间上界与中点取值下界夹住峰高。两框不相交。没有要求或证明这两个小框内各自只剩一个驻点。

## 2. 两个入口阈值的合并

此节的星号专指低温切触。令 $\epsilon=\Delta_*-\Delta>0,\ u=T-T_*$，$F=a_4$，$V=a_6(T_*,\Delta_*)$。由零场公式和切触条件，
$$
F=-K\epsilon+B u^2+O(\epsilon^2+\epsilon |u|+|u|^3),\quad
K=F_\Delta>0,\quad B=\tfrac12 F_{TT}>0 .
$$
$F_\beta=0$ 给出 $F_{TT}=F_{\beta\beta}/T_*^4$。令 $A=\alpha_T>0$，$\Gamma=8g_*^3 A$，$U=\sqrt{K/B}$，$C=\Gamma U$。两根满足 $T_\pm=T_*\pm U\sqrt\epsilon+O(\epsilon)$。在两根上 $g=(16\alpha)^{-1/2}$，导数为 $-\Gamma$，于是
$$
g_R-g_L=2C\sqrt\epsilon+O(\epsilon).
$$

**为何零场展开能描述整个收缩区。** 由旧低温证书 $F\ge-0.046\epsilon$，舒尔补行列式在 $x\ge7\epsilon$ 的第一小段严格为正，因为 $7\inf H>16(\sup\beta)0.046$。其余段用各自的正左端点，周期迹和远场界不变。因此所有竞争场都满足 $x<7\epsilon$。在切触附近 $R_{xx}\to-2V<0$，隐函数定理给出解析的驻点支，可延拓至 $x=0$。极限中的这个论证只需局部解析性和原全场界，不把 $\Delta=0.40024$ 的十阶系数插值外推至其他纵场。

令 $y=(g_*-g)/(C\sqrt\epsilon)$。因为 $M-\alpha=O(\epsilon^2)$，在共存线上 $u=U\sqrt\epsilon\,y+O(\epsilon)$。由 $R_x=-F-2Vx+\cdots=0$ 得 $x_c=\epsilon K(1-y^2)/(2V)+O(\epsilon^{3/2})$。在任一固定的内部归一化位置 $|y|<1$，
$$
\begin{aligned}
\frac{\Phi}{\sqrt\epsilon}&\longrightarrow
   \frac1{4g_*}\sqrt{\frac K{2V}}\sqrt{1-y^2},\\
\frac{Q}{\epsilon}&\longrightarrow C_Q(1-y^2),\qquad
   C_Q=\frac{T_* A K}{2V},\\
\frac{T_s-T_c}{\epsilon^2}&\longrightarrow
   \frac{K^2}{4VA}(1-y^2)^2 .
\end{aligned}
$$
临近端点不声称相对误差一致。由于 $x_c<7\epsilon$ 且 $R_T$ 一致有界，$Q/\epsilon$ 有共同上界。把归一化曲线在一级区间外补零，对收敛到 $[-1,1]$ 的区间应用支配收敛，可得
$$
\int_{g_L}^{g_R} Q(g,\Delta)\,dg\sim \frac43 C C_Q\epsilon^{3/2}.
$$
这是跨样本的潜热曲线面积，属于解析预测。[五条截面](../../results/runs/2027-01-01-ft-tc-scaling/fold.json)验证宽度及三个内部位置的轮廓，积分另见下文。各点先选 $T$，再由 $M$ 反求共存耦合。取 $T_*$ 和 $U$ 框的中点构造名义位置 $s=-1/2,0,1/2$，另存实际反算的 $y$。有限距离下二者可有差别。

[截面程序](../../code/src/ft_tc_scale_fold.py)在每个实际纵场直接重算 $\alpha,F,V(T,\Delta)$。$R$ 取到 $x^2$，以 $E_3=x^3/[r^3(r-x)]$ 替换[十阶计算](finite-t-scale-series.md)里的几何余项，$r=0.22^2$。对 $R_T$ 只保留一次项，使用 $E_2=x^2/[r^2(r-x)]$。各点检查 $R_{xx}<0$、$R_x(7\epsilon)<0$、$M>\alpha$ 及 $g_L<g<g_R$。

## 3. 峰位分离的一阶项

当 $\epsilon\to0^+$ 时，两个峰在首阶抛物轮廓上重合。更精细的量是峰位差。在切触处延拓 $P=x_c M$ 有 $P=0,\ P_T=0,\ P_{TT}=-BM_*/V<0,\ P_\epsilon=KM_*/(2V)$。$Q=PS$ 且 $S_*>0$，故两条驻点线在足够小的邻域内均由隐函数定理确定。分别对 $P_T=0$ 及 $P_T+P\,\partial_T\log S=0$ 求 $\epsilon$ 导数，相减消掉相同的混合导数。切触处 $R_{xT}=-F_T=0$，故
$$
\begin{aligned}
T_Q-T_\Phi&=\frac{K}{2B}
 \left(\frac1{T_*}+\frac{\alpha_{TT}}{\alpha_T}-\frac{\alpha_T}{\alpha}\right)_*
 \epsilon+O(\epsilon^2),\\
g_\Phi-g_Q&=\Gamma (T_Q-T_\Phi)+O(\epsilon^2).
\end{aligned}
$$
这给出两种不同的尺度。整个一级区间以 $\sqrt{\epsilon}$ 收缩，两个峰之间的距离以 $\epsilon$ 收缩。[数值汇总](../../results/runs/2027-01-01-ft-tc-scaling/report.json)给出系数及一个有限距离对照。该对照不足以独立拟合峰差指数。

## 4. 五个更近纵场的全曲线检验

[独立于峰位预测值的求解](../../code/src/ft_tc_scale_merger.py)复用第 2 节五个截面的实际 $\Delta$、两端温度框和 $x\le 7\epsilon$ 的外包。预测振幅只在计算完两峰和积分后用于相除。与主截面的十阶插值不同，此处在每个纵场用转移矩阵、翻转路径和连通平均直接求到 $a_6$，用 $E_3$ 控制剩余项。两条计算路线共享全场限制与解析圆。

**随温度求导。** 以 $T=0.1256+0.0002s$ 作 32 点第一类切比雪夫插值。参数 50 的椭圆中，记 $q=0.1256$，$b=0.0002(50+1/50)/2$。由 $|1/T-1/q|\le b/[q(q-b)]$ 得 $\mathrm{Re}\,\beta>7$、$|\beta|<9$。沿用[插值误差式](finite-t-scale-series.md)，把阶数、椭圆参数、半宽换为 $32,50,0.0002$，直接生成温度一、二阶导数的外包。对 $R$ 的余项，用同文的复域导数界，几何级数从 $x^3$ 开始。因全程在一级入口内部或取其单侧极限，$-0.046\epsilon\le F\le0$，与中点二阶 Taylor 外包取交。检查 $R_{xx}<0$、$R_x$ 在竞争场上限处为负、$R_T>0$ 和 $S'>0$。对 $P',Q'$ 各从左端排除严格上升区间、从右端排除严格下降区间。所有全局最大点都留在中间框内，两个框在 $T$ 与 $g$ 坐标下均须分离。没有把首项预测的峰位置输入搜索。

**沿实际共存线积分。** 由 $g'=-8g^3 M'$，
$$
\int_{g_L}^{g_R} Q\,dg=\int_{T_-}^{T_+}8g^3T(R_T)^2 x_c\,dT .
$$
在温度根框之间确定属于共存线的内段等分 128 份。两端未分辨的小段用全段被积函数上界乘框宽包住。设某内段宽为 $l$，精确中点为 $m$，其固定点表示向两侧取整。积分消掉关于中点的奇次项，因而
$$
\langle-F\rangle\in-F(m)-[F_{TT}]\,l^2/24,\qquad
2v x_c=-F+e,\quad |e|\le0.6T E_3'(x_c).
$$
方括号表示这段区间的取值外包。由于实际的 $-F+e=2v x_c\ge0$，可先把正权重 $8g^3T(R_T)^2/(2v)$ 以上下界提出积分，再乘 $l$ 和 $\langle-F+e\rangle$ 的外包。该做法不要求误差本身有固定符号。用[逐截面记录](../../results/runs/2027-01-01-ft-tc-scaling/merger.json)对照首项。区间相交只能支持相容性，不能据此测出次阶系数。
