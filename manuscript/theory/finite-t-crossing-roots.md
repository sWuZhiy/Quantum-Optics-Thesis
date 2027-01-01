# 两条固定耦合升温路径与纵场方向的重入终止

沿用[热转折点的模型与符号](finite-t-scaleup-field-turn.md)。取 $\omega=\hbar=k_B=1$，$J=-0.2$，$h=4g|\varphi|$，$x=h^2$，$k=1/(16g^2)$，$\Delta\ge0$。物质哈密顿量和每站相对自由能为

$$
 H=J\sum_i\sigma_i^z\sigma_{i+1}^z+
 \frac{\Delta}{2}\sum_i\sigma_i^z+\frac h2\sum_i\sigma_i^x ,
 \qquad D(T,x)=kx+f(T,\sqrt{x})-f(T,0).
$$

$f$ 为一维无限链的热力学极限。采用平衡单模变分原理，取全局最小的 $D$。有序支的相干光子密度为 $P=kx=\varphi^2$。与正常态共存时，$P$ 即光子密度跳幅。以下选取非负位移，$x>0$ 仍有两个对称符号。令 $D_{\rm eq}=\min_x D$。在有序侧定义 $\Delta s=-\mathrm d_T D_{\rm eq}$ 与 $\Delta U=D_{\rm eq}+T\Delta s$，差值方向均为有序支减正常态。到一级边界有 $Q=\Delta U=T\Delta s$。采用这一固定方向，入口 $Q>0$，出口 $Q<0$。若改取随升温实际吸热的正值，应比较 $|Q|$。

## 1. 哪些结论覆盖整条温度轴

[运行记录与重算方法](../../results/runs/2027-01-02-ft-tc-crossing/roots/README.md)给出整数端点证书。[全场压力比较](finite-t-crossing-roots-pressure.md)覆盖 $T=0$ 到任意高温，[无限链行列式与导数](finite-t-crossing-roots-schur.md)解析处理窄温窗内的竞争。结果以模型和变分原理成立为前提，属于计算机辅助的区间论证。格点数 8 限定迹的长度，余项另外控制，并未取八格点链代替热力学极限。

[两组中心参数](../../results/runs/2027-01-02-ft-tc-crossing/roots/roots.json)按升温次序如下。温度列保留近似值，完整双端点在数据中。

| $\Delta$ | $g$ | $T_{\rm in}$ | $T_{\rm out}$ | 温宽 $W=T_{\rm out}-T_{\rm in}$ |
|---|---|---|---|---|
| 0.04 | 0.425193 | 0.20693215171621 | 0.20954827486396 | 0.00261612314775 |
| 0.05 | 0.4300436 | 0.21747247675249 | 0.21825268597467 | 0.00078020922219 |

- 在两次转变之间有且仅有一个正的平衡 $x$。在两次转变以外只有 $x=0$。正位移之间的额外平衡切换由[独立的曲率检查](../../results/runs/2027-01-02-ft-tc-crossing/roots/amplitude.json)排除。
- 第一行两端均为一级共存。入口 $P\in[0.00606468222,0.00606468225]$、$Q\in[1.42716633,1.42716639]\times10^{-5}$。出口 $P\in[0.00159045576438,0.00159045576439]$、$Q\in[-3.76619949,-3.76619947]\times10^{-6}$。
- 第二行两端均为连续转变，$P$ 连续趋零、$Q=0$。临界点本身只有零位移，局部四次系数为正，远处无并列极小。
- 各行均允许 $g$ 独立偏离表中值最多 $10^{-8}$。增大 $g$ 会降低所有 $x>0$ 的自由能。温宽随之增大，第一行全带覆盖 $[0.00260781,0.00262441]$ 内的值，第二行在 $[0.00077309,0.00078727]$ 内。

每个带内还可固定 $g$ 并向更大的 $\Delta$ 连续移动。令 $\Delta_0$ 为该行表中纵场，$\Delta_f(g)$ 为正位移温窗收缩至零宽的纵场。区间证书给出以下分类。

| $\Delta$ 区间 | 第一条带 | 第二条带 |
|---|---|---|
| $\Delta_0\le\Delta<\Delta_f(g)$ | 两次一级转变 | 两次连续转变 |
| $\Delta=\Delta_f(g)$ | 只在一个温度有 $x>0$ 与 $x=0$ 并列 | 只在一个温度出现零曲率，仍仅有 $x=0$ |
| $\Delta>\Delta_f(g)$ | 所有温度只有 $x=0$ | 所有温度只有 $x=0$ |

中心耦合的[有限位移终止点](../../results/runs/2027-01-02-ft-tc-crossing/roots/fold.json)满足
$\Delta_f\in[0.040003196684,0.040003196797]$，
$T_f\in[0.20824195,0.20824211]$，
$P_f\in[0.00383375,0.00383407]$，$Q_f=0$。
[连续终止点](../../results/runs/2027-01-02-ft-tc-crossing/roots/continuous.json)为
$\Delta_f\simeq0.0500011527858363$，$T_f\simeq0.217863133067654$，$P_f=Q_f=0$。

第一种终止点的非零位移在升温路径上仅于单点简并。以 $g$ 为外参横穿该共存面时仍有光子密度跳跃。第二种终止点上零位移的二次系数触零，四次系数仍为正。两种情形均区别于此前 $\Delta\simeq0.4002585$ 处沿温度追踪零场四次系数双根的问题。这里也没有把 $\Delta_0$ 以下的其余相界按同一规律外推。

## 2. 纵场如何约束整个相图

### 固定任意两个试探位移

固定 $T,g$，若 $0\le h_1<h_2$，则

$$
 f(T,h_2,\Delta)-f(T,h_1,\Delta)
 \quad\text{随}\quad \Delta\ge0\quad\text{单调不减}.
$$

腔代价独立于 $\Delta$，所以对 $D(T,h_2^2)-D(T,h_1^2)$ 有同样结论。这一性质允许将已排除正位移的结论向所有更强纵场传递。

证明从有限链、有限个 Suzuki–Trotter 虚时片 $m$ 开始。通过整体自旋旋转选正纵场、非正非对角元，使经典权重具有沿链的正耦合 $\beta |J|/m$、正外场 $\beta\Delta/(2m)$ 和虚时方向的正耦合

$$
 K_\tau(h)=\tfrac12\log\coth\!\left(\frac{\beta h}{2m}\right).
$$

最后一式来自相同与相反虚时自旋的矩阵元比 $\cosh/\sinh$。整体归一化因子与纵场无关。增大 $h$ 使 $K_\tau$ 减小。

说明磁化对每条正键的导数为何非负。经典体系中 $\partial_{K_{ij}}\langle s_a\rangle=\operatorname{Cov}(s_a,s_i s_j)$。取独立副本 $s,t$，令 $p_i=(s_i+t_i)/2,\ q_i=(s_i-t_i)/2$。两倍协方差是 $(s_a-t_a)(s_i s_j-t_i t_j)$ 的平均，即 $4q_a(p_iq_j+q_i p_j)$ 的平均。副本合并后的键权重为 $\exp[2K_{ij}(p_i p_j+q_i q_j)]$，场权重为 $\exp(2H_i p_i)$。展开这些指数，所有多项式系数非负。逐点对 $(p,q)=(\pm1,0),(0,\pm1)$ 求和，奇次消失，偶次非负。这就给出所需的第二 Griffiths 不等式特例。

记取正方向的磁化为 $m_z$。由上述协方差，
$m_z(h_2)\le m_z(h_1)$，因此

$$
 \partial_\Delta[f(h_2)-f(h_1)]
 =\tfrac12[m_z(h_1)-m_z(h_2)]\ge0 .
$$

在有限离散系统先对纵场积分，再取 $h_1\downarrow0$（若需要）、$m\to\infty$ 和链长趋于无穷。由自由能密度与基态能量密度之差至多 $T\log 2$，弱单调性还延至 $T=0$。这一证明不要求在相界处交换求导与极限。

### 严格性、最优位移和起始耦合

对本项目一维链，$T>0$ 时该差值严格递增。理由如下。

1. [连续虚时空间转移算子](finite-t-onset-component.md)的核在有限纵场附近解析，实参数下正权重保证主本征值单且孤立。零横场直接用二阶矩阵。因此固定两个横场的自由能差对 $\Delta$ 实解析。
2. 正的零场响应及场凹性保证 $f(h_2)<f(h_1)$。另一方面，交换项逐键下界和全向下试探态给出
   $$
   J-T\log\!\left[2\cosh\!\left(\frac{\sqrt{\Delta^2+h^2}}{2T}\right)\right]
   \le f(h,\Delta)\le J-\Delta/2 .
   $$
   固定 $h$ 让 $\Delta\to\infty$，两界差趋零，所以两横场的自由能差也趋零。
3. 单调实解析函数若在任意两个不同参数处相等，必在这段区间恒定，从而在连通实参数域恒定。这与第 2 步矛盾。严格递增只要求函数值严格排序，个别点的导数仍可能为零。

若 $\Delta_2>\Delta_1$，从两处各任选一个全局最优 $x_2,x_1$。假设 $x_2>x_1$，则在弱纵场下第二个位移的自由能不低于第一个。在强纵场下相对差严格增大，第二个位移无法成为平衡态。因此 $x_2\le x_1$，即便比较的是两个非零极小也成立。若相同的正 $x$ 在两端都最优，则中间所有最优 $x$ 都等于它，驻点方程 $k+\partial_x f=0$ 对一段纵场恒成立。实解析性将其延伸到任意强纵场，而第 2 步的界与横场凹性夹住 $\partial_h f\to0$，产生矛盾。故只要前一个最优值为正，后一个必严格较小。$T=0$ 上述证明只保证弱单调差值，可选取单调的极大或极小最优支。

令 $M(T,\Delta)=\max_{x\ge0}[f(0)-f(\sqrt x)]/x$，在 $x=0$ 取 $\alpha=-a_2$。每个正 $x$ 的商随 $\Delta$ 严格减小，$x=0$ 由极限先得弱递减。$\alpha$ 实解析，$\Delta>0.8$ 时将零场单翻转构型与其反转配对，能差绝对值至少为 $\Delta-0.8$，从而 $0<\alpha\le1/[2(\Delta-0.8)]$。故在端点也严格递减。商在无穷远趋零，最大值可取到，于较强纵场的最大点比较即得 $M$ 严格递减，$g_{\rm onset}=1/(4\sqrt{M})$ 严格递增。沿共存线同时改变 $g$ 时，这条论证不能给出跳幅随纵场的单调性。

## 3. 两类温窗闭合的尺度

以下是靠近终止点时的渐近式，常数见[计算表](../../results/runs/2027-01-02-ft-tc-crossing/roots/laws.json)。取 $\delta=\Delta_f(g)-\Delta>0$，$u=2(T-(T_{\rm in}+T_{\rm out})/2)/W$。用 $T_f$ 表示终止温度。

### 有限位移共存

[行列式检验](finite-t-crossing-roots-schur.md)使用 $\beta=1/T$、$\eta=e^{\beta D}$ 及解析函数 $\mathcal F(\beta,x)=\det S_\eta/x$ 在 $\eta=1$ 的取值。在汇合点 $\mathcal F=\mathcal F_x=\mathcal F_\beta=0$。消去最优 $x$ 后的逆温曲率、纵场斜率和谱参数导数为

$$
 C=\mathcal F_{\beta\beta}-\frac{\mathcal F_{\beta x}^2}{\mathcal F_{xx}}>0,\quad
 A=\mathcal F_\Delta>0,\quad
 H=\partial_\eta\det S_\eta|_{\eta=1}<0.
$$

二次展开 $\min_x\mathcal F=-A\delta+C(\beta-\beta_f)^2/2+o(\delta+(\beta-\beta_f)^2)$。共存根上 $Q=-x\mathcal F_\beta/H$，入口为较大的 $\beta$。所以

$$
 \frac{W}{\sqrt\delta}\longrightarrow 2T_f^2\sqrt{2A/C},
 \qquad
 \frac{Q_{\rm in,out}}{\sqrt\delta}\longrightarrow
 \pm\frac{-x_f}{H}\sqrt{2AC}.
$$

中心耦合下两常数分别在 $[1.4624,1.4639]$ 和 $[0.005055,0.005069]$。两端的 $P$ 都趋向非零 $P_f$，潜热趋零。在窗内，有序支的自由能满足

$$
 D_{\rm eq}=-B\delta(1-u^2)+o(\delta),
 \qquad B=-\frac{x_f T_f A}{H}>0 .
$$

把 $\Delta$ 固定在某个终止点上，改为提升 $g=g_f+\epsilon$。由 $\partial_g D=-2P/g$，$\mathrm d_g\Delta_f=-2\beta_f k_f H/(g_f A)>0$。上式的 $B\delta$ 首项变成 $2P_f\epsilon/g_f$。由两根处的温度斜率得到

$$
 \lim_{\epsilon\downarrow0}
 \frac{W\,|Q_{\rm in,out}|}{\epsilon}
 =\frac{8T_fP_f}{g_f}.
$$

这条乘积律中的折返曲率完全消去。所需条件是有序极小是光滑孤立支、相对自由能在温度方向为非退化二次接触、调节参数的线性项非零，以及本模型的耦合导数。若调节方式改变，右端应写作 $4T_f|\partial_gD|$。本项目中心有限跳幅终止点给出右端 $[0.0150209,0.0150222]$。

### 连续边界

这里 $x_f=0$。取 $A=-\alpha_\Delta>0,\ C=-\alpha_{TT}>0,\ a_4>0$ 在汇合点的值。在有序窗内

$$
 \alpha-k=A\delta-\frac C2(T-T_f)^2+o(\delta),\qquad
 D=(k-\alpha)x+a_4x^2+O(x^3).
$$

由有序支驻点展开得

$$
 \frac W{\sqrt\delta}\to 2\sqrt{2A/C},\quad
 P_{\rm eq}=\frac{kA}{2a_4}\delta(1-u^2)+o(\delta),\quad
 D_{\rm eq}=-\frac{A^2}{4a_4}\delta^2(1-u^2)^2+o(\delta^2).
$$

因此 $P_{\max}/W^2\to k C/(16a_4)$。两端均无潜热。以每站热容的有序侧减正常侧为 $\Delta c$，由 $-T\partial_T^2D_{\rm eq}$ 得 $\Delta c/\delta\to T_f AC/a_4$。中心耦合处 $W/\sqrt\delta\to0.726669633\ldots$，$P_{\max}/W^2\to256.0974\ldots$。大系数来自较小的正四次项，只在足够接近端点的极限使用。

## 4. 有序窗内部的光子峰、内能零点与熵差零点

[内部检验](../../results/runs/2027-01-02-ft-tc-crossing/roots/interior.json)在第一条带的整个双一级温窗族中证明，平衡 $P$ 随升温严格递减，$\Delta U$ 与 $\Delta s$ 各有且只有一个零点。记它们分别为 $T_U$ 和 $T_s$。$T_U$ 是 $\beta D_{\rm eq}$ 的最低点，$T_s$ 是 $D_{\rm eq}$ 的最低点。因 $D_{\rm eq}<0$，在 $\Delta U=0$ 时 $\Delta s>0$，故 $T_U<T_s$。中心截面的直接括界为

$$
 0.2079337\le T_U\le0.2079346,\qquad
 0.2079369\le T_s\le0.2079378.
$$

这里的差值比较有序平衡支与同参数的正常态参考值。仅在共存边界，$\Delta U$ 才等于上文的潜热。

两类闭合都可用 $D_{\rm eq}\sim-B\delta^m(1-u^2)^m$ 描述，有限位移时 $m=1$，连续时 $m=2$。在窗心附近，隐函数展开在缩放坐标中可对温度求导。利用 $D'_{\rm eq}(T_s)=0$ 及 $D_{\rm eq}(T_U)=T_U D'_{\rm eq}(T_U)$ 得

$$
 T_s-T_U\sim\frac{-D_{\rm eq}(T_s)}{T_sD''_{\rm eq}(T_s)}
 \sim\frac{W^2}{8m T_f}.
$$

理由是两零点在缩放坐标中都趋向 $u=0$，此处二阶导数首项为 $8mB\delta^m/W^2$。在连续情形使用有序侧内部的根，临界边界上的零值另计。该极限并未为有限距离的温窗提供余项界。

[连续窗的独立检验](../../results/runs/2027-01-02-ft-tc-crossing/roots/channel.json)在第二条带的整个有序窗族中给出三个互异温度。记 $T_P$ 为平衡光子密度最大值处的温度。每个温窗内三个标记各有且仅有一个，满足 $T_P<T_U<T_s$。中心截面的区间为

$$
\begin{aligned}
 0.217724080 &\le T_P\le0.217724145,\\
 0.217795060 &\le T_U\le0.217795103,\\
 0.217795246 &\le T_s\le0.217795290.
\end{aligned}
$$

因此连续窗的光子峰、相对配分函数优势最大处和自由能降低最深处可以分开。后两者的温差比第一个间隔小两个数量级以上。这里的 $P$ 指热力学极限的平衡值，区别于沿共存曲线改变耦合时的跳幅。
