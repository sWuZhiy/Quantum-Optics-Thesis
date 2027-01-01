# 可交换多能级对照中的峰序反转、二次律与重合线

这里构造一种可精确求热迹的平衡对照，检验[两个峰的分离关系](finite-t-scale-fold.md)需要哪些非退化条件。这是本项目设计的反例，未将其归于其他作者。它不含最近邻交换，局域能量与耦合算符对易。它检验具有同一腔场泛函结构的模型类，不能说明原量子链只调纵场也能反转峰序。

## 1. 从有限能级到无限系统

取 $\omega=\hbar=k_B=1$，$g>0$。单模腔与 $N$ 个独立格点的哈密顿量为
$$
H_N=a^\dagger a+\sum_i E_i(\epsilon)
-\frac{2g}{\sqrt N}(a+a^\dagger)\sum_i m_i.
$$
$E_i,m_i$ 同时对角。用 $L=\ln 2$，$k=2,3$ 表示两种格点。表中带 $\pm$ 的简并度按每个符号分别计。正向控制量 $\epsilon$ 将零耦合矩的暗态能量一起下调，单位与腔频率相同。

| $m$ | $E(\epsilon)$ | 简并度 | $T=1,\epsilon=0$ 时整组概率 |
|---|---|---:|---:|
| 0 | $-kL-\epsilon$ | $8/2^k$ | $1/5$ |
| 0 | $+kL-\epsilon$ | $8\cdot2^k$ | $1/5$ |
| $\pm1$ | $-L$ | 5 | $1/2$ |
| $\pm\sqrt5$ | $5L$ | 64 | $1/10$ |

令 $k=2$ 的格点占比趋于 $\lambda\in[0,1]$，其余为 $k=3$。占比预先固定，故平均的是对数。对腔振子配方并精确求迹，除去与物质无关的振子配分函数，得到权重 $\exp[4g^2(\sum_i m_i)^2/(NT)]$ 乘自由格点权重。作实高斯积分，再令 $N\to\infty$，每站自由能是下式对 $h\in\mathbb R$ 的最小值
$$
\frac{h^2}{16g^2}+f(T,h),\qquad
f=-T\sum_k w_k\ln Z_k,\quad
Z_k=\sum_j d_{kj}\exp[-(E_{kj}-hm_{kj})/T],\quad
(w_2,w_3)=(\lambda,1-\lambda).
$$
$d_{kj}$ 为简并度。在选定的对称破缺分支上 $h=4g\varphi$。有限系统的正负位移平均可为零。此处假设各能级在热平衡迹中均能取到，未给出实现热化的动力学。

## 2. 双阈值及全场保证

记 $x=h^2$，$R=[f(T,0)-f(T,h)]/x=\alpha-Fx-vx^2+\cdots$。令 $y=m^2$，$\mu_j=\langle y^j\rangle_k$ 为单种格点的零场热平均，横线表示按 $w_k$ 加权。展开对数得到
$$
\alpha=\frac{\overline{\mu_1}}{2T},\qquad
F=-\frac{\overline{\mu_2-3\mu_1^2}}{24T^3},\qquad
v=-\frac{\overline{\mu_3-15\mu_2\mu_1+30\mu_1^3}}{720T^5}.
$$

星号表示 $T_*=1,\epsilon=0$。两类格点均有 $Z_k(1,0)=40$，$\mu_{1,2,3}=1,3,13$。令 $z=1-\beta=1-1/T$。温度升高时 $z$ 增大，星号处 $\partial_T=\partial_z$、$\partial_T^2=\partial_z^2-2\partial_z$。相对星号的未归一化权重为 $\exp[z E(0)+(1-z)\epsilon\,\mathbf{1}_{m=0}]$。由表逐项求导，$\mu_{1,z}=2L$、$\mu_{2,z}=12L$，因而 $F_T=0$。记 $r=\overline{k^2}=9-5\lambda$，则
$$
\begin{aligned}
M_*=\alpha_*&=1/2,\quad g_*=1/\sqrt8,\quad
A=\alpha_T=L-1/2>0,\quad V=v_*=1/360,\\
K=-F_\epsilon&=1/20,\qquad B=F_{TT}/2=(30-6r/5)L^2/48>0 .
\end{aligned}
$$
例如 $\partial_\epsilon\mu_j=-p\mu_j/T$，$j>0$，$p$ 为该种格点的暗态概率。代入 $p_*=2/5$ 得到 $K$。$F=-K\epsilon+B(T-1)^2+\cdots$，故对充分小的正 $\epsilon$ 存在两个单根 $T_\pm=1\pm\sqrt{K\epsilon/B}+O(\epsilon)$，其间 $F<0$。$\epsilon<0$ 时局部无此一级段。

**排除远处更低的自由能。** 在星号处，偶矩前两阶与单位方差高斯相同，六阶严格更小。因 $0\le y\le5$，$\mu_{j+1}\le5\mu_j$，高斯偶矩之比为 $2j+1$。逐项比较偶次级数得 $Z_k(1,h)/Z_k(1,0)<\exp(h^2/2)$ 对所有 $h\ne0$ 成立，所以 $R_*<1/2$。对任意参数另有 $R\le\sqrt5/|h|$。先排除足够大的 $|h|$，再在每个避开零场的剩余紧区间上用严格间隙和连续性。由此在切触点充分小的邻域，所有全局最大点都被限制到任意预选的小场邻域。在该邻域 $R_{xx}<0$，因为星号处 $R_{xx}=-2V$。所以 $F\ge0$ 时最大点为 $x=0$，$F<0$ 时最大点满足 $R_x(x_c)=0$、$x_c>0$，且唯一。

定义 $M=\max_{x\ge0}R$。$M_T>0$ 由 $A>0$ 和连续性保证。每个固定 $g$ 升温穿过 $M=1/(16g^2)$ 时，路径从正常相进入超辐射相。有限 $x_c$ 给出等能跳跃，$x_c=0$ 时连续进入。于是随 $g$ 增大，在局部依次经历连续入口、三临界入口、一级入口、三临界入口、连续入口。两个阈值是 $g(T_+)<g(T_-)$，间距首项为 $2\Gamma\sqrt{K\epsilon/B}$，$\Gamma=8g_*^3A$。这里的全局指遍历所有腔场。上述邻域论证未定量给出最大的 $\epsilon$，也未判断远离 $T=1$ 的升温次序。

## 3. 相同偶极分布，峰序相反

沿一级共存线延拓驻点 $x_c$。平方跳幅 $P=\Phi^2=x_cM$，每站吸收潜热 $Q=T x_c M_T$，$S=Q/P=T M_T/M$。$M_T,M_{TT}$ 在切触处等于 $\alpha_T,\alpha_{TT}$，因为 $F=F_T=0$。由 $\overline{\mu_{1,zz}}=(10-2r/5)L^2$ 得
$$
S_*=2L-1>0,\qquad S_{T*}=(6-2r/5)L^2-2L=(12/5+2\lambda)L^2-2L.
$$
两类格点在星号处有相同的 $m$ 分布，也有相同的 $\alpha_T$。暗态能量方差不同，归一化热权重的二阶温度响应随之改变，足以改变 $S_T$ 的符号。

$P_\epsilon=K M_*/(2V)$，$P_{TT}=-BM_*/V<0$，$Q_{TT}=S_* P_{TT}<0$。因此对充分小的正 $\epsilon$，两条曲线在整个收缩的一级段均严格凹，各有唯一内部峰，位置可由隐函数定理解析延拓。以 $Q_T=S P_T+P S_T$ 比较两个峰，并用 $g_T=-\Gamma$，得到
$$
g_\Phi-g_Q=\frac{\Gamma K S_{T*}}{2 B S_*}\epsilon+O(\epsilon^2).
$$
$k=2$ 与 $k=3$ 的一次项系数分别约为 $+0.0127498922$、$-0.0053628534$。正号与项目主链相同。顺序由热响应决定，双阈值和共存本身不能锁定顺序。

## 4. 消掉一次项后

固定 $\lambda_0=1/L-6/5\simeq0.2426950409$，有 $S_{T*}=0$。令 $t_\Phi=\partial_\epsilon T_\Phi|_*$。以下导数在星号处求值，$M$ 取驻点支的解析延拓。由 $R_x=0$、$P_T=0$，
$$
x_\epsilon=K/(2V),\quad
x_{T\epsilon}=-(F_{T\epsilon}+2v_T x_\epsilon)/(2V),\quad
t_\Phi=(x_{T\epsilon}+S_*x_\epsilon)V/B.
$$
在 $T_\Phi$ 处，$S_T=(S_{T\epsilon}+t_\Phi S_{TT})\epsilon+O(\epsilon^2)$。保留这一峰位移动项，再由 $Q_T=P S_T$、$Q_{TT}|_*=S_*P_{TT}|_*$ 得
$$
g_\Phi-g_Q=C_2\epsilon^2+O(\epsilon^3),\qquad
C_2=\frac{\Gamma K}{2B S_*}(S_{T\epsilon}+t_\Phi S_{TT}) .
$$

为复核，记 $b_j=\overline{\partial_z^j\mu_1}$，则 $b_1=2L,\ b_2=(10-2r/5)L^2,\ b_3=(32-12r/5)L^3$。由第 2 节的权重及 $M=\alpha+F^2/(4v)+O(F^3)$，
$$
\begin{aligned}
v_T&=(28L-10)/720,\quad F_{T\epsilon}=(1-L)/5,\quad
\overline{p_{TT}}=2(3r/5-3)L^2/5,\\
M_{TT}&=(b_2-4b_1+2)/2,\qquad M_{TTT}=(b_3-9b_2+18b_1-6)/2,\\
M_\epsilon&=-1/5,\qquad M_{T\epsilon}=-(b_1-2)/5,\\
M_{TT\epsilon}&=-\left[\overline{p_{TT}}+2(b_2-6b_1+6)/5\right]/2-BK/V .
\end{aligned}
$$
代入 $S=T\partial_T\ln M$，[向外取整](../../results/runs/2027-01-01-ft-tc-peaks/control.json)给出 $-0.077507<C_2<-0.077506$。所以即使双阈值宽度继续按平方根缩小，两峰间距也可以按二次幂缩小。

最后让 $\lambda$ 也可调。$(g_\Phi-g_Q)/\epsilon$ 在 $\epsilon=0$ 解析延拓，且其对 $\lambda$ 的导数在 $\lambda_0$ 为 $\Gamma K L^2/(B S_*)>0$。因此存在一条两峰严格重合的曲线
$$
\lambda(\epsilon)=\lambda_0-\frac{C_2 B S_*}{\Gamma K L^2}\epsilon+O(\epsilon^2)
=\lambda_0+(3.773566\ldots)\epsilon+O(\epsilon^2).
$$
这是不同样本比例随控制量协同调节的结论。保持比例固定在 $\lambda_0$ 时仍有上一段的二次分离。

## 5. 用全迹交叉检查

[程序](../../code/src/ft_tc_peak_control.py)首先用 $2\operatorname{atanh}(1/3)$ 的正项级数和几何尾界包住 $\ln2$。另用完整单站迹，令 $q=h/T$、$\ell=\sum_k w_k\ln[Z_k(T,Tq)/Z_k(T,0)]$，直接求 $q\ell_q=2\ell$ 的非零解。沿此支 $P=T\ell$、$Q=T^2\ell_T-T\ell$，其中 $\ell_T$ 固定 $q$ 求。对各自总温度导数求零点，在 $\epsilon=10^{-4},10^{-6},10^{-8}$ 及三个固定比例交叉核对。80 位十进制计算并在末组用 72 位复核。该组数值只用于检验极限方向和系数，未用有限样本证明全局性。复算在根目录执行，输出路径须尚未使用。

~~~powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_peak_control.py --output tmp/peak-replay/control.json
~~~
