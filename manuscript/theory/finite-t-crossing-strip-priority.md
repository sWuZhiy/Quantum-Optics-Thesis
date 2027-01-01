# 交换两种保留率要求，哪一种更有利

## 1. 有限范围内的结论

采用[前沿与两比例要求](finite-t-crossing-strip-design.md)的平衡链、单位和记号，$J=-.2,\hbar=k_B=\omega=1$，$d=\Delta\in[.398,d_e)$。在每个共存点读每站相干光子密度跳幅 $P$ 和潜热 $Q$。以二者各自的峰值 $P_P,Q_Q$ 归一化，要求 $A=P/P_P\ge r_P$，$B=Q/Q_Q\ge r_Q$。除了两个要求均为 100% 的无解情形，比例足够高时，两种绝对读数的约束最大值能在同一共存点取得。

记
$$
 z=\sqrt{1-r_P}+\sqrt{1-r_Q},\qquad
 \mu=\sqrt{1-r_P}/z .
$$
把允许损失开平方，是因为光峰和热峰附近读数的损失与离峰温差的平方成正比。对应的量在两峰之间近似与离峰距离成正比。交换两个比例要求会保持 $z$ 不变。

**结论。** 在 $0<z^2\le.02$ 内，固定 $z$，随着 $\mu$ 从 0 增大到 1，首次可行纵场 $d_0$ 严格减小，两项受约束绝对最大值均严格增大。也就是把较严的保留率要求留给热读数更有利。此处允许连同温度一起调节纵场和耦合。[区间验证及三组直接反解](../../results/runs/2027-01-02-ft-tc-crossing/strip/priority.json)在 $z^2=.02$ 给出

| $(r_P,r_Q)$ | $d_0$ | $10^6 P$ | $10^9 Q$ |
|---|---|---|---|
| $(1,.98)$ | $(.4002447645,.4002447655)$ | $(7.3420,7.3426)$ | $(8.7821,8.7829)$ |
| $(.995,.995)$ | $(.40024454,.40024455)$ | $(7.4168,7.4281)$ | $(9.0487,9.0762)$ |
| $(.98,1)$ | $(.4002440065,.4002440076)$ | $(7.5917,7.5924)$ | $(9.4654,9.4663)$ |

这三个例子的算术平均保留率不同。结论对固定平方根之和成立。对于交换一对要求，两种总量都会保持不变。前一节的 85% 与 95% 交换在此小区间之外，那里依据的是各自单独求解。

## 2. 热优先何时能让光信号也受益

### 2.1 把问题转成两个方向导数

在前沿上写
$$
 X=\sqrt{1-A},\qquad Y=\sqrt{1-B},\qquad Z_0=X+Y .
$$
沿用[前一节的记号](finite-t-crossing-strip-design.md#21-消去随纵场改变的温度) $p_0=-P_P'$, $U=-P_T$, $W=Q_T$，$S=Q/P$，$S_J=Q_Q/P_P$。$a=T_P<T<b=T_Q$ 时，$X_T>0>Y_T$，且沿固定 $X$ 的曲线，$Y$ 随 $d$ 严格减小。因此
$$
 D_0=X_T Y_d-X_d Y_T<0 .
$$
若 $T,d$ 满足 $X=\mu z$、$Y=(1-\mu)z$，对 $\mu$ 求导给出
$$
 \frac{dd}{d\mu}=-\frac{z Z_{0,T}}{D_0},\qquad
 \frac{dP}{d\mu}=\frac{z(P_T Z_{0,d}-P_d Z_{0,T})}{D_0}.
$$
所求方向只需验证
$$
 Z_{0,T}<0,\qquad \left.\frac{dZ_0}{dd}\right|_P>0 .
 \tag{1}
$$
由于 $Q=Q_Q[1-(1-\mu)^2z^2]$ 且 $Q_Q'<0$，$d$ 下降会同时提高绝对热读数。

### 2.2 一个可以处理端点的充分条件

用 $w=T-a$、$t=b-T$、$\delta=b-a$，$v=w/\delta$。
[上一节](finite-t-crossing-strip-design.md#22-将光峰的未定式改写为积分)定义
$K=-P_{TT},\ H=-Q_{TT}$，以及
$$
 I=\langle K\rangle_-,\quad J=\langle(1-s)K\rangle_-,
 \qquad D=\langle H\rangle_+,\quad E=\langle sH\rangle_+.
$$
前缀平均是在 $a+sw$ 上，后缀在 $T+st$ 上，均取 $0\le s\le1$。因此 $U=wI,\ W=tD,\ X=w\sqrt{J/P_P},\ Y=t\sqrt{E/Q_Q}$。定义
$$
 L=\frac{1}{\delta}\left(\frac{D}{S_J I}-\sqrt{\frac{E}{S_J J}}\right).
$$
$L>0$ 等价于 $Z_{0,T}<0$。另一个方向导数要用到
$$
 \left.\frac{dA}{dd}\right|_P=A p_0/P_P,\qquad
 P_P\left.\frac{d\log B}{dd}\right|_A=\mathcal H(T)-\mathcal H(b).
$$
因为 $B_T/A_T=-W/(U S_J)$，在固定 $P$ 的曲线上改写 $B$ 的导数可得
$$
 \frac{2Y P_P}{A}\left.\frac{dZ_0}{dd}\right|_P
 =p_0\left[\frac{W}{U S_J}-\frac{Y}{X}\right]
  -\frac{S}{S_J}[\mathcal H(T)-\mathcal H(b)]
 =p_0\frac{t}{w}\delta L-\frac{S}{S_J}[\mathcal H(T)-\mathcal H(b)] .
$$
已证 $-20<\mathcal H_T<0$。令 $\alpha=[S(b)/S_J-1]/\delta$，用 $S_T>0$ 即得到 (1) 的充分条件
$$
 L>0,\qquad p_0 L-20v(1+\delta\alpha)>0 .
 \tag{2}
$$

## 3. 怎样验证两个同趋于 1 的量之差

直接相减会损失精度，尤其在 $\delta\to0$ 时。令 $K_a=K(a)$，$\lambda=\delta/P_P$。由[峰间积分](finite-t-crossing-strip-fold.md#31-对短弧的积分)，记
$$
 I_0=\int_0^1 K(a+y\delta)\,dy,\quad
 m_0=\frac{\int_0^1(1-y)K(a+y\delta)\,dy}{I_0},\quad
 R_0=\frac{S_T(b)m_0}{S_J}.
$$
可直接得到
$$
 \alpha=\frac{R_0}{1+\delta R_0},\qquad
 \lambda=\frac{S_T(b)}{I_0 S_J(1+\delta\alpha)^2},\qquad
 m_0=\tfrac12-\frac{\delta}{2 I_0}\int_0^1 y(1-y)K_T(a+y\delta)\,dy .
$$

对于任意 $y\in[0,1]$，在 $a+y\delta$ 处用 $H=KS-2P_T S_T-P S_{TT}$。写 $K,K_1,S_1,S_2$ 表示整个温度弧上 $K,K_T,S_T,S_{TT}$ 的值域。从 $a$ 积分 $K$、从 $b$ 积分 $S_T$，则有区间包含
$$
 \frac{H(a+y\delta)/S_J-K_a}{\delta}
 \in A_0+B_0 y-C_0(1-y)+D_1 y^2,
$$
$$
 A_0=K\alpha-S_2/(\lambda S_J),\quad B_0=K_1+2K S_1/S_J,\quad
 C_0=K S_1/S_J,\quad D_1=\delta K S_2/(2 S_J).
 \tag{3}
$$
这里 $K(a+y\delta)-K_a$ 的界是 $y\delta K_1$，$-P_T$ 的界是 $y\delta K$，$P/\delta$ 的界是 $1/\lambda-y^2\delta K/2$。各处出现同一值域时允许取不同点。

将式 (3) 代入 $y=v+(1-v)s$，按 $1-s$ 和 $s$ 加权积分，分别记积分为 $L_0,L_1$。其外包由
$$
\begin{aligned}
 L_0&\in A_0/2+B_0(1+2v)/6-C_0(1-v)/3+D_1(1+2v+3v^2)/12,\\
 L_1&\in A_0/2+B_0(2+v)/6-C_0(1-v)/6+D_1(3+2v+v^2)/12 .
\end{aligned}
$$
故 $D/S_J=K_a+\delta(L_0+L_1)$，$E/S_J=K_a/2+\delta L_1$。引入
$$
 \Omega=\frac{I/J}{1+\sqrt{E/(S_J J)}} .
$$
$I-2J\in v\delta K_1/6$，$J-K_a/2\in v\delta K_1/6$，所以不必相减即可外包
$$
 \Omega\in\frac{2+\delta v K_1/(3K)}
 {1+\sqrt{1+2\delta(L_1-v K_1/6)/K}} .
$$
对 $L$ 中的平方根有理化后，
$$
 I L= L_0+(1-\Omega)L_1
   -v\int_0^1\left[(1-s)-\Omega(1-s)^2/2\right]K_T(a+sw)\,ds.
$$
已检验 $0<\Omega<2$，权重非负，故末项可用 $-v(1/2-\Omega/6) K_1$ 外包。全部公式在 $\delta$ 趋零时有界。[复算程序](../../code/src/ft_tc_crossing_strip_priority.py)从 $d=.400244$ 到 $d_e$ 使用 8 个纵场闭片，每片对 $v$ 作 128 等分，验证
$$
 .96487<\Omega<1.00473,\qquad L>.4159,\qquad
 p_0 L-20v(1+\delta\alpha)>.06170 .
$$
由式 (1)，$Z_0$ 的最小值在热峰 $b$，即 $\sqrt{C_P}$。在 $.400244$ 处 $C_P>.0200085$。由[归一化前沿的严格移动](finite-t-crossing-strip-design.md#24-比例要求允许的纵场是一个区间)，$z^2\le.02$ 的首次可行纵场一定更高且在 $d_e$ 以前。此时两要求均取等号，式 (1) 推出对所有 $0<\mu<1$ 的方向。$\mu=0,1$ 由最优解唯一性和连续性延伸。

## 4. 结论在哪些模型中可能反向

设 $\varepsilon=d_e-d$，[切触展开](finite-t-crossing-strip-fold.md#4-单侧极限与判据的适用条件)给出
$$
 P_P\sim p_1\varepsilon,\quad Q_Q\sim S_e p_1\varepsilon,\quad
 C_P\sim C_Q\sim c_1\varepsilon,\quad
 \delta\sim\delta_1\varepsilon,\quad c_1=\delta_1 r_e/2
$$
其中 $r_e=(S_T/S)_e$。令
$$
 \kappa=\lim_{\varepsilon\downarrow0}\frac{C_Q-C_P}{C_P^2}
   =\frac{2}{r_e}\left(\frac{K_{T,e}}{3K_e}
                   +\frac{3r_e}{2}-\frac{S_{TT,e}}{S_{T,e}}\right).
$$
对有同类光滑非退化切触且 $S_e,S_{T,e},K_e>0$ 的模型，由 $H_e=S_eK_e$ 和 $H_{T,e}=S_e K_{T,e}+3K_e S_{T,e}$ 可写出统一展开。记 $k=K_{T,e}/(3K_e)$，$v=(T-a)/(b-a)$。分别围绕两个峰对 $J,E$ 的积分作一次展开，可得
$$
\begin{aligned}
 1-A &= C_P v^2[1-(1-v)\delta k+o(\delta)],\\
 1-B &= C_Q (1-v)^2[1+v\delta(k+r_e)+o(\delta)] .
\end{aligned}
$$
例如 $J=K(a)/2+v\delta K_{T,e}/6+o(\delta)$，除以 $v=1$ 时的 $J$ 即得第一行。第二行从热峰向低温方向积分。由两约束取等，$\mu=v+O(\delta)$。取正平方根相加并平方可消去单独的 $k$ 项，
$$
 z^2=C_P+\big[(1-\mu)\kappa+2\mu(1-\mu)\big]C_P^2+o(C_P^2).
 \tag{4}
$$
因而
$$
 d_e-d_0\sim z^2/c_1,\qquad
 P_{\rm opt}\sim (p_1/c_1) z^2,\quad
 Q_{\rm opt}\sim(S_e p_1/c_1) z^2 .
$$
越接近两项都要 100% 的极限，信号本身就越小。为比较比例互换，固定 $\mu>1/2$，将当前要求与 $1-\mu$ 的要求相除。由式 (4)，两次的 $C_P$ 之差为 $(2\mu-1)\kappa z^4+o(z^4)$。利用峰高对 $C_P$ 的正则一阶导数，并分别乘 $r_P=1-\mu^2z^2$ 与 $r_Q=1-(1-\mu)^2 z^2$，可得
$$
 \frac{P_{\rm opt}(\mu)}{P_{\rm opt}(1-\mu)}
 =1+(2\mu-1)(\kappa-1)z^2+o(z^2),\qquad
 \frac{Q_{\rm opt}(\mu)}{Q_{\rm opt}(1-\mu)}
 =1+(2\mu-1)(\kappa+1)z^2+o(z^2).
$$
本模型有 $2.5459547<\kappa<2.5459632$。对满足相同局域假设的其他模型，$\kappa>1$ 时两项都偏好较严的热约束，$\kappa<-1$ 时都偏好较严的光约束，$-1<\kappa<1$ 时两项的绝对值发生取舍。若恰好等于端值，需再看更高阶。该分类针对靠近同一切触点且取首次可行解的局域极限。若存在远处更优支、没有相同峰序或没有单调前沿，应先检查全局条件，再使用局域比较。
