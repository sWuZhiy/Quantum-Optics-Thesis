# 兼顾光峰和热峰的最佳共存点

## 1. 两种同时读出的代价

沿用[平衡链和相界判据](finite-t-crossing-strip.md#1-比较对象和覆盖范围)，$J=-.2,\ \hbar=k_B=\omega=1$。以 $d=\Delta$ 表示纵场系数，令 $x=(4g\varphi)^2$，$M$ 为每站自旋压强增益除以 $x$ 后在 $x\ge0$ 上的最大值。正场全局共存时沿 $g_c=1/(4\sqrt M)$ 比较
$$
 P=x_c M,\qquad Q=T x_c M_T,\qquad S=Q/P=T M_T/M .
$$
$P$ 为每站相干光子密度跳幅，$Q$ 为超辐射相相对正常相的潜热。以下取 $d\in[.398,d_e)$，$d_e$ 是[两正温根的合并点](finite-t-crossing-strip-fold.md)。$a=T_P,b=T_Q$ 分别是光峰和热峰的温度，$a<b$，$P_P=P(a), Q_Q=Q(b)$。所有曲线和偏导均取在起始边界上，因而横向比较不同温度时还应同时调节耦合。

先考虑固定的 $d$。两峰之间 $P$ 严格递减而 $Q$ 严格递增。这一段是两种读数的帕累托前沿（Pareto frontier）。其余温度给出的两种信号能被这一段同时超过。依据分三部分。

* [中温及高温](finite-t-crossing-strip.md)和[切触附近](finite-t-crossing-strip-fold.md)有完整的场方向比较和温度导数符号。在光峰左侧两者上升，在热峰右侧两者下降。最低一段纵场的 $.06\le T\le.07$ 使用[积分差](finite-t-crossing-strip-low.md#31-小场的例外区间)作同一比较。
* 当 $d<.4$ 时，$T\le.06$ 的每个可能驻点只要是全局最优，其 $P,|Q|$ 均严格小于同一 $d$ 在 $.125$ 处的读数，后者在前沿上或由前沿读数支配。
* 当 $d\ge.4$ 时，正场共存段内包括[极低温](finite-t-crossing-strip-frost.md)均有 $Q>0$。在 $.4\le d\le.4001$ 仍有上述 $.125$ 的见证。$d\ge.4001$ 时低于 $.06$ 无正场共存。在比较峰和前沿时，改用 $|Q|$ 不改变结论。

对两种信号分别按该纵场能达到的单项最大值归一化，
$$
 A=P/P_P,\qquad B=Q/Q_Q,\qquad
 \rho_J(d)=\max_T\min(A,B),\qquad C_J=1-\rho_J .
$$
在 $a$ 有 $A=1>B$，在 $b$ 有 $A<B=1$。因此唯一的最佳温度 $j=T_J$ 满足
$$
 A(j)=B(j),\qquad
 S(j)=S_J:=Q_Q/P_P .
$$
这个条件只在前沿上求解。记 $g_J=g_c(j)$，$P_J=P(j),Q_J=Q(j)$，以及
$$
 C_P=1-A(b),\quad C_Q=1-B(a),\qquad
 \eta_T=\frac{j-a}{b-a},\quad
 \eta_g=\frac{g_P-g_J}{g_P-g_Q}.
$$
[全带结果](../../results/runs/2027-01-02-ft-tc-crossing/strip/joint.json)为
$$
 \frac12<\eta_g<\eta_T<1,\qquad
 \frac{C_P}{4}<C_J<\frac{C_Q}{4},\qquad
 T_J'<0,\quad g_J'>0,\quad C_J'<0 .
 \tag{1}
$$
故直接取两峰的算术中点会让光读数偏强、热读数偏弱。若省略归一化或换成位移模的相对误差，等分条件会改变。公式 (1) 专指每站相干光子密度与潜热。

在下沿 $d=.398$，[直接环迹](../../results/runs/2027-01-02-ft-tc-crossing/strip/low-direct.json)给出
$$
\begin{aligned}
 .14039559&<T_J<.14039564, & .5471700095&<g_J<.5471700098,\\
 .0010711939&<P_J<.0010711953,&
 3.033115&<10^6 Q_J<3.033126,\\
 .8888921&<\rho_J<.8888946,&
 .57220&<\eta_g<.57223,\quad .68472<\eta_T<.68476 .
\end{aligned}
$$
接近 $d_e$ 时 $\rho_J$ 增加至 1，但 $P_J,Q_J$ 都降到零。两种绝对信号及相对保留率的综合约束见[纵场如何取舍](finite-t-crossing-strip-design.md)。

## 2. 在远离切触的区域怎样计算

[分片输运](../../code/src/ft_tc_crossing_strip_joint.py)先对 $d$ 的每个区间中点求 $a,b,j$ 和读数，用 $P_T(a)=Q_T(b)=0$，得到
$$
 a'=-P_{Td}(a)/P_{TT}(a),\quad b'=-Q_{Td}(b)/Q_{TT}(b),\qquad
 P_P'=P_d(a),\quad Q_Q'=Q_d(b).
$$
$P_d$ 表示以 $T$ 为定值、随 $d$ 沿共存面变化的偏导。平衡条件再给出
$$
 \begin{aligned}
 S_J'&=(Q_Q'-S_J P_P')/P_P,\\
 j'&=\frac{S_J'-S_d(j)}{S_T(j)},\qquad
 g_J'=-8 g_J^3[M_d(j)+M_T(j)j'],\\
 C_J'&=\frac{P_P'(1-C_J)-P_d(j)-P_T(j)j'}{P_P}.
 \end{aligned}
$$
由两峰的已证纵场导数范围对中点作均值外包，反代驻点和导数条件收缩。用整片上 $S-S_J$ 的两端符号和 $S_T>0$ 夹住 $j$，再输运
$$
 2j-a-b,\quad g_P+g_Q-2g_J,\quad 4C_J-C_P,\quad C_Q-4C_J
$$
四个严格正差。这些计算从 $.398$ 到 $.40024$ 共使用 158 个纵场闭片。若整片不能分离符号则二分纵场。由 $V=-g_{c,T}>0$ 严格递增，$[a,j]$ 内的平均 $V$ 低于 $[a,b]$ 内的平均值，故 $\eta_g<\eta_T$。

## 3. 端点附近怎样消去相互抵消的项

取 $\delta=b-a$，$\eta=\eta_T$，令 $\langle f\rangle_{yz}=\int_0^1 f(y+u(z-y))\,du$，无下标表示 $[a,b]$ 上的平均。依照[接近合并点时的积分公式](finite-t-crossing-strip-fold.md#3-避免除以趋于零的量)，记
$$
 K=-P_{TT},\quad I=\langle K\rangle,\quad J=\langle(1-u)K\rangle,\quad
 V=-g_{c,T},\quad v=\langle V\rangle,\quad
 r=S_T(b)/S(b),\quad m=J/I,\quad Z=1+\delta r m .
$$
这里积分记号中的 $u$ 是归一化积分变量。已知
$$
 \lambda=\frac{\delta}{P_P}=\frac{r}{I Z},\qquad
 P(b)=P_P/Z,\quad S_J=S(b)/Z,\quad C_P/\delta=rm/Z .
$$

**平衡温度相对于中点的偏移。** 从 $b$ 反向积分，
$$
 S(b)-S(j)=(1-\eta)\delta S_T(b)
 -(1-\eta)^2\delta^2 \langle u S_{TT}\rangle_{jb}.
$$
左端也等于 $\delta S_T(b)m/Z$。用
$I-2J=\delta\langle u(1-u)K_T\rangle$ 并整理，有
$$
 E_T=\frac{\eta-1/2}{\delta}
 =\frac{\langle u(1-u)K_T\rangle}{2I}
   +\frac{r m^2}{Z}
   -(1-\eta)^2\frac{\langle u S_{TT}\rangle_{jb}}{S_T(b)} .
 \tag{2}
$$
令 $v_j=\langle V\rangle_{aj}$，$J_j=\langle(1-u)K\rangle_{aj}$，
$$
 L=\frac{v-v_j}{\delta(1-\eta)},\qquad
 D=\frac{J-J_j}{\delta(1-\eta)}.
$$
分子逐项在各自积分内使用均值定理，$L,D$ 分别由同段上的 $V_T/2,K_T/6$ 外包。因为 $\eta_g=\eta v_j/v$，
$$
 E_g=\frac{\eta_g-1/2}{\delta}=E_T-\eta(1-\eta)L/v.
$$

**平衡损失与单项损失。** 由两次积分有 $C_J/C_P=\eta^2 J_j/J$。用[已消去一阶差的](finite-t-crossing-strip-fold.md#32-两种损失的差) $G=(C_Q-C_P)/\delta^2$ 得
$$
 U_P=\frac{C_J/C_P-1/4}{\delta}
 =(\eta+1/2)E_T-\eta^2(1-\eta)D/J,\qquad
 U_Q=\frac{1/4-C_J/C_Q}{\delta}
 =\frac{G/4-(C_P/\delta)U_P}{C_P/\delta+\delta G}.
 \tag{3}
$$
$S_J'$ 的直接公式有两个接近相等的项相减，再除以趋零的峰值。代入 $Q_Q'=P_d(b)S(b)+P(b)S_d(b)$，先把 $P_d(b)-P_d(a)$ 写成积分，便有
$$
 \begin{aligned}
 S_J'&=S_d(b)/Z+S(b)\lambda
             [\langle P_{Td}\rangle+(C_P/\delta)P_P'],\\
 C_J'&=\lambda\eta[-\langle P_{Td}\rangle_{aj}
              +j'\langle K\rangle_{aj}-\lambda\eta J_j P_P'] .
 \end{aligned}
$$
在 $[.40024,d_e)$ 的[最后十个纵场片](../../results/runs/2027-01-02-ft-tc-crossing/strip/fold/joint-tip.json)，每片再取十个闭温度片。由 $K(a)+\delta K_T/2$ 和 $K(a)/2+\delta K_T/6$ 分别外包 $I,J$，与整段直接界求交。从 $0\le\eta\le1$ 起，用式 (2) 与 $\eta=1/2+\delta E_T$ 交替收缩十次。直接检查 $E_T,E_g,U_P,U_Q>0$ 及导数符号。仅在物理内点使用比值，越过端点的窄外包用带符号解析驻点求导。$M_d<0,M_T>0,j'<0$ 给出 $g_J'>0$。

## 4. 从左接近切触点

写 $\varepsilon=d_e-d$。由 $\delta\sim \delta_1\varepsilon$ 及式 (2)、(3)，两种坐标的最优位置都趋于中点。$C_J$ 趋于任一单项损失的四分之一。更精确的单侧极限为

| 比值 | 极限的外包 |
|---|---|
| $C_J/\varepsilon$ | $(382.5413,382.5416)$ |
| $(\eta_T-1/2)/\varepsilon$ | $(864.181,864.184)$ |
| $(\eta_g-1/2)/\varepsilon$ | $(528.739,528.742)$ |
| $(C_J/C_P-1/4)/\varepsilon$ | $(678.237,678.240)$ |
| $(1/4-C_J/C_Q)/\varepsilon$ | $(295.694,295.699)$ |
| $(T_J-T_e)/\varepsilon$ | $(23.35073,23.35077)$ |
| $(g_e-g_J)/\varepsilon$ | $(.28953770,.28953779)$ |

前五行取自[端点导数外包](../../results/runs/2027-01-02-ft-tc-crossing/strip/fold/joint-tip.json)和式 (2)、(3)。后两行取自两峰一阶漂移的均值，因为 $j$ 相对温度中点及 $g_J$ 相对耦合中点的绝对偏移都为 $\varepsilon^2$ 阶。四分之一来自两边信号在各自峰顶的一阶导数消失、二阶导数非零以及最优温度趋于中点。严格不等号的方向还依赖三阶形状和熵比的二阶温度导数，在其他模型中应重新检查。
