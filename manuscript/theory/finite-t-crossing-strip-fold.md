# 两峰消失时，绝对间距与相对损失各按什么规律缩小

## 1. 结论的范围

沿用[平衡态模型与单位](finite-t-crossing-strip.md#1-比较对象和覆盖范围)，$\hbar=k_B=\omega=1$，泡利矩阵的铁磁交换为 $-.2$，纵场为 $d/2$，$d=\Delta$。横场为 $h/2$，$x=h^2$。把热力学极限的单站自旋压强记为 $p$，定义
$$
 R=\frac{p(T,d,x)-p(T,d,0)}x=\alpha-Fx-a_6x^2+\cdots,\qquad
 M=\max_{x\ge0}R,\qquad g_c=\frac1{4\sqrt M}.
$$
在唯一正场极大点 $x_c$ 上，比较光跳幅 $P=x_c M$ 和潜热 $Q=Tx_c M_T$，即超辐射支相对正常支的每站相干光子密度差和热量差。此处 $F=a_4$。$P,Q$ 各自沿 $g_c$ 取全局峰，不把 $d$ 或 $g$ 的局域极值混进温度峰。下标 $P,Q,*$ 表示在光峰、热峰、较高温变阶点取值。记
$$
 C_P=1-P_Q/P_P,\quad C_Q=1-Q_P/Q_Q,\qquad
 \theta_T=\frac{T_Q-T_P}{T_*-T_P},\quad
 \theta_g=\frac{g_P-g_Q}{g_P-g_*}.
$$
在此 $P_Q$ 指在热峰温度读光。$P$ 是位移模的平方，若读出的是位移模，错峰的相对损失应换成 $1-\sqrt{1-C_P}$。

[热区与场域检验](../../results/runs/2027-01-02-ft-tc-crossing/strip/fold/peaks.json)覆盖 $d\in[.4001,.40026]$、$0\le T<\infty$ 及 $0\le x<\infty$。结合[前段](finite-t-crossing-strip-edge.md)，判定如下。

* $d\in[.4,d_e)$ 且 $T>0$，有限位移全局共存当且仅当 $F<0$，此时 $x_c$ 唯一且 $Q>0$。$d>.4$ 有两个正温度边界，$d=.4$ 的下边界在零温。对 $d\in[d_e,.40026]$，全温唯一极大点为零。切触处 $F=F_T=0$，$F_{TT},F_d,a_6$ 严格为正。
* 在 $d\in[.3985,d_e)$，$P,Q,|Q|$ 各自有唯一全局峰，热量绝对值的峰就是正峰。对 $d<.4$ 的极低温，本段仅用冷侧上界排除可能的负峰超过正峰。相同结论向更低场的扩展见[下端核验](finite-t-crossing-strip-low.md)。
* $T_P<T_Q<T_*$，$g_P>g_Q>g_*$。对 $d$ 求导有 $T_*'<T_Q'<0<T_P'$，$0<g_P'<g_Q'<g_*'$。两峰高度、两种损失、两种相对位置都严格下降。$0<C_P<C_Q$。在 $d=d_e$ 两个正跳幅都已消失，峰温及这些比值只讨论从左逼近的极限。
* $\theta_g^2<C_P<\theta_T^2$。$C_Q-\theta_T^2$ 在 $.400189401<d<.400189408$ 仅变号一次，由正转负。这个交点反映同一光热损失估算式的适用范围，与[热峰移过温度中点](finite-t-crossing-strip-edge.md#1-两个峰加上一个边界点)是两个不同的判据。两者都不是新相界。

## 2. 如何把两条温度根追到切触处

### 2.1 全域控制

对于新段 $d\in[.4001,.40026]$，$T\le.06$ 的上界由[冷段的独立判定](finite-t-crossing-strip-frost.md)给出。中温、桥接温度及高温的计算规则见[前一段的方法](finite-t-crossing-strip-edge.md#3-两个新增温度与场域的接缝)。新增检查如下。

1. 在 $.06\le T\le.166$ 仍用九项局域展开，纵向插值变量 $u=(d-.399)/.0005\in[2.2,2.52]$。含 $n$ 个节点的逆温混叠误差乘 $3^{n-1}$，对纵场求导时另乘 $(n-1)/.0005$。纵场复积分的距离下界取 $.1-.0005(3+\max |u_i|)$。
2. [外场数据](../../results/runs/2027-01-02-ft-tc-crossing/strip/fold/bounds.json)在 $d=.40026$ 新算 256 个逆温节点，位移能量平移量为 1.201，核查 $d=.4001$ 的旧锚点。压强弦误差仅需跨越 $.00016$，小于在 $[.3995,.4]$ 旧段已支付的误差。重新核对复椭圆主控，并检查两项非对角范数的纵场单调性。第一项随 $A=.8+d$ 增加而减小。第二项正比于
$e^{-2d\beta}(e^{\beta x/[4(.8-d)]}-1)$，对数导数至多
$-12+1/m+17(.30)/(4m^2)<0$，其中 $m=.8-.40026$。这里用 $6\le\beta\le50/3$ 及 $z/(1-e^{-z})\le1+z$。因此同一谱隙预算覆盖 $x\ge.016$。
3. $\beta\le16/3$ 仍用七个热锚点，纵场基函数的模界乘 $3^j$，$j$ 为幂次。余项中 $|u(u^2-1)(u^2-4)(u^2-9)|<144$，可由三个因子分别取端点绝对值最大值并分 $[2.2,2.4]$、$[2.4,2.52]$ 核对。用[桥接判据](../../results/runs/2027-01-01-ft-tc-bridge/proof.json)接通 $.166$ 到 $.1875$，验证桥段模型参数和文件哈希。

中温近场有 $R_{xx}<0$ 于 $0\le x\le.006$、$R_x<0$ 于 $.006\le x\le.016$。外场均低于 $\alpha$。于是只需由 $F=-R_x(0)$ 判定唯一最大点在原点还是在内点。这个步骤把局域变号和全局共存联系起来。

### 2.2 每个纵场有几个正峰

中温共 182 个连续温度片，其中 40 个可能含 $F\le0$ 的点。
$T\notin(.1,.139)$ 时 $F>0$。$T\le.1248$ 时 $F_T<0$，$T\ge.126$ 时 $F_T>0$，中间有 $F_{TT}>0$，且所有片均有 $F_d>0$。这些导数符号仅指 $.06\le T\le.166$。所以 $F$ 的唯一温度极小值严格随 $d$ 增大。在两个端点纵场上分别夹住极小温度，极小值异号，故准确存在一个合并点。[独立外包](../../results/runs/2027-01-02-ft-tc-crossing/strip/fold/peaks.json)为
$$
 .4002585147<d_e<.400258515,\quad
 .12559936357<T_e<.12559936412,\quad
 .54774613306<g_e<.54774613314 .
$$
原[高精度局域外包](../../results/runs/2027-01-01-ft-tc-scaling/fold.json)在此框内。本段的全局结论还用到了第 2.1 节的远场和冷段排除。

对每个 $d<d_e$，在两根之间 $x_c>0$，到两根处趋于 0。沿该段有
$$
 M_T>0,\quad S_T>0,\qquad S=Q/P=T M_T/M .
$$
逐片对 $Y=P,Q$ 各查三种符号。温度窗前 $Y_T>0$，窗内 $Y_{TT}<0$，窗后 $Y_T<0$。两窗为 $[.1254,.1258]$、$[.1248,.131]$。只在正跳幅段上使用这些条件。该段内部有正值，两端为零，所以各有一个内点峰且唯一。两窗虽重叠，仍有 $Q_T(T_P)=P_P S_T(T_P)>0$，故 $T_P<T_Q$。又 $g_{c,T}<0$，两耦合按相反顺序排列。

## 3. 避免除以趋于零的量

以下固定 $d<d_e$。简写 $a=T_P,\ b=T_Q,\ s=T_*,\ \delta=b-a,\ U=s-a$，令
$V=-g_{c,T}=8g_c^3 M_T$，$K_Y=-Y_{TT}$。$T,d$ 下标表示偏导，带下标的点位和高度对 $d$ 的全导数用撇号。

### 3.1 对短弧的积分

用 $\langle f\rangle=\int_0^1 f(a+u\delta)\,du$，带权时保留 $u$。置
$$
 I_Y=\langle K_Y\rangle,\quad J_P=\langle(1-u)K_P\rangle,\quad
 J_Q=\langle uK_Q\rangle,\quad v=\langle V\rangle .
$$
对 $P_T(a)=Q_T(b)=0$ 各积分两次，
$$
 P_P-P_Q=\delta^2J_P,\quad Q_Q-Q_P=\delta^2J_Q,\quad
 -P_T(b)=\delta I_P,\quad Q_T(a)=\delta I_Q .
$$
设 $r=S_T(b)/S(b)>0$，则 $P_T(b)=-rP_Q$。消去 $P_Q$ 后得到
$$
 \lambda_P=\frac{\delta}{P_P}=\frac{r}{I_P+\delta r J_P}
       =\frac{S_T(a)}{I_Q},\qquad
 \lambda_Q=\frac{\delta}{Q_Q}=\frac{r}{S(b)I_P}.
 \tag{1}
$$
右侧分母在端点仍严格为正。$C_Y=\delta\lambda_Y J_Y$。
对高度差求全导数时，峰处本身的温度变分为零，交叉读数的温度变分不能丢弃。以 $P$ 为例，
$(P_P-P_Q)'/\delta=-\langle P_{Td}\rangle+T_Q'I_P$。所以
$$
 \begin{aligned}
 C_P'&=\lambda_P[-\langle P_{Td}\rangle+T_Q'I_P-\lambda_PJ_P P_P'],\\
 C_Q'&=\lambda_Q[\langle Q_{Td}\rangle-T_P'I_Q-\lambda_QJ_Q Q_Q'] .
 \end{aligned}
 \tag{2}
$$

### 3.2 两种损失的差

令 $f=rJ_P/I_P,\ Z=1+\delta f$。式 (1) 给出 $P_Q/P_P=1/Z$，又 $Q_P/Q_Q=Z S(a)/S(b)$。将 $S(a)$ 从 $b$ 反向积分两次，并对 $I_P-2J_P$ 分部积分，
$$
 S(a)=S(b)-\delta S_T(b)+\delta^2\langle u S_{TT}\rangle,\qquad
 I_P-2J_P=\delta\langle u(1-u)K_{P,T}\rangle .
$$
由 $Z^{-2}-1=-2\delta f+\delta^2 f^2(3+2\delta f)/Z^2$ 得
$$
 G=\frac{C_Q-C_P}{\delta^2}
 =Z\left[
 \frac{r\langle u(1-u)K_{P,T}\rangle}{I_P}
 -\frac{\langle u S_{TT}\rangle}{S(b)}
 +\frac{f^2(3+2\delta f)}{Z^2}\right].
 \tag{3}
$$
评估 $K_{P,T}$ 要将 $R_x(T,d,x_c)=0$ 再求一次导数。省略 $x_c$ 的下标，
$$
 x_{TTT}=-\frac{R_{xTTT}+3R_{xxTT}x_T+3R_{xxxT}x_T^2+R_{xxxx}x_T^3
       +3(R_{xxT}+R_{xxx}x_T)x_{TT}}{R_{xx}} ,
$$
$$
 K_{P,T}=-(Mx_{TTT}+3M_Tx_{TT}+3M_{TT}x_T+M_{TTT}x).
$$
$S_{TT}$ 直接由 $S=T(\log M)_T$ 求得。四次场导数仍从主控级数逐项求导。

### 3.3 连接到上变阶点

将区间改为 $a+uU$，用 $\langle\cdot\rangle_*$ 表示平均。令
$A=\langle K_P\rangle_*,\ B=\langle(1-u)K_P\rangle_*,\ W=\langle V\rangle_*$。
从共存一侧延拓到 $s$，$P(s,d)=0$，$P_T(s,d)=-UA$，
$P_d(s,d)=-\alpha F_d/(2a_6)$。所以
$$
 P_P=U^2 B,\quad D=UT_*'=P_d(s,d)/A,\quad
 R_1=\theta_T/U=\lambda_P B,\quad R_2=\theta_g/U=R_1 v/W.
$$
$g_{*,d}$ 取上根处固定温度的偏导 $-8g_*^3\alpha_d$。全导数给出
$$
 \begin{aligned}
 U(T_*'-T_Q')&=D-UT_Q',\\
 U(g_Q'-g_*')&=U(g_Q'-g_{*,d})+V(s)D,\\
 U\theta_T'&=T_Q'-T_P'-R_1D+\theta_T T_P',\\
 (g_P-g_*)\theta_g'&=g_P'-g_Q'+\theta_g(g_{*,d}-g_P')-R_2 V(s)D .
 \end{aligned}
 \tag{4}
$$
式 (2)、(4) 的右端都为负。[连续纵场外包](../../results/runs/2027-01-02-ft-tc-crossing/strip/fold/loss.json)使用 35 个纵场片，每段积分用 12 个闭子段。对 $u,1-u,u(1-u)$ 按各段精确积分，对其余连续因子用整段值域。$G>473$。较低纵场的 $C_Q-C_P$ 直接从两峰比值核验，只有 $d=.4$ 左边最后两个小片还用了从端点积分导数的界。

在靠近切触处的纵场片，参数框可能伸到 $d_e$ 右侧。为避免把无正根的点误当成峰，[解析延拓](../../code/src/ft_tc_crossing_strip_fold_signed.py)先在 $|x|\le.0013$ 上检查 $R_{xx}<0$ 和端点 $R_x$ 异号，得到带符号的解析驻点。场 Taylor 尾使用 $|x|$。在两峰温度窗内检查延拓后的凹性和端点导数，物理内点与解析驻点由唯一性吻合。负 $x$ 仅用于外包。$T_*$ 的区间由上根随 $d$ 下降取得，在 $d\ge.40025848$ 用端点温度下界与 $.40025848$ 的上根上界。所有正距离和比值只对片内 $d<d_e$ 的子集下结论。

## 4. 单侧极限与判据的适用条件

在端点取值时，用 $K=K_P(T_e,d_e)$，$V=V(T_e,d_e)$，$r=S_T/S$。令
$$
 \varepsilon=d_e-d,\quad p_1=\frac{\alpha F_d}{2a_6},\quad
 L=\sqrt{2p_1/K},\quad \delta_1=\frac{p_1 r}{K},\quad c_1=\delta_1 r/2 .
$$
因 $R_x=R_{xT}=0$，有 $x_T=0,\ x_{TT}=-F_{TT}/(2a_6)$ 和
$K=\alpha F_{TT}/(2a_6)>0$。$P_{TT}=-K$，$Q_{TT}=-SK$，两峰温度有正则的一侧延拓。上根由 $F=0$ 的二重根展开，$U\sim L\sqrt\varepsilon$。式 (1)–(4) 给出
$$
 P_P\sim p_1\varepsilon,\quad Q_Q\sim S p_1\varepsilon,\quad
 \delta\sim\delta_1\varepsilon,\quad g_P-g_Q\sim V\delta_1\varepsilon,
$$
$$
 C_P\sim C_Q\sim c_1\varepsilon,\qquad
 \theta_T\sim\theta_g\sim(\delta_1/L)\sqrt{\varepsilon}.
$$
特别地，$c_1=(\delta_1/L)^2$。比较两相对位置要将 $v,W$ 展开一阶，比较两损失则应取式 (3) 在端点的值。计算得到
$$
 \lim_{\varepsilon\downarrow0}\frac{\theta_T-\theta_g}{\varepsilon}
 =\frac{\delta_1 V_T}{2V},\qquad
 \lim_{\varepsilon\downarrow0}\frac{C_Q-C_P}{\varepsilon^2}
 = c_1\delta_1\left(\frac{K_{P,T}}{3K}+\frac{3r}{2}
                           -\frac{S_{TT}}{S_T}\right).
 \tag{5}
$$
[直接求导与独立旧系数的交叉](../../results/runs/2027-01-02-ft-tc-crossing/strip/fold/limit.json)给出以下向外取整的界。

| 系数 | 区间 |
|---|---|
| $p_1$ | $(.5339934,.5339936)$ |
| $S p_1$ | $(.0006388056,.0006388057)$ |
| $\delta_1$ | $(47.29718,47.29720)$ |
| $V\delta_1$ | $(.12337578,.12337583)$ |
| $c_1$ | $(1530.1654,1530.1661)$ |
| $\delta_1/L$ | $(39.11732,39.11735)$ |
| 式 (5) 左侧系数 | $(1341.7669,1341.7675)$ |
| 式 (5) 右侧系数 | $(5961119,5961135)$ |

这些幂次仅要求存在相同的光滑非退化切触、物理共存支唯一、$S>0$ 和 $S_T>0$。若 $S_T<0$，光峰处的热量沿升温方向已在减少，峰序的推断需要反过来检查。若 $S_T=0$，一阶峰距系数消失。即便 $S_T>0$，式 (5) 中的非对称系数仍由三项竞争决定。不同模型不应无条件沿用本带的损失排序。

## 5. 能否由峰位估计读错峰的代价

因为 $P_P=U^2B$，有 $C_P=\theta_T^2 J_P/B$。若用从光峰到上根的抛物线近似 $P$，将直接得到 $C_P=\theta_T^2$。取耦合为横坐标，同一做法给出 $\theta_g^2$。这里要检验这两个估算的方向。记
$$
 B_D=(B-J_P)/(U-\delta),\qquad W_D=(W-v)/(U-\delta).
$$
两项可用相同区间内的 $K_{P,T}/6$ 和 $V_T/2$ 外包。第一项的权重来自
$\int_0^1 u(1-u)\,du$，第二项来自 $\int_0^1u\,du$。则
$$
 \begin{aligned}
 \frac{C_P-\theta_g^2}{\theta_T^2(U-\delta)}
   &=\frac{W_D}{W}(1+v/W)-B_D/B,\\
 \frac{\theta_T^2-C_P}{\theta_T^2(U-\delta)}
   &=B_D/B,\\
 \frac{\theta_T^2-C_Q}{\theta_T^2U}
   &=(1-\theta_T)B_D/B-U G .
 \end{aligned}
 \tag{6}
$$
在端点，第一、二项的右端分别趋于 $V_T/V-K_{P,T}/(3K)$ 和 $K_{P,T}/(3K)$，均严格为正。故 $\theta_T^2-C_P$ 和 $C_P-\theta_g^2$ 为 $\varepsilon^{3/2}$ 阶，而 $C_Q-C_P$ 更小，为 $\varepsilon^2$ 阶。足够靠近端点时，两种损失都应落在两个估算之间。

[全段检验](../../results/runs/2027-01-02-ft-tc-crossing/strip/fold/geometry.json)对 $d\ge.40024$ 的七个末段使用式 (6)，每个纵场段用 80 个闭温度片外包 $K_{P,T},V_T$。更低纵场用已证单调性或端点输运核对两种估算。在两个区间重叠时，改验
$$
 Z_0=Q_Q(1-\theta_T^2)-Q_P,\qquad
 Z_0'=Q_Q'(1-\theta_T^2)-2Q_Q\theta_T\theta_T'-Q_d(a,d)-Q_T(a,d)T_P' .
$$
换侧小框两端 $Z_0$ 异号，框内 $Z_0'<-4.81\times10^{-6}$。其余片的符号由直接分离或端点符号加导数方向决定。这个测试只校准沿相界的温度和耦合坐标，未处理实验温漂及有限尺寸展宽。
