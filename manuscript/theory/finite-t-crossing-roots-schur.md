# 窄温窗内的精确行列式、导数与根数

沿用[模型与符号](finite-t-crossing-roots.md)及[场域截断](finite-t-crossing-roots-pressure.md)。先处理 $\Delta_0=0.04$，再处理两条有序支。下文的温度结论都结合了温窗外的排除。仅有局部行列式零点不能推出全局相变。

## 1. 为何选择这个行列式

令 $\mathcal P$ 为已除以零场主根的空间转移算子，其常路径块为 $A$，动路径块为 $D_{\rm dyn}$，交叉块为 $B$。取 $M_0=A$，
$M_j=B D_{\rm dyn}^{j-1}B^\dagger$。对谱参数 $\eta$ 定义

$$
 S_\eta=I_2-\sum_{j\ge0}\eta^{j+1}e^{-(j+1)\beta kx} M_j,\quad
 R(\eta,\beta,x)=\det S_\eta,\quad
 F(\beta,x)=R(1,\beta,x)/x,\quad H=R_\eta(1,\beta,x).
$$

省略固定的 $\Delta,k$。当 $|\eta|\,\|D_{\rm dyn}\|<L$，它是 $I-\eta\mathcal P/L$ 的精确二维 Schur 补。$R(1,\beta,0)=0$ 给出 $F$ 的解析延拓。$[x^0]F=(1-\rho)\beta(k-\alpha)$ 是独立的零场校验。

在 $0.2068\le T\le0.20956$、$0.001\le x\le0.020$，用
$z=2[\cosh(\beta\sqrt x/2)-1]$ 有 $\|D_{\rm dyn}\|\le z<1$。每个 $M_j$ 的单个矩阵元不超过 $z^j$，故
$\operatorname{tr}S_1\ge 1-\rho-2z/(1-z)>0$，其中最后一步用区间数检查。于是 $F$ 与 $D$ 同号。$F=0$ 意味着一个本征值恰好为零、另一个严格为正。由 $A$ 正定及 $M_j$ 半正定，$\partial_\eta S_\eta|_1\prec0$，故 $H<0$。

$\mathcal P$ 最大本征值为 $\ell$。令 $\eta_* = L/\ell=e^{\beta D}$，则 $R(\eta_*,\beta,x)=0$。在正位移共存点 $D=0$，自由能驻点还满足 $F_x=0$。用偏导表示固定 $x$ 求导，驻点上的包络导数与偏导相同。于是

$$
 Q = \Delta U = \partial_\beta(\beta D)
 =\partial_\beta\eta_* = -\frac{x F_\beta}{H}.
$$

中间两个等号用到 $\eta_*=1$。这个谱参数导数消去了由归一化、行列式及共存支几何产生的比例因子。单独把 $F_\beta$ 当作潜热会丢失 $x$ 及谱权重。

## 2. 整数迹与两层截断

### 2.1 开段回归

[原有压缩恒等式](finite-t-global-schur.md)给出 $G_j=[\mathcal P^{j+1}]_{\rm const}$ 及
$M_j=G_j-\sum_{i=0}^{j-1}M_i G_{j-1-i}$。$G_j$ 来自 $j$ 个活动站、两端固定且各计半个纵场的开段迹。$M_j$ 的每个矩阵元按 $x$ 展开都是非负系数，起始于 $x^j$，它只含所有活动站都有回返翻转的路径。

[整数程序](../../code/src/ft_tc_crossing_roots_trace.py)先处理 $\Delta=0.04$，取能量分母 100、每翻转系数 50。另三个纵场用[高分母程序](../../code/src/ft_tc_crossing_roots_foldtrace.py)。设两端为 $s,t$，$Z=2\sum_i\sigma_i^z+s+t$，粗网格对角整数为 $u=20\sum{\rm bond}-Z$。由键和与 $j+1$ 同奇偶且 $|Z|\le18$，可用模 40 代表元精确恢复 $Z$。在 $\Delta=0.04+10^{-6}z$ 上取分母 $4\times10^6$，对角整数为 $40000u-z Z$，翻转系数为 $2\times10^6$。每组均只使用三种边界，异向的另一种由反射给出。

每个开段到 $j=8$。按[返回距离规则](finite-t-crossing-roots-pressure.md)存到 $x^{21}$。指数取到 $p=200$，在 $|h|=1$ 处绝对行和不超过 6，$\beta<5$，故任意单一幂系数的指数尾部不超过
$2^9 30^{201}/201!<10^{-60}$。整数迹除去能量分母的 $p$ 次方后再由整数上下端点包住。用倒序递推 $V_{p-1}=C_{p-1}+\beta V_p/p$ 求和，避免把高阶的极小权重先舍入。除以 $\lambda_0^{j+1}$ 并做开段回归。程序先核验低于 $x^j$ 的系数区间含零，才把这些项置零。

### 2.2 复域与插值

[逆温节点程序](../../code/src/ft_tc_crossing_roots_schur.py)取 $T\in[0.2067,0.2097]$ 对应的逆温区间，端点为 $b_0,b_1$，中点为 $b_m$，半宽为 $w$，第一类切比雪夫根数 $N=32$。先构造
$T_j=e^{-(j+1)\beta k_0 x}M_j$，
$k_0=1/(16\times0.425193^2)$。把 $T_j$ 分别取到 $x^{21}$，$j=0,\ldots,8$，再用这些多项式完整相乘求行列式，故 $F$ 插值使用至多 41 次，$H$ 至多 42 次。对四个纵场分别使用[第二套整数 Horner 实现](../../code/src/ft_tc_crossing_roots_foldnodes.py)，在 $\Delta_0$ 核对两个实现的全部系数区间有交集。两者共享整数迹。

设复逆温模不超过 $c$，$|\bar\lambda_0|>1/2$，$|x|\le X$。记

$$
 z(c,X)=2[\cosh(c\sqrt X/2)-1],\quad
 l=e^{c k X},\quad q=2lz(c,X),\qquad
 a=\frac{2l}{1-q},\quad n=\frac{a}{1-q},\quad n_2=\frac{a(1+q)}{(1-q)^2}.
$$

这里的 $q$ 是几何比，区别于三矩检验的常数。提取全下权重后，实部满足 $\operatorname{Re}\beta,\operatorname{Re}(\beta\Delta)>0$，每条路径对角权重模至多 1。每条键归一化最多多出因子 2。因此每个 $T_j$ 的单元绝对系数质量在半径 $X$ 上至多 $2l q^j$。当 $q<1$，$a,n,n_2$ 分别控制按 $1,(j+1),(j+1)^2$ 加权的全和。行列式乘积的总键数记为 $m$，则相应的上界为

$$
 B_0=2(1+a)^2,\quad B_1=4(1+a)n,\quad
 B_2=4[n^2+(1+a)n_2] .
$$

恒等矩阵项计零条键。$R(1)$、$H$ 与 $R_{\eta\eta}$ 在 $0\le\eta\le1$ 可分别使用 $B_0,B_1,B_2$。常数项消去后 $F$ 在圆内的界为 $B_0/X$。

逆温椭圆参数为 $r=16$，实纵场各节点的主根复域估计同[三矩椭圆](finite-t-crossing-roots-pressure.md)。取 $X=0.026$，$F,H$ 及逐元素截断后的相应行列式均可取上界 $10^5$。混叠和截断在逆温导数阶数 $s=0,1,2$ 的总误差为

$$
 \epsilon_s\le\frac{4\cdot10^5 N^{2s}}{w^s r^N}
 \left[1-\left(\frac{N+1}N\right)^{2s}/r\right]^{-1}.
$$

这是对 $j\ge N$ 的切比雪夫系数尾逐项用 $|T_j^{(s)}|\le j^{2s}$，并对折叠后的同次数以下多项式同样估计的结果。节点的整数区间误差在线性变换中另行保留。

### 2.3 实参数下压紧八矩余项

在实逆温、正纵场，$\bar\lambda_0\ge1$，上面的 $q,a$ 可改成 $q=l z$、$a=l/(1-q)$。仅用此几何上界会明显高估高阶项。取 $x\le r_x< X$，宽盒使用 $r_x=0.020,\ X=0.022$，局部使用更小半径。对实数 $X$ 用半正定性

$$
 0\preceq M_{8+s}(X)\preceq \|D_{\rm dyn}(X)\|^s M_8(X).
$$

从而每个矩阵元的绝对系数质量可用 $z^s\operatorname{tr}M_8(X)$ 控制。$M_8$ 的迹由中点的精确幂系数上界计算。逆温从 $b_m$ 到 $[b_0,b_1]$ 时，翻转因子用 $X(b_1/b_m)^2$ 代入，九条键的对角和归一化变化合计不超过 $\exp(9\times0.44|\beta-b_m|)$。纵场从 $0.04$ 到其余节点再乘 $\exp(9 b_1\times 4\cdot10^{-6})$。高于 21 次的部分使用更大半径 $Y=0.7$ 的非负系数质量乘 $(X/Y)^{22}$。在评估中点的 $M_8$ 时同样使用已放大后的场半径。

令 $g_q=q/(1-q)$，$u=l^9\operatorname{tr}M_8(X)g_q$。对 $j>8$ 尾部，每个矩阵元按 $1,m,m^2$ 加权的界依次为 $u$、$u(10+g_q)$、$u(100+21g_q+2g_q^2)$，来自首项 $m=10$ 的几何级数。$j\le8$ 的场阶数尾部另加

$$
 v=(X/Y)^{22}\sum_{j=0}^8 l_Y (l_Y z_Y)^j
$$

及 $9v,81v$。记合并的三个量为 $r_0,r_1,r_2$。行列式遗漏的绝对系数质量可用

$$
 U_0=4(1+a)r_0,\quad
 U_1=4[(1+a)r_1+n r_0],\quad
 U_2=4[(1+a)r_2+2n r_1+n_2 r_0]
$$

控制。每个乘积至少有一个遗漏因子，该界即逐项展开三角不等式。余项的零次场系数为零，$F$ 的误差至多 $U_0/X$。对 $x$ 求 $s$ 阶导数，再乘 $s!/(X-r_x)^s$。$H$ 的误差直接用 $U_1$。

处理逆温导数时，$x^p$ 的每个绝对项含 $\beta^j$，$j\le2p$，且对角与归一化对数一阶导数的模合计至多 $0.45m$。二阶对数导数的模至多 $2m$。确实，零场矩阵的逐元一、二阶导数分别不超过 $0.221$、$0.221^2$ 倍原矩阵，主根相对谱隙 $>0.1$，由二阶本征值公式得 $|(\log\lambda_0)''|\le 2(0.221)^2(1+10)<2$。

注意除以 $x$ 后的幂次。记 $t=r_x/X,\ y=t/(1-t)$，两类截断遗漏项都满足 $p\ge9$。因此
$$
 p\,t^{p-1}\le y,\qquad p^2t^{p-1}\le 2y^2.
$$
将左端分别除以 $y,y^2$，在 $0\le t\le1$ 上取最大，得到 $p(1-1/(p-1))^{p-2}/(p-1)$ 及 $4[p/(p-1)]^2(1-2/(p-1))^{p-3}$。用 $(1+z/s)^s\ge1+z$ 分别界为 $9/16$ 和 $27/16$。所以 $F$ 的一、二阶逆温导数遗漏量可保守取

$$
 \frac{V_1}{X},\quad V_1=0.45 U_1+\frac{2y}{b_0} U_0,\qquad
 \frac{V_2}{X},\quad V_2=(0.45)^2U_2+2U_1+
     \frac{1.8y}{b_0} U_1+\frac{4(y+2y^2)}{b_0^2} U_0.
$$

对混合导数 $F_{x\beta}$，在 $r_x$ 与 $X$ 的中间半径先取 $V_1/X$，再用 Cauchy 一阶界。最初的固定截面程序对 $V_1$ 采用更松的 $1/(X-r_x)$ 代替 $y$，也因 $r_x<1$ 有效。

### 2.4 耦合与纵场的连续变化

[纵场插值与 Hessian 程序](../../code/src/ft_tc_crossing_roots_fold.py)取
$d=10^{-6},\ z=(\Delta-0.04)/d\in[0,4]$，节点 $0,1,2,4$。这里开始 $z$ 单独出现时表示纵场坐标。各节点使用上面的实参数余项。纵场方向用三次 Lagrange 插值，记基函数为 $l_i(z)$，传递区间余项时乘 $\sup\sum_i|l_i|$。纵场导数的误差对节点误差使用 $\sup\sum_i|l_i'|$。两项界分别在 128 个小区间上验证。合并多项式本身时用 Newton 差商，保留各节点之间的相消。

额外插值误差用 $|\Delta-0.04|=R_d=0.01$ 的 Cauchy 轮廓。在每个实 $\beta\in[b_0,b_1]$ 上取复半径 $h_\beta=0.4$，记 $c=b_1+h_\beta$。有
$\operatorname{Re}(\beta\Delta)\ge (b_0-h_\beta)0.04-c R_d$，
$|\operatorname{Im}(\beta\Delta)|\le0.04 h_\beta+cR_d$。
用此界和 $\operatorname{Im}[\beta(\Delta+0.8)]$ 的相应界验证主根实部大于 $1/2$。场复半径 $X_c$ 取 $0.026$，窄区可取 $0.016$。若函数模在轮廓上至多 $M$，插值余量为

$$
 \le M\rho_d,\quad
 \rho_d=\frac{R_d}{R_d-4d}\frac{16d^4}{(R_d-4d)^4}.
$$

这来自积分核 $\prod_i(\Delta-\Delta_i)/[(\zeta-\Delta)\prod_i(\zeta-\Delta_i)]$。程序包住 $\prod_i |z-z_i|\le16$。对 $z$ 求导时，四个因子的导数和不超过 $4\cdot4^3$，再加分母导数，界为 $M\rho_d[16+d/(R_d-4d)]$。

当 $k\ne k_0$，利用 $\partial_k F=-\beta H$，在节点形成 $F(k_0)-\beta(k-k_0)H(k_0)$。令 $\delta_k=c|k-k_0|$，以 $B_j$ 表示场半径 $X_c$ 上的复域质量，则谱目标的线性化余量至多 $\delta_k^2 X_c B_2/2$。八阶以外的复域质量用 $2l q^9/(1-q)$，按 $m$ 加权的量再乘 $10+q/(1-q)$。场幂尾部与 2.3 节同法，改用复域 $l,q,a$。得到 $H$ 的截断界 $E_H$。于是复解析误差总项为

$$
 (B_0/X_c+\delta_k B_1)\rho_d
 +\delta_k^2 X_c B_2/2
 +\sup\sum_i|l_i|\,\delta_k E_H .
$$

在这个总项上按需乘 $s!/(X_c-r_x)^s$、$j!/h_\beta^j$ 控制导数。最后加入实节点的 $F$ 八阶余项与 $F,H$ 逆温插值误差，后者对 $\beta H$ 使用乘积法则。计算 $F_z$ 时直接对精确 $F(k)$ 插值，用其轮廓导数余量与基函数导数传递的节点误差。这里从未对仅在实区间上成立的数值误差直接求导。

## 3. 两个层次的隔离

### 3.1 固定截面的高精度根

[固定截面程序](../../code/src/ft_tc_crossing_roots.py)在前一节两个过渡区内检查 $F_{xx}>0$、两端 $F_x$ 异号。每个逆温只有一个内部最小点。以区间 Newton 法将 $F_x=0$ 收缩至 $x$ 子区间，再只在这段上检查 $F_\beta$ 的严格符号。由外侧正常和中间有序的证书，两次穿越各存在且唯一。

为提高点值精度，另用平方多项式压低正谱余量。写 $Z=D_{\rm dyn}/L$，
$\mathcal L[v]=B D_{\rm dyn}v(Z) B^\dagger/L^3$，
则 $\mathcal L[z^j]=T_{2+j}$。取任意三次实系数多项式 $p$ 满足 $p(1)=1$。八阶以上的和为

$$
 \mathcal L\!\left[\frac{z^7}{1-z}\right]
 =\mathcal L\!\left[\frac{z^7-zp(z)^2}{1-z}\right]
 +\mathcal L\!\left[\frac{zp(z)^2}{1-z}\right].
$$

第一项只用到六次多项式，第二项半正定，任一矩阵元模至多
$u\operatorname{tr}\mathcal L[p^2]/(1-u)$，$u\ge\|Z\|$。程序以迹矩中点求一个近似正交多项式，先舍入再用有理数严格归一化。正交性只影响余量大小，任何这样的 $p$ 都给出有效界。$T_j$ 本身超过 21 次的幂仍按正质量控尾。变动 $k$ 时精确乘以 $\exp[-(j+1)\beta x(k-k_0)]$。

点值用于压紧极小值。若 $m\le F_{xx}\le M$ 且 $m>0$，可用
$F(y)-|F_x(y)|^2/(2m)\le\min_x F\le F(y)$。步长 $r$ 的中心差商与导数相差至多 $r(M-m)/4$，由左右 Taylor 积分余项相减得到。在逆温轴使用最小值的导数 $F_\beta$ 收缩根区间，最后在更大的两端独立核查异号。用 $|F_{x\beta}|/m$ 传播根区间给 $x$ 带来的不确定度。对 $F_\beta$ 的高精度点值，若复逆温半径 $h$ 上 $|F|\le M_0$，对称差商的误差取 $M_0 r^2/[h(h^2-r^2)]$，由所有三次及以上奇数项求和。再用 $2M_0/h^2$ 和 $F_{x\beta}$ 的上界传递盒宽。最终以 $-x F_\beta/H$ 给出两根潜热。

### 3.2 一整条纵场区间

在 $0.04\le\Delta\le0.040004$、全耦合带和整个 $[0.2068,0.20956]\times[0.001,0.020]$ 上，按 $(\beta,x)$ 求导。[证书](../../results/runs/2027-01-02-ft-tc-crossing/roots/fold.json)验证
$\nabla^2 F\succeq0.003 I$，方法为逐盒确认减去 $0.003 I$ 后各顺序主子式严格正。同时有 $F_z>0$。矩形四边上无正位移竞争，由三矩排除和纵场单调性传递。

于是 $F$ 的非正集合为凸集，负值投影若存在便是一个开温区。低纵场时内点有负值，较大纵场端全域为正。最高或最低温根处 $F_x=0$，且同一温度不可能有两个不同的共存正场。只有在闭合点才同时满足 $F_\beta=0$。当 $\min_{\beta,x}F$ 过零，它的唯一最小点给出孤立共存。四边已排除，故闭合点为内点，Hessian 非退化。

实际以数值 Newton 得到一个试探点 $y$，用
$F(y)-\|\nabla F(y)\|^2/(2\mu)\le\min F\le F(y)$，
$\operatorname{dist}(y,\arg\min F)\le\|\nabla F(y)\|/\mu$
作区间检验，$\mu=0.003$。沿 $z$ 用最小值的导数 $F_z$ 收缩，再以略宽区间的两端异号复核。最后以 Hessian 区间逆收缩 $F_x=F_\beta=0$。程序在耦合带两端和中心分别隔离了纵场临界值。连续带的存在性还使用了 $D$ 对 $g$ 严格递减，即只须在最小耦合验证有序见证，在最大耦合验证正常。由严格正的 $F_z$ 和非退化性，纵场临界值对每个中间耦合都唯一。

## 4. 有序区内能否还有另一次幅值切换

仅排除正常态无法解决这个问题。取给定温度的全局最小值 $\eta_{\min}=e^{\beta D_{\rm eq}}\le1$。对每个场 $x$ 都有 $I-\eta_{\min}\mathcal P/L\succeq0$，故 $R(\eta_{\min},x)\ge0$，每个正的平衡场都使它等于零。只要含全部候选的区间上该非负函数或其除以 $x$ 的商严格凸，就至多有一个零点。以下两个界由[幅值检验](../../code/src/ft_tc_crossing_roots_amplitude.py)实现。

### 4.1 有限跳幅温窗

若 $\operatorname{tr}S_1\ge s>0$，且 $\det S_1\ge-e$，则 $S_1\succeq-(e/s)I$。在 $I-\mathcal P/L$ 中配方，动路径块的余项非负，所以相同下界适用于完整算子。由此 $1-\eta_{\min}\le e/s$。程序以十个场小区间压紧
$\operatorname{tr}S_1\ge2-(2-\mathrm{gap})/L-2z/[L(L-z)]$，其中 $\mathrm{gap}=1-\rho$，
$z=2[\cosh(\beta\sqrt x/2)-1]$。由 $F_z>0$ 只需在 $\Delta=0.04$ 给出 $F$ 全局下界。取 $e=0.020|\min F|$ 的上界，得到 $1-\eta_{\min}<8.50\times10^{-7}$。

$R(\eta,x)/x$ 中的 $(1-\eta)(1-\eta\rho)/x$ 二阶导数非负。剩余正幂和的二阶导数与 $F_{xx}$ 的差，用实参数绝对质量在 $Y=0.07$ 处界为 $2(1-\eta)B_1/Y^3$。这里使用 $x/Y\le1/3$，故对 $p\ge3$ 有 $(p-1)(p-2)(x/Y)^{p-3}\le2$。扣除这一界仍有正余量 $>0.2579$。

### 4.2 连续温窗

从三矩下界 $G_-\preceq Wr^2 L S_1$ 及去掉一次项后的严格正余量，有

$$
 1-\eta_{\min}\le
 \frac{4q^2\beta(\alpha-k)_+\, X}
 {W r^2\operatorname{tr}G_-},\qquad X=0.003 .
$$

这里用 $1-\rho\le1,L\ge1$，右侧各因子按全温窗取上界，结果小于 $10^{-7}$。对 $\eta\in[1-10^{-7},1]$ 直接验证 $R_{xx}>0$。先在前三矩构成的行列式中，保留 $x$ 的 0 至 9 次系数。第 10 次以后的场幂尾部对 $R_{xx}/x$ 的贡献不超过 $90 X^7 B_0(Y)/Y^{10}$，其中 $Y=0.06$，$B_0$ 只计前三矩。使用 $x$ 的缩放变量 $y=x/X$ 后，求导时显式还原 $X^{-2}$ 与 $X^{-3}$。

对第 4 矩及以后取 $Y=2X$，$l=e^{\beta kY}$，$q=2l[\cosh(\beta\sqrt Y/2)-1]$。尾部的两对角绝对质量分别至多 $a,c=l^4 q(M_3)_{ii}(Y)/(1-q)$，非对角至多 $\sqrt{ac}$，由正谱界给出。若前三矩部分的三个独立元绝对质量为 $u,v,w$，则对行列式的遗漏贡献至多
$uc+wa+2v\sqrt{ac}+2ac$。其最低阶为四次，故再乘 $12X/Y^4$ 控制对 $R_{xx}/x$ 的影响。系数界用到 $5X\le3Y$。程序分别包住 $R_{xx}(0)$ 和 $[R_{xx}(x)-R_{xx}(0)]/x$，在 29 段温区均严格为正。已经丢弃的区间余项没有被当作多项式直接求导。

## 5. 有限跳幅窗口内的温度导数

[内部检验](../../code/src/ft_tc_crossing_roots_interior.py)对 $0.04$ 起始的整条耦合带及对应纵场小区间使用同一套矩阵。令 $\eta(\beta)$ 和 $x(\beta)$ 是有序区内的全局最优谱参数与场，$R=R_x=0$。上节的严格凸性和正谱给出 $R_{xx}>0,\ R_\eta<0$。于是

$$
 \eta'=-R_\beta/R_\eta,\quad
 J_*=R_{x\beta}+R_{x\eta}\eta',\quad
 x'=-J_*/R_{xx}.
$$

在每个逆温、场矩形上按次序检查。

1. 若 $F>0$，排除。
2. 若 $xR_{x\eta}-R_\eta>0$，则 $\partial_x(R/x)$ 随 $\eta$ 上升。有序支在 $\eta<1$ 已满足这个导数为零，故 $F_x<0$ 的场必排除。
3. 用 $R(\eta)=0$ 和 $\eta-1=-xF/R_\eta(\bar\eta)$ 再限制 $\eta$，其中 $\bar\eta$ 介于 $\eta$ 和 1。若 $R_x$ 区间不含零，排除。
4. 余下所有矩形验证 $J_*<0$。因此 $\mathrm d x/\mathrm d\beta>0$，固定 $g$ 升温时平衡光子密度严格递减。

写 $\mathcal L=\log\eta$，则 $\Delta U=\mathcal L'$，$\Delta s=\beta\mathcal L'-\mathcal L$。这两者中任一为零时必有 $\eta'\in[-\epsilon/\beta,0]$，这里 $\epsilon$ 是 $1-\eta$ 的上界，因为 $-\eta\log\eta\le1-\eta$。凡无法排除这个条件的矩形，都进一步验证

$$
 \eta''=-\frac{R_{\beta\beta}+2R_{\eta\beta}\eta'
             +R_{\eta\eta}(\eta')^2-J_*^2/R_{xx}}{R_\eta},
 \qquad \mathcal L''=\eta''/\eta-(\eta'/\eta)^2>0 .
$$

于是每个零点对逆温都只能从负穿到正，且共存两端有相反极限，故每一类各只有一个内部零点。这里没有要求 $\mathcal L''$ 在整个有序区均为正。

**谱参数离开 1 的误差。** 将 $R(\eta)$ 展成 $xF+(\eta-1)H+E$，在复逆温、场半径上用 $|E|\le\epsilon^2 B_2/2$，再以 Cauchy 估计各偏导。$R_\eta$ 与 $H$ 的差同理用 $\epsilon B_2$。$H$ 的节点误差按第 2 节的方法，去掉 $1/x$，将 $U_0,U_1$ 换为 $U_1,U_2$。$H_{\beta\beta}$ 用复域 $E_H$ 与逆温半径直接估计。变动耦合的额外质量不超过 $c|k-k_0|X_c B_2$。程序在所有未被排除的盒上向外传递这些误差。

中心参数的两个根另有不相交的温度括界。先用 $F_x=0$ 的 Newton 下限定位有序场，再交替收缩 $\eta-1$ 和 $x$。后者解
$F_x+[(\eta-1)(xH_x-H)+xE_x-E]/x^2=0$。
对给定点用 $\log\eta=(\eta-1)/\tilde\eta$、$\eta\le\tilde\eta\le1$ 包住对数。入口、出口及内部两个温度零点合起来，只给平衡路径的静态结果，不描述扫温速率、滞回或隧穿时间。

## 6. 连续边界温窗内的三个标记

### 6.1 消去边界零值

取 $k_0=1/(16\times0.4300436^2)$，$\delta k=k-k_0$。对 $x>0$ 定义 $w=\beta D(k_0)/x$。在 $x=0$ 用解析延拓给出 $w=\beta(k_0-\alpha)$。以 $k_0$ 计算行列式，写

$$
 J(\beta,x,w)=R(e^{xw},\beta,x)/x,\qquad J(\beta,x,w(\beta,x))=0 .
$$

因为 $R$ 的常数项消去，即使 $x\to0$ 也有 $J_w\to-(1-\rho)<0$。实际自由能差和对 $x$ 的驻点条件为

$$
 \mathcal L=\beta D=x(w+\beta\delta k),\qquad
 E=\mathcal L_x=w+xw_x+\beta\delta k=0 .
$$

沿用第 4 节有序支谱参数夹逼。那里所得 $1-\eta_*\le\epsilon$ 的右侧对 $X$ 的末次乘法来自相对压力的因子 $x$，因此对每个场都有
$1-\eta_*\le x\epsilon/X$，$X=0.003$。由 $|\log\eta_*|\le (1-\eta_*)/(1-\epsilon)$，有序支满足
$-\epsilon/[X(1-\epsilon)]-\beta|\delta k|\le w\le\beta|\delta k|$。结合[三矩排除](finite-t-crossing-roots-pressure.md)，传入后续隐式微分的实域缩至

$$
 0.21745\le T\le0.21828,\quad
 0\le x\le0.0012,\quad
 -0.000020\le w\le0.000001.
$$

[有序支程序](../../code/src/ft_tc_crossing_roots_channel.py)在这个盒上包住 $J$ 的偏导。隐式求导使用

$$
 w_i=-J_i/J_w,\qquad
 w_{ij}=-(J_{ij}+J_{iw}w_j+J_{jw}w_i+J_{ww}w_iw_j)/J_w.
$$

对上式再次施加 $\partial_x+w_x\partial_w$ 得 $w_{\beta\beta x}$，其中复合项里的 $w_\beta$ 按 $w_{\beta x}$ 求导。程序得到 $J_w<0,\ w_x>0,\ w_{xx}>0,\ w_{\beta x}<0$。这也单独验证所有有序驻点都满足 $E_x=2w_x+x w_{xx}>0$。

### 6.2 沿平衡支的零点

令 $G=E_\beta=w_\beta+\delta k+xw_{\beta x}$。有 $x'(\beta)=-G/E_x$。在 $G=0$ 处有 $x'=0$，故沿平衡支的导数为 $G'=w_{\beta\beta}+xw_{\beta\beta x}>0$。内能与熵差的公式为

$$
 \frac{\Delta U}{x}=w_\beta+\delta k,\qquad
 \frac{\Delta s}{x}=\beta w_\beta-w,\qquad
 \frac{\mathcal L_{\rm eq}''}x=w_{\beta\beta}-\frac{G^2}{xE_x}.
$$

若其中任一差值为零，则 $-xw_x/\beta\le w_\beta+\delta k\le0$，从而

$$
 \frac{\mathcal L_{\rm eq}''}x\ge w_{\beta\beta}-
 \frac{x(w_x/\beta-w_{\beta x})^2}{2w_x+xw_{xx}}>0.
$$

程序在分式中对 $x/(2a+xp)$ 用 $x$ 的上端点，因固定 $a>0,p>0$ 时它随 $x$ 严格递增。由此三种零点对逆温都只能从负穿到正。窗的两端，$G,\Delta U/x,\Delta s/(\beta x)$ 同趋 $-\beta\partial_\beta\alpha$，两端符号相反，所以三个内部标记各唯一。在 $G=0$ 处 $\Delta U/x=-xw_{\beta x}>0$，在 $\Delta U=0$ 处 $\Delta s=-\mathcal L_{\rm eq}>0$。按升温排序就是 $T_P<T_U<T_s$。当两根汇合、温窗消失时，端点导数变零，此排序不作延拓。

中心参数的数值定位用 $J=0,\ wJ_w-xJ_x=0$。在各个已知有序的试温度上，对 $(w,x)$ 联立应用区间 Newton 收缩。存在性来自已验证的有序解，最后只需要各标记两侧的相反符号。

### 6.3 为何需要重新作迹

$x$ 极小且 $w$ 与耦合引起的变化可以相当，直接除以 $x$ 传播谱根的绝对误差会发散。[整数迹](../../code/src/ft_tc_crossing_roots_channeltrace.py)与[节点变换](../../code/src/ft_tc_crossing_roots_channelnodes.py)在每个次幂上先完成消去。取 $\Delta=0.05+5\times10^{-7}z$，$z=0,1,2,4$，分母 $8\times10^6$，对角整数为 $80000u-(20000+z)Z$，翻转系数 $4\times10^6$。取 $j\le7$，指数阶 $p\le180$，绝对行和不超过 $5.4$，实节点有 $5.4\beta<25$，故 $2^8 25^{181}/181!<10^{-60}$。将截断的 $R(\eta)=\sum_{m=0}^{16}c_m(x)\eta^m$ 代入 $J$，得到系数

$$
 [x^p w^i]J=\sum_m\frac{m^i}{i!}[x^{p+1-i}]c_m(x),
 \quad 0\le p\le10,\quad 0\le i\le p+1.
$$

逆温在 $[0.21732,0.2185]$ 对应区间取 16 个切比雪夫根，椭圆参数 32。实逆温向外扩半径 0.4，纵场以 $0.05$ 为圆心取半径 $0.01$，按第 2 节检查主根支。令 $|w|\le0.1$，$|x|\le X_c=0.0024$，若实场不超过 $0.00065$ 则另取 $X_c=0.00085$ 压紧余项。第 2 节中把 $l$ 换成 $e^{(c k_0+0.1)X_c}$，则第 8 矩及以后对 $R$ 的影响至多 $4(1+a)a q^8$。对已算到的矩使用更大场半径 $Y=0.08$，记 $u_Y=2l(Y)\sum_{j=0}^7 q(Y)^j$，遗漏的 12 次及以上幂贡献不超过 $2(1+u_Y)^2(X_c/Y)^{12}$。这些都是 $R$ 的界，转成 $J$ 的界时各除以 $X_c$。

实纵场插值用第 3 节的轮廓估计，令 $r=0.01,\ d=2\times10^{-6}$，余项不超过 $[r/(r-d)][d/(r-d)]^4 B_0/X_c$。各个纵场节点的尾部和切比雪夫误差分别乘同一组相对节点的 Lebesgue 常数上界。对前者在逆温方向用半径 0.4 的 Cauchy 估计，对后者沿用椭圆混叠导数界。在 $w,x$ 方向都用复半径减去实域最大模作为求导余量，并保留各方向的阶乘。
