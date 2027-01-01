# 全场单谷与光场四阶累积量变号可以并存

## 1. 主张范围

[平衡模型和符号](finite-t-crossing-fredholm.md#1-目标与记号)中 $x=h^2$，$D(x)=mx+f(T,\sqrt{x})-f(T,0)$，$m=1/(16g^2)$。注意三种不同的断言。

- 甲，$D(x)>D(0)$ 对所有 $x>0$ 成立，平衡位移始终为零。
- 乙，$D_x(x)>0$ 对所有 $x\ge0$ 成立。它比甲强，连静态亚稳的有限位移谷也被排除。
- 丙，真实有限量子态中光场正交量（field quadrature）$a+a^\dagger$ 的 Binder 累积量为负，即四阶矩超过二阶矩平方的三倍。丙可以和乙同时成立。

在 $\Delta=0.04482,\ g=0.427$，甲覆盖所有 $T>0$，乙覆盖 **所有 $T\ge0.16$**。甲由[热相界](finite-t-crossing-band.md)在精确交点的结论和下方的单调性得到。乙是本节的连续覆盖。真实量子态的正负号由[单独的有限环界](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/rounded.json)判定。注意乙约束的是无限系统的自由能。它没有指定有限系统瞬时光场概率密度的峰数。

**参数延伸。** 固定 $h\ge0$，取符号使各耦合铁磁、各场非负。Trotter 分解后，正虚时间键强度 $K_\tau=\tfrac12\log\coth(\beta h/(2L))$ 随 $h$ 递减。对 $h$ 的压强导数包含与 $J,\Delta$ 无关的归一化项和 $K_\tau'$ 乘时间键平均。后者的键平均随空间耦合和纵场增大，见[二副本证明](finite-t-crossing-roots.md)的第二 Griffiths 不等式。对两条键同样展开副本差积，系数仍非负。因此 $-\partial_h f$ 随 $\Delta,|J|$ 增大而不增。也可先对有限场区间积分，取极限再用正温可微性。于是对 **$\Delta\ge0.04482,\ 0<g\le0.427$** 甲、乙分别仍在上述温区成立。此单调性没有给有限量子累积量判号。比较独立自旋还得
$$
 -\partial_x f\le\frac{\tanh(\beta\sqrt{x}/2)}{4\sqrt x}
 \le \frac\beta8,\qquad
 -\partial_x f\le\frac1{4\sqrt x}.
$$
第一式的原点取极限。只需处理 $2.25\le\beta\le6.25,\ 0\le x\le0.532$，因为 $2.25<8m,\ 16m^2\cdot0.532>1$。

## 2. 对主根的严格导数检验

用[连续虚时空间算子](finite-t-crossing-fredholm.md) $P$，常温下该算子除过零横场的大根。记其特征值 $\lambda_1>\lambda_2\ge\cdots\ge0$，$E_j$ 是 $j$ 阶基本对称函数。置
$$
 w=\zeta e^{-\beta mx},\qquad
 F=e^{9\beta mx}\det(1-wP),\qquad
 L=e^{9\beta mx}\left.\partial_x\det(1-wP)\right|_\zeta .
$$
真实主根对应 $\zeta_*=\exp(\beta D)$。固定 $x$，从行列式中单独提出 $1-w\lambda_1$。由迹类性，余下乘积关于 $\zeta$ 在该点连续，因而
$$
 F_\zeta(x,\zeta_*)=-\frac{e^{9\beta mx}}{\zeta_*}\prod_{j\ge2}(1-\lambda_j/\lambda_1)<0 .
$$
这里用到了主根单重及 $\sum_{j\ge2}\lambda_j<\infty$。行列式的 $x$ 幂级数在原点也解析，因 $|E_j(x)|\le E_1(|x|)^j/j!$ 在紧集上给出共同可求和主界。主根分支的连续性和隐函数定理给出 $\zeta_*(x)$ 可微。对 $F(x,\zeta_*(x))=0$ 求总导，利用根上的 $F_x=L$ 和 $\zeta_*'=\beta D_x\zeta_*$ 得
$$
 L(x,\zeta_*)=e^{9\beta mx}\beta D_x\prod_{j\ge2}(1-\lambda_j/\lambda_1).
$$
积严格为正。计算 $L$ 时固定 $\zeta$，若先代入 $\zeta_*(x)$ 再求导会只得到零。

把 $j=0,\ldots,8$ 的项分别写为
$$
 A_j=e^{(9-j)\beta mx}E_j,\qquad
 B_j=e^{(9-j)\beta mx}(E_j'-j\beta m E_j).
$$
$F_8,L_8$ 分别是带 $(-\zeta)^j$ 的和。令 $H=E_8(E_1-E_1(0))/7$。九条路径中至少七条非常路径，按可删除的非常路径求和，得到系数逐项有 $E_9\le H,\ E'_9\le H'$。又有
$$
 (j+1)E_{j+1}\le E_1E_j,\qquad j E'_{j+1}\le E_1 E'_j .
$$
对导数项标记一条带微分权的路径，在余下的 $j$ 条中删除一条即可。格拉姆行列式被相应的对角元乘剩余子式上界。$wE_1<8$ 时两条交替尾分别递减，因此
$$
 F_8-\zeta^9H\le F\le F_8,\qquad
 L\ge L_8-\zeta^9H'.
$$
对照 [端点代码](../../code/src/ft_tc_crossing_single.py) 中取第九项的区间，与上式等价。场次幂截断的导数尾界来自对正系数上界逐项求导。若从 $k$ 起的系数乘 $x^k$ 后相邻比至多 $r<1$，第一项系数上界为 $a$，导数尾不超过 $a x^{k-1}[k+r/(1-r)]/(1-r)$。

**如何得到 $\zeta_*$ 的两侧。** 取 $\zeta_\ell=1+c_\ell x,\ \zeta_u=1+c_u x$。在 $0<x\le x_R$ 的整段证明 $F(x,\zeta_\ell)>0$。在原点 $P$ 的大根单重，故下乘数低于真实主根，这个方向不能在中途改变。上乘数处行列式为负，至少有一个特征值越界，故上乘数大于真实主根。最后只在本片 $[x_L,x_R]$ 检验 $L>0$，覆盖两乘数之间的全部可能值。用 $s\in[0,1]$ 把 $c$ 在 $c_\ell,c_u$ 间线性插值。若九次伯恩斯坦多项式（Bernstein polynomial）的所有控制系数都正，则整个区间为正。这是充分条件。温度固定的两个端点另按原始多项式核对，见[端点记录](../../results/runs/2027-01-02-ft-tc-crossing/readout/single.json)。

## 3. 连续温区的插值余项

[连续检查](../../code/src/ft_tc_crossing_single_band.py)使用 8 个倒温度段，中心 $2.5,3,\ldots,6$，半宽 $1/4$。每段取 32 个第一类切比雪夫零点，取样记录来自[精确小环矩](../../code/src/ft_tc_crossing_single_nodes.py)。实际每一项关于 $x$ 的区间多项式在节点处同时包围所有实场。压缩末端时保留 $x^{44}$，高于此阶的部分在 $[0,0.532]$ 用霍纳法包入其系数。$H,H'$ 用真实解析主界的区间值，不将带未知符号的第九阶截断误差视为可插值函数。

实轴上 $E_1=2e^{\beta/5}\cosh(\beta\sqrt{x+\Delta^2}/2)/\lambda_0$，$\lambda_0\ge e^{\beta/5}$。配方
$\sqrt{x+\Delta^2}/2-mx\le1/(16m)+m\Delta^2$
配合 $c_u\le0.30$ 给出 $w E_1<8$。所有段都验算了乘数范围。

复倒温度取每段参数为 8 的伯恩斯坦椭圆。其上 $|\beta|<7.2,\ |\operatorname{Im}\beta|<1,\ \operatorname{Re}\beta>1.48,\ |\beta|-\operatorname{Re}\beta<0.34$。零场根号的被开方数 $\sinh^2(\beta\Delta/2)+e^{-4\beta/5}$ 实部为正，取大根的解析延拓，$|\lambda_0|\ge0.99 e^{\operatorname{Re}\beta/5}$。用[格拉姆系数的非负性](finite-t-crossing-fredholm.md#2-为什么短环能控制无限链)，取绝对值后以 $|\beta|$ 的未归一化核控制。再用对角元乘积，可取
$$
 |E_j|\le20^j/j!,\qquad
 |E'_j|\le7j\,20^j/j!,\qquad |e^{\beta mx}|<4 .
$$
导数常数来自 $\partial_x\log\cosh(|\beta|\sqrt x/2)\le|\beta|^2/8$。这些界对 $H,H'$ 的对应乘积也适用，舍去阶乘后已足够。

在固定实 $x,s$ 处，对 $F$ 的上下比较式除以 $x$ 再插值，$x=0$ 用一阶导数。它们在原点为零，可积其 $x$ 导数控制商。对 $L$ 的下比较式直接插值。三者在椭圆上的统一上界可取
$$
 B=100\sum_{j=0}^{9}4^{9-j}20^j2^j.
$$
因子 100 覆盖对指数、乘数和子式的微分。32 节点插值误差至多 $4B\cdot8/(7\cdot8^{32})<10^{-10}$。代码固定扣掉 $10^{-10}$。误差用于固定场上的函数值，既不微分拟合结果，也不用误差界去推根的数目。

切比雪夫基变换到区间 $u\in[0,1]$，用
$$
 T_k(2u-1)=\sum_{j=0}^k(-1)^{k-j}{2k\choose 2j}u^j(1-u)^{k-j}
$$
升阶至 31 次。最后两段按需二分，所有控制行逐个通过上下界和斜率检验。对场的正性用区间霍纳与递归细分，片间连续覆盖，见[温区记录](../../results/runs/2027-01-02-ft-tc-crossing/single/thermal.json)。

## 4. 不依赖单个样例的渐近区间

下面回到精确 $\Delta_*$，沿用[标度变量](finite-t-crossing-binder.md)。令
$$
 \epsilon=N^{-1/3}\le10^{-10},\quad
 T=T_*-rt\epsilon,\quad
 m=m_*+\rho\, T_*\epsilon^2/k,\qquad 0.3\le\rho\le1,\quad0\le t\le3.2 .
$$
现在 $m>m_*$，已知所有正温都处于正常相。$0\le x\le 5\cdot10^{-6}$ 取
$a=-\alpha_{TT}/2,\ f=F_T,\ C=-R_{xx}/2$ 在包含中心和测点的盒内作区间包围。由 $D_x=m-R-xR_x$ 及积分型余项，
$$
 D_x\ge \rho T_*\epsilon^2/k+
 a(rt\epsilon)^2 -2 f rt\epsilon x +3 C x^2 .
$$
右端取各不利端点。配方得到 $D_x/\epsilon^2>0.02675$。从 $5\cdot10^{-6}$ 到 $0.0007$，用较宽的 $C$ 包围，$3Cx>2frt\epsilon$ 仍成立。

在 $[0.0007,0.54]$，固定 $\zeta_\ell=1,\ \zeta_u=1+1.05x^3$。已知 $\zeta_*>1$。$E_j$ 未除零场大根时关于正 $\beta,\Delta$ 的系数分别非负，用温带两端的热迹系数加上归一化区间覆盖全带。沿用第 2 节的上乘数检查和伯恩斯坦导数正性，最后接到算子范数界。详见[渐近单谷计算](../../results/runs/2027-01-02-ft-tc-crossing/readout/monotone.json)。

该大尺寸充分界用于说明交点邻域内可系统调节的参数范围。第 1 节的具体参数不必满足这一渐近门槛。
