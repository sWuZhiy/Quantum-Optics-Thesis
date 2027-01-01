# 零温端点的光跳幅、潜热和静态势垒

## 1. 相同温度下的三个激活指数

沿用[平衡一维链](finite-t-crossing-strip.md#1-比较对象和覆盖范围)，$J=-.2,\hbar=k_B=\omega=1$，纵场 $d=\Delta$，$x=(4g\varphi)^2$。先取空间热力学极限，再考察 $\beta=1/T\to\infty$。每站自旋压强 $p$ 从全向下构型计能。定义
$$
 R=\frac{p(T,d,x)-p(T,d,0)}x=\alpha-Fx-vx^2+\cdots,\qquad M=\max_{x\ge0}R,\quad g_c=1/(4\sqrt M)
$$
其中 $F=a_4,v=a_6$。在正场全局共存点 $x_c>0$ 定义每站的相干光子密度跳幅 $P=x_c M$，潜热 $Q=T x_c R_T(x_c)$，沿实腔位移的静态势垒
$\mathcal B=\max_{0\le x\le x_c} x[M-R(x)]$。下标 $T$ 始终表示固定 $d,x$ 求偏导。

记 $d_0=.4,\ A_0=1.2,\ z=e^{-A_0\beta},\ y=\beta z$。在 $d=.4$，
$$
 \boxed{\quad P\sim\frac{108}{35}y,\qquad
 Q\sim\frac{1296}{175}y^2,\qquad
 \mathcal B\sim\frac{5184}{1225}y^3 .\quad}
 \tag{1}
$$
光子密度、潜热和静态势垒的激活指数分别是 $1.2,2.4,3.6$，位移模 $\sqrt P$ 的激活指数是 $.6$。消去温度后
$$
 \frac{Q}{P^2}\longrightarrow\frac79,\qquad
 \frac{\mathcal B}{P^3}\longrightarrow\frac{35}{243}.
$$
潜热额外少一个 $y$，来自零场响应的温度导数也受最低激发能抑制。势垒未换算成有限尺寸系统的跃迁时间。[有理系数与圆盘检查](../../results/runs/2027-01-02-ft-tc-crossing/strip/activation.json)只用于低温渐近，未确定主项达到给定相对精度的起始温度。

若 $r=(d-d_0)/[(144/25)y]$ 趋于某个固定 $r_0<1$，则式 (1) 的光和热分别乘 $1-r_0$，静态势垒乘 $(1-r_0)^3$。此时 $Q/P^2\to7/[9(1-r_0)]$。以下在 $|d-d_0|\le C y$ 上对每个固定 $C$ 取一致估计，不据此推断固定 $d<.4$ 的极低温潜热符号。

## 2. 激发组与四次项的变号

令 $A=.8+d$。由[深冷四次项](finite-t-deep-edge.md#3-低温根的对数规律)和[合并极点](finite-t-crossing-strip-frost.md#22-三站和四站环的合并极点)得
$$
\begin{aligned}
 \alpha&=1/(4A)+(5/12+o(1))z,& \alpha_T&=(1/2+o(1))\beta^2z,\\
 F&=K(d-d_0)-(25/96)y+(3625/1728)z+o(z),& K&=625/13824,\\
 F_d&=K+o(1),& F_T&=O(\beta^3 z).
\end{aligned}
\tag{2}
$$
将已有的右侧公式延至窄带 $d<d_0$ 时，三站全向上态和单翻转态虽交换次序，仍可保留原指数基准。合并因子 $\int_0^1e^{-2s\beta(d-d_0)}ds$ 由 $e^{2C\beta y}$ 控制。对 $d$ 求导至多多出 $2\beta$，对 $\beta$ 求导至多多出 $2Cy$。其余未合并的有限个分母均远离零。四站的单翻转激发组仍有谱隙。因而从 $d_0$ 改到 $d_0+O(y)$，热修正至多变化 $O(\beta^m yz)=o(z)$，其中 $m$ 为常数。对 $\alpha$ 的恒等式直接求温度导数即得 $\alpha_T$。$K$ 来自零温四次项 $(d-d_0)/[16A^3(d+.4)]$。

在 $d=d_0$，写 $H=H_0+hV$，$V=\sum_i\sigma_i^x/2$。对 $n=4,5,6$ 的周期环，第一激发组为能量 $A_0$ 的 $n$ 个单翻转态，投影记为 $\Pi$。组内 $V$ 的矩阵元为零。单翻转能隙的二阶分裂由
$$
 D=\Pi V(1-\Pi)(A_0-H_0)^{-1}_{\perp}(1-\Pi)V\Pi-E_{n,2}\Pi
$$
的本征值决定，$E_{n,2}=-n/(4A_0)$ 是总基态能量的 $h^2$ 项。展开热权 $e^{-\beta h^2 D}$，每站压强中的 $zx$ 与 $\beta z x^2$ 系数分别为 $-\operatorname{Tr}D/n$ 和 $\operatorname{Tr}(D^2)/(2n)$。三种环长直接求和都得 $5/12,25/96$。这核对了热修正的主系数。无限链式 (2) 另外依赖相邻环消根恒等式。

因 $F_d>0$，充分小的 $T>0$ 下唯一低温纵场根为
$$
 d_{\rm edge}(T)=d_0+(144/25)y-(232/5)z+o(z).
$$
由[低温全场判定](finite-t-crossing-strip-frost.md)，从 $d_0$ 到该根左侧确有唯一正跳幅，该根及其右侧不再有正跳幅。故[原低温对数展开](finite-t-deep-edge.md#3-低温根的对数规律)也定位真实起始相界的变阶点。若严格取 $d=d_0+(144/25)y$，次项说明已在无跳幅侧。仅知道 $r\to1$ 时应比较更细的距离。

## 3. 从有限环得到无限链的六次项极限

实横场下，改变横场符号使矩阵的非对角元非正。路径转移算子是正半定的，因为相互作用因子为向上路径指示函数的正系数内积指数，幂级数逐项是 Gram 核，其余权重可吸收到两侧。由最大本征值 $\lambda$ 有
$$
 Z_5\le\lambda Z_4,\quad \lambda^4\le Z_4,\qquad
 T\log(Z_5/Z_4)\le p\le(T/4)\log Z_4 .
 \tag{3}
$$
$Z_n$ 是同一能量平移下量子环的配分函数。$p$ 对应无限链。

在 $d_0$ 取基态矢量的全向下分量恒为 1，记矢量各阶为 $\psi_k$，$E_{n,k}$ 是总能量的 $h^k$ 系数。全向下构型标为 0，其余构型的对角能为 $e_i$。逐阶比较薛定谔方程，
$$
 E_{n,k}=(V\psi_{k-1})_0,\qquad
 (\psi_k)_i=\frac{\sum_{\ell=1}^k E_{n,\ell}(\psi_{k-\ell})_i
            -(V\psi_{k-1})_i}{e_i}\quad(i\ne0).
$$
[有理递推](../../code/src/ft_tc_crossing_strip_activation.py)给出
$$
 E_n/n=-(5/24)x+v_0x^3+O(x^4),\qquad
 v_0=4375/497664,\qquad n=4,5 .
$$
三站环的六次项为零。四站和五站从 $x^4$ 起也有差别。只使用式 (3) 两侧已相同的系数。低实场下两环基态均有统一正隙，故 $T\log Z_n=-E_n+O(e^{-c\beta})$，$c>0$ 为某一常数。移能后纵场偏移对每站压强的影响至多为 $|d-d_0|$。

为避免直接交换零温极限与高阶求导，沿用[半无限逆温的谱隔离](finite-t-crossing-strip-frost.md)，将最低实纵场改为 $.398$，令 $H=.24[33.5/(\beta-.5)]^2,\ \beta\ge34$。在 $\beta=34$ 的圆盘隔离重算有余量 $>.05195$。后续缩放的逐路径证明仍成立，因为常路径指数抑制由 $d\ge.398$ 保证。于是
$$
 |R-\alpha+F x+v x^2|\le\frac{2T x^3}{H^6(H^2-x)}=O(\beta^{15}x^3)
 \quad(0\le x\le \beta^{-18},\ \beta\to\infty).
$$
对 $x$ 求一次、两次导数时，由正系数尾逐项求导，分别减少一、两个 $x$ 的幂次。取比较点 $x_\dagger=\beta^{-18}$，式 (3) 对 $R(x_\dagger)$ 的误差为
$O(x_\dagger^3)+O((y+e^{-c\beta})/x_\dagger)$。扣除式 (2) 的已知低阶项再除以 $x_\dagger^2$，得 $v(T,d)=v_0+O(\beta^{-3})$。

## 4. 为什么这里的跳幅是全局的

在 $[x_\dagger,.008]$，四站环的[基态不等式](finite-t-crossing-strip-frost.md#31-比较价保留到三次项)于 $d_0$ 给出
$-E_4/4\le(5/24)x-.008x^3$。小实场区间的热误差及纵场偏移都是 $o(x^3)$，故 $R<\alpha$。在 $[.008,1.5]$，$d_0$ 处的四站基态有严格统一余量，连续性保留这个间隔。对更大 $x$，用 $|\partial_h p|\le1/2$，在 $x\ge1.5$ 有 $\partial_xp\le1/(4\sqrt{x})<\alpha$，所以 $p(x)-p(0)-\alpha x$ 继续为负。

在 $[0,x_\dagger]$ 有 $R_{xx}=-2v_0+o(1)<0$。故 $F\ge0$ 时唯一最大点为原点，$F<0$ 时唯一正场全局最优且
$$
 x_c=\frac{-F}{2v_0}(1+o(1)),\qquad M-\alpha=v_0x_c^2(1+o(1)).
$$
由 $F_d=K+o(1)$，根左侧有 $-F=[K+o(1)]\,(d_{\rm edge}-d)$。在固定 $x_c$ 求温度偏导时，半径 $.5$ 的逆温圆盘给出
$$
 |R_T(x_c)-\alpha_T+F_T x_c|
 \le\frac{2(1+2\beta)x_c^2}{H^4(H^2-x_c)}.
$$
因 $x_c=O(y)$，此项和 $F_Tx_c$ 均为 $o(\beta^2z)$。所以 $R_T(x_c)\sim\beta^2 z/2$，$P\sim (5/24)x_c,\ Q/P\sim(12/5)y$。

再由 $R_x(x_c)=0$ 及二阶导数统一极限，
$$
 x[M-R(x)]=(v_0+o(1))x(x_c-x)^2\qquad(0\le x\le x_c).
$$
三次式在 $x=x_c/3$ 取最大值 $4x_c^3/27$。代入 $d=d_0$ 时的 $x_c\sim(2592/175)y$ 即得式 (1)。此处零场热响应趋零，与[高温切触附近](finite-t-crossing-strip-fold.md)的 $Q/P\to S_e>0$ 有不同的极限。
