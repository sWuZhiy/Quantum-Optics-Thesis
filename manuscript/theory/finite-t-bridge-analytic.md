# 上支与低温区域之间的解析插值界

采用[连续虚时算子和移位舒尔补](finite-t-global-schur.md)的平衡模型。取 $\hbar=k_B=\omega=1$，$J=-0.2$，自旋哈密顿量

$$
H_N=J\sum_i\sigma_i^z\sigma_{i+1}^z+
\frac{\Delta}{2}\sum_i\sigma_i^z+\frac h2\sum_i\sigma_i^x,\qquad
h=4g|\varphi|,\quad \beta=1/T,\quad x=h^2 .
$$

第 1–3 节界定衔接区的**连续参数插值误差**，第 4 节另检验固定耦合路径的高温段。用无限链零场系数 $F=a_4$，$a=-a_2$，$z=\beta a$。在衔接区取 $q=2,\ \theta=x,\ L=e^{zx}$。需控制 $F$ 及其物理参数导数，以及对实 $0\le x\le1.6$ 一致成立的六个量

$$
a,\quad W,\quad L-\theta,\quad \operatorname{tr}G_\theta,\quad
H(x)=\frac{\det G_\theta-x^2[x^2]\det G_\theta}{x^3},\quad
R_3=L^3-\operatorname{Tr}P^3 .
$$

这里 $P$ 是除以零场主本征值的空间转移算子，$H(0)$ 按解析延拓取值。每个节点扣除实际的 $[x^2]\det G_\theta$，包括 $F<0$ 的节点。多项式求值、截断和舍入另作区间外包。给两种正场判据相同的适用范围，是为了允许按单元切换判据。并不要求它们在整个场区间各自为正。

## 1. 参数范围与零场本征值隔离

取温度 $[0.137,0.19]$，纵场 $[0.39,0.40026]$。对 $\beta,\Delta$ 分别将闭区间 $[m-p,m+p]$ 映射为 $[-1,1]$，取 $64,32$ 个第一类切比雪夫根节点。每次仅对其中一轴使用伯恩斯坦椭圆，另一轴保持在实区间。椭圆在物理参数上的两半轴为 $p(r+r^{-1})/2$ 及 $p(r-r^{-1})/2$。

沿用[低温主路径隔离](finite-t-rectangle.md)的键权归一化。除去 $e^{\beta(0.2+\Delta/2)}$ 后，常路径块为

$$
\bar A=\begin{pmatrix}1&w\\ w&v\end{pmatrix},\qquad
w=e^{-\beta(0.8+\Delta)/2},\quad v=e^{-\beta\Delta}.
$$

记 $b_-\le\operatorname{Re}\beta\le|\beta|\le b_+$、$|\operatorname{Im}\beta|\le b_I$、$d_-\le\operatorname{Re}\Delta\le d_+<0.8$。令 $w_*=e^{-b_-(0.8+d_-)/2}$、$v_*=e^{-b_- d_-}$。一次只延拓一轴，故 $|w|\le w_*$、$|v|\le v_*$。在圆周 $|\lambda-1|=\eta=0.02$ 上有

$$
|(\lambda-1)(\lambda-v)|-|w|^2\ \ge\ \eta(1-\eta-v_*)-w_*^2>0 .
$$

鲁歇定理保证 $\det(\lambda I-\bar A)$ 在圆内恰有一个单根 $\bar\lambda$，即从实轴主根延续出的解析分支。令 $\ell_-=1-\eta$，则 $|\bar\lambda|\ge\ell_-$，次根与主根之比 $\rho=(1+v-\bar\lambda)/\bar\lambda$ 满足 $|1-\rho|\ge1-(v_*+\eta)/\ell_->0$。与 $\bar\lambda$ 对应的向量取 $(1,b)^{\mathsf T}$，其中 $b=w/(\bar\lambda-v)$，故 $|b|\le b_*:=w_*/(\ell_- -v_*)<1$。解析投影中的分母 $1+b^2$ 不为零。以下数值向放宽方向取整。

| 延拓轴 | $r$ | $b_-$ 下界 | $b_+$ 上界 | $b_I$ 上界 | $d_-$ 下界 | 圆周余量下界 | $\lvert1-\rho\rvert$ 下界 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\beta$ | 4.5 | 3.877 | 8.685 | 2.178 | 0.39 | 0.00528 | 0.754 |
| $\Delta$ | 64 | 5.263 | 7.300 | 0 | 0.2309 | 0.00926 | 0.676 |

## 2. 将舒尔补场域拓宽到与周期迹相同的范围

在[单站双翻转公式](finite-t-rectangle.md)中，主对角积分贡献含因子 $|\beta|^2/[\operatorname{Re}\beta\,(0.8+\operatorname{Re}\Delta)]$。若将分子与分母分开取最坏值，会放大 $e^{zx}$ 在大圆周上的上界。借用[上支解析估计](finite-t-upper-analytic.md)中实虚部的关系，

$$
\frac{|\beta|^2}{\operatorname{Re}\beta}
=\operatorname{Re}\beta+\frac{(\operatorname{Im}\beta)^2}{\operatorname{Re}\beta}
\le b_++b_I^2/b_- .
$$

其余两个固定端积分模分别至多为 $w_*,v_*^2$。由此得到

$$
 |z|\le z_*=
 \frac{(b_++b_I^2/b_-)/(0.8+d_-)+b_+^2(2b_* w_*+b_*^2v_*^2)}
 {4\ell_-^2(1-b_*^2)} .
$$

于是两轴的 $z_*$ 分别小于 $2.744,2.053$。对 $|x|=R$，常路径块范数、混合块范数平方与动路径块范数分别以

$$
 A_*=\frac{\sqrt{1+2w_*^2+v_*^2}}{\ell_-},\qquad
 B_2=\frac{4u}{\ell_-^2},\qquad d=\frac{2u}{\ell_-},\qquad
 u=\cosh(b_+\sqrt R/2)-1
$$

控制。代入三矩公式，令 $l=e^{z_*R}$，得

$$
 W_*=4l+4R+d^2/R,\quad C_*=(l+R)^2(l+A_*)+(l+2R)B_2+dB_2,
 \qquad G_*=W_*C_*+4B_2(d+R)^2 .
$$

这些量分别包住 $|W|,\|C_\theta\|,\|G_\theta\|$。在复域中使用核转置及 $\operatorname{Tr}D^2$ 的解析延拓。由 $|\det G_\theta|\le G_*^2$ 以及原点消项，柯西系数尾和在 $R=1.65,\ x_m=1.6$ 给出

$$
 |H|\le\frac{G_*^2}{R^2(R-x_m)},\qquad
 |R_3|\le e^{3z_*x_m}+\frac8{\ell_-^3}e^{3b_+\sqrt{x_m}/2}.
$$

同时 $|a|\le z_*/b_-$、$|L-\theta|\le l+R$、$|\operatorname{tr}G_\theta|\le2G_*$。提取 $F$ 时另用 $R=0.04$ 的圆周，由 $[x^2]\det G_\theta=16(1-\rho)\beta F$ 得 $|F|\le G_*^2/(16R^2 b_-\inf |1-\rho|)$。两种半径均用于估计有限开段量的解析延拓，不假定任意复横场下的无限链本征值都简单。

| 轴 | 小圆 $F$ 上界 | 采用的 $M_F$ | 大圆 $H$ 上界 | 实场 $R_3$ 上界 | 六量统一 $M$ |
|---|---:|---:|---:|---:|---:|
| $\beta$ | $2.59\times10^5$ | $10^6$ | $1.50\times10^{22}$ | $1.23\times10^8$ | $2\times10^{22}$ |
| $\Delta$ | $4.13\times10^4$ | $10^5$ | $1.55\times10^{18}$ | $8.82\times10^6$ | $2\times10^{18}$ |

## 3. 从精确节点插值到连续物理参数

沿用[单轴尾和及张量误差推导](finite-t-rectangle.md#4-张量插值与导数误差)。半宽 $p_y$ 以物理轴 $y=\beta,\Delta$ 计，$j$ 表示导数阶数。令

$$
 E_{y,j}=\frac{4M_y(n_y^2/p_y)^j r_y^{-n_y}}
 {1-(1+1/n_y)^{2j}/r_y},\qquad
 B_{y,j}=2n_y(n_y^2/p_y)^j .
$$

函数值按 $E_{\Delta,0}+2n_\Delta E_{\beta,0}$ 计算。对物理轴 $y$ 求导时，将该轴的插值算子排在外层，误差界为 $E_{y,j}+B_{y,j}E_{y',0}$，$y'$ 是另一轴。$F$ 及其导数使用 $M_F$。

| 量 | 解析插值误差上界 | 向外加入的半宽 |
|---|---:|---:|
| $F$ | $5.15\times10^{-34}$ | $10^{-30}$ |
| $F_\beta$ | $3.27\times10^{-32}$ | $10^{-28}$ |
| $F_\Delta$ | $1.03\times10^{-28}$ | $10^{-25}$ |
| $F_{\beta\beta}$ | $1.33\times10^{-28}$ | $10^{-25}$ |
| 六个场量 | $1.03\times10^{-17}$ | $10^{-16}$ |

[核验程序](../../code/src/ft_tc_bridge_bounds.py)用整数定点外包验证解析域、圆周模界，再用有理数比较插值尾和与预算。[逐项记录](../../results/runs/2027-01-01-ft-tc-bridge/analytic.json)中的半宽在场多项式求值后对整个函数加入一次。判定实际符号还须把节点包围及场幂余项通过张量变换传播，并逐单元审核覆盖范围。解析误差预算本身不能给出相变阶数或保证两条线相接。

## 4. 固定耦合温度路径的高温段

沿用上文模型。另取 $0.36\le T\le0.601,\ 0.40024\le\Delta\le0.40026$。在此带上要判定的是当 $0<g\le0.54777$ 且 $a\le c_g=1/(16g^2)$ 时，是否存在使 $D_g(h)=c_g h^2+f(h)-f(0)\le0$ 的正场。若 $a>c_g$，则原点二次项为负，任意充分小的非零横场即可降低自由能，此情形无需用以下排除条件。

对于 $x\in(0,1.45]$ 采用 $q=1,\ \theta=0.3x$。由 $D_g(h)=D_{g_{\rm local}}(h)+(c_g-a)x$，在上述条件下只需在该有限场段验证 $D_{g_{\rm local}}(h)>0$。这里四阶项有严格正下界，直接检验

$$
W>0,\qquad L-\theta>0,\qquad \operatorname{tr}G_\theta>0,\qquad
K(x)=\frac{\det G_\theta(x)}{x^2}>0 .
$$

在原点取 $K(0)=4q^2(1-\rho)\beta F$，这样容许六阶项变号。带内的解析性采用[上支逐轴复域检验](finite-t-upper-analytic.md)，$n_\beta=64,\ n_\Delta=4$，椭圆参数分别取 $3.2,32768$。场量的圆周上界仍可沿用上支 $q=1.35$、$\theta=0.65x$ 的公式，因为用于估计模的表达式在这两个非负常数上均单调递增。对 $F$ 的小圆提取则必须在分母中使用实际的 $4q^2=4$。

取 $R=1.5$，$x_m=1.45$。由于行列式在原点的常数项与一次项消去，柯西尾和给 $|K|\le G_*^2/[R(R-x_m)]$。两轴上的 $|K|$ 上界分别小于 $3.08\times10^{10},2.93\times10^9$，四个场量统一取 $10^{11}$。由 $R=0.04$ 的小圆检验，两轴均可用 $M_F=10^5$。按第 3 节公式，$F$ 的解析插值误差小于 $3.47\times10^{-13}$，场量小于 $3.47\times10^{-7}$。实际分别扣除 $10^{-12},10^{-6}$。节点上取场幂至 28 次，末项包住余项，对行列式从二次项开始保存。沿逆温轴与横场平方轴自适应二分，每个单元同时覆盖整段纵场。

远场使用固定耦合 $g$。由 $|f'(h)|\le1/2$，

$$
D_g'(h)\ge 2c_g h-1/2,\qquad
16c_g^2 x_m=\frac{1.45}{16g^4}\ge\frac{1.45}{16(0.54777)^4}>1.00659 .
$$

所以 $x\ge1.45$ 时 $D_g$ 严格上升。这条尾界不能用于任意更大的 $g_{\rm local}$。当 $a=c_g$ 时，四阶严格为正且全部非零位移均被排除，故该交点是普通连续边界。沿温度路径能否穿过该边界，还须独立检验 $a-c_g$ 的符号与根数。[高温程序](../../code/src/ft_tc_bridge_hot.py)和[区间记录](../../results/runs/2027-01-01-ft-tc-bridge/hot.json)给出逐轴界、节点摘要、场段和下界。
