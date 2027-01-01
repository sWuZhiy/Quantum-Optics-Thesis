# 上支连续参数验证的解析域与误差

## 1. 为什么要分别控制零场和全场

沿用[平衡模型及连续虚时算子](finite-t-global-schur.md)。取 $\hbar=k_B=\omega=1$，$J=-0.2$，泡利矩阵，物质哈密顿量为

$$
H_N=J\sum_i\sigma_i^z\sigma_{i+1}^z+
\frac{\Delta}{2}\sum_i\sigma_i^z+\frac{h}{2}\sum_i\sigma_i^x,\qquad h=4g|\varphi|.
$$

令 $x=h^2$，$\beta=1/T$，$f(h)-f(0)=-a x+F x^2+a_6 x^3+\cdots$，这里 $f$ 是无限链每站自由能，$F=a_4$。要判定每个 $(T,\Delta)$ 上随 $g$ 增大的首次相变，[负四阶系数](finite-t-onset-component.md)已经足以保证一级起始。对 $F\ge0$ 还需检验非零横场是否会降低总自由能。因而三个区域都需要 $F$，仅在后者可能出现的区域需要全场检验。没有全场覆盖的单元只有在 $F<0$ 已另行验证时方可通过。

[三矩移位检验](finite-t-global-schur.md#三个矩的移位估计)取 $q=1.35$、$\theta=.65x$，$L=e^{zx}$，$z=\beta a$。定义

$$
H(x)=\frac{\det G_\theta(x)-x^2[x^2]\det G_\theta}{x^3},\qquad
R_3(x)=L^3-\operatorname{Tr}P^3 .
$$

$[x^2]$ 表示取幂级数系数。$P$ 是除以零场主本征值后的转移算子，$A$ 是常路径块，$\rho$ 为 $A$ 的次本征值。各点均从行列式中扣除实际二次项，$H(0)$ 按解析延拓计算。在实参数上

$$
\det G_\theta=(2q)^2(1-\rho)\beta F x^2+x^3H(x).
$$

因此 $F\ge0$ 时，验证 $W,L-\theta,\operatorname{tr}G_\theta,H$ 全为正可以排除正场抢先，必要时也可以改用 $R_3>0$。当 $F=0$ 时，$H(0)=(2q)^2(1-\rho)\beta a_6$。场量还包括确定远场截止所用的 $a$。

下表给出切比雪夫（Chebyshev）插值节点的参数范围、节点数及单轴伯恩斯坦椭圆（Bernstein ellipse）半径。逆温度和纵场都从小到大线性映到 $[-1,1]$。每一轴延拓时，另一轴只在实范围取值。

| 区域 | $T$ | $\Delta$ | $(n_\beta,n_\Delta)$ | $(r_\beta,r_\Delta)$ | 需控制的量 |
|---|---|---|---|---|---|
| cap | $[.247,.26]$ | $[.12,.304]$ | $(32,64)$ | $(14,3.2)$ | $F$、导数和场量至 $x=1.2$，不使用周期迹 |
| arm | $[.185,.26]$ | $[.30,.39]$ | $(64,32)$ | $(3.2,10)$ | $F$、导数和场量至 $x=1.45$，可使用周期迹 |
| core | $[.185,.247]$ | $[.12,.30]$ | $(64,64)$ | $(3.2,3.2)$ | $F$ 和导数 |

cap 的场量另向低温延伸到 $.246$。这时 $F$ 和导数使用相应实区域的内插。所有场量都对每个固定实 $x$ 单独讨论，以下常数在表中相应的场区间上一致。

## 2. 复判别式为何保持隔离

低温时可用[围绕单一常路径的圆盘估计](finite-t-rectangle.md#2-两个单变量解析域)。上支两个常路径权重相近，需要控制判别式中两项的夹角。把每条键先除以 $e^{\beta(.2+\Delta/2)}$，记

$$
\bar A=\begin{pmatrix}1&w\\w&v\end{pmatrix},
\quad v=e^{-\beta\Delta},\quad
w=e^{-\beta(.4+\Delta/2)},\quad w^2=e^{-.8\beta}v,\quad
Q=(1-v)^2+4w^2 .
$$

下面证明主根 $\bar\lambda=(1+v+\sqrt Q)/2$ 在各椭圆上解析且 $|\bar\lambda|\ge1$。由于复共轭对称，下文只需考虑上半平面。写 $b_- \le\operatorname{Re}\beta\le|\beta|\le b_+$、$|\operatorname{Im}\beta|\le b_I$、$d_-\le\operatorname{Re}\Delta\le d_+$、$|\operatorname{Im}\Delta|\le d_I$。对中心 $m$、实区间半宽 $p$ 的轴，椭圆实半轴与虚半轴分别为 $A_e=p(r+r^{-1})/2$、$B_e=p(r-r^{-1})/2$。实部端点为 $m\pm A_e$，模至多 $m+A_e$。复纵场时 cap 的实逆温上界使用 $1/.246$，包括外延段。

写 $X+iY=\beta\Delta$、$X_0=b_-d_->0$、$\psi=\operatorname{Im}[\beta(.8+\Delta)]$。有

$$
0\le\frac{Y}{X}\le R_y=
\begin{cases}
b_I/b_- & (\beta\text{ 延拓}),\\
B_e/\sqrt{m^2-A_e^2} & (\Delta\text{ 延拓}).
\end{cases}
$$

第二式由极大化 $B_e\sin u/(m+A_e\cos u)$ 得到。$\psi$ 的上界 $\psi_*$ 为 $b_I(.8+d_+)$ 或 $b_+d_I$。记 $\alpha=\arg(1-v)$，由 $Y\le\psi<\pi/2$ 得

$$
0\le\tan\alpha
=\frac{\sin Y}{e^X-\cos Y}
\le R_y\frac{X_0}{e^{X_0}-1}=:y,\qquad
\alpha\le\alpha_*:=y-y^3/3+y^5/5 .
$$

此处用了 $X/(e^X-1)$ 严格递减及 $\arctan$ 的上界，后者也可由积分 $1/(1+t^2)\le1-t^2+t^4$ 得到。

- 复逆温度时，逐组检查 $\alpha_*+\psi_*<1.56<\pi/2$。
- 复纵场时，$\psi=Y$，逐组有 $R_y<1,\ Y<1.21$。在 $[0,1.21]$ 上，$-\log\cos u$ 凸，且 $\cos(1.21)>e^{-1.21}$。用端点弦可得 $\cos Y\ge e^{-Y}>e^{-X}$，最后一步还用了 $X>0$。于是 $\operatorname{Re}[e^{iY}(1-v)]>0$，从而 $\alpha+\psi<\pi/2$。

两项 $(1-v)^2$ 与 $4w^2$ 的相位分别是 $2\alpha,-\psi$。夹角小于 $\pi$，故和落在两者之间，避开负实轴及零。主平方根的相位在 $[-\psi/2,\alpha]$。由

$$
\bar\lambda-1=\frac{2w^2}{1-v+\sqrt Q}
$$

可知 $\arg(\bar\lambda-1)$ 落在 $[-\psi-\alpha,-\psi/2]$，实部为正。因此可安全除以 $\bar\lambda$。取

$$
c_*=\cos(\alpha_*+\psi_*/2)>0,\qquad
v_*=e^{-X_0},\qquad w_*=e^{-b_-(.8+d_-)/2}.
$$

把判别式投影到角平分线，再用 $|\bar\lambda|\le1+w_*$，得到

$$
|Q|\ge c_*(|1-v|^2+4|w|^2),\qquad
|1-\rho|=\frac{|\sqrt Q|}{|\bar\lambda|}
\ge\frac{\sqrt{c_*}(1-v_*)}{1+w_*}.
$$

实轴上的主根在复域中未必仍按模最大。推导仅依赖其解析支。常路径投影为

$$
\Pi=\frac12 I+\frac1{2\sqrt Q}
\begin{pmatrix}1-v&2w\\2w&v-1\end{pmatrix}.
$$

它是秩一投影，谱范数等于希尔伯特–施密特范数。因此

$$
\|\Pi\|^2=\frac12+\frac{|1-v|^2+4|w|^2}{2|Q|}
\le \frac{1+1/c_*}{2}=:\pi_*^2.
$$

## 3. 解析响应和场量的圆周上界

由[单站双翻转公式](finite-t-rectangle.md#二次响应的解析界)，$z=\operatorname{tr}(\Pi[x]F_1)$。对固定两端，归一化键权乘积的两种取值分别为 $(1,w^2)$、$(w,wv)$、$(w^2,v^2)$。时间间隔积分上下限为 0 和 1。首个对角积分的模不超过 $1/[(.8+d_-)\operatorname{Re}\beta]$，另一个先交换两个端点再用 $|v|\le1$，满足同一界。非对角积分的模不超过 $|w|$。此复对称二阶矩阵的谱范数不超过绝对行和的最大值。配合秩一投影的迹范数等于其谱范数，可得

$$
|z|\le\pi_*\,\frac{|\beta|^2}{4}
 \left(\frac1{p_0\operatorname{Re}\beta}+|w|\right)
\le\frac{\pi_*}{4}\left[
 \frac{b_++b_I^2/b_-}{p_0}
 +\frac{16e^{-2}}{p_0^2}+b_I^2w_*
\right]=:z_*,\qquad p_0=.8+d_- .
$$

这里 $t^2 e^{-tp_0/2}$ 在 $t=4/p_0$ 取得最大值。故 $|a|\le z_*/b_-$。零场特征值只需在常路径块上隔离，$F_n$ 是有限矩阵指数之迹乘解析因子。由[行列式消项恒等式](finite-t-global-schur.md#5-行列式在原点的消项)的解析延拓，$H$ 对 $x$ 的原点奇性可去，$F$ 可由二次系数除以 $(2q)^2(1-\rho)\beta$ 定义。复域中的转置不取共轭，动路径块使用 $\operatorname{Tr}D^2$ 作为实轴范数平方的解析延拓。

在 $|x|=R$ 上沿用[动路径积分估计](finite-t-rectangle.md#3-圆周估计与统一上界)。各归一化逐时键权的模均至多 1，$|\bar\lambda|\ge1$，$A$ 的谱范数由最大绝对行和控制。设

$$
u=\cosh(b_+\sqrt R/2)-1,\quad
B_2=4u,\quad d=2u,\quad l=e^{z_*R},\quad t=.65R .
$$

由 $\|M_j\|\le B_2d^{j-1}$ 及 $|\operatorname{Tr}D^2|\le d^2$ 直接代入三矩公式得

$$
\begin{aligned}
|W|&\le 2ql+q^2R+d^2/R=:W_*,\\
\|C_\theta\|&\le (l+t)^2(l+1+w_*)+(l+2t)B_2+dB_2=:C_*,\\
\|G_\theta\|&\le W_*C_*+2qB_2(d+t)^2=:G_*.
\end{aligned}
$$

因此 $|\operatorname{tr}G_\theta|\le2G_*$、$|L-\theta|\le l+t$、$|\det G_\theta|\le G_*^2$。用柯西系数估计，在 $0\le x\le x_m<R$ 上

$$
|H(x)|\le\frac{G_*^2}{R^2(R-x_m)},\qquad
|R_3(x)|\le e^{3z_* x_m}+8e^{3b_+\sqrt{x_m}/2}.
$$

四阶系数另取 $R=.04$，此时 $|F|\le G_*^2/[(2q)^2 R^2 b_- \inf|1-\rho|]$。各椭圆上使用的保守上界如下，$M$ 覆盖全部适用场量，$M_F$ 覆盖 $F$。

| 区域 | 大圆 $(x_m,R)$ | $(M_\beta,M_\Delta)$ | 两轴 $M_F$ |
|---|---|---|---|
| cap | $(1.2,1.25)$ | $(10^{15},10^{17})$ | $10^6$ |
| arm | $(1.45,1.5)$ | $(10^{20},10^{20})$ | $10^7$ |
| core | — | — | $10^7$ |

## 4. 从节点插值到连续参数及外延

对各轴采用[切比雪夫根插值和导数尾界](finite-t-rectangle.md#4-张量插值与导数误差)。写 $p$ 为物理轴的半宽，$n$ 为节点数。对零至二阶物理导数，单轴误差与插值导数算子范数上界为

$$
E_j(M,n,r,p)=\frac{4M(n^2/p)^j r^{-n}}{1-(1+1/n)^{2j}/r},
\qquad B_j(n,p)=2n(n^2/p)^j .
$$

函数值总误差用 $E_{\Delta,0}+2n_\Delta E_{\beta,0}$。对轴 $y$ 求导且另一轴记为 $y'$ 时，使用 $E_{y,j}+B_{y,j} E_{y',0}$。这里导数均限于节点物理区间。

对 cap 的场量延伸到 $T=.246$，逆温度标准化坐标

$$
s=\frac{2\beta-\beta_{\min}-\beta_{\max}}{\beta_{\max}-\beta_{\min}}
\le\frac{143}{123}<\frac{1.8+1/1.8}{2}.
$$

在 $1\le s\le143/123$，有 $|T_k(s)|\le(s+\sqrt{s^2-1})^k\le1.8^k$。插值折回的低频项满足同一界。于是逆温度单轴值误差使用 $E_0(M_\beta,n_\beta,r_\beta/1.8,p_\beta)$，纵场轴仍用原半径，其解析上界已覆盖外延后的实逆温度。先界 $(1-I_\Delta)f$，再界 $I_\Delta(1-I_\beta)f$，无需把纵场误差乘上逆温度外插放大因子。

三块的 $F,F_\beta,F_\Delta,F_{\Delta\Delta}$ 可分别统一加上半宽 $10^{-20},10^{-16},10^{-16},10^{-13}$ 的误差区间。场量的误差半宽 cap 内域取 $10^{-12}$，外延取 $10^{-10}$，arm 取 $10^{-9}$。这些预算只控制参数插值误差。节点值、场幂截断、两轴系数变换和实区间求值另行向外包围。若求值时将小系数并入误差，应按同一场幂汇总其绝对值，外延段还需乘相应的 $1.8^k$，其中 $k$ 为逆温度模序号。

## 5. 复核入口

[复算程序](../../code/src/ft_tc_upper_bounds.py)以整数定点外包核对上述角度、谱隙、投影、场量、四阶系数和误差预算。余弦下界使用至十次的交错泰勒和，角度均小于 $1.5$，首个省略项为正，其后各项绝对值递减。插值尾和使用精确有理数。各组中间上界和下界保存在[运行记录](../../results/runs/2027-01-01-ft-tc-upper/analytic.json)。这些不等式验证解析性与误差，实际起始类型还需逐单元检验符号与横场覆盖。
