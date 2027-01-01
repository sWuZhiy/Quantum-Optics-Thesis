# 热三临界入口两侧的跳幅、潜热和共存定位

## 1. 自由能的哪一项控制跳幅

沿用[同一哈密顿量、单位及两个入口阈值](finite-t-scale-window.md)。热平衡，$J=-0.2$，$\hbar=k_B=\omega=1$，$x=h^2=(4g|\varphi|)^2$，自旋用泡利矩阵。固定 $\Delta=0.40024$。定义
$$
D_g=x(c_g-R),\quad c_g=\frac1{16g^2},\quad
R=\alpha-Fx-vx^2-wx^3-zx^4+\cdots ,
$$
其中 $(\alpha,F,v,w,z)=(-a_2,a_4,a_6,a_8,a_{10})$ 为无限链系数。$D_g$ 是每站总自由能相对零位移的差。在有限位移的共存点，等能要求 $R=c_g$。再令 $\partial_xD_g=0$，得到 $R_x=0$。两者须在 $R$ 的全局最大点同时成立。由[全场限制](finite-t-scale-window.md)，四阶为负且正常态尚未失稳时，只有 $0<x<X=0.00012$ 能竞争。

记 $T_c$ 为实际升温入口，$T_s$ 为同一固定 $g$ 下正常态失稳的温度，后者解 $\alpha(T_s)=c_g$。在共存线上记 $x_c(T)$ 为非零解，$M(T)=R(T,x_c(T))$。由于 $R_x=0$，$M'=R_T$。因此
$$
\Phi\equiv\Delta|\varphi|=\frac{\sqrt{x_c}}{4g},\quad
\Delta s=x_cR_T,\quad Q=T_c x_cR_T,\quad
\frac{dT_c}{dg}=-\frac{1}{8g^3R_T},\quad
\frac{Q}{\Phi^2}=16g^2T_c R_T .
$$
$s$ 和 $Q$ 分别以每站熵和每站吸收潜热计。熵差来自固定 $g$ 的 $-\partial_T D_g$。$dT_c/dg$ 来自沿共存线微分 $M(T_c)=c_g$，因而 $Q(dT_c/dg)=-2T_c\Phi^2/g$。程序中的这个 Clausius–Clapeyron 关系是内部一致性检验。它与直接算 $Q$ 共享温度导数。

## 2. 先求共存点，再比较标度

### 2.1 六、七站环为何能给到十阶

[系数程序](../../code/src/ft_tc_scale_coeff.py)对量子环完整自旋空间求迹。把空间转移算子的本征值除以零场最大值，前两条记作 $p(x),q(x)$，在零场分别为 $1,\rho$，$0<\rho<1$。其余本征值由非常路径块的希尔伯特–施密特范数与交错界控制，见[周期环验证](finite-t-bridge-jump.md)。该块范数为 $O(x)$，所以第 $n$ 个谱矩的剩余贡献为 $O(x^n)$。取 $n=6,7$，到 $x^5$ 两个矩都只需前两个本征值。设 $\lambda_0$ 是未归一化的零场最大值，在第 $k$ 阶扣除已知项
$$
b_n=\frac1n[x^k]\left\{ Z_n(x)/\lambda_0^n-p_{<k}(x)^n-q_{<k}(x)^n\right\}
=p_k+\rho^{n-1}q_k .
$$
二元方程给出
$$
p_k=(b_7-\rho b_6)/(1-\rho),\qquad q_k=(b_6-b_7)/[\rho^5(1-\rho)] .
$$
从 $p'=(\log p)'p$ 递推 $a_{2k}=-T[x^k]\log p$。这一步恢复热力学极限的展开系数，剩余场次需另行控制。

计算 $25000(-H_n)$ 的整数矩阵幂。用幺正变换翻转横场符号后，对角元是 $5000\sum zz-5003\sum z$，翻转元是 $12500h$。按环的平移、反射、矩阵转置合并等价元。若端点有 $d$ 个比特不同，已经使用了 $d+2r$ 次翻转，还需至少 $d$ 次才能回到迹，故只保留 $d+r\le5$。指数幂至 264 次，$|h|=1$ 的逐项绝对行和界为 53，任一目标系数的尾项不超过 $2\cdot128\cdot53^{265}/265!<10^{-60}$。节点求值及消元用固定点向外取整。

### 2.2 连续温度、连续场的余项

[插值程序](../../code/src/ft_tc_scale_field.py)对 $\beta=8+0.37s$ 的 128 个第一类切比雪夫根取值，使用 $0.1196\le T\le0.131$。序列 $T_k(s)$ 在中点按固定点递推，每步舍入误差小于一个末位，经第二类多项式 $|U_m|\le m+1$ 传播，累积不超过 $k(k-1)/2$ 个末位。再用 $|T'_k|\le k^2$ 包住输入区间的半径。

沿用[复温度和横场的解析圆](finite-t-bridge-jump.md)。参数为 3 的 Bernstein 椭圆满足 $\mathrm{Re}\,\beta>7,\ |\beta|<9$，所以 $|h|\le0.22$ 时 $|U|=|\log(\lambda(h)/\lambda(0))|<0.6$。令 $r=0.22^2$，则 $|a_{2k}|\le0.6/(7r^k)$。对阶数 $j=0,1,2$ 的逆温导数，在节点误差之外加入插值及混叠余项
$$
\frac{4\cdot0.6}{7r^k(0.37)^j}
\sum_{n\ge128} n^{2j}3^{-n}.
$$
以首项及比值上界 $(129/128)^{2j}/3$ 求和。再用 $\partial_T=-\beta^2\partial_\beta$，$\partial_T^2=\beta^4\partial_\beta^2+2\beta^3\partial_\beta$。

$R=TU/x$。设 $P(x)$ 为显示到 $x^4$ 的部分，$E=x^5/[r^5(r-x)]$。对 $x$ 导数 $j=0,1,2$ 及所需温度导数，柯西估计给出
$$
|\partial_x^j(R-P)|\le0.6T E^{(j)},\qquad
|\partial_x^j\partial_T(R-P)|\le(0.6+\beta)E^{(j)},\qquad
|\partial_T^2(R-P)|\le 2\beta^3 E/0.6 .
$$
最后两项用到 $\partial_T(TU)=U-\beta U_\beta$ 和 $\partial_T^2(TU)=\beta^3U_{\beta\beta}$。温度圆半径为 0.6。无需假定舍去十阶以后的项可以忽略。

### 2.3 求根和交叉

[连续外包](../../results/runs/2027-01-01-ft-tc-scaling/field.json)在 32 个相邻温度段同时验证 $R_{xx}<-0.01747,\ R_T>0.001348,\ R_x(X)<0$。一级区间 $R_x(0)=-F>0$，所以小场内有唯一最大点。结合大场排除可知，指定纵场的共存点仅有一个非零位移绝对值，正负对称两解仍然存在。

[共存程序](../../code/src/ft_tc_scale_series.py)先用零场响应求 $T_s$。用 $M(T_s)-c_g$ 除以整段 $M'$ 的包围区间求 $T_s-T_c$ 的初框。再对 $M(T)-c_g=0$ 做区间牛顿收缩，每次调用内层的 $R_x=0$。唯一性由单调性另证。两处计算均用 $I\cap(m-f(m)/f'(I))$，$m$ 为区间中点。最大值由中点加一阶余项外包，避免直接相减丢失小量。

[独立同场检查](../../code/src/ft_tc_scale_witness.py)在五个样本的共存温度框两端，用同一个非零 $x$，分别取六、七站环的**完整**配分函数。按实际最小对角元选择指数平移，使用正项级数及[谱矩不等式](finite-t-bridge-jump.md#4-用周期环独立检验两个端点上的同一试探场)。不经过场展开或拟合，检查 $D_g$ 从正变负。它共享空间谱与双键余项原理，独立性限于有限场的符号检查。

## 3. 一级侧靠近两个临界入口

以 $j$ 表示一个端点，令 $o=+1$ 对应较低温、较大耦合 $g_R$，$o=-1$ 对应较高温、较小耦合 $g_L$。从一级区内取 $\delta=o(g_j-g)>0,\ \tau=o(T_c-T_j)>0$。所有导数在端点取，记
$$
A=\alpha_T,\quad A_2=\alpha_{TT},\quad B=-oF_T,\quad F_2=F_{TT},
\quad V=v,\quad V_1=v_T,\quad W=w .
$$
两端独立验证 $A,B,V>0$。$R_{xx}=-2V$ 与 $M'=A$ 非零，隐函数定理允许沿共存支逐阶求解。展开 $F=-B\tau+F_2\tau^2/2+\cdots$，代入 $R_x=0$，
$$
x=p\tau+q\tau^2+O(\tau^3),\quad
p=\frac B{2V},\qquad
q=-\frac{F_2/2+2oV_1p+3Wp^2}{2V}.
$$
将结果代回 $R$，$q$ 的三次项贡献因 $B-2Vp=0$ 抵消，
$$
M-\alpha=U_2\tau^2+U_3\tau^3+\cdots,\quad
U_2=Vp^2,\quad U_3=-F_2p/2-oV_1p^2-Wp^3 .
$$
另一方面 $c_g-c_{g_j}=o\delta/(8g_j^3)+3\delta^2/(16g_j^4)+\cdots$。与 $M-\alpha_j$ 逐次相等得到
$$
\tau=L\delta+N\delta^2+\cdots,\quad
L=\frac{1}{8g_j^3 A},\qquad
N=\frac{o}{A}\left[\frac{3}{16g_j^4}-(A_2/2+U_2)L^2\right].
$$
置 $Y=pL,\ Z=pN+qL^2$，则 $x=Y\delta+Z\delta^2+\cdots$。用 $Q=T_c x M'$ 和 $\alpha(T_s)-\alpha(T_c)=M-\alpha$ 展开为 $O_i=A_i\delta^{\nu_i}(1+b_i\delta+O(\delta^2))$。

| 量 | $\nu_i$ | $A_i$ | $b_i$ |
|---|---:|---|---|
| $\Phi$ | $1/2$ | $\sqrt Y/(4g_j)$ | $Z/(2Y)+o/g_j$ |
| $Q$ | $1$ | $T_j A Y$ | $Z/Y+oL[1/T_j+(A_2+2U_2)/A]$ |
| $T_s-T_c$ | $2$ | $U_2L^2/A$ | $2N/L+(U_3/U_2-oA_2/A)L$ |

这些振幅由零场导数给定。[已知一般幂律](../../literature/reading-list.md#标度和控制变量)不能给出这两个物理端点的具体数值。$1/2$ 描述不同耦合样本间的共存跳幅。恰取三临界耦合再改变温度时，连续长出的位移为 $|T-T_j|^{1/4}$。两条路径的自变量和测量对象不同。次阶式的适用距离须用实际共存点核对，高阶项没有全域统一的相对误差承诺。
