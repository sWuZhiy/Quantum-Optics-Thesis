# 从恒场压力到有限环的静态权重

这一页解释[光场判读](finite-t-crossing-roots-detect.md)与[能量测量](finite-t-crossing-roots-joint.md)共用的[静态程序](../../code/src/ft_tc_crossing_roots_detect_static.py)。沿用[哈密顿量与光场坐标](finite-t-crossing-roots-gauge.md)，固定 $g=0.425193,\Delta=0.04,J=-0.2$，$\hbar=k_B=1$。真实频率为 $\omega=1$，部分计算用邻近频率取压强割线。令 $k=1/(16g^2)$，$x=h^2$。

## 1. 哪个量控制有限环的质量

在恒场 $h$ 的空间转移算子上，先除以零场最大本征值 $\lambda_0(\beta)$。记新本征值为 $y_1\ge y_2\ge\cdots\ge0$。由常路径子空间上的变分原理 $y_1\ge1$。定义
$$
 D_\omega(x)=\omega kx-T\log y_1(x),\qquad
 r_N(x)=\sum_j(y_j/y_1)^N.
$$
按[正转移核与矩](finite-t-crossing-roots-pressure.md)，恒场下有限自旋环配分函数乘上光场势项恰为
$$
 e^{-N\beta\omega kx}Z_{s,N}(h)
 =\lambda_0^N\,r_N(x)e^{-N\beta D_\omega(x)} .
$$
因此热力学极限的 $D_\omega$ 仍可用于有限环，但 $r_N$ 及非静态量子修正必须控制。仅有极小点位置不足以给出概率，需要把每个场区间完整包住。

记 $p_j=\sum_i y_i^j$。由 $1\le r_N\le1+(p_1-1)^N$，在 $0\le |h|\le0.16$，用 $p_1<1.9$ 给 $N\ge96$ 的 $r_N\le1.0001$。更大尺寸 $N\ge10000$ 取 $1+10^{-26}$。在额外检查了 $p_1<1.95$ 的 $|h|\le0.20$ 区间，对 $N\ge1024$ 仍可取 $1.0001$。在 $|h|\le0.75$ 上用 $r_N\le p_1<5.5$。这些迹的非负级数来自[闭环整数迹](finite-t-crossing-fredholm.md)。邻近温度出现区间输入时，截面的外区界在温度区间中点算出。$r_N$ 所需的 $p_1$ 严格余量可用有限维热迹和 $\lambda_0$ 的对数导数传递，$|\partial_\beta \log p_1|\le 2(0.22)+|h|/2<1$。实际温度宽度小于 $10^{-50}$，下文说明压力界的传递。

## 2. 整格自由能的确定方向

取 $X=0.16^2$，用 $u=x/X\in[0,1]$ 计算，$T_j=e^{-(j+1)\beta kx}M_j$。$M_j$ 的含义、逆温度插值和八矩恒等式见[Schur 补推导](finite-t-crossing-roots-schur.md)。为验证试探曲线 $d(x)$ 是 $D_\omega$ 的下界，令
$$
 \eta=\exp\{\beta[d(x)-(\omega-1)kx]\}.
$$
精确 Schur 补 $S_\eta=I-\sum_{j\ge0}\eta^{j+1}T_j$ 正定蕴含 $D_\omega>d$，存在负方向则 $D_\omega<d$。按平方多项式分解 $p(1)=1$，
$$
 \frac{\xi^7}{1-\xi}=\sum_{i=0}^6 b_i\xi^i
              +\frac{\xi p(\xi)^2}{1-\xi},\qquad
 b_i=-\sum_{l<i}[\xi^l]p^2.
$$
用 $w_0=w_1=1,\ w_{2+i}=1+b_i$ 写
$$
 \widetilde S=I-\sum_{j=0}^8w_j\eta^{j+1}T_j,\quad
 S_\eta=\widetilde S-E,\quad E\succeq0.
$$
令 $L$ 上界 $\log\eta$ 所有多项式系数的绝对值之和。以 $z=2[\cosh(\beta\sqrt X/2)-1]$ 取 $q=e^Lz<1$。则
$$
 \operatorname{tr}E\le e=\frac{q}{1-q}
   \sum_{i=0}^6[\xi^i]p^2\ \operatorname{tr}(\eta^{i+3}T_{2+i}).
$$
程序核实 $\operatorname{tr}\widetilde S>0$，且三独立矩阵元和 $e$ 的绝对值之和小于 4。因此任一正本征值小于 4。若 $\det\widetilde S>4e$，最小本征值大于 $e$，即使减去全部余量也仍正定。若 $\det\widetilde S<0$，减去半正定矩阵后负方向保留。对 $d(0)=0$ 的试探曲线，在行列式的多项式中先消去严格为零的常数项，再对除去 $u$ 后的多项式验号，允许端点等号。

### 2.1 幂级数实现

$T_j$ 的每个矩阵元保留 $u^0,\ldots,u^{21}$ 及一个 $u^{22}$ 的区间系数，后者吸收所有更高阶。逆温插值误差按 $u^i$ 逐项加入 $\epsilon_0(X/0.026)^i$，其中 $\epsilon_0$ 用 [Schur 补推导 §2.2](finite-t-crossing-roots-schur.md) 的椭圆界。实逆温、场半径 $Y=0.7$ 处，令 $\ell=e^{\beta kY}$、$q_Y=2\ell(\cosh(\beta\sqrt Y/2)-1)$。$T_j$ 的高阶尾在 $u^{22}$ 上的系数至多 $\ell q_Y^j(X/Y)^{22}$。固定 $j\le8$，因此这里不要求 $q_Y<1$。前 $j$ 个系数严格为零，源于每条内部动态路径至少有一对翻转。

$\eta=\exp(a+bu+cu^2)$ 可用求导递推算到 21 次。更高幂至少需 11 次非恒定因子，所以 $u^{22}$ 处的尾界为 $e^{a+A}A^{11}/11!$，其中 $A=|b|+|c|$。乘法超过 21 次的项按其正负分别并到 $u^{22}$ 上下端点。对三次试探曲线再乘 $e^{t u^3}$，尾界取 $e^{|t|}|t|^8/8!$。程序对 $\eta^{j+1}$ 逐项按此规则乘。计入三次项后，重新检查 $q'=qe^{|t|}<1$ 以及 $q'/(1-q')\le 2q/(1-q)$，在三次下界中把 $4e$ 相应放宽成 $8e$。

区间多项式验号取所需方向每个系数的下界，按非负 $u$ 的平移幂系数和区间细分证明正性。所有中心、宽度和曲率的 Newton 试值只为挑选有效的多项式。证书的结论来自不等式本身。

## 3. 光场分箱时如何直接得到压力值

设置 $\omega=1$。每格不单独二分试探曲线，直接用 $R(\eta)=\det S_\eta$，$H=R_\eta(1)$。先求常数和斜率的区间值。前者用 $\det\widetilde S\pm4e$，后者用八矩及导数余量。常数项的区间值取多项式中点值加上全格多项式导数与横向偏差的乘积，再单独加入余项。

在 $|\eta-1|\le\delta_0=5\times10^{-5}$ 上令
$a=(1+\delta_0)/(1-v),\ v=(1+\delta_0)z$，$b=a/(1-v),c=b(1+v)/(1-v)$。逐项用一阶与二阶幂次数作权重可得
$$
 |R_{\eta\eta}|\le B_2=4[(1+a)c+b^2].
$$
逐项求和可用 $\eta$ 的上端点 $1+\delta_0>1$，此处无需乘其逆。矩阵迹的正性由前八阶多项式绝对值质量及尾 $2a v^9$ 复核。若
$$
 H+[-B_2,B_2]\delta_0<0,\qquad
 -R(1)/(H+[-B_2,B_2]\delta_0)\subset[-\delta_0,\delta_0],
$$
则由两端异号可知该区间存在唯一根。正迹和正的动态块说明这个根对应最大本征值。继续缩小区间三次，记最后的根为 $1+\delta$，则
$\beta D_1=\log(1+\delta)\in\delta/[1-|\delta|,1+|\delta|]$。各格包括端点。分箱积分用格宽乘上、下质量，整个方案未引入数值求积的未估误差。

## 4. 外区排除与无界尾部

外区按[实轴行列式](finite-t-crossing-fredholm.md)验证。令 $m_-=k-10^{-6}$，$F=1.5\times10^{-7}$，在 $0.16\le |h|\le0.75$ 检查
$$
 \det(I-e^{\beta(F-m_-x)}\mathcal P)>0,\qquad
 e^{2\beta(F-m_-x)}p_2(x)<2.
$$
这里 $\mathcal P$ 为零场归一化的正空间核。第二式保证至多一个本征值可超过判别线。第一式排除超过或恰好接触。因此对所有考察的 $\omega k\ge m_-$，$D_\omega>F$。$p_2$ 用非负系数在子段右端求值，指数在左端，尾部为二阶闭环迹的绝对估计。光场判读改进版再将 $[0.16,0.2]$ 分段，按各段左端点试值的约 $97\%$ 给出更高的压力下界。试值本身不当作证书。

若输入温度只在区间中点核验，$\log\lambda_0$ 与有限环热迹单站熵给出 $|\partial_T D|\le\log 2$。因此外区 $F$ 减去 $10^{-50}$ 即可。$p_1$ 的一致性还可直接在所有所需温度用 $p_1(h)=2\exp(-\beta J)\cosh[\beta\sqrt{\Delta^2+h^2}/2]/\lambda_0$ 核对。最后对 $|h|\ge0.75$，使用有限环自旋自由能对场的 Lipschitz 常数 $1/2$。相对于 $0.75$，有限环总势每站至少再增加
$$
 s(|h|-0.75),\qquad s=2m_-\cdot0.75-1/2>0.
$$
因此设 $r_N(0.75^2)\le5.5$ 后，积分到无穷远只需再计宽度 $1/(N\beta s)$。对无限链的外区界和有限环的线性增长界在同一个点接合。
