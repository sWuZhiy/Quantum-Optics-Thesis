# 对周期横场作相似变换得到的全量子腔积分界

本页给出[共用程序](../../code/src/ft_tc_crossing_roots_gauge.py)的证明。适用无光子数截断的单模平衡系统、自旋环 $N\ge n\ge3$，$\hbar=k_B=1$，频率 $\omega>0$，$\beta=1/T>0$，$J=-0.2$，$g>0,\Delta\ge0$。推导中保留铁磁 $J$ 的记号，程序代入 $-0.2$。两个应用分别处理有界的[重入温窗读出](finite-t-crossing-roots-detect.md)和[光场高阶矩](finite-t-crossing-scaling-measure.md)。总质量的余量只直接控制有界读数。

$$
 H_N=\omega a^\dagger a+J\sum_i Z_iZ_{i+1}
     +\frac{\Delta}2\sum_i Z_i+\frac{g}{\sqrt N}(a+a^\dagger)\sum_i X_i,\quad
 B=\tfrac12\sum_i X_i,\quad q=(a+a^\dagger)/\sqrt2.
$$

## 1. 恒场积分与量子读数

沿用[质心分解](finite-t-scaleup-bound-modes.md#1什么量被夹住)。$Z_s[h+y]$ 为去掉振子后，自旋受横场 $(h+y(t))B$ 的时间有序热迹，$0\le t\le\beta$。光场路径写成 $q(t)=c+z(t)$，$c$ 为虚时平均，$z$ 零均值。记
$$
 d=\sqrt{8/N}\,g,\quad h=dc,\quad y=dz,\quad
 f_N(c)=e^{-\beta\omega c^2/2} Z_s[dc].
$$
对真实光场位置的非负测试函数 $b(q)$，去掉相同的已知配分函数前因子后，未归一化质量为
$$
 I[b]=\int_{\mathbb R}dc\,e^{-\beta\omega c^2/2}\,
 \mathbb E_{\rm osc}\{Z_s[h+y]\,b(c+z(0))\}.
$$
这里 $\mathbb E_{\rm osc}$ 在零均值周期路径上取高斯概率，作用量为
$\int_0^\beta(\dot z^2/\omega+\omega z^2)\,dt/2$。若将 $\omega z^2$ 项去掉，记相应的概率为 $\mathbb E_0$，即扩散系数 $\omega$ 的自由布朗桥减去时间平均。特别地
$$
 \mathcal Z_N=\frac{1}{1-e^{-\beta\omega}}\sqrt{\frac{\beta\omega}{2\pi}}\,I[1].
$$
玻色因子可令 $g=0$ 核对。此处 $f_N$ 是有限环正权重，后续替换为热力学极限主根时另计其余本征值。

记 $\gamma_V$ 为均值零、方差 $V$ 的正态分布。取 $\nu_j=2\pi j/\beta$，非零模按正负频率配对。下界对每一条路径成立。改到 $X$ 本征基，若需要可先绕 $X$ 轴将 $\Delta$ 项反号，使非对角元非正。Trotter 极限中路径权重非负，恒场 $h$ 对应的路径概率平移不变，且附加横场只引入对角因子。对这个因子用 Jensen 不等式，$\overline y=0$ 给出 $Z_s[h+y]\ge Z_s[h]$。于是
$$
 I[b]\ge\int f_N(c)\,(\gamma_{V_-}*b)(c)\,dc,\qquad
 V_-=\frac{\coth(\beta\omega/2)}{2}-\frac1{\beta\omega}.
$$

## 2. 部分消去时变场

对任意实周期可微函数 $Y(t)$，令 $r=y-\dot Y$。用 $e^{Y(t)B}$ 左乘虚时演化方程的解，并在初始端除以同一变换。$Y(\beta)=Y(0)$ 使热迹不变，新的瞬时生成哈密顿量是
$$
 e^{YB}H_s[h+r]e^{-YB}.
$$
其 Hermitian 部分为 $H_s[h+r]+V(Y)$。用 $Y_i$ 表示泡利矩阵，$Y(t)$ 无下标表示标量，则
$$
 V(Y)=\tfrac{\Delta}2(\cosh Y-1)\sum_i Z_i
 +J\sinh^2Y\sum_i(Z_iZ_{i+1}-Y_iY_{i+1}).
$$
这来自 $e^{Y X_i/2}Z_i e^{-Y X_i/2}=Z_i\cosh Y-iY_i\sinh Y$。含一个 $i$ 的交叉项全在反 Hermitian 部分。有限维中把每个时间步再作 Lie 乘积拆分，反 Hermitian 部分的指数为酉矩阵。对每个酉因子取算子范数 1，对每段长 $\delta t$ 的 Hermitian 指数用 Schatten 指数 $\beta/\delta t$ 的乘积 Hölder 不等式。取连续极限，由 $\|V\|$ 给每个本征能量的移动上界，得到
$$
 Z_s[h+y]\le
 e^{\int_0^\beta\|V(Y(t))\|dt}\,
 \exp\{\overline{\log Z_s[h+r(t)]}\}.
 \tag{1}
$$
横线表示时间平均。允许 $Y$ 依赖整条路径，因这里逐条计算。

### 2.1 自旋范数

把 $Z_i Z_{i+1}$ 与 $-Y_{i+1}Y_{i+2}$ 配对。每对内部反对易且各自平方为单位阵，故总和范数不超过 $\sqrt2 N$。还可利用 Jordan–Wigner 变换。先旋转自旋轴，使待估计的和变为 $\sum(XX-YY)=2\sum(\sigma^+\sigma^++\sigma^-\sigma^-)$。在每个费米子宇称扇区，它是最近邻纯配对项，唯一的边界符号决定取周期或反周期动量网格。具体用 $\sigma_i^+=(\prod_{j<i}(1-2n_j))c_i^\dagger$，于是体内 $\sigma_i^+\sigma_{i+1}^+=c_i^\dagger c_{i+1}^\dagger$，跨界项多出固定的负宇称因子。由傅里叶变换，配对 $k,-k$ 后每块为
$4i\sin k\,c_k^\dagger c_{-k}^\dagger+\mathrm{h.c.}$，范数 $4\sin k$，$0<k<\pi$。零频和 $\pi$ 的配对消失。即使放松宇称约束，上界也为
$$
 4\sum_{0<k<\pi}\sin k
 \le4\left|\sum_{0<k<\pi}e^{ik}\right|
 \le\frac4{\sin(\pi/N)}.
$$
最后用步长 $2\pi/N$ 的有限等比和。令
$$
 C_n=\min\left(\sqrt2,\frac4{\pi[1-\pi^2/(6n^2)]}\right),\quad
 S(v)=\sinh(v)/v,\quad
 A=\frac{\Delta}{4}S(U/2)^2+|J| C_n S(U)^2.
$$
由 $\sin u\ge u-u^3/6$，对所有 $N\ge n$ 且 $\max_t|Y(t)|\le U$，$\|V\|\le N A Y^2$。标量 $U>0$ 是约束原函数的幅度，不限制恒场 $h$ 的取值。

### 2.2 逐频率选择变换

在非零频率上令
$$
 Y_j=\frac{\rho_j y_j}{i\nu_j},\quad
 \rho_j=\frac{\nu_j^2}{\nu_j^2+\lambda^2},\quad
 \lambda^2=\frac{16g^2 A}{\omega},\quad
 \Omega^2=\omega^2+\lambda^2.
$$
取 $Y_0=0$。因为 $r/d$ 是连续路径 $z$ 与周期绿函数的卷积，$\dot Y=y-r$ 连续。写 $w=r/d$，$w_j=(1-\rho_j)z_j$，$\overline w=0$。利用
$\overline{(c+w)^2}=c^2+\overline{w^2}$，把式 (1) 与静态振子势项合并。在保留路径上，
$$
 e^{-\beta\omega c^2/2}Z_s[h+y]\le
 e^{N A\int Y^2+\omega\int w^2/2}\ \overline{f_N(c+w(t))}.
$$
此处用了指数函数的 Jensen 不等式。以 $\beta|z_j|^2/(2\omega)$ 为单位，非零模的指数损失为
$$
 \omega^2\left[\lambda^2\rho_j^2/\nu_j^2+(1-\rho_j)^2\right].
$$
对实 $\rho_j$ 独立最小化恰好得到上面的选择。减去损失后，高斯作用量中相应系数为
$$
 D_j=\nu_j^2+\omega^2-\frac{\omega^2\lambda^2}{\nu_j^2+\lambda^2}
     =\frac{\nu_j^2(\nu_j^2+\Omega^2)}{\nu_j^2+\lambda^2}>0.
$$
因此上界可直接解除原函数幅度约束。逐对高斯积分给出总因子
$$
 C=\prod_{j>0}\frac{\nu_j^2+\omega^2}{D_j}
   =\frac{S(\beta\omega/2) S(\beta\lambda/2)}
          {S(\beta\Omega/2)}.
 \tag{2}
$$
该乘积可由周期振子的非零模行列式比得到，或对数求导后使用
$\sum_{j\in\mathbb Z}(\nu_j^2+a^2)^{-1}=\beta\coth(\beta a/2)/(2a)$
并在 $a=0$ 定常数。此级数公式可将 $(-\partial_t^2+a^2)$ 的周期绿函数
$\cosh[a(\beta/2-t)]/[2a\sinh(a\beta/2)]$ 在零点展开验证。以上级数与配对乘积收敛。

### 2.3 实际光场上界的平移方差

对每个 $t$ 在积分中平移 $c\mapsto c+w(t)$，光场读数的剩余噪声是 $z(0)-w(t)$。按系数 $D_j$ 定义的新高斯概率，噪声方差为
$$
 V(t)=\frac{\omega}{\beta}\sum_{j\ne0}
 \frac{1+(1-\rho_j)^2-2(1-\rho_j)\cos(\nu_j t)}{D_j}.
$$
分子拆成 $\rho_j^2+2(1-\rho_j)(1-\cos(\nu_j t))$。用
$\rho_j^2/D_j=\nu_j^2/[(\nu_j^2+\lambda^2)(\nu_j^2+\Omega^2)]$
及 $(1-\rho_j)/D_j=\lambda^2/[\nu_j^2(\nu_j^2+\Omega^2)]$ 部分分式，按周期绿函数求和得
$$
\begin{aligned}
 V(0)&=\frac{\Omega\coth(\beta\Omega/2)-\lambda\coth(\beta\lambda/2)}{2\omega},\\
 V(t)&=V(0)+\frac{2\omega\lambda^2}{\Omega^2}
 \left[\frac{t(\beta-t)}{2\beta}
 -\frac{\cosh(\Omega\beta/2)-\cosh(\Omega(\beta/2-t))}
        {2\Omega\sinh(\Omega\beta/2)}\right].
\end{aligned}
$$
在 $[0,\beta/2]$ 上括号非减，由 $\sinh(\theta v)\le\theta\sinh(v)$，$0\le\theta\le1$。故最大方差为 $V(\beta/2)$。程序的 `origin` 与 `variance` 分别为最小、最大值。若读出 $h=dq$，方差还需乘 $d^2$。

## 3. 被舍弃的路径

对 $\max|Y|>U$ 的路径回到原始变量，取式 (1) 的恒等变换，允许全场平移。对 $0\le b\le1$，这些路径在 $I[b]$ 中贡献至多
$$
 C_{\rm free}\,p_{\rm bad}\int f_N(c)\,dc,\quad
 C_{\rm free}=S(\beta\omega/2),\qquad
 p_{\rm bad}=\Pr_0(\max |Y|>U).
$$
这里仍按上节优化后的 $Y$ 判断舍弃事件，只在估计其质量时改用恒等变换。$\Pr_0$ 是自由桥概率。零均值周期自由桥有模方差 $\omega/(\beta\nu_j^2)$，所以
$$
 v=\operatorname{var}_0 Y=\frac{8g^2\omega}{N\beta}\sum_{j\ne0}\frac1{(\nu_j^2+\lambda^2)^2},
 \qquad
 w=\operatorname{var}_0\dot Y=\frac{8g^2\omega}{N\beta}\sum_{j\ne0}\frac{\nu_j^2}{(\nu_j^2+\lambda^2)^2}.
$$
本节 $w$ 是方差标量。平稳性给 $\operatorname{cov}(Y,\dot Y)=0$。有
$$
 p_{\rm bad}\le\left(1+\frac{\beta}{\pi}\sqrt{w/v}\right)e^{-U^2/(2v)}.
 \tag{3}
$$
证明时先检查起点绝对值超过 $U$ 的两侧正态尾，合计至多指数项。若起点在界内而连续函数曾严格越过正阈值，足够细的二分网格至少有一对相邻点向上跨越 $U$。步长 $r$ 下，写 $D_r=[Y(r)-Y(0)]/r$，一对的概率除以 $r$ 为
$$
 \int_0^\infty d\int_0^1 p_{Y(0),D_r}(U-rd\theta,d)\,d\theta\,dd .
$$
当 $r\to0$，协方差矩阵趋向 $\mathrm{diag}(v,w)$，被积函数受常数乘 $d e^{-c d^2}$ 主控。因此极限为 $\sqrt{w/v}\,e^{-U^2/(2v)}/(2\pi)$。乘总时间，再加负阈值的对称结果即得式 (3)。

程序各取前 64 个正频，剩余正半轴的和用 $\sum_{j>64}j^{-p}\le64^{1-p}/(p-1)$ 控制。固定 $n$ 的 $C_n$ 后，$w/v$ 与 $N$ 无关，$v$ 随 $N$ 增大而降低。故式 (3) 对全部 $N\ge n$ 可用同一上界。$\pi$ 的十进制夹逼可用 $\pi=16\arctan(1/5)-4\arctan(1/239)$ 的交错级数核验。实现将指数衰减至多计入 128 个自然对数单位。

综上，对于 $0\le b\le1$，
$$
 I[b]\le C\,\int f_N(c)\,\overline{(\gamma_{V(t)}*b)(c)}\,dc
   + C_{\rm free}\,p_{\rm bad}\int f_N(c)\,dc.
$$
`gauge` 的 `factor`、`free`、`bad` 依次对应 $C,C_{\rm free},p_{\rm bad}$ 的包围。取 $b=1$ 时，完整配分函数与静态积分之间只有一个尺寸一致的因子区间 $[1,C+C_{\rm free}p_{\rm bad}]$。对于高阶矩，主项的高斯积分仍可逐项处理，余项需对剩余平移的自由桥矩另作估计，不能只乘一个尾概率。
