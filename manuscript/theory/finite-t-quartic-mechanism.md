# 热三临界候选的上支为什么先升后降

2026-12-22 项目推导。沿用[模型和四阶路径约定](model.md)与[无限链六阶表示](finite-t-sextic-analytic.md)。这里把已有的四阶转移矩阵求和写成带符号的条件方差，检验哪部分控制上支斜率。数值、步长检查和图见[本次计算](../../results/runs/2026-12-22-ft-tc-quartic-mechanism/README.md)。

## 1. 三类翻转在自由能中的权重

考虑平衡有效模型，$\hbar=k_B=1$，能量以腔频 $\omega=1$ 为单位。沿用泡利矩阵，先取周期链再取热力学极限，$T>0$，$\beta=1/T$。

$$
H_s(h)=J\sum_i\sigma_i^z\sigma_{i+1}^z+
\frac{\Delta}{2}\sum_i\sigma_i^z+\frac h2\sum_i\sigma_i^x,\qquad h=4g\varphi .
$$

令 $f=-T\lim_{N\to\infty}N^{-1}\log Z$，$Z=\operatorname{Tr}\exp(-\beta H_s)$。与正常态相比，每格点的总自由能差为

$$
D_g(h)=\frac{\omega h^2}{16g^2}+f(T,h)-f(T,0)
=\left(\frac{\omega}{16g^2}+a_2\right)h^2+a_4h^4+a_6h^6+O(h^8).
$$

在正常态的局部阈值 $g_{\rm local}$，二次项抵消。我们关心剩下的四次项为何会两次变号。以下 $\langle\cdot\rangle$ 都是在 $h=0$ 的经典自旋分布中平均。

给定自旋 $s_i=\pm1$，翻转第 $i$ 个自旋的能差为 $x_i=-s_i[\Delta+2J(s_{i-1}+s_{i+1})]$。将依次经历的能差列成 $e_0,\ldots,e_n$，在虚时间上停留的时长为 $t_k$。定义有序积分

$$
\mathcal I(e_0,\ldots,e_n)
=\int_{t_k\ge0}\delta\!\left(\beta-\sum_{k=0}^n t_k\right)
\exp\!\left[-\sum_{k=0}^n t_k e_k\right]\prod_{k=0}^n dt_k .
$$

- 同点两翻给出 $B_i=\mathcal I(0,x_i,0)=\int_0^\beta(\beta-t)e^{-x_it}dt=(\beta x_i-1+e^{-\beta x_i})/x_i^2$，在 $x_i=0$ 时取 $\beta^2/2$。记 $\mu=\langle B_i\rangle$。
- 同点四翻给出 $I_i=\mathcal I(0,x_i,0,x_i,0)$。
- 最近邻 $j=i+1$ 各翻两次有六种顺序。取 $x=x_i,y=x_j,z=x+y+4Js_is_j$。双翻后两者的公共键恢复原能量，因此要加回 $4Js_is_j$。两次各自先翻回的路径经过零能差，另外四次经过 $z$，故
  $W_{ij}=2\mathcal I(0,x,0,y,0)+\sum_{a,b\in\{i,j\}}\mathcal I(0,x_a,z,x_b,0)$。求和按格点计数，即使 $x=y$ 也保留四项。
- 距离 $r\ge2$ 的两格点之间没有公共键。给定构型时双翻能差可加，六种时间次序恰好把两套两翻时间积分的乘积划分完，故路径总权重为 $B_i B_j$。平均后两者仍可能相关，例如 $r=2$ 时它们共用一个邻居。

写 $Z/Z_0=1+h^2 z_2+h^4 z_4+\cdots$。每次翻转带一个 $1/2$，于是

$$
z_2=\frac14\sum_i\langle B_i\rangle,\qquad
z_4=\frac1{16}\left(\sum_i\langle I_i\rangle+
\sum_{\langle ij\rangle}\langle W_{ij}\rangle+
\sum_{i<j,\ {\rm nonadj.}}\langle B_i B_j\rangle\right).
$$

取对数需减去 $z_2^2/2$。展开平方时，每个同点减 $\mu^2/2$，每个无序异点对减 $\mu^2$，共用前因子 $1/16$。再乘 $-T/N$。无限链上每个固定正距离的无序对数除以 $N$ 趋于 1，有限温转移矩阵给出下面可求和的几何衰减。因此

$$
\begin{aligned}
a_4 &= C+R,\qquad C=S+B_{\rm nn},\\
S &= \frac{T}{16}\left(\frac{\mu^2}{2}-\langle I_0\rangle\right),\\
B_{\rm nn} &= \frac{T}{16}\left(\mu^2-\langle W_{0,1}\rangle\right),\\
R &= -\frac{T}{16}\sum_{r=2}^\infty\operatorname{Cov}(B_0,B_r).
\end{aligned}
$$

$C$ 和 $R$ 划分的是四次翻转涉及的格点位置。两者都使用完整零场平衡分布。改变这个求和的截断距离只用于定位贡献，不能理解为改变了哈密顿量的相互作用范围。

## 2. 远于最近邻的贡献为何有确定的符号

令 $K_{st}=\exp[-\beta(Jst+\Delta(s+t)/4)]$，$\lambda_+$ 为最大特征值，$\lambda_-$ 为另一特征值，$v$ 为归一化正特征向量。无限链是可逆的两态马尔可夫链（Markov chain），因为相邻构型权重可写成

$$
\pi_s=v_s^2,\quad P_{st}=\frac{K_{st}v_t}{\lambda_+v_s},
\quad \pi_s P_{st}=\pi_t P_{ts},\quad \rho=\lambda_-/\lambda_+,\quad |\rho|<1 .
$$

定义 $m_l=E(B_i\mid s_{i-1}=l)$。左右反射对称保证只给定右邻时有同一个函数。若同时给定左右邻 $l,t$，中心自旋能量为 $su/2$，$u=\Delta+2J(l+t)$。因此

$$
\begin{aligned}
E(B_i\mid l,t)&=\sum_{s=\pm1}
\frac{e^{-\beta su/2}}{2\cosh(\beta u/2)}
\frac{-\beta su-1+e^{\beta su}}{u^2}\\
&=\frac{\beta}{u}\tanh(\beta u/2)\equiv q(u), \qquad q(0)=\beta^2/2,\\
m_l&=\sum_t(P^2)_{lt}\,q\!\left(\Delta+2J(l+t)\right).
\end{aligned}
$$

第二行中 $-1$ 与指数项加权求和后相消。第一步从 $l$ 走到中心，第二步再走到 $t$，所以用 $P^2$。$m_l$ 衡量相邻自旋取某方向时，本格点对小横场的两翻响应。

给定 $s_1$ 和 $s_{r-1}$，两端外侧在条件分布下独立。$r=2$ 时只需给定共享的 $s_1$。写 $\tilde m=m-\mu$，可得

$$
\operatorname{Cov}(B_0,B_r)=\sum_s\pi_s\tilde m_s(P^{r-2}\tilde m)_s
=\rho^{r-2}\pi_+\pi_-(m_+-m_-)^2 .
$$

最后一步用到两态链中均值为零的函数空间只有一维，$P$ 在该空间中只乘以 $\rho$。由此得到

$$
\boxed{ R=-\frac{T}{16}\frac{\pi_+\pi_-(m_+-m_-)^2}{1-\rho}\le0 . }
$$

当 $\Delta=0$，整体反转对称性使 $m_+=m_-$。当 $J=0$，邻居不影响本地响应。两种情形 $R$ 都消失。对这里的铁磁交换 $J=-0.2$，$0<\rho<1$，每个距离的贡献均非正。保留到 $r_{\max}\ge1$ 的诊断值为 $C+R(1-\rho^{r_{\max}-1})$。有偏置场时，少数自旋的占比、两种环境的响应差、关联衰减长度共同决定 $|R|$。

## 3. 从分解检验上支拱顶

设 $F(T,\Delta)=a_4$，上支是 $F=0$ 且 $F_T>0$ 的根。在此分支上

$$
T_{\rm upper}'=-\frac{C_\Delta}{F_T}-\frac{R_\Delta}{F_T}.
$$

两个偏导均在同一温度求取，再代入根的位置。只比较两项在根上的绝对值无法解释斜率，因为根上总有 $C=|R|$。在峰顶附近，$C$ 和 $|R|$ 均随纵场增强而降低。前者降低更快时，原温度处的 $F$ 变负，要升温才能回到零。后者降低更快时则要降温。可进一步检查

$$
\partial_\Delta\log|R|
=\partial_\Delta\log(\pi_+\pi_-)
+2\partial_\Delta\log|m_+-m_-|
-\partial_\Delta\log(1-\rho).
$$

本次峰顶处，少数自旋占比下降、关联衰减加快，两者合计压过环境响应差的增长。更大纵场处 $C_\Delta$ 也会变号，所以这个相对变化率的描述只用于峰顶附近。

若峰顶 $(T_p,\Delta_p)$ 满足 $F=F_\Delta=0$、$F_T>0$、$F_{\Delta\Delta}>0$，再求一次导数，有 $T_{\rm upper}''=-F_{\Delta\Delta}/F_T$。在光滑根附近

$$
T_{\rm upper}=T_p-\kappa(\Delta-\Delta_p)^2+O((\Delta-\Delta_p)^3),
\qquad \kappa=\frac{F_{\Delta\Delta}}{2F_T}>0.
$$

温度略低于峰顶时，两零点的纵场间距满足 $W_\Delta\sim2\sqrt{(T_p-T)/\kappa}$。它来自普通极大值的局部几何。另一个切触端点考查的是固定纵场下两个温度根合并，条件为 $F=F_T=0$，两种条件应分开。

## 4. 从局部预测到相界还需什么

当 $a_2<0$ 且 $a_4<0$，在 $g_{\rm local}$ 处充分小的非零 $h$ 已使 $D_g<0$。由连续性，稍小于该耦合时也有非零场优于正常态。结合[全局等能判据](model.md)，正常态会在局部失稳前被有限位移取代。具体共存耦合、跳跃大小和是否还有其他分支需比完整自由能。$a_4>0$ 只保证在局部阈值附近有连续起始的局部条件，远场极小仍可能提前取代正常态。

闭式分解确定了非邻格点关联的符号。上支转折、负号区间和弱一级下界的后续验证见[区间推导](finite-t-sign-enclosure.md)。负号段的起始阶数可由[一级起始定理](finite-t-onset-component.md)判断，正号侧仍须排查其他极小。这里没有证明固定 $g$ 下发生相的重入，也没有证明完整相图或全局切触端点。

## 5. 靠近峰顶时，一级侧的探针还能分辨多小的自由能差

2027-01-01。一级共存点的低耦合一侧，正常态应更低。要检验这个排序，需要非零位移的局部极小仍然存在，且它与正常态的自由能差足够大。继续降低耦合会使亚稳极小消失，因此不能任意增大探针偏移。

取 $a_4<0,\ a_6>0$，在小场保留至六阶。沿用 $h=4g\varphi$、$\omega=1$，令 $x=h^2,\ b=-a_4,\ v=a_6,\ r=a_2+1/(16g^2)$。以正常态为参照，每格点自由能差近似为

$$
D_6(x)=rx-bx^2+vx^3.
$$

对 $x>0$，求 $D_6$ 对 $x$ 的驻点等价于求它对 $h$ 的非零驻点。由 $r-2bx+3vx^2=0$ 得极小支

$$
x_+(r)=\frac{b+\sqrt{b^2-3vr}}{3v},\qquad
D_6(x_+)=x_+^2(b-2vx_+).
$$

第二式把驻点条件 $r=2bx_+-3vx_+^2$ 代回自由能。等能时 $x_+=b/(2v)$，故 $r_c=b^2/(4v)$。从共存点降低 $g$，$r$ 增大。到 $r_s=b^2/(3v)$，两个非零驻点合并，$x_s=b/(3v)$，局部极小消失。这是六阶近似下的亚稳极限（spinodal）。

沿此分支，$dD_6(x_+(r))/dr=x_+(r)>0$，因为与 $dx_+/dr$ 相乘的偏导数为零。因此在 $r_c<r<r_s$ 低耦合侧，正自由能差所能逼近的上限为

$$
\sup D_6(x_+)=x_s^2(b-2vx_s)=\frac{|a_4|^3}{27a_6^2}.
$$

若要求信号至少是诊断尺度的 $R$ 倍，而尺度不低于 $\epsilon_D$，在六阶模型中须先有 $|a_4|^3/(27a_6^2)>R\epsilon_D$。即使满足，实际的外推差或极小值定位误差也可能使探针无法分辨。沿固定 $\Delta=\Delta_p$ 逼近上支峰顶且 $F_T\ne0$ 时，$|a_4|$ 正比于 $T_p-T$ 到首阶，所以可用信号按温差的三次方缩小。

此推导只用于安排探针和精度预算。它忽略 $O(h^8)$，不约束远场极小，也不给完整自由能的严格上界。与全场探针的对照见[两温度运行记录](../../results/runs/2027-01-01-ft-tc-width/README.md)。

## 6. 一级区间收窄时，腔位移跳幅如何变化

2027-01-01。考虑第 3 节的普通峰顶，记 $\tau=T_p-T$，$q=\Delta-\Delta_p$，并限制在 $\tau>0$、$q=O(\sqrt{\tau})$ 的区域。下标 $p$ 表示在局部峰顶处求值。由于 $F_p=(F_\Delta)_p=0$，且 $F=a_4$，

$$
a_4=-(F_T)_p\,\tau+\tfrac12(F_{\Delta\Delta})_p q^2
    +O(\tau^2+\tau |q|+|q|^3)
   =-(F_T)_p(\tau-\kappa q^2)+O(\tau^{3/2}).
$$

设 $a_{6,p}>0$，并假设控制共存的是趋于零的小场极小。令 $x=h^2$，则 $D/x=r+a_4x+a_6x^2+O(x^3)$。有限位移处共存要求 $D=D_x=0$，因此 $(D/x)_x=0$，即

$$
a_4+2a_6 x+O(x^2)=0,\qquad
x=-\frac{a_4}{2a_6}+O(a_4^2).
$$

利用 $\varphi=h/(4g)$，取 $g_p=1/(4\sqrt{-a_{2,p}})$。在这条分支上 $r=O(a_4^2)$，而 $a_2,a_6$ 对 $q$ 的光滑变化允许 $g_c-g_p$ 与 $a_6-a_{6,p}$ 为 $O(\sqrt{\tau})$。因此从正常态到超辐射态的位移跳幅 $j=|\varphi_*|$ 满足

$$
j^2=\frac{(F_T)_p}{32g_p^2a_{6,p}}\left(\tau-\kappa q^2\right)
+O(\tau^{3/2}).
$$

这给出两个可分别检验的预期。固定在峰顶纵场 $q=0$ 时，$j$ 按 $\sqrt{\tau}$ 减小。固定温度时，$j^2$ 的首项是一条向下的抛物线，左右零点间距是第 3 节的 $W_0$。接近边缘时首项自身很小，余项的相对影响可能很大，不能用抛物线替代实际判阶。

为区分峰顶展开和六阶截断，另在每个实测截面单独代入其 $a_2,a_4,a_6$，令 $g_6=1/[4\sqrt{a_4^2/(4a_6)-a_2}]$，比较 $j_6=\sqrt{-a_4/(2a_6)}/(4g_6)$ 和全场跳幅。两项比较都只对已经通过全场一级检验的样本执行，见[四温度分析](../../results/runs/2027-01-01-ft-tc-series/README.md)。横向位移与纵场宽度的量纲和含义不同。若出现远处极小提前胜出，上述小场展开不能预言真实跳幅。
