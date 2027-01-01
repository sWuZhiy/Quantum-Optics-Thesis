# 有限系统能否在同一温窗内同时给出两个正确均值

## 1. 需检验的命题

沿用[有限量子腔](finite-t-deep-bound.md)的平衡周期链，$\omega=\hbar=k_B=1$，$J=-0.2$、$\Delta>0$。读数为 $Y=\langle a^\dagger a\rangle/N$，$Y_B=Y-n_B/N$，$n_B=(e^{1/T}-1)^{-1}$。目标是同一 $g$ 下 $t-\tau$ 和 $t+\tau$ 两个精确热均值之差。记 $\delta$ 表示热端减冷端。约束为
$$
 |\delta Y_B-P|\le0.05P,\qquad |\delta(u-e_0)-Q|\le0.05Q .
$$
$P,Q>0$ 是该共存点热力学极限的跳幅。$u=\langle H_N\rangle/N$，$e_0$ 是零横场无限链的自旋内能密度。这里已经假定两侧温度标签已知，也不要求单次判对。这一点与[两温盲辨](finite-t-strong-thermometry.md)不同。

## 2. 同一温窗内的响应限制

固定整个哈密顿量。令 $A=n/N$，$n=a^\dagger a$。热态对逆温求导给出
$$
 \partial_\beta Y=-\operatorname{Cov}(A,H_N),\qquad
 -\partial_\beta\langle H_N\rangle=\operatorname{Var}(H_N).
$$
即使 $A$ 和 $H_N$ 不对易，迹中也可把 $H_N$ 移到 Gibbs 因子旁边，协方差为实。先对热态用 Cauchy–Schwarz，再对逆温积分用一次，得
$$
 (\delta Y)^2\le
 \left(\int_{\beta_+}^{\beta_-}\operatorname{Var}(A)d\beta\right) N\delta u
 \le N j\,\sup\operatorname{Var}(A),\quad
 j=\frac{2\tau}{t^2-\tau^2}(1.05Q+2\tau C_0^+).
$$
$C_0^+$ 为温窗内的零场自旋热容密度上界。$\delta n_B>0$，所以第一个约束要求 $\delta Y\ge0.95P$。更宽的响应不等式背景见[原文对照](../../literature/reading-list.md#有限尺寸伪信号与跳幅估计)。

## 3. 不作 Fock 截断的方差估计

### 3.1 为什么可以对实函数作正权平均

换自旋坐标 $\tilde Z=\sigma^x,\tilde X=-\sigma^z$。在 $\tilde Z$ 表象，$-\Delta\sum_i\tilde X_i/2-0.2\sum_i\tilde X_i\tilde X_{i+1}$ 的非对角元非正。按这些翻转作时间有序展开，并对闭合自旋路径取迹。每条路径给振子一个实的分段常数力 $\xi(s)=g\sum_i\tilde Z_i(s)/\sqrt N$，$|\xi(s)|\le g\sqrt N$。对应的振子算符是
$$
 U_\xi=\mathcal T\exp[-\int_0^\beta (n+\xi(s)(a+a^\dagger))ds].
$$
$\operatorname{Tr} U_\xi>0$，例如用实位置表象各段严格正的平移振子热核相乘即可得到。乘上自旋翻转系数后可归一化为路径概率。**单条路径的 $U_\xi$ 未必厄米**，只把全体路径的平均解释为物理态。自旋翻转有界，有限 $\beta$ 下展开的时间单纯形有阶乘分母。实力有统一界，以下正规序生成式在源的原点附近一致有界，因此取至四阶导数可与求和交换。

### 3.2 条件光子矩

将 $U_\xi$ 写成 $e^{-\beta n}$ 乘相互作用表象的有序指数。线性生成元 $-\xi(s)(a e^{-s}+a^\dagger e^s)$ 的两两对易子为标量，故
$$
 U_\xi=c_\xi e^{-\beta n}e^{\lambda a^\dagger}e^{\nu a},\qquad
 \lambda=-\int_0^\beta e^s\xi(s)ds,\quad
 \nu=-\int_0^\beta e^{-s}\xi(s)ds .
$$
将 $e^{z a^\dagger}e^{w a}$ 放在 $U_\xi$ 右边。交换 $e^{\nu a}$ 和 $e^{z a^\dagger}$ 产生 $e^{\nu z}$。裸热态中
$\langle e^{v a^\dagger}e^{r a}\rangle_0=\exp(n_Bvr)$，由几何分布的下降阶乘矩 $\langle (a^\dagger)^k a^k\rangle_0=k!n_B^k$ 直接求和。除去无源迹后
$$
 G_\xi(z,w)=\exp(n_Bzw+z\mu_++w\mu_-),\quad
 \mu_+=(1+n_B)\nu,\qquad \mu_-=n_B\lambda.
$$
两者都是 $-\xi$ 的归一化正核积分，所以 $|\mu_\pm|\le g\sqrt N$。记 $B=Ng^2$，$u_\xi=\mu_+\mu_-$，$d=(\mu_+-\mu_-)/2$，$m=\mathbb E u_\xi$。注意 $u_\xi$ 可取负值。分别取混合一阶、二阶导数得
$$
 \langle n\rangle=n_B+m,\qquad
 \langle n(n-1)\rangle=2n_B^2+4n_Bm+\mathbb E u_\xi^2,
$$
从而 $\operatorname{Var}n=n_B(n_B+1)+(2n_B+1)m+\operatorname{Var}u_\xi$。

### 3.3 用另一个正交分量压紧

同理 $\langle p^2\rangle=1/2+n_B-2\mathbb E d^2$，$p=(a-a^\dagger)/(i\sqrt2)$。代入[动量下界](finite-t-deep-bound.md#两种扣除方式相差多少) $\langle p^2\rangle\ge T$。利用
$$
 u_\xi^2\le B(\mu_+^2+\mu_-^2)/2=B(u_\xi+2d^2)
$$
得到
$$
 \operatorname{Var}n\le
 n_B(n_B+1)+(B+1+2n_B)m-m^2+B(1/2+n_B-T).
$$
对 $m$ 完全平方取上界。令 $b_+=n_B(t+\tau)$，$C=b_+(1+b_+)+(1+2b_+)^2/4$。同一温窗内两项均值同时满足要求就必须有
$$
 (0.95P)^2\le j\left[\frac{N g^4}{4}
 +g^2(1+2b_+-t+\tau)+\frac C N\right].
$$
右端作 $N>0$ 的函数为凸函数。[整数检验](../../code/src/ft_tc_strong_discrimination.py)从 $N=1$ 和待排除区间的右端同时验失败，以排除其间全部物理尺寸。没有把通过必要条件当成达到精度。此处 $N=1$ 只是凸性计算的左端。该界只用于完整振子、选定的半窗和校正方式，不能移用到固定温度调耦合的抽样协议。

## 4. 在可直接对角化的系统中构造反例

[有限谱程序](../../code/src/ft_tc_strong_signal.py)在六个设置取 $N=6,8,10,12$，用[驻波基底](finite-t-deep-light.md)保留 24 和 30 个振子能级。对固定 $g$，分别求使 $\delta Y=P$ 或 $\delta u=Q$ 的一个对称半窗，记录另一物理量和半窗再减半的结果。此处刻意用**原始**差值模拟单指标误判。其温窗不同于第 1 节。求到一个根只用于反例，不假定该根唯一。这些温度和耦合是按区间结果舍入的实际输入，未假定有限系统本身有不连续点。

完整能量测量的总变差为 $\sum_i|p_{+,i}-p_{-,i}|/2$。同一对态约化到腔后用迹距离，再只测量光子数用对角分布的总变差，两步都不会增大距离。等先验最优错误率为 $(1-\mathrm{TV})/2$。对能量或光子数这两个经典分布，设 $F=\sum_i\sqrt{p_{+,i}p_{-,i}}$。代码用 $1-F=\sum_i(\sqrt{p_{+,i}}-\sqrt{p_{-,i}})^2/2$ 避免近一相减。逐项比较 $\min(p,q)\le\sqrt{pq}$ 及对平方根的和差使用 Cauchy–Schwarz 得
$$
 \frac{1-\sqrt{1-F^{2m}}}{2}\le p_e^{(m)}\le\frac{F^m}{2}.
$$
程序分别解出平均错误率 5% 的份数下界与上界。光子数的上界假定知道两边的完整计数分布并作最优似然判别。浮点特征值、两种截止的一致性以及小差值检查只支持所测投影模型的数值诊断，不构成无限振子误差界。尤其不能把 30 能级热谱给出的重复次数直接作装置承诺。
