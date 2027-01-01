# 非高斯项如何检验有限尺寸两相权重

沿用[质心积分和物理场的定义](finite-t-scaleup-dyn.md)。下文不展开静态质心 $h$，只对非零虚时模式计算首个非高斯项，并另外用完整矩阵乘积检验。其用途是估计删项的敏感性。没有得到对所有 $N$ 的一致余项界。

## 1　把路径分成 $M$ 个时刻

令 $b=\beta/M$，$H_s(h)=J\sum_i\sigma_i^z\sigma_{i+1}^z+(\Delta/2)\sum_i\sigma_i^z+hV$，$V=\sum_i\sigma_i^x/2$，$J=-0.2$，$\hbar=k_B=1$，周期边界。给定实路径 $\sum_j\eta_j=0$，用长度 $L$ 自旋环的时间乘积定义

$$
 Z_L[\eta]=\operatorname{Tr}\prod_{j=0}^{M-1}
 e^{-bH_s(h)}e^{-b\eta_j V/\sqrt N}.
$$

这是虚时离散，保留任意高次的外场插入。迹的循环性使它等价于对称分裂。$L=N$ 时再积分质心和所有波动模式并取 $M\to\infty$，才对应完整有限系统。若 $N$ 很大，则只用 $L$ 估计每站响应和连通函数，增大 $L$ 时需要检验收敛。

记 $\delta V=V-\langle V\rangle_h$。因为 $\sum_j\eta_j=0$，乘积中线性力耦合到 $\delta V$ 给出完全相同的迹。以 $F_r(j_1,\dots,j_r)$ 表示静态 $H_s(h)$ 下按虚时排序的中心矩 $\langle \mathcal T\,\delta V_{j_1}\cdots\delta V_{j_r}\rangle$。$F_2$ 和 $F_3$ 已连通，四阶连通函数为

$$
 F_{4,c}(i,j,k,l)=F_4(i,j,k,l)
 -F_2(i,j)F_2(k,l)-F_2(i,k)F_2(j,l)-F_2(i,l)F_2(j,k).
$$

重合的时间指标也保留。指数的各阶 $1/r!$ 和对所有指标的求和，会自动给同一切片多次插入正确的重数。

## 2　展开的是非均匀场的对数热迹

令
$$
 C_r(\eta)=\frac{(-b)^r}{r!L}\sum_{j_1,\ldots,j_r}
 F_{r,c}(j_1,\ldots,j_r)\,\eta_{j_1}\cdots\eta_{j_r}.
$$
对固定有限 $L,M$，按 $1/\sqrt N$ 在零处作形式展开，
$$
 \frac NL \log\frac{Z_L[\eta]}{Z_L[0]}
 =C_2+\frac{C_3}{\sqrt N}+\frac{C_4}N+\cdots .
$$
左侧在小环检验中取 $L=N$。推广时以强度量 $F_{r,c}/L$ 近似无限链响应，没有假设总自旋数等于任意选取的短环长。

离散频率 $k=1,\ldots,M-1$。令 $F_2(s)=F_2(0,s)$，对 $M$ 个时刻作未归一的正向离散傅里叶变换（DFT），逆变换带因子 $1/M$。有
$$
 \widehat\nu_k=\frac2b\sin\frac{\pi k}{M},\quad
 G_k=\frac{8g^2\omega}{\omega^2+\widehat\nu_k^2},\quad
 \chi_k=\frac bL\sum_s F_2(s)e^{-2\pi i k s/M},\quad
 d_k=1-G_k\chi_k.
$$

$\widehat\nu_k^2$ 来自相邻切片差分平方。以 $e^{C_2}$ 重新加权裸高斯时，模的逆方差乘上 $d_k$。检查所有 $d_k>0$，得到
$$
 \ell_M=-\frac12\sum_{k=1}^{M-1}\log d_k,\qquad
 c_0=0,\qquad c_k=\frac{G_k}{b\,d_k},\qquad
 R_s=\frac1M\sum_k c_k e^{2\pi i k s/M}.
$$

求和遍历完整的实傅里叶空间，因而有 $1/2$。$R_{i-j}=\mathbb E_{\rm G}\eta_i\eta_j$，$c_k$ 是协方差矩阵的本征值，时间平均模式恰为零。将 $\ell_M$ 与连续时间的谱求和交叉核对，还可以检查归一化常数。

## 3　为什么三阶项平方与四阶项都需要

在修正后的零均值高斯分布上，$C_3$ 的平均为零，但展开 $e^{C_3/\sqrt N+C_4/N}$ 时保留 $\frac12 C_3^2/N$。于是对数权重的首个非高斯系数为
$$
 \log B_N(h)\simeq \ell(h)+\frac{A(h)}N,\qquad
 A=A_4+A_{33},\qquad
 A_4=\mathbb E_{\rm G}C_4,\quad
 A_{33}=\frac12\mathbb E_{\rm G}C_3^2.
$$
这一式用于数值近似，不能仅凭奇次项平均为零就声称有限 $N$ 的余项已受控。

采用威克收缩（Wick contraction）。对四次项固定一个时间为零，整体平移产生因子 $M$。故
$$
 A_4=\frac{Mb^4}{24L}\sum_{j,k,l}
 F_{4,c}(0,j,k,l)
 [R_jR_{k-l}+R_kR_{j-l}+R_lR_{j-k}].
$$
代码只累加 $j\le k\le l$，三个指标全异、两同、全同时分别乘 6、3、1。这里不把零时刻拿来重新排列。

对 $C_3^2$ 共六个变量。若某个三元组内有一对自收缩，余下一个自由指标的系数因时间平移而为常数，与另一组连接后含 $\sum_j R_j=0$。只有 $3!$ 个跨组三对收缩保留。设 $F(j,k)=F_3(0,j,k)$，则
$$
 H(j,k)=\sum_{a,b',c} F(b'-a,c-a)R_aR_{j-b'}R_{k-c},
 \qquad
 A_{33}=\frac{Mb^6}{12L^2}\sum_{j,k}F(j,k)H(j,k).
$$
二维离散傅里叶空间中，$\widehat H(p,q)=\widehat F(p,q)c_p c_q c_{p+q}$，下标按 $M$ 取模。$A_{33}\ge0$。零横场时，整体 $z$ 轴转动使 $V\mapsto -V$，所以 $F_3=0$。这是检验三点函数的一个独立极限。

[程序](../../code/src/ft_tc_scaleup_dyn_wick.py)保留各对称块的完整 $V$ 矩阵，避免只存跃迁概率而丢失三、四点函数的符号。在能量本征基中记 $P_j=e^{-bj(H_s-E_{\min})}$，用 $B_j=\delta V P_j\delta V$ 预计算。对 $0\le j\le k\le l<M$，四点矩分子即 $\operatorname{Tr}B_j P_{k-j}B_{l-k}P_{M-l}$，三点矩只需把第二个 $B$ 换成 $\delta V$。各块按简并度加权后除以平移过的静态配分函数。另在 $M=3$ 时直接用矩阵幂级数相乘，在两个独立高斯坐标上作四点 Gauss–Hermite 求积，对最高六次多项式精确，用于核查所有组合因子。

## 4　如何进入实际读数

把 $\ell+A/N$ 放入质心对数权重，再对固定 $h$ 的 $\beta,\omega$ 求导。相对于仅含高斯项的结果，每站内能和光子数在被积函数内分别再加
$$
 \frac{-\partial_\beta A}{N^2},\qquad
 \frac{-T\partial_\omega A}{N^2}.
$$
还要同时改变质心权重。小环中另比较 $e^{A/N}$ 与 $1+A/N$ 两种保留法。用后者时被积函数的两项增量还须除以 $1+A/N$，并逐点要求它为正。这两种处理可显示对更高阶保留方式的敏感性，二者差异并非严格误差估计。

切片收敛用 $m,2m,4m$ 三组数据组合为
$$
 \mathcal R_m[f]=[f_m-20f_{2m}+64f_{4m}]/45.
$$
若误差按 $m^{-2}$、$m^{-4}$ 展开，组合将消去这两项。以不同 $m$ 复算估计漂移，未假定对所有切片数都有单调误差。[拟合程序](../../code/src/ft_tc_scaleup_dyn_next.py)对给定质心区间输出 $A,-\partial_\beta A,-T\partial_\omega A$ 的升幂系数，另用中心差分输出关于 $\beta,g$ 的导数。

## 5　不截断高阶项的路径复核

[随机化准蒙特卡洛检验](../../code/src/ft_tc_scaleup_dyn_bridge.py)取 $L=N$。在固定 $M,h$ 下，从协方差 $R$ 的实高斯分布抽取路径。每次计算自旋矩阵乘积本身，不把其对数截断到四次。用于重要性抽样（importance sampling）的恒等式是
$$
 B_{N,M}= e^{\ell_M}\,\mathbb E_{\rm G}
 \left[\frac{Z_N[\eta]}{Z_N[0]}e^{-C_2(\eta)}\right].
$$

在标准正态实模坐标 $z_k$ 中，$C_2=\tfrac12\sum_k(d_k^{-1}-1)z_k^2$。同一频率的正弦和余弦坐标各出现一次，Nyquist 模只有一个实坐标。对每条路径同时算 $\eta$ 和 $-\eta$，抵消奇次变化。$V$ 对角基中逐时刻相乘，保留了 $M$ 个时刻的全部非交换效应。对实场，统一选择局域自旋相位能使纵场单翻和铁磁双翻在此基底中均为非正，故热迹可取正的路径表示。

采用随机扰动 Sobol 点（scrambled Sobol points）变换到独立标准正态模。$h=0$ 与 $h=h_c$ 共用同一批标准正态坐标，各自再按相应的 $R$ 变换。两种权重先各自求均值，再取对数差。用不同扰动的成对对数差估算重复间标准误（standard error）。这一数值只反映抽样变化，不包括有限时间离散、对数估计的有限样本偏差或高权重稀有路径的遗漏。

因此，这项检查直接检验有限环离散时间的条件权重，和对全质心积分作[完整量子热谱对照](../../code/src/ft_tc_scaleup_dyn_wick_bench.py)互补。未将小环的条件权重、外场窗口内的有限尺寸读数和热力学跃迁混为一谈。

## 6　绕过虚时离散的独立计算

可以从热迹直接恢复质心的概率密度 $p_N(q)$，再除去静态权重。这提供一个独立于时间切片和路径抽样的有限尺寸对照。质心是**整条虚时路径的时间平均**，分布与某一时刻的光场正交分量谱分布一般不同。

### 6.1 为何把虚源移到自旋上

恢复物理频率 $\omega=1$，令 $c=\sqrt{8/N}\,g$，则瞬时力项为 $cqV$。在 $V$ 对角基底中按自旋路径求和。固定一条路径后，振子的质心只出现在 $\beta\bar q^2/2+\beta c\bar q\,\overline V$ 中。其条件分布是均值 $-c\overline V$、方差 $1/\beta$ 的正态分布，且均值绝对值不超过 $b_*=\sqrt{2N}\,g$。这是对连续时间、无截断振子成立的精确关系。取特征函数，先做质心高斯积分，得到

$$
 \widehat p_N(k)=e^{-k^2/(2\beta)}\,
 \frac{\operatorname{Tr}\exp[-\beta H-ikcV]}
      {\operatorname{Tr}\exp[-\beta H]} .
$$

分子中的虚源来自每条路径的因子 $e^{-ikc\overline V}$。一般 $[H,V]\ne0$，不能将其拆成两个矩阵指数相乘。这里先做无截断振子的质心积分，再将右侧含自旋源的热迹投影到有限 Fock 空间。这个次序避免将有限阶振子直接当作仍可任意平移的高斯系统。

[傅里叶程序](../../code/src/ft_tc_scaleup_dyn_fourier.py)按空间对称块求复热迹。总宇称为光子数与自旋激发数之和的奇偶性。$H$ 保持总宇称而 $V$ 切换宇称，故将奇宇称基矢乘 $i$，整个矩阵变为实非对称矩阵。对每块所有本征值取指数求和，保留空间简并度。$k=0$ 时改用实对称算法。另用小系统原复矩阵的直接指数检验相位约定。

### 6.2 由离散频点恢复两个质心的权比

设 $q_c=h_c/c$。由[条件配分函数](finite-t-scaleup-dyn.md)可得
$$
 \log\frac{B_N(h_c)}{B_N(0)}
 =\log\frac{p_N(q_c)}{p_N(0)}
 +\frac{\beta q_c^2}{2}
 -\log\frac{Z_s(h_c)}{Z_s(0)}.
$$
右边使用相同 $N$ 的自旋谱，未用热力学等能替代有限谱比值。频率网格为 $k_j=2\pi j/D$。用
$$
 p_N(q)\ \simeq\
 \frac{1+2\sum_{j=1}^{K}\widehat p_N(k_j)\cos(k_jq)}{D}.
$$

对无截断振子，完整频率网格之和给出 $\sum_{r\in\mathbb Z}p_N(q+rD)$。由于条件分布是上述正态分布的混合，当 $|q|\le q_c$ 且 $D>b_*+q_c$ 时，非零平移像总密度不超过

$$
 \frac{2\sqrt{\beta/(2\pi)}\exp[-\beta(D-b_*-q_c)^2/2]}
 {1-\exp(-\beta D^2/2)}.
$$

又由条件特征函数的模不超过 $e^{-k^2/(2\beta)}$，令 $\alpha=(2\pi/D)^2/(2\beta)$，遗漏正负频率网格的绝对和不超过
$$
 \frac{2\exp[-\alpha(K+1)^2]}{D[1-\exp(-\alpha(2K+3))]}.
$$
程序取 $D=b_*+q_c+\sqrt{80/\beta}$，$K=\lceil\sqrt{80\beta}\,D/(2\pi)\rceil$。两个估计只控制理想特征函数的积分方案。投影所引入的特征函数误差尚未证明，需另行比较振子能级数，不能把这两个小量直接报作对数权比误差。
