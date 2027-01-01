# 同一批有限精度读数能否同时确认负 Binder 和否定离散跳幅

采用[有限量子环的单时刻测量](finite-t-crossing-scaling-measure.md)。$\omega=\hbar=k_B=1$，$q=(a+a^\dagger)/\sqrt 2$，$U=1-\mathbb E q^4/[3(\mathbb E q^2)^2]$。使用原始偶矩，仪器零点已校准。给定 $n$ 个独立同分布（independent and identically distributed, IID）读数，每次只保留一个 $b$ 位无符号整数

$$
 K=\left\lfloor L Y\right\rfloor,\qquad
 L=2^b-1,\qquad Y=\min(q^2/C,1).
$$

$C$ 是预先指定的正交量平方饱和值。要求仪器按此规则记录，包括全部饱和事件。它对应 $q$ 的平方，与光子计数器有不同的测量算符。频率、温度、位数、阈值、次数和统计判据均在取样前锁定。

[前面的双侧区间](finite-t-crossing-scaling-samples.md)使用模型保证的矩和尾界。这里先建立仅需有限四阶矩、非零二阶矩的**单侧负号检验**，然后和[已知独立空腔高斯下的离散模型检验](finite-t-crossing-scaling-blind.md)共享同一张直方图。以下的量子链包围只用于预估检验功效（power）。判别算法无须知道理论的矩、符号、晶格尺寸或跳幅。

## 1. 饱和读出保留哪一侧的信息

记 $Z=\min(q^2,C)$，$R(C)=\mathbb E Z^2/(\mathbb E Z)^2$。对 $C>0$，分子分母局部绝对连续，在几乎处处有

$$
 R'(C)=\frac{2\Pr(q^2>C)}{(\mathbb E Z)^3}
 \left(C\mathbb E Z-\mathbb E Z^2\right)\ge0 .
$$

这使用 $0\le Z\le C$，允许分布带原子。单调收敛给出 $R(C)\le 3(1-U)$。所以若用饱和变量验证 $R(C)>d$，即已验证 $U<1-d/3$。取 $d=3$ 检验负号，取 $3.15$ 检验 $U<-0.05$。实际整数 $K$ 的舍入仍要另计。

这个方向有统计上的必要性。只要不对远尾另加约束，无法对相反的正号建立具有统一功效的有限样本检验。给任意正号分布 $P$，用小概率 $\epsilon$ 将其替换为对称的 $\pm A$。固定 $\epsilon<1/3$ 后令 $A$ 增大，所得分布的峰度趋于 $1/\epsilon>3$，但 $n$ 次取样都没遇到污染的概率是 $(1-\epsilon)^n$。任何对全部负号分布误报正号不超过 5% 的规则，对原 $P$ 宣布正号的概率至多为 $0.05/(1-\epsilon)^n$。令 $\epsilon\to0$ 即知结论。引入已知尾界后可绕开此困难。

## 2. 单侧判别算法

设原假设为 $U\ge 1-d/3$。由上一节可得 $\mathbb E Y^2\le d(\mathbb E Y)^2$。定义

$$
 Q_x(Y)=Y^2-2xY+x^2/d=(Y-x)^2-(1-1/d)x^2,\qquad x\in[0,1].
$$

则至少有一个固定的 $x_0$ 使 $\mathbb E Q_{x_0}\le0$。若 $d\mathbb E Y\le1$，取 $x_0=d\mathbb E Y$。若 $d\mathbb E Y>1$，取 $x_0=1$ 并用 $Y^2\le Y$。判决无需知道这个 $x_0$。

把 $[0,1]$ 分成 $m=120$ 个等长小区间 $[l,r]$。在该区间取 $s=\max(r,1-l)$、$R=s^2$。$Q_x$ 的取值跨度至多为 $R$，逐次读数把 $Y$ 换成 $K/L$ 的确定误差不超过 $e=2s/L$。如果 $x_0$ 落在该段，则

$$
 \operatorname{Var}Q_{x_0}\le\mathbb E(Y-x_0)^4
 \le R\mathbb E(Y-x_0)^2\le R(1-1/d)r^2=:V_0 .
$$

用有界随机变量的单侧 Hoeffding 与 Bernstein 不等式，设

$$
 B(V,s,n,a)=\min\left\{
 R\sqrt{\frac{a}{2n}},\
 \sqrt{\frac{2Va}{n}}+\frac{2Ra}{3n}
 \right\}.
$$

两个阈值在看数据前已经确定。取较小者对应的那一个不等式即可，失败概率不超过 $e^{-a}$。记 $\widehat Q_x$ 为以 $K/L$ 计算的经验平均。当且仅当**每段**都满足

$$
 \min_{l\le x\le r}\widehat Q_x
    > B(V_0,s,n,3)+e
 \tag{1}
$$

时拒绝原假设。左端是二次式求最小值，顶点为 $d\,\overline K/L$，裁到该区间即可。在原假设下，拒绝必须使包含 $x_0$ 的那一段在 $x_0$ 处也越界，故误拒率至多 $e^{-3}<0.05$。无需对 120 段逐一给误拒概率再相加。

[代码](../../code/src/ft_tc_crossing_scaling_clip.py)中单独判决只用两个整数和。

~~~python
from ft_tc_crossing_scaling_clip import detect

result = detect(len(codes), sum(codes), sum(x*x for x in codes),
                bits=12, target="3")
~~~

返回的 `negative` 为真才可下结论。为假时未能决定符号。这里的 `margin` 只是式 (1) 最小余量的下界，不能当作 $U$ 的估计。

## 3. 在给定模型下证明充分读数

本节采用[量子密度包围](finite-t-crossing-scaling-measure.md)的半轴测度，写 $z=\tau q$。下阶梯密度、上阶梯密度分别记作 $l_z,u_z$，余项测度质量至多 $R_0$，总质量在 $[M_-,M_+]$ 内。对网格点 $x=i/m$，用 $Y=\min(z^2/(\tau^2 C),1)$ 直接积分

$$
 F_x=\mathbb E Q_x(Y)\ge
 \frac{\int Q_x l_z+\int \min(Q_x,0)(u_z-l_z)
       -(1-1/d)x^2 R_0}{M_+}.
$$

只在分子为正时使用。负区间的两个端点为 $Y=x(1\pm\sqrt{1-1/d})$，跨过 1 时要纳入或剔除对应的整段饱和质量。程序在每段按偶次幂积分，饱和格用真实边缘切开。取任意常数 $c$，令 $A=Y^2-2xY$，则

$$
 \operatorname{Var}Q_x \le
 \frac{\int (A-c)^2 u_z+(1+|c|)^2R_0}{M_-}=:V_x .
$$

计算中 $c$ 取上阶梯密度下 $A$ 的归一化均值近似。$|A|\le1$ 保证余项有效。对每个网格点用 $F_x$ 的下界扣去 $B(V_x,\max(x,1-x),n,7.80)$。至少以 $1-121e^{-7.80}>95\%$ 的概率，这些下界同时适用于未取整的经验均值。每段取两端较小值，再扣除 $1/(4dm^2)$ 和 $2e$。第一项覆盖二次式与割线间误差，第二项一次用于舍入，一次用于式 (1) 阈值。如果结果仍逐段大于 $B(V_0,s,n,3)$，就证明该样本量足够。

[饱和单项记录](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/saturation.json)给出若干固定方案。以 $\Delta=0.04482,\ g=0.427,\ T=0.16,\ N=350$ 为例，单独检验负号，$b=12,C=60$ 用 23,831 次，$b=16,C=64$ 用 19,159 次。它们是所用界的充分数，不是统计下限。

## 4. 同一张直方图上的联合判别

沿用[离散跳幅检验第 3–4 节](finite-t-crossing-scaling-blind.md)的 $a_j(c)$、$v_j$、$D(c)$、$H(c)$ 和 $k$。要同时得出两件事，原假设写成并集

$$
 H_0=\{U\ge 1-d/3\}\ \cup\
 \{q=M+G_{\rm e},\ M\perp G_{\rm e},\
    M\in\{0,\pm A\}\text{ 对某个 }A\ge0\}.
$$

后一个假设的 $G_{\rm e}$ 为已知方差的空腔高斯。两个单侧检验都拒绝才宣布联合结论。只要并集里有一项为真，同时拒绝的概率就不超过该项的误拒概率。这个保证不需要两项独立，也不授权同时在多个尺寸、频率或读出阈值中挑选结果。

### 4.1 从整数还原三个余弦均值

当 $K<L$ 时用 $q^2$ 所在格的中点 $C(K+1/2)/L$ 代入 $f_j(x)=\cos(jk\sqrt{x})$，饱和时用零。由 $|\sin y|\le |y|$ 可知 $|f_j'(x)|\le (jk)^2/2$，在零点取连续极限。若饱和次数为 $n_s$，则三个经验余弦均值的误差分别都至多

$$
 \eta=\frac{9k^2 C}{4L}+\frac{n_s}{n}.
$$

因此把[原判据的式 (2)](finite-t-crossing-scaling-blind.md)中的采样误差替换为 $\alpha=\sqrt{9.58/n}+\eta$，就得到使用直方图的有效置信下界。$\alpha>1$ 时不作判断。

写 $\widehat D_{\rm bin}(c)$ 为直方图重构的经验分数。在 $c=i/256$ 的 513 个点上计算 $\widehat D_{\rm bin}(c)-\alpha H(c)$ 的下界。$H$ 的折点 $c=-1/2$ 位于网格上。每一小段都是二次式，程序限制 $v_3\le4$，故段内二阶导绝对值至多 $2(1+4+4)=18$。网格最小值再扣 $3/256^2$ 足以包住整段最小值。此下界大于零才拒绝所有理想离散振幅。

### 4.2 证明联合功效

令 $f$ 为用 $u_z$ 在饱和格及以外的总质量加 $R_0$ 再除以 $M_-$ 所得的概率上界。令 $\rho$ 为[同一模型点](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/blind.json)已验证的 $\inf_c D(c)/H(c)$ 正下界。设

$$
 f_n=f+\sqrt{2f\cdot 4.40/n}+\frac{2\cdot 4.40}{3n},\qquad
 \eta_n=9k^2 C/(4L)+f_n .
$$

用单侧 Bernstein 界，除概率至多 $e^{-4.40}$ 外有 $n_s/n\le f_n$。三个真实经验余弦均值全部距总体值不超过 $\sqrt{2\cdot6.25/n}$ 的失败概率至多 $6e^{-6.25}$。因此同时满足以下两式就足够

$$
 \sqrt{9.58/n}+\eta_n\le1,\qquad
 \rho-\sqrt{2\cdot6.25/n}-\sqrt{9.58/n}-2\eta_n-12/256^2>0.
$$

后一式把余弦取整及饱和误差在真实经验值和拒绝阈值上各计一次。最后一项使用 $H(c)\ge v_3/4\ge1/4$ 换算。负号检验的功效计算把第 3 节的 $7.80$ 增至 $8.50$，保持式 (1) 不变。两项同时拒绝的失败概率至多

$$
 121 e^{-8.50}+e^{-4.40}+6e^{-6.25}<0.04848.
$$

记录的每个方案都预留 $10^{-12}$ 的数值余量。对表中方案，$k\sqrt C<7$，半角缩小至 $1/4$ 以下不超过 5 次。26 次 Taylor 多项式的余项小于 $10^{-44}$，逐次倍角按每步误差放大 8 倍并加 $10^{-57}$ 足够。三个谐波由次数至多 3 的余弦多项式给出，误差低于 $10^{-36}$。整数计数先求和再归一，网格点评分只有加减乘及常数除法。式 (1) 的顶点裁剪对输入误差的放大至多为 $d$，平方根在固定精度下向外取整。即使把所有平方根的输入误差 $10^{-50}$ 按最坏的 $10^{-25}$ 输出误差处理，表中算术误差也低于所留余量。该余量没有覆盖其他标定误差。

### 4.3 一个可执行的盲判方案

[联合记录](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/joint.json)在 $\Delta=0.04482,\ g=0.427,\ T=0.16$ 给出下表。每行都是一个独立的实验选择，联合检验同时否定指定的 $U$ 原假设与理想离散模型。

| $N$ | $k$ | 位数 $b$ | $C$ | 能检出的结论 | IID 充分次数 |
|---:|---:|---:|---:|---|---:|
| 350 | 0.5 | 12 | 64 | $U<0$ | 24,714 |
| 350 | 0.5 | 16 | 64 | $U<0$ | 19,851 |
| 350 | 0.5 | 12 | 68 | $U<-0.05$ | 120,168 |
| 1000 | 0.75 | 16 | 72 | $U<0$ | 68,875 |

虽然 $N=1000$ 的负号更强，读数要求还取决于测量分布、饱和和量化对检验分数的影响。这些数字是对指定备择和所列检验的充分保证，不给出最优仪器或最小次数。[判决实现](../../code/src/ft_tc_crossing_scaling_joint.py)第一行方案的调用示例如下。

~~~python
from collections import Counter
from ft_tc_crossing_scaling_joint import classify

answer = classify(Counter(codes), bits=12, cap=64, k=".5", T=".16", target="3")
~~~

只有 `answer["joint"]` 为真才作联合声明。拒绝理想离散反演仍可与有相内宽度的一级跃迁相容。这组参数是否存在真实相界另由[全场单谷判据](finite-t-crossing-monotone.md)处理。若有未知高斯噪声、时间采样相关、探测效率漂移、未知零点等，须另建读出模型，不能照用上述功效。

## 5. 复核

在项目根目录运行。第二个程序会读取仓库内已经核验过的饱和记录和离散检验记录，重新计算相同设置的量子包围。两份记录都无随机采样。

~~~powershell
& 'D:\codex\quantum-optics-env\python.exe' -B code/src/ft_tc_crossing_scaling_clip.py --output tmp/crossing-clip.json
& 'D:\codex\quantum-optics-env\python.exe' -B code/src/ft_tc_crossing_scaling_joint.py --output tmp/crossing-joint.json
& 'D:\codex\quantum-optics-env\python.exe' -B -m unittest discover -s code/tests -p 'test_ft_tc_crossing_scaling_clip.py'
~~~
