# 一次能量读出需要多少自旋

以[第二套联合测量任务](finite-t-crossing-roots-joint.md)为准。$J=-0.2,\Delta=0.04,g=0.425193,\omega=\hbar=k_B=1$。每个温度独立测一次完整总能量，另取一个平衡副本测一次 $q=(a+a^\dagger)/\sqrt2$。报告两侧热减冷能量差，扣除已知正常态热背景，再除以潜热进行相对误差考核。两处能量与光场必须同时通过。假定准确温控、无测量噪声，允许失败率至多 $5\%$。

[区间证书](../../results/runs/2027-01-02-ft-tc-crossing/roots/detect/mixture.json)与[计算程序](../../code/src/ft_tc_crossing_roots_detect_mixture.py)给出的最小整数尺寸夹逼是
$$
 \boxed{5\,480\,000\,000\,001\le N_{\min}\le 6\,400\,000\,000\,000 .}
$$
下端利用出口能量差的成功率上界。另一端及其以上所有整数用两处各自的成功下界。上下之间没有使用真实成功率单调的假设。这是指定采样协议的理论尺度。若基于多次测量、增加不同的控制变量或改变测量目标，尺寸会变，见[多次读出组合](finite-t-crossing-roots-fourier.md)。

## 1. 为何特征函数的相位还有信息

[未翻转自旋段方法](finite-t-crossing-roots-fourier.md)先用特征函数的模得到直接概率界，但对称区间的傅里叶变换含有正负交替的 $\sin(ut)/t$，全取绝对值会高估区间质量。这里保留每条路径的低频相位，构造一族均值可任意变化、方差有共同下界的高斯分布，并控制低频差值。只有这一步使用高斯近似，全过程保留误差，因此从未要求能谱本身为连续的高斯分布。

以下只需 $N\ge n_1=4.10\times10^{12}$。更小的整数已由前述特征函数界和热、冷交换对称性排除。取出口原始温度对以及用于指数变换的两对偏移逆温，偏移大小 $s=3.9\times10^{-6}$。改变 $s$ 只影响尾界计算，两种制备的真实温度不变。保留 $|\beta-\beta_0|\le2\times10^{-5}$、$L=1024$ 和 [自旋段系数 $A,B_0,A_0$](finite-t-crossing-roots-fourier.md)。六点都按各自逆温重新检查压力与谱衰减。

## 2. 只在低频丢弃过多翻转的路径

正频和负频统一用 $|t|\le t_1=2\times10^{-5}$。本节 $m$ 是闭路径中的翻转插入数。对冷热各副本固定
$$
 (\theta_c,\lambda_c)=(0.01555,10^{-7}),\qquad
 (\theta_h,\lambda_h)=(0.0015,2.30\times10^{-9}).
$$
称 $m\le\theta N$ 为保留路径。$m$ 或许有广泛涨落，只需控制超出部分的**特征函数**贡献。由于
$|1-it/\beta|^m\le e^{m t_1^2/(2\beta^2)}$，舍弃项的模至多
$$
 e^{-N\theta(\lambda-t_1^2/(2\beta^2))}
   \frac{Z_N(\beta,g e^\lambda)}{Z_N(\beta,g)} .
$$

### 2.1 两个实压力比

沿用[三次压力验证](finite-t-crossing-roots-joint.md)的记号。令 $d\in[d^-,d^+]$ 为有序阱常量，$p$ 为正常阱下界斜率，$d_{\rm gap}$ 为中间区压力下界，$k=1/(16g^2)$。定义 $W$ 为[全场线性尾](finite-t-crossing-roots-fourier.md)的积分宽度，$n_0$ 换成 $n_1$，$R_N=1+10^{-26}$。$C_{\rm free}$ 是自由桥因子。

冷端有序，未改耦合时的静态区下界为 $L_s e^{-N\beta d^+}$，$L_s$ 在 $n_1$ 求值。增强耦合后另验全场
$$
 D_{\rm shifted}\ge d_*,\qquad
 d_*\le d^+-\lambda_c\,0.01540/\beta .
$$
$d_*$ 是右侧向下取整的具体数值，证书直接代入这个值。指定比值不超过
$C_{\rm free}\,2\sqrt{N\beta/\pi}\,W e^{N\beta(d^+-d_*)}/L_s$。

热端正常。未改耦合时的静态下界为 $L_n$。增强耦合后 $\delta k=k(1-e^{-2\lambda_h})$。在正常区重新取 $p'=0.94p-\delta k>0$。有序区、两处中间区及外区的压力仍分别至少为
$d^--\delta k(x_0+w),\ d_{\rm gap}-\delta k\,0.16^2,\ F-10^{-50}$，其中外区仍有 $F=1.5\times10^{-7}$，因 $k e^{-2\lambda_h}\ge k-10^{-6}$。取这三个严格正数的最小值 $d_1$。比值不超过
$$
 C_{\rm free}
 \left[R_N/\sqrt{p'}+
         2\sqrt{N\beta/\pi}\,W e^{-N\beta d_1}\right]/L_n .
$$
两边分子相较分母的 Jacobian 因子 $e^{-\lambda}$ 已用 1 代替。每个 $\sqrt N$ 与对应的指数衰减相乘均在 $n_1$ 处以后非增。热、冷两副本合并，舍弃项之和记作 $\delta_{\rm bad}$。从单副本上界过渡到乘积时需注意，单条路径贡献的模可以大于一。保留路径在下节将证明具有不超过一的模，完整特征函数的模也不超过一，故两项相乘的替换损失至多两边舍弃界之和。

## 3. 保留路径产生的高斯混合近似

按闭路径固定翻转站与分隔站，独立静态段剩余的中心化能量记 $Y_j$，方差为 $v_j$。把有效均值写成 $u$，即其余路径的时间平均能量加各段平均能量，再减 $m/\beta$。保留路径的有效方差为
$$
 V_{\rm path}=\sum_j v_j-m/\beta^2
 \ \ge N\,[A_0-(A+B_0)/n_1-\theta C_\beta].
$$
其中 $C_\beta=(3A+B_0)/2+1/\beta^2$。翻转项带来负号，因为模 $(1+t^2/\beta^2)^{m/2}$ 相当于增加二次指数。将[每段特征函数模界](finite-t-crossing-roots-fourier.md)同样减去这项仍得到严格正的总衰减率，这就证明保留路径的贡献模至多一。两副本方差下界的每站系数相加，记作 $v$。中心制备 $v>0.05154$。

令 $\rho=0.0281$。[开段递推](finite-t-crossing-roots-fourier.md)在中心温度给出 $v_{j,0}$，而邻近逆温的方差不超过 $e^{|\beta-\beta_0|R_j} v_{j,0}$，由方差是关于常数平移的最小二阶矩。逐段使用 $R_j=2[(\ell_j+1)|J|+\ell_j\Delta/2]$ 的能量跨度上界，核实 $v_j\le\rho \ell_j$。因此用 $R_{\max}=2[(L+1)|J|+L\Delta/2]$ 有
$$
 \left|\mathbb E e^{itY_j} e^{v_j t^2/2}-1\right|
 \le |t|^3 v_j\left(\frac{R_{\max}}6+\frac{\rho L t_1}8\right)
                    e^{\rho L t_1^2/2}.
$$
这来自中心化特征函数二阶 Taylor 的误差 $|t|^3\mathbb E|Y_j|^3/6$ 及高斯的二次指数余项 $v_j^2t^4/8$。而 $\log(1-it/\beta)$ 去掉前两项后，余量至多
$|t|^3/[3\beta^3(1-t_1/\beta)]$。

对两副本同时应用 $\sum\ell_j\le N$ 和 $m\le N$，令
$$
 K=2\left[
 \rho\left(\frac{R_{\max}}6+\frac{\rho L t_1}8\right)e^{\rho L t_1^2/2}
 +\frac1{3\beta_-^3(1-t_1/\beta_-)}
 \right],\qquad \beta_-=\beta_0-2\times10^{-5}.
$$
利用 $\left|\prod(1+r_j)-1\right|\le e^{\sum|r_j|}-1$，每对保留路径的特征函数与相应高斯特征函数之差不超过
$e^{-Nv t^2/2}(e^{KN|t|^3}-1)$。以原先正路径概率混合这些高斯，得到总质量不超过一的分布，变换记作 $\Psi(t)$。取 $\gamma=v/2-K t_1>0$，对完整能量差的特征函数有
$$
 |\phi(t)-\Psi(t)|\le
 \delta_{\rm bad}+ K N |t|^3e^{-N\gamma t^2},\qquad |t|\le t_1 .
$$
这是**特征函数的误差界**，没有假设原始离散能谱具有连续密度。全程可先在有限光子数上作闭路径分解。单个截断下的舍弃界用同一截断的真实压强比，取极限时由[热迹收敛](finite-t-crossing-roots-fourier.md)恢复上述完整比值。下文每一项只用与截断无关的高斯混合质量上界、最小方差及截断压强比，不需高斯混合的逐项极限存在。

## 4. 排除过小尺寸

使用 $a=Nq_*/20$，$\sigma=1625$，$\eta=7200$，平滑高斯 $G\sim\mathcal N(0,\sigma^2)$。令 $Z$ 代表热、冷总能量之差并减去所需的中心。欲上界 $\Pr(|Z+G|\le a+\eta)$，先换成上面的高斯混合。对任意均值、方差至少为 $Nv$ 的正态分布，中心区间概率不超过均值为零、方差正好是 $Nv$ 的情形，可由对均值求导或卷积得到。故混合项至多为
$$
 \operatorname{erf}\left(\frac{a+\eta}{\sqrt{2Nv}}\right).
$$
令 $n_2=5.48\times10^{12}$，在 $[n_1,n_2]$ 上检验两端的 $(a+\eta)/\sqrt{Nv}$ 即可。平滑后傅里叶反演的其余项逐段处理。取 $V$ 为上一页两温的总衰减率，$v_0=\min(v,V)$，$t_0=0.0037$，$u=n_1 v_0 t_1^2$。

| 频带 | 绝对概率误差上界 |
| --- | --- |
| $0\le \lvert t\rvert\le t_1$ 的三次余项 | $K/[2\gamma\sqrt{\pi\gamma n_1}]$ |
| 同一频带的舍弃项 | $2t_1(n_2q_*/20+\eta)\,\delta_{\rm bad}/\pi$ |
| $t_1<\lvert t\rvert\le t_0$ | $4e^{-u/2}/(\pi u)$ |
| $\lvert t\rvert>t_0$ | $4e^{-\sigma^2 t_0^2/2}/(\pi\sigma^2 t_0^2)$ |

第一行由积分 $2KN\int_0^\infty t^2 e^{-N\gamma t^2}dt/\pi$ 得到。第二行用 $|\sin((a+\eta)t)|\le(a+\eta)|t|$，其余行对原变换和高斯混合分别用衰减或模界。以上各项加在高斯概率上，再除以 $1-e^{-\eta^2/(2\sigma^2)}$，得到未平滑的成功率上界 $0.949655$，严格低于目标。任何确定性的背景平移只改变特征函数的相位，故此排除也适用于相同半宽的其他区间。

## 5. 充分性也用同一近似

对于超出能量上界或低于能量下界的两侧，方向分别取正、负，使用 [倾斜分布](finite-t-crossing-roots-fourier.md)的 $U$。设
$$
 n=6.40\times10^{12},\quad u=n v_0 t_1^2,\quad b=\sigma t_0.
$$
$\phi$ 和 $\Psi$ 在对应倾斜后的参数处求取。平滑密度的最大误差由傅里叶积分的模控制。对 $N\ge n$ 可以使用
$$
 D=\frac1\pi\left[\frac{K}{2\gamma^2 n}
          +t_1\delta_{\rm bad}
          +\frac{2t_1e^{-u/2}}u+\frac{2t_0e^{-b^2/2}}{b^2}\right].
$$
与第 4 节相比，积分中不再含 $|\sin(w t)|/t$。这些项只为密度差收费。混合项有额外的形状信息。

记 $a=s\sqrt{n v}>0$，$\Phi,\varphi$ 分别为标准正态累积分布和密度。将任一方差更大的高斯写成方差 $n v$ 的高斯再卷积。对标准化后任意均值 $m$ 有
$$
 F(m)=\int_0^\infty e^{-a y}\varphi(y-m)\,dy
     =e^{a^2/2-am}\Phi(m-a),\qquad
 F'(m)=\varphi(m)-a F(m).
$$
$F(m)/\varphi(m)=\int_0^\infty e^{(m-a)y-y^2/2}dy$ 对 $m$ 严格递增，故 $F$ 的最大值出现在唯一正驻点 $m_*$。 具体说，$F'(0)>0$，而充分大 $m$ 有 $F'(m)<0$。程序逐个检验 $m_0=0.01,0.02,\ldots$ 上的 $F'(m_0)>0$。用最后确认的 $m_0$ 即得
$\sup F=F(m_*)\le\varphi(m_0)/a$。正态概率的计算将高斯积分分别用指数级数的 32、33 次和上下夹住。

因此
$$
 \mathbb E_s[e^{-sU}\mathbf1_{U\ge0}]
 \le \frac{e^{s\eta}}{1-e^{-(\eta/\sigma-s\sigma)^2/2}}
      \left(\frac{\varphi(m_0)}a+\frac{D}{s}\right).
$$
这里 $e^{s\eta}$ 来自将平滑事件的下端点 $-\eta$ 移到零，$D/s$ 来自对密度误差积分。将修正因子与相应的压力割线指数尾相乘，再计入入口的两侧误差及两次光场跳幅误差，联合失败率至多 $0.049380$。没有以相位未知的谱上界代替真实的成功概率，也没有把上下两端的尺寸夹逼解释成相变的临界尺寸。
