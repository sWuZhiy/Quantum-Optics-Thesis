# 在同一正常相内比较有限环和大尺寸的光场零点

固定[平衡量子链与光场归一化](finite-t-crossing-scaling-measure.md)，$J=-0.2,\ \omega=k_B=\hbar=1$，$\Delta=0.04482,\ g=0.427$。只变温度 $0.16\le T\le0.214$。在[这个单谷区](finite-t-crossing-monotone.md)没有正常态与非零位移态的共存。下面比较同一正交量 $q=(a+a^\dagger)/\sqrt2$ 的 Binder 累积量（Binder cumulant）
$$
 U_N=1-\frac{\langle q^4\rangle}{3\langle q^2\rangle^2},
 \qquad \mathcal U(T)=\lim_{N\to\infty}N U_N(T).
$$
在这一段上 $U_N$ 一致趋零。为了问它从哪一侧趋零，必须考察首项 $\mathcal U$。

## 1. 控制整个温区的非零频率贡献

沿用[大尺寸展开](finite-t-crossing-scaling-asymptotic.md)式 (3) 至式 (5)。记 $b=8g^2$，$\sigma=1-b\chi_0>0$，$\nu=2\pi T$，$V_0=T/\sigma$，$V$ 为极限等时方差。首项为
$$
 \mathcal U=-8b^2\frac{V_0^4}{V^2} L_4[1+\zeta],\qquad
 \zeta(u)=2\sum_{k\ge1}r_k\cos(2\pi k u),\quad
 r_k=\frac{\sigma}{1+k^2\nu^2-b\chi_k}.
$$
因此需要追踪四阶投影的**相反符号**。只代入自旋自由能的 $L_4[1]=-\beta a_4$ 会丢失瞬时读数中的非零虚时间频率。

零横场单翻能差的绝对值不超过 $E=4|J|+\Delta$。每项谱权均非负，频率为 $k$ 的贡献与零频贡献之比不超过 $E^2/(E^2+k^2\nu^2)$。由 $b\chi_0<1$ 可得
$$
 r_1\le\frac{\sigma}{\nu^2}\frac{\nu^2+E^2}{1+\nu^2+E^2},\qquad
 r_k\le\frac{\sigma}{k^2\nu^2}.
$$
定义 $\epsilon$ 和 $\eta^2$ 分别为 $\|\zeta\|_\infty$ 与 $\int_0^1\zeta^2$ 的上界。把 $k=1$ 单列，$k=2$ 直接取值，其余四次幂倒数用从 2 起的积分，可用
$$
 \epsilon=\frac{4\sigma}{\nu^2},\qquad
 \eta^2=2\frac{\sigma^2}{\nu^4}
 \left[\left(\frac{\nu^2+E^2}{1+\nu^2+E^2}\right)^2+
 \frac1{16}+\frac1{24}\right].
$$
对式 (5) 中的四翻权重 $F[1]$ 和条件二翻权重 $m_l[1]$，记 $M=\max_l m_l[1]$，$C_\rho=\pi_-\pi_+/(1-\rho)$。共同平移虚时间消掉一次项。两个 $\zeta$ 因子的乘积在平移平均下由 Cauchy–Schwarz 界成 $\eta^2$，多出的因子各用 $\epsilon$。二翻权重变化至多 $M\eta^2$，条件差的变化至多 $2M\eta^2$。逐项估计平方差给出
$$
\begin{aligned}
16|L_4[1+\zeta]-L_4[1]|
&\le F[1]\eta^2(6+4\epsilon+\epsilon^2)\\
&\quad+(4C_\rho+3/2)M^2(2\eta^2+\eta^4).
\end{aligned}
$$
对每个温度小区间，在中点计算 $-\beta a_4$，用全区间上的 $\partial_T(-\beta a_4)=\beta^2(a_4+\beta\partial_\beta a_4)$ 控制偏移，再减去上式右边的十六分之一。这个下界一旦为正，两种投影都为正。

[温区记录](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/window.json)保留全部端点。$[0.16,0.2138]$ 从 538 格细分到 548 格，最小下界大于 $0.000172$。在 $[0.2138,0.214]$，改用同一推导第 4.1 节的导数界，20 个闭区间上两个斜率均严格为负。结合[精细求积](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/asymptotic.json)，整段内各有且仅有一个零点
$$
 T_{\rm B}\in[0.213899168,0.213899183],\qquad
 T_{a_4}\in[0.2138993080,0.2138993081].
$$
物理读出的 $\mathcal U$ 在 $T_{\rm B}$ 以下为负，以上为正。上述两温度对应四阶响应过零，二次稳定性仍严格为正。

## 2. 有限环上的变号会偏移多少

用[量子光场边缘测度的上下界](finite-t-crossing-scaling-measure.md)直接计算[十二个固定尺寸与温度](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/snapshots/)。下表各列分别向外舍入。第二列用有限环的二、四阶矩，第三列用无限链的四阶投影。

| $T$ | $U_{750}$ | $\mathcal U$ |
| --- | --- | --- |
| 0.175 | $[-0.2290,-0.0497]$ | $[-239.902,-239.594]$ |
| 0.18 | $[-0.0100,0.1179]$ | $[-361.568,-361.352]$ |
| 0.19 | $[0.1990,0.2772]$ | $[-910.485,-910.390]$ |
| 0.20 | $[0.2620,0.3218]$ | $[-2545.977,-2545.941]$ |

在 $T=0.19,0.20$ 同一观测量的有限环符号均与足够大尺寸时相反。有限环的热矩在正温连续，故 $N=750$ 至少有一个变号点在 $(0.175,0.19)$。再把积分分辨率提高到 800，[三个温点的复核](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/refine.json)给出
$
 U_{750}(0.176)<-0.01198,\qquad U_{750}(0.1805)>0.00846 .
$
因此至少有一个零点在 $(0.176,0.1805)$，比极限首项的零点低 $0.033399$ 以上。$T=0.18$ 的两份区间都跨零，无法判定该点的符号。

固定 $T=0.16$ 时 $U_{180}>0,\ U_{290}<0$，中间两个采样尺寸的界不能定号。不能据此定位首次变号的整数尺寸。

在充分大的环上，$N U_N=\mathcal U+O(N^{-1})$ 一致成立。远离 $T_{\rm B}$ 的任意闭子区间上，$|\mathcal U|$ 有正下界。零点附近由导数严格分离和前因子非零，$|\mathcal U|\ge c|T-T_{\rm B}|$，其中 $c>0$。故充分大时区间内至少存在一个零点，且所有零点都离 $T_{\rm B}$ 至多 $O(1/N)$。这个论证没有控制有限环导数，不能说明有限环零点唯一，也没有提供进入渐近区的具体环长。
