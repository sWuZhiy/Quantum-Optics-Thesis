# 固定温窗下联合读出所需的最小整数尺寸

## 1. 要排除哪些小尺寸

沿用[有限量子环的定义和输入](finite-t-crossing-scaling-quantum.md)。哈密顿量为
$$
 H_N=\omega a^\dagger a-0.2\sum_i Z_i Z_{i+1}
       +\frac{\Delta}{2}\sum_i Z_i
       +\frac{g}{\sqrt N}(a+a^\dagger)\sum_i X_i .
$$
取周期边界、泡利矩阵、$\hbar=k_B=1$，物理读数取 $\omega=1$。固定每个协议的 $\Delta,g$ 及冷热端温度。记 $Y_N=\langle a^\dagger a\rangle/N$、$U_N=\langle H_N\rangle/N$，$u_0=-\partial_\beta\log\lambda_0$ 是同温无限自旋链零横场背景，$\lambda_0$ 是未平移能量基准时的零场空间转移主根。用 $\delta$ 表示热端减冷端，$\sigma=\operatorname{sign}Q$ 表示入口或出口。问题是求使
$$
 \mathcal Y_N=\frac{\sigma\delta Y_N}{P},\qquad
 \mathcal U_N=\frac{\delta(U_N-u_0)}{|Q|}
$$
同时落入 $[0.95,1.05]$ 的最小正整数 $N_{\min}$。目标 $P,|Q|$ 取该协议在无限链指定过渡点的光子密度与内能每站跳幅。这里固定两温平衡均值的直接读法，允许改换温窗、扣除其他背景或用模型拟合时，所需尺寸须另算。

[区间程序](../../code/src/ft_tc_crossing_scaling_necessary.py)和[数据](../../results/runs/2027-01-02-ft-tc-crossing/scaling/necessary.json)将 13 组 $N_{\min}$ 都夹在 first_possible 和 all_from 之间，包含两个端点。所有更小的整数至少一项未达标，所有更大的整数均达标。夹区内仍留有未判定整数。结论不需要假设任一读数对尺寸单调。

令 $s=s_0$ 为各协议的设计距离，$n=N(120)$ 为[前表](finite-t-crossing-scaling-quantum.md)中已知未达标带的左端点。令
$$
 N_a=2\cdot10^{16}\max\{1,(10^{-10}/s)^2\},\qquad
 N_b=27000/s^3 .
$$
它们都是整数。下面四段覆盖从单站环到 $n$ 的所有整数。表中的上界取 13 组计算的最坏值向上取整。

| 尺寸 | 比较量 | 统一上界 |
|---|---|---:|
| $1\le N\le N_a$ | $\lvert\mathcal Y_N\rvert$ | 0.7410 |
| $N_a\le N\le N_b$ | $\lvert\mathcal Y_N\rvert$ | 0.3739 |
| $N_b\le N\le n/5$ | $\mathcal Y_N$ | 0.7788 |
| $n/5\le N\le n$ | $\mathcal U_N$ | 0.9456 |

结合原未达标带和[全体更大整数的充分界](finite-t-crossing-scaling-quantum.md)，即可夹住最早同时达标的尺寸。在最接近相消的 $s=10^{-12}$ 上，四条路径的相对夹区宽度均小于 $7.7\times10^{-6}$。这些离散点能检验二次、三次相消的尺寸代价。对连续 $s\downarrow0$ 如何给出最早与持续达标的渐近尺寸，见[联合极限](finite-t-crossing-scaling-limit.md)。

## 2. 小环用精确量子热迹的协方差

设 $\hat n=a^\dagger a$。由于 $\beta$ 导数只插入与 Gibbs 态对易的 $H_N$，
$$
 |\partial_\beta Y_N|
 =\tfrac1N|\operatorname{cov}(\hat n,H_N)|
 \le\tfrac1N\sqrt{\langle\hat n^2\rangle}\sqrt{\operatorname{var} H_N}.
$$
下文 $\beta$ 遍历两个温点之间的全部逆温。光子数不设截断。哈密顿量由振子加一个有界项和一个相对界可任意小的线性项构成，其本征矢在 $\hat n$ 的定义域内。记耦合项为 $V$，对归一本征矢有
$$
 \|V\psi\|\le 2g\sqrt{N(\|\hat n\psi\|+1)}
 \le \tfrac12(\|\hat n\psi\|+1)+2g^2N.
$$
结合其余自旋项的范数界 $0.23N$ 和 $g<0.43$，得 $\|\hat n\psi\|\le 2|E|+2.25N$。按能量分布取均方根得到
$$
 \sqrt{\langle\hat n^2\rangle}\le 2\sqrt{\langle H_N^2\rangle}+2.25N .
$$
振子二次型估计还给出 $H_N\ge \hat n/2-0.6 N$，从而热矩有限。

**最小尺寸的粗界。** 在光子真空和 $Z$ 自旋基底中作指数的 Jensen 下界，得 $Z_N\ge\lambda_0^N>1$。自旋零场次根非负。由能级比较，在 $4.6<\beta<4.7$ 上，
$$
 \Pr(H_N>v)\le e^{-v}Z_N(\beta-1)/Z_N(\beta)
 \le e^{-v}\frac{2^N e^{0.6(\beta-1)N}}{1-e^{-(\beta-1)/2}}
 \le e^{3.5N-v}.
$$
正尾从 $3.5N$ 积分，负尾直接用 $-0.6N$，得到 $\sqrt{\langle H_N^2\rangle}\le 5N$。故 $N\le10^5$ 时 $|\partial_\beta Y_N|\le65N$。

**更长环的涨落界。** 对 $10^5\le N\le N_a$，先给出统一配分函数比较。设
$$
 \ell(\beta)=\log\lambda_0,\quad m=(16g^2)^{-1},
 \quad D_T(x)=x[\omega m-R(T,x)],\quad x=h^2.
$$
扩充 $\beta$ 区间两端各 $0.0002$ 后仍落在[全场验证盒](finite-t-crossing-scaling.md)内。取 $\omega=1$，盒内转折处给 $M_{\max}-m<10^{-30}$，故 $|h|\le2$ 时 $D_T\ge-4\cdot10^{-30}$，更远处用横场算符范数得 $D_T\ge0.09 h^2$。

任意实常场的自旋环迹相对主根幂的因子 $r_N(h)$ 满足
$$
 1\le r_N(h)\le e^{0.4\beta}<8.
$$
具体地，将实场的单路径乘子平方吸收到路径测度，总质量记作 $A_h$。剩余核 $K(s,t)=e^{0.2\beta\langle s,t\rangle}$ 正半定。按张量幂展开是正算子的和，迹之和为 $e^{0.2\beta} A_h$，因此核为迹类，单站环也有此表示。常试探函数给主根下界 $e^{-0.2\beta} A_h$，由非负本征值幂和即得上式。

由[质心表示中的 Hölder 上界](finite-t-crossing-scaling-quantum.md)，固定一条桥，先合入振子势能，再将时间几何平均换为算术平均。沿全实轴积分可逐时平移变量，因此去掉前因子和 $\lambda_0^N$ 后，任一桥的总质量至多为
$$
 I_{\rm st}=\int_{\mathbb R}r_N(h)\exp[-N\beta D_T(h^2)]\,dh .
$$
代入前述两段 $D_T$ 界及前因子 $e^{\beta/2}\sqrt{N/(\pi\beta)}/(4g)$，有
$$
 e^{N\ell(\beta)}\le Z_N(\beta)\le10^3\sqrt{N}\,e^{N\ell(\beta)} .
$$
这里 $N\le2\cdot10^{20}$。由零场二维转移矩阵
$$
 \lambda_0=e^{\beta/5}\left[\cosh(\beta\Delta/2)
 +\sqrt{\sinh^2(\beta\Delta/2)+e^{-4\beta/5}}\right]
$$
直接检查 $|\ell'|<0.23,\ \ell''<0.03$。取 $v=\min(1/5000,32/\sqrt N)$，用 $\beta\pm v$ 的配分函数分别控制两个尾，得
$$
 \Pr(|H_N-Nu_0|>z)
 \le 2\cdot10^3\sqrt N\exp(0.03Nv^2/2-vz)
 \le e^{49-vz}.
$$
在 $49/v$ 前用概率上界 1，后面用此指数尾，二阶矩不超过 $(49^2+2\cdot50)/v^2$。故 $\sqrt{\operatorname{var}H_N}\le 51/v$，同时 $\sqrt{\langle H_N^2\rangle}\le0.23N+51/v$。代入协方差界得到
$$
 |\partial_\beta Y_N|\le\frac{153}{v}+\frac{2\cdot51^2}{Nv^2}
 \le\frac{153\sqrt{N_a}}{32}+\frac{2\cdot51^2\,5000^2}{10^5}.
$$
右式也覆盖前面的最小尺寸粗界。乘冷热逆温差再除以 $P$ 即得 small 的 abs_Y_upper。

## 3. 中间尺寸的分布及矩界

本节取 $N_a\le N\le N_b$，$\beta$ 在冷热逆温间，$|\omega-1|\le10^{-58}$。这里对含隐式耦合的两组也可用此割线，因为光学矩估计只需很粗的自由能精度。所有参数仍对应原先的精确设置。

### 3.1 远场需要可量化的正裕量

前面全场证明的 $R<\alpha$ 只给出符号。若直接乘极小的 $\omega m-\alpha$，部分尺寸的尾界不够强。这里把[移位舒尔补](finite-t-global-schur.md)加强为谱距离估计。沿用该文的归一化算子
$$
 \mathcal P=\begin{pmatrix} A&B_0\\B_0^\dagger&D_0\end{pmatrix},\qquad
 L=e^{\beta\alpha x},\quad q=1.35,\quad\theta=0.65x .
$$
在 $0.0007\le x\le0.54$ 范围内，令 $d=W/(2q)$。由原区间表，
$$
 L-\|D_0\|\ge d>0.54,\quad L<2.4,\quad
 \|B_0\|\le\sqrt{\|A\|\|D_0\|}\le\sqrt{L-d}<1.4 .
$$
最后一步用了正半定性和 $\|A\|=1$。用 $G_\theta$ 的行列式除以迹给最小本征值下界，取仅依赖已验证参数盒的正常数
$$
 c\le\inf_{\rm box}\frac{\det G_\theta/x^2}
 {\operatorname{tr}(G_\theta)\,W(L-\theta)^2}.
$$
于是 $S(L)\succeq c x^2 I$，且 $c x^2<d$。对 $L I-\mathcal P$ 作舒尔补的三角合同分解时，中间对角块为 $S(L)$ 和 $L I-D_0$，三角因子逆的范数最多 $1+\sqrt{L-d}/d$。结合 $\omega m>\alpha$ 得
$$
 D_T(x)\ge T\log\frac{L}{\|\mathcal P\|}
 \ge\frac{T c x^2}{L(1+\sqrt{L-d}/d)^2}>5\cdot10^{-15}.
$$
这一数值用数据中的完整区间端点计算。更远处还要加上 $\omega m(|h|-\sqrt{0.54})^2$，因为 $2\omega m\sqrt{0.54}>1/2$。

### 3.2 保留域及光子数的割线

沿用[质心和中心化布朗桥](finite-t-crossing-scaling-quantum.md)的记号。保留 $x\le x_0=0.0007,\ \|Z\|_\infty\le22$ 的主根积分，按其归一化后的平均记作 $\langle\cdot\rangle_c$。定义 $r=x_c(T)$、$M=R(T,r)$、$C=-R_{xx}(T,\xi)/2$，其中 $\xi$ 在 $x,r$ 之间。在整个盒中检查
$$
 \begin{gathered}
 D_T(x)=x[\omega m-M+C(x-r)^2],\quad
 0<r<5.1s,\quad 0.16<C<0.20,\\
 |M-\omega m|<10^{-35},\qquad
 |M_T|<5\cdot10^{-18},\qquad |R_{Tx}|<2.
 \end{gathered}
$$
这里 $|M-\omega m|$ 由已知 $M(t)=m$ 和区间 $|M_T||T-t|+m|\omega-1|$ 给出，无须两个大数相减。以上估计也给 $0.00069\le x\le0.0007$ 上 $D_T>5\cdot10^{-15}$。

保留桥的 $\|\eta\|_\infty\le 22\sqrt{8/N_a}<5\cdot10^{-7}$。若质心超出保留域，移位场的平方仍不小于 $0.00069$。用第 2 节相同的 Hölder 上界并平移，结合 $N\beta D_T\ge400$ 和远场高斯增长得这部分质量小于 $e^{-390}$。坏桥总量至多 $2e^{-242} I_{\rm st}$。另一方面，完整质量至少为 $0.3 I_{\rm st}$，因为对每条桥先以时间平移作 Jensen 下界，再用 $\mathbb E\int Z^2=1/12$。在 $|h|\le0.001 N^{-1/6}$ 内，
$$
 N\beta D_T
 \le\beta\,10^{-6}\left[10^{28}|\omega m-M|+C(10^{-6}+30r/s)^2\right]<1
$$
来自 $N\le N_b\le10^{42}$ 和 $N_b^{1/3}=30/s$。因此完整质量大于 $0.3\cdot0.002 e^{-1}N^{-1/6}$，扣除上述损失和主根相对误差 $12(0.98)^{N-2}$ 后，保留质量大于 $10^{-4}N^{-1/6}$。每站对数误差小于 $e^{-200}/N$。

对桥修正的导数沿用主根复圆。此处只需 $\|\eta\|_\infty/0.1<1/2$，复偏移可沿用原来的 $0.01$。于是 $|\partial_\beta J_N|,|\partial_\omega J_N|\le32000\|Z\|_\infty^2$。直接代入最坏桥会放大误差。对给定桥，完整积分在全部质心上的质量仍不超过 $I_{\rm st}$，改用主根且限定小场后至多为 $(1+e^{-300})I_{\rm st}$。保留域总质量大于 $(0.3-e^{-190})I_{\rm st}$。用 $\mathbb E\|Z\|_\infty^2\le4$ 得
$$
 \langle\|Z\|_\infty^2\rangle_c<14.
$$
振子桥指数导数上界为 $6\|Z\|_\infty^2$，前因子的对数导数小于 5，合计绝对均值小于 $10^6$。

以 $\omega=1$ 为中心作左右割线夹真实对数配分函数导数。两端各自均可用某个割线内的 $m\langle x\rangle_c$ 给出上下界，误差不超过
$$
 e_*=\frac{10^6}{N_a\beta}+10^{-43}.
$$
第二项覆盖 $2e^{-200}/(N_a\beta\,10^{-58})$。下文控制任意两个割线内点之间的变化。

### 3.3 相隔两个极近温度时，平均位移平方能变多少

记 $y=(h+\eta(v))^2$。当 $x>12s$ 时，检查 $\|\eta\|_\infty/\sqrt{12s}$ 可得 $y\ge0.95x>11s>2r$。若 $y\le x_0$，则 $\beta D_T(y)\ge0.1y^3$。在 $\langle x^3\rangle_c$ 的分子中对固定桥使用 Hölder 比较，将 $x^3$ 换为 $y^3/0.95^3$，再平移积分，可得 $x>12s$ 部分不超过
$$
 20\int_{\mathbb R} h^6e^{-0.1Nh^6}\,dh+e^{-380}
 <2000 N^{-7/6}.
$$
因 $r_N<8$、$8/0.95^3<10$，系数 20 覆盖主根替代误差。指数项覆盖 $y>x_0$ 的尾，此时原质心有 $x^3\le x_0^3$。积分用 $z=0.1Nh^6$ 后可用 $\Gamma(7/6)\le2$，后者来自 $z^{1/6}\le1+z$。再除以质量下界，得到
$$
 N\langle x^3\rangle_c\le N_b(12s)^3+2\cdot10^7=:C_3 .
$$

主根权重的 $\beta$ 导数中，静态能量核 $E=D_T+T x R_T$ 满足 $|E|\le x(4s+x)$。这由 $|R_T|\le |M_T|+2(x+r)$ 和 $(x-r)^2\le x_0(x+r)$ 得到。于是
$$
 \begin{aligned}
 |\partial_\beta\langle x\rangle_c|
 &\le N|\operatorname{cov}_c(x,E)|+2x_0\cdot10^6\\
 &\le 8N_b s^3+10 C_3+2 x_0\cdot10^6=:L_\beta ,\\
 |\partial_\omega\langle x\rangle_c|
 &\le 2\beta m N_b x_0^2+2x_0\cdot10^6=:L_\omega .
 \end{aligned}
$$
第二行中，$x$ 和 $x(4s+x)$ 同为递增函数，可把均值的乘积界为乘积的均值。随后使用 $sx^2\le s^3+x^3$。最终
$$
 |\mathcal Y_N|\le
 \frac{m[(\beta_{\rm cold}-\beta_{\rm hot})L_\beta+
                   2\cdot10^{-58}L_\omega]+2e_*}{P}.
$$
对应 middle 的 abs_Y_upper。

## 4. 从分布展宽过渡到两侧三井可分区

对 $N_b\le N\le n$ 重新用[三个井的积分界](finite-t-crossing-scaling-quantum.md)。沿用其中 $X,B,\epsilon$ 和各割线规定。原固定的局部宽度 $w=\epsilon/\sqrt s$ 在这一大段整数上太窄。改用
$$
 \rho=N/n,\quad w_N=w/\sqrt\rho,\quad
 A=n\beta XB\epsilon^2,\quad K=n\beta X[M(T)-\omega m] .
$$
对于隐式耦合，$K$ 仍以 $M_T$ 积分和 $n(1-\omega)m$ 计算。三处局部坐标分别是 $h=w_N z,\ |h|=\sqrt r+w_N z$，均取 $|z|\le6$。在外井有
$$
 G=(2\sqrt r+w_N z)/\sqrt{s},\qquad x-r=\epsilon G z/\sqrt\rho.
$$
于是静态指数写成 $a_i z^2-k_i$，其中
$$
 \begin{aligned}
 a_0&=\frac{AC(r-x)^2}{XsB}-\frac{Kw^2}{X},\qquad k_0=0,\\
 a_1&=A\frac{xCG^2}{XB},\qquad k_1=\rho K x/X .
 \end{aligned}
$$
注意中央系数用 $K w^2$，因为 $\rho K w_N^2=K w^2$。两个整数段上都逐一验证三个井互不相交、$30<a_0<60,\ 120<a_1<220,\ |k_1|<8$。全小场区原来的 $15 z^2-16$ 尾界保持有效，因为二次下界中的 $A$ 不变，$|K|$ 的常数负项乘 $\rho\le1$。更远场使用 $\omega m-\alpha>4\cdot10^{-24}$，现在 $N\ge2.7\cdot10^{31}$，从 $x_0$ 起的惩罚指数仍超过 $10^5$。好桥移动的相对幅度由 $Nw_N^2=nw^2>8\cdot22^2$ 保证。双复圆内混合项改用 $\|\eta\|_\infty/0.09<2\cdot10^{-13}$，且 $\eta^2\le 8\cdot22^2/N<4\cdot10^{-24}$，故 $G_0\le1$ 和相对桥修正的原估计有效。

所有这些尺寸均有 $NP>10^{22}$，需要热读数的区段 $N\ge n/5$ 还有 $N|Q|>10^{18}$。因此原割线误差、桥修正导数和背景移动在各自读数中的总误差仍小于 $10^{-8}$。

**$N\le n/5$。** 入口取热端，出口取冷端。已验证该端点 $Y_N/P<0.7788$，而另一端总有 $\langle a^\dagger a\rangle\ge0$。所以定向光学差也小于该界，无须估计另一端或内能。数据见 large.first 中的 ordered.Y。

**$N\ge n/5$。** 这里对冷热端都作内能估计。外井的能量核含有
$$
 -\frac{S(z)z}{\sqrt{\rho}},\qquad
 S(z)=-\frac{T x R_{Tx}(T,\xi)G}{tXB}>0 .
$$
在固定 $N$ 的正负 $z$ 配对中先提出 $1/\sqrt\rho$，用 $w_N$ 和 $\rho K$ 作原一阶矩估计，再乘至多 $\sqrt5$。这样保留了配对相消。静态残项 $D_T/|Q|$ 用 $(36 a_i+|k_i|)/(N\beta |Q|)$ 上界。合并冷热端得到 large.second 中的 U。由于入口、出口的有序读数冷热位置交换，光学差要按 $\sigma$ 定向，扣除同温背景后的热差始终用热端减冷端。

## 5. 如何读整数范围

[复算说明](../../results/runs/2027-01-02-ft-tc-crossing/scaling/README.md)列出脚本顺序。每组中的 prior 是已证未达标带 $[n,N_-]$，first_possible 等于 $N_-+1$，all_from 沿用[充分界](../../results/runs/2027-01-02-ft-tc-crossing/scaling/sufficient.json)的 N0，故
$$
 \text{first\_possible}\le N_{\min}\le\text{all\_from}.
$$
带 upper 或 lower 的比较常数以区间给出，取上界时读右端、下界时读左端。它们是计算出的比较式的包围，不给实际读数提供相反方向的界。分组键 quadratic、line、flat、cubic 的温点定义与输入完全保留。对 flat、cubic，精确共存耦合的条件必不可少，不能在耦合区间内自行取小数。
