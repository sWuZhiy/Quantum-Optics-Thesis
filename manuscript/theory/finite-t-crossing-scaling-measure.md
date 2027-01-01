# 有限环上单时刻腔正交分量的四阶累积量

本页使用[周期振子的量子积分界](finite-t-crossing-roots-gauge.md)和[非零频率下界](finite-t-crossing-scaling-response.md)，检查有限尺寸下真实光场的 Binder 累积量（Binder cumulant）符号。令 $\hbar=k_B=\omega=1$，$J=-0.2$，有限周期环 $N$，取
$$
 H_N=a^\dagger a+J\sum_i Z_i Z_{i+1}+\frac{\Delta}{2}\sum_i Z_i
      +\frac{g}{\sqrt N}(a+a^\dagger)\sum_i X_i,\qquad q=\frac{a+a^\dagger}{\sqrt2}.
$$
目标是平衡 Gibbs 态下同一时刻的
$$
 U=1-\frac{\langle q^4\rangle}{3\langle q^2\rangle^2}.
$$
$U<0$ 表示尾部对四阶矩的相对贡献超过零均值高斯。它可以在热力学极限的恒场势只有一个极小值时发生。仅凭此符号无法断言共存、迟滞、宏观超辐射或有限环相变。

[参数误差](finite-t-crossing-calibration.md)及[光路损耗](finite-t-crossing-loss.md)的记号采用 $q'=a+a^\dagger=\sqrt2 q$。$U$ 不变，方差和平方读数阈值换成两倍，余弦频率换成原来的 $1/\sqrt2$。

| 后续问题 | 证据入口 |
|---|---|
| 增大环长后，负号与由二、四阶矩估出的跳幅是否同步 | [尺寸比较与高斯扣除](finite-t-crossing-scaling-blind.md) |
| 严格正常区的尺寸极限与变号温度 | [动态四阶响应](finite-t-crossing-scaling-asymptotic.md) |
| 有理论尾界时如何在两个温度同时检验 | [双侧读数保证](finite-t-crossing-scaling-samples.md) |
| 不把理论矩送入判据，如何用同一批整数码同时排除非负号和离散跳幅 | [有限精度单侧检验](finite-t-crossing-scaling-clip.md) |
| 极限样本数下界是否可达到，量化过粗时能否靠增加样本补足 | [未知格内分布](finite-t-crossing-scaling-information.md)、[已知独立高斯](finite-t-crossing-scaling-resolution.md) |

## 1. 两组输入和量纲

- [交点组](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/crossing.json)固定 $g_*,\Delta_*$，比较[精确交点](finite-t-crossing-scaling.md)温度 $T_*$ 和 $T_*-rt/N^{1/3}$。沿用相同归一化 $k=(T_*/a_6)^{1/3}$，$r=\sqrt{2T_*/(k B_+)}$，其中 $B_+$ 为连续侧导数给出的正系数，源数据键为 `B_cont`。这里用交点区间整体计算。
- [有理参数组](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/rounded.json)固定 $\Delta=0.04482,\ g=0.427$，直接比较 $T=0.16$ 和 $0.214$。此处特意把耦合从 $g_*$ 向下移动，两参数均按有限小数精确取值。这组与交点组有不同的热力学极限问题。

令 $n=N^{1/3}$，$m=(16g^2)^{-1}$，$c$ 为虚时质心，$h=\sqrt{8/N}\,g c$，$x=h^2$。定义
$$
 y=\sqrt{n/k}\,h=\tau c,\qquad \tau=\sqrt{8}\,g/(n\sqrt k),\qquad z=\tau q.
$$
读出 $z$ 与 $q$ 给出相同的 $U$。以下 $\mu$ 是 $z$ 的未归一化正测度，计算时对称地只保留半轴。场反演来自振子宇称和自旋同时绕 $Z$ 轴转 $\pi$。任意公共正因子或正比例的坐标变换都不改变符号。

## 2. 用八条短环迹包围长环恒场权重

令 $P$ 为以 $h=0$ 最大本征值 $\lambda_0$ 归一化的静态空间转移算子，[构造和幂迹输入](finite-t-crossing-fredholm.md)给出 $P\succeq0$，$p_j=\operatorname{Tr}P^j=Z_j(h)/\lambda_0^j$。只取 $j=1,\ldots,8$。这里 $Z_j(h)$ 是长度 $j$ 的自旋环配分函数，单站含自键、两站含两条键。若 $\lambda_1\ge\lambda_2\ge\cdots\ge0$ 是 $P$ 的本征值，则在坐标 $y$ 下待积分的静态权重为
$$
 F(y)=e^{-N\beta m x}\operatorname{Tr}P^N.
$$
$F$ 保留本次读出的整数环长。短环仅用于重建算子的幂迹。

### 2.1 正系数余项

[程序](../../code/src/ft_tc_crossing_scaling_activity.py)沿用幂迹的 $x$ 多项式到 26 阶。对任一闭合的 $2l$ 次翻转序列，给定翻转时刻后，先把对角能量沿虚时的平均放在指数里。Jensen 不等式给出的上界是瞬时权重的时间平均。对所有初态求和时，每个时刻的翻转都是构型集合的置换，因此总和至多 $Z_j(0)$。闭合序列数是超立方体邻接矩阵 $2l$ 次幂的对角元，可在 $X$ 基底计算。记 $\rho$ 为零场次主根比，得
$$
 0\le [x^l]p_j\le
 (1+\rho^j)\frac{(\beta/2)^{2l}}{(2l)!}
 2^{-j}\sum_{b=0}^j {j\choose b}(j-2b)^{2l}.
$$
自 $l=27$ 起按上限 $x_{\max}(\beta j/2)^2/[(2l+1)(2l+2)]<1$ 求几何余项，主计算 $x_{\max}=0.67$。对第 3 节的缩放温度，$x_{\max}$ 也按同一比例变换。

### 2.2 用同一个三次多项式给出主根的两侧

给定任意实三次多项式 $b(s)$，计算
$$
 A=\operatorname{Tr}P\,b(P)^2,\qquad
 B=\operatorname{Tr}P^2 b(P)^2,\qquad L\le B/A.
$$
$A>0$ 时，$B/A$ 是正权平均，故 $L\le\lambda_1$。令 $w(s)=s b(s)$，则 $w(\lambda_1)^2\le B$。若 $w(L), w'(L)$ 严格为正，且 $w$ 在 $L$ 处其余 Taylor 系数非负，切线立即给出
$$
 \lambda_1\le L+\frac{\sqrt B-w(L)}{w'(L)}.
$$
程序用 $H_{ij}=p_{i+j+1}$ 和 $K_{ij}=p_{i+j+2}$ 的中点构造 $4\times4$ 矩阵，在 $\operatorname{adj}(H)K$ 上迭代 32 次提出 $b$，$i,j=0,\ldots,3$。上述不等式直接按有向区间核验，迭代不需要收敛。$x\ge0.52$ 或正性检验未通过时只用下面的基本界。

零翻转子空间的两维压缩给出 $\lambda_2\ge\rho$。由此
$$
 \max_{3\le j\le8}\frac{p_j}{p_{j-1}}\le\lambda_1
 \le\min_{5\le j\le8}(p_j-\rho^j)^{1/j}.
$$
与多项式界取交。$x=0$ 直接使用 $F=1+\rho^N$。

### 2.3 非主根、格内和格外

因路径测度可吸收单点权重，剩下的正对称核只有 $K(\sigma,\sigma')=e^{0.2\int\sigma(s)\sigma'(s)ds}$。令 $a=0.2\beta$，逐点有
$$
 |K-\operatorname{sech}a|\le \tanh(a) K.
$$
常数核秩一。用正核作用于测试函数的绝对值，得 $\lambda_2/\lambda_1\le\tanh(a)$。常数函数的 Rayleigh 商与核的对角迹还给出 $\operatorname{Tr}P/\lambda_1\le e^{2a}$。因而
$$
 1\le \frac{\operatorname{Tr}P^N}{\lambda_1^N}
 \le 1+e^{2a}\tanh(a)^{N-1}.
$$
另以 $\lambda_L$ 表示主根下界，$\gamma=\min_{j=2,4,8}(p_j-\lambda_L^j)^{1/j}$ 为 $\lambda_2$ 上界。若 $\gamma<\lambda_L$，非主根的相对贡献还可取上界
$(\gamma/\lambda_L)^{N-2}(p_2/\lambda_L^2-1)$。取二者较小值。

网格为 $y_i=i/d$，$i=0,\ldots,M$，末端为满足 $x_M\le0.67$ 的可验证节点。记 $A_0=N\beta m k/(n d^2)$。由于自旋 $\log Z_N$ 对横场凸，$\log F(v/d)+A_0 v^2$ 对实数 $v$ 凸。每个格内的上界取较大端点再乘 $e^{A_0/4}$。由左端点向右外推，选步数 $j$，在 $s\in[0,1]$ 内有
$$
 \log F((i+s)/d)\ge
 \log F_i+\frac{s}{j}(\log F_i-\log F_{i-j})-A_0s(s+j).
$$
故可取 $F_i\min(1,(F_i/F_{i-j})^{1/j})e^{-A_0(1+j)}$ 的下界。程序用左右两向及 $j=2,8,32$，负下标由偶性得到。对格外 $h\ge h_M$，因 $\|B\|/N=1/2$ 且核验了 $2m h_M>1/2$，
$$
 F(y)\le F(y_M)e^{-N\beta m(k/n)(y-y_M)^2}.
$$
每一阶偶矩的格外上界由二项展开和高斯半轴积分给出。

## 3. 用压力割线收紧自旋矩

[动态下界](finite-t-crossing-scaling-response.md)需要静态 $M_1$ 的下界及 $|\langle X_i\rangle|$ 的上界。除[双站比较](finite-t-crossing-roots-response.md)外，可以只用现有短环迹完成。

记 $j=-J,\ D=\Delta/2$。对恒场 $h$ 固定，令 $Z_\xi$ 为把铁磁强度改成 $\xi j$、纵场能量系数改成 $(1+\xi)D/2$ 的 $N$ 环自旋迹。由凸性及 $\langle YY\rangle\le0$，
$$
 M_1\ge 2j\langle ZZ\rangle-D\langle Z\rangle
 =\left.\frac{2}{N\beta}\partial_\xi\log Z_\xi\right|_{\xi=1}
 \ge\frac{2}{\beta(1-\xi)}\log\frac{Z_1^{1/N}}{Z_\xi^{1/N}}.
$$
取 $\xi=0.70$。分母对应原 $j$ 下 $\beta'=\xi\beta,\ \Delta'=\Delta(1+\xi)/(2\xi),\ x'=x/\xi^2$。由第 2 节的第六幂迹基本界，
$$
 Z_\xi^{1/N}\le\lambda'_0(p'_6-\rho'^6)^{1/6}
 [1+e^{2a'}\tanh(a')^{N-1}]^{1/64},
$$
最后一步使用 $N\ge64$。分子按 $Z_1^{1/N}=\lambda_0 e^{\beta m x} F^{1/N}$，将最后因子以 $\min(1,F_\mathrm{lo})^{1/64}$ 代替给出下界。若上述比值下界 $a>1$，取 $v=(a-1)/(a+1)$，$\log a\ge 2(v+v^3/3)$。

对 $h\ge0$，自旋迹偶对称，$\partial_h\log Z_1=N\beta|\langle X_i\rangle|/2$。取任意正步长 $w$，利用凸性与 $\log a\le a-1$ 得
$$
 |\langle X_i\rangle|\le 2m(2h+w)
 + \frac{2}{N\beta w}\left[\frac{F(y+w\sqrt{n/k})}{F(y)}-1\right].
$$
取同一网格的 4、16、32 步及平凡界 1 的较小者。上述两个方向的割线均在每个格内使用上下界，未将格心数值当作全格结果。

## 4. 包围单时刻光场密度和前八阶矩

[程序](../../code/src/ft_tc_crossing_scaling_measure.py)采用[条件增益](finite-t-crossing-scaling-response.md)的前八对非零频率和[逐模上界](finite-t-crossing-roots-gauge.md)的同一套记号。用 $\gamma_s$ 表示方差为 $s$ 的高斯密度，卷积在缩放坐标 $z$ 上。真实测度满足
$$
 (F G)*\gamma_{\tau^2 V_-}\le\mu\le
 C\frac2\beta\int_0^{\beta/2} F*\gamma_{\tau^2 V(v)}\,dv
 +\mu_{\rm bad}.
$$
$V(v)$ 在此半周期单调增。分段取左右标准差 $\sigma_\ell,\sigma_r$，整段核不超过 $(\sigma_r/\sigma_\ell)\gamma_{\sigma_r^2}$。将恒场源截在 $|y|\le M/d$，噪声截在送入程序的公共网格 $|z-y|\le H/d$，$H/d$ 至少为最大标准差的 10 倍。下界只舍弃正项。

### 4.1 计算网格卷积

令 $J_i=[i/d,(i+1)/d)$。对读出 $z\in J_i$ 和平移 $\eta\in J_k$，$z-\eta$ 落在 $J_{i-k-1}$ 或 $J_{i-k}$。两个相邻格的源密度下界取较小者，上界取较大者。与各 $J_k$ 上高斯的**积分质量**做离散卷积即可包住全部 $z$。以 $S=10^{60}$ 表示整数尺度，卷积使用非负整数系数的打包乘法。若两序列最大值为 $A,B$，较短长度为 $L$，每个结果系数至多 $LAB$，故选大于此数的二的整字节次幂为基数，不会串位。

正态分布积分在 $[0,10]$ 每 $1/16$ 一段，由密度导数 $\phi'(s)=-s\phi(s)$ 得到局部积分的 19 阶 Taylor 展开。在实轴各点的单位复圆盘内 $|\phi|\le e^{1/2}/\sqrt{2\pi}<1$，逐段舍入余量 $2(1/16)^{20}$ 足够。超过 10 的尾概率用 $10^{-20}$ 包住。给定输入实区间，积分的上界额外增加输入宽度。

### 4.2 遗漏质量不能直接当作矩误差

对偶测度用半轴矩 $m_{2j}$；对平移噪声用全轴矩 $\nu_{2j}$。两者独立时卷积的半轴矩为
$$
 (m*\nu)_{2j}=\sum_{k=0}^j{2j\choose 2k}m_{2k}\nu_{2(j-k)}.
$$
只有偶次项留下。以下误差都在同一未归一化尺度上合并。

1. 恒场源的格外部分用第 2 节高斯界，与最大噪声方差相卷积。保留恒场源上的噪声尾，在标准差小于 1 下，各阶 $0,2,4,6,8$ 的全轴尾矩小于 $10^{-14}$。这由 $\int_{10}^\infty s^r\phi(s)ds=10^{r-1}\phi(10)+(r-1)\int_{10}^\infty s^{r-2}\phi(s)ds$ 和两侧对称得到。两部分均乘 $C$。尾量估计使用真实上界核的质量及方差，只有保留格内才需分段放大。
2. 对被舍弃的路径，回到无变换的 Hölder 上界。按[路径事件的定义](finite-t-crossing-roots-gauge.md)在质心积分中换元后，平移噪声为自由桥 $\eta=\tau[z_{\rm br}(0)-z_{\rm br}(v)]$，$z_{\rm br}$ 是未缩放的去均值自由桥。对固定 $v$，方差至多 $V_0=\tau^2\beta/4$。舍弃事件与该噪声相关，但都与换元后的恒场源独立。在桥取反下事件不变，故事件加权的噪声仍对称。令 $p$ 为自由桥事件概率上界，则
$$
 \mathbb E_0[\mathbf 1_{\rm bad}\eta^{2j}]\le
 \sqrt{p(4j-1)!!}\,V_0^j,\qquad 1\le j\le4.
$$
零次取 $p$。与包含格外的源相卷积后乘自由桥总因子 $C_{\rm free}$。这样保留了事件与噪声的相关性。

记保留格内的阶梯下界为 $l(z)$，上界为 $u(z)$，后者逐格至少取 $l(z)$。合并上面的正余量为 $R$，前五个偶矩的半轴上界写成 $R_j$，这里下标 $j$ 对应幂 $2j$。于是 $l\le\mu\le u+R$。$l,u,R$ 在公式中按需要理解为密度或测度。

## 5. 联合符号检验

令 $M_k$ 为 $\mu$ 的半轴 $k$ 阶矩。把三个矩分别取最坏值会浪费同一密度的约束。给定 $d_0>1$，设
$$
 Q_a(z)=z^4-2d_0 a z^2+d_0 a^2,\qquad
 \min_{a\ge0}\int_0^\infty Q_a\,d\mu=M_4-d_0 M_2^2/M_0.
$$
最小点 $a=M_2/M_0$。因此判断相反两侧的规则不同。

* 若对所有可能的 $a=M_2/M_0$ 都有
$$
 \int Q_a l+\int_{Q_a<0}Q_a(u-l)-2d_0 a R_1>0,
$$
则 $U<1-d_0/3$。检验目标若是 $\mathbb E z^4-d_0(\mathbb E z^2)^2>\varepsilon$，左方再减 $\varepsilon M_0^{\rm up}$。
* 若对某一指定 $a$ 有
$$
 \int Q_a u-\int_{Q_a<0}Q_a(u-l)+R_2+d_0a^2R_0<0,
$$
则 $U>1-d_0/3$。该负值的绝对值除以 $M_0^{\rm up}$ 又给出真实归一化矩差绝对值下界。

上述式子只使用非负测试函数的测度不等式，负区间先提负号。负区间的端点为 $\sqrt{a(d_0\pm\sqrt{d_0(d_0-1)})}$，程序用阶梯密度的幂积分前缀和精确处理最后一个不完整格。第一种检验在 $a$ 的有界区间上递归二分。对任意同一真实测度，$a$ 的两端函数值线性插值后，至多需扣除 $d_0 M_0^{\rm up}(a_{\rm r}-a_{\rm l})^2/4$，这是二次式的恒等余量。第二种检验只需核实一个数值建议的 $a$。取 $d_0=3$ 给出符号，再改变 $d_0$ 得到记录中 `proof.U` 的两端。附加的有限读数保证见[分箱与置信计算](finite-t-crossing-scaling-samples.md)。

## 6. 范围、复核与限制

每组文件的 `rows` 按 $N$ 列出同一有限环的两温结果。`cold`、`hot` 中的 `lower`、`upper` 是未归一化半轴矩 $0,2,4,6,8$ 的下、上界计算，取前者的左端和后者的右端。`proof.abs_gap_lower` 是 $\left|\mathbb E z^4-3(\mathbb E z^2)^2\right|$ 的正下界。温度按各自记录取值，无需先拟合有限尺寸临界温度。

交点组给出 $N=72$ 时的异号见证，偏移取 $t=2.46$。固定 $t=3$ 的见证见同组另两行。有理参数组中，在完全相同的 $T=0.16,\Delta,g$ 下，较小与较大环的符号发生反转。其热力学极限恒场势的独立检验见[单谷条件](finite-t-crossing-monotone.md)。以上判定只用于表中给定整数、温度和耦合。这里没有得出首个变号尺寸、所有更大环同号、连续温度上只有一次符号变化，或有限系统的瞬时光场分布只有一个峰。

在仓库根目录复核，默认目录中已有记录，指定新的临时输出避免覆盖。程序只在全部核验通过后写入，校验主输入文件、短环幂表、生成程序及相关源码。运行无随机数，`base` 是运行时父提交，源文件实际版本由 SHA-256 标识。

~~~powershell
& 'D:\codex\quantum-optics-env\python.exe' -B code/src/ft_tc_crossing_scaling_measure.py --task crossing --output tmp/measure-crossing.json
& 'D:\codex\quantum-optics-env\python.exe' -B code/src/ft_tc_crossing_scaling_measure.py --task rounded --output tmp/measure-rounded.json
& 'D:\codex\quantum-optics-env\python.exe' -B -m unittest discover -s code/tests -p 'test_ft_tc_crossing_scaling_measure.py'
~~~
