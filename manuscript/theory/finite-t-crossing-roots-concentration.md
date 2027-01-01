# 用投影后的实温压强给直接能量测量设必要界

[联合读出任务](finite-t-crossing-roots-joint.md)的交换不等式只用两温 Gibbs 权重的比。下面进一步利用能量分布的宽度。目标是判断一个**有限尺寸的直接测量**能否达到规定的相对精度。方法只需要实逆温的热迹比较，允许完整量子系统中两个测量不对易。

## 1. 任意正的后续事件都给出有效反集中界

给定冷、热两个独立热态，测其总能量 $E_c,E_h$。记
$$
 X=E_h-E_c-N(B+q_*),\qquad \epsilon=N q_*/20 .
$$
所需结果为 $|X|\le\epsilon$。在能量测量**之后**，想象还对两个副本分别检验 $0\le W_c,W_h\le I$。无需实际执行。对其中任一副本，能量投影 $\Pi_e$ 发生且随后通过的联合质量为
$$
 \frac{\operatorname{Tr}(W\Pi_e e^{-\beta H_N}\Pi_e)}{Z_N(\beta)}
   =\frac{e^{-\beta e}\operatorname{Tr}(W\Pi_e)}{Z_N(\beta)}\ge0 .
$$
因此能量边缘分布不变，通过事件的质量是它的子测度。令
$Z_W(\beta)=\operatorname{Tr}(W e^{-\beta H_N})$。这个子测度的指数矩，无需同时测量两个不对易量，即可写成不同实逆温的乘积。取任意公共缩放 $A>0$，记
$$
 M(s)=A\,e^{-sN(B+q_*)}Z_{W_h}(\beta_h-s)Z_{W_c}(\beta_c+s),
 \qquad Z=A Z_N(\beta_h) Z_N(\beta_c).
$$
$Z$ 是完整总质量，$M(0)$ 是其中通过两次检验的部分。给定 $s>0$，$2s<\min(\beta_h,\beta_c)$，定义
$$
 m_0=M(0),\quad m_1=\frac{M(s)+M(-s)}2,\quad
 m_2=\frac{2M(0)+M(2s)+M(-2s)}4.
$$
它们是子测度中 $F=\cosh(sX)$ 的零、一、二阶矩。若 $K\ge\cosh(s\epsilon)$，则成功事件上 $F-K\le0$。若 $m_1>K m_0$，对子测度上的失败事件用 Cauchy 不等式得
$$
 \boxed{\Pr(|X|>\epsilon)
 \ \ge\ \frac{(m_1-Km_0)^2}{Z(m_2-2K m_1+K^2m_0)}.}
$$
这是因为失败事件上 $F-K$ 的积分至少为 $m_1-Km_0$，二阶积分不超过所有通过子测度上的二阶积分。只需 $m_1$ 的下界和其余三量的上界。选 $W_c=W_h=I$ 总是允许。发生共存时，另一相在倾斜逆温下的权重可能使二阶矩过大，保留适当的子测度会有明显帮助。

## 2. 取两个固定的位置检验

采用[第二套温度](finite-t-crossing-roots-joint.md)的出口。以 $H=\sqrt{8/N}g|q|$ 定义 $W_h=\mathbf1_{H\le0.006}$ 和 $W_c=\mathbf1_{0.0655\le H\le0.0700}$。这些区间固定在实验参数上，不随用于矩估计的逆温改变。这样即使 $\beta_i\pm2s$ 穿到共存线另一边，仍可对指定的那一个积分区域估计。以下 $h$ 表示静态积分坐标，和实际读数有别。

对每个逆温，采用[三次压力夹逼](finite-t-crossing-roots-joint.md)的两势阱。热端选择正常区 $h^2\le z$，冷端选择有序区 $|h^2-x_0|\le w$。为作下界，在所选区内再保留 $|h|\le0.004$ 或 $|h^2-x_0|\le0.048x_0$。程序检查内区到错误读数的最小距离、原静态区外到正确读数的最小距离全部至少为 $a>0$。每个逆温单独计算。

* 下界用原质心 $c$，将内区完整量子质量用[非零频响应](finite-t-crossing-roots-response.md)下界，再减去内区逃逸事件。从原内区逃逸必须有 $d|z(0)|\ge a$，这里 $d=\sqrt{8/N}g$，$z(t)$ 是零时间均值的光场路径。只对这项恢复未经相似变换的自由桥上界，按时间 Hölder 和平移对整个质心轴积分，事件可以保留为 $z(0)$ 的大偏差。自由桥下方差为 $\beta/12$。
* 上界用[相似变换](finite-t-crossing-roots-gauge.md)平移后的静态坐标，主区用双链比较，原函数限制 $U=0.0004$。外区读入正确窗口必须有 $d|z(0)-w(t)|\ge a$，自由桥上方差至多 $\beta/3$。坏路径仍在整个实轴单独收费。

因此以上错误质量用自由桥因子乘全静态积分，再乘
$$
 e^{-N r_1}+C_b e^{-N r_2},\quad
 r_1=\frac{3a^2}{16g^2\beta},\quad r_2=\frac{U^2}{2N v},
 \quad C_b=1+\frac\beta\pi\sqrt{w/v}
$$
保守覆盖。末式 $v,w$ 是[原函数及其导数方差](finite-t-crossing-roots-gauge.md)，$Nv$ 与 $w/v$ 固定。若两势阱有利端点差的上界为 $\delta$， 把完整积分按选定区的能量归一化后，最多付出 $e^{N\beta\delta}$。程序核实 $n[\min(r_1,r_2)-\beta\delta]>128$。在此后所有 $N\ge n$，$\sqrt N$ 前因子乘剩余指数非增，故用 $n$ 一次核算即可。

## 3. 归一化与连续整数覆盖

给定逆温 $b$，指定区的基准为 $d=0$ 或有序势阱 $d\in[d^-,d^+]$。由前两节
$$
 L e^{-Nb d^+}\le4g Z_W(b)e^{-N\psi_0(b)}\le R e^{-Nb d^-}.
$$
$L,R$ 分别取内区质量下界扣逃逸、整区质量上界加漏入。$M(s)$ 对两副本取乘积，各自使用 $b=\beta_h-s,\beta_c+s$。取零偏移的两区价格 $-b d^-$ 的和为 $\ell$，设
$A=(4g)^2\exp\{-N[\psi_0(\beta_h)+\psi_0(\beta_c)+\ell]\}$。
因此 $M(s)$ 的指数率由
$$
 -s(B+q_*)-\ell+\sum_{i=h,c}
          [\psi_0(b_i)-\psi_0(\beta_i)-b_i d_i]
$$
给出，对 $N$ 的整数区间直接取两端。$Z$ 上界按[联合证书](finite-t-crossing-roots-joint.md)计算，内区两势阱同时用覆盖到有序区外缘的量子上界。$K$ 保守取尺寸段上端对应的双曲余弦。

[反集中程序](../../code/src/ft_tc_crossing_roots_detect_concentration.py)与[逐段输出](../../results/runs/2027-01-02-ft-tc-crossing/roots/detect/concentration.json)使用四个 $s$，分别为 $2.8\times10^{-5},1.35\times10^{-5},7.5\times10^{-6},5.35\times10^{-6}$。用 56 个无缝整数段，排除 $19\,000\,000\,000\le N\le865\,000\,000\,000$，联合原有的交换界，要求每温只用一次能量测量时，必须 $N\ge865\,000\,000\,001$。

这条推理只需五个实数参数点的带权和未带权热迹。另见[未翻转自旋段的傅里叶法](finite-t-crossing-roots-fourier.md)给出的更强必要界。两者在应用中都使用同一模型和静态压力工具，反集中论证相互独立。
