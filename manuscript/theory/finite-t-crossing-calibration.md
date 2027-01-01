# 参数偏离标称值时怎样保证累积量的符号

## 1. 结果与读法

参数、单位见[单谷检验](finite-t-crossing-monotone.md)。观测的是正交量 $q=a+a^\dagger$，乘任意非零常数都不改变 Binder 累积量 $U$。中心量由[完整有限环的量子界](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/rounded.json)提供。这里仅比较**理想平衡分布的矩**。独立样本数、量化和饱和误差用中心记录里的另一项检验，不能直接与下表同时取到各自上限。

| $N$ | $T_0$ | 同时改动三个参数的充分半径 |
|---:|---:|---:|
| 150 | 0.160 | 0.00001543 |
| 150 | 0.214 | 0.00008547 |
| 350 | 0.160 | 0.00001300 |
| 350 | 0.214 | 0.00004372 |
| 1000 | 0.160 | 0.00001739 |
| 1000 | 0.214 | 0.00001686 |

半径 $r$ 以模型单位给出。令 $0\le\Delta-0.04482\le r$，$0\le0.427-g\le r$。低温点用 $0\le T-0.16\le r$，高温点用 $|T-0.214|\le r$。这样整个参数区间仍在单谷证明内。三组的两温符号依次为 $(+,+),(-,+),(-,+)$。不同误差可以按[计算记录](../../results/runs/2027-01-02-ft-tc-crossing/single/calibration.json)中各行的 `rates` 做线性预算，任一坐标改动不超过 $0.001$，且三项成本之和小于 `margin` 即可。充分半径是向内取整值，没有优化到允许的最大偏差。

## 2. 正权与力基底

记 $Z_j=\operatorname{Tr} q^{2j}e^{-\beta H_N}$，$j=0,1,2$，则
$$
 R=1-U=\frac{Z_2 Z_0}{3Z_1^2}>0 .
$$
控制 $\log R$ 的变化小于 $|\log R_{\rm ref}|$ 就能保持 $U$ 的符号。先改变温度，再改变纵场，最后改变耦合。

把自旋轴旋转到腔力对角的基底，选相位使非对角项为 $-\Delta\sum_i X_i/2-0.2\sum_i X_i X_{i+1}$。按所有翻转时刻展开热迹，闭合路径的权重非负。给定路径 $S(u)$ 为力的自旋和，$|S|\le N$。对周期谐振子完成平方，零力的有序协方差为
$$
 C_\beta(u)=\frac{\cosh(\beta/2-u)}{\sinh(\beta/2)},\quad
 0\le u\le\beta,\quad \int_0^\beta C_\beta=2 .
$$
对单次插入 $e^{zq}$ 后的高斯生成函数求导，给出条件高斯的单时读数。其方差 $v=\coth(\beta/2)$，均值 $\mu=\pm g\int C_\beta(u)S(u)\,du/\sqrt N$，故 $\mu^2\le4Ng^2$。路径权增加因子 $e^{g^2 A}$，其中
$$
 A=\frac{1}{2N}\int_0^\beta\!\!\int_0^\beta
 S(u) C_\beta(u-u') S(u')\,du\,du'\in[0,N\beta].
$$
下端用协方差正定，上端用积分为 2。逐条路径的二阶、四阶矩为 $v+\mu^2,\ 3v^2+6v\mu^2+\mu^4$。因而
$$
 (2j-1)!!\, v^j\le Z_j/Z_0\le(2j-1)!!(v+4Ng^2)^j .
$$
这只需要谐振子线性耦合。积分掉自旋路径后，读数一般是高斯混合。

## 3. 场和耦合的误差

每条路径对 $\Delta$ 的依赖是非负系数乘 $\Delta^{\#\text{单翻}}$，故 $\log Z_j$ 是 $\log\Delta$ 的非减凸函数。对任意 $s>0$，以 $\Delta e^s$ 处割线控制它的斜率。配分函数在增场前后相差的对数不超过 $\beta N\Delta(e^s-1)/2$，因为纵场算子范数为 $N/2$。再用前节的矩比上界，$\log(Z_2Z_0)$ 和 $\log(Z_1^2)$ 各自的非负斜率都不超过
$$
 \frac{N\beta\Delta(e^s-1)+2\log(1+4Ng^2)}{s}.
$$
两者相减取绝对值仍用同一个界。再除以 $\Delta_{\min}$ 就可用纵场的绝对改变量。相应地，路径的偶矩是 $g^2$ 的非负系数多项式，次数至多 $j$，故 $\partial_{\log g}\log Z_j\in[0,2g^2 N\beta+2j]$。对 $\log R$ 的绝对耦合误差率取 $(4g_{\max}^2N\beta+4)/g_{\min}$ 即可。

## 4. 温度的误差

在中心 $\Delta,g$ 令 $\lambda_0(\beta)$ 为零横场转移矩阵大根，$m_*$ 为精确交点的代价。在任意 $\beta>0$，
$$
 \lambda_0^N\le Z_0 \le A_\beta\lambda_0^N,\qquad
 A_\beta=\frac{e^{0.7\beta}}{\beta\sqrt{1-m_*/m}} .
$$
下界只取光子真空和对角自旋态，在每个对角元上用 Jensen 不等式。上界用 $Q=q/\sqrt2$ 分离振子动能 $p^2/2$ 与其余的矩阵势，再用 Golden–Thompson 迹不等式。无截断情形也可用对称 Trotter 乘积、时间 Hölder 不等式与标量 Jensen 不等式得到同一热核上界
$$
 Z_0\le \frac{e^{\beta/2}}{\sqrt{2\pi\beta}}
 \int e^{-\beta Q^2/2} Z_{\rm spin}(h)\,dQ,\qquad
 h=2\sqrt2 gQ/\sqrt N .
$$
[空间核](finite-t-crossing-fredholm.md#2-为什么短环能控制无限链)的交换指数展开有正半定的各阶，保留零阶给出单站无交换核，其唯一非零特征值等于完整核之迹乘 $e^{-\beta/5}$。故 $\operatorname{Tr} K^N\le e^{\beta/5}\lambda_{\max}(K)^N$。利用[交点全温覆盖](finite-t-crossing-band.md)及磁化单调性，$\lambda_{\max}(K)\le\lambda_0 e^{\beta m_* h^2}$。代入再作高斯积分就给出 $A_\beta$。

在能量本征基中 $Z_j$ 是指数的正权和，故 $\log Z_j$ 关于 $\beta$ 凸。对 $|\delta\beta|\le s<\beta$，在 $\beta\pm s$ 两端用割线夹住 $\log(Z_2 Z_0)$ 和 $2\log Z_1$ 的差商。用相反方向的两条割线相减，得到
$$
 |\delta\log R|\le\frac{|\delta\beta|}{s}
 \left[
 2N\log\frac{\lambda_0(\beta+s)\lambda_0(\beta-s)}{\lambda_0(\beta)^2}
 +2\log(A_{\beta+s} A_{\beta-s})+
 4\log\big(4Ng^2+v(\beta-s)\big)\right] .
$$
中心处的 $v\ge1$，故略去分母中的这一改善仍安全。取 $|\delta\beta|\le|\delta T|/T_{\min}^2$。程序[逐行选择割线并作向外舍入](../../code/src/ft_tc_crossing_calibration.py)，浮点对数只给猜测值，每个对数上界都以区间指数反向检验。
