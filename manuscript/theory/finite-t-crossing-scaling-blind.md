# 扣除空腔高斯后，怎样盲检验两相跳幅反演

沿用[完整有限量子环](finite-t-crossing-scaling-measure.md)，$\omega=\hbar=k_B=1$，测量单时刻 $q=(a+a^\dagger)/\sqrt2$。本页讨论两个不同任务。

1. 从二、四阶矩反推出位移与权重时，为什么即使模型始终处于正常相，也会得到貌似合理的正跳幅？
2. 不知道反演答案、相权、跳幅、Binder 符号或理论矩界，只给定空腔温度和理想正交量读数，能否直接否定这类离散拟合？

下文的盲检验允许任意跳幅和权重。它否定的是**扣除已知空腔高斯后只剩零与单一非零绝对位移的模型**。有相内宽度的一级跃迁、不同高斯噪声、驱动稳态等都可能产生别的分布，不能靠这一个检验排除。

## 1. 独立高斯分解的精确范围

取 $B=\sum_i X_i/2$，$d=\sqrt{8/N}\,g$。在 $X$ 基底把纵场旋转成非正的非对角项，铁磁交换项非对角元也非正。对自旋作正路径展开，给定一条周期路径 $B(s)$ 后，受到的振子源为 $-d\int_0^\beta B(s)Q(s)ds$。此处 $Q$ 是**含零频率**的完整振子路径。其自由协方差
$$
 C(s,0)=\frac{\cosh(\beta/2-s)}{2\sinh(\beta/2)},\quad
 0\le s\le\beta,\qquad \int_0^\beta C(s,0)\,ds=1.
$$
对每条路径做高斯配方，指数产生的自旋重加权为正。条件位置分布改变均值，方差与路径无关。因此存在分解
$$
 q=M+G_{\rm e},\quad
 M=-d\int_0^\beta C(s,0)B(s)\,ds,\quad
 |M|\le\sqrt{2N}g,\quad
 G_{\rm e}\sim\mathcal N(0,V_{\rm e}),\quad V_{\rm e}=\tfrac12\coth(\beta/2),
 \qquad M\perp G_{\rm e}.
$$
$\perp$ 表示独立。$V_{\rm e}$ 同时包含真空与热涨落。$M$ 按耦合后的路径权取样，仍含非零频自旋涨落；不能把它直接认作静态腔质心。本分解对应给定平衡模型及正交量测量。未引入光子数读数的独立加性噪声假设。

## 2. 二、四阶矩总能给出一个表观跳幅

写 $m_j=\mathbb E M^j$。由独立性
$$
 m_2=\mathbb E q^2-V_{\rm e},\qquad
 m_4=\mathbb E q^4-6V_{\rm e}\mathbb E q^2+3V_{\rm e}^2.
$$
若 $m_2>0$，尝试用质量 $1-p$ 在 0、质量 $p$ 对称分在 $\pm A$ 的离散分布匹配这两个矩，就会得到
$$
 A_{\rm app}^2=\frac{m_4}{m_2},\qquad
 p_{\rm app}=\frac{m_2^2}{m_4},\qquad
 P_{\rm app}=\frac{A_{\rm app}^2}{2N}.
$$
由于 $m_2^2\le m_4\le2Ng^2m_2$，上述反演对每种允许的 $M$ 分布都给出可行参数。$P_{\rm app}$ 是按 $\varphi=q/\sqrt{2N}$ 换算的表观相干光子密度跳幅。前两项偶矩恰好耗尽两个可调参数，无法单独验证离散模型。再用 $q$ 和 $M$ 的四阶连通累积量相同，可得
$$
 \frac1{p_{\rm app}}=3\left[1-U_N(1+V_{\rm e}/m_2)^2\right].
$$
所以 $U_N<0$ 等价于这个表观非零权重小于 $1/3$，本身不需要真实的相共存。

[尺寸比较](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/turnback.json)中，固定 $\Delta=0.04482,\ g=0.427,\ T=0.16$，表中区间向外取整。前 3 行光场包络见[原记录](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/rounded.json)，末 2 行和联合反演见上述比较记录。每次用式中的独立矩反演与累积量恒等式取交。

| $N$ | 物理 $U_N$ | $P_{\rm app}$ | $p_{\rm app}$ |
|---:|---:|---:|---:|
| 150 | $[0.0651,0.2269]$ | $[0.04864,0.07883]$ | $[0.3595,0.4522]$ |
| 350 | $[-0.4000,-0.1215]$ | $[0.03495,0.05933]$ | $[0.2286,0.2938]$ |
| 1000 | $[-1.0408,-0.4687]$ | $[0.00785,0.01544]$ | $[0.1400,0.2105]$ |
| 1500 | $[-0.3761,-0.0594]$ | $[0.00297,0.00550]$ | $[0.2185,0.3095]$ |
| 5000 | $[-0.1475,0.0852]$ | $[0.00064,0.00118]$ | $[0.2745,0.3804]$ |

从 350 到 1000，负谷严格加深，同时表观跳幅严格减小；到 1500，负谷已经变浅。5000 的包围只说明绝对值已收缩，尚未定号。在同一热力学问题中[全场势严格单谷](finite-t-crossing-monotone.md)。固定参数下最终从哪一侧回零由[大尺寸首项](finite-t-crossing-scaling-asymptotic.md)单独判定。这里既没有识别最深点，也没有假设各尺寸之间单调。

## 3. 不拟合未知跳幅的有界检验

预先选一个物理频率 $k>0$，记 $X=\cos(kM)$。对于任意候选 $A$，令 $c=\cos(k A)$。若 $|M|$ 仅取 0 和 $A$，则
$$
 D(c)=\mathbb E[(1-X)(X-c)^2]=0.
$$
因此 $D_*=\min_{-1\le c\le1}D(c)>0$ 可同时否定所有候选 $A$ 和权重。由于余弦周期性，未能拒绝不能反推离散模型成立。用特征函数（characteristic function）的高斯因子，
$$
 C_j=e^{j^2 k^2V_{\rm e}/2}\,\mathbb E\cos(jkq),\quad j=1,2,3,\qquad C_j=\mathbb E\cos(jkM).
$$
展开即可得
$$
 D(c)=a_0(c)+\sum_{j=1}^3a_j(c)C_j,\quad
 (a_0,a_1,a_2,a_3)=
 \left(\tfrac12+c+c^2,-\tfrac34-2c-c^2,\tfrac12+c,-\tfrac14\right).
 \tag{1}
$$
只需三个有界的余弦平均。降低 $k$ 有利于抑制去卷积放大，但 $k$ 太小时三项本身的差异也会变小。

还能定量回答离理想模型有多远。因为 $1-\cos x\le x^2/2$，且余弦函数的导数绝对值不超过 1，
$$
 (1-X)(X-c)^2
 \le 2k^2\min\{M^2,(|M|-A)^2\},\qquad c=\cos(kA).
$$
于是**任意**三点拟合的均方根残差都至少为 $\sqrt{D_* /(2k^2)}$，允许为每个 $M$ 选择最近的一点。若额外假定相内宽度不超过此值，也可检验相应的窄峰模型。

## 4. 不使用已知 Binder 符号的判别规则

给定预选 $T,k$ 及 $n$ 个独立同分布的正交量样本，取式 (1) 的经验版本 $\widehat D$。定义
$$
 v_j=e^{j^2 k^2V_{\rm e}/2},\quad
 H(c)=\sum_{j=1}^3 |a_j(c)|v_j,\quad
 \epsilon_n=\sqrt{9.58/n}.
$$
每个余弦在 $[-1,1]$。由 Hoeffding 界，每个经验平均偏离真均值超过 $\epsilon_n$ 的概率不大于 $2e^{-n\epsilon_n^2/2}$；三项并界小于 $0.05$。同一事件对所有 $c$ 同时给出
$$
 D_*\ge \min_{-1\le c\le1}\{\widehat D(c)-\epsilon_n H(c)\}.
 \tag{2}
$$
式 (2) 右端严格为正才拒绝。无需先拟合或选取 $A$。这一误拒保证不依赖自旋模型的矩包围，只需原假设中的独立高斯背景与抽样条件。保证限于预选的单一温度、尺寸和频率，若看过样本再选频率需要留出验证集或校正多重检验。

[实现](../../code/src/ft_tc_crossing_scaling_blind.py)的独立入口如下。`q_values` 是 $q$ 单位的有符号读数或其绝对值，可传十进制字符串或包住真实读数的有向区间。`decision` 也可直接接收外部计算的三个经验余弦均值包围。接口只需读数、预选频率和温度。

~~~python
from ft_tc_crossing_scaling_blind import observe, decision

n, means = observe(q_values, ".5")
result = decision(n, means, ".5", ".16")
~~~

`result['lower']` 为同时置信下界的保守取值。`result['rms']` 对应均方根残差的下界。$|kq|>128$ 时程序以 $[-1,1]$ 包住该次每个余弦，不删除样本。式 (2) 的目标是分段二次式，在 $-1/2$ 和 0 处分段，并对系数区间按符号取下包围。每段用端点及区间内可能的顶点求最小值。输入区间太宽时可以得出无法决定的结果。

## 5. 用真实量子区间检验功效

[主运行](../../results/runs/2027-01-02-ft-tc-crossing/quadrature/blind.json)重新生成每组冷端的完整光场密度包围，逐条核对原记录；后续两个尺寸由[比较程序](../../code/src/ft_tc_crossing_scaling_turnback.py)同样处理。下面用理论包围只做功效计算，不把模型参数放入式 (2) 的判决。

在 $c=i/80$ 上，记 $W_c(q)=a_0+\sum a_j v_j\cos(j k q)$。按[同一正测度及半轴约定](finite-t-crossing-scaling-measure.md)，以 $l,u$ 分别表示阶梯下、上界。各格取
$$
 \int W_c\,d\mu
 \ \ge\ \int lW_c + \int (u-l)\min(W_c,0)
          - R_0 [H(c)-a_0(c)]_+ ,
$$
其中 $R_0$ 是全局遗漏质量。原格坐标 $z=\tau q$，若网格分母为 $d$，物理格宽为 $w=1/(d\tau)$。第一项格心平均的误差至多 $w^2 k^2\sum j^2|a_j|v_j/24$ 乘格质量，第二项用 Lipschitz 界 $w k\sum j|a_j|v_j/4$ 乘差质量。程序对每个格心的相位用三角递推，真实旋转保持欧氏长度，故只累加每步的区间误差。起始正弦余弦经半角缩小到 $|x|\le1/4$ 后用 26 阶 Taylor 式，余量至多 $4^{-27}/27!$。

网格点下界均为正，可除以总质量上界。真实 $D''(c)=2\mathbb E(1-X)\le4$，所以相邻两个 $c$ 的端点下界取较小者再扣 $1/(2\cdot80^2)$，足以控制整段。$H$ 在 $-1/2$ 两侧各自单调，故每段上界取两端较大者。以此求 $D_*$ 的下界和 $\rho=\min_c D(c)/H(c)$ 的正下界。取 $n=\lceil39/\rho^2\rceil$，有 $\rho>2\epsilon_n$。在前述同一概率至少 95% 的事件上，式 (2) 的下界严格为正。这给出备择下的检验功效（power）至少 95%。功效读数按精确经验平均计算，记录中 `slack` 为 $\rho-2\epsilon_n$ 的余量，可与输入和舍入误差比较。未知仪器噪声、温度漂移和耗散不在此保证内。

例如在有理参数组的 $T=0.16,\ N=350$，取 $k=0.5$，$D_*>0.16675$，任意理想三点反演的均方根残差大于 $0.5775$ 个 $q$ 单位。3,782 个独立读数是本检验的充分数。它解决的是**未知跳幅与权重的离散模型是否可行**。直接给 Binder 符号作置信区间需另用[分箱统计量](finite-t-crossing-scaling-samples.md)，两个样本数不能互换。

复核命令如下。原记录独立保存，第二个命令校验仓库内的第一份原记录。

~~~powershell
& 'D:\codex\quantum-optics-env\python.exe' -B code/src/ft_tc_crossing_scaling_blind.py --output tmp/measure-blind.json
& 'D:\codex\quantum-optics-env\python.exe' -B code/src/ft_tc_crossing_scaling_turnback.py --output tmp/measure-turnback.json
~~~
