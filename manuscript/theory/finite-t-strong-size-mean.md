# 固定共存耦合的两次变温，光子跳幅与潜热的联合误差

## 1　问题与读数

本页使用[主文件](finite-t-strong-size.md)中的周期量子 Dicke–Ising 链、完整振子与参数记号。取 $\omega=1$、$J=-0.2$、$\hbar=k_B=1$。每个目标站的热力学参考点为 $(T_*,g_*)$，共存入口升温时有序分支占优。欲估计的两个量是
$$
 P=M(g_*)x_*,\qquad Q=T_*x_*R_T(T_*,x_*).
$$
一次设定耦合，之后保持该实际值 $g$。在名义温度 $T_0-\tau$ 和 $T_0+\tau$ 两边分别取得**准确的平衡热平均**。以高温减低温记差，采用
$$
 \widehat P=\Delta\langle a^\dagger a\rangle/N,\qquad
 \widehat Q=\Delta U_N-[u_0(T_0+\tau)-u_0(T_0-\tau)] .
$$
$U_N=\langle H_N\rangle/N$，$u_0$ 是无限自旋链在零横场的内能密度。按[自旋背景与腔正交量关系](finite-t-deep-bound.md)，程序也给 $\widehat P$ 留出了 $1/N$ 的额外误差，兼容扣裸腔玻色背景或用二阶矩差。下面的充分条件**不含热平均的测量噪声**，不能用两次单次读出来替代。

- `exact` 在数学参考值 $T_0=T_*,g=g_*$ 上取两温，温度准确。
- `drift` 请求值取峰位输入框的中点，允许耦合绝对误差 $5\times10^{-13}$，两次测温各自允许 $e_T=2.5\times10^{-10}$。累加请求中点到真值的最远距离后，得到相对真实锚点的总偏差 $\delta_g,\delta_T$。扣背景时只用已知的请求温度，因此这一步的加性误差只需 $e_T$。

### 同一对温度达到 5% 的充分规模

[区间结果](../../results/runs/2027-01-01-ft-tc-strong/size_mean.json)按站点和校准模式分别选取 $\tau$。表中 $\tau$ 单位为 $10^{-6}$，$N_0$ 单位为 $10^{12}$，尺寸向上取整，适用于所有整数 $N\ge N_0$。两个物理量共享该行对应的同一对温度。

| $\Delta$ | 参考站 | 精确 $\tau$ | 精确 $N_0$ | 有偏差 $\tau$ | 有偏差 $N_0$ |
|---|---|---:|---:|---:|---:|
| .3985 | P | 1.261 | 1.16782 | 1.2805 | 1.18364 |
| .3985 | joint | .7486 | 1.18897 | .7486 | 1.19886 |
| .3985 | Q | .480 | 1.83772 | .480 | 1.84187 |
| .3995 | P | .3248 | 10.13950 | .3248 | 10.15152 |
| .3995 | joint | .209902 | 11.69137 | .209902 | 11.71435 |
| .3995 | Q | .1358 | 17.81324 | .1358 | 17.86419 |

在 .3985，折中站能以靠近 P 站的充分尺寸同时保留较大的两种信号。此表比较一套误差证明下的充分成本。尚不能认定 P 站与折中站谁在真实仪器中更经济。在 .3995，Q 站与折中站的 5% 潜热区间有重叠，逐站 5% 精度不自动保证三站均可排序。另见[从斜率推断潜热的抽样方案](finite-t-strong-size-slope.md)。

## 2　保证两温和所有割线都在目标一侧

记 $M_*=M(g_*)$，$d_M\ge|M(g)-M_*|$ 用[窗口页](finite-t-strong-size-bins.md)的解析界。对局部温带同时求
$$
 0<r\le R_T,\ R_T+xR_{xT}\le L ,
$$
即这两个函数各自介于 $r,L$。程序用 [Strong](../../code/src/ft_tc_strong_chart.py) 在 $T_*\pm10^{-5}$、$0\le x\le X$ 上做区间计算，复核 $b\le-R_{xx}\le B$ 的上下端，并复用对应真温度的远场余量 $\kappa$ 和斜率界 $L_f$。新站的远场依据见[全域衔接](../../results/runs/2027-01-01-ft-tc-strong/join9.json)。

有限系统每站自由能 $F_N$ 对 $\omega$ 和 $T$ 分别为凹函数。固定其余参数，
$$
 \partial_\omega F_N=\langle a^\dagger a\rangle/N,\qquad
 U_N=F_N-T\partial_TF_N .
$$
因此只要在读数两侧用割线夹导数即可。辅助调整 $\omega$ 时固定 $g,\Delta$，不同时改温度。频率和割线步长仅是证明参数，仪器不需要施加这些额外改变。

设 $h=\tau-\delta_T-d_M/r>0$。用 $s_i=0.96h$ 约束靠近共存的温度割线，$s=\lambda h$ 约束远离共存的割线，频率割线步长 $\eta=0.96hr/(M_*+d_M)$。取值都向内舍入。上、下限不对称的原因在于，$\widehat Q$ 的上界用热端向更热侧的斜率和冷端向更冷侧的斜率。两段都远离共存，可以取比 $\tau$ 更大的 $s$。下界则需两段都不跨界。

令
$$
 \begin{aligned}
 d &=\tau+\delta_T+\max(s_i,s),\qquad z_\omega=\eta(M_*+d_M),\\
 w_{\min}&=\min[(\tau-\delta_T-s_i)r,\ (\tau-\delta_T)r-z_\omega]-d_M,\\
 w_{\max}&=d_M+\max[dL,\ (\tau+\delta_T)L+z_\omega],\\
 w_f&=d_M+\max[dL_f,\ (\tau+\delta_T)L_f+z_\omega].
 \end{aligned}
$$
计算要求 $d\le10^{-5}$，$w_{\min}>0,\ \kappa-w_f>0$。这样 $D-D_*$ 对 $x$ 的导数在冷端介于 $w_{\min},w_{\max}$，在热端介于 $-w_{\max},-w_{\min}$。在 $x\ge X$ 有 $D\ge(\kappa-w_f)x$。冷端全域最小为零，热端全域最小位于移动后的 $x=x_*z$。令
$$
 e=\frac{2w_{\min}}{b x_*^2},\qquad
 E=\frac{2w_{\max}}{b x_*^2},\qquad
 f=\frac{2(\kappa-w_f)}{b x_*^2}.
$$
由[移动有序支的二阶展开](finite-t-strong-size.md)，$1\le z\le1+E/2$。沿温度割线更精细地有
$$
 x_*\le x_{\rm eq}(T)\le x_*+\frac{(T-T_*)L+d_M}{b x_*} .
$$
因为 $D_*'(x)\ge b x_*(x-x_*)$ 对 $x\ge x_*$ 成立，在真实驻点它由扰动导数抵消。沿频率割线可在分子再加 $|\omega-1|(M_*+d_M)$。

## 3　显式扣除竞争态对积分上界的贡献

写 $a=Nb x_*^3/(2T)$，$V=2D/(b x_*^3)$，$v^2=u=x/x_*$，$\chi=B/b$。要求
$$
 N\ge 10^6,\quad a\ge a_0=2000,\qquad ae=Nx_*w_{\min}/T\ge4
$$
在所有相关位置成立。对 $K=\sqrt a\int_{\mathbb R} e^{-a(V-\min V)}dv$ 求公共上下界。引入主文第 3 节的高斯尾上界 $H$。由于反射对称，上界先在正半轴计算。

- $u\le0.03$ 时，冷端 $V\ge0.97^2 u$，热端 $V-\min V\ge(0.97^2-E)u+e$。
- $0.93\le u\le U$ 时，冷端 $V\ge u(u-1)^2+0.93e$，热端 $V-\min V\ge u(u-z)^2$。换元 $dv=du/(2\sqrt u)$。
- 两段合并，冷端上界为 $\sqrt\pi[1/0.97+e^{-4(0.93)}/0.93]/2$，热端为 $\sqrt\pi[e^{-4}/\sqrt{0.97^2-E}+1/0.93]/2$，取较大者。指数项计入已被压低的另一相。逐个区间都假定其竞争态仍有完整权重会使界变宽。
- $0.03\le u\le0.5$ 时用 $V-\min V\ge u/4$。$0.5\le u\le0.93$ 时用 $(1-u)^2/2$，积分元至多为 $du/\sqrt2$。加上远场，另付
$$
 2H(\sqrt{0.03a_0/4})+H(0.07\sqrt{a_0/2})+H(\sqrt{a_0 f U})/\sqrt f .
$$
正半轴结果乘 2 得 $K_+$。

下界只用稳定极小附近。冷端取 $|\sqrt a\,v|\le2$，用 $V\le(\chi+E)v^2$。热端取 $|\sqrt a(u-z)|\le2$ 的两个区间，令 $u_b=1+E/2+2/\sqrt{a_0}<U$。由 $V-\min V\le(\chi u_b+E)(u-z)^2$，取
$$
 k_c=\sqrt{\chi+E},\quad k_h=\sqrt{\chi u_b+E},\qquad
 K_-=\min\left[\frac{\sqrt\pi-2H(2k_c)}{k_c},
 \frac{\sqrt\pi-2H(2k_h)}{k_h\sqrt{u_b}}\right].
$$

记 $F_\infty=f(T,0)+\min D$。恢复坐标变化的常数后，按主文第 2 节，
$$
 \frac{\sqrt{2/\pi}}{4g x_*\sqrt b}\frac{T}{\sqrt\omega}\,C_0 K_-
 \le\mathcal Z_N e^{N F_\infty/T}\le
 \frac{\sqrt{2/\pi}}{4g x_*\sqrt b}\frac{T}{\sqrt\omega}\,C_s e^{\omega/(2T)}K_+ .
$$
$C_0=(\omega/T)/(1-e^{-\omega/T})$，$C_s=1+10^{-20}$。包围所有相关点得到 $\mathcal I_-,\mathcal I_+$。因同一实际耦合保持不变，最前一因子在比值中严格相消。取 $B_0\ge T_{\max}\log(\mathcal I_+/\mathcal I_-)$，对数上端用 $0.01$ 为单位向上包围。则 $\widetilde F_N=F_N+(T/N)\log\mathcal I_-$ 满足
$$
 F_\infty-B_0/N\le\widetilde F_N\le F_\infty .
$$
增加的项是温度的线性函数，对频率导数和内能均无影响。每条割线只需支付一次 $B_0/N$ 的自由能误差。

## 4　联合条件如何求出

令 $p_B=B_0/(N\eta)$。冷端光子密度在 $[0,p_B]$，热端无限链频率导数为 $M(g)x_{\rm eq}$。对频率割线平均，位移增量中的频率项变成 $z_\omega/2$，从而
$$
 \widehat P-P\in
 [-x_*d_M-2p_B-1/N,\quad
 x_*d_M+(M_*+d_M)\frac{(\tau+\delta_T)L+d_M+z_\omega/2}{b x_*}
 +p_B+1/N].
$$

热端有 $\partial_T\min D=-x_{\rm eq}R_T(T,x_{\rm eq})$。定义
$$
 y_b=x_*+\frac{dL+d_M}{b x_*},\qquad
 y_a=x_*+\frac{(\tau+\delta_T+s/2)L+d_M}{b x_*}.
$$
在 $[x_*,y_b]$ 上重算 $[R_T]$。上界使用远离共存的平均位置 $y_a$，下界只用 $x_*$。热端在实际读数点的最小势不低于 $-[(\tau+\delta_T)L+d_M]y_b$，所以扣除自旋背景前的有序分支贡献夹在
$$
 \mathcal Q=[-((\tau+\delta_T)L+d_M)y_b,0]
 +(T_*+\tau+[-\delta_T,\delta_T])[x_*,y_a][R_T].
$$
设 $c_0=\sup du_0/dT$，由[零场二态转移矩阵](finite-t-deep-bound.md)直接计算。对 $s'$ 长的单侧割线，两端自旋背景的斜率平均误差至多为 $s' c_0 T_{\max}/T_{\min}$。定义
$$
 L(s')=s' c_0 T_{\max}/T_{\min}
       +\frac{2B_0}{N}(1+T_{\max}/s').
$$
于是
$$
 \widehat Q\in\mathcal Q+[-L(s_i),L(s)]+[-2e_Tc_0,2e_Tc_0].
$$
若保留原始能量差，最后一项应换为 $2(\tau+[-e_T,e_T])[du_0/dT]$。结果中的 `raw_U` 记录这种情况。正式筛选只使用扣背景量。

[程序](../../code/src/ft_tc_strong_size_mean.py)对每组 $\tau,\lambda$ 先检查热带、远场与积分条件，再从 $P,Q$ 的两端各自扣掉所有与 $N$ 无关的误差。四处剩余容差均为正时，用对应的 $1/N$ 系数除以剩余容差，取四个整数上界和积分最低尺寸的最大者。最后代入复查两项相对误差都严格低于 5%。各固定设计随后只剩 $1/N$ 误差，故同样覆盖更大整数。

`times` 与 `fractions` 为首轮网格。另以当前最好项为中心，两次分别按 $\tau$ 的 6%、1.5% 和 $\lambda$ 的 0.08、0.02 取左右各三点。`grid_N` 和 `refined` 中空值表示该组合未得充分条件。`coarse` 与 `best` 都保留。细化后的较小结果只表示在这些离散选项中改进，不保证连续最优。命令和测试见[主文件第 5 节](finite-t-strong-size.md)。
