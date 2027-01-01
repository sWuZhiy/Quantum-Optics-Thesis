# 低纵场三临界交点的全场邻域、重入宽度与潜热相消

这里把[变阶线与折返相交](finite-t-scaleup-field-turn.md)的孤立点结果推广到一个给出数值半径的邻域，再用相同的无限链求解器检查固定耦合的冷热两根。最小温窗另有[完整有限量子热迹验证](finite-t-crossing-scaling-quantum.md)。脚本、输入和复算顺序见[本次记录](../../results/runs/2027-01-02-ft-tc-crossing/scaling/README.md)。

## 1. 几何问题

取 $\hbar=k_B=\omega=1$，$J=-1/5$，周期边界，$X_i,Z_i$ 表示泡利矩阵。平衡哈密顿量为
$$
 H_N=a^\dagger a+J\sum_iZ_iZ_{i+1}
     +\frac{\Delta}{2}\sum_iZ_i
     +\frac{g}{\sqrt N}(a+a^\dagger)\sum_iX_i .
$$
用 $h=4g\varphi$ 表示实腔位移产生的横场，$x=h^2$。$f(T,h)$ 是将耦合项换成 $(h/2)\sum_iX_i$ 后自旋链的无限体积每站自由能，省略固定纵场。沿用[全场判据](finite-t-strong-peaks.md)，记
$$
 R(T,\Delta,x)=\frac{f(T,0)-f(T,\sqrt{x})}{x}
     =\alpha-Fx-Cx^2+R_3x^3+\cdots,\qquad
 M(T,\Delta)=\max_{x\ge0}R(T,\Delta,x).
$$
$\alpha=-a_2,\ F=a_4,\ C=a_6$。位移自由能差为 $x[1/(16g^2)-R]$，因此 $g_c=1/(4\sqrt M)$。若最大值在 $x_c>0$ 处取到，正常态与非零位移态共存，光子密度跳幅和相对于正常支的有向潜热为
$$
 P=x_cM,\qquad Q=T x_c M_T .
$$
$Q<0$ 表示加热时从超辐射支退出，实际吸收量为 $-Q$。

以 $(T_*,\Delta_*)$ 表示 $F=\alpha_T=0$ 的[已隔离根](../../results/runs/2027-01-01-ft-tc-scaleup/field/fold.json)，约为 $(0.2138987650,0.0448192072)$。在每个附近纵场记 $T_c$ 为 $F=0$ 的变阶温度，$T_m$ 为 $M_T=0$ 的折返温度。两个条件联合成立才是这里的交点。

## 2. 如何给无限链的 Taylor 系数和余项赋数值范围

### 2.1 复参数圆盘

用 $\beta_0=4.6751088067,\ \Delta_0=0.0448192072$ 为展开中心。令
$$
 |\beta-\beta_0|\le0.04,\quad |\Delta-\Delta_0|\le0.003,\quad
 |x|\le0.033 .
$$
在[连续虚时转移核](finite-t-global-schur.md)中先除去全向下基准 $e^{\beta(0.2+\Delta/2)}$。单站轨迹有偶数个翻转，虚时按 $[0,1]$ 归一化。两常轨迹之间的矩阵为
$$
 A=\begin{pmatrix}1&w\\ w&v\end{pmatrix},\qquad
 w=e^{-\beta(0.4+\Delta/2)},\quad v=e^{-\beta\Delta}.
$$
在中心处主根记作 $l$，谱隙为 $\gamma$。令 $b_{\max}=\beta_0+0.04$，$m=\cosh(b_{\max}\sqrt{0.033}/2)-1$。每条有 $2j$ 个翻转的轨迹分给每端的场权模至多 $(b_{\max}\sqrt{0.033}/2)^j$。对角传播相对于全下基准的指数实部非正，故动路径块的希尔伯特–施密特范数不超过 $2m$。

还需控制两常路径与动路径的交叉块。令 $a,z,d$ 分别是 $\Re[\beta(0.4+\Delta/2)]$、$\Re(\beta\Delta)$、$\Re[\beta(0.4-\Delta/2)]$ 的正下界。与向下常路径相邻时，一条朝上时间比例为 $u$ 的轨迹的传播模至多 $e^{-au}$。与向上常路径相邻时至多 $e^{-z-d(1-u)}$。在无场权的有序单纯形上固定 $2j$ 次翻转，两种初态分别给出 $\operatorname{Beta}(j,j+1)$ 和 $\operatorname{Beta}(j+1,j)$ 的时间比例分布。等权平均是 $\operatorname{Beta}(j,j)$。其密度正比于 $[u(1-u)]^{j-1}$，关于 $1/2$ 对称并向中心集中。对任意凸函数，将 $u$ 和 $1-u$ 的函数值先平均后，所得函数随 $|u-1/2|$ 不减，故其平均值不超过均匀分布下的值。对两个传播因子的平方分别应用此界，并将指数积分上限延至无穷，交叉块的平方范数至多
$$
 2m\left(\frac1{2a}+\frac{e^{-2z}}{2d}\right).
$$

[计算](../../code/src/ft_tc_crossing_scaling_chart.py)取主根圆半径 $r=0.16$，检查 $2r<\gamma$、$l-r>2m$。在 $|\lambda|\ge l-r$，消去动路径得到相对展开中心矩阵的有效扰动上界
$$
 q=\sup\|A-A_0\|_{\rm bound}
   +\frac{m(1/a+e^{-2z}/d)}{l-r-2m}<0.132<r .
$$
首项用 $|\delta w|+|\delta v|$ 及 $|e^\xi-1|\le e^{|\xi|}-1$。由中心矩阵实对称，圆周上预解算子范数为 $1/r$。沿参数缩回中心和零场，上界不变，因而圆内始终只有一个简单本征值。轨迹级数按平方核范数局部一致收敛，主根和其对数在复邻域解析。由翻转总数为偶数，主根关于 $h$ 是偶函数。比较同一 $\beta,\Delta$ 下的 $x$ 与 0，沿圆盘内线段积分对数导数得
$$
 |f(T,h)-f(T,0)|\le\frac{2r}{(l-r)(\beta_0-0.04)}<0.08 .
$$
上述区间验算见 [chart.json](../../results/runs/2027-01-02-ft-tc-crossing/scaling/chart.json) 中的 disk。

### 2.2 两条周期环给出真正的无限链系数

在原实场下，连续转移核正半定。除两条常轨迹以外的压缩块有范数和平方核范数 $O(x)$。由极小极大原理，第三及以下本征值逐个不大于动块对应本征值，故其 $n$ 次幂之和为 $O(x^n)$。这里也可把 $O(x)$ 的谱范数界用于前 $n-2$ 个因子，剩余平方和用动块的平方核范数平方控制。因此长度 7 和 8 的周期迹在 $x^6$ 以内恰好等于两个非零根的幂和。等式在实参数的开邻域成立，故也可对 $\beta,\Delta$ 求导。

[整数幂程序](../../code/src/ft_tc_crossing_scaling_rings.py)将 $-H_{\rm spin}$ 的对角中心项通分，记分母为 $D$，横场经幺正变换换号。对
$$
 D\,\mathrm{diag}[-H_{\rm spin}(0,\Delta_0)]
       -u\sum_i Z_i+v\sum_i X_i
$$
递推整数矩阵幂，取迹后每个 $u^j v^{2k}$ 的系数再除以 $D^{p-j-2k}2^{j+2k}$，得到物理变量 $(\Delta-\Delta_0)^j h^{2k}$ 在第 $p$ 次幂上的系数。乘上 $[\delta\beta^i]\beta^p/p!=\beta_0^{p-i}/[(p-i)!i!]$。当 $|\delta\beta|,|\Delta-\Delta_0|,|h|$ 均不超过 $1/5$ 时，$\|\beta H_{\rm spin}\|_\infty<17$。截到 $p=160$ 后，保留 $i+j\le12,\ k\le6$ 的每个系数尾和不超过 $2^{n+1}17^{161}5^{24}/161!<10^{-60}$。逐幂向下舍入的损失按项数统一向上补回。

按零场主根归一化，两根初值为 $1,\rho$。在每阶 $k=1,\ldots,6$，把已知低阶项从长度 $n$ 的幂迹中扣掉，再除以 $n$，得到 $p_k+\rho^{n-1}q_k$。用 $n=7,8$ 消去次根系数 $q_k$。对主根取对数再除以 $\beta x$ 就得到 $R$ 至 $x^5$。整个消项在总次数 12 的双变量 Taylor 代数内完成。[交点核对](../../results/runs/2027-01-02-ft-tc-crossing/scaling/region.json)逐项与已有解析计算的共同系数取交集。有限环在这里是系数恒等式的工具。

### 2.3 三个方向的余量

记三轴复半径为 $r_\beta,r_\Delta,r_x$，$y=\max(|\delta\beta|/r_\beta,|\Delta-\Delta_0|/r_\Delta)$。在 $R$ 的 $x^k$ 系数上求 $\beta,\Delta$ 的 $p,q$ 阶偏导，丢弃的总次数 $m\ge13$ 的贡献不超过
$$
 \frac{0.08}{r_x^{k+1}r_\beta^p r_\Delta^q}
 \,2\cdot14^{p+q+1}y^{13-p-q}.
$$
每阶至多 $m+1$ 项，导数带来至多 $m^{p+q}$，几何比按 $y\le1/4$ 检查。对丢弃的 $k\ge6$ 整体，在实际 $\beta,\Delta$ 处各保留一半复圆半径，Cauchy 估计再给 $j$ 阶 $x$ 导数余量
$$
 \frac{2(6)_{\underline j}\,p!q!\,0.08}
 {r_x^{j+1}(r_\beta/2)^p(r_\Delta/2)^q}
 \left(\frac{x}{r_x}\right)^{6-j},
 \quad j\le2,\quad x/r_x\le1/4.
$$
$(6)_{\underline j}$ 是下降阶乘。两项分别计入[区间求值](../../code/src/ft_tc_crossing_scaling.py)。温度导数由 $\partial_T=-\beta^2\partial_\beta$ 变换。

## 3. 指明半径的全局判据

[邻域验证程序](../../code/src/ft_tc_crossing_scaling_region.py)在
$$
 |T-T_*|\le10^{-5},\qquad |\Delta-\Delta_*|\le10^{-5}
$$
上统一检查横场。$0\le x\le0.0007$ 上有 $R_{xx}<-0.334$ 且右端 $R_x<0$。更大场沿用[三段开链矩的舒尔补](finite-t-global-schur.md)，以新算的 $F$ 区间收紧行列式 $x^2$ 系数，在 $0.0007\le x\le0.54$ 上直接证明 $R<\alpha$，远于此处由横场算符范数接续。于是 $F\ge0$ 时 $M=\alpha$，$F<0$ 时唯一内点 $R_x(T,x_c)=0$ 决定全局相界。内点先用 $x_c=F/R_{xx}(\xi)$ 定位，再作区间牛顿收缩。

令 $u=T-T_c(\Delta)$，$A(\Delta)=\alpha_T(T_c,\Delta)$。$F_T>0$ 和温区端点异号给唯一 $T_c$。以下各量依其所在截面求值
$$
 T_c'=-\frac{F_\Delta}{F_T},\qquad A'=\alpha_{T\Delta}+\alpha_{TT} T_c',
 \qquad b=\frac{F_T}{2C}.
$$
在一级侧以隐式函数对 $R_x=0$ 求导，得
$$
 M_T=R_T,\qquad
 M_{TT}=R_{TT}-R_{Tx}^2/R_{xx},\qquad
 M_{T\Delta}=R_{T\Delta}-R_{Tx}R_{x\Delta}/R_{xx}.
$$
连续侧的 $M_{TT}$ 为 $\alpha_{TT}$。两侧 $M_T$ 在 $F=0$ 接合。令 $B_\pm$ 表示各侧的 $-M_{TT}$，负号下标为一级侧。全盒内
$$
 1.278<A'<1.305,\qquad
 2.836<B_-<2.876,\qquad
 12.006<B_+<12.021 .
$$
在变阶点取单侧值时 $B_- = B_+-F_T^2/(2C)$。以下记星号表示在交点代入。

取内部纵场 $|\delta|=|\Delta-\Delta_*|\le5\times10^{-6}$。$T_c$ 到温盒任一边缘的距离至少为
$h=10^{-5}-5\times10^{-6}\sup |T_c'|$。由 $|A|\le5\times10^{-6}\sup A'$ 及两侧同向凹性，两个边缘均满足
$$
 M(T_c)-M(T_{\rm edge})
 \ge h\left[\frac{h}{2}\inf B_- -5\times10^{-6}\sup A'\right]
 >1.83\times10^{-11}.
$$
这里 $M_T$ 连续且严格下降，故温盒内存在唯一折返 $T_m$。写 $g_{\rm tc}=g_c(T_c),\ g_m=g_c(T_m)$，$g_e$ 为温盒两个边缘起始耦合的较小者。于是对这个内部纵场区间有以下完整分类，均只涉及所给温盒。

| 固定耦合 | 加热时的起始边界 |
|---|---|
| $g<g_m$ | 全部正常 |
| $g=g_m$ | 只接触相界。若 $\delta<0$，此点 $P>0,\ Q=0$ |
| $g_m<g<g_{\rm tc}$ | $\delta<0$ 两次一级，入口 $Q>0$、出口 $Q<0$。$\delta>0$ 两次连续 |
| $g=g_{\rm tc}$ | $\delta<0$ 先一级进入再于三临界点退出。$\delta>0$ 先于三临界点进入再连续退出。$\delta=0$ 只有接触 |
| $g_{\rm tc}<g<g_e$ | 一级进入，连续退出 |

取同一侧上 $-M_{TT}$ 的上下界 $B_{\max},B_{\min}$。对 $M-M(T_c)$ 作二次上下比较，峰高介于 $A^2/(2B_{\max})$ 与 $A^2/(2B_{\min})$。下比较抛物线的顶点仍在温盒内，这由上面的边缘间隙保证。再乘 $|dg_c/dM|=1/(8 M^{3/2})$ 的区间并使用 $A/\delta$ 的导数界，得到
$$
 \frac{g_{\rm tc}-g_m}{\delta^2}\in
 \begin{cases}
 [0.177715,0.187619],&-5\times10^{-6}\le\delta<0,\\
 [0.042518,0.044324],&0<\delta\le5\times10^{-6}.
 \end{cases}
$$
等量正负偏移的两次一级窗严格宽于两次连续窗的四倍。这里对比的是**耦合宽度**。下文的重入温宽是固定耦合后两根的温度间距。

## 4. 混合阶数的标度交叉

令 $z\downarrow0$，取固定实数 $\ell,\gamma$，在每个截面上一次设定
$$
 \Delta=\Delta_*+\ell z,\qquad
 g=g_{\rm tc}(\Delta)+\gamma z^2,\qquad
 v=(T-T_c(\Delta))/z .
$$
化为 $M=1/(16g^2)$ 后，在有界 $v$ 上以 $z^2$ 除去公共量级，得到
$$
 \frac12 B_{\pm,*}v^2-A'_*\ell v-\frac{2\alpha_*}{g_*}\gamma=O(z).
$$
取根时 $v<0$ 用 $B_{-,*}$，$v>0$ 用 $B_{+,*}$。对单根可去掉右端以求极限。$\gamma>0$ 时取负支较小根和正支较大根，分别为
$$
 v_{\rm in}=\frac{w-\sqrt{w^2+4 B_{-,*}\alpha_*\gamma/g_*}}{B_{-,*}},
 \quad
 v_{\rm out}=\frac{w+\sqrt{w^2+4 B_{+,*}\alpha_*\gamma/g_*}}{B_{+,*}},
 \qquad w=A'_*\ell .
$$
$\gamma<0$ 时应在 $\ell$ 对应的同侧取两根，判别式须为正。判别式为零时领先方程不足以决定任一有限 $z$ 的根数。$\gamma=0,\ell\ne0$ 时一根恰为零。对重入温宽 $W$ 及任一非零一级根得到
$$
 \frac Wz\to v_{\rm out}-v_{\rm in},\qquad
 \frac Pz\to-\alpha_* b_*v,\qquad
 \frac Q{z^2}\to -T_* b_*v(w-B_{-,*}v).
$$
连续根及变阶根的 $P,Q$ 都是零。

[逐根求解](../../code/src/ft_tc_crossing_scaling_sections.py)用第三节的真实全场 $M$，先隔离 $T_m$，以峰高和曲率界确定各侧括区，再用单调性和区间牛顿法求两根。标度公式仅在出根后作比较。[数据](../../results/runs/2027-01-02-ft-tc-crossing/scaling/sections.json)覆盖四种 $z$ 和九种 $(\ell,\gamma)$ 组合。$z=10^{-12}$ 时，表内七项归一量相对极限的最大**绝对**偏差小于 $4.4\times10^{-10}$。下表列较大步长 $z=10^{-6}$ 的代表值，保留近似位数。

| $\ell$ | $\gamma$ | 升温次序 | $W/z$ | $P_{\rm in}/z$ | $Q_{\rm in}/z^2$ |
|---:|---:|---|---:|---:|---:|
| $-3$ | $-1$ | 一级、一级 | 1.69826 | 3.79127 | 5.75195 |
| $-3$ | $1$ | 一级、连续 | 3.36357 | 5.28928 | 16.26196 |
| 0 | $1$ | 一级、连续 | 1.57432 | 1.81885 | 3.43925 |
| $3$ | $1$ | 一级、连续 | 1.29501 | 0.62548 | 1.92300 |
| $3$ | $-0.25$ | 连续、连续 | 0.38715 | 0 | 0 |

单独取 $\Delta=\Delta_*,\ t=T_*-s$。写 $x_c=b s+e s^2+O(s^3)$ 和 $M_3=M_{TTT,-}$，得
$$
 e=\frac{-F_{TT}/2+2C_T b+3R_3 b^2}{2C},\qquad
 M_3=\alpha_{TTT}+3b F_{TT}-6b^2C_T-6b^3 R_3 .
$$
前式逐阶解 $R_x=0$，后式把 $x_c$ 代入 $M=R$，含 $e$ 的项由驻点条件消去。于是
$$
 \frac{Q}{P^2}=\frac{T_* B_{-,*}}{\alpha_*^2 b_*}
 \left[1+\left(\frac{M_3}{2B_{-,*}}-\frac1{T_*}-\frac e{b_*}\right)s+O(s^2)\right].
$$
常数项约 $1.0396078043$，线性项系数约 $0.48189647$。程序对 $s=10^{-6},10^{-7},\ldots,10^{-12}$ 的直接共存解同时核对这两项。

## 5. 怎样让领先潜热再次消去

令 $t=T_c(\Delta_s)-s$，每个 $s>0$ 都在其自身纵场上取一级点。写
$$
 \Delta_s=\Delta_*+\eta_1s+\eta_2s^2+\eta_3s^3,\qquad
 G(s,\Delta)=M_T(T_c(\Delta)-s,\Delta).
$$
这里的温度偏导始终保持 $\Delta,g$ 不变。沿变阶线以撇号求全导数，记 $B=B_{-,*}$。将 $G$ 在交点展开得
$$
 G(s,\Delta_s)
 =(A'_*\eta_1+B)s
 +\left(A'_*\eta_2+\tfrac12 A''_*\eta_1^2+B'_{-,*}\eta_1+\tfrac12 M_3\right)s^2+O(s^3).
$$
其中
$$
 \begin{aligned}
 T_c''&=-[F_{\Delta\Delta}+2F_{T\Delta}T_c'+F_{TT}(T_c')^2]/F_T,\\
 A''&=\alpha_{T\Delta\Delta}+2\alpha_{TT\Delta}T_c'
 +\alpha_{TTT}(T_c')^2+\alpha_{TT}T_c'',\\
 B_-'&=-\alpha_{TT\Delta}-\alpha_{TTT}T_c'
 -2b(F_{T\Delta}+F_{TT}T_c')+2b^2(C_\Delta+C_T T_c').
 \end{aligned}
$$
取 $\eta_1=-B/A'_*\simeq-2.21103778$ 后，**余下项的符号决定指定温点是入口还是出口**。单靠这条切线会落在加热出口，若想取得 $G\sim B s^2$，还须补偿二阶。

[程序](../../code/src/ft_tc_crossing_scaling_tuned.py)另作形式幂级数消元。每个 $k=1,2,3$，先暂置 $[s^k]T_c=0$，用 $[s^k]R_x(T_c,\Delta_s,0)/F_T$ 得到该阶温度系数，再暂置 $[s^k]x_c=0$，用 $[s^k]R_x(T_c-s,\Delta_s,x_c)/(2C)$ 得到该阶位移系数。将这两条级数代入 $-\beta^2R_\beta$。由 $G_\Delta(0,\Delta_*)=A'_*\ne0$，在 $\eta_k$ 上每升一阶，新增项总是 $A'_*\eta_k$。计算三次项时只需额外求 $\alpha$ 的四阶混合偏导，用第 2 节同一余量。手推的二次系数与形式消元逐阶取交集。

取相同的 $\eta_1$，得以下实际模型的四条路径。表中列出 $M_T(t)\sim d_p s^p$。显示值只供阅读，精调时须用[完整系数](../../results/runs/2027-01-02-ft-tc-crossing/scaling/tuned.json)或重新解原方程，舍入到表中位数会破坏相消。

| $\eta_2$ | $\eta_3$ | $p$ | $d_p$ | 指定温点 |
|---:|---:|---:|---:|---|
| 0 | 0 | 2 | $-29.00448510$ | 出口 |
| 24.66575276 | 0 | 2 | $+2.85597089$ | 入口 |
| 22.45471499 | 0 | 3 | $-957.83475661$ | 出口 |
| 22.45471499 | 743.74829964 | 3 | $+2.85597089$ | 入口 |

### 两根越靠越近时，如何避免两个自由能相减

固定 $g=g_c(t,\Delta_s)$，在 $t$ 向 $M_T(t)$ 的符号方向延伸 $3|M_T(t)|/2$，实际区间验得整段仍有 $F<0$ 且 $-M_{TT}>2$。在这段内以 $[B_l,B_h]$ 包围 $-M_{TT}$，导数和函数的中值定理分别给
$$
 T_m-t\in M_T(t)/[B_l,B_h],\qquad
 T_{\rm other}-t\in 2M_T(t)/[B_l,B_h].
$$
后一式还需根存在。由严格凹性，沿指定方向 $M$ 先增大，至所取线段末端必已低于 $M(t)$。峰高落在 $M_T(t)^2/(2[B_l,B_h])$ 内。这样即使单个 $M$ 的外包宽度大于峰高，仍能确认两个不同的根及耦合余量。以退化前的非零 $s$，只按多项式设定 $\Delta_s$，$T_c,x_c,M_T$ 全部从双变量响应重算。四条路径共核 24 个温点，另有 3 个二次补偿点把 $\Delta_s,g$ 都固定为有理数后再次独立括根。

由此得到
$$
 \begin{aligned}
 P&\sim \alpha_* b_*s,\qquad Q\sim T_* b_* d_p s^{p+1},\\
 W&\sim 2|d_p|s^p/B,\qquad
 g-g_m\sim \frac{g_*d_p^2}{4\alpha_* B}\,s^{2p}.
 \end{aligned}
$$
每条路径两端的潜热首项大小相同、符号相反。二阶补偿入口对应 $W\sim2s^2$、$g-g_m\sim0.892835s^4$。这说明调参残差在耦合方向比在温度方向更敏感。按[小斜率两温均值协议](finite-t-scaleup-dyn-tangent.md)，固定无量纲读出质量时 $N\propto s^{-(2p+1)}$，正向补偿给出五次和七次两种增长。这里变化的是接近同一折返线的路径，没有改变自旋链的局域相互作用。实际有限 $N$ 能否将先后两次信号读出，还要按测量定义核算量子涨落。
