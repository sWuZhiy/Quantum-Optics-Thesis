# 较低纵场的连续温度覆盖、唯一热四次根与高温退出

## 1. 先说明哪些问题在这里已经解决

取 $\hbar=k_B=\omega=1$，$J=-0.2$，$d=\Delta$，周期链采用泡利矩阵。研究对象是单模腔的平衡热力学极限，模型为
$$
 H_N=a^\dagger a+J\sum_i\sigma_i^z\sigma_{i+1}^z+
 \frac d2\sum_i\sigma_i^z+\frac{g}{\sqrt N}(a+a^\dagger)\sum_i\sigma_i^x .
$$
设 $h=4g\varphi$，$\varphi$ 为实腔位移，$x=h^2$，自旋链的横场项为 $(h/2)\sum_i\sigma_i^x$。以 $f(T,h)$ 表示无限链每站自旋自由能，写
$$
 R(T,x)=\frac{f(T,0)-f(T,h)}{x}=\alpha(T)-F(T)x-a_6(T)x^2+O(x^3),
 \qquad F=a_4,\quad \alpha=-a_2 .
$$
在 $x=0$ 用 $R(T,0)=\alpha(T)$ 连续延拓，定义 $M(T)=\sup_{x\ge0}R(T,x)$。对 $g>0$，取 $A_g=1/(16g^2)$，相对正常态的自由能差是 $D=x[A_g-R(T,x)]$。因此从正常态进入超辐射相的全局起始耦合为 $g_c=1/(4\sqrt M)$。横场算符每站范数为 $1/2$，故 $R(T,x)\le1/(2\sqrt x)$。当 $F<0$ 时，正的小 $x$ 已使 $R>\alpha$，最大值必在有限正场达到。相界有非零位移与正常态等能，但仅凭符号不能确定非零最优解的位置和个数。$g=0$ 时自旋与腔解耦，平衡腔位移恒为零。

下表取自[连续温带计算](../../results/runs/2027-01-01-ft-tc-strong/window.json)，小数为区间内代表值的舍入。$T_*$ 是 $F$ 的唯一正温根，$g_*=g_c(T_*)$。$(T_m,g_m)$ 是高温连续相界的最低点。最后一列在 $g=g_*$ 固定时计算。

| $d$ | $T_*$ | $g_*$ | $T_m$ | $g_m$ | 高温退出 $T_{\rm out}(g_*)$ |
|---|---:|---:|---:|---:|---:|
| .3985 | .158565897321 | .547141790477 | .291660342823 | .544552413334 | .361396671772 |
| .3995 | .149543503243 | .547454345519 | .291632919857 | .544803779942 | .362288509056 |

对每一个固定 $d$，这里给出以下三个结果。

1. 在 $0\le T<T_*$ 全段 $F<0$。在 $T_*$ 有 $F_T>0,\ a_6>0$，在 $T>T_*$ 全段 $F>0$。较高纵场上曾有的另一个低温四次根，在这两个截面均已消失。
2. 对所有 $T\ge T_*$、所有 $x>0$ 严格有 $R(T,x)<\alpha(T)$。因此 $M=\alpha$，零场判据在此温区就是全局起始边界。这也排除了 $T_*$ 处非零位移并列。
3. 在 $0.06\le T<T_*$，给出下面的远场比较。对 $x\ge X$，严格有 $R(T,x)<A(T)$。[内区计算](finite-t-strong-peaks.md#3-如何把三段温度接起来)另行证明 $[0,X)$ 内有比 $A$ 更大的响应，二者合用才能限定全局最优场。$T<0.06$ 的非零场由[冷段全局验证](finite-t-strong-cold.md)处理。

| $d$ | $X$ | $T_s$ | $s$ | $\eta$ |
|---|---:|---:|---:|---:|
| .3985 | .006 | .15 | .004 | .000038 |
| .3995 | .00325 | .142 | .0016 | .0000152 |

比较值取
$$
 A(T)=\begin{cases}
 \alpha+s(-F-\eta),&0.06\le T\le T_s,\\
 \alpha,&T_s<T<T_* .
 \end{cases}
$$
在 $T_s$ 两种比较均通过。选择第一行的理由是，负四次区有些远场仍比原点更有利。用 $s$ 作试探 $x$，则 $R(T,s)-A(T)=s(\eta-a_6s+\cdots)$，线性项恰好消去，内区能直接检验这个较小的差值。相界本身没有在 $T_s$ 处作任何分段近似。

## 2. 升温时进入和退出分别发生在哪里

零场响应 $\alpha$ 在 $0<T<T_m$ 上严格增加，在 $T>T_m$ 上严格减少。$\alpha''(T_m)<0$。因此在 $T\ge T_*$ 的已验收全局段，$g_c$ 先降后升。取 $g\ge0$。

| 固定耦合 | 在 $T\ge T_*$ 上升温所见 |
|---|---|
| $g<g_m$ | 全段正常 |
| $g=g_m$ | 只在 $T_m$ 碰到连续边界，平衡位移始终为零 |
| $g_m<g<g_*$ | 在 $(T_*,T_m)$ 连续进入超辐射相，在 $T>T_m$ 唯一地连续退出 |
| $g=g_*$ | 在 $T_*$ 从零位移开始，随后出现超辐射，最后在表中 $T_{\rm out}$ 退出 |
| $g>g_*$ | 在 $T_*$ 已有超辐射，随后仅有一次正常态边界，即高温退出 |

当 $g$ 很大时，退出仍存在，因为 $\alpha(T)\sim 1/(8T)$。在任何有限正 $g$ 下 $\alpha(T)$ 终会小于 $A_g$。连续性的理由是，在边界处所有正 $x$ 都有 $D>0$，唯一的平衡 $x$ 为零。上面的横场范数界使边界附近的全部最小点落在同一有界区间。若从有序侧逼近时位移仍与零相隔有限距离，就能抽出一列趋于边界处的正最小点，与唯一性矛盾。此表区分的是正常态和非零腔位移，未排查不同非零位移之间的一切相变。

要把表中前四行接到 $T=0$，需要额外用到[三段衔接](../../results/runs/2027-01-01-ft-tc-strong/join9.json)。由[共存支的导数](finite-t-strong-peaks.md)，在 $[.06,T_*]$ 上 $M$ 严格上升至 $M(T_*)=\alpha(T_*)$。更低温的[全局上界](finite-t-strong-cold.md)又小于该共存支内部光子跳幅峰处的 $M$。因此 $0\le T<T_*$ 恒有 $g_c(T)>g_*$，从零温开始取 $g\le g_*$ 时，在到达 $T_*$ 前均为正常态。若 $g>g_*$，低温顺序仍需结合实际耦合判定。这个推论没有使用冷段 $M$ 的单调性。

例如在 $d=.3985$，取 $g=(g_m+g_*)/2\simeq.545847102$，两处连续边界约为 $.222692333,.342159020$。在 $g_m$ 处的切触没有有限宽度的有序区间。它与零场四次系数的切触属于不同问题。高温重入的温宽、光子密度极大值和热不对称性见[连续入口与出口靠拢时的光场](finite-t-strong-window-fold.md)。

## 3. 先从零温控制到 $T=0.06$

记 $E=d+0.8$，$\beta=1/T,\ q=e^{-d\beta},\ z=e^{-E\beta}$。沿用[三、四站环的谱消项和闭路留数](finite-t-deep-edge.md)时，有一处必须改变。$d<0.4$ 时，三站环最低正激发是整环全向上，能量 $3d$，低于单翻的 $E$。四站环最低正激发仍为 $E$。故两个环的非基态项都提出 $u=\exp(-3d\beta)=q^3$，其余权重 $\exp[-\beta(E_j-3d)]$ 的指数非正。[低温程序](../../code/src/ft_tc_strong_window_cold.py)按两个实际纵场重新枚举所有二、四步闭路并作有理留数合并。

每条环先扣掉零场极化能。记零场空间转移算子的两个本征值为 $\lambda=(1+q+\sqrt{(1-q)^2+4z})/2$ 和 $\mu=(q-z)/\lambda$，$r=\mu/\lambda$。把前述谱消项中配分函数激发项的因子 $z$ 换成 $u$ 后，$\lambda$ 和 $\mu$ 中的 $z$ 保持不变。对消项后的校正用
$$
 \frac{F-F_0}{\beta u}=
 \Psi_4+\frac{rU}{1-r}(\Psi_4-\Psi_3)
 +\frac{q\lambda^4}{(1-e^{-0.8\beta})^2}
 \frac{UV[(3-r^4)U-(2-r^3)V]}{2(1-r)^3}
 (B_4/4-B_3/3)^2 ,
$$
其中 $U=1+r^3,\ V=1+r^4$，$B_n,\Psi_n$ 依照[该推导第 2 节](finite-t-deep-edge.md)用 $u$ 定义。最后一项的因子正好是 $u/r^2$。这样就避免在极低温区直接除以趋零的 $r^2$。基态留数给出
$$
 F_0=\frac{d-0.4}{16(d+0.8)^3(d+0.4)}<0 .
$$
每个正激发因子的范围用零和 $T=0.06$ 处的取值包围，$\beta u$ 在该低温段也由上端控制。得到两截面 $F$ 的上界分别小于 $-6.81\times10^{-5}$ 和 $-2.25\times10^{-5}$。

对 $\alpha$ 则令 $k=(\lambda-q)^{-1}$。把零场响应的基态部分先精确消去，得
$$
 \alpha=\frac1{4E}+z\,S,\qquad
 S=\frac{-1/E+2k(1-q)/d+k^2q^2(1-e^{-(.8-d)\beta})/(.8-d)-L_1/E}
 {4(1+zk)^2(1+zk^2)},\quad
 L_1=2k+k^2+z(k^2+2k^3)+z^2k^4 .
$$
逐项对 $\beta$ 求导验证 $S>0,\ S_\beta-E S<0$。所以在 $0<T\le0.06$ 上有 $\alpha_T=-\beta^2 z(S_\beta-E S)>0$。两条独立计算在 $0.06$ 处重新对照零场转移矩阵和翻转路径。

## 4. 正温场变量、判据和低阶消项

为让 $T$ 无上界时的场域仍有有限范围，在 $\beta\in[0,2.5]$ 使用 $\kappa=3$，其余温区用 $\kappa=\beta$，令 $\beta h=\kappa\sqrt y$。前者的 $y=\beta^2 x/9$，后者的 $y=x$。运行记录内场胞的键沿用 `x`，其实际变量在 `hot` 和 `neighbor-hot` 面板上为 $y$。逆温零端点直接对应 $\ell(y)=\cosh(3\sqrt y/2)$。没有把高温截到某个大的有限温度。

按[舒尔补方法](finite-t-global-schur.md)对各键减去极化能，以零场最大本征值归一化路径转移算子 $P$。常路径块为
$$
 A_0=\frac1\lambda\begin{pmatrix}1&w\\w&v\end{pmatrix},
 \quad w=e^{-\beta E/2},\quad v=e^{-\beta d},\quad
 \lambda=\frac{1+v+\sqrt{(1-v)^2+4w^2}}2 .
$$
零场次大本征值比记为 $\rho$，主投影 $\Pi=(A_0-\rho I)/(1-\rho)$。设 $P$ 的最大本征值为 $\ell$，定义
$$
 \log\ell=Z y-f_4 y^2+O(y^3),\qquad
 Z=\kappa^2\alpha/\beta,\qquad f_4=\kappa^4 F/\beta^3 .
$$
对 $\beta=0$ 用解析延拓值 $Z=9/8,\ f_4=81/192$。把 $P$ 的交叉块、动路径块写成 $B_0,D_{\rm dyn}$，避免与自由能差 $D$ 混淆。用开段矩 $M_j=B_0D_{\rm dyn}^{j-1}B_0^\dagger$。取 $L=\exp(Zy)$，$\theta=cy$，定义
$$
\begin{aligned}
 W&=2q_sL-q_s^2y-\operatorname{Tr}D_{\rm dyn}^2/y,\\
 C&=(L-\theta)^2(LI-A_0)-(L-2\theta)M_1-M_2,\\
 G&=W C-2q_s(M_3-2\theta M_2+\theta^2M_1).
\end{aligned}
$$
当 $W>0$ 时，$LI-D_{\rm dyn}\succeq [W/(2q_s)]I$。对动路径块配方可得舒尔补（Schur complement）
$$
 S(L)=LI-A_0-B_0(LI-D_{\rm dyn})^{-1}B_0^\dagger,
 \qquad G\preceq W(L-\theta)^2 S(L).
$$
这个上界来自[按动路径本征值逐项展开](finite-t-strong-window-fold.md#3-先排除离开原点的其他平衡态)的恒等式，对三种 $q_s,c$ 的选择都成立。因此 $G$ 严格正定足以推出 $\ell<L$。

小场时 $M_j=O(y^j)$，$S(\ell)$ 的一个本征值为零。展开 $S(\ell)=I-A_0+ZyI-M_1+O(y^2)$，沿主投影取一阶得 $Z=\operatorname{Tr}(\Pi[y]M_1)$。再利用
$$
 S(L)-S(\ell)=(L-\ell)[I+O(y)],\qquad
 G=W(L-\theta)^2 S(L)+O(y^3).
$$
后一式中有界的余项因子夹在 $B_0(D_{\rm dyn}-\theta I)$ 与其转置之间，故从三阶开始。由于 $L-\ell=f_4 y^2+O(y^3)$ 且 $S(\ell)$ 另一个本征值为 $1-\rho+O(y)$，有 $[y^2]\det G=4q_s^2(1-\rho)f_4$。程序直接由这两式求出 $Z,f_4$，再与独立的零场公式核对。对复参数作解析延拓时，核的转置不取共轭，矩阵不等式只用于实参数。

在移位面板上 $\kappa=\beta$。先用无移位矩阵获取 $f_4$，再把矩阵和环迹比较中的 $L$ 换为
$$
 \widetilde L=L(1+u_1 y),\qquad u_1=s(-f_4-\beta\eta)>0.
$$
因为 $\log(1+u_1y)\le u_1y$，证明 $\ell<\widetilde L$ 即有 $R<A(T)$。此时行列式的一阶系数变成 $4q_s^2(1-\rho)u_1$，保留该项，绝不能沿用无移位时的二阶消项。

| 面板 | $q_s$ | $c$ | 场上限 | 行列式检验 |
|---|---:|---:|---:|---|
| 低温移位 | $.24\beta$ | $.19\beta$ | 1.6 | $y\ge X$ 上 $\det G/y$ |
| 四次根所在段及相邻过渡段 | 2 | 1 | 1.6 | $y\ge X$ 上 $\det G/y^2$，小场另验余项 |
| 暖段 $2.5\le\beta\le5$ | 1.35 | .65 | 1.6 | $\det G/y^2$ |
| 热段 $0\le\beta\le2.5$ | 1.35 | .65 | 1.2 | $\det G/y^2$ |

每个场胞检查 $W,L-\theta,\operatorname{Tr}G$ 和表内行列式严格为正，或检查三站周期环 $L^3-\operatorname{Tr}P^3>0$。在四次根面板的 $0\le y\le X$，直接验证
$$
 \frac{\det G-4q_s^2(1-\rho)f_4 y^2}{y^3}>0 .
$$
故 $F\ge0$ 时覆盖到任意小的正场。若 $F<0$，这条小场结论不启用。达到场上限 $Y$ 时验 $16Z^2Y>\kappa^2$。由于横场每站算符范数为 $1/2$，$\log\ell$ 对 $\sqrt y$ 的增长速度至多为 $\kappa/2$，故更远处的二次代价严格胜出。

## 5. 如何把有限节点变成整个温带

### 有限迹与场余项

[节点程序](../../code/src/ft_tc_strong_window_nodes.py)使用 $n\le3$ 的开段和周期环。开段两端各给半个纵场。每个构型减极化能后
$$
 E(s)=.4 N_{\rm wall}+d(N_{\uparrow,\rm int}+N_{\uparrow,\rm ends}/2).
$$
周期环没有外端。构型能量落在 $[0,2.4]$。用整数幂和与 Cayley–Hamilton 递推计算各阶翻转数的迹，逆温幂和场幂分别保留。对于 $[y^j]$，其中 $2j$ 个翻转因子给 $\kappa^{2j}$，余下对角因子才给 $\beta$。这样 $\beta\to0$ 时不出现除零。矩阵的绝对行和在 $|\sqrt y|=1$ 时至多为 $17(2.4+1.5)<67$，指数级数截在 340 阶后的每个系数误差小于 $16\cdot67^{341}/341!<10^{-60}$。非负实场的高阶余项由 Dyson 时间单纯形体积界
$$
 [y^j]\operatorname{Tr}e^{-\beta H}\le 2^n(n\kappa/2)^{2j}/(2j)!
$$
及 $0\le y\le2$ 上的几何尾控制。

### 复逆温椭圆内的谱隔离

[解析界](../../code/src/ft_tc_strong_window_bounds.py)对每个面板单独取 Bernstein 椭圆。记 $l\le\Re\beta\le r,\ |\Im\beta|\le b,\ |\beta|\le r$，其中 $r$ 是椭圆最右点。低温与根段以 $\epsilon=.03$ 在整个椭圆核验
$$
 \epsilon(1-\epsilon-|v|)>|w|^2.
$$
因此 $\lambda$ 与另外一根严格隔离。对 $k=w/(\lambda-v)$ 用 $\Pi=(1,k)^{\mathsf T}(1,k)/(1+k^2)$ 控制 $Z$ 的模。具体地，以 $J_a=\int_0^1 e^{-\beta a u}\,du$ 表示单翻停留核，有
$$
 Z=\frac{\kappa^2}{4\lambda^2}
 [\Pi_{00}J_E+2\Pi_{01}wJ_d+\Pi_{11}v^2 J_{.8-d}].
$$

热、暖两段的椭圆按实部细分 64 片。每片设 $v_-\le |v|\le v_+,\ w_-\le |w|\le w_+$。验证
$$
 \Re \mathcal D\ge \max(0,1-v_+)^2-(v_+bd)^2+4w_-^2\cos(bE)>0,\qquad
 \mathcal D=(1-v)^2+4w^2.
$$
用 $\Re\sqrt{\mathcal D}\ge\sqrt{\Re\mathcal D}$ 控制 $\lambda$ 下界。由
$$
 \|\Pi\|_{\rm HS}^2=\tfrac12[1+(|1-v|^2+4|w|^2)/|\mathcal D|]
$$
及上式或 $\lvert Z\rvert\le\|\Pi\|_{\rm HS}|\kappa|^2 C_0^2/2$ 取上界。这里 $C_0=\exp(.6\max(0,-l))/\inf|\lambda|$，利用任一键的相对能量不超过 $.6$，允许热段椭圆伸到负实部。

对复 $|y|=R$，写 $m=\cosh(|\kappa|\sqrt R/2)-1$。常、动路径求和给 $\|A_0\|\le2C_0$，交叉块范数平方至多为 $4m C_0^2$，$\|D_{\rm dyn}\|_{\rm HS}\le2m C_0$。在 $R=.01$ 先用未移位的 $\|G\|^2$ 通过 Cauchy 界求出 $|f_4|$ 的上界，再代入移位比较。行列式已知的零点可先除去相应的 $y$ 幂，再用最大模原理。对去掉二次项的余项，外圆半径 $R$ 大于实际舒尔场上限 $Y_s$，所用上界为 $\sup\|G\|^2/[R^2(R-Y_s)]$。

### 区间插值的数值稳定性

[覆盖程序](../../code/src/ft_tc_strong_window_cover.py)对固定实 $y$ 插值解析函数。椭圆半径 $\rho_E$、模上界 $M_E$、节点数 $n$ 下，标准坐标的 $j$ 阶导数误差至多为
$$
 \frac{4 M_E n^{2j}}{\rho_E^n[1-(1+1/n)^{2j}/\rho_E]}.
$$
再除以逆温半宽的 $j$ 次幂。移位段取 256 个节点。直接用区间做高阶余弦递推会放大端点舍入。改在单个节点中点递推，每步向下取整一次。若中点半径为 $\varepsilon$，第 $k$ 模式的误差至多为
$k^2\varepsilon+k(k-1)10^{-60}/2$。第一项来自 $|T_k'|\le k^2$，第二项来自逐步舍入误差的传播核 $|U_j|\le j+1$。

节点函数区间半径为 $r_i$ 时，第一类 Chebyshev 零点上插值基的平方和至多为 2，由离散余弦正交性即得。因此实区间函数值误差可统一取 $\sqrt{2\sum_i r_i^2}$。这个误差在数值计算时放进常数模式。计算导数时单独给它乘 $(n-1)^2$ 的 Markov 上界，并除以逆温半宽。场多项式在 $X$ 重新展开后才取逆温区间。保留前 64 个模式，其余绝对值之和进入区间半径。对移位段额外用温度片中心的五阶 Taylor 展开和六阶导数上界减少相关项相消损失。

## 6. 根数、边界与复算

低温移位段在每个逆温片验证 $-f_4-\beta\eta>0$。根段验证 $F_T=f_4-\beta\partial_\beta f_4>0$，并用独立的路径公式收缩异号根框。暖、热段逐片验证 $f_4>0$。对 $\alpha$，在 $[.06,.291]$、$[.292,.4]$ 分别核验 $\alpha_T>0$、$\alpha_T<0$，在中间窄带核验 $\alpha_{TT}<0$，收缩唯一的 $\alpha_T=0$ 根。$T\ge.4$ 直接验证 $\alpha_\beta=(Z+\beta Z_\beta)/9>0$。因此升温到任意高温均有符号覆盖。

[总程序](../../code/src/ft_tc_strong_window.py)核对每组节点来源、重算首尾节点、逐条检查温带与场胞衔接。两场各有 62、58 个逆温片和 166、155 个场胞。只计空间转移算子外部验证。物理区间不靠节点之间的直线连接。复算时使用新目录。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/strong-window-replay'
& $py code/src/ft_tc_strong_window_nodes.py --output $out cold root warm hot neighbor neighbor-root
& $py code/src/ft_tc_strong_window_more.py --output $out
& $py code/src/ft_tc_strong_window.py --input $out --output "$out/window.json"
& $py -m unittest discover -s code/tests -p test_ft_tc_strong_window.py
~~~
