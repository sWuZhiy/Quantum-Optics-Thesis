# 从单点全场排除到切触附近的起始相界

## 1. 前提与结论

取 $\hbar=k_B=1$、泡利矩阵、$J<0$、$\omega>0$ 和 $\theta=(T,\Delta)$，其中 $T>0$。沿用[平衡模型与一级起始定理](finite-t-onset-component.md)的无限链自由能密度 $f_\theta(h)$，自旋哈密顿量为

$$
H_N(h)=J\sum_i\sigma_i^z\sigma_{i+1}^z
+\frac{\Delta}{2}\sum_i\sigma_i^z+\frac h2\sum_i\sigma_i^x .
$$

固定 $\theta$，增大腔耦合 $g>0$。取 $h=4g|\varphi|$，$x=h^2$，$c(g)=\omega/(16g^2)$。记 $a=-a_2>0,\ F=a_4,\ v=a_6$，其中 $a_{2k}$ 是 $f_\theta(h)$ 的 $h^{2k}$ 项系数。相对正常态的总自由能密度差为

$$
D_g(h)=x[c(g)-S_\theta(x)],\qquad
S_\theta(x)=R_\theta(\sqrt x)=\frac{f_\theta(0)-f_\theta(\sqrt x)}x,\qquad S_\theta(0)=a(\theta).
$$

**条件命题。** 假定在准确的 $\theta_0$ 有 $F=0,\ v>0$，并且

$$
S_{\theta_0}(x)<a(\theta_0)\qquad\text{对每个 }x>0. \tag{1}
$$

则存在 $\theta_0$ 的一个开邻域，随 $g$ 增大的首次超辐射相变在 $F<0$ 处为一级，在 $F>0$ 处为普通连续起始，$F=0$ 处为六阶稳定的连续起始。若 $\nabla F\ne0$，两种起始边界沿 $F=0,\ g=g_{\rm local}(\theta)$ 汇合，形成热三临界线。条件 (1) 须在根本身成立。仅检查舍入坐标、有限网格或[小场排除区间](finite-t-sign-enclosure.md)不足以验证它。

## 2. 全局最大点为何留在小场

[连续虚时转移算子](finite-t-onset-component.md#2-有限环与无限链在零场附近的求导交换)的核对复 $(1/T,\Delta,h)$ 联合解析。三个变量在有界小邻域内时，指数项一致有界，按翻转次数截断的尾项由单纯形体积 $1/n!$ 一致控制。故算子在希尔伯特–施密特范数下联合解析。零场最大本征值单纯且孤立，原推导的同一投影围道在小邻域内仍然适用。取其解析对数并使用 $h$ 的偶性，得到联合解析展开

$$
S_\theta(x)=a-Fx-vx^2+O(x^3).
$$

可缩小参数邻域并固定 $\epsilon>0$，使 $0\le x\le\epsilon$ 上 $S_{xx}$ 一致严格为负，且 $S_x(\epsilon)<0$。下标 $x$ 表示对 $x$ 求导。

由 $R_\theta(h)\le1/(2h)$ 和 $a$ 的正下界，可取统一的 $H>\sqrt\epsilon$，使 $h\ge H$ 时 $a-R_\theta(h)$ 一致严格为正。在 $[\sqrt\epsilon,H]$ 上，(1) 给出严格正的最小差。这个差在参数微扰下仍为正，因为每格点的熵不超过 $\log 2$，场项的算子范数给出

$$
|f_\theta(h)-f_{\theta'}(h')|\le
(\log 2)|T-T'|+\tfrac12|\Delta-\Delta'|+\tfrac12|h-h'|.
$$

该界在有限链成立并传到热力学极限。故邻域内 $S_\theta$ 的全局最大点都在 $[0,\epsilon)$。这一步无需假定远场只有一个驻点。

## 3. 跳幅和耦合深度

令 $M=\max_{x\ge0}S_\theta(x)$，则 $g_c=\sqrt{\omega}/(4\sqrt M)$，$g_{\rm local}=\sqrt{\omega}/(4\sqrt a)$。

若 $F\ge0$，由 $S_x(0)=-F$ 和严格凹性，唯一最大点为零，故 $g_c=g_{\rm local}$。当 $g$ 从上方趋向 $g_c$，平衡场由 $D_g(h)\ge c(g)h^2-h/2$ 保持有界，任何极限点均在临界处达到全局最低，只能为零。令 $\eta=a-c(g)\downarrow0$，由 $\partial_x D_g=0$ 得 $\eta=2Fx+3vx^2+O(x^3)$。因此固定参数下，$F>0$ 时 $h_{\rm eq}\sim\sqrt{\eta/(2F)}$，$F=0$ 时 $h_{\rm eq}\sim[\eta/(3v)]^{1/4}$。

若 $b=-F>0$，唯一最大点满足 $S_x(x_*)=b-2vx_*+O(x_*^2)=0$，从而

$$
x_*=\frac b{2v}+O(b^2),\qquad M=a+\frac{b^2}{4v}+O(b^3).
$$

由一级起始定理，正常态与该有限位移共存，跨界的位移跳幅 $j$ 和耦合深度满足

$$
j^2=\frac{x_*}{16g_c^2}=\frac{a b}{2\omega v}+O(b^2),\qquad
g_{\rm local}-g_c=\frac{\sqrt\omega\, b^2}{32a^{3/2}v}+O(b^3).
$$

这里 $a,v$ 取当前参数值。余项在缩小的邻域内一致，首项来自完整自由能的局部极值，没有把六次多项式外推到任意横场。

## 4. 低温切触的两条温度根

在切触点 $\theta_t=(T_t,\Delta_t)$ 假定 (1) 且 $v_t>0,\ F=F_T=0$，$A=F_\Delta>0,\ B=F_{TT}/2>0$，偏导均在该点取值。记 $u=T-T_t,\ s=\Delta_t-\Delta$。则

$$
F=-As+Bu^2+O(s^2+|su|+|u|^3).
$$

由隐函数定理（implicit function theorem），$F=0$ 可唯一写成 $s=u^2 q(u)$，其中 $q$ 解析且 $q(0)=B/A>0$。函数 $u\sqrt{q(u)}$ 在零点有解析逆，对 $\pm\sqrt{s}$ 分别求逆得 $s>0$ 时的两根

$$
T_\pm=T_t\pm\sqrt{A/B}\sqrt s+O(s),\qquad
W_T=T_+-T_-=2\sqrt{A/B}\sqrt s+O(s^{3/2}).
$$

两支的偶次项相消，故宽度的首个修正至多为 $O(s^{3/2})$。相应三临界耦合为
$g_\pm=g_t\pm(\partial_T g_{\rm local})_t\sqrt{A/B}\sqrt s+O(s)$，其中 $g_t=g_{\rm local}(\theta_t)$。

在此邻域内，固定 $\Delta<\Delta_t$ 时两根之间为一级，外侧为普通连续起始。$\Delta=\Delta_t$ 时两根合并，$\Delta>\Delta_t$ 时该一级温区消失。在一级侧 $u=O(\sqrt s)$，把 $b=As-Bu^2+O(s^{3/2})$ 代入第 3 节，可得

$$
j^2=\frac{a_t}{2\omega v_t}(As-Bu^2)+O(s^{3/2}),\qquad
g_{\rm local}-g_c=\frac{\sqrt\omega}{32a_t^{3/2}v_t}(As-Bu^2)^2+O(s^{5/2}).
$$

沿 $T=T_t$ 降低纵场，跳幅按 $\sqrt s$ 增长，耦合深度按 $s^2$ 增长。靠近两根时应使用实际的 $F$，上式仅控制绝对误差。对[上支拱顶](finite-t-quartic-mechanism.md#3-从分解检验上支拱顶)，如该点也满足 (1)，交换温度与纵场的角色，取 $s=T_p-T,\ u=\Delta-\Delta_p,\ A=F_T,\ B=F_{\Delta\Delta}/2$，即得一级分支的纵场宽度。

切触是三临界线投影到纵场轴的局部转折，线本身在该处光滑。此论证没有量化邻域大小，不排除远离该点的其他一级区域，也不判定固定 $g$ 的升温路径是否发生重入。

## 5. 两个转折处的宽度修正怎样计算

沿用上一节的切向偏移 $u$ 和向一级区增加的 $s$。对 $F=a_4$ 在准确转折点按 $u$ 权重 1、$s$ 权重 2 展开。记 $F_{ij}=[u^is^j]F$，含阶乘分母。$F_{00}=F_{10}=0$，$A=-F_{01}>0,\ B=F_{20}>0$。保留总权重不超过 4 的项，

$$
F=-As+Bu^2+F_{30}u^3+F_{11}us+
 F_{40}u^4+F_{21}u^2s+F_{02}s^2+\cdots .
$$

令 $r=\sqrt{s}$。两根来自同一解析函数在 $\pm r$ 处的值。写
$u_\pm=\pm k r + m r^2 \pm k K r^3 + O(r^4)$。代入后 $r^2,r^3,r^4$ 的系数依次给出

$$
\begin{aligned}
z=k^2&=A/B,\\
m&=-\frac{F_{30}z+F_{11}}{2B},\\
K&=-\frac{Bm^2+(3F_{30}z+F_{11})m+F_{40}z^2+F_{21}z+F_{02}}{2A}.
\end{aligned}
$$

因此两根中点漂移为 $ms+O(s^2)$。两根之差消去所有偶次项，

$$
W=2\sqrt{z}\sqrt{s}\,[1+Ks+O(s^2)] .
$$

这里的 $K$ 是相对偏差随 $s$ 变化的首个系数，取值依赖所用参数与单位。两个投影的 $s$ 分别是温差、纵场差。比较两条曲线时应比较无量纲量 $Ks$。

### 混合导数的区间计算

[程序](../../code/src/ft_tc_fold_correction.py)使用[零场四阶表达式](finite-t-sign-enclosure.md)和加权截断的二元多项式。根框中心只用于构造积分的界，计算包住整个根框。为说明重复能量如何处理，记 $I_\beta(E_0,\ldots,E_n)$ 为虚时长度 $\beta$、时间段总和固定的单纯形指数积分。令 $b=\beta'/\beta$，将变温后的时间段缩回原长度，积分带上 $b^n$，能量增量为 $\epsilon_i=bE_i(\Delta')-E_i(\Delta)$。逐个时间段展开指数得到

$$
I_{\beta'}(E'_0,\ldots,E'_n)
=b^n\sum_{\mathbf k\ge0}
\left[\prod_i(-\epsilon_i)^{k_i}\right]
I_\beta(E_0^{[1+k_0]},\ldots,E_n^{[1+k_n]}).
$$

上标方括号表示重复节点。一个长度 $\tau_i$ 的时间段细分为 $1+k_i$ 段，积分体积恰为 $\tau_i^{k_i}/k_i!$，已经包括指数展开中的阶乘。能量相同的不同位置仍逐个计数。所有 $\epsilon_i$ 的常数项消失，故只需再添加至多四个节点。每个重复积分按正权和参数框作向外包围，最后与原转折记录中的两个方向导数取一致性检查。此法不使用宽度数据拟合参数。有限截面的偏差由实际两根相减检验，不能据此宣称对任意 $s$ 有统一余项界。
