# 无截断振子的非零频率修正及余量

这里推导 [modes](../../code/src/ft_tc_scaleup_bound_modes.py) 和 [短段递推](../../code/src/ft_tc_scaleup_bound_active.py) 共同给出的区间。应用到两个温度的热平均时，参见[双温充分条件](finite-t-scaleup-bound.md)。采用[原单模平衡链](finite-t-strong-size.md)的周期边界、泡利矩阵和 $\hbar=k_B=1$，
$$
 H_N=\omega a^\dagger a-0.2\sum_i Z_iZ_{i+1}+
 \frac{\Delta}{2}\sum_i Z_i+\frac{g}{\sqrt N}(a+a^\dagger)\sum_i X_i .
$$
物理频率 $\omega=1$，计算割线时允许频率轻微偏离 1。这里 $\Delta$ 取正，$T=1/\beta>0$，$g>0$。只对每次通过程序条件的输入给保证。所有有限环都保留完整量子振子，非零频率（nonzero Matsubara frequencies）也有尾和。

## 1　什么量被夹住

写 $q=(a+a^\dagger)/\sqrt2$，令 $\bar q$ 为虚时质心，$z(s)=q(s)-\bar q$，$0\le s\le\beta$。按[质心路径分解](finite-t-strong-size.md#22-下界保留振子的非零频率模)，在自旋 $x$ 基底展开出非负权重，光场截面上自旋受到的场为
$$
 h+y(s)=\sqrt{8/N}\,g [\bar q+z(s)],\qquad \bar y=0 .
$$
$h$ 对应自旋哈密顿量中的 $(h/2)\sum_i X_i$。记 $Z_s[h+y]$ 为时间有序的非匀场自旋热迹。常场无限链自由能为 $f(T,h)$。质心坐标的静态积分记为
$$
 d\mu(h)=e^{-\beta N D(h^2)}\,dh,\qquad
 D(h^2)=\omega h^2/(16g^2)+f(T,h)-f(T,0).
$$
把整个量子配分函数除以
$$
 \mathcal B=\sqrt{\frac{NT}{\pi\omega}}\,
 \frac{e^{-\beta N f(T,0)}}{4g}\, C_0,\qquad
 C_0=\frac{\beta\omega}{1-e^{-\beta\omega}} .
$$
得到的质量为
$$
 \int d\mu(h)\,\mathbb E_{\rm osc}
 \left[ Z_s[h+y] e^{\beta N f(T,h)} \right].
 \tag{1}
$$
这里 $\mathbb E_{\rm osc}$ 的概率分布来自扩散系数 $\omega$ 的布朗桥（Brownian bridge）去掉时间平均值后再用 $\exp[-(\omega/2)\int z^2]$ 加权。保留 $C_0$ 很重要，因为下文所比较的动态因子只包含自旋贡献。也可从 $z$ 的周期高斯作用量 $\tfrac12\int (\dot z^2/\omega+\omega z^2)$ 并去掉零频率直接读出协方差。

给定 $N\ge N_0\ge10^7$，定义**保留区域**为 $h^2\le X$ 且 $\sup_s |z(s)|\le L=20$。此时
$$
 \|y\|_\infty\le\epsilon=\sqrt8\,gL/\sqrt{N_0}.
$$
程序返回如下向外取整的数，所有质量均按 (1) 计。

- $[F_-,F_+]$ 即字段 `factor`。对任意质心集合 $E\subset[-\sqrt X,\sqrt X]$，保留区域在 $E$ 内的质量介于 $F_\pm\mu(E)$。在 `rows` 中还可以按 $x=h^2$ 的子区间使用更细的包围。
- $G=e^{\beta\omega/2}/C_0$ 的上界为 `pref`。令 $b_{\rm miss}=2G\exp[-TL^2/(2\omega)]$，上界为 `bad`。无论质心在哪里，超出桥界的总质量至多 $b_{\rm miss} C_s\mu(\mathbb R)$。桥仍在界内但质心在外的质量至多 $G C_s\mu(|h|\ge\sqrt X-\epsilon)$。此处 $1\le C_s=1+10^{-20}$ 是[有限自旋环与主根的比值上界](finite-t-deep-bound.md#2-有限环和无限链之间的统一界)，需验证输入温区和尺寸在其范围内。

后两项从迹 Hölder 不等式可直接核对。对每个固定的桥，Trotter 切片给出 $Z_s[h+y]\le\exp[\overline{\log Z_s(h+y(s))}]$。把振子势能合入后，再用 Jensen 将时间平均移至指数之外。在整个质心轴上对每个时刻平移 $h\mapsto h+y(s)$，就只剩静态积分和自由桥测度。振子归一化之比为 $G$。若自由桥为 $w$，则 $\|w-\bar w\|_\infty\le2\|w\|_\infty$。反射原理给桥单侧越过 $L/2$ 的概率 $e^{-TL^2/(2\omega)}$，来自终点 $0$ 与反射终点 $L$ 的自由热核之比。再并上负侧。桥在界内时，平移至多为 $\epsilon$，故外部区域只需向内让出这一宽度。

这只给出超界真桥在整个质心轴积分后的限制。第 4 节固定质心时，从下界扣去的是二次比较函数在超界桥上的积分，两种操作分别使用。

## 2　用空间中连续的轨迹段表示自旋热迹

为计算 (1) 中的自旋函数，改用 $Z_i$ 本征基。全下构型的能量为 $-N(0.2+\Delta/2)$，以下先除去该因子。每个格点虚时轨迹闭合，翻转次数是偶数。逐次 Dyson 展开后每个翻转产生 $(h+y(s))/2$，总的负号相消。各时刻若有 $r$ 个上自旋及 $w$ 条异向键，对全下的能量代价是 $\Delta r+0.4w$。

轨迹恒下的格点切断左右相互作用。令 $A_k$ 表示连续 $k$ 个格点的权重之和，两侧外邻恒下，这 $k$ 个格点均**不恒下**，允许恒上的轨迹。令 $A_0=1$。设
$$
 F(\lambda,h+y)=\sum_{k\ge1}A_k[h+y]\lambda^{-k},
 \qquad \lambda=1+F(\lambda,h+y).
 \tag{2}
$$
在静态场 $h$ 附近，(2) 给出唯一的主根。下面给出有限 $N$ 下使用它的误差，避免先假设量子环已经等同于无限链。

### 2.1 正系数主控

把整段划成「一段非恒下轨迹加一个恒下格点」。一维长度生成函数为 $B(\zeta)=\zeta(1+\sum_{k\ge1}A_k\zeta^k)$。在标号环上，只要至少有一个恒下格点，热迹除去全下因子后的贡献正好是
$$
 [\zeta^N]\frac{\zeta B'(\zeta)}{1-B(\zeta)}.
$$
含 $m$ 个恒下格点时，每个环有 $m$ 个可选起点，故权为 $N[\zeta^N] B^m/m$，求和即得上式。剩余的全圈非恒下情形单列。对随时间变号的场，用绝对值比较每条轨迹即可。这里无需把有符号翻转权当成概率。

设 $H=\sqrt X+\epsilon$。因为开段非空时至少存在两条异向键，每时刻的能量代价不小于 $(\Delta+0.8/k)r$。单站非恒下路径总权重为
$$
 m_d(H)=\exp[\beta(\sqrt{d^2+H^2}-d)/2]
 +\exp[-\beta(\sqrt{d^2+H^2}+d)/2]-1 .
$$
这是把对角能量为 $0,d$、非对角为 $H/2$ 的二态迹减去恒下项。于是 $A_k$ 的绝对值及各阶导数的正系数控制量均可用 $m_{\Delta+0.8/k}(H)^k$ 及相应导数。全圈非恒下时不用边界奖惩，取 $m_\Delta(H)^N$。

在 $|\lambda|\ge\rho=0.9$ 上，程序针对 $k\le20$ 逐项计算。对 $k>20$，令 $r_0=m_\Delta(H+0.02)/\rho<1/6$。至多三次场导数可用 $3!/(0.02)^3=750000$ 倍的放大场权重控制，这是正系数展开的单项界。至多两次 $\lambda$ 导数再乘 $(k+1)^2/\rho^2$。从 $k=21$ 开始，相邻项之比小于 $2r_0$，故整尾不超过
$$
 750000\,22^2r_0^{21}/[\rho^2(1-2r_0)] .
$$

由此得到 $|F|<0.05,\ |F_\lambda|<0.1$。在 $|\zeta|=1/\rho$ 上，
$|\zeta F(1/\zeta)|<|1-\zeta|$，故只有一个简单零点，位于 $1/\lambda$。实系数和 (2) 使 $\lambda\in[0.95,1.05]$。从生成函数中减去 $1/(1-\lambda\zeta)$ 后，余项在该圆内解析。在圆周上用
$$
 |1-B|\ge (1-0.05)/\rho-1,\quad
 |B'|\le1+0.05+0.1\rho,\quad
 |1-\lambda\zeta|\ge0.95/\rho-1
$$
知余项模长小于 50。加上全圈非恒下项，热迹与 $\lambda^N$ 的相对偏差至多 $50(\rho/0.95)^N+[m_\Delta(H)/0.95]^N<10^{-20}$。静态时 $\lambda_0=\lambda(h)$ 对应无限自旋链归一化主根，因此 $\lambda_0^N$ 恢复全下因子后正是 $e^{-\beta N f(T,h)}$。

### 2.2 对短段补算静态热迹

为减小未显式计算的响应余量，再用 $k=1,\dots,4$ 的开段热迹 $W_k$，内部不限制轨迹，外邻仍恒下。按最左侧的非恒下段长度分解，有
$$
 W_{-1}=W_0=1,\qquad
 A_k=W_k-\sum_{j=0}^{k-1}A_j W_{k-j-1}.
$$
从该式也取一、二阶静态场导数。为了避免区间消去误差，令 $H'$ 为 $H$ 向上舍入到万分位，$b=\sup\beta$。热迹中每条 $m$ 翻转路径缩放至单位时间后含 $\beta^m e^{-\beta E}$，$0\le E\le1.2k$。故在 $(b,H')$ 上算出非负的 $A_k$ 和二阶导数后，乘 $e^{(b-\inf\beta)1.2k}$ 就能覆盖整个输入框。

取段哈密顿量 $H_k$ 的翻转符号为负，$c=0.8k+0.4$。$20000(c-H_k)$ 的每一项都是非负整数。程序用整数矩阵幂及一、二阶导数算 $e^{-bc}\operatorname{Tr}e^{b(c-H_k)}$，保留至 200 阶。令 $B=b(c-H_k)$，$\|B'\|_\infty\le\|B\|_\infty<32$，每个遗漏项的前三个导数阶次（零、一、二）均由 $16j^2 32^j/j!$ 控制。首项 $j=201$ 后比值小于 $1/2$。程序用整数验证总尾小于 $10^{-60}$。这一步对递推的每个子段单独做，不把带相消的差直接当作上界。

## 3　非恒定横场的二阶项与余量

记虚时平均为 $\overline{a}$，$v_2=\overline{y^2}$。在固定 $\lambda$ 时，对轨迹中 $m$ 个翻转位置的乘积沿 $h+\xi y$ 求导。由于权重在统一平移虚时下不变，线性项含 $\bar y=0$，严格消失。在二阶及以上项中选两个 $y$ 因子，使用
$$
 \overline{|y(s+a)y(s+b)|}\le v_2 .
$$
其余因子用绝对上界。令 $G_{ij}$ 为上一节正系数法控制的 $i$ 次场导数和 $j$ 次 $\lambda$ 导数的上界。Taylor 余项给出
$$
 \begin{aligned}
 |\delta F|&\le G_{20} v_2/2,&
 |\partial_\lambda\delta F|&\le G_{21} v_2/2,\\
 |\delta F-F_{yy}/2|&\le G_{30}\epsilon v_2/6,
 \end{aligned}
$$
其中 $\delta F=F(\lambda,h+y)-F(\lambda,h)$，$F_{yy}$ 是在静态场沿 $y$ 的二阶方向导数。在静态实场 $F_\lambda\le0$，所以比较两个根时 $\lvert\lambda(h+y)-\lambda_0\rvert\le cv_2$，其中 $c=G_{20}/2$。在 $\lambda_0$ 展开静态 $F$，对 $\delta F$ 的自变量移动只用上述一阶估计，再展开对数，得到
$$
 \left|\log\frac{\lambda(h+y)}{\lambda_0}
      -\frac{F_{yy}(\lambda_0,h)}{2\lambda_0(1-F_\lambda(\lambda_0,h))}
 \right|\le\frac{\beta}{2}\,e_\chi v_2 ,
$$
$$
 e_\chi=\frac2\beta\left[
 \frac{G_{30}\epsilon}6+\epsilon^2
 \left(\frac{cG_{21}}2+\frac{G_{02}c^2}2+\frac{c^2}{2\rho^2}\right)\right].
 \tag{3}
$$
这里用到了 $\lambda_0\ge1$ 和 $v_2^2\le\epsilon^2 v_2$。因此 `D_error` 随 $N_0$ 增大缩小。未对真实光场概率预设两个高斯峰。

### 3.1 二阶响应怎样计算

取 Fourier 系数 $y_n=\overline{y(s)e^{-i\nu_n s}}$，$\nu_n=2\pi n T$。时间平移不变性使二次型按 $n$ 对角化。定义 $D_n$ 使 (3) 左边减去的二次项等于 $\beta\sum_{n\ne0}D_n|y_n|^2/2$。只需 $n>0$。对开段 $W_k$ 令 $V=\sum_i X_i/2$，$E_i$ 为相对全下零点的本征值。两次有序插入，合并 $i,j$ 和 $j,i$ 后得到
$$
 L_k(\nu_n)=
 \sum_{E_j>E_i}
 \frac{2(E_j-E_i)(e^{-\beta E_i}-e^{-\beta E_j})|\langle i|V|j\rangle|^2}
      {(E_j-E_i)^2+\nu_n^2}.
$$
具体地，除去其中一个时刻的环平移后，剩下 $\int_0^\beta e^{-s(E_j-E_i)}e^{i\nu_n s}ds$，其值为 $[1-e^{-\beta(E_j-E_i)}]/[E_j-E_i-i\nu_n]$，故简并块在非零频率没有贡献。该表达式使用热迹，**没有除以 $W_k$**。

由短段递推，$A_1=W_1-1,\ A_2=W_2-2W_1+1$。于是
$$
 D_n=\frac{L_1/\lambda_0+(L_2-2L_1)/\lambda_0^2+\eta_n}
             {\lambda_0+\sum_{k\ge1}k A_k(h)\lambda_0^{-k}},\qquad
 |\eta_n|\le\beta^{-1}\sum_{k\ge3}A_k''(H).
 \tag{4}
$$
$A_k''(H)$ 的界来自第 2 节，(4) 因而保留了所有长段。分母只需 $1\le\lambda_0\le1+\sum A_k$，再用 $\lambda_0\ge1+A_1/\sup\lambda_0$ 收窄。

单站能级差是 $\sqrt{A^2+h^2}$，$A=\Delta+0.8$。两站交换反对称态与 $V$ 解耦。对称子空间按上自旋数排列得到
$$
 \begin{pmatrix}0&r&0\\r&A&r\\0&r&C\end{pmatrix},
 \qquad C=A+\Delta,\quad r=h/\sqrt2,\quad t=r^2 .
$$
三根记 $e_0,e_1,e_2$。令 $e_0=t r_0,\ e_2=C+t r_2$，则
$$
 r_0=[e_0-A-t/(e_0-C)]^{-1},
 \qquad r_2=[e_2-A-t/e_2]^{-1},\qquad e_1=A-t(r_0+r_2).
$$
初始框分别为 $[-1,0]$ 和 $[0,3]$，第一次代入即验证映射进自身，连续性保证各有根。随后每次迭代仍包含这些根。由 $e_0<e_1<e_2$ 与迹得第三根并确认排序。对应未归一化列向量可取
$$
 (1,r r_0,e_0/(e_0-C)),\quad
 (r/e_1,1,r/(e_1-C)),\quad
 ((e_2-C)/e_2,r r_2,1).
$$
矩阵元平方后只含 $t$。此写法在 $h=0$ 也可用。

### 3.2 为什么频率尾仍有界

先在有限自旋环取 $\log Z_s$ 的二阶方向导数。其 $D_n$ 在有限环上由同一谱式除以 $N Z_s$ 给出，因而非负。乘以 $\nu_n^2$ 再放大分母倒数，得到双对易子
$$
 0\le D_n\le
 \frac{\langle[V,[H_s,V]]\rangle}{N\nu_n^2}
 \le\frac{\Delta/2+0.8}{\nu_n^2}\le\frac{1.05}{\nu_n^2}.
$$
第一步上界中的 $H_s$ 是含静态横场的自旋环。纵场每站贡献至多 $\Delta/2$，每键双对易子为 $0.4(Z_iZ_{i+1}-Y_iY_{i+1})$。第 2 节生成函数余项在 $h+\xi y$ 的小复邻域内也成立，因为估计只用绝对值。对单一谐波，Cauchy 估计允许取两次导数再令 $N\to\infty$，所以这里的上界适用于 (4)。一般闭桥路径为连续函数，可用三角多项式一致逼近，二次型的 $v_2$ 界保证极限一致。

## 4　积分所有频率并恢复桥约束

对于 $n>0$，$z_n$ 是独立复高斯，$\mathbb E|z_n|^2=T\omega/(\nu_n^2+\omega^2)$，且 $z_{-n}=\bar z_n$。在保留区域中，(3) 给出 $D_n$ 的上下有效系数 $D_n\pm e_\chi$。将 $y_n=\sqrt{8/N}g z_n$ 代入并乘 $N$，对不再限制幅度的高斯积分，可得两组乘积
$$
 \mathcal P_\pm=
 \prod_{n\ge1}\left(1-\frac{\gamma(D_n\pm e_\chi)}{\nu_n^2+\omega^2}\right)^{-1},
 \qquad \gamma=8g^2\omega .
$$
程序逐项验证 $8g^2(D_n+e_\chi)<\omega$，故积分收敛，且加权后相对于原自由桥的密度至多为 $G$。这只是给二次比较函数消去幅度限制，未把 (3) 用于大振幅路径。下界恢复 $\sup|z|\le L$ 时至多损失 $b_{\rm miss}$，上界可保留整个乘积。故 `factor` 夹在 $(1-10^{-20})\mathcal P_- - b_{\rm miss}$ 与 $(1+10^{-20})\mathcal P_+$ 之间。

显式频率保留至 $m$。记 $s=(2\pi T)^2$，
$$
 r=\gamma\left[\frac{1.05}{s^2(m+1)^4}+\frac{e_\chi}{s(m+1)^2}\right]<1/2 .
$$
由 $\sum_{n>m}n^{-p}\le m^{1-p}/(p-1)$，尾乘积的对数在
$$
 \left[-\frac{\gamma e_\chi}{sm},\
 \frac{\gamma}{1-r}\left(\frac{1.05}{3s^2m^3}+\frac{e_\chi}{sm}\right)\right]
$$
以内。指数、开方及全部端点运算使用[向外舍入内核](../../code/src/ft_tc_enclosure.py)。这里的证明限于输入框包含的平衡链和温区，未给出具体装置的热化时间或测量成本。
