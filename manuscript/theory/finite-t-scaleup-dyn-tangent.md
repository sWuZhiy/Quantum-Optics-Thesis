# 一级线接近热相界折返时，怎样分辨极小潜热

本节延续[两温均值的双重极限](finite-t-scaleup-limit.md)，推导一阶温度导数的领先项相消时的内层极限。以下结论以指定的调参路径、可解析邻域和全场排除为前提。[数值检验](../../results/runs/2027-01-01-ft-tc-scaleup/dyn/tangent.json)只使用六次正规形，**尚无沿这条路径的有限纵场截面或完整有限量子系统实证**。

## 1. 为什么要再缩小温窗

沿用正温平衡单模腔与周期自旋链，$\hbar=k_B=\omega=1,\ J=-0.2$。自旋哈密顿量为 $J\sum_i \sigma_i^z\sigma_{i+1}^z +\Delta\sum_i \sigma_i^z/2+h\sum_i\sigma_i^x/2$，$h=4g\varphi$，$\varphi$ 是虚时平均的实腔位移。记 $x=h^2$，无限链每站自由能为 $f$，并定义

$$
 R(T,\Delta,x)=\frac{f(T,0)-f(T,\sqrt x)}{x}
             =\alpha-Fx-Cx^2+O(x^3),\qquad
 M(T,\Delta)=\max_{x\ge0} R(T,\Delta,x).
$$

令 $(T_*,\Delta_*)$ 为[折返与三临界线交点](finite-t-scaleup-field-turn.md)，$T_c(\Delta)$ 为附近的四阶根，$A(\Delta)=\alpha_T(T_c,\Delta)$。在交点 $C>0,\ F_T>0$，$b=F_T/(2C)>0$，$B=B_-=-\alpha_{TT}-F_T^2/(2C)>0$，$A'(\Delta_*)\ne0$。假定正温局部解析性与有限场严格排除在所用邻域成立。此时 $R_x=0$ 的正解 $x_c$ 在一级侧给唯一全局极大。该支向变阶点解析延拓时，$M_{TT}$ 的极限为 $-B$。

取一族纵场 $\Delta_s\to\Delta_*$，$s\downarrow0$，共存温度 $t=T_c(\Delta_s)-s$。在每个 $s$ 上，取 $x_0=x_c(t)=bs+o(s)$、$M_0=M(t)$ 和 $g=1/(4\sqrt{M_0})$。求温度导数时 $\Delta_s,g$ 固定。这里研究

$$
 0<\epsilon=\frac{M_T(t,\Delta_s)}{B}=o(s).
$$

由于 $M_T(t)=A(\Delta_s)+Bs+o(s)$，该条件使 $A(\Delta_s)/s\to-B$，对应双参数极限中的 $\lambda=-k$。若 $M_T(t)$ 恰为零，则共存潜热为零，本文的相对误差没有定义。

这一族参数在上述假设下确实可选。对解析延拓的一级支令 $G(s,\Delta)=M_T(T_c(\Delta)-s,\Delta)$。在 $(0,\Delta_*)$，$G=0,\ G_s=B,\ G_\Delta=A'\ne0$。由隐函数定理，可对任意给定的正 $\epsilon=o(s)$ 解 $G=B\epsilon$，得到

$$
 \Delta_s=\Delta_*-\frac{B}{A'}s+\frac{B}{A'}\epsilon+O(s^2).
$$

若 $\epsilon$ 不大于 $s^2$，只用该一阶近似设置纵场会丢失调谐精度，需解原方程。固定一个非零纵场偏移再令 $s\to0$ 一般不会进入这里的极限。

光子密度跳变及超辐射支相对正常支的能量跳变满足

$$
 P=M_0 x_0,\qquad Q=t x_0 B\epsilon .
$$

对有界的有符号 $r$，取 $T_r=t+r\epsilon$。此时 $T_r<T_c(\Delta_s)$，且

$$
 M(T_r)-M_0=B\epsilon^2\,\ell_r+o(\epsilon^2),\qquad
 M_T(T_r)=B\epsilon(1-r)+o(\epsilon),\qquad
 \ell_r=r-r^2/2 .
$$

这两式直接在 $t$ 处展开，避免把 $s^3$ 的截断误差误当作 $o(\epsilon^2)$。在 $0<r<1$，温度高的一侧进入超辐射相，低的一侧为正常相。若仍用与 $s$ 同阶的对称温窗，两个端点都可能回到正常相。

## 2. 三个井的相对权重

取 $N\to\infty$ 且

$$
 c_N=\frac{N x_0 B\epsilon^2}{t}\longrightarrow c\in(0,\infty).
$$

在 $T_r$ 令 $x_r=x_c(T_r)=x_0+O(\epsilon)$。按 $x_r$ 处的 $R_x=0$ 展开，静态自由能差为

$$
 D=x\left[M_0-M(T_r)+C_r(x)(x-x_r)^2\right],
 \qquad
 C_r(x)=-\int_0^1(1-u)R_{xx}(T_r,x_r+u(x-x_r))\,du .
$$

$C_r$ 在固定小邻域内有正的统一下界，且随 $s,x\to0$ 趋于 $C$。$x_r$ 是响应函数的驻点。对非零 $r$，它只用来固定积分坐标的中心，不要求是 $D$ 的驻点。

将 $|h|\le h_0$ 分为中央 $|h|\le\sqrt{x_r}/2$ 和左右两个外侧。令井宽 $w=\epsilon/\sqrt s$，中央用 $h=wz$，外侧用 $h=\pm\sqrt{x_r}+wz$。由于 $w/\sqrt{x_r}\to0$，各自的 $z$ 区间扩展为整条实线。固定 $z$ 时，中央 $x=\epsilon^2 z^2/s$，外侧 $x/x_0\to1$ 且 $(x-x_r)/\epsilon\to\pm2\sqrt b\,z$，因此

$$
 \frac{ND}{T_r}\ \longrightarrow\
 \begin{cases}
 a z^2,&\text{中央},\\
 4a z^2-c\ell_r,&\text{左右外侧},
 \end{cases}
 \qquad a=\frac{c C b}{B}.
$$

积分测度取 $dh=w\,dz$。每个外井的高斯积分比中央窄一半，左右两井相加后正好抵消这个因子。故有序部分所占质量为

$$
 p_r=\frac{1}{1+\exp(-c\ell_r)} .
$$

尤其在 $r=0$ 时极限质量为 $1/2$。只计两个有序井的简并度而忽略宽度，会误算成 $2/3$。

**积分尾和量子模。** 在中央区，$|x-x_r|\ge3x_r/4$，故 $ND/T_r\ge a_1 z^2$。外侧 $x\ge x_r/4$，$|x-x_r|\ge\sqrt{x_r}\,w|z|$，且 $x/x_0\le K(1+(\epsilon/s)^2 z^2)$，所以 $ND/T_r\ge a_2 z^2-K'$。各 $a_i>0$ 独立于小 $s$。离开固定邻域的部分由全场排除控制。

完整量子热迹使用[质心与桥路径的截断及主根展开](finite-t-scaleup-limit.md)。固定桥和局部坐标时，三处 $h$ 均趋向零，非静态因子的极限相同。对有界桥应用上述高斯包络。再用迹的 Hölder 平移上界去掉桥的幅度限制。这里 $|z|$ 等于 $h$ 到集合 $\{0,\pm\sqrt{x_r}\}$ 的距离除以 $w$，所以平移 $\eta$ 对 $|z|$ 的改变量至多为 $\|\eta\|_\infty/w=O(s)\|z_{\rm bridge}\|_\infty$。由桥的高斯尾，任意固定次矩都适用此界。于是非静态因子在归一化后相消。

## 3. 内能不能只在井中心代值

扣除同温零场自旋背景后的每站能量核为 $D-T_rD_T=D+T_r x R_T$，光子核为 $M_0 x$。在中央区 $R_T=O(s)$，故除以 $Q$ 后的能量核对固定 $z$ 趋零。在外井有

$$
 R_T(T_r,x)=M_T(T_r)+[-F_T+o(1)](x-x_r).
$$

所以相应的归一化核趋向

$$
 \frac{D-T_rD_T}{Q}\longrightarrow
 (1-r)\mp\frac{2\sqrt b\, F_T}{B}z .
$$

第二项与常数项同阶，在对称高斯积分中恰好消失。用 $|R_T|\le K(\epsilon+|x-x_r|)$ 和上述坐标关系可验证各核都受 $K'(1+|z|^6)$ 控制。例如中央区 $x|R_T|/(s\epsilon)=O((\epsilon/s) z^2)$，外井 $|x-x_r|/\epsilon\le K(|z|+z^2)$。因此可同时取各井的矩极限。

[由截断导数回到完整热均值](finite-t-scaleup-limit.md)的左右割线长 $1/N=O(s\epsilon^2)$，引入的 $T$ 偏移为 $o(\epsilon)$，$\omega$ 偏移给 $M_0$ 的改动为 $o(\epsilon^2)$。二者均不影响上述极限。每站导数的余项 $O((1+\log N)/N)$ 除以 $Q$ 为 $O(\epsilon(1+\log N))\to0$，因为最终 $N=O(\epsilon^{-3})$。光子核按 $P$ 归一化时同样成立。两温的零场自旋背景须各自扣除，裸振子背景每站为 $O(1/N)$。

故两温归一化差在此极限中为

$$
 {\cal P}=p_r-p_{-r},\qquad
 {\cal Q}=(1-r)p_r-(1+r)p_{-r}.
$$

固定 $0<r<1$，两者都随 $c$ 严格增大，且 $\mathcal Q<\mathcal P<1$。当 $c\to\infty$，二者分别趋于 $1,1-r$。因此要求两者相对偏差都小于 $5\%$ 时须有 $0<r<0.05$，过线点由 $\mathcal Q=0.95$ 唯一确定。

## 4. 如何在极限公式中选择对称温窗

令 $\sigma(z)=1/(1+e^{-z})$，$a_\pm=c(r\pm r^2/2)$。在正半轴上 $\sigma$ 凹，因此
$\mathcal P=\sigma(a_-)+\sigma(a_+)-1\le 2\sigma(cr)-1$。要达到 $\mathcal Q\ge0.95$，必须 $cr>\log 39$。在 $0<r<0.05$ 且 $cr>\log 39$ 处

$$
 \log\frac{\sigma'(a_-)}{\sigma'(a_+)}
 \ge cr^2\tanh(a_-/2)>\log\frac{1+r}{1-r}.
$$

第一步对 $-(\log\sigma')'=\tanh(z/2)$ 积分。第二步用 $a_->0.975\log39$ 和 $\log[(1+r)/(1-r)]\le 2r/(1-r^2)$。固定 $c$ 求两次导数给

$$
 \partial_r^2\mathcal Q=
 3c[(1+r)\sigma'(a_+)-(1-r)\sigma'(a_-)]
 +c^2\sum_{\pm}(1\pm r)^3\sigma''(a_\pm)<0 .
$$

因此给定 $c$ 的可行比例构成一个区间。过线所需 $c$ 在 $r\to0$ 与 $r\to0.05$ 均发散，其内部最小值唯一。若有两个极小点，上式的严格凹性就会使两点之间的 $\mathcal Q$ 严格超过目标，允许进一步减小 $c$。[一维数值求优](../../code/tests/test_ft_tc_scaleup_dyn_tangent.py)得到 $r\simeq0.0423420,\ c\simeq131.3874$。这是极限内的对称温窗选择，尚未包含温度设定误差。

## 5. 尺寸含义与数值复核

固定温窗比例 $r$ 和目标过线值 $c$，有

$$
 N\sim \frac{c t}{x_0 B\epsilon^2}
       =\frac{c B t^3 P}{M_0 Q^2}.
$$

例如 $M_T(t)\sim d s^p,\ d>0,\ p>1$ 时，$Q$ 按 $s^{p+1}$ 消失，所用 $N$ 按 $s^{-(2p+1)}$ 增长。$p=2$ 给 $P^{-5}$ 尺度。该代价限于这一类调参路径和两温直接读出，没有对任意测量给出必要下界，也未估计有限 $s$ 的统一误差。

[复核程序](../../code/src/ft_tc_scaleup_dyn_tangent.py)读取[交点记录](../../results/runs/2027-01-01-ft-tc-scaleup/field/fold.json)的 $T_*,b,C,B$ 中值。为单独检验推导，构造测试多项式 $D=x[C(x-x_r)^2-B\epsilon^2\ell_r]$，取 $x_r=b(s-r\epsilon)$、$t=T_*-s$、$\epsilon=s^p$。对 $h\ge0$ 的中央和外侧积分逐段做高斯求积，在能量中保留 $D_T=x[2bC(x-x_r)-B\epsilon(1-r)]$。同时改变阶数与尾部截断，核对冷热差和共存处有序质量。[记录](../../results/runs/2027-01-01-ft-tc-scaleup/dyn/tangent.json)中的三种 $p$ 只测试正规形与极限的相容性。交点参数的借用不构成新截面的微观验证。

在项目根目录运行。输出命令用于首次生成，复算时换用未使用的文件名。

```powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_scaleup_dyn_tangent.py --output results/runs/2027-01-01-ft-tc-scaleup/dyn/tangent.json
& 'D:\codex\quantum-optics-env\python.exe' -m unittest discover -s code/tests -p test_ft_tc_scaleup_dyn_tangent.py
```
