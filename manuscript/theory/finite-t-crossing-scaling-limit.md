# 从调参路径到最早及持续达标的整数尺寸

## 1. 固定读法与结论

这一节把[内层标度](finite-t-scaleup-dyn-tangent.md)和[指定离散参数上的最小尺寸夹区](finite-t-crossing-scaling-necessary.md)联系起来。固定一维周期铁磁链和单模平衡量子哈密顿量
$$
 H_N(\omega)=\omega a^\dagger a-\tfrac15\sum_i Z_iZ_{i+1}
    +\tfrac{\Delta}{2}\sum_i Z_i
    +\tfrac{g}{\sqrt N}(a+a^\dagger)\sum_i X_i .
$$
取 $\hbar=k_B=1$，物理读数处 $\omega=1$，$X_i,Z_i$ 是泡利矩阵。温度始终为正。设 $h=4g\varphi$，$x=h^2$，$f(T,h)$ 为无限自旋链受 $h\sum_i X_i/2$ 时的每站自由能。沿用[已验证的交点邻域](finite-t-crossing-scaling.md)中的函数和常数
$$
 R(T,x)=\frac{f(T,0)-f(T,\sqrt x)}x,\quad
 M(T)=\max_{x\ge0}R(T,x),\quad
 C=-\tfrac12R_{xx,*}>0,\quad B=-M_{TT,-,*}>0,\quad
 b=\frac{F_{T,*}}{2C}>0,
$$
其中 $F=-R_x(T,0)$，星号表示交点，负侧表示从一级线靠近。省略了函数的固定纵场参数。

取任意 $\Delta_s\to\Delta_*$，在该纵场取共存温度 $t=T_c(\Delta_s)-s$，$s\downarrow0$。$T_c$ 为四次项过零温度。每个 $s$ 上取
$$
 X=x_c(t)\sim b s,\qquad m=\frac1{16g^2}=M(t),\qquad
 \epsilon=\frac{|M_T(t)|}{B}>0,\qquad
 \sigma=\operatorname{sign} M_T(t).
$$
假定 $\epsilon=o(s)$。可取入口或出口，也允许方向随 $s$ 变。固定常数 $0<r<0.05$，用同一个 $\Delta_s,g$ 取
$$
 T_\rho=t+\sigma\rho\epsilon,\qquad \rho=\pm r .
$$
约定 $T_r$ 是有序侧，$T_{-r}$ 是正常侧。记 $Y_N=\langle a^\dagger a\rangle/N$、$U_N=\langle H_N\rangle/N$、$u_0(T)=\partial_\beta[\beta f(T,0)]$。测量量仍为
$$
 \mathcal Y_N=\sigma\,\frac{\delta Y_N}{P},\qquad
 \mathcal U_N=\frac{\delta(U_N-u_0)}{|Q|},\qquad
 P=mX,\quad |Q|=tXB\epsilon .
$$
$\delta$ 总是热端减冷端。两量都在 $[0.95,1.05]$ 时称为达标。记 $N_{\min}$ 为最早达标的正整数，$N_{\rm all}$ 为从它起所有正整数都达标的最小尺寸。

**结论。** 对充分小的 $s$，这两个尺寸都存在，且
$$
 \boxed{\quad
 N_{\min}\sim N_{\rm all}\sim
 \frac{c_*(r)t}{XB\epsilon^2}
 =\frac{c_*(r)B t^3 P}{m Q^2}.\quad}
$$
其中 $c_*(r)>0$ 是唯一满足下式的数
$$
 (1-r)p_r(c_*)-(1+r)p_{-r}(c_*)=0.95,\qquad
 p_\rho(c)=\frac1{1+e^{-c(\rho-\rho^2/2)}} .
$$
固定 $M_T(t)\sim d\,s^p$，$d\ne0,\ p>1$ 时，首项为
$c_*(r)B T_*\,s^{-(2p+1)}/(b d^2)$。二次与三次相消分别给五次和七次幂。这里的最小值限定了读出方法和温窗比例，未对任意温窗及任意估计量优化。

令 $c_N=NXB\epsilon^2/t$。仅证明 $c_N\to c\in(0,\infty)$ 时读数的极限，还不能排除 $c_N\to0$ 的异常达标尺寸，或 $c_N\to\infty$ 后再次失效。以下对两端也取联合极限。所有大 $O$ 常数均可在所用小邻域固定，涉及有界子序列时允许依赖该上界。

## 2. 先把一阶与混合导数转移到保留积分

下文 $N\to\infty$。令 $\mathcal L_N=N^{-1}\log Z_N$。使用[有限量子环的质心及桥分解](finite-t-crossing-scaling-quantum.md)。取充分小的固定 $h_0>0$ 和 $L_N=\sqrt{80\log N}$，限制在
$$
 |h|\le h_0,\qquad \|Z\|_\infty\le L_N,\qquad
 \eta=\sqrt{8\beta\omega/N}\,gZ ,
$$
其中 $Z$ 是单位时间布朗桥减去自身时间平均。将时变自旋热迹替换成空间主根幂，保留前因子和同温自旋背景。所得每站对数记作 $\widetilde{\mathcal L}_N$。在提走前因子和零场背景之后，保留积分的归一化平均写作 $\langle\cdot\rangle_c$，权重为
$$
 e^{-N\beta D(x)}G_h,\quad D(x)=x[\omega m-R(T,x)],\quad
 \log G_h=-\tfrac12(\beta\omega)^2\int Z^2+
          N\{\log\lambda[h+\eta]-\log\lambda[h]\}.
$$
$h$ 和桥测度不随 $\beta,\omega$ 改变。以下偏导保持 $N,\Delta,g$ 固定。

**保留积分的精度。** 交点处所有 $|h|\ge h_0/2$ 都有严格正的 $D$，在无穷远至少二次增长。缩小参数盒，利用连续性和范数界，此结论在一个固定实邻域内仍然成立。固定桥时，完整被积函数由迹的 Hölder 不等式和算术几何平均夹在逐时平移后的静态被积函数的时间平均以下。静态积分记作 $I_{\rm st}$，其中包含自旋有限环因子 $1\le r_N(h)\le e^{0.4\beta}$。由时间平移 Jensen 下界，完整积分至少是 $I_{\rm st}$ 的常数倍，且由 $|h|\le1/\sqrt N$ 得 $I_{\rm st}\gtrsim N^{-1/2}$。坏桥的相对质量为 $O(e^{-L_N^2/2})=O(N^{-40})$。好桥的质心移出局部盒时，平移场的模仍至少为 $h_0/2$，对应质量指数小。局部空间转移主根在复邻域内解析并严格隔离，其余根的幂和相对主根幂为 $O(\theta^N)$，$0<\theta<1$。于是
$$
 |\mathcal L_N-\widetilde{\mathcal L}_N|=O(N^{-41})
$$
在上述实邻域内一致成立。对加权矩，在桥的平移上界乘 $\|Z\|_\infty^j$ 后积分，得到每个固定 $j$ 都有 $\langle\|Z\|_\infty^j\rangle_c=O(1)$。

**为何允许比较混合导数。** 不能直接微分上式的误差项。先分别界三阶导数，再作实有限差分。

1. 对保留积分，$\log\lambda$ 在常场的线性泛函对零均值增量消失。沿振幅展开后，从二次项开始，乘 $N$ 后一致为 $O(\|Z\|_\infty^2)$。在 $\beta,\omega$ 的固定复圆上同样成立，故 $\log G_h$ 及前三阶偏导皆为 $O(\|Z\|_\infty^2)$。其余对数权重及前三阶偏导为 $O(N)$。对积分作商法则及乘积法则，阶数 $j=1,2,3$ 的每站对数偏导为 $O(N^{j-1})$。
2. 对完整热迹，先在光子数不超过 $K$ 的子空间取压缩。对复参数 $\gamma,\nu$，切片乘积和 Schatten 范数的 Hölder 不等式给
   $$
    \left|\operatorname{Tr} e^{-\gamma H_{N,K}(\nu)}\right|
    \le \operatorname{Tr} e^{-(\Re\gamma)H_{N,K}
             (\Re(\gamma\nu)/\Re\gamma)} .
   $$
   具体地，把指数分成厄米部与反厄米部，每个反厄米指数幺正，在 $j$ 个切片上各取 $j$ 范数后再取极限。右侧由极小极大原理不超过未截断的实配分函数。实参数下压缩迹随 $K$ 趋向完整热迹，因有限光子态为二次型核，且特征值逐个自上收敛。对每个固定 $N$，上述局部一致界给出复邻域的正规族，任一收敛子列在实开集上都有同一极限，逐变量用解析唯一性即得完整热迹的解析延拓和同一模界。
3. 在固定紧实邻域，$|\partial_\beta\log Z_N|+|\partial_\omega\log Z_N|=O(N)$。这由 $H_N\ge c\,a^\dagger a-CN$、真空试探下界和相邻两点的实凸性得到。具体地，$\log Z_N$ 的上下界都是 $O(N)$，对 $\beta,\omega$ 分别凸，内盒的斜率由外盒的割线控制。故在中心为实点、半径 $1/N$ 的双复圆盘内，热迹除以中心值后模有统一上界。再缩至半径 $\kappa/N$，由柯西估计可令此比值距 1 小于 $1/2$，$\kappa>0$ 与 $N$ 无关。取对数再用柯西估计，得 $\mathcal L_N$ 的同阶偏导同样为 $O(N^{j-1})$。

取差分步长 $a=N^{-5}$。对混合偏导用四个角的矩形差商，差商与中心微分之差为 $O(aN^2)$，替换每站对数引入 $O(N^{-41}/a^2)$。一阶差商的误差更小。因此完整与保留的每站对数，其一阶偏导和 $\beta,\omega$ 混合偏导均相差 $O(N^{-3})$。这里使用的光子压缩只用于建立解析界，最后取了 $K\to\infty$。

由 $Y_N=-\partial_\omega\mathcal L_N/\beta,\ U_N=-\partial_\beta\mathcal L_N$，得到在 $\omega=1$ 的一致估计
$$
 Y_N=m\langle x\rangle_c+O(1/N),\qquad
 U_N-u_0=\langle E(x)\rangle_c+O(1/N),\qquad
 E(x)=D(x)+T xR_T(T,x).
$$
余项中包含桥权和前因子的导数。更精确地，若将它们写成 $Y_N=m\langle x\rangle_c+N^{-1}\langle A\rangle_c+O(N^{-3})$，则 $A$ 及其 $\beta$ 偏导均为 $O(1+\|Z\|_\infty^2)$，最后的误差对 $\beta$ 求导仍为 $O(N^{-3})$，由上面的混合偏导界保证。

## 3. 尺寸不足以分离三个井时

对 $|\rho|\le r$，令 $x_\rho=x_c(T_\rho)$、$M_\rho=M(T_\rho)$、$\ell_\rho=\rho-\rho^2/2$。因 $\epsilon=o(s)$，整段仍在一级侧。由驻点及其光滑性，
$$
 \begin{aligned}
 x_\rho&=X+O(\epsilon),\\
 M_\rho-m&=B\epsilon^2\ell_\rho+o(\epsilon^2),\\
 M_T(T_\rho)&=\sigma B\epsilon(1-\rho)+o(\epsilon),\\
 D(x)&=x\left[m-M_\rho+C_\rho(x)(x-x_\rho)^2\right],\\
 C_\rho(x)&=-\int_0^1(1-u)R_{xx}(T_\rho,x_\rho+u(x-x_\rho))\,du.
 \end{aligned}
$$
缩小 $h_0$ 后，$C_\rho$ 有统一正下界。各式余项在此温段一致成立。

先考虑 $Ns^3$ 有界。若 $N$ 保持有界，紧盒内 $Y_N$ 的温度导数有界，故 $\mathcal Y_N=O(\epsilon/s)\to0$。若 $N\to\infty$，则
$$
 \langle x^j\rangle_c=O(N^{-j/3})
$$
对固定正整数 $j$ 成立。事实上，在 $|h|\le N^{-1/6}$ 有 $N|D|=O(1)$，故静态质量至少为 $N^{-1/6}$ 的常数倍。$x$ 大于 $s$ 的充分大常数倍且仍在小场盒内时，$D\ge c_1 x^3$。于是静态积分的 $2j$ 次场矩除以质量后为 $O(N^{-j/3})$，远场指数小。对桥作平移时用 $|h|^{2j}\le C_j(|h+\eta|^{2j}+|\eta|^{2j})$ 和桥矩界，即得同阶结论。

由 $|R_T(T_\rho,x)|\le C_1(\epsilon+|x-x_\rho|)$ 有 $|E(x)|\le C_2 x(s+x)$。对保留积分求导，
$$
 \partial_\beta\langle x\rangle_c
 =-N\operatorname{cov}_c(x,E)+
    \operatorname{cov}_c(x,\partial_\beta\log G_h)=O(1).
$$
第一项由 $N(s\langle x^2\rangle_c+\langle x^3\rangle_c)=O(1)$ 控制，第二项用桥矩。第 2 节中 $N^{-1}\partial_\beta\langle A\rangle_c=O(1)$，只须用 $E$ 在保留盒内有界和桥的四阶矩。因此完整 $\partial_\beta Y_N=O(1)$，所以
$$
 \mathcal Y_N=O(\epsilon/s)\longrightarrow0 .
$$
即使 $Ns$ 不趋于无穷，结论也成立。这里必须对温差整体估计，两个端点分别只控制到 $O(1/N)$ 在这种情形下不够。

## 4. 已能分离三个井时的统一积分界

以下设 $Ns^3\to\infty$，在 $\rho=\pm r$ 取值。令 $y$ 为 $D_x(y)=0$ 且 $y/s\to b$ 的外井中心，随温端而变。这次直接使用真实极小的位置。令 $x=sv$，则 $D_x(sv)/s^2$ 在 $v=b$ 附近连同一阶导数趋向 $C[(v-b)^2+2v(v-b)]$，其在 $b$ 处有简单零点，斜率 $2Cb>0$。又 $D_x(x_\rho)=m-M_\rho=O(\epsilon^2)$。由中值定理，
$$
 y-x_\rho=O(\epsilon^2/s)=o(\epsilon),\qquad
 D(y)=x_\rho(m-M_\rho)+O(\epsilon^4/s)
     =-XB\epsilon^2(\ell_\rho+o(1)).
$$
用 $y$ 作中心可避免 $c_N\to\infty$ 时将微小位移误差乘上过大的 $N$。

分成中央区 $|h|\le\sqrt y/2$ 和其余两个外区。取对称的半径坐标
$$
 w_N=\frac1{s\sqrt N},\qquad
 z=\begin{cases}
 h/w_N,&\text{中央},\\
 (|h|-\sqrt y)/w_N,&\text{外区}.
 \end{cases}
$$
这里 $w_N/\sqrt s\to0$。在中央区，$|x-x_\rho|$ 一致大于 $s$ 的正倍数，故 $D(x)\ge c_2 s^2x$。外区 $x\ge y/4$ 有
$$
 D(x)-D(y)\ge c_3 x(x-y)^2 .
$$
为验证此式，注意 $D_{xx}(y)/2=Cy+o(s)$，且 $D_{xxx}(\xi)/6=C+o(1)$ 在 $s,\xi\to0$ 时成立。按 $y$ 展开，$(x-y)^2$ 乘的系数为 $Cy+o(s)+(C+o(1))(x-y)$。因 $y+|x-y|=O(x)$，先把 $h_0$ 固定得足够小，再取 $s$ 足够小，就得到所需下界。紧邻 $y$ 时上界同阶。

于是每个区内以相应井底 $D_i$ 为基准，$N\beta[D(x)-D_i]\ge c_4 z^2$。在有限的 $z$ 区间还有相应的有界上界。设 $D_{\min}=\min(0,D(y))$，完整静态质量满足
$$
 I_{\rm st}\asymp w_N e^{-N\beta D_{\min}} .
$$
其中 $\asymp$ 表示比值有与 $N,s$ 无关的正上下界。远离固定小场盒的部分指数小，$w_N\ge N^{-1/2}$。同一比较表明静态归一化后任意固定次 $|z|$ 矩一致有界。

**桥尾与井间质量。** $w_N|z|$ 恰好等于 $h$ 到集合 $\{0,\sqrt y,-\sqrt y\}$ 的距离。平移后 $|z|$ 最多改变 $O(s)\|Z\|_\infty$，比照第 3 节的矩估计，静态矩界传到保留积分，且带任意固定次 $|z|$ 的大桥尾部一致趋零。对任意固定界的桥和 $z$，三井中 $h\to0$，由主根解析性及中心化，
$$
 \log G_h=-\tfrac{\beta^2}{2}\int Z^2+
  4\beta g^2\,D_H^2\log\lambda[h][Z,Z]+O(\|Z\|_\infty^3/\sqrt N).
$$
第二项的 $D_H^2$ 表示时变横场的二次泛函导数。故三井有相同的正桥因子极限。先对有界桥和 $z$ 取极限，再去掉这两个界，桥因子在归一化时相消。这里可先除以 $w_N e^{-N\beta D_{\min}}$，归一化前后的质量均有正的统一上下界。

## 5. 零尺度、有限尺度和无穷尺度

**$c_N\to c\in[0,\infty)$。** 对每个固定 $z$，由 $D$ 的展开，
$$
 N\beta D\ \longrightarrow\
 \begin{cases}
 a z^2,&\text{中央},\\
 4a z^2-c\ell_\rho,&\text{外区},
 \end{cases}
 \qquad a=C b^2/T_* .
$$
两外井各有中央一半的高斯宽度，故总有序质量趋于 $p_\rho(c)$。$x/X$ 在中央趋零，在外区趋 1，且全域由 $C_5(1+z^2)$ 控制。$Ns\to\infty$ 消掉光学的 $O(1/N)$ 项，于是 $\mathcal Y_N\to p_r(c)-p_{-r}(c)$。特别地，$c=0$ 时两端点的有序质量都趋于 $1/2$，光学差趋零。结合第 3 节，这覆盖了 $c_N\to0$ 的任意子序列。

若 $c>0$，则 $Ns\epsilon^2$ 有正下界，能量归一化也可取极限。为同时覆盖下文 $c_N\to\infty$，只假定 $c_N$ 有正下界。中央有
$$
 \frac{x}{X}=O\big((\epsilon/s)^2 z^2\big),\qquad
 |R_T(T_\rho,x)|=O(s).
$$
外区有
$$
 |x-x_\rho|\le C_6\left(\epsilon^2/s+\sqrt{s}\,w_N|z|+w_N^2z^2\right)
 \le C_7\epsilon(1+z^2).
$$
于是两区中 $|D|/|Q|$ 都由 $O(\epsilon)(1+|z|^6)$ 控制。中央的 $T_\rho x R_T/|Q|$ 由 $O(\epsilon/s) z^2$ 控制，外区则由固定多项式控制。另有 $N|Q|\to\infty$。故第 4 节的矩控制允许把归一化能量核一同取极限。

取 $0<c<\infty$，固定 $z$ 时，外区有
$$
 \frac{\sigma E(x)}{|Q|}
 = (1-\rho)-\sigma\frac{2\sqrt b\, F_{T,*}}{B}
      \frac{z}{\sqrt{Ns\epsilon^2}}+o(1).
$$
第二项的期望趋零，因每个外井的极限高斯在 $z$ 上对称。这样无论 $\sigma$ 如何取向，总有
$$
 \mathcal U_N\longrightarrow (1-r)p_r(c)-(1+r)p_{-r}(c).
$$

**$c_N\to\infty$。** 此时 $\rho=r$ 的外井比中央低，$\rho=-r$ 的中央比外井低，两者的无量纲自由能差均为 $c_N(|\ell_\rho|+o(1))$。按第 4 节先除以全局最低井的指数因子，较高井的质量趋零，较低井仍给出有限正质量。$1/\sqrt{Ns\epsilon^2}\to0$，外井能量核的偏心项逐点消失。由同一矩界，
$$
 (\mathcal Y_N,\mathcal U_N)\longrightarrow(1,1-r).
$$
无需假设 $c_N$ 发散得足以压过 $s/\epsilon$ 等其他发散因子，因各井能量核已分别用 $z$ 的固定多项式控制。

## 6. 由序列极限反推最小整数

在 $0<c<\infty$ 上，两个极限读数随 $c$ 严格增加，热读数低于光学读数，且两者都小于 1。热读数对应的有限正尺度函数从 $-r$ 趋向 $1-r>0.95$，故第一节的过线值唯一。

任取 $0<d<c_*(r)$。对充分小的 $s$，所有 $c_N\le c_*(r)-d$ 的整数均不达标，所有 $c_N\ge c_*(r)+d$ 的整数均达标。否则能取到一串反例 $s\downarrow0$，再令 $c_N$ 沿子序列趋于扩展区间 $[0,\infty]$ 中的某一值。有限正极限、零极限与无穷极限分别由第 3 至 5 节排除。最后相邻整数对应的 $c_N$ 间距为 $XB\epsilon^2/t\to0$，再令 $d\downarrow0$ 即得第一节的两个渐近等价。

这里没有给相对误差随 $s$ 消失的统一速率，也未证明实际两温读数在每个有限尺寸上单调。需要明确整数界时应使用[离散参数的区间检验](finite-t-crossing-scaling-necessary.md)及其各自的温点和耦合精度条件。
