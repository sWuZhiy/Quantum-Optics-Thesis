# 用位移尾概率限制同一温窗的联合均值精度

## 1. 得到的必要规模

这里收紧[同一温窗内两个均值都正确的必要条件](finite-t-strong-discrimination.md)。采用文中一维周期量子 Dicke–Ising 链及完整振子，$\omega=\hbar=k_B=1$，$J=-0.2$，交换与纵场用泡利矩阵。固定纵场和**真实共存点** $(t,g)$，只改温度，取 $T_\pm=t\pm\tau$。$\tau$ 沿用[联合热均值充分界](finite-t-strong-size-mean.md)中精确设定的最优已检网格点。取 $Y_B=(\langle n\rangle-n_B)/N$、$n=a^\dagger a$、$n_B=(e^{1/T}-1)^{-1}$，内能密度 $u=\langle H_N\rangle/N$ 扣除零横场无限自旋链的背景 $e_0(T)$。要求
$$
 \left|\delta Y_B-P\right|\le0.05P,\qquad
 \left|\delta(u-e_0)-Q\right|\le0.05Q,
 \qquad \delta A=A(T_+)-A(T_-).
$$
即使能无误差地获得平衡期望值，也有下表的自旋数限制。只要求原始光子数密度差达到 $0.95P$ 的下限时，以下排除仍适用。

| $\Delta$ | 位置 | $\tau$ | 原必要 $N$ | 收紧后必要 $N$ | 同一温窗的充分 $N$ |
|---|---|---:|---:|---:|---:|
| 0.3985 | P 峰 | $1.261\times10^{-6}$ | 186133 | 6244843627 | 1167819350102 |
| 0.3985 | 折中 | $7.486\times10^{-7}$ | 158832 | 5599851947 | 1188966804862 |
| 0.3985 | Q 峰 | $4.8\times10^{-7}$ | 162247 | 6738863056 | 1837710767392 |
| 0.3995 | P 峰 | $3.248\times10^{-7}$ | 312245 | 44497559142 | 10139497943842 |
| 0.3995 | 折中 | $2.09902\times10^{-7}$ | 307188 | 43766832481 | 11691361939152 |
| 0.3995 | Q 峰 | $1.358\times10^{-7}$ | 335350 | 53215698937 | 17813232210136 |

[逐段整数排除记录](../../results/runs/2027-01-01-ft-tc-strong/cold_variance.json)中的必要规模以下全部排除，充分规模及以上沿用原均值保证。二者尚相隔约 187 至 335 倍。这里没有证明必要规模本身可用，也没有优化所有可能温窗。加大 $\tau$、改用不同测量量、同温调耦合或估计相界斜率均须另作分析。此结论不涉及未知标签下的温度判别成功率或有限样本噪声。

## 2. 原始约束为什么还有改进空间

设 $A=n/N$，$C_0^+$ 是温窗内零场自旋热容密度上界。由[积分响应限制](finite-t-strong-discrimination.md#2-同一温窗内的响应限制)及 $\delta n_B>0$，同时满足两个目标的必要条件为
$$
 (0.95P)^2\le N j\sup_{T\in[T_-,T_+]}\operatorname{Var}_T(A),\qquad
 j=\frac{2\tau}{t^2-\tau^2}(1.05 Q+2\tau C_0^+).
 \tag{1}
$$
原方差界把所有自旋路径的力都允许到 $g\sqrt N$。平衡体系处在共存点附近时，强到这一量级的有效静态位移受到自由能代价的抑制。为了将这项抑制用于光子数，需要在同一温带约束真实位移及光子数的关系。

### 2.1 从自旋路径上的条件光子矩到条件位置分布

沿用[实外力路径展开](finite-t-strong-discrimination.md#3-不作-fock-截断的方差估计)。在自旋 $x$ 基底中作符号选择后，翻转贡献非负。每条闭合自旋路径的力 $\xi(s)$ 满足 $|\xi|\le g\sqrt N$，诱导振子演化 $U_\xi$。以该路径的非负翻转权乘 $\operatorname{Tr}U_\xi$ 归一化，记期望为 $\mathbb E$。定义
$$
 \mu_+=-\int_0^\beta\frac{e^{-s}\xi(s)}{1-e^{-\beta}}ds,\qquad
 \mu_-=-\int_0^\beta\frac{e^{s-\beta}\xi(s)}{1-e^{-\beta}}ds,\qquad
 r=\frac{\mu_++\mu_-}{2},\qquad d=\frac{\mu_+-\mu_-}{2}.
$$
两核均积分为 1，故 $r^2,d^2\le B=Ng^2$。设 $u_\xi=\mu_+\mu_-=r^2-d^2$，$m=\mathbb E u_\xi$。由正规序生成式和 $\langle p^2\rangle\ge T$，
$$
 \operatorname{Var}n=n_B(n_B+1)+(1+2n_B)m+\mathbb E u_\xi^2-m^2,\qquad
 \mathbb E d^2\le D_p=(1/2+n_B-T)/2 .
 \tag{2}
$$

令 $q=(a+a^\dagger)/\sqrt2$，$\widehat\varphi=q/\sqrt{2N}$。单条路径的演化未必厄米，但其位置表象的对角核为正，因为它是各段平移谐振子正热核的卷积。取实数 $k$，把
$e^{ikq}=e^{-k^2/4}e^{ik a^\dagger/\sqrt2}e^{ik a/\sqrt2}$ 代入同一生成式，有
$$
 \frac{\operatorname{Tr}(U_\xi e^{ikq})}{\operatorname{Tr}U_\xi}
 =\exp\!\left[ik\sqrt2\,r-\frac{k^2}{2}(1/2+n_B)\right].
$$
这也可直接由各段的高斯核积分得到。故给定路径时，$\widehat\varphi$ 的位置读数是均值 $r/\sqrt N$ 的高斯变量。若该均值的绝对值超过 $\sqrt L$，则读数落在同一侧阈值之外的条件概率至少为 $1/2$。平均后
$$
 \Pr_\xi(r^2>NL)\le 2\Pr_T(|\widehat\varphi|>\sqrt L).
 \tag{3}
$$
这里用到的高斯性质只针对固定的自旋路径。全体路径平均后没有预设峰形或峰数。

### 2.2 对异常大位移单独付出误差

若 $\Pr_\xi(r^2>NL)\le\epsilon$，逐路径有
$$
 u_\xi^2\le r^4+d^4
 \le NL\,r^2+B^2\mathbf1_{r^2>NL}+B d^2 .
$$
代入 $r^2=u_\xi+d^2$ 后取期望，
$$
 \mathbb E u_\xi^2\le NLm+(NL+B)D_p+B^2\epsilon.
$$
将式 (2) 中所有含 $m$ 的项配方，取 $b_+=n_B(T_+)$、$D_+=(1/2+b_+-T_-)/2$，得到整个温窗上的界
$$
 N\operatorname{Var}(n/N)\le N a+b+c/N,
 \quad
 \begin{cases}
 a=L^2/4+g^4\epsilon,\\
 b=L(1+2b_+)/2+(L+g^2)D_+,\\
 c=b_+(1+b_+)+(1+2b_+)^2/4 .
 \end{cases}
 \tag{4}
$$
要让它比原界有用，$L$ 需明显小于 $g^2$，同时 $\epsilon$ 足够小。下面依次构造自由能余量和概率上界。

## 3. 用六站周期环统一限制大横场

对固定 $g$，记 $M=1/(16g^2)$、$x=h^2=16g^2\varphi^2$，$R(T,x)=[f(T,0)-f(T,h)]/x$，$f$ 为无限链自旋自由能密度。待验证的判据为
$$
 R(T,x)\le M-\kappa\quad (x\ge X,\ T_-\le T\le T_+),\qquad \kappa>0.
 \tag{5}
$$
每个 $X$ 都选一条相应的 $\kappa$。这里的 $X$ 是用于压制位移尾部的截面，不要求等于[相图验证](finite-t-strong-peaks.md)里的近场上限。

### 3.1 先扣除常路径子空间

沿用[小环转移不等式](finite-t-strong-cold.md#2-用小周期环约束无限链)，但本节各个配分函数均保留自旋原能量零点。$\lambda(h)$ 是无限链转移主根，$\lambda_0,\mu_0$ 是其常路径压缩矩阵的两个零场根，$\rho=\mu_0/\lambda_0$。空间谱非负且次根至少为 $\mu_0$，故六站环的总配分函数 $Z_6$ 满足
$$
 \left[\frac{\lambda(h)}{\lambda_0}\right]^6
 \le \frac{Z_6(\beta,h)}{\lambda_0^6}-\rho^6
 =1+\sum_{k\ge1}W_k(\beta)y^k,\qquad
 y=\beta x,\quad W_k=\frac{[h^{2k}]Z_6}{\beta^k\lambda_0^6}.
$$
常数项精确为 1。若在 $X\le x\le2$ 上把右端压在 $e^{6(M-\kappa)y}$ 以下，就有式 (5)。更远处由每站横场算符范数得 $R\le1/(2\sqrt x)$，程序检查 $32(M-\kappa)^2>1$ 且 $M-\kappa>0$。

### 3.2 温窗内的系数上界

程序在整个逆温区间 $[\beta_l,\beta_h]=[1/T_+,1/T_-]\subset[6,9]$ 上工作，取其向外包围的中点 $\beta_c$，$\eta=\max|\beta-\beta_c|$。将有序翻转时刻缩放到单位区间。给定 $2k$ 次翻转的闭合路径，$W_k$ 的单条非负贡献正比于
$$
 w(\beta)=\beta^k e^{-\beta E}/\lambda_0(\beta)^6,
 \qquad |E|\le6(0.2+\Delta/2)\le2.4 .
$$
$E$ 为沿路径的对角能量平均。$\log\lambda_0$ 是有限环对数配分函数密度的逐点极限，关于 $\beta$ 凸，且导数绝对值不超过 $0.4$。所以 $\log w$ 凹，切线给出
$$
 w(\beta)\le w(\beta_c)e^{(\log w)'(\beta_c)(\beta-\beta_c)}.
$$
指数的绝对值以 $H_k=(k/6+4.8)\eta$ 为界。对右边展开至一次后求和，保留各路径一次项间的抵消，即得
$$
 W_k(\beta)\le W_k(\beta_c)(1+H_k^2 e^{H_k}/2)+\eta|W'_k(\beta_c)|.
 \tag{6}
$$
对 $k=1,\ldots,44$，用[整数矩阵幂递推](../../code/src/ft_tc_deep_trace.py)算 $\operatorname{Tr}(-H_6)^p$ 中 $h^{2k}$ 的系数，再对 $Z_6$ 和 $\beta\partial_\beta Z_6$ 同步累加至 $p=280$。若 $V_k=[h^{2k}]Z_6$，导数为
$$
 W'_k=\frac{\beta V'_k/(\beta^k\lambda_0^6)+(6\beta e_0-k)W_k}{\beta}.
$$
这里用了 $(\log\lambda_0)'=-e_0$。在复圆 $|h|=1$ 上有 $\|\beta H_6\|_\infty\le9(2.4+3)<49$。结合 Cauchy 系数估计和几何尾和，$V_k,\beta V'_k$ 各自遗漏的绝对值均小于 $128\cdot281\cdot49^{281}/281!<10^{-60}$。独立检查零阶比值 $1+\rho^6$。每步舍入均向区间外扩展。

对剩余场阶，从正的有序翻转路径直接估计。六站总横场翻转项的行和为 $3|h|$，每个 $2k$ 维单纯形体积为 $1/(2k)!$。对角指数至多为 $e^{6\beta(0.2+\Delta/2)}\le\lambda_0^6$。因此 $K=45$，$0\le x\le2$ 时
$$
 \sum_{k\ge K} W_k y^k\le
 y^K\frac{64(9\beta_h)^K}{(2K)!}
 \left[1-\frac{18\beta_h^2}{(2K+1)(2K+2)}\right]^{-1}.
$$
将该系数和式 (6) 的上界依次记作 $\bar W_K$ 与 $\bar W_k$。

### 3.3 一次验号覆盖全部 $x\ge X$

将目标指数函数用 $K$ 阶正项截断从下方逼近，抵消常数项并除以 $y>0$，检验
$$
 H(y)=\sum_{k=1}^K\left[\frac{(6(M-\kappa))^k}{k!}-\bar W_k\right]y^{k-1}>0.
$$
对二次及更高次的负系数，由高到低用 $y\le 2\beta_h$ 折入低一次项。例如 $a_j<0$ 时用 $a_j(2\beta_h)y^{j-1}$ 替代 $a_j y^j$。替代后的下界多项式在正半轴凸，所以只要它和它的一阶导数在 $y=\beta_l X$ 均严格为正，即可覆盖整个 $[X,2]$。各个保留的 $\kappa$ 均重新代入验证，未假设搜索找到最优余量。

## 4. 将自由能余量转换为真实位移尾界

现在假设已知 $N\ge N_0\ge10^5$。由正转移核收缩，$6\le\beta\le9$ 时自旋环热迹相对于无限链主项的比值在 $[1,1+10^{-20}]$ 内。此处 $e^{0.4\beta}<100$ 及 $0.99^{100}<1/2$ 足以核验该尺寸。

令 $D(T,\varphi)=x[M-R(T,x)]$，取
$$
 s=\sqrt{\frac{30}{4N_0 T_-}},\qquad
 L=(\sqrt{M X}+s)^2 .
$$
对 $|\widehat\varphi|>\sqrt L$ 使用[真实读数外扩上界及全轴质心下界](finite-t-strong-size.md)，保留物理距离 $s$ 后的外扩事件是 $|\varphi|>\sqrt{MX}$。无截断量子因子的比值由 $G=(1+10^{-20})2T_-\sinh[1/(2T_-)]$ 控制，外扩漏项至多 $2e^{-30}$。外扩域内有式 (5)，即 $D\ge\kappa\varphi^2/M$。另一方面，自旋自由能对线性场为偶凹函数，故 $R\ge0$ 和 $D\le\varphi^2$，使辅助归一化积分至少为 $\sqrt{\pi T/N}$。因此
$$
 \frac{\int_{|\varphi|>\sqrt{MX}} e^{-ND/T}d\varphi}
 {\int_{\mathbb R}e^{-ND/T}d\varphi}
 \le\sqrt{\frac{M}{\kappa}}\,
 \operatorname{erfc}\!\sqrt{\frac{N\kappa X}{T}}
 \le\sqrt{\frac{M}{\kappa}}e^{-N_0\kappa X/T_+}.
$$
最后一步可在高斯尾积分中把变量写成下限加非负偏移。结合式 (3) 即可在式 (4) 中取
$$
 \epsilon=2G\left[\sqrt{M/\kappa}\,e^{-N_0\kappa X/T_+}+2e^{-30}\right].
 \tag{7}
$$
以上各上界适用于所有更大的整数 $N$。程序对超过 32 的正衰减指数用 $e^{-32}$ 代替真实更小的指数项。

## 5. 逐段排除与独立复核

起点取[原约束](../../results/runs/2027-01-01-ft-tc-strong/discrimination.json)已验证的必要 $N_0$。对某个 $(X,\kappa)$，以该 $N_0$ 算 $L,\epsilon$ 和式 (4) 的 $a,b,c$。由式 (1)，必须有
$$
 (0.95P)^2\le j (Na+b+c/N_0).
$$
右侧随 $N$ 线性增加。若当前必要规模小于
$\left\lceil [(0.95P)^2/j-b-c/N_0]/a \right\rceil$，
就用向下包围的商取上整，将其前一整数代回严格验失败，再以新的必要规模继续。随着 $N_0$ 增大，式 (7) 可以容许更低的 $X$，进而压低 $a$。这样排除的整数区间首尾衔接。没有从某几个有限环的实际读数外推单调性。

[独立测试](../../code/tests/test_ft_tc_strong_cold_variance.py)用符号相反的两段外力验证条件位置特征函数和光子矩，此时 $u_\xi<0$。另用六站张量积矩阵的直接热谱，在每个温窗两端及多个场强核对级数上界。浮点矩阵只作诊断。正式记录中逐个重验多项式正号、所有排除区间及其末端的有理数不等式。

[生成程序](../../code/src/ft_tc_strong_cold_variance.py)随输出记录基线、源文件和输入 SHA-256，无随机步骤。复算须用空闲输出路径。

```powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_strong_cold_variance.py `
  --input results/runs/2027-01-01-ft-tc-strong `
  --output results/runs/2027-01-01-ft-tc-strong/cold_variance.json
& 'D:\codex\quantum-optics-env\python.exe' -m unittest discover -s code/tests -p test_ft_tc_strong_cold_variance.py
```
