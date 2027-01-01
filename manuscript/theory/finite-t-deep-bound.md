# 有限量子腔的热背景与跨界均值

## 1. 先分清要扣除的量

在周期链、平衡 Gibbs 态和 $\hbar=k_B=1$ 下，使用泡利矩阵写
$$
 H_N=\omega a^\dagger a-0.2\sum_i\sigma_i^z\sigma_{i+1}^z
       +\frac{\Delta}{2}\sum_i\sigma_i^z
       +\frac{g}{\sqrt N}(a+a^\dagger)\sum_i\sigma_i^x.
$$
实际读出时 $\omega=1$。下文临时改变 $\omega$ 只用于计算导数，固定 $g,\Delta$，不随频率重新缩放。用 $q=(a+a^\dagger)/\sqrt2$、$p=(a-a^\dagger)/(i\sqrt2)$ 表示正交分量（quadrature）。记
$$
 Y=\langle n\rangle/N,\quad n_B=(e^{\omega/T}-1)^{-1},\quad
 Y_B=Y-n_B/N,\quad
 Z=\frac{\langle q^2-p^2\rangle}{2N}
   =-\frac{\langle H_{\rm int}\rangle}{2N\omega}.
$$
末式来自 $\langle i[H_N,(qp+pq)/2]\rangle=0$。$Z$ 是二阶矩差，不能直接用某一支的中心方差代替。$g=0$ 时 $Y_B=Z=0$。有限环未加破缺源时 $\langle q\rangle=0$，折叠位移的正负两支或取平方才有意义。光子跳幅 $P$ 指热力学极限中非零平衡分支与正常分支的**每站相干光子数差**，位移跳幅是 $\sqrt P$。有限 $N$ 的热平均随温度平滑，单点 $Y_B$ 或 $Z$ 都不是 $P$。

### 两种扣除方式相差多少

对完整振子有
$$
 \frac T\omega\le\langle p^2\rangle\le\frac12+n_B,\qquad
 0\le Z-Y_B=\frac{1/2+n_B-\langle p^2\rangle}{N}
   \le\frac{1/2+n_B-T/\omega}{N}.
$$
这里给出证明。按能量本征态 $i,j$ 展开，热概率为 $r_i$。对 $\nu=E_j-E_i>0$ 赋权 $2(r_i-r_j)\nu|q_{ij}|^2/\omega$。由 $[H_N,q]=-i\omega p$ 有 $|p_{ij}|^2=(\nu/\omega)^2|q_{ij}|^2$，简并块中 $p_{ij}=0$。两个双对易子 $[q,[H_N,q]]=[p,[H_N,p]]=\omega$ 的热平均分别给出权重和为 1 以及 $u=(\nu/\omega)^2$ 的加权平均为 1。有限自旋空间下振子加线性势仍有离散谱与有限热矩，双对易子可在振子解析向量上计算，再取谱和。得到
$$
 \langle p^2\rangle=\tfrac12\mathbb E[\sqrt u\,\coth(c\sqrt u)],\qquad c=\omega/(2T).
$$
下界由 $z\coth z\ge1$ 得到。上界用凹性和 Jensen 不等式。对 $u$ 求两次导后，非正的条件等价于
$\sinh^2 z\cosh z+z\sinh z-2z^2\cosh z\ge0$，其中 $z=c\sqrt u$。
该式中 $z^{2k}/(2k)!$ 的系数为 $(9^k-1)/4+2k-2(2k)(2k-1)$，$k=1,2$ 时为零，$k\ge3$ 为正。正谱测度的思路及下文相干态迹不等式的出处见[原文核读](../../literature/reading-list.md#有限量子腔读出的不等式来源)。

因此裸腔普朗克数只去掉可独立标定的热占据。两种读数仍包含物质与腔相关的平滑涨落，例子见[完整有限环](finite-t-deep-light.md)。在本次温区，任意两点由 $Y$ 改成 $Y_B$ 或 $Z$ 时读数差的改变量至多 $1/N$。投影 Fock 空间会改变对易子，以上恒等式用于无限振子，有限矩阵另保留边界项。

## 2. 有限环和无限链之间的统一界

取实位移 $\varphi=q/\sqrt{2N}$，$x=(4g\varphi)^2$，$M=1/(16g^2)$，以 $f_0(T)$ 表示零横场无限链每站自由能。沿用[共存支](finite-t-deep-peaks.md)中的 $R(T,x)$，令
$$
 D=x[\omega M-R(T,x)],\qquad m=\min_\varphi D,\qquad F_\infty=f_0+m.
$$
先固定实横场。将场符号旋转至非负路径权重，纵场和单点闭路径权重并入正测度 $\mu$，空间转移核为
$K(s,u)=\exp(0.2\int_0^\beta s(t)u(t)\,dt)$，$s,u=\pm1$。指数逐次幂为张量积的 Gram 核，故谱非负。直接积分对角得到迹，常函数的 Rayleigh 商由 Jensen 不等式至少为 $\mu(1)$，因为两独立路径内积的均值是平均路径的平方积分。主根 $\lambda$ 因此满足 $\operatorname{Tr}K/\lambda\le e^{0.2\beta}$。

以正特征函数 $\psi$ 归一化得到的转移概率
$K(s,u)\psi(u)d\mu(u)/[\lambda\psi(s)]$ 共同支配
$e^{-0.4\beta}\psi(u)d\mu(u)/\int\psi\,d\mu$。
去掉该公共部分后，转移算子对函数振幅的收缩因子至多 $1-e^{-0.4\beta}$。核有界，$\psi$ 一致正，其余非零本征函数可取有界代表。于是对任意实场
$$
 1\le \operatorname{Tr}K^N/\lambda^N
 \le 1+e^{0.2\beta}(1-e^{-0.4\beta})^{N-1}
 \le 1+10^{-20}\quad(\beta\le12,\ N\ge10^6).
$$
最后一步用 $e^{4.8}<128,\ e^{2.4}<12$。这是对自旋轨迹的有限环余量，不含腔自由度。

记 $\mathcal Z_N=\operatorname{Tr}\exp(-H_N/T)$。对完整光场可夹住
$$
 I=\sqrt{\frac{NT}{\pi\omega}}\int_{\mathbb R}e^{-N(D-m)/T}\,d\varphi,\qquad
 I\le\mathcal Z_N e^{NF_\infty/T}\le e^{\omega/(2T)}(1+10^{-20})I .
$$
下界来自相干态分解，取 $\alpha=\sqrt N(\varphi+i\pi_0)$，各点对相应的自旋本征态用标量 Jensen，再积分 $\pi_0$。上界把哈密顿量分为动能 $\omega p^2/2$ 与矩阵势 $V(q)=\omega(q^2-1)/2+H_{\rm spin}(4g\varphi)$。Golden–Thompson 不等式给出的对角动能热核是 $(2\pi\beta\omega)^{-1/2}$。上界的常数来自振子零点项。上下界控制配分函数，不能直接给任意位置窗乘同一个常数。窗概率还需[带平滑的迹不等式](finite-t-deep-bins.md)。

## 3. 将配分函数的误差做成与尺寸无关的常数

[程序](../../code/src/ft_tc_deep_bound.py)在两个纵场各选两处固定 $g$，解实际共存温度 $T_c$ 和 $x_0=x_c$。在共存点 $R=M,\ R_x=0$。读数名义温度为 $T_0\pm\tau$，设 $o$ 包含 $T_c-T_0$ 的绝对值和测温误差。令 $h_0=\tau-o>0$，温度割线步长 $s=0.97 h_0$，频率割线步长 $\eta=0.97h_0 r/M$。只需分别沿两条轴移动一步。

取 $d=\tau+o+s$，在温带 $|T-T_c|\le d,\ 0\le x\le X$ 用区间求出
$$
 0<b\le -R_{xx}\le B,\quad 0<r\le R_T,\ R_T+xR_{xT}\le L,\qquad |R_{xT}|\le L_1 .
$$
这里 $r,L$ 同时约束中间两个量。全场排除已知 $x\ge X$ 时 $R<R(T,0)$。所有频率割线满足 $\eta M<rh_0$，温度割线满足 $s<h_0$，因而均在原来的相区。下文 $y$ 的定义分两种。

- 低温侧 $\omega M>\max R$，最小点是零。令 $y$ 为 $R$ 的最大点，有 $|y-x_0|\le d L_1/b$，来自 $R_x=0$ 和中值定理。
- 高温侧令 $y$ 为 $D$ 的最小点。相对共存曲线上的 $D_0$，扰动对 $x$ 的导数严格为负。因此 $D(x_0)<0$，$x<x_0$ 不可能优于 $x_0$。在 $x\ge x_0$，$D_0'(x)\ge b x_0(x-x_0)$，从而 $0<y-x_0\le(d L+\eta M)/(b x_0)$。驻点处 $R_x(y)<0$，$R$ 严格凹使该侧驻点唯一。

记两种位移上界的较大者为 $\delta$，$y_0=x_0-\delta,\ y_1=x_0+\delta$。远场 $x\ge X$ 的 $D/x$ 至少为 $b x_0^2/2-d L-\eta M$，程序核验此量大于 $b y_0^2/8$，也核验 $1.5y_1<X$。在 $x\le X$，低温侧用 $R(y)\ge R(x)$ 及严格凹性，高温侧用驻点关系
$$
 D(x)-m=x[R(y)+R_x(y)(x-y)-R(x)]-R_x(y)(x-y)^2 .
$$
均给出下界 $b x(x-y)^2/2$。令 $H=4g\varphi$，在 $x\le y/2$ 取 $b y_0^2 H^2/8$，其余内区取 $b y_0^2(|H|-\sqrt y)^2/4$。把各积分延到整轴，$\sqrt8+4<7$，故 $I\le7T/(4g\sqrt{\omega b}\,y_0)$。

反向只需要一个最小点附近的上界。低温侧在零附近用 $C_{\rm c}=Bx_0^2/2+dL+\eta M$ 乘 $H^2$。高温侧在 $y/2\le x\le1.5y$，用
$C_{\rm h}=5y_1(3By_1/4+B\delta+dL_1)$ 乘 $(H-\sqrt y)^2$，其中 $5>(1+\sqrt{1.5})^2$。取 $C=\max(C_{\rm c},C_{\rm h})$。核验 $NCy_0\ge25T$ 后，半径 $\sqrt{T/(NC)}$ 内上述界有效。由 $\int_{-1}^1 e^{-u^2}du\ge 4/3$ 得 $I\ge0.185T/(g\sqrt{\omega C})$。

两端及所有辅助点共用 $I_-\le I\le I_+$。定义 $\widetilde F_N=F_N+(T/N)\log I_-$，则
$$
 F_\infty-B_0/N\le\widetilde F_N\le F_\infty,\qquad
 B_0\ge \omega/2+T[\log(I_+/I_-)+10^{-20}].
$$
增加的线性项同时在 $\partial_\omega F$ 与 $F-T\partial_T F$ 中消失。频率与温度各自的凹性也保持。每条割线只需承担一次 $B_0/N$ 的函数值误差。

## 4. 由均值提取跳幅及潜热

记 $e=B_0/N$，$\Delta$ 作为差分下标时指高温读数减低温读数。用 $\partial_\omega F_N=Y$ 和凹函数两边的割线夹导数。低温侧 $Y$ 在 $[0,e/\eta]$。高温侧无限链频率导数为 $My\ge P$，将 $y-x_0$ 的上界沿频率割线积分给出因子 $1/2$。故 $Y,Y_B,Z$ 的读数差都在
$$
 \left[P-\frac{2e}{\eta}-\frac1N,\quad
 P+\frac{M[(\tau+o)L+\eta M/2]}{b x_0}+\frac e\eta+\frac1N\right].
$$

内能密度 $U_N=F_N-T\partial_TF_N$。用零场自旋背景 $u_0=f_0-T f_0'$ 校正。零横场二态转移矩阵的主根除以全下权后为
$\lambda_0=1+2w^2/(1-v+\sqrt{(1-v)^2+4w^2})$，
其中 $v=e^{-\Delta/T}$，$w=e^{-(0.4+\Delta/2)/T}$。故
$u_0=-0.2-\Delta/2+T^2\partial_T\log\lambda_0$，其热容 $c_0=u_0'=-T f_0''$ 用二阶自动微分求出。

高温侧 $\partial_T m=-yR_T(T,y)$，低温侧 $m=0$。对名义温度 $T_\pm=T_0\pm\tau$，取
$$
 \widehat Q=[U_N(T_+^{\rm act})-U_N(T_-^{\rm act})]-[u_0(T_+)-u_0(T_-)] .
$$
程序先夹住高温中心 $m\in[-(\tau+o)y_{\max} L,0]$，再加上 $T_+^{\rm act}\,\bar y\,[R_T]$。这里 $[R_T]$ 在全部可达的 $y$ 上取值，
$y_{\max}=x_0+dL/(b x_0)$，
$\bar y\in[x_0,x_0+(\tau+o+s/2)L/(b x_0)]$ 是温度割线内的平均位置界。对这个区间两端再扩展
$$
 2e(1+T_{\max}/s)+s\,T_{\max}\max c_0/T_{\min}
 +2\epsilon_T\max c_0 .
$$
第二项来自两个单侧平均斜率各付出 $s\sup|f_0''|/2$，最后一项是扣除温度读数的误差。若不扣自旋背景，去掉最后一项并加回 $2(\tau\pm\epsilon_T)[c_0]$。这解释了为什么去掉空腔光子还不足以用总能量差估计潜热。

[结果](../../results/runs/2027-01-01-ft-tc-deep/bound.json)为相对实际共存 $P,Q$ 的联合条件，固定耦合偏差至多 $5\times10^{-13}$，两个温点各自偏差至多 $2.5\times10^{-10}$。每站在给定半窗网格上选充分 $N$ 最小者，另存未选项、未经校正的能量差和定长比较。只约束精确热平均值，未计测量统计。两次制备不要求同一半窗，但每次的光子和能量共用同一对温点。对抽样问题另见[中位数读出](finite-t-deep-readout.md)。
