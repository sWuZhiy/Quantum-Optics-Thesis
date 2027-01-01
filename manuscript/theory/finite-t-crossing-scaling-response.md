# 用动态磁化率给光场密度建立下界

这是[全量子积分界](finite-t-crossing-roots-gauge.md)下界的补充。设 $\hbar=k_B=\omega=1$，$T=1/\beta>0$，周期环 $N\ge5$，Pauli 矩阵 $X,Y,Z$，$j=-J=0.2$，$D=\Delta/2\in[0,j]$。对固定质心 $c$，令
$$
 H= -j\sum_i Z_iZ_{i+1}+D\sum_i Z_i+hB,\qquad
 B=\tfrac12\sum_i X_i,\qquad h=d c,\quad d=\sqrt{8/N}\,g.
$$
以下热平均都取这个有限环的平衡态。两个应用分别需要配分函数和单时刻物理正交分量 $q=(a+a^\dagger)/\sqrt2$ 的密度。[共用程序](../../code/src/ft_tc_crossing_scaling_response.py)只计算增益，静态输入的界由各自调用者提供。

## 1. 对每一个读数成立的条件高斯下界

零时间平均振子路径 $z$ 的协方差为
$$
 C(s,t)=\beta^{-1}\sum_{n\ne0}W_n e^{i\nu_n(s-t)},\quad
 W_n=(1+\nu_n^2)^{-1},\quad \nu_n=2\pi n/\beta,
 \qquad C(0,0)=V_-.
$$
在 $X$ 基底绕 $X$ 轴调节纵场符号，令非对角矩阵元非正。固定 $h$ 的自旋迹于是给出正路径测度。可按非对角项作时间有序展开，所有插入的翻转权重非负，横向自旋和 $B(s)$ 对角。自旋迹的比为
$$
 \frac{Z_s[h+d z]}{Z_s[h]}
 =\mathbb E_h \exp\left[-d\int_0^\beta z(s)B(s)\,ds\right].
$$
固定 $q=c+u$ 即在振子概率中给定 $z(0)=u$。条件高斯的均值 $m_u(s)=u C(s,0)/V_-$ 仍有零时间平均，协方差为
$C_0(s,t)=C(s,t)-C(s,0)C(0,t)/V_-$。先做条件高斯积分，随后在正自旋路径上用 Jensen 不等式，
$$
 \mathbb E_{z\mid u}\frac{Z_s[h+d z]}{Z_s[h]}
 \ge \exp\left[\frac{d^2}{2}\int_0^\beta\!\!ds\int_0^\beta\!\!dt\,
                   C_0(s,t)\langle B(s)B(t)\rangle_{\mathcal T}\right].
$$
一次项消失源于 $\mathbb E_h B(s)$ 对 $s$ 不变。记每格动态磁化率（dynamic susceptibility）
$$
 \chi_n=\frac1N\int_0^\beta e^{i\nu_n s}\langle B(s)B(0)\rangle\,ds.
$$
插入傅里叶级数，第一项 $C$ 给出 $N\sum_{n\ne0}\chi_n W_n$，秩一项给出 $N\sum_{n\ne0}\chi_n W_n^2/(\beta V_-)$。故对任意 $u$，静态下界中的密度 $f_N(c)\,\gamma_{V_-}(u)$ 可乘上
$$
 G(h)=\exp\left[8g^2\sum_{n=1}^{\infty}
     W_n\left(1-\frac{W_n}{\beta V_-}\right)\chi_n\right].
 \tag{1}
$$
这里 $\gamma_{V_-}$ 表示均值零的正态密度。条件化产生的括号不小于 $1/2$，因为 $\beta V_-$ 至少含 $n,-n$ 两项。只需质量时可先对无条件振子路径积分，协方差用 $C$，式 (1) 中括号取 1。所有指数项非负，保留有限多个正频率就是下界。有限环上 $B(s)$ 有界，振子协方差级数绝对收敛，故上述积分和求和可以交换。

## 2. 两个谱矩

在 $H$ 的能量表象中令 $p_a=e^{-\beta E_a}/Z_s[h]$，$w_{ab}=E_b-E_a>0$。把正负能差成对合并可得
$$
 d\rho(w)=\frac2N\sum_{E_b>E_a}
 (p_a-p_b)\,w_{ab}|B_{ab}|^2\delta_{w_{ab}}(dw),\qquad
 \chi_n=\int\frac{d\rho(w)}{\nu_n^2+w^2},\quad n\ne0.
$$
简并能量只可能贡献零频。引入 Hermitian 算符 $L=i[H,B]$，有
$$
 M_1=\int d\rho=\frac{\langle[B,[H,B]]\rangle}{N},\qquad
 M_3=\int w^2 d\rho=\frac{\langle[L,[H,L]]\rangle}{N}.
$$
Cauchy–Schwarz 不等式给出
$$
 \chi_n\ge\frac{M_1^2}{\nu_n^2 M_1+M_3}.
 \tag{2}
$$
若 $M_3\le C M_1+b$，$C,b\ge0$，则式 (2) 的下界可再换为 $m_1^2/[(\nu_n^2+C)m_1+b]$，其中 $0<m_1\le M_1$。这是因为 $x^2/(a x+b)$ 在 $x>0,a>0,b\ge0$ 上递增。程序的 `third` 返回的是 $C m_1+b$，只用于这一步代入。

## 3. 反射正性和 Pauli 词的符号

下文把连续站点的算符积写作 $ZX,ZZZ$ 等，省去平移平均。以一条键的中心为反射面，记 $\theta$ 为左右镜像并在 $Z$ 表象取元复共轭。对支撑在一侧的矩阵 $A$，
$$
 \langle A\theta(A)\rangle\ge0.
 \tag{3}
$$
这里可直接验证。先绕所有自旋的 $Z$ 轴同时旋转使 $hB$ 的非对角元非正，可用实对角矩阵实现符号变换，保留镜像共轭关系。把对角、非对角部分按时间槽分解，单站时间转移非负。横跨镜面的键在每槽给出 $K_{ss'}=\exp(\delta t\,jss')$，$s,s'=\pm1$，其两个本征值为 $2\cosh(\delta t j),2\sinh(\delta t j)$。分解为实向量外积之和后，偶数环的两条跨界键都可拆开，每个固定外积指标下左右两半的和互为复共轭。奇数环在对侧多一个镜面上的中心站，先固定该站整条 $Z$ 路径，权重非负，它给两边相同的对角因子。$A,\theta(A)$ 都不作用在中心站，仍得绝对值平方。取连续时间极限即得式 (3)，也给出对应半正定型的 Cauchy–Schwarz 不等式。这里用到每半侧至多两个连续站点的算符。

取 $A=Y$ 可知 $\langle YY\rangle\le0$。取 $A=(jZ-D)X$，其中 $X$ 靠近镜面，得到 $\langle(jZ-D)XX(jZ-D)\rangle\ge0$。再取 $Y$ 和 $ZY$ 作交叉项，得
$$
 |\langle ZYY\rangle|,\ |\langle YYZ\rangle|
 \le\sqrt{(-\langle YY\rangle)(-\langle ZYYZ\rangle)}
 \le\sqrt{-\langle YY\rangle}.
$$
直接展开双对易子有
$$
 M_1=2j\langle ZZ-YY\rangle-D\langle Z\rangle.
$$
其下界可取[双站比较](finite-t-crossing-roots-response.md)的结果，或取[压力割线](finite-t-crossing-scaling-measure.md)。

## 4. 控制第三谱矩

$L=j\sum_i(Y_iZ_{i+1}+Z_iY_{i+1})-D\sum_iY_i$。对 $M_3$ 逐词计算 $i[i[H,L],L]$，不相交或反对易站点数为偶数的词对没有贡献。对剩下的词按 $XY=iZ,\ YZ=iX,\ ZX=iY$ 和反序反号相乘，得到
$$
\begin{aligned}
 M_3={}&(32j^3+24D^2j)\langle ZZ\rangle
 -(24Dj^2+4D^3)\langle Z\rangle-24Dj^2\langle ZZZ\rangle\\
 &-(16j^3+8D^2j)\langle YY\rangle+8Dj^2\langle ZYY+YYZ\rangle\\
 &-16j\langle(jZ-D)XX(jZ-D)\rangle\\
 &+h\left[-(16j^2+2D^2)\langle X\rangle+6Dj\langle ZX+XZ\rangle
 -8j^2\langle YXY+ZXZ\rangle\right].
\end{aligned}
$$
第三行由式 (3) 可舍去。令 $C=16j^2+12D^2$，从前两行中扣除 $C M_1$ 后 $ZZ$ 项正好消失。纵场项与 $ZZZ$ 项至多 $32Dj^2-8D^3$。记 $s=-\langle YY\rangle$，含两个 $Y$ 的余项至多
$$
 -16(j^3+D^2j)s+16Dj^2\sqrt{s}
 \le 4D^2j.
$$
设 $z_2\in[0,1]$ 为 $\langle ZZ\rangle$ 的下界，$A=\sqrt{1-z_2^2}$。最后一行每个词都与适当选择的一条 $ZZ$ 键反对易，并且二者的平方都是单位阵。故各词的期望绝对值至多 $A$。对于只翻转一个自旋的 $X,ZX,XZ,ZXZ$，还可用 $|\langle X\rangle|$ 夹住绝对值，因为转到横场为负的 $Z$ 基底后热矩阵逐元非负，另乘 $Z$ 只引入符号。若 $X_0$ 是 $|\langle X\rangle|$ 的任一上界，合起来有
$$
 M_3\le C M_1+32Dj^2-8D^3+4D^2j
 +|h|\left[8j^2 A+(24j^2+12Dj+2D^2)\min(A,X_0)\right].
 \tag{4}
$$
可直接用 $X_0=1$。如有静态压力数据，还可用横场割线收紧。这里所有估计对有限环成立，未将有限环的动态磁化率换成热力学极限。
