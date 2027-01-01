# 两个经典 Ising 链的上界与孤立自旋对的下界

本页是[周期场相似变换](finite-t-crossing-roots-gauge.md)和[非零频谱矩](finite-t-crossing-scaling-response.md)之间的补充。取自旋环，$j=-J>0,\ d=\Delta/2\ge0,\ b=|h|/2$，$0<T=1/\beta$。把符号用全局旋转吸收，恒场自旋哈密顿量写成

$$
 H=-j\sum Z_i Z_{i+1}-d\sum Z_i-b\sum X_i .
$$

此处 $X,Y,Z$ 是泡利矩阵，$Z_i$ 的期望按这一旋转后的正纵场取值。程序中的 $j=0.2$。下文的 $d$ 专指纵场能量，和相似变换页里的光场缩放不同。

## 1. 两类耦合的比较原理

考虑任意有限系统的压强
$$
 \psi=\frac{1}{N}\log\operatorname{Tr}
 \exp\left(\sum_A u_A X_A+\sum_A v_A Z_A\right),
 \qquad u_A,v_A\ge0,
$$
其中 $X_A$ 是 $A$ 中各站的 $X$ 之积，$Z_A$ 同理。一个 $X$ 串的热平均随 $u$ 的每个分量非减、随 $v$ 的每个分量非增。$Z$ 串的方向相反。给出所用的 Griffiths–Kelly–Sherman 型不等式在此量子模型中的直接证明。

对每个站复制两份，写 $X^\pm=X\otimes1\pm1\otimes X$，$Z^\pm$ 类似。在复制空间的基底
$$
 (00+11)/\sqrt2,\ (00-11)/\sqrt2,\quad
 (01+10)/\sqrt2,\ (10-01)/\sqrt2
$$
中，$X^+,X^-,Z^+,-Z^-$ 都逐元素非负。把每个串的两份之和写成局部正负算符的乘积和，负算符出现偶数次，所以每项逐元素非负。串的两份之差含奇数个负算符，对 $X$ 串逐元素非负，对 $Z$ 串逐元素非正。设原指数为 $L$，$L^{\oplus}=L\otimes1+1\otimes L$。对两个串 $A,B$ 的热平均微分给出的连接 Duhamel 相关正好是

$$
 \frac{1}{2(\operatorname{Tr} e^L)^2}
 \int_0^1\operatorname{Tr}
 [A^- e^{tL^\oplus} B^- e^{(1-t)L^\oplus}]\,dt .
$$

两指数逐元素非负。因此同类导数非负，异类导数非正。此结果无需两个串对易。单个热平均非负也可由在各自对角基中展开另一类非对角翻转得到，或先删去本类所有耦合再利用同类单调性。

## 2. 给非零频响应的静态下界

### 2.1 双站、单站下界

令 $H_0$ 是所需 $|h|$ 的上界。由比较原理，先把横场取到 $H_0$，为下界 $\langle Z_iZ_{i+1}\rangle$ 删除所有纵场和除这一条键外的空间耦合。留下的两站哈密顿量有两个能级 $\pm j$ 和另两个能级 $\pm r,\ r=\sqrt{j^2+H_0^2}$。对配分函数 $2(\cosh\beta j+\cosh\beta r)$ 的对数作 $j$ 导数再除以 $\beta$。为下界单站磁化强度，删除所有空间键，只留下单站能级 $\pm v,\ v=\sqrt{d^2+H_0^2/4}$。于是

$$
 c_{\rm L}=\frac{\sinh(\beta j)+(j/r)\sinh(\beta r)}
                  {\cosh(\beta j)+\cosh(\beta r)}
 \le\langle Z_iZ_{i+1}\rangle,\qquad
 m_{\rm L}=\frac{d}{v}\tanh(\beta v)\le\langle Z_i\rangle .
$$

$v=0$ 时取零。反过来，删除所有 $Z$ 项给
$|\langle X_i\rangle|\le\tanh(\beta H_0/2)$。这些界没有用到固定能量参数下的温度单调性。

### 2.2 横向虚部的符号

另一条只用到空间正转移核的论证适用于任意奇偶尺寸。令
$C(\tau)=\langle Z_i(\tau)Z_{i+1}\rangle$，$Z_i(\tau)=e^{\tau H}Z_i e^{-\tau H}$。对 $Z$ 基底的离散时间路径，空间转移矩阵 $K$ 是铁磁单键矩阵张量积再作非负对角合同变换，故半正定。时间槽上插入自旋值记作实对角矩阵 $M_\tau$。有
$$
 C(\tau)=\frac{\operatorname{Tr}(M_\tau K M_0 K^{N-1})}{\operatorname{Tr}K^N}
 \le C(0).
$$
这里先对离散近似写等号，右边应用 Hilbert–Schmidt 不等式于 $K^{(N-1)/2}M_\tau K^{1/2}$ 与同一零时间表达式，并用时间平移不变性。取连续极限保持不等式。$C'(0^+)=\langle[H,Z_i]Z_{i+1}\rangle=0$，因为被测算子为实反对称矩阵，热态为实对称矩阵。把一个对易子沿迹移到另一侧得
$$
 C''(0^+)=-\langle[H,Z_i][H,Z_{i+1}]\rangle
          =h^2\langle Y_iY_{i+1}\rangle\le0.
$$
$h=0$ 时直接由对角热态得 $\langle Y_iY_{i+1}\rangle=0$。因此对于 $B=\sum X_i/2$，
$$
 M_1=\frac{\langle[B,[H,B]]\rangle}{N}
 =d\langle Z_i\rangle+2j\langle Z_iZ_{i+1}-Y_iY_{i+1}\rangle
 \ge d m_{\rm L}+2j c_{\rm L}.
$$
[双站程序](../../code/src/ft_tc_crossing_roots_response.py)的 `pair_floor` 返回这三个下界。传给[三阶矩公式](finite-t-crossing-scaling-response.md)时，把 $c_{\rm L}$、$m_{\rm L}$ 用于相应下界，横向单站平均用上界。若三阶矩满足 $M_3\le cM_1+b_0$，只在
$M_1^2/[(\nu^2+c)M_1+b_0]$ 这个递增表达式中以 $M_1$ 的下界代入分母和分子。

### 2.3 量子质量下界

[程序](../../code/src/ft_tc_crossing_roots_detect_modes.py)使用前 32 个正频。以 $\chi_n$ 表示每站 $B$ 的连通横场响应，取其已证下界 $\underline\chi_n$。任意 $\omega>0$ 下有
$$
 F_{\rm L}=\exp\left(8g^2\sum_{n=1}^{32}w_n\underline\chi_n\right),
 \qquad w_n=\frac{\omega}{\nu_n^2+\omega^2}.
$$
这是完整配分函数相对于对应静态质量的下界因子，只应用在指定的 $|h|\le H_0$。若需逐位置的静态质量与高斯卷积下界，改为
$w_n[1-w_n/(\beta V_-)]$，其中 $V_-$ 是原振子非零模方差。这两个公式分别用自由振子非零模的协方差与在固定读数下的条件协方差，见[条件平均推导](finite-t-crossing-scaling-response.md)。高频项非负，舍弃后方向不变。

## 3. 用两条经典链替代最坏算子范数

### 3.1 单时刻的压强比

设 $Y$ 为周期相似变换使用的标量。在变换后的 Hermitian 部分中，平行于原哈密顿量的纵场键强度变为 $j\cosh^2 Y$，纵场为 $d\cosh Y$，另有 $+j\sinh^2Y\sum Y_iY_{i+1}$。取 $Z$ 基底，在每条虚时翻转路径上对最后一项逐矩阵元取绝对值。新的非对角项可取
$-j\sinh^2Y\sum X_i X_{i+1}$。由于单站横场可先用全局旋转取负，逐路径三角不等式给出该替代后的配分函数上界。这里改变的是式 (1) 中对 Hermitian 指数的估计，反 Hermitian 部分照旧先用酉因子控制。

记该时刻的横场模为 $H$。从原恒场热迹出发，逐次打开额外的 $Z$ 键、$Z$ 场与 $X$ 键。按第 1 节，前两类对数热迹导数可在没有 $X$ 项的经典 $Z$ 链上取上界。第三个导数可在没有 $Z$ 项的经典 $X$ 链上取上界。各自再沿本类耦合增大的方向取终点，令 $|Y|\le U$。若 $H\le H_{\max}$，每站对数热迹相较原恒场至多增加
$$
 \beta\{j\sinh^2Y(c_Z+c_X)+d(\cosh Y-1)m_Z\}
 \le \beta A_*Y^2,
 \quad A_*= j S(U)^2(c_Z+c_X)+\tfrac d2 S(U/2)^2m_Z.
$$
$S(y)=\sinh(y)/y$。$c_Z,m_Z$ 是经典 $Z$ 链键平均和磁化的上界，参数是 $u=\beta j\cosh^2U,\ v=\beta d\cosh U$。$c_X$ 是经典 $X$ 链键平均的上界，$u=\beta j\sinh^2U,\ v=\beta H_{\max}/2$。

以 $a=\cosh v,\ b_0=(\sinh^2 v+e^{-4u})^{1/2}$，$\rho=(a-b_0)/(a+b_0)$ 写经典环配分函数 $e^{Nu}(a+b_0)^N(1+\rho^N)$。微分后对 $N\ge n$ 有

$$
 m\le\frac{\sinh v}{b_0},\qquad
 c\le 1-\frac{2e^{-4u}}{b_0(a+b_0)}
      +\rho^{\min(n-1,256)}\frac{4a e^{-4u}}{b_0(a+b_0)^2}.
$$

磁化的有限环修正非正，键的有限环修正含 $\rho^{N-1}/(1+\rho^N)$，故如上取界。

### 3.2 在场域截断后仍可应用这一上界

采用[分频相似变换](finite-t-crossing-roots-gauge.md)的记号，$r=y-\dot Y$。傅里叶系数直接给出
$\dot r=-\lambda^2 Y$。若 $|Y|\le U$，在时间圆周上任意两点有
$|r(s)-r(t)|\le\lambda^2\beta U/2$。在时间 Jensen 平均中，只要平移后的恒场 $|h+r(t)|\le H_0$，则整条路径上均可取
$H_{\max}=H_0+\lambda^2\beta U/2$。

因此可使用任何 $\lambda^2>0$，只要核验
$\lambda^2\ge16g^2 A_*(H_{\max})/\omega$。程序迭代只用于给出试值，最终直接代入不等式复核。内区项使用这个 $\lambda$ 所对应的 $C,V(t)$。若某一平移后的恒场已在外区，则对该项回到原范数上界 $A$，但仍选相同的 $\rho_j=\nu_j^2/(\nu_j^2+\lambda^2)$。只须
$$
 \frac{16g^2 A}{\omega}\le\nu_1^2+2\lambda^2
$$
就有
$(16g^2 A/\omega)\rho_j^2/\nu_j^2+(1-\rho_j)^2\le1$。此时外区逐模作用量不小于自由桥作用量，外区上界因子可取 $C_{\rm free}$。被舍弃的路径仍按原方法在整轴上另收一次 $C_{\rm free}p_{\rm bad}$。截断针对平移后的静态积分坐标，不能直接把辅助场域看成真实的光子数投影。
