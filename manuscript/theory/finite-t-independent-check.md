# 用周期环迹独立复核无限链响应

[复核程序](../../code/src/ft_tc_independent_rings.py) · [单元测试](../../code/tests/test_ft_tc_independent_rings.py) · [逐点结果](../../results/runs/2027-01-01-ft-tc-upper/independent.json)

## 1. 为什么只用小环也能恢复无限链的固定阶响应

使用热平衡有效模型，取 $\hbar=k_B=\omega=1$、$J=-1/5$、$\beta=1/T>0$、$h=4g|\varphi|$。在长度 $n\ge2$ 的环上令

$$
H_n=J\sum_{i=1}^n\sigma_i^z\sigma_{i+1}^z+
\frac{\Delta}{2}\sum_i\sigma_i^z+\frac h2\sum_i\sigma_i^x,\qquad
\sigma_{n+1}=\sigma_1 .
$$

$n=2$ 有两条键。记 $x=h^2$。由[连续虚时路径表示](finite-t-onset-component.md)有 $Z_n(h)=\operatorname{Tr}e^{-\beta H_n}=\operatorname{Tr}K_h^n$。二站情形同样成立，路径核的两次相乘产生双键作用。令 $\lambda_0$ 为零场最大本征值，$P_h=K_h/\lambda_0$。$P_0$ 的两个非零本征值为 $1,\rho$ 且 $0<\rho<1$。分别用小围道延拓两支为 $p(x),m(x)$。核在 $h\to-h$ 时由乘子 $(-1)^{n(s)/2}$ 作相似变换，$n(s)$ 为路径翻转次数。两个简单本征值都为 $h$ 的偶解析函数。

从单位算子减去这两个谱投影得到 $Q_h$。令 $E_h=Q_hP_hQ_h$。零场 $Q_0P_0=P_0Q_0=0$，故 $E_0=0$ 且 $E'_0=Q_0P'_0Q_0$。$Q_0$ 仅保留有翻转的路径，核两侧各有至少两次翻转时场幂最低为 $h^2$，所以 $E'_0=0$。由希尔伯特–施密特范数（Hilbert–Schmidt norm）下的解析性，$\|E_h\|_{\rm HS}=O(h^2)$。对每个固定 $n\ge2$，

$$
|\operatorname{Tr}E_h^n|
\le \|E_h\|_{\rm HS}^2\,\|E_h\|^{n-2}=O(x^n),\qquad
\frac{Z_n(h)}{\lambda_0^n}=p(x)^n+m(x)^n+O(x^n).
$$

因此取 $n>k$，$x^k$ 项只含两支本征值。设前 $k-1$ 阶已知，截断多项式为 $p_{<k},m_{<k}$。令

$$
b_n=\frac1n[x^k]\left(\frac{Z_n}{\lambda_0^n}-p_{<k}^n-m_{<k}^n\right)
=p_k+\rho^{n-1}m_k.
$$

取 $n=k+1$ 和 $n+1$ 联立，得到

$$
p_k=\frac{b_{n+1}-\rho b_n}{1-\rho},\qquad
m_k=\frac{b_n-b_{n+1}}{(1-\rho)\rho^{n-1}}.
$$

由于 $p$ 是零场附近的主本征值，$R(x)=[f_\infty(0)-f_\infty(h)]/x=T\log p(x)/x$。到 $h^{12}$ 所需的精确阶数只用到长度 2 至 8 的周期环。这里在取对数之前消掉了次本征值的贡献。直接取有限环的每站对数会保留含 $\rho^n$ 的有限尺寸偏差，即使对角化足够精确也可能淹没临界附近的微弱信号。

## 2. 独立实现与数值检查

本实现保留周期边界，直接形成 $(-\beta H_n)^j/j!$ 的矩阵元级数。统一旋转自旋可把指数中的翻转系数改为正号。初末构型 $a,b$ 的海明距离为 $d$，矩阵元只含 $h^{d+2r}$。左乘一次矩阵时，对角项保持 $r$；单翻转相邻构型若距 $b$ 为 $d-1$ 则取其第 $r$ 项，若为 $d+1$ 则取第 $r-1$ 项，最后除以 $j$。还要至少 $d$ 次翻转才能回到对角，因此在目标阶数 $h^{2k}$ 下只保留 $d+r\le k$。用环的平移、反射和矩阵转置归并等价元，由对角轨道的大小加权求迹。每一步用带符号整数定点数舍入至最近格点。

程序只依赖 Python 标准库。与[固定端开段方法](finite-t-pocket-numeric.md)共享哈密顿量和路径表示，采用不同的边界、谱消元和矩阵指数算法。旧结果仅用来选取待核参数、提供根框并比较输出。转折坐标从粗初值重新求解。测试另含小环直接稠密对角化与 $\Delta=0$ 的 Jordan–Wigner 热力学极限。

- 各点把矩阵指数阶数减少 36 再算。在已有环长允许时将两环配对整体增加一站，对照所有低一阶及以下的系数。还把两支代回全部满足 $n>k$ 的迹等式检查残差。
- 四个共存点按 78 位定点、指数 220 阶与 104 位定点、指数 252 阶复核，并保留后一组环迹。十进制后处理精度为 100 位。对照记录中依次包含 $h^6,h^8,h^{10},h^{12}$ 下的 $R$ 多项式极值。
- 在 $0\le h\le.05$ 对截断多项式检验 $R''(x)<0$。内部点二分解 $R'(x_*)=0$，计算 $g_c=1/(4\sqrt{R(x_*)})$、$g_{\rm local}=1/(4\sqrt{R(0)})$ 和跳幅 $\sqrt{x_*}/(4g_c)$。外侧样本记录若干正场上的 $D_{g_{\rm local}}=x[R(0)-R(x)]$。所有这些检查都是小场数值诊断。截断漂移不能代替余项界，也不负责排除远处抢先交叉。

## 3. 对两处转折的独立定位

上支取 $(u,v)=(\Delta,T)$，低温取 $(u,v)=(T,\Delta)$。对 $F=a_4$ 用中心差分与二维牛顿法求解 $F=F_u=0$。从 $(T,\Delta)=(.2574,.213),(.1256,.40025)$ 出发，将导数步长从 $10^{-14}$ 降至 $10^{-22}$，检查 $F_v>0,F_{uu}>0,a_6>0$。两支宽度的首项振幅为 $C=2\sqrt{2F_v/F_{uu}}$。

再沿零线写 $s=v_*-v=q_2 y^2+q_3 y^3+q_4 y^4+\cdots$，其中 $y=u-u_*$，导数均在转折处取值。逐次令 $F(u_*+y,v_*-s)$ 系数为零得

$$
q_2=\frac{F_{uu}}{2F_v},\quad
q_3=\frac{F_{uuu}/6-F_{uv}q_2}{F_v},\quad
q_4=\frac{F_{uuuu}/24-F_{uv}q_3-F_{uuv}q_2/2+F_{vv}q_2^2/2}{F_v}.
$$

反解两根之差，$W=C\sqrt s(1+Ks+O(s^2))$ 的修正系数为 $K=5q_3^2/(8q_2^3)-q_4/(2q_2^2)$。四阶差分比较 $10^{-8}$ 和 $10^{-13}$ 两个步长。两处的 $K$ 及 $C$ 均落入[混合导数给出的区间](../../results/runs/2027-01-01-ft-tc-global/correction.json)。低温计算更易发生相消，这些复算精度不能外推到任意低温。

## 4. 与全场证据的衔接

四个共存点的 $R$ 系数、最优场、耦合、深度和跳幅均与[原始夹定](../../results/runs/2027-01-01-ft-tc-global/summary.json)相容。另有 15 个正四阶样本、27 个直线根框的端点变号及中点正六阶、两个转折坐标通过检查。根框复核只检验变号，唯一性仍需原有的区间证据。该算法能独立检查从周期环到无限链的局部推断，完整横场上的判定仍依赖[全场谱界](finite-t-global-schur.md)及其参数覆盖。

运行从仓库根目录执行，无随机数。使用尚未占用的输出路径。

~~~powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_independent_rings.py --output tmp/independent-replay.json
& 'D:\codex\quantum-optics-env\python.exe' -m unittest discover -s code/tests -p test_ft_tc_independent_rings.py
~~~
