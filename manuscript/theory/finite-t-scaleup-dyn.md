# 质心积分中非零虚时频率的量子修正

本节是[周期平衡链](model.md)在固定质心下的推导。有限环谱、时间离散基准及拟合输入见[计算记录](../../results/runs/2027-01-01-ft-tc-scaleup/dyn/README.md)。对更高阶的检查见[三点与四点函数](finite-t-scaleup-dyn-wick.md)。

## 1　静态场还漏掉了什么

取 $\hbar=k_B=1$，$N$ 是物理自旋数，$J=-0.2$，实际腔频率 $\omega=1$。下面对 $\omega$ 求导时先保留它。令 $V=\sum_i\sigma_i^x/2$，自旋环有周期边界。哈密顿量写成

$$
 H=\omega a^\dagger a +H_s(0)+\frac{2g}{\sqrt N}(a+a^\dagger)V,\qquad
 H_s(h)=J\sum_i\sigma_i^z\sigma_{i+1}^z+\frac{\Delta}{2}\sum_i\sigma_i^z+hV.
$$

位移坐标 $q=(a+a^\dagger)/\sqrt2$。用 $\beta=1/T$ 定义虚时质心（centroid）$\bar q=\beta^{-1}\int_0^\beta q(s)\,ds$，物理横场 $h=\sqrt{8/N}\,g\bar q$。振子的其余路径表现为零均值场

$$
 \eta(s)=\sqrt8\,g[q(s)-\bar q],\qquad
 H_s(s)=H_s(h)+N^{-1/2}\eta(s)V .
$$

因此 $h$ 和 $N^{-1/2}\eta$ 是两种尺度。$h$ 仍须在整个实轴上积分，尤其在两相共存附近不能固定在某个极小值处。把 $\eta$ 也固定为零会漏掉量子涨落对相权重的影响。

从[布朗桥分解](finite-t-strong-size.md#22-下界保留振子的非零频率模)出发，定义固定 $h$ 的自旋迹 $Z_s(h)$ 和时间有序迹 $Z_s[h+\eta/\sqrt N]$。相对于裸腔归一化后有

$$
 \frac{Z_N}{Z_{\rm cav}}=
 \sqrt{\frac{\beta N\omega}{\pi}}
 \int_{\mathbb R}\frac{dh}{4g}\,
 e^{-\beta N\omega P(h)}Z_s(h)\,B_N(h),\qquad
 P(h)=\frac{h^2}{16g^2},\qquad Z_{\rm cav}=\frac1{1-e^{-\beta\omega}},
$$
$$
 B_N(h)=\mathbb E_{\rm cav}\frac{Z_s[h+\eta/\sqrt N]}{Z_s(h)} .
$$

这里 $P(h)$ 是试探质心对应的相干光子密度，只有在有序态取全局最低值且与零质心相共存时才给出热力学光子跳幅。$B_N=1$ 给出静态路径近似（static path approximation，SPA）。下文计算非零模对 $B_N$ 的修正，既不把 SPA 定为精确有限尺寸解，也不从该近似推出严格尺寸界。

## 2　每个松原频率如何改变两相权重

定义玻色松原频率（Matsubara frequencies）$\nu_m=2\pi m/\beta$ 和 $\eta_m=\beta^{-1}\int\eta(s)e^{-i\nu_m s}ds$。$\eta_0=0$，$\eta_{-m}=\eta_m^\ast$。裸腔概率下独立的正频复模满足

$$
 \mathbb E|\eta_m|^2=\frac{8g^2\omega}{\beta(\nu_m^2+\omega^2)}.
$$

这可由振子坐标作用量 $\int (\dot q^2/\omega+\omega q^2)ds/2$ 逐模配方得到。自旋对该场的响应来自时间有序指数的对数。一次项含 $\int\eta=0$，二次项只需要连通相关。暂取长度 $L$ 的自旋环，记

$$
 \chi_m(h)=\frac1L\int_0^\beta e^{i\nu_m s}
 \langle\mathcal T\,\delta V(s)\delta V(0)\rangle_h\,ds,\qquad
 \delta V=V-\langle V\rangle_h.
$$

$L=N$ 时它就是原系统的自旋响应。在大 $N$ 下只以短环估计强度量 $\chi_m$ 的长链极限，必须检查其随 $L$ 的变化。展开 $\log (Z_s[h+\eta/\sqrt N]/Z_s(h))$，二次项中时间平移给出一因子 $\beta$，集体算符的关联和带来 $N$，正好与扰动的 $1/N$ 抵消。因此二次项为

$$
 \frac\beta2\sum_{m\ne0}\chi_m|\eta_m|^2
 =\beta\sum_{m\ge1}\chi_m|\eta_m|^2 .
$$

这一步只对非零模截断到二阶。对一个方差 $s_m$ 的复高斯变量，指数二次矩为 $(1-\beta s_m\chi_m)^{-1}$。于是得到非零模的高斯修正

$$
 t_m=\frac{8g^2\omega\,\chi_m}{\nu_m^2+\omega^2},\qquad
 \ell(h)=\log B_{\rm G}(h)=-\sum_{m\ge1}\log(1-t_m).
$$

正负频率已合并，求和前面没有额外 $1/2$。只有每项 $1-t_m>0$ 才可如此积分。静态方向可以接近失稳，故不能把 $m=0$ 插入此式。

同一体积的两态在静态极小值处即使等能，动态权重还有 $e^{\ell(h_c)-\ell(0)}$ 这个因子。它只是两个**固定质心**的权重修正。真实相权需要对两个盆分别积分，包含非零位移的正负两个分支、局部宽度及势垒附近的贡献。在有限尺寸下还要考察非高斯项。这里的 $O(1)$ 贡献在每站自由能里为 $O(1/N)$，但可在两相权比中直接出现。

## 3　由全谱计算 $\chi_m$ 和温度导数

用[实驻波基底](../../code/src/ft_tc_deep_light12.py)同时约化 $H_s(h)$ 和平移不变的 $V$，不截断自旋能级。对称块的简并度 $r$ 在配分函数和跃迁求和中各计一次。若 $p_a=e^{-\beta E_a}/Z_s$ 为单态概率，$d_{ab}=E_b-E_a>0$，则

$$
 \chi_m=\sum_{a<b}\frac{w_{ab}}{d_{ab}^2+\nu_m^2},\qquad
 w_{ab}=\frac{2r}{L}(p_a-p_b)d_{ab}|V_{ab}|^2 .
$$

该式来自 $\int_0^\beta e^{-s(d-i\nu_m)}ds=(1-e^{-\beta d})/(d-i\nu_m)$ 再加上反向跃迁。$m\ne0$ 时等能项恰好为零。所有 $w_{ab}$ 非负，故 $t_m$ 随 $m$ 单调不增，检查第一频率的正间隙就能检查该 $h$ 处全部非零模。

在 $h=0$ 可用[三自旋概率](model.md)独立验证。对两邻居固定为 $a,b=\pm1$ 的构型，中心翻转的能差绝对值是 $d=|\Delta+2J(a+b)|$。在同一对邻居下，将两个中心取向中能量较低者的三自旋概率记为 $p_<$，对谱式的贡献是 $p_<(1-e^{-\beta d})d/[2(d^2+\nu_m^2)]$。求温度导数时同步求转移矩阵主本征值和归一本征向量的导数。$J=0$ 时，自旋响应只有一个非零跃迁能量，可把归一化行列式写成两个耦合振子的频率之积并逐模求和。[单元测试](../../code/tests/test_ft_tc_scaleup_dyn.py)用它核对频率求和和两个热导数。

令 $\bar E$ 是该环的总能量，$p'_a=(\bar E-E_a)p_a$，撇号表示固定物理场 $h$、固定 $g,\omega$ 的 $\partial_\beta$。分母中的频率也随 $\beta$ 改变，因此

$$
 \chi'_m=\sum_{a<b}\left[
 \frac{w'_{ab}}{d_{ab}^2+\nu_m^2}
 +\frac{2\nu_m^2}{\beta}\frac{w_{ab}}{(d_{ab}^2+\nu_m^2)^2}
 \right],
\qquad
 t'_m=\frac{8g^2\omega}{\nu_m^2+\omega^2}
 \left[\chi'_m+\frac{2\nu_m^2\chi_m}{\beta(\nu_m^2+\omega^2)}\right].
$$

对总能量与总光子数的动态贡献分别为

$$
 E_{\rm G}=-\sum_{m\ge1}\frac{t'_m}{1-t_m},\qquad
 n_{\rm G}=-T\sum_{m\ge1}\frac{t_m}{1-t_m}
 \left(\frac1\omega-\frac{2\omega}{\nu_m^2+\omega^2}\right).
$$

对 $\omega$ 求导也在固定 $h$ 进行。$n_{\rm G}$ 可以是负值，它是相对于静态归一化的修正。完整读数还需把裸腔和质心的归一化恢复。写 $n_B=(e^{\beta\omega}-1)^{-1}$，$u_s=\langle H_s(h)\rangle/L$，用含 $e^\ell$ 的质心积分作平均，有

$$
 \frac{\langle a^\dagger a\rangle}N
 \simeq\left\langle P(h)+\frac{n_B-T/(2\omega)+n_{\rm G}(h)}N\right\rangle_{\bar q},
$$
$$
 \frac{\langle H\rangle}N
 \simeq\left\langle \omega P(h)+u_s+
 \frac{\omega n_B-T/2+E_{\rm G}(h)}N\right\rangle_{\bar q}.
$$

两个负的半温项来自 $\sqrt{\beta\omega}$。在对光子读数扣除裸腔热背景时只去掉 $n_B/N$。对内能扣除零场自旋背景时保留 $\omega n_B/N$。

## 4　高频尾和拟合的核对范围

[主计算](../../code/src/ft_tc_scaleup_dyn.py)将前 $m_0-1$ 个频率直接求和。之后令 $z=(m_0/m)^2$，$q=\nu_{m_0}^2$。对谱中每个跃迁，

$$
 t(z)=\frac{8g^2\omega z^2}{q^2}
 \frac{1}{1+\omega^2 z/q}
 \sum_{a<b}\frac{w_{ab}}{1+d_{ab}^2 z/q}.
$$

程序要求 $\max(\omega^2,\max d_{ab}^2)/q<1/2$，先展开 $t(z)$，再以 $(1-t)^{-1}$ 的递推求 $-\log(1-t)$ 以及两个导数的系数。每个 $z^k$ 的和用 $m_0^{2k}\zeta(2k,m_0)$ 计算。显式频率翻倍和多项式加两阶仅用来检验结果稳定性。没有把高频漂移或短环差当成无限链误差上界。

大尺寸积分用 $u=h^2/x_{\rm ref}$ 作插值坐标。在每个固定设置的 $u\in[0,3]$ 上拟合 $\ell,E_{\rm G},n_{\rm G}$ 的升幂多项式。另存固定物理 $h$ 时关于 $\beta$ 和 $g$ 的导数，供小范围平移使用。对于较低纵场的[扩展设置](../../code/src/ft_tc_scaleup_dyn_extension.py)，参考值只是固定的 $(T,h,g)$ 输入。不能从这些拟合反推真正峰位或用到 $u>3$。在小环中，较大的位移也有可见权重，[直接积分](../../code/src/ft_tc_scaleup_dyn_bench.py)每个节点重算实际有限环自旋谱，未把近场多项式外推。
