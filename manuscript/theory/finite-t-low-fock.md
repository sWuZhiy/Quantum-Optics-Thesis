# 光子截断的独立上界与有限环的位移窗口

对[周期链的全量子热迹](finite-t-low-photon.md)，检验用 30 个 Fock 态代替无限振子会漏掉多少概率。取 $J=-0.2,\omega=\hbar=k_B=1$。只处理 $N=4,6,8,10$，$0\le g\le0.548$，$\Delta\ge0.4001$，$0.125\le T\le0.131$。[上界计算](../../code/src/ft_tc_low_fock.py)不使用已对角化的数值热态。它同时包括丢失的概率与有限截断对低光子数分布的反作用。

## 1. 切断最后一条光子跃迁

令 $m=a^\dagger a,\ L=30,\ \Pi_j=|j\rangle\langle j|\otimes I$，用 $P$ 投影到 $m<L$，$Q=1-P$。本节这两个字母仅表示投影。平移 $K=H_N+N(0.2+\Delta/2)$，真空全向下态的能量期望为零，故 $Z_P=\operatorname{Tr}_P e^{-\beta K_P}\ge1$。采用光子宇称变换使耦合矩阵元非正。它不影响截断距离和计数。

同时考察 $K_s=K-smQ$，$s=0,0.1$。各 $j\ge29$ 到 $j+1$ 的耦合块范数不超过 $g\sqrt{N(j+1)}$。在相邻分量上用 $2cuv\le b u^2+c^2v^2/b$，取 $b=9.5$。自旋对角代价非负，因此
$$
 K_s\ \ge\ (K_P-b\Pi_{29})\oplus
 \sum_{j\ge L}(\eta j-b)\Pi_j,\qquad
 \eta=0.9-0.548^2 N/b>0.55,\qquad \eta L-b\ge8.
$$
按特征值极小极大原理，配分函数有上界。高块贡献至多 $U_H=2^N e^{-8\beta}/(1-e^{-0.55\beta})$。所有迹界也可先在任意更大光子截断上使用，线性下界保证极限热迹收敛。低块的配分函数增量用 $b$ 的凸性在终点估计，
$$
 Z_s-Z_P \le \beta b\,\operatorname{Tr}_P \Pi_{29}
            e^{-\beta(K_P-b\Pi_{29})} + U_H.
$$

## 2. 怎样控制边缘态的权重

自旋构型中有 $k$ 个上自旋、$w$ 条反向键，对角代价是 $\Delta k+0.4w$。在周期环上，$0<k<N$ 时 $w\ge2$。将代价降至 $0.4001k+0.8\,{\bf1}_{0<k<N}$，耦合增至 $0.548$，得到包络哈密顿量 $B$，保留 $-b\Pi_{29}$。在原构型基中有 $-K_P+b\Pi_{29}\le -B$ **逐元**成立，且两侧非对角元非负。两矩阵先加足够大的相同常数乘单位阵，再按非负幂级数逐元比较指数，最后还原平移。因此边缘迹至多为 $\operatorname{Tr}\Pi_{29} e^{-\beta B}$。这里不需要指数函数的算符单调性。

包络只依赖总自旋，取总自旋 $N/2-r$，$k=r,\ldots,N-r$。每个多重态在每个可及 $k$ 上各有一个基矢，故相邻磁化子空间维数相减给出重数 $\binom Nr-\binom N{r-1}$。升降算符在 $k-1,k$ 之间的系数是 $\sqrt{(k-r)(N-r+1-k)}$，再乘 $0.548\sqrt{j/N}$ 就得到同时在 $j-1,j$ 间变动的耦合绝对值。

- 各扇区 $A=34I-B$ 逐元非负，跃迁向上取整至 $10^{-6}$。取边缘位置全为 1、其余为零的向量 $v_0$。$v_0^\top e^{-\beta B}v_0$ 包含边缘迹和非负交叉项，逐扇区构成上界。它对 $\beta$ 凸，只需检查两个温度端点，按重数累加后取大值。
- 计算 $v_i=\beta A v_{i-1}/i$，每步向上取整至 $10^{-60}$。若 $\beta\|A\|_\infty/(i+1)\le1/2$，之后向量之和的无穷范数不超过当前向量的上界。分母 $e^{34\beta}$ 用相同阶数的正项和逐项向下取整。分子加尾后再除，避免大指数消减。见[整数运行记录](../../results/runs/2027-01-01-ft-tc-lower/fock.json)和[另建稀疏矩阵的数值核对](../../code/tests/test_ft_tc_low_fock.py)。

## 3. 把配分函数差转化为测量误差

令 $W$ 为上述边缘迹上界，$\varepsilon=8bW+U_H$，高块取 $T=0.131$。由 $Z_P\ge1$ 得 $\log(Z_s/Z_P)\le\varepsilon$。把截断 Gibbs 态 $\rho_P$ 嵌回全空间，原系统为 $\rho$。因两者哈密顿量在低块相同，
$$
 D_{\rm rel}(\rho_P\Vert\rho)=\log(Z_0/Z_P),\qquad
 D_{\rm tr}(\rho_P,\rho)=\tfrac12\|\rho_P-\rho\|_1\le\sqrt{\varepsilon/2}.
$$
后一式也可由自由能变分直接导出。对 $0\le E\le I$，函数 $F(t)=\log\operatorname{Tr}\exp(\log\rho+tE)$ 的一阶导数为偏置态中 $E$ 的均值。对指数作积分求导，二阶导数是中心化 $E$ 的 Kubo 方差。在偏置态本征基中，各矩阵元权重为两个概率的对数平均，不大于算术平均，故 $F''\le\operatorname{Var}(E)\le1/4$。代入 $D_{\rm rel}\ge t\operatorname{Tr}\rho_P E-F(t)$ 并优化 $t$，得 $D_{\rm rel}\ge2[\operatorname{Tr}(\rho_P-\rho)E]^2$。取正谱投影即可。任一腔测量事件的概率误差均受此界约束，无须控制逐点密度。

光子数本身无界。用 $s=0.1$ 的配分函数对原态作变分，$\beta s\langle mQ\rangle_\rho\le\log Z_s-\log Z_0\le\varepsilon$，其中 $Z_0\ge Z_P$。因此
$$
 \frac{|\langle m\rangle_{\rho_P}-\langle m\rangle_\rho|}{N}
 \le\frac{29D_{\rm tr}+10T\varepsilon}{N}.
$$
对所有所列尺寸，事件概率截断界小于 $7.49\times10^{-8}$，每站光子数截断界小于 $2.18\times10^{-7}$。强耦合阳性对照在该域外。此界不控制任意点的密度导数、极大值数目、无界高阶矩或对角化浮点误差。

## 4. 名义坐标、峰位区间与读出窗口

[窗口核算](../../code/src/ft_tc_low_resolution.py)把有限环的名义点移至[十四阶热力学峰框](finite-t-low-peaks.md)内的任意真实峰点。对维数 $d=30\cdot2^N$ 的截断态，温度改变时各能级概率的导数为 $p_i(E_i-\langle E\rangle)/T^2$。定义 $Z_i=-\log p_i$，其尾概率至多为 $\min(1,d e^{-z})$。积分得 $\mathbb E Z_i^2\le\log^2d+2\log d+2<13^2$。故温度引起的迹距离至多为 $13|\delta T|/(2T_{\min})$。定温改变耦合，用上节的方差估计对 $\log Z(g)$ 求二阶导数，得到 $D_{\rm rel}\le\|\partial_g H\|^2(\delta g)^2/(2T^2)$。由 $\|\partial_g H\|\le2\sqrt{29N}$ 合并得
$$
 \delta_{\rm par}=\frac{13|\delta T|/2+\sqrt{29N}|\delta g|}{0.125}.
$$
这是截断态的参数偏移界。在目标点加一次投影误差即可。计数均值每站另加 $29\delta_{\rm par}/N$。

取[静态方案](finite-t-low-static.md)相同定义的三个正侧窗口，中心为 $0,\Phi,\Phi/\sqrt3$，半宽 $0.1\Phi$，负侧由对称性给出。以振子坐标 $q=\sqrt{2N}\varphi$，归一化截断态满足 $|\psi(q)|^2\le\|\psi\|_2\|\psi'\|_2\le\sqrt{2L-1}$。第一步由在 $q$ 左右分别积分密度导数后取半差得到，第二步由 $p^2+q^2=2m+1$ 得到。混态取凸组合。因此改变窗口使用的位移参照 $\Phi$ 时，两个端点扫过的总长度至多 $2|\delta\Phi|$，额外概率误差至多为 $2\sqrt{2N(2L-1)}|\delta\Phi|$。这里先在截断名义态移动窗口，再改变状态。

[结果](../../results/runs/2027-01-01-ft-tc-lower/resolution.json)保存三窗概率、最弱峰谷比及误差。Gauss–Legendre 16 与 32 点复算偏差小于 $10^{-14}$，另留同量对照裕量。积分与全谱仍是双精度数值核验。窗口比较和光子密度差的符号结论以此数值精度为条件，不能由投影解析界单独宣称严格证明。
