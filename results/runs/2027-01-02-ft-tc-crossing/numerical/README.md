# 短环谱与非零频率的独立计算

[公式与近似](../../../../manuscript/theory/finite-t-crossing-paths.md) · [原始汇总](summary.json) · [截断复核后的 B 组](extended.json) · [有限量子界](../quadrature/README.md) · [对照图](../figures/one_well.png)

这是双精度数值复核。A 组用低纵场交点的近似参数，B 组固定有限小数 $\Delta=.04482,\ g=.427$。两组都取 $J=-.2,\omega=1$。本目录使用 $q=a+a^\dagger$。`moments`、`sampling` 等数组的顺序为 $\langle q^2\rangle,\langle q^4\rangle,U$。原始汇总的 `delta`、`g`、`Tstar` 用于 A 组，`fixed_parameters` 用于 B 组。A 组的 `pilot` 与 `refined` 分别有 22、17 行。B 组的 `curves` 为连续虚时高斯近似，`fixed` 保留原截断结果，**使用非线性结果请读 `extended.json` 的 `rows`**。不同长度、网格和测温方案可能复用样本，禁止把同一行不同版本当作独立重复。

## A 组

- 三个小环、四个温度分别把光子截断从 12 层加到 18 和 24 层。后两档间 $U$ 最大变化 $5.97\times10^{-10}$ 以下。按同样参数比较 12 个小环温点与全路径初算，$U$ 的最大绝对偏差约 0.001704，二、四阶矩最大绝对偏差约 0.00516、0.10390。在 $N=4,6$ 的 $T=.12$ 两点加密，$U$ 最大偏差降至 $9.41\times10^{-5}$。加密只覆盖这两个参考点。
- $T=1/12$ 的 $N=24$ 是判断近零信号的敏感点。连续虚时高斯近似为 $-0.000889$。补非线性后，采用长环上限 $L=8,9,10$ 的估计依次为 $+0.000936,+0.000943,+0.000867$，对应扰动批次抽样标准误约 $0.000071,0.000182,0.000451$。$N=25$ 给 $-0.008888,-0.008880,-0.008955$。前两种采用 $M=32,64,128$，最后一种为 $32,64$。二次近似在这里甚至可错判符号。
- 同一个 $N=24$ 在 $.08$、$.085$ 的估计是 $-0.010081,+0.006787$。因此不存在忽略温度路径后由这几行唯一决定的最小尺寸。同行 `spatial.shorter` 用短一格的相邻环，`spatial.unextended` 是未外推的对照。`continuous` 仅列 $4\le\beta\le12$ 且 $N>8$ 的情形，$.08$ 不作逆温外插。

## B 组

| $N$ | $T=.16$ 非线性，$L=8$ | $T=.214$ 非线性，$L=8$ |
|---:|---:|---:|
|150|0.150585|0.280060|
|237|0.001369|0.284517|
|238|−0.000601|0.284544|
|350|−0.250280|0.285903|
|750|−0.939204|0.281769|
|1000|−0.712589|0.277592|

- 在 $T=.16$，$L=7$ 重算 $237,238$ 得 $+0.001351,-0.000618$。网格、环长、抽样改变后均支持这对整数异号。[闭合量子界](../quadrature/turnback.json)确认 $150,350,1000,1500$ 处的符号，$5000$ 的包围跨零。$237,238$ 仅为数值定位。
- 连续虚时高斯扫描在 $100$ 到 $131072$ 之间按 `fixed.NS` 非均匀取整数，$701$ 到 $810$ 逐个取。所取样本最低值在 $751$，约 $-0.939250$。单独重加权的 $700,750,800$ 也支持这一带最深。两套连续时间网格和空间上限的 $U$ 最大差小于 $1.53\times10^{-7}$，只检验该近似的数值稳定性。固定 $T=.214$ 的大环仍远未达到[首项渐近区](../../../../manuscript/theory/finite-t-crossing-scaling-asymptotic.md)。

### 查出的积分截断问题

原始 B 组抽样先以未外推的 $L$ 站权重排除相对对数小于 $-42$ 的点。空间外推可能扩大尾部，四阶矩会放大误差。$N=32000,T=.214$ 的 96 点网格只保留 23 点，经外推后其余网格静态权重仍占约 0.002995。原估计 $0.110070$ 与同条件的连续时间高斯结果相差 $0.03663$，远超抽样误差。

[补算脚本](../../../../code/src/ft_tc_crossing_extend.py)先在全部网格上计算外推后的静态压强，核对原保留部分的归一化权重。凡是相对于新最大权重大于等于 $e^{-36}$ 且原来未保留的点，用原扰动种子、同一非线性估计器补算。原有的均值和每批修正先乘新分布下原保留区间的总质量，再加上新增点的带权贡献。每个时间网格分开处理，重算删一方差及外推。上述温点补 10 个节点后 $U\simeq0.07344409$，连续时间高斯值约 $0.07344406$。$N=8000$ 同温补 6 个节点，由 $0.187529$ 改为 $0.187473$。28 行都重新检查，`lost_after` 最大约 $1.31\times10^{-17}$。这是有限网格上剩余静态权重的诊断量，不能直接界定连续积分或矩的总误差。

## 复算

运行记录基线和审计见[上层索引](../README.md)。`spectrum`、`paths`、`refine`、`fixed` 的计算由小主机分批执行，汇总和截断补算在本机完成。`spectrum` 第 5 号任务在工作机退出码 3221225477，没有使用该次输出。仅该任务用同源程序在本机重跑，输出单列为 `light`。`record.json` 给出实际脚本、原始压缩数组的哈希、版本号和种子，`table.npz` 禁用 pickle 可直接读。每组设置由对应的 `STUDY`、`SETS`、`CASES` 和 `SWEEP` 给出。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$R = 'results/runs/2027-01-02-ft-tc-crossing/numerical'
& $py code/src/ft_tc_crossing_survey.py --input $R --output tmp/crossing-summary.json
& $py code/src/ft_tc_crossing_extend.py --input $R --output tmp/crossing-extended.json
~~~

上述两条命令各自读取归档。全新生成可按下列顺序在独立目录执行。`survey` 必须先生成 `summary.json`，才可调用 `extend`。`survey` 核查空间长度、组别、每条路径流的种子与数组形状，`extend` 因而需要沿用同一批原始记录。

~~~powershell
$A = 'tmp/rebuild/chain/numerical'
New-Item -ItemType Directory -Path $A -ErrorAction Stop
foreach ($i in 0..4) {
    & $py code/src/ft_tc_crossing_spectrum.py --id $i --output "$A/spectrum/results"
}
& $py code/src/ft_tc_crossing_spectrum.py --id 5 --output "$A/light/results"
foreach ($i in 0..7) {
    & $py code/src/ft_tc_crossing_paths.py --id $i --input "$A/spectrum/results" --output "$A/paths/results"
}
foreach ($i in 0..9) {
    & $py code/src/ft_tc_crossing_refine.py --id $i --input "$A/spectrum/results" --output "$A/refine/results"
}
foreach ($i in 0..11) {
    & $py code/src/ft_tc_crossing_fixed.py --id $i --output "$A/fixed/results"
}
& $py code/src/ft_tc_crossing_survey.py --input $A --output "$A/summary.json"
& $py code/src/ft_tc_crossing_extend.py --input $A --output "$A/extended.json"
~~~
