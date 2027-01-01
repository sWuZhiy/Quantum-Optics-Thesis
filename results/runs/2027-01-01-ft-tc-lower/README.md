# 从两条一级入口到实际的有限环光场

基线 `d10798ad55f9a027f120cb595ae50352b03712e5`，新增脚本以各 JSON 的 SHA-256 为准。2027-01-01，本机项目环境，无随机抽样。模型与单位见[升温窗口](../../../manuscript/theory/finite-t-low-window.md)。所有量均指平衡有效模型。数值表取近似值，判定以原始区间为准。

![低温共存线、有限环光场和两组制备的差值](light.png)

[作图数据](light.json)由[脚本](../../../code/src/ft_tc_low_plot.py)从下列记录生成。A、B 把每条曲线按各自峰高归一化，横轴显示不同耦合的升温入口。C 中的强耦合对照不在共存线上。D 比较两组制备的平均值。

## 两种信号如何随纵场变化

设 $P=\Phi^2$ 为相干光子密度跳幅，$Q$ 为每站吸收潜热。下标 P、Q 指沿同一纵场入口弧的两个峰点。反差分别定义为 $1-P_Q/P_P$ 和 $1-Q_P/Q_Q$。

| $\Delta$ | $(T_P,g_P)$ | $(T_Q,g_Q)$ | $P_P$ | $Q_Q$ | $g_P-g_Q$ | P 反差 | Q 反差 |
|---|---|---|---:|---:|---:|---:|---:|
| [0.40024](../2027-01-01-ft-tc-peaks/signal.json) | [(0.12559385, 0.5477419145)](../2027-01-01-ft-tc-peaks/audit.json) | (0.12640394, 0.5477397525) | $9.89\,10^{-6}$ | $1.21\,10^{-8}$ | $2.162\,10^{-6}$ | 2.49% | 2.65% |
| 0.4002 | (0.125581935, 0.5477328001) | (0.127826687, 0.5477265634) | $3.125\,10^{-5}$ | $4.036\,10^{-8}$ | $6.23669\,10^{-6}$ | 6.31% | 7.42% |
| 0.4001 | (0.12555215, 0.5477100124) | (0.13042091, 0.5476954645) | $8.464\,10^{-5}$ | $1.205\,10^{-7}$ | $1.45479\,10^{-5}$ | 11.85% | 16.08% |

[全场分段及端点](window.json)包括两个截面各 42 个高温区间。由[十二阶系数](chart.json)生成[初始峰框](peaks.json)，再用[十四阶系数](moments.json)重算[全弧与两峰](refined.json)。两峰耦合差框的宽度在 $\Delta=0.4001$ 缩小至少 128 倍，在 $0.4002$ 缩小至少 335 倍。精度提升源于[更高次谱矩及其余项界](../../../manuscript/theory/finite-t-low-peaks.md)。信号和静态预算采用原来较宽的十二阶框，名义制备的取整误差单独参照十四阶框评估。

## 三个不同的分辨问题

1. **能否排出两种量的大小顺序。** [误差计算](signal.json)在共存跳幅已经获得的假设下，按[克拉珀龙关系](../../../manuscript/theory/finite-t-low-signal.md)由相界斜率间接重建潜热。默认设置误差 $2\,10^{-7}$、耦合读回 $10^{-8}$、测温 $10^{-6}$、P 相对误差 2%。下表每列单独放松一种读出误差，其余保持默认。数字是该充分条件失效前的近似阈值，不能同时用满。纵场未加误差。

| $\Delta$ | 温度半步 | P 相对误差 | 耦合读回 | 测温 |
|---|---:|---:|---:|---:|
| 0.4001 | 0.0006 | 6.10% | $1.116\,10^{-7}$ | $3.241\,10^{-5}$ |
| 0.4001 | 0.0020 | 6.10% | $3.600\,10^{-7}$ | $9.195\,10^{-5}$ |
| 0.4002 | 0.0006 | 2.78% | $2.295\,10^{-8}$ | $5.282\,10^{-6}$ |
| 0.4002 | 0.0008 | 2.96% | $3.111\,10^{-8}$ | $7.814\,10^{-6}$ |

在两个加宽方案中，再令耦合读回也为 $2\,10^{-7}$，只有 0.4001 仍能保证两项排序。温度读数的限制只针对相界斜率。若靠偏离相界一次取样来估跳幅，固定耦合下 P 改变 1% 的局部温差仅为 $10^{-9}$ 至 $10^{-8}$ 量级。

2. **按静态势垒估计要多大。** [静态零模近似](../../../manuscript/theory/finite-t-low-static.md)使用半宽 $0.1\Phi$ 的等宽窗口，要求中央与侧峰两者中较弱者的概率至少为谷窗的 2 倍。[静态数据](static.json)给出的条件尺度在 P 点约为 $1.12\times10^{12}$ 和 $2.23\times10^{13}$，在 Q 点约为 $1.69\times10^{12}$ 和 $2.76\times10^{13}$，均按 0.4001、0.4002 排列。它们只描述假设的测度，无法倒推出实际实验所需粒子数。
3. **完整量子热态能看到什么。** [有限环全谱](photon.json)在两纵场、两个名义设置、四个尺寸的 16 个样本保留了腔约化密度矩阵、光子数和位移分布。另有解耦及强耦合对照。[交换温度与耦合](axis.json)用于区分连续热背景和耦合响应，判读见[四角对照](../../../manuscript/theory/finite-t-low-photon.md)。引入[振子截断界](fock.json)后，再将峰框与读出位置纳入[同窗比较](resolution.json)。16 个最弱峰谷比都接近 1，计入已分析误差后上端仍小于 1.008。八组 $Y_Q-Y_P$ 在相应误差下仍为正。适用范围与浮点限制见[误差推导](../../../manuscript/theory/finite-t-low-fock.md)。

## 从项目根目录复算

使用项目内一个尚未占用的路径，保留已发布的数据和哈希。图需要可用的中文字体。每条命令成功后再运行下一条。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/lower-replay'
New-Item -ItemType Directory -Path $out -ErrorAction Stop
& $py code/src/ft_tc_low_window.py --workers 2 --output "$out/window.json"
& $py code/src/ft_tc_low_chart.py --output "$out/chart.json"
& $py code/src/ft_tc_low_peaks.py --input $out --output "$out/peaks.json"
& $py code/src/ft_tc_low_moments.py --output "$out/moments.json"
& $py code/src/ft_tc_low_refine.py --input $out --output "$out/refined.json"
& $py code/src/ft_tc_low_static.py --input "$out/peaks.json" --output "$out/static.json"
& $py code/src/ft_tc_low_photon.py --output "$out/photon.json"
& $py code/src/ft_tc_low_axis.py --input "$out/photon.json" --output "$out/axis.json"
& $py code/src/ft_tc_low_signal.py --input $out --output "$out/signal.json"
& $py code/src/ft_tc_low_fock.py --output "$out/fock.json"
& $py code/src/ft_tc_low_resolution.py --input $out --output "$out/resolution.json"
& $py code/src/ft_tc_low_plot.py --input $out --output "$out/light.json"
& $py -m unittest discover -s code/tests -p 'test_ft_tc_low_*.py'
~~~
