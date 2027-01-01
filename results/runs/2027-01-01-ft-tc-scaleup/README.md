# 有限尺寸读出与不同纵场的峰序

2027-01-01 UTC 至本地 2027-01-02。基线 012d6d373903a877e8312bd5668531dc5ca9962d。程序、测试和归档数据同批提交。[审计清单](audit.json)保存脚本及数据 SHA-256。主模型是单模平衡一维周期链，$J=-0.2,\ \hbar=k_B=\omega=1$。除[虚时桥抽样](dyn/README.md)使用种子 3012701 外，下面的计算均为确定性。异轴算例单列单位。

- [纵场、变阶与重入](field/README.md)包含各截面的能谱、验证、相界与峰序两张图。
- [动态修正和小环量子热谱](dyn/README.md)说明怎样检查质心近似、非高斯项和特殊调参路径。
- [量子均值界与固定温度抽样](bound/README.md)说明两类观测任务。下文的 $N$ 均为每个系统的自旋数。
- [读出定义与估计流程](../../../manuscript/theory/finite-t-scaleup-mixture.md)及[主张分级](../../../docs/claims.md#c04-读出规模与峰位分离的适用范围)。

## 1　同一个温窗里还差多少

![有限尺寸、温窗与峰位分辨](thermal/sizes.png)

图由 [plot](../../../code/src/ft_tc_scaleup_plot.py) 生成，来源见[图记录](thermal/plot.json)。B、C 的横坐标为离散截面等距排列。A 和 B 讨论已标定共存点两侧的精确热均值，光子密度差与能量密度差都要在热力学跳幅的 5% 以内。C 是另一个问题，分别在两峰温度比较大小。

取 $\Delta=0.3985$ 的原折中点，$t\simeq0.13862124$，$g\simeq0.5472942632$。严格界使用真实共存参数所在的包围，数值积分使用中值。在两侧测量时保持相同耦合。

| 半温窗 $\tau$ | 必要的 $N$ 下限 | 独立热谱与质心预测 | 足够的 $N$ 上界 |
|---|---:|---:|---:|
| 原窗 $7.486\times10^{-7}$，上轮 | 5,599,851,947 | — | 1,188,966,804,862 |
| 同一原窗，本轮 | 42,800,000,001 | 约 $4.3264\times10^{10}$ | 63,660,000,000 |
| 扩大至 $1.8715\times10^{-6}$ | 未重算 | 约 $1.728\times10^{10}$ | 28,320,000,000 |

[前次结果](../2027-01-01-ft-tc-strong/README.md)由[光子对比度排除](thermal/exclude.json)和[均值充分界](bound/means.json)收紧。排除方法见[逐段权重优化](../../../manuscript/theory/finite-t-scaleup-exclude.md)。原窗上下界之比由约 212 减到 1.487。扩窗的上界是所试离散方案中的最小值，继续扩窗不一定更好。尺寸预测使用[有限场谱](thermal/rings.json)、[积分扫描](thermal/mixture.json)和[高阶复核](thermal/corrected.json)。原窗无限尺寸的两项比值约 1.00974、1.00976。保持相同参数，最后两个谱长在折中点各窗给出的尺寸最大相对变化约 $1.1\times10^{-8}$。所有原有窗口加入下一阶动态项后最大相对变化小于 $6\times10^{-9}$。这些均为稳定性诊断。

## 2　把纵场降至 0.30

用[宽场谱](thermal/wide.json)选择 $t=0.1744405458$。对固定 $g=0.5225161172$，[全场压力及量子界](thermal/finite.json)用 $6,8,9,10,11$ 站的整数热迹、整轴排除及非静态量子路径包围。所比较共存目标在 $P\in[0.0431744,0.0431974]$、$Q\in[0.00082462,0.00082565]$ 内。推导见[完整振子](../../../manuscript/theory/finite-t-scaleup-pressure.md)。[同一名义耦合预测](thermal/calibration.json)和严格条件分列。

| 半温窗 | 均值过线预测 $N$ | 均值充分界 $N$ |
|---|---:|---:|
| 0.00035 | 390,686 | 41,300,000 |
| 0.00040 | 342,416 | 41,900,000 |
| 0.00070 | 197,602 | 53,300,000 |
| 0.001744405458 | 82,046 | 393,200,000 |

最后一行预测最低，保证最松。温窗扩大使带宽余量缩小，尤其影响内能割线。第一行另有有限样本方案。每侧独立制备两次，分别测原始光场正交分量和总能量，各一次。$N\ge136,900,000$ 时，两项误差任一超过 5% 的概率上界小于 0.05。这里假设精确热化和无噪声投影，总能量包括耦合。没有证明实验可按此方式制备或测量。

## 3　强信号与可分辨峰顶的冲突

折中温度是沿共存线使两种归一化跳幅中较小者最大的温度。此处先固定无限系统温窗偏差为 1%，两项均值相对误差容许 5%。[积分](thermal/mixture.json)和[补充截面](thermal/screen.json)给出以下估计。最后一列为三组比较中最小的相对误差阈值，再对不同长度、消项和网格取小者。它只用于排序筛选。

| $\Delta$ | 折中点的 $N$ | 区分峰顶与对照的单读数误差阈值约值 |
|---|---:|---:|
| 0.30 | $2.92\times10^5$ | 0.0204% |
| 0.35 | $2.44\times10^6$ | 0.122% |
| 0.38 | $3.61\times10^7$ | 0.489% |
| 0.39 | $2.62\times10^8$ | 1.11% |
| 0.395 | $1.81\times10^9$ | 2.36% |
| 0.3985 | $4.22\times10^{10}$ | 7.77% |
| 0.3995 | $4.71\times10^{11}$ | 11.47% |

为检验排序，按每种假定精度从 11 个离散纵场中选出满足三组比较且两种峰值都最强者。在光子峰和潜热峰处分别调耦合，两处均读取两项热均值。无限尺寸温窗偏差预算取容差的 40%。下表是[两处复算](thermal/pair.json)，每列为自旋数的数值预测。每行容差不同，不能跨行当作固定容差比值。

| $\Delta$ | 容差 | 光子峰处 | 潜热峰处 |
|---|---:|---:|---:|
| 0.30 | 0.01% | $1.073\times10^{10}$ | $2.70\times10^8$ |
| 0.35 | 0.1% | $8.54\times10^8$ | $2.42\times10^8$ |
| 0.39 | 1% | $6.73\times10^8$ | $2.04\times10^9$ |
| 0.395 | 2% | $1.73\times10^9$ | $5.89\times10^9$ |
| 0.3985 | 5% | $1.37\times10^{10}$ | $3.97\times10^{10}$ |

以 0.39 为例，$T_P\simeq0.12242,\ T_Q\simeq0.16581$。对应半窗约 $1.9313\times10^{-5},2.2946\times10^{-6}$。[标定试算](thermal/calibration.json)取同一对读数的耦合偏移为 $0,\pm f\tau Qg/(2tP)$，冷热端温差误差各独立取 $0,\pm f\tau$。当 $f=0.2$ 时，潜热峰处的最大绝对偏移约为 $6.27\times10^{-9}$ 和 $4.59\times10^{-7}$。在所测组合中，按两峰共用尺寸约 $2.04\times10^9$ 读出，该处最大相对误差 4.96%，增加到 1.5 倍后为 0.93%。这里只查离散点，未替仪器噪声和统计波动留出独立预算。零温参照及两峰位置预先给定。

## 4　对照与标度

[异轴重算](thermal/axes.json)使用可积链 $J=\omega=1$。激发隙相等的约化静态场约为 0.622467。静态场取 0.3 时，扫描的光子全局峰在零温，带符号潜热在 $T\simeq0.54576$ 换号。取 0.9 时出现正温光子峰，峰温约 0.13858，潜热为负。以上是本项目的数值对照，模型与[文献来源](../../../literature/reading-list.md#改变相互作用轴后的热峰对照)分列。

[尺寸极限的积分表](thermal/limit.json)包含普通截面和热折返交点、三种偏差预算、三组求积阶数以及无穷区间自适应复核。见[推导](../../../manuscript/theory/finite-t-scaleup-limit.md)及[更强消项](../../../manuscript/theory/finite-t-scaleup-dyn-tangent.md)。所验证的极限函数不提供指定有限 $N$ 的严格余项。

## 5　复算与审计

在项目根目录执行。输出目录必须为新目录。下列脚本以已提交的上游数据为输入，可分别复算。重建所有上游输入时，按[纵场](field/README.md)、[动态](dyn/README.md)、[充分界](bound/README.md)的说明运行，再把输入根切换至复建树。记录的版本、时间和输入哈希会因环境不同而变，比较科学字段时须分开处理。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$run = 'results/runs/2027-01-01-ft-tc-scaleup'
$old = 'results/runs/2027-01-01-ft-tc-strong'
$check = 'tmp/scaleup-replay'
New-Item -ItemType Directory -Path "$check/thermal"
foreach ($name in 'rings','wide','axes') {
    & $py "code/src/ft_tc_scaleup_$name.py" --output "$check/thermal/$name.json"
}
& $py code/src/ft_tc_scaleup_mix.py --input $run --output "$check/thermal/mixture.json"
foreach ($name in 'corrected','limit','screen','pair','calibration','plot') {
    & $py "code/src/ft_tc_scaleup_$name.py" --input $run --output "$check/thermal/$name.json"
}
& $py code/src/ft_tc_scaleup_exclude.py --input $old --output "$check/thermal/exclude.json"
& $py code/src/ft_tc_scaleup_joint.py --input "$run/worker" --output "$check/thermal/finite.json"
& $py code/src/ft_tc_scaleup_audit.py --input $run --replay --output "$check/audit.json"
~~~

[小主机热迹](worker/)保留启动、登记与只读监督脚本、五组状态和输出，使用独立目录回传。单独重算热迹可按下例改变站数，取 6、8、9、10、11。复用任务计划程序前需改用新的任务名称和工作目录，勿覆盖提交的原始输出。

~~~powershell
& $py code/src/ft_tc_scaleup_trace.py --delta 0.3 --n 11 --output "$check/worker/3-11/trace.json"
~~~

[顶层审计](../../../code/src/ft_tc_scaleup_audit.py)复核所用文件、图、任务状态和同窗比较，重算质心、下一阶、尺寸极限和异轴对照。[纵场审计](field/audit.json)另有八项重算。开发中的根目录 rings、wide 两次试算、早期 thermal/joint 和 bound/shots 未纳入清单，分别采用基态牛顿修正、补足半温窗的 finite 以及校正置信预算后的 readout。
