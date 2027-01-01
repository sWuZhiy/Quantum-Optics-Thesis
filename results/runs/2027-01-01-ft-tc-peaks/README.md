# FT-TC　峰序、反例与读出条件

2027-01-01。基线 c13ec0c26112af691eb0bcc86c937dc076cc8bec。确定性计算，seed 为 null。各记录的 hashes 给出直接输入和程序版本。采用[前次升温窗口](../2027-01-01-ft-tc-scaling/README.md)，单位 $\omega=k_B=\hbar=1$，链上 $J=-0.2$。两个多能级对照有各自的归一化与控制参数。

![两种热贡献和峰顶放大](mechanism.png)

图 A 取切触极限。图 B 是 $\Delta=0.40024$ 的 101 个温度点及两峰外包中值，按耦合排序，线段引导读图。两条曲线按各自最大值归一化。见[样本、图源及哈希](mechanism.json)。

## 1. 主链的复算

[计算原理](../../../manuscript/theory/finite-t-peak-bounds.md)与[物理解释](../../../manuscript/theory/finite-t-peak-mechanism.md)分列。保留[新系数](chart.json)、[连续分段、邻域权重及峰线导数](audit.json)。64 个温段覆盖整个指定纵场带。切触前的所有一级入口均通过唯一性和峰序检查。下表给出主截面外包，末位向外放宽。

| 取峰量 | 耦合 | 入口温度 | $P$ | $10^8 Q$ |
|---|---|---|---:|---:|
| 位移或其平方 $P$ | [0.547741914451, 0.547741914456] | [0.1255938487, 0.1255938497] | 约 0.000009887 | 1.18257 |
| 潜热 $Q$ | [0.547739752493, 0.547739752503] | [0.1264039351, 0.1264039376] | 约 0.000009641 | 1.21475 |

耦合峰距在 $[2.161949,2.161962]\times10^{-6}$。与旧区间相比，按未截位端点计算，宽度缩小至少 566 倍。两处 $P,Q$ 的相对反差分别约 2.486%、2.649%。位移 $\Phi=\sqrt P$ 的相对反差约为前者的一半。两个峰框完全分开。结果限定在模型计算，精度不能直接移作实验误差。

## 2. 尺度和读出检验

[信号记录](signal.json)对名义参数、纵场漂移、间接估计、静态势垒和 8.4 GHz 的假想能标分别计量。判别条件与[实际可分辨性的限制](../../../manuscript/theory/finite-t-peak-signal.md)应当同时阅读。protocol 中两组设置均须已经测得共存分支。此时大耦合处的 $10^6 P$ 可读到 [9.839,9.908]，小耦合处为 [9.580,9.673]，重建的 $10^8Q$ 分别在 [1.172,1.190] 和 [1.205,1.221]。这是设定的有界误差情景，没有观测数据进入计算。

[另五个纵场](contrast.json)直接用新系数和峰间二阶导数检验相对反差与静态势垒。首项系数分别约为 $1530.166$ 与 $0.02211145$，所乘幂次为 $\epsilon,\epsilon^3$，$\epsilon=\Delta_*-\Delta$。两处势垒均用实际场路径的曲率范围包住。表内每一格取两处的较大相对误差上界，比较实际量除以未截位首项后与 1 的距离。

| 名义 $\epsilon$ | 相对反差 | 静态势垒 |
|---|---:|---:|
| $10^{-8}$ | $2.34\times10^{-4}$ | $4.57\times10^{-5}$ |
| $10^{-10}$ | $2.35\times10^{-6}$ | $4.61\times10^{-7}$ |
| $10^{-12}$ | $5.53\times10^{-7}$ | $2.30\times10^{-7}$ |
| $10^{-14}$ | $5.18\times10^{-5}$ | $2.24\times10^{-5}$ |
| $10^{-16}$ | $5.19\times10^{-3}$ | $2.24\times10^{-3}$ |

最小两组的相对外包变宽。纵场插值余量在信号趋零时占比上升，不据此声称发生标度交叉。保留前次同一位置的直接路径计算作为独立的低阶核验。

## 3. 其他模型

- [He 公开参数的复算](he.json)按[两对能级的闭式解](../../../manuscript/theory/finite-t-peak-he.md)和独立矩阵对角化交叉检查，含三轮网格。数据包来源、校验与证据边界见[文献核查](../../../literature/reading-list.md#he-正式版和公开数据)。作者的外部数字只作对照。两峰的全弧比较为项目数值结果。
- [对照的精确系数和九组全迹求解](control.json)对应[可交换多能级构造](../../../manuscript/theory/finite-t-peak-control.md)。结构反例适用于切触点的充分小邻域，有限样本验证不取代全场论证。

## 4. 复算

在项目根目录执行，选择尚未使用的输出目录。需要前次已提交的升温和标度记录。图形要求系统中有一种受支持的中文字体。独立对照不需要向外部网站发请求。复算时 Git 基线与文件路径会变化，比较数值区间、峰序和符号。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/peak-replay-new'
& $py code/src/ft_tc_peak_chart.py --output "$out/chart.json"
& $py code/src/ft_tc_peak_audit.py --input $out --output "$out/audit.json"
& $py code/src/ft_tc_peak_signal.py --input $out --output "$out/signal.json"
& $py code/src/ft_tc_peak_contrast.py --input $out --output "$out/contrast.json"
& $py code/src/ft_tc_peak_control.py --output "$out/control.json"
& $py code/src/ft_tc_peak_he.py --output "$out/he.json"
& $py code/src/ft_tc_peak_plot.py --input $out --output "$out/mechanism.png"
& $py -m unittest discover -s code/tests
~~~
