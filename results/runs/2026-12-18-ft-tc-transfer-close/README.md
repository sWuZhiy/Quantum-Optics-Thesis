# 热三临界候选两侧再加密

## 计算前约定

2026-12-18，在[首批六温度](../2026-12-18-ft-tc-transfer-star/README.md)基础上，按[模型](../../../manuscript/theory/model.md)
固定 J=−.2、Δ=.2、ω=1，泡利矩阵，ℏ=kB=1，h=4gφ。使用[本批配置](../../../code/configs/ft-tc-transfer-close.json)，
确定性单线程，无随机数。T=.2565 与 .258 分别位于候选温度以下与以上约 .00075。

1. 六阶近似在 .2565 给出 h*≈.06139，位移跳跃≈.03139，耦合深度 d≈5.00e−7。
   由 $r+2a_4 h^2+3a_6 h^4=0$ 判别式为零估计，亚稳分支低侧宽度约 d/3。
   细网格等能中心两侧取偏移 ±.075、±.125、±.25（单位 1e−6），中心及 ±.125 定点复核。
   .258 取局部阈值及其两侧 ±.125、±.5、±2，另加 +8，单位同上。四个正侧点均交叉，
   最近点的预期能差仅约 −1.6e−11。若信号不足，直接标未分辨。
2. [首轮同方法作差、外推及验收标准](../2026-12-18-ft-tc-transfer-slice/README.md#计算前约定)不变。
   两温度分别做十个可解基准。等能曲线取解析零场端点和 [.003,8g_local²/ω]，固定 g 的 D 从 0 搜到 4g²/ω。
   112 段线性叠加 64 段对数网格，另作加倍。保留原网格与细化极小中的最低值，采样点单列。
   全域主窗与短窗独立搜索，长窗和开链 NLCE 加速值定场交叉。可辨点需自由能次序一致且信号至少为经验诊断的 10 倍。
3. 45 位十进制复核 .2565 中心及近邻两点，.258 的 h=.003、最近正侧点和各非正偏移上
   三组搜索中最负的非零候选（若有）。重算不同外推窗只诊断算术和离散误差。
   本批仍以 h=.003 作为非零分支报告下限，追加检查不能穷尽小于此值的所有场。
4. 目标为缩小已有变阶温区。若通过，汇总四批分立锚点。后续插值和指数拟合均不视作本批验证结果。

## 结果

[主扫描](run/status.json)、[精度复核](precision.json)与[报告](audit.json)使用 `b5253cb`，
Python 3.12.13、NumPy 2.5.3。主扫描 217.75 秒，45 位复核 63.14 秒。
[可解校准](run/calibration.json)20 项通过，h≤.5 的校准点最大绝对误差约 2.58e−14，
全域约 6.21e−9。两温度各有 572、584 个完整主窗场值，报告重放未检出遗漏的更低采样值。
每个耦合的非零分支和搜索界列在[分支表](branches.csv)。

![一级侧的双极小共存与连续侧的零场起始](landscapes.png)

图中 $D_g(h)=\Phi_T(h/(4g))-\Phi_T(0)$，纵轴单位左右相差十倍。两边都以各自的临界耦合估计为中心。
左图虚线在零与有限 h 各有一个等高谷底。右图虚线只在零处达到最低，红线最低点随偏移减小靠近零。
圆点表示选出的极小，低侧的非零极小可能高于正常态。下表的 D 和位移均取非零分支，中心行只检查等能残差。

| T | $10^6(g-g_{\rm ref})$ | 非零位移 | D | 经验诊断 | 信号/诊断 |
|---|---:|---:|---:|---:|---:|
| .2565 | −.125 | .028662 | +4.6745e−10 | 1.40e−11 | 33.3 |
| .2565 | 0 | .031408 | 约 0 | 1.67e−11 | 等能 |
| .2565 | +.125 | .033078 | −5.3334e−10 | 1.85e−11 | 28.8 |
| .258 | +.125 | .007835 | −1.5850e−11 | 1.18e−12 | 13.4 |
| .258 | +.5 | .014807 | −2.3442e−10 | 4.02e−12 | 58.3 |
| .258 | +2 | .025902 | −3.0616e−9 | 1.20e−11 | 255.7 |
| .258 | +8 | .041683 | −3.3887e−8 | 3.05e−11 | 1110.3 |

### 一级交叉与连续起始

- [T=.2565](run/T0.256500.json) 的 $g_c\simeq.4888380116$，$h_*\simeq.0614134$。
  $d=g_{\rm local}-g_c\simeq5.00082\times10^{-7}$，为深度诊断的 120.6 倍。跳跃和深度比六阶近似分别大约
  0.043% 和 0.109%。中心的三组位移极差约 1.53e−5，45 位复核 D≈−2.47e−17。
  因此中心按等能处理。跨过中心时 D 改号，平衡位移从零跳到有限值。
- [T=.258](run/T0.258000.json) 的 $a_4\simeq.00027363>0$，三组搜索均以解析端点
  $g_{\rm local}\simeq.4887681157$ 为最低阈值，h≥.003 的最低等能耦合比端点高约 2.17e−9 或更多。
  最靠近阈值的正侧点三组位移极差约 5.10e−5，45 位复核 D≈−1.58513e−11。
  负偏移 −2e−6、−5e−7 及阈值处的最负微小残差在三窗复算后均转正，分别约为
  1.89e−15、9.11e−16、1.74e−15。阈值处 h=.003 的高精度 D≈2.22e−14。
  这些值低于双精度扫描的报告门槛。阈值及低侧没有检出可分辨的更低分支，正侧位移逐步靠近零。

上表的主导诊断均来自两组开链数值关联簇展开（numerical linked-cluster expansion，NLCE）
加速窗口之差。最近连续侧点的两个 NLCE 值约 −1.4491e−11 和 −1.5676e−11，与三组转移矩阵结果同号。
直接缩小偏移会进一步压低信号。经验诊断不是严格误差界，长窗与 NLCE 只在指定场交叉，
没有各自重新优化全部场值。

## 八个温度的对照

![四批相界估计与连续侧位移](anchors.png)

[数据表](anchors.csv)和[输入校验值](anchors-inputs.json)来自[汇总脚本](../../../code/src/ft_tc_transfer_anchors.py)。
图例及零深度的定义见[首批六点](../2026-12-18-ft-tc-transfer-star/README.md#候选点的六阶检验)。
最近两种相变类型的间隔由 .005 缩至 .0015。图中没有把未扫描区间连成已确认的相界。

### 事后对照

若六阶近似在汇合附近适用，$a_4$ 有简单零点，则一级侧位移跳跃平方与 $\sqrt d$ 都应在接近汇合时
近似线性趋零。取相邻两个温度 x、y，对应量为 a、b，用 $y+(y-x)b/(a-b)$ 估算直线零点。
公式中没有代入候选温度。选点和线性假设仍来自同一模型，两列共用同一批自由能，不能视为独立测量。

| 一级侧温度对 | 由跳跃平方估算 | 由深度平方根估算 |
|---|---:|---:|
| .245、.250 | .2575743 | .2574590 |
| .250、.255 | .2573180 | .2572960 |
| .255、.2565 | .2572682 | .2572668 |

最近一对温度分别换用全部三组位移与五组定场深度，逐对组合。零点范围分别为
.2572681–.2572694、.2572610–.2572674。两者对窗口的敏感度不同，位移一列还固定了主窗等能耦合。
这只反映选取已有数值的影响，未计非线性截断偏差。不能用这两个范围充当置信区间或替换已验收的离散结果。

## 复现

项目根目录下使用新目录，已有三批审计文件作为汇总输入。下列命令均使用上述版本。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'results/runs/NEW-close'
& $py code/src/ft_tc_transfer_slice.py --config code/configs/ft-tc-transfer-close.json --output "$out/run"
& $py code/src/ft_tc_transfer_precision.py --run "$out/run"
& $py code/src/ft_tc_transfer_report.py --run "$out/run"
& $py code/src/ft_tc_transfer_anchors.py --batches results/runs/2026-12-18-ft-tc-transfer-slice results/runs/2026-12-18-ft-tc-transfer-near results/runs/2026-12-18-ft-tc-transfer-star $out
```

以下代码从已归档的数据表和四批原始结果复算事后对照。

```python
import csv, math
from pathlib import Path
path=Path('results/runs/2026-12-18-ft-tc-transfer-close/anchors.csv')
with path.open(encoding='utf8',newline='') as f:
    rows=[r for r in csv.DictReader(f) if r["type"]=="first_order"]
def zero(x,y,a,b):
    assert a>b>0 and y>x
    return y+(y-x)*b/(a-b)
for p,q in zip(rows, rows[1:]):
    x,y=float(p["T"]),float(q["T"])
    s=[float(r["jump_if_resolved"])**2 for r in (p,q)]
    t=[math.sqrt(float(r["depth"])) for r in (p,q)]
    print(x,y,zero(x,y,*s),zero(x,y,*t))
import json,itertools
from pathlib import Path
folders=["star","slice","near","close"]
ends=[]
for tag,r in zip(folders, rows, strict=True):
    loc=Path("results/runs")/("2026-12-18-ft-tc-transfer-"+tag)/"run"
    v=json.loads((loc/f"T{float(r['T']):.6f}.json").read_text())
    assert v["center"]==float(r["g_reference"])
    p=next(p for p in v["probes"] if p["offset"]==0)
    jump=[w["phi"]**2 for w in p["tracks"].values()]
    depth=[math.sqrt(d) for d in v["onset_check"]["depth"]["values"].values()]
    ends.append((v["T"],jump,depth))
(x,*A),(y,*B)=ends[-2:]
for a,b in zip(A,B):
    vals=[zero(x,y,u,v) for u,v in itertools.product(a,b)]
    print(min(vals),max(vals))
```
