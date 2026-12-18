# FT-TC 首批锚点收尾与三临界候选小场检验

## 计算前约定

2026-12-18，接续[首轮](../2026-12-18-ft-tc-transfer-slice/README.md)和[加密](../2026-12-18-ft-tc-transfer-near/README.md)。
沿用[模型](../../../manuscript/theory/model.md)同一泡利矩阵约定，ℏ=kB=1，J=−.2、Δ=.2、ω=1，
$h=4g\varphi$。使用[配置](../../../code/configs/ft-tc-transfer-star.json)，单线程、无随机数。
固定 T* 为已知零场根的十进制近似 .257263616274686，耦合取数值计算的解析局部阈值。
此处不以自由能数据重新拟合 T* 或 g*。

- T=.245 的六阶预测给 h*≈.23978，局部阈值与等能耦合之差约 1.22e−4。
  双侧各取 3.2e−6、2e−5、5e−5 及中心，复核最近两侧和中心。
- T* 的二次项在局部阈值处消失，四次项近零，预测 $D(h)/h^6\to a_6\approx.037499$。
  耦合偏移取 ±.2、±.8、±3.2、±12.8（单位 1e−6）和零，四个正侧点均独立定场交叉。
  六阶近似预测最近正侧点 h≈.03714，D≈−1.97e−10。检验位移是否接近四次根趋势，不以四点认定临界指数。
- 同[首轮判据](../2026-12-18-ft-tc-transfer-slice/README.md#计算前约定)，独立自旋与可积链校准。
  主窗至 M=14、短窗至 12，分别搜索并加密，M 至 18 的长窗与开链 NLCE 加速结果定点检查。
  D 的经验诊断下限 1e−12，正负次序需同号且信号/诊断至少 10 倍。
  T* 不用零深度的信号比判定。若校准失败、求解器不收敛、超过场点或时间预算则停止。
- 固定 g 在 $[0,4g^2/\omega]$ 搜 D，96+48 段线性及对数网格再加倍。
  $g_{\rm equal}$ 另搜至 $8g_{\rm local}^2/\omega$ 并入解析端点。为减轻小场除以 $h^2$ 的误差，
  .245 等能网格从 .003 起，T* 从 .012 起。D 仍保留从零开始的所有区间，T* 另加下列六个固定场。
- [十进制复核](../../../code/src/ft_tc_transfer_precision.py)用 45 位算术，M=5…11、6…12、5…12 三窗。
  .245 检查中心与近邻，T* 检查最近正侧点及每个非正偏移的最负非零极小（若有）。
  T* 另在 h=.003、.006、.012、.024、.048、.096 直接算 D，不扣除拟合项。
  预设 .006 至 .048 的四点三窗均须为正，$D/h^6$ 相对解析 a₆ 偏差不超过 2%，
  窗间极差不超过 a₆ 的 0.5%。两端只诊断输入精度和高阶修正。高精度复核仍使用原阈值输入，
  与主窗共享 Trotter 分解，固定场满足判据只能支持小场形状，不能认证全域误差。
- 汇总前两批及本批实际计算的六个温度，区分有限位移交叉、候选与连续侧，锚点间不充作已验收相界。

## 结果

[主扫描](run/status.json)与[十进制复核](precision.json)用提交 `17f28e0`，Python 3.12.13，
NumPy 2.5.3，分别耗时 222.94 秒和 79.81 秒。[可解校准](run/calibration.json)20 项全部通过。
h≤.5 的校准点绝对误差至多 4.99e−14，全域最大约 1.02e−8。两温度分别有 525、632 个完整主窗场值。
[审计](audit.json)和[六点对照](anchors-inputs.json)用 `b5253cb`。以下 D 以同方法计算的正常态为零点。

![两温度的自由能差与近阈值分支](landscapes.png)

### 低温侧

[T=.245](run/T0.245000.json) 的首次等能在 $g_c\simeq .48941393$、$h_*\simeq .241868$，
位移从零跳至约 .123550，较局部失稳提前 $g_{\rm local}-g_c\simeq1.2312\times10^{-4}$。
[16 个耦合的分支表](branches.csv)中，距等能中心 ±3.2e−6 的非零分支 D 分别为 +1.9828e−7、
−2.0091e−7，信号为经验诊断的 1147、1132 倍。低侧非零解高于正常态，只有高侧由非零解占优。
等能处短窗 D≈−1.26e−12，落在方法综合诊断 1.75e−10 内，45 位复算约 +7.92e−15。
中心残差不判符号。三组搜索均未发现另一个可分辨的更低极小。

### 候选点的六阶检验

[原始文件](run/T0.257264.json)文件名只保留六位小数，计算用本页开头的 T*，取 $g_{\rm local}=.48880204310005765$。
解析系数数值为 $a_4\simeq2.06\times10^{-15}$、$a_6\simeq.03749897932$。
三窗在预设四点上均得到正值，$D/h^6$ 相对 $a_6$ 的最大偏差为 **0.0686%**，
最大窗间极差约为 $a_6$ 的 **0.000366%**。表中列 M=5…12 窗，端点仅供诊断。

| h | .003 | .006 | .012 | .024 | .048 | .096 |
|---|---:|---:|---:|---:|---:|---:|
| $D/h^6$ | .03749703 | .03749846 | .03749737 | .03749257 | .03747326 | .03739486 |

三组搜索中，h≥.012 的最低等能耦合均高于解析零场端点至少 7.11e−10。
在阈值处，h≥.096 的 D 采样值均不小于 2.927e−8。粗网格细化曾在 h≈.00483249
给出 D≈−6.19e−15，45 位复算为 +4.78e−16。低于经验底噪的负值不能作为有限位移交叉证据。

| $10^6(g-g_{\rm local})$ | 平衡位移绝对值 | D | 信号/诊断 |
|---:|---:|---:|---:|
| .2 | .018995 | −1.9690e−10 | 32.2 |
| .8 | .026888 | −1.5755e−9 | 126.5 |
| 3.2 | .038010 | −1.2609e−8 | 505.5 |
| 12.8 | .053790 | −1.0095e−7 | 2037.5 |

正侧偏移每扩大四倍，位移分别变为前一点的 1.416、1.414、1.415 倍，与六阶主导时的
$4^{1/4}=\sqrt{2}$ 相容。该检验以给定 T* 和解析局部阈值为输入，没有独立确定指数或汇合坐标。
完整扫描未检出先于该端点的可分辨远场交叉，有限场网格与外推仍不能严格排除遗漏。

![六个温度的对照](anchors.png)

[六点表](anchors.csv)只列离散估计。连续侧和候选点的参照值是局部阈值，深度列按定义为零，
跳跃列留空。左图虚线为解析局部阈值，右图仅连同一温度的正侧点。

### 搜索复查

原程序只在端点与细化结果中取最小值。近乎平坦时，细化结果可能略高于已测网格值。
报告程序在内存中补比原网格，不覆盖原始文件。[四处修正](audit.json)均在 T*。
三组有限场最低等能值分别下降约 8.70e−12、1.45e−11、2.46e−11，仍高于零场端点。
短窗固定 g 的最低 D 再降约 1.16e−15。[追加复算](grid-precision.json)覆盖修正前后五个不同场值，
三窗 D 都为正。临界耦合和分支判读未变。后续扫描已在搜索时直接保留较低的网格值。

## 复现

在项目根目录使用新输出路径。复现原始搜索用 `17f28e0` 执行前两个命令，审计与汇总用
`b5253cb` 的程序。若全程使用修正后版本，可直接复查物理结果，报告中不会再出现这四处事后修正。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'results/runs/NEW-star'
& $py code/src/ft_tc_transfer_slice.py --config code/configs/ft-tc-transfer-star.json --output "$out/run"
& $py code/src/ft_tc_transfer_precision.py --run "$out/run"
& $py code/src/ft_tc_transfer_report.py --run "$out/run"
& $py code/src/ft_tc_transfer_anchors.py --batches results/runs/2026-12-18-ft-tc-transfer-slice results/runs/2026-12-18-ft-tc-transfer-near $out
```

对原版本扫描补算网格修正前后的 D 时，在同一解释器中运行以下代码。

```python
import json,sys
from pathlib import Path
from decimal import localcontext
sys.path.insert(0,'code/src')
from ft_tc_transfer_precision import check,sha256,write_json
run=Path('results/runs/NEW-star/run')
path=run/'T0.257264.json'
data=json.loads(path.read_text())
status=json.loads((run/'status.json').read_text())
assert sha256(path)==status['sha256'][path.name]
pairs=set()
for scan in data['scans'].values():
    for r in [scan['equal'],*scan['fixed_g']]:
        y,h=min(zip(r['values'],r['grid']))
        if y<r['best']['value']:
            pairs.update([(h,r.get('offset',0)),(r['best']['h'],r.get('offset',0))])
with localcontext() as ctx:
    ctx.prec=45
    result=check(data,status['config'],[('grid_audit',h,dg) for h,dg in sorted(pairs)])
out=run.parent/'grid-precision.json'
assert not out.exists()
write_json(out,dict(version=status['provenance']['code_version'],seed=None,precision=45,
    input_sha256=sha256(path),check=result))
```
