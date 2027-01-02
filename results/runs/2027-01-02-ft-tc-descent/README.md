# 低场热增量、激发谱与有限量子腔

对应 [P177](../../../docs/viewpoints.md) 和 [C04 的条件与证据等级](../../../docs/claims.md#c04-低场反转与有限尺寸误判)。[结果图](figures/summary.png)与[生成记录](figures/record.json)分开显示全场结果、稀薄激发估计、有限腔外推及分类代价。图中的纵轴和假设按面板区分，图只供本轮复核。

## 数据和推导

| 问题 | 可复算记录 | 推导和限制 |
|---|---|---|
| 两个任意全局峰的相对位置 | [中温覆盖](field/cover.json)、[远场](outer/far.json)、[高温](outer/heat.json)、[位置收紧](field/sharp.json)、[五个截面](field/focus.json)、[共同选温](field/windows.json) | [共存线与全温衔接](../../../manuscript/theory/finite-t-descent-field.md) |
| 冷端如何排除更高的峰 | [零温锚点](field/cold.json)、[补充冷端](frost/cold.json)、[连续温区](frost/proof.json) | [正迹矩与余项](../../../manuscript/theory/finite-t-descent-frost.md) |
| 极低温上升的必要假设 | [有限环](gap/README.md)、[变分激发](tangent/tangent.json)、[连续动量](tangent/dispersion.json) | [低温推导](../../../manuscript/theory/finite-t-descent-gap.md)、[无限链数值检验](../../../manuscript/theory/finite-t-descent-tangent.md) |
| 低温候选附近的其他峰 | [温区拼接、全场与短开链](again/README.md) | [可排除的范围](../../../manuscript/theory/finite-t-descent-again.md) |
| 预选读数与未校准温度误判 | [窗口](size/README.md)、[带权判读](vote/README.md) | [有限腔的条件](../../../manuscript/theory/finite-t-descent-size.md)、[判读规则与反例](../../../manuscript/theory/finite-t-descent-vote.md) |
| 两尺寸校正是否可靠 | [初步近似](bias/README.md)、[连续时间比较](check/README.md)、[相对误差](accuracy/pairs.json)、[固定增益](accuracy/shared.json) | [读数的偏差](../../../manuscript/theory/finite-t-descent-bias.md)、[非高斯项](../../../manuscript/theory/finite-t-descent-check.md)、[幅度与预算](../../../manuscript/theory/finite-t-descent-accuracy.md) |

## 复算

基线 `d936428c0795e8f384e37cf65675fd0e4776bb53` 加本次脚本。以 JSON 的 `hashes` 核对代码与上游输入的 SHA-256，`payload` 对应压缩表，图的 `sha256` 对应 PNG。Python 3.12.13。下列运行使用单线程本机环境。激发谱计算的随机种子为 1807，确定性计算为 `null`。辅助环的长度、物理系统尺寸和张量键维各自独立。模型与无量纲单位见推导首节。`passed` 代表脚本所列检查通过，各文件的证明范围依相应推导和 `scope` 判定。

从仓库根目录运行 PowerShell，选一个不存在的临时目录。下列命令逐项复算，允许直接使用库内已核对的上游文件。`heat` 从输出同目录读取 `heatgrid`，`tables` 从 `--folder` 读取 `nodes`，`frost_table` 从 `--input` 读取中间矩。其余依赖本轮记录的脚本按仓库内的固定相对路径读取，改变 `--output` 仅改变写入位置。需要完全从头串联时，在独立工作副本内保留先前各轮输入，将每一步复算结果放到本轮对应相对路径后再运行下游。保留原仓库和全部原始记录。压缩头、运行版本与浮点库可能不同，比较解压出的表、检查条件和数值收敛，勿跨版本混用摘要。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$run = Join-Path (Get-Location) 'tmp/ft-descent-replay'
if (Test-Path -LiteralPath $run) { throw 'Select a fresh output directory' }
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:BLIS_NUM_THREADS = '1'
function Invoke-DescentStep([string]$Name, [string]$Destination) {
    & $py -B "code/src/ft_tc_descent_$Name.py" --output "$run/$Destination"
    if ($LASTEXITCODE -ne 0) { throw $Name }
}
Invoke-DescentStep heatgrid outer
Invoke-DescentStep heat outer/heat.json
Invoke-DescentStep far outer/far.json
Invoke-DescentStep cold field/cold.json
Invoke-DescentStep nodes field
& $py -B code/src/ft_tc_descent_tables.py --folder "$run/field"
if ($LASTEXITCODE -ne 0) { throw 'tables' }
Invoke-DescentStep bounds field/majorants.json
foreach ($step in 'witness','cover','windows','distance','sharp','focus') {
    Invoke-DescentStep $step "field/$step.json"
}
Invoke-DescentStep frost_moments moments
& $py -B code/src/ft_tc_descent_frost_table.py --input "$run/moments" --output "$run/frost/table.json"
if ($LASTEXITCODE -ne 0) { throw 'frost_table' }
Invoke-DescentStep frost_cold frost/cold.json
Invoke-DescentStep frost frost/proof.json
Invoke-DescentStep tangent tangent/tangent.json
Invoke-DescentStep dispersion tangent/dispersion.json
Invoke-DescentStep accuracy accuracy/pairs.json
Invoke-DescentStep shared accuracy/shared.json
Invoke-DescentStep plot figures
& $py -m unittest discover -s code/tests -p 'test_ft_tc_descent_*.py'
```

`frost_moments` 的两个临时矩文件可按[表记录](frost/table.json)的 `uncompressed` 核对。其他分组的命令及依赖见上表各子目录。`accuracy` 在 `check` 与 `vote` 之后执行，`shared` 在 `accuracy` 之后执行，`plot` 使用当前归档的七个数据文件，具体输入见[绘图程序](../../../code/src/ft_tc_descent_plot.py)。

## 复现时注意的两个旧测试

本轮曾在单线程整套测试中三次遇到 `test_safe_reduction` 报错。按顺序复核前 174 个测试，一次捕获到 $N=6$、12 个光子能级时 `ft_tc_deep_light.spectrum` 的维里残差为 `NaN`，另两次整段复核正常。尚未确定非有限值最先在哪个算子产生。单独对原三个尺寸在默认和显式 Haswell 下各重复 120 轮均未复现。此次有限腔小环对照采用独立收缩的 `safe_spectrum`，以本批原命令重算 [Fock 对照](bias/fock.json)，8 条记录和整个 JSON 解析值相同。该复算不能排除参考实现偶发异常。

在本机把 OpenBLAS 内核显式改为 Sandybridge 做诊断，原维里测试通过，但旧 `test_two_peak_budget` 的时间尺度比值偏离 1 约 $5.93\times10^{-7}$，未通过原八位比较。保留两项原测试和阈值。Sandybridge 仅用于这次诊断，不用于生成本批记录。全套最终复查见[工作记录](../../../docs/log.md)。

## 复核增益漂移表

在仓库根目录用上述 Python 环境运行以下代码。按输出行顺序给出每个方案的整数 ppm 容限，0 表示原本未通过。检查全部已通过方案的两个温度和 1,536 组端点，以分数重算阈值、浮动项及相对误差。它只核验[漂移推导](../../../manuscript/theory/finite-t-descent-accuracy.md#6-原制备预算还能容忍多大的增益漂移)的传播，不改变上游数值输入的证据等级。

```python
import json
from pathlib import Path
from fractions import Fraction as F
R = Path('results/runs/2027-01-02-ft-tc-descent')
import itertools
s=json.loads((R/'accuracy/shared.json').read_bytes(),parse_float=F)
b0,b1=map(F,s['P0']);b=(b0+b1)/2
total=0
for r,ppm in zip(s['trials'],[2,6,0,1,1,9,0,13,25,38,19,84,133,17],strict=True):
 if not ppm:
  assert r['total'] is None
  continue
 n,k,g=r['N'],r['K'],r['gain']; span=F(ppm,10**6)
 cap=[]
 for a in r['pair']:
  bounds=[]
  for z in a["plan"]["measurements"]:
   bounds.append([h['cut']**2/(1+h['sign']*g)**2 for h in z['tests']])
  u=a["unscaled"][0][1]+a["plan"]["measurements"][0]["radius"]/(1-g)**2
  cap.append(F(".0099")*a['margin']*(k-n)/(2*(1+g)*n*u))
  for p,q,sign,eta,P,P0 in itertools.product(*bounds,(-1,1),(1-g,1+g),map(F,a['thermal']),(b0,b1)):
   m=eta**2*(k*q-n*p)/(k-n)+sign*2*(1+g)*span*n*p/(k-n)-b
   assert abs(m-(P-P0))<r["relative"]*abs(P-P0)
   total+=1
 assert int(min(cap)*10**6)==ppm
print('exact rational endpoint checks',total)
```
