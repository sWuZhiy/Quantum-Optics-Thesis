# FT-TC 主截面加密，T=0.255 与 0.260

## 计算前约定

2026-12-18，接续[首轮两个温度](../2026-12-18-ft-tc-transfer-slice/README.md)。
[本批配置](../../../code/configs/ft-tc-transfer-near.json)沿用[模型和方法](../../../manuscript/theory/numerics.md#有限温求解器的选择)。
泡利矩阵，ℏ=kB=1，J=−.2、Δ=.2、ω=1，h=4gφ。确定性单线程，无随机数。
本批只求主截面两处的全场自由能，既有零场解析系数用于选点，独立扫描不以预测极小位置作括区。

### 选择耦合偏移

取 `ft_tc_sextic_infinite.infinite_coefficients` 的 a₂、a₄、a₆。令
$r=\omega/(16g^2)+a_2$，$y=h^2$，局部近似为 $D\simeq ry+a_4 y^2+a_6 y^3$。

- T=.255 的 a₄≈−.00084065。六阶预测 $h_*=\sqrt{-a_4/(2a_6)}\simeq.10529$，
  $g_{\rm local}-g_c\simeq g_{\rm local}a_4^2/(8a_6|a_2|)=4.36\times10^{-6}$。
  围绕细网格首次等能值取 0、±.5、±1、±2（单位 1e−6），重点复核中心及 ±.5。
- T=.260 的 a₄≈.00101670。由 $r+2a_4y+3a_6y^2=0$ 估计在局部阈值上方 .5e−6
  时 h≈.0161，D≈−6.99e−11。按 1:4:16 取正侧 .5、2、8，另取 +5 与首批对照；
  负侧 −.5、−2、−8 及阈值检查是否存在远场更低的极小，单位同上。

### 预先固定的检验

1. 先做 J=0、Δ=0 两组可解校准，再做[全域计算](../../../code/src/ft_tc_transfer_slice.py)。
   取 96+48 和 192+96 段线性与对数网格并集。等能曲线搜 [.003,8g_local²/ω] 并入解析零场极限。
   每个 g 在 [0,4g²/ω] 比较所有检出极小与端点。小于 .003 的微极小单列。
2. 继承[首轮判据](../2026-12-18-ft-tc-transfer-slice/README.md#计算前约定)，同法作差。
   主、短窗独立重搜，M 至 18 的长窗与相邻两窗 NLCE 加速值定点交叉。信号需各法同号，
   且超过经验诊断至少 10 倍。等能行不判 D 的正负，检查交叉两侧与耦合深度，避免混淆单位。
3. [45 位十进制复核](../../../code/src/ft_tc_transfer_precision.py)选 .255 中心和两个近邻分支，
   .260 阈值处最低的非零微极小（若无则 h=.00075）、h=.003 以及最近正侧点。
   三个窗口用 M=5…11、6…12、5…12。该项检查算术及外推敏感性，不独立证明全局性。
4. 保存主、短窗结果、原始转移值与簇序列。超时、求解失败、校准不通过即停止。
   若与判据不符则如实标记未分辨。有限网格不能排除任意窄的极小。

## 结果

主扫描和十进制复核均用提交 `d4ae3c4`，Python 3.12.13、NumPy 2.5.3。
[状态、配置和源码哈希](run/status.json)记录主扫描耗时 203.22 秒，预设高精度复核另用 46.95 秒。
[20 项可解校准](run/calibration.json)全部通过，h≤.5 的校准点绝对误差不超过 2.6e−14，
最远 h=1.92 的最大误差约 6.61e−9。两温度分别有 524、484 个场值包含完整主窗。
已用[报告程序](../../../code/src/ft_tc_transfer_report.py)从保存的原始值核对网格、候选点、
NLCE 作差和版本，见[审计](audit.json)。校准点误差不能转作目标参数的严格界。

![主截面加密后的小场自由能差](landscapes.png)

图中各曲线以各自温度的临界耦合估计为中心，线段连接已算主窗场值，非零圆点标出极小。
只显示小场，完整的固定 g 搜索从零延伸至 h≈.956 和 .955，等能搜索上界分别约 1.912 和 1.910。
[15 个耦合的分支表](branches.csv)中，非零位移一列也包含高于正常态的亚稳解。

| T | g 相对中心的偏移 | 非零分支位移 | D | 经验诊断 | 信号/诊断 |
|---|---:|---:|---:|---:|---:|
| .255 | −5e−7 | .052232 | +5.7748e−9 | 4.44e−11 | 130.1 |
| .255 | 0 | .053968 | 约 0 | 4.74e−11 | 等能，不判符号 |
| .255 | +5e−7 | .055381 | −6.1193e−9 | 4.98e−11 | 122.9 |
| .260 | +5e−7 | .008268 | −6.9859e−11 | 1.28e−12 | 54.6 |
| .260 | +2e−6 | .016151 | −1.0885e−9 | 4.91e−12 | 221.8 |
| .260 | +5e−6 | .024732 | −6.4916e−9 | 1.14e−11 | 571.9 |
| .260 | +8e−6 | .030412 | −1.5955e−8 | 1.71e−11 | 935.5 |

### 一级侧

[T=.255 原始扫描](run/T0.255000.json)的局部阈值约 .488913915，有限场等能最低点在
h≈.10554，临界耦合约 .48890954。三个搜索的中心位移极差 4.09e−6，等能耦合极差约
7.58e−12。耦合深度 4.3703e−6 对照 NLCE 换窗等诊断 3.98e−9，约 1099 倍。
[十进制复核](precision.json)在中心的 D 约 +5.49e−16，在左右各 5e−7 的分支分别为
+5.775e−9 和 −6.119e−9。中心处两个极小在分辨率内等能，跨过中心后非零态成为更低解。

与[首批 .250 的数据](../2026-12-18-ft-tc-transfer-slice/run/T0.250000.json)比较，
取 $t=T^*-T$，[局部候选](../../../manuscript/theory/model.md)给出 $T^*=0.257263616274686$。
若 $a_4$ 在此有简单零点且 $a_6>0$，六阶近似预期跳跃平方与 t 同阶，耦合深度与 t² 同阶。
下表取 `scans.fine.fixed_g` 中偏移为零的非零分支，以及 `g_local−center`，未用理论值替换。

| T | 位移跳跃 | 耦合深度 | 跳跃平方 / t | 深度 / t² |
|---|---:|---:|---:|---:|
| .250 | .095890 | 4.4130e−5 | 1.266 | .836 |
| .255 | .053968 | 4.3703e−6 | 1.287 | .853 |

两项分别缩至原来的 56.3% 和 9.90%。归一化后的量变化约 2%，与预期趋势相容。
这是计算后的两点对照，不能独立拟合幂次、确定汇合点或证明没有其他相界。

### 连续侧

[T=.260 原始扫描](run/T0.260000.json)在三组搜索中都以解析端点 `g_local≈.48868220`
为最低阈值。h≥.003 的最低等能耦合高出约 8.13e−9 或更多。正侧偏移按 8、2、.5
（单位 1e−6）递减时，位移也逐步减小。最近正侧点的三组位移极差为 3.82e−5，
十进制 D 约 −6.9862e−11，稳定低于零。以上支持连续起始，不报告独立指数拟合。

在阈值处，h≈.00087581 的细网格微极小由双精度 D≈−4.01e−15 变为十进制
+5.98e−16。h=.003 处高精度 D≈+8.24e−14。初次扫描还在负侧两个场值检出
微小负数，故事后按同一算法[追加核验](below-threshold.json)。偏移 −5e−7、−2e−6
对应的可疑点在三窗中均转为正，约 +8.17e−16、+8.93e−16。它们都低于预设
1e−12 底噪，不据此认定额外的相。三组负侧与阈值处均未找到可分辨的更低分支。

**误差边界。** 表中主导诊断均为两个 NLCE 加速窗口的漂移。例：.255 低侧近邻处，
未加速的第 12 阶同方法差与转移主窗相差 −6.29e−8，会把该场的能差符号判反。
加速后偏差约 +9.03e−12。同处长切片窗相对主窗差约 −2.45e−14。NLCE 零场末窗
相对精确值在两温度分别偏移 −1.99e−10、−2.09e−10。本次仅以加速 NLCE 定点交叉，
不主张原始簇阶已经收敛。高精度和长窗没有重新扫描全域，比值不代表统计显著性。

## 复现

在仓库根目录使用包含上述版本代码的提交，输出路径应为新的目录。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'results/runs/NEW-transfer-near/run'
& $py code/src/ft_tc_transfer_slice.py --config code/configs/ft-tc-transfer-near.json --output $out
& $py code/src/ft_tc_transfer_precision.py --run $out
& $py code/src/ft_tc_transfer_report.py --run $out
```

低侧附加核查在同一解释器执行以下调用。使用复现时的 run 目录，保留既有输出。

```python
import json,sys
from pathlib import Path
from decimal import localcontext
sys.path.insert(0,'code/src')
from ft_tc_transfer_precision import check,sha256,write_json
run=Path('results/runs/NEW-transfer-near/run')
data=run/'T0.260000.json'
case=json.loads(data.read_text())
status=json.loads((run/'status.json').read_text())
cfg=status['config']
assert status['sha256'][data.name]==sha256(data)
points=[(name,p['h'],s['offset']) for name,scan in case['scans'].items()
        for s in scan['fixed_g'] if s['offset']<0 for p in s['candidates']
        if 0<p['h']<cfg['h_floor'] and p['value']<0]
with localcontext() as ctx:
    ctx.prec=45
    result=check(case,cfg,points)
dest=run.parent/'below-threshold.json'
assert not dest.exists()
write_json(dest,dict(version=status['provenance']['code_version'],seed=None,
    precision=45,input_sha256=sha256(data),check=result))
```
