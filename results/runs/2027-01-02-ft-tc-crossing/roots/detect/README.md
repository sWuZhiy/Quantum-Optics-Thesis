# 重入温窗的有限环读出

[上层全温证书](../README.md)　[物理问题与单次光场夹逼](../../../../../manuscript/theory/finite-t-crossing-roots-detect.md)　[重复观测与额外噪声](../../../../../manuscript/theory/finite-t-crossing-roots-band.md)　[联合测量定义](../../../../../manuscript/theory/finite-t-crossing-roots-joint.md)　[能量样本的最终夹逼](../../../../../manuscript/theory/finite-t-crossing-roots-mixture.md)

![两个有限环协议的尺寸与重复数](resources.png)

两图各比较一种预先定义的成功目标，温度点不同。左侧为四个预设制备的低、高、中、低分类。右侧为两处能量与光场跳幅同时达到给定精度，能量测量之外每个温度都另需一个独立光场样本。点与右侧水平线表示从该尺寸起给出一个可用的判决方案。阴影表示已排除的样本数，其他空白处没有判断。右图涉及的完整总能量差测量要求远高于定性识别。两表均假定再制备独立。

## 温宽趋零时的读出尺度

[两种温窗闭合的环长与判决证明](../../../../../manuscript/theory/finite-t-crossing-roots-resources.md)另讨论当纵场分别趋于两条带的终止值时，最小整数环长随温宽缩小的增长。该节有不同的协议和参数，只给出渐近首项。下面三个文件单独复算，未并入固定纵场的十份重算结果。

| 文件 | 程序 | 内容 |
| --- | --- | --- |
| [fold-limits.json](fold-limits.json) | [极限积分与双高斯法](../../../../../code/src/ft_tc_crossing_roots_resources.py) | 两种闭合的光场门限与直接能量差的联合判决。 |
| [optical-limits.json](optical-limits.json) | [逐频率井权法](../../../../../code/src/ft_tc_crossing_roots_resources_kubo.py) | 一级折返处的实际量子权重与门限常数改进。 |
| [band-limits.json](band-limits.json) | [最优位置判决夹逼](../../../../../code/src/ft_tc_crossing_roots_resources_band.py) | 一级窗三温分类相对单门限的可达改善。 |

在项目根运行，依次复用已核验的上游输入和第一份极限系数表。三者均为确定性整数区间算法，输入、参数与程序哈希见表内记录。

```powershell
$py='D:\codex\quantum-optics-env\python.exe'
& $py -c "import sys; sys.path.insert(0,'code/src'); import ft_tc_crossing_roots_resources as a, ft_tc_crossing_roots_resources_kubo as b, ft_tc_crossing_roots_resources_band as c; out=a.HERE/'detect'; print([(n,f.run()==a.verified(out/n)) for n,f in (('fold-limits.json',a),('optical-limits.json',b),('band-limits.json',c))])"
```

## 固定纵场的记录与顺序

所有程序路径以项目根目录为基准，以下程序名省略 `code/src/ft_tc_crossing_roots_` 前缀。

| 文件 | 程序 | 所作检查 |
| --- | --- | --- |
| [one.json](one.json) | `detect.py` | 四温共同位置判决器的重叠排除与高斯逃逸界。 |
| [count.json](count.json) | `detect_count.py` | 在每个所列尺寸用两道上尾门限识别振幅。 |
| [reverse.json](reverse.json) | `detect_reverse.py` | 入口两温的超越率排序、反向尺寸段与持续恢复。 |
| [refine.json](refine.json) | `detect_refine.py` | 加响应界的单次尺寸夹逼、定尺寸重复观测及校温排序。 |
| [band.json](band.json) | `detect_band.py` | 同一组光场门限下，覆盖连续整数尺寸的区间计数。 |
| [joint.json](joint.json) | `detect_joint.py` | 两处平均量和联合读出的第一套温度与二次压力证书。 |
| [cubic.json](cubic.json) | `detect_cubic.py` | 三次势阱改善与第二套温度，定义后续能量测试。 |
| [concentration.json](concentration.json) | `detect_concentration.py` | 实温投影矩的独立反集中下界。 |
| [fourier.json](fourier.json) | `detect_fourier.py` | 4096 个开段检验，能量谱衰减、样本总规模与重复数。 |
| [mixture.json](mixture.json) | `detect_mixture.py` | 保留低频相位的单次联合读出最终夹逼。 |
| [thresholds.png](thresholds.png) | `detect_plot.py` | 来自 `reverse` 和 `refine` 的概率区间，图像校验见 [thresholds.json](thresholds.json)。 |
| [resources.png](resources.png) | `detect_resources.py` | 来自 `band`、`refine`、`fourier` 和 `mixture` 的尺寸比较，见 [resources.json](resources.json)。 |

所有数值均为单模量子环，平衡正则系综，$J=-0.2,\Delta=0.04,g=0.425193,\hbar=k_B=\omega=1$。割线与傅里叶界另用受控的辅助频率、温度或耦合。代码基线是 `a45f41dfe9b1105a43522dcf8dd4f56da04bcb69`。同轮新增程序以记录内的来源 SHA-256 为准。没有随机抽样，`seed` 为空。区间用下、上端点十进制字符串，计算时采用 $10^{60}$ 的整数尺度向外舍入。最终图中概率为百分数，绘图不参与判定。

## 方法索引

1. [恒场连续压力](../../../../../manuscript/theory/finite-t-crossing-roots-static.md)用上层开段矩和 [闭环整数迹](../../moments/traces/)给出有限环质量。静态结果还要经过[分频相似变换](../../../../../manuscript/theory/finite-t-crossing-roots-gauge.md)、[经典双链与孤立对比较](../../../../../manuscript/theory/finite-t-crossing-roots-response.md)、[非零频谱矩](../../../../../manuscript/theory/finite-t-crossing-scaling-response.md)才能用于实际光场。
2. [实温投影矩](../../../../../manuscript/theory/finite-t-crossing-roots-concentration.md)从投影后的 Gibbs 子测度出发。另一条[实轴压力与特征函数](../../../../../manuscript/theory/finite-t-crossing-roots-fourier.md)路线从闭合翻转路径上的静态自旋段出发，并在低频使用[有误差界的高斯混合](../../../../../manuscript/theory/finite-t-crossing-roots-mixture.md)。二者在概率论证上独立，部分基础压力输入相同。

## 在项目根目录核验

```powershell
$py='D:\codex\quantum-optics-env\python.exe'
& $py code/src/ft_tc_crossing_roots_detect_audit.py
& $py -m unittest discover -s code/tests -p 'test_ft_tc_crossing_roots*.py' -v
& $py code/src/ft_tc_crossing_roots_detect_audit.py --replay
```

首项只重查依赖哈希、边界拼接、直接判别条件和两张图像的哈希。最后一项在内存中从静态节点与已验上游档案重算十份结果，逐份比较数值和来源，忽略基线及解释器版本标签。可选 `--only band mixture` 等只重算部分。需要从热矩重新生成静态节点时先按[上层入口](../README.md)复算。

若需另存某个结果，在上表指定的程序后传 `--output tmp/任意未用文件名.json`，各程序拒绝覆盖已有输出，部分程序会从本目录读取已验上游结果。图像可在未用目录中重新生成。

```powershell
$folder = New-Item -ItemType Directory -Path ('tmp/thermal-figures-' + [guid]::NewGuid().ToString('N'))
& $py code/src/ft_tc_crossing_roots_detect_plot.py --directory $folder.FullName
& $py code/src/ft_tc_crossing_roots_detect_resources.py --directory $folder.FullName
```

绘图在不同字体环境下可能有像素差异。验证物理结果以数值区间为准。测试中的小环光子数截断、密集矩阵和 Gauss–Legendre、Gauss–Hermite 数值积分只作独立校验，不承担完整系统的误差证明。
