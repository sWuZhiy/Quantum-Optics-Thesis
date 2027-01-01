# 单时刻腔正交分量的量子界与读出成本

模型和入口见[有限环四阶累积量](../../../../manuscript/theory/finite-t-crossing-scaling-measure.md)。这里固定 $q=(a+a^\dagger)/\sqrt2$，`U` 代表 Binder 累积量。[两温热量表](../scaling/README.md)中的同一字母代表单位格能量，读表时需分开。所有程序单核、确定性运行，`seed` 为空，`base` 记录运行时的 Git 基线，`hashes` 给出实际代码和直接输入的 SHA-256。数值区间以十进制字符串对存储，读取时保留端点精度。

| 文件 | 生成脚本后缀 | 读取说明 |
|---|---|---|
| [crossing.json](crossing.json) | measure | 精确交点参数，两温整数环量子界。`t` 为降温的无量纲偏移 |
| [rounded.json](rounded.json) | measure | 固定有限小数参数的两温整数环。两组均以 `rows[].cold.proof.U` 和 `rows[].hot.proof.U` 读取符号 |
| [blind.json](blind.json) | blind | [三谐波检验](../../../../manuscript/theory/finite-t-crossing-scaling-blind.md)。每行 `shots` 用于单个预选频率，假定精确余弦均值 |
| [turnback.json](turnback.json) | turnback | 延伸有理参数环长，`cold_summary` 汇集五个尺寸的 $U$、去高斯表观权重和表观跳幅 |
| [saturation.json](saturation.json) | clip | [单侧判别](../../../../manuscript/theory/finite-t-crossing-scaling-clip.md)。`plans` 各行独立指定 $q^2$ 等宽整数编码和阈值 |
| [joint.json](joint.json) | joint | 同一张 $q^2$ 编码直方图同时判定负号和排除理想离散振幅。`target` 为待超过的峰度 |
| [asymptotic.json](asymptotic.json) | asymptotic | [大尺寸首项](../../../../manuscript/theory/finite-t-crossing-scaling-asymptotic.md)，需[连续温度单谷输入](../single/thermal.json)。`physical_NU` 与 `static_NU` 对应不同读出 |
| [information.json](information.json) | information | [盲判所需样本数的必要与充分首项](../../../../manuscript/theory/finite-t-crossing-scaling-information.md)。`width_0` 为精确读出 |
| [resolution.json](resolution.json) | resolution | [已知高斯的绝对振幅分箱](../../../../manuscript/theory/finite-t-crossing-scaling-resolution.md)。改用 $\lvert q\rvert$ 等宽编码，`levels` 不含最后一个饱和码 |

`shots` 给出预选方案的有限样本充分数。`shots_per_N2` 是另一类大尺寸极限系数，不能替代有限保证。这里的读数保证假定独立同分布，均由真实量子测度的解析包围推出，没有生成实验样本。

## 复核

在项目根目录运行。默认各表保留不动，若需要全量复算，下列命令每次把结果写到一个新的临时目录中。程序始终读取仓库内已登记的直接输入。可逐份比较除 `base` 外的全部字段。

~~~powershell
$python = 'D:\codex\quantum-optics-env\python.exe'
$destination = New-Item -ItemType Directory -Path ('tmp/quad-' + [guid]::NewGuid().ToString('N'))
foreach ($row in @('crossing','rounded')) {
    & $python -B code/src/ft_tc_crossing_scaling_measure.py --task $row --output (Join-Path $destination.FullName "$row.json")
    if ($LASTEXITCODE -ne 0) { throw "Failed $row" }
}
foreach ($suffix in @('blind','turnback','clip','joint','asymptotic','information','resolution')) {
    $name = if ($suffix -eq 'clip') { 'saturation' } else { $suffix }
    & $python -B "code/src/ft_tc_crossing_scaling_$suffix.py" --output (Join-Path $destination.FullName "$name.json")
    if ($LASTEXITCODE -ne 0) { throw "Failed $suffix" }
}
& $python -B -m unittest discover -s code/tests -p 'test_ft_tc_crossing_scaling*.py'
~~~

## 正常相内的变号温度

[推导与符号](../../../../manuscript/theory/finite-t-crossing-window.md)用[snapshots](snapshots/)的 `station.proof.U` 和[window.json](window.json)的 `rows` 对比同温度下的有限环与大尺寸展开。[refine.json](refine.json) 单独复核变号两端与中间温度。`window.json` 的 `cold` 每行均为起点、终点和四阶投影下界。`warm` 另存静态与等时投影的导数界。以下命令沿用上方变量。

~~~powershell
$spots = Join-Path $destination.FullName 'snapshots'
& $python code/src/ft_tc_crossing_snapshots.py --output $spots
& $python code/src/ft_tc_crossing_window_refine.py --output (Join-Path $destination.FullName 'refine.json')
& $python code/src/ft_tc_crossing_window.py --input $spots --output (Join-Path $destination.FullName 'window.json')
~~~
