# 低纵场交点的标度与两温读出

模型、证明及适用区间见[无限链](../../../../manuscript/theory/finite-t-crossing-scaling.md)和[完整有限量子环](../../../../manuscript/theory/finite-t-crossing-scaling-quantum.md)。输入沿用上次的[双方程根盒](../../2027-01-01-ft-tc-scaleup/field/fold.json)。这里各表均由单核确定性代码生成，无随机种子。每份 JSON 的 base 保存计算时的 Git 基线，hashes 保存实际代码和直接输入的 SHA-256。

| 文件 | 内容与读法 |
|---|---|
| [rings.json](rings.json) | 两条周期环的有限迹。先按横场平方次数、再按 pairs 所列的逆温及纵场偏移幂次索引 |
| [chart.json](chart.json) | 消去次根得到的无限链响应 Taylor 表及复域参数。首项是 $-a_2$，次项是 $-a_4$ |
| [region.json](region.json) | 对整盒的全场判别，另列交点导数和调参系数。完整局部相序分类限于 delta_inner |
| [sections.json](sections.json) | ratios 比较 $Q/P^2$ 及下一阶，sides 比较耦合窗深，pairs 为固定同一耦合扫温所得两根。observed 与 limit 采用同一缩放 |
| [tuned.json](tuned.json) | 四种纵场多项式和非零距离的直接校验。有向潜热以超辐射支减正常支为正方向。size_per_c 是渐近量 |
| [quantum.json](quantum.json) | 二次补偿入口。有理纵场、耦合、两个温点。below、above 各自给出适用于两个 N 端点及中间所有整数的区间 |
| [signed.json](signed.json) | 加热出口与三次量级的复核。implicit 为真时耦合由共存方程精确指定。Y_oriented 在出口反转读数顺序，U 始终以热端减冷端 |
| [sufficient.json](sufficient.json) | 对所有大于等于 N0 的整数给出充分条件。至 join 的部分沿用上述两表，余下由本表的分部积分控制 |
| [necessary.json](necessary.json) | [最小尺寸的双侧界](../../../../manuscript/theory/finite-t-crossing-scaling-necessary.md)。first_possible 以下的每个正整数至少一项未达标，all_from 及以上都达标 |

区间均按十进制字符串保留向外舍入的两个端点。单独的整数 N 可超过通常的浮点精确表示范围，读取时要保留任意精度整数。两温表不保证随尺寸单调，也没有把有限环配分函数的解析界当成在这些巨大尺寸上逐态对角化的结果。

## 复算

在仓库根目录按下列顺序执行。各脚本从仓库内已记账的直接输入读数，结果另写入临时目录。逐份比较除 Git 基线以外的全部字段，可同时核对每个父级输入。最后一条运行交叉检查，包含独立的有限环对角化。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$d = Join-Path 'tmp' ('scaling-' + [guid]::NewGuid().ToString('N'))
$steps = @('rings','chart','region','sections','tuned','quantum','signed','sufficient','necessary')
foreach ($part in $steps) {
    & $py -B "code/src/ft_tc_crossing_scaling_$part.py" --output "$d/$part.json"
    if ($LASTEXITCODE -ne 0) { throw $part }
}
@'
import json, pathlib, sys
base = pathlib.Path('results/runs/2027-01-02-ft-tc-crossing/scaling')
for name in sys.argv[2:]:
    p = name + '.json'
    got, expected = [json.loads((root / p).read_bytes())
                     for root in (pathlib.Path(sys.argv[1]), base)]
    got.pop('base')
    expected.pop('base')
    if got != expected:
        raise ArithmeticError(p)
    print(p, 'ok')
'@ | & $py -B - $d @steps
& $py -B -m unittest discover -s code/tests -p 'test_ft_tc_crossing_scaling.py'
```
