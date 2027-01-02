# 低纵场热增量候选周围的无限链全局比较

[模型、推导与证据范围](../../../../manuscript/theory/finite-t-threshold-exclude.md)见理论记录。运行基线为 `974e06f63d066d1d65d8e63ac7b6775f9d427819`。新增计算程序不在基线内，逐项来源以各 JSON 的 `hashes` 和压缩文件的 `payload` 为准。使用项目 Python、单线程，初始向量固定，未抽取随机数。所有命令均在项目根目录执行。

## 运行依赖

| 记录 | 保存内容 |
|---|---|
| [ground.json](ground.json)、[rays.jsonl.gz](rays.jsonl.gz) | 在[原有支持区间](../../2027-01-02-ft-tc-descent/again/reference.json)上细化零温正场下限，保存正整数向量 |
| [powers9.json](powers9.json)、[powers10.json](powers10.json) 和同名的 `.json.gz` | 额外两条周期迹的定点幂，压缩内容按场次数、总次数排列 |
| [bands.json](bands.json) | 合并[原有八站幂](../../2027-01-02-ft-tc-descent/again/moments.json)与新增幂，在三个纵场带连续比较压强和对横场的导数 |
| [sides.json](sides.json) | 分别使用低于和高于中心纵场的单调性，接续各带末端 |
| [node0.json](node0.json) 至 [node8.json](node8.json)，附各自的 `.jsonl.gz` | 纵场节点的定点幂，每行一个环长，余下两维与 powers 相同 |
| [floor.json](floor.json) | 较宽纵场带的分段仿射零温下界 |
| [rect.json](rect.json) | 正温光学比较，矩形存逆温端点，反射的中心按实际温度取均值 |
| [heat.json](heat.json) | 零温至光学分界的绝对潜热上界 |
| [witness.json](witness.json) | 一个温度处覆盖全部最优解的有号潜热下界 |
| [sharp.json](sharp.json) | 继续延长潜热排除带并收紧光子跳幅上界。若 `trials` 为空，该矩形继承 rect 中同端点的试探场检验 |
| [reading.json](reading.json) | 在共同温度处双向约束横场、耦合、光子跳幅、潜热及相对零温的减量 |

幂的整数分母和误差见生成脚本。横场变量为 $x=h^2$。凡是 `roots` 中的整数都须除以 $10^7$。压强多项式及导数测试的正余量可能已经乘过指数因子，不能直接解释为相变信号。所有程序采用排他写入，复算时使用新目录。

## 已有记录的核验

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$run = 'results/runs/2027-01-02-ft-tc-threshold/exclude'
& $py code/src/ft_tc_threshold_exclude_ground.py --folder $run --replay
& $py -m unittest discover -s code/tests -p test_ft_tc_threshold_exclude.py -v
```

专项测试用未分块的直积基矩阵核算九、十站热迹及导数，以旧的整幂核算打包误差，检查源文件、重要不等式及温区拼接。它只抽查若干直接矩阵值。宽带零温正向量没有逐个存储，完整复算需重新运行 floor 程序。

## 从头生成

保留上一节的解释器和单线程设置。脚本依赖原有 `results/runs/2027-01-02-ft-tc-descent/again`，请在同一仓库内生成新目录。

```powershell
$run = 'results/runs/threshold-replay-' + (Get-Date -Format 'yyyyMMdd-HHmmss')
& $py code/src/ft_tc_threshold_exclude_ground.py --folder $run
& $py code/src/ft_tc_threshold_exclude_ground.py --folder $run --replay
& $py code/src/ft_tc_threshold_exclude_powers.py --folder $run
& $py code/src/ft_tc_threshold_exclude_bands.py --output "$run/bands.json"
& $py code/src/ft_tc_threshold_exclude_sides.py --output "$run/sides.json"
& $py code/src/ft_tc_threshold_exclude_grid.py --folder $run
& $py code/src/ft_tc_threshold_exclude_floor.py --output "$run/floor.json"
& $py code/src/ft_tc_threshold_exclude_rect.py --output "$run/rect.json"
& $py code/src/ft_tc_threshold_exclude_heat.py --output "$run/heat.json"
& $py code/src/ft_tc_threshold_exclude_witness.py --output "$run/witness.json"
& $py code/src/ft_tc_threshold_exclude_sharp.py --output "$run/sharp.json"
& $py code/src/ft_tc_threshold_exclude_reading.py --output "$run/reading.json"
```

不同的压缩时间、库版本和提议向量可改变文件哈希。应同时核实生成脚本哈希、定点检查、连续覆盖及验收阈值。
