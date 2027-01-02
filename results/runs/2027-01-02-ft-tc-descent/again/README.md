# 低纵场候选附近的正温竞争态复核

[推导及适用范围](../../../../manuscript/theory/finite-t-descent-again.md)给出模型、判据、误差预算和结果解释。复算使用项目根目录为工作目录。本轮基线为 `d936428c0795e8f384e37cf65675fd0e4776bb53`。新增文件尚未包含在此基线，请核对每个 JSON 中的 `hashes`。未抽样随机数，稀疏谱提议使用确定初向量。

## 记录关系

| 文件 | 复算内容 |
|---|---|
| [zero.json](zero.json) | 9 至 11 站环的整数惯性、试探向量、零场一侧排根 |
| [reference.json](reference.json) 和 [positive.jsonl.gz](positive.jsonl.gz) | 16 至 18 站正向量与有理数比较，附 9 站上侧排根 |
| [moments.json](moments.json) 和 [powers.jsonl.gz](powers.jsonl.gz) | 中心纵场的 1 至 8 站幂迹。每行一个环长，按横场平方幂次和总阶排列 |
| [cover.json](cover.json) | 高温解析余量与连续逆温片的压强比较 |
| [tail.json](tail.json) | 两个纵场范围的翻转次数加权检验，继承上一步覆盖 |
| [heat.json](heat.json) | 固定横场的温度割线与潜热参照值 |
| [spacing.json](spacing.json) | 细化冷端和参照温度两侧的界 |
| [loss.json](loss.json) | 潜热峰温区统一的光子密度跳幅上界 |
| [open.json](open.json) | 开链热压修正与选定局部根的浮点诊断，不参与上述区间验收 |

区间值存为十进制字符串或有理数字符串。上下界和取整轨道向量是验算输入。`roots` 里的整数除以 $10^7$ 后是检验多项式的零点。`margin` 和 `reserves` 可能包含乘过的正指数或多项式归一化因子，不能直接当作物理信号大小。

## 原地验算已保存的正向量和测试

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$run = 'results/runs/2027-01-02-ft-tc-descent/again'
& $py code/src/ft_tc_descent_again_reference.py --folder $run --replay
& $py -m unittest discover -s code/tests -p test_ft_tc_descent_again.py -v
```

测试包含独立的直积基迹和导数、轨道残差、逆温衔接、开链反射扇区、潜热计算及间隔重算。它只抽查部分逆温片的直接矩阵，不代替重建全部数据。

## 在新目录从头生成

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$run = 'results/runs/again-replay-' + (Get-Date -Format 'yyyyMMdd-HHmmss')
& $py code/src/ft_tc_descent_again_zero.py --output "$run/zero.json"
& $py code/src/ft_tc_descent_again_reference.py --folder $run
& $py code/src/ft_tc_descent_again_reference.py --folder $run --replay
& $py code/src/ft_tc_descent_again_moments.py --output $run
& $py code/src/ft_tc_descent_again_cover.py --output "$run/cover.json"
& $py code/src/ft_tc_descent_again_tail.py --output "$run/tail.json"
& $py code/src/ft_tc_descent_again_heat.py --output "$run/heat.json"
& $py code/src/ft_tc_descent_again_spacing.py --output "$run/spacing.json"
& $py code/src/ft_tc_descent_again_loss.py --output "$run/loss.json"
& $py code/src/ft_tc_descent_again_open.py --output "$run/open.json"
```

生成器对同名文件使用排他写入。不同压缩时间、目录名及浮点库可能改变文件摘要和提议向量。比较验收不等式、参数区间、源代码哈希和原始向量的整数重放结果。
