# Δ = 0.390 的有限量子腔热增量判别

问题、假设、推导、尺寸及制备次数见[有限尺寸与读出](../../../../manuscript/theory/finite-t-return-size.md)。本目录的计算均为确定性计算，无随机种子。基线为 `cd7bb03e3a5429990a30c8537a9323227088808a`，脚本和直接输入的实际 SHA-256 保存在每个 JSON 的 `hashes`，版本字段见 `python`、`numpy`、`scipy`。本机 Python 3.12.13，涉及线性代数的两个任务为单进程、单线程。

| 记录 | 脚本 | 输入与检查 |
|---|---|---|
| [quantum.json](quantum.json) | [主计算](../../../../code/src/ft_tc_return_size.py) | [零温基准](../../2027-01-02-ft-tc-excess/zero/zero.json)、[一至八阶热迹](../../2027-01-02-ft-tc-crossing/moments/traces/)。全量子正交分量投票和两侧中位数界。`main` 每层 32 段，`comparison` 16 段抽查 |
| [guard.json](guard.json) | [额外弃权区](../../../../code/src/ft_tc_return_size_guard.py) | 核对 `quantum.json` 参数后从热迹重算。`pad` 是幅度半宽，`budget.count` 包含弃权的制备次数 |
| [modes.json](modes.json) | [独立环谱和高斯积分](../../../../code/src/ft_tc_return_size_modes.py) | 取 `quantum.json` 的零温基准中点，正温自由能与响应独立计算，并核对跳幅。`L`、`aux` 是辅助环长，`N` 才是模型中的实际尺寸 |
| [bias.json](bias.json) | [偏差与两尺寸外推](../../../../code/src/ft_tc_return_size_bias.py) | 读 `modes.json`，重算最大辅助环和首阶偏差系数。`doubled` 中的预算与外推仅在近似模型内成立 |

`budget` 为空表示相应检验没有给出次数，不能据此判定不可分辨。前两项在固定温度、指定增益和耦合精度下给出充分条件，后两项的收敛与符号均为数值诊断。

从仓库根目录运行以下 PowerShell 命令。复算写入临时目录，第二、三项直接读取本目录内已有的 `quantum.json`，第四项直接读取本目录内已有的 `modes.json`。即使另选输出位置也不改变这些输入。

```powershell
$python = 'D:\codex\quantum-optics-env\python.exe'
$out = Join-Path 'tmp' ('return-size-' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $out -Force | Out-Null
& $python code/src/ft_tc_return_size.py --output "$out/quantum.json"
& $python code/src/ft_tc_return_size_guard.py --output "$out/guard.json"
& $python code/src/ft_tc_return_size_modes.py --output "$out/modes.json"
& $python code/src/ft_tc_return_size_bias.py --output "$out/bias.json"
& $python -m unittest discover -s code/tests -p test_ft_tc_return_size.py
```

[单测](../../../../code/tests/test_ft_tc_return_size.py)核对来源、区间概率、投票与样本预算、门限和中位数、辅助谱再现及偏差方向。跨提交比对复算文件时须将基线版本字段与数值本身分开，浮点结果还可能受数学库与平台影响。
