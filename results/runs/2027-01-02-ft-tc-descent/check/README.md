# 连续虚时间的非高斯误差与两尺寸外推

[推导和证据边界](../../../../manuscript/theory/finite-t-descent-check.md) · [单元测试](../../../../code/tests/test_ft_tc_descent_check.py)

复算使用项目 Python 3.12，单进程单线程。基线为 `d936428c0795e8f384e37cf65675fd0e4776bb53` 加各文件 `hashes` 中列出的计算模块和输入，均为 SHA-256。每个 JSON 还记有 Python 版本和所用数值库版本。除下表前两项用独立扰乱 Sobol 点外都为确定性计算。前两项沿用通用来源字段 `seed=null`，实际随机种子是 `seed_start` 或各行的 `seed0` 加从 0 开始的重复编号。

## 数据顺序

| 数据 | 程序 | 计算与审计 |
|---|---|---|
| [point.json](point.json) | [全阶传播](../../../../code/src/ft_tc_descent_check.py) | 定质心，辅助自旋环长 4、6、8，时间片数 16 至 128。8 组，每组分别用 512、256、64 条基本路径，种子从 17430001 起。正负路径共享同一点。比较半样本和全样本、直接乘积和扣除二次项的精确递推 |
| [mix.json](mix.json) | [质心积分](../../../../code/src/ft_tc_descent_check_mix.py) | 39 组设置。4 或 6 站、32 至 256 片，质心取 8、12 或 24 个静态分位点，逆分布网格 8192 和 16384。8 组，每组 32 或 64 条基本路径，种子从 4280701 起。不同质心和设置复用随机点，不能当作独立重复 |
| [modes.json](modes.json) | [三阶频率和](../../../../code/src/ft_tc_descent_check_modes.py) | 8 站连续时间，196 个场节点，正频率取到 24 后加解析尾。每个温点另取两场，频率至 40，与 32、64、128 片外推交叉核验 |
| [space.json](space.json) | [空间热迹](../../../../code/src/ft_tc_descent_check_space.py) | 2、4、5、6 站控制次谱，8 站近尾，10 站独立核对静态压强。记录插值节点数、椭圆、迹比、复半径与尾部价格差 |
| [gauss.json](gauss.json) | [二次项比较](../../../../code/src/ft_tc_descent_check_gauss.py) | 连续时间，正频率 128 个，场节点 196 个，32 次几何级数。记录场插值、级数、频率尾及拟合差 |
| [bound.json](bound.json) | [概率比较](../../../../code/src/ft_tc_descent_check_bound.py) | 前三项连续时间结果合并，非零模均方截断 18，质心横场截断 .32，静态尾自 .31 起。对照[前轮](../bias/README.md)的预算，尚未计入制备耦合漂移和场求积 |
| [event.json](event.json) | [初步筛选](../../../../code/src/ft_tc_descent_check_event.py) | 1144 组两尺寸与门限，保留各最大尺寸下的试算最优项。场积分取 8192 段、每段 8 点。此层以点值零温基准及相对剖面耦合的绝对漂移上限 1e-11 筛选，不能作最终校准结果 |
| [anchor.json](anchor.json) | [共存定位](../../../../code/src/ft_tc_descent_check_anchor.py) | 用 8 阶 Fredholm 有向压强检查全部六个温点。读取 [Δ=.38](../size/low.json) 与 [Δ=.39](../size/windows.json) 的零温区间 |
| [calibrated.json](calibrated.json) | [校准后的判号](../../../../code/src/ft_tc_descent_check_calibrated.py) | 采用完整零温基准区间和相对真实共存耦合的绝对漂移上限 1e-10。三个增益上限为 0、.0005、.001。每行 `cost` 按该顺序列两温合计制备次数，`null` 表示包络未通过判号 |
| [audit.json](audit.json) | [端点复查](../../../../code/src/ft_tc_descent_check_audit.py) | 检查复积分圆盘向区间外延伸的实轴下界，向外移动中位数端点 1e-13 后复验票数不等式，与另一场求积交叉检查 |
| [offset.json](offset.json) | [同尺寸非高斯比较](../../../../code/src/ft_tc_descent_check_offset.py) | 固定参考耦合、理想增益、同一零温点值。逐尺寸比较完整量子测度与有限物理环二次响应测度，再传递到外推读数。后者只保留质心横场绝对值至 .32 |

`passed` 表示程序列出的自检通过。矩阵积的样本差、双精度输入和筛选记录都没有给出严格的实验保证。最初的点值筛选只供复核处理流程。判读的主要结果见 `calibrated.json`，不同目的的固定耦合偏差检查见 `offset.json`。

## 命令

在项目根目录，将每个输出重放到新目录。各层默认读取仓库已有上游数据。要串联以新输出为输入，在独立副本中将 `$out` 指向相同相对位置的空 `check` 目录并保留其余运行记录。程序不覆盖已有文件。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/descent-replay/check'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
& $py -B code/src/ft_tc_descent_check.py --output "$out/point.json"
if ($LASTEXITCODE -ne 0) { throw 'point' }
foreach ($s in 'mix','modes','space','gauss','bound','event','anchor','calibrated','audit','offset') {
    & $py -B "code/src/ft_tc_descent_check_$s.py" --output "$out/$s.json"
    if ($LASTEXITCODE -ne 0) { throw $s }
}
& $py -B -m unittest discover -s code/tests -p 'test_ft_tc_descent_check*.py'
```
