# 两尺寸读数与量子腔非高斯误差

[物理推导及结论边界](../../../../manuscript/theory/finite-t-descent-bias.md) · [单元测试](../../../../code/tests/test_ft_tc_descent_bias.py)

本机 Python 3.12，确定性单进程、单线程计算，`seed=null`。基线为 `d936428c0795e8f384e37cf65675fd0e4776bb53` 加本轮源码，各 JSON 的 `hashes` 保存模块与直接输入的 SHA-256。具体环境见 `python`、`scipy`、`numpy`。双精度谱、虚时外推和场积分均用于数值诊断。物理自旋数由 `N` 或 `n` 指定，`L` 仅为压强的辅助环长。只有小环完整量子谱对照设二者相等。

| 数据 | 对应程序 | 输入与检查 |
|---|---|---|
| [fock.json](fock.json) | [非高斯系数与全谱](../../../../code/src/ft_tc_descent_bias.py) | 用[原两温点](../../2027-01-02-ft-tc-return/size/modes.json)的共存耦合。28 对 20 个光子能级。用 64 点高斯求积计算有限 Fock 读数的中心概率。场积分分别取 24 点至 3.2 和 40 点至 4，虚时取 8、16、32、64 片并比较两组三级外推 |
| [profiles.json](profiles.json) | [静态与动态剖面](../../../../code/src/ft_tc_descent_bias_profiles.py) | 静态环长 8、10、12 对应 16、18、22 个 $x=h^2$ 节点，利用压强场导数求积并检查直接对数热迹。非零模辅助环长 6、8、8。二次项由谱求和，高阶项的最大虚时片数 64、96、128 |
| [late.json](late.json) | [两个额外晚温](../../../../code/src/ft_tc_descent_bias_late.py) | 同一剖面算法，$\Delta=.38$ 的 $.16,.165$ |
| [readout.json](readout.json) | [门内中位数](../../../../code/src/ft_tc_descent_bias_readout.py) | `scan` 为离散尺寸扫描，`compare` 检验环长、时间片、求积和门限。静态场截断 0.40，主计算 32 点分段高斯求积，另取 0.375 和 40 点。`gain` 内 `nominal` 仅考虑指定增益，`half_radius` 另容许每个事件概率误差至多 `robust_radius` 的一半。只有在此假设下才可用表内次数 |
| [small.json](small.json) | [另一门限与尺寸](../../../../code/src/ft_tc_descent_bias_small.py) | 固定半幅门限复算四个温度，`neighbors` 是上下各改动门限 2% 的离散结果 |
| [prob.json](prob.json) | [判别窗口的实谱检查](../../../../code/src/ft_tc_descent_bias_prob.py) | 直接取前两套测试的实际窗口，4、8 站含腔全谱对比同尺寸近似。48 点振子坐标求积，36 点静态场求积至 4，20 和 28 层光子截断 |

动态剖面取 11 个 $x\in[0,.16]$ 切比雪夫极值节点，8 次拟合各系数，奇系数先除 $h$ 并舍去 $x=0$，插值后乘回 $h$。每个时间片序列取 $M,2M,4M,8M$，对相邻三层用 $(f_M-20f_{2M}+64f_{4M})/45$ 消去前两个预期偶次误差。虚时外推不适用于完整 Fock 值。离散场上的诊断不能作连续温度的证明。

## 复算

用仓库根目录为工作路径。每层独立读取原记录，重放到尚未存在的输出路径。若需自前层输出串联运行，在独立副本中将下列 `$out` 指向同一相对位置的空目录，再按所列顺序执行，保留前一批的输入。脚本不覆盖已有文件。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/descent-replay/bias'
& $py -B code/src/ft_tc_descent_bias.py --output "$out/fock.json"
foreach ($s in 'profiles','late','readout','small','prob') {
    & $py -B "code/src/ft_tc_descent_bias_$s.py" --output "$out/$s.json"
    if ($LASTEXITCODE -ne 0) { throw $s }
}
& $py -B -m unittest discover -s code/tests -p test_ft_tc_descent_bias.py
```
