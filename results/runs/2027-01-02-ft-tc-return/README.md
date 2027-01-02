# 沿共存线的光子热增量何时反转

本批研究平衡一维量子 Dicke–Ising 链，$J=-.2$，$\omega=\hbar=k_B=1$。沿同一纵场的正常相与超辐射相共存线比较光子密度跳幅 $P$、有号潜热 $Q$，参考值为同纵场的零温共存跳幅 $P_0$。结论与撤回条件见 [C04](../../../docs/claims.md#c04-反转的成立范围与路径依赖)。

## 数据与问题

| 问题 | 推导 | 数据和复算 |
|---|---|---|
| 极低温是否可能另有更高的峰 | [短环的冷端界](../../../manuscript/theory/finite-t-return-ice.md) | [ice](ice/README.md) |
| 中间温区如何求全场最优解，两个峰能否分居基准两侧 | [行列式、导数与温区衔接](../../../manuscript/theory/finite-t-return-field.md) | [field](field/README.md) |
| 怎样接到高温连续侧 | [过渡温带](../../../manuscript/theory/finite-t-return-hot.md) | [hot](hot/README.md) |
| 反转在高纵场何处消失，固定耦合与沿线的热响应有何不同 | [物理判据与三个对照条件](../../../manuscript/theory/finite-t-return-mechanism.md) | [mechanism](mechanism/README.md) |
| 有限系统能否判对两温读数的方向 | [量子腔的界、偏差和外推](../../../manuscript/theory/finite-t-return-size.md) | [size](size/README.md) |

只关心给定温度时哪一侧的读数更大，可先看[用参考横场和横向磁化判别增量方向](../../../manuscript/theory/finite-t-return-field.md#9-只用一个参考横场的解析判据)。该判据给出了可用范围和自由能形状的前提。

## 比较时应保留的区别

![潜热峰处的光子热增量、相界跟随速率和有限尺寸中位数](figures/return.png)

- **左图**从[过零夹区](mechanism/crossing.json)出发，逐段积分纵场导数上下界，显示 $P(T_Q)-P_0$ 的范围。曲线带宽来自导数包围。图中峰温 $T_Q$ 由潜热最大确定，和[两信号等比例选温](../../../manuscript/theory/finite-t-excess-balance.md)采用不同的定义。
- **中图**在各自的基准穿越点 $T_0$ 上比较[耦合改变速率](field/ramp.json)。竖线是区间包围。水平虚线表示采用共存线斜率的 99%。另有[不需要逐一找峰的统一选温](../../../manuscript/theory/finite-t-return-field.md#8-统一选温并允许基准有误差)，仍需按实际温度调好耦合。
- **右图**以[有限尺寸近似](size/modes.json)的条件中位数 $m_N$ 与基准作差。此处的过零只估算特定读数可能错号的尺度。全量子判别采用[另行核验的投票窗口](size/guard.json)。这两个计算也没有对中图的导数作有限尺寸保证。

## 复核图和测试

图由[绘制程序](../../../code/src/ft_tc_return_plot.py)读取上述三个文件生成。[版本记录](figures/record.json)保存来源及输出摘要。各计算均为确定性计算，基线为 `cd7bb03e3a5429990a30c8537a9323227088808a` 加本轮脚本。实际输入和代码哈希保存在各记录中。目录内复算命令以仓库根为起点，使用尚未存在的输出路径。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$env:MPLCONFIGDIR = Join-Path $PWD 'tmp/mpl'
& $py -B code/src/ft_tc_return_plot.py --output tmp/return-replay/figures
& $py -m unittest discover -s code/tests
```
