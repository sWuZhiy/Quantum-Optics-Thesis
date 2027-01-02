# 潜热峰与零温光子跳幅的交叉

[物理推导、区间证明和低场筛查](../../../../manuscript/theory/finite-t-return-mechanism.md)给出比较条件、全部结论和证据范围。

| 记录 | 内容与输入 |
|---|---|
| [crossing.json](crossing.json) | 无限链。读取[既有全温验证](../../2027-01-02-ft-tc-crossing/strip/summary.json)、低中高三段峰导数表和九阶场展开节点。重新计算零温基准。在 140 个纵场闭片上组合斜率，另在两个精确有理纵场验证符号。 |
| [ring.json](ring.json) | 有限周期自旋环。只用代码内给定的参数、场上限与温窗，不读前一项结果。每站响应由全部本征向量构造，峰由解析温度导数定位。 |

## 复算

在仓库根目录运行。脚本拒绝覆盖已有输出，以下写入临时目录。运行时的 Git 基线为 `cd7bb03e3a5429990a30c8537a9323227088808a` 加本轮脚本，精确代码及所有直接输入的 SHA-256 见各 JSON 的 `hashes` 字段。Python 3.12.13，有限环另用 NumPy 2.5.3 和 SciPy 1.18.1。两条命令均为单进程，本地执行，无随机抽样，`seed=null`。

```powershell
$python = 'D:\codex\quantum-optics-env\python.exe'
& $python -B -X utf8 code/src/ft_tc_return_mechanism.py --output tmp/return-replay/crossing.json
& $python -B -X utf8 code/src/ft_tc_return_mechanism_ring.py --output tmp/return-replay/ring.json
& $python -B -X utf8 -m unittest discover -s code/tests -p test_ft_tc_return_mechanism.py
```

## 数据检查

- `crossing.json` 的 `cells` 使用十进制字符串上下界，`dH` 对应沿潜热峰对纵场的全导数。`crossing.witnesses` 保留两端符号，`crossing.P` 与 `crossing.Q` 则在包含真根的小盒内分别计算两个峰的响应。斜率、远场证书、端点和输入哈希均可用上列单元测试检查。
- `ring.json` 的 `rows` 含 13 个纵场和三个环长，`roots` 中的 `sx`、`dc_eq`、`dc`、`H` 分别对应理论笔记第 5 节四个浮点标志。每行的 `P`、`Q` 子记录对应两个峰温度。横场坐标为 `x=h²`。`edge` 是计算面板的上限，`m` 是求积节点数，`last_bracket` 仅记录求根器末次的异号数据。
- 在环长 10 上增加 6 个场节点，13 个截面中光子峰和潜热峰的温度改变量分别小于 $8\times10^{-12}$ 和 $10^{-10}$，两处光子热增量改变量均小于 $2\times10^{-12}$。潜热峰温度处各场节点用积分与直接配分函数重算，连同基态压力的最大偏差为 $1.68\times10^{-15}$。这些检查仅评估本次浮点敏感性，未提供随环长趋于无穷的误差界。
