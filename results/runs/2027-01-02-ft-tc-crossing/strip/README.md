# 连续纵场的共存峰定位与纵场导数

[方法和适用条件](../../../../manuscript/theory/finite-t-crossing-strip.md) · [全段审计](summary.json) · [约束下的绝对读数](trade.json) · [切触附近的连续分配](priority.json)

使用项目根目录运行。全部数值步骤皆确定性，无随机种子。交换系数、频率、软件版本、运行基线和代码及依赖哈希由各 JSON 自身记录。核验时须同时保留此前 strong、bridge、scaling、deep、lower 等运行记录中的输入。全套从一条空路径开始，避免覆盖已有数据。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = 'tmp/strip-verification'
& $py code/src/ft_tc_crossing_strip_nodes.py --output "$out/nodes.json"
& $py code/src/ft_tc_crossing_strip_center.py --output "$out/center.json"
& $py code/src/ft_tc_crossing_strip_peaks.py --input $out --output "$out/peaks.json"
& $py code/src/ft_tc_crossing_strip_shift.py --input $out --output "$out/shift.json"
& $py code/src/ft_tc_crossing_strip_far.py --output "$out/far.json"
& $py code/src/ft_tc_crossing_strip_cold.py --input $out --output "$out/cold.json"
& $py code/src/ft_tc_crossing_strip_hot.py --output "$out/hot"
& $py code/src/ft_tc_crossing_strip_hotaudit.py --input $out --output "$out/hotaudit.json"
& $py code/src/ft_tc_crossing_strip_join.py --input $out --output "$out/join.json"
& $py code/src/ft_tc_crossing_strip_audit.py --input $out --output "$out/audit.json"
& $py code/src/ft_tc_crossing_strip_edge_grid.py --output "$out/edge"
& $py code/src/ft_tc_crossing_strip_edge_hot.py --input $out --output "$out/edge-hot.json"
& $py code/src/ft_tc_crossing_strip_edge_far.py --input $out --output "$out/edge-far.json"
& $py code/src/ft_tc_crossing_strip_edge_peaks.py --input $out --output "$out/edge-peaks.json"
& $py code/src/ft_tc_crossing_strip_edge_shift.py --input $out --output "$out/edge-shift.json"
& $py code/src/ft_tc_crossing_strip_edge_cold.py --input $out --output "$out/edge-cold.json"
& $py code/src/ft_tc_crossing_strip_edge_join.py --input $out --output "$out/edge-join.json"
& $py code/src/ft_tc_crossing_strip_order.py --input $out --output "$out/order.json"
& $py code/src/ft_tc_crossing_strip_upper_grid.py --output "$out/upper"
& $py code/src/ft_tc_crossing_strip_upper_peaks.py --input $out --output "$out/upper-peaks.json"
& $py code/src/ft_tc_crossing_strip_upper_shift.py --input $out --output "$out/upper-shift.json"
& $py code/src/ft_tc_crossing_strip_upper_bounds.py --input $out --output "$out/upper-bounds.json"
& $py code/src/ft_tc_crossing_strip_upper_cold.py --input $out --output "$out/upper-cold.json"
& $py code/src/ft_tc_crossing_strip_upper_join.py --input $out --output "$out/upper-join.json"
& $py code/src/ft_tc_crossing_strip_fold_grid.py --output "$out/fold"
& $py code/src/ft_tc_crossing_strip_fold_bounds.py --input $out --output "$out/fold/bounds.json"
& $py code/src/ft_tc_crossing_strip_frost_grid.py --output "$out/fold/frost-grid.json"
& $py code/src/ft_tc_crossing_strip_frost_cold.py --input $out --output "$out/fold/cold.json"
& $py code/src/ft_tc_crossing_strip_fold_peaks.py --input $out --output "$out/fold/peaks.json"
& $py code/src/ft_tc_crossing_strip_fold_loss.py --input $out --output "$out/fold/loss.json"
& $py code/src/ft_tc_crossing_strip_fold_limit.py --input $out --output "$out/fold/limit.json"
& $py code/src/ft_tc_crossing_strip_fold_geometry.py --input $out --output "$out/fold/geometry.json"
& $py code/src/ft_tc_crossing_strip_low_grid.py --output "$out/low"
& $py code/src/ft_tc_crossing_strip_low_far.py --input $out --output "$out/low-far.json"
& $py code/src/ft_tc_crossing_strip_low_hot.py --input $out --output "$out/low-hot.json"
& $py code/src/ft_tc_crossing_strip_low_peaks.py --input $out --output "$out/low-peaks.json"
& $py code/src/ft_tc_crossing_strip_low_cold.py --input $out --output "$out/low-cold.json"
& $py code/src/ft_tc_crossing_strip_low_shift.py --input $out --output "$out/low-shift.json"
& $py code/src/ft_tc_crossing_strip_low_trace.py --output "$out/trace"
& $py code/src/ft_tc_crossing_strip_joint_tip.py --input $out --output "$out/fold/joint-tip.json"
& $py code/src/ft_tc_crossing_strip_joint.py --input $out --output "$out/joint.json"
& $py code/src/ft_tc_crossing_strip_low_direct.py --input $out --output "$out/low-direct.json"
& $py code/src/ft_tc_crossing_strip_front.py --input $out --output "$out/front.json"
& $py code/src/ft_tc_crossing_strip_jacobian.py --input $out --output "$out/jacobian.json"
& $py code/src/ft_tc_crossing_strip_design.py --input $out --output "$out/design.json"
& $py code/src/ft_tc_crossing_strip_asymmetric.py --input $out --output "$out/asym"
& $py code/src/ft_tc_crossing_strip_summary.py --input $out --output "$out/summary.json"
& $py code/src/ft_tc_crossing_strip_trade.py --input $out --output "$out/trade.json"
& $py code/src/ft_tc_crossing_strip_priority.py --input $out --output "$out/priority.json"
& $py code/src/ft_tc_crossing_strip_activation.py --input $out --output "$out/activation.json"
& $py code/src/ft_tc_crossing_strip_window.py --input $out --output "$out/window.json"
& $py -m unittest discover -s code/tests -p 'test_ft_tc_crossing_strip*.py'
~~~

## 基础段的计算与检查

* [五阶节点](nodes.json)与[六阶中心](center.json)分别用六七站、七八站整数环迹。峰温覆盖和纵场导数还依赖[已审计的端点系数](../../2027-01-01-ft-tc-strong/moments9.json)。
* [中温近场](peaks.json)检查全带同一温度网格上的场方向、温度方向和峰侧导数。[峰的移动](shift.json)在连续子带上检查混合导数。[远场](far.json)重读旧的端点节点，计算严格谱隙后才用压强凸性传递。
* [冷段](cold.json)将所有候选和各自同纵场的 $T=.125$ 见证值进行比较。另由精确惯性和行列式排除连续场区间。浮点直接对角化只出现在测试。
* [高温网格](hot/grid.jsonl.gz)由 qopt-worker 的独立目录 D:\quantum-optics-setup\strip-a45f41d-hot 计算。一次性任务 QOptStripHotA45f41d 使用 D:\quantum-optics-env\python.exe 单进程生成。只读监督见到 336 个节点后继续运行，完成 1344 个节点，退出码 0，标准错误为空。通过 scp 回传并比对 SHA-256、代码依赖、顺序和行数，随后注销这次计划任务，保留计算目录。[状态记录](hot/status.json)给出时间、版本、节点规格和压缩文件哈希。[高温审计](hotaudit.json)逐面板、逐纵场各重算一个节点，并对全片做解析余项和连续场检查。单独重放时也可把这里的 hot 子目录复制到新路径，省去网格生成。
* [拼接](join.json)额外核验[旧桥段](../../2027-01-01-ft-tc-bridge/proof.json)并用[峰位端点](../../2027-01-01-ft-tc-strong/peaks9.json)收紧全带范围。[基础段审计](audit.json)重放拼接，并核实外层锚点 $d=.4005$ 在复逆温负实部片的单键界修正不改变全片预算。还逐项检查纵场导数与端点割线的相容性。默认单元测试读取当前仓库随附的运行数据。

跨计算机复算时，Git 基线、Python 版本、进程号、时间、路径和依赖这些字段的文件哈希允许变化。gzip 文件还包含生成时刻。比较高温节点时先解压，再对照每个节点的整数上下界，不能仅用压缩文件的字节相等性判断。任一运行内部的依赖哈希和完整性检查始终保留。

## 按问题选择复算的记录

| 内容 | 方法与推导 | 核验记录 |
|---|---|---|
| 穿过零温变阶纵场 | [纵场变动时两峰和边界的相对位置](../../../../manuscript/theory/finite-t-crossing-strip-edge.md) | [到 .4](edge-join.json) · [中点检验](order.json) · [到 .4001](upper-join.json) |
| 冷段从零温到 .06 | [低温余量及符号](../../../../manuscript/theory/finite-t-crossing-strip-frost.md) | [180 位内部计算](fold/frost-grid.json) · [冷段](fold/cold.json) |
| 直到两峰合并 | [消失时的标度](../../../../manuscript/theory/finite-t-crossing-strip-fold.md) | [高温与远场](fold/bounds.json) · [全温检查](fold/peaks.json) · [损失](fold/loss.json) · [端点](fold/limit.json) · [坐标近似](fold/geometry.json) |
| 零温端点的热激发标度 | [零温侧的光、热和势垒](../../../../manuscript/theory/finite-t-crossing-strip-activation.md) | [有理系数](activation.json) |
| 增大绝对信号 | [较低纵场](../../../../manuscript/theory/finite-t-crossing-strip-low.md) | [低温](low-cold.json) · [中温](low-peaks.json) · [远场](low-far.json) · [高温](low-hot.json) · [漂移](low-shift.json) · [直接环迹](low-direct.json) |
| 两种相对要求相等 | [共同保留率](../../../../manuscript/theory/finite-t-crossing-strip-joint.md) | [整个带](joint.json) · [最后十片](fold/joint-tip.json) · [偏导](front.json) · [双阈值](jacobian.json) |
| 任意两项保留率 | [两个约束的反解](../../../../manuscript/theory/finite-t-crossing-strip-design.md) | [原绝对要求](design.json) · [完整温度弧的导数](asym/transport.json) · [全带复核](summary.json) · [五个直接例子](trade.json) · [可行温度窗](window.json) |
| 两要求相互交换 | [严格方向和失效判据](../../../../manuscript/theory/finite-t-crossing-strip-priority.md) | [连续比例分配](priority.json) |

[全段审计](summary.json)重新核对七个任务的状态和输出哈希、该步所有输入 JSON 的来源，重放下端和上端的温度分段、峰位拼接以及不同比例的一头一尾两个纵场片。两项不同比例的反解和切触附近的方向证明在该审计后执行。只重放最后总表时，将 `--input` 指向当前目录，`--output` 指向仓库中尚不存在的临时文件。需要按完整次序重算时，保持命令中的 `$out` 为同一条从空目录开始的路径。测试默认读仓库所附结果。临时运行与仓库数据的来源文件路径不同，需比对数值外包并保留各自的来源哈希。

## 其余计算机任务

以下均使用 qopt-worker 的 D:\quantum-optics-env\python.exe，单个任务只用一个进程。独立计算目录都在 D:\quantum-optics-setup 下，名称为 strip-a45f41d- 加下表后缀。任务名为 QOptStrip 加首字母大写的对应后缀再加 A45f41d。由一次性计划任务启动，只读监看，退出码均为 0，标准错误为空。经 scp 回传后逐项复核 SHA-256 和来源，注销相应的单次任务，保留远端运行目录。

| 后缀 | 内容 | 逐项检查 |
|---|---|---|
| [edge](edge/status.json)、[upper](upper/status.json)、[fold](fold/status.json)、[low](low/status.json) | 每个纵场锚点各有 256 个逆温节点 | 核对顺序、规格、完整性。审计脚本重新计算代表节点，再核验全部连续面板的余项。 |
| [trace](trace/status.json) | $d=.398$ 两个整数环的 [451 组矩](trace/trace.json) | 环长、阶数、缩放、原点迹、低次矩与 640 个公共逆温系数。 |
| [asym](asym/status.json) | 129 段纵场的[非等比例约束](asym/transport.json) | 各段首尾拼接、9628 个闭温度片的符号、首尾两个纵场片在本机完整重算。后缀沿用脚本输出名。 |

前期用 60 位内部运算恢复冷段次根的尝试在高逆温时损失过大，单独保留为诊断。早期半无限逆温估计也已由缩放半径重做。有效输入仅使用表中 180 位内部运算的网格和 fold/cold.json。旧诊断既未删除，也不在复算依赖中。
