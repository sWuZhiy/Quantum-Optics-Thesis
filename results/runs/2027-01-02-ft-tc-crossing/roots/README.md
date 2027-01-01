# 两个重入窗的全温核查

[模型、参数、物理解释与结论](../../../../manuscript/theory/finite-t-crossing-roots.md)　[全场压力界](../../../../manuscript/theory/finite-t-crossing-roots-pressure.md)　[解析行列式与导数](../../../../manuscript/theory/finite-t-crossing-roots-schur.md)

## 从哪里查数据

| 文件 | 作用 |
| --- | --- |
| `roots.json` | `bands` 中先给 `delta=0.04` 的一级窗，再给 `delta=0.05` 的连续窗。`sections` 从小到大取耦合带左端、中心和右端。`entry` 与 `exit` 按升温排列。 |
| `cold.json`, `warm.json` | 窗外排除及温区接缝。有序窗内部测试场和边界括号的场域排除分开保存。 |
| `fold.json`, `continuous.json` | 沿正纵场增加的两个消失点，包括纵场插值、Hessian 及零场阈值导数。 |
| `amplitude.json` | 最低自由能的非负位移唯一性。 |
| `interior.json`, `channel.json` | 两条带的窗内标记顺序。`centres` 给中心参数试温度的括界。 |
| `laws.json` | 温窗合并时各观测量的渐近比例常数。 |
| `audit.json` | 来源 SHA-256、覆盖拼接和符号核验。 |
| [detect/](detect/README.md) | 有限量子环的光场与能量读出。含单次必要尺寸、重复样本量、误差上界和独立复算命令。 |

基线版本 `a45f41dfe9b1105a43522dcf8dd4f56da04bcb69`。同轮新脚本及直接输入的精确版本以 JSON 的 `hashes` 为准。压缩文件中的 `base` 指生成时的基线。无随机抽样，`seed` 为空。单位为 $\omega=\hbar=k_B=1$，$J=-0.2$。普通十进制字符串区间按下、上端点排列。压缩表内大整数端点的缩放见各文件元数据和读取函数。所有路径均以项目根目录为基准。

## 复核现有输出

```powershell
$py='D:\codex\quantum-optics-env\python.exe'
& $py code/src/ft_tc_crossing_roots_audit.py
& $py -m unittest discover -s code/tests -p test_ft_tc_crossing_roots.py -v
& $py code/src/ft_tc_crossing_roots_replay.py --nodes
```

第一条命令只检查文件依赖、符号与区域覆盖。最后一条命令从整数迹和暖区采样重算固定端开段的节点，再逐一重算十个 JSON，忽略运行解释器版本与基线标签，逐内容比较。节点临时文件在 `tmp/`，不写回原数据。省去 `--nodes` 会直接使用已存节点。可用 `--only roots channel` 等仅重算某些输出。该复算仍以小主机产生的整数迹及暖区节点为输入。单元测试另用小矩阵直接乘法检查开段与周期迹，并核验解析零场极限。

## 小主机原始任务

五个目录各有 `run.ps1`、`register.ps1`、`watch.ps1`，记录实际启动模板、任务计划注册命令和只读监督逻辑。计算在 `qopt-worker` 的 `D:\quantum-optics-env\python.exe` 上完成。各任务写入 `D:\quantum-optics-setup\ftcrossing-<组>-0102\results\<任务>`，再通过 `scp` 回传压缩表和 `status.txt`。前两组首次注册时的跨壳管道解析失败已修正，保留成功的注册脚本。历史远端目录不可复写。若要另跑一轮，先在独立副本中同步更换远端目录及任务名，或在有相同解释器的计算机上按下表为每个任务指定不同的新输出目录。

| 本地目录 | 远端组 | `code/src/ft_tc_crossing_roots_` 后的程序名 | 任务参数 |
| --- | --- | --- | --- |
| `worker/` | `roots` | `trace.py` | `--edge` 分别为 0、1、2，各取 `--lo 1 --hi 7` 和 `--lo 8 --hi 8`。任务名为 `edge-lo-hi`。 |
| `cold/` | `cold` | `ring.py` | `--z` 分别为 4、5。 |
| `warm/` | `warm` | `nodes.py` | `--panel` 分别为 0 至 7。每任务同时给出两个纵场各 32 个逆温节点。 |
| `fold/` | `fold` | `foldtrace.py` | `--batch` 分别为 10、11、12、20、21、22、40、41、42。 |
| `channel/` | `channel` | `channeltrace.py` | `--z` 分别为 0、1、2、4。 |

例如在独立计算目录运行一个七矩任务可用

```powershell
& $py code/src/ft_tc_crossing_roots_channeltrace.py --z 2 --output tmp/roots-regeneration/channel/2
```

换机器后 Python 或 gzip 版本可能改变二进制哈希。先解压比较数值与来源，再选择对应任务作为输入。若采用新任务，需在独立副本中从新输入逐级生成依赖记录，不能把新表和旧哈希混用。
