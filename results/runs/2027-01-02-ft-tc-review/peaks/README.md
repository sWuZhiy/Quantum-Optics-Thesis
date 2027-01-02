# 较低纵场的开链与周期环核对

[方法、定义、结果和限制](../../../../manuscript/theory/finite-t-review-peaks.md)。这是离散参数的独立筛查。全部程序在仓库根目录运行，使用本机项目环境，确定性计算，随机种子为空。生成时的 Git 基线、源文件和输入 SHA-256、软件版本随两份 JSON 存放。计算谱时设数值库为单线程。

- [open.json](open.json) 由[开链程序](../../../../code/src/ft_tc_review_peaks.py)生成。`grid` 为 $x=h^2$ 节点，`results` 按较长链长与正节点数记录，`degree` 指正节点数，对应多项式次数上限还需减一。每个截面最后一项的 `curve` 保存温度网格结果。`joint` 与 `lift` 分别代表绝对光子跳幅和热抬升口径。`comparison` 里的差均按最长链细网格减去对照，`outside_by` 给出超出参考区间的距离，落在区间内则记零。
- [periodic.json](periodic.json) 用[本次对照脚本](recheck.py)重读[原周期环热表](../../2027-01-01-ft-tc-scaleup/field/scan.json)，取最后一组相邻周期环消项后的曲线，对 $P,Q$ 分别做三次样条，再求两个导数零点和热抬升共同保留率。温度保留全部点与隔点各一次。`minus_open` 的方向为周期环减开链。程序的阈值只用于发现明显复算偏差。
- 开链求解本身不使用周期环和 [0.398 认证截面](../../2027-01-02-ft-tc-crossing/strip/low-direct.json)的预测。结果生成后才对照这两份输入。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$run = 'results/runs/2027-01-02-ft-tc-review/peaks'
$out = Join-Path 'tmp' ('open-peaks-' + [guid]::NewGuid().ToString('N'))
& $py code/src/ft_tc_review_peaks.py --output "$out/open.json"
& $py "$run/recheck.py" --output "$out/periodic.json"
& $py -m unittest discover -s code/tests -p test_ft_tc_review_peaks.py
~~~

第二条命令按归档开链表进行比较。复算时分别核对两份输出中的 `rows`，留意 BLAS/LAPACK 平台造成的末位浮动。

## 零温基准与定点全场检验

[证明及数值表](../../../../manuscript/theory/finite-t-review-baseline.md)将零温共存跳幅作为基准，保留它在计算中的不确定度。

- [baseline.json](baseline.json) 的 [求解器](../../../../code/src/ft_tc_review_baseline.py)在三个纵场用七、八站周期迹约束无限链零温压强。`rows` 保存所有全局解的跳幅范围、整数行列式与试探点。`anchor` 只在 0.398 使用[原先验证的共存曲线](../../2027-01-02-ft-tc-crossing/strip/low-direct.json)。`joint_thermal` 是按绝对幅度选温时的光子热增量比例，`maximum_thermal` 给出改用热增量后的共同保留率和温度、耦合夹区。
- [witness.json](witness.json) 的[全场比较](../../../../code/src/ft_tc_review_witness.py)分别核对六个有限温点。`excess` 已减去同纵场的零温平台。`far` 对应中远场周期迹检验，这些温点未假定恰好在峰上。
- [threshold.json](threshold.json) 是[开链细扫](../../../../code/src/ft_tc_review_threshold.py)。`changes` 记录绝对幅度折中点的热增量变号位置。有限长度的差异只用于选择后续检验区间。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$out = Join-Path 'tmp' ('review-jumps-' + [guid]::NewGuid().ToString('N'))
& $py code/src/ft_tc_review_baseline.py --output "$out/baseline.json"
& $py code/src/ft_tc_review_witness.py --baseline "$out/baseline.json" --output "$out/witness.json"
& $py code/src/ft_tc_review_threshold.py --output "$out/threshold.json"
~~~
