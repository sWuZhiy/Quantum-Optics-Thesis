# 纵场变化怎样影响光子峰、潜热峰与重入

2027-01-01。基线提交 `012d6d373903a877e8312bd5668531dc5ca9962d`，新增程序和数据同批提交。取平衡单模 Dicke–Ising 链，泡利矩阵交换 $J=-0.2$，$\hbar=k_B=\omega=1$。无随机采样。$P$ 为起始时每站相干光子数的跳幅，$Q=T(s_{\rm SR}-s_{\rm N})$ 保留符号。峰沿共存线找。同一个固定耦合扫温只在穿过相界时观察跳幅。

## 1. 三临界线与热折返相交

![变阶点两侧的局部相界与两组固定耦合检验](topology.png)

图上半部为[主导阶展开](../../../../manuscript/theory/finite-t-scaleup-field-turn.md)，下半部为有限参数窗的独立全场检验。上图取 $s=B_-u/\eta$，$y=4\alpha B_-(g-g_c(T_c))/(g_c(T_c)\eta^2)$，左右用 $\eta=|A|$，中图 $A=0$ 时取任意趋零的正尺度。深色菱形是变阶处，水平金线表示固定耦合，红色实线和蓝色虚线分别为一级和连续边界。A、C 中的扫温设置分别位于各自窄重入窗内，结论不适用于任意耦合。

- [公共根与全场比较](fold.json)使用收缩映射、无限链六阶系数和开段矩。交点 $(\Delta_*,T_*,g_*)\simeq(0.0448192072,0.2138987650,0.4275488579)$ 满足 $a_4=\alpha_T=0$，$a_{4,T}>0$，$\alpha=-a_2$。它和已有低温 $a_4=a_{4,T}=0$ 切触的方程不同。
- 沿 $\Delta_*$ 的一级边界向变阶点趋近，$Q/P^2\to1.0396078043$。耦合从折返最低值上方接近时，加热依次发生一次一级和一次连续转变。固定其他条件改动纵场，窄重入窗可从两次一级切换至两次连续。
- [两组固定耦合计算](witness.json)采用独立于渐近半径的有限温窗。第一组 $\Delta=0.04,\ g=0.425193$，$[0.2067,0.2068]$ 及 $[0.20956,0.2097]$ 为正常相，$[0.2071,0.20954]$ 为超辐射相。入口夹带 $P\in(0.0048398,0.0069142)$，出口夹带 $P\in(0.0013828,0.0017977)$。因此各至少一次有限跳跃，未对夹带内的根数或潜热符号下结论。第二组 $\Delta=0.05,\ g=0.4300436$，两次相邻连续转变温度约为 $0.2174724768,\ 0.2182526860$。
- [30 个无限链截面](sections.json)各自验证一枚上变阶根，包括 $0,0.01,0.025,0.044,0.0448,0.045,\ldots,0.4002$。对所验截面，一级侧 $Q/P$ 极限在 $0.0448$ 及以下为负、$0.045$ 及以上为正。每个根只保证在其小盒内唯一，未逐一覆盖所有中间纵场。

## 2. 双峰何时可见

![两种峰的温度、强度、低温谱隙与熵差](profiles.png)

[周期自旋环扫描](scan.json)包括 28 个纵场、158 张热表。下表选取最长一组相邻环估计。它用于趋势比较。已有 [0.3985 和 0.3995 的高阶峰位](../../2027-01-01-ft-tc-strong/README.md)继续采用原精度。升高百分比指 $(P_{\max}-P(0))/P(0)$。峰温度与峰高截取若干有效位。

| $\Delta$ | $T_P$ | $T_Q$ | $P_{\max}$ | $Q_{\max}$ | 光子峰相对零温升高 | 折中点 $(T,g)$ |
|---|---:|---:|---:|---:|---:|---|
| 0.225 | 0.0614 | 0.1944 | 0.08618 | 0.002352 | 0.00065% | (0.16865, 0.50147) |
| 0.250 | 0.0732 | 0.1968 | 0.07503 | 0.001846 | 0.0041% | (0.17153, 0.50876) |
| 0.300 | 0.0929 | 0.1977 | 0.05140 | 0.0009821 | 0.041% | (0.17444, 0.52252) |
| 0.350 | 0.1099 | 0.1904 | 0.02634 | 0.0003378 | 0.24% | (0.17123, 0.53539) |
| 0.380 | 0.1194 | 0.1762 | 0.01074 | 0.00008422 | 0.98% | (0.16172, 0.54278) |
| 0.3985 | 0.1250 | 0.1450 | 0.0009385 | 0.000002419 | 16.85% | (0.13862, 0.54729) |

[峰序判据与独立热谱方法](../../../../manuscript/theory/finite-t-scaleup-field.md)区分峰位、峰值、光子峰高出零温平台的量。在 $0.225$ 至 $0.3995$ 的 14 个离散截面上，最长两个原始环、两组相邻消项、温度和场隔点复算均有 $T_Q-T_P>0.01$ 且 $P_{\max}>P(0)$。这些是有限网格与长度稳定性检验。更弱纵场上零温回退、有限环偏差和温度分辨率会诱发或掩盖小峰。$0.4$ 以上有更窄的结构，不用此处的温度网格判变阶根数或全温拓扑。

[因子 $L=Q/P$ 的端点检验](factor.json)表明，$L'_-$ 至少一次在 $0.26336198518<\Delta<0.26336198521$ 换号。$\Delta=0.225,0.25$ 的端点斜率严格为负，而两峰数值排序未反转。可先检查光子峰之前的 $L$ 和光子峰处的斜率，整段单调这个充分条件无法推广到所有纵场。另有 $M''_-$ 在 $\Delta\simeq0.302758603$ 的换号。两者是曲线导数的变化，未定义独立新相。

## 3. 弱纵场为何特殊

[零纵场证明](../../../../manuscript/theory/finite-t-scaleup-field-zero.md)与[有理数及区间检查](zero.json)表明，$\Delta=0$ 时任意正温 $P<P(0)\simeq0.12609204$。低温一级侧 $Q>0$，上变阶点附近 $Q/P<0$。这里不能谈两个正温内点峰的普适性。独立费米模积分的正峰、负谷数值见 [scan.json](scan.json) 的 `JW` 项。

[低温谱隙推导](../../../../manuscript/theory/finite-t-scaleup-field-gap.md)给出正场隙低于正常态激发能时的有限环判据。$x=h^2$，正场第一激发隙 $\Gamma_n$ 满足 $\partial_x\Gamma_n<0$ 时，光子跳幅起初增加。反号则起初下降。[动量零反射偶扇区求解](gaps/)得到的换号纵场在 $n=16,18,20,22$ 时分别约 $0.14769136,0.14769259,0.14769293,0.14769301$。这是有限自旋环的收敛趋势，尚无无穷链误差界。

[激活项复核](activation.json)对 $n=10,12,14$ 保留完整能谱，核对第一隙及其导数。在 $n=14,\Delta=0.15$，对热压力的一阶变分预测低温光子小峰温度约 $0.0038$，抬升仅约 $10^{-65}$。这是提取指数因子的首阶诊断，远低于直接双精度相减的分辨率，不应当作全自由能求根确认的可测峰。

## 4. 复算与边界

[运行审计](audit.json)核查专用脚本与已回传的输入。结果采用工作机 Python 及仓库既有环境。快速检查和确定性复算各写到新的输出路径，后者从热表与稀疏谱隙记录开始，不重跑工作机的对角化。作图校验两个图的哈希。

```powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
$run = 'results/runs/2027-01-01-ft-tc-scaleup/field'
$check = Join-Path 'tmp' ('field-check-' + [guid]::NewGuid().ToString('N'))
& $py code/src/ft_tc_scaleup_field_audit.py --input $run --output "$check/audit.json" --replay
& $py -m unittest discover -s code/tests -p 'test_ft_tc_scaleup_field.py'
```

从已存输入另建结果目录。下列脚本分别生成核心证书和两幅图。各脚本保留源文件与输入哈希。不同 Git 基线、Python 标签或操作系统的浮点求解器可能改变元数据和末位。

```powershell
$test = Join-Path 'tmp' ('field-rebuild-' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $test -ErrorAction Stop | Out-Null
foreach ($sub in 'worker','gaps') {
    Copy-Item -LiteralPath "$run/$sub" -Destination $test -Recurse
}
foreach ($task in 'fold','sections','factor','zero','witness_nodes','witness','activation') {
    & $py "code/src/ft_tc_scaleup_field_$task.py" --output "$test/$task.json"
    if ($LASTEXITCODE) { throw $task }
}
& $py code/src/ft_tc_scaleup_field.py --output "$test/scan.json"
if ($LASTEXITCODE) { throw 'scan' }
& $py code/src/ft_tc_scaleup_field_plot.py --output "$test/plot.json"
```

### 原始计算与小主机

小主机 `qopt-worker` 在独立目录按[热谱调度](worker/register.ps1)和[低能调度](gaps/register.ps1)使用任务计划程序。各批次的 `run.ps1` 和 `watch.ps1` 保留原作业名与路径，重跑应复制脚本并选择新的远端目录及任务名。九个单线程热谱任务依次回传各自的状态、程序哈希和数据哈希。低能十项任务另由只读监督脚本取得[远端哈希清单](gaps/SHA256SUMS)。所有热表按每个独立长度和纵场分文件保存，未保留完整本征向量。可独立重算一张热表与一个小环低能任务。

```powershell
& $py code/src/ft_tc_scaleup_field_rings.py --n 10 --fields 0.3 --output "$check/spin"
& $py code/src/ft_tc_scaleup_field_gap.py --n 10 --output "$check/gap.json"
```

两图由[绘图脚本](../../../../code/src/ft_tc_scaleup_field_plot.py)和[输入清单](plot.json)生成。图中有色连线辅助辨读，未给连续纵场覆盖证明。主体脚本不读私有笔记或临时目录。
