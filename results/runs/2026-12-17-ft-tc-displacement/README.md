# 近阈值非零分支的位移重优化

预注册：`T=.265,J=-.2,Δ=.2,ω=1,g=.4885134025592946`，即无限链局部阈值上方
`5e-6`。沿用上一批已找到的非零分支，在 `h∈[.008,.06]` 分别用 N12、N14 完整
平移分块 ED 与 NLCE（L=10,11,12 的 Aitken）重新优化位置。9／17 点两网格，
黄金分割 h 容差 `1e-5/2e-6`，到括区端点即停止，不自动扩域。

每种方法都用自己的 f(0) 作差，并单独记录它与精确无限链正常态的偏差；尤其不能把
NLCE 外推的常数偏差误认成微小场优势。在 NLCE 最优场处另用 M=12,16,18,20 的
空间无限转移矩阵检验自由能差。此任务是既有分支的局部重优化，不替代全域扫描；
NLCE 加速和两窗口差仍只是经验诊断。

配置：[ft-tc-displacement-refine.json](../../../code/configs/ft-tc-displacement-refine.json)。
运行器：[ft_tc_displacement_refine.py](../../../code/src/ft_tc_displacement_refine.py)。

## 完成结果

采用同一 `H_spin=JΣσzσz+(Δ/2)Σσz+(h/2)Σσx`，`h=4gφ`，`ℏ=k_B=1`。
下表 D 为 `ωh²/(16g²)+f(h)-f(0)`，每种方法在自己的最优 h 评价。

| 方法 | 平衡分支位移 φ | D | 两网格位移差 |
| --- | ---: | ---: | ---: |
| 旧 N10 | .00798341 | −1.7141e-10 | 见上一批 |
| N12 重优化 | .01450981 | −1.8934e-9 | 4.12e-6 |
| N14 重优化 | .01534644 | −2.3711e-9 | 3.48e-6 |
| 无限链 NLCE 加速 | .01551847 | −2.4751e-9 | 7.43e-6 |

N12→14 位移变化 `.00083663`，N14 与 NLCE 差 `.00017203`（相对 NLCE 为
`1.11%`）。与原 N10→12 的大幅变化相比，尺寸漂移缩小；仍不能宣称无限链位移达到
四五位有效数字。网格差是经验诊断，黄金分割括区宽度不能当作包含求解器噪声的误差界。

在 NLCE 最优场处，空间无限转移矩阵的末三／四点外推给 D 为
`−2.48312e-9 / −2.49190e-9`，均支持该非零分支低于正常态；它只验证该场位置的能差，
未独立重优化转移矩阵的极小位置。这里的局部结果依赖上一批全域分支搜索，不新增全局证明。

NLCE 的零场加速自由能比精确无限链值低 `2.15477e-10`，约为目标能差的 9%；
若直接混用精确 f(0) 与近似 f(h)，会把这部分基准偏差加进 D。
本轮分别保存基准偏差和同方法作差结果；同方法作差能减少共同偏差，但不是严格误差抵消证明。
有限环正常态与无限链正常态的偏差更大，因此也必须在同 N 内作差。

## 运行与复现

小主机采用提交 `626622de307b9725dfb3e7779eaf70c70c57e4ff`、NumPy 2.5.3、8 线程，
确定性计算 `seed=null`。上传代码归档 SHA-256 为
`703002B6A2DDDAB592491A093A9789212ED4AE6C92DD91F3F7644946EAE40ED9`；
此次短任务保持 SSH 会话至退出码 0，无残留后台任务。完整评价点和两套网格见 `run/`，
来源审计见 `audit.json`，自动对照表见 `comparison.csv`、`diagnostics.json`。
本机 80 项测试通过；新增运行器组合使用已有受测求解器及极小搜索算法。

```powershell
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_displacement_refine.py --config code/configs/ft-tc-displacement-refine.json --output-dir results/runs/NEW-DISPLACEMENT/run --code-version (git rev-parse HEAD)
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_displacement_report.py --run-dir results/runs/NEW-DISPLACEMENT/run
```

运行前提交对应源码与配置；报告按 Git 字节或其精确 CRLF 编码审计。
本轮完成近阈值分支的百分量级一致性检查，C04 证据等级不变。
