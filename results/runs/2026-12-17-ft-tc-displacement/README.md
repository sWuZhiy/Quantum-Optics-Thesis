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
