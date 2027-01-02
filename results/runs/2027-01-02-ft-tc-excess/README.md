# 2027-01-02　热增强何时消失，怎样同时读出光子跳幅和潜热

[主张与反证条件](../../../docs/claims.md#c04-光子热增量的变号与向低纵场延伸的峰序) · [文献核对](../../../literature/reading-list.md#光子热增量与同温读出的先例) · [前一轮数值筛查](../2027-01-02-ft-tc-review/README.md)

沿平衡单模链的共存线改变温度，逐点调整 $g=g_c(T,\Delta)$。光子热增量是相干光子密度跳幅减同纵场零温共存跳幅。潜热取超辐射相减正常相的符号。所有数值来自本项目计算。原文参数不同的对照模型单列。

| 问题 | 论证 | 具体运行与复算 |
|---|---|---|
| 零温跳幅能否作为单值基准 | [非零共存点与压强展开](../../../manuscript/theory/finite-t-excess-zero.md) | [零温](zero/README.md) |
| 近场的最优解是否有大位移或高温竞争 | [周期迹与全场排除](../../../manuscript/theory/finite-t-excess-outer.md) | [远场](outer/README.md) |
| 总跳幅折中点的增量是否变号，怎样选温更稳定 | [两种读数和导数检验](../../../manuscript/theory/finite-t-excess-balance.md) | [峰和选温](near/README.md) |
| 更低纵场的完整峰序与两个峰之间的基准穿越 | [全温拼接和极低温界](../../../manuscript/theory/finite-t-excess-lower.md) | [峰序](near/join.json)与[回到零温读数](near/across.json) |
| 双模三能级对照能否产生相似现象 | [独立推导](../../../manuscript/theory/finite-t-excess-lambda.md) | [对照计算](lambda/README.md) |

## 选温的影响

![总跳幅与热增量两种选温下保留的热增量](figures/excess.png)

左图给定 $P/P_{\max}=Q/Q_{\max}$，用两端实算值与导数区间分别向内包围，绘出交集。横轴坐标 2 和 3 分别表示 $\Delta=.397992,.397993$，纵轴每一单位为每站 $10^{-9}$ 个相干光子。右图两个柱子比较同一个量 $(P-P_0)/(P_{\max}-P_0)$。橙色按总光子跳幅与潜热选温，绿色按热增量与潜热选温。负号表示低于零温共存读数。图上数字为区间中点的近似值，符号和证明使用运行表中的上下界。

[作图脚本](../../../code/src/ft_tc_excess_plot.py) · [版本及输入哈希](figures/record.json)。从项目根目录执行

~~~powershell
$out = Join-Path 'tmp' ('plot-excess-' + [guid]::NewGuid().ToString('N'))
& 'D:\codex\quantum-optics-env\python.exe' code/src/ft_tc_excess_plot.py --output $out
~~~

本组基线为 `122e9b869ef0142565eb20a9195d6152b44dd182`。实际运行源码和输入由各记录的 `hashes` 指定，确定性计算的随机种子为 `null`。主链参数为 $J=-.2,\ \omega=\hbar=k_B=1$。这是依赖解析界、区间运算及代码实现的计算机辅助论证。较低纵场只要求所有全局峰有序。零温与远场覆盖到 $.39$，尚缺该段全温近场与冷端比较。没有模拟有限装置在变号点附近的分辨率。
