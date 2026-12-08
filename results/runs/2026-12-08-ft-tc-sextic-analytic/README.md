# 正温六阶解析化入口：独立校验

- 日期：2026-12-08；基线 Git 版本：`ba01503`；本轮新增解析推导见 [`manuscript/theory/finite-t-sextic-analytic.md`](../../../manuscript/theory/finite-t-sextic-analytic.md)。
- 模型与参数：`ℏ=k_B=1`；`T=0.257263616274686`，单站核测试 `d=−1,0,0.4,1.2`；独立自旋极限 `J=0,Δ=0.2,N=6`。随机种子：无（确定性计算）。
- 复现：在项目根目录运行 `D:\codex\quantum-optics-env\python.exe results/runs/2026-12-08-ft-tc-sextic-analytic/check.py`。脚本输出参数、所用源文件 SHA256 和全部结果；本次输出保存在 `verification.json`。
- 核验范围：单站六翻核的 64 点 Gauss–Legendre 积分与项目差商实现一致；`J=0` 的完整解析 `a₆` 与有限环路径系数一致。它们只验证核和归一化，**不**证明相互作用链在 `T*` 的 `a_{6,∞}` 正性；两站、三站连通项尚未完成。
