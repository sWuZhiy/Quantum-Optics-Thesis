# 用户指定 0.5 GiB 停止线的 N20 重跑

用户要求：“将内存保护降至0.5GiB，再跑一次”。本轮只修改运行时剩余物理内存阈值，
不修改物理模型、N20 参数、算法或优化范围；不增加额外资源探针，不自动重试。

- 提交：`3626474b16e564163d5843498cdc38e1522be551`。
- 上传代码归档 SHA-256：`9C2CAA3516538E36C26CC568EEC6C1F1FCE967996D72D29DB01E12683D7044F2`。
- 显式启动参数：`-MinFreeGiB 0.5`；每两秒采样，停止时可能因采样延迟低于该阈值。
- 后台任务：`QuantumOptics-N20-HalfGiB-3626474`，无自动重试，任务计划程序最长执行时间三天。
- 远端目录：`D:\quantum-optics-setup\direct-n20-3626474\results\direct-n20-half`。
- 实际计算状态以 Python 进程和运行输出共同确认；被保护终止时 `launcher-result.json`
  优先于 Python 来不及更新的 `status.json`。未有完整结果前不提升科学证据等级。

监督任务：QuantumOptics-N20-Watch-6min，每 360 秒只读采样，写入远端 watch-latest.json / watch-history.jsonl；计算结束后退出，不重启计算。当前聊天无创建定时推送入口，后台记录与聊天通知须区分。

## 结果（2026-12-17 14:14 实跑）

- 进程 PID 7308 于 13:04:55 启动，14:14:51 退出：`status.json` 为 `failed`、`exit_code=1`，错误
  `Unable to allocate 40.9 GiB for an array with shape (52377, 52377) and data type complex128`；
  `launcher-result.json` 的 `StoppedForMemory=false`——不是被 0.5 GiB 保护终止，是 NumPy 分配失败。
- 13:04:55–14:14:51（约 70 分钟）用于 `k=0` 实扇区（52,488 维，本体 20.5 GiB + `eigvalsh`
  非原地拷贝）；完成后进入 `k=1` 复扇区（52,377 维），在 `ft_tc_translation_ed.py:151` 的
  对称性残差检查 `matrix - matrix.conj().T` 处需要再一份 40.9 GiB complex128 临时数组，
  超过提交上限 62.69 GiB → `MemoryError`。
- `stdout.log` 为空（脚本每 10 次求值才打印，未到）；无 `progress.json`、无自由能/位移/
  summary。本次没有科学结果，证据等级不变。
- 监督任务 `QuantumOptics-N20-Watch-6min` 检测到进程退出后自动结束（State=Ready）；
  目标计划任务 `QuantumOptics-N20-HalfGiB-3626474` 也为 Ready，不自动重启。
- 与 2026-12-15 探针结论一致：NumPy 非原地 `eigvalsh` 路径在 47 GiB 主机上覆盖不了复扇区；
  要完成 N20 需先改为原地 LAPACK（`scipy.linalg.eigvalsh(..., overwrite_a=True)` 或直接调
  `?syevd/?heevd`）把峰值降到 ~41 GiB，再以小 N 逐谱等价验证后重跑。
- 远端原始文件（`config.json`、`launcher-result.json`、`status.json`、`stderr.log`）已拉回
  `remote/`。
