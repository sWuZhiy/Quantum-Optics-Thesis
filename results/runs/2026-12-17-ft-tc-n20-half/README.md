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
