# Windows 11 计算工作机首次部署

## 主机与路径

- 主机：`DESKTOP-REV64VG`，远程用户 `wuzhi`；
- 系统：Windows 11 `10.0.26300`；
- CPU：AMD Ryzen 7 9700X，8 核 16 线程；
- 内存：47.18 GiB，部署前空闲 40.94 GiB；
- D 盘部署前空闲：122.92 GiB；
- 固定路径见 [`code/README-windows-worker.md`](../../../code/README-windows-worker.md)。

## 可追溯输入

- 项目提交：`388713c`；
- 传输归档：`Quantum-Optics-Thesis-388713c.zip`；
- 归档 SHA-256：`a9cefdfe7d2cd67f5e4b511c092f6434813ad38d201b8cfccaa7b8aafb871c5c`；
- Miniforge Windows 安装器 SHA-256：
  `9d83983669bc5d3b5dd4c631454bf953c3caf4ac78b9c9ada9971e5b021d83c3`；
- Tailscale `1.106.6` AMD64 MSI SHA-256：
  `9b7bef47bc3b6eb717118fc591413321eb0737c59b801c5347ec71dd25cab38b`。

Miniforge 安装器从清华 TUNA 的 `conda-forge/miniforge/LatestRelease` 镜像传输，摘要由
GitHub 最新发布 API 提供并在执行前核对；Tailscale 来自官方 `pkgs.tailscale.com`，同时
核对官方 `.sha256`。

## 环境与故障处理

初始纯 `conda-forge` 求解得到 Python `3.12.16`、NumPy `2.5.3` 和 MKL `2026.2.1`。
Python/NumPy 导入正常，但首次进入 `numpy.linalg.eigh` 时进程无 Python traceback 原生退出，
项目测试在第 9 项同样退出。故不能把最初显示的 8 个进度点误记为测试通过。

随后在同一环境把 `libblas/libcblas/liblapack` 固定到 OpenBLAS 构建，安装
`libopenblas 0.3.34`。最小矩阵 `[[2,1],[1,2]]` 的特征值恢复为 `[1,3]`；项目测试完整结果：

```text
Ran 62 tests in 32.712s
OK
```

最终环境规范写入 [`code/environment-windows-worker.yml`](../../../code/environment-windows-worker.yml)。
这次只完成环境和回归验收，没有生成新的物理数值结果。

## 远程连接状态

Windows OpenSSH 已可通过校园网密钥连接。校园网主机名在笔记本侧不能解析，DHCP 地址可能
在重启后变化；因此安装 Tailscale 到 `D:\Tailscale`，服务为自动启动。用户已完成一次性
网页授权，远端状态为 `Running/Online`，稳定 IPv4 为 `100.69.103.127`，完整 MagicDNS 名为
`qopt-worker.tail75f141.ts.net`。继续使用标准 Windows OpenSSH 和现有 `id_ed25519`，只把
目标地址改为 Tailscale 稳定 IP/MagicDNS 名，不启用 Windows 不支持的 Tailscale SSH 服务端。
笔记本端随后也安装 Tailscale `1.106.6` 到 `D:\Tailscale`，MSI 摘要与远端一致，服务为
`Running/Automatic`；登录同一 tailnet 后状态为 `Running/Online`，稳定 IPv4 为
`100.107.203.113`，MagicDNS 已启用。首次连接前，通过已信任的校园网入口与两个 Tailscale
入口交叉核对 Windows OpenSSH ED25519 指纹，三者均为
`SHA256:MQEMu0xd4QqBBSbWoMVDokNu5CK/JioyFF1OefdMNlA`，随后才写入 `known_hosts`。

以下两个入口均已用现有 `id_ed25519` 实际登录并返回 `DESKTOP-REV64VG`：

```text
wuzhi@qopt-worker
wuzhi@100.69.103.127
```

因此校园网 `10.21.88.143` 只保留为同网备用入口；常规连接使用 MagicDNS 名。

## 长任务就绪检查

后续只读复核确认：Windows `sshd` 与 Tailscale 服务均为 `Running/Automatic`；当前使用高性能
电源方案，交流电与电池的自动睡眠值均为 `0`；D 盘剩余约 `120.91 GiB`。因此现阶段无需再
调整电源或远程服务。

远端 `D:\Quantum-Optics-Thesis` 是提交归档而不是 Git 工作树（无 `.git`）。在首个新生产任务
前仍需按该任务打包并核对准确提交，不能假定远端目录会自动同步；同时为该任务实现后台启动、
`status.json/progress.json` 与日志查看。通用规范已定义，但尚未启动任何新科研计算。
