# Windows 11 计算工作机

## 固定目录

远程主机统一使用以下路径：

```text
D:\Miniforge3
D:\quantum-optics-env
D:\quantum-optics-conda-pkgs
D:\quantum-optics-setup
D:\Quantum-Optics-Thesis
```

项目环境不注册为系统 Python，也不依赖 `conda init` 或全局 `PATH`。SSH 命令直接调用
`D:\quantum-optics-env\python.exe`。环境只使用 `conda-forge`，不得与 `defaults`
混装；Windows 线性代数后端固定为 OpenBLAS。

```powershell
$env:CONDA_PKGS_DIRS = 'D:\quantum-optics-conda-pkgs'
$env:CONDA_ENVS_PATH = 'D:\quantum-optics-envs'
$env:CONDARC = 'D:\quantum-optics-condarc'

& 'D:\Miniforge3\Scripts\conda.exe' env create `
  --prefix 'D:\quantum-optics-env' `
  --file 'D:\Quantum-Optics-Thesis\code\environment-windows-worker.yml'
```

## 验收

```powershell
Set-Location 'D:\Quantum-Optics-Thesis'
& 'D:\quantum-optics-env\python.exe' -m unittest discover -s code\tests
& 'D:\quantum-optics-env\python.exe' -c "import numpy as np; print(np.__version__); np.show_config()"
```

只有测试完整报告 `OK`，且最小 `numpy.linalg.eigh` 基准成功，才可执行科研任务。
首次部署记录见
[`results/runs/2026-12-15-windows-worker-setup`](../results/runs/2026-12-15-windows-worker-setup/README.md)。

## 任务进度与回传

每个长任务使用独立的 `results/runs/<日期>-<任务名>/`，至少写出：

- `stdout.log`、`stderr.log`；
- `status.json`（提交、参数、PID、开始/结束时间、退出码）；
- `progress.json`（已完成切片、总切片、当前参数）；
- 最终 JSON、环境信息和源码/输入哈希。

实时查看日志：

```powershell
ssh -i $HOME\.ssh\id_ed25519 wuzhi@qopt-worker `
  powershell -NoProfile -Command `
  "Get-Content -Wait -Tail 30 D:\Quantum-Optics-Thesis\results\runs\<任务名>\stdout.log"
```

`Ctrl+C` 只停止日志查看，不停止远端任务。正式长任务使用 Windows 任务计划程序或独立
后台进程，避免 SSH 断开后任务退出。结果完成后用 `scp` 拉回本机，按外部回传流程审计，
不直接把远端数值当作项目证据。

2026-12-17 的实际后台运行已验证：远端 `Start-Process` 的子进程可能随 SSH 会话关闭而
终止；长任务采用一次性 Windows 任务计划程序。任务 Principal 使用当前 Windows 身份的
SID（`[Security.Principal.WindowsIdentity]::GetCurrent().User.Value`），以 S4U 启动；
任务 action 使用 PowerShell `-EncodedCommand` 执行已审查的启动命令，无须更改系统脚本
执行策略。启动后必须观察到计算程序的 `status.json/progress.json` 更新，不能仅凭任务
显示 Running 就认为计算已开始。完成并审计后移除本次任务定义，保留结果和日志。

同次运行发现该机现有环境在 1 BLAS 线程的基态 `eigh` 测试处以 `0xC0000005` 退出，
8 线程通过完整 80 项测试并完成两批计算。当前任务默认沿用已验证的 8 线程；根因尚未
定位，不能推广为所有机器或所有单线程求解都会失败。详见
[主截面运行](../results/runs/2026-12-17-ft-tc-main-slice/README.md)。
