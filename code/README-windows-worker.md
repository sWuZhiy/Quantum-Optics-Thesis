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
