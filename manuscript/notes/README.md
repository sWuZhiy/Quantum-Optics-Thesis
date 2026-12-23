# 阶段研究汇总（LaTeX → PDF）

本目录放**阶段性研究汇总**：每份是一个研究阶段（如选题调研、P0 预审、热三临界验证）
完成后，AI 用论文文本形式整合该阶段的工作，编译成 PDF 供自己审阅和向导师汇报。

## 与 md 文件的分工

- [`docs/log.md`](../../docs/log.md)、[`manuscript/theory/`](../theory/) 是**逐条工作记录与推导**；
- 本目录是**按阶段整合的论文文本**，面向汇报与审阅，不是清单式记录。
- 每份汇总的结论必须能从 [`results/runs/`](../../results/runs/)、[`docs/claims.md`](../../docs/claims.md)
  追溯；汇总本身不新造结论。

## 工作流

1. 一个研究阶段（或内容足够）完成，用户让 AI 起草一份汇总。
2. AI 按 `template.tex` 起草，用**自然的论文文本**把这一阶段做了什么、物理上发生了什么
   讲清楚（不必套死板论文腔）；但文献引用要规范、不遗漏——背景结论、方法先例、每个物理
   结论的出处都用 `\cite{引用键}` 引用，键须在 [`literature/references.bib`](../../literature/references.bib)
   中真实存在，不手打编号、不引用未核对的文献。
3. **起草后必须先由用户过目内容并敲定**，再编译成 PDF。已定稿的内容不得被静默覆盖；
   修改前先确认。
4. 每份独立命名 `NN-主题.tex`，主题按内容定，不固定周期。序号仅用于排序。
   **文件名用 ASCII（英文/拼音简写），中文主题写在 `\title` 与下面索引里**——本机 biber
   无法处理中文文件名，ASCII 文件名才能顺利生成参考文献。

## 索引

| 文件 | 中文主题（阶段） | 状态 |
| --- | --- | --- |
| [01-topic-and-literature.tex](01-topic-and-literature.tex) | 选题与国内外研究现状 | 已定稿 |
| [02-finite-T-tricritical.tex](02-finite-T-tricritical.tex) | 热三临界候选、相图拓扑与证据分级 | 起草待定稿 |
| [02-supp-derivation.tex](02-supp-derivation.tex) | 推导补充：从模型到结论的完整过程 | 阶段 0–7 已补齐；供用户逐节审阅，科学证据等级按主张台账 |
| [03-thermal-numerics.tex](03-thermal-numerics.tex) · [PDF](03-thermal-numerics.pdf) | 第三阶段：一维量子 Dicke–Ising 链的有限温相变 | 已整理编译（2026-12-23），数据截至 2026-12-22 |

## 本地编译

在项目根目录的 PowerShell 中，把 `<文件名>` 换成要编译的 `.tex`：

```powershell
$buildDir = Join-Path (Resolve-Path -LiteralPath 'manuscript/notes').Path 'build'
New-Item -ItemType Directory -Path $buildDir -Force | Out-Null
$env:PAR_GLOBAL_TEMP = $buildDir
$env:TEMP = $buildDir
$env:TMP = $buildDir
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -outdir=build manuscript/notes/<文件名>.tex
```

本机 `C:\Windows\Temp` 的访问权限有问题，以上设置使 Biber 的临时文件落在项目内的
`build` 目录。生成的 PDF 位于 `manuscript/notes/build/<文件名>.pdf`，整个 `build`
目录不提交 Git。若需清理中间文件，只删除 `build`，不要删除 `.tex` 或引用库。

若 Biber 报系统 DLL 重定位错误，且**本次未新增或修改引用**、已有 `.bbl`
包含正文全部引用键，可保留 `.bbl`，删除对应的
`build/<文件名>.fdb_latexmk` 后，用同一命令加 `-bibtex-` 重新编译。
这只复用现有参考文献缓存；新增或修改引用时必须先修复 Biber，不能用此办法代替。

## 修改约定

1. 新增论文先在 [`literature/reading-list.md`](../../literature/reading-list.md) 记录出处与
   阅读状态，再添加唯一 BibLaTeX 条目。
2. 正文用 `\cite{引用键}`，不手打编号；更新论文版本时保持引用键稳定。
3. 每条物理结论写清是平衡基态、模拟有效基态还是驱动耗散稳态。
4. 正式写作前逐句核对原论文图号/公式、学校格式要求和文献争议。
