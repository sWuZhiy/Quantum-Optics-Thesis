# 阶段研究笔记

## 索引

| 要回答的问题 | 阅读稿 | 源稿 |
| --- | --- | --- |
| 为什么选非零纵场的铁磁链？哪些结论已有先例？ | [第一阶段 · 选题与文献对照](01-topic-and-literature.pdf) | [LaTeX](01-topic-and-literature.tex) |
| 怎样判相？上支峰顶和低温切触端点有何不同？ | [第二阶段 · 相界与三临界结构](02-finite-T-tricritical.pdf) | [LaTeX](02-finite-T-tricritical.tex) |
| 如何从热迹推到位移泛函、六阶系数和变阶判据？ | [第二阶段补充 · 从热迹到相界](02-supp-derivation.pdf) | [LaTeX](02-supp-derivation.tex) |
| 有限尺寸和数值误差有多大？四个纵场的全场扫描验证了什么？ | [第三阶段 · 有限温相变与数值复核](03-thermal-numerics.pdf) | [LaTeX](03-thermal-numerics.tex) |

第一、二阶段及补充材料于 2026-12-24 修订。第三阶段保留 2026-12-23 编译稿。
本轮使用的计算记录截至 2026-12-22。研究结论以[主张台账 C04](../../docs/claims.md)为准，
后续验证见[投稿前复核](../../docs/roadmap.md#投稿前复核)。

## 怎么读

- **准备汇报**时先看第二阶段全文，再看第三阶段第 1、7、8、11 页。前者区分相界和局部变阶轨迹，后者展示定温验证和证据范围。
- **核算公式**时，补充材料首页的导读可以跳到对应节。第 3 节解释等能、搜索范围和局部失稳，第 4 节推导零场系数，第 8 节保留低温双根与端点的分辨率对照。原阶段 0–7 对应第 1–8 节。
- **回查出处**时，到[逐篇核读](../../literature/reading-list.md)、[理论笔记](../theory/README.md)或[运行记录](../../results/runs/)查原文、计算条件与误差。PDF 中的记录链接指向整理时的仓库快照。

## 本地编译

在项目根目录打开 PowerShell。以下命令只编译所选源文件，示例为第一阶段。
其他笔记只需更换 `$name`，无需文件扩展名。

```powershell
$name = '01-topic-and-literature'
$buildDir = Join-Path (Resolve-Path -LiteralPath 'manuscript/notes').Path 'build'
New-Item -ItemType Directory -Path $buildDir -Force | Out-Null
$env:PAR_GLOBAL_TEMP = $buildDir
$env:TEMP = $buildDir
$env:TMP = $buildDir
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -outdir=build "manuscript/notes/$name.tex"
```

- 使用 XeLaTeX、Fandol 字体和 Biber。让 `latexmk` 自动调用 Biber，手动运行 BibTeX 会导致引用丢失。
  临时目录设在项目内，以避开本机系统临时目录的权限问题。
- 编译结果是 `build/<文件名>.pdf`。先检查页码、引用、图表和日志，再将审阅通过的版本复制到源稿旁。
  索引指向源稿旁的 PDF，使用 Git LFS 保存。不要提交 `build/` 或把辅助文件留在笔记目录。
- 第一、二阶段、补充材料与[模板](template.tex)共用[排版样式](fttcnotes.sty)。修改样式后要逐份检查这三册。
  第三阶段沿用其独立排版，能单独编译。

## 更新约定

1. 文件用 ASCII 名称，按 `NN-topic.tex` 命名。中文题目放在 `\title` 和索引中。
2. 从模板起草前核对[引用库](../../literature/references.bib)与原文。用 `\cite` 引用，注明相应公式、图号或页码。明确模型是平衡有效体系、模拟器基态还是开放系统稳态。
3. 阶段笔记只整合已有推导与审计结果。汇总稿给出主要判断，补充材料保留推导，详细数值和误差表统一在数值复核稿查阅。
4. 按[协作规则](../../AGENTS.md)先供用户过目，确认后再编译新稿。已有 PDF 仅在用户明确要求时修订。保留原稿的版本历史。
