# 第一卷《超级范畴论：结构、计算与高阶综合》

> **Super Category Theory: Structure, Computation, and Higher Synthesis**  
> 《超级数学》全书元语言与结构内核 · 已完成（五编 18 章 + 附录 A/B + 索引 + 108 题全解）

本卷为《超级数学》十卷本的第一卷，以 **13 部官方开放获取（Open Access）范畴论经典原著与权威讲义** 为直接蓝本（清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)），并共享仓库根目录 [`shared/latex/supermath-core.tex`](../../shared/latex/supermath-core.tex) 与 [`shared/latex/macros-common.tex`](../../shared/latex/macros-common.tex) 排版核。

## 目录结构

```text
volumes/vol01-category-theory/
├── 超级范畴论.pdf              # 主书矢量 PDF（五编 18 章 + 附录 A/B + 名词索引）
├── 超级范畴论_习题全解.pdf     # 独立配套册矢量 PDF（第 1–18 章全 108 题完整证明与代码）
├── build.ps1                   # 本卷独立构建脚本（也可在仓库根目录运行 .\build.ps1 -Volume vol01）
├── README.md                   # 本说明文件
├── latex/                      # main.tex / solutions.tex / preamble.tex / chapters/
├── markdown/                   # 同步生成的完整 Markdown 电子书（入口 SUMMARY.md）
├── sources/                    # 本地归档的 OA 原典 PDF（gitignored，见 MANIFEST.md）
├── sources_txt/                # 原典提取文本索引（保留 INDEX.md）
└── tools/                      # 本卷专用脚本（tex_to_md.py / polish_and_index.py / unify_terms.py）
```

## 构建与阅读

- **阅读 PDF**：直接打开本目录下的 `超级范畴论.pdf` 与 `超级范畴论_习题全解.pdf`。
- **阅读 Markdown**：打开 [`markdown/SUMMARY.md`](./markdown/SUMMARY.md)。
- **重新构建**：在仓库根目录运行 `.\build.ps1 -Volume vol01`，或在本目录运行 `.\build.ps1`。
