# 《超级数学》（Super Math）十卷本

> **以第一卷范畴论为元语言与结构内核，按 ADR-0001 重排的十卷本高密度现代数学与代码双修工程**
> 瑞士网格双栏 LaTeX（XeLaTeX，`7pt / \linespread{1.14}`）+ 语义化 Markdown + 独立配套《习题全解》三轨同步输出

---

## 阅读与下载

当前已完成既有六卷全部 119 章内容的无损重组迁入（共 9 个非空分卷、**123 章、714 道习题与完整解答**），详见决策记录 [`docs/adr/0001-ten-volume-v2-and-compact-typography.md`](./docs/adr/0001-ten-volume-v2-and-compact-typography.md) 与[总前言](./PREFACE.md)。

- [含全解合订本（超级数学_含习题全解.pdf）](./超级数学_含习题全解.pdf)：适合单文件内往返查阅，点击各章“本章习题”标题可直达对应章节全解，点击解答题号可返回主书原题。
- [主书合订本（超级数学.pdf）](./超级数学.pdf)与[习题全解合订本（超级数学_习题全解.pdf）](./超级数学_习题全解.pdf)：适合双屏对照阅读；下载后请保留文件名并置于同一目录。
- 各卷目录、正文与解答也可直接在各分卷 `markdown/` 目录或在线文档站中浏览。

## 十卷总览

| 卷次 | 书名 | 已迁入章/题 | 核心职责 | 代码 / 形式化镜像 | 路径 | 当前状态 |
| :---: | :--- | :---: | :--- | :--- | :--- | :---: |
| **第一卷** | **《超级范畴论》** | 18 章 / 108 题 | 全书元语言与结构内核 | Haskell / TypeScript | [`volumes/vol01-category-theory/`](./volumes/vol01-category-theory/) | 已迁入 |
| **第二卷** | **《超级逻辑与数学基础》** | 1 章 / 6 题 | 一阶逻辑、证明论、SMT 与 Gödel（待补模型/集合/力迫/逆向数学/HoTT） | Python / Lean 4 | [`volumes/vol02-logic-foundations/`](./volumes/vol02-logic-foundations/) | 迁移完成，待扩写 |
| **第三卷** | **《超级分析学》** | 18 章 / 108 题 | 拓扑、测度与 GMT、复/调和分析、泛函谱论、动力系统、Sobolev、PDE 与微局部 | Python (NumPy / SciPy / JAX) | [`volumes/vol03-analysis/`](./volumes/vol03-analysis/) | 已迁入 |
| **第四卷** | **《超级代数学》** | 18 章 / 107 题 | 多重线性、群表示、环模同调、Galois 与实闭域、交换代数、概形、李理论、同伦代数、Gröbner 与 Lean 4 | Lean 4 (+ SymPy) | [`volumes/vol04-algebra/`](./volumes/vol04-algebra/) | 已迁入（Ch.17 待补 1 题） |
| **第五卷** | **《超级几何学》** | 20 章 / 120 题 | 光滑流形、黎曼几何、度量与辛拓扑、代数/低维拓扑、规范场、示性类、Hodge/Morse、Kähler、指标定理与 DEC/TDA | Python (NumPy / SciPy) | [`volumes/vol05-geometry/`](./volumes/vol05-geometry/) | 已迁入 |
| **第六卷** | **《超级数论》** | 6 章 / 22 题 | 代数/解析数论、椭圆曲线与模形式、数域算法、素性/分解/DLP 与格几何（待补筛法/圆法/自守谱/算术张量几何） | Python / SymPy / Rust | [`volumes/vol06-number-theory/`](./volumes/vol06-number-theory/) | 迁移完成，待扩写 |
| **第七卷** | **《超级概率统计》** | 6 章 / 36 题 | 测度概率、遍历与鞅论、Itô 与粗糙路径、高维集中与随机矩阵、统计推断、信息几何与极小极大下界 | Python (NumPy / SciPy / JAX) | [`volumes/vol07-probability-statistics/`](./volumes/vol07-probability-statistics/) | 迁移完成，待扩写 |
| **第八卷** | **《超级数学物理》** | 0 章 / 0 题 | 分析力学、流体力学、统计力学、量子多体、规范场与拓扑相 | Python | [`volumes/vol08-mathematical-physics/`](./volumes/vol08-mathematical-physics/) | 空卷骨架 |
| **第九卷** | **《超级计算理论》** | 19 章 / 105 题 | 解析组合、极值/概率/加性/谱图论、组合优化与博弈、自动机与可计算性、复杂度谱系、量子信息、NTT/编码/ZK/格密码 | Rust / Python | [`volumes/vol09-computation-theory/`](./volumes/vol09-computation-theory/) | 已迁入（Ch.16/19 待补题） |
| **第十卷** | **《超级计算数学》** | 17 章 / 102 题 | 浮点与 AD、数值线代、逼近与小波、数值 PDE 与积分、凸/非凸流形优化、控制与 RL、MCMC、最优传输与深度学习理论 | Python (NumPy / SciPy / JAX) | [`volumes/vol10-computational-math/`](./volumes/vol10-computational-math/) | 已迁入 |

---

## 全书统筹文档

- **[`docs/adr/0001-ten-volume-v2-and-compact-typography.md`](./docs/adr/0001-ten-volume-v2-and-compact-typography.md)**：十卷本 v2 重排与 `7pt / 1.14` 紧凑双栏排版决策记录（ADR）。
- **[`PREFACE.md`](./PREFACE.md)**：统领全书的总前言（同步提供精装 LaTeX 排版源 [`shared/latex/preface.tex`](./shared/latex/preface.tex)）。
- **[`ROADMAP.md`](./ROADMAP.md)**：原六卷 119 章细目基线。
- **[`SOURCES.md`](./SOURCES.md)**：全书原典总库。
- **[`STYLE_GUIDE.md`](./STYLE_GUIDE.md)**：统一 LaTeX 宏体系、5 种镜像语言代码环境、跨卷引用规范与 6 项日志质量门禁。

---

## 仓库目录结构

```text
super-math/
├── README.md
├── PREFACE.md
├── ROADMAP.md
├── SOURCES.md
├── STYLE_GUIDE.md
├── docs/adr/0001-ten-volume-v2-and-compact-typography.md
├── build.ps1                              # 统一构建脚本（支持 -Volume vol01..vol10 / all / book）
├── build-book.ps1                         # 整本《超级数学》合订构建脚本
├── shared/
│   ├── latex/                             # 总封面、总前言、supermath-core.tex（7pt / 1.14）、macros-common.tex
│   └── tools/                             # build_book.py / audit_series.py / computation_md.py / check_*.py
└── volumes/
    ├── vol01-category-theory/
    ├── vol02-logic-foundations/
    ├── vol03-analysis/
    ├── vol04-algebra/
    ├── vol05-geometry/
    ├── vol06-number-theory/
    ├── vol07-probability-statistics/
    ├── vol08-mathematical-physics/
    ├── vol09-computation-theory/
    └── vol10-computational-math/
```

---

## 快速构建

环境要求：已安装 `XeLaTeX`（MiKTeX / TeX Live，配 Noto CJK SC + LXGW WenKai + Libertinus 字体）与 Python 3.11 或更新版本。合订与 PDF 审核依赖 PyMuPDF。

```powershell
python -m pip install "pymupdf>=1.26"

# 构建单卷（例如第六卷《超级数论》）
.\build.ps1 -Volume vol06

# 构建全部非空分卷及配套册
.\build.ps1 -Volume all

# 构建整本《超级数学》合订本（自动跳过空卷 vol08）
.\build-book.ps1
.\build-book.ps1 -SkipVolumeBuild
.\build-book.ps1 -IncludeSolutions
.\build-book.ps1 -TocOnly
.\build-book.ps1 -SingleColumn
```

## 校验交叉引用与计算示例

```powershell
python shared/tools/audit_series.py --text-only
python shared/tools/audit_series.py --combined 超级数学_含习题全解.pdf
python shared/tools/check_examples.py --volume 9
python shared/tools/check_examples.py --volume 10
```

## 在线阅读站点（VitePress + GitHub Pages）

仓库内置 [`site/`](./site/) 静态文档工程，由 [`site/scripts/sync-docs.mjs`](./site/scripts/sync-docs.mjs) 自动汇总全书统筹文档、六卷 `markdown/` 正文与成品 PDF（不向 Git 提交重复副本），推送 `main` 后由 [`.github/workflows/deploy-pages.yml`](./.github/workflows/deploy-pages.yml) 自动构建并发布至 GitHub Pages（`https://minsecrus.github.io/super-math/`）。

```powershell
cd site
npm ci
npm run dev      # 自动汇总六卷 Markdown 并启动本地预览
npm run build    # 生成生产站点并核对链接、公式、题解、术语和 PDF
```
