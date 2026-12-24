# 《超级数学》（Super Math）十卷本（配第零卷桥梁册）

> **以第一卷范畴论为元语言与结构内核，按 ADR-0001 v2 重排的高密度现代数学与代码双修工程**
> 瑞士网格双栏 LaTeX（XeLaTeX，`7pt / \linespread{1.14}`）+ 语义化 Markdown + 独立配套《习题全解》三轨同步输出

---

## 阅读与下载

<!-- SERIES_SUMMARY:START -->
当前全部 11 个分卷共规划 **209 章**（其中 10 个分卷已有完稿正文，已完稿 **166 章、996 道习题与完整解答**，余 **43 章**为 TODO 蓝图骨架），详见决策记录 [`docs/adr/0001-ten-volume-v2-and-compact-typography.md`](./docs/adr/0001-ten-volume-v2-and-compact-typography.md) 与[总前言](./PREFACE.md)。
<!-- SERIES_SUMMARY:END -->

- [含全解合订本（超级数学_含习题全解.pdf）](./超级数学_含习题全解.pdf)：适合单文件内往返查阅，点击各章“本章习题”标题可直达对应章节全解，点击解答题号可返回主书原题。
- [主书合订本（超级数学.pdf）](./超级数学.pdf)与[习题全解合订本（超级数学_习题全解.pdf）](./超级数学_习题全解.pdf)：适合双屏对照阅读；下载后请保留文件名并置于同一目录。
- 各卷目录、正文与解答也可直接在各分卷 `markdown/` 目录或在线文档站中浏览。

## 分卷总览

<!-- SERIES_TABLE:START -->
| 卷次 | 书名 | 章 / 题 | 核心职责 | 代码 / 形式化镜像 | 路径 | 当前状态 |
| :---: | :--- | :---: | :--- | :--- | :--- | :---: |
| **第零卷** | **《超级初等数学》** | 14 章 / 84 题 | 集合逻辑与归纳、计数图论、初等数论、多项式与不等式、具体线代、欧氏与射影几何、微积分、初等 ODE 与有限概率 | Python | [`volumes/vol00-elementary-math/`](./volumes/vol00-elementary-math/) | 桥梁册，已完稿 |
| **第一卷** | **《超级范畴论》** | 18 章 / 108 题 | 全书公共语言与结构内核：泛性质、米田、极限、伴随、单子、Kan 扩张、阿贝尔/Topos 与高阶范畴 | Haskell / TypeScript | [`volumes/vol01-category-theory/`](./volumes/vol01-category-theory/) | 已完稿 |
| **第二卷** | **《超级逻辑与数学基础》** | 16 章 / 96 题 | 一阶逻辑、证明论、SMT、Gödel、模型论、ZFC 与力迫法、描述集合论、序数分析、逆向数学、HoTT 与 Lean 4 元理论 | Python / Lean 4 | [`volumes/vol02-logic-foundations/`](./volumes/vol02-logic-foundations/) | 已完稿 |
| **第三卷** | **《超级分析学》** | 22 章 / 132 题 | 拓扑、测度与 GMT、复/调和分析、泛函谱论、动力系统、Sobolev、PDE 与微局部分析 | Python (NumPy / SciPy / JAX) | [`volumes/vol03-analysis/`](./volumes/vol03-analysis/) | 已完稿 |
| **第四卷** | **《超级代数学》** | 22 章 / 132 题 | 多重线性、群表示、环模同调、Galois 与实闭域、交换代数、概形、李理论、同伦代数、Gröbner 与 Lean 4 | Lean 4 / SymPy | [`volumes/vol04-algebra/`](./volumes/vol04-algebra/) | 已完稿 |
| **第五卷** | **《超级几何学》** | 22 章 / 132 题 | 光滑流形、黎曼几何、度量与辛拓扑、代数/低维拓扑、规范场、示性类、Hodge/Morse、Kähler、指标定理、Floer/Fukaya 与 NCG | Python (NumPy / SciPy) | [`volumes/vol05-geometry/`](./volumes/vol05-geometry/) | 已完稿 |
| **第六卷** | **《超级数论》** | 9/20 章 / 54 题 | 代数/解析数论、椭圆曲线与模形式、数域算法、素性/分解/DLP、格与球填充、二次型与丢番图逼近（待补类域论/筛法/圆法/算术张量几何） | Python / SymPy / Rust / Lean 4 | [`volumes/vol06-number-theory/`](./volumes/vol06-number-theory/) | 完稿 9/20（待扩写） |
| **第七卷** | **《超级概率统计》** | 6/19 章 / 36 题 | 测度概率、遍历与鞅论、Itô 与粗糙路径、高维集中与随机矩阵、统计推断与极小极大下界（待补大偏差/SPDE/SLE/因果/代数统计） | Python (NumPy / SciPy / JAX) | [`volumes/vol07-probability-statistics/`](./volumes/vol07-probability-statistics/) | 完稿 6/19（待扩写） |
| **第八卷** | **《超级数学物理》** | 0/19 章 / 0 题 | 规划分析力学、流体/弹性、严格量子与统计力学、QFT/CFT、规范场、TQFT 与同调镜像对称 | Python (SciPy / JAX) | [`volumes/vol08-mathematical-physics/`](./volumes/vol08-mathematical-physics/) | 骨架待写 |
| **第九卷** | **《超级计算理论》** | 20 章 / 120 题 | 解析组合、极值/概率/加性/谱图论、组合优化与博弈、自动机与可计算性、复杂度谱系、量子信息、NTT/编码/ZK/格密码与算术电路 | Rust / Python | [`volumes/vol09-computation-theory/`](./volumes/vol09-computation-theory/) | 已完稿 |
| **第十卷** | **《超级计算数学》** | 17 章 / 102 题 | 浮点与 AD、数值线代、逼近与小波、数值 PDE 与积分、凸/非凸流形优化、控制与 RL、MCMC、最优传输与深度学习理论 | Python (NumPy / SciPy / JAX) | [`volumes/vol10-computational-math/`](./volumes/vol10-computational-math/) | 已完稿 |
<!-- SERIES_TABLE:END -->

---

## 全书统筹文档

- **[`docs/adr/0001-ten-volume-v2-and-compact-typography.md`](./docs/adr/0001-ten-volume-v2-and-compact-typography.md)**：十卷本 v2 重排与 `7pt / 1.14` 紧凑双栏排版决策记录（ADR）。
- **[`PREFACE.md`](./PREFACE.md)**：统领全书的总前言（由 [`shared/series_preface.json`](./shared/series_preface.json) 与 [`shared/tools/sync_preface.py`](./shared/tools/sync_preface.py) 自动生成，同步输出精装 LaTeX 排版源 [`shared/latex/preface.tex`](./shared/latex/preface.tex) 及本页分卷总览表）。
- **[`ROADMAP.md`](./ROADMAP.md)**：由 [`shared/tools/sync_roadmap.py`](./shared/tools/sync_roadmap.py) 实时扫描各卷 `main.tex`、章节状态与 PDF 页数生成的全系列知识点蓝图与进度总表。
- **[`SOURCES.md`](./SOURCES.md)**：由 [`shared/tools/sync_sources.py`](./shared/tools/sync_sources.py) 汇总各卷 `sources/MANIFEST.md` 与 [`shared/series_sources.json`](./shared/series_sources.json) 生成的原典参考总库。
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
├── build.ps1                              # 统一构建脚本（支持 -Volume vol00..vol10 / all / book）
├── build-book.ps1                         # 整本《超级数学》合订构建脚本（自动同步前言与总览表）
├── shared/
│   ├── series_preface.json                # 总前言与分卷范围单一数据源
│   ├── series_sources.json                # 跨卷依赖边、出版标杆与代码镜像单一数据源
│   ├── latex/                             # 总封面、总前言、supermath-core.tex（7pt / 1.14）、macros-common.tex
│   └── tools/                             # sync_preface/roadmap/sources.py / build_book.py / audit_series.py / computation_md.py / check_*.py
└── volumes/
    ├── vol00-elementary-math/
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

# 构建整本《超级数学》合订本（自动跳过无完稿正文的分卷）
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

仓库内置 [`site/`](./site/) 静态文档工程，由 [`site/scripts/sync-docs.mjs`](./site/scripts/sync-docs.mjs) 自动汇总全书统筹文档、各卷 `markdown/` 正文与成品 PDF（不向 Git 提交重复副本），推送 `main` 后由 [`.github/workflows/deploy-pages.yml`](./.github/workflows/deploy-pages.yml) 自动构建并发布至 GitHub Pages（`https://minsecrus.github.io/super-math/`）。

```powershell
cd site
npm ci
npm run dev      # 自动汇总各卷 Markdown 并启动本地预览
npm run build    # 生成生产站点并核对链接、公式、题解、术语和 PDF
```
