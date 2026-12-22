# 《超级数学》（Super Math）六卷本

> **以第一卷范畴论为元语言与结构内核，贯通分析、代数、几何、计算理论与计算数学的六卷本高密度现代数学与代码双修工程**
> 瑞士网格双栏 LaTeX（XeLaTeX）+ 语义化 Markdown + 独立配套《习题全解》三轨同步输出

---

## 阅读与下载

全书六卷共 119 章、714 道习题，建议先阅读[总前言](./PREFACE.md)了解六卷架构与阅读路线，再按专题进入对应分卷。

- [含全解合订本（超级数学_含习题全解.pdf）](./超级数学_含习题全解.pdf)：适合单文件内往返查阅，点击各章“本章习题”标题可直达对应章节全解，点击解答题号可返回主书原题。
- [主书合订本（超级数学.pdf）](./超级数学.pdf)与[习题全解合订本（超级数学_习题全解.pdf）](./超级数学_习题全解.pdf)：适合双屏对照阅读；下载后请保留文件名并置于同一目录，使用支持跨文件跳转的 PDF 阅读器即可互相直达。
- 各卷目录、正文与解答也可直接在各分卷 `markdown/` 目录或在线文档站中浏览。

## 六卷总览

| 卷次 | 书名 | 规格 | 核心职责 | 代码 / 形式化镜像 | 路径 | 当前状态 |
| :---: | :--- | :---: | :--- | :--- | :--- | :---: |
| **第一卷** | **《超级范畴论》**<br/>结构、计算与高阶综合 | 五编 18 章 | 全书元语言与结构内核（泛性质、三大支柱、单子/Kan 扩张、CCC/阿贝尔/Topos/幺半/马尔可夫/丰富/算畴/纤维化与下降/导出/dg/模型/高阶范畴与 $\infty$-Topos） | Haskell / TypeScript | [`volumes/vol1-category-theory/`](./volumes/vol1-category-theory/) | **已完成**（92 页 + 108 题全解） |
| **第二卷** | **《超级分析学》**<br/>正则性、对偶、算子与随机演化 | 六编 21 章 | 完备性/拓扑与非线性分析、测度/GMT 与 $L^p$ 插值、单/多复变与解析数论/LCA 调和与 Besov、泛函/Fréchet/谱论/算子代数、ODE 动力系统/Sobolev 与 $\Gamma$-收敛/线性与非线性 PDE/微局部、概率/Markov-Lévy/鞅论/SDE/Malliavin/SPDE 与粗糙路径 | Python (NumPy / SciPy) | [`volumes/vol2-analysis/`](./volumes/vol2-analysis/) | **已完成**（123 页 + 126 题全解） |
| **第三卷** | **《超级代数学》**<br/>对称、分类、几何对偶与算术前沿 | 六编 20 章 | 高等/多重线代与 Perron–Frobenius/Clifford、有限单群/自由/几何群论与 $S_n$/模表示、环模/丛代数/代数 $K$-理论与循环同调、Galois/微分 Galois 与实闭域、交换/同调交换/数论与分歧/概形与相交叠/平展上同调、李理论/不变量与 GIT/量子群、同伦与导出代数几何/椭圆曲线与 Iwasawa/Gröbner 与 LLL/Risch 及 Lean 4 架构 | Lean 4 (+ SymPy) | [`volumes/vol3-algebra/`](./volumes/vol3-algebra/) | **已完成**（161 页 + 120 题全解） |
| **第四卷** | **《超级几何学》**<br/>流形、曲率、同伦与规范场 | 五编 20 章 | 光滑流形/外微积分/次黎曼/de Rham、Riemann/对称空间与 Berger/Bochner/极小曲面/Ricci-Yamabe/Lorentz 奇点/凸与积分几何/现代辛与接触拓扑、代数拓扑/谱/手术与 $h$-原理/低维拓扑与 Heegaard Floer、主丛/Yang–Mills/Higgs/示性类/Spin-Dirac 与正质量定理、Hodge/谱几何/Morse/Kähler-Calabi–Yau/指标定理与计算几何/DEC/TDA | Python (NumPy / SciPy) | [`volumes/vol4-geometry/`](./volumes/vol4-geometry/) | **已完成**（128 页 + 120 题全解） |
| **第五卷** | **《超级计算理论》**<br/>组合、逻辑、复杂度与现代密码 | 六编 20 章 | 生成函数/LGV-RSK 与解析组合、极值/组合设计/超图与图子式/概率/加性组合/布尔 Fourier/性质检测/谱图与谱稀疏化、网络流/拟阵与 Tutte/近似/$k$-服务器/度量嵌入/流式/算法博弈与差分隐私、一阶逻辑/模型论/力迫法/证明论与逆向数学/时序与 Hoare 逻辑/递归论、时间空间并行/电路通信证明与代数化/W-层级/$\#\mathrm{P}$/$\mathrm{VP}$/Dinur PCP/$\mathrm{MIP}^*$/量子信息与容错、NTT/GNFS/率失真与网络编码/签名与认证加密/MPC-ZK-UC/LWE 与后量子全同态 | Rust / Python | [`volumes/vol5-computation-theory/`](./volumes/vol5-computation-theory/) | **已完成**（134 页 + 120 题全解） |
| **第六卷** | **《超级计算数学》**<br/>逼近、数值、优化与高维随机 | 五编 20 章 | 浮点混合精度/AD/LU-QR-SVD/矩阵函数与广义特征值/稀疏 Krylov-LSQR-区域分解-多重网格-BEM-FMM/RandNLA 与张量、多项式有理逼近/Smolyak/小波框架/RKHS/压缩感知、刚性 ODE-ETD-IMEX-数值 SDE/辛积分/FDM-FVM-WENO/混合 FEM-LBB-FEEC-MOR-DG-谱方法/伴随与层析反演/高维积分 QMC-MLMC 与 4D-Var UQ、凸分析-SOCP-SDP-SOS-MILP/一二阶分裂坐标下降/非凸 SQP-Clarke-DRO-黎曼/经典与 $H_\infty$ 控制-Kalman-LQG-RL、高维集中与 RMT-BBP-TW-自由概率/MCMC-PGM-AMP/OT 与扩散流匹配/经典非参数与因果统计-保形预测-FDR-信息几何/经验过程极小极大下界与 Transformer-GNN 深度学习理论 | Python (NumPy / SciPy) | [`volumes/vol6-computational-math/`](./volumes/vol6-computational-math/) | **已完成**（143 页 + 120 题全解） |

---

## 全书统筹文档

- **[`PREFACE.md`](./PREFACE.md)**：统领全书的总前言——介绍这套书的缘起、六卷分工、编写体例与阅读建议（同步提供精装 LaTeX 排版源 [`shared/latex/preface.tex`](./shared/latex/preface.tex)）。
- **[`ROADMAP.md`](./ROADMAP.md)**：完备精装版全六卷 119 章完整编/章/节细目、跨卷依赖图（Mermaid）、定制四色教学卡规格与“卷一作核、后五卷调用”的深度完整撰写策略。
- **[`SOURCES.md`](./SOURCES.md)**：全六卷原典总库（分卷开放获取原典 + 传世出版标杆 + 代码镜像生态）。
- **[`STYLE_GUIDE.md`](./STYLE_GUIDE.md)**：全六卷统一的 LaTeX 宏体系、5 种镜像语言代码环境、跨卷引用规范、6 项日志质量门禁与 Git 协作约定。

---

## 仓库目录结构

```text
super-math/
├── README.md                              # 全书总览与快速上手
├── PREFACE.md                             # 统领全书总前言（面向读者导读）
├── ROADMAP.md                             # 六卷完整知识点总纲与跨卷依赖图
├── SOURCES.md                             # 全六卷原典书单总库（OA 主干 + 出版标杆）
├── STYLE_GUIDE.md                         # 全六卷统一排版、记号、代码与质量门禁规范
├── build.ps1                              # 根目录统一构建脚本（支持 -Volume vol1..vol6 / all / book）
├── build-book.ps1                         # 整本《超级数学》合订构建脚本（主书 + 习题全解合订本）
├── .gitignore                             # 排除 LaTeX 中间件与大体积第三方原典 PDF
├── .gitattributes                         # 统一换行符与二进制文件策略
├── shared/
│   ├── latex/
│   │   ├── cover.tex                      # 全六卷合订本前卫极简总封面（含 cover.pdf）
│   │   ├── cover_solutions.tex            # 全六卷《习题全解》合订本总封面
│   │   ├── preface.tex                    # 全书总前言 LaTeX 排版源（含 preface.pdf）
│   │   ├── supermath-core.tex             # 全六卷共享瑞士网格双栏引擎 + 5 种代码高亮环境
│   │   └── macros-common.tex              # 全书共享数系与卷一范畴元语言基础宏
│   └── tools/
│       ├── build_book.py                  # 整本《超级数学》合订引擎（卷首编译 + 无损链接/书签合订）
│       ├── audit_series.py                # 校验六卷源文件、题解、索引和 PDF 跳转
│       ├── computation_md.py              # 卷五、卷六共用的 TeX 转 Markdown 引擎
│       ├── check_chapter.py               # 通用单章独立编译、6 项门禁与正文纯粹性检查器
│       ├── check_examples.py              # 逐段编译并运行卷五、卷六正文与全解中的程序
│       ├── check_tex_log.py               # 通用 6 项 XeLaTeX 日志质量门禁
│       └── fix_tex_issues.py              # 通用 tikzcd/书签/代码注释静态修复器
└── volumes/
    ├── vol1-category-theory/              # 第一卷《超级范畴论》（已完成）
    ├── vol2-analysis/                     # 第二卷《超级分析学》（已完成）
    ├── vol3-algebra/                      # 第三卷《超级代数学》（已完成）
    ├── vol4-geometry/                     # 第四卷《超级几何学》（已完成）
    ├── vol5-computation-theory/           # 第五卷《超级计算理论》（已完成）
    └── vol6-computational-math/           # 第六卷《超级计算数学》（已完成）
```

---

## 快速构建

环境要求：已安装 `XeLaTeX`（MiKTeX / TeX Live，配 Noto CJK SC + LXGW WenKai + Libertinus 字体）与 Python 3.11 或更新版本。合订与 PDF 审核依赖 PyMuPDF，卷五、卷六的示例另用 Rust 2021、NumPy、SciPy 和 JAX。仅构建书稿不执行示例。

```powershell
python -m pip install "pymupdf>=1.26"

# 构建第一卷《超级范畴论》（主书 + 习题全解 + 6 项门禁 + Markdown 同步）
.\build.ps1 -Volume vol1

# 构建全部六卷及配套册
.\build.ps1 -Volume all

# 构建整本《超级数学》合订本（总封面 + 总前言 + 全部六卷 + 配套习题全解，靠 PDF 书签跨卷导航）
.\build-book.ps1                  # 等价于 .\build.ps1 -Volume book
.\build-book.ps1 -SkipVolumeBuild # 复用现有分卷 PDF 快速合订
.\build-book.ps1 -IncludeSolutions # 另存《超级数学_含习题全解.pdf》，保留双册版
.\build-book.ps1 -TocOnly         # 仅输出总封面与各卷封面、目录《超级数学_封面与目录.pdf》
.\build-book.ps1 -SingleColumn    # 输出单栏精读版合订本

# 输出单卷单栏精读版 PDF
.\build.ps1 -Volume vol1 -SingleColumn
```

## 校验交叉引用与计算示例

修改正文时请先编辑各卷 `latex/chapters/` 中的 LaTeX 排版源，再运行对应分卷构建脚本以同步 Markdown；合订完成后可执行以下校验（源码检查核对题号、内部标签、术语锚点与跨卷章号，PDF 检查核对页数、书签、习题标题与解答跳转目标；示例检查会在本机编译并运行书稿代码，仅应用于已审阅源码）：

```powershell
python shared/tools/audit_series.py --text-only
python shared/tools/audit_series.py --combined 超级数学_含习题全解.pdf
python -m pip install numpy "scipy>=1.15"
python shared/tools/check_examples.py   # 需要 rustc，亦可按 --volume 5 或 6 分卷执行
```

## 在线阅读站点（VitePress + GitHub Pages）

仓库内置 [`site/`](./site/) 静态文档工程，由 [`site/scripts/sync-docs.mjs`](./site/scripts/sync-docs.mjs) 自动汇总全书统筹文档、六卷 `markdown/` 正文与成品 PDF（不向 Git 提交重复副本），推送 `main` 后由 [`.github/workflows/deploy-pages.yml`](./.github/workflows/deploy-pages.yml) 自动构建并发布至 GitHub Pages（`https://minsecrus.github.io/super-math/`）。

```powershell
cd site
npm ci
npm run dev      # 自动汇总六卷 Markdown 并启动本地预览
npm run build    # 生成生产站点并核对链接、公式、题解、术语和 PDF
```
