# 《超级数学》（Super Math）六卷合订蓝本

> **以第一卷范畴论为元语言与结构内核，贯通分析、代数、几何、计算理论与计算数学的六卷本高密度现代数学与代码双修工程**  
> 瑞士网格双栏 LaTeX（XeLaTeX）+ 语义化 Markdown + 独立配套《习题全解》三轨同步输出

---

## 六卷总览与工程进度

| 卷次 | 书名 | 规格 | 核心职责 | 代码 / 形式化镜像 | 路径 | 当前状态 |
| :---: | :--- | :---: | :--- | :--- | :--- | :---: |
| **第一卷** | **《超级范畴论》**<br/>结构、计算与高阶综合 | 五编 18 章 | 全书元语言与结构内核（泛性质、三大支柱、单子/Kan 扩张、CCC/阿贝尔/Topos/幺半/丰富/算畴/纤维化/导出/模型/高阶范畴） | Haskell / TypeScript | [`volumes/vol1-category-theory/`](./volumes/vol1-category-theory/) | **已完成**（82 页 + 108 题全解） |
| **第二卷** | **《超级分析学》**<br/>正则性、对偶、算子与随机演化 | 六编 21 章 | 完备性/拓扑与非线性分析、测度/GMT 与 $L^p$ 插值、单/多复变与解析数论/现代调和、泛函/Fréchet/谱论/算子代数、ODE 动力系统/Sobolev/线性与非线性 PDE/微局部、概率/Markov-Lévy/鞅论/SDE 滤波控制与粗糙路径 | Python (NumPy / SciPy) | [`volumes/vol2-analysis/`](./volumes/vol2-analysis/) | **已完成**（101 页 + 126 题全解） |
| **第三卷** | **《超级代数学》**<br/>对称、分类、几何对偶与算术前沿 | 六编 20 章 | 高等/多重线代与 Clifford、有限/自由/几何群论与 $S_n$/模表示、环模/箭图/Stone 对偶与同调、Galois 与实闭域、交换/同调交换代数/数论/仿射与射影概形/平展上同调、李理论/约化代数群/量子群、同伦代数/椭圆曲线/Langlands/Gröbner 与 Lean 4 架构 | Lean 4 (+ SymPy) | [`volumes/vol3-algebra/`](./volumes/vol3-algebra/) | **已完成**（140 页 + 120 题全解） |
| **第四卷** | **《超级几何学》**<br/>流形、曲率、同伦与规范场 | 五编 20 章 | 光滑流形/外微积分/de Rham、Riemann/极小曲面/Ricci-MCF 流/Lorentz/度量几何 $\mathrm{CD}(K,N)$/现代辛拓扑与 Floer、代数拓扑/谱/有理同伦/低维拓扑与纽结、主丛/Yang–Mills/示性类/Spin-Dirac、Hodge/Morse/Kähler-Calabi–Yau/指标定理与计算几何/DEC/TDA | Python | [`volumes/vol4-geometry/`](./volumes/vol4-geometry/) | **已完成**（110 页 + 120 题全解） |
| **第五卷** | **《超级计算理论》**<br/>组合、逻辑、复杂度与现代密码 | 六编 20 章 | 生成函数与解析组合、极值/概率/加性组合/布尔函数 Fourier/性质检测/谱图扩图、网络流/拟阵/次模/近似/算法博弈机制设计与分布式共识、一阶逻辑/证明论/SMT/时序逻辑/可计算性、时间空间/描述/电路通信证明/细粒度与 FPT/$\#\mathrm{P}$/$\mathrm{VP}$/IP/PCP/量子信息与纠错、NTT/编码/密码基石与 MPC-ZK/LWE 与 FHE | Rust / Python | [`volumes/vol5-computation-theory/`](./volumes/vol5-computation-theory/) | 细目定稿 · 待开写 |
| **第六卷** | **《超级计算数学》**<br/>逼近、数值、优化与高维随机 | 五编 20 章 | 浮点/AD/LU-QR-SVD 与非线性求根/稀疏 Krylov-区域分解-多重网格-BEM-FMM/RandNLA 与张量、多项式与有理逼近/小波/RKHS/压缩感知、刚性 ODE-DAE-数值 SDE/辛积分/FDM-FVM-FEM-AMR-DG-谱方法/伴随法/高维积分 QMC-MLMC 与 UQ、凸分析-单纯形-SDP-SOS-MILP/一二阶分裂在线/非凸黎曼零阶/最优控制-老虎机-RL、高维集中与 RMT/MCMC-Langevin-VI/Sinkhorn OT 与扩散流匹配/统计推断与信息几何/极小极大下界与深度学习科学 ML 理论 | Python (JAX / SciPy) | [`volumes/vol6-computational-math/`](./volumes/vol6-computational-math/) | 细目定稿 · 待开写 |

---

## 全书统筹文档

- **[`PREFACE.md`](./PREFACE.md)**：统领全书的总前言——直白介绍这套书的缘起、六卷分工、体例安排与阅读建议（同步提供精装 LaTeX 排版源 [`shared/latex/preface.tex`](./shared/latex/preface.tex)）。
- **[`ROADMAP.md`](./ROADMAP.md)**：完备精装版全六卷 119 章完整编/章/节细目、跨卷依赖图（Mermaid）、定制四色教学卡规格与“卷一作核、后五卷调用”的深度完整撰写策略。
- **[`SOURCES.md`](./SOURCES.md)**：全六卷原典总库（每卷精选 10–14 部官方开放获取 OA 原典 + 传世出版标杆 + 代码镜像生态）。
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
│       ├── check_tex_log.py               # 通用 6 项 XeLaTeX 日志质量门禁
│       └── fix_tex_issues.py              # 通用 tikzcd/书签/代码注释静态修复器
└── volumes/
    ├── vol1-category-theory/              # 第一卷《超级范畴论》（已完成）
    ├── vol2-analysis/                     # 第二卷《超级分析学》（已完成）
    ├── vol3-algebra/                      # 第三卷《超级代数学》（已完成）
    ├── vol4-geometry/                     # 第四卷《超级几何学》（已完成）
    ├── vol5-computation-theory/           # 第五卷《超级计算理论》（骨架就绪）
    └── vol6-computational-math/           # 第六卷《超级计算数学》（骨架就绪）
```

---

## 快速构建

环境要求：已安装 `XeLaTeX`（MiKTeX / TeX Live，配 Noto CJK SC + LXGW WenKai + Libertinus 字体）与 `Python 3`。

```powershell
# 构建第一卷《超级范畴论》（主书 + 习题全解 + 6 项门禁 + Markdown 同步）
.\build.ps1 -Volume vol1

# 构建所有已具备 latex/main.tex 的卷（自动跳过未开写的骨架卷）
.\build.ps1 -Volume all

# 构建整本《超级数学》合订本（总封面 + 总前言 + 全部已完稿卷 + 配套习题全解，靠 PDF 书签跨卷导航）
.\build-book.ps1                  # 等价于 .\build.ps1 -Volume book
.\build-book.ps1 -SkipVolumeBuild # 复用现有分卷 PDF 快速合订
.\build-book.ps1 -IncludeSolutions # 将各卷习题全解合并进同一本《超级数学.pdf》（册内直达跳转）
.\build-book.ps1 -SingleColumn    # 输出单栏精读版合订本

# 输出单卷单栏精读版 PDF
.\build.ps1 -Volume vol1 -SingleColumn
```

## 在线阅读站点（VitePress + GitHub Pages）

仓库内置 [`site/`](./site/) 静态文档工程，由 [`site/scripts/sync-docs.mjs`](./site/scripts/sync-docs.mjs) 自动汇总全书统筹文档、六卷 `markdown/` 正文与成品 PDF（不向 Git 提交重复副本），推送 `main` 后由 [`.github/workflows/deploy-pages.yml`](./.github/workflows/deploy-pages.yml) 自动构建并发布至 GitHub Pages（`https://minsecrus.github.io/super-math/`）。

```powershell
cd site
npm install
npm run dev      # 自动汇总六卷 Markdown 并启动本地预览
npm run build    # 构建生产站点至 site/.vitepress/dist
```
