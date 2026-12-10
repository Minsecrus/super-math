# 《超级数学》（Super Math）六卷合订蓝本

> **以第一卷范畴论为元语言与结构内核，贯通分析、代数、几何、计算理论与计算数学的六卷本高密度现代数学与代码双修工程**  
> 瑞士网格双栏 LaTeX（XeLaTeX）+ 语义化 Markdown + 独立配套《习题全解》三轨同步输出

---

## 六卷总览与工程进度

| 卷次 | 书名 | 定位与核心职责 | 代码 / 形式化镜像 | 路径 | 当前状态 |
| :---: | :--- | :--- | :--- | :--- | :---: |
| **第一卷** | **《超级范畴论》** | 全书元语言与结构内核（泛性质、三大支柱、单子/Kan 扩张、CCC/阿贝尔/Topos/幺半/丰富/纤维化/导出/模型/高阶范畴） | Haskell / TypeScript | [`volumes/vol1-category-theory/`](./volumes/vol1-category-theory/) | **已完成**（18 章 + 108 题全解） |
| **第二卷** | **《超级分析学》** | 集合拓扑地基、测度与 $L^p$、复分析与调和分析、泛函/谱论/算子代数、PDE/变分/微局部、概率/遍历/随机分析与粗糙路径 | Python / Julia | [`volumes/vol2-analysis/`](./volumes/vol2-analysis/) | 骨架就绪 · 待细化目录 |
| **第三卷** | **《超级代数学》** | 高等线代/多重线代/Clifford、有限群与表示、环模同调计算、Galois、交换代数/代数数论/概形、李理论/代数群/量子群、同伦与算术前沿 | Lean 4 (+ SymPy) | [`volumes/vol3-algebra/`](./volumes/vol3-algebra/) | 骨架就绪 · 待细化目录 |
| **第四卷** | **《超级几何学》** | 光滑流形与外微积分、Riemann/伪 Riemann/辛几何、代数拓扑骨架、纤维丛/规范场/示性类/Spin-Dirac、整体几何与计算几何拓扑 | Python / Julia | [`volumes/vol4-geometry/`](./volumes/vol4-geometry/) | 骨架就绪 · 待细化目录 |
| **第五卷** | **《超级计算理论》** | 计数与解析组合、极值/谱图论与概率方法、组合优化/拟阵/算法博弈、数理逻辑/可计算性、计算复杂度谱系、代数算法/编码/密码学 | Rust / Python | [`volumes/vol5-computation-theory/`](./volumes/vol5-computation-theory/) | 骨架就绪 · 待细化目录 |
| **第六卷** | **《超级计算数学》** | 误差/自动微分/数值线代、逼近与快速变换、数值 PDE 与辛几何积分、凸分析与现代优化、高维概率/采样/最优传输/统计信息极限 | Julia / Python (JAX) | [`volumes/vol6-computational-math/`](./volumes/vol6-computational-math/) | 骨架就绪 · 待细化目录 |

---

## 全书统筹文档

- **[`ROADMAP.md`](./ROADMAP.md)**：六卷完整知识点蓝图、跨卷依赖图（Mermaid）、5 处知识断层补齐说明与“卷一作核、后五卷调用”的 600–680 页合订策略。
- **[`SOURCES.md`](./SOURCES.md)**：全六卷原典总库（每卷精选 10–14 部官方开放获取 OA 原典 + 传世出版标杆 + 代码镜像生态）。
- **[`STYLE_GUIDE.md`](./STYLE_GUIDE.md)**：全六卷统一的 LaTeX 宏体系、6 种镜像语言代码环境、跨卷引用规范、6 项日志质量门禁与 Git 协作约定。

---

## 仓库目录结构

```text
super-math/
├── README.md                              # 全书总览与快速上手
├── ROADMAP.md                             # 六卷完整知识点总纲与跨卷依赖图
├── SOURCES.md                             # 全六卷原典书单总库（OA 主干 + 出版标杆）
├── STYLE_GUIDE.md                         # 全六卷统一排版、记号、代码与质量门禁规范
├── build.ps1                              # 根目录统一构建脚本（支持 -Volume vol1..vol6 / all）
├── .gitignore                             # 排除 LaTeX 中间件与大体积第三方原典 PDF
├── .gitattributes                         # 统一换行符与二进制文件策略
├── shared/
│   ├── latex/
│   │   ├── supermath-core.tex             # 全六卷共享瑞士网格双栏引擎 + 6 种代码高亮环境
│   │   └── macros-common.tex              # 全书共享数系与卷一范畴元语言基础宏
│   └── tools/
│       ├── check_tex_log.py               # 通用 6 项 XeLaTeX 日志质量门禁
│       └── fix_tex_issues.py              # 通用 tikzcd/书签/代码注释静态修复器
└── volumes/
    ├── vol1-category-theory/              # 第一卷《超级范畴论》（已完成）
    ├── vol2-analysis/                     # 第二卷《超级分析学》（骨架就绪）
    ├── vol3-algebra/                      # 第三卷《超级代数学》（骨架就绪）
    ├── vol4-geometry/                     # 第四卷《超级几何学》（骨架就绪）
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

# 输出单栏精读版 PDF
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
