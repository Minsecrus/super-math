# 前言

{}

 {}

>
    数论研究离散的整数、数域与算术簇如何同时受控于代数结构、复解析奇点与欧氏几何体积：同一张数域整数环 ${\mathcal{O}}_K$，在理想理论下显露唯一素理想分解与类群，在 Dedekind $\zeta$ 函数下显露零点与素数分布，在 Minkowski 嵌入下化为欧氏格并给出有效算法与球填充界。本卷为 ADR-0001 十卷本架构新增之《超级数论》，共规划**六编 20 章**；**当前第一至三编（第 1–9 章）已全部完稿**，配齐 **54 道分层习题与独立《习题全解》**及 Python（SymPy / NumPy / SciPy）/ Rust / Lean 4 代码镜像，**第四至六编（第 10–20 章）为规划 TODO 骨架**，将分阶段扩写。已完稿章节原典出处与跨卷接口集中于附录 B。

### 一、六编蓝本、当前进度与结构脉络

- **第一编：代数数论、解析数论与算术几何（第 1–3 章，已完稿）**：综合 **J. S. Milne**（*ANT*、*CFT*、*EC*、*MF*）、**Keith Conrad**、**William A. Stein** 与 **Edward Frenkel**，贯通 Dedekind 整环与局部域、素数定理/显式公式与 Dirichlet $L$-函数、椭圆曲线、模形式与 Langlands 纲领鸟瞰。
- **第二编：算法数论与几何数论（第 4–6 章，已完稿）**：依托 **Victor Shoup**（*NTB*）、**AKS**、**Oded Regev** 与 **Chris Peikert**，实现 Dedekind/Round 2、HNF、Landau–Mignotte 与 LLL 多项式分解，素性判定、分解与离散对数，以及欧氏格、Minkowski 与 Gauss/LLL 约简。
- **第三编：几何数论进阶与丢番图逼近（第 7–9 章，已完稿）**：综合 **Aliev–Henk**、**Pete L. Clark** 与 **Cohn–Elkies**，完成 Blichfeldt 原理、Minkowski 第二定理、Siegel 引理与球填充界，二元/高维二次型约化、Hasse–Minkowski 与 Siegel 质量公式，以及连分数、Roth、Schmidt 子空间与 Baker 对数线性型。
- **第四编：代数与解析数论深水区（第 10–13 章，骨架待写）**：规划涵盖类域论主干与 Adèle/Tate 论文、Dirichlet $L$-函数零点密度与矩、Brun/Selberg/大筛法与素数间隔，以及圆法、自守谱论与迹公式。
- **第五编：算术几何前沿（第 14–16 章，骨架待写）**：规划涵盖高度机器、Mordell–Weil 与 Faltings 定理路线、模性/BSD/Arakelov/Iwasawa，以及 $p$-进 Hodge、类完美空间与 Shimura 簇。
- **第六编：张量渐近谱、欧氏与算术张量几何（第 17–20 章，骨架待写）**：规划涵盖 Strassen 渐近谱、欧氏平均宽度定价、算术张量几何（ATG）及 Schanuel/Vojta/abc/弱 BSD 路线与 Lean 4 核验。

### 二、四色卡片与每章结构

1. **墨绿卡片（直观动机卡）**：以具体素数、数域分歧、格密度或丢番图方程引入后续理论。
2. **藏青卡片（定义、定理与证明）**：主干定理均给完整证明；跨章节的深刻结论明确陈述并标示“证明要点”或后续章节去向。
3. **灰底卡片（多语言代码镜像）**：依主题使用 SymPy、NumPy/SciPy、`decimal`、Rust 与 Lean 4，所有已完稿代码块均经实际运行核验。
4. **琥珀卡片（反例与边界陷阱）**：辨析常见误区（指标素数除数、Carmichael 伪素数、局部可解却整体无解、非有效逼近界、浮点 Gram–Schmidt 漂移）。
5. **藏靛卡片（多维视角与跨卷贯通）**：显式连通代数、复分析、凸几何与密码算法接口。
6. **分层习题与全解**：已完稿 9 章每章 6 题（**[基础]** 、**[进阶]** 、**[挑战]** 、**[编程]** ），完整解答独立成册《**超级数论·习题全解**》（54 题）。

### 三、记号与约定

- **数域与理想**：数域 $K/{\mathbb{Q}}$ 的整数环记为 ${\mathcal{O}}_K$，判别式记为 $\operatorname{disc}(K)$，类群与类数记为 $\operatorname{Cl}(K)$ 与 $h_K$；域范数与迹记为 $\operatorname{N}_{K/{\mathbb{Q}}}$ 与 $\operatorname{Tr}_{K/{\mathbb{Q}}}$；代数闭包记为 ${\overline{\mathbb{Q}}}$，Adèle 环记为 ${\mathbb{A}}$。
- **局部域与群**：素理想 ${\mathfrak{p}}$ 处赋值记为 $v_{\mathfrak{p}}$，补全记为 $K_{\mathfrak{p}}$，Frobenius 元记为 $\operatorname{Frob}_{\mathfrak{p}}$；矩阵群沿用 $\mathrm{GL}, \mathrm{SL}, \mathrm{PGL}, \mathrm{PSL}, \mathrm{SO}, \mathrm{Sp}$；有限域记为 ${\mathbb{F}}_q$，Galois 群记为 $\operatorname{Gal}(L/K)$。
- **格与二次型**：欧氏格 $\Lambda\subset{\mathbb{R}}^n$ 的行列式记为 $\det(\Lambda)$，逐次极小记为 $\lambda_1\le\dots\le\lambda_n$，中心体积与距离沿用 $\operatorname{Vol}, \dist$；二次型局部 Hilbert 符号记为 $(a,b)_v$。
- **解析与算法**：定义等号统一写作 $\coloneqq$；复变函数 $\zeta(s), L(s,\chi)$ 默认 $s=\sigma+it$；复杂度类记为 $\mathsf{P}, \mathsf{BPP}$ 与 $\operatorname{poly}$；概率与期望沿用 $\mathbb{P}, \mathbb{E}$。
- **跨卷调用**：调用他卷结论时正文径记“卷三·第 $X$ 章”或“卷九·第 $X$ 章”等，明细见附录 B。

### 四、贯穿已完稿编章的四大试水标本



| **标本** | **算术对象** | **标志性现象** |
| --- | --- | --- |
| $x^3+x^2-2x+8$ | 非单生三次整数环 | 指标素数 $2\mid[{\mathcal{O}}_K:{\mathbb{Z}}[\alpha]]$、Dedekind 判据与 ${\mathbb{F}}_2^3$ 分裂 |
| $561$ 与 $1729$ | Carmichael 合数 | 强伪素数检验与 12 基确定性 Miller–Rabin 破伪 |
| $E_8$ 与 $\Lambda_{24}$ | 偶幺模极值欧氏格 | Cohn–Elkies LP 逼近（$0.0629$ vs $0.0625$）与 Siegel 质量 |
| $D=-23$ 与 $-163$ | 虚二次判别式 | 约化二元型（$h(-23)=3$）、$h(-163)=1$ 与 $e^{\pi\sqrt{163}}$ |

### 五、版式与扩写状态

  本卷同步输出 **LaTeX 双栏/单栏矢量 PDF** 与 **Markdown 电子书**。第 1–9 章全部 SymPy/SciPy/Rust 代码均已实跑核验（Python 环境使用仓库 `.venv`）；第 10–20 章当前保留详细骨架以便按编扩写并同步更新附录 B 与索引。

 {}

### 三套推荐阅读路线（基于已完稿第 1–9 章）



| **读者定位** | **推荐路径** | **核心收获** |
| --- | --- | --- |
| 代数与解析主干 | 第 1–3 章 $\to$ 接续第 10–15 章骨架 | Dedekind 整环与局部域、素数定理与 $L$-函数、椭圆曲线与模形式、类域论与算术几何蓝图 |
| 算法与格密码 | 第 4–6 章 $\to$ 第 7 章（对接卷九·第 19 章） | HNF 与数域分解、Miller–Rabin 与 AKS、LLL 约简、Minkowski 第二定理与球填充界 |
| 二次型与丢番图 | 第 1、6 章 $\to$ 第 7–9 章 | 约化二元/高维型、Hilbert 互反律与 Hasse–Minkowski、Siegel 质量公式、连分数与 Roth/Baker |

> [!NOTE] 研习数论的三个核心追问
> 面对任意一个算术对象或数论命题，建议先做三项追问：**(1) 局部–整体检验**：方程或形式在 ${\mathbb{R}}$ 与全部 ${\mathbb{Q}}_p$ 上是否可解，局部信息能否拼成整体解（Hasse 原理何时成立、何时出现 Selmer 反例）？**(2) 有效性与大小检验**：界是有效的（Baker、LLL）还是非有效的（Roth、Siegel），指数中的判别式或高度如何增长？**(3) 小例子实证**：在 $D=-23$、小素数 $p=2,3,5$ 或低维格 $A_2, D_4, E_8$ 上用 SymPy/Rust 实算一遍，核对分歧、质量公式与误差项。
