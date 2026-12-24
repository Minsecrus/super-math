# 前言

{}

 {}

>
    数论研究离散的整数、数域与算术簇如何同时受控于代数结构、复解析奇点与欧氏几何体积：同一张数域整数环 ${\mathcal{O}}_K$，在理想理论与类域论下显露素理想分解与阿贝尔扩张，在 $L$-函数与筛法下显露零点分布与素数间隔，在 Minkowski 嵌入与张量渐近谱下化为欧氏/算术几何并导向高度不等式与有效算法。本卷为 ADR-0001 十卷本架构之《超级数论》，共**六编 20 章**全部完稿，配齐 **120 道分层习题与独立《习题全解》**及 Python（SymPy / NumPy / SciPy）/ Rust / Lean 4 代码镜像。全卷原典出处与跨卷接口集中于附录 B。

### 一、六编蓝本与结构脉络

- **第一编：代数数论、解析数论与算术几何（第 1–3 章）**：综合 **J. S. Milne**、**K. Conrad**、**W. A. Stein** 与 **E. Frenkel**，贯通 Dedekind 整环与局部域、素数定理与显式公式、椭圆曲线、模形式与 Langlands 纲领鸟瞰。
- **第二编：算法数论与几何数论（第 4–6 章）**：依托 **V. Shoup**、**AKS**、**O. Regev** 与 **C. Peikert**，实现 Dedekind/Round 2、HNF 与 LLL 多项式分解，素性判定、分解与离散对数，以及欧氏格、Minkowski 与 Gauss/LLL 约简。
- **第三编：几何数论进阶与丢番图逼近（第 7–9 章）**：综合 **Aliev–Henk**、**P. L. Clark** 与 **Cohn–Elkies**，完成逐次极小、Siegel 引理与球填充界，二次型约化、Hasse–Minkowski 与 Siegel 质量公式，以及连分数、Roth、Schmidt 与 Baker 对数线性型。
- **第四编：代数与解析数论深水区（第 10–13 章）**：依托 **Milne CFT**、**Ford–Maynard** 与 **Granville–Koukoulopoulos–Matomäki**，深入局部/整体类域论与 Tate 论文、Dirichlet $L$-函数零点密度与临界线矩、Brun/Selberg/大筛法与 Maynard–Tao 有界素数间隔，以及圆法、Maass 谱分解与 Kuznetsov/Selberg 迹公式。
- **第五编：算术几何前沿（第 14–16 章）**：综合 **Milne EC**、**Chambert-Loir**、**Greenberg**、**Jacinto–Williams** 与 **Scholze**，贯通高度机器、Selmer 下降与 Faltings 定理，$R=\mathbb{T}$ 模性提升、BSD、Arakelov 与 Iwasawa 理论，以及 $p$-进 $L$-函数、Fontaine 周期环、类完美空间、钻石与 Shimura 簇。
- **第六编：张量渐近谱、欧氏与算术张量几何（第 17–20 章）**：依托 **Wigderson–Zuiddam**、**CVZ**、**Zuiddam** 与 **OpenAI Math** 系列预印本，构建 Strassen 渐近谱与连通性、欧氏 $\mathrm{CAT}(0)$ 平均宽度定价、算术张量几何（ATG）与 Adèle 比较，以及 Schanuel、Vojta、强 Bombieri–Lang、abc/弱 BSD 依赖链与 Lean 4 审计。

### 二、四色卡片与每章结构

1. **墨绿卡片（直观动机卡）**：以具体素数、分歧、格密度、椭圆曲线或低阶张量引入理论。
2. **藏青卡片（定义、定理与证明）**：主干定理均给完整证明；跨卷或前沿定理标示证明主干与接口去向。
3. **灰底卡片（多语言代码镜像）**：依主题采用 SymPy、NumPy/SciPy、`decimal`、Rust 与 Lean 4，全卷可执行脚本均经实跑核验。
4. **琥珀卡片（反例与边界陷阱）**：辨析指标素数、Carmichael 数、Selmer 反例、奇偶性障碍、Siegel 零点、$W$-态与规范漂移等陷阱。
5. **藏靛卡片（多维视角与跨卷贯通）**：显式连通代数、复分析、凸几何、密码学与形式化验证。
6. **分层习题与全解**：全卷 20 章每章 6 题（**[基础]** 、**[进阶]** 、**[挑战]** 、**[编程]** ），完整证明与代码独立成册《**超级数论·习题全解**》（120 题）。

### 三、记号与约定

- **数域与类域论**：整数环 ${\mathcal{O}}_K$、判别式 $\operatorname{disc}(K)$、类群 $\operatorname{Cl}(K)$ 与类数 $h_K$；范数与迹 $\operatorname{N}_{K/{\mathbb{Q}}}, \operatorname{Tr}_{K/{\mathbb{Q}}}$；代数闭包 ${\overline{\mathbb{Q}}}$，Adèle 环 ${\mathbb{A}}_K$ 与 Idèle 类群 $C_K$，局部赋值 $v_{\mathfrak{p}}$ 与 Frobenius $\operatorname{Frob}_{\mathfrak{p}}$。
- **群、格与二次型**：矩阵群 $\mathrm{GL}, \mathrm{SL}, \mathrm{PGL}, \mathrm{PSL}, \mathrm{SO}, \mathrm{Sp}$，有限域 ${\mathbb{F}}_q$，Galois 群 $\operatorname{Gal}(L/K)$；格行列式 $\det(\Lambda)$、逐次极小 $\lambda_1\le\dots\le\lambda_n$、局部 Hilbert 符号 $(a,b)_v$。
- **解析、算术与张量**：定义等号 $\coloneqq$；复变量 $s=\sigma+it$，Dirichlet/自守 $L$-函数 $L(s,\chi), L(E,s)$；Weil 与 Néron–Tate 高度 $h, \hat{h}$，Arakelov 算术度数 $\widehat{\deg}$；张量渐近谱 $\Delta(\mathcal{T})$、高斯平均宽度 $w_G$ 与复杂度类 $\mathsf{P}, \mathsf{BPP}, \operatorname{poly}$。
- **跨卷调用**：正文径记“卷三·第 $X$ 章”或“卷九·第 $X$ 章”等，明细见附录 B。

### 四、贯穿全卷的六大核心标本



| **标本** | **算术/张量对象** | **标志性现象** |
| --- | --- | --- |
| $x^3+x^2-2x+8$ | 非单生三次整数环 | 指标素数 $2\mid[{\mathcal{O}}_K:{\mathbb{Z}}[\alpha]]$ 与 ${\mathbb{F}}_2^3$ 分裂 |
| $561$ 与 $1729$ | Carmichael 合数 | 12 基确定性 Miller–Rabin 破伪 |
| $E_8$ 与 $\Lambda_{24}$ | 偶幺模极值欧氏格 | Cohn–Elkies 规划界与 Siegel 质量公式 |
| $D=-23,-163$ | 虚二次域与椭圆曲线 | $h(-23)=3$、Hilbert 类域、导子 $11/37/389$ BSD |
| 容许 $50$-元组 | 素数间隙与圆法 | Maynard–Tao $H_1\le 246$ 与 Kloosterman 统计 |
| $W$ 态与 $\langle 2,2,2\rangle$ | 三阶张量与 $abc$ 三元组 | 渐近谱容量、HN 斜率滤过与 $q>1.6$ 极值 |

### 五、版式与可复现验证

  本卷同步输出 **LaTeX 双栏/单栏矢量 PDF** 与 **Markdown 电子书**，全卷 20 章正文与 120 题解答全部通过 6 项排版门禁与代码核验（Python 环境使用仓库 `.venv`），术语词典、原典接口与 192 项英中索引均已完整对齐。

 {}

### 四套推荐阅读路线（覆盖全卷第 1–20 章）



| **读者定位** | **推荐路径** | **核心收获** |
| --- | --- | --- |
| 代数与解析主干 | 第 1–2 章 $\to$ 第 10–13 章 | Dedekind 整环与局部域、类域论与 Tate 论文、零点密度与筛法、圆法与自守迹公式 |
| 算术几何与 $p$-进 | 第 1、3 章 $\to$ 第 14–16 章 | 高度机器与 Faltings 定理、$R=\mathbb{T}$ 与 BSD/Arakelov/Iwasawa、$p$-进 $L$-函数、类完美空间与 Shimura 簇 |
| 算法、格与丢番图 | 第 4–9 章（接卷九·第 16、18–19 章） | HNF 与 LLL 分解、AKS 与 GNFS、Minkowski 第二定理与球填充、Hasse–Minkowski 与 Roth/Baker |
| 张量谱与 ATG 前沿 | 第 7、9、14 章 $\to$ 第 17–20 章 | Strassen 渐近谱与连通性、欧氏平均宽度定价、Adèle 比较与斜率滤过、Schanuel/Vojta 与 Lean 4 审计 |

> [!NOTE] 研习数论的三个核心追问
> 面对任意算术对象或前沿猜想，建议先做三项追问：**(1) 局部–整体检验**：结构在 ${\mathbb{R}}$ 与全部 ${\mathbb{Q}}_p$ 上的局部信息（Hilbert 符号、Tamagawa 因子、Adèle 滤过）能否拼成整体控制，障碍落在 Brauer–Manin、$\mathrm{III}$ 还是奇偶性？**(2) 有效性与标度检验**：界是有效的（Baker、LLL、Chabauty、截断 Vojta）还是非有效的（Siegel、Roth），判别式、高度或张量阶数如何增长？**(3) 小标本实证**：在 $D=-23$、导子 $11/37$ 曲线、$E_8$ 格或 $2\times 2\times 2$ 张量上用代码实算核对分歧、斜率与误差项。
