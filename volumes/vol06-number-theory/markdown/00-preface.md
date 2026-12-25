# 前言

> 数论最迷人也最考验功底之处，在于关于整数的最朴素问题往往必须动用完全不同的数学武器：素理想分解与高次互反律依赖代数结构与类域论，素数分布与间隔依赖复分析与筛法，丢番图方程的有限性依赖欧氏格与算术高度，而现代密码与张量复杂度又把几何数论推向有效算法与算术张量几何。作为《超级数学》第六卷，本书用六编 20 章将代数、解析、算法、几何数论、算术几何与张量渐近谱编织成一张可对照、可计算的知识网络。



### 一、全卷脉络与主要参考

- **第一编：代数、解析与算术几何基石（第 1–3 章）**：Dedekind 整环与局部域、素数定理与显式公式、椭圆曲线、模形式与 Langlands 纲领鸟瞰。参考 **J.S. Milne**、**K. Conrad** 与 **W. Stein**。
- **第二编：算法数论与欧氏格（第 4–6 章）**：数域算术与多项式分解算法、素性判定（AKS）与整数分解/离散对数，以及欧氏格、Minkowski 凸体定理与 LLL 约简。参考 **V. Shoup** 与 **O. Regev / C. Peikert**。
- **第三编：几何数论进阶与丢番图逼近（第 7–9 章）**：逐次极小、Siegel 引理与球填充界、二次型约化与 Hasse–Minkowski 局部整体原理，以及连分数、Roth、Schmidt 与 Baker 对数线性型。参考 **Aliev–Henk**、**P.L. Clark** 与 **Cohn–Elkies**。
- **第四编：类域论、筛法与自守迹公式（第 10–13 章）**：Adèle/Idèle 环与 Tate 学位论文、Dirichlet $L$-函数零点密度与矩、Brun/Selberg/大筛法与有界素数间隔，以及圆法与 Selberg/Kuznetsov 迹公式。参考 **Milne** 与 **Granville–Koukoulopoulos**。
- **第五编：算术几何前沿（第 14–16 章）**：Weil/Néron–Tate 高度与 Faltings 定理路线、模性提升与 BSD/Arakelov/Iwasawa 理论，以及 $p$-进 $L$-函数、$p$-进 Hodge 理论、类完美空间与 Shimura 簇。参考 **Chambert-Loir** 与 **P. Scholze**。
- **第六编：张量渐近谱与算术张量几何（第 17–20 章）**：Strassen 渐近谱、欧氏张量几何平均宽度定价、算术张量几何（ATG）的 Adèle 比较与斜率滤过，收束于 Schanuel/Vojta/abc 路线与 Lean 4 审计。参考 **Wigderson–Zuiddam** 等。

### 二、前置基础与阅读建议

- **需要什么基础**：第 1–6 章需初等数论、线性代数及环/域/Galois 基础（卷零第 4–6 章、卷四第 4、7、9 章）；解析章节用到复变留数与 Fourier 变换（卷三第 7–9 章）；第 10–20 章跨度较大，建议按底部专题路线分阶段研读，不必一次通读。
- **如何用好代码与习题**：算法与算术验算主要用 Python（`SymPy`/`NumPy`/`SciPy`），少量高性能与公理核验片段用 Rust 与 Lean 4；无须预先掌握全部语言。每章末附分层习题，完整解答收于《**超级数论·习题全解**》。
- **如何查阅工具附录**：**附录 A** 提供术语速查，**附录 B** 整理原典出处与跨卷接口，书末**名词索引**可直达正文首次定义处。



### 三、记号与约定

- **数域与类域论**：整数环 ${\mathcal{O}}_K$、判别式 $\operatorname{disc}(K)$、类群 $\operatorname{Cl}(K)$ 与类数 $h_K$；范数与迹 $\operatorname{N}_{K/{\mathbb{Q}}}, \operatorname{Tr}_{K/{\mathbb{Q}}}$；代数闭包 ${\overline{\mathbb{Q}}}$，Adèle 环 ${\mathbb{A}}_K$ 与 Idèle 类群 $C_K$，局部赋值 $v_{\mathfrak{p}}$ 与 Frobenius $\operatorname{Frob}_{\mathfrak{p}}$。
- **群、格与二次型**：矩阵群 $\mathrm{GL}, \mathrm{SL}, \mathrm{PGL}, \mathrm{PSL}, \mathrm{SO}, \mathrm{Sp}$，有限域 ${\mathbb{F}}_q$，Galois 群 $\operatorname{Gal}(L/K)$；格行列式 $\det(\Lambda)$、逐次极小 $\lambda_1\le\dots\le\lambda_n$、局部 Hilbert 符号 $(a,b)_v$。
- **解析、高度与张量**：定义等号 $\coloneqq$；复变量 $s=\sigma+it$，Dirichlet 与自守 $L$-函数 $L(s,\chi), L(E,s)$；Weil 与 Néron–Tate 高度 $h, \hat{h}$，Arakelov 算术度数 $\widehat{\deg}$；张量渐近谱 $\Delta(\mathcal{T})$、高斯平均宽度 $w_G$ 与复杂度类 $\mathsf{P}, \mathsf{BPP}, \operatorname{poly}$。
- **跨卷指引**：正文径记“卷三第 $X$ 章”“卷四第 $Y$ 章”等，接口明细见附录 B。

### 四、贯穿全卷的六大核心标本



| **标本** | **算术 / 张量对象** | **标志性现象** |
| --- | --- | --- |
| $x^3+x^2-2x+8$ | 非单生三次整数环 | 指标素数 $2\mid[{\mathcal{O}}_K:{\mathbb{Z}}[\alpha]]$ 与 ${\mathbb{F}}_2^3$ 分裂 |
| $561$ 与 $1729$ | Carmichael 伪素数 | 强伪素数陷阱与确定性 Miller–Rabin 破伪 |
| $E_8$ 与 $\Lambda_{24}$ | 偶幺模极值欧氏格 | Cohn–Elkies 球填充界与 Siegel 质量公式 |
| $D=-23,-163$ | 虚二次域与椭圆曲线 | 类数 $h(-23)=3$、Hilbert 类域与 BSD 数值验算 |
| 容许 $50$-元组 | 素数间隔与圆法 | 有界素数间隔 $H_1\le 246$ 与 Kloosterman 和 |
| $W$ 态与 $\langle 2,2,2\rangle$ | 三阶张量与 $abc$ 例子 | 张量渐近谱、斜率滤过与极值品质因子 |

### 五、与相邻分卷的衔接

  本卷以卷三（复分析）、卷四（代数与概形）为基础；向下第 4–6 章的算法数论与欧氏格直接支撑卷九的密码学、零知识证明与后量子格密码，第 17–20 章的张量渐近谱则与卷九第 20 章的矩阵乘法指数 $\omega$ 和算术电路复杂度形成双向呼应。

### 四套推荐阅读路线



| **读者定位** | **推荐路径** | **核心收获与可跳过内容** |
| --- | --- | --- |
| 代数与解析主干 | 第 1–2 章 $\to$ 第 10–13 章 | Dedekind 环与局部域、类域论与 Tate 论文、零点密度与筛法、圆法与迹公式（可略算法与张量） |
| 算术几何与 $p$-进 | 第 1、3 章 $\to$ 第 14–16 章 | 高度机器与 Faltings 定理、模性与 BSD/Arakelov/Iwasawa、$p$-进 $L$-函数与类完美空间 |
| 算法、密码与格 | 第 4–9 章（接卷九第 16、18–19 章） | HNF 与 LLL 分解、AKS 与整数分解、Minkowski 界与球填充、二次型与丢番图逼近 |
| 张量谱与 ATG 前沿 | 第 7、9、14 章 $\to$ 第 17–20 章 | Strassen 渐近谱、欧氏张量定价、Adèle 比较与斜率滤过、Vojta/abc 路线与 Lean 审计 |

> [!NOTE] 研习数论的三个核心追问
> 面对任意算术对象或猜想，建议先做三项追问：**(1) 局部–整体检验**：在 ${\mathbb{R}}$ 与全部 ${\mathbb{Q}}_p$ 上的局部信息（Hilbert 符号、Tamagawa 因子、Adèle 滤过）能否拼成整体解，障碍落在 Brauer–Manin、Tate–Shafarevich 群还是奇偶性？**(2) 有效性与增长检验**：所给的界是能算出上界的有效定理（Baker、LLL）还是非有效的存在性结论（Siegel、Roth）？**(3) 小标本实算**：先在 $D=-23$、导子 $11/37$ 曲线、$E_8$ 格或 $2\times 2\times 2$ 张量上用代码算清分歧与误差。
