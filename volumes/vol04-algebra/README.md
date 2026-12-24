# 第四卷《超级代数学：对称、分类、几何对偶与算术前沿》

> **Super Algebra: Symmetry, Classification, Geometric Duality, and Arithmetic Frontiers**  
> 规格：**七编 22 章**（全卷完稿，含 132 道习题及全解；原代数数论、椭圆曲线/模形式与数域算法已按 ADR-0001 迁入卷六《超级数论》） · 镜像语言：**Lean 4 (+ Python / SymPy)**（`Mathlib` 类型类形式化 + Gröbner 基算法） · 状态：**全卷完稿**

## 前言与定制教学组件
- 代数学原著蓝本与结构骨架；环含幺与左右模约定；三套阅读路线。
- **定制四色卡片**：三大试水模型对照卡 / 完整分类不变量账本 / 上同调障碍诊断卡 / Lean 4 + SymPy 镜像。
- **三大试水宇宙**：$\mathbb{Z}/\mathbb{Q}(\sqrt{d})$、$k[x_1,\dots,x_n]$、$M_n(k)/\mathrm{GL}_n(k)$。

## 完整编章细目

### 第一编 线性骨架、群论与表示论
- **第 1 章 高等线性与多重线性代数**：1.1 不变子空间、有理标准型与 Jordan 标准型（与卷三 Ch.5 PID 模结构互证）；1.2 双线性型、二次型分类与 Witt 群结构；1.3 张量代数、对称代数、外代数与 Clifford 代数（调用卷一 Ch.2 张量泛性质）；1.4 形式化镜像：Lean 4 中的 `LinearMap`、`TensorProduct` 与 `CliffordAlgebra` 类型类 · 本章习题。
- **第 2 章 有限群、自由群与组合/几何群论**：2.1 群作用、轨道-稳定子定理、Burnside 引理与 Sylow 三大定理及低阶单群判定；2.2 正规列、Jordan–Hölder 合成列、可解群、幂零群与群扩张（半直积）；2.3 无限群基石：自由群、群展示 $\langle S\mid R\rangle$、自由融积 $G_1 *_H G_2$ 与 HNN 扩张（直供卷四 Ch.9 Seifert–van Kampen）及几何群论导引（Cayley 图、拟等距、Gromov 双曲群与 Bass–Serre 树作用）；2.4 形式化与符号镜像：Lean 4 `Sylow` 证明骨架、SymPy 置换群合成列与自由群字约简 · 本章习题。
- **第 3 章 有限群表示、对称群与模表示导引**：3.1 群代数 $k[G]$、Maschke 完全可约定理、Schur 引理、特征标正交关系与特征标表构造；3.2 诱导表示与 Frobenius 互反律（调用卷一 Ch.8 Kan 扩张伴随）；3.3 对称群 $S_n$ 表示（分拆、Young 表、Specht 模、钩长公式与 Schur–Weyl 对偶）及特征 $p \mid |G|$ 模表示论与块理论掠影；3.4 形式化与符号镜像：特征标表自动构造、$S_4/S_5$ Young 不可约分解（SymPy + Lean 4）· 本章习题。

### 第二编 环论、模论、箭图表示与同调代数
- **第 4 章 结合环结构、箭图表示与格论对偶**：4.1 素/极大理想、因子分解阶梯（ED $\subset$ PID $\subset$ UFD）、Jacobson 根与非交换 Nakayama 前奏；4.2 半单环、Artin–Wedderburn 结构定理、中心单代数/Brauer 群，以及路代数 $kQ$、箭图表示（Quiver Representations）与 Gabriel 的 ADE 有限表示型分类定理；4.3 格论、分配格 Birkhoff 表示与布尔代数 Stone 对偶（与卷二 Gelfand 对偶、卷三 $\mathrm{Spec}$ 对偶构成三大对偶）；4.4 形式化与符号镜像：Lean 4 非交换环/四元数实例与 $A_3$ 箭图不可分解表示验证 · 本章习题。
- **第 5 章 模论与同调计算引擎**：5.1 PID 上有限生成模结构定理（不变因子与初等因子对偶）；5.2 投射模、内射模与平坦模的等价判准（Baer 判准与 Lazard 视角）；5.3 调用卷一 Ch.10 阿贝尔框架：$\mathrm{Tor}_n^R$ 与 $\mathrm{Ext}_R^n$ 的显式投射分解速算；5.4 形式化镜像：Lean 4 `Module` / `Projective` 定义与 Smith 标准型分解脚本 · 本章习题。
- **第 6 章 群上同调、Hochschild 上同调与谱序列**：6.1 群上同调 $H^n(G, M)$、Bar 分解与 $H^1$（导子）/ $H^2$（群扩张分类）；6.2 结合代数的 Hochschild（上）同调 $HH_n(A), HH^n(A)$ 与形变障碍；6.3 谱序列计算简明工具箱（Lyndon–Hochschild–Serre 谱序列算例）；6.4 符号与形式化镜像：有限群 $H^2$ 2-上循环求解与 Lean 4 群上同调接口 · 本章习题。

### 第三编 域扩张、Galois 理论与实代数基础
- **第 7 章 域扩张、有限域与 Galois 基本定理**：7.1 代数扩张、超越扩张（超越次数）与分裂域；7.2 可分扩张、正规扩张与 Galois 基本定理（子域格 $\leftrightarrow$ 子群格反序同构）；7.3 有限域 $\mathbb{F}_{p^n}$ 的存在唯一性、Frobenius 自同构与分圆扩张；7.4 形式化与符号镜像：Lean 4 `IntermediateField` Galois 对应与有限域多项式分解 · 本章习题。
- **第 8 章 根式可解、Kummer 理论、射有限群与实闭域**：8.1 尺规作图、五次方程根式不可解与可解 Galois 群；8.2 Hilbert 定理 90、Kummer 扩张（特征 0）与 Artin–Schreier 扩张（特征 $p$）；8.3 无限 Galois 扩张、Krull 拓扑与射有限群，以及 Artin–Schreier 实闭域（RCF）、Hilbert 第 17 问题（平方和 SOS）与实 Positivstellensatz（直连卷五 Ch.10 Tarski 可判定性与卷六 Ch.11 SDP）；8.4 符号与形式化镜像：低次多项式 Galois 群判别式、$p$-进射有限极限与实多项式 SOS 分解检验 · 本章习题。

### 第四编 交换代数与现代代数几何
- **第 9 章 交换代数核心：局部化、准素分解与维数理论**：9.1 局部化、Nakayama 引理与 Noether 环的 Lasker–Noether 准素分解；9.2 整扩张、Going-Up/Down、Noether 正规化与 Hilbert 零点定理；9.3 Krull 维数理论、$I$-进完备化、Artin–Rees 引理与 Hilbert–Samuel 重数；9.4 形式化镜像：Lean 4 `Localization` 与 Hilbert 基定理骨架 · 本章习题。
- **第 10 章 同调交换代数：正则序列、深度与 Cohen–Macaulay 环**：10.1 正则序列、Koszul 复形及其正合性判准（为 Ch.16 Koszul 对偶筑基）；10.2 深度（Depth）、整体/投射维数、Auslander–Buchsbaum 公式与正则局部环的 Auslander–Buchsbaum–Serre 同调刻画；10.3 Cohen–Macaulay 环、局部上同调与 Gorenstein 环/对偶化模导引（直连 Ch.12 Serre 对偶）；10.4 符号与形式化镜像：SymPy/Lean 4 构造多项式环 Koszul 复形并验证深度与正则序列 · 本章习题。
- （原 Dedekind 整环、局部域与代数数论章已按 ADR-0001 迁入卷六《超级数论》第 1 章。）
- **第 11 章 概形理论：仿射与射影概形、除子与双有理几何**：11.1 素谱 $\mathrm{Spec}(R)$、Zariski 拓扑、局部环空间与仿射/一般概形（调用卷一 Ch.11 层语言与 Ch.16 纤维化/下降视角）；11.2 分次环与射影概形 $\mathrm{Proj}(S)$、扭转层 $\mathcal{O}(n)$、Hilbert 多项式、Bézout 定理与 Grassmannian/Plücker 嵌入；11.3 概形纤维积、准凝聚层 $\widetilde{M}$、Weil/Cartier 除子、Picard 群与吹胀（Blow-up）/曲面双有理几何初探；11.4 形式化镜像：Lean 4 `PrimeSpectrum` 仿射概形结构层与 SymPy 射影簇交点计数 · 本章习题。
- **第 12 章 层上同调、平展上同调与代数曲线**：12.1 凝聚层 Čech 上同调、Serre 消失定理与 Serre 对偶（衔 Ch.10 Gorenstein 对偶化层）；12.2 光滑与平展态射、代数曲线 Riemann–Roch 定理与 Hurwitz 亏格公式（直供卷九·第 17 章代数几何码）；12.3 Grothendieck 平展拓扑（调用卷一 Ch.11 Topos）、$\ell$-进平展上同调 $H^i_{\text{ét}}(X,\mathbb{Q}_\ell)$ 与有限域代数簇的 Weil 猜想；12.4 符号镜像：代数曲线亏格、Riemann–Roch 维数与有限域点计数 Zeta 函数有理性实测（Python / SymPy）· 本章习题。

### 第五编 李理论、约化代数群与量子对称
- **第 13 章 李代数结构、Coxeter 群与 Dynkin 图分类**：13.1 幂零与可解李代数、Engel 定理、Lie 定理与 Levi 分解；13.2 Killing 型、Cartan 判准与复半单李代数的完全可约性（Weyl 定理）；13.3 Cartan 子代数、抽象根系、Coxeter/Weyl 群与 $A_n, B_n, C_n, D_n, E_{6,7,8}, F_4, G_2$ 分类；13.4 符号镜像：Cartan 矩阵生成正根系与 Weyl 反射轨道计算（Python / SymPy）· 本章习题。
- **第 14 章 李群、泛包络代数与最高权表示**：14.1 李群、指数映射、Baker–Campbell–Hausdorff（BCH）公式与 Lie 对应；14.2 泛包络代数 $U(\mathfrak{g})$、Poincaré–Birkhoff–Witt（PBW）定理与 Verma 模；14.3 最高权分类定理、紧李群极大环面、Weyl 特征标公式、Peter–Weyl 定理与 Borel–Weil–Bott 几何表示论掠影；14.4 符号镜像：Freudenthal 重数公式与 $\mathfrak{sl}_3(\mathbb{C})$ 权图计算（Python / SymPy）· 本章习题。
- **第 15 章 约化代数群、Hopf 代数、Hecke 代数与量子群**：15.1 仿射代数群作为可表群函子与坐标 Hopf 代数（调用卷一 Ch.4/12）、Borel/抛物子群与约化群 Bruhat 分解；15.2 Hopf 代数公理、对极（Antipode）与双代数对偶；15.3 辫群、Iwahori–Hecke 代数、量子包络代数 $U_q(\mathfrak{g})$、准三角 $R$-矩阵与 Yang–Baxter 方程（直连卷一 Ch.12 辫幺半范畴与卷五 Ch.13 Jones 纽结不变量）；15.4 符号镜像：$U_q(\mathfrak{sl}_2)$ $R$-矩阵验证 Yang–Baxter 恒等式与 $\mathrm{GL}_n$ Bruhat 分解实测（SymPy）· 本章习题。

### 第六编 同伦代数、计算代数与形式化前沿
- **第 16 章 同伦代数：DGA、Koszul 对偶与 André–Quillen 同调**：16.1 调用卷一 Ch.17 导出与模型框架：微分分次代数（DGA）与导出张量积（直连卷五 Ch.11 有理同伦论）；16.2 二次代数、Bar–Cobar 伴随与 Koszul 对偶（外代数 $\leftrightarrow$ 对称代数，呼应卷一 Ch.14 算畴 Operads 与 Ch.10）；16.3 单纯交换环、余切复形与 André–Quillen 同调导引；16.4 形式化镜像：分次复形微分验证与 Koszul 复形正合性检查（Lean 4 / SymPy）· 本章习题。
- （原椭圆曲线、模形式与 Langlands 纲领章已按 ADR-0001 迁入卷六《超级数论》第 3 章。）
- **第 17 章 计算代数：Gröbner 基、实半代数与数域算法**：17.1 单项式序、多元多项式除法与 Hilbert 理想成员问题；17.2 Gröbner 基、S-多项式、Buchberger 终止算法、消元定理与柱形代数分解（CAD）掠影；17.3 代数数域基础算法（整基、范数、理想分解与多项式因式分解 Berlekamp/Cantor–Zassenhaus）；17.4 代码镜像：手写精简 Buchberger 算法与多元方程组消元实测（Python / SymPy）· 本章习题。
- **第 18 章 代数结构的形式化工程与 Lean 4 类型类架构**：18.1 依赖类型论中的代数层级设计（从 `Semigroup` 到 `CommRing`、`IsPrincipalIdealRing` 与 `Algebra`）；18.2 忘却路径冲突、菱形继承问题与 Mathlib 解决范式（`outParam` 与 `SMul`）；18.3 自动化代数策略（`ring`、`abel`、`linear_combination`）的底层原理；18.4 形式化镜像：在 Lean 4 中从零搭建并验证一条完整群环定理链 · 本章习题。

### 第七编 代数组合、丛代数与高阶代数几何
- **第 19 章 代数组合：对称函数、Schubert 演算与组合 Hodge 理论**：19.1 对称函数环 $\Lambda$ 五组基、Hall 内积、Cauchy 恒等式与自对偶 Hopf 代数；19.2 RSK 对应、Littlewood--Richardson 规则与 Knutson--Tao 饱和性；19.3 Grassmannian 上同调环、Pieri/Giambelli 公式与 Schubert 多项式；19.4 拟阵 Chow 环、组合 Kähler 包装与 Heron--Rota--Welsh 对数凹性；19.5 Python/SymPy/NumPy 镜像（RSK、$S_3$ Schubert、$K_4$ Chow 环 Hodge--Riemann 检验）· 本章习题。
- **第 20 章 丛代数、Kazhdan–Lusztig 理论与 Soergel 双模**：20.1 交换矩阵/箭图突变、Laurent 现象、正性定理与 Cartan--Killing ADE 分类；20.2 主系数、$c$-/$g$-向量、$F$-多项式、曲面与 GHKK 散射图；20.3 Iwahori--Hecke 代数与 Kazhdan--Lusztig 多项式递归；20.4 Soergel 双模与 Elias--Williamson 纯代数 Hodge 理论；20.5 Python/SymPy 镜像（$A_2$ 五周期、$A_3$ 9 变量/84 种子、$S_4$ 非平凡 KL 多项式）· 本章习题。
- **第 21 章 代数 $K$-理论进阶、导出代数几何与谱代数几何**：21.1 $K_0/K_1/K_2$、Whitehead 引理、Milnor $K$-理论、Quillen/Waldhausen 构造与 Voevodsky 范数剩余同构；21.2 Dold--Kan 对应、动画环/导出概形、余切复形、虚基本类与 PTVV 位移辛几何；21.3 $E_\infty$-环谱、谱概形与 $\mathrm{THH}/\mathrm{TC}$ 迹方法；21.4 Python/NumPy 镜像（Dold--Kan 恒等式与非横截导出交截）· 本章习题。
- **第 22 章 凝缩数学、动机上同调与 $\mathbb{A}^1$-同伦论导引**：22.1 $\mathbf{TopAb}$ 失效、射有限/极不连通生成元、$\mathbf{CondAb}$ 公理、固体阿贝尔群与液态向量空间；22.2 Nisnevich 拓扑、有限对应、Suslin 复形与 Voevodsky 动机上同调比较定理；22.3 $\mathbf{SH}(k)$、Morel $\mathbb{A}^1$-映射度、$\mathrm{GW}(k)$ 与三次曲面 27 条直线算术计数；22.4 Python/SymPy 镜像（$\Z_5$ 逆极限与 Fermat 三次曲面 $\mathrm{GW}(\F_p)$ 检验）· 本章习题。

### 书末附录
- **附录 A**：代数学核心术语中英对照与“数学—Lean 4”速查词典
- **附录 B**：原著蓝本定位与跨卷接口溯源表 · **名词索引**

## 跨卷衔接与原典
- 向上调用：**卷一**（泛性质、Kan 扩张、阿贝尔范畴、层与平展 Topos、辫幺半范畴、算畴、纤维化、导出/模型范畴）、**卷二**（Ch.8 $\zeta(s)$/PNT 与椭圆函数 $\wp$）。
- 向下输出：**卷四**（自由群融积直供 Seifert–van Kampen、Clifford 代数直连 Spin/Dirac、李代数、量子群 $R$-矩阵直连纽结不变量、DGA 直连有理同伦）、**卷五**（轨道-稳定子、有限域、实闭域 Tarski 可判定性、代数曲线 AG 码）、**卷六**（实代数 SOS 衔接 SDP/Lasserre）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
