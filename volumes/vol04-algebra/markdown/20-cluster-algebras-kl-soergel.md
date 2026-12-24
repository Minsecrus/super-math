# 第 20 章 丛代数、Kazhdan–Lusztig 理论与 Soergel 双模

> [!TIP] 组合变异动力学与 Hecke 代数的范畴化
> 本章两条前沿主线交织于 ADE 根系与李理论：其一为 Fomin–Zelevinsky 丛代数（箭图变异、神奇的 Laurent 现象与全正性、ADE 有限型分类与散射图 $\theta$-基）；其二为 Kazhdan–Lusztig 多项式、反常层几何以及 Elias–Williamson 利用 Soergel 双模给出的纯粹代数 Hodge 理论正性证明。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 20.1 种子变异、Laurent 现象与全正性

- TODO：交换矩阵 $B$ 与无环/无 2-环箭图变异规则 $\mu_k$、丛变量交换关系与几何起源（Plücker 关系与 Ptolemy 对角线翻转）。
- TODO：Fomin–Zelevinsky Laurent 现象完整证明（毛毛虫引理 Caterpillar Lemma）与 Lee–Schiffler / GHKK 正性定理陈述。
- TODO：有限丛型 Cartan–Killing ADE 分类定理（与第 4 章 Gabriel 箭图定理及第 13 章 Dynkin 图共振）；多边形三角剖分对应 $A_n$ 型 Associahedron（Stasheff 多面体）。

## 20.2 丛结构进阶：c-/g-向量、箭图范畴化与散射图

- TODO：带主系数的丛代数、F-多项式、c-向量（符号相干性）与 g-向量扇。
- TODO：Grassmannian ${\mathbb{C}}[\mathrm{Gr}(k,n)]$（Scott 定理）与标记曲面 Teichmüller 坐标（Fomin–Shapiro–Thurston）上的丛结构；BMRRT 丛范畴与倾斜对象。
- TODO：Gross–Hacking–Keel–Kontsevich（GHKK）散射图、断墙公式与典范 $\theta$-基概览（连接卷八·第 19 章镜像对称）。

## 20.3 Kazhdan–Lusztig（KL）多项式与 Hecke 代数

- TODO：Coxeter 群（回调第 13 章）Iwahori–Hecke 代数 $\mathcal{H}(W)$（回调第 15 章）、bar-对合与 KL 基 $\{C_w\}$ 唯一存在性证明（完整递归）。
- TODO：KL 猜想（Verma 模特征标多重数 = $P_{y,w}(1)$，Beilinson–Bernstein / Brylinski–Kashiwara D-模与交叉上同调证明概览）。

## 20.4 Soergel 双模与 Elias–Williamson Hodge 理论

- TODO：多项式环上 Bott–Samelson 双模 $B_{s_1}\otimes_R \cdots \otimes_R B_{s_r}$ 与不可分解 Soergel 双模 $B_w$（KL 基的范畴化）。
- TODO：Diagrammatic Hecke 范畴、Soergel 猜想与 Elias–Williamson 纯代数证明（局部化/Hard Lefschetz 与 Hodge–Riemann 关系直接给出所有 Coxeter 群的 KL 非负性）。

## 20.5 代码镜像与习题规划（待补）

- TODO（陷阱）：区分一般有限型丛代数（$B_n, C_n, F_4, G_2$ 对应斜可对称矩阵，非箭图）与箭图丛代数（斜对称，仅含 $A, D, E$）。
- TODO（代码）：Python (SymPy) 实现 (a) 任意箭图变异引擎与丛变量符号生成（在 $A_2$ 五周期、$A_3$ 14 变量与 Markov 无限箭图上验证 Laurent 分母整除性）；(b) 对称群 $S_3, S_4$ 的 Hecke 代数 KL 多项式 $P_{y,w}(q)$ 完整递推计算器并验证全部系数非负（如著名的 $S_4$ 反例 $P_{1324, 3412}$ 类高阶多项式）。
- TODO（习题，对应 `_sol_20.tex`）：(1) 易：完整展开 $A_2$ 丛代数的 5 次交替变异验证 5-周期性（五角星恒等式）；(2) 易：验证 $\mathrm{Gr}(2,4)$ 齐次坐标 Plücker 关系即 $A_1$ 型丛交换；(3) 中：验证 $A_3$ 型所有 14 个丛变量对应六边形 14 条对角线/边；(4) 中：用 KL 递归手算 $S_3$ 全部 36 对 $P_{y,w}(v)$；(5) 难：完成 $A_1^{(1)}$ Kronecker 箭图丛变量与 Chebyshev 多项式闭式解并证明全部为 Laurent 多项式；(6) 编：验证 $S_4$ 中 $P_{1324, 4231}$ 等非平凡二次项 $1 + q$。
