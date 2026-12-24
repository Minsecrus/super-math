# 附录 B 原著蓝本定位与跨卷接口溯源表

本卷遵循“以原典为本、正文纯粹、溯源集中”的编纂原则：正文各章只保留经过统一记号与重新组织的数学内容，所依据的原著全部集中在本附录。全卷六编 22 章综合参考了以下**二十五部开放获取（Open Access）的微分几何、代数拓扑、辛几何、复几何、非交换几何与计算拓扑原著和讲义**；第二节逐章列出主要依据的原著章节、代码镜像与反例要点，以及与第一至三卷和第十卷的理论接口，便于读者查阅原文。表中未注明出处的少数内容（如 Frobenius 可积性定理、Jones 多项式的状态和、格点规范场与格点 Chern 数、测地距离的热方法）属于相关领域的标准材料，由本卷依统一记号整理。

## B.1 本卷直接综合的二十五部开放获取原典清单

### 光滑流形与外微积分

1. **[Nicolaescu GM]** Liviu I. Nicolaescu，*Lectures on the Geometry of Manifolds*（Notre Dame 作者主页）——Ch. 1–2 流形、切丛与张量场（第 1–2 章）；Ch. 3 Lie 导数、向量丛上的联络与流形上的积分（第 2–4、15 章）；Ch. 4–5 Riemann 几何与测地线的变分理论（第 4–5 章）；Ch. 6 基本群与覆叠（第 9 章）；Ch. 7 de Rham 上同调、Poincaré 对偶与相交理论（第 3、10 章）；Ch. 8 Chern–Weil 理论（第 16 章）；Ch. 9 积分几何与 Gauss–Bonnet 公式、Ch. 10 椭圆算子、Ch. 11 谱几何与 Ch. 12 Dirac 算子（第 16–17、19 章）。
2. **[Hitchin DM]** Nigel Hitchin，*Differentiable Manifolds*（牛津大学 C3.3b 讲义）——流形与图卡、切向量与余切向量、向量场与单参数微分同胚群、外代数与微分形式、de Rham 上同调、积分与 Stokes 定理、光滑映射的度、Riemann 度规与测地流，以及附录中的反函数定理与 Sard 定理特例（第 1–4 章）。

### Riemann 几何、几何流与广义相对论

1. **[Ziller RG]** Wolfgang Ziller，*Riemannian Geometry*（宾夕法尼亚大学 Math 660 讲义，Part 1–2）——联络与 Levi-Civita 联络、测地线与指数映射、曲率张量、Jacobi 场与共轭点、完备性与比较定理（第 4–5 章）。
2. **[Topping RF]** Peter Topping，*Lectures on the Ricci Flow*（华威大学作者主页）——Ch. 1 特殊解与孤立子，Ch. 2 曲率在 Ricci 流下的演化，Ch. 5 DeTurck 技巧与短时存在性，Ch. 6 $\mathcal{F}$-泛函与梯度流表述，Ch. 8 Perelman $\mathcal{W}$-熵（第 6 章）；Ch. 7 流形与流的紧性（第 7 章）。
3. **[Carroll GR]** Sean M. Carroll，*Lecture Notes on General Relativity*（`arXiv:gr-qc/9712019`）——Ch. 1–3 微分形式与 Hodge 对偶、流形、联络、曲率、测地偏离、标架与 Maurer–Cartan 结构方程、纤维丛与规范变换（第 3–6、15 章）；Ch. 4 Einstein 方程与 Hilbert 作用量，Ch. 7 Schwarzschild 解与黑洞（第 6 章）。

### 度量几何与综合曲率

1. **[AKP]** Stephanie Alexander, Vitali Kapovitch & Anton Petrunin，*Alexandrov Geometry: Foundations*（`arXiv:1903.08539`）——Part I 模型平面、度量空间、超极限与“空间的空间”（Gromov–Hausdorff 收敛），Part II 曲率下界与上界的基础理论、多面体空间（第 7 章）。
2. **[Lott–Villani]** John Lott & Cédric Villani，*Ricci Curvature for Metric-Measure Spaces via Optimal Transport*（`arXiv:math/0412127`）——§1–5 Wasserstein 空间的几何、熵泛函、弱位移凸性与测度 Gromov–Hausdorff 极限、$N$-Ricci 曲率，§7 Riemann 流形情形（第 7 章）。

### 辛几何与接触几何

1. **[Cannas LSG]** Ana Cannas da Silva，*Lectures on Symplectic Geometry*（ETH Zürich 作者主页）——辛形式、Moser 定理与 Darboux–Moser–Weinstein 理论、拉格朗日子流形，Ch. 10–11 接触形式与接触动力学，Ch. 18 Hamilton 向量场，Ch. 21–24 Hamilton 作用、动量映射与 Marsden–Weinstein–Meyer 约化（第 8 章）；Ch. 12–15 殆复结构、相容三元组与 Dolbeault 理论（第 18 章）；Ch. 25 规范理论中的动量映射（第 15 章）。
2. **[Cannas SG]** Ana Cannas da Silva，*Symplectic Geometry*（微分几何手册综述，`arXiv:math/0505366`）——辛流形、拉格朗日子流形、复结构、辛地理（伪全纯曲线与 Gromov 非挤压）、Hamilton 几何与辛约化（第 8 章，特别是第 8.3 节）。

### 代数拓扑、同伦论与配边

1. **[Hatcher AT]** Allen Hatcher，*Algebraic Topology*（Cornell 作者主页）——Ch. 0–1 CW 复形、基本群、van Kampen 定理与覆叠空间（第 9 章）；Ch. 2 奇异与胞腔同调、§2.C Lefschetz 不动点定理，Ch. 3 万有系数、杯积、Poincaré 对偶与 §3.B Künneth 公式（第 10 章）；Ch. 4 同伦群、Whitehead 与 Hurewicz 定理、纤维化与 Eilenberg–MacLane 空间，§4.B Hopf 不变量，§4.D 纤维丛的上同调（第 11 章）；§4.E–4.F Brown 可表性与谱，§4.L Steenrod 平方（第 12 章）。
2. **[Hatcher SSAT]** Allen Hatcher，*Spectral Sequences in Algebraic Topology*（Ch. 1–3）——Ch. 1 同调与上同调 Serre 谱序列、乘法结构与 Eilenberg–MacLane 空间（第 11 章）；Ch. 2 谱与 Adams 谱序列（第 12 章）。
3. **[May Concise]** J.\,Peter May，*A Concise Course in Algebraic Topology*（芝加哥大学作者主页）——Ch. 1–4 基本群、范畴语言与 van Kampen 定理、覆叠与图（第 9 章）；Ch. 6–11 余纤维化、纤维化、高阶同伦群、CW 复形、同伦切除与悬置定理（第 11–12 章）；Ch. 13–21 公理化与胞腔（上）同调、Hurewicz 定理、Poincaré 对偶与流形指标（第 10–11 章）；Ch. 22 $K(\pi, n)$ 空间（第 11 章）；Ch. 23–25 示性类、$K$-理论与配边（第 12、14、16 章）。
4. **[Hess RHT]** Kathryn Hess，*Rational Homotopy Theory: A Brief Introduction*（`arXiv:math/0604626`）——模型范畴基础、Sullivan 模型及其与局部交换代数的联系（第 11.3 节）。
5. **[Hatcher VBKT]** Allen Hatcher，*Vector Bundles and K-Theory*（Cornell 作者主页）——§1.1–1.2 基本构造、拉回丛、贴合函数、万有丛与 Grassmannian 的胞腔结构（第 14 章）；§2.1–2.3 $K(X)$、Bott 周期性、Adams 运算与可平行化球面（第 12 章）；Ch. 3 Stiefel–Whitney、Chern、Euler 与 Pontryagin 类（第 16 章）。
6. **[Freed Bordism]** Daniel S. Freed，*Bordism: Old and New*（作者主页讲义）——Lect. 1–5 配边、Pontryagin–Thom 构造与定理、稳定化，Lect. 9–10 切结构与 Thom 谱（第 12 章）；Lect. 6–8 分类空间、示性类与 Thom 同构（第 14、16 章）；Lect. 11–12 Hirzebruch 符号差定理（第 19 章）。

### 低维拓扑与几何拓扑

1. **[Martelli GT]** Bruno Martelli，*An Introduction to Geometric Topology*（`arXiv:1610.02592`）——Part 1（Ch. 1–5）双曲空间模型与双曲流形，Part 2（Ch. 6–8）曲面、Teichmüller 空间与曲面微分同胚（第 13.1 节）；Part 3（Ch. 9–15）三维流形拓扑、Seifert 流形、构造方法、八大几何、Mostow 刚性与双曲 Dehn 填充（第 13.3 节）。
2. **[Hom HF]** Jennifer Hom，*Lecture Notes on Heegaard Floer Homology*（PCMI 2019，`arXiv:2008.01836`）——Heegaard 分裂与 Heegaard 图、Heegaard Floer 同调、纽结 Floer 同调与 Alexander 多项式（第 13.2–13.3 节）。

### 纤维丛、旋量几何与复几何

1. **[Figueroa Spin]** José Figueroa-O'Farrill，*Spin Geometry*（爱丁堡大学讲义）——Clifford 代数及其分类、Pin 与 Spin 群、旋量表示、Spin 流形（第 16.3 节）；主丛与向量丛上的联络、Spin 联络与完整群（第 4、15 章）；平行旋量与 Killing 旋量（第 18 章 Calabi–Yau 流形）。
2. **[Moroianu KG]** Andrei Moroianu，*Lectures on Kähler Geometry*（`arXiv:math/0402223v1`）——Part 1–2 复结构、全纯向量丛、Hermite 与 Kähler 度规及其曲率（第 18.1–18.2 节）；Part 3 Laplace 算子、Hodge 与 Dolbeault 理论（第 17–18 章）；Part 4 Chern 类、Ricci 形式与 Calabi 猜想，Part 6 Calabi–Yau 流形（第 18.3 节）；Part 5 Weitzenböck 技巧与 Hirzebruch–Riemann–Roch 公式（第 19 章）。
3. **[Demailly CADG]** Jean-Pierre Demailly，*Complex Analytic and Differential Geometry*（Institut Fourier 开放书稿）——Ch. I 复微分演算（第 18.1 节）；Ch. V Hermite 向量丛与 Chern 联络，Ch. VI Hodge 理论，Ch. VII 正向量丛与 Kodaira 消没定理（第 17–18 章）。
4. **[Nicolaescu Morse]** Liviu I. Nicolaescu，*An Invitation to Morse Theory*（第二版讲义）——Ch. 1 Morse 函数与 Morse 引理，Ch. 2 Morse 函数的拓扑（句柄附着、Morse 不等式），Ch. 4 Morse–Smale 流（第 17 章）。

### 离散微分几何与计算拓扑

1. **[Crane DDG]** Keenan Crane，*Discrete Differential Geometry: An Applied Introduction*（CMU 作者主页）——Ch. 2 组合曲面与单纯复形，Ch. 4 外微积分与离散外微积分，Ch. 5 离散曲面曲率与离散 Gauss–Bonnet，Ch. 6 Laplace 算子的 FEM 与 DEC 离散化（第 20 章）及隐式平均曲率流（第 6.1 节）；Ch. 8 向量场的 Hodge 分解（第 17.4 节）。
2. **[Dey–Wang CTDA]** Tamal K. Dey & Yusu Wang，*Computational Topology for Data Analysis*（Purdue 作者主页）——Ch. 1 拓扑与 Morse 函数基础，Ch. 2 单纯复形、神经、Čech 与 Rips 复形、Delaunay 复形与同调，Ch. 3–4 拓扑持续性、持续图、矩阵约简算法与持续模（第 17、20 章）。

### 现代辛拓扑与非交换几何（第 21–22 章）

1. **[Auroux Fukaya]** Denis Auroux，*A Beginner's Introduction to Fukaya Categories*（`arXiv:1301.7056`）——拉格朗日 Floer 同调、伪全纯条带模空间与 Fukaya $A_\infty$-范畴（第 21 章）。
2. **[Connes NCG]** Alain Connes，*Noncommutative Geometry Year 2000*（`arXiv:math/0011193`）——谱三元组、非交换距离、循环上同调与局部指标公式（第 22 章）。

## B.2 全卷第 1–22 章“百家之长”溯源与跨卷调用矩阵

  
  
  
**表 B.1：第一、二编（第 1–8 章）原著溯源与跨卷接口矩阵**

  
| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 1 章 光滑流形、切丛与横截性 | Nicolaescu GM Ch. 1–2；Hitchin DM（流形、切向量、映射度、附录 Sard 定理） | Python：$S^2$ 球极投影图卡转移与映射度的双路径计算；带双原点直线、单射浸入而非嵌入 | 调用卷三·第 3 章反函数定理；输出至本卷第 3 章流形积分与 Brouwer 不动点定理、第 16 章 Euler 类 |
| 第 2 章 向量场流、Lie 导数与 Frobenius 可积性 | Nicolaescu GM §3.1–3.2；Hitchin DM（向量场、单参数群、Lie 括号） | Python：非完整分布的 Lie 括号与 RK4 闭合环路漂移；$\dot x = x^2$ 有限时间爆破 | 调用卷四·第 13 章 Lie 代数；输出至本卷第 8 章接触结构与第 15 章曲率的可积性解释 |
| 第 3 章 外微分形式、Stokes 定理与 de Rham 上同调 | Hitchin DM（微分形式、积分、Stokes、顶次 de Rham）；Nicolaescu GM §3.4、§7.1；Carroll GR Ch. 1 | Python：穿孔平面绕数积分、${\mathbb{R}}^3$ 中 Stokes 定理数值检验；${\mathbb{R}}^2 \setminus \{0\}$ 上闭而不恰当的形式 | 调用卷一·第 8 章余端与卷四·第 1 章外代数；输出至本卷第 10、17、20 章 |
| 第 4 章 仿射联络、Levi-Civita 联络与 Cartan 活动标架 | Ziller RG；Nicolaescu GM §3.3、§4.1；Carroll GR Ch. 3；Hitchin DM（度规张量、测地流） | Python：球面与环面测地 ODE、球面八分体三角形的完整角亏；Christoffel 符号非张量 | 调用卷三·第 14 章线性 ODE；输出至卷十·第 13 章 Riemann 流形优化与卷七·第 5 章信息几何 |
| 第 5 章 曲率张量、变分公式、极小曲面与比较定理 | Ziller RG；Nicolaescu GM §4.2、Ch. 5；Topping RF Ch. 2 | Python：常曲率 Jacobi 场、悬链面曲率、三维测地球体积比；割点与共轭点的区别 | 输出至本卷第 7 章综合曲率与第 19 章正标量曲率障碍 |
| 第 6 章 几何流与伪 Riemann 时空导引 | Topping RF Ch. 1–2、5–6、8；Carroll GR Ch. 3–4、7 | Python：三角网格离散共形 Ricci 流、Schwarzschild 光线追踪；Lorentz 几何中 Hopf–Rinow 失效 | 对照卷三·第 16 章抛物方程；输出至本卷第 13 章几何化 |
| 第 7 章 度量几何、Gromov–Hausdorff 收敛与综合曲率 | AKP Part I–II；Lott–Villani §1–5、§7；Topping RF Ch. 7 | Python：扁平环面塌缩、对应关系失真优化、树与圆周的 $\mathrm{CAT}(0)$ 检验；局部 $\mathrm{CAT}(0)$ 而非整体 $\mathrm{CAT}(0)$ | 输出至卷十·第 16 章最优传输与 Wasserstein 几何 |
| 第 8 章 辛流形、Poisson 几何、接触几何与现代辛拓扑 | Cannas LSG（Moser–Darboux、Ch. 10–11、18、21–24）；Cannas SG（拉格朗日子流形、辛地理） | Python：刚体 Lie–Poisson 辛叶守恒、Störmer–Verlet 辛性与非挤压检验；保体积不等于保辛 | 调用卷四·第 1 章辛线性代数与卷三·第 14 章 Hamilton 系统；输出至卷十·第 7 章辛积分器 |

  
  
  
**表 B.2：第三编（第 9–13 章）原著溯源与跨卷接口矩阵**

  
| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 9 章 基本群、覆叠空间与 Seifert–van Kampen 定理 | Hatcher AT Ch. 0–1；May Concise Ch. 1–4；Nicolaescu GM Ch. 6 | Python：有限覆叠图的 Schreier 自由基、多边形粘合字识别闭曲面；夏威夷耳环无万有覆叠 | 调用卷一·第 3、4、7 章（函子性、可表性、余单子）与卷四·第 2 章自由群、卷四·第 7 章 Galois 对应 |
| 第 10 章 同调、上同调环与 Poincaré 对偶 | Hatcher AT Ch. 2–3（§2.C、§3.B）；May Concise Ch. 12–21；Nicolaescu GM §7.2–7.3 | Python：单纯边界矩阵、实系数与模 $2$ Betti 数、环面杯积；万有系数分裂的非自然性 | 调用卷一·第 10 章阿贝尔范畴与卷四·第 5 章 Ext/Tor；输出至本卷第 16–17 章 |
| 第 11 章 高阶同伦群、纤维化、谱序列与有理同伦论 | Hatcher AT Ch. 4（§4.B、§4.D）；Hatcher SSAT Ch. 1；May Concise Ch. 6–11、22；Hess RHT | Python：Hopf 纤维环绕积分、球面极小模型的自动校验；同调等价而非同伦等价 | 调用卷一·第 17 章模型范畴与卷四·第 16 章 DGA |
| 第 12 章 广义上同调、Steenrod 运算、$K$-理论与配边理论 | Hatcher AT §4.E–4.F、§4.L；Hatcher SSAT Ch. 2；Hatcher VBKT §2.1–2.3；May Concise Ch. 24–25；Freed Bordism Lect. 1–5、9–10 | Python：Steenrod 平方 Adem 关系检验、$K$-理论 Adams 运算；Milnor 怪球、低维配边障碍 | 调用卷一·第 18 章高阶范畴；输出至本卷第 16、19 章 |
| 第 13 章 低维拓扑：双曲几何、纽结不变量与三/四维流形 | Martelli GT Part 1–3；Hom HF | Python：PD 码 Kauffman 状态和、Poincaré 圆盘测地线与等距验证；怪异 ${\mathbb{R}}^4$ 等低维直觉陷阱 | 调用卷一·第 12 章辫幺半范畴与卷四·第 15 章量子群 |

  
  
  
**表 B.3：第四、五编（第 14–20 章）原著溯源与跨卷接口矩阵**

  
| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 14 章 向量丛、主 $G$-丛与分类空间 | Hatcher VBKT §1.1–1.2；May Concise Ch. 23；Freed Bordism Lect. 6；Nicolaescu GM Ch. 2 | Python：过渡函数、截面零点扫描、${\mathbb{RP}}^2$ 三重交叠上循环；Möbius 丛与稳定平凡化 | 调用卷一·第 16 章 Grothendieck 纤维化 |
| 第 15 章 主丛联络、曲率与 Yang–Mills 规范理论 | Figueroa Spin（主丛联络、完整群）；Nicolaescu GM §3.3；Carroll GR Ch. 3（纤维丛与规范变换）；Cannas LSG Ch. 25 | Python：$\mathrm{SU}(2)$ 格点链变量、Wilson 圈规范不变性与连续曲率极限；平坦不等于平凡 | 输出至本卷第 16 章 Chern–Weil 理论与第 13 章四维流形不变量 |
| 第 16 章 示性类、Spin 旋量丛与 Dirac 算子 | Nicolaescu GM Ch. 8、12；Hatcher VBKT Ch. 3；Freed Bordism Lect. 7–8；Figueroa Spin（Clifford 代数、Pin 与 Spin、Spin 流形） | Python：两带格点模型的 Fukui–Hatsugai–Suzuki 离散 Chern 数；Chern–Weil 看不见挠类与 ${\mathbb{Z}}/2$ 类 | 调用卷四·第 1 章 Clifford 代数；输出至本卷第 19 章 |
| 第 17 章 Hodge 理论与 Morse 理论 | Nicolaescu Morse Ch. 1–2、4；Nicolaescu GM Ch. 10；Demailly CADG Ch. VI；Moroianu KG Part 3；Crane DDG Ch. 8 | Python：Morse 临界点搜寻、子水平集拓扑变迁、$S^1$ 离散 Hodge 分解；非紧与不可定向时 Hodge 理论失效 | 调用卷三·第 16 章椭圆正则性；输出至本卷第 19–20 章 |
| 第 18 章 复流形、Kähler 几何与 Calabi–Yau 流形 | Moroianu KG Part 1–6；Demailly CADG Ch. I、V–VII；Cannas LSG Ch. 12–15；Figueroa Spin（平行旋量） | Python：Fubini–Study 势、Kähler 闭性、Ricci 常数与第一 Chern 类数值验证；Hopf 曲面非 Kähler | 调用卷三·第 8 章多复变与卷四·第 13 章 ${\mathfrak{sl}}_2$ 表示 |
| 第 19 章 Atiyah–Singer 指标定理 | Nicolaescu GM Ch. 9–12；Freed Bordism Lect. 11–12；Moroianu KG Part 5 | Python：连续与离散 Gauss–Bonnet、圆周分次热核超迹；自伴与奇数维情形的零指标 | 调用卷三·第 12 章 Fredholm 理论与卷三·第 16 章热核、卷一·第 13 章超范畴、卷四·第 12 章层上同调 |
| 第 20 章 离散微分几何、计算几何与拓扑数据分析 | Crane DDG Ch. 2、4–6；Dey–Wang CTDA Ch. 1–4 | Python：Delaunay 余切谱与 Bessel 零点对比、自包含 $\mathbb{F}_2$ 持续同调与瓶颈距离；钝角网格的负余切权 | 调用卷四·第 4 章箭图表示（持续模的条形码分解） |

  
  
  
**表 B.4：第六编（第 21–22 章）原著溯源与跨卷接口矩阵**

  
| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 21 章 现代辛拓扑深入：Floer 同调与 Fukaya $A_\infty$-范畴 | Auroux Fukaya §1–4；Hamiltonian Floer、PSS 同构与 Arnold 猜想按标准文献整理 | Python/NumPy：二维环面 ${\mathbb{T}}^2$ 仿射 Lagrangian 直线全纯三角形面积、$\mu^2$ 张量与 $\theta$-函数比对、结合律验证（误差 $\le 2\times 10^{-15}$）；${\mathbb{CP}}^1$ 赤道 vs 纬圆障碍反例 | 承接本卷第 8、16–19 章、卷一·第 14、17 章与卷四·第 16、20 章；衔接卷八·第 19 章同调镜像对称 |
| 第 22 章 Connes 非交换几何：谱三元组、循环上同调与 Baum–Connes | Connes NCG；Powers–Rieffel 投射、能隙标号定理与 Harper TKNN 不变量按标准文献整理 | Python/NumPy：两点空间 Connes 距离、Powers–Rieffel 投射幂等性/离散 Chern 数收敛与 Harper 算子 $q d_r + p c_r = r$ 验证；商拓扑坍缩与零次指标非局部反例 | 承接本卷第 16、19 章 Dirac/指标、卷三·第 13 章 $C^*$-代数与卷四·第 6 章循环同调 |
