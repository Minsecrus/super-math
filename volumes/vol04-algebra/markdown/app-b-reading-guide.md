# 附录 B 原著蓝本定位与跨卷接口溯源表

本卷遵循“以原典为本、正文纯粹、溯源集中”的编纂原则：正文各章只保留经过统一记号与重新组织的数学内容，所依据的原著全部集中在本附录。全卷七编 22 章（原代数数论、椭圆曲线、模形式与 Langlands 专著及对应矩阵条目已解耦迁至卷六·附录 B）综合参考了以下 28 部开放获取（Open Access）的代数学、代数几何、李理论、代数组合、高阶代数几何与形式化原著和讲义；第二节逐章列出主要依据的原著章节、代码镜像与反例要点，以及与第一卷及后续各卷的理论接口，便于读者查阅原文。

## B.1 本卷直接综合的开放获取原典清单

### 线性代数、多重线性代数与二次型

1. **[Axler LADR]** Sheldon Axler，*Linear Algebra Done Right*（4th ed.，Springer OA，CC BY-NC 4.0）——第 1 章最小多项式、广义特征空间、幂零算子的 Jordan 基与双线性型。
2. **[Conrad Blurbs]** Keith Conrad，UConn 讲义 11 篇：*The Minimal Polynomial and Some Applications*、*Modules over a PID*、*Tensor Products I/II*、*Exterior Powers*、*Galois Correspondence*、*Unique Factorization of Ideals*、*Hensel's Lemma*、*Ostrowski's Theorem for ${\mathbb{Q}}$*、*The $p$-adic Expansion of Rational Numbers*、*The Local–Global Principle*——第 1 章（最小多项式、$k[x]$-模、张量积与外幂）、第 5 章（PID 上模与 Smith 型）、第 7–8 章（Galois 对应、本原元）、第 8 章与卷六·第 1 章（Hensel 引理、Ostrowski 定理、${\mathbb{Q}}_p$、局部–整体原理与 Selmer 反例、理想唯一分解）。
3. **[Clark QF]** Pete L. Clark，*Quadratic Forms* 讲义四篇（Witt 理论、Witt 环结构、离散赋值域上的二次型、整体域上的二次型）——第 1 章 Witt 消去、Witt 分解与 $W({\mathbb{R}})$、$W({\mathbb{F}}_q)$ 的计算，第 8 章序与二次型，卷六·第 1 章 Hilbert 符号与 Hasse 原理。

### 群论、表示论与几何群论

1. **[Milne GT]** J.S. Milne，*Group Theory*（jmilne.org）——第 2 章群作用、Sylow 定理、合成列、扩张与自由群展示，第 3 章有限群表示，第 6 章扩张，第 13 章 Coxeter 群。
2. **[Belolipetsky–Paula]** Mikhail Belolipetsky & Gisele Teixeira Paula，*An Introduction to Geometric Group Theory*（`arXiv:2409.17797`，葡萄牙文）——第 2 章自由群、融积与 HNN 扩张、乒乓引理、Cayley 图、拟等距、Milnor–Schwarz 定理与双曲群，第 15 章 Coxeter 与 Artin 群展示。
3. **[Etingof Rep]** Pavel Etingof et al.，*Introduction to Representation Theory*（`arXiv:0901.0827`）——第 3 章 Maschke、特征标正交、诱导与 Schur–Weyl 对偶，第 4 章 Artin–Wedderburn、Krull–Schmidt 与 Gabriel 定理，第 14 章 ${\mathfrak{sl}}_2$ 表示。
4. **[Crawley-Boevey]** William Crawley-Boevey，*Lectures on Representations of Quivers*（Bielefeld OA）——第 4 章路代数、箭图表示、Euler 型与反射函子。

### 域论、交换代数与同调代数

1. **[Milne FT]** J.S. Milne，*Fields and Galois Theory*——第 7 章域扩张、分裂域、Galois 基本定理与有限域，第 8 章尺规作图、Galois 群的计算、Kummer 理论与无限 Galois 扩张，第 17 章模 $p$ 分解与对称多项式。
2. **[Milne CA]** J.S. Milne，*A Primer of Commutative Algebra*——第 4、5 章理想、唯一分解、平坦性与投射模，第 9 章 Noether 环、整扩张、零点定理（含 Rabinowitsch 技巧，亦见第 8 章）、准素分解、维数与完备化，第 10 章正则局部环，第 11 章素谱。
3. **[Gathmann CA]** Andreas Gathmann，*Commutative Algebra*（RPTU Kaiserslautern）——第 4、5 章素理想、模与正合列，第 9 章局部化、链条件、准素分解、整扩张、Noether 正规化与维数，卷六·第 1 章赋值环与 Dedekind 整环，第 17 章 Hilbert 基定理。
4. **[Stacks Algebra]** The Stacks Project，*Chapter 10: Commutative Algebra*（GFDL）——第 4、5、7、9、10、12、17 章：Jacobson 根与 Nakayama 引理、平坦模、Ext/Tor、投射模、可分扩张与完全域、局部化、维数、正则序列、深度、有限整体维数、Proj 与朴素余切复形。
5. **[Stacks Derived]** The Stacks Project，*Chapter 13: Derived Categories*（GFDL）——第 5 章投射分解与 Ext，第 6 章滤过导出范畴与 Grothendieck 谱序列，第 16 章导出函子与 K-投射复形。
6. **[Loday–Vallette]** Jean-Louis Loday & Bruno Vallette，*Algebraic Operads*（作者主页 OA）——第 6 章 Bar 构造与 Hochschild 复形，第 10 章 Koszul 判据，第 16 章 DGA、扭曲态射、二次对偶、PBW 基与算畴的 Koszul 对偶，第 18 章重写方法。

### 代数几何与数论接口（完整数论专著见卷六·附录 B）

1. **[Milne ANT]** J.S. Milne，*Algebraic Number Theory*——本卷保留第 7 章分圆域 Frobenius 与第 17 章整基与素理想分解算法接口（整数环、Dedekind 整环与局部域主体已迁至卷六·附录 B）。
2. **[Milne CFT]** J.S. Milne，*Class Field Theory*——第 4 章 Brauer 群与中心单代数，第 5 章同调代数附录，第 6 章群上同调与 Hochschild–Serre 谱序列，第 8 章 Hilbert 定理 90 与 Kummer 理论（类域论主体与互反律见卷六·第 1、10 章）。
3. **[Vakil FOAG]** Ravi Vakil，*The Rising Sea: Foundations of Algebraic Geometry*（Stanford 作者主页）——第 6 章谱序列，第 10 章正则序列与 Koszul 复形，第 11 章素谱、结构层、概形、Proj、态射与除子，第 12 章 Čech 上同调、Serre 对偶、曲线与 Riemann–Hurwitz。
4. **[Gathmann AG]** Andreas Gathmann，*Algebraic Geometry*（RPTU Kaiserslautern）——第 11 章 Grassmannian、吹胀、概形与准凝聚层，第 12 章微分与层上同调，第 17 章消元例子。
5. **[Milne LEC]** J.S. Milne，*Lectures on Étale Cohomology*——第 12 章平展态射、景、平展层、曲线的平展上同调与 Weil 猜想，第 6 章 Hochschild–Serre 谱序列。

### 李理论、代数群与量子群

1. **[Etingof Lie]** Pavel Etingof，*Lie Groups and Lie Algebras*（`arXiv:2201.09397`）——第 13 章可解与半单李代数、根系与 Dynkin 图分类，第 14 章李群、指数映射、BCH、泛包络代数与 PBW、Verma 模、Weyl 特征标公式、极大环面与 Peter–Weyl 定理，第 1 章 Clifford 代数的复结构。
2. **[Milne LAG]** J.S. Milne，*Lie Algebras, Algebraic Groups, and Lie Groups*——第 13 章 Engel、Cartan 判据、Casimir 与 Levi 分解，第 14 章表示与李群，第 15 章代数群、余模与 Tannaka 对偶。
3. **[Milne AG]** J.S. Milne，*Algebraic Groups*（2022 校订本）——第 15 章代数群作为函子、坐标 Hopf 代数、Borel 不动点定理，第 1 章 Clifford 代数与旋量群，第 6 章代数群的 Hochschild 上同调，第 13 章（原书附录 C 根系与根数据）。
4. **[Etingof–Semenyakin]** Pavel Etingof & Mykola Semenyakin，*A Brief Introduction to Quantum Groups*（`arXiv:2106.05252`）——第 15 章 Hopf 代数、辫幺半范畴、准三角结构、$U_q({\mathfrak{sl}}_2)$ 与泛 $R$-矩阵。

### 计算接口与形式化（模形式与 Langlands 专著见卷六·附录 B）

1. **[Milne EC]** J.S. Milne，*Elliptic Curves*（1st ed.）——本卷保留第 11 章 Bézout 定理与结式、第 12 章有限域上的点数接口（椭圆曲线群律、高度与 BSD 主体已迁至卷六·附录 B）。
2. **[MIL]** Jeremy Avigad & Patrick Massot，*Mathematics in Lean*（Lean 社区 OA）——第 18 章依赖类型、结构体、代数层级、遗忘继承与 Mathlib 策略，以及第 1、2、4 章的 Lean 4 镜像惯例。

### 代数组合、丛代数与高阶代数几何（第 19–22 章）

1. **[Grinberg–Reiner]** Darij Grinberg & Victor Reiner，*Hopf Algebras in Combinatorics*（`arXiv:1409.8356`）——对称函数 Hopf 代数、Schur 函数、Hall 内积与组合表示（第 19 章）。
2. **[FWZ Cluster]** Sergey Fomin, Lauren Williams & Andrei Zelevinsky，*Introduction to Cluster Algebras*（Ch. 1–7，`arXiv:1608.05735` 等）——种子突变、Laurent 现象与有限型 Dynkin 分类（第 20 章）。
3. **[Clausen–Scholze]** Dustin Clausen & Peter Scholze，*Condensed Mathematics*（Bonn OA）——凝缩集合、极端不连通射有限集与液态向量空间框架（第 22 章）。
4. **[MVW Motivic]** Carlo Mazza, Vladimir Voevodsky & Charles A. Weibel，*Lecture Notes on Motivic Cohomology*（Rutgers OA）——动机复形、$\mathbb{A}^1$-不变层与动机上同调（第 22 章）。

 格论与 Stone 对偶（第 4.3 节）、实闭域与 Positivstellensatz（第 8.3 节）、局部上同调与 Gorenstein 环（第 10.3 节）、Iwahori–Hecke 代数与 Jones 多项式（第 15.3 节）、Gröbner 基与柱形代数分解（第 17.1–17.2 节）以及单纯交换环（第 16.3 节）在上述原典中覆盖较少，按标准学术内容撰写，读者可参考 Davey–Priestley、Bochnak–Coste–Roy、Bruns–Herzog、Kassel、Cox–Little–O'Shea 与 Iyengar 的相关著作。

## B.2 全卷第 1–22 章“百家之长”溯源与跨卷调用矩阵

  
  
  
**表 B.1：第一、二编（第 1–6 章）原著溯源与跨卷接口矩阵**

  
| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 1 章 高等线性与多重线性代数 | Axler LADR §5B, 5D–5E, 8A–8C, 9A；Conrad（最小多项式、PID 上模、张量积 I/II、外幂）；Clark QF I–II；Milne AG §24h–i | Lean：`LinearMap`、`TensorProduct`、`CliffordAlgebra`；SymPy：Jordan 型、Smith 不变因子、惯性指数；特征 $2$ 下 $x^2+xy+y^2$ 不可对角化 | 调用卷一·第 2 章张量积泛性质；输出至卷五·第 16 章 Spin 与 Dirac 算子、本卷第 16 章 Koszul 对偶 |
| 第 2 章 有限群、自由群与几何群论 | Milne GT Ch. 2–6；Belolipetsky–Paula Cap. 1–4, 7–8；MIL §9.1 | Lean：Sylow 与群作用接口、核心语言字约简；SymPy：合成列、Sylow 子群、自由群字约简与乒乓检验；$A_4$ 无 $6$ 阶子群 | 调用卷一·第 6 章自由函子；输出至卷五·第 9 章 Seifert–van Kampen 与卷九·第 1 章对称计数 |
| 第 3 章 有限群表示、对称群与模表示 | Etingof Rep §1.3, Ch. 2–4；Milne GT Ch. 7 | SymPy：Young 规则生成 $S_4$ 特征标表、钩长公式；Lean：`Representation` 与 $S_3$ 特征标表核验；${\mathbb{F}}_p[{\mathbb{Z}}/p]$ 不可分解而非单 | 调用卷一·第 8 章 Kan 扩张（Frobenius 互反），对照卷三·第 9 章 Fourier 级数；输出至本卷第 15–16 章与卷九·第 5 章有限阿贝尔群 Fourier 分析 |
| 第 4 章 结合环、箭图表示与格论对偶 | Milne CA §2–4；Gathmann CA Ch. 2；Stacks Algebra §19–20；Etingof Rep §1.8, 2, 5；Crawley-Boevey §1–3；Milne CFT Ch. IV | Lean：四元数的非交换乘法与 Euler 四平方恒等式；SymPy：$A_3$ 的 Tits 型与 6 个正根；${\mathbb{Z}}[\sqrt{-5}]$ 中不可约元非素 | Stone 对偶与卷三·第 13 章 Gelfand 对偶、卷一·第 3 章范畴等价并列；ADE 分类输出至本卷第 13 章 |
| 第 5 章 模论与同调计算 | Conrad Modules over a PID；Milne CA §10–12；Stacks Algebra §39, 71, 75, 77–81；Stacks Derived §19, 27；Gathmann CA Ch. 3–5 | Lean：`Module.Free`、`Module.Projective`；SymPy：Smith 型、$\operatorname{Tor}$ 与 $\operatorname{Ext}$；${\mathbb{Q}}$ 平坦非投射、非主理想投射非自由 | 调用卷一·第 10、17 章导出函子与导出范畴；输出至本卷第 6、10、17 章 |
| 第 6 章 群上同调、Hochschild 上同调与谱序列 | Milne CFT Ch. II；Milne GT Ch. 3；Loday–Vallette §2.2, 9.1；Stacks Derived §13, 21–22；Vakil §1.6；Milne LEC §14 | NumPy：${\mathbb{F}}_p$ 上解上链方程求 $H^1, H^2$ 并逐类识别扩张；Lean：交叉同态与补群；扩张等价类不等于群同构类 | 调用卷一·第 10、17 章；衔接卷五·第 11、14 章与本卷第 8、11、17 章 |

  
  
  
**表 B.2：第三、四编（第 7–12 章）原著溯源与跨卷接口矩阵**

  
| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 7 章 域扩张、有限域与 Galois 基本定理 | Milne FT Ch. 1–6, 8；Conrad Galois Correspondence；Stacks Algebra §42–45；Milne ANT（分圆域 Frobenius） | Lean：`IntermediateField`、`IsGalois`；SymPy：分解 $x^{p^n}-x$ 与 $\Phi_n \bmod p$；$x^4-10x^2+1$ 模每个素数可约 | 输出至卷九·第 16–17 章有限域算法与纠错码、本卷第 17.3 节 |
| 第 8 章 根式可解、Kummer 理论、射有限群与实闭域 | Milne FT Ch. 1, 3–5, 7；Milne CFT II.1 与附录；Conrad（Galois 对应、Hensel）；Clark QF II §4 | SymPy：判别式与预解式、$2$-进相容根系、Gram 矩阵与 Motzkin 多项式；Lean：$S_5$ 不可解；非闭子群使 Galois 对应失效 | 本卷第 17.2 节 Tarski 判定与卷十·第 11 章 SDP |
| 第 9 章 交换代数核心 | Gathmann CA Ch. 6–11；Milne CA §3, 5–8, 13, 18–19, 21, 24；Stacks Algebra §9, 20, 31, 34, 36, 41, 60, 63 | Lean：Hilbert 基定理与局部化泛性质；SymPy：Hilbert 函数、维数与次数；$(x^2,xy)$ 的嵌入分支 | 调用卷一·第 6 章伴随函子（局部化泛性质）；输出至本卷第 10、12、19 章 |
| 第 10 章 同调交换代数 | Stacks Algebra §59–60, 68–72, 75, 102–110；Milne CA §21–23；Vakil §9.5, 24.4；Loday–Vallette Ch. 3 | SymPy：分次 Koszul 同调判定正则序列；Lean：三元 Koszul 复形 $d^2=0$；两平面交于一点不是 Cohen–Macaulay | 调用卷一·第 10 章；输出至本卷第 12 章 Serre 对偶与第 16 章 Koszul 对偶 |
| 第 11 章 概形理论 | Vakil §3–4, 6–7, 10, 15；Gathmann AG Ch. 8–9, 12–14；Stacks Algebra §17, 57–58；Milne CA §14；Milne EC Ch. I | Lean：`PrimeSpectrum` 与 Plücker 关系；SymPy：结式求相交重数与 Hilbert 函数；锥面上 Weil 除子非局部主 | 调用卷一·第 4、11、16 章；输出至卷五·第 18 章复几何 |
| 第 12 章 层上同调、平展上同调与代数曲线 | Gathmann AG Ch. 15–16；Vakil §18–19, 21, 24.8；Milne LEC Ch. 1–2, 5–6, 9, 14, 25–27；Milne EC Ch. IV §9 | SymPy：椭圆曲线、亏格 $2$ 曲线与 Fermat 四次曲线的点数、zeta 有理性与 Riemann 假设检验；野分歧与平展非局部同构 | 调用卷一·第 11 章 Topos；衔接卷九·第 17 章代数几何码与卷五·第 18 章 Hodge 分解 |

  
  
  
**表 B.3：第五、六编（第 13–18 章）原著溯源与跨卷接口矩阵**

  
| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 13 章 李代数、Coxeter 群与 Dynkin 图 | Etingof Lie §11.4, 15–24；Milne LAG Part I §1–3, 5, 7；Milne GT Ch. 2；Milne AG App. C | SymPy：根串算法生成正根（$E_8$ 的 120 个）与 Weyl 群阶；Lean：核心语言验证 ${\mathfrak{sl}}_2$ 结构常数；特征 $p$ 下 Lie 定理与 Weyl 定理失效 | 衔接本卷第 4.2 节 ADE；输出至卷五·第 15–16 章 |
| 第 14 章 李群、泛包络代数与最高权表示 | Etingof Lie §2–14, 25–26, 35–36, 43–44, 51；Milne LAG Part I §1, 7, 9, Part III；Etingof Rep §1.13–1.14 | SymPy：Freudenthal 递推、Weyl 维数公式与 ${\mathfrak{sl}}_3$ 权图；Lean：Verma 模括号与 Casimir 常数；同一李代数对应不同的群 | 调用卷一·第 6 章（$U \dashv$ 忘却）与卷三·第 12 章；输出至卷五·第 14–16 章 |
| 第 15 章 约化代数群、Hopf 代数、Hecke 代数与量子群 | Milne AG Ch. 1–4, 17；Milne LAG Part II；Etingof–Semenyakin §2–4；Belolipetsky–Paula Cap. 1 | SymPy：$U_q({\mathfrak{sl}}_2)$ 的 $R$-矩阵满足 Yang–Baxter 方程、三叶结 Jones 多项式、$\mathrm{GL}_3({\mathbb{F}}_2)$ 的 Bruhat 胞腔；Lean：逆序数计数；$\mu_p$ 在特征 $p$ 非约化 | 调用卷一·第 4、12 章；输出至卷五·第 13 章 Jones 多项式 |
| 第 16 章 同伦代数、Koszul 对偶与 André–Quillen 同调 | Loday–Vallette Ch. 1–4, 7, 9；Stacks Derived §14, 19, 29, 31；Stacks Algebra §134–138 | SymPy：二次对偶、Hilbert 级数关系与 Koszul 同调；Lean：分次复形 $d \circ d = 0$；Koszul 性的数值判据只是必要条件 | 调用卷一·第 14、17 章；输出至卷五·第 11 章有理同伦论 |
| 第 17 章 计算代数：Gröbner 基与数域算法 | Milne ANT Ch. 2–3；Milne FT Ch. 1, 4–5；Gathmann CA Ch. 7；Gathmann AG 例 6.35；Gröbner 基与 CAD 按标准内容 | SymPy：字典表示的 Buchberger 算法与 `sympy.groebner` 对照、${\mathbb{F}}_5$ 上 Cantor–Zassenhaus；投影未必闭 | 输出至卷二·第 1 章与卷九·第 16 章与卷十·第 11 章 |
| 第 18 章 形式化工程与 Lean 4 类型类架构 | MIL Ch. 1–2, 7–9；Loday–Vallette §4.1, 4.3.11 | Lean：核心语言自建幺半群、群、环与定理链，Mathlib 实例菱形与 `ring`、`abel`、`linear_combination`；SymPy：范式判定与 Gröbner 证书 | 调用卷一·第 9、14、16、18 章；输出至卷二·第 1 章证明论与 SMT |

  
  
  
**表 B.4：第七编（第 19–22 章）原著溯源与跨卷接口矩阵**

  
| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 19 章 代数组合：对称函数、Schubert 演算与组合 Hodge 理论 | Grinberg–Reiner Ch. 2；Schubert 多项式与 Adiprasito–Huh–Katz 拟阵 Chow 环按标准文献整理 | Python/SymPy：RSK 全双射（$n \le 6$）、Cauchy 恒等式、$S_3$ Schubert 乘法、$M(K_4)$ 与 $U_{3,5}$ 拟阵 Chow 环 HR 特征值检验 | 承接第 3 章 $S_n$ 表示与第 11 章 Grassmannian；呼应卷五·第 18 章 Hodge–Riemann 关系 |
| 第 20 章 丛代数、Kazhdan–Lusztig 理论与 Soergel 双模 | FWZ Cluster Ch. 1–6；Soergel 双模、KL 递推与 Elias–Williamson Hodge 理论按标准文献整理 | Python/SymPy：$A_2$ 五周期、$A_3$ 枚举 $84$ 有标号种子与 $9$ 变量、$B_2$ 六周期、$S_3/S_4$ 全部 KL 多项式与 $\underline{H}_{3412}, \underline{H}_{4231}$ bar-自对偶验证 | 承接第 4 章箭图突变、第 13 章 Dynkin 与第 15 章 Hecke 代数；衔接卷八·第 19 章散射图 |
| 第 21 章 高阶代数 $K$-理论、导出与谱代数几何 | Stacks Derived、Loday–Vallette（拓展）；Quillen $Q$/$+$-构造与 Lurie 谱代数几何按标准文献整理 | Python/SymPy：Dold–Kan 正向/逆向函子与单纯恒等式、Moore 复形、尖点曲线 $y^2 = x^3$ 导出相交数与 Tate $K_2({\mathbb{Q}})$ 核验 | 承接第 5 章 $K_0/K_1$ 与第 16 章同伦代数；呼应卷一·第 18 章 $\infty$-范畴 |
| 第 22 章 凝缩数学、动机上同调与 $\mathbb{A}^1$-同伦论 | Clausen–Scholze；MVW Motivic（含 $\mathbb{A}^1$-Euler 示性数与二次型计数按标准文献整理） | Python/SymPy：${\mathbb{Z}}_5$ Hensel 提升与射有限极限、Bézoutian 符号与 Fermat 三次曲面 $27$ 条直线在多素数下的 $\mathbb{A}^1$-度数验证 | 承接第 1、11–12 章二次型、概形/平展上同调与卷一·第 11 章 Topos |
