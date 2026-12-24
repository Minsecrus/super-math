# 《超级数学》原典参考总库（SOURCES）

> **ADR-0001 目录映射注记**：以下按原六卷分类归档，现对应目录为：`vol1→vol01`、`vol2→vol03`、`vol3→vol04`、`vol4→vol05`、`vol5→vol09`、`vol6→vol10`（迁入 `vol02`/`vol06`/`vol07` 的章节原典沿用来源卷清单，新增卷扩充原典将分阶段补录）。

本库严格执行“**双层原典架构**”：
1. **【OA 可入库】**：作者主页、arXiv、Springer OA、TAC Reprint 或大学课程官方合法免费 PDF，可直接下载归档至各卷 `sources/` 目录（由各卷 `sources/MANIFEST.md` 索引，`.gitignore` 排除大文件二进制），作为逐定理与逐证明核校的一手蓝本。
2. **【出版标杆】**：学科公认传世教材，用于校准全书记号规范、叙事高度与最优证明路径。
3. **【代码 / 形式化镜像】**：各卷对应的现代编程语言与开源科学计算/证明生态。

---

## 第一卷《超级范畴论》
- **已入库 13 部【OA】**：详见 [`volumes/vol1-category-theory/sources/MANIFEST.md`](./volumes/vol1-category-theory/sources/MANIFEST.md)（Leinster ×2、Riehl、Riehl–Verity、Perrone、Milewski、Barr–Wells ×2、Loregian、Stacks Project Ch. 12、Eskenazi et al.、Freyd、Fong–Spivak）。
- **扩展【OA】**：Kelly (*Enriched CT*, TAC No. 10)、Leinster (*Higher Operads*)、Niu–Spivak (*Polynomial Functors*)、Lurie (*HTT/HA/Kerodon*)、HoTT Book (IAS OA)。
- **【出版标杆】**：Mac Lane (*CWM*, GTM 5)、Mac Lane–Moerdijk、Weibel、Bart Jacobs、Coecke–Kissinger。
- **【代码镜像】**：Haskell (GHC) / TypeScript。

---

## 第二卷《超级分析学》
- **【OA 可入库】**：
  - 集合与拓扑：Open Logic Project (*Sets, Logic, Computation*)；Allen Hatcher (*Notes on Introductory Point-Set Topology*)；Hunter & Nachtergaele (*Applied Analysis*)。
  - 测度、GMT 与 $L^p$：Sheldon Axler (*Measure, Integration & Real Analysis*, Springer GTM 282 官方 CC BY-NC OA)；Terence Tao (*An Introduction to Measure Theory* 草稿)；Leon Simon (*Introduction to Geometric Measure Theory*, Stanford Math 285 OA)；Gerald Teschl (*Topics in Real and Functional Analysis*)。
  - 复分析、多复变与调和分析：Beck, Marchesi, Pixton & Sabalka (*A First Course in Complex Analysis*)；Jiří Lebl (*Tasty Bits of Several Complex Variables*, CC BY-NC-SA OA)；Stephan Ramon Garcia (*The Prime Number Theorem as a Capstone in a Complex Analysis Course*, `arXiv:2005.12694`)；Terence Tao (*UCLA 246A/B Complex* & *247A/B Harmonic Analysis* 公开讲义)。
  - 泛函、谱论与算子代数：Gerald Teschl (*Mathematical Methods in Quantum Mechanics* & *Topics in Real and Functional Analysis*)；Vaughan Jones / Jesse Peterson (*Von Neumann Algebras* 公开讲义)。
  - 动力系统、PDE、变分与微局部：Gerald Teschl (*Ordinary Differential Equations and Dynamical Systems*, AMS GSM 140 作者 OA)；John K. Hunter (*Notes on PDE*)；Peter Olver (*Calculus of Variations* 讲义)；Crandall, Ishii & Lions (*User's Guide to Viscosity Solutions*, *Bull. AMS* OA)；Maciej Zworski (*Lectures on Microlocal Analysis*) & Dyatlov–Zworski (*Scattering Resonances*)；Richard Melrose (*Introduction to Microlocal Analysis*, MIT 讲义)。
  - 概率、遍历、随机分析与粗糙路径：Rick Durrett (*Probability: Theory and Examples*, 5th ed. 作者杜克主页免费 PDF)；Ramon van Handel (*Stochastic Calculus, Filtering, and Stochastic Control*)；Ilya Chevyrev & Andrey Kormilitzin (*A Primer on the Signature Method*, arXiv OA)；Martin Hairer (*Introduction to Regularity Structures*, arXiv OA)。
- **【出版标杆】**：Stein & Shakarchi (*Princeton Lectures in Analysis* I–IV)、Folland、Big Rudin、Munkres、Kelley、Evans & Gariepy (*Measure Theory and Fine Properties of Functions*)、Francesco Maggi (*Sets of Finite Perimeter*)、Otto Forster (*Riemann Surfaces*)、Montgomery & Vaughan (*Multiplicative Number Theory I*)、Grafakos (GTM 249–250)、Haïm Brezis、Reed & Simon I–II、Brin & Stuck / Katok & Hasselblatt (*Dynamical Systems*)、Lawrence C. Evans (GSM 19)、Gilbarg & Trudinger、Alberto Bressan (*Hyperbolic Conservation Laws*)、Terence Tao (*Nonlinear Dispersive Equations*)、Hörmander Vol. I、Le Gall (GTM 274) / Karatzas & Shreve / Bertoin (*Lévy Processes*)、Friz & Hairer (*A Course on Rough Paths*)。
- **【代码镜像】**：Python (`NumPy`/`SciPy`, `JAX`/`Diffrax`, `iisignature`)。

---

## 第三卷《超级代数学》
- **【OA 可入库】**：
  - 高等线代与多重线代：Sheldon Axler (*Linear Algebra Done Right*, 4th ed. Springer OA)；Keith Conrad (*Expository Papers* — 张量/外代数/Clifford/Jordan/局部域/$p$-进)；Pete L. Clark (*Quadratic Forms* 讲义)。
  - 群、表示与环模同调：J.S. Milne (*Group Theory*, *A Primer of Commutative Algebra*, *Fields and Galois Theory*)；Mikhail Belolipetsky & Gisele Teixeira Paula (*An Introduction to Geometric Group Theory*, `arXiv:2409.17797`)；Pavel Etingof et al. (*Introduction to Representation Theory*, MIT/arXiv OA)；William Crawley-Boevey (*Lectures on Representations of Quivers*, Bielefeld OA)；The Stacks Project (Ch. 10, 12–13)。
  - 交换代数、代数数论与概形：J.S. Milne (*Algebraic Number Theory*, *Class Field Theory*, *Lectures on Étale Cohomology*)；Ravi Vakil (*The Rising Sea: Foundations of Algebraic Geometry*, Stanford 免费 PDF)；Andreas Gathmann (*Commutative Algebra* & *Algebraic Geometry*)。
  - 李理论、代数群与量子群：J.S. Milne (*Lie Algebras, Algebraic Groups, and Lie Groups*, *Algebraic Groups*)；Pavel Etingof (*Lie Groups and Lie Algebras*, MIT/arXiv OA)；Etingof & Semenyakin (*A Brief Introduction to Quantum Groups*, arXiv OA)。
  - 同伦代数与算术前沿：Jean-Louis Loday & Bruno Vallette (*Algebraic Operads*, 作者免费 PDF)；J.S. Milne (*Elliptic Curves*, *Modular Forms*)；William Stein (*Modular Forms, a Computational Approach*, 官网免费)；Edward Frenkel (*Langlands Program, Trace Formulas, and their Geometrization*, arXiv OA)。
- **【出版标杆】**：Paolo Aluffi (*Algebra: Chapter 0*, GSM 104)、Dummit & Foote、Serge Lang、Bridson & Haefliger (*Metric Spaces of Non-Positive Curvature*)、Fulton & Harris (GTM 129)、Bruce Sagan (*The Symmetric Group*)、Derksen & Weyman (*Quiver Representations*)、Serre (GTM 42, 67)、Davey & Priestley (*Lattices and Order*)、Weibel (*Homological Algebra*)、T.Y. Lam (GSM 67, GTM 131)、Atiyah–Macdonald、David Eisenbud (GTM 150)、Bruns & Herzog (*Cohen–Macaulay Rings*)、Neukirch、Hartshorne (GTM 52)、Bochnak–Coste–Roy (*Real Algebraic Geometry*)、Humphreys (GTM 9)、Brian Hall (GTM 222)、Christian Kassel (GTM 155)、Silverman (GTM 106)、Cox–Little–O'Shea (UTM)。
- **【代码 / 形式化镜像】**：Lean 4 (`Mathematics in Lean`, `Formalising Mathematics`, `Mathlib`) + Python (`SymPy`)。

---

## 第四卷《超级几何学》
- **【OA 可入库】**：
  - 光滑流形、联络、Hodge 与指标定理：Liviu I. Nicolaescu (*Lectures on the Geometry of Manifolds* 早期讲义版 & *An Invitation to Morse Theory* 早期版)；Nigel Hitchin (*Differentiable Manifolds*, 牛津讲义)。
  - Riemann / 伪 Riemann / 度量与辛几何：Wolfgang Ziller (*Riemannian Geometry*)；Peter Topping (*Lectures on the Ricci Flow*, 华威免费 PDF)；Sean Carroll (*Lecture Notes on GR*, `arXiv:gr-qc/9712019`)；Stephanie Alexander, Vitali Kapovitch & Anton Petrunin (*Alexandrov Geometry: Foundations*, `arXiv:1903.08539`)；John Lott & Cédric Villani (*Ricci Curvature for Metric-Measure Spaces via Optimal Transport*, `arXiv:math/0412127`)；Ana Cannas da Silva (*Lectures on Symplectic Geometry*, ETH 讲义 / `arXiv:math/0505366`)；Bruno Martelli (*An Introduction to Geometric Topology*, `arXiv:1610.02592` OA)；Jennifer Hom (*Lecture Notes on Heegaard Floer Homology*, `arXiv:2008.01836`)。
  - 代数拓扑与 $K$-理论：Allen Hatcher 三件套 (*Algebraic Topology*, *Vector Bundles and K-Theory*, *Spectral Sequences*)；J. Peter May (*A Concise Course in Algebraic Topology*)；Kathryn Hess (*Rational Homotopy Theory: A Brief Introduction*, `arXiv:math/0604626`)；Daniel S. Freed (*Bordism: Old and New*)。
  - 旋量、复几何与计算几何拓扑：José Figueroa-O'Farrill (*Spin Geometry*, 爱丁堡讲义)；Andrei Moroianu (*Lectures on Kähler Geometry*, arXiv OA)；Jean-Pierre Demailly (*Complex Analytic and Differential Geometry*, Institut Fourier 免费巨著)；Keenan Crane (*Discrete Differential Geometry*, CMU 免费)；Tamal K. Dey & Yusu Wang (*Computational Topology for Data Analysis*, 作者免费 PDF)。
- **【出版标杆】**：John M. Lee (GTM 218, 176)、Loring W. Tu (GTM 275)、Milnor (*Topology from the Differentiable Viewpoint*, *Morse Theory*, *h-Cobordism Theorem*)、Bott & Tu (GTM 82)、Peter Petersen (GTM 171)、Burago–Burago–Ivanov (*A Course in Metric Geometry*, GSM 33)、Cédric Villani (*Optimal Transport: Old and New*)、McDuff & Salamon (*Symplectic Topology* & *J-holomorphic Curves*)、Audin & Damian (*Morse Theory and Floer Homology*)、Félix–Halperin–Thomas (*Rational Homotopy Theory*, GTM 205)、Lickorish (*Knot Theory*, GTM 175)、Thurston (*Three-Dimensional Geometry and Topology*)、Farb & Margalit (*Mapping Class Groups*)、Donaldson & Kronheimer (*The Geometry of Four-Manifolds*)、Milnor & Stasheff、Lawson & Michelsohn (*Spin Geometry*)、Frank Warner (GTM 94)、Daniel Huybrechts / Griffiths & Harris、Berline–Getzler–Vergne、de Berg et al. (*Computational Geometry*)。
- **【代码镜像】**：Python (`PyDEC`, `Ripser`/`Gudhi`, `Geomstats`)。

---

## 第五卷《超级计算理论》
- **【OA 可入库】**：
  - 组合、加性组合与布尔分析：Herbert Wilf (*generatingfunctionology*)；Philippe Flajolet & Robert Sedgewick (*Analytic Combinatorics*, INRIA/CUP 免费)；Richard Stanley (*Enumerative Combinatorics* Vol. 1 2nd ed. MIT PDF)；Yufei Zhao (*Graph Theory and Additive Combinatorics*, MIT 免费)；Ryan O'Donnell (*Analysis of Boolean Functions*, 作者官网 OA)；Oded Goldreich (*Introduction to Property Testing*, 作者草稿 OA)；Daniel Spielman (*Spectral and Algebraic Graph Theory*, Yale 免费)；Hoory–Linial–Wigderson (*Expander Graphs*, *Bull. AMS* OA)。
  - 算法、组合优化与博弈：Jeff Erickson (*Algorithms*, CC-BY)；Alexander Schrijver (*A Course in Combinatorial Optimization*, 免费讲义)；Williamson & Shmoys (*The Design of Approximation Algorithms*, 康奈尔免费)；Noam Nisan et al. (*Algorithmic Game Theory*, CUP 免费) & Tim Roughgarden (CS364A 讲义)。
  - 逻辑、可计算性、复杂度与量子信息：Open Logic Project (*Incompleteness and Computability*)；Peter Smith (*An Introduction to Gödel's Theorems*, 官网免费)；Boaz Barak (*Introduction to Theoretical Computer Science*, `introtcs.org`)；Sanjeev Arora & Boaz Barak (*Computational Complexity*, 普林斯顿草稿)；Amir Shpilka & Amir Yehudayoff (*Arithmetic Circuits: A Survey*, FnT TCS OA)；Salil Vadhan (*Pseudorandomness*)；Ronald de Wolf (*Quantum Computing*, `arXiv:1907.09415`)；John Watrous (*Theory of Quantum Information*)；Daniel Gottesman (*Surviving as a Quantum Computer in a Classical World*, 作者 QEC 公开讲义)。
  - 代数算法、编码与现代密码学：Victor Shoup (*A Computational Introduction to Number Theory and Algebra*)；Guruswami, Rudra & Sudan (*Essential Coding Theory*)；Dan Boneh & Victor Shoup (*A Graduate Course in Applied Cryptography*, `cryptobook.us`)；Justin Thaler (*Proofs, Arguments, and Zero-Knowledge*, 官网免费)；Evans, Kolesnikov & Rosulek (*A Pragmatic Introduction to Secure Multi-Party Computation*, OA)；Chris Peikert (*A Decade of Lattice Cryptography*, IACR ePrint) & Oded Regev (*Lattices in CS*)。
- **【出版标杆】**：Reinhard Diestel (*Graph Theory*)、Alon & Spencer (*The Probabilistic Method*)、Korte & Vygen、James Oxley (*Matroid Theory*)、Nancy Lynch (*Distributed Algorithms*)、Enderton、Bradley & Manna (*The Calculus of Computation*)、Baier & Katoen (*Principles of Model Checking*)、Neil Immerman (*Descriptive Complexity*)、Jan Krajíček (*Proof Complexity*)、Michael Sipser、Li & Vitányi、Stasys Jukna、Rao & Yehudayoff (*Communication Complexity*)、Cygan et al. (*Parameterized Algorithms*)、von zur Gathen & Gerhard、Cover & Thomas、Katz & Lindell。
- **【代码镜像】**：Rust (`arkworks-rs`, `petgraph`) / Python (`fpylll`)。

---

## 第六卷《超级计算数学》
- **【OA 可入库】**：
  - AD、数值线代与张量：Yousef Saad (*Iterative Methods for Sparse Linear Systems*, 官方免费)；Mathieu Blondel & Vincent Roulet (*The Elements of Differentiable Programming*, `arXiv:2403.14606`) + Baydin et al. (JMLR OA)；Martinsson & Tropp (*Randomized Numerical Linear Algebra*, `arXiv:2002.01387`)；Kolda & Bader (*Tensor Decompositions*)；Jinchao Xu & Ludmil Zikatanov (*Algebraic Multigrid Methods*, `arXiv:1611.01917`)。
  - 逼近、数值 PDE、高维积分与 UQ：Trefethen (*ATAP* Chebfun 公开章节)；Langtangen & Linge (*Finite Difference Computing with PDEs*, Springer OA)；Endre Süli (*FEM Lecture Notes*, 牛津免费)；Anders Logg et al. (*The FEniCS Book*, OA)；Art B. Owen (*Monte Carlo Theory, Methods and Examples* & *Practical Quasi-Monte Carlo Integration*, Stanford 作者 OA)；Michael B. Giles (*Multilevel Monte Carlo Methods*, *Acta Numerica* OA)；Simo Särkkä & Lennart Svensson (*Bayesian Filtering and Smoothing*, 2nd ed. 作者 OA)；Rasmussen & Williams (*Gaussian Processes for Machine Learning*, 官网 OA)。
  - 凸分析、现代优化与序列决策：Boyd & Vandenberghe (*Convex Optimization*, 斯坦福免费)；Sébastien Bubeck (*Convex Optimization: Algorithms and Complexity*, `arXiv:1405.4980`)；Elad Hazan (*Online Convex Optimization*, `arXiv:1909.05207`)；Boyd et al. (*ADMM*)；Nicolas Boumal (*Optimization on Smooth Manifolds*, 作者免费)；Garrigos & Gower (*Handbook of Convergence Theorems for SGD*, `arXiv:2301.11235`)；Tor Lattimore & Csaba Szepesvári (*Bandit Algorithms*, 作者 OA)；Sutton & Barto (*Reinforcement Learning*, 2nd ed. OA)。
  - 高维概率、采样、最优传输、统计与深度学习理论：Roman Vershynin (*High-Dimensional Probability*, UCI 免费)；Joel Tropp (*Matrix Concentration Inequalities*, `arXiv:1501.01571`)；Terence Tao (*Topics in Random Matrix Theory* 草稿)；Levin & Peres (*Markov Chains and Mixing Times*, 作者免费)；Sinho Chewi (*Log-Concave Sampling*, 作者免费)；David M. Blei et al. (*Variational Inference: A Review for Statisticians*, `arXiv:1601.00670`)；Gabriel Peyré & Marco Cuturi (*Computational Optimal Transport*, `arXiv:1803.00567`)；Yang Song et al. (*Score-Based Generative Modeling through SDEs*, `arXiv:2011.13456`) & Yaron Lipman et al. (*Flow Matching Guide and Code*, `arXiv:2412.06264`)；John Duchi (*Statistics and Information Theory*)；Francis Bach (*Learning Theory from First Principles*)；Shalev-Shwartz & Ben-David (*Understanding Machine Learning*)；Roberts, Yaida & Hanin (*The Principles of Deep Learning Theory*, `arXiv:2106.10165`)。
- **【出版标杆】**：Trefethen & Bau (*NLA*)、Golub & Van Loan、Tim Davis (*Direct Methods for Sparse Linear Systems*)、Toselli & Widlund (*Domain Decomposition Methods*)、C.T. Kelley (*Iterative Methods for Linear and Nonlinear Equations*)、Nicholas Higham、Mallat (*Wavelet Tour*)、Hairer & Wanner (*Solving ODEs I–II*)、Hairer–Lubich–Wanner (*Geometric Numerical Integration*)、Kloeden & Platen (*Numerical Solution of SDEs*)、Randall LeVeque (*FVM*)、Rüdiger Verfürth (*A Posteriori Error Estimation for FEM*)、Rockafellar、Nesterov、Nocedal & Wright、Conforti–Cornuéjols–Zambelli (*Integer Programming*)、Dimitri Bertsekas (*Dynamic Programming and Optimal Control*)、Shun-ichi Amari (*Information Geometry and Its Applications*)、Martin Wainwright (*High-Dimensional Statistics*)、Santambrogio / Villani。
- **【代码镜像】**：Python (`JAX`, `Optax`, `OTT-JAX`, `SciPy`/`FEniCS`, `PyManopt`)。
