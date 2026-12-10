# 《超级数学》全六卷原典参考总库（SOURCES）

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
  - 测度与 $L^p$：Sheldon Axler (*Measure, Integration & Real Analysis*, Springer GTM 282 官方 CC BY-NC OA)；Terence Tao (*An Introduction to Measure Theory* 草稿)；Gerald Teschl (*Topics in Real and Functional Analysis*)。
  - 复分析与调和分析：Beck, Marchesi, Pixton & Sabalka (*A First Course in Complex Analysis*)；Terence Tao (*UCLA 246A/B Complex* & *247A/B Harmonic Analysis* 公开讲义)。
  - 泛函、谱论与算子代数：Gerald Teschl (*Mathematical Methods in Quantum Mechanics* & *Topics in Real and Functional Analysis*)；Vaughan Jones / Jesse Peterson (*Von Neumann Algebras* 公开讲义)。
  - PDE、变分与微局部：John K. Hunter (*Notes on PDE*)；Peter Olver (*Calculus of Variations* 讲义)；Maciej Zworski (*Semiclassical Analysis*, UCB 免费 PDF)；Richard Melrose (*Introduction to Microlocal Analysis*, MIT 讲义)。
  - 概率、遍历、随机分析与粗糙路径：Rick Durrett (*Probability: Theory and Examples*, 5th ed. 作者杜克主页免费 PDF)；Ramon van Handel (*Stochastic Calculus, Filtering, and Stochastic Control*)；Ilya Chevyrev & Andrey Kormilitzin (*A Primer on the Signature Method*, arXiv OA)。
- **【出版标杆】**：Stein & Shakarchi (*Princeton Lectures in Analysis* I–IV)、Folland、Big Rudin、Munkres、Kelley、Grafakos (GTM 249–250)、Haïm Brezis、Reed & Simon I–II、Lawrence C. Evans (GSM 19)、Gilbarg & Trudinger、Hörmander Vol. I、Le Gall (GTM 274) / Karatzas & Shreve、Friz & Hairer (*A Course on Rough Paths*)。
- **【代码镜像】**：Python (`SciPy`, `iisignature`) / Julia (`DifferentialEquations.jl` / SciML)。

---

## 第三卷《超级代数学》
- **【OA 可入库】**：
  - 高等线代与多重线代：Sheldon Axler (*Linear Algebra Done Right*, 4th ed. Springer OA)；Keith Conrad (*Expository Papers* — 张量/外代数/Clifford/Jordan/局部域/$p$-进)；Pete L. Clark (*Quadratic Forms* 讲义)。
  - 群、表示与环模同调：J.S. Milne (*Group Theory*, *A Primer of Commutative Algebra*, *Fields and Galois Theory*)；Pavel Etingof et al. (*Introduction to Representation Theory*, MIT/arXiv OA)；The Stacks Project (Ch. 10, 12–13)；Robert B. Ash (*Abstract Algebra*)。
  - 交换代数、代数数论与概形：J.S. Milne (*Algebraic Number Theory*, *Class Field Theory*)；Ravi Vakil (*The Rising Sea: Foundations of Algebraic Geometry*, Stanford 免费 PDF)；Andreas Gathmann (*Commutative Algebra* & *Algebraic Geometry*)。
  - 李理论、代数群与量子群：J.S. Milne (*Lie Algebras, Algebraic Groups, and Lie Groups*, *Algebraic Groups*)；Pavel Etingof (*Lie Groups and Lie Algebras*, MIT/arXiv OA)；Etingof & Schiffmann (*Lectures on Quantum Groups* 讲义)。
  - 同伦代数与算术前沿：Jean-Louis Loday & Bruno Vallette (*Algebraic Operads*, 作者免费 PDF)；J.S. Milne (*Elliptic Curves*, *Modular Forms*)；William Stein (*Modular Forms, a Computational Approach*, 官网免费)；Stephen Gelbart (*Elementary Introduction to the Langlands Program*, *Bull. AMS* OA)。
- **【出版标杆】**：Paolo Aluffi (*Algebra: Chapter 0*, GSM 104)、Dummit & Foote、Serge Lang、Serre (GTM 42, 67)、Weibel (*Homological Algebra*)、T.Y. Lam (GSM 67, GTM 131)、Atiyah–Macdonald、Neukirch、Hartshorne (GTM 52)、Humphreys (GTM 9)、Brian Hall (GTM 222)、Christian Kassel (GTM 155)、Silverman (GTM 106)、Cox–Little–O'Shea (UTM)。
- **【代码 / 形式化镜像】**：Lean 4 (`Mathematics in Lean`, `Formalising Mathematics`, `Mathlib`) + Python (`SymPy`)。

---

## 第四卷《超级几何学》
- **【OA 可入库】**：
  - 光滑流形、联络、Hodge 与指标定理：Liviu I. Nicolaescu (*Lectures on the Geometry of Manifolds* 早期讲义版 & *An Invitation to Morse Theory* 早期版)；Nigel Hitchin (*Differentiable Manifolds*, 牛津讲义)。
  - Riemann / 伪 Riemann / 辛几何：Wolfgang Ziller (*Riemannian Geometry*)；Peter Topping (*Lectures on the Ricci Flow*, 华威免费 PDF)；Sean Carroll (*Lecture Notes on GR*, `arXiv:gr-qc/9712019`)；Ana Cannas da Silva (*Lectures on Symplectic Geometry*, ETH 讲义 / `arXiv:math/0505366`)。
  - 代数拓扑与 $K$-理论：Allen Hatcher 三件套 (*Algebraic Topology*, *Vector Bundles and K-Theory*, *Spectral Sequences*)；J. Peter May (*A Concise Course in Algebraic Topology*)；Daniel S. Freed (*Bordism: Old and New*)。
  - 旋量、复几何与计算几何拓扑：José Figueroa-O'Farrill (*Spin Geometry*, 爱丁堡讲义)；Andrei Moroianu (*Lectures on Kähler Geometry*, arXiv OA)；Jean-Pierre Demailly (*Complex Analytic and Differential Geometry*, Institut Fourier 免费巨著)；Keenan Crane (*Discrete Differential Geometry*, CMU 免费)；Tamal K. Dey & Yusu Wang (*Computational Topology for Data Analysis*, 作者免费 PDF)。
- **【出版标杆】**：John M. Lee (GTM 218, 176)、Loring W. Tu (GTM 275)、Milnor (*Topology from the Differentiable Viewpoint*, *Morse Theory*)、Bott & Tu (GTM 82)、Peter Petersen (GTM 171)、McDuff & Salamon、Milnor & Stasheff、Lawson & Michelsohn (*Spin Geometry*)、Frank Warner (GTM 94)、Daniel Huybrechts、Berline–Getzler–Vergne。
- **【代码镜像】**：Python (`PyDEC`, `Ripser`/`Gudhi`, `Geomstats`) / Julia (`Ripserer.jl`)。

---

## 第五卷《超级计算理论》
- **【OA 可入库】**：
  - 组合与图论：Herbert Wilf (*generatingfunctionology*)；Philippe Flajolet & Robert Sedgewick (*Analytic Combinatorics*, INRIA/CUP 免费)；Richard Stanley (*Enumerative Combinatorics* Vol. 1 2nd ed. MIT PDF)；Yufei Zhao (*Graph Theory and Additive Combinatorics*, MIT 免费)；Daniel Spielman (*Spectral and Algebraic Graph Theory*, Yale 免费)；Hoory–Linial–Wigderson (*Expander Graphs*, *Bull. AMS* OA)；Reinhard Diestel (*Graph Theory*)。
  - 算法、组合优化与博弈：Jeff Erickson (*Algorithms*, CC-BY)；Alexander Schrijver (*A Course in Combinatorial Optimization*, 免费讲义)；Williamson & Shmoys (*The Design of Approximation Algorithms*, 康奈尔免费)；Noam Nisan et al. (*Algorithmic Game Theory*, CUP 免费) & Tim Roughgarden (CS364A 讲义)。
  - 逻辑、可计算性与复杂度：Open Logic Project (*Incompleteness and Computability*)；Peter Smith (*An Introduction to Gödel's Theorems*, 官网免费)；Boaz Barak (*Introduction to Theoretical Computer Science*, `introtcs.org`)；Sanjeev Arora & Boaz Barak (*Computational Complexity*, 普林斯顿草稿)；Salil Vadhan (*Pseudorandomness*)；Rao & Yehudayoff (*Communication Complexity*)；Ronald de Wolf (*Quantum Computing*, `arXiv:1907.09415`)；John Watrous (*Theory of Quantum Information*)。
  - 代数算法、编码与密码学：Victor Shoup (*A Computational Introduction to Number Theory and Algebra*)；Guruswami, Rudra & Sudan (*Essential Coding Theory*)；Dan Boneh & Victor Shoup (*A Graduate Course in Applied Cryptography*, `cryptobook.us`)；Justin Thaler (*Proofs, Arguments, and Zero-Knowledge*, 官网免费)；Chris Peikert (*A Decade of Lattice Cryptography*, IACR ePrint) & Oded Regev (*Lattices in CS*)。
- **【出版标杆】**：Alon & Spencer (*The Probabilistic Method*)、Korte & Vygen、James Oxley (*Matroid Theory*)、Enderton、Michael Sipser、Li & Vitányi、Stasys Jukna、von zur Gathen & Gerhard、Cover & Thomas、Katz & Lindell。
- **【代码镜像】**：Rust (`arkworks-rs`, `petgraph`) / Python (`fpylll`)。

---

## 第六卷《超级计算数学》
- **【OA 可入库】**：
  - AD、数值线代与张量：Yousef Saad (*Iterative Methods for Sparse Linear Systems*, 官方免费)；Mathieu Blondel & Vincent Roulet (*The Elements of Differentiable Programming*, `arXiv:2403.14606`) + Baydin et al. (JMLR OA)；Martinsson & Tropp (*Randomized Numerical Linear Algebra*, `arXiv:2002.01387`)；Kolda & Bader (*Tensor Decompositions*)；Jinchao Xu (*Multigrid Methods* 讲义)。
  - 逼近、数值 PDE 与 FEM：Trefethen (*ATAP* Chebfun 公开章节)；Langtangen & Linge (*Finite Difference Computing with PDEs*, Springer OA)；Endre Süli (*FEM Lecture Notes*, 牛津免费)；Anders Logg et al. (*The FEniCS Book*, OA)。
  - 凸分析与现代优化：Boyd & Vandenberghe (*Convex Optimization*, 斯坦福免费)；Sébastien Bubeck (*Convex Optimization: Algorithms and Complexity*, `arXiv:1405.4980`)；Elad Hazan (*Online Convex Optimization*, `arXiv:1909.05207`)；Boyd et al. (*ADMM*)；Nicolas Boumal (*Optimization on Smooth Manifolds*, 作者免费)；Garrigos & Gower (*Handbook of Convergence Theorems for SGD*, `arXiv:2301.11235`)。
  - 高维概率、采样、最优传输与统计极限：Roman Vershynin (*High-Dimensional Probability*, UCI 免费)；Joel Tropp (*Matrix Concentration Inequalities*, `arXiv:1501.01571`)；Terence Tao (*Topics in Random Matrix Theory* 草稿)；Levin & Peres (*Markov Chains and Mixing Times*, 作者免费)；Sinho Chewi (*Log-Concave Sampling*, 作者免费)；Gabriel Peyré & Marco Cuturi (*Computational Optimal Transport*, `arXiv:1803.00567`)；John Duchi (*Statistics and Information Theory*)；Francis Bach (*Learning Theory from First Principles*)；Shalev-Shwartz & Ben-David (*Understanding Machine Learning*)。
- **【出版标杆】**：Trefethen & Bau (*NLA*)、Golub & Van Loan、Nicholas Higham、Mallat (*Wavelet Tour*)、Hairer & Wanner (*Solving ODEs I–II*)、Hairer–Lubich–Wanner (*Geometric Numerical Integration*)、Randall LeVeque (*FVM*)、Rockafellar、Nesterov、Nocedal & Wright、Martin Wainwright (*High-Dimensional Statistics*)、Santambrogio / Villani。
- **【代码镜像】**：Julia (`DifferentialEquations.jl`, `Manopt.jl`) / Python (`JAX`, `Optax`, `OTT-JAX`)。
