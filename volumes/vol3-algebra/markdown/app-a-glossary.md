# 附录 A 代数学核心术语中英对照与“数学—Lean 4”速查词典

本附录按全卷六编结构汇总代数学核心术语的中英文名称、关键定义或结论，以及对应的 Lean 4 / Mathlib 名称、SymPy 函数与典型反例，便于阅读文献、检索 Mathlib 或编写符号计算脚本时速查。表中 Lean 名称均以 ASCII 形式给出，SymPy 函数名以 `sympy` 1.14 为准。

## A.1 第一编：线性骨架、群论与表示论（第 1–3 章）

  
  
  
**表 A.1：第一编核心术语与“数学—Lean 4 / SymPy”速查表（上：第 1–2 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 最小多项式与 Cayley–Hamilton | Minimal Polynomial / Cayley–Hamilton | $m_T$ 生成 $\operatorname{ker}(k[x] \to \operatorname{End} V)$；$\chi_T(T) = 0$，故 $m_T \mid \chi_T$ 且二者不可约因子相同 | `minpoly`、`LinearMap.aeval_self_charpoly`；SymPy `Matrix.charpoly` |
| Jordan 标准型 | Jordan Normal Form | $\chi_T$ 分裂时 $T$ 相似于 Jordan 块直和；块的个数与大小由 $\dim\operatorname{ker}(T - \lambda)^j$ 决定 | SymPy `Matrix.jordan_form`；$n \ge 4$ 时 $\chi$ 与 $m$ 相同仍可不相似 |
| 有理标准型与不变因子 | Rational Canonical Form / Invariant Factors | $V_T \cong \bigoplus_i k[x]/(d_i)$，$d_1 \mid \cdots \mid d_r$，是相似的完全不变量 | 对 $xI - A$ 取 Smith 型：SymPy `smith_normal_form` |
| Jordan–Chevalley 分解 | Jordan–Chevalley Decomposition | $T = S + N$，$S$ 半单、$N$ 幂零、$SN = NS$，且 $S, N$ 都是 $T$ 的多项式 | $S, N$ 可在定义 $T$ 的完全域上取得 |
| 谱分解、极分解与奇异值分解 | Spectral / Polar Decomposition / SVD | 正规（实对称）算子酉（正交）对角化；$T = UP$，$A = U\Sigma V^*$，奇异值为 $\sqrt{\lambda_i(A^*A)}$ | `LinearMap.IsSymmetric.eigenvectorBasis`；SymPy `Matrix.singular_values` |
| Perron–Frobenius 定理 | Perron–Frobenius Theorem | 不可约非负阵的谱半径 $r = \rho(A) > 0$ 是单特征值，对应严格正特征向量；本原阵仅 $r$ 在谱圆上 | 上三角可约阵（如 $2\times 2$ Jordan 块）无严格正特征向量；循环置换阵周期 $> 1$ |
| Schur 补 | Schur Complement | 分块阵 $M$（对角块 $A, D$、非对角块 $B, C$）中 $M/A = D - CA^{-1}B$；$\det M = \det A \det(M/A)$，对称阵正定 $\iff A > 0$ 且 $M/A > 0$ | 给出对称阵分块合同化简；要求左上块 $A$ 可逆 |
| Sylvester 惯性定理 | Sylvester's Law of Inertia | 实二次型合同于 $\langle 1^{(p)}, (-1)^{(s)}, 0^{(z)}\rangle$，$(p, s, z)$ 唯一 | SymPy 合同对角化读惯性指数 |
| Cartan–Dieudonné 定理 | Cartan–Dieudonné Theorem | $\operatorname{char} k \ne 2$ 时，$n$ 维非退化二次空间上任一等距是至多 $n$ 个反射之积 | 实数域与有限域皆适用；$\mathrm{SO}(V)$ 由偶数个反射生成 |
| Witt 消去与 Witt 环 | Witt Cancellation / Witt Ring | $q \oplus q_1 \cong q \oplus q_2 \Rightarrow q_1 \cong q_2$；$W({\mathbb{C}}) \cong {\mathbb{Z}}/2$，$W({\mathbb{R}}) \cong {\mathbb{Z}}$ | 特征 $2$ 下失效：${\mathbb{F}}_2$ 上 $x^2 + xy + y^2$ 不可对角化 |
| Pfister 型与 Hasse–Witt 不变量 | Pfister Form / Hasse–Witt Invariant | $\langle\!\langle a_1, \dots, a_m\rangle\!\rangle = \bigotimes_i \langle 1, -a_i\rangle$ 可乘且迷向即双曲；$s(q) = \prod_{i<j}[(a_i, a_j)_k] \in \operatorname{Br}_2(k)$ | 与四元数/八元数范数对应；$s(q)$ 区分同维同判别式二次型 |
| 张量积与外代数 | Tensor Product / Exterior Algebra | 双线性映射的泛对象；$\dim \bigwedge^k V = \binom{n}{k}$，$\det$ 是顶次外幂上的作用 | `TensorProduct R M N`、`ExteriorAlgebra`；$e_1 \otimes e_1 + e_2 \otimes e_2$ 非纯张量 |
| Clifford 代数与 Spin 群 | Clifford Algebra / Spin Group | $T(V)/(v \otimes v - q(v))$，维数 $2^n$，${\mathbb{Z}}/2$-分次；$\mathrm{Spin}(n) \to \mathrm{SO}(n)$ 为二重覆叠 | `CliffordAlgebra Q`；$\operatorname{C\ell}({\mathbb{R}}^2, -x^2-y^2) \cong \mathbb{H}$ |
| 轨道–稳定子与 Burnside 引理 | Orbit–Stabilizer / Burnside's Lemma | $\|Gx\| = [G : \operatorname{Stab} x]$；轨道数 $= \frac{1}{\|G\|}\sum_g \|X^g\|$ | `MulAction.orbit`、`MulAction.stabilizer`；项链计数 |
| Sylow 定理 | Sylow Theorems | Sylow $p$-子群存在且共轭，$n_p \equiv 1 \pmod p$，$n_p \mid m$ | `Sylow p G`；$A_4$ 无 $6$ 阶子群 |
| 转移同态与 Burnside 正规 $p$-补 | Transfer / Burnside Normal $p$-Complement | $V_{G \to H} \colon G \to H^{\mathrm{ab}}$；若 $P \in \operatorname{Syl}_p(G)$ 落在 $Z(N_G(P))$ 内，则 $G = K \rtimes P$（$p \nmid \|K\|$） | `MonoidHom.transfer`；推出阶无平方因子的有限群皆可解 |
| 合成列与可解群 | Composition Series / Solvable Group | Jordan–Hölder：合成因子计重数唯一；有限可解群的合成因子均为素数阶循环群 | SymPy `composition_series`；合成因子不决定群 |
| 有限单群分类定理（CFSG） | Classification of Finite Simple Groups | 有限单群必为 ${\mathbb{Z}}/p$、$A_n$（$n \ge 5$）、16 族 Lie 型单群（含 Tits 群）或 26 个散在单群之一 | Feit–Thompson 奇阶定理启动分类；魔群 $\|\mathbb{M}\| \approx 8.08 \times 10^{53}$ |
| 自由群与群展示 | Free Group / Presentation | $F(X)$ 是遗忘函子的左伴随之值；$\langle S \mid R\rangle = F(S)/\langle\!\langle R\rangle\!\rangle$；自由群的子群自由 | `FreeGroup`、`PresentedGroup`；SymPy `free_group` |
| 拟等距与双曲群 | Quasi-isometry / Hyperbolic Group | Švarc–Milnor 引理；$\delta$-细三角形，Dehn 算法解字问题 | $\mathrm{SL}_2({\mathbb{Z}}) \cong {\mathbb{Z}}/4 *_{{\mathbb{Z}}/2} {\mathbb{Z}}/6$；乒乓引理给出自由子群 |
| 顺从群、性质 (T)、多项式增长与 Tits 择一 | Amenable / Property (T) / Gromov / Tits Alternative | 顺从 $\iff$ Følner 集；性质 (T) 禁止无不动点的几乎不变向量；多项式增长 $\iff$ 几乎幂零；有限生成线性群几乎可解或含 $F_2$ | $F_2$ 不顺从；$\mathrm{SL}_3({\mathbb{Z}})$ 具性质 (T) 而非顺从；顺从且具性质 (T) 必有限 |

  
  
  
**表 A.2：第一编核心术语与“数学—Lean 4 / SymPy”速查表（下：第 3 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| Maschke 定理与 Schur 引理 | Maschke's Theorem / Schur's Lemma | $\operatorname{char} k \nmid \|G\|$ 时完全可约；$k$ 代数闭时 $\operatorname{End}_G(V) = k$ | `Representation`、`MonoidAlgebra`；${\mathbb{F}}_p[{\mathbb{Z}}/p]$ 不可分解而非单 |
| 特征标正交关系 | Orthogonality Relations | $\langle \chi_V, \chi_W\rangle = \dim\operatorname{Hom}_G(V, W)$；不可约表示个数等于共轭类数，$\sum (\dim V_i)^2 = \|G\|$ | $D_4$ 与 $Q_8$ 的特征标表相同 |
| Burnside $p^a q^b$ 定理 | Burnside's $p^a q^b$ Theorem | 阶为 $p^a q^b$ 的有限群皆可解；关键引理：非交换单群无素数幂阶的非平凡共轭类 | 利用代数整数与特征标第二正交关系；$\|A_5\| = 2^2 \cdot 3 \cdot 5$ 含三素因子 |
| Frobenius 互反律 | Frobenius Reciprocity | $\operatorname{Hom}_G(\operatorname{Ind}_H^G W, V) \cong \operatorname{Hom}_H(W, \operatorname{Res}_H^G V)$，即 $\operatorname{Ind} \dashv \operatorname{Res}$ | 卷一·第 8 章 Kan 扩张的特例 |
| Clifford 理论、射影表示与 Schur 乘子 | Clifford Theory / Projective Rep / Schur Multiplier | $\operatorname{Res}^G_N V \cong e\bigoplus_{g \in G/I_G(W)} {}^g W$；射影表示由 $2$-上闭链分类，障碍落在 Schur 乘子 $M(G) = H^2(G, {\mathbb{C}}^\times)$ | $M(S_n) \cong {\mathbb{Z}}/2$（$n \ge 4$）对应二重覆叠 $\widetilde S_n$；$D_4$ 的 $M(D_4) \cong {\mathbb{Z}}/2$ |
| Specht 模与钩长公式 | Specht Module / Hook Length Formula | $S^\lambda$（$\lambda \vdash n$）给出 $S_n$ 全部不可约表示；$f^\lambda = n!/\prod h(i,j)$ | Python 比对钩长公式与标准 Young 表计数 |
| Schur–Weyl 对偶 | Schur–Weyl Duality | $V^{\otimes n} \cong \bigoplus_\lambda S_\lambda V \otimes S^\lambda$ | $({\mathbb{C}}^3)^{\otimes 3}$：$27 = 10 + 16 + 1$ |
| Jacobi–Trudi 与 Littlewood–Richardson | Jacobi–Trudi / Littlewood–Richardson Rule | $s_\lambda = \det(h_{\lambda_i - i + j}) = \det(e_{\lambda'_i - i + j})$；$s_\mu s_\nu = \sum_\lambda c^\lambda_{\mu\nu} s_\lambda$ 由偏斜半标准格子词表计数 | $c^\lambda_{\mu\nu}$ 同时控制 $\mathrm{GL}(V)$ 张量积分解与 $\operatorname{Ind}_{S_m \times S_n}^{S_{m+n}}(S^\mu \boxtimes S^\nu)$ |
| Brauer 特征标、分解矩阵与 Cartan 矩阵 | Brauer Character / $D, C$ Matrices | $p$-正则元上提升特征值求和；分解阵 $D$ 记录常不可约模的模 $p$ 合成因子，Cartan 阵 $C = D^{\mathsf T} D$ | 不可约 Brauer 特征标个数 $= p$-正则共轭类数；$p$-块与亏群 |

## A.2 第二编：环论、模论、箭图表示与同调代数（第 4–6 章）

  
  
  
**表 A.3：第二编核心术语与“数学—Lean 4 / SymPy”速查表（上：第 4 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 素理想与极大理想 | Prime / Maximal Ideal | $R/{\mathfrak{p}}$ 为整环、$R/{\mathfrak{m}}$ 为域；Zorn 引理保证极大理想存在 | `Ideal.IsPrime`、`Ideal.IsMaximal` |
| 因子分解阶梯 | ED $\subset$ PID $\subset$ UFD | Gauss 引理：$R$ 为 UFD 则 $R[x]$ 为 UFD | `UniqueFactorizationMonoid`；${\mathbb{Z}}[x]$ 是 UFD 非 PID，${\mathbb{Z}}[\sqrt{-5}]$ 非 UFD |
| Ore 条件与 Goldie 定理 | Ore Condition / Goldie's Theorem | 右 Ore 整环存在右分式除环；半素右 Goldie 环 $\iff$ 存在半单 Artin 经典右分式环 $Q(R)$ | 自由代数 $k\langle x, y\rangle$ 不满足 Ore 条件；右 Noether 整环皆为右 Ore 整环 |
| Jacobson 根与 Nakayama 引理 | Jacobson Radical / Nakayama's Lemma | $J(R)$ 为全体极大左理想之交；$M$ 有限生成且 $J(R)M = M \Rightarrow M = 0$ | `Ideal.jacobson`；有限生成条件不可省 |
| Artin–Wedderburn 定理 | Artin–Wedderburn Theorem | 半单环 $\cong \prod_i M_{n_i}(D_i)$，$D_i$ 为除环 | ${\mathbb{C}}[S_3] \cong {\mathbb{C}} \times {\mathbb{C}} \times M_2({\mathbb{C}})$ |
| Morita 等价 | Morita Equivalence | $R\text{-}{\mathbf{Mod}} \simeq S\text{-}{\mathbf{Mod}} \iff S \cong \operatorname{End}_R(P)^{\mathrm{op}}$（$P$ 为有限生成投射生成元）；特别地 $R \sim_M M_n(R)$ | 保持中心、半单性、Noether 性与 $K_0$，但不保持交换性 |
| 中心单代数与 Brauer 群 | Central Simple Algebra / Brauer Group | $A \otimes_k \bar k \cong M_n(\bar k)$；$\operatorname{Br}({\mathbb{R}}) \cong {\mathbb{Z}}/2$，$\operatorname{Br}({\mathbb{C}}) = \operatorname{Br}({\mathbb{F}}_q) = 0$ | `Quaternion Real`；四元数代数 $(a, b)_k$ |
| Hurwitz 1, 2, 4, 8 定理与八元数 | Hurwitz 1, 2, 4, 8 Theorem / Octonions | 有限维实赋范可除代数仅 ${\mathbb{R}}, {\mathbb{C}}, \mathbb{H}, \mathbb{O}$ 四类；Cayley–Dickson 倍增构造八元数 $\mathbb{O}$（交错非结合） | 16 维十六元数出现零因子；证明借助 Clifford 代数周期 $8$ |
| Azumaya 代数 | Azumaya Algebra | 交换环 $R$ 上有限生成忠实投射代数 $A$，使 $A \otimes_R A^{\mathrm{op}} \xrightarrow{\sim} \operatorname{End}_R(A)$；模 Morita 等价给出 $\operatorname{Br}(R)$ | 逐极大理想纤维均为中心单代数；几何上嵌入 $H^2_{\text{ét}}(X, {\mathbb{G}_m})$ |
| 箭图表示与 Gabriel 定理 | Quiver Representation / Gabriel's Theorem | 有限表示型 $\iff$ 底图为 ADE 型；不可分解表示 $\leftrightarrow$ Tits 型的正根 | SymPy：$A_3$ 恰有 $6$ 个正根；仿射型箭图为无穷型 |
| 丛代数与箭图突变 | Cluster Algebra / Quiver Mutation | 顶点突变 $\mu_k$ 满足交换关系 $x_k x'_k = \prod x_i + \prod x_j$；Laurent 现象：丛变量均为初始丛的 Laurent 多项式 | 有限型连通箭图丛代数恰由 ADE 型 Dynkin 图分类；$A_2$ 突变呈五周期 |
| Birkhoff 表示与 Stone 对偶 | Birkhoff Representation / Stone Duality | 有限分配格同构于并不可约元的下集格；布尔代数与 Stone 空间反等价 | `BooleanAlgebra`、`BooleanRing`；无限布尔代数以超滤子为点 |

  
  
  
**表 A.4：第二编核心术语与“数学—Lean 4 / SymPy”速查表（下：第 5–6 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| PID 上模结构定理 | Structure Theorem over a PID | $M \cong R^r \oplus \bigoplus_i R/(d_i)$，$d_1 \mid \cdots \mid d_s$；初等因子形式等价 | SymPy `smith_normal_form`；$360$ 阶阿贝尔群的分类 |
| 投射、内射与平坦模 | Projective / Injective / Flat Module | 投射 $=$ 自由模的直和项；Baer 判准；PID 上内射 $=$ 可除；平坦 $\iff \operatorname{Tor}_1(R/I, M) = 0$ | `Module.Projective`、`Module.Flat`；${\mathbb{Q}}$ 平坦而非投射 |
| $\operatorname{Tor}$ 与 $\operatorname{Ext}$ | Tor and Ext | 由投射分解定义的导出函子；$\operatorname{Tor}_1^{\mathbb{Z}}({\mathbb{Z}}/m, {\mathbb{Z}}/n) \cong {\mathbb{Z}}/\gcd(m, n)$；$\operatorname{Ext}^1$ 分类扩张 | SymPy：由 Smith 型读出 $\operatorname{Tor}$ 与 $\operatorname{Ext}$ |
| 代数 $K$-理论（$K_0, K_1, K_2, K_n$） | Algebraic $K$-Theory ($K_0, K_1, K_2, K_n$) | $K_0(R)$ 为投射模 Grothendieck 群；$K_1 = \mathrm{GL}(R)/E(R)$；$K_2 = H_2(E(R), {\mathbb{Z}})$；Quillen $+$/$Q$-构造给出高阶 $K_n(R)$ | Dedekind 整环 $K_0({\mathcal{O}}_K) \cong {\mathbb{Z}} \oplus \operatorname{Cl}(K)$；域上 $K_2(F)$ 由 Matsumoto 定理刻画 |
| 群上同调 | Group Cohomology | $H^n(G, M) = \operatorname{Ext}^n_{{\mathbb{Z}}[G]}({\mathbb{Z}}, M)$；$H^1$ 为交叉同态模主交叉同态，$H^2$ 分类扩张 | NumPy：$\dim_{{\mathbb{F}}_2} H^2({\mathbb{Z}}/2 \times {\mathbb{Z}}/2, {\mathbb{F}}_2) = 3$ |
| 群同调、Tate 上同调与杯积 | Group Homology / Tate Cohomology / Cup Product | $H_n(G, M) = \operatorname{Tor}_n^{{\mathbb{Z}}[G]}({\mathbb{Z}}, M)$，$H_2(G, {\mathbb{Z}}) \cong (R \cap [F,F])/[F,R]$；Tate 经范数拼接 $H_n$ 与 $H^n$；杯积赋予 $H^*(G, R)$ 分次交换环结构 | 有限群的 Tate 上同调对一切 $n \in {\mathbb{Z}}$ 定义；杯积满足分次 Leibniz 律 |
| 周期性与膨胀–限制 | Periodicity / Inflation–Restriction | 循环群上同调 $2$-周期；$0 \to H^1(G/N, M^N) \to H^1(G, M) \to H^1(N, M)^{G/N}$ 正合 | Hilbert 定理 90 即 $H^1(G, L^\times) = 0$ |
| Hochschild 上同调 | Hochschild Cohomology | $\mathit{HH}^n(A, M) = \operatorname{Ext}^n_{A^e}(A, M)$；$\mathit{HH}^0$ 为中心，$\mathit{HH}^1$ 为外导子，$\mathit{HH}^2$ 分类无穷小形变 | 可分代数高阶消失；HKR：多项式代数 $\mathit{HH}^n \cong \bigwedge^n_A \operatorname{Der}_k A$ |
| 循环同调与 Connes SBI 序列 | Cyclic Homology / Connes SBI Sequence | Connes $B$-算子构成双复形定义 $HC_n(A)$；SBI 长正合列 $\cdots \to HH_n \xrightarrow{I} HC_n \xrightarrow{S} HC_{n-2} \xrightarrow{B} HH_{n-1} \to \cdots$ | 非交换几何中的 de Rham 上同调类比；光滑交换代数 $HC_n$ 含 $\Omega^n/d\Omega^{n-1}$ |
| LHS 谱序列 | Lyndon–Hochschild–Serre Spectral Sequence | $E_2^{p,q} = H^p(G/N, H^q(N, M)) \Rightarrow H^{p+q}(G, M)$；五项正合列 | ${\mathbb{Z}}/p^2$ 与 ${\mathbb{Z}}/p \times {\mathbb{Z}}/p$ 的 $E_2$ 页相同而上同调不同 |

## A.3 第三编：域扩张、Galois 理论与实代数基础（第 7–8 章）

  
  
  
**表 A.5：第三编核心术语与“数学—Lean 4 / SymPy”速查表（第 7–8 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 塔定律与极小多项式 | Tower Law / Minimal Polynomial | $[L:K] = [L:M][M:K]$；$K(\alpha) \cong K[x]/(m_\alpha)$ | `minpoly`；SymPy `minimal_polynomial` |
| 分裂域与代数闭包 | Splitting Field / Algebraic Closure | 均存在且在同构意义下唯一 | `Polynomial.SplittingField`、`AlgebraicClosure` |
| 超越次数 | Transcendence Degree | 超越基的基数不依赖于选取（交换引理） | 代数闭域由特征与超越次数分类 |
| 可分性与完全域 | Separability / Perfect Field | $f$ 可分 $\iff \gcd(f, f') = 1$；特征 $0$ 域与有限域完全 | ${\mathbb{F}}_p(t)$ 上 $x^p - t$ 不可约而不可分 |
| 正规扩张与 Galois 扩张 | Normal / Galois Extension | 有限扩张 Galois $\iff$ 正规且可分 $\iff \|\operatorname{Aut}_K L\| = [L:K] \iff K = L^{\operatorname{Aut}_K L}$ | `IsGalois`；Artin 引理 |
| Galois 基本定理 | Fundamental Theorem of Galois Theory | $H \mapsto L^H$ 是子群格与中间域格的反序双射，正规子群对应正规扩张 | `IsGalois.intermediateFieldEquivSubgroup`；$x^4 - 2$ 与 $D_4$ |
| 有限域 | Finite Field | ${\mathbb{F}}_{p^n}$ 唯一，${\mathbb{F}}_q^\times$ 循环，$\operatorname{Gal}({\mathbb{F}}_{q^n}/{\mathbb{F}}_q) = \langle\operatorname{Frob}_q\rangle$ | `GaloisField p n`；SymPy `factor_list(f, modulus=p)` |
| 分圆多项式 | Cyclotomic Polynomial | $\Phi_n$ 在 ${\mathbb{Q}}$ 上不可约，$\operatorname{Gal}({\mathbb{Q}}(\zeta_n)/{\mathbb{Q}}) \cong ({\mathbb{Z}}/n)^\times$ | `Polynomial.cyclotomic`；SymPy `cyclotomic_poly` |
| 根式可解 | Solvability by Radicals | 特征 $0$ 时 $f$ 根式可解 $\iff$ $\operatorname{Gal}(f)$ 可解 | $x^5 - 6x + 3$ 的 Galois 群为 $S_5$；SymPy `galois_group` |
| 判别式与预解三次式 | Discriminant / Resolvent Cubic | $\Delta$ 为平方 $\iff \operatorname{Gal}(f) \subseteq A_n$；四次式由预解三次式区分五种 Galois 群 | SymPy `discriminant`、`factor` |
| 微分 Galois 理论与 Picard–Vessiot | Differential Galois Theory / Picard–Vessiot | 线性 ODE 的分裂域 $E/K$（不增常数）对应线性代数群 $\operatorname{Gal}_\partial(E/K) \le \mathrm{GL}_n(C)$；Kolchin：Liouville 可积 $\iff G^\circ$ 可解 | Airy 方程 $y'' - xy = 0$ 的微分 Galois 群为 $\mathrm{SL}_2({\mathbb{C}})$，不可初等积分求解 |
| Hilbert 定理 90 | Hilbert's Theorem 90 | 循环扩张中 $\operatorname{N}(\alpha) = 1 \Rightarrow \alpha = \beta/\sigma\beta$；一般地 $H^1(G, L^\times) = 0$ | 加法形式导出 Artin–Schreier 理论 |
| Kummer 与 Artin–Schreier 理论 | Kummer / Artin–Schreier Theory | $\mu_n \subset K$ 时循环 $n$ 次扩张形如 $K(\sqrt[n]{a})$；特征 $p$ 下 $p$ 次循环扩张由 $x^p - x - a$ 给出 | 无单位根时 $x^n - a$ 的不可约性需排除 $a \in -4K^4$ |
| 射有限群与 Krull 拓扑 | Profinite Group / Krull Topology | 无限 Galois 对应只对闭子群成立；$\operatorname{Gal}(\bar{\mathbb{F}}_q/{\mathbb{F}}_q) \cong \hat{\mathbb{Z}}$ | 存在指数有限的非闭子群 |
| 实闭域与 Hilbert 第 17 问题 | Real Closed Field / Hilbert's 17th Problem | $R$ 实闭 $\iff -1 \notin R^2$ 且 $R(\sqrt{-1})$ 代数闭；半正定多项式是有理函数的平方和 | Motzkin 多项式半正定却非多项式平方和 |

## A.4 第四编：交换代数、代数数论与现代代数几何（第 9–13 章）

  
  
  
**表 A.6：第四编核心术语与“数学—Lean 4 / SymPy”速查表（上：第 9–11 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 局部化与 Nakayama 引理 | Localization / Nakayama's Lemma | $S^{-1}A$ 的泛性质与正合性；$IM = M$ 且 $M$ 有限生成 $\Rightarrow$ 存在 $a \in I$ 使 $(1 + a)M = 0$ | `Localization`、`IsLocalization` |
| Hilbert 基定理与准素分解 | Hilbert Basis Theorem / Primary Decomposition | Noether 环上的多项式环 Noether；理想是有限个准素理想之交，相伴素理想唯一 | `Polynomial.isNoetherianRing`；$(x^2, xy) = (x) \cap (x^2, y)$ |
| 整扩张与零点定理 | Integral Extension / Nullstellensatz | Lying over、Going-up；Noether 正规化；$I(V(I)) = \sqrt{I}$ | Rabinowitsch 技巧 |
| 平坦 Going-down 与局部判据 | Flat Going-Down / Local Criterion | 平坦同态满足 Going-down；局部同态中 $M$ $A$-平坦 $\iff \operatorname{Tor}_1^A(\kappa, M) = 0$；纤维正则元可切片保持平坦 | 纤维维数公式 $\dim B = \dim A + \dim(B/{\mathfrak{m}} B)$；光滑态射平坦性的代数基础 |
| Krull 维数与主理想定理 | Krull Dimension / Principal Ideal Theorem | $\dim k[x_1, \dots, x_n] = n$；含 $(a)$ 的极小素理想高度 $\le 1$ | SymPy：由 Hilbert 函数读出维数与次数 |
| Artin–Rees 引理与完备化 | Artin–Rees Lemma / Completion | $I^nM \cap N = I^{n-c}(I^cM \cap N)$（$n \ge c$）；Krull 交定理 | 非 Noether 环中 $\bigcap_n I^n$ 可以非零 |
| Cohen 结构定理 | Cohen Structure Theorem | 完备 Noether 局部环是 $k[\![x_1,\dots,x_n]\!]$（等特征）或 Cohen 环上幂级数环（混合特征）的商；等特征完备正则局部环 $\cong k[\![x_1,\dots,x_d]\!]$ | 形式邻域中正则点唯一；完全剩余域下 Cohen 环即 Witt 向量环 $W(\kappa)$ |
| 正则序列与 Koszul 复形 | Regular Sequence / Koszul Complex | 正则序列的 Koszul 复形是 $A/(x)$ 的自由分解 | SymPy：$(x, y, z)$ 正则而 $(xy, xz)$ 不正则 |
| 深度与 Auslander–Buchsbaum 公式 | Depth / Auslander–Buchsbaum Formula | $\operatorname{depth} M = \min\{i : \operatorname{Ext}^i(\kappa, M) \ne 0\}$；$\operatorname{pd} M + \operatorname{depth} M = \operatorname{depth} A$ | Hilbert 合冲定理：$\operatorname{gl.dim} k[x_1, \dots, x_n] = n$ |
| 正则局部环与 Cohen–Macaulay 环 | Regular Local Ring / Cohen–Macaulay Ring | 正则 $\iff \operatorname{gl.dim} < \infty$；CM 即 $\operatorname{depth} = \dim$ | $k[x,y,z,w]/((x,y) \cap (z,w))$ 不是 CM |
| Dedekind 整环 | Dedekind Domain | Noether、整闭、维数 $1$；非零理想唯一分解为素理想之积 | `IsDedekindDomain`；$6 = 2 \cdot 3 = (1+\sqrt{-5})(1-\sqrt{-5})$ |
| 类群与单位定理 | Class Group / Unit Theorem | Minkowski 界给出 $h_K < \infty$；${\mathcal{O}}_K^\times \cong \mu_K \times {\mathbb{Z}}^{r+s-1}$ | `ClassGroup`；$\operatorname{Cl}({\mathbb{Q}}(\sqrt{-5})) \cong {\mathbb{Z}}/2$ |
| 连分数、Roth 与 Lindemann–Weierstrass | Continued Fractions / Roth / Lindemann–Weierstrass | 二次无理数连分数周期；Roth：代数无理数仅有有限个 $\|\alpha - p/q\| < q^{-2-\varepsilon}$；互异代数数 $\alpha_i$ 使 $e^{\alpha_i}$ 在 ${\overline{\mathbb{Q}}}$ 上线性无关 | 推出 $e, \pi$ 超越与化圆为方不可解；Thue 方程仅有有限整数解 |
| Dedekind–Kummer、Hilbert 分歧与循环型 | Dedekind–Kummer / Hilbert Ramification / Cycle-Type | $1 \to I_{\mathfrak{P}} \to D_{\mathfrak{P}} \to \operatorname{Gal}(\kappa_{\mathfrak{P}}/\kappa_{\mathfrak{p}}) \to 1$，$G_0 \trianglerighteq G_1 \trianglerighteq \cdots$ 刻画驯/野分歧；Dedekind：$f \bmod p$ 因子次数给出 $\operatorname{Frob}_{\mathfrak{P}}$ 轮换型 | SymPy `factor_list(f, modulus=p)`；$D_{\mathfrak{P}}$ 恒可解 |
| $p$ 进数与 Hensel 引理 | $p$-adic Numbers / Hensel's Lemma | $\|f(a)\|_p < \|f'(a)\|_p^2 \Rightarrow$ Newton 迭代收敛到唯一的根 | `PadicInt`；Selmer 三次型局部可解而整体不可解 |
| Adèle、Idèle、Tate 论文与 Brauer–Manin | Adèles / Idèles / Tate's Thesis / Brauer–Manin | ${\mathbb{A}}_K = \prod'_v (K_v, {\mathcal{O}}_v)$ 局部紧且 ${\mathbb{A}}_K/K, C_K^1$ 紧；Tate 论文以 Adèle Fourier 分析证 $\zeta_K, L(s,\chi)$ 函数方程；$X(K) \subseteq X({\mathbb{A}}_K)^{\operatorname{Br}}$ | Brauer–Manin 障碍解释 Selmer 曲线局部–整体失效；Skorobogatov 曲面表明障碍未必完全 |

  
  
  
**表 A.7：第四编核心术语与“数学—Lean 4 / SymPy”速查表（下：第 12–13 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 素谱与概形 | Prime Spectrum / Scheme | ${\mathcal{O}}(D(f)) = R_f$；仿射概形范畴反等价于 ${\mathbf{CRing}}$ | `PrimeSpectrum`、`AlgebraicGeometry.Scheme` |
| $\operatorname{Proj}$、${\mathcal{O}}(n)$ 与 Bézout 定理 | Proj / Twisting Sheaf / Bézout's Theorem | $\Gamma({\mathbb{P}}^n, {\mathcal{O}}(d)) = S_d$（$d \ge 0$）；$d$ 次与 $e$ 次平面曲线计重数交于 $de$ 点 | SymPy 结式计算相交重数 |
| 分离、真态射与赋值判据 | Separated / Proper / Valuative Criteria | 分离 $\iff \Delta$ 闭浸入，真 $=$ 分离 $+$ 有限型 $+$ 普遍闭；赋值判据：$\operatorname{Spec} K \to X$ 至多唯一延拓（分离）/ 恰唯一延拓（真）至 $\operatorname{Spec} R$ | 双原点仿射直线不分离；${\mathbb{A}}^1$ 不真而 ${\mathbb{P}}^n$ 真 |
| Weil 除子与 Cartier 除子 | Weil / Cartier Divisor | 局部 UFD 时 $\operatorname{Cl} = \operatorname{Pic}$；$\operatorname{Cl}({\mathbb{P}}^n) \cong {\mathbb{Z}}$（$n \ge 1$） | 锥 $xy = z^2$：$\operatorname{Cl} \cong {\mathbb{Z}}/2$ 而 $\operatorname{Pic} = 0$ |
| 一般吹胀、Hironaka、MMP 与环面簇 | General Blow-up / Hironaka / MMP / Toric Variety | $\operatorname{Bl}_Z X = \operatorname{Proj} \bigoplus \mathcal{I}^d$ 使 $\mathcal{I}{\mathcal{O}}_{\widetilde X}$ 可逆；特征 $0$ 存在奇点消解；Mori 锥定理驱动 MMP；扇 $\Sigma$ 组合编码环面簇 $X_\Sigma$ | 完备/光滑环面簇对应全空间/幺模单纯扇；特征 $p$ 消解一般仍开放 |
| 层上同调与 Serre 对偶 | Sheaf Cohomology / Serre Duality | $H^i({\mathbb{P}}^n, {\mathcal{O}}(d))$ 仅在 $i = 0, n$ 时可能非零；$H^i(F) \cong H^{n-i}(F^\vee \otimes \omega)^\vee$ | 仿射概形上准凝聚层高阶上同调消失 |
| Stein 分解、Zariski 主定理与 GAGA | Stein Factorization / Zariski's Main Theorem / GAGA | 真态射分解为连通纤维真态射 $+$ 有限态射；准有限分离态射可开嵌入有限态射；${\mathbb{C}}$ 上真概形凝聚层及其上同调与解析情形等价 | ${\mathbb{A}}^1 \setminus \{0\} \hookrightarrow {\mathbb{A}}^1$ 示出 ZMT 中开嵌入不可略 |
| 相交理论、Chow 环与 GRR | Intersection Theory / Chow Ring / GRR | $A^*(X) = \bigoplus A^p(X)$ 按有理等价模循环；Chern 类满足分裂原理；GRR：$\operatorname{ch}(f_!\mathcal{F})\operatorname{td}(T_Y) = f_*(\operatorname{ch}(\mathcal{F})\operatorname{td}(T_X))$ | 对曲线与点 $Y = \operatorname{Spec} k$ 退化为 Hirzebruch–Riemann–Roch 与古典 RR |
| Riemann–Roch 与 Riemann–Hurwitz | Riemann–Roch / Riemann–Hurwitz | $\ell(D) - \ell(K - D) = \deg D + 1 - g$；$2g_X - 2 = n(2g_Y - 2) + \deg R$ | 平面 $d$ 次光滑曲线亏格 $(d-1)(d-2)/2$ |
| 平展上同调与 Weil 猜想 | Étale Cohomology / Weil Conjectures | 曲线 $Z(T) = P(T)/((1-T)(1-qT))$，$P$ 的倒数根绝对值为 $\sqrt q$ | Python：由 $N_1, \dots, N_g$ 预测其余 $N_m$ |
| 六函子形式与 Verdier 对偶 | Six-Functor Formalism / Verdier Duality | $\otimes^{\mathbb{L}}, R\mathcal{H}\!\mathit{om}, f^*, Rf_*, Rf_!, f^!$；$Rf_! \dashv f^!$，$\mathbb{D}_X(\mathcal{F}) = R\mathcal{H}\!\mathit{om}(\mathcal{F}, a^!{\mathbb{Q}}_\ell)$，光滑 $d$ 维簇给出 $H^i_c(X)^\vee \cong H^{2d-i}(X, {\mathbb{Q}}_\ell(d))$ | $\mathbb{D}_X$ 保持的自对偶 $t$-结构之心为反常层范畴 |
| 模空间、DM 叠与 Artin 叠 | Moduli Space / DM and Artin Stacks | 存在非平凡自同构阻碍精细模空间存在；DM 叠有平展图册（有限惯性群），Artin 叠有光滑图册（代数群惯性） | $\mathcal{M}_g$（$g \ge 2$）为 DM 叠，而 $\mathrm{Bun}_G$ 与 $[X/G]$ 为 Artin 叠 |

## A.5 第五编：李理论、约化代数群与量子对称（第 14–16 章）

  
  
  
**表 A.8：第五编核心术语与“数学—Lean 4 / SymPy”速查表（上：第 14–15 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 可解与幂零李代数 | Solvable / Nilpotent Lie Algebra | Engel：$\operatorname{ad}$-幂零则幂零；Lie：特征 $0$ 代数闭域上可解李代数有公共特征向量 | `LieAlgebra.IsSolvable`、`LieRing.IsNilpotent` |
| Killing 型与 Cartan 判据 | Killing Form / Cartan's Criteria | $\kappa(x, y) = \operatorname{tr}(\operatorname{ad} x \, \operatorname{ad} y)$；半单 $\iff \kappa$ 非退化 | 特征 $p$ 下 Lie 定理失效 |
| Weyl 完全可约定理 | Weyl's Complete Reducibility | 半单李代数的有限维表示完全可约（Casimir 元证明） | Verma 模说明有限维条件不可去 |
| Chevalley–Eilenberg 上同调与 Whitehead 引理 | Chevalley–Eilenberg / Whitehead's Lemmas | $C^n({\mathfrak{g}}, M) = \operatorname{Hom}_k(\bigwedge^n{\mathfrak{g}}, M)$；特征 $0$ 半单李代数对有限维模有 $H^1({\mathfrak{g}}, M) = H^2({\mathfrak{g}}, M) = 0$ | 分别蕴含 Weyl 完全可约定理与 Levi 分解；$H^2({\mathfrak{g}}, k)$ 分类中心扩张 |
| 根系与 Weyl 群 | Root System / Weyl Group | ${\mathfrak{g}} = {\mathfrak{h}} \oplus \bigoplus_\alpha {\mathfrak{g}}_\alpha$；$s_\alpha(\beta) = \beta - \langle\beta, \alpha^\vee\rangle\alpha$ | SymPy 根串算法：$E_8$ 有 $120$ 个正根 |
| Cartan 矩阵与 Dynkin 图 | Cartan Matrix / Dynkin Diagram | $a_{ij} = \langle\alpha_i, \alpha_j^\vee\rangle$；分类 $A_n, B_n, C_n, D_n, E_{6,7,8}, F_4, G_2$ | $\|W(E_8)\| = 696\,729\,600$ |
| Coxeter 群 | Coxeter Group | $\langle s_i \mid (s_is_j)^{m_{ij}}\rangle$；交换条件；$S_n$ 中长度即逆序数 | `CoxeterSystem` |
| 实半单 Cartan 与 Iwasawa 分解 | Real Semisimple Cartan / Iwasawa Decomposition | Cartan 对合 $\theta$ 给出 ${\mathfrak{g}} = \mathfrak{k} \oplus \mathfrak{p}$；Iwasawa 分解 ${\mathfrak{g}} = \mathfrak{k} \oplus \mathfrak{a} \oplus \mathfrak{n}$ 与群级微分同胚 $G = KAN$ | $\mathrm{SL}_n({\mathbb{R}}) = \mathrm{SO}(n) \cdot A \cdot N$ 即矩阵 Gram–Schmidt QR 分解 |
| Kac–Moody 与 Virasoro 代数 | Kac–Moody / Virasoro Algebra | 广义 Cartan 矩阵通过 Serre 关系定义 ${\mathfrak{g}}(A)$；未扭仿射李代数 $\widehat{\mathfrak{g}} = L{\mathfrak{g}} \oplus {\mathbb{C}} K \oplus {\mathbb{C}} d$；Virasoro 为 Witt 代数的中心扩张 | Sugawara 构造在非临界水平给出 $\mathrm{Vir}$ 作用，中心荷 $c = k\dim{\mathfrak{g}}/(k+h^\vee)$ |
| 李群、指数映射与 BCH 公式 | Lie Group / Exponential Map / BCH | $\log(e^Xe^Y) = X + Y + \frac12[X,Y] + \frac1{12}([X,[X,Y]] + [Y,[Y,X]]) + \cdots$ | $\mathrm{SU}(2) \to \mathrm{SO}(3)$：同一李代数对应不同的群 |
| 泛包络代数与 PBW 定理 | Universal Enveloping Algebra / PBW | $U$ 是遗忘函子的左伴随；有序单项式构成基，$\operatorname{gr} U({\mathfrak{g}}) \cong \operatorname{Sym}({\mathfrak{g}})$ | `UniversalEnvelopingAlgebra` |
| Verma 模与最高权定理 | Verma Module / Highest Weight Theorem | $M(\lambda) = U({\mathfrak{g}}) \otimes_{U({\mathfrak{b}})} {\mathbb{C}}_\lambda$；有限维不可约表示 $\leftrightarrow$ 支配整权 | ${\mathfrak{sl}}_2$：$V(n)$ 的权为 $n, n-2, \dots, -n$ |
| BGG 范畴 $\mathcal{O}$ 与 BGG 互反律 | BGG Category $\mathcal{O}$ / BGG Reciprocity | 有限生成、${\mathfrak{h}}$-半单且局部 $U({\mathfrak{n}}^+)$-有限的 ${\mathfrak{g}}$-模；投射覆盖有 Verma 旗，且 $(P(\lambda) : M(\mu)) = [M(\mu) : L(\lambda)]$ | ${\mathfrak{sl}}_2$ 主块 $\mathcal{O}_0$ 中 $P(-2)$ 含 $M(0)$ 与 $M(-2)$ 各一次 |
| Weyl 特征标公式 | Weyl Character Formula | $\operatorname{ch} L(\lambda) = \sum_w \operatorname{sgn}(w) e^{w(\lambda+\rho)} / \sum_w \operatorname{sgn}(w) e^{w\rho}$；维数公式 | SymPy Freudenthal 递推：${\mathfrak{sl}}_3$ 的 $L(2,1)$ 维数为 $15$ |
| Peter–Weyl 与 Borel–Weil | Peter–Weyl / Borel–Weil | $L^2(K) \cong \widehat\bigoplus V \otimes V^*$；旗簇上线丛的整体截面实现不可约表示 | $H^0({\mathbb{P}}^1, {\mathcal{O}}(n)) \cong V(n)$ |
| Harish-Chandra $({\mathfrak{g}}, K)$-模 | Harish-Chandra $({\mathfrak{g}}, K)$-Module | 同时具兼容 ${\mathfrak{g}}$-作用与局部有限 $K$-作用的模；实半单群不可约酉表示的 $K$-有限向量是容许不可约 $({\mathfrak{g}}, K)$-模 | 将无穷维 Banach/Hilbert 群表示代数化，衔接实李群与自守表示 |

  
  
  
**表 A.9：第五编核心术语与“数学—Lean 4 / SymPy”速查表（下：第 16 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 仿射群概形与 Hopf 代数 | Affine Group Scheme / Hopf Algebra | $G \mapsto {\mathcal{O}}(G)$ 给出与交换 Hopf 代数的反等价；对极 $S$ 是反同态 | `HopfAlgebra`；$\mu_p$ 在特征 $p$ 下非光滑（坐标环含幂零元） |
| 经典不变量理论（Reynolds / Molien / CST） | Classical Invariant Theory / Reynolds / Molien / CST | 线性约化群作用的不变量环 $A^G$ 有限生成（Reynolds 算子）；Molien 公式给出 $H_{k[V]^G}(t)$；CST：$k[V]^G$ 为多项式环 $\iff G$ 由伪反射生成 | Nagata 构造幺幂群反例否定 Hilbert 第 14 问题；Weyl 群不变量环为多项式环 |
| GIT 与 Hilbert–Mumford 判据 | GIT / Hilbert–Mumford Criterion | 射影 GIT 商 $X/\!\!/_{\!L}\,G = \operatorname{Proj} R(X, L)^G$ 分类半稳定点的闭轨道；数值判据由全部单参数子群权 $\mu^L(x, \lambda) \ge 0$（对非平凡 $\lambda$ 有 $> 0$）判定半稳定（稳定） | 稳定开集 $X^{\mathrm{s}}$ 上给出几何商；构造模空间的核心工具 |
| Bruhat 分解 | Bruhat Decomposition | $\mathrm{GL}_n = \bigsqcup_{w \in S_n} BwB$；$\|\mathrm{GL}_n({\mathbb{F}}_q)\| = \|B\|\sum_w q^{\ell(w)}$ | $\mathrm{GL}_3({\mathbb{F}}_2)$：$168 = 8 \cdot 21$ |
| Hecke 代数与量子群 | Hecke Algebra / Quantum Group | $(T_i - q)(T_i + 1) = 0$ 加辫关系；$U_q({\mathfrak{sl}}_2)$ 及其泛 $R$-矩阵 | $q$ 为单位根时 Hecke 代数可不半单 |
| Kazhdan–Lusztig 多项式 | Kazhdan–Lusztig Polynomials | Hecke 代数自对偶基 $C'_w = q^{-\ell(w)/2}\sum_{y \le w} P_{y,w}(q) T_y$；KL 猜想用 $P_{y,w}(1)$ 给出范畴 $\mathcal{O}$ 中 Verma 模的合成重数 | $P_{y,w}$ 系数非负，几何上是 Schubert 簇局部交上同调的 Poincaré 多项式 |
| $D$-模与 Riemann–Hilbert 对应 | $D$-Modules / Riemann–Hilbert Correspondence | 光滑簇上微分算子环层 $\mathcal{D}_X$ 的模；Beilinson–Bernstein 局部化连通 $\mathcal{O}$ 与旗簇 $\mathcal{D}$-模；正则完整 $\mathcal{D}$-模经 $\mathrm{DR}$ 等价于反常层 | 特征簇的维数受 Bernstein 不等式 $\dim \mathrm{Ch}(\mathcal{M}) \ge \dim X$ 控制 |
| Yang–Baxter 方程与 Jones 多项式 | Yang–Baxter Equation / Jones Polynomial | $R_{12}R_{13}R_{23} = R_{23}R_{13}R_{12}$；辫群表示经 Markov 迹给出纽结不变量 | SymPy 验证 YBE；三叶结 $t + t^3 - t^4$ |

## A.6 第六编：同伦代数、算术几何与计算形式化前沿（第 17–20 章）

  
  
  
**表 A.10：第六编核心术语与“数学—Lean 4 / SymPy”速查表（上：第 17–18 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| DGA 与拟同构 | DGA / Quasi-isomorphism | $d^2 = 0$ 且满足分次 Leibniz 律；拟同构诱导上同调同构 | Koszul 复形是 $k$ 在 $k[x_1, \dots, x_n]$ 上的 DGA 分解 |
| 导出张量积 | Derived Tensor Product | $M \otimes^{\mathbf{L}}_A N = P \otimes_A N$（$P \to M$ 为半自由分解），$H_n = \operatorname{Tor}_n$ | 普通张量积不保持拟同构 |
| 二次对偶与 Koszul 代数 | Quadratic Dual / Koszul Algebra | $A^! = T(V^*)/(R^\perp)$；$\operatorname{Sym}(V)^! = \bigwedge(V^*)$；Koszul 时 $H_A(t)H_{A^!}(-t) = 1$ | SymPy 检验 Hilbert 级数关系（仅为必要条件） |
| Bar–Cobar 与扭曲态射 | Bar–Cobar / Twisting Morphism | $\operatorname{Hom}(\Omega C, A) \cong \operatorname{Tw}(C, A) \cong \operatorname{Hom}(C, BA)$ | $H_*(BA) \cong \operatorname{Tor}^A_*(k, k)$ |
| 算畴的 Koszul 对偶 | Koszul Duality of Operads | $\mathrm{Com}^! = \mathrm{Lie}$，$\mathrm{Ass}^! = \mathrm{Ass}$ | 卷一·第 14 章算畴 |
| 余切复形与 André–Quillen 同调 | Cotangent Complex / André–Quillen Homology | $H_0({\mathbb{L}}_{B/A}) = \Omega_{B/A}$；光滑 $\iff {\mathbb{L}}_{B/A}$ 拟同构于投射模 $\Omega_{B/A}$ | 完全交：${\mathbb{L}} \simeq [I/I^2 \to \Omega_P \otimes B]$ |
| 导出代数几何与导出概形 | Derived Algebraic Geometry / Derived Scheme | 以单纯交换环（特征 $0$ 为 CDGA）替代普通环定义导出仿射概形 $\operatorname{Spec}(A_\bullet)$；导出纤维积保留 $\operatorname{Tor}_i$ 高阶相交信息 | 经典纤维积忽略过量相交，导出结构层 $\pi_i({\mathcal{O}})$ 复原 Serre 交数 |
| 椭圆曲线群律与 $j$-不变量 | Group Law / $j$-invariant | $E(k) \cong \operatorname{Pic}^0(E)$；$j = 1728 \cdot 4a^3/(4a^3 + 27b^2)$ | $j$ 相同仅说明在 $\bar k$ 上同构（扭曲） |
| Mordell–Weil 定理与 Hasse 界 | Mordell–Weil Theorem / Hasse Bound | $E(K)$ 有限生成；$\|\#E({\mathbb{F}}_q) - q - 1\| \le 2\sqrt q$ | Python 实现群律并求点的阶 |
| 阿贝尔簇、复乘与 Faltings 定理 | Abelian Variety / Complex Multiplication / Faltings | 真连通光滑群概形（群律自动交换），复情形为带 Riemann 形式的紧复环面；CM 即 $\operatorname{End}(E) \supsetneq {\mathbb{Z}}$；Faltings：数域上亏格 $g \ge 2$ 曲线仅有有限有理点 | CM 椭圆曲线的 $j$-不变量生成虚二次域的 Hilbert 类域；Faltings 原证依赖 Tate 猜想与 Shafarevich 猜想 |
| 模形式与 Hecke 算子 | Modular Form / Hecke Operator | 价公式给出 $\dim M_k(\mathrm{SL}_2({\mathbb{Z}}))$；$T_mT_n = \sum_{d \mid (m,n)} d^{k-1}T_{mn/d^2}$ | 权 $2$ 的 Eisenstein 级数不是模形式 |
| 模性定理与 Langlands 纲领 | Modularity Theorem / Langlands Program | $L(E, s) = L(f, s)$，$f$ 为水平 $N$ 的新形式；$\mathrm{GL}_1$ 情形即 Artin 互反律 | 导子 $11$：$a_p$ 与 $q\prod(1-q^n)^2(1-q^{11n})^2$ 的系数吻合 |
| Iwasawa、$p$-进 Hodge 与 Shimura 簇 | Iwasawa / $p$-adic Hodge / Shimura Variety | ${\mathbb{Z}}_p$-扩张类群由 $\Lambda \cong {\mathbb{Z}}_p[\![T]\!]$ 模控制，$e_n = \mu p^n + \lambda n + \nu$；Fontaine 周期环与类完美空间倾斜等价；Shimura 簇 $G({\mathbb{Q}})\backslash(X \times G({\mathbb{A}}_{{\mathbb{Q}},f})/K)$ 几何实现 Langlands 对应 | Iwasawa 主猜想将特征理想等同于 $p$-进 $L$-函数；$G = \mathrm{GSp}_{2g}$ 给出 Siegel 模簇 |

  
  
  
**表 A.11：第六编核心术语与“数学—Lean 4 / SymPy”速查表（下：第 19–20 章）**

  
| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 单项式序与多元带余除法 | Monomial Order / Division Algorithm | lex、grlex、grevlex；余式依赖于除式的次序 | SymPy `reduced` |
| Gröbner 基与 Buchberger 算法 | Gröbner Basis / Buchberger's Algorithm | $G$ 为 Gröbner 基 $\iff$ 全部 S-多项式约化为零；约化 Gröbner 基唯一 | SymPy `groebner`；理想成员判定 |
| 消元定理与柱形代数分解 | Elimination Theorem / CAD | lex 序 Gröbner 基与 $k[x_{l+1}, \dots, x_n]$ 之交是消元理想的 Gröbner 基；CAD 实现实量词消去 | 投影未必是闭集：部分解未必可以扩张 |
| Hermite 标准形（HNF） | Hermite Normal Form (HNF) | $H = UA$（$U \in \mathrm{GL}_m({\mathbb{Z}})$）为唯一行阶梯整矩阵，主元正且上方约化；由行格 ${\mathbb{Z}}^m A$ 唯一决定 | SymPy `hermite_normal_form`；整线性方程组与格基判等的基础 |
| 有限域上的多项式分解 | Factorization over ${\mathbb{F}}_q$ | 无平方分解、不同次分解、Berlekamp（$Q - I$ 的核）、Cantor–Zassenhaus 等次分解 | SymPy `factor_list(f, modulus=p)` |
| ${\mathbb{Z}}[x]$ 上的 LLL 多项式时间分解 | LLL Factorization over ${\mathbb{Z}}[x]$ | Hensel 提升模 $p^k$ 因子后构造多项式系数格，LLL 短向量恢复真正的不可约整因子，复杂度为次数与位长的多项式 | SymPy `factor_list`；避免 Zassenhaus 指数级子集组合爆炸 |
| Liouville 初等积分与 Risch 算法 | Liouville's Theorem / Risch Algorithm | 初等原函数必形如 $v_0 + \sum c_i \ln u_i$（$u_i \in K^\times$）；Risch 算法在纯超越初等塔上判定并求初等原函数 | $\int e^{-x^2}\,dx$ 与 $\int \frac{e^x}{x}\,dx$ 无初等原函数；依赖常数零判定问题 |
| 类型类与代数层级 | Type Class / Algebraic Hierarchy | 结构即依赖记录；实例搜索；`Monoid`、`Group`、`CommRing`、`Field` 逐级扩展 | Lean `class`、`instance`、`extends` |
| 实例菱形与遗忘继承 | Instance Diamond / Forgetful Inheritance | 两条实例路径须定义相等；把 `nsmul`、`zsmul` 作为结构字段 | `Module R R` 的作用与环乘法定义相等 |
| 代数自动化策略 | Algebraic Tactics | `ring`：稀疏 Horner 范式与产生证明的规范化；`abel`：整系数线性组合范式；`linear_combination`；`polyrith`：Gröbner 证书 | `decide` 依赖 `Decidable` 实例 |
