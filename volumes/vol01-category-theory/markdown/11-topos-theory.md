# 第 11 章 Topos 理论导引——广义集合宇宙与直觉主义逻辑

> [!TIP] 集合、空间与逻辑的统一框架
> 阿贝尔范畴抽象了线性代数与同调代数的基本结构，而 **Topos**（亦译拓扑斯）则同时统一了集合论、几何空间与逻辑三种视角：
>
> 1. **Topos 是广义的集合范畴**：它像 $\mathbf{Set}$ 一样允许做极限、余极限、函数空间与幂集构造，因而可以承载动态变化的集合（例如随时间演化的集合 $\mathbf{Set}^{\mathbb{N}}$、带群对称性的 $G$-集合），甚至为数学提供无需集合论隶属符号 $\in$ 的公理化基础（Lawvere 的 ETCS）；
> 2. **Topos 是广义的几何空间**：它起源于代数几何中的层论（sheaf theory），其核心思想是用空间上的层结构来刻画空间本身；对一切清醒拓扑空间 $X$，空间本身可以从其层范畴 $\mathbf{Sh}(X)$ 中无损重构；
> 3. **Topos 是广义的逻辑与理论**：每个 Topos 都自带一部**内部语言**（internal language）与内生真值对象 $\Omega$，但其中的逻辑一般不再是二值布尔逻辑，而是自然呈现为**直觉主义逻辑**（intuitionistic logic）——在这里，真值可以是“命题在哪些开集或哪些时间段上成立”。
>
>   Topos 的公理条数很少，却如同复分析中的 Cauchy–Riemann 方程，仅凭几条简洁公理便能推导出丰富的代数、几何与逻辑结构。

## 11.1 子对象分类子与初等 Topos 的公理

在 $\mathbf{Set}$ 中，一个子集 $A \subseteq X$ 可以通过其**特征函数**（characteristic function） $\chi_A : X \to \{\mathrm{true}, \mathrm{false}\}$ 唯一编码，反过来，给定任意谓词 $\chi : X \to \{\mathrm{true}, \mathrm{false}\}$，取真值 $\mathrm{true}$ 的原像 $\chi^{-1}(\{\mathrm{true}\})$ 就还原出子集 $A$。而在范畴论语言中，集合的原像恰好对应于**拉回**（pullback）。将这一观察抽象到一般范畴，便得到 Topos 理论的核心构件。

> [!NOTE] 定义 11.1（子对象分类子）
> 设 $\mathcal{E}$ 是具有终对象 $1$ 的范畴。$\mathcal{E}$ 中的一个**子对象分类子**（subobject classifier）是一个对象 $\Omega \in \operatorname{Ob}(\mathcal{E})$ 连同一个态射 $\mathrm{true} : 1 \to \Omega$，满足如下泛性质：对 $\mathcal{E}$ 中任意单态射 $m : A \hookrightarrow X$，存在**唯一**态射 $\chi_m : X \to \Omega$（称为 $m$ 的**特征态射**），使得如下方框为拉回图：
>
> ![矢量示意图](./figures/tikz-11eb3b1184.svg)

注意在任意带终对象 $1$ 的范畴中，任何从 $1$ 出发的态射都是单态射，且单态射的拉回一旦存在必仍为单态射。因此，只要 $\mathcal{E}$ 中任意态射 $\chi : X \to \Omega$ 沿 $\mathrm{true} : 1 \to \Omega$ 的拉回皆存在，拉回操作 $\chi \mapsto \chi^*(\mathrm{true})$ 便给出 $X \to \Omega$ 的态射与 $X$ 的子对象之间的一一对应，其中子对象指切片范畴 $\mathcal{E}/X$ 中单态射的同构类。当 $\mathcal{E}$ 具备全部拉回、局部小且良幂时，这一对应便可严格表述为如下米田刻画：

> [!IMPORTANT] 命题 11.2（子对象分类子的米田刻画）
> 设 $\mathcal{E}$ 为局部小范畴，具有拉回与终对象 $1$ 且良幂（每个 $\operatorname{Sub}_{\mathcal{E}}(X)$ 为集合）。记拉回诱导的逆变子对象函子为 $\operatorname{Sub}_{\mathcal{E}} : \mathcal{E}^{\mathrm{op}} \to \mathbf{Set}$。则 $\mathcal{E}$ 存在子对象分类子 $(\Omega, \mathrm{true})$，当且仅当函子 $\operatorname{Sub}_{\mathcal{E}}$ 是**可表函子**，即存在自然同构
>
> $$
> \operatorname{Sub}_{\mathcal{E}}(X) \cong \operatorname{Hom}_{\mathcal{E}}(X, \Omega) \qquad (\text{关于 } X \in \mathcal{E} \text{ 自然}).
> $$
>
>   更进一步，$\mathrm{true} : 1 \hookrightarrow \Omega$ 正是米田引理下对应于 $\mathrm{id}_{\Omega} \in \operatorname{Hom}_{\mathcal{E}}(\Omega, \Omega)$ 的**泛子对象**（也是单态射与拉回方框所成范畴 $\mathrm{Mono}(\mathcal{E})$ 中的终对象）。

**证明.** 由第 4 章米田引理，自然同构 $\operatorname{Sub}_{\mathcal{E}}(-) \cong \operatorname{Hom}_{\mathcal{E}}(-, \Omega)$ 唯一对应于一个泛元素 $t \in \operatorname{Sub}_{\mathcal{E}}(\Omega)$（代表某个单态射 $t : T \hookrightarrow \Omega$），使得对每个对象 $X$ 与子对象 $m \in \operatorname{Sub}_{\mathcal{E}}(X)$，存在唯一 $\chi : X \to \Omega$ 使 $\chi^*(t) = m$（即构成拉回方框）。只需验证 $T$ 必为终对象 $1$：对任意对象 $X$，恒等态射 $\mathrm{id}_X : X \hookrightarrow X$ 为单态射，故存在拉回图将 $X$ 映到 $T$，表明存在态射 $X \to T$；若另有两个态射 $f, g : X \rightrightarrows T$，则 $t \circ f = \chi_1$ 与 $t \circ g = \chi_2$ 沿 $t$ 的拉回皆为 $\mathrm{id}_X : X \hookrightarrow X$（因 $t$ 是单态射，核对就是对角），由分类唯一性得 $t \circ f = t \circ g$，再由 $t$ 单得 $f = g$。故 $T \cong 1$。 $\blacksquare$

将第 9 章的笛卡尔闭范畴与有限极限、子对象分类子结合，即得初等 Topos（Lawvere–Tierney 公理）的定义。

> [!NOTE] 定义 11.3（初等 Topos）
> 称范畴 $\mathcal{E}$ 为**初等 Topos**（elementary topos），如果满足：
>
> 1. $\mathcal{E}$ 具有所有**有限极限**（终对象、二元积与等化子，从而包含一切拉回）；
> 2. $\mathcal{E}$ 是**笛卡尔闭范畴**（CCC）（对任意 $A, B$ 存在指数对象 $B^A$ 使 $-\times A \dashv (-)^A$）；
> 3. $\mathcal{E}$ 具有**子对象分类子** $\mathrm{true} : 1 \to \Omega$。

> **注 11.4（幂对象等价定义）**：
  初等 Topos 还存在一个更为凝练的等价定义：$\mathcal{E}$ 是初等 Topos 当且仅当它具有有限极限，且对每个对象 $A$ 存在**幂对象**（power object） $PA$（表出函子 $\operatorname{Sub}(- \times A) \cong \operatorname{Hom}_{\mathcal{E}}(-, PA)$，直观上就是 $PA = \Omega^A$，特别地 $\Omega = P1$）。

初等 Topos 的公理并未显式假定任何余极限存在，亦未规定切片范畴的封闭性；然而以下两条奠基性定理表明，有限余极限、像分解以及局部笛卡尔闭性皆由公理自动蕴含。

> [!IMPORTANT] 定理 11.5（Paré 单子性定理与有限余完备性）
> 设 $\mathcal{E}$ 为初等 Topos，记逆变幂对象函子为 $P = \Omega^{(-)} : \mathcal{E}^{\mathrm{op}} \to \mathcal{E}$。则 $P$ 构成自伴随对 $P^{\mathrm{op}} \dashv P$，并且 $P$ 是**单子性的**（monadic）。由此直接推出：
>
> 1. $\mathcal{E}$ 自动拥有**所有有限余极限**（始对象 $0$、二元余积、推出与余等化子）；
> 2. $\mathcal{E}$ 是正则且 Barr-正合范畴（第 14 章），每条态射皆有唯一的满–单分解，且同时为满态射与单态射的态射皆为同构（平衡性）。

**证明梗概.** 由 $\operatorname{Hom}_{\mathcal{E}}(X, PY) \cong \operatorname{Sub}(X \times Y) \cong \operatorname{Hom}_{\mathcal{E}}(Y, PX) = \operatorname{Hom}_{\mathcal{E}^{\mathrm{op}}}(PX, Y)$ 立得 $P^{\mathrm{op}} \dashv P$。应用第 7 章的 Beck 单子性定理（定理 7.12）：若 $Pf$ 为同构，其中 $f:A\to B$，则沿 $\mathrm{id}_X\times f$ 拉回子对象对每个 $X$ 都给出双射。取 $X=A$，对角线 $\Delta_A$ 是某子对象的原像，因而 $f(a)=f(a')$ 蕴含 $a=a'$（这里用广义元素），故 $f$ 单。取 $X=1$，子对象 $f$ 与整个 $B$ 的原像相同，故 $f$ 是同构。

  设 $e:E\hookrightarrow A$ 是 $u,v:A\rightrightarrows B$ 的等化子，$q:PA\to Q$ 是 $Pu,Pv$ 的分裂余等化子。要证 $Pe$ 也是余等化子，关键是 $q(E)=q(A)$。事实上，

$$
E=\{a\in A\mid \forall S\in PB,\ (u(a)\in S)\leftrightarrow(v(a)\in S)\},
$$

  反向包含只需取单点集 $S=\{u(a)\}$。交、逐点等价与按 $PB$ 取交都是由 $\Omega$ 上的运算逐点给出的（等价分类对角线，取交由 $\Omega^{PB}$ 中的常真点分类），故 $Pu,Pv$ 保持这些运算。分裂余等化子在取有限积和取 $PB$ 次幂后仍是余等化子，故这些运算沿 $q$ 下降到 $Q$。由 $qPu=qPv$，上式中的 $Pv$ 可换成 $Pu$，所以 $q(E)=q(A)$。于是 $q(T)=q(T\cap E)$。把 $E$ 的子对象沿 $e$ 复合视为 $A$ 的子对象，给出 $Pe$ 的截面，故 $q$ 经 $Pe$ 唯一分解。再由 $Pe$ 也等化 $Pu,Pv$，即得所需的保持性。故 $P$ 单子性。由于单子性函子创造所有极限，而 $\mathcal{E}$ 具有所有有限极限，从而 $\mathcal{E}^{\mathrm{op}}$ 亦具有所有有限极限，即 $\mathcal{E}$ 拥有所有有限余极限。 $\blacksquare$

> [!IMPORTANT] 定理 11.6（Topos 理论基本定理）
> 设 $\mathcal{E}$ 为初等 Topos，$B \in \operatorname{Ob}(\mathcal{E})$ 为任意对象。则：
>
> 1. 切片范畴 $\mathcal{E}/B$ 依然是一个初等 Topos，其子对象分类子为投影 $\pi_2 : \Omega \times B \to B$；
> 2. 对任意态射 $f : A \to B$，拉回函子 $f^* : \mathcal{E}/B \to \mathcal{E}/A$ 同时存在左伴随 $\Sigma_f$（后复合）与右伴随 $\Pi_f$（依值积），因此每个初等 Topos 都是**局部笛卡尔闭范畴**（LCCC，参见第 16 章定理 16.17）。

**证明要点.** $\mathcal{E}/B$ 的有限极限由 $\mathcal{E}$ 中的拉回与纤维积直接给出；对切片对象 $p : X \to B$，其子对象即 $X$ 的子对象，由 $\mathcal{E}(X, \Omega) \cong (\mathcal{E}/B)(p, \pi_2)$ 立知 $\pi_2 : \Omega \times B \to B$ 为 $\mathcal{E}/B$ 的子对象分类子。关键在于构造 $\mathcal{E}/B$ 中的指数对象或幂对象 $P_B(p)$：对 $p : X \to B$，利用 $\mathcal{E}$ 的内部语言构造“完全落入单根纤维 $p^{-1}(b)$ 内的子集对象”
  
$$
P_B(p) \;\coloneqq\; \bigl\{\, (b, S) \in B \times PX \;\big|\; \forall x \in S,\; p(x) = b \,\bigr\} \longrightarrow B,
$$

  形式上可写成两个态射 $B \times PX \rightrightarrows P(X \times B)$ 的等化子。易验 $\operatorname{Sub}_{\mathcal{E}/B}(q \times_B p) \cong \operatorname{Hom}_{\mathcal{E}/B}(q, P_B(p))$，故 $\mathcal{E}/B$ 具全部幂对象从而为初等 Topos（亦即笛卡尔闭）。再由定理 16.17，切片皆笛卡尔闭等价于每个拉回函子 $f^*$ 皆存在右伴随 $\Pi_f$。 $\blacksquare$

下面借助米田引理分析最基础的一类 Topos——**预层 Topos**。

> [!IMPORTANT] 定理 11.7（预层范畴是 Topos 与筛（Sieve）分类子）
> 对任意小范畴 $\mathcal{C}$，其预层范畴 $\widehat{\mathcal{C}} = [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 是一个初等 Topos（而且完备且余完备）。其子对象分类子 $\Omega : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 由**筛**（sieves）给出：对任意对象 $c \in \operatorname{Ob}(\mathcal{C})$，
>
> $$
> \Omega(c) = \mathrm{Sieve}(c) = \bigl\{\, S \subseteq \operatorname{Hom}_{\mathcal{C}}(-, c) \;\big|\; S \text{ 是可表预层 } \mathbf{y}(c) = \mathcal{C}(-, c) \text{ 的子函子} \,\bigr\}.
> $$
>
>   更显式地，$c$ 上的一个**筛** $S$ 是一族以 $c$ 为余域的态射集合，且在右复合下封闭（若 $f : b \to c$ 属于 $S$ 且 $g : a \to b$ 为任意态射，则 $f \circ g \in S$）。沿 $h : d \to c$ 的限制映射是拉回筛：$h^*(S) = \{ u : a \to d \mid h \circ u \in S \}$；而 $\mathrm{true}_c : \{*\} \to \Omega(c)$ 选取包含所有态射的**极大筛** $t_c = \mathcal{C}(-, c)$。

**证明.** 首先，由于 $\mathbf{Set}$ 完备且余完备，函子范畴 $\widehat{\mathcal{C}} = [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 中的极限与余极限逐点计算，因而自动拥有一切有限（乃至小）极限。其次，指数对象由米田公式唯一锁定：若 $G^F$ 存在，必有
  
$$
G^F(c) \cong \operatorname{Nat}(\mathbf{y}(c), G^F) \cong \operatorname{Nat}(\mathbf{y}(c) \times F, G),
$$

  直接以此式定义 $G^F$ 即可验证 $-\times F \dashv (-)^F$（参见第 9 章）。

  最后构造子对象分类子 $\Omega$（以及幂对象 $PE(c) = \operatorname{Sub}(\mathbf{y}(c) \times E)$）。由米田引理直接指明唯一候选：
  
$$
\Omega(c) \cong \operatorname{Nat}(\mathbf{y}(c), \Omega) \cong \operatorname{Sub}(\mathbf{y}(c)) = \mathrm{Sieve}(c).
$$

  给定任意预层 $F \in \widehat{\mathcal{C}}$ 及其子预层 $m : A \hookrightarrow F$，对任意 $c \in \mathcal{C}$ 与截面 $x \in F(c)$，定义自然变换 $\chi_A : F \Rightarrow \Omega$ 的分量如下：
  
$$
(\chi_A)_c(x) = \bigl\{\, f : b \to c \;\big|\; F(f)(x) \in A(b) \,\bigr\} \in \mathrm{Sieve}(c).
$$

  直观地说，$\chi_A(x)$ 精确记录了“沿着哪些态射 $f$ 限制后，截面 $x$ 会落入子预层 $A$ 中”。显然 $x \in A(c) \iff \mathrm{id}_c \in (\chi_A)_c(x) \iff (\chi_A)_c(x) = t_c = \mathrm{true}_c(*)$，这恰好等价于 $A$ 是 $\mathrm{true} : 1 \to \Omega$ 沿 $\chi_A$ 的拉回；自然性与唯一性均可逐点直接核验（亦可不借 $\Omega$ 的可表性，直接由 $\mathbf{Set}$ 中余极限逐点拉回稳定且有效得到 $\operatorname{Sub}(\operatorname{colim} D) \cong \lim \operatorname{Sub}(D)$，再结合 $F$ 是可表预层的余极限推出）。 $\blacksquare$

#### 例 11.8（四大预层 Topos 与有向多重图分类子 $\Omega_{\mathbf{Grph}}$）

  
- $\mathcal{C} = \mathbf{1}$（单对象平凡范畴）：$\widehat{\mathbf{1}} \cong \mathbf{Set}$，$\Omega(*) = \{\emptyset, \{\mathrm{id}_*\}\} = 2$，回归经典二值集合宇宙；类似地，有限集合范畴 $\mathbf{FinSet}$ 也是初等 Topos（但非完备）。
- $\mathcal{C} = I$（离散集合）：$\widehat{I} = \mathbf{Set}^I$（$I$-指标集族），$\Omega$ 为常值族 $(2)_{i \in I}$。特别地 $\mathbf{Set}^{\mathbb{N}}$ 可视为随离散时间演化的集合。
- $\mathcal{C} = BG$（群 $G$ 视为单对象范畴）：$\widehat{BG} \simeq G\text{-}\mathbf{Set}$（$G$-作用集合），因每个态射可逆，筛只有空筛与全筛，$\Omega = 2$（带平凡 $G$-作用）。但若换成非群幺半群 $M$（如时间流逝 $(\mathbb{N}, +, 0)$），筛就对应 $M$ 的右理想，于是真值不再只有两个。
- **有向多重图范畴 $\mathbf{Grph} = [\mathbf{Par}^{\mathrm{op}}, \mathbf{Set}]$**：底范畴 $\mathbf{Par}$（即第 4 章引入的平行箭头范畴）有两个对象 $V, E$ 与两个平行箭头 $s, t : V \rightrightarrows E$。计算筛立得 $\Omega_{\mathbf{Grph}}(V)$ 有 $2$ 个顶点（真/假：顶点是否在子图 $H$ 内），而 $\Omega_{\mathbf{Grph}}(E)$ 有 **$5$ 条边**。因为一条边 $e$ 若在 $H$ 中，其源与靶必在 $H$ 中，记作 $(V, V; A)$；若 $e$ 不在 $H$ 中，仍需区分四种部分成立情形：源在靶在 $(V,V;0)$、仅源在 $(V,0;0)$、仅靶在 $(0,V;0)$、皆不在 $(0,0;0)$。这五种情况是边上的局部真值，其中“仅源在”和“仅靶在”互不可比。

## 11.2 从预层到层与 Grothendieck Topos

预层范畴虽然已构成 Topos，但它尚未编码空间的**局部–整体粘合**（gluing）条件。把拓扑空间的开覆盖结构引入预层，就得到现代几何的基石——**层**（sheaf）。

> [!NOTE] 定义 11.9（拓扑空间上的层）
> 设 $X$ 为拓扑空间，记 $\mathrm{Open}(X)$ 为其开子集在包含序 $\subseteq$ 下构成的偏序范畴。$X$ 上的一个**预层**是函子 $F : \mathrm{Open}(X)^{\mathrm{op}} \to \mathbf{Set}$，称 $F(U)$ 的元素为 $U$ 上的**截面**（sections），对 $V \subseteq U$ 称 $F(U) \to F(V)$（记为 $s \mapsto s|_V$）为**限制映射**。
>
>   称预层 $F$ 为**层**（sheaf），如果对任意开集 $U \in \mathrm{Open}(X)$ 及任意开覆盖 $U = \bigcup_{i \in I} U_i$，给定任何**相容截面族**（matching family） $(s_i \in F(U_i))_{i \in I}$（即对所有 $i, j \in I$ 都有 $s_i|_{U_i \cap U_j} = s_j|_{U_i \cap U_j}$），都存在**唯一**的整体截面 $s \in F(U)$ 使得对所有 $i \in I$ 有 $s|_{U_i} = s_i$。
>
>   用纯粹的范畴极限语言表述，$F$ 是层当且仅当对每个开覆盖 $U = \bigcup_i U_i$，如下限制图都是 $\mathbf{Set}$ 中的**等化子**：
>
> ![矢量示意图](./figures/tikz-9b6c10798e.svg)
>
>   其中 $e(s) = (s|_{U_i})_i$，$d_0((s_i)) = (s_i|_{U_i \cap U_j})_{i,j}$，$d_1((s_i)) = (s_j|_{U_i \cap U_j})_{i,j}$。层及其间的自然变换构成 $\mathrm{Psh}(X)$ 的满子范畴，记作 $\mathbf{Sh}(X)$。

#### 例 11.10（层的经典对比与几何直觉）

  
1. **连续函数是层，有界函数不是层**：令 $C(U) = \{\text{连续函数 } U \to \mathbb{R}\}$。因为连续性是纯局部性质，局部相容的连续函数总能唯一粘合为并集上的连续函数，故 $C$ 是层。相反，令 $B(U) = \{\text{有界函数 } U \to \mathbb{R}\}$，在 $\mathbb{R} = \bigcup_{n=1}^{\infty} (-n, n)$ 上，恒等函数 $x \mapsto x$ 在每个 $(-n, n)$ 上均有界且彼此相容，却无法在全直线 $\mathbb{R}$ 上粘合为有界函数，故 $B$ 不是层。
2. **空覆盖的陷阱**：取 $U = \emptyset$ 与空指标集 $I = \emptyset$，此时空族覆盖 $\emptyset$，空积为终对象 $1$，故任何层必满足 $F(\emptyset) \cong \{()\}$（单点集）。
3. **局部截面 vs 全局截面——毛球定理**：对球面 $S^2$，切向量场（如地球表面风速场）构成层 $\mathrm{VF} \in \mathbf{Sh}(S^2)$。对任意真开子集 $U \subsetneq S^2$，均存在处处非零的光滑向量场；但由 Poincaré–Hopf 毛球定理，在整个球面 $S^2$ 上不存在处处非零的全局截面。局部可解而全局受阻，恰恰是层上同调（其阿贝尔范畴导出框架见第 10 章，层上同调详论见卷四第 12 章）所测量的拓扑障碍。
4. **层与 étale 丛的等价**：将开集视作空间给出函子 $I : \mathrm{Open}(X) \to \mathbf{Top}/X$，Kan 扩张诱导出伴随 $\mathrm{Psh}(X) \rightleftarrows \mathbf{Top}/X$（右伴随把连续映射 $p : Y \to X$ 映为其连续截面层 $\Gamma(-, Y)$，左伴随用茎（stalk）$\operatorname{colim}_{x \in U} F(U)$ 粘出 étale 空间 $LF$）。此伴随限制到不动点子范畴上，精确给出经典等价 $\mathbf{Sh}(X) \simeq \mathrm{Et}(X)$。

> [!IMPORTANT] 定理 11.11（层范畴 $\mathbf{Sh}(X)$ 是 Topos）
> 对任意拓扑空间 $X$，层范畴 $\mathbf{Sh}(X)$ 是一个初等 Topos（而且完备、余完备）。其子对象分类子 $\Omega \in \mathbf{Sh}(X)$ 精确由**开子集**给出：
>
> $$
> \Omega(U) = \{ U' \in \mathrm{Open}(X) \mid U' \subseteq U \},
> $$
>
>   对 $V \subseteq U$ 的限制映射为交集 $U' \mapsto U' \cap V$，而真值态射 $\mathrm{true} : 1 \to \Omega$ 在每个 $U$ 上将唯一元素 $*$ 映为最大开集 $U \in \Omega(U)$。

**证明.** 首先，由于极限与极限可交换，预层范畴中一族层的极限仍满足层等化子条件，故 $\mathbf{Sh}(X)$ 对一切小极限封闭；幂对象 $(PF)(U) = \operatorname{Sub}_{\mathbf{Sh}(U)}(F|_U)$ 亦为层。

  下面重点验证 $\Omega$ 满足层条件与分类泛性质。任取开覆盖 $U = \bigcup_{i \in I} U_i$ 及相容开集族 $V_i \in \Omega(U_i)$（即 $V_i \subseteq U_i$ 且 $V_i \cap U_j = V_j \cap U_i$）。令 $V = \bigcup_{i \in I} V_i \in \Omega(U)$，对任意 $j \in I$ 计算限制：
  
$$
V \cap U_j = \Bigl(\bigcup_{i \in I} V_i\Bigr) \cap U_j = \bigcup_{i \in I} (V_i \cap U_j)
    = \bigcup_{i \in I} (V_j \cap U_i) = V_j \cap \Bigl(\bigcup_{i \in I} U_i\Bigr) = V_j \cap U = V_j,
$$

  且若 $W \in \Omega(U)$ 也满足 $W \cap U_j = V_j$，则 $W = W \cap \bigcup_j U_j = \bigcup_j V_j = V$，故粘合唯一存在，$\Omega$ 确为层。

  给定任意子层 $A \hookrightarrow F$ 与截面 $s \in F(U)$，定义特征态射 $\chi_A : F \to \Omega$ 为
  
$$
(\chi_A)_U(s) = \bigcup \bigl\{\, W \in \mathrm{Open}(X) \;\big|\; W \subseteq U \text{ 且 } s|_W \in A(W) \,\bigr\} \in \Omega(U),
$$

  即“使得截面 $s$ 落入子层 $A$ 的**最大开子集**”。因为 $A$ 是层，只要 $s$ 在开覆盖 $\{W\}$ 的每片上都属于 $A$，它在并集 $W_{\max}$ 上也必属于 $A$；因而 $s \in A(U) \iff (\chi_A)_U(s) = U = \mathrm{true}_U(*)$。这就证明了 $\chi_A$ 唯一分类子层 $A$。 $\blacksquare$

怎样在 Topos 之间定义“连续映射”？受拓扑空间连续映射 $f : X \to Y$ 所诱导的直像/逆像伴随 $f^* \dashv f_* : \mathbf{Sh}(X) \to \mathbf{Sh}(Y)$（其中 $(f_* F)(V) = F(f^{-1}(V))$，而左伴随 $f^*$ 保持有限极限）启发，由此引入 Topos 间的核心态射概念。

> [!NOTE] 定义 11.12（几何态射、景与 Grothendieck Topos）
> 1. 设 $\mathcal{E}, \mathcal{F}$ 为 Topos。从 $\mathcal{E}$ 到 $\mathcal{F}$ 的**几何态射**（geometric morphism） $f : \mathcal{E} \to \mathcal{F}$ 是一对伴随函子 $f^* \dashv f_*$（$f_* : \mathcal{E} \to \mathcal{F}$ 称直像，$f^* : \mathcal{F} \to \mathcal{E}$ 称逆像），且要求**左伴随 $f^*$ 保持有限极限**（左正合）。特别地，称几何态射 $\mathbf{Set} \to \mathcal{E}$ 为 Topos $\mathcal{E}$ 的一个**点**（point）；若 $f_*$ 全忠实，称 $f$ 为**嵌入**，称 $\mathcal{E}$ 为 $\mathcal{F}$ 的**子 Topos**（subtopos）。
> 2. 设 $\mathcal{C}$ 为小范畴。$\mathcal{C}$ 上的一个**Grothendieck 拓扑** $J$ 对每个对象 $c$ 指定一族称为**覆盖筛**（covering sieves）的筛 $J(c) \subseteq \mathrm{Sieve}(c)$，满足极大筛属于 $J(c)$、拉回稳定性与局部传递性。偶对 $(\mathcal{C}, J)$ 称为**景**（site）。
> 3. 称 Topos $\mathcal{E}$ 为**Grothendieck Topos**，如果它等价于某个预层 Topos $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 的子 Topos（反射左正合满子范畴，反射子即**层化函子 sheafification**），即等价于某个小景 $(\mathcal{C}, J)$ 上的层范畴 $\mathbf{Sh}(\mathcal{C}, J)$。

> [!IMPORTANT] 命题 11.13（两步层化函子 $a = (-)^{++}$ 构造）
> 设 $(\mathcal{C}, J)$ 为小景。称预层 $F \in [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 为**分离预层**（separated presheaf），若对每个覆盖筛 $S \in J(c)$，限制映射 $F(c) \to \mathrm{Match}(S, F) \coloneqq \operatorname{Nat}(S, F)$ 是单射（相容截面族至多有一种粘合）；$F$ 为**层**当且仅当该映射总为双射。定义**加构造**（plus construction）自函子 $(-)^+ : [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}] \to [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 为过滤余极限：
>
> $$
> F^+(c) \;\coloneqq\; \operatorname{colim}_{S \in J(c)^{\mathrm{op}}} \mathrm{Match}(S, F)
> $$
>
>   （$J(c)^{\mathrm{op}}$ 按筛包含逆序构成有向偏序集）。则：
>
> 1. $(-)^+$ 保持一切有限极限（因 $\mathbf{Set}$ 中有限极限与过滤余极限可交换，见第 14 章定理 14.15）；
> 2. 对任意预层 $F$，$F^+$ 必为分离预层（第一步商去局部重合的截面）；
> 3. 若 $F$ 已分离，则 $F^+$ 必为层（第二步补全所有局部相容截面族的粘合）。
>
>   因此两次复合 $a \coloneqq (-)^{++} : [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}] \to \mathbf{Sh}(\mathcal{C}, J)$ 是层范畴包含的**左正合左伴随**（层化反射子），从而 $\mathbf{Sh}(\mathcal{C}, J)$ 确为 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 的子 Topos。

> [!IMPORTANT] 定理 11.14（Giraud 刻画定理）
> 局部小范畴 $\mathcal{E}$ 等价于某个小景上的 Grothendieck Topos $\mathbf{Sh}(\mathcal{C}, J)$，**当且仅当**满足下列 Giraud 公理：
>
> 1. $\mathcal{E}$ 具有所有有限极限；
> 2. $\mathcal{E}$ 具有所有小余积，且余积是**不交的**（注入态射为单态射，且 $i \neq j$ 时拉回 $A_i \times_{\coprod A_k} A_j \cong 0$）并**拉回稳定**（泛的）；
> 3. $\mathcal{E}$ 中所有内部等价关系均有余等化子且皆**有效**（是其余等化子的核对），且正则满态射（结合 (2) 自动推出一切满态射皆正则）对拉回稳定（即 $\mathcal{E}$ 为 Barr-正合范畴，见第 14 章）；
> 4. $\mathcal{E}$ 存在一个小**生成集**（分离集）$\mathcal{G} \subseteq \operatorname{Ob}(\mathcal{E})$（对任意 $u \neq v : X \rightrightarrows Y$，存在 $G \in \mathcal{G}$ 与 $h : G \to X$ 使 $u \circ h \neq v \circ h$）。

**证明梗概.** 必要性在预层范畴 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 中逐点成立（以可表预层集 $\{\mathbf{y}(c)\}$ 为生成集），经由左正合反射子 $a = (-)^{++}$（命题 11.13）传递至 $\mathbf{Sh}(\mathcal{C}, J)$。充分性：视生成集 $\mathcal{G}$ 为 $\mathcal{E}$ 的小满子范畴，在其上赋予**典范拓扑** $J_{\mathrm{can}}$（覆盖筛为 $\mathcal{E}$ 中的联合满态射族），则限制函子 $X \mapsto \operatorname{Hom}_{\mathcal{E}}(-, X)|_{\mathcal{G}}$ 给出等价 $\mathcal{E} \xrightarrow{\simeq} \mathbf{Sh}(\mathcal{G}, J_{\mathrm{can}})$。注意 $\mathbf{FinSet}$ 虽是初等 Topos，但因缺乏无穷余积而**不是** Grothendieck Topos。 $\blacksquare$

> **注 11.15（无点拓扑（Locale）与分类 Topos）**：
  
- **无点拓扑**（Locales）：层定义只用到了开集格 $\mathrm{Open}(X)$（具有任意并与有限交且满足无限分配律的**帧**，Frame），而未提及“点”。定义 $\mathbf{Loc} = \mathbf{Frame}^{\mathrm{op}}$。对一切清醒空间（包含所有 Hausdorff 空间），开集帧可由 $\mathrm{Open}(X) \cong \operatorname{Sub}_{\mathbf{Sh}(X)}(1)$ 提取，进而由其点空间 $X \cong \mathrm{pt}(\mathrm{Open}(X)) \cong \mathrm{Geom}(\mathbf{Set}, \mathbf{Sh}(X))$ 无损复原，且 $\mathbf{Loc}$ 反射全忠实嵌入 $\mathbf{Topos}$。
- **分类 Topos**（Classifying Toposes）：正如 Lawvere 理论是有限积范畴中的代数理论，对任意一阶几何理论 $\mathbb{T}$，存在唯一**分类 Topos** $\mathcal{E}[\mathbb{T}]$，使得对任意 Grothendieck Topos $\mathcal{F}$，$\mathcal{F}$ 中的 $\mathbb{T}$-模型自然对应于几何态射 $\mathcal{F} \to \mathcal{E}[\mathbb{T}]$。例如群的分类 Topos 正是 $\mathbf{Set}^{\mathbf{Grp}_{\mathrm{fp}}}$（有限表示群上的协变函子），而“对象理论”的分类 Topos 是 $\mathbf{Set}^{\mathbf{FinSet}}$。

## 11.3 Topos 内部逻辑：Heyting 代数、直觉主义与 ETCS

若 $\Omega$ 作为真值对象，则逻辑联结词 $\land, \lor, \Rightarrow, \neg$ 在任意 Topos 中构成一个**Heyting 代数**——直觉主义命题逻辑的代数模型。

> [!NOTE] 定义 11.16（Heyting 代数）
> 称一个带最小元 $\bot$（假）的格 $(H, \le, \land, \lor, \bot)$ 为**Heyting 代数**（Heyting algebra），如果其上还配备一个二元蕴含运算 $\Rightarrow : H \times H \to H$，满足如下伴随刻画（对一切 $a, b, c \in H$）：
>
> $$
> c \le (a \Rightarrow b) \iff (a \land c) \le b.
> $$
>
>   换言之，**Heyting 代数就是作为范畴为笛卡尔闭范畴的有底格**（$-\land a \dashv (a \Rightarrow -)$）。其中最大元自动给出为 $\top = (\bot \Rightarrow \bot)$，而**否定**（negation）定义为
>
> $$
> \neg a \coloneqq (a \Rightarrow \bot).
> $$

> [!IMPORTANT] 定理 11.17（子对象格与 $\Omega$ 的 Heyting 代数结构）
> 在任意初等 Topos $\mathcal{E}$ 中，对每个对象 $A \in \operatorname{Ob}(\mathcal{E})$，子对象偏序集 $\operatorname{Sub}_{\mathcal{E}}(A)$ 自然构成一个 Heyting 代数；相应地，真值对象 $\Omega$ 是一个内部 Heyting 代数，其逻辑联结词由以下特征态射典范定义：
>
> - $\mathrm{false} : 1 \to \Omega$ 分类初始单态射 $0 \hookrightarrow 1$；
> - $\land : \Omega \times \Omega \to \Omega$ 分类单态射 $\langle \mathrm{true}, \mathrm{true} \rangle : 1 \hookrightarrow \Omega \times \Omega$；
> - $\lor : \Omega \times \Omega \to \Omega$ 分类 $(\{\mathrm{true}\} \times \Omega) \cup (\Omega \times \{\mathrm{true}\}) \hookrightarrow \Omega \times \Omega$（作为像构造）；
> - $\Rightarrow : \Omega \times \Omega \to \Omega$ 分类序关系子对象 $\le \; = \mathrm{eq}(\land, \pi_1) \hookrightarrow \Omega \times \Omega$；
> - $\neg : \Omega \to \Omega$ 分类单态射 $\mathrm{false} : 1 \hookrightarrow \Omega$（等价于 $- \Rightarrow \mathrm{false}$）。

**证明.** 核心在于证明 $\operatorname{Sub}_{\mathcal{E}}(A)$ 上的蕴含 $B \Rightarrow_A C$ 满足伴随律 $D \le (B \Rightarrow_A C) \iff D \land B \le C$。在 $\operatorname{Sub}_{\mathcal{E}}(A) \cong \operatorname{Hom}_{\mathcal{E}}(A, \Omega)$ 下，两个子对象 $B, C$ 的交 $B \land C$（拉回）与并 $B \lor C$（像推出）在沿任意态射 $f : A' \to A$ 拉回时均被保持（因拉回函子 $f^* : \mathcal{E}/A \to \mathcal{E}/A'$ 同时有左伴随 $\Sigma_f$ 与右伴随 $\Pi_f$）。将 $\langle\chi_B,\chi_C\rangle$ 沿 $D\hookrightarrow A$ 限制，得到 $D\land B,D\land C$ 在 $D$ 上的特征态射对。由 $\Rightarrow$ 分类等化子 $\operatorname{eq}(\land,\pi_1)$ 可得
  
$$
\begin{aligned}
D \le (B \Rightarrow_A C)
      &\iff D \land (B \Rightarrow_A C) = D \\
      &\iff (D \land B \Rightarrow_D D \land C) = D \\
      &\iff D \land B \le_D D \land C \iff D \land B \le C.
\end{aligned}
$$

  由此立得 $\operatorname{Sub}_{\mathcal{E}}(A)$ 为 Heyting 代数，由于这些运算对所有 $A$ 自然，由米田引理即得 $\Omega$ 上的内部 Heyting 代数结构。 $\blacksquare$

下面在拓扑层 Topos $\mathbf{Sh}(X)$ 中考察直觉主义逻辑的具体表现。对全局开集真值 $U, V \in \Omega(X) = \mathrm{Open}(X)$：

$$
\begin{aligned}
U \land V &= U \cap V, \qquad U \lor V = U \cup V, \\
  (U \Rightarrow V) &= \bigcup \{ R \in \mathrm{Open}(X) \mid R \cap U \subseteq V \} = \operatorname{int}\bigl((X \setminus U) \cup V\bigr),
\end{aligned}
$$

而否定则是**补集的内部**：

$$
\neg U = (U \Rightarrow \emptyset) = \operatorname{int}(X \setminus U).
$$

#### 例 11.18（实直线 $\mathbf{Sh}(\mathbb{R})$ 中排中律与双重否定律的失效）

  取拓扑空间 $X = \mathbb{R}$（通常欧氏拓扑）。
  
1. 令 $U = (-\infty, 3)$、$V = (-4, 4)$，则 $U \land V = (-4, 3)$，$U \lor V = (-\infty, 4)$，$\neg U = \operatorname{int}([3, \infty)) = (3, \infty)$，而 $(U \Rightarrow V) = \operatorname{int}([3, \infty) \cup (-4, 4)) = (-4, \infty)$。注意 $U \lor \neg U = (-\infty, 3) \cup (3, \infty) = \mathbb{R} \setminus \{3\} \neq \mathbb{R} = \mathrm{true}$。**排中律在边界点 $x = 3$ 处失效**。
2. 进一步，取穿孔直线 $W = \mathbb{R} \setminus \{0\} \in \Omega(\mathbb{R})$。其补集为单点集 $\{0\}$，内部为空集，故
    
$$
\neg W = \operatorname{int}(\{0\}) = \emptyset, \qquad
      \neg\neg W = \operatorname{int}(\mathbb{R} \setminus \emptyset) = \mathbb{R} \neq W.
$$

    在 $\mathbf{Sh}(\mathbb{R})$ 中，一般只有 $W \subseteq \neg\neg W$（即 $p \vdash \neg\neg p$），而**双重否定消去律 $\neg\neg p \vdash p$ 并不成立**。满足 $\neg\neg U = U$ 的开集恰好是拓扑学中的**正则开集**（regular open sets）。

> [!WARNING] 直觉主义逻辑源自连续性与局部性
> Topos 中的直觉主义逻辑源于几何连续性与局部性：真值开集 $U$ 表示命题“在某个开邻域内局部成立”，因此边界点既不在 $U$ 内部、也不在 $X \setminus U$ 内部，无法在开邻域内被局部证实或证伪。唯有当 $\Omega$ 退化为布尔代数（即对一切 $p$ 有 $p \lor \neg p = \top$，称为**布尔 Topos**，如 $\mathbf{Set}$ 或离散空间上的层）时，经典排中律才重新成立。

### 11.3.1 Lawvere–Tierney 拓扑、$j$-层与双否定力迫

为了在任意初等 Topos（不必来自小景）内部统一刻画子 Topos、层化以及集合论中的 Cohen 力迫法，Lawvere 与 Tierney 将 Grothendieck 拓扑内化为真值对象 $\Omega$ 上的模态算子。

> [!NOTE] 定义 11.19（Lawvere–Tierney 拓扑与 $j$-层）
> 设 $\mathcal{E}$ 为初等 Topos。
>
> 1. 一个**Lawvere–Tierney 拓扑**（又称局部算子，local operator）是态射 $j : \Omega \to \Omega$，满足三条公理：
>
> $$
> j \circ \mathrm{true} = \mathrm{true}, \qquad
>       j \circ j = j, \qquad
>       j \circ \land = \land \circ (j \times j)
> $$
>
>     （在内部逻辑中即 $j(\top) = \top$、$j(j(p)) = j(p)$ 与 $j(p \land q) = j(p) \land j(q)$，由此自动导出扩张性 $p \le j(p)$ 与保序单调性）。
> 2. 每个 $j$ 对任意 $X \in \mathcal{E}$ 诱导子对象闭包算子 $\overline{(-)} : \operatorname{Sub}(X) \to \operatorname{Sub}(X)$，使 $\chi_{\overline{A}} = j \circ \chi_A$。若 $\overline{A} = X$，称单态射 $m : A \hookrightarrow X$ 是**$j$-稠密的**（$j$-dense）。
> 3. 称对象 $F \in \mathcal{E}$ 为**$j$-层**（$j$-sheaf），若对每个 $j$-稠密单态射 $m : A \hookrightarrow X$，预复合 $m^* : \operatorname{Hom}_{\mathcal{E}}(X, F) \to \operatorname{Hom}_{\mathcal{E}}(A, F)$ 皆为双射。

> [!IMPORTANT] 命题 11.20（子 Topos 分类与双否定力迫）
> 设 $\mathcal{E}$ 为初等 Topos。
>
> 1. 对任意 Lawvere–Tierney 拓扑 $j$，$j$-层满子范畴 $\mathbf{Sh}_j(\mathcal{E}) \hookrightarrow \mathcal{E}$ 是 $\mathcal{E}$ 的左正合反射子 Topos；反之，$\mathcal{E}$ 的一切子 Topos 皆唯一对应于一个 Lawvere–Tierney 拓扑 $j$（在预层 Topos $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 中，Lawvere–Tierney 拓扑与 $\mathcal{C}$ 上的 Grothendieck 拓扑 $J$ 一一对应）。
> 2. 双重否定算子 $j = \neg\neg : \Omega \to \Omega$ 恒为 Lawvere–Tierney 拓扑，且其层范畴 $\mathbf{Sh}_{\neg\neg}(\mathcal{E})$ 必为**布尔 Topos**（满足排中律）。

**双否定力迫法梗概**：给定偏序条件集 $(\mathbb{P}, \le)$（如连续统假设独立性证明中从 $\aleph_2 \times \mathbb{N}$ 到 $\{0, 1\}$ 的有限偏函数偏序），先构造预层 Topos $[\mathbb{P}^{\mathrm{op}}, \mathbf{Set}]$，再取双否定子 Topos $\mathcal{F} \coloneqq \mathbf{Sh}_{\neg\neg}([\mathbb{P}^{\mathrm{op}}, \mathbf{Set}])$。由命题 11.20(2)，$\mathcal{F}$ 是满足经典排中律的布尔 Topos；对上述有限偏函数偏序，以延拓为加强，泛型并在每个坐标上都有定义，且任意两行都可通过加强条件使之相异，从而得到内部单射 $\aleph_2 \hookrightarrow 2^{\mathbb{N}}$。在基模型满足 ZFC 时，力迫扩张仍满足选择公理，而基数的保持还用到了这一偏序的可数链条件，这正是集合论 Cohen 力迫法的范畴化表述。

### 11.3.2 Kripke–Joyal 力迫语义与三大逻辑定理

在任意初等 Topos $\mathcal{E}$ 中，利用广义元素 $\alpha : U \to X$（称 $U$ 为**阶段**，stage），定义**力迫关系** $U \Vdash \varphi(\alpha)$ 表示 $\alpha$ 分解通过解释子对象 $[\![ x : X \mid \varphi(x) ]\!] \hookrightarrow X$。这就是 **Mitchell–Bénabou 内部语言**的 **Kripke–Joyal 语义**，其递归展开法则归纳于表 11.1。

  
  
**表 11.1：Topos 内部语言的 Kripke–Joyal 力迫语义表（在 $\mathcal{E}$ 或 $\mathbf{Sh}(\mathcal{C}, J)$ 中）**

  
  
  
| 内部逻辑公式 | 力迫条件 $U \Vdash \cdots$（对广义元素 $\alpha : U \to X$） |
| --- | --- |
| $\varphi(\alpha) \land \psi(\alpha)$ | $U \Vdash \varphi(\alpha)$ 且 $U \Vdash \psi(\alpha)$ |
| $\varphi(\alpha) \lor \psi(\alpha)$ | 存在覆盖 $\{p_i : U_i \to U\}$（联合满态射族 / 覆盖筛），使对每个 $i$ 有 $U_i \Vdash \varphi(\alpha p_i)$ 或 $U_i \Vdash \psi(\alpha p_i)$ |
| $\varphi(\alpha) \Rightarrow \psi(\alpha)$ | 对任意 $p : V \to U$，若 $V \Vdash \varphi(\alpha p)$ 则 $V \Vdash \psi(\alpha p)$ |
| $\neg \varphi(\alpha)$ | 对任意 $p : V \to U$，若 $V \Vdash \varphi(\alpha p)$ 则 $V \cong 0$（空筛覆盖 $V$） |
| $\forall y : Y,\, \varphi(\alpha, y)$ | 对任意 $p : V \to U$ 与 $\beta : V \to Y$，皆有 $V \Vdash \varphi(\alpha p, \beta)$ |
| $\exists y : Y,\, \varphi(\alpha, y)$ | 存在覆盖 $\{p_i : U_i \to U\}$ 及局部见证 $\beta_i : U_i \to Y$，使对每个 $i$ 有 $U_i \Vdash \varphi(\alpha p_i, \beta_i)$ |

表 11.1 中存在量词 $\exists$ 的语义尤为关键：$U \Vdash \exists y\,\varphi(\alpha, y)$ 并不意味着在整体阶段 $U$ 上存在单个全局见证 $\beta : U \to Y$，而只要求在某个**覆盖**上存在**局部见证**（例如恒等函数 $z\mapsto z$ 在 $\mathbb{C} \setminus \{0\}$ 上局部处处有平方根，却无全局连续平方根）。

在 Topos 内部逻辑与经典逻辑之间，以下三条深刻定理刻画了选择公理、点完备性与保守扩张的边界：

> [!IMPORTANT] 定理 11.21（Diaconescu 定理、Deligne 完备性定理与 Barr 定理）
> 1. **Diaconescu 定理（选择公理蕴含排中律）**：若初等 Topos $\mathcal{E}$ 满足选择公理（每条满态射皆有截面），则 $\mathcal{E}$ 必为**布尔 Topos**，即排中律 $\forall p \in \Omega,\, (p \lor \neg p)$ 在内部逻辑中成立。
> 2. **Deligne 完备性定理**：任何**凝聚 Grothendieck Topos**（coherent topos，特别是一切有限一阶凝聚理论的分类 Topos）皆拥有**足够多的点**——即点逆像族 $\{x^* : \mathcal{E} \to \mathbf{Set}\}$ 联合反映同构（逻辑上对应一阶凝聚/有穷几何理论的 Gödel 完备性定理）。
> 3. **Barr 定理**：对任意 Grothendieck Topos $\mathcal{E}$，存在某个完备布尔代数 $B$（使 $\mathbf{Sh}(B)$ 满足选择公理与排中律）以及一条**满几何态射** $p : \mathbf{Sh}(B) \twoheadrightarrow \mathcal{E}$（即逆像 $p^*$ 忠实且反映同构）。由此推出**Barr 元定理**：若某几何相继式对一切满足选择公理的布尔 Grothendieck Topos 中的理论模型成立，则它对任意 Grothendieck Topos 中的模型也成立。因为 $p^*$ 保持几何公式的解释并反映子对象之间的包含关系。

**Diaconescu 定理的内部语言证明.** 在 $\mathcal{E}$ 的内部语言中，令 $2 \coloneqq 1 + 1 = \{0, 1\}$（其上等词可判定：$0 \neq 1$ 且 $\forall x, y \in 2,\, x = y \lor x \neq y$）。任取真值 $p \in \Omega$，构造 $2$ 的两个非空子集
  
$$
U \coloneqq \{x \in 2 \mid x = 0 \lor p\}, \qquad
    V \coloneqq \{x \in 2 \mid x = 1 \lor p\}.
$$

  显然 $0 \in U$、$1 \in V$，故到二元族 $\{U, V\} \subseteq P(2)$ 的投影为满态射。由选择公理，存在选择函数 $f : \{U, V\} \to 2$ 满足 $f(U) \in U$ 且 $f(V) \in V$。因 $2$ 上等词可判定，有 $f(U) = f(V)$ 或 $f(U) \neq f(V)$：
  
- 若 $f(U) = f(V)$，结合 $(f(U) = 0 \lor p)$ 与 $(f(V) = 1 \lor p)$ 及 $0 \neq 1$，必推得 $p$ 成立；
- 若 $f(U) \neq f(V)$，假设 $p$ 成立则 $U = 2 = V$ 从而 $f(U) = f(V)$ 矛盾，故 $\neg p$ 成立。

  因此恒有 $p \lor \neg p$，$\mathcal{E}$ 为布尔 Topos。 $\blacksquare$

凭借内部语言与 Kripke–Joyal 语义，Topos 在基础数学与工程建模中展现出三类典型应用：

1. **用初等集合语言证明任意 Topos 中的定理**：利用广义元素 $x : S \to X$，仅依赖初等 Topos 内部语言规则的**构造性证明**在一切初等 Topos 中成立。例如，要证明任意有限积范畴里的内部群满足 $(xy)^{-1} = y^{-1}x^{-1}$，用纯交换图需拼接十余个小方框，但在内部语言中只需直接写出逐元素推导 $(xy)(y^{-1}x^{-1}) = x(yy^{-1})x^{-1} = e$ 即可严格完成。
2. **集合范畴初等理论**（ETCS）：在初等 Topos 之上追加四条公理——(1) 终对象 $1$ 为分离元（函数由全局元素决定），(2) $0 \ncong 1$（以上两条合称**良点 Topos**，well-pointed），(3) 存在自然数对象 $(N, 0, s)$（初始递推代数），(4) 选择公理（所有满态射分裂）——即得 Lawvere 集合范畴初等理论（**ETCS**）。它与带选择公理、分离公理模式限于有界公式的 Zermelo 集合论等强（补充适当的替换公理模式后与 ZFC 等强），以函数复合替代隶属关系 $\in$，直接刻画集合与映射的常规操作。
3. **面向工程的时序行为 Topos**：将区间域 $\mathbb{IR} = \{[d, u] \subseteq \mathbb{R} \mid d \le u\}$ 作为底空间，可以构造出面向时序系统的**行为类型 Topos** $\mathbf{BT} = \mathbf{Sh}(\mathbb{IR})$。传感器、控制器与电机都是该 Topos 中的层，而安全契约（如“一旦仪表异常，1 秒内启动推进器并维持 5 秒”）直接写成内部逻辑公式并附带时间邻域模态 $@_t$，使得自动驾驶与航空系统的组合安全性验证具有严密的层论语义。

> [!NOTE] Topos 理论的四种视角
> - **几何视角**：以 Grothendieck 景 $(\mathcal{C}, J)$ 与层范畴 $\mathbf{Sh}(\mathcal{C}, J)$ 为核心，将 Topos 视为推广代数簇与 Zariski/étale 拓扑的“广义空间”，用于定义 étale 上同调。
> - **逻辑与基础视角**：剥离无穷余积与小景依赖，采用初等 Topos 的有限公理（有限极限 + CCC + $\Omega$）与 ETCS，揭示直觉主义高阶逻辑是 Topos 的内生语言。
> - **结构综合视角**：将集合论（ETCS）、几何学（层与无点拓扑 Locale）与泛代数（分类 Topos）三线交织，通过泛性质与几何态射贯通 Topos 的整体结构。
> - **系统建模视角**：把 $\Omega(U) = \mathrm{Open}(U)$ 诠释为“命题何时何地成立的时空真值”，用区间域层 $\mathbf{Sh}(\mathbb{IR})$ 将层论与内部逻辑引入信息物理系统的组合安全验证。

——

#### 有限拓扑上的 Heyting 代数真值与局部截面粘合（Haskell & TypeScript）

在计算机科学中，直觉主义逻辑经由第 9 章的 Curry–Howard 对应与类型系统紧密相连。以下以代码实现有限拓扑空间的 Heyting 代数（例如三值 Sierpiński 空间或一般有限拓扑）以及层粘合校验器，通过可执行实例验证 $\neg\neg P \neq P$ 与局部相容截面的唯一粘合。

  **Haskell 实现**（Heyting 代数类型类与 Sierpiński 空间三值逻辑）：

```haskell
import Prelude hiding (not)

-- Heyting 代数: 偏序由 a <= b <=> meet a b == a 给出, 伴随律 leq c (a ==> b) <=> leq (meet a c) b
class Eq a => Heyting a where
  bot   :: a
  top   :: a
  meet  :: a -> a -> a
  join  :: a -> a -> a
  (==>) :: a -> a -> a

leq :: Heyting a => a -> a -> Bool
leq a b = meet a b == a

neg :: Heyting a => a -> a
neg a = a ==> bot

-- Sierpinski 空间 S = {0, 1}, 开集格 Open(S) = {Empty, Open1, Whole}
data SierpOpen = Empty | Open1 | Whole
  deriving (Eq, Ord, Show, Enum, Bounded)

instance Heyting SierpOpen where
  bot  = Empty
  top  = Whole
  meet = min
  join = max
  -- U ==> V = 最大开集 R 使得 R /\ U <= V
  u ==> v = maximum [ r | r <- [Empty .. Whole], min r u <= v ]

-- 验证直觉主义现象:
-- neg Open1         == Empty
-- neg (neg Open1)   == Whole   (/= Open1 ! 双重否定消去失效)
-- join Open1 (neg Open1) == Open1 (/= Whole ! 排中律失效)
```

  **TypeScript 实现**（一般有限拓扑的 Heyting 运算与层粘合函数）：

```typescript
// 用 bigint 位掩码表示任意有限集上的开子集
class FiniteTopologyHeyting {
  readonly opens: readonly bigint[];
  readonly whole: bigint;

  constructor(opens: readonly bigint[], whole: bigint) {
    this.opens = opens;
    this.whole = whole;
  }

  meet(u: bigint, v: bigint): bigint { return u & v; }
  join(u: bigint, v: bigint): bigint { return u | v; }

  // U => V = 并集 { R in Open | (R \& U) <= V }
  implies(u: bigint, v: bigint): bigint {
    let acc = 0n;
    for (const r of this.opens) {
      if (((r & u) & v) === (r & u)) acc |= r;
    }
    return acc;
  }

  not(u: bigint): bigint { return this.implies(u, 0n); }
}

// 离散有限空间上的函数截面层: 校验重叠相容性并执行唯一粘合
type LocalSection<X extends string, Y> = ReadonlyMap<X, Y>;

function glueSections<X extends string, Y>(
  locals: LocalSection<X, Y>[]
): LocalSection<X, Y> | null {
  const glued = new Map<X, Y>();
  for (const sec of locals) {
    for (const [pt, val] of sec.entries()) {
      // 检查重叠点 U\_i /\ U\_j 上的相容条件: s\_i|\_{overlap} == s\_j|\_{overlap}
      if (glued.has(pt) && glued.get(pt) !== val) {
        return null; // 不相容, 无法粘合!
      }
      glued.set(pt, val);
    }
  }
  return glued;
}
```

——

## 本章习题

1. **11.1** **[基础]**  **Sierpiński 空间的三值 Heyting 逻辑**：设 $S = \{0, 1\}$ 配备 Sierpiński 拓扑 $\mathrm{Open}(S) = \{\emptyset, \{1\}, S\}$。写出该 Heyting 代数上 $\Rightarrow$ 与 $\neg$ 的完整运算表，并验证 $\neg\neg \{1\} = S \neq \{1\}$ 以及 $\{1\} \lor \neg\{1\} \neq S$。
2. **11.2** **[基础]**  **Heyting 代数的基本定律**：直接利用伴随公理 $c \le (a \Rightarrow b) \iff a \land c \le b$ 与 $\neg a = (a \Rightarrow \bot)$，证明在任意 Heyting 代数中均有：(1) $a \land \neg a = \bot$；(2) $a \le \neg\neg a$；(3) 若 $a \le b$ 则 $\neg b \le \neg a$；(4) $\neg\neg\neg a = \neg a$（三重否定恒化为一重否定）。
3. **11.3** **[进阶]**  **简单空间上的层范畴辨识**：(1) 证明单点空间 $\{*\}$ 上的层范畴 $\mathbf{Sh}(\{*\})$ 等价于 $\mathbf{Set}$，且 $\Omega(\{*\})$ 对应经典二元布尔集；(2) 证明 Sierpiński 空间 $S$ 上的层范畴 $\mathbf{Sh}(S)$ 等价于箭头范畴 $\mathbf{Set}^{\to}$（对象为集合映射 $A \to B$，态射为交换方框）。提示：注意检查空集覆盖条件 $F(\emptyset) \cong 1$。
4. **11.4** **[进阶]**  **离散动力系统 Topos 的子对象分类子**：将加法幺半群 $M = (\mathbb{N}, +, 0)$ 视为单对象范畴 $BM$，则预层范畴 $\mathbf{Set}^{BM^{\mathrm{op}}}$ 的对象恰为带自映射的集合 $(X, \alpha : X \to X)$（离散动力系统）。利用米田公式 $\Omega(*) = \mathrm{Sieve}(*)$ 计算子对象分类子 $\Omega$，证明其底层集合同构于 $\mathbb{N} \cup \{\infty\}$（记录“经过多少步演化才落入不变子系统”），并写出其上的演化映射与真值态射 $\mathrm{true} : 1 \to \Omega$。
5. **11.5** **[挑战]**  **切片 Topos 与 Giraud 公理**：设 $\mathcal{E}$ 是满足 Giraud 公理（定理 11.14）的 Grothendieck Topos，$B \in \operatorname{Ob}(\mathcal{E})$。利用 Giraud 公理证明切片范畴 $\mathcal{E}/B$ 依然是一个 Grothendieck Topos（这是定理 11.6 的 Grothendieck 版本）。
6. **11.6** **[编程]**  **有限拓扑的 Heyting 伴随与布尔性检测程序**：扩展本章的 Haskell 或 TypeScript 代码，对任意给定有限拓扑 $\mathrm{Open}(X)$ 穷举验证伴随律 $c \le (a \Rightarrow b) \iff (a \land c) \le b$ 与三重否定恒等式 $\neg\neg\neg a = \neg a$，并编写判定函数检查 $\mathrm{Open}(X)$ 何时退化为布尔代数（提示：测试离散拓扑、平庸拓扑、Sierpiński 拓扑以及 $X = \{1, 2, 3\}$ 上的四开集链 $\{\emptyset, \{1\}, \{1,2\}, X\}$）。
