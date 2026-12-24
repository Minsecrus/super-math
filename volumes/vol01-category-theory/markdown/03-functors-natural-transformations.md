# 第 3 章 函子、自然变换与范畴的等价

> [!TIP] 从“映射的映射”到“高阶同伦”的三级跃迁
> 许多跨领域数学类比在形式化后都体现为范畴之间的保结构映射——**函子**（functor）。在范畴论中，范畴本身也是数学对象；函子犹如拓扑学中的连续映射，它可以把不同对象粘合到一起，却不破坏范畴中箭头复合的网络结构。
>
>   在此之上的第三层级是函子之间的映射，即**自然变换**（natural transformation）：从概念依赖上看，为了严格定义自然变换，须先定义函子；为了定义函子，须先定义范畴。在数学中，自然变换将“不依赖坐标或基选择的典范映射”（如 $V \xrightarrow{\sim} V^{**}$）转化为一条简洁的交换方块；在编程中，自然变换对应于“只重装容器、不触碰内容”的参数多态函数——结构变换与元素变换的先后顺序可以互换。而一旦拥有了自然同构，我们便能超越过于严格的“范畴同构”，定义范畴论中恰当的“相同”概念——**范畴的等价**（equivalence of categories）。

## 3.1 函子：协变、逆变与双函子

> [!NOTE] 定义 3.1（函子、逆变函子与双函子）
> 设 $\mathcal{C}, \mathcal{D}$ 为范畴。
>
> 1. 一个**（协变）函子**（covariant functor） $F : \mathcal{C} \to \mathcal{D}$ 由两部分数据构成：
>
> - 对每个对象 $A \in \mathcal{C}$，指定对象 $FA \in \mathcal{D}$；
> - 对每条态射 $f : A \to A'$（在 $\mathcal{C}$ 中），指定态射 $Ff : FA \to FA'$（在 $\mathcal{D}$ 中），
>
>     满足两条**函子律**（functoriality axioms）：
>
> $$
> F(g \circ f) = Fg \circ Ff \quad (\text{保复合}), \qquad
>       F(\mathrm{id}_A) = \mathrm{id}_{FA} \quad (\text{保恒等}).
> $$
>
>     当 $\mathcal{C} = \mathcal{D}$ 时，称 $F$ 为**自函子**（endofunctor）。
> 2. 从 $\mathcal{C}$ 到 $\mathcal{D}$ 的**逆变函子**（contravariant functor）严格定义为对偶范畴上的协变函子 $F : \mathcal{C}^{\mathrm{op}} \to \mathcal{D}$。显式展开即：对 $\mathcal{C}$ 中每条 $f : A \to A'$，指定*反向*态射 $Ff : FA' \to FA$，满足 $F(g \circ f) = Ff \circ Fg$ 与 $F(\mathrm{id}_A) = \mathrm{id}_{FA}$。（作为良好规范，本书总是显式写出 $F : \mathcal{C}^{\mathrm{op}} \to \mathcal{D}$ 以杜绝变性混淆。）
> 3. 取值于 $\mathbf{Set}$ 的逆变函子 $P : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 称为 $\mathcal{C}$ 上的**预层**（presheaf）。
> 4. 定义域为积范畴的函子 $F : \mathcal{C} \times \mathcal{D} \to \mathcal{E}$ 称为**双函子**（bifunctor）；特别地，形如 $P : \mathcal{C}^{\mathrm{op}} \times \mathcal{D} \to \mathbf{Set}$ 的双函子称为**副函子**（profunctor）。

全体小范畴与函子在常规复合下构成大范畴 $\mathbf{Cat}$（类似地，局部小范畴与函子构成 $\mathbf{CAT}$）。由函子律可直接推出函子保持同构与分裂单/满态射：

> [!IMPORTANT] 引理 3.2（函子保持同构与分裂单/满态射）
> 设 $F : \mathcal{C} \to \mathcal{D}$ 为函子，$f : X \to Y$ 为 $\mathcal{C}$ 中的态射。若 $f$ 是分裂单态射或分裂满态射，则 $Ff : FX \to FY$ 在 $\mathcal{D}$ 中相应地仍是分裂单态射或分裂满态射，且其单边逆被 $F$ 映为 $Ff$ 的单边逆；特别地，若 $f$ 是同构，则 $Ff$ 也是同构，且 $(Ff)^{-1} = F(f^{-1})$。

**证明.** 若 $g : Y \to X$ 满足 $g \circ f = \mathrm{id}_X$，由函子律立得
  
$$
(Fg) \circ (Ff) = F(g \circ f) = F(\mathrm{id}_X) = \mathrm{id}_{FX}.
$$

  这立即证明了分裂单态射与分裂满态射被保持；若同时还有 $f \circ g = \mathrm{id}_Y$，同理得 $(Ff) \circ (Fg) = \mathrm{id}_{FY}$，故 $Ff$ 是同构且逆为 $Fg$。 $\blacksquare$

尽管函子律形式简洁，但结合代数拓扑中的基本不变量，即可直接证明经典不动点定理：

> [!IMPORTANT] 定理 3.3（Brouwer 不动点定理）
> 二维闭圆盘 $D^2$ 到自身的任意连续映射 $f : D^2 \to D^2$ 必至少有一个不动点（即存在 $x \in D^2$ 使 $f(x) = x$）。

**证明.** 反证法：假设存在连续映射 $f : D^2 \to D^2$ 对一切 $x \in D^2$ 均有 $f(x) \neq x$。对任意 $x \in D^2$，从 $x$ 出发沿 $x - f(x)$ 方向作射线，交圆盘边界 $S^1$ 于唯一一点 $r(x)$。易见 $r : D^2 \to S^1$ 连续，且对边界上每一点 $x \in S^1$ 均有 $r(x) = x$。记边界嵌入为 $i : S^1 \hookrightarrow D^2$，则 $r \circ i = \mathrm{id}_{S^1}$（即 $i$ 在 $\mathbf{Top}$ 中是分裂单态射）。

  在 $S^1$ 上任取基点 $x_0$，将 $i$ 与 $r$ 视为带基点拓扑空间范畴 $\mathbf{Top}_*$ 中的态射，对其施加基本群函子 $\pi_1 : \mathbf{Top}_* \to \mathbf{Grp}$：
  
```mermaid
flowchart LR
    n0_0["π_1(S^1, x_0)"]
    n0_1["π_1(D^2, x_0)"]
    n0_2["π_1(S^1, x_0)."]
    n0_0 -->|"π_1(i)"| n0_1
    n0_0 -->|"id_π_1(S^1, x_0)"| n0_2
    n0_1 -->|"π_1(r)"| n0_2
```

  由函子律，必有 $\pi_1(r) \circ \pi_1(i) = \pi_1(r \circ i) = \pi_1(\mathrm{id}_{S^1}) = \mathrm{id}_{\pi_1(S^1, x_0)}$。然而由代数拓扑知 $\pi_1(S^1, x_0) \cong \mathbb{Z}$，而可缩圆盘满足 $\pi_1(D^2, x_0) \cong \{0\}$。穿过平凡群 $\{0\}$ 的复合群同态 $\mathbb{Z} \to \{0\} \to \mathbb{Z}$ 必为零同态，不可能等于将生成元 $1$ 映至 $1$ 的恒等同态 $\mathrm{id}_\mathbb{Z}$，矛盾。故 $f$ 必有不动点。 $\blacksquare$

（注：上述证明所用的 $\pi_1(S^1) \cong \mathbb{Z}$ 将于卷五·第 9 章补全闭环；Brouwer 不动点定理的光滑、同调与组合等异路证法另见卷五·第 1、3、10 章与卷九·第 9 章。）

#### 例 3.4（横跨数学各分支的核心函子群像）

  
1. **遗忘函子与自由函子**：遗忘函子 $U : \mathbf{Grp} \to \mathbf{Set}$、$U : \mathbf{Ring} \to \mathbf{Ab}$ 遗忘*结构*，而包含函子 $I : \mathbf{Ab} \hookrightarrow \mathbf{Grp}$ 遗忘*性质*（遗忘结构本身同样具有重要作用：证明任意有限域的阶必为素数幂的关键一步，即是忘掉乘法、将其视为素域上的向量空间）。与之相对的是自由群函子 $F : \mathbf{Set} \to \mathbf{Grp}$、自由向量空间函子 $F : \mathbf{Set} \to \mathbf{Vect}_k$ 与多项式环函子 $\mathbb{Z}[-] : \mathbf{Set} \to \mathbf{CRing}$。
2. **微积分链式法则 = 导数函子**：设 $\mathbf{Euclid}_*$ 为带基点欧氏空间 $(\mathbb{R}^n, a)$ 与保基点可微映射构成的范畴。赋值 $(\mathbb{R}^n, a) \mapsto n$、可微映射 $f \mapsto$ 其在 $a$ 处的 Jacobian 矩阵 $Df(a) \in \mathbf{Mat}_\mathbb{R}(n, m)$ 定义了函子 $D : \mathbf{Euclid}_* \to \mathbf{Mat}_\mathbb{R}$——函子律 $D(g \circ f)(a) = Dg(f(a)) \cdot Df(a)$ 恰为多元微积分的**链式法则**。
3. **代数拓扑与代数几何**：协变函子 $\pi_1 : \mathbf{Top}_* \to \mathbf{Grp}$、同调群 $H_n : \mathbf{Top} \to \mathbf{Ab}$；逆变函子：上同调群 $H^n : \mathbf{Top}^{\mathrm{op}} \to \mathbf{Ab}$、连续函数环 $C(-) : \mathbf{Top}^{\mathrm{op}} \to \mathbf{Ring}$（对连续映射 $f : X \to Y$ 诱导拉回同态 $q \mapsto q \circ f$，体现“代数与几何对偶”）、交换环的素谱 $\mathrm{Spec} : \mathbf{CRing}^{\mathrm{op}} \to \mathbf{Top}$、拓扑空间开集偏序 $\mathcal{O}(X)$ 上的连续函数预层 $\mathcal{O}(X)^{\mathrm{op}} \to \mathbf{Set}$。
4. **线性对偶函子**：对偶空间赋值 $(-)^* = \operatorname{Hom}(-, k) : \mathbf{Vect}_k^{\mathrm{op}} \to \mathbf{Vect}_k$ 是逆变函子，将线性映射 $\phi : V \to W$ 映为拉回映射 $\phi^* : W^* \to V^*,\; \omega \mapsto \omega \circ \phi$。再复合一次便得到*协变*的二次对偶函子 $(-)^{**} : \mathbf{Vect}_k \to \mathbf{Vect}_k$。
5. **小结构间的函子**：单对象范畴间的函子 $BM \to BN$ 即**幺半群/群同态**；函子 $BG \to \mathbf{Set}$ 即**左 $G$-集**，函子 $BG \to \mathbf{Vect}_k$ 即**群 $G$ 的线性表示**（且由引理 3.2，群元素自动作用为线性自同构）；而预序集之间的函子即**单调保序映射**。
6. **双边态射集函子**（Hom-functor）：对任意局部小范畴 $\mathcal{C}$，存在副函子
    
$$
\mathcal{C}(-, -) : \mathcal{C}^{\mathrm{op}} \times \mathcal{C} \longrightarrow \mathbf{Set}, \qquad
      (X, Y) \longmapsto \mathcal{C}(X, Y),
$$

    将态射对 $(f : W \to X,\; h : Y \to Z)$ 映为前后复合映射 $g \mapsto h \circ g \circ f$（第一槽前复合必逆变，第二槽后复合必协变）。

与集合间的单射与满射相类比，我们按“局部态射集”与“本质覆盖”来分类函子。

> [!NOTE] 定义 3.5（忠实、满与本质满函子）
> 称函子 $F : \mathcal{C} \to \mathcal{D}$ 为：
>
> - **忠实的**（faithful），若对每对对象 $X, Y \in \mathcal{C}$，映射 $F_{X,Y} : \mathcal{C}(X, Y) \to \mathcal{D}(FX, FY)$ 是单射；
> - **满的**（full），若对每对对象 $X, Y \in \mathcal{C}$，映射 $F_{X,Y} : \mathcal{C}(X, Y) \to \mathcal{D}(FX, FY)$ 是满射；
> - **全忠实的**（fully faithful），若它既满又忠实（即每个 $F_{X,Y}$ 都是双射）；
> - **对象上本质满的**（essentially surjective on objects），若对每个 $D \in \mathcal{D}$，存在 $C \in \mathcal{C}$ 使得 $FC \cong D$。

> [!WARNING] 关于函子的三大经典陷阱
> 1. **函子的像未必是子范畴**：设 $\mathcal{A}$ 有四个对象与两条孤立箭头 $A \xrightarrow{f} B$ 和 $B' \xrightarrow{g} C$，$\mathcal{B}$ 为 $X \xrightarrow{p} Y \xrightarrow{q} Z$（含复合 $qp$）。令 $F(A)=X,\; F(B)=F(B')=Y,\; F(C)=Z,\; F(f)=p,\; F(g)=q$。则 $p, q$ 皆在 $F$ 的像中，但它们的复合 $q \circ p$ 却不在像中。
> 2. **忠实/满是“局部”条件，而非全局单/满射**：忠实仅意味着当 $f, g : X \rightrightarrows Y$ *并行*且 $Ff = Fg$ 时必有 $f = g$；不同定义域/余域的两条箭头仍可被忠实函子映至同一条箭头（如把两个孤立点压成一个点的函子）。
> 3. **并非所有自然构造都具函子性**：例如取群的中心 $Z(G)$ 无法扩充为 $\mathbf{Grp} \to \mathbf{Grp}$ 上的函子（见习题 3.1）。

## 3.2 自然变换、函子范畴与二维复合演算

> [!NOTE] 定义 3.6（自然变换与自然同构）
> 设 $F, G : \mathcal{C} \rightrightarrows \mathcal{D}$ 为一对并行函子。一个从 $F$ 到 $G$ 的**自然变换**（natural transformation），记作 $\alpha : F \Rightarrow G$，是一族由 $\mathcal{C}$ 的对象指标化的 $\mathcal{D}$ 中态射 $(\alpha_A : FA \to GA)_{A \in \mathcal{C}}$（称为 $\alpha$ 在 $A$ 处的**分量 / component**），使得对 $\mathcal{C}$ 中任意态射 $f : A \to A'$，下方**自然性方块**（naturality square）在 $\mathcal{D}$ 中交换，即
>
> $$
> Gf \circ \alpha_A = \alpha_{A'} \circ Ff.
> $$
>
>   当所有分量 $\alpha_A : FA \to GA$ 都是 $\mathcal{D}$ 中的同构时，称 $\alpha$ 为**自然同构**（natural isomorphism），记作 $\alpha : F \cong G$，或称“$FA \cong GA$ 关于 $A$ 自然”。我们也常以紧随其后的球状二维图（globular diagram）表示自然变换：

```mermaid
flowchart LR
    n0_0["FA"]
    n0_1["FA'"]
    n1_0["GA"]
    n1_1["GA'"]
    n0_0 -->|"Ff"| n0_1
    n0_0 -->|"α_A"| n1_0
    n0_1 -->|"α_A'"| n1_1
    n1_0 -->|"Gf"| n1_1
```

```mermaid
flowchart LR
    n0_0["C"]
    n0_1["D"]
    n0_0 -->|"F"| n0_1
    n0_0 -->|"G"| n0_1
```

自然变换可以逐分量地**纵向复合**（vertical composition）：若 $\alpha : F \Rightarrow G$ 且 $\beta : G \Rightarrow H$，定义 $(\beta \circ \alpha)_A \coloneqq \beta_A \circ \alpha_A : FA \to HA$；由交换方块的垂直粘贴律，它仍是自然变换。再配上恒等自然变换 $(\mathrm{id}_F)_A = \mathrm{id}_{FA}$，从 $\mathcal{C}$ 到 $\mathcal{D}$ 的全体函子与自然变换便构成**函子范畴**（functor category），记作 $[\mathcal{C}, \mathcal{D}]$ 或 $\operatorname{Fun}(\mathcal{C}, \mathcal{D})$ 或 $\mathcal{D}^{\mathcal{C}}$。据此，第 1 章的“图”现在获得了严格定义：**范畴 $\mathcal{C}$ 中形状为小范畴 $\mathcal{I}$ 的图，即一个函子 $D : \mathcal{I} \to \mathcal{C}$，而图之间的态射即自然变换**。

> [!IMPORTANT] 引理 3.7（自然同构即函子范畴中的同构）
> 自然变换 $\alpha : F \Rightarrow G$ 是函子范畴 $[\mathcal{C}, \mathcal{D}]$ 中的同构，当且仅当对每个 $A \in \mathcal{C}$，分量 $\alpha_A : FA \to GA$ 是 $\mathcal{D}$ 中的同构。

**证明.** ($\Rightarrow$) 若存在自然变换 $\beta : G \Rightarrow F$ 使 $\beta \circ \alpha = \mathrm{id}_F$ 且 $\alpha \circ \beta = \mathrm{id}_G$，则逐分量即有 $\beta_A \circ \alpha_A = \mathrm{id}_{FA}$ 与 $\alpha_A \circ \beta_A = \mathrm{id}_{GA}$，故每个 $\alpha_A$ 是同构。

  ($\Leftarrow$) 设每个 $\alpha_A$ 均有逆 $\alpha_A^{-1} : GA \to FA$。只需验证族 $(\alpha_A^{-1})_{A \in \mathcal{C}}$ 满足自然性。对任意 $f : A \to A'$，将已知的自然性等式 $Gf \circ \alpha_A = \alpha_{A'} \circ Ff$ 两端左复合 $\alpha_{A'}^{-1}$、右复合 $\alpha_A^{-1}$：
  
$$
\alpha_{A'}^{-1} \circ Gf = \alpha_{A'}^{-1} \circ (Gf \circ \alpha_A) \circ \alpha_A^{-1}
    = \alpha_{A'}^{-1} \circ (\alpha_{A'} \circ Ff) \circ \alpha_A^{-1} = Ff \circ \alpha_A^{-1}.
$$

  这正是 $\alpha^{-1} : G \Rightarrow F$ 的自然性方块。显然 $\alpha^{-1}$ 与 $\alpha$ 在 $[\mathcal{C}, \mathcal{D}]$ 中互逆。 $\blacksquare$

#### 例 3.8（自然与不自然的经典试金石）

  
1. **二次对偶 $V \cong V^{**}$ 自然，而一次对偶 $V \cong V^*$ 不自然**：
    对任意 $k$-向量空间 $V$，定义求值映射 $\operatorname{ev}_V : V \to V^{**},\; v \mapsto (\omega \mapsto \omega(v))$。对任意线性映射 $\phi : V \to W$、任意 $v \in V$ 与任意泛函 $\omega \in W^*$：
    
$$
\bigl(\phi^{**}(\operatorname{ev}_V(v))\bigr)(\omega) = \operatorname{ev}_V(v)(\phi^*(\omega)) = (\omega \circ \phi)(v) = \omega(\phi(v)) = \bigl(\operatorname{ev}_W(\phi(v))\bigr)(\omega).
$$

    故 $\operatorname{ev} : \mathrm{id}_{\mathbf{Vect}_k} \Rightarrow (-)^{**}$ 是自然变换；限制到有限维向量空间 $\mathbf{FdVect}_k$ 时每个分量都是同构，因而 $\operatorname{ev} : \mathrm{id}_{\mathbf{FdVect}_k} \cong (-)^{**}$ 是**自然同构**，不依赖任何基的选择。相反，对一次对偶，不仅 $(-)^*$ 是逆变函子（变性冲突），更本质地，任何同构 $V \cong V^*$ 均依赖基的选择，改变坐标后不再保持不变。
2. **行列式 $\det : M_n \Rightarrow U$**：将交换环 $R \in \mathbf{CRing}$ 映至 $n \times n$ 矩阵乘法幺半群 $M_n(R)$ 及乘法幺半群 $U(R)$ 得到两个函子 $M_n, U : \mathbf{CRing} \to \mathbf{Mon}$。行列式 $\det_R : M_n(R) \to U(R)$ 因为对一切交换环都由同一套多项式公式定义，与任意环同态诱导的矩阵映射交换，从而精确构成自然变换 $\det : M_n \Rightarrow U$。
3. **群等变映射与偏序逐点序**：两个左 $G$-集 $X, Y : BG \rightrightarrows \mathbf{Set}$ 之间的自然变换，恰为满足 $\alpha(g \cdot x) = g \cdot \alpha(x)$ 的**$G$-等变映射**；类似地，两个 $G$-线性表示 $R, S : BG \rightrightarrows \mathbf{Vect}_k$ 之间的自然变换，恰为与群作用交换的**$G$-等变线性映射**（亦称缠结映射）。两个偏序集间保序映射 $f, g : (P,\le) \rightrightarrows (Q,\le)$ 之间存在自然变换当且仅当逐点满足 $f(p) \le g(p)$，且若存在则该自然变换唯一。
4. **不可克隆性质的范畴体现**：对自函子 $F(V) = V \otimes_k V$，任何企图按基写成 $\sum v^i e_i \mapsto \sum v^i e_i \otimes e_i$ 的“克隆”映射都依赖基的选择；事实上，从 $\mathrm{id}_{\mathbf{Vect}_k}$ 到 $(-\otimes-)$ 仅存在**零自然变换**。

然而，**逐对象同构 $\nRightarrow$ 自然同构**：

> [!IMPORTANT] 命题 3.9（有限生成阿贝尔群挠分解的非自然性）
> 记 $\mathbf{Ab}_{\mathrm{fg}}$ 为有限生成阿贝尔群范畴，$TA$ 为 $A$ 的挠子群（有限阶元素构成的群）。尽管每个对象 $A \in \mathbf{Ab}_{\mathrm{fg}}$ 都满足 $A \cong TA \oplus (A/TA)$，但**不存在**关于 $A$ 自然的同构 $\phi_A : A \xrightarrow{\sim} TA \oplus (A/TA)$。

**证明.** 反证法。假设存在自然同构 $\phi : \mathrm{id}_{\mathbf{Ab}_{\mathrm{fg}}} \cong T(-) \oplus (-/T(-))$。注意到商映射 $\pi_A : A \twoheadrightarrow A/TA$ 与直和嵌入 $i_A : A/TA \hookrightarrow TA \oplus (A/TA)$ 皆关于 $A$ 自然，于是复合
  
$$
\alpha_A \coloneqq \phi_A^{-1} \circ i_A \circ \pi_A : A \longrightarrow A
$$

  定义了恒等函子的一个自然自同态 $\alpha : \mathrm{id}_{\mathbf{Ab}_{\mathrm{fg}}} \Rightarrow \mathrm{id}_{\mathbf{Ab}_{\mathrm{fg}}}$。

  我们断言：任何此类自然自同态 $\alpha$ 必为乘以某个固定整数 $n \in \mathbb{Z}$。事实上，$\alpha_\mathbb{Z} : \mathbb{Z} \to \mathbb{Z}$ 是群自同态，必具有形式 $\alpha_\mathbb{Z}(k) = nk$（其中 $n = \alpha_\mathbb{Z}(1) \in \mathbb{Z}$）。对任意 $A \in \mathbf{Ab}_{\mathrm{fg}}$ 和任意元素 $a \in A$，考虑唯一送 $1 \mapsto a$ 的群同态 $\hat{a} : \mathbb{Z} \to A$。由 $\alpha$ 的自然性方块 $\alpha_A \circ \hat{a} = \hat{a} \circ \alpha_\mathbb{Z}$，两边作用于 $1 \in \mathbb{Z}$ 立得：
  
$$
\alpha_A(a) = (\alpha_A \circ \hat{a})(1) = (\hat{a} \circ \alpha_\mathbb{Z})(1) = \hat{a}(n) = n \cdot a.
$$

  现在代入两个特殊群导出矛盾：
  
- 取 $A = \mathbb{Z}$：因为 $T\mathbb{Z} = 0$，$\pi_\mathbb{Z}$ 与 $i_\mathbb{Z}$ 都是同构，故 $\alpha_\mathbb{Z} = n \cdot (-)$ 必为 $\mathbb{Z}$ 的自同构，迫使 $n = \pm 1$；
- 取 $A = \mathbb{Z}/2\mathbb{Z}$：它是全挠群，故 $A/TA = 0$，迫使 $\alpha_{\mathbb{Z}/2\mathbb{Z}} = 0$，即 $n \equiv 0 \pmod 2$。

  $n = \pm 1$ 与 $n \equiv 0 \pmod 2$ 矛盾，证毕。 $\blacksquare$

自然变换除了同槽内的**纵向复合** $\beta \circ \alpha$，还支持跨范畴的**须饰运算**（whiskering）与**横向复合**（horizontal composition）：

> [!NOTE] 定义 3.10（须饰运算与横向复合）
> 设范畴与函子、自然变换如下图所示：$\alpha : F \Rightarrow G$（$F, G : \mathcal{C} \rightrightarrows \mathcal{D}$）且 $\beta : H \Rightarrow I$（$H, I : \mathcal{D} \rightrightarrows \mathcal{E}$）。
>
> - **右须饰（前复合函子）** $\beta F : HF \Rightarrow IF$ 的分量为 $(\beta F)_C \coloneqq \beta_{FC}$；
> - **左须饰（后复合函子）** $H\alpha : HF \Rightarrow HG$ 的分量为 $(H\alpha)_C \coloneqq H(\alpha_C)$；
> - **横向复合** $\beta * \alpha : HF \Rightarrow IG$ 定义为如下自然性方块的公共对角线：
>
> $$
> (\beta * \alpha)_C \coloneqq \beta_{GC} \circ H(\alpha_C) = I(\alpha_C) \circ \beta_{FC} : H(FC) \longrightarrow I(GC)
> $$
>
>     （等价于 $\beta * \alpha \coloneqq (\beta G) \circ (H\alpha) = (I\alpha) \circ (\beta F)$，两式相等恰由 $\beta$ 在态射 $\alpha_C : FC \to GC$ 处的自然性保证）。

```mermaid
flowchart LR
    n0_0["C"]
    n0_1["D"]
    n0_2["E"]
    n0_0 -->|"F"| n0_1
    n0_0 -->|"G"| n0_1
    n0_1 -->|"H"| n0_2
    n0_1 -->|"I"| n0_2
```

```mermaid
flowchart LR
    n0_0["HFC"]
    n0_1["HGC"]
    n1_0["IFC"]
    n1_1["IGC"]
    n0_0 -->|"H(α_C)"| n0_1
    n0_0 -->|"β_FC"| n1_0
    n0_0 -.->|"(β * α)_C"| n1_1
    n0_1 -->|"β_GC"| n1_1
    n1_0 -->|"I(α_C)"| n1_1
```

> [!IMPORTANT] 命题 3.11（互换律 / Interchange Law）
> 给定可同时纵、横复合的自然变换 $\alpha : F \Rightarrow G$、$\gamma : G \Rightarrow P$（$\mathcal{C} \to \mathcal{D}$）以及 $\beta : H \Rightarrow I$、$\delta : I \Rightarrow Q$（$\mathcal{D} \to \mathcal{E}$），则“先纵后横”等于“先横后纵”：
>
> $$
> (\delta \circ \beta) * (\gamma \circ \alpha) = (\delta * \gamma) \circ (\beta * \alpha) : HF \Longrightarrow QP.
> $$

**证明.** 对每个 $C \in \mathcal{C}$，利用横向复合的定义、$I$ 的函子律与 $\beta$ 在复合态射 $\gamma_C \circ \alpha_C : FC \to PC$ 处的自然性方块直接推演：
  
$$
\begin{aligned}
\bigl((\delta * \gamma) \circ (\beta * \alpha)\bigr)_C
    &= (\delta * \gamma)_C \circ (\beta * \alpha)_C
     = \bigl(\delta_{PC} \circ I(\gamma_C)\bigr) \circ \bigl(I(\alpha_C) \circ \beta_{FC}\bigr) \\
    &= \delta_{PC} \circ I(\gamma_C \circ \alpha_C) \circ \beta_{FC}
     = \delta_{PC} \circ \beta_{PC} \circ H(\gamma_C \circ \alpha_C) \\
    &= (\delta \circ \beta)_{PC} \circ H\bigl((\gamma \circ \alpha)_C\bigr)
     = \bigl((\delta \circ \beta) * (\gamma \circ \alpha)\bigr)_C. \qedhere
\end{aligned}
$$ $\blacksquare$

由此可见**2-范畴**（2-category）的基本结构：在 $\mathbf{Cat}$ 中，小范畴是 $0$-胞腔（对象），函子是 $1$-态射，自然变换是 $2$-态射，纵向与横向两种复合通过互换律相容。

## 3.3 范畴的等价与骨架：什么才是范畴的“相同”？

范畴论建立了一座层层递进的“相同性阶梯”：

  集合的元素 $\longleftrightarrow$ **相等**；
  范畴的对象 $\longleftrightarrow$ **同构**；
  平行的函子 $\longleftrightarrow$ **自然同构**；
  两个范畴 $\longleftrightarrow$ **范畴的等价**。

为何“范畴的同构”（$G \circ F = \mathrm{id}_{\mathcal{C}}$ 且 $F \circ G = \mathrm{id}_{\mathcal{D}}$）过于严苛？考察集合与*部分函数*的范畴 $\mathbf{Set}_\partial$ 与带基点集合范畴 $\mathbf{Set}_*$：加基点函子 $(-)_+ : \mathbf{Set}_\partial \to \mathbf{Set}_*$（$X_+ \coloneqq (X \sqcup \{*\}, *)$）与去基点函子 $U : \mathbf{Set}_* \to \mathbf{Set}_\partial$（$U(X, x) \coloneqq X \setminus \{x\}$）满足 $U(-)_+ \cong \mathrm{id}_{\mathbf{Set}_\partial}$，而 $(U-)_+$ 把 $(X, x)$ 映为 $\bigl((X \setminus \{x\}) \sqcup \{*\}, *\bigr)$——它与 $(X, x)$ *自然同构*，却并不*严格相等*。将严格等式放松为自然同构，便得到范畴论中最核心的“相同”概念：

> [!NOTE] 定义 3.12（范畴的等价与骨架）
> 1. 范畴 $\mathcal{C}$ 与 $\mathcal{D}$ 之间的一个**等价**（equivalence of categories）是一对函子 $F : \mathcal{C} \rightleftarrows \mathcal{D} : G$ 连同两个自然同构
>
> $$
> \eta : \mathrm{id}_{\mathcal{C}} \xrightarrow{\;\sim\;} G \circ F, \qquad
>       \varepsilon : F \circ G \xrightarrow{\;\sim\;} \mathrm{id}_{\mathcal{D}}.
> $$
>
>     此时称 $\mathcal{C}$ 与 $\mathcal{D}$ **等价**，记作 $\mathcal{C} \simeq \mathcal{D}$，称 $F, G$ 为等价函子。
> 2. 称范畴 $\mathcal{C}$ 为**骨架范畴**（skeletal category），若每个同构类仅含一个对象（即 $X \cong Y \Rightarrow X = Y$）。与 $\mathcal{C}$ 等价的骨架范畴称为 $\mathcal{C}$ 的**骨架**（skeleton） $\mathrm{sk}(\mathcal{C})$（在范畴同构意义下唯一）。

正如只需检验分量皆同构即可判定自然同构，判定一个函子能否扩张成范畴等价也有如下刻画；其证明反复用到一条四方块辅助引理。

> [!IMPORTANT] 引理 3.13（同构共轭传输）
> 给定态射 $f : a \to b$ 及同构 $u : a \xrightarrow{\sim} a'$、$v : b \xrightarrow{\sim} b'$，存在唯一态射 $f' : a' \to b'$（即 $f' = v \circ f \circ u^{-1}$）使方块 $f' \circ u = v \circ f$ 交换。

> [!IMPORTANT] 定理 3.14（范畴等价的等价刻画）
> 若函子 $F : \mathcal{C} \to \mathcal{D}$ 构成范畴等价，则 $F$ 必为**满的、忠实的、且对象上本质满的**。反之（在选择公理下），任何全忠实且本质满的函子 $F : \mathcal{C} \to \mathcal{D}$ 必构成范畴等价。

**证明.** ($\Rightarrow$) 设 $(F, G, \eta : \mathrm{id}_{\mathcal{C}} \cong GF,\; \varepsilon : FG \cong \mathrm{id}_{\mathcal{D}})$ 为等价。对任意 $D \in \mathcal{D}$，同构 $\varepsilon_D : F(GD) \xrightarrow{\sim} D$ 立即说明 $F$ 本质满。对并行态射 $f, g : C \rightrightarrows C'$，若 $Ff = Fg$，则 $GFf = GFg$；由 $\eta$ 的自然性方块，有
  
$$
f = \eta_{C'}^{-1} \circ GFf \circ \eta_C = \eta_{C'}^{-1} \circ GFg \circ \eta_C = g,
$$

  故 $F$ 忠实；由对称性 $G$ 亦忠实。再任取 $k : FC \to FC'$，令 $h \coloneqq \eta_{C'}^{-1} \circ Gk \circ \eta_C : C \to C'$；由 $\eta$ 的自然性与引理 3.13，$GFh = \eta_{C'} \circ h \circ \eta_C^{-1} = Gk$。因 $G$ 忠实，立得 $Fh = k$，故 $F$ 满。

  ($\Leftarrow$) 设 $F : \mathcal{C} \to \mathcal{D}$ 全忠实且本质满。我们分四步构造逆等价函子 $G : \mathcal{D} \to \mathcal{C}$ 及自然同构 $\varepsilon, \eta$：
  
1. *构造 $G$ 的对象作用与 $\varepsilon$*：由本质满性与选择公理，对每个 $D \in \mathcal{D}$，选定一个对象 $GD \in \mathcal{C}$ 及一条同构 $\varepsilon_D : F(GD) \xrightarrow{\sim} D$。
2. *构造 $G$ 的态射作用并确保 $\varepsilon$ 自然*：对每条态射 $\ell : D \to D'$，考虑复合 $\varepsilon_{D'}^{-1} \circ \ell \circ \varepsilon_D : F(GD) \to F(GD')$。因 $F$ 全忠实，存在**唯一**态射 $G\ell : GD \to GD'$ 使得 $F(G\ell) = \varepsilon_{D'}^{-1} \circ \ell \circ \varepsilon_D$，即下方第一方块交换。这同时自动保证了 $\varepsilon : FG \cong \mathrm{id}_{\mathcal{D}}$ 的自然性。
3. *验证 $G$ 的函子律*：对 $\mathrm{id}_D$，$F(G\mathrm{id}_D) = \varepsilon_D^{-1} \circ \mathrm{id}_D \circ \varepsilon_D = \mathrm{id}_{FGD} = F(\mathrm{id}_{GD})$，由 $F$ 忠实得 $G(\mathrm{id}_D) = \mathrm{id}_{GD}$。对可复合的 $\ell : D \to D'$ 与 $\ell' : D' \to D''$，
    
$$
F(G\ell' \circ G\ell) = F(G\ell') \circ F(G\ell) = (\varepsilon_{D''}^{-1} \ell' \varepsilon_{D'}) \circ (\varepsilon_{D'}^{-1} \ell \varepsilon_D) = \varepsilon_{D''}^{-1} (\ell' \ell) \varepsilon_D = F(G(\ell' \ell)),
$$

    再由 $F$ 忠实立得 $G\ell' \circ G\ell = G(\ell' \circ \ell)$。故 $G : \mathcal{D} \to \mathcal{C}$ 是函子。
4. *构造自然同构 $\eta : \mathrm{id}_{\mathcal{C}} \cong GF$*：对每个 $C \in \mathcal{C}$，因 $F$ 全忠实，存在唯一态射 $\eta_C : C \to GFC$ 满足 $F(\eta_C) = \varepsilon_{FC}^{-1} : FC \xrightarrow{\sim} FGFC$。因为全忠实函子反映同构（见习题 3.3），每个 $\eta_C$ 皆为同构。最后检验 $\eta$ 的自然性：对任意 $f : C \to C'$，考察下方第二矩形——外框两边均等于 $Ff$（因 $\varepsilon_{FC} \circ F\eta_C = \mathrm{id}_{FC}$），右半方块因 $\varepsilon$ 自然而交换，又因 $\varepsilon_{FC'}$ 是同构可左消去，故左半方块必交换，即 $F(\eta_{C'} \circ f) = F(GFf \circ \eta_C)$；再由 $F$ 忠实，立得 $\eta_{C'} \circ f = GFf \circ \eta_C$。\qedhere $\blacksquare$

```mermaid
flowchart LR
    n0_0["FGD"]
    n0_1["D"]
    n1_0["FGD'"]
    n1_1["D'"]
    n0_0 -->|"ε_D \sim"| n0_1
    n0_0 -->|"F(G\ell)"| n1_0
    n0_1 -->|"\ell"| n1_1
    n1_0 -->|"ε_D' \sim"| n1_1
```

```mermaid
flowchart LR
    n0_0["FC"]
    n0_1["FGFC"]
    n0_2["FC"]
    n1_0["FC'"]
    n1_1["FGFC'"]
    n1_2["FC'"]
    n0_0 -->|"Fη_C"| n0_1
    n0_0 -->|"Ff"| n1_0
    n0_1 -->|"ε_FC"| n0_2
    n0_1 -->|"FGFf"| n1_1
    n0_2 -->|"Ff"| n1_2
    n1_0 -->|"Fη_C'"| n1_1
    n1_1 -->|"ε_FC'"| n1_2
```

#### 例 3.15（范畴等价的典型实例）

  
1. **抽象线性代数与具体矩阵代数的等价 $\mathbf{Mat}_k \simeq \mathbf{FdVect}_k$**：定义函子 $k^{(-)} : \mathbf{Mat}_k \to \mathbf{FdVect}_k$，将自然数 $n \in \mathbb{N}$ 映至标准空间 $k^n$（其中 $k^0 = \{0\}$），将 $m \times n$ 矩阵 $A$ 映至左乘线性映射 $\phi_A : k^n \to k^m$。线性代数基本定理断言 $k^{(-)}$ 全忠实（线性映射 $k^n \to k^m$ 与 $m\times n$ 矩阵一一对应）且本质满（每个有限维空间选一组基即同构于 $k^n$）。由定理 3.14，立得 $\mathbf{Mat}_k \simeq \mathbf{FdVect}_k$，而且 $\mathbf{Mat}_k$ 恰是 $\mathbf{FdVect}_k$ 的**骨架**。
2. **有限集范畴的骨架**：在 $\mathbf{FinSet}$ 中对每个 $n \in \mathbb{N}$ 仅保留一个标准 $n$ 元集 $\underline{n} = \{1,\dots,n\}$，其满子范畴等价于整个 $\mathbf{FinSet}$。
3. **连通群胚与基点无关性**：对任意连通群胚 $\mathcal{G}$ 和任选对象 $g \in \mathcal{G}$，包含函子 $B(\operatorname{Aut}_{\mathcal{G}}(g)) \hookrightarrow \mathcal{G}$ 显然全忠实且本质满，故 $\mathcal{G} \simeq B(\operatorname{Aut}_{\mathcal{G}}(g))$。特化到道路连通空间 $X$ 的基本群胚 $\Pi_1 X$，立得任意两点 $x, x' \in X$ 处的基本群同构：$\pi_1(X, x) \cong \pi_1(X, x')$。
4. **代数与几何的经典对偶性 $\mathcal{A}^{\mathrm{op}} \simeq \mathcal{B}$**：Stone 对偶（布尔代数 $^{\mathrm{op}} \simeq$ Stone 空间）、Gelfand–Naimark 对偶（交换幺 $C^*$-代数 $^{\mathrm{op}} \simeq$ 紧 Hausdorff 空间）、代数几何基本对偶（代数闭域上仿射簇 $\simeq$ 有限生成无幂零元 $k$-代数 $^{\mathrm{op}}$）以及 Pontryagin 对偶（局部紧阿贝尔群自对偶）。
5. **等价不变性**：范畴论中通常将“在范畴等价下不保持的性质”（如对象间的“严格相等”或“严格小性”）称为*非等价不变（evil）*性质；真正具有结构意义的范畴性质皆具等价不变性（例如将小性替换为**本质小**（essentially small）——即等价于某个小范畴）。

## 3.4 代码与类型镜像：Functor、Profunctor 与参数多态自然性

——

#### 代码与类型镜像：Functor、Bifunctor、Profunctor 与“免费定理”

在 Haskell 中，自函子由高阶类型类 `class Functor f where fmap :: (a -> b) -> f a -> f b` 表达。在纯函数式环境中，我们可以用**等式推演**（equational reasoning）直接证明函子律——例如对 `Maybe` 的 `Just x` 分支：
  
$$
\begin{aligned}
\texttt{fmap (g . f) (Just x)}
      &= \texttt{Just ((g . f) x)} \\
      &= \texttt{Just (g (f x))} \\
      &= \texttt{fmap g (fmap f (Just x))}.
\end{aligned}
$$

  （若函数含可变状态或副作用，如 C++/JS 中的全局自增 `counter()`，等式推演即告失效。）而除容器外，读函子 `Reader r a = r -> a`（其 `fmap = (.)`）、常值函子 `Const c a`、双函子 `Bifunctor`（`(,)` 与 `Either`）、逆变函子 `Contravariant`（`Op r a = a -> r`，`contramap = flip (.)`）以及副函子 `Profunctor`（函数箭头 `(->)` 精确实现双边态射集函子 $\mathcal{C}(-, -)$ 的 `dimap ab cd bc = cd . bc . ab`）展现了函子家族的完整图谱。

  在支持**参数多态**（parametric polymorphism）的语言（如 Haskell）中，任何形如 `alpha :: forall a. f a -> g a` 的多态函数（用同一套不检查具体类型 `a` 的统一公式编写），由参数性理论中的**免费定理**（Theorems for Free），**必然自动满足自然变换的自然性方程 `fmap f . alpha = alpha . fmap f`**。如下例中的 `safeHead :: [a] -> Maybe a`：无论先对列表每个元素施行 `f` 再取表头，还是先取表头再对 `Maybe` 中的值施行 `f`，结果恒等。

```haskell
-- Functor, Bifunctor, Contravariant, Profunctor 与自然变换
newtype Reader r a = Reader { runReader :: r -> a }
newtype Op     r a = Op     { runOp     :: a -> r }
newtype Const  c a = Const  { getConst  :: c }

instance Functor (Reader r) where
  fmap f (Reader g) = Reader (f . g)      -- 协变: 后复合 f

class Contravariant f where
  contramap :: (b -> a) -> f a -> f b

instance Contravariant (Op r) where
  contramap f (Op g) = Op (g . f)         -- 逆变: 前复合 f (即 flip (.))

class Profunctor p where
  dimap :: (a -> b) -> (c -> d) -> p b c -> p a d

instance Profunctor (->) where
  dimap ab cd bc = cd . bc . ab           -- 精确对应双边 Hom-函子 C(-, -)

-- 自然变换 safeHead : [] ==> Maybe（参数多态自动保证 fmap f . safeHead = safeHead . fmap f）
safeHead :: [a] -> Maybe a
safeHead []    = Nothing
safeHead (x:_) = Just x

-- 预告第 4 章米田引理: Reader () a -> Maybe a 恰好只有两种可能实现（对应 Maybe () 的两个值）
dumb    :: Reader () a -> Maybe a
dumb    _          = Nothing
obvious :: Reader () a -> Maybe a
obvious (Reader g) = Just (g ())
```

  在 TypeScript 中，尽管没有原生高阶类型类，我们仍能清晰表达 `Maybe`、`Reader`、逆变谓词 `Op`、`Profunctor` 的 `dimap` 与自然变换 `safeHead`：

```typescript
// TypeScript 镜像: Maybe/Reader 函子、逆变 Op、Profunctor dimap 与自然变换 safeHead
export type Maybe<A> = { readonly tag: "nothing" } | { readonly tag: "just"; readonly value: A };
export const nothing: Maybe<never> = { tag: "nothing" };
export const just = <A>(value: A): Maybe<A> => ({ tag: "just", value });

export const mapMaybe = <A, B>(f: (a: A) => B) => (m: Maybe<A>): Maybe<B> =>
  m.tag === "nothing" ? nothing : just(f(m.value));

export const mapArray = <A, B>(f: (a: A) => B) => (xs: readonly A[]): B[] => xs.map(f);

// Reader 协变 (后复合)、Op 逆变 (前复合) 与函数箭头的 Profunctor dimap
export const mapReader = <R, A, B>(f: (a: A) => B) => (g: (r: R) => A) => (r: R): B => f(g(r));
export const contramapOp = <R, A, B>(f: (b: B) => A) => (g: (a: A) => R) => (b: B): R => g(f(b));
export const dimapFn = <A, B, C, D>(ab: (a: A) => B, cd: (c: C) => D) =>
  (bc: (b: B) => C) => (a: A): D => cd(bc(ab(a)));

// 自然变换 safeHead : Array ==> Maybe; 自然性: mapMaybe(f)(safeHead(xs)) === safeHead(mapArray(f)(xs))
export const safeHead = <A>(xs: readonly A[]): Maybe<A> =>
  xs.length === 0 ? nothing : just(xs[0]);
```

——

> [!NOTE] 多维视角贯通：函子、自然变换与等价
> - **相同性阶梯与对偶等价**：相等、同构、自然同构与范畴等价构成层层递进的“相同性阶梯”；行列式 $\det : M_n \Rightarrow U$ 诠释了“统一配方”的自然性，而各类对偶等价与 2-范畴结构则勾勒出代数与几何的内在联系。
> - **拓扑与代数实战视角**：基本群 $\pi_1$ 的函子性直接证出 Brouwer 不动点定理，有限生成阿贝尔群的挠分解揭示了“逐对象同构 $\nRightarrow$ 自然同构”，而“全忠实 + 本质满 $\iff$ 等价”的刻画直接给出了 $\mathbf{Mat}_k \simeq \mathbf{FdVect}_k$。
> - **二维图解与坐标不变视角**：自然性可直观理解为“重新贴标签或坐标变换下的不变性”；“图即函子”赋予交换图以严格地位，须饰运算、横向复合与互换律则构建出二维态射演算的骨架。
> - **函数式类型与多态视角**：协变/逆变/双函子/副函子精确对应编程中的类型类家族，纯函数支持以等式推演验证函子律，而自然变换则直接化身为参数多态与“免费定理”——借助 `Reader () a -> Maybe a` 亦可自然引出第 4 章的米田引理。

## 本章习题

1. **3.1** **[基础]**
    对每个群 $G$，记其中心为 $Z(G) = \{h \in G \mid hg = gh,\; \forall g \in G\}$。
    (a) 证明无法将 $G \mapsto Z(G)$ 扩充为一个函子 $Z : \mathbf{Grp} \to \mathbf{Grp}$，使得每个群同态都诱导中心之间的同态（提示：考察嵌入 $\mathbb{Z}/2\mathbb{Z} \hookrightarrow S_3$ 及其与投射 $S_3 \twoheadrightarrow \mathbb{Z}/2\mathbb{Z}$ 的复合）。
    (b) 证明若将定义域限制为群与群同构构成的群胚 $\mathbf{Grp}^{\mathrm{iso}}$，则 $Z : \mathbf{Grp}^{\mathrm{iso}} \to \mathbf{Grp}$ 确实是函子。
2. **3.2** **[基础]**
    (a) 设 $f, g : BG \rightrightarrows BH$ 是两个群同态（视作单对象范畴间的函子）。证明：从 $f$ 到 $g$ 的自然变换 $\alpha : f \Rightarrow g$ 恰为群 $H$ 中满足 $g(x) = h \cdot f(x) \cdot h^{-1}$（对一切 $x \in G$）的元素 $h \in H$（即同态之间的**共轭**）。
    (b) 设 $f, g : (P, \le) \rightrightarrows (Q, \le)$ 为偏序集间的单调映射，验证自然变换 $f \Rightarrow g$ 至多有一条，且存在当且仅当对所有 $p \in P$ 有 $f(p) \le g(p)$。
3. **3.3** **[进阶]**
    (a) 证明：任何全忠实函子 $F : \mathcal{C} \to \mathcal{D}$ 既**反映**（reflect）同构（若 $Ff$ 是同构，则 $f$ 是同构），又在对象层面**创造**（create）同构（若 $FX \cong FY$，则 $X \cong Y$）。
    (b) 分别构造反例说明：仅忠实而不满的函子（例如遗忘函子 $U : \mathbf{Top} \to \mathbf{Set}$）和仅满而不忠实的函子，均未必反映同构。
4. **3.4** **[进阶]**
    (a) 证明函子范畴满足对偶同构：$[\mathcal{A}^{\mathrm{op}}, \mathcal{B}^{\mathrm{op}}] \cong [\mathcal{A}, \mathcal{B}]^{\mathrm{op}}$。
    (b) 记 $(-)_+ : \mathbf{Set} \to \mathbf{Set}$ 为给每个集合 $X$ 附加一个新不交元素 $*$ 的自函子。刻画全部自然变换 $\mathrm{id}_{\mathbf{Set}} \Rightarrow (-)_+$（共有几条？），并证明反方向 $(-)_+ \Rightarrow \mathrm{id}_{\mathbf{Set}}$ **不存在任何自然变换**（提示：考察空集分量 $\emptyset_+ \to \emptyset$）。
5. **3.5** **[挑战]**
    (a) 证明：给出一个双函子 $F : \mathcal{A} \times \mathcal{B} \to \mathcal{C}$，完全等价于给出两族单变元函子 $(F^A : \mathcal{B} \to \mathcal{C})_{A\in\mathcal{A}}$ 与 $(F_B : \mathcal{A} \to \mathcal{C})_{B\in\mathcal{B}}$，满足 $F^A(B) = F_B(A)$ 以及对任意 $f : A \to A'$、$g : B \to B'$ 均有交换关系 $F^{A'}(g) \circ F_B(f) = F_{B'}(f) \circ F^A(g)$。
    (b) 设 $\mathbf{2} = (0 \to 1)$ 为箭头范畴。证明：从 $F$ 到 $G$（$F, G : \mathcal{C} \rightrightarrows \mathcal{D}$）的自然变换 $\alpha : F \Rightarrow G$ 一一对应于满足 $H(-, 0) = F$ 与 $H(-, 1) = G$ 的函子 $H : \mathcal{C} \times \mathbf{2} \to \mathcal{D}$（这揭示了自然变换恰是“范畴同伦”）。
6. **3.6** **[编程]**
    (a) 检验在 `Maybe` 上定义 `fmap _ _ = Nothing` 违背了哪一条函子律。
    (b) 运用等式推演证明读函子 `Reader r` 的两条函子律，并运用结构归纳法证明递归列表 `List` 的两条函子律。
    (c) 为非递归列表前驱类型 `data PreList a b = Nil | Cons a b` 实现 `Bifunctor` 实例（Haskell 或 TypeScript 均可），并编写测试验证 `safeHead` 对任意函数 $f$ 满足自然性方程。
