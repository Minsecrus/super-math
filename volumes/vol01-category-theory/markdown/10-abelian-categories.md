# 第 10 章 阿贝尔范畴与同调代数导引

> [!TIP] 为什么需要阿贝尔范畴？“构造与检验”的抽象框架
> 在前九章中，我们建立了一套适用于各类数学结构的通用语言——极限、伴随、单子与 Kan 扩张。而在代数拓扑、代数几何与交换代数的核心领域中，常常会遇到具有线性与相减结构的范畴：在阿贝尔群 $\mathbf{Ab}$、环 $R$ 上的左模 $\mathbf{Mod}_R$、向量空间 $\mathbf{Vect}_k$ 以及拓扑空间上的阿贝尔群层 $\mathbf{Sh}_{\mathbf{Ab}}(X)$ 中，态射可以**相加与相减**，并且每一个态射都有精确的**核**（kernel）与**余核**（cokernel）。
>
>   理解同调代数有一个清晰的“构造与检验”直观模型：给定两个代数结构之间的同态 $\varphi : X \to Y$，我们可以从双重角度看待它——其像 $\operatorname{im}(\varphi) \subseteq Y$ 代表“$\varphi$ 能够**构造**出的元素”，而其核 $\operatorname{ker}(\varphi) \subseteq X$ 则代表“能够通过 $\varphi(x)=0$ 这一**检验**的元素”。例如在序列
>
> $$
> \mathbb{Z} \xrightarrow{\;\psi(n)=2n\;} \mathbb{Z} \xrightarrow{\;\phi(n)=[n]_2\;} \mathbb{Z}/2\mathbb{Z}
> $$
>
>   中，$\psi$ 构造出所有偶数，$\phi$ 检验一个整数是否被 $2$ 整除，此时恰好满足 $\operatorname{im}(\psi) = \operatorname{ker}(\phi)$（即所谓**正合**）。而若将 $\psi$ 换为 $n \mapsto 6n$、将 $\phi$ 换为模 $3$ 映射 $\mathbb{Z} \to \mathbb{Z}/3\mathbb{Z}$，则所有 $6$ 的倍数确实能通过“被 $3$ 整除”的检验（$\phi \circ \psi = 0$，即 $\operatorname{im}(\psi) \subseteq \operatorname{ker}(\phi)$），但构造尚不完备，漏掉了奇数倍的 $3$；商群 $\operatorname{ker}(\phi)/\operatorname{im}(\psi) \cong \mathbb{Z}/2\mathbb{Z}$ 便精确度量了构造偏离检验的“缺口”——这正是**同调群**（homology）的本质。
>
>   为了将模范畴、链复形范畴与层范畴中的同调代数统一在同一公理体系下，需要提炼出足以支撑正合列演算与同调长正合列构造的最小范畴公理。从操作上看，阿贝尔范畴正是公理恰好足以保证蛇引理（Snake Lemma）等基本图追踪定理成立的加性范畴。

## 10.1 预加性范畴、加性范畴与双积

要让态射可以“相减”并谈论“零态射”，第一步是将态射集从普通集合升级为阿贝尔群。用第 13 章将系统介绍的语言来说，这就是在 $(\mathbf{Ab}, \otimes_\mathbb{Z}, \mathbb{Z})$ 上做**丰富化**（enrichment）。

> [!NOTE] 定义 10.1（预加性范畴与加性函子）
> 称一个局部小范畴 $\mathcal{A}$ 为**预加性范畴**（preadditive category，又称 $\mathbf{Ab}$-丰富范畴），如果对任意一对对象 $x, y \in \operatorname{Ob}(\mathcal{A})$，态射集 $\operatorname{Hom}_{\mathcal{A}}(x, y)$ 都赋予了一个阿贝尔群结构（加法记为 $+$，单位元记为零态射 $0_{x,y}$），并且态射的复合映射
>
> $$
> \circ : \operatorname{Hom}_{\mathcal{A}}(y, z) \times \operatorname{Hom}_{\mathcal{A}}(x, y) \longrightarrow \operatorname{Hom}_{\mathcal{A}}(x, z)
> $$
>
>   是**双线性**（bilinear）的，即对任意可复合态射均满足左右分配律：
>
> $$
> (g_1 + g_2) \circ f = g_1 \circ f + g_2 \circ f, \qquad
>     g \circ (f_1 + f_2) = g \circ f_1 + g \circ f_2.
> $$
>
>   设 $\mathcal{A}, \mathcal{B}$ 为预加性范畴。称函子 $F : \mathcal{A} \to \mathcal{B}$ 为**加性函子**（additive functor），如果对所有对象 $x, y \in \operatorname{Ob}(\mathcal{A})$，诱导映射 $F : \operatorname{Hom}_{\mathcal{A}}(x, y) \to \operatorname{Hom}_{\mathcal{B}}(F(x), F(y))$ 都是阿贝尔群同态，即 $F(f + g) = F(f) + F(g)$。

由双线性性立刻推知，零态射在复合下具有吸收律：$0 \circ f = 0$ 且 $g \circ 0 = 0$。此外，在预加性范畴中，始对象与终对象自动合二为一。

> [!IMPORTANT] 引理 10.2（零对象的等价刻画）
> 设 $\mathcal{A}$ 是预加性范畴，$x \in \operatorname{Ob}(\mathcal{A})$。以下三个条件等价：
>
> 1. $x$ 是 $\mathcal{A}$ 的始对象；
> 2. $x$ 是 $\mathcal{A}$ 的终对象；
> 3. 在阿贝尔群 $\operatorname{Hom}_{\mathcal{A}}(x, x)$ 中有 $\mathrm{id}_x = 0$。
>
>   满足上述等价条件的对象称为**零对象**（zero object），记作 $0$。此时，态射 $\alpha : y \to z$ 等于零态射 $0_{y,z}$，当且仅当 $\alpha$ 通过 $0$ 分解（即 $\alpha = (0 \to z) \circ (y \to 0)$）。

**证明.** 若 (1) 或 (2) 成立，则 $\operatorname{Hom}_{\mathcal{A}}(x, x)$ 是只含唯一元素的平凡阿贝尔群，因此其中的恒等态射 $\mathrm{id}_x$ 必与零元 $0$ 重合，故 (3) 成立。

  反之，假设 $\mathrm{id}_x = 0 \in \operatorname{Hom}_{\mathcal{A}}(x, x)$。任取对象 $y \in \operatorname{Ob}(\mathcal{A})$ 及任意态射 $f \in \operatorname{Hom}_{\mathcal{A}}(x, y)$，利用复合的双线性性可得
  
$$
f = f \circ \mathrm{id}_x = f \circ 0 = 0,
$$

  这说明 $\operatorname{Hom}_{\mathcal{A}}(x, y) = \{0\}$ 为单点集，故 $x$ 是始对象。同理对任意 $g \in \operatorname{Hom}_{\mathcal{A}}(y, x)$ 有 $g = \mathrm{id}_x \circ g = 0 \circ g = 0$，故 $x$ 也是终对象。最后，若 $\alpha$ 通过 $0$ 分解，则 $\alpha = u \circ v$ 且 $v \in \operatorname{Hom}_{\mathcal{A}}(y, 0) = \{0\}$，故 $\alpha = u \circ 0 = 0$；反之，零态射总等于唯一分解 $y \to 0 \to z$。 $\blacksquare$

线性代数告诉我们：有限个向量空间的直积与直和是同构的。在预加性范畴中，这一现象并非偶然，而是双线性加法的必然逻辑推论。

> [!IMPORTANT] 命题 10.3（预加性范畴中有限积与余积的重合——双积）
> 设 $\mathcal{A}$ 为预加性范畴，$x, y \in \operatorname{Ob}(\mathcal{A})$。则积 $x \times y$ 存在当且仅当余积 $x \amalg y$ 存在，且此时它们典范同构：$x \times y \cong x \amalg y$。这一共同对象称为 $x$ 与 $y$ 的**双积**（biproduct）或**直和**（direct sum），记为 $x \oplus y$。
>
>   更进一步，对象 $z$ 连同四个态射 $i : x \to z$、$j : y \to z$、$p : z \to x$、$q : z \to y$ 构成 $x \oplus y$，当且仅当满足下列五条**双积等式**：
>
> $$
> p \circ i = \mathrm{id}_x, \quad q \circ j = \mathrm{id}_y, \quad p \circ j = 0, \quad q \circ i = 0, \quad i \circ p + j \circ q = \mathrm{id}_z.
> $$

**证明.** 假设积 $(z = x \times y, p : z \to x, q : z \to y)$ 存在。利用积的泛性质，分别由态射对 $(\mathrm{id}_x, 0)$ 和 $(0, \mathrm{id}_y)$ 诱导唯一态射 $i : x \to z$ 与 $j : y \to z$，使其满足如下交换关系（对角复合均为零）：
  
```mermaid
flowchart LR
    n0_0["x"]
    n0_2["x"]
    n1_1["z"]
    n2_0["y"]
    n2_2["y"]
    n0_0 -->|"id_x"| n0_2
    n0_0 -->|"i"| n1_1
    n1_1 -->|"p"| n0_2
    n1_1 -->|"q"| n2_2
    n2_0 -->|"id_y"| n2_2
    n2_0 -->|"j"| n1_1
```

  即 $p \circ i = \mathrm{id}_x$，$q \circ i = 0$，$p \circ j = 0$，$q \circ j = \mathrm{id}_y$。考察态射 $e = i \circ p + j \circ q : z \to z$，由分配律计算其与投影的复合：
  
$$
p \circ (i \circ p + j \circ q) = (p \circ i) \circ p + (p \circ j) \circ q = \mathrm{id}_x \circ p + 0 = p = p \circ \mathrm{id}_z,
$$

  同理 $q \circ (i \circ p + j \circ q) = q = q \circ \mathrm{id}_z$。由积的泛性质中的唯一性立得 $i \circ p + j \circ q = \mathrm{id}_z$。

  现在验证 $(z, i, j)$ 满足余积的泛性质：给定任意对象 $w$ 及态射 $a : x \to w$、$b : y \to w$，构造 $h = a \circ p + b \circ q : z \to w$。立刻验证 $h \circ i = a \circ p \circ i + b \circ q \circ i = a$ 及 $h \circ j = b$。反之，若任意 $h' : z \to w$ 满足 $h' \circ i = a$ 与 $h' \circ j = b$，则
  
$$
h' = h' \circ \mathrm{id}_z = h' \circ (i \circ p + j \circ q) = (h' \circ i) \circ p + (h' \circ j) \circ q = a \circ p + b \circ q = h,
$$

  故存在性、唯一性俱全，$z$ 同时是余积 $x \amalg y$。反之，给定满足五条等式的 $(z, i, j, p, q)$，上述同一计算即证明它既是积又是余积；而由余积出发构造积的证明完全对偶。 $\blacksquare$

> [!NOTE] 定义 10.4（加性范畴）
> 称一个预加性范畴 $\mathcal{A}$ 为**加性范畴**（additive category），如果它存在所有有限积（等价地，存在零对象 $0$ 与任意二元直和 $x \oplus y$）。

由于双积完全由有限条纯等式刻画，任何加性函子都自动保持直和与零对象。反过来亦成立：在加性范畴之间，“保持双积”就足以迫使函子保持态射加法。

> [!IMPORTANT] 命题 10.5（加性函子的纯范畴刻画）
> 设 $F : \mathcal{A} \to \mathcal{B}$ 是加性范畴之间的函子。以下条件等价：
>
> 1. $F$ 是加性函子（对所有 $f, g$ 有 $F(f + g) = F(f) + F(g)$）；
> 2. 对所有 $A, B \in \operatorname{Ob}(\mathcal{A})$，典范态射 $F(A) \oplus F(B) \to F(A \oplus B)$ 是同构；
> 3. 对所有 $A, B \in \operatorname{Ob}(\mathcal{A})$，典范态射 $F(A \oplus B) \to F(A) \oplus F(B)$ 是同构。

**证明.** $(1) \Rightarrow (2), (3) $：加性函子保持五条双积等式，故将双积映为双积。

  若 $(2)$ 成立，取 $A = B = 0$，由 $F(0) \oplus F(0) \cong F(0 \oplus 0) \cong F(0)$ 及米田引理可知对任意 $C$，对角映射 $\operatorname{Hom}_{\mathcal{B}}(F(0), C) \to \operatorname{Hom}_{\mathcal{B}}(F(0), C)^{\oplus 2}$ 为双射，从而 $\operatorname{Hom}_{\mathcal{B}}(F(0), C) = \{0\}$，即 $F(0) \cong 0$，且 $F$ 将零态射映为零态射。从而 $(2) \Leftrightarrow (3) $。

  当 $(2), (3) $ 成立时，任取 $f, g : A \to B$。注意在任意加性范畴中，和态射 $f + g$ 可以纯由对角态射 $\Delta_A = (\mathrm{id}_A, \mathrm{id}_A)^T : A \to A \oplus A$、余对角态射 $\nabla_B = (\mathrm{id}_B, \mathrm{id}_B) : B \oplus B \to B$ 与分块对角态射 $f \oplus g$ 复合表示：
  
$$
f + g = \nabla_B \circ (f \oplus g) \circ \Delta_A : A \longrightarrow A \oplus A \longrightarrow B \oplus B \longrightarrow B.
$$

  对其作用函子 $F$ 并利用同构 $F(A \oplus A) \cong F(A) \oplus F(A)$ 与 $F(B \oplus B) \cong F(B) \oplus F(B)$，可得交换图
  
```mermaid
flowchart LR
    n0_0["F(A)"]
    n0_1["F(A ⊕ A)"]
    n0_2["F(B ⊕ B)"]
    n0_3["F(B)"]
    n1_1["F(A) ⊕ F(A)"]
    n1_2["F(B) ⊕ F(B)"]
    n0_0 -->|"F(Δ_A)"| n0_1
    n0_0 -->|"Δ_F(A)"| n1_1
    n0_1 -->|"F(f ⊕ g)"| n0_2
    n0_2 -->|"F(\nabla_B)"| n0_3
    n0_2 -->|"≅"| n1_2
    n1_1 -->|"≅"| n0_1
    n1_1 -->|"F(f) ⊕ F(g)"| n1_2
    n1_2 -->|"\nabla_F(B)"| n0_3
```

  其中央方框逐分量验证即交换，左右三角亦由泛性质交换。沿底路复合恰为 $F(f) + F(g)$，故 $F(f + g) = F(f) + F(g)$。 $\blacksquare$

这一证明揭示了一个深刻事实：**在加性范畴中，态射集的阿贝尔群加法并非外加的“额外数据”，而是由有限双积唯一决定的内在性质**。更具体地，给定任意直和分解 $x_1 \oplus \dots \oplus x_n \to y_1 \oplus \dots \oplus y_m$，其中的态射完全对应于 $m \times n$ 矩阵 $(f_{rs})$，态射复合恰好就是矩阵乘法。

#### 例 10.6（加性范畴与非加性范畴的对比）

  
- $\mathbf{Ab}$（阿贝尔群）、$\mathbf{Mod}_R$（环 $R$ 上的左模）、$\mathbf{Vect}_k$（域 $k$ 上的向量空间）与 $\mathbf{Mat}_k$（自然数与 $k$-矩阵范畴）都是加性范畴；任意带单位元环 $R$ 视为单对象预加性范畴（态射集为 $R$，复合为乘法），但一般不具备非平凡直和，故未必是加性范畴。
- $\mathbf{Grp}$（所有群）虽有零对象 $\{e\}$，但二元积 $G \times H$ 与二元余积（自由积 $G * H$）并不同构，且两个群同态之和未必是群同态，因此 $\mathbf{Grp}$ **不是**加性范畴。
- 有限生成自由 $R$-模范畴 $\mathbf{Free}_R^{\mathrm{fg}}$ 是加性范畴，但当 $R$ 不是域时一般不是阿贝尔范畴：例如取 $R = \mathbb{Z}/4\mathbb{Z}$，映射 $\mathbb{Z}/4\mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z}/4\mathbb{Z}$ 在其中既无核亦无余核（若核为 $R^r$，施加 $\operatorname{Hom}_R(R, -)$ 即得 $R^r \cong \mathbb{Z}/2\mathbb{Z}$，与 $4^r \neq 2$ 矛盾；由自对偶性 $\operatorname{Hom}_R(-, R)$ 亦无余核）；而在主理想整环 $\mathbb{Z}$ 上，$\mathbf{Free}_\mathbb{Z}^{\mathrm{fg}}$ 实际上拥有全部核与全部余核（$\mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z}$ 在其中的余核为 $0$ 而非 $\mathbb{Z}/2\mathbb{Z}$，一般映射的余核是其 $\mathbf{Ab}$-余核商去挠子群后的自由部分），但它违背下节的公理 (A3)。

## 10.2 核、余核与阿贝尔范畴公理

加性范畴提供了线性结构，但尚不能保证每个态射都有核、余核与像，更不能保证“第一同构定理”（$X/\operatorname{ker}(f) \cong \operatorname{im}(f)$）成立。这正是阿贝尔范畴登场的时刻。

> [!NOTE] 定义 10.7（核、余核、像与余像）
> 设 $\mathcal{A}$ 为预加性范畴，$f : x \to y$ 为其中态射。
>
> 1. $f$ 的**核**（kernel）是一个态射 $i : \operatorname{ker}(f) \to x$，满足 $f \circ i = 0$，且对任意满足 $f \circ i' = 0$ 的态射 $i' : z \to x$，存在唯一态射 $g : z \to \operatorname{ker}(f)$ 使得 $i' = i \circ g$。等价地，$\operatorname{ker}(f)$ 就是平行对 $(f, 0)$ 的等化子（equalizer）。
> 2. $f$ 的**余核**（cokernel）是一个态射 $p : y \to \operatorname{coker}(f)$，满足 $p \circ f = 0$，且对任意满足 $p' \circ f = 0$ 的态射 $p' : y \to w$，存在唯一态射 $g : \operatorname{coker}(f) \to w$ 使得 $p' = g \circ p$。等价地，$\operatorname{coker}(f)$ 是 $(f, 0)$ 的余等化子。
> 3. 若核存在，定义 $f$ 的**余像**（coimage）为核态射的余核：$\operatorname{coim}(f) = \operatorname{coker}(\operatorname{ker}(f) \to x)$。
> 4. 若余核存在，定义 $f$ 的**像**（image）为余核态射的核：$\operatorname{im}(f) = \operatorname{ker}(y \to \operatorname{coker}(f))$。

注意上述定义在 $\mathbf{Mod}_R$ 中与经典代数完全一致：余核是自然投射 $\gamma : y \to y/f(x)$，而 $\gamma$ 的核恰好是子模嵌入 $f(x) \hookrightarrow y$；同时 $\operatorname{coim}(f) = x/\operatorname{ker}(f)$。在任何具备核、余核、像与余像的预加性范畴中，核必为单态射，余核必为满态射，而且由于复合 $\operatorname{ker}(f) \to x \xrightarrow{f} y$ 为零，泛性质诱导出唯一态射 $\operatorname{coim}(f) \to y$；又因 $\operatorname{coim}(f) \to y \to \operatorname{coker}(f)$ 在满态射 $x \to \operatorname{coim}(f)$ 后复合为零，故该态射本身为零，从而唯一分解通过 $\operatorname{im}(f) \to y$。于是我们得到如下**典范分解**：

```mermaid
flowchart LR
    n0_0["ker(f)"]
    n0_1["x"]
    n0_3["y"]
    n0_4["coker(f)"]
    n1_2["coim(f)"]
    n1_3["im(f)"]
    n0_0 --> n0_1
    n0_1 -->|"f"| n0_3
    n0_1 --> n1_2
    n0_3 --> n0_4
    n1_2 -.->|"\barf"| n1_3
    n1_3 --> n0_4
```

> [!NOTE] 定义 10.8（阿贝尔范畴）
> 称范畴 $\mathcal{A}$ 为**阿贝尔范畴**（abelian category），如果满足以下三条公理：
>
> 1. $\mathcal{A}$ 是加性范畴；
> 2. $\mathcal{A}$ 中每个态射都存在核与余核；
> 3. 对 $\mathcal{A}$ 中每个态射 $f : x \to y$，典范态射 $\bar{f} : \operatorname{coim}(f) \to \operatorname{im}(f)$ 都是同构。

> **注 10.9（阿贝尔范畴的等价纯范畴公理与自对偶性）**：
  阿贝尔范畴还存在一个不预先假设 $\operatorname{Hom}$ 群结构的等价纯范畴公理体系：具有零对象、二元积与余积、所有核与余核，且**每个单态射都是某个态射的核，每个满态射都是某个态射的余核**。进一步地，这一公理体系还可继续精简：只需存在有限积（或余积），且每个态射都存在由一个余核后接一个核组成的正规分解。此外，由于上述公理体系在反转所有箭头后保持不变，直接得到**对偶原理**：$\mathcal{A}$ 是阿贝尔范畴当且仅当其反范畴 $\mathcal{A}^{\mathrm{op}}$ 是阿贝尔范畴。

> [!WARNING] 加性 + 核与余核存在 $\not\Rightarrow$ 阿贝尔范畴
> 初学者常误以为“只要一个加性范畴里所有态射都有核和余核，它就是阿贝尔范畴”，忘记了关键公理 (A3)：$\operatorname{coim}(f) \xrightarrow{\cong} \operatorname{im}(f)$。
>
> 1. **滤过向量空间范畴**：设 $k$ 为域，取 $V = W = k$，赋以递降滤过 $F^i V = V\ (i<0),\ 0\ (i\ge 0)$ 及 $F^i W = W\ (i\le 0),\ 0\ (i>0)$。底层为恒等映射的滤过态射 $f : V \to W$ 满足 $\operatorname{ker}(f) = 0$ 且 $\operatorname{coker}(f) = 0$，于是 $\operatorname{coim}(f) = V$、$\operatorname{im}(f) = W$，但 $f$ 的逆不保持滤过，因而 $f$ **不是同构**。
> 2. **拓扑阿贝尔群范畴 $\mathbf{TopAb}$**：考虑连续双射 $\mathrm{id} : \mathbb{R}_{\mathrm{disc}} \to \mathbb{R}_{\mathrm{std}}$（从离散实数群到通常拓扑实数群）。它的核与余核都是 $0$，既是单态射又是满态射，但不是同胚（同构），故 $\mathbf{TopAb}$ 不是阿贝尔范畴。
> 3. **非凝聚环上的有限表示模**：取域 $K$ 上添加无穷多变元并令 $X_i X_j = 0$ 所得的环 $R$，则在有限表示 $R$-模范畴中，乘 $X_1$ 映射的核不是有限生成的，从而在范畴内根本不存在核，违背 (A2)。

一旦进入阿贝尔范畴，单态射、满态射、同构以及所有有限极限与余极限都获得了简洁的代数刻画。

> [!IMPORTANT] 命题 10.10（阿贝尔范畴的平衡性与有限（余）完备性）
> 设 $\mathcal{A}$ 为阿贝尔范畴，$f : x \to y$ 为其中态射。则：
>
> 1. $f$ 是单态射 $\iff \operatorname{ker}(f) = 0$；$f$ 是满态射 $\iff \operatorname{coker}(f) = 0$；
> 2. **平衡性**（balancedness）：$f$ 是同构 $\iff f$ 既是单态射又是满态射；
> 3. $\mathcal{A}$ 存在所有有限极限与有限余极限。具体地，平行对 $a, b : x \rightrightarrows y$ 的等化子为 $\operatorname{ker}(a - b)$，余等化子为 $\operatorname{coker}(a - b)$；拉回与推出由精确公式给出：
>
> $$
> x \times_y z \cong \operatorname{ker}\bigl((a, -b) : x \oplus z \to y\bigr), \qquad
>       x \amalg_y z \cong \operatorname{coker}\bigl((a, -b)^T : y \to x \oplus z\bigr).
> $$

**证明.** (1) 由核的泛性质，$\operatorname{ker}(f)$ 表出函子 $z \mapsto \operatorname{ker}\bigl(\operatorname{Hom}_{\mathcal{A}}(z, x) \to \operatorname{Hom}_{\mathcal{A}}(z, y)\bigr)$。因此 $\operatorname{ker}(f) = 0$ 当且仅当对一切 $z$，群同态 $f_* : \operatorname{Hom}_{\mathcal{A}}(z, x) \to \operatorname{Hom}_{\mathcal{A}}(z, y)$ 为单射，这正是 $f$ 为单态射的定义。第二句由对偶性即得。

  (2) 同构显然既是单态射又是满态射。反之，若 $f$ 同时为单、满态射，则由 (1) 得 $\operatorname{ker}(f) = 0$ 且 $\operatorname{coker}(f) = 0$。于是 $x \to \operatorname{coim}(f) = \operatorname{coker}(0 \to x)$ 是同构，且 $\operatorname{im}(f) = \operatorname{ker}(y \to 0) \to y$ 是同构；再结合公理 (A3) 即 $\bar{f} : \operatorname{coim}(f) \xrightarrow{\cong} \operatorname{im}(f)$，知复合 $f : x \xrightarrow{\cong} \operatorname{coim}(f) \xrightarrow{\cong} \operatorname{im}(f) \xrightarrow{\cong} y$ 为同构。

  (3) 由第 5 章极限构造定理，具有有限积与等化子的范畴具有一切有限极限。$\mathcal{A}$ 已具有限积，而对任意态射 $h : w \to x$，条件 $a \circ h = b \circ h$ 等价于 $(a - b) \circ h = 0$，故 $\operatorname{ker}(a - b)$ 正是 $(a, b)$ 的等化子。同理，在拉回定义中要求 $u : w \to x$、$v : w \to z$ 满足 $a \circ u = b \circ v$，等价于 $(u, v)^T : w \to x \oplus z$ 满足 $(a, -b) \circ (u, v)^T = a \circ u - b \circ v = 0$，恰即 $\operatorname{ker}(a, -b)$。有限余极限与推出由对偶性立得。 $\blacksquare$

## 10.3 正合列、五引理与蛇引理

借助像与核，我们可以在任意阿贝尔范畴里定义“构造恰好等于检验”的正合性。

> [!NOTE] 定义 10.11（正合列与短正合列）
> 设 $\mathcal{A}$ 为阿贝尔范畴。称可复合态射列 $x \xrightarrow{f} y \xrightarrow{g} z$ 为**复形**，如果 $g \circ f = 0$（等价地，子对象 $\operatorname{im}(f) \subseteq \operatorname{ker}(g)$）。称该列**在 $y$ 处正合**（exact at $y$），如果作为 $y$ 的子对象有 $\operatorname{im}(f) = \operatorname{ker}(g)$。若一列态射在每个中间对象处皆正合，则称其为**正合列**（exact sequence）。特别地，形如
>
> $$
> 0 \longrightarrow A \xrightarrow{\;i\;} B \xrightarrow{\;q\;} C \longrightarrow 0
> $$
>
>   的正合列称为**短正合列**（short exact sequence），它等价于：$i$ 为单态射，$q$ 为满态射，且 $\operatorname{im}(i) = \operatorname{ker}(q)$（从而 $i = \operatorname{ker}(q)$ 且 $q = \operatorname{coker}(i)$，亦即 $C \cong B/A$）。

#### 例 10.12（分裂与非分裂短正合列）

  称短正合列 $0 \to A \xrightarrow{i} B \xrightarrow{q} C \to 0$ 是**分裂**（split）的，如果它同构于典范直和短正合列 $0 \to A \to A \oplus C \to C \to 0$。由**分裂引理**（Splitting Lemma）可知，这等价于存在截面 $s : C \to B$ 使 $q \circ s = \mathrm{id}_C$，亦等价于存在收缩 $\pi : B \to A$ 使 $\pi \circ i = \mathrm{id}_A$（利用幂等态射 $s \circ q$ 的核即得唯一配对）。
  
- 在 $\mathbf{Ab}$ 中，$0 \to \mathbb{Z}/2\mathbb{Z} \xrightarrow{\cdot 3} \mathbb{Z}/6\mathbb{Z} \xrightarrow{\bmod 3} \mathbb{Z}/3\mathbb{Z} \to 0$ 是分裂的（因为 $\mathbb{Z}/6\mathbb{Z} \cong \mathbb{Z}/2\mathbb{Z} \oplus \mathbb{Z}/3\mathbb{Z}$）；
- 相反，$0 \to \mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$ 是**非分裂**的，因为 $\mathbb{Z}$ 中没有 $2$ 阶非零元，不存在满足 $q \circ s = \mathrm{id}_{\mathbb{Z}/2\mathbb{Z}}$ 的同态 $s : \mathbb{Z}/2\mathbb{Z} \to \mathbb{Z}$。同理 $0 \to \mathbb{Z}/2\mathbb{Z} \to \mathbb{Z}/4\mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$ 也不分裂。

在证明阿贝尔范畴最核心的“图追踪（diagram chasing）”定理之前，先记下两条辅助结论：一是**拉回保持满态射、推出保持单态射**：若交换方框

```mermaid
flowchart LR
    n0_0["w"]
    n0_1["y"]
    n1_0["x"]
    n1_1["z"]
    n0_0 -->|"f"| n0_1
    n0_0 -->|"g"| n1_0
    n0_1 -->|"h"| n1_1
    n1_0 -->|"k"| n1_1
```

是笛卡尔方框（拉回）且 $k$ 为满态射，则它同时是余笛卡尔方框（推出）且 $f$ 为满态射（证明只需观察精确刻画 $0 \to w \xrightarrow{(g,f)} x \oplus y \xrightarrow{(k,-h)} z \to 0$ 为短正合列）；二是**无元素的正合性判准**：$x \xrightarrow{f} y \xrightarrow{g} z$（已满足 $gf=0$）正合，当且仅当对任意满足 $g \circ h = 0$ 的广义元素 $h : w \to y$，都存在满态射 $k : v \twoheadrightarrow w$ 与态射 $l : v \to x$ 使得 $h \circ k = f \circ l$。这实质上是用“可局部提升的广义元素”替代集合论中的点。

下面讨论同调代数中的核心工具——**蛇引理**（Snake Lemma），我们将同时呈现其直观的元素追踪图像与适用于任意阿贝尔范畴的严格纯范畴证明。

> [!IMPORTANT] 定理 10.13（蛇引理（Snake Lemma））
> 设 $\mathcal{A}$ 为阿贝尔范畴，给定如下行正合的交换图：
>
> ```mermaid
flowchart LR
    n0_1["x"]
    n0_2["y"]
    n0_3["z"]
    n0_4["0"]
    n1_0["0"]
    n1_1["u"]
    n1_2["v"]
    n1_3["w"]
    n0_1 -->|"f"| n0_2
    n0_1 -->|"α"| n1_1
    n0_2 -->|"g"| n0_3
    n0_2 -->|"β"| n1_2
    n0_3 --> n0_4
    n0_3 -->|"γ"| n1_3
    n1_0 --> n1_1
    n1_1 -->|"k"| n1_2
    n1_2 -->|"l"| n1_3
```
>
>   则存在典范的**连接态射**（connecting morphism） $\delta : \operatorname{ker}(\gamma) \to \operatorname{coker}(\alpha)$，使得诱导六项序列
>
> $$
> \operatorname{ker}(\alpha) \xrightarrow{\;f'\;} \operatorname{ker}(\beta) \xrightarrow{\;g'\;} \operatorname{ker}(\gamma)
>     \xrightarrow{\;\delta\;} \operatorname{coker}(\alpha) \xrightarrow{\;k'\;} \operatorname{coker}(\beta) \xrightarrow{\;l'\;} \operatorname{coker}(\gamma)
> $$
>
>   是正合列（形如一条由右上蜿蜒至左下的“蛇”）。并且：若 $f$ 为单态射，则 $f'$ 亦为单态射；若 $l$ 为满态射，则 $l'$ 亦为满态射。此外，$\delta$ 关于行正合交换图的态射是自然的。

**证明.** 我们先点明在模范畴 $\mathbf{Mod}_R$ 中的经典元素追踪直觉：取 $c \in \operatorname{ker}(\gamma) \subseteq z$；因 $g$ 满，存在 $y_0 \in y$ 使 $g(y_0) = c$；再落入 $\beta(y_0) \in v$，由于 $l(\beta(y_0)) = \gamma(g(y_0)) = \gamma(c) = 0$，由下排正合存在唯一 $u_0 \in u$ 使 $k(u_0) = \beta(y_0)$；最终将 $u_0$ 投影到余核 $\operatorname{coker}(\alpha) = u/\operatorname{im}(\alpha)$ 中，记 $\delta(c) = [u_0]$。容易验证这与 $y_0$ 的选取无关（差值落在 $\operatorname{ker}(g)=\operatorname{im}(f)$，经 $\beta$ 映入 $k(\operatorname{im}(\alpha))$，在 $\operatorname{coker}(\alpha)$ 中消去），故形象写作 $\delta = \pi'' \circ k^{-1} \circ \beta \circ g^{-1}$。

  下面给出适用于**任意阿贝尔范畴**、不依赖元素的严格范畴证明：
  
1. **构造辅助拉回与推出**：令 $p = y \times_z \operatorname{ker}(\gamma)$（伴随投影 $\pi' : p \to y$ 与 $\pi : p \to \operatorname{ker}(\gamma)$），并令 $q = \operatorname{coker}(\alpha) \amalg_u v$（伴随余投影 $\iota : \operatorname{coker}(\alpha) \to q$ 与 $\iota' : v \to q$）。记 $i : \operatorname{ker}(\gamma) \hookrightarrow z$、$h : \operatorname{ker}(\beta) \hookrightarrow y$、$j : \operatorname{ker}(\pi) \hookrightarrow p$ 为核嵌入，$\pi'' : u \twoheadrightarrow \operatorname{coker}(\alpha)$ 为余核投影。因 $g$ 满且 $k$ 单，由拉回/推出保持满/单性知 $\pi$ 为满态射且 $\iota$ 为单态射，得到如下行正合的扩展交换图：
    
```mermaid
flowchart LR
    n0_0["0"]
    n0_1["ker(π)"]
    n0_2["p"]
    n0_3["ker(γ)"]
    n0_4["0"]
    n1_1["x"]
    n1_2["y"]
    n1_3["z"]
    n1_4["0"]
    n2_0["0"]
    n2_1["u"]
    n2_2["v"]
    n2_3["w"]
    n3_0["0"]
    n3_1["coker(α)"]
    n3_2["q"]
    n0_0 --> n0_1
    n0_1 -->|"j"| n0_2
    n0_2 -->|"π"| n0_3
    n0_2 -->|"π'"| n1_2
    n0_3 --> n0_4
    n0_3 -->|"i"| n1_3
    n1_1 -->|"f"| n1_2
    n1_1 -->|"α"| n2_1
    n1_2 -->|"g"| n1_3
    n1_2 -->|"β"| n2_2
    n1_3 --> n1_4
    n1_3 -->|"γ"| n2_3
    n2_0 --> n2_1
    n2_1 -->|"k"| n2_2
    n2_1 -->|"π''"| n3_1
    n2_2 -->|"l"| n2_3
    n2_2 -->|"ι'"| n3_2
    n3_0 --> n3_1
    n3_1 -->|"ι"| n3_2
```
2. **唯一构造连接态射 $\delta$**：由于 $l \circ \beta \circ \pi' = \gamma \circ g \circ \pi' = \gamma \circ i \circ \pi = 0$，且第三行正合（$k = \operatorname{ker}(l)$），存在唯一态射 $a : p \to u$ 使 $k \circ a = \beta \circ \pi'$。又因右上拉回方框诱导核同构 $\operatorname{ker}(\pi) \xrightarrow{\cong} \operatorname{ker}(g) = \operatorname{im}(f)$，故存在满态射 $b : x \twoheadrightarrow \operatorname{ker}(\pi)$ 使 $\pi' \circ j \circ b = f$。计算得
    
$$
k \circ a \circ j \circ b = \beta \circ \pi' \circ j \circ b = \beta \circ f = k \circ \alpha,
$$

    因 $k$ 单故 $a \circ j \circ b = \alpha$，从而 $\pi'' \circ a \circ j \circ b = \pi'' \circ \alpha = 0$。再由 $b$ 满推得 $\pi'' \circ a \circ j = 0$。因第一行正合（$\pi = \operatorname{coker}(j)$），存在唯一态射 $\delta : \operatorname{ker}(\gamma) \to \operatorname{coker}(\alpha)$ 使 $\delta \circ \pi = \pi'' \circ a$。此时立刻有 $\iota \circ \delta \circ \pi = \iota \circ \pi'' \circ a = \iota' \circ k \circ a = \iota' \circ \beta \circ \pi'$。
3. **验证在 $\operatorname{ker}(\gamma)$ 处正合**：由拉回泛性质存在 $c : \operatorname{ker}(\beta) \to p$ 使 $\pi' \circ c = h$ 且 $\pi \circ c = g'$，于是 $\iota \circ \delta \circ g' = \iota \circ \delta \circ \pi \circ c = \iota' \circ \beta \circ h = 0$；因 $\iota$ 单，故 $\delta \circ g' = 0$。

    反之，使用无元素正合性判准，任取广义元素 $d : r \to \operatorname{ker}(\gamma)$ 使 $\delta \circ d = 0$。由于 $\pi : p \twoheadrightarrow \operatorname{ker}(\gamma)$ 为满态射，可对余跨度 $p \xrightarrow{\pi} \operatorname{ker}(\gamma) \xleftarrow{d} r$ 取拉回得满态射 $m : s \twoheadrightarrow r$ 与 $n : s \to p$ 使 $\pi \circ n = d \circ m$。此时 $\pi'' \circ a \circ n = \delta \circ \pi \circ n = \delta \circ d \circ m = 0$；再对正合列 $x \xrightarrow{\alpha} u \xrightarrow{\pi''} \operatorname{coker}(\alpha)$ 使用判准，得满态射 $\varepsilon : t \twoheadrightarrow s$ 与 $\zeta : t \to x$ 使 $a \circ n \circ \varepsilon = \alpha \circ \zeta$。令 $\eta = \pi' \circ n \circ \varepsilon - f \circ \zeta : t \to y$，则
    
$$
\beta \circ \eta = \beta \circ \pi' \circ n \circ \varepsilon - \beta \circ f \circ \zeta = k \circ a \circ n \circ \varepsilon - k \circ \alpha \circ \zeta = 0,
$$

    故存在 $\vartheta : t \to \operatorname{ker}(\beta)$ 使 $\eta = h \circ \vartheta$。进一步验证
    
$$
i \circ g' \circ \vartheta = g \circ h \circ \vartheta = g \circ \pi' \circ n \circ \varepsilon - g \circ f \circ \zeta = i \circ \pi \circ n \circ \varepsilon = i \circ d \circ (m \circ \varepsilon),
$$

    由 $i$ 单得 $g' \circ \vartheta = d \circ (m \circ \varepsilon)$，而 $m \circ \varepsilon$ 为满态射，故在 $\operatorname{ker}(\gamma)$ 处正合。
4. **其余位置与对偶性**：在 $\operatorname{ker}(\beta)$ 处的正合性由同一广义元素技巧直接得到；在 $\operatorname{coker}(\alpha)$ 与 $\operatorname{coker}(\beta)$ 处的正合性则完全是对偶范畴 $\mathcal{A}^{\mathrm{op}}$ 中的对应结论。最后，若 $f$ 单，则 $f'$ 与单态射复合仍单；若 $l$ 满，则由对偶性 $l'$ 满。 $\blacksquare$

借助蛇引理，同调代数中另一类基本判定工具——**四引理与五引理**（Four Lemma & Five Lemma）可直接推出。

> [!IMPORTANT] 定理 10.14（四引理与五引理）
> 设 $\mathcal{A}$ 为阿贝尔范畴，给定如下两行均正合的交换图：
>
> ```mermaid
flowchart LR
    n0_0["v"]
    n0_1["w"]
    n0_2["x"]
    n0_3["y"]
    n0_4["z"]
    n1_0["v'"]
    n1_1["w'"]
    n1_2["x'"]
    n1_3["y'"]
    n1_4["z'"]
    n0_0 --> n0_1
    n0_0 -->|"α"| n1_0
    n0_1 --> n0_2
    n0_1 -->|"β"| n1_1
    n0_2 --> n0_3
    n0_2 -->|"γ"| n1_2
    n0_3 --> n0_4
    n0_3 -->|"δ"| n1_3
    n0_4 -->|"ε"| n1_4
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
    n1_3 --> n1_4
```
>
>
> 1. **四引理（左/右四列）**：若 $\alpha, \gamma$ 满且 $\delta$ 单，则 $\beta$ 满（对偶地，若 $\beta, \delta$ 单且 $\alpha$ 满，则 $\gamma$ 单）。
> 2. **五引理**（Five Lemma）：若 $\beta, \delta$ 为同构，$\alpha$ 为满态射且 $\epsilon$ 为单态射，则 $\gamma$ 必为同构。

**证明.** 只需证四引理的前半部分（针对前四列 $v \to w \to x \to y$ 与下排 $v' \to w' \to x' \to y'$，设 $\alpha : v \to v'$、$\gamma : x \to x'$ 满而 $\delta : y \to y'$ 单，欲证 $\beta : w \to w'$ 满），其余部分由对偶性与平衡性（命题 10.10(2)）立即得出。

  分别将 $v'$ 替换为 $\operatorname{im}(v' \to w')$（不改变 $v \twoheadrightarrow v'$ 的满性）、将 $y$ 替换为 $\operatorname{im}(x \to y)$（不改变 $y \hookrightarrow y'$ 的单性），从而不妨设 $v' \to w'$ 为单态射且 $x \to y$ 为满态射。先对右侧两行正合图
  
```mermaid
flowchart LR
    n0_1["ker(x → y)"]
    n0_2["x"]
    n0_3["y"]
    n0_4["0"]
    n1_0["0"]
    n1_1["ker(x' → y')"]
    n1_2["x'"]
    n1_3["y'"]
    n0_1 --> n0_2
    n0_1 --> n1_1
    n0_2 --> n0_3
    n0_2 -->|"γ"| n1_2
    n0_3 --> n0_4
    n0_3 -->|"δ"| n1_3
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
```

  应用蛇引理，得正合列 $\operatorname{ker}(\delta) \to \operatorname{coker}(\operatorname{ker}(x\to y)\to \operatorname{ker}(x'\to y')) \to \operatorname{coker}(\gamma)$。因 $\delta$ 单且 $\gamma$ 满，两端皆为 $0$，故 $\operatorname{ker}(x \to y) \to \operatorname{ker}(x' \to y')$ 为满态射。再对左侧两行正合图
  
```mermaid
flowchart LR
    n0_1["v"]
    n0_2["w"]
    n0_3["ker(x → y)"]
    n0_4["0"]
    n1_0["0"]
    n1_1["v'"]
    n1_2["w'"]
    n1_3["ker(x' → y')"]
    n0_1 --> n0_2
    n0_1 -->|"α"| n1_1
    n0_2 --> n0_3
    n0_2 -->|"β"| n1_2
    n0_3 --> n0_4
    n0_3 --> n1_3
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
```

  应用蛇引理，得正合列 $\operatorname{coker}(\alpha) \to \operatorname{coker}(\beta) \to \operatorname{coker}(\operatorname{ker}(x\to y)\to \operatorname{ker}(x'\to y'))$。两端皆为 $0$，故 $\operatorname{coker}(\beta) = 0$，即 $\beta$ 为满态射。

  对五引理而言：对前四列应用四引理（对偶版）知 $\gamma$ 单；对后四列应用四引理知 $\gamma$ 满；由阿贝尔范畴平衡性即得 $\gamma$ 为同构。 $\blacksquare$

在抽象阿贝尔范畴里做无元素图追踪虽严格且独立于元素，但推演往往较为繁琐；能否直接把抽象阿贝尔范畴里的对象当作“有元素的模”来做图追踪呢？以下经典嵌入定理给出了肯定回答。

> [!IMPORTANT] 定理 10.15（Freyd–Mitchell 嵌入定理）
> 对任意**小**阿贝尔范畴 $\mathcal{A}$，存在一个带单位元结合环 $R$（未必交换）以及一个**正合、全忠实**的嵌入函子
>
> $$
> E : \mathcal{A} \hookrightarrow \mathbf{Mod}_R,
> $$
>
>   它将 $\mathcal{A}$ 嵌入为左 $R$-模范畴 $\mathbf{Mod}_R$ 的一个满子范畴，且精确保持核、余核与一切正合列。

**证明梗概（经由 Grothendieck 范畴与内射余生成元）.** 该定理的关键在于借助下文将引入的 Grothendieck 阿贝尔范畴及其足够多内射对象定理（定理 10.18）：
  
1. 考察全体协变左正合加性函子 $\mathcal{A} \to \mathbf{Ab}$ 构成的范畴 $\mathcal{L} \coloneqq \mathrm{Lex}(\mathcal{A}, \mathbf{Ab})$。它既是函子范畴 $\operatorname{Fun}_{\mathrm{add}}(\mathcal{A}, \mathbf{Ab})$ 的左正合反射局部化，又是满足公理 (AB5) 且以 $\bigoplus_{A \in \mathcal{A}} h^A$（其中 $h^A \coloneqq \operatorname{Hom}_{\mathcal{A}}(A, -)$）为生成元的 Grothendieck 阿贝尔范畴。由米田引理，逆变嵌入 $h : \mathcal{A}^{\mathrm{op}} \hookrightarrow \mathcal{L}$ 全忠实，且对 $\mathcal{A}$ 中任意短正合列 $0 \to A \to B \to C \to 0$ 与 $F \in \mathcal{L}$，诱导列 $0 \to F(A) \to F(B) \to F(C)$ 正合，说明 $h^B \to h^A$ 在 $\mathcal{L}$ 中为满态射，故 $h$ **正合**。
2. 由定理 10.18，将小余积 $\bigl(\bigoplus_{A \in \mathcal{A}} h^A\bigr) \oplus \bigl(\bigoplus_{A, K \subseteq h^A} h^A/K\bigr)$ 嵌入 $\mathcal{L}$ 中某个内射对象 $I$，则 $I$ 是 $\mathcal{L}$ 的**内射余生成元**，且每个 $h^A$ 均嵌入单一副本 $I$。
3. 取对偶范畴 $\mathcal{B} \coloneqq \mathcal{L}^{\mathrm{op}}$。此时 $h^{\mathrm{op}} : \mathcal{A} \hookrightarrow \mathcal{B}$ 为协变、全忠实且正合的嵌入（下将 $h^{\mathrm{op}}(A)$ 简记为 $A$）；对象 $P \coloneqq I$ 是 $\mathcal{B}$ 的**投射生成元**，并且对每个 $A \in \mathcal{A}$ 存在来自单一副本 $P$ 的满态射 $p : P \twoheadrightarrow A$。
4. 令 $R \coloneqq \operatorname{End}_{\mathcal{B}}(P)^{\mathrm{op}}$，定义 $E(X) \coloneqq \operatorname{Hom}_{\mathcal{B}}(P, h^{\mathrm{op}}(X)) \in \mathbf{Mod}_R$（$R$ 以预复合右作用等价为左 $R$-模结构）。因 $P$ 投射故 $E$ **正合**；因 $P$ 为生成元故 $E$ **忠实**。最后验证**满性**：任给 $R$-模同态 $\varphi : E(A) \to E(B)$，取满态射 $p : P \twoheadrightarrow A$ 及其核 $k : K \hookrightarrow P$。因 $P$ 为生成元，欲证 $\varphi(p) \circ k = 0$ 只需检验对任意 $u : P \to K$ 皆有 $\varphi(p) \circ (k \circ u) = \varphi(p \circ k \circ u) = \varphi(0) = 0$（利用 $k \circ u \in R$ 与 $\varphi$ 的 $R$-线性性）。故存在唯一 $f : A \to B$（由 $h^{\mathrm{op}}$ 全忠实亦属 $\mathcal{A}$）使 $f \circ p = \varphi(p)$；对任意 $g : P \to A$，因 $P$ 投射故存在 $r \in R$ 使 $g = p \circ r$，从而 $\varphi(g) = \varphi(p) \circ r = f \circ g = E(f)(g)$，即 $\varphi = E(f)$。 $\blacksquare$

> [!NOTE] Freyd–Mitchell 嵌入定理的深层意涵
> 由于任何有限图追踪只涉及有限个对象与态射，总可将其放入某个小阿贝尔满子范畴中，故 Freyd–Mitchell 定理确实允许我们将蛇引理、五引理等有限图性质归约到 $R$-模上用元素追踪证明。另一方面，该定理在方法论上同样提供了反向启示：既然一般阿贝尔范畴的有限图结论皆适用于模范畴，在证明模范畴中的纯同调性质时，主动舍弃显式元素、直接在一般阿贝尔范畴中工作，往往有助于聚焦问题的结构本质。
>   此外，该定理还有两处重要的技术前提值得留意：其一，定理要求 $\mathcal{A}$ 是**小**范畴（对大阿贝尔范畴，例如稳定同伦范畴所嵌入的“Freyd 范畴”，甚至不存在任何向 $\mathbf{Set}$ 的忠实嵌入）；其二，若只要求正合嵌入到 $\mathbf{Ab}$（而不必满），则存在无需选择公理且典范自然的嵌入构造。

### 10.3.1 Grothendieck 阿贝尔范畴、Baer 判准与足够多内射对象

一般阿贝尔范畴未必存在足够多投射对象——例如挠阿贝尔群范畴 $\mathbf{Ab}_{\mathrm{tors}}$ 中根本没有非零投射对象，许多几何空间上的阿贝尔群层范畴 $\mathbf{Sh}_{\mathbf{Ab}}(X)$ 亦然——因此现代代数几何与层上同调理论高度依赖**内射分解**。Grothendieck 通过引入无穷余极限正合公理 (AB5)，一举确立了层范畴与模范畴拥有足够多内射对象的统一框架。

> [!NOTE] 定义 10.16（Grothendieck 公理 AB3–AB5 与 Grothendieck 阿贝尔范畴）
> 设 $\mathcal{A}$ 为局部小阿贝尔范畴，其无穷余极限性质按强度分级如下：
>
> 1. $\mathcal{A}$ 存在所有小余积（在有余核的前提下等价于余完备）；
> 2. 满足 (AB3)，且小余积函子是正合的（即一族单态射的余积仍为单态射）；
> 3. 满足 (AB3)，且所有**过滤余极限**（第 14 章）是正合的。等价地，对任意对象 $X$、子对象 $A \subseteq X$ 及有向子对象族 $\{B_i\}_{i \in I}$，满足无限分配律
>
> $$
> A \cap \sum_{i \in I} B_i \;=\; \sum_{i \in I} (A \cap B_i).
> $$
>
>   称对象 $G \in \operatorname{Ob}(\mathcal{A})$ 为**生成元**（generator，亦称分离对象），若 $\operatorname{Hom}_{\mathcal{A}}(G, -) : \mathcal{A} \to \mathbf{Ab}$ 忠实（在 (AB3) 下等价于每个对象皆为 $G$ 若干副本余积的商对象 $\bigoplus_{i \in I} G \twoheadrightarrow X$）。满足公理 **(AB5)** 且存在生成元的阿贝尔范畴称为**Grothendieck 阿贝尔范畴**（Grothendieck abelian category）。

模范畴 $\mathbf{Mod}_R$（生成元为 $R$）与任意小景上的阿贝尔群层范畴 $\mathbf{Sh}_{\mathbf{Ab}}(\mathcal{C}, J)$（生成元为自由层 $\bigoplus_{c \in \mathcal{C}} \mathbb{Z}_{\mathbf{y}(c)}$ 的层化）都是典型的 Grothendieck 阿贝尔范畴；相反，有限维向量空间范畴因缺乏无穷直和而不满足 (AB3)，$\mathbf{Ab}^{\mathrm{op}}$ 虽满足 (AB3) 却不满足 (AB5)（无穷直积在 $\mathbf{Ab}$ 中虽正合，但反滤极限 $\varprojlim$ 一般不右正合，存在非零 $\varprojlim^1$）。

判定一个对象是否为内射对象，理论上需检验**所有**单态射 $A \hookrightarrow B$ 的延拓性；Baer 判准将其大幅约简为仅需检验生成元 $G$（在 $\mathbf{Mod}_R$ 中即左理想 $I \subseteq R$）的子对象。

> [!IMPORTANT] 命题 10.17（Baer 判准（模范畴与 Grothendieck 范畴版））
> 1. **模范畴版**：左 $R$-模 $E \in \mathbf{Mod}_R$ 是内射模，**当且仅当**对 $R$ 的每个左理想 $I \subseteq R$，任意 $R$-模同态 $\varphi : I \to E$ 都可延拓为同态 $\tilde{\varphi} : R \to E$（亦见卷四·第 5 章）。特别地，当 $R$ 为主理想整环（如 $R = \mathbb{Z}$）时，$E$ 是内射模当且仅当 $E$ 是**可除模**（对一切非零 $r \in R$ 与 $e \in E$ 存在 $x \in E$ 使 $rx = e$），由此立知 $\mathbb{Q}$ 与 $\mathbb{Q}/\mathbb{Z}$ 都是内射 $\mathbb{Z}$-模。
> 2. **Grothendieck 范畴版**：设 $\mathcal{A}$ 为带生成元 $G$ 的 Grothendieck 阿贝尔范畴。则对象 $E \in \mathcal{A}$ 为内射对象，当且仅当对 $G$ 的每个子对象 $U \hookrightarrow G$，任意态射 $U \to E$ 皆可延拓至 $G \to E$。

**证明.** 必要性平凡。证 (2) 的充分性（取 $\mathcal{A} = \mathbf{Mod}_R,\, G = R$ 即得 (1)）：设 $A \hookrightarrow B$ 为任意单态射，$f : A \to E$ 为任意态射。考察由子对象 $A \subseteq A' \subseteq B$ 与延拓 $f' : A' \to E$（满足 $f'|_A = f$）构成的偏序集 $\mathcal{P}$。对 $\mathcal{P}$ 中任意全序链 $\{(A_\alpha, f_\alpha)\}$，由 (AB5) 知并集 $A' = \sum_\alpha A_\alpha = \operatorname{colim}_\alpha A_\alpha \hookrightarrow B$ 仍是子对象且 $(f_\alpha)$ 唯一粘合为 $f' : A' \to E$。由 Zorn 引理取极大元 $(M, g)$，断言 $M = B$。若 $M \subsetneq B$，因 $G$ 是生成元，存在态射 $u : G \to B$ 使 $\operatorname{im}(u) \not\subseteq M$。令 $U \coloneqq u^{-1}(M) = G \times_B M \hookrightarrow G$，由假设态射 $g \circ (u|_U) : U \to E$ 可延拓为 $h : G \to E$。由于 $M + \operatorname{im}(u) \cong (M \oplus G)/\operatorname{ker}((i_M, u))$，且在拉回核 $\operatorname{ker}((i_M, u)) \cong U$（以 $(u|_U, -j_U)$ 嵌入 $M \oplus G$）上满足 $g \circ (u|_U) - h|_U = 0$，态射对 $(g, h)$ 诱导良定义延拓 $\tilde{g} : M + \operatorname{im}(u) \to E$，与 $(M, g)$ 的极大性矛盾。故 $M = B$，$E$ 内射。 $\blacksquare$

> [!IMPORTANT] 定理 10.18（Grothendieck 足够多内射对象定理）
> 每一个 Grothendieck 阿贝尔范畴 $\mathcal{A}$ 都**有足够多内射对象**（即对任意 $X \in \mathcal{A}$，存在单态射 $X \hookrightarrow E$ 使 $E$ 为内射对象）。特别地，$\mathbf{Mod}_R$ 与 $\mathbf{Sh}_{\mathbf{Ab}}(\mathcal{C}, J)$ 均有足够多内射对象。

**证明梗概.** 在 $\mathbf{Mod}_R$ 中有极简洁的直接构造：先对任意阿贝尔群 $A \in \mathbf{Ab}$，考虑求值嵌入 $A \hookrightarrow \prod_{\chi \in \operatorname{Hom}_{\mathbb{Z}}(A, \mathbb{Q}/\mathbb{Z})} \mathbb{Q}/\mathbb{Z}$（因 $\mathbb{Q}/\mathbb{Z}$ 为可除群故内射，任意非零元 $a \in A$ 可先在 $\langle a \rangle$ 上映至 $\mathbb{Q}/\mathbb{Z}$ 非零元再由内射性延拓至 $A$，故该积映射为单射，且内射对象之积仍内射）；再对任意 $R$-模 $M$，取 $\mathbf{Ab}$ 中嵌入 $M \hookrightarrow Q$（$Q$ 内射），由精确遗忘函子与余诱导的伴随 $U \dashv \operatorname{Hom}_{\mathbb{Z}}(R, -)$，右伴随 $\operatorname{Hom}_{\mathbb{Z}}(R, -)$ 保持内射对象，复合即得 $M \hookrightarrow \operatorname{Hom}_{\mathbb{Z}}(R, M) \hookrightarrow \operatorname{Hom}_{\mathbb{Z}}(R, Q)$。

  对一般带生成元 $G$ 的 Grothendieck 范畴 $\mathcal{A}$，由于 $\mathcal{A}$ 良幂，$G$ 的全部子对象 $\{j_\alpha : U_\alpha \hookrightarrow G\}_{\alpha \in \Lambda}$ 构成小集合。利用类似 Quillen 小对象论证（第 17 章）的超限推出构造：令 $E_0 \coloneqq X$；在后继步 $\beta + 1$，对所有 $\alpha \in \Lambda$ 与态射 $f : U_\alpha \to E_\beta$，沿单态射 $\bigoplus j_\alpha : \bigoplus U_\alpha \hookrightarrow \bigoplus G$（由 (AB4) 为单）作推出得到单态射 $E_\beta \hookrightarrow E_{\beta+1}$；在极限序数步 $\lambda$ 取过滤余极限 $E_\lambda \coloneqq \operatorname{colim}_{\beta < \lambda} E_\beta$（由 (AB5) 保持单态射）。取正则基数 $\kappa > |\operatorname{Sub}_{\mathcal{A}}(G)|$，由 (AB5) 知对任意 $f : U_\alpha \to E_\kappa$，递增子对象链 $\{f^{-1}(E_\beta)\}_{\beta < \kappa} \subseteq \operatorname{Sub}_{\mathcal{A}}(U_\alpha)$ 之并为 $U_\alpha$ 且势受限于 $|\operatorname{Sub}_{\mathcal{A}}(G)| < \kappa$，故必在某 $\beta < \kappa$ 处稳定，即 $f$ 分解通过 $E_\beta$，从而在 $E_{\beta+1} \hookrightarrow E_\kappa$ 中已获延拓至 $G$。由 Baer 判准（命题 10.17(2)），$E_\kappa$ 即为内射对象。 $\blacksquare$

> [!IMPORTANT] 定理 10.19（Gabriel–Popescu 定理）
> 设 $\mathcal{A}$ 为带生成元 $G$ 的 Grothendieck 阿贝尔范畴，记环 $R \coloneqq \operatorname{End}_{\mathcal{A}}(G)^{\mathrm{op}}$。则函子
>
> $$
> T \coloneqq \operatorname{Hom}_{\mathcal{A}}(G, -) : \mathcal{A} \longrightarrow \mathbf{Mod}_R
> $$
>
>   是**全忠实的**，且拥有一个**正合左伴随** $S : \mathbf{Mod}_R \to \mathcal{A}$。换言之，每一个 Grothendieck 阿贝尔范畴都等价于某个模范畴 $\mathbf{Mod}_R$ 的正合反射局部化（亦即关于某个局部化 Serre 子范畴的商范畴）。

（注：当 $G$ 不仅是生成元，还是有限生成投射生成元时，上述 $T$ 本身正合且成为范畴等价，这正是下文 Morita 理论的核心。）

> [!IMPORTANT] 命题 10.20（Eilenberg–Watts 定理与 Morita 等价）
> 设 $R, S$ 为带单位元结合环。
>
> 1. **Eilenberg–Watts 定理**：加性函子 $F : \mathbf{Mod}_R \to \mathbf{Mod}_S$ 是右正合且保持任意小余积（即余连续）的，**当且仅当**存在自然同构 $F \cong M \otimes_R -$，其中 $M \coloneqq F(R)$ 为自然 $(S, R)$-双模（对偶地，左正合且保小积 $\iff$ 存在 $(R, S)$-双模 $N$ 使 $F \cong \operatorname{Hom}_R(N, -)$）。
> 2. **Morita 等价**：称环 $R$ 与 $S$ 为**Morita 等价**的，若其模范畴等价（$\mathbf{Mod}_R \simeq \mathbf{Mod}_S$）。由 Eilenberg–Watts 定理，这等价于存在 $(S, R)$-双模 $P$ 与 $(R, S)$-双模 $Q$ 使 $P \otimes_R Q \cong S$ 且 $Q \otimes_S P \cong R$，亦等价于存在有限生成投射生成元（**投射生成子**，progenerator）$Q \in \mathbf{Mod}_R$ 使 $S \cong \operatorname{End}_R(Q)^{\mathrm{op}}$（此时取 $P = \operatorname{Hom}_R(Q, R)$）。特别地，对任意 $n \ge 1$，环 $R$ 与矩阵环 $M_n(R)$ 恒为 Morita 等价（取 $Q = R^n$）。

> **注 10.21（Quillen 正合范畴）**：
  许多重要数学对象所在范畴只是加性范畴而非阿贝尔范畴（如有限生成投射模范畴 $\mathbf{Proj}_R$、概形上的局部自由向量丛范畴、Banach / Fr\'echet 空间范畴）。**Quillen 正合范畴**（Quillen exact category）指配备一族特选核–余核对 $A \rightarrowtail B \twoheadrightarrow C$（称为**容许短正合列**，前箭称膨胀 inflation、后箭称紧缩 deflation）的加性范畴，要求其对同构封闭、包含一切分裂短正合列、膨胀与紧缩分别对复合封闭，且膨胀对推出稳定、紧缩对拉回稳定。Quillen 正合范畴足以定义 Yoneda $\operatorname{Ext}^1$、导出范畴以及代数 $K$-理论，是阿贝尔范畴向泛函分析与非交换几何延伸的标准载体。

## 10.4 正合函子、链复形与导出函子初探

在阿贝尔范畴之间，并非所有加性函子都保持短正合列；恰恰是“破坏正合性的程度”，催生了整个现代同调代数——导出函子（derived functors）的诞生。

> [!NOTE] 定义 10.22（左正合、右正合与正合函子）
> 设 $F : \mathcal{A} \to \mathcal{B}$ 是阿贝尔范畴之间的加性函子。对任意短正合列 $0 \to A \to B \to C \to 0$：
>
> - 若 $0 \to F(A) \to F(B) \to F(C)$ 总正合，称 $F$ 为**左正合**（left exact）的（等价地，$F$ 保持有限极限）；
> - 若 $F(A) \to F(B) \to F(C) \to 0$ 总正合，称 $F$ 为**右正合**（right exact）的（等价地，$F$ 保持有限余极限）；
> - 若 $0 \to F(A) \to F(B) \to F(C) \to 0$ 总正合，称 $F$ 为**正合**（exact）的。

立即结合第 6 章的 RAPL 定理（右伴随保持极限，左伴随保持余极限），我们获得一条重要推论：**在阿贝尔范畴间的任意伴随对 $L \dashv R$ 中，左伴随 $L$ 自动右正合，右伴随 $R$ 自动左正合**。例如在交换环 $R$ 上，张量–$\operatorname{Hom}$ 伴随 $(M \otimes_R -) \dashv \operatorname{Hom}_R(M, -)$ 立刻证明：

- 张量函子 $M \otimes_R -$ 是**右正合**的（一般不左正合：用 $\mathbb{Z}/2\mathbb{Z} \otimes_\mathbb{Z} -$ 作用在 $0 \to \mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$ 上，首映射变为零映射 $\mathbb{Z}/2\mathbb{Z} \xrightarrow{0} \mathbb{Z}/2\mathbb{Z}$）；
- 协变 $\operatorname{Hom}$ 函子 $\operatorname{Hom}_R(M, -)$ 与逆变函子 $\operatorname{Hom}_R(-, N) : \mathbf{Mod}_R^{\mathrm{op}} \to \mathbf{Ab}$ 都是**左正合**的（一般不右正合）。

为了系统追踪这类正合性缺口，我们把复形本身组织成新的阿贝尔范畴。

> [!NOTE] 定义 10.23（链复形、同调与链同伦）
> 阿贝尔范畴 $\mathcal{A}$ 中的**链复形**（chain complex） $(A_\bullet, d)$ 是一族对象 $\{A_n\}_{n \in \mathbb{Z}}$ 连同边界态射 $d_n : A_n \to A_{n-1}$，满足 $d_{n-1} \circ d_n = 0$。链复形间的**链映射** $f : A_\bullet \to B_\bullet$ 是一族满足 $d_n^B \circ f_n = f_{n-1} \circ d_n^A$ 的态射，由此构成的新范畴 $\mathbf{Ch}(\mathcal{A})$ 依然是阿贝尔范畴（核、余核与正合性均逐度计算）。
>
> - $A_\bullet$ 的第 $n$ **同调对象**定义为 $H_n(A_\bullet) = \operatorname{ker}(d_n)/\operatorname{im}(d_{n+1})$（对偶地，上链复形 $d^n : A^n \to A^{n+1}$ 定义上同调 $H^n(A^\bullet) = \operatorname{ker}(d^n)/\operatorname{im}(d^{n-1})$）。每个 $H_n : \mathbf{Ch}(\mathcal{A}) \to \mathcal{A}$ 都是加性函子。
> - 若链映射 $f : A_\bullet \to B_\bullet$ 在所有次数上都诱导同构 $H_n(f) : H_n(A_\bullet) \xrightarrow{\cong} H_n(B_\bullet)$，称 $f$ 为**拟同构**（quasi-isomorphism）。
> - 若存在一族态射 $h_n : A_n \to B_{n+1}$ 满足 $f_n - g_n = d_{n+1}^B \circ h_n + h_{n-1} \circ d_n^A$，称 $f$ 与 $g$ **链同伦**（chain homotopic），此时必有 $H_n(f) = H_n(g)$。

> [!IMPORTANT] 定理 10.24（同调长正合列）
> 设 $0 \to A_\bullet \xrightarrow{f} B_\bullet \xrightarrow{g} C_\bullet \to 0$ 是 $\mathbf{Ch}(\mathcal{A})$ 中的短正合列。则存在自然的连接态射 $\partial_n : H_n(C_\bullet) \to H_{n-1}(A_\bullet)$，将各阶同调拼成长正合列：
>
> ```mermaid
flowchart LR
    n0_0["·s"]
    n0_1["H_n(A_\bullet)"]
    n0_2["H_n(B_\bullet)"]
    n0_3["H_n(C_\bullet)"]
    n1_1["H_n-1(A_\bullet)"]
    n1_2["H_n-1(B_\bullet)"]
    n1_3["H_n-1(C_\bullet)"]
    n1_4["·s"]
    n0_0 --> n0_1
    n0_1 -->|"H_n(f)"| n0_2
    n0_2 -->|"H_n(g)"| n0_3
    n0_3 -->|"\partial_n"| n1_1
    n1_1 -->|"H_n-1(f)"| n1_2
    n1_2 -->|"H_n-1(g)"| n1_3
    n1_3 --> n1_4
```

**证明.** 对每个整数 $n$，将边界态射 $d_n$ 诱导到商与核上，构造交换图：
  
```mermaid
flowchart LR
    n0_1["A_n/im(d_n+1^A)"]
    n0_2["B_n/im(d_n+1^B)"]
    n0_3["C_n/im(d_n+1^C)"]
    n0_4["0"]
    n1_0["0"]
    n1_1["ker(d_n-1^A)"]
    n1_2["ker(d_n-1^B)"]
    n1_3["ker(d_n-1^C)"]
    n0_1 --> n0_2
    n0_1 -->|"\bard_n^A"| n1_1
    n0_2 --> n0_3
    n0_2 -->|"\bard_n^B"| n1_2
    n0_3 --> n0_4
    n0_3 -->|"\bard_n^C"| n1_3
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
```

  由 $0 \to A_k \to B_k \to C_k \to 0$ 的正合性与蛇引理对 $d_{n+1}, d_{n-1}$ 的初级应用易验上下两行皆正合。仔细观察竖直态射的核与余核：
  
$$
\begin{aligned}
\operatorname{ker}(\bar{d}_n^A) &= \operatorname{ker}(d_n^A)/\operatorname{im}(d_{n+1}^A) = H_n(A_\bullet), \\
    \operatorname{coker}(\bar{d}_n^A) &= \operatorname{ker}(d_{n-1}^A)/\operatorname{im}(d_n^A) = H_{n-1}(A_\bullet),
\end{aligned}
$$

  $B_\bullet, C_\bullet$ 亦然。因此直接对该图应用蛇引理（定理 10.13），其六项正合列恰好拼接成上述同调长正合列。 $\blacksquare$

现在我们终于可以回答“如何修复左/右正合函子所丢失的正合性”。关键在于先寻找那些“不会引发障碍”的良性对象。

> [!NOTE] 定义 10.25（投射对象、内射对象与分解）
> 设 $\mathcal{A}$ 为阿贝尔范畴。
>
> - 称对象 $P \in \operatorname{Ob}(\mathcal{A})$ 为**投射对象**（projective object），如果对任意满态射 $e : M \twoheadrightarrow N$ 与态射 $f : P \to N$，都存在提升 $\tilde{f} : P \to M$ 使 $e \circ \tilde{f} = f$。等价地，$\operatorname{Hom}_{\mathcal{A}}(P, -)$ 是正合函子，或每个形如 $0 \to A \to B \to P \to 0$ 的短正合列都分裂。
> - 对偶地，称 $I \in \operatorname{Ob}(\mathcal{A})$ 为**内射对象**（injective object），如果 $\operatorname{Hom}_{\mathcal{A}}(-, I)$ 正合（对任意单态射 $A \hookrightarrow B$，态射 $A \to I$ 总可延拓至 $B \to I$）。
> - 若对每个对象 $M$ 都存在满态射 $P \twoheadrightarrow M$（其中 $P$ 投射），称 $\mathcal{A}$ **有足够多投射对象**。反复取核并覆盖，便得到 $M$ 的**投射分解**（projective resolution）——正合列 $\cdots \to P_2 \to P_1 \to P_0 \to M \to 0$（对偶地，由足够多内射对象可构造**内射分解** $0 \to M \to I^0 \to I^1 \to \cdots$）。

在 $\mathbf{Mod}_R$ 中，所有自由模都是投射模，而一般投射模恰好是自由模的直和项，例如 $\mathbb{Z}/3\mathbb{Z}$ 是非自由的投射 $\mathbb{Z}/6\mathbb{Z}$-模；而 $\mathbb{Z}/2\mathbb{Z}$ 作为 $\mathbb{Z}$-模拥有有限投射分解 $0 \to \mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$，作为 $\mathbb{Z}/4\mathbb{Z}$-模则只有无穷周期投射分解 $\cdots \xrightarrow{\cdot 2} \mathbb{Z}/4\mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z}/4\mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$。

为保证借助分解定义的导出函子不依赖于分解的选取，并且能够从短正合列系统导出长正合列，我们需要同调代数的两条基本技术引理：

> [!IMPORTANT] 引理 10.26（比较引理与马蹄引理）
> 设 $\mathcal{A}$ 为阿贝尔范畴。
>
> 1. **比较引理**（Comparison Lemma）：设 $f : M \to N$ 为态射，$P_\bullet \to M \to 0$ 为复形且每个 $P_n$ 均为投射对象，$Q_\bullet \to N \to 0$ 为正合列。则 $f$ 可提升为链映射 $f_\bullet : P_\bullet \to Q_\bullet$，并且任意两个这样的提升在 $\mathbf{Ch}(\mathcal{A})$ 中**链同伦**。对偶地，若 $0 \to M \to J^\bullet$ 正合且 $0 \to N \to I^\bullet$ 为内射对象构成的复形，则任意态射 $f : M \to N$ 皆可延拓为链映射 $J^\bullet \to I^\bullet$ 并在链同伦意义下唯一。
> 2. **马蹄引理**（Horseshoe Lemma）：给定短正合列 $0 \to A \xrightarrow{i} B \xrightarrow{q} C \to 0$ 以及 $A, C$ 的投射分解 $P_\bullet \to A \to 0$ 与 $Q_\bullet \to C \to 0$（形如一匹缺少中间柱的“马蹄”图），则可在直和 $P_n \oplus Q_n$ 上构造边界态射，使其成为 $B$ 的投射分解，并嵌入逐次分裂的链复形短正合列
>
> $$
> 0 \longrightarrow P_\bullet \longrightarrow P_\bullet \oplus Q_\bullet \longrightarrow Q_\bullet \longrightarrow 0.
> $$
>
>     对偶地，对内射分解亦存在完全对偶的马蹄引理。

**证明要点.** (1) 约定 $d_0 = \varepsilon$，$f_{-1} = f$，对次数 $n \ge 0$ 递归构造提升：利用 $P_0$ 的投射性沿满态射 $Q_0 \twoheadrightarrow N$ 提升 $f \circ \varepsilon_P$ 得 $f_0$；对 $n \ge 1$，因 $d_{n-1}^Q \circ f_{n-1} \circ d_n^P = f_{n-2} \circ d_{n-1}^P \circ d_n^P = 0$，由 $Q_\bullet$ 正合知 $f_{n-1} \circ d_n^P$ 落入 $\operatorname{im}(d_n^Q)$，再由 $P_n$ 投射性提升得 $f_n : P_n \to Q_n$。若 $f_\bullet, g_\bullet$ 皆提升 $f$，则差值 $f_\bullet - g_\bullet$ 提升零态射 $0 : M \to N$，沿同一递归方案逐次提升即得链同伦 $h_n : P_n \to Q_{n+1}$。

  (2) 利用 $Q_0$ 的投射性沿 $q : B \twoheadrightarrow C$ 提升增广映射 $Q_0 \to C$ 得 $\tilde{\varepsilon} : Q_0 \to B$，令 $\varepsilon_B \coloneqq (i \circ \varepsilon_A, \tilde{\varepsilon}) : P_0 \oplus Q_0 \to B$，由蛇引理立得核短正合列 $0 \to K_0' \to K_0 \to K_0'' \to 0$；对核短正合列迭代上述步骤，便逐度拼出 $P_n \oplus Q_n$ 上形如上三角分块矩阵的微分 $d_n = \bigl(\begin{smallmatrix} d_n^P & \alpha_n \\ 0 & d_n^Q \end{smallmatrix}\bigr)$，使其成为满足 $d_{n-1} \circ d_n = 0$ 的投射分解。 $\blacksquare$

> [!NOTE] 定义 10.27（左导出函子 $\operatorname{Tor}$ 与右导出函子 $\operatorname{Ext}$）
> 1. 设 $F : \mathcal{A} \to \mathcal{B}$ 是右正合加性函子，且 $\mathcal{A}$ 有足够多投射对象。任取 $M$ 的投射分解 $P_\bullet \to M \to 0$，去掉 $M$ 后作用 $F$ 得链复形 $F(P_\bullet)$，定义 $F$ 的第 $i$ **左导出函子**为 $L_i F(M) = H_i(F(P_\bullet))$（由引理 10.26(1) 的比较引理，它在链同伦意义下唯一，不依赖 $P_\bullet$ 的选取；且 $L_0 F \cong F$）。取 $F = M \otimes_R -$，即得**挠积函子** $\operatorname{Tor}_i^R(M, N) = L_i(M \otimes_R -)(N)$。
> 2. 对偶地，对左正合函子 $G : \mathcal{A} \to \mathcal{B}$，取内射分解 $0 \to N \to I^\bullet$，定义第 $i$ **右导出函子** $R^i G(N) = H^i(G(I^\bullet))$。取 $G = \operatorname{Hom}_R(M, -)$（或对第一变元取投射分解后作用 $\operatorname{Hom}_R(-, N)$），即得**扩张函子** $\operatorname{Ext}_R^i(M, N)$。

由马蹄引理（引理 10.26(2)）与同调长正合列（定理 10.24），任意短正合列 $0 \to A \to B \to C \to 0$ 都会通过右导出函子诱导出经典长正合列

$$
0 \to G(A) \to G(B) \to G(C) \xrightarrow{\;\delta\;} R^1 G(A) \to R^1 G(B) \to R^1 G(C) \to R^2 G(A) \to \cdots
$$

（构成 Grothendieck 意义下的**泛 $\delta$-函子**）；对左导出函子 $L_i F$ 亦然。

即使阿贝尔范畴 $\mathcal{A}$ 缺乏足够多投射或内射对象，我们依然可以不经分解直接定义扩张群 $\operatorname{Ext}^1_{\mathcal{A}}(C, A)$，并赋予其显式的阿贝尔群运算——**Baer 和**：

> [!IMPORTANT] 命题 10.28（Yoneda $\operatorname{Ext}^1$ 与 Baer 和）
> 设 $\mathcal{A}$ 为小（或局部小且扩张类为小集的）阿贝尔范畴，$A, C \in \operatorname{Ob}(\mathcal{A})$。称两条短正合列（**扩张**）$\xi_k : 0 \to A \to E_k \to C \to 0$（$k = 1, 2$）**等价**，若存在态射 $\theta : E_1 \to E_2$ 使下交换图成立（由短五引理，$\theta$ 必为同构）：
>
> ```mermaid
flowchart LR
    n0_0["0"]
    n0_1["A"]
    n0_2["E_1"]
    n0_3["C"]
    n0_4["0"]
    n1_0["0"]
    n1_1["A"]
    n1_2["E_2"]
    n1_3["C"]
    n1_4["0"]
    n0_0 --> n0_1
    n0_1 --> n0_2
    n0_1 --- n1_1
    n0_2 --> n0_3
    n0_2 -->|"θ"| n1_2
    n0_3 --> n0_4
    n0_3 --- n1_3
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
    n1_3 --> n1_4
```
>
>   记等价类集合为 $\operatorname{Ext}^1_{\mathrm{Yon}}(C, A)$。对任意 $f : C' \to C$ 与 $g : A \to A'$，拉回 $f^*\xi$ 与推出 $g_*\xi$ 分别诱导函子作用；给定两扩张 $\xi_1, \xi_2 \in \operatorname{Ext}^1_{\mathrm{Yon}}(C, A)$，定义其**Baer 和**（Baer sum）为
>
> $$
> \xi_1 +_{\mathrm{Baer}} \xi_2 \;\coloneqq\; (\nabla_A)_*\,\Delta_C^*(\xi_1 \oplus \xi_2),
> $$
>
>   其中 $\Delta_C = (\mathrm{id}_C, \mathrm{id}_C)^T : C \to C \oplus C$ 为对角态射，$\nabla_A = (\mathrm{id}_A, \mathrm{id}_A) : A \oplus A \to A$ 为余对角态射。则：
>
> 1. $\bigl(\operatorname{Ext}^1_{\mathrm{Yon}}(C, A),\, +_{\mathrm{Baer}}\bigr)$ 构成阿贝尔群，零元为分裂扩张 $0 \to A \to A \oplus C \to C \to 0$，逆元为 $(-\mathrm{id}_A)_*\xi$；
> 2. 当 $\mathcal{A}$ 有足够多投射或内射对象时，存在自然阿贝尔群同构 $\operatorname{Ext}^1_{\mathrm{Yon}}(C, A) \cong \operatorname{Ext}^1_{\mathcal{A}}(C, A)$（类似地，$n$-步正合列模生成等价给出高阶 Yoneda 群 $\operatorname{Ext}^n_{\mathrm{Yon}}(C, A)$）。

**证明要点.** 因拉回保持满态射、推出保持单态射，故 $f^*\xi$ 与 $g_*\xi$ 皆仍为短正合列且满足双函子律 $(g_*\xi)$ 与 $(f^*\xi)$ 可交换。直接核验对角与余对角满足结合律、交换律及零元吸收律（例如 $(\nabla_A)_*\Delta_C^*(\xi \oplus 0_{\mathrm{split}}) \sim \xi$），且对 $\xi \oplus \xi$ 沿 $\Delta_C$ 拉回再经 $(\mathrm{id}_A, -\mathrm{id}_A)$ 推出后对角图像构成截面，使 $\xi +_{\mathrm{Baer}} (-\mathrm{id}_A)_*\xi$ 分裂。当 $C$ 存在投射覆盖 $0 \to K \to P \to C \to 0$ 时，由 $\operatorname{Hom}_{\mathcal{A}}(-, A)$ 诱导的正合列 $\operatorname{Hom}_{\mathcal{A}}(P, A) \to \operatorname{Hom}_{\mathcal{A}}(K, A) \twoheadrightarrow \operatorname{Ext}^1_{\mathcal{A}}(C, A) \to 0$，将 $g \in \operatorname{Hom}_{\mathcal{A}}(K, A)$ 映为推出扩张 $g_*(0 \to K \to P \to C \to 0)$（其逆映射将扩张 $\xi$ 沿 $P \to C$ 提升至 $P \to E$ 后限制为 $K \to A$，在 $\operatorname{Ext}^1_{\mathcal{A}}(C, A)$ 中恰为 $\operatorname{Hom}_{\mathcal{A}}(C, -)$ 作用于 $\xi$ 的连接态射像 $\delta_\xi(\mathrm{id}_C)$），即给出自然群同构。 $\blacksquare$

#### 例 10.29（为什么 $\operatorname{Tor}$ 叫“挠（Torsion）”？）

  设 $R$ 为交换环，$x \in R$ 不是零因子。则 $0 \to R \xrightarrow{\cdot x} R \to R/(x) \to 0$ 是 $R/(x)$ 的投射分解。将其删去 $R/(x)$ 后与任意 $R$-模 $M$ 做张量，利用 $R \otimes_R M \cong M$ 得到复形 $0 \to M \xrightarrow{\cdot x} M \to 0$。立刻算出
  
$$
\operatorname{Tor}_1^R(R/(x), M) \cong \operatorname{ker}(M \xrightarrow{\cdot x} M) = \{m \in M \mid xm = 0\},
$$

  这恰好是 $M$ 中的**$x$-挠子模**。更一般地，对 $R$ 的任意两个理想 $I, J$，把 $R/I \otimes_R -$ 作用到短正合列 $0 \to J \to R \to R/J \to 0$ 上并取 $\operatorname{Tor}$ 长正合列（由于 $R$ 投射故 $\operatorname{Tor}_1^R(R/I, R) = 0$），即得经典公式
  
$$
\operatorname{Tor}_1^R(R/I, R/J) \cong \operatorname{ker}(J/IJ \to R/I) \cong (I \cap J)/IJ.
$$

> **注 10.30（导出范畴 $D(\mathcal{A})$ 与 Kan 扩张）**：
  从同伦与局部化视角看，既然投射或内射分解本质上是将对象 $M$ 替换为与之**拟同构**的复形，可以直接在 $\mathbf{Ch}(\mathcal{A})$ 中对所有拟同构作范畴局部化（形式求逆）。由此得到的**导出范畴**（derived category） $D(\mathcal{A})$ 不再是阿贝尔范畴，而是一个**三角范畴**（triangulated category），其基本结构是平移函子 $[1]$ 与特异三角形 $A \to B \to C \to A[1]$，用以统一编码短正合列与连接态射。如第 8 章所述，全左导出函子 $\mathbb{L}F : D(\mathcal{A}) \to D(\mathcal{B})$ 本质上是沿着局部化函子的**右 Kan 扩张**，全右导出函子 $\mathbb{R}G$ 则是**左 Kan 扩张**，从而将导出函子理论直接纳入了一般范畴论框架。

——

#### 代码与类型镜像：加性结构、线性映射与有限链复形同调的计算实现

尽管编程语言中的通用类型范畴 $\mathbf{Hask}$ 并非加性范畴，但我们完全可以在其中精确建模**有限维向量空间范畴 $\mathbf{FdVect}_\mathbb{Q}$ 及其链复形 $\mathbf{Ch}(\mathbf{FdVect}_\mathbb{Q})$**：对象是维度 $n$，态射是矩阵，直和是块对角矩阵，而同调维数（Betti 数 $b_k = \dim H_k = \dim\operatorname{ker}(d_k) - \dim\operatorname{im}(d_{k+1})$）可通过有理数域上的高斯消元秩公式精确计算，从而用程序直接算出几何形状在各维度的空洞个数。

  **Haskell 实现**（阿贝尔群类型类与链复形公理校验）：

```haskell
import Data.Ratio (Rational)

-- 预加性结构核心: Hom 集上的阿贝尔群
class AbGroup a where
  zero :: a
  add  :: a -> a -> a
  neg  :: a -> a

-- 矩阵作为 FdVect\_Q 的态射 (行列表表示 m x n 矩阵)
type Matrix = [[Rational]]

matMul :: Matrix -> Matrix -> Matrix
matMul a b = [[sum (zipWith (*) row col) | col <- transpose b] | row <- a]
  where
    transpose []     = []
    transpose ([]:_) = []
    transpose x      = map head x : transpose (map tail x)

isZeroMat :: Matrix -> Bool
isZeroMat = all (all (== 0))

-- 链复形: 边界矩阵列表 [d\_1, d\_2, ...], d\_k : C\_k -> C\_{k-1}
-- 校验核心公理: 对所有 k 有 d\_k . d\_{k+1} == 0
verifyComplex :: [Matrix] -> Bool
verifyComplex ds = all (\(dk, dkp1) -> isZeroMat (matMul dk dkp1))
                       (zip ds (tail ds))
```

  **TypeScript 实现**（用秩-零化度定理计算空心三角形 $S^1$ 与实心三角形 $D^2$ 的 Betti 数）：

```typescript
// 有限维 Q-链复形: dims[k] = dim(C\_k), boundaries[k] 表示 d\_{k+1}: C\_{k+1} -> C\_k
interface ChainComplex {
  readonly dims: number[];
  readonly boundaries: number[][][];
}

function matMul(A: number[][], B: number[][]): number[][] {
  return A.map(row =>
    B[0].map((_, j) => row.reduce((s, a, k) => s + a * B[k][j], 0))
  );
}

// 高斯消元求矩阵秩 (精确适用于小整数/有理矩阵)
function matrixRank(M: number[][]): number {
  const A = M.map(r => r.slice());
  const rows = A.length, cols = rows ? A[0].length : 0;
  let r = 0;
  for (let c = 0; c < cols && r < rows; c++) {
    let piv = r;
    while (piv < rows && Math.abs(A[piv][c]) < 1e-9) piv++;
    if (piv === rows) continue;
    [A[r], A[piv]] = [A[piv], A[r]];
    for (let i = r + 1; i < rows; i++) {
      const f = A[i][c] / A[r][c];
      for (let j = c; j < cols; j++) A[i][j] -= f * A[r][j];
    }
    r++;
  }
  return r;
}

// 计算各阶 Betti 数: b\_k = dim(ker d\_k) - dim(im d\_{k+1})
function bettiNumbers(C: ChainComplex): number[] {
  return C.dims.map((dimK, k) => {
    const rankDk   = k === 0 ? 0 : matrixRank(C.boundaries[k - 1]);
    const rankDkp1 = k >= C.boundaries.length ? 0 : matrixRank(C.boundaries[k]);
    const nullityDk = dimK - rankDk; // 秩-零化度定理
    return nullityDk - rankDkp1;
  });
}

// 实例: 空心三角形 (3顶点, 3条定向边, 0个面) -> Betti 数 [1, 1] (1个连通分支, 1个一维洞)
const hollowTriangle: ChainComplex = {
  dims: [3, 3],
  boundaries: [[[-1, 0, 1], [1, -1, 0], [0, 1, -1]]]
};
// 若再补入 1 个二维三角形面 d\_2 = [[1], [1], [1]] (满足 d\_1 * d\_2 = 0),
// 则 Betti 数变为 [1, 0, 0] —— 空洞被填平
```

——

## 本章习题

1. **10.1** **[基础]**  **阿贝尔范畴中的单/满态射与平衡性**：在任意阿贝尔范畴 $\mathcal{A}$ 中，直接利用预加性与核/余核定义证明：(1) $f : A \to B$ 为单态射，当且仅当对一切 $g : Z \to A$，只要 $f \circ g = 0$ 就有 $g = 0$；(2) 若 $f$ 既是单态射又是满态射，则 $f$ 为同构。
2. **10.2** **[基础]**  **短五引理**（Short Five Lemma）：设阿贝尔范畴中有如下两行均为短正合列的交换图：
  
```mermaid
flowchart LR
    n0_0["0"]
    n0_1["A"]
    n0_2["B"]
    n0_3["C"]
    n0_4["0"]
    n1_0["0"]
    n1_1["A'"]
    n1_2["B'"]
    n1_3["C'"]
    n1_4["0"]
    n0_0 --> n0_1
    n0_1 -->|"f"| n0_2
    n0_1 -->|"a"| n1_1
    n0_2 -->|"g"| n0_3
    n0_2 -->|"b"| n1_2
    n0_3 --> n0_4
    n0_3 -->|"c"| n1_3
    n1_0 --> n1_1
    n1_1 -->|"f'"| n1_2
    n1_2 -->|"g'"| n1_3
    n1_3 --> n1_4
```

  请利用蛇引理证明：若 $a$ 与 $c$ 同时为单态射（或满态射、同构），则 $b$ 也必为单态射（或满态射、同构）。
3. **10.3** **[进阶]**  **为什么群范畴 $\mathbf{Grp}$ 不是阿贝尔范畴？** 证明：(1) $\mathbf{Grp}$ 中存在零对象、所有核与余核（提示：态射 $f : G \to H$ 的余核是 $H$ 商去 $f(G)$ 在 $H$ 中生成的正规闭包）；(2) 在 $\mathbf{Grp}$ 中并非每个单态射都是某个群同态的核（提示：考察非正规子群的嵌入 $S_2 \hookrightarrow S_3$）。
4. **10.4** **[进阶]**  **显式计算 $\operatorname{Tor}$ 与 $\operatorname{Ext}$**：对正整数 $m, n$，利用 $\mathbb{Z}/m\mathbb{Z}$ 在 $\mathbb{Z}$ 上的投射分解 $0 \to \mathbb{Z} \xrightarrow{\cdot m} \mathbb{Z} \to \mathbb{Z}/m\mathbb{Z} \to 0$，计算所有次数 $i \ge 0$ 的 $\operatorname{Tor}_i^\mathbb{Z}(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z})$ 与 $\operatorname{Ext}_\mathbb{Z}^i(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z})$，并验证当 $i \ge 2$ 时两者皆为零。
5. **10.5** **[挑战]**  **同调长正合列证明的完整细节**：在定理 10.24 的证明中，给出短正合列 $0 \to A_\bullet \to B_\bullet \to C_\bullet \to 0$ 后，请严格证明辅助图中的上下两行 $A_n/\operatorname{im}(d_{n+1}^A) \to B_n/\operatorname{im}(d_{n+1}^B) \to C_n/\operatorname{im}(d_{n+1}^C) \to 0$ 与 $0 \to \operatorname{ker}(d_{n-1}^A) \to \operatorname{ker}(d_{n-1}^B) \to \operatorname{ker}(d_{n-1}^C)$ 都是正合列，从而使蛇引理的适用前提完全闭合。
6. **10.6** **[编程]**  **编程验证二维球面的同调（$S^2$）**：基于本章代码镜像中的 Haskell 或 TypeScript 链复形结构，构造空心四面体表面（4 个顶点、6 条定向边、4 个定向三角形面）的边界矩阵 $d_1, d_2$，编程验证 $d_1 \circ d_2 = 0$，并计算其 Betti 数 $(b_0, b_1, b_2)$，确认输出为 $(1, 0, 1)$（对应 1 个连通分支、0 个一维环洞、1 个二维空腔）。
