# 第 10 章 阿贝尔范畴与同调代数导引

> [!TIP] 为什么需要阿贝尔范畴？“构造与检验”的抽象框架
> 在前九章中，我们建立了一套适用于几乎所有数学宇宙的通用语言——极限、伴随、单子与 Kan 扩张。然而，当你真正走入代数拓扑、代数几何与交换代数的核心腹地时，会反复遭遇一种特殊的线性与“抵消”世界：在阿贝尔群 $\mathbf{Ab}$、环 $R$ 上的左模 $\mathbf{Mod}_R$、向量空间 $\mathbf{Vect}_k$ 以及拓扑空间上的阿贝尔群层 $\mathbf{Sh}_{\mathbf{Ab}}(X)$ 中，态射可以**相加与相减**，并且每一个态射都有精确的**核（kernel）**与**余核（cokernel）**。
>
>   理解同调代数有一个极为精妙的“构造与检验”心智模型：给定两个代数结构之间的同态 $\varphi : X \to Y$，我们可以从双重角度看待它——其像 $\operatorname{im}(\varphi) \subseteq Y$ 代表“$\varphi$ 能够**构造**出的元素”，而其核 $\operatorname{ker}(\varphi) \subseteq X$ 则代表“能够通过 $\varphi(x)=0$ 这一**检验**的元素”。例如在序列
>
> $$
> \mathbb{Z} \xrightarrow{\;\psi(n)=2n\;} \mathbb{Z} \xrightarrow{\;\phi(n)=[n]_2\;} \mathbb{Z}/2\mathbb{Z}
> $$
>
>   中，$\psi$ 构造出所有偶数，$\phi$ 检验一个整数是否被 $2$ 整除，此时恰好满足 $\operatorname{im}(\psi) = \operatorname{ker}(\phi)$（即所谓**正合**）。而若将 $\psi$ 换为 $n \mapsto 6n$、将 $\phi$ 换为模 $3$ 映射 $\mathbb{Z} \to \mathbb{Z}/3\mathbb{Z}$，则所有 $6$ 的倍数确实能通过“被 $3$ 整除”的检验（$\phi \circ \psi = 0$，即 $\operatorname{im}(\psi) \subseteq \operatorname{ker}(\phi)$），但构造并不完美，漏掉了奇数倍的 $3$；商群 $\operatorname{ker}(\phi)/\operatorname{im}(\psi) \cong \mathbb{Z}/2\mathbb{Z}$ 便精确度量了构造偏离检验的“缺口”——这正是**同调群（homology）**的本质。
>
>   20 世纪 50 年代，Buchsbaum 与 Grothendieck（在著名的 *Tôhoku* 论文中）提出了一个深刻的问题：究竟需要哪些最少的公理，就能在一个抽象范畴里开展同调代数，从而把模范畴、链复形范畴与层范畴的上同调理论一网打尽？对此有一个最直白而精准的一句话刻画：
>   *“阿贝尔范畴就是满足刚好足够多公理、使得蛇引理（Snake Lemma）得以成立的范畴。”*

## 10.1 预加性范畴、加性范畴与双积

要让态射可以“相减”并谈论“零态射”，第一步是将态射集从普通集合升级为阿贝尔群。用第 13 章将系统介绍的语言来说，这就是在 $(\mathbf{Ab}, \otimes_\mathbb{Z}, \mathbb{Z})$ 上做**丰富化（enrichment）**。

> [!NOTE] 定义 10.1（预加性范畴与加性函子）
> 称一个局部小范畴 $\mathcal{A}$ 为**预加性范畴（preadditive category，又称 $\mathbf{Ab}$-丰富范畴）**，如果对任意一对对象 $x, y \in \operatorname{Ob}(\mathcal{A})$，态射集 $\operatorname{Hom}_{\mathcal{A}}(x, y)$ 都赋予了一个阿贝尔群结构（加法记为 $+$，单位元记为零态射 $0_{x,y}$），并且态射的复合映射
>
> $$
> \circ : \operatorname{Hom}_{\mathcal{A}}(y, z) \times \operatorname{Hom}_{\mathcal{A}}(x, y) \longrightarrow \operatorname{Hom}_{\mathcal{A}}(x, z)
> $$
>
>   是**双线性（bilinear）**的，即对任意可复合态射均满足左右分配律：
>
> $$
> (g_1 + g_2) \circ f = g_1 \circ f + g_2 \circ f, \qquad
>     g \circ (f_1 + f_2) = g \circ f_1 + g \circ f_2.
> $$
>
>   设 $\mathcal{A}, \mathcal{B}$ 为预加性范畴。称函子 $F : \mathcal{A} \to \mathcal{B}$ 为**加性函子（additive functor）**，如果对所有对象 $x, y \in \operatorname{Ob}(\mathcal{A})$，诱导映射 $F : \operatorname{Hom}_{\mathcal{A}}(x, y) \to \operatorname{Hom}_{\mathcal{B}}(F(x), F(y))$ 都是阿贝尔群同态，即 $F(f + g) = F(f) + F(g)$。

由双线性性立刻推知，零态射在复合下具有吸收律：$0 \circ f = 0$ 且 $g \circ 0 = 0$。更加奇妙的是，在预加性范畴中，始对象与终对象自动合二为一。

> [!IMPORTANT] 引理 10.2（零对象的等价刻画）
> 设 $\mathcal{A}$ 是预加性范畴，$x \in \operatorname{Ob}(\mathcal{A})$。以下三个条件等价：
>
> 1. $x$ 是 $\mathcal{A}$ 的始对象；
> 2. $x$ 是 $\mathcal{A}$ 的终对象；
> 3. 在阿贝尔群 $\operatorname{Hom}_{\mathcal{A}}(x, x)$ 中有 $\mathrm{id}_x = 0$。
>
>   满足上述等价条件的对象称为**零对象（zero object）**，记作 $0$。此时，态射 $\alpha : y \to z$ 等于零态射 $0_{y,z}$，当且仅当 $\alpha$ 通过 $0$ 分解（即 $\alpha = (0 \to z) \circ (y \to 0)$）。

**证明.** 若 (1) 或 (2) 成立，则 $\operatorname{Hom}_{\mathcal{A}}(x, x)$ 是只含唯一元素的平凡阿贝尔群，因此其中的恒等态射 $\mathrm{id}_x$ 必与零元 $0$ 重合，故 (3) 成立。

  反之，假设 $\mathrm{id}_x = 0 \in \operatorname{Hom}_{\mathcal{A}}(x, x)$。任取对象 $y \in \operatorname{Ob}(\mathcal{A})$ 及任意态射 $f \in \operatorname{Hom}_{\mathcal{A}}(x, y)$，利用复合的双线性性可得
  
$$
f = f \circ \mathrm{id}_x = f \circ 0 = 0,
$$

  这说明 $\operatorname{Hom}_{\mathcal{A}}(x, y) = \{0\}$ 为单点集，故 $x$ 是始对象。同理对任意 $g \in \operatorname{Hom}_{\mathcal{A}}(y, x)$ 有 $g = \mathrm{id}_x \circ g = 0 \circ g = 0$，故 $x$ 也是终对象。最后，若 $\alpha$ 通过 $0$ 分解，则 $\alpha = u \circ v$ 且 $v \in \operatorname{Hom}_{\mathcal{A}}(y, 0) = \{0\}$，故 $\alpha = u \circ 0 = 0$；反之，零态射总等于唯一分解 $y \to 0 \to z$。 $\blacksquare$

线性代数告诉我们：有限个向量空间的直积与直和是同构的。在预加性范畴中，这一现象并非偶然，而是双线性加法的必然逻辑推论！

> [!IMPORTANT] 命题 10.3（预加性范畴中有限积与余积的重合——双积）
> 设 $\mathcal{A}$ 为预加性范畴，$x, y \in \operatorname{Ob}(\mathcal{A})$。则积 $x \times y$ 存在当且仅当余积 $x \amalg y$ 存在，且此时它们典范同构：$x \times y \cong x \amalg y$。这一共同对象称为 $x$ 与 $y$ 的**双积（biproduct）**或**直和（direct sum）**，记为 $x \oplus y$。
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
> 称一个预加性范畴 $\mathcal{A}$ 为**加性范畴（additive category）**，如果它存在所有有限积（等价地，存在零对象 $0$ 与任意二元直和 $x \oplus y$）。

由于双积完全由有限条纯等式刻画，任何加性函子都自动保持直和与零对象。令人惊叹的是，反过来也成立：在加性范畴之间，“保持双积”就足以迫使函子保持态射加法！

> [!IMPORTANT] 命题 10.5（加性函子的纯范畴刻画）
> 设 $F : \mathcal{A} \to \mathcal{B}$ 是加性范畴之间的函子。以下条件等价：
>
> 1. $F$ 是加性函子（对所有 $f, g$ 有 $F(f + g) = F(f) + F(g)$）；
> 2. 对所有 $A, B \in \operatorname{Ob}(\mathcal{A})$，典范态射 $F(A) \oplus F(B) \to F(A \oplus B)$ 是同构；
> 3. 对所有 $A, B \in \operatorname{Ob}(\mathcal{A})$，典范态射 $F(A \oplus B) \to F(A) \oplus F(B)$ 是同构。

**证明.** $(1) \Rightarrow (2), (3)$：加性函子保持五条双积等式，故将双积映为双积。

  若 $(2)$ 成立，取 $A = B = 0$，由 $F(0) \oplus F(0) \cong F(0 \oplus 0) \cong F(0)$ 及米田引理可知对任意 $C$，对角映射 $\operatorname{Hom}_{\mathcal{B}}(F(0), C) \to \operatorname{Hom}_{\mathcal{B}}(F(0), C)^{\oplus 2}$ 为双射，从而 $\operatorname{Hom}_{\mathcal{B}}(F(0), C) = \{0\}$，即 $F(0) \cong 0$，且 $F$ 将零态射映为零态射。从而 $(2) \Leftrightarrow (3)$。

  当 $(2), (3)$ 成立时，任取 $f, g : A \to B$。注意在任意加性范畴中，和态射 $f + g$ 可以纯由对角态射 $\Delta_A = (\mathrm{id}_A, \mathrm{id}_A)^T : A \to A \oplus A$、余对角态射 $\nabla_B = (\mathrm{id}_B, \mathrm{id}_B) : B \oplus B \to B$ 与分块对角态射 $f \oplus g$ 复合表示：
  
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

这一证明揭示了一个深刻事实：**在加性范畴中，态射集的阿贝尔群加法并非外加的“额外数据”，而是由有限双积唯一决定的内在性质**！更具体地，给定任意直和分解 $x_1 \oplus \dots \oplus x_n \to y_1 \oplus \dots \oplus y_m$，其中的态射完全对应于 $m \times n$ 矩阵 $(f_{rs})$，态射复合恰好就是矩阵乘法。

#### 例 10.6（加性范畴与非加性范畴的对比）

  
- $\mathbf{Ab}$（阿贝尔群）、$\mathbf{Mod}_R$（环 $R$ 上的左模）、$\mathbf{Vect}_k$（域 $k$ 上的向量空间）与 $\mathbf{Mat}_k$（自然数与 $k$-矩阵范畴）都是加性范畴；任意带单位元环 $R$ 视为单对象预加性范畴（态射集为 $R$，复合为乘法），但一般不具备非平凡直和，故未必是加性范畴。
- $\mathbf{Grp}$（所有群）虽有零对象 $\{e\}$，但二元积 $G \times H$ 与二元余积（自由积 $G * H$）并不同构，且两个群同态之和未必是群同态，因此 $\mathbf{Grp}$ **不是**加性范畴。
- 有限生成自由 $R$-模范畴 $\mathbf{Free}_R^{\mathrm{fg}}$ 是加性范畴，但当 $R$ 不是域时它一般缺少核或余核（例如在主理想整环 $\mathbb{Z}$ 上，虽有全部核，但映射 $\mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z}$ 的余核 $\mathbb{Z}/2\mathbb{Z}$ 不是自由模）。

## 10.2 核、余核与阿贝尔范畴公理

加性范畴提供了线性结构，但尚不能保证每个态射都有核、余核与像，更不能保证“第一同构定理”（$X/\operatorname{ker}(f) \cong \operatorname{im}(f)$）成立。这正是阿贝尔范畴登场的时刻。

> [!NOTE] 定义 10.7（核、余核、像与余像）
> 设 $\mathcal{A}$ 为预加性范畴，$f : x \to y$ 为其中态射。
>
> 1. $f$ 的**核（kernel）**是一个态射 $i : \operatorname{ker}(f) \to x$，满足 $f \circ i = 0$，且对任意满足 $f \circ i' = 0$ 的态射 $i' : z \to x$，存在唯一态射 $g : z \to \operatorname{ker}(f)$ 使得 $i' = i \circ g$。等价地，$\operatorname{ker}(f)$ 就是平行对 $(f, 0)$ 的等化子（equalizer）。
> 2. $f$ 的**余核（cokernel）**是一个态射 $p : y \to \operatorname{coker}(f)$，满足 $p \circ f = 0$，且对任意满足 $p' \circ f = 0$ 的态射 $p' : y \to w$，存在唯一态射 $g : \operatorname{coker}(f) \to w$ 使得 $p' = g \circ p$。等价地，$\operatorname{coker}(f)$ 是 $(f, 0)$ 的余等化子。
> 3. 若核存在，定义 $f$ 的**余像（coimage）**为核态射的余核：$\operatorname{coim}(f) = \operatorname{coker}(\operatorname{ker}(f) \to x)$。
> 4. 若余核存在，定义 $f$ 的**像（image）**为余核态射的核：$\operatorname{im}(f) = \operatorname{ker}(y \to \operatorname{coker}(f))$。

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
> 称范畴 $\mathcal{A}$ 为**阿贝尔范畴（abelian category）**，如果满足以下三条公理：
>
> 1. $\mathcal{A}$ 是加性范畴；
> 2. $\mathcal{A}$ 中每个态射都存在核与余核；
> 3. 对 $\mathcal{A}$ 中每个态射 $f : x \to y$，典范态射 $\bar{f} : \operatorname{coim}(f) \to \operatorname{im}(f)$ 都是同构。

> **注 10.9（阿贝尔范畴的等价纯范畴公理与自对偶性）**：
  阿贝尔范畴还存在一个不预先假设 $\operatorname{Hom}$ 群结构的等价纯范畴公理体系：具有零对象、二元积与余积、所有核与余核，且**每个单态射都是某个态射的核，每个满态射都是某个态射的余核**。更进一步，Peter Freyd 指出条件可以更加节俭——只需存在有限积（或余积），且每个态射都存在“正规分解（一个余核接一个核）”！此外，由于上述公理体系在反转所有箭头后完全不变，立刻得到极其强大的**对偶原理**：$\mathcal{A}$ 是阿贝尔范畴当且仅当其反范畴 $\mathcal{A}^{\mathrm{op}}$ 是阿贝尔范畴。

> [!WARNING] 加性 + 核与余核存在 $\not\Rightarrow$ 阿贝尔范畴！
> 初学者常误以为“只要一个加性范畴里所有态射都有核和余核，它就是阿贝尔范畴”，忘记了关键公理 (AB3)：$\operatorname{coim}(f) \xrightarrow{\cong} \operatorname{im}(f)$。
>
> 1. **滤过向量空间范畴**：设 $k$ 为域，取 $V = W = k$，赋以递降滤过 $F^i V = V\ (i<0),\ 0\ (i\ge 0)$ 及 $F^i W = W\ (i\le 0),\ 0\ (i>0)$。底层为恒等映射的滤过态射 $f : V \to W$ 满足 $\operatorname{ker}(f) = 0$ 且 $\operatorname{coker}(f) = 0$，于是 $\operatorname{coim}(f) = V$、$\operatorname{im}(f) = W$，但 $f$ 的逆不保持滤过，因而 $f$ **不是同构**！
> 2. **拓扑阿贝尔群范畴 $\mathbf{TopAb}$**：考虑连续双射 $\mathrm{id} : \mathbb{R}_{\mathrm{disc}} \to \mathbb{R}_{\mathrm{std}}$（从离散实数群到通常拓扑实数群）。它的核与余核都是 $0$，既是单态射又是满态射，但不是同胚（同构），故 $\mathbf{TopAb}$ 不是阿贝尔范畴。
> 3. **非凝聚环上的有限表示模**：取域 $K$ 上添加无穷多变元并令 $X_i X_j = 0$ 所得的环 $R$，则在有限表示 $R$-模范畴中，乘 $X_1$ 映射的核不是有限生成的，从而在范畴内根本不存在核，违背 (AB2)。

一旦进入阿贝尔范畴，单态射、满态射、同构以及所有有限极限与余极限都获得了极为干净的代数刻画。

> [!IMPORTANT] 命题 10.10（阿贝尔范畴的平衡性与有限（余）完备性）
> 设 $\mathcal{A}$ 为阿贝尔范畴，$f : x \to y$ 为其中态射。则：
>
> 1. $f$ 是单态射 $\iff \operatorname{ker}(f) = 0$；$f$ 是满态射 $\iff \operatorname{coker}(f) = 0$；
> 2. **平衡性（balancedness）**：$f$ 是同构 $\iff f$ 既是单态射又是满态射；
> 3. $\mathcal{A}$ 存在所有有限极限与有限余极限。具体地，平行对 $a, b : x \rightrightarrows y$ 的等化子为 $\operatorname{ker}(a - b)$，余等化子为 $\operatorname{coker}(a - b)$；拉回与推出由精确公式给出：
>
> $$
> x \times_y z \cong \operatorname{ker}\bigl((a, -b) : x \oplus z \to y\bigr), \qquad
>       x \amalg_y z \cong \operatorname{coker}\bigl((a, -b)^T : y \to x \oplus z\bigr).
> $$

**证明.** (1) 由核的泛性质，$\operatorname{ker}(f)$ 表出函子 $z \mapsto \operatorname{ker}\bigl(\operatorname{Hom}_{\mathcal{A}}(z, x) \to \operatorname{Hom}_{\mathcal{A}}(z, y)\bigr)$。因此 $\operatorname{ker}(f) = 0$ 当且仅当对一切 $z$，群同态 $f_* : \operatorname{Hom}_{\mathcal{A}}(z, x) \to \operatorname{Hom}_{\mathcal{A}}(z, y)$ 为单射，这正是 $f$ 为单态射的定义。第二句由对偶性即得。

  (2) 同构显然既是单态射又是满态射。反之，若 $f$ 同时为单、满态射，则由 (1) 得 $\operatorname{ker}(f) = 0$ 且 $\operatorname{coker}(f) = 0$。于是 $x \to \operatorname{coim}(f) = \operatorname{coker}(0 \to x)$ 是同构，且 $\operatorname{im}(f) = \operatorname{ker}(y \to 0) \to y$ 是同构；再结合公理 (AB3) 即 $\bar{f} : \operatorname{coim}(f) \xrightarrow{\cong} \operatorname{im}(f)$，知复合 $f : x \xrightarrow{\cong} \operatorname{coim}(f) \xrightarrow{\cong} \operatorname{im}(f) \xrightarrow{\cong} y$ 为同构。

  (3) 由第 5 章极限构造定理，具有有限积与等化子的范畴具有一切有限极限。$\mathcal{A}$ 已具有限积，而对任意态射 $h : w \to x$，条件 $a \circ h = b \circ h$ 等价于 $(a - b) \circ h = 0$，故 $\operatorname{ker}(a - b)$ 正是 $(a, b)$ 的等化子。同理，在拉回定义中要求 $u : w \to x$、$v : w \to z$ 满足 $a \circ u = b \circ v$，等价于 $(u, v)^T : w \to x \oplus z$ 满足 $(a, -b) \circ (u, v)^T = a \circ u - b \circ v = 0$，恰即 $\operatorname{ker}(a, -b)$。有限余极限与推出由对偶性立得。 $\blacksquare$

## 10.3 正合列、五引理与蛇引理

借助像与核，我们可以在任意阿贝尔范畴里定义“构造恰好等于检验”的正合性。

> [!NOTE] 定义 10.11（正合列与短正合列）
> 设 $\mathcal{A}$ 为阿贝尔范畴。称可复合态射列 $x \xrightarrow{f} y \xrightarrow{g} z$ 为**复形**，如果 $g \circ f = 0$（等价地，子对象 $\operatorname{im}(f) \subseteq \operatorname{ker}(g)$）。称该列**在 $y$ 处正合（exact at $y$）**，如果作为 $y$ 的子对象有 $\operatorname{im}(f) = \operatorname{ker}(g)$。若一列态射在每个中间对象处皆正合，则称其为**正合列（exact sequence）**。特别地，形如
>
> $$
> 0 \longrightarrow A \xrightarrow{\;i\;} B \xrightarrow{\;q\;} C \longrightarrow 0
> $$
>
>   的正合列称为**短正合列（short exact sequence）**，它等价于：$i$ 为单态射，$q$ 为满态射，且 $\operatorname{im}(i) = \operatorname{ker}(q)$（从而 $i = \operatorname{ker}(q)$ 且 $q = \operatorname{coker}(i)$，亦即 $C \cong B/A$）。

#### 例 10.12（分裂与非分裂短正合列）

  称短正合列 $0 \to A \xrightarrow{i} B \xrightarrow{q} C \to 0$ 是**分裂（split）**的，如果它同构于典范直和短正合列 $0 \to A \to A \oplus C \to C \to 0$。由**分裂引理（Splitting Lemma）**可知，这等价于存在截面 $s : C \to B$ 使 $q \circ s = \mathrm{id}_C$，亦等价于存在收缩 $\pi : B \to A$ 使 $\pi \circ i = \mathrm{id}_A$（利用幂等态射 $s \circ q$ 的核即得唯一配对）。
  
- 在 $\mathbf{Ab}$ 中，$0 \to \mathbb{Z}/2\mathbb{Z} \xrightarrow{\cdot 3} \mathbb{Z}/6\mathbb{Z} \xrightarrow{\bmod 3} \mathbb{Z}/3\mathbb{Z} \to 0$ 是分裂的（因为 $\mathbb{Z}/6\mathbb{Z} \cong \mathbb{Z}/2\mathbb{Z} \oplus \mathbb{Z}/3\mathbb{Z}$）；
- 相反，$0 \to \mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$ 是**非分裂**的，因为 $\mathbb{Z}$ 中没有 $2$ 阶非零元，不存在满足 $q \circ s = \mathrm{id}_{\mathbb{Z}/2\mathbb{Z}}$ 的同态 $s : \mathbb{Z}/2\mathbb{Z} \to \mathbb{Z}$。同理 $0 \to \mathbb{Z}/2\mathbb{Z} \to \mathbb{Z}/4\mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$ 也不分裂。

在证明阿贝尔范畴最核心的“图追踪（diagram chasing）”定理之前，先记下两枚利器：一是**拉回保持满态射、推出保持单态射**：若交换方框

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

是笛卡尔方框（拉回）且 $k$ 为满态射，则它同时是余笛卡尔方框（推出）且 $f$ 为满态射（证明只需观察精确刻画 $0 \to w \xrightarrow{(g,f)} x \oplus y \xrightarrow{(k,-h)} z \to 0$ 为短正合列）；二是**无元素的正合性判准**：$x \xrightarrow{f} y \xrightarrow{g} z$（已满足 $gf=0$）正合，当且仅当对任意满足 $g \circ h = 0$ 的广义元素 $h : w \to y$，都存在满态射 $k : v \twoheadrightarrow w$ 与态射 $l : v \to x$ 使得 $h \circ k = f \circ l$。这实质上就是用“可局部提升的广义元素”替代集合论中的点！

下面我们迎来整章的皇冠明珠——**蛇引理（Snake Lemma）**，我们将同时呈现其直观的元素追踪图像与适用于任意阿贝尔范畴的严格纯范畴证明。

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
>   则存在典范的**连接态射（connecting morphism）** $\delta : \operatorname{ker}(\gamma) \to \operatorname{coker}(\alpha)$，使得诱导六项序列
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

    由 $i$ 单得 $g' \circ \vartheta = d \circ (m \circ \varepsilon)$，而 $m \circ \varepsilon$ 为满态射，故在 $\operatorname{ker}(\gamma)$ 处正合！
4. **其余位置与对偶性**：在 $\operatorname{ker}(\beta)$ 处的正合性由同一广义元素技巧直接得到；在 $\operatorname{coker}(\alpha)$ 与 $\operatorname{coker}(\beta)$ 处的正合性则完全是对偶范畴 $\mathcal{A}^{\mathrm{op}}$ 中的对应结论！最后，若 $f$ 单，则 $f'$ 与单态射复合仍单；若 $l$ 满，则由对偶性 $l'$ 满。 $\blacksquare$

有了蛇引理这一瑞士军刀，同调代数中另一大基本检测工具——**四引理与五引理（Four Lemma & Five Lemma）**几乎瞬间水到渠成。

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
> 2. **五引理（Five Lemma）**：若 $\beta, \delta$ 为同构，$\alpha$ 为满态射且 $\epsilon$ 为单态射，则 $\gamma$ 必为同构。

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

  应用蛇引理，得正合列 $\operatorname{coker}(\alpha) \to \operatorname{coker}(\beta) \to \operatorname{coker}(\operatorname{ker}(x\to y)\to \operatorname{ker}(x'\to y'))$。两端皆为 $0$，故 $\operatorname{coker}(\beta) = 0$，即 $\beta$ 为满态射！

  对五引理而言：对前四列应用四引理（对偶版）知 $\gamma$ 单；对后四列应用四引理知 $\gamma$ 满；由阿贝尔范畴平衡性即得 $\gamma$ 为同构。 $\blacksquare$

细心的读者或许已经感叹：在阿贝尔范畴里做无元素图追踪虽然无比优雅，却也颇费周章；能否直接把抽象阿贝尔范畴里的对象当作“有元素的模”来做图追踪呢？以下经典嵌入定理给出了肯定回答。

> [!IMPORTANT] 定理 10.15（Freyd–Mitchell 嵌入定理）
> 对任意**小**阿贝尔范畴 $\mathcal{A}$，存在一个带单位元结合环 $R$（未必交换）以及一个**正合、满忠实**的嵌入函子
>
> $$
> E : \mathcal{A} \hookrightarrow \mathbf{Mod}_R,
> $$
>
>   它将 $\mathcal{A}$ 嵌入为左 $R$-模范畴 $\mathbf{Mod}_R$ 的一个满子范畴，且精确保持核、余核与一切正合列。

> [!NOTE] Freyd–Mitchell 嵌入定理的深层意涵
> 由于任何有限图追踪只涉及有限个对象与态射，总可将其放入某个小阿贝尔满子范畴中，故 Freyd–Mitchell 定理确实允许我们将蛇引理、五引理等有限图性质直接退化到 $R$-模上用元素追踪证明。然而，Peter Johnstone 曾提出过一句耐人寻味的著名反诘：
>   *“人们常将 Freyd–Mitchell 嵌入定理误解为‘要证明阿贝尔范畴的定理，不妨直接假定它是模范畴’；但我相信它真正的启示恰恰相反：‘**要证明模范畴的定理，不妨直接在一般阿贝尔范畴中工作**’——嵌入定理保证你的证明在该一般性下成立，而忘掉模的显式元素结构，恰恰能迫使你聚焦于问题的本质。”*
>   此外，该定理还有两处极微妙的技术前提值得谨记：其一，定理要求 $\mathcal{A}$ 是**小**范畴（对大阿贝尔范畴，例如稳定同伦范畴所嵌入的“Freyd 范畴”，甚至不存在任何向 $\mathbf{Set}$ 的忠实嵌入）；其二，若只要求正合嵌入到 $\mathbf{Ab}$（而不必满），则存在无需选择公理且典范自然的嵌入构造。

## 10.4 正合函子、链复形与导出函子初探

在阿贝尔范畴之间，并非所有加性函子都保持短正合列；恰恰是“破坏正合性的程度”，催生了整个现代同调代数——导出函子（derived functors）的诞生。

> [!NOTE] 定义 10.16（左正合、右正合与正合函子）
> 设 $F : \mathcal{A} \to \mathcal{B}$ 是阿贝尔范畴之间的加性函子。对任意短正合列 $0 \to A \to B \to C \to 0$：
>
> - 若 $0 \to F(A) \to F(B) \to F(C)$ 总正合，称 $F$ 为**左正合（left exact）**的（等价地，$F$ 保持有限极限）；
> - 若 $F(A) \to F(B) \to F(C) \to 0$ 总正合，称 $F$ 为**右正合（right exact）**的（等价地，$F$ 保持有限余极限）；
> - 若 $0 \to F(A) \to F(B) \to F(C) \to 0$ 总正合，称 $F$ 为**正合（exact）**的。

立即结合第 6 章的 RAPL 定理（右伴随保持极限，左伴随保持余极限），我们获得一条横扫整个代数学的超级推论：**在阿贝尔范畴间的任意伴随对 $L \dashv R$ 中，左伴随 $L$ 自动右正合，右伴随 $R$ 自动左正合**！例如在交换环 $R$ 上，张量–$\operatorname{Hom}$ 伴随 $(M \otimes_R -) \dashv \operatorname{Hom}_R(M, -)$ 立刻证明：

- 张量函子 $M \otimes_R -$ 是**右正合**的（一般不左正合：用 $\mathbb{Z}/2\mathbb{Z} \otimes_\mathbb{Z} -$ 作用在 $0 \to \mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$ 上，首映射变为零映射 $\mathbb{Z}/2\mathbb{Z} \xrightarrow{0} \mathbb{Z}/2\mathbb{Z}$）；
- 协变 $\operatorname{Hom}$ 函子 $\operatorname{Hom}_R(M, -)$ 与逆变函子 $\operatorname{Hom}_R(-, N) : \mathbf{Mod}_R^{\mathrm{op}} \to \mathbf{Ab}$ 都是**左正合**的（一般不右正合）。

为了系统追踪这类正合性缺口，我们把复形本身组织成新的阿贝尔范畴。

> [!NOTE] 定义 10.17（链复形、同调与链同伦）
> 阿贝尔范畴 $\mathcal{A}$ 中的**链复形（chain complex）** $(A_\bullet, d)$ 是一族对象 $\{A_n\}_{n \in \mathbb{Z}}$ 连同边界态射 $d_n : A_n \to A_{n-1}$，满足 $d_{n-1} \circ d_n = 0$。链复形间的**链映射** $f : A_\bullet \to B_\bullet$ 是一族满足 $d_n^B \circ f_n = f_{n-1} \circ d_n^A$ 的态射，由此构成的新范畴 $\mathbf{Ch}(\mathcal{A})$ 依然是阿贝尔范畴（核、余核与正合性均逐度计算）。
>
> - $A_\bullet$ 的第 $n$ **同调对象**定义为 $H_n(A_\bullet) = \operatorname{ker}(d_n)/\operatorname{im}(d_{n+1})$（对偶地，上链复形 $d^n : A^n \to A^{n+1}$ 定义上同调 $H^n(A^\bullet) = \operatorname{ker}(d^n)/\operatorname{im}(d^{n-1})$）。每个 $H_n : \mathbf{Ch}(\mathcal{A}) \to \mathcal{A}$ 都是加性函子。
> - 若链映射 $f : A_\bullet \to B_\bullet$ 在所有次数上都诱导同构 $H_n(f) : H_n(A_\bullet) \xrightarrow{\cong} H_n(B_\bullet)$，称 $f$ 为**拟同构（quasi-isomorphism）**。
> - 若存在一族态射 $h_n : A_n \to B_{n+1}$ 满足 $f_n - g_n = d_{n+1}^B \circ h_n + h_{n-1} \circ d_n^A$，称 $f$ 与 $g$ **链同伦（chain homotopic）**，此时必有 $H_n(f) = H_n(g)$。

> [!IMPORTANT] 定理 10.18（同调长正合列）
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

  $B_\bullet, C_\bullet$ 亦然。因此直接对该图应用蛇引理（定理 10.13），其六项正合列恰好拼接成上述同调长正合列！ $\blacksquare$

现在我们终于可以回答“如何修复左/右正合函子所丢失的正合性”。关键在于先寻找那些“不会引发障碍”的良性对象。

> [!NOTE] 定义 10.19（投射对象、内射对象与分解）
> 设 $\mathcal{A}$ 为阿贝尔范畴。
>
> - 称对象 $P \in \operatorname{Ob}(\mathcal{A})$ 为**投射对象（projective object）**，如果对任意满态射 $e : M \twoheadrightarrow N$ 与态射 $f : P \to N$，都存在提升 $\tilde{f} : P \to M$ 使 $e \circ \tilde{f} = f$。等价地，$\operatorname{Hom}_{\mathcal{A}}(P, -)$ 是正合函子，或每个形如 $0 \to A \to B \to P \to 0$ 的短正合列都分裂。
> - 对偶地，称 $I \in \operatorname{Ob}(\mathcal{A})$ 为**内射对象（injective object）**，如果 $\operatorname{Hom}_{\mathcal{A}}(-, I)$ 正合（对任意单态射 $A \hookrightarrow B$，态射 $A \to I$ 总可延拓至 $B \to I$）。
> - 若对每个对象 $M$ 都存在满态射 $P \twoheadrightarrow M$（其中 $P$ 投射），称 $\mathcal{A}$ **有足够多投射对象**。反复取核并覆盖，便得到 $M$ 的**投射分解（projective resolution）**——正合列 $\cdots \to P_2 \to P_1 \to P_0 \to M \to 0$（对偶地，由足够多内射对象可构造**内射分解** $0 \to M \to I^0 \to I^1 \to \cdots$）。

在 $\mathbf{Mod}_R$ 中，所有自由模都是投射模，而一般投射模恰好是自由模的直和项，例如 $\mathbb{Z}/3\mathbb{Z}$ 是非自由的投射 $\mathbb{Z}/6\mathbb{Z}$-模；而 $\mathbb{Z}/2\mathbb{Z}$ 作为 $\mathbb{Z}$-模拥有有限投射分解 $0 \to \mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$，作为 $\mathbb{Z}/4\mathbb{Z}$-模则只有无穷周期投射分解 $\cdots \xrightarrow{\cdot 2} \mathbb{Z}/4\mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z}/4\mathbb{Z} \to \mathbb{Z}/2\mathbb{Z} \to 0$。

> [!NOTE] 定义 10.20（左导出函子 $\operatorname{Tor}$ 与右导出函子 $\operatorname{Ext}$）
> 1. 设 $F : \mathcal{A} \to \mathcal{B}$ 是右正合加性函子，且 $\mathcal{A}$ 有足够多投射对象。任取 $M$ 的投射分解 $P_\bullet \to M \to 0$，去掉 $M$ 后作用 $F$ 得链复形 $F(P_\bullet)$，定义 $F$ 的第 $i$ **左导出函子**为 $L_i F(M) = H_i(F(P_\bullet))$（由比较定理，它在链同伦意义下唯一，不依赖 $P_\bullet$ 的选取；且 $L_0 F \cong F$）。取 $F = M \otimes_R -$，即得**挠积函子** $\operatorname{Tor}_i^R(M, N) = L_i(M \otimes_R -)(N)$。
> 2. 对偶地，对左正合函子 $G : \mathcal{A} \to \mathcal{B}$，取内射分解 $0 \to N \to I^\bullet$，定义第 $i$ **右导出函子** $R^i G(N) = H^i(G(I^\bullet))$。取 $G = \operatorname{Hom}_R(M, -)$（或对第一变元取投射分解后作用 $\operatorname{Hom}_R(-, N)$），即得**扩张函子** $\operatorname{Ext}_R^i(M, N)$。特别地，$\operatorname{Ext}_{\mathcal{A}}^1(B, A)$ 在**Baer 和**下典范同构于 $B$ 被 $A$ 的短正合扩张等价类群。

由马蹄引理与同调长正合列，任意短正合列 $0 \to A \to B \to C \to 0$ 都会通过右导出函子诱导出经典长正合列

$$
0 \to G(A) \to G(B) \to G(C) \xrightarrow{\;\delta\;} R^1 G(A) \to R^1 G(B) \to R^1 G(C) \to R^2 G(A) \to \cdots
$$

（构成 Grothendieck 意义下的**泛 $\delta$-函子**）；对左导出函子 $L_i F$ 亦然。

#### 例 10.21（为什么 $\operatorname{Tor}$ 叫“挠（Torsion）”？）

  设 $R$ 为交换环，$x \in R$ 不是零因子。则 $0 \to R \xrightarrow{\cdot x} R \to R/(x) \to 0$ 是 $R/(x)$ 的投射分解。将其删去 $R/(x)$ 后与任意 $R$-模 $M$ 做张量，利用 $R \otimes_R M \cong M$ 得到复形 $0 \to M \xrightarrow{\cdot x} M \to 0$。立刻算出
  
$$
\operatorname{Tor}_1^R(R/(x), M) \cong \operatorname{ker}(M \xrightarrow{\cdot x} M) = \{m \in M \mid xm = 0\},
$$

  这恰好是 $M$ 中的**$x$-挠子模**！更一般地，对 $R$ 的任意两个理想 $I, J$，把 $R/I \otimes_R -$ 作用到短正合列 $0 \to J \to R \to R/J \to 0$ 上并取 $\operatorname{Tor}$ 长正合列（由于 $R$ 投射故 $\operatorname{Tor}_1^R(R/I, R) = 0$），即得经典公式
  
$$
\operatorname{Tor}_1^R(R/I, R/J) \cong \operatorname{ker}(J/IJ \to R/I) \cong (I \cap J)/IJ.
$$

> **注 10.22（通往现代视界：导出范畴 $D(\mathcal{A})$ 与 Kan 扩张）**：
  Grothendieck 与 Verdier 在 1960 年代意识到一个更彻底的观念革命：既然投射/内射分解只是把对象 $M$ 替换成一个与之**拟同构**的复形，为何不直接把 $\mathbf{Ch}(\mathcal{A})$ 中所有拟同构形式上“求逆”（范畴局部化）？这样得到的**导出范畴（derived category）** $D(\mathcal{A})$ 不再是阿贝尔范畴，而是一个**三角范畴（triangulated category）**（其中的基本结构是平移函子 $[1]$ 与特异三角形 $A \to B \to C \to A[1]$，它把短正合列与连接态射统一打包）。更令人拍案叫绝的是，正如第 8 章所揭示的那样：全左导出函子 $\mathbb{L}F : D(\mathcal{A}) \to D(\mathcal{B})$ 在本质上正是沿着局部化函子的**右 Kan 扩张**，全右导出函子 $\mathbb{R}G$ 则是**左 Kan 扩张**——同调代数由此彻底汇入了范畴论大一统的主干！

——

#### 代码与类型镜像：加性结构、线性映射与有限链复形同调的计算实现

尽管编程语言中的通用类型范畴 $\mathbf{Hask}$ 并非加性范畴，但我们完全可以在其中精确建模**有限维向量空间范畴 $\mathbf{FdVect}_\mathbb{Q}$ 及其链复形 $\mathbf{Ch}(\mathbf{FdVect}_\mathbb{Q})$**：对象是维度 $n$，态射是矩阵，直和是块对角矩阵，而同调维数（Betti 数 $b_k = \dim H_k = \dim\operatorname{ker}(d_k) - \dim\operatorname{im}(d_{k+1})$）可通过有理数域上的高斯消元秩公式精确计算，从而真正用程序“数出”几何形状在各维度的空洞个数！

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
// 则 Betti 数变为 [1, 0, 0] —— 空洞被填平!
```

——

## 本章习题

1. **10.1** **[基础]**  **阿贝尔范畴中的单/满态射与平衡性**：在任意阿贝尔范畴 $\mathcal{A}$ 中，直接利用预加性与核/余核定义证明：（1）$f : A \to B$ 为单态射，当且仅当对一切 $g : Z \to A$，只要 $f \circ g = 0$ 就有 $g = 0$；（2）若 $f$ 既是单态射又是满态射，则 $f$ 为同构。
2. **10.2** **[基础]**  **短五引理（Short Five Lemma）**：设阿贝尔范畴中有如下两行均为短正合列的交换图：
  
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
3. **10.3** **[进阶]**  **为什么群范畴 $\mathbf{Grp}$ 不是阿贝尔范畴？** 证明：（1）$\mathbf{Grp}$ 中存在零对象、所有核与余核（提示：态射 $f : G \to H$ 的余核是 $H$ 商去 $f(G)$ 在 $H$ 中生成的正规闭包）；（2）在 $\mathbf{Grp}$ 中并非每个单态射都是某个群同态的核（提示：考察非正规子群的嵌入 $S_2 \hookrightarrow S_3$）。
4. **10.4** **[进阶]**  **显式计算 $\operatorname{Tor}$ 与 $\operatorname{Ext}$**：对正整数 $m, n$，利用 $\mathbb{Z}/m\mathbb{Z}$ 在 $\mathbb{Z}$ 上的投射分解 $0 \to \mathbb{Z} \xrightarrow{\cdot m} \mathbb{Z} \to \mathbb{Z}/m\mathbb{Z} \to 0$，计算所有次数 $i \ge 0$ 的 $\operatorname{Tor}_i^\mathbb{Z}(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z})$ 与 $\operatorname{Ext}_\mathbb{Z}^i(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z})$，并验证当 $i \ge 2$ 时两者皆为零。
5. **10.5** **[挑战]**  **同调长正合列证明的完整细节**：在定理 10.18 的证明中，给出短正合列 $0 \to A_\bullet \to B_\bullet \to C_\bullet \to 0$ 后，请严格证明辅助图中的上下两行 $A_n/\operatorname{im}(d_{n+1}^A) \to B_n/\operatorname{im}(d_{n+1}^B) \to C_n/\operatorname{im}(d_{n+1}^C) \to 0$ 与 $0 \to \operatorname{ker}(d_{n-1}^A) \to \operatorname{ker}(d_{n-1}^B) \to \operatorname{ker}(d_{n-1}^C)$ 都是正合列，从而使蛇引理的适用前提完全闭合。
6. **10.6** **[编程]**  **编程验证二维球面的同调（$S^2$）**：基于本章代码镜像中的 Haskell 或 TypeScript 链复形结构，构造空心四面体表面（4 个顶点、6 条定向边、4 个定向三角形面）的边界矩阵 $d_1, d_2$，编程验证 $d_1 \circ d_2 = 0$，并计算其 Betti 数 $(b_0, b_1, b_2)$，确认输出为 $(1, 0, 1)$（对应 1 个连通分支、0 个一维环洞、1 个二维空腔）。
