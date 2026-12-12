# 第 16 章 Grothendieck 纤维化、索引范畴与依值类型论

> [!TIP] 从“参数化结构”到“依赖的几何”
> 在前十五章里，我们探讨的对象大多栖居在某个固定的范畴之中。但无论是在现代数学还是在计算机科学里，最迷人的结构往往并非孤立存在，而是**随某个底层参数动态变化**的：
>
> - **代数**：随着交换环沿环同态 $f : R \to S$ 变化，每个环 $R$ 上都挂着一整个模范畴 $\mathbf{Mod}_R$；既可以把 $S$-模沿 $f$ 限制为 $R$-模，也可以通过张量积 $S \otimes_R -$ 把 $R$-模扩张为 $S$-模。
> - **几何与拓扑**：光滑流形 $M$ 上的向量丛 $E \to M$ 随底点 $x \in M$ 变化纤维向量空间 $E_x$，且光滑映射 $g : N \to M$ 可将丛拉回为 $N$ 上的向量丛 $g^*E$。
> - **逻辑**：一阶谓词 $\varphi(x)$ 依赖于自由变元的语境 $\Gamma$（如 $x : \mathbb{R} \vdash x^2 > 1$），代换操作把 $\Gamma$ 中的公式拉回到新语境 $\Delta$。
> - **编程与类型论**：长度索引向量 `Vec n a` 依赖于自然数项 `n : Nat`，类型本身不再与值割裂，而是随着底层的**值**变化。
>
>
>   面对“随底范畴 $\mathcal{B}$ 变化的一族范畴”，数学家和类型论学家天然拥有两种对偶视角：其一是**索引视角**，为每个底对象 $I \in \mathcal{B}$ 指定纤维范畴 $\Phi(I)$，为每个底态射 $u : I \to J$ 指定重索引函子 $u^* : \Phi(J) \to \Phi(I)$；其二是**纤维化视角**，将所有纤维粘合成总范畴 $\mathcal{E}$ 与投影 $p : \mathcal{E} \to \mathcal{B}$，用**笛卡尔态射**刻画纯粹的拉回。Grothendieck 在 *SGA 1* 中证明两者 2-等价；Lawvere 将之推向一阶逻辑，发现量词不过是重索引的伴随 $\exists_f \dashv f^* \dashv \forall_f$；而 Martin-Löf 依值类型论与局部笛卡尔闭范畴（LCCC）则把这套机器升级为 $\Sigma_f \dashv f^* \dashv \Pi_f$，铸就了 Lean 4、Coq 与 Agda 等证明助手的数学基石。

## 16.1 笛卡尔态射与 Grothendieck 纤维化

设 $p : \mathcal{E} \to \mathcal{B}$ 是任意函子，称 $\mathcal{E}$ 为**总范畴**，$\mathcal{B}$ 为**底范畴**。若 $p(X) = I$，称对象 $X \in \operatorname{Ob}(\mathcal{E})$ 位于 $I$ **之上**；若 $p(f) = u : I \to J$，称态射 $f : X \to Y$ 位于 $u$ 之上。当 $p(f) = \mathrm{id}_I$ 时称 $f$ 为**竖直态射（vertical morphism）**；所有位于 $I$ 之上的对象与竖直态射构成 $I$ 处的**纤维范畴（fiber category）**，记作 $\mathcal{E}_I = p^{-1}(I)$。

在纤维丛直觉中，一般态射同时在底空间与纤维内部移动，而“拉回映射”则是**纯粹沿底态射平移、在纤维方向不掺杂额外信息**的态射——这正是笛卡尔态射的泛性质。

> [!NOTE] 定义 16.1（笛卡尔态射、Grothendieck 纤维化与分裂）
> 设 $p : \mathcal{E} \to \mathcal{B}$ 为函子。
>
> 1. 称位于 $u = p(f) : I \to J$ 之上的态射 $f : X \to Y$ 为**（强）笛卡尔态射（Cartesian morphism）**，如果对任意 $Z \in \mathcal{E}$、任意位于 $w = p(g) : K \to J$ 之上的态射 $g : Z \to Y$ 及满足 $u \circ v = w$ 的底态射 $v : K \to I$，存在**唯一**位于 $v$ 之上的态射 $h : Z \to X$ 使 $f \circ h = g$：
>
> ```mermaid
flowchart LR
    n0_0["Z"]
    n1_0["X"]
    n1_1["Y"]
    n2_0["K"]
    n3_0["I"]
    n3_1["J"]
    n0_0 -->|"g"| n1_1
    n0_0 -.->|"∃!  h"| n1_0
    n1_0 -->|"f"| n1_1
    n2_0 -->|"w"| n3_1
    n2_0 -->|"v"| n3_0
    n3_0 -->|"u"| n3_1
```
>
>     此时也称 $f$ 是 $u$ 在 $Y$ 处的**笛卡尔提升（Cartesian lift）**。
> 2. 称 $p : \mathcal{E} \to \mathcal{B}$ 为**Grothendieck 纤维化（fibration）**，如果对每个 $Y \in \operatorname{Ob}(\mathcal{E})$ 与每个底态射 $u : I \to p(Y)$，都存在 $u$ 在 $Y$ 处的笛卡尔提升。
> 3. 为每对 $(u : I \to p(Y), Y)$ 选定一个笛卡尔提升 $\tilde{u}_Y : u^*(Y) \to Y$ 称为**劈裂（cleavage）**，配备劈裂的纤维化称为**带劈裂纤维化（cloven fibration）**。若该劈裂严格保持恒等与复合，即
>
> $$
> \widetilde{\mathrm{id}_{p(Y)}}_Y = \mathrm{id}_Y, \qquad
>       \widetilde{v \circ u}_Y = \tilde{v}_Y \circ \tilde{u}_{v^*(Y)},
> $$
>
>     则称其为**分裂纤维化（split fibration）**。
> 4. 对偶地，若 $p^{\mathrm{op}} : \mathcal{E}^{\mathrm{op}} \to \mathcal{B}^{\mathrm{op}}$ 是纤维化（每个 $u : p(X) \to J$ 存在**余笛卡尔提升** $X \to u_!(X)$），则称 $p$ 为**余纤维化（opfibration）**；若 $p$ 既是纤维化又是余纤维化，则称为**双纤维化（bifibration）**。

> [!IMPORTANT] 命题 16.2（笛卡尔态射的基本性质）
> 设 $p : \mathcal{E} \to \mathcal{B}$ 为任意函子，则：
>
> 1. **唯一性**：若 $f : X \to Y$ 与 $f' : X' \to Y$ 都是 $u : I \to J$ 在 $Y$ 处的笛卡尔提升，则存在唯一竖直同构 $\theta : X \xrightarrow{\cong} X'$ 使 $f' \circ \theta = f$。
> 2. **同构皆笛卡尔**：$\mathcal{E}$ 中的每个同构都是笛卡尔态射。
> 3. **复合封闭与左消去**：若 $f : X \to Y$ 与 $g : Y \to Z$ 皆为笛卡尔态射，则 $g \circ f$ 也是笛卡尔态射；反之若 $g \circ f$ 与 $g$ 皆为笛卡尔态射，则 $f$ 亦为笛卡尔态射。

**证明.** (1) 因 $p(f) = u = u \circ \mathrm{id}_I$ 且 $f'$ 笛卡尔，存在唯一竖直态射 $\theta : X \to X'$ 使 $f' \circ \theta = f$；对称得唯一竖直 $\theta' : X' \to X$ 使 $f \circ \theta' = f'$。于是 $f \circ (\theta' \circ \theta) = f = f \circ \mathrm{id}_X$，由 $f$ 的唯一性得 $\theta' \circ \theta = \mathrm{id}_X$，同理 $\theta \circ \theta' = \mathrm{id}_{X'}$。

  (2) 设 $f : X \xrightarrow{\cong} Y$ 位于 $u = p(f)$ 之上。对任意 $g : Z \to Y$ 与满足 $u \circ v = p(g)$ 的 $v$，唯一满足 $f \circ h = g$ 的态射为 $h = f^{-1} \circ g$，且 $p(h) = u^{-1} \circ (u \circ v) = v$，故 $f$ 笛卡尔。

  (3) 设 $p(f) = u : I \to J$，$p(g) = v : J \to K$。先证复合：任给 $k : W \to Z$ 及 $w : p(W) \to I$ 使 $(v \circ u) \circ w = p(k)$。记 $w' = u \circ w$，由 $g$ 笛卡尔得唯一位于 $w'$ 之上的 $h_1 : W \to Y$ 使 $g \circ h_1 = k$；再由 $f$ 笛卡尔得唯一位于 $w$ 之上的 $h : W \to X$ 使 $f \circ h = h_1$，从而 $(g \circ f) \circ h = k$。若另有 $\tilde{h}$ 位于 $w$ 之上满足 $(g \circ f) \circ \tilde{h} = k$，则 $f \circ \tilde{h}$ 位于 $w'$ 之上且 $g \circ (f \circ \tilde{h}) = k$，依次由 $g$ 与 $f$ 的唯一性即得 $\tilde{h} = h$。

  再证左消去：设 $g \circ f$ 与 $g$ 皆笛卡尔。任给 $k : W \to Y$ 及 $w : p(W) \to I$ 使 $u \circ w = p(k)$，则 $g \circ k$ 位于 $(v \circ u) \circ w$ 之上；由 $g \circ f$ 笛卡尔得唯一位于 $w$ 之上的 $h : W \to X$ 使 $(g \circ f) \circ h = g \circ k$。因 $f \circ h$ 与 $k$ 皆位于 $p(k)$ 之上且经 $g$ 复合相等，由 $g$ 笛卡尔的唯一性知 $f \circ h = k$；其唯一性亦直接由 $g \circ f$ 保证。 $\blacksquare$

> [!IMPORTANT] 命题 16.3（余域纤维化与拉回的等价刻画）
> 设 $\mathcal{C}^{\to}$ 为 $\mathcal{C}$ 的箭头范畴（对象为态射 $\alpha : A \to I$，态射 $(h, u) : \alpha \to \beta$ 为交换方块 $\beta \circ h = u \circ \alpha$），余域函子 $\operatorname{cod} : \mathcal{C}^{\to} \to \mathcal{C}$ 将 $\alpha : A \to I$ 映至 $I$，将 $(h, u)$ 映至 $u$。则：
>
> 1. 态射 $(h, u) : \alpha \to \beta$ 是 $\operatorname{cod}$-笛卡尔态射，**当且仅当**对应交换方块在 $\mathcal{C}$ 中是**拉回方块**。
> 2. $\operatorname{cod} : \mathcal{C}^{\to} \to \mathcal{C}$ 是 Grothendieck 纤维化，**当且仅当** $\mathcal{C}$ 具有所有拉回。

**证明.** 考察交换方块 $(h, u) : (\alpha : A \to I) \to (\beta : B \to J)$：
  
```mermaid
flowchart LR
    n0_0["C"]
    n1_0["K"]
    n1_1["A"]
    n1_2["B"]
    n2_1["I"]
    n2_2["J"]
    n0_0 -.->|"∃!  k"| n1_1
    n0_0 -->|"γ"| n1_0
    n0_0 -->|"g"| n1_2
    n1_0 -->|"v"| n2_1
    n1_1 -->|"h"| n1_2
    n1_1 -->|"α"| n2_1
    n1_2 -->|"β"| n2_2
    n2_1 -->|"u"| n2_2
```

  若该方块是拉回，任给 $\gamma : C \to K$、$(g, w) : \gamma \to \beta$ 与满足 $u \circ v = w$ 的 $v : K \to I$，有 $\beta \circ g = w \circ \gamma = u \circ (v \circ \gamma)$。由拉回泛性质存在唯一 $k : C \to A$ 使 $h \circ k = g$ 且 $\alpha \circ k = v \circ \gamma$，即 $(k, v) : \gamma \to \alpha$ 是唯一位于 $v$ 之上使 $(h, u) \circ (k, v) = (g, w)$ 的态射，故 $(h, u)$ 笛卡尔。

  反之设 $(h, u)$ 笛卡尔。对任意锥 $g : C \to B$、$v : C \to I$ 满足 $\beta \circ g = u \circ v$，将 $C$ 视作 $\mathcal{C}^{\to}$ 中对象 $\mathrm{id}_C : C \to C$，则 $(g, u \circ v) : \mathrm{id}_C \to \beta$ 是 $\mathcal{C}^{\to}$ 中态射。由 $(h, u)$ 的笛卡尔性得唯一 $(k, v) : \mathrm{id}_C \to \alpha$ 使 $(h, u) \circ (k, v) = (g, u \circ v)$，恰即存在唯一 $k : C \to A$ 满足 $\alpha \circ k = v$ 与 $h \circ k = g$，故方块为拉回。(2) 随之即得。 $\blacksquare$

注意 $\operatorname{cod}$ 在 $I$ 处的纤维正是切片范畴 $\mathcal{C}/I$，且无论 $\mathcal{C}$ 是否有拉回，$\operatorname{cod}$ **总是余纤维化**（前推为后复合 $u_!(\alpha) = u \circ \alpha$）。因此当 $\mathcal{C}$ 有所有拉回时，$\operatorname{cod}$ 为双纤维化且满足 $u_! \dashv u^*$。

#### 例 16.4（族纤维化 $\mathrm{Fam}(\mathcal{C}) \to \mathbf{Set}$）

  定义族范畴 $\mathrm{Fam}(\mathcal{C})$：对象为 $(I, (X_i)_{i \in I})$（$I \in \mathbf{Set}$，$X_i \in \mathcal{C}$）；态射 $(u, (\varphi_i)) : (I, (X_i)) \to (J, (Y_j))$ 由函数 $u : I \to J$ 与态射族 $\varphi_i : X_i \to Y_{u(i)}$ 组成。遗忘投影 $p : \mathrm{Fam}(\mathcal{C}) \to \mathbf{Set}$ 具有严格分裂重索引 $u^*(Y_j)_{j \in J} := (Y_{u(i)})_{i \in I}$，故为**分裂纤维化**。

#### 例 16.5（变环上的模范畴：双纤维化与标量变换）

  构造总范畴 $\mathbf{Mod}$：对象为 $(R, M)$（$R \in \mathbf{CRing}$，$M \in \mathbf{Mod}_R$）；态射 $(\varphi, \psi) : (R, M) \to (S, N)$ 由环同态 $\varphi : R \to S$ 与 $R$-线性映射 $\psi : M \to \varphi^*(N)$ 组成（经张量-Hom 伴随一一对应于 $S$-线性映射 $\tilde{\psi} : S \otimes_R M \to N$）。考察投影 $p : \mathbf{Mod} \to \mathbf{CRing}$（纤维为 $\mathbf{Mod}_R$）：
  
- **笛卡尔提升（限制标量）**：$(\varphi, \mathrm{id}_{\varphi^*N}) : (R, \varphi^*(N)) \to (S, N)$ 是笛卡尔态射，重索引即 $\varphi^* : \mathbf{Mod}_S \to \mathbf{Mod}_R$；
- **余笛卡尔提升（标量扩张/基变换）**：$(\varphi, \eta_M) : (R, M) \to (S, S \otimes_R M)$（$\eta_M(m) = 1 \otimes m$）是余笛卡尔态射，前推即 $\varphi_! = S \otimes_R - : \mathbf{Mod}_R \to \mathbf{Mod}_S$。

  因此 $p : \mathbf{Mod} \to \mathbf{CRing}$ 是**双纤维化**且 $\varphi_! \dashv \varphi^*$。在代数几何中取对偶底范畴 $\mathbf{Aff} = \mathbf{CRing}^{\mathrm{op}}$（将 $\varphi : R \to S$ 视为仿射概形映射 $\operatorname{Spec} S \to \operatorname{Spec} R$），对偶投影 $p^{\mathrm{op}} : \mathbf{Mod}^{\mathrm{op}} \to \mathbf{CRing}^{\mathrm{op}}$ 同样是双纤维化，而基变换 $S \otimes_R -$ 则呈现为几何上的拉回（注意 $p^{\mathrm{op}}$ 在 $\operatorname{Spec} R$ 处的纤维为 $\mathbf{Mod}_R^{\mathrm{op}}$；代数几何中的拟凝聚层纤维化 $\mathbf{QCoh} \to \mathbf{Aff}$ 改取逐纤维对偶 $\mathbf{Mod}_R$，因 $S \otimes_R -$ 具右伴随 $\varphi_*$ 而一般无左伴随，它是纤维化而非双纤维化）。

#### 例 16.6（子对象纤维化与离散纤维化）

  (1) 当 $\mathcal{C}$ 有拉回时，将 $\operatorname{cod}$ 限制到单态射同构类构成**子对象纤维化** $\operatorname{Sub}(\mathcal{C}) \to \mathcal{C}$；其纤维 $\operatorname{Sub}(I)$ 皆为偏序集（**偏序纤维化**）。(2) 若纤维化的所有纤维 $\mathcal{E}_I$ 皆为离散范畴，则称为**离散纤维化**；此时每个提升在对象上严格唯一，且一切态射皆笛卡尔——这正是第 4 章预层元素范畴 $\int F \to \mathcal{B}$ 的本质！

## 16.2 索引范畴与 Grothendieck 构造

给定带劈裂纤维化 $p : \mathcal{E} \to \mathcal{B}$，每个底态射 $u : I \to J$ 诱导重索引函子 $u^* : \mathcal{E}_J \to \mathcal{E}_I$，但由命题 16.2，$(v \circ u)^*$ 与 $u^* \circ v^*$ 通常仅差一个典范竖直自然同构。这引出了索引范畴（伪函子）的精确定义。

> [!NOTE] 定义 16.7（索引范畴（伪函子））
> 底范畴 $\mathcal{B}$ 上的**索引范畴**是一个**伪函子（pseudofunctor）** $\Phi : \mathcal{B}^{\mathrm{op}} \to \mathbf{Cat}$：对每个 $I \in \mathcal{B}$ 指定范畴 $\Phi(I)$，对每个 $u : I \to J$ 指定函子 $u^* = \Phi(u) : \Phi(J) \to \Phi(I)$，并配备相干自然同构
>
> $$
> \iota_I : \mathrm{id}_{\Phi(I)} \xrightarrow{\;\cong\;} \mathrm{id}_I^*, \qquad
>     \gamma_{u,v} : u^* \circ v^* \xrightarrow{\;\cong\;} (v \circ u)^*,
> $$
>
>   对任意 $I \xrightarrow{u} J \xrightarrow{v} K \xrightarrow{w} L$ 满足单位与结合相干律：
>
> $$
> \begin{aligned}
> \gamma_{u, \mathrm{id}_J} \circ (u^* \iota_J) &= \mathrm{id}_{u^*} = \gamma_{\mathrm{id}_I, u} \circ (\iota_I u^*), \\
>     \gamma_{u, w \circ v} \circ (u^* \gamma_{v, w}) &= \gamma_{v \circ u, w} \circ (\gamma_{u, v} w^*).
> \end{aligned}
> $$
>
>   当所有 $\iota_I, \gamma_{u,v}$ 皆为恒等变换时，称 $\Phi$ 为**严格索引范畴**。

> [!NOTE] 定义 16.8（Grothendieck 构造）
> 设 $\Phi : \mathcal{B}^{\mathrm{op}} \to \mathbf{Cat}$ 为伪函子。其**Grothendieck 构造**为范畴 $\int_{\mathcal{B}} \Phi$ 连同投影 $\pi_\Phi : \int_{\mathcal{B}} \Phi \to \mathcal{B}$：
>
> - **对象**：对偶 $(I, X)$，其中 $I \in \operatorname{Ob}(\mathcal{B})$，$X \in \operatorname{Ob}(\Phi(I))$；
> - **态射**：$(u, \alpha) : (I, X) \to (J, Y)$，其中 $u : I \to J$，$\alpha : X \to u^*(Y)$ 为 $\Phi(I)$ 中态射；
> - **恒等与复合**：$\mathrm{id}_{(I, X)} := (\mathrm{id}_I, \iota_{I, X})$；对 $(I, X) \xrightarrow{(u, \alpha)} (J, Y) \xrightarrow{(v, \beta)} (K, Z)$，定义
>
> $$
> (v, \beta) \circ (u, \alpha) := \bigl(v \circ u,\; \gamma_{u,v,Z} \circ u^*(\beta) \circ \alpha\bigr);
> $$
> - **投影**：$\pi_\Phi(I, X) = I$，$\pi_\Phi(u, \alpha) = u$。

记 $\mathbf{Fib}(\mathcal{B})$ 为 $\mathcal{B}$ 上 Grothendieck 纤维化、笛卡尔函子（$p' \circ F = p$ 且保笛卡尔态射）与竖直自然变换构成的 2-范畴，$\mathbf{PsFun}(\mathcal{B}^{\mathrm{op}}, \mathbf{Cat})$ 为伪函子构成的 2-范畴。

> [!IMPORTANT] 定理 16.9（Grothendieck 纤维化等价定理）
> Grothendieck 构造诱导 2-范畴等价：
>
> $$
> \mathbf{Fib}(\mathcal{B}) \;\simeq\; \mathbf{PsFun}(\mathcal{B}^{\mathrm{op}}, \mathbf{Cat}).
> $$
>
>   更具体地，态射 $(u, \alpha) : (I, X) \to (J, Y)$ 是 $\pi_\Phi$-笛卡尔态射，**当且仅当** $\alpha : X \to u^*(Y)$ 是 $\Phi(I)$ 中的同构。

**证明.** **第一步（笛卡尔刻画）**：若 $\alpha : X \xrightarrow{\cong} u^*(Y)$ 同构，任给 $(w, \delta) : (K, Z) \to (J, Y)$ 与满足 $u \circ v = w$ 的 $v : K \to I$，方程 $(u, \alpha) \circ (v, \beta) = (w, \delta)$ 等价于 $\gamma_{v, u, Y} \circ v^*(\alpha) \circ \beta = \delta$。因 $\gamma_{v, u, Y}$ 与 $v^*(\alpha)$ 皆同构，存在唯一解 $\beta = v^*(\alpha)^{-1} \circ \gamma_{v, u, Y}^{-1} \circ \delta$。故 $(u, \alpha)$ 笛卡尔；特别地 $(u, \mathrm{id}_{u^*(Y)})$ 给出笛卡尔提升，$\pi_\Phi$ 是纤维化。

  反之，若 $(u, \alpha)$ 笛卡尔，因 $(u, \mathrm{id}_{u^*(Y)})$ 亦为 $u$ 在 $Y$ 处的笛卡尔提升，由命题 16.2(1) 得唯一竖直同构 $(\mathrm{id}_I, \theta) : (I, X) \xrightarrow{\cong} (I, u^*(Y))$（其中 $\theta : X \to \mathrm{id}_I^*(u^*(Y))$ 因 $(\mathrm{id}_I, \theta)$ 可逆且 $\iota_I, \gamma_{\mathrm{id}_I,\mathrm{id}_I}$ 皆同构而在 $\Phi(I)$ 中同构）满足 $(u, \mathrm{id}_{u^*(Y)}) \circ (\mathrm{id}_I, \theta) = (u, \alpha)$。按复合公式得 $\alpha = \gamma_{\mathrm{id}_I, u, Y} \circ \theta$，故 $\alpha$ 是 $\Phi(I)$ 中的同构。

  **第二步（纤维化转伪函子）**：对纤维化 $p : \mathcal{E} \to \mathcal{B}$ 任取劈裂 $\{\tilde{u}_Y : u^*(Y) \to Y\}$。令 $\Psi_p(I) := \mathcal{E}_I$，由笛卡尔泛性质定义重索引函子 $u^* : \mathcal{E}_J \to \mathcal{E}_I$；利用命题 16.2(1)(3) 比较 $\mathrm{id}_X$ 与 $\widetilde{\mathrm{id}_I}_X$、$\tilde{v}_Z \circ \tilde{u}_{v^*(Z)}$ 与 $\widetilde{v \circ u}_Z$，唯一确定竖直同构 $\iota_I$ 与 $\gamma_{u,v}$，相干律由笛卡尔提升的唯一性自动成立。

  **第三步（往返等价）**：定义 $E : \int_{\mathcal{B}} \Psi_p \to \mathcal{E}$ 为 $E(I, X) := X$，$E(u, \alpha) := \tilde{u}_Y \circ \alpha$。显然 $p \circ E = \pi_{\Psi_p}$ 且 $E$ 对象双射；对任意位于 $u$ 之上的 $g : X \to Y$，由 $\tilde{u}_Y$ 笛卡尔性存在唯一竖直 $\alpha : X \to u^*(Y)$ 使 $\tilde{u}_Y \circ \alpha = g$，故 $E$ 全忠实且恰保笛卡尔态射。反方向 $\Psi_{\pi_\Phi} \simeq \Phi$ 同理得证。 $\blacksquare$

> **注 16.10（纤维化的分裂化定理（Giraud–Bénabou））**：每个纤维化 $p : \mathcal{E} \to \mathcal{B}$ 都等价于一个**分裂纤维化** $\mathcal{E}^{\mathrm{spl}}$（利用 2-范畴米田嵌入：令 $\mathcal{E}^{\mathrm{spl}}_I := \mathbf{Fib}(\mathcal{B})(\mathcal{B}/I, \mathcal{E})$，重索引由预复合严格给出）。这一技巧在依值类型论的严格替换语义中至关重要。

> [!IMPORTANT] 推论 16.11（元素范畴与离散纤维化等价）
> 将 Grothendieck 构造限制到取值于离散范畴的预层 $F : \mathcal{B}^{\mathrm{op}} \to \mathbf{Set} \hookrightarrow \mathbf{Cat}$，$\int_{\mathcal{B}} F$ 恰为第 4 章的**元素范畴**，且诱导范畴等价
>
> $$
> \mathbf{DFib}(\mathcal{B}) \;\simeq\; [\mathcal{B}^{\mathrm{op}}, \mathbf{Set}].
> $$
>
>   在此等价下，可表预层 $\operatorname{Hom}_{\mathcal{B}}(-, I)$ 对应于切片纤维化 $\mathcal{B}/I \to \mathcal{B}$（具终对象 $\mathrm{id}_I$ 的离散纤维化）。

## 16.3 超教义、Beck–Chevalley 条件与一阶逻辑

1969 年，F. William Lawvere 在 *Adjointness in Foundations* 中揭示了一个震撼逻辑学界的事实：**存在量词 $\exists$ 与全称量词 $\forall$ 本质上是变元代换（重索引）函子的左伴随与右伴随！**

在集合范畴中，对函数 $f : I \to J$，逆像映射 $f^{-1} : \mathcal{P}(J) \to \mathcal{P}(I)$ 与直接像 $\exists_f(A) := \{j \mid \exists i \in A,\, f(i)=j\}$ 及全称像 $\forall_f(A) := \{j \mid \forall i,\, f(i)=j \Rightarrow i \in A\}$ 精确满足：

$$
\exists_f(A) \subseteq B \iff A \subseteq f^{-1}(B), \qquad
  f^{-1}(B) \subseteq A \iff B \subseteq \forall_f(A).
$$

当 $f = \pi : \Gamma \times X \to \Gamma$ 为投影时，$\pi^*$ 把公式 $\psi(\gamma)$ 削弱到语境 $(\gamma, x)$，而 $\exists_\pi, \forall_\pi$ 恰是一阶逻辑中的 $\exists x : X$ 与 $\forall x : X$！将其公理化，即得超教义。

> [!NOTE] 定义 16.12（Lawvere 一阶超教义与 Beck–Chevalley 条件）
> 设底范畴 $\mathcal{B}$ 具所有有限极限。一个**（完全）一阶超教义（first-order hyperdoctrine）**是一个偏序纤维化 $p : \mathcal{P} \to \mathcal{B}$（严格索引偏序集 $P : \mathcal{B}^{\mathrm{op}} \to \mathbf{Pos}$），满足：
>
> 1. 每个纤维 $\mathcal{P}_I$ 是**Heyting 代数** $(\top, \bot, \land, \lor, \Rightarrow)$；
> 2. 对每个 $f : I \to J$，重索引 $f^* : \mathcal{P}_J \to \mathcal{P}_I$ 是 Heyting 代数同态，且同时存在左伴随 $\exists_f$ 与右伴随 $\forall_f$：
>
> $$
> \exists_f \;\dashv\; f^* \;\dashv\; \forall_f, \qquad
>       \frac{\exists_f(\varphi) \le \psi}{\varphi \le f^*(\psi)}, \qquad
>       \frac{f^*(\psi) \le \varphi}{\psi \le \forall_f(\varphi)};
> $$
> 3. **Beck–Chevalley 条件**：对 $\mathcal{B}$ 中任意拉回方块
>
> ```mermaid
flowchart LR
    n0_0["I'"]
    n0_1["J'"]
    n1_0["I"]
    n1_1["J"]
    n0_0 -->|"f'"| n0_1
    n0_0 -->|"g'"| n1_0
    n0_1 -->|"g"| n1_1
    n1_0 -->|"f"| n1_1
```
>
>     量词与重索引严格交换：
>
> $$
> \exists_{g'} \circ (f')^* = f^* \circ \exists_g, \qquad
>       \forall_{g'} \circ (f')^* = f^* \circ \forall_g.
> $$

当拉回方块取语境代换 $\sigma : \Delta \to \Gamma$ 与投影 $\pi_\Gamma : \Gamma \times X \to \Gamma$ 时，Beck–Chevalley 条件直译为

$$
\exists x:X.\, \varphi(x, \sigma) \;\equiv\; (\exists x:X.\, \varphi(x, \gamma))[\sigma/\gamma],
$$

即**避免变元捕获的代换与量词可交换**！而另一条著名的一阶逻辑法则，则由伴随与 Heyting 蕴含自动推出：

> [!IMPORTANT] 命题 16.13（Frobenius 互反律）
> 在任意一阶超教义中，对任意 $f : I \to J$、$\varphi \in \mathcal{P}_I$ 与 $\psi \in \mathcal{P}_J$，皆有
>
> $$
> \exists_f\bigl(\varphi \land f^*(\psi)\bigr) \;=\; \exists_f(\varphi) \land \psi.
> $$

**证明.** 对任意 $\chi \in \mathcal{P}_J$，反复运用 $\exists_f \dashv f^*$、Heyting 伴随 $(-\land A) \dashv (A \Rightarrow -)$ 与 $f^*$ 保蕴含性：
  
$$
\begin{aligned}
\exists_f(\varphi \land f^*\psi) \le \chi
    &\iff \varphi \land f^*\psi \le f^*\chi \\
    &\iff \varphi \le f^*\psi \Rightarrow f^*\chi = f^*(\psi \Rightarrow \chi) \\
    &\iff \exists_f(\varphi) \le \psi \Rightarrow \chi
    \iff \exists_f(\varphi) \land \psi \le \chi.
\end{aligned}
$$

  由偏序反对称性（偏序米田引理）立得等式成立。 $\blacksquare$

（注：Frobenius 互反律在有限群诱导表示中的同名伴随对应见卷三·第 3 章。）

更令人拍案叫绝的是，Lawvere 发现连**等词谓词** $x =_X y$ 都无需作为原始公理——它正是对角线 $\Delta_X : X \to X \times X$ 的存在量词！

> [!IMPORTANT] 命题 16.14（Lawvere 等词公式）
> 在完全超教义中，对任意 $X \in \mathcal{B}$，令 $\Delta_X = \langle \mathrm{id}_X, \mathrm{id}_X \rangle : X \to X \times X$，定义等词谓词 $\mathrm{Eq}_X := \exists_{\Delta_X}(\top_X) \in \mathcal{P}_{X \times X}$。则：
>
> 1. **自反性**：$\top_X \le \Delta_X^*(\mathrm{Eq}_X)$；
> 2. **Leibniz 消去与代换律**：对任意 $\varphi \in \mathcal{P}_{X \times X}$，若 $\top_X \le \Delta_X^*(\varphi)$ 则 $\mathrm{Eq}_X \le \varphi$；进而对任意 $\psi \in \mathcal{P}_X$ 均有 $\mathrm{Eq}_X \land \pi_1^*(\psi) \le \pi_2^*(\psi)$。

**证明.** 由 $\exists_{\Delta_X} \dashv \Delta_X^*$，$\exists_{\Delta_X}(\top_X) \le \varphi \iff \top_X \le \Delta_X^*(\varphi)$。取 $\varphi = \mathrm{Eq}_X$ 即得自反性 (1)；取 $\varphi = \pi_1^*(\psi) \Rightarrow \pi_2^*(\psi)$，因 $\pi_1 \circ \Delta_X = \mathrm{id}_X = \pi_2 \circ \Delta_X$ 且 $\Delta_X^*$ 为 Heyting 同态，有 $\Delta_X^*(\varphi) = (\psi \Rightarrow \psi) = \top_X$，故 $\mathrm{Eq}_X \le \pi_1^*(\psi) \Rightarrow \pi_2^*(\psi)$，经 Heyting 转置立得 $\mathrm{Eq}_X \land \pi_1^*(\psi) \le \pi_2^*(\psi)$。 $\blacksquare$

#### 例 16.15（子对象超教义）

在 $\mathbf{Set}$（及第 11 章任意初等拓扑斯 $\mathcal{E}$）中，$\operatorname{Sub}(\mathcal{E}) \to \mathcal{E}$ 是完全一阶超教义。在 $\mathbf{Set}$ 中，$\mathrm{Eq}_X = \exists_{\Delta_X}(X) = \{(x, x) \mid x \in X\}$ 正是对角相等关系！

## 16.4 局部笛卡尔闭范畴与依值类型论（Martin-Löf / CwF）

按 Curry–Howard 同构，把偏序纤维 $\operatorname{Sub}(I)$（忽略不同证明）升级为完整切片范畴 $\mathcal{C}/I$（以纤维态射记录证明项），就从一阶逻辑跨入了 **Martin-Löf 依值类型论**。正如简单类型 $\lambda$-演算（第 9 章）对应笛卡尔闭范畴，依值类型论的几何舞台是“每个切片皆笛卡尔闭”的范畴。

> [!NOTE] 定义 16.16（局部笛卡尔闭范畴（LCCC））
> 称范畴 $\mathcal{C}$ 为**局部笛卡尔闭范畴（LCCC）**，如果对 $\mathcal{C}$ 中每个对象 $I$，其切片范畴 $\mathcal{C}/I$ 都是笛卡尔闭范畴（通常假定 $\mathcal{C}$ 具终对象 $1$，从而自动具有所有有限极限）。

> [!IMPORTANT] 定理 16.17（LCCC 与伴随三元组 $\Sigma_f \dashv f^* \dashv \Pi_f$）
> 设 $\mathcal{C}$ 具有所有有限极限。则 $\mathcal{C}$ 是 LCCC，**当且仅当**对每个态射 $f : I \to J$，拉回函子 $f^* : \mathcal{C}/J \to \mathcal{C}/I$ 存在右伴随 $\Pi_f : \mathcal{C}/I \to \mathcal{C}/J$。此时成立**伴随三元组**
>
> $$
> \Sigma_f \;\dashv\; f^* \;\dashv\; \Pi_f : \mathcal{C}/I \rightleftarrows \mathcal{C}/J,
> $$
>
>   其中左伴随 $\Sigma_f(p : A \to I) := (f \circ p : A \to J)$ 为后复合函子。

**证明.** 左伴随 $\Sigma_f \dashv f^*$ 直接由拉回泛性质自动成立。

  **充分性（$\Leftarrow$）**：设每个 $f^*$ 皆有右伴随 $\Pi_f$。对 $\mathcal{C}/I$ 中两对象 $p : A \to I$ 与 $q : B \to I$，任意 $r \in \mathcal{C}/I$ 满足 $r \times_I p = \Sigma_p(p^*(r))$，从而有自然双射
  
$$
\begin{aligned}
\operatorname{Hom}_{\mathcal{C}/I}(r \times_I p, q)
    &\cong \operatorname{Hom}_{\mathcal{C}/I}(\Sigma_p(p^*r), q) \\
    &\cong \operatorname{Hom}_{\mathcal{C}/A}(p^*r, p^*q)
    \cong \operatorname{Hom}_{\mathcal{C}/I}(r, \Pi_p(p^*q)),
\end{aligned}
$$

  故 $q^p := \Pi_p(p^*q)$ 为 $\mathcal{C}/I$ 中指数对象，$\mathcal{C}/I$ 笛卡尔闭。

  **必要性（$\Rightarrow$）**：设每个 $\mathcal{C}/J$ 笛卡尔闭。给定 $f : I \to J$ 与 $g : A \to I$，视 $g : (f \circ g) \to f$ 为 $\mathcal{C}/J$ 中态射。在 $\mathcal{C}/J$ 中取指数函子 $(-)^f$ 得 $g^f : (f \circ g)^f \to f^f$，并把 $\mathrm{id}_f : 1_J \times_J f \to f$ 柯里化为 $\operatorname{curry}(\mathrm{id}_f) : 1_J \to f^f$。在 $\mathcal{C}/J$ 中作如下拉回方块定义 $\Pi_f(g)$：
  
```mermaid
flowchart LR
    n0_0["Π_f(g)"]
    n0_1["(f ∘ g)^f"]
    n1_0["1_J"]
    n1_1["f^f"]
    n0_0 --> n0_1
    n0_0 --> n1_0
    n0_1 -->|"g^f"| n1_1
    n1_0 -->|"curry(id_f)"| n1_1
```

  对任意 $h \in \mathcal{C}/J$，态射 $h \to \Pi_f(g)$ 一一对应于满足 $g^f \circ \tilde{\alpha} = \operatorname{curry}(\mathrm{id}_f) \circ !_h$ 的 $\tilde{\alpha} : h \to (f \circ g)^f$；经反柯里化一一对应于满足 $g \circ \alpha = \pi_2 : h \times_J f \to f$ 的态射 $\alpha : h \times_J f \to (f \circ g)$——恰即 $\mathcal{C}/I$ 中的态射 $f^*(h) \to g$！上述双射自然，故 $f^* \dashv \Pi_f$。 $\blacksquare$

> **注 16.18（初等 Topos 皆为 LCCC 及集合上的显式公式）**：由 Topos 理论基本定理（参见第 11 章习题 11.5 的 Grothendieck 版本），初等 Topos 的每个切片仍是初等 Topos，故**每个初等 Topos（含 $\mathbf{Set}$ 与一切层 Topos）都是 LCCC**。在 $\mathbf{Set}$ 中，对 $f : I \to J$ 与集合族 $p : A \to I$（$A_i = p^{-1}(i)$），有清晰的纤维公式：
  
$$
\bigl(\Sigma_f(A)\bigr)_j \;\cong\; \coprod_{i \in f^{-1}(j)} A_i, \qquad
    \bigl(\Pi_f(A)\bigr)_j \;\cong\; \prod_{i \in f^{-1}(j)} A_i.
$$

Martin-Löf 依值类型论与 LCCC 的语义对应总览如下：

| **Martin-Löf 依值类型论语法** | **局部笛卡尔闭范畴 $\mathcal{C}$ 语义** |
| --- | --- |
| 语境 $\Gamma$ / 空语境 $\Diamond$ | 底对象 $\Gamma \in \mathcal{C}$ / 终对象 $1$ |
| 代换 $\Delta \vdash \sigma : \Gamma$ | 态射 $\sigma : \Delta \to \Gamma$ |
| 依值类型 $\Gamma \vdash A\;\mathrm{type}$ | 展示映射 $p_A : \Gamma.A \to \Gamma \in \mathcal{C}/\Gamma$ |
| 类型项 $\Gamma \vdash t : A$ | 截面 $s_t : \Gamma \to \Gamma.A$（$p_A \circ s_t = \mathrm{id}_\Gamma$） |
| 类型代换 $\Delta \vdash A[\sigma]\;\mathrm{type}$ | 拉回 $\sigma^*(p_A) \in \mathcal{C}/\Delta$ |
| 依值对 $\Gamma \vdash \Sigma_{x:A}\, B(x)$ | $\Sigma_{p_A}(p_B) = p_A \circ p_B : \Gamma.A.B \to \Gamma$ |
| 依值函数 $\Gamma \vdash \Pi_{x:A}\, B(x)$ | $\Pi_{p_A}(p_B) \to \Gamma$ |
| 等式类型 $\mathrm{Id}_A(x,y)$ | 对角态射 $\Delta_A$（外延版）或其路径分解（内涵版，第 18 章） |

### 16.4.1 严格替换相干性问题与族范畴（CwF）

Seely（1984）提出 LCCC 语义后，人们很快发现了一个精微的**相干性难题**：类型论语法要求代换严格结合且保单位（$A[\tau][\sigma] \equiv A[\tau \circ \sigma]$），而一般 LCCC 中拉回仅唯一到同构（$\sigma^*(\tau^*(p_A)) \cong (\tau \circ \sigma)^*(p_A)$），直接解释会导致依值项的类型不匹配。为此，Peter Dybjer（1996）引入了**族范畴（CwF）**作为分裂语义桥梁。

> [!NOTE] 定义 16.19（族范畴（CwF））
> 一个**族范畴（Category with Families，CwF）**包含：
>
> 1. 具终对象 $1$ 的语境范畴 $\mathcal{C}$；
> 2. 严格预层 $\mathrm{Ty} : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$（类型集，重索引 $A \mapsto A[\sigma]$ 严格满足 $A[\tau][\sigma] = A[\tau \circ \sigma]$）；
> 3. 预层 $\mathrm{Tm} : (\int_{\mathcal{C}} \mathrm{Ty})^{\mathrm{op}} \to \mathbf{Set}$（项集，$t \mapsto t[\sigma] \in \mathrm{Tm}(\Delta, A[\sigma])$）；
> 4. **语境扩张**：对每个 $\Gamma \in \mathcal{C}$ 与 $A \in \mathrm{Ty}(\Gamma)$，指定对象 $\Gamma.A$、投影 $p : \Gamma.A \to \Gamma$ 及泛型项 $q \in \mathrm{Tm}(\Gamma.A, A[p])$，使对任意 $\Delta \in \mathcal{C}$ 映射 $\theta \mapsto (p \circ \theta, q[\theta])$ 诱导双射
>
> $$
> \begin{aligned}
> \operatorname{Hom}_{\mathcal{C}}(\Delta, \Gamma.A) \;\xrightarrow{\;\cong\;}\;
>       \bigl\{(\sigma, t) \mid\, &\sigma \in \operatorname{Hom}_{\mathcal{C}}(\Delta, \Gamma),\\
>       &t \in \mathrm{Tm}(\Delta, A[\sigma])\bigr\}.
> \end{aligned}
> $$

Martin Hofmann（1994）利用 Giraud–Bénabou 分裂化证明：任意 LCCC 均可严格化为配备完整 $\Sigma, \Pi, \mathrm{Id}$ 结构的 CwF（分裂理解范畴），由此为 **Lean 4**、**Coq（Rocq）** 与 **Agda** 提供了严密的范畴语义基础。

> [!WARNING] 纤维化与依值类型语义中的三大常见陷阱
> 1. **混淆拉回同构与严格替换**：在 LCCC 中任选拉回解释依值代换会使 $A[\tau][\sigma]$ 与 $A[\tau \circ \sigma]$ 仅同构而非相等，必须经 Hofmann 分裂化或 CwF 严格化才能稳健解释语法。
> 2. **误把带劈裂当成分裂**：选定劈裂只能给出*伪函子* $\mathcal{B}^{\mathrm{op}} \to \mathbf{Cat}$，$(v \circ u)^* \cong u^* \circ v^*$ 间的相干同构绝不可随意忽略。
> 3. **误以为 $\operatorname{cod} : \mathcal{C}^{\to} \to \mathcal{C}$ 总是纤维化**：$\operatorname{cod}$ 总是余纤维化，但成为纤维化当且仅当 $\mathcal{C}$ 拥有所有拉回（命题 16.3）。

> [!NOTE] 从简单类型到同伦类型论：语义范畴的演进长廊
> 回顾全书，“逻辑-类型-范畴”的三位一体沿纤维化阶梯步步升华：
>
> - **第 9 章（STLC / 命题逻辑）** $\longleftrightarrow$ 笛卡尔闭范畴（CCC）：类型不依赖项；
> - **第 16 章第 3 节（一阶逻辑）** $\longleftrightarrow$ Lawvere 超教义（$\exists_f \dashv f^* \dashv \forall_f$ + Beck–Chevalley）：谓词依赖语境，证明压扁为偏序；
> - **第 16 章第 4 节（Martin-Löf 依值类型论）** $\longleftrightarrow$ LCCC / 分裂 CwF（$\Sigma_f \dashv f^* \dashv \Pi_f$）：证明升格为纤维态射与截面；
> - **第 18 章预告（同伦类型论 HoTT）** $\longleftrightarrow$ $(\infty,1)$-拓扑斯：将 $\mathrm{Id}_A(x,y)$ 视作路径空间，类型化作 $\infty$-群胚，单价公理统一“等价即相等”！

——

#### 代码与类型镜像：依值对、长度索引向量与有限纤维化伴随三元组的实现

在函数式语言中，Grothendieck 构造 $\int_I F$ 恰是依值对 `Sigma`；下面用 Haskell 的 `GADTs + DataKinds` 编码长度索引向量与重索引，并用 TypeScript 在有限集上直接检验 $\Sigma_f \dashv f^* \dashv \Pi_f$ 与 Beck–Chevalley 等式。

  **Haskell 实现**（长度索引向量 `Vec`、Grothendieck 依值对 `Sigma` 与重索引）：

```haskell
{-# LANGUAGE DataKinds, GADTs, KindSignatures, TypeFamilies #-}

-- 底指标: 类型级自然数 Nat 及其值级单例 SNat
data Nat = Z | S Nat
data SNat (n :: Nat) where
  SZ :: SNat 'Z
  SS :: SNat n -> SNat ('S n)

-- 依值类型族: 长度严格为 n 的向量 Vec n a
data Vec (n :: Nat) a where
  VNil  :: Vec 'Z a
  VCons :: a -> Vec n a -> Vec ('S n) a
headVec :: Vec ('S n) a -> a
headVec (VCons x _) = x

type family Add (m :: Nat) (n :: Nat) :: Nat where
  Add 'Z     n = n
  Add ('S m) n = 'S (Add m n)
appendVec :: Vec m a -> Vec n a -> Vec (Add m n) a
appendVec VNil         ys = ys
appendVec (VCons x xs) ys = VCons x (appendVec xs ys)

-- Grothendieck 构造: 依值对 Sigma (打包指标 n 与纤维元素 f n)
data Sigma (f :: Nat -> *) where
  DPair :: SNat n -> f n -> Sigma f
newtype VecAt a (n :: Nat) = VecAt { unVecAt :: Vec n a }

-- 族纤维化上的重索引 (沿 u 拉回纤维族)
type Family i a = i -> [a]
reindex :: (i -> j) -> Family j a -> Family i a
reindex u fam = fam . u
```

  **TypeScript 实现**（有限切片纤维化、伴随三元组计数检验与 Beck–Chevalley 验证）：

```typescript
interface SliceObj<I, A> {
  readonly base: readonly I[];
  readonly total: readonly A[];
  readonly proj: (a: A) => I;
}

// 1. 拉回函子 f*: Set/J -> Set/I
function pullback<I, J, B>(
  baseI: readonly I[], f: (i: I) => J, q: SliceObj<J, B>
): SliceObj<I, [I, B]> {
  const total: [I, B][] = [];
  for (const i of baseI)
    for (const b of q.total)
      if (q.proj(b) === f(i)) total.push([i, b]);
  return { base: baseI, total, proj: pair => pair[0] };
}

// 2. 左伴随 Sigma f 与右伴随 Pi f
function sigmaF<I, J, A>(
  baseJ: readonly J[], f: (i: I) => J, p: SliceObj<I, A>
): SliceObj<J, A> {
  return { base: baseJ, total: p.total, proj: a => f(p.proj(a)) };
}
function piF<I, J, A>(
  baseJ: readonly J[], f: (i: I) => J, p: SliceObj<I, A>
): SliceObj<J, { j: J; sec: Map<I, A> }> {
  const total: { j: J; sec: Map<I, A> }[] = [];
  for (const j of baseJ) {
    const pre = p.base.filter(i => f(i) === j);
    let secs: Map<I, A>[] = [new Map()];
    for (const i of pre) {
      const fib = p.total.filter(a => p.proj(a) === i);
      secs = secs.flatMap(m => fib.map(a => new Map(m).set(i, a)));
    }
    for (const sec of secs) total.push({ j, sec });
  }
  return { base: baseJ, total, proj: item => item.j };
}
// 切片态射集基数: 对每个总空间元素累乘目标逆像纤维大小
function countHoms<I, A, B>(
  p: SliceObj<I, A>, q: SliceObj<I, B>
): number {
  return p.total.reduce((acc, a) => {
    const i = p.proj(a);
    return acc * q.total.filter(b => q.proj(b) === i).length;
  }, 1);
}

// 3. 验证伴随三元组双射基数与 Beck-Chevalley 等式
const I = [0, 1, 2], J = ["x", "y"];
const f = (i: number) => (i < 2 ? "x" : "y");
const p: SliceObj<number, string> = {
  base: I, total: ["a0", "a1", "b1", "c2"],
  proj: s => Number(s[1])
};
const q: SliceObj<string, string> = {
  base: J, total: ["u", "v", "w"],
  proj: s => (s === "w" ? "y" : "x")
};
const leftAdjOk =
  countHoms(sigmaF(J, f, p), q) === countHoms(p, pullback(I, f, q));
const rightAdjOk =
  countHoms(pullback(I, f, q), p) === countHoms(q, piF(J, f, p));
const exImg = <X, Y>(h: (x: X) => Y, s: Set<X>) =>
  new Set([...s].map(h));
const preImg = <X, Y>(
  dom: readonly X[], h: (x: X) => Y, s: Set<Y>
) => new Set(dom.filter(x => s.has(h(x))));
const K = [10, 20], g = (k: number) => (k === 10 ? "x" : "y");
const pb: [number, number][] = [];
for (const i of I)
  for (const k of K) if (f(i) === g(k)) pb.push([i, k]);
const P = new Set([10]);
const lhs = exImg(z => z[0], preImg(pb, z => z[1], P));
const rhs = preImg(I, f, exImg(g, P));
const bcOk =
  lhs.size === rhs.size && [...lhs].every(i => rhs.has(i));
console.log({ leftAdjOk, rightAdjOk, bcOk }); // 全为 true
```

——

## 本章习题

1. **16.1** **[基础]**  **平凡乘积投影作为分裂双纤维化**：设 $\mathcal{B}, \mathcal{F}$ 为任意两个范畴，证明第一投影函子 $\pi_1 : \mathcal{B} \times \mathcal{F} \to \mathcal{B}$ 是一个分裂双纤维化，并完整刻画 $\mathcal{B} \times \mathcal{F}$ 中的所有笛卡尔态射与余笛卡尔态射。
2. **16.2** **[基础]**  **集合超教义上的量词显式计算**：设 $I = \{1, 2, 3\}$，$J = \{a, b\}$，映射 $f : I \to J$ 定义为 $f(1) = f(2) = a$，$f(3) = b$。在子对象超教义 $\operatorname{Sub}(\mathbf{Set}) \to \mathbf{Set}$ 中，对子集 $A_1 = \{1\}$ 与 $A_2 = \{1, 2\}$ 分别计算 $\exists_f(A_k)$ 与 $\forall_f(A_k)$；再取 $B = \{a\} \subseteq J$，直接验证 $\exists_f(A_1 \cap f^{-1}(B)) = \exists_f(A_1) \cap B$（Frobenius 互反律）。
3. **16.3** **[进阶]**  **双纤维化的左伴随刻画**：证明一个 Grothendieck 纤维化 $p : \mathcal{E} \to \mathcal{B}$ 是双纤维化，**当且仅当**对 $\mathcal{B}$ 中每个态射 $u : I \to J$，重索引函子 $u^* : \mathcal{E}_J \to \mathcal{E}_I$ 都存在左伴随 $u_! : \mathcal{E}_I \to \mathcal{E}_J$。（提示：利用余笛卡尔态射的泛性质，证明 $u_!(X)$ 存在等价于函子 $Y \mapsto \operatorname{Hom}_{\mathcal{E}_I}(X, u^*(Y))$ 可表。）
4. **16.4** **[进阶]**  **离散纤维化与可表预层**：设 $p : \mathcal{E} \to \mathcal{B}$ 是离散纤维化。直接从定义证明：（1）$\mathcal{E}$ 中的每一个态射都是笛卡尔态射；（2）$\mathcal{E}$ 拥有终对象，当且仅当它通过推论 16.11 对应的预层 $F : \mathcal{B}^{\mathrm{op}} \to \mathbf{Set}$ 是可表预层。
5. **16.5** **[挑战]**  **LCCC 中的 Beck–Chevalley 同构**：设 $\mathcal{C}$ 为局部笛卡尔闭范畴。证明：（1）对任意 $f : I \to J$，拉回函子 $f^* : \mathcal{C}/J \to \mathcal{C}/I$ 同时保持所有存在的极限与余极限；（2）对 $\mathcal{C}$ 中的任意拉回方块 $g \circ f' = f \circ g'$（如定义 16.12 所示），证明两个高阶 Beck–Chevalley 自然同构均成立：
  
$$
\Sigma_{g'} \circ (f')^* \;\cong\; f^* \circ \Sigma_g, \qquad
    \Pi_{g'} \circ (f')^* \;\cong\; f^* \circ \Pi_g.
$$

  （提示：第一式利用拉回拼接引理，第二式对第一式取右伴随的唯一性！）
6. **16.6** **[编程]**  **编程实现有限 Heyting 超教义与 Lawvere 等词检验**：扩展本章的 TypeScript 代码镜像，在有限集范畴 $\mathbf{FinSet}$ 上实现子对象超教义 $\operatorname{Sub}(\mathbf{FinSet})$ 中的 $\forall_f$（全称像）与 Heyting 蕴含 $A \Rightarrow B = (I \setminus A) \cup B$；按命题 16.14 用 $\exists_{\Delta_X}(\top_X)$ 构造三元集 $X = \{0, 1, 2\}$ 上的等词谓词 $\mathrm{Eq}_X$，并遍历 $X$ 上全部 $2^3 = 8$ 个谓词 $\psi$，编程自动验证自反性与 Leibniz 代换律 $\mathrm{Eq}_X \land \pi_1^*(\psi) \le \pi_2^*(\psi)$。
