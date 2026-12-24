# 第 18 章 高阶范畴论与同伦类型论——2-范畴、二重范畴与 $(\infty, 1)$-范畴

> [!TIP] 从 1-范畴到高阶范畴与同伦类型论
> 前十七章依次展开了第 1–8 章的 1-范畴基础（泛性质、米田引理、极限、伴随、单子与 Kan 扩张），第 9–11 章的笛卡尔闭范畴、阿贝尔范畴与 Topos，第 12–15 章的幺半范畴、丰富与超范畴、算畴及应用范畴论，以及第 16–17 章的 Grothendieck 纤维化、依值类型、导出范畴与 Quillen 模型范畴，逐步从严格等式过渡到弱等价与同伦。本章在终章进一步向高阶维度推进：
>
> 1. **严格 2-范畴与双范畴**：平行态射 $f, g : a \to b$ 由**2-胞** $\alpha : f \Rightarrow g$ 连接，复合结合律松弛为相干可逆 2-胞；
> 2. **二重范畴与虚拟装备**：为对象同时保留紧态射（同态/函子）与松态射（跨度/副函子/双模），以二维方框重构形式范畴论；
> 3. **$(\infty, 1)$-范畴**：借单纯集与内号角填补封装无穷阶同伦相干性，以 $\infty$-宇宙与稳定 $\infty$-范畴解决三角范畴映射锥缺乏函子性的缺陷；
> 4. **同伦类型论**（HoTT）：将类型诠释为 $\infty$-群胚、等式诠释为路径，借 Voevodsky 的**单价公理**使“等价即相等”成为形式逻辑的内建定理。
>
>   本章先建立 2-范畴与二重范畴的严格演算，再引入 $(\infty, 1)$-范畴的单纯模型与 $\infty$-宇宙框架，最后衔接同伦类型论与单价公理，收束全书的核心主线。

## 18.1 严格 2-范畴、双范畴与形式范畴论

在第 13 章的丰富范畴论框架下，将丰富基选为 $(\mathbf{Cat}, \times, \mathbf{1})$，态射集升维为态射范畴，范畴论正式跨入二维世界。

> [!NOTE] 定义 18.1（严格 2-范畴、须饰与中四互换律）
> 一个**严格 2-范畴**（strict 2-category） $\mathcal{K}$ 即是一个 $\mathbf{Cat}$-丰富范畴。显式展开包含三层数据：一类对象（**0-胞** $a, b, c, \dots$）；对每对 0-胞有态射范畴 $\mathcal{K}(a, b)$——对象称**1-胞** $f, g, h : a \to b$，态射称**2-胞** $\alpha : f \Rightarrow g$；以及恒等 1-胞 $\mathrm{id}_a \in \mathcal{K}(a, a)$ 与严格结合且有单位的水平复合双函子 $*_{a,b,c} : \mathcal{K}(b, c) \times \mathcal{K}(a, b) \to \mathcal{K}(a, c)$（1-胞上常简记为 $j f \coloneqq j * f$）。2-胞配备两种复合：
>
> 1. **竖直复合**：对 $f \xRightarrow{\alpha} g \xRightarrow{\beta} h$，在 $\mathcal{K}(a, b)$ 中复合得 $\beta \cdot \alpha : f \Rightarrow h$，单位为 $\mathrm{id}_f : f \Rightarrow f$；
> 2. **水平复合**：对 $a \xrightarrow{f, g} b \xrightarrow{j, k} c$ 间的 $\alpha : f \Rightarrow g$ 与 $\gamma : j \Rightarrow k$，给出 $\gamma * \alpha : j f \Rightarrow k g$；特例**须饰**（whiskering）定义为 $j * \alpha \coloneqq \mathrm{id}_j * \alpha$ 与 $\gamma * f \coloneqq \gamma * \mathrm{id}_f$。
>
>   水平复合是双函子的充要条件是**中四互换律**（Middle-Four Interchange Law）：对两列可竖直复合的 2-胞 $\alpha : f \Rightarrow g$、$\beta : g \Rightarrow h$ 与 $\gamma : j \Rightarrow k$、$\delta : k \Rightarrow l$，均有
>
> $$
> (\delta * \beta) \cdot (\gamma * \alpha) = (\delta \cdot \gamma) * (\beta \cdot \alpha), \tag{18.1}
> $$
>
>   且 $\mathrm{id}_j * \mathrm{id}_f = \mathrm{id}_{jf}$。由 (18.1) 可见水平复合总可由竖直复合与须饰唯一还原：$\gamma * \alpha = (\gamma * g) \cdot (j * \alpha) = (k * \alpha) \cdot (\gamma * f)$。
>
> ```mermaid
flowchart LR
    a((a)) -->|"f (α⇒g, β⇒h)"| b((b))
    b -->|"j (γ⇒k, δ⇒l)"| c((c))
```

原型严格 2-范畴是 $\mathbf{Cat}$（小范畴、函子、自然变换）；此外，$\mathbf{Pos}$（逐点偏序 $f \le g$ 作唯一 2-胞）与丰富范畴的 2-范畴 $\mathbf{Cat}_{\mathcal{V}}$ 均是严格 2-范畴。中四互换律直接导出高阶代数与拓扑中的一条核心结论。

> [!IMPORTANT] 定理 18.2（Eckmann–Hilton 论证）
> 设 $\mathcal{K}$ 为严格 2-范畴，$x \in \operatorname{Ob}(\mathcal{K})$ 为任意 0-胞。考察恒等 1-胞 $\mathrm{id}_x : x \to x$ 的自 2-态射集合 $M \coloneqq \operatorname{End}_{\mathcal{K}(x,x)}(\mathrm{id}_x)$。则在 $M$ 上竖直复合 $\cdot$ 与水平复合 $*$ 完全重合，且 $(M, \cdot, \mathrm{id}_{\mathrm{id}_x})$ 是一个**交换幺半群**。

**证明.** 记 $e \coloneqq \mathrm{id}_{\mathrm{id}_x} \in M$。一方面 $e$ 是 $\mathcal{K}(x, x)$ 中对象 $\mathrm{id}_x$ 的恒等态射，故为竖直复合 $\cdot$ 的双边单位元；另一方面水平复合以 $\mathrm{id}_x$ 为严格单位，对任意 $\alpha \in M$ 有 $e * \alpha = \mathrm{id}_{\mathrm{id}_x} * \alpha = \alpha = \alpha * \mathrm{id}_{\mathrm{id}_x} = \alpha * e$，故 $e$ 亦是 $*$ 的双边单位元。任取 $\alpha, \beta \in M$，两次应用互换律 (18.1)：
  
$$
\begin{aligned}
\alpha \cdot \beta
    &= (\alpha * e) \cdot (e * \beta)
     = (\alpha \cdot e) * (e \cdot \beta) = \alpha * \beta, \\
    \alpha * \beta
    &= (e \cdot \alpha) * (\beta \cdot e)
     = (e * \beta) \cdot (\alpha * e) = \beta \cdot \alpha = \beta * \alpha.
\end{aligned}
$$

  第一式证明 $\cdot$ 与 $*$ 重合，第二式证明交换律；因竖直复合在 $\mathcal{K}(x, x)$ 中已满足结合律且以 $e$ 为单位元，故 $(M, \cdot, e)$ 为交换幺半群。 $\blacksquare$

> **注 18.3（高阶同伦群 $\pi_n(X)$（$n \ge 2$）为何自动交换？）**：
  在带基点空间 $(X, x_0)$ 的基本 2-群胚中，0-胞为点、1-胞为道路、2-胞为定端点道路同伦类（使用 Moore 道路使其严格化，或在同伦类层面直接具严格单位与互换律）。常值道路 $\mathrm{id}_{x_0}$ 的自 2-胞集恰为二阶同伦群 $\pi_2(X, x_0)$，两种拼接满足互换律，故由定理 18.2 及迭代环路 $\pi_n(X, x_0) \cong \pi_2(\Omega^{n-2} X)$ 可知一切 $n \ge 2$ 阶同伦群自动为阿贝尔群（其在高阶同伦群交换性中的拓扑应用见卷五·第 11 章）。

许多二维结构中的 1-胞复合仅在可逆 2-胞意义下满足结合律与单位律，由此引出**双范畴**（弱 2-范畴）的定义。

> [!NOTE] 定义 18.4（双范畴 / 弱 2-范畴）
> 一个**双范畴**（bicategory / 弱 2-范畴） $\mathcal{B}$ 包含：0-胞类 $\operatorname{Ob}(\mathcal{B})$；态射范畴 $\mathcal{B}(a, b)$；水平复合双函子 $\circ : \mathcal{B}(b, c) \times \mathcal{B}(a, b) \to \mathcal{B}(a, c)$（2-胞水平复合与须饰仍记作 $*$，竖直复合记作 $\cdot$）与单位 1-胞 $1_a \in \mathcal{B}(a, a)$；以及对任意可复合 1-胞 $f : a \to b,\; g : b \to c,\; h : c \to d,\; k : d \to e$ 配备的三族**可逆 2-胞**（自然同构）——结合子 $\alpha_{h,g,f} : (h \circ g) \circ f \xRightarrow{\sim} h \circ (g \circ f)$ 与左、右单位子 $\lambda_f : 1_b \circ f \xRightarrow{\sim} f$、$\rho_f : f \circ 1_a \xRightarrow{\sim} f$——满足与第 12 章幺半范畴平行的**五边形公理**与**三角形公理**：
>
> $$
> \begin{aligned}
> (k * \alpha_{h,g,f}) \cdot \alpha_{k, h \circ g, f} \cdot (\alpha_{k,h,g} * f)
>     &= \alpha_{k, h, g \circ f} \cdot \alpha_{k \circ h, g, f}, \\
>     (g * \lambda_f) \cdot \alpha_{g, 1_b, f} &= \rho_g * f.
> \end{aligned}
> $$

#### 例 18.5（双范畴的经典实例与去环化对应）

  
- **去环化对应**（Delooping）：若双范畴 $\mathcal{B}$ 仅有唯一 0-胞 $\star$，记 $\mathcal{C} \coloneqq \mathcal{B}(\star, \star)$，把水平复合读作 $\otimes$、$1_\star$ 读作 $I$，则五边形与三角形公理逐字退化为第 12 章的幺半范畴公理。故**单对象双范畴 $\equiv$ 幺半范畴**，而 Bénabou–Mac Lane–Paré 相干定理保证每个双范畴均双等价于某个严格 2-范畴。
- **跨度双范畴 $\mathbf{Span}(\mathbf{Set})$**：0-胞为集合，1-胞 $A \to B$ 为跨度 $A \leftarrow S \to B$，2-胞为跨度态射，复合由**拉回**给出（仅在典范同构意义下结合）。
- **副函子双范畴 $\mathbf{Prof}$**：0-胞为小范畴，1-胞 $P : \mathcal{C} \dashrightarrow \mathcal{D}$ 取靶范畴逆变约定 $P : \mathcal{D}^{\mathrm{op}} \times \mathcal{C} \to \mathbf{Set}$（以使下文 $F_* \dashv F^*$ 成立），2-胞为自然变换，按图序（先 $P$ 后 $Q$）以第 8 章的**余端**复合：$(P \odot Q)(e, c) = \int^{d \in \mathcal{D}} Q(e, d) \times P(d, c)$。
- **双模双范畴 $\mathbf{Bimod}$**：0-胞为环 $R, S, T$，1-胞 $R \to S$ 为 $(S, R)$-双模 ${}_S M_R$，2-胞为双模同态，水平复合为相对张量积 $N \otimes_S M$（仅在同构意义下结合）。

### 18.1.1 2-范畴内部的形式范畴论：内部伴随、单子与配偶演算

**形式范畴论**（formal category theory）的精髓在于：无需打开 0-胞内部，仅凭 1-胞与 2-胞的纯等式演算，即可在任意 2-范畴 $\mathcal{K}$ 中重写伴随、单子与 Kan 扩张的全部骨架。

> [!NOTE] 定义 18.6（内部伴随与内部单子）
> 设 $\mathcal{K}$ 为严格 2-范畴。(1) 一对 1-胞 $l : a \to b$、$r : b \to a$ 称为构成**内部伴随**（记 $l \dashv r$），若存在 2-胞 $\eta : \mathrm{id}_a \Rightarrow r l$ 与 $\varepsilon : l r \Rightarrow \mathrm{id}_b$ 满足**三角恒等式**：
>
> $$
> (\varepsilon * l) \cdot (l * \eta) = \mathrm{id}_l, \qquad
>     (r * \varepsilon) \cdot (\eta * r) = \mathrm{id}_r. \tag{18.2}
> $$
>
>   (2)0-胞 $a$ 上的**内部单子**是 $(t : a \to a,\; \eta : \mathrm{id}_a \Rightarrow t,\; \mu : t^2 \Rightarrow t)$，满足 $\mu \cdot (\mu * t) = \mu \cdot (t * \mu)$ 与 $\mu \cdot (\eta * t) = \mathrm{id}_t = \mu \cdot (t * \eta)$。每个内部伴随 $l \dashv r$ 自动诱导内部单子 $(r l,\; \eta,\; r * \varepsilon * l)$。

由于 (18.2) 是纯 2-胞等式，**任意 2-函子自动保持内部伴随与内部单子**。当两对伴随由 1-胞方框相连时，Kelly–Street 的**配偶演算**（Calculus of Mates）给出 2-胞的双向转置律。

> [!IMPORTANT] 定理 18.7（配偶对应定理（Mate Correspondence））
> 设 $\mathcal{K}$ 为严格 2-范畴，给定内部伴随 $l \dashv r$（$l : a \to b$，结构 $\eta, \varepsilon$）、$l' \dashv r'$（$l' : a' \to b'$，结构 $\eta', \varepsilon'$）以及 1-胞 $g : a' \to a$、$f : b' \to b$。则存在典范双射
>
> $$
> \Phi : \mathcal{K}(a', b)(l g,\; f l') \;\xrightarrow{\;\cong\;}\; \mathcal{K}(b', a)(g r',\; r f),
> $$
>
>   将 $\alpha : l g \Rightarrow f l'$ 映至其**配偶**（mate） $\Phi(\alpha)$，逆映射 $\Psi$ 将 $\beta : g r' \Rightarrow r f$ 映回 $l g \Rightarrow f l'$：
>
> $$
> \begin{aligned}
> \Phi(\alpha) &\coloneqq (r f * \varepsilon') \cdot (r * \alpha * r') \cdot (\eta * g r'), \\
>     \Psi(\beta)  &\coloneqq (\varepsilon * f l') \cdot (l * \beta * l') \cdot (l g * \eta').
> \end{aligned}
> $$
>
>
> ```mermaid
flowchart LR
    ap1((a')) -->|g| a1((a))
    ap1 -->|l'| bp1((b'))
    a1 -->|l| b1((b))
    bp1 -->|f| b1
```

**证明.** 首先 $\eta * g r' : g r' \Rightarrow r l g r'$、$r * \alpha * r' : r l g r' \Rightarrow r f l' r'$、$r f * \varepsilon' : r f l' r' \Rightarrow r f$ 依次可复合，故 $\Phi(\alpha)$ 与同理的 $\Psi(\beta)$ 皆良定义。展开 $\Psi(\Phi(\alpha))$：
  
$$
\begin{aligned}
\Psi(\Phi(\alpha))
    &= (\varepsilon * f l') \cdot (l r f * \varepsilon' * l') \cdot (l r * \alpha * r' l') \\
    &\quad \cdot (l * \eta * g r' l') \cdot (l g * \eta').
\end{aligned}
$$

  两次应用互换律将 $\varepsilon : l r \Rightarrow \mathrm{id}_b$ 滑过 $f * \varepsilon' * l'$ 与 $\alpha * r' l'$，前部化为 $(f * \varepsilon' * l') \cdot (\alpha * r' l') \cdot (\varepsilon * l g r' l')$；中间相邻两项合并为 $l \dashv r$ 的第一三角恒等式 $\bigl((\varepsilon * l) \cdot (l * \eta)\bigr) * g r' l' = \mathrm{id}_{l g r' l'}$ 而消去。余下三项再由互换律 $(\alpha * r' l') \cdot (l g * \eta') = (f l' * \eta') \cdot \alpha$ 与 $l' \dashv r'$ 的第一三角恒等式即得
  
$$
\Psi(\Phi(\alpha)) = \bigl(f * \bigl[(\varepsilon' * l') \cdot (l' * \eta')\bigr]\bigr) \cdot \alpha = \alpha.
$$

  对称地展开 $\Phi(\Psi(\beta))$，用互换律把 $\eta$ 滑过 $g * \eta' * r'$ 与 $\beta * l' r'$，借助 $(r * \varepsilon) \cdot (\eta * r) = \mathrm{id}_r$ 与 $(r' * \varepsilon') \cdot (\eta' * r') = \mathrm{id}_{r'}$ 消去，立得 $\Phi(\Psi(\beta)) = \beta$。 $\blacksquare$

在代数几何与第 16 章的纤维化基变换中，当左伴随方框以同构 $\alpha$ 交换时，断言其配偶 $\Phi(\alpha) : g r' \Rightarrow r f$ 亦为可逆 2-胞，正是著名的**Beck–Chevalley 条件**。

### 18.1.2 2-极限与 2-单子：伪代数与严格化

由于严格 2-范畴是 $\mathbf{Cat}$-丰富范畴（第 13 章），其上的极限应当采用 $\mathbf{Cat}$-加权极限 $\lim^W D$（刻画为同构范畴 $\mathcal{K}(x, \lim^W D) \cong [\mathcal{J}, \mathbf{Cat}](W, \mathcal{K}(x, D-))$），而不仅是普通锥极限。

> [!NOTE] 定义 18.8（三大基础 2-极限：逗号对象、插入子与等化 2-子）
> 设 $\mathcal{K}$ 为严格 2-范畴。下列三类泛构造是最典型的非锥加权 2-极限：
>
> 1. **逗号对象**（comma object）$f \downarrow g$：对共靶 1-胞 $a \xrightarrow{f} c \xleftarrow{g} b$，它是对象 $f \downarrow g$ 配投影 $p_0 : f \downarrow g \to a,\; p_1 : f \downarrow g \to b$ 及泛 2-胞 $\lambda : f p_0 \Rightarrow g p_1$（在 $\mathbf{Cat}$ 中恰为第 6 章的逗号范畴 $F \downarrow G$）；
> 2. **插入子**（inserter）$\mathrm{Ins}(f, g)$：对平行 1-胞 $f, g : a \rightrightarrows b$，它是对象 $e$ 配 1-胞 $p : e \to a$ 与泛 2-胞 $\alpha : f p \Rightarrow g p$（对任意带 2-胞 $\beta : f q \Rightarrow g q$ 的 $q : x \to a$ 唯一分解）；
> 3. **等化 2-子**（equifier）$\mathrm{Eq}(\alpha, \beta)$：对平行 2-胞 $\alpha, \beta : f \Rightarrow g$（$f, g : a \to b$），它是对象 $e$ 配泛 1-胞 $p : e \to a$ 使 $\alpha * p = \beta * p$。
>
>   **Street–Kelly 定理**表明：一个 2-范畴拥有所有有限加权 2-极限，**当且仅当**它具有所有有限锥极限（如终对象与拉回，或有限积与严格等化子）以及被箭头范畴 $\mathbf{2} = (0 \to 1)$ 余张量的幂对象 $c^{\mathbf{2}}$；而仅由有限积、插入子与等化 2-子生成的子类称为 **PIE-极限**（包含逗号对象、同构插入子与伪拉回，不含严格等化子，且恰好在伪代数范畴中被创造）。

同样地，将单子论丰富到 $\mathbf{Cat}$ 上便得**2-单子**理论，它以统一的方式解释了全书反复出现的“弱结构严格化”现象：

> [!IMPORTANT] 命题 18.9（2-单子、伪代数与严格化定理（Blackwell–Kelly–Power））
> 设 $(T, \eta, \mu)$ 为严格 2-范畴 $\mathcal{K}$ 上的**2-单子**（$\mathbf{Cat}$-丰富单子，例如 $\mathbf{Cat}$ 上的自由严格幺半范畴 2-单子）。其**严格 $T$-代数**严格满足 $a \circ \eta_A = \mathrm{id}_A$ 与 $a \circ Ta = a \circ \mu_A$，而**伪 $T$-代数**（pseudo-$T$-algebra）将两条等式松弛为满足五边形/三角形相干律的可逆 2-胞 $\iota : \mathrm{id}_A \xRightarrow{\sim} a \circ \eta_A$ 与 $\alpha : a \circ Ta \xRightarrow{\sim} a \circ \mu_A$（例如一般幺半范畴正是自由严格幺半 2-单子的伪代数）。
>
>   **严格化定理（Blackwell–Kelly–Power / Power–Lack）**：对完备余完备 2-范畴上的任意可及 2-单子 $T$，严格同态嵌入 $T\text{-}\mathbf{Alg}_s \hookrightarrow T\text{-}\mathbf{Alg}_{\mathrm{ps}}$ 存在左 2-伴随实现同态严格化；进一步，当 $\mathcal{K} = \mathbf{Cat}$ 且 $T$ 为保持对象双射函子的有限元（可及）2-单子（或更一般地满足对应分解条件）时，严格代数嵌入 $T\text{-}\mathbf{Alg}_{\mathrm{ps}} \hookrightarrow \mathrm{Ps}\text{-}T\text{-}\mathbf{Alg}$ 亦存在单位分量为内部等价的左 2-伴随——换言之，**每一个伪 $T$-代数皆等价于一个严格 $T$-代数**。

这一 2-范畴定理统一涵盖了第 12 章 Mac Lane–Kelly 幺半范畴严格化、本节双范畴严格化以及第 16 章 Grothendieck 纤维化分裂化等一系列相干定理。

## 18.2 二重范畴与虚拟装备

需明确区分**双范畴**（bicategory）与**二重范畴**（double category）：双范畴是仅有一类 1-胞与球形二角 2-胞的弱 2-范畴，而**二重范畴**为对象同时配备**两类不同的 1-态射**以及由四条边围成的**二维方框**（square）。

> [!NOTE] 定义 18.10（二重范畴与伪二重范畴）
> 一个**严格二重范畴** $\mathbb{D}$ 是 $\mathbf{Cat}$ 中的**内部范畴**：由对象与紧态射的范畴 $\mathbb{D}_0$、松态射与 2-方框的范畴 $\mathbb{D}_1$，以及源靶函子 $S, T : \mathbb{D}_1 \to \mathbb{D}_0$、单位函子 $U : \mathbb{D}_0 \to \mathbb{D}_1$ 与复合函子 $\odot : \mathbb{D}_1 \times_{\mathbb{D}_0} \mathbb{D}_1 \to \mathbb{D}_1$ 构成。更常见的**伪二重范畴**（简称二重范畴）保持竖直严格、仅允许水平复合在竖直可逆球形 2-胞意义下结合与有单位，显式包含：
>
> 1. **对象** $A, B, C, D, \dots$ 与构成严格 1-范畴 $\mathbb{D}_0$ 的**紧态射**（tight / vertical） $f : A \to C$；
> 2. **松态射**（loose / horizontal，又称 proarrows） $p : A \dashrightarrow B$，配备水平单位 $1_A : A \dashrightarrow A$ 与图序弱结合水平复合 $p \odot q : A \dashrightarrow C$；
> 3. **2-方框**（squares） $\alpha$，填充上底 $p$、下底 $q$、左边 $f$、右边 $g$ 围成的矩形边界，配备严格竖直复合 $\beta \circ \alpha$ 与水平复合 $\alpha \odot \gamma$，满足**二重互换律** $(\beta \odot \delta) \circ (\alpha \odot \gamma) = (\beta \circ \alpha) \odot (\delta \circ \gamma)$。
>
>
> ```mermaid
flowchart LR
    A((A)) -.->|"p"| B((B))
    C((C)) -.->|"q"| D((D))
    A -->|"f"| C
    B -->|"g"| D
```

在纯数学与应用范畴论（ACT）中，二重范畴往往比双范畴更具表达力：许多数学对象天然具备**两类地位平等的态射**——结构同态（紧态射）与关系/双模/开放连接（松态射）；若仅保留水平双范畴，则会丢失紧态射方向及相关泛性质（见表 18.1）。

  
  
**表 18.1：四大经典二重范畴的结构对照**

  
  
| 二重范畴 | 对象 | 紧态射（竖直） | 松态射（水平） |
| --- | --- | --- | --- |
| $\mathbb{S}\mathbf{pan}(\mathcal{E})$ | $\mathcal{E}$ 中对象 | 普通态射 $f : A \to C$ | 跨度 $A \leftarrow S \to B$ |
| $\mathbb{C}\mathbf{ospan}(\mathcal{E})$ | $\mathcal{E}$ 中对象 | 普通态射 $f : A \to C$ | 余跨度 $A \to S \leftarrow B$ |
| $\mathbb{P}\mathbf{rof}$ | 小范畴 $\mathcal{A}$ | 函子 $F : \mathcal{A} \to \mathcal{C}$ | 副函子 $P : \mathcal{B}^{\mathrm{op}} \times \mathcal{A} \to \mathbf{Set}$ |
| $\mathbb{R}\mathbf{ing}$ | 环 $R$ | 环同态 $\varphi : R \to R'$ | 双模 ${}_S M_R$ |

在 $\mathbb{P}\mathbf{rof}$ 中，2-方框即自然变换族 $\alpha_{b,a} : P(b, a) \to Q(Gb, Fa)$；在 $\mathbb{C}\mathbf{ospan}(\mathbf{Set})$ 中，余跨度刻画带开放端口的电路、Petri 网与动力系统，紧态射刻画系统同态。限制到左右紧边均为恒等的球形 2-方框，即回收**水平双范畴** $\mathbf{H}(\mathbb{D})$。为了把每条紧态射典范地转化为一对松态射，可引入**标架双范畴**（装备）与**虚拟装备**理论。

> [!NOTE] 定义 18.11（伴侣、共轭与标架双范畴 / 虚拟装备）
> 设 $f : A \to B$ 为二重范畴 $\mathbb{D}$ 中的紧态射。(1) 松态射 $f_* : A \dashrightarrow B$ 称为 $f$ 的**伴侣**（companion），若存在绑定 2-方框 $\eta_f$（顶 $1_A$、底 $f_*$、左 $\mathrm{id}_A$、右 $f$）与 $\varepsilon_f$（顶 $f_*$、底 $1_B$、左 $f$、右 $\mathrm{id}_B$），满足竖直复合 $\varepsilon_f \circ \eta_f = U_f$（$f$ 上的水平单位方框）及沿 $f$ 的水平复合 $\rho_{f_*} \circ (\eta_f \odot \varepsilon_f) \circ \lambda_{f_*}^{-1} = \mathrm{id}_{f_*}$。(2) 对偶地，松态射 $f^* : B \dashrightarrow A$ 称为 $f$ 的**共轭**（conjoint），若存在绑定 2-方框 $\tilde{\varepsilon}_f$（顶 $f^*$、底 $1_B$、左 $\mathrm{id}_B$、右 $f$）与 $\tilde{\eta}_f$（顶 $1_A$、底 $f^*$、左 $f$、右 $\mathrm{id}_A$），满足 $\tilde{\varepsilon}_f \circ \tilde{\eta}_f = U_f$ 与 $\lambda_{f^*} \circ (\tilde{\varepsilon}_f \odot \tilde{\eta}_f) \circ \rho_{f^*}^{-1} = \mathrm{id}_{f^*}$（严格二重范畴中简化为直接等式 $\eta_f \odot \varepsilon_f = \mathrm{id}_{f_*}$ 与 $\tilde{\varepsilon}_f \odot \tilde{\eta}_f = \mathrm{id}_{f^*}$）。
>
>   若每条紧态射均同时拥有伴侣与共轭，则称 $\mathbb{D}$ 为**标架双范畴**（framed bicategory）或**装备**（等价于 $(S, T) : \mathbb{D}_1 \to \mathbb{D}_0 \times \mathbb{D}_0$ 是第 16 章的 Grothendieck 纤维化）。若进一步取消二元水平复合的存在性要求、改以多元水平源 $(p_1, \dots, p_n) \Rightarrow q$ 的方框、笛卡尔限制及单位方框来公理化，即得**虚拟装备**（virtual equipment）。

#### 例 18.12（$\mathbb{P}\mathbf{rof}$ 中的可表副函子与自动伴随）

  在 $\mathbb{P}\mathbf{rof}$ 中，任意函子 $F : \mathcal{A} \to \mathcal{B}$ 的伴侣与共轭正是一对**可表副函子**：$F_*(b, a) \coloneqq \mathcal{B}(b, F a)$ 与 $F^*(a, b) \coloneqq \mathcal{B}(F a, b)$。更普遍地，在任意标架双范畴 $\mathbb{D}$ 中，沿 $f$ 水平拼接 $\eta_f \odot \tilde{\eta}_f$ 得单位 $1_A \Rightarrow f_* \odot f^*$（图序：先 $f_*$ 后 $f^*$），拼接 $\tilde{\varepsilon}_f \odot \varepsilon_f$ 得余单位 $f^* \odot f_* \Rightarrow 1_B$，它们自动满足三角恒等式，使 $f_* \dashv f^*$ 成为 $\mathbf{H}(\mathbb{D})$ 中的内部伴随。而在虚拟装备框架下，即使余端不存在（如大范畴或 $\infty$-范畴中的双边离散纤维化模块），仍可统一建立加权极限、逐点 Kan 扩张与米田引理。

## 18.3 单纯集、Kan 复形与拟范畴（$(\infty, 1)$-范畴）

将“等式弱化为可逆高阶胞腔”推向无穷维，即得**$(\infty, 1)$-范畴**（简称 $\infty$-范畴）：它拥有任意 $k \ge 0$ 维态射，且所有 $k \ge 2$ 维态射在弱意义下可逆，从而映射空间不再是集合而是**$\infty$-群胚**。**拟范畴**模型通过一条简洁的几何填补条件，将无穷多层同伦相干公理统一封装于单纯集之中。

> [!NOTE] 定义 18.13（单纯形范畴、单纯集与号角）
> 记**单纯形范畴** $\mathbf{\Delta}$ 为非空有限全序集 $[n] = \{0 < 1 < \dots < n\}$（$n \ge 0$）与保序映射的范畴，由**余面映射** $\delta^i : [n-1] \to [n]$（跳过 $i$）与**余退化映射** $\sigma^j : [n+1] \to [n]$（重复 $j$）生成。预层范畴 $\mathbf{sSet} \coloneqq [\mathbf{\Delta}^{\mathrm{op}}, \mathbf{Set}]$ 中的对象称**单纯集**：$X$ 由集合族 $\{X_n\}_{n \ge 0}$ 及**面映射** $d_i = X(\delta^i) : X_n \to X_{n-1}$、**退化映射** $s_j = X(\sigma^j) : X_n \to X_{n+1}$ 构成，满足**单纯恒等式**：
>
> $$
> \begin{aligned}
> d_i d_j &= d_{j-1} d_i \;\; (i < j), \qquad
>     s_i s_j = s_{j+1} s_i \;\; (i \le j), \\
>     d_i s_j &= \begin{cases}
>       s_{j-1} d_i & (i < j), \\
>       \mathrm{id} & (i = j,\; j+1), \\
>       s_j d_{i-1} & (i > j+1).
>     \end{cases}
> \end{aligned}
> $$
>
>   记可表预层 $\Delta[n] \coloneqq \mathbf{y}([n])$ 为**标准 $n$-单纯形**，由米田引理有自然双射 $\operatorname{Hom}_{\mathbf{sSet}}(\Delta[n], X) \cong X_n$；其**边界** $\partial\Delta[n] \subset \Delta[n]$ 是全部 $(n-1)$-面之并，删去内部与第 $k$ 面所得子单纯集称为**$k$-号角** $\Lambda^k[n] \subset \Delta[n]$（$0 < k < n$ 为**内号角**，$k = 0, n$ 为**外号角**）。

视每个 $[n]$ 为偏序范畴 $0 \to 1 \to \dots \to n$，即得嵌入 $\mathbf{\Delta} \hookrightarrow \mathbf{Cat}$ 与**神经函子** $N : \mathbf{Cat} \to \mathbf{sSet}$：$N(\mathcal{C})_n \coloneqq \operatorname{Fun}([n], \mathcal{C}) = \{c_0 \xrightarrow{f_1} \dots \xrightarrow{f_n} c_n\}$，其中 $d_0, d_n$ 删去首尾对象，内面 $d_i$ 复合 $f_{i+1} \circ f_i$，$s_j$ 插入 $\mathrm{id}_{c_j}$。

> [!IMPORTANT] 命题 18.14（神经函子的全忠实性与唯一内号角刻画）
> 神经函子 $N : \mathbf{Cat} \to \mathbf{sSet}$ 是**全忠实的**。进一步，单纯集 $X \in \mathbf{sSet}$ 落入 $N$ 的本质像（$X \cong N(\mathcal{C})$），当且仅当对所有 $n \ge 2$ 及内号角 $0 < k < n$，任意映射 $\Lambda^k[n] \to X$ 均存在**唯一**填补 $\Delta[n] \to X$。

**证明.** **全忠实性**：单纯映射 $\alpha : N(\mathcal{C}) \to N(\mathcal{D})$ 的 $\alpha_0, \alpha_1$ 因与 $d_0, d_1, s_0$ 交换而保持源、靶与恒等态射。对可复合对 $(f, g) \in N(\mathcal{C})_2$，其三面为 $(d_2, d_0, d_1) = (f, g, g \circ f)$；由于 $N(\mathcal{D})_2$ 中以 $(\alpha_1(f), \alpha_1(g))$ 为 $(d_2, d_0)$-面的 2-单纯形唯一且其 $d_1$-面为 $\alpha_1(g) \circ \alpha_1(f)$，与 $d_1$ 交换迫使 $\alpha_1(g \circ f) = \alpha_1(g) \circ \alpha_1(f)$。因 $N(\mathcal{D})_n$ 完全由 $n$ 条脊柱边决定，故 $\alpha = N(F)$ 对唯一函子 $F$ 成立。

  **必要性（$\Rightarrow$）**：设 $X = N(\mathcal{C})$ 且给定 $\varphi : \Lambda^k[n] \to N(\mathcal{C})$（$0 < k < n$）。$n=2, k=1$ 时，$\varphi$ 为可复合对 $(f, g)$，在 $N(\mathcal{C})_2$ 中恰有唯一填补 $(f, g)$（底边 $g \circ f$）。$n \ge 3$ 时，对每条脊柱边 $(i, i+1)$，因 $n+1 \ge 4 > |\{i, i+1, k\}|$，必存在 $m \notin \{i, i+1, k\}$ 使该边落在 $d_m \subset \Lambda^k[n]$ 中，故 $\varphi$ 唯一确定 $n$-链 $\sigma = (f_1, \dots, f_n) \in N(\mathcal{C})_n$。验证 $d_m(\sigma) = \varphi|_{d_m}$（$m \neq k$）只需核对 $d_m$ 的脊柱边：唯一新边为 $(m-1 \to m+1)$（$0 < m < n$），而 2-面 $(m-1, m, m+1)$ 在 $n \ge 4$ 时含于某个 $d_r$（$r \notin \{m-1, m, m+1, k\}$），在 $n=3$ 时为 $d_0$ 或 $d_3$（因 $0 < k < 3$ 均属于 $\Lambda^k[3]$），故该边必等于 $f_{m+1} \circ f_m$，与 $d_m(\sigma)$ 吻合。

  **充分性（$\Leftarrow$）**：设 $X$ 有唯一内号角填补。令 $\operatorname{Ob}(\mathcal{C}) \coloneqq X_0$，$\operatorname{Mor}(\mathcal{C}) \coloneqq X_1$，$\operatorname{dom} = d_1$，$\operatorname{cod} = d_0$，$\mathrm{id}_x \coloneqq s_0(x)$；对可复合对 $(f, g)$，记 $\sigma_{g, f} \in X_2$ 为 $\Lambda^1[2]$-号角 $(f, g)$ 的唯一填补，定义 $g \circ f \coloneqq d_1(\sigma_{g,f})$。由单纯恒等式，$s_0(f)$ 的三面为 $(\mathrm{id}_x, f, f)$，故 $f \circ \mathrm{id}_x = f$；同理 $s_1(f)$ 给出 $\mathrm{id}_y \circ f = f$。对 $x \xrightarrow{f} y \xrightarrow{g} z \xrightarrow{h} w$，拼装相容的 $\Lambda^1[3]$-号角 $(d_3 = \sigma_{g, f},\; d_0 = \sigma_{h, g},\; d_2 = \sigma_{h \circ g, f})$，其唯一填补 $\tau \in X_3$ 的缺面 $d_1(\tau)$ 满足 $(d_2, d_0, d_1)(d_1 \tau) = (g \circ f,\; h,\; (h \circ g) \circ f)$；由 $(g \circ f, h)$ 填补的唯一性必有 $d_1(\tau) = \sigma_{h, g \circ f}$，故 $h \circ (g \circ f) = (h \circ g) \circ f$。最后令 $\theta : X \to N(\mathcal{C})$ 将 $\sigma \in X_n$ 映至其脊柱边 $n$-链：对 $0 < i < n$，子 2-单纯形 $(i-1, i, i+1)$ 是相邻脊柱边的 $\Lambda^1[2]$-填补，故 $\theta$ 是单纯映射且在 $0, 1$ 维为双射；对 $n \ge 2$ 归纳，由 $\operatorname{Hom}(\Lambda^1[n], X) \cong \operatorname{Hom}(\Lambda^1[n], N(\mathcal{C}))$ 及两侧各自的唯一 $\Lambda^1[n]$-填补双射即得 $\theta_n$ 为双射，从而 $X \cong N(\mathcal{C})$。 $\blacksquare$

将命题 18.14 中的“**唯一**填补”放松为“**至少一个**填补”，即从 1-范畴推广至 $(\infty, 1)$-范畴。

> [!NOTE] 定义 18.15（拟范畴与 Kan 复形）
> 设 $\mathcal{C}$ 为单纯集。若对所有 $n \ge 2$ 及**内号角** $0 < k < n$，任意 $\Lambda^k[n] \to \mathcal{C}$ 都**至少存在一个**填补 $\Delta[n] \to \mathcal{C}$（下左图），则称 $\mathcal{C}$ 为**拟范畴**（quasi-category / $\infty$-范畴）；若对所有 $n \ge 2$ 及**全部号角** $0 \le k \le n$（含外号角 $k = 0, n$）均存在填补，则称 $\mathcal{C}$ 为**Kan 复形**（$\infty$-群胚的模型）。
>
> ```mermaid
flowchart LR
    H["Λ^k[n]"] -->|"给定号角"| C["C"]
    H -->|"包含"| D["Δ[n]"]
    D -.->|"存在填补"| C
```

在拟范畴中，填补 $\Lambda^1[2]$ 的底边 $h$ 是候选复合，实心三角形 $\sigma \in \mathcal{C}_2$ 则是见证 $h \simeq g \circ f$ 的 2-胞同伦；高维内号角填补将无穷阶同伦相干性统一编码。对任意拓扑空间 $T$，奇异单纯集 $\mathrm{Sing}(T)_n \coloneqq \operatorname{Hom}_{\mathbf{Top}}(|\Delta^n|, T)$ 皆为 Kan 复形；第 17 章的 Quillen 等价 $|\cdot| : \mathbf{sSet} \dashv \mathbf{Top} : \mathrm{Sing}$ 实现了 Grothendieck 的**同伦假设**（Homotopy Hypothesis）：$\infty$-群胚等价于弱同伦型意义下的拓扑空间。

> [!IMPORTANT] 命题 18.16（拟范畴的同伦范畴 $h\mathcal{C}$）
> 设 $\mathcal{C}$ 为拟范畴。称端点相同的 1-单纯形 $f, g : x \to y$ **同伦**（记 $f \simeq g$），若存在 $\sigma \in \mathcal{C}_2$ 使 $(d_2, d_1, d_0)(\sigma) = (f, g, s_0(y))$。则 $\simeq$ 是等价关系，且对象为 $\mathcal{C}_0$、态射为同伦类 $[f]$、复合定义为 $[g] \circ [f] \coloneqq [d_1(\sigma)]$（$\sigma$ 为 $(f, g)$ 的任意 $\Lambda^1[2]$-填补）构成良定义的 1-范畴，称**同伦范畴** $h\mathcal{C}$。

**证明.** **等价关系**：自反性由 $s_1(f)$ 见证。若 $\sigma$ 见证 $f \simeq g$、$\tau$ 见证 $f \simeq h$，构造相容的 $\Lambda^1[3]$-号角 $(d_3 = \sigma,\; d_2 = \tau,\; d_0 = s_0(s_0(y)))$，任意填补 $\Theta \in \mathcal{C}_3$ 的缺面 $d_1(\Theta)$ 满足 $(d_2, d_1, d_0)(d_1\Theta) = (g, h, s_0(y))$，见证 $g \simeq h$。取 $h = f$ 得对称性，一般情形结合对称性即得传递性。

  **良定义性**：(1) 若 $\sigma, \tau$ 均填补 $(f, g)$ 且底边为 $h, h'$，填补 $\Lambda^1[3]$-号角 $(d_3 = \sigma,\; d_2 = \tau,\; d_0 = s_1(g))$，其 $d_1$-面直接见证 $h \simeq h'$。(2) 若 $\alpha$ 见证 $f \simeq f'$ 且 $\sigma$ 见证 $h \simeq g \circ f$，填补 $\Lambda^1[3]$-号角 $(d_3 = \alpha,\; d_2 = \sigma,\; d_0 = s_0(g))$ 得 $d_1$-面见证 $h$ 亦为 $(f', g)$ 之复合；若 $\beta$ 见证 $g \simeq g'$，填补 $\Lambda^2[3]$-号角 $(d_3 = \sigma,\; d_0 = \beta,\; d_1 = s_1(h))$（公共棱 $g, h, s_0(z)$）得 $d_2$-面见证 $h$ 亦为 $(f, g')$ 之复合。

  **单位律与结合律**：与命题 18.14 完全平行——$s_0(f), s_1(f)$ 见证单位律；填补 $\Lambda^1[3]$-号角 $(d_3 = \sigma_{g,f},\; d_0 = \sigma_{h,g},\; d_2 = \sigma_{h\circ g, f})$ 得 $d_1$-面以 $(g \circ f, h)$ 为腰、$(h \circ g) \circ f$ 为底，由良定义性立得 $[h] \circ ([g] \circ [f]) = ([h] \circ [g]) \circ [f]$。 $\blacksquare$

由此立得拟范畴的两大基本概念：(1) **映射空间** $\mathrm{Map}_{\mathcal{C}}(x, y) \in \mathbf{sSet}$，其 $n$-单纯形为满足 $\sigma(0) = x$ 且 $\sigma|_{\Delta[\{1,\dots,n+1\}]} = \mathrm{const}_y$ 的映射 $\Delta[n+1] \to \mathcal{C}$——它恒为 Kan 复形且满足 $\pi_0(\mathrm{Map}_{\mathcal{C}}(x, y)) \cong \operatorname{Hom}_{h\mathcal{C}}(x, y)$；(2) **等价**，即在 $h\mathcal{C}$ 中为同构的 1-单纯形（等价于具有同伦相干逆）。作为第 16 章 Grothendieck 构造的无穷维推广，拉直/去拉直定理建立了几何纤维化与高阶函子之间的等价桥梁。

> [!IMPORTANT] 定理 18.17（Lurie 拉直/去拉直定理（Straightening–Unstraightening））
> 设 $B$ 为单纯集。称内纤维化 $p : E \to B$ 为**笛卡尔纤维化**，若对 $B$ 中任意 1-单纯形 $f : b \to b'$ 及任意 $y \in E$（$p(y) = b'$），皆存在以 $y$ 为终点的 $p$-笛卡尔提升 $e : x \to y$（即对所有 $n \ge 2$，凡将末棱 $\Delta[\{n-1, n\}]$ 映至 $e$ 的外号角 $\Lambda^n[n] \to E$ 皆存在与 $\Delta[n] \to B$ 相容的相对填补 $\Delta[n] \to E$）。则存在 $\infty$-范畴的等价（由 Quillen 等价诱导）：
>
> $$
> \mathbf{Cart}(B) \;\simeq\; \operatorname{Fun}(B^{\mathrm{op}}, \mathbf{Cat}_\infty),
> $$
>
>   及对偶的 $\mathbf{coCart}(B) \simeq \operatorname{Fun}(B, \mathbf{Cat}_\infty)$；当纤维限制为 Kan 复形（空间 $\infty$-范畴 $\mathcal{S}$）时，特化为右纤维化与 $\infty$-预层的等价 $\mathbf{RFib}(B) \simeq \operatorname{Fun}(B^{\mathrm{op}}, \mathcal{S})$。

借此定理，构造无穷阶相干的 $\infty$-函子 $B^{\mathrm{op}} \to \mathbf{Cat}_\infty$ 只需几何地给出笛卡尔纤维化 $E \to B$，从而大大简化了高阶米田嵌入、极限与 Kan 扩张的构造。

## 18.4 $\infty$-宇宙、稳定 $\infty$-范畴与同伦类型论（HoTT）

拟范畴之外还有完备 Segal 空间、Segal 范畴等多种 $(\infty, 1)$-范畴模型。**$\infty$-宇宙**（$\infty$-cosmos）公理体系借助第 18.1–18.2 节的 2-范畴与虚拟装备语言，统一建立**模型无关**的综合 $\infty$-范畴论。

> [!NOTE] 定义 18.18（$\infty$-宇宙（$\infty$-Cosmos））
> 一个**$\infty$-宇宙** $\mathcal{K}$ 是以拟范畴为映射空间的单纯丰富范畴（每个 $\operatorname{Fun}_{\mathcal{K}}(A, B)$ 为拟范畴），配备一类**等纤维化**（isofibrations） $A \twoheadrightarrow B$，满足：(1) 具有终对象、积、等纤维化拉回、可数等纤维化塔极限及被任意单纯集 $S$ 余张量的幂对象 $A^S$（皆为单纯丰富极限）；(2) 等纤维化包含一切同构与到终对象的态射，在复合、拉回、积、可数塔极限及对单纯集单态射的 Leibniz 余张量下封闭，且对任意对象 $X$，协变映射空间函子 $\operatorname{Fun}_{\mathcal{K}}(X, -) : \mathcal{K} \to \mathbf{qCat}$ 将等纤维化映为拟范畴的等纤维化。

$\mathbf{qCat}$、$\mathbf{CSS}$、Segal 范畴与笛卡尔纤维化宇宙均满足定义 18.18。对每个映射拟范畴取 $h\operatorname{Fun}_{\mathcal{K}}(A, B)$，便得到严格 2-范畴——**同伦 2-范畴** $h_*\mathcal{K}$。在这一公理体系中，$\infty$-范畴间的**伴随**精确等价于 $h_*\mathcal{K}$ 中的**内部伴随**（定义 18.6）；再借助 $A^{\Delta[1]}$ 与拉回构造逗号 $\infty$-范畴，$\mathcal{K}$ 自动生成模块的**虚拟装备**（定义 18.11），由此可模型无关地建立 $\infty$-米田引理、极限与逐点 Kan 扩张。

### 18.4.1 稳定 $\infty$-范畴与导出范畴的完善

回想第 10 章的阿贝尔范畴与第 17 章的导出范畴：在经典 Verdier 三角范畴 $D(\mathbf{Mod}_R)$ 中，映射锥 $\operatorname{Cone}(f)$ 仅在非典范同构意义下存在，导致取映射锥**不具函子性**。**稳定 $\infty$-范畴**从根本上解决了这一问题。

> [!NOTE] 定义 18.19（稳定 $\infty$-范畴）
> 称 $\infty$-范畴 $\mathcal{C}$ 为**稳定的**（stable），若：(1) $\mathcal{C}$ 带基点（有零对象 $0$）；(2) 任意态射 $f : X \to Y$ 均存在**纤维** $\mathrm{fib}(f)$（沿 $0 \to Y$ 拉回）与**余纤维** $\mathrm{cofib}(f)$（沿 $X \to 0$ 推出）；(3) 交换方框是**拉回方框**当且仅当它是**推出方框**。等价地，$\mathcal{C}$ 带基点、有有限极限与余极限，且悬垂函子 $\Sigma$（$0 \leftarrow X \to 0$ 之推出）与环路函子 $\Omega$（$0 \to Y \leftarrow 0$ 之拉回）互为等价：$\Sigma : \mathcal{C} \simeq \mathcal{C} : \Omega$。

> [!IMPORTANT] 定理 18.20（稳定 $\infty$-范畴的同伦范畴是三角范畴）
> 若 $\mathcal{C}$ 为稳定 $\infty$-范畴，则其同伦范畴 $h\mathcal{C}$ 典范地是**三角范畴**：平移自等价为 $[1] \coloneqq h\Sigma$，特异三角形由余纤维序列 $X \xrightarrow{f} Y \to \mathrm{cofib}(f) \to \Sigma X$ 诱导。且在 $\mathcal{C}$ 中，取映射锥（余纤维）成为典范的 $\infty$-函子 $\mathrm{cofib} : \operatorname{Fun}(\Delta[1], \mathcal{C}) \to \mathcal{C}$。

因为 $\mathcal{C}$ 保留了见证复合为零的同伦 2-胞，余纤维作为同伦推出在可缩选择空间意义下唯一。链复形的导出 $\infty$-范畴 $\mathcal{D}(R)$（其同伦范畴即经典 $D(\mathbf{Mod}_R)$）与代数拓扑的**谱 $\infty$-范畴 $\mathbf{Sp}$**（$\mathcal{S}_*$ 的泛稳定化）是稳定 $\infty$-范畴的两类核心例子。

### 18.4.2 $\infty$-Topos、$\infty$-层、$\infty$-Giraud 刻画与单价对象分类子

正如第 11 章将集合论升维为 1-层与 Grothendieck Topos、第 16 章将层升维为满足余圈下降的叠（1-截断），在 $(\infty, 1)$-范畴层面，将层取值于空间 $\infty$-范畴 $\mathcal{S}$（$\infty$-群胚）便得到 Lurie 的**$\infty$-Topos** 理论，并最终闭合第 16 章所预告的“HoTT 与 $\infty$-Topos 语义桥梁”。

> [!NOTE] 定义 18.21（$\infty$-预层、$\infty$-层（\v{C}ech 下降与超下降）与 $\infty$-Topos）
> 设 $\mathcal{C}$ 为小 $\infty$-范畴，其**$\infty$-预层范畴**定义为 $\mathcal{P}(\mathcal{C}) \coloneqq \operatorname{Fun}(\mathcal{C}^{\mathrm{op}}, \mathcal{S})$。设在 $h\mathcal{C}$ 上赋予 Grothendieck 拓扑 $J$：
>
> 1. 称 $F \in \mathcal{P}(\mathcal{C})$ 为**$\infty$-层**（满足**\v{C}ech 下降**），若对任意覆盖筛 $S \hookrightarrow \mathbf{y}(U)$，限制映射 $F(U) \to \lim_{V \in S^{\mathrm{op}}} F(V)$ 是 $\mathcal{S}$ 中的等价。具体对覆盖族 $\{U_i \to U\}$ 及其在 $\mathcal{P}(\mathcal{C})$ 中的 \v{C}ech 神经 $U_\bullet$（当 $\mathcal{C}$ 具拉回时 $U_n = \coprod \mathbf{y}(U_{i_0} \times_U \cdots \times_U U_{i_n})$，从而 $F(U_n) \simeq \prod F(U_{i_0} \times_U \cdots \times_U U_{i_n})$），这化为同伦极限总化条件：
>
> $$
> F(U) \;\xrightarrow{\;\sim\;}\; \lim_{[n] \in \mathbf{\Delta}} F(U_n).
> $$
>
>     该式同时统一编码了 0-维截面粘合（层）、1-维对象余圈粘合（叠）以及一切高维相干同伦粘合。若进一步对所有**超覆盖**（hypercovers $V_\bullet \to U$）皆满足 $F(U) \xrightarrow{\sim} \lim_{\mathbf{\Delta}} F(V_n)$，称 $F$ 满足**超下降**（hyperdescent），构成**超完备 $\infty$-Topos** $\mathbf{Sh}^{\mathrm{hyp}}(\mathcal{C}, J)$（注意对无穷维拓扑空间，$\mathbf{Sh}(\mathcal{C}, J)$ 未必自动超完备）。
> 2. 称 $\infty$-范畴 $\mathcal{X}$ 为**（Grothendieck）$\infty$-Topos**，若它等价于某个预层范畴 $\mathcal{P}(\mathcal{C})$ 的可及左正合反射局部化（左伴随层化函子 $L : \mathcal{P}(\mathcal{C}) \to \mathcal{X}$ 保持有限极限）。

与第 11 章定理 11.14 精确平行，Lurie 证明了 $\infty$-Topos 的内蕴公理刻画：

> [!IMPORTANT] 定理 18.22（Lurie $\infty$-Giraud 刻画定理）
> 一个可表示 $\infty$-范畴 $\mathcal{X}$（见下节）是 $\infty$-Topos，**当且仅当**满足以下三条高阶 Giraud 公理：
>
> 1. **余极限泛性**：$\mathcal{X}$ 中一切小余极限在沿任意态射拉回下保持不变；
> 2. **余积不交性**：$\mathcal{X}$ 中所有小余积皆不交（对 $i \neq j$ 有 $X_i \times_{\coprod X_k} X_j \simeq \emptyset$）；
> 3. **群胚对象有效性**：$\mathcal{X}$ 中每个**群胚对象** $U_\bullet : N(\mathbf{\Delta})^{\mathrm{op}} \to \mathcal{X}$ 都是**有效的**——即 $U_\bullet$ 恰为其几何实现（余极限）$U_0 \to |U_\bullet| = \operatorname{colim}_{\mathbf{\Delta}^{\mathrm{op}}} U_\bullet$ 的 \v{C}ech 神经（将 1-Topos 中的有效等价关系升维至 $\infty$-群胚）。

> [!IMPORTANT] 命题 18.23（$\infty$-Topos 中的单价对象分类子 $\mathcal{U}_\kappa$）
> 在 1-Topos 中，子对象分类子 $\Omega$ 分类单态射（$(-1)$-截断态射）。在任意 $\infty$-Topos $\mathcal{X}$ 中，对每个足够大的正则基数 $\kappa$，存在**对象分类子**（object classifier）$\mathcal{U}_\kappa \in \mathcal{X}$ 连同万有族 $\tilde{\mathcal{U}}_\kappa \to \mathcal{U}_\kappa$，使得对任意对象 $X \in \mathcal{X}$，沿万有族拉回诱导出空间等价：
>
> $$
> \mathrm{Map}_{\mathcal{X}}(X, \mathcal{U}_\kappa) \;\xrightarrow{\;\sim\;}\; (\mathcal{X}/X)^{\simeq}_{\kappa}
> $$
>
>   （右端为 $X$ 上相对 $\kappa$-紧态射构成的极大 $\infty$-群胚，即高阶纤维丛/依值类型族）。更重要的是，万有族 $\tilde{\mathcal{U}}_\kappa \to \mathcal{U}_\kappa$ 自动满足**单价性**（univalence）：两个纤维之间的等价空间与底空间 $\mathcal{U}_\kappa$ 上的路径空间等价。由此（取强不可达基数 $\kappa$ 以保证宇宙对 $\Pi$-类型封闭，并结合严格化定理），**每一个 Grothendieck $\infty$-Topos 都是配备单价宇宙的同伦类型论（HoTT）的可靠语义模型**。

### 18.4.3 可表示 $\infty$-范畴、对称幺半 $\infty$-范畴与 $(\infty, n)$-范畴展望

将第 14 章局部可表示范畴、第 6–7 章伴随与单子性以及第 12、14 章幺半与算畴结构全面提升到 $\infty$-范畴层面，构成了当代高阶代数的标准骨架：

> [!IMPORTANT] 定理 18.24（可表示 $\infty$-范畴 $\mathcal{P}\mathrm{r}^L$：$\infty$-伴随定理与 Barr–Beck–Lurie 定理）
> 称 $\infty$-范畴 $\mathcal{C}$ 为**可表示 $\infty$-范畴**（presentable $\infty$-category），若它可及且余完备（记可表示 $\infty$-范畴与保小余极限函子构成的 $\infty$-范畴为 $\mathcal{P}\mathrm{r}^L$，典型成员含 $\mathcal{S}$、$\mathbf{Sp}$ 及一切 $\infty$-Topos）。
>
> 1. **$\infty$-伴随函子定理（Lurie AFT）**：设 $\mathcal{C}, \mathcal{D} \in \mathcal{P}\mathrm{r}^L$。则 $\infty$-函子 $F : \mathcal{C} \to \mathcal{D}$ 存在右伴随 $\iff F$ 保持所有小余极限；函子 $G : \mathcal{D} \to \mathcal{C}$ 存在左伴随 $\iff G$ 可及且保持所有小极限。
> 2. **Barr–Beck–Lurie 单子性定理**：设 $U : \mathcal{D} \to \mathcal{C}$ 为 $\infty$-范畴间的右伴随函子（诱导同伦相干单子 $T$）。则 $U$ 是单子性的（$\mathcal{D} \simeq \mathrm{LMod}_T(\mathcal{C})$），**当且仅当** $U$ 保守（反映等价），且 $\mathcal{D}$ 存在一切 $U$-分裂单纯对象（$U$-split simplicial objects）的几何实现并被 $U$ 保持（将第 7 章的分裂余等化子推广至全体单纯维数）。

> [!NOTE] 定义 18.25（对称幺半 $\infty$-范畴与 $\infty$-算畴）
> 记 $\mathbf{Fin}_*$ 为有限带基点集 $\langle n \rangle = \{*, 1, \dots, n\}$ 与保基点映射构成的范畴；称映射 $\alpha : \langle m \rangle \to \langle n \rangle$ 为**惰性态射**（inert），若每个 $j \in \{1, \dots, n\}$ 的原像恰为单点（特例为投影 $\rho^i : \langle n \rangle \to \langle 1 \rangle$，仅把 $i$ 映至 $1$、其余映至 $*$）。
>
> 1. **对称幺半 $\infty$-范畴**是一条余笛卡尔纤维化 $p : \mathcal{C}^\otimes \to N(\mathbf{Fin}_*)$，满足 **Segal 条件**：对每个 $n \ge 0$，惰性投影族 $(\rho^i)_{i=1}^n$ 诱导等价 $\mathcal{C}^\otimes_{\langle n \rangle} \xrightarrow{\sim} (\mathcal{C}^\otimes_{\langle 1 \rangle})^n$（记底层 $\infty$-范畴 $\mathcal{C} \coloneqq \mathcal{C}^\otimes_{\langle 1 \rangle}$，活性映射 $\langle 2 \rangle \to \langle 1 \rangle$ 编码张量积 $\otimes$）。
> 2. **$\infty$-算畴**（$\infty$-operad）放宽为内纤维化 $p : \mathcal{O}^\otimes \to N(\mathbf{Fin}_*)$，仅要求惰性态射具余笛卡尔提升，且映射空间与纤维满足 Segal 分解。它在 $\infty$-范畴中统一封装了 $E_n$-与 $E_\infty$-代数（如交换环谱与导出代数几何基础，衔接第 14 章算畴）。

> **注 18.26（$(\infty, n)$-范畴与配边假设展望）**：
  若进一步允许 $1 \le k \le n$ 维态射均不可逆、仅要求所有 $k > n$ 维态射弱可逆，即得**$(\infty, n)$-范畴**（常用 $n$-重完备 Segal 空间建模）。这一高阶语言在几何拓扑中的高峰是 **Baez–Dolan–Lurie 配边假设**（Cobordism Hypothesis，呼应卷五·第 12 章）：具框 $n$-维拓展配边 $(\infty, n)$-范畴 $\mathbf{Bord}_n^{\mathrm{fr}}$（以 $0$-维点、$1$-维流形直至 $n$-维带角配边为各阶胞腔）是由单个完全可对偶对象自由生成的带对偶对称幺半 $(\infty, n)$-范畴；因此对任意对称幺半 $(\infty, n)$-范畴 $\mathcal{C}$，赋框拓展拓扑量子场论（TQFT）构成的空间等价于 $\mathcal{C}$ 中**完全可对偶对象**（fully dualizable objects）的极大 $\infty$-群胚：
  
$$
\operatorname{Fun}^{\otimes}\bigl(\mathbf{Bord}_n^{\mathrm{fr}},\, \mathcal{C}\bigr) \;\simeq\; (\mathcal{C}^{\mathrm{fd}})^{\simeq}.
$$

### 18.4.4 同伦类型论（HoTT）、单价公理与高阶归纳类型

第 9 章的 Curry–Howard–Lambek 对应打通了简单类型论与笛卡尔闭范畴，第 16 章将依值类型接入纤维化。**同伦类型论**（HoTT）在此基础上更进一步：Martin-Löf 依值类型论中的**等式类型**天然构成 $\infty$-群胚的合成语言。

> [!NOTE] 定义 18.27（Martin-Löf 等式类型、路径归纳与输运）
> 对类型 $A : \mathcal{U}$ 与 $x, y : A$，有**等式类型（路径类型）** $\mathrm{Id}_A(x, y)$（简记 $x =_A y$），配备构造子 $\mathrm{refl}_x : x =_A x$ 及**路径归纳（$J$-消去子）**：对任意族 $C : \prod_{x, y : A} (x =_A y) \to \mathcal{U}$ 与 $c : \prod_{x : A} C(x, x, \mathrm{refl}_x)$，存在项
>
> $$
> J(C, c) : \prod_{x, y : A}\prod_{p : x =_A y} C(x, y, p),
>     \qquad J(C, c)(x, x, \mathrm{refl}_x) \equiv c(x).
> $$
>
>   特取 $C(x, y, p) \coloneqq P(x) \to P(y)$ 与 $c(x) \coloneqq \mathrm{id}_{P(x)}$（对任意 $P : A \to \mathcal{U}$），立得**输运**（transport）算子 $\mathrm{transport}^P : (x =_A y) \to P(x) \to P(y)$，满足 $\mathrm{transport}^P(\mathrm{refl}_x) \equiv \mathrm{id}_{P(x)}$。

在同伦诠释下，类型 $A$ 是 $\infty$-群胚，元素是点，$p : x =_A y$ 是**道路**，高阶等式 $\alpha : p = q$ 是道路间**同伦**；类型族 $P : A \to \mathcal{U}$ 是纤维化，$\mathrm{transport}^P$ 即道路提升。仅凭 $J$-规则（不假定 UIP），即可定义道路逆 $p^{-1}$ 与串联 $p \cdot q$ 并在高阶路径意义下证明群胚定律——每个类型自动成为弱 $\infty$-群胚（见表 18.2）。

  
  
**表 18.2：同伦类型论（HoTT）的“罗塞塔石碑”对照表**

  
  
| 依值类型论 | 拓扑与同伦论 | 高阶范畴论 |
| --- | --- | --- |
| 类型 $A : \mathcal{U}$ | 拓扑空间 / 弱同伦型 | $\infty$-群胚（Kan 复形） |
| 元素 $x : A$ | 空间中的点 | 0-单纯形（对象） |
| 等式 $p : x =_A y$ | 从 $x$ 到 $y$ 的道路 | 可逆 1-态射 |
| 高阶等式 $\alpha : p = q$ | 道路间的同伦 | 2-态射（依此类推） |
| 类型族 $P : A \to \mathcal{U}$ | 纤维化 $E \to A$ | 函子 $A \to \mathcal{S}$ |
| $\mathrm{transport}^P(p)$ | 纤维化道路提升 | 纤维间的等价转移 |
| $\sum_{x:A} P(x)$ / $\prod_{x:A} P(x)$ | 全空间 / 截面空间 | Grothendieck 构造 / 极限 |

  

对宇宙 $\mathcal{U}$ 中任意类型 $A, B : \mathcal{U}$，路径归纳给出典范映射 $\mathrm{idtoeqv}_{A,B} : (A =_{\mathcal{U}} B) \to (A \simeq B)$（$\mathrm{refl}_A \mapsto \mathrm{id}_A$）。

> [!NOTE] 定义 18.28（Voevodsky 单价公理（Univalence Axiom））
> 对任意 $A, B : \mathcal{U}$，映射 $\mathrm{idtoeqv}_{A, B} : (A =_{\mathcal{U}} B) \to (A \simeq B)$ 本身是**等价**，记其逆为 $\mathrm{ua} : (A \simeq B) \to (A =_{\mathcal{U}} B)$，即 $(A =_{\mathcal{U}} B) \simeq (A \simeq B)$。

由此对任意性质 $P : \mathcal{U} \to \mathcal{U}$ 与等价 $e : A \simeq B$，经由 $\mathrm{transport}^P(\mathrm{ua}(e))$ 立得 $P(A) \simeq P(B)$。**“等价结构不可区分”由此成为形式定理**，等价下不保持的“恶”性质在基础层被自然排除。

为了在同伦类型论中精确区分“逻辑命题”、“普通集合”、“1-群胚”与一般高阶空间，Voevodsky 引入了按路径空间复杂性归纳分级的**同伦层级**（$h$-levels）：

> [!NOTE] 定义 18.29（同伦层级（$h$-levels）与 $n$-截断）
> 对整数 $n \ge -2$，递归定义类型 $A : \mathcal{U}$ 为**$n$-类型**（$n$-truncated type）：
>
> - $(-2)$-类型（**可缩类型**，contractible）：$\mathrm{isContr}(A) \coloneqq \sum_{a : A} \prod_{x : A} (a =_A x)$（恰含唯一中心点且与一切点有道路相连）；
> - $(n+1)$-类型：$\mathrm{isType}_{n+1}(A) \coloneqq \prod_{x, y : A} \mathrm{isType}_n(x =_A y)$。
>
>   低维层级与经典数学对象精确对应：
>
> - $(-1)$-类型称**纯命题**（`hProp`）：等价于 $\prod_{x, y : A} (x =_A y)$（至多一个元素，忽略证明差异）；
> - $0$-类型称**集合**（`hSet`）：平行路径彼此唯一相等（满足 UIP，如 $\mathbb{N}, \mathbb{Z}$）；
> - $1$-类型对应 1-群胚（如圆周 $S^1$ 与分类空间 $BG$），一般 $n$-类型对应 $n$-群胚。
>
>   借助高阶归纳类型，每个类型 $A$ 皆可作**$n$-截断** $\|A\|_n$（杀掉所有 $> n$ 维同伦信息，左伴随于 $n$-类型子宇宙包含）；特别地，$\|A\|_{-1}$ 给出直觉主义存在量词，$\|A\|_0$ 给出连通分支集合，从而定义带基点类型的**基本群** $\pi_1(A, a_0) \coloneqq \|\Omega(A, a_0)\|_0$（其中 $\Omega(A, a_0) \coloneqq (a_0 =_A a_0)$），其群乘法由路径串联经 $0$-截断诱导给出。

引入允许同时自由生成点与高阶路径的**高阶归纳类型**（HITs）——以圆周 $S^1$（由点构造子 $\mathrm{base} : S^1$ 与路径构造子 $\mathrm{loop} : \mathrm{base} =_{S^1} \mathrm{base}$ 自由生成）为原型——利用单价公理与编码–解码法，无需实数或点集拓扑即可在纯类型论中严格证明代数拓扑的以下基础定理（对照卷五·第 9 章拓扑证法）：

> [!IMPORTANT] 定理 18.30（圆周基本群 $\pi_1(S^1) \cong \mathbb{Z}$（Encode–Decode 证明））
> 在配备单价公理与圆周高阶归纳类型 $S^1$ 的同伦类型论中，成立环路空间类型等价 $\Omega(S^1, \mathrm{base}) \simeq \mathbb{Z}$，且该等价将路径串联映为整数加法，从而诱导基本群的群同构 $\pi_1(S^1, \mathrm{base}) \cong \mathbb{Z}$。

**编码–解码（Encode–Decode）完整证明.** 1. **构造万有覆叠纤维化 $\mathrm{Code} : S^1 \to \mathcal{U}$**：利用 $S^1$ 的递归原理与单价公理 $\mathrm{ua}$，定义
    
$$
\mathrm{Code}(\mathrm{base}) \coloneqq \mathbb{Z}, \qquad
      \mathrm{ap}_{\mathrm{Code}}(\mathrm{loop}) \coloneqq \mathrm{ua}(\mathrm{succ}_\mathbb{Z}),
$$

    其中 $\mathrm{succ}_\mathbb{Z} : \mathbb{Z} \xrightarrow{\simeq} \mathbb{Z}$ 为后继等价 $n \mapsto n + 1$。由单价计算律得 $\mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}, n) = n + 1$ 与 $\mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}^{-1}, n) = n - 1$。
2. **编码映射 $\mathrm{encode}$**：对任意 $x : S^1$，定义绕数计算映射
    
$$
\mathrm{encode}_x : (\mathrm{base} =_{S^1} x) \to \mathrm{Code}(x), \qquad
      \mathrm{encode}_x(p) \coloneqq \mathrm{transport}^{\mathrm{Code}}(p, 0).
$$
3. **解码映射 $\mathrm{decode}$**：借 $S^1$-归纳构造 $\mathrm{decode}_x : \mathrm{Code}(x) \to (\mathrm{base} =_{S^1} x)$：在 $\mathrm{base}$ 处令 $\mathrm{decode}_{\mathrm{base}}(n) \coloneqq \mathrm{loop}^n$（对 $n \ge 0$ 为 $n$ 次串联 $\mathrm{loop}$，对 $n < 0$ 为 $|n|$ 次串联 $\mathrm{loop}^{-1}$）；沿 $\mathrm{loop}$ 的依值路径相干条件（结合单价公理导出的函数外延性）化为验证对一切 $n : \mathbb{Z}$ 均有 $\mathrm{loop}^{n-1} \cdot \mathrm{loop} = \mathrm{loop}^n$，由串联定义与群胚律直接成立。
4. **双向互逆**：一方面，欲证 $\prod_{x:S^1}\prod_{p:\mathrm{base}=x} \mathrm{decode}_x(\mathrm{encode}_x(p)) = p$，由**路径归纳 $J$**（定义 18.27）只需检验 $x \equiv \mathrm{base},\, p \equiv \mathrm{refl}_{\mathrm{base}}$，而 $\mathrm{decode}_{\mathrm{base}}(\mathrm{encode}_{\mathrm{base}}(\mathrm{refl})) = \mathrm{decode}_{\mathrm{base}}(0) = \mathrm{refl}$ 平凡成立；另一方面，对任意 $n : \mathbb{Z}$，由整数归纳（$n = 0$ 及 $\pm 1$ 步进）结合 $\mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}^{\pm 1}, k) = k \pm 1$ 立得 $\mathrm{encode}_{\mathrm{base}}(\mathrm{loop}^n) = n$。
5. **群同构验证**：在 $\mathrm{base}$ 处固定任意 $m : \mathbb{Z}$，对 $n : \mathbb{Z}$ 施整数归纳验证 $\mathrm{decode}_{\mathrm{base}}(m + n) = \mathrm{decode}_{\mathrm{base}}(m) \cdot \mathrm{decode}_{\mathrm{base}}(n)$。当 $n = 0$ 时，由路径串联右单位律即有 $\mathrm{loop}^m = \mathrm{loop}^m \cdot \mathrm{refl}_{\mathrm{base}}$；利用第 3 步的 $\mathrm{loop}^{k-1} \cdot \mathrm{loop} = \mathrm{loop}^k$（两端右并 $\mathrm{loop}^{-1}$ 即得 $\mathrm{loop}^{k-1} = \mathrm{loop}^k \cdot \mathrm{loop}^{-1}$）与路径串联结合律，归纳步 $n \mapsto n \pm 1$ 立即给出
    
$$
\mathrm{loop}^{m + (n \pm 1)} = \mathrm{loop}^{m+n} \cdot \mathrm{loop}^{\pm 1}
      = (\mathrm{loop}^m \cdot \mathrm{loop}^n) \cdot \mathrm{loop}^{\pm 1}
      = \mathrm{loop}^m \cdot \mathrm{loop}^{n \pm 1}.
$$

    结合第 4 步的双向互逆性，对任意环路 $p, q : \Omega(S^1, \mathrm{base})$ 均有 $\mathrm{encode}_{\mathrm{base}}(p \cdot q) = \mathrm{encode}_{\mathrm{base}}(p) + \mathrm{encode}_{\mathrm{base}}(q)$ 与 $\mathrm{encode}_{\mathrm{base}}(\mathrm{refl}_{\mathrm{base}}) = 0$。

  故 $(\mathrm{base} =_{S^1} \mathrm{base}) \simeq \mathbb{Z}$ 为保持乘法与单位元的等价；又因 $\mathbb{Z}$ 是 $0$-类型（`hSet`），$0$-截断映射 $\Omega(S^1, \mathrm{base}) \to \|\Omega(S^1, \mathrm{base})\|_0$ 本身已是等价，由此即得群同构 $\pi_1(S^1, \mathrm{base}) = \|\Omega(S^1, \mathrm{base})\|_0 \cong \mathbb{Z}$。 $\blacksquare$

> [!WARNING] 高阶范畴论三大认知陷阱
> 1. **“恶”性质**（evil）**与等价不变性**：在 2-与 $\infty$-范畴中，**0-胞只谈等价，1-胞只谈可逆 2-胞**。断言“对象恰有 1 个”或“两函子严格相等”皆属等价下不保持的**“恶”性质**（evil）；合法高阶定义必具等价不变性，单价公理则从基础层排除了此类性质。
> 2. **混淆“双范畴”与“二重范畴”**：双范畴（bicategory）是仅有一类 1-胞与球形 2-胞的弱 2-范畴；二重范畴（double category）同时拥有紧/松两类 1-胞与方形 2-胞。在 $\mathbb{S}\mathbf{pan}$、$\mathbb{C}\mathbf{ospan}$、$\mathbb{P}\mathbf{rof}$ 与 $\mathbb{R}\mathbf{ing}$ 中若退化为双范畴，将丢失紧态射方向与装备结构。
> 3. **内号角与外号角的本质分野**：$\Lambda^1[2]$ 给定 $f, g$，填补仅给出复合 $h \simeq g \circ f$；而外号角 $\Lambda^0[2]$ 取 $0 \to 1$ 为 $f : x \to y$、$0 \to 2$ 为 $\mathrm{id}_x$，填补必给出左逆 $g$ 使 $g \circ f \simeq \mathrm{id}_x$（$\Lambda^2[2]$ 给出右逆）。故**仅填内号角得 $(\infty, 1)$-范畴，放开外号角则令一切 1-态射可逆而坍缩为 Kan 复形**。

——

#### 代码与类型镜像：单纯神经检测器（TS）与路径归纳（Haskell）

用 TypeScript 实现二维单纯集校验、有限范畴神经构造与 $\Lambda^1[2]$ 内号角分类：

```typescript
// 二维截断单纯集: d1(0,e)=cod, d1(1,e)=dom
interface SimplicialSet2 {
  readonly s0: readonly string[]; readonly s1: readonly string[];
  readonly s2: readonly string[];
  d1(i: 0 | 1, e: string): string;
  d2(i: 0 | 1 | 2, t: string): string;
  deg0(v: string): string; deg1(j: 0 | 1, e: string): string;
}
// 检验低维单纯恒等式
function verifySimplicial2(X: SimplicialSet2): boolean {
  for (const v of X.s0) {
    const idv = X.deg0(v);
    if (X.d1(0, idv) !== v || X.d1(1, idv) !== v) return false;
    if (X.deg1(0, idv) !== X.deg1(1, idv)) return false;
  }
  for (const e of X.s1) {
    const t0 = X.deg1(0, e), t1 = X.deg1(1, e);
    if (X.d2(0, t0) !== e || X.d2(1, t0) !== e) return false;
    if (X.d2(2, t0) !== X.deg0(X.d1(1, e))) return false;
    if (X.d2(0, t1) !== X.deg0(X.d1(0, e))) return false;
    if (X.d2(1, t1) !== e || X.d2(2, t1) !== e) return false;
  }
  for (const t of X.s2) {
    if (X.d1(0, X.d2(1, t)) !== X.d1(0, X.d2(0, t))) return false;
    if (X.d1(0, X.d2(2, t)) !== X.d1(1, X.d2(0, t))) return false;
    if (X.d1(1, X.d2(2, t)) !== X.d1(1, X.d2(1, t))) return false;
  }
  return true;
}
interface FinCat {
  readonly objs: readonly string[];
  readonly mors: readonly string[];
  src(f: string): string;  tgt(f: string): string;
  idOf(a: string): string; comp(g: string, f: string): string;
}
// 构造有限 1-范畴的二维神经 N(C) 并检测内号角 Lambda1[2] 填补
function nerve2(C: FinCat): SimplicialSet2 {
  const s2: string[] = [];
  for (const f of C.mors) for (const g of C.mors)
    if (C.tgt(f) === C.src(g)) s2.push(`${f};${g}`);
  return {
    s0: C.objs, s1: C.mors, s2,
    d1: (i, e) => (i === 0 ? C.tgt(e) : C.src(e)),
    d2: (i, t) => {
      const [f, g] = t.split(";");
      return i === 2 ? f : i === 0 ? g : C.comp(g, f);
    },
    deg0: (v) => C.idOf(v),
    deg1: (j, e) => (j === 0 ? `${C.idOf(C.src(e))};${e}`
                             : `${e};${C.idOf(C.tgt(e))}`),
  };
}
function innerHornFillers(X: SimplicialSet2, f: string, g: string) {
  if (X.d1(0, f) !== X.d1(1, g)) return [];
  return X.s2.filter((t) => X.d2(2, t) === f && X.d2(0, t) === g);
}
function classifyInnerHorns(X: SimplicialSet2) {
  let allUnique = true;
  for (const f of X.s1) for (const g of X.s1) {
    if (X.d1(0, f) !== X.d1(1, g)) continue;
    const n = innerHornFillers(X, f, g).length;
    if (n === 0) return "incomplete";
    if (n > 1) allUnique = false;
  }
  return allUnique ? "nerve-unique" : "quasicat-exists";
}
```

  再用 Haskell GADT 编码 `Id a b` 与 `elimJ`，导出输运、Leibniz 等式、逆、串联与群胚律：

```haskell
{-# LANGUAGE GADTs, RankNTypes #-}
-- 等式类型 (路径类型) 与路径归纳 (J 消去子)
data Id a b where Refl :: Id a a
instance Eq (Id a b) where Refl == Refl = True
elimJ :: (forall x. c x x) -> Id a b -> c a b
elimJ base Refl = base
-- 输运 transport / subst 与 Leibniz 等式等价
newtype Lift f a b = Lift { unLift :: f a -> f b }
transport, subst :: Id a b -> f a -> f b
transport p = unLift (elimJ (Lift id) p)
subst = transport
newtype EqL a b = EqL { runEqL :: forall f. f a -> f b }
toLeibniz :: Id a b -> EqL a b
toLeibniz p = EqL (transport p)
fromLeibniz :: EqL a b -> Id a b
fromLeibniz (EqL h) = h Refl
-- 仅由 elimJ 导出道路逆 (对称性) 与串联 (传递性)
newtype FlipId a b = FlipId { unFlip :: Id b a }
inv :: Id a b -> Id b a
inv p = unFlip (elimJ (FlipId Refl) p)
newtype Comp c a b = Comp { unComp :: Id b c -> Id a c }
concatP :: Id a b -> Id b c -> Id a c
concatP p = unComp (elimJ (Comp id) p)
-- 群胚定律检验 (单位律、结合律、左右逆律)
lawLeftUnit, lawRightUnit, lawLeftInv, lawRightInv
  :: Id a b -> Bool
lawLeftUnit  p = concatP Refl p == p
lawRightUnit p = concatP p Refl == p
lawLeftInv   p = concatP (inv p) p == Refl
lawRightInv  p = concatP p (inv p) == Refl
lawAssoc :: Id a b -> Id b c -> Id c d -> Bool
lawAssoc p q r = concatP (concatP p q) r == concatP p (concatP q r)
```

  注：Haskell GADT 隐含 UIP（$K$-公理），使 `Id a a` 仅有 `Refl`；HoTT 舍弃 $K$-公理并引入单价与 HITs，才得以构造如 $\pi_1(S^1) \simeq \mathbb{Z}$ 的高阶同伦群。

——

> [!NOTE] 全书结构总结：范畴论的四条主线
> 纵观全书十八章，本卷围绕四个递进层次组织了范畴论的核心框架：
>
> 1. **第一维（普遍性与骨架：第 1–5 章）**：以泛性质、函子、自然变换、米田引理与（余）极限透视构造背后的唯一骨架；
> 2. **第二维（伴随、计算与逻辑：第 6–9 章、第 11 章）**：以伴随、单子/余单子、Kan 扩张、CCC 与 Topos 连接函数式抽象与直觉主义逻辑；
> 3. **第三维（代数、张量与超范畴：第 10 章、第 12–15 章）**：以阿贝尔范畴、幺半弦图、丰富/超范畴、算畴与 ACT 衔接同调、量子与开放系统；
> 4. **第四维（纤维化、同伦与高阶：第 16–18 章）**：沿纤维化、依值类型、导出与模型范畴升维，在二重/$\infty$-范畴与单价 HoTT 中将“等价即相等”确立为基本公理。
>
>   上述四条主线贯通代数、几何、拓扑、理论物理与程序设计语言，也是后续各卷（分析、代数、几何、计算理论与计算数学）共同使用的结构语言。

## 本章习题

1. **18.1** **[基础]**  **配偶对应的粘贴函子性与 Beck–Chevalley 2-胞**：设 $\mathcal{K}$ 为严格 2-范畴，给定三对内部伴随 $l_i \dashv r_i$（$l_i : a_i \to b_i$，$i = 1, 2, 3$）及两张可水平拼接的方框 $\alpha : l_2 g_1 \Rightarrow f_1 l_1$ 与 $\alpha' : l_3 g_2 \Rightarrow f_2 l_2$（$g_1 : a_1 \to a_2, g_2 : a_2 \to a_3$，$f_1 : b_1 \to b_2, f_2 : b_2 \to b_3$）。(1) 证明定理 18.7 保持水平粘贴：$\Phi\bigl((f_2 * \alpha) \cdot (\alpha' * g_1)\bigr) = (\Phi(\alpha') * f_1) \cdot (g_2 * \Phi(\alpha))$；(2) 在 $\mathbf{Cat}$ 中，设集合拉回方框满足 $f \circ q = g \circ p$（$p : P \to B,\; q : P \to A,\; f : A \to C,\; g : B \to C$），利用切片范畴上的伴随 $\Sigma_q \dashv q^*$ 与 $\Sigma_g \dashv g^*$，对典范同构 $\alpha : \Sigma_g \Sigma_p \xRightarrow{\cong} \Sigma_f \Sigma_q$ 写出其配偶（Beck–Chevalley 2-胞）$\Phi(\alpha) : \Sigma_p q^* \Rightarrow g^* \Sigma_f$，并由拉回粘贴引理证明它必为自然同构。
2. **18.2** **[基础]**  **跨度二重范畴中的伴侣与共轭**：在二重范畴 $\mathbb{S}\mathbf{pan}(\mathbf{Set})$ 中，紧态射为函数 $f : A \to B$，松态射为跨度 $A \leftarrow S \to B$。(1) 对任意函数 $f : A \to B$，显式构造其伴侣跨度 $f_* : A \dashrightarrow B$（提示：$A \xleftarrow{\mathrm{id}_A} A \xrightarrow{f} B$）与共轭跨度 $f^* : B \dashrightarrow A$，写出全部四个绑定 2-方框并验证定义 18.11 的竖直与水平粘贴恒等式；(2) 直接用跨度拉回复合验证 $f_* \dashv f^*$ 是水平双范畴 $\mathbf{Span}(\mathbf{Set})$ 中的内部伴随。
3. **18.3** **[进阶]**  **拟范畴的左同伦与同伦范畴左伴随 $h \dashv N$**：设 $\mathcal{C}$ 为拟范畴。(1) 称两 1-单纯形 $f, g : x \to y$ **左同伦**（记作 $f \simeq_L g$），若存在 $\tau \in \mathcal{C}_2$ 满足 $(d_2, d_1, d_0)(\tau) = (s_0(x), g, f)$。分别利用内号角 $\Lambda^2[3]$ 与 $\Lambda^1[3]$ 证明 $f \simeq_L g$ 当且仅当命题 18.16 中的 $f \simeq g$；(2) 证明任意单纯映射 $F : \mathcal{C} \to \mathcal{D}$ 诱导良定义的函子 $hF : h\mathcal{C} \to h\mathcal{D}$，并验证对任意小范畴 $\mathcal{A}$ 存在自然双射 $\operatorname{Fun}(h\mathcal{C}, \mathcal{A}) \cong \operatorname{Hom}_{\mathbf{sSet}}(\mathcal{C}, N(\mathcal{A}))$（即 $h \dashv N$）。
4. **18.4** **[进阶]**  **神经的 $\Lambda^2[3]$ 结合律与 Kan 复形群胚判定**：(1) 在命题 18.14 的充分性证明中，改用内号角 $\Lambda^2[3]$（保留 $d_0, d_1, d_3$ 面而缺失 $d_2$ 面）给出结合律 $h \circ (g \circ f) = (h \circ g) \circ f$ 的另一条完整证明；(2) 设 $\mathcal{C}$ 为小范畴，证明其神经 $N(\mathcal{C})$ 是 Kan 复形（即全部外号角 $\Lambda^0[n], \Lambda^n[n]$ 亦皆可填补），当且仅当 $\mathcal{C}$ 是一个**群胚**（每条态射均可逆）。
5. **18.5** **[挑战]**  **仅用路径归纳证明等式类型的群胚定律**：在 Martin-Löf 依值类型论中（不假设 UIP / $K$-公理），仅使用 $\mathrm{refl}$ 与路径归纳规则 $J$（定义 18.27）：(1) 显式构造道路逆 $\mathrm{inv} : \prod_{x,y:A} (x =_A y) \to (y =_A x)$ 与串联 $\cdot : \prod_{x,y,z:A} (x =_A y) \to (y =_A z) \to (x =_A z)$；(2) 构造高阶路径证明单位律 $\mathrm{refl}_x \cdot p = p = p \cdot \mathrm{refl}_y$、结合律 $(p \cdot q) \cdot r = p \cdot (q \cdot r)$ 及逆元律 $p \cdot p^{-1} = \mathrm{refl}_x$、$p^{-1} \cdot p = \mathrm{refl}_y$；(3) 令 $\Omega(A, x_0) \coloneqq (x_0 =_A x_0)$、$\Omega^2(A, x_0) \coloneqq (\mathrm{refl}_{x_0} =_{\Omega(A, x_0)} \mathrm{refl}_{x_0})$，仿照定理 18.2 说明 $\Omega^2(A, x_0)$ 上复合满足路径同伦意义下的交换律。
6. **18.6** **[编程]**  **单纯神经外号角实验与路径函子性验证**：(1) 扩展本章 TypeScript 代码，分别构造三元偏序范畴 $[2] = (0 \to 1 \to 2)$ 与二阶循环群（单对象群胚）$\mathbb{Z}/2\mathbb{Z}$ 的二维神经，运行 `verifySimplicial2` 与 `classifyInnerHorns`；再编写外号角 $\Lambda^0[2]$、$\Lambda^2[2]$ 的填补检测函数，实证检验习题 18.4(2)——$N([2])$ 存在无解外号角，而 $N(\mathbb{Z}/2\mathbb{Z})$ 所有外号角皆有解；(2) 在 Haskell 代码中仅用 `elimJ` 实现同余映射 `cong :: Id a b -> Id (f a) (f b)`，并编写断言检验函子性定律 `cong (concatP p q) == concatP (cong p) (cong q)` 与输运复合律 `transport (concatP p q) == transport q . transport p`（提示：可借 `Proxy f` 消歧并逐元比较）。
