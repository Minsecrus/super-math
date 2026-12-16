# 第 17 章 范畴局部化、导出范畴、三角范畴与模型范畴

> [!TIP] 如何对弱等价作形式求逆而不破坏范畴结构
> 在第 10 章的阿贝尔范畴与同调代数中，反复出现如下现象：模 $M$ 的投射分解 $P_\bullet \to M$ 在链复形范畴 $\mathbf{Ch}(\mathcal{A})$ 中几乎从不是同构，但它诱导了所有同调群上的同构——即**拟同构**（quasi-isomorphism）。在代数拓扑中亦然：圆盘坍缩映射 $D^n \to *$ 与奇异几何实现 $|{\mathrm{Sing}}(X)| \to X$ 都不是同胚，却在一切同伦群 $\pi_n$ 上诱导同构——即**弱同伦等价**。
>
>   面对一类在所关心不变量眼中不可区分的态射 $W$，最直接的念头是仿照交换环的局部化 $R[S^{-1}]$，在范畴 $\mathcal{C}$ 中把 $W$ **形式求逆**，构造 $\mathcal{C}[W^{-1}]$。然而在一般范畴中，这一操作面临两类根本困难：其一是**集合论尺寸问题**，任意长的正反向“之字形”路径可能形成真类，使 $\mathcal{C}[W^{-1}]$ 丧失局部小性；其二是**泛构造的失效**，普通推出与拉回并不保持弱等价，可能将球面 $S^n$ 误算为单点 $*$。
>
>   为解决这两类困难，现代同伦代数建立了三个逐层深入的框架：Gabriel–Zisman **分式演算**（屋顶模型）；在链同伦范畴 $K(\mathcal{A})$ 上局部化拟同构所得到的**导出范畴 $D(\mathcal{A})$ 与 Verdier 三角范畴**，使导出函子归结为 Kan 扩张；以及 **Quillen 模型范畴**，通过双弱分解系统控制态射集尺寸并建立**同伦极限与同伦余极限**，衔接第 18 章的 $\infty$-范畴理论。

## 17.1 范畴的局部化与分式演算

> [!NOTE] 定义 17.1（Gabriel–Zisman 局部化）
> 设 $\mathcal{C}$ 为范畴，$W \subseteq \operatorname{Mor}(\mathcal{C})$ 为一类态射。称范畴 $\mathcal{C}[W^{-1}]$ 连同函子 $\gamma : \mathcal{C} \to \mathcal{C}[W^{-1}]$ 为 $\mathcal{C}$ 关于 $W$ 的**局部化**（localization），如果：
>
> 1. 对每个 $w \in W$，$\gamma(w)$ 是 $\mathcal{C}[W^{-1}]$ 中的同构；
> 2. **泛性质**：对任意将 $W$ 映成同构的函子 $F : \mathcal{C} \to \mathcal{D}$，存在在唯一自然同构意义下唯一的 $\bar{F} : \mathcal{C}[W^{-1}] \to \mathcal{D}$ 使 $\bar{F} \circ \gamma \cong F$（即 $\gamma^* : \operatorname{Fun}(\mathcal{C}[W^{-1}], \mathcal{D}) \to \operatorname{Fun}_W(\mathcal{C}, \mathcal{D})$ 为范畴等价；在严格 1-范畴局部化模型中取等号 $\bar{F} \circ \gamma = F$ 且 $\bar{F}$ 严格唯一、$\gamma^*$ 为范畴同构）：
>
> ```mermaid
flowchart LR
    n0_0["C"]
    n0_1["C[W^-1]"]
    n1_1["D"]
    n0_0 -->|"γ"| n0_1
    n0_0 -->|"F"| n1_1
    n0_1 -.->|"∃! \barF"| n1_1
```

形式上，$\mathcal{C}[W^{-1}]$ 可通过**自由之字形路径**（zig-zags）构造：为每个 $w \in W$ 添入形式逆箭头 $w^{-1}$，取交错链

$$
X \xrightarrow{f_1} X_1 \xleftarrow{w_1} \cdots \xleftarrow{w_k} X_{2k} \xrightarrow{f_{k+1}} Y \qquad (w_i \in W),
$$

再商去复合律与 $w \circ w^{-1} \sim \mathrm{id}$、$w^{-1} \circ w \sim \mathrm{id}$。但这一自由构造存在**尺寸障碍**：当 $\mathcal{C}$ 仅为局部小范畴时，中间对象 $X_i$ 可遍历真类，导致 $\operatorname{Hom}_{\mathcal{C}[W^{-1}]}(X, Y)$ 未必是集合。

何时能将任意长之字形路径化简为单个分式 $f \circ s^{-1}$？答案是 Gabriel–Zisman 分式演算。

> [!NOTE] 定义 17.2（右分式演算（Gabriel–Zisman））
> 称 $W \subseteq \operatorname{Mor}(\mathcal{C})$ 容许**右分式演算**（calculus of right fractions），如果满足：
>
> 1. $W$ 包含所有恒等态射，且对复合封闭。
> 2. **右 Ore 条件**：对任意 $X \xrightarrow{f} Y \xleftarrow{t} Y'$（$t \in W$），存在 $s : X' \to X$（$s \in W$）与 $g : X' \to Y'$ 使 $f \circ s = t \circ g$。
> 3. **右消去律**：若 $f, g : X \rightrightarrows Y$ 满足存在 $t : Y \to Z$ 在 $W$ 中使 $t \circ f = t \circ g$，则存在 $s : X' \to X$ 在 $W$ 中使 $f \circ s = g \circ s$。
>
>   对偶地，在 $\mathcal{C}^{\mathrm{op}}$ 中满足 (RF1)–(RF3) 称为容许**左分式演算**。

> [!IMPORTANT] 定理 17.3（分式演算的屋顶模型）
> 若 $W$ 容许右分式演算，则 $\mathcal{C}[W^{-1}]$ 中态射 $X \to Y$ 是**屋顶**（roof / span） $X \xleftarrow{s} X' \xrightarrow{f} Y$（$s \in W$）的等价类：$(s_1, f_1) \sim (s_2, f_2)$ 当且仅当存在 $u_1, u_2$ 使 $s_1 u_1 = s_2 u_2 \in W$ 且 $f_1 u_1 = f_2 u_2$。两屋顶 $(s, f)$ 与 $(t, g)$ 的复合由 (RF2) 为 $X' \xrightarrow{f} Y \xleftarrow{t} Y'$ 任选 Ore 方块 $(s', f')$ 给出，即 $(s \circ s',\; g \circ f')$：
>
> ```mermaid
flowchart LR
    n0_2["X''"]
    n1_1["X'"]
    n1_3["Y'"]
    n2_0["X"]
    n2_2["Y"]
    n2_4["Z"]
    n0_2 -->|"s' ∈ W"| n1_1
    n0_2 -->|"f'"| n1_3
    n1_1 -->|"s ∈ W"| n2_0
    n1_1 -->|"f"| n2_2
    n1_3 -->|"t ∈ W"| n2_2
    n1_3 -->|"g"| n2_4
```

**证明.** 核心在于验证屋顶复合的**良定义性**。先证复合不依赖于 Ore 方块选取：设 $(s'_1, f'_1)$（顶 $X''_1$）与 $(s'_2, f'_2)$（顶 $X''_2$）皆为 $X' \xrightarrow{f} Y \xleftarrow{t} Y'$ 的 Ore 方块（$s'_k \in W$，$f s'_k = t f'_k$）。对 $X''_1 \xrightarrow{s'_1} X' \xleftarrow{s'_2} X''_2$ 用 (RF2) 得 $a : V \to X''_1$（$a \in W$）与 $b : V \to X''_2$ 使 $s'_1 a = s'_2 b$。在 $Y$ 中计算：
  
$$
t \circ (f'_1 a) = f s'_1 a = f s'_2 b = t \circ (f'_2 b).
$$

  因 $t \in W$，由 (RF3) 存在 $c : V' \to V$ 在 $W$ 中使 $f'_1 a c = f'_2 b c$。令 $u_1 = ac, u_2 = bc$，由 (RF1) 有 $(s s'_1) u_1 = (s s'_2) u_2 \in W$ 且 $(g f'_1) u_1 = (g f'_2) u_2$，故两座复合屋顶等价。

  同理，对等价代表元利用 (RF2) 与 (RF3) 拉回至公共支配顶即可验证等价关系传递且与复合相容；单位屋顶为 $(\mathrm{id}_X, \mathrm{id}_X)$，结合律由三层 Ore 棱锥保证。定义 $\gamma(f) \coloneqq [(\mathrm{id}_X, f)]$，则 $w \in W$ 的逆为 $[(w, \mathrm{id}_X)]$；任何将 $W$ 映成同构的函子 $F$ 唯一分解为 $\bar{F}([(s, f)]) \coloneqq F(f) \circ F(s)^{-1}$。 $\blacksquare$

在 Topos 理论与分析学中，还有一类不会产生尺寸问题的典范局部化（连接第 6 章与第 11 章）：

> [!IMPORTANT] 命题 17.4（反射子范畴与反射局部化）
> 设 $i : \mathcal{D} \hookrightarrow \mathcal{C}$ 为全忠实右伴随，左伴随为 $L \dashv i$。令 $W \coloneqq \{w \in \operatorname{Mor}(\mathcal{C}) \mid L(w) \text{ 同构}\}$。则 $L : \mathcal{C} \to \mathcal{D}$ 实现局部化等价 $\mathcal{D} \simeq \mathcal{C}[W^{-1}]$，且无任何尺寸问题。

**证明.** 因 $i$ 全忠实，余单位 $\varepsilon : Li \xrightarrow{\cong} \mathrm{id}_{\mathcal{D}}$ 同构；由三角恒等式知 $L(\eta_X)$ 同构，故 $\eta_X \in W$。对任意 $F \in \operatorname{Fun}_W(\mathcal{C}, \mathcal{E})$，令 $\bar{F} \coloneqq F \circ i$，则 $F(\eta_X) : F(X) \xrightarrow{\cong} (\bar{F} \circ L)(X)$ 给出 $F \cong \bar{F} \circ L$；反之 $G \circ L \cong F$ 右复合 $i$ 即得 $G \cong \bar{F}$。典型实例：第 11 章的**层化函子** $a : \mathbf{Psh}(\mathcal{C}) \to \mathbf{Sh}(\mathcal{C}, J)$ 正是局部同构处的反射局部化。 $\blacksquare$

## 17.2 同伦范畴 $K(\mathcal{A})$、导出范畴 $D(\mathcal{A})$ 与三角范畴

回到第 10 章的阿贝尔范畴 $\mathcal{A}$。采用上链复形记号：$X^\bullet \in \mathbf{Ch}(\mathcal{A})$ 具微分 $d_X^n : X^n \to X^{n+1}$ 满足 $d_X^{n+1} d_X^n = 0$（与链复形仅差反号 $X^n = X_{-n}$）。直接对 $\mathbf{Ch}(\mathcal{A})$ 中的拟同构作局部化并不满足 (RF3)，故需先商去链同伦：

- **链同伦范畴 $K(\mathcal{A})$**：$\operatorname{Hom}_{K(\mathcal{A})}(X, Y) \coloneqq \operatorname{Hom}_{\mathbf{Ch}(\mathcal{A})}(X, Y)/\!\sim_{\mathrm{htpy}}$（商去零同伦 $f^n = d_Y^{n-1} h^n + h^{n+1} d_X^n$）。
- **平移函子 $[1]$**：$X[1]^n \coloneqq X^{n+1}$，$d_{X[1]}^n \coloneqq -d_X^{n+1}$。
- **映射锥 $\operatorname{Cone}(f)$**：对链映射 $f : X^\bullet \to Y^\bullet$，定义 $\operatorname{Cone}(f)^n \coloneqq X^{n+1} \oplus Y^n$，
  
$$
d_{\operatorname{Cone}(f)}^n \coloneqq \begin{pmatrix} -d_X^{n+1} & 0 \\ f^{n+1} & d_Y^n \end{pmatrix}.
$$

  直接乘积验证微分公理：
  
$$
\begin{aligned}
d_{\operatorname{Cone}(f)}^{n+1} d_{\operatorname{Cone}(f)}^n
    &= \begin{pmatrix} d_X^{n+2} d_X^{n+1} & 0 \\ -f^{n+2} d_X^{n+1} + d_Y^{n+1} f^{n+1} & d_Y^{n+1} d_Y^n \end{pmatrix} = 0.
\end{aligned}
$$

  映射锥带有逐次分裂短正合列 $0 \to Y \xrightarrow{\iota} \operatorname{Cone}(f) \xrightarrow{\pi} X[1] \to 0$，并在 $K(\mathcal{A})$ 中给出标准**特异三角形** $X \xrightarrow{f} Y \xrightarrow{\iota} \operatorname{Cone}(f) \xrightarrow{\pi} X[1]$。

因 $K(\mathcal{A})$ 与导出范畴 $D(\mathcal{A})$ 一般不再是阿贝尔范畴，可将特异三角形的性质抽象为 Verdier 三角范畴公理。

> [!NOTE] 定义 17.5（Verdier 三角范畴）
> **三角范畴** $(\mathcal{T}, [1], \Delta)$ 是配备加性自等价 $[1] : \mathcal{T} \xrightarrow{\simeq} \mathcal{T}$ 与一族**特异三角形** $\Delta$（形如 $X \xrightarrow{u} Y \xrightarrow{v} Z \xrightarrow{w} X[1]$）的加性范畴，满足 Verdier 公理 **TR1–TR4**：
>
> 1. 与特异三角形同构者仍特异；$X \xrightarrow{\mathrm{id}_X} X \to 0 \to X[1] \in \Delta$；任意态射 $u : X \to Y$ 可嵌入某个特异三角形。
> 2. **旋转公理**：$X \xrightarrow{u} Y \xrightarrow{v} Z \xrightarrow{w} X[1] \in \Delta$ 当且仅当 $Y \xrightarrow{v} Z \xrightarrow{w} X[1] \xrightarrow{-u[1]} Y[1] \in \Delta$。
> 3. **态射延拓**：对两特异三角形及满足 $g u = u' f$ 的 $f, g$，**存在**（不必唯一）$h : Z \to Z'$ 使下图交换：
>
> ```mermaid
flowchart LR
    n0_0["X"]
    n0_1["Y"]
    n0_2["Z"]
    n0_3["X[1] }']"]
    n1_0["X'"]
    n1_1["Y'"]
    n1_2["Z'"]
    n1_3["X'[1]"]
    n0_0 -->|"u"| n0_1
    n0_0 -->|"f"| n1_0
    n0_1 -->|"v"| n0_2
    n0_1 -->|"g"| n1_1
    n0_2 -->|"w"| n0_3
    n0_2 -.->|"∃  h"| n1_2
    n0_3 --> n1_3
    n1_0 -->|"u'"| n1_1
    n1_1 -->|"v'"| n1_2
    n1_2 -->|"w'"| n1_3
```
> 4. **八面体公理**：给定可复合态射 $X \xrightarrow{u} Y \xrightarrow{v} Z$ 及包住 $u, v, v \circ u$ 的特异三角形（锥为 $Z', X', Y'$），存在特异三角形 $Z' \to Y' \to X' \to Z'[1]$ 使相关兼容方块皆交换（范畴版第三同构定理 $(Z/X)/(Y/X) \cong Z/Y$）。

> [!IMPORTANT] 定理 17.6（上同调函子诱导长正合列）
> 设 $H : \mathcal{T} \to \mathcal{A}$ 为从三角范畴到阿贝尔范畴的**上同调函子**（加性且把特异三角形 $X \xrightarrow{u} Y \xrightarrow{v} Z \to X[1]$ 映为正合列 $H(X) \to H(Y) \to H(Z)$）。则：
>
> 1. 任意特异三角形皆满足 $v \circ u = 0$，且记 $H^n(-) \coloneqq H(-[n])$ 后，$H$ 将其映为双向**长正合列**：
>
> $$
> \begin{aligned}
> \cdots \to H^{n-1}(Z) &\to H^n(X) \xrightarrow{H^n(u)} H^n(Y) \\
>       &\xrightarrow{H^n(v)} H^n(Z) \to H^{n+1}(X) \to \cdots
> \end{aligned}
> $$
> 2. 对任意对象 $W \in \mathcal{T}$，可表函子 $\operatorname{Hom}_{\mathcal{T}}(W, -) : \mathcal{T} \to \mathbf{Ab}$ 总是上同调函子。

**证明.** (1) 对 $X \xrightarrow{\mathrm{id}} X \to 0 \to X[1]$ 与原特异三角形用 (TR3)（取 $f = \mathrm{id}_X, g = u$），得 $h : 0 \to Z$ 使 $v \circ u = h \circ 0 = 0$。对特异三角形反复应用 (TR2) 旋转并取 $H$ 之正合性，立得长正合列。

  (2) 由 $v \circ u = 0$ 知 $\operatorname{im}(u_*) \subseteq \operatorname{ker}(v_*)$。反向任取 $\beta : W \to Y$ 满足 $v \circ \beta = 0$。将平凡三角形 $W \xrightarrow{\mathrm{id}_W} W \to 0 \to W[1]$ 与原特异三角形各用 (TR2) 向左旋转一次，并对 $v \circ \beta = 0 = 0 \circ (W \to 0)$ 应用 (TR3)：
  
```mermaid
flowchart LR
    n0_0["W"]
    n0_1["0"]
    n0_2["W[1] }}']"]
    n0_3["W[1] }']"]
    n1_0["Y"]
    n1_1["Z"]
    n1_2["X[1] }'']"]
    n1_3["Y[1]"]
    n0_0 --> n0_1
    n0_0 -->|"β"| n1_0
    n0_1 --> n0_2
    n0_1 -->|"0"| n1_1
    n0_2 --> n0_3
    n0_2 -.->|"∃ \tildeα"| n1_2
    n0_3 --> n1_3
    n1_0 -->|"v"| n1_1
    n1_1 -->|"w"| n1_2
    n1_2 --> n1_3
```

  右格交换给出 $(-u[1]) \circ \tilde{\alpha} = -\beta[1]$，即 $u[1] \circ \tilde{\alpha} = \beta[1]$。因 $[1]$ 为等价，存在唯一 $\alpha : W \to X$ 使 $\alpha[1] = \tilde{\alpha}$ 且 $u \circ \alpha = \beta$，故 $\operatorname{ker}(v_*) \subseteq \operatorname{im}(u_*)$。 $\blacksquare$

称链映射 $f : X^\bullet \to Y^\bullet$ 为**拟同构**（$f \in \mathrm{Qis}$），若 $H^n(f)$ 对所有 $n \in \mathbb{Z}$ 同构。由长正合列立得：$f \in \mathrm{Qis} \iff \operatorname{Cone}(f)$ 无环（一切 $H^n(\operatorname{Cone}(f)) = 0$）。

> [!IMPORTANT] 定理 17.7（导出范畴 $D(\mathcal{A})$ 与全导出函子的 Kan 扩张刻画）
> 在 $K(\mathcal{A})$ 中，$\mathrm{Qis}$ 同时容许左、右分式演算。定义**导出范畴**为 $D(\mathcal{A}) \coloneqq K(\mathcal{A})[\mathrm{Qis}^{-1}]$（配 $\gamma : K(\mathcal{A}) \to D(\mathcal{A})$），则：
>
> 1. $D(\mathcal{A})$ 继承典范三角范畴结构，且 $\mathbf{Ch}(\mathcal{A})$ 中每个短正合列 $0 \to X \to Y \to Z \to 0$ 成为 $D(\mathcal{A})$ 中的特异三角形 $X \to Y \to Z \to X[1]$（因 $\operatorname{Cone}(X \to Y) \xrightarrow{\sim} Z$ 为拟同构）。
> 2. 对三角函子 $F : K(\mathcal{A}) \to K(\mathcal{B})$，只要右 Kan 扩张 $\operatorname{Ran}_{\gamma_{\mathcal{A}}}(\gamma_{\mathcal{B}} \circ F)$ 存在，它便构成 $F$ 的**全左导出函子** $\mathbf{L}F : D(\mathcal{A}) \to D(\mathcal{B})$；对偶地，只要左 Kan 扩张 $\operatorname{Lan}_{\gamma_{\mathcal{A}}}(\gamma_{\mathcal{B}} \circ F)$ 存在，它便构成 $F$ 的**全右导出函子** $\mathbf{R}F : D(\mathcal{A}) \to D(\mathcal{B})$。当 $K(\mathcal{A})$ 具备足够多 $K$-投射或 $K$-内射复形等适应对象时，相应的全导出函子均自动存在，由此汇通第 8、10 章。
> 3. 若 $\mathcal{A}$ 具足够多投射或内射对象，则对 $A, B \in \mathcal{A}$ 及一切 $n \ge 0$ 有
>
> $$
> \operatorname{Ext}_{\mathcal{A}}^n(A, B) \;\cong\; \operatorname{Hom}_{D(\mathcal{A})}(A,\, B[n]).
> $$

> **注 17.8（三角范畴的根本缺陷：锥的非函子性与稳定 $\infty$-范畴）**：
  公理 (TR3) 的核心局限在于填补态射 $h : Z \to Z'$ 仅**存在而不唯一**：在 $K(\mathcal{A})$ 与 $D(\mathcal{A})$ 中，不同的链同伦见证 $gu \sim u'f$ 会诱导出不等价的 $h : \operatorname{Cone}(u) \to \operatorname{Cone}(u')$，故**映射锥在三角范畴上不具函子性**。其根源在于商去链同伦时丢弃了高阶同伦信息；代数与几何中绝大多数自然出现的三角范畴都源自预三角 dg-范畴或第 18 章**稳定 $\infty$-范畴的同伦范畴**，在这些高阶增强中映射锥恢复了完全的函子性。需要留意的是，这一关系并非双向等价：例如谱的同伦范畴 $\mathrm{Ho}(\mathbf{Sp})$ 具有稳定 $\infty$-范畴增强却无 dg-增强，而 Muro–Schwede–Strickland 更构造出了不具备任何稳定 $\infty$-范畴或模型范畴增强的奇异三角范畴。

### 17.2.1 Verdier 商范畴、$t$-结构与阿贝尔心

> [!NOTE] 定义 17.9（Verdier 商范畴）
> 设 $\mathcal{T}$ 为三角范畴，$\mathcal{N} \subseteq \mathcal{T}$ 为**厚三角子范畴**（thick triangulated subcategory：满子范畴，对平移 $[\pm 1]$、映射锥以及直和项封闭）。定义态射类
>
> $$
> S(\mathcal{N}) \;\coloneqq\; \bigl\{\, f \in \operatorname{Mor}(\mathcal{T}) \;\big|\; \operatorname{Cone}(f) \in \mathcal{N} \,\bigr\}.
> $$
>
>   可以证明 $S(\mathcal{N})$ 同时容许左、右分式演算，且局部化 $\mathcal{T}/\mathcal{N} \coloneqq \mathcal{T}[S(\mathcal{N})^{-1}]$ 典范继承三角范畴结构，称为**Verdier 商**（Verdier quotient）；它在泛性质上将一切把 $\mathcal{N}$ 映为零的三角函子唯一分解。例如，取 $\mathcal{N} = K_{\mathrm{ac}}(\mathcal{A})$（无环复形满子范畴），则导出范畴恰为 Verdier 商 $D(\mathcal{A}) \cong K(\mathcal{A})/K_{\mathrm{ac}}(\mathcal{A})$。

虽然导出范畴 $D(\mathcal{A})$ 本身不再是阿贝尔范畴，但只要在三角范畴中指定一套“非正/非负次数截断”，便可从其中无损回收原阿贝尔范畴——乃至切出全新的阿贝尔范畴（如反常层范畴）。

> [!IMPORTANT] 定理 17.10（$t$-结构与阿贝尔心（Beilinson–Bernstein–Deligne））
> 三角范畴 $\mathcal{T}$ 上的一个**$t$-结构**（$t$-structure）是一对严格满子范畴 $(\mathcal{T}^{\le 0}, \mathcal{T}^{\ge 0})$，记 $\mathcal{T}^{\le n} \coloneqq \mathcal{T}^{\le 0}[-n]$、$\mathcal{T}^{\ge n} \coloneqq \mathcal{T}^{\ge 0}[-n]$，满足：
>
> 1. **正交性**：对任意 $X \in \mathcal{T}^{\le 0}$ 与 $Y \in \mathcal{T}^{\ge 1}$，有 $\operatorname{Hom}_{\mathcal{T}}(X, Y) = 0$；
> 2. **包含性**：$\mathcal{T}^{\le 0} \subseteq \mathcal{T}^{\le 1}$ 且 $\mathcal{T}^{\ge 1} \subseteq \mathcal{T}^{\ge 0}$；
> 3. **截断分解**：对任意 $X \in \mathcal{T}$，存在特异三角形 $\tau_{\le 0} X \to X \to \tau_{\ge 1} X \to (\tau_{\le 0} X)[1]$，其中 $\tau_{\le 0} X \in \mathcal{T}^{\le 0}$ 且 $\tau_{\ge 1} X \in \mathcal{T}^{\ge 1}$。
>
>   此时包含 $\mathcal{T}^{\le n} \hookrightarrow \mathcal{T}$ 有右伴随 $\tau_{\le n}$，包含 $\mathcal{T}^{\ge n} \hookrightarrow \mathcal{T}$ 有左伴随 $\tau_{\ge n}$（称**截断函子**），并且交集
>
> $$
> \mathcal{T}^{\heartsuit} \;\coloneqq\; \mathcal{T}^{\le 0} \cap \mathcal{T}^{\ge 0}
> $$
>
>   必为**阿贝尔范畴**，称为该 $t$-结构的**心**（heart）；而 $H^0 \coloneqq \tau_{\le 0}\tau_{\ge 0} \cong \tau_{\ge 0}\tau_{\le 0} : \mathcal{T} \to \mathcal{T}^\heartsuit$ 是上同调函子。

在 $D(\mathcal{A})$ 上，取 $D^{\le 0}(\mathcal{A}) \coloneqq \{X \mid H^i(X) = 0,\; \forall i > 0\}$ 与 $D^{\ge 0}(\mathcal{A}) \coloneqq \{X \mid H^i(X) = 0,\; \forall i < 0\}$，即得**标准 $t$-结构**，其心 $D(\mathcal{A})^\heartsuit \simeq \mathcal{A}$ 精确复原原阿贝尔范畴；而在分层拓扑空间的可构导出范畴 $D^b_c(X)$ 上选取中反常度截断，其心便给出几何表示论中的**反常层**（perverse sheaves）阿贝尔范畴。

### 17.2.2 dg-范畴、$A_\infty$-范畴与 Brown 可表性

为从根源上消除三角范畴中映射锥的非函子性，代数几何与辛拓扑广泛使用**dg-范畴**与**$A_\infty$-范畴**作为三角范畴的“高阶增强”（衔接第 13 章丰富范畴、卷三·第 17 章同伦代数与卷四·第 8 章辛拓扑）。

> [!NOTE] 定义 17.11（dg-范畴、预三角增强与 $A_\infty$-范畴）
> 设 $k$ 为交换环。
>
> 1. **dg-范畴**（微分分次范畴，differential graded category）是在对称幺半范畴 $(\mathbf{Ch}(k), \otimes_k, k)$ 上丰富的范畴（第 13 章）：每个态射对象 $\operatorname{Hom}_{\mathcal{A}}(X, Y)$ 是 $k$-上链复形，复合满足分次 Leibniz 律
>
> $$
> d(g \circ f) \;=\; (dg) \circ f + (-1)^{|g|} g \circ (df).
> $$
>
>     取 $0$-阶闭态射得底层范畴 $Z^0(\mathcal{A})$；取 $0$-阶上同调得**同伦范畴** $H^0(\mathcal{A})$（$\operatorname{Hom}_{H^0(\mathcal{A})}(X, Y) \coloneqq H^0(\operatorname{Hom}_{\mathcal{A}}(X, Y))$）。若 $\mathcal{A}$ 对平移与函子性 dg-映射锥封闭，称其为**预三角 dg-范畴**，此时 $H^0(\mathcal{A})$ 自动构成三角范畴；若给定三角等价 $H^0(\mathcal{A}) \simeq \mathcal{T}$，称 $\mathcal{A}$ 为 $\mathcal{T}$ 的**dg-增强**（如由 $K$-内射或 $K$-投射复形构成的 $\mathcal{D}_{\mathrm{dg}}(\mathcal{A})$ 即为 $D(\mathcal{A})$ 的标准 dg-增强）。
> 2. **$A_\infty$-范畴**：进一步将 dg-范畴中态射复合的严格结合律松弛为无穷多阶同伦相干多元运算
>
> $$
> m_n : \operatorname{Hom}(X_{n-1}, X_n) \otimes \cdots \otimes \operatorname{Hom}(X_0, X_1) \longrightarrow \operatorname{Hom}(X_0, X_n)[2 - n]
> $$
>
>     （$n \ge 1$），满足 Stasheff $A_\infty$-恒等式
>
> $$
> \sum_{\substack{r + s + t = n \\ s \ge 1,\; r, t \ge 0}} (-1)^{rs + t} m_{r + 1 + t}\bigl(\mathrm{id}^{\otimes r} \otimes m_s \otimes \mathrm{id}^{\otimes t}\bigr) \;=\; 0.
> $$
>
>     展开低阶即得 $m_1^2 = 0$（微分）、$m_1$ 为 $m_2$ 的分次导子，而 $m_2$ 仅在 $m_3$ 见证的链同伦意义下结合；当 $m_n = 0$（$\forall n \ge 3$）时退化为 dg-范畴。辛流形上的 Fukaya $A_\infty$-范畴（$m_n$ 计数边界落在拉格朗日子流形上的伪全纯多边形）与代数簇的凝聚层 dg-增强构成 Kontsevich 同调镜像对称的两端。

在拥有任意小余积的三角范畴中，以下经典定理将“保持余积”直接转化为“可表性”与“右伴随存在性”：

> [!IMPORTANT] 定理 17.12（Neeman–Brown 可表性定理）
> 设 $\mathcal{T}$ 为具有任意小余积的三角范畴，并称对象 $C \in \mathcal{T}$ 为**紧对象**（compact object），若 $\operatorname{Hom}_{\mathcal{T}}(C, -)$ 保持一切小余积。假设 $\mathcal{T}$ 是**紧生成的**（存在小紧对象集 $\mathcal{G}$ 使 $\operatorname{Hom}_{\mathcal{T}}(C, X[n]) = 0\ (\forall C \in \mathcal{G}, n \in \mathbb{Z}) \implies X \cong 0$）。则：
>
> 1. 任意将小余积映为小积的逆变上同调函子 $H : \mathcal{T}^{\mathrm{op}} \to \mathbf{Ab}$ 皆**可表**，即存在 $E \in \mathcal{T}$ 使 $H(-) \cong \operatorname{Hom}_{\mathcal{T}}(-, E)$；
> 2. 任意保持小余积的三角函子 $F : \mathcal{T} \to \mathcal{S}$ 皆存在右伴随 $G : \mathcal{S} \to \mathcal{T}$。

在稳定同伦范畴 $\operatorname{Ho}(\mathbf{Sp})$ 中（以球谱 $\mathbb{S}$ 为单紧生成元），Brown 可表性定理立得：每一种广义上同调理论（如 $K$-理论、配边理论，见卷四·第 12 章）皆由某个谱 $E$ 唯一表出；在导出范畴 $D(R)$（以 $R$ 为紧生成元）及拟紧拟分离概形的拟凝聚导出范畴 $D_{\mathrm{qc}}(X)$ 中，对拟紧拟分离态射 $f$ 由此直接导出 Grothendieck 对偶中的右伴随 $f^!$。

## 17.3 Quillen 模型范畴与弱分解系统

为在非阿贝尔情形（拓扑空间、单纯集、dg-代数、谱）中开展同伦论并避免尺寸问题，Quillen 模型范畴以**弱分解系统**为核心公理——可与第 14 章的正交分解系统（OFS）对照阅读。

> [!NOTE] 定义 17.13（提升性质与弱分解系统（WFS））
> 设 $\mathcal{M}$ 为范畴。
>
> 1. 对态射 $i : A \to B$ 与 $p : X \to Y$，若每个实线交换方块都**存在**（*不必唯一*）对角提升 $h : B \to X$ 使 $h i = u$ 且 $p h = v$，称 $i$ 对 $p$ 具**左提升性质**（LLP）、$p$ 对 $i$ 具**右提升性质**（RLP），记作 $i \pitchfork p$：
>
> ```mermaid
flowchart LR
    n0_0["A"]
    n0_1["X"]
    n1_0["B"]
    n1_1["Y"]
    n0_0 -->|"u"| n0_1
    n0_0 -->|"i"| n1_0
    n0_1 -->|"p"| n1_1
    n1_0 -->|"v"| n1_1
    n1_0 -.->|"∃  h"| n0_1
```
>
>     （与第 14 章 OFS 的核心区别：OFS 要求 $h$ 唯一，WFS 仅要求存在。）
> 2. 称态射类对 $(\mathcal{L}, \mathcal{R})$ 为**弱分解系统**（WFS），如果：(a) 每个态射皆可分解为 $p \circ i$（$i \in \mathcal{L}, p \in \mathcal{R}$）；(b) $\mathcal{L} = {}^{\pitchfork}\mathcal{R}$ 且 $\mathcal{R} = \mathcal{L}^{\pitchfork}$（等价于互为提升且均对缩回封闭）。

> [!NOTE] 定义 17.14（Quillen 模型范畴）
> **Quillen 模型范畴**是完备且余完备的范畴 $\mathcal{M}$，配备三类态射——**弱等价** $\mathcal{W}$、**上纤维化** $\mathcal{C}$ 与**纤维化** $\mathcal{F}$——满足：
>
> 1. **三取二律**：对可复合 $f, g$，若 $f, g, g \circ f$ 中任意两个属 $\mathcal{W}$，则第三个亦属 $\mathcal{W}$。
> 2. **双弱分解系统**：$(\mathcal{C} \cap \mathcal{W},\, \mathcal{F})$ 与 $(\mathcal{C},\, \mathcal{F} \cap \mathcal{W})$ 都是弱分解系统。
>
>   称 $\mathcal{C} \cap \mathcal{W}$ 为**无环上纤维化**，$\mathcal{F} \cap \mathcal{W}$ 为**无环纤维化**。

记始对象 $\emptyset$、终对象 $*$。称 $X$ 为**上纤维对象**（若 $\emptyset \to X \in \mathcal{C}$），称 $Y$ 为**纤维对象**（若 $Y \to * \in \mathcal{F}$）。由 (MC2)，每个 $X$ 皆有**上纤维替换** $QX \xrightarrow{\in\mathcal{F}\cap\mathcal{W}} X$ 与**纤维替换** $X \xrightarrow{\in\mathcal{C}\cap\mathcal{W}} RX$。进一步：

- **柱对象与左同伦**：将折叠映射 $\nabla_X = (\mathrm{id}_X, \mathrm{id}_X) : X \amalg X \to X$ 分解为 $X \amalg X \xrightarrow{\in\mathcal{C}} \mathrm{Cyl}(X) \xrightarrow{\in\mathcal{W}} X$；若 $(f, g) : X \amalg X \to Y$ 通过某柱对象分解，称 $f \sim_\ell g$。
- **路径对象与右同伦**：将对角映射 $\Delta_Y = \langle \mathrm{id}_Y, \mathrm{id}_Y \rangle : Y \to Y \times Y$ 分解为 $Y \xrightarrow{\in\mathcal{W}} \mathrm{Path}(Y) \xrightarrow{\in\mathcal{F}} Y \times Y$；若 $\langle f, g \rangle : X \to Y \times Y$ 通过某路径对象分解，称 $f \sim_r g$。

抽象 Whitehead 引理指出：对 $X \in \mathcal{M}_c$（上纤维）与 $Y \in \mathcal{M}_f$（纤维），$\sim_\ell$ 与 $\sim_r$ 重合且为相容等价关系；对 $\mathcal{M}_{cf}$（既上纤维又纤维），弱等价恰为同伦等价。

> [!IMPORTANT] 定理 17.15（Quillen 模型范畴基本定理）
> 对任意模型范畴 $\mathcal{M}$，其同伦范畴 $\operatorname{Ho}(\mathcal{M}) \coloneqq \mathcal{M}[\mathcal{W}^{-1}]$ 是**局部小范畴**，且存在典范等价 $\operatorname{Ho}(\mathcal{M}) \simeq \mathcal{M}_{cf}/\!\sim$；对一切 $X, Y \in \mathcal{M}$ 有自然双射
>
> $$
> \operatorname{Hom}_{\operatorname{Ho}(\mathcal{M})}(X, Y) \;\cong\; \operatorname{Hom}_{\mathcal{M}}(QX, RY)/\!\sim.
> $$

**证明梗概.** 为每个 $X$ 选定双好替换 $X \xleftarrow{\sim} QX \xrightarrow{\sim} RQX \in \mathcal{M}_{cf}$。利用提升性质把每个 $f : X \to Y$ 依次提升为 $\tilde{f} : QX \to QY$ 与 $\bar{f} : RQX \to RQY$，柱对象保证 $\bar{f}$ 在 $\sim$ 下唯一，从而得函子 $\gamma' : \mathcal{M} \to \mathcal{M}_{cf}/\!\sim$。由三取二律与 Whitehead 引理，$\gamma'$ 把 $\mathcal{W}$ 映成同构。反之，任意把 $\mathcal{W}$ 映成同构的函子 $F$ 必把左同伦态射映成相等态射（因 $i_0, i_1$ 与 $s : \mathrm{Cyl}(X) \xrightarrow{\sim} X$ 复合皆为 $\mathrm{id}_X$，故 $F(i_0) = F(s)^{-1} = F(i_1)$），由此唯一分解通过 $\gamma'$。因 $\operatorname{Hom}_{\mathcal{M}}(QX, RY)/\!\sim$ 是集合的商集，从而避免了尺寸问题。 $\blacksquare$

四大经典模型范畴结构对照如下：

| **模型范畴** | **弱等价 $\mathcal{W}$** | **上纤维化 $\mathcal{C}$ / 纤维化 $\mathcal{F}$** | **典型双好对象** |
| --- | --- | --- | --- |
| Quillen ($\mathbf{Top}$) | 弱同伦等价（$\pi_n$ 同构） | $\mathcal{C}$：相对胞腔复形缩回；$\mathcal{F}$：Serre 纤维化 | CW-复形缩回 |
| Kan–Quillen ($\mathbf{sSet}$) | $\|{-}\|$ 为弱同伦等价 | $\mathcal{C}$：单态射；$\mathcal{F}$：Kan 纤维化 | Kan 复形 |
| Joyal ($\mathbf{sSet}$) | 弱范畴等价 | $\mathcal{C}$：单态射；$\mathcal{F}$：Joyal 纤维化（拟范畴间为同构纤维化） | 拟范畴 |
| 投射 ($\mathbf{Ch}_{\ge 0}(R)$) | 拟同构（$H_n$ 同构） | $\mathcal{C}$：余核投射分次单；$\mathcal{F}$：$n \ge 1$ 满 | 投射模复形 |

> **注 17.16（Quillen 小对象论证（Small Object Argument））**：
  在上纤维生成模型范畴（由小集 $I, J$ 生成，使 $\mathcal{F} = J^{\pitchfork}$、$\mathcal{F} \cap \mathcal{W} = I^{\pitchfork}$）中，对任意态射 $f : A \to B$ 分别对 $I$ 与 $J$ 沿足够大正则基数 $\kappa$ 作**超限推出合成**，逐级同步粘入所有待解提升方块并取余极限；凭借 $I, J$ 中定义域的相对小性（即 $\operatorname{Hom}$ 保持由 $I, J$ 推出生成的 $\kappa$-超限序列余极限；在组合模型范畴中则更强地保持一切 $\kappa$-滤波余极限），自动给出 (MC2) 的两组弱分解 $f = p \circ i$。

连接上述“拓扑/单纯集模型”与“链复形同调模型”的精确代数桥梁，正是古典同伦代数中的 Dold–Kan 对应：

> [!IMPORTANT] 命题 17.17（Dold–Kan 对应与模型范畴桥接）
> 设 $\mathcal{A}$ 为任意阿贝尔范畴，记单纯对象范畴为 $\mathbf{s}\mathcal{A} \coloneqq [\mathbf{\Delta}^{\mathrm{op}}, \mathcal{A}]$。定义**正规化 Moore 链复形函子** $N : \mathbf{s}\mathcal{A} \to \mathbf{Ch}_{\ge 0}(\mathcal{A})$ 为
>
> $$
> N(A)_n \;\coloneqq\; \bigcap_{i = 1}^{n} \operatorname{ker}\bigl(d_i : A_n \to A_{n-1}\bigr), \qquad
>     \partial_n \;\coloneqq\; d_0|_{N(A)_n}.
> $$
>
>   则 $N$ 构成范畴等价 $N : \mathbf{s}\mathcal{A} \xrightarrow{\simeq} \mathbf{Ch}_{\ge 0}(\mathcal{A}) : \Gamma$，并且（当 $\mathcal{A} = \mathbf{Ab}$ 或 $\mathbf{Mod}_R$ 时）将单纯同伦群自然同构地映为链同调群：$\pi_n(A) \cong H_n(N(A))$。特别地，当 $\mathcal{A} = \mathbf{Mod}_R$ 时，该等价将 $\mathbf{Ch}_{\ge 0}(R)$ 上的投射模型结构与 $\mathbf{s}\mathbf{Mod}_R$ 上由 $\mathbf{sSet}_{\mathrm{KQ}}$ 转移的 Kan–Quillen 模型结构严格等同，并给出 Quillen 伴随 $\mathbb{Z}[-] \dashv U : \mathbf{sSet}_{\mathrm{KQ}} \rightleftarrows \mathbf{s}\mathbf{Ab} \simeq \mathbf{Ch}_{\ge 0}(\mathbf{Ab})$（其全左导出函子计算拓扑空间的奇异同调）。

## 17.4 同伦极限、同伦余极限与 Quillen 伴随

#### 例 17.18（典型反例：普通推出破坏弱同伦等价）

  在 $\mathbf{Top}_{\mathrm{Quillen}}$ 中比较两张跨度及其间的逐点弱等价（圆盘 $D^n$ 可缩至单点 $*$）：
  
```mermaid
flowchart LR
    n0_0["D^n"]
    n0_1["S^n-1"]
    n0_2["D^n"]
    n0_3["\xRightarrow colim"]
    n0_4["S^n"]
    n1_0["*"]
    n1_1["S^n-1"]
    n1_2["*"]
    n1_3["\xRightarrow colim"]
    n1_4["*"]
    n0_0 -->|"\sim"| n1_0
    n0_1 --> n0_0
    n0_1 --> n0_2
    n0_1 -->|"id"| n1_1
    n0_2 -->|"\sim"| n1_2
    n0_4 -->|"\not\sim"| n1_4
    n1_1 --> n1_0
    n1_1 --> n1_2
```

  上方两圆盘沿边界粘合得球面 $S^n$，下方单点沿 $S^{n-1}$ 推出仍为 $*$。尽管竖直态射全为弱等价，推出映射 $S^n \to *$ 对 $n \ge 1$ 不是弱等价（$\pi_n(S^n) \cong \mathbb{Z} \neq 0$）。原因在于 $S^{n-1} \hookrightarrow D^n$ 是上纤维化，而 $S^{n-1} \to *$ 不是。

> [!NOTE] 定义 17.19（同伦推出与同伦拉回）
> 在模型范畴 $\mathcal{M}$ 中（设对象已相应替换）：
>
> 1. **同伦推出**：对跨度 $B \xleftarrow{f} A \xrightarrow{g} C$，将 $f$ 分解为 $A \xrightarrow{\in\mathcal{C}} M_f \xrightarrow{\sim} B$（$\mathbf{Top}$ 中即映射柱），定义 $B \amalg_A^h C \coloneqq M_f \amalg_A C$。
> 2. **同伦拉回**：对余跨度 $A \xrightarrow{f} B \xleftarrow{g} C$，将 $f$ 分解为 $A \xrightarrow{\sim} P_f \xrightarrow{\in\mathcal{F}} B$（$\mathbf{Top}$ 中即映射路径空间），定义 $A \times_B^h C \coloneqq P_f \times_B C$。

对例 17.18 下方跨度，把 $S^{n-1} \to *$ 替换为锥嵌入 $S^{n-1} \hookrightarrow CS^{n-1} \cong D^n$ 后再推出，即得悬垂 $\Sigma S^{n-1} \cong S^n$。对偶情形则给出环路空间：

#### 例 17.20（环路空间 $\Omega X$ 作为同伦拉回）

  考察 $* \xrightarrow{x_0} X \xleftarrow{x_0} *$。普通拉回仅为单点 $*$；将其改为同伦拉回，用路径空间纤维化 $P_{x_0} X = \{\gamma : [0,1] \to X \mid \gamma(0) = x_0\} \xrightarrow{\operatorname{ev}_1} X$ 替换左侧，则拉回恰为**基点环路空间** $\Omega(X, x_0) = \{\gamma \mid \gamma(0) = \gamma(1) = x_0\}$：
  
```mermaid
flowchart LR
    n0_0["Ω(X, x_0)"]
    n0_1["P_x_0 X"]
    n1_0["*"]
    n1_1["X"]
    n0_0 --> n0_1
    n0_0 --> n1_0
    n0_1 -->|"ev_1 ∈ F"| n1_1
    n1_0 -->|"x_0"| n1_1
```

> [!NOTE] 定义 17.21（Quillen 伴随与 Quillen 等价）
> 设 $L \dashv R : \mathcal{M} \rightleftarrows \mathcal{N}$ 为模型范畴间的伴随。
>
> 1. 称 $(L, R)$ 为**Quillen 伴随**，若以下三条等价条件之一成立：(a) $L$ 保上纤维化与无环上纤维化；(b) $R$ 保纤维化与无环纤维化；(c) $L$ 保上纤维化且 $R$ 保纤维化（等价性由提升对偶 $L(i) \pitchfork p \iff i \pitchfork R(p)$ 及 (MC2) 保证）。
> 2. 称 Quillen 伴随 $(L, R)$ 为**Quillen 等价**，若对一切 $X \in \mathcal{M}_c$、$Y \in \mathcal{N}_f$，$f : L(X) \to Y \in \mathcal{W}_{\mathcal{N}} \iff \tilde{f} : X \to R(Y) \in \mathcal{W}_{\mathcal{M}}$。

为将 Quillen 伴随下降到同伦范畴 $\operatorname{Ho}(\mathcal{M}) \rightleftarrows \operatorname{Ho}(\mathcal{N})$，需要保证 $L$ 把上纤维对象间的**全部**弱等价都映为弱等价，这正是下述简洁而关键的引理：

> [!IMPORTANT] 引理 17.22（Ken Brown 引理）
> 设 $\mathcal{M}$ 为模型范畴，$\mathcal{C}$ 为配备满足三取二律弱等价类 $\mathcal{W}_{\mathcal{C}}$ 的范畴。若函子 $F : \mathcal{M} \to \mathcal{C}$ 把上纤维对象之间的所有**无环上纤维化**映为 $\mathcal{W}_{\mathcal{C}}$，则 $F$ 把上纤维对象之间的**一切弱等价**都映为 $\mathcal{W}_{\mathcal{C}}$（对偶地，对纤维对象与无环纤维化亦然）。

**证明.** 设 $f : X \xrightarrow{\sim} Y$ 为上纤维对象间的弱等价。利用 (MC2) 将余积态射 $(f, \mathrm{id}_Y) : X \amalg Y \to Y$ 分解为上纤维化接无环纤维化：$X \amalg Y \xrightarrow{i \in \mathcal{C}} C \xrightarrow{p \in \mathcal{F} \cap \mathcal{W}} Y$。因 $X, Y$ 皆上纤维，余积注入 $\iota_X : X \to X \amalg Y$ 与 $\iota_Y : Y \to X \amalg Y$ 均为上纤维化（分别是 $\emptyset \to Y$ 与 $\emptyset \to X$ 的推出），从而复合 $j_X \coloneqq i \circ \iota_X$ 与 $j_Y \coloneqq i \circ \iota_Y$ 皆为上纤维化且 $C$ 上纤维。又因 $p \circ j_Y = \mathrm{id}_Y$、$p \circ j_X = f$ 且 $p, f \in \mathcal{W}$，由三取二律知 $j_X, j_Y$ 皆为**无环上纤维化**。按假设 $F(j_X), F(j_Y) \in \mathcal{W}_{\mathcal{C}}$；由 $F(p) \circ F(j_Y) = \mathrm{id}_{F(Y)}$ 及三取二律得 $F(p) \in \mathcal{W}_{\mathcal{C}}$，再由 $F(f) = F(p) \circ F(j_X)$ 即得 $F(f) \in \mathcal{W}_{\mathcal{C}}$。 $\blacksquare$

由 Ken Brown 引理，每对 Quillen 伴随 $(L, R)$ 均诱导出**全导出伴随** $\mathbf{L}L \dashv \mathbf{R}R : \operatorname{Ho}(\mathcal{M}) \rightleftarrows \operatorname{Ho}(\mathcal{N})$（其中 $\mathbf{L}L(X) \coloneqq L(QX)$，$\mathbf{R}R(Y) \coloneqq R(R_{\mathrm{fib}} Y)$），且其为范畴等价当且仅当 $(L, R)$ 是 Quillen 等价。

将定义 17.19 中的同伦推出与同伦拉回推广到任意小指标图范畴 $\mathcal{J}$，本质上就是为图范畴 $\mathcal{M}^{\mathcal{J}}$ 赋予恰当模型结构，再对常值图伴随 $\operatorname{colim}_{\mathcal{J}} \dashv \Delta \dashv \lim_{\mathcal{J}}$ 取全导出函子：

> [!IMPORTANT] 命题 17.23（一般同伦极限与同伦余极限：投射 / 内射与 Reedy 模型结构）
> 设 $\mathcal{M}$ 为模型范畴，$\mathcal{J}$ 为小指标范畴。
>
> 1. **投射与内射图模型结构**：若 $\mathcal{M}$ 上纤维生成，则图范畴 $\mathcal{M}^{\mathcal{J}}$ 存在**投射模型结构**（弱等价与纤维化皆逐点定义），使 $\operatorname{colim}_{\mathcal{J}} \dashv \Delta$ 为 Quillen 伴随，定义**一般同伦余极限** $\operatorname{hocolim}_{\mathcal{J}} D \coloneqq \mathbf{L}\operatorname{colim}_{\mathcal{J}}(D) = \operatorname{colim}_{\mathcal{J}}(QD)$；对偶地，在组合模型范畴上存在**内射模型结构**（弱等价与上纤维化逐点定义），使 $\Delta \dashv \lim_{\mathcal{J}}$ 为 Quillen 伴随，定义**一般同伦极限** $\operatorname{holim}_{\mathcal{J}} D \coloneqq \mathbf{R}\lim_{\mathcal{J}}(D) = \lim_{\mathcal{J}}(RD)$。
> 2. **Reedy 模型结构**：若 $\mathcal{J}$ 是**Reedy 范畴**（配备次数函数 $\deg : \operatorname{Ob}(\mathcal{J}) \to \mathbb{N}$ 及升次/降次宽子范畴 $\mathcal{J}_+, \mathcal{J}_-$ 使每条态射唯一分解为先降后升，典型实例含跨度、余跨度、可数塔 $\omega$ 及单纯形范畴 $\mathbf{\Delta}^{\mathrm{op}}$），则对**任意**模型范畴 $\mathcal{M}$（无需上纤维生成），$\mathcal{M}^{\mathcal{J}}$ 均典范配备 **Reedy 模型结构**：弱等价逐点定义，态射 $f : D \to E$ 的上纤维化与纤维化分别由逐对象的相对门闩映射（relative latching map） $D_j \amalg_{L_j D} L_j E \to E_j \in \mathcal{C}$（特例 $D = \emptyset$ 即上纤维对象 $L_j E \to E_j \in \mathcal{C}$）与相对匹配映射（relative matching map） $D_j \to E_j \times_{M_j E} M_j D \in \mathcal{F}$（特例 $E = *$ 即纤维对象 $D_j \to M_j D \in \mathcal{F}$）归纳刻画。由此跨度上的 Reedy 上纤维替换与余跨度上的 Reedy 纤维替换直接复现定义 17.19 的映射柱与映射路径构造。

最后，如同第 17.1 节在 1-范畴上局部化态射类 $W$，我们也可以在模型范畴上保持上纤维化不变、强行把一组额外态射 $S$ 提升为弱等价：

> [!IMPORTANT] 定理 17.24（左 Bousfield 局部化）
> 设 $\mathcal{M}$ 为左恰当（弱等价沿上纤维化推出稳定）的组合模型范畴，$S \subseteq \operatorname{Mor}(\mathcal{M})$ 为小态射集。记 $\mathrm{Map}^h(-, -)$ 为导出映射空间。称纤维对象 $Z \in \mathcal{M}_f$ 为**$S$-局部对象**（$S$-local），若对一切 $(f : A \to B) \in S$，诱导映射 $\mathrm{Map}^h(B, Z) \xrightarrow{\sim} \mathrm{Map}^h(A, Z)$ 为弱等价；称态射 $g : X \to Y$ 为**$S$-局部等价**（$S$-local equivalence），若对一切 $S$-局部对象 $Z$，诱导映射 $\mathrm{Map}^h(Y, Z) \xrightarrow{\sim} \mathrm{Map}^h(X, Z)$ 皆为弱等价。则存在底层范畴相同的新模型结构 $L_S \mathcal{M}$（称为**左 Bousfield 局部化**），使得：
>
> 1. $L_S \mathcal{M}$ 的上纤维化与 $\mathcal{M}$ 相同，弱等价为全体 $S$-局部等价，纤维对象恰好是全体 $S$-局部对象；
> 2. 恒等伴随 $\mathrm{id} \dashv \mathrm{id} : \mathcal{M} \rightleftarrows L_S \mathcal{M}$ 为 Quillen 伴随，诱导反射同伦局部化 $\operatorname{Ho}(L_S \mathcal{M}) \hookrightarrow \operatorname{Ho}(\mathcal{M})$。

左 Bousfield 局部化是当代同伦论的核心构造引擎：在单纯预层模型范畴上关于 Nisnevich 超覆盖与仿射直线投影 $X \times \mathbb{A}^1 \to X$ 作左 Bousfield 局部化，即得 Morel–Voevodsky 的**$\mathbb{A}^1$-动形同伦论**；在谱模型范畴上关于广义同调理论 $E_*$ 的同构类作局部化，即得经典拓扑的 $E$-局部化谱（例如 $p$-进局部化与色同伦理论，参见卷四·第 11–12 章）。

#### 例 17.25（单纯集与拓扑空间的 Quillen 等价）

  几何实现与奇异单纯复形构成 Quillen 等价 $|{-}| \dashv \mathrm{Sing} : \mathbf{sSet}_{\mathrm{KQ}} \rightleftarrows \mathbf{Top}_{\mathrm{Quillen}}$，从而 $\operatorname{Ho}(\mathbf{sSet}_{\mathrm{KQ}}) \simeq \operatorname{Ho}(\mathbf{Top}_{\mathrm{Quillen}})$：连续空间的全部弱同伦论与组合 Kan 复形完全等价。

> [!WARNING] 局部化、导出范畴与同伦极限中的三大常见误区
> 1. **自由局部化失控**：一般 $\mathcal{C}[W^{-1}]$ 可能不再局部小并破坏原有极限；需依赖反射局部化、具小共尾族的分式演算或模型范畴来控制尺寸。
> 2. **混用普通极限与同伦极限**：忘记将腿替换为上纤维化或纤维化，会把 $S^n$ 与 $\Omega X$ 错算成单点 $*$。
> 3. **混淆 $K(\mathcal{A})$ 与 $D(\mathcal{A})$**：链同伦等价必为拟同构，但反之不然。在 $\mathbf{Ch}(\mathbf{Ab})$ 中，自由分解 $0 \to \mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z} \to 0$ 到 $\mathbb{Z}/2\mathbb{Z}[0]$ 是拟同构（在 $D(\mathbf{Ab})$ 中同构），但因 $\operatorname{Hom}_\mathbf{Ab}(\mathbb{Z}/2\mathbb{Z}, \mathbb{Z}) = 0$，绝非链同伦等价（在 $K(\mathbf{Ab})$ 中不同构）。

> [!NOTE] 同调代数与同伦论的统一：从投射分解到高阶范畴
> 第 10 章与本章共同构成同调代数与同伦论的统一框架：
>
> - **投射分解 $=$ 上纤维替换**：在 $\mathbf{Ch}_{\ge 0}(R)$ 投射模型结构中，给模作投射分解 $P_\bullet \xrightarrow{\sim} M$ 与拓扑中作 CW-逼近同属 $\emptyset \xrightarrow{\in\mathcal{C}} QM \xrightarrow{\in\mathcal{F}\cap\mathcal{W}} M$；
> - **$\operatorname{Ext}^n(A,B) \cong \operatorname{Hom}_{D(\mathcal{A})}(A, B[n])$**：高阶导出函子化作局部化后的真实态射集；
> - **通往第 18 章**：模型范畴是 $(\infty,1)$-范畴的 1-范畴“坐标卡”（正如 Joyal 结构的纤维对象恰为拟范畴）；下一章将系统展开高阶范畴与同伦类型论。

——

#### 代码与类型镜像：映射锥、拟同构检测与右分式屋顶演算的实现

下面先用 TypeScript 在 $\mathbf{Ch}(\mathbf{FdVect}_\mathbb{Q})$ 上构造精确移位的**映射锥 $\operatorname{Cone}(f)$**（含 $-1$ 阶项）并凭“映射锥无环 $\iff$ 拟同构”判定拟同构；再用 Haskell 实现基于 Ore 条件的右分式屋顶演算（以整数局部化 $\mathbb{Z}[S^{-1}]$ 为例）。

  **TypeScript 实现**（有理上链复形、映射锥分块矩阵与拟同构检测）：

```typescript
// 上链复形: dims[k] = dim X(k), diffs[k]: X(k) -> X(k+1)
interface CochainComplex { dims: number[]; diffs: number[][][]; }
type ChainMap = number[][][];
const zeros = (r: number, c: number): number[][] =>
  Array.from({ length: r }, () => Array(c).fill(0));
function matMul(A: number[][], B: number[][]): number[][] {
  const r = A.length, c = B[0]?.length ?? 0, m = B.length;
  const out = zeros(r, c);
  for (let i = 0; i < r; i++) for (let j = 0; j < c; j++)
    for (let k = 0; k < m; k++) out[i][j] += A[i][k] * B[k][j];
  return out;
}
function matrixRank(M: number[][]): number {
  const A = M.map(v => v.slice()), m = A.length;
  const n = A[0]?.length ?? 0; let r = 0;
  for (let c = 0; c < n && r < m; c++) {
    let p = r; while (p < m && Math.abs(A[p][c]) < 1e-9) p++;
    if (p === m) continue;
    [A[r], A[p]] = [A[p], A[r]];
    for (let i = r + 1; i < m; i++) {
      const s = A[i][c] / A[r][c];
      for (let j = c; j < n; j++) A[i][j] -= s * A[r][j];
    }
    r++;
  }
  return r;
}
// 映射锥 (索引平移 +1, 第 k 槽存放 deg k-1 即 X(k) + Y(k-1))
function mappingCone(X: CochainComplex, Y: CochainComplex,
  f: ChainMap): CochainComplex {
  const N = Math.max(X.dims.length, Y.dims.length);
  const dx = (k: number) => X.dims[k] ?? 0;
  const dy = (k: number) => Y.dims[k] ?? 0;
  const dims: number[] = [], diffs: number[][][] = [];
  for (let k = 0; k <= N; k++) dims.push(dx(k) + dy(k - 1));
  for (let k = 0; k < N; k++) {
    const rX = dx(k + 1), cX = dx(k), rY = dy(k), cY = dy(k - 1);
    const M = zeros(rX + rY, cX + cY);
    const dXk = X.diffs[k] ?? zeros(rX, cX);
    const fk  = f[k]       ?? zeros(rY, cX);
    const dY  = (k > 0 && Y.diffs[k - 1]) || zeros(rY, cY);
    for (let i = 0; i < rX; i++)
      for (let j = 0; j < cX; j++) M[i][j] = -dXk[i][j];
    for (let i = 0; i < rY; i++) {
      for (let j = 0; j < cX; j++) M[rX + i][j] = fk[i][j];
      for (let j = 0; j < cY; j++) M[rX + i][cX + j] = dY[i][j];
    }
    diffs.push(M);
  }
  return { dims, diffs };
}
// 各阶上同调维数: dim ker(d out) - dim im(d in)
function cohomBetti(C: CochainComplex): number[] {
  return C.dims.map((dimK, k) => dimK
    - (k < C.diffs.length ? matrixRank(C.diffs[k]) : 0)
    - (k > 0 ? matrixRank(C.diffs[k - 1]) : 0));
}
// 校验微分平方为零, 并以映射锥无环性判定拟同构
function isQuasiIso(X: CochainComplex, Y: CochainComplex,
  f: ChainMap): boolean {
  const c = mappingCone(X, Y, f);
  const ok = c.diffs.slice(0, -1).every((d, k) =>
    matMul(c.diffs[k + 1], d).every(r =>
      r.every(v => Math.abs(v) < 1e-9)));
  return ok && cohomBetti(c).every(b => b === 0);
}
const X: CochainComplex = { dims: [1,1,1], diffs: [[[0]], [[1]]] };
const Y: CochainComplex = { dims: [1,0,0], diffs: [[], []] };
console.log("isQuasiIso:", isQuasiIso(X, Y, [[[1]], [], []])); // true
```

  **Haskell 实现**（右分式屋顶 `Roof` 与基于 Ore 条件的局部化复合）：

```haskell
data Roof = Roof { denom :: Integer, numer :: Integer } deriving Show
type MultSet = Integer -> Bool
-- 右 Ore 方块: 求极小 s', f' 使 f * s' == t * f' (保护 g == 0)
oreSquare :: Integer -> Integer -> (Integer, Integer)
oreSquare f t = if g == 0 then (t, f) else (t `div` g, f `div` g)
  where g = gcd (abs f) (abs t)
-- 屋顶复合: 若约简 s' 仍在 S 中则采用之, 否则退回未约简 (t, f)
composeRoof :: MultSet -> Roof -> Roof -> Maybe Roof
composeRoof inS (Roof s f) (Roof t g)
  | not (inS s && inS t) = Nothing
  | otherwise = Just (Roof (s * s') (g * f'))
  where (sr, fr) = oreSquare f t
        (s', f') = if inS sr then (sr, fr) else (t, f)
-- 屋顶等价判定 (假定 S 为非零整数可消去乘法集, 无零因子)
equivRoof :: Roof -> Roof -> Bool
equivRoof (Roof s1 f1) (Roof s2 f2) = f1 * s2 == f2 * s1
nonZero :: MultSet; nonZero = (/= 0) -- 例: 3/2 与 4/3 复合为 4/2
```

——

## 本章习题

1. **17.1** **[基础]**  **乘法幺半群的 Ore 局部化**：把交换（或非交换）幺半群 $M$ 视作单对象范畴 $\mathcal{B}M$，设 $S \subseteq M$ 为包含单位元的子幺半群。验证定义 17.2 的右分式演算公理 (RF1)–(RF3) 在 $\mathcal{B}M$ 中恰好化为代数学里的经典右 Ore 条件与右消去律，并说明定理 17.3 的屋顶模型如何精准复现经典分式幺半群 $M[S^{-1}]$。
2. **17.2** **[基础]**  **映射锥的微分公理与短正合列**：对阿贝尔范畴 $\mathcal{A}$ 中的任意链映射 $f : X^\bullet \to Y^\bullet$，显式验证：(1) $d_{\operatorname{Cone}(f)}^{n+1} \circ d_{\operatorname{Cone}(f)}^n = 0$；(2) 自然包含 $\iota^n : Y^n \to X^{n+1} \oplus Y^n$ 与自然投影 $\pi^n : X^{n+1} \oplus Y^n \to X^{n+1}$ 都是链映射，并构成逐次分裂的短正合列 $0 \to Y^\bullet \xrightarrow{\iota} \operatorname{Cone}(f) \xrightarrow{\pi} X^\bullet[1] \to 0$；(3) 该短正合列的长正合上同调序列中的连接态射恰好是 $H^n(f)$（差一符号）。
3. **17.3** **[进阶]**  **三角范畴中的同构判据与三角五引理**：直接从 Verdier 公理 (TR1)–(TR3) 以及定理 17.6(2)（$\operatorname{Hom}_{\mathcal{T}}(W, -)$ 为上同调函子）出发，利用米田引理证明：(1) 在特异三角形 $X \xrightarrow{u} Y \xrightarrow{v} Z \xrightarrow{w} X[1]$ 中，$u$ 为同构当且仅当 $Z \cong 0$；(2) 给定两特异三角形之间的态射 $(f, g, h)$，若 $f, g, h$ 中任意两个为同构，则第三个必为同构。
4. **17.4** **[进阶]**  **$K(\mathbf{Ab})$ 与 $D(\mathbf{Ab})$ 的严格区分**：考察自由阿贝尔群复形 $P^\bullet = (0 \to \mathbb{Z} \xrightarrow{\cdot 2} \mathbb{Z} \to 0)$（集中在 $-1$ 与 $0$ 阶）及位于 $0$ 阶的复形 $Q^\bullet = (\mathbb{Z}/2\mathbb{Z})[0]$。显式写出典范链映射 $\pi : P^\bullet \to Q^\bullet$，证明：(1) $\pi$ 是拟同构，从而在 $D(\mathbf{Ab})$ 中是同构；(2) $\operatorname{Hom}_{\mathbf{Ch}(\mathbf{Ab})}(Q^\bullet, P^\bullet) = 0$，因此 $\pi$ 在链同伦范畴 $K(\mathbf{Ab})$ 中**不是**同构。
5. **17.5** **[挑战]**  **Quillen 伴随的提升对偶性**：设 $L \dashv R : \mathcal{M} \rightleftarrows \mathcal{N}$ 为模型范畴间的伴随对。严格证明：对任意 $i \in \operatorname{Mor}(\mathcal{M})$ 与 $p \in \operatorname{Mor}(\mathcal{N})$，均有提升等价 $L(i) \pitchfork p \iff i \pitchfork R(p)$；并由此利用模型范畴公理 (MC2) 完整证明定义 17.21 中 (a)、(b)、(c) 三条刻画两两等价。
6. **17.6** **[编程]**  **编程构造映射锥与拟同构验证**：基于本章 TypeScript 映射锥引擎，构造从 $0, 1, 2$ 阶上链复形 $P^\bullet : \mathbb{Q} \xrightarrow{(1,0)^{\mathsf{T}}} \mathbb{Q}^2 \xrightarrow{(0,1)} \mathbb{Q}$ 到目标复形 $Q^\bullet$ 的合适链映射（先计算 $H^\bullet(P^\bullet)$ 以确定目标复形），编程生成其映射锥 $\operatorname{Cone}(f)$，验证 $d_{\operatorname{Cone}(f)}^2 = 0$，并通过计算 $\operatorname{Cone}(f)$ 的 Betti 数判定是否为拟同构。
