# 第 6 章 伴随函子与存在性定理

> [!TIP] 从范畴等价到单向最优逼近
> 伴随函子广泛出现于代数学、拓扑学、逻辑学与计算机科学之中：许多成对出现的构造——例如自由群与遗忘结构、离散拓扑与底层集合、李代数与泛包络代数之间的相互转换——本质上都构成一对伴随函子。从“双向互逆”的逐步松弛来看：
>
> - 反向函子对 $F : \mathcal{C} \rightleftarrows \mathcal{D} : G$ 之间最苛刻的关系是**严格同构**：$GF = \mathrm{id}_{\mathcal{C}}$ 且 $FG = \mathrm{id}_{\mathcal{D}}$；
> - 放宽到 2-范畴层面得到**范畴等价**：存在双向自然同构 $\mathrm{id}_{\mathcal{C}} \cong GF$ 与 $FG \cong \mathrm{id}_{\mathcal{D}}$；
> - 再放宽一步，不再要求往返复合与恒等函子同构，而只要求存在单向的自然变换**单位** $\eta : \mathrm{id}_{\mathcal{C}} \Rightarrow GF$ 与**余单位** $\varepsilon : FG \Rightarrow \mathrm{id}_{\mathcal{D}}$，彼此在“翻译意义下互逆”（满足三角恒等式）——这就是**伴随**（adjunction）。
>
> 现实数学中，绝大多数结构变换并不可逆：把向量空间遗忘成集合会丢掉线性结构，把拓扑空间遗忘成集合会丢掉开集，把实数取整会丢掉小数部分。虽然无法真正“逆转”遗忘，但通常可以寻找**最自由、最典范的逼近回退方案**。正是这种“遗忘与自由生成”、“松弛与最优约束”之间普遍存在的对称关系，使伴随成为联结现代数学与计算科学诸多分支的核心概念。

## 6.1 伴随的三种等价刻画与完整等价证明

伴随函子有三种经典定义方式：第一种直指态射集双射，最适合计算与例证；第二种基于单位与余单位的三角恒等式，纯方程化且可推广到任意 2-范畴；第三种借助逗号范畴的始/终对象，最贴近日常数学里的“泛箭头 / 自由扩张”表述。

> [!IMPORTANT] 定理 6.1（伴随函子的三种等价刻画）
> 设 $\mathcal{C}, \mathcal{D}$ 为局部小范畴，$F : \mathcal{C} \to \mathcal{D}$ 与 $G : \mathcal{D} \to \mathcal{C}$ 为一对反向函子。给出一个**伴随**（adjunction），记作 $F \dashv G$（称 $F$ 为 $G$ 的**左伴随**，$G$ 为 $F$ 的**右伴随**），等价于给出下列三类结构之一（三者之间存在典范一一对应）：
>
> 1. **态射集自然同构**（Hom-set 刻画）：对一切对象 $c \in \mathcal{C},\, d \in \mathcal{D}$，指定双射
>
> $$
> \mathcal{D}(Fc, d) \;\cong\; \mathcal{C}(c, Gd), \qquad f^\sharp \longleftrightarrow f^\flat,
> $$
>
>     称为**伴随转置**（adjoint transposition），且该双射对 $c \in \mathcal{C}$ 与 $d \in \mathcal{D}$ 双边自然。具体展开即：对任意 $h : c' \to c$、$f^\sharp : Fc \to d$ 与 $k : d \to d'$，均有
>
> $$
> (k \circ f^\sharp)^\flat = Gk \circ f^\flat, \qquad (f^\sharp \circ Fh)^\flat = f^\flat \circ h
> $$
>
>     （等价地，对任意 $u^\sharp : Fc' \to d$ 与 $v^\sharp : Fc \to d'$，$\mathcal{D}$ 中方框 $k \circ u^\sharp = v^\sharp \circ Fh$ 交换当且仅当 $\mathcal{C}$ 中转置方框 $Gk \circ u^\flat = v^\flat \circ h$ 交换）。
> 2. **单位与余单位（三角恒等式刻画）**：一对自然变换 $\eta : \mathrm{id}_{\mathcal{C}} \Rightarrow GF$（称为**单位**（unit））与 $\varepsilon : FG \Rightarrow \mathrm{id}_{\mathcal{D}}$（称为**余单位**（counit）），满足如下两条**三角恒等式**（triangle identities）：
>
> $$
> \varepsilon F \circ F\eta = \mathrm{id}_F, \qquad G\varepsilon \circ \eta G = \mathrm{id}_G.
> $$
>
>     即对一切 $c \in \mathcal{C}$ 与 $d \in \mathcal{D}$，下方两个三角形分别在 $\mathcal{D}$ 与 $\mathcal{C}$ 中交换。
> 3. **泛箭头 / 逗号范畴始对象刻画**：自然变换 $\eta : \mathrm{id}_{\mathcal{C}} \Rightarrow GF$，使得对每个对象 $c \in \mathcal{C}$，二元组 $(Fc, \eta_c : c \to GFc)$ 是逗号范畴 $c \downarrow G$ 中的**始对象**——即对任意 $d \in \mathcal{D}$ 与态射 $f : c \to Gd$，存在**唯一**态射 $f^\sharp : Fc \to d$ 使 $G(f^\sharp) \circ \eta_c = f$（对偶地，等价于给出自然变换 $\varepsilon : FG \Rightarrow \mathrm{id}_{\mathcal{D}}$ 使每个 $(Gd, \varepsilon_d)$ 是 $F \downarrow d$ 的终对象）。

第 (2) 条中的两条三角恒等式用分量交换图表示如下（上图在 $\mathcal{D}$ 中，下图在 $\mathcal{C}$ 中）：

```mermaid
flowchart LR
    n0_0["Fc"]
    n0_1["FGFc"]
    n1_1["Fc"]
    n0_0 -->|"Fη_c"| n0_1
    n0_0 -->|"id_Fc"| n1_1
    n0_1 -->|"ε_Fc"| n1_1
```

```mermaid
flowchart LR
    n0_0["Gd"]
    n0_1["GFGd"]
    n1_1["Gd"]
    n0_0 -->|"η_Gd"| n0_1
    n0_0 -->|"id_Gd"| n1_1
    n0_1 -->|"Gε_d"| n1_1
```

这两条三角恒等式有一个直观的几何解读：$\eta_c : c \to GFc$ 位于 $\mathcal{C}$ 中，而 $\varepsilon_d : FGd \to d$ 位于 $\mathcal{D}$ 中，两者无法直接复合；但经 $F$ 或 $G$“翻译”到同一范畴后，$\varepsilon_{Fc}$ 恰是 $F\eta_c$ 的左逆，$\eta_{Gd}$ 恰是 $G\varepsilon_d$ 的右逆——用弦图语言来说，就是将呈 S 形弯曲的弦图拉直。

**定理 6.1 的完整证明.** **第一步：(1) $\implies$ (2)。**
给定双边自然双射 $(-)^\flat : \mathcal{D}(Fc, d) \xrightarrow{\sim} \mathcal{C}(c, Gd)$ 及其逆 $(-)^\sharp$。对每个 $c \in \mathcal{C}$ 定义 $\eta_c \coloneqq (\mathrm{id}_{Fc})^\flat : c \to GFc$；对每个 $d \in \mathcal{D}$ 定义 $\varepsilon_d \coloneqq (\mathrm{id}_{Gd})^\sharp : FGd \to d$。

首先验证 $\eta : \mathrm{id}_{\mathcal{C}} \Rightarrow GF$ 是自然变换：任取 $h : c \to c'$，考察方程 $GFh \circ \eta_c = \eta_{c'} \circ h$。由双射自然性，两端分别等于 $(Fh \circ \mathrm{id}_{Fc})^\flat$ 与 $(\mathrm{id}_{Fc'} \circ Fh)^\flat$，显然相等。同理 $\varepsilon : FG \Rightarrow \mathrm{id}_{\mathcal{D}}$ 自然。

其次推出转置显式公式：对任意 $g : Fc \to d$，由自然性得

$$
g^\flat = (g \circ \mathrm{id}_{Fc})^\flat = Gg \circ (\mathrm{id}_{Fc})^\flat = Gg \circ \eta_c.
$$

对偶地，对任意 $f : c \to Gd$ 有 $f^\sharp = \varepsilon_d \circ Ff$。

最后检验三角恒等式：在 $f^\sharp = \varepsilon_d \circ Ff$ 中取 $d = Fc$ 与 $f = \eta_c = (\mathrm{id}_{Fc})^\flat$，立得

$$
\varepsilon_{Fc} \circ F\eta_c = (\eta_c)^\sharp = ((\mathrm{id}_{Fc})^\flat)^\sharp = \mathrm{id}_{Fc}.
$$

对偶地，在 $g^\flat = Gg \circ \eta_c$ 中取 $c = Gd$ 与 $g = \varepsilon_d = (\mathrm{id}_{Gd})^\sharp$，立得 $G\varepsilon_d \circ \eta_{Gd} = \mathrm{id}_{Gd}$。

**第二步：(2) $\implies$ (1)，且与第一步互逆。**
给定满足三角恒等式的自然变换 $(\eta, \varepsilon)$，对任意 $g : Fc \to d$ 与 $f : c \to Gd$ 定义

$$
g^\flat \coloneqq Gg \circ \eta_c : c \to Gd, \qquad f^\sharp \coloneqq \varepsilon_d \circ Ff : Fc \to d.
$$

欲证 $(g^\flat)^\sharp = g$，考察如下交换图（左三角是第一条三角恒等式，右方框是 $\varepsilon$ 的自然性方框）：

```mermaid
flowchart LR
    n0_0["Fc"]
    n0_1["FGFc"]
    n0_2["FGd"]
    n1_1["Fc"]
    n1_2["d"]
    n0_0 -->|"Fη_c"| n0_1
    n0_0 -->|"id_Fc"| n1_1
    n0_1 -->|"FGg"| n0_2
    n0_1 -->|"ε_Fc"| n1_1
    n0_2 -->|"ε_d"| n1_2
    n1_1 -->|"g"| n1_2
```

外围路径立即给出 $(g^\flat)^\sharp = \varepsilon_d \circ F(Gg \circ \eta_c) = \varepsilon_d \circ FGg \circ F\eta_c = g \circ \mathrm{id}_{Fc} = g$。完全对偶地，由 $\eta$ 的自然性与第二条三角恒等式可得 $(f^\sharp)^\flat = G(\varepsilon_d \circ Ff) \circ \eta_c = f$。至于双边自然性，对 $k : d \to d'$ 与 $h : c' \to c$ 直接由函子性与 $\eta$ 自然性算出：

$$
\begin{aligned}
(k \circ g)^\flat &= G(k\circ g)\circ \eta_c = Gk \circ (Gg \circ \eta_c) = Gk \circ g^\flat, \\
  (g \circ Fh)^\flat &= Gg \circ GFh \circ \eta_{c'} = Gg \circ \eta_c \circ h = g^\flat \circ h.
\end{aligned}
$$

而且容易核验：$(\mathrm{id}_{Fc})^\flat = G(\mathrm{id}_{Fc})\circ \eta_c = \eta_c$，$(\mathrm{id}_{Gd})^\sharp = \varepsilon_d \circ F(\mathrm{id}_{Gd}) = \varepsilon_d$，这表明 (1) 与 (2) 的转换严格互逆。

**第三步：(1) $\iff$ (3)。**
固定对象 $c \in \mathcal{C}$。在 (1) 中，对 $d$ 自然的同构 $\mathcal{D}(Fc, d) \cong \mathcal{C}(c, Gd)$ 按第 4 章正是协变函子 $\mathcal{C}(c, G-) : \mathcal{D} \to \mathbf{Set}$ 的一个表示，由米田引理（推论 4.13）等价于选定泛元素 $\eta_c = (\mathrm{id}_{Fc})^\flat \in \mathcal{C}(c, GFc)$；再由命题 4.16，这恰恰等价于 $(Fc, \eta_c)$ 是元素范畴 $\int \mathcal{C}(c, G-) \cong (c \downarrow G)$ 的始对象。反之，若自然变换 $\eta : \mathrm{id}_{\mathcal{C}} \Rightarrow GF$ 满足每个 $(Fc, \eta_c)$ 在 $c \downarrow G$ 中始，则映射 $g \mapsto Gg \circ \eta_c$ 对一切 $c, d$ 皆为双射，且自然性如第二步自动成立（亦可直接将 $\varepsilon_d : FGd \to d$ 定义为 $Gd \downarrow G$ 中从始对象 $\eta_{Gd}$ 到 $\mathrm{id}_{Gd}$ 的唯一态射，进而验证三角恒等式）。证毕。 $\blacksquare$

由第 (3) 种刻画立即得出一个构造左伴随的判定准则：**函子 $G : \mathcal{D} \to \mathcal{C}$ 存在左伴随，当且仅当对每个对象 $c \in \mathcal{C}$，逗号范畴 $c \downarrow G$ 都有始对象 $(Fc, \eta_c)$**——一旦逐对象找到始对象，$F$ 在态射上的作用以及 $\eta$ 的自然性都由始对象的唯一性自动确定。

## 6.2 跨学科的经典伴随谱系

  
  
  

| 伴随关系 $F \dashv G$ | 左伴随 $F$ | 右伴随 $G$ | 单位 $\eta$ 与余单位 $\varepsilon$ 直觉 |
| --- | --- | --- | --- |
| $\mathbf{Set} \rightleftarrows \mathbf{Vect}_k$ | 自由向量空间 $F(S)$ | 遗忘函子 $U$ | $\eta_S$: 嵌入基; $\varepsilon_V$: 形式线性组合求值 |
| $\mathbf{Set} \rightleftarrows \mathbf{Grp}$ | 自由群 $F(S)$ | 遗忘函子 $U$ | $\eta_S$: 单字母词; $\varepsilon_G$: 词在群中相乘 |
| $\mathbf{Grp} \rightleftarrows \mathbf{Ab}$ | 阿贝尔化 $G/[G,G]$ | 满包含 $i$ | $\eta_G$: 商投影; $\varepsilon_A$: 同构 $A^{\mathrm{ab}} \cong A$ |
| $\mathbf{MGraph} \rightleftarrows \mathbf{Cat}$ | 自由路径范畴 $P(G)$ | 底层有向图 $U$ | $\eta_G$: 嵌入 1-链; $\varepsilon_{\mathcal{D}}$: 执行箭头复合 |
| $\mathbf{Set} \rightleftarrows \mathbf{Top}$ | 离散拓扑 $D$ / 遗忘 $U$ | 遗忘 $U$ / 平凡拓扑 $I$ | 伴随三元组 $D \dashv U \dashv I$ |
| $\mathbf{Mon} \rightleftarrows \mathbf{Grp}$ | 群完备化 $F$ / 包含 $U$ | 包含 $U$ / 可逆元群 $R$ | 伴随三元组 $F \dashv U \dashv R$ |
| $[\mathcal{J}, \mathcal{C}] \rightleftarrows \mathcal{C}$ | 余极限 $\operatorname{colim}_{\mathcal{J}}$ / 对角 $\Delta$ | 对角 $\Delta$ / 极限 $\lim_{\mathcal{J}}$ | 伴随三元组 $\operatorname{colim}_{\mathcal{J}} \dashv \Delta \dashv \lim_{\mathcal{J}}$ |
| $\mathbb{R} \rightleftarrows \mathbb{Z}$ | 上取整 $\lceil - \rceil$ / 包含 $i$ | 包含 $i$ / 下取整 $\lfloor - \rfloor$ | Galois 三元组 $\lceil - \rceil \dashv i \dashv \lfloor - \rfloor$ |
| $\mathcal{P}(A) \rightleftarrows \mathcal{P}(B)$ | 存在像 $\exists_f$ / 拉回 $f^*$ | 拉回 $f^*$ / 全称像 $\forall_f$ | Lawvere 逻辑量词三元组 $\exists_f \dashv f^* \dashv \forall_f$ |
| $\mathbf{Set} \rightleftarrows \mathbf{Set}$ | 笛卡尔积 $-\times B$ | 函数空间 $(-)^B$ | $\eta_A$: 柯里化嵌入; $\varepsilon_C$: 求值映射 $\operatorname{ev}$ |
| $\mathbf{Vect}_k \rightleftarrows \mathbf{Vect}_k$ | 张量积 $-\otimes_k V$ | 线性映射空间 $\operatorname{Hom}_k(V, -)$ | 张量–Hom 伴随（双线性化为线性） |

#### 例 6.2（代数结构藏在余单位里：自由–遗忘与自由路径范畴）

1. **向量空间 $\mathbf{Vect}_k \rightleftarrows \mathbf{Set}$**：对集合 $S$，自由空间 $F(S)$ 由形式线性组合 $\sum_{s\in S} \lambda_s s$ 组成。单位 $\eta_S : S \to UF(S)$ 将每个元素映为单个基向量 $1\cdot s$；余单位 $\varepsilon_V : FU(V) \to V$ 将 $V$ 中向量的*形式*线性组合映至它在 $V$ 中的*实际运算结果*——例如对 $V = \mathbb{R}$，形式表达式“$2\cdot 3 + 2\cdot 1$”与“$8$”在 $FU(\mathbb{R})$ 中是两个完全不同的元素，而 $\varepsilon_{\mathbb{R}}(2\cdot 3 + 2\cdot 1) = 8$ 真正执行了线性运算。可见，余单位 $\varepsilon_V$ 本身正编码着 $V$ 之所以成为向量空间的代数结构（这将在第 7 章升级为“单子代数”理论）。
2. **有向多重图与小范畴 $P \dashv U : \mathbf{MGraph} \rightleftarrows \mathbf{Cat}$**：遗忘函子 $U : \mathbf{Cat} \to \mathbf{MGraph}$ 忘掉恒等态射与复合律，只留下点与边。左伴随 $P(G)$（**自由路径范畴**）以 $G$ 的顶点为对象，以有限首尾相接边链 $(e_1, \dots, e_n)$（含长度为 0 的空链）为态射，以链拼接为复合。单位 $\eta_G : G \to UP(G)$ 把每条原始边 $e$ 嵌入为 1-链 $(e)$；余单位 $\varepsilon_{\mathcal{D}} : PU(\mathcal{D}) \to \mathcal{D}$ 把可复合态射链 $(f_1, \dots, f_n)$ 映为其在 $\mathcal{D}$ 中的真正复合 $f_n \circ \dots \circ f_1$。两条三角恒等式的验证十分直观：
    
- $(\varepsilon_{P(G)} \circ P\eta_G)(e_1, \dots, e_n) = \varepsilon_{P(G)}\bigl(((e_1), \dots, (e_n))\bigr) = (e_1, \dots, e_n)$（把单边链拼回原链）；
- $(U\varepsilon_{\mathcal{D}} \circ \eta_{U\mathcal{D}})(f) = U\varepsilon_{\mathcal{D}}((f)) = f$（单箭头的平凡复合仍是自身）。

#### 例 6.3（Galois 连接与逻辑量词的伴随刻画）

偏序集 $(A, \le)$ 与 $(B, \le)$ 之间的伴随 $f \dashv g$ 称为**（单调）Galois 连接**，条件简化为

$$
f(a) \le b \quad \Longleftrightarrow \quad a \le g(b) \qquad (\forall a \in A,\; b \in B),
$$

等价于单位 $a \le gf(a)$ 与余单位 $fg(b) \le b$，且自动导出不动点恒等式 $fgf = f$ 与 $gfg = g$（例如对任意函数 $f : X \to Y$ 的像与原像伴随 $f_* \dashv f^{-1}$，虽一般 $S \subsetneq f^{-1}(f(S))$，却恒有 $f(f^{-1}(f(S))) = f(S)$）。

- **上下取整三元组**：$\lceil r \rceil \le n \iff r \le n$ 且 $n \le r \iff n \le \lfloor r \rfloor$，故在偏序 $\mathbb{R}, \mathbb{Z}$ 间有 $\lceil - \rceil \dashv (\mathbb{Z} \hookrightarrow \mathbb{R}) \dashv \lfloor - \rfloor$。
- **凸包与闭包**：凸子集包含 $i : \operatorname{Conv}(\mathbb{R}^2) \hookrightarrow \mathcal{P}(\mathbb{R}^2)$ 的左伴随是凸包 $c(S)$（$c(S) \subseteq C \iff S \subseteq C$）；闭子集包含 $i : \mathcal{C}(X) \hookrightarrow \mathcal{P}(X)$ 的左伴随是拓扑闭包 $\operatorname{Cl}(A)$。
- **一阶逻辑量词即伴随**：给定任意集合映射 $f : A \to B$，原像拉回 $f^* = f^{-1} : \mathcal{P}(B) \to \mathcal{P}(A)$ 同时拥有左伴随 $\exists_f$（直接像）与右伴随 $\forall_f$（全称像）：
    
$$
\begin{aligned}
\exists_f(S) &= \{b \in B \mid \exists a \in A,\; f(a) = b \land a \in S\}, \\
      \forall_f(S) &= \{b \in B \mid \forall a \in A,\; f(a) = b \implies a \in S\}.
\end{aligned}
$$

    特别取投影 $p : X \times Y \to X$，把 $\mathcal{P}(X)$ 看作单变量谓词 $Q(x)$、$\mathcal{P}(X\times Y)$ 看作双变量谓词 $R(x, y)$，拉回 $p^*(Q)(x, y) \equiv Q(x)$ 只是引入哑变量 $y$。那么伴随关系 $\exists_p \dashv p^* \dashv \forall_p$ 逐字翻译成逻辑推导规则：
    
$$
\begin{aligned}
\bigl(\exists y,\, R(x,y) \vdash Q(x)\bigr) &\;\Longleftrightarrow\; \bigl(R(x,y) \vdash Q(x)\bigr), \\
      \bigl(Q(x) \vdash \forall y,\, R(x,y)\bigr) &\;\Longleftrightarrow\; \bigl(Q(x) \vdash R(x,y)\bigr).
\end{aligned}
$$

    这一对应（Lawvere 逻辑量词刻画）将一阶逻辑的量词推导规则完全纳入了伴随函子框架。

#### 例 6.4（极限、余极限与笛卡尔闭性皆为伴随）

- 范畴 $\mathcal{C}$ 拥有全体 $\mathcal{J}$-形极限（余极限），当且仅当对角函子 $\Delta : \mathcal{C} \to [\mathcal{J}, \mathcal{C}]$ 有右伴随 $\lim_{\mathcal{J}}$（左伴随 $\operatorname{colim}_{\mathcal{J}}$）：
    
$$
[\mathcal{J}, \mathcal{C}](\Delta c, D) \cong \mathcal{C}(c, \lim_{\mathcal{J}} D), \qquad
      \mathcal{C}(\operatorname{colim}_{\mathcal{J}} D, c) \cong [\mathcal{J}, \mathcal{C}](D, \Delta c).
$$

    特化 $\mathcal{J} = \emptyset$ 得始/终对象 $0 \dashv (! : \mathcal{C} \to \mathbf{1}) \dashv 1$；特化 $\mathcal{J} = \mathbf{1} + \mathbf{1}$（二元离散范畴）得余积与积 $(+) \dashv \Delta \dashv (\times)$。
- 范畴 $\mathcal{C}$ 称为**笛卡尔闭范畴**（cartesian closed category, CCC），若它有有限积且对每个 $B \in \mathcal{C}$，函子 $-\times B : \mathcal{C} \to \mathcal{C}$ 有右伴随 $(-)^B$，即自然同构 $\mathcal{C}(A \times B, C) \cong \mathcal{C}(A, C^B)$（柯里化），其余单位正是求值态射 $\operatorname{ev}_{B,C} : C^B \times B \to C$。$\mathbf{Set}$、$\mathbf{Cat}$ 以及任意小范畴的预层范畴 $[\mathcal{A}^{\mathrm{op}}, \mathbf{Set}]$ 都是笛卡尔闭范畴（参见第 9、11 章）。

## 6.3 伴随演算与反射子范畴

正如线性代数中矩阵的转置满足 $(AB)^T = B^T A^T$，伴随函子也遵循一套简洁的形式演算律：

> [!IMPORTANT] 命题 6.5（伴随的唯一性、复合律与等价关系）
> 1. **唯一性**：若 $F, F' : \mathcal{C} \to \mathcal{D}$ 均为 $G : \mathcal{D} \to \mathcal{C}$ 的左伴随（分别带单位/余单位 $(\eta, \varepsilon)$ 与 $(\eta', \varepsilon')$），则存在**唯一**自然同构 $\theta : F \cong F'$ 与单位、余单位相容（即 $G\theta \circ \eta = \eta'$ 且 $\varepsilon' \circ \theta G = \varepsilon$），显式公式为 $\theta = \varepsilon F' \circ F\eta'$。对偶地，右伴随亦在唯一自然同构意义下唯一。
> 2. **复合律**：若 $F \dashv G : \mathcal{C} \rightleftarrows \mathcal{D}$ 且 $F' \dashv G' : \mathcal{D} \rightleftarrows \mathcal{E}$，则复合函子构成伴随 $F'F \dashv GG'$，其单位与余单位分别为 $\bar{\eta} = G\eta' F \circ \eta$ 与 $\bar{\varepsilon} = \varepsilon' \circ F'\varepsilon G'$：
>
> $$
> \mathcal{E}(F'Fc, e) \;\cong\; \mathcal{D}(Fc, G'e) \;\cong\; \mathcal{C}(c, GG'e).
> $$
> 3. **与范畴等价的互化**：一方面，任何范畴等价 $(F, G, \eta, \varepsilon)$ 都可通过修改 $\eta$ 或 $\varepsilon$ 中的一个，升级为满足三角恒等式的**伴随等价**（adjoint equivalence）；另一方面，任何伴随 $F \dashv G$ 限制到“单位分量同构的对象满子范畴 $\operatorname{Fix}(GF)$”与“余单位分量同构的对象满子范畴 $\operatorname{Fix}(FG)$”之间时，必诱导出一个范畴等价。

**证明.** (1) 综合米田视角，复合自然同构 $\mathcal{D}(F'c, d) \cong \mathcal{C}(c, Gd) \cong \mathcal{D}(Fc, d)$ 由米田嵌入（推论 4.9）唯一对应自然同构 $\theta_c : Fc \cong F'c$，追踪 $\mathrm{id}_{F'c}$ 经第一步映至 $\eta'_c$ 再经第二步映至 $\varepsilon_{F'c} \circ F\eta'_c$ 即得显式公式。
(2) 态射集自然同构直接复合即得，追踪 $\mathrm{id}_{F'Fc}$ 与 $\mathrm{id}_{GG'e}$ 即得 $\bar{\eta}, \bar{\varepsilon}$。
(3) 对后半句，若 $\eta_c$ 同构，因 $\varepsilon_{Fc} \circ F\eta_c = \mathrm{id}_{Fc}$ 且 $F\eta_c$ 同构，故 $\varepsilon_{Fc} = (F\eta_c)^{-1}$ 必同构，从而 $F$ 保持落入 $\operatorname{Fix}(FG)$；对偶地 $G$ 保持落入 $\operatorname{Fix}(GF)$，限制后即为等价（对于前半句，只需令 $\psi = G\varepsilon \circ \eta G$ 并替换 $\varepsilon' = \varepsilon \circ F\psi^{-1}$ 即可消去偏差，使三角恒等式成立）。 $\blacksquare$

> [!IMPORTANT] 命题 6.6（全忠实判别与反射子范畴）
> 设 $F \dashv G : \mathcal{C} \rightleftarrows \mathcal{D}$ 带余单位 $\varepsilon : FG \Rightarrow \mathrm{id}_{\mathcal{D}}$。则：
>
> 1. $G$ 忠实 $\iff$ 每个分量 $\varepsilon_d$ 都是满态射；
> 2. $G$ 满 $\iff$ 每个分量 $\varepsilon_d$ 都是分裂单态射；
> 3. $G$ 全忠实 $\iff$ 余单位 $\varepsilon : FG \cong \mathrm{id}_{\mathcal{D}}$ 是自然同构。
>
> 特别地，若满子范畴包含 $i : \mathcal{D} \hookrightarrow \mathcal{C}$ 有左伴随 $L : \mathcal{C} \to \mathcal{D}$（称为**反射子**（reflector）或**局部化**），则称 $\mathcal{D}$ 为 $\mathcal{C}$ 的**反射子范畴**（reflective subcategory）。此时 $\mathcal{D}$ 继承 $\mathcal{C}$ 中全部极限与余极限：包含 $i$ 创造一切极限，且 $\mathcal{D}$ 中图的余极限等于先在 $\mathcal{C}$ 中取余极限再施加反射子 $L$。

阿贝尔群 $\mathbf{Ab} \hookrightarrow \mathbf{Grp}$（反射子为阿贝尔化）、紧 Hausdorff 空间 $\mathbf{CptHff} \hookrightarrow \mathbf{Top}$（反射子为 Stone–\v{C}ech 紧化 $\beta$）、层范畴 $\mathbf{Sh}(X) \hookrightarrow [\mathcal{O}(X)^{\mathrm{op}}, \mathbf{Set}]$（反射子为层化函子）以及小范畴 $\mathbf{Cat} \hookrightarrow [\Delta^{\mathrm{op}}, \mathbf{Set}]$（神经嵌入的左伴随为同伦范畴 $\operatorname{ho}$，由此立得 $\mathbf{Cat}$ 既完备又余完备）都是这一原理的重要例证。

## 6.4 RAPL 定理与伴随函子存在定理

> [!IMPORTANT] 定理 6.7（RAPL / LAPC 定理：右伴随保极限，左伴随保余极限）
> 设 $F \dashv G : \mathcal{C} \rightleftarrows \mathcal{D}$ 是一对伴随函子。则：
>
> - 右伴随 $G : \mathcal{D} \to \mathcal{C}$ 保持 $\mathcal{D}$ 中存在的一切极限（**R**ight **A**djoints **P**reserve **L**imits, **RAPL**）；
> - 左伴随 $F : \mathcal{C} \to \mathcal{D}$ 保持 $\mathcal{C}$ 中存在的一切余极限（**L**eft **A**djoints **P**reserve **C**olimits, **LAPC**）。

**证明.** 由对偶性，只需证明右伴随 $G$ 保极限。设 $D : \mathcal{J} \to \mathcal{D}$ 是存在极限 $\lim D$ 的图。对任意对象 $c \in \mathcal{C}$，我们有一连串关于 $c$ 自然的同构：

$$
\begin{aligned}
\mathcal{C}\bigl(c,\, G(\lim D)\bigr)
  &\;\cong\; \mathcal{D}\bigl(Fc,\, \lim D\bigr) && \text{（由伴随 } F \dashv G\text{）} \\
  &\;\cong\; \lim_{j\in\mathcal{J}} \mathcal{D}(Fc, D(j)) && \text{（由可表函子保极限，定理~5.11）} \\
  &\;\cong\; \lim_{j\in\mathcal{J}} \mathcal{C}(c, GD(j)) && \text{（再次由伴随 } F \dashv G\text{）} \\
  &\;\cong\; \operatorname{Cone}(c, G \circ D) && \text{（由 }\mathbf{Set}\text{ 中极限公式，定理~5.6）.}
\end{aligned}
$$

因此 $G(\lim D)$ 表示预层 $\operatorname{Cone}(-, G\circ D)$。按极限的可表定义（定义 5.2）与米田引理，立即得出 $G(\lim D)$ 正是图 $G \circ D$ 的极限（且诱导极限锥正是 $G$ 作用在原极限锥上的像），证毕。 $\blacksquare$

> **注 6.8（RAPL 定理的五项重要推论）**：

1. **算术与基数律的范畴根源**：在 $\mathbf{Set}$（或任意带有限余积的笛卡尔闭范畴）中，由 $(-\times B) \dashv (-)^B$ 立得左伴随 $-\times B$ 保余积、右伴随 $(-)^B$ 保积，且逆变自伴随 $A^{(-)} : \mathbf{Set}^{\mathrm{op}} \to \mathbf{Set}$ 把余积变为积，于是自动产出中学算术恒等式：
    
$$
\begin{aligned}
0 \times B \cong 0, &\qquad (A_1 + A_2)\times B \cong (A_1\times B) + (A_2\times B), \\
      (A_1\times A_2)^B \cong A_1^B \times A_2^B, &\qquad A^{B_1 + B_2} \cong A^{B_1} \times A^{B_2}.
\end{aligned}
$$

    顺便立刻证明 $\mathbf{Vect}_k$ **不是**笛卡尔闭范畴：因为 $\mathbf{Vect}_k$ 的始对象也是零对象 $0$，但对任意非零空间 $B \neq 0$ 有 $0 \oplus B \cong B \ncong 0$。
2. **张量积右正合且对直和分配**：由 $(-\otimes_R M) \dashv \operatorname{Hom}_R(M, -)$ 立得张量积保持余极限（从而对任意直和分配且在同调代数中右正合，相应地**右伴随 $\operatorname{Hom}$ 左正合**）。
3. **原像保交又保并**：由 $\exists_f \dashv f^{-1} \dashv \forall_f$ 立知 $f^{-1}$ 既是左伴随又是右伴随，故同时保持任意交与任意并；而直接像 $\exists_f$ 仅是左伴随，只保并不保交。
4. **极限与极限可交换**：由 $\Delta \dashv \lim_{\mathcal{J}}$ 知 $\lim_{\mathcal{J}}$ 是右伴随，故保一切极限，即 $\lim_{i\in\mathcal{I}}\lim_{j\in\mathcal{J}} D(i,j) \cong \lim_{j\in\mathcal{J}}\lim_{i\in\mathcal{I}} D(i,j)$（Fubini 定理的极限版）。
5. **否定伴随存在的判据**：域的遗忘函子 $U : \mathbf{Field} \to \mathbf{Set}$ 不存在左伴随，因为若存在左伴随 $F$，则 $F(\emptyset)$ 必须是 $\mathbf{Field}$ 的始对象，但不同特征的域之间不存在域同态，故 $\mathbf{Field}$ 无始对象。同理，$U : \mathbf{Grp} \to \mathbf{Set}$ 不存在右伴随，因为它不保始对象（$U(\{e\}) = 1 \neq \emptyset$）。

既然“有左伴随 $\implies$ 保极限”，自然要追问它的**逆命题**：若函子 $G : \mathcal{D} \to \mathcal{C}$ 保持一切极限，且 $\mathcal{D}$ 完备，那么 $G$ 是否必有左伴随？这正是著名的**伴随函子存在定理**（Adjoint Functor Theorems），我们先看无需考虑大小障碍的偏序集版本：

> [!IMPORTANT] 命题 6.9（偏序集伴随函子定理）
> 设 $(A, \le)$ 为偏序集，$(B, \le)$ 为**完备**偏序集（任意子集都有下确界 $\bigwedge$），$g : B \to A$ 为保序映射。则 $g$ 有左伴随 $f : A \to B$ 当且仅当 $g$ 保持任意下确界；且此时左伴随由显式公式给出：
>
> $$
> f(a) \;=\; \bigwedge \{b \in B \mid a \le g(b)\}.
> $$

**证明.** 必要性即 RAPL 定理。证充分性：由 $B$ 完备，上式良定义；若 $a \le a'$，则 $\{b \mid a' \le g(b)\} \subseteq \{b \mid a \le g(b)\}$，取更大集合的下确界更小，故 $f(a) \le f(a')$，$f$ 保序。检验单位：因 $g$ 保任意下确界，

$$
g(f(a)) = g\Bigl(\bigwedge_{a \le g(b)} b\Bigr) = \bigwedge_{a \le g(b)} g(b) \ge a
$$

（因为 $a$ 是集合 $\{g(b) \mid a \le g(b)\}$ 的下界，故必小于等于其最大下界）。检验余单位：对任意 $z \in B$，显然 $g(z) \le g(z)$，故 $z \in \{b \mid g(z) \le g(b)\}$，于是 $f(g(z)) = \bigwedge_{g(z)\le g(b)} b \le z$。在偏序集中三角恒等式自动成立，故 $f \dashv g$。 $\blacksquare$

此定理直接解释了为何“凸集之交仍凸”导出凸包公式 $c(S) = \bigcap \{C \text{ 凸} \mid S \subseteq C\}$，以及为何“闭集之交仍闭”导出闭包公式 $\operatorname{Cl}(S) = \bigcap \{F \text{ 闭} \mid S \subseteq F\}$。

能否直接把 $f(a) = \bigwedge_{a\le g(b)} b$ 照搬到一般范畴，令 $F(a) = \lim_{(a\downarrow G)} P_a$（其中 $P_a : (a \downarrow G) \to \mathcal{D}$ 是遗忘投影）？这里隐藏着一个深刻的大小障碍：若 $\mathcal{D}$ 是大范畴，则逗号范畴 $a \downarrow G$ 通常也是**大范畴**，而 $\mathcal{D}$ 的完备性只保证**小极限**存在（而且仅限制于“小完备范畴”也行不通——由 Freyd 定理，任意小完备范畴必退化为完备偏序集，见习题 6.5）。为此需要引入替代大极限的小性控制条件——**解集条件**（solution set / 弱始集）：

> [!IMPORTANT] 定理 6.10（Freyd 一般伴随函子定理（GAFT））
> 设 $\mathcal{D}$ 为局部小的完备范畴，$G : \mathcal{D} \to \mathcal{C}$ 为函子。假设满足**解集条件**：对每个对象 $c \in \mathcal{C}$，逗号范畴 $c \downarrow G$ 均存在一个**弱始集**（weakly initial set） $\mathcal{S}_c$——即一个小集合，使得对 $c \downarrow G$ 中任意对象 $x$，都存在 $s \in \mathcal{S}_c$ 与至少一条态射 $s \to x$。则：
>
> $$
> G \text{ 存在左伴随} \quad \Longleftrightarrow \quad G \text{ 保持一切小极限}.
> $$

**证明主干.** 只需证充分性。根据推论（$G$ 有左伴随 $\iff$ 每个 $c \downarrow G$ 有始对象），对任意固定 $c \in \mathcal{C}$ 分两步完成：

1. **第一步（逗号范畴完备）**：因为 $G$ 保小极限，遗忘函子 $P_c : (c \downarrow G) \to \mathcal{D}$ 严格创造一切小极限；又因 $\mathcal{D}$ 完备且局部小，故 $c \downarrow G$ 亦完备且局部小。
2. **第二步（弱始集的极限即始对象）**：把小集合 $\mathcal{S}_c$ 视作 $c \downarrow G$ 的满子范畴（因局部小故它仍是小范畴），取包含函子 $\mathcal{S}_c \hookrightarrow (c \downarrow G)$ 的小极限锥 $(0,\, p_s : 0 \to s)_{s\in\mathcal{S}_c}$。断言 $0$ 是 $c \downarrow G$ 的始对象：
    
- *存在性*：对任意对象 $x$，取 $s \in \mathcal{S}_c$ 与态射 $j : s \to x$，复合 $j \circ p_s : 0 \to x$ 即得态射。
- *唯一性*：任取平行态射 $u, v : 0 \rightrightarrows x$，作它们的等化子 $e : E \to 0$。因 $\mathcal{S}_c$ 弱始，存在 $s \in \mathcal{S}_c$ 与 $h : s \to E$。考察自态射 $e \circ h \circ p_s : 0 \to 0$：对任意 $s' \in \mathcal{S}_c$，由于 $p_{s'} \circ e \circ h : s \to s'$ 是小满子范畴 $\mathcal{S}_c$ 中的态射，由极限锥条件有
        
$$
p_{s'} \circ (e \circ h \circ p_s) = (p_{s'} \circ e \circ h) \circ p_s = p_{s'} = p_{s'} \circ \mathrm{id}_0.
$$

        由极限锥投影的联合消去律（第 5.1 节）推得 $e \circ h \circ p_s = \mathrm{id}_0$，于是 $u = u \circ e \circ h \circ p_s = v \circ e \circ h \circ p_s = v$。

由此每个 $c \downarrow G$ 均有始对象，故 $G$ 必有左伴随。 $\blacksquare$

借助 GAFT，无需手写繁复的生成元与关系，即可直接证明常见代数遗忘函子（如 $\mathbf{Grp} \to \mathbf{Set}$、$\mathbf{Grp} \to \mathbf{Mon}$、$\mathbf{Ring} \to \mathbf{Set}$）皆有左伴随（利用生成子群基数上界 $\max(|\mathbb{N}|, |A|)$ 构造弱始集）。在拓扑学与泛函分析中，解集条件往往不易直接验证；如果对源范畴 $\mathcal{D}$ 施加更强的“余生成”与“良幂”小性控制，则可彻底消去解集假设，得到更加易用的特殊伴随函子定理。

称范畴 $\mathcal{D}$ 为**良幂的**（well-powered），若其每个对象的子对象同构类 $\operatorname{Sub}_{\mathcal{D}}(d)$ 皆为小集合；称对象小集 $\mathcal{G} \subseteq \operatorname{Ob}(\mathcal{D})$ 为**余生成集**（cogenerating set，亦称余分离集），若对 $\mathcal{D}$ 中任意两条不同平行态射 $u \neq v : x \rightrightarrows y$，都存在 $g \in \mathcal{G}$ 与态射 $h : y \to g$ 使 $h \circ u \neq h \circ v$。

> [!IMPORTANT] 定理 6.11（Freyd 特殊伴随函子定理（SAFT））
> 设 $\mathcal{D}$ 为局部小、完备且良幂的范畴，并且拥有一个小余生成集 $\mathcal{G}$；设 $\mathcal{C}$ 为局部小范畴，$G : \mathcal{D} \to \mathcal{C}$ 为函子。则：
>
> $$
> G \text{ 存在左伴随} \quad \Longleftrightarrow \quad G \text{ 保持一切小极限}.
> $$

**证明主干.** 只需证充分性。固定 $c \in \mathcal{C}$，分三步构造逗号范畴 $c \downarrow G$ 的始对象：

1. **逗号范畴完备且良幂**：因 $G$ 保持小极限，遗忘投影 $P_c : (c \downarrow G) \to \mathcal{D}$ 创造一切小极限，故 $c \downarrow G$ 局部小且完备；又 $P_c$ 保持并反映单态射（单态射可由拉回刻画），故由 $\mathcal{D}$ 良幂推知 $c \downarrow G$ 亦良幂。
2. **构造极小子对象 $0_c$**：因 $\mathcal{G}$ 与每个态射集 $\mathcal{C}(c, Gg)$ 均为小集合，在 $c \downarrow G$ 中形成小积
    
$$
P \;\coloneqq\; \prod_{g \in \mathcal{G}} \prod_{f \in \mathcal{C}(c, Gg)} (g, f).
$$

    再由 $c \downarrow G$ 良幂，$P$ 的全体子对象构成小集，取其广义拉回（交）得极小子对象 $m : 0_c \hookrightarrow P$。
3. **验证 $0_c$ 为始对象**：*唯一性*——对任意平行对 $u, v : 0_c \rightrightarrows x$，其等化子 $e : E \hookrightarrow 0_c$ 复合 $m$ 仍为 $P$ 的子对象，故 $m$ 分解通过 $m \circ e$，即存在 $s : 0_c \to E$ 使 $m \circ e \circ s = m$；由 $m$ 单得 $e \circ s = \mathrm{id}_{0_c}$，从而 $e$ 既为单态射又为分裂满态射（同构），故 $u = v$。*存在性*——对任意对象 $(d, \alpha : c \to Gd)$，形成小积 $K \coloneqq \prod_{g \in \mathcal{G}} \prod_{h \in \mathcal{D}(d, g)} (g, Gh \circ \alpha)$。由于 $\mathcal{G}$ 为余生成集，典范态射 $\iota : (d, \alpha) \to K$（分量为 $h$）必为单态射；另一方面，将每个 $(g, h)$-分量取为 $P$ 到因子 $(g, Gh \circ \alpha)$ 的投影，给出态射 $q : P \to K$。作 $\iota$ 沿 $q$ 的拉回得子对象 $Q = P \times_K (d, \alpha) \hookrightarrow P$；因 $0_c$ 为 $P$ 的最小子对象，$m$ 分解通过 $Q$，复合拉回投影即得态射 $0_c \to Q \to (d, \alpha)$。

故每个 $c \downarrow G$ 皆有始对象，$G$ 必存在左伴随。 $\blacksquare$

#### 例 6.12（SAFT 与 Stone–\v{C}ech 紧化）

考察紧 Hausdorff 空间满包含 $U : \mathbf{cHaus} \hookrightarrow \mathbf{Top}$（$\mathbf{cHaus}$ 亦记作 $\mathbf{CptHff}$）：

- **完备与保极限**：由 Tychonoff 定理，任意族紧 Hausdorff 空间的乘积仍紧 Hausdorff；平行连续映射的等化子为闭子空间，仍紧 Hausdorff。故 $\mathbf{cHaus}$ 完备且 $U$ 保持一切小极限。
- **良幂性**：$\mathbf{cHaus}$ 中的单态射为单射连续映射，因源紧靶 Hausdorff 故必为闭嵌入，从而任一对象 $X$ 的子对象与其闭子集族一一对应（构成小集合），故良幂。
- **单对象余生成集**：由 Urysohn 引理，任意紧 Hausdorff 空间皆正规，连续函数 $X \to [0, 1]$ 分离任意两点，因此单元素集 $\{[0, 1]\}$ 构成余生成集。

由定理 6.11，包含函子 $U$ 必有左伴随反射子 $\beta : \mathbf{Top} \to \mathbf{cHaus}$，即 **Stone–\v{C}ech 紧化**（详见卷二·第 2 章）；而且 SAFT 证明中的极小子对象构造直接给出了显式模型：$\beta X$ 恰为求值映射 $X \to [0, 1]^{\mathbf{Top}(X, [0, 1])}$ 之像在积空间中的闭包。

## 6.5 代码与类型镜像：Haskell 的 Adjunction 类型类与单子伏笔

在 Haskell 中，伴随函子不仅停留在纸面公式，更是标准库 `adjunctions`（`Data.Functor.Adjunction`）里的第一等抽象。

——

#### 代码与类型镜像：Haskell `Adjunction` 类型类、柯里化伴随与 State 单子预告

由于 $\mathbf{Hask}$ 近似于 $\mathbf{Set}$，任何 $\mathbf{Hask}$ 上的右伴随自函子 `u` 都自动可表（由命题 4.4，`u a  = (f () -> a)`）。下面的类型类直接对应于定理 6.1 中 (1) 与 (2) 的互推公式：

```haskell
{-# LANGUAGE MultiParamTypeClasses, FunctionalDependencies #-}

-- 对应 Haskell 标准库 Data.Functor.Adjunction
class (Functor f, Functor u) => Adjunction f u | f -> u, u -> f where
  unit         :: a -> u (f a)
  counit       :: f (u a) -> a
  leftAdjunct  :: (f a -> b) -> (a -> u b)
  rightAdjunct :: (a -> u b) -> (f a -> b)

  -- 两组定义的等价互推（定理 6.1 的代码版）
  unit           = leftAdjunct id
  counit         = rightAdjunct id
  leftAdjunct g  = fmap g . unit
  rightAdjunct f = counit . fmap f

-- 经典实例：笛卡尔闭柯里化伴随 (- x s) -| (s -> -)
-- 注意：在 Haskell 中 (,) s 实际是 s x -，与 - x s 自然同构
instance Adjunction ((,) s) ((->) s) where
  unit a       = \s -> (s, a)           -- a -> (s -> (s, a))
  counit (s,f) = f s                    -- (s, s -> a) -> a  (即 eval)
  leftAdjunct g a s    = g (s, a)       -- curry
  rightAdjunct f (s,a) = f a s          -- uncurry

-- 预告（通往第 7 章）：
-- 复合 u . f 即 State 单子：type State s a = s -> (s, a)
-- 复合 f . u 即 Store 余单子：type Store s a = (s, s -> a)
stateReturn :: a -> (s -> (s, a))
stateReturn = unit                      -- Monad 的 return 就是伴随的 unit

stateJoin :: (s -> (s, s -> (s, a))) -> (s -> (s, a))
stateJoin = fmap counit                 -- Monad 的 join 就是 u (counit (f a))
```

在 TypeScript 中，我们可以显式实现柯里化伴随并编写运行期三角恒等式校验，同时观察如何直接用 `unit` 与 `counit` 构造出状态单子 `State<S, A>`：

```typescript
// 1. 柯里化伴随 F(A) = [S, A]  -|  G(B) = (s: S) => B
type Pair<S, A> = readonly [S, A];
type Reader<S, B> = (s: S) => B;

const mapF = <S, A, B>(h: (a: A) => B) => ([s, a]: Pair<S, A>): Pair<S, B> => [s, h(a)];
const mapG = <S, A, B>(h: (a: A) => B) => (g: Reader<S, A>): Reader<S, B> => (s) => h(g(s));

const unit = <S, A>(a: A): Reader<S, Pair<S, A>> => (s) => [s, a];
const counit = <S, B>([s, f]: Pair<S, Reader<S, B>>): B => f(s);

const leftAdjunct = <S, A, B>(g: (p: Pair<S, A>) => B) =>
  (a: A): Reader<S, B> => mapG<S, Pair<S, A>, B>(g)(unit<S, A>(a));

const rightAdjunct = <S, A, B>(f: (a: A) => Reader<S, B>) =>
  (p: Pair<S, A>): B => counit<S, B>(mapF<S, A, Reader<S, B>>(f)(p));

// 验证两条三角恒等式:
// (1) counit(F(unit)(s, a)) === [s, a]
// (2) G(counit)(unit(g))(s) === g(s)
const checkTriangle1 = <S, A>(p: Pair<S, A>): Pair<S, A> =>
  counit(mapF<S, A, Reader<S, Pair<S, A>>>(unit)(p));

const checkTriangle2 = <S, B>(g: Reader<S, B>, s: S): B =>
  mapG<S, Pair<S, Reader<S, B>>, B>(counit)(unit(g))(s);

// 2. Galois 连接三元组：ceil -| incl -| floor
const galoisFloor = (n: number, r: number): boolean =>
  (n <= r) === (n <= Math.floor(r));
const galoisCeil = (r: number, n: number): boolean =>
  (Math.ceil(r) <= n) === (r <= n);
```

——

> [!WARNING] 伴随理论的三大高频误区
> 1. **左右方向与对偶反转**：在 $\mathcal{D}(Fc, d) \cong \mathcal{C}(c, Gd)$ 中，$F$ 在 $\operatorname{Hom}$ 的**左**边故为左伴随，$G$ 在**右**边故为右伴随。牢记口诀 **RAPL / LAPC**（右伴随保极限，左伴随保余极限）。特别注意：对偶化伴随 $F \dashv G$ 时，我们同时反转了 $\mathcal{C}$ 与 $\mathcal{D}$ 的箭头，因此得到 $G^{\mathrm{op}} \dashv F^{\mathrm{op}}$——左伴随是把余极限映成*余极限*，切勿与逆变可表函子“把余极限变成极限”混淆。
> 2. **范畴等价的 $(\eta, \varepsilon)$ 未必自动满足三角恒等式**：若 $(F, G, \eta, \varepsilon)$ 是一个范畴等价，虽必有 $F \dashv G$ 且 $G \dashv F$，但原始给定的 $\eta$ 和 $\varepsilon$ 未必恰好满足三角恒等式，必须按命题 6.5(3) 修正其中一个才能构成伴随等价。
> 3. **保极限并不自动推出存在左伴随**：仅靠 $G : \mathcal{D} \to \mathcal{C}$ 连续不足以保证左伴随存在（即使 $\mathcal{C} = \mathbf{1}$，$G : \mathcal{D} \to \mathbf{1}$ 永远保极限，却仅当 $\mathcal{D}$ 有始对象时才有左伴随）。必须同时具备 $\mathcal{D}$ 的完备性与解集或良幂余生成集等大小控制条件（定理 6.10 与定理 6.11）。

> [!NOTE] 多维透视：理解伴随函子的四重视角
> - **转置与存在性视角**：以态射集自然双射与“拉直 S 形弦图”的三角恒等式建立直接运算直觉，再以四行米田论证证明 RAPL 定理，并经由弱始解集与良幂余生成集构造出 Freyd 一般与特殊伴随函子定理（GAFT / SAFT）。
> - **高阶结构与反射视角**：将自由构造、Frobenius 互反、Lawvere 逻辑量词、反射子范畴、同调正合性与单纯集神经嵌入统一到伴随演算框架之中，揭示伴随在 2-范畴与现代数学中的核心地位。
> - **具体模型与序论视角**：借助自由路径范畴 $P \dashv U$ 将单位嵌入、余单位求值与三角恒等式细算到底，并经由偏序集伴随定理与 Galois 连接直观呈现凸包、拓扑闭包等最优逼近构造。
> - **等价弱化与计算视角**：把伴随视为“范畴等价向单向最优妥协的自然松弛”，统摄乘积、余积与指数柯里化，并借 `Adjunction` 引出下一编核心——**单子与余单子**。

## 本章习题

1. **6.1** **[基础]** （Galois 连接的等价刻画与不动点）
    设 $(A, \le)$ 与 $(B, \le)$ 为偏序集，$f : A \to B$ 与 $g : B \to A$ 为保序映射。不引用一般定理，直接证明下列两条件等价：
    (a) 对一切 $a \in A, b \in B$，有 $f(a) \le b \iff a \le g(b)$；
    (b) 对一切 $a \in A$ 有 $a \le g(f(a))$，且对一切 $b \in B$ 有 $f(g(b)) \le b$。
    并由此推出 $fgf = f$ 与 $gfg = g$。
2. **6.2** **[基础]** （Lawvere 逻辑量词三元组）
    设 $f : K \to L$ 为任意集合映射，$f^* : \mathcal{P}(L) \to \mathcal{P}(K)$ 为原像映射 $S \mapsto f^{-1}(S)$。
    (a) 严格验证例 6.3 中定义的 $\exists_f$ 与 $\forall_f$ 满足伴随三元组 $\exists_f \dashv f^* \dashv \forall_f$；
    (b) 取 $p : X \times Y \to X$ 为第一投影，把 $\exists_p \dashv p^*$ 与 $p^* \dashv \forall_p$ 的单位和余单位逐条翻译为一阶谓词逻辑中的重言式（例如 $R(x,y) \implies \exists y'\, R(x,y')$ 等）。
3. **6.3** **[进阶]** （全忠实右伴随的余单位刻画）
    设 $F \dashv G : \mathcal{C} \rightleftarrows \mathcal{D}$ 为伴随，余单位为 $\varepsilon : FG \Rightarrow \mathrm{id}_{\mathcal{D}}$。利用米田引理与转置公式 $g^\flat = Gg \circ \eta_c$，严格证明：
    (a) $G$ 忠实 $\iff$ 对一切 $d \in \mathcal{D}$，$\varepsilon_d$ 是满态射；
    (b) $G$ 全忠实 $\iff$ 余单位 $\varepsilon$ 是自然同构。
4. **6.4** **[进阶]** （RAPL 定理的实战应用）
    (a) 利用 RAPL / LAPC 定理证明：遗忘函子 $U : \mathbf{Grp} \to \mathbf{Set}$ 没有右伴随，且域的遗忘函子 $U : \mathbf{Field} \to \mathbf{Set}$ 既无左伴随也无右伴随；
    (b) 结合第 5 章习题 5.2 中“$f$ 是单态射 $\iff$ 自身核对为拉回”的刻画与 RAPL 定理，两行证明：**任何右伴随都保持单态射，任何左伴随都保持满态射**。
5. **6.5** **[挑战]** （Freyd 小完备范畴定理）
    设小范畴 $\mathcal{A}$ 具有全部小积。证明 $\mathcal{A}$ 必然是一个预序（从而等价于一个完备偏序集）。（提示：反证法。若 $\mathcal{A}$ 不是预序，则存在对象 $A, B$ 与两条不同的平行态射 $f \neq g : A \rightrightarrows B$；令小集合 $I = \operatorname{Mor}(\mathcal{A})$ 并考虑幂对象 $B^I$，比较态射集基数 $|\mathcal{A}(A, B^I)| \ge 2^{|I|}$ 与 $|\operatorname{Mor}(\mathcal{A})| = |I|$，导出 Cantor 矛盾。）
6. **6.6** **[编程]** （乘积/余积伴随与 State 单子构造）
    (a) 仿照第 6.5 节中的柯里化伴随，证明在任意带有限余积的范畴中，二元余积函子 $(+) : \mathcal{C} \times \mathcal{C} \to \mathcal{C}$ 是对角函子 $\Delta : \mathcal{C} \to \mathcal{C} \times \mathcal{C}$ 的左伴随，并写出其单位与余单位的显式公式；
    (b) 在 Haskell 或 TypeScript 中，仅利用 `Adjunction ((,) s) ((->) s)` 的 `unit`、`counit` 和 `fmap`（不手动展开闭包），实现状态单子的 `return`、`join` 与 `bind (>>=)`，以及 `Store` 余单子的 `extract` 与 `duplicate`，并验证单子左右单位律恰好来自伴随的两条三角恒等式。
