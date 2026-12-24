# 第 1 章 集合公理、超限归纳与实数完备性等价环

> [!TIP] 分析学为何始于实数完备性与无穷集合
> 如果只做有限次四则运算，有理数域 $\mathbb{Q}$ 似乎已经足够。然而早在发现 $\sqrt{2} \notin \mathbb{Q}$ 时，人们便意识到几何直线在稠密的有理点之间仍有不可数多个空隙。19 世纪，数学家在研究 Fourier 级数的收敛点集与函数间断点集的复杂性时，又促使 Georg Cantor 建立了集合论、基数理论与超限序数。
>
>   由此形成了现代分析学的两种互补风格：**软分析**（soft analysis）借助选择公理、Zorn 引理与拓扑结构，在不显式构造公式的情况下确立存在性；**硬分析**（hard analysis）则依托实数完备性、区间套与定量不等式，给出精确的误差估计。本章从 ZFC 公理与超限归纳出发，证明实数完备性的七个等价命题，并以 Cantor 集与“魔鬼楼梯”展示实函数的典型反例。

## 1.1 ZFC 公理系统、选择公理、Zorn 引理与超限归纳

在朴素集合论中，“所有不属于自身的集合构成的集合” $R = \{x \mid x \notin x\}$ 触发了 Russell 悖论。为给分析学（以及卷一·第 1 章所述的局部小范畴与 Grothendieck 宇宙）提供无矛盾的地基，现代数学普遍采用 **Zermelo–Fraenkel 带选择公理的公理系统**（ZFC）。

  
  
  
**表 1.1：ZFC 公理系统核心公理速览（分析学视角）**

  
  
| **公理名称** | **核心断言** | **分析学中的典型角色** |
| --- | --- | --- |
| 外延公理 | 同元素即同集合 | 集合相等的唯一判据 |
| 空集与配对 | 存在 $\emptyset$ 与 $\{a, b\}$ | 构造有序对 $(a,b)=\{\{a\},\{a,b\}\}$ |
| 分离模式 | $\{x\in A \mid \varphi(x)\}$ 为集合 | 水平集 $\{f > c\}$ 与子空间合法性 |
| 并集与幂集 | 存在 $\bigcup \mathcal{F}$ 与 $\mathcal{P}(A)$ | 生成拓扑、$\sigma$-代数与实数势 $2^{\aleph_0}$ |
| 无穷公理 | 存在归纳集（从而存在 $\mathbb{N}$） | 序列、级数与自然数归纳法的源头 |
| 替换模式 | 集合在类函数下的像仍为集合 | 构造超限序数与递归序列 |
| 基础（正则） | 非空集必有 $\in$-极小元 | 排除 $x \in x$ 与无穷递降 $\in$-链 |
| **选择公理**（AC） | 非空集族的笛卡尔积非空 | Zorn 引理、Hahn–Banach、Tychonoff |

  

### 1.1.1 良序集、超限归纳与超限递归

自然数归纳法依赖于 $(\mathbb{N}, \le)$ 的最小元性质。将这一性质推广到任意无穷层级，便得到**良序集**与**超限归纳**。

> [!NOTE] 定义 1.1（偏序集、全序集与良序集）
> 设 $(P, \le)$ 为偏序集（自反、反对称、传递；见卷一·例 1.8）。
>
> 1. 若对任意 $x, y \in P$ 均有 $x \le y$ 或 $y \le x$，称 $(P, \le)$ 为**全序集**（或**链**，chain）。
> 2. 若 $P$ 的每个非空子集 $S \subseteq P$ 均含**最小元**（即存在 $m \in S$ 使 $\forall s \in S,\, m \le s$），称 $(P, \le)$ 为**良序集**（well-ordered set）（良序必为全序，因为双元素集 $\{x,y\}$ 有最小元）。
> 3. 对良序集 $(W, \le)$ 中的元素 $\alpha \in W$，称 $W_{<\alpha} \coloneqq \{\beta \in W \mid \beta < \alpha\}$ 为 $\alpha$ 决定的**真初段**（proper initial segment）。

在 von Neumann 构造中，每个**序数**（ordinal） $\alpha$ 恰等于所有小于它的序数构成的集合 $\alpha = \{\beta \mid \beta < \alpha\}$：从 $0 = \emptyset$、后继序数 $\alpha + 1 = \alpha \cup \{\alpha\}$ 到第一个无穷极限序数 $\omega = \mathbb{N}$，再延续至 $\omega + 1, \dots, \omega \cdot 2, \dots, \omega_1$（首个不可数序数）。任意良序集均序同构于唯一一个序数。

> [!IMPORTANT] 定理 1.2（超限归纳与超限递归原理）
> 设 $(W, \le)$ 为良序集。
>
> 1. **超限归纳**：若子集 $S \subseteq W$ 满足“对一切 $\alpha \in W$，只要 $W_{<\alpha} \subseteq S$ 就有 $\alpha \in S$”，则 $S = W$。
> 2. **超限递归**：设 $X$ 为集合，对每个 $\alpha \in W$ 及任意定义在真初段上的函数 $g : W_{<\alpha} \to X$，给定规则 $G(\alpha, g) \in X$。则存在唯一函数 $f : W \to X$，使得对一切 $\alpha \in W$ 均有
>
> $$
> f(\alpha) = G\bigl(\alpha,\, f|_{W_{<\alpha}}\bigr).
> $$

**证明.** (1) 反证：若 $W \setminus S \neq \emptyset$，由 $W$ 的良序性，$W \setminus S$ 有最小元 $\alpha_0$。于是凡满足 $\beta < \alpha_0$ 的元素均属于 $S$，即 $W_{<\alpha_0} \subseteq S$。按假设立得 $\alpha_0 \in S$，矛盾。

  (2) **唯一性**：若 $f_1, f_2$ 均满足递归式，令 $S = \{\alpha \in W \mid f_1(\alpha) = f_2(\alpha)\}$。若 $W_{<\alpha} \subseteq S$，则 $f_1|_{W_{<\alpha}} = f_2|_{W_{<\alpha}}$，从而 $f_1(\alpha) = G(\alpha, f_1|_{W_{<\alpha}}) = G(\alpha, f_2|_{W_{<\alpha}}) = f_2(\alpha)$，由 (1) 知 $S = W$。

  **存在性**：称定义在初段 $I \subseteq W$（满足 $\beta < \alpha \in I \Rightarrow \beta \in I$）上的函数 $h : I \to X$ 为*局部解*，若对一切 $\alpha \in I$ 有 $h(\alpha) = G(\alpha, h|_{W_{<\alpha}})$。与唯一性完全同理，任意两个局部解在其公共定义域（必为初段）上完全一致。令 $T = \{\alpha \in W \mid \text{存在定义在 } W_{\le \alpha} \text{ 上的局部解 } h_\alpha\}$。若 $W_{<\alpha} \subseteq T$，则将所有 $\beta < \alpha$ 对应的局部解 $h_\beta$ 取并，得良定义的局部解 $\tilde{h} : W_{<\alpha} \to X$，再补定义 $h_\alpha(\alpha) \coloneqq G(\alpha, \tilde{h})$ 即得 $W_{\le\alpha}$ 上的局部解，故 $\alpha \in T$。由 (1) 知 $T = W$，于是 $f = \bigcup_{\alpha \in W} h_\alpha$ 即为所求全局函数。 $\blacksquare$

### 1.1.2 选择公理、Zorn 引理与良序定理的等价三角

在分析学中，很少有人直接使用良序定理，但几乎每个核心非构造性定理（Hahn–Banach 延拓、Tychonoff 乘积紧性、极大理想存在性、Hamel 基）都依赖 **Zorn 引理**。回想卷一·例 1.18：在范畴 $\mathbf{Set}$ 中，选择公理精确等价于“每个满态射都是分裂满态射”。

> [!NOTE] 定义 1.3（上界与极大元）
> 设 $(P, \le)$ 为偏序集，$C \subseteq P$。若 $u \in P$ 满足 $\forall c \in C,\, c \le u$，称 $u$ 为 $C$ 的**上界**。若 $m \in P$ 满足“不存在 $x \in P$ 使 $m < x$”（即 $m \le x \Rightarrow x = m$），称 $m$ 为 $P$ 的**极大元**（maximal element）。

> [!IMPORTANT] 定理 1.4（选择公理、Zorn 引理与良序定理等价）
> 在 ZF 公理系统下，以下三个命题两两等价：
>
> 1. **选择公理**（AC）：对任意非空集合族 $\{A_i\}_{i \in I}$（每个 $A_i \neq \emptyset$），存在选择函数 $c : I \to \bigcup_{i\in I} A_i$ 使 $\forall i \in I,\, c(i) \in A_i$；
> 2. **Zorn 引理**：设 $(P, \le)$ 为非空偏序集，若 $P$ 中每条链（全序子集）$C \subseteq P$ 在 $P$ 中均有上界，则 $P$ 至少存在一个极大元；
> 3. **Zermelo 良序定理**：任意集合 $X$ 上皆存在一个良序关系 $\preceq$。

```mermaid
flowchart LR
    n0_1["选择公理 (AC)"]
    n1_0["良序定理 (WO)"]
    n1_2["Zorn 引理"]
    n0_1 -->|"超限递归"| n1_2
    n1_0 -->|"取纤维最小元"| n0_1
    n1_2 -->|"初段扩张偏序"| n1_0
```

**证明.** **(iii) $\Rightarrow$ (i)**：给定非空集族 $\{A_i\}_{i \in I}$，对并集 $X = \bigcup_{i \in I} A_i$ 赋予良序 $\preceq$，令 $c(i) \coloneqq \min_{\preceq} A_i$ 即得选择函数。

  **(ii) $\Rightarrow$ (iii)**：任给集合 $X$，考察由 $X$ 的子集及其上的良序组成的偏序集
  
$$
\mathcal{W} \coloneqq \{(A, \preceq_A) \mid A \subseteq X,\; \preceq_A \text{ 是 } A \text{ 上的良序}\},
$$

  定义延拓偏序：$(A, \preceq_A) \sqsubseteq (B, \preceq_B)$ 当且仅当 $A$ 是 $B$ 的初段且 $\preceq_B|_A = \preceq_A$。显然 $(\emptyset, \emptyset) \in \mathcal{W}$ 故 $\mathcal{W} \neq \emptyset$。对任意链 $\mathcal{C} = \{(A_i, \preceq_i)\}_{i\in I} \subseteq \mathcal{W}$，令 $A^* = \bigcup_i A_i$ 并在其上取一致并序 $\preceq^*$。对任意非空 $S \subseteq A^*$，取某 $i$ 使 $S \cap A_i \neq \emptyset$，设 $m = \min_{\preceq_i}(S \cap A_i)$；因所有更大的 $A_j$ 都以 $A_i$ 为初段，$m$ 必小于 $A_j \setminus A_i$ 中一切元素，故 $m = \min_{\preceq^*} S$。于是 $(A^*, \preceq^*) \in \mathcal{W}$ 是链 $\mathcal{C}$ 的上界。由 Zorn 引理，存在极大元 $(M, \preceq_M)$。若 $M \neq X$，任取 $x_0 \in X \setminus M$ 并将其置为 $M \cup \{x_0\}$ 的最大元，便得到真扩张 $(M, \preceq_M) \sqsubsetneq (M \cup \{x_0\}, \preceq')$，矛盾。故 $M = X$。

  **(i) $\Rightarrow$ (ii)**：先假定 $P$ 无极大元以导矛盾。由 AC，可取两个选择函数：对每条链 $C \subseteq P$ 选定一个上界 $u(C) \in P$；再对每个非空“严格上界集” $U^+(C) \coloneqq \{x \in P \mid \forall c \in C,\, c < x\}$ 选定一个元素 $s(C) \in U^+(C)$。注意若链 $C$ 有上界 $u(C)$，因 $P$ 无极大元，必存在 $y > u(C)$，故 $y \in U^+(C)$，即 $U^+(C)$ 恒非空。

  现在由 Hartogs 引理（无需 AC，取 $P$ 全部子集上所有良序的序型即得一个不能单射嵌入 $P$ 的序数 $\kappa$），在良序集 $\kappa$ 上用定理 1.2(2) 做超限递归：对每个 $\alpha < \kappa$，若像集 $C_\alpha \coloneqq \{f(\beta) \mid \beta < \alpha\}$ 是 $P$ 中的一条链，就令
  
$$
f(\alpha) \coloneqq s(C_\alpha) \in U^+(C_\alpha)
$$

  （否则取 $P$ 中某固定元 $p_0$）。容易用超限归纳验证：对一切 $\alpha < \kappa$，$f|_{<\alpha}$ 严格保序（$\beta < \gamma < \alpha \Rightarrow f(\beta) < f(\gamma)$），从而 $C_\alpha$ 恒为链且 $f : \kappa \to P$ 是严格递增单射，这与 $\kappa$ 不可单射嵌入 $P$ 矛盾。因此 $P$ 必有极大元。 $\blacksquare$

#### 例 1.5（Zorn 引理的应用：Hamel 基与非连续加性函数）

  将实数 $\mathbb{R}$ 视作有理数域 $\mathbb{Q}$ 上的向量空间，所有线性无关子集在包含序 $\subseteq$ 下满足链并仍线性无关，故由 Zorn 引理存在极大线性无关集 $\mathcal{B} \subset \mathbb{R}$（称为 **Hamel 基**）。于是每个 $x \in \mathbb{R}$ 可唯一表为 $\mathcal{B}$ 中有限个基元的 $\mathbb{Q}$-线性组合。任取非比例赋值 $\phi : \mathcal{B} \to \mathbb{R}$（例如将某两个基元 $e_1, e_2 \in \mathcal{B}$ 分别映为 $1, 0$，其余映为 $0$）并 $\mathbb{Q}$-线性延拓至 $f : \mathbb{R} \to \mathbb{R}$，便得到满足 Cauchy 函数方程
  
$$
f(x + y) = f(x) + f(y), \qquad \forall x, y \in \mathbb{R}
$$

  的**非连续解**，而且可证其图像在 $\mathbb{R}^2$ 中处处稠密。结合第 4–5 章的 Lusin 定理与 Steinhaus 定理还可证明，它甚至不是 Lebesgue 可测函数。

> [!WARNING] Zorn 引理的三大高频误用
> 1. **忘记检验偏序集非空**：若 $P = \emptyset$，则空链无上界；应用前必须先构造至少一个起点元素 $p_0 \in P$。
> 2. **仅检验可数递增链 $x_1 \le x_2 \le \cdots$**：Zorn 引理要求**任意**全序链（包括不可数链）都存在上界。例如 $\omega_1$ 中每个可数链都有上界，但 $\omega_1$ 本身无最大/极大元。
> 3. **混淆极大元与最大元**：Zorn 引理只保证“没有比它更大的元素”（极大元），通常既不唯一，也未必大于所有其他元素（如不同 Hamel 基彼此不可比）。

## 1.2 实数完备性的七大等价命题与 Dedekind/Cauchy 构造

有理数域 $(\mathbb{Q}, +, \cdot, \le)$ 是一个有序域，却不完备：集合 $A = \{q \in \mathbb{Q} \mid q^2 < 2\}$ 非空且有上界 $2$，但在 $\mathbb{Q}$ 中没有最小上界。

> [!NOTE] 定义 1.6（有序域与 Archimedean 性质）
> 称一个配备全序 $\le$ 的域 $(F, +, \cdot, \le)$ 为**有序域**（ordered field），若序与运算相容：$x \le y \Rightarrow x + z \le y + z$，且 $x \ge 0,\, y \ge 0 \Rightarrow xy \ge 0$。若对任意 $x \in F$ 均存在 $n \in \mathbb{N}$ 使 $n > x$（等价于对任意 $\varepsilon > 0$ 存在 $n \in \mathbb{N}_{>0}$ 使 $1/n < \varepsilon$），称 $F$ 满足 **Archimedean 性质**。

在有序域 $F$ 中可定义绝对值 $|x| \coloneqq \max(x, -x)$、开区间 $(a,b) \coloneqq \{x \in F \mid a < x < b\}$ 以及序列极限与 Cauchy 序列（以 $F$ 中正元 $\varepsilon > 0$ 度量）。从 $\mathbb{Q}$ 构造完备有序域 $\mathbb{R}$ 有两条经典路径：

- **Dedekind 分割（序完备化）**：定义**分割**为真非空下闭集 $L \subsetneq \mathbb{Q}$，满足无最大元且 $(p < q \in L \Rightarrow p \in L)$；以包含关系作序，则任何有上界分割族的上确界直接就是它们的并集 $\bigcup_\alpha L_\alpha$，由此直接给出确界原理。
- **Cauchy 商构造（度量完备化）**：取 $\mathbb{Q}$ 中全体 Cauchy 序列构成交换环 $\mathcal{C}(\mathbb{Q})$，模去趋于 $0$ 的序列构成的极大理想 $\mathcal{N}_0$，即得域 $\mathbb{R} \coloneqq \mathcal{C}(\mathbb{Q})/\mathcal{N}_0$。此构造可直接推广到任意度量空间（见第 2 章一致完备化）。

> [!IMPORTANT] 定理 1.7（完备有序域的唯一性）
> 满足确界原理的有序域（必自动满足 Archimedean 性质）在**唯一的有序域同构**意义下是唯一的，统一记为 $\mathbb{R}$。

**证明.** 首先，若有序域 $F$ 满足确界原理，则 $F$ 必具 Archimedean 性质：否则 $\mathbb{N} \subset F$ 有上界，设 $s = \sup \mathbb{N}$，则 $s - 1$ 非上界，故存在 $n \in \mathbb{N}$ 使 $n > s - 1$，从而 $n + 1 > s$，矛盾。其次，设 $F_1, F_2$ 为两个完备有序域。因特征为 $0$，两者各含唯一同构于 $\mathbb{Q}$ 的素域嵌入 $\iota_k : \mathbb{Q} \hookrightarrow F_k$。由 Archimedean 性质，$\iota_k(\mathbb{Q})$ 在 $F_k$ 中序稠密（对任意 $x < y$ 取 $n > (y-x)^{-1}$ 及最小整数 $m > nx$ 得 $x < m/n < y$）。定义 $\Phi : F_1 \to F_2$ 为
  
$$
\Phi(x) \coloneqq \sup_{F_2} \bigl\{\iota_2(q) \mid q \in \mathbb{Q},\; \iota_1(q) < x\bigr\}.
$$

  因每个 $x \in F_1$ 恰等于其左有理集的上确界，容易验证 $\Phi$ 保序、双射，且在稠密子集 $\mathbb{Q}$ 上保加乘运算；由保序与稠密性立即延拓至全域保加乘，故 $\Phi$ 为有序域同构。又任何有序域同构必逐点固定素域 $\mathbb{Q}$，再由保序与序稠密性即得其唯一性。 $\blacksquare$

### 1.2.1 实数完备性的七大等价环

在 Archimedean 有序域的框架下，确界原理、单调有界、闭区间套、Bolzano–Weierstrass、Cauchy 完备性、Heine–Borel 有限覆盖与拓扑连通性这七个命题两两等价，构成一个逻辑闭环。

> [!IMPORTANT] 定理 1.8（实数完备性的七大等价命题）
> 设 $F$ 为 **Archimedean 有序域**，以开区间 $(a,b)$ 为基赋予序拓扑，则以下七条命题两两等价：
>
> 1. **(LUB) 确界原理**：每个非空有上界子集 $A \subseteq F$ 在 $F$ 中存在上确界 $\sup A$；
> 2. **(MCT) 单调有界定理**：每个单调递增有上界的序列在 $F$ 中收敛；
> 3. **(NIP) Cantor 闭区间套定理**：任一递降闭区间列 $[a_1, b_1] \supseteq [a_2, b_2] \supseteq \cdots$ 交集非空（若 $b_n - a_n \to 0$ 则恰含唯一一点）；
> 4. **(BW) Bolzano–Weierstrass 定理**：每个有界序列必含收敛子列；
> 5. **(CC) Cauchy 完备性**：每个 Cauchy 序列在 $F$ 中收敛；
> 6. **(HB) Heine–Borel 有限覆盖定理**：任意闭区间 $[a, b]$ 的任一开覆盖必含有限子覆盖；
> 7. **(CONN) 拓扑连通性**：$F$ 不能分解为两个非空不相交开集之并。

```mermaid
flowchart LR
    n0_0["(LUB)"]
    n0_1["(MCT)"]
    n0_2["(NIP)"]
    n0_3["(BW)"]
    n1_0["(CONN)"]
    n1_2["(HB)"]
    n1_3["(CC)"]
    n0_0 --> n0_1
    n0_1 --> n0_2
    n0_2 --> n0_3
    n0_3 --> n1_3
    n1_0 --> n0_0
    n1_2 --> n1_0
    n1_3 --> n1_2
```

**证明.** 我们严格验证上述七步闭环（每一步仅依赖当前前提与 Archimedean 性质）：

  **(1) $\Rightarrow$ (2)**：设 $(a_n)$ 单调递增且有上界，令 $s = \sup\{a_n \mid n \ge 1\}$。对任意 $\varepsilon > 0$，$s - \varepsilon$ 非上界，故存在 $N$ 使 $a_N > s - \varepsilon$；由单调性，对一切 $n \ge N$ 有 $s - \varepsilon < a_N \le a_n \le s$，即 $a_n \to s$。

  **(2) $\Rightarrow$ (3)**：对闭区间套 $[a_n, b_n]$，$(a_n)$ 递增且以 $b_1$ 为上界，$(-b_n)$ 递增且以 $-a_1$ 为上界。由 (2)，$a_n \to a$、$b_n \to b$ 且对一切 $n$ 有 $a_n \le a \le b \le b_n$，故 $[a, b] \subseteq \bigcap_{n=1}^\infty [a_n, b_n] \neq \emptyset$；若 $b_n - a_n \to 0$，则 $a = b$ 为唯一公共点。

  **(3) $\Rightarrow$ (4)**：设有界序列 $(x_n) \subseteq [a_0, b_0]$。二分构造嵌套闭区间：若 $[a_k, b_k]$ 含无穷多项 $x_n$，取其中点 $m_k = (a_k+b_k)/2$，将 $[a_{k+1}, b_{k+1}]$ 选为含无穷多项的左半或右半区间。因 $b_k - a_k = (b_0 - a_0)2^{-k}$，由 Archimedean 性质（$2^k > k$）知 $b_k - a_k \to 0$。由 (3) 存在唯一 $c \in \bigcap_k [a_k, b_k]$。递推选取下标 $n_1 < n_2 < \cdots$ 使 $x_{n_k} \in [a_k, b_k]$，则 $|x_{n_k} - c| \le (b_0 - a_0)2^{-k} \to 0$。

  **(4) $\Rightarrow$ (5)**：设 $(x_n)$ 为 Cauchy 序列。取 $\varepsilon = 1$ 得 $N_0$ 使 $n \ge N_0 \Rightarrow |x_n - x_{N_0}| < 1$，故 $(x_n)$ 有界。由 (4) 存在收敛子列 $x_{n_k} \to L$。任给 $\varepsilon > 0$，取 $N$ 使 $m, n \ge N \Rightarrow |x_m - x_n| < \varepsilon/2$，再取 $k$ 使 $n_k \ge N$ 且 $|x_{n_k} - L| < \varepsilon/2$，则对一切 $n \ge N$ 有
  
$$
|x_n - L| \le |x_n - x_{n_k}| + |x_{n_k} - L| < \varepsilon.
$$

  **(5) $\Rightarrow$ (6)**：反证。设闭区间 $[a, b]$ 存在开覆盖 $\mathcal{U}$ 不含有限子覆盖。令 $[a_0, b_0] = [a, b]$；若 $[a_k, b_k]$ 无有限子覆盖，则其左半与右半闭区间至少有一段无有限子覆盖，记为 $[a_{k+1}, b_{k+1}]$。对任意 $m \ge k$ 有 $0 \le a_m - a_k \le b_k - a_k = (b - a)2^{-k}$，由 Archimedean 性质知 $(a_k)$ 与 $(b_k)$ 均为 Cauchy 序列且 $b_k - a_k \to 0$。由 (5)，两者收敛于同一点 $c \in [a, b]$。取 $U \in \mathcal{U}$ 使 $c \in U$，再取 $\delta > 0$ 使 $(c - \delta, c + \delta) \subseteq U$。由 Archimedean 性质，充分大的 $k$ 满足 $b_k - a_k < \delta$，故 $[a_k, b_k] \subseteq (c - \delta, c + \delta) \subseteq U$，单元素族 $\{U\}$ 即覆盖 $[a_k, b_k]$，矛盾。

  **(6) $\Rightarrow$ (7)**：反证。设 $F = U \cup V$，其中 $U, V$ 为非空不相交开集。任取 $a \in U,\, b \in V$，不妨设 $a < b$。对每个 $x \in [a, b]$，存在开区间 $I_x = (c_x, d_x) \ni x$ 完全落入 $U$（当 $x \in U$）或完全落入 $V$（当 $x \in V$）。由 (6)，开覆盖 $\{I_x\}_{x\in[a,b]}$ 含有限子覆盖 $\mathcal{F} = \{I_1, \dots, I_m\}$。记 $\mathcal{F}_U = \{I_j \in \mathcal{F} \mid I_j \subseteq U\}$，并在 $\mathcal{F}_U$ 上建交图（两区间相交则连边），取包含覆盖 $a$ 的区间 $I_{j_0}$ 的有限连通分量 $\mathcal{K} \subseteq \mathcal{F}_U$。因 $\mathcal{K}$ 有限，令 $M \coloneqq \max\{d_j \mid I_j \in \mathcal{K}\} > a$。
  
- 断言 $(a, M) \subseteq \bigcup_{I_j \in \mathcal{K}} I_j$：若存在 $p \in (a, M)$ 不属该并集，将 $\mathcal{K}$ 分为 $\mathcal{K}_- = \{I_j \in \mathcal{K} \mid d_j \le p\}$ 与 $\mathcal{K}_+ = \{I_j \in \mathcal{K} \mid c_j \ge p\}$；因 $p$ 不落入任何 $I_j \in \mathcal{K}$，必有 $\mathcal{K} = \mathcal{K}_- \sqcup \mathcal{K}_+$。但 $I_{j_0} \in \mathcal{K}_-$（若 $d_{j_0} > p$ 则因 $c_{j_0} < a < p$ 得 $p \in I_{j_0}$，矛盾）且取达最大值 $M > p$ 的区间落入 $\mathcal{K}_+$，而 $\mathcal{K}_-$ 与 $\mathcal{K}_+$ 中区间互不相交，与 $\mathcal{K}$ 连通矛盾。
- 从而若 $M > b$，立得 $b \in (a, M) \subseteq U$，与 $b \in V$ 矛盾；若 $M \le b$，则 $M \in [a, b]$ 必被某个 $I_k \in \mathcal{F}$ 覆盖。因 $M = d_{j^*}$（$I_{j^*} \in \mathcal{K}$）且 $c_k < M < d_k$，故 $I_k \cap I_{j^*} \neq \emptyset$：若 $I_k \subseteq V$，则 $U \cap V \neq \emptyset$ 矛盾；若 $I_k \subseteq U$，则 $I_k$ 必并入连通分量 $\mathcal{K}$，导致 $d_k \le M$，与 $M < d_k$ 矛盾。

  **(7) $\Rightarrow$ (1)**：反证。设非空有上界集 $A \subseteq F$ 在 $F$ 中无上确界。令 $B = \{x \in F \mid x \text{ 是 } A \text{ 的上界}\}$，$L = F \setminus B = \{x \in F \mid \exists a \in A,\, x < a\}$。显然 $L \cap B = \emptyset$、$L \cup B = F$，且两者均非空（任取 $a \in A$ 有 $a-1 \in L$）。对任意 $x \in L$，取 $a \in A$ 使 $x < a$，则 $(-\infty, a) \subseteq L$ 为 $x$ 的开邻域，故 $L$ 开；对任意 $x \in B$，因 $A$ 无最小上界，必存在 $y \in B$ 使 $y < x$，从而 $(y, +\infty) \subseteq B$ 为 $x$ 的开邻域，故 $B$ 开。这与 (7) 连通性矛盾。 $\blacksquare$

> [!WARNING] Cauchy 完备 $\nRightarrow$ 实数完备：Archimedean 性质不可省略
> 定理 1.8 中的“Archimedean 有序域”前提不可省略。考察实系数形式 Laurent 级数域
>
> $$
> \mathbb{R}((t)) \coloneqq \Bigl\{\sum_{k=m}^{\infty} c_k t^k \;\Big|\; m \in \mathbb{Z},\; c_k \in \mathbb{R}\Bigr\},
> $$
>
>   规定非零级数为正当且仅当其最低次非零系数 $c_m > 0$。则 $0 < t < r$ 对一切实数 $r > 0$ 成立，即 $t$ 是无穷小元，$\mathbb{R}((t))$ 是**非 Archimedean 有序域**。在序拓扑下，$\{t^N\}_{N\in\mathbb{N}}$ 在正元中可数共初：对任意正元 $\varepsilon = a_r t^r + \cdots$（$a_r > 0$），取 $N \coloneqq \max(1, r+1) \in \mathbb{N}$ 总有 $0 < t^N \le t^{r+1} < \varepsilon$。因此若 $(x_n)$ 为 Cauchy 序列，则对每个 $k \in \mathbb{Z}$ 存在 $N_k$ 使一切 $m, n \ge N_k$ 满足 $|x_m - x_n| < t^{k+1}$；按序定义，这直接迫使 $x_m$ 与 $x_n$ 在一切不高于 $k$ 次的项上完全相同，即每个 $t^k$ 系数均最终常值（且最低次数一致有下界）。由这些极限系数构成级数 $x \in \mathbb{R}((t))$：对任意正元 $\varepsilon = a_r t^r + \cdots$，当 $n \ge N_r$ 时 $x_n - x$ 仅含 $r+1$ 次及以上项，从而 $|x_n - x| < \varepsilon$，故 $x_n \to x$。由此可见 $\mathbb{R}((t))$ 满足 Cauchy 完备性；然而有上界集合 $\{n t \mid n \in \mathbb{N}\}$（例如以 $1$ 为上界）在 $\mathbb{R}((t))$ 中**没有上确界**（对任意上界 $u$，由 $(n+1)t \le u$ 即得 $nt \le u - t$，故 $u - t$ 仍是上界）。

## 1.3 序拓扑、Cantor 集与病态实函数初遇

在任意全序集 $(X, \le)$ 上，以所有开射线 $(-\infty, b), (a, +\infty)$ 及开区间 $(a, b)$ 生成的拓扑称为**序拓扑**（order topology）。实直线的标准度量拓扑恰为序拓扑，其中的闭子集已能呈现复杂的分形结构。

### 1.3.1 Cantor 三分集：零长度的不可数完备集

> [!NOTE] 定义 1.9（Cantor 三分集）
> 令 $C_0 = [0, 1]$。对每个 $k \ge 0$，将 $C_k$ 中每一段闭区间三等分并挖去中间开区间，得到由 $2^{k+1}$ 个长度为 $3^{-(k+1)}$ 的互不相交闭区间组成的 $C_{k+1}$。定义 **Cantor 三分集**为
>
> $$
> \mathcal{C} \coloneqq \bigcap_{k=0}^{\infty} C_k.
> $$

> [!IMPORTANT] 定理 1.10（Cantor 集的四大拓扑与基数性质）
> Cantor 集 $\mathcal{C} \subset [0, 1]$ 具有如下等价刻画与性质：
>
> 1. **三进制刻画**：$\mathcal{C} = \Bigl\{\sum_{j=1}^{\infty} \frac{a_j}{3^j} \;\Big|\; a_j \in \{0, 2\}\Bigr\}$；
> 2. **紧致且无处稠密**：$\mathcal{C}$ 是闭有界集（紧致），不含任何非空开区间（内点为空），且被挖去开区间总长度为 $\sum_{k=0}^\infty \frac{2^k}{3^{k+1}} = 1$；
> 3. **完备集（无孤立点）**：$\mathcal{C}$ 中任意点 $x$ 的任意邻域都含异于 $x$ 的 $\mathcal{C}$ 中点；
> 4. **连续统势**：$|\mathcal{C}| = |\mathbb{R}| = 2^{\aleph_0}$（不可数）。

**证明.** (1) 归纳可见，$C_k$ 恰由在三进制展开前 $k$ 位中不使用数字 $1$ 的数构成（端点如 $1/3 = 0.1_3 = 0.0\overline{2}_3$ 允许用无 $1$ 展开表示），取交即得三进制刻画。

  (2) 每个 $C_k$ 是有限闭区间之并故闭，任意闭集之交 $\mathcal{C}$ 仍闭且含于 $[0,1]$。若 $\mathcal{C}$ 含非空开区间 $(u, v)$，取 $k$ 使 $3^{-k} < v - u$，则 $(u,v)$ 不可能落入 $C_k$ 的任何长度为 $3^{-k}$ 的连通闭区间，矛盾。被挖开区间总长为 $\frac{1}{3} \sum_{k=0}^\infty \left(\frac{2}{3}\right)^k = 1$。

  (3) 任取 $x = \sum_{j=1}^\infty a_j 3^{-j} \in \mathcal{C}$（$a_j \in \{0,2\}$）及 $\varepsilon > 0$。取 $N$ 使 $2 \cdot 3^{-N} < \varepsilon$，仅翻转第 $N$ 位（$0 \leftrightarrow 2$）得 $y \in \mathcal{C}$，则 $0 < |x - y| = 2 \cdot 3^{-N} < \varepsilon$，故 $x$ 非孤立点。

  (4) 定义映射 $\psi : \mathcal{C} \to [0, 1]$，将 $\sum_{j=1}^\infty a_j 3^{-j}$（$a_j \in \{0, 2\}$）映为二进制小数 $\sum_{j=1}^\infty \frac{a_j / 2}{2^j}$。因每个 $t \in [0, 1]$ 都有二进制展开，$\psi$ 为满射；结合 $\mathcal{C} \subseteq [0, 1]$ 与 Cantor–Schröder–Bernstein 定理，立得 $|\mathcal{C}| = |[0, 1]| = |\mathbb{R}|$。 $\blacksquare$

### 1.3.2 若干典型反例实函数

初等微积分容易让人以为“连续函数几乎处处可微，且几乎处处导数为零必为常函数”。下面的 Cantor 函数、Thomae 函数与 Weierstrass 函数分别从反面说明，连续性、单调性与可微性之间存在显著差异。

#### 例 1.11（Cantor–Lebesgue 魔鬼楼梯函数）

  沿用定理 1.10(4) 中的满射 $\psi : \mathcal{C} \to [0, 1]$。不难验证若 $[u, v]$ 是被挖去的开区间 $(u, v)$ 的两端点（如 $1/3 = 0.0\overline{2}_3$ 与 $2/3 = 0.2\overline{0}_3$），则 $\psi(u) = \psi(v)$（$0.0\overline{1}_2 = 0.1_2 = 1/2$）。因此在每个被挖去开区间 $(u, v)$ 上令 $\varphi(x) \equiv \psi(u)$ 为常数，在 $\mathcal{C}$ 上令 $\varphi(x) = \psi(x)$，便得到定义在 $[0, 1]$ 上的 **Cantor 魔鬼函数** $\varphi$：
  
- $\varphi$ 单调不减、满射到 $[0, 1]$，满足自相似函数方程 $\varphi(x/3) = \frac{1}{2}\varphi(x)$ 与 $\varphi(1-x) = 1 - \varphi(x)$；
- 因为单调且值域无跳跃（满射到 $[0,1]$），$\varphi$ 在 $[0,1]$ 上**一致连续**（事实上满足指数 $\alpha = \log_3 2$ 的 Hölder 连续性）；
- 然而在总长度为 $1$ 的稠密开集 $[0, 1] \setminus \mathcal{C}$ 上，$\varphi$ 局部恒为常数，故 $\varphi'(x) = 0$ 几乎处处成立。尽管如此，$\varphi(1) - \varphi(0) = 1 \neq 0 = \int_0^1 \varphi'(x)\,\mathrm{d} x$——它预告了第 5 章中的**奇异连续测度**与微积分基本定理的绝对连续边界。

#### 例 1.12（Dirichlet、Thomae 与 Weierstrass 函数）

  
1. **Dirichlet 函数** $D(x) = \mathbf{1}_\mathbb{Q}(x)$：因 $\mathbb{Q}$ 与 $\mathbb{R} \setminus \mathbb{Q}$ 均稠密，$D$ 处处不连续且在任何区间上 Riemann 不可积。
2. **Thomae（爆米花）函数**：$T(p/q) = 1/q$（$p/q$ 为最简分数，$q>0$），$T(x) = 0$（$x \in \mathbb{R} \setminus \mathbb{Q}$）。对任意 $\varepsilon > 0$，分母 $q \le 1/\varepsilon$ 的有理点在任意有界区间内仅有限个，由此可证 $T$ **在所有无理点连续、在所有有理点间断**。反过来，第 2 章将用 Baire 纲定理证明：*不存在*在所有有理点连续、在所有无理点间断的函数。
3. **Weierstrass 处处连续处处不可微函数**：
    
$$
W_{a,b}(x) = \sum_{n=0}^{\infty} a^n \cos(b^n \pi x), \qquad 0 < a < 1,\; b \in 2\mathbb{N}+1,\; ab > 1 + \frac{3\pi}{2}.
$$

    级数一致收敛故 $W_{a,b}$ 处处连续，但高频项振幅 $a^n$ 衰减得不如导数放大因子 $b^n$ 增长得快（$ab > 1$），导致任意点处的差商都振荡发散。

## 1.4 数值镜像：浮点实数陷阱与 Cantor 魔鬼函数递归构造

实数 $\mathbb{R}$ 是不可数完备连续统，而计算机硬件中的 IEEE-754 双精度浮点数 `float64` 仅是有限集合（$64$ 位至多表示 $2^{64}$ 个状态）。通过数值实验观察两者的差异，有助于理解理论分析与数值计算的关系。

——

#### 数值与代码镜像：Python / NumPy：IEEE-754 浮点病态与 Cantor 魔鬼函数

下方脚本演示两项核心实验：(1) 验证 `float64` 破坏实数加法结合律，并对比大参数下灾难性抵消 $\sqrt{x^2+1}-x$ 与等价有理化公式的相对误差；(2) 利用精确三进制展开与自相似递归实现 Cantor 魔鬼函数 $\varphi(x)$，并数值检验其平台常值性与自相似方程。

```python
import numpy as np

def demo_float_traps() -> None:
    eps = np.finfo(np.float64).eps
    # 1. 加法结合律失效: 1e16 的相邻浮点间距为 2.0, 吞噬 +1.0
    a, b, c = 1e16, -1e16, 1.0
    lhs = (a + b) + c
    rhs = a + (b + c)
    print(f"machine eps = {eps:.3e}")
    print(f"(1e16 - 1e16) + 1 = {lhs}, 1e16 + (-1e16 + 1) = {rhs}")

    # 2. 灾难性抵消 vs 有理化稳定公式
    x = 1e8
    naive = np.sqrt(x * x + 1.0) - x
    stable = 1.0 / (np.sqrt(x * x + 1.0) + x)
    rel_err = abs(naive - stable) / stable
    print(f"naive={naive:.16e}, stable={stable:.16e}, rel_err={rel_err:.2e}")

def cantor_devil(x: float, depth: int = 60) -> float:
    """用自相似三进制展开精确计算 Cantor 魔鬼函数 phi(x)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    y, weight = 0.0, 0.5
    cur = float(x)
    for _ in range(depth):
        cur *= 3.0
        digit = int(cur)
        if digit == 1:
            # 落入中间三分之一平台: 立即截断并加半步权重
            return y + weight
        if digit == 2:
            y += weight
        cur -= digit
        weight *= 0.5
    return y

if __name__ == "__main__":
    demo_float_traps()
    # 验证中段平台常值性 phi([1/3, 2/3]) == 0.5 及自相似律
    pts = [1/9, 2/9, 1/3, 0.5, 2/3, 7/9, 8/9]
    vals = [cantor_devil(p) for p in pts]
    for p, v in zip(pts, vals):
        print(f"phi({p:.6f}) = {v:.6f}")
    # 检验自相似方程 phi(t/3) = 0.5 * phi(t)
    xs = np.linspace(0.0, 1.0, 1001)
    max_sym_err = max(abs(cantor_devil(t/3) - 0.5*cantor_devil(t)) for t in xs)
    print(f"self-similarity max error = {max_sym_err:.2e}")
```

  **现象解读**：在 `float64` 下，$10^{16}$ 附近最小步长 $\operatorname{ulp}(10^{16}) = 2.0$，故 $(10^{16}-10^{16})+1 = 1.0$ 而 $10^{16}+(-10^{16}+1) = 0.0$，加法结合律失效；当 $x=10^8$ 时，直接计算 $\sqrt{x^2+1}-x$ 丢失全部有效精度，而等价恒等式 $(\sqrt{x^2+1}+x)^{-1}$ 保持全 $16$ 位精度。另一方面，`cantor_devil` 在递归深度 $60$ 时精确复现了 $\varphi([1/3, 2/3]) \equiv 1/2$ 与自相似律。

——

> [!NOTE] 多维视角贯通：公理、连续统与反例意识
> - **逻辑与公理视角**：ZFC 将集合构造限制在公理框架内，而选择公理、Zorn 引理与良序定理构成了软分析中非构造性存在证明的基础。
> - **结构与完备性视角**：Dedekind 分割与 Cauchy 完备化殊途同归地给出唯一完备有序域 $\mathbb{R}$；七大完备性等价环揭示了实分析中局部–整体过渡的共同基础，而 $\mathbb{R}((t))$ 反例准确刻画了 Archimedean 性质的必要性。
> - **几何病理与计算视角**：Cantor 集兼具“零长度”与“连续统势”，魔鬼函数则集中体现了连续性、单调性与“导数几乎处处为零”之间的差异；浮点算术反例提醒我们，数值模拟只是连续统的有限投影。

## 本章习题

1. **1.1** **[基础]**
    利用超限归纳法或 Zorn 引理证明：任何交换幺环 $R \neq \{0\}$ 至少包含一个极大理想（提示：考察由全部真理想构成的偏序集 $(\mathcal{I}, \subseteq)$，注意验证非空性与链的并集不含单位元 $1$）。
2. **1.2** **[基础]**
    在 Archimedean 有序域 $F$ 中，不绕道其他等价命题，直接由**确界原理**（LUB）推出 **Heine–Borel 有限覆盖定理**（HB）（提示：令 $E = \{x \in [a, b] \mid [a, x] \text{ 可被 } \mathcal{U} \text{ 的有限子族覆盖}\}$，考察 $c = \sup E$）。
3. **1.3** **[进阶]**
    设 $f : \mathbb{R} \to \mathbb{R}$ 满足 Cauchy 函数方程 $f(x + y) = f(x) + f(y)$。证明：只要 $f$ 在某一点连续，或在某一非空开区间 $(a, b)$ 上有上界，则必存在常数 $c \in \mathbb{R}$ 使 $f(x) = cx$ 对一切 $x \in \mathbb{R}$ 成立（对比 Hamel 基构造的非连续解，可见微弱的正则性条件即可排除病态解）。
4. **1.4** **[进阶]**
    设 $\mathcal{C} \subset [0, 1]$ 为 Cantor 三分集，定义其 Minkowski 和 $\mathcal{C} + \mathcal{C} \coloneqq \{x + y \mid x, y \in \mathcal{C}\}$。证明 Steinhaus 几何恒等式：
    
$$
\mathcal{C} + \mathcal{C} = [0, 2]
$$

    （提示：将 $t/2$ 写成 $\sum_{j=1}^\infty c_j 3^{-j}$ 其中 $c_j \in \{0, 1, 2\}$，再将每个 $2c_j$ 拆分为 $a_j + b_j$，其中 $a_j, b_j \in \{0, 2\}$）。
5. **1.5** **[挑战]**
    (a) 证明 Cantor 魔鬼函数 $\varphi : [0, 1] \to [0, 1]$ 满足精确 Hölder 连续性：对一切 $x, y \in [0, 1]$，
    
$$
|\varphi(x) - \varphi(y)| \le 2\,|x - y|^{\alpha}, \qquad \alpha = \frac{\ln 2}{\ln 3}.
$$

    (b) 证明不存在任何 $\beta > \ln 2 / \ln 3$ 使 $\varphi$ 是 $\beta$-Hölder 连续的，且 $\varphi$ 在 $\mathcal{C}$ 的任意点处（含所有端点）均不可微（即不存在有限导数）。
6. **1.6** **[编程]**
    编写 Python 脚本完成两项实验：(a) 构造 $k$ 阶“胖 Cantor 集”（Smith–Volterra–Cantor 集，第 $k$ 步从剩余 $2^{k-1}$ 段中每段挖去长度为 $4^{-k}$ 的中心开区间），数值验证其剩余总长度收敛至 $1/2$ 而非 $0$；(b) 在 $[0, 1]$ 上构造三进网格 $x_j = j \cdot 3^{-8}$，对 $m = 2, 4, 6, 8$ 沿步长 $h_m = 3^{-m}$ 分别计算临界指数 $\alpha = \ln 2 / \ln 3$ 与超临界指数 $\beta = 0.8$ 下的最大 Hölder 差商，再在网格 $x_j = j \cdot 3^{-6}$ 上遍历全部不同点对 $x \neq y$，验证 $\max_{x \neq y} |\varphi(x) - \varphi(y)| / |x - y|^\alpha$ 满足习题 1.5 中的 Hölder 常数界。
