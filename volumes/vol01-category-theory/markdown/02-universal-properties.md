# 第 2 章 泛性质：用泛构造刻画数学对象

> [!TIP] 从“内部如何构造”转向“外部如何交互”
> 两个自然数的*最小公倍数*与两个向量空间的*直和*有何共同之处？离散拓扑空间、自由群、多项式环 $\mathbb{Z}[x]$ 与向量空间的张量积背后，隐藏着怎样的同一张蓝图？答案正是全书的核心思想——**泛性质**（universal property）。
>
>   为什么称它为“泛（universal）”？因为它不靠罗列对象的内部元素或具体构造配方来定义对象，而是以“**对所在范畴中的一切对象 $X$ 而言，存在唯一的态射满足……**”来刻画该对象与整个范畴的交互关系。设想在范畴里先画出一个由对象和箭头组成的*模式（pattern）*，满足该模式的候选者往往众多；于是我们借助态射的*分解（factorization）*对所有候选者进行排序比较，而满足泛性质的对象就是那个在唯一同构意义下的“**最优解**”——既不因信息残缺而“太小”，也不因携带冗余自由度而“太大”。一旦某个对象满足了泛性质，后续推演便可以**不再依赖其具体构造方式**，因为泛性质本身已在唯一同构意义下锁定了它的全部结构性质。

## 2.1 始对象、终对象与“唯一同构下的唯一性”

最简单的模式莫过于“单个对象”。如何在范畴中选出最靠“起点”和最靠“终点”的对象？借用偏序集中的最小元与最大元直觉，并要求连接箭头的**存在性与唯一性**（存在性保证“召回率”，唯一性保证“精确率”），我们便得到最基础的一对对偶泛性质。

> [!NOTE] 定义 2.1（始对象、终对象与零对象）
> 设 $\mathcal{C}$ 为任意范畴。
>
> 1. 称对象 $0 \in \mathcal{C}$ 为**始对象**（initial object），若对 $\mathcal{C}$ 中*任意*对象 $X$，存在**唯一**的态射 $!_X : 0 \to X$（即 $|\mathcal{C}(0, X)| = 1$）。
> 2. 对偶地，称对象 $1 \in \mathcal{C}$ 为**终对象**（terminal / final object），若对 $\mathcal{C}$ 中*任意*对象 $X$，存在**唯一**的态射 $!^X : X \to 1$（即 $|\mathcal{C}(X, 1)| = 1$）。
> 3. 若一个对象同时是始对象又是终对象，称它为**零对象**（zero object）。

一个范畴中可能存在不止一个终对象（例如 $\mathbf{Set}$ 中任何单点集 $\{a\}$、$\{b\}$ 都是终对象），但它们之间绝非任意同构，而是由**唯一的同构**彼此关联。

> [!IMPORTANT] 定理 2.2（始对象与终对象的唯一性）
> 在任意范畴 $\mathcal{C}$ 中，任意两个始对象之间都存在**唯一**的同构；对偶地，任意两个终对象之间也都存在**唯一**的同构。换言之，由全体终对象（或全体始对象）张成的满子范畴要么为空，要么是一个**可缩群胚**（contractible groupoid）（即任意两对象间恰有一条态射的群胚）。

**证明.** 由对偶原理，只需证明始对象的情形。设 $I_1, I_2 \in \mathcal{C}$ 均为始对象。
  
- 因为 $I_1$ 是始对象，存在唯一的态射 $f : I_1 \to I_2$；
- 因为 $I_2$ 是始对象，存在唯一的态射 $g : I_2 \to I_1$。

  考察复合态射 $g \circ f : I_1 \to I_1$。它与恒等态射 $\mathrm{id}_{I_1} : I_1 \to I_1$ 都是从 $I_1$ 到 $I_1$ 的态射；但 $I_1$ 是始对象，从 $I_1$ 到 $I_1$ **至多只有一条态射**，故必有
  
$$
g \circ f = \mathrm{id}_{I_1}.
$$

  同理，考察 $f \circ g : I_2 \to I_2$ 与 $\mathrm{id}_{I_2} : I_2 \to I_2$，因 $I_2$ 是始对象，必有 $f \circ g = \mathrm{id}_{I_2}$。因此 $f$ 与 $g$ 互为逆同构。又因从 $I_1$ 到 $I_2$ 原本就只有唯一一条态射 $f$，所以 $I_1$ 与 $I_2$ 之间的同构不仅存在，而且**唯一**。 $\blacksquare$

正因定理 2.2 所确立的“**在唯一同构意义下的唯一性**（uniqueness up to unique isomorphism）”，范畴论中可以使用定冠词，称呼“*这个*始对象”或“*这个*终对象”。另一个直接推论是：**任何以始对象为共同起点、或以终对象为共同终点的两条并行复合路径，必然自动相等。**

#### 例 2.3（各大范畴中的始对象与终对象）

  
1. **整数环 $\mathbb{Z}$ 是 $\mathbf{Ring}$ 的始对象**：任给幺环 $R$，定义 $\phi : \mathbb{Z} \to R$ 为 $\phi(n) = 1_R + \cdots + 1_R$（$n$ 个，$n > 0$）、$\phi(0) = 0_R$、$\phi(-n) = -\phi(n)$。容易检验 $\phi$ 是环同态。反之，任何环同态 $\psi : \mathbb{Z} \to R$ 必须保持乘法单位元 $\psi(1) = 1_R$，又因保持加法与负元，必迫使 $\psi(n) = \phi(n)$ 对一切 $n \in \mathbb{Z}$ 成立，故唯一。由此立刻得到一项直接结论：*任何从 $\mathbb{Z}$ 出发的幺环同态多边形图无须计算便自动交换*。同时，$\mathbf{Ring}$ 的终对象是零环 $\{0\}$（其中 $0=1$），可见 $\mathbf{Ring}$ 没有零对象；但在不要求保单位元的非幺环范畴 $\mathbf{Rng}$ 中，$\{0\}$ 才是零对象。
2. **不存在的情形**：域范畴 $\mathbf{Field}$ 既无始对象也无终对象，因为不同特征的域之间不存在域同态。不含自环的简单无向图范畴 $\mathbf{SGrph}$ 以空图为始对象，但**没有终对象**：潜在的终对象只能有一个顶点，而无自环的单顶点图没有边，故任何含边的图都不可能映入它；相反，在允许自环与重边的有向多重图范畴 $\mathbf{Grph}$ 中，单顶点带一条自环的图恰为终对象。
3. **整除偏序 $(\mathbb{N}, \mid)$**：$1$ 整除一切自然数，故 $1$ 是始对象；一切自然数都整除 $0$（$0 = n \cdot 0$），故 $0$ 为终对象。

  
  
  
**表 2.1：核心范畴中的始对象 $0$、终对象 $1$ 与零对象汇总**

  

| **范畴** | **始对象 $0$** | **终对象 $1$** | **是否存在零对象？** |
| --- | --- | --- | --- |
| $\mathbf{Set}$ / $\mathbf{Top}$ | 空集 $\emptyset$ / 空空间 | 单点集 $\{*\}$ / 单点空间 | 否 |
| $\mathbf{Set}_*$ / $\mathbf{Top}_*$ | 单点带基点集/空间 | 单点带基点集/空间 | 是 |
| $\mathbf{Grp}$ / $\mathbf{Ab}$ / $\mathbf{Vect}_k$ | 平凡群 $\{e\}$ / 零空间 $\{0\}$ | 平凡群 $\{e\}$ / 零空间 $\{0\}$ | 是 |
| $\mathbf{Ring}$（幺环） | 整数环 $\mathbb{Z}$ | 零环 $\{0\}$ | 否 |
| $\mathbf{Field}$ | 不存在 | 不存在 | 否 |
| 单个偏序集 $(P,\le)$ | 最小元 $\bot$（若存在） | 最大元 $\top$（若存在） | 仅当 $\|P\|=1$ |
| $\mathbf{Hask}$ / $\mathbf{Type}$ | `Void` / `never` | `()` / `Unit` | 否 |

> [!WARNING] 避免对“始/终”的字面误解
> - **终对象并非“没有出箭头”**：在 $\mathbf{Set}$ 中，单点集 $1$ 固然只接受来自 $X$ 的唯一入箭头，但它却有丰富的出箭头 $1 \to X$——每一个出箭头恰好挑出 $X$ 中的一个元素。同样，**始对象也并非“没有入箭头”**：在 $\mathbf{Vect}_k$ 中，零空间既是始对象又接受来自一切向量空间的零映射。
> - **唯一性条件不可或缺**：在 $\mathbf{Set}$ 中，任何非空集合（例如两元集 $\mathrm{Bool} = \{\mathrm{True}, \mathrm{False}\}$）都接受来自每个集合 $A$ 的常值函数（如常 $\mathrm{True}$ 与常 $\mathrm{False}$），但因不唯一，$\mathrm{Bool}$ 不是终对象。

## 2.2 积与余积：通过泛性质“排名选优”

笛卡尔积 $X \times Y$ 在集合论中被定义为有序对 $\{(x,y) \mid x \in X, y \in Y\}$。可是，如果身处一个没有“元素”概念的一般范畴，我们怎么刻画 $X \times Y$？

在 $\mathbf{Set}$ 中，一个元素就是一条来自终对象 $1$ 的映射；“$X \times Y$ 的元素恰由 $X$ 的一个元素与 $Y$ 的一个元素配对而成”用箭头写出来，就是“映射 $1 \to X \times Y$ 一一对应于映射对 $(1 \to X,\, 1 \to Y)$”。将 $1$ 推广为任意测试对象 $A$，便得到不提任何元素的纯范畴定义。

从“排名选优”的角度看，要找类型 `Int` 与 `Bool` 的积，所有带两条投影 $p : C \to \mathrm{Int},\, q : C \to \mathrm{Bool}$ 的对象 $C$ 都是候选者：

- 候选者 $C_1 = \mathrm{Int}$（配 $p(x)=x,\; q(x)=\mathrm{True}$）**太小了**：它丢掉了 `Bool` 维度的 $\mathrm{False}$，无法还原出 $(\mathrm{Int}, \mathrm{Bool})$ 的第二投影；
- 候选者 $C_2 = (\mathrm{Int}, \mathrm{Int}, \mathrm{Bool})$（配 $p(x,\_, \_)=x,\; q(\_,\_,b)=b$）**太大了**：尽管它保留了所有信息，但将 $(\mathrm{Int}, \mathrm{Bool})$ 映入 $C_2$ 时中间那个多余的 `Int` 可任填 $x$ 或 $42$，分解**不唯一**。
- 唯有 $P = (\mathrm{Int}, \mathrm{Bool})$ 配标准投影 $(\mathrm{fst}, \mathrm{snd})$，对任何候选者 $(C, p, q)$ 都存在**唯一**的分解态射 $m(c) = (p(c), q(c))$ 使得 $\mathrm{fst} \circ m = p$ 且 $\mathrm{snd} \circ m = q$。

> [!NOTE] 定义 2.4（范畴积 / Product）
> 设 $X, Y$ 为范畴 $\mathcal{C}$ 中的对象。$X$ 与 $Y$ 的一个**（二元）积**（binary product）是一个三元组 $(P, p_1, p_2)$，其中 $P \in \mathcal{C}$，$p_1 : P \to X$ 与 $p_2 : P \to Y$ 称为**投影**（projections），满足如下泛性质：对任意对象 $A \in \mathcal{C}$ 及任意态射对 $f_1 : A \to X,\; f_2 : A \to Y$，存在**唯一**的态射 $\bar{f} = \langle f_1, f_2 \rangle : A \to P$ 使得下方积泛性质图交换（即 $p_1 \circ \langle f_1, f_2 \rangle = f_1$ 且 $p_2 \circ \langle f_1, f_2 \rangle = f_2$）。此时常记 $P$ 为 $X \times Y$。
>
>   更一般地，对任意指标集 $I$ 与对象族 $(X_i)_{i \in I}$，其**积**是一对 $(\prod_{i\in I} X_i,\; (p_i : \prod_{j} X_j \to X_i)_{i\in I})$，满足对任意对象 $A$ 与态射族 $(f_i : A \to X_i)_{i\in I}$，存在唯一态射 $\langle f_i \rangle_{i\in I} : A \to \prod_{i\in I} X_i$ 使 $p_i \circ \langle f_j \rangle = f_i$ 对一切 $i \in I$ 成立。特别地，**空族（$I = \emptyset$）的积恰好就是终对象 $1$**（正如算术中零个数的乘积为 $1$）。

将上述定义中的所有箭头反转，立即由对偶原理获得**余积**（coproduct / sum）。

> [!NOTE] 定义 2.5（范畴余积 / Coproduct）
> 设 $X, Y \in \mathcal{C}$。$X$ 与 $Y$ 的一个**（二元）余积**（coproduct）（亦称**和 / sum**）是一个三元组 $(Q, \iota_1, \iota_2)$，其中 $\iota_1 : X \to Q$ 与 $\iota_2 : Y \to Q$ 称为**余投影 / 注入**（injections / coprojections），满足：对任意对象 $B \in \mathcal{C}$ 及任意态射对 $g_1 : X \to B,\; g_2 : Y \to B$，存在**唯一**的态射 $\bar{g} = [g_1, g_2] : Q \to B$ 使得下方余积泛性质图交换（即 $[g_1, g_2] \circ \iota_1 = g_1$ 且 $[g_1, g_2] \circ \iota_2 = g_2$）。常记 $Q$ 为 $X \sqcup Y$ 或 $X + Y$。特别地，**空族的余积恰好就是始对象 $0$**。

```mermaid
flowchart LR
    n0_1["A"]
    n1_0["X"]
    n1_1["X × Y"]
    n1_2["Y"]
    n0_1 -->|"f_1"| n1_0
    n0_1 -.->|"∃! \langle f_1, f_2 \rangle"| n1_1
    n0_1 -->|"f_2"| n1_2
    n1_1 -->|"p_1"| n1_0
    n1_1 -->|"p_2"| n1_2
```

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["X \sqcup Y"]
    n0_2["Y"]
    n1_1["B"]
    n0_0 -->|"ι_1"| n0_1
    n0_0 -->|"g_1"| n1_1
    n0_1 -.->|"∃! \barg"| n1_1
    n0_2 -->|"ι_2"| n0_1
    n0_2 -->|"g_2"| n1_1
```

> [!IMPORTANT] 定理 2.6（积与余积在唯一同构下唯一）
> 设 $(P, p_1, p_2)$ 与 $(P', p'_1, p'_2)$ 均为范畴 $\mathcal{C}$ 中对象 $X, Y$ 的积。则存在**唯一**的同构 $u : P \xrightarrow{\sim} P'$ 使得 $p'_1 \circ u = p_1$ 且 $p'_2 \circ u = p_2$。对偶地，任意两个余积之间存在唯一与注入相容的同构。

**证明.** 把 $(P, p_1, p_2)$ 视作测试锥，利用 $(P', p'_1, p'_2)$ 的泛性质，得到**唯一**态射 $u : P \to P'$ 满足 $p'_1 \circ u = p_1$ 且 $p'_2 \circ u = p_2$。对称地，利用 $(P, p_1, p_2)$ 的泛性质，得到**唯一**态射 $v : P' \to P$ 满足 $p_1 \circ v = p'_1$ 且 $p_2 \circ v = p'_2$。考察复合 $v \circ u : P \to P$：
  
$$
\begin{aligned}
p_1 \circ (v \circ u) &= (p_1 \circ v) \circ u = p'_1 \circ u = p_1 = p_1 \circ \mathrm{id}_P, \\
    p_2 \circ (v \circ u) &= (p_2 \circ v) \circ u = p'_2 \circ u = p_2 = p_2 \circ \mathrm{id}_P.
\end{aligned}
$$

  将 $(P, p_1, p_2)$ 自身代入其泛性质的唯一性部分，立得 $v \circ u = \mathrm{id}_P$。完全对称地可得 $u \circ v = \mathrm{id}_{P'}$。故 $u$ 是满足 $p'_i \circ u = p_i$ 的唯一同构。余积情形由对偶原理直接成立。 $\blacksquare$

投影态射 $p_1, p_2$ 是积结构本身不可分割的一部分——如果只说 $P \cong P'$ 而不要求与投影相容，例如当 $X = Y$ 时交换分量 $(x,y) \mapsto (y,x)$ 也是 $X \times X$ 的自同构，从而不再唯一。

#### 例 2.7（若干核心范畴中的积与余积）

  
1. **在 $\mathbf{Set}$ 中**：积是笛卡尔积 $X \times Y$，$\langle f_1, f_2 \rangle(a) = (f_1(a), f_2(a))$；余积是不交并 $X \sqcup Y = (\{1\}\times X) \cup (\{2\}\times Y)$（即使 $X, Y$ 相交也会贴上来源标签区分），$[g_1, g_2]$ 即按来源分支求值。尽管积与余积互为对偶，但在 $\mathbf{Set}$ 中 $X \times Y$（基数相乘）与 $X \sqcup Y$（基数相加）迥然不同，根源在于函数本身的不对称性（全定义但未必满射，可多对一坍缩但不可一对多分裂）。
2. **在 $\mathbf{Top}$ 中**：积是赋予**积拓扑**的 $X \times Y$——积拓扑正是使 $p_1, p_2$ 连续的*最粗（最小）拓扑*，专门设计为让任何映射 $t \mapsto (x(t), y(t))$ 连续当且仅当每个分量连续；余积是赋予不交并拓扑的 $X \sqcup Y$。
3. **在 $\mathbf{Vect}_k$ 与 $\mathbf{Ab}$ 中（积与余积重合）**：对任意有限个向量空间 $X_1, X_2$，其直和 $X_1 \oplus X_2$ 配备投影 $p_1(x_1,x_2)=x_1,\; p_2(x_1,x_2)=x_2$ 是范畴积；配备嵌入 $\iota_1(x_1)=(x_1,0),\; \iota_2(x_2)=(0,x_2)$ 又是范畴余积（线性映射 $[g_1,g_2](x_1,x_2) = g_1(x_1) + g_2(x_2)$ 由加法唯一确定）。这种有限积与有限余积自然重合的现象称为**双积**（biproduct），将在第 10 章阿贝尔范畴中发挥核心作用。（注意：无穷族时直积 $\prod X_i$ 与直和 $\bigoplus X_i$ 不再相同。）
4. **在 $\mathbf{Grp}$ 中**：积是群的直积 $G \times H$；但群的余积并非直积，而是由 $G$ 与 $H$ 的交替简约字构成的**自由积**（free product） $G * H$。
5. **在偏序集 $(P, \le)$ 中**：因为所有图自动交换，积 $(z \le x,\, z \le y$ 且对一切下界 $a$ 有 $a \le z)$ 恰为**最大下界 / 交**（meet） $x \wedge y$；余积恰为**最小上界 / 并**（join） $x \vee y$。具体到三个熟知偏序：
    
- $(\mathbb{R}, \le)$ 中：积是 $\min\{x, y\}$，余积是 $\max\{x, y\}$（无穷族则对应 $\inf$ 与 $\sup$）；
- 幂集 $(\mathcal{P}(S), \subseteq)$ 中：积是交集 $X \cap Y$，余积是并集 $X \cup Y$；
- 整除偏序 $(\mathbb{N}, \mid)$ 中：积是最大公约数 $\gcd(x, y)$，余积是最小公倍数 $\mathrm{lcm}(x, y)$。

    由此可见，**最小公倍数 $\mathrm{lcm}(x, y)$ 与向量空间直和 $U \oplus V$ 在范畴论视角下具有相同的泛性质，同属余积。**

  
  
  
**表 2.2：不同范畴中的二元积 $X \times Y$ 与二元余积 $X \sqcup Y$**

  

| **范畴** | **二元积 $X \times Y$** | **二元余积 $X \sqcup Y$** |
| --- | --- | --- |
| $\mathbf{Set}$ | 笛卡尔积 $X \times Y$ | 不交并 $X \sqcup Y$ |
| $\mathbf{Top}$ | 积拓扑空间 $X \times Y$ | 不交并拓扑空间 $X \sqcup Y$ |
| $\mathbf{Vect}_k$ / $\mathbf{Ab}$ | 直和 $X \oplus Y$ | 直和 $X \oplus Y$（双积重合） |
| $\mathbf{Grp}$ | 群直积 $G \times H$ | 群自由积 $G * H$ |
| $\mathbf{CRing}$ | 环直积 $R \times S$ | 环张量积 $R \otimes_{\mathbb{Z}} S$ |
| 偏序集 $(P, \le)$ | 最大下界 $x \wedge y$（$\min / \cap / \gcd$） | 最小上界 $x \vee y$（$\max / \cup / \mathrm{lcm}$） |
| $\mathbf{Hask}$ / $\mathbf{Type}$ | 元组类型 `(a, b)` / `[A, B]` | 标签联合 `Either a b` |

## 2.3 广义泛性质：自由对象、自然数对象与张量积

泛性质远不止始对象、终对象、积与余积。综观现代数学，一类重要的泛性质是**“映出（mapping out）”型泛性质**（对应自由构造与商构造），另一类是**“映入（mapping in）”型泛性质**（对应子对象与积构造）。

#### 例 2.8（自由对象与离散空间：跨范畴的“映出”泛性质）

  
1. **以集合 $S$ 为基的自由向量空间 $V$**：设 $i : S \to V$ 将 $s \in S$ 映到基向量 $v_s$。线性代数中“线性映射由它在基上的取值唯一确定”，用交换图表示即下方第一图：对任意向量空间 $W$ 和任意*集合函数* $f : S \to W$，存在**唯一**的*线性映射* $\bar{f} : V \to W$ 使得 $\bar{f} \circ i = f$。
2. **离散拓扑空间 $D(S)$**：赋予集合 $S$ 离散拓扑（所有子集皆开），配恒等函数 $i : S \to D(S)$。则对任意拓扑空间 $X$ 和任意集合函数 $f : S \to X$，存在唯一的*连续映射* $\bar{f} : D(S) \to X$ 使 $\bar{f} \circ i = f$。尽管看似平淡，但对任意满足 $|S| \ge 2$ 的集合，若把离散拓扑换成平庸拓扑 $\{\emptyset, S\}$，以 $X = D(S)$ 和 $f = \mathrm{id}_S$ 为试探即见该性质失效；而在所有情形下，此泛性质都在同胚意义下唯一确定了离散拓扑。
3. **自由群与多项式环**：整数加群 $\mathbb{Z}$（配生成元 $1$）满足 $\mathbf{Grp}(\mathbb{Z}, G) \cong U(G)$，是单生成元自由群；更一般地，自由群 $F_n$（配生成元 $x_1,\dots,x_n$）满足群同态 $\phi : F_n \to G$ 与 $G$ 中任意 $n$-元组 $(g_1,\dots,g_n)$ 一一对应。而在 $\mathbf{Ring}$ 中，整系数一元多项式环 $\mathbb{Z}[x]$（配元素 $x \in \mathbb{Z}[x]$）是单生成元自由幺环：对任意幺环 $R$ 与任意元素 $r \in R$，存在唯一环同态 $\phi : \mathbb{Z}[x] \to R$ 满足 $\phi(x) = r$（即“把多项式在 $r$ 处求值”）。

```mermaid
flowchart LR
    n0_0["S"]
    n0_1["V"]
    n1_1["∀ W"]
    n0_0 -->|"i"| n0_1
    n0_0 -->|"∀  函数  f"| n1_1
    n0_1 -.->|"∃!  线性  \barf"| n1_1
```

```mermaid
flowchart LR
    n0_0["1"]
    n0_1["N"]
    n0_2["N"]
    n1_1["X"]
    n1_2["X"]
    n0_0 -->|"0"| n0_1
    n0_0 -->|"x_0"| n1_1
    n0_1 -->|"s"| n0_2
    n0_1 -.->|"∃! r"| n1_1
    n0_2 -.->|"r"| n1_2
    n1_1 -->|"f"| n1_2
```

#### 例 2.9（自然数对象：递归原理的范畴本质）

  称三元组 $(X, x_0 : 1 \to X, f : X \to X)$ 为一个**离散动力系统**（discrete dynamical system），它描述从初始状态 $x_0$ 出发反复演化 $x_{n+1} = f(x_n)$ 的过程。数学递归原理断言：自然数集 $\mathbb{N}$ 配零元 $0 : 1 \to \mathbb{N}$ 与后继函数 $s : \mathbb{N} \to \mathbb{N}$ 构成**泛离散动力系统**（即离散动力系统范畴中的**始对象**）——对任意 $(X, x_0, f)$，存在唯一的映射 $r : \mathbb{N} \to X$ 使上方第二图交换，即 $r(0) = x_0$ 且 $r(n+1) = f(r(n))$。这一刻画可原封不动移植到任意带终对象的范畴，定义出逻辑与类型论中的**自然数对象**（natural numbers object）。

#### 例 2.10（向量空间的张量积：不依赖构造的刻画）

  设 $U, V$ 为域 $k$ 上的向量空间。映射 $f : U \times V \to W$ 称为**双线性的**（bilinear），若固定任一变元后它对另一变元都是线性的（例如点积 $\mathbb{R}^n \times \mathbb{R}^n \to \mathbb{R}$ 或叉积 $\mathbb{R}^3 \times \mathbb{R}^3 \to \mathbb{R}^3$）。$U$ 与 $V$ 的**张量积**（tensor product）是一个向量空间 $T = U \otimes_k V$ 配一条双线性映射 $b : U \times V \to T$（写作 $(u,v) \mapsto u \otimes v$），满足如下泛性质：对任意向量空间 $W$ 和任意双线性映射 $f : U \times V \to W$，存在**唯一**的*线性映射* $\bar{f} : T \to W$ 使得 $\bar{f} \circ b = f$（即将双线性问题归约为线性问题）。

```mermaid
flowchart LR
    n0_0["U × V"]
    n0_1["U ⊗_k V"]
    n1_1["∀ W"]
    n0_0 -->|"b"| n0_1
    n0_0 -->|"∀  双线性  f"| n1_1
    n0_1 -.->|"∃!  线性  \barf"| n1_1
```

```mermaid
flowchart LR
    n0_0["U × V"]
    n0_1["U ⊗_k V"]
    n1_0["V × U"]
    n1_1["V ⊗_k U"]
    n0_0 -->|"b"| n0_1
    n0_0 -->|"τ"| n1_0
    n0_1 -.->|"∃! φ"| n1_1
    n1_0 -->|"b'"| n1_1
```

无需选取任何基、甚至无需知道 $U \otimes_k V$ 如何用商空间构造，仅凭泛性质即可直接证明其唯一性与对称性：

> [!IMPORTANT] 命题 2.11（张量积的唯一性与无坐标对称性）
> 1. 若 $(T, b)$ 与 $(T', b')$ 均满足 $U, V$ 张量积的泛性质，则存在唯一线性同构 $j : T \xrightarrow{\sim} T'$ 使得 $j \circ b = b'$。
> 2. 对任意 $k$-向量空间 $U, V$，存在典范线性同构 $\phi : U \otimes_k V \xrightarrow{\sim} V \otimes_k U$ 使得 $\phi(u \otimes v) = v \otimes u$。

**证明.** (1) 在 $(T, b)$ 的泛性质中取 $W = T'$ 与 $f = b'$，得唯一线性映射 $j : T \to T'$ 满足 $j \circ b = b'$；对称地，由 $(T', b')$ 的泛性质得唯一线性映射 $j' : T' \to T$ 满足 $j' \circ b' = b$。于是线性映射 $j' \circ j : T \to T$ 满足 $(j' \circ j) \circ b = j' \circ b' = b = \mathrm{id}_T \circ b$。对 $(T, b)$ 自身应用泛性质的唯一性，即得 $j' \circ j = \mathrm{id}_T$；同理 $j \circ j' = \mathrm{id}_{T'}$，故 $j$ 是唯一同构。

  (2) 设 $b : U \times V \to U \otimes_k V$ 与 $b' : V \times U \to V \otimes_k U$ 为各自的泛双线性映射，令 $\tau : U \times V \to V \times U,\; (u, v) \mapsto (v, u)$ 为交换映射。易见复合 $b' \circ \tau : U \times V \to V \otimes_k U$ 是双线性的。由 $(U \otimes_k V, b)$ 的泛性质，存在唯一线性映射 $\phi : U \otimes_k V \to V \otimes_k U$ 使得 $\phi \circ b = b' \circ \tau$（即 $\phi(u \otimes v) = v \otimes u$）。对称地，对 $b \circ \tau^{-1}$ 应用 $(V \otimes_k U, b')$ 的泛性质，得唯一线性映射 $\psi : V \otimes_k U \to U \otimes_k V$ 使 $\psi \circ b' = b \circ \tau^{-1}$。计算得
  
$$
(\psi \circ \phi) \circ b = \psi \circ b' \circ \tau = b \circ \tau^{-1} \circ \tau = b = \mathrm{id}_{U \otimes_k V} \circ b,
$$

  由唯一性即得 $\psi \circ \phi = \mathrm{id}_{U \otimes_k V}$；同理 $\phi \circ \psi = \mathrm{id}_{V \otimes_k U}$。故 $\phi$ 是线性同构。 $\blacksquare$

> **注 2.12（所有泛性质的统一归宿）**：
  回看本章全部例子，可以观察到一个共同结构：积是“锥范畴”中的*终对象*，余积是“余锥范畴”中的*始对象*，张量积是“从 $U \times V$ 出发的双线性映射范畴”中的*始对象*，自然数对象是“离散动力系统范畴”中的*始对象*。在第 4–6 章引入函子、米田引理、极限与伴随之后，所有这些泛性质都将统一归入三大标准形态：**可表函子（米田）、极限/余极限、以及伴随函子**。

## 2.4 代码与类型镜像：代数数据类型（ADT）与类型半环

在现代函数式编程与类型论中，第 2.1–2.2 节的四大基础泛构造——始对象、终对象、积、余积——直接孕育了**代数数据类型**（Algebraic Data Types, ADT）。

——

#### 代码与类型镜像：Factorizer、记录、标签联合与类型半环（Rig）

在 Haskell 中，积的泛性质由高阶函数 `factorizer` 见证，余积的规范实现是标准库类型 `Either a b = Left a | Right b`。命名积类型即记录（record / struct，如描述化学元素的记录 `Element`，与三元组 `(String, String, Int)` 同构）；而像 `Bool`、`Maybe a`（同构于 `Either () a`）与递归列表 `List a` 则是典型的和类型或积和组合类型。

  **类型在同构意义下构成一个交换半环**（commutative semiring，常简称 rig）。其中 `Void` 扮演加法零元 $0$，`()` 扮演乘法单位元 $1$，`Either` 扮演加法 $+$，元组 `(a, b)` 扮演乘法 $\times$。它们在同构意义下满足熟悉的算术法则：
  
$$
a \times 1 \cong a, \qquad a + 0 \cong a, \qquad a \times 0 \cong 0, \qquad
    a \times (b + c) \cong (a \times b) + (a \times c).
$$

  进一步考察递归列表类型 `data List a = Nil | Cons a (List a)`。将其翻译为类型代数方程即 $L(a) \cong 1 + a \times L(a)$。尽管类型不能做减法和除法，我们却可以反复代入并运用分配律展开：
  
$$
L(a) = 1 + a \cdot L(a) = 1 + a(1 + a \cdot L(a)) = 1 + a + a^2 + a^3 + \cdots.
$$

  右边恰好是“空表 $1$，或单元素 $a$，或二元组 $a^2$，或三元组 $a^3$，……”的无穷和——**这精确刻画了有限列表的组合结构，也是“代数数据类型”得名的由来。**

```haskell
-- Factorizer、分配律同构与递归 ADT
prodFactorizer :: (c -> a) -> (c -> b) -> (c -> (a, b))
prodFactorizer p q = \x -> (p x, q x)

coprodFactorizer :: (a -> c) -> (b -> c) -> (Either a b -> c)
coprodFactorizer i _ (Left  a) = i a
coprodFactorizer _ j (Right b) = j b

-- 乘法结合律 alpha 与单位律 rho（在同构意义下成立）
alpha     :: ((a, b), c) -> (a, (b, c))
alpha ((x, y), z) = (x, (y, z))

rho       :: (a, ()) -> a
rho (x, ()) = x

-- 半环分配律 a * (b + c) ~= (a * b) + (a * c) 的显式互逆同构
prodToSum :: (a, Either b c) -> Either (a, b) (a, c)
prodToSum (x, Left  y) = Left  (x, y)
prodToSum (x, Right z) = Right (x, z)

sumToProd :: Either (a, b) (a, c) -> (a, Either b c)
sumToProd (Left  (x, y)) = (x, Left  y)
sumToProd (Right (x, z)) = (x, Right z)

-- 列表类型作为方程 L(a) = 1 + a * L(a) 的解
data List a = Nil | Cons a (List a)
```

  在 TypeScript 中，积是只读元组/对象类型，余积是可辨识联合（discriminated union），分配律与 `factorizer` 同样简洁直观：

```typescript
// TypeScript 镜像: Either (余积)、Factorizer 与分配律同构
export type Either<A, B> =
  | { readonly tag: "left";  readonly value: A }
  | { readonly tag: "right"; readonly value: B };

export const left  = <A, B = never>(value: A): Either<A, B> => ({ tag: "left", value });
export const right = <B, A = never>(value: B): Either<A, B> => ({ tag: "right", value });

export const prodFactorizer =
  <A, B, C>(p: (c: C) => A, q: (c: C) => B) =>
  (c: C): readonly [A, B] => [p(c), q(c)];

export const coprodFactorizer =
  <A, B, C>(i: (a: A) => C, j: (b: B) => C) =>
  (e: Either<A, B>): C => (e.tag === "left" ? i(e.value) : j(e.value));

// 分配律同构: [A, Either<B, C>] <-> Either<[A, B], [A, C]>
export const prodToSum = <A, B, C>([x, e]: readonly [A, Either<B, C>]): Either<readonly [A, B], readonly [A, C]> =>
  e.tag === "left" ? left([x, e.value]) : right([x, e.value]);

export const sumToProd = <A, B, C>(e: Either<readonly [A, B], readonly [A, C]>): readonly [A, Either<B, C>] =>
  e.tag === "left" ? [e.value[0], left(e.value[1])] : [e.value[0], right(e.value[1])];
```

——

  
  
  
**表 2.3：三位一体对照：算术半环、代数数据类型与命题逻辑（Curry–Howard 对应）**

  

| **范畴泛构造** | **算术半环**（Rig） | **数据类型**（Haskell / TS） | **命题逻辑** |
| --- | --- | --- | --- |
| 始对象 $0$ | $0$ | `Void` / `never` | 假命题 $\bot$ |
| 终对象 $1$ | $1$ | `()` / `Unit` | 真命题 $\top$ |
| 二元余积 $A \sqcup B$ | $a + b$ | `Either a b` / 可辨识联合 | 析取 $A \lor B$ |
| 二元积 $A \times B$ | $a \times b$ | `(a, b)` / `[A, B]` | 合取 $A \land B$ |
| $1 + 1$ | $2$ | `Bool` / `boolean` | 二值真假 |
| $1 + A$ | $1 + a$ | `Maybe a` / `Maybe<A>` | 可选值 |

> [!NOTE] 多维视角贯通：诠释“泛性质”的四种维度
> - **抽象脱耦视角**：通过单点集 $1$、整数环 $\mathbb{Z}$、自由向量空间、离散拓扑与张量积可以看到，*一旦证出泛性质，便无需再依赖具体构造*，只靠外部箭头的唯一分解即可进行推演。
> - **无坐标与高阶结构视角**：泛性质赋予我们坐标无关的证明优势（例如无须选基即证 $U \otimes_k V \cong V \otimes_k U$）；“在唯一同构下唯一”意味着满足泛性质的对象张成可缩群胚，而自然数对象更将数学归纳与递归纳入始对象框架。
> - **结构态射与观测视角**：泛性质必须连同结构态射（如投影 $p_1, p_2$ 或双线性映射 $\otimes$）一并给出；积正如同“用两只眼睛同时观测 $X$ 与 $Y$ 的合并观测仪”，缺了投影便无从谈起唯一同构。
> - **优化排名与类型代数视角**：将泛性质理解为“候选者排名 + 分解子（factorizer）”，便直接通向代数数据类型、类型半环与 Curry–Howard 逻辑对应，把抽象箭头化作日常可写的类型算术。

## 本章习题

1. **2.1** **[基础]**
    设 $S$ 为集合，赋予 $S$ 平庸拓扑（仅 $\emptyset$ 与 $S$ 为开集），记所得拓扑空间为 $I(S)$。模仿例 2.8(2) 中离散空间 $D(S)$ 的泛性质，写出并证明 $I(S)$ 所满足的对偶（“映入”型）泛性质。
2. **2.2** **[基础]**
    记 $\mathbb{Z}[x]$ 为整系数一元多项式环。
    (a) 证明：对任意幺环 $R$ 和任意元素 $r \in R$，存在唯一的环同态 $\phi : \mathbb{Z}[x] \to R$ 使得 $\phi(x) = r$。
    (b) 设 $A$ 是幺环且 $a \in A$，若偶对 $(A, a)$ 满足同样性质，证明存在唯一的环同构 $\iota : \mathbb{Z}[x] \xrightarrow{\sim} A$ 使得 $\iota(x) = a$。
3. **2.3** **[进阶]**
    固定群同态 $\theta : G \to H$，记 $\varepsilon : G \to H$ 为平凡同态（将一切元素映至 $1_H$），$\iota : \ker(\theta) \hookrightarrow G$ 为核的包含映射。显然 $\theta \circ \iota = \varepsilon \circ \iota$。请用纯态射语言写出并证明 $(\ker(\theta), \iota)$ 在 $\mathbf{Grp}$ 中所满足的泛性质（即作为 $\theta$ 与 $\varepsilon$ 的*等化子*）。
4. **2.4** **[进阶]**
    仅使用例 2.10 中张量积的泛性质（不得选取向量空间的基），构造并证明如下典范线性同构：
    (a) 对任意 $k$-向量空间 $V$，$k \otimes_k V \cong V$；
    (b) 对任意 $k$-向量空间 $U, V, W$，$U \otimes_k (V \otimes_k W) \cong (U \otimes_k V) \otimes_k W$。
5. **2.5** **[挑战]**
    (a) 设拓扑空间 $X = U \cup V$ 由两个开子集覆盖，设包含映射构成交换方块 $U \cap V \hookrightarrow U \hookrightarrow X$ 与 $U \cap V \hookrightarrow V \hookrightarrow X$。验证其粘合泛性质：对任意拓扑空间 $Y$ 及连续映射 $f : U \to Y,\; g : V \to Y$，只要 $f|_{U\cap V} = g|_{U\cap V}$，便存在唯一连续映射 $h : X \to Y$ 使 $h|_U = f$ 且 $h|_V = g$（提示：利用开覆盖的局部性检验连续性）。
    (b) 设范畴 $\mathcal{C}$ 具有二元积与终对象 $1$。仅利用积与终对象的泛性质，证明对任意 $A, B, C \in \mathcal{C}$ 均有典范同构 $(A \times B) \times C \cong A \times (B \times C)$ 与 $A \times 1 \cong A$。
6. **2.6** **[编程]**
    (a) 在 Haskell 或 TypeScript 中写出显式互逆函数，见证类型同构 `Maybe a` $\cong$ `Either () a` 以及 `Either a a` $\cong$ `(Bool, a)`（即算术恒等式 $a + a = 2 \times a$）。
    (b) 考察 `Int` 与 `Bool` 的余积候选者 $C = \mathrm{Int}$，配注入 $i(n) = n$、$j(\mathrm{True}) = 0,\; j(\mathrm{False}) = 1$：写出使之分解通过 `Either Int Bool` 的唯一映射 $m : \mathrm{Either\ Int\ Bool} \to \mathrm{Int}$，并说明为何反向不存在唯一分解（因此 $C$ 劣于 `Either Int Bool`）。若把 $i$ 改为 $i(n) = \text{if } n < 0 \text{ then } n \text{ else } n + 2$，情况又会如何？
