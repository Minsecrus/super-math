# 第 5 章 极限与余极限：泛构造的统一框架

> [!TIP] 用方程切分子空间，还是用局部片粘合对象？
> 在数学的各个分支中，将若干已有对象及其之间的映射按给定相容条件拼装出新对象的构造，往往对应于计算一个**极限**（limit）或者**余极限**（colimit）。例如：群同态的核、两个集合的笛卡尔积、最大公约数、函数的原像、形式幂级数环都是极限；而集合的不交并、商群、最小公倍数、群作用的轨道空间、把圆盘贴到两个圆周的楔和 $S^1 \vee S^1$ 上粘出环面都是余极限。
>
>
> - **约束优化视角**：在偏序集 $(X, \le)$ 中，子集 $S$ 的极限是最大下界（下确界 $\inf S$），即“所有位于 $S$ 下方的对象中最大的那一个”；余极限是最小上界（上确界 $\sup S$），即“所有位于 $S$ 上方的对象中最小的那一个”。一般范畴中的极限与余极限，正是这种约束极值思想向高维箭头网络的推广。
> - **球面 $S^2$ 的两种构造**：初等解析几何把二维球面定义为欧氏积空间 $\mathbb{R}^3$ 中的方程解集 $S^2 = \{(x,y,z)\in\mathbb{R}^3 \mid x^2+y^2+z^2=1\}$——它是从大乘积中用方程切出的子空间，即**极限**（积与等化子的组合）。而现代流形理论更偏爱另一种构造：拿两个开圆盘 $D + D$，沿赤道圆柱带 $S^1 \times (0,1)$ 粘合起来得到 $S^2$——它是把局部片做不交并再商掉重叠部分，即**余极限**（余积与余等化子的组合）。前者依赖于外部坐标系嵌入，后者则能脱离环境空间内在地构造几何对象。

## 5.1 锥、余锥与极限的三种等价刻画

第 2 章中我们见过的始/终对象、积与余积，都始于“挑出若干对象和它们之间的箭头”。然而，笼统地说“挑出两个对象”显得过于朴素；在范畴论的精确语言中，“挑选某种图形配置”本质上就是给出一个以小范畴 $\mathcal{J}$ 为形状的函子。

> [!NOTE] 定义 5.1（图、常值函子与锥/余锥）
> 设 $\mathcal{J}$ 为小范畴（称为**索引范畴**或**形状**），$\mathcal{C}$ 为任意范畴。
>
> 1. 一个函子 $D : \mathcal{J} \to \mathcal{C}$ 称为 $\mathcal{C}$ 中**形状为 $\mathcal{J}$ 的图（diagram of shape $\mathcal{J}$）**。
> 2. 对每个对象 $c \in \mathcal{C}$，**常值图**（constant diagram） $\Delta c : \mathcal{J} \to \mathcal{C}$ 将 $\mathcal{J}$ 的每个对象映至 $c$、每个态射映至 $\mathrm{id}_c$。这组成了**对角函子**（diagonal functor） $\Delta : \mathcal{C} \to [\mathcal{J}, \mathcal{C}]$（将态射 $f : c \to c'$ 映至常值自然变换 $\Delta f : \Delta c \Rightarrow \Delta c'$）。
> 3. 图 $D$ 上的一个以 $c \in \mathcal{C}$ 为**顶点**（vertex/apex）的**锥**（cone over $D$），即一个自然变换 $\lambda : \Delta c \Rightarrow D$。展开分量来看，它是一族态射（称为锥的**腿**）$(\lambda_j : c \to D(j))_{j \in \operatorname{Ob}(\mathcal{J})}$，使得对 $\mathcal{J}$ 中任意态射 $u : j \to k$，下方左图交换：

```mermaid
flowchart LR
    n0_1["c"]
    n1_0["D(j)"]
    n1_2["D(k)"]
    n0_1 -->|"λ_j"| n1_0
    n0_1 -->|"λ_k"| n1_2
    n1_0 -->|"D(u)"| n1_2
```

对偶地，图 $D$ 下的一个以 $c$ 为底顶点的**余锥**（cocone under $D$）即自然变换 $\mu : D \Rightarrow \Delta c$，由一族态射 $(\mu_j : D(j) \to c)_{j \in \operatorname{Ob}(\mathcal{J})}$ 组成，使得对任意 $u : j \to k$ 满足 $\mu_k \circ D(u) = \mu_j$，即下图交换：

```mermaid
flowchart LR
    n0_0["D(j)"]
    n0_2["D(k)"]
    n1_1["c"]
    n0_0 -->|"D(u)"| n0_2
    n0_0 -->|"μ_j"| n1_1
    n0_2 -->|"μ_k"| n1_1
```

把图 $D$ 上所有锥收集起来，就构成**锥范畴** $\operatorname{Cone}(D)$（亦同构于逗号范畴 $\Delta \downarrow D$）：其对象为锥 $(c, \lambda : \Delta c \Rightarrow D)$，从 $(c, \lambda)$ 到 $(c', \lambda')$ 的锥态射是 $\mathcal{C}$ 中态射 $h : c \to c'$ 使得 $\lambda'_j \circ h = \lambda_j$ 对一切 $j \in \mathcal{J}$ 成立（简记 $\lambda' \circ \Delta h = \lambda$）。同时，当 $\mathcal{C}$ 局部小时，记 $\operatorname{Cone}(c, D) \coloneqq [\mathcal{J}, \mathcal{C}](\Delta c, D)$ 为顶点是 $c$ 的所有锥构成的集合，这自然给出一个预层 $\operatorname{Cone}(-, D) : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$（通过前复合 $-\circ \Delta f$ 作用在态射上）。

借助第 4 章的米田引理与元素范畴，**极限**与**余极限**立刻呈现出三种完全等价的面貌：

> [!NOTE] 定义 5.2（极限与余极限）
> 设 $\mathcal{J}$ 为小范畴，$D : \mathcal{J} \to \mathcal{C}$ 为图。
>
> 1. **极限**（limit）定义如下（当 $\mathcal{C}$ 局部小时下列三种表述等价，一般范畴适用前两种）：
>
> - *显式泛锥*：一个锥 $(L, p : \Delta L \Rightarrow D)$（称为**极限锥**，$p_j : L \to D(j)$ 称为**投影**），使得对任意锥 $(c, \lambda : \Delta c \Rightarrow D)$，存在**唯一**态射 $\bar{\lambda} : c \to L$ 使 $p_j \circ \bar{\lambda} = \lambda_j$ 对一切 $j \in \mathcal{J}$ 成立；
> - *终对象表述*：锥范畴 $\operatorname{Cone}(D) \cong (\Delta \downarrow D)$（当 $\mathcal{C}$ 局部小时亦即 $\int \operatorname{Cone}(-, D)$）中的**终对象**；
> - *可表函子表述*（当 $\mathcal{C}$ 局部小时）：预层 $\operatorname{Cone}(-, D) : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 的表示，即对象 $L = \lim D \in \mathcal{C}$ 配以关于 $c$ 自然的同构
>
> $$
> \mathcal{C}(c, \lim D) \cong \operatorname{Cone}(c, D) = [\mathcal{J}, \mathcal{C}](\Delta c, D).
> $$
> 2. **余极限**（colimit）为对偶概念：余锥范畴 $D \downarrow \Delta$ 中的**始对象**；当 $\mathcal{C}$ 局部小时，等价于协变函子 $\operatorname{Cone}(D, -) = [\mathcal{J}, \mathcal{C}](D, \Delta(-))$ 的表示，即对象 $C = \operatorname{colim} D \in \mathcal{C}$ 配以余极限余锥（其腿 $q_j : D(j) \to C$ 称为**余投影/嵌入**）与自然同构
>
> $$
> \mathcal{C}(\operatorname{colim} D, c) \cong \operatorname{Cone}(D, c) = [\mathcal{J}, \mathcal{C}](D, \Delta c).
> $$
> 3. 若 $\mathcal{C}$ 中任意形状为小范畴 $\mathcal{J}$ 的图都有极限（余极限），称 $\mathcal{C}$ **完备**（complete）（**余完备**（cocomplete））；若对一切有限范畴 $\mathcal{J}$（仅有有限多态射）均存在，称 $\mathcal{C}$ 具有**有限极限（有限余极限）**。

由推论 4.9（或终/始对象唯一性），极限与余极限若存在则在**与锥腿相容的唯一同构**意义下唯一。此外还有一个日常证明中高频使用的消去法则：映入极限的两条平行态射 $h, h' : X \rightrightarrows \lim D$ 相等，当且仅当它们与所有极限投影的复合均相等（$p_j \circ h = p_j \circ h',\; \forall j \in \mathcal{J}$）。更进一步，当 $\mathcal{C}$ 拥有全部 $\mathcal{J}$-形极限时，为每个图选取一个极限锥便能诱导出一个**极限函子** $\lim_{\mathcal{J}} : [\mathcal{J}, \mathcal{C}] \to \mathcal{C}$（将图的自然变换 $\alpha : D \Rightarrow D'$ 映至由锥 $\alpha \circ p : \Delta(\lim D) \Rightarrow D'$ 唯一诱导的态射 $\lim \alpha : \lim D \to \lim D'$），并且有伴随关系 $\operatorname{colim}_{\mathcal{J}} \dashv \Delta \dashv \lim_{\mathcal{J}}$——我们将在第 6 章从伴随理论的高度再次审视这一伴随结构。

## 5.2 常见索引形状：积、等化子、拉回及其对偶

改变索引范畴 $\mathcal{J}$ 的形状，极限与余极限便化身为数学中数十种基础构造：

  
  
  

| 索引形状 $\mathcal{J}$ | 图 $D : \mathcal{J} \to \mathcal{C}$ | 极限 $\lim D$ | 余极限 $\operatorname{colim} D$ |
| --- | --- | --- | --- |
| 空范畴 $\emptyset$ | 空图 | 终对象 $1$ | 始对象 $0$ |
| 离散范畴 $I$ | 对象族 $(X_i)_{i\in I}$ | 积 $\prod_{i\in I} X_i$ | 余积（和） $\coprod_{i\in I} X_i$ |
| 平行对 $\bullet \rightrightarrows \bullet$ | 平行态射 $s, t : X \rightrightarrows Y$ | 等化子 $\operatorname{Eq}(s, t)$ | 余等化子 $\operatorname{Coeq}(s, t)$ |
| 余跨度 $\bullet \to \bullet \leftarrow \bullet$ | $X \xrightarrow{s} Z \xleftarrow{t} Y$ | 拉回（纤维积） $X \times_Z Y$ | （平凡，退化为 $Z$） |
| 跨度 $\bullet \leftarrow \bullet \to \bullet$ | $Y \xleftarrow{s} X \xrightarrow{t} Z$ | （平凡，退化为 $X$） | 推出 $Y \sqcup_X Z$ |
| 逆链 $\omega^{\mathrm{op}}$ / 顺链 $\omega$ | $\cdots \to X_1 \to X_0$ 或 $X_0 \to X_1 \to \cdots$ | 逆向极限 $\varprojlim X_n$ | 正向（序列）余极限 $\varinjlim X_n$ |
| 单对象群 $BG$ | 左 $G$-作用对象 $X$ | $G$-不变元（不动点）$X^G$ | $G$-轨道（余不变元）$X/G$ |

#### 例 5.3（终/始对象、积与余积的多领域面孔）

1. **空乘积即 $1$，空和即 $0$**：当 $I = \emptyset$ 时，空对象族的锥就是单个顶点 $A$（无投影约束），故空积正是终对象 $1$（算术中空乘积为 $1$ 的范畴根源），空余积正是始对象 $0$。
2. **集合 $\mathbf{Set}$ 与拓扑 $\mathbf{Top}$**：在 $\mathbf{Set}$ 中，$\prod_{i\in I} X_i$ 是笛卡尔积，$\coprod_{i\in I} X_i$ 是带标签的不交并。在 $\mathbf{Top}$ 中，任意族拓扑空间的积必须赋予**积拓扑**——即令所有投影 $\pi_k : \prod_i X_i \to X_k$ 连续的最粗拓扑；当 $I$ 无穷时，看似更直观的“箱拓扑（box topology）”会破坏泛性质。余积则赋予不交并拓扑。
3. **向量空间 $\mathbf{Vect}_k$ 与矩阵乘法**：在 $\mathbf{Vect}_k$（以及 $\mathbf{Ab}$、$R$-$\mathbf{Mod}$）中，有限积与有限余积自然重合为**直和（双积）** $X \oplus Y$（既是积，带有投影 $p_1, p_2$；又是余积，带有嵌入 $i_1, i_2$）。结合两者泛性质，任何从余积到积的态射 $\bigoplus_{i\in I} A_i \to \bigoplus_{j\in J} B_j$ 都唯一对应于一个态射矩阵 $(f_{i,j} : A_i \to B_j)$，且态射复合恰为矩阵乘法。注意对无穷族而言，直积 $\prod_{i\in I} V_i$ 与直和 $\bigoplus_{i\in I} V_i$ 不再相同。
4. **偏序集 $\mathbf{Pos}$**：在偏序集 $(P, \le)$ 中，积即下确界（交 $\bigwedge$），余积即上确界（并 $\bigvee$）。具体地：在 $(\mathbb{R}, \le)$ 中是 $\inf / \sup$；在 $(\mathcal{P}(S), \subseteq)$ 中是 $\cap / \cup$（终对象 $S$，始对象 $\emptyset$）；在整除偏序 $(\mathbb{N}, \mid)$ 中，二元积是最大公约数 $\gcd(x, y)$，二元余积是最小公倍数 $\operatorname{lcm}(x, y)$，始对象是 $1$（$1$ 整除一切数），而终对象为 $0$（一切数整除 $0$）。

#### 例 5.4（等化子与余等化子：方程解集与商构造）

给定平行对 $s, t : X \rightrightarrows Y$，其上的锥化简为满足 $s \circ f = t \circ f$ 的单条态射 $f : A \to X$（称为**叉**（fork）），等化子 $i : E \to X$ 是泛叉；余等化子 $q : Y \to C$ 是满足 $q \circ s = q \circ t$ 的泛态射。

- **方程与核**：在 $\mathbf{Set}$ 中，$\operatorname{Eq}(s, t) = \{x \in X \mid s(x) = t(x)\}$；在 $\mathbf{Top}$ 中再赋予子空间拓扑，例如取 $s(x,y) = x^2+y^2$ 与常函数 $t \equiv 1 : \mathbb{R}^2 \rightrightarrows \mathbb{R}$，其等化子恰好是单位圆周 $S^1$。在 $\mathbf{Grp}$ 或 $\mathbf{Vect}_k$ 中，同态 $\phi : G \to H$ 与零同态 $0 : G \to H$ 的等化子正是**核** $\operatorname{ker} \phi \hookrightarrow G$；一般平行对 $s, t : V \rightrightarrows W$ 在 $\mathbf{Vect}_k$ 中的等化子是 $\operatorname{ker}(t - s)$，余等化子是商空间 $W / \operatorname{im}(t - s)$（即**余核**）。
- **等价关系与粘合**：在 $\mathbf{Set}$ 中，平行对 $s, t : X \rightrightarrows Y$ 的余等化子是商集 $Y / \!\sim$，其中 $\sim$ 是由关系 $s(x) \sim t(x)$（$x \in X$）生成的**最小等价关系**（用曲折链 $a \to b \leftarrow c \to \cdots \leftarrow a'$ 补全自反、对称与传递性）。在 $\mathbf{Top}$ 中，由单点到区间的两个端点映射 $0, 1 : * \rightrightarrows [0,1]$ 的余等化子把 $0$ 和 $1$ 粘成一点，得到圆周 $S^1$；而道路两端点求值 $\operatorname{ev}_0, \operatorname{ev}_1 : \operatorname{Path}(X) \rightrightarrows U(X)$ 在 $\mathbf{Set}$ 中的余等化子恰好给出**道路连通分支集** $\pi_0(X)$。

#### 例 5.5（拉回、推出、逆向极限与群作用）

余跨度 $X \xrightarrow{s} Z \xleftarrow{t} Y$ 的极限称为**拉回**（pullback）或**纤维积** $X \times_Z Y$，满足下方上图的泛交换方框；对偶地，跨度 $Y \xleftarrow{s} X \xrightarrow{t} Z$ 的余极限称为**推出**（pushout） $Y \sqcup_X Z$，满足下方下图的泛交换方框：

```mermaid
flowchart LR
    n0_0["A"]
    n1_1["X ×_Z Y"]
    n1_2["Y"]
    n2_1["X"]
    n2_2["Z"]
    n0_0 -->|"f_1"| n2_1
    n0_0 -->|"f_2"| n1_2
    n0_0 -.->|"∃! \barf"| n1_1
    n1_1 -->|"p_2"| n1_2
    n1_1 -->|"p_1"| n2_1
    n1_2 -->|"t"| n2_2
    n2_1 -->|"s"| n2_2
```

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["Y"]
    n1_0["Z"]
    n1_1["Y \sqcup_X Z"]
    n2_2["B"]
    n0_0 -->|"s"| n0_1
    n0_0 -->|"t"| n1_0
    n0_1 -->|"i_1"| n1_1
    n0_1 -->|"g_1"| n2_2
    n1_0 -->|"i_2"| n1_1
    n1_0 -->|"g_2"| n2_2
    n1_1 -.->|"∃! \barg"| n2_2
```

- **拉回实例**：在 $\mathbf{Set}$ 中，$X \times_Z Y = \{(x,y) \in X\times Y \mid s(x) = t(y)\}$。当 $Z = 1$ 为终对象时，拉回退化为普通积 $X \times Y$；当 $t : Y' \hookrightarrow Z$ 为子集包含时，拉回正是**原像** $s^{-1}(Y')$（若 $s$ 亦为包含，则拉回是**交集** $X \cap Y'$）。在 $\mathbf{Top}$ 中，将覆盖映射 $\rho : \mathbb{R} \to S^1,\; t \mapsto e^{2\pi i t}$ 沿点 $1 : * \to S^1$ 拉回，即得离散纤维 $\mathbb{Z}$。在 $\mathbf{Ab}$ 中，两个非零数乘同态 $n, m : \mathbb{Z} \to \mathbb{Z}$ 的拉回恰由最小公倍数给出。更深刻的是，态射 $f : X \to Y$ 是单态射当且仅当它与自身的拉回方框（核对）顶角为 $(X, \mathrm{id}_X, \mathrm{id}_X)$（见习题 5.2）。
- **推出实例**：在 $\mathbf{Set}$ 中，$Y \sqcup_X Z = (Y \sqcup Z)/\!\sim$（其中 $s(x) \sim t(x)$）；特别地，两子集沿交集 $Y \cap Z$ 的推出就是并集 $Y \cup Z$。在 $\mathbf{Top}$ 中，将两个圆周沿基点推出得“8 字形”楔和 $S^1 \vee S^1$，再把圆盘 $D^2$ 沿边界循环 $aba^{-1}b^{-1} : S^1 \to S^1 \vee S^1$ 推出，就粘出了环面 $T^2 \cong S^1 \times S^1$。而著名的 Seifert–van Kampen 定理正是说在适当开覆盖条件下，基本群函子 $\pi_1$ 保持拓扑推出为群的融积（推出）。
- **无穷链与群作用**：截断多项式环的逆向极限 $\varprojlim k[x]/(x^{n+1})$ 正是形式幂级数环 $k[[x]]$；CW 复形是其 $n$-骨架上升链的序列余极限。最后，对于群 $G$ 作用在集合 $X$ 上（即图 $X : BG \to \mathbf{Set}$），不难直接验证：极限 $\lim X = X^G = \{x \in X \mid \forall g\in G,\; g\cdot x = x\}$ 是全体**$G$-不变元（不动点）**集合（注意区分“不变元集”与“不变子集”：平面绕原点旋转时，圆周是不变子集，唯独原点是不变元），而余极限 $\operatorname{colim} X = X/G$ 是**$G$-轨道集**（最细的 $G$-不变划分）。

## 5.3 $\mathbf{Set}$ 中的显式公式与“积加等化子”完备性定理

一般范畴中，给定形状的极限未必存在。但在集合范畴 $\mathbf{Set}$ 里，不仅所有小极限、小余极限全部存在，而且我们可以借由米田思想直接写出它们的显式公式。

> [!IMPORTANT] 定理 5.6（$\mathbf{Set}$ 既完备又余完备）
> 集合范畴 $\mathbf{Set}$ 拥有全部小极限与小余极限。对任意小范畴 $\mathcal{J}$ 与图 $D : \mathcal{J} \to \mathbf{Set}$：
>
> 1. 极限可显式构造为以单点集 $1 = \{*\}$ 为顶点的锥之集合：
>
> $$
> \begin{aligned}
> \lim D &\;\cong\; \operatorname{Cone}(1, D) \\
>       &\;=\; \Bigl\{ (x_j)_{j \in \operatorname{Ob}(\mathcal{J})} \in \prod_{j \in \operatorname{Ob}(\mathcal{J})} D(j) \;\Big|\;
>         \begin{aligned}[c]
>           &\forall (u : j \to k) \in \operatorname{Mor}(\mathcal{J}),\\
>           &D(u)(x_j) = x_k
>         \end{aligned} \Bigr\},
> \end{aligned}
> $$
>
>     极限投影 $p_k : \lim D \to D(k)$ 给出第 $k$ 个分量 $(x_j)_j \mapsto x_k$。
> 2. 余极限可显式构造为不交并的商集：
>
> $$
> \operatorname{colim} D \;\cong\; \Bigl( \coprod_{j \in \operatorname{Ob}(\mathcal{J})} D(j) \Bigr) \Big/\! \sim,
> $$
>
>     其中 $\sim$ 是由 $(j, x) \sim (k, D(u)(x))$（对所有 $u : j \to k \in \operatorname{Mor}(\mathcal{J})$ 与 $x \in D(j)$）生成的等价关系。

**证明.** 因为 $\mathcal{J}$ 是小范畴，$\operatorname{Ob}(\mathcal{J})$ 与 $\operatorname{Mor}(\mathcal{J})$ 都是集合，故 $L \coloneqq \operatorname{Cone}(1, D)$ 是一个良定义的集合（这是小性假设的关键用武之地）。由定义中相容条件 $D(u)(x_j) = x_k$，投影族 $p_k : L \to D(k)$ 立即构成 $D$ 上的锥。任取另一个以集合 $X$ 为顶点的锥 $\zeta : \Delta X \Rightarrow D$（即一族映射 $\zeta_j : X \to D(j)$ 满足 $D(u)\circ \zeta_j = \zeta_k$）。若存在映射 $h : X \to L$ 满足 $p_j \circ h = \zeta_j$，则对每个 $x \in X$，$h(x)$ 的第 $j$ 分量必须等于 $\zeta_j(x)$，这证明了 $h$ 的**唯一性**；反过来，直接定义 $h(x) \coloneqq (\zeta_j(x))_{j \in \operatorname{Ob}(\mathcal{J})}$，因 $D(u)(\zeta_j(x)) = \zeta_k(x)$，确有 $h(x) \in L$ 且 $p_j \circ h = \zeta_j$，这证明了**存在性**。

对于余极限，任意集合 $A$ 上从商集 $\bigl(\coprod_j D(j)\bigr)/\!\sim$ 出发的映射，由商集泛性质一一对应于一族映射 $(f_j : D(j) \to A)_j$ 满足 $f_k(D(u)(x)) = f_j(x)$，即恰好是 $D$ 下的余锥 $\operatorname{Cone}(D, A)$。 $\blacksquare$

细看定理 5.6 中的极限公式：我们先把所有 $D(j)$ 乘在一起形成大积 $\prod_{j} D(j)$，再用等式 $D(u)(x_j) = x_k$（对每条态射 $u$）筛出子集——换言之，**任何极限都是积上的一个等化子**。进一步地，这一构造完全不依赖集合的元素，在任意范畴中都普遍成立。

> [!IMPORTANT] 定理 5.7（完备性构造定理：积 + 等化子 = 一切极限）
> 设 $\mathcal{C}$ 为任意范畴。
>
> 1. 若 $\mathcal{C}$ 具有全部小积与等化子，则 $\mathcal{C}$ 完备（具有全部小极限）。具体地，对任意小图 $D : \mathcal{J} \to \mathcal{C}$，$\lim D$ 可构造为下方平行态射 $s, t$ 的等化子：
>
> ```mermaid
flowchart LR
    n0_0["L"]
    n0_1["\displaystyle\prod_j ∈ Ob(J) D(j)"]
    n0_2["\displaystyle\prod_u : j → k ∈ Mor(J) D(k)"]
    n0_0 -->|"e"| n0_1
    n0_1 -->|"s"| n0_2
    n0_1 -->|"t"| n0_2
```
>
>     其中对每条态射 $u : j \to k \in \operatorname{Mor}(\mathcal{J})$，目标积的第 $u$ 分量投影 $\mathrm{pr}_u$ 与 $s, t$ 的复合定义为
>
> $$
> \mathrm{pr}_u \circ s \coloneqq D(u) \circ \pi_j, \qquad \mathrm{pr}_u \circ t \coloneqq \pi_k
> $$
>
>     （这里 $\pi_j : \prod_i D(i) \to D(j)$ 为源积的第 $j$ 投影）。
> 2. **有限版本**：若 $\mathcal{C}$ 具有二元积、终对象与等化子（等价地，具有拉回与终对象），则 $\mathcal{C}$ 具有全部有限极限。
> 3. **对偶版本**：若 $\mathcal{C}$ 具有全部小余积与余等化子，则 $\mathcal{C}$ 余完备，且任何小余极限均可构造为 $\coprod_{u:j\to k} D(j) \rightrightarrows \coprod_{j} D(j)$ 的余等化子。

**证明.** 我们给出 (1) 的完整无元素证明（(2) 只需注意有限范畴 $\mathcal{J}$ 的对象集和态射集皆有限，而有限积可由二元积与终对象归纳构造；(3) 直接取对偶范畴 $\mathcal{C}^{\mathrm{op}}$ 即得）。

由积的泛性质，分量族 $(D(u)\circ \pi_j)_{u:j\to k}$ 与 $(\pi_k)_{u:j\to k}$ 分别唯一确定态射 $s, t : \prod_{i} D(i) \to \prod_{u:j\to k} D(k)$。设 $e : L \to \prod_i D(i)$ 是 $s$ 与 $t$ 的等化子，记 $p_j \coloneqq \pi_j \circ e : L \to D(j)$。

**第一步：验证 $(L, (p_j))$ 是 $D$ 上的锥。**
对任意 $u : j \to k \in \operatorname{Mor}(\mathcal{J})$，由 $s \circ e = t \circ e$ 并左复合 $\mathrm{pr}_u$ 得

$$
D(u) \circ p_j = D(u) \circ \pi_j \circ e = \mathrm{pr}_u \circ s \circ e = \mathrm{pr}_u \circ t \circ e = \pi_k \circ e = p_k.
$$

故 $(L, (p_j)_{j\in \mathcal{J}})$ 确为 $D$ 上的锥。

**第二步：验证泛性质。**
任取顶点为 $A$ 的锥 $(f_j : A \to D(j))_{j \in \mathcal{J}}$。由积 $\prod_i D(i)$ 的泛性质，存在唯一态射 $f : A \to \prod_i D(i)$ 使 $\pi_j \circ f = f_j$ 对一切 $j$ 成立。检验 $f$ 是否构成 $s, t$ 的叉：对每条态射 $u : j \to k$，计算

$$
\mathrm{pr}_u \circ s \circ f = D(u) \circ \pi_j \circ f = D(u) \circ f_j = f_k = \pi_k \circ f = \mathrm{pr}_u \circ t \circ f.
$$

由于对所有投影分量 $\mathrm{pr}_u$ 都相等，由积的唯一性推得 $s \circ f = t \circ f$。再由等化子 $e : L \to \prod_i D(i)$ 的泛性质，存在唯一态射 $\bar{f} : A \to L$ 使 $e \circ \bar{f} = f$。于是对一切 $j$ 有

$$
p_j \circ \bar{f} = \pi_j \circ e \circ \bar{f} = \pi_j \circ f = f_j.
$$

最后证唯一性：若另有 $g : A \to L$ 满足 $p_j \circ g = f_j$（$\forall j$），则 $\pi_j \circ (e \circ g) = f_j = \pi_j \circ f$，由积的唯一性得 $e \circ g = f = e \circ \bar{f}$；而等化子 $e$ 必为单态射（或直接由等化子的唯一性），故 $g = \bar{f}$，证毕。 $\blacksquare$

#### 例 5.8（利用定理 5.7 一步证明紧 Hausdorff 空间范畴完备）

考虑紧 Hausdorff 空间范畴 $\mathbf{CptHff}$。一方面，点集拓扑中著名的 Tychonoff 定理保证紧空间的任意积仍是紧的，且 Hausdorff 空间的积仍是 Hausdorff 的，故 $\mathbf{CptHff}$ 具有全部小积；另一方面，映入 Hausdorff 空间的连续映射 $s, t : X \rightrightarrows Y$ 的等化子 $\{x \in X \mid s(x) = t(x)\}$ 是 $X$ 中的闭子集，而紧空间的闭子集必紧且 Hausdorff，故 $\mathbf{CptHff}$ 具有等化子。依据定理 5.7，立得 $\mathbf{CptHff}$ 是完备范畴。

## 5.4 函子与极限的交互：保持、反映、创造与可表连续性

极限不仅刻画范畴内部的结构，更成为衡量函子“保结构程度”的精密标尺。设 $F : \mathcal{C} \to \mathcal{D}$ 为函子。对任意图 $D : \mathcal{J} \to \mathcal{C}$ 及其上的锥 $\lambda : \Delta c \Rightarrow D$，把 $F$ 作用在每条腿上总能得到复合图 $FD$ 上的锥 $F\lambda : \Delta(Fc) \Rightarrow FD$；若 $D$ 与 $FD$ 均有极限，则 $F$ 把极限锥映出的锥自动诱导出一条**典范比较态射**（canonical comparison map）

$$
\kappa : F(\lim D) \longrightarrow \lim(FD).
$$

但 $\kappa$ 未必是同构。为此，我们区分函子与极限交互的三个层级：

> [!NOTE] 定义 5.9（保持、反映与创造极限）
> 设 $F : \mathcal{C} \to \mathcal{D}$ 为函子，$D : \mathcal{J} \to \mathcal{C}$ 为图。不妨把 $\mathcal{C}$ 想象成“楼上”，把 $\mathcal{D}$ 想象成“楼下”，$F$ 把楼上的图与锥投影到楼下：
>
> 1. **保持**（preserves）：$F$ 把楼上的任意极限锥映成楼下的极限锥（等价地，当两者存在时典范比较态射 $\kappa : F(\lim D) \to \lim(FD)$ 为同构）。保持一切小极限的函子称为**连续函子**（continuous functor），保持一切小余极限的称为**余连续函子**。
> 2. **反映**（reflects）：若楼上某个锥经 $F$ 映到楼下后成为极限锥，则该锥在楼上原本就是极限锥。
> 3. **创造**（creates）：若楼下的图 $FD$ 存在极限锥，则该极限锥可以提升为楼上 $D$ 的极限锥，且 $D$ 上任一锥是极限锥当且仅当其像在楼下是极限锥。（若要求提升严格唯一即 $F(A) = B, F(p_j) = q_j$，则称**严格创造**；若允许在同构意义下提升，则称为非严格创造。）

由定义立得两条基本规律：第一，若 $\mathcal{D}$ 有 $\mathcal{J}$-形极限且 $F : \mathcal{C} \to \mathcal{D}$ 创造 $\mathcal{J}$-形极限，则 $\mathcal{C}$ 自动拥有 $\mathcal{J}$-形极限且 $F$ 保持并反映它们；第二，任何全忠实函子都**反映**一切极限与余极限，而任何范畴等价同时**保持、反映并创造**一切极限与余极限。

#### 例 5.10（保持、反映、创造与“复杂性函子”的正反实例）

- **代数遗忘函子创造极限，不保余极限**：遗忘函子 $U : \mathbf{Grp} \to \mathbf{Set}$ 严格创造全部小极限（给定两群 $G_1, G_2$，在笛卡尔积 $U(G_1)\times U(G_2)$ 上存在*唯一*群结构使两投影成为群同态，即分量乘法）。同理 $\mathbf{Ab}, \mathbf{Ring}, \mathbf{Vect}_k \to \mathbf{Set}$ 均创造极限，从而这些代数范畴全部完备。但它们不保持余极限（例如 $U(\{e\}) = 1 \neq \emptyset$，$U(V\oplus W) \neq U(V)\sqcup U(W)$）。
- **拓扑遗忘函子保一切极限与余极限，却不反映极限**：$U : \mathbf{Top} \to \mathbf{Set}$ 既连续又余连续（第 6 章将看到因为它同时有左、右伴随），但它不反映二元积：在底层积集 $U(X)\times U(Y)$ 上赋予离散拓扑，虽然映到 $\mathbf{Set}$ 中是积锥，在 $\mathbf{Top}$ 中却不是积拓扑。
- **幂集与概率分布函子——探测系统复杂性的反例**：协变幂集函子 $\mathcal{P} : \mathbf{Set} \to \mathbf{Set}$ 既不保余积也不保积：典范映射 $\mathcal{P}(X)\sqcup \mathcal{P}(Y) \to \mathcal{P}(X\sqcup Y)$ 既不单射（左右两支的空集 $\emptyset$ 均映至同一个 $\emptyset$），在 $X, Y$ 非空时也不满射（漏掉了跨越 $X$ 与 $Y$ 的“混合子集”）；典范映射 $\mathcal{P}(X\times Y) \to \mathcal{P}(X)\times \mathcal{P}(Y)$ 一般亦既不满射（$Y \neq \emptyset$ 时 $(\emptyset, Y)$ 无原像）也不单射（当 $|X|, |Y| \ge 2$ 时，不同二维子集可有完全相同的坐标轴投影）。另一个重要例子是概率分布函子 $\mathcal{D} : \mathbf{Set} \to \mathbf{Set}$：$\mathcal{D}(X\times Y)$ 是联合分布集，$\mathcal{D}(X)\times \mathcal{D}(Y)$ 是边缘分布对集，典范映射 $\mathcal{D}(X\times Y) \to \mathcal{D}(X)\times \mathcal{D}(Y)$ 把联合分布映成边缘分布，**遗忘了统计相关性（耦合）**。例如同一对边缘分布 $(p, p)$ 既可来自独立乘积分布 $p\otimes p$，也可来自对角线完全相关分布。从系统科学的角度看，不保持积或余积的函子，恰恰捕捉了“整体大于部分之和”的涌现复杂性。

> [!IMPORTANT] 定理 5.11（可表函子保持极限，米田嵌入保且反映极限）
> 设 $\mathcal{C}$ 为局部小范畴，$R \in \operatorname{Ob}(\mathcal{C})$，$D : \mathcal{J} \to \mathcal{C}$ 为小图。
>
> 1. 若 $\lim D$ 存在，则协变可表函子 $\mathcal{C}(R, -) : \mathcal{C} \to \mathbf{Set}$ 保持该极限：
>
> $$
> \mathcal{C}\bigl(R, \lim_{j\in\mathcal{J}} D(j)\bigr) \;\cong\; \lim_{j\in\mathcal{J}} \mathcal{C}(R, D(j)).
> $$
> 2. 对偶地，若 $\operatorname{colim} D$ 存在，则逆变可表函子 $\mathcal{C}(-, R) : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 将 $\mathcal{C}$ 中的余极限映为 $\mathbf{Set}$ 中的极限：
>
> $$
> \mathcal{C}\bigl(\operatorname{colim}_{j\in\mathcal{J}} D(j), R\bigr) \;\cong\; \lim_{j\in\mathcal{J}^{\mathrm{op}}} \mathcal{C}(D(j), R).
> $$
> 3. **函子范畴的逐点极限**：对任意范畴 $\mathcal{A}, \mathcal{D}$，求值函子族 $(\operatorname{ev}_a : [\mathcal{A}, \mathcal{D}] \to \mathcal{D})_{a \in \operatorname{Ob}(\mathcal{A})}$ 联合严格创造一切小极限与小余极限（若 $\mathcal{A}$ 为小范畴，即单个求值函子 $\operatorname{ev} : [\mathcal{A}, \mathcal{D}] \to \mathcal{D}^{\operatorname{Ob}(\mathcal{A})}$ 严格创造它们）；特别地，对任意局部小范畴 $\mathcal{C}$，预层范畴 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 完备且余完备，所有小极限与小余极限均逐点在 $\mathbf{Set}$ 中计算。
> 4. 由此，米田嵌入 $\mathbf{y} : \mathcal{C} \hookrightarrow [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ **保持并反映** $\mathcal{C}$ 中存在的一切极限（但一般不保持余极限）。

**证明.** 由定理 5.6(1)，图 $\mathcal{C}(R, D(-)) : \mathcal{J} \to \mathbf{Set}$ 的极限为

$$
\lim_{j\in\mathcal{J}} \mathcal{C}(R, D(j)) = \Bigl\{ (f_j : R \to D(j))_{j\in\mathcal{J}} \;\Big|\; \forall u:j\to k,\; D(u)\circ f_j = f_k \Bigr\} = \operatorname{Cone}(R, D).
$$

再由极限的可表定义（定义 5.2），即得自然同构链

$$
\mathcal{C}\bigl(R, \lim D\bigr) \;\cong\; \operatorname{Cone}(R, D) \;\cong\; \lim_{j\in\mathcal{J}} \mathcal{C}(R, D(j)),
$$

这就证明了 (1)（且它解释了为何前文所有可表遗忘函子均连续）。在 (1) 中将 $\mathcal{C}$ 换作 $\mathcal{C}^{\mathrm{op}}$，立即得到 (2)——注意右侧依然是 $\mathbf{Set}$ 中的极限而非余极限，例如 $\mathcal{C}(X \sqcup Y, R) \cong \mathcal{C}(X, R) \times \mathcal{C}(Y, R)$。

对于 (3)，给定小图 $K : \mathcal{J} \to [\mathcal{A}, \mathcal{D}]$，若对每个 $a \in \mathcal{A}$ 均给定极限锥 $L(a) = \lim_j K(j)(a)$，则对态射 $f : a \to a'$，由自然变换族 $K(-)(f) : K(-)(a) \Rightarrow K(-)(a')$ 及极限锥泛性质唯一诱导 $L(f) : L(a) \to L(a')$，从而拼成唯一函子 $L \in [\mathcal{A}, \mathcal{D}]$ 及自然极限锥，其泛性质逐点由 $\mathcal{D}$ 中极限的泛性质保证（余极限完全对偶；特别取 $\mathcal{A} = \mathcal{C}^{\mathrm{op}},\; \mathcal{D} = \mathbf{Set}$，结合定理 5.6 的典范极限/余极限公式即得 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 完备且余完备）。最后，结合 (1) 与 (3)，$(\lim_j \mathbf{y}(D(j)))(R) = \lim_j \mathcal{C}(R, D(j)) \cong \mathcal{C}(R, \lim D) = \mathbf{y}(\lim D)(R)$，故 $\mathbf{y}$ 保持一切极限；又因 $\mathbf{y}$ 全忠实（推论 4.8），自动反映一切极限，(4) 证毕。 $\blacksquare$

## 5.5 代码与类型镜像：连续函子、拉回连接与类型统一

在编程语言 $\mathbf{Hask}$ 与 $\mathbf{Type}$ 中，可表函子的连续性（定理 5.11）化作了程序员每天都在直觉使用的代数类型法则，而拉回与余等化子则分别对应数据库内连接（inner join）与编译器的类型统一算法。

——

#### 代码与类型镜像：Hom-函子连续性、拉回连接与类型统一

在 Haskell 中，固定源类型的函数类型 `r -> -` 是协变可表函子，它保持积；固定目标类型的 `- -> r`（如 `ToString a = ToString (a -> String)`）是逆变可表函子，它把余积（`Either b c`）映为积（`(b -> r, c -> r)`）。此外，我们也能直接写出有限集合上的等化子与拉回（关系连接）：

```haskell
-- 1. 协变 Hom 函子保积: (r -> (a, b)) ~= (r -> a, r -> b)
splitProd :: (r -> (a, b)) -> (r -> a, r -> b)
splitProd h = (fst . h, snd . h)

combineProd :: (r -> a, r -> b) -> (r -> (a, b))
combineProd (f, g) r = (f r, g r)

-- 2. 逆变 Hom 函子把余积变为积: (Either b c -> r) ~= (b -> r, c -> r)
newtype ContravariantHom r a = CHom { runCHom :: a -> r }

splitCoprod :: (Either b c -> r) -> (b -> r, c -> r)
splitCoprod h = (h . Left, h . Right)

combineCoprod :: (b -> r, c -> r) -> (Either b c -> r)
combineCoprod (f, g) = either f g

-- 3. 有限列表（作为 Set 的近似）上的等化子与拉回
equalizerList :: Eq b => [a] -> (a -> b) -> (a -> b) -> [a]
equalizerList xs s t = [x | x <- xs, s x == t x]

-- 拉回即 SQL INNER JOIN: {(x, y) | s x == t y}
pullbackList :: Eq c => [a] -> [b] -> (a -> c) -> (b -> c) -> [(a, b)]
pullbackList xs ys s t = [(x, y) | x <- xs, y <- ys, s x == t y]
```

余等化子在编译器的**类型推导**（Hindley–Milner unification）中也有直接对应：推导函数 `twice f x = f (f x)` 时，编译器得到类型约束 `t0 = t1 -> t2` 与 `t0 = t2 -> t3`，即类型替换范畴中的平行对；特化 `t1 = t2 = t3 = Int` 只是无数普通合一余锥之一，而最一般合一子（most general unifier）`twice :: (t -> t) -> t -> t` 正是该平行对的**余等化子**（余极限；在对偶的实例化视角下则对应等化子）。

在 TypeScript 中，我们可以同时体现可表连续性与带泛中介态射的强类型拉回（SQL 内连接）：

```typescript
// 1. Hom 连续性在 TypeScript 中的类型见证
type Either<B, C> = { tag: "left"; value: B } | { tag: "right"; value: C };

// 协变 Reader 保积: (r => [A, B]) ~= [r => A, r => B]
const splitProd = <R, A, B>(h: (r: R) => readonly [A, B]) =>
  [(r: R) => h(r)[0], (r: R) => h(r)[1]] as const;

// 逆变 Hom 将余积变为积: (Either<B, C> => R) ~= [B => R, C => R]
const combineCoprod = <B, C, R>(
  f: (b: B) => R,
  g: (c: C) => R
): ((e: Either<B, C>) => R) =>
  (e) => (e.tag === "left" ? f(e.value) : g(e.value));

// 2. 强类型拉回 (Fibered Product / Inner Join) 与泛中介态射
interface Pullback<X, Y> {
  readonly rows: readonly (readonly [X, Y])[];
  readonly p1: (pair: readonly [X, Y]) => X;
  readonly p2: (pair: readonly [X, Y]) => Y;
  // 泛性质：任意满足 s(f1(a)) === t(f2(a)) 的锥唯一分解经由拉回
  readonly mediate: <A>(
    f1: (a: A) => X,
    f2: (a: A) => Y
  ) => (a: A) => readonly [X, Y];
}

function pullbackJoin<X, Y, Z>(
  xs: readonly X[],
  ys: readonly Y[],
  s: (x: X) => Z,
  t: (y: Y) => Z
): Pullback<X, Y> {
  const rows: (readonly [X, Y])[] = [];
  for (const x of xs) {
    for (const y of ys) {
      if (s(x) === t(y)) rows.push([x, y]);
    }
  }
  return {
    rows,
    p1: ([x]) => x,
    p2: ([, y]) => y,
    mediate: (f1, f2) => (a) => [f1(a), f2(a)],
  };
}
```

——

> [!WARNING] 学习极限与余极限的三大易错点
> 1. **图的逐点同构推不出极限同构，必须自然同构**：考虑群 $\mathbb{Z}/2$ 作用在二元集上的两个图 $2, 2' : B(\mathbb{Z}/2) \to \mathbf{Set}$：$2$ 赋予平凡作用，$2'$ 让生成元交换两元素。它们逐点同构（底层集合皆含 2 元），但不是自然同构（无等变双射）。结果 $\lim 2 = 2$ 而 $\lim 2' = \emptyset$；$\operatorname{colim} 2 = 2$ 而 $\operatorname{colim} 2' = 1$。组合种类（species）$\operatorname{Sym}$ 与 $\operatorname{Ord}$ 亦然。这也从反面说明了自然性条件的必要性。
> 2. **仅仅有同构 $F(\lim D) \cong \lim(FD)$ 不等于保持极限**：保持极限要求由极限锥像诱导的**典范比较态射** $\kappa : F(\lim D) \to \lim(FD)$ 本身就是同构，而不是碰巧存在某个无关同构。
> 3. **单且满 $\neq$ 同构；范畴论推出 $\neq$ 微分几何前推**：在 $\mathbf{Ring}$ 中，整数环嵌入有理数域 $\mathbb{Z} \hookrightarrow \mathbb{Q}$ 既是单态射又是满态射（因为任何环同态在 $\mathbb{Z}$ 上相等则对分母逆元也必相等），却显然不是环同构。此外须特别留意术语辨析：范畴论的“拉回（pullback）”在纤维丛里虽与几何拉回一致，但其对偶“推出（pushout）”与几何里的“前推（pushforward）”是完全不同的概念。

> [!NOTE] 多维透视：理解极限与余极限的四重视角
> - **具体构造与几何视角**：从积、等化子、拉回及其对偶三大原型出发，对照“用方程切割空间（极限）”与“用补丁粘合流形（余极限）”两种几何构造范式（如球面 $S^2$ 的双重构造），进而提炼出完备性判定与可表保极限的核心机制。
> - **自然变换与表象视角**：直接把锥定义为自然变换 $\Delta c \Rightarrow D$、把极限定义为预层 $\operatorname{Cone}(-, D)$ 的表示及锥范畴终对象，借助“楼上/楼下”的保持–反映–创造层级与函子范畴的逐点极限，实现全理论的高度统一。
> - **序论优化与复杂系统视角**：将极限与余极限视作偏序下确界/上确界在高维箭头网络中的约束极值推广，既直观解释了群作用的不变元与轨道空间，又借由幂集与概率分布函子揭示了“不保积/余积即涌现相关性”的深刻含义。
> - **计算与类型系统视角**：用自然性抽象取代逐图手工追查，使可表连续性落实为函数类型与和/积类型的代数分配律，并让拉回与余等化子直接对应关系数据库内连接以及 Hindley–Milner 类型统一算法。

## 本章习题

1. **5.1** **[基础]** （拉回粘贴引理）
    考察任意范畴中如下由两个相邻交换方框拼成的交换矩形：
    
```mermaid
flowchart LR
    n0_0["A"]
    n0_1["B"]
    n0_2["C"]
    n1_0["D"]
    n1_1["E"]
    n1_2["F"]
    n0_0 -->|"f"| n0_1
    n0_0 -->|"u"| n1_0
    n0_1 -->|"g"| n0_2
    n0_1 -->|"v"| n1_1
    n0_2 -->|"w"| n1_2
    n1_0 -->|"h"| n1_1
    n1_1 -->|"k"| n1_2
```

    假设右侧方框是拉回方框。证明：左侧方框是拉回方框，当且仅当外围大矩形是拉回方框。
2. **5.2** **[基础]** （单态射与拉回）
    在任意范畴 $\mathcal{C}$ 中证明：
    (a) 任意等化子 $e : E \to A$ 必为单态射；
    (b) 态射 $f : X \to Y$ 是单态射，当且仅当以 $X$ 为顶角、两条腿均为 $\mathrm{id}_X : X \to X$ 的交换方框是 $f$ 与自身的拉回；
    (c) 单态射在拉回下稳定：若方框 $P \to X \xrightarrow{f} Z$ 与 $P \to Y \xrightarrow{g} Z$ 是拉回且 $f$ 为单态射，则 $P \to Y$ 亦为单态射。
3. **5.3** **[进阶]** （拉回 + 终对象 = 有限极限）
    证明：若范畴 $\mathcal{C}$ 具有终对象 $1$ 与所有拉回，则 $\mathcal{C}$ 具有全部有限极限。（提示：先将二元积 $A \times B$ 构造成 $A \to 1 \leftarrow B$ 的拉回；再对平行对 $f, g : A \rightrightarrows B$，将等化子构造成 $(f, g) : A \to B \times B$ 沿对角态射 $\Delta_B = (\mathrm{id}_B, \mathrm{id}_B) : B \to B \times B$ 的拉回，最后应用定理 5.7(2)。）
4. **5.4** **[进阶]** （带始对象索引图的极限与满态射的推出刻画）
    (a) 设索引范畴 $\mathcal{J}$ 具有始对象 $0$。证明对任意图 $D : \mathcal{J} \to \mathcal{C}$，极限 $\lim D$ 必然存在且同构于 $D(0)$；并写出余极限的对偶命题（由此立知跨度极限与余跨度余极限皆平凡）。
    (b) 写出习题 5.2(b) 的对偶结论并证明：态射 $f : X \to Y$ 是满态射，当且仅当以 $Y$ 为底角、两条出腿均为 $\mathrm{id}_Y : Y \to Y$ 的交换方框是 $f$ 与自身的推出。进一步，利用交换环范畴 $\mathbf{CRing}$ 中的推出即张量积 $R \otimes_S T$，通过计算 $\mathbb{Q} \otimes_\mathbb{Z} \mathbb{Q} \cong \mathbb{Q}$ 直接验证 $\mathbb{Z} \hookrightarrow \mathbb{Q}$ 是 $\mathbf{CRing}$ 中的满态射。
5. **5.5** **[挑战]** （米田嵌入的极限边界与幂集复杂性）
    (a) 解释为何米田嵌入 $\mathbf{y} : \mathcal{C} \hookrightarrow [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 虽保持并反映极限，却一般既不**创造**极限、也不**保持**余极限，并分别构造一个显式反例。（提示：取 $\mathcal{C}$ 为缺少某个极限的范畴来反驳创造；取 $\mathcal{C} = \mathbf{Set}$ 中的二元余积 $1 \sqcup 1$ 来反驳保余极限。）
    (b) 证明对任意带二元积的范畴 $\mathcal{C}$ 与任意函子 $F : \mathcal{C} \to \mathcal{C}$，由积泛性质总有典范态射 $F(X\times Y) \to FX \times FY$；显式检验在 $F = \mathcal{P}$（协变幂集函子）时它不是双射，并结合定理 5.11 说明为何 $\mathcal{P}$ 绝非可表函子。
6. **5.6** **[编程]** （恒等函子的极限与编程验证）
    (a) 证明：若恒等函子 $\mathrm{id}_{\mathcal{C}} : \mathcal{C} \to \mathcal{C}$ 存在极限（假设 $\mathcal{C}$ 小），则该极限正是 $\mathcal{C}$ 的始对象。
    (b) 在 Haskell 或 TypeScript 中实现第 5.5 节中的有限集 `equalizer`、`pullbackJoin` 以及对偶的 `coequalizer`（基于并查集或等价闭包生成最小等价关系），并编写单元测试验证拉回的泛中介态射唯一性以及 Hom 连续性同构 `splitCoprod . combineCoprod == id`。
