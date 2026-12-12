# 第 1 章 范畴：从“内部元素”转向“外部关系”

> [!TIP] 为什么需要范畴？从自然变换到“只看表面积”的思维
> 范畴论并非数学家凭空发明的抽象游戏。20 世纪 40 年代初，代数拓扑学家们频繁地非正式使用“自然变换”这一说法。Samuel Eilenberg 与 Saunders Mac Lane 决心为其给出严格定义；可是在定义*自然变换*之前，他们必须先定义*函子*；而在定义函子之前，又必须先定义*范畴*。于是，一门横跨纯数学与计算机科学的现代基础语言就此诞生。
>
>   从结构主义视角看，Barry Mazur 将范畴概括为任何数学理论的通用蓝图：一个理论应当有“名词”（对象）与“动词”（态射），以及动词之间显式的复合法则。而在计算机科学视角下，这同样对应着深刻的认知规律：人类短期记忆的容量极其有限（心理学中的“神奇数字 $7\pm 2$”），因此编程的本质在于**分解与复合**。良好的模块化设计要求模块的“表面积”（用于复合的接口信息）比“体积”（内部实现细节）增长得慢得多。范畴论将这一理念推向极致——**它主动禁止我们窥探对象的内部，只允许通过对象之间彼此相连的箭头（纯表面积、零体积）来刻画一切**。

## 1.1 范畴的形式定义与交换图

直观上，范畴是一个由彼此关联的对象组成的系统，关联以可复合的“箭头”体现。

> [!NOTE] 定义 1.1（范畴 / Category）
> 一个**范畴（category）** $\mathcal{C}$ 由以下数据组成：
>
> - 一个**对象（objects）**的汇集（collection）$\operatorname{Ob}(\mathcal{C})$，其成员记为 $A, B, C, \dots$（常简写为 $A \in \mathcal{C}$）；
> - 对任意对象 $A, B \in \operatorname{Ob}(\mathcal{C})$，一个从 $A$ 到 $B$ 的**态射（morphisms）**（亦称**箭头**或**映射**）的汇集 $\mathcal{C}(A, B)$（亦记为 $\operatorname{Hom}_{\mathcal{C}}(A, B)$）。若 $f \in \mathcal{C}(A, B)$，记作 $f : A \to B$ 或 $A \xrightarrow{f} B$，称 $A = \operatorname{dom}(f)$ 为 $f$ 的**定义域（源，domain/source）**，$B = \operatorname{cod}(f)$ 为 $f$ 的**余域（目标，codomain/target）**；
> - 对任意对象 $A, B, C \in \operatorname{Ob}(\mathcal{C})$，一个称为**复合（composition）**的运算
>
> $$
> \circ : \mathcal{C}(B, C) \times \mathcal{C}(A, B) \longrightarrow \mathcal{C}(A, C), \qquad (g, f) \longmapsto g \circ f \text{（常简记为 } gf\text{）};
> $$
> - 对每个对象 $A \in \operatorname{Ob}(\mathcal{C})$，一个指定的**恒等态射（identity morphism）** $\mathrm{id}_A \in \mathcal{C}(A, A)$（亦常记作 $1_A$）。
>
>   上述数据必须满足两条公理：
>
> 1. **结合律（Associativity）**：对任意可复合的态射 $f : A \to B$、$g : B \to C$、$h : C \to D$，均有
>
> $$
> (h \circ g) \circ f = h \circ (g \circ f);
> $$
> 2. **单位律（Identity / Unitality Laws）**：对任意态射 $f : A \to B$，均有
>
> $$
> f \circ \mathrm{id}_A = f = \mathrm{id}_B \circ f.
> $$

> **注 1.2（记号、零重复合与态射优先性）**：
  
1. **复合的阅读方向**：$g \circ f$ 表示先施行 $f$、再施行 $g$，可读作“$g$ 在 $f$ 之后（$g$ after $f$）”。这一习惯源于传统数学分析中的 $\sin(\cos(x))$。
2. **零重复合与省略括号**：由结合律与单位律，对任意 $n \ge 0$ 条首尾相接的态射链 $A_0 \xrightarrow{f_1} A_1 \xrightarrow{f_2} \cdots \xrightarrow{f_n} A_n$，无论如何加括号或插入恒等态射，所得复合都唯一相等，可安全简记为 $f_n f_{n-1}\cdots f_1$。特别地，当 $n=0$ 时，恒等态射 $\mathrm{id}_{A_0}$ 恰可视为**零重复合**，正如数字 $1$ 是零个数的乘积。
3. **态射优先（Morphisms take primacy）**：从底图看，范畴是一个带有指定自环的*自反箭图（reflexive quiver）*；每个对象与其恒等态射一一对应，而恒等态射可由“作为复合的双边单位”唯一刻画。因此，范畴本质上完全由态射及其部分复合代数决定——尽管习惯上我们常按对象命名范畴，但**态射才是第一公民**。
4. **定义域与余域的唯一性**：每个态射都有明确指定的定义域与余域，即当 $(A,B) \neq (A',B')$ 时约定 $\mathcal{C}(A,B) \cap \mathcal{C}(A',B') = \emptyset$。正如 Eilenberg 与 Mac Lane 在 1945 年奠基论文中所坚持的：两个仅余域不同的函数（如 $x \mapsto x^2$ 分别视作 $\mathbb{R} \to \mathbb{R}$ 与 $\mathbb{R} \to \mathbb{R}_{\ge 0}$）在范畴论中是*不同*的态射。

定义 1.1 谨慎地使用“汇集（collection）”而非“集合（set）”，正是因为 Russell 悖论表明不存在“所有集合构成的集合”。

> [!NOTE] 定义 1.3（小范畴与局部小范畴）
> - 若范畴 $\mathcal{C}$ 的全体态射（从而全体对象）构成一个集合，则称 $\mathcal{C}$ 为**小范畴（small category）**。
> - 若对任意一对对象 $A, B \in \mathcal{C}$，态射汇集 $\mathcal{C}(A, B)$ 都是一个集合（称为**态射集 / hom-set**），则称 $\mathcal{C}$ 为**局部小范畴（locally small category）**。

在严格集合论基础中，通常借助真类（proper classes）或 Grothendieck 宇宙来严谨化“小”与“大”。本书中遇到的大多数常见范畴（如 $\mathbf{Set}, \mathbf{Grp}, \mathbf{Top}$）都不是小范畴，但均为局部小范畴。

> [!NOTE] 大小问题与 Grothendieck 宇宙防线
> 若允许构造“所有范畴之范畴”并对其自身取函子范畴 $[\mathcal{C}^{\mathrm{op}},\mathbf{Set}]$，将触发 Russell 悖论；同时米田引理与小极限要求 $\mathcal{C}(A,B)$ 是真正集合。标准防线是 **Grothendieck 宇宙公理**：每个集合皆属于某个传递且对配对、幂集及 $\mathcal{U}$-索引并（对任意 $I\in\mathcal{U}$ 与 $\{x_i\}_{i\in I}\subseteq\mathcal{U}$ 有 $\bigcup_{i\in I}x_i\in\mathcal{U}$）封闭的集合 $\mathcal{U}$（在 ZFC 中等价于存在任意大的强不可达基数 $\kappa$，使无限宇宙具层级形态 $\mathcal{U}=V_\kappa$）。称 $\mathcal{U}$ 的元素为 $\mathcal{U}$-小集合，则 $\mathbf{Set}_{\mathcal{U}},\mathbf{Cat}_{\mathcal{U}}$ 只是更高层宇宙 $\mathcal{U}'\ni\mathcal{U}$ 中的小范畴，借层级塔 $\mathcal{U}_0\in\mathcal{U}_1\in\cdots$ 即可安全处理大构造。

范畴论最强大的推演工具是**交换图（commutative diagrams）**。非正式地说，范畴 $\mathcal{C}$ 中的一个**图（diagram）**是由 $\mathcal{C}$ 的若干对象（作顶点）与态射（作有向边）组成的有向多重图（同一对象或态射可多次出现，且每个顶点的恒等态射及沿路径的复合隐式存在）。

> [!NOTE] 定义 1.4（交换图）
> 称范畴 $\mathcal{C}$ 中的一个图是**交换的（commutative）**，若对图中任意两个顶点 $X, Y$，沿所有从 $X$ 到 $Y$ 的有向路径复合所得的态射全都相等。

例如，第一个三角形交换当且仅当 $g \circ f = h$；第二个正方形交换当且仅当 $h \circ f = g \circ k$；而第三个双联方块体现了交换图的**粘贴律（pasting law）**：若左、右两个小正方形各自交换（即 $p \circ f = h \circ k$ 且 $\ell \circ g = q \circ p$），则由结合律立即推得外框大矩形亦交换：

$$
\ell \circ (g \circ f) = (\ell \circ g) \circ f = (q \circ p) \circ f = q \circ (p \circ f) = q \circ (h \circ k) = (q \circ h) \circ k.
$$

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["Y"]
    n1_1["Z"]
    n0_0 -->|"f"| n0_1
    n0_0 -->|"h"| n1_1
    n0_1 -->|"g"| n1_1
```

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["Y"]
    n1_0["A"]
    n1_1["B"]
    n0_0 -->|"f"| n0_1
    n0_0 -->|"k"| n1_0
    n0_1 -->|"h"| n1_1
    n1_0 -->|"g"| n1_1
```

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["Y"]
    n0_2["Z"]
    n1_0["A"]
    n1_1["B"]
    n1_2["C"]
    n0_0 -->|"f"| n0_1
    n0_0 -->|"k"| n1_0
    n0_1 -->|"g"| n0_2
    n0_1 -->|"p"| n1_1
    n0_2 -->|"\ell"| n1_2
    n1_0 -->|"h"| n1_1
    n1_1 -->|"q"| n1_2
```

> [!WARNING] 并非任何“函数族”都能组成范畴！且莫忘标注所在范畴
> 初学者常误以为随便挑一类带某种性质的函数就能构成范畴。然而，考虑 $\mathbb{R}$ 上的严格凸函数 $f(x) = x^2$ 与 $g(x) = x^2 - 1$：两者都是光滑严格凸函数，但它们的复合
>
> $$
> (f \circ g)(x) = (x^2 - 1)^2
> $$
>
>   在 $x = \pm 1$ 处取值为 $0$，在 $x = 0$ 处却取值为 $1$，呈现“双井”形状，显然**不再是凸函数**！因此“$\mathbb{R}$ 与全体凸函数”对复合不封闭，不构成范畴（下半连续函数同理）。
>
>   此外，同一个数学载体（例如 $\mathbb{R}$ 与 $\mathbb{R}^2$）可以同时栖身于多个范畴之中，因此写态射集时务必明确所处的范畴语境：$\operatorname{Hom}_{\mathbf{Set}}(\mathbb{R}, \mathbb{R}^2)$（全体函数）、$\operatorname{Hom}_{\mathbf{Top}}(\mathbb{R}, \mathbb{R}^2)$（连续函数）与 $\operatorname{Hom}_{\mathbf{Vect}_{\mathbb{R}}}(\mathbb{R}, \mathbb{R}^2)$（线性映射）是截然不同的集合。

## 1.2 范畴宇宙的三大原型：结构、运算与关系

初学者初识范畴，往往只见“集合 + 额外结构”这一类大型范畴，容易产生错觉。事实上，*范畴的对象完全不必像集合，范畴的态射也完全不必像函数。*

### 1.2.1 原型一：结构与保结构映射（大型具体范畴）

#### 例 1.5（常见数学结构的范畴）

  以下均为局部小范畴（但非小范畴），其对象为带有某种数学结构的集合，态射为保持该结构的函数，复合为普通函数复合：
  
- $\mathbf{Set}$：对象为集合，态射为函数；$\mathbf{FinSet}$ 为有限集合与函数的范畴；$\mathbf{Set}_*$ 为带基点的集合与保基点函数。
- $\mathbf{Grp}$（群与群同态）、$\mathbf{Ab}$（阿贝尔群与群同态）、$\mathbf{Mon}$（幺半群与幺半群同态）、$\mathbf{Ring}$（带单位元的结合环与保单位元的环同态）、$\mathbf{CRing}$（交换幺环与环同态）。
- 对固定的域 $k$，$\mathbf{Vect}_k$ 为 $k$-向量空间与线性映射的范畴，$\mathbf{FdVect}_k$ 为有限维 $k$-向量空间与线性映射的范畴；更一般地，对幺环 $R$，$\mathbf{Mod}_R$ 为左 $R$-模与模同态的范畴（当 $R = \mathbb{Z}$ 时即 $\mathbf{Ab}$）。
- $\mathbf{Top}$（拓扑空间与连续映射）、$\mathbf{Top}_*$（带基点空间与保基点连续映射）、$\mathbf{Pos}$（偏序集与单调保序映射）、$\mathbf{Grph}$（无向/有向图与保邻接关系的图同态）、$\mathbf{Ch}_R$（$R$-模链复形与链同态）。

#### 例 1.6（非“集合与函数”的抽象范畴）

  
1. **矩阵范畴 $\mathbf{Mat}_R$**：固定幺环 $R$，对象为自然数 $n \in \mathbb{N}$（含 $n=0$），从 $n$ 到 $m$ 的态射是 $R$ 上的 $m \times n$ 矩阵 $A$（当 $m=0$ 或 $n=0$ 时约定恰有唯一的空矩阵 $0_{m,n}$）。态射复合即为矩阵乘法：若 $A : n \to m$（$m \times n$）且 $B : m \to k$（$k \times m$），则 $B \circ A = BA : n \to k$（$k \times n$），单位矩阵 $I_n$ 充当恒等态射。
2. **同伦范畴 $\mathbf{Htpy}$（亦记 $\mathbf{Top}_h$）**：对象为拓扑空间，但从 $X$ 到 $Y$ 的态射不再是连续映射本身，而是连续映射的**同伦等价类** $[f]$。
3. **离散范畴与有限序数**：只有恒等态射、对象之间彼此完全孤立的范畴称为**离散范畴（discrete category）**。空范畴 $\mathbf{0}$（或 $\emptyset$）无对象无态射；终端范畴 $\mathbf{1}$ 仅含一个对象与恒等态射；箭头范畴 $\mathbf{2} = (0 \to 1)$ 含两对象及唯一非恒等态射；自然数序数范畴 $\omega$ 由箭图 $0 \to 1 \to 2 \to \cdots$ 自由生成。
4. **箭图生成的自由范畴**：任给一个有向图 $G$，以 $G$ 的顶点为对象，以顶点间所有有限长度的有向路径为态射（长度为 $0$ 的空路径作恒等态射），路径拼接作复合，即得由 $G$ 生成的**自由范畴（free category）**。

### 1.2.2 原型二：可复合的运算——作为单对象范畴的幺半群与群

在代数学中，一个**幺半群（monoid）** $(M, \cdot, e)$ 是配备结合二元运算 $\cdot : M \times M \to M$ 与双边单位元 $e$ 的集合；若每个元素还有逆元，则构成**群（group）**。群刻画物体的*可逆对称变换*，幺半群则刻画*未必可逆的变换*（如集合 $X$ 上全体自映射 $X \to X$、向量空间 $V$ 上全体线性自同态、或概率论中由马尔可夫核 $k$ 生成的马尔可夫半群 $\{\mathrm{id}_X, k, k^2, \dots\}$）。

如何把幺半群 $M$ 视为一个范畴？在 $M$ 中任意两个元素皆可相乘，没有任何“源与目标匹配”的限制。要让范畴中任意两条箭头都能无条件复合，唯一办法就是**只设一个对象**！

> [!NOTE] 定义 1.7（幺半群与群的去环化 $BM$ 与 $BG$）
> 对任意幺半群 $(M, \cdot, e)$，其**去环化（delooping）** $BM$ 是如下单对象小范畴：
>
> - 仅有一个形式对象 $\bullet$；
> - 态射集 $BM(\bullet, \bullet) = M$，即 $M$ 的每个元素 $m$ 都视作一条自环箭头 $m : \bullet \to \bullet$；
> - 恒等态射 $\mathrm{id}_\bullet = e$，复合由乘法给出：$m_2 \circ m_1 = m_2 \cdot m_1$。
>
>   特别地，当 $G$ 为群时，$BG$ 是一个**单对象且每条态射皆可逆的范畴**。

```mermaid
flowchart LR
    n0_0["\bullet"]
```

  
  
  
**表 1.1：幺半群/群作为集合与作为单对象范畴的对应**

  

| **集合视角（幺半群 $M$ / 群 $G$）** | **单对象范畴视角（$BM$ / $BG$）** | **具体例子（如 $(\mathbb{N}, +, 0)$）** |
| --- | --- | --- |
| 载体集合 $M$ | 唯一对象 $\bullet$ 的态射集 $BM(\bullet, \bullet)$ | 全体加法器 $\{(+n) \mid n \in \mathbb{N}\}$ |
| 元素 $m \in M$ | 自环态射 $m : \bullet \to \bullet$ | 平移映射 $(+5)$ |
| 单位元 $e \in M$ | 恒等态射 $\mathrm{id}_\bullet : \bullet \to \bullet$ | 零加法器 $(+0) = \mathrm{id}$ |
| 二元运算 $m_2 \cdot m_1$ | 态射复合 $m_2 \circ m_1$ | $(+7) \circ (+5) = (+12)$ |
| 逆元 $g^{-1}$（群情形） | 态射的逆 $g^{-1} : \bullet \to \bullet$ | $(+n)$ 的逆为 $(-n)$（在 $\mathbb{Z}$ 中） |

假设数学教育的顺序倒过来——先学了范畴，再上第一节群论课。当群论教授说“群是一个对象所有可逆对称变换组成的系统”时，你会立刻会心一笑：这不就是“只有一个对象、且所有态射都可逆的特殊范畴”吗？从柯里化视角看，把集合元素 $n \in \mathbb{N}$ 转化为“加法器”函数 $(+n)$，正对应于函数签名 `m -> (m -> m)`；对于非交换的字符串拼接幺半群，选择“右追加器”还是“左前插器”，恰好互为镜像反转（即下文的对偶范畴）！

### 1.2.3 原型三：传递关系——作为“瘦范畴”的预序与偏序

在幺半群 $BM$ 中，对象被压缩到仅剩一个，丰富性全部集中在态射集里；如果走另一个极端——允许有很多对象，却把每对对象间的态射数压缩到**至多一条**，我们会得到什么？

#### 例 1.8（预序集、偏序集与等价关系）

  称一个范畴为**瘦范畴（thin category）**，若对任意对象 $x, y$，至多存在一条从 $x$ 到 $y$ 的态射（即 $|\mathcal{C}(x,y)| \le 1$）。给定任意小瘦范畴 $\mathcal{C}$，在其对象集上定义二元关系：$x \lesssim y \iff \mathcal{C}(x, y) \neq \emptyset$。那么：
  
- 恒等态射的存在性 $\iff$ **自反性（reflexivity）**：$x \lesssim x$；
- 态射复合的存在性 $\iff$ **传递性（transitivity）**：若 $x \lesssim y$ 且 $y \lesssim z$，则 $x \lesssim z$；
- 结合律与单位律自动成立，因为任意两点间至多有一条箭头，所有并行路径必然相等！

  因此，**小瘦范畴精确等同于预序集（preordered set）$(X, \lesssim)$**。在此基础上附加不同性质，便得到三类经典关系：
  
1. **预序（Preorder）**：仅要求自反与传递，允许非平凡环路。例如整除关系 $(\mathbb{Z}, \mid)$ 中 $2 \mid (-2)$ 且 $(-2) \mid 2$ 但 $2 \neq -2$；经济学中商品的“价格不高于”关系 $\lesssim$（两件不同商品可以等价互换）。
2. **偏序（Partial Order / Poset）**：额外要求**反对称性**（$x \le y$ 且 $y \le x \Rightarrow x = y$），在范畴语言中即“同构的对象必相等”（如幂集 $(\mathcal{P}(S), \subseteq)$）。在计算机科学中，偏序支持拓扑排序，而全序才支持快速排序、归并排序等比较排序算法。
3. **等价关系（Equivalence Relation）**：额外要求**对称性**（$x \sim y \Rightarrow y \sim x$），即每条箭头都可逆的瘦范畴。

### 1.2.4 从旧范畴构造新范畴

> [!NOTE] 定义 1.9（子范畴、积范畴与切片范畴）
> 设 $\mathcal{A}, \mathcal{B}, \mathcal{C}$ 为范畴。
>
> 1. **子范畴（Subcategory）**：$\mathcal{D} \subseteq \mathcal{C}$ 由 $\mathcal{C}$ 的部分对象与部分态射构成，要求包含所选态射的源与目标、所选对象的恒等态射，且对复合封闭。例如 $\mathbf{CRing} \subset \mathbf{Ring}$。若对所有 $A, B \in \mathcal{D}$ 均有 $\mathcal{D}(A,B) = \mathcal{C}(A,B)$，称 $\mathcal{D}$ 为**满子范畴（full subcategory）**。
> 2. **积范畴（Product Category）**：$\mathcal{A} \times \mathcal{B}$ 的对象为有序对 $(A, B) \in \operatorname{Ob}(\mathcal{A}) \times \operatorname{Ob}(\mathcal{B})$，态射集为
>
> $$
> (\mathcal{A} \times \mathcal{B})((A, B), (A', B')) = \mathcal{A}(A, A') \times \mathcal{B}(B, B'),
> $$
>
>     逐分量定义复合 $(f', g') \circ (f, g) = (f' \circ f, g' \circ g)$ 与恒等态射 $\mathrm{id}_{(A,B)} = (\mathrm{id}_A, \mathrm{id}_B)$。
> 3. **切片范畴（Slice Categories）**：固定对象 $c \in \mathcal{C}$。$c$ **之上的切片范畴** $\mathcal{C}/c$ 以余域为 $c$ 的态射 $f : x \to c$ 为对象，从 $f : x \to c$ 到 $g : y \to c$ 的态射是 $\mathcal{C}$ 中满足 $g \circ h = f$ 的态射 $h : x \to y$（即下方交换三角形）。对偶地，$c$ **之下的余切片范畴** $c/\mathcal{C}$ 以定义域为 $c$ 的态射 $f : c \to x$ 为对象。

```mermaid
flowchart LR
    n0_0["x"]
    n0_2["y"]
    n1_1["c"]
    n0_0 -->|"h"| n0_2
    n0_0 -->|"f"| n1_1
    n0_2 -->|"g"| n1_1
```

```mermaid
flowchart LR
    n0_1["c"]
    n1_0["x"]
    n1_2["y"]
    n0_1 -->|"f"| n1_0
    n0_1 -->|"g"| n1_2
    n1_0 -->|"h"| n1_2
```

## 1.3 对偶原理：一箭双雕的元定理

凝视定义 1.1 的公理，我们会发现一种惊人的句法对称性：将所有箭头的方向同时反转，所得结构依然满足范畴的全部公理。

> [!NOTE] 定义 1.10（对偶范畴 / Opposite Category）
> 给定范畴 $\mathcal{C}$，其**对偶范畴（或反范畴，opposite category）** $\mathcal{C}^{\mathrm{op}}$ 定义如下：
>
> - 对象与 $\mathcal{C}$ 完全相同：$\operatorname{Ob}(\mathcal{C}^{\mathrm{op}}) = \operatorname{Ob}(\mathcal{C})$；
> - 对任意对象 $X, Y$，$\mathcal{C}^{\mathrm{op}}(Y, X) = \mathcal{C}(X, Y)$，即 $\mathcal{C}$ 中的每条态射 $f : X \to Y$ 对应 $\mathcal{C}^{\mathrm{op}}$ 中一条反向态射 $f^{\mathrm{op}} : Y \to X$；
> - 恒等态射为 $(\mathrm{id}_X)^{\mathrm{op}}$；
> - 复合顺序反转：对 $\mathcal{C}^{\mathrm{op}}$ 中可复合的 $g^{\mathrm{op}} : Z \to Y$ 与 $f^{\mathrm{op}} : Y \to X$（对应 $\mathcal{C}$ 中 $X \xrightarrow{f} Y \xrightarrow{g} Z$），定义
>
> $$
> f^{\mathrm{op}} \circ_{\mathcal{C}^{\mathrm{op}}} g^{\mathrm{op}} \coloneqq (g \circ_{\mathcal{C}} f)^{\mathrm{op}} : Z \longrightarrow X.
> $$

#### 例 1.11（对偶范畴的具体面貌）

  
1. 对偏序集 $(P, \le)$，其对偶范畴 $(P, \le)^{\mathrm{op}}$ 恰为反序偏序集 $(P, \ge)$；例如 $(\mathbb{R}, \le)^{\mathrm{op}} \cong (\mathbb{R}, \ge)$，而 $\omega^{\mathrm{op}}$ 呈现为无限递降链 $\cdots \to 3 \to 2 \to 1 \to 0$。
2. 对群 $G$，$(BG)^{\mathrm{op}}$ 是单对象范畴，其乘法反转：$g \cdot^{\mathrm{op}} h = h \cdot g$，即**反群** $G^{\mathrm{op}}$ 的去环化 $B(G^{\mathrm{op}})$（它用于把群的右作用统一为反群的左作用）。
3. 对矩阵范畴 $\mathbf{Mat}_R$，$\mathbf{Mat}_R^{\mathrm{op}}$ 中从 $m$ 到 $n$ 的态射恰为 $m \times n$ 矩阵；这意味着当初定义 $\mathbf{Mat}_R$ 时究竟采用左乘列向量还是右乘行向量，在范畴意义下仅仅是取对偶之别。

> **注 1.12（对偶原理与适用边界）**：
  由于范畴公理在“反转一切箭头、交换源与目标、反转复合顺序”的操作下完全自对偶，且显然有 $(\mathcal{C}^{\mathrm{op}})^{\mathrm{op}} = \mathcal{C}$，我们得到**对偶原理（Principle of Duality）**：*任何仅从范畴公理推导出、对一切范畴 $\mathcal{C}$ 成立的定理（或定义），将其陈述与证明中的所有箭头与复合方向反转后，得到的对偶命题（或对偶概念）也自动对一切范畴成立。*
  这为范畴论带来了“买一送一”的效率倍增器：积与余积、单态射与满态射、极限与余极限、单子与余单子皆成对出现（而没有“余余单子”，因为反转两次便回到了原点）。但须谨记：**对偶原理只适用于关于一般范畴 $\mathcal{C}$ 的命题，绝不能套用于某个特定具体范畴！** 例如 $\mathbf{Set}$ 与 $\mathbf{Set}^{\mathrm{op}}$ 具有截然不同的性质（在 $\mathbf{Set}$ 中空集没有入箭头却有唯一出箭头，而在 $\mathbf{Set}^{\mathrm{op}}$ 中恰好相反）。

## 1.4 同构、群胚与单满态射的精细谱系

在范畴论中，既然不窥探对象的内部元素，我们又如何判断两个对象“本质相同”，以及如何抽象集合论中的“单射（子空间）”与“满射（商空间）”？答案是完全通过态射的方程与交换图来刻画。

### 1.4.1 同构、群胚与同构的可表刻画

> [!NOTE] 定义 1.13（同构与群胚）
> 1. 范畴 $\mathcal{C}$ 中的态射 $f : X \to Y$ 称为**同构（isomorphism）**，若存在态射 $g : Y \to X$ 使得
>
> $$
> g \circ f = \mathrm{id}_X \qquad \text{且} \qquad f \circ g = \mathrm{id}_Y.
> $$
>
>     此时称 $g$ 为 $f$ 的**逆（inverse）**，称 $X$ 与 $Y$ **同构**，记作 $X \cong Y$。定义域与余域相同的态射称为**自同态（endomorphism）**，可逆的自同态称为**自同构（automorphism）**。
> 2. 每条态射都是同构的范畴称为**群胚（groupoid）**。例如：群的去环化 $BG$（单对象群胚）、等价关系（瘦群胚）、拓扑空间 $X$ 的**基本群胚** $\Pi_1 X$（对象为 $X$ 的点，态射为保端点的道路同伦类）。
> 3. 任意范畴 $\mathcal{C}$ 中保留全部对象、仅保留所有同构态射构成的子范畴，称为 $\mathcal{C}$ 的**核（core）**或**极大子群胚（maximal subgroupoid）**。例如预序集的核恰为其诱导的等价关系，而 $\mathbf{FinSet}$ 的核是有限集与双射构成的群胚。

> [!IMPORTANT] 命题 1.14（逆的唯一性与左右逆重合）
> 设 $f : X \to Y$ 为范畴 $\mathcal{C}$ 中的态射。若存在 $g, h : Y \to X$ 使得 $g \circ f = \mathrm{id}_X$ 且 $f \circ h = \mathrm{id}_Y$，则 $g = h$，从而 $f$ 是同构。特别地，同构的逆若存在必唯一，记作 $f^{-1}$。

**证明.** 利用单位律与结合律直接计算：
  
$$
g = g \circ \mathrm{id}_Y = g \circ (f \circ h) = (g \circ f) \circ h = \mathrm{id}_X \circ h = h.
$$

  因此 $g = h$ 同时满足 $g \circ f = \mathrm{id}_X$ 与 $f \circ g = \mathrm{id}_Y$，故 $f$ 是同构。若 $g, g'$ 都是 $f$ 的双边逆，取 $h = g'$ 即得 $g = g'$。 $\blacksquare$

作为对偶原理的首次应用，任何局部小范畴中的同构都可以完全通过它在 $\mathbf{Set}$ 中诱导的态射集双射来判定（这正是第 4 章米田引理的先声）。

> [!IMPORTANT] 引理 1.15（同构的可表刻画）
> 设 $f : X \to Y$ 为局部小范畴 $\mathcal{C}$ 中的态射，则以下三个条件等价：
>
> 1. $f : X \to Y$ 是 $\mathcal{C}$ 中的同构；
> 2. 对任意对象 $C \in \mathcal{C}$，后复合映射 $f_* : \mathcal{C}(C, X) \to \mathcal{C}(C, Y),\; h \mapsto f \circ h$ 均为双射；
> 3. 对任意对象 $C \in \mathcal{C}$，前复合映射 $f^* : \mathcal{C}(Y, C) \to \mathcal{C}(X, C),\; k \mapsto k \circ f$ 均为双射。

**证明.** 我们先证 (i) $\Leftrightarrow$ (ii)，再由对偶原理推出 (i) $\Leftrightarrow$ (iii)。

  (i) $\Rightarrow$ (ii)：设 $g : Y \to X$ 是 $f$ 的逆。对任意 $C \in \mathcal{C}$，考虑后复合映射 $g_* : \mathcal{C}(C, Y) \to \mathcal{C}(C, X)$。对任意 $h \in \mathcal{C}(C, X)$ 和 $k \in \mathcal{C}(C, Y)$，由结合律与单位律有
  
$$
\begin{aligned}
(g_* \circ f_*)(h) &= g \circ (f \circ h) = (g \circ f) \circ h = \mathrm{id}_X \circ h = h, \\
    (f_* \circ g_*)(k) &= f \circ (g \circ k) = (f \circ g) \circ k = \mathrm{id}_Y \circ k = k.
\end{aligned}
$$

  故 $f_*$ 与 $g_*$ 互为逆映射，从而 $f_*$ 是双射。

  (ii) $\Rightarrow$ (i)：取特殊测试对象 $C = Y$。因为 $f_* : \mathcal{C}(Y, X) \to \mathcal{C}(Y, Y)$ 是满射，存在 $g \in \mathcal{C}(Y, X)$ 使得 $f_*(g) = \mathrm{id}_Y$，即 $f \circ g = \mathrm{id}_Y$。再取测试对象 $C = X$，计算 $f_* : \mathcal{C}(X, X) \to \mathcal{C}(X, Y)$ 在 $g \circ f$ 与 $\mathrm{id}_X$ 处的像：
  
$$
f_*(g \circ f) = f \circ (g \circ f) = (f \circ g) \circ f = \mathrm{id}_Y \circ f = f = f \circ \mathrm{id}_X = f_*(\mathrm{id}_X).
$$

  由于 $f_*$ 是单射，立得 $g \circ f = \mathrm{id}_X$。于是 $f$ 是同构（以 $g$ 为逆）。

  (i) $\Leftrightarrow$ (iii)：由于 (i) $\Leftrightarrow$ (ii) 对*任意*局部小范畴成立，将其应用于对偶范畴 $\mathcal{C}^{\mathrm{op}}$。注意到同构定义显然自对偶（$f^{\mathrm{op}} : Y \to X$ 在 $\mathcal{C}^{\mathrm{op}}$ 中是同构 $\iff f : X \to Y$ 在 $\mathcal{C}$ 中是同构），而在 $\mathcal{C}^{\mathrm{op}}$ 中与 $f^{\mathrm{op}}$ 后复合，即
  
$$
(f^{\mathrm{op}})_* : \mathcal{C}^{\mathrm{op}}(C, Y) \longrightarrow \mathcal{C}^{\mathrm{op}}(C, X), \qquad k^{\mathrm{op}} \longmapsto f^{\mathrm{op}} \circ_{\mathcal{C}^{\mathrm{op}}} k^{\mathrm{op}} = (k \circ_{\mathcal{C}} f)^{\mathrm{op}},
$$

  翻译回 $\mathcal{C}$ 中恰好就是前复合映射 $f^* : \mathcal{C}(Y, C) \to \mathcal{C}(X, C)$！因此 $\mathcal{C}^{\mathrm{op}}$ 中的 (i) $\Leftrightarrow$ (ii) 精确等价于 $\mathcal{C}$ 中的 (i) $\Leftrightarrow$ (iii)。 $\blacksquare$

### 1.4.2 单态射、满态射与分裂单满态射

将引理 1.15 中的“双射”放宽为“单射”，便自然引出单态射与满态射的对偶定义。

> [!NOTE] 定义 1.16（单态射、满态射与分裂单/满态射）
> 设 $f : X \to Y$ 为范畴 $\mathcal{C}$ 中的态射。
>
> 1. 称 $f$ 为**单态射（monomorphism / mono）**（常记 $f : X \hookrightarrow Y$ 或 $X \rightarrowtail Y$），若对任意对象 $W$ 及并行态射 $h, k : W \rightrightarrows X$，凡 $f \circ h = f \circ k$ 必蕴含 $h = k$（即 $f$ 可**左消去**，等价于对一切 $W$，后复合 $f_* : \mathcal{C}(W, X) \to \mathcal{C}(W, Y)$ 是单射）。
> 2. 对偶地，称 $f$ 为**满态射（epimorphism / epi）**（常记 $f : X \twoheadrightarrow Y$），若对任意对象 $Z$ 及并行态射 $h, k : Y \rightrightarrows Z$，凡 $h \circ f = k \circ f$ 必蕴含 $h = k$（即 $f$ 可**右消去**，等价于对一切 $Z$，前复合 $f^* : \mathcal{C}(Y, Z) \to \mathcal{C}(X, Z)$ 是单射）。
> 3. 若存在**左逆（收缩 / retraction）** $r : Y \to X$ 使得 $r \circ f = \mathrm{id}_X$，称 $f$ 为**分裂单态射（split monomorphism）**（亦称 $r$ 的**截面 / section**），称 $X$ 是 $Y$ 的**收缩核（retract）**。
> 4. 对偶地，若存在**右逆（截面 / section）** $s : Y \to X$ 使得 $f \circ s = \mathrm{id}_Y$，称 $f$ 为**分裂满态射（split epimorphism）**（此时 $s$ 为分裂单态射，且 $Y$ 是 $X$ 的收缩核）。

单态射（$fh = fk \Rightarrow h = k$）与满态射（$hf = kf \Rightarrow h = k$）的测试图分别如下：

```mermaid
flowchart LR
    n0_0["W"]
    n0_1["X"]
    n0_2["Y"]
    n0_0 -->|"h"| n0_1
    n0_0 -->|"k"| n0_1
    n0_1 -->|"f"| n0_2
```

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["Y"]
    n0_2["Z"]
    n0_0 -->|"f"| n0_1
    n0_1 -->|"h"| n0_2
    n0_1 -->|"k"| n0_2
```

> [!IMPORTANT] 命题 1.17（单满态射的基本性质）
> 在任意范畴 $\mathcal{C}$ 中：
>
> 1. 同构 $\Longrightarrow$ 分裂单态射 $\Longrightarrow$ 单态射；对偶地，同构 $\Longrightarrow$ 分裂满态射 $\Longrightarrow$ 满态射。
> 2. 单态射之复合仍为单态射；若 $g \circ f$ 是单态射，则 $f$ 必为单态射。对偶地，满态射之复合仍为满态射；若 $g \circ f$ 是满态射，则 $g$ 必为满态射。
> 3. **单 + 分裂满 $\Longrightarrow$ 同构**；对偶地，**满 + 分裂单 $\Longrightarrow$ 同构**。

**证明.** 依据对偶原理，只需证明前半部分，后半部分立即由对偶获得。
  
1. 若 $f : X \to Y$ 是分裂单态射，取左逆 $r : Y \to X$ 使 $r \circ f = \mathrm{id}_X$。若 $f \circ h = f \circ k$，两端左复合 $r$ 得 $h = \mathrm{id}_X \circ h = (r \circ f) \circ h = r \circ (f \circ h) = r \circ (f \circ k) = (r \circ f) \circ k = k$，故 $f$ 是单态射。
2. 设 $f : X \to Y$ 与 $g : Y \to Z$ 为单态射，若 $(g \circ f) \circ h = (g \circ f) \circ k$，则 $g \circ (f \circ h) = g \circ (f \circ k)$；由 $g$ 单得 $f \circ h = f \circ k$，再由 $f$ 单得 $h = k$。若 $g \circ f$ 是单态射且 $f \circ h = f \circ k$，两端左复合 $g$ 得 $(g \circ f) \circ h = (g \circ f) \circ k$，于是 $h = k$，故 $f$ 是单态射。
3. 设 $f : X \to Y$ 同时是单态射与分裂满态射，取右逆 $s : Y \to X$ 满足 $f \circ s = \mathrm{id}_Y$。计算得
    
$$
f \circ (s \circ f) = (f \circ s) \circ f = \mathrm{id}_Y \circ f = f = f \circ \mathrm{id}_X.
$$

    因 $f$ 是单态射，左消去 $f$ 立得 $s \circ f = \mathrm{id}_X$。结合 $f \circ s = \mathrm{id}_Y$，可知 $f$ 是同构！\qedhere $\blacksquare$

#### 例 1.18（不同数学世界中的同构、单态射与满态射）

  
- **在 $\mathbf{Set}$ 中**：单态射即单射（用单点集 $W = \{*\}$ 测试即得），满态射即满射，同构即双射。非空定义域上的单射皆分裂。更为深刻的是：**选择公理（Axiom of Choice）等价于“$\mathbf{Set}$ 中每个满态射都是分裂满态射”**！事实上，满射 $p : A \twoheadrightarrow I$ 编码了一族非空纤维 $\{p^{-1}(i)\}_{i \in I}$，其截面 $s : I \to A$ 恰好就是一个选择函数 $s(i) \in p^{-1}(i)$。
- **在 $\mathbf{Top}$ 中**：同构是*同胚*（逆也连续），单/满态射分别是单/满连续映射。半开区间卷成圆周的连续双射
    
$$
e : [0, 1) \longrightarrow S^1 = \{z \in \mathbb{C} \mid |z| = 1\}, \qquad t \longmapsto e^{2\pi i t}
$$

    既是单态射又是满态射，却**不是同构**（也不是分裂满态射：把圆周拉回 $[0,1)$ 必须“撕开”一个断点）。同样，圆周作为圆盘边界的嵌入 $m : S^1 \hookrightarrow D^2$ 是单态射，但由代数拓扑（Brouwer 无收缩定理）知不存在连续收缩 $r : D^2 \to S^1$，故 $m$ **不是分裂单态射**。
- **在 $\mathbf{Ring}$ 中（非满射的满态射）**：整数环到有理数域的包含映射 $\iota : \mathbb{Z} \hookrightarrow \mathbb{Q}$ 显然是单态射，而且**它还是 $\mathbf{Ring}$ 中的满态射**！证明如下：设 $h, k : \mathbb{Q} \rightrightarrows R$ 为环同态，满足 $h \circ \iota = k \circ \iota$（即对一切 $n \in \mathbb{Z}$ 有 $h(n) = k(n)$）。对任意非零整数 $q \in \mathbb{Z} \setminus \{0\}$，因为环同态保乘法与单位元，$h(1/q)$ 必为 $h(q)$ 在 $R$ 中的逆元；而 $h(q) = k(q)$，由逆元唯一性必有 $h(1/q) = k(1/q)$。于是对任意有理数 $p/q \in \mathbb{Q}$，
    
$$
h(p/q) = h(p) \cdot h(1/q) = k(p) \cdot k(1/q) = k(p/q),
$$

    即 $h = k$！然而 $\iota : \mathbb{Z} \hookrightarrow \mathbb{Q}$ 既非满射，更非同构（因为 $\mathbb{Q} \to \mathbb{Z}$ 甚至不存在环同态：$1/2$ 的像在 $\mathbb{Z}$ 中无法满足 $2x = 1$）。
- **在预序集 $(P, \lesssim)$ 中**：由于任意两点间至多一条箭头，**每一条态射同时都是单态射与满态射**，但只有当 $x \lesssim y$ 且 $y \lesssim x$ 时它才是同构！

  
  
  
**表 1.2：各大核心范畴中“同构、单态射、满态射与分裂性”的对照谱系**

  

| **范畴** | **同构** | **单态射** | **满态射** | **所有单/满皆分裂？** |
| --- | --- | --- | --- | --- |
| $\mathbf{Set}$ | 双射 | 单射 | 满射 | 单（非空源）是；满 $\iff$ 选择公理 |
| $\mathbf{FdVect}_k$ | 双射线性映射 | 单射线性映射 | 满射线性映射 | 均是（可补子空间/选基） |
| $\mathbf{Grp}$ | 群同构 | 单同态 | 满同态 | 否（如 $\mathbb{Z} \hookrightarrow \mathbb{R}$ 非分裂单） |
| $\mathbf{Ring}$ | 环同构 | 单环同态 | 严格宽于满射 | 否（$\mathbb{Z} \hookrightarrow \mathbb{Q}$ 既单且满但非同构） |
| $\mathbf{Top}$ | 同胚 | 单连续映射 | 满连续映射 | 否（$S^1 \hookrightarrow D^2$ 非分裂单） |
| $\mathbf{Pos}$ | 序同构 | 单射保序映射 | 满射保序映射 | 否（偏序嵌入未必有保序收缩） |
| 单个偏序 $(P,\le)$ | 仅恒等（$x=y$） | 全体态射 | 全体态射 | 仅恒等分裂 |

> [!WARNING] 两大经典思维陷阱
> 1. **单边逆不自动推出双边逆**：考虑投影 $f : \mathbb{R}^2 \to \mathbb{R},\; (x,y) \mapsto x$ 与嵌入 $g : \mathbb{R} \to \mathbb{R}^2,\; x \mapsto (x,0)$。尽管 $f \circ g = \mathrm{id}_{\mathbb{R}}$，但 $(g \circ f)(x,y) = (x,0) \neq \mathrm{id}_{\mathbb{R}^2}(x,y)$。因此检验同构必须分别验证两个方向。
> 2. **“单态射 + 满态射”不蕴含“同构”**：集合论给我们留下了“单射 + 满射 $\Rightarrow$ 双射”的肌肉记忆，那其实是 $\mathbf{Set}$ 中单满态射皆分裂的副产品（命题 1.17(3)）。在 $\mathbf{Top}$（$[0,1) \to S^1$）、$\mathbf{Ring}$（$\mathbb{Z} \hookrightarrow \mathbb{Q}$）与 $\mathbf{Mon}$（$\mathbb{N} \hookrightarrow \mathbb{Z}$，见习题 1.3）中，既单又满却非同构的态射比比皆是！

## 1.5 代码与类型镜像：Hask、纯函数与幺半群

在编程语言的世界里，类型是对象，纯函数是态射。为什么强静态类型系统在范畴论下如此自然？因为复合 $g \circ f$ 要求 $f$ 的余域严格匹配 $g$ 的定义域——**类型本质上是关于可复合性的静态契约**。

——

#### 代码与类型镜像：Haskell 与 TypeScript 中的范畴基本构件

在纯函数式语言 Haskell 中，对象为类型，态射为纯函数，构成范畴 $\mathbf{Hask}$。其中恒等态射 `id` 是多态函数——正如罗马数字没有 $0$ 仍可造桥修路却难建代数，`id` 正是函数代数中不可或缺的“零”。三个最基础的类型直接对应集合论与逻辑的基石：
  
- 空类型 `Void`（TypeScript 中的 `never`）：无任何值，对应空集 $\emptyset$ 与逻辑中的假命题 $\bot$；存在唯一的多态函数 `absurd :: Void -> a`（对应拉丁格言 *ex falso sequitur quodlibet*，假能推万事）。
- 单元类型 `()`（TypeScript 中可建模为 `type Unit = readonly []`）：仅有唯一值 `()`，对应单点集 $1$。任何函数 `() -> a` 恰好从 $a$ 中选出一个元素（如 `f44 :: () -> Integer`）——这就是**用态射彻底消灭“内部元素”的第一步**！
- 布尔类型 `Bool`：含 `True` 与 `False` 两值；以它为余域的函数称为谓词。

```haskell
-- 恒等、复合、基础类型与幺半群类型类
import Data.Void (Void, absurd)
id' :: a -> a
id' x = x
compose' :: (b -> c) -> (a -> b) -> (a -> c)
compose' g f = \x -> g (f x)     -- 等价于标准库中的 (.)
-- 用来自单元类型 () 的态射替代集合中的“元素 44”
f44 :: () -> Integer
f44 () = 44
-- 从任意类型到单元类型的唯一态射（丢弃参数）
unit :: a -> ()
unit _ = ()
-- 幺半群的集合视角 vs 范畴视角（点自由 / point-free 等式 mappend = (++)）
class MyMonoid m where
  mempty'  :: m
  mappend' :: m -> m -> m        -- 右结合等价于 m -> (m -> m): 把元素映为自态射！
instance MyMonoid String where
  mempty'  = ""
  mappend' = (++)                -- 态射级等式（point-free），比逐点定义更具范畴普遍性
```

  在工程语言 TypeScript 中，上述结构同样清晰可运行（为确保与数学一致，须限定于无副作用的纯函数子集）：

```typescript
// TypeScript 镜像: 恒等、复合、never (Void)、Unit 以及幺半群接口
export const id = <A>(x: A): A => x;
export const compose =
  <A, B, C>(g: (b: B) => C, f: (a: A) => B): ((a: A) => C) =>
  (a: A) => g(f(a));
// 空类型 never 与爆炸原理 absurd; 单元类型 Unit 与全局元素
export const absurd = <A>(x: never): A => x;
export type Unit = readonly [];
export const UNIT: Unit = [] as const;
export const unit = <A>(_a: A): Unit => UNIT;
export const elem44 = (_u: Unit): number => 44;
// 幺半群及其向“单对象范畴自态射 (a -> a)”的转化（加法器视角）
export interface Monoid<M> {
  readonly empty: M;
  readonly append: (x: M, y: M) => M;
}
export const sumMonoid: Monoid<number> = {
  empty: 0,
  append: (x, y) => x + y,
};
// 将幺半群元素 m 映射为自态射 (y => append(m, y))，即 BM 中的箭头
export const asEndomorphism =
  <M>(mon: Monoid<M>) => (m: M): ((y: M) => M) => (y) => mon.append(m, y);
```

  **理论严谨性注记（$\mathbf{Hask}$ 真的是 $\mathbf{Set}$ 吗？）**：数学函数直接给出答案，而程序函数必须经计算求值，受限于停机问题，递归可能永不终止。因此语义学为每个 Haskell 类型都额外附加了表示“发散/运行时错误”的底值 $\bot$（写作 `undefined`），这使得严格意义下的 $\mathbf{Hask}$ 存在若干病态细节（例如 `seq` 破坏部分范畴律）。但在绝大多数工程与理论推理中，Danielsson 等人的经典论文 *Fast and Loose Reasoning is Morally Correct* 证明了：在忽略发散与底值的全函数子集上，将 $\mathbf{Hask}$ 视作良态的 $\mathbf{Set}$ 进行等式推理是“道义上完全正确”的。

——

> [!NOTE] 多维视角贯通：理解“范畴”的四把钥匙
> - **历史与概念演进视角**：从自然变换倒推出函子、再倒推出范畴的因果链条，揭示了“群即单对象群胚”的本质，并提醒我们对象不必是集合、态射不必是函数。
> - **现代结构代数视角**：矩阵范畴 $\mathbf{Mat}_R$、同伦范畴 $\mathbf{Htpy}$、切片范畴与极大子群胚展示了抽象范畴的广度，而**引理 1.15** 提前点明了“用态射集表出概念”的米田哲学。
> - **具体原型与直觉视角**：价格预序、凸函数反例、圆盘与圆周收缩、马尔可夫半群等鲜活实例，将范畴提炼为“关系、运算、结构空间”三大原型，并厘清了分裂单满态射与普通单满态射之间的微妙鸿沟。
> - **计算与类型系统视角**：类型充当可复合性的静态契约，纯函数对应指称语义，点自由（point-free）等式对应态射方程，而全局元素 `() -> a` 则铺平了通往“无元素思维”的第一座桥。

## 本章习题

1. **1.1** **[基础]**
    (a) 完整验证定义 1.9 中积范畴 $\mathcal{A} \times \mathcal{B}$ 的复合与恒等态射满足结合律与单位律。
    (b) 证明：在任意预序集（作为瘦范畴）中，*每一个*图都是交换图。
2. **1.2** **[基础]**
    (a) 证明任意范畴 $\mathcal{C}$ 中的全体同构态射对复合封闭，且包含所有恒等态射，从而构成 $\mathcal{C}$ 的极大子群胚（核）。
    (b) 在第 1.1 节的误区盒中，我们看到 $\mathbb{R}$ 上的凸函数对复合不封闭。尝试给凸函数增加一个简单条件（例如单调性），使其对复合封闭并真正构成一个范畴。
3. **1.3** **[进阶]**
    在幺半群范畴 $\mathbf{Mon}$ 中（以加法作运算、$0$ 作单位元），证明自然数到整数的包含同态 $\iota : (\mathbb{N}, +, 0) \hookrightarrow (\mathbb{Z}, +, 0)$ 既是单态射又是满态射（提示：设 $h, k : \mathbb{Z} \rightrightarrows M$ 满足 $h|_{\mathbb{N}} = k|_{\mathbb{N}}$，对任意 $n \in \mathbb{N}$ 考察 $h(-n) \cdot h(n) = e_M$，利用逆元唯一性证 $h(-n) = k(-n)$），并说明为何它不是同构。
4. **1.4** **[进阶]**
    (a) 证明：局部小范畴 $\mathcal{C}$ 中的态射 $f : X \to Y$ 是分裂满态射，当且仅当对一切对象 $C \in \mathcal{C}$，后复合映射 $f_* : \mathcal{C}(C, X) \to \mathcal{C}(C, Y)$ 均为满射。
    (b) 运用对偶原理，陈述并推导出分裂单态射关于前复合映射 $f^*$ 的等价刻画。
5. **1.5** **[挑战]**
    称范畴 $\mathcal{C}$ 各态射集上的一族等价关系 $\sim$ 为**同余（congruence）**，若它被前后复合保持：每当 $f \sim g : X \to Y$ 时，对任意 $k : W \to X$ 与 $h : Y \to Z$ 均有 $h f k \sim h g k$。
    (a) 构造商范畴 $\mathcal{C}/{\sim}$（对象同 $\mathcal{C}$，态射为 $\sim$-等价类）并验证其满足范畴公理。
    (b) 证明 $\mathbf{Top}$ 中的同伦关系是同余，由此得到同伦范畴 $\mathbf{Htpy}$；在纯拓扑学意义下，$\mathbf{Htpy}$ 中的同构意味着什么？
    (c) 验证切片范畴满足对偶关系：$\mathcal{C}/c \cong (c/\mathcal{C}^{\mathrm{op}})^{\mathrm{op}}$。
6. **1.6** **[编程]**
    (a) 在理想化的 $\mathbf{Hask}$（忽略 $\bot$）中，以 `Void`、`()`、`Bool` 为对象、全体纯函数为态射，数出每对对象之间分别有多少条态射，画出完整的有向图并给每条箭头命名。
    (b) 证明布尔集合 $\{\mathrm{True}, \mathrm{False}\}$ 在逻辑与 `&&` 及逻辑或 `||` 下分别构成两个幺半群；并在 Haskell 或 TypeScript 中实现 $(\mathrm{Bool}, \land, \mathrm{True})$ 与模 $3$ 加法群 $(\mathbb{Z}/3\mathbb{Z}, +, 0)$ 作为单对象范畴的态射复合表，编写属性测试验证结合律与单位律。
