# 第 1 章 朴素集合、映射、关系与商集

> [!TIP] 数学对象的打包与粘合
> 几乎所有现代数学结构——群、拓扑空间、向量空间乃至流形——在剥去额外运算后，底层都是一个**集合**配上若干**映射**或**关系**。初学者常把函数仅理解为“解析表达式”，却忽视了集合运算在像、逆像与商集下的精确代数规律。本章用朴素集合语言建立三项核心直觉：(1) 逆像完美保持交、并、补，而像未必保持交与补；(2) **等价关系**把“视为相同”的元素打包成等价类，从而产生**商集**（粘合空间）；(3) **偏序**刻画大小、包含与整除等不可总比较的层级结构。严格的公理集合论与选择公理见卷二·第 1 章与卷三·第 1 章。

## 1.1 集合运算、笛卡尔积与幂集

用 $x \in A$ 表示元素 $x$ 属于集合 $A$，空集记为 $\emptyset$。若 $x \in A \implies x \in B$，称 $A$ 是 $B$ 的子集（$A \subseteq B$）；集合相等 $A = B$ 的标准证明模板是双向包含：$A \subseteq B$ 且 $B \subseteq A$。

> [!NOTE] 定义 1.1（集合基本运算与 De Morgan 律）
> 设全集 $U$ 含有子集 $A, B$。定义并集 $A \cup B \coloneqq \{x \mid x \in A \text{ 或 } x \in B\}$、交集 $A \cap B \coloneqq \{x \mid x \in A \text{ 且 } x \in B\}$、差集 $A \setminus B \coloneqq \{x \in A \mid x \notin B\}$、对称差 $A \triangle B \coloneqq (A \setminus B) \cup (B \setminus A)$、补集 $A^c \coloneqq U \setminus A$、**笛卡尔积** $A \times B \coloneqq \{(a, b) \mid a \in A, b \in B\}$ 以及**幂集** $\mathcal{P}(A) \coloneqq \{S \mid S \subseteq A\}$。

通过逐元素逻辑验证立得 **De Morgan 律**：$(A \cup B)^c = A^c \cap B^c$、$(A \cap B)^c = A^c \cup B^c$，以及分配律 $A \cap (B \cup C) = (A \cap B) \cup (A \cap C)$。对于有限集 $|A| = n$，每个元素有“选或不选”两种独立决定，故 $|\mathcal{P}(A)| = 2^n$。对称差使 $\mathcal{P}(U)$ 构成以 $\emptyset$ 为零元、每个元素满足 $A \triangle A = \emptyset$ 的阿贝尔群（见卷四·第 2 章）。

## 1.2 映射、单满双射与像/逆像代数

> [!NOTE] 定义 1.2（映射、复合与单/满/双射）
> 映射（函数）$f : X \to Y$ 是指派法则，将每个定义域元素 $x \in X$ 唯一对应到陪域元素 $f(x) \in Y$（形式上可定义为其图像子集 $\Gamma_f \subseteq X \times Y$）。若 $f : X \to Y$、$g : Y \to Z$，复合 $(g \circ f)(x) \coloneqq g(f(x))$ 满足结合律。称 $f$ 为：
>
> 1. **单射**（injective）：$f(x_1) = f(x_2) \implies x_1 = x_2$（不同输入有不同输出）；
> 2. **满射**（surjective）：对一切 $y \in Y$ 存在 $x \in X$ 使 $f(x) = y$（陪域被完全覆盖）；
> 3. **双射**（bijective）：既单又满。

> [!IMPORTANT] 命题 1.3（双射等价于存在双边逆）
> 设 $f : X \to Y$。则 $f$ 为双射当且仅当存在唯一映射 $g : Y \to X$ 满足 $g \circ f = \operatorname{id}_X$ 且 $f \circ g = \operatorname{id}_Y$。更细地，设 $X \neq \emptyset$，则 $f$ 单射等价于存在左逆 $g \circ f = \operatorname{id}_X$；$f$ 满射等价于存在右逆 $f \circ h = \operatorname{id}_Y$（一般无穷集需选择公理）。

**证明.** 若 $f$ 双射，则对每个 $y \in Y$ 存在唯一 $x \in X$ 使 $f(x) = y$，令 $g(y) \coloneqq x$ 即得双边逆；若另有 $g'$ 为双边逆，则 $g' = g' \circ (f \circ g) = (g' \circ f) \circ g = g$，故唯一。反之若存在双边逆 $g$，则 $f(x_1) = f(x_2) \implies x_1 = g(f(x_1)) = g(f(x_2)) = x_2$（单射），且对任意 $y \in Y$ 有 $f(g(y)) = y$（满射）。 $\blacksquare$

> [!IMPORTANT] 命题 1.4（像与逆像的代数性质）
> 设 $f : X \to Y$，$A, A_1, A_2 \subseteq X$，$B, B_1, B_2 \subseteq Y$。定义像 $f(A) \coloneqq \{f(x) \mid x \in A\}$ 与逆像 $f^{-1}(B) \coloneqq \{x \in X \mid f(x) \in B\}$（不要求 $f$ 可逆）。则：
>
> 1. **逆像保持一切布尔运算**：$f^{-1}(B_1 \cup B_2) = f^{-1}(B_1) \cup f^{-1}(B_2)$，$f^{-1}(B_1 \cap B_2) = f^{-1}(B_1) \cap f^{-1}(B_2)$，$f^{-1}(B^c) = \bigl(f^{-1}(B)\bigr)^c$。
> 2. **像仅保持并集，对交集仅有单向包含**：$f(A_1 \cup A_2) = f(A_1) \cup f(A_2)$，$f(A_1 \cap A_2) \subseteq f(A_1) \cap f(A_2)$（当 $f$ 为单射时取等）。
> 3. **伴随关系（Galois 连接）**：$f(A) \subseteq B \iff A \subseteq f^{-1}(B)$；特别有 $A \subseteq f^{-1}(f(A))$ 与 $f(f^{-1}(B)) \subseteq B$。

**证明.** 全部断言只需逐元素翻译逻辑联结词。以 (1) 补集与 (2) 交集为例：$x \in f^{-1}(B^c) \iff f(x) \notin B \iff x \notin f^{-1}(B) \iff x \in (f^{-1}(B))^c$。对于 $y \in f(A_1 \cap A_2)$，存在 $x \in A_1 \cap A_2$ 使 $f(x) = y$，故 $y \in f(A_1)$ 且 $y \in f(A_2)$；反之若 $y = f(a_1) = f(a_2)$（$a_1 \in A_1, a_2 \in A_2$），仅当 $f$ 单射时才能强制 $a_1 = a_2 \in A_1 \cap A_2$。对 (3)，$f(A) \subseteq B \iff (\forall a \in A,\; f(a) \in B) \iff A \subseteq f^{-1}(B)$。（这一关系正是卷一·第 6 章伴随函子的最简原型。） $\blacksquare$

> [!WARNING] 混淆“逆像”与“反函数”，以及误写 $f(A_1 \cap A_2) = f(A_1) \cap f(A_2)$
> 取常映射 $f(x) = x^2 : {\mathbb{R}} \to {\mathbb{R}}$，$A_1 = \{-1\}$，$A_2 = \{1\}$：则 $f(A_1 \cap A_2) = f(\emptyset) = \emptyset$，而 $f(A_1) \cap f(A_2) = \{1\} \neq \emptyset$。同样 $f^{-1}(\{1\}) = \{-1, 1\}$ 并非单点，所以书写 $f^{-1}(B)$ 不代表 $f$ 可逆。

## 1.3 等价关系、商集与偏序

> [!NOTE] 定义 1.5（等价关系、划分与商集）
> 集合 $X$ 上的二元关系 $\sim$（子集 $R \subseteq X \times X$）称为**等价关系**，若对一切 $x, y, z \in X$ 满足：**自反性**（$x \sim x$）、**对称性**（$x \sim y \implies y \sim x$）与**传递性**（$x \sim y$ 且 $y \sim z \implies x \sim z$）。元素 $x$ 的等价类记为 $[x] \coloneqq \{y \in X \mid y \sim x\}$，全体等价类构成的集合称为**商集** $X/\!\sim \;\coloneqq \{[x] \mid x \in X\}$，自然投影记作 $\pi : X \to X/\!\sim,\; x \mapsto [x]$。

> [!IMPORTANT] 定理 1.6（等价关系与划分的一一对应，以及商集泛性质）
> 1. $X$ 上的等价关系与 $X$ 的**划分**（两两不交、并集为 $X$ 的非空子集族）一一对应。
> 2. **商集泛性质**：映射 $f : X \to Y$ 满足“$x_1 \sim x_2 \implies f(x_1) = f(x_2)$”（即在等价类上良定义），当且仅当存在唯一映射 $\bar{f} : X/\!\sim \to Y$ 使 $\bar{f} \circ \pi = f$（即 $\bar{f}([x]) = f(x)$）。

**证明.** (1) 由自反性知 $x \in [x]$，故等价类非空且覆盖 $X$。若 $[x] \cap [y] \neq \emptyset$，取公共元 $z \in [x] \cap [y]$；对任意 $w \in [x]$，由 $w \sim x$、$x \sim z$、$z \sim y$ 及传递性得 $w \sim y$，即 $[x] \subseteq [y]$；对称地 $[y] \subseteq [x]$，故相交等价类必完全重合。反之给定划分 $\mathcal{P}$，定义 $x \sim_{\mathcal{P}} y$ 当且仅当 $x, y$ 落入同一分块，易验为等价关系且两构造互逆。

  (2) 若 $x_1 \sim x_2 \implies f(x_1) = f(x_2)$，则令 $\bar{f}([x]) \coloneqq f(x)$ 不依赖代表元选取，故良定义且 $\bar{f}\circ\pi = f$；唯一性由 $\pi$ 满射立得。反向由 $[x_1] = [x_2] \implies f(x_1) = \bar{f}([x_1]) = \bar{f}([x_2]) = f(x_2)$ 即证。 $\blacksquare$

 **经典实例**：将 ${\mathbb{Z}}$ 按“差为 $m$ 的倍数”黏合得剩余类环 ${\mathbb{Z}}/m{\mathbb{Z}}$（第 4 章）；将 $[0, 1]$ 的两端点 $0 \sim 1$ 黏合得圆周 $S^1$（卷五·第 9 章）；将非零整数对 $(a, b) \in {\mathbb{Z}} \times ({\mathbb{Z}}\setminus\{0\})$ 按 $ad = bc$ 黏合即构造出有理数 ${\mathbb{Q}}$。

另一类基础关系是**偏序**（poset）：满足自反性、**反对称性**（$x \le y$ 且 $y \le x \implies x = y$）与传递性的二元关系 $\le$。典型例子有 $(\mathcal{P}(X), \subseteq)$ 与正整数整除序 $({\mathbb{N}}^+, \mid)$。注意区分**极大元**（无严格更大的元素）与**最大元**（大于等于所有元素）；全序集（如 ${\mathbb{R}}$）中二者一致，但一般偏序集中极大元可以不唯一。

## 1.4 代码镜像：Python 集合、关系检验与商集分解

### Python：映射性质判定、等价类划分与像/逆像反例校验

下方纯 Python 脚本在有限集上验证三项结论：(A) 检验映射单射、满射与双射；(B) 自动核查二元关系（以模 $4$ 同余为例）是否满足自反、对称与传递性并输出商集划分；(C) 用代码直接构造 $f(A_1 \cap A_2) \subsetneq f(A_1) \cap f(A_2)$ 反例。

```python
def check_map(domain, codomain, f):
    images = [f(x) for x in domain]
    inj = len(set(images)) == len(domain)
    surj = set(images) == set(codomain)
    return inj, surj, inj and surj

def check_equiv_and_quotient(X, rel):
    refl = all(rel(x, x) for x in X)
    sym = all(rel(x, y) == rel(y, x) for x in X for y in X)
    trans = all(
        (not (rel(x, y) and rel(y, z))) or rel(x, z)
        for x in X for y in X for z in X
    )
    classes = []
    seen = set()
    for x in X:
        if x not in seen:
            cls = frozenset(y for y in X if rel(x, y))
            classes.append(sorted(cls))
            seen |= cls
    return refl and sym and trans, classes

if __name__ == "__main__":
    X = list(range(8))
    ok, qs = check_equiv_and_quotient(X, lambda a, b: (a - b) % 4 == 0)
    print("mod 4 equiv:", ok, "quotient:", qs)
    f = lambda x: x * x
    A1, A2 = {-1, 0}, {1, 2}
    print("f(A1 cap A2) =", {f(x) for x in A1 & A2},
          "vs f(A1) cap f(A2) =", {f(x) for x in A1} & {f(x) for x in A2})
    print("x -> (x+1)%4 bijective:", check_map(range(4), range(4), lambda x: (x + 1) % 4))
```

## 本章习题

1. **1.1** **[基础]**
    利用逐元素逻辑验证：对任意集合 $A, B, C$，恒有对称差结合律 $(A \triangle B) \triangle C = A \triangle (B \triangle C)$ 以及交对对称差的分配律 $A \cap (B \triangle C) = (A \cap B) \triangle (A \cap C)$。
2. **1.2** **[基础]**
    设 $f : X \to Y$、$g : Y \to Z$。证明：
    (a) 若 $g \circ f$ 为单射，则 $f$ 必为单射（并举反例说明 $g$ 不必为单射）；
    (b) 若 $g \circ f$ 为满射，则 $g$ 必为满射（并举反例说明 $f$ 不必为满射）。
3. **1.3** **[进阶]**
    设 $f : X \to Y$。证明以下三条命题两两等价：
    (a) $f$ 为单射；
    (b) 对一切子集 $A \subseteq X$ 皆有 $f^{-1}(f(A)) = A$；
    (c) 对一切子集 $A_1, A_2 \subseteq X$ 皆有 $f(A_1 \cap A_2) = f(A_1) \cap f(A_2)$。
4. **1.4** **[进阶]**
    在 ${\mathbb{Z}} \times ({\mathbb{Z}} \setminus \{0\})$ 上定义 $(a, b) \sim (c, d) \iff ad = bc$。验证 $\sim$ 为等价关系，说明为何要求 $b \neq 0$（若允许 $b = 0$ 则哪一条公理失效？），并用商集泛性质验证分数加法 $[(a, b)] + [(c, d)] \coloneqq [(ad + bc, bd)]$ 良定义。
5. **1.5** **[挑战]**
    （**有限集与无限集的基数初遇：Cantor 定理**）对任意非空集合 $X$，证明不存在从 $X$ 到其幂集 $\mathcal{P}(X)$ 的满射。（提示：假设 $f : X \to \mathcal{P}(X)$ 满射，考察对角集合 $D \coloneqq \{x \in X \mid x \notin f(x)\} \in \mathcal{P}(X)$，检查原像 $d \in X$ 满足 $f(d) = D$ 会推出何种矛盾。）由此说明 ${\mathbb{N}}$、$\mathcal{P}({\mathbb{N}})$、$\mathcal{P}(\mathcal{P}({\mathbb{N}}))$ 构成严格递增的无穷层级。
6. **1.6** **[编程]**
    编写 Python 脚本枚举 $X = \{1, 2, 3, 4, 5, 6\}$ 上的整除偏序 $(X, \mid)$，自动输出所有极大元、极小元、哈斯图（Hasse diagram）的直接覆盖边，并检验是否存在最大元与最小元；再对 $\{0, 1, 2\}$ 上的所有 $3^3 = 27$ 个自映射统计单射、满射与双射的个数。
