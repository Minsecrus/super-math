# 配套习题全解（第 1–14 章）

## 第 1 章

### 1.1

**(a) 对称差结合律 $(A \triangle B) \triangle C = A \triangle (B \triangle C)$。**
  先做一个小观察：对于任意两个集合 $P, Q$，“$x \in P \triangle Q$”的意思是“$x$ 刚好属于 $P, Q$ 中的**奇数个**（即 $1$ 个）”。

  现在任取一个元素 $x$，看它属于 $A, B, C$ 中多少个集合（记作 $m \in \{0, 1, 2, 3\}$）：

- 当 $m = 0$（三边都不在）：$x \notin A \triangle B$ 且 $x \notin C$，所以 $x \notin (A \triangle B) \triangle C$；
- 当 $m = 1$（只在其中一边）：要么只在 $A$ 或只在 $B$（此时 $x \in A \triangle B$ 且 $x \notin C$），要么只在 $C$（此时 $x \notin A \triangle B$ 且 $x \in C$），两种情形下都有 $x \in (A \triangle B) \triangle C$；
- 当 $m = 2$（在其中两边）：若在 $A, B$ 则 $x \notin A \triangle B$ 且 $x \notin C$；若在 $A, C$（或 $B, C$）则 $x \in A \triangle B$ 且 $x \in C$。两种情形下都有 $x \notin (A \triangle B) \triangle C$；
- 当 $m = 3$（三边都在）：$x \notin A \triangle B$ 但 $x \in C$，所以 $x \in (A \triangle B) \triangle C$。

  综上所述，$x \in (A \triangle B) \triangle C$ 当且仅当 $m$ 是奇数（$m \in \{1, 3\}$）。这个条件对 $A, B, C$ 完全对称，所以右边 $x \in A \triangle (B \triangle C)$ 也等价于“$m$ 是奇数”。两边装的是完全同一批元素，结合律得证。

  **(b) 分配律 $A \cap (B \triangle C) = (A \cap B) \triangle (A \cap C)$。**
  任取元素 $x$。如果 $x \notin A$，左边肯定不包含 $x$，右边两个交集 $A \cap B$ 与 $A \cap C$ 也都不包含 $x$，所以对称差里同样没有 $x$。如果 $x \in A$，那么：

$$
\begin{aligned}
x \in A \cap (B \triangle C)
    &\iff x \in B \triangle C \\
    &\iff x \text{ 恰好只属于 } B, C \text{ 之一} \\
    &\iff x \text{ 恰好只属于 } A \cap B,\; A \cap C \text{ 之一} \\
    &\iff x \in (A \cap B) \triangle (A \cap C).
\end{aligned}
$$

  两种情形都吻合，等式成立。

### 1.2

**(a) 若 $g \circ f$ 单射，则 $f$ 必单射。**
  任取 $x_1, x_2 \in X$ 满足 $f(x_1) = f(x_2)$。在等式两边同时作用 $g$，立刻得到 $g(f(x_1)) = g(f(x_2))$，即 $(g \circ f)(x_1) = (g \circ f)(x_2)$。因为已知 $g \circ f$ 是单射，所以只能有 $x_1 = x_2$。这就证明了 $f$ 是单射。

  *说明 $g$ 不必单射的反例*：取 $X = \{1\}$，$Y = \{1, 2\}$，$Z = \{0\}$。定义 $f(1) = 1$，$g(1) = g(2) = 0$。此时 $g \circ f : \{1\} \to \{0\}$ 只有一个输入，当然是单射；但 $g$ 把 $1$ 和 $2$ 都送到了 $0$，不是单射。

  **(b) 若 $g \circ f$ 满射，则 $g$ 必满射。**
  任取 $z \in Z$。因为 $g \circ f : X \to Z$ 是满射，存在 $x \in X$ 使 $(g \circ f)(x) = z$，也就是 $g(f(x)) = z$。只需把 $y \coloneqq f(x) \in Y$ 拿出来当原像，就满足 $g(y) = z$，所以 $g$ 是满射。

  *说明 $f$ 不必满射的反例*：取同一个例子 $X = \{1\}, Y = \{1, 2\}, Z = \{0\}$，$f(1) = 1$，$g(1) = g(2) = 0$。复合映射 $g \circ f$ 盖满了 $Z = \{0\}$（满射），但 $f$ 漏掉了 $Y$ 里的元素 $2$，不是满射。

### 1.3

按提示沿 $(a) \Rightarrow (b) \Rightarrow (c) \Rightarrow (a)$ 走一圈。

  **(a) $\Rightarrow$ (b)**：假设 $f$ 单射，任取 $A \subseteq X$。总有 $A \subseteq f^{-1}(f(A))$（若 $x \in A$，则 $f(x) \in f(A)$）。只需反过来证 $f^{-1}(f(A)) \subseteq A$：任取 $x \in f^{-1}(f(A))$，按定义 $f(x) \in f(A)$，这意味着存在 $a \in A$ 满足 $f(x) = f(a)$。因为 $f$ 是单射，被迫得到 $x = a \in A$。双向包含完成，$f^{-1}(f(A)) = A$。

  **(b) $\Rightarrow$ (c)**：假设对一切子集都有 $f^{-1}(f(A)) = A$，任取 $A_1, A_2 \subseteq X$。已知 $f(A_1 \cap A_2) \subseteq f(A_1) \cap f(A_2)$，只需证反向包含。任取 $y \in f(A_1) \cap f(A_2)$，则存在 $a_1 \in A_1$ 使 $f(a_1) = y$，也存在 $a_2 \in A_2$ 使 $f(a_2) = y$。注意到 $a_1 \in f^{-1}(\{y\}) = f^{-1}(f(\{a_2\})) = \{a_2\}$（最后一步用了 (b)），所以 $a_1 = a_2 \in A_1 \cap A_2$，从而 $y = f(a_1) \in f(A_1 \cap A_2)$。

  **(c) $\Rightarrow$ (a)**：设 $f(A_1 \cap A_2) = f(A_1) \cap f(A_2)$ 对所有子集成立。要证 $f$ 单射，设 $f(x_1) = f(x_2) \eqqcolon y$。取单元素集 $A_1 = \{x_1\}$ 与 $A_2 = \{x_2\}$，那么右边 $f(A_1) \cap f(A_2) = \{y\} \neq \emptyset$。由 (c) 知左边的 $f(\{x_1\} \cap \{x_2\})$ 也不能是空集，所以 $\{x_1\} \cap \{x_2\} \neq \emptyset$，只能是 $x_1 = x_2$。

### 1.4

**(a) 验证等价关系及分母非零的必要性。**
  对任意 $(a, b), (c, d), (e, f) \in {\mathbb{Z}} \times ({\mathbb{Z}} \setminus \{0\})$：

- *自反性*：$ab = ba$ 显然成立，故 $(a, b) \sim (a, b)$；
- *对称性*：若 $ad = bc$，则 $cb = da$，故 $(c, d) \sim (a, b)$；
- *传递性*：若 $ad = bc$ 且 $cf = de$，把第一式乘以 $f$ 得 $adf = bcf$，再把第二式乘以 $b$ 代入 $bcf = bde$，得 $adf = bde$，即 $d(af - be) = 0$。由于规定了 $d \neq 0$，可以放心消去 $d$ 得到 $af = be$，即 $(a, b) \sim (e, f)$。

  如果允许分母取 $0$ 并把 $(0, 0)$ 放进来，**传递性**会失效：因为 $(1, 2) \sim (0, 0)$（$1\cdot 0 = 2\cdot 0$）且 $(0, 0) \sim (1, 3)$（$0\cdot 3 = 0\cdot 1$），但 $(1, 2) \not\sim (1, 3)$（$1\cdot 3 \neq 2\cdot 1$）。

  **(b) 验证分数加法良定义。**
  先看输出分母：因为 $b \neq 0$ 且 $d \neq 0$，所以 $bd \neq 0$，结果仍在 ${\mathbb{Z}} \times ({\mathbb{Z}} \setminus \{0\})$ 里。再假设换了另一组等价代表元 $(a', b') \sim (a, b)$ 和 $(c', d') \sim (c, d)$，即 $a'b = ab'$ 且 $c'd = cd'$。直接交叉相乘检查 $(a'd' + b'c', b'd')$ 与 $(ad + bc, bd)$ 是否等价：

$$
\begin{aligned}
(a'd' + b'c')(bd)
    &= (a'b)(d'd) + (c'd)(b'b) \\
    &= (ab')(d'd) + (cd')(b'b) = (ad + bc)(b'd').
\end{aligned}
$$

  两边完全相等，所以 $[(a'd' + b'c', b'd')] = [(ad + bc, bd)]$。按商集泛性质，加法运算确实只依赖等价类本身，良定义。

### 1.5

采用反证法。假设存在一个满射 $f : X \to \mathcal{P}(X)$，也就是 $X$ 里的每个元素 $x$ 都被贴上了一个子集标签 $f(x) \subseteq X$，并且 $X$ 的*每一个*子集都当过某个元素的标签。

  现在我们构造一个特殊的子集，把所有“**没被装进自己标签里**”的元素收起来：

$$
D \coloneqq \{x \in X \mid x \notin f(x)\}.
$$

  显然 $D \subseteq X$，所以 $D$ 是幂集 $\mathcal{P}(X)$ 中的一个合法成员。因为 $f$ 是满射，一定能在 $X$ 里找到一个元素 $d$，它的标签正好是 $D$，即 $f(d) = D$。

  现在检查**元素 $d$ 是否属于 $D$**：

- 如果 $d \in D$：按 $D$ 的定义，$d$ 必须满足 $d \notin f(d)$；但 $f(d) = D$，所以推出 $d \notin D$，矛盾。
- 如果 $d \notin D$：因为 $D = f(d)$，这正是 $d \notin f(d)$，符合 $D$ 的定义，所以推出 $d \in D$，矛盾。

  两种情形均导出了矛盾，说明最初“存在满射 $f : X \to \mathcal{P}(X)$”的假设不成立。

  **无穷层级**：因为总有显然的单射 $x \mapsto \{x\}$ 把 $X$ 嵌进 $\mathcal{P}(X)$，却永远没有从 $X$ 到 $\mathcal{P}(X)$ 的满射（更没有双射），所以 $\mathcal{P}(X)$ 的“大小（基数）”严格大于 $X$。把它反复套在自然数集 ${\mathbb{N}}$ 上，就得到了严格递增的无穷阶梯 $|{\mathbb{N}}| < |\mathcal{P}({\mathbb{N}})| < |\mathcal{P}(\mathcal{P}({\mathbb{N}}))| < \cdots$。

### 1.6

下面纯 Python 脚本自动算出 $\{1, 2, 3, 4, 5, 6\}$ 上整除偏序的极值元与 Hasse 图覆盖边，并穷举 $\{0, 1, 2\}$ 的全部 $27$ 个自映射。

```python
import itertools

D = [1, 2, 3, 4, 5, 6]
le = lambda a, b: b % a == 0

max_el = [a for a in D if not any(a != b and le(a, b) for b in D)]
min_el = [a for a in D if not any(a != b and le(b, a) for b in D)]
greatest = [a for a in D if all(le(b, a) for b in D)]
least = [a for a in D if all(le(a, b) for b in D)]
covers = [
    (a, b) for a in D for b in D
    if a != b and le(a, b)
    and not any(c not in (a, b) and le(a, c) and le(c, b) for c in D)
]
print("maximal:", max_el, "minimal:", min_el)
print("greatest:", greatest, "least:", least)
print("Hasse covers:", covers)

maps = list(itertools.product([0, 1, 2], repeat=3))
inj = sum(len(set(m)) == 3 for m in maps)
surj = sum(set(m) == {0, 1, 2} for m in maps)
bij = sum(len(set(m)) == 3 and set(m) == {0, 1, 2} for m in maps)
print(f"total={len(maps)}, inj={inj}, surj={surj}, bij={bij}")
```

  运行结果为：极大元 `[4, 5, 6]`、极小元 `[1]`、无最大元（`[]`）、最小元 `[1]`、覆盖边 `[(1, 2), (1, 3), (1, 5), (2, 4), (2, 6), (3, 6)]`，与正文中手绘的 Hasse 图完全吻合；全部 $27$ 个自映射中单射、满射和双射恰好都是 $6$ 个，等于 $3! = 6$。

## 第 2 章

### 2.1

一层一层把 $\neg$ 往里推（每跨过一个量词就翻号）：

1. 否定：$\exists x \in {\mathbb{R}},\; \forall y \in {\mathbb{R}},\; x + y \neq 0$。\\
    **原命题为真**（给任何实数 $x$，都能挑出它的相反数 $y = -x$ 使 $x + y = 0$）。
2. 否定：$\forall y \in {\mathbb{R}},\; \exists x \in {\mathbb{R}},\; x + y \neq 0$。\\
    **否定为真**（无论你固定哪一个实数 $y$，只要挑 $x = 1 - y$，就有 $x + y = 1 \neq 0$）。
3. 否定：$\exists\varepsilon > 0,\; \forall N \in {\mathbb{N}},\; \exists n \ge N,\; \frac{1}{n+1} \ge \varepsilon$。\\
    **原命题为真**（这就是 $\lim_{n\to\infty} \frac{1}{n+1} = 0$：任给 $\varepsilon > 0$，取任意大于 $1/\varepsilon$ 的自然数 $N$，当 $n \ge N$ 时都有 $\frac{1}{n+1} < \frac{1}{N} < \varepsilon$）。

### 2.2

**(a) 若 $3 \mid n^2$ 则 $3 \mid n$（逆否证明）。**
  改证逆否命题：“若 $3 \nmid n$，则 $3 \nmid n^2$”。设 $n$ 不能被 $3$ 整除，按除以 $3$ 的余数分为两类：

- 若 $n = 3k + 1$（$k \in {\mathbb{Z}}$），则 $n^2 = 9k^2 + 6k + 1 = 3(3k^2 + 2k) + 1$，除以 $3$ 余 $1$；
- 若 $n = 3k + 2$（$k \in {\mathbb{Z}}$），则 $n^2 = 9k^2 + 12k + 4 = 3(3k^2 + 4k + 1) + 1$，除以 $3$ 还是余 $1$。

  两种情形下都有 $3 \nmid n^2$，逆否命题证毕，故原命题成立。

  **(b) $\sqrt{3}$ 是无理数（反证法）。**
  假设 $\sqrt{3}$ 是有理数，那么可以把它写成**最简分数** $\sqrt{3} = \frac{a}{b}$，其中 $a, b \in {\mathbb{N}}^+$ 且 $\gcd(a, b) = 1$（没有大于 $1$ 的公因子）。两边平方去分母得 $a^2 = 3b^2$，可见 $3 \mid a^2$。由 (a) 立得 $3 \mid a$，于是可写 $a = 3k$（$k \in {\mathbb{N}}^+$）。代回得 $9k^2 = 3b^2$，约去 $3$ 得 $b^2 = 3k^2$，即 $3 \mid b^2$。再次使用 (a) 得 $3 \mid b$。这样 $a$ 和 $b$ 就同时被 $3$ 整除，与最简分数假设矛盾。故 $\sqrt{3}$ 必为无理数。

### 2.3

**(a) 平方和公式。**
  *基础步*：当 $n = 1$ 时，左边是 $1^2 = 1$，右边是 $\frac{1\cdot 2\cdot 3}{6} = 1$，相等。

  *归纳步*：假设对某个 $n \ge 1$ 成立 $\sum_{k=1}^n k^2 = \frac{n(n+1)(2n+1)}{6}$。看 $n + 1$ 时：

$$
\begin{aligned}
\sum_{k=1}^{n+1} k^2
    &= \frac{n(n+1)(2n+1)}{6} + (n + 1)^2 \\
    &= \frac{n + 1}{6}\bigl(n(2n + 1) + 6(n + 1)\bigr) \\
    &= \frac{n + 1}{6}(2n^2 + 7n + 6)
     = \frac{(n + 1)(n + 2)(2n + 3)}{6}.
\end{aligned}
$$

  右边恰好是公式里把 $n$ 换成 $n + 1$ 的结果，由第一归纳法对一切 $n \ge 1$ 成立。

  **(b) Bernoulli 不等式 $(1 + x)^n \ge 1 + nx$（$x \ge -1,\; n \ge 0$）。**
  *基础步*：当 $n = 0$ 时，左边是 $(1 + x)^0 = 1$（约定 $0^0 = 1$），右边是 $1 + 0 = 1$，成立。

  *归纳步*：假设对某个 $n \ge 0$ 有 $(1 + x)^n \ge 1 + nx$。因为已知 $x \ge -1$，所以 **$1 + x \ge 0$**，在不等式两边同时乘以 $1 + x$ **不会改变不等号方向**（这里正是用到 $x \ge -1$ 的关键位置）：

$$
(1 + x)^{n+1} = (1 + x)^n (1 + x) \ge (1 + nx)(1 + x) = 1 + (n + 1)x + n x^2.
$$

  最后因为 $n \ge 0$ 且 $x^2 \ge 0$，所以 $n x^2 \ge 0$，直接舍去这一非负项就得到 $(1 + x)^{n+1} \ge 1 + (n + 1)x$。由第一归纳法证毕。

### 2.4

**(a) 大于 $1$ 的整数均可素分解（强归纳法）。**
  对 $n \ge 2$ 用强归纳法。基础步 $n = 2$ 本身是素数，即 $1$ 个素数之积，成立。归纳步：给定 $n > 2$，假设 $2, 3, \dots, n - 1$ 中的每个整数都能写成有限个素数之积。分两种情况看 $n$：

- 若 $n$ 本身是素数，结论直接成立；
- 若 $n$ 是合数，按定义可以拆成 $n = ab$，其中 $2 \le a < n$ 且 $2 \le b < n$。由强归纳假设，$a$ 和 $b$ 各自都能写成有限个素数的乘积；把两串乘积拼在一起，就得到 $n$ 的素数乘积表示。

  （注：素分解的*唯一性*还需要第 4 章的 Euclid 引理。）

  **(b) $3$ 分和 $5$ 分邮资问题。**
  因为归纳步需要往回退 $3$ 步（使用 $P(n - 3)$），所以需要手工检查 $3$ 个连续的基础情形：

$$
8 = 3 + 5, \qquad 9 = 3 + 3 + 3, \qquad 10 = 5 + 5.
$$

  归纳步：对任意整数 $n \ge 11$，假设所有 $8 \le k < n$ 的邮资都能凑出。特别地，因为 $n \ge 11$ 保证了 $n - 3 \ge 8$，所以 $n - 3$ 分邮资能够由若干张 $3$ 分和 $5$ 分邮票凑出；再往信封上多贴一张 $3$ 分邮票，就正好凑出 $n$ 分。由强归纳法，所有 $n \ge 8$ 的整数邮资都可以凑出。

### 2.5

用反证法配合良序原理。假设存在正整数解 $(x, y, z)$ 满足 $x^2 + y^2 = 3z^2$。把所有正整数解对应的第三个分量 $z$ 收成一个非空正整数集合，由良序原理取**最小的 $z$**，以及对应的一组正整数解 $(x, y, z)$。

  先看任何整数平方除以 $3$ 的余数（和习题 2.2 相同）：$3k$ 的平方余 $0$，$3k + 1$ 与 $3k + 2$ 的平方都余 $1$。现在把 $x^2 + y^2$ 除以 $3$，两项余数各从 $\{0, 1\}$ 里挑一个，相加只可能得到 $0$、$1$ 或 $2$。要使总和被 $3$ 整除（等于 $3z^2$），**唯一的可能是两项余数同时为 $0$**，即 $3 \mid x^2$ 且 $3 \mid y^2$。

  由习题 2.2(a) 知 $3 \mid x$ 且 $3 \mid y$，于是写 $x = 3x_1$、$y = 3y_1$（$x_1, y_1 \in {\mathbb{N}}^+$）。代回原方程得

$$
9x_1^2 + 9y_1^2 = 3z^2 \;\Longrightarrow\; 3(x_1^2 + y_1^2) = z^2.
$$

  由此可见 $3 \mid z^2$，再次用习题 2.2(a) 得 $3 \mid z$，写 $z = 3z_1$（$z_1 \in {\mathbb{N}}^+$）。代入上式并约去 $3$，立刻得到

$$
x_1^2 + y_1^2 = 3z_1^2.
$$

  这样 $(x_1, y_1, z_1)$ 也是一组正整数解，而且 $0 < z_1 = z/3 < z$，与最初选取的 $z$ “最小”矛盾。故原方程无正整数解。

  **推论（圆 $x^2 + y^2 = 3$ 无有理点）**：假设存在有理点 $(u, v) \in {\mathbb{Q}}^2$ 满足 $u^2 + v^2 = 3$。把 $u, v$ 通分成公分母 $z \in {\mathbb{N}}^+$，即 $u = \frac{a}{z}, v = \frac{b}{z}$（$a, b \in {\mathbb{Z}}$），则 $a^2 + b^2 = 3z^2$。取绝对值 $x = |a|, y = |b| \ge 0$：若 $x = 0$ 则 $y^2 = 3z^2$ 与 $\sqrt{3}$ 无理矛盾（$y = 0$ 同理），故 $x, y, z$ 全为正整数，与刚才证得的无解结论矛盾。

### 2.6

下面纯 Python 脚本检查有限论域 $\{1, \dots, 20\}$ 上的两种量词顺序并自动打印反例，同时核验平方和与立方和公式。

```python
U = list(range(1, 21))

def check_quantifiers(name, pred):
    ae = all(any(pred(x, y) for y in U) for x in U)
    ea = any(all(pred(x, y) for x in U) for y in U)
    print(f"{name}: forall x exists y -> {ae}, exists y forall x -> {ea}")
    if not ea:
        # 展示几个代表性 y 的反例 x
        for y in (1, 12, 20):
            bad_x = next(x for x in U if not pred(x, y))
            print(f"  if y={y}, counterexample x={bad_x}")

check_quantifiers("x | y", lambda x, y: y % x == 0)
check_quantifiers("x <= y", lambda x, y: x <= y)

sq_ok = all(sum(k * k for k in range(1, n + 1)) == n * (n + 1) * (2 * n + 1) // 6 for n in range(1, 501))
cu_ok = all(sum(k ** 3 for k in range(1, n + 1)) == (n * (n + 1) // 2) ** 2 for n in range(1, 501))
print("sum of squares (1..500):", sq_ok, "sum of cubes (1..500):", cu_ok)
```

  运行结果：`x | y` 下“$\forall x\,\exists y$”为真（每个 $x$ 总能选 $y = x$ 整除自己），而“$\exists y\,\forall x$”为假（没有一个不超过 $20$ 的数能被 $1$ 到 $20$ 所有数同时整除）；`x <= y` 下两者都为真（因为 $y = 20$ 是最大元，包揽了全部 $x$）。两条求和公式在 $1 \le n \le 500$ 上全部返回 `True`。

## 第 3 章

### 3.1

用隔板法公式（$k = 4$ 个变量，需要 $k - 1 = 3$ 根隔板）：

1. **非负整数解**：$\binom{12 + 4 - 1}{4 - 1} = \binom{15}{3} = \frac{15 \cdot 14 \cdot 13}{6} = 455$。
2. **正整数解**：先给四个变量各预留 $1$，剩 $12 - 4 = 8$ 自由分配，答案为 $\binom{8 + 4 - 1}{4 - 1} = \binom{11}{3} = \frac{11 \cdot 10 \cdot 9}{6} = 165$。
3. **$x_1 \ge 2$ 且其余 $\ge 0$**：令 $x_1' = x_1 - 2 \ge 0$，方程化为 $x_1' + x_2 + x_3 + x_4 = 10$ 的非负整数解，答案为 $\binom{10 + 4 - 1}{4 - 1} = \binom{13}{3} = \frac{13 \cdot 12 \cdot 11}{6} = 286$。

### 3.2

**(a) 交错和**：在 $(1 + x)^n = \sum_{k=0}^n \binom{n}{k} x^k$ 中代入 $x = -1$，左边为 $(1 - 1)^n = 0^n = 0$（因为 $n \ge 1$），右边恰好为 $\sum_{k=0}^n (-1)^k \binom{n}{k}$，等式立即成立。

  **(b) 求导算一次矩与二次矩**：对两边求一次导数得

$$
n(1 + x)^{n-1} = \sum_{k=1}^n k\binom{n}{k} x^{k-1}.
$$

  代入 $x = 1$ 立得 $\sum_{k=0}^n k\binom{n}{k} = n 2^{n-1}$。

  再对上式求一次导数得

$$
n(n - 1)(1 + x)^{n-2} = \sum_{k=2}^n k(k - 1)\binom{n}{k} x^{k-2}.
$$

  代入 $x = 1$ 得 $\sum_{k=0}^n k(k - 1)\binom{n}{k} = n(n - 1) 2^{n-2}$。把左边拆成 $\sum k^2\binom{n}{k} - \sum k\binom{n}{k}$ 再移项相加：

$$
\sum_{k=0}^n k^2\binom{n}{k} = n(n - 1)2^{n-2} + n 2^{n-1} = n(n - 1 + 2)2^{n-2} = n(n + 1)2^{n-2}.
$$

  （验算 $n = 2$：$0 + 1\cdot 2 + 4\cdot 1 = 6 = 2\cdot 3\cdot 1$，吻合。）

### 3.3

记 $\mathcal{B}$ 为从 $(0, 0)$ 到 $(n, n)$ 的所有“坏路径”（至少触碰一次直线 $L : y = x + 1$），记 $\mathcal{Q}$ 为从 $(0, 0)$ 到 $(n - 1, n + 1)$ 的所有向右/向上格点路径。

  **定义映射 $\Phi : \mathcal{B} \to \mathcal{Q}$**：对任意坏路径 $\gamma \in \mathcal{B}$，因为起点 $(0, 0)$ 在 $L$ 下方，每步只让 $y - x$ 改变 $\pm 1$，首次越过 $y = x$ 时必恰好落在 $L$ 上某个格点 $P = (a, a + 1)$。保留 $P$ 之前的路径不变，把 $P$ 之后的所有步子做“向右 $\leftrightarrow$ 向上”互换（即沿直线 $L$ 反射）。设原路径在 $P$ 之后还剩 $r$ 步向右和 $u$ 步向上，则 $a + r = n$、$(a + 1) + u = n$，故 $r = n - a$、$u = n - a - 1$。互换之后新终点为

$$
\bigl(a + u,\; (a + 1) + r\bigr) = (n - 1,\; n + 1),
$$

  故 $\Phi(\gamma) \in \mathcal{Q}$。

  **构造逆映射说明 $\Phi$ 是双射**：对任意路径 $\eta \in \mathcal{Q}$，它的起点 $(0, 0)$ 在直线 $L$ 下方，而终点 $(n - 1, n + 1)$ 满足 $y - x = 2 > 1$，位于 $L$ *严格上方*。因为每步 $y - x$ 仅变 $\pm 1$，所以 $\eta$ 也**必然**在某个唯一的首触点 $P'$ 碰到直线 $L$。把 $P'$ 之后的步子再反射一次（记为 $\Psi(\eta)$），由于对称反射前后不改变 $P'$ 之前走过的部分，首触点 $P'$ 不变，且连续反射两次回到原路径。因此 $\Psi \circ \Phi = \operatorname{id}_{\mathcal{B}}$ 且 $\Phi \circ \Psi = \operatorname{id}_{\mathcal{Q}}$，故 $|\mathcal{B}| = |\mathcal{Q}| = \binom{(n-1)+(n+1)}{n-1} = \binom{2n}{n-1}$。

  **化简公式**：

$$
C_n = \binom{2n}{n} - \binom{2n}{n-1}
    = \binom{2n}{n}\left(1 - \frac{n}{n + 1}\right)
    = \frac{1}{n + 1}\binom{2n}{n}.
$$

### 3.4

**(a) 容斥原理计数**。在 $U = \{1, 2, \dots, 1000\}$ 中，记 $A_2, A_3, A_5$ 分别为 $2, 3, 5$ 的倍数集。用向下取整算各交集大小：

$$
\begin{aligned}
|A_2| &= 500, & |A_3| &= \lfloor 1000/3 \rfloor = 333, & |A_5| &= 200, \\
    |A_2 \cap A_3| &= \lfloor 1000/6 \rfloor = 166, & |A_2 \cap A_5| &= 100, & |A_3 \cap A_5| &= \lfloor 1000/15 \rfloor = 66, \\
    |A_2 \cap A_3 \cap A_5| &= \lfloor 1000/30 \rfloor = 33.
\end{aligned}
$$

  由容斥原理，至少能被 $2, 3, 5$ 之一整除的个数为

$$
|A_2 \cup A_3 \cup A_5| = (500 + 333 + 200) - (166 + 100 + 66) + 33 = 734.
$$

  因此都不能整除的整数个数为 $1000 - 734 = 266$。

  **(b) 鸽巢原理证明等和子集**。设选出的 $10$ 个互不相同的数为 $S \subseteq \{1, \dots, 100\}$。$S$ 有 $2^{10}-2=1022$ 个非空真子集，每个至多含 $9$ 个数，元素之和只能取 $1$ 到 $900$ 之间的整数。

  由鸽巢原理，必存在两个不同的非空子集 $A \neq B$ 满足 $\sum_{a\in A} a = \sum_{b\in B} b$。把它们的公共部分 $A \cap B$ 同时从两边剔除，得到 $A' = A \setminus B$ 和 $B' = B \setminus A$：它们显然互不相交，和值依然相等，并且不可能其中一个是空集（因为元素全为正数，若 $A' = \emptyset$ 则 $B'$ 之和也为 $0$，迫使 $B' = \emptyset$，从而 $A = B$ 矛盾）。

### 3.5

由双计关系 $pF = 2E = qV$，把 $V$ 和 $F$ 全部用 $E$ 表示：$V = \frac{2E}{q}$，$F = \frac{2E}{p}$。代入 Euler 公式 $V - E + F = 2$：

$$
\frac{2E}{q} - E + \frac{2E}{p} = 2
    \;\Longleftrightarrow\;
    E\left(\frac{2}{p} + \frac{2}{q} - 1\right) = 2
    \;\Longleftrightarrow\;
    \frac{1}{p} + \frac{1}{q} = \frac{1}{2} + \frac{1}{E}.
$$

  由于 $E > 0$，立刻得到关键不等式 $\frac{1}{p} + \frac{1}{q} > \frac{1}{2}$。又因 $p \ge 3$ 且 $q \ge 3$，如果 $p \ge 4$ 且 $q \ge 4$ 则 $\frac{1}{p} + \frac{1}{q} \le \frac{1}{2}$ 矛盾，故 $p, q$ 中至少有一个等于 $3$。逐一穷举全部五组整数解并用 $E = \frac{2pq}{2p + 2q - pq}$ 计算 $(V, E, F)$：



| $(p, q)$ | 正多面体 | 顶点 $V$ | 棱 $E$ | 面 $F$ |
| --- | --- | --- | --- | --- |
| $(3, 3)$ | 正四面体 | $4$ | $6$ | $4$ |
| $(4, 3)$ | 正六面体（立方体） | $8$ | $12$ | $6$ |
| $(3, 4)$ | 正八面体 | $6$ | $12$ | $8$ |
| $(5, 3)$ | 正十二面体 | $20$ | $30$ | $12$ |
| $(3, 5)$ | 正二十面体 | $12$ | $30$ | $20$ |


  （它们恰好两两对偶：把正六面体和正八面体、正十二面体和正二十面体的 $(V, F)$ 互换就得到彼此，正四面体则和自己对偶。）

### 3.6

下面纯 Python 脚本同时核验错排递推与容斥闭式，并在 $5$ 株随机 Prüfer 编码树上检验 $|E| = 19$、连通性与握手引理。

```python
import math, random

def derang_pie(n: int) -> int:
    return round(math.factorial(n) * sum(((-1) ** k) / math.factorial(k) for k in range(n + 1)))

D_dp = [1, 0]
for n in range(2, 13):
    D_dp.append((n - 1) * (D_dp[n - 1] + D_dp[n - 2]))
print("DP matches PIE (1..12):", all(D_dp[n] == derang_pie(n) for n in range(1, 13)))

def prufer_to_tree(code):
    n = len(code) + 2
    deg = [1] * n
    for v in code:
        deg[v] += 1
    edges = []
    for v in code:
        u = next(i for i in range(n) if deg[i] == 1)
        edges.append((u, v))
        deg[u] -= 1
        deg[v] -= 1
    rem = [i for i in range(n) if deg[i] == 1]
    edges.append((rem[0], rem[1]))
    return edges

rng = random.Random(42)
for t in range(5):
    code = [rng.randrange(20) for _ in range(18)]
    es = prufer_to_tree(code)
    adj = {i: [] for i in range(20)}
    for u, v in es:
        adj[u].append(v)
        adj[v].append(u)
    seen, stack = {0}, [0]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    ok = (len(es) == 19 and len(seen) == 20 and sum(len(adj[i]) for i in range(20)) == 2 * len(es))
    print(f"tree {t + 1}: |E|={len(es)}, connected={len(seen) == 20}, ok={ok}")
```

  运行结果显示：递推与容斥闭式在 $1 \le n \le 12$ 上逐项相等（`True`）；$5$ 株随机生成的 $20$ 顶点 Prüfer 树全部满足 $|E| = 19$、全图连通且 $\sum\deg = 2|E| = 38$。

## 第 4 章

### 4.1

依次做带余除法：

$$
\begin{aligned}
161 &= 1 \cdot 112 + 49, \\
    112 &= 2 \cdot 49 + 14, \\
    49  &= 3 \cdot 14 + 7, \\
    14  &= 2 \cdot 7 + 0.
\end{aligned}
$$

  故 $d = \gcd(161, 112) = 7$。从倒数第二式回代：

$$
7 = 49 - 3 \cdot 14 = 49 - 3(112 - 2 \cdot 49) = 7 \cdot 49 - 3 \cdot 112 = 7(161 - 112) - 3 \cdot 112 = 7 \cdot 161 + (-10) \cdot 112.
$$

  核对：$7 \cdot 161 - 10 \cdot 112 = 1127 - 1120 = 7$，故可取 $(x, y) = (7, -10)$。

  解同余方程 $161x \equiv 21 \pmod{112}$：因 $7 \mid 21$，将 $161 \cdot 7 \equiv 7 \pmod{112}$ 两边乘 $3$ 得特解 $x_0 = 21 \equiv 5 \pmod{16}$；也可直接将原同余式与模同时除以 $7$，等价化为 $23x \equiv 3 \pmod{16}$，即 $7x \equiv 3 \pmod{16}$。因 $7 \cdot 7 = 49 \equiv 1 \pmod{16}$，得 $x \equiv 21 \equiv 5 \pmod{16}$。因此模 $112$ 意义下共有 $7$ 个解：

$$
x \equiv 5, 21, 37, 53, 69, 85, 101 \pmod{112}.
$$

### 4.2

模数 $4, 5, 7$ 两两互素，总模 $M = 4 \cdot 5 \cdot 7 = 140$。按 CRT 构造：

- $M_1 = 35 \equiv 3 \pmod{4}$，模 $4$ 逆元为 $y_1 = 3$（$3 \cdot 3 = 9 \equiv 1 \pmod{4}$），得 $e_1 = 105$；
- $M_2 = 28 \equiv 3 \pmod{5}$，模 $5$ 逆元为 $y_2 = 2$（$3 \cdot 2 = 6 \equiv 1 \pmod{5}$），得 $e_2 = 56$；
- $M_3 = 20 \equiv 6 \equiv -1 \pmod{7}$，模 $7$ 逆元为 $y_3 = 6$，得 $e_3 = 120$。

  组合得

$$
x \equiv 1 \cdot 105 + 2 \cdot 56 + 3 \cdot 120 = 105 + 112 + 360 = 577 \equiv 17 \pmod{140}.
$$

  核对：$17 \bmod 4 = 1$，$17 \bmod 5 = 2$，$17 \bmod 7 = 3$。

  由积性公式：$\varphi(140) = \varphi(4)\varphi(5)\varphi(7) = 2 \cdot 4 \cdot 6 = 48$。因 $\gcd(3, 140) = 1$，由 Euler 定理 $3^{48} \equiv 1 \pmod{140}$。算指数 $1000 = 20 \cdot 48 + 40$，故 $3^{1000} \equiv 3^{40} \pmod{140}$。利用 CRT 分别求模 $4, 5, 7$：

- $3^{40} = (3^2)^{20} \equiv 1^{20} = 1 \pmod{4}$；
- $3^{40} = (3^4)^{10} \equiv 1^{10} = 1 \pmod{5}$；
- $3^{40} = (3^6)^6 \cdot 3^4 \equiv 1 \cdot 81 \equiv 4 \pmod{7}$。

  套用上面已算出的基数 $e_1 = 105, e_2 = 56, e_3 = 120$：

$$
3^{1000} \equiv 1 \cdot 105 + 1 \cdot 56 + 4 \cdot 120 = 641 \equiv 81 \pmod{140}.
$$

### 4.3

**必要性（$\Rightarrow$）**：若存在 $x$ 使 $x^2 \equiv -1 \pmod{p}$，必有 $p \nmid x$，两边取 $(p - 1)/2$ 次方并由 Fermat 小定理：

$$
(-1)^{(p-1)/2} \equiv (x^2)^{(p-1)/2} = x^{p-1} \equiv 1 \pmod{p}.
$$

  因 $p$ 为奇素数，$1 \not\equiv -1 \pmod{p}$，所以 $(p - 1)/2$ 必为偶数，即 $p \equiv 1 \pmod{4}$。

  **充分性（$\Leftarrow$）**：设 $p = 4k + 1$（$k \ge 1$）。将 $(p - 1)!$ 的前 $2k$ 项与后 $2k$ 项对称配对（$j$ 与 $p - j$ 配对），利用 $p - j \equiv -j \pmod{p}$ 与 Wilson 定理：

$$
-1 \equiv (4k)! = \prod_{j=1}^{2k} j(p - j) \equiv \prod_{j=1}^{2k} (-j^2) = (-1)^{2k}\bigl((2k)!\bigr)^2 = \bigl((2k)!\bigr)^2 \pmod{p}.
$$

  故直接取 $x \coloneqq (2k)!$ 即满足 $x^2 \equiv -1 \pmod{p}$。（例如 $p = 5$ 时 $k = 1$，$x = 2! = 2$，$2^2 = 4 \equiv -1 \pmod{5}$；$p = 13$ 时 $k = 3$，$x = 6! = 720 \equiv 5 \pmod{13}$，$5^2 = 25 \equiv -1 \pmod{13}$。）

### 4.4

1. 因为 $29 \equiv 1 \pmod{4}$，由二次互反律不反号：

$$
\left(\frac{7}{29}\right) = \left(\frac{29}{7}\right) = \left(\frac{1}{7}\right) = 1.
$$

    核验：设 $x^2 \equiv 7 \pmod{29}$，试得 $6^2 = 36 \equiv 7 \pmod{29}$，确实有解。
2. 因为 $11 \equiv 3 \pmod{4}$ 且 $31 \equiv 3 \pmod{4}$，互反时反号：

$$
\left(\frac{11}{31}\right) = -\left(\frac{31}{11}\right) = -\left(\frac{9}{11}\right) = -1,
$$

    最后一步因为 $9 = 3^2$ 是平方数，故 $\left(\frac{9}{11}\right) = 1$。核验：$11^{(31-1)/2} = 11^{15} \equiv -1 \pmod{31}$；也可检查模 $31$ 前 $15$ 个平方 $1,4,9,16,25,5,18,2,19,7,28,20,14,10,8$，不含 $11$。
3. $41$ 为素数，且 $41 \equiv 1 \pmod{8}$（故 $\left(\frac{2}{41}\right) = 1$）与 $41 \equiv 1 \pmod{4}$。按积性展开：

$$
\left(\frac{14}{41}\right) = \left(\frac{2}{41}\right)\left(\frac{7}{41}\right) = 1 \cdot \left(\frac{41}{7}\right) = \left(\frac{6}{7}\right) = \left(\frac{-1}{7}\right) = (-1)^{(7-1)/2} = -1.
$$

    因此 $x^2 \equiv 14 \pmod{41}$ **无整数解**。

### 4.5

用反证法与良序原理。假设存在正整数三元组满足 $x^4 + y^4 = z^2$，选取使 $z$ 最小的一组解 $(x, y, z)$。

  先说明 $\gcd(x, y) = 1$：若某素数 $p$ 同时整除 $x, y$，则 $p^4 \mid (x^4 + y^4) = z^2$，故 $p^2 \mid z$；于是 $(x/p, y/p, z/p^2)$ 仍是正整数解且 $z/p^2 < z$，与最小性矛盾。

  于是 $(x^2, y^2, z)$ 是一组本原勾股数组。由本原勾股数组参数化，$x^2, y^2$ 必一奇一偶；不妨设 $x$ 奇 $y$ 偶，故存在互素且一奇一偶的正整数 $u > v > 0$ 使

$$
x^2 = u^2 - v^2, \qquad y^2 = 2uv, \qquad z = u^2 + v^2.
$$

  从第一式得 $x^2 + v^2 = u^2$，且因 $\gcd(u, v) = 1$，三元组 $(x, v, u)$ 再次构成**本原**勾股数组。又因 $x$ 为奇数，$u, v$ 一奇一偶；若 $v$ 奇 $u$ 偶，则 $x^2 = u^2 - v^2 \equiv -1 \pmod{4}$，矛盾，故 $v$ 为偶数、$u$ 为奇数。对 $(x, v, u)$ 第二次应用参数化，存在互素且一奇一偶的正整数 $r > s > 0$ 使得

$$
x = r^2 - s^2, \qquad v = 2rs, \qquad u = r^2 + s^2.
$$

  代入 $y^2 = 2uv$ 得

$$
\left(\frac{y}{2}\right)^2 = u \cdot \frac{v}{2} = (r^2 + s^2) \cdot r \cdot s.
$$

  因 $\gcd(r, s) = 1$，整数 $r, s, r^2 + s^2$ **两两互素**（若素数 $p$ 除 $r$ 与 $r^2 + s^2$，则 $p \mid s^2 \implies p \mid s$，矛盾）。由算术基本定理，三个两两互素的正整数之积是完全平方，则每个因子本身都必须是完全平方：存在正整数 $a, b, c$ 使得

$$
r = a^2, \qquad s = b^2, \qquad r^2 + s^2 = c^2.
$$

  从而 $a^4 + b^4 = c^2$。然而 $0 < c \le c^2 = r^2 + s^2 = u < u^2 + v^2 = z$，得到严格更小的 $z$，与最小性矛盾。故原方程无正整数解。

  （推论：若 $x^4 + y^4 = w^4$ 有正整数解，取 $z = w^2$ 即得 $x^4 + y^4 = z^2$ 的正整数解，矛盾，这就是 Fermat 大定理的 $n = 4$ 情形。）

### 4.6

下面纯 Python 脚本验证 Fermat 小定理、Wilson 定理、寻找模 $997$ 的最小正原根，并计算 Pell 方程 $x^2 - 3y^2 = 1$ 的前 $8$ 组解及其有理逼近误差。

```python
import math, random

def is_primitive_root(g: int, p: int) -> bool:
    phi = p - 1
    # 分解 phi 的素因子
    n = phi
    factors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    return all(pow(g, phi // q, p) != 1 for q in factors)

p = 997
rng = random.Random(2026)
bases = [rng.randrange(1, p) for _ in range(20)]
print("Fermat holds:", all(pow(a, p - 1, p) == 1 for a in bases))

fact_mod = 1
for k in range(2, p):
    fact_mod = (fact_mod * k) % p
print("Wilson (p-1)! mod 997 =", fact_mod, "is -1:", fact_mod == p - 1)

g_min = next(g for g in range(2, p) if is_primitive_root(g, p))
print("Smallest primitive root mod 997:", g_min)

# Pell equation with d = 3, fundamental (2, 1)
x, y = 2, 1
for k in range(1, 9):
    err = abs(x / y - math.sqrt(3.0))
    print(f"k={k}: ({x}, {y}), x^2-3y^2={x*x - 3*y*y}, |x/y-sqrt(3)|={err:.3e}")
    x, y = 2 * x + 3 * y, x + 2 * y
```

  运行结果显示：随机 $20$ 个底数全部满足 Fermat 小定理（`True`）；$996! \equiv 996 \equiv -1 \pmod{997}$；因为 $996 = 2^2 \cdot 3 \cdot 83$，测试得模 $997$ 最小正原根为 `7`；Pell 方程前 $8$ 组正整数解全部满足 $x_k^2 - 3y_k^2 = 1$，且比值 $x_k / y_k$ 从 $(2, 1)$ 的误差 $2.68\times 10^{-1}$ 指数级收敛至第 $8$ 组解 $(18817, 10864)$ 的误差 $2.45\times 10^{-9}$。

## 第 5 章

### 5.1

多项式 $f(x) = 2x^3 - 3x^2 - 8x + 12$ 的常数项为 $12$（正因子 $1, 2, 3, 4, 6, 12$），首项系数为 $2$（正因子 $1, 2$），故所有候选有理根为

$$
\pm 1,\; \pm 2,\; \pm 3,\; \pm 4,\; \pm 6,\; \pm 12,\; \pm \frac{1}{2},\; \pm \frac{3}{2}.
$$

  先以 Horner 综合除法检验 $x = 2$：依次取系数 $[2, -3, -8, 12]$，计算

$$
b_2 = 2, \quad b_1 = 2(2) - 3 = 1, \quad b_0 = 1(2) - 8 = -6, \quad r = (-6)(2) + 12 = 0.
$$

  于是 $f(x) = (x - 2)(2x^2 + x - 6)$。对二次商式十字分解（或求根公式 $\frac{-1 \pm \sqrt{1 + 48}}{4} = \frac{-1 \pm 7}{4}$）得两个根 $x = -2$ 与 $x = \frac{3}{2}$。因此全部有理根为 $-2, \frac{3}{2}, 2$，因式分解为

$$
f(x) = (x - 2)(x + 2)(2x - 3).
$$

### 5.2

由 Vieta 公式得三个初等对称多项式：

$$
e_1 = r_1 + r_2 + r_3 = 6, \qquad e_2 = r_1 r_2 + r_2 r_3 + r_3 r_1 = 11, \qquad e_3 = r_1 r_2 r_3 = 6.
$$


1. $r_1^2 + r_2^2 + r_3^2 = e_1^2 - 2e_2 = 6^2 - 2 \cdot 11 = 36 - 22 = 14$。
2. 通分得 $\frac{1}{r_1} + \frac{1}{r_2} + \frac{1}{r_3} = \frac{r_2 r_3 + r_3 r_1 + r_1 r_2}{r_1 r_2 r_3} = \frac{e_2}{e_3} = \frac{11}{6}$。
3. 利用恒等式 $r_1^3 + r_2^3 + r_3^3 - 3r_1 r_2 r_3 = (r_1 + r_2 + r_3)(r_1^2 + r_2^2 + r_3^2 - e_2)$：

$$
r_1^3 + r_2^3 + r_3^3 = 6 \cdot (14 - 11) + 3 \cdot 6 = 18 + 18 = 36.
$$

  （事后验算：原方程三根为 $1, 2, 3$，确有 $1^2+2^2+3^2 = 14$、$1+\frac{1}{2}+\frac{1}{3} = \frac{11}{6}$、$1^3+2^3+3^3 = 36$。）

### 5.3

**(a)** 复数 $1, \omega, \omega^2, \dots, \omega^{n-1}$ 是首一 $n$ 次多项式 $z^n - 1$ 的 $n$ 个互不相同的根，因此

$$
z^n - 1 = (z - 1)\prod_{k=1}^{n-1}(z - \omega^k).
$$

  另一方面，等比求和公式给出 $z^n - 1 = (z - 1)(1 + z + z^2 + \cdots + z^{n-1})$。在多项式环 ${\mathbb{C}}[z]$ 中约去公因式 $z - 1$，得到多项式恒等式

$$
\prod_{k=1}^{n-1}(z - \omega^k) = 1 + z + z^2 + \cdots + z^{n-1}.
$$

  令 $z = 1$ 立得

$$
\prod_{k=1}^{n-1}(1 - \omega^k) = \underbrace{1 + 1 + \cdots + 1}_{n\text{ 个}} = n.
$$

  **(b)** 将单位圆内接正 $n$-边形的顶点置于 $1, \omega, \omega^2, \dots, \omega^{n-1}$。顶点 $1$ 到顶点 $\omega^k$（$k = 1, \dots, n - 1$）的欧氏距离恰好是 $|1 - \omega^k|$。对 (a) 的等式两边取模长，并利用复数模长积性：

$$
\prod_{k=1}^{n-1} |1 - \omega^k| = \left|\prod_{k=1}^{n-1}(1 - \omega^k)\right| = |n| = n.
$$

  （例如 $n = 4$ 时，正方形边长 $\sqrt{2}$、对角线 $2$，乘积 $\sqrt{2} \cdot 2 \cdot \sqrt{2} = 4$。）

### 5.4

对 $|z - 1| = 2|z + 2|$ 两边平方并用 $|w|^2 = w\bar{w}$ 展开：

$$
(z - 1)(\bar{z} - 1) = 4(z + 2)(\bar{z} + 2),
$$

  即

$$
|z|^2 - z - \bar{z} + 1 = 4|z|^2 + 8z + 8\bar{z} + 16.
$$

  移项合并并除以 $3$：

$$
|z|^2 + 3z + 3\bar{z} + 5 = 0.
$$

  对 $|z + 3|^2 = |z|^2 + 3z + 3\bar{z} + 9$ 进行配方：

$$
|z + 3|^2 - 9 + 5 = 0 \;\Longleftrightarrow\; |z + 3|^2 = 4 \;\Longleftrightarrow\; |z + 3| = 2.
$$

  故轨迹是以 $(-3, 0)$（即复数 $-3$）为圆心、半径为 $2$ 的圆（它是点 $1$ 与点 $-2$ 距离比为 $2$ 的 Apollonius 圆；可抽检直径两端 $-1$ 与 $-5$：$|-1-1| = 2 = 2|-1+2|$，$|-5-1| = 6 = 2|-5+2|$）。

### 5.5

这里给出最简洁的 AM–GM 证明（并用 Cauchy–Schwarz 互证）：

  **方法一（AM–GM）**：记 $S \coloneqq \frac{a}{b+c} + \frac{b}{c+a} + \frac{c}{a+b}$。两边同时加 $3$，把每个 $1$ 并进对应分式：

$$
S + 3 = (a + b + c)\left(\frac{1}{b + c} + \frac{1}{c + a} + \frac{1}{a + b}\right).
$$

  令 $u = b + c > 0,\; v = c + a > 0,\; w = a + b > 0$，则 $u + v + w = 2(a + b + c)$，因此

$$
S + 3 = \frac{1}{2}(u + v + w)\left(\frac{1}{u} + \frac{1}{v} + \frac{1}{w}\right).
$$

  分别对 $(u, v, w)$ 与 $(1/u, 1/v, 1/w)$ 应用 AM–GM 不等式（等价于 $\mathrm{AM} \ge \mathrm{HM}$）：

$$
(u + v + w)\left(\frac{1}{u} + \frac{1}{v} + \frac{1}{w}\right) \ge 3(uvw)^{1/3} \cdot 3(uvw)^{-1/3} = 9.
$$

  故 $S + 3 \ge \frac{9}{2}$，移项即得 $S \ge \frac{3}{2}$。等号成立当且仅当 $u = v = w$，即 $a = b = c$。

  **方法二（Cauchy–Schwarz / Titu 引理）**：

$$
S = \frac{a^2}{a(b+c)} + \frac{b^2}{b(c+a)} + \frac{c^2}{c(a+b)} \ge \frac{(a + b + c)^2}{2(ab + bc + ca)}.
$$

  再由 $(a - b)^2 + (b - c)^2 + (c - a)^2 \ge 0$ 得 $a^2 + b^2 + c^2 \ge ab + bc + ca$，从而 $(a + b + c)^2 = a^2 + b^2 + c^2 + 2(ab + bc + ca) \ge 3(ab + bc + ca)$，代入立得 $S \ge \frac{3}{2}$。等号同样仅在 $a = b = c$ 时取得。

### 5.6

下面纯 Python 脚本依次完成 Horner 求值与导数检查、单位根正 $n$-边形面积逼近 $\pi$，以及 Jensen 与排序不等式的随机样本验证。

```python
import cmath, math, numpy as np

def horner_and_deriv(coeffs, x):
    # 同时计算 f(x) 与 f'(x)
    p = coeffs[0]
    dp = 0.0
    for c in coeffs[1:]:
        dp = dp * x + p
        p = p * x + c
    return p, dp

coeffs = [1.0, -15.0, 85.0, -225.0, 274.0, -120.0]
for r in range(1, 6):
    val, dval = horner_and_deriv(coeffs, float(r))
    print(f"x={r}: f={val:.1f}, f'={dval:.1f}")

for n in (6, 12, 24):
    pts = [cmath.exp(2j * math.pi * k / n) for k in range(n)]
    area = 0.5 * abs(sum(
        pts[k].real * pts[(k + 1) % n].imag - pts[(k + 1) % n].real * pts[k].imag
        for k in range(n)
    ))
    exact = 0.5 * n * math.sin(2.0 * math.pi / n)
    print(f"n={n:2d}: shoelace={area:.8f}, exact={exact:.8f}, pi-err={abs(math.pi - area):.2e}")

rng = np.random.default_rng(42)
jensen_ok = True
rearr_ok = True
for _ in range(1000):
    x = rng.uniform(0.0, 2.0, size=5)
    w = rng.dirichlet(np.ones(5))
    if math.exp(float(np.dot(w, x))) > float(np.dot(w, np.exp(x))) + 1e-12:
        jensen_ok = False
    a = np.sort(rng.normal(size=6))
    b = np.sort(rng.normal(size=6))
    perm = rng.permutation(6)
    s_rev = float(np.dot(a, b[::-1]))
    s_mid = float(np.dot(a, b[perm]))
    s_ord = float(np.dot(a, b))
    if not (s_rev - 1e-12 <= s_mid <= s_ord + 1e-12):
        rearr_ok = False
print("Jensen exp ok (1000 trials):", jensen_ok)
print("Rearrangement ok (1000 trials):", rearr_ok)
```

  运行结果显示：$f(1..5)$ 均为 $0.0$，导数依次为 $24, -6, 4, -6, 24$（均非零，故全是单根）；$n = 6, 12, 24$ 时的鞋带面积与 $\frac{n}{2}\sin\frac{2\pi}{n}$ 完全吻合（分别约为 $2.59807621, 3.00000000, 3.10582854$），误差随 $n$ 翻倍以约 $1/4$ 的速率逼近 $\pi$；$1000$ 组随机测试下 Jensen 不等式与排序不等式全部通过。

## 第 6 章

### 6.1

依次执行初等行变换：先做 $R_2 \leftarrow R_2 - 2R_1$ 与 $R_3 \leftarrow R_3 - R_1$，得

$$
\begin{pmatrix} 1 & 2 & 1 & 3 \\ 0 & 0 & 1 & 2 \\ 0 & 0 & 1 & 2 \end{pmatrix}.
$$

  再做 $R_3 \leftarrow R_3 - R_2$ 与 $R_1 \leftarrow R_1 - R_2$，得唯一简化行阶梯形：

$$
\operatorname{RREF}(A) = \begin{pmatrix} 1 & 2 & 0 & 1 \\ 0 & 0 & 1 & 2 \\ 0 & 0 & 0 & 0 \end{pmatrix}.
$$

  主元列为第 $1, 3$ 列，自由列为第 $2, 4$ 列。因此 $\operatorname{rank} A = 2$，$\dim\ker A = 4 - 2 = 2$。四大基本子空间各取一组基：

- **列空间 $C(A)$**（取原矩阵主元列）：$\bigl\{(1, 2, 1)^\top,\; (1, 3, 2)^\top\bigr\}$；
- **行空间 $C(A^\top)$**（取 RREF 非零行）：$\bigl\{(1, 2, 0, 1)^\top,\; (0, 0, 1, 2)^\top\bigr\}$；
- **零空间 $N(A)$**（令自由变量 $(x_2, x_4) = (1, 0)$ 与 $(0, 1)$）：$\bigl\{(-2, 1, 0, 0)^\top,\; (-1, 0, -2, 1)^\top\bigr\}$；
- **左零空间 $N(A^\top)$**（需与 $C(A)$ 两基向量均垂直，解 $y_1 + 2y_2 + y_3 = 0,\; y_1 + 3y_2 + 2y_3 = 0$ 得 $y_2 = -y_3,\; y_1 = y_3$）：$\bigl\{(1, -1, 1)^\top\bigr\}$。

  （校验：$(1, -1, 1) A = (0, 0, 0, 0)$，正确。）

### 6.2

**(a)** $\det A = 2 \cdot 2 - 1 \cdot 1 = 3$，故单位正方形被映为面积为 $3$ 的平行四边形（且保持定向）。逆矩阵为

$$
A^{-1} = \frac{1}{3}\begin{pmatrix} 2 & -1 \\ -1 & 2 \end{pmatrix}.
$$

  **(b)** 求 $P^{-1} = \frac{1}{-2}\begin{pmatrix} -1 & -1 \\ -1 & 1 \end{pmatrix} = \frac{1}{2}\begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}$。直接计算 $AP$ 的两列：$A(1, 1)^\top = (3, 3)^\top = 3(1, 1)^\top$，$A(1, -1)^\top = (1, -1)^\top$，故

$$
P^{-1} A P = \begin{pmatrix} 3 & 0 \\ 0 & 1 \end{pmatrix}.
$$

  从而

$$
A^{10} = P \begin{pmatrix} 3^{10} & 0 \\ 0 & 1 \end{pmatrix} P^{-1}
    = \frac{1}{2}\begin{pmatrix} 3^{10} + 1 & 3^{10} - 1 \\ 3^{10} - 1 & 3^{10} + 1 \end{pmatrix}
    = \begin{pmatrix} 29525 & 29524 \\ 29524 & 29525 \end{pmatrix}.
$$

  （因为 $3^{10} = 59049$。）

### 6.3

按 Gram–Schmidt 公式逐个正交化并单位化：

1. $u_1 = v_1 = (1, 1, 0)^\top$，长度 $\|u_1\| = \sqrt{2}$，故

$$
q_1 = \frac{1}{\sqrt{2}}(1, 1, 0)^\top.
$$
2. 计算 $q_1^\top v_2 = \frac{1}{\sqrt{2}}(1 \cdot 1 + 1 \cdot 0 + 0 \cdot 1) = \frac{1}{\sqrt{2}}$，于是

$$
u_2 = v_2 - (q_1^\top v_2) q_1 = (1, 0, 1)^\top - \frac{1}{2}(1, 1, 0)^\top = \left(\frac{1}{2}, -\frac{1}{2}, 1\right)^\top.
$$

    长度 $\|u_2\| = \sqrt{\frac{1}{4} + \frac{1}{4} + 1} = \sqrt{\frac{3}{2}}$，故

$$
q_2 = \frac{1}{\sqrt{6}}(1, -1, 2)^\top.
$$
3. 计算 $q_1^\top v_3 = \frac{1}{\sqrt{2}}$ 与 $q_2^\top v_3 = \frac{-1 + 2}{\sqrt{6}} = \frac{1}{\sqrt{6}}$，于是

$$
u_3 = (0, 1, 1)^\top - \frac{1}{2}(1, 1, 0)^\top - \frac{1}{6}(1, -1, 2)^\top = \left(-\frac{2}{3}, \frac{2}{3}, \frac{2}{3}\right)^\top.
$$

    单位化得

$$
q_3 = \frac{1}{\sqrt{3}}(-1, 1, 1)^\top.
$$

  核验：$q_1^\top q_2 = \frac{1-1}{2\sqrt{3}} = 0$，$q_1^\top q_3 = \frac{-1+1}{\sqrt{6}} = 0$，$q_2^\top q_3 = \frac{-1-1+2}{3\sqrt{2}} = 0$，且 $\|q_1\| = \|q_2\| = \|q_3\| = 1$。

### 6.4

**(a)** 特征方程为

$$
\det(A - \lambda I) = (4 - \lambda)(3 - \lambda) - 2 = \lambda^2 - 7\lambda + 10 = (\lambda - 5)(\lambda - 2) = 0.
$$

  两特征值为 $\lambda_1 = 5$、$\lambda_2 = 2$。

- 对 $\lambda_1 = 5$：$A - 5I = \begin{pmatrix} -1 & 1 \\ 2 & -2 \end{pmatrix}$，得特征向量 $v_1 = (1, 1)^\top$；
- 对 $\lambda_2 = 2$：$A - 2I = \begin{pmatrix} 2 & 1 \\ 2 & 1 \end{pmatrix}$，得特征向量 $v_2 = (1, -2)^\top$。

  取 $P = \begin{pmatrix} 1 & 1 \\ 1 & -2 \end{pmatrix}$，则 $P^{-1} = \frac{1}{3}\begin{pmatrix} 2 & 1 \\ 1 & -1 \end{pmatrix}$，$\Lambda = \operatorname{diag}(5, 2)$，且 $A = P\Lambda P^{-1}$。因此

$$
A^n = P \begin{pmatrix} 5^n & 0 \\ 0 & 2^n \end{pmatrix} P^{-1}
    = \frac{1}{3}\begin{pmatrix} 2 \cdot 5^n + 2^n & 5^n - 2^n \\ 2 \cdot 5^n - 2 \cdot 2^n & 5^n + 2 \cdot 2^n \end{pmatrix}.
$$

  （核验 $n = 0$ 得 $I$，$n = 1$ 得 $\begin{pmatrix} 4 & 1 \\ 2 & 3 \end{pmatrix}$。）

  **(b)** 用反证法。假设 $A$ 可对角化，则存在可逆阵 $P$ 使 $A = P\Lambda P^{-1}$。因为相似矩阵有相同的特征多项式，而对角阵 $\Lambda$ 的特征根恰为对角元，唯一特征值 $c$ 迫使 $\Lambda = cI$。从而 $A = P(cI)P^{-1} = cPP^{-1} = cI$，与题设 $A \neq cI$ 矛盾。故 $A$ 不可对角化。

### 6.5

**等价环 $(1) \implies (2) \implies (1)$ 与 $(1) \iff (3)$**：

  **(1) $\implies$ (2)**：取 $(x, y) = (1, 0)$ 立得 $a > 0$。因 $a > 0$，可对二次型配方：

$$
ax^2 + 2bxy + cy^2 = a\left(x + \frac{b}{a}y\right)^2 + \frac{ac - b^2}{a}\, y^2.
$$

  再取 $(x, y) = (-b/a, 1) \neq (0, 0)$，第一项消失，故 $\frac{ac - b^2}{a} > 0$，乘正数 $a$ 得 $ac - b^2 > 0$。

  **(2) $\implies$ (1)**：由上述同一配方，因 $a > 0$ 且 $\frac{ac - b^2}{a} > 0$，两平方项之和非负；且仅当 $y = 0$ 与 $x + \frac{b}{a}y = 0$ 同时成立（即 $(x, y) = (0, 0)$）时才为 $0$。

  **(1) $\iff$ (3)**：由实对称矩阵谱定理，存在正交阵 $Q$ 使 $A = Q\operatorname{diag}(\lambda_1, \lambda_2) Q^\top$。令 $(u, v)^\top = Q^\top (x, y)^\top$（正交变换保持非零性），则 $ax^2+2bxy+cy^2 = \lambda_1 u^2 + \lambda_2 v^2$。该和在 $(u, v) \neq (0, 0)$ 上恒正，显然当且仅当 $\lambda_1 > 0$ 且 $\lambda_2 > 0$。

  **Rayleigh 商界**：对一般 $n$ 阶实对称阵 $A = Q\Lambda Q^\top$（特征值按 $\lambda_{\min} = \lambda_1 \le \cdots \le \lambda_n = \lambda_{\max}$ 排序），任取 $x \neq 0$ 并令 $y = Q^\top x$。因为正交阵保长度，有 $y^\top y = x^\top Q Q^\top x = x^\top x > 0$，从而

$$
x^\top A x = y^\top \Lambda y = \sum_{i=1}^n \lambda_i y_i^2.
$$

  用 $\lambda_{\min} \le \lambda_i \le \lambda_{\max}$ 逐项放缩（因 $y_i^2 \ge 0$）：

$$
\lambda_{\min}\sum_{i=1}^n y_i^2 \le \sum_{i=1}^n \lambda_i y_i^2 \le \lambda_{\max}\sum_{i=1}^n y_i^2.
$$

  两边除以正数 $\sum y_i^2 = x^\top x$ 即得 $\lambda_{\min} \le \frac{x^\top A x}{x^\top x} \le \lambda_{\max}$（在相应特征向量处取等）。

### 6.6

下面 Python（NumPy）脚本依次验证秩–零化度定理与子空间正交性、手写 Gram–Schmidt 正交化，以及行列式乘法与迹循环性。

```python
import numpy as np
from scipy.linalg import null_space

rng = np.random.default_rng(123)
# (a) 构造 4x6, rank=3 随机矩阵: U(4x3) @ V(3x6)
A = rng.normal(size=(4, 3)) @ rng.normal(size=(3, 6))
r = np.linalg.matrix_rank(A)
N = null_space(A)
print(f"rank={r}, nullity={N.shape[1]}, sum={r + N.shape[1]} (n=6)")
print("max |A @ N|:", f"{np.max(np.abs(A @ N)):.2e}")

# (b) 手写 Gram-Schmidt
def gram_schmidt(cols):
    Q = []
    for v in cols:
        u = v.astype(float).copy()
        for q in Q:
            u -= np.dot(q, v) * q
        Q.append(u / np.linalg.norm(u))
    return np.column_stack(Q)

V = rng.normal(size=(4, 4))
Q = gram_schmidt([V[:, j] for j in range(4)])
print("GS ||Q^T Q - I||_max:", f"{np.max(np.abs(Q.T @ Q - np.eye(4))):.2e}")

# (c) 20 对随机 5x5 矩阵
det_err, tr_err = 0.0, 0.0
for _ in range(20):
    X, Y = rng.normal(size=(5, 5)), rng.normal(size=(5, 5))
    det_err = max(det_err, abs(np.linalg.det(X @ Y) - np.linalg.det(X) * np.linalg.det(Y)))
    tr_err = max(tr_err, abs(np.trace(X @ Y) - np.trace(Y @ X)))
print(f"max |det(XY)-det(X)det(Y)|={det_err:.2e}, max |tr(XY)-tr(YX)|={tr_err:.2e}")
```

  运行结果显示：$\operatorname{rank} A = 3$、$\dim N(A) = 3$，两者之和恰为 $6$，且 $\|AN\|_{\max}$ 处于 $10^{-15}$ 量级；手写 Gram–Schmidt 矩阵满足 $\|Q^\top Q - I_4\|_{\max} < 10^{-15}$；全部 $20$ 对随机矩阵满足 $\det(XY) = \det X \det Y$ 与 $\operatorname{tr}(XY) = \operatorname{tr}(YX)$ 至浮点精度。

## 第 7 章

### 7.1

**必要性（$\Rightarrow$）**：设 $A, B, C, D$ 按顺序共圆。$\angle A$ 是弧 $\widehat{BCD}$ 所对圆周角，等于其圆心角的一半；$\angle C$ 是弧 $\widehat{DAB}$ 所对圆周角，也等于其圆心角的一半。两段弧拼满整个圆周（圆心角之和 $360^\circ$），故 $\angle A + \angle C = \frac{1}{2}\cdot 360^\circ = 180^\circ$。

  **充分性（$\Leftarrow$）**：设凸四边形满足 $\angle A + \angle C = 180^\circ$；由凸四边形内角和为 $360^\circ$，亦得 $\angle B + \angle D = 180^\circ$。作 $\triangle ABC$ 的外接圆 $\Gamma$。因四边形为凸，射线 $BD$ 先穿过弦 $AC$，再交 $\Gamma$ 于另一点 $D'$，且 $ABCD'$ 顺次共圆，由必要性知 $\angle AD'C = 180^\circ - \angle B = \angle ADC$。假设 $D \neq D'$：

- 若 $D$ 在 $\Gamma$ 外部，则 $D'$ 严格位于 $\triangle ACD$ 内部。对 $\triangle ADD'$ 与 $\triangle CDD'$ 分别用外角定理再相加，得 $\angle AD'C > \angle ADC$，矛盾。
- 若 $D$ 在 $\Gamma$ 内部，则 $D$ 严格位于 $\triangle ACD'$ 内部，同理得 $\angle ADC > \angle AD'C$，矛盾。

  两种情况均矛盾，故 $D$ 必落在 $\Gamma$ 上，四点共圆。

### 7.2

取 $O_1 = (0, 0)$、$O_2 = (d, 0)$（$d > R_1 + R_2$）。动点 $P = (x, y)$ 位于根轴上当且仅当等幂：

$$
(x^2 + y^2) - R_1^2 = (x - d)^2 + y^2 - R_2^2.
$$

  消去 $x^2 + y^2$ 并展开 $(x - d)^2 = x^2 - 2dx + d^2$：

$$
-R_1^2 = -2dx + d^2 - R_2^2 \;\Longrightarrow\; 2dx = d^2 + R_1^2 - R_2^2.
$$

  解出垂直于 $x$ 轴的直线：

$$
x = \frac{d^2 + R_1^2 - R_2^2}{2d} = \frac{d}{2} + \frac{R_1^2 - R_2^2}{2d}.
$$

  令 $d_1 = x$ 与 $d_2 = d - x$ 分别为根轴到 $O_1, O_2$ 的有向距离，则 $d_1^2 - d_2^2 = (d_1 - d_2)(d_1 + d_2) = (2x - d)d = R_1^2 - R_2^2$。当 $R_1 > R_2$ 时，$x > d/2$，说明根轴位于连心线中点偏小圆 $O_2$ 一侧，即大圆圆心 $O_1$ 离根轴更远。

### 7.3

**三条中线共点**：设 $D, E, F$ 为 $BC, CA, AB$ 中点，则 $\frac{BD}{DC} = \frac{CE}{EA} = \frac{AF}{FB} = 1$（均为内分点，符号为正），乘积为 $1\cdot 1\cdot 1 = 1$。由 Ceva 定理逆命题，三条中线共点（即重心 $G$）。

  **三条内角平分线共点**：先证内角平分线定理：设 $AD$ 平分 $\angle A$ 交 $BC$ 于 $D$，记 $D$ 到 $AB, AC$ 的等距为 $h$。用两种方法算面积比：

$$
\frac{BD}{DC} = \frac{S_{\triangle ABD}}{S_{\triangle ACD}} = \frac{\frac{1}{2} AB \cdot h}{\frac{1}{2} AC \cdot h} = \frac{AB}{AC} = \frac{c}{b}.
$$

  同理 $\frac{CE}{EA} = \frac{a}{c}$、$\frac{AF}{FB} = \frac{b}{a}$。三者连乘为 $\frac{c}{b}\cdot\frac{a}{c}\cdot\frac{b}{a} = 1$，由 Ceva 逆命题得三条内角平分线共点（即内心 $I$）。

  **Menelaus 数值例子**：取 $A = (0, 3), B = (0, 0), C = (3, 0)$。取直线 $y = 1$：它交 $AB$ 于内分点 $F = (0, 1)$，交 $AC$ 于内分点 $E = (2, 1)$，与 $BC$（$x$ 轴）平行；改取直线 $y = x - 1$：

- 交 $BC$（$y = 0$）于 $D = (1, 0)$，有 $\frac{\overline{BD}}{\overline{DC}} = \frac{1}{2}$；
- 交 $AC$（$x + y = 3$）于 $E = (2, 1)$，有 $\frac{\overline{CE}}{\overline{EA}} = \frac{1}{2}$；
- 交 $AB$（$x = 0$）延长线于外分点 $F = (0, -1)$，有 $\frac{\overline{AF}}{\overline{FB}} = \frac{-4}{1} = -4$。

  三比连乘为 $\frac{1}{2} \cdot \frac{1}{2} \cdot (-4) = -1$，与 Menelaus 定理严格吻合。

### 7.4

**(1) 正三角形结论**：因 $A, B, P, C$ 按顺时针/逆时针依次共圆（$P$ 在劣弧 $\widehat{BC}$ 上），$ABPC$ 为圆内接四边形，对角线为 $PA$ 与 $BC$。由 Ptolemy 定理：

$$
AB \cdot PC + AC \cdot PB = PA \cdot BC.
$$

  因 $\triangle ABC$ 为正三角形，$AB = BC = CA > 0$，两边约去此公共边长即得 $PC + PB = PA$。

  **(2) 推导正弦和角公式**：设锐角 $\alpha, \beta$ 满足 $\alpha + \beta < \pi$，作直径为 $AC = 1$ 的圆。在直径两侧各取一点 $B, D$，使 $\angle BAC = \alpha$、$\angle CAD = \beta$。因直径所对圆周角为直角：

- 在 $\mathrm{Rt}\triangle ABC$ 中：$BC = \sin\alpha$、$AB = \cos\alpha$；
- 在 $\mathrm{Rt}\triangle ADC$ 中：$CD = \sin\beta$、$AD = \cos\beta$；
- 在 $\triangle ABD$ 中，弦 $BD$ 所对圆周角为 $\angle BAD = \alpha + \beta$，由正弦定理（外接圆直径 $2R = 1$）得 $BD = 1 \cdot \sin(\alpha + \beta) = \sin(\alpha + \beta)$。

  对圆内接四边形 $ABCD$ 应用 Ptolemy 定理：$AB \cdot CD + BC \cdot AD = AC \cdot BD$，代入各边长立得

$$
\cos\alpha\sin\beta + \sin\alpha\cos\beta = 1 \cdot \sin(\alpha + \beta).
$$

  若把 $B,D$ 放在直径同侧，取 $\alpha>\beta$，则四点依次为 $A,B,D,C$。此时 $BC\cdot AD=AB\cdot CD+BD\cdot AC$，得到 $\sin(\alpha-\beta)=\sin\alpha\cos\beta-\cos\alpha\sin\beta$。由奇偶性和连续性，两式涵盖两角都在 $[-\pi/2,\pi/2]$ 的情形。任一角加上 $\pi$ 时等式两边同时变号，故公式对任意实数角成立。

### 7.5

**(1) 凸球面 $n$-边形面积**：在凸球面 $n$-边形内部任取一点 $P$，用大圆弧将 $P$ 与全部 $n$ 个顶点相连，将多边形剖分为 $n$ 个球面三角形。这 $n$ 个三角形的所有内角总和，等于原 $n$-边形的内角之和 $\sum_{i=1}^n \alpha_i$ 加上顶点 $P$ 处围满一圈的周角 $2\pi$。对每个三角形应用 Girard 定理并求和：

$$
S = R^2\left[\left(\sum_{i=1}^n \alpha_i + 2\pi\right) - n\pi\right]
      = R^2\left(\sum_{i=1}^n \alpha_i - (n - 2)\pi\right).
$$

  （亦可用“从单一顶点连 $n - 3$ 条大圆对角线分成 $n - 2$ 个球面三角形”直接累加角盈。）

  **(2) 导出球面 Euler 公式 $V - E + F = 2$**：将单位球（$R = 1$）密铺为 $F$ 个凸球面多边形（边数分别为 $n_1, \dots, n_F$），共 $V$ 个顶点、$E$ 条大圆棱。将所有面的 Girard 面积公式相加：

$$
4\pi = \sum_{f=1}^F S_f = \sum_{f=1}^F \left(\sum_{\text{面 } f \text{ 的角}} \alpha - (n_f - 2)\pi\right).
$$

  按两个角度重数：(a) 每个顶点周围的一圈内角之和恰为 $2\pi$，故所有内角总和为 $2\pi V$；(b) 每条大圆棱被两个面共享，故 $\sum_{f=1}^F n_f = 2E$。代入上式得

$$
4\pi = 2\pi V - 2\pi E + 2\pi F.
$$

  两边除以 $2\pi$，立得 $V - E + F = 2$。

### 7.6

下面 Python（NumPy）脚本依次检验 Euler 线、Ptolemy 等式与不等式，以及随机球面三角形的角盈。

```python
import math, numpy as np

rng = np.random.default_rng(2026)

# (a) 10 个随机三角形 Euler 线
max_euler_err = 0.0
for _ in range(10):
    A, B, C = rng.uniform(-5, 5, size=(3, 2))
    while abs((B[0] - A[0]) * (C[1] - A[1]) - (B[1] - A[1]) * (C[0] - A[0])) < 0.5:
        A, B, C = rng.uniform(-5, 5, size=(3, 2))
    G = (A + B + C) / 3.0
    M = np.vstack([2 * (B - A), 2 * (C - A)])
    rhs = np.array([np.dot(B, B) - np.dot(A, A), np.dot(C, C) - np.dot(A, A)])
    O = np.linalg.solve(M, rhs)
    H = np.linalg.solve(np.vstack([C - B, C - A]),
                        [(C - B) @ A, (C - A) @ B])
    max_euler_err = max(max_euler_err, float(np.linalg.norm((H - O) - 3 * (G - O))))
print("max ||OH - 3*OG|| over 10 triangles:", f"{max_euler_err:.2e}")

# (b) Ptolemy 圆内接与扰动
angs = np.sort(rng.uniform(0, 2 * math.pi, size=4))
pts = np.column_stack([np.cos(angs), np.sin(angs)])
def ptolemy_gap(P):
    d = lambda i, j: float(np.linalg.norm(P[i] - P[j]))
    return (d(0, 1) * d(2, 3) + d(1, 2) * d(3, 0)) - d(0, 2) * d(1, 3)
print("cyclic Ptolemy gap:", f"{ptolemy_gap(pts):.2e}")
pts_out = pts.copy()
pts_out[0] *= 1.4
print("non-cyclic Ptolemy gap:", f"{ptolemy_gap(pts_out):.6f}")

# (c) 5 个随机球面三角形
def sph_angle(u, v, w):
    n1 = np.cross(u, v); n1 /= np.linalg.norm(n1)
    n2 = np.cross(u, w); n2 /= np.linalg.norm(n2)
    return math.acos(float(np.clip(np.dot(n1, n2), -1.0, 1.0)))

for k in range(5):
    while True:
        pts3 = rng.normal(size=(3, 3))
        pts3 /= np.linalg.norm(pts3, axis=1, keepdims=True)
        if abs(np.linalg.det(pts3)) >= 0.1:
            break
    u, v, w = pts3
    ex = sph_angle(u, v, w) + sph_angle(v, w, u) + sph_angle(w, u, v) - math.pi
    print(f"sph tri {k+1}: excess = {ex:.6f} > 0 ({ex > 0})")
```

  运行结果显示：$10$ 个随机三角形的 Euler 线向量关系误差约 $10^{-15}$；圆内接四边形的 Ptolemy 差值为浮点零（约 $10^{-16}$），而将一点径向拉出至 $1.4$ 倍后差值严格为正；所有非退化随机球面三角形的角盈均严格大于 $0$。

## 第 8 章

### 8.1

**(a)** 利用余弦差角与正切和角公式：

$$
\begin{aligned}
\cos 15^\circ &= \cos(45^\circ - 30^\circ) = \cos 45^\circ\cos 30^\circ + \sin 45^\circ\sin 30^\circ \\
                  &= \frac{\sqrt{2}}{2}\cdot\frac{\sqrt{3}}{2} + \frac{\sqrt{2}}{2}\cdot\frac{1}{2} = \frac{\sqrt{6} + \sqrt{2}}{4}.
\end{aligned}
$$


$$
\tan 75^\circ = \tan(45^\circ + 30^\circ) = \frac{1 + \frac{1}{\sqrt{3}}}{1 - \frac{1}{\sqrt{3}}} = \frac{\sqrt{3} + 1}{\sqrt{3} - 1} = \frac{(\sqrt{3} + 1)^2}{2} = 2 + \sqrt{3}.
$$

  **(b)** 令 $u = \frac{\alpha + \beta}{2}$、$v = \frac{\alpha - \beta}{2}$，则 $\alpha = u + v$、$\beta = u - v$。展开正弦和差公式并相加：

$$
\begin{aligned}
\sin\alpha + \sin\beta &= \sin(u + v) + \sin(u - v) \\
                           &= (\sin u\cos v + \cos u\sin v) + (\sin u\cos v - \cos u\sin v) \\
                           &= 2\sin u\cos v = 2\sin\frac{\alpha+\beta}{2}\cos\frac{\alpha-\beta}{2}.
\end{aligned}
$$

### 8.2

由余弦定理：

$$
c^2 = a^2 + b^2 - 2ab\cos 60^\circ = 25 + 49 - 2\cdot 5\cdot 7\cdot\frac{1}{2} = 74 - 35 = 39 \;\Longrightarrow\; c = \sqrt{39}.
$$

  由正弦定理：

$$
2R = \frac{c}{\sin C} = \frac{\sqrt{39}}{\sqrt{3}/2} = 2\sqrt{13} \;\Longrightarrow\; R = \sqrt{13}.
$$

  面积双重核验：

- 正弦公式：$S = \frac{1}{2}\cdot 5\cdot 7\cdot\frac{\sqrt{3}}{2} = \frac{35\sqrt{3}}{4}$；
- Heron 公式：半周长 $s = \frac{12 + \sqrt{39}}{2}$，计算

$$
s(s - c) = \frac{144 - 39}{4} = \frac{105}{4}, \qquad (s - a)(s - b) = \frac{\sqrt{39} + 2}{2}\cdot\frac{\sqrt{39} - 2}{2} = \frac{39 - 4}{4} = \frac{35}{4}.
$$

    相乘开方：$S = \sqrt{\frac{105\cdot 35}{16}} = \sqrt{\frac{3\cdot 35^2}{16}} = \frac{35\sqrt{3}}{4}$，完全一致。

### 8.3

**(a) 推导标准椭圆方程**：设 $P = (x, y)$，则 $PF = \sqrt{(x - c)^2 + y^2}$，$d(P, \ell) = \left|x - \frac{a^2}{c}\right|$。由 $PF^2 = e^2 d(P, \ell)^2$（$e = c/a$）：

$$
(x - c)^2 + y^2 = \frac{c^2}{a^2}\left(x - \frac{a^2}{c}\right)^2 = \frac{c^2}{a^2} x^2 - 2cx + a^2.
$$

  两边消去交叉项 $-2cx$ 并整理：

$$
\left(1 - \frac{c^2}{a^2}\right) x^2 + y^2 = a^2 - c^2.
$$

  令 $b^2 \coloneqq a^2 - c^2 > 0$，则 $\frac{b^2}{a^2} x^2 + y^2 = b^2$，两边同除 $b^2$ 即得 $\frac{x^2}{a^2} + \frac{y^2}{b^2} = 1$。

  **(b) 抛物线光学反射**：切线 $y_0 y = 2p(x + x_0)$（隐函数求导 $2yy' = 4p \implies y' = \frac{2p}{y_0}$，代入 $y - y_0 = \frac{2p}{y_0}(x - x_0)$ 并用 $y_0^2 = 4px_0$ 化简即得）令 $y = 0$ 得 $x = -x_0$，即与 $x$ 轴交于 $Q = (-x_0, 0)$。

  比较 $PF$ 与 $QF$：由抛物线定义 $PF = d(P, x = -p) = x_0 + p$；而 $Q = (-x_0, 0)$ 到焦点 $F = (p, 0)$ 的距离也是 $QF = p - (-x_0) = x_0 + p$（因 $x_0 \ge 0, p > 0$）。故 $\triangle PQF$ 为等腰三角形，$\angle QPF = \angle PQF$。又因水平射线（平行于 $x$ 轴向右）与切线 $QP$ 的同位角恰好等于 $\angle PQF$，从而焦点入射光线 $FP$ 与水平反射光线和切线 $QP$ 夹角相等，符合反射定律。

### 8.4

**(a) $xy = 1$**：这里 $A = C = 0,\; B = 1$，故判别式 $B^2 - 4AC = 1 > 0$，为**双曲型**。由 $\cot 2\theta = 0$ 取逆时针旋转角 $\theta = \frac{\pi}{4}$：

$$
x = \frac{u - v}{\sqrt{2}}, \qquad y = \frac{u + v}{\sqrt{2}}.
$$

  代入 $xy = 1$ 得 $\frac{u^2 - v^2}{2} = 1$，即标准等轴双曲线方程

$$
\frac{u^2}{2} - \frac{v^2}{2} = 1.
$$

  **(b) $x^2 - 4xy + 4y^2 - 6x + 12y + 5 = 0$**：这里 $A = 1,\; B = -4,\; C = 4$，故 $B^2 - 4AC = 16 - 16 = 0$，属于**抛物型**。注意到一次与二次项恰好能整体打包成关于 $t \coloneqq x - 2y$ 的二次式：

$$
(x - 2y)^2 - 6(x - 2y) + 5 = 0 \;\Longleftrightarrow\; (x - 2y - 1)(x - 2y - 5) = 0.
$$

  这是一个退化情形，表示**两条平行直线** $x - 2y = 1$ 与 $x - 2y = 5$。若做正交旋转 $u = \frac{x - 2y}{\sqrt{5}},\; v = \frac{2x + y}{\sqrt{5}}$，化为 $5u^2 - 6\sqrt{5}\,u + 5 = 0$，即 $(u - \frac{1}{\sqrt{5}})(u - \sqrt{5}) = 0$。

### 8.5

**(a) Lagrange 恒等式**：直接按坐标展开

$$
\|u \times v\|^2 = (u_2 v_3 - u_3 v_2)^2 + (u_3 v_1 - u_1 v_3)^2 + (u_1 v_2 - u_2 v_1)^2,
$$


$$
(u \cdot v)^2 = (u_1 v_1 + u_2 v_2 + u_3 v_3)^2.
$$

  相加后交叉项 $-2u_2 u_3 v_2 v_3$ 与 $+2u_2 u_3 v_2 v_3$ 等三对两两完全抵消，恰余

$$
\sum_{i=1}^3 \sum_{j=1}^3 u_i^2 v_j^2 = (u_1^2 + u_2^2 + u_3^2)(v_1^2 + v_2^2 + v_3^2) = \|u\|^2 \|v\|^2.
$$

  **(b) BAC–CAB 与 Jacobi 恒等式**：按叉积双线性与旋转不变性（右手正交变换保持叉积与点积），若 $v = 0$ 或 $v, w$ 共线则两边同为零。否则取右手标准正交基使 $v = (a, 0, 0)$、$w = (b, c, 0)$，设 $u = (u_1, u_2, u_3)$。先算 $v \times w = (0, 0, ac)$，再算

$$
u \times (v \times w) = (u_2 ac,\; -u_1 ac,\; 0).
$$

  右边 $(u \cdot w)v - (u \cdot v)w = (u_1 b + u_2 c)(a, 0, 0) - (u_1 a)(b, c, 0) = (u_2 ac,\; -u_1 ac,\; 0)$。两者完全相等。

  将该公式循环轮换三次相加：

$$
\bigl[(u\cdot w)v - (u\cdot v)w\bigr] + \bigl[(v\cdot u)w - (v\cdot w)u\bigr] + \bigl[(w\cdot v)u - (w\cdot u)v\bigr] = \mathbf{0},
$$

  六项两两抵消，立得 Jacobi 恒等式。

  **(c) 异面直线距离**：向量 $n \coloneqq v_1 \times v_2 \neq 0$ 同时垂直于 $L_1$ 与 $L_2$，因此公垂线必然平行于 $n$。连接两直线上任意两点 $P_1 \in L_1$ 与 $P_2 \in L_2$ 的向量 $P_2 - P_1$，在公垂线方向 $n / \|n\|$ 上的投影长度恰为两平行平面（各含一条直线且法向为 $n$）的间距，即

$$
d = \frac{|(P_2 - P_1) \cdot (v_1 \times v_2)|}{\|v_1 \times v_2\|}.
$$

### 8.6

下面 Python（NumPy）脚本完成二次曲线分类、Jacobi 恒等式测试以及异面直线距离的解析与数值核对。

```python
import numpy as np
from scipy.optimize import minimize

def classify_conic(name, A, B, C, D, E, F):
    disc = B * B - 4 * A * C
    M = np.array([[A, B / 2], [B / 2, C]], dtype=float)
    vals, Q = np.linalg.eigh(M)
    if Q[0, 0] < 0:
        Q[:, 0] *= -1
    Q[:, 1] *= np.sign(np.linalg.det(Q))
    lin = Q.T @ [D, E]  # (x,y) = Q @ (u,v)
    kind = "ellipse" if disc < -1e-12 else ("parabola" if abs(disc) <= 1e-12 else "hyperbola")
    print(f"{name}: disc={disc:g}, kind={kind}, eigs={np.round(vals, 4)}")

    print("  u^2, v^2, u, v, 1:", np.round(np.r_[vals, lin, F], 5))

classify_conic("xy=1", 0, 1, 0, 0, 0, -1)
classify_conic("3x^2+2xy+3y^2=8", 3, 2, 3, 0, 0, -8)
classify_conic("x^2-2xy+y^2-4x=0", 1, -2, 1, -4, 0, 0)

rng = np.random.default_rng(7)
max_jac = 0.0
for _ in range(20):
    u, v, w = rng.normal(size=(3, 3))
    j = (np.cross(u, np.cross(v, w))
         + np.cross(v, np.cross(w, u))
         + np.cross(w, np.cross(u, v)))
    max_jac = max(max_jac, float(np.linalg.norm(j)))
print("max Jacobi norm (20 trials):", f"{max_jac:.2e}")

P1, v1 = np.array([0.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0])
P2, v2 = np.array([1.0, 1.0, 2.0]), np.array([0.0, 1.0, 1.0])
n = np.cross(v1, v2)
d_exact = abs(np.dot(P2 - P1, n)) / np.linalg.norm(n)
res = minimize(lambda ts: np.linalg.norm((P1 + ts[0] * v1) - (P2 + ts[1] * v2))**2, [0.0, 0.0])
d_num = float(np.sqrt(res.fun))
print(f"skew dist exact={d_exact:.6f}, numeric={d_num:.6f}, 1/sqrt(2)={1/np.sqrt(2):.6f}")
```

  运行结果显示：转到各自的主轴坐标后，前两条曲线为双曲线 $v^2-u^2=2$ 和椭圆 $u^2+2v^2=4$。第三条化为 $2v^2-2\sqrt{2}\,u+2\sqrt{2}\,v=0$，配方得抛物线 $(v+1/\sqrt{2})^2=\sqrt{2}\,u+1/2$。全部 $20$ 组 Jacobi 恒等式误差为 $10^{-15}$ 量级；两条异面直线的解析距离与数值最小化结果均等于 $1/\sqrt{2} \approx 0.707107$（于 $t = 1, s = -1.5$ 处达到最近点 $(1, 0, 0)$ 与 $(1, -0.5, 0.5)$）。

## 第 9 章

### 9.1

将 $(0, 0)$ 代入 $T(x) = Ax + b$ 立得平移向量 $b = (1, 2)^\top$。再代入 $e_1 = (1, 0)^\top$ 与 $e_2 = (0, 1)^\top$ 得 $A$ 的两列：

$$
A e_1 = (4, 3)^\top - (1, 2)^\top = (3, 1)^\top, \qquad
    A e_2 = (2, 5)^\top - (1, 2)^\top = (1, 3)^\top.
$$

  故

$$
T\begin{pmatrix} x \\ y \end{pmatrix} = \begin{pmatrix} 3 & 1 \\ 1 & 3 \end{pmatrix}\begin{pmatrix} x \\ y \end{pmatrix} + \begin{pmatrix} 1 \\ 2 \end{pmatrix}.
$$

  面积缩放倍数为 $|\det A| = |3 \cdot 3 - 1 \cdot 1| = 8$（原三角形面积 $\frac{1}{2}$，新三角形面积为 $4$）。线段 $(0, 0)$–$(1, 0)$ 的中点为 $(\frac{1}{2}, 0)$，其像为 $T(\frac{1}{2}, 0) = (\frac{3}{2} + 1, \frac{1}{2} + 2) = (\frac{5}{2}, \frac{5}{2})$，恰等于两像点 $(1, 2)$ 与 $(4, 3)$ 的中点。

### 9.2

圆 $|z - 2| = 1$ 展开为 $|z|^2 - 2z - 2\bar{z} + 3 = 0$。代入 $z = 1/\bar{w}$ 并同乘 $|w|^2 = w\bar{w}$：

$$
1 - 2w - 2\bar{w} + 3|w|^2 = 0 \;\Longleftrightarrow\; |w|^2 - \frac{2}{3}w - \frac{2}{3}\bar{w} + \frac{1}{3} = 0.
$$

  配方得 $\left|w - \frac{2}{3}\right|^2 = \frac{4}{9} - \frac{1}{3} = \frac{1}{9}$，故像圆为

$$
\left|w - \frac{2}{3}\right| = \frac{1}{3},
$$

  即圆心为 $\frac{2}{3}$、半径为 $\frac{1}{3}$。

  原圆心 $z = 2$ 的反演点为 $w = \frac{1}{2}$。检查它到新圆心 $\frac{2}{3}$ 的距离：$\left|\frac{1}{2} - \frac{2}{3}\right| = \frac{1}{6} < \frac{1}{3}$，它严格位于像圆**内部**而非圆心处（因为圆上距原点最近点 $1$ 映为 $1$，最远点 $3$ 映为 $\frac{1}{3}$，像圆直径为 $[\frac{1}{3}, 1]$，其中点恰为 $\frac{2}{3}$）。

### 9.3

展开 $|z - z_0|^2 = r^2$ 得

$$
|z|^2 - \bar{z}_0 z - z_0 \bar{z} + (|z_0|^2 - r^2) = 0.
$$

  记 $k \coloneqq |z_0|^2 - r^2 > 0$（因 $|z_0| > r$，圆不过原点）。代入 $z = 1/\bar{w}$，有 $\bar{z}_0 z = \frac{\bar{z}_0}{\bar{w}} = \frac{\bar{z}_0 w}{|w|^2}$ 与 $z_0 \bar{z} = \frac{z_0}{w} = \frac{z_0 \bar{w}}{|w|^2}$；两边同乘 $|w|^2$ 得

$$
k|w|^2 - \bar{z}_0 w - z_0 \bar{w} + 1 = 0.
$$

  除以正数 $k$ 并配方：

$$
|w|^2 - \frac{\bar{z}_0}{k} w - \frac{z_0}{k} \bar{w} + \frac{1}{k} = 0
    \;\Longleftrightarrow\;
    \left|w - \frac{z_0}{k}\right|^2 = \frac{|z_0|^2}{k^2} - \frac{1}{k} = \frac{|z_0|^2 - k}{k^2} = \frac{r^2}{k^2}.
$$

  因此像圆是圆心为 $w_0 = \frac{z_0}{|z_0|^2 - r^2}$、半径为 $R' = \frac{r}{|z_0|^2 - r^2}$ 的圆。

  像圆与原圆完全重合（即 $w_0 = z_0$ 且 $R' = r$）当且仅当 $k = |z_0|^2 - r^2 = 1$；按勾股定理 $OT^2 + r^2 = |z_0|^2$（切线长 $OT = 1$），几何上这恰意味着**原圆 $C$ 与单位反演圆正交**。

### 9.4

**(a)** 设 $T(z) = \frac{az + b}{cz + d}$。由 $T(\infty) = -1$ 得 $\frac{a}{c} = -1$（故 $a = -c$）；由 $T(0) = 1$ 得 $\frac{b}{d} = 1$（故 $b = d$）。取归一化 $c = 1$，则 $T(z) = \frac{-z + d}{z + d}$。再代入 $T(1) = i$：

$$
\frac{-1 + d}{1 + d} = i \;\Longrightarrow\; -1 + d = i + id \;\Longrightarrow\; d(1 - i) = 1 + i \;\Longrightarrow\; d = \frac{(1 + i)^2}{2} = i.
$$

  于是

$$
T(z) = \frac{-z + i}{z + i}.
$$

  （核验：$T(0) = \frac{i}{i} = 1$，$T(1) = \frac{-1+i}{1+i} = i$，$T(\infty) = -1$。）

  **(b)** 对 $S(z) = \frac{z - i}{z + i}$，令 $z = x + iy$（$x, y \in {\mathbb{R}}$）：

$$
|z - i|^2 - |z + i|^2 = \bigl(x^2 + (y - 1)^2\bigr) - \bigl(x^2 + (y + 1)^2\bigr) = -4y.
$$

  因此：

- 当 $y = \operatorname{Im} z > 0$ 时，$|z - i|^2 < |z + i|^2$，即 $|S(z)| < 1$（且逆变换 $S^{-1}(w) = i\frac{1+w}{1-w}$ 同样将 $|w| < 1$ 映回 $\operatorname{Im} z > 0$，故是双射）；
- 当 $y = 0$（实轴）时，$|z - i| = |z + i|$，故 $|S(z)| = 1$（实轴加上 $\infty$ 映为整个单位圆周，其中 $S(\infty) = 1$）。

### 9.5

用三维叉积计算过两点 $p, q$ 的直线 $\ell = p \times q$，再计算交点。首先求出交叉直线：

$$
\begin{aligned}
AB' &= [a, 0, 1] \times [0, b', 1] = [-b', -a, ab'], \\
    A'B &= [0, a', 1] \times [b, 0, 1] = [a', b, -a'b].
\end{aligned}
$$

  求交点 $P = AB' \times A'B$：

$$
P = \bigl[ab(a' - b'),\; a'b'(a - b),\; aa' - bb'\bigr].
$$

  对称地替换字母得到 $Q = (AC')\cap(A'C)$ 与 $R = (BC')\cap(B'C)$：

$$
\begin{aligned}
Q &= \bigl[ac(a' - c'),\; a'c'(a - c),\; aa' - cc'\bigr], \\
    R &= \bigl[bc(b' - c'),\; b'c'(b - c),\; bb' - cc'\bigr].
\end{aligned}
$$

  验证 $P, Q, R$ 共线等价于证明三阶行列式

$$
D = \det\begin{pmatrix}
      ab(a'-b') & a'b'(a-b) & aa'-bb' \\
      ac(a'-c') & a'c'(a-c) & aa'-cc' \\
      bc(b'-c') & b'c'(b-c) & bb'-cc'
    \end{pmatrix} = 0.
$$

  因各点异于 $O$，有 $a, b, c, a', b', c' \neq 0$。将第一列除以 $abc$，第二列除以 $a'b'c'$，等价于验证

$$
\widetilde{D} = \det\begin{pmatrix}
      \frac{a'-b'}{c} & \frac{a-b}{c'} & aa'-bb' \\
      \frac{a'-c'}{b} & \frac{a-c}{b'} & aa'-cc' \\
      \frac{b'-c'}{a} & \frac{b-c}{a'} & bb'-cc'
    \end{pmatrix} = 0.
$$

  将第 $1, 2, 3$ 行分别乘以非零系数 $cc'$, $-bb'$, $aa'$ 后相加，逐列检查：

- **第一列**：$c'(a'-b') - b'(a'-c') + a'(b'-c') = c'a' - c'b' - b'a' + b'c' + a'b' - a'c' = 0$；
- **第二列**：$c(a-b) - b(a-c) + a(b-c) = ca - cb - ba + bc + ab - ac = 0$；
- **第三列**：$cc'(aa'-bb') - bb'(aa'-cc') + aa'(bb'-cc') = aa'cc' - bb'cc' - aa'bb' + bb'cc' + aa'bb' - aa'cc' = 0$。

  三列全部精确为零，说明矩阵三行线性相关，故 $\widetilde{D} = 0$，从而 $\det(P, Q, R) = 0$，$P, Q, R$ 三点共线。

### 9.6

下面 Python（NumPy）脚本完成 Pappus 三交点共线检验、Cayley 变换映射上半平面到单位圆盘，以及圆反演圆周验证。

```python
import cmath, math, numpy as np

rng = np.random.default_rng(99)

# (a) 10 组随机 Pappus 构型验证 det(P, Q, R) = 0
max_det = 0.0
for _ in range(10):
    a, b, c, ap, bp, cp = rng.uniform(0.5, 4.0, size=6)
    A, B, C = np.array([a, 0, 1]), np.array([b, 0, 1]), np.array([c, 0, 1])
    Ap, Bp, Cp = np.array([0, ap, 1]), np.array([0, bp, 1]), np.array([0, cp, 1])
    P = np.cross(np.cross(A, Bp), np.cross(Ap, B))
    Q = np.cross(np.cross(A, Cp), np.cross(Ap, C))
    R = np.cross(np.cross(B, Cp), np.cross(Bp, C))
    max_det = max(max_det, abs(float(np.linalg.det(np.vstack([P, Q, R])))))
print("Pappus max |det(P,Q,R)| (10 trials):", f"{max_det:.2e}")

# (b) Cayley 变换 S(z) = (z - i) / (z + i)
S = lambda z: (z - 1j) / (z + 1j)
uhp = rng.uniform(-5, 5, size=20) + 1j * rng.uniform(0.1, 5, size=20)
real_axis = np.linspace(-10, 10, 10)
print("UHP all inside unit disk:", all(abs(S(z)) < 1.0 for z in uhp))
print("real axis max ||S(x)|-1|:", f"{max(abs(abs(S(x)) - 1.0) for x in real_axis):.2e}")

# (c) 单位圆反演圆 |z - 3| = 2 -> 圆心 3/(9-4)=0.6, 半径 2/(9-4)=0.4
z0, r = 3.0 + 0j, 2.0
k = abs(z0) ** 2 - r ** 2
w0_th, R_th = z0 / k, r / k
thetas = np.linspace(0, 2 * math.pi, 100, endpoint=False)
pts = [z0 + r * cmath.exp(1j * t) for t in thetas]
invs = [1.0 / z.conjugate() for z in pts]
err = max(abs(abs(w - w0_th) - R_th) for w in invs)
print(f"inv circle center={w0_th}, R={R_th}, max radius err={err:.2e}")
```

  运行结果显示：$10$ 组随机 Pappus 构型的三交点行列式均处于浮点舍入零量级；$20$ 个上半平面随机点经 Cayley 变换后全部严格落在单位圆盘内，实轴采样点精确落在单位圆周；圆 $|z - 3| = 2$ 上 $100$ 个点的反演像到理论圆心 $0.6$ 的距离误差约为 $10^{-16}$，半径严格等于 $0.4$。

## 第 10 章

### 10.1

**(a) $\varepsilon$-$\delta$ 证明**：任给 $\varepsilon > 0$。我们要控制 $|x^2 - 9| = |x - 3|\,|x + 3| < \varepsilon$。首先约定限制 $\delta \le 1$，则只要 $|x - 3| < \delta$，就有 $2 < x < 4$，从而 $|x + 3| < 7$。因此取

$$
\delta \coloneqq \min\!\left(1,\; \frac{\varepsilon}{7}\right) > 0.
$$

  当 $0 < |x - 3| < \delta$ 时，

$$
|x^2 - 9| = |x - 3|\,|x + 3| < \frac{\varepsilon}{7} \cdot 7 = \varepsilon.
$$

  证毕。

  **(b) 计算极限**：利用半角恒等式 $1 - \cos x = 2\sin^2\frac{x}{2}$：

$$
\lim_{x\to 0}\frac{1 - \cos x}{x^2}
    = \lim_{x\to 0}\frac{2\sin^2(x/2)}{4(x/2)^2}
    = \frac{1}{2}\left(\lim_{u\to 0}\frac{\sin u}{u}\right)^2
    = \frac{1}{2} \cdot 1^2 = \frac{1}{2}.
$$

### 10.2

**(a) 隐函数求导**：对 $x^3 + y^3 = 6xy$ 两边关于 $x$ 求导（视 $y = y(x)$）：

$$
3x^2 + 3y^2 y' = 6y + 6x y' \;\Longrightarrow\; (y^2 - 2x)y' = 2y - x^2.
$$

  代入点 $(3, 3)$ 得 $(9 - 6)y' = 6 - 9$，即 $3y' = -3$，故斜率 $y' = -1$。切线方程为

$$
y - 3 = -1\cdot(x - 3) \;\Longleftrightarrow\; x + y = 6.
$$

  **(b) 极限与反例剖析**：当 $x > 1$ 时分子分母同除 $x$：

$$
\frac{x + \cos x}{x - \sin x} = \frac{1 + \frac{\cos x}{x}}{1 - \frac{\sin x}{x}}.
$$

  因 $|\cos x| \le 1, |\sin x| \le 1$，当 $x \to \infty$ 时 $\frac{\cos x}{x} \to 0$ 且 $\frac{\sin x}{x} \to 0$，故原极限等于 $\frac{1 + 0}{1 - 0} = 1$。若盲目套用 L'Hôpital 法则，导数之比为 $\frac{1 - \sin x}{1 - \cos x}$——分母在 $x = 2k\pi$ 处周期性为零（甚至连“分母导数非零”的条件都违背），且比值在 $[0, +\infty)$ 上剧烈震荡无极限，因此不能使用。

### 10.3

**(a)** 令 $f(x) = e^x - 1 - x$，则 $f'(x) = e^x - 1$。当 $x < 0$ 时 $f'(x) < 0$（递减），当 $x > 0$ 时 $f'(x) > 0$（递增）。因此 $x = 0$ 是全局唯一最小值点，故对所有 $x \in {\mathbb{R}}$ 有 $f(x) \ge f(0) = 0$，即 $e^x \ge 1 + x$。

  **(b)** 对 (a) 中的不等式代换 $x \mapsto \ln t$（$t > 0$），立得 $t \ge 1 + \ln t$，即 $\ln t \le t - 1$。（亦可用 $h(x) = x - 1 - \ln x$，$h'(x) = 1 - \frac{1}{x}$ 在 $(0, 1)$ 负、$(1, \infty)$ 正，最小值 $h(1) = 0$。）

  **(c)** 对 $g(x) = \frac{\sin x}{x}$ 在 $(0, \frac{\pi}{2})$ 求导：

$$
g'(x) = \frac{x\cos x - \sin x}{x^2}.
$$

  考察分子 $\psi(x) \coloneqq x\cos x - \sin x$：$\psi(0) = 0$，且在 $(0, \frac{\pi}{2})$ 上 $\psi'(x) = \cos x - x\sin x - \cos x = -x\sin x < 0$。故 $\psi(x)$ 严格递减，从而 $\psi(x) < \psi(0) = 0$，即 $g'(x) < 0$。所以 $g(x)$ 在 $(0, \frac{\pi}{2})$ 上严格递减。

  补充连续端点值 $g(0^+) = 1$ 与 $g(\frac{\pi}{2}) = \frac{2}{\pi}$，对任意 $x \in (0, \frac{\pi}{2}]$ 有

$$
\frac{2}{\pi} \le \frac{\sin x}{x} \le 1 \;\Longrightarrow\; \frac{2}{\pi} x \le \sin x \le x,
$$

  且 $x = 0$ 时两端取等，故 Jordan 不等式在 $[0, \frac{\pi}{2}]$ 上成立。

### 10.4

**(a) 两次分部积分**：

$$
\int_0^1 x^2 e^x\,\mathrm{d} x = \bigl[x^2 e^x\bigr]_0^1 - 2\int_0^1 x e^x\,\mathrm{d} x = e - 2\left(\bigl[x e^x\bigr]_0^1 - \int_0^1 e^x\,\mathrm{d} x\right) = e - 2\bigl(e - (e - 1)\bigr) = e - 2.
$$

  **(b) 部分分式分解**：分解 $\frac{1}{x(x^2 + 1)} = \frac{A}{x} + \frac{Bx + C}{x^2 + 1}$。通分得 $1 = A(x^2 + 1) + (Bx + C)x$，令 $x = 0$ 得 $A = 1$；再比较 $x^2, x$ 系数得 $A + B = 0 \implies B = -1$、$C = 0$。故

$$
\int \frac{\mathrm{d} x}{x^3 + x} = \int \left(\frac{1}{x} - \frac{x}{x^2 + 1}\right)\mathrm{d} x = \ln|x| - \frac{1}{2}\ln(x^2 + 1) + C = \ln\frac{|x|}{\sqrt{x^2 + 1}} + C.
$$

  **(c) 反常积分**：先用分部积分求原函数（取 $u = \ln x,\; \mathrm{d} v = x^{-2}\,\mathrm{d} x,\; v = -x^{-1}$）：

$$
\int_1^R \frac{\ln x}{x^2}\,\mathrm{d} x = \left[-\frac{\ln x}{x}\right]_1^R + \int_1^R \frac{\mathrm{d} x}{x^2} = -\frac{\ln R}{R} + \left(1 - \frac{1}{R}\right).
$$

  由习题 10.3(b)，$0\le \ln R=2\ln\sqrt R\le 2(\sqrt R-1)$，故 $\ln R/R\to 0$。故该反常积分收敛，精确值为 $1$。

### 10.5

**(a) 递推与连乘式**：对 $n \ge 2$，将 $\sin^n x = \sin^{n-1} x \cdot \sin x$ 分部积分（取 $u = \sin^{n-1} x,\; \mathrm{d} v = \sin x\,\mathrm{d} x,\; v = -\cos x$）：

$$
\begin{aligned}
I_n &= \bigl[-\sin^{n-1} x \cos x\bigr]_0^{\pi/2} + (n - 1)\int_0^{\pi/2} \sin^{n-2} x \cos^2 x\,\mathrm{d} x \\
        &= 0 + (n - 1)\int_0^{\pi/2} \sin^{n-2} x (1 - \sin^2 x)\,\mathrm{d} x \\
        &= (n - 1)(I_{n-2} - I_n).
\end{aligned}
$$

  移项合并得 $n I_n = (n - 1) I_{n-2}$，即 $I_n = \frac{n - 1}{n} I_{n-2}$。初值为 $I_0 = \int_0^{\pi/2} 1\,\mathrm{d} x = \frac{\pi}{2}$ 与 $I_1 = \int_0^{\pi/2} \sin x\,\mathrm{d} x = 1$。反复递推得：

$$
I_{2k} = \frac{(2k - 1)(2k - 3)\cdots 1}{2k(2k - 2)\cdots 2}\cdot\frac{\pi}{2}, \qquad
    I_{2k+1} = \frac{2k(2k - 2)\cdots 2}{(2k + 1)(2k - 1)\cdots 3}.
$$

  **(b) Wallis 乘积**：在 $[0, \frac{\pi}{2}]$ 上 $0 \le \sin x \le 1$，故 $\sin^{2k+1} x \le \sin^{2k} x \le \sin^{2k-1} x$。积分保持不等号，得 $I_{2k+1} \le I_{2k} \le I_{2k-1}$。全除以正数 $I_{2k+1}$：

$$
1 \le \frac{I_{2k}}{I_{2k+1}} \le \frac{I_{2k-1}}{I_{2k+1}} = \frac{2k + 1}{2k} = 1 + \frac{1}{2k}.
$$

  当 $k \to \infty$ 时右端趋于 $1$，由夹逼准则知 $\lim_{k\to\infty}\frac{I_{2k}}{I_{2k+1}} = 1$。另一方面直接写出比值：

$$
\frac{I_{2k}}{I_{2k+1}} = \frac{\pi}{2}\cdot\frac{(2k+1)\bigl[(2k-1)\cdots 1\bigr]^2}{\bigl[2k\cdots 2\bigr]^2}
    = \frac{\pi}{2}\cdot\frac{2k+1}{1}\cdot\prod_{j=1}^k \frac{(2j-1)^2}{(2j)^2}.
$$

  令它与倒数配对（注意到 $\frac{1}{2k+1}\prod_{j=1}^k \frac{4j^2}{(2j-1)^2} = \prod_{j=1}^k \frac{2j}{2j-1}\cdot\frac{2j}{2j+1} = \prod_{j=1}^k \frac{4j^2}{4j^2 - 1}$）：

$$
\frac{\pi}{2} = \lim_{k\to\infty} \frac{I_{2k}}{I_{2k+1}} \cdot \prod_{j=1}^k \frac{4j^2}{4j^2 - 1} = \lim_{k\to\infty} \prod_{j=1}^k \frac{4j^2}{4j^2 - 1}.
$$

  （亦即 $\frac{\pi}{2} = \frac{2}{1}\cdot\frac{2}{3}\cdot\frac{4}{3}\cdot\frac{4}{5}\cdot\frac{6}{5}\cdot\frac{6}{7}\cdots$。）

### 10.6

下面 Python（NumPy）脚本测量三种数值积分在 $\int_0^1 e^x\,\mathrm{d} x = e - 1$ 上的经验收敛阶，并绘制（数值打印）中心差分误差随步长 $h$ 减小的 U 形曲线。

```python
import math, numpy as np

exact_I = math.e - 1.0
def quad_errors(n):
    xs = np.linspace(0.0, 1.0, n + 1)
    h = 1.0 / n
    ys = np.exp(xs)
    left = h * np.sum(ys[:-1])
    trap = h * (0.5 * ys[0] + np.sum(ys[1:-1]) + 0.5 * ys[-1])
    simp = (h / 3.0) * (ys[0] + 4 * np.sum(ys[1:-1:2]) + 2 * np.sum(ys[2:-2:2]) + ys[-1])
    return abs(left - exact_I), abs(trap - exact_I), abs(simp - exact_I)

ns = [8, 16, 32, 64]
errs = [quad_errors(n) for n in ns]
for i in range(len(ns)):
    eL, eT, eS = errs[i]
    if i == 0:
        print(f"n={ns[i]:2d}: left={eL:.2e}, trap={eT:.2e}, simp={eS:.2e}")
    else:
        pL = math.log2(errs[i-1][0] / eL)
        pT = math.log2(errs[i-1][1] / eT)
        pS = math.log2(errs[i-1][2] / eS)
        print(f"n={ns[i]:2d}: left={eL:.2e}(p={pL:.2f}), trap={eT:.2e}(p={pT:.2f}), simp={eS:.2e}(p={pS:.2f})")

x0 = 0.5
ex_d = math.exp(x0)
best_h, best_e = None, float("inf")
for k in range(1, 13):
    h = 10.0 ** (-k)
    e = abs((math.exp(x0 + h) - math.exp(x0 - h)) / (2 * h) - ex_d)
    if e < best_e:
        best_e, best_h = e, h
    print(f"h=1e-{k:2d}: err={e:.2e}")
print(f"Best central-diff h={best_h:.0e} with err={best_e:.2e}")
```

  运行结果显示：经验收敛阶在 $n = 64$ 处分别稳定逼近左矩形 $p \approx 1.00$、梯形 $p \approx 2.00$、Simpson $p \approx 4.00$（误差达 $10^{-10}$ 量级）；中心差分误差在 $h = 10^{-5}$ 或 $10^{-6}$ 处触底（约 $10^{-11}$，与双精度机器精度 $\varepsilon_{\mathrm{mach}}^{1/3} \approx 6\times 10^{-6}$ 的理论最优步长一致），步长再小误差便因舍入抵消回升。

## 第 11 章

### 11.1

1. **比值判别法**：$\frac{a_{n+1}}{a_n} = \frac{n+1}{2n} \to \frac{1}{2} < 1$，且各项为正，故**绝对收敛**。
2. **积分判别法**：$f(x) = \frac{1}{x\ln x}$ 在 $[2, \infty)$ 上正且递减。反常积分 $\int_2^R \frac{\mathrm{d} x}{x\ln x} = \ln(\ln R) - \ln(\ln 2) \to +\infty$，故级数**发散**。
3. **Leibniz 判别法**：$b_n = 1/\sqrt{n}$ 正、递减且趋于 $0$，故原级数收敛；但 $\sum |a_n| = \sum n^{-1/2}$ 为 $p = 1/2 \le 1$ 的 $p$-级数，发散。故**条件收敛**。
4. **比较判别法**：$\left|\frac{\sin n}{n^2}\right| \le \frac{1}{n^2}$，而 $\sum \frac{1}{n^2}$ 是 $p = 2 > 1$ 的收敛 $p$-级数，故原级数**绝对收敛**。

### 11.2

**(a)** 代入 $e^x = 1 + x + \frac{x^2}{2!} + \frac{x^3}{3!} + o(x^3)$：

$$
\lim_{x\to 0}\frac{e^x - 1 - x - x^2/2}{x^3}
    = \lim_{x\to 0}\frac{x^3/6 + o(x^3)}{x^3} = \frac{1}{6}.
$$

  **(b)** 分别展开至二阶：$\ln(1 + x) = x - \frac{x^2}{2} + o(x^2)$，$\sin x = x + o(x^2)$（其二阶项为 $0$，余项实际为 $-\frac{x^3}{6} + o(x^3)$）。相减得

$$
\lim_{x\to 0}\frac{\ln(1+x) - \sin x}{x^2}
    = \lim_{x\to 0}\frac{-x^2/2 + o(x^2)}{x^2} = -\frac{1}{2}.
$$

### 11.3

**(a) 逼近 $e$ 的误差界**：对 $f(t) = e^t$ 在 $[0, 1]$ 上应用 Taylor 定理（各阶导数仍为 $e^t$），存在 $\xi \in (0, 1)$ 使

$$
\left|e - \sum_{k=0}^n \frac{1}{k!}\right| = \frac{e^\xi}{(n + 1)!} < \frac{e^1}{(n + 1)!} < \frac{3}{(n + 1)!}.
$$

  由 $1<e^\xi<3$，八次及以下的误差都大于 $1/9!>10^{-6}$，九次的误差则小于 $3/10!<10^{-6}$。故最小的 $n$ 为 $9$。

  **(b) 重排交错调和级数**：将第 $k$ 组括号（$k = 1, 2, \dots$）内的前两项先合并：

$$
\frac{1}{2k - 1} - \frac{1}{4k - 2} - \frac{1}{4k}
    = \frac{1}{4k - 2} - \frac{1}{4k}
    = \frac{1}{2}\left(\frac{1}{2k - 1} - \frac{1}{2k}\right).
$$

  于是前 $m$ 个括号之和恰好等于原交错调和级数前 $2m$ 项部分和的一半：

$$
T_{3m} = \frac{1}{2}\sum_{j=1}^{2m}\frac{(-1)^{j-1}}{j} \xrightarrow{m\to\infty} \frac{1}{2}\ln 2.
$$

  又因为每组内部余下部分 $T_{3m+1} - T_{3m} = \frac{1}{2m+1} \to 0$ 与 $T_{3m+2} - T_{3m} = \frac{1}{4m+2} \to 0$，三个子列趋向同一个极限。故整个重排级数收敛于 $\frac{1}{2}\ln 2$。

### 11.4

**(a) 收敛半径与区间**：系数 $a_n = \frac{(-1)^n}{n \cdot 3^n}$，用比值法计算半径：

$$
R = \lim_{n\to\infty}\left|\frac{a_n}{a_{n+1}}\right| = \lim_{n\to\infty}\frac{(n + 1)\cdot 3}{n} = 3.
$$

  逐个检验端点：

- 当 $x = 3$ 时，级数变为 $\sum_{n=1}^\infty \frac{(-1)^n}{n}$，由 Leibniz 判别法**收敛**（条件收敛）；
- 当 $x = -3$ 时，级数变为 $\sum_{n=1}^\infty \frac{1}{n}$，为调和级数，**发散**。

  因此完整收敛区间为 $(-3, 3]$（左开右闭）。

  **(b) $\arctan x$ 与 Gregory–Leibniz 公式**：当 $|t| < 1$ 时等比级数给出 $\frac{1}{1 + t^2} = \sum_{n=0}^\infty (-1)^n t^{2n}$。在 $(-1, 1)$ 内逐项从 $0$ 积到 $x$：

$$
\arctan x = \int_0^x \frac{\mathrm{d} t}{1 + t^2} = \sum_{n=0}^\infty (-1)^n \frac{x^{2n+1}}{2n + 1}.
$$

  对端点 $x = 1$，将有限等比恒等式 $\frac{1}{1+t^2} = \sum_{n=0}^{N-1}(-1)^n t^{2n} + \frac{(-1)^N t^{2N}}{1+t^2}$ 在 $[0, 1]$ 上积分：余项绝对值不超过 $\int_0^1 t^{2N}\,\mathrm{d} t = \frac{1}{2N+1} \to 0$，故

$$
\frac{\pi}{4} = \arctan 1 = 1 - \frac{1}{3} + \frac{1}{5} - \frac{1}{7} + \cdots.
$$

### 11.5

**(a) 复指数加法律**：因 $E(z) = \sum_{m=0}^\infty \frac{z^m}{m!}$ 与 $E(w) = \sum_{k=0}^\infty \frac{w^k}{k!}$ 对任意 $z, w \in {\mathbb{C}}$ 均绝对收敛，可将乘积按总次数 $n = m + k$ 重新分组（Cauchy 乘积定理）并套用二项式定理：

$$
E(z) E(w)
    = \sum_{n=0}^\infty \sum_{m=0}^n \frac{z^m}{m!}\frac{w^{n-m}}{(n - m)!}
    = \sum_{n=0}^\infty \frac{1}{n!}\sum_{m=0}^n \binom{n}{m} z^m w^{n-m}
    = \sum_{n=0}^\infty \frac{(z + w)^n}{n!}
    = E(z + w).
$$

  **(b) 非解析光滑函数 $f(x) = e^{-1/x^2}$ ($x \neq 0$), $f(0) = 0$**：
  由 $e^u > \frac{u^{m+1}}{(m+1)!}$（$u > 0$）得 $0 < u^m e^{-u} < \frac{(m+1)!}{u} \to 0$（$u \to +\infty$）。

  对 $k \ge 0$ 用归纳法证明：当 $x \neq 0$ 时存在多项式 $P_k$ 使 $f^{(k)}(x) = P_k(1/x) e^{-1/x^2}$。$k = 0$ 取 $P_0 \equiv 1$。假设对 $k$ 成立，求导得

$$
f^{(k+1)}(x) = \left[-P_k'\!\left(\frac{1}{x}\right)\frac{1}{x^2} + P_k\!\left(\frac{1}{x}\right)\frac{2}{x^3}\right] e^{-1/x^2} = P_{k+1}\!\left(\frac{1}{x}\right) e^{-1/x^2},
$$

  其中 $P_{k+1}(t) \coloneqq -t^2 P_k'(t) + 2t^3 P_k(t)$ 仍为多项式。

  再对 $k$ 归纳证 $f^{(k)}(0) = 0$：$k = 0$ 已知。设 $f^{(k)}(0) = 0$，令 $u = 1/h^2 \to +\infty$：

$$
f^{(k+1)}(0) = \lim_{h\to 0}\frac{f^{(k)}(h) - 0}{h} = \lim_{h\to 0} \frac{1}{h} P_k\!\left(\frac{1}{h}\right) e^{-1/h^2} = 0,
$$

  因为展开后每一单项 $c_r h^{-r} e^{-1/h^2} = \pm c_r u^{r/2} e^{-u} \to 0$。故全部导数在 $0$ 处为零，Taylor 级数恒为 $0$，与 $x \neq 0$ 处的 $f(x) > 0$ 不相等。

### 11.6

下面 Python（NumPy）脚本对比 Gregory–Leibniz 与 Machin 公式逼近 $\pi$ 的误差，观察调和常数修正收敛，并对比等距节点与 Chebyshev 节点的 Runge 函数最大插值误差。

```python
import math, numpy as np

def arctan_series(x, terms):
    return sum(((-1)**k) * (x**(2*k+1)) / (2*k+1) for k in range(terms))

for m in (10, 1000):
    pi_gl = 4.0 * arctan_series(1.0, m)
    print(f"GL ({m:4d} terms): err={abs(pi_gl - math.pi):.2e}")
for m in (10, 1000):
    pi_ma = 4.0 * (4.0 * arctan_series(1.0 / 5.0, m) - arctan_series(1.0 / 239.0, m))
    print(f"Machin ({m:2d} terms): err={abs(pi_ma - math.pi):.2e}")

gamma_ref = 0.5772156649015329
H = 0.0
targets = {100, 1000, 10000, 100000}
for k in range(1, 100001):
    H += 1.0 / k
    if k in targets:
        est = H - math.log(k) - 0.5 / k
        print(f"n={k:6d}: est={est:.10f}, err={abs(est - gamma_ref):.2e}")

f_runge = lambda t: 1.0 / (1.0 + 25.0 * t * t)
grid = np.linspace(-1.0, 1.0, 401)
n = 14
eq_nodes = np.linspace(-1.0, 1.0, n + 1)
ch_nodes = np.cos((2 * np.arange(n + 1) + 1) * math.pi / (2 * (n + 1)))
eq_err = float(np.max(np.abs(np.polyval(np.polyfit(eq_nodes, f_runge(eq_nodes), n), grid) - f_runge(grid))))
ch_err = float(np.max(np.abs(np.polyval(np.polyfit(ch_nodes, f_runge(ch_nodes), n), grid) - f_runge(grid))))
print(f"n=14 equispaced max_err={eq_err:.4f}, Chebyshev max_err={ch_err:.4f}")
```

  运行结果显示：Gregory–Leibniz 取到 $1000$ 项误差仍约 $1.00\times 10^{-3}$，而 Machin 公式仅需 $10$ 项便达浮点精度（$1.33\times 10^{-15}$）；修正项 $H_n - \ln n - \frac{1}{2n}$ 以 $O(n^{-2})$ 速率收敛至 $\gamma$（$n = 10^5$ 时误差为 $8.43\times 10^{-12}$）；$n = 14$ 时 Chebyshev 节点将 Runge 最大误差从 $7.1920$ 压低至 $0.0466$。

## 第 12 章

### 12.1

**(a)** 计算偏导数：$f_x = 2xy + y e^{xy}$，$f_y = x^2 + x e^{xy}$。代入点 $(1, 0)$：

$$
f(1, 0) = 0 + 1 = 1, \qquad f_x(1, 0) = 0, \qquad f_y(1, 0) = 1 + 1 = 2.
$$

  因此梯度 $\nabla f(1, 0) = (0, 2)$。切平面方程为

$$
z - 1 = 0\cdot(x - 1) + 2\cdot(y - 0) \;\Longleftrightarrow\; z = 2y + 1.
$$

  **(b)** 将 $\mathbf{v} = (3, 4)$ 单位化得 $\mathbf{u} = (\frac{3}{5}, \frac{4}{5})$。方向导数为

$$
D_{\mathbf{u}} f(1, 0) = \nabla f(1, 0) \cdot \mathbf{u} = 0\cdot\frac{3}{5} + 2\cdot\frac{4}{5} = \frac{8}{5}.
$$

  上升最快的单位方向为 $\frac{\nabla f}{\|\nabla f\|} = (0, 1)$，最大变化率为 $\|\nabla f(1, 0)\| = 2$。

### 12.2

求一阶偏导并置零：

$$
f_x = 3x^2 - 3y = 0, \qquad f_y = 3y^2 - 3x = 0.
$$

  从第一式得 $y = x^2$，代入第二式得 $x^4 - x = x(x^3 - 1) = 0$，故实驻点共两个：$(0, 0)$ 与 $(1, 1)$。

  计算二阶偏导：$f_{xx} = 6x$，$f_{yy} = 6y$，$f_{xy} = -3$，故 Hessian 行列式为 $D(x, y) = 36xy - 9$。逐点判定：

- 在 $(0, 0)$ 处：$D(0, 0) = -9 < 0$，故为**鞍点**；
- 在 $(1, 1)$ 处：$D(1, 1) = 36 - 9 = 27 > 0$ 且 $f_{xx}(1, 1) = 6 > 0$，故为严格局部**极小点**（极小值 $f(1, 1) = -1$）。

### 12.3

设 $g(x, y, z) = \frac{x^2}{a^2} + \frac{y^2}{b^2} + \frac{z^2}{c^2} = 1$（$x, y, z > 0$）。Lagrange 条件 $\nabla f = \lambda\nabla g$ 给出：

$$
yz = \frac{2\lambda x}{a^2}, \qquad xz = \frac{2\lambda y}{b^2}, \qquad xy = \frac{2\lambda z}{c^2}.
$$

  将三式分别乘以 $x, y, z$ 得

$$
xyz = 2\lambda \frac{x^2}{a^2} = 2\lambda \frac{y^2}{b^2} = 2\lambda \frac{z^2}{c^2}.
$$

  三项相加并利用约束 $\frac{x^2}{a^2} + \frac{y^2}{b^2} + \frac{z^2}{c^2} = 1$，得 $3xyz = 2\lambda$，从而 $\frac{x^2}{a^2} = \frac{y^2}{b^2} = \frac{z^2}{c^2} = \frac{1}{3}$。第一卦限唯一候选点为 $(x, y, z) = \bigl(\frac{a}{\sqrt{3}}, \frac{b}{\sqrt{3}}, \frac{c}{\sqrt{3}}\bigr)$，对应最大值为 $\frac{abc}{3\sqrt{3}}$（边界坐标含 $0$ 处 $f = 0$，故确为全局最大值）。

  **AM–GM 交叉验证**：

$$
\left(\frac{x^2 y^2 z^2}{a^2 b^2 c^2}\right)^{1/3}
    \le \frac{1}{3}\left(\frac{x^2}{a^2} + \frac{y^2}{b^2} + \frac{z^2}{c^2}\right) = \frac{1}{3}
    \;\Longrightarrow\; xyz \le \frac{abc}{3\sqrt{3}},
$$

  当且仅当 $\frac{x^2}{a^2} = \frac{y^2}{b^2} = \frac{z^2}{c^2} = \frac{1}{3}$ 时取等。

### 12.4

**(a) 交换积分次序**：原积分区域为 $0 \le x \le 1,\; x \le y \le 1$，等价于 $0 \le y \le 1,\; 0 \le x \le y$。于是

$$
\int_0^1 \int_x^1 e^{y^2}\,\mathrm{d} y\,\mathrm{d} x
    = \int_0^1 \left(\int_0^y \mathrm{d} x\right) e^{y^2}\,\mathrm{d} y
    = \int_0^1 y e^{y^2}\,\mathrm{d} y
    = \left[\frac{1}{2}e^{y^2}\right]_0^1 = \frac{e - 1}{2}.
$$

  **(b) 球坐标 Jacobian 与上半球质量**：直接求偏导列成 $3\times 3$ 矩阵：

$$
J = \begin{pmatrix}
      \sin\varphi\cos\theta & \rho\cos\varphi\cos\theta & -\rho\sin\varphi\sin\theta \\
      \sin\varphi\sin\theta & \rho\cos\varphi\sin\theta & \rho\sin\varphi\cos\theta \\
      \cos\varphi & -\rho\sin\varphi & 0
    \end{pmatrix}.
$$

  按第三行展开：

$$
\begin{aligned}
\det J &= \cos\varphi\bigl(\rho^2\sin\varphi\cos\varphi\cos^2\theta + \rho^2\sin\varphi\cos\varphi\sin^2\theta\bigr) \\
           &\quad + \rho\sin\varphi\bigl(\rho\sin^2\varphi\cos^2\theta + \rho\sin^2\varphi\sin^2\theta\bigr) \\
           &= \rho^2\sin\varphi\cos^2\varphi + \rho^2\sin^3\varphi = \rho^2\sin\varphi.
\end{aligned}
$$

  因 $\rho \ge 0,\; \varphi \in [0, \pi]$，有 $\sin\varphi \ge 0$，故 $|\det J| = \rho^2\sin\varphi$。上半球为 $0 \le \rho \le 1,\; 0 \le \varphi \le \frac{\pi}{2},\; 0 \le \theta \le 2\pi$，密度 $\mu = z = \rho\cos\varphi$，质量为

$$
M = \int_0^{2\pi}\mathrm{d}\theta \int_0^{\pi/2}\cos\varphi\sin\varphi\,\mathrm{d}\varphi \int_0^1 \rho^3\,\mathrm{d}\rho
      = 2\pi \cdot \left[\frac{1}{2}\sin^2\varphi\right]_0^{\pi/2} \cdot \frac{1}{4}
      = 2\pi \cdot \frac{1}{2} \cdot \frac{1}{4} = \frac{\pi}{4}.
$$

### 12.5

**(a) 穿孔平面漩涡场**：记 $P = \frac{-y}{x^2+y^2}$，$Q = \frac{x}{x^2+y^2}$。在 $(x, y) \neq (0, 0)$ 上直接求偏导：

$$
Q_x = \frac{(x^2 + y^2) - x(2x)}{(x^2 + y^2)^2} = \frac{y^2 - x^2}{(x^2 + y^2)^2}, \qquad
    P_y = \frac{-(x^2 + y^2) - (-y)(2y)}{(x^2 + y^2)^2} = \frac{y^2 - x^2}{(x^2 + y^2)^2}.
$$

  故 $Q_x - P_y \equiv 0$。沿单位圆 $\mathbf{r}(t) = (\cos t, \sin t)$（$t \in [0, 2\pi]$）逆时针积分，$\mathbf{r}'(t) = (-\sin t, \cos t)$ 且 $\mathbf{F}(\mathbf{r}(t)) = (-\sin t, \cos t)$：

$$
\oint_{S^1} \mathbf{F}\cdot\mathrm{d}\mathbf{r} = \int_0^{2\pi} \bigl((-\sin t)^2 + \cos^2 t\bigr)\,\mathrm{d} t = \int_0^{2\pi} 1\,\mathrm{d} t = 2\pi \neq 0.
$$

  （这并不违背 Green 定理，因为原点奇点位于圆盘内部，场在整块圆盘上无定义。）

  **(b) Gauss 散度定理求通量**：计算散度 $\operatorname{div}\mathbf{G} = 3x^2 + 3y^2 + 3z^2 = 3\rho^2$。由 Gauss 定理并换球坐标：

$$
\oiint_{S^2} \mathbf{G}\cdot\mathrm{d}\mathbf{S} = \iiint_{B^3} 3\rho^2\,\mathrm{d} V
    = \int_0^{2\pi}\mathrm{d}\theta \int_0^\pi \sin\varphi\,\mathrm{d}\varphi \int_0^1 3\rho^4\,\mathrm{d}\rho
    = 2\pi \cdot 2 \cdot \frac{3}{5} = \frac{12\pi}{5}.
$$

  **球面直接验算**：单位球外法向 $\mathbf{n} = (x, y, z)$，故 $\mathbf{G}\cdot\mathbf{n} = x^4 + y^4 + z^4$。亦可用球对称知 $\iint_{S^2} z^4\,\mathrm{d} S = 2\pi\int_0^\pi \cos^4\varphi\sin\varphi\,\mathrm{d}\varphi = 2\pi\cdot\frac{2}{5} = \frac{4\pi}{5}$，三项之和恰为 $\frac{12\pi}{5}$。

### 12.6

下面 Python（NumPy）脚本分别检验单位圆盘上的 Green 定理、穿孔漩涡场的两种环路积分，以及单位球体积的蒙特卡洛估算。

```python
import math, numpy as np

# (a) Green on unit disk: F = (-y**3, x**3), curl = 3(x**2 + y**2)
t = np.linspace(0.0, 2 * math.pi, 4001)
x, y = np.cos(t), np.sin(t)
dx, dy = -np.sin(t), np.cos(t)
circ = float(np.trapezoid((-y**3) * dx + (x**3) * dy, t))
r = np.linspace(0.0, 1.0, 1001)
curl_int = 2 * math.pi * float(np.trapezoid(3 * r**3, r))
print(f"Green disk: circ={circ:.8f}, curl_int={curl_int:.8f}, 3pi/2={1.5*math.pi:.8f}")

# (b) 穿孔漩涡场环量: 圆心 (0,0) vs (2,0)
def vortex_circ(cx, cy, rad=1.0):
    s = np.linspace(0.0, 2 * math.pi, 4001)
    px, py = cx + rad * np.cos(s), cy + rad * np.sin(s)
    dpx, dpy = -rad * np.sin(s), rad * np.cos(s)
    denom = px**2 + py**2
    return float(np.trapezoid((-py / denom) * dpx + (px / denom) * dpy, s))

print(f"vortex around (0,0): {vortex_circ(0.0, 0.0):.8f} (2pi={2*math.pi:.8f})")
print(f"vortex around (2,0): {vortex_circ(2.0, 0.0):.2e}")

# (c) 蒙特卡洛估计单位球体积
rng = np.random.default_rng(42)
pts = rng.uniform(-1.0, 1.0, size=(200000, 3))
est_vol = 8.0 * float(np.mean(np.sum(pts**2, axis=1) <= 1.0))
exact_vol = 4.0 * math.pi / 3.0
print(f"MC ball vol={est_vol:.5f}, exact={exact_vol:.5f}, rel_err={abs(est_vol-exact_vol)/exact_vol:.2e}")
```

  运行结果显示：单位圆盘 Green 定理左右两端均与 $3\pi/2 \approx 4.71238898$ 吻合，网格误差在 $10^{-5}$ 量级以内；漩涡场绕原点的环量等于 $2\pi$，而绕不包围原点的圆周 $(2, 0)$ 环量为浮点零（约 $10^{-16}$）；$200000$ 点蒙特卡洛采样估得单位球体积接近 $4\pi/3 \approx 4.18879$，相对误差在 $10^{-3}$ 量级（按 $O(N^{-1/2})$ 衰减）。

## 第 13 章

### 13.1

**(a) 积分因子法**：这里 $p(t) = 2$，积分因子 $\mu(t) = e^{\int 2\,\mathrm{d} t} = e^{2t}$。两边同乘 $e^{2t}$ 得

$$
(e^{2t} y)' = e^{2t} \cdot e^{-t} = e^t.
$$

  积分得 $e^{2t} y = e^t + C$，故通解为 $y(t) = e^{-t} + C e^{-2t}$。代入 $y(0) = 3$ 得 $1 + C = 3 \implies C = 2$，特解为

$$
y(t) = e^{-t} + 2e^{-2t}.
$$

  **(b) Newton 冷却**：由 $T(t) = 20 + (90 - 20)e^{-kt} = 20 + 70e^{-kt}$。代入 $t = 10$ 时 $T = 55$：

$$
55 = 20 + 70e^{-10k} \;\Longrightarrow\; e^{-10k} = \frac{1}{2} \;\Longrightarrow\; k = \frac{\ln 2}{10} \approx 0.0693\;\text{min}^{-1}.
$$

  要降至 $28.75^\circ\mathrm{C}$，解 $28.75 - 20 = 8.75 = 70 e^{-kt}$，即 $e^{-kt} = \frac{8.75}{70} = \frac{1}{8} = \left(\frac{1}{2}\right)^3$。因每过 $10$ 分钟温差减半，总需时间 $t = 3 \times 10 = 30$ 分钟。

### 13.2

统一先解特征方程，再用 $y(0) = 1,\; y'(0) = 0$ 定出 $C_1, C_2$：

1. **过阻尼** $r^2 + 5r + 6 = (r + 2)(r + 3) = 0$，通解 $y = C_1 e^{-2t} + C_2 e^{-3t}$。初值：$C_1 + C_2 = 1$、$-2C_1 - 3C_2 = 0$，解得 $C_1 = 3,\; C_2 = -2$，故 $y(t) = 3e^{-2t} - 2e^{-3t}$。
2. **临界阻尼** $r^2 + 4r + 4 = (r + 2)^2 = 0$，通解 $y = (C_1 + C_2 t)e^{-2t}$。初值：$C_1 = 1$、$y'(0) = C_2 - 2C_1 = 0 \implies C_2 = 2$，故 $y(t) = (1 + 2t)e^{-2t}$。
3. **欠阻尼** $r^2 + 2r + 5 = 0$，根为 $r = -1 \pm 2i$，通解 $y = e^{-t}(C_1\cos 2t + C_2\sin 2t)$。初值：$C_1 = 1$、$y'(0) = -C_1 + 2C_2 = 0 \implies C_2 = \frac{1}{2}$，故 $y(t) = e^{-t}\bigl(\cos 2t + \frac{1}{2}\sin 2t\bigr)$。

### 13.3

**(a) Logistic 求解与拐点**：当 $0 < y < K$ 时分离变量并用部分分式积分：

$$
\int \left(\frac{1}{y} + \frac{1/K}{1 - y/K}\right)\mathrm{d} y = \int r\,\mathrm{d} t
    \;\Longrightarrow\; \ln\frac{y}{K - y} = rt + C_0.
$$

  取指数并代入 $t = 0$ 得 $\frac{y}{K - y} = \frac{y_0}{K - y_0} e^{rt}$。解出 $y$：

$$
y(t) = \frac{K y_0 e^{rt}}{K - y_0 + y_0 e^{rt}} = \frac{K}{1 + \left(\frac{K}{y_0} - 1\right)e^{-rt}}.
$$

  令 $t_*=\frac1r\ln(K/y_0-1)$，上式便是 $y(t)=K/(1+e^{-r(t-t_*)})$，在 $t=t_*$ 时恰好达到半饱和。

  对 $y' = ry(1 - y/K)$ 关于 $t$ 再求导得

$$
y'' = r\!\left(1 - \frac{2y}{K}\right) y'.
$$

  沿这条增长曲线始终有 $y'>0$，故 $y'' = 0 \iff 1 - \frac{2y}{K} = 0 \iff y = \frac{K}{2}$；且 $y < K/2$ 时 $y'' > 0$（加速上升），$K/2 < y < K$ 时 $y'' < 0$（减速逼近 $K$），确为拐点。

  **(b) 平衡解稳定性**：记 $f(y) = y(1 - y)(y - 2) = -y^3 + 3y^2 - 2y$，求导得 $f'(y) = -3y^2 + 6y - 2$。逐点检查符号：

- $y^* = 0$：$f'(0) = -2 < 0$，**渐近稳定**（两侧导数分别为正、负）；
- $y^* = 1$：$f'(1) = 1 > 0$，**不稳定**（左侧下降向 $0$，右侧上升向 $2$）；
- $y^* = 2$：$f'(2) = -2 < 0$，**渐近稳定**（两侧导数分别为正、负）。

### 13.4

**(a) 非共振情形（$\omega \neq \omega_0$）**：齐次通解为 $C_1\cos(\omega_0 t) + C_2\sin(\omega_0 t)$。猜特解 $y_p = A\cos(\omega t)$ 代入得 $A(\omega_0^2 - \omega^2)\cos(\omega t) = \cos(\omega t)$，故 $A = \frac{1}{\omega_0^2 - \omega^2}$。通解为

$$
y(t) = C_1\cos(\omega_0 t) + C_2\sin(\omega_0 t) + \frac{\cos(\omega t)}{\omega_0^2 - \omega^2}.
$$

  代入 $y(0) = 0$ 得 $C_1 = -\frac{1}{\omega_0^2 - \omega^2}$；代入 $y'(0) = 0$ 得 $C_2 = 0$。故

$$
y(t) = \frac{\cos(\omega t) - \cos(\omega_0 t)}{\omega_0^2 - \omega^2}.
$$

  用和差化积 $\cos\alpha - \cos\beta = -2\sin\frac{\alpha+\beta}{2}\sin\frac{\alpha-\beta}{2}$ 改写为拍频形式：

$$
y(t) = \frac{2}{\omega_0^2 - \omega^2}\sin\frac{(\omega_0 - \omega)t}{2}\sin\frac{(\omega_0 + \omega)t}{2}.
$$

  **(b) 共振极限（$\omega \to \omega_0$）**：将分母分解为 $(\omega_0 - \omega)(\omega_0 + \omega)$，并用重要极限 $\lim_{u\to 0}\frac{\sin u}{u} = 1$：

$$
\lim_{\omega\to\omega_0} y(t)
    = \lim_{\omega\to\omega_0} \frac{t}{\omega_0 + \omega} \cdot \frac{\sin\frac{(\omega_0 - \omega)t}{2}}{\frac{(\omega_0 - \omega)t}{2}} \cdot \sin\frac{(\omega_0 + \omega)t}{2}
    = \frac{t}{2\omega_0} \cdot 1 \cdot \sin(\omega_0 t) = \frac{t}{2\omega_0}\sin(\omega_0 t).
$$

  直接代回核验：$y_p = \frac{t}{2\omega_0}\sin(\omega_0 t) \implies y_p' = \frac{1}{2\omega_0}\sin(\omega_0 t) + \frac{t}{2}\cos(\omega_0 t) \implies y_p'' = \cos(\omega_0 t) - \frac{\omega_0 t}{2}\sin(\omega_0 t)$，故 $y_p'' + \omega_0^2 y_p = \cos(\omega_0 t)$，且 $y_p(0) = y_p'(0) = 0$，完全吻合。

### 13.5

**(a) 二维线性系统**：矩阵 $A = \begin{pmatrix} 1 & 2 \\ 2 & 1 \end{pmatrix}$ 的迹 $\tau = 2$，行列式 $\Delta = 1 - 4 = -3 < 0$，故原点为**鞍点**（不稳定）。解特征方程 $(1 - \lambda)^2 - 4 = 0$ 得：

- $\lambda_1 = 3$，对应特征向量 $\mathbf{v}_1 = (1, 1)^\top$（不稳定特征直线 $x_2 = x_1$，随 $t \to +\infty$ 指数发散）；
- $\lambda_2 = -1$，对应特征向量 $\mathbf{v}_2 = (1, -1)^\top$（稳定特征直线 $x_2 = -x_1$，随 $t \to +\infty$ 指数趋于原点）。

  通解为 $\mathbf{x}(t) = c_1 e^{3t}\begin{pmatrix} 1 \\ 1 \end{pmatrix} + c_2 e^{-t}\begin{pmatrix} 1 \\ -1 \end{pmatrix}$。

  **(b) Lotka–Volterra 守恒量与极小性**：沿正象限解轨迹 $(x(t), y(t))$ 用链式法则求时间导数：

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t} H(x, y)
    &= \left(\delta - \frac{\gamma}{x}\right)\dot{x} + \left(\beta - \frac{\alpha}{y}\right)\dot{y} \\
    &= \frac{\delta x - \gamma}{x}\cdot x(\alpha - \beta y) + \frac{\beta y - \alpha}{y}\cdot y(\delta x - \gamma) \\
    &= (\delta x - \gamma)(\alpha - \beta y) - (\alpha - \beta y)(\delta x - \gamma) \equiv 0.
\end{aligned}
$$

  故 $H$ 沿每条轨迹保持恒定。求驻点：$H_x = \delta - \frac{\gamma}{x} = 0$、$H_y = \beta - \frac{\alpha}{y} = 0$，唯一正驻点为 $(x^*, y^*) = (\gamma/\delta, \alpha/\beta)$。计算二阶偏导：

$$
H_{xx} = \frac{\gamma}{x^2} > 0, \qquad H_{yy} = \frac{\alpha}{y^2} > 0, \qquad H_{xy} = 0.
$$

  因 Hessian 矩阵处处对角且对角元全正（$D = H_{xx} H_{yy} > 0$ 且 $H_{xx} > 0$），$(x^*, y^*)$ 是 $H$ 的严格局部（且因 $H$ 严格凸，为全局）极小点；又因 $(x, y)$ 趋于坐标轴或无穷远时 $H \to +\infty$，故高于最小值的等高线都围绕平衡点形成闭曲线。

### 13.6

下面 Python 脚本对比前向 Euler、辛 Euler 与 RK4 在 $t \in [0, 50]$ 上的能量偏差，并检验 Lotka–Volterra 守恒量 $H(x, y)$ 的数值漂移。

```python
import math

dt = 0.05
steps = int(50.0 / dt)

# (a) 简谐振子能量偏差比较
def max_energy_err(method):
    x, v = 1.0, 0.0
    max_e = 0.0
    for _ in range(steps):
        if method == "euler":
            x, v = x + dt * v, v - dt * x
        elif method == "symplectic":
            v = v - dt * x
            x = x + dt * v
        else:  # RK4
            f = lambda a, b: (b, -a)
            k1 = f(x, v)
            k2 = f(x + 0.5*dt*k1[0], v + 0.5*dt*k1[1])
            k3 = f(x + 0.5*dt*k2[0], v + 0.5*dt*k2[1])
            k4 = f(x + dt*k3[0], v + dt*k3[1])
            x += (dt / 6.0) * (k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
            v += (dt / 6.0) * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
        max_e = max(max_e, abs(0.5 * (x*x + v*v) - 0.5))
    return max_e

for m in ("euler", "symplectic", "rk4"):
    print(f"HO t=50 {m:10s}: max |E-0.5| = {max_energy_err(m):.3e}")

# (b) Lotka-Volterra RK4 守恒量校验
a, b, g, d = 1.0, 0.5, 0.8, 0.4
H = lambda x, y: d * x - g * math.log(x) + b * y - a * math.log(y)
f_lv = lambda x, y: (a * x - b * x * y, d * x * y - g * y)
x, y = 3.0, 1.0
H0 = H(x, y)
max_dH = 0.0
for _ in range(int(30.0 / 0.02)):
    h = 0.02
    k1 = f_lv(x, y)
    k2 = f_lv(x + 0.5*h*k1[0], y + 0.5*h*k1[1])
    k3 = f_lv(x + 0.5*h*k2[0], y + 0.5*h*k2[1])
    k4 = f_lv(x + h*k3[0], y + h*k3[1])
    x += (h / 6.0) * (k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
    y += (h / 6.0) * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
    max_dH = max(max_dH, abs(H(x, y) - H0))
print(f"LV t=30 RK4: H0={H0:.6f}, max |H-H0|={max_dH:.3e}")
```

  运行结果显示：到 $t = 50$ 时，前向 Euler 的最大能量偏差增长至 $5.572$（原能量仅 $0.5$），辛 Euler 仅在 $0.01282$ 左右有界微幅振荡不发散，而 RK4 最大偏差仅为 $1.085\times 10^{-7}$；Lotka–Volterra 系统经 RK4 积分至 $t = 30$ 后，守恒量 $H(x, y)$ 最大漂移量仅为 $1.472\times 10^{-9}$，与解析推导的守恒性相符。

## 第 14 章

### 14.1

记两次阳性事件为 $+_1,+_2$。给定患病状态后，两次检测相互独立。将第一次检测后的后验概率作为第二次的新先验：$\mathbb{P}(D \mid +_1) = \frac{1}{6}$，$\mathbb{P}(D^c \mid +_1) = \frac{5}{6}$。再次套用 Bayes 定理：

$$
\mathbb{P}(D \mid +_1, +_2)
    = \frac{0.99 \cdot \frac{1}{6}}{0.99 \cdot \frac{1}{6} + 0.05 \cdot \frac{5}{6}}
    = \frac{0.99}{0.99 + 0.25}
    = \frac{99}{124} \approx 79.84\%.
$$

  （也可一次联合代入：$\frac{0.99^2 \times 0.01}{0.99^2 \times 0.01 + 0.05^2 \times 0.99} = \frac{0.99}{0.99 + 0.25} = \frac{99}{124}$。一次阳性尚不足 $17\%$，连续两次阳性才跃升至约 $80\%$。）

### 14.2

**(a) 赠券收集期望**：记集齐全部 $n$ 种赠券的总盒数为 $T = T_1 + T_2 + \cdots + T_n$，其中 $T_k$ 是已经集齐 $k - 1$ 种之后、首次买到第 $k$ 种新赠券所额外购买的盒数。每次购买独立命中“尚未集齐的那 $n - k + 1$ 种”的概率为 $p_k = \frac{n - k + 1}{n}$，故 $T_k \sim \mathrm{Geom}(p_k)$，其期望为 $\mathbb{E}[T_k] = \frac{1}{p_k} = \frac{n}{n - k + 1}$。由期望线性性（倒序重标号 $j = n - k + 1$）：

$$
\mathbb{E}[T] = \sum_{k=1}^n \mathbb{E}[T_k] = \sum_{k=1}^n \frac{n}{n - k + 1} = n\sum_{j=1}^n \frac{1}{j} = n H_n.
$$

  **(b) 零协方差但不独立**：$X$ 等可能取 $-1, 0, 1$，故 $\mathbb{E}[X] = 0$，且 $X Y = X^3 = X$，从而 $\mathbb{E}[XY] = \mathbb{E}[X] = 0$。于是

$$
\operatorname{Cov}(X, Y) = \mathbb{E}[XY] - \mathbb{E}[X]\mathbb{E}[Y] = 0 - 0 \cdot \frac{2}{3} = 0.
$$

  然而两者并不独立：例如 $\mathbb{P}(X = 0, Y = 1) = 0$，而 $\mathbb{P}(X = 0)\mathbb{P}(Y = 1) = \frac{1}{3}\cdot\frac{2}{3} = \frac{2}{9} \neq 0$。

### 14.3

**(a) Poisson 极限定理**：将二项概率按因子重排（设 $n > \max(k, \lambda)$）：

$$
\begin{aligned}
\binom{n}{k}\left(\frac{\lambda}{n}\right)^k\left(1 - \frac{\lambda}{n}\right)^{n-k}
    &= \frac{\lambda^k}{k!} \cdot \frac{n(n - 1)\cdots(n - k + 1)}{n^k} \cdot \left(1 - \frac{\lambda}{n}\right)^n \cdot \left(1 - \frac{\lambda}{n}\right)^{-k}.
\end{aligned}
$$

  令 $n \to \infty$，逐项取极限：

- $\frac{n(n - 1)\cdots(n - k + 1)}{n^k} = \prod_{j=0}^{k-1}\left(1 - \frac{j}{n}\right) \to 1$（固定 $k$ 项有限乘积）；
- $\left(1 - \frac{\lambda}{n}\right)^n \to e^{-\lambda}$；
- $\left(1 - \frac{\lambda}{n}\right)^{-k} \to 1^{-k} = 1$。

  三者相乘即得极限 $e^{-\lambda}\frac{\lambda^k}{k!}$。

  **(b) 指数分布无记忆性**：由密度 $f(x) = \lambda e^{-\lambda x}$（$x \ge 0$）积分得生存函数 $\mathbb{P}(T > t) = \int_t^\infty \lambda e^{-\lambda x}\,\mathrm{d} x = e^{-\lambda t}$。因 $\{T > s + t\} \subseteq \{T > s\}$，条件概率为

$$
\mathbb{P}(T > s + t \mid T > s)
    = \frac{\mathbb{P}(T > s + t)}{\mathbb{P}(T > s)}
    = \frac{e^{-\lambda(s + t)}}{e^{-\lambda s}}
    = e^{-\lambda t} = \mathbb{P}(T > t).
$$

### 14.4

**(a) Bessel 修正无偏性**：将 $X_i - \mu = (X_i - \bar{X}) + (\bar{X} - \mu)$ 平方求和：

$$
\sum_{i=1}^n (X_i - \mu)^2 = \sum_{i=1}^n (X_i - \bar{X})^2 + 2(\bar{X} - \mu)\underbrace{\sum_{i=1}^n (X_i - \bar{X})}_{=\,0} + n(\bar{X} - \mu)^2.
$$

  两边取期望，左端为 $n\sigma^2$；右端末项为 $n\operatorname{Var}(\bar{X}) = n\cdot\frac{\sigma^2}{n} = \sigma^2$。移项得

$$
\mathbb{E}\!\left[\sum_{i=1}^n (X_i - \bar{X})^2\right] = n\sigma^2 - \sigma^2 = (n - 1)\sigma^2.
$$

  两边除以 $n - 1$（$n \ge 2$）即得 $\mathbb{E}[S^2] = \sigma^2$。

  **(b) Chebyshev 概率下界**：这里 $\mu = 50,\; \sigma = 4$。事件 $X \in (40, 60)$ 等价于 $|X - 50| < 10 = 2.5\sigma$，即取 $k = 2.5$。由 Chebyshev 不等式：

$$
\mathbb{P}(|X - 50| \ge 10) \le \frac{1}{2.5^2} = \frac{1}{6.25} = 0.16,
$$

  故 $\mathbb{P}(40 < X < 60) = 1 - \mathbb{P}(|X - 50| \ge 10) \ge 1 - 0.16 = 0.84$（至少 $84\%$）。

### 14.5

**(a) 推导 OLS 估计量**：对 $L(\beta_0, \beta_1) = \sum_{i=1}^n (y_i - \beta_0 - \beta_1 x_i)^2$ 分别求偏导并置零：

$$
\begin{aligned}
\frac{\partial L}{\partial \beta_0} &= -2\sum_{i=1}^n (y_i - \beta_0 - \beta_1 x_i) = 0, \\
    \frac{\partial L}{\partial \beta_1} &= -2\sum_{i=1}^n x_i(y_i - \beta_0 - \beta_1 x_i) = 0.
\end{aligned}
$$

  （这两式恰好就是矩阵正规方程 $M^\top(y - M\hat{\beta}) = 0$ 的两个分量，其中 $M$ 的两列为全 $1$ 向量与 $x$。）由第一式得 $\hat{\beta}_0 = \bar{y} - \hat{\beta}_1 \bar{x}$。将其代入第二式：

$$
\sum_{i=1}^n x_i\bigl[(y_i - \bar{y}) - \hat{\beta}_1(x_i - \bar{x})\bigr] = 0.
$$

  利用 $\sum \bar{x}(y_i - \bar{y}) = 0$ 与 $\sum \bar{x}(x_i - \bar{x}) = 0$，将系数 $x_i$ 中心化为 $(x_i - \bar{x})$，立得

$$
\hat{\beta}_1 = \frac{\sum_{i=1}^n (x_i - \bar{x})(y_i - \bar{y})}{\sum_{i=1}^n (x_i - \bar{x})^2} = \frac{s_{xy}}{s_x^2}.
$$

  （$L$ 为关于 $(\beta_0, \beta_1)$ 的凸二次函数，且只要 $x_i$ 不全相等即严格凸，故确为唯一全局极小点。）

  **(b) 正交分解与 $R^2 = r_{xy}^2$**：注意到 $\hat{y}_i - \bar{y} = \hat{\beta}_1(x_i - \bar{x})$。由上述正规方程两式直接得两条残差正交性：$\sum e_i = 0$ 且 $\sum x_i e_i = 0$，从而 $\sum (\hat{y}_i - \bar{y}) e_i = \hat{\beta}_1 \sum (x_i - \bar{x}) e_i = 0$。展开 $y_i - \bar{y} = (\hat{y}_i - \bar{y}) + e_i$ 并平方求和，交叉项为零：

$$
\underbrace{\sum_{i=1}^n (y_i - \bar{y})^2}_{\mathrm{SST}}
    = \underbrace{\sum_{i=1}^n (\hat{y}_i - \bar{y})^2}_{\mathrm{SSR}}
    + \underbrace{\sum_{i=1}^n e_i^2}_{\mathrm{SSE}}.
$$

  再代入 $\hat{y}_i - \bar{y} = \hat{\beta}_1(x_i - \bar{x})$：

$$
R^2 = \frac{\mathrm{SSR}}{\mathrm{SST}}
        = \frac{\hat{\beta}_1^2 \sum(x_i - \bar{x})^2}{\sum(y_i - \bar{y})^2}
        = \frac{\bigl[\sum(x_i - \bar{x})(y_i - \bar{y})\bigr]^2}{\sum(x_i - \bar{x})^2 \sum(y_i - \bar{y})^2}
        = r_{xy}^2.
$$

### 14.6

下面 Python（NumPy）脚本依次模拟 Monty Hall 策略、$n = 10$ 赠券收集期望与指数分布的中心极限定理标准化分布。

```python
import math, numpy as np

rng = np.random.default_rng(7)

# (a) Monty Hall 模拟 50000 次
N = 50000
car = rng.integers(0, 3, size=N)
pick = rng.integers(0, 3, size=N)
# 若首次选对则不换赢; 若首次选错则换门必赢 (主持人排除另一只羊)
stay_win = float(np.mean(pick == car))
switch_win = float(np.mean(pick != car))
print(f"Monty Hall: stay={stay_win:.4f} (1/3), switch={switch_win:.4f} (2/3)")

# (b) 赠券收集 n=10, 重复 10000 次
n_coupons, trials = 10, 10000
totals = []
for _ in range(trials):
    seen = 0
    draws = 0
    while seen < (1 << n_coupons) - 1:
        seen |= 1 << int(rng.integers(0, n_coupons))
        draws += 1
    totals.append(draws)
theory = n_coupons * sum(1.0 / k for k in range(1, n_coupons + 1))
print(f"Coupon n=10: sim mean={np.mean(totals):.3f}, theory n*H_n={theory:.3f}")

# (c) Exp(1) CLT (m=40, 20000 次)
samples = rng.exponential(scale=1.0, size=(20000, 40))
z = (np.mean(samples, axis=1) - 1.0) / (1.0 / math.sqrt(40.0))
cov95 = float(np.mean(np.abs(z) <= 1.96))
print(f"Exp(1) CLT: mean={np.mean(z):+.4f}, std={np.std(z):.4f}, P(|z|<=1.96)={cov95:.4f}")
```

  运行结果显示：Monty Hall 不换胜率稳定在 $0.333$ 附近、换门胜率在 $0.667$ 附近；$n = 10$ 种赠券的平均集齐盒数接近理论值 $10 H_{10} \approx 29.290$；$40$ 个偏斜指数分布样本的标准化均值呈现均值约 $0$、标准差约 $1$、落入 $[-1.96, 1.96]$ 比例约 $0.95$ 的正态特征。
