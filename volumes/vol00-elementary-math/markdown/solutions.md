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

  **(b) $\Rightarrow$ (c)**：假设对一切子集都有 $f^{-1}(f(A)) = A$，任取 $A_1, A_2 \subseteq X$。已知 $f(A_1 \cap A_2) \subseteq f(A_1) \cap f(A_2)$，只需证反向包含。任取 $y \in f(A_1) \cap f(A_2)$，则存在 $a_1 \in A_1$ 使 $f(a_1) = y$，也存在 $a_2 \in A_2$ 使 $f(a_2) = y$。注意到 $a_1 \in f^{-1}(\{y\}) = f^{-1}(f(\{a_2\})) = \{a_2\}$（最后一步用了 (b)！），所以 $a_1 = a_2 \in A_1 \cap A_2$，从而 $y = f(a_1) \in f(A_1 \cap A_2)$。

  **(c) $\Rightarrow$ (a)**：设 $f(A_1 \cap A_2) = f(A_1) \cap f(A_2)$ 对所有子集成立。要证 $f$ 单射，设 $f(x_1) = f(x_2) \eqqcolon y$。取单元素集 $A_1 = \{x_1\}$ 与 $A_2 = \{x_2\}$，那么右边 $f(A_1) \cap f(A_2) = \{y\} \neq \emptyset$。由 (c) 知左边的 $f(\{x_1\} \cap \{x_2\})$ 也不能是空集，所以 $\{x_1\} \cap \{x_2\} \neq \emptyset$，只能是 $x_1 = x_2$。

### 1.4

**(a) 验证等价关系及分母非零的必要性。**
  对任意 $(a, b), (c, d), (e, f) \in {\mathbb{Z}} \times ({\mathbb{Z}} \setminus \{0\})$：

- *自反性*：$ab = ba$ 显然成立，故 $(a, b) \sim (a, b)$；
- *对称性*：若 $ad = bc$，则 $cb = da$，故 $(c, d) \sim (a, b)$；
- *传递性*：若 $ad = bc$ 且 $cf = de$，把第一式乘以 $f$ 得 $adf = bcf$，再把第二式乘以 $b$ 代入 $bcf = bde$，得 $adf = bde$，即 $d(af - be) = 0$。由于规定了 $d \neq 0$，可以放心消去 $d$ 得到 $af = be$，即 $(a, b) \sim (e, f)$。

  如果允许分母取 $0$ 并把 $(0, 0)$ 放进来，**传递性**会当场崩溃：因为 $(1, 2) \sim (0, 0)$（$1\cdot 0 = 2\cdot 0$）且 $(0, 0) \sim (1, 3)$（$0\cdot 3 = 0\cdot 1$），但 $(1, 2) \not\sim (1, 3)$（$1\cdot 3 \neq 2\cdot 1$）。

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

  现在问一个躲不开的问题：**元素 $d$ 到底属不属于 $D$？**

- 如果 $d \in D$：按 $D$ 的定义，$d$ 必须满足 $d \notin f(d)$；但 $f(d) = D$，所以推出 $d \notin D$，矛盾。
- 如果 $d \notin D$：因为 $D = f(d)$，这正是 $d \notin f(d)$，恰好符合 $D$ 的入选条件，所以推出 $d \in D$，还是矛盾。

  两种可能全撞死，说明最初“存在满射 $f : X \to \mathcal{P}(X)$”的假设必假。

  **无穷层级**：因为总有显然的单射 $x \mapsto \{x\}$ 把 $X$ 嵌进 $\mathcal{P}(X)$，却永远没有反方向的满射（等价地，没有从 $X$ 到 $\mathcal{P}(X)$ 的双射），所以 $\mathcal{P}(X)$ 的“大小（基数）”严格大于 $X$。把它反复套在自然数集 ${\mathbb{N}}$ 上，就得到了严格递增的无穷阶梯 $|{\mathbb{N}}| < |\mathcal{P}({\mathbb{N}})| < |\mathcal{P}(\mathcal{P}({\mathbb{N}}))| < \cdots$。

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

下面纯 Python 脚本检查有限域 $\{1, \dots, 20\}$ 上的两种量词顺序并自动打印反例，同时核验平方和与立方和公式。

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

  **构造逆映射说明 $\Phi$ 是双射**：对任意路径 $\eta \in \mathcal{Q}$，它的起点 $(0, 0)$ 在直线 $L$ 下方，而终点 $(n - 1, n + 1)$ 满足 $y - x = 2 > 1$，位于 $L$ *严格上方*。因为每步 $y - x$ 仅变 $\pm 1$，所以 $\eta$ 也**必然**在某个唯一的首触点 $P'$ 碰到直线 $L$。把 $P'$ 之后的步子再反射一次（记为 $\Psi(\eta)$），由于对称反射前后不改变 $P'$ 之前走过的部分，首触点 $P'$ 不变，且连续反射两次回到原路径！因此 $\Psi \circ \Phi = \operatorname{id}_{\mathcal{B}}$ 且 $\Phi \circ \Psi = \operatorname{id}_{\mathcal{Q}}$，故 $|\mathcal{B}| = |\mathcal{Q}| = \binom{(n-1)+(n+1)}{n-1} = \binom{2n}{n-1}$。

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

  **(b) 鸽巢原理证明等和子集**。设选出的 $10$ 个互不相同的数为 $S \subseteq \{1, \dots, 100\}$。考察 $S$ 的所有非空子集：一共有 $2^{10} - 1 = 1023$ 个（去掉空集；甚至去掉 $S$ 本身也还剩 $1022$ 个非空真子集）。

  看它们的元素之和（作为“鸽笼”）：任意一个非空子集的和至少是 $1$，最大不会超过最大的 $9$ 个数之和 $92 + 93 + \cdots + 100 = 864$（如果算上 $S$ 自身最大也不过 $91 + \cdots + 100 = 955$）。因此可能的和值总数至多只有 $955$ 种（如果只取真子集更是只有 $864$ 种），严格小于非空子集个数 $1023$。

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


  （你会看到它们恰好两两对偶：把正六面体和正八面体、正十二面体和正二十面体的 $(V, F)$ 互换就得到彼此，正四面体则和自己对偶。）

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
