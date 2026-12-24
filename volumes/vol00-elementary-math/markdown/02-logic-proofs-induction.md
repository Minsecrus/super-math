# 第 2 章 逻辑直觉、证明写法与数学归纳法

> [!TIP] 数学语言不是修辞，而是精确的真值结构
> 阅读后续各卷时，最容易让人卡壳的往往不是复杂的计算，而是逻辑量词的嵌套与证明骨架的隐含跳步——例如把“蕴含 $P \Rightarrow Q$”误读为因果，把“$\forall\varepsilon\,\exists\delta$”与“$\exists\delta\,\forall\varepsilon$”混为一谈，或者在归纳证明里忘记检验基础情形的边界。本章提供写严格证明的全部基础工具；形式化一阶逻辑、切消与 Gödel 不完备定理将在卷二·第 1 章全面展开。

## 2.1 命题联结词、真值表与蕴含逻辑

命题 $P, Q$ 是非真（$\mathrm{T}$）即假（$\mathrm{F}$）的陈述句。基本联结词包括否定 $\neg P$、合取 $P \land Q$、析取 $P \lor Q$（相容“或”，至少其一为真）、**蕴含** $P \Rightarrow Q$ 以及等价 $P \iff Q$（即 $(P \Rightarrow Q) \land (Q \Rightarrow P)$）。

关键在于理解**实质蕴含**的真值定义：$P \Rightarrow Q$ 等价于 $(\neg P) \lor Q$——**唯独在前提 $P$ 为真而结论 $Q$ 为假时为假**；特别地，当前提 $P$ 为假时，$P \Rightarrow Q$ 恒为真（称为**空真**, vacuous truth，例如“若 $x \in \emptyset$ 则 $x$ 既是奇数又是偶数”为真）。




**表 2.1：命题蕴含及其变形真值对比**


| $P$ | $Q$ | 原命题 $P \Rightarrow Q$ | 逆否 $\neg Q \Rightarrow \neg P$ | 逆命题 $Q \Rightarrow P$ | 否定 $P \land \neg Q$ |
| --- | --- | --- | --- | --- | --- |
| T | T | T | T | T | F |
| T | F | F | F | T | T |
| F | T | T | T | F | F |
| F | F | T | T | T | F |

由此可见：原命题与其**逆否命题** $\neg Q \Rightarrow \neg P$ 逻辑等价；但与逆命题 $Q \Rightarrow P$ 及否命题 $\neg P \Rightarrow \neg Q$ 均*不等价*。此外，蕴含的否定绝不是“$P \Rightarrow \neg Q$”，而是“**$P$ 成立且 $Q$ 不成立**”（$P \land \neg Q$）——这正是构造反例的精确模板。

## 2.2 量词嵌套与否定法则

带自由变量的谓词 $P(x)$ 须经**全称量词** $\forall x \in X,\; P(x)$ 或**存在量词** $\exists x \in X,\; P(x)$ 约束后才成为命题（唯一存在写作 $\exists! x$）。量词否定遵循广义 De Morgan 律：

$$
\neg\bigl(\forall x \in X,\; P(x)\bigr) \;\equiv\; \exists x \in X,\; \neg P(x),
  \qquad
  \neg\bigl(\exists x \in X,\; P(x)\bigr) \;\equiv\; \forall x \in X,\; \neg P(x).
$$

**量词次序不可随意交换**：总有“$\exists y\,\forall x \implies \forall x\,\exists y$”（先给一个统一的 $y$ 通吃所有 $x$，当然能给每个 $x$ 找一个 $y$），但逆向绝不成立。最著名的例子是连续性与一致连续性（第 10 章）：

- 逐点连续（$x_0$ 在 $\delta$ 之前）：$\forall x_0\,\forall\varepsilon > 0\,\exists\delta > 0\,\forall x,\; |x-x_0|<\delta \Rightarrow |f(x)-f(x_0)|<\varepsilon$；
- 一致连续（$\delta$ 在 $x_0$ 之前）：$\forall\varepsilon > 0\,\exists\delta > 0\,\forall x_0\,\forall x,\; |x-x_0|<\delta \Rightarrow |f(x)-f(x_0)|<\varepsilon$。

嵌套否定只需把符号由外向内逐层翻转并否定最内层谓词。例如“$f$ 在 $x_0$ 不连续”精确等于 $\exists\varepsilon > 0\,\forall\delta > 0\,\exists x,\; |x - x_0| < \delta \land |f(x) - f(x_0)| \ge \varepsilon$。

## 2.3 五种基本证明模式与数学归纳法

证明 $P \Rightarrow Q$ 的五种核心套路如下：

1. **直接证明**：设 $P$ 成立，经定义与已知命题逐步推出 $Q$。
2. **逆否证明**：改为直接证明 $\neg Q \Rightarrow \neg P$（例如证明“若 $n^2$ 为偶则 $n$ 为偶”，逆否“若 $n$ 为奇则 $n^2$ 为奇”一步即得）。
3. **反证法**：假设 $P \land \neg Q$ 同时成立，推出逻辑矛盾 $R \land \neg R$（经典示例：Euclid 证素数无穷多、证 $\sqrt{2}$ 无理）。
4. **分类讨论与构造/存在性证明**：把前提拆成完备情形逐一验证；证明 $\exists x$ 可显式给出对象，也可用鸽巢原理等非构造论证。
5. **充要条件（$\iff$）**：拆分验证 $(\Rightarrow)$ 与 $(\Leftarrow)$，或建立循环链 $P_1 \Rightarrow P_2 \Rightarrow \cdots \Rightarrow P_k \Rightarrow P_1$（如卷三·第 1 章实数完备性七大等价环）。

> [!IMPORTANT] 定理 2.1（数学归纳法、强归纳法与良序原理等价）
> 设自然数集 ${\mathbb{N}} = \{0, 1, 2, \dots\}$。以下三条公理/原理彼此等价：
>
> 1. **良序原理（WOP）**：${\mathbb{N}}$ 的任意非空子集 $S \neq \emptyset$ 均含有最小元。
> 2. **第一数学归纳法**：若 $P(0)$ 成立，且对一切 $n \in {\mathbb{N}}$ 有 $P(n) \Rightarrow P(n+1)$，则对一切 $n \in {\mathbb{N}}$ 有 $P(n)$ 成立。
> 3. **强（第二）数学归纳法**：若对一切 $n \in {\mathbb{N}}$ 有“$(\forall k < n,\; P(k)) \Rightarrow P(n)$”（注意 $n=0$ 时前提空真，故已隐含要求 $P(0)$ 成立），则对一切 $n \in {\mathbb{N}}$ 有 $P(n)$ 成立。

**证明.** (1) $\Rightarrow$ (3)：假设存在反例，则反例集 $S \coloneqq \{n \in {\mathbb{N}} \mid \neg P(n)\}$ 非空。由 WOP 取最小反例 $m \in S$。则对一切 $k < m$ 必有 $P(k)$ 成立，按强归纳假设推出 $P(m)$ 成立，矛盾。故 $S = \emptyset$。
  (3) $\Rightarrow$ (2)：第一归纳法的前提比强归纳法更弱（从 $P(n)$ 推出 $P(n+1)$ 当然可从 $\forall k \le n, P(k)$ 推出 $P(n+1)$），只需单独补入 $P(0)$ 即得。
  (2) $\Rightarrow$ (1)：反证，设非空集 $S \subseteq {\mathbb{N}}$ 无最小元。定义 $P(n)$ 为“一切 $k \le n$ 均不在 $S$ 中”。则 $P(0)$ 必真（否则 $0$ 就是 $S$ 的最小元）；若 $P(n)$ 真，则 $n + 1$ 若属 $S$ 必为 $S$ 的最小元，矛盾，故 $P(n+1)$ 也真。由第一归纳法得一切 $n \notin S$，即 $S = \emptyset$，矛盾。 $\blacksquare$

> [!WARNING] 经典伪证拆解：“所有马颜色相同”
> 归纳步骤设“任意 $n$ 匹马同色”，面对 $n + 1$ 匹马时取前 $n$ 匹 $\{1,\dots,n\}$ 同色、后 $n$ 匹 $\{2,\dots,n+1\}$ 同色，声称两组交集非空故全部同色。漏洞在于 **$n = 1 \to n + 1 = 2$ 这唯一一步**：当 $n = 1$ 时 $\{1\} \cap \{2\} = \emptyset$，传递链在此处彻底断裂。每次写归纳法都必须核查递推论证是否真正覆盖了从基础情形到下一项的第一步。

## 2.4 代码镜像：Python 自动真值表与等价检验器

### Python：真值表验证 De Morgan 律、逆否等价与伪命题反例

下方脚本遍历所有布尔赋值检验命题逻辑重言式，并自动找出“错误否定”或“逆命题不等价”的最小反例。

```python
import itertools

def imp(p: bool, q: bool) -> bool:
    return (not p) or q

def check_equiv(expr1, expr2, n_vars: int):
    counterexamples = []
    for vals in itertools.product([False, True], repeat=n_vars):
        if expr1(*vals) != expr2(*vals):
            counterexamples.append(vals)
    return len(counterexamples) == 0, counterexamples

if __name__ == "__main__":
    print("Contrapositive:", check_equiv(imp, lambda p, q: imp(not q, not p), 2))
    print("Negation of imp:", check_equiv(lambda p, q: not imp(p, q), lambda p, q: p and not q, 2))
    print("Converse equal?:", check_equiv(imp, lambda p, q: imp(q, p), 2))
    print("Distribute (P or (Q and R)):",
          check_equiv(lambda p, q, r: p or (q and r),
                      lambda p, q, r: (p or q) and (p or r), 3))
```

## 本章习题

1. **2.1** **[基础]**
    写出下列陈述的精确逻辑否定（将 $\neg$ 彻底移到最内层），并判断原陈述与否定哪一个在 ${\mathbb{R}}$ 上为真：
    (a) $\forall x \in {\mathbb{R}},\; \exists y \in {\mathbb{R}},\; x + y = 0$；
    (b) $\exists y \in {\mathbb{R}},\; \forall x \in {\mathbb{R}},\; x + y = 0$；
    (c) $\forall\varepsilon > 0,\; \exists N \in {\mathbb{N}},\; \forall n \ge N,\; \frac{1}{n+1} < \varepsilon$。
2. **2.2** **[基础]**
    用逆否证明与反证法分别证明经典结论：
    (a) 对任意整数 $n$，若 $3 \mid n^2$ 则 $3 \mid n$；
    (b) $\sqrt{3}$ 是无理数（利用 (a)）。
3. **2.3** **[进阶]**
    使用第一数学归纳法完整证明两个经典恒等式与不等式：
    (a) 平方和公式 $\sum_{k=1}^n k^2 = \frac{n(n+1)(2n+1)}{6}$（$n \ge 1$）；
    (b) Bernoulli 不等式：对任意实数 $x \ge -1$ 与整数 $n \ge 0$，$(1 + x)^n \ge 1 + nx$（明确指出归纳步中何处用到 $x \ge -1$）。
4. **2.4** **[进阶]**
    使用**强数学归纳法**证明：（a）任何大于 $1$ 的整数均可分解为有限个素数之积；（b）邮资引理：用 $3$ 分和 $5$ 分邮票可以恰好凑出任意不少于 $8$ 分的整数邮资（指明需要检验哪几个连续基础情形）。
5. **2.5** **[挑战]**
    （**无限下降法：Fermat 经典模板**）利用良序原理证明：不存在正整数三元组 $(x, y, z)$ 满足 $x^2 + y^2 = 3z^2$。（提示：考察模 $3$ 的平方剩余仅能取 $0$ 或 $1$，导出 $3 \mid x, 3 \mid y$，进而构造严格更小的正整数解 $(x/3, y/3, z/3)$。）再以此证明单位圆 $x^2 + y^2 = 3$ 上不存在任何有理点。
6. **2.6** **[编程]**
    编写 Python 脚本在有限域 $\{1, 2, \dots, 20\}$ 上构造三类量词求值器，验证二元谓词 $P(x, y) : x \mid y$ 与 $Q(x, y) : x \le y$ 下“$\forall x\,\exists y$”与“$\exists y\,\forall x$”的真假差异，并自动找出使某命题为假的第一个反例 $(x, y)$；再对 $1 \le n \le 500$ 数值检验平方和公式与立方和公式 $(\sum_{k=1}^n k)^2 = \sum_{k=1}^n k^3$。
