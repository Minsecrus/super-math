# 第 4 章 初等数论热身：整除、同余与中国剩余定理

> [!TIP] 整数离散算术的最小闭环
> 在整数集 ${\mathbb{Z}}$ 上，加法、减法与乘法始终封闭，但除法通常留下余数。围绕“余数”展开的三件工具——带余除法与欧几里得算法、模 $m$ 同余与中国剩余定理、平方剩余与丢番图方程——构成了离散算术的核心骨架，也是进入卷二·第 1 章（Gödel $\beta$-函数）、卷四·第 4 章（商环与理想）与卷六《超级数论》的共同起点。

## 4.1 带余除法、欧几里得算法与 Bézout 恒等式

### 4.1.1 整除与带余除法

设 $a, b \in {\mathbb{Z}}$。若存在整数 $k$ 使 $b = ak$，则称 $a$ **整除** $b$（divides），记作 $a \mid b$；否则记作 $a \nmid b$。整除关系满足两条直接性质：(1) 传递性：$a \mid b$ 且 $b \mid c \implies a \mid c$；(2) 线性组合封闭：若 $d \mid a$ 且 $d \mid b$，则对任意整数 $x, y$ 都有 $d \mid (ax + by)$。

即便 $b$ 不能整除 $a$，仍可以把余下的零头唯一地截出来。例如 $23 = 5 \cdot 4 + 3$，$-23 = 5 \cdot (-5) + 2$（注意余数规定非负，所以商取 $-5$ 而非 $-4$）。

> [!IMPORTANT] 定理 4.1（带余除法）
> 对任意整数 $a \in {\mathbb{Z}}$ 与正整数 $b \ge 1$，存在**唯一**一对整数 $q, r \in {\mathbb{Z}}$，满足
>
> $$
> a = bq + r, \qquad 0 \le r < b.
> $$
>
>   其中 $q$ 称为商，$r$ 称为余数，常记作 $r = a \bmod b$。

**证明.** **存在性**：构造非负整数集合 $S \coloneqq \{a - bk \mid k \in {\mathbb{Z}},\; a - bk \ge 0\}$。当 $a \ge 0$ 时取 $k = 0$ 可知 $a \in S$；当 $a < 0$ 时取 $k = a$（因 $b \ge 1$，有 $a - ba = (-a)(b - 1) \ge 0$），故 $S$ 始终非空。由第 2 章良序原理，$S$ 含最小元 $r = a - bq \ge 0$。若 $r \ge b$，则 $r - b = a - b(q + 1) \ge 0$ 仍在 $S$ 中且严格小于 $r$，矛盾。因此 $0 \le r < b$。

  **唯一性**：设 $a = bq_1 + r_1 = bq_2 + r_2$，且 $0 \le r_1, r_2 < b$。两式相减得 $b(q_1 - q_2) = r_2 - r_1$。右边满足 $|r_2 - r_1| < b$，而左边是 $b$ 的整数倍，只能为 $0$。于是 $q_1 = q_2$ 且 $r_1 = r_2$。 $\blacksquare$

### 4.1.2 最大公因数、欧几里得算法与 Bézout 恒等式

对不全为零的整数 $a, b$，它们的**最大公因数**（greatest common divisor）$\gcd(a, b)$ 定义为能同时整除 $a$ 与 $b$ 的最大正整数。若 $\gcd(a, b) = 1$，则称 $a$ 与 $b$ **互素**（coprime）。最小公倍数记作 $\operatorname{lcm}(a, b)$。

如何不先做质因数分解就快速求 $\gcd(a, b)$？关键观察是：若 $a = bq + r$，则 $a, b$ 的公因数与 $b, r$ 的公因数*完全相同*——因为 $d \mid a$ 且 $d \mid b$ 推出 $d \mid (a - bq) = r$；反之 $d \mid b$ 且 $d \mid r$ 推出 $d \mid (bq + r) = a$。由此得

$$
\gcd(a, b) = \gcd(b, r) = \gcd(b, a \bmod b).
$$

反复用带余除法把大数换成更小的余数，由于余数严格递减且非负，有限步后必出现余数 $0$；最后一个非零余数便是 $\gcd(a, b)$。这就是**欧几里得算法**（Euclidean algorithm）。

以 $\gcd(240, 46)$ 为例：

$$
\begin{aligned}
240 &= 5 \cdot 46 + 10, & 46 &= 4 \cdot 10 + 6, \\
  10  &= 1 \cdot 6 + 4,   & 6  &= 1 \cdot 4 + 2, \qquad 4 = 2 \cdot 2 + 0.
\end{aligned}
$$

最后一个非零余数是 $2$，故 $\gcd(240, 46) = 2$。再把上述式子从后往前逐行回代（称为**扩展欧几里得算法**）：

$$
\begin{aligned}
2 &= 6 - 4 = 6 - (10 - 6) = 2 \cdot 6 - 10 \\
    &= 2(46 - 4 \cdot 10) - 10 = 2 \cdot 46 - 9 \cdot 10 \\
    &= 2 \cdot 46 - 9(240 - 5 \cdot 46) = (-9) \cdot 240 + 47 \cdot 46.
\end{aligned}
$$

（核对：$-2160 + 2162 = 2$。）回代法说明最大公因数总能写成 $a$ 与 $b$ 的整系数线性组合。

> [!IMPORTANT] 定理 4.2（Bézout 恒等式）
> 对任意不全为零的整数 $a, b$，记 $d = \gcd(a, b)$。则：
>
> 1. 存在整数 $x, y \in {\mathbb{Z}}$ 使得 $ax + by = d$；
> 2. 集合 $\{ax + by \mid x, y \in {\mathbb{Z}}\}$ 恰好等于 $d$ 的全部整数倍 $d{\mathbb{Z}}$，因此 $d$ 是该集合中最小的正整数。
>
>   特别地，$a, b$ 互素当且仅当存在整数 $x, y$ 使得 $ax + by = 1$。

**证明.** 令 $S \coloneqq \{ax + by \mid x, y \in {\mathbb{Z}},\; ax + by > 0\}$。因 $a, b$ 不全为零，取 $(x, y) = (\pm 1, 0)$ 或 $(0, \pm 1)$ 可见 $S$ 非空。由良序原理，取 $S$ 的最小元 $m = ax_0 + by_0 > 0$。

  先证 $m \mid a$：用带余除法写 $a = mq + r$（$0 \le r < m$），则

$$
r = a - q(ax_0 + by_0) = a(1 - qx_0) + b(-qy_0).
$$

  若 $r > 0$，则 $r \in S$ 且 $r < m$，与 $m$ 的最小性矛盾。故 $r = 0$，即 $m \mid a$。同理 $m \mid b$，所以 $m$ 是公因数，从而 $m \le d$。另一方面，由 $d \mid a$ 与 $d \mid b$ 得 $d \mid (ax_0 + by_0) = m$，从而 $d \le m$。故 $m = d$，(1) 得证。

  对于 (2)，任意 $ax + by$ 都是 $d$ 的倍数；反之任意 $kd = a(kx_0) + b(ky_0)$ 均形如 $ax + by$。若 $ax + by = 1$，则 $d \mid 1$，故 $d = 1$；反向由 (1) 立得。 $\blacksquare$

### 4.1.3 Euclid 引理与算术基本定理

大于 $1$ 的整数 $p$ 若只有正因数 $1$ 和 $p$，称为**素数**（prime）；否则称为**合数**。由 Bézout 恒等式可以直接推出素数的整除特征，再由此证明质因数分解的唯一性。

> [!IMPORTANT] 引理 4.3（Euclid 引理）
> 若素数 $p$ 满足 $p \mid ab$（$a, b \in {\mathbb{Z}}$），则 $p \mid a$ 或 $p \mid b$。推广到有限个因子：若 $p \mid a_1 a_2 \cdots a_k$，则存在某个 $i$ 使 $p \mid a_i$。

**证明.** 若 $p \mid a$ 则结论已成立。否则因 $p$ 只有正因数 $1$ 和 $p$，必有 $\gcd(p, a) = 1$。由 Bézout 恒等式存在整数 $x, y$ 使 $px + ay = 1$。两边同乘 $b$ 得 $pbx + aby = b$。左端第一项显然被 $p$ 整除，第二项因 $p \mid ab$ 也被 $p$ 整除，故 $p \mid b$。有限多个因子的情形对 $k$ 用数学归纳法即得。 $\blacksquare$

> [!IMPORTANT] 定理 4.4（算术基本定理（唯一素因子分解））
> 每个大于 $1$ 的整数 $n$ 都可以写成有限个素数的乘积
>
> $$
> n = p_1^{e_1} p_2^{e_2} \cdots p_k^{e_k} \qquad (p_1 < p_2 < \cdots < p_k,\; e_i \ge 1),
> $$
>
>   且这种表示在不计因子次序的意义下是**唯一**的。

**证明.** 存在性已在第 2 章习题 2.4 中由强归纳法证出。下面对 $n$ 用强归纳法证明唯一性：设 $n$ 有两种素数乘积写法

$$
n = p_1 p_2 \cdots p_r = q_1 q_2 \cdots q_s \qquad (p_1 \le \cdots \le p_r,\; q_1 \le \cdots \le q_s).
$$

  因为 $p_1 \mid q_1 q_2 \cdots q_s$，由 Euclid 引理知存在某个 $j$ 使 $p_1 \mid q_j$。但 $p_1, q_j$ 都是素数，只能 $p_1 = q_j$。同理 $q_1$ 也等于某个 $p_i$，于是 $p_1 \le p_i = q_1 \le q_j = p_1$，故 $p_1 = q_1$。两边同时约去 $p_1$ 得 $n / p_1 = p_2 \cdots p_r = q_2 \cdots q_s$。若 $n / p_1 = 1$，则 $r = s = 1$；否则由强归纳假设知余下素因子序列完全相同。 $\blacksquare$

若将正整数写成 $a = \prod_p p^{a_p}$ 与 $b = \prod_p p^{b_p}$（允许指数为 $0$），则

$$
\gcd(a, b) = \prod_p p^{\min(a_p, b_p)}, \qquad \operatorname{lcm}(a, b) = \prod_p p^{\max(a_p, b_p)}.
$$

由恒等式 $\min(u, v) + \max(u, v) = u + v$ 立得 $\gcd(a, b) \cdot \operatorname{lcm}(a, b) = ab$。

## 4.2 同余算术、中国剩余定理与经典小定理

### 4.2.1 同余关系、剩余类环 ${\mathbb{Z}}/m{\mathbb{Z}}$ 与模逆元

固定正整数 $m \ge 1$。若 $m \mid (a - b)$，则称 $a$ 与 $b$ **模 $m$ 同余**（congruent modulo $m$），记作 $a \equiv b \pmod{m}$。第 1 章已验证这是 ${\mathbb{Z}}$ 上的等价关系，其商集记作 ${\mathbb{Z}}/m{\mathbb{Z}} = \{[0], [1], \dots, [m - 1]\}$。

同余与加、减、乘完全兼容：若 $a \equiv a' \pmod{m}$ 且 $b \equiv b' \pmod{m}$，则

$$
a \pm b \equiv a' \pm b' \pmod{m}, \qquad ab \equiv a'b' \pmod{m}.
$$

（证明：$(ab - a'b') = (a - a')b + a'(b - b')$，两项都被 $m$ 整除。）因此 ${\mathbb{Z}}/m{\mathbb{Z}}$ 上可以良定义加法 $[a] + [b] \coloneqq [a + b]$ 与乘法 $[a][b] \coloneqq [ab]$，构成**剩余类环**（卷四·第 4 章将系统推广）。

**除法需要格外小心**：例如 $2 \cdot 3 \equiv 2 \cdot 6 \pmod{6}$，但 $3 \not\equiv 6 \pmod{6}$。只有当存在整数 $x$ 满足 $ax \equiv 1 \pmod{m}$ 时，才称 $x$ 是 $a$ 的**模 $m$ 逆元**（记作 $a^{-1} \bmod m$）。由 Bézout 恒等式：

$$
\exists x \in {\mathbb{Z}},\; ax \equiv 1 \pmod{m}
  \iff \exists x, y \in {\mathbb{Z}},\; ax + my = 1
  \iff \gcd(a, m) = 1.
$$

扩展欧几里得算法求出的系数 $x$ 直接给出模逆元。特别地，当 $m = p$ 为素数时，每个非零剩余类 $[1], \dots, [p - 1]$ 都与 $p$ 互素从而可逆，${\mathbb{Z}}/p{\mathbb{Z}}$ 构成一个**有限域** $\mathbb{F}_p$。一般地，将 ${\mathbb{Z}}/m{\mathbb{Z}}$ 中所有可逆剩余类（即与 $m$ 互素的剩余类）构成的集合记为 $({\mathbb{Z}}/m{\mathbb{Z}})^\times$，其元素个数就是 **Euler 函数**

$$
\varphi(m) \coloneqq \bigl|\{k \in \{1, 2, \dots, m\} \mid \gcd(k, m) = 1\}\bigr|.
$$

例如 $\varphi(1) = 1$，$\varphi(p) = p - 1$，对素数幂则有 $\varphi(p^e) = p^e - p^{e-1} = p^{e-1}(p - 1)$（因为 $1$ 到 $p^e$ 中恰好有 $p^{e-1}$ 个 $p$ 的倍数）。

### 4.2.2 中国剩余定理（CRT）

考虑经典问题：求一个整数 $x$，使其满足

$$
x \equiv 2 \pmod{3}, \qquad x \equiv 3 \pmod{5}, \qquad x \equiv 2 \pmod{7}.
$$

核心想法是构造“单点开关”基数：令总模 $M = 3 \cdot 5 \cdot 7 = 105$，再分别取 $M_1 = M/3 = 35$、$M_2 = M/5 = 21$、$M_3 = M/7 = 15$。显然 $M_1$ 在模 $5, 7$ 下都为 $0$，只在模 $3$ 下非零；找出它的模 $3$ 逆元 $y_1 = 2$（因 $35 \cdot 2 = 70 \equiv 1 \pmod{3}$），则 $e_1 = M_1 y_1 = 70$ 满足模 $3$ 余 $1$、模 $5, 7$ 余 $0$。同理 $e_2 = 21 \cdot 1 = 21$、$e_3 = 15 \cdot 1 = 15$。拼装得

$$
x = 2 \cdot 70 + 3 \cdot 21 + 2 \cdot 15 = 233 \equiv 23 \pmod{105}.
$$

核验：$23 \bmod 3 = 2$、$23 \bmod 5 = 3$、$23 \bmod 7 = 2$。

> [!IMPORTANT] 定理 4.5（中国剩余定理（CRT））
> 设正整数 $m_1, m_2, \dots, m_k$ 两两互素（$i \neq j \implies \gcd(m_i, m_j) = 1$），记 $M \coloneqq m_1 m_2 \cdots m_k$。则对任意整数 $a_1, \dots, a_k$，同余方程组
>
> $$
> x \equiv a_i \pmod{m_i} \qquad (i = 1, 2, \dots, k)
> $$
>
>   在模 $M$ 意义下存在**唯一**解。用商环语言说，映射 $\Phi : {\mathbb{Z}}/M{\mathbb{Z}} \to \prod_{i=1}^k {\mathbb{Z}}/m_i{\mathbb{Z}}$、$[x]_M \mapsto ([x]_{m_1}, \dots, [x]_{m_k})$ 是保持加乘的双射（环同构）。

**证明.** **构造性存在证明**：令 $M_i \coloneqq M / m_i = \prod_{j \neq i} m_j$。因每个 $m_j$（$j \neq i$）都与 $m_i$ 互素，乘积 $M_i$ 也与 $m_i$ 互素（否则若有素数 $p$ 同时整除 $m_i$ 与 $M_i$，由 Euclid 引理 $p$ 必整除某个 $m_j$，矛盾）。因此存在模逆元 $y_i$ 使 $M_i y_i \equiv 1 \pmod{m_i}$。令

$$
x \coloneqq \sum_{i=1}^k a_i M_i y_i.
$$

  对任意固定的 $r \in \{1, \dots, k\}$，当 $i \neq r$ 时 $m_r \mid M_i$，故第 $i$ 项模 $m_r$ 为 $0$；仅当 $i = r$ 时 $a_r M_r y_r \equiv a_r \cdot 1 = a_r \pmod{m_r}$。因此 $x$ 满足全部 $k$ 条同余式。

  **唯一性**：若 $x$ 与 $x'$ 都是解，则对每个 $i$ 有 $m_i \mid (x - x')$。因 $m_1, \dots, m_k$ 两两互素，按算术基本定理各 $m_i$ 的素因子幂互不重叠，故乘积 $M \mid (x - x')$，即 $x \equiv x' \pmod{M}$。 $\blacksquare$

CRT 顺便给出 $\varphi$ 的显式计算公式：映射 $\Phi$ 把“模 $M$ 可逆”恰好映到“每个分量模 $m_i$ 都可逆”，所以 $\gcd(m, n) = 1 \implies \varphi(mn) = \varphi(m)\varphi(n)$（**积性**）。对素因子分解 $n = \prod p_i^{e_i}$ 逐项相乘，即得

$$
\varphi(n) = \prod_{i=1}^k \varphi(p_i^{e_i}) = \prod_{i=1}^k p_i^{e_i}\!\left(1 - \frac{1}{p_i}\right) = n \prod_{p \mid n}\left(1 - \frac{1}{p}\right).
$$

### 4.2.3 Euler 定理、Fermat 小定理与 Wilson 定理

在模 $m$ 的可逆集合 $({\mathbb{Z}}/m{\mathbb{Z}})^\times$ 中，把所有元素同时乘以一个固定可逆元 $a$，仅仅是将它们重新洗牌。这一观察直接导出数论中应用最广的三条定理。

> [!IMPORTANT] 定理 4.6（Euler 定理与 Fermat 小定理）
> (1) **Euler 定理**：若 $m \ge 1$ 且 $\gcd(a, m) = 1$，则
>
> $$
> a^{\varphi(m)} \equiv 1 \pmod{m}.
> $$
>
>   (2) **Fermat 小定理**：若 $p$ 为素数，则对任意整数 $a$ 有 $a^p \equiv a \pmod{p}$；特别地，若 $p \nmid a$，则 $a^{p-1} \equiv 1 \pmod{p}$。

**证明.** 令 $R = \{r_1, r_2, \dots, r_s\}$（$s = \varphi(m)$）为 $\{1, \dots, m\}$ 中与 $m$ 互素的全部整数。考虑集合 $aR \bmod m \coloneqq \{ar_1 \bmod m, \dots, ar_s \bmod m\}$。首先，因 $a$ 与每个 $r_i$ 都和 $m$ 互素，故 $\gcd(ar_i, m) = 1$，结果仍落在 $R$ 中。其次，若 $ar_i \equiv ar_j \pmod{m}$，两边乘以 $a$ 的模 $m$ 逆元得 $r_i \equiv r_j \pmod{m}$，故 $i = j$。所以 $aR \bmod m$ 与 $R$ 是同一个集合的两种排列。

  将两集合中所有元素分别连乘：

$$
\prod_{i=1}^s (ar_i) \equiv \prod_{i=1}^s r_i \pmod{m}
    \;\Longrightarrow\;
    a^s \prod_{i=1}^s r_i \equiv \prod_{i=1}^s r_i \pmod{m}.
$$

  由于每个 $r_i$ 都与 $m$ 互素，乘积 $P = \prod r_i$ 也与 $m$ 互素，两边乘以 $P^{-1} \bmod m$ 即得 $a^{\varphi(m)} \equiv 1 \pmod{m}$。

  对于 (2)，取 $m = p$ 且 $p \nmid a$ 时 $\varphi(p) = p - 1$，故 $a^{p-1} \equiv 1 \pmod{p}$，再乘 $a$ 得 $a^p \equiv a \pmod{p}$；若 $p \mid a$，两边均余 $0$，显然成立。 $\blacksquare$

> [!IMPORTANT] 定理 4.7（Wilson 定理）
> 正整数 $p \ge 2$ 是素数，当且仅当 $(p - 1)! \equiv -1 \pmod{p}$。

**证明.** 若 $p = 2$，$(2 - 1)! = 1 \equiv -1 \pmod{2}$ 成立。设 $p$ 为奇素数，在 $\{1, 2, \dots, p - 1\}$ 中每个元素都有唯一模 $p$ 逆元。哪些元素恰好是自己的逆元？方程 $x^2 \equiv 1 \pmod{p}$ 即 $p \mid (x - 1)(x + 1)$，由 Euclid 引理知只能 $x \equiv 1$ 或 $x \equiv p - 1 \equiv -1 \pmod{p}$。于是中间的 $p - 3$ 个元素 $\{2, 3, \dots, p - 2\}$ 恰好两两配成乘积余 $1$ 的互逆对，全部相乘后

$$
(p - 1)! \equiv 1 \cdot \underbrace{1 \cdot 1 \cdots 1}_{(p-3)/2\text{ 对}} \cdot (-1) \equiv -1 \pmod{p}.
$$

  （例：$p = 7$ 时 $6! = 720 = 102 \cdot 7 + 6 \equiv -1 \pmod{7}$。）

  反之，若 $p$ 为合数，写 $p = ab$（$1 < a, b < p$）。则 $a \mid (p - 1)!$，故 $(p - 1)!$ 与 $p$ 的公因数至少为 $a > 1$，不可能满足 $(p - 1)! \equiv -1 \pmod{p}$（否则 $a \mid 1$，矛盾）。 $\blacksquare$

## 4.3 原根、二次剩余与初等丢番图方程

### 4.3.1 阶与原根

当 $\gcd(a, m) = 1$ 时，由 Euler 定理知总有正整数 $k$ 使 $a^k \equiv 1 \pmod{m}$。最小的正整数 $k$ 称为 $a$ 模 $m$ 的**阶**（order），记作 $\operatorname{ord}_m(a)$。用带余除法写任意 $n = qk + r$（$0 \le r < k$）可见：$a^n \equiv 1 \pmod{m} \iff k \mid n$，特别是 $\operatorname{ord}_m(a) \mid \varphi(m)$。

若 $\operatorname{ord}_m(a) = \varphi(m)$，则称 $a$ 是模 $m$ 的**原根**（primitive root），此时幂次 $1, a, a^2, \dots, a^{\varphi(m)-1}$ 遍历整个 $({\mathbb{Z}}/m{\mathbb{Z}})^\times$。例如在 $m = 7$ 下：

$$
3^1 \equiv 3,\; 3^2 \equiv 2,\; 3^3 \equiv 6,\; 3^4 \equiv 4,\; 3^5 \equiv 5,\; 3^6 \equiv 1 \pmod{7},
$$

所以 $3$ 是模 $7$ 的原根；而 $2$ 的幂次在 $2, 4, 1$ 间循环，阶仅为 $3$。一个重要结构定理指出：对每个素数 $p$，模 $p$ 至少存在一个原根（证明利用有限域上 $d$ 次多项式至多 $d$ 个根与 $\sum_{d\mid n}\varphi(d)=n$，详见卷四·第 7 章）。

### 4.3.2 Legendre 符号与二次互反律

设 $p$ 为奇素数，$p \nmid a$。若同余方程 $x^2 \equiv a \pmod{p}$ 有解，称 $a$ 为模 $p$ 的**二次剩余**（quadratic residue）；否则称为**二次非剩余**。定义 **Legendre 符号**：

$$
\left(\frac{a}{p}\right) \coloneqq
  \begin{cases}
    1, & p \nmid a \text{ 且 } a \text{ 是模 } p \text{ 二次剩余}, \\
    -1, & p \nmid a \text{ 且 } a \text{ 是模 } p \text{ 二次非剩余}, \\
    0, & p \mid a.
  \end{cases}
$$

在 $p = 13$ 下，计算 $1^2, 2^2, \dots, 6^2 \bmod 13$ 得二次剩余集合为 $\{1, 4, 9, 3, 12, 10\}$（因为 $(p - k)^2 \equiv k^2 \pmod{p}$，正好是全部 $12$ 个非零类的一半），其余 $\{2, 5, 6, 7, 8, 11\}$ 为二次非剩余。

> [!IMPORTANT] 命题 4.8（Euler 判别准则）
> 对奇素数 $p$ 与任意整数 $a$，有
>
> $$
> \left(\frac{a}{p}\right) \equiv a^{(p-1)/2} \pmod{p}.
> $$
>
>   由此立得完全积性 $\left(\frac{ab}{p}\right) = \left(\frac{a}{p}\right)\left(\frac{b}{p}\right)$ 以及第一补充律 $\left(\frac{-1}{p}\right) = (-1)^{(p-1)/2}$。

**证明.** 若 $p \mid a$，两边均余 $0$。下设 $p \nmid a$。由 Fermat 小定理，$(a^{(p-1)/2} - 1)(a^{(p-1)/2} + 1) = a^{p-1} - 1 \equiv 0 \pmod{p}$，故 $a^{(p-1)/2} \equiv \pm 1 \pmod{p}$。

  若 $a \equiv x^2 \pmod{p}$，则 $a^{(p-1)/2} \equiv x^{p-1} \equiv 1 \pmod{p}$。若 $a$ 是二次非剩余，则对每个 $i \in \{1, \dots, p - 1\}$，唯一满足 $ij \equiv a \pmod{p}$ 的 $j \in \{1, \dots, p - 1\}$ 必不同于 $i$（否则 $i^2 \equiv a$）。于是这 $p - 1$ 个数恰好配成 $(p - 1)/2$ 对，每对乘积余 $a$。全部连乘并结合 Wilson 定理：

$$
-1 \equiv (p - 1)! \equiv a^{(p-1)/2} \pmod{p}.
$$

  注意 $p$ 为奇素数时 $1 \not\equiv -1 \pmod{p}$，故左右取值完全一致。完全积性直接由 $(ab)^{(p-1)/2} = a^{(p-1)/2} b^{(p-1)/2}$ 与 $\pm 1$ 在模 $p$ 下可区分推出；令 $a = -1$ 得第一补充律。 $\blacksquare$

> [!IMPORTANT] 定理 4.9（二次互反律，陈述）
> 设 $p, q$ 为两个不同的奇素数。则：
>
> $$
> \left(\frac{2}{p}\right) = (-1)^{(p^2 - 1)/8}, \qquad
>     \left(\frac{p}{q}\right)\left(\frac{q}{p}\right) = (-1)^{\frac{p-1}{2}\cdot\frac{q-1}{2}}.
> $$
>
>   换言之，仅当 $p \equiv q \equiv 3 \pmod{4}$ 时两者反号，其余情形均同号（完整证明见卷六）。

计算两例以感受其威力（并与 $p = 13$ 的直接列举核对）：

- $13 \equiv 1 \pmod{4}$，故 $\left(\frac{3}{13}\right) = \left(\frac{13}{3}\right) = \left(\frac{1}{3}\right) = 1$（确有 $4^2 = 16 \equiv 3 \pmod{13}$）；
- $\left(\frac{5}{13}\right) = \left(\frac{13}{5}\right) = \left(\frac{3}{5}\right) = \left(\frac{5}{3}\right) = \left(\frac{2}{3}\right) = -1$，且 $\left(\frac{2}{13}\right) = (-1)^{(169-1)/8} = (-1)^{21} = -1$，均与前文非剩余表吻合。

### 4.3.3 初等丢番图方程：勾股数组与 Pell 方程

只允许整数解的代数方程称为**丢番图方程**（Diophantine equation）。本节展示两类最经典的原型（无穷下降法见第 2 章习题 2.5）。

**(1) 本原勾股数组**：正整数 $(x, y, z)$ 满足 $x^2 + y^2 = z^2$ 且 $\gcd(x, y, z) = 1$。首先 $x, y$ 不可能同为偶数（否则 $z$ 也偶），也不可能同为奇数（因为奇数平方余 $1 \bmod 4$，两奇数平方之和余 $2 \bmod 4$，而任何整数平方只余 $0$ 或 $1 \bmod 4$）。不妨设 $x$ 奇 $y$ 偶，则 $z$ 奇。移项分解得

$$
\left(\frac{y}{2}\right)^2 = \frac{z + x}{2} \cdot \frac{z - x}{2}.
$$

右端两因子互素（若素数 $p$ 同除它们，则 $p$ 除其和 $z$ 与其差 $x$，与本原性矛盾）。由算术基本定理，两个互素正整数乘积为完全平方，则各自必为完全平方：记 $\frac{z+x}{2} = u^2$、$\frac{z-x}{2} = v^2$（$u > v > 0$，$\gcd(u, v) = 1$ 且一奇一偶，否则 $x, z$ 同偶）。解出全部本原勾股数组的参数化公式：

$$
x = u^2 - v^2, \qquad y = 2uv, \qquad z = u^2 + v^2.
$$

例如 $(u, v) = (2, 1)$ 给出 $(3, 4, 5)$；$(u, v) = (3, 2)$ 给出 $(5, 12, 13)$。

**(2) Pell 方程 $x^2 - dy^2 = 1$ 初探**：这里 $d$ 为非平方正整数。以 $d = 2$ 为例，最小正整数解是 $(x_1, y_1) = (3, 2)$（$9 - 8 = 1$）。把等式写成 $(3 + 2\sqrt{2})(3 - 2\sqrt{2}) = 1$，两边同取 $k$ 次方并记 $x_k + y_k\sqrt{2} \coloneqq (3 + 2\sqrt{2})^k$，共轭式自动为 $x_k - y_k\sqrt{2} = (3 - 2\sqrt{2})^k$，两式相乘即得

$$
x_k^2 - 2y_k^2 = (x_k + y_k\sqrt{2})(x_k - y_k\sqrt{2}) = 1^k = 1.
$$

于是从一组基本解便能生成无穷多组正整数解：$(3, 2)$、$(17, 12)$、$(99, 70)$、$(577, 408)$……（核对 $17^2 - 2\cdot 12^2 = 289 - 288 = 1$，$99^2 - 2\cdot 70^2 = 9801 - 9800 = 1$）。Pell 方程的解结构与二次实数域单位群相连，系统理论见卷六·第 1、9 章。

## 4.4 代码镜像：扩展欧几里得、CRT 与二次剩余

### Python：扩展欧几里得、CRT 求解器、快速模幂与二次剩余表

下方脚本实现本章四项核心计算：扩展欧几里得算法、两两互素模数的 CRT 构造解、Python 内置平方–乘快速模幂，以及利用 Euler 判别准则生成的模 $13$ 二次剩余表。

```python
def ext_gcd(a: int, b: int):
    # 返回 (g, x, y) 满足 a*x + b*y = g = gcd(a, b)
    if b == 0:
        return (abs(a), 1 if a >= 0 else -1, 0)
    g, x1, y1 = ext_gcd(b, a % b)
    return g, y1, x1 - (a // b) * y1

def crt(remainders, moduli):
    M = 1
    for m in moduli:
        M *= m
    total = 0
    for a, m in zip(remainders, moduli):
        Mi = M // m
        g, yi, _ = ext_gcd(Mi, m)
        assert g == 1
        total = (total + a * Mi * (yi % m)) % M
    return total, M

def legendre(a: int, p: int) -> int:
    v = pow(a, (p - 1) // 2, p)
    return -1 if v == p - 1 else v

if __name__ == "__main__":
    g, x, y = ext_gcd(240, 46)
    print(f"ext_gcd(240,46) = ({g}, {x}, {y}), check={240*x+46*y}")
    sol, mod = crt([2, 3, 2], [3, 5, 7])
    print(f"CRT x = {sol} (mod {mod})")
    print("2^100 mod 13 =", pow(2, 100, 13))
    qr = [a for a in range(1, 13) if legendre(a, 13) == 1]
    nqr = [a for a in range(1, 13) if legendre(a, 13) == -1]
    print("mod 13 QR :", qr)
    print("mod 13 NQR:", nqr)
```

  **运行结果与观察**：程序输出 `ext_gcd(240,46) = (2, -9, 47), check=2`；CRT 求解器返回 `x = 23 (mod 105)`；快速模幂给出 $2^{100} \equiv 3 \pmod{13}$（核对 Fermat 小定理：$100 = 8\cdot 12 + 4$，故 $2^{100} \equiv 2^4 = 16 \equiv 3 \pmod{13}$）；模 $13$ 二次剩余为 `[1, 3, 4, 9, 10, 12]`，非剩余为 `[2, 5, 6, 7, 8, 11]`，恰各占 $6$ 个。

> [!WARNING] 三个高频模算术误区
> (1) **模数下随意消去公因子**：从 $ac \equiv bc \pmod{m}$ 只能推出 $a \equiv b \pmod{m / \gcd(c, m)}$，不能无条件去掉 $c$；
>   (2) **指数也按模 $m$ 化简**：计算 $a^k \bmod m$（$\gcd(a, m) = 1$）时，指数应当模 $\varphi(m)$ 而不是模 $m$；
>   (3) **把 CRT 误用到不互素模数**：例如 $x \equiv 1 \pmod{4}$ 与 $x \equiv 2 \pmod{6}$ 无解（奇偶矛盾），因为 $\gcd(4, 6) = 2 \nmid (2 - 1)$。

> [!NOTE] 从初等数论走向卷四、卷六与卷九
> 本章的带余除法与唯一分解在卷四·第 4 章抽象为欧氏整环（ED）与唯一分解整环（UFD）；同余环 ${\mathbb{Z}}/m{\mathbb{Z}}$ 与 CRT 推广为商环与理想互素定理；Euler 定理与模幂支撑卷九·第 18 章 RSA 公钥密码与卷六·第 5 章素性检测；二次互反律与 Pell 方程则是卷六·第 1、8、9 章类域论、Hasse–Minkowski 局部整体原理与连分数逼近的原型。

## 本章习题

1. **4.1** **[基础]**
    用扩展欧几里得算法计算 $d = \gcd(161, 112)$ 并找出一组整数 $x, y$ 使 $161x + 112y = d$；再据此求线性同余方程 $161x \equiv 21 \pmod{112}$ 的全部模 $112$ 解。
2. **4.2** **[基础]**
    求解同余方程组 $x \equiv 1 \pmod{4}$、$x \equiv 2 \pmod{5}$、$x \equiv 3 \pmod{7}$ 在模 $140$ 下的唯一解；并用 $\varphi$ 的积性公式计算 $\varphi(140)$ 与 $3^{1000} \bmod 140$。
3. **4.3** **[进阶]**
    利用 Wilson 定理与二次剩余的结合证明：对奇素数 $p$，同余方程 $x^2 \equiv -1 \pmod{p}$ 有解，当且仅当 $p \equiv 1 \pmod{4}$（提示：当 $p = 4k + 1$ 时，把 $(p - 1)! = \prod_{j=1}^{2k} j(p - j)$ 模 $p$ 化简为 $((2k)!)^2 \cdot (-1)^{2k}$）。
4. **4.4** **[进阶]**
    用二次互反律（及两条补充律）手算下列 Legendre 符号的值，并用具体平方或枚举小素数表核验：
    (a) $\left(\frac{7}{29}\right)$；
    (b) $\left(\frac{11}{31}\right)$；
    (c) 判断方程 $x^2 \equiv 14 \pmod{41}$ 是否有整数解。
5. **4.5** **[挑战]**
    （**无穷下降法证明 $x^4 + y^4 = z^2$ 无正整数解**）借助本原勾股数组的参数化公式证明不存在正整数 $(x, y, z)$ 满足 $x^4 + y^4 = z^2$。提示：用良序原理挑出 $z$ 最小的解，说明 $\gcd(x, y) = 1$ 后将 $(x^2, y^2, z)$ 写成 $(u^2 - v^2, 2uv, u^2 + v^2)$，再对 $x^2 + v^2 = u^2$ 第二次应用参数化构造出更小的 $z'$（这一结果立即推出 Fermat 大定理的 $n = 4$ 情形）。
6. **4.6** **[编程]**
    编写纯 Python 脚本完成两项实验：(a) 在 $p = 997$ 下验证 Fermat 小定理（随机抽 $20$ 个底数）与 Wilson 定理（计算 $996! \bmod 997$），并找出模 $997$ 的最小正原根；(b) 生成 Pell 方程 $x^2 - 3y^2 = 1$（基本解 $(x_1, y_1) = (2, 1)$）的前 $8$ 组正整数解，检查全部满足 $x^2 - 3y^2 = 1$ 并打印 $x_k / y_k$ 与 $\sqrt{3}$ 的绝对误差。
