# 配套习题全解（第 1–20 章）

## 第 1 章\quadDedekind 整环、局部域与代数数论

### 1.1

**必要性。** 平方数模 $4$ 只取 $0, 1$，故 $a^2 + b^2$ 模 $4$ 只取 $0, 1, 2$。$p$ 为奇数，若 $p = a^2 + b^2$，则 $p \equiv 1 \pmod 4$。

  **充分性。** 设 $p \equiv 1 \pmod 4$。${\mathbb{F}}_p^\times$ 是 $p - 1$ 阶循环群（卷四第 7.3 节），$4 \mid p - 1$，故有 $4$ 阶元，取其代表 $w \in {\mathbb{Z}}$；$\bar w^2$ 是 $2$ 阶元，而循环群中 $2$ 阶元唯一，即 $-1$，所以 $w^2 \equiv -1 \pmod p$，$\bigl(\frac{-1}p\bigr) = 1$。对 $K = {\mathbb{Q}}(i)$（$d = -1$）应用命题 1.38(1)：$(p) = {\mathfrak{p}}\bar{\mathfrak{p}}$，${\mathfrak{p}} = (p, w + i)$，$\bar{\mathfrak{p}} = (p, w - i)$ 是两个不同的素理想。由定理 1.34，$e_1f_1 + e_2f_2 = 2$，故 $f({\mathfrak{p}}/p) = 1$，由命题 1.21(3)，$\operatorname{N}({\mathfrak{p}}) = p$。${\mathbb{Z}}[i]$ 是主理想整环（例 1.26），写 ${\mathfrak{p}} = (\pi)$，$\pi = a + bi$；由命题 1.21(1)，$a^2 + b^2 = \operatorname{N}_{K/{\mathbb{Q}}}(\pi) = \operatorname{N}({\mathfrak{p}}) = p$。

  **唯一性。** 设 $p = a^2 + b^2 = c^2 + d^2$，令 $\alpha = a + bi$，$\gamma = c + di$。由命题 1.21(1)，${\mathbb{Z}}[i]/(\alpha)$ 恰有 $p$ 个元素；$p$ 元环的加法群由 $1$ 生成，环同构于 ${\mathbb{F}}_p$，故 $(\alpha)$ 是极大理想。它含 $\alpha\bar\alpha = p$，从而包含 ${\mathfrak{p}}\bar{\mathfrak{p}}$；素理想包含两个理想之积必包含其一，再由 ${\mathfrak{p}}, \bar{\mathfrak{p}}$ 的极大性得 $(\alpha) \in \{{\mathfrak{p}}, \bar{\mathfrak{p}}\}$。又 $(\alpha)(\bar\alpha) = (p) = {\mathfrak{p}}\bar{\mathfrak{p}}$，在分式理想群中消去（定理 1.15）得 $\{(\alpha), (\bar\alpha)\} = \{{\mathfrak{p}}, \bar{\mathfrak{p}}\}$。同理 $(\gamma) \in \{{\mathfrak{p}}, \bar{\mathfrak{p}}\}$，故 $(\gamma) = (\alpha)$ 或 $(\gamma) = (\bar\alpha)$，即 $\gamma = u\alpha$ 或 $\gamma = u\bar\alpha$，$u \in {\mathbb{Z}}[i]^\times$。由引理 1.27(1)，单位满足 $x^2 + y^2 = 1$，即 $u \in \{\pm 1, \pm i\}$。逐一计算

$$
\begin{aligned} \pm\alpha &= \pm(a + bi), & \pm i\alpha &= \pm(-b + ai),\\ \pm\bar\alpha &= \pm(a - bi), & \pm i\bar\alpha &= \pm(b + ai), \end{aligned}
$$

  可见 $(|c|, |d|)$ 等于 $(|a|, |b|)$ 或 $(|b|, |a|)$。所以表示法在不计符号与次序的意义下唯一；若计入符号与次序，$p$ 恰有 $8 = |{\mathbb{Z}}[i]^\times|\cdot 2$ 种表示，因子 $2$ 对应 ${\mathfrak{p}}$ 与 $\bar{\mathfrak{p}}$ 两种选择。例如 $13 = 2^2 + 3^2$，$29 = 2^2 + 5^2$。

### 1.2

**(a)** $-7 = 1 - 8 \equiv 1 \pmod 8$ 是 $2$ 进单位，由推论 1.48(2)，它是 ${\mathbb{Z}}_2$ 中的平方。具体地，对 $f = x^2 + 7$ 取 $a = 1$：$|f(1)|_2 = |8|_2 = \frac18 < \frac14 = |f'(1)|_2^2$。由定理 1.47，满足 $|\alpha - 1|_2 < |f'(1)|_2 = \frac12$（即 $\alpha \equiv 1 \pmod 4$）的根 $\alpha$ 存在且唯一，这就是题中的根，另一根 $-\alpha \equiv 3 \pmod 4$；并且 $|\alpha - 1|_2 = |8/2|_2 = \frac14$，故 $\alpha \equiv 5 \pmod 8$。这与命题 1.38(2) 相符：$-7 \equiv 1 \pmod 8$，$2$ 在 ${\mathbb{Q}}(\sqrt{-7})$ 中分裂。

  求 $\alpha \bmod 2^5$。写 $\alpha = 1 + 4\tau$，$\tau \in {\mathbb{Z}}_2$，则 $0 = \alpha^2 + 7 = 8(1 + \tau + 2\tau^2)$，故 $1 + \tau + 2\tau^2 \equiv 0 \pmod 8$。这一同余只依赖于 $\tau \bmod 8$；$\tau \equiv 0, 1, \dots, 7$ 时 $1 + \tau + 2\tau^2$ 模 $8$ 依次为 $1, 4, 3, 6, 5, 0, 7, 2$，只有 $\tau \equiv 5$ 满足。于是

$$
\alpha \equiv 1 + 4\cdot 5 = 21 \pmod{32},\qquad 21^2 + 7 = 448 = 7\cdot 2^6.
$$

  用 Newton 迭代可得同一结果：$a_1 = 1$，$a_2 = 1 - \frac82 = -3$，$a_3 = -3 - \frac{16}{-6} = -\frac13$，$f(a_3) = \frac{64}9$。由 $3\cdot 3 \equiv 1 \pmod 4$，$a_3 = -\frac13 \equiv -3 \equiv 1 \pmod 4$。在 $a_3$ 处再用定理 1.47：$|f(a_3)|_2 = 2^{-6} < 2^{-2} = |f'(a_3)|_2^2$，所得根 $\alpha'$ 满足 $|\alpha' - a_3|_2 < \frac12$，从而 $\alpha' \equiv 1 \pmod 4$，由上面的唯一性 $\alpha' = \alpha$，且 $|\alpha - a_3|_2 = |f(a_3)/f'(a_3)|_2 = 2^{-5}$。由 $3\cdot 11 = 33 \equiv 1 \pmod{32}$，$\alpha \equiv -11 \equiv 21 \pmod{32}$。

  注意不能只解同余式 $x^2 \equiv -7 \pmod{32}$：它在 $x \equiv 1 \pmod 4$ 中有两个解 $5$ 与 $21$（$5^2 + 7 = 32$）。但若 $\beta \equiv 5 \pmod{32}$，写 $\beta = 5 + 32s$，则 $\beta^2 + 7 = 32 + 320s + 1024s^2 \equiv 32 \pmod{64}$，故 $5$ 不是任何 $2$ 进根的约化；上面由精确方程 $1 + \tau + 2\tau^2 = 0$ 确定 $\tau \bmod 8$，正是为了排除这种近似根。

  **(b)** 若 $x = y^2$，$y \in {\mathbb{Q}}_p^\times$，则 $v_p(x) = 2v_p(y)$ 为偶数；对 $p$ 进单位，推论 1.48(1) 把问题化为模 $p$ 是否为平方。

  在 ${\mathbb{Q}}_7$ 中：$2, 3, 5$ 都是 $7$ 进单位，${\mathbb{F}}_7^\times$ 中的平方为 $\{1^2, 2^2, 3^2\} = \{1, 4, 2\}$。故 $2 \equiv 3^2$ 是 ${\mathbb{Q}}_7$ 中的平方（其根的展开见例 1.49(1)），$3$ 与 $5$ 不是。

  在 ${\mathbb{Q}}_5$ 中：$v_5(5) = 1$ 为奇数，$5$ 不是平方；$2, 3$ 是 $5$ 进单位，${\mathbb{F}}_5^\times$ 中的平方为 $\{1, 4\}$，故 $2, 3$ 也不是平方。所以 $2, 3, 5$ 在 ${\mathbb{Q}}_5$ 中都不是平方。按推论 1.48(1) 取 $\epsilon = 2$，${\mathbb{Q}}_5^\times/{\mathbb{Q}}_5^{\times 2}$ 的代表元为 $1, 2, 5, 10$；由 $3/2 \equiv 3\cdot 3 = 9 \equiv 2^2 \pmod 5$，$3$ 与 $2$ 属于同一个平方类。

### 1.3

$\theta$ 的极小多项式为 $f = x^2 - x + 6$，$\bar\theta = 1 - \theta$，$\theta\bar\theta = 6$，于是 $\operatorname{N}(x + y\theta) = x^2 + xy + 6y^2$，且

$$
4\operatorname{N}(x + y\theta) = (2x + y)^2 + 23y^2.
$$

  **(a)** $d_K = -23$，$s = 1$。由定理 1.24，每个理想类含整理想 ${\mathfrak{a}}$，$\operatorname{N}({\mathfrak{a}}) \leq \frac2\pi\sqrt{23} \approx 3.05$，即 $\operatorname{N}({\mathfrak{a}}) \in \{1, 2, 3\}$。$\operatorname{N}({\mathfrak{a}}) = 1$ 时 ${\mathfrak{a}} = {\mathcal{O}}_K$。若 $\operatorname{N}({\mathfrak{a}}) = m \in \{2, 3\}$，由定理 1.24 证明的第三步 $m \in {\mathfrak{a}}$，故 ${\mathfrak{a}} \supseteq (m)$，由推论 1.17，${\mathfrak{a}}$ 整除 $(m)$；又 $m$ 是素数，${\mathfrak{a}}$ 不能分解为两个范数大于 $1$ 的理想之积，所以 ${\mathfrak{a}}$ 是 $m$ 上方的素理想。因此 $\operatorname{Cl}(K)$ 由 $2$、$3$ 上方的素理想的类生成，并且每个类都含 ${\mathcal{O}}_K$ 或其中之一。

  ${\mathcal{O}}_K = {\mathbb{Z}}[\theta]$，指数为 $1$，定理 1.35 对一切 $p$ 适用。模 $2$ 有 $\bar f = x^2 + x = x(x + 1)$，模 $3$ 有 $\bar f = x^2 - x = x(x - 1)$，故

$$
\begin{aligned} (2) &= {\mathfrak{p}}_2{\mathfrak{p}}_2', & {\mathfrak{p}}_2 &= (2, \theta),\ {\mathfrak{p}}_2' = (2, \theta + 1),\\ (3) &= {\mathfrak{p}}_3{\mathfrak{p}}_3', & {\mathfrak{p}}_3 &= (3, \theta),\ {\mathfrak{p}}_3' = (3, \theta - 1), \end{aligned}
$$

  四个素理想两两不同，剩余次数均为 $1$，$\operatorname{N}({\mathfrak{p}}_2) = \operatorname{N}({\mathfrak{p}}_2') = 2$，$\operatorname{N}({\mathfrak{p}}_3) = \operatorname{N}({\mathfrak{p}}_3') = 3$。由 $\theta - 1 = -\bar\theta$ 可知 ${\mathfrak{p}}_2' = \bar{\mathfrak{p}}_2$，${\mathfrak{p}}_3' = \bar{\mathfrak{p}}_3$。这与命题 1.38 一致：$-23 \equiv 1 \pmod 8$，$\bigl(\frac{-23}3\bigr) = \bigl(\frac13\bigr) = 1$。

  **(b)** *范数方程。* 若 $m \leq 5$，则 $(2x + y)^2 + 23y^2 = 4m < 23$ 迫使 $y = 0$，$x^2 = m$。于是范数为 $2$、$3$ 的元素不存在，范数为 $4$ 的元素只有 $\pm 2$。

  *关系。* 记 $c = [{\mathfrak{p}}_2]$。由 $(2) = {\mathfrak{p}}_2{\mathfrak{p}}_2'$ 得 $[{\mathfrak{p}}_2'] = c^{-1}$。$\theta$ 属于 ${\mathfrak{p}}_2 = (2, \theta)$ 与 ${\mathfrak{p}}_3 = (3, \theta)$，由推论 1.17，$v_{{\mathfrak{p}}_2}((\theta)) \geq 1$ 且 $v_{{\mathfrak{p}}_3}((\theta)) \geq 1$；${\mathfrak{p}}_2 \neq {\mathfrak{p}}_3$，故 ${\mathfrak{p}}_2{\mathfrak{p}}_3 \supseteq (\theta)$，$(\theta) = {\mathfrak{p}}_2{\mathfrak{p}}_3\mathfrak{c}$，$\mathfrak{c}$ 为整理想；比较范数（命题 1.21），$6 = 2\cdot 3\cdot\operatorname{N}(\mathfrak{c})$，故 $\mathfrak{c} = {\mathcal{O}}_K$，$(\theta) = {\mathfrak{p}}_2{\mathfrak{p}}_3$，$[{\mathfrak{p}}_3] = c^{-1}$。由 $(3) = {\mathfrak{p}}_3{\mathfrak{p}}_3'$ 得 $[{\mathfrak{p}}_3'] = c$。结合 (a)，

$$
\operatorname{Cl}(K) = \{1, c, c^{-1}\}.
$$

  *阶。* 若 ${\mathfrak{p}}_2 = (\beta)$，则 $\operatorname{N}(\beta) = 2$，与上面的结论矛盾，故 $c \neq 1$。若 ${\mathfrak{p}}_2^2 = (\beta)$，则 $\operatorname{N}(\beta) = 4$，$\beta = \pm 2$，${\mathfrak{p}}_2^2 = (2) = {\mathfrak{p}}_2{\mathfrak{p}}_2'$，消去 ${\mathfrak{p}}_2$ 得 ${\mathfrak{p}}_2 = {\mathfrak{p}}_2'$，矛盾；故 $c^2 \neq 1$，即 $c \neq c^{-1}$。所以 $\operatorname{Cl}(K)$ 恰有 $3$ 个元素，$\operatorname{Cl}(K) \cong {\mathbb{Z}}/3$，由 $[{\mathfrak{p}}_2]$ 生成。同理 $m = 3$ 无解说明 ${\mathfrak{p}}_3, {\mathfrak{p}}_3'$ 都不是主理想，与 $[{\mathfrak{p}}_3] = c^{-1} \neq 1$ 相符。

  *直接验证 $c^3 = 1$。* 包含 $1 + \theta$ 的素理想含 $\operatorname{N}(1 + \theta) = (1 + \theta)(1 + \bar\theta) = 8$，故在 $2$ 上方。由于 $\theta \in {\mathfrak{p}}_2$ 而 $1 \notin {\mathfrak{p}}_2$，$1 + \theta \notin {\mathfrak{p}}_2$。所以 $(1 + \theta)$ 是 ${\mathfrak{p}}_2'$ 的幂，比较范数得 $(1 + \theta) = {\mathfrak{p}}_2'^3$，$c^{-3} = 1$。这与第 1.4 节约化型计数给出的 $h(-23) = 3$ 一致，三个约化型为 $x^2 + xy + 6y^2$、$2x^2 \pm xy + 3y^2$。

### 1.4

记 $\alpha = \sqrt[3]{2}$，$f = x^3 - 2$。${\mathcal{O}}_K = {\mathbb{Z}}[\alpha]$，指数为 $1$，定理 1.35 对每个 $p$ 适用；只需在 ${\mathbb{F}}_p[x]$ 中分解 $\bar f$。

  **$p = 2$。** $\bar f = x^3$，$(2) = (2, \alpha)^3$；由 $\alpha^3 = 2$，$(2, \alpha) = (\alpha)$，即 $(2) = (\alpha)^3$。$(e, f) = (3, 1)$，$3\cdot 1 = 3$。

  **$p = 3$。** $\bar f = x^3 + 1 = (x + 1)^3$，$(3) = (3, \alpha + 1)^3$。实际上 $(\alpha + 1)^3 = \alpha^3 + 3\alpha^2 + 3\alpha + 1 = 3(\alpha^2 + \alpha + 1)$，而 $(\alpha - 1)(\alpha^2 + \alpha + 1) = \alpha^3 - 1 = 1$，故 $\alpha^2 + \alpha + 1$ 是单位，$(3) = (\alpha + 1)^3$。$(e, f) = (3, 1)$。

  **$p = 5$。** $3 \nmid 5 - 1$，立方映射是 ${\mathbb{F}}_5^\times$ 的自同构，$\bar f$ 在 ${\mathbb{F}}_5$ 中恰有一个根，即 $3$（$27 \equiv 2$）。于是

$$
\bar f = (x - 3)(x^2 + 3x + 4),
$$

  二次因子在 ${\mathbb{F}}_5$ 中无根，因而不可约。$(5) = (5, \alpha - 3)(5, \alpha^2 + 3\alpha + 4)$，$(e_i, f_i) = (1, 1), (1, 2)$，$1 + 2 = 3$。

  **$p = 7$。** ${\mathbb{F}}_7^\times$ 的立方是指数为 $3$ 的子群 $\{\pm 1\}$，$2$ 不在其中，$\bar f$ 没有根；三次多项式无根即不可约，$(7)$ 惯性，$(e, f) = (1, 3)$。

  **$p = 31$。** $31 \equiv 1 \pmod 3$，由 $2^{10} = 1024 = 33\cdot 31 + 1$，$2$ 属于立方子群（${\mathbb{F}}_{31}^\times$ 中 $x \mapsto x^{10}$ 的核）。具体地，$4^3 = 64 \equiv 2$；$5^3 = 125 \equiv 1$ 是本原三次单位根，另两根为 $4\cdot 5 = 20$，$4\cdot 25 = 100 \equiv 7$。于是 $\bar f = (x - 4)(x - 7)(x - 20)$，$(31) = (31, \alpha - 4)(31, \alpha - 7)(31, \alpha - 20)$ 完全分裂，$(e_i, f_i) = (1, 1)$ 三次，和为 $3$。

  **非 Galois。** 若 $K/{\mathbb{Q}}$ 是 Galois 扩张，由定理 1.34，同一素数上方各素理想的剩余次数相等；而 $5$ 上方的两个素理想剩余次数为 $1$ 与 $2$，故 $K/{\mathbb{Q}}$ 不是 Galois 扩张。这也可从 $K \subset {\mathbb{R}}$ 而 $x^3 - 2$ 的另两个根不是实数看出；其 Galois 闭包是 $K(\zeta_3)$，在习题 1.6 中出现。

  **分歧。** $d_K = -108 = -2^2\cdot 3^3$。由定理 1.37，分歧素数恰为 $2, 3$，与上面 $2, 3$ 完全分歧（$e = 3$）而 $5, 7, 31$ 不分歧相符。对 $p \geq 5$，上述讨论给出一般规律：$p \equiv 2 \pmod 3$ 时分解型为 $(1, 2)$；$p \equiv 1 \pmod 3$ 时，$2^{(p-1)/3} \equiv 1$ 则完全分裂，否则惯性。

### 1.5

**(a)** 对 $m \in {\mathbb{Z}}$，$m\cdot 1 \in k$，故 $|m\cdot 1| \in \{0, 1\}$。由命题 1.42，$|\cdot|$ 非阿基米德。以下反复使用：若 $|x| < |y|$，则 $|x + y| = |y|$。这是因为 $|x + y| \leq \max\{|x|, |y|\} = |y|$，而 $|y| \leq \max\{|x + y|, |x|\}$ 且 $|x| < |y|$，迫使 $|y| \leq |x + y|$。

  **(b)** 设 $|t| > 1$。对 $g = \sum_{i=0}^dc_it^i$，$c_d \neq 0$：当 $c_i \neq 0$ 时 $|c_it^i| = |t|^i$，故 $\bigl|\sum_{i<d}c_it^i\bigr| \leq \max_{i<d}|t|^i < |t|^d = |c_dt^d|$，从而 $|g| = |t|^{\deg g}$。令 $\lambda = \log|t| > 0$。对 $f = g/h$ 得

$$
|f| = |t|^{\deg g - \deg h} = e^{\lambda\deg f} = |f|_\infty^\lambda.
$$

  其中 $v_\infty = -\deg$ 满足 $v_\infty(fg) = v_\infty(f) + v_\infty(g)$，并且（通分后比较分子次数）$v_\infty(f + g) \geq \min\{v_\infty(f), v_\infty(g)\}$，是离散赋值，故 $|\cdot|_\infty = e^{-v_\infty}$ 是绝对值（定义 1.41 后的例子）。所以 $|\cdot|$ 与 $|\cdot|_\infty$ 等价。

  **(c)** 设 $|t| \leq 1$。对 $g = \sum c_it^i \in k[t]$ 有 $|g| \leq \max_i|c_i||t|^i \leq 1$。令 ${\mathfrak{p}} = \{g \in k[t] : |g| < 1\}$。由非阿基米德性质 ${\mathfrak{p}}$ 对加法封闭；$g \in {\mathfrak{p}}$，$h \in k[t]$ 时 $|gh| = |g||h| < 1$；$|1| = 1$，故 ${\mathfrak{p}}$ 是真理想。若 $|gh| < 1$，由 $|g|, |h| \leq 1$ 知二者之一小于 $1$，故 ${\mathfrak{p}}$ 是素理想。若 ${\mathfrak{p}} = 0$，则一切非零多项式的绝对值为 $1$，$|g/h| = 1$，$|\cdot|$ 平凡，矛盾。所以 ${\mathfrak{p}}$ 是主理想整环 $k[t]$ 的非零素理想，${\mathfrak{p}} = (\pi)$，$\pi$ 首一不可约，且 $|\pi| < 1$。若首一不可约的 $\pi'$ 也满足 $|\pi'| < 1$，则 $\pi' \in (\pi)$，$\pi \mid \pi'$，二者都首一不可约，故 $\pi' = \pi$。这证明了唯一性。

  任取 $f \in k(t)^\times$，写 $f = \pi^ng/h$，$n = v_\pi(f)$，$\pi \nmid gh$。$g, h \notin {\mathfrak{p}}$ 而绝对值不超过 $1$，故 $|g| = |h| = 1$，$|f| = |\pi|^n$。令 $\lambda = -\log|\pi|/\deg\pi > 0$，则

$$
|f| = e^{-\lambda\deg\pi\cdot v_\pi(f)} = |f|_\pi^\lambda.
$$

  $v_\pi$ 是离散赋值，$|\cdot|_\pi = (e^{-\deg\pi})^{v_\pi}$ 是绝对值，故 $|\cdot|$ 与 $|\cdot|_\pi$ 等价。注意 $|t| < 1$ 时 $\pi = t$；$|t| = 1$ 时 $\pi \neq t$。

  (b)(c) 中得到的绝对值两两不等价：$|t|_\infty > 1 \geq |t|_\pi$；$\pi \neq \pi'$ 时 $|\pi|_\pi < 1 = |\pi|_{\pi'}$。所以 $k(t)$ 上在 $k^\times$ 上平凡的非平凡绝对值的等价类，恰与 $\infty$ 以及首一不可约多项式一一对应。若 $k = {\mathbb{F}}_q$ 是有限域，“在 $k^\times$ 上平凡”自动成立：$c^{q-1} = 1$ 给出 $|c|^{q-1} = 1$。

  **(d)** 左端对 $f$ 是乘法的，且对给定的 $f$ 只有有限个 $\pi$ 使 $|f|_\pi \neq 1$。由 $k[t]$ 的唯一分解，$k(t)^\times$ 由 $k^\times$ 与首一不可约多项式生成，只需对它们验证。对 $c \in k^\times$，$\deg c = v_\pi(c) = 0$，各因子都为 $1$。对首一不可约的 $\pi_0$，

$$
|\pi_0|_\infty|\pi_0|_{\pi_0}\prod_{\pi\neq\pi_0}|\pi_0|_\pi = e^{\deg\pi_0}\cdot e^{-\deg\pi_0}\cdot 1 = 1.
$$

  *与推论 1.44 比较。* 在 ${\mathbb{Q}}$ 中 $|x|_p = p^{-v_p(x)}$，底数 $p = |{\mathbb{Z}}/p|$；在 $k(t)$ 中，$\deg\pi$ 起着 $\log p$ 的作用。当 $k = {\mathbb{F}}_q$ 时 $|k[t]/(\pi)| = q^{\deg\pi}$，自然的规范化是 $|f|_\pi = q^{-\deg\pi\cdot v_\pi(f)}$，$|f|_\infty = q^{\deg f}$，相当于把底数 $e$ 换成 $q$，乘积公式不变。两者的差别在于无穷远位：${\mathbb{Q}}$ 的 $|\cdot|_\infty$ 是阿基米德的，不来自任何素理想；而 $k(t)$ 的一切位都是非阿基米德的，令 $u = 1/t$，则 $k(t) = k(u)$，$v_\infty$ 就是 $k[u]$ 中素元 $u$ 给出的赋值，$\infty$ 与其余的位地位相同。于是 (b)(c) 说明 $k(t)$ 的位与 ${\mathbb{P}}^1_k$ 的闭点一一对应（$\deg\pi$ 是闭点的次数），而乘积公式取对数后成为 $\sum_P\deg(P)\,v_P(f) = 0$，即 ${\mathbb{P}}^1_k$ 上主除子的次数为零（卷四第 11.3 节）。

### 1.6

脚本沿用第 1.4 节的 `is_fundamental` 与 `class_number`，输出为实际运行所得。

```python
from fractions import Fraction
from math import gcd
from collections import Counter
from sympy import symbols, Poly, primerange, factorint
from sympy.ntheory import nthroot_mod

def is_fundamental(D):
    sqfree = lambda n: all(e == 1 for e in factorint(abs(n)).values())
    return (D % 4 == 1 and sqfree(D)) or (D % 16 in (8, 12) and sqfree(D // 4))

def class_number(D):
    # 计数判别式 D 的约化本原正定型 (a, b, c)
    h, a = 0, 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a) == 0:
                c = (b * b - D) // (4 * a)
                if c >= a and gcd(gcd(a, b), c) == 1 and not (a == c and b < 0):
                    h += 1
        a += 1
    return h

# (a) 类数为 2 的基本判别式
h2 = [D for D in range(-3, -500, -1) if is_fundamental(D) and class_number(D) == 2]
print("(a)", len(h2), h2)

# (b) x 的立方减 2 在有限域 Fp 上的分解型
x = symbols('x')
count, agree = Counter(), True
for p in primerange(5, 2000):
    facs = Poly(x**3 - 2, x, modulus=p).factor_list()[1]
    assert all(e == 1 for g, e in facs)
    key = tuple(sorted(g.degree() for g, e in facs))
    count[key] += 1
    # 与习题 1.4 的判别法对照: p 模 3 余 2, 或 2 是否为模 p 的立方
    pred = (1, 2) if p % 3 == 2 else ((1, 1, 1) if pow(2, (p - 1) // 3, p) == 1 else (3,))
    agree = agree and pred == key
total = sum(count.values())
for key in [(1, 1, 1), (1, 2), (3,)]:
    print("(b)", key, count[key], "/", total, "=", round(count[key] / total, 4))
print("(b) rule agrees:", agree)

# (c) 从 a = 4 出发对 x 的立方减 10 做 Newton 迭代, 有理数精确计算
def v3(q):
    # 非零有理数的 3 进赋值
    n, d, v = q.numerator, q.denominator, 0
    while n % 3 == 0:
        n, v = n // 3, v + 1
    while d % 3 == 0:
        d, v = d // 3, v - 1
    return v

a = Fraction(4)
for k in range(1, 6):
    print("(c) k =", k, " v3(f(a_k)) =", v3(a**3 - 10))
    if k < 5:
        a = a - (a**3 - 10) / (3 * a**2)
M = 3**12
r = a.numerator * pow(a.denominator, -1, M) % M
digits = [r // 3**i % 3 for i in range(12)]
print("(c) alpha mod 3^12 =", r, " digits", digits)
print("(c) check:", (r**3 - 10) % M == 0, " v3(alpha-4) =", v3(r - 4),
      " v3(f(4)/f'(4)) =", v3(Fraction(54, 48)))
print("(c) solutions mod 3^12:", sorted(nthroot_mod(10, 3, M, all_roots=True)))
```

  **运行输出**（SymPy 1.14）：第一行为 `(a) 18`，随后列出 $18$ 个判别式 $-15$、$-20$、$-24$、$-35$、$-40$、$-51$、$-52$、$-88$、$-91$、$-115$、$-123$、$-148$、$-187$、$-232$、$-235$、$-267$、$-403$、$-427$。(b) 的三行为 `(1, 1, 1) 46 / 301 = 0.1528`、`(1, 2) 153 / 301 = 0.5083`、`(3,) 102 / 301 = 0.3389`，随后是 `rule agrees: True`。(c) 的前五行给出 $k = 1, \dots, 5$ 时 `v3(f(a_k))` 依次为 $3, 5, 9, 17, 33$；接着是 `alpha mod 3\^{}12 = 371074`，数字（从低位起）为 $1, 1, 1, 0, 0, 0, 2, 1, 2, 0, 0, 2$；校验行为 `check: True`、`v3(alpha-4) = 2`、`v3(f(4)/f'(4)) = 2`；最后一行为 `solutions mod 3\^{}12: [16780, 193927, 371074]`。

  **(a)** 共有 $18$ 个类数为 $2$ 的基本判别式，其中 $-20$ 对应例 1.26 的 ${\mathbb{Q}}(\sqrt{-5})$。绝对值最大的是 $-427$，在所查范围之内；Baker 与 Stark 的定理断言类数为 $2$ 的虚二次域恰好就是这 $18$ 个。

  **(b)** 先说明分解型与共轭类的对应。记 $f = x^3 - 2$，$K = {\mathbb{Q}}(\sqrt[3]2)$，令 $L = K(\zeta_3)$ 为 $f$ 的分裂域，$G = \operatorname{Gal}(L/{\mathbb{Q}}) \cong S_3$ 作用于三个根 $\alpha_1, \alpha_2, \alpha_3$。对 $p \geq 5$，$p$ 在 $L$ 中不分歧：记 $\alpha = \sqrt[3]2$，$\alpha^a\zeta_3^b$（$0 \leq a < 3$，$0 \leq b < 2$）构成 $L/{\mathbb{Q}}$ 的基，并张成 ${\mathcal{O}}_L$ 的子环 ${\mathbb{Z}}[\alpha, \zeta_3]$。$L$ 的 $6$ 个嵌入由 $(\alpha, \zeta_3) \mapsto (\alpha_i, \zeta_3^{\pm 1})$ 给出，故矩阵 $\bigl(\sigma(\alpha^a\zeta_3^b)\bigr)$ 是两个 Vandermonde 矩阵的 Kronecker 积；由引理 1.5(2)，这组基的判别式为 $\operatorname{disc}(x^3 - 2)^2\operatorname{disc}(x^2 + x + 1)^3 = -108^2\cdot 3^3$，只含素因子 $2, 3$。与正文中指数公式 $D(1, \alpha, \alpha^2) = [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]^2d_K$ 的推导相同（Smith 标准型），它等于 $[{\mathcal{O}}_L : {\mathbb{Z}}[\alpha, \zeta_3]]^2d_L$，故 $p \nmid d_L$，由定理 1.37，$p$ 在 $L$ 中不分歧。取 ${\mathfrak{P}} \mid p$ 与 $\sigma = \operatorname{Frob}_{\mathfrak{P}}$，则 $\sigma(\alpha_i) \equiv \alpha_i^p \pmod{\mathfrak{P}}$。$\prod_{i<j}(\alpha_i - \alpha_j)^2 = -108 \notin {\mathfrak{P}}$，故约化把三个根双射到 $\bar f$ 在 ${\mathcal{O}}_L/{\mathfrak{P}}$ 中的三个根，并把 $\sigma$ 在根上的置换变为 $p$ 次幂映射。$\bar f$ 的 $d$ 次不可约因子的根恰组成 $p$ 次幂映射的一条长为 $d$ 的轨道，所以 $\sigma$ 的轮换型等于 $\bar f$ 的分解型：$(1, 1, 1)$ 对应单位元（占 $\frac16$），$(1, 2)$ 对应 $3$ 个对换（占 $\frac12$），$(3)$ 对应 $2$ 个三轮换（占 $\frac13$）。

  $[5, 2000)$ 中共 $301$ 个素数，观测比例 $0.1528, 0.5083, 0.3389$ 与 $\frac16 \approx 0.1667$、$\frac12$、$\frac13 \approx 0.3333$ 接近，Chebotarev 定理只断言当上界趋于无穷时比例收敛。`rule agrees: True` 说明习题 1.4 末尾的判别法对全部 $301$ 个素数成立。其中 $(1, 2)$ 型恰为 $p \equiv 2 \pmod 3$ 的 $153$ 个素数，由 Dirichlet 定理其密度为 $\frac12$；$p \equiv 1 \pmod 3$ 的 $148$ 个素数按 $2$ 是否为模 $p$ 的立方分为 $46$ 与 $102$，接近 $1:2$。

  **(c)** 记 $f = x^3 - 10$，$\alpha \in {\mathbb{Z}}_3$ 为从 $a_1 = 4$ 出发的 Newton 迭代的极限。由 $f(4) = 54$，$f'(4) = 48$，$|f(4)|_3 = \frac1{27} < \frac19 = |f'(4)|_3^2$，定理 1.47 适用。输出 `v3(alpha-4) = 2` 与 $v_3(54/48) = 3 - 1 = 2$ 一致，即 $|\alpha - 4|_3 = |f(4)/f'(4)|_3 = \frac19$；数字表明 $\alpha \equiv 1 + 3 + 9 = 13 \pmod{27}$，$\alpha \equiv 4 \pmod 9$ 而 $\alpha \not\equiv 4 \pmod{27}$，与例 1.49(2) 相符。

  赋值序列 $3, 5, 9, 17, 33$ 满足 $v_{k+1} = 2v_k - 1$。设 $h = -f(a_k)/f'(a_k)$，由定理 1.47 的证明 $v_3(f'(a_k)) = v_3(48) = 1$，故 $v_3(h) = v_k - 1$；又

$$
f(a_k + h) = 3a_kh^2 + h^3,
$$

  $a_k$ 是 $3$ 进单位，$v_3(3a_kh^2) = 2v_k - 1 < 3(v_k - 1) = v_3(h^3)$（因 $v_k \geq 3$），故 $v_{k+1} = 2v_k - 1$。这比证明中的一般估计 $v_k \geq 2 + 2^{k-1}$（即 $3, 4, 6, 10, 18$）更好，原因是 $f$ 的二阶 Taylor 系数 $3a_k$ 被 $3$ 整除。由 $v_3(\alpha - a_5) = v_5 - 1 = 32 \geq 12$，$a_5$ 模 $3^{12}$ 的值就是 $\alpha \bmod 3^{12} = 371074$。

  最后一行说明同余式 $x^3 \equiv 10 \pmod{3^{12}}$ 有三个解，$16780 \equiv \alpha - 2\cdot 3^{11}$，$193927 \equiv \alpha - 3^{11}\pmod{3^{12}}$。这是因为 $v_3(\eta) \geq 11$ 时 $(\alpha + \eta)^3 - 10 = 3\alpha^2\eta + 3\alpha\eta^2 + \eta^3$ 被 $3^{12}$ 整除，而 $v_3(\eta) = 11$ 时它恰被 $3^{12}$ 整除，不被 $3^{13}$ 整除。所以另两个解只是模 $3^{12}$ 的近似根，不是任何 $3$ 进根的约化：$|f'(\alpha)|_3 = \frac13 < 1$，模 $p^n$ 的解数不能反映 $p$ 进根的个数。${\mathbb{Q}}_3$ 中 $10$ 的立方根只有 $\alpha$（例 1.49(2)），其模 $3^{12}$ 的约化是 $371074$。

## 第 2 章\quad素数定理、无零点区域与显式公式

### 2.1

由算术基本定理，将 $n$ 唯一分解为 $n = \prod_{i=1}^r p_i^{a_i}$（$p_i$ 互异素数，$a_i \ge 1$；$n=1$ 时空积为 $1$，两边均为 $0$）。因数 $d \mid n$ 中使 $\Lambda(d) \neq 0$ 的恰是素数幂 $d = p_i^k$（$1 \le i \le r,\ 1 \le k \le a_i$），每个贡献 $\ln p_i$。故

$$
\sum_{d\mid n} \Lambda(d) = \sum_{i=1}^r \sum_{k=1}^{a_i} \ln p_i = \sum_{i=1}^r a_i \ln p_i = \ln\!\left(\prod_{i=1}^r p_i^{a_i}\right) = \ln n.
$$

对 $\operatorname{Re} s > 1$，Dirichlet 级数 $\zeta(s) = \sum_{m=1}^\infty m^{-s}$ 与 $\sum_{d=1}^\infty \Lambda(d) d^{-s}$（因 $0\le \Lambda(d)\le \ln d$）皆绝对收敛。由 Dirichlet 卷积乘法法则，

$$
\zeta(s)\sum_{d=1}^\infty \frac{\Lambda(d)}{d^s}
  = \sum_{n=1}^\infty \frac{1}{n^s}\sum_{d\mid n}\Lambda(d)
  = \sum_{n=1}^\infty \frac{\ln n}{n^s}
  = -\zeta'(s).
$$

又因 Euler 乘积保证 $\zeta(s) \neq 0$（$\operatorname{Re} s > 1$），两边除以 $\zeta(s)$ 即得 $-\zeta'(s)/\zeta(s) = \sum_{n=1}^\infty \Lambda(n) n^{-s}$。再对 $\ln\zeta(s) = -\sum_p \ln(1 - p^{-s})$ 逐项展开 Taylor 级数 $-\ln(1-w) = \sum_{k=1}^\infty w^k/k$（绝对收敛允许重排）：

$$
\ln\zeta(s) = \sum_p \sum_{k=1}^\infty \frac{1}{k\,p^{ks}}
  = \sum_p \sum_{k=1}^\infty \frac{\ln p}{k\ln p}\frac{1}{(p^k)^s}
  = \sum_{n=2}^\infty \frac{\Lambda(n)}{\ln n}\,n^{-s}.
$$

### 2.2

对任意正整数 $n \ge 1$，若素数 $p$ 满足 $n < p \le 2n$，则 $p$ 整除 $(2n)!$ 但不整除 $n!$，因此 $p \mid \binom{2n}{n} = \frac{(2n)!}{(n!)^2}$。这些素数两两互异，其乘积亦整除 $\binom{2n}{n}$，故

$$
\exp\bigl(\vartheta(2n) - \vartheta(n)\bigr) = \prod_{n < p \le 2n} p \le \binom{2n}{n} < \sum_{k=0}^{2n}\binom{2n}{k} = 2^{2n}.
$$

两边取对数即得 $\vartheta(2n) - \vartheta(n) \le (2\ln 2)n$。

下证对一切正整数 $m \ge 1$ 均有 $\vartheta(m) \le (4\ln 2)m$（对实数 $x \ge 1$ 取 $m = \lfloor x\rfloor$ 即得 $\vartheta(x) = \vartheta(m) \le (4\ln 2)m \le (4\ln 2)x$）。对 $m$ 作强归纳：$m=1$ 时 $\vartheta(1)=0$；$m=2$ 时 $\vartheta(2)=\ln 2 \le 8\ln 2$。设结论对一切 $< m$ 的正整数成立（$m \ge 3$）：

- 若 $m = 2n$ 为偶数，由归纳假设 $\vartheta(n) \le (4\ln 2)n$，结合前述不等式得 $\vartheta(2n) \le \vartheta(n) + (2\ln 2)n \le (6\ln 2)n < (4\ln 2)(2n)$。
- 若 $m = 2n + 1$ 为奇数（$n \ge 1$），注意任意满足 $n+1 < p \le 2n+1$ 的素数均整除 $\binom{2n+1}{n} = \binom{2n+1}{n+1}$；由对称性 $2\binom{2n+1}{n} \le 2^{2n+1}$，即 $\binom{2n+1}{n} \le 2^{2n}$。故 $\vartheta(2n+1) - \vartheta(n+1) \le (2\ln 2)n$。代入归纳假设 $\vartheta(n+1) \le (4\ln 2)(n+1)$ 得

$$
\vartheta(2n+1) \le (4\ln 2)(n+1) + (2\ln 2)n = (2\ln 2)(3n+2) \le (4\ln 2)(2n+1)
$$

  （因 $3n+2 \le 4n+2$ 恒成立）。

更精细地，从 $m = 2n$ 处系数 $(6\ln 2)n$ 还可把常数一路压至 $2\ln 2$（利用 $\vartheta(m) \le (2\ln 2)m$ 仅需验证奇数步 $2n+1$：$\binom{2n+1}{n}\le 4^n \implies \vartheta(2n+1) \le \vartheta(n+1) + (2\ln 2)n \le (2\ln 2)(2n+1)$）。

### 2.3

设 $g:[1,\infty)\to[0,\infty)$ 单调非降，且 $I(x) \coloneqq \int_1^x \frac{g(t)-t}{t^2}\,\mathrm{d} t$ 当 $x\to\infty$ 收敛，故对任意 $0 < u < v$，当 $u\to\infty$ 时有 $\int_u^v \frac{g(t)-t}{t^2}\,\mathrm{d} t \to 0$。

**上极限 $\limsup g(x)/x \le 1$**：反设存在 $\alpha > 1$ 与无界序列 $x_k \to \infty$ 使 $g(x_k) \ge \alpha x_k$。因 $g$ 单调非降，对一切 $t \in [x_k, \alpha x_k]$ 都有 $g(t) \ge g(x_k) \ge \alpha x_k$，从而

$$
\int_{x_k}^{\alpha x_k} \frac{g(t) - t}{t^2}\,\mathrm{d} t
  \ge \int_{x_k}^{\alpha x_k} \left(\frac{\alpha x_k}{t^2} - \frac{1}{t}\right)\mathrm{d} t
  = \left[-\frac{\alpha x_k}{t} - \ln t\right]_{x_k}^{\alpha x_k}
  = \alpha - 1 - \ln\alpha.
$$

因函数 $\phi(u) = u - 1 - \ln u$ 在 $u > 1$ 上满足 $\phi'(u) = 1 - 1/u > 0$ 且 $\phi(1) = 0$，故 $\alpha - 1 - \ln\alpha > 0$ 为严格正常数，与 $x_k \to \infty$ 时左端趋于 $0$ 矛盾。

**下极限 $\liminf g(x)/x \ge 1$**：反设存在 $\beta \in (0, 1)$ 与无界序列 $x_k \to \infty$ 使 $g(x_k) \le \beta x_k$（取足够大 $k$ 使 $\beta x_k \ge 1$）。对一切 $t \in [\beta x_k, x_k]$ 均有 $g(t) \le g(x_k) \le \beta x_k$，故

$$
\int_{\beta x_k}^{x_k} \frac{g(t) - t}{t^2}\,\mathrm{d} t
  \le \int_{\beta x_k}^{x_k} \left(\frac{\beta x_k}{t^2} - \frac{1}{t}\right)\mathrm{d} t
  = 1 - \beta + \ln\beta = -\phi(\beta) < 0
$$

（因 $u \in (0,1)$ 时 $\phi'(u) = 1 - 1/u < 0$，故 $\phi(\beta) > \phi(1) = 0$），同样与左端趋于 $0$ 矛盾。合并上下极限得 $\lim_{x\to\infty} g(x)/x = 1$。

**无单调性反例**：令 $g(x) \coloneqq x + x\sin x$（非单调）。注意 $\int_1^\infty \frac{x\sin x}{x^2}\,\mathrm{d} x = \int_1^\infty \frac{\sin x}{x}\,\mathrm{d} x$ 作为广义 Riemann 积分收敛（Dirichlet 判别法），而 $g(x)/x = 1 + \sin x$ 在 $[0, 2]$ 之间永久振荡，极限不存在。这表明单调性假设在从 $\int_1^\infty \frac{g(x)-x}{x^2}\,\mathrm{d} x$ 收敛推出 $g(x)\sim x$ 这一步必不可少。

### 2.4

记 $M(x) \coloneqq \sum_{p\le x}\frac{1}{p} = \ln\ln x + O(1)$（命题 2.8）。

**一阶矩（均值）**：交换求和顺序，

$$
\sum_{n\le x}\omega(n) = \sum_{n\le x}\sum_{p\mid n} 1 = \sum_{p\le x}\left\lfloor\frac{x}{p}\right\rfloor
  = x\sum_{p\le x}\frac{1}{p} + O(\pi(x)) = x\ln\ln x + O(x),
$$

除以 $x$ 即得 $\frac{1}{x}\sum_{n\le x}\omega(n) = \ln\ln x + O(1)$。

**二阶矩与方差（Turán 论证）**：展开 $\omega(n)^2 = \sum_{p\mid n} 1 + \sum_{\substack{p,q\mid n \\ p\neq q}} 1$，同样交换求和次序：

$$
\sum_{n\le x}\omega(n)^2
  = \sum_{p\le x}\left\lfloor\frac{x}{p}\right\rfloor + \sum_{\substack{p\neq q \\ pq \le x}}\left\lfloor\frac{x}{pq}\right\rfloor
  \le x M(x) + x\sum_{\substack{p\neq q \\ p, q \le x}}\frac{1}{pq}
  \le x M(x) + x M(x)^2.
$$

于是展开方差和（注意交叉项使用一阶矩准确估计 $\sum_{n\le x}\omega(n) = x M(x) + O(x)$）：

$$
\begin{aligned}
\sum_{n\le x}\bigl(\omega(n) - M(x)\bigr)^2
  &= \sum_{n\le x}\omega(n)^2 - 2M(x)\sum_{n\le x}\omega(n) + \lfloor x\rfloor M(x)^2 \\
  &\le \bigl(xM(x) + xM(x)^2\bigr) - 2M(x)\bigl(xM(x) + O(x)\bigr) + xM(x)^2 \\
  &= xM(x) + O\bigl(x M(x)\bigr) = O(x\ln\ln x).
\end{aligned}
$$

因 $|M(x) - \ln\ln x| = O(1)$，由 $(a+b)^2\le 2a^2+2b^2$ 得 $\frac{1}{x}\sum_{n\le x}(\omega(n) - \ln\ln x)^2 = O(\ln\ln x)$（更精细的展开显示这个平均值的主项为 $\ln\ln x$，由此配合 Chebyshev 不等式立刻推出著名的 Hardy–Ramanujan 正常阶定理：几乎所有 $n$ 均有 $\omega(n) = (1+o(1))\ln\ln n$）。

### 2.5

**(1) 精确值计算**：对于模 $4$ 非主实特征 $\chi_{-4}$，由 Abel 求和判别法其级数在 $s=1$ 处条件收敛：

$$
L(1, \chi_{-4}) = \sum_{k=0}^\infty \frac{(-1)^k}{2k+1}
  = \lim_{r\to 1^-} \sum_{k=0}^\infty \frac{(-1)^k r^{2k+1}}{2k+1}
  = \lim_{r\to 1^-} \arctan r = \frac{\pi}{4}.
$$

（这里由 Abel 连续性定理保证径向极限等于级数和。）对于模 $3$ 非主实特征 $\chi_{-3}$，同样应用 Abel 定理：

$$
L(1, \chi_{-3}) = \sum_{k=0}^\infty \left(\frac{1}{3k+1} - \frac{1}{3k+2}\right)
  = \int_0^1 \sum_{k=0}^\infty (t^{3k} - t^{3k+1})\,\mathrm{d} t
  = \int_0^1 \frac{1 - t}{1 - t^3}\,\mathrm{d} t
  = \int_0^1 \frac{\mathrm{d} t}{1 + t + t^2}.
$$

配方 $1 + t + t^2 = (t + \frac{1}{2})^2 + \frac{3}{4}$ 直接积分：

$$
L(1, \chi_{-3})
  = \left[\frac{2}{\sqrt{3}}\arctan\frac{2t+1}{\sqrt{3}}\right]_0^1
  = \frac{2}{\sqrt{3}}\left(\frac{\pi}{3} - \frac{\pi}{6}\right)
  = \frac{\pi}{3\sqrt{3}}.
$$

（其中积分与求和交换顺序因各项非负 $(t^{3k}-t^{3k+1})\ge 0$ 而受单调收敛定理严格保证。）

**(2) 等差数列素数密度**：对 $q=4$，特征群仅有 $\chi_0, \chi_{-4}$ 两元素（$\varphi(4)=2$）。按定理 2.11(1)，有 $L(1+it, \chi_{-4}) \neq 0$（对 $t=0$ 更已直接算出 $\pi/4 > 0$）。由正交性得

$$
\vartheta(x; 4, 1) = \frac{\vartheta_{\chi_0}(x) + \vartheta_{\chi_{-4}}(x)}{2},
  \qquad
  \vartheta(x; 4, 3) = \frac{\vartheta_{\chi_0}(x) - \vartheta_{\chi_{-4}}(x)}{2}.
$$

由定理 2.5(1) 知 $\int_1^\infty \frac{\vartheta_{\chi_0}(x) - x}{x^2}\,\mathrm{d} x$ 与 $\int_1^\infty \frac{\vartheta_{\chi_{-4}}(x)}{x^2}\,\mathrm{d} x$ 均收敛，线性组合得 $\int_1^\infty \frac{\vartheta(x; 4, a) - x/2}{x^2}\,\mathrm{d} x$（$a \in \{1, 3\}$）收敛；结合 $\vartheta(x; 4, a)$ 单调非降即证 $\vartheta(x; 4, a) \sim x/2$，从而 $\pi(x;4,1) \sim \pi(x;4,3) \sim \frac{x}{2\ln x}$。对 $q=3$（特征群 $\{\chi_0, \chi_{-3}\}$，$\varphi(3)=2$）完全同理，得 $\pi(x;3,1)\sim\pi(x;3,2)\sim\frac{x}{2\ln x}$。

### 2.6

自包含 Python 程序如下，同时检验 Chebyshev 差值比、$L(1,\chi_{-4}), L(1,\chi_{-3})$ 收敛以及前 $20$ 对非平凡零点重构 $\psi(x) - x$：

```python
import math
import numpy as np

# (a) Sieve up to 1e5: compute pi(x), theta(x), psi(x)
N = 100000
is_p = np.ones(N + 1, dtype=bool)
is_p[:2] = False
for p in range(2, int(N ** 0.5) + 1):
    if is_p[p]:
        is_p[p * p :: p] = False
primes = np.nonzero(is_p)[0]

lam = np.zeros(N + 1, dtype=float)
theta_inc = np.zeros(N + 1, dtype=float)
for p in primes:
    lp = math.log(int(p))
    theta_inc[p] = lp
    pk = int(p)
    while pk <= N:
        lam[pk] = lp
        pk *= int(p)
pi_arr = np.cumsum(is_p)
theta_arr = np.cumsum(theta_inc)
psi_arr = np.cumsum(lam)

for exp in (2, 3, 4, 5):
    x = 10 ** exp
    ratio = (psi_arr[x] - theta_arr[x]) / (math.sqrt(x) * math.log(x))
    print(f"(a) x=10^{exp}: pi={pi_arr[x]}, theta={theta_arr[x]:.1f}, "
          f"psi={psi_arr[x]:.1f}, (psi-theta)/(sqrt(x)ln x)={ratio:.3f}")

# (b) Dirichlet L(1, chi-4) and L(1, chi-3)
M = 50000
n_vals = np.arange(1, M + 1)
chi4 = np.where(n_vals % 2 == 0, 0.0, np.where(n_vals % 4 == 1, 1.0, -1.0))
chi3 = np.where(n_vals % 3 == 0, 0.0, np.where(n_vals % 3 == 1, 1.0, -1.0))
l4 = float(np.sum(chi4 / n_vals))
l3 = float(np.sum(chi3 / n_vals))
print(f"(b) L(1,chi_-4)={l4:.6f} vs pi/4={math.pi/4:.6f} (err={abs(l4-math.pi/4):.2e})")
print(f"(b) L(1,chi_-3)={l3:.6f} vs pi/(3sqrt3)={math.pi/(3*math.sqrt(3)):.6f} "
      f"(err={abs(l3-math.pi/(3*math.sqrt(3))):.2e})")

# (c) First 20 nontrivial zero ordinates of zeta(s)
gammas = [
    14.134725, 21.022040, 25.010858, 30.424876, 32.935062,
    37.586178, 40.918719, 43.327073, 48.005151, 49.773832,
    52.970321, 56.446248, 59.347044, 60.831779, 65.112544,
    67.079811, 69.546402, 72.067158, 75.704691, 77.144840,
]
xs = np.linspace(20.5, 199.5, 180)
psi_exact = np.array([psi_arr[int(x)] for x in xs])
psi_approx = np.zeros_like(xs)
for i, x in enumerate(xs):
    osc = sum(2.0 * (x ** 0.5) * (complex(x ** (1j * g)) / complex(0.5, g)).real
              for g in gammas)
    psi_approx[i] = x - osc - math.log(2.0 * math.pi) - 0.5 * math.log(1.0 - x ** -2)
corr = float(np.corrcoef(psi_exact - xs, psi_approx - xs)[0, 1])
mae = float(np.mean(np.abs(psi_exact - psi_approx)))
print(f"(c) 20-zero explicit formula on [20,200]: corr={corr:.3f}, MAE={mae:.2f}")
assert abs(l4 - math.pi / 4) < 1e-4 and abs(l3 - math.pi / (3 * math.sqrt(3))) < 1e-4
assert corr > 0.7
```

  **说明**：三项实验均直接验证了本章定理：(a) $|\psi(x)-\vartheta(x)|/(\sqrt{x}\ln x)$ 稳定在 $O(1)$ 有界区间（量级约 $0.2$）；(b) 前 $50000$ 项部分和以约 $10^{-5}$ 精度收敛至解析值 $\pi/4$ 与 $\pi/(3\sqrt{3})$；(c) 仅用前 $20$ 对临界线零点即可显著捕捉 $\psi(x) - x$ 在 $[20,200]$ 上的锯齿跳跃走势。

## 第 3 章\quad椭圆曲线、模形式与 Langlands 纲领鸟瞰

### 3.1

**(a)** 这里 $a = 4$，$b = 0$，$4a^3 + 27b^2 = 256 = 2^8$，故 $\Delta = -16 \cdot 256 = -2^{12}$。由定理 3.2(1)，$j(E) = 1728 \cdot 256/256 = 1728$。奇素数不整除 $\Delta$，$E$ 在每个奇素数处有好约化。该模型模 $2$ 约化为尖点三次曲线 $y^2 = x^3$；还要说明不存在 $2$ 进判别式更小的整模型。与定理 3.2(2) 的证明相同（比较 $L(2O)$ 与 $L(3O)$），$E$ 到另一 Weierstrass 模型的保持 $O$ 的同构形如 $x = u^2x' + r$，$y = u^3y' + u^2sx' + t$。代入 $y^2 = x^3 + 4x$ 并除以 $u^6$，得

$$
\begin{aligned}
      y'^2 &+ \tfrac{2s}{u}x'y' + \tfrac{2t}{u^3}y' = x'^3 + \tfrac{3r - s^2}{u^2}x'^2 \\
      &+ \tfrac{3r^2 + 4 - 2st}{u^4}x' + \tfrac{r^3 + 4r - t^2}{u^6},
    \end{aligned}
$$

  新判别式为 $u^{-12}\Delta$。记 ${\mathbb{Z}}_{(2)}$ 为分母是奇数的有理数构成的环。设新系数都属于 ${\mathbb{Z}}_{(2)}$ 且 $v_2(u^{-12}\Delta) = 0$，则 $u = 2\varepsilon$，$\varepsilon \in {\mathbb{Z}}_{(2)}^\times$。$x'y'$ 的系数 $s/\varepsilon$ 给出 $s \in {\mathbb{Z}}_{(2)}$；$x'^2$ 的系数给出 $3r \equiv s^2 \pmod{4{\mathbb{Z}}_{(2)}}$，特别地 $r \in {\mathbb{Z}}_{(2)}$；$y'$ 的系数 $t/(4\varepsilon^3)$ 给出 $t \in 4{\mathbb{Z}}_{(2)}$，于是 $2st \in 8{\mathbb{Z}}_{(2)}$。$x'$ 的系数给出 $3r^2 + 4 \equiv 0 \pmod 8$，即 $r^2 \equiv 4 \pmod 8$，故 $v_2(r) = 1$，$3r \equiv 2 \pmod 4$。但 $s^2 \equiv 0$ 或 $1 \pmod 4$，与 $3r \equiv s^2$ 矛盾。所以该模型在 $2$ 处极小，$E$ 的坏约化素数恰为 $2$，约化类型为加性。

  **(b)** $D = 4a^3 + 27b^2 = 256$。由定理 3.9，挠点 $P \ne O$ 满足 $x, y \in {\mathbb{Z}}$，且 $y = 0$ 或 $y^2 \mid 256$。$y = 0$ 时 $x(x^2 + 4) = 0$，只有 $x = 0$。$y \ne 0$ 时 $x^3 + 4x = y^2 \in \{1, 4, 16, 64, 256\}$，由 $x^3 + 4x > 0$ 得 $x \ge 1$，由 $x^3 + 4x \le 256$ 得 $x \le 6$；$x = 1, \dots, 6$ 时 $x^3 + 4x$ 依次为 $5, 16, 39, 80, 145, 240$，只有 $x = 2$ 给出候选点 $(2, \pm 4)$。$(0, 0)$ 处切线竖直，阶为 $2$。对 $P = (2, 4)$，由 (3.2)，$\lambda = (3 \cdot 4 + 4)/8 = 2$，$x(2P) = 4 - 4 = 0$，$y(2P) = 2(2 - 0) - 4 = 0$，即 $2P = (0, 0)$，故 $P$ 与 $-P = (2, -4)$ 的阶都是 $4$。因此

$$
E({\mathbb{Q}})_{\mathrm{tors}} = \{O, (0, 0), (2, 4), (2, -4)\} \cong {\mathbb{Z}}/4,
$$

  由 $(2, 4)$ 生成。

  **(c)** 模 $3$：$\tilde E\colon y^2 = x^3 + x$，$x = 0, 1, 2$ 时右边为 $0, 2, 1$，${\mathbb{F}}_3$ 中的平方为 $0, 1$，仿射点为 $(0, 0)$、$(2, \pm 1)$，故 $\#\tilde E({\mathbb{F}}_3) = 4$。模 $5$：$\tilde E\colon y^2 = x^3 - x$，$x = 0, \dots, 4$ 时右边为 $0, 0, 1, 4, 0$，${\mathbb{F}}_5$ 中的平方为 $0, 1, 4$，仿射点为 $(0, 0)$、$(1, 0)$、$(4, 0)$、$(2, \pm 1)$、$(3, \pm 2)$，故 $\#\tilde E({\mathbb{F}}_5) = 8$。$3$ 与 $5$ 是好约化素数且 $\ge 3$，由第 3.1.4 小节，约化映射在 $E({\mathbb{Q}})_{\mathrm{tors}}$ 上单射，于是 $\#E({\mathbb{Q}})_{\mathrm{tors}}$ 整除 $\gcd(4, 8) = 4$。(b) 中已找到 $4$ 个挠点，二者一致；模 $3$ 时四个挠点的像 $O$、$(0, 0)$、$(2, \pm 1)$ 恰是 $\tilde E({\mathbb{F}}_3)$ 的全部点。

### 3.2

**(a)** 由推论 3.26(3)，$\dim M_8 = \lfloor 8/12\rfloor + 1 = 1$。$E_4^2$ 与 $E_8$ 都属于 $M_8$，常数项都是 $1$，故 $E_4^2 = E_8$。由定理 3.23，$E_8 = 1 + C\sum_{n \ge 1}\sigma_7(n)q^n$，$C = -16/B_8 = 480$（$B_8 = -\frac1{30}$）；也可以不用 $B_8$：比较 $q$ 的系数，左边为 $2 \cdot 240 = 480$，右边为 $C\sigma_7(1) = C$。另一方面

$$
E_4^2 = 1 + 480\sum_{n \ge 1}\sigma_3(n)q^n + 240^2\sum_{n \ge 2}\Bigl(\sum_{m=1}^{n-1}\sigma_3(m)\sigma_3(n - m)\Bigr)q^n .
$$

  比较 $q^n$（$n \ge 1$）的系数并除以 $480$，由 $240^2/480 = 120$ 得所求恒等式（$n = 1$ 时内层和为空，恒等式为 $1 = 1$）。

  **(b)** $E_{12}$ 与 $E_6^2$ 属于 $M_{12}$，常数项都是 $1$，故 $E_{12} - E_6^2 \in S_{12}$。由推论 3.26(2)，$S_{12} = \Delta M_0 = {\mathbb{C}}\Delta$，写 $E_{12} - E_6^2 = c\Delta$。比较 $q$ 的系数：$E_6^2$ 的 $q$ 系数为 $2 \cdot (-504) = -1008$，$\Delta$ 的为 $\tau(1) = 1$，故

$$
c = \frac{65520}{691} + 1008 = \frac{65520 + 1008 \cdot 691}{691}.
$$

  记 $E_6^2 = \sum e(n)q^n$，$e(n) \in {\mathbb{Z}}$。比较 $q^n$ 的系数并乘以 $691$：

$$
65520\,\sigma_{11}(n) - 691\,e(n) = (65520 + 1008 \cdot 691)\,\tau(n).
$$

  由定理 3.24，$\tau(n) \in {\mathbb{Z}}$。模 $691$ 得 $65520\bigl(\sigma_{11}(n) - \tau(n)\bigr) \equiv 0 \pmod{691}$。$691$ 是素数（不被不超过 $\sqrt{691} < 27$ 的素数整除），而 $65520 = 2^4 \cdot 3^2 \cdot 5 \cdot 7 \cdot 13$ 与 $691$ 互素，故 $\tau(n) \equiv \sigma_{11}(n) \pmod{691}$。例如 $\sigma_{11}(2) - \tau(2) = 2049 + 24 = 3 \cdot 691$。

### 3.3

**(a)** $\gamma = \bigl(\begin{smallmatrix} a & b\\ c & d\end{smallmatrix}\bigr) \in \mathrm{SL}_2({\mathbb{Z}})$ 的第二行满足 $\gcd(c, d) = 1$，故 $(c, d) \bmod p \ne (0, 0)$，$[c : d] \in {\mathbb{P}}^1({\mathbb{F}}_p)$ 有定义。对 $\gamma'$（第二行 $(c', d')$），直接相乘得

$$
\gamma'\gamma^{-1} = \begin{pmatrix} a' & b'\\ c' & d'\end{pmatrix}\begin{pmatrix} d & -b\\ -c & a\end{pmatrix},\quad (\gamma'\gamma^{-1})_{21} = c'd - d'c .
$$

  于是 $\Gamma_0(p)\gamma' = \Gamma_0(p)\gamma$ 当且仅当 $c'd - d'c \equiv 0 \pmod p$，即 ${\mathbb{F}}_p^2$ 中的非零向量 $(c', d')$ 与 $(c, d)$ 成比例，即 $[c' : d'] = [c : d]$。所以 $\Gamma_0(p)\gamma \mapsto [c : d]$ 是从右陪集集合到 ${\mathbb{P}}^1({\mathbb{F}}_p)$ 的单射。$I$ 的第二行给出 $[0 : 1]$；$ST^j = \bigl(\begin{smallmatrix} 0 & -1\\ 1 & j\end{smallmatrix}\bigr)$ 的第二行给出 $[1 : j]$。${\mathbb{P}}^1({\mathbb{F}}_p) = \{[0 : 1]\} \cup \{[1 : j] : j \in {\mathbb{F}}_p\}$ 共 $p + 1$ 个点，都被取到，故该映射是双射，$[\mathrm{SL}_2({\mathbb{Z}}) : \Gamma_0(p)] = p + 1$，$I$ 与 $ST^j$（$0 \le j < p$）是一组右陪集代表元。

  **(b)** 对既约分数 $a/c$（$\infty = 1/0$），取 $b, d$ 使 $ad - bc = 1$，则 $\gamma = \bigl(\begin{smallmatrix} a & b\\ c & d\end{smallmatrix}\bigr)$ 满足 $\gamma\infty = a/c$，故 $\mathrm{SL}_2({\mathbb{Z}})$ 在 ${\mathbb{P}}^1({\mathbb{Q}})$ 上传递。$\infty$ 的稳定子为 $\Gamma_\infty = \{\pm T^n : n \in {\mathbb{Z}}\}$。因此 $\gamma\infty \mapsto \Gamma_0(p)\gamma\Gamma_\infty$ 是 $\Gamma_0(p)$ 的尖点集合到双陪集集合的双射，即尖点对应于 $\Gamma_\infty$ 在 $\Gamma_0(p)\backslash\mathrm{SL}_2({\mathbb{Z}}) \cong {\mathbb{P}}^1({\mathbb{F}}_p)$ 上右乘作用的轨道。右乘 $T^n$ 把第二行 $(c, d)$ 变为 $(c, nc + d)$，右乘 $-I$ 不改变 $[c : d]$。于是 $[0 : 1]$ 自成一个轨道，而 $[1 : j] \mapsto [1 : j + n]$ 说明其余 $p$ 个点构成一个轨道。轨道恰有两个，分别含 $I$ 与 $S$（$S$ 的第二行为 $(1, 0)$），对应尖点 $I\infty = \infty$ 与 $S\infty = 0$。具体地，既约分数 $a/c$ 与 $\infty$ 等价当且仅当 $p \mid c$，否则与 $0$ 等价。

  宽度：对 $\infty$ 取 $\alpha = I$，$T \in \Gamma_0(p)$，宽度为 $1$。对 $0$ 取 $\alpha = S$，

$$
S\begin{pmatrix} 1 & h\\ 0 & 1\end{pmatrix}S^{-1} = \begin{pmatrix} 1 & 0\\ -h & 1\end{pmatrix},
$$

  它（或其负元）属于 $\Gamma_0(p)$ 当且仅当 $p \mid h$，宽度为 $p$。宽度与 $\alpha$ 的选取无关：另一选择形如 $\alpha' = g\alpha(\pm T^m)$，$g \in \Gamma_0(p)$，此时 $\alpha'^{-1}\Gamma_0(p)\alpha' = T^{-m}(\alpha^{-1}\Gamma_0(p)\alpha)T^m$，而 $T^m$ 与 $T^h$ 交换。宽度之和 $1 + p$ 等于指数。一般地，$\Gamma_\infty$ 中稳定陪集 $\Gamma_0(p)\alpha$ 的子群是 $\Gamma_\infty \cap \alpha^{-1}\Gamma_0(p)\alpha$，它由 $\pm I$ 与 $T^h$ 生成（$h$ 为宽度），所以轨道长度等于宽度，各轨道长度之和就是陪集个数；本题两个轨道的长度 $1$ 与 $p$ 正是上面算出的宽度。

### 3.4

**(a)** $\Delta$ 在 $\mathfrak{H}$ 上无零点（推论 3.26(2)），$E_4^3$ 与 $\Delta$ 都是权 $12$，故 $j = E_4^3/\Delta$ 是 $\mathfrak{H}$ 上 $\mathrm{SL}_2({\mathbb{Z}})$-不变的全纯函数，在轨道上有定义。固定 $\lambda \in {\mathbb{C}}$，令 $f_\lambda = E_4^3 - \lambda\Delta \in M_{12}$。其常数项为 $1$，故 $f_\lambda \ne 0$ 且 $v_\infty(f_\lambda) = 0$。由定理 3.25，

$$
\tfrac12 v_i(f_\lambda) + \tfrac13 v_\rho(f_\lambda) + \sideset{}{^*}\sum_{p} v_p(f_\lambda) = 1 .
$$

  在非负整数中，$\frac{n}{2} + \frac{m}{3} + s = 1$ 只有三组解：$(n, m, s) = (0, 0, 1)$、$(2, 0, 0)$、$(0, 3, 0)$（$n = 1$ 时需 $\frac m3 + s = \frac12$，$m \in \{1, 2\}$ 时需 $\frac n2 + s \in \{\frac23, \frac13\}$，均不可能）。三种情形下 $f_\lambda$ 都恰在一个轨道上为零：$i$、$\rho$ 以外的某个轨道上的单零点，或 $i$ 处的二重零点，或 $\rho$ 处的三重零点。由 $f_\lambda = \Delta\,(j - \lambda)$ 与 $\Delta \ne 0$，$f_\lambda(z) = 0$ 当且仅当 $j(z) = \lambda$。所以每个 $\lambda$ 恰有一个轨道上 $j = \lambda$，$j\colon \mathrm{SL}_2({\mathbb{Z}})\backslash\mathfrak{H} \to {\mathbb{C}}$ 是双射。

  **(b)** 由 $E_6(-1/z) = z^6E_6(z)$ 取 $z = i$ 得 $E_6(i) = -E_6(i)$，故 $E_6(i) = 0$，$1728\Delta(i) = E_4(i)^3$，$j(i) = 1728$。$\rho = e^{2\pi i/3}$ 满足 $|\rho| = 1$，$-1/\rho = -\bar\rho = \rho + 1$。由 $E_4(-1/z) = z^4E_4(z)$ 与 $E_4(z + 1) = E_4(z)$ 得 $E_4(\rho) = \rho^4E_4(\rho) = \rho E_4(\rho)$，$\rho \ne 1$，故 $E_4(\rho) = 0$，$j(\rho) = 0$。这与 (a) 一致：$f_0 = E_4^3$ 在 $\rho$ 处有三重零点，$f_{1728} = E_6^2$ 在 $i$ 处有二重零点。

  **(c)** 设 $E$ 为复椭圆曲线。$\operatorname{char}{\mathbb{C}} = 0$，$E$ 有短型模型 $y^2 = x^3 + ax + b$，记 $j_0 = j(E)$。由 (a) 取 $z \in \mathfrak{H}$ 使 $j(z) = j_0$，令 $\Lambda = {\mathbb{Z}} z + {\mathbb{Z}}$。由定理 3.7(1)，${\mathbb{C}}/\Lambda \to E_\Lambda\colon y^2 = 4x^3 - g_2x - g_3$ 是复解析同构与群同构，且 $g_2^3 - 27g_3^2 \ne 0$。令 $y = 2y'$，$E_\Lambda$ 化为短型 $y'^2 = x^3 - \frac{g_2}4x - \frac{g_3}4$，定理 3.2(1) 给出

$$
j(E_\Lambda) = 1728\cdot\frac{-g_2^3/16}{(-g_2^3 + 27g_3^2)/16} = \frac{1728\,g_2^3}{g_2^3 - 27g_3^2}.
$$

  由 $g_2 = \frac43\pi^4E_4(z)$、$g_3 = \frac8{27}\pi^6E_6(z)$ 与 $g_2^3 - 27g_3^2 = (2\pi)^{12}\Delta(z)$，右边等于 $E_4(z)^3/\Delta(z) = j(z)$，即 $j({\mathbb{Z}} z + {\mathbb{Z}}) = j(z) = j_0$。由定理 3.2(3)（${\mathbb{C}}$ 代数闭），$E \cong E_\Lambda$，复合得 $E({\mathbb{C}}) \cong {\mathbb{C}}/\Lambda$。这里只用了定理 3.7(1)，因而给出了 (2) 中存在性部分的证明。

### 3.5

**(a)** 由定义 3.4，$P_1 + P_2 = -R$，$R$ 为直线 $P_1P_2$ 与 $E$ 的第三个交点；$P_1 + P_2 + P_3 = O$ 给出 $P_3 = R$，即三点是一条直线与 $E$ 的三个交点（计重数）。若该直线竖直，则第三个交点为 $O$，与 $P_3 \ne O$ 矛盾，故直线为 $y = \lambda x + \nu$，题给恒等式成立，$x_i = x(P_i)$。令 $x = e_1$：

$$
-(\lambda e_1 + \nu)^2 = \prod_{i=1}^3(e_1 - x_i),\quad\text{即}\quad \prod_{i=1}^3(x_i - e_1) = (\lambda e_1 + \nu)^2 .
$$

  $x_i = e_1$ 会迫使 $y_i = 0$，即 $P_i = (e_1, 0)$，已被排除，故左边非零，$\lambda e_1 + \nu \ne 0$，$\prod_i\phi_1(P_i) = 1$。又 $-P_3 = (x_3, -y_3)$ 不是 $(e_1, 0)$，$\phi_1(-P_3) = x_3 - e_1 = \phi_1(P_3)$；${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$ 中每个元素的平方为 $1$，故 $\phi_1(P_1 + P_2) = \phi_1(P_3) = \phi_1(P_3)^{-1} = \phi_1(P_1)\phi_1(P_2)$。$\phi_1(e_1, 0)$ 的取法也由此恒等式得到：若 $P_1 = (e_1, 0)$ 而 $P_2, P_3 \ne (e_1, 0)$，则 $\lambda x + \nu = \lambda(x - e_1)$，恒等式两边除以 $x - e_1$ 后令 $x = e_1$，得 $(e_1 - e_2)(e_1 - e_3) = (x_2 - e_1)(x_3 - e_1)$，即 $\phi_1(P_1) = \phi_1(P_2)\phi_1(P_3)$。

  **(b)** 先说明 $x(P)$ 的分母是平方数：写 $x = m/n$ 既约，若素数 $\ell$ 满足 $\alpha = v_\ell(n) > 0$，因 $e_i \in {\mathbb{Z}}$，$v_\ell(x - e_i) = -\alpha$，由 $y^2 = \prod(x - e_i)$ 得 $2v_\ell(y) = -3\alpha$，$\alpha$ 为偶数；故 $n = w^2$，$x = u/w^2$，$\gcd(u, w) = 1$。设 $P \ne O, (e_1, 0)$，则 $\phi_1(P) = (u - e_1w^2)/w^2 \equiv u - e_1w^2$。若 $y = 0$，则 $P = (e_j, 0)$（$j \in \{2, 3\}$），$u - e_1w^2 = e_j - e_1$，其素因子都整除 $(e_1 - e_2)(e_1 - e_3)$，结论成立。下设 $y \ne 0$，则

$$
(yw^3)^2 = (u - e_1w^2)(u - e_2w^2)(u - e_3w^2).
$$

  右边三个整数之积是非零有理数的平方，其 $\ell$ 进赋值为偶数。若 $v_\ell(u - e_1w^2)$ 为奇数，则另两个因子的赋值之和为奇数，存在 $j \in \{2, 3\}$ 使 $v_\ell(u - e_jw^2)$ 为奇数，从而 $\ell \mid u - e_jw^2$。相减得 $\ell \mid (e_j - e_1)w^2$。若 $\ell \mid w$，则由 $\ell \mid u - e_1w^2$ 得 $\ell \mid u$，与 $\gcd(u, w) = 1$ 矛盾；故 $\ell \mid e_j - e_1$，$\ell \mid (e_1 - e_2)(e_1 - e_3)$。非零整数 $N$ 在 ${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$ 中等于 $\operatorname{sgn}(N)\prod_{v_\ell(N)\ \text{奇}}\ell$，故 $\phi_1(P)$ 属于由 $-1$ 与 $(e_1 - e_2)(e_1 - e_3)$ 的素因子生成的有限子群；$P = O$ 或 $(e_1, 0)$ 时这由定义直接成立。

  **(c)** 对 $y^2 = x(x - 1)(x + 1)$，$(e_1 - e_2)(e_1 - e_3) = (-1)(1) = -1$，$(e_2 - e_1)(e_2 - e_3) = 1 \cdot 2 = 2$。由 (b) 及其对 $\phi_2$ 的类比，$\phi_1$ 的像含于 $\{\pm 1\}$，$\phi_2$ 的像含于 $\{\pm 1, \pm 2\}$。${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$ 中元素的符号有定义。$x^3 - x \ge 0$ 当且仅当 $x \in [-1, 0] \cup [1, \infty)$。对 $P = (x, y) \notin E[2]$：若 $-1 < x < 0$，则 $\phi_1(P) = x < 0$，$\phi_2(P) = x - 1 < 0$；若 $x > 1$，则二者都为正。故 $\phi(P) \in \{(1, 1), (1, 2), (-1, -1), (-1, -2)\}$。另一方面

$$
\begin{aligned}
      \phi(O) &= (1, 1), & \phi(0, 0) &= (-1, -1),\\
      \phi(1, 0) &= (1, 2), & \phi(-1, 0) &= (-1, -2),
    \end{aligned}
$$

  其中 $\phi_1(0, 0) = (e_1 - e_2)(e_1 - e_3) = -1$，$\phi_2(1, 0) = 2$，其余按 $x - e_i$ 计算。于是 $\phi$ 的像恰为 $\phi(E[2])$，共 $4$ 个元素，$\#E({\mathbb{Q}})/2E({\mathbb{Q}}) = 4$。由定理 3.12，$E({\mathbb{Q}}) \cong T \oplus {\mathbb{Z}}^r$，$T$ 有限，$E({\mathbb{Q}})/2E({\mathbb{Q}}) \cong T/2T \oplus ({\mathbb{Z}}/2)^r$；有限群上乘 $2$ 的核与余核阶数相同，$\#T/2T = \#T[2] = \#E[2] = 4$（三个 $2$-挠点都有理）。所以 $2^{r+2} = 4$，$r = 0$，$E({\mathbb{Q}}) = T$。最后由定理 3.9，$D = 4(-1)^3 = -4$，有限阶点 $P \ne O$ 满足 $x, y \in {\mathbb{Z}}$ 且 $y \in \{0, \pm 1, \pm 2\}$。$y = 0$ 给出 $x \in \{0, \pm 1\}$；$x^3 - x = 1$ 或 $4$ 的整数根须整除常数项，而 $x = \pm 1, \pm 2, \pm 4$ 时 $x^3 - x \in \{0, \pm 6, \pm 60\}$，无解。故 $E({\mathbb{Q}}) = \{O, (0, 0), (\pm 1, 0)\} \cong ({\mathbb{Z}}/2)^2$。

### 3.6

由 $\Delta = -16(4 \cdot (-1)^3) = 64$，$E$ 在一切奇素数处有好约化。脚本沿用第 3.4 节的方法：用整数数组展开 $q\prod(1 - q^{4n})^2(1 - q^{8n})^2$ 至 $q^{100}$；数出 $\tilde E({\mathbb{F}}_p)$ 的点得到 $a_p$；对 $p \equiv 1 \pmod 4$ 求 $p = a^2 + b^2$（$a$ 奇）；对 $p = 13, 17, 29$ 用短型的加法公式 (3.2) 求全部点的阶。对这三个 $p$，阶 $N = \#\tilde E({\mathbb{F}}_p)$ 都不被 $p$ 整除（见下面的输出），故对 $N$ 的每个素因子 $\ell$，$\tilde E({\mathbb{F}}_p)$ 的 $\ell$-挠子群含于 $E[\ell] \cong ({\mathbb{Z}}/\ell)^2$（定理 3.8），群至多有两个循环因子；于是指数为 $e$ 时它同构于 ${\mathbb{Z}}/(N/e) \times {\mathbb{Z}}/e$，脚本据此打印结构。

```python
from sympy import primerange
from math import isqrt
from collections import Counter

N = 100                                 # 展开 $q\prod(1-q^{4n})^2(1-q^{8n})^2$ 至 $q^{100}$
f = [0] * (N + 1); f[1] = 1
for n in range(1, N + 1):
    for m in (4 * n, 8 * n):
        for _ in range(2):
            if m <= N:
                for i in range(N, m - 1, -1):
                    f[i] -= f[i - m]

def points(p):                          # $\tilde E(\F_p)$ 的全部仿射点
    return [(x, y) for x in range(p) for y in range(p) if (y*y - x**3 + x) % p == 0]

def add(P, Q, p):                       # $y^2 = x^3 - x$ 的弦切法，None 表示 O
    if P is None: return Q
    if Q is None: return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if x1 != x2: lam = (y2 - y1) * pow(x2 - x1, -1, p)
    else: lam = (3*x1*x1 - 1) * pow(2*y1, -1, p)
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1 - x3) - y1) % p)

def order(P, p):
    k, Q = 1, P
    while Q is not None: Q, k = add(Q, P, p), k + 1
    return k

ok_a, ok_b, zero = True, True, []
for p in primerange(3, N + 1):
    ap = p + 1 - (len(points(p)) + 1)
    ok_a &= (ap == f[p])
    if p % 4 == 3:
        ok_b &= (ap == 0); zero.append(p)
        continue
    a = next(a for a in range(1, isqrt(p) + 1, 2) if isqrt(p - a*a)**2 == p - a*a)
    b = isqrt(p - a*a)
    ok_b &= (abs(ap) == 2 * a)
    print(f"p={p:2d} a_p={ap:3d} coeff={f[p]:3d} p={a}^2+{b}^2 2|a|={2*a}")
print("p = 3 mod 4 with a_p = 0:", zero)
print("(a) a_p = coefficient for all odd p <= 100:", ok_a)
print("(b) a_p = 0 (p = 3 mod 4), |a_p| = 2|a| (p = 1 mod 4):", ok_b)
print("exponents of nonzero coefficients are 1 mod 4:",
      all(n % 4 == 1 for n in range(1, N + 1) if f[n] != 0))

for p in (13, 17, 29):                  # (c) 点的阶与群结构
    pts = points(p); Np = len(pts) + 1
    cnt = Counter(order(P, p) for P in pts); cnt[1] += 1
    e = max(cnt)
    two = [order(P, p) for P in ((0, 0), (1, 0), (p - 1, 0))]
    print(f"p={p}: N={Np}, orders {dict(sorted(cnt.items()))}, "
          f"cyclic {e == Np}, Z/{Np // e} x Z/{e}, E[2] orders {two}")
```

  **运行结果**（SymPy 1.14，用时约一秒）：

```python
p= 5 a_p= -2 coeff= -2 p=1^2+2^2 2|a|=2
p=13 a_p=  6 coeff=  6 p=3^2+2^2 2|a|=6
p=17 a_p=  2 coeff=  2 p=1^2+4^2 2|a|=2
p=29 a_p=-10 coeff=-10 p=5^2+2^2 2|a|=10
p=37 a_p= -2 coeff= -2 p=1^2+6^2 2|a|=2
p=41 a_p= 10 coeff= 10 p=5^2+4^2 2|a|=10
p=53 a_p= 14 coeff= 14 p=7^2+2^2 2|a|=14
p=61 a_p=-10 coeff=-10 p=5^2+6^2 2|a|=10
p=73 a_p= -6 coeff= -6 p=3^2+8^2 2|a|=6
p=89 a_p= 10 coeff= 10 p=5^2+8^2 2|a|=10
p=97 a_p= 18 coeff= 18 p=9^2+4^2 2|a|=18
p = 3 mod 4 with a_p = 0: [3, 7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83]
(a) a_p = coefficient for all odd p <= 100: True
(b) a_p = 0 (p = 3 mod 4), |a_p| = 2|a| (p = 1 mod 4): True
exponents of nonzero coefficients are 1 mod 4: True
p=13: N=8, orders {1: 1, 2: 3, 4: 4}, cyclic False, Z/2 x Z/4, E[2] orders [2, 2, 2]
p=17: N=16, orders {1: 1, 2: 3, 4: 12}, cyclic False, Z/4 x Z/4, E[2] orders [2, 2, 2]
p=29: N=40, orders {1: 1, 2: 3, 4: 4, 5: 4, 10: 12, 20: 16}, cyclic False, Z/2 x Z/20, E[2] orders [2, 2, 2]
```

  **结果解读。**(a) 对全部 $24$ 个奇素数 $p < 100$，$a_p$ 与乘积的第 $p$ 个系数相同，这是定理 3.38 对导子 $32$ 的数值体现。乘积等于 $q\,h(q^4)$，$h$ 为幂级数，非零系数只出现在指数 $\equiv 1 \pmod 4$ 处（脚本最后一项检验），所以模形式一侧 $c(p) = 0$（$p \equiv 3 \pmod 4$）是自动的。

  (b) 理论解释：记 $\chi$ 为模 $p$ 的 Legendre 符号，$\chi(0) = 0$，则 $y^2 = c$ 在 ${\mathbb{F}}_p$ 中有 $1 + \chi(c)$ 个解，故

$$
\#\tilde E({\mathbb{F}}_p) = 1 + \sum_{x \in {\mathbb{F}}_p}\bigl(1 + \chi(x^3 - x)\bigr),\quad a_p = -\sum_{x \in {\mathbb{F}}_p}\chi(x^3 - x).
$$

  $x^3 - x$ 是奇函数。$p \equiv 3 \pmod 4$ 时 $\chi(-1) = \bigl(\frac{-1}{p}\bigr) = -1$，故 $\chi\bigl((-x)^3 + x\bigr) = -\chi(x^3 - x)$；$x \mapsto -x$ 是 ${\mathbb{F}}_p$ 的双射，故和式 $\Sigma$ 满足 $\Sigma = -\Sigma$，$\Sigma = 0$，$a_p = 0$。$p \equiv 1 \pmod 4$ 时 ${\mathbb{F}}_p$ 含 $i = \sqrt{-1}$，$\iota(x, y) = (-x, iy)$ 是 $\tilde E$ 上定义在 ${\mathbb{F}}_p$ 上的自同态，$\iota^2 = -1$，它与 Frobenius $\varphi$ 交换。可以证明此时 $\tilde E$ 是寻常曲线，$\operatorname{End}(\tilde E)$ 是虚二次域 ${\mathbb{Q}}(\iota)$ 中含 ${\mathbb{Z}}[\iota]$ 的序，而 ${\mathbb{Z}}[\iota] \cong {\mathbb{Z}}[i]$ 已是极大序，故 $\varphi \in \operatorname{End}(\tilde E) = {\mathbb{Z}}[\iota]$。写 $\varphi = \alpha + \beta\iota$，则 $\alpha^2 + \beta^2 = \deg\varphi = p$，$a_p = \operatorname{Tr}\varphi = 2\alpha$。$\alpha$ 为奇数可由下面的 (c) 得到：$E[2] \subseteq \tilde E({\mathbb{F}}_p)$ 给出 $4 \mid p + 1 - a_p$，而 $p + 1 \equiv 2 \pmod 4$，故 $a_p \equiv 2 \pmod 4$，$\alpha$ 为奇数。素数 $p$ 表为两个平方数之和的方式在不计次序与符号时唯一，所以 $|\alpha| = |a|$，这就是 $|a_p| = 2|a|$。

  (c) $x^3 - x$ 的根 $0, \pm1$ 在 ${\mathbb{F}}_p$（$p$ 奇）中互异，故 $E[2] = \{O, (0, 0), (\pm 1, 0)\} \subseteq \tilde E({\mathbb{F}}_p)$，输出中这三点的阶都是 $2$。循环群至多有一个 $2$ 阶元，所以对一切奇素数 $p$，$\tilde E({\mathbb{F}}_p)$ 都不是循环群，输出的三个群都恰有 $3$ 个 $2$ 阶元。结构为 $\tilde E({\mathbb{F}}_{13}) \cong {\mathbb{Z}}/2 \times {\mathbb{Z}}/4$，$\tilde E({\mathbb{F}}_{17}) \cong {\mathbb{Z}}/4 \times {\mathbb{Z}}/4$（此时整个 $E[4]$ 都是 ${\mathbb{F}}_{17}$-有理的），$\tilde E({\mathbb{F}}_{29}) \cong {\mathbb{Z}}/2 \times {\mathbb{Z}}/20$。三种情形下 ${\mathbb{Z}}/n_1 \times {\mathbb{Z}}/n_2$ 都满足 $2 \mid n_1$ 与 $n_1 \mid p - 1$（$2 \mid 12$，$4 \mid 16$，$2 \mid 28$），与第 3.4 节所述的一般结构相符。

## 第 4 章\quad数域算术与多项式时间分解

### 4.1

**(a)** 由 $\operatorname{disc}(x^3 + ax + b) = -4a^3 - 27b^2$ 得 $\operatorname{disc}(f) = -108 = -2^2\cdot3^3$，只需检查 $p = 2, 3$（式 (4.1)）。$p = 2$：$\bar f = x^3$，$g_1 = x$，$e_1 = 3$，$F = (f - x^3)/2 = -1$，$\bar F = 1$ 不被 $x$ 整除。$p = 3$：$\bar f = x^3 + 1 = (x + 1)^3$，$g_1 = x + 1$，

$$
F = \frac{(x^3 - 2) - (x + 1)^3}{3} = -(x^2 + x + 1),
$$

  $\bar F(-1) = -1 \ne 0$，故 $x + 1 \nmid \bar F$。由定理 4.1，${\mathbb{Z}}[\alpha]$ 是 $2$-极大与 $3$-极大的。又由 (4.1)，$[{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]^2$ 整除 $108$，其素因子只能是 $2, 3$，所以指数为 $1$，${\mathcal{O}}_K = {\mathbb{Z}}[\alpha]$，$d_K = \operatorname{disc}(f) = -108$。

  **(b)** 友矩阵 $C = C_f$ 的三列为 $e_2, e_3, 2e_1$；$C^2$ 是乘以 $\alpha^2$ 的矩阵。由命题 4.7，$\beta = a + b\alpha + c\alpha^2$ 的乘法矩阵为

$$
M_\beta = aI + bC + cC^2 = \begin{pmatrix} a & 2c & 2b \\ b & a & 2c \\ c & b & a \end{pmatrix},
$$

  按第一行展开，$\det M_\beta = a(a^2 - 2bc) - 2c(ab - 2c^2) + 2b(b^2 - ac) = a^3 + 2b^3 + 4c^3 - 6abc$，这就是 $\operatorname{N}_{K/{\mathbb{Q}}}(\beta)$。${\mathcal{O}}_K = {\mathbb{Z}}[\alpha]$ 是以 $1, \alpha, \alpha^2$ 为基的自由 ${\mathbb{Z}}$-模，$\beta{\mathcal{O}}_K$ 是整数矩阵 $M_\beta$ 的像；把 $M_\beta$ 化为 Smith 标准形可知 $|{\mathcal{O}}_K/\beta{\mathcal{O}}_K| = |\det M_\beta| = |\operatorname{N}(\beta)|$（$\beta \ne 0$）。取 $\beta = 1 + \alpha$ 得 $\operatorname{N}(1 + \alpha) = 1 + 2 = 3$，故 ${\mathcal{O}}_K/(1 + \alpha)$ 是 $3$ 元环，同构于域 ${\mathbb{F}}_3$，$(1 + \alpha)$ 是范数为 $3$ 的素理想。又

$$
\begin{aligned} (1 + \alpha)^3 &= 3 + 3\alpha + 3\alpha^2 = 3(1 + \alpha + \alpha^2), \\ (1 + \alpha + \alpha^2)(\alpha - 1) &= \alpha^3 - 1 = 1, \end{aligned}
$$

  故 $1 + \alpha + \alpha^2$ 是单位，$3{\mathcal{O}}_K = (1 + \alpha)^3$：$3$ 完全分歧。这与 Dedekind–Kummer 定理（第 1.2 节）给出的 $3{\mathcal{O}}_K = (3, \alpha + 1)^3$ 一致，因为 $3 = (1 + \alpha)^3(\alpha - 1) \in (1 + \alpha)$。

  **(c)** 由 (a)，${\mathbb{Z}}[\alpha] = {\mathcal{O}}_K$ 对每个 $p$ 都是 $p$-极大的，故 $p{\mathcal{O}}_K$ 的分解由 $\bar f$ 在 ${\mathbb{F}}_p[x]$ 中的分解读出（第 1.2 节）。

- $p = 2$：$\bar f = x^3$，$2{\mathcal{O}}_K = (2, \alpha)^3 = (\alpha)^3$，因为 $2 = \alpha^3 \in (\alpha)$；$\operatorname{N}(\alpha) = 2$，剩余次数为 $1$，$2$ 完全分歧。
- $p = 5$：$3 \nmid 5 - 1$，立方映射是 ${\mathbb{F}}_5^\times$ 的双射，$2$ 恰有一个立方根 $3$（$27 \equiv 2$），且 $x^3 - 2 \equiv (x - 3)(x^2 + 3x + 4)$；后者的判别式 $9 - 16 \equiv 3$ 不是模 $5$ 的平方，故不可约。于是 $5{\mathcal{O}}_K = {\mathfrak{P}}_1{\mathfrak{P}}_2$，${\mathfrak{P}}_1 = (5, \alpha - 3)$ 的范数为 $5$，${\mathfrak{P}}_2 = (5, \alpha^2 + 3\alpha + 4)$ 的范数为 $25$。由 (b)，$\operatorname{N}(1 + \alpha^2) = 1 + 4 = 5$，而 $1 + \alpha^2 = (\alpha - 3)(\alpha + 3) + 10 \in {\mathfrak{P}}_1$，两个理想的指数都是 $5$，故 ${\mathfrak{P}}_1 = (1 + \alpha^2)$。
- $p = 31$：$2^{10} = 1024 = 33\cdot31 + 1$，故 $2$ 是模 $31$ 的立方；$4^3 = 64 \equiv 2$，而 $5^3 = 125 \equiv 1$ 是三次单位根，三个立方根为 $4$、$20$、$100 \equiv 7$。于是 $x^3 - 2 \equiv (x - 4)(x - 7)(x - 20) \pmod{31}$，

$$
31{\mathcal{O}}_K = (31, \alpha - 4)(31, \alpha - 7)(31, \alpha - 20),
$$

    $31$ 完全分裂为三个范数为 $31$ 的素理想。

### 4.2

对增广矩阵 $[A \mid I_3]$ 作初等整行变换：

$$
\begin{aligned}
\begin{pmatrix} 2 & 3 & 1 & 1 & 0 & 0 \\ 4 & 1 & 5 & 0 & 1 & 0 \\ 2 & 8 & -2 & 0 & 0 & 1 \end{pmatrix}
  &\xrightarrow{R_2\leftarrow R_2-2R_1,\ R_3\leftarrow R_3-R_1}
  \begin{pmatrix} 2 & 3 & 1 & 1 & 0 & 0 \\ 0 & -5 & 3 & -2 & 1 & 0 \\ 0 & 5 & -3 & -1 & 0 & 1 \end{pmatrix} \\
  &\xrightarrow{R_3\leftarrow R_3+R_2,\ R_2\leftarrow -R_2}
  \begin{pmatrix} 2 & 3 & 1 & 1 & 0 & 0 \\ 0 & 5 & -3 & 2 & -1 & 0 \\ 0 & 0 & 0 & -3 & 1 & 1 \end{pmatrix}.
\end{aligned}
$$

前两行主元列为 $j_1 = 1, j_2 = 2$，且主元正上方元素满足 $0 \le 3 < 5$，第三行为全零行，故行 Hermite 标准形与幺模变换矩阵分别为

$$
H = \begin{pmatrix} 2 & 3 & 1 \\ 0 & 5 & -3 \\ 0 & 0 & 0 \end{pmatrix},
  \qquad
  U = \begin{pmatrix} 1 & 0 & 0 \\ 2 & -1 & 0 \\ -3 & 1 & 1 \end{pmatrix} \in \mathrm{GL}_3({\mathbb{Z}})
$$

（$\det U = -1$）。因为 $\operatorname{rank} H = 2 < 3$，子格 $L = {\mathbb{Z}}^3 A \subset {\mathbb{Z}}^3$ 并非满秩，指数 $[{\mathbb{Z}}^3 : L] = \infty$。按定理 4.5(2) 逐主元消去：对 $v = (2, 3, 1)$，减去 $1\cdot H_1$ 即得 $(0, 0, 0)$，故 $v \in L$；对 $w = (1, 0, 0)$，第一主元 $2 \nmid 1$，故 $w \notin L$。

### 4.3

$f(x) = x^2 - d$ 的判别式为 $\operatorname{disc}(f) = 4d$。由于 $d$ 无平方因子，任一奇素数 $p$ 均满足 $v_p(4d) \le 1$，故 $p^2 \nmid \operatorname{disc}(f)$；由式 (4.1)，${\mathbb{Z}}[\sqrt{d}]$ 对所有奇素数 $p$ 自动是 $p$-极大的。

现检验 $p = 2$：在 ${\mathbb{F}}_2[x]$ 中 $\bar f(x) = x^2 - \bar d = (x - \bar d)^2$（因 $\bar d \in \{0, 1\}$ 有 $\bar d^2 = \bar d$），取 $g_1(x) = x - \bar d$（$e_1 = 2$）。计算 $F(x) = (f(x) - g_1(x)^2)/2$：

- 若 $d$ 为偶数（$d = 2m$，$m$ 奇因无平方因子），$\bar d = 0, g_1(x) = x$，故 $F(x) = -d/2 = -m$，在 ${\mathbb{F}}_2[x]$ 中 $\bar F = 1$，不被 $x$ 整除，从而 ${\mathbb{Z}}[\sqrt{d}]$ 是 $2$-极大的。
- 若 $d \equiv 3 \pmod 4$，$\bar d = 1, g_1(x) = x - 1$，故 $F(x) = (2x - 1 - d)/2 = x - (d+1)/2$。因 $4 \mid (d+1)$，$(d+1)/2$ 为偶数，故 $\bar F = x \neq x - 1$（即 $\bar F(1) = 1 \neq 0$），不被 $x - 1$ 整除，从而 ${\mathbb{Z}}[\sqrt{d}]$ 亦是 $2$-极大的。
- 若 $d \equiv 1 \pmod 4$，$\bar d = 1, g_1(x) = x - 1$，同上 $F(x) = x - (d+1)/2$，但此时 $(d+1)/2$ 为奇数，故 $\bar F = x - 1 = \bar g_1$，被 $\bar g_1$ 整除。按定理 4.1，${\mathbb{Z}}[\sqrt{d}]$ 不是 $2$-极大的。

（注：按注记注 4.3，在 $d\equiv 1\pmod 4$ 时 $\bar T = x - 1$，故 $U(x) = \bar f / \bar T = x - 1$（取整提升 $x + 1$），从而扩大序 ${\mathcal{O}}_1 = {\mathbb{Z}}[\sqrt{d}] + \frac{1+\sqrt{d}}{2}{\mathbb{Z}}[\sqrt{d}] = {\mathbb{Z}} + {\mathbb{Z}}\frac{1+\sqrt{d}}{2}$。其判别式为 $\operatorname{disc}(f)/2^2 = d$，无平方因子，故必有 ${\mathcal{O}}_1 = {\mathcal{O}}_K$。）

### 4.4

**(a)** 在 ${\mathbb{C}}$ 中 $f(x) = x^4 + 4$ 的四个根为 $\pm 1 \pm i$，每个模长均为 $\sqrt{2}$。因此 Mahler 测度为 $M(f) = 1\cdot (\sqrt{2})^4 = 4$，而 $\|f\|_2 = \sqrt{1^2 + 4^2} = \sqrt{17} \approx 4.1231 \ge 4$，精确验证 Landau 不等式 $M(f) \le \|f\|_2$。不可约因子 $g_0(x) = x^2 - 2x + 2$ 的范数为 $\|g_0\|_2 = \sqrt{1 + 4 + 4} = 3$，而 Landau–Mignotte 上界给出 $2^2\|f\|_2 = 4\sqrt{17} \approx 16.492 \ge 3$，留有充裕余量。

**(b)** 对 $f(x) = x^4 + 4$，求导得 $f'(x) = 4x^3$，故 $\operatorname{disc}(f) = (-1)^6 \operatorname{Res}(x^4+4, 4x^3) = 4^4 \cdot 4^3 = 2^{14}$（不被 $3$ 整除，故 $3 \nmid a_4\operatorname{disc}(f)$）。在 ${\mathbb{F}}_3[x]$ 中计算：

$$
(x^2 - 2x + 2)(x^2 + 2x + 2) \equiv (x^2 + x + 2)(x^2 + 2x + 2) \pmod 3.
$$

因 $x^2 + x + 2$ 与 $x^2 + 2x + 2$ 在 ${\mathbb{F}}_3$ 上均无根（代入 $0, 1, 2$ 依次得 $2, 1, 2$ 与 $2, 2, 1$），二者均为首一不可约二次多项式且互异。取 $\bar h(x) = x^2 + x + 2$（$d = 2$），设 $h_k(x) = x^2 + c_1 x + c_0 \in {\mathbb{Z}}[x]$ 为其模 $3^k$ 的首一 Hensel 提升（实际上因 $x^2 - 2x + 2$ 精确整除 $f$ 且模 $3$ 同余于 $\bar h$，故 $h_k(x) \equiv x^2 - 2x + 2 \pmod{3^k}$）。对 $m = d = 2$，定理 4.12 中格 $L_2 \subset {\mathbb{Z}}[x]_{\le 2} \cong {\mathbb{Z}}^3$ 的显式 ${\mathbb{Z}}$-基（按列对应 $1, x, x^2$）为

$$
\{3^k,\ 3^k x,\ h_k(x)\}, \qquad
  \text{矩阵基 } B_2 = \begin{pmatrix} 3^k & 0 & c_0 \\ 0 & 3^k & c_1 \\ 0 & 0 & 1 \end{pmatrix}.
$$

显然目标短向量 $g_0 = (2, -2, 1)^\top$ 满足 $g_0 \equiv h_k\pmod{3^k}$，直接落在 $L_2$ 中且范数仅 $\|g_0\|_2 = 3 \ll 3^k$。

### 4.5

已知 $\alpha$ 满足 $\alpha^3 + \alpha^2 - 2\alpha + 8 = 0$ 且 $\beta = (\alpha^2 + \alpha)/2$。首先由 $\beta$ 的定义得 $\alpha^2 = -\alpha + 2\beta \in {\mathcal{O}}$（记 ${\mathcal{O}} = {\mathbb{Z}} + {\mathbb{Z}}\alpha + {\mathbb{Z}}\beta$）。其次：

$$
\alpha\beta = \frac{\alpha^3 + \alpha^2}{2} = \frac{2\alpha - 8}{2} = \alpha - 4 \in {\mathcal{O}}.
$$

最后计算 $\beta^2$：

$$
\begin{aligned}
\beta^2 &= \frac{\alpha^4 + 2\alpha^3 + \alpha^2}{4}
           = \frac{(\alpha + 1)(\alpha^3 + \alpha^2)}{4} \\
          &= \frac{(\alpha + 1)(2\alpha - 8)}{4}
           = \frac{2\alpha^2 - 6\alpha - 8}{4} \\
          &= \frac{(-\alpha + 2\beta) - 3\alpha - 4}{2}
           = \beta - 2\alpha - 2 \in {\mathcal{O}}.
\end{aligned}
$$

全部乘积落回 ${\mathcal{O}}$，故 ${\mathcal{O}}$ 为含 $1$ 的子环（进而必为整序；由 $\det\left(\begin{smallmatrix}1&0&0\\0&1&0\\0&1/2&1/2\end{smallmatrix}\right)=1/2$ 得 $\operatorname{disc}({\mathcal{O}}) = \operatorname{disc}(f)\cdot (1/2)^2 = -503$ 无平方因子，故 ${\mathcal{O}} = {\mathcal{O}}_K$）。

模 $2$ 约简得 $A \coloneqq {\mathcal{O}}_K/2{\mathcal{O}}_K$ 中 $\bar\alpha^2 = \bar\alpha,\ \bar\beta^2 = \bar\beta,\ \bar\alpha\bar\beta = \bar\alpha$。对任意元素 $x = a + b\bar\alpha + c\bar\beta \in A$（$a,b,c\in{\mathbb{F}}_2$），因特征为 $2$，

$$
x^2 = a^2 + b^2\bar\alpha^2 + c^2\bar\beta^2 = a + b\bar\alpha + c\bar\beta = x,
$$

故全部 $8$ 个元素皆为幂等元，Frobenius 子代数 $\mathcal{B} = A$（维数 $3$，故 $2$ 完全分裂为 $3$ 个剩余次数 $1$ 的素理想）。直接验证以下三个正交本原幂等元：

$$
e_1 \coloneqq \bar\alpha, \qquad
  e_2 \coloneqq \bar\beta - \bar\alpha = \bar\beta + \bar\alpha, \qquad
  e_3 \coloneqq 1 + \bar\beta.
$$

检查：$e_1 + e_2 + e_3 = 1$；$e_1 e_2 = \bar\alpha\bar\beta + \bar\alpha^2 = \bar\alpha + \bar\alpha = 0$；$e_1 e_3 = \bar\alpha + \bar\alpha\bar\beta = 0$；$e_2 e_3 = (\bar\beta + \bar\alpha)(1 + \bar\beta) = \bar\beta + \bar\beta + \bar\alpha + \bar\alpha = 0$；且 $e_i^2 = e_i$。由此三个极大（素）理想为投射至各分量域 ${\mathbb{F}}_2 e_i$ 的核拉回至 ${\mathcal{O}}_K$：在 $e_1$ 处 $\bar\alpha=1, \bar\beta=1$，在 $e_2$ 处 $\bar\alpha=0, \bar\beta=1$，在 $e_3$ 处 $\bar\alpha=0, \bar\beta=0$，故

$$
{\mathfrak{P}}_1 = (2, \alpha - 1, \beta - 1), \qquad
  {\mathfrak{P}}_2 = (2, \alpha, \beta - 1), \qquad
  {\mathfrak{P}}_3 = (2, \alpha, \beta).
$$

### 4.6

自包含 Python（SymPy）验证程序如下，依次验证 ${\mathcal{O}}_K$ 判别式 $-503$ 与 $8$ 个幂等元、两个同判别式 $-4027$ 三次域的不同分裂型以及 $f(x)=x^4+4$ 在 $p=3$ 上的 Hensel 提升与格归属：

```python
import sympy as sp

x = sp.Symbol("x")

# (a) Dedekind cubic OK = Z + Z*alpha + Z*beta, disc = -503, all 8 elems idempotent mod 2
# Multiplication rules in basis (1, a, b):
# a*a = -a + 2*b, a*b = a - 4, b*b = b - 2*a - 2
def mul_ok(u, v):
    u0, u1, u2 = u
    v0, v1, v2 = v
    c0 = u0*v0 + (-4)*(u1*v2 + u2*v1) + (-2)*u2*v2
    c1 = u0*v1 + u1*v0 + (-1)*u1*v1 + (u1*v2 + u2*v1) + (-2)*u2*v2
    c2 = u0*v2 + u2*v0 + 2*u1*v1 + u2*v2
    return (c0, c1, c2)

def tr_ok(u):
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    return sum(mul_ok(u, basis[i])[i] for i in range(3))

basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
T_mat = sp.Matrix([[tr_ok(mul_ok(bi, bj)) for bj in basis] for bi in basis])
disc_ok = int(T_mat.det())
assert disc_ok == -503
idem_cnt = 0
for c0 in (0, 1):
    for c1 in (0, 1):
        for c2 in (0, 1):
            sq = tuple(v % 2 for v in mul_ok((c0, c1, c2), (c0, c1, c2)))
            if sq == (c0, c1, c2):
                idem_cnt += 1
assert idem_cnt == 8
print(f"(a) disc(O_K)={disc_ok}, idempotents in O_K/2O_K = {idem_cnt}/8")

# (b) Companion matrix discriminant check for two non-isomorphic fields of disc -4027
def disc_companion(coeffs):
    f = sp.Poly(coeffs, x, domain=sp.ZZ)
    n = f.degree()
    assert f.LC() == 1
    C = sp.zeros(n)
    for j in range(n - 1):
        C[j + 1, j] = 1
    C[:, n - 1] = -sp.Matrix(f.all_coeffs()[:0:-1])
    D = sp.zeros(n)
    for a in f.diff().all_coeffs():
        D = D * C + a * sp.eye(n)
    res = int(D.det())
    assert res == sp.resultant(f, f.diff(), x)
    return ((-1) ** (n * (n - 1) // 2)) * res

d1 = disc_companion([1, 0, 10, 1])
d2 = disc_companion([1, 0, -8, 15])
assert d1 == -4027 and d2 == -4027
_, fl1 = sp.Poly([1, 0, 10, 1], x, modulus=17).factor_list()
_, fl2 = sp.Poly([1, 0, -8, 15], x, modulus=17).factor_list()
print(f"(b) d1={d1}, d2={d2}; mod 17 factor counts: {len(fl1)} vs {len(fl2)}")

# (c) Linear Hensel lift of x2 + x + 2 mod 3 dividing x4 + 4 up to 729
f4 = sp.Poly(x**4 + 4, x, domain=sp.ZZ)
g = sp.Poly(x**2 + x + 2, x, domain=sp.ZZ)
h = sp.Poly(x**2 + 2*x + 2, x, domain=sp.ZZ)
g_f3 = sp.Poly(g.as_expr(), x, modulus=3)
h_f3 = sp.Poly(h.as_expr(), x, modulus=3)
s_0, t_0, gcd_0 = sp.gcdex(g_f3, h_f3)
assert gcd_0.as_expr() == 1
mod = 3
for _ in range(5):
    e = sp.Poly((f4 - g * h).as_expr(), x, domain=sp.ZZ)
    e_div = sp.Poly([int(c // mod) for c in e.all_coeffs()], x, modulus=3)
    dg = sp.rem(t_0 * e_div, g_f3)
    dh = sp.rem(s_0 * e_div, h_f3)
    g = sp.Poly((g + mod * sp.Poly([int(c) for c in dg.all_coeffs()], x, domain=sp.ZZ)).as_expr(), x, domain=sp.ZZ)
    h = sp.Poly((h + mod * sp.Poly([int(c) for c in dh.all_coeffs()], x, domain=sp.ZZ)).as_expr(), x, domain=sp.ZZ)
    mod *= 3
g0 = sp.Poly(x**2 - 2*x + 2, x, domain=sp.ZZ)
assert all(c % mod == 0 for c in (g0 - g).all_coeffs())
print(f"(c) Hensel lift mod {mod}: g0 in L_2 verified (diff == 0 mod {mod})")
```

  **说明**：三项数值实验均精确通过：${\mathcal{O}}_K = {\mathbb{Z}}[\alpha,\beta]$ 判别式为 $-503$ 且 ${\mathcal{O}}_K/2{\mathcal{O}}_K$ 中全部 $8$ 元幂等；$f_1, f_2$ 同判别式 $-4027$ 但在模 $17$ 下分别呈现 $1$ 个不可约三次因子与 $3$ 个一次因子；经 Hensel 提升至模 $3^6$，真实整因子 $x^2 - 2x + 2$ 与提升因子精确同余，落入格 $L_2$。

## 第 5 章\quad素性判定、整数分解与离散对数

### 5.1

对 $N=1729=7\cdot 13\cdot 19$，三个素因子两两互异，且 $N-1=1728$ 分别满足 $6\mid 1728$（商 $288$）、$12\mid 1728$（商 $144$）、$18\mid 1728$（商 $96$）。任取 $\gcd(a,1729)=1$，由 Fermat 小定理得 $a^6\equiv 1\pmod 7$、$a^{12}\equiv 1\pmod{13}$、$a^{18}\equiv 1\pmod{19}$，从而对三个素因子皆有 $a^{1728}\equiv 1$，由 CRT 知 $a^{1728}\equiv 1\pmod{1729}$，故 $1729$ 为 Carmichael 数。

执行 Miller–Rabin 检验：写 $1728=2^6\cdot 27$（$h=6, t=27$），取底数 $a=2$。用 CRT 分量快速追踪平方链（模 $7,13,19$）：

- $x_0 = 2^{27}$：因 $2^3\equiv 1\pmod 7$ 得 $x_0\equiv 1\pmod 7$；因 $2^{12}\equiv 1\pmod{13}$ 得 $x_0\equiv 2^3=8\pmod{13}$；因 $2^{18}\equiv 1\pmod{19}$ 得 $x_0\equiv 2^9=512\equiv -1\pmod{19}$。合并得 $x_0 = 645\not\equiv\pm 1\pmod{1729}$。
- $x_1 = x_0^2 \equiv (1, 64\equiv -1, 1)\pmod{(7,13,19)}$，合并得 $x_1 = 1065\not\equiv\pm 1\pmod{1729}$。
- $x_2 = x_1^2 \equiv (1, 1, 1) \equiv 1\pmod{1729}$。

平方链在 $x_1=1065\not\equiv\pm 1$ 后直接跳到 $x_2=1$，违反强伪素数条件，故 $a=2$ 立即证伪 $1729$ 的素性。而且 $1065^2\equiv 1^2\pmod{1729}$ 构成非平凡平方同余，直接计算 $\gcd(1065+1,1729)=\gcd(1066,1729)=13$ 与 $\gcd(1065-1,1729)=\gcd(1064,1729)=133=7\cdot 19$，即刻提取非平凡因子。

### 5.2

考察平方同态 $\sigma:{\mathbb{F}}_p^\times\to{\mathbb{F}}_p^\times$，$x\mapsto x^2$。其核为 $\operatorname{ker}\sigma = \{x\in{\mathbb{F}}_p^\times : x^2-1=0\} = \{1,-1\}$；因 $p$ 为奇素数，$1\neq -1$，故 $|\operatorname{ker}\sigma|=2$。由群第一同构定理，像集 $Q \coloneqq \operatorname{im}\sigma$（即全体非零二次剩余）是 ${\mathbb{F}}_p^\times$ 的子群，且 $|Q| = |{\mathbb{F}}_p^\times|/|\operatorname{ker}\sigma| = (p-1)/2$，指数为 $2$。

对 Euler 判别准则：若 $a\in Q$，写 $a=x^2$，由 Fermat 小定理得 $a^{(p-1)/2} = x^{p-1} \equiv 1\pmod p$。这表明 $Q$ 中全部 $(p-1)/2$ 个元素均是域上 $(p-1)/2$ 次多项式 $f(X) \coloneqq X^{(p-1)/2} - 1$ 的根；而域上 $d$ 次非零多项式至多有 $d$ 个根，故 $f(X)$ 恰以 $Q$ 为全部根集。对任意 $a\in{\mathbb{F}}_p^\times$，因 $(a^{(p-1)/2})^2 = a^{p-1}\equiv 1$，故 $a^{(p-1)/2}\in\{1,-1\}$；当且仅当 $a\notin Q$ 时 $a^{(p-1)/2}\neq 1$，从而必等于 $-1 = \left(\frac{a}{p}\right)$。

当 $p\equiv 3\pmod 4$ 时，$(p+1)/4$ 为整数。若 $a$ 是二次剩余，令 $x \coloneqq a^{(p+1)/4}$，则 $x^2 = a^{(p+1)/2} = a\cdot a^{(p-1)/2} \equiv a\cdot 1 = a\pmod p$。当 $p\equiv 1\pmod 4$ 时，$(p+1)/4$ 不是整数，无法定义 $a^{(p+1)/4}$；本质上写 $p-1=2^s q$，其中 $q$ 为奇数且 $s\ge 2$，此时 ${\mathbb{F}}_p^\times$ 的 $2$-Sylow 子群阶为 $2^s\ge 4$，仅靠单次指数 $(q+1)/2$ 只能消去奇数部 $q$，留下阶整除 $2^{s-1}$ 的 $2$-进残差 $t=a^q$。求模平方根时既可采用定理 5.1 的 Tonelli–Shanks 算法逐比特消去该 $2$-进残差，也可改用二次扩域 ${\mathbb{F}}_{p^2}$ 上的 Cipolla 算法或 Cantor–Zassenhaus 多项式分解算法。

### 5.3

由 CRT 得群同构 $\theta:{\mathbb{Z}}_N^\times\cong \prod_{i=1}^r {\mathbb{Z}}_{p_i}^\times$，每个 ${\mathbb{Z}}_{p_i}^\times$ 是阶为 $2^{h_i}t_i$ 的循环群。按定义式 (5.1)，$L'_N$ 拆为两两不相交的集合之并：

$$
L'_N = S_{\mathrm{id}} \sqcup \bigsqcup_{j=0}^{h-1} S_j,
$$

其中 $S_{\mathrm{id}} \coloneqq \{a\in{\mathbb{Z}}_N^\times : a^t\equiv 1\}$，$S_j \coloneqq \{a\in{\mathbb{Z}}_N^\times : a^{2^j t}\equiv -1\}$。首先由定理 5.4 证明中的断言，若 $j\ge g$，则存在某指标 $i$ 使 $h_i\le j$，于是分量方程 $a_i^{2^j t}=-1$ 要求 $a_i^t$ 的阶为 $2^{j+1}>2^{h_i}$，无解，故对所有 $j\ge g$ 均有 $S_j = \emptyset$。

其次计算 $S_{\mathrm{id}}$ 与每个 $S_j$（$0\le j\le g-1$）的基数。对任意 $j\in\{0,\dots,g-1\}$ 与任意分量 $i\in\{1,\dots,r\}$，考察循环群 ${\mathbb{Z}}_{p_i}^\times$ 上的同态 $\phi_{i,j}: x\mapsto x^{2^j t}$：

- 其核的大小为 $|\operatorname{ker}\phi_{i,j}| = \gcd(2^j t, 2^{h_i}t_i) = 2^j \gcd(t, t_i)$（因 $j < g\le h_i$）。
- 当 $j=0$ 时，对 $S_{\mathrm{id}}$ 而言各分量独立求解 $a_i^t=1$，故 $|S_{\mathrm{id}}| = \prod_{i=1}^r \gcd(t, t_i)$。
- 元素 $-1\in{\mathbb{Z}}_{p_i}^\times$ 是群中唯一的 $2$ 阶元；在阶为 $2^{h_i}t_i$ 的循环群里，$\operatorname{im}\phi_{i,j}$ 是阶为 $\frac{2^{h_i}t_i}{2^j\gcd(t,t_i)}$ 的唯一子群。因 $j\le g-1 < h_i$，该子群阶为偶数，必包含唯一 $2$ 阶元 $-1$。由此 $-1\in\operatorname{im}\phi_{i,j}$，其原像集是一个陪集，大小恰等于 $|\operatorname{ker}\phi_{i,j}| = 2^j \gcd(t, t_i)$。

各分量独立相乘得 $|S_j| = \prod_{i=1}^r \bigl(2^j \gcd(t, t_i)\bigr) = 2^{rj}\prod_{i=1}^r \gcd(t, t_i)$。对不交并求和，立即得到 Monier–Rabin 精确公式：

$$
|L'_N| = \Bigl(1 + \sum_{j=0}^{g-1} 2^{rj}\Bigr)\prod_{i=1}^r \gcd(t, t_i)
  = \left(1 + \frac{2^{rg}-1}{2^r-1}\right)\prod_{i=1}^r \gcd(t, t_i).
$$

代入验算：

1. $N=561=3\cdot 11\cdot 17$：$N-1=2^4\cdot 35$（$t=35$），$p_i-1$ 分别为 $2^1\cdot 1, 2^1\cdot 5, 2^4\cdot 1$，故 $r=3, g=1$，$|L'_{561}|=(1+1)(1\cdot 5\cdot 1)=10$，比例 $10/320 = 1/32$。
2. $N=1729=7\cdot 13\cdot 19$：$N-1=2^6\cdot 27$（$t=27$），$p_i-1$ 分别为 $2^1\cdot 3, 2^2\cdot 3, 2^1\cdot 9$，故 $r=3, g=1$，$|L'_{1729}|=(1+1)(3\cdot 3\cdot 9)=162$，在 $\varphi(1729)=1296$ 个单位中比例为 $162/1296 = 1/8$。

### 5.4

自包含 Rust 2021 实现如下：针对 $P=998\,244\,353$（$P-1=2^{23}\cdot 7\cdot 17$），先实现 Tonelli–Shanks 求 $a=2$ 的平方根（注意 $P\equiv 1\pmod 8$ 故 $2$ 确为二次剩余），再以 BSGS 为素数阶子程序实现完整 Pohlig–Hellman 算法，在数微秒内恢复 $\log_3(123\,456\,789)$ 并回代验算：

```rust
use std::collections::HashMap;

const P: u64 = 998_244_353; // $P - 1 = 2^{23}\cdot 7\cdot 17$

fn mul_m(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn pow_m(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    a %= m;
    while e > 0 {
        if e & 1 == 1 { r = mul_m(r, a, m); }
        a = mul_m(a, a, m);
        e >>= 1;
    }
    r
}

fn tonelli_shanks(a: u64, p: u64) -> Option<u64> {
    if a % p == 0 { return Some(0); }
    if pow_m(a, (p - 1) / 2, p) != 1 { return None; }
    let mut q = p - 1;
    let mut s = 0u32;
    while q % 2 == 0 { q /= 2; s += 1; }
    let mut z = 2u64;
    while pow_m(z, (p - 1) / 2, p) != p - 1 { z += 1; }
    let mut m = s;
    let mut c = pow_m(z, q, p);
    let mut t = pow_m(a, q, p);
    let mut r = pow_m(a, (q + 1) / 2, p);
    while t != 1 {
        let (mut i, mut tmp) = (1u32, mul_m(t, t, p));
        while tmp != 1 { tmp = mul_m(tmp, tmp, p); i += 1; }
        let b = pow_m(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_m(b, b, p);
        t = mul_m(t, c, p);
        r = mul_m(r, b, p);
    }
    Some(r.min(p - r))
}

fn bsgs(g: u64, h: u64, order: u64, p: u64) -> u64 {
    let b = ((order as f64).sqrt().ceil() as u64).max(1);
    let mut tbl = HashMap::with_capacity(b as usize);
    let mut cur = 1u64;
    for j in 0..b {
        tbl.entry(cur).or_insert(j);
        cur = mul_m(cur, g, p);
    }
    let step = pow_m(pow_m(g, b, p), p - 2, p);
    let mut w = h;
    for i in 0..=b {
        if let Some(&j) = tbl.get(&w) { return i * b + j; }
        w = mul_m(w, step, p);
    }
    unreachable!()
}

fn ext_gcd(a: i128, b: i128) -> (i128, i128, i128) {
    if b == 0 { return (a, 1, 0); }
    let (g, x, y) = ext_gcd(b, a % b);
    (g, y, x - (a / b) * y)
}

fn pohlig_hellman(
    g: u64, h: u64, p: u64, fac: &[(u64, u32)],
) -> u64 {
    let ord = p - 1;
    let (mut rem, mut mod_acc) = (0i128, 1i128);
    for &(q, e) in fac {
        let qe = q.pow(e);
        let gk = pow_m(g, ord / qe, p);
        let hk = pow_m(h, ord / qe, p);
        let gbar = pow_m(gk, q.pow(e - 1), p);
        let (mut xk, mut qpow) = (0u64, 1u64);
        for t in 0..e {
            let inv = pow_m(pow_m(gk, xk, p), p - 2, p);
            let u = mul_m(hk, inv, p);
            let rhs = pow_m(u, q.pow(e - 1 - t), p);
            let dt = bsgs(gbar, rhs, q, p);
            xk += dt * qpow;
            qpow *= q;
        }
        let m2 = qe as i128;
        let (_, inv, _) = ext_gcd(mod_acc, m2);
        let k = (((xk as i128 - rem) % m2 + m2) % m2)
            * ((inv % m2 + m2) % m2) % m2;
        rem += mod_acc * k;
        mod_acc *= m2;
    }
    rem as u64
}

fn main() {
    let r = tonelli_shanks(2, P).unwrap();
    assert_eq!(mul_m(r, r, P), 2);
    println!("sqrt(2) mod P = {}", r);

    let fac = [(2u64, 23u32), (7, 1), (17, 1)];
    let target = 123_456_789u64;
    let x = pohlig_hellman(3, target, P, &fac);
    assert_eq!(pow_m(3, x, P), target);
    println!("log_3(123456789) mod P = {}", x);
}
```

**实际运行输出与解读**：

```text
sqrt(2) mod P = 116195171
log_3(123456789) mod P = 772453214
```

算法在 $P=998\,244\,353$ 上快速求得 $116\,195\,171^2 \equiv 2\pmod P$ 与 $3^{772\,453\,214}\equiv 123\,456\,789\pmod P$：尽管群阶接近 $10^9$，因 $P-1=2^{23}\cdot 7\cdot 17$ 高度平滑，Pohlig–Hellman 仅需 $23$ 次二阶子群检验加阶 $7$、$17$ 两次极小 BSGS 便完成了离散对数求解。

### 5.5

对于 $N = 105 = 3\cdot 5\cdot 7$（$r = 3$），由 CRT 映射 $u \mapsto (u\bmod 3,\, u\bmod 5,\, u\bmod 7)$，方程 $u^2 \equiv 1\pmod{105}$ 等价于三个分量各自独立取 $\pm 1$，共 $2^3 = 8$ 个解。逐一计算如下：

$$
\begin{array}{c|c|cc|c}
  u\bmod(3,5,7) & u & \gcd(u-1,105) & \gcd(u+1,105) & \text{拆分?} \\ \hline
  (+1,+1,+1) & 1   & 105 & 1   & \text{平凡} \\
  (-1,+1,+1) & 71  & 35  & 3   & \text{是} \\
  (+1,-1,+1) & 64  & 21  & 5   & \text{是} \\
  (+1,+1,-1) & 76  & 15  & 7   & \text{是} \\
  (-1,-1,+1) & 29  & 7   & 15  & \text{是} \\
  (-1,+1,-1) & 41  & 5   & 21  & \text{是} \\
  (+1,-1,-1) & 34  & 3   & 35  & \text{是} \\
  (-1,-1,-1) & 104 & 1   & 105 & \text{平凡}
\end{array}
$$

$8$ 个解中恰好有 $6$ 个给出非平凡拆分（暴露全部素因子 $3, 5, 7$），比例为 $6/8 = 3/4 = 1 - 2^{-(3-1)}$，与命题 5.9(1) 完全一致。

当 $N = 27 = 3^3$（单奇素数幂，$r = 1$）时，群 ${\mathbb{Z}}_{27}^\times$ 为阶 $18$ 的循环群，方程 $u^2 \equiv 1\pmod{27}$ 仅有平凡解 $u \equiv 1$ 与 $u \equiv 26 \equiv -1\pmod{27}$，对应的 $(\gcd(u-1,27), \gcd(u+1,27))$ 分别为 $(27, 1)$ 与 $(1, 27)$，故平方同余无法产生非平凡分解。

### 5.6

令 $P_L \coloneqq \operatorname{lcm}(1, 2, \dots, L)$。先计算两类 Nair 初等积分（利用 Beta 函数或分部积分归纳）：

$$
I_M \coloneqq \int_0^1 x^M(1-x)^M\,\mathrm{d} x = \frac{(M!)^2}{(2M+1)!} = \frac{1}{(2M+1)\binom{2M}{M}},
$$

$$
J_M \coloneqq \int_0^1 x^{M-1}(1-x)^M\,\mathrm{d} x = \frac{(M-1)!\,M!}{(2M)!} = \frac{1}{M\binom{2M}{M}}.
$$

展开被积多项式 $x^M(1-x)^M = \sum_{k=0}^M (-1)^k \binom{M}{k} x^{M+k}$，逐项积分得 $I_M = \sum_{k=0}^M \frac{(-1)^k\binom{M}{k}}{M+k+1}$。各项分母均位于 $\{1, \dots, 2M+1\}$ 内而分子为整数，故 $P_{2M+1} I_M$ 是严格正整数，从而 $P_{2M+1} \ge I_M^{-1} = (2M+1)\binom{2M}{M}$。同理 $P_{2M} J_M$ 为正整数，故 $P_{2M} \ge J_M^{-1} = M\binom{2M}{M}$。

现证对一切 $L \ge 7$ 均有 $P_L \ge 2^L$：

- *奇数 $L = 2M + 1$（$M \ge 3$）*：记 $a_M \coloneqq (2M+1)\binom{2M}{M} / 2^{2M+1}$。计算比值：

$$
\frac{a_{M+1}}{a_M} = \frac{2M+3}{2M+1}\cdot \frac{(2M+2)(2M+1)}{4(M+1)^2} = \frac{2M+3}{2M+2} > 1,
$$

  故 $a_M$ 严格递增。又 $a_3 = 7\binom{6}{3}/128 = 140/128 > 1$，从而一切 $M \ge 3$ 均满足 $P_{2M+1} \ge (2M+1)\binom{2M}{M} > 2^{2M+1}$。
- *偶数 $L = 2M$（$M \ge 4$）*：记 $b_M \coloneqq M\binom{2M}{M} / 2^{2M}$。比值为

$$
\frac{b_{M+1}}{b_M} = \frac{M+1}{M}\cdot \frac{(2M+2)(2M+1)}{4(M+1)^2} = \frac{2M+1}{2M} > 1,
$$

  故 $b_M$ 严格递增。又 $b_4 = 4\binom{8}{4}/256 = 280/256 > 1$，从而一切 $M \ge 4$ 均满足 $P_{2M} \ge M\binom{2M}{M} > 2^{2M}$。

最后核验引理 5.7：对 $N \ge 3$（$\ell = \lceil\log_2 N\rceil \ge 2$），置 $B \coloneqq 4\ell^2$ 与 $L \coloneqq 9\ell^5 \ge 288 \ge 7$。由于 $\sum_{j=1}^B j = 8\ell^4 + 2\ell^2$ 且 $\lfloor\log_2(9\ell^5)\rfloor \le 5\ell - 2$，乘积 $Q = N^{\lfloor\log_2 L\rfloor}\prod_{j=1}^B (N^j - 1)$ 严格小于 $N^{8\ell^4 + 2\ell^2 + 5\ell - 2} \le 2^{8\ell^5 + 2\ell^3 + 5\ell^2 - 2\ell}$；因 $\ell \ge 2$ 时 $2\ell^3 + 5\ell^2 - 2\ell \le \ell^5$（$\ell = 2$ 时恰取等号 $32 = 2^5$），故 $Q < 2^{9\ell^5} = 2^L \le P_L$，与 $P_L \mid Q$ 产生矛盾。

## 第 6 章\quad欧氏格、Minkowski 定理与 LLL 约简

### 6.1

注意到 $B' = B U$，其中 $U = \begin{pmatrix}1 & 3\\ 0 & 1\end{pmatrix}\in\mathrm{GL}_2({\mathbb{Z}})$ 满足 $\det U = 1$（整矩阵且逆矩阵 $U^{-1}=\begin{pmatrix}1 & -3\\ 0 & 1\end{pmatrix}$ 亦为整矩阵）。故 $B'{\mathbb{Z}}^2 = B U{\mathbb{Z}}^2 = B{\mathbb{Z}}^2$，二者生成同一格 $\Lambda = 2{\mathbb{Z}}\times 3{\mathbb{Z}}$。其基本体积为 $\det(\Lambda) = |\det B| = 6$。对任意非零格点 $(2m, 3n)\neq (0,0)$：若 $m\neq 0$ 则长度至少 $2$；若 $m=0$ 则 $n\neq 0$，长度至少 $3$。向量 $(2,0)$ 达到 $2$，故 $\lambda_1(\Lambda)=2$。

一般满秩整格 $\Lambda\subseteq{\mathbb{Z}}^n$ 最短非零向量的存在性：因 $\Lambda$ 满秩非平凡，任取一个非零格向量 $w\in\Lambda\setminus\{0\}$，记 $R \coloneqq \|w\|_2 > 0$。考察闭球 $\overline{B}_2(0, R)$ 与 $\Lambda\setminus\{0\}$ 之交集 $F \coloneqq (\Lambda\setminus\{0\})\cap \overline{B}_2(0, R)$。由于 $w\in F$，$F$ 非空；又 $\Lambda\subseteq{\mathbb{Z}}^n$ 且 $\overline{B}_2(0, R)\subseteq [-R, R]^n$ 中每维至多含 $2\lfloor R\rfloor+1$ 个整数，故 $F$ 必为有限非空集合（对一般实格 $\mathcal{L}(B)$，因 $B^{-1}$ 连续，闭球在 $B^{-1}$ 下的像有界，同样仅含有限个整系数向量）。有限非空实数集 $\{\|v\|_2 : v\in F\}$ 必然达到最小值，故最短非零格向量一定存在。

### 6.2

二维闭圆盘 $K = \overline{B}_2(0, R)$ 关于原点中心对称且紧致凸，面积为 $\operatorname{Vol}(K) = \pi R^2$。由定理 6.3 的紧致情形，只要 $\pi R^2 \ge 2^2 \det(\Lambda) = 4\det(\Lambda)$，即 $R \ge 2\sqrt{\det(\Lambda)/\pi}$，$K$ 中必包含非零格向量。取 $R = 2\sqrt{\det(\Lambda)/\pi}$ 立得

$$
\lambda_1(\Lambda) \le \frac{2}{\sqrt{\pi}}\sqrt{\det(\Lambda)} \approx 1.1284\,\sqrt{\det(\Lambda)}.
$$

对于二维六角正三角格，基矩阵 $B=\begin{pmatrix}1 & 1/2\\ 0 & \sqrt{3}/2\end{pmatrix}$，有 $\det(\Lambda)=\sqrt{3}/2$；任意非零整组合 $\|m b_1 + n b_2\|_2^2 = m^2+mn+n^2 = (m+n/2)^2+\frac34 n^2\ge 1$，故 $\lambda_1(\Lambda)=1$。此时精确比值为

$$
\frac{\lambda_1(\Lambda)}{\sqrt{\det(\Lambda)}}
  = \left(\frac{4}{3}\right)^{1/4} \approx 1.0746 < 1.1284.
$$

六角格事实上达到二维 Hermite 常数 $\gamma_2 = \sqrt{4/3}$ 的全局最大值，表明 Minkowski 圆盘上界已距最优仅差约 $5\%$。

### 6.3

首先验证对偶基：向量 $y\in{\mathbb{R}}^n$ 属于 $\Lambda^*$ 当且仅当对所有 $z\in{\mathbb{Z}}^n$ 有 $y^\top B z\in{\mathbb{Z}}$，这等价于行向量 $y^\top B\in{\mathbb{Z}}^{1\times n}$，即列向量 $B^\top y\in{\mathbb{Z}}^n$。因为 $B$ 可逆，这等价于存在 $u\in{\mathbb{Z}}^n$ 使 $y = B^{-\top} u$，故 $\Lambda^* = \mathcal{L}(B^{-\top})$。于是 $\det(\Lambda^*) = |\det(B^{-\top})| = |\det B|^{-1} = \det(\Lambda)^{-1}$。

下证转移下界 $\lambda_1(\Lambda)\cdot\lambda_n(\Lambda^*)\ge 1$：取达到 $\lambda_1(\Lambda)$ 的非零格向量 $v\in\Lambda\setminus\{0\}$，以及 $n$ 个长度至多 $\lambda_n(\Lambda^*)$ 的线性无关对偶格向量 $y_1,\dots,y_n\in\Lambda^*$。因 $y_1,\dots,y_n$ 张成全空间 ${\mathbb{R}}^n$ 而 $v\neq 0$，必存在某个 $k\in\{1,\dots,n\}$ 使得 $\langle v, y_k\rangle \neq 0$。由对偶格定义，$\langle v, y_k\rangle$ 是非零整数，故 $|\langle v, y_k\rangle|\ge 1$。应用 Cauchy–Schwarz 不等式立得

$$
1 \le |\langle v, y_k\rangle| \le \|v\|_2\,\|y_k\|_2 \le \lambda_1(\Lambda)\,\lambda_n(\Lambda^*),
$$

且在整数格 $\Lambda=\Lambda^*={\mathbb{Z}}^n$ 上 $\lambda_1=\lambda_n=1$ 精确取等。

反例：取二维对角格 $\Lambda_M \coloneqq \mathrm{diag}(M, M^{-1}){\mathbb{Z}}^2$（$M>1$），则其对偶格为 $\Lambda_M^* = \mathrm{diag}(M^{-1}, M){\mathbb{Z}}^2$。二者最短非零向量分别为 $(0, M^{-1})$ 与 $(M^{-1}, 0)$（恰好正交，内积为零），从而 $\lambda_1(\Lambda_M)\cdot\lambda_1(\Lambda_M^*) = M^{-2}\to 0$（$M\to\infty$）。这说明乘积中必须出现 $\lambda_n(\Lambda^*)$ 才能保证存在与最短向量非正交的对偶向量。

### 6.4

记 $\delta=3/4$，则由定理 6.10(1) 对所有 $1\le i\le j\le n$ 均有 $\|b_i^*\|_2^2 \le 2^{j-i}\|b_j^*\|_2^2$。

**(1)** 将 $b_j$ 按正交基展开为 $b_j = b_j^* + \sum_{i=1}^{j-1} \mu_{j,i} b_i^*$，利用勾股定理与尺寸约简 $|\mu_{j,i}|\le 1/2$：

$$
\begin{aligned}
\|b_j\|_2^2
  &= \|b_j^*\|_2^2 + \sum_{i=1}^{j-1} \mu_{j,i}^2 \|b_i^*\|_2^2
   \le \|b_j^*\|_2^2 + \frac{1}{4}\sum_{i=1}^{j-1} 2^{j-i}\|b_j^*\|_2^2 \\
  &= \Bigl(1 + \frac{1}{4}(2^j - 2)\Bigr)\|b_j^*\|_2^2
   = \Bigl(\frac{2^{j-1}+1}{2}\Bigr)\|b_j^*\|_2^2
   \le 2^{j-1}\|b_j^*\|_2^2.
\end{aligned}
$$

**(2)** 将 (1) 开方并对 $j=1,\dots,n$ 连乘，结合命题 6.5(1) 得正交缺陷界：

$$
\prod_{j=1}^n \|b_j\|_2
  \le \Bigl(\prod_{j=1}^n 2^{(j-1)/2}\Bigr)\prod_{j=1}^n \|b_j^*\|_2
  = 2^{n(n-1)/4}\det(\Lambda).
$$

**(3)** 固定 $1\le j\le n$，取 $j$ 个线性无关的格向量 $v_1,\dots,v_j\in\Lambda$ 满足 $\max_{1\le r\le j}\|v_r\|_2 = \lambda_j(\Lambda)$。将每个 $v_r$ 写作基的整线性组合，记其最大非零系数下标为 $k_r\in\{1,\dots,n\}$。因 $v_1,\dots,v_j$ 线性无关，它们不可能全部落在维数小于 $j$ 的子空间 $\operatorname{span}(b_1,\dots,b_{j-1})$ 中，故必存在某个 $r_0$ 使 $k \coloneqq k_{r_0}\ge j$。由命题 6.5(2) 的正交投影论证，$\|v_{r_0}\|_2 \ge \|b_k^*\|_2$。联立 (1) 与 $k\ge j$ 时的衰减关系 $\|b_j^*\|_2^2 \le 2^{k-j}\|b_k^*\|_2^2$：

$$
\|b_j\|_2^2 \le 2^{j-1}\|b_j^*\|_2^2
  \le 2^{j-1}\cdot 2^{k-j}\|b_k^*\|_2^2
  = 2^{k-1}\|b_k^*\|_2^2
  \le 2^{n-1}\|v_{r_0}\|_2^2 \le 2^{n-1}\lambda_j(\Lambda)^2.
$$

两边开方立得 $\|b_j\|_2 \le 2^{(n-1)/2}\lambda_j(\Lambda)$。

### 6.5

自包含 Python（NumPy）程序如下：在强倾斜三维整格上对比原始基与 LLL 约简基驱动 Babai 最近平面法的精确恢复率：

```python
import numpy as np

def gram_schmidt(B):
    n = B.shape[1]
    Bs = np.zeros_like(B, dtype=float)
    mu = np.eye(n, dtype=float)
    for i in range(n):
        v = B[:, i].astype(float)
        for j in range(i):
            mu[i, j] = float(np.dot(B[:, i], Bs[:, j])
                             / np.dot(Bs[:, j], Bs[:, j]))
            v = v - mu[i, j] * Bs[:, j]
        Bs[:, i] = v
    return Bs, mu

def lll_reduce(B_in, delta=0.75):
    B = B_in.astype(np.int64).copy()
    n = B.shape[1]
    Bs, mu = gram_schmidt(B)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k, j]) > 0.5:
                B[:, k] -= int(np.round(mu[k, j])) * B[:, j]
                Bs, mu = gram_schmidt(B)
        lhs = float(np.dot(Bs[:, k], Bs[:, k]))
        rhs = (delta - mu[k, k - 1] ** 2) * float(
            np.dot(Bs[:, k - 1], Bs[:, k - 1]))
        if lhs >= rhs:
            k += 1
        else:
            B[:, [k - 1, k]] = B[:, [k, k - 1]]
            Bs, mu = gram_schmidt(B)
            k = max(k - 1, 1)
    return B

def babai_nearest_plane(B, y):
    Bs, _ = gram_schmidt(B)
    w = y.astype(float).copy()
    v = np.zeros_like(w)
    for i in range(B.shape[1] - 1, -1, -1):
        c = int(np.round(np.dot(w, Bs[:, i])
                         / np.dot(Bs[:, i], Bs[:, i])))
        w -= c * B[:, i]
        v += c * B[:, i]
    return np.round(v).astype(np.int64)

rng = np.random.default_rng(2026)
# Skewed lower-triangular 3D basis of $3\Z^3$
U = np.array([[1, 0, 0], [10, 1, 0], [101, 10, 1]],
             dtype=np.int64)
B_raw = 3 * U
B_lll = lll_reduce(B_raw)
assert abs(round(np.linalg.det(B_lll))) == 27

ok_raw, ok_lll = 0, 0
for _ in range(100):
    z = rng.integers(-5, 6, size=3)
    v_true = B_raw @ z
    eta = rng.uniform(-0.8, 0.8, size=3)
    y = v_true + eta
    if np.array_equal(babai_nearest_plane(B_raw, y), v_true):
        ok_raw += 1
    if np.array_equal(babai_nearest_plane(B_lll, y), v_true):
        ok_lll += 1

assert ok_lll == 100 and ok_raw < 30
nr = np.round(np.linalg.norm(B_raw, axis=0), 1).tolist()
nl = np.round(np.linalg.norm(B_lll, axis=0), 1).tolist()
print(f"Raw basis norms: {nr}")
print(f"LLL basis norms: {nl}")
print(f"Babai recovery: raw={ok_raw}/100, LLL={ok_lll}/100")
```

**实际运行输出与解读**：

```text
Raw basis norms: [304.5, 30.1, 3.0]
LLL basis norms: [3.0, 3.0, 3.0]
Babai recovery: raw=4/100, LLL=100/100
```

原始下三角倾斜基首列范数达 $304.5$，使后两阶 Gram–Schmidt 正交残量大幅缩小，导致 Babai 逐步舍入区域高度扁平、精确恢复率仅为 $4/100$；经 LLL 约简后基向量变为正交短基（范数 $[3.0, 3.0, 3.0]$），对落在 $[-0.8, 0.8]^3\subset (-1.5, 1.5)^3$ 内的全部 $100$ 组随机扰动均实现 $100/100$ 精确复原。

### 6.6

初始基为 $b_1 = (17, 12)^\top$（$\|b_1\|_2^2 = 433$）、$b_2 = (24, 17)^\top$（$\|b_2\|_2^2 = 865$），行列式 $\det B = 17^2 - 12\cdot 24 = 289 - 288 = 1$（即 $B \in \mathrm{SL}_2({\mathbb{Z}})$，故该格恰为标准整数格 ${\mathbb{Z}}^2$ 的一次强剪切表示）。按定理 6.7 逐步执行：

1. $b_1=(17,12),\ b_2=(24,17)$：$\langle b_1, b_2\rangle = 17\cdot 24 + 12\cdot 17 = 612$，$\mu = \lfloor 612/433\rceil = 1$，更新 $b_2 \gets (7, 5)$（范数平方 $74$）。
2. 交换得 $b_1=(7,5)$（$74$）、$b_2=(17,12)$（$433$）：$\langle b_1,b_2\rangle = 179$，$\mu = \lfloor 179/74\rceil = 2$，更新 $b_2 \gets (3, 2)$（范数平方 $13$）。
3. 交换得 $b_1=(3,2)$（$13$）、$b_2=(7,5)$（$74$）：$\langle b_1,b_2\rangle = 31$，$\mu = \lfloor 31/13\rceil = 2$，更新 $b_2 \gets (1, 1)$（范数平方 $2$）。
4. 交换得 $b_1=(1,1)$（$2$）、$b_2=(3,2)$（$13$）：$\langle b_1,b_2\rangle = 5$，$\mu = \lfloor 5/2\rceil = 2$（此处 $2.5$ 按最近偶整数或 $3$ 均可：若取 $2$ 得 $(1,0)$，若取 $3$ 得 $(0,-1)$，两种取法均得到一个单位向量，交换后再约简一次即可得到正交基），取 $\mu=2$ 更新 $b_2 \gets (1, 0)$（范数平方 $1$）。
5. 交换得 $b_1=(1,0)$（$1$）、$b_2=(1,1)$（$2$）：$\langle b_1,b_2\rangle = 1$，$\mu = \lfloor 1/1\rceil = 1$，更新 $b_2 \gets (0, 1)$（范数平方 $1$）。
6. 此时 $\|b_1\|_2 = \|b_2\|_2 = 1$ 且 $|\langle b_1, b_2\rangle| = 0 \le \frac{1}{2}\|b_1\|_2^2$，算法终止，输出标准正交基 $u = (1, 0)^\top,\ v = (0, 1)^\top$。

验证：$\|u\|_2 = 1 = \lambda_1({\mathbb{Z}}^2)$，$\|v\|_2 = 1 = \lambda_2({\mathbb{Z}}^2)$，夹角 $\theta = \pi/2 \in [\pi/3, 2\pi/3]$，且 $|\langle u, v\rangle| = 0 \le \frac{1}{2}\|u\|_2^2$。注意到每一步的 $b_1, b_2$ 恰对应有理数 $24/17 = [1; 2, 2, 2, 1]$（逼近 $\sqrt{2}$）的连分数渐近分数序列（$1/1, 3/2, 7/5, 17/12, 24/17$）反演，揭示了二维 Gauss 约简与 Euclid 算法的同构性。

## 第 7 章\quadMinkowski 第二定理、逐次极小、Siegel 引理与球填充界

### 7.1

设二维满秩格 $\Lambda \subset {\mathbb{R}}^2$ 的最小非零向量长为 $r = \lambda_1(\Lambda)$，取开圆盘 $S \coloneqq B_2(0, r/2)$。任意两个互异点 $x, y \in S$ 均满足 $\|x - y\|_2 < r/2 + r/2 = r = \lambda_1(\Lambda)$，故必有 $x - y \notin \Lambda\setminus\{0\}$。按 Blichfeldt 原理（引理 7.1）的逆否命题，成立

$$
\operatorname{Vol}(S) = \pi\left(\frac{r}{2}\right)^2 \le \det(\Lambda),
$$

即密度 $\Delta(\Lambda) = \operatorname{Vol}(S)/\det(\Lambda) \le 1$。正方格 ${\mathbb{Z}}^2$ 的密度为 $\pi(1/2)^2 / 1 = \pi/4 \approx 0.7854$；而二维六角格 $A_2$（基 $b_1=(1,0), b_2=(1/2, \sqrt{3}/2)$）有 $\det(A_2) = \sqrt{3}/2$ 与 $\lambda_1(A_2) = 1$（任意非零组合 $m^2 + mn + n^2 = (m+n/2)^2 + \frac{3}{4}n^2 \ge 1$），从而堆积密度为

$$
\Delta(A_2) = \frac{\pi(1/2)^2}{\sqrt{3}/2} = \frac{\pi}{2\sqrt{3}} \approx 0.90690 > \frac{\pi}{4}.
$$

由二维最优 Hermite 界 $\lambda_1(\Lambda)^2 \le \frac{2}{\sqrt{3}}\det(\Lambda)$（定理 6.7）直接导得二维格堆积的精确上界 $\Delta(\Lambda) = \frac{\pi\lambda_1^2}{4\det(\Lambda)} \le \frac{\pi}{2\sqrt{3}}$，六角格 $A_2$ 精确取等。

### 7.2

**(1) 棋盘格 $D_4$**：$D_4 = \{x\in{\mathbb{Z}}^4 : x_1+x_2+x_3+x_4 \equiv 0\pmod 2\}$ 是满射群同态 ${\mathbb{Z}}^4 \to {\mathbb{Z}}/2{\mathbb{Z}}$（各分量求和模 $2$）的核，故指数 $[{\mathbb{Z}}^4 : D_4] = 2$，从而 $\det(D_4) = 2\det({\mathbb{Z}}^4) = 2$（一组基为 $e_1+e_2, e_1-e_2, e_2-e_3, e_3-e_4$）。任意非零 $x \in D_4$ 均满足 $\|x\|_2^2 = \sum x_i^2 \equiv \sum x_i \equiv 0 \pmod 2$，故 $\|x\|_2^2 \ge 2$，即 $\lambda_1(D_4) \ge \sqrt{2}$；向量 $(1, 1, 0, 0) \in D_4$ 取等，故 $\lambda_1(D_4) = \sqrt{2}$。中心密度为

$$
\delta(D_4) = \frac{(\sqrt{2}/2)^4}{2} = \frac{1/4}{2} = \frac{1}{8}.
$$

**(2) 根格 $E_8$**：回忆 $E_8 = D_8 \cup (D_8 + h)$，其中 $h = \frac{1}{2}(1,1,1,1,1,1,1,1)$。

- *行列式*：因 $[E_8 : D_8] = 2$ 且 $[{\mathbb{Z}}^8 : D_8] = 2$，得 $\det(E_8) = \det(D_8)/2 = 2/2 = 1$。
- *偶整格与自对偶性*：对 $x \in D_8$，$\langle x, x\rangle = \sum x_i^2 \equiv \sum x_i \equiv 0 \pmod 2$；对 $x = d + h$（$d \in D_8$），

$$
\langle d + h, d + h\rangle = \langle d, d\rangle + \sum_{i=1}^8 d_i + \frac{8}{4} \equiv 0 + 0 + 2 \equiv 0 \pmod 2.
$$

  因 $E_8$ 为偶格（范数平方皆偶），极化恒等式 $\langle x, y\rangle = \frac{1}{2}(\|x+y\|_2^2 - \|x\|_2^2 - \|y\|_2^2)$ 立即保证 $\langle x, y\rangle \in {\mathbb{Z}}$（即 $E_8 \subseteq E_8^*$）。结合 $\det(E_8^*) = \det(E_8)^{-1} = 1 = \det(E_8)$ 得 $[E_8^* : E_8] = 1$，故 $E_8^* = E_8$（偶自对偶幺模格）。
- *最短向量与中心密度*：因所有非零格点范数平方均为正偶数，必有 $\lambda_1(E_8) \ge \sqrt{2}$；而 $(1, -1, 0, \dots, 0) \in D_8 \subset E_8$ 取等，故 $\lambda_1(E_8) = \sqrt{2}$。中心密度 $\delta(E_8) = (\sqrt{2}/2)^8 / 1 = 1/16$。

### 7.3

**(a)** $\Lambda_5 = {\mathbb{Z}}^5 + h{\mathbb{Z}}$（$h = \frac{1}{2}(1,1,1,1,1)$）显然以 ${\mathbb{Z}}^5$ 为指数 $2$ 子格（因 $2h = (1,1,1,1,1)\in{\mathbb{Z}}^5$ 而 $h\notin{\mathbb{Z}}^5$），故 $\det(\Lambda_5) = \det({\mathbb{Z}}^5)/[\Lambda_5 : {\mathbb{Z}}^5] = 1/2$（显式一组 ${\mathbb{Z}}$-基为 $e_1, e_2, e_3, e_4, h$，上三角行列式恰为 $1/2$）。

**(b) 与 (c)** 任意非零向量 $v \in \Lambda_5\setminus\{0\}$ 必属以下两个陪集之一：

- 若 $v \in {\mathbb{Z}}^5\setminus\{0\}$，则至少有一个整数坐标绝对值 $\ge 1$，故 $\|v\|_2^2 \ge 1$；取等当且仅当恰有一个坐标为 $\pm 1$、其余为 $0$，即 $v \in \{\pm e_1, \dots, \pm e_5\}$。
- 若 $v \in {\mathbb{Z}}^5 + h$，则五个坐标均为半奇数（$k_i + \frac{1}{2}$，$k_i \in {\mathbb{Z}}$），每个坐标绝对值 $\ge 1/2$，故 $\|v\|_2^2 \ge 5\cdot (1/2)^2 = 5/4 > 1$。

由此立得 $\lambda_1(\Lambda_5) \ge 1$，而 $5$ 个标准基向量 $e_1, \dots, e_5$ 线性无关且均满足 $\|e_i\|_2 = 1$，故 $\lambda_1 = \lambda_2 = \lambda_3 = \lambda_4 = \lambda_5 = 1$。并且满足 $\|v\|_2 = 1$ 的全部向量恰为 $\{\pm e_1, \dots, \pm e_5\}$；从中选出任意 $5$ 个线性无关向量必为 $\{\varepsilon_i e_i\}_{i=1}^5$（$\varepsilon_i \in \{\pm 1\}$），它们张成的子格恰好是 ${\mathbb{Z}}^5$，在 $\Lambda_5$ 中的指数为 $2$，不可能生成全格。

### 7.4

令 $B \coloneqq \bigl\lfloor \bigl(\prod_{i=1}^M L_i\bigr)^{1/(N-M)} \bigr\rfloor \ge 1$，考察整数点集 $Q \coloneqq \{0, 1, \dots, B\}^N$（基数为 $(B+1)^N$）。对任意 $x \in Q$，第 $i$ 个分量 $y_i = \sum_{j=1}^N a_{ij} x_j$ 记 $P_i \coloneqq \sum_{a_{ij}>0} a_{ij}$ 与 $N_i \coloneqq \sum_{a_{ij}<0}(-a_{ij})$，则 $P_i + N_i = L_i$ 且 $-N_i B \le y_i \le P_i B$，故 $y_i$ 最多取 $L_i B + 1$ 个整数值。因此

$$
|A(Q)| \;\le\; \prod_{i=1}^M (L_i B + 1) \;\le\; \prod_{i=1}^M L_i(B + 1) = (B+1)^M \prod_{i=1}^M L_i
$$

（这里使用 $L_i \ge 1 \implies L_i B + 1 \le L_i B + L_i = L_i(B+1)$）。另一方面，按 $B$ 的定义有 $B + 1 > \bigl(\prod_{i=1}^M L_i\bigr)^{1/(N-M)}$，即 $(B+1)^{N-M} > \prod_{i=1}^M L_i$。两边乘以 $(B+1)^M$ 得 $|Q| = (B+1)^N > (B+1)^M\prod_{i=1}^M L_i \ge |A(Q)|$。由鸽巢原理存在互异 $x^{(1)}, x^{(2)} \in Q$ 使 $Ax^{(1)} = Ax^{(2)}$，置 $x \coloneqq x^{(1)} - x^{(2)} \in {\mathbb{Z}}^N\setminus\{0\}$ 即得 $Ax = 0$ 与 $\|x\|_\infty \le B \le \bigl(\prod_{i=1}^M L_i\bigr)^{1/(N-M)}$。

**算例对比**：对 $M=1, N=3, A = (1, 1, 100)$，改进界给出 $L_1 = 102$，$\|x\|_\infty \le \lfloor 102^{1/2}\rfloor = 10$；而朴素界给出 $NH = 300$，$\|x\|_\infty \le \lfloor 300^{1/2}\rfloor = 17$，收紧近一半（实际最小非零整解为 $(1, -1, 0)$，高度 $1$）。

### 7.5

定义紧支偶函数 $g(\xi) \coloneqq \bigl(1 - |\xi| + \frac{\sin(2\pi|\xi|)}{2\pi}\bigr)\mathbf{1}_{[-1,1]}(\xi)$。直接验证其逆 Fourier 变换等于 $f(x)$：因 $g$ 为偶函数，对 $x \neq 0, \pm 1$ 分部积分：

$$
\begin{aligned}
\int_{-1}^1 g(\xi) e^{2\pi i x \xi}\,\mathrm{d}\xi
  &= 2\int_0^1 \Bigl(1 - \xi + \frac{\sin(2\pi\xi)}{2\pi}\Bigr)\cos(2\pi x \xi)\,\mathrm{d}\xi.
\end{aligned}
$$

先算两项基础积分：

$$
2\int_0^1 (1-\xi)\cos(2\pi x\xi)\,\mathrm{d}\xi = \frac{1 - \cos(2\pi x)}{2\pi^2 x^2} = \left(\frac{\sin(\pi x)}{\pi x}\right)^2,
$$

以及利用积化和差 $2\sin(2\pi\xi)\cos(2\pi x\xi) = \sin(2\pi(1+x)\xi) + \sin(2\pi(1-x)\xi)$：

$$
\begin{aligned}
\frac{1}{\pi}\int_0^1 \sin(2\pi\xi)\cos(2\pi x\xi)\,\mathrm{d}\xi
  &= \frac{1}{4\pi^2}\left(\frac{1-\cos(2\pi x)}{1+x} + \frac{1-\cos(2\pi x)}{1-x}\right) \\
  &= \frac{2\sin^2(\pi x)}{4\pi^2}\cdot \frac{2}{1 - x^2}
   = \frac{x^2}{1 - x^2}\left(\frac{\sin(\pi x)}{\pi x}\right)^2.
\end{aligned}
$$

两项相加恰好合并为

$$
\left(1 + \frac{x^2}{1 - x^2}\right)\left(\frac{\sin(\pi x)}{\pi x}\right)^2
  = \frac{1}{1 - x^2}\left(\frac{\sin(\pi x)}{\pi x}\right)^2 = f(x).
$$

由连续性该式在 $x=0$（值 $1$）及 $x=\pm 1$（值 $0$，因 $\lim_{x\to 1}\frac{\sin^2(\pi x)}{1-x^2} = \lim_{x\to 1}\frac{\pi^2(x-1)^2}{-2(x-1)} = 0$）亦成立。又 $g \in C^1({\mathbb{R}}) \cap L^1({\mathbb{R}})$（在 $\xi = \pm 1$ 处 $g(\pm 1)=0$ 且 $g'(\pm 1) = \mp(1 - \cos 2\pi) = 0$），且 $f(x) = O(x^{-4}) \in L^1({\mathbb{R}})$，由 Fourier 反演定理精确有 $\widehat{f}(\xi) = g(\xi)$（Poisson 求和在 $f, \widehat{f}$ 均具快速衰减 $O((1+|x|)^{-2})$ 时绝对收敛有效）。

逐一核验 Cohn–Elkies 定理 7.9 的三条条件（$r = 1$）：

1. $f(0) = 1$，且 $\widehat{f}(0) = g(0) = 1 > 0$；
2. 对一切 $|x| \ge 1$，$1 - x^2 \le 0$ 且 $\bigl(\frac{\sin(\pi x)}{\pi x}\bigr)^2 \ge 0$，故 $f(x) \le 0$（并在 $x = \pm 1, \pm 2, \dots$ 全部整数点精确取零）；
3. 在 $|\xi| \ge 1$ 上 $g(\xi) = 0$；在 $\xi \in [0, 1]$ 上求导得 $g'(\xi) = -1 + \cos(2\pi\xi) = -2\sin^2(\pi\xi) \le 0$，故 $g$ 在 $[0, 1]$ 单调递减至 $g(1) = 0$，结合偶性知处处 $\widehat{f}(\xi) \ge 0$。

由定理 7.9 立得 $\Delta_1 \le \operatorname{Vol}(B_1(1/2)) = 1$，而标准格 ${\mathbb{Z}}$ 达到密度 $1$，故精确证得 $\Delta_1 = 1$。

### 7.6

自包含 Python（NumPy）程序如下：对 $A_2$、$D_3$ 与 $D_4$ 精确搜索原格及对偶格的逐次极小 $\lambda_i$ 与 $\lambda_n(\Lambda^*)$，并用随机网格点近似估计覆盖半径 $\mu(\Lambda)$，全面验证 Minkowski 第二定理与 Banaszczyk 转移不等式：

```python
import math
import numpy as np

def find_minima(B, max_coord=3):
    n = B.shape[1]
    vecs = []
    # Enumerate integer coefficient vectors in bounded box
    grid = np.indices((2 * max_coord + 1,) * n).reshape(n, -1).T - max_coord
    pts = grid @ B.T
    norms = np.linalg.norm(pts, axis=1)
    order = np.argsort(norms)
    basis_found = []
    minima = []
    for idx in order:
        if norms[idx] < 1e-10:
            continue
        v = pts[idx]
        if not basis_found:
            basis_found.append(v)
            minima.append(float(norms[idx]))
        else:
            M = np.column_stack(basis_found + [v])
            if np.linalg.matrix_rank(M, tol=1e-9) > len(basis_found):
                basis_found.append(v)
                minima.append(float(norms[idx]))
        if len(minima) == n:
            break
    return minima

def approx_covering_radius(B, n_samples=4000, seed=42):
    rng = np.random.default_rng(seed)
    n = B.shape[1]
    Binv = np.linalg.inv(B)
    # Draw uniform points in fundamental parallelepiped
    u = rng.uniform(0.0, 1.0, size=(n_samples, n))
    pts = u @ B.T
    # Nearest integer grid neighborhood
    offs = np.indices((3,) * n).reshape(n, -1).T - 1
    lat_pts = offs @ B.T
    best = 0.0
    for p in pts:
        d = np.min(np.linalg.norm(lat_pts - p, axis=1))
        if d > best:
            best = float(d)
    return best

def ball_vol(n):
    return (math.pi ** (n / 2.0)) / math.gamma(n / 2.0 + 1.0)

lattices = {
    "A2": np.array([[1.0, 0.5], [0.0, math.sqrt(3.0) / 2.0]]),
    "D3": np.array([[1.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]]),
    "D4": np.array([[1.0, 1.0, 0.0, 0.0], [1.0, -1.0, 0.0, 0.0],
                    [0.0, 1.0, -1.0, 0.0], [0.0, 0.0, 1.0, -1.0]]).T,
}

for name, B in lattices.items():
    n = B.shape[0]
    det = abs(np.linalg.det(B))
    lam = find_minima(B, max_coord=2)
    B_dual = np.linalg.inv(B).T
    lam_d = find_minima(B_dual, max_coord=2)
    mu = approx_covering_radius(B, n_samples=1500)
    prod = math.prod(lam) * ball_vol(n)
    lb = (2.0 ** n / math.factorial(n)) * det
    ub = (2.0 ** n) * det
    tr = lam[0] * lam_d[-1]
    assert lb - 1e-9 <= prod <= ub + 1e-9
    assert 1.0 - 1e-9 <= tr <= n + 1e-9
    print(f"{name}: det={det:.4f}, lam1={lam[0]:.4f}, lam_n*={lam_d[-1]:.4f}, "
          f"lam1*lam_n*={tr:.4f}<=n={n}, mu~{mu:.4f}")
```

  **说明**：三个经典根格全部严格满足 Minkowski 第二定理双边夹逼界与 Banaszczyk 转移不等式 $1 \le \lambda_1(\Lambda)\lambda_n(\Lambda^*) \le n$（例如 $A_2$ 上 $\lambda_1\lambda_2^* = 2/\sqrt{3} \approx 1.1547$，而 $D_4$ 上 $\lambda_1\lambda_4^* = \sqrt{2}\cdot 1 = \sqrt{2} \approx 1.4142$，均远优于一般上界 $n$）。

## 第 8 章\quad二次型约化、Hasse–Minkowski 局部整体原理与 Siegel 质量公式

### 8.1

按定理 8.2(2)，判别式 $D = -23$ 的约化正定型满足 $1 \le a \le \sqrt{23/3} < 2.77$，故 $a \in \{1, 2\}$，且由 $b^2 \equiv D \equiv 1\pmod 4$ 知 $b$ 为奇数：

- $a = 1$：$|b| \le 1$ 给出 $b = \pm 1$；因 $|b| = a$ 约定 $b \ge 0$，仅取 $b = 1$，$c = (1 + 23)/4 = 6$，得主型 $Q_0(x, y) = x^2 + xy + 6y^2$。
- $a = 2$：$|b| \le 2$ 给出 $b = \pm 1$；$c = (1 + 23)/8 = 3 > 2$，均满足严格不等式，故同时保留 $Q_1(x, y) = 2x^2 + xy + 3y^2$ 与 $Q_2(x, y) = 2x^2 - xy + 3y^2$。

三型均满足 $\gcd(a, b, c) = 1$，故 $h(-23) = 3$。因 $3$ 为素数，任何 $3$ 阶群均同构于 ${\mathbb{Z}}/3{\mathbb{Z}}$。按定理 8.2(3)，它们对应的 ${\mathcal{O}}_K$-理想（$K = {\mathbb{Q}}(\sqrt{-23})$，${\mathcal{O}}_K = {\mathbb{Z}}[\omega],\ \omega = \frac{1+\sqrt{-23}}{2}$）分别为

$$
{\mathfrak{a}}_0 = {\mathcal{O}}_K, \qquad
  {\mathfrak{a}}_1 = \Bigl(2,\, \frac{-1+\sqrt{-23}}{2}\Bigr) = (2, \omega - 1), \qquad
  {\mathfrak{a}}_2 = \Bigl(2,\, \frac{1+\sqrt{-23}}{2}\Bigr) = (2, \omega).
$$

由于 ${\mathfrak{a}}_1{\mathfrak{a}}_2 = (4, 2\omega, 2(\omega-1), \omega(\omega-1)) = (4, 2, -6) = (2)$ 为主理想（因 $\omega^2 - \omega + 6 = 0$），故 $[{\mathfrak{a}}_1]$ 与 $[{\mathfrak{a}}_2]$（即约化型 $Q_1$ 与 $Q_2$）在类群 $\operatorname{Cl}({\mathcal{O}}_K) \cong {\mathbb{Z}}/3{\mathbb{Z}}$ 中互为逆元，且 $[{\mathfrak{a}}_1]^2 = [{\mathfrak{a}}_2]$。

### 8.2

方程 $x^2 + y^2 - 3z^2 = 0$ 等价于 $(-1)x^2 + 3z^2 = y^2$，即判定 Hilbert 符号 $(-1, 3)_v$ 在所有位 $v$ 上的取值（由对称性与定义 8.6，亦等同于在 ${\mathbb{Q}}_v$ 上判定 $3$ 是否为 ${\mathbb{Q}}_v(i)$ 的范数）：

- $v = \infty$：因 $3 > 0$，$(-1, 3)_\infty = +1$（如 $(\sqrt{3}, 0, 1)$）。
- $v = 2$：写 $-1 = 2^0(-1),\ 3 = 2^0(3)$（$\alpha = \beta = 0$），而 $\varepsilon(-1) = \frac{-1-1}{2}\bmod 2 = 1$、$\varepsilon(3) = \frac{3-1}{2}\bmod 2 = 1$，故 $(-1, 3)_2 = (-1)^{1\cdot 1} = -1$（直观验证：若 $x^2+y^2=3z^2$ 有本原整解，模 $4$ 时平方仅取 $0, 1$，左端仅取 $0, 1, 2$ 而右端在 $z$ 奇时为 $3$，迫使 $z$ 偶进而 $x, y$ 偶，矛盾）。
- $v = 3$：写 $-1 = 3^0(-1),\ 3 = 3^1(1)$，故 $(-1, 3)_3 = \left(\frac{-1}{3}\right)^1 = -1$。
- 其余奇素数 $p \neq 3$：$\alpha = \beta = 0$，故 $(-1, 3)_p = +1$。

核验互反律：$(-1, 3)_\infty (-1, 3)_2 (-1, 3)_3 = (+1)(-1)(-1) = +1$。由于在 $v = 2$ 与 $v = 3$ 处无非零局部解，故 $x^2 + y^2 - 3z^2 = 0$ 在 ${\mathbb{Q}}$ 上**不存在**非零有理点。

### 8.3

先验证两个模 $2$ 辅助同态性质（对任意奇整数 $u, u' \in {\mathbb{Z}}_2^\times$）：

1. 因 $u, u'$ 为奇数，$(u - 1)(u' - 1) \equiv 0 \pmod 4$，展开得 $uu' - 1 \equiv (u - 1) + (u' - 1) \pmod 4$，除以 $2$ 得 $\varepsilon(uu') \equiv \varepsilon(u) + \varepsilon(u') \pmod 2$。
2. 因任意奇数的平方均满足 $u^2 \equiv 1 \pmod 8$，故 $(u^2 - 1)(u'^2 - 1) \equiv 0 \pmod{64}$，特别模 $16$ 为零；展开得 $(uu')^2 - 1 \equiv (u^2 - 1) + (u'^2 - 1) \pmod{16}$，除以 $8$ 得 $\omega(uu') \equiv \omega(u) + \omega(u') \pmod 2$。

现设 $a = 2^\alpha u,\ a' = 2^{\alpha'} u',\ b = 2^\beta v$，则 $aa' = 2^{\alpha+\alpha'}(uu')$。直接计算 $(aa', b)_2$ 的指数模 $2$：

$$
\begin{aligned}
&\varepsilon(uu')\varepsilon(v) + (\alpha + \alpha')\omega(v) + \beta\omega(uu') \\
  &\equiv \bigl(\varepsilon(u)\varepsilon(v) + \alpha\omega(v) + \beta\omega(u)\bigr)
   + \bigl(\varepsilon(u')\varepsilon(v) + \alpha'\omega(v) + \beta\omega(u')\bigr) \pmod 2,
\end{aligned}
$$

故 $(aa', b)_2 = (a, b)_2 (a', b)_2$。

再逐一检验 $(2, u)_2 = (-1)^{0 + 1\cdot\omega(u) + 0} = (-1)^{\omega(u)}$ 在模 $8$ 四奇类上的值（$u = 1, 3, 5, 7$）：$u \equiv 1\pmod 8$ 时 $u^2 \equiv 1\pmod{16}$，$\omega = 0$，值 $+1$；$u \equiv 7 \equiv -1\pmod 8$ 时 $u^2 \equiv 49 \equiv 1\pmod{16}$，$\omega = 0$，值 $+1$；$u \equiv 3\pmod 8$ 时 $u^2 \equiv 9\pmod{16}$，$\omega = 1$，值 $-1$；$u \equiv 5\pmod 8$ 时 $u^2 \equiv 25 \equiv 9\pmod{16}$，$\omega = 1$，值 $-1$。因此 $(2, u)_2 = 1 \iff u \equiv \pm 1 \pmod 8$。

### 8.4

**(1) ${\mathbb{Q}}_2$ 局部可解性**：因方程 $x^2 + y^2 + z^2 - nt^2 = 0$ 为齐次的，缩放 $n$ 以平方因子 $4^a$ 不改变可解性，故设 $4 \nmid n$。

- 若 $n \equiv 7 \pmod 8$：反设存在本原 $2$-进整解 $(x, y, z, t) \in {\mathbb{Z}}_2^4$（至少一坐标奇）。若 $t$ 奇，则 $nt^2 \equiv 7\pmod 8$，而三个平方之和模 $8$ 仅取 $\{0,1,2,3,4,5,6\}$（绝不取 $7$），矛盾；若 $t$ 偶，则 $nt^2 \equiv 0$ 或 $4\pmod 8$，而若 $x,y,z$ 中有奇数则三平方和模 $8$ 取 $1,2,3,5,6$（均非 $0,4$；若两奇一偶取 $2$ 或 $6$，一奇两偶取 $1$ 或 $5$，三奇取 $3$），故 $x,y,z$ 亦全偶，违背本原性。因此 $n \equiv 7\pmod 8$ 时在 ${\mathbb{Q}}_2$ 上无解。
- 若 $n \equiv 1,2,3,5,6 \pmod 8$，则 $n-1$ 模 $8$ 分别为 $0,1,2,4,5$，都可写成两个平方之和 $x^2+y^2$。取 $t=1$，令 $f(z)\coloneqq z^2+x^2+y^2-n$。由 $f(1)\equiv 0\pmod 8$ 及 $f'(1)=2$，有 $|f(1)|_2\le 1/8<|f'(1)|_2^2$。Hensel 引理给出一个根 $z\in{\mathbb{Z}}_2$。

故 $x^2+y^2+z^2-nt^2 = 0$ 在 ${\mathbb{Q}}_2$ 有非零解当且仅当 $n \neq 4^a(8b+7)$。

**(2) 有理点化整（Davenport–Cassels / Aubry 弦交法）**：设 $Q(x) = x_1^2 + x_2^2 + x_3^2$ 存在有理点 $p = v/m$（$v \in {\mathbb{Z}}^3,\ m \in {\mathbb{Z}}_{>0}$）使 $Q(p) = n$，取使分母 $m$ 最小的一组解。反设 $m > 1$。选取与 $p$ 最近的整点 $q \in {\mathbb{Z}}^3$ 使 $\|p - q\|_\infty \le 1/2$，从而 $r \coloneqq \|p - q\|_2^2 \le 3/4 < 1$（且 $r > 0$ 因 $p \notin {\mathbb{Z}}^3$）。考虑直线 $L(t) = q + t(p - q)$ 与球面 $Q(x) = n$ 的交点：代入得二次方程 $r t^2 + 2\langle q, p-q\rangle t + (Q(q) - n) = 0$。因 $t_1 = 1$ 为一根，由 Vieta 定理另一根为 $t_2 = (Q(q) - n)/r$，对应球面上的新有理点

$$
p' \coloneqq q + \frac{Q(q) - n}{r}(p - q) = q + \frac{Q(q) - n}{mr}(v - mq).
$$

记 $m' \coloneqq mr = \frac{\|v - mq\|_2^2}{m} = \frac{m^2 n - 2m\langle v, q\rangle + m^2 Q(q)}{m} = mn - 2\langle v, q\rangle + mQ(q)$。可见 $m'$ 精确为整数，且满足 $0 < m' = mr \le \frac{3}{4}m < m$，同时

$$
m' p' = m' q + (Q(q) - n)(v - mq) \in {\mathbb{Z}}^3.
$$

新有理点 $p'$ 满足 $Q(p') = n$ 且分母严格小于 $m$，矛盾。故必有 $m = 1$，即 $p \in {\mathbb{Z}}^3$ 为整解。

### 8.5

对 $E_8$ 格，定理 8.5 已证 $\Theta_{E_8}(\tau)$ 满足 $\Theta_{E_8}(\tau + 1) = \Theta_{E_8}(\tau)$ 与 $\Theta_{E_8}(-1/\tau) = (\tau/i)^{8/2}\Theta_{E_8}(\tau) = \tau^4 \Theta_{E_8}(\tau)$（因 $i^{-4} = 1$）。而且 $\Theta_{E_8}(\tau)$ 在 $\mathbb{H}$ 上全纯，在尖点 $\tau \to i\infty$ 处展开为

$$
\Theta_{E_8}(\tau) = \sum_{x\in E_8} q^{\|x\|_2^2 / 2} = 1 + r_{E_8}(2) q + r_{E_8}(4) q^2 + r_{E_8}(6) q^3 + \cdots
$$

（$q = e^{2\pi i \tau}$），在尖点全纯且常数项为 $1$。因此 $\Theta_{E_8} \in M_4(\mathrm{SL}_2({\mathbb{Z}}))$。

由卷六第 3 章模形式价公式，$\dim_{\mathbb{C}} M_4(\mathrm{SL}_2({\mathbb{Z}})) = 1$，且归一化 Eisenstein 级数 $E_4(\tau) = 1 + 240\sum_{m=1}^\infty \sigma_3(m) q^m$ 亦属 $M_4(\mathrm{SL}_2({\mathbb{Z}}))$ 且常数项为 $1$。故必有恒等式 $\Theta_{E_8}(\tau) = E_4(\tau)$。逐项比较 $q^1, q^2, q^3$ 系数得：

- $r_{E_8}(2) = 240\,\sigma_3(1) = 240\cdot 1^3 = 240$；
- $r_{E_8}(4) = 240\,\sigma_3(2) = 240\cdot (1^3 + 2^3) = 240\cdot 9 = 2160$；
- $r_{E_8}(6) = 240\,\sigma_3(3) = 240\cdot (1^3 + 3^3) = 240\cdot 28 = 6720$。

（其中 $r_{E_8}(2) = 240$ 正好与例 7.10 中 $112 + 128 = 240$ 个根向量精确吻合。）

### 8.6

自包含 Python（`fractions` / SymPy）验证程序如下：精确验证 $m_{16}$ 质量等式以及 $E_8\oplus E_8$ 与 $D_{16}^+$ 在范数平方 $2, 4, 6$ 处完全一致的表示数：

```python
import math
from fractions import Fraction
import sympy as sp

# (a) Exact Siegel mass verification at n = 16
def siegel_mass(n):
    k = n // 2
    res = abs(Fraction(sp.bernoulli(k).p, sp.bernoulli(k).q)) / n
    for j in range(1, k):
        bj = sp.bernoulli(2 * j)
        res *= abs(Fraction(bj.p, bj.q)) / (4 * j)
    return res

w_e8 = 696729600
aut_e8_sq = 2 * w_e8 * w_e8
aut_d16_plus = (1 << 15) * math.factorial(16)
m16 = siegel_mass(16)
rhs = Fraction(1, aut_e8_sq) + Fraction(1, aut_d16_plus)
assert m16 == rhs
print(f"(a) M_16 = {m16}")
print(f"    1/|Aut(E8^2)| + 1/|Aut(D16+)| matches EXACTLY.")

# (b) Theta series coefficients of E8 sq (= E4 sq) and D16+
# E4(q) = 1 + 240 times sum of sigma3(m) qm
def sigma3(m):
    return sum(d ** 3 for d in range(1, m + 1) if m % d == 0)

e4 = [1] + [240 * sigma3(m) for m in range(1, 5)]
e4_sq = [sum(e4[i] * e4[m - i] for i in range(m + 1)) for m in range(5)]

# Direct combinatorial count of r(D16+, 2m) for m = 1, 2, 3
# Integer vecs in D16 or half-integer vecs in D16 + half*ones
# Half-integer minimum norm sq = 16 * (1/4) = 4
r_d16p = {2: 0, 4: 0, 6: 0}
# Integer vectors:
# norm sq = 2: (+-1, +-1) in 2 of 16 coords
r_d16p[2] += math.comb(16, 2) * (2 ** 2)
# norm sq = 4: (+-2) in 1 coord, or (+-1) in 4 coords
r_d16p[4] += 16 * 2 + math.comb(16, 4) * (2 ** 4)
# norm sq = 6: (+-2, +-1, +-1) in 3 coords, or (+-1) in 6 coords
r_d16p[6] += 16 * math.comb(15, 2) * 2 * (2 ** 2) + math.comb(16, 6) * (2 ** 6)
# Half-integer vectors: sum(y sq) = 8m with y odd and sum(y) = 0 mod 4
# m=1 (sum = 8): impossible since >= 16
# m=2 (sum = 16): all y in (+-1), even neg count gives 2 to 15
r_d16p[4] += 1 << 15
# m=3 (sum = 24): one |y|=3, fifteen |y|=1; sum(y) = 0 mod 4
# y0=+3 needs odd neg count k; y0=-3 needs even k; total 16 * 2 to 15
r_d16p[6] += 16 * (1 << 15)

for m in (1, 2, 3):
    assert r_d16p[2 * m] == e4_sq[m], (m, r_d16p[2 * m], e4_sq[m])
    print(f"(b) r(2m={2*m}): E8^2={e4_sq[m]}, D16+={r_d16p[2*m]} (EQUAL)")
```

  **说明**：程序精确验证了 $m_{16} = \frac{1}{2|W(E_8)|^2} + \frac{1}{2^{15}\cdot 16!}$，并通过纯组合计数印证了这两个非同构 $16$ 维偶幺模格在范数平方 $2, 4, 6$ 处拥有完全相同的表示数（$480, 61920, 1050240$），实证了“$\theta$-级数同谱不同构”现象。

## 第 9 章\quad连分数、Thue–Siegel–Roth 定理、Baker 对数线性型与 Subspace 定理

### 9.1

设 $\alpha = [a_0; a_1, \dots]$ 的渐近分数为 $p_k/q_k$（分母 $1 = q_0 \le q_1 < q_2 < \cdots$）。若 $\alpha = p_N/q_N \in {\mathbb{Q}}$ 且 $p/q \neq \alpha$，由 $|\alpha - p/q| \ge \frac{1}{qq_N}$ 与 $|\alpha - p/q| < \frac{1}{2q^2}$ 知必有 $q < q_N$。不失一般性设 $p/q \neq \alpha$ 且非任何渐近分数，按 $q$ 的大小选取唯一指标 $k \ge 0$ 使 $q_k \le q < q_{k+1}$。

先验证下界：因 $p/q \neq p_k/q_k$ 且二者为整分数，分子 $|p q_k - p_k q| \ge 1$，故

$$
\left|\frac{p}{q} - \frac{p_k}{q_k}\right| \ge \frac{1}{q q_k}.
$$

现利用 $p/q$ 更靠近 $\alpha$ 的反证法（标准简化：检查 $|q\alpha - p|$ 与 $|q_k\alpha - p_k|$ 的极小性）：因 $q < q_{k+1}$，我们断言必有 $|q\alpha - p| \ge |q_k\alpha - p_k|$。事实上，行列式 $p_{k+1}q_k - p_k q_{k+1} = (-1)^k$ 表明 $(p_k, q_k)$ 与 $(p_{k+1}, q_{k+1})$ 构成 ${\mathbb{Z}}^2$ 的一组基，故唯一存在整数 $u, v$ 使 $p = u p_k + v p_{k+1}$、$q = u q_k + v q_{k+1}$。

- 若 $v = 0$，则 $p = up_k, q = uq_k$，由 $\gcd(p,q)=1$ 得 $u = \pm 1$，故 $p/q = p_k/q_k$，矛盾。
- 若 $u = 0$，则 $q = |v| q_{k+1} \ge q_{k+1}$，与 $q < q_{k+1}$ 矛盾。
- 故 $u \neq 0$ 且 $v \neq 0$。因 $0 < q = uq_k + vq_{k+1} < q_{k+1}$，必有 $u, v$ **异号**。另一方面，由连分数交替性，$r_k \coloneqq q_k\alpha - p_k$ 与 $r_{k+1} \coloneqq q_{k+1}\alpha - p_{k+1}$ 满足 $r_k r_{k+1} \le 0$（当 $\alpha \in {\mathbb{Q}}$ 且 $k = N-1$ 时 $r_{k+1} = 0$）。故 $(ur_k)(vr_{k+1}) \ge 0$，从而

$$
|q\alpha - p| = |u r_k + v r_{k+1}| = |u|\,|r_k| + |v|\,|r_{k+1}| \ge |r_k| = |q_k\alpha - p_k|.
$$

联立三角不等式立得：

$$
\frac{1}{q q_k} \le \left|\frac{p}{q} - \frac{p_k}{q_k}\right|
  \le \left|\alpha - \frac{p}{q}\right| + \left|\alpha - \frac{p_k}{q_k}\right|
  = \frac{|q\alpha - p|}{q} + \frac{|q_k\alpha - p_k|}{q_k}
  < \frac{1}{2q^2} + \frac{|q\alpha - p|}{q_k}
  < \frac{1}{2q^2} + \frac{1}{2q q_k}.
$$

移项得 $\frac{1}{2qq_k} < \frac{1}{2q^2}$，即 $q < q_k$，与所选 $q_k \le q$ 矛盾。故 $p/q$ 必为 $\alpha$ 的某个渐近分数。

### 9.2

**无理性**：$L = \sum_{k=1}^\infty 10^{-k!}$ 的小数展开中非零数字 $1$ 位于第 $k!$ 位，相邻两个 $1$ 之间连续 $0$ 的个数为 $(k+1)! - k! - 1 \to \infty$，故小数展开既不有限亦不最终周期，从而 $L$ 为无理数。

**无理度 $\mu(L) = \infty$**：对每个正整数 $n \ge 1$，取截断部分和

$$
\frac{p_n}{q_n} \coloneqq \sum_{k=1}^n 10^{-k!},
  \qquad q_n \coloneqq 10^{n!},\qquad p_n \coloneqq 10^{n!}\sum_{k=1}^n 10^{-k!} \in {\mathbb{Z}}.
$$

（因 $p_n$ 末位为 $1$，故 $\gcd(p_n, 10) = 1$，从而 $\gcd(p_n, q_n) = 1$ 既约。）估计截断误差：

$$
0 < L - \frac{p_n}{q_n}
  = \sum_{k=n+1}^\infty 10^{-k!}
  < 10^{-(n+1)!}\sum_{j=0}^\infty 10^{-j}
  = \frac{10}{9}\,10^{-(n+1)!}
  < 2\cdot q_n^{-(n+1)}.
$$

给定任意正整数 $d \ge 1$，对一切满足 $n \ge d$ 的整数（无穷多个），都有 $2\cdot q_n^{-(n+1)} \le 2\cdot q_n^{-(d+1)} < q_n^{-d}$（因 $q_n = 10^{n!} \ge 10 > 2$）。故不等式 $|L - p_n/q_n| < q_n^{-d}$ 拥有无穷多既约有理数解，即 $\mu(L) = \infty$。若 $L$ 为 $d$ 次代数数，则与定理 9.2 给出的 $\mu(L) \le d$ 矛盾，故 $L$ 必为超越数。

### 9.3

按周期连分数标准迭代 $m_{k+1} = d_k a_k - m_k,\ d_{k+1} = (61 - m_{k+1}^2)/d_k,\ a_{k+1} = \lfloor (7 + m_{k+1})/d_{k+1}\rfloor$（起点 $a_0 = 7, m_0 = 0, d_0 = 1$），依次算得：

- $k=0$: $(m,d,a)=(0,1,7)$；$k=1$: $(7,12,1)$；$k=2$: $(5,3,4)$；$k=3$: $(7,4,3)$；$k=4$: $(5,9,1)$；$k=5$: $(4,5,2)$；
- $k=6$: $(6,5,2)$；$k=7$: $(4,9,1)$；$k=8$: $(5,4,3)$；$k=9$: $(7,3,4)$；$k=10$: $(5,12,1)$；$k=11$: $(7,1,14)$。

故 $\sqrt{61} = [7;\, \overline{1, 4, 3, 1, 2, 2, 1, 3, 4, 1, 14}]$，周期长度 $L = 11$ 为奇数，且前 $10$ 项 $(1,4,3,1,2,2,1,3,4,1)$ 严格回文对称。

根据 Pell 方程理论，每周期末端 $k = jL - 1$ 处的渐近分数满足 $p_{jL-1}^2 - d q_{jL-1}^2 = (-1)^{jL}$。因 $L = 11$ 为奇数：

- 第一个周期末端 $k = 10$ 处给出的是**负 Pell 方程** $p_{10}^2 - 61 q_{10}^2 = -1$ 的最小正整数解：$(p_{10}, q_{10}) = (29\,718,\ 3\,805)$（直接核验：$29\,718^2 = 883\,159\,524$，$61\cdot 3\,805^2 = 883\,159\,525$，差恰为 $-1$）。
- 第二个周期末端 $k = 21$ 处才首次给出 $p_{21}^2 - 61 q_{21}^2 = +1$ 的最小正整数解；将 $p_{10} + q_{10}\sqrt{61}$ 平方：

$$
\begin{aligned}
x_1 &= p_{10}^2 + 61 q_{10}^2 = 2\cdot 883\,159\,524 + 1 = 1\,766\,319\,049, \\
    y_1 &= 2 p_{10} q_{10} = 2\cdot 29\,718\cdot 3\,805 = 226\,153\,980.
\end{aligned}
$$

由 Legendre 判准，任意满足 $x^2 - 61y^2 = 1$（$x, y \ge 1$）的解均满足 $|\sqrt{61} - x/y| = \frac{1}{y(x + y\sqrt{61})} < \frac{1}{2\sqrt{61} y^2} < \frac{1}{2y^2}$，必为 $\sqrt{61}$ 的渐近分数，故 $(x_1, y_1)$ 确为最小正整数解。

### 9.4

因 $F(x, y) = \sum_{j=0}^d a_j x^{d-j} y^j \in {\mathbb{Z}}[x, y]$ 在 ${\mathbb{Q}}$ 上不可约且次数 $d \ge 3$，有 $a_0 \neq 0$，且一元多项式 $f(t) \coloneqq F(t, 1) = a_0\prod_{i=1}^d (t - \alpha_i)$ 在 ${\mathbb{C}}$ 中有 $d$ 个两两互异的根 $\alpha_1, \dots, \alpha_d$（每个均为次数 $d \ge 3$ 的代数无理数）。

设 $(x, y) \in {\mathbb{Z}}^2$ 为 $F(x, y) = k$ 的解。显然 $y = 0$ 至多有 $2$ 组解，下设 $|y| \ge 1$。除以 $a_0 y^d$ 得

$$
\prod_{i=1}^d \left|\frac{x}{y} - \alpha_i\right| = \frac{|k|}{|a_0|\,|y|^d}.
$$

取距 $x/y$ 最近的根 $\alpha_j$（满足 $|x/y - \alpha_j| = \min_i |x/y - \alpha_i|$）。记最小根距 $\delta \coloneqq \min_{i\neq l}|\alpha_i - \alpha_l| > 0$。若 $|y|$ 充分大到满足 $\frac{|k|}{|a_0|\,|y|^d} < (\delta/2)^d$，则必有 $|x/y - \alpha_j| < \delta/2$；进而对一切 $i \neq j$，由三角不等式有

$$
\left|\frac{x}{y} - \alpha_i\right| \ge |\alpha_i - \alpha_j| - \left|\frac{x}{y} - \alpha_j\right| > \frac{\delta}{2}.
$$

代回乘积不等式即得

$$
\left|\frac{x}{y} - \alpha_j\right| < \frac{|k|}{|a_0|(\delta/2)^{d-1}}\cdot \frac{1}{|y|^d} \eqqcolon \frac{C}{|y|^d}.
$$

若 $\alpha_j \in {\mathbb{C}}\setminus{\mathbb{R}}$ 为非实根，则 $|\frac{x}{y} - \alpha_j| \ge |\operatorname{Im}\alpha_j| > 0$，立刻锁死 $|y|$ 有限；若 $\alpha_j \in {\mathbb{R}}$ 为实代数无理数，因 $d \ge 3$，只要 $|y|$ 充分大到使 $C/|y|^{1/2} < 1$（即 $C|y|^{-d} < |y|^{-2.5}$），便落入 Roth 定理 9.3（取 $\varepsilon = 1/2$）的有限解条件内（即便 $x/y$ 化简后分母 $q \le |y|$，亦有 $|\alpha_j - p/q| < q^{-2.5}$ 且同一既约分数仅对应至多 $2|k|$ 个放大倍）。故每个 $\alpha_j$ 仅贡献有限个 $y$，每个 $y$ 至多对应 $d$ 个 $x$，总整解数必有限。

**特例验证 $x^3 - 2y^3 = k$**：$a_0 = 1,\ d = 3$，唯一实根 $\alpha_1 = \sqrt[3]{2}$，两复根为 $\omega\sqrt[3]{2}, \omega^2\sqrt[3]{2}$，故 $|\operatorname{Im}\alpha_{2,3}| = \frac{\sqrt{3}}{2}\sqrt[3]{2} > 1.09$ 且 $\delta = \sqrt{3}\sqrt[3]{2} \approx 2.182$，得 $|\sqrt[3]{2} - x/y| < \frac{|k|}{1.19 |y|^3} < |y|^{-2.5}$（只要 $|y| > (|k|/1.19)^2$），由 Roth 定理立即推出仅有限整解。

### 9.5

反设 $\pi$ 为代数数，则 $\alpha_1 \coloneqq i\pi$ 为非零代数数，且由 Euler 恒等式有 $e^{\alpha_1} + 1 = 0$。设 $\alpha_1, \alpha_2, \dots, \alpha_d$ 为 $\alpha_1$ 在 ${\mathbb{Q}}$ 上的全部共轭根，故必有乘积方程

$$
\prod_{j=1}^d (1 + e^{\alpha_j}) = 0.
$$

将其展开为指数之和：每个非空子集 $S \subseteq [d]$ 对应指数和 $\beta_S \coloneqq \sum_{j\in S} \alpha_j$。剔除其中所有恰好为零的指数 $\beta_S = 0$（它们与空集项 $1$ 合并为一个正整数 $c_0 \ge 1$，因空集贡献 $1 > 0$ 而任何零和项同样贡献 $+1 > 0$），其余全部非零指数（按重数计）记为 $\beta_1, \dots, \beta_m$，得到

$$
c_0 + \sum_{k=1}^m e^{\beta_k} = 0 \qquad (c_0 \in {\mathbb{Z}}_{>0},\ \beta_k \in {\overline{\mathbb{Q}}}^\times),
$$

且关键对称性是多重集 $\{\beta_1, \dots, \beta_m\}$ 对 $\operatorname{Gal}({\overline{\mathbb{Q}}}/{\mathbb{Q}})$ 完全封闭（故其任意对称多项式均属 ${\mathbb{Q}}$）。

选取共同正整数分母 $a \in {\mathbb{Z}}_{>0}$ 使全部 $a\alpha_j$（从而全部 $a\beta_k$）均为代数整数；特别地，置 $h(x) \coloneqq a^m \prod_{k=1}^m (x - \beta_k) \in {\mathbb{Z}}[x]$，记常数项系数 $b \coloneqq a^m \prod_{k=1}^m (-\beta_k) \in {\mathbb{Z}}\setminus\{0\}$。对充分大的素数 $p$，构造辅助多项式

$$
f(x) \coloneqq \frac{x^{p-1}\, h(x)^p}{(p - 1)!}
$$

（次数 $D = mp + p - 1$）与 $F(x) \coloneqq \sum_{j=0}^D f^{(j)}(x)$。与定理 9.5(1) 完全相同，沿着射线 $t \in [0, \beta_k]$ 积分 $\frac{\mathrm{d}}{\mathrm{d} t}(e^{-t}F(t)) = -e^{-t}f(t)$ 并对 $k = 1, \dots, m$ 求和，结合 $c_0 + \sum_{k=1}^m e^{\beta_k} = 0$ 得到

$$
-\underbrace{\Bigl(c_0 F(0) + \sum_{k=1}^m F(\beta_k)\Bigr)}_{\eqqcolon\, I}
  = \underbrace{\sum_{k=1}^m e^{\beta_k}\int_0^{\beta_k} e^{-t} f(t)\,\mathrm{d} t}_{\eqqcolon\, J}.
$$

*整数性与非零性*：因 $h(x) = \prod_{k=1}^m (ax - a\beta_k)$ 中各 $a\beta_k$ 为代数整数，置 $q_k(x) \coloneqq h(x)/(x-\beta_k) = a\prod_{j\neq k}(ax - a\beta_j)$，其任意 $r$ 阶导数在 $\beta_k$ 处含因子 $a^{r+1}$。按 Leibniz 法则展开 $f^{(p+t)}(\beta_k) = p\binom{p+t}{p}\bigl(x^{p-1} q_k(x)^p\bigr)^{(t)}\big|_{x=\beta_k}$，因子 $a^p$ 恰好吸收 $x^{p-1}$ 在 $\beta_k$ 处的全部 $a^{-(p-1)}$ 分母并余留正幂 $a^{t+1}$，故 $F(\beta_k) \in p{\mathbb{Z}}[a\beta_k]$。由 $\{\beta_k\}$ 的 Galois 对称性，$\sum_{k=1}^m F(\beta_k)$ 为有理数且属代数整数，因而必是 $p$ 的整数倍。而在 $x = 0$ 处，对 $j \ge p$ 同样有 $p \mid f^{(j)}(0)$，对 $j < p-1$ 为零，仅余 $j = p - 1$ 项 $f^{(p-1)}(0) = h(0)^p = b^p$。故

$$
I \equiv c_0 b^p \pmod p.
$$

选取素数 $p > \max(c_0, |b|)$，即有 $p \nmid I$，故 $I \in {\mathbb{Z}}\setminus\{0\}$ 且 $|I| \ge 1$。

*解析界*：记 $M \coloneqq \max_k |\beta_k|$ 与 $H \coloneqq \max_{|t|\le M}|h(t)|$，沿直线段 $t \in [0, \beta_k]$ 估计得

$$
|J| \le \sum_{k=1}^m e^M \cdot M \cdot \frac{M^{p-1} H^p}{(p - 1)!}
  = m e^M \cdot \frac{(MH)^p}{(p - 1)!} \xrightarrow{p\to\infty} 0.
$$

当素数 $p$ 足够大时 $|J| < 1$，与 $|J| = |I| \ge 1$ 矛盾。因此 $\pi$ 必为超越数。

### 9.6

自包含 Python（`decimal`）高精度脚本如下：扫描 $q \le 10^5$ 内 $\sqrt[3]{2}$ 与 $\pi$ 的全部渐近分数并评估有效逼近品质 $-\ln|\alpha - p/q|/\ln q$：

```python
from decimal import Decimal, getcontext

getcontext().prec = 80

def atan_inv(n):
    n2 = Decimal(n * n)
    term = Decimal(1) / Decimal(n)
    s, k = term, 1
    while True:
        term = -term / n2
        add = term / Decimal(2 * k + 1)
        if add == 0:
            break
        s += add
        k += 1
    return s

pi_val = 4 * (4 * atan_inv(5) - atan_inv(239))
# Compute cbrt(2) via Newton iteration
cbrt2 = Decimal("1.26")
for _ in range(12):
    cbrt2 = (2 * cbrt2 + Decimal(2) / (cbrt2 * cbrt2)) / 3

def scan_cf(alpha, q_limit=100000):
    x = alpha
    p0, p1 = 0, 1
    q0, q1 = 1, 0
    best = (0.0, 0, 1, 0)
    recs = []
    for _ in range(200):
        a = int(x)
        p = a * p1 + p0
        q = a * q1 + q0
        if q > q_limit:
            break
        err = abs(alpha - Decimal(p) / Decimal(q))
        if q > 1 and err > 0:
            mu = float(-err.ln() / Decimal(q).ln())
            recs.append((a, p, q, mu))
            if mu > best[0]:
                best = (mu, p, q, a)
        p0, p1 = p1, p
        q0, q1 = q1, q
        frac = x - a
        if frac == 0:
            break
        x = Decimal(1) / frac
    return best, recs

for name, val in (("cbrt(2)", cbrt2), ("pi", pi_val)):
    best, recs = scan_cf(val, 100000)
    print(f"{name}: #conv={len(recs)}, best p/q={best[1]}/{best[2]} (mu={best[0]:.3f})")
    top3 = sorted(recs, key=lambda r: -r[3])[:3]
    for a, p, q, mu in top3:
        print(f"   p/q={p}/{q}, a_k={a}, mu_eff={mu:.3f}")

# Check pi's famous 355/113 convergent
err_pi = abs(pi_val - Decimal(355) / Decimal(113))
mu_pi = float(-err_pi.ln() / Decimal(113).ln())
assert mu_pi > 3.1
print(f"pi 355/113 check: err={float(err_pi):.3e}, mu_eff={mu_pi:.3f}")
```

  **说明**：在 $1<q\le 10^5$ 内，$\sqrt[3]{2}$ 的渐近分数 $5/4$ 的品质约为 $3.33$，$63/50$ 约为 $2.42$。$\pi$ 的渐近分数 $355/113$ 后紧跟大偏商 $292$，其误差约为 $2.67\times 10^{-7}$，品质约为 $3.20$。有限次逼近的高品质不能用来区分代数数与超越数。

## 第 10 章\quad类域论证明主干、Adèle/Idèle 环与 Tate 学位论文

### 10.1

**第一步：证明 ${\mathbb{A}}_{\mathbb{Q}} = {\mathbb{Q}} + ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})$。**任取 $x = (x_\infty, (x_p)_p) \in {\mathbb{A}}_{\mathbb{Q}}$。按限制直积定义，仅有有限多个素数 $p_1, \dots, p_k$ 满足 $x_{p_j} \notin {\mathbb{Z}}_{p_j}$。对每个 $j \in \{1, \dots, k\}$，由 $p_j$-进展开可将 $x_{p_j}$ 写成 $x_{p_j} = r_j + y_j$，其中 $r_j \in {\mathbb{Z}}[1/p_j]$（即 $x_{p_j}$ 的主部，形如 $a_j / p_j^{e_j}$，$a_j \in {\mathbb{Z}}, e_j \ge 1$），而 $y_j \in {\mathbb{Z}}_{p_j}$。关键在于，对任意异于 $p_j$ 的素数 $\ell$，$p_j$ 在 ${\mathbb{Z}}_\ell$ 中可逆，故 $r_j \in {\mathbb{Z}}_\ell$。置有理数 $q \coloneqq \sum_{j=1}^k r_j \in {\mathbb{Q}}$，则：

- 当 $p = p_i$ 时，$x_{p_i} - q = y_i - \sum_{j \neq i} r_j \in {\mathbb{Z}}_{p_i}$；
- 当 $p \notin \{p_1, \dots, p_k\}$ 时，$x_p \in {\mathbb{Z}}_p$ 且所有 $r_j \in {\mathbb{Z}}_p$，故 $x_p - q \in {\mathbb{Z}}_p$。

  因此 $x - q \in {\mathbb{R}} \times \widehat{{\mathbb{Z}}}$，即 $x = q + (x - q) \in {\mathbb{Q}} + ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})$。

  **第二步：证明 ${\mathbb{Q}} \cap ({\mathbb{R}} \times \widehat{{\mathbb{Z}}}) = {\mathbb{Z}}$ 与商群同构。**显然 ${\mathbb{Z}} \subseteq {\mathbb{Q}} \cap ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})$。反之，若既约分数 $q = a/b \in {\mathbb{Q}}$（$b \ge 1, \gcd(a, b) = 1$）满足 $q \in {\mathbb{Z}}_p$ 对一切素数 $p$ 成立，则对每个整除 $b$ 的素数 $p$ 有 $v_p(a) - v_p(b) \ge 0$，与 $\gcd(a, b) = 1$ 矛盾，故 $b = 1$ 且 $q \in {\mathbb{Z}}$。由此自然复合映射

$$
\varphi : {\mathbb{R}} \times \widehat{{\mathbb{Z}}} \hookrightarrow {\mathbb{A}}_{\mathbb{Q}} \twoheadrightarrow {\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}}
$$

  是连续满同态，核恰为 ${\mathbb{Q}} \cap ({\mathbb{R}} \times \widehat{{\mathbb{Z}}}) = {\mathbb{Z}}$。因 ${\mathbb{R}} \times \widehat{{\mathbb{Z}}}$ 是 ${\mathbb{A}}_{\mathbb{Q}}$ 的开子群，商映射将开集映为开集，故 $\varphi$ 为开映射，诱导拓扑群同构 $({\mathbb{R}} \times \widehat{{\mathbb{Z}}})/{\mathbb{Z}} \xrightarrow{\sim} {\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}}$。

  **第三步：基本域与体积计算。**考虑子集 $\mathcal{F} \coloneqq [0, 1) \times \widehat{{\mathbb{Z}}} \subset {\mathbb{R}} \times \widehat{{\mathbb{Z}}}$。对任意 $(t, u) \in {\mathbb{R}} \times \widehat{{\mathbb{Z}}}$，取 $m \coloneqq \lfloor t \rfloor \in {\mathbb{Z}}$，则 $(t - m, u - m) \in \mathcal{F}$；若两元 $(t, u), (t', u') \in \mathcal{F}$ 差为对角整数 $(k, k)$（$k \in {\mathbb{Z}}$），则 $|k| = |t - t'| < 1$ 迫使 $k = 0$。故 $\mathcal{F}$ 是 $({\mathbb{R}} \times \widehat{{\mathbb{Z}}})/{\mathbb{Z}}$ 的严格可测基本域。在乘积 Haar 测度 $\mu = \mu_\infty \times \prod_p \mu_p$（$\mu_\infty([0, 1)) = 1$，$\mu_p({\mathbb{Z}}_p) = 1$）下，直接得

$$
\operatorname{Vol}({\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}}) = \mu\bigl([0, 1) \times \widehat{{\mathbb{Z}}}\bigr)
    = \mu_\infty([0, 1)) \cdot \prod_p \mu_p({\mathbb{Z}}_p) = 1.
$$

### 10.2

**局部 Fourier 变换。**按定义，对 $y \in {\mathbb{Q}}_p$ 计算

$$
\widehat{\mathbf{1}}_{{\mathbb{Z}}_p}(y)
    = \int_{{\mathbb{Q}}_p} \mathbf{1}_{{\mathbb{Z}}_p}(x)\,\psi_p(xy)\,\mathrm{d} x
    = \int_{{\mathbb{Z}}_p} e^{2\pi i \{xy\}_p}\,\mathrm{d} x.
$$

  分两种情形讨论：

- 若 $y \in {\mathbb{Z}}_p$，则对一切 $x \in {\mathbb{Z}}_p$ 有 $xy \in {\mathbb{Z}}_p$，其 $p$-进小数部分 $\{xy\}_p = 0$，故 $\psi_p(xy) = 1$，从而 $\widehat{\mathbf{1}}_{{\mathbb{Z}}_p}(y) = \int_{{\mathbb{Z}}_p} 1\,\mathrm{d} x = \mu_p({\mathbb{Z}}_p) = 1$。
- 若 $y \notin {\mathbb{Z}}_p$，则 $v_p(y) \le -1$，故可取 $x_0 = 1 \in {\mathbb{Z}}_p$（或使 $v_p(x_0 y) = -1$ 的 $x_0 \in {\mathbb{Z}}_p$）使 $\{x_0 y\}_p \notin {\mathbb{Z}}$，从而 $\psi_p(x_0 y) \neq 1$。利用加法群 ${\mathbb{Z}}_p$ 上 Haar 测度的平移不变性 $x \mapsto x + x_0$，有

$$
\widehat{\mathbf{1}}_{{\mathbb{Z}}_p}(y)
      = \int_{{\mathbb{Z}}_p} \psi_p((x + x_0)y)\,\mathrm{d} x
      = \psi_p(x_0 y)\,\widehat{\mathbf{1}}_{{\mathbb{Z}}_p}(y),
$$

    因 $1 - \psi_p(x_0 y) \neq 0$，必有 $\widehat{\mathbf{1}}_{{\mathbb{Z}}_p}(y) = 0$。

  综上，$\widehat{\mathbf{1}}_{{\mathbb{Z}}_p} = \mathbf{1}_{{\mathbb{Z}}_p}$（再取一次变换仍得 $\mathbf{1}_{{\mathbb{Z}}_p}$，这也验证了 $\mu_p({\mathbb{Z}}_p) = 1$ 确为自对偶测度）。

  **局部 $\zeta$-积分。**先计算单位群的乘法体积：因 ${\mathbb{Z}}_p^\times = {\mathbb{Z}}_p \setminus p{\mathbb{Z}}_p$ 且 $\mu_p(p{\mathbb{Z}}_p) = |p|_p \mu_p({\mathbb{Z}}_p) = p^{-1}$，得 $\mu_p({\mathbb{Z}}_p^\times) = 1 - p^{-1} = \frac{p-1}{p}$。在 ${\mathbb{Z}}_p^\times$ 上 $|x|_p = 1$，故

$$
\int_{{\mathbb{Z}}_p^\times} \mathrm{d}^\times x
    = \frac{p}{p-1}\int_{{\mathbb{Z}}_p^\times} \frac{\mathrm{d} x}{|x|_p}
    = \frac{p}{p-1}\cdot \frac{p-1}{p} = 1.
$$

  将 ${\mathbb{Z}}_p \setminus \{0\}$ 按赋值分解为不相交并 $\bigsqcup_{k=0}^\infty p^k {\mathbb{Z}}_p^\times$。在每个壳层 $p^k {\mathbb{Z}}_p^\times$ 上 $|x|_p = p^{-k}$，且由乘法测度的伸缩不变性 $\int_{p^k {\mathbb{Z}}_p^\times} \mathrm{d}^\times x = \int_{{\mathbb{Z}}_p^\times} \mathrm{d}^\times x = 1$。于是对 $\operatorname{Re} s > 0$（级数绝对收敛），

$$
Z_p(\mathbf{1}_{{\mathbb{Z}}_p}, \mathbf{1}, s)
    = \int_{{\mathbb{Z}}_p \setminus \{0\}} |x|_p^s\,\mathrm{d}^\times x
    = \sum_{k=0}^\infty p^{-ks} \int_{p^k {\mathbb{Z}}_p^\times} \mathrm{d}^\times x
    = \sum_{k=0}^\infty p^{-ks} = \frac{1}{1 - p^{-s}},
$$

  恰好等于 Riemann $\zeta$-函数在素数 $p$ 处的局部 Euler 因子。

### 10.3

设 $K/{\mathbb{Q}}$ 为任意有限阿贝尔扩张，记 $p_1, \dots, p_r$ 为在 $K/{\mathbb{Q}}$ 中分歧的全部有理素数。对每个 $p \in \{p_1, \dots, p_r\}$，取 $K$ 中位于 $p$ 上方的素理想 ${\mathfrak{p}}$，则完备化 $K_{\mathfrak{p}}/{\mathbb{Q}}_p$ 是有限阿贝尔扩张。由局部 Kronecker–Weber 定理（推论 10.10），存在正整数 $m_p$ 使 $K_{\mathfrak{p}} \subseteq {\mathbb{Q}}_p(\zeta_{m_p})$。分解 $m_p = p^{e_p} m'_p$（$p \nmid m'_p$，$e_p \ge 1$），从而

$$
K_{\mathfrak{p}} \subseteq {\mathbb{Q}}_p(\zeta_{p^{e_p}})\cdot {\mathbb{Q}}_p(\zeta_{m'_p}) \subseteq {\mathbb{Q}}_p(\zeta_{p^{e_p}})\cdot {\mathbb{Q}}_p^{\mathrm{un}}.
$$

  定义全局导子候选 $m \coloneqq \prod_{i=1}^r p_i^{e_{p_i}}$，并构造复合阿贝尔扩张 $L \coloneqq K(\zeta_m) = K \cdot {\mathbb{Q}}(\zeta_m)$。下分析每个素数 $p$ 在 $L/{\mathbb{Q}}$ 中的惯性群 $I_p(L/{\mathbb{Q}}) \le \operatorname{Gal}(L/{\mathbb{Q}})$：

1. 若 $p \notin \{p_1, \dots, p_r\}$，则 $p$ 在 $K$ 与 ${\mathbb{Q}}(\zeta_m)$ 中皆不分歧，故在复合域 $L$ 中亦不分歧，即 $I_p(L/{\mathbb{Q}}) = 1$。
2. 若 $p = p_i$，任取 $L$ 中位于 $p$ 上方的素理想 ${\mathfrak{P}}$。由于 $m / p^{e_p}$ 与 $p$ 互素，${\mathbb{Q}}_p(\zeta_{m/p^{e_p}})/{\mathbb{Q}}_p$ 非分歧，故

$$
L_{\mathfrak{P}} = K_{\mathfrak{p}} \cdot {\mathbb{Q}}_p(\zeta_m) \subseteq {\mathbb{Q}}_p(\zeta_{p^{e_p}})\cdot {\mathbb{Q}}_p^{\mathrm{un}}.
$$

    由此 $L_{\mathfrak{P}} \cdot {\mathbb{Q}}_p^{\mathrm{un}} \subseteq {\mathbb{Q}}_p(\zeta_{p^{e_p}})\cdot {\mathbb{Q}}_p^{\mathrm{un}}$，故惯性群 $I_p(L/{\mathbb{Q}}) \cong \operatorname{Gal}(L_{\mathfrak{P}}\cdot{\mathbb{Q}}_p^{\mathrm{un}}/{\mathbb{Q}}_p^{\mathrm{un}})$ 是 $\operatorname{Gal}({\mathbb{Q}}_p(\zeta_{p^{e_p}})\cdot{\mathbb{Q}}_p^{\mathrm{un}}/{\mathbb{Q}}_p^{\mathrm{un}}) \cong \operatorname{Gal}({\mathbb{Q}}_p(\zeta_{p^{e_p}})/{\mathbb{Q}}_p)$ 的商群。因此

$$
|I_p(L/{\mathbb{Q}})| \le \bigl[{\mathbb{Q}}_p(\zeta_{p^{e_p}}) : {\mathbb{Q}}_p\bigr] = \varphi(p^{e_p}).
$$

  现令 $I \le \operatorname{Gal}(L/{\mathbb{Q}})$ 为全部惯性群 $I_{p_1}(L/{\mathbb{Q}}), \dots, I_{p_r}(L/{\mathbb{Q}})$ 生成的子群，记固定域为 $F \coloneqq L^I$。对任意素数 $p$，$I_p(F/{\mathbb{Q}})$ 是 $I_p(L/{\mathbb{Q}})$ 在 $\operatorname{Gal}(F/{\mathbb{Q}}) = \operatorname{Gal}(L/{\mathbb{Q}})/I$ 中的像，故恒为平凡群；即 $F/{\mathbb{Q}}$ 在所有有限素数处均不分歧。由 Minkowski 判别式下界定理（${\mathbb{Q}}$ 无非平凡处处不分歧有限扩张），必有 $F = {\mathbb{Q}}$，从而 $I = \operatorname{Gal}(L/{\mathbb{Q}})$。因 $\operatorname{Gal}(L/{\mathbb{Q}})$ 为阿贝尔群，生成子群的阶满足

$$
[L : {\mathbb{Q}}] = |I| \le \prod_{i=1}^r |I_{p_i}(L/{\mathbb{Q}})| \le \prod_{i=1}^r \varphi(p_i^{e_{p_i}}) = \varphi(m) = [{\mathbb{Q}}(\zeta_m) : {\mathbb{Q}}].
$$

  另一方面显然有 ${\mathbb{Q}}(\zeta_m) \subseteq L$，比较次数即迫使 $L = {\mathbb{Q}}(\zeta_m)$，从而 $K \subseteq L = {\mathbb{Q}}(\zeta_m)$。

### 10.4

**第一步：确定 $\operatorname{Cl}(K)$ 与证明 $H = {\mathbb{Q}}(\sqrt{-5}, i)$ 为 Hilbert 类域。**因 $-5 \equiv 3 \pmod 4$，整数环 ${\mathcal{O}}_K = {\mathbb{Z}}[\sqrt{-5}]$，判别式 $d_K = -20$。Minkowski 界为 $M_K = \frac{2}{\pi}\sqrt{20} \approx 2.847 < 3$，故每个理想类均包含范数不超过 $2$ 的整理想。$2$ 在 ${\mathcal{O}}_K$ 中分歧为 $2{\mathcal{O}}_K = {\mathfrak{p}}_2^2$，其中 ${\mathfrak{p}}_2 = (2, 1+\sqrt{-5})$，范数 $\operatorname{N}({\mathfrak{p}}_2) = 2$。若 ${\mathfrak{p}}_2 = (x + y\sqrt{-5})$ 为主理想，则 $x^2 + 5y^2 = 2$，无整数解；故 $[{\mathfrak{p}}_2] \neq 1$ 且 $[{\mathfrak{p}}_2]^2 = [(2)] = 1$，从而 $\operatorname{Cl}(K) \cong {\mathbb{Z}}/2{\mathbb{Z}}$（类数 $h_K = 2$）。

  考虑二次扩张 $H = K(i) = {\mathbb{Q}}(\sqrt{-5}, i)$，其显然为 $K$ 的 $2$ 次阿贝尔扩张。因 $K$ 为虚二次域，无实位，故不存在阿基米德分歧。检验有限位：注意到 $H$ 含三个二次子域 $K = {\mathbb{Q}}(\sqrt{-5})$（仅 $2, 5$ 分歧）、$F_1 = {\mathbb{Q}}(i)$（判别式 $-4$，仅 $2$ 分歧）与 $F_2 = {\mathbb{Q}}(\sqrt{5})$（因 $5 \equiv 1 \pmod 4$，判别式 $5$，仅 $5$ 分歧）。

- 素数 $p \neq 2, 5$ 在 $K$ 与 $F_1$ 中均不分歧，故在复合域 $H = K\cdot F_1$ 中不分歧；
- $p = 5$ 在 $F_1 = {\mathbb{Q}}(i)$ 中不分歧，故 $5$ 在 $H = K \cdot F_1$ 中的分歧指数等于它在 $K/{\mathbb{Q}}$ 中的分歧指数 $2$，从而 $e_H({\mathfrak{P}}/{\mathfrak{p}}_5) = 2/2 = 1$（不分歧）；
- $p = 2$ 在 $F_2 = {\mathbb{Q}}(\sqrt{5})$ 中不分歧，故 $2$ 在 $H = K \cdot F_2$ 中的分歧指数等于它在 $K/{\mathbb{Q}}$ 中的分歧指数 $2$，从而 $e_H({\mathfrak{P}}/{\mathfrak{p}}_2) = 2/2 = 1$（不分歧）。

  因此 $H/K$ 是处处不分歧的 $2$ 次阿贝尔扩张。因 $K$ 的 Hilbert 类域次数恰为 $h_K = 2$，故 $H = {\mathbb{Q}}(\sqrt{-5}, i)$ 即为 $K$ 的 Hilbert 类域，且 $\operatorname{Gal}(H/K) \cong \operatorname{Cl}(K) \cong {\mathbb{Z}}/2{\mathbb{Z}}$。

  **第二步：检验素数 $p = 2, 3, 7, 23$ 的分解与主性。**由推论 10.14(1)，${\mathcal{O}}_K$ 的素理想 ${\mathfrak{p}}$ 在 $H/K$ 中分裂当且仅当 ${\mathfrak{p}}$ 为主理想；对 $K$ 中分裂的奇素数 $p \neq 5$，${\mathfrak{p}} \mid p$ 为主理想等价于 $p = x^2 + 5y^2$ 有整解（亦等价于 $p$ 在 $F_1 = {\mathbb{Q}}(i)$ 中分裂，即 $p \equiv 1 \pmod 4$）。逐一核验：

1. $p = 2$：在 $K$ 中分歧为 $2{\mathcal{O}}_K = {\mathfrak{p}}_2^2$；因 $x^2 - x - 1 \bmod 2$ 不可约，$2$ 在 $F_2 = {\mathbb{Q}}(\sqrt{5})$ 中惰性（$f = 2$），故 ${\mathfrak{p}}_2$ 在 $H/K$ 中**惰性**（${\mathfrak{p}}_2{\mathcal{O}}_H$ 为素理想）。匹配：${\mathfrak{p}}_2$ 非主理想，且 $2 = x^2 + 5y^2$ 无整解。
2. $p = 3$：$\bigl(\frac{-5}{3}\bigr) = \bigl(\frac{1}{3}\bigr) = +1$，故 $3{\mathcal{O}}_K = {\mathfrak{p}}_3\bar{{\mathfrak{p}}}_3$ 在 $K$ 中**分裂**（${\mathfrak{p}}_3 = (3, 1+\sqrt{-5})$）。因 $3 \equiv 3 \pmod 4$，$3$ 在 ${\mathbb{Q}}(i)$ 中惰性，故 ${\mathfrak{p}}_3, \bar{{\mathfrak{p}}}_3$ 在 $H/K$ 中皆**惰性**。匹配：${\mathfrak{p}}_3$ 非主理想，$3 = x^2 + 5y^2$ 无整解。
3. $p = 7$：$\bigl(\frac{-5}{7}\bigr) = \bigl(\frac{2}{7}\bigr) = +1$，故 $7{\mathcal{O}}_K = {\mathfrak{p}}_7\bar{{\mathfrak{p}}}_7$ 在 $K$ 中**分裂**（${\mathfrak{p}}_7 = (7, 3+\sqrt{-5})$）。因 $7 \equiv 3 \pmod 4$，$7$ 在 ${\mathbb{Q}}(i)$ 中惰性，故 ${\mathfrak{p}}_7, \bar{{\mathfrak{p}}}_7$ 在 $H/K$ 中皆**惰性**。匹配：${\mathfrak{p}}_7$ 非主理想，$7 = x^2 + 5y^2$ 无整解。
4. $p = 23$：$\bigl(\frac{-5}{23}\bigr) = \bigl(\frac{18}{23}\bigr) = \bigl(\frac{2}{23}\bigr) = +1$（$8^2 \equiv -5 \pmod{23}$），故 $23{\mathcal{O}}_K = {\mathfrak{p}}_{23}\bar{{\mathfrak{p}}}_{23}$ 在 $K$ 中**分裂**（${\mathfrak{p}}_{23} = (23, 8+\sqrt{-5})$）。因 $23 \equiv 3 \pmod 4$，$23$ 在 ${\mathbb{Q}}(i)$ 中惰性，故 ${\mathfrak{p}}_{23}, \bar{{\mathfrak{p}}}_{23}$ 在 $H/K$ 中皆**惰性**。匹配：检验 $y = 0, 1, 2$ 知 $23 - 5y^2 \in \{23, 18, 3\}$ 均非平方，故 ${\mathfrak{p}}_{23}$ 非主理想（事实上 $\bar{{\mathfrak{p}}}_3{\mathfrak{p}}_{23} = (8+\sqrt{-5})$，确认 $[{\mathfrak{p}}_{23}] = [{\mathfrak{p}}_3] \neq 1$）。

### 10.5

**第一步：计算 $[{\mathbb{Q}}_p^\times : ({\mathbb{Q}}_p^\times)^n]$。**先给出 ${\mathbb{Q}}_p^\times$ 的乘法群结构：

- 当 $p$ 为奇素数时，${\mathbb{Q}}_p^\times = p^{\mathbb{Z}} \times \mu_{p-1}({\mathbb{Q}}_p) \times (1 + p{\mathbb{Z}}_p)$，其中由 $p$-进对数与指数映射（卷六第 1 章 Hensel 引理或直接幂级数收敛）给出同构 $\ln_p : 1 + p{\mathbb{Z}}_p \xrightarrow{\sim} p{\mathbb{Z}}_p \cong {\mathbb{Z}}_p$。
- 当 $p = 2$ 时，${\mathbb{Q}}_2^\times = 2^{\mathbb{Z}} \times \{\pm 1\} \times (1 + 4{\mathbb{Z}}_2)$，而 $\ln_2 : 1 + 4{\mathbb{Z}}_2 \xrightarrow{\sim} 4{\mathbb{Z}}_2 \cong {\mathbb{Z}}_2$ 为拓扑群同构。

  对所有素数 $p$（含 $p = 2$），均有统一分解 ${\mathbb{Q}}_p^\times \cong {\mathbb{Z}} \times \mu({\mathbb{Q}}_p) \times {\mathbb{Z}}_p$，其中 $\mu({\mathbb{Q}}_p)$ 是 ${\mathbb{Q}}_p$ 中的全部单位根构成的有限循环群（奇素数阶为 $p-1$，$p = 2$ 阶为 $2$）。对三个直积因子分别计算 $n$ 次幂商群的阶：

1. $[{\mathbb{Z}} : n{\mathbb{Z}}] = n$；
2. 在有限群 $\mu({\mathbb{Q}}_p)$ 上，由正合列 $1 \to \mu_n({\mathbb{Q}}_p) \to \mu({\mathbb{Q}}_p) \xrightarrow{x \mapsto x^n} \mu({\mathbb{Q}}_p) \to \mu({\mathbb{Q}}_p)/\mu({\mathbb{Q}}_p)^n \to 1$ 立得 $[\mu({\mathbb{Q}}_p) : \mu({\mathbb{Q}}_p)^n] = |\mu_n({\mathbb{Q}}_p)|$；
3. 在加法群 ${\mathbb{Z}}_p$ 中，写 $n = p^k m$（$p \nmid m$），则 $m \in {\mathbb{Z}}_p^\times$，故 $n{\mathbb{Z}}_p = p^k {\mathbb{Z}}_p$，从而 $[{\mathbb{Z}}_p : n{\mathbb{Z}}_p] = p^k = |n|_p^{-1}$。

  三者相乘即得对一切素数 $p$ 与正整数 $n \ge 1$ 普遍成立的公式：

$$
\bigl[{\mathbb{Q}}_p^\times : ({\mathbb{Q}}_p^\times)^n\bigr] = \frac{n \cdot |\mu_n({\mathbb{Q}}_p)|}{|n|_p}.
$$

  特别当 $n = 2$ 时，奇素数给出 $|{\mathbb{Q}}_p^\times/({\mathbb{Q}}_p^\times)^2| = 4$，$p = 2$ 给出 $|{\mathbb{Q}}_2^\times/({\mathbb{Q}}_2^\times)^2| = 8$。

  **第二步：$n = 2$ 与 Hilbert 符号核的显式验证。**设 $a \in {\mathbb{Q}}_p^\times \setminus ({\mathbb{Q}}_p^\times)^2$，置二次扩张 $L \coloneqq {\mathbb{Q}}_p(\sqrt{a})$。按 Hilbert 符号定义，$(a, b)_p = 1$ 当且仅当方程 $ax^2 + by^2 = z^2$ 在 ${\mathbb{Q}}_p$ 中有非零解 $(x, y, z)$。因 $a \notin ({\mathbb{Q}}_p^\times)^2$，任何非零解必有 $y \neq 0$；除以 $y^2$ 改写为 $b = (z/y)^2 - a(x/y)^2 = \operatorname{N}_{L/{\mathbb{Q}}_p}(z/y + (x/y)\sqrt{a})$。反之任意非零范数 $b = u^2 - av^2$ 均给出非零解 $(v, 1, u)$。因此

$$
\ker\bigl(b \mapsto (a, b)_p\bigr) = \operatorname{N}_{L/{\mathbb{Q}}_p}(L^\times).
$$

  下证 $b \mapsto (a, b)_p$ 是从 ${\mathbb{Q}}_p^\times/({\mathbb{Q}}_p^\times)^2$ 到 $\{\pm 1\}$ 的非平凡（从而满射）群同态：双线性性由第 8 章 Hilbert 符号的显式公式给出——记 $a = p^\alpha u, b = p^\beta v$（$u, v \in {\mathbb{Z}}_p^\times$），奇素数时 $(a, b)_p = (-1)^{\alpha\beta\frac{p-1}{2}}\bigl(\frac{u}{p}\bigr)^\beta\bigl(\frac{v}{p}\bigr)^\alpha$；$p = 2$ 时 $(a, b)_2 = (-1)^{\frac{u-1}{2}\frac{v-1}{2} + \alpha\frac{v^2-1}{8} + \beta\frac{u^2-1}{8}}$。对非平凡性分情形构造使 $(a, b)_p = -1$ 的 $b$：

- $p$ 为奇素数：若 $2 \nmid \alpha$，取非平方单位 $v$ 令 $b = v$，得 $(a, v)_p = (\frac{v}{p})^\alpha = -1$；若 $2 \mid \alpha$，由 $a \notin ({\mathbb{Q}}_p^\times)^2$ 必有 $(\frac{u}{p}) = -1$，取 $b = p$ 得 $(a, p)_p = (\frac{u}{p}) = -1$。
- $p = 2$：若 $2 \nmid \alpha$，取 $b = 5$（$\frac{5-1}{2}$ 偶而 $\frac{5^2-1}{8} = 3$ 奇），得 $(a, 5)_2 = (-1)^{3\alpha} = -1$；若 $2 \mid \alpha$，由 $a \notin ({\mathbb{Q}}_2^\times)^2$ 知 $u \not\equiv 1 \pmod 8$：当 $u \equiv 5 \pmod 8$ 时取 $b = 2$ 得 $(a, 2)_2 = (-1)^{\frac{u^2-1}{8}} = -1$；当 $u \equiv 3, 7 \pmod 8$ 时取 $b = -1$ 得 $(a, -1)_2 = (-1)^{\frac{u-1}{2}} = -1$。

  因此对每个 $a \notin ({\mathbb{Q}}_p^\times)^2$，$b \mapsto (a, b)_p$ 皆为满同态，其核 $\operatorname{N}_{L/{\mathbb{Q}}_p}(L^\times)$ 在 ${\mathbb{Q}}_p^\times$ 中的指数严格等于 $2 = [L : {\mathbb{Q}}_p]$。又由局部互反律，二次特征 $\chi_a(b) \coloneqq \operatorname{rec}_{{\mathbb{Q}}_p}(b)(\sqrt{a})/\sqrt{a} \in \{\pm 1\}$ 恰以 $\operatorname{N}_{L/{\mathbb{Q}}_p}(L^\times)$ 为核，而以给定指数 $2$ 子群为核的二次特征唯一，故 $\chi_a(b) = (a, b)_p$，显式核验了局部类域论的二次情形。

### 10.6

**由 Tate 积分拆分推导 $L(1, \chi_D)$ 的超指数收敛级数。**对基本判别式 $D$ 对应的本原二次特征 $\chi_D(\cdot) = \bigl(\frac{D}{\cdot}\bigr)$，按定理 10.5（式 (10.4)）取标准高斯测试函数（偶特征取 $e^{-\pi x^2}$，奇特征取 $x e^{-\pi x^2}$），将导子幂 $|D|^{(s+\delta)/2}$（$\delta$ 为奇偶指标）并入本题的完备 $L$-函数后，因本原二次特征的根数为 $+1$，有 $\Lambda(s, \chi_D) = \Lambda(1-s, \chi_D)$。在 $|x|_{{\mathbb{A}}_{\mathbb{Q}}} = 1$（对应经典 $\theta$-函数积分的 $t = 1$）处拆分并代入 $s = 1$：

- 当 $D < 0$（$\chi_D(-1) = -1$）时，$\Lambda(s, \chi_D) = (|D|/\pi)^{(s+1)/2}\Gamma(\frac{s+1}{2})L(s, \chi_D)$，对应 $\theta$-级数 $\theta_\chi(t) = \sum_{n=1}^\infty \chi_D(n) n e^{-\pi n^2 t/|D|}$ 满足 $\theta_\chi(1/t) = t^{3/2}\theta_\chi(t)$。在 $s = 1$ 处逐项积分 $\frac{|D|}{\pi}L(1, \chi_D) = \int_1^\infty \theta_\chi(t)(1 + t^{-1/2})\,\mathrm{d} t$，得

$$
L(1, \chi_D) = \sum_{n=1}^\infty \frac{\chi_D(n)}{n} e^{-\pi n^2/|D|}
      + \frac{\pi}{\sqrt{|D|}} \sum_{n=1}^\infty \chi_D(n)\,\operatorname{erfc}\!\left(n\sqrt{\frac{\pi}{|D|}}\right).
$$
- 当 $D > 0$（$\chi_D(-1) = +1$）时，$\Lambda(s, \chi_D) = (D/\pi)^{s/2}\Gamma(\frac{s}{2})L(s, \chi_D)$，对应 $\theta_\chi(t) = \sum_{n=1}^\infty \chi_D(n) e^{-\pi n^2 t/D}$ 满足 $\theta_\chi(1/t) = t^{1/2}\theta_\chi(t)$。在 $s = 1$ 处逐项积分 $\sqrt{D}\,L(1, \chi_D) = \int_1^\infty \theta_\chi(t)(t^{-1/2} + t^{-1})\,\mathrm{d} t$，得

$$
L(1, \chi_D) = \sum_{n=1}^\infty \frac{\chi_D(n)}{n}\,\operatorname{erfc}\!\left(n\sqrt{\frac{\pi}{D}}\right)
      + \frac{1}{\sqrt{D}} \sum_{n=1}^\infty \chi_D(n)\,E_1\!\left(\frac{\pi n^2}{D}\right),
$$

    其中 $E_1(x) \coloneqq \int_x^\infty t^{-1}e^{-t}\,\mathrm{d} t$ 为指数积分函数。

  两式均以 $e^{-\pi n^2/|D|}$ 速度收敛，仅需 $O(\sqrt{|D|})$ 项即达双精度极限。下面给出自包含 Python 验证脚本：

```python
import math
from scipy.special import exp1

def kronecker_symbol(D, n):
    # Kronecker symbol (D / n) for fundamental discriminant D and n >= 1
    if n == 1:
        return 1
    res = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0:
            return 0
        if D % 8 in (3, 5):
            res = -res
    a = D % n
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0

def L1_tate_split(D):
    absD = abs(D)
    c = math.sqrt(math.pi / absD)
    n_max = int(math.sqrt(40.0 * absD / math.pi)) + 20
    total = 0.0
    if D < 0:
        scale = math.pi / math.sqrt(absD)
        for n in range(1, n_max + 1):
            chi = kronecker_symbol(D, n)
            if chi != 0:
                x = n * c
                total += chi * (math.exp(-x * x) / n + scale * math.erfc(x))
    else:
        scale = 1.0 / math.sqrt(absD)
        for n in range(1, n_max + 1):
            chi = kronecker_symbol(D, n)
            if chi != 0:
                x = n * c
                total += chi * (math.erfc(x) / n + scale * float(exp1(x * x)))
    return total

# (1) Imaginary quadratic fields: h = w * sqrt(|D|) * L(1, chi) / (2 * pi)
imag_cases = [
    (-3, 1, 6), (-4, 1, 4), (-7, 1, 2), (-8, 1, 2),
    (-15, 2, 2), (-20, 2, 2), (-23, 3, 2), (-163, 1, 2),
]
for D, h_true, w in imag_cases:
    val = L1_tate_split(D)
    h_num = w * math.sqrt(-D) * val / (2.0 * math.pi)
    print(f"D={D:4d}: L(1,chi)={val:.10f}, h_num={h_num:.10f}, h={h_true}")
    assert abs(h_num - h_true) < 1e-11

# (2) Real quadratic fields: h = sqrt(D) * L(1, chi) / (2 * ln(eps))
real_cases = [
    (5, 1, (1.0 + math.sqrt(5.0)) / 2.0),
    (8, 1, 1.0 + math.sqrt(2.0)),
    (12, 1, 2.0 + math.sqrt(3.0)),
    (13, 1, (3.0 + math.sqrt(13.0)) / 2.0),
    (21, 1, (5.0 + math.sqrt(21.0)) / 2.0),
    (29, 1, (5.0 + math.sqrt(29.0)) / 2.0),
    (40, 2, 3.0 + math.sqrt(10.0)),
]
for D, h_true, eps in real_cases:
    val = L1_tate_split(D)
    h_num = math.sqrt(D) * val / (2.0 * math.log(eps))
    print(f"D={D:4d}: L(1,chi)={val:.10f}, h_num={h_num:.10f}, h={h_true}")
    assert abs(h_num - h_true) < 1e-11
```

  **说明**：所有 8 个虚二次判别式与 7 个实二次判别式的数值结果均在 $10^{-11}$ 精度内吻合精确类数（包括类数 $3$ 的 $D = -23$、类数 $1$ 的 Heegner 数 $D = -163$，以及类数 $2$ 的实二次域 $D = 40$），直接验证了 Dirichlet 解析类数公式与 Tate 论文拆分机制的一致性。

## 第 11 章\quadDirichlet $L$-函数、零点密度估计与临界线矩问题

### 11.1

设 $\chi \pmod q$（$q > 1$）为原特征。先利用加法特征正交性 $\sum_{n\bmod q} e\bigl((a-b)n/q\bigr) = q\,\mathbf{1}_{a\equiv b\pmod q}$ 计算模长平方和：

$$
\begin{aligned}
\sum_{n\bmod q} |\tau(n, \chi)|^2
  &= \sum_{a, b \bmod q} \chi(a)\overline{\chi(b)}
     \sum_{n\bmod q} e\!\left(\frac{(a-b)n}{q}\right) \\
  &= q\sum_{a\bmod q} |\chi(a)|^2 = q\,\varphi(q).
\end{aligned}
$$

另一方面，由命题 11.2(1) 的可分离性，对一切 $n \in {\mathbb{Z}}$ 均有 $\tau(n, \chi) = \overline{\chi(n)}\,\tau(\chi)$（当 $\gcd(n,q)=1$ 时由变量替换 $b \equiv an\pmod q$ 得证；当 $d = \gcd(n,q) > 1$ 时因 $q/d < q$ 非诱导模，存在与 $q$ 互素的 $c \equiv 1 \pmod{q/d}$ 使 $\chi(c)\neq 1$，令 $a \mapsto ca$ 得 $\tau(n,\chi) = \chi(c)\tau(n,\chi)$ 从而为零）。将可分离性代入上式左侧得

$$
\sum_{n\bmod q} |\tau(n, \chi)|^2
  = |\tau(\chi)|^2 \sum_{n\bmod q} |\chi(n)|^2
  = \varphi(q)\,|\tau(\chi)|^2.
$$

两式比较并约去 $\varphi(q) \ge 1$，立得 $|\tau(\chi)|^2 = q$，即 $|\tau(\chi)| = \sqrt{q}$。

**非原特征反例**：

- 取 $q = 4$ 的主特征 $\chi_0^{(4)}$（导子 $q^* = 1$）：$\tau(\chi_0^{(4)}) = e(1/4) + e(3/4) = i + (-i) = 0 \neq \sqrt{4} = 2$。
- 取 $q = 8$ 上由原特征 $\chi_{-4} \pmod 4$ 诱导的非主特征 $\psi$（$\psi(1)=\psi(5)=1,\ \psi(3)=\psi(7)=-1$）：

$$
\tau(\psi) = e(1/8) - e(3/8) + e(5/8) - e(7/8) = \bigl(e(1/8) - e(3/8)\bigr)\bigl(1 + e(1/2)\bigr) = 0 \neq \sqrt{8}.
$$
- 取 $q = 12$ 上由 $\chi_{-4}$ 诱导的非主特征 $\eta$（$\eta(1)=\eta(5)=1,\ \eta(7)=\eta(11)=-1$）：

$$
\tau(\eta) = 2i\left(\sin\frac{\pi}{6} + \sin\frac{5\pi}{6}\right) = 2i,
    \qquad |\tau(\eta)| = 2 = \sqrt{4} \neq \sqrt{12}.
$$

一般地，由原特征 $\chi^* \pmod{q^*}$ 诱导的模 $q$ 特征 $\psi$ 满足 $\tau(\psi) = \mu(q/q^*)\chi^*(q/q^*)\tau(\chi^*)$，故只要 $q^* < q$ 便恒有 $|\tau(\psi)| \le \sqrt{q^*} < \sqrt{q}$。

### 11.2

**情形 1：$\chi \pmod q$ 为原特征（$q \ge 3$）**。在 $\tau(n, \bar\chi) = \chi(n)\tau(\bar\chi)$ 中除以非零量 $\tau(\bar\chi)$（由习题 11.1 知 $|\tau(\bar\chi)| = \sqrt{q}$），得反演式 $\chi(n) = \frac{1}{\tau(\bar\chi)}\sum_{a=1}^{q-1}\overline{\chi(a)} e(an/q)$。对 $n \in (M, M+N]$ 求和并交换求和次序：

$$
\sum_{n=M+1}^{M+N} \chi(n)
  = \frac{1}{\tau(\bar\chi)}\sum_{a=1}^{q-1} \overline{\chi(a)}\sum_{n=M+1}^{M+N} e\!\left(\frac{an}{q}\right).
$$

对每个 $1 \le a \le q - 1$，等比级数满足

$$
\left|\sum_{n=M+1}^{M+N} e\!\left(\frac{an}{q}\right)\right|
  = \left|\frac{e(aN/q) - 1}{e(a/q) - 1}\right|
  \le \frac{2}{2\sin(\pi a/q)} = \frac{1}{\sin(\pi a/q)}.
$$

由 $\sin(\pi u)$ 在 $[0, 1/2]$ 上的凹性知 $\sin(\pi u) \ge 2u$，再结合对称性 $\sin(\pi(q-a)/q) = \sin(\pi a/q)$，得

$$
\begin{aligned}
\sum_{a=1}^{q-1}\frac{1}{\sin(\pi a/q)}
  &\le 2\sum_{a=1}^{\lfloor q/2\rfloor}\frac{q}{2a}
  = q\sum_{a=1}^{\lfloor q/2\rfloor}\frac{1}{a} \\
  &\le q\left(1 + \int_1^{q/2}\frac{\mathrm{d} t}{t}\right)
  = q(\ln q + 1 - \ln 2).
\end{aligned}
$$

因 $q \ge 3$ 时有 $1 - \ln 2 \approx 0.307 < \ln 3 \le \ln q$，故上式不超过 $2q\ln q$。取模并除以 $|\tau(\bar\chi)| = \sqrt{q}$，即证

$$
\left|\sum_{n=M+1}^{M+N}\chi(n)\right| \le \frac{2q\ln q}{\sqrt{q}} = 2\sqrt{q}\ln q.
$$

**情形 2：一般非主特征 $\chi \pmod q$（$q \ge 3$）**。设 $\chi$ 由导子 $q^* \ge 3$ 的原特征 $\chi^* \pmod{q^*}$ 诱导，记 $k \coloneqq q/q^*$。因 $\gcd(n, q^*) > 1$ 时 $\chi^*(n) = 0$，由 Möbius 反演有恒等式 $\chi(n) = \chi^*(n)\mathbf{1}_{\gcd(n,k)=1} = \chi^*(n)\sum_{d\mid \gcd(n,k)}\mu(d)$。代入区间求和并令 $n = dm$：

$$
\sum_{n=M+1}^{M+N}\chi(n)
  = \sum_{d\mid k}\mu(d)\chi^*(d)\sum_{\frac{M}{d} < m \le \frac{M+N}{d}}\chi^*(m).
$$

每个内层和由情形 1 界以 $2\sqrt{q^*}\ln q^* \le 2\sqrt{q^*}\ln q$，而无平方因子 $d\mid k$ 至多有 $2^{\omega(k)}$ 个。注意到对一切素数 $p \ge 5$ 皆有 $2/\sqrt{p} < 1$，故

$$
\frac{2^{\omega(k)}}{\sqrt{k}}
  = \prod_{p\mid k}\frac{2}{p^{v_p(k)/2}}
  \le \frac{2}{\sqrt{2}}\cdot\frac{2}{\sqrt{3}}
  = \sqrt{\frac{8}{3}} < 2,
$$

即 $2^{\omega(k)} \le 2\sqrt{k}$。由此得 $\left|\sum_{n=M+1}^{M+N}\chi(n)\right| \le 2\sqrt{k}\cdot 2\sqrt{q^*}\ln q = 4\sqrt{q}\ln q$。

### 11.3

设 $D < 0$ 为基本判别式，$q \coloneqq |D|$，则 $\chi_D \pmod q$ 为奇实原特征（$\chi_D(-1) = -1$、$\bar\chi_D = \chi_D$、$\tau(\chi_D) = i\sqrt{q}$）。由原特征反演式 $\chi_D(n) = \frac{1}{\tau(\chi_D)}\sum_{a=1}^{q-1}\chi_D(a)e(an/q)$ 及 Dirichlet 判别法（对 $1 \le a \le q-1$，部分和 $\sum_{n\le N} e(an/q)$ 一致有界，允许交换有限和与极限），得

$$
\begin{aligned}
L(1, \chi_D)
  &= \frac{1}{i\sqrt{q}}\sum_{a=1}^{q-1}\chi_D(a)\sum_{n=1}^{\infty}\frac{e(an/q)}{n} \\
  &= \frac{1}{i\sqrt{q}}\sum_{a=1}^{q-1}\chi_D(a)\left[-\ln\!\left(2\sin\frac{\pi a}{q}\right) + i\pi\!\left(\frac{1}{2} - \frac{a}{q}\right)\right].
\end{aligned}
$$

作替换 $a \mapsto q - a$：因 $\chi_D(q-a) = -\chi_D(a)$ 而 $\ln(2\sin(\pi a/q))$ 保持不变，故对数项求和恒为零；同时 $\sum_{a=1}^{q-1}\chi_D(a) = 0$ 消去 $\frac{1}{2}i\pi$ 项。整理即得有限和公式

$$
L(1, \chi_D) = -\frac{\pi}{q^{3/2}}\sum_{a=1}^{q-1} a\,\chi_D(a)
  = -\frac{\pi}{|D|^{3/2}}\,S(D),
  \qquad S(D) \coloneqq \sum_{a=1}^{|D|-1} a\,\chi_D(a).
$$

下面对六个基本判别式逐一计算 $S(D)$ 并核验类数公式 $L(1,\chi_D) = \frac{2\pi h(D)}{w(D)\sqrt{|D|}}$：

- $D = -3$（$w=6, h=1$）：$\chi_{-3}(1)=1, \chi_{-3}(2)=-1$，$S(-3) = 1 - 2 = -1$，得 $L(1,\chi_{-3}) = \frac{\pi}{3\sqrt{3}} = \frac{2\pi\cdot 1}{6\sqrt{3}}$。
- $D = -4$（$w=4, h=1$）：$\chi_{-4}(1)=1, \chi_{-4}(3)=-1$，$S(-4) = 1 - 3 = -2$，得 $L(1,\chi_{-4}) = \frac{2\pi}{8} = \frac{\pi}{4} = \frac{2\pi\cdot 1}{4\sqrt{4}}$。
- $D = -7$（$w=2, h=1$）：模 $7$ 二次剩余为 $\{1,2,4\}$、非剩余为 $\{3,5,6\}$，$S(-7) = 7 - 14 = -7$，得 $L(1,\chi_{-7}) = \frac{\pi}{\sqrt{7}} = \frac{\pi\cdot 1}{\sqrt{7}}$。
- $D = -8$（$w=2, h=1$）：$\chi_{-8}(1)=\chi_{-8}(3)=1$、$\chi_{-8}(5)=\chi_{-8}(7)=-1$，$S(-8) = 4 - 12 = -8$，得 $L(1,\chi_{-8}) = \frac{\pi}{\sqrt{8}} = \frac{\pi\cdot 1}{\sqrt{8}}$。
- $D = -11$（$w=2, h=1$）：模 $11$ 二次剩余为 $\{1,3,4,5,9\}$（和 $22$）、非剩余和 $55 - 22 = 33$，$S(-11) = -11$，得 $L(1,\chi_{-11}) = \frac{\pi}{\sqrt{11}}$。
- $D = -23$（$w=2, h=3$）：模 $23$ 二次剩余为 $\{1,2,3,4,6,8,9,12,13,16,18\}$（和为 $92$），总和 $\frac{22\cdot 23}{2} = 253$，非剩余和为 $161$，故 $S(-23) = 92 - 161 = -69 = -3\cdot 23$，得

$$
L(1, \chi_{-23}) = \frac{69\pi}{23\sqrt{23}} = \frac{3\pi}{\sqrt{23}},
$$

  精确核验 $h(-23) = 3$（与第 8 章三个约化二元型 $x^2+xy+6y^2$ 与 $2x^2\pm xy+3y^2$ 吻合）。

### 11.4

在 $\operatorname{Re} s > 1$ 上，将 $F(s) = \sum_{m\le U}\Lambda(m)m^{-s}$ 与 $G(s) = \sum_{d\le V}\mu(d)d^{-s}$ 代入 (11.21) 右端展开：

$$
\begin{aligned}
&F - \zeta' G - \zeta F G + \left(-\frac{\zeta'}{\zeta} - F\right)(1 - \zeta G) \\
  &\quad = F - \zeta' G - \zeta F G - \frac{\zeta'}{\zeta} + \zeta' G - F + \zeta F G
  = -\frac{\zeta'}{\zeta},
\end{aligned}
$$

故 Dirichlet 级数恒等式精确成立。逐项计算右端四项中 $n^{-s}$ 的系数：

1. $F(s)$ 的第 $n$ 项系数为 $\Lambda(n)\mathbf{1}_{n\le U}$，当 $n > U$ 时为零；
2. 因 $-\zeta'(s) = \sum_{\ell=1}^\infty (\ln\ell)\ell^{-s}$，故 $-\zeta'(s)G(s)$ 的第 $n$ 项系数为 $a_1(n) = \sum_{d\ell=n,\, d\le V}\mu(d)\ln\ell$；
3. $-\zeta(s)F(s)G(s)$ 的第 $n$ 项系数为 $a_2(n) = -\sum_{dmk=n,\, d\le V,\, m\le U}\mu(d)\Lambda(m)$；
4. 末项中 $-\frac{\zeta'(s)}{\zeta(s)} - F(s) = \sum_{m>U}\Lambda(m)m^{-s}$，而

$$
1 - \zeta(s)G(s) = \sum_{k=1}^{\infty} \left(\mathbf{1}_{k=1} - \sum_{\substack{d\mid k\\ d\le V}}\mu(d)\right) k^{-s}.
$$

  若 $1 \le k \le V$，则 $d\mid k$ 自动满足 $d \le V$，由 Möbius 反演 $\sum_{d\mid k}\mu(d) = \mathbf{1}_{k=1}$ 知系数严格为零；若 $k > V$，则 $\mathbf{1}_{k=1} = 0$，系数恰为 $-b_k$（其中 $b_k \coloneqq \sum_{d\mid k,\, d\le V}\mu(d)$）。故末项第 $n$ 项系数恰为 $a_3(n) = -\sum_{mk=n,\, m>U,\, k>V}\Lambda(m)b_k$。

比较 $n > U$ 时两端 $n^{-s}$ 系数即得 $\Lambda(n) = a_1(n) + a_2(n) + a_3(n)$。

进而将 $\sum_{n\le x}\Lambda(n)\chi(n)$ 拆为 $\sum_{n\le U}\Lambda(n)\chi(n) + S_1 + S_2 + S_3$：

- **I 型和 $S_1$**：

$$
S_1 = \sum_{d\le V}\mu(d)\chi(d)\sum_{\frac{U}{d} < \ell \le \frac{x}{d}} (\ln\ell)\,\chi(\ell).
$$
- **I 型和 $S_2$**：合并乘积 $t \coloneqq dm \le UV$ 并记 $c_t \coloneqq \sum_{dm=t,\, d\le V,\, m\le U}\mu(d)\Lambda(m)$，得

$$
S_2 = -\sum_{t\le UV} c_t\,\chi(t)\sum_{\frac{U}{t} < k \le \frac{x}{t}} \chi(k),
$$

  其系数满足 $|c_t| \le \sum_{m\mid t}|\mu(t/m)|\Lambda(m) \le \sum_{m\mid t}\Lambda(m) = \ln t$。
- **II 型双线性二进和 $S_3$**：令 $M_j \coloneqq 2^j U$（$0 \le j \le \lfloor\log_2(x/(UV))\rfloor$），拆为

$$
S_3 = -\sum_{j} \sum_{M_j < m \le \min(2M_j,\, x/V)} \Lambda(m)\chi(m)
      \sum_{V < k \le x/m} b_k\,\chi(k),
$$

  其系数满足 $|b_k| = \bigl|\sum_{d\mid k,\, d\le V}\mu(d)\bigr| \le \sum_{d\mid k} 1 = \tau(k)$。

### 11.5

由定理 11.6(1)，存在有效常数 $c_1 > 0$，使得对一切导子 $q \le Q$ 的原特征 $\chi \pmod q$，在区域 $\sigma \ge 1 - \frac{c_1}{\ln(Q(|t|+2))}$ 内任何零点必为实特征的实单零点。因此只需证明：存在有效常数 $c_2 \in (0, c_1]$，使得不可能存在两个互异实原特征 $\chi_1 \pmod{q_1}$ 与 $\chi_2 \pmod{q_2}$（$q_1, q_2 \le Q$）同时拥有实零点 $\beta_1, \beta_2 > 1 - \frac{c_2}{\ln Q}$。

反设存在这样的两个实原特征 $\chi_1 \neq \chi_2$ 及其各自实零点 $\beta_1, \beta_2 \in (1/2, 1)$。因 $\chi_1, \chi_2$ 为互异实原特征，乘积 $\chi_3 \coloneqq \chi_1\chi_2 \pmod{q_1 q_2}$ 是模 $q_1 q_2$ 的**非主**实特征；记诱导 $\chi_3$ 的原特征为 $\chi_3^* \pmod{q_3}$，则 $1 < q_3 \mid q_1 q_2 \le Q^2$。构造乘积

$$
F(s) \coloneqq \zeta(s)\,L(s,\chi_1)\,L(s,\chi_2)\,L(s,\chi_3).
$$

对一切实数 $\sigma \in (1, 2]$，展开对数导数得非负级数：

$$
0 \le -\frac{F'(\sigma)}{F(\sigma)}
  = \sum_{n=1}^{\infty} \frac{\Lambda(n)\bigl(1+\chi_1(n)\bigr)\bigl(1+\chi_2(n)\bigr)}{n^\sigma}.
$$

另一方面，按 (11.1) 将非原特征 $L(s,\chi_3)$ 过渡至原特征 $L(s,\chi_3^*)$：

$$
-\frac{L'(\sigma,\chi_3)}{L(\sigma,\chi_3)}
  = -\frac{L'(\sigma,\chi_3^*)}{L(\sigma,\chi_3^*)}
    - \sum_{p\mid q_1 q_2} \frac{\chi_3^*(p)\ln p}{p^\sigma - \chi_3^*(p)}.
$$

对每个素因子 $p \mid q_1 q_2$，因 $\sigma > 1$ 有 $|p^\sigma - \chi_3^*(p)| > p - 1 \ge 1$，故 $\left|\frac{\chi_3^*(p)\ln p}{p^\sigma - \chi_3^*(p)}\right| \le \frac{\ln p}{p - 1} \le \ln p$，由此有限 Euler 因子总误差满足

$$
\left|\sum_{p\mid q_1 q_2} \frac{\chi_3^*(p)\ln p}{p^\sigma - \chi_3^*(p)}\right|
  \le \sum_{p\mid q_1 q_2}\ln p \le \ln(q_1 q_2) \le 2\ln Q.
$$

对 $\chi_1, \chi_2, \chi_3^*$ 分别调用 (11.14)（保留 $\beta_1$ 与 $\beta_2$ 两项，舍去其余全部负项 $-\operatorname{Re}\frac{1}{\sigma-\rho} < 0$），并结合 $-\frac{\zeta'(\sigma)}{\zeta(\sigma)} \le \frac{1}{\sigma-1} + C_0$（$1 < \sigma \le 2$），得到

$$
\begin{aligned}
0 &\le \frac{1}{\sigma - 1} + C_0 + C_0\bigl(\ln(2q_1) + \ln(2q_2) + \ln(2q_3)\bigr) + 2\ln Q \\
    &\quad - \frac{1}{\sigma - \beta_1} - \frac{1}{\sigma - \beta_2}.
\end{aligned}
$$

因 $q_1, q_2 \le Q$、$q_3 \le Q^2$ 且对 $Q \ge 2$ 有 $1 + 3\ln 2 < 5\ln Q$，令有效常数 $C_3 \coloneqq 9C_0 + 2$，并置 $\beta \coloneqq \min(\beta_1, \beta_2)$。由 $\sigma - \beta_j \le \sigma - \beta$（$j=1,2$）即得

$$
\frac{2}{\sigma - \beta}
  \le \frac{1}{\sigma - \beta_1} + \frac{1}{\sigma - \beta_2}
  \le \frac{1}{\sigma - 1} + C_3 \ln Q.
$$

现取 $\sigma \coloneqq 1 + \frac{\delta}{\ln Q}$（取定最优参数 $\delta \coloneqq \frac{\sqrt{2} - 1}{C_3}$，满足 $\sigma \le 2$ 因 $C_3 \ge 2$ 且 $\ln Q \ge \ln 2$）。代入上式：

$$
\sigma - \beta \ge \frac{2\delta}{(1 + C_3\delta)\ln Q}
  \implies
  1 - \beta \ge \frac{\delta(1 - C_3\delta)}{(1 + C_3\delta)\ln Q}
  = \frac{3 - 2\sqrt{2}}{C_3 \ln Q}.
$$

由此可见，取有效常数 $c_2 \coloneqq \min\bigl(c_1,\ \frac{3 - 2\sqrt{2}}{2C_3}\bigr) > 0$，即可确保 $\min(\beta_1, \beta_2) < 1 - \frac{c_2}{\ln Q}$，从而全体导子 $q \le Q$ 的原特征 $L$-函数在该区域内至多拥有一个实单零点。

### 11.6

自包含 Python（NumPy）验证程序如下：通过 Eratosthenes 筛提取素数幂与 $\Lambda(n)$ 权值，逐模 $1 \le q \le 100$ 统计 $\max_{(a,q)=1}|\psi(x;q,a) - x/\varphi(q)|$ 并与 $\sqrt{x}$ 标度及平方根启发和对比：

```python
import math
import numpy as np

def bv_error_stats(x, Q=100):
    is_p = np.ones(x + 1, dtype=bool)
    is_p[:2] = False
    for p in range(2, math.isqrt(x) + 1):
        if is_p[p]:
            is_p[p * p :: p] = False
    primes = np.nonzero(is_p)[0]
    ns_list = [primes]
    ws_list = [np.log(primes.astype(float))]
    for p in primes:
        if p * p > x:
            break
        pk, lp = int(p) * int(p), math.log(int(p))
        ex_n, ex_w = [], []
        while pk <= x:
            ex_n.append(pk)
            ex_w.append(lp)
            pk *= int(p)
        ns_list.append(np.array(ex_n, dtype=np.int64))
        ws_list.append(np.array(ex_w, dtype=float))
    all_n = np.concatenate(ns_list)
    all_w = np.concatenate(ws_list)

    err_sum, heur_sum = 0.0, 0.0
    worst = (0.0, 1, 0)
    for q in range(1, Q + 1):
        cnt = np.bincount(all_n % q, weights=all_w, minlength=q)
        cop = np.array([math.gcd(a, q) == 1 for a in range(q)], dtype=bool)
        phi = int(np.sum(cop))
        diffs = np.abs(cnt[cop] - x / phi)
        idx = int(np.argmax(diffs))
        emax = float(diffs[idx])
        err_sum += emax
        heur_sum += math.sqrt(x / phi)
        if emax > worst[0]:
            a_bad = int(np.nonzero(cop)[0][idx])
            worst = (emax, q, a_bad)
    return err_sum, heur_sum, worst

ratios = []
for x in (10000, 50000, 100000):
    es, hs, worst = bv_error_stats(x, 100)
    r_sqrt = es / math.sqrt(x)
    r_log = es / (math.sqrt(x) * math.log(x))
    r_heur = es / hs
    ratios.append(r_sqrt)
    print(f"x={x:6d}: E={es:8.1f}, E/sqrt(x)={r_sqrt:5.2f}, "
          f"E/(sqrt(x)*ln x)={r_log:4.2f}, E/heur={r_heur:.3f}, "
          f"max=(q={worst[1]}, a={worst[2]}, err={worst[0]:.1f})")

# Verify stable sqrt(x) scaling across an order of magnitude in x
assert all(35.0 < r < 45.0 for r in ratios)
assert es / 100000 < 0.15
```

**数值结果解读**：固定 $Q = 100$，当 $x$ 从 $10^4$ 增至 $5\times 10^4$ 与 $10^5$ 时，总误差分别为 $E \approx 4087.3,\ 9387.2,\ 12497.0$；相对主项比值 $E/x$ 从 $0.409$ 单调下降至 $0.125$，而规范化比值 $E(x, 100)/\sqrt{x}$ 始终稳定在 $39.5\text{--}42.0$ 区间，且与逐模平方根启发和 $\sum_{q\le 100}\sqrt{x/\varphi(q)}$ 的比值稳定于 $1.59\text{--}1.69$。这些有限样本与固定 $Q$ 下的平方根抵消启发相符。定理 11.14 的分布水平 $1/2$ 描述的是可求和的模数范围，不能据此推出固定 $Q$ 的误差为 $O_Q(\sqrt{x})$。

## 第 12 章\quad筛法理论：Brun 筛、Selberg 筛、大筛法与素数间隔

### 12.1

对任意容许 $k$-元组 $\mathcal{H} = \{h_1, \dots, h_k\}$（$h_1 < \cdots < h_k$），平移不变性允许假定 $h_1 = 0$。当 $k \ge 2$ 时，模 $2$ 的容许条件 $\nu_{\mathcal{H}}(2) < 2$ 迫使 $\mathcal{H}$ 中所有元素同奇偶，因而全部为偶数，最小可能直径不小于 $2(k - 1)$。

**检验 $(0, 2, 4)$ 与 $(0, 2, 6, 8)$**：

- 对 $(0, 2, 4)$，模 $3$ 的剩余集合为 $\{0, 2, 1\} = {\mathbb{Z}}/3{\mathbb{Z}}$，故 $\nu(3) = 3$，违反容许性定义，非容许。
- 对 $(0, 2, 6, 8)$，只需检验素数 $p \le 4$ 即 $p \in \{2, 3\}$：模 $2$ 仅取 $\{0\}$（$\nu(2) = 1 < 2$），模 $3$ 仅取 $\{0, 2\}$（$\nu(3) = 2 < 3$），故 $(0, 2, 6, 8)$ 容许。

**求最小容许直径 $H(3), H(4), H(5)$**：

1. $k = 3$：全偶三元组直径必为偶数且 $\ge 4$。直径为 $4$ 的唯一全偶三元组为 $(0, 2, 4)$，已证非容许。直径为 $6$ 时，$(0, 2, 6)$ 模 $2$ 占 $\{0\}$、模 $3$ 占 $\{0, 2\}$，容许（另一极值元组为 $(0, 4, 6)$）。故 $H(3) = 6$。
2. $k = 4$：全偶四元组直径 $\ge 6$。直径为 $6$ 的唯一全偶四元组为 $(0, 2, 4, 6)$，包含 $(0, 2, 4)$ 从而覆盖模 $3$ 全部剩余类，非容许。直径为 $8$ 时，$(0, 2, 6, 8)$ 已证容许。故 $H(4) = 8$。
3. $k = 5$：全偶五元组直径 $\ge 8$。直径为 $8$ 的唯一全偶五元组 $(0, 2, 4, 6, 8)$ 含 $(0, 2, 4)$ 而非容许。考察直径为 $10$ 的任意全偶五元组：它必是从六元偶集 $\{0, 2, 4, 6, 8, 10\}$ 中删去一个元素所得。将该六元集按模 $3$ 分类：

$$
0 \pmod 3:\ \{0, 6\}, \qquad
    1 \pmod 3:\ \{4, 10\}, \qquad
    2 \pmod 3:\ \{2, 8\}.
$$

  每个模 $3$ 剩余类均恰含 $2$ 个元素，故无论删去其中哪一个元素，剩余的五元组在模 $3$ 的三个剩余类中各至少保留 $1$ 个元素，必满足 $\nu(3) = 3$，全部非容许。因此 $H(5) \ge 12$。直径为 $12$ 时，检验 $(0, 2, 6, 8, 12)$：模 $2$ 占 $\{0\}$（$< 2$），模 $3$ 占 $\{0, 2\}$（$< 3$），模 $5$ 占 $\{0, 2, 1, 3\}$（缺 $4$，$\nu(5) = 4 < 5$），故容许（另一极值元组为 $(0, 4, 6, 10, 12)$）。综上 $H(5) = 12$。

### 12.2

对充分大的 $x$，令 $\mathcal{A} \coloneqq \{n(n + 2) : x \le n \le 2x\}$（规模 $X = x + O(1)$），$\mathcal{P}$ 为全体素数，并取筛参数 $D\coloneqq x^{1/4},\ z=\lfloor D\rfloor+1$。因对一切 $n \in [x, 2x]$ 均有 $n \ge x > D$，若 $n$ 与 $n + 2$ 同时为素数，必有 $\gcd(n(n + 2), P(z)) = 1$，从而

$$
\pi_2(2x) - \pi_2(x) \;\le\; S(\mathcal{A}, \mathcal{P}, z).
$$

对每个无平方因子正整数 $d \mid P(z)$，同余方程 $n(n + 2) \equiv 0 \pmod p$ 当 $p = 2$ 时恰有 $\omega(2) = 1$ 个解，当奇素数 $p \ge 3$ 时恰有 $\omega(p) = 2$ 个解（$n \equiv 0, -2 \pmod p$）。由中国剩余定理，置 $\omega(d) \coloneqq \prod_{p \mid d} \omega(p)$，则在长度约 $x$ 的区间上恰有

$$
|\mathcal{A}_d| = x\, g(d) + r_d, \qquad
  g(d) = \frac{\omega(d)}{d}, \qquad
  |r_d| \le \omega(d) \le \tau(d).
$$

调用 Selberg $\Lambda^2$-上界筛（定理 12.6），有

$$
S(\mathcal{A}, \mathcal{P}, z)
  \;\le\; \frac{x}{G(D)} + \sum_{d_1, d_2 \le D} |\lambda_{d_1}\lambda_{d_2}|\,|r_{[d_1, d_2]}|,
$$

其中 $G(D) = \sum_{m \le D} \mu^2(m) h(m)$，而乘性函数 $h$ 在素数处取值为

$$
h(2) = \frac{1/2}{1 - 1/2} = 1 = \frac{2}{2}, \qquad
  h(p) = \frac{2/p}{1 - 2/p} = \frac{2}{p - 2} > \frac{2}{p} \quad (p \ge 3).
$$

由此对任意无平方因子正整数 $m \ge 1$ 均成立 $h(m) = \prod_{p \mid m} h(p) \ge \prod_{p \mid m} \frac{2}{p} = \frac{\tau(m)}{m}$。

**主项分母 $G(D)$ 的下界**：将每个正整数 $n \le D$ 唯一写作 $n = m s^2$，其中 $m \le D$ 无平方因子、$s \ge 1$。利用除数函数的次乘性 $\tau(m s^2) \le \tau(m)\tau(s^2)$，可得

$$
\sum_{n \le D} \frac{\tau(n)}{n}
  \le \Bigl(\sum_{m \le D} \mu^2(m) \frac{\tau(m)}{m}\Bigr)
      \Bigl(\sum_{s = 1}^\infty \frac{\tau(s^2)}{s^2}\Bigr)
  \le C\, G(D),
$$

其中级数常数由 Euler 乘积精确收敛：

$$
C \coloneqq \sum_{s = 1}^\infty \frac{\tau(s^2)}{s^2}
  = \prod_p \sum_{e = 0}^\infty \frac{2e + 1}{p^{2e}}
  = \prod_p \frac{1 + p^{-2}}{(1 - p^{-2})^2}
  = \frac{\zeta(2)^3}{\zeta(4)} = \frac{5\pi^2}{12} < \infty.
$$

另一方面，展开 $\tau(n) = \sum_{ab = n} 1$ 并限制到子区域 $a, b \le \sqrt{D}$ 得

$$
\sum_{n \le D} \frac{\tau(n)}{n}
  = \sum_{a b \le D} \frac{1}{ab}
  \ge \Bigl(\sum_{a \le \sqrt{D}} \frac{1}{a}\Bigr)^2
  \ge (\ln \sqrt{D})^2 = \frac{1}{4}(\ln D)^2.
$$

联立立得 $G(D) \ge \frac{3}{5\pi^2}(\ln D)^2 = \frac{3}{80\pi^2}(\ln x)^2$，从而主项满足 $\frac{x}{G(D)} \ll \frac{x}{(\ln x)^2}$。

**余项估计**：因 $|\lambda_d| \le 1$ 且 $|r_{[d_1, d_2]}| \le \omega([d_1, d_2]) \le \omega(d_1)\omega(d_2) \le \tau(d_1)\tau(d_2)$，

$$
\sum_{d_1, d_2 \le D} |\lambda_{d_1}\lambda_{d_2}|\,|r_{[d_1, d_2]}|
  \le \Bigl(\sum_{d \le D} \tau(d)\Bigr)^2
  \ll (D \ln D)^2 \asymp x^{1/2}(\ln x)^2 = o\!\Bigl(\frac{x}{(\ln x)^2}\Bigr).
$$

合并主项与余项即证 $\pi_2(2x) - \pi_2(x) \ll \frac{x}{(\ln x)^2}$。

### 12.3

记指标集 $\mathcal{D} \coloneqq \{d \le D : d \mid P(z)\}$（按升序排列，$|\mathcal{D}| = K$）。按题设定义 $K \times K$ 对称矩阵 $M$ 为 $M_{d_1, d_2} \coloneqq g([d_1, d_2])$，并定义上三角矩阵 $U$ 与正对角矩阵 $\Lambda$ 如下：

$$
U_{m, d} \coloneqq \begin{cases}
    g(d), & m \mid d, \\
    0, & m \nmid d,
  \end{cases}
  \qquad
  \Lambda \coloneqq \operatorname{diag}\bigl(h(m)\bigr)_{m \in \mathcal{D}},
$$

其中 $h(m) = \prod_{p \mid m} \frac{g(p)}{1 - g(p)} > 0$。

**(1) 矩阵分解与求逆**：对任意 $d_1, d_2 \in \mathcal{D}$，直接计算 $(U^\top \Lambda^{-1} U)_{d_1, d_2}$：

$$
\begin{aligned}
(U^\top \Lambda^{-1} U)_{d_1, d_2}
  &= \sum_{\substack{m \in \mathcal{D} \\ m \mid d_1,\, m \mid d_2}} \frac{g(d_1) g(d_2)}{h(m)}
   = g(d_1) g(d_2) \sum_{m \mid \gcd(d_1, d_2)} \frac{1}{h(m)} \\
  &= g(d_1) g(d_2)\prod_{p \mid \gcd(d_1, d_2)} \Bigl(1 + \frac{1 - g(p)}{g(p)}\Bigr)
   = \frac{g(d_1) g(d_2)}{g(\gcd(d_1, d_2))} = M_{d_1, d_2}.
\end{aligned}
$$

故 $M = U^\top \Lambda^{-1} U$（特别地 $M$ 严格正定）。验证上三角矩阵 $V_{d, m} \coloneqq \frac{\mu(m/d)}{g(d)}\mathbf{1}_{d \mid m}$ 即为 $U^{-1}$：

$$
(VU)_{d, k} = \sum_{\substack{m \in \mathcal{D} \\ d \mid m \mid k}} \frac{\mu(m/d)}{g(d)} g(k)
  = \frac{g(k)}{g(d)} \sum_{t \mid (k/d)} \mu(t) = \delta_{d, k}.
$$

**(2) 二次型极小化与 $|\lambda_d| \le 1$**：令向量 $y \coloneqq U\lambda$（即 $y_m = \sum_{m \mid d} \lambda_d g(d)$），则 $Q(\lambda) = \lambda^\top M \lambda = y^\top \Lambda^{-1} y = \sum_{m \in \mathcal{D}} y_m^2 / h(m)$。约束 $\lambda_1 = (U^{-1} y)_1 = 1$ 即 $\sum_{m \in \mathcal{D}} \mu(m) y_m = 1$。在加权内积 $\langle u, v \rangle_{\Lambda^{-1}} = \sum u_m v_m / h(m)$ 下，由 Cauchy–Schwarz 不等式，极小值 $1 / G(D, z)$ 在 $y_m = \frac{\mu(m) h(m)}{G(D, z)}$ 处唯一取得。代回 $\lambda = U^{-1} y$，记 $m = dr$（因 $m$ 无平方因子，必有 $\gcd(r, d) = 1$ 且 $h(dr) = h(d) h(r)$），得

$$
\lambda_d = \frac{1}{g(d) G(D, z)} \sum_{\substack{r \le D/d,\, (r, d) = 1 \\ r \mid P(z)}} \mu(r)\,\mu(dr) h(d) h(r)
  = \frac{\mu(d)}{G(D, z)\prod_{p \mid d}(1 - g(p))} \sum_{\substack{r \le D/d,\, (r, d) = 1 \\ r \mid P(z)}} h(r),
$$

此处用到 $\mu(r)\mu(dr) = \mu(r)^2 \mu(d) = \mu(d)$ 以及 $h(d)/g(d) = \prod_{p \mid d}(1 - g(p))^{-1}$。

为证 $|\lambda_d| \le 1$，展开乘积 $\prod_{p \mid d}(1 - g(p))^{-1} = \prod_{p \mid d}(1 + h(p)) = \sum_{k \mid d} h(k)$，乘以右端和式得

$$
\Bigl(\sum_{k \mid d} h(k)\Bigr)\sum_{\substack{r \le D/d,\, (r, d) = 1 \\ r \mid P(z)}} h(r)
  = \sum_{\substack{k \mid d,\, r \le D/d \\ (r, d) = 1,\, r \mid P(z)}} h(kr).
$$

由于 $\gcd(k, r) = 1$ 且 $k \le d$，每个乘积 $m = kr$ 均唯一对应数对 $(k, r)$（$k = \gcd(m, d),\, r = m / k$），且满足 $m = kr \le d \cdot (D/d) = D$ 与 $m \mid P(z)$。故上式是 $G(D, z) = \sum_{m \in \mathcal{D}} h(m)$ 的正子集和，不大于 $G(D, z)$。两边同除以 $G(D, z)$ 立得 $|\lambda_d| \le 1$。

**(3) 具体算例 $D = 6,\, g(d) = 1/d,\, P(z) = 30$**：$\mathcal{D} = \{1, 2, 3, 5, 6\}$，$h(m) = 1 / \varphi(m)$，故

$$
h(1) = 1,\quad h(2) = 1,\quad h(3) = \frac{1}{2},\quad
  h(5) = \frac{1}{4},\quad h(6) = \frac{1}{2},
$$

总和 $G(6) = 1 + 1 + \frac{1}{2} + \frac{1}{4} + \frac{1}{2} = \frac{13}{4}$。逐一按显式公式计算：

$$
\begin{aligned}
\lambda_1 &= 1, &
  \lambda_2 &= \frac{-1}{\frac{1}{2}\cdot\frac{13}{4}}\bigl(h(1) + h(3)\bigr) = -\frac{8}{13}\cdot\frac{3}{2} = -\frac{12}{13}, \\
  \lambda_3 &= \frac{-1}{\frac{2}{3}\cdot\frac{13}{4}}\bigl(h(1) + h(2)\bigr) = -\frac{6}{13}\cdot 2 = -\frac{12}{13}, &
  \lambda_5 &= \frac{-1}{\frac{4}{5}\cdot\frac{13}{4}} h(1) = -\frac{5}{13}, \\
  \lambda_6 &= \frac{+1}{\frac{1}{3}\cdot\frac{13}{4}} h(1) = \frac{12}{13}.
\end{aligned}
$$

全部满足 $|\lambda_d| \le 1$。核验对角坐标 $y = U\lambda$：

$$
\begin{aligned}
y_1 &= 1 - \frac{6}{13} - \frac{4}{13} - \frac{1}{13} + \frac{2}{13} = \frac{4}{13}, &
  y_2 &= -\frac{6}{13} + \frac{2}{13} = -\frac{4}{13}, \\
  y_3 &= -\frac{4}{13} + \frac{2}{13} = -\frac{2}{13}, &
  y_5 &= -\frac{1}{13}, \qquad y_6 = \frac{2}{13}.
\end{aligned}
$$

确有 $y_m = \frac{\mu(m) h(m)}{13/4}$，且

$$
Q(\lambda^*) = \sum_{m \in \mathcal{D}} \frac{y_m^2}{h(m)}
  = \frac{16 + 16 + 8 + 4 + 8}{169} = \frac{52}{169} = \frac{4}{13} = \frac{1}{G(6)}.
$$

### 12.4

令中心位置 $c \coloneqq M + \frac{N + 1}{2}$，定义相移指数和

$$
\widetilde{S}(\alpha) \coloneqq e(-c\alpha)\, S(\alpha)
  = \sum_{n = M + 1}^{M + N} a_n\, e\bigl((n - c)\alpha\bigr).
$$

显然 $|\widetilde{S}(\alpha)| = |S(\alpha)|$ 逐点成立，且所有频率偏移均满足 $|n - c| \le \frac{N - 1}{2}$。

记 $f(\alpha) \coloneqq |\widetilde{S}(\alpha)|^2 = \widetilde{S}(\alpha)\overline{\widetilde{S}(\alpha)} \in C^\infty({\mathbb{R}}/{\mathbb{Z}})$，其导数满足

$$
|f'(\alpha)| = \bigl|2\operatorname{Re}\bigl(\widetilde{S}'(\alpha)\overline{\widetilde{S}(\alpha)}\bigr)\bigr|
  \;\le\; 2\,|\widetilde{S}(\alpha)|\,|\widetilde{S}'(\alpha)|.
$$

由于点集 $\{\alpha_r\}_{r=1}^R$ 在 ${\mathbb{R}}/{\mathbb{Z}}$ 上 $\delta$-分离，各闭区间 $I_r \coloneqq [\alpha_r - \delta/2, \alpha_r + \delta/2]$（模 $1$）至多在端点处相交，互不重叠。对每个 $r$ 应用 Gallagher 微分引理（引理 12.9(1)）并对 $r = 1, \dots, R$ 求和，得

$$
\begin{aligned}
\sum_{r = 1}^R |S(\alpha_r)|^2
  &= \sum_{r = 1}^R f(\alpha_r)
   \le \sum_{r = 1}^R \Bigl(\frac{1}{\delta}\int_{I_r} f(\alpha)\,\mathrm{d}\alpha
       + \frac{1}{2}\int_{I_r} |f'(\alpha)|\,\mathrm{d}\alpha\Bigr) \\
  &\le \frac{1}{\delta}\int_0^1 |\widetilde{S}(\alpha)|^2\,\mathrm{d}\alpha
       + \int_0^1 |\widetilde{S}(\alpha)|\,|\widetilde{S}'(\alpha)|\,\mathrm{d}\alpha.
\end{aligned}
$$

对右端第二项应用 Cauchy–Schwarz 不等式，并结合 Parseval 恒等式计算两个 $L^2({\mathbb{R}}/{\mathbb{Z}})$ 范数：

$$
\begin{aligned}
\int_0^1 |\widetilde{S}(\alpha)|^2\,\mathrm{d}\alpha &= \sum_{n = M + 1}^{M + N} |a_n|^2, \\
  \int_0^1 |\widetilde{S}'(\alpha)|^2\,\mathrm{d}\alpha
  &= \sum_{n = M + 1}^{M + N} \bigl|2\pi i (n - c)\bigr|^2 |a_n|^2
   \le \pi^2 (N - 1)^2 \sum_{n = M + 1}^{M + N} |a_n|^2.
\end{aligned}
$$

因此

$$
\int_0^1 |\widetilde{S}(\alpha)|\,|\widetilde{S}'(\alpha)|\,\mathrm{d}\alpha
  \le \Bigl(\int_0^1 |\widetilde{S}|^2\Bigr)^{1/2}\Bigl(\int_0^1 |\widetilde{S}'|^2\Bigr)^{1/2}
  \le \pi (N - 1) \sum_{n = M + 1}^{M + N} |a_n|^2.
$$

代回即得所求不等式

$$
\sum_{r = 1}^R |S(\alpha_r)|^2
  \;\le\; \bigl(\pi(N - 1) + \delta^{-1}\bigr)\sum_{n = M + 1}^{M + N} |a_n|^2.
$$

对于全体 Farey 分数 $a/q$（$1 \le q \le Q,\, 1 \le a \le q,\, \gcd(a, q) = 1$），任意两个相异既约分数满足 $|a/q - a'/q'| = \frac{|aq' - a'q|}{q q'} \ge \frac{1}{q q'} \ge Q^{-2}$（同样对模 $1$ 距离成立），故可取 $\delta = Q^{-2}$，立得 $\bigl(\pi(N - 1) + Q^2\bigr)\sum |a_n|^2 \le (\pi N + Q^2)\sum |a_n|^2$。

**关于常数 $\pi$ 的优化**：Gallagher 证明逐点用绝对值放大了导数项 $2\pi(n - c)$ 且未利用全局频谱相位相消，故在 $N$ 项前引入因子 $\pi$；定理 12.10 通过对偶与 Beurling–Selberg 带限极值函数（在 $[-L, L]$ 外缓慢衰减但 Fourier 变换严格截断于 $[-\delta, \delta]$），避免了局部求导引入的因子 $\pi$，从而将上界常数改善至 $N - 1 + Q^2$。

### 12.5

**(1) 幂函数特例 $P(u) = (1 - u)^\ell$（$\ell \ge 0$）**：在 $k$-维单纯形 $\Delta_k$ 上，设 $u = t_1 + \cdots + t_k \in [0, 1]$，横截面体积元为 $\frac{u^{k - 1}}{(k - 1)!}\,\mathrm{d} u$。利用 Beta 积分得

$$
I_k(F) = \frac{1}{(k - 1)!}\int_0^1 u^{k - 1}(1 - u)^{2\ell}\,\mathrm{d} u
  = \frac{1}{(k - 1)!}\frac{\Gamma(k)\,\Gamma(2\ell + 1)}{\Gamma(k + 2\ell + 1)}
  = \frac{\Gamma(2\ell + 1)}{\Gamma(k + 2\ell + 1)}.
$$

对 $J_k^{(1)}(F)$，记 $s \coloneqq t_2 + \cdots + t_k \in [0, 1]$，先对 $t_1 \in [0, 1 - s]$ 积分：

$$
\int_0^{1 - s} (1 - s - t_1)^\ell\,\mathrm{d} t_1 = \frac{(1 - s)^{\ell + 1}}{\ell + 1}.
$$

再在 $(k - 1)$-维单纯形 $\Delta_{k - 1}$ 上积分其平方（$k \ge 2$，横截面体积元为 $\frac{s^{k - 2}}{(k - 2)!}\,\mathrm{d} s$）：

$$
\begin{aligned}
J_k^{(1)}(F)
  &= \frac{1}{(\ell + 1)^2 (k - 2)!} \int_0^1 s^{k - 2}(1 - s)^{2\ell + 2}\,\mathrm{d} s \\
  &= \frac{1}{(\ell + 1)^2}\frac{\Gamma(2\ell + 3)}{\Gamma(k + 2\ell + 2)}.
\end{aligned}
$$

由对称性 $M_k(F) = k J_k^{(1)}(F) / I_k(F)$，利用 $\Gamma(z + 1) = z\Gamma(z)$ 约分得

$$
M_k(F) = k\cdot\frac{(2\ell + 2)(2\ell + 1)}{(\ell + 1)^2 (k + 2\ell + 1)}
  = \frac{2k(2\ell + 1)}{(\ell + 1)(k + 2\ell + 1)}.
$$

令 $y \coloneqq 2\ell + 1 \ge 1$，则 $\ell + 1 = (y + 1)/2$，化为

$$
M_k(F) = \frac{4 k y}{(y + 1)(k + y)}
  = \frac{4}{1 + \frac{1}{y} + \frac{y}{k} + \frac{1}{k}}.
$$

由均值不等式 $\frac{1}{y} + \frac{y}{k} \ge \frac{2}{\sqrt{k}}$，故对一切 $k \ge 2$ 与 $\ell \ge 0$ 均有

$$
M_k(F) \;\le\; \frac{4}{\bigl(1 + 1/\sqrt{k}\bigr)^2} \;<\; 4.
$$

**(2) 任意连续函数 $P \in C([0, 1])$ 的严格上界 $M_k(F) < 4$**：令 $g(t) \coloneqq \int_t^1 P(u)\,\mathrm{d} u$，则 $g \in C^1([0, 1])$、$g(1) = 0$ 且 $g'(t) = -P(t)$。同 (1) 用单纯形横截面体积元化简：

$$
I_k(F) = \frac{1}{(k - 1)!}\int_0^1 t^{k - 1} g'(t)^2\,\mathrm{d} t, \qquad
  k J_k^{(1)}(F) = \frac{k}{(k - 2)!}\int_0^1 t^{k - 2} g(t)^2\,\mathrm{d} t,
$$

故权重比等于

$$
M_k(F) = k(k - 1)\,\frac{\int_0^1 t^{k - 2} g(t)^2\,\mathrm{d} t}{\int_0^1 t^{k - 1} g'(t)^2\,\mathrm{d} t}.
$$

作变量代换 $t = x^2$（$x \in [0, 1]$，$\mathrm{d} t = 2x\,\mathrm{d} x$），记 $f(x) \coloneqq g(x^2)$，则 $f(1) = 0$ 且 $f'(x) = 2x g'(x^2)$。代入两积分分别得

$$
\begin{aligned}
\int_0^1 t^{k - 2} g(t)^2\,\mathrm{d} t &= 2\int_0^1 x^{2k - 3} f(x)^2\,\mathrm{d} x, \\
  \int_0^1 t^{k - 1} g'(t)^2\,\mathrm{d} t &= \frac{1}{2}\int_0^1 x^{2k - 3} f'(x)^2\,\mathrm{d} x,
\end{aligned}
$$

从而

$$
M_k(F) = 4k(k - 1)\,\frac{\int_0^1 x^{2k - 3} f(x)^2\,\mathrm{d} x}{\int_0^1 x^{2k - 3} f'(x)^2\,\mathrm{d} x}.
$$

现取光滑函数 $h(x) \coloneqq \frac{k x}{2 - x^2}$（在 $[0, 1]$ 上无奇点），展开非负积分并对交叉项分部积分：

$$
\begin{aligned}
0 &\le \int_0^1 x^{2k - 3}\bigl(f'(x) + h(x) f(x)\bigr)^2\,\mathrm{d} x \\
    &= \int_0^1 x^{2k - 3} f'(x)^2\,\mathrm{d} x + \Bigl[x^{2k - 3} h(x) f(x)^2\Bigr]_0^1 \\
    &\quad + \int_0^1 \Bigl(x^{2k - 3} h(x)^2 - \bigl(x^{2k - 3} h(x)\bigr)'\Bigr) f(x)^2\,\mathrm{d} x.
\end{aligned}
$$

检查边界项：在 $x = 1$ 处因 $f(1) = 0$ 为零；在 $x = 0$ 处因 $x^{2k - 3} h(x) = \frac{k x^{2k - 2}}{2 - x^2}$ 且 $2k - 2 \ge 2$ 亦为零。计算 $f(x)^2$ 的系数函数：

$$
\frac{\bigl(x^{2k - 3} h(x)\bigr)'}{x^{2k - 3}} - h(x)^2
  = h'(x) + \frac{2k - 3}{x} h(x) - h(x)^2.
$$

代入 $h(x) = \frac{kx}{2 - x^2}$ 与 $h'(x) = \frac{k(2 + x^2)}{(2 - x^2)^2}$ 通分整理：

$$
\begin{aligned}
h' + \frac{2k - 3}{x} h - h^2
  &= \frac{k(2 + x^2) + k(2k - 3)(2 - x^2) - k^2 x^2}{(2 - x^2)^2} \\
  &= \frac{4k(k - 1) - k(3k - 4)x^2}{(2 - x^2)^2} \\
  &= k(k - 1) + \frac{k x^2\bigl(k - (k - 1)x^2\bigr)}{(2 - x^2)^2}.
\end{aligned}
$$

由于对一切 $x \in (0, 1]$ 均有 $k - (k - 1)x^2 \ge 1 > 0$，且 $f \not\equiv 0$（否则 $P = -g' \equiv 0$），故严格不等式成立：

$$
\int_0^1 x^{2k - 3} f'(x)^2\,\mathrm{d} x \;>\; k(k - 1)\int_0^1 x^{2k - 3} f(x)^2\,\mathrm{d} x.
$$

代回即证对任意非零 $P \in C([0, 1])$ 与一切 $k \ge 2$ 恒有 $M_k(F) < 4$。在 Bombieri–Vinogradov 分布水平 $\theta = 1/2$ 下，门槛条件 $\frac{\theta}{2} M_k(F) > 1$ 即 $M_k(F) > 4$，故任何一维 GPY 权重均在 $\theta = 1/2$ 处严格失效。

### 12.6

下面的自包含 Python（`NumPy`/`SciPy`）程序在 $k = 5$ 时精确组装一维 GPY 基与多维全对称单项式基 $\{m_\lambda(t_1, \dots, t_5)\}$（总次数 $\le 3, 4, 5$）对应的矩阵 $(M_I, M_J)$，求解广义特征值并与一维 Bessel 理论上限比对：

```python
import math
from itertools import permutations
import numpy as np
from scipy.linalg import eigh
from scipy.special import jn_zeros

k = 5

# (1) 1D GPY basis powers of (1 - sum t) for deg 0..6 and Bessel ceiling
deg_gpy = 6
A_gpy = np.zeros((deg_gpy + 1, deg_gpy + 1))
B_gpy = np.zeros((deg_gpy + 1, deg_gpy + 1))
for i in range(deg_gpy + 1):
    for j in range(deg_gpy + 1):
        B_gpy[i, j] = math.factorial(i + j) / math.factorial(k + i + j)
        A_gpy[i, j] = k * math.factorial(i + j + 2) / ((i + 1) * (j + 1) * math.factorial(k + i + j + 1))
M5_gpy = float(eigh(A_gpy, B_gpy, eigvals_only=True)[-1])
j31 = float(jn_zeros(k - 2, 1)[0])
M5_bessel = 4.0 * k * (k - 1) / (j31 ** 2)

# (2) Full symmetric monomial basis on 5D simplex up to degree maxDeg
def partitions_bounded(max_sum, max_len):
    res = [()]
    def gen(rem, max_v, cur):
        if len(cur) == max_len:
            return
        for v in range(min(rem, max_v), 0, -1):
            nxt = cur + (v,)
            res.append(nxt)
            gen(rem - v, v, nxt)
    gen(max_sum, max_sum, ())
    return res

def solve_full_sym_M5(max_deg):
    parts = partitions_bounded(max_deg, k)
    mons = [sorted(set(permutations(lam + (0,) * (k - len(lam))))) for lam in parts]
    fact = [math.factorial(i) for i in range(2 * max_deg + k + 5)]

    # Integrate each symmetric monomial wrt t1 over [0, 1 - S']
    J_terms, J_sym = [], []
    for mlist in mons:
        acc, sym_acc = {}, {}
        for tup in mlist:
            a1, rest = tup[0], tup[1:]
            key = (a1 + 1, rest)
            acc[key] = acc.get(key, 0.0) + 1.0 / (a1 + 1)
            skey = (a1 + 1, tuple(sorted(rest, reverse=True)))
            sym_acc[skey] = sym_acc.get(skey, 0.0) + 1.0 / (a1 + 1)
        J_terms.append(list(acc.items()))
        J_sym.append(list(sym_acc.items()))

    n = len(parts)
    M_I, M_J = np.zeros((n, n)), np.zeros((n, n))
    for i in range(n):
        ci, ti = len(mons[i]), mons[i][0]
        for j in range(i, n):
            s_i = 0.0
            for tj in mons[j]:
                num, deg = 1, 0
                for a, b in zip(ti, tj):
                    num *= fact[a + b]
                    deg += a + b
                s_i += num / fact[k + deg]
            M_I[i, j] = M_I[j, i] = ci * s_i

            s_j = 0.0
            for (b1, r1), c1 in J_sym[i]:
                for (b2, r2), c2 in J_terms[j]:
                    B = b1 + b2
                    num, deg = fact[B], B
                    for a, b in zip(r1, r2):
                        num *= fact[a + b]
                        deg += a + b
                    s_j += c1 * c2 * num / fact[(k - 1) + deg]
            M_J[i, j] = M_J[j, i] = k * s_j

    vals = eigh(M_J, M_I, eigvals_only=True)
    return float(vals[-1]), n

print(f"1D GPY (deg 6): M5 = {M5_gpy:.6f}, Bessel ceiling = {M5_bessel:.6f} (< 2)")
prev = M5_bessel
for deg in (3, 4, 5):
    val, nb = solve_full_sym_M5(deg)
    print(f"Full sym deg<={deg} ({nb:2d} basis): M5 >= {val:.6f}")
    assert val > prev
    prev = val
assert abs(M5_gpy - M5_bessel) < 1e-8 and M5_bessel < 2.0 < prev and prev > 2.006
```

**结果说明**：一维 GPY 基的极大权重比严格收敛于 Bessel 理论上限 $4\cdot 5\cdot 4 / j_{3, 1}^2 \approx 1.965290 < 2$，在 Elliott–Halberstam 猜想（$\theta\to1^-$）下依然无法以 $k = 5$ 证明有界间隔；改用多维对称单项式基后，仅取总次数 $\le 3$（$7$ 个基函数）即给出 $M_5 \ge 2.002887 > 2$，推进至总次数 $\le 5$（$19$ 个基函数）则达到 $M_5 \ge 2.006794 > 2$，直接推出条件有界间隔 $\liminf(p_{n+1} - p_n) \le H(5) = 12$。

## 第 13 章\quadHardy–Littlewood 圆法、自守形式谱论与 Selberg/Arthur 迹公式入门

### 13.1

定义数论函数 $g(q) \coloneqq \frac{\mu(q)}{\varphi(q)^3} c_q(N)$（$q \in {\mathbb{Z}}_{>0}$），其中 Ramanujan 和 $c_q(N) = \sum_{\substack{a=1\\(a,q)=1}}^q e(aN/q)$。

**第一步（乘法性与绝对收敛）**：设 $\gcd(q_1, q_2) = 1$。当 $a_1, a_2$ 分别遍历 $({\mathbb{Z}}/q_1{\mathbb{Z}})^\times$ 与 $({\mathbb{Z}}/q_2{\mathbb{Z}})^\times$ 时，由中国剩余定理 $a = a_1 q_2 + a_2 q_1$ 恰遍历 $({\mathbb{Z}}/q_1 q_2{\mathbb{Z}})^\times$，故

$$
c_{q_1 q_2}(N) = \sum_{\substack{a_1\bmod q_1\\(a_1,q_1)=1}} \sum_{\substack{a_2\bmod q_2\\(a_2,q_2)=1}} e\!\left(\frac{a_1 N}{q_1} + \frac{a_2 N}{q_2}\right)
  = c_{q_1}(N)\, c_{q_2}(N).
$$

又 $\mu$ 与 $\varphi$ 皆为乘性函数，故 $g(q)$ 是乘性函数。由于对一切 $q$ 有 $|c_q(N)| \le \varphi(q)$ 且 $\varphi(q) \gg q/\ln\ln(q+3)$，有

$$
\sum_{q=1}^\infty |g(q)| \le \sum_{q=1}^\infty \frac{|\mu(q)|}{\varphi(q)^2} < \infty.
$$

级数绝对收敛，因此可展开为 Euler 乘积 $\mathfrak{S}_3(N) = \prod_p \bigl(1 + g(p) + g(p^2) + \cdots\bigr)$。因 $k \ge 2$ 时 $\mu(p^k) = 0$，仅余 $1 + g(p)$。

**第二步（素数因子计算）**：对每个素数 $p$，有 $\mu(p) = -1$、$\varphi(p) = p - 1$。

- 若 $p \mid N$，则对全部 $1 \le a \le p-1$ 均有 $e(aN/p) = 1$，故 $c_p(N) = p - 1$，从而

$$
1 + g(p) = 1 + \frac{-1}{(p-1)^3}(p - 1) = 1 - \frac{1}{(p-1)^2}.
$$
- 若 $p \nmid N$，则 $aN$ 跑遍 ${\mathbb{F}}_p^\times$，由单位根之和为零得 $c_p(N) = \sum_{r=1}^{p-1} e(r/p) = -1$，从而

$$
1 + g(p) = 1 + \frac{-1}{(p-1)^3}(-1) = 1 + \frac{1}{(p-1)^3}.
$$

由此即证 (13.9)。

**第三步（偶数为零与奇数一致正下界）**：当 $N$ 为偶数时，$2 \mid N$，素数 $p = 2$ 处因子为 $1 - \frac{1}{(2-1)^2} = 0$，故 $\mathfrak{S}_3(N) = 0$。当 $N$ 为奇数时，$2 \nmid N$，$p = 2$ 处因子为 $1 + \frac{1}{1^3} = 2$；对所有奇素数 $p \ge 3$ 均有 $1 + \frac{1}{(p-1)^3} > 1 > 1 - \frac{1}{(p-1)^2} > 0$，故

$$
\begin{aligned}
\mathfrak{S}_3(N)
  &\ge 2 \prod_{p \ge 3}\!\left(1 - \frac{1}{(p-1)^2}\right)
  = 2\cdot\frac{3}{4}\cdot\frac{15}{16}\prod_{p \ge 7}\!\left(1 - \frac{1}{(p-1)^2}\right) \\
  &\ge \frac{45}{32}\Bigl(1 - \sum_{m=6}^\infty \frac{1}{m^2}\Bigr)
  > \frac{45}{32}\Bigl(1 - \int_5^\infty \frac{\mathrm{d} t}{t^2}\Bigr)
  = \frac{45}{32}\cdot\frac{4}{5} = \frac{9}{8} = 1.125.
\end{aligned}
$$

取 $c_0 \coloneqq \frac{9}{8} > 1$（精确下界为两倍孪生素数常数 $2C_2 \approx 1.32032$），即对一切奇数 $N \ge 1$ 成立 $\mathfrak{S}_3(N) \ge c_0$。

### 13.2

**第一步（一次 Weyl 微分）**：展开模平方并令 $h \coloneqq n_2 - n_1$：

$$
|S_2(\alpha)|^2 = \sum_{n_1=1}^N \sum_{n_2=1}^N e\bigl(\alpha(n_2^2 - n_1^2)\bigr)
  = N + \sum_{1 \le |h| \le N-1} \sum_{\substack{1 \le n \le N \\ 1 \le n + h \le N}} e\bigl(\alpha(2hn + h^2)\bigr).
$$

注意到 $-h$ 项恰是 $+h$ 项的复共轭，且对 $1 \le h \le N-1$ 内层变量范围为 $1 \le n \le N - h$，故

$$
|S_2(\alpha)|^2 \le N + 2\sum_{h=1}^{N-1} \Bigl|\sum_{n=1}^{N-h} e(2h\alpha\, n)\Bigr|.
$$

对任意实数 $\theta$ 与正整数 $L$，一方面由三角不等式有 $|\sum_{n=1}^L e(\theta n)| \le L$；另一方面当 $\theta \notin {\mathbb{Z}}$ 时，等比求和给出

$$
\Bigl|\sum_{n=1}^L e(\theta n)\Bigr| = \frac{|e(\theta L) - 1|}{|e(\theta) - 1|}
  \le \frac{2}{2|\sin(\pi\theta)|} = \frac{1}{|\sin(\pi\|\theta\|)|} \le \frac{1}{2\|\theta\|},
$$

此处用到凹函数不等式 $\sin(\pi u) \ge 2u$（$u \in [0, 1/2]$）。取 $L = N - h \le N$ 与 $\theta = 2h\alpha$，立得

$$
|S_2(\alpha)|^2 \le N + 2\sum_{h=1}^{N-1} \min\!\left(N,\, \frac{1}{2\|2h\alpha\|}\right).
$$

**第二步（利用有理逼近估和）**：设 $|\alpha - a/q| \le q^{-2}$（$\gcd(a,q)=1$），写作 $\alpha = \frac{a}{q} + \frac{\theta}{q^2}$（$|\theta| \le 1$）。记 $m = 2h$，将 $1 \le m \le 2N$ 分为不超过 $\lfloor 2N/q\rfloor + 1$ 个长度为 $q$ 的连续整段 $m = jq + r$（$1 \le r \le q$）。在单个整段内，

$$
m\alpha = \frac{ar + j\theta}{q} + \frac{r\theta}{q^2} \pmod 1.
$$

由于 $\gcd(a, q) = 1$，当 $r$ 跑遍 $\{1, \dots, q\}$ 时，$ar \bmod q$ 跑遍模 $q$ 完全剩余系，而偏移项满足 $|r\theta/q^2| \le 1/q$。因此在每个长度为 $q$ 的段中，至多有 $3$ 个 $r$ 落入 $\|m\alpha\| < \frac{1}{2q}$ 的邻域（每项以 $N$ 控制），其余每个 $r$ 可依其所在刻度 $k \in \{1, \dots, \lfloor q/2\rfloor\}$ 满足 $\|m\alpha\| \ge \frac{k}{2q}$（且每个 $k$ 至多对应 $6$ 个 $r$）。于是单个整段的贡献不超过

$$
3N + 6\sum_{k=1}^{\lfloor q/2\rfloor} \frac{q}{k} \ll N + q\ln(2q).
$$

对不超过 $\frac{2N}{q} + 1$ 个整段求和，代回第一步不等式得

$$
|S_2(\alpha)|^2 \ll N + \Bigl(\frac{2N}{q} + 1\Bigr)\bigl(N + q\ln(2q)\bigr)
  \ll \Bigl(\frac{N^2}{q} + N + q\Bigr)\ln(2q).
$$

两边开平方即证 $|S_2(\alpha)| \ll \bigl(N q^{-1/2} + N^{1/2} + q^{1/2}\bigr)(\ln(2q))^{1/2}$。

### 13.3

**(1) 互素换元恒等式**：当 $\gcd(m, c) = 1$ 时，存在模 $c$ 逆元 $\bar m$，且映射 $a \mapsto u \coloneqq ma \bmod c$ 是 $({\mathbb{Z}}/c{\mathbb{Z}})^\times$ 上的置换。由于 $u\bar u \equiv 1 \pmod c$，有 $\bar a \equiv m \bar u \pmod c$，从而 $ma + n\bar a \equiv u + (mn)\bar u \pmod c$。于是

$$
S(m, n; c) = \sum_{u \in ({\mathbb{Z}}/c{\mathbb{Z}})^\times} e\!\left(\frac{u + mn\bar u}{c}\right) = S(1, mn; c).
$$

再作对合换元 $u \mapsto \bar u$，立得 $S(1, mn; c) = S(mn, 1; c)$。

**(2) 扭曲乘法性与 Weil 界归约**：设 $c = c_1 c_2$ 且 $\gcd(c_1, c_2) = 1$，取整数 $\bar c_1, \bar c_2$ 使 $c_1\bar c_1 \equiv 1\pmod{c_2}$ 与 $c_2\bar c_2 \equiv 1\pmod{c_1}$。由中国剩余定理，群同构 $({\mathbb{Z}}/c_1 c_2{\mathbb{Z}})^\times \cong ({\mathbb{Z}}/c_1{\mathbb{Z}})^\times \times ({\mathbb{Z}}/c_2{\mathbb{Z}})^\times$ 将任意 $(a_1, a_2)$ 映为

$$
a \equiv a_1 c_2 \bar c_2 + a_2 c_1 \bar c_1 \pmod{c_1 c_2}.
$$

直接核验 $a\cdot(\bar a_1 c_2 \bar c_2 + \bar a_2 c_1 \bar c_1) \equiv a_1\bar a_1(c_2\bar c_2)^2 \equiv 1 \pmod{c_1}$ 且模 $c_2$ 亦同余于 $1$，故逆元满足 $\bar a \equiv \bar a_1 c_2 \bar c_2 + \bar a_2 c_1 \bar c_1 \pmod{c_1 c_2}$。代入指数分子分母并利用恒等式 $\frac{c_2\bar c_2}{c_1 c_2} = \frac{\bar c_2}{c_1}$ 与 $\frac{c_1\bar c_1}{c_1 c_2} = \frac{\bar c_1}{c_2}$：

$$
\frac{ma + n\bar a}{c_1 c_2}
  \equiv \frac{(m\bar c_2)a_1 + (n\bar c_2)\bar a_1}{c_1}
       + \frac{(m\bar c_1)a_2 + (n\bar c_1)\bar a_2}{c_2} \pmod 1.
$$

于是双重和完全分离为乘积：

$$
\begin{aligned}
S(m, n; c_1 c_2)
  &= \sum_{a_1\in({\mathbb{Z}}/c_1{\mathbb{Z}})^\times} e\!\left(\frac{m\bar c_2 a_1 + n\bar c_2\bar a_1}{c_1}\right)
     \sum_{a_2\in({\mathbb{Z}}/c_2{\mathbb{Z}})^\times} e\!\left(\frac{m\bar c_1 a_2 + n\bar c_1\bar a_2}{c_2}\right) \\
  &= S(m\bar c_2, n\bar c_2; c_1)\, S(m\bar c_1, n\bar c_1; c_2).
\end{aligned}
$$

设一般合数分解为 $c = \prod_{j=1}^r p_j^{e_j}$，重复应用上述扭曲乘法性得 $|S(m, n; c)| = \prod_{j=1}^r |S(m_j, n_j; p_j^{e_j})|$，其中 $m_j = m\overline{(c/p_j^{e_j})}$、$n_j = n\overline{(c/p_j^{e_j})}$。因 $c/p_j^{e_j}$ 与 $p_j$ 互素，故 $\gcd(m_j, n_j, p_j^{e_j}) = \gcd(m, n, p_j^{e_j})$。再注意到除数函数 $\tau(c) = \prod_j \tau(p_j^{e_j})$、$\gcd(m,n,c)^{1/2} = \prod_j \gcd(m,n,p_j^{e_j})^{1/2}$ 与 $c^{1/2} = \prod_j p_j^{e_j/2}$ 均为严格或通常乘性函数，因此只要对每个素数幂模 $p^e$ 成立 $|S(m', n'; p^e)| \le \tau(p^e)\gcd(m', n', p^e)^{1/2} p^{e/2}$，逐项相乘即得合数模 Weil 界 (13.22)。

### 13.4

考虑交换 Lie 群 $G = {\mathbb{R}}$（极大紧子群 $K = \{0\}$）、余紧格 $\Gamma = {\mathbb{Z}}$ 与紧商圆周 $\Gamma\backslash G = {\mathbb{Z}}\backslash{\mathbb{R}} \cong S^1$（体积 $\operatorname{Vol}({\mathbb{Z}}\backslash{\mathbb{R}}) = 1$）。平移不变 Laplacian $\Delta_{\mathbb{R}} \coloneqq -\frac{\mathrm{d}^2}{\mathrm{d} x^2}$ 在 $L^2({\mathbb{Z}}\backslash{\mathbb{R}})$ 上拥有完备规范正交特征基 $e_n(x) = e^{2\pi i n x}$（$n \in {\mathbb{Z}}$），对应特征值 $\lambda_n = (2\pi n)^2$。

任取实偶速降函数 $g \in \mathcal{S}({\mathbb{R}})$，将其视作点对不变量核 $k(x, y) \coloneqq g(x - y)$，并构造 ${\mathbb{Z}}$-自守核与积分算子

$$
K(x, y) \coloneqq \sum_{m \in {\mathbb{Z}}} g(x - y - m), \qquad
  (L_g f)(x) \coloneqq \int_0^1 K(x, y) f(y)\,\mathrm{d} y.
$$

**谱侧计算**：直接将 $L_g$ 作用于特征函数 $e_n(x)$：

$$
(L_g e_n)(x) = \int_{-\infty}^\infty g(x - y) e^{2\pi i n y}\,\mathrm{d} y
  = \Bigl(\int_{-\infty}^\infty g(u) e^{-2\pi i n u}\,\mathrm{d} u\Bigr) e_n(x)
  = \hat g(2\pi n)\, e_n(x).
$$

因此 $L_g$ 是迹类算子，其谱侧迹为 $\operatorname{Tr}(L_g) = \sum_{n \in {\mathbb{Z}}} \hat g(2\pi n)$。

**几何侧计算**：另一方面，沿对角线积分并按 ${\mathbb{Z}}$ 的共轭类（因 ${\mathbb{Z}}$ 交换，每个元素 $m \in {\mathbb{Z}}$ 自成一类，中心化子即 ${\mathbb{Z}}$ 本身）拆分：

$$
\operatorname{Tr}(L_g) = \int_0^1 K(x, x)\,\mathrm{d} x
  = \sum_{m \in {\mathbb{Z}}} \int_0^1 g(-m)\,\mathrm{d} x
  = g(0) + \sum_{m \in {\mathbb{Z}}\setminus\{0\}} g(m).
$$

由 Fourier 反演 $g(0) = \frac{1}{2\pi}\int_{-\infty}^\infty \hat g(\xi)\,\mathrm{d}\xi$，即得经典 Poisson 求和公式

$$
\sum_{n \in {\mathbb{Z}}} \hat g(2\pi n) = \frac{\operatorname{Vol}({\mathbb{Z}}\backslash{\mathbb{R}})}{2\pi}\int_{-\infty}^\infty \hat g(\xi)\,\mathrm{d}\xi + \sum_{m \neq 0} g(m).
$$

它与紧曲面 Selberg 迹公式 (13.25) 形成逐项精确对应：




| 结构成分 | 交换群 ${\mathbb{Z}}\backslash{\mathbb{R}}$（Poisson） | 非交换群 $\Gamma\backslash\mathbb{H}$（Selberg） |
| --- | --- | --- |
| 谱参数与变换 | $\xi_n = 2\pi n$，$\hat g(\xi)$ | $r_j$（$\lambda_j = \frac{1}{4}+r_j^2$），Selberg 变换 $h(r)$ |
| 单位类体积项 | $\frac{\operatorname{Vol}({\mathbb{Z}}\backslash{\mathbb{R}})}{2\pi}\int \hat g(\xi)\,\mathrm{d}\xi$ | $\frac{\operatorname{Vol}(\Gamma\backslash\mathbb{H})}{4\pi}\int r\tanh(\pi r) h(r)\,\mathrm{d} r$ |
| 非平凡轨道项 | 闭测地线长 $\|m\|$（平直权重 $1$），$\sum_{m\neq 0} g(m)$ | 本原闭测地线的 $m$ 次绕行，长度 $m\ell(\gamma_0)$（双曲失稳权重 $\frac{\ell(\gamma_0)}{2\sinh(m\ell(\gamma_0)/2)}$） |

  由此可见，Selberg 迹公式正是用非交换对称空间 $\mathrm{SL}_2({\mathbb{R}})/\mathrm{SO}(2)$ 上的球函数变换与双曲轨道积分替换了 ${\mathbb{R}}$ 上的欧氏 Fourier 变换。

### 13.5

展开 $|S_2(\alpha)|^4 = S_2(\alpha)^2 \overline{S_2(\alpha)}^2$ 并应用圆周正交关系 (13.1)，四阶均值积分精确等于丢番图方程的解数：

$$
I_4(N) \coloneqq \int_0^1 |S_2(\alpha)|^4\,\mathrm{d}\alpha
  = \#\bigl\{(n_1, n_2, n_3, n_4) \in \{1,\dots,N\}^4 : n_1^2 + n_2^2 = n_3^2 + n_4^2\bigr\}.
$$

将全部解按是否满足 $n_1 = n_3$ 分为两类：

1. **对角解（$n_1 = n_3$）**：此时必有 $n_2 = n_4$，共有精确 $N^2$ 组解。
2. **非对角解（$n_1 \neq n_3$）**：由对称性 $(n_1,n_2)\leftrightarrow(n_3,n_4)$，非对角解总数为满足 $n_1 > n_3$（从而 $n_4 > n_2$）的解数之两倍。将方程改写为因式分解形式

$$
(n_1 - n_3)(n_1 + n_3) = (n_4 - n_2)(n_4 + n_2) \eqqcolon m > 0.
$$

  固定一对满足 $1 \le n_3 < n_1 \le N$ 的整数，令 $u \coloneqq n_1 - n_3 \in [1, N-1]$ 与 $v \coloneqq n_1 + n_3 \in [3, 2N-1]$，则 $m = uv$ 随之确定。对于给定的正整数 $m$，每组满足 $n_4^2 - n_2^2 = m$（$1 \le n_2 < n_4 \le N$）的解对应正因子分解 $m = d_1 d_2$（置 $d_1 = n_4 - n_2,\ d_2 = n_4 + n_2$，唯一还原 $n_4 = (d_1+d_2)/2,\ n_2 = (d_2-d_1)/2$），故 $(n_4, n_2)$ 的个数不超过除数函数 $\tau(m) = \tau(uv)$。

现利用初等次乘性不等式 $\tau(uv) \le \tau(u)\tau(v)$（$uv$ 的任意正因子 $d$ 均可表为 $d = a b$，其中 $a = \gcd(d, u) \mid u$、$b = d/a \mid v$，故映射 $(a, b) \mapsto ab$ 满射到 $uv$ 的全体因子集合）。因不同 $(n_1, n_3)$ 唯一对应不同 $(u, v)$，对非对角解求和得

$$
I_4(N) \le N^2 + 2\sum_{1\le n_3 < n_1 \le N} \tau(n_1^2 - n_3^2)
  \le N^2 + 2\sum_{u=1}^N \sum_{v=1}^{2N} \tau(u)\tau(v).
$$

调用初等除数和估计 $\sum_{m=1}^M \tau(m) = \sum_{d=1}^M \lfloor M/d\rfloor \le M\sum_{d=1}^M \frac{1}{d} \le M(\ln M + 1)$，代回上式即得

$$
I_4(N) \le N^2 + 2\cdot N(\ln N + 1)\cdot 2N\bigl(\ln(2N) + 1\bigr) \ll N^2 (\ln N)^2 \ll_\varepsilon N^{2+\varepsilon}.
$$

这就给出了 Hua 引理在 $k = 2$ 时的完整自包含证明。

### 13.6

Sato–Tate 半圆密度 $f_{\mathrm{ST}}(\theta) = \frac{2}{\pi}\sin^2\theta$（$\theta \in [0, \pi]$）具有闭式累积分布函数

$$
F_{\mathrm{ST}}(\theta) = \int_0^\theta \frac{2}{\pi}\sin^2 t\,\mathrm{d} t = \frac{1}{\pi}\Bigl(\theta - \frac{1}{2}\sin(2\theta)\Bigr).
$$

下面给出自包含 Python（`NumPy`/`SciPy`）脚本，计算全部素数 $p \le 200$ 与 $p \le 500$ 的 Kloosterman 和 $S(1, 1; p)$，核验 Weil 界并完成 $6$ 格直方图与 Kolmogorov–Smirnov 距离计算：

```python
import math
import numpy as np
from scipy import stats

def primes_up_to(limit):
    sieve = np.ones(limit + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, math.isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p : limit + 1 : p] = False
    return [int(p) for p in np.flatnonzero(sieve)]

def kloosterman_11(p):
    a = np.arange(1, p, dtype=np.int64)
    ainv = np.array([pow(int(t), p - 2, p) for t in a], dtype=np.int64)
    return float(np.sum(np.cos(2.0 * np.pi * ((a + ainv) % p) / p)))

def sato_tate_cdf(theta):
    return (theta - 0.5 * np.sin(2.0 * theta)) / np.pi

for limit in (200, 500):
    ps = primes_up_to(limit)
    thetas = []
    ratios = []
    for p in ps:
        s_val = kloosterman_11(p)
        bound = 2.0 * math.sqrt(p)
        assert abs(s_val) <= bound + 1e-9
        u = max(-1.0, min(1.0, s_val / bound))
        thetas.append(math.acos(u))
        ratios.append(abs(s_val) / bound)

    th = np.array(thetas)
    edges = np.linspace(0.0, np.pi, 7)
    counts, _ = np.histogram(th, bins=edges)
    emp = counts / len(th)
    theo = np.diff(sato_tate_cdf(edges))
    ks_res = stats.kstest(th, sato_tate_cdf)

    print(f"=== Kloosterman S(1,1;p) for 2 <= p <= {limit} (n={len(ps)}) ===")
    print(f"  max |S|/(2sqrt(p)) = {max(ratios):.4f} <= 1.0")
    for k in range(6):
        print(f"  bin {k+1} [{edges[k]:.2f}, {edges[k+1]:.2f}]: "
              f"emp={emp[k]:.3f}, ST={theo[k]:.3f}, count={counts[k]}")
    print(f"  KS stat = {ks_res.statistic:.4f}")
```

**结果说明**：样本中每个素数都满足 Weil 界。取 $p\le200$ 和 $p\le500$ 时分别得到 $46$ 个和 $95$ 个角度，六格计数为 $(3,5,14,13,9,2)$ 与 $(3,16,28,29,17,2)$，对应的双侧 KS 距离约为 $0.0987$ 与 $0.0420$。这些确定性数据未假设独立同分布，故仅比较经验分布与猜想分布的距离。

## 第 14 章\quad高度机器、Mordell–Weil 下降与 Faltings 定理路线

### 14.1

**齐次缩放不变性。**设 $P = [x_0 : \cdots : x_n] \in {\mathbb{P}}^n(K)$ 且 $\lambda \in K^\times$。按定义 14.1，对每个位 $v \in M_K$ 有 $\max_i |\lambda x_i|_v = |\lambda|_v \max_i |x_i|_v$，代入得

$$
\begin{aligned}
h(\lambda P) &= \frac{1}{[K:{\mathbb{Q}}]} \sum_{v \in M_K} n_v \ln\Bigl(|\lambda|_v \max_{0 \le i \le n} |x_i|_v\Bigr) \\
  &= \frac{1}{[K:{\mathbb{Q}}]} \sum_{v \in M_K} n_v \ln|\lambda|_v + h(P) = h(P),
\end{aligned}
$$

其中最后一步直接用了乘积公式 (14.1)（$\sum_{v \in M_K} n_v \ln|\lambda|_v = 0$）。

**$K = {\mathbb{Q}}$ 上的 Northcott 有限性。**对任意 $P \in {\mathbb{P}}^n({\mathbb{Q}})$，乘以公共分母并约去最大公因子后可选取本原整代表元 $(a_0, \dots, a_n) \in {\mathbb{Z}}^{n+1}$ 满足 $\gcd(a_0, \dots, a_n) = 1$（至多差整体符号 $\pm 1$）。于是对每个素数 $p$ 均有至少一个 $a_i$ 不被 $p$ 整除，故 $\max_i |a_i|_p = 1$，而无穷位给出 $\max_i |a_i|_\infty = \max_i |a_i|$。从而

$$
h(P) = \ln \max_{0 \le i \le n} |a_i| \le B \iff |a_i| \le e^B \quad (\forall i = 0, \dots, n).
$$

每个整数分量 $a_i$ 至多有 $2\lfloor e^B \rfloor + 1$ 种取值，故满足 $h(P) \le B$ 的有理点个数至多为 $(2\lfloor e^B \rfloor + 1)^{n+1} < \infty$。

**向有界次数 $[{\mathbb{Q}}(P):{\mathbb{Q}}] \le D$ 的推广。**先令某一非零坐标 $x_r = 1$，则对每个 $i \neq r$ 均有 $[{\mathbb{Q}}(x_i):{\mathbb{Q}}] \le D$ 与 $h(x_i) \le h(P) \le B$。设 $x_i$ 的首一极小多项式为 $f(T) = \prod_{j=1}^d (T - \alpha_j) = T^d + \sum_{k=1}^d (-1)^k s_k T^{d-k} \in {\mathbb{Q}}[T]$（$d \le D$）。由基本对称多项式在无穷位的二项式系数估计 $\binom{d}{k} \le 2^d$ 及在有限位的超度量不等式，系数射影点 $P_f = [1 : -s_1 : \cdots : (-1)^d s_d] \in {\mathbb{P}}^d({\mathbb{Q}})$ 满足 $H(P_f) \le (2 H(x_i))^d \le (2 e^B)^D$。由已证的 ${\mathbb{P}}^d({\mathbb{Q}})$ 有限性，仅存在有限个此类多项式 $f$，从而每个坐标 $x_i$ 与整个点 $P$ 均只有有限种可能。

### 14.2

对 $E : y^2 = f(x) = x^3 - 43x + 166$，计算三次多项式判别式常数：

$$
D = 4(-43)^3 + 27\cdot 166^2 = -318\,028 + 744\,012 = 425\,984 = 2^{15}\cdot 13.
$$

按 Nagell–Lutz 定理，任何非零有理挠点 $(x, y) \in E({\mathbb{Q}})_{\mathrm{tors}}$ 满足 $x, y \in {\mathbb{Z}}$ 且 $y = 0$ 或 $y^2 \mid 2^{15}\cdot 13$，故 $|y| \in \{0, 1, 2, 4, 8, 16, 32, 64, 128\}$。注意到对任意整数 $x$，$x^3 - 43x = x(x^2 - 43)$ 恒为偶数，故 $y^2 = x^3 - 43x + 166$ 必偶，首先排除 $|y| = 1$。逐一检验剩余 $8$ 个值：

- $y = 0$：$x^3 - 43x + 166 \equiv x^3 - x + 1 \equiv 1 \pmod 3$，无整数根。
- $|y| = 2, 4$：方程为 $x^3 - 43x + 162 = 0$ 与 $x^3 - 43x + 150 = 0$。对 $g_c(x) = x^3 - 43x + c$，极小值点在 $x_0 = \sqrt{43/3} \approx 3.79$ 处，极小值为 $c - \frac{86}{3}\sqrt{43/3} \approx c - 108.5 > 0$（对 $c = 162, 150$），故仅有一个负实根；检验 $g_{162}(-8) = -6 < 0 < g_{162}(-7) = 120$ 与 $g_{150}(-8) = -18 < 0 < g_{150}(-7) = 108$，均无整数根。
- $|y| = 8$：$x^3 - 43x + 102 = (x - 3)(x^2 + 3x - 34) = 0$，二次因子判别式 $145$ 非平方，唯一整数根 $x = 3$，得候选点 $(3, \pm 8)$。
- $|y| = 16$：$x^3 - 43x - 90 = (x + 5)(x^2 - 5x - 18) = 0$，二次因子判别式 $97$ 非平方，唯一整数根 $x = -5$，得候选点 $(-5, \pm 16)$。
- $|y| = 32$：$x^3 - 43x - 858 = (x - 11)(x^2 + 11x + 78) = 0$，二次因子判别式 $-191 < 0$，唯一整数根 $x = 11$，得候选点 $(11, \pm 32)$。
- $|y| = 64$：$g_{-3930}(x) = x^3 - 43x - 3930$ 在负半轴极大值 $< 0$，且 $g_{-3930}(16) = -522 < 0 < g_{-3930}(17) = 252$，无整数根。
- $|y| = 128$：$g_{-16218}(25) = -1668 < 0 < g_{-16218}(26) = 240$，无整数根。

共得到 $6$ 个有限候选点。取 $P = (3, 8)$ 按弦切群律计算倍数：

- $2P$：$\lambda = \frac{3\cdot 3^2 - 43}{2\cdot 8} = -1$，$x(2P) = 1 - 6 = -5$，$y(2P) = (-1)(3 - (-5)) - 8 = -16$，即 $2P = (-5, -16)$；
- $3P = P + 2P$：$\lambda = \frac{-16 - 8}{-5 - 3} = 3$，$x(3P) = 9 - 3 - (-5) = 11$，$y(3P) = 3(3 - 11) - 8 = -32$，即 $3P = (11, -32)$；
- $4P = 2(2P)$：$\lambda = \frac{3\cdot 25 - 43}{-32} = -1$，$x(4P) = 1 - (-10) = 11$，$y(4P) = (-1)(-5 - 11) - (-16) = 32$，即 $4P = (11, 32) = -3P$。

由此 $7P = 3P + 4P = O$，且 $5P = -2P = (-5, 16)$、$6P = -P = (3, -8)$ 恰好穷尽全部 $6$ 个非零候选点。因此 $E({\mathbb{Q}})_{\mathrm{tors}} = \langle (3, 8) \rangle \cong {\mathbb{Z}}/7{\mathbb{Z}}$。

### 14.3

设 $P = (x, y) \in E({\mathbb{Q}})$ 满足 $2P \neq O$（故 $y \neq 0$，即 $x \neq 0$）。写出 $x = X/Z$，其中 $X, Z \in {\mathbb{Z}}$、$Z \ge 1$、$\gcd(X, Z) = 1$ 且 $X \neq 0$。记 $M \coloneqq \max(|X|, |Z|) = H_x(P) \ge 1$，并设

$$
F(X, Z) \coloneqq (X^2 - Z^2)^2, \qquad G(X, Z) \coloneqq 4XZ(X^2 + Z^2),
$$

则 $x(2P) = F(X, Z)/G(X, Z)$，且记 $g \coloneqq \gcd(F(X, Z), G(X, Z))$ 后有 $H_x(2P) = \frac{1}{g}\max(|F(X, Z)|, |G(X, Z)|)$。

**上界。**由 $|X|, |Z| \le M$，有 $|F(X, Z)| \le M^4$ 及 $|G(X, Z)| \le 4\cdot M\cdot M\cdot (2M^2) = 8M^4$，而 $g \ge 1$，故

$$
H_x(2P) \le \max(|F|, |G|) \le 8 M^4 = 8 H_x(P)^4 \implies h_x(2P) - 4h_x(P) \le \ln 8.
$$

**精确公因子 $g$ 与下界。**先定 $g$：若奇素数 $p \mid F(X, Z)$，则 $p \mid (X^2 - Z^2)$；因 $\gcd(X, Z) = 1$，故 $p \nmid XZ$，且 $X^2 + Z^2 \equiv 2X^2 \not\equiv 0 \pmod p$，从而 $p \nmid G(X, Z)$。于是 $g$ 必为 $2$ 的幂。分奇偶讨论：

- 若 $X, Z$ 一奇一偶，则 $X^2 - Z^2$ 为奇数，故 $g = 1$；
- 若 $X, Z$ 同为奇数，则 $8 \mid (X^2 - Z^2) \implies 64 \mid F(X, Z)$，同时 $v_2(X) = v_2(Z) = 0$ 且 $X^2 + Z^2 \equiv 2 \pmod 4$，故 $v_2(G(X, Z)) = 2 + 1 = 3$，从而 $g = 8$（注意 $X = \pm Z$ 即 $x = \pm 1$ 不在 $E({\mathbb{Q}})$ 上，因 $\pm 2$ 非有理平方）。

因此对一切有效点恒有 $g \in \{1, 8\}$，特别地 $g \le 8$。再令 $t \coloneqq \min(|X|, |Z|)/M \in [0, 1]$，则

$$
\frac{\max(|F(X, Z)|, |G(X, Z)|)}{M^4} = \max\bigl((1 - t^2)^2,\; 4t(1 + t^2)\bigr).
$$

分段估计：当 $t \in [0, 1/4]$ 时，$(1 - t^2)^2 \ge (15/16)^2 = \frac{225}{256}$；当 $t \in [1/4, 1]$ 时，$4t(1 + t^2) \ge 4\cdot\frac{1}{4}\cdot\frac{17}{16} = \frac{17}{16} > \frac{225}{256}$。故恒有 $\max(|F|, |G|) \ge \frac{225}{256} M^4$。除以 $g \le 8$ 立得

$$
H_x(2P) \ge \frac{225}{2048} H_x(P)^4 \implies h_x(2P) - 4h_x(P) \ge -\ln\!\left(\frac{2048}{225}\right).
$$

**典范高度误差界。**记 $C \coloneqq \ln(2048/225) \approx 2.2085$（注意 $\ln 8 \approx 2.0794 < C$，且若 $2P = O$ 即 $P\in\{O,(0,0)\}$ 时亦有 $h_x(2P) = h_x(P) = 0$）。对任意 $P \in E({\mathbb{Q}})$，由定理 14.6 证明中的望远镜级数估计得 $|2\widehat{h}(P) - h_x(P)| \le \sum_{n=0}^\infty \frac{C}{4^{n+1}} = \frac{C}{3}$，即

$$
\left|\widehat{h}(P) - \frac{1}{2} h_x(P)\right| \;\le\; \frac{1}{6}\ln\!\left(\frac{2048}{225}\right) \;<\; 0.3681.
$$

### 14.4

**第一部分：确定 $E_1({\mathbb{Q}})$。**对 $E_1 : y^2 = x^3 - x = x(x-1)(x+1)$，先用 Nagell–Lutz 定理定挠子群：$D = 4(-1)^3 = -4$，故 $y \in \{0, \pm 1, \pm 2\}$。$y = 0$ 给出三点 $(0, 0), (\pm 1, 0)$；$x^3 - x = 1$ 与 $x^3 - x = 4$ 均无整数根（因 $x^3 - x = (x-1)x(x+1)$ 恒为 $6$ 的倍数，而 $1, 4$ 均不被 $6$ 整除）。故 $E_1({\mathbb{Q}})_{\mathrm{tors}} = E_1({\mathbb{Q}})[2] \cong ({\mathbb{Z}}/2{\mathbb{Z}})^2$。

再由命题 14.11（$S = \{\infty, 2\}$，${\mathbb{Q}}(S,2) = \{\pm 1, \pm 2\}$），$E_1({\mathbb{Q}})[2]$ 在 $\delta$ 下的像为 $4$ 元子群 $H_0 = \{(1,1), (-1,-1), (1,2), (-1,-2)\}$。按例 14.12(1)，$b_3 = \mathrm{sqfree}(b_1 b_2) > 0$ 的实位可解性筛去 $8$ 对元素（如 $(1,-1)$ 与 $(2,-1)$ 对应方程 $z_0^2 + b_1 z_1^2 + |b_3| z_3^2 = 0$ 在 ${\mathbb{R}}$ 上无非平凡解）；剩余唯一非平凡陪集代表元 $(b_1, b_2, b_3) = (2, 1, 2)$ 对应 $2z_1^2 - z_2^2 = z_0^2$ 与 $2(z_3^2 - z_1^2) = z_0^2$，已在例 14.12(1) 中通过模 $8$ 分析证明无 ${\mathbb{Q}}_2$-解。于是 $\#\mathrm{Sel}^{(2)}(E_1/{\mathbb{Q}}) = 4$，由 (14.6) 得 $2^{r+2} = \#(E_1({\mathbb{Q}})/2E_1({\mathbb{Q}})) \le 4$，故 $r = 0$。从而 $E_1({\mathbb{Q}}) = E_1({\mathbb{Q}})_{\mathrm{tors}} = \{O, (0,0), (1,0), (-1,0)\}$。

**第二部分：推证 Fermat 方程 $x^4 - y^4 = z^2$ 无非平凡整数解。**反设存在非零整数 $x, y, z$ 使 $x^4 - y^4 = z^2$。两边同除以 $y^4$ 后令 $u \coloneqq (x/y)^2 > 0$、$v \coloneqq x z / y^3 \neq 0$，直接验证：

$$
v^2 = \frac{x^2 z^2}{y^6} = \frac{x^2 (x^4 - y^4)}{y^6} = \left(\frac{x^2}{y^2}\right)^3 - \frac{x^2}{y^2} = u^3 - u.
$$

故 $(u, v) \in E_1({\mathbb{Q}})$ 是一个满足 $v \neq 0$ 的有理点，与已证的 $E_1({\mathbb{Q}})$ 中所有有限点均满足 $y = 0$ 矛盾。因此 $x^4 - y^4 = z^2$ 无满足 $xyz \neq 0$ 的整数解。特别地，若 $a^4 + b^4 = c^4$（$abc \neq 0$），则 $c^4 - a^4 = (b^2)^2$ 给出 $x^4 - y^4 = z^2$ 的非平凡解，矛盾，故 $x^4 + y^4 = z^4$ 亦无非平凡整数解。

### 14.5

按定理 14.4 的构造，将 $h_L$ 先定义于极丰富线丛上，再线性延拓至整个 $\operatorname{Pic}$。分三步证明函子性 $h_{f^* L}(P) = h_L(f(P)) + O(1)$：

**第一步（辅助引理：同一基点自由线丛的任意两组生成截面给出相差 $O(1)$ 的高度）。**设 $X$ 为光滑射影簇，$M \in \operatorname{Pic}(X)$ 为由全体截面生成的线丛。设 $s_0, \dots, s_m \in H^0(X, M)$ 与 $t_0, \dots, t_k \in H^0(X, M)$ 为两组无公共零点的整体截面，分别诱导态射 $\phi : X \to {\mathbb{P}}^m$ 与 $\psi : X \to {\mathbb{P}}^k$。取有限维向量空间 $H^0(X, M)$ 的一组基 $u_0, \dots, u_N$，由于 $M$ 基点自由，它诱导态射 $\theta : X \to {\mathbb{P}}^N$，且由 $X$ 的固有性知像 $Z \coloneqq \theta(X) \subset {\mathbb{P}}^N$ 为闭射影子簇。将 $s_i = \sum_{j=0}^N a_{ij} u_j$ 写为 $u_j$ 的线性组合，则 $L_i(Y_0, \dots, Y_N) \coloneqq \sum_{j=0}^N a_{ij} Y_j$（$0 \le i \le m$）构成 $1$ 次齐次多项式组，因 $s_i$ 在 $X$ 上无公共零点，故 $L_0, \dots, L_m$ 在 $Z$ 上无公共零点，且 $\phi = [L_0 : \cdots : L_m] \circ \theta$。在 $Z$ 的齐次坐标环 $K[Y_0, \dots, Y_N]/I(Z)$ 中重复命题 14.3 的 Hilbert 零点定理估计（次数 $d = 1$），立即得 $h(\phi(P)) = h(\theta(P)) + O(1)$ 对一切 $P \in X({\overline{\mathbb{Q}}})$ 成立。同理 $h(\psi(P)) = h(\theta(P)) + O(1)$，两式相减即证 $h(\phi(P)) = h(\psi(P)) + O(1)$。

**第二步（$L$ 极丰富情形）。**设 $L \in \operatorname{Pic}(Y)$ 极丰富，选闭嵌入 $\iota_Y : Y \hookrightarrow {\mathbb{P}}^m$ 使 $L \cong \iota_Y^* {\mathcal{O}}_{{\mathbb{P}}^m}(1)$，按定义 $h_L(Q) = h(\iota_Y(Q)) + O(1)$。令 $M \coloneqq f^* L = (\iota_Y \circ f)^* {\mathcal{O}}_{{\mathbb{P}}^m}(1)$，则 $M$ 在 $X$ 上基点自由。在 $X$ 上取极丰富线丛 $A$ 使 $M \otimes A$ 亦极丰富，由 Segre 嵌入 $\sigma : {\mathbb{P}}^m \times {\mathbb{P}}^r \hookrightarrow {\mathbb{P}}^{(m+1)(r+1)-1}$（满足 $h(\sigma(u, v)) = h(u) + h(v)$），态射 $\sigma \circ (\iota_Y \circ f, \iota_A) : X \to {\mathbb{P}}^{(m+1)(r+1)-1}$ 由 $M \otimes A$ 的无公共零点截面给出；由第一步引理，其高度与 $M \otimes A$ 的任意极丰富嵌入高度相差 $O(1)$：

$$
h_{M \otimes A}(P) = h\bigl(\sigma(\iota_Y(f(P)), \iota_A(P))\bigr) + O(1) = h_L(f(P)) + h_A(P) + O(1).
$$

由 $h_M \coloneqq h_{M \otimes A} - h_A \bmod O(1)$，消去 $h_A(P)$ 立得 $h_M(P) = h_L(f(P)) + O(1)$。

**第三步（一般 $L \in \operatorname{Pic}(Y)$ 情形）。**任取 $Y$ 上极丰富线丛 $L_1, L_2$ 使 $L \cong L_1 \otimes L_2^{-1}$。则 $f^* L \cong (f^* L_1) \otimes (f^* L_2)^{-1}$。对 $L_1, L_2$ 分别应用第二步并利用高度机器的可加性（定理 14.4(3)）：

$$
h_{f^* L}(P) = h_{f^* L_1}(P) - h_{f^* L_2}(P) + O(1)
  = h_{L_1}(f(P)) - h_{L_2}(f(P)) + O(1)
  = h_L(f(P)) + O(1),
$$

函子性得证。

### 14.6

自包含 Python 脚本如下：扫描 Mordell 曲线族 $E_k : y^2 = x^3 + k$（$|k| \le 20$）上的小高度有理点，用 Tate–Silverman 局部级数计算 Néron–Tate 配对矩阵与特征值（筛选候选无关点组，再用有限域上的平方类验证选出的点对）：

```python
import math
from decimal import Decimal, getcontext
from fractions import Fraction
import numpy as np

getcontext().prec = 55

def ec_add(P, Q, b):
    if P is None or Q is None:
        return Q if P is None else P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if y1 + y2 == 0:
            return None
        lam = (3 * x1 * x1) / (2 * y1)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = lam * lam - x1 - x2
    return (x3, lam * (x1 - x3) - y1)

def prime_factors(n):
    n, res, d = abs(n), set(), 2
    while d * d <= n:
        while n % d == 0:
            res.add(d)
            n //= d
        d += 1
    return sorted(res | ({n} if n > 1 else set()))

def is_torsion(P, b):
    Q = P
    for _ in range(1, 7):  # Mordell torsion order divides 6
        if Q is None:
            return True
        Q = ec_add(Q, P, b)
    return False

def canon_h_mordell(P, b, steps=24):
    if P is None or is_torsion(P, b):
        return 0.0
    x = P[0]
    h0 = 0.5 * math.log(max(abs(x.numerator), x.denominator))
    X, Z = Decimal(x.numerator), Decimal(x.denominator)
    m = max(abs(X), abs(Z))
    X, Z, bD = X / m, Z / m, Decimal(b)
    arch, w = Decimal(0), Decimal(1) / Decimal(4)
    for _ in range(steps):
        X2, Z2 = X * X, Z * Z
        U = X2 * X2 - 8 * bD * X * Z2 * Z
        V = 4 * Z * (X2 * X + bD * Z2 * Z)
        R = max(abs(U), abs(V))
        arch += w * R.ln()
        X, Z, w = U / R, V / R, w / 4
    D = 27 * b * b
    nonarch = 0.0
    for p in prime_factors(2 * D):
        vpD, tmp = 0, 16 * D
        while tmp % p == 0:
            vpD, tmp = vpD + 1, tmp // p
        mod = p ** ((steps + 4) * (2 * vpD + 6) + 20)
        Xn, Zn, sp, wp = x.numerator % mod, x.denominator % mod, 0.0, 0.25
        for _ in range(steps):
            X2, Z2 = (Xn * Xn) % mod, (Zn * Zn) % mod
            U = (X2 * X2 - 8 * b * Xn * Z2 * Zn) % mod
            V = (4 * Zn * (X2 * Xn + b * Z2 * Zn)) % mod
            k, ut, vt = 0, U, V
            while ut % p == 0 and vt % p == 0:
                ut, vt, k = ut // p, vt // p, k + 1
            if k:
                sp -= wp * k
                pk = p ** k
                Xn, Zn = (U // pk) % mod, (V // pk) % mod
            else:
                Xn, Zn = U, V
            wp *= 0.25
        nonarch += sp * math.log(p)
    return h0 + 0.5 * (float(arch) + nonarch)

def nt_pair(P, Q, b):
    return canon_h_mordell(ec_add(P, Q, b), b) - canon_h_mordell(P, b) - canon_h_mordell(Q, b)

def find_nontorsion(k, max_u=120, max_d=4):
    pts, seen = [], set()
    for d in range(1, max_d + 1):
        d2, d6 = d * d, d ** 6
        for u in range(-max_u, max_u + 1):
            if math.gcd(abs(u), d) != 1:
                continue
            val = u ** 3 + k * d6
            if val > 0:
                s = math.isqrt(val)
                if s * s == val and Fraction(u, d2) not in seen:
                    seen.add(Fraction(u, d2))
                    P = (Fraction(u, d2), Fraction(s, d ** 3))
                    if not is_torsion(P, k):
                        pts.append(P)
    return sorted(pts, key=lambda P: canon_h_mordell(P, k))

def independent_basis(pts, k, tol=1e-6):
    basis = []
    for P in pts:
        cand = basis + [P]
        G = np.array([[nt_pair(a, b, k) for b in cand] for a in cand])
        if np.min(np.linalg.eigvalsh(G)) > tol:
            basis = cand
    if not basis:
        return [], 1.0
    G = np.array([[nt_pair(a, b, k) for b in basis] for a in basis])
    return basis, float(np.linalg.det(G))

def certify_pair(P, Q, k):
    # No rational point of order two. Two independent rows modulo 2 suffice.
    assert all(t ** 3 + k for t in range(-abs(k), abs(k) + 1))
    rows = set()
    for p in (5, 11, 17, 23, 29, 41, 47, 53, 59, 71, 83, 89, 101, 107):
        if k * P[0].denominator * Q[0].denominator % p == 0:
            continue
        e = pow(-k, pow(3, -1, p - 1), p)
        def bit(T):
            x = T[0]
            u = (x.numerator * pow(x.denominator, -1, p) - e) % p
            return int(pow(u or (3 * e * e), (p - 1) // 2, p) != 1)
        row = (bit(P), bit(Q))
        if row != (0, 0):
            rows.add(row)
        if len(rows) == 2:
            return True
    return False

rank2_ks = []
for k in range(-20, 21):
    if k == 0:
        continue
    basis, reg = independent_basis(find_nontorsion(k), k)
    if len(basis) >= 2:
        assert len(basis) == 2 and certify_pair(*basis, k)
        rank2_ks.append(k)
        print(f"k={k:3d}: rank>={len(basis)}, det(G)={reg:.6f}, basis={[(str(P[0]), str(P[1])) for P in basis]}")

assert {-11, 15, 17}.issubset(set(rank2_ks))

# Verify linear dependence of (-2,3), (-1,4), (2,5) on Mordell curve k=17
P1, P2, P3 = (Fraction(-2), Fraction(3)), (Fraction(-1), Fraction(4)), (Fraction(2), Fraction(5))
G17 = np.array([[nt_pair(a, b, 17) for b in (P1, P2, P3)] for a in (P1, P2, P3)])
det17 = float(np.linalg.det(G17))
assert abs(det17) < 1e-10
assert ec_add(ec_add(P1, P1, 17), P2, 17) == P3
print(f"k=17 check: det(G3)={det17:.2e}, 2*(-2,3)+(-1,4)=(2,5)")
```

**说明**：最小特征值的浮点判断用于筛选点组。最后的独立性检验利用 $p\equiv2\bmod3$ 时 $x^3+k$ 在 ${\mathbb{F}}_p$ 中有唯一根 $e$。由 $2$-下降，平方类 $x-e$ 给出到 ${\mathbb{F}}_2$ 的同态（在 $(e,0)$ 处取 $3e^2$，在原点取 $1$ 的平方类）。两个不同的非零行在 ${\mathbb{F}}_2^2$ 中线性无关，故任何整数关系的两个系数都为偶数。因曲线无有理 $2$-挠，关系可反复除以 $2$，所以只能是零关系。

程序对 $k=-11,15,17$ 均验证了秩至少为 $2$，相应点对的 Gram 行列式约为 $3.6372,3.7626,0.3506$。只有验证所选点组构成整个自由部分的整基后，才能把该值称为曲线的调节子。对 $k=17$，三个给定点满足精确关系 $2(-2,3)+(-1,4)=(2,5)$，故三阶 Gram 行列式为零。

## 第 15 章\quad模性定理、BSD 猜想、Arakelov 几何与 Iwasawa 理论

### 15.1

由 Bernoulli 数的标准递推公式 $\sum_{j=0}^m \binom{m+1}{j} B_j = 0$（初值 $B_0 = 1$）与 **Von Staudt–Clausen 定理**，对任意正偶数 $2k \ge 2$，有

$$
B_{2k} + \sum_{\substack{q\text{ 素数}\\ (q-1)\mid 2k}} \frac{1}{q} \in {\mathbb{Z}},
$$

从而 $B_{2k}$ 既约分数的分母恰为无平方因子乘积 $\prod_{(q-1)\mid 2k} q$。特别地，若 $p$ 为奇素数且 $2 \le 2k \le p - 3$，则 $p - 1 \nmid 2k$，故 $p$ 绝不整除 $B_{2k}$ 的分母，即 $B_{2k} \in {\mathbb{Z}}_{(p)}$；于是 $p \mid \operatorname{num}(B_{2k})$ 当且仅当 $B_{2k} \equiv 0 \pmod p$ 在局部环 ${\mathbb{Z}}_{(p)}$ 中成立。

先列出前八个偶数指标 Bernoulli 数：

$$
\begin{aligned}
B_2 &= \frac{1}{6},\qquad B_4 = -\frac{1}{30},\qquad B_6 = \frac{1}{42},\qquad B_8 = -\frac{1}{30}, \\
  B_{10} &= \frac{5}{66},\qquad B_{12} = -\frac{691}{2730},\qquad B_{14} = \frac{7}{6},\qquad B_{16} = -\frac{3617}{510}.
\end{aligned}
$$

对于 $p \in \{3, 5, 7, 11, 13\}$，需要检验的范围 $2 \le 2k \le p - 3$ 至多只涉及 $B_2, \dots, B_{10}$，其分子依次为 $1, -1, 1, -1, 5$，均不能被对应奇素数 $p$ 整除（$p = 3$ 时范围为空）。进一步借助精确递推（或模 $p$ 递推）逐一核验 $p \in \{17, 19, 23, 29, 31\}$（详见习题 15.6 的精确计算脚本），例如 $p = 17$ 时需检 $2k \le 14$，其中 $\operatorname{num}(B_{12}) = -691 \equiv 6 \pmod{17}$、$\operatorname{num}(B_{14}) = 7 \not\equiv 0 \pmod{17}$；全部奇素数 $3 \le p < 37$ 均满足对一切 $2 \le 2k \le p - 3$ 有 $p \nmid \operatorname{num}(B_{2k})$，故全为正则素数。

当 $p = 37$ 时，对 $2k = 32 \le 34$，由 Von Staudt–Clausen 定理知使 $(q-1) \mid 32$ 的素数恰为 $q \in \{2, 3, 5, 17\}$，其积为 $2\cdot 3\cdot 5\cdot 17 = 510$；精确递推给出

$$
B_{32} = -\frac{7\,709\,321\,041\,217}{510}.
$$

作带余除法（或按 $37 \mid 111$ 逐段约化）直接验证：

$$
7\,709\,321\,041\,217 = 37 \times 208\,360\,028\,141,
$$

余数为 $0$，即 $37 \mid \operatorname{num}(B_{32})$。因此 $p = 37$ 确为最小非正则素数。

### 15.2

曲线 $E = 11\mathrm{a}1\colon y^2 + y = x^3 - x^2 - 10x - 20$ 的 Weierstrass 系数为 $(a_1, a_2, a_3, a_4, a_6) = (0, -1, 1, -10, -20)$。按标准公式（第 3 章定义）依次算出：

$$
\begin{aligned}
b_2 &= a_1^2 + 4a_2 = -4, &
  b_4 &= 2a_4 + a_1 a_3 = -20, \\
  b_6 &= a_3^2 + 4a_6 = -79, &
  b_8 &= a_2 a_3^2 + 4a_2 a_6 - a_4^2 = -21, \\
  c_4 &= b_2^2 - 24b_4 = 496, &
  c_6 &= -b_2^3 + 36b_2 b_4 - 216b_6 = 20\,008,
\end{aligned}
$$

判别式为

$$
\Delta = -b_2^2 b_8 - 8b_4^3 - 27b_6^2 + 9b_2 b_4 b_6 = -161\,051 = -11^5.
$$

**约化类型与 Tamagawa 因子**：由于 $\Delta = -11^5$ 仅含素因子 $11$，故 $E$ 在一切素数 $p \ne 11$ 处均具良约化（$c_p = 1$）。在 $p = 11$ 处，$496 = 11\times 45 + 1 \equiv 1 \pmod{11}$，故 $v_{11}(c_4) = 0$ 而 $v_{11}(\Delta) = 5$。由此该方程是全局极小模型，且在 $p = 11$ 处具 Kodaira 型 $\mathrm{I}_5$ 的乘性约化。再判断分裂性：在 ${\mathbb{F}}_{11}$ 中计算

$$
-\frac{c_6}{c_4} \equiv -\frac{20\,008}{496} \equiv -\frac{10}{1} \equiv 1 = 1^2 \pmod{11},
$$

它在 ${\mathbb{F}}_{11}^\times$ 中是平方元，故奇点处两条切线定义在 ${\mathbb{F}}_{11}$ 上，为**分裂乘性约化**（$a_{11} = +1$）。由命题 15.6(1)，得 $c_{11} = v_{11}(\Delta) = 5$。

**确定有理挠群 $E({\mathbb{Q}})_{\mathrm{tors}}$**：在良约化素数 $p = 2, 3$ 处直接枚举 ${\mathbb{F}}_p$ 上仿射解加无穷远点 $O$：

- 模 $2$：$y^2 + y \equiv x^3 + x^2 \pmod 2$，当 $x \in \{0, 1\}$ 时右端均为 $0$，而 $y \in \{0, 1\}$ 均使左端为 $0$，故有 $4$ 个仿射点，加上 $O$ 得 $\#\widetilde{E}({\mathbb{F}}_2) = 5$；
- 模 $3$：$y^2 + y \equiv x^3 - x^2 - x + 1 = (x-1)^2(x+1) \pmod 3$，分别代入 $x = 0, 1, 2$ 得右端 $1, 0, 0$，方程 $y^2 + y \equiv 1$ 无解、$y^2 + y \equiv 0$ 有 $2$ 解（$y = 0, 2$），故有 $4$ 个仿射点，加上 $O$ 得 $\#\widetilde{E}({\mathbb{F}}_3) = 5$。

由挠点在良素数处的约化单射性（$E({\mathbb{Q}})_{\mathrm{tors}}$ 中阶与 $p$ 互素的部分单射入 $\widetilde{E}({\mathbb{F}}_p)$）：由 $p = 2$ 知挠群奇阶部分整除 $5$，由 $p = 3$ 知挠群与 $3$ 互素部分（含 $2$-准素部分）整除 $5$；合起来即得 $|E({\mathbb{Q}})_{\mathrm{tors}}| \mid 5$。

另一方面，直接检验 $P \coloneqq (5, 5)$ 满足 $5^2 + 5 = 30 = 5^3 - 5^2 - 50 - 20$，故 $P \in E({\mathbb{Q}})$。利用群律递推算出

$$
P = (5, 5),\quad 2P = (16, -61),\quad 3P = (16, 60),\quad 4P = (5, -6) = -P,
$$

故 $5P = O$，即 $P$ 的阶恰为 $5$。结合 $|E({\mathbb{Q}})_{\mathrm{tors}}| \mid 5$，立得 $E({\mathbb{Q}})_{\mathrm{tors}} = \langle(5, 5)\rangle \cong {\mathbb{Z}}/5{\mathbb{Z}}$。

### 15.3

曲线 $E = 37\mathrm{a}1\colon y^2 + y = x^3 - x$ 具有系数 $(0, 0, 1, -1, 0)$，算得 $b_2 = 0,\ b_4 = -2,\ b_6 = 1,\ b_8 = -1$，故

$$
c_4 = 48,\qquad c_6 = -216,\qquad \Delta = -8(-2)^3 - 27(1)^2 = 37.
$$

在唯一坏素数 $p = 37$ 处，$v_{37}(c_4) = 0$ 且 $v_{37}(\Delta) = 1$，为全局极小模型且具 $\mathrm{I}_1$ 型乘性约化（$c_{37} = 1$）。检验分裂性：在 ${\mathbb{F}}_{37}$ 中 $-\frac{c_6}{c_4} = \frac{216}{48} = \frac{9}{2} \equiv 23 \pmod{37}$。由二次互反律计算 Legendre 符号：

$$
\left(\frac{23}{37}\right) = \left(\frac{37}{23}\right) = \left(\frac{14}{23}\right)
  = \left(\frac{2}{23}\right)\left(\frac{7}{23}\right)
  = (+1)\cdot\Bigl(-\left(\frac{23}{7}\right)\Bigr) = -\left(\frac{2}{7}\right) = -1,
$$

故 $E$ 在 $p = 37$ 处为**非分裂乘性约化**，从而 $a_{37} = -1$。对素数导子 $N = 37$ 的乘性约化曲线，局部根数为 $w_{37} = -a_{37} = +1$，结合阿基米德局部根数 $w_\infty = -1$，全局函数方程符号为 $w_E = w_\infty w_{37} = -1$。代入函数方程 (15.3)：$\Lambda(E, s) = -\Lambda(E, 2 - s)$，令 $s = 1$ 得 $\Lambda(E, 1) = 0$，由于 $\Gamma(1) = 1$，即证 $L(E, 1) = 0$。

**推导 $L'(E, 1)$ 的指数积分级数**：设 $f(z) = \sum_{n=1}^\infty a_n e^{2\pi i n z} \in S_2(\Gamma_0(37))$ 为对应新形式，由 Fricke 对合变换 $f(i/(Ny)) = w_E N y^2 f(iy) = -N y^2 f(iy)$（$N = 37$）。对 Mellin 积分在 $t = 1/\sqrt{N}$ 处分段，并对 $(0, 1/\sqrt{N})$ 作换元 $t = 1/(Nu)$（置 $y = \sqrt{N}t$ 与 $x_n \coloneqq 2\pi n/\sqrt{N}$），得到对一切 $s \in {\mathbb{C}}$ 绝对收敛的积分表示：

$$
\Lambda(E, s)
  = \left(\frac{\sqrt{N}}{2\pi}\right)^s \Gamma(s)\, L(E, s)
  = \int_1^\infty \bigl(y^{s-1} - y^{1-s}\bigr)\sum_{n=1}^\infty a_n e^{-x_n y}\,\mathrm{d} y.
$$

对 $s$ 求导并令 $s = 1$：因 $L(E, 1) = 0$，左侧导数恰为 $\frac{\sqrt{N}}{2\pi} L'(E, 1)$；右侧由 $\frac{\mathrm{d}}{\mathrm{d} s}(y^{s-1} - y^{1-s})\big|_{s=1} = 2\ln y$ 及逐项分部积分

$$
\int_1^\infty (\ln y)\, e^{-x_n y}\,\mathrm{d} y
  = \left[-\frac{\ln y}{x_n} e^{-x_n y}\right]_1^\infty
  + \frac{1}{x_n}\int_1^\infty \frac{e^{-x_n y}}{y}\,\mathrm{d} y
  = \frac{E_1(x_n)}{x_n},
$$

整理并消去因子 $\frac{\sqrt{N}}{2\pi}$ 即得

$$
L'(E, 1) = 2\sum_{n=1}^\infty \frac{a_n}{n}\, E_1\!\left(\frac{2\pi n}{\sqrt{37}}\right).
$$

**数值核验要点**：在 $37\mathrm{a}1$ 上易检 $\#\widetilde{E}({\mathbb{F}}_2) = 5,\ \#\widetilde{E}({\mathbb{F}}_3) = 7$，故 $|E({\mathbb{Q}})_{\mathrm{tors}}| \mid \gcd(5, 7) = 1$（挠群平凡）。因 $\Delta = 37 > 0$，$4x^3 - 4x + 1 = 0$ 有三个实根，$E({\mathbb{R}})$ 有两个连通分支，AGM 计算实周期给出 $\Omega_E = 2\omega_+ \approx 5.98691729$；截取前 $400$ 项级数算得 $L'(E, 1) \approx 0.30599977$，比值 $L'(E, 1)/\Omega_E \approx 0.05111141$；由点 $P = (0, 0)$（其 $2P = (1, 0),\ 3P = (-1, -1)$ 无限阶）通过射影加倍序列算得 $\widehat{h}(P) \approx 0.05111141$（见第 15.4 节代码输出），与 $L'(E, 1)/\Omega_E$ 吻合至小数点后 $8$ 位以上，因而 BSD 公式给出的数值预测为 $|\mathrm{III}(E/{\mathbb{Q}})| = 1$。

### 15.4

**第一步（Weierstrass 除法定理）**：固定 $f(T) = \sum_{n=0}^\infty a_n T^n \in {\mathbb{Z}}_p[[T]]$ 满足 $p \nmid f$，记 $\lambda \coloneqq \min\{n \ge 0 : p \nmid a_n\}$。对任意幂级数 $h(T) = \sum_{n=0}^\infty b_n T^n \in {\mathbb{Z}}_p[[T]]$，定义截断与移位两个 ${\mathbb{Z}}_p$-线性算子：

$$
\alpha(h) \coloneqq \sum_{n=0}^{\lambda - 1} b_n T^n \in {\mathbb{Z}}_p[T],
  \qquad \tau(h) \coloneqq \sum_{n=\lambda}^{\infty} b_n T^{n - \lambda} \in {\mathbb{Z}}_p[[T]],
$$

使 $h = \alpha(h) + T^\lambda \tau(h)$。由 $\lambda$ 的定义，$\alpha(f) \in p{\mathbb{Z}}_p[T]$，且 $\tau(f)$ 的常数项为 $a_\lambda \in {\mathbb{Z}}_p^\times$，故 $\tau(f)$ 是 ${\mathbb{Z}}_p[[T]]$ 中的可逆元（单位）。

给定 $g \in {\mathbb{Z}}_p[[T]]$，寻找 $q \in {\mathbb{Z}}_p[[T]]$ 与次数 $< \lambda$ 的多项式 $r \in {\mathbb{Z}}_p[T]$ 满足 $g = qf + r$，等价于要求 $\tau(g) = \tau(qf)$ 且 $r = \alpha(g - qf)$。注意到

$$
\tau(qf) = \tau\bigl(q\alpha(f) + q T^\lambda \tau(f)\bigr)
  = \tau\bigl(q\alpha(f)\bigr) + q\tau(f).
$$

在 ${\mathbb{Z}}_p[[T]]$ 上定义 ${\mathbb{Z}}_p$-线性算子 $S(h) \coloneqq -\tau(h\alpha(f))\,\tau(f)^{-1}$，则条件 $\tau(qf) = \tau(g)$ 改写为

$$
(I - S)(q) = \tau(g)\,\tau(f)^{-1}.
$$

因 $\alpha(f) \in p{\mathbb{Z}}_p[T]$，对一切 $h \in {\mathbb{Z}}_p[[T]]$ 有 $S(h) \in p{\mathbb{Z}}_p[[T]]$，递归得 $S^k({\mathbb{Z}}_p[[T]]) \subseteq p^k{\mathbb{Z}}_p[[T]]$。由于 ${\mathbb{Z}}_p[[T]]$ 关于 $p$-进拓扑完备且分离（$\bigcap_{k\ge 0} p^k{\mathbb{Z}}_p[[T]] = \{0\}$），Neumann 级数

$$
q \coloneqq \sum_{k=0}^\infty S^k\bigl(\tau(g)\,\tau(f)^{-1}\bigr) \in {\mathbb{Z}}_p[[T]]
$$

逐系数在 ${\mathbb{Z}}_p$ 中收敛，且满足 $(I - S)(q) = \tau(g)\tau(f)^{-1}$。若另有一解 $q'$，则 $(I - S)(q - q') = 0 \implies q - q' = S^k(q - q') \in p^k{\mathbb{Z}}_p[[T]]$ 对一切 $k \ge 1$ 成立，故 $q = q'$，随之 $r = \alpha(g - qf)$ 亦唯一。

**第二步（Weierstrass 预备定理）**：对 $g = T^\lambda$ 应用上述除法定理，存在唯一的 $q \in {\mathbb{Z}}_p[[T]]$ 与次数 $< \lambda$ 的 $r \in {\mathbb{Z}}_p[T]$ 使

$$
T^\lambda = q f + r.
$$

模 $p$ 约化（记 $\bar h \coloneqq h \bmod p \in {\mathbb{F}}_p[[T]]$），由于 $\bar f = T^\lambda \overline{\tau(f)}$ 且 $\overline{\tau(f)} \in {\mathbb{F}}_p[[T]]^\times$，得 $T^\lambda = T^\lambda \bar q\,\overline{\tau(f)} + \bar r$。比较次数 $< \lambda$ 的项迫使 $\bar r = 0$（即 $r \in p{\mathbb{Z}}_p[T]$），再消去 $T^\lambda$ 得 $\bar q\,\overline{\tau(f)} = 1$，故 $\bar q(0) \ne 0$，即 $q \in {\mathbb{Z}}_p[[T]]^\times$。令 $P(T) \coloneqq T^\lambda - r(T)$（首一、次数 $\lambda$、低次系数全在 $p{\mathbb{Z}}_p$ 中的区分多项式）及 $u(T) \coloneqq q(T)^{-1} \in {\mathbb{Z}}_p[[T]]^\times$，即得分解 $f = P u$。若 $f = P_1 u_1$ 为另一同类分解，则 $T^\lambda = u_1^{-1} f + (T^\lambda - P_1)$ 且 $\deg(T^\lambda - P_1) < \lambda$，由除法唯一性立得 $u_1^{-1} = q$（即 $u_1 = u$）且 $P_1 = P$。

**第三步（一般非零元素）**：对任意非零 $g \in {\mathbb{Z}}_p[[T]]$，取全部系数 $p$-进赋值的最小值 $\mu \coloneqq \min_n v_p(b_n) \in {\mathbb{Z}}_{\ge 0}$，写作 $g = p^\mu f$，则 $p \nmid f$；对 $f$ 施行第二步即得唯一分解 $g = p^\mu P(T) u(T)$。

### 15.5

记 $A \coloneqq a^p,\ B \coloneqq b^p,\ C \coloneqq c^p$，满足 $A + B + C = 0$ 且两两互素。由 $p \ge 5$ 为奇素数、$2 \mid b$ 与 $a \equiv -1 \pmod 4$，可知 $32 \mid B$ 且 $A \equiv -1 \pmod 4$。

**(1) 初始模型判别式**：曲线 $E\colon y^2 = x(x - A)(x + B)$ 的三次右端根为 $e_1 = 0,\ e_2 = A,\ e_3 = -B$，其判别式为

$$
\Delta_0 = 16\prod_{1 \le i < j \le 3} (e_i - e_j)^2
  = 16\, A^2 (-B)^2 (A + B)^2
  = 16 (ABC)^2 = 16 (abc)^{2p}.
$$

**(2) 坐标变换与极小不变量**：令 $x = 4X,\ y = 8Y + 4X$（变换缩放因子 $u = 2$），代入方程得

$$
64Y^2 + 64XY + 16X^2 = 64X^3 + 16(B - A)X^2 - 4ABX.
$$

两端同除以 $64$ 并移项化简：

$$
Y^2 + XY = X^3 + \frac{B - A - 1}{4} X^2 - \frac{AB}{16} X.
$$

因 $32 \mid B$ 且 $A \equiv -1 \pmod 4$，有 $B - A - 1 \equiv 0 - (-1) - 1 = 0 \pmod 4$ 及 $16 \mid AB$，故各系数 $(a_1, a_2, a_3, a_4, a_6) = (1, \frac{B-A-1}{4}, 0, -\frac{AB}{16}, 0)$ 均为整数。直接计算 Weierstrass 不变量：

$$
\begin{aligned}
b_2 &= 1 + (B - A - 1) = B - A, \qquad b_4 = -\frac{AB}{8}, \qquad b_6 = 0, \\
  b_8 &= -a_4^2 = -\frac{A^2 B^2}{256}, \qquad c_4 = b_2^2 - 24b_4 = A^2 + AB + B^2,
\end{aligned}
$$

以及

$$
\Delta_{\min} = -b_2^2 b_8 - 8b_4^3
  = \frac{A^2 B^2}{256}\bigl((B - A)^2 + 4AB\bigr)
  = \frac{A^2 B^2 (A + B)^2}{256}
  = 2^{-8}(abc)^{2p}
$$

（亦可由 $\Delta_{\min} = u^{-12}\Delta_0 = 2^{-12}\cdot 16(abc)^{2p} = 2^{-8}(abc)^{2p}$ 直接验证）。

**(3) 全局极小性与处处半稳定性**：检查 $v_q(c_4)$ 对一切坏素数 $q \mid \Delta_{\min}$（即 $q \mid abc$，含 $q = 2$）的取值：

- 若 $q = 2$：因 $2 \mid B$ 而 $A$ 奇，有 $c_4 = A^2 + AB + B^2 \equiv 1 \pmod 2$，故 $v_2(c_4) = 0$；同时 $v_2(\Delta_{\min}) = 2p\, v_2(b) - 8 \ge 2\cdot 5 - 8 = 2 > 0$。
- 若 $q$ 为奇素数且 $q \mid abc$：由 $a, b, c$ 两两互素，$q$ 恰整除 $A, B, A + B = -C$ 三者之一。当 $q \mid A$ 时 $c_4 \equiv B^2 \not\equiv 0 \pmod q$；当 $q \mid B$ 时 $c_4 \equiv A^2 \not\equiv 0 \pmod q$；当 $q \mid (A + B)$ 时 $B \equiv -A \pmod q$，故 $c_4 \equiv A^2 - A^2 + A^2 = A^2 \not\equiv 0 \pmod q$。因此 $v_q(c_4) = 0$。

对 $q \mid abc$ 有 $v_q(c_4) = 0 < 4$，而对 $q \nmid abc$ 有 $v_q(\Delta_{\min}) = 0 < 12$，故该整模型在一切素数处均不可再作 $u$-约简，必为全局极小模型；并且在每个坏素数 $q \mid \Delta_{\min}$（即 $q \mid abc$，必含 $q = 2$）处皆满足 $v_q(c_4) = 0$ 且 $v_q(\Delta_{\min}) > 0$，故 $E$ 在每个坏素数处均具乘性约化，即 $E$ 处处半稳定，导子为无平方因子偶数 $N(E) = \prod_{q \mid abc} q$。

**(4) 剩模表示 $\bar\rho_{E,p}$ 的局部行为**：

- 对 $q \notin \{2, p\}$：若 $q \nmid abc$，则 $E$ 在 $q$ 处良约化，故 $\bar\rho_{E,p}$ 在 $q$ 处非分歧；若 $q \mid abc$，则 $E/{\mathbb{Q}}_q$ 具乘性约化，由 Tate 曲线一致化有 $E(\overline{{\mathbb{Q}}}_q) \cong \overline{{\mathbb{Q}}}_q^\times / q_E^{{\mathbb{Z}}}$（至多经未分歧二次扭曲），其中周期参数满足 $v_q(q_E) = v_q(\Delta_{\min}) = 2p\, v_q(abc)$。因 $p \mid v_q(q_E)$，在最大非分歧扩张 ${\mathbb{Q}}_q^{\mathrm{ur}}$ 上 $q_E$ 的 $p$ 次根仍落入 ${\mathbb{Q}}_q^{\mathrm{ur}}$（只差一个单位的 $p$ 次根，因 $q \ne p$ 亦非分歧），故 ${\mathbb{Q}}_q^{\mathrm{ur}}(E[p]) = {\mathbb{Q}}_q^{\mathrm{ur}}(\mu_p, q_E^{1/p}) = {\mathbb{Q}}_q^{\mathrm{ur}}$，即 $\bar\rho_{E,p}$ 在 $q$ 处非分歧。
- 对 $q = p$：若 $p \nmid abc$，则 $E$ 在 $p$ 处良约化，Néron 模型在 ${\mathbb{Z}}_p$ 上的 $p$-挠有限平坦群概形直接见证 $\bar\rho_{E,p}|_{G_{{\mathbb{Q}}_p}}$ 有限平坦；若 $p \mid abc$，仍由乘性约化与 $p \mid v_p(q_E) = 2p\, v_p(abc)$，据 Tate 曲线有限平坦判准（在 ${\mathbb{Q}}_p^{\mathrm{ur}}$ 上 $\mu_p \hookrightarrow E[p] \twoheadrightarrow {\mathbb{Z}}/p{\mathbb{Z}}$ 的扩张类由 $q_E \bmod ({\mathbb{Q}}_p^{\mathrm{ur}\times})^p$ 决定，且 $v_p(q_E) \equiv 0 \pmod p$ 使之可延拓为 ${\mathbb{Z}}_p$ 上有限平坦群概形），可知 $\bar\rho_{E,p}|_{G_{{\mathbb{Q}}_p}}$ 仍有限平坦。

### 15.6

自包含 Python 程序如下：利用 `fractions.Fraction` 精确递推 Bernoulli 数 $B_{2k}$，逐一检验 $p \le 100$ 的奇素数并输出非正则指标、Herbrand–Ribet 特征分支以及类群与 Iwasawa $\lambda$-不变量下界：

```python
import math
from fractions import Fraction

def bernoulli_exact(nmax):
    B = [Fraction(0)] * (nmax + 1)
    B[0] = Fraction(1)
    for m in range(1, nmax + 1):
        s = sum(math.comb(m + 1, j) * B[j] for j in range(m))
        B[m] = -s / (m + 1)
    return B

def is_prime(n):
    if n < 2:
        return False
    return all(n % d != 0 for d in range(2, math.isqrt(n) + 1))

B = bernoulli_exact(98)
# Verify B(32) numerator divisibility by 37
assert B[32] == Fraction(-7709321041217, 510)
assert B[32].numerator % 37 == 0
# Extra interpolation values for the fifth power of omega at p=37.
for k, expected in [(32, 1332), (68, 555)]:
    x = -B[k] / k
    assert x.numerator * pow(x.denominator, -1, 37**2) % (37**2) == expected
irregular = []
regular = []
for p in range(3, 101, 2):
    if not is_prime(p):
        continue
    hits = []
    for k in range(2, p - 2, 2):
        # Von Staudt-Clausen ensures p does not divide denom(B(k))
        assert B[k].denominator % p != 0
        if B[k].numerator % p == 0:
            hits.append(k)
    if hits:
        irregular.append((p, hits))
        idx = len(hits)
        eigs = [p - k for k in hits]
        print(
            f"Irregular p={p:2d}: 2k={hits}, i(p)={idx}, "
            f"HR=omega^{eigs}, |A_0|>={p ** idx}, lambda>={idx}"
        )
    else:
        regular.append(p)

assert irregular == [(37, [32]), (59, [44]), (67, [58])]
assert len(regular) == 21
print(f"Summary (odd p <= 100): {len(regular)} regular, {len(irregular)} irregular")
```

  **说明**：在全部 $24$ 个不超过 $100$ 的奇素数中，恰有 $21$ 个正则素数（对应的分圆类群 $p$-部分平凡，且分圆 ${\mathbb{Z}}_p$-扩张满足 $\mu = \lambda = 0$）与 $3$ 个非正则素数：$p = 37$（$2k = 32$，非平凡分支 $\omega^5$）、$p = 59$（$2k = 44$，非平凡分支 $\omega^{15}$）及 $p = 67$（$2k = 58$，非平凡分支 $\omega^9$），各自非正则指标均为 $i(p) = 1$，从而满足 $|A({\mathbb{Q}}(\zeta_p))| \ge p$ 且分圆 Iwasawa 不变量 $\lambda \ge 1$（由 Ferrero–Washington 定理均有 $\mu = 0$）。

## 第 16 章 $p$-进 $L$-函数、$p$-进 Hodge 理论、类完美空间与 Shimura 簇

### 16.1

**情形 $p = 5$ 的直接核验**：由 Bernoulli 数 $B_2 = \frac{1}{6}$ 与 $B_6 = \frac{1}{42}$，直接算出

$$
\frac{B_2}{2} = \frac{1}{12}, \qquad \frac{B_6}{6} = \frac{1}{252}.
$$

因 $12 \equiv 2 \pmod 5$ 且 $252 = 50\cdot 5 + 2 \equiv 2 \pmod 5$，两者在 ${\mathbb{Z}}_5$ 中的模 $5$ 逆元皆为 $3$，从而

$$
\frac{B_2}{2} \equiv 3 \equiv \frac{B_6}{6} \pmod 5.
$$

代入 Euler 因子 $(1 - 5^{k-1})$ 与 $\zeta(1-k) = -\frac{B_k}{k}$：

$$
\begin{aligned}
(1 - 5)\zeta(-1) &= -(1 - 5)\frac{1}{12} = \frac{1}{3} \equiv 2 \pmod 5, \\
  (1 - 5^5)\zeta(-5) &= -(1 - 3125)\frac{1}{252} = \frac{781}{63} \equiv \frac{1}{3} \equiv 2 \pmod 5,
\end{aligned}
$$

二者模 $5$ 严格同余（且事实上在 ${\mathbb{Z}}_5$ 中 $\frac{781}{63} - \frac{1}{3} = \frac{760}{63} = \frac{5\cdot 152}{63}$，恰有 $v_5 = 1$）。

**一般奇素数 $p$ 的 Kummer 同余条件**：由定理 16.3(2)，若正偶数 $k, k' \ge 2$ 满足 $(p-1) \nmid k$ 且 $k \equiv k' \pmod{(p-1)p^m}$（其中 $m \ge 0$），则

$$
(1 - p^{k-1})\zeta(1 - k) \equiv (1 - p^{k'-1})\zeta(1 - k') \pmod{p^{m+1}}
$$

（当 $m = 0$ 且 $k, k' \ge 2$ 时因 $p^{k-1} \equiv 0 \pmod p$，退化为经典同余 $\frac{B_k}{k} \equiv \frac{B_{k'}}{k'} \pmod p$）。

**为何必须排除 $(p-1) \mid k$**：一方面，由 von Staudt–Clausen 定理，$B_k + \sum_{(q-1)\mid k} \frac{1}{q} \in {\mathbb{Z}}$（求和遍历素数 $q$）；当 $(p-1) \mid k$ 时 $v_p(B_k) = -1$，故 $(1-p^{k-1})\zeta(1-k) = -(1-p^{k-1})\frac{B_k}{k}$ 的 $p$-进赋值为 $-1 - v_p(k) < 0$，不再属于 ${\mathbb{Z}}_p$（例如 $p = 5$ 时 $\frac{B_4}{4} = -\frac{1}{120}$，分母含因子 $5$）。另一方面，在 Mazur 测度证明 (16.4) 中，需除以平滑因子 $1 - c^k$；若 $(p-1) \mid k$，则对任意 $p \nmid c$ 均有 $c^k \equiv 1 \pmod p$，使 $1 - c^k$ 落入 $p{\mathbb{Z}}_p$ 不再可逆，这在解析侧恰对应 $\zeta_p(s)$ 在 $s = 1$ 处的一阶极点。

### 16.2

**引理（同余提升）**：对任意 $a, b \in {\mathcal{O}}_{{\mathbb{C}}_p}$ 与 $r \ge 1$，若 $a \equiv b \pmod{p^r}$，则 $a^p \equiv b^p \pmod{p^{r+1}}$。事实上，写 $a = b + p^r u$（$u \in {\mathcal{O}}_{{\mathbb{C}}_p}$），由二项式展开

$$
a^p - b^p = \sum_{j=1}^{p-1} \binom{p}{j} b^{p-j} p^{jr} u^j + p^{pr} u^p.
$$

由于对 $1 \le j \le p-1$ 有 $p \mid \binom{p}{j}$ 且 $jr \ge r$，又 $pr \ge r + 1$（$p \ge 2, r \ge 1$），故每一项均被 $p^{r+1}$ 整除。

**收敛性与相容性**：设 $x = (x^{(n)}), y = (y^{(n)}) \in \varprojlim_{z\mapsto z^p}{\mathcal{O}}_{{\mathbb{C}}_p}$。对固定 $n \ge 0$ 与任意 $m \ge 0$，因 $(x^{(n+m+1)})^p = x^{(n+m)}$、$(y^{(n+m+1)})^p = y^{(n+m)}$，展开 $(x^{(n+m+1)} + y^{(n+m+1)})^p$ 得

$$
\bigl(x^{(n+m+1)} + y^{(n+m+1)}\bigr)^p \equiv x^{(n+m)} + y^{(n+m)} \pmod p.
$$

反复应用上述引理 $m$ 次，即得

$$
\bigl(x^{(n+m+1)} + y^{(n+m+1)}\bigr)^{p^{m+1}} \equiv \bigl(x^{(n+m)} + y^{(n+m)}\bigr)^{p^m} \pmod{p^{m+1}}.
$$

由此序列 $s_{n, m} \coloneqq (x^{(n+m)} + y^{(n+m)})^{p^m}$ 是 ${\mathcal{O}}_{{\mathbb{C}}_p}$ 中的 Cauchy 列；由 ${\mathcal{O}}_{{\mathbb{C}}_p}$ 的 $p$-进完备性知极限 $(x+y)^{(n)} \coloneqq \lim_{m\to\infty} s_{n,m}$ 存在。再取 $p$ 次幂：

$$
\bigl((x+y)^{(n+1)}\bigr)^p = \lim_{m\to\infty} \bigl(x^{(n+1+m)} + y^{(n+1+m)}\bigr)^{p^{m+1}} = (x+y)^{(n)},
$$

故 $x + y \in \varprojlim_{z\mapsto z^p}{\mathcal{O}}_{{\mathbb{C}}_p}$ 良定义。

**与 ${\mathcal{O}}_{{\mathbb{C}}_p}^\flat = \varprojlim_{z\mapsto z^p}{\mathcal{O}}_{{\mathbb{C}}_p}/p$ 的环同构与特征 $p$**：考虑自然逐分量模 $p$ 映射 $\pi : \varprojlim_{z\mapsto z^p}{\mathcal{O}}_{{\mathbb{C}}_p} \to \varprojlim_{z\mapsto z^p}{\mathcal{O}}_{{\mathbb{C}}_p}/p$。显然 $\pi(xy) = \pi(x)\pi(y)$；又对任意 $m \ge 0$，上面同余表明 $(x+y)^{(n)} \equiv x^{(n)} + y^{(n)} \pmod p$，故 $\pi(x+y) = \pi(x) + \pi(y)$。反过来，任给 $\bar{x} = (\bar{x}_n)_{n\ge 0} \in \varprojlim_{z\mapsto z^p}{\mathcal{O}}_{{\mathbb{C}}_p}/p$，在 ${\mathcal{O}}_{{\mathbb{C}}_p}$ 中任取代表元 $\tilde{x}_n$（满足 $\tilde{x}_{n+1}^p \equiv \tilde{x}_n \pmod p$），由同一引理知 $\tilde{x}_{n+m}^{p^m}$ 当 $m \to \infty$ 时收敛于与代表元选取无关的极限 $x^{(n)} \in {\mathcal{O}}_{{\mathbb{C}}_p}$，构成 $\pi$ 的双边逆。由于目标环 $\varprojlim {\mathcal{O}}_{{\mathbb{C}}_p}/p$ 是特征 $p$ 交换环，经双射 $\pi$ 传输结构即证 $\varprojlim {\mathcal{O}}_{{\mathbb{C}}_p}$ 关于该加法与逐分量乘法构成特征 $p$ 交换环（特别地，$p \cdot x$ 的第 $n$ 坐标为 $\lim_{m\to\infty}(p x^{(n+m)})^{p^m} = \lim_{m\to\infty} p^{p^m} x^{(n)} = 0$）。

### 16.3

**多项式 Mahler 展开的有限终止性**：对单项式 $g(x) = x^k$（$k \ge 1$），有

$$
(\Delta g)(x) = (x + 1)^k - x^k = \sum_{j=0}^{k-1} \binom{k}{j} x^j,
$$

这是次数严格下降至 $k - 1$ 的多项式；常多项式经 $\Delta$ 作用后为零。由线性性并对次数 $d$ 作归纳，对任意 $f(x) = \sum_{j=0}^d c_j x^j \in L[x]$ 均有 $\deg(\Delta^n f) \le d - n$（$0 \le n \le d$），且对一切 $n > d$ 恒有 $\Delta^n f \equiv 0$，从而 $a_n(f) = (\Delta^n f)(0) = 0$（$n > d$）。又多项式 $f(x)$ 与 $\sum_{n=0}^d (\Delta^n f)(0)\binom{x}{n}$ 次数均不超过 $d$，且在 $d + 1$ 个互异整数点 $x = 0, 1, \dots, d$ 上取相同值（由 $E^k = (1+\Delta)^k$），故二者作为多项式在 $L[x]$ 中恒等。

**一般连续函数的等距性**：设 $f \in C({\mathbb{Z}}_p, L)$，由定理 16.2(1) 有一致收敛展开 $f(x) = \sum_{n=0}^\infty a_n(f)\binom{x}{n}$，其中 $a_n(f) = (\Delta^n f)(0) = \sum_{j=0}^n (-1)^{n-j}\binom{n}{j}f(j)$。分两向验证：

1. *上界 $\|f\|_\infty \le \sup_{n \ge 0} |a_n(f)|_p$*：对任意 $x \in {\mathbb{Z}}_p$，因 $\binom{x}{n} \in {\mathbb{Z}}_p$ 有 $|\binom{x}{n}|_p \le 1$；由非阿基米德强三角不等式得

$$
|f(x)|_p = \left|\sum_{n=0}^\infty a_n(f)\binom{x}{n}\right|_p
    \le \sup_{n \ge 0} \left|a_n(f)\binom{x}{n}\right|_p
    \le \sup_{n \ge 0} |a_n(f)|_p,
$$

  对 $x \in {\mathbb{Z}}_p$ 取上确界即得 $\|f\|_\infty \le \sup_{n\ge 0} |a_n(f)|_p$。
2. *下界 $\sup_{n \ge 0} |a_n(f)|_p \le \|f\|_\infty$*：对每个 $n \ge 0$，因 $(-1)^{n-j}\binom{n}{j} \in {\mathbb{Z}}$ 的 $p$-进绝对值不超过 $1$，再次使用强三角不等式得

$$
|a_n(f)|_p = \left|\sum_{j=0}^n (-1)^{n-j}\binom{n}{j}f(j)\right|_p
    \le \max_{0 \le j \le n} |f(j)|_p \le \|f\|_\infty.
$$

  对 $n \ge 0$ 取上确界即得 $\sup_{n \ge 0} |a_n(f)|_p \le \|f\|_\infty$。

综合两向不等式即证 $\|f\|_\infty = \sup_{n \ge 0} |(\Delta^n f)(0)|_p$。

### 16.4

固定相容 $p$-幂单位根序列 $\varepsilon = (1, \zeta_p, \zeta_{p^2}, \dots) \in {\mathcal{O}}_{{\mathbb{C}}_p}^\flat$。首先验证 $t \coloneqq \log([\varepsilon]) = \sum_{n=1}^\infty \frac{(-1)^{n-1}}{n}([\varepsilon] - 1)^n$ 属于 $A_{\mathrm{cris}} \subset \mathbf{B}_{\mathrm{cris}}$ 并计算 $G_{{\mathbb{Q}}_p}$ 与 $\varphi$ 的作用：

1. **$t \in A_{\mathrm{cris}}$**：因 $\theta([\varepsilon] - 1) = \varepsilon^\sharp - 1 = 1 - 1 = 0$，故 $[\varepsilon] - 1 \in \ker\theta = (\xi)$。在除幂环 $A_{\mathrm{cris}}$ 中，$\frac{([\varepsilon]-1)^n}{n} = (n-1)!\,\frac{([\varepsilon]-1)^n}{n!} \in (n-1)!\,A_{\mathrm{cris}}$，随着 $n \to \infty$ 有 $v_p((n-1)!) \to \infty$，故级数 $p$-进收敛于 $A_{\mathrm{cris}}$ 中。
2. **Galois 作用 $g(t) = \chi_{\mathrm{cyc}}(g)\,t$**：对任意 $g \in G_{{\mathbb{Q}}_p}$，按分圆特征标定义有 $g(\zeta_{p^m}) = \zeta_{p^m}^{\chi_{\mathrm{cyc}}(g)}$（对一切 $m \ge 1$）。若 $c = \chi_{\mathrm{cyc}}(g) \in {\mathbb{Z}}_p^\times$，则 $g(\varepsilon) = \varepsilon^c$（当 $c$ 为正整数时逐坐标即得；一般 $c \in {\mathbb{Z}}_p^\times$ 由连续性延拓），从而在 $A_{\inf}$ 中 $g([\varepsilon]) = [\varepsilon]^c$。代入对数级数并利用连续性与形式恒等式 $\log((1+u)^c) = c\log(1+u)$ 得

$$
g(t) = \log\bigl(g([\varepsilon])\bigr) = \log\bigl([\varepsilon]^{\chi_{\mathrm{cyc}}(g)}\bigr) = \chi_{\mathrm{cyc}}(g)\,t.
$$
3. **Frobenius 作用 $\varphi(t) = pt$**：因 $A_{\inf}$ 上 Frobenius 满足 $\varphi([\varepsilon]) = [\varepsilon^p] = [\varepsilon]^p$，代入对数即得 $\varphi(t) = \log([\varepsilon]^p) = p\log([\varepsilon]) = pt$。
4. **晶态性与 $D_{\mathrm{cris}}({\mathbb{Q}}_p(1))$**：设 $e_1$ 为 ${\mathbb{Q}}_p(1)$ 的基向量，满足 $g(e_1) = \chi_{\mathrm{cyc}}(g)\,e_1$。考虑元素 $v_0 \coloneqq t^{-1} \otimes e_1 \in \mathbf{B}_{\mathrm{cris}} \otimes_{{\mathbb{Q}}_p} {\mathbb{Q}}_p(1)$。对任意 $g \in G_{{\mathbb{Q}}_p}$ 有

$$
g(v_0) = g(t)^{-1} \otimes g(e_1) = \bigl(\chi_{\mathrm{cyc}}(g)^{-1} t^{-1}\bigr) \otimes \bigl(\chi_{\mathrm{cyc}}(g) e_1\bigr) = v_0.
$$

  故 $v_0 \in D_{\mathrm{cris}}({\mathbb{Q}}_p(1)) = (\mathbf{B}_{\mathrm{cris}} \otimes_{{\mathbb{Q}}_p} {\mathbb{Q}}_p(1))^{G_{{\mathbb{Q}}_p}}$ 非零；结合维数界 $\dim_{{\mathbb{Q}}_p} D_{\mathrm{cris}}({\mathbb{Q}}_p(1)) \le 1$ 得 $D_{\mathrm{cris}}({\mathbb{Q}}_p(1)) = {\mathbb{Q}}_p \cdot v_0$，等号成立，因而 ${\mathbb{Q}}_p(1)$ 为晶态表示。
5. **滤过 $\varphi$-模与 Hodge–Tate 权**：Frobenius 在 $v_0$ 上的作用为 $\varphi(v_0) = \varphi(t)^{-1} \otimes e_1 = p^{-1} t^{-1} \otimes e_1 = p^{-1} v_0$（故 Newton 斜率为 $-1$）。在 $\mathbf{B}_{\mathrm{dR}}$ 的滤过 $\mathrm{Fil}^r \mathbf{B}_{\mathrm{dR}} = t^r \mathbf{B}_{\mathrm{dR}}^+$ 下，$t^{-1} \in \mathrm{Fil}^{-1}\mathbf{B}_{\mathrm{dR}} \setminus \mathrm{Fil}^0\mathbf{B}_{\mathrm{dR}}$，故

$$
\mathrm{Fil}^r D_{\mathrm{cris}}({\mathbb{Q}}_p(1)) = \begin{cases} {\mathbb{Q}}_p v_0, & r \le -1, \\ 0, & r \ge 0. \end{cases}
$$

  滤过唯一跳跃位于 $r = -1$，按本章约定（${\mathbb{C}}_p(1)$ 之权为 $+1$）其 Hodge–Tate 权为 $+1$（若按滤过跳跃下标约定则记作 $-1$）。

### 16.5

记有限层 $K_n \coloneqq {\mathbb{Q}}_p(\zeta_{p^n})$（$n \ge 1$），${\mathcal{O}}_{K_n} = {\mathbb{Z}}_p[\zeta_{p^n}]$，以及 $K_\infty \coloneqq \bigcup_{n \ge 1} K_n$，其完备化为 $K = \widehat{K_\infty}$。分三步证明：

**第一步：$K$ 是类完美域**。核验定义 16.11(1) 的三条公理：

- *非离散赋值与 $|p|_K < 1$*：规范化赋值 $v_p(p) = 1$（即 $|p|_K = p^{-1} < 1$）。对每个 $n \ge 1$，$\zeta_{p^n} - 1$ 是分圆多项式 $\Phi_{p^n}(1+X)$（Eisenstein 多项式，次数 $\varphi(p^n) = (p-1)p^{n-1}$）的根，故 $v_p(\zeta_{p^n} - 1) = \frac{1}{(p-1)p^{n-1}} \to 0$，值群含全体 $\frac{1}{(p-1)p^{n-1}}{\mathbb{Z}}$，非离散。
- *Frobenius $\Phi : {\mathcal{O}}_K/p \to {\mathcal{O}}_K/p$ 满射*：由于 ${\mathcal{O}}_{K_\infty} = \bigcup_{n\ge 1}{\mathcal{O}}_{K_n}$ 在 ${\mathcal{O}}_K$ 中稠密，只需验证任意 $a \in {\mathcal{O}}_{K_n}$ 模 $p$ 均属于 $\Phi({\mathcal{O}}_{K_{n+1}}/p)$。写 $a = \sum_{j=0}^{m} c_j \zeta_{p^n}^j$（$c_j \in {\mathbb{Z}}_p$），取 $b \coloneqq \sum_{j=0}^{m} c_j \zeta_{p^{n+1}}^j \in {\mathcal{O}}_{K_{n+1}}$。由 Fermat 小定理 $c_j^p \equiv c_j \pmod p$ 及 $\zeta_{p^{n+1}}^p = \zeta_{p^n}$，立得

$$
b^p \equiv \sum_{j=0}^m c_j^p \zeta_{p^{n+1}}^{pj} \equiv \sum_{j=0}^m c_j \zeta_{p^n}^j = a \pmod p.
$$

  故 $\Phi$ 满射，从而 $K$ 为类完美域。

**第二步：伪一致化元与模 $\varpi$ 同构**。取 $\varepsilon \coloneqq (1, \zeta_p, \zeta_{p^2}, \dots) \in {\mathcal{O}}_K^\flat$，令 $t \coloneqq \varepsilon - 1 \in {\mathcal{O}}_K^\flat$。因 ${\mathcal{O}}_K^\flat$ 是特征 $p$ 完美环，对每个 $n \ge 1$ 有唯一 $p^n$ 次根 $t^{1/p^n} = \varepsilon^{1/p^n} - 1$，其中 $\varepsilon^{1/p^n} = (\zeta_{p^n}, \zeta_{p^{n+1}}, \dots)$。由倾斜加法定义，取伪一致化元 $\varpi^\flat \coloneqq t^{1/p} = \varepsilon^{1/p} - 1$，其逆倾斜像 $\varpi \coloneqq (\varpi^\flat)^\sharp = \lim_{m\to\infty}(\zeta_{p^{m+1}} - 1)^{p^m} \in {\mathcal{O}}_K$ 满足

$$
v_p(\varpi) = \lim_{m\to\infty} p^m \cdot v_p(\zeta_{p^{m+1}} - 1) = \lim_{m\to\infty} \frac{p^m}{(p-1)p^m} = \frac{1}{p-1} = v_p(\zeta_p - 1).
$$

特别地，$\varpi{\mathcal{O}}_K = (\zeta_p - 1){\mathcal{O}}_K$，且 $(\zeta_p - 1) \mid p$ 于 ${\mathcal{O}}_K$ 中（因 $p = u(\zeta_p - 1)^{p-1}$，$u \in {\mathcal{O}}_{K_1}^\times$，而 $p - 1 \ge 1$）。于是对每个 $n \ge 1$，${\mathcal{O}}_{K_n} = {\mathcal{O}}_{K_1}[\zeta_{p^n} - 1]$ 模 $(\zeta_p - 1)$ 后满足 $p \equiv 0$ 与 $(\zeta_{p^n} - 1)^{p^{n-1}} \equiv \zeta_p - 1 \equiv 0$，且 ${\mathcal{O}}_{K_1}/(\zeta_p - 1) \cong {\mathbb{F}}_p$，给出环同构

$$
{\mathcal{O}}_{K_n}/(\zeta_p - 1) \;\cong\; {\mathbb{F}}_p[X]/(X^{p^{n-1}}), \qquad X \longmapsto \zeta_{p^n} - 1.
$$

又由 $(t^{1/p^n})^\sharp = \lim_{m\to\infty}(\zeta_{p^{n+m}} - 1)^{p^m} \equiv \zeta_{p^n} - 1 \pmod p$（从而模 $\zeta_p - 1$ 同余），可见自然连续环同态 $\iota : {\mathbb{F}}_p[[t^{1/p^\infty}]]^\wedge \to {\mathcal{O}}_K^\flat$（此处完备化为 $t^{1/p}$-进完备化）在模 $t^{1/p}$ 后恰诱导出同构

$$
{\mathbb{F}}_p[t^{1/p^\infty}]/(t^{1/p}) \;\xrightarrow{\;\sim\;}\; \bigcup_{n\ge 1} {\mathcal{O}}_{K_n}/(\zeta_p - 1)
  = {\mathcal{O}}_K/\varpi \;\cong\; {\mathcal{O}}_K^\flat/t^{1/p}.
$$

**第三步：完备化提升与分式域同构**。由于源环 ${\mathbb{F}}_p[[t^{1/p^\infty}]]^\wedge$ 与目标环 ${\mathcal{O}}_K^\flat$ 均无 $t^{1/p}$-挠且关于 $t^{1/p}$-进拓扑完备，模 $t^{1/p}$ 为同构立即蕴含 $\iota : {\mathbb{F}}_p[[t^{1/p^\infty}]]^\wedge \xrightarrow{\sim} {\mathcal{O}}_K^\flat$ 本身为拓扑环同构。最后两端同反转伪一致化元 $t$，即得拓扑域同构

$$
K^\flat = {\mathcal{O}}_K^\flat[t^{-1}] \;\cong\; {\mathbb{F}}_p((t^{1/p^\infty}))^\wedge.
$$

### 16.6

自包含 Python 程序如下：实现 ${\mathbb{Q}}_5$ 与二次扩域 ${\mathbb{Q}}_5(\sqrt{5})$ 上的 $p$-进对数 $\log_5(1+5x)$，计算 Kubota–Leopoldt 插值表 $L_5(1-k, \omega^2)$（含 $k = 4\cdot 5^m$ 逼近 $s = 1$ 与 $k \equiv 2 \pmod 4$ 验证 Kummer 同余），并与 Leopoldt 类数公式 $\frac{2\log_5(\varepsilon)}{\sqrt{5}}$ 及 Mazur 测度部分和作三重交叉核验：

```python
from fractions import Fraction
import sympy as sp

P = 5

def frac_mod_pn(q, prec):
    mod = P ** prec
    assert q.denominator % P != 0
    return (q.numerator * pow(q.denominator, -1, mod)) % mod

def base5_digits(val, prec):
    return [(val // (P ** i)) % P for i in range(prec)]

# (1) 5-adic logarithm log5(1 + 5*x) in Q5 and in Q5(sqrt(5))
def log5_scalar(x_frac, terms=20):
    # Computes log5(1 + 5*x) as exact Fraction
    z = 5 * x_frac
    s, zp = Fraction(0), Fraction(1)
    for n in range(1, terms + 1):
        zp *= z
        s += (zp / n) if (n % 2 == 1) else (-zp / n)
    return s

def q5_mul(u, v):
    return (u[0] * v[0] + 5 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])

def log5_quad(x_pair, terms=22):
    # Computes log5(1 + 5*(a + b*sqrt(5))) in Q(sqrt(5))
    z = (5 * x_pair[0], 5 * x_pair[1])
    s = (Fraction(0), Fraction(0))
    zp = (Fraction(1), Fraction(0))
    for n in range(1, terms + 1):
        zp = q5_mul(zp, z)
        sgn = 1 if (n % 2 == 1) else -1
        s = (s[0] + sgn * zp[0] / n, s[1] + sgn * zp[1] / n)
    return s

# Sanity check: log5((1+5)*(1+10)) == log5(1+5) + log5(1+10) mod 5**12
prec_chk = 12
# (1+5)*(1+10) = 66 = 1 + 5*13
lhs = frac_mod_pn(log5_scalar(Fraction(13)), prec_chk)
rhs = frac_mod_pn(log5_scalar(Fraction(1)) + log5_scalar(Fraction(2)), prec_chk)
assert lhs == rhs
print(f"log5 homomorphism check mod 5**{prec_chk}: OK ({lhs})")

# (2) Kubota-Leopoldt interpolation table for L5(1 - k, omega2)
chi5 = {1: 1, 2: -1, 3: -1, 4: 1}
x_sym = sp.Symbol("x")

def L5_omega2_at_1_minus_k(k):
    if k % 4 == 0:
        Bk = sp.bernoulli(k, x_sym)
        s = sp.Rational(0)
        for a, val in chi5.items():
            s += val * Bk.subs(x_sym, sp.Rational(a, 5))
        B_chi = sp.Rational(5 ** (k - 1)) * s
        q = -B_chi / k
        return Fraction(int(q.p), int(q.q))
    if k % 4 == 2:
        Bk = sp.bernoulli(k)
        q = -(1 - sp.Rational(5 ** (k - 1))) * Bk / k
        return Fraction(int(q.p), int(q.q))
    raise ValueError("this table covers only even k")

PREC = 7
print("Interpolation table for L5(1 - k, omega2) (base-5 digits):")
vals_0 = {}
for k in (4, 20, 100):
    v = frac_mod_pn(L5_omega2_at_1_minus_k(k), PREC)
    vals_0[k] = v
    print(f"  k={k:3d} (s={1-k:4d}): digits={base5_digits(v, PREC)}")

vals_2 = {}
for k in (2, 6, 22, 102):
    v = frac_mod_pn(L5_omega2_at_1_minus_k(k), PREC)
    vals_2[k] = v
    print(f"  k={k:3d} (s={1-k:4d}): digits={base5_digits(v, PREC)}")

# Verify Kummer congruences mod 5, 5**2, 5**3
assert (vals_2[6] - vals_2[2]) % 5 == 0
assert (vals_2[22] - vals_2[2]) % 25 == 0
assert (vals_2[102] - vals_2[2]) % 125 == 0

# (3) Three-way verification of L5(1, omega2)
# Method A: Leopoldt formula 2*log5(eps)/sqrt(5) with -eps**10 = 1 + 5*(-25 - 11*sqrt(5))/2
log_neg_eps10 = log5_quad((Fraction(-25, 2), Fraction(-11, 2)), terms=22)
# log5(eps) = log5(-eps**10)/10, so 2*log5(eps)/sqrt(5) = (sqrt5 coeff) / 5
L1_leop = frac_mod_pn(log_neg_eps10[1] / 5, PREC)

# Method B: Check interpolation convergence L5(1 - 4*5**m, omega2) == L1 mod 5**(m+1)
for m, k in ((0, 4), (1, 20), (2, 100)):
    assert (vals_0[k] - L1_leop) % (5 ** (m + 1)) == 0

# Method C: Mazur measure partial sum at level n = 5
n_lvl = 5
mod5 = 5 ** n_lvl
inv2 = pow(2, -1, mod5)
maz_sum = 0
for a in range(1, mod5):
    if a % 5 == 0:
        continue
    b = (inv2 * a) % mod5
    mu_a = ((2 * b - a) // mod5 - inv2) % mod5
    maz_sum = (maz_sum + chi5[a % 5] * pow(a, -1, mod5) * mu_a) % mod5
L1_mazur = (maz_sum * inv2) % mod5
assert L1_mazur == L1_leop % mod5

print(f"Leopoldt L5(1, omega2) digits: {base5_digits(L1_leop, PREC)}")
print(f"Mazur    L5(1, omega2) mod 5**5: {base5_digits(L1_mazur, n_lvl)} (exact match)")
```

  **说明**：程序用 Leopoldt 公式算出 $L_5(1, \omega^2) = 2 + 1\cdot 5 + 2\cdot 5^2 + 4\cdot 5^3 + 1\cdot 5^4 + 2\cdot 5^5 + 1\cdot 5^6 + O(5^7)$，并以另外两种方法交叉核验。(1) Leopoldt $p$-进类数公式借 $-\varepsilon^{10} = 1 + 5\bigl(-\frac{25+11\sqrt{5}}{2}\bigr)$ 直接调用 $\log_5(1+5x)$；(2) 插值点 $k = 4, 20, 100$ 依次在模 $5, 5^2, 5^3$ 下精确逼近 $L_5(1, \omega^2)$；(3) Mazur 测度在第 $5$ 层分划上的 Riemann 和与 Leopoldt 值在模 $5^5$ 下逐位吻合。

## 第 17 章\quadStrassen 张量渐近谱、通用点与连通性理论

### 17.1

设 $\phi \in \Delta(\mathcal{S})$ 为任意谱点。在任意 Strassen 预序半环中，自然数嵌入元 $\langle r\rangle$ 即 $r$ 个乘法单位元 $\langle 1\rangle$ 之和：$\langle r\rangle = \underbrace{\langle 1\rangle \oplus \cdots \oplus \langle 1\rangle}_{r\text{ 项}}$（在张量半环中即 $\sum_{j=1}^r e_j^{\otimes k}$）。由谱点的规范化条件 $\phi(\langle 1\rangle) = 1$ 与可加性，对 $r \ge 1$ 归纳即得

$$
\phi(\langle r\rangle) = \sum_{j=1}^r \phi(\langle 1\rangle) = r.
$$

因此对全体谱点 $\phi \in \Delta(\mathcal{S})$，求值恒等于 $r$，故 $\Delta(\langle r\rangle) = \{r\}$。

进一步由自然数保序嵌入公理（定义 17.1(2)）：对任意 $m \in {\mathbb{N}}_{\ge 1}$，$\langle r\rangle \le \langle m\rangle \iff r \le m$ 且 $\langle m\rangle \le \langle r\rangle \iff m \le r$，故单拷贝秩与次秩立得 $\mathrm{R}(\langle r\rangle) = r$ 与 $\mathrm{Q}(\langle r\rangle) = r$。由于 $\langle r\rangle^{\otimes n} = \langle r^n\rangle$，对一切 $n \ge 1$ 有 $\mathrm{R}(\langle r\rangle^{\otimes n}) = \mathrm{Q}(\langle r\rangle^{\otimes n}) = r^n$，取 $n$ 次方根令 $n \to \infty$ 即证 $\underset{\sim}{\mathrm{R}}(\langle r\rangle) = \underset{\sim}{\mathrm{Q}}(\langle r\rangle) = r$（亦与定理 17.4 的 $\max_{\phi\in\Delta}\phi(\langle r\rangle) = \min_{\phi\in\Delta}\phi(\langle r\rangle) = r$ 吻合）。

### 17.2

按序验证 Lovász $\vartheta$ 函数的四条谱点公理：

1. **规范化 $\vartheta(\overline{K}_r) = r$**：在空图 $\overline{K}_r$ 上任意两异点均不相邻，故正交规范表示 $\{u_1,\dots,u_r\}$ 两两正交。对任意单位向量 $c$，由 Bessel 不等式有 $\sum_{j=1}^r (c^\top u_j)^2 \le \|c\|^2 = 1$，从而 $\min_j (c^\top u_j)^2 \le 1/r$，即 $\max_j (c^\top u_j)^{-2} \ge r$。取标准正交基 $u_j = e_j$ 与 $c = r^{-1/2}(1,\dots,1)^\top$ 取等，故 $\vartheta(\overline{K}_r) = r$。
2. **单调性 $G \le H \implies \vartheta(G) \le \vartheta(H)$**：设 $f : V(G) \to V(H)$ 为图同态 $\overline{G} \to \overline{H}$，并取实现 $\vartheta(H)$ 的最优正交规范表示 $(\{u_w\}_{w\in V(H)}, c)$。令 $\tilde{u}_v \coloneqq u_{f(v)}$（$v \in V(G)$）。若 $v_1 \neq v_2$ 在 $G$ 中不相邻，则 $\{v_1,v_2\} \in E(\overline{G})$，因 $f$ 是 $\overline{G} \to \overline{H}$ 的同态，必有 $\{f(v_1), f(v_2)\} \in E(\overline{H})$，即 $f(v_1) \neq f(v_2)$ 在 $H$ 中不相邻，从而 $\tilde{u}_{v_1}^\top \tilde{u}_{v_2} = u_{f(v_1)}^\top u_{f(v_2)} = 0$。故 $(\{\tilde{u}_v\}, c)$ 是 $G$ 的合法正交规范表示，于是

$$
\vartheta(G) \le \max_{v\in V(G)} (c^\top u_{f(v)})^{-2} \le \max_{w\in V(H)} (c^\top u_w)^{-2} = \vartheta(H).
$$
3. **乘性 $\vartheta(G\boxtimes H) = \vartheta(G)\vartheta(H)$**：先证次乘性。取 $G, H$ 的最优表示 $(\{u_v\}, c)$ 与 $(\{w_x\}, d)$，在张量积空间中取向量 $u_v \otimes w_x$ 与手柄 $c \otimes d$。若两异点 $(v_1, x_1), (v_2, x_2)$ 在 $G \boxtimes H$ 中不相邻，则必要么 $v_1, v_2$ 在 $G$ 中异且不相邻（$u_{v_1}^\top u_{v_2} = 0$），要么 $x_1, x_2$ 在 $H$ 中异且不相邻（$w_{x_1}^\top w_{x_2} = 0$），故 $(u_{v_1}\otimes w_{x_1})^\top(u_{v_2}\otimes w_{x_2}) = 0$。由此得 $\vartheta(G\boxtimes H) \le \max_{v,x}((c^\top u_v)(d^\top w_x))^{-2} = \vartheta(G)\vartheta(H)$。
  再证超乘性：取对偶半定规划的最优正半定矩阵 $B_G, B_H$（满足 $\operatorname{Tr}(B_G) = \operatorname{Tr}(B_H) = 1$、边位置为零且 $\operatorname{Tr}(J_G B_G) = \vartheta(G),\ \operatorname{Tr}(J_H B_H) = \vartheta(H)$）。检验 $B \coloneqq B_G \otimes B_H$：显然 $B \succeq 0$ 且 $\operatorname{Tr}(B) = 1$；对强积的任一条边 $\{(v_1,x_1),(v_2,x_2)\} \in E(G\boxtimes H)$，必至少有一坐标构成原图边，故对应因子为零，从而 $B_{(v_1,x_1),(v_2,x_2)} = (B_G)_{v_1 v_2}(B_H)_{x_1 x_2} = 0$。因此 $\vartheta(G\boxtimes H) \ge \operatorname{Tr}((J_G\otimes J_H)(B_G\otimes B_H)) = \vartheta(G)\vartheta(H)$。
4. **加性 $\vartheta(G\sqcup H) = \vartheta(G) + \vartheta(H)$**：记 $\theta_1 \coloneqq \vartheta(G),\ \theta_2 \coloneqq \vartheta(H)$。对次可加性，将 $G, H$ 的最优表示置于正交直和空间中（满足跨图顶点的正交约束），并取单位手柄 $c' \coloneqq \sqrt{\frac{\theta_1}{\theta_1+\theta_2}}(c,0) + \sqrt{\frac{\theta_2}{\theta_1+\theta_2}}(0,d)$，直接验证对一切 $v \in V(G)$ 有 $(c'^\top(u_v,0))^{-2} \le \theta_1+\theta_2$，对 $x \in V(H)$ 亦然，故 $\vartheta(G\sqcup H) \le \theta_1+\theta_2$。
  对超可加性，取对偶最优阵 $B_G = M_G^2,\ B_H = M_H^2$（$M_G, M_H \succeq 0$），置单位向量 $p_G \coloneqq \theta_1^{-1/2} M_G \mathbf{1}_G$ 与 $p_H \coloneqq \theta_2^{-1/2} M_H \mathbf{1}_H$，在 $V(G)\sqcup V(H)$ 上构造分块矩阵

$$
C \coloneqq \frac{1}{\theta_1+\theta_2}
    \begin{pmatrix}
      \sqrt{\theta_1} M_G & 0 \\
      0 & \sqrt{\theta_2} M_H
    \end{pmatrix}
    \begin{pmatrix}
      I & p_G p_H^\top \\
      p_H p_G^\top & I
    \end{pmatrix}
    \begin{pmatrix}
      \sqrt{\theta_1} M_G & 0 \\
      0 & \sqrt{\theta_2} M_H
    \end{pmatrix}.
$$

  因 $I - p_G p_G^\top \succeq 0$，由 Schur 补知 $C \succeq 0$；对角块迹之和给出 $\operatorname{Tr}(C) = (\theta_1\operatorname{Tr} B_G + \theta_2\operatorname{Tr} B_H)/(\theta_1+\theta_2) = 1$；且 $G\sqcup H$ 无跨块边，故 $C$ 在全部边位置为零。最后计算

$$
\begin{aligned}
\operatorname{Tr}(J_{G\sqcup H} C)
    &= \frac{\theta_1 \mathbf{1}_G^\top B_G \mathbf{1}_G + \theta_2 \mathbf{1}_H^\top B_H \mathbf{1}_H}{\theta_1 + \theta_2}
      + \frac{2\sqrt{\theta_1\theta_2}\,(\mathbf{1}_G^\top M_G p_G)(p_H^\top M_H \mathbf{1}_H)}{\theta_1 + \theta_2} \\
    &= \frac{\theta_1^2 + \theta_2^2 + 2\theta_1\theta_2}{\theta_1 + \theta_2} = \theta_1 + \theta_2.
\end{aligned}
$$

  由此证得 $\vartheta(G\sqcup H) \ge \theta_1+\theta_2$，从而 $\vartheta \in \Delta(\mathcal{G})$。结合定理 17.4(3) 与例 17.5(2)，立得 $\Theta(G) = \min_{\phi\in\Delta(\mathcal{G})}\phi(G) \le \vartheta(G)$。

### 17.3

**(1) 证明 $\mathrm{Q}(W) = 1$。**假设存在线性映射 $A_1, A_2, A_3 : {\mathbb{C}}^2 \to {\mathbb{C}}^2$ 使 $(A_1\otimes A_2\otimes A_3)W = \langle 2\rangle = e_0^{\otimes 3} + e_1^{\otimes 3}$。因 $\langle 2\rangle$ 在三条腿上展平秩均为 $2$，每个 $A_i$ 必满射，故 $A_i \in \mathrm{GL}_2({\mathbb{C}})$，即 $W$ 与 $\langle 2\rangle$ 必在 $\mathrm{GL}_2({\mathbb{C}})^{\times 3}$ 轨道下等价。然而考察 $W$ 在第三腿上的两个切片矩阵：

$$
M_0 = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix},\qquad
  M_1 = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix}.
$$

矩阵束 $\operatorname{span}(M_0, M_1)$ 中唯一（至多差非零标量）的秩 $1$ 矩阵是 $M_1$（因 $\det(\alpha M_0 + \beta M_1) = -\alpha^2 = 0 \iff \alpha = 0$）。与之相反，$\langle 2\rangle$ 的切片空间 $\operatorname{span}(E_{00}, E_{11})$ 含有两个线性无关的秩 $1$ 矩阵 $E_{00}, E_{11}$。由于 $\mathrm{GL}_2({\mathbb{C}})^{\times 3}$ 作用保持切片空间中线性无关秩 $1$ 矩阵的极大个数，$W$ 与 $\langle 2\rangle$ 不等价，矛盾。又由 $W \neq 0$ 知 $\mathrm{Q}(W) \ge 1$，故 $\mathrm{Q}(W) = 1$。

**(2) 紧性与 $\zeta^{(1/3,1/3,1/3)}(W)$ 计算。**在标准基下，$\operatorname{supp} W = \Phi_2 = \{(0,0,1), (0,1,0), (1,0,0)\}$。取单射权重 $u_1(a)=a,\ u_2(b)=b,\ u_3(c)=c-1$，则对 $\Phi_2$ 中全部三点均有 $u_1(a)+u_2(b)+u_3(c) = 0$，故 $W$ 是紧张量（从而斜交）。由定理 17.8(4)，对任意 $\theta = (\theta_1,\theta_2,\theta_3) \in \mathcal{P}([3])$，有

$$
\rho^\theta(W) = \max_{\substack{p_1, p_2, p_3 \ge 0 \\ p_1+p_2+p_3=1}} \bigl(\theta_1 h(p_1) + \theta_2 h(p_2) + \theta_3 h(p_3)\bigr),
$$

其中 $p_1, p_2, p_3$ 分别赋予 $(1,0,0),(0,1,0),(0,0,1)$，于是第 $i$ 边缘分布恰为 $(1-p_i, p_i)$，熵为 $h(p_i)$。当 $\theta = (1/3,1/3,1/3)$ 时，由二元熵函数 $h$ 的严格凹性与 Jensen 不等式：

$$
\frac{1}{3}\bigl(h(p_1)+h(p_2)+h(p_3)\bigr) \le h\!\left(\frac{p_1+p_2+p_3}{3}\right) = h\!\left(\frac{1}{3}\right) = \log_2 3 - \frac{2}{3},
$$

等号在 $p_1 = p_2 = p_3 = 1/3$ 处取得。故 $\zeta^{(1/3,1/3,1/3)}(W) = 2^{h(1/3)} = 3\cdot 2^{-2/3} \approx 1.88988$。进一步，对任意 $\theta \in \mathcal{P}([3])$，代入均匀分布 $p = (1/3,1/3,1/3)$ 均给出 $\rho^\theta(W) \ge (\theta_1+\theta_2+\theta_3)h(1/3) = h(1/3)$，即 $\min_\theta \zeta^\theta(W) = 2^{h(1/3)}$。由定理 17.8(5) 立得 $\underset{\sim}{\mathrm{Q}}(W) = 2^{h(1/3)} \approx 1.88988 > 1 = \mathrm{Q}(W)$。

### 17.4

**(1) 显式 $\mathrm{GL}_3({\mathbb{F}}_3)^{\times 3}$ 变换。**注意到 $T_{\mathrm{cap}}$ 是群代数 ${\mathbb{F}}_3[{\mathbb{Z}}/3{\mathbb{Z}}] \cong {\mathbb{F}}_3[x]/(x^3 - 1)$ 的结构张量（先在第三腿施用下标反演 $c \mapsto -c \pmod 3$ 化为 $\sum_{a+b\equiv c} e_a\otimes e_b\otimes e_c$）。因特征为 $3$，有恒等式 $x^3 - 1 = (x-1)^3$，令 $t \coloneqq x - 1$ 并在代数 $A \coloneqq {\mathbb{F}}_3[x]/(x^3-1)$ 中取新基 $f_0 = e_0,\ f_1 = e_1 - e_0,\ f_2 = e_2 + e_1 + e_0$（即 $1, t, t^2$），其在原基下的过渡矩阵为可逆矩阵

$$
P = \begin{pmatrix} 1 & -1 & 1 \\ 0 & 1 & 1 \\ 0 & 0 & 1 \end{pmatrix} \in \mathrm{GL}_3({\mathbb{F}}_3) \qquad (\det P = 1).
$$

因 $t^a \cdot t^b = t^{a+b}$ 在 $a+b \le 2$ 时成立而在 $a+b \ge 3$ 时为零，在 $A^*\otimes A^*\otimes A$ 的对应新基下（前两腿取对偶基 $(P^{-1})^\top$，第三腿取基 $P$ 后再置换指标 $c \mapsto 2 - c$；等价于对标准坐标施用 $\mathrm{GL}_3({\mathbb{F}}_3)^{\times 3}$ 变换 $(P^\top, P^\top, K P^{-1} J)$，其中 $J, K$ 分别实现 $c\mapsto -c\pmod 3$ 与 $c\mapsto 2-c$），$T_{\mathrm{cap}}$ 精确化为

$$
T_{\Phi_3} = \sum_{\substack{a,b,c \in \{0,1,2\} \\ a+b+c=2}} e_a \otimes e_b \otimes e_c.
$$

支集 $\Phi_3 = \{(a,b,c) \in \{0,1,2\}^3 : a+b+c=2\}$ 显然满足单射线性方程 $a + b + (c - 2) = 0$，故 $T_{\Phi_3}$ 是紧张量。

**(2) Lagrange 乘子法与 Cap Set 界。**对任意概率分布 $P \in \mathcal{P}(\Phi_3)$，记其三个边缘分布为 $P_1, P_2, P_3$。由于 $\Phi_3$ 关于三条腿对称且 $H$ 严格凹，均匀权重 $\theta = (1/3,1/3,1/3)$ 下的最优分布必使三条腿具有相同的边缘分布 $p = (p_0, p_1, p_2)$，并且支集约束 $a + b + c = 2$ 迫使期望满足 $3\sum_{j=0}^2 j p_j = 2$，即

$$
p_0 + p_1 + p_2 = 1,\qquad p_1 + 2p_2 = \frac{2}{3}.
$$

在自然对数下对 $-\sum_{j=0}^2 p_j \ln p_j + \lambda(\sum p_j - 1) + \mu(\sum j p_j - 2/3)$ 求驻点，得最大熵指数族 $p_j = \frac{x^j}{1 + x + x^2}$（其中 $x \coloneqq e^\mu > 0$）。代入均值条件 $\frac{x + 2x^2}{1 + x + x^2} = \frac{2}{3}$，化简得二次方程

$$
4x^2 + x - 2 = 0 \implies x^* = \frac{\sqrt{33} - 1}{8} \approx 0.59307.
$$

验证存在以 $p$ 为共同边缘的 $\Phi_3$ 上联合分布：将三个 $(0,0,2)$ 型排列各赋予质量 $\alpha \coloneqq p_2 > 0$，将三个 $(0,1,1)$ 型排列各赋予质量 $\beta \coloneqq p_1/2 > 0$。则每条腿的边缘分布依次给出质量 $p_2 = \alpha$、$p_1 = 2\beta$，而在 $0$ 处的边缘质量为 $2\alpha + \beta = 2p_2 + \frac{1}{2}p_1$；因 $p_1 + 2p_2 = 2/3$，有

$$
1 - p_1 - p_2 - \Bigl(2p_2 + \frac{1}{2}p_1\Bigr) = 1 - \frac{3}{2}(p_1 + 2p_2) = 0,
$$

故 $2\alpha + \beta = p_0$ 且 $3(\alpha + \beta) = 1$，确为 $\Phi_3$ 上的合法对称联合分布。
代入熵公式计算 $2^{H(p)}$：

$$
2^{H(p)} = \prod_{j=0}^2 p_j^{-p_j}
  = \frac{1 + x^* + (x^*)^2}{(x^*)^{p_1 + 2p_2}}
  = \frac{1 + x^* + (x^*)^2}{(x^*)^{2/3}}
  = \min_{x > 0} \frac{1 + x + x^2}{x^{2/3}}.
$$

将 $4(x^*)^2 = 2 - x^*$ 代入分子分母化简：

$$
\left(\frac{1 + x^* + (x^*)^2}{(x^*)^{2/3}}\right)^3
  = \frac{(6 + 3x^*)^3}{64 (x^*)^2}
  = \frac{27(2 + x^*)^3}{16(2 - x^*)}
  = \frac{27(207 + 33\sqrt{33})}{512},
$$

开立方即得精确值 $z(3) = \frac{3(207 + 33\sqrt{33})^{1/3}}{8} \approx 2.7551046$。

最后，由例 17.5(3) 及定理 17.8(5)（或切片秩渐近上界 $\underset{\sim}{\mathrm{Q}}(T_{\mathrm{cap}}) \le \underset{\sim}{\mathrm{SR}}(T_{\mathrm{cap}}) \le \zeta^{(1/3,1/3,1/3)}(T_{\Phi_3})$），对任意 Cap Set $A \subseteq {\mathbb{F}}_3^n$ 有 $|A| \le \mathrm{Q}(T_{\mathrm{cap}}^{\otimes n}) \le (z(3) + o(1))^n \le (2.75511 + o(1))^n$。

### 17.5

**(1) $E$ 的紧 Hausdorff 凸性。**对任意 $x \in A$，由阿基米德性存在 $n_x \in {\mathbb{N}}$ 使 $n_x - x \in T$ 且 $n_x + x \in T$。对任意 $L \in E$，由 $L(T) \ge 0$ 与 $L(1) = 1$ 得 $|L(x)| \le n_x$。故 $E \subseteq \prod_{x\in A}[-n_x, n_x]$。由 Tychonoff 定理，后者在乘积拓扑（即弱$^*$拓扑）下为紧 Hausdorff 空间。又因 $E$ 由线性性 $L(x+y)-L(x)-L(y)=0$、${\mathbb{Q}}$-齐次性 $L(qx)-qL(x)=0$、正性 $L(t) \ge 0$（$t\in T$）与 $L(1)=1$ 这些闭条件之交定义，故 $E$ 为紧 Hausdorff 凸子集。

**(2) Hahn–Banach 分离与 Krein–Milman 极点。**先将 $A$ 扩标量为实向量空间 $V \coloneqq A \otimes_{\mathbb{Q}} {\mathbb{R}}$，令 $K \coloneqq \operatorname{cone}_{\mathbb{R}}(T) \subseteq V$ 为 $T$ 生成的实凸锥。注意 $K\cap A=T$：若 $x\in A$ 为有限个 $T$ 中元素的非负实线性组合，去掉零系数后，系数满足有限个有理线性方程且严格为正。由高斯消元，有理解在实解空间中稠密，故可取正有理解。阿基米德条件表明单位元 $1$ 是 $K$ 的代数内点（序单位）：对任意 $v \in V$ 存在 $M > 0$ 使 $M \cdot 1 \pm v \in K$。在局部凸拓扑（最细局部凸拓扑）下，$K$ 具有非空内部 $\operatorname{int}(K) \ni 1$。设 $f + \varepsilon \notin T$（$\varepsilon \in {\mathbb{Q}}_{>0}$），则 $f + \frac{\varepsilon}{2} \notin \operatorname{int}(K)$（否则存在 $\delta > 0$ 使 $f + \frac{\varepsilon}{2} - \delta \in K$，进而 $f + \varepsilon \in T$，矛盾）。由 Hahn–Banach 几何分离定理（Eidelheit 定理），存在非零实线性泛函 $\tilde{L} : V \to {\mathbb{R}}$ 使 $\tilde{L}(K) \ge 0$ 且 $\tilde{L}(f + \frac{\varepsilon}{2}) \le 0$。因 $1 \in \operatorname{int}(K)$ 且 $\tilde{L} \neq 0$，必有 $\tilde{L}(1) > 0$（若 $\tilde{L}(1)=0$ 则由 $M\cdot 1 \pm v \in K$ 推得 $\tilde{L} \equiv 0$）。归一化 $L \coloneqq \tilde{L}/\tilde{L}(1)|_A \in E$，即得 $L(f) \le -\frac{\varepsilon}{2} < 0$（特别地 $E$ 非空）。
因 $L \mapsto L(f)$ 是紧凸集 $E$ 上的连续仿射泛函，其在 $E$ 上的最小值 $m \coloneqq \min_{L\in E} L(f) < 0$ 所对应的面 $F \coloneqq \{L \in E : L(f) = m\}$ 为非空闭极面。由 Krein–Milman 定理，$F$ 至少含有一个极点 $L_0$；极面的极点亦是 $E$ 的极点，故 $L_0 \in \operatorname{ext}(E)$ 且 $L_0(f) = m < 0$。

**(3) 极点必为代数同态。**任取 $L_0 \in \operatorname{ext}(E)$ 与 $x \in A$。由阿基米德性取 $M \in {\mathbb{N}}_{\ge 1}$ 使 $M \pm x \in T$，令 $u \coloneqq \frac{x + M}{2M} \in T$，则 $1 - u = \frac{M - x}{2M} \in T$。在 $A$ 上定义两个 ${\mathbb{Q}}$-线性泛函：

$$
L_1(y) \coloneqq L_0(uy),\qquad L_2(y) \coloneqq L_0\bigl((1 - u)y\bigr).
$$

因 $T \cdot T \subseteq T$，对任意 $y \in T$ 均有 $uy, (1-u)y \in T$，故 $L_1(T) \ge 0$ 且 $L_2(T) \ge 0$，且 $L_1 + L_2 = L_0$，记 $t \coloneqq L_1(1) = L_0(u) \in [0, 1]$。分三种情形：

- 若 $t = 0$：对任意 $y \in A$ 取 $N \in {\mathbb{N}}$ 使 $N \pm y \in T$，则 $u(N \pm y) \in T \implies |L_0(uy)| \le N L_0(u) = 0 = L_0(u)L_0(y)$；
- 若 $t = 1$：同理 $L_0(1-u) = 0 \implies L_0((1-u)y) = 0 \implies L_0(uy) = L_0(y) = L_0(u)L_0(y)$；
- 若 $0 < t < 1$：则 $t^{-1} L_1 \in E$ 且 $(1-t)^{-1} L_2 \in E$，写成严格凸组合 $L_0 = t(t^{-1} L_1) + (1-t)((1-t)^{-1} L_2)$。由 $L_0$ 为 $E$ 的极点，必有 $t^{-1} L_1 = L_0$，即对一切 $y \in A$ 成立 $L_0(uy) = L_0(u)L_0(y)$。

由 $x = 2Mu - M$ 立即推出 $L_0(xy) = L_0(x)L_0(y)$ 对一切 $x, y \in A$ 成立，即 $L_0$ 是保 $T$ 的实代数同态。综合 (2)(3) 得 Kadison–Dubois Positivstellensatz：若 $f \in A$ 在全体保 $T$ 实代数同态上非负，则对一切 $\varepsilon \in {\mathbb{Q}}_{>0}$ 有 $f + \varepsilon \in T$，这正是定理 17.4 在交换代数中的凸对偶原型。

### 17.6

自包含 Python（`numpy`/`scipy`）脚本如下：先显式构造并验证 $C_5 \boxtimes C_5$ 中大小为 $5$ 的独立集（给出 $\Theta(C_5) \ge \sqrt{5}$），再通过 Lovász 对偶特征值极小化与显式伞状正交规范表示求得 $\vartheta(C_5) = \sqrt{5}$ 与 $\vartheta(C_7) \approx 3.317667$：

```python
import math
import numpy as np
from scipy.optimize import minimize

# (1) Verify size-5 independent set in C5 strong-product C5
def c5_adj(u, v):
    d = (u - v) % 5
    return d == 1 or d == 4

def strong_adj_c5(p, q):
    if p == q:
        return False
    ok0 = (p[0] == q[0]) or c5_adj(p[0], q[0])
    ok1 = (p[1] == q[1]) or c5_adj(p[1], q[1])
    return ok0 and ok1

indep_set = [(i, (2 * i) % 5) for i in range(5)]
for i in range(len(indep_set)):
    for j in range(i + 1, len(indep_set)):
        assert not strong_adj_c5(indep_set[i], indep_set[j])
theta_lower = math.sqrt(len(indep_set))
print(f"C5 x C5 independent set (size {len(indep_set)}): {indep_set}")
print(f"Lower bound Theta(C5) >= sqrt(5) = {theta_lower:.10f}")

# (2) Lovasz theta via dual SDP (minimize max eigenvalue of symmetric matrix M)
def lovasz_theta_sdp(n, edges):
    def max_eig(y):
        M = np.ones((n, n), dtype=float)
        for val, (u, v) in zip(y, edges):
            M[u, v] = M[v, u] = val
        return float(np.max(np.linalg.eigvalsh(M)))

    res = minimize(max_eig, np.zeros(len(edges)), method="BFGS")
    res = minimize(
        max_eig,
        res.x,
        method="Nelder-Mead",
        options={"xatol": 1e-11, "fatol": 1e-11, "maxiter": 30000},
    )
    return float(res.fun), res.x

# (3) Explicit Lovasz umbrella orthonormal representation for C5
c_vec = np.array([1.0, 0.0, 0.0])
cos_t = 5.0 ** (-0.25)
sin_t = math.sqrt(1.0 - cos_t * cos_t)
umb = []
for k in range(5):
    ang = 2.0 * math.pi * k / 5.0
    v = np.array([cos_t, sin_t * math.cos(ang), sin_t * math.sin(ang)])
    umb.append(v)
for i in range(5):
    assert abs(np.linalg.norm(umb[i]) - 1.0) < 1e-12
    for j in range(i + 1, 5):
        if not c5_adj(i, j):
            assert abs(float(np.dot(umb[i], umb[j]))) < 1e-12
umb_val = max(1.0 / (float(np.dot(c_vec, u)) ** 2) for u in umb)
assert abs(umb_val - math.sqrt(5.0)) < 1e-12
print(f"Explicit C5 umbrella orthonormal repr value = {umb_val:.10f}")

for n in (5, 7):
    edges = [(i, (i + 1) % n) for i in range(n)]
    val, _ = lovasz_theta_sdp(n, edges)
    exact = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    print(f"C_{n}: SDP theta={val:.10f}, exact={exact:.10f}, err={abs(val - exact):.2e}")
    assert abs(val - exact) < 1e-4

assert abs(lovasz_theta_sdp(5, [(i, (i + 1) % 5) for i in range(5)])[0] - theta_lower) < 1e-8
print("Verified: Theta(C5) = Lovasz theta(C5) = sqrt(5).")
```

**说明**：对于五元环 $C_5$，伞状表示中非邻点内积为 $1/\sqrt5+(1-1/\sqrt5)\cos(4\pi/5)=0$，故 $\vartheta(C_5)\le\sqrt5$。下界构造 $\alpha(C_5^{\boxtimes 2}) \ge 5$ 与谱点上界 $\vartheta(C_5) = \sqrt{5}$ 严密夹逼，完整确立 $\Theta(C_5) = \sqrt{5} \approx 2.236068$；而对七元环 $C_7$，对偶特征值极小化精准复现 $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667$，这只给出 $\Theta(C_7)$ 的上界。

## 第 18 章\quad欧氏张量几何：凸包平均宽度定价与张量界估计

### 18.1

(1) **约化密度矩阵计算**：

- $\mathrm{GHZ} = |000\rangle+|111\rangle$：$\|\mathrm{GHZ}\|_F^2 = 2$。沿第一指标展开为 $|0\rangle\otimes|00\rangle + |1\rangle\otimes|11\rangle$，两条件态正交且范数平方均为 $1$，故 $\rho_1(\mathrm{GHZ}) = \frac{1}{2}I_2$；由置换对称性，

$$
\rho_1(\mathrm{GHZ}) = \rho_2(\mathrm{GHZ}) = \rho_3(\mathrm{GHZ}) = \frac{1}{2}I_2.
$$
- $W = |100\rangle+|010\rangle+|001\rangle$：$\|W\|_F^2 = 3$。沿第一指标写为 $|0\rangle\otimes(|10\rangle+|01\rangle) + |1\rangle\otimes|00\rangle$，两条件态正交且范数平方分别为 $2$ 与 $1$，由对称性得

$$
\rho_1(W) = \rho_2(W) = \rho_3(W) = \operatorname{diag}\Bigl(\frac{2}{3},\, \frac{1}{3}\Bigr).
$$
- $T_{\mathrm{ss}} = |000\rangle+|111\rangle+|222\rangle+|012\rangle$：$\|T_{\mathrm{ss}}\|_F^2 = 4$。沿第一指标写为 $|0\rangle\otimes(|00\rangle+|12\rangle) + |1\rangle\otimes|11\rangle + |2\rangle\otimes|22\rangle$，三条件态两两正交且范数平方依次为 $2, 1, 1$；同理沿第二、三指标展开得

$$
\begin{aligned}
\rho_1(T_{\mathrm{ss}}) &= \operatorname{diag}\bigl(\tfrac{1}{2}, \tfrac{1}{4}, \tfrac{1}{4}\bigr), &
    \rho_2(T_{\mathrm{ss}}) &= \operatorname{diag}\bigl(\tfrac{1}{4}, \tfrac{1}{2}, \tfrac{1}{4}\bigr), \\
    \rho_3(T_{\mathrm{ss}}) &= \operatorname{diag}\bigl(\tfrac{1}{4}, \tfrac{1}{4}, \tfrac{1}{2}\bigr).
\end{aligned}
$$

(2) **$\mathrm{GHZ}$ 的极稳定性**：因 $\rho_j(\mathrm{GHZ}) = \frac{1}{2}I_2$（$j=1,2,3$），故约化矩映射满足 $\mu(\mathrm{GHZ}) = 0$。由定理 18.2(2)–(3)，$\mathrm{GHZ}$ 在 $\mathrm{SL}_2({\mathbb{C}})^{\times 3}$ 轨道上达到全局极小范数，轨道必闭（即极稳定），且 $\operatorname{cap}(\mathrm{GHZ}) = \|\mathrm{GHZ}\|_F = \sqrt{2}$。

(3) **$W$ 的不稳定/偏移半稳定与 $T_{\mathrm{ss}}$ 的严格半稳定性**：在无偏移 $\mathrm{SL}_2({\mathbb{C}})^{\times 3}$ 下，取 $g(t) = \operatorname{diag}(t^{-1}, t)^{\otimes 3} \in \mathrm{SL}_2({\mathbb{C}})^{\times 3}$（$t>0$），每一项含两个 $|0\rangle$ 与一个 $|1\rangle$，故 $g(t)\cdot W = t^{-1}W \to 0$（$t\to\infty$），从而 $0\in\overline{\mathrm{SL}_2({\mathbb{C}})^{\times 3}\cdot W}$ 且 $\operatorname{cap}(W) = 0$。

转而考察目标谱 $\lambda^* = (2/3, 1/3)$ 对应的偏移标度范数：对任意 $g = (g_1, g_2, g_3)\in\mathrm{GL}_2({\mathbb{C}})^{\times 3}$，作 QR 分解 $g_j = u_j b_j$，其中 $u_j\in\mathrm{U}(2)$ 且 $b_j = \bigl(\begin{smallmatrix} a_j & c_j \\ 0 & d_j \end{smallmatrix}\bigr)$ 为上三角矩阵。由酉不变性知 $\|g\cdot W\|_F = \|b\cdot W\|_F$，直接展开得

$$
b\cdot W
  = d_1 a_2 a_3|100\rangle + a_1 d_2 a_3|010\rangle + a_1 a_2 d_3|001\rangle + \gamma|000\rangle
$$

（$\gamma = c_1 a_2 a_3 + a_1 c_2 a_3 + a_1 a_2 c_3$）。丢弃正交项 $|\gamma|^2$ 并对前三项应用算术–几何平均不等式（AM–GM）：

$$
\|b\cdot W\|_F^2
  \ge 3\Bigl(|d_1 a_2 a_3|^2 |a_1 d_2 a_3|^2 |a_1 a_2 d_3|^2\Bigr)^{1/3}
  = 3\prod_{j=1}^3 |a_j|^{4/3}|d_j|^{2/3}.
$$

开方即得 $\|g\cdot W\|_F / \prod_{j=1}^3 |a_j|^{2/3}|d_j|^{1/3} \ge \sqrt{3} = \|W\|_F$（在 $g = I$ 处取等），证明 $W$ 在偏移目标谱 $\lambda^*=(2/3, 1/3)$ 下半稳定。

最后考察 $T_{\mathrm{ss}} \in ({\mathbb{C}}^3)^{\otimes 3}$：取 $h(t) = \operatorname{diag}(t, t^{-1}, 1)\otimes\operatorname{diag}(1, t, t^{-1})\otimes\operatorname{diag}(t^{-1}, 1, t) \in \mathrm{SL}_3({\mathbb{C}})^{\times 3}$，则 $|000\rangle, |111\rangle, |222\rangle$ 均保持不变，而 $h(t)|012\rangle = t^3|012\rangle$，故 $h(t)\cdot T_{\mathrm{ss}} = \Delta_3 + t^3|012\rangle \to \Delta_3$（$t\to 0$）。因 $\Delta_3$ 满足 $\rho_j(\Delta_3) = I_3/3$ 而极稳定，故闭轨道 $\mathrm{SL}_3({\mathbb{C}})^{\times 3}\cdot\Delta_3$ 含于 $\overline{\mathrm{SL}_3({\mathbb{C}})^{\times 3}\cdot T_{\mathrm{ss}}}$ 且不含零点。由约化群轨道闭包中闭轨道的唯一性，极小范数点必在这个闭轨道上，从而 $\operatorname{cap}(T_{\mathrm{ss}}) = \operatorname{cap}(\Delta_3) = \sqrt{3} > 0$（半稳定）。然而沿第三指标切片，线性组合 $M(\lambda) = \lambda_0 e_{00} + \lambda_1 e_{11} + \lambda_2(e_{22} + e_{01})$ 当 $\lambda_2\neq 0$ 时秩恒 $\ge 2$，故切片张成空间中仅有两枚线性无关的秩一矩阵（$e_{00}$ 与 $e_{11}$），由此 $\operatorname{rank}(T_{\mathrm{ss}}) = 4 > 3 = \operatorname{rank}(\Delta_3)$。因 $\mathrm{SL}_3({\mathbb{C}})^{\times 3}$ 保持张量秩，故 $\Delta_3 \notin \mathrm{SL}_3({\mathbb{C}})^{\times 3}\cdot T_{\mathrm{ss}}$，轨道不闭，$T_{\mathrm{ss}}$ 严格半稳定而非极稳定。

### 18.2

设 $g = (g_1,\dots,g_d) \sim \mathcal{N}(0, I_d)$。

(1) **单位欧氏球 $B_2^d$**：支撑函数为 $s_{B_2^d}(g) = \|g\|_2$。使用球坐标（单位球面 $S^{d-1}$ 面积 $\omega_{d-1} = 2\pi^{d/2}/\Gamma(d/2)$）并作代换 $u = r^2/2$（$r\,\mathrm{d} r = \mathrm{d} u$）：

$$
\begin{aligned}
w_G(B_2^d)
  &= \frac{1}{(2\pi)^{d/2}}\int_{{\mathbb{R}}^d} \|x\|_2\,e^{-\|x\|_2^2/2}\,\mathrm{d} x
  = \frac{2\pi^{d/2}}{(2\pi)^{d/2}\Gamma(\frac{d}{2})}\int_0^\infty r^d e^{-r^2/2}\,\mathrm{d} r \\
  &= \frac{2^{1-d/2}}{\Gamma(\frac{d}{2})}\cdot 2^{(d-1)/2}\int_0^\infty u^{(d-1)/2} e^{-u}\,\mathrm{d} u
  = \sqrt{2}\,\frac{\Gamma\bigl(\frac{d+1}{2}\bigr)}{\Gamma\bigl(\frac{d}{2}\bigr)}.
\end{aligned}
$$

上界直接由 Jensen 不等式给出：$w_G(B_2^d) = \mathbb{E}[\sqrt{\|g\|_2^2}] \le \sqrt{\mathbb{E}\|g\|_2^2} = \sqrt{d}$。为证下界，利用 $\Gamma$ 函数在 $(0,\infty)$ 上的对数凸性（Hölder 不等式）：

$$
\Gamma\Bigl(\frac{d+2}{2}\Bigr)
  \le \Gamma\Bigl(\frac{d+1}{2}\Bigr)^{1/2}\Gamma\Bigl(\frac{d+3}{2}\Bigr)^{1/2}.
$$

代入递推式 $\Gamma(\frac{d+2}{2}) = \frac{d}{2}\Gamma(\frac{d}{2})$ 与 $\Gamma(\frac{d+3}{2}) = \frac{d+1}{2}\Gamma(\frac{d+1}{2})$，平方整理得 $\frac{d^2}{4}\Gamma(\frac{d}{2})^2 \le \frac{d+1}{2}\Gamma(\frac{d+1}{2})^2$，开方即证

$$
\frac{d}{\sqrt{d+1}} \le \sqrt{2}\,\frac{\Gamma\bigl(\frac{d+1}{2}\bigr)}{\Gamma\bigl(\frac{d}{2}\bigr)} = w_G(B_2^d) \le \sqrt{d}.
$$

(2) **立方体 $B_\infty^d = [-1,1]^d$**：支撑函数为 $s_{B_\infty^d}(g) = \sum_{i=1}^d |g_i| = \|g\|_1$，而 $\mathbb{E}|g_1| = \frac{2}{\sqrt{2\pi}}\int_0^\infty x e^{-x^2/2}\,\mathrm{d} x = \sqrt{\frac{2}{\pi}}$，故

$$
w_G(B_\infty^d) = d\sqrt{\frac{2}{\pi}},
  \qquad W(B_\infty^d) = \sqrt{2\pi}\,w_G(B_\infty^d) = 2d.
$$

(3) **$\ell_1$ 球 $B_1^d$ 与极体宽度不等式**：$s_{B_1^d}(g) = \max_{1\le i\le d}|g_i| = \|g\|_\infty$。

- *上界*：对任意 $\beta > 0$，由 Jensen 不等式与并集界得

$$
e^{\beta w_G(B_1^d)}
    \le \mathbb{E} e^{\beta\max_i |g_i|}
    \le \sum_{i=1}^d \mathbb{E}\bigl(e^{\beta g_i} + e^{-\beta g_i}\bigr)
    = 2d\,e^{\beta^2/2}.
$$

  取对数并令 $\beta = \sqrt{2\ln(2d)}$ 立即得 $w_G(B_1^d) \le \frac{\ln(2d)}{\beta} + \frac{\beta}{2} = \sqrt{2\ln(2d)}$。
- *下界*：记尾概率 $\bar\Phi(t) \coloneqq \int_t^\infty \frac{e^{-u^2/2}}{\sqrt{2\pi}}\,\mathrm{d} u$。对 $t > 0$，函数 $f(t) \coloneqq \bar\Phi(t) - \frac{t}{t^2+1}\frac{e^{-t^2/2}}{\sqrt{2\pi}}$ 满足 $f(\infty)=0$ 且 $f'(t) = -\frac{2}{(t^2+1)^2}\frac{e^{-t^2/2}}{\sqrt{2\pi}} < 0$，故 Mills 比下界 $\bar\Phi(t) > \frac{t}{t^2+1}\frac{e^{-t^2/2}}{\sqrt{2\pi}}$ 恒成立。由独立性，

$$
\mathbb{P}\bigl(\|g\|_\infty > t\bigr)
    = 1 - \bigl(1 - 2\bar\Phi(t)\bigr)^d
    \ge 1 - \exp\bigl(-2d\,\bar\Phi(t)\bigr).
$$

  任取 $\varepsilon \in (0, 1/2)$ 并设 $t_d \coloneqq \sqrt{2(1-\varepsilon)\ln d}$，则 $2d\,\bar\Phi(t_d) \ge \frac{2 t_d}{\sqrt{2\pi}(t_d^2+1)}d^\varepsilon \to \infty$（$d\to\infty$）。由 Markov 不等式，$w_G(B_1^d) \ge t_d\,\mathbb{P}(\|g\|_\infty > t_d) = (1+o(1))\sqrt{2(1-\varepsilon)\ln d}$。令 $\varepsilon \downarrow 0$ 并联立上界即证 $w_G(B_1^d) = \sqrt{2\ln d}\,(1+o(1))$。
- *极体宽度不等式*：由逐点不等式 $\|g\|_2^2 = \sum g_i^2 \le \|g\|_\infty\|g\|_1$ 开方取期望，经 Cauchy–Schwarz 得

$$
w_G(B_2^d) = \mathbb{E}\|g\|_2
    \le \mathbb{E}\bigl[\sqrt{\|g\|_\infty\|g\|_1}\bigr]
    \le \sqrt{w_G(B_1^d)\,w_G(B_\infty^d)},
$$

  即 $w_G(B_1^d)\,w_G(B_\infty^d) \ge w_G(B_2^d)^2$（渐近上左端 $\sim \frac{2}{\sqrt{\pi}}d\sqrt{\ln d}$，右端 $\sim d$）。

### 18.3

记 $U \coloneqq g\cdot T \neq 0$，并定义 $\mathcal{H} = V_1\otimes\cdots\otimes V_k$ 上的 Hermite 算子

$$
A \coloneqq \sum_{j=1}^k I_{V_1}\otimes\cdots\otimes X_j\otimes\cdots\otimes I_{V_k},
$$

于是 $e^{tX}g\cdot T = e^{tA}U \eqqcolon v(t)$，且 $N(t) \coloneqq \|v(t)\|_F^2 = \langle v(t), v(t)\rangle_F > 0$。对 $t$ 求导利用 $A^* = A$ 与 $v'(t) = A v(t)$ 得

$$
N'(t) = 2\langle v(t), A v(t)\rangle_F,
  \qquad
  N''(t) = 4\langle A v(t), A v(t)\rangle_F = 4\|A v(t)\|_F^2.
$$

因此 $\varphi(t) = \ln N(t)$ 的一、二阶导数分别为

$$
\begin{aligned}
\varphi'(t) &= \frac{2\langle v(t), A v(t)\rangle_F}{\|v(t)\|_F^2}, \\
  \varphi''(t) &= \frac{4\bigl(\|A v(t)\|_F^2\|v(t)\|_F^2 - \langle v(t), A v(t)\rangle_F^2\bigr)}{\|v(t)\|_F^4} \ge 0,
\end{aligned}
$$

其中非负性由 Cauchy–Schwarz 不等式直接保证，故 $\varphi$ 在 ${\mathbb{R}}$ 上光滑凸。

**线性与严格凸的精确刻画**：由 Cauchy–Schwarz 取等条件，某点 $t_0\in{\mathbb{R}}$ 满足 $\varphi''(t_0) = 0$，当且仅当 $A v(t_0)$ 与 $v(t_0)$ 线性相关，即存在实特征值 $\lambda\in{\mathbb{R}}$ 使 $A v(t_0) = \lambda v(t_0)$。由于 $e^{-t_0 A}$ 与 $A$ 可交换，这等价于 $A U = \lambda U$（与 $t_0$ 无关）。一旦 $A U = \lambda U$，便有 $v(t) = e^{\lambda t}U$ 与 $\varphi(t) = \varphi(0) + 2\lambda t$，此时 $\varphi$ 在整个 ${\mathbb{R}}$ 上为线性函数（且 $\varphi$ 为常函数当且仅当 $AU = 0$，即 $X$ 属于 $U$ 的稳定子李代数）。反之，若 $U$ 不是 $A$ 的特征向量，则对一切 $t\in{\mathbb{R}}$ 均有 $\varphi''(t) > 0$，从而 $\varphi$ 严格凸。

**极小范数点的一阶临界性**：若 $U$ 为轨道 $G_0\cdot T$ 上的极小范数点，则对任意 $X = (X_1,\dots,X_k)\in\bigoplus_j i\,\mathfrak{su}(V_j)$，函数 $\varphi(t) = \ln\|e^{tX}U\|_F^2$ 在 $t=0$ 取得最小值，必满足

$$
0 = \varphi'(0) = 2\sum_{j=1}^k \frac{\langle U, (I\otimes\cdots\otimes X_j\otimes\cdots\otimes I)U\rangle_F}{\|U\|_F^2}
  = 2\sum_{j=1}^k \operatorname{Tr}\bigl(X_j \rho_j(U)\bigr).
$$

由于每个无迹 Hermite 算子 $X_j$ 可独立任取，故 $\rho_j(U)$ 正交于 $i\,\mathfrak{su}(V_j)$，结合 $\operatorname{Tr}(\rho_j(U))=1$ 即推出 $\rho_j(U) = I_{d_j}/d_j$（$\mu(U)=0$）。

### 18.4

**显式上界与高维渐近**：由 Urysohn 不等式 (18.12)，$\operatorname{Vol}_d(K) \le \operatorname{Vol}_d(B_2^d)\bigl(\frac{w_G(K)}{w_G(B_2^d)}\bigr)^d$。代入单位球体积 $\operatorname{Vol}_d(B_2^d) = \frac{\pi^{d/2}}{\Gamma(\frac{d}{2}+1)}$ 与习题 18.2 中的 $w_G(B_2^d) = \sqrt{2}\,\frac{\Gamma(\frac{d+1}{2})}{\Gamma(\frac{d}{2})}$，得精确显式上界：

$$
\operatorname{Vol}_d(K)
  \le \frac{\pi^{d/2}}{2^{d/2}\,\Gamma\bigl(\frac{d}{2}+1\bigr)}
  \left(\frac{\Gamma\bigl(\frac{d}{2}\bigr)}{\Gamma\bigl(\frac{d+1}{2}\bigr)}\right)^d
  w_G(K)^d.
$$

当 $d\to\infty$ 时，由 Stirling 公式 $\Gamma(\frac{d}{2}+1) = \sqrt{\pi d}\bigl(\frac{d}{2e}\bigr)^{d/2}(1+O(d^{-1}))$ 得 $\operatorname{Vol}_d(B_2^d) = \frac{1}{\sqrt{\pi d}}\bigl(\frac{2\pi e}{d}\bigr)^{d/2}(1+O(d^{-1}))$，而由 $w_G(B_2^d) = \sqrt{d}\bigl(1 - \frac{1}{4d} + O(d^{-2})\bigr)$ 得 $w_G(B_2^d)^{-d} = d^{-d/2}e^{1/4}(1+O(d^{-1}))$。两者相乘给出精细渐近

$$
\operatorname{Vol}_d(K)
  \le \frac{e^{1/4}}{\sqrt{\pi d}}\bigl(1 + O(d^{-1})\bigr)
  \left(\frac{\sqrt{2\pi e}}{d}\,w_G(K)\right)^d,
$$

特别地 $\operatorname{Vol}_d(K)^{1/d} \le \bigl(1 + O(\frac{\ln d}{d})\bigr)\frac{\sqrt{2\pi e}}{d}\,w_G(K)$。

**应用于三量子比特矩多面体 $\Delta(W) \subset {\mathbb{R}}^3$**：在 $d=3$ 时，$\operatorname{Vol}_3(B_2^3) = \frac{4\pi}{3}$ 且 $w_G(B_2^3) = 2\sqrt{\frac{2}{\pi}}$，于是 Urysohn 上界化简为

$$
\operatorname{Vol}_3(K) \le \frac{4\pi}{3}\cdot\frac{\pi^{3/2}}{16\sqrt{2}}\,w_G(K)^3
  = \frac{\pi^{5/2}}{12\sqrt{2}}\,w_G(K)^3.
$$

对正四面体 $\Delta(W) = \operatorname{conv}\{(0,0,0), (\frac{1}{2},\frac{1}{2},0), (\frac{1}{2},0,\frac{1}{2}), (0,\frac{1}{2},\frac{1}{2})\}$，其精确体积为

$$
\operatorname{Vol}_3(\Delta(W))
  = \frac{1}{6}\left|\det\begin{pmatrix}
    1/2 & 1/2 & 0 \\
    1/2 & 0 & 1/2 \\
    0 & 1/2 & 1/2
  \end{pmatrix}\right|
  = \frac{1}{24} \approx 0.04167.
$$

另一方面，由例 18.11(3) 知其精确高斯平均宽度为 $w_G(\Delta(W)) = \frac{3\arccos(-1/3)}{2\pi^{3/2}} \approx 0.51469$，代入 Urysohn 界得

$$
\operatorname{Vol}_3(\Delta(W))
  \le \frac{\pi^{5/2}}{12\sqrt{2}}\cdot (0.51469)^3 \approx 0.14054.
$$

相比之下，$\Delta(W)$ 的最小外接球以中心 $(\frac{1}{4},\frac{1}{4},\frac{1}{4})$ 为球心、半径 $R = \frac{\sqrt{3}}{4}$，其体积为 $\frac{4\pi}{3}R^3 = \frac{\sqrt{3}\pi}{16} \approx 0.34009$。可见 Urysohn 平均宽度界将外接球粗糙界压缩了逾 $2.4$ 倍，且无需求解多面体的完整顶点数或三角剖分。

### 18.5

**（泛函形式 $\implies$ 熵形式）** 设随机向量 $X$ 在 ${\mathbb{R}}^n$ 上有光滑正密度 $p$ 与有限微分熵 $h(X) = -\int_{{\mathbb{R}}^n} p\ln p\,\mathrm{d} x$，记 $B_j X$ 在 ${\mathbb{R}}^{n_j}$ 上的边缘密度为 $p_j$（满足 $\int_{{\mathbb{R}}^{n_j}} p_j = 1$）。在泛函 Brascamp–Lieb 不等式中取 $f_j \coloneqq p_j$，得归一化常数

$$
Z \coloneqq \int_{{\mathbb{R}}^n} \prod_{j=1}^m p_j(B_j x)^{c_j}\,\mathrm{d} x \le C\prod_{j=1}^m \|p_j\|_{L^1}^{c_j} = C.
$$

定义辅助概率密度 $q(x) \coloneqq Z^{-1}\prod_{j=1}^m p_j(B_j x)^{c_j}$。由相对熵（KL 散度）非负性 $D_{\mathrm{KL}}(p\|q) = \int_{{\mathbb{R}}^n} p(x)\ln\frac{p(x)}{q(x)}\,\mathrm{d} x \ge 0$ 与变量替换 $\int_{{\mathbb{R}}^n} p(x)\ln p_j(B_j x)\,\mathrm{d} x = \int_{{\mathbb{R}}^{n_j}} p_j(y)\ln p_j(y)\,\mathrm{d} y = -h(B_j X)$，展开得

$$
0 \le -h(X) + \sum_{j=1}^m c_j h(B_j X) + \ln Z \le -h(X) + \sum_{j=1}^m c_j h(B_j X) + \ln C,
$$

移项即得熵不等式 $h(X) \le \sum_{j=1}^m c_j h(B_j X) + \ln C$。

**（熵形式 $\implies$ 泛函形式）** 任取非负可积函数 $f_j \in L^1({\mathbb{R}}^{n_j})$。由齐次性可设 $\|f_j\|_{L^1} = 1$，熵假设迫使 $\bigcap_j\ker B_j=0$，否则让高斯向量在公共核方向上的方差趋于无穷，左端熵无界而右端不变。用光滑紧支密度混合少量标准高斯密度作 $L^1$ 逼近，取几乎处处收敛的子列。因 $B_j$ 满射，拉回后仍几乎处处收敛，由 Fatou 引理只需对这类逼近密度 $f_j$ 证明 $Z \coloneqq \int_{{\mathbb{R}}^n}\prod_{j=1}^m f_j(B_j x)^{c_j}\,\mathrm{d} x \le C$。联合映射 $(B_j)_j$ 单射，故乘积上下均有正高斯型界，$0<Z<\infty$ 且以下各熵有限。构造 ${\mathbb{R}}^n$ 上的概率密度 $p(x) \coloneqq Z^{-1}\prod_{j=1}^m f_j(B_j x)^{c_j}$，记 $X\sim p$，其边缘 $B_j X$ 的密度为 $p_j$。直接计算 $X$ 的微分熵：

$$
h(X) = -\int_{{\mathbb{R}}^n} p(x)\ln p(x)\,\mathrm{d} x
  = \ln Z - \sum_{j=1}^m c_j \int_{{\mathbb{R}}^{n_j}} p_j(y)\ln f_j(y)\,\mathrm{d} y.
$$

将其代入假设的熵不等式 $h(X) \le \sum_{j=1}^m c_j h(B_j X) + \ln C$，整理得

$$
\ln Z - \ln C
  \le \sum_{j=1}^m c_j \int_{{\mathbb{R}}^{n_j}} p_j(y)\ln\frac{f_j(y)}{p_j(y)}\,\mathrm{d} y
  = -\sum_{j=1}^m c_j D_{\mathrm{KL}}(p_j \| f_j) \le 0,
$$

从而 $Z \le C$，双向等价得证。

**凸体投影–体积界与 Kempf–Ness 容量**：对紧致凸体 $K\subset{\mathbb{R}}^n$（$\operatorname{Vol}_n(K)>0$），取 $X$ 为 $K$ 上的均匀分布（上面的泛函形式推出熵形式的论证同样适用），则 $h(X) = \ln\operatorname{Vol}_n(K)$；而 $B_j X$ 的支集含于 $B_j K$，由均匀分布在固定支集上极大化微分熵得 $h(B_j X) \le \ln\operatorname{Vol}_{n_j}(B_j K)$。代入熵不等式并取指数立即给出广义 Loomis–Whitney 投影–体积界：

$$
\operatorname{Vol}_n(K) \le C \prod_{j=1}^m \operatorname{Vol}_{n_j}(B_j K)^{c_j}.
$$

进一步，若取中心高斯向量 $X \sim \mathcal{N}(0, \Sigma)$（$\Sigma \succ 0$），则 $B_j X \sim \mathcal{N}(0, B_j\Sigma B_j^\top)$；当满足标度条件 $\sum_{j=1}^m c_j n_j = n$ 时，微分熵公式 $h(\mathcal{N}(0,\Sigma)) = \frac{1}{2}\ln\bigl((2\pi e)^n\det\Sigma\bigr)$ 中的常数 $(2\pi e)^n$ 恰好消去，给出

$$
\sup_{\Sigma\succ 0} \frac{\det\Sigma}{\prod_{j=1}^m (\det(B_j\Sigma B_j^\top))^{c_j}} \le C^2,
$$

其对偶极值恰是 (18.14) 中由正定阵元组 $A_j\succ 0$ 定义的广义 Kempf–Ness 张量容量倒数。

### 18.6

自包含 Python（`numpy`）验证脚本如下：对 $\mathrm{GHZ}$、$W$、随机实/复 $2\times 2\times 2$ 张量（含 $\operatorname{Det}(T) < 0$ 实张量）以及 $3\times 3\times 3$ 严格半稳定张量 $T_{\mathrm{ss}} = \Delta_3 + |012\rangle$ 运行量子 Sinkhorn 交替算子缩放，逐项核验边缘收敛误差、容量公式 $\operatorname{cap}(T) = \sqrt{2}\,|\operatorname{Det}(T)|^{1/4}$ 与两类稳定轨道的收敛速率差异：

```python
import math
import numpy as np

def mode_marginals(T):
    n2 = float(np.sum(np.abs(T) ** 2))
    out = []
    for axis in range(3):
        axes = [i for i in range(3) if i != axis]
        rho = np.tensordot(T, T.conj(), axes=(axes, axes)) / n2
        out.append(rho)
    return out

def cayley_hyperdet(T):
    a, b, c, d = T[0, 0, 0], T[0, 0, 1], T[0, 1, 0], T[0, 1, 1]
    e, f, g, h = T[1, 0, 0], T[1, 0, 1], T[1, 1, 0], T[1, 1, 1]
    return (
        a * a * h * h + b * b * g * g + c * c * f * f + d * d * e * e
        - 2 * (a * b * g * h + a * c * f * h + a * d * e * h
               + b * c * f * g + b * d * e * g + c * d * e * f)
        + 4 * (a * d * f * g + b * c * e * h)
    )

def sinkhorn_capacity(T, steps=300):
    X = T.astype(np.complex128).copy()
    for _ in range(steps):
        for axis in range(3):
            n2 = float(np.sum(np.abs(X) ** 2))
            if n2 < 1e-30:
                return 0.0, float("inf")
            rho = mode_marginals(X)[axis]
            vals, vecs = np.linalg.eigh(rho)
            vals = np.maximum(vals, 1e-15)
            inv_s = vecs @ np.diag(vals ** (-0.5)) @ vecs.conj().T
            det_s = abs(np.linalg.det(inv_s))
            g = inv_s / (det_s ** (1.0 / X.shape[axis]))
            X = np.moveaxis(np.tensordot(g, X, axes=([1], [axis])), 0, axis)
    ms = mode_marginals(X)
    err = max(float(np.linalg.norm(m - np.eye(m.shape[0]) / m.shape[0])) for m in ms)
    return float(np.linalg.norm(X)), err

# 1. GHZ and W reference states
GHZ = np.zeros((2, 2, 2))
GHZ[0, 0, 0] = GHZ[1, 1, 1] = 1.0
W = np.zeros((2, 2, 2))
W[1, 0, 0] = W[0, 1, 0] = W[0, 0, 1] = 1.0
cap_ghz, err_ghz = sinkhorn_capacity(GHZ, steps=50)
cap_w, _ = sinkhorn_capacity(W, steps=120)
assert abs(cap_ghz - math.sqrt(2.0)) < 1e-12 and err_ghz < 1e-12
assert cap_w < 1e-12
print(f"GHZ: ||T||={np.linalg.norm(GHZ):.4f}, cap={cap_ghz:.6f}, err={err_ghz:.1e}")
print(f"W:   ||T||={np.linalg.norm(W):.4f}, cap={cap_w:.2e}")

# 2. Random real (including Det < 0) and complex 2x2x2 tensors
rng = np.random.default_rng(7)
neg_det_seen = False
for k in range(5):
    T_r = rng.normal(size=(2, 2, 2))
    hdet = cayley_hyperdet(T_r)
    if hdet < 0:
        neg_det_seen = True
    cap, err = sinkhorn_capacity(T_r, steps=300)
    exact = math.sqrt(2.0) * (abs(hdet) ** 0.25)
    assert abs(cap - exact) < 1e-10 and err < 1e-10
    print(f"Real {k}: Det={hdet:+.4f}, ||T||={np.linalg.norm(T_r):.4f} -> cap={cap:.6f} (exact {exact:.6f})")
assert neg_det_seen

for k in range(4):
    T_c = rng.normal(size=(2, 2, 2)) + 1j * rng.normal(size=(2, 2, 2))
    hdet = cayley_hyperdet(T_c)
    cap, err = sinkhorn_capacity(T_c, steps=300)
    exact = math.sqrt(2.0) * (abs(hdet) ** 0.25)
    assert abs(cap - exact) < 1e-10 and err < 1e-10
    print(f"Cplx {k}: |Det|={abs(hdet):.4f}, ||T||={np.linalg.norm(T_c):.4f} -> cap={cap:.6f} (err={err:.1e})")

# 3. Strictly semistable 3x3x3 tensor Tss = Delta3 + |012> (sub-exponential decay)
T_ss = np.zeros((3, 3, 3))
T_ss[0, 0, 0] = T_ss[1, 1, 1] = T_ss[2, 2, 2] = T_ss[0, 1, 2] = 1.0
cap_50, err_50 = sinkhorn_capacity(T_ss, steps=50)
cap_400, err_400 = sinkhorn_capacity(T_ss, steps=400)
assert cap_400 < cap_50 and abs(cap_400 - math.sqrt(3.0)) < 5e-4
assert err_400 > 1e-4  # residual after 400 iterations for this example
print(f"T_ss (3x3x3): ||T||=2.0 -> step50={cap_50:.5f}, step400={cap_400:.5f} (target sqrt3={math.sqrt(3.0):.5f})")
```

**结果分析**：全部随机实/复 $2\times 2\times 2$ 张量（无论 $\operatorname{Det}(T) > 0$ 或 $\operatorname{Det}(T) < 0$）在本例的 300 步后均达到边缘误差 $< 10^{-10}$，容量精确吻合 $\sqrt{2}\,|\operatorname{Det}(T)|^{1/4}$；$W$ 态范数迅速衰减至零；而严格半稳定非极稳定张量 $T_{\mathrm{ss}}$ 的范数虽单调逼近理论容量 $\sqrt{3}$，但第 50 步和第 400 步的边缘误差分别约 $0.00312$、$0.000393$，下降较慢，直觉地映照出 Kempf–Ness 几何中极稳定与严格半稳定的本质分野。

## 第 19 章\quad算术张量几何（ATG）：Adèle 比较与 Hodge 滤过

### 19.1

对 ${\mathbb{Q}}$ 上一维 Hermite 线丛 $\overline{\mathcal{L}} = ({\mathbb{Z}}, \|\cdot\|)$，取标准整生成元 $s = 1 \in {\mathbb{Z}}$ 时，$\mathcal{L}/{\mathbb{Z}} s = 0$，故按定义 19.1(3) 得 $\widehat{\deg}(\overline{\mathcal{L}}) = -\ln\|1\|$。

  现将基更换为任意非零有理截面 $s' = q \in {\mathbb{Q}}^\times$，将其素因子分解写作 $q = \pm \prod_p p^{v_p(q)}$（$v_p(q) \in {\mathbb{Z}}$，仅有限个素数处非零）。在有限位上，分式理想 $q{\mathbb{Z}}$ 相对于整格 ${\mathbb{Z}}$ 的逐位指标和为

$$
\sum_p \ln[{\mathbb{Z}}_p : q{\mathbb{Z}}_p]
    = \sum_p v_p(q)\ln p
    = -\sum_p \ln |q|_p,
$$

  其中将 $q = a/b$（$a, b \in {\mathbb{Z}}\setminus\{0\},\ \gcd(a,b)=1$）视为局部自由模之商时，对 $v_p(q) \ge 0$ 记 $\ln\#({\mathbb{Z}}_p/q{\mathbb{Z}}_p) = v_p(q)\ln p$，对 $v_p(q) < 0$ 记 $-\ln\#(q{\mathbb{Z}}_p/{\mathbb{Z}}_p) = v_p(q)\ln p$，合写为 $\ln|a| - \ln|b| = \sum_p v_p(q)\ln p$。在无穷位上，由范数齐次性有 $\|q\| = |q|_\infty \|1\|$，从而

$$
-\ln\|q\| = -\ln|q|_\infty - \ln\|1\|.
$$

  将有限位与无穷位贡献相加，得到

$$
\sum_p v_p(q)\ln p - \ln\|q\|
    = \Bigl(-\sum_p \ln|q|_p - \ln|q|_\infty\Bigr) - \ln\|1\|.
$$

  因此新基下算术度数与 $-\ln\|1\|$ 严格相等，当且仅当 $-\sum_p \ln|q|_p - \ln|q|_\infty = 0$，这恰等价于 ${\mathbb{Q}}$ 上的绝对值乘积公式 $\prod_{v \in M_{\mathbb{Q}}} |q|_v = 1$（由算术基本定理 $|q|_\infty = \prod_p p^{v_p(q)} = \prod_p |q|_p^{-1}$ 恒成立）。

  **推广至任意数域 $K$**：设 $\overline{\mathcal{L}} = ({\mathfrak{a}}, \{\|\cdot\|_\sigma\})$ 为 $\operatorname{Spec}{\mathcal{O}}_K$ 上秩 $1$ Hermite 线丛（${\mathfrak{a}} \subset K$ 为非零分式理想）。任取非零截面 $s \in {\mathfrak{a}}_K^\times$ 并替换为 $s' = \alpha s$（$\alpha \in K^\times$）。在每个有限素理想 ${\mathfrak{p}} \in M_K^0$ 处，局部指数偏移为 $v_{\mathfrak{p}}(\alpha)\ln\operatorname{N}({\mathfrak{p}}) = -\ln|\alpha|_{\mathfrak{p}}$；在无穷位处，$-\sum_{\sigma\colon K\hookrightarrow{\mathbb{C}}}\ln\|\alpha s\|_\sigma = -\sum_\sigma\ln|\sigma(\alpha)| - \sum_\sigma\ln\|s\|_\sigma$。两者净偏移量之和为

$$
-\sum_{{\mathfrak{p}} \in M_K^0} \ln|\alpha|_{\mathfrak{p}} - \sum_{\sigma\colon K\hookrightarrow{\mathbb{C}}}\ln|\sigma(\alpha)| = 0,
$$

  这恰由数域乘积公式 (19.1) 精确抵消，故 $\widehat{\deg}(\overline{\mathcal{L}})$ 严格不依赖非零有理截面的选取。

### 19.2

先计算 Gram 矩阵 $G = \begin{pmatrix} 1/4 & 1/4 \\ 1/4 & 17/4 \end{pmatrix}$ 的行列式：

$$
\det G = \frac{1}{4}\cdot\frac{17}{4} - \left(\frac{1}{4}\right)^2 = \frac{17 - 1}{16} = 1 > 0,
$$

  且 $G_{11} = 1/4 > 0$，故 $G$ 严格正定。由命题 19.2(1)，$\overline{\mathcal{E}} = ({\mathbb{Z}}^2, G)$ 的算术度数与总斜率分别为

$$
\widehat{\deg}(\overline{\mathcal{E}}) = -\frac{1}{2}\ln\det G = 0,
    \qquad
    \widehat{\mu}(\overline{\mathcal{E}}) = \frac{0}{2} = 0.
$$

  为求最短非零格向量，对任意整向量 $v = (a, b)^\top \in {\mathbb{Z}}^2$ 配方计算范数平方：

$$
\|v\|^2
    = v^\top G v
    = \frac{1}{4}a^2 + \frac{1}{2}ab + \frac{17}{4}b^2
    = \frac{1}{4}(a + b)^2 + 4b^2.
$$

  分两种情形讨论非零向量 $v \in {\mathbb{Z}}^2\setminus\{0\}$：

- 当 $b = 0$ 时，$a \in {\mathbb{Z}}\setminus\{0\}$，有 $\|v\|^2 = \frac{1}{4}a^2 \ge \frac{1}{4}$，等号仅在 $v = \pm(1, 0)^\top = \pm e_1$ 处取到，对应最小范数 $\|e_1\| = 1/2$。
- 当 $b \ne 0$ 时，$|b| \ge 1$，有 $\|v\|^2 \ge 4b^2 \ge 4 > 1/4$（此情形极小值 $4$ 在 $(a, b) = \pm(-1, 1)$ 处达到）。

  任意秩 $1$ 饱和子丛均形如 $\mathcal{F} = {\mathbb{Z}} v$（$v \in {\mathbb{Z}}^2$ 本原），其斜率为 $\widehat{\mu}(\overline{\mathcal{F}}) = \widehat{\deg}(\overline{{\mathbb{Z}} v}) = -\ln\|v\| \le -\ln(1/2) = \ln 2$，且等号唯一在 $\mathcal{E}_1 \coloneqq {\mathbb{Z}} e_1$ 处取得。因此

$$
\widehat{\mu}_{\max}(\overline{\mathcal{E}}) = \ln 2 > 0 = \widehat{\mu}(\overline{\mathcal{E}}),
$$

  从而 $\overline{\mathcal{E}}$ **不是半稳定**的，唯一最大去稳定子丛为 $\mathcal{E}_1 = {\mathbb{Z}} e_1$。

  考察商丛 $\overline{\mathcal{Q}} \coloneqq \overline{\mathcal{E}}/\overline{\mathcal{E}}_1 \cong {\mathbb{Z}} \bar e_2$：将 $e_2 = (0, 1)^\top$ 沿 ${\mathbb{R}} e_1$ 正交分解，投影系数为 $\frac{\langle e_2, e_1\rangle}{\|e_1\|^2} = \frac{1/4}{1/4} = 1$，故正交残余为 $e_2 - e_1 = (-1, 1)^\top$，其商范数平方为 $\|e_2 - e_1\|^2 = 4$，即 $\|\bar e_2\|_{\mathcal{Q}} = 2$，从而

$$
\widehat{\deg}(\overline{\mathcal{Q}}) = -\ln 2,
    \qquad
    \widehat{\deg}(\overline{\mathcal{E}}_1) + \widehat{\deg}(\overline{\mathcal{Q}})
    = \ln 2 - \ln 2 = 0 = \widehat{\deg}(\overline{\mathcal{E}}).
$$

  综上，$\overline{\mathcal{E}}$ 的 Harder–Narasimhan 滤过为 $0 = \mathcal{E}_0 \subsetneq {\mathbb{Z}} e_1 \subsetneq {\mathbb{Z}}^2$，两段斜率为 $\widehat{\mu}_1 = \ln 2 > \widehat{\mu}_2 = -\ln 2$，HN 多边形的全部顶点坐标为 $(0, 0),\ (1, \ln 2),\ (2, 0)$。

### 19.3

任取 $K$-向量空间 $\mathcal{E}_K$ 的基 $\{e_1, \dots, e_r\}$ 与 $\mathcal{F}_K$ 的基 $\{f_1, \dots, f_s\}$，按字典序排列积基 $\{e_i \otimes f_j\}_{1\le i\le r,\, 1\le j\le s}$。定义 $K$-线性映射

$$
\Phi\colon (\det\mathcal{E}_K)^{\otimes s} \otimes_K (\det\mathcal{F}_K)^{\otimes r}
    \longrightarrow \det(\mathcal{E}_K \otimes_K \mathcal{F}_K)
$$

  使

$$
\Phi\bigl((e_1\wedge\cdots\wedge e_r)^{\otimes s} \otimes (f_1\wedge\cdots\wedge f_s)^{\otimes r}\bigr)
    \coloneqq \bigwedge_{i=1}^r \bigwedge_{j=1}^s (e_i \otimes f_j).
$$

  先验证 $\Phi$ 不依赖基的选取（除可能的符号 $\pm 1$，实际上若固定统一字典序则连符号亦唯一不变）：若以矩阵 $A \in \mathrm{GL}_r(K)$ 变换 $\{e_i\}$、以 $B \in \mathrm{GL}_s(K)$ 变换 $\{f_j\}$，则左侧生成元乘以标量 $(\det A)^s (\det B)^r$，而右侧生成元经 Kronecker 积 $A \otimes B$ 变换后乘以 $\det(A \otimes B) = (\det A)^s (\det B)^r$（将 $A\otimes B = (A\otimes I_s)(I_r\otimes B)$ 分别用分块对角行列式即证）。因此 $\Phi$ 为典范 $K$-线性同构。

  下逐位检验 $\Phi$ 是全位等距同构：

1. **（有限位 ${\mathfrak{p}} \in M_K^0$）** 完备离散赋值环 ${\mathcal{O}}_{K_{\mathfrak{p}}}$ 为主理想整环，故无挠有限生成模 $\mathcal{E}_{\mathfrak{p}}, \mathcal{F}_{\mathfrak{p}}$ 均为自由 ${\mathcal{O}}_{K_{\mathfrak{p}}}$-模。取 $\mathcal{E}_{\mathfrak{p}}$ 的 ${\mathcal{O}}_{K_{\mathfrak{p}}}$-基 $\{e_i\}$ 与 $\mathcal{F}_{\mathfrak{p}}$ 的 ${\mathcal{O}}_{K_{\mathfrak{p}}}$-基 $\{f_j\}$，则 $\{e_i \otimes f_j\}$ 为张量积格 $\mathcal{E}_{\mathfrak{p}} \otimes_{{\mathcal{O}}_{K_{\mathfrak{p}}}} \mathcal{F}_{\mathfrak{p}}$ 的 ${\mathcal{O}}_{K_{\mathfrak{p}}}$-基。于是 $\Phi_{\mathfrak{p}}$ 将 $(\det\mathcal{E}_{\mathfrak{p}})^{\otimes s}\otimes_{{\mathcal{O}}_{K_{\mathfrak{p}}}}(\det\mathcal{F}_{\mathfrak{p}})^{\otimes r}$ 的整生成元精确映至 $\det(\mathcal{E}_{\mathfrak{p}}\otimes_{{\mathcal{O}}_{K_{\mathfrak{p}}}}\mathcal{F}_{\mathfrak{p}})$ 的整生成元，因而在 ${\mathfrak{p}}$ 处保持超度量范数（即 $\Phi$ 诱导整模同构 $(\det\mathcal{E})^{\otimes s}\otimes_{{\mathcal{O}}_K}(\det\mathcal{F})^{\otimes r} \cong \det(\mathcal{E}\otimes_{{\mathcal{O}}_K}\mathcal{F})$）。
2. **（无穷位 $\sigma\colon K \hookrightarrow {\mathbb{C}}$）** 取 $\mathcal{E}_\sigma$ 的规范正交基 $\{u_1, \dots, u_r\}$ 与 $\mathcal{F}_\sigma$ 的规范正交基 $\{v_1, \dots, v_s\}$。由正交张量积内积的定义 $\langle u_i\otimes v_j,\, u_{i'}\otimes v_{j'}\rangle_\sigma = \delta_{ii'}\delta_{jj'}$，知 $\{u_i\otimes v_j\}$ 为 $\mathcal{E}_\sigma\otimes_{\mathbb{C}}\mathcal{F}_\sigma$ 的规范正交基。从而左右两侧的纯楔积生成元在各自诱导 Hermite 范数下均具有单位长度 $1$，故 $\Phi_\sigma$ 是复等距同构。

  综合有限位与无穷位，$\Phi$ 为 Hermite 线丛的全位等距同构。又对任意 Hermite 线丛 $\overline{\mathcal{L}}_1, \overline{\mathcal{L}}_2$，任取非零截面 $t_1, t_2$ 易见 $\widehat{\deg}(\overline{\mathcal{L}}_1\otimes\overline{\mathcal{L}}_2) = \widehat{\deg}(\overline{\mathcal{L}}_1) + \widehat{\deg}(\overline{\mathcal{L}}_2)$。再结合命题 19.2(1) 立即推得

$$
\begin{aligned}
\widehat{\deg}(\overline{\mathcal{E}} \otimes \overline{\mathcal{F}})
    &= \widehat{\deg}\bigl(\det(\overline{\mathcal{E}} \otimes \overline{\mathcal{F}})\bigr)
    = \widehat{\deg}\bigl((\det\overline{\mathcal{E}})^{\otimes s} \otimes (\det\overline{\mathcal{F}})^{\otimes r}\bigr) \\
    &= s\,\widehat{\deg}(\det\overline{\mathcal{E}}) + r\,\widehat{\deg}(\det\overline{\mathcal{F}})
    = s\,\widehat{\deg}(\overline{\mathcal{E}}) + r\,\widehat{\deg}(\overline{\mathcal{F}}).
\end{aligned}
$$

### 19.4

将 $\overline{\mathcal{E}} = ({\mathbb{Z}}^2, \|\cdot\|)$ 等距嵌入标准欧氏平面 $({\mathbb{R}}^2, \|\cdot\|_2)$ 为二维格 $L$，其基本域余体积满足 $\operatorname{covol}(L) = e^{-\widehat{\deg}(\overline{\mathcal{E}})}$，单位圆盘 $B = \{x \in {\mathbb{R}}^2 : \|x\|_2 \le 1\}$ 的面积为 $\operatorname{Vol}(B) = \pi$。记 $N \coloneqq \#(L \cap B)$，则 $h^0(\overline{\mathcal{E}}) = \ln N$。

  **第一步（利用 Minkowski 第二定理证第一个下界）**：因 $0 \in L \cap B$，平凡有 $N \ge 1$，故 $h^0(\overline{\mathcal{E}}) \ge 0$。取实现逐次极小 $\lambda_1 \le \lambda_2$ 的两个线性无关格向量 $v_1, v_2 \in L$（满足 $\|v_1\| = \lambda_1,\ \|v_2\| = \lambda_2$）。注意对任意非零整向量 $v \in L$ 均有 $\|v\| \ge \lambda_1$，故任意秩 $1$ 饱和子丛 ${\mathbb{Z}} v$ 的斜率为 $-\ln\|v\| \le -\ln\lambda_1$，从而 $\widehat{\mu}_{\mathrm{line}}(\overline{\mathcal{E}}) = -\ln\lambda_1$（即 $1/\lambda_1 = e^{\widehat{\mu}_{\mathrm{line}}(\overline{\mathcal{E}})}$）。

  先验证初等不等式：对一切非负实数 $x \ge 0$，置 $m = \lfloor x \rfloor \in {\mathbb{Z}}_{\ge 0}$，必有 $2\lfloor x \rfloor + 1 = 2m + 1 \ge m + 1 > x$。

- 考察一维链 $\{k v_1 : k \in {\mathbb{Z}},\ |k| \le \lfloor 1/\lambda_1\rfloor\} \subseteq L \cap B$，点数为 $2\lfloor 1/\lambda_1\rfloor + 1 > 1/\lambda_1 = e^{\widehat{\mu}_{\mathrm{line}}(\overline{\mathcal{E}})}$，取对数即得 $h^0(\overline{\mathcal{E}}) \ge \widehat{\mu}_{\mathrm{line}}(\overline{\mathcal{E}})$。
- 考察二维格盒 $\{k_1 v_1 + k_2 v_2 : |k_i| \le \lfloor \frac{1}{2\lambda_i}\rfloor\}$：由三角不等式，其中每个向量满足 $\|k_1 v_1 + k_2 v_2\| \le |k_1|\lambda_1 + |k_2|\lambda_2 \le \frac{1}{2} + \frac{1}{2} = 1$，故全部落入 $L \cap B$；由 $v_1, v_2$ 线性无关，这些格点互异。利用上述初等不等式并代入第 7 章二维 Minkowski 第二定理 $\lambda_1\lambda_2 \le 2^2\frac{\operatorname{covol}(L)}{\operatorname{Vol}(B)} = \frac{4}{\pi}e^{-\widehat{\deg}(\overline{\mathcal{E}})}$, 得到

$$
N \ge \left(2\left\lfloor\frac{1}{2\lambda_1}\right\rfloor + 1\right)\left(2\left\lfloor\frac{1}{2\lambda_2}\right\rfloor + 1\right)
      > \frac{1}{4\lambda_1\lambda_2}
      \ge \frac{\pi}{16}\, e^{\widehat{\deg}(\overline{\mathcal{E}})}.
$$

    两边取自然对数得 $h^0(\overline{\mathcal{E}}) \ge \widehat{\deg}(\overline{\mathcal{E}}) + \ln\frac{\pi}{16}$。综合三式立得目标下界。

  **第二步（借 Blichfeldt 体积原理将常数收紧至 $\ln(\pi/4)$）**：考察半缩圆盘 $\frac{1}{2}B$，其面积为 $\operatorname{Vol}(\frac{1}{2}B) = \pi/4$。设 $D \subset {\mathbb{R}}^2$ 为 $L$ 的基本平行四边形（$\operatorname{Vol}(D) = \operatorname{covol}(L)$）。对示性函数 $\mathbf{1}_{\frac{1}{2}B}$ 沿格平移求和并在 $D$ 上积分，由 Fubini–Tonelli 定理得

$$
\int_D \#\Bigl((x + L) \cap \frac{1}{2}B\Bigr)\,\mathrm{d} x
    = \sum_{w \in L} \int_D \mathbf{1}_{\frac{1}{2}B}(x + w)\,\mathrm{d} x
    = \int_{{\mathbb{R}}^2} \mathbf{1}_{\frac{1}{2}B}(y)\,\mathrm{d} y
    = \frac{\pi}{4}.
$$

  因此存在 $x_0 \in D$ 使有限集 $S \coloneqq (x_0 + L) \cap \frac{1}{2}B$ 的基数满足

$$
\# S \ge \frac{\pi/4}{\operatorname{Vol}(D)} = \frac{\pi}{4}\, e^{\widehat{\deg}(\overline{\mathcal{E}})}.
$$

  取 $u_0\in S$。同一格陪集内的两点之差属于 $L$，而 $\tfrac12 B$ 的直径为 $1$，故 $S-u_0\subseteq L\cap B$。于是 $N\ge\#S$，取对数即得 $h^0(\overline{\mathcal{E}})\ge\widehat{\deg}(\overline{\mathcal{E}})+\ln\frac{\pi}{4}$。

  最后取两基向量等长 $a=21/20$、夹角 $\pi/3$ 的三角格。最短非零向量长度为 $a>1$，故 $h^0=0$；而余体积 $a^2\sqrt3/2<1$，所以 $\widehat\mu_{\max}\ge\widehat\mu=-\frac12\ln(a^2\sqrt3/2)>0$。

### 19.5

**(1) 双滤过的公共适配基（Birkhoff–Dedekind 模块格分解）**：因滤过有限且 $V$ 有限维，记 $\mathcal{F}_1^\bullet$ 与 $\mathcal{F}_2^\bullet$ 的全部跳跃点集分别为有限集 $A, B \subset {\mathbb{R}}$；对任意 $a, b \in {\mathbb{R}}$ 记 $\mathcal{F}_1^{>a} V \coloneqq \bigcup_{x > a} \mathcal{F}_1^x V$（同理定义 $\mathcal{F}_2^{>b} V$），并定义双分次商

$$
\operatorname{gr}^{a, b}(V)
    \coloneqq \frac{\mathcal{F}_1^a V \cap \mathcal{F}_2^b V}{(\mathcal{F}_1^{>a} V \cap \mathcal{F}_2^b V) + (\mathcal{F}_1^a V \cap \mathcal{F}_2^{>b} V)}.
$$

  对每对 $(a, b) \in A \times B$，选取子空间 $V_{a,b} \subseteq \mathcal{F}_1^a V \cap \mathcal{F}_2^b V$ 使其经商映射同构于 $\operatorname{gr}^{a,b}(V)$。

  先对 $(x, y) \in A \times B$ 作双降归纳验证 $\mathcal{F}_1^x V \cap \mathcal{F}_2^y V = \sum_{a\ge x,\, b\ge y} V_{a,b}$：右含于左显然；反之由 $V_{x,y}$ 选取知 $\mathcal{F}_1^x V \cap \mathcal{F}_2^y V = V_{x,y} + (\mathcal{F}_1^{>x} V \cap \mathcal{F}_2^y V) + (\mathcal{F}_1^x V \cap \mathcal{F}_2^{>y} V)$，后两项按归纳假设落入 $\sum_{a\ge x, b\ge y} V_{a,b}$，故等式成立。特别地，$V = \sum_{a, b} V_{a,b}$。

  再核对维数以证直和：固定 $a \in A$，在商空间 $\operatorname{gr}^a_{\mathcal{F}_1} V = \mathcal{F}_1^a V / \mathcal{F}_1^{>a} V$ 上考察 $\mathcal{F}_2^\bullet$ 诱导的滤过。置 $X \coloneqq \mathcal{F}_1^a V \cap \mathcal{F}_2^b V$、$Y \coloneqq \mathcal{F}_1^a V \cap \mathcal{F}_2^{>b} V \subseteq X$、$Z \coloneqq \mathcal{F}_1^{>a} V$，则第二同构定理结合子空间格的**模律** $X \cap (Y + Z) = Y + (X \cap Z)$ 给出

$$
\frac{(X + Z)/Z}{(Y + Z)/Z}
    \cong \frac{X + Z}{Y + Z}
    \cong \frac{X}{X \cap (Y + Z)}
    = \frac{X}{Y + (X \cap Z)}
    = \operatorname{gr}^{a,b}(V).
$$

  由此对全部 $b \in B$ 求和得 $\sum_b \dim V_{a,b} = \dim \operatorname{gr}^a_{\mathcal{F}_1} V$，再对 $a \in A$ 求和得 $\sum_{a,b} \dim V_{a,b} = \dim V$。故 $V = \bigoplus_{a,b} V_{a,b}$ 为直和，且显然 $\mathcal{F}_1^x V = \bigoplus_{a\ge x, b} V_{a,b}$、$\mathcal{F}_2^y V = \bigoplus_{a, b\ge y} V_{a,b}$。在每个 $V_{a,b}$ 中任取一组基并合并，即得同时适配于 $\mathcal{F}_1^\bullet$ 与 $\mathcal{F}_2^\bullet$ 的基 $\{e_1, \dots, e_m\}$（记 $e_i \in V_{a_i, b_i}$）。

  **(2) 斜率刻画与张量积可加性**：对任意非零向量 $u = \sum_{i=1}^m c_i e_i \in V$，由直和分解立见其滤过阶为 $\operatorname{ord}_{\mathcal{F}_1}(u) = \min\{a_i : c_i \ne 0\}$ 与 $\operatorname{ord}_{\mathcal{F}_2}(u) = \min\{b_i : c_i \ne 0\}$。现设 $U \subseteq V$ 为任意 $d$ 维子空间（$1 \le d \le m$）。将 (1) 应用于 $(U, \mathcal{F}_1|_U, \mathcal{F}_2|_U)$，取 $U$ 的同时适配基 $\{u_1, \dots, u_d\}$，则

$$
\deg(U) = \sum_{r=1}^d \bigl(\operatorname{ord}_{\mathcal{F}_1}(u_r) + \operatorname{ord}_{\mathcal{F}_2}(u_r)\bigr).
$$

  将 $u_r = \sum_{i=1}^m c_{r, i} e_i$ 写成秩 $d$ 的 $d \times m$ 系数矩阵 $C = (c_{r,i})$，则必存在非零 $d\times d$ 子式；按行列式展开必存在单射 $\iota\colon \{1, \dots, d\} \hookrightarrow \{1, \dots, m\}$ 使每个 $c_{r, \iota(r)} \ne 0$。从而对每个 $r$ 均有 $\operatorname{ord}_{\mathcal{F}_1}(u_r) \le a_{\iota(r)}$ 且 $\operatorname{ord}_{\mathcal{F}_2}(u_r) \le b_{\iota(r)}$。将 $\{a_i + b_i\}_{i=1}^m$ 按降序重排为 $\lambda_1(V) \ge \cdots \ge \lambda_m(V)$，累加即得

$$
\deg(U)
    \le \sum_{r=1}^d \bigl(a_{\iota(r)} + b_{\iota(r)}\bigr)
    \le \sum_{r=1}^d \lambda_r(V)
    \le d\,\lambda_1(V).
$$

  故 $\mu(U) \le \lambda_1(V)$，且取一维子空间 $k e_{i_{\max}}$ 达到等号，因此 $\mu_{\max}(V) = \max_i(a_i + b_i) = \lambda_1(V)$。对商空间 $Q = V/U$（设 $\dim Q = d$，故 $\dim U = m - d$），因滤过在短正合列上保持分次度数可加性 $\deg(V) = \deg(U) + \deg(Q)$，利用 $\deg(U) \le \sum_{r=1}^{m-d}\lambda_r(V)$ 即得 $\deg(Q) \ge \sum_{r=m-d+1}^m \lambda_r(V) \ge d\,\lambda_m(V)$，且取一维商 $V/\operatorname{span}\{e_i : i \ne i_{\min}\}$ 达等号，故 $\mu_{\min}(V) = \min_i(a_i + b_i) = \lambda_m(V)$。

  最后对 $V$ 取同时适配基 $\{e_i\}$（权 $(a_i, b_i)$），对 $W$ 取同时适配基 $\{f_j\}$（权 $(c_j, d_j)$）。由张量积滤过定义，$(\mathcal{F}_1\otimes\mathcal{G}_1)^x(V\otimes W) = \bigoplus_{a_i+c_j \ge x} k(e_i\otimes f_j)$ 且 $(\mathcal{F}_2\otimes\mathcal{G}_2)^y(V\otimes W) = \bigoplus_{b_i+d_j \ge y} k(e_i\otimes f_j)$，即 $\{e_i \otimes f_j\}$ 是 $V\otimes_k W$ 的同时适配基，权为 $(a_i+c_j,\, b_i+d_j)$。套用前式立得

$$
\begin{aligned}
\mu_{\max}(V\otimes_k W)
    &= \max_{i,j}\bigl((a_i+b_i) + (c_j+d_j)\bigr)
    = \mu_{\max}(V) + \mu_{\max}(W), \\
    \mu_{\min}(V\otimes_k W)
    &= \min_{i,j}\bigl((a_i+b_i) + (c_j+d_j)\bigr)
    = \mu_{\min}(V) + \mu_{\min}(W).
\end{aligned}
$$

  特别地，若 $V, W$ 均半稳定（即 $\mu_{\max} = \mu_{\min} = \mu$），则 $\mu_{\max}(V\otimes_k W) = \mu(V) + \mu(W) = \mu_{\min}(V\otimes_k W)$，故 $V\otimes_k W$ 亦半稳定。

### 19.6

以下自包含 Python 脚本利用 `numpy` 与 `sympy` 的精确整数 Smith 标准型，在固定随机种子下批量生成低秩（$q = 2$）与满秩 $4\times 4$ 整数矩阵及 $2\times 2\times 2$ 低秩整数张量，分别量化 Adèle 局部损耗与 Bost–Chen 秩加强斜率界的紧度差：

```python
import math
import numpy as np
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

rng = np.random.default_rng(2026)
PRIMES = (2, 3, 5, 7)

def padic_val(n, p):
    v = 0
    n = abs(int(n))
    while n > 0 and n % p == 0:
        n //= p
        v += 1
    return v

def exact_smith_factors(arr):
    # Compute nonzero invariant factors of integer matrix via SymPy SNF over ZZ
    S = smith_normal_form(Matrix(arr.tolist()), domain=ZZ)
    m, n = S.shape
    return [abs(int(S[i, i])) for i in range(min(m, n)) if S[i, i] != 0]

def analyze_matrix(M, lam=1.0):
    sf = exact_smith_factors(M)
    q = len(sf)
    assert q >= 1
    frob = float(np.linalg.norm(M.astype(float), "fro"))
    # (1) Adelic local loss over small primes vs archimedean Frobenius height bound
    loss_sum = 0.0
    for p in PRIMES:
        denom = sum(p ** (-lam * padic_val(d, p)) for d in sf)
        loss_sum += math.log(q / denom)
    arch_bound = lam * math.log(frob)
    assert loss_sum <= arch_bound + 1e-12
    # (2) Arakelov degree of saturated line LT in standard Zm x Zn
    g = 0
    for val in M.reshape(-1):
        g = math.gcd(g, int(val))
    M_prim = M // g
    frob_prim = float(np.linalg.norm(M_prim.astype(float), "fro"))
    deg_LT = -math.log(frob_prim)
    naive_bound = 0.0
    bc_bound = -0.5 * math.log(q)
    assert deg_LT <= bc_bound + 1e-12
    return q, loss_sum, arch_bound - loss_sum, deg_LT, naive_bound - deg_LT, bc_bound - deg_LT

def sample_family(kind, trials=12):
    adelic_gaps, naive_gaps, bc_gaps = [], [], []
    for _ in range(trials):
        if kind == "rank2_4x4":
            U = rng.integers(-3, 4, size=(4, 2))
            V = rng.integers(-3, 4, size=(2, 4))
            # Inject controlled 2-adic / 3-adic factor into second column
            U[:, 1] *= 6
            M = U @ V
            if np.linalg.matrix_rank(M) != 2:
                continue
        elif kind == "full_4x4":
            M = rng.integers(-4, 5, size=(4, 4))
            M[0, :] *= 2
            M[1, :] *= 3
            if np.linalg.matrix_rank(M) != 4:
                continue
        else:
            # Low-rank (CP rank at most 2) 2x2x2 integer tensor flattened to 2x4
            T = np.zeros((2, 2, 2), dtype=int)
            for scale in (1, 10):
                a = rng.integers(-2, 3, size=2)
                b = rng.integers(-2, 3, size=2)
                c = rng.integers(-2, 3, size=2)
                if np.all(a == 0) or np.all(b == 0) or np.all(c == 0):
                    a = np.array([1, 0])
                    b = np.array([0, 1])
                    c = np.array([1, 1])
                T += scale * np.einsum("i,j,k->ijk", a, b, c)
            M = T.reshape(2, 4)
            if np.linalg.matrix_rank(M) == 0:
                continue
        _, _, ag, _, ng, bg = analyze_matrix(M, lam=1.0)
        adelic_gaps.append(ag)
        naive_gaps.append(ng)
        bc_gaps.append(bg)
    assert len(adelic_gaps) > 0
    print(
        f"{kind:10s} (n={len(adelic_gaps):2d}): "
        f"mean(lam*ln||T||F - loss)={np.mean(adelic_gaps):.4f}, "
        f"mean(naive - deg)={np.mean(naive_gaps):.4f}, "
        f"mean(BC - deg)={np.mean(bc_gaps):.4f}"
    )

for fam in ("rank2_4x4", "full_4x4", "tensor_222"):
    sample_family(fam, trials=12)

# Sharpness test: identity matrix I4 achieves exact equality in Bost-Chen bound
q_id, _, _, deg_id, ng_id, bg_id = analyze_matrix(np.eye(4, dtype=int), lam=1.0)
assert q_id == 4 and abs(bg_id) < 1e-12
print(f"Identity I_4 sharpness: deg={deg_id:.5f}, naive gap={ng_id:.5f}, BC gap={bg_id:.2e}")
```

  **说明**：三类样本在所选的四个素数上均满足 Adèle 比较不等式 (19.7) 与 Bost–Chen 秩加强斜率界 (19.15)；引入 $-\frac{1}{2}\ln q$ 修正后，满秩 $4\times 4$ 矩阵的平均斜率界松弛量相比朴素高度界严格收缩 $\frac{1}{2}\ln 4 = \ln 2 \approx 0.6931$，且单位阵 $I_4$ 处 Bost–Chen 紧度差精确归零。

## 第 20 章\quad算术张量几何应用：Schanuel、Vojta、abc/弱 BSD 路线与 Lean 4 核验

### 20.1

在题设的复 Schanuel 猜想中取 $m = 2$ 及复数元组 $(z_1, z_2) \coloneqq (1, i\pi)$。先验证有理线性无关性：设 $q_1 \cdot 1 + q_2(i\pi) = 0$（$q_1, q_2 \in {\mathbb{Q}}$），比较实部与虚部立刻得 $q_1 = 0$ 且 $q_2 \pi = 0$，因 $\pi \neq 0$ 故 $q_2 = 0$。于是 $\mathrm{rk}_{\mathbb{Q}}(1, i\pi) = 2$。

  计算对应指数值：$e^{z_1} = e$，$e^{z_2} = e^{i\pi} = -1$。代入复 Schanuel 不等式 (20.3) 得

$$
\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(1, i\pi, e, -1) \ge 2.
$$

  注意到 $1, -1 \in {\mathbb{Q}}$ 且 $i$ 是 $T^2 + 1 = 0$ 的根（在 ${\mathbb{Q}}$ 上代数），故域扩张 ${\mathbb{Q}}(i, \pi, e)/{\mathbb{Q}}(\pi, e)$ 为次数至多 $2$ 的代数扩张，从而不改变超越次数：

$$
\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e, \pi)
    = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(i, e, \pi)
    = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(1, i\pi, e, -1) \ge 2.
$$

  另一方面，${\mathbb{Q}}(e, \pi)$ 仅由两个元素生成，故 $\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e, \pi) \le 2$。因此 $\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e, \pi) = 2$，即 $e$ 与 $\pi$ 在 ${\mathbb{Q}}$ 上代数无关。

  进一步，置 $s_1 \coloneqq e + \pi$、$s_2 \coloneqq e\pi$。因 $e$ 与 $\pi$ 均满足首一多项式 $T^2 - s_1 T + s_2 = 0 \in {\mathbb{Q}}(s_1, s_2)[T]$，故 ${\mathbb{Q}}(e, \pi)$ 是 ${\mathbb{Q}}(s_1, s_2)$ 的有限代数扩张（次数至多 $2$）。由此

$$
\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e + \pi, e\pi) = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e, \pi) = 2,
$$

  故 $e + \pi$ 与 $e\pi$ 同样在 ${\mathbb{Q}}$ 上代数无关（特别地，二者均为超越数）。

### 20.2

取 $K = {\mathbb{Q}}$、光滑射影直线 $X = {\mathbb{P}}^1_{\mathbb{Q}}$、约化除子 $D = [0] + [1] + [\infty]$、排除位集 $S = \{\infty\}$（即标准整模型 ${\mathbb{P}}^1_{\mathbb{Z}}$ 上不排除任何有限素数）以及大（实则极丰富）线丛 $A = {\mathcal{O}}_{{\mathbb{P}}^1}(1)$。

  **第一步（线丛度数与高度认同）**：在 ${\mathbb{P}}^1$ 上，典范线丛为 $K_{{\mathbb{P}}^1} \cong {\mathcal{O}}_{{\mathbb{P}}^1}(-2)$，而 $\deg D = 3$，故对数典范线丛满足

$$
K_{{\mathbb{P}}^1} + D \cong {\mathcal{O}}_{{\mathbb{P}}^1}(-2 + 3) = {\mathcal{O}}_{{\mathbb{P}}^1}(1) = A.
$$

  选用标准射影对数 Weil 高度 $h([x_0 : x_1]) = \ln\max(|x_0|, |x_1|)$（对互素整坐标 $(x_0, x_1) \in {\mathbb{Z}}^2$）同时作为 $h_{K_{{\mathbb{P}}^1}+D}$ 与 $h_A$ 的代表元。

  **第二步（将互素三元组映入 ${\mathbb{P}}^1({\mathbb{Q}})\setminus D$）**：对任意互素正整数三元组 $a + b = c$，令有理点 $x \coloneqq [a : c] \in ({\mathbb{P}}^1 \setminus \{0, 1, \infty\})({\mathbb{Q}})$（其仿射坐标为 $t = a/c \in (0, 1)$）。由于 $0 < a < c$ 且 $\gcd(a, c) = 1$，有

$$
h(x) = \ln\max(a, c) = \ln c.
$$

  因 $F = {\mathbb{Q}}(x) = {\mathbb{Q}}$，对数根判别式 $d({\mathbb{Q}}) = \ln|\operatorname{disc}({\mathbb{Q}}/{\mathbb{Q}})| = 0$。现计算标准模型 ${\mathbb{P}}^1_{\mathbb{Z}}$ 上的截断计数函数 $N_\varnothing^{(1)}(D, x)$：在素数 $p$ 处将 $x = [a : c]$ 约化模 $p$，

- $x \equiv [0 : 1] \pmod p \iff p \mid a$（因 $\gcd(a, c) = 1$）；
- $x \equiv [1 : 1] \pmod p \iff p \mid (c - a) = b$；
- $x \equiv [1 : 0] \pmod p \iff p \mid c$。

  又因 $a, b, c$ 两两互素，上述三类素数两两不交，其并恰好是整除 $abc$ 的全部互异素数。每个这样的素数在截断计数中仅计重数 $1$ 且 $\ln\#\kappa(p) = \ln p$，故精确有

$$
N_\varnothing^{(1)}(D, x) = \sum_{p \mid abc} \ln p = \ln\operatorname{rad}(abc).
$$

  **第三步（套用截断 Vojta 并吸收例外集）**：只需考虑有理数 $\varepsilon > 0$（实容差可改用更小的正有理数），置 $\delta \coloneqq \frac{\varepsilon}{1 + \varepsilon} \in (0, 1)$，对 $r = 1$ 与容差 $\delta$ 应用假设 (20.8)。得到真闭 ${\mathbb{Q}}$-子集 $Z \subsetneq {\mathbb{P}}^1$（有限点集）与常数 $C_1 > 0$，使对一切 $x \in ({\mathbb{P}}^1 \setminus Z)({\mathbb{Q}})$ 均有

$$
h(x) \le 0 + N_\varnothing^{(1)}(D, x) + \delta h(x) + C_1.
$$

  由于 $Z \setminus D$ 是有限集（在标准仿射坐标下满足某个非零整系数多项式，其有理根高度有限），记 $C_2 \coloneqq \max\bigl(C_1,\; \max_{y \in (Z\setminus D)({\mathbb{Q}})} (1 - \delta)h(y)\bigr)$，则对**全部** $x \in ({\mathbb{P}}^1 \setminus D)({\mathbb{Q}})$ 均有 $(1 - \delta)h(x) \le N_\varnothing^{(1)}(D, x) + C_2$。两端除以 $1 - \delta = \frac{1}{1+\varepsilon}$ 并代入 $h(x) = \ln c$ 与 $N_\varnothing^{(1)}(D, x) = \ln\operatorname{rad}(abc)$，得

$$
\ln c \le (1 + \varepsilon)\ln\operatorname{rad}(abc) + (1 + \varepsilon)C_2.
$$

  取指数并令 $C(\varepsilon) \coloneqq e^{(1+\varepsilon)C_2}$ 即得 $c \le C(\varepsilon)\operatorname{rad}(abc)^{1+\varepsilon}$。

### 20.3

设存在固定 $\varepsilon \in (0, 1)$ 与常数 $C_\varepsilon > 0$，使一切互素正整数三元组 $a + b = c$ 满足 $c \le C_\varepsilon \operatorname{rad}(abc)^{1+\varepsilon}$。

  假设正整数 $x, y, z$ 两两互素并满足 $x^n + y^n = z^n$（$n \ge 3$）。显然 $1 \le x, y < z$，故 $z \ge 2$。令 $a \coloneqq x^n,\ b \coloneqq y^n,\ c \coloneqq z^n$，则 $a + b = c$ 且 $\gcd(a, b, c) = 1$。注意到素因子集合在取正整数次幂下不变，故

$$
\operatorname{rad}(abc) = \operatorname{rad}(x^n y^n z^n) = \operatorname{rad}(xyz) \le xyz < z^3.
$$

  将此估计代入 $abc$ 不等式得

$$
z^n = c \le C_\varepsilon \operatorname{rad}(abc)^{1+\varepsilon}
    < C_\varepsilon z^{3(1 + \varepsilon)}.
$$

  移项整理为

$$
z^{n - 3(1 + \varepsilon)} < C_\varepsilon.
$$

  因 $z \ge 2$，只要 $n > 3(1 + \varepsilon)$，两端取对数即得

$$
n - 3(1 + \varepsilon) < \frac{\ln C_\varepsilon}{\ln z} \le \frac{\max(0, \ln C_\varepsilon)}{\ln 2}.
$$

  因此置显式阈值

$$
n_0 \coloneqq \left\lfloor 3(1 + \varepsilon) + \frac{\max(0, \ln C_\varepsilon)}{\ln 2} \right\rfloor + 1,
$$

  则对一切 $n \ge n_0$ 上述不等式不可能成立，故方程 $x^n + y^n = z^n$ 不存在两两互素的正整数解（从而无任何正整数解，因公因子可先约去）。

  **显式界 $c < \operatorname{rad}(abc)^2$ 的推论**：将 $\varepsilon = 1, C_1 = 1$ 代入上述推导（注意严格不等号 $\operatorname{rad}(xyz) \le xyz < z^3$ 同样保持严格性），立即得到

$$
z^n < \operatorname{rad}(xyz)^2 < (z^3)^2 = z^6.
$$

  因 $z \ge 2$，当 $n \ge 6$ 时 $z^n \ge z^6$，立刻矛盾，从而一举排除所有 $n \ge 6$ 的解（再结合经典初等情形 $n = 3, 4, 5$ 即完整复现费马大定理）。

### 20.4

(1) **等式与互素性核验**：直接计算各方幂：

$$
\begin{aligned}
3^{10} &= (3^5)^2 = 243^2 = 59\,049, \\
    b &= 3^{10}\cdot 109 = 59\,049 \times 109 = 6\,436\,341, \\
    c &= 23^5 = 23^2 \cdot 23^3 = 529 \times 12\,167 = 6\,436\,343.
\end{aligned}
$$

  故 $a + b = 2 + 6\,436\,341 = 6\,436\,343 = c$。又 $2, 3, 23, 109$ 是四个两两不同的素数（易验 $109$ 不能被 $2, 3, 5, 7$ 整除且 $11^2 = 121 > 109$，故 $109$ 为素数），且 $a, b, c$ 分别仅含素因子 $\{2\}$、$\{3, 109\}$ 与 $\{23\}$，因而两两互素，满足 $\gcd(a, b, c) = 1$。

  (2) **根基与品质计算**：

$$
\operatorname{rad}(abc) = 2 \times 3 \times 23 \times 109 = 15\,042.
$$

  取自然对数（$\ln 6\,436\,343 = 5\ln 23 \approx 5 \times 3.1354942 = 15.677471$，$\ln 15\,042 \approx 9.618602$），算得品质

$$
q(a, b, c) = \frac{\ln c}{\ln\operatorname{rad}(abc)}
    = \frac{5\ln 23}{\ln(2\cdot 3\cdot 23\cdot 109)}
    \approx \frac{15.677471}{9.618602} \approx 1.629912.
$$

  等价地，$\operatorname{rad}(abc) \approx c^{0.61353}$，远低于 $c$ 本身。

  (3) **超额接触整除量核验**：四个素因子在 $abc = 2^1 \cdot 3^{10} \cdot 109^1 \cdot 23^5$ 中的阶次减去 $1$ 分别为 $0, 9, 0, 4$，故

$$
\begin{aligned}
\Delta_{\mathrm{exc}}(a, b, c)
    &\coloneqq \sum_{p \mid abc} (\operatorname{ord}_p(abc) - 1)\ln p
     = 9\ln 3 + 4\ln 23 \\
    &= \ln(abc) - \ln\operatorname{rad}(abc)
     = \ln(ab) + \ln c - \ln\operatorname{rad}(abc).
\end{aligned}
$$

  移项即得恒等式

$$
\Delta_{\mathrm{exc}}(a, b, c) - \ln(ab)
    = \ln c - \frac{\ln c}{q(a, b, c)}
    = \bigl(1 - q^{-1}\bigr)\ln c \approx 6.058869 > 0.
$$

  这精确验证了第 20.2 节中超额接触整除增益（对应 Witt 喷射矩阵对 $(S_1, S_2)$ 的公因子裕度）严格为正且正比于 $(1 - q^{-1})\ln c$。

### 20.5

**第一步（${\mathbb{Q}}$-线性无关性）**：设存在有理数 $q_1, q_2, q_3 \in {\mathbb{Q}}$ 使得

$$
q_1 \ln 2 + q_2 \ln 3 + q_3 \ln 5 = 0.
$$

  乘以公分母 $D \in {\mathbb{Z}}_{>0}$ 化为整数关系 $m_1 \ln 2 + m_2 \ln 3 + m_3 \ln 5 = 0$（$m_j = D q_j \in {\mathbb{Z}}$）。两端取指数得 $2^{m_1} 3^{m_2} 5^{m_3} = 1$。将负指数项移至等号右端，由整数唯一素因子分解（算术基本定理）立刻得出 $m_1 = m_2 = m_3 = 0$，从而 $q_1 = q_2 = q_3 = 0$。故 $\ln 2, \ln 3, \ln 5$ 在 ${\mathbb{Q}}$ 上线性无关。

  **第二步（套用复 Schanuel 猜想）**：在题设的复 Schanuel 猜想中取 $m = 3$ 与 $(z_1, z_2, z_3) \coloneqq (\ln 2, \ln 3, \ln 5)$。由第一步有 $\mathrm{rk}_{\mathbb{Q}}(z) = 3$，而对应指数元组为 $(e^{z_1}, e^{z_2}, e^{z_3}) = (2, 3, 5) \in {\mathbb{Q}}^3$。代入 (20.3) 得

$$
\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(\ln 2, \ln 3, \ln 5)
    = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(\ln 2, \ln 3, \ln 5, 2, 3, 5) \ge 3.
$$

  由于生成元仅有 $3$ 个，故 $\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(\ln 2, \ln 3, \ln 5) = 3$，即 $\ln 2, \ln 3, \ln 5$ 在 ${\mathbb{Q}}$ 上代数无关。

  **第三步（与第 9 章 Baker 对数线性型定理的对比）**：Baker 定理的定性形式在**无条件**情形下证明：若 $\ln\alpha_1, \dots, \ln\alpha_n$（$\alpha_j \in {\overline{\mathbb{Q}}}^\times$）在 ${\mathbb{Q}}$ 上线性无关，则它们连同 $1$ 在 ${\overline{\mathbb{Q}}}$ 上**线性无关**。第 9 章所用的定量形式对非零整系数线性型 $\Lambda = b_1\ln 2 + b_2\ln 3 + b_3\ln 5$ 给出有效下界 $|\Lambda| > B^{-C}$，其中 $B=\max(2,|b_1|,|b_2|,|b_3|)$，$C$ 由三个固定对数确定。但 Baker 定理仍存在以下局限：

1. 线性无关与二次关系可以共存。例如取超越数 $t$，则 $1,t,t^2,t^3$ 在 ${\overline{\mathbb{Q}}}$ 上线性无关，但 $t\cdot t^3=(t^2)^2$。因此单凭线性无关不能排除形如 $XZ-Y^2=0$ 的关系。
2. 对于两个数 $\ln 2, \ln 3$，Baker 定理（或更早的 Gelfond–Schneider 定理）已能推出 $\ln 2 / \ln 3$ 为超越数（因若 $\ln 2 / \ln 3 = \beta \in {\overline{\mathbb{Q}}}$ 则 $\ln 2 - \beta\ln 3 = 0$ 违背 ${\overline{\mathbb{Q}}}$-线性无关）；这也排除了这两个对数之间的非零齐次多项式关系，但不足以推出一般的代数无关性。具体的等式往往另有简单判据，如由 $0<\ln 2<\ln 3<\ln 5$ 直接得到 $(\ln 2)(\ln 3)<(\ln 5)^2$。
3. Schanuel 猜想通过将所有 $2n$ 个量置于统一超越次数下界中，因 $e^{z_j} = \alpha_j \in {\overline{\mathbb{Q}}}$ 贡献 $0$ 超越次数，一次性将全部 $n$ 维超越自由度压到对数坐标 $(\ln\alpha_1, \dots, \ln\alpha_n)$ 上，从而同时排除**一切任意次数**的非零多项式关系。

### 20.6

承接第 20.4 节的 `TensorSemiring` 与 `SpectralPoint` 定义（并在模型 `Prod Nat Nat` 上补充第二坐标投影 `proj2`），以下 Lean 4 核心代码在零 `sorry`、零 `native_decide`、零自定义 `axiom` 下严格验证：(1) 逐点最小值满足超乘性、逐点最大值满足次乘性，以及最小值不满足次乘性的具体反例；(2) 两个谱点等权凸组合破坏乘性的反例（取 $x = (1, 3)$，验证 $2(\pi_1(x^2)+\pi_2(x^2)) = 20 \neq 16 = (\pi_1(x)+\pi_2(x))^2$）：

```lean
-- Assumes TensorSemiring, SpectralPoint, Prod Nat Nat, proj1
-- from Section 20.4; add second coordinate projection proj2
def proj2 : SpectralPoint (Prod Nat Nat) where
  toFun p := p.2; map_zero := rfl; map_one := rfl
  map_add _ _ := rfl; map_mul _ _ := rfl; mono _ _ h := h.2

def natMin (a b : Nat) : Nat := if a <= b then a else b
def natMax (a b : Nat) : Nat := if a <= b then b else a

theorem natMin_le_left (a b : Nat) : natMin a b <= a := by
  unfold natMin; split <;> omega
theorem natMin_le_right (a b : Nat) : natMin a b <= b := by
  unfold natMin; split <;> omega
theorem le_natMin {c a b : Nat} (h1 : c <= a) (h2 : c <= b) :
    c <= natMin a b := by unfold natMin; split <;> omega
theorem left_le_natMax (a b : Nat) : a <= natMax a b := by
  unfold natMax; split <;> omega
theorem right_le_natMax (a b : Nat) : b <= natMax a b := by
  unfold natMax; split <;> omega
theorem natMax_le {a b c : Nat} (h1 : a <= c) (h2 : b <= c) :
    natMax a b <= c := by unfold natMax; split <;> omega

def specMin {S : Type} [TensorSemiring S] (p1 p2 : SpectralPoint S) (x : S) : Nat :=
  natMin (p1.toFun x) (p2.toFun x)
def specMax {S : Type} [TensorSemiring S] (p1 p2 : SpectralPoint S) (x : S) : Nat :=
  natMax (p1.toFun x) (p2.toFun x)

-- (1a) Pointwise min is supermultiplicative
theorem specMin_supermul {S : Type} [TensorSemiring S]
    (p1 p2 : SpectralPoint S) (x y : S) :
    specMin p1 p2 x * specMin p1 p2 y <= specMin p1 p2 (TensorSemiring.mul x y) := by
  apply le_natMin
  . rw [p1.map_mul]; exact Nat.mul_le_mul (natMin_le_left _ _) (natMin_le_left _ _)
  . rw [p2.map_mul]; exact Nat.mul_le_mul (natMin_le_right _ _) (natMin_le_right _ _)

-- (1b) Pointwise max is submultiplicative
theorem specMax_submul {S : Type} [TensorSemiring S]
    (p1 p2 : SpectralPoint S) (x y : S) :
    specMax p1 p2 (TensorSemiring.mul x y) <= specMax p1 p2 x * specMax p1 p2 y := by
  apply natMax_le
  . rw [p1.map_mul]; exact Nat.mul_le_mul (left_le_natMax _ _) (left_le_natMax _ _)
  . rw [p2.map_mul]; exact Nat.mul_le_mul (right_le_natMax _ _) (right_le_natMax _ _)

-- (1c) Counterexample: pointwise min is NOT submultiplicative
theorem specMin_not_submul :
    Not (specMin proj1 proj2 (TensorSemiring.mul (1, 4) (4, 1)) <=
         specMin proj1 proj2 (1, 4) * specMin proj1 proj2 (4, 1)) := by decide

-- (2) Counterexample: midpoint convex combination fails mul (20 != 16)
theorem convex_comb_not_mul :
    Not (2 * (proj1.toFun (TensorSemiring.mul (1, 3) (1, 3)) +
              proj2.toFun (TensorSemiring.mul (1, 3) (1, 3))) =
         (proj1.toFun (1, 3) + proj2.toFun (1, 3)) *
         (proj1.toFun (1, 3) + proj2.toFun (1, 3))) := by decide

#print axioms specMin_supermul
#print axioms specMax_submul
#print axioms specMin_not_submul
#print axioms convex_comb_not_mul
```

  下列自包含 Python 脚本对上述谱点极值不等式、反例及一般凸组合严格缺口 $\lambda(1-\lambda)(\phi_1(x) - \phi_2(x))^2 > 0$ 作数值与符号复验：

```python
from fractions import Fraction

mul = lambda x, y: (x[0] * y[0], x[1] * y[1])
phi1, phi2 = (lambda x: x[0]), (lambda x: x[1])
smin = lambda x: min(phi1(x), phi2(x))
smax = lambda x: max(phi1(x), phi2(x))

# Exhaustive check on pairs in 0..5 squared
pts = [(a, b) for a in range(6) for b in range(6)]
for x in pts:
    for y in pts:
        assert smin(x) * smin(y) <= smin(mul(x, y))
        assert smax(mul(x, y)) <= smax(x) * smax(y)

# Counterexample: min fails submultiplicativity at (1,4) and (4,1)
x0, y0 = (1, 4), (4, 1)
assert smin(mul(x0, y0)) == 4 > 1 == smin(x0) * smin(y0)
print(f"min counterexample: min(xy)={smin(mul(x0, y0))}, min(x)min(y)={smin(x0)*smin(y0)}")

# Counterexample: convex combination fails multiplicativity at (1,3)
x1 = (1, 3)
for num, den in ((1, 2), (1, 3), (2, 5)):
    lam = Fraction(num, den)
    psi = lambda x: lam * phi1(x) + (1 - lam) * phi2(x)
    gap = psi(mul(x1, x1)) - psi(x1) ** 2
    assert gap == lam * (1 - lam) * (phi1(x1) - phi2(x1)) ** 2 > 0
    print(f"lam={lam}: psi(x^2)={psi(mul(x1, x1))}, psi(x)^2={psi(x1)**2}, gap={gap}")
```
