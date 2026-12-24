# 配套习题全解（第 1–20 章）

## 第 1 章\quadDedekind 整环、局部域与代数数论

### 1.1

**必要性。** 平方数模 $4$ 只取 $0, 1$，故 $a^2 + b^2$ 模 $4$ 只取 $0, 1, 2$。$p$ 为奇数，若 $p = a^2 + b^2$，则 $p \equiv 1 \pmod 4$。

  **充分性。** 设 $p \equiv 1 \pmod 4$。${\mathbb{F}}_p^\times$ 是 $p - 1$ 阶循环群（卷四·第 7.3 节），$4 \mid p - 1$，故有 $4$ 阶元，取其代表 $w \in {\mathbb{Z}}$；$\bar w^2$ 是 $2$ 阶元，而循环群中 $2$ 阶元唯一，即 $-1$，所以 $w^2 \equiv -1 \pmod p$，$\bigl(\frac{-1}p\bigr) = 1$。对 $K = {\mathbb{Q}}(i)$（$d = -1$）应用命题 1.38(1)：$(p) = {\mathfrak{p}}\bar{\mathfrak{p}}$，${\mathfrak{p}} = (p, w + i)$，$\bar{\mathfrak{p}} = (p, w - i)$ 是两个不同的素理想。由定理 1.34，$e_1f_1 + e_2f_2 = 2$，故 $f({\mathfrak{p}}/p) = 1$，由命题 1.21(3)，$\operatorname{N}({\mathfrak{p}}) = p$。${\mathbb{Z}}[i]$ 是主理想整环（例 1.26），写 ${\mathfrak{p}} = (\pi)$，$\pi = a + bi$；由命题 1.21(1)，$a^2 + b^2 = \operatorname{N}_{K/{\mathbb{Q}}}(\pi) = \operatorname{N}({\mathfrak{p}}) = p$。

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

  *与推论 1.44 比较。* 在 ${\mathbb{Q}}$ 中 $|x|_p = p^{-v_p(x)}$，底数 $p = |{\mathbb{Z}}/p|$；在 $k(t)$ 中，$\deg\pi$ 起着 $\log p$ 的作用。当 $k = {\mathbb{F}}_q$ 时 $|k[t]/(\pi)| = q^{\deg\pi}$，自然的规范化是 $|f|_\pi = q^{-\deg\pi\cdot v_\pi(f)}$，$|f|_\infty = q^{\deg f}$，相当于把底数 $e$ 换成 $q$，乘积公式不变。两者的差别在于无穷远位：${\mathbb{Q}}$ 的 $|\cdot|_\infty$ 是阿基米德的，不来自任何素理想；而 $k(t)$ 的一切位都是非阿基米德的，令 $u = 1/t$，则 $k(t) = k(u)$，$v_\infty$ 就是 $k[u]$ 中素元 $u$ 给出的赋值，$\infty$ 与其余的位地位相同。于是 (b)(c) 说明 $k(t)$ 的位与 ${\mathbb{P}}^1_k$ 的闭点一一对应（$\deg\pi$ 是闭点的次数），而乘积公式取对数后成为 $\sum_P\deg(P)\,v_P(f) = 0$，即 ${\mathbb{P}}^1_k$ 上主除子的次数为零（卷四·第 11.3 节）。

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

  最后一行说明同余式 $x^3 \equiv 10 \pmod{3^{12}}$ 有三个解，$16780 = \alpha - 2\cdot 3^{11}$，$193927 = \alpha - 3^{11}$。这是因为 $v_3(\eta) \geq 11$ 时 $(\alpha + \eta)^3 - 10 = 3\alpha^2\eta + 3\alpha\eta^2 + \eta^3$ 被 $3^{12}$ 整除，而 $v_3(\eta) = 11$ 时它恰被 $3^{12}$ 整除，不被 $3^{13}$ 整除。所以另两个解只是模 $3^{12}$ 的近似根，不是任何 $3$ 进根的约化：$|f'(\alpha)|_3 = \frac13 < 1$，模 $p^n$ 的解数不能反映 $p$ 进根的个数。${\mathbb{Q}}_3$ 中 $10$ 的立方根只有 $\alpha$（例 1.49(2)），其模 $3^{12}$ 的约化是 $371074$。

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
  = \beta - 1 - \ln\beta = -\phi(\beta) < 0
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

**二阶矩与方差（Tur\'an 论证）**：展开 $\omega(n)^2 = \sum_{p\mid n} 1 + \sum_{\substack{p,q\mid n \\ p\neq q}} 1$，同样交换求和次序：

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

因 $|M(x) - \ln\ln x| = O(1)$，由 $(a+b)^2\le 2a^2+2b^2$ 得 $\frac{1}{x}\sum_{n\le x}(\omega(n) - \ln\ln x)^2 = O(\ln\ln x)$（更精细的展开显示精确主项恰为 $x\ln\ln x$，由此配合 Chebyshev 不等式立刻推出著名的 Hardy–Ramanujan 正常阶定理：几乎所有 $n$ 均有 $\omega(n) = (1+o(1))\ln\ln n$）。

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

**(2) 等差数列素数密度**：对 $q=4$，特征群仅有 $\chi_0, \chi_{-4}$ 两元素（$\varphi(4)=2$）。按定理 2.11(2)，因 $L(1+it, \chi_{-4}) \neq 0$（对 $t=0$ 更已直接算出 $\pi/4 > 0$），故

$$
\vartheta(x; 4, 1) = \frac{\vartheta_{\chi_0}(x) + \vartheta_{\chi_{-4}}(x)}{2},
  \qquad
  \vartheta(x; 4, 3) = \frac{\vartheta_{\chi_0}(x) - \vartheta_{\chi_{-4}}(x)}{2}.
$$

由 Newman 定理知 $\vartheta_{\chi_0}(x)\sim x$ 且 $\vartheta_{\chi_{-4}}(x) = o(x)$，故 $\pi(x;4,1) \sim \pi(x;4,3) \sim \frac{x}{2\ln x}$。对 $q=3$（特征群 $\{\chi_0, \chi_{-3}\}$，$\varphi(3)=2$）完全同理，得 $\pi(x;3,1)\sim\pi(x;3,2)\sim\frac{x}{2\ln x}$。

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
    res = int(sp.resultant(f, f.diff(), x))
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

最后核验引理 5.7：对 $N \ge 3$（$\ell = \lceil\log_2 N\rceil \ge 2$），置 $B \coloneqq \lfloor 4\ell^2\rfloor$ 与 $L \coloneqq \lceil 9\ell^5\rceil \ge 288 \ge 7$。由于 $\sum_{j=1}^B j = \frac{1}{2}B(B+1) \le 8\ell^4 + 2\ell^2$，乘积 $Q = N\prod_{j=1}^B (N^j - 1)$ 严格小于 $N^{8\ell^4 + 2\ell^2 + 1} \le 2^{8\ell^5 + 2\ell^3 + \ell}$；因 $\ell \ge 2$ 时 $2\ell^3 + \ell < \ell^5$（核验：$\ell = 2$ 时 $18 < 32$），故 $Q < 2^{9\ell^5} \le 2^L \le P_L$，与 $P_L \mid Q$ 产生矛盾。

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
4. 交换得 $b_1=(1,1)$（$2$）、$b_2=(3,2)$（$13$）：$\langle b_1,b_2\rangle = 5$，$\mu = \lfloor 5/2\rceil = 2$（此处 $2.5$ 按最近偶整数或 $3$ 均可：若取 $2$ 得 $(1,0)$，若取 $3$ 得 $(0,-1)$，均一步直达正交基。），取 $\mu=2$ 更新 $b_2 \gets (1, 0)$（范数平方 $1$）。
5. 交换得 $b_1=(1,0)$（$1$）、$b_2=(1,1)$（$2$）：$\langle b_1,b_2\rangle = 1$，$\mu = \lfloor 1/1\rceil = 1$，更新 $b_2 \gets (0, 1)$（范数平方 $1$）。
6. 此时 $\|b_1\|_2 = \|b_2\|_2 = 1$ 且 $\langle b_1, b_2\rangle = 0$，得 $\mu = 0$，算法终止，输出标准正交基 $u = (1, 0)^\top,\ v = (0, 1)^\top$。

验证：$\|u\|_2 = 1 = \lambda_1({\mathbb{Z}}^2)$，$\|v\|_2 = 1 = \lambda_2({\mathbb{Z}}^2)$，夹角 $\theta = \pi/2 \in [\pi/3, 2\pi/3]$，且 $|\langle u, v\rangle| = 0 \le \frac{1}{2}\|u\|_2^2$。注意到每一步的 $b_1, b_2$ 恰对应 $\sqrt{2}$ 的连分数渐近分数序列（$1/1, 3/2, 7/5, 17/12, 24/17$）反演，揭示了二维 Gauss 约简与 Euclid 算法的同构性。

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
- 若 $4 \nmid n$ 且 $n \not\equiv 7\pmod 8$：则 $n \bmod 8 \in \{1, 2, 3, 5, 6\}$。按模 $8$ 分别取初值并令 $t = 1$：$n\equiv 1\Rightarrow (0,0,1)$；$n\equiv 2\Rightarrow (1,1,0)$；$n\equiv 3\Rightarrow (1,1,1)$；$n\equiv 5\Rightarrow (2,1,0)$；$n\equiv 6\Rightarrow (2,1,1)$。每一组均至少有一个奇坐标（如 $z_0 = 1$ 或 $x_0 = 1$），从而满足 $f(z) = z^2 - (nt^2 - x^2 - y^2) \equiv 0\pmod 8$ 且 $|f'(z_0)|_2 = |2z_0|_2 = 1/2$，$|f(z_0)|_2 \le 1/8 < 1/4 = |f'(z_0)|_2^2$。由 Hensel 引理（第 1 章）立即提升为 ${\mathbb{Z}}_2$ 中精确解。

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

由卷六·第 3 章模形式价公式，$\dim_{\mathbb{C}} M_4(\mathrm{SL}_2({\mathbb{Z}})) = 1$，且归一化 Eisenstein 级数 $E_4(\tau) = 1 + 240\sum_{m=1}^\infty \sigma_3(m) q^m$ 亦属 $M_4(\mathrm{SL}_2({\mathbb{Z}}))$ 且常数项为 $1$。故必有恒等式 $\Theta_{E_8}(\tau) = E_4(\tau)$。逐项比较 $q^1, q^2, q^3$ 系数得：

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

设 $\alpha = [a_0; a_1, \dots]$ 的渐近分数为 $p_k/q_k$（分母 $1 = q_0 \le q_1 < q_2 < \cdots$）。若 $\alpha$ 为有理数，只需考虑 $q \le q_N$（末端渐近分数即为 $\alpha$ 本身）；不失一般性设 $p/q \neq \alpha$。假设 $p/q$ 不是任何渐近分数，按 $q$ 的大小选取唯一指标 $k \ge 0$ 使 $q_k \le q < q_{k+1}$。

先验证下界：因 $p/q \neq p_k/q_k$ 且二者为整分数，分子 $|p q_k - p_k q| \ge 1$，故

$$
\left|\frac{p}{q} - \frac{p_k}{q_k}\right| \ge \frac{1}{q q_k}.
$$

又因为 $\alpha$ 严格介于 $p_k/q_k$ 与 $p_{k+1}/q_{k+1}$ 之间，结合连分数行列式 (9.1) 有

$$
\left|\alpha - \frac{p_k}{q_k}\right| < \left|\frac{p_{k+1}}{q_{k+1}} - \frac{p_k}{q_k}\right| = \frac{1}{q_k q_{k+1}}.
$$

现利用 $p/q$ 更靠近 $\alpha$ 的反证法（标准简化：检查 $|q\alpha - p|$ 与 $|q_k\alpha - p_k|$ 的极小性）：因 $q < q_{k+1}$，我们断言必有 $|q\alpha - p| \ge |q_k\alpha - p_k|$。事实上，行列式 $p_{k+1}q_k - p_k q_{k+1} = (-1)^k$ 表明 $(p_k, q_k)$ 与 $(p_{k+1}, q_{k+1})$ 构成 ${\mathbb{Z}}^2$ 的一组基，故唯一存在整数 $u, v$ 使 $p = u p_k + v p_{k+1}$、$q = u q_k + v q_{k+1}$。

- 若 $v = 0$，则 $p = up_k, q = uq_k$，由 $\gcd(p,q)=1$ 得 $u = \pm 1$，故 $p/q = p_k/q_k$，矛盾。
- 若 $u = 0$，则 $q = |v| q_{k+1} \ge q_{k+1}$，与 $q < q_{k+1}$ 矛盾。
- 故 $u \neq 0$ 且 $v \neq 0$。因 $0 < q = uq_k + vq_{k+1} < q_{k+1}$，必有 $u, v$ **异号**。另一方面，由连分数交替性，$r_k \coloneqq q_k\alpha - p_k$ 与 $r_{k+1} \coloneqq q_{k+1}\alpha - p_{k+1}$ 亦异号。故 $ur_k$ 与 $vr_{k+1}$ **同号**，从而

$$
|q\alpha - p| = |u r_k + v r_{k+1}| = |u|\,|r_k| + |v|\,|r_{k+1}| > |r_k| = |q_k\alpha - p_k|.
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

将其展开为指数之和：每个非空子集 $S \subseteq [d]$ 对应指数和 $\beta_S \coloneqq \sum_{j\in S} \alpha_j$。剔除其中所有恰好为零的指数 $\beta_S = 0$（它们与空集项 $1$ 合并为一个正整数 $c_0 \ge 1$，因空集贡献 $1 > 0$ 而任何零和项同样贡献 $+1 > 0$），其余非零互异指数记为 $\beta_1, \dots, \beta_m$，得到

$$
c_0 + \sum_{k=1}^m e^{\beta_k} = 0 \qquad (c_0 \in {\mathbb{Z}}_{>0},\ \beta_k \in {\overline{\mathbb{Q}}}^\times),
$$

且关键对称性是集合 $\{\beta_1, \dots, \beta_m\}$ 对 $\operatorname{Gal}({\overline{\mathbb{Q}}}/{\mathbb{Q}})$ 完全封闭（故其任意对称多项式均属 ${\mathbb{Q}}$）。

选取共同正整数分母 $a \in {\mathbb{Z}}_{>0}$ 使全部 $a\alpha_j$（从而全部 $a\beta_k$）均为代数整数；特别地，置 $h(x) \coloneqq a^m \prod_{k=1}^m (x - \beta_k) \in {\mathbb{Z}}[x]$，记常数项系数 $b \coloneqq a^m \prod_{k=1}^m (-\beta_k) \in {\mathbb{Z}}\setminus\{0\}$。对充分大的素数 $p$，构造辅助多项式

$$
f(x) \coloneqq \frac{x^{p-1}\, h(x)^p}{(p - 1)!}
$$

（次数 $D = mp + p - 1$）与 $F(x) \coloneqq \sum_{j=0}^D f^{(j)}(x)$。与定理 9.5(1) 完全相同，沿着射线 $t \in [0, \beta_k]$ 积分 $\frac{\mathrm{d}}{\mathrm{d} t}(e^{-t}F(t)) = -e^{-t}f(t)$ 并对 $k = 1, \dots, m$ 求和，结合 $c_0 + \sum_{k=1}^m e^{\beta_k} = 0$ 得到

$$
-\underbrace{\Bigl(c_0 F(0) + \sum_{k=1}^m F(\beta_k)\Bigr)}_{\eqqcolon\, I}
  = \underbrace{\sum_{k=1}^m e^{\beta_k}\int_0^{\beta_k} e^{-t} f(t)\,\mathrm{d} t}_{\eqqcolon\, J}.
$$

*整数性与非零性*：因 $h(x) = \prod_{k=1}^m (ax - a\beta_k)$ 中各 $a\beta_k$ 为代数整数，置 $q_k(x) \coloneqq h(x)/(x-\beta_k) = a\prod_{j\neq k}(ax - a\beta_j)$，其任意 $r$ 阶导数在 $\beta_k$ 处含因子 $a^{r+1}$。按 Leibniz 法则展开 $f^{(p+t)}(\beta_k) = p\cdot \frac{(p+t)!}{p!}\bigl(x^{p-1} q_k(x)^p\bigr)^{(t)}\big|_{x=\beta_k}$，因子 $a^p$ 恰好吸收 $x^{p-1}$ 在 $\beta_k$ 处的全部 $a^{-(p-1)}$ 分母并余留正幂 $a^{t+1}$，故 $F(\beta_k) \in p{\mathbb{Z}}[a\beta_k]$。由 $\{\beta_k\}$ 的 Galois 对称性，$\sum_{k=1}^m F(\beta_k)$ 为有理数且属代数整数，因而必是 $p$ 的整数倍。而在 $x = 0$ 处，对 $j \ge p$ 同样有 $p \mid f^{(j)}(0)$，对 $j < p-1$ 为零，仅余 $j = p - 1$ 项 $f^{(p-1)}(0) = h(0)^p = b^p$。故

$$
I \equiv c_0 b^p \pmod p.
$$

选取素数 $p > \max(c_0, |b|)$，即有 $p \nmid I$，故 $I \in {\mathbb{Z}}\setminus\{0\}$ 且 $|I| \ge 1$。

*解析界*：记 $M \coloneqq \max_k |\beta_k|$ 与 $H \coloneqq \max_{|t|\le M}|h(t)|$，沿直线段 $t \in [0, \beta_k]$ 估计得

$$
|J| \le \sum_{k=1}^m e^M \cdot M \cdot \frac{M^{p-1} H^p}{(p - 1)!}
  = m M e^M \cdot \frac{(MH)^p}{(p - 1)!} \xrightarrow{p\to\infty} 0.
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

  **说明**：程序在 $q \le 10^5$ 内清晰再现了代数数与超越数的典型逼近差异：$\sqrt[3]{2}$ 的全部渐近分数品质稳定压在 Roth 极限 $2$ 附近；而 $\pi$ 因出现罕见大偏商 $292$（紧跟 $355/113$ 之后），使 $355/113$ 的有效逼近品质跃升至约 $3.20$（误差仅 $2.67\times 10^{-7}$）。
