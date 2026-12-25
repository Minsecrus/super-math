# 第 5 章 多项式、复数几何与经典不等式

> [!TIP] 连接代数求根、复平面旋转与定量放缩
> 多项式与整数一样拥有带余除法和唯一分解；复数把二维平面上的“旋转与缩放”收编为普通乘法；不等式则把“精确相等”放宽为“可控上下界”。这三条主线分别为卷三第 6–7 章（经典不等式与复分析）与卷四第 7–8 章（域扩张与 Galois 理论）提供核心工具。

## 5.1 一元多项式除法、根与 Vieta 公式

### 5.1.1 多项式带余除法、余数定理与有理根检验

记系数取自 ${\mathbb{Q}}, {\mathbb{R}}$ 或 ${\mathbb{C}}$ 的一元多项式环为 $K[x]$（这里 $K$ 代表任一数域，加减乘除封闭）。对于非零多项式 $f(x) = a_n x^n + \cdots + a_1 x + a_0$（$a_n \neq 0$），称 $n = \deg f$ 为其**次数**（degree），约定 $\deg 0 = -\infty$。

> [!IMPORTANT] 定理 5.1（多项式带余除法）
> 设 $f, g \in K[x]$ 且 $g \neq 0$。则存在**唯一**一对多项式 $q, r \in K[x]$，使得
>
> $$
> f(x) = g(x) q(x) + r(x), \qquad \deg r < \deg g.
> $$

**证明.** **存在性**：若 $\deg f < \deg g$，取 $q = 0, r = f$ 即可。否则设 $f$ 的首项为 $a_n x^n$，$g$ 的首项为 $b_m x^m$（$n \ge m$）。用 $f$ 减去 $\frac{a_n}{b_m} x^{n-m} g(x)$，最高次项 $a_n x^n$ 被消去，余下多项式 $f_1$ 的次数严格小于 $n$。对 $\deg f$ 用强归纳法，写 $f_1 = g q_1 + r$（$\deg r < m$），于是 $f = g\bigl(\frac{a_n}{b_m} x^{n-m} + q_1\bigr) + r$。

  **唯一性**：若 $f = gq_1 + r_1 = gq_2 + r_2$，则 $g(q_1 - q_2) = r_2 - r_1$。若 $q_1 \neq q_2$，左边次数 $\deg g + \deg(q_1 - q_2) \ge \deg g$，而右边次数 $\deg(r_2 - r_1) \le \max(\deg r_1, \deg r_2) < \deg g$，矛盾。故 $q_1 = q_2$ 且 $r_1 = r_2$。 $\blacksquare$

取除式为一次式 $g(x) = x - c$ 时，余数 $r$ 只能是常数。在 $f(x) = (x - c)q(x) + r$ 中代入 $x = c$ 立得**余数定理**：$r = f(c)$。由此得到**因式定理**：

$$
c \text{ 是 } f(x) \text{ 的根（}f(c) = 0\text{）} \iff (x - c) \mid f(x).
$$

直接推论是：次数为 $n \ge 0$ 的非零多项式在 $K$ 中至多有 $n$ 个根（每分解出一个根，次数严格减 $1$）。

此外，计算 $f(c)$ 时不必逐项算幂，可将 $f(x) = a_3 x^3 + a_2 x^2 + a_1 x + a_0$ 改写成嵌套形式 $\bigl((a_3 x + a_2)x + a_1\bigr)x + a_0$。这种从内向外的递推算法称为 **Horner 法则**，计算 $n$ 次多项式仅需 $n$ 次乘法和 $n$ 次加法，顺带也输出除以 $(x - c)$ 的商多项式系数。

对于整系数多项式 $f(x) = a_n x^n + \cdots + a_0$（$a_n, a_0 \neq 0$），**有理根定理**大幅缩小试根范围：若既约分数 $u / v$（$\gcd(u, v) = 1, v \ge 1$）是根，代入并同乘 $v^n$ 得

$$
a_n u^n + a_{n-1} u^{n-1} v + \cdots + a_1 u v^{n-1} + a_0 v^n = 0.
$$

除最后一项外都含因子 $u$，故 $u \mid a_0 v^n$；因 $\gcd(u, v) = 1$，由 Euclid 引理得 $u \mid a_0$。同理除首项外都含因子 $v$，故 $v \mid a_n$。

### 5.1.2 重根与形式导数

若 $(x - c)^m \mid f(x)$ 但 $(x - c)^{m+1} \nmid f(x)$，称 $c$ 是 $f$ 的 $m$ **重根**（$m \ge 2$ 时称为重根）。即使不涉及极限，也可以对多项式定义**形式导数**：$(x^k)' \coloneqq k x^{k-1}$ 并按线性扩展，乘法法则 $(uv)' = u'v + uv'$ 仍可纯代数验证。

若 $f(x) = (x - c)^m h(x)$ 且 $h(c) \neq 0$，求导得

$$
f'(x) = m(x - c)^{m-1} h(x) + (x - c)^m h'(x).
$$

当 $m = 1$ 时 $f'(c) = h(c) \neq 0$；当 $m \ge 2$ 时两项均含 $(x - c)$，故 $f'(c) = 0$。因此：

$$
c \text{ 是 } f \text{ 的重根} \iff f(c) = 0 \text{ 且 } f'(c) = 0.
$$

例如 $f(x) = x^3 - 3x + 2$ 满足 $f(1) = 0$ 且 $f'(x) = 3x^2 - 3$ 满足 $f'(1) = 0$，故 $1$ 至少是二重根；分解确实得到 $(x - 1)^2(x + 2)$。

### 5.1.3 Vieta 公式、对称多项式与代数基本定理直觉

> [!IMPORTANT] 命题 5.2（Vieta 根与系数关系）
> 若 $n$ 次多项式 $f(x) = a_n x^n + a_{n-1} x^{n-1} + \cdots + a_0$（$a_n \neq 0$）在 ${\mathbb{C}}$ 中分解为 $a_n (x - r_1)(x - r_2)\cdots(x - r_n)$（重根按重数重复计数），则第 $k$ 个**初等对称多项式**满足
>
> $$
> e_k(r_1, \dots, r_n) \coloneqq \sum_{1 \le i_1 < \cdots < i_k \le n} r_{i_1} r_{i_2} \cdots r_{i_k} = (-1)^k \frac{a_{n-k}}{a_n} \qquad (1 \le k \le n).
> $$

**证明.** 展开乘积 $\prod_{i=1}^n (x - r_i)$ 时，要凑出 $x^{n-k}$ 项，须从 $n$ 个括号中挑出 $k$ 个贡献 $-r_i$，其余 $n - k$ 个贡献 $x$。全部组合相加得 $(-1)^k e_k(r_1, \dots, r_n) x^{n-k}$。再乘以首系数 $a_n$ 并与 $a_{n-k} x^{n-k}$ 对比系数，即得 $e_k = (-1)^k a_{n-k} / a_n$。 $\blacksquare$

任何在交换变量下不变的多项式（如 $r_1^2 + r_2^2 = e_1^2 - 2e_2$、$r_1^3 + r_2^3 + r_3^3 = e_1^3 - 3e_1 e_2 + 3e_3$）都称为**对称多项式**，并且总能唯一写成初等对称多项式 $e_1, \dots, e_n$ 的多项式（卷四第 7、19 章将系统展开）。

至于为何每个非常数复系数多项式 $f(z)$ 在 ${\mathbb{C}}$ 中都至少分解出一个根（**代数基本定理**，严格证明见卷三第 7 章），可以借助一个直观画面：让点 $z$ 绕原点走一圈半径为 $R$ 的大圆 $|z| = R$。当 $R$ 足够大时，最高次项 $a_n z^n$ 压倒其余低次项，$f(z)$ 的像曲线大致绕原点转 $n$ 圈（把原点死死包在里面）；当 $R$ 缩小到 $0$ 时，整条像曲线连续收缩为一个点 $f(0)$。在连续收缩过程中，曲线必然至少一次穿过原点，对应的点 $z_0$ 便是 $f(z_0) = 0$。

## 5.2 复数代数、极坐标几何与单位根

### 5.2.1 共轭、模长与复数乘法的旋转–缩放几何

复数集 ${\mathbb{C}} \coloneqq \{a + bi \mid a, b \in {\mathbb{R}},\; i^2 = -1\}$ 把每个复数 $z = a + bi$ 与平面点 $(a, b)$ 一一对应。定义其**共轭**（conjugate）$\bar{z} \coloneqq a - bi$（关于实轴翻折）与**模长**（modulus）$|z| \coloneqq \sqrt{a^2 + b^2}$（到原点的距离）。它们满足：

$$
z\bar{z} = |z|^2, \qquad \overline{zw} = \bar{z}\bar{w}, \qquad |zw| = |z|\,|w|, \qquad \frac{1}{z} = \frac{\bar{z}}{|z|^2}\;(z \neq 0).
$$

（模长积性可直接由 $|zw|^2 = zw\overline{zw} = (z\bar{z})(w\bar{w}) = |z|^2|w|^2$ 一行导出。）

把 $(a, b)$ 改写为极坐标 $a = r\cos\theta,\; b = r\sin\theta$（$r = |z| \ge 0$，$\theta = \arg z$ 为**辐角**），得极坐标形式 $z = r(\cos\theta + i\sin\theta)$。若另有 $w = s(\cos\phi + i\sin\phi)$，用和角公式展开乘积：

$$
\begin{aligned}
zw &= rs\bigl[(\cos\theta\cos\phi - \sin\theta\sin\phi) + i(\sin\theta\cos\phi + \cos\theta\sin\phi)\bigr] \\
     &= rs\bigl(\cos(\theta + \phi) + i\sin(\theta + \phi)\bigr).
\end{aligned}
$$

几何含义极为清晰：**复数相乘 = 模长相乘 + 辐角相加**（先缩放 $s$ 倍，再逆时针旋转 $\phi$）。特别地，乘以 $i$ 就是逆时针旋转 $90^\circ$。

![矢量示意图](./figures/tikz-0378384bd9.svg)

### 5.2.2 de Moivre 定理与 $n$ 次单位根

将上述乘法法则反复应用 $n$ 次（再用负指数定义倒数），即得 **de Moivre 定理**：对任意整数 $n \in {\mathbb{Z}}$ 与实数 $\theta$，

$$
(\cos\theta + i\sin\theta)^n = \cos(n\theta) + i\sin(n\theta).
$$

（例如令 $n = 3$ 展开左端并比较实虚部，一行就能得出三倍角公式 $\cos 3\theta = 4\cos^3\theta - 3\cos\theta$ 与 $\sin 3\theta = 3\sin\theta - 4\sin^3\theta$。）

据此解方程 $z^n = 1$（$n \ge 1$）：设 $z = r(\cos\theta + i\sin\theta)$，则 $r^n = 1 \implies r = 1$，且 $n\theta = 2k\pi$（$k \in {\mathbb{Z}}$）。取互不相同的 $n$ 个辐角得到全部 $n$ 个**$n$ 次单位根**（roots of unity）：

$$
\omega_k \coloneqq \cos\frac{2k\pi}{n} + i\sin\frac{2k\pi}{n} = \omega^k \qquad (k = 0, 1, \dots, n - 1),
$$

其中 $\omega \coloneqq \omega_1$。它们均匀分布在单位圆周上，组成一个以 $1$ 为顶点的**正 $n$-边形**。由于 $z^n - 1 = (z - 1)(1 + z + \cdots + z^{n-1})$，当 $n \ge 2$ 时所有 $n$ 次单位根之和满足 $1 + \omega + \omega^2 + \cdots + \omega^{n-1} = 0$（几何意义：正 $n$-边形的重心恰在原点）。

### 5.2.3 复平面上的直线、圆与简单轨迹

复数模长把许多平面几何轨迹写得十分紧凑：

- **圆**：$|z - z_0| = r$（$r > 0$）表示以 $z_0$ 为圆心、$r$ 为半径的圆；
- **垂直平分线**：$|z - a| = |z - b|$（$a \neq b$）表示线段 $ab$ 的中垂线；一般直线均可写成 $\bar{c} z + c \bar{z} = d$（$c \neq 0, d \in {\mathbb{R}}$）；
- **Apollonius 圆**：当 $k > 0$ 且 $k \neq 1$ 时，轨迹 $|z - a| = k|z - b|$ 是一个圆（将两边平方展开 $|z|^2 - 2\operatorname{Re}(\bar{a}z) + |a|^2 = k^2(|z|^2 - 2\operatorname{Re}(\bar{b}z) + |b|^2)$，除以 $1 - k^2$ 后配方即可确认圆心与半径，见习题 5.4）。

## 5.3 经典初等不等式引擎

### 5.3.1 三角不等式与均值不等式链

对任意复数（或向量）$u, v$，**三角不等式**指出 $|u + v| \le |u| + |v|$，以及反向形式 $\bigl||u| - |v|\bigr| \le |u - v|$。代数验证只需两边平方：$|u + v|^2 = |u|^2 + 2\operatorname{Re}(u\bar{v}) + |v|^2 \le |u|^2 + 2|u||v| + |v|^2 = (|u| + |v|)^2$（取等条件为 $u, v$ 同向或至少一个为 $0$）。

对正实数 $x_1, x_2, \dots, x_n > 0$，定义四种均值：

$$
\begin{aligned}
\mathrm{HM} &\coloneqq \frac{n}{\sum_{i=1}^n 1/x_i}, &
  \mathrm{GM} &\coloneqq \left(\prod_{i=1}^n x_i\right)^{1/n}, \\
  \mathrm{AM} &\coloneqq \frac{1}{n}\sum_{i=1}^n x_i, &
  \mathrm{QM} &\coloneqq \sqrt{\frac{1}{n}\sum_{i=1}^n x_i^2}.
\end{aligned}
$$

> [!IMPORTANT] 定理 5.3（均值不等式链）
> 对任意正实数 $x_1, \dots, x_n > 0$，恒有
>
> $$
> \mathrm{HM} \le \mathrm{GM} \le \mathrm{AM} \le \mathrm{QM},
> $$
>
>   且任一处等号成立当且仅当 $x_1 = x_2 = \cdots = x_n$。

**证明.** 核心是证明 **AM–GM 不等式** $\mathrm{GM} \le \mathrm{AM}$，这里采用经典的 **Cauchy 前向–后向归纳法**：

1. $n = 2$ 时，由 $(\sqrt{x_1} - \sqrt{x_2})^2 \ge 0$ 立得 $\frac{x_1 + x_2}{2} \ge \sqrt{x_1 x_2}$，等号成立当且仅当 $x_1 = x_2$。
2. **前向倍增（$n \implies 2n$）**：假设对 $n$ 个正数成立。面对 $2n$ 个正数，先两两分组套用 $n = 2$ 的情形，再对产生的 $n$ 个均值套用归纳假设：

$$
\begin{aligned}
\frac{x_1 + \cdots + x_{2n}}{2n}
      &= \frac{1}{n}\sum_{k=1}^n \frac{x_{2k-1} + x_{2k}}{2}
       \ge \frac{1}{n}\sum_{k=1}^n \sqrt{x_{2k-1} x_{2k}} \\
      &\ge \left(\prod_{k=1}^n \sqrt{x_{2k-1} x_{2k}}\right)^{1/n}
       = \left(\prod_{i=1}^{2n} x_i\right)^{1/(2n)}.
\end{aligned}
$$

    由此按归纳知所有 $n = 2^m$（$m \ge 1$）均成立；且取等要求各对相等且所有对的几何平均相等，故 $x_1 = \cdots = x_{2n}$。
3. **后向回退（$n \implies n - 1$）**：假设对 $n$ 个正数成立。给定 $n - 1$ 个正数 $x_1, \dots, x_{n-1}$，记其算术平均为 $A \coloneqq \frac{x_1 + \cdots + x_{n-1}}{n - 1}$，并把 $A$ 作为第 $n$ 个数补进去。对这 $n$ 个数应用归纳假设：

$$
\frac{x_1 + \cdots + x_{n-1} + A}{n} = A \ge \bigl(x_1 \cdots x_{n-1} \cdot A\bigr)^{1/n}.
$$

    两边取 $n$ 次方得 $A^n \ge x_1 \cdots x_{n-1} A$，约去正数 $A$ 并开 $(n - 1)$ 次方，立得 $A \ge (x_1 \cdots x_{n-1})^{1/(n-1)}$。若取等，则这 $n$ 个数全相等，故 $x_1 = \cdots = x_{n-1} = A$。

  对任意正整数 $n$，选 $2^m \ge n$ 再往回退 $2^m - n$ 步即得一般 AM–GM。

  其余两环一行即成：将 AM–GM 用于倒数 $\frac{1}{x_1}, \dots, \frac{1}{x_n}$ 得 $\frac{1}{n}\sum \frac{1}{x_i} \ge (\prod x_i)^{-1/n}$，两边取倒数即得 $\mathrm{HM} \le \mathrm{GM}$；展开 $\sum_{i<j}(x_i - x_j)^2 \ge 0$ 得 $n\sum x_i^2 \ge (\sum x_i)^2$，除以 $n^2$ 开方即得 $\mathrm{AM} \le \mathrm{QM}$。两处取等条件均为全部 $x_i$ 相等。 $\blacksquare$

### 5.3.2 Cauchy–Schwarz 不等式（代数与几何两证）

> [!IMPORTANT] 定理 5.4（Cauchy–Schwarz 不等式）
> 对任意实数 $a_1, \dots, a_n$ 与 $b_1, \dots, b_n$，有
>
> $$
> \left(\sum_{i=1}^n a_i b_i\right)^2 \le \left(\sum_{i=1}^n a_i^2\right)\left(\sum_{i=1}^n b_i^2\right).
> $$
>
>   等号成立当且仅当向量 $\mathbf{a} = (a_1, \dots, a_n)$ 与 $\mathbf{b} = (b_1, \dots, b_n)$ 线性相关（即其中一个是另一个的实数倍）。

**证明.** **证法一（二次判别式）**：考虑非负实二次函数

$$
q(t) \coloneqq \sum_{i=1}^n (a_i t - b_i)^2 = \left(\sum_{i=1}^n a_i^2\right) t^2 - 2\left(\sum_{i=1}^n a_i b_i\right) t + \sum_{i=1}^n b_i^2 \ge 0.
$$

  若所有 $a_i = 0$，不等式两侧同为 $0$，且 $\mathbf{a} = 0\cdot\mathbf{b}$ 线性相关。若 $\sum a_i^2 > 0$，则 $q(t)$ 是开口向上且处处非负的抛物线，其判别式必满足 $\Delta \le 0$：

$$
4\left(\sum a_i b_i\right)^2 - 4\left(\sum a_i^2\right)\left(\sum b_i^2\right) \le 0.
$$

  消去 $4$ 即得结论。等号成立当且仅当 $\Delta = 0$，即存在 $t_0 \in {\mathbb{R}}$ 使 $q(t_0) = 0$，亦即对每个 $i$ 都有 $b_i = t_0 a_i$。

  **证法二（几何内积）**：$\mathbf{a}, \mathbf{b}$ 中有零向量时两边同为 $0$。设 $\mathbf{a}, \mathbf{b} \in {\mathbb{R}}^n$ 均非零，在它们所在的平面内由余弦定理得 $\mathbf{a}\cdot\mathbf{b} = \|\mathbf{a}\|\,\|\mathbf{b}\|\cos\theta$（其中 $\theta$ 是夹角，见第 6、8 章）。由 $|\cos\theta| \le 1$ 立得 $|\mathbf{a}\cdot\mathbf{b}| \le \|\mathbf{a}\|\,\|\mathbf{b}\|$，平方即得；取等当且仅当零向量参与或 $\cos\theta = \pm 1$，即两向量共线。 $\blacksquare$

（一个高频推论是 **Titu 引理**：对实数 $u_i$ 与正数 $v_i > 0$，取 $a_i = u_i/\sqrt{v_i}, b_i = \sqrt{v_i}$ 即得 $\sum \frac{u_i^2}{v_i} \ge \frac{(\sum u_i)^2}{\sum v_i}$。）

### 5.3.3 排序、Chebyshev 与 Jensen 不等式

**(1) 排序不等式**：设两列实数满足 $a_1 \le a_2 \le \cdots \le a_n$ 与 $b_1 \le b_2 \le \cdots \le b_n$，则对任意排列 $\sigma$，总有

$$
\underbrace{\sum_{i=1}^n a_i b_{n+1-i}}_{\text{反序和}}
  \;\le\; \sum_{i=1}^n a_i b_{\sigma(i)}
  \;\le\; \underbrace{\sum_{i=1}^n a_i b_i}_{\text{顺序和}}.
$$

证明只需“相邻交换”：若存在 $j < k$ 使得 $\sigma(j) > \sigma(k)$（称为一个逆序），交换 $b_{\sigma(j)}$ 与 $b_{\sigma(k)}$ 后，新和减去旧和为

$$
\bigl(a_j b_{\sigma(k)} + a_k b_{\sigma(j)}\bigr) - \bigl(a_j b_{\sigma(j)} + a_k b_{\sigma(k)}\bigr)
  = (a_k - a_j)(b_{\sigma(j)} - b_{\sigma(k)}) \ge 0.
$$

因为 $a_k \ge a_j$ 且 $b_{\sigma(j)} \ge b_{\sigma(k)}$，每次消去一对逆序都不会让总和变小；有限次后达到完全顺序，证毕（反序同理）。

**(2) Chebyshev 不等式**：对同序排列的两列数 $a_1 \le \cdots \le a_n$ 与 $b_1 \le \cdots \le b_n$，将 $n$ 个循环移位 $\sigma_r(i) \equiv i + r \pmod{n}$（$r = 0, 1, \dots, n - 1$）对应的排序不等式相加，左边恰好是 $(\sum a_i)(\sum b_j)$，右边是 $n\sum a_i b_i$，除以 $n^2$ 得

$$
\left(\frac{1}{n}\sum_{i=1}^n a_i\right)\left(\frac{1}{n}\sum_{i=1}^n b_i\right) \le \frac{1}{n}\sum_{i=1}^n a_i b_i.
$$

（两列反序时不等号反向。）

**(3) 凸函数与 Jensen 不等式**：若函数 $\varphi$ 在区间 $I$ 上的图像始终位于任意两点连线（弦）的**下方**，即对一切 $x, y \in I$ 与 $\lambda \in [0, 1]$ 有

$$
\varphi\bigl(\lambda x + (1 - \lambda)y\bigr) \le \lambda\varphi(x) + (1 - \lambda)\varphi(y),
$$

则称 $\varphi$ 为**凸函数**（convex function）。例如 $x^2$、$e^x$、$-\ln x$（$x > 0$）。对点数 $n$ 用归纳法即可推出 **Jensen 不等式**：

$$
\varphi\!\left(\sum_{i=1}^n \lambda_i x_i\right) \le \sum_{i=1}^n \lambda_i \varphi(x_i)
  \qquad \left(\lambda_i \ge 0,\; \sum_{i=1}^n \lambda_i = 1\right).
$$

（归纳步：当 $\lambda_n < 1$ 时令 $\mu = 1 - \lambda_n$，将前 $n - 1$ 项权重归一化为 $\lambda_i / \mu$，先对两点套用凸定义，再对前 $n - 1$ 项套用归纳假设。）几何上，它是说质心处的函数值不超过各点函数值的加权质心。取 $\varphi(x) = -\ln x$ 与等权 $\lambda_i = 1/n$，立刻重新推出 AM–GM 不等式。

![矢量示意图](./figures/tikz-51eef5b11b.svg)

## 5.4 代码：Horner 求值、单位根与不等式验证

### Python：Horner 多项式求值、6 次单位根几何与均值不等式链验证

下方脚本对比 Horner 法则与直接求幂结果，验证 $6$ 次单位根位于单位圆且和为零，并在随机正样本上核验 $\mathrm{HM} \le \mathrm{GM} \le \mathrm{AM} \le \mathrm{QM}$ 与 Cauchy–Schwarz 差值非负。

```python
import cmath, math, numpy as np

def horner(coeffs, x):
    # coeffs 按降幂排列
    acc = 0.0
    for c in coeffs:
        acc = acc * x + c
    return acc

if __name__ == "__main__":
    coeffs = [2.0, -3.0, 0.0, 5.0, -7.0]
    x = 1.7
    direct = sum(c * (x ** (len(coeffs) - 1 - i)) for i, c in enumerate(coeffs))
    val_h = horner(coeffs, x)
    print(f"Horner={val_h:.10f}, direct={direct:.10f}, diff={abs(val_h - direct):.2e}")

    n = 6
    roots = [cmath.exp(2j * math.pi * k / n) for k in range(n)]
    print("6th roots |sum|:", f"{abs(sum(roots)):.2e}",
          "max ||w|-1|:", f"{max(abs(abs(w) - 1) for w in roots):.2e}")

    rng = np.random.default_rng(7)
    xs = rng.uniform(0.5, 5.0, size=6)
    hm = len(xs) / np.sum(1.0 / xs)
    gm = float(np.prod(xs) ** (1.0 / len(xs)))
    am = float(np.mean(xs))
    qm = float(np.sqrt(np.mean(xs ** 2)))
    print(f"HM={hm:.4f} <= GM={gm:.4f} <= AM={am:.4f} <= QM={qm:.4f}")
    a, b = rng.normal(size=10), rng.normal(size=10)
    gap = float(np.sum(a**2) * np.sum(b**2) - np.dot(a, b)**2)
    print(f"Cauchy-Schwarz gap = {gap:.4f} >= 0")
```

  **运行结果与观察**：Horner 求值与直接求幂均得 `3.4652000000`（误差为 `0.00e+00`）；$6$ 次单位根之和的模长约为 $3.45\times 10^{-16}$，全部落在单位圆上；样本均值依次满足 $\mathrm{HM} \le \mathrm{GM} \le \mathrm{AM} \le \mathrm{QM}$，Cauchy–Schwarz 差值恒非负。

> [!WARNING] 使用不等式时的两类常见疏漏
> (1) **忘记正性条件**：AM–GM 与 Jensen 应用于 $-\ln x$ 时都要求所有变量严格大于 $0$（如 $x + \frac{1}{x} \ge 2$ 对负数失效，对 $x < 0$ 恰相反有 $x + \frac{1}{x} \le -2$）；
>   (2) **连续两次放缩但取等条件冲突**：例如求最值时第一处不等号要求 $x = 1$、第二处要求 $x = 2$，则拼出的下界永远取不到，不能直接声称它是最小值。

> [!NOTE] 从初等代数与不等式走向卷三与卷四
> 本章的多项式带余除法与有理根检验，在卷四第 7–8 章推广为任意域上的多项式环 $K[x]$、不可约判定与 Galois 群；复数乘法与单位根在卷三第 7 章发展为全纯函数与留数几何；AM–GM、Cauchy–Schwarz 与 Jensen 不等式则是卷三第 6 章 $L^p$ 空间与 Hölder / Minkowski 不等式的有限维原型。

## 本章习题

1. **5.1** **[基础]**
    用有理根定理找出三次多项式 $f(x) = 2x^3 - 3x^2 - 8x + 12$ 的全部有理根，并用 Horner 法则顺带写出对应的因式分解。
2. **5.2** **[基础]**
    设三次方程 $x^3 - 6x^2 + 11x - 6 = 0$ 的三个根为 $r_1, r_2, r_3$，不直接求根，仅用 Vieta 公式计算：
    (a) $r_1^2 + r_2^2 + r_3^2$；
    (b) $r_1^{-1} + r_2^{-1} + r_3^{-1}$；
    (c) $r_1^3 + r_2^3 + r_3^3$。
3. **5.3** **[进阶]**
    设 $\omega = \cos\frac{2\pi}{n} + i\sin\frac{2\pi}{n}$（$n \ge 2$）。请证明下列两条恒等式：
    (a) $\prod_{k=1}^{n-1} (1 - \omega^k) = n$（提示：对比 $z^n - 1 = (z - 1)\prod_{k=1}^{n-1}(z - \omega^k)$ 消去 $(z - 1)$ 后令 $z = 1$）；
    (b) 由此推导单位圆内接正 $n$-边形一个顶点到其余 $n - 1$ 个顶点的连线长度之积等于 $n$。
4. **5.4** **[进阶]**
    确定复平面上满足 $|z - 1| = 2|z + 2|$ 的所有点 $z$ 构成的几何轨迹（写出标准圆方程，明确圆心与半径），并用复数共轭展开给出完整推导。
5. **5.5** **[挑战]**
    （**Nesbitt 不等式与三种证明视角**）对任意正实数 $a, b, c > 0$，证明

$$
\frac{a}{b + c} + \frac{b}{c + a} + \frac{c}{a + b} \ge \frac{3}{2},
$$

    并说明等号成立的条件。提示：可先用 Cauchy–Schwarz（Titu 形式）配合 $a(b+c)+b(c+a)+c(a+b) \le \frac{2}{3}(a+b+c)^2$，或者在两边同时加 $3$ 后对 $(a+b), (b+c), (c+a)$ 及其倒数使用 AM–GM。
6. **5.6** **[编程]**
    编写纯 Python 脚本完成三项核验：(a) 用 Horner 法则计算多项式 $f(x) = x^5 - 15x^4 + 85x^3 - 225x^2 + 274x - 120$ 在 $x = 1, 2, 3, 4, 5$ 处的值及导数，验证均为单根；(b) 用鞋带公式计算 $n = 6, 12, 24$ 次单位根所围正 $n$-边形的面积，核对与 $\frac{n}{2}\sin\frac{2\pi}{n}$ 的一致及向 $\pi$ 的收敛；(c) 在 $1000$ 组随机正向量上检验 Jensen 不等式对 $\varphi(x) = e^x$ 及排序不等式的成立情况。
