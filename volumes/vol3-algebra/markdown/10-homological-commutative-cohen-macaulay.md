# 第 10 章 同调交换代数：正则序列、深度与 Cohen–Macaulay 环

> [!TIP] 用同调不变量区分交换环的好坏
> 第 9 章用 Krull 维数度量了 Noether 环的大小。本章讨论另一个问题：在维数相同的环中，如何区分光滑的、带有温和奇点的、以及带有嵌入分支的环？回答由三个同调不变量给出：深度（可以连续用多少个非零因子切割一个模）、投射维数（自由分解需要多长）与整体维数。它们都能用 $\operatorname{Ext}$、$\operatorname{Tor}$（第 5 章）以及由外代数构造的 Koszul 复形计算，并给出一串逐步放宽的条件：正则 $\Rightarrow$ 完全交 $\Rightarrow$ Gorenstein $\Rightarrow$ Cohen–Macaulay。
>
>   在算术宇宙中，素数 $p$ 是 ${\mathbb{Z}}$ 的非零因子而 ${\mathbb{Z}}/p{\mathbb{Z}}$ 是域，局部环 ${\mathbb{Z}}_{(p)}$ 的深度与维数都是 $1$，它是正则局部环；${\mathbb{Z}}$ 的整体维数为 $1$，而 ${\mathbb{Z}}/p^2{\mathbb{Z}}$ 上的模 ${\mathbb{Z}}/p{\mathbb{Z}}$ 没有有限长的投射分解（其极小自由分解是无限长的周期复形），整体维数为无穷；${\mathbb{Z}}[\sqrt5]$ 在素理想 $(2, 1+\sqrt5)$ 处的局部环维数为 $1$，极大理想却需要两个生成元，它是 Cohen–Macaulay 环而非正则环。在几何宇宙中，$x_1, \dots, x_n$ 是 $k[x_1, \dots, x_n]$ 的正则序列，其 Koszul 复形是 $k$ 的长度为 $n$ 的自由分解，这正是 Hilbert 合冲定理 $\operatorname{gl.dim} k[x_1, \dots, x_n] = n$ 的来源；十字形曲线 $k[x,y]/(xy)$ 是 Cohen–Macaulay 的，带嵌入点的直线 $k[x,y]/(x^2, xy)$ 与在一点相交的两张平面则不是。在非交换线性宇宙中，$M_n(k)$ 是半单环，一切模都是投射模，整体维数为 $0$；Koszul 复形本身也是线性代数对象：它的各项是外幂 $\bigwedge^i(A^n)$，微分是与线性型 $s\colon A^n \to A$ 的缩并，$d^2 = 0$ 来自缩并算子的平方为零。对称代数与外代数的这一配对是第 17 章 Koszul 对偶的原型。

本章的环均为交换含幺环；除非另作说明，$A$ 为 Noether 环，“有限模”指有限生成模。局部环记作 $(A, {\mathfrak{m}}, \kappa)$。对模 $M$ 记 $\dim M \coloneqq \dim \operatorname{Supp} M$，并约定零模的深度为 $\infty$。

## 10.1 正则序列与 Koszul 复形

### 10.1.1 正则序列

> [!NOTE] 定义 10.1（正则序列）
> 设 $M$ 为 $A$-模。若乘法映射 $x\colon M \to M$ 是单射，称 $x \in A$ 为 $M$ 上的**非零因子**（nonzerodivisor）。序列 $x_1, \dots, x_r \in A$ 称为 **$M$-正则序列**（$M$-regular sequence），若
>
> 1. 对每个 $i = 1, \dots, r$，$x_i$ 是 $M/(x_1, \dots, x_{i-1})M$ 上的非零因子；
> 2. $M/(x_1, \dots, x_r)M \ne 0$。
>
>   诸 $x_i$ 属于理想 $I$ 时称之为 $I$ 中的 $M$-正则序列；$M = A$ 时简称**正则序列**。

若 $(A, {\mathfrak{m}})$ 为局部环、$M \ne 0$ 有限且诸 $x_i \in {\mathfrak{m}}$，条件 (2) 由 Nakayama 引理自动成立。若 $A$ 为 Noether 环、$M$ 为有限模，则对 $M$-正则序列 $x_1, x_2, \dots$，子模 $(x_1, \dots, x_i)M$ 严格递增（否则 $x_i$ 在非零模 $M/(x_1, \dots, x_{i-1})M$ 上为零映射），故任何 $M$-正则序列只能延长有限次。在理想 $I$ 中不能再延长的 $M$-正则序列称为 $I$ 中**极大**（maximal）的 $M$-正则序列。

#### 例 10.2（三个宇宙中的正则序列）

  (1) 在 ${\mathbb{Z}}$ 中素数 $p$ 构成长度为 $1$ 的正则序列，但 ${\mathbb{Z}}$ 中不存在长度为 $2$ 的正则序列：若 $a \ne 0$ 不是单位，则 ${\mathbb{Z}}/a{\mathbb{Z}}$ 是有限环，其中乘以 $\bar y$ 的映射若是单射则是双射，故每个 $\bar y$ 或是零因子（不是非零因子），或可逆（此时 ${\mathbb{Z}}/(a, y) = 0$，违反条件 (2)）。在 ${\mathbb{Z}}[t]$ 中 $p, t$ 是正则序列：${\mathbb{Z}}[t]/(p) = {\mathbb{F}}_p[t]$ 是整环，且 ${\mathbb{Z}}[t]/(p, t) = {\mathbb{F}}_p \ne 0$。

  (2) 在 $S = k[x_1, \dots, x_n]$ 中 $x_1, \dots, x_n$ 是正则序列，因为 $S/(x_1, \dots, x_{i-1}) \cong k[x_i, \dots, x_n]$ 是整环。

  (3) 正则性依赖于次序。在 $k[x, y, z]$ 中，$x, y(1-x), z(1-x)$ 是正则序列：模去 $x$ 后 $1 - x$ 变为 $1$，余下的是 $k[y, z]$ 中的 $y, z$。但 $y(1-x), z(1-x), x$ 不是：在 $A_1 = k[x, y, z]/(y(1-x))$ 中 $z(1-x) \cdot y = 0$ 而 $y \ne 0$；直接计算可知零化子 $(0 :_{A_1} z(1-x)) = yA_1$。

### 10.1.2 Koszul 复形

设 $x_1, \dots, x_n \in A$，记 $\mathbf{x} = (x_1, \dots, x_n)$，$F = A^n$ 带标准基 $e_1, \dots, e_n$，$s\colon F \to A$ 为满足 $s(e_j) = x_j$ 的线性型。

> [!NOTE] 定义 10.3（Koszul 复形）
> $\mathbf x$ 的 **Koszul 复形**（Koszul complex）$K_\bullet(\mathbf x)$ 的第 $i$ 项为秩 $\binom{n}{i}$ 的自由模 $K_i(\mathbf x) = \bigwedge^i F$，微分 $d\colon \bigwedge^i F \to \bigwedge^{i-1} F$ 由
>
> $$
> d(e_{j_1} \wedge \cdots \wedge e_{j_i}) = \sum_{a=1}^{i} (-1)^{a+1} x_{j_a}\, e_{j_1} \wedge \cdots \wedge \widehat{e_{j_a}} \wedge \cdots \wedge e_{j_i}
> $$
>
>   给出。对 $A$-模 $M$ 令 $K_\bullet(\mathbf x; M) = K_\bullet(\mathbf x) \otimes_A M$，其同调 $H_i(\mathbf x; M)$ 称为 **Koszul 同调**（Koszul homology）。

> [!IMPORTANT] 命题 10.4（Koszul 复形的基本性质）
> 记 $I = (x_1, \dots, x_n)$。
>
> 1. $d$ 是 $\bigwedge F$ 上次数为 $-1$ 的反导子：对 $\omega \in \bigwedge^p F$ 有 $d(\omega \wedge \eta) = d\omega \wedge \eta + (-1)^p \omega \wedge d\eta$；并且 $d^2 = 0$。
> 2. $H_0(\mathbf x; M) = M/IM$，$H_n(\mathbf x; M) \cong (0 :_M I) = \{m \in M : Im = 0\}$。
> 3. 对每个 $j$，算子 $s_j = e_j \wedge (-)$ 满足 $d s_j + s_j d = x_j$。因此乘以 $x_j$ 在 $K_\bullet(\mathbf x; M)$ 上零伦，$I \cdot H_i(\mathbf x; M) = 0$。
> 4. $K_\bullet(\mathbf x)$ 只依赖于线性型 $s$；特别地，对任意置换 $\sigma$ 有 $K_\bullet(x_{\sigma(1)}, \dots, x_{\sigma(n)}) \cong K_\bullet(\mathbf x)$。此外 $K_\bullet(\mathbf x) \cong K_\bullet(x_1) \otimes_A \cdots \otimes_A K_\bullet(x_n)$，其中 $K_\bullet(x_j)$ 为 $0 \to A \xrightarrow{x_j} A \to 0$。

**证明.** (1) 在张量代数 $T(F)$ 上按 $\sum_a (-1)^{a+1} s(v_a)\, v_1 \otimes \cdots \widehat{v_a} \cdots \otimes v_i$ 定义次数 $-1$ 的反导子，它把 $v \otimes v$ 送到 $s(v)v - s(v)v = 0$，因而保持由诸 $v \otimes v$ 生成的双边理想，下降为 $\bigwedge F$ 上的反导子，在基元上正是定义中的公式。$d^2$ 是次数 $-2$ 的导子：在 $d^2(\omega \wedge \eta)$ 的展开中交叉项 $(-1)^{p-1} d\omega \wedge d\eta$ 与 $(-1)^{p} d\omega \wedge d\eta$ 相消，得 $d^2(\omega\wedge\eta) = d^2\omega \wedge \eta + \omega \wedge d^2\eta$；而 $d^2$ 在生成元 $F$ 上取值于 $\bigwedge^{-1} F = 0$，故 $d^2 = 0$。

  (2) $d_1(m_1, \dots, m_n) = \sum_j x_j m_j$ 的像为 $IM$。$d_n(e_1 \wedge \cdots \wedge e_n \otimes m) = \sum_a (-1)^{a+1} e_1 \wedge \cdots \widehat{e_a} \cdots \wedge e_n \otimes x_a m$ 为零当且仅当所有 $x_a m = 0$。

  (3) 由 (1)，$d(e_j \wedge \omega) = x_j \omega - e_j \wedge d\omega$，即 $d s_j + s_j d = x_j$。零伦的链映射在同调上为零。

  (4) 由 (1)，$d$ 是 $s$ 的唯一反导子延拓，故只依赖于 $(F, s)$；换基 $e'_j = e_{\sigma(j)}$ 即得置换不变性。张量积的同构把 $e_{j_1} \wedge \cdots \wedge e_{j_i}$（$j_1 < \cdots < j_i$）对应到在第 $j_1, \dots, j_i$ 个因子取 $1$ 次生成元、其余因子取 $0$ 次生成元的张量，按张量积复形的符号规则逐项核对微分即可。 $\blacksquare$

#### 例 10.5（$k[x,y,z]$ 上的 Koszul 复形）

  设 $S = k[x, y, z]$，依次取基 $(e_1, e_2, e_3)$、$(e_1 \wedge e_2, e_1 \wedge e_3, e_2 \wedge e_3)$ 与 $e_1 \wedge e_2 \wedge e_3$，则 $K_\bullet(x, y, z; S)$ 为
  
$$
0 \to S \xrightarrow{d_3} S^3 \xrightarrow{d_2} S^3 \xrightarrow{d_1} S \to 0,
$$

  
$$
d_1 = \begin{pmatrix} x & y & z \end{pmatrix}, \qquad d_3 = \begin{pmatrix} z \\ -y \\ x \end{pmatrix}, \qquad d_2 = \begin{pmatrix} -y & -z & 0 \\ x & 0 & -z \\ 0 & x & y \end{pmatrix}.
$$

  $d_2$ 的三列是平凡关系 $x_i \cdot x_j - x_j \cdot x_i = 0$，$d_3$ 记录了这三个关系之间的唯一关系；直接相乘可验证 $d_1 d_2 = 0$、$d_2 d_3 = 0$。令 $e_j$ 的次数为 $1$，各项成为分次自由模 $S(-i)^{\binom{3}{i}}$，微分保持次数。定理 10.7 将表明它是 $k = S/(x, y, z)$ 的自由分解，与之相应的 Hilbert 级数恒等式为 $(1 - 3t + 3t^2 - t^3)/(1-t)^3 = 1$。

### 10.1.3 正则序列给出 Koszul 自由分解

> [!IMPORTANT] 引理 10.6（Koszul 同调的长正合列）
> 记 $\mathbf x' = (x_1, \dots, x_{n-1})$。存在复形的短正合列 $0 \to K_\bullet(\mathbf x'; M) \to K_\bullet(\mathbf x; M) \to K_{\bullet - 1}(\mathbf x'; M) \to 0$，其同调长正合列为
>
> $$
> \begin{aligned}
>       \cdots &\to H_i(\mathbf x'; M) \to H_i(\mathbf x; M) \to H_{i-1}(\mathbf x'; M) \\
>       &\xrightarrow{\ \pm x_n\ } H_{i-1}(\mathbf x'; M) \to H_{i-1}(\mathbf x; M) \to \cdots,
>     \end{aligned}
> $$
>
>   其中连接同态是乘以 $(-1)^{i-1} x_n$。

**证明.** 记 $F' = A^{n-1} \subseteq F$。有分解 $\bigwedge^i F = \bigwedge^i F' \oplus (\bigwedge^{i-1} F') \wedge e_n$，由反导子公式，对 $\omega \in \bigwedge^{i-1} F'$ 有 $d(\omega \wedge e_n) = d\omega \wedge e_n + (-1)^{i-1} x_n \omega$。于是 $K_\bullet(\mathbf x')$ 是子复形，商复形在第 $i$ 次为 $(\bigwedge^{i-1} F') \wedge e_n \cong K_{i-1}(\mathbf x')$，微分与 $K_\bullet(\mathbf x')$ 的一致。各项分解为自由模的直和，张量 $M$ 后仍正合。连接同态把循环 $\omega$ 提升为 $\omega \wedge e_n$ 再取边缘，得到 $(-1)^{i-1} x_n \omega$。 $\blacksquare$

> [!IMPORTANT] 定理 10.7（正则序列的 Koszul 分解）
> 若 $x_1, \dots, x_n$ 满足定义 10.1 的条件 (1)（例如为 $M$-正则序列），则 $H_i(\mathbf x; M) = 0$（$i \ge 1$）且 $H_0(\mathbf x; M) = M/(\mathbf x)M$。特别地，若 $\mathbf x$ 是 $A$ 的正则序列，则 $K_\bullet(\mathbf x)$ 是 $A/(\mathbf x)$ 的长度为 $n$ 的自由分解：
>
> $$
> 0 \to A \to A^n \to \cdots \to A^{\binom{n}{i}} \to \cdots \to A^n \to A \to A/(\mathbf x) \to 0.
> $$

**证明.** 对 $n$ 归纳。$n = 1$ 时 $H_1(x_1; M) = \operatorname{ker}(x_1\colon M \to M) = 0$。设 $n \ge 2$，则 $\mathbf x'$ 满足同样的条件，由归纳假设 $H_i(\mathbf x'; M) = 0$（$i \ge 1$）。在引理 10.6 的长正合列中，当 $i \ge 2$ 时 $H_i(\mathbf x; M)$ 夹在两个零模之间；当 $i = 1$ 时得到正合列 $0 \to H_1(\mathbf x; M) \to M/(\mathbf x')M \xrightarrow{\pm x_n} M/(\mathbf x')M$，而 $x_n$ 在 $M/(\mathbf x')M$ 上单射，故 $H_1(\mathbf x; M) = 0$。 $\blacksquare$

> [!IMPORTANT] 推论 10.8（Koszul 复形计算 Tor 与 Ext）
> 设 $\mathbf x$ 是 $A$ 的正则序列，$I = (\mathbf x)$。则对任意模 $N$ 有 $\operatorname{Tor}_i^A(A/I, N) \cong H_i(\mathbf x; N)$ 与 $\operatorname{Ext}^i_A(A/I, N) \cong H_{n-i}(\mathbf x; N)$。特别地 $\operatorname{Ext}^i_A(A/I, A) = 0$（$i \ne n$），$\operatorname{Ext}^n_A(A/I, A) \cong A/I$。

**证明.** 第一式由定理 10.7 与 $\operatorname{Tor}$ 的定义（第 5.3 节）得到。对第二式，记 $\langle \omega, \eta \rangle \in A$ 为 $\omega \wedge \eta$ 在 $\bigwedge^n F = A\, e_1 \wedge \cdots \wedge e_n$ 中的系数。外积配对 $\bigwedge^i F \times \bigwedge^{n-i} F \to A$ 在基 $e_J$ 上是完全配对，给出同构 $\operatorname{Hom}_A(\bigwedge^i F, A) \cong \bigwedge^{n-i} F$。由 (1) 与 $\bigwedge^{n+1} F = 0$，对 $\omega \in \bigwedge^{i+1} F$、$\eta \in \bigwedge^{n-i} F$ 有 $0 = d(\omega \wedge \eta) = d\omega \wedge \eta + (-1)^{i+1} \omega \wedge d\eta$，即 $\langle d\omega, \eta \rangle = (-1)^i \langle \omega, d\eta \rangle$。因此在上述同构下 $d$ 的对偶映射是 $\pm d$，适当调整各项同构的符号即得复形同构 $\operatorname{Hom}_A(K_\bullet(\mathbf x), A) \cong K_{n - \bullet}(\mathbf x)$（Koszul 复形的自对偶性）；各项是有限自由模，故 $\operatorname{Hom}_A(K_\bullet(\mathbf x), N) \cong \operatorname{Hom}_A(K_\bullet(\mathbf x), A) \otimes_A N \cong K_{n - \bullet}(\mathbf x; N)$。取上同调即得。最后一句由命题 10.4(2) 与定理 10.7 得出。 $\blacksquare$

> **注 10.9**：
  对 $n$ 归纳还可证明：若 $\mathbf x$ 是 $M$-正则序列、$I = (\mathbf x)$，则自然满射 $(M/IM)[X_1, \dots, X_n] \to \bigoplus_{t \ge 0} I^tM/I^{t+1}M$（$X_j \mapsto x_j$）是同构。取 $M = A$，得 $I/I^2 \cong (A/I)^n$ 为自由模：由正则序列定义的子概形的余法模是自由的。

在局部情形，Koszul 同调的消失反过来刻画正则性。

> [!IMPORTANT] 定理 10.10（局部环中的 Koszul 判别法）
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环，$M \ne 0$ 为有限模，$x_1, \dots, x_n \in {\mathfrak{m}}$。下列条件等价：(i) $\mathbf x$ 是 $M$-正则序列；(ii) $H_i(\mathbf x; M) = 0$ 对一切 $i \ge 1$ 成立；(iii) $H_1(\mathbf x; M) = 0$。

**证明.** (i)$\Rightarrow$(ii) 即定理 10.7，(ii)$\Rightarrow$(iii) 是平凡的。设 (iii) 成立，对 $n$ 归纳。引理 10.6 中 $i = 1$ 附近的一段为
  
$$
\begin{aligned}
      H_1(\mathbf x'; M) &\xrightarrow{\pm x_n} H_1(\mathbf x'; M) \to H_1(\mathbf x; M) \\
      &\to M/(\mathbf x')M \xrightarrow{\pm x_n} M/(\mathbf x')M.
    \end{aligned}
$$

  由 $H_1(\mathbf x; M) = 0$ 得 $x_n H_1(\mathbf x'; M) = H_1(\mathbf x'; M)$，同时 $x_n$ 在 $M/(\mathbf x')M$ 上单射。$H_1(\mathbf x'; M)$ 是 Noether 环上有限模的子商，为有限模，又 $x_n \in {\mathfrak{m}}$，由 Nakayama 引理 $H_1(\mathbf x'; M) = 0$。由归纳假设 $\mathbf x'$ 是 $M$-正则序列，于是 $\mathbf x$ 满足条件 (1)；条件 (2) 由 $M \ne 0$ 与 Nakayama 引理得到。 $\blacksquare$

> [!IMPORTANT] 推论 10.11（正则序列可置换）
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环，$M$ 为有限模。则 ${\mathfrak{m}}$ 中 $M$-正则序列的任意重排仍是 $M$-正则序列。

**证明.** 由命题 10.4(4)，重排不改变 Koszul 同调；再用定理 10.10。 $\blacksquare$

> [!WARNING] Koszul 同调对次序不敏感，正则性却敏感
> 由命题 10.4(4)，例 10.2(3) 中两种次序的 Koszul 复形同构，故二者都有 $H_1 = 0$；但 $y(1-x), z(1-x), x$ 不是正则序列。这与定理 10.10 并不矛盾：障碍是零化子 $(0 :_{A_1} z(1-x)) = yA_1$，它被 $1 - x$ 零化，支集落在平面 $x = 1$ 上，而 $V(x, y(1-x), z(1-x))$ 只是原点。在原点处局部化后 $1 - x$ 可逆，三个元素分别与 $y, z, x$ 相伴，障碍随之消失。因此定理 10.10 中“$H_1 = 0$ 蕴含正则”依赖于诸元素都落在局部环的极大理想中，Nakayama 引理才能使用。Noether 条件同样不可去掉：在 $k[x, y, w_0, w_1, \dots]$ 模去 $yw_i$ 与 $w_i - xw_{i+1}$（$i \ge 0$）所得的环中，$x, y$ 是正则序列而 $y$ 是零因子（$yw_0 = 0$），在极大理想 $(x, y, w_0, w_1, \dots)$ 处局部化后仍然如此。

### 10.1.4 Koszul 同调与深度

> [!NOTE] 定义 10.12（理想深度）
> 设 $M$ 为有限模，$I$ 为满足 $IM \ne M$ 的理想。$I$ 中 $M$-正则序列长度的上确界称为 $M$ 的 **$I$-深度**（$I$-depth，或 grade），记作 $\operatorname{depth}_I M$；$IM = M$ 时约定 $\operatorname{depth}_I M = \infty$。

> [!IMPORTANT] 定理 10.13（Koszul 同调的深度敏感性）
> 设 $M$ 为有限模，$I = (x_1, \dots, x_n)$ 满足 $IM \ne M$，令 $h = \max\{i : H_i(\mathbf x; M) \ne 0\}$（因 $H_0(\mathbf x; M) = M/IM \ne 0$，$h$ 有定义）。则 $I$ 中每个极大 $M$-正则序列的长度都等于 $n - h$。特别地 $\operatorname{depth}_I M = n - h$，并且
>
> $$
> H_i(\mathbf x; M) = 0 \ \ (i > n - \operatorname{depth}_I M), \qquad H_{n - \operatorname{depth}_I M}(\mathbf x; M) \ne 0.
> $$

**证明.** 设 $y_1, \dots, y_g$ 是 $I$ 中的极大 $M$-正则序列，对 $g$ 归纳证明 $g = n - h$（对一切满足条件的有限模同时进行）。

  若 $g = 0$，则 $I$ 的每个元素都是 $M$ 上的零因子，即 $I \subseteq \bigcup_{{\mathfrak{p}} \in \operatorname{Ass} M} {\mathfrak{p}}$。$\operatorname{Ass} M$ 有限，由素理想回避引理，$I$ 含于某个 ${\mathfrak{p}} = \operatorname{Ann}(m) \in \operatorname{Ass} M$，其中 $m \ne 0$。于是 $Im = 0$，由命题 10.4(2) 得 $H_n(\mathbf x; M) \ne 0$，即 $h = n$。

  若 $g \ge 1$，令 $y = y_1$，$\bar M = M/yM$。则 $I\bar M \ne \bar M$，且 $y_2, \dots, y_g$ 是 $I$ 中的极大 $\bar M$-正则序列（它的任何延长都给出原序列的延长）。由归纳假设，$H_i(\mathbf x; \bar M) = 0$（$i > n - g + 1$）且 $H_{n-g+1}(\mathbf x; \bar M) \ne 0$。函子 $K_\bullet(\mathbf x; -)$ 正合，短正合列 $0 \to M \xrightarrow{y} M \to \bar M \to 0$ 诱导 Koszul 同调的长正合列；由命题 10.4(3)，$y \in I$ 在 Koszul 同调上作用为零，长正合列断裂为短正合列
  
$$
0 \to H_i(\mathbf x; M) \to H_i(\mathbf x; \bar M) \to H_{i-1}(\mathbf x; M) \to 0 .
$$

  当 $i > n - g$ 时，$H_i(\mathbf x; M)$ 是 $H_{i+1}(\mathbf x; \bar M) = 0$ 的商，故为零；取 $i = n - g + 1$，左端为零，得 $H_{n-g}(\mathbf x; M) \cong H_{n-g+1}(\mathbf x; \bar M) \ne 0$。故 $h = n - g$。 $\blacksquare$

于是在 Noether 情形，$I$ 中极大 $M$-正则序列的长度与选取无关，且可从 $I$ 的任一组生成元的 Koszul 同调读出：最高非零同调的次数越高，深度越低。例如 $S = k[x,y,z]$ 中 $I = (xy, xz)$：$d_1(a, b) = axy + bxz = 0$ 当且仅当 $(a, b) \in S \cdot (z, -y)$，而 $d_2(1) = (-xz, xy) = -x(z, -y)$，故 $H_2 = 0$，$H_1 \cong S/(x)$ 由 $(z, -y)$ 的类生成，$\operatorname{depth}_I S = 2 - 1 = 1$。这与 $I \subseteq (x)$ 相符：模去 $xy$ 后，$I$ 中每个元素都被 $y$ 零化。第 10.4 节将用符号计算复核这一结论。

对多项式环，Koszul 复形的正合性还有一个不依赖于正则序列的证明，它把 Koszul 复形与 Euler 恒等式联系起来，并直接通向第 17 章的 Koszul 对偶。

> [!IMPORTANT] 命题 10.14（Euler 同伦）
> 设 $V = ke_1 \oplus \cdots \oplus ke_n$，$S = \operatorname{Sym}(V) = k[x_1, \dots, x_n]$（$e_i \leftrightarrow x_i$），则 $K_\bullet(\mathbf x; S) = \bigwedge V \otimes_k S$。令 $\iota_i$ 为与对偶基 $e_i^*$ 的缩并（满足 $\iota_i(e_j) = \delta_{ij}$ 的反导子），则 $d = \sum_i \iota_i \otimes x_i$。定义 $h = \sum_i (e_i \wedge -) \otimes \partial/\partial x_i$，则在 $\bigwedge^p V \otimes S_q$ 上
>
> $$
> dh + hd = (p + q)\, \mathrm{id} .
> $$
>
>   因此当 $\operatorname{char} k = 0$ 时，$K_\bullet(\mathbf x; S)$ 在每个总权 $p + q > 0$ 上正合，从而是 $k$ 的自由分解。

**证明.** 利用 $\iota_i(e_j \wedge \omega) + e_j \wedge \iota_i\omega = \delta_{ij}\omega$ 与 $\partial_j(x_i f) = \delta_{ij} f + x_i \partial_j f$ 展开：
  
$$
\begin{aligned}
      (dh + hd)(\omega \otimes f) &= \sum_{i,j} \bigl(\iota_i(e_j \wedge \omega) + e_j \wedge \iota_i\omega\bigr) \otimes x_i \partial_j f \\
      &\quad + \sum_i e_i \wedge \iota_i \omega \otimes f \\
      &= \omega \otimes \sum_i x_i \partial_i f + \Bigl(\sum_i e_i \wedge \iota_i\omega\Bigr) \otimes f .
    \end{aligned}
$$

  由 Euler 恒等式，$f \in S_q$ 时 $\sum_i x_i \partial_i f = qf$；在基元上直接验证 $\omega \in \bigwedge^p V$ 时 $\sum_i e_i \wedge \iota_i \omega = p\omega$。故 $dh + hd = p + q$。$p + q$ 可逆时恒等映射零伦，复形正合。 $\blacksquare$

> **注 10.15（通向 Koszul 对偶）**：
  当 $\operatorname{char} k = \ell > 0$ 时，上述同伦在总权 $p + q$ 被 $\ell$ 整除处失效，但定理 10.7 对任意交换环成立，正合性并不依赖特征。记 Hilbert 级数 $H_S(t) = (1-t)^{-n}$ 与 $H_{\bigwedge V^*}(t) = (1+t)^n$，对每个总权取 Euler 示性数，得到 $H_{\bigwedge V^*}(-t)\, H_S(t) = 1$。$S = T(V)/(v \otimes w - w \otimes v)$ 与 $\bigwedge V^* = T(V^*)/(\alpha \otimes \alpha)$ 是互为 Koszul 对偶的二次代数（后者的关系空间恰是前者关系空间在 $V^* \otimes V^*$ 中的零化子，即对称张量），上述 Koszul 复形正是 $S$ 的 Koszul 复形；第 17 章将以“该复形正合”作为一般二次代数为 Koszul 代数的定义，并说明此时对偶代数的余代数版本经 cobar 构造给出原代数的极小模型。

## 10.2 深度、投射维数与正则局部环

### 10.2.1 深度及其 Ext 刻画

> [!NOTE] 定义 10.16（深度）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环，$M$ 为有限模。$M$ 的**深度**（depth）定义为 $\operatorname{depth} M \coloneqq \operatorname{depth}_{\mathfrak{m}} M$。由定理 10.13，$M \ne 0$ 时 ${\mathfrak{m}}$ 中所有极大 $M$-正则序列等长，且若 $x_1, \dots, x_n$ 生成 ${\mathfrak{m}}$，则 $\operatorname{depth} M = n - \max\{i : H_i(\mathbf x; M) \ne 0\}$。

例如取 $M = \kappa$，Koszul 复形的微分在 $\kappa$ 上全为零，$H_n(\mathbf x; \kappa) = \kappa \ne 0$，故 $\operatorname{depth} \kappa = 0$；${\mathbb{Z}}_{(p)}$ 的深度为 $1$；$k[x_1, \dots, x_n]_{(x_1, \dots, x_n)}$ 的深度为 $n$。

> [!IMPORTANT] 定理 10.17（深度的 Ext 刻画）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环，$M \ne 0$ 为有限模。则
>
> $$
> \operatorname{depth} M = \min\{i : \operatorname{Ext}^i_A(\kappa, M) \ne 0\}.
> $$

**证明.** 记 $t = \operatorname{depth} M$，对 $t$ 归纳。$t = 0$ 当且仅当 ${\mathfrak{m}}$ 由 $M$ 的零因子组成；由素理想回避，这等价于 ${\mathfrak{m}} \in \operatorname{Ass} M$，即存在 $0 \ne m \in M$ 使 ${\mathfrak{m}} m = 0$，也即 $\operatorname{Hom}_A(\kappa, M) \ne 0$。

  设 $t \ge 1$，取 $M$-正则元 $x \in {\mathfrak{m}}$。由定理 10.13，$x$ 可延长为长度 $t$ 的极大 $M$-正则序列，其后 $t - 1$ 项是 $M/xM$ 的极大正则序列，故 $\operatorname{depth}(M/xM) = t - 1$。对 $0 \to M \xrightarrow{x} M \to M/xM \to 0$ 取 $\operatorname{Ext}^\bullet_A(\kappa, -)$ 的长正合列。$x$ 在 $\operatorname{Ext}^i_A(\kappa, M)$ 上的作用也可由第一变元上乘以 $x$ 诱导，而 $x\kappa = 0$，故作用为零，长正合列断裂为
  
$$
0 \to \operatorname{Ext}^i_A(\kappa, M) \to \operatorname{Ext}^i_A(\kappa, M/xM) \to \operatorname{Ext}^{i+1}_A(\kappa, M) \to 0 .
$$

  由归纳假设 $\operatorname{Ext}^i_A(\kappa, M/xM) = 0$（$i < t - 1$）而 $\operatorname{Ext}^{t-1}_A(\kappa, M/xM) \ne 0$。已知 $\operatorname{Hom}_A(\kappa, M) = 0$；对 $1 \le i \le t - 1$，$\operatorname{Ext}^i_A(\kappa, M)$ 是 $\operatorname{Ext}^{i-1}_A(\kappa, M/xM) = 0$ 的商；最后 $\operatorname{Ext}^t_A(\kappa, M) \cong \operatorname{Ext}^{t-1}_A(\kappa, M/xM) \ne 0$，因为左端的 $\operatorname{Ext}^{t-1}_A(\kappa, M)$ 为零。 $\blacksquare$

同样的论证给出一般理想的版本：对 Noether 环 $A$、有限模 $M$ 与 $IM \ne M$，有 $\operatorname{depth}_I M = \min\{i : \operatorname{Ext}^i_A(A/I, M) \ne 0\}$。

> [!IMPORTANT] 推论 10.18
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环。
>
> 1. 若 $x \in {\mathfrak{m}}$ 是 $M \ne 0$ 上的非零因子，则 $\operatorname{depth}(M/xM) = \operatorname{depth} M - 1$。
> 2. 对非零有限模的短正合列 $0 \to N' \to N \to N'' \to 0$，有 $\operatorname{depth} N \ge \min\{\operatorname{depth} N', \operatorname{depth} N''\}$，$\operatorname{depth} N'' \ge \min\{\operatorname{depth} N, \operatorname{depth} N' - 1\}$，$\operatorname{depth} N' \ge \min\{\operatorname{depth} N, \operatorname{depth} N'' + 1\}$。

**证明.** (1) 已在上一证明中得到。(2) 由定理 10.17 与 $\operatorname{Ext}^\bullet_A(\kappa, -)$ 的长正合列逐项读出。 $\blacksquare$

### 10.2.2 投射维数、整体维数与极小自由分解

> [!NOTE] 定义 10.19（投射维数与整体维数）
> 模 $M$ 的**投射维数**（projective dimension）$\operatorname{pd}_A M$ 是 $M$ 的投射分解 $0 \to P_n \to \cdots \to P_0 \to M \to 0$ 的最小长度（不存在有限长投射分解时为 $\infty$）；环 $A$ 的**整体维数**（global dimension）为 $\operatorname{gl.dim} A = \sup_M \operatorname{pd}_A M$。

由维数移位（第 5.3 节），对任意环 $A$ 与 $n \ge 0$：$\operatorname{pd}_A M \le n$ 当且仅当 $\operatorname{Ext}^{n+1}_A(M, N) = 0$ 对一切 $N$ 成立，当且仅当 $M$ 的任一投射分解的第 $n$ 个合冲模是投射模。此外有 Auslander 的结论：$\operatorname{gl.dim} A = \sup\{\operatorname{pd}_A A/I : I \text{ 为理想}\}$（证明要点：取 $M$ 的生成元并良序化，把 $M$ 写成逐次商为循环模的超限递增并，再对投射维数作超限归纳）。三个宇宙中：$M_n(k)$ 半单，$\operatorname{gl.dim} M_n(k) = 0$；${\mathbb{Z}}$ 与 $k[x]$ 是主理想整环，自由模的子模自由，整体维数为 $1$；而 ${\mathbb{Z}}/p^2{\mathbb{Z}}$ 上有周期分解

$$
\cdots \to {\mathbb{Z}}/p^2 \xrightarrow{p} {\mathbb{Z}}/p^2 \xrightarrow{p} {\mathbb{Z}}/p^2 \to {\mathbb{Z}}/p \to 0,
$$

用 $\operatorname{Hom}_{{\mathbb{Z}}/p^2}(-, {\mathbb{Z}}/p)$ 作用后各微分为零，$\operatorname{Ext}^i_{{\mathbb{Z}}/p^2}({\mathbb{Z}}/p, {\mathbb{Z}}/p) \cong {\mathbb{Z}}/p$ 对一切 $i$ 成立，故 $\operatorname{gl.dim} {\mathbb{Z}}/p^2{\mathbb{Z}} = \infty$。

> [!IMPORTANT] 引理 10.20（极小自由分解）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环，$M$ 为有限模。
>
> 1. $M$ 有自由分解 $F_\bullet \to M$，其中 $F_i = A^{b_i}$ 有限且 $d(F_i) \subseteq {\mathfrak{m}} F_{i-1}$（称为**极小自由分解**，minimal free resolution）；
> 2. $b_i = \dim_\kappa \operatorname{Tor}_i^A(\kappa, M)$（称为 Betti 数）；
> 3. 当 $M \ne 0$ 时，$\operatorname{pd}_A M = \sup\{i : \operatorname{Tor}_i^A(\kappa, M) \ne 0\}$。特别地，有限投射模是自由模。

**证明.** (1) 取 $M$ 的极小生成元组 $m_1, \dots, m_{b_0}$（$b_0 = \dim_\kappa M/{\mathfrak{m}} M$），得满射 $F_0 = A^{b_0} \to M$；由于 $F_0 \otimes \kappa \to M \otimes \kappa$ 是同构，核 $K_0 \subseteq {\mathfrak{m}} F_0$。$A$ 为 Noether 环，$K_0$ 有限，对 $K_0$ 重复此构造即可。(2) 由 (1)，$F_\bullet \otimes_A \kappa$ 的微分全为零，故 $\operatorname{Tor}_i^A(\kappa, M) \cong \kappa^{b_i}$。(3) 设 $M \ne 0$，由 Nakayama 引理 $b_0 > 0$。若 $\operatorname{pd} M = p < \infty$，用长度为 $p$ 的投射分解计算 $\operatorname{Tor}$ 得 $\operatorname{Tor}_i^A(\kappa, M) = 0$（$i > p$），于是 $b_i = 0$（$i > p$），$F_\bullet$ 本身是长度 $\le p$ 的投射分解，故 $\operatorname{pd} M = \max\{i : b_i \ne 0\}$。若 $\operatorname{pd} M = \infty$，则 $F_\bullet$ 不能有限，即 $b_i \ne 0$ 对无穷多个 $i$ 成立。特别地，若 $M \ne 0$ 投射则 $\operatorname{pd} M = 0$，$F_1 = 0$，故 $M \cong F_0$ 自由（$M = 0$ 平凡）。 $\blacksquare$

> [!IMPORTANT] 推论 10.21
> Noether 局部环 $(A, {\mathfrak{m}}, \kappa)$ 满足 $\operatorname{gl.dim} A = \operatorname{pd}_A \kappa$。

**证明.** 由 $\operatorname{Tor}$ 的平衡性，$\operatorname{Tor}_i^A(\kappa, M)$ 可用 $\kappa$ 的投射分解计算，故对非零有限模 $M$ 有 $\operatorname{pd} M = \sup\{i : \operatorname{Tor}^A_i(\kappa, M) \ne 0\} \le \operatorname{pd} \kappa$（$M = 0$ 时显然）。由 Auslander 的结论，$\operatorname{gl.dim} A$ 由循环模（有限模）的投射维数决定，故 $\operatorname{gl.dim} A \le \operatorname{pd} \kappa$，反向不等式平凡。 $\blacksquare$

### 10.2.3 Auslander–Buchsbaum 公式

> [!IMPORTANT] 定理 10.22（Auslander–Buchsbaum 公式）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环，$M \ne 0$ 为有限模且 $\operatorname{pd} M < \infty$，则
>
> $$
> \operatorname{pd} M + \operatorname{depth} M = \operatorname{depth} A .
> $$

**证明.** 对 $t = \operatorname{depth} A$ 归纳：对一切深度为 $t$ 的 Noether 局部环及其上满足条件的模 $M$ 同时证明结论。

  **第一步：$t = 0$。**设 $p = \operatorname{pd} M \ge 1$，取极小自由分解 $0 \to F_p \xrightarrow{d_p} F_{p-1} \to \cdots$。因 ${\mathfrak{m}} \in \operatorname{Ass} A$，有 $0 \ne s \in A$ 使 ${\mathfrak{m}} s = 0$。$d_p$ 的矩阵元素都在 ${\mathfrak{m}}$ 中，故对 $F_p$ 的基向量 $e$ 有 $d_p(se) = s\, d_p(e) = 0$，与 $d_p$ 单射矛盾。故 $p = 0$，$M$ 是非零自由模，$\operatorname{depth} M = \operatorname{depth} A = 0$。

  **第二步：$t \ge 1$ 且 $\operatorname{depth} M \ge 1$。**此时 ${\mathfrak{m}} \notin \operatorname{Ass} A \cup \operatorname{Ass} M$，由素理想回避取 $x \in {\mathfrak{m}}$ 同时为 $A$ 与 $M$ 上的非零因子。由 $0 \to A \xrightarrow{x} A \to A/xA \to 0$ 得 $\operatorname{Tor}_i^A(M, A/xA) = 0$（$i \ge 2$）与 $\operatorname{Tor}_1^A(M, A/xA) = \operatorname{ker}(x\colon M \to M) = 0$，故 $M$ 的极小自由分解模 $x$ 后是 $M/xM$ 在 $A/xA$ 上的极小自由分解，$\operatorname{pd}_{A/xA} M/xM = \operatorname{pd}_A M$。又 $\operatorname{depth}(A/xA) = t - 1$，$\operatorname{depth}(M/xM) = \operatorname{depth} M - 1$（$A/xA$-模的 ${\mathfrak{m}}$-正则序列与 ${\mathfrak{m}}/xA$-正则序列相同），由归纳假设得结论。

  **第三步：$t \ge 1$ 且 $\operatorname{depth} M = 0$。**此时 $M$ 不是自由模（自由模的深度为 $t$），取极小自由分解的第一个合冲 $0 \to K \to F_0 \to M \to 0$，则 $K \ne 0$，$\operatorname{pd} K = \operatorname{pd} M - 1$。由 $\operatorname{Ext}^\bullet_A(\kappa, -)$ 的长正合列与 $\operatorname{Hom}_A(\kappa, F_0) = 0$ 得 $\operatorname{Hom}_A(\kappa, K) = 0$，且 $\operatorname{Hom}_A(\kappa, M) \hookrightarrow \operatorname{Ext}^1_A(\kappa, K)$，故 $\operatorname{depth} K = 1$。对 $K$ 用第二步：$\operatorname{pd} K + 1 = t$，即 $\operatorname{pd} M = t$。 $\blacksquare$

> [!IMPORTANT] 推论 10.23
> 在定理 10.22 的条件下 $\operatorname{pd} M \le \operatorname{depth} A$；若又有 $\operatorname{depth} M = \operatorname{depth} A$，则 $M$ 是自由模。

例如在 $A = k[x,y]_{(x,y)}$ 上，Koszul 复形 $0 \to A \to A^2 \to A \to \kappa \to 0$ 给出 $\operatorname{pd} \kappa = 2$，与 $\operatorname{depth} \kappa = 0$、$\operatorname{depth} A = 2$ 相符；$M = A/(x) \cong k[y]_{(y)}$ 有 $\operatorname{pd} M = 1$、$\operatorname{depth} M = 1$。

### 10.2.4 正则局部环与 Auslander–Buchsbaum–Serre 定理

对 Noether 局部环 $(A, {\mathfrak{m}}, \kappa)$，由 Nakayama 引理 ${\mathfrak{m}}$ 的极小生成元个数等于 $\dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$，而由 Krull 高度定理（第 9.3 节）$\dim A \le \dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$。

> [!NOTE] 定义 10.24（正则局部环）
> 若 $\dim A = \dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$，称 Noether 局部环 $(A, {\mathfrak{m}}, \kappa)$ 为**正则局部环**（regular local ring）；此时 ${\mathfrak{m}}$ 的 $d = \dim A$ 个生成元称为**正则参数系**（regular system of parameters）。Noether 环 $A$ 称为**正则环**（regular ring），若一切 $A_{\mathfrak{p}}$ 都是正则局部环。

域、离散赋值环（如 ${\mathbb{Z}}_{(p)}$、$k[x]_{(x)}$）、$k[x_1, \dots, x_n]_{(x_1, \dots, x_n)}$ 与 $k[[x_1, \dots, x_n]]$ 都是正则局部环。尖点 $k[x,y]_{(x,y)}/(y^2 - x^3)$ 维数为 $1$，而 $x, y$ 的像在 ${\mathfrak{m}}/{\mathfrak{m}}^2$ 中线性无关，不正则。在算术宇宙中，${\mathbb{Z}}[\sqrt5]$ 在 ${\mathfrak{m}} = (2, 1+\sqrt5)$ 处有 ${\mathfrak{m}}^2 = 2{\mathfrak{m}}$，${\mathfrak{m}}/{\mathfrak{m}}^2 \cong {\mathbb{F}}_2^2$，局部环不正则，这反映了 ${\mathbb{Z}}[\sqrt5]$ 不整闭。

> [!IMPORTANT] 引理 10.25
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环，$a \in {\mathfrak{m}} \setminus {\mathfrak{m}}^2$，$\bar A = A/aA$，$\bar{\mathfrak{m}} = {\mathfrak{m}}/aA$。则 $\dim_\kappa \bar{\mathfrak{m}}/\bar{\mathfrak{m}}^2 = \dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2 - 1$。若 $A$ 是维数 $d \ge 1$ 的正则局部环，则 $\bar A$ 是维数 $d - 1$ 的正则局部环。

**证明.** $\bar{\mathfrak{m}}/\bar{\mathfrak{m}}^2 \cong {\mathfrak{m}}/({\mathfrak{m}}^2 + aA)$，而 $a$ 在 ${\mathfrak{m}}/{\mathfrak{m}}^2$ 中的像非零，故维数恰降 $1$。若 $A$ 正则，则 $\dim \bar A \ge d - 1$（第 9.3 节），又 $\dim \bar A \le \dim_\kappa \bar{\mathfrak{m}}/\bar{\mathfrak{m}}^2 = d - 1$，故 $\bar A$ 正则且维数为 $d - 1$。 $\blacksquare$

> [!IMPORTANT] 定理 10.26（正则局部环是整环）
> 正则局部环 $(A, {\mathfrak{m}}, \kappa)$ 是整环。若 $x_1, \dots, x_d$ 是正则参数系，则它是正则序列，每个 $A/(x_1, \dots, x_i)$ 是维数 $d - i$ 的正则局部环，且 $K_\bullet(\mathbf x)$ 是 $\kappa$ 的极小自由分解，$\operatorname{Tor}_i^A(\kappa, \kappa) \cong \bigwedge^i \kappa^d$，$\operatorname{pd}_A \kappa = d$。

**证明.** 对 $d$ 归纳证明整环性。$d = 0$ 时 ${\mathfrak{m}} = 0$，$A$ 是域。先证一个断言：若存在素理想 ${\mathfrak{p}}$ 与 $a \in {\mathfrak{m}}$ 使 ${\mathfrak{p}} \subsetneq aA$，则 ${\mathfrak{p}} = 0$。此时 $a \notin {\mathfrak{p}}$；对 $b \in {\mathfrak{p}}$ 写 $b = ac$，因 ${\mathfrak{p}}$ 为素理想得 $c \in {\mathfrak{p}} \subseteq aA$，于是 $b \in a^2A$，反复进行得 $b \in \bigcap_n a^nA \subseteq \bigcap_n {\mathfrak{m}}^n = 0$（Krull 交定理）。

  设 $d \ge 1$。对 $a \in {\mathfrak{m}} \setminus {\mathfrak{m}}^2$，由引理 10.25 与归纳假设，$A/aA$ 是整环，即 $aA$ 是素理想。若存在这样的 $a$ 使 $aA$ 不是 $A$ 的极小素理想，则 $aA$ 严格包含某个素理想 ${\mathfrak{p}}$，由断言 $0 = {\mathfrak{p}}$ 是素理想，$A$ 为整环。否则每个 $a \in {\mathfrak{m}} \setminus {\mathfrak{m}}^2$ 都落在某个极小素理想中，于是 ${\mathfrak{m}} \subseteq {\mathfrak{m}}^2 \cup {\mathfrak{p}}_1 \cup \cdots \cup {\mathfrak{p}}_r$，其中 ${\mathfrak{p}}_1, \dots, {\mathfrak{p}}_r$ 是 $A$ 的全部（有限多个）极小素理想。素理想回避（允许其中一个理想不是素理想）给出 ${\mathfrak{m}} \subseteq {\mathfrak{m}}^2$ 或 ${\mathfrak{m}} \subseteq {\mathfrak{p}}_j$：前者由 Nakayama 引理推出 ${\mathfrak{m}} = 0$，后者推出 $\dim A = 0$，均与 $d \ge 1$ 矛盾。

  其余断言：$x_1 \in {\mathfrak{m}} \setminus {\mathfrak{m}}^2$，$A$ 为整环，故 $x_1$ 是非零因子；由引理 10.25，$A/x_1A$ 是以 $x_2, \dots, x_d$ 的像为正则参数系的正则局部环，归纳即得正则序列与商的正则性。由定理 10.7，$K_\bullet(\mathbf x)$ 是 $A/{\mathfrak{m}} = \kappa$ 的自由分解，其矩阵元素在 ${\mathfrak{m}}$ 中，故为极小分解；由引理 10.20 得其余结论。 $\blacksquare$

> [!IMPORTANT] 定理 10.27（Auslander–Buchsbaum–Serre）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环。下列条件等价：(i) $A$ 是正则局部环；(ii) $\operatorname{gl.dim} A < \infty$；(iii) $\operatorname{pd}_A \kappa < \infty$。此时 $\operatorname{gl.dim} A = \operatorname{pd}_A \kappa = \dim A$。

**证明.** 由推论 10.21，$\operatorname{gl.dim} A = \operatorname{pd}_A \kappa$，故 (ii)$\Leftrightarrow$(iii)。(i)$\Rightarrow$(iii) 以及等式 $\operatorname{pd}_A \kappa = \dim A$ 由定理 10.26 给出。 $\blacksquare$

**(iii)$\Rightarrow$(i) 的证明要点.** 记 $e = \dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$。一方面，由 Auslander–Buchsbaum 公式与 $\operatorname{depth} \kappa = 0$ 得 $\operatorname{pd}_A \kappa = \operatorname{depth} A$，而 $\operatorname{depth} A \le \dim A$（定理 10.34），又 $\dim A \le e$。另一方面需证 $\operatorname{pd}_A \kappa \ge e$，即 $\operatorname{Tor}_e^A(\kappa, \kappa) \ne 0$：取 ${\mathfrak{m}}$ 的极小生成元 $x_1, \dots, x_e$ 与 $\kappa$ 的极小自由分解 $F_\bullet$，提升 $\mathrm{id}_\kappa$ 得链映射 $\alpha\colon K_\bullet(\mathbf x) \to F_\bullet$；利用两边微分都落在 ${\mathfrak{m}}$ 倍之中，对 $i$ 归纳可证 $\alpha_i \otimes \kappa\colon \bigwedge^i \kappa^e \to F_i \otimes \kappa$ 单射，关键是 $\bigwedge^i \kappa^e \to \bigwedge^{i-1}\kappa^e \otimes_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$ 的单射性，这是线性代数事实。于是 $F_e \ne 0$，$e \le \operatorname{pd}_A \kappa \le \dim A \le e$，$A$ 正则。 $\blacksquare$

> [!IMPORTANT] 推论 10.28（正则性的局部化）
> 若 $A$ 是正则局部环，则对每个素理想 ${\mathfrak{p}}$，$A_{\mathfrak{p}}$ 也是正则局部环。因此 Noether 环是正则环当且仅当它在每个极大理想处的局部化正则。

**证明.** 由定理 10.27，$A/{\mathfrak{p}}$ 有有限长自由分解；局部化正合，它在 ${\mathfrak{p}}$ 处给出 $(A/{\mathfrak{p}})_{\mathfrak{p}} = \kappa({\mathfrak{p}})$ 在 $A_{\mathfrak{p}}$ 上的有限长自由分解，故 $\operatorname{pd}_{A_{\mathfrak{p}}} \kappa({\mathfrak{p}}) < \infty$，再用定理 10.27。 $\blacksquare$

这一推论的直接证明并不容易，定理 10.27 用同调条件“$\operatorname{pd} \kappa < \infty$”替代了对生成元个数的计数，而前者在局部化下保持。另一个用同调方法证明的经典结论是：正则局部环是唯一因子分解整环。证明从略，其要点是对维数归纳：取 $x \in {\mathfrak{m}} \setminus {\mathfrak{m}}^2$，则 $xA$ 是素理想；由推论 10.28 与归纳假设，$A_x$ 在各素理想处的局部化都是唯一因子分解整环，故对高度为 $1$ 的素理想 ${\mathfrak{p}}$，${\mathfrak{p}} A_x$ 是秩 $1$ 的投射 $A_x$-模；${\mathfrak{p}}$ 在 $A$ 上有有限自由分解，由此 ${\mathfrak{p}} A_x$ 是稳定自由模，而秩 $1$ 的稳定自由模是自由模，于是 ${\mathfrak{p}} A_x$ 是主理想，$A_x$ 是唯一因子分解整环；最后由 $x$ 是素元推出 $A$ 是唯一因子分解整环。

> [!IMPORTANT] 定理 10.29（Hilbert 合冲定理）
> 设 $k$ 为域，$S = k[x_1, \dots, x_n]$，则 $\operatorname{gl.dim} S = n$。

**证明.** 设 ${\mathfrak{m}}$ 为 $S$ 的极大理想。由 Nullstellensatz，$S/{\mathfrak{m}}$ 是 $k$ 的有限扩张，于是 ${\mathfrak{m}}' = {\mathfrak{m}} \cap k[x_1, \dots, x_{n-1}]$ 是极大理想，$S/{\mathfrak{m}}'S \cong K'[x_n]$（$K'$ 为域）是主理想整环，故 ${\mathfrak{m}} = {\mathfrak{m}}'S + (f)$；对 $n$ 归纳知 ${\mathfrak{m}}$ 由 $n$ 个元素生成。又 $\operatorname{ht} {\mathfrak{m}} = n$（第 9.3 节），故 $S_{\mathfrak{m}}$ 是维数 $n$ 的正则局部环，$\operatorname{gl.dim} S_{\mathfrak{m}} = n$。

  设 $M$ 为有限 $S$-模，取由有限秩自由模组成的自由分解，并令 $K_n$ 为第 $n$ 个合冲模，它是有限表现模。对每个极大理想 ${\mathfrak{m}}$，$(K_n)_{\mathfrak{m}}$ 是 $M_{\mathfrak{m}}$ 的第 $n$ 个合冲模，由 $\operatorname{pd} M_{\mathfrak{m}} \le n$ 知它是投射模；有限表现且局部自由的模是投射模，故 $K_n$ 投射，$\operatorname{pd} M \le n$。由 Auslander 的结论 $\operatorname{gl.dim} S \le n$。又由定理 10.7，$K_\bullet(x_1, \dots, x_n; S)$ 是 $k = S/(x_1, \dots, x_n)$ 的自由分解，$\operatorname{Tor}_n^S(k, k) = H_n(\mathbf x; k) = \bigwedge^n k^n \ne 0$（例 10.5 是 $n = 3$ 的情形），故 $\operatorname{gl.dim} S = n$。 $\blacksquare$

> **注 10.30**：
  对有限生成分次 $S$-模 $M$，可构造极小分次自由分解 $0 \to F_m \to \cdots \to F_0 \to M \to 0$，$F_i = \bigoplus_j S(-j)^{\beta_{ij}}$，其中 $\beta_{ij} = \dim_k \operatorname{Tor}_i^S(k, M)_j$；由于 Koszul 复形分解 $k$，$\operatorname{Tor}_i^S(k, M) \cong H_i(x_1, \dots, x_n; M)$，于是 $m \le n$。整体上，Noether 环 $A$ 的整体维数等于各 $A_{\mathfrak{m}}$ 整体维数的上确界；正则 Noether 环若 Krull 维数无穷（这样的例子存在），则整体维数也无穷，所以“正则”与“整体维数有限”只在局部环或有限维情形下等价。

### 10.2.5 平坦性的局部判据与切片法则

在几何中，判断一族概形是否平坦（见第 13.2 节对光滑与平展态射的刻画）往往难以直接检验对一切模的张量正合性。在 Noether 局部环情形下，$\operatorname{Tor}_1$ 在单个剩余域或理想处的消失便足以保证平坦性。

> [!IMPORTANT] 定理 10.31（平坦性的局部判据）
> 设 $(A, {\mathfrak{m}}, \kappa) \to (B, {\mathfrak{n}})$ 为 Noether 局部环之间的局部环同态，$I \subseteq {\mathfrak{m}}$ 为理想，$M$ 为有限生成 $B$-模。下列条件等价：
>
> 1. $M$ 是平坦 $A$-模；
> 2. $M/IM$ 是平坦 $A/I$-模，且 $\operatorname{Tor}_1^A(A/I, M) = 0$；
> 3. 对一切 $n \ge 1$，$M/I^n M$ 是平坦 $A/I^n$-模；
> 4. $M/IM$ 是平坦 $A/I$-模，且典范满射 $\operatorname{gr}_I(A) \otimes_{A/I} (M/IM) \to \operatorname{gr}_I(M)$ 是同构。
>
>   特别地，取 $I = {\mathfrak{m}}$ 时：$M$ 是平坦 $A$-模当且仅当 $\operatorname{Tor}_1^A(\kappa, M) = 0$。

**证明.** (1)$\Rightarrow$(2) 与 (1)$\Rightarrow$(3) 由平坦性对基变换保持及 $\operatorname{Tor}_1(-, M) = 0$ 直接得到。(1)$\Rightarrow$(4)：对每个 $k \ge 0$，由 $M$ 的平坦性得 $(I^k/I^{k+1}) \otimes_{A/I} (M/IM) \cong (I^k/I^{k+1}) \otimes_A M \xrightarrow{\sim} I^k M/I^{k+1} M$。

  (2)$\Rightarrow$(1)：先证对任意 $A/I$-模 $N$ 有 $\operatorname{Tor}_1^A(N, M) = 0$。取 $A/I$-模短正合列 $0 \to K \to F \to N \to 0$，其中 $F$ 是自由 $A/I$-模。由 $\operatorname{Tor}_1^A(A/I, M) = 0$ 与直和交换性得 $\operatorname{Tor}_1^A(F, M) = 0$；长正合列给出
  
$$
0 \to \operatorname{Tor}_1^A(N, M) \to K \otimes_A M \to F \otimes_A M.
$$

  右端映射即 $K \otimes_{A/I} (M/IM) \to F \otimes_{A/I} (M/IM)$，由 $M/IM$ 的 $A/I$-平坦性它是单射，故 $\operatorname{Tor}_1^A(N, M) = 0$。对满足 $I^m N = 0$ 的任意 $A$-模 $N$，沿滤链 $0 = I^m N \subseteq I^{m-1}N \subseteq \cdots \subseteq N$ 对 $m$ 归纳即得 $\operatorname{Tor}_1^A(N, M) = 0$。现设 ${\mathfrak{a}} \subseteq A$ 为任意理想，记 $K_{\mathfrak{a}} \coloneqq \operatorname{ker}({\mathfrak{a}} \otimes_A M \to M)$。对任意 $n \ge 1$，由 Artin–Rees 引理（引理 9.46）存在 $m \ge n$ 使 ${\mathfrak{a}} \cap I^m \subseteq I^n {\mathfrak{a}}$。对短正合列 $0 \to {\mathfrak{a}}/({\mathfrak{a}} \cap I^m) \to A/I^m \to A/({\mathfrak{a}} + I^m) \to 0$ 取 $- \otimes_A M$，由 $\operatorname{Tor}_1^A(A/({\mathfrak{a}} + I^m), M) = 0$ 知 $({\mathfrak{a}}/({\mathfrak{a}} \cap I^m)) \otimes_A M \to M/I^m M$ 为单射。于是在交换图
  
```mermaid
flowchart LR
    n0_0["\mathfraka ⊗_A M"]
    n0_1["M"]
    n1_0["(\mathfraka/(\mathfraka \cap I^m)) ⊗_A M"]
    n1_1["M/I^m M"]
    n0_0 --> n0_1
    n0_0 --> n1_0
    n0_1 --> n1_1
    n1_0 --> n1_1
```

  中，$K_{\mathfrak{a}}$ 落在左竖箭头的核内，后者由右正合性等于 $({\mathfrak{a}} \cap I^m) \otimes_A M$ 在 ${\mathfrak{a}} \otimes_A M$ 中的像，含于 $I^n({\mathfrak{a}} \otimes_A M)$。由于 ${\mathfrak{a}}$ 有限生成，${\mathfrak{a}} \otimes_A M$ 是有限生成 $B$-模，且 $IB \subseteq {\mathfrak{n}}$，由 Krull 交定理（定理 9.47）得 $K_{\mathfrak{a}} \subseteq \bigcap_{n \ge 1} I^n({\mathfrak{a}} \otimes_A M) = 0$。由平坦性的理想判据，$M$ 是平坦 $A$-模。

  (3)$\Rightarrow$(1)：在上述交换图中，将底部箭头写为 $({\mathfrak{a}}/({\mathfrak{a}} \cap I^m)) \otimes_{A/I^m} (M/I^m M) \to M/I^m M$，其单射性直接来自 $M/I^m M$ 的 $A/I^m$-平坦性，其余论证不变。

  (4)$\Rightarrow$(3)：固定 $n \ge 1$，记 $A_n \coloneqq A/I^n$、$M_n \coloneqq M/I^n M$、$J_k \coloneqq I^k/I^n$，需证对一切 $A_n$-模 $N$ 有 $\operatorname{Tor}_1^{A_n}(N, M_n) = 0$。与 (2)$\Rightarrow$(1) 相同，沿 $I^k N$ 滤链只需验证 $N$ 为 $A/I$-模，进而只需验证 $\operatorname{Tor}_1^{A_n}(A/I, M_n) = 0$，它等价于典范满射 $J_1 \otimes_{A_n} M_n \to I M_n$ 为单射。对 $k = n-1, n-2, \dots, 1$ 作递降归纳证明 $\alpha_k \colon J_k \otimes_{A_n} M_n \to I^k M_n$ 为单射：$k = n - 1$ 即由 (4) 给出的同构 $\operatorname{gr}^{n-1}_I(A) \otimes_{A/I} M_1 \xrightarrow{\sim} \operatorname{gr}^{n-1}_I(M)$；一般步考察交换图（顶行张量均在 $A_n$ 上，右列张量在 $A/I$ 上，且 $I^k M_n/I^{k+1}M_n \cong \operatorname{gr}^k_I(M)$）：
  
```mermaid
flowchart LR
    n0_1["J_k+1\!⊗\! M_n"]
    n0_2["J_k\!⊗\! M_n"]
    n0_3["gr^k_I(A)\!⊗\! M_1"]
    n0_4["0"]
    n1_0["0"]
    n1_1["I^k+1 M_n"]
    n1_2["I^k M_n"]
    n1_3["gr^k_I(M)"]
    n1_4["0"]
    n0_1 --> n0_2
    n0_1 -->|"α_k+1"| n1_1
    n0_2 --> n0_3
    n0_2 -->|"α_k"| n1_2
    n0_3 --> n0_4
    n0_3 -->|"\sim"| n1_3
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
    n1_3 --> n1_4
```

  其中两行均正合。若 $\alpha_k(u) = 0$，则 $u$ 在右端像为零，故来自某 $v \in J_{k+1} \otimes_{A_n} M_n$；此时 $\alpha_{k+1}(v) = 0$，由归纳假设 $v = 0$，从而 $u = 0$。取 $k = 1$ 即得结论。末句因 $A/{\mathfrak{m}} = \kappa$ 为域，任何 $\kappa$-模自动平坦。 $\blacksquare$

> [!IMPORTANT] 推论 10.32（纤维正则元的平坦切片法则）
> 设 $(A, {\mathfrak{m}}, \kappa) \to (B, {\mathfrak{n}})$ 为 Noether 局部环之间的局部同态，$M$ 为有限生成 $B$-模且在 $A$ 上平坦。若 $x \in {\mathfrak{n}}$ 是纤维模 $M/{\mathfrak{m}} M$ 上的非零因子，则 $x$ 是 $M$ 上的非零因子，且 $M/xM$ 仍是平坦 $A$-模。

**证明.** 由定理 10.31(4)（取 $I = {\mathfrak{m}}$），对每个 $k \ge 0$ 有同构 ${\mathfrak{m}}^k M/{\mathfrak{m}}^{k+1}M \cong ({\mathfrak{m}}^k/{\mathfrak{m}}^{k+1}) \otimes_\kappa (M/{\mathfrak{m}} M)$。因 ${\mathfrak{m}}^k/{\mathfrak{m}}^{k+1}$ 是 $\kappa$-线性空间且乘以 $x$ 在 $M/{\mathfrak{m}} M$ 上单射，乘以 $x$ 在每个 ${\mathfrak{m}}^k M/{\mathfrak{m}}^{k+1}M$ 上均为单射。若 $0 \neq m \in M$ 满足 $xm = 0$，由 Krull 交定理 $\bigcap_k {\mathfrak{m}}^k M \subseteq \bigcap_k {\mathfrak{n}}^k M = 0$，存在唯一的 $k \ge 0$ 使 $m \in {\mathfrak{m}}^k M \setminus {\mathfrak{m}}^{k+1}M$，于是 $xm = 0$ 于 ${\mathfrak{m}}^k M/{\mathfrak{m}}^{k+1}M$，矛盾。故 $x$ 是 $M$ 上的非零因子。对短正合列 $0 \to M \xrightarrow{x} M \to M/xM \to 0$ 取 $\operatorname{Tor}_\bullet^A(\kappa, -)$ 长正合列：
  
$$
0 = \operatorname{Tor}_1^A(\kappa, M) \to \operatorname{Tor}_1^A(\kappa, M/xM) \to M/{\mathfrak{m}} M \xrightarrow{x} M/{\mathfrak{m}} M.
$$

  右端映射单射，故 $\operatorname{Tor}_1^A(\kappa, M/xM) = 0$；再由定理 10.31 得 $M/xM$ 在 $A$ 上平坦。 $\blacksquare$

结合第 9.2 节命题 9.30（平坦态射的 Going-down 性质），平坦局部同态 $(A, {\mathfrak{m}}) \to (B, {\mathfrak{n}})$ 还满足**纤维维数公式** $\dim B = \dim A + \dim(B/{\mathfrak{m}} B)$（证明要点：上界对 $\dim A$ 归纳并取 ${\mathfrak{m}}$ 的参数系，下界用 Going-down 把 $A$ 的极大素理想链提升到 $B$ 中极小含 ${\mathfrak{m}} B$ 的素理想之下再与纤维链拼接）。推论 10.32 则是第 13.2 节中由纤维的 Jacobi 条件推出光滑态射平坦的关键代数引理。

## 10.3 Cohen–Macaulay 环、局部上同调与 Gorenstein 环

### 10.3.1 深度不超过维数

> [!IMPORTANT] 引理 10.33
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环，$M, N$ 为非零有限模，则 $\operatorname{Ext}^i_A(N, M) = 0$ 对 $i < \operatorname{depth} M - \dim N$ 成立。

**证明.** 对 $r = \dim N$ 归纳。$N$ 有滤链，逐次商为 $A/{\mathfrak{p}}_j$，${\mathfrak{p}}_j \in \operatorname{Supp} N$，$\dim A/{\mathfrak{p}}_j \le r$；由 $\operatorname{Ext}$ 的长正合列，只需对 $N = A/{\mathfrak{p}}$ 证明。$\dim A/{\mathfrak{p}} < r$ 时由归纳假设即得。设 $\dim A/{\mathfrak{p}} = r$。若 $r = 0$，则 ${\mathfrak{p}} = {\mathfrak{m}}$，结论即定理 10.17。若 $r > 0$，取 $x \in {\mathfrak{m}} \setminus {\mathfrak{p}}$，由 $0 \to A/{\mathfrak{p}} \xrightarrow{x} A/{\mathfrak{p}} \to A/({\mathfrak{p}} + xA) \to 0$ 与 $\dim A/({\mathfrak{p}} + xA) \le r - 1$，归纳假设给出 $\operatorname{Ext}^i_A(A/({\mathfrak{p}} + xA), M) = 0$（$i < \operatorname{depth} M - r + 1$）。长正合列
  
$$
\operatorname{Ext}^i(A/({\mathfrak{p}} + xA), M) \to \operatorname{Ext}^i(A/{\mathfrak{p}}, M) \xrightarrow{x} \operatorname{Ext}^i(A/{\mathfrak{p}}, M) \to \operatorname{Ext}^{i+1}(A/({\mathfrak{p}} + xA), M)
$$

  表明当 $i < \operatorname{depth} M - r$ 时，乘以 $x$ 是有限模 $\operatorname{Ext}^i_A(A/{\mathfrak{p}}, M)$ 的自同构，由 Nakayama 引理它为零。 $\blacksquare$

> [!IMPORTANT] 定理 10.34（深度与维数）
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环，$M \ne 0$ 为有限模。对每个 ${\mathfrak{p}} \in \operatorname{Ass} M$ 有 $\operatorname{depth} M \le \dim A/{\mathfrak{p}}$。特别地 $\operatorname{depth} M \le \dim M \le \dim A$。

**证明.** ${\mathfrak{p}} \in \operatorname{Ass} M$ 给出单射 $A/{\mathfrak{p}} \hookrightarrow M$，故 $\operatorname{Hom}_A(A/{\mathfrak{p}}, M) \ne 0$；由引理 10.33（取 $i = 0$）得 $0 \ge \operatorname{depth} M - \dim A/{\mathfrak{p}}$。$\operatorname{Supp} M$ 的极小素理想属于 $\operatorname{Ass} M$，取其中使 $\dim A/{\mathfrak{p}}$ 最大者即得第二个不等式。 $\blacksquare$

> [!IMPORTANT] 引理 10.35
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环，$M$ 为有限模，${\mathfrak{p}} \in \operatorname{Spec} A$，则 $\operatorname{depth} M_{\mathfrak{p}} + \dim A/{\mathfrak{p}} \ge \operatorname{depth} M$，其中 $M_{\mathfrak{p}}$ 的深度在 $A_{\mathfrak{p}}$ 上计算。

**证明.** 若 $M_{\mathfrak{p}} = 0$ 或 $\operatorname{depth} M \le \dim A/{\mathfrak{p}}$，结论显然。否则对每个 ${\mathfrak{q}} \in \operatorname{Ass} M$，由定理 10.34 有 $\dim A/{\mathfrak{q}} \ge \operatorname{depth} M > \dim A/{\mathfrak{p}}$，故 ${\mathfrak{p}} \not\subseteq {\mathfrak{q}}$。由素理想回避取 $x \in {\mathfrak{p}}$ 不属于任何 ${\mathfrak{q}} \in \operatorname{Ass} M$，它是 $M$ 上的非零因子，其像是 $M_{\mathfrak{p}}$ 上的非零因子且属于 ${\mathfrak{p}} A_{\mathfrak{p}}$。由推论 10.18(1)，$M/xM$ 与 $M_{\mathfrak{p}}/xM_{\mathfrak{p}}$ 的深度各降 $1$，对 $\operatorname{depth} M$ 归纳即得。 $\blacksquare$

### 10.3.2 Cohen–Macaulay 模与环

> [!NOTE] 定义 10.36（Cohen–Macaulay 模与环）
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环。有限模 $M$ 称为 **Cohen–Macaulay 模**（Cohen–Macaulay module），若 $M = 0$ 或 $\operatorname{depth} M = \dim M$；若 $\operatorname{depth} M = \dim A$，称 $M$ 为**极大 Cohen–Macaulay 模**（maximal Cohen–Macaulay module）。$A$ 作为自身的模是 Cohen–Macaulay 模时，称 $A$ 为 Cohen–Macaulay 局部环。Noether 环 $A$ 称为 **Cohen–Macaulay 环**，若一切 $A_{\mathfrak{p}}$ 都是 Cohen–Macaulay 局部环。

> [!IMPORTANT] 定理 10.37（Cohen–Macaulay 局部环的基本性质）
> 设 $(A, {\mathfrak{m}})$ 为维数 $d$ 的 Cohen–Macaulay 局部环。
>
> 1. 每个 ${\mathfrak{p}} \in \operatorname{Ass} A$ 满足 $\dim A/{\mathfrak{p}} = d$；特别地 $A$ 无嵌入素理想且等维。
> 2. 对 $x_1, \dots, x_r \in {\mathfrak{m}}$：$\mathbf x$ 是正则序列当且仅当 $\dim A/(\mathbf x) = d - r$；此时 $A/(\mathbf x)$ 是维数 $d - r$ 的 Cohen–Macaulay 环。特别地，每个参数系都是正则序列。
> 3. 对每个素理想 ${\mathfrak{p}}$，$A_{\mathfrak{p}}$ 是 Cohen–Macaulay 局部环，且 $\operatorname{ht} {\mathfrak{p}} + \dim A/{\mathfrak{p}} = d$。

**证明.** (1) 由定理 10.34，$d = \operatorname{depth} A \le \dim A/{\mathfrak{p}} \le d$。

  (2) 设 $\mathbf x$ 是正则序列。$x_1$ 是非零因子，不属于任何极小素理想（它们都在 $\operatorname{Ass} A$ 中），故 $\dim A/x_1A = d - 1$（第 9.3 节）；又由推论 10.18，$\operatorname{depth} A/x_1A = d - 1$，于是 $A/x_1A$ 是维数 $d - 1$ 的 Cohen–Macaulay 环，归纳即得。反之设 $\dim A/(\mathbf x) = d - r$。每模去一个元素维数至多降 $1$，故 $\dim A/(x_1, \dots, x_i) = d - i$ 对一切 $i$ 成立。若 $x_1$ 是零因子，则 $x_1 \in {\mathfrak{p}}$ 对某个 ${\mathfrak{p}} \in \operatorname{Ass} A$ 成立，由 (1) 得 $\dim A/x_1A \ge \dim A/{\mathfrak{p}} = d$，矛盾。故 $x_1$ 是非零因子，$A/x_1A$ 是维数 $d - 1$ 的 Cohen–Macaulay 环，对 $x_2, \dots, x_r$ 归纳。

  (3) 由引理 10.35，$\operatorname{depth} A_{\mathfrak{p}} \ge d - \dim A/{\mathfrak{p}}$；由定理 10.34，$\operatorname{depth} A_{\mathfrak{p}} \le \dim A_{\mathfrak{p}} = \operatorname{ht} {\mathfrak{p}}$；而链的拼接总给出 $\operatorname{ht} {\mathfrak{p}} + \dim A/{\mathfrak{p}} \le d$。于是
  
$$
d - \dim A/{\mathfrak{p}} \le \operatorname{depth} A_{\mathfrak{p}} \le \operatorname{ht} {\mathfrak{p}} \le d - \dim A/{\mathfrak{p}},
$$

  各处取等号。 $\blacksquare$

#### 例 10.38（Cohen–Macaulay 环与反例）

  (1) 由定理 10.26，正则局部环的正则参数系是长度为 $\dim A$ 的正则序列，故正则环是 Cohen–Macaulay 环；${\mathbb{Z}}$、$k[x_1, \dots, x_n]$ 与 Dedekind 整环都是。若 $A$ 为 Cohen–Macaulay 环、$x \in A$ 为非零因子，则在各局部化中应用定理 10.37(2) 可知 $A/xA$ 仍是 Cohen–Macaulay 环，故超曲面 $k[x_1, \dots, x_n]/(f)$（$f \ne 0$）都是 Cohen–Macaulay 环。

  (2) 零维 Noether 局部环都是 Cohen–Macaulay 的。一维约化 Noether 局部环也是：因无非零幂零元，$\operatorname{Ass} A$ 仅由极小素理想组成，${\mathfrak{m}} \notin \operatorname{Ass} A$，故 ${\mathfrak{m}}$ 含非零因子，$\operatorname{depth} A \ge 1 = \dim A$。例如十字形曲线 $k[x,y]_{(x,y)}/(xy)$（$x + y$ 是非零因子）与 ${\mathbb{Z}}[\sqrt5]_{(2, 1+\sqrt5)}$。

  (3) $A = k[x,y]_{(x,y)}/(x^2, xy)$ 不是 Cohen–Macaulay 的：$\bar x \ne 0$ 而 ${\mathfrak{m}} \bar x = 0$，故 $\operatorname{depth} A = 0 < 1 = \dim A$；与定理 10.37(1) 相符，$\operatorname{Ass} A = \{(x), (x,y)\}$ 含嵌入素理想。

  (4) 两张平面 $A = k[x,y,z,w]_{{\mathfrak{m}}}/I$，$I = (x,y) \cap (z,w) = (xz, xw, yz, yw)$，${\mathfrak{m}} = (x,y,z,w)$。$A$ 是约化环，$\operatorname{Ass} A = \{(x,y), (z,w)\}$，两个分支的维数都是 $2$，满足定理 10.37(1)。但 $x - z$ 不在两个极小素理想中，是非零因子，而 $A/(x - z) \cong k[x,y,w]_{{\mathfrak{m}}}/(x^2, xy, xw, yw)$ 中 $\bar x \ne 0$ 被极大理想零化，故 $\operatorname{depth} A = 1 < 2$，$A$ 不是 Cohen–Macaulay 的。

> [!WARNING] 等维且无嵌入素理想不足以保证 Cohen–Macaulay
> 定理 10.37(1) 只是必要条件，例 10.38(4) 的两张平面说明它不充分。失效由深度度量，等价地由 $\operatorname{Ext}^1_A(\kappa, A) \ne 0$ 或局部上同调 $H^1_{\mathfrak{m}}(A) \ne 0$ 度量（例 10.43）：去掉原点后两张平面不再连通，这类障碍在深度至少为 $2$ 的环中不会出现。另一种看法是平坦性：令 $u = x - z$、$v = y - w$，$A$ 是 $B = k[u,v]_{(u,v)}$ 上的有限模，一般纤维由两张平面各贡献一点，长度为 $2$，而原点纤维 $A/(u,v)A \cong k[x,y]/(x,y)^2$ 的长度为 $3$，故 $A$ 在正则环 $B$ 上不平坦。一般地，设 $B \to A$ 是 Noether 局部环之间的有限局部同态，$B$ 正则且 $\dim A = \dim B$，则 $A$ 在 $B$ 上平坦当且仅当 $A$ 是 Cohen–Macaulay 环：$A$ 作为有限 $B$-模平坦即自由，而由 Auslander–Buchsbaum 公式 $\operatorname{pd}_B A + \operatorname{depth}_B A = \dim B$，且 $A$ 作为 $B$-模的深度等于 $\operatorname{depth} A$，故 $A$ 自由当且仅当 $\operatorname{depth} A = \dim B = \dim A$。

> [!IMPORTANT] 定理 10.39（无混合性定理）
> 设 $A$ 为 Cohen–Macaulay 环，$I = (x_1, \dots, x_r)$ 为真理想且 $\operatorname{ht} I = r$。则 $I$ **无混合**（unmixed）：$A/I$ 的每个相伴素理想都是 $I$ 的极小素理想，且高度为 $r$。

**证明.** 设 ${\mathfrak{p}} \in \operatorname{Ass}_A(A/I)$，令 $B = A_{\mathfrak{p}}$，它是 Cohen–Macaulay 局部环，且 ${\mathfrak{p}} B \in \operatorname{Ass}_B(B/IB)$，即 $\operatorname{depth} B/IB = 0$。$IB$ 的每个极小素理想 ${\mathfrak{q}}$ 满足 $\operatorname{ht} {\mathfrak{q}} \le r$（Krull 高度定理）与 $\operatorname{ht} {\mathfrak{q}} \ge \operatorname{ht} I = r$，由定理 10.37(3) 得 $\dim B/{\mathfrak{q}} = \dim B - r$，从而 $\dim B/IB = \dim B - r$。由定理 10.37(2)，$\mathbf x$ 在 $B$ 中是正则序列且 $B/IB$ 是 Cohen–Macaulay 环，其深度为 $0$，故维数为 $0$。于是 ${\mathfrak{p}} B$ 是 $IB$ 的极小素理想且 $\operatorname{ht} {\mathfrak{p}} = \dim B = r$。 $\blacksquare$

在 $k[x_1, \dots, x_n]$ 中，由 $\operatorname{ht} I$ 个元素生成的理想因此都是无混合的。高度条件不可去掉：$(xy, xz) = (x) \cap (y, z)$ 的高度为 $1$ 却有两个生成元，其相伴素理想的高度为 $1$ 与 $2$；$(x^2, xy) = (x) \cap (x^2, y)$ 带有嵌入分支。

### 10.3.3 局部上同调

> [!NOTE] 定义 10.40（局部上同调）
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环。对 $A$-模 $M$ 令 $\Gamma_{\mathfrak{m}}(M) = \{m \in M : {\mathfrak{m}}^t m = 0 \text{ 对某个 } t\}$，它是左正合函子。其右导出函子 $H^i_{\mathfrak{m}}(M) \coloneqq R^i\Gamma_{\mathfrak{m}}(M)$ 称为 $M$ 的**局部上同调**（local cohomology）。由 $\Gamma_{\mathfrak{m}}(M) = \varinjlim_t \operatorname{Hom}_A(A/{\mathfrak{m}}^t, M)$ 与滤过余极限的正合性，$H^i_{\mathfrak{m}}(M) \cong \varinjlim_t \operatorname{Ext}^i_A(A/{\mathfrak{m}}^t, M)$。

> [!IMPORTANT] 命题 10.41（Čech 复形与 Koszul 复形）
> 设 $x_1, \dots, x_n \in {\mathfrak{m}}$ 满足 $\sqrt{(x_1, \dots, x_n)} = {\mathfrak{m}}$。Čech 复形
>
> $$
> \check C^\bullet(\mathbf x; M)\colon 0 \to M \to \bigoplus_i M_{x_i} \to \bigoplus_{i<j} M_{x_ix_j} \to \cdots \to M_{x_1\cdots x_n} \to 0
> $$
>
>   （微分为带交错符号的局部化映射）满足 $H^i_{\mathfrak{m}}(M) \cong H^i(\check C^\bullet(\mathbf x; M))$。并且 $\check C^\bullet(\mathbf x; M) \cong \varinjlim_t \operatorname{Hom}_A(K_\bullet(x_1^t, \dots, x_n^t), M)$，转移映射由 $K_\bullet(\mathbf x^{t+1}) \to K_\bullet(\mathbf x^t)$，$e_j \mapsto x_j e_j$ 诱导。

**证明要点.** $n = 1$ 时 $\varinjlim(M \xrightarrow{x} M \xrightarrow{x} \cdots) = M_x$，一般情形由张量积分解（命题 10.4(4)）得到第二个同构。$H^0(\check C^\bullet) = \operatorname{ker}(M \to \bigoplus M_{x_i})$ 由被各 $x_i$ 的幂零化的元素组成，因 $\sqrt{(\mathbf x)} = {\mathfrak{m}}$，它等于 $\Gamma_{\mathfrak{m}}(M)$。$\check C^\bullet(\mathbf x; -)$ 是正合函子，关键一步是验证对内射模 $E$，$\check C^\bullet(\mathbf x; E)$ 在正次数正合；于是 $\{H^i(\check C^\bullet(\mathbf x; -))\}$ 是可消去的上同调 $\delta$-函子，与 $R^i\Gamma_{\mathfrak{m}}$ 同构（导出函子的一般框架见卷一·第 10 章）。 $\blacksquare$

> [!IMPORTANT] 定理 10.42（Grothendieck 消失与非消失定理）
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环，$M \ne 0$ 为有限模，$t = \operatorname{depth} M$，$d = \dim M$。
>
> 1. $H^i_{\mathfrak{m}}(M) = 0$（$i < t$），且 $H^t_{\mathfrak{m}}(M) \ne 0$；
> 2. $H^i_{\mathfrak{m}}(M) = 0$（$i > d$），且 $H^d_{\mathfrak{m}}(M) \ne 0$。
>
>   特别地，$M$ 是 Cohen–Macaulay 模当且仅当恰有一个 $i$ 使 $H^i_{\mathfrak{m}}(M) \ne 0$。

**(1) 的证明.** 由引理 10.33（$\dim A/{\mathfrak{m}}^s = 0$），$\operatorname{Ext}^i_A(A/{\mathfrak{m}}^s, M) = 0$ 对 $i < t$ 成立，取正向极限得消失性。非消失性对 $t$ 归纳：$t = 0$ 时 $\Gamma_{\mathfrak{m}}(M) \supseteq (0 :_M {\mathfrak{m}}) \ne 0$。$t \ge 1$ 时取 $M$-正则元 $x \in {\mathfrak{m}}$，短正合列 $0 \to M \xrightarrow{x} M \to M/xM \to 0$ 给出正合列 $0 = H^{t-1}_{\mathfrak{m}}(M) \to H^{t-1}_{\mathfrak{m}}(M/xM) \to H^t_{\mathfrak{m}}(M) \xrightarrow{x} H^t_{\mathfrak{m}}(M)$。由推论 10.18，$\operatorname{depth} M/xM = t - 1$，归纳假设给出 $H^{t-1}_{\mathfrak{m}}(M/xM) \ne 0$，故 $x$ 在 $H^t_{\mathfrak{m}}(M)$ 上有非零核，$H^t_{\mathfrak{m}}(M) \ne 0$。 $\blacksquare$

**(2) 的证明要点.** 取 $x_1, \dots, x_d \in {\mathfrak{m}}$ 使 $\dim M/(\mathbf x)M = 0$，则 $\sqrt{(\mathbf x) + \operatorname{Ann} M} = {\mathfrak{m}}$。局部上同调只依赖于 $M$ 作为 $A/\operatorname{Ann} M$-模的结构，故可在 $A/\operatorname{Ann} M$ 上用 $\mathbf x$ 的像计算，命题 10.41 中长度为 $d$ 的 Čech 复形给出 $i > d$ 时的消失性。由 Čech 复形的最高次项，$H^d_{\mathfrak{m}}(M) \cong \varinjlim_s M/(x_1^s, \dots, x_d^s)M$，转移映射为乘以 $x_1\cdots x_d$。$M$ 为 Cohen–Macaulay 模时 $\mathbf x$ 是 $M$-正则序列，这些转移映射都是单射，故极限非零。一般情形证明从略：关键困难在于说明 $M/(\mathbf x)M$ 中的元素不会在极限中消失；标准做法是完备化后由 Cohen 结构定理（定理 9.50）把 $\hat A$ 写成完备正则局部环 $R$ 的商，由局部对偶把 $H^d_{\mathfrak{m}}(M)$ 的 Matlis 对偶化为 $\operatorname{Ext}^{\dim R - d}_R(M, R)$，再由 $R$ 为 Cohen–Macaulay 环得到后者非零。 $\blacksquare$

#### 例 10.43（局部上同调的计算）

  (1) 对 $S = k[x,y]$ 与 ${\mathfrak{m}} = (x, y)$（分次情形同样适用上述定义），Čech 复形为 $S \to S_x \oplus S_y \to S_{xy}$。$S_x \cap S_y = S$ 推出 $H^0_{\mathfrak{m}}(S) = H^1_{\mathfrak{m}}(S) = 0$，而 $H^2_{\mathfrak{m}}(S) = S_{xy}/(S_x + S_y)$ 以 $x^{-a}y^{-b}$（$a, b \ge 1$）为 $k$-基。它不是有限生成模，但每个元素都被 ${\mathfrak{m}}$ 的幂零化。

  (2) 对例 10.38(4) 的两张平面 $A$，有短正合列 $0 \to A \to A/(x,y) \oplus A/(z,w) \to \kappa \to 0$。$A/(x,y)$ 与 $A/(z,w)$ 是二维正则局部环，其 $H^0_{\mathfrak{m}}, H^1_{\mathfrak{m}}$ 为零，而 $H^0_{\mathfrak{m}}(\kappa) = \kappa$，$H^i_{\mathfrak{m}}(\kappa) = 0$（$i > 0$）。长正合列给出 $H^0_{\mathfrak{m}}(A) = 0$，$H^1_{\mathfrak{m}}(A) \cong \kappa$，$H^2_{\mathfrak{m}}(A) \cong H^2_{\mathfrak{m}}(A/(x,y)) \oplus H^2_{\mathfrak{m}}(A/(z,w))$。两个非零的局部上同调再次说明 $A$ 不是 Cohen–Macaulay 环。

### 10.3.4 Gorenstein 环与对偶化模导引

设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环。对深度为 $t$ 的有限模 $M$，称 $r(M) = \dim_\kappa \operatorname{Ext}^t_A(\kappa, M)$ 为 $M$ 的**型**（type）。$A$ 的子模 $(0 :_A {\mathfrak{m}}) \cong \operatorname{Hom}_A(\kappa, A)$ 称为 $A$ 的**基座**（socle）；对 Artin 局部环，$\operatorname{depth} A = 0$，故 $r(A) = \dim_\kappa (0 :_A {\mathfrak{m}})$ 即基座的维数。

> [!NOTE] 定义 10.44（Gorenstein 环）
> Noether 局部环 $A$ 称为 **Gorenstein 局部环**（Gorenstein local ring），若 $A$ 作为自身的模有有限内射维数 $\operatorname{inj.dim}_A A < \infty$。Noether 环称为 Gorenstein 环，若它在一切素理想处的局部化都是 Gorenstein 局部环。

> [!IMPORTANT] 定理 10.45（Gorenstein 环的刻画）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为维数 $d$ 的 Noether 局部环。下列条件等价：(i) $A$ 是 Gorenstein 环；(ii) $\operatorname{Ext}^i_A(\kappa, A) = 0$（$i \ne d$）且 $\operatorname{Ext}^d_A(\kappa, A) \cong \kappa$；(iii) $A$ 是 Cohen–Macaulay 环且 $r(A) = 1$；(iv) $A$ 是 Cohen–Macaulay 环，且对某个（从而每个）参数系 $\mathbf x$，Artin 环 $A/(\mathbf x)$ 的基座是一维的。此时 $\operatorname{inj.dim}_A A = d$。

**证明要点.** 核心是 Bass 的结论：非零有限模 $N$ 的内射维数等于 $\sup\{i : \operatorname{Ext}^i_A(\kappa, N) \ne 0\}$，且有限时等于 $\operatorname{depth} A$。由此 (i)$\Rightarrow$(ii) 中 $\operatorname{Ext}^i(\kappa, A)$ 只能在 $i = \operatorname{depth} A = \operatorname{inj.dim} A$ 处非零，再结合 $\dim A \le \operatorname{inj.dim} A$ 与 Matlis 对偶得 $\operatorname{depth} A = d$ 及该 $\operatorname{Ext}$ 一维；(ii)$\Rightarrow$(iii) 由定理 10.17 直接得到。(iii)$\Leftrightarrow$(iv) 来自同构 $\operatorname{Ext}^d_A(\kappa, A) \cong \operatorname{Hom}_{A/(\mathbf x)}(\kappa, A/(\mathbf x))$（习题 10.5）。(iv)$\Rightarrow$(i) 需证明基座一维的 Artin 局部环自内射，并用正则序列把有限内射维数提升回 $A$；证明从略。 $\blacksquare$

正则局部环是 Gorenstein 环：$\operatorname{gl.dim} A = d$ 迫使每个模的内射维数 $\le d$。若 $R$ 是 Gorenstein 局部环、$\mathbf f = f_1, \dots, f_c$ 是 $R$-正则序列，则 $R/(\mathbf f)$ 也是 Gorenstein 环（证明从略；与此相关，推论 10.8 给出 $\operatorname{Ext}^i_R(R/(\mathbf f), R)$ 只在 $i = c$ 处非零且同构于 $R/(\mathbf f)$）；$R$ 正则时称 $R/(\mathbf f)$ 为**完全交**（complete intersection）。Artin 情形下：$k[x,y]/(x^2, y^2)$ 的基座为 $k\cdot xy$，是 Gorenstein 环；$k[x,y]/(x,y)^2$ 的基座为 $kx \oplus ky$，是 Cohen–Macaulay 环而非 Gorenstein 环；$k[x,y,z]/(xy, xz, yz, x^2 - y^2, x^2 - z^2)$ 以 $1, x, y, z, x^2$ 为基，基座为 $k\cdot x^2$，是 Gorenstein 环，但其定义理想需要 $5$ 个生成元而高度为 $3$，不是完全交。于是有严格的包含链：正则 $\subsetneq$ 完全交 $\subsetneq$ Gorenstein $\subsetneq$ Cohen–Macaulay，最后一个包含的严格性由 $k[x,y]/(x,y)^2$ 给出，前两个由尖点与上述五个二次关系的例子给出。

> [!NOTE] 定义 10.46（典范模）
> 设 $A$ 为维数 $d$ 的 Cohen–Macaulay 局部环。有限模 $\omega_A$ 称为 $A$ 的**典范模**（canonical module，或对偶化模），若它是型为 $1$ 的极大 Cohen–Macaulay 模且内射维数有限。

关于典范模有下列事实（证明从略）：典范模若存在则在同构意义下唯一；若 $A = R/I$，$R$ 为 Gorenstein 局部环，则 $\omega_A \cong \operatorname{Ext}^{c}_R(A, R)$，$c = \dim R - \dim A$，特别地完备 Cohen–Macaulay 局部环都有典范模；$A$ 是 Gorenstein 环当且仅当 $\omega_A \cong A$。对超曲面 $A = R/(f)$（$R$ 正则，$0 \ne f \in {\mathfrak{m}}_R$），推论 10.8 给出 $\omega_A = \operatorname{Ext}^1_R(A, R) \cong A$。典范模的意义在于**局部对偶**（local duality）：记 $E = E_A(\kappa)$ 为 $\kappa$ 的内射包，对有限模 $M$ 有

$$
H^i_{\mathfrak{m}}(M) \cong \operatorname{Hom}_A\bigl(\operatorname{Ext}^{d-i}_A(M, \omega_A), E\bigr).
$$

取 $M = A$ 得 $H^d_{\mathfrak{m}}(A) \cong \operatorname{Hom}_A(\omega_A, E)$，于是 $A$ 是 Gorenstein 环当且仅当 $H^d_{\mathfrak{m}}(A) \cong E$。局部对偶的分次形式施于射影簇的仿射锥，正是第 13.1 节中纯 $n$ 维 Cohen–Macaulay 射影概形 $X$ 上 Serre 对偶 $H^i(X, \mathcal F)^\vee \cong \operatorname{Ext}^{n-i}(\mathcal F, \omega_X)$ 的代数来源：Cohen–Macaulay 性保证对偶只涉及一个 $\operatorname{Ext}$，Gorenstein 性则使对偶化层 $\omega_X$ 是可逆层。

## 10.4 符号与形式化镜像

### 10.4.1 SymPy：分次 Koszul 同调

——

#### 数值与代码镜像：SymPy：在 ${\mathbb{Q}}[x,y,z]$ 的各分次片上计算 Koszul 同调

对齐次元素 $f_1, \dots, f_n \in S = {\mathbb{Q}}[x,y,z]$（次数 $d_j$），Koszul 复形在次数 $t$ 的分片为 $K_{i,t} = \bigoplus_{|J| = i} S_{t - d_J}$，其中 $d_J = \sum_{j \in J} d_j$，每片都是有限维 ${\mathbb{Q}}$-线性空间。下面的脚本以“指标子集 $J$ 与单项式”为基写出微分矩阵，用有理数精确秩计算 $\dim H_{i,t} = \dim K_{i,t} - \operatorname{rank} d_{i,t} - \operatorname{rank} d_{i+1,t}$，比较正则序列 $(x, y, z)$ 与非正则序列 $(xy, xz)$，并由定理 10.13 读出理想深度 $n - \max\{i : H_i \ne 0\}$（在所算次数范围内）。

```python
from itertools import combinations, combinations_with_replacement
from sympy import symbols, Poly, Matrix

X = symbols("x y z")
x, y, z = X

def mons(t):
    # 次数为 t 的单项式，记为指数向量
    if t < 0:
        return []
    return [tuple(c.count(k) for k in range(3))
            for c in combinations_with_replacement(range(3), t)]

def basis(degs, i, t):
    # 第 i 项在次数 t 的基：指标子集 J 与单项式 m
    return [(J, m) for J in combinations(range(len(degs)), i)
            for m in mons(t - sum(degs[j] for j in J))]

def dmat(fs, i, t):
    # 微分 d 从第 i 项到第 i-1 项在次数 t 的有理矩阵
    P = [Poly(f, *X) for f in fs]
    degs = [p.total_degree() for p in P]
    src, tgt = basis(degs, i, t), basis(degs, i - 1, t)
    row = {b: r for r, b in enumerate(tgt)}
    M = Matrix.zeros(len(tgt), len(src))
    for c, (J, m) in enumerate(src):
        for a, j in enumerate(J):
            Jp = J[:a] + J[a + 1:]
            for e, coef in P[j].terms():
                mm = tuple(u + v for u, v in zip(e, m))
                M[row[(Jp, mm)], c] += (-1) ** a * coef
    return M

def hdims(fs, t):
    # 各 Koszul 同调在次数 t 的维数
    n = len(fs)
    degs = [Poly(f, *X).total_degree() for f in fs]
    rk = [0] + [dmat(fs, i, t).rank() for i in range(1, n + 1)] + [0]
    return [len(basis(degs, i, t)) - rk[i] - rk[i + 1] for i in range(n + 1)]

for fs, name in [((x, y, z), "(x, y, z)"), ((x * y, x * z), "(xy, xz)")]:
    print("Koszul homology of", name)
    top = 0
    for t in range(7):
        h = hdims(fs, t)
        top = max([top] + [i for i in range(len(h)) if h[i] != 0])
        print("  t =", t, " dim H0..Hn =", h)
    print("  grade = n - max i with Hi != 0 :", len(fs) - top)

d1, d2, d3 = (dmat((x, y, z), i, 4) for i in (1, 2, 3))
print("d1*d2 == 0:", (d1 * d2).is_zero_matrix, " d2*d3 == 0:", (d2 * d3).is_zero_matrix)
print("sizes at t = 4:", d1.shape, d2.shape, d3.shape)
```

  **运行结果**：对 $(x, y, z)$，$t = 0$ 时输出 `[1, 0, 0, 0]`，$t = 1, \dots, 6$ 时输出全零列表，脚本报告 grade 为 $3$；对 $(xy, xz)$，$H_0$ 在 $t = 0, 1, \dots, 6$ 的维数依次为 $1, 3, 4, 5, 6, 7, 8$，$H_1$ 依次为 $0, 0, 0, 1, 2, 3, 4$，$H_2$ 恒为 $0$，脚本报告 grade 为 $1$；在 $t = 4$ 处 $d_1 d_2$ 与 $d_2 d_3$ 均为零矩阵（两次输出 `True`），三个矩阵的尺寸为 $15 \times 30$、$30 \times 18$、$18 \times 3$，即 $K_{0,4}, \dots, K_{3,4}$ 的维数 $15, 30, 18, 3$。

  **解读**：第一组数据说明 $K_\bullet(x, y, z; S)$ 除 $H_{0,0} = k$ 外处处正合，与定理 10.7 一致。第二组中 $H_0 = S/(xy, xz)$ 的维数 $t + 2$（$t \ge 1$）来自 $k[y,z]_t$ 加上 $x^t$；$H_1$ 的维数 $t - 2$（$t \ge 3$）恰为 $(S/xS)(-3)$ 的 Hilbert 函数，与正文中 $H_1 \cong S/(x)$ 由次数为 $3$ 的类 $(z, -y)$ 生成相符；$H_2 = 0$ 而 $H_1 \ne 0$ 给出 $\operatorname{depth}_{(xy, xz)} S = 2 - 1 = 1$。

——

### 10.4.2 Lean 4：Koszul 微分与非零因子

——

#### 数值与代码镜像：Lean 4：三元素 Koszul 复形满足 $d \circ d = 0$

下面的 Lean 4 代码在任意交换环 $R$ 上，按例 10.5 的基与矩阵，把三元素 $a, b, c$ 的 Koszul 微分写成坐标函数：$K_1$ 与 $K_2$ 都是 $R^3$，$K_2$ 的三个坐标依次对应 $e_1 \wedge e_2, e_1 \wedge e_3, e_2 \wedge e_3$。定理 `d1_d2` 与 `d2_d3` 陈述相邻微分的复合为零，证明思路是展开定义（并用 `Prod.mk.injEq` 把三元组相等拆成三个分量相等）后由 `ring` 完成多项式恒等式的验证。第二部分不借助库中的现成概念，直接写出“非零因子”的定义（正则序列定义中条件 (1) 的基本单元），证明两个非零因子之积仍是非零因子，并验证 $2$ 是 ${\mathbb{Z}}$ 上的非零因子。

```lean
import Mathlib

namespace KoszulMirror

variable {R : Type*} [CommRing R]

-- 三元素 a, b, c 的 Koszul 复形：K1 与 K2 都取秩 3 的自由模
-- K2 的三个坐标依次对应 e1 与 e2、e1 与 e3、e2 与 e3 的外积
def d1 (a b c : R) (v : Prod R (Prod R R)) : R :=
  a * v.1 + b * v.2.1 + c * v.2.2

def d2 (a b c : R) (v : Prod R (Prod R R)) : Prod R (Prod R R) :=
  (-b * v.1 - c * v.2.1, a * v.1 - c * v.2.2, a * v.2.1 + b * v.2.2)

def d3 (a b c : R) (s : R) : Prod R (Prod R R) :=
  (c * s, -b * s, a * s)

-- 复形条件：相邻两个微分的复合为零
theorem d1_d2 (a b c : R) (v : Prod R (Prod R R)) :
    d1 a b c (d2 a b c v) = 0 := by
  simp only [d1, d2]
  ring

theorem d2_d3 (a b c : R) (s : R) :
    d2 a b c (d3 a b c s) = (0, 0, 0) := by
  simp only [d2, d3, Prod.mk.injEq]
  refine And.intro ?_ (And.intro ?_ ?_) <;> ring

-- 非零因子：乘以 x 的映射是单射
def IsNZD (x : R) : Prop := forall r : R, x * r = 0 -> r = 0

theorem IsNZD.mul {x y : R} (hx : IsNZD x) (hy : IsNZD y) :
    IsNZD (x * y) := by
  intro r h
  apply hy r
  apply hx (y * r)
  rw [<- mul_assoc]
  exact h

example : IsNZD (2 : Int) := by
  intro r h
  exact (mul_eq_zero.mp h).resolve_left (by norm_num)

end KoszulMirror
```

  **说明**：记 $v = (p, q, r)$，`d1_d2` 展开后是恒等式 $a(-bp - cq) + b(ap - cr) + c(aq + br) = 0$，即例 10.5 中 $d_1 d_2 = 0$ 的逐分量形式；`d2_d3` 对应 $d_2 d_3 = 0$。`IsNZD.mul` 的证明先用 $y$ 的非零因子性把目标化为 $y r = 0$，再用 $x$ 的非零因子性化为 $x(yr) = 0$，最后由结合律回到假设。最后一个例子用到整数环无零因子的引理 `mul_eq_zero`。

——

> [!NOTE] 分类不变量账本与跨章联系：深度、维数与同调维数
> - **深度的等价刻画**：对 Noether 局部环上的有限模 $M$，$\operatorname{depth} M$ 等于 ${\mathfrak{m}}$ 中极大 $M$-正则序列的公共长度，等于 $\min\{i : \operatorname{Ext}^i_A(\kappa, M) \ne 0\}$，等于 $n - \max\{i : H_i(\mathbf x; M) \ne 0\}$（$\mathbf x$ 生成 ${\mathfrak{m}}$），也等于 $\min\{i : H^i_{\mathfrak{m}}(M) \ne 0\}$；而 $\dim M = \max\{i : H^i_{\mathfrak{m}}(M) \ne 0\}$。
> - **同调维数**：有限模的投射维数由 Betti 数 $\dim_\kappa \operatorname{Tor}_i^A(\kappa, M)$ 决定，Auslander–Buchsbaum 公式 $\operatorname{pd} M + \operatorname{depth} M = \operatorname{depth} A$ 把它与深度联系起来；局部环的整体维数等于 $\operatorname{pd} \kappa$。
> - **分层**：正则（$\operatorname{gl.dim} A < \infty$，等价地 $\operatorname{pd} \kappa < \infty$）$\Rightarrow$ 完全交 $\Rightarrow$ Gorenstein（$\operatorname{inj.dim} A < \infty$，等价地 Cohen–Macaulay 且型为 $1$）$\Rightarrow$ Cohen–Macaulay（$\operatorname{depth} = \dim$，等价地局部上同调只在一个次数非零）。三大宇宙中的代表：${\mathbb{Z}}_{(p)}$ 与 $k[x_1, \dots, x_n]$ 正则；${\mathbb{Z}}[\sqrt5]_{(2, 1+\sqrt5)}$ 与尖点是完全交而非正则；$k[x,y]/(x,y)^2$ 是 Cohen–Macaulay 而非 Gorenstein；$k[x,y]/(x^2, xy)$ 与两张平面不是 Cohen–Macaulay；半单的 $M_n(k)$ 整体维数为 $0$。
> - **跨章接口**：$\operatorname{Ext}$、$\operatorname{Tor}$ 与维数移位见第 5 章，Krull 维数、高度定理、平坦 Going-down 与 Cohen 结构定理见第 9 章；导出函子的一般框架见卷一·第 10 章。平坦性的局部判据与切片法则（定理 10.31、推论 10.32）支撑第 13.2 节对光滑与平展态射的刻画；局部对偶与典范模在第 13.1 节化为射影概形上的 Serre 对偶。$\operatorname{Sym}(V)$ 与 $\bigwedge(V^*)$ 的 Koszul 复形及 Hilbert 级数恒等式 $H_{\bigwedge V^*}(-t) H_{\operatorname{Sym} V}(t) = 1$ 是第 17 章 Koszul 对偶的出发点。对上同调集中在偶数次的闭定向流形，例如 $H^*({\mathbb{C}}\mathrm{P}^n; k) = k[h]/(h^{n+1})$，Poincaré 对偶表现为这个 Artin 局部环的基座一维，即 Gorenstein 性（见卷四·第 10 章）。

## 本章习题

1. **10.1** **[基础]**
    在 $k[x,y,z]$ 中，(a) 验证 $x, y(1-x), z(1-x)$ 是正则序列而 $y(1-x), z(1-x), x$ 不是；(b) 说明两者的 Koszul 复形同构，因而都有 $H_1 = 0$；(c) 证明在局部环 $k[x,y,z]_{(x,y,z)}$ 中两种次序都是正则序列，并指出 (a)(b) 与定理 10.10 不矛盾的原因。
2. **10.2** **[基础]**
    设 $A = k[x,y]_{(x,y)}$，$M = A/(x^2, xy)$。(a) 证明 $\operatorname{depth} M = 0$；(b) 验证 $0 \to A \xrightarrow{(y,\, -x)^{\mathsf T}} A^2 \xrightarrow{(x^2,\ xy)} A \to M \to 0$ 是 $M$ 的极小自由分解；(c) 用 (a)(b) 验证 Auslander–Buchsbaum 公式，并求 $\operatorname{Ass}_A M$。
3. **10.3** **[进阶]**
    设 $B = k[t^2, t^3]$ 与 $C = k[t^3, t^4, t^5]$ 为 $k[t]$ 的子环，分别在由 $t$ 的正次幂生成的极大理想处局部化。(a) 证明二者都是一维 Cohen–Macaulay 局部整环，且 $B \cong k[x,y]_{(x,y)}/(y^2 - x^3)$；(b) 分别计算 Artin 环 $B/t^2B$ 与 $C/t^3C$ 的基座维数；(c) 由定理 10.45 判断 $B$ 是 Gorenstein 环而 $C$ 不是。
4. **10.4** **[进阶]**
    设 $S = k[x_1, \dots, x_n]$ 为标准分次多项式环，$f_1, \dots, f_r$ 是次数分别为 $d_1, \dots, d_r$ 的齐次正则序列。利用 Koszul 分解证明 Hilbert 级数
    
$$
H_{S/(f_1, \dots, f_r)}(t) = \frac{\prod_{i=1}^r (1 - t^{d_i})}{(1 - t)^n},
$$

    并推出当 $r = n$ 时 $\dim_k S/(f_1, \dots, f_n) = d_1 d_2 \cdots d_n$。
5. **10.5** **[挑战]**
    （**Rees 引理与型**）设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环，$M$ 为有限模，$N$ 为 $A$-模。(a) 设 $x \in \operatorname{Ann} N$ 同时是 $A$ 与 $M$ 上的非零因子，证明 $\operatorname{Hom}_A(N, M) = 0$，且对一切 $i \ge 0$ 有 $\operatorname{Ext}^{i+1}_A(N, M) \cong \operatorname{Ext}^i_{A/xA}(N, M/xM)$（提示：两边都是 $A/xA$-模范畴上的逆变 $\delta$-函子，比较 $i = 0$ 的情形，并验证 $i \ge 1$ 时左边在自由 $A/xA$-模上为零）。(b) 不假设诸元素是 $A$ 上的非零因子，直接用长正合列证明：若 $x_1, \dots, x_r \in \operatorname{Ann} N$ 是 $M$-正则序列，则 $\operatorname{Ext}^i_A(N, M) = 0$（$i < r$）且 $\operatorname{Ext}^r_A(N, M) \cong \operatorname{Hom}_A(N, M/(\mathbf x)M)$。(c) 设 $A$ 为维数 $d$ 的 Cohen–Macaulay 局部环、$\mathbf x$ 为参数系，证明 $\operatorname{Ext}^d_A(\kappa, A)$ 同构于 $A/(\mathbf x)$ 的基座，从而基座维数与参数系的选取无关。
6. **10.6** **[编程]**
    推广第 10.4 节的脚本到四个变量 $x, y, z, w$。(a) 对扭三次曲线的理想 $I = (xz - y^2,\ xw - yz,\ yw - z^2)$ 计算三个生成元的 Koszul 同调在多项式次数 $0 \le t \le 7$ 处的各分次片维数，验证该范围内 $(H_2)_t = (H_3)_t = 0$ 恒成立，且 $(H_1)_t$ 自 $t = 3$ 起非零，从而 $H_1 \ne 0$；再证明 $xz - y^2,\ xw - yz$ 是 $I$ 中的正则序列，结合定理 10.13 得 $\operatorname{depth}_I S = 2$；最后说明这三个生成元不构成正则序列，且 $I$ 不能由 $2$ 个元素生成（提示：考虑 $\dim_k I/{\mathfrak{m}} I$，${\mathfrak{m}} = (x, y, z, w)$）；(b) 对 $(x^2, y^2, z^2, w^2)$ 验证其 Koszul 复形在一切正同调次数 $i \ge 1$ 皆有 $H_i = 0$，从而增广复形 $K_\bullet \to S/I \to 0$ 正合，且 $H_0 = S/I$ 在次数 $t = 0, \dots, 4$ 的维数依次为 $1, 4, 6, 4, 1$，并与习题 10.4 的公式对照。
