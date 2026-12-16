# 第 19 章 计算代数：Gröbner 基、实半代数与数域算法

> [!TIP] 从存在性定理到有限步计算
> 本卷前面的许多结论是存在性的：Hilbert 基定理说 $k[x_1, \dots, x_n]$ 的理想有限生成，零点定理说没有公共零点的多项式生成单位理想，数域 $K$ 的整数环 ${\mathcal{O}}_K$ 是秩为 $[K:{\mathbb{Q}}]$ 的自由 ${\mathbb{Z}}$-模，有限域上的多项式唯一地分解为不可约因子之积。本章讨论如何从有限的输入（若干多项式，或一个首一整系数多项式）出发，在有限步内把这些对象实际算出来，并说明所需的代价。一元情形的工具是带余除法：$k[x]$ 中余式唯一，理想 $(f_1, \dots, f_s)$ 等于 $(\gcd(f_1, \dots, f_s))$，最大公因式由 Euclid 算法求出。多元情形的带余除法依赖除式的排列次序，余式不唯一；第 19.1–19.2 节引入单项式序与 Gröbner 基，恢复余式的唯一性，由此解决理想成员问题、消元与多项式方程组求解；实数上的不等式系统由柱形代数分解处理。第 19.3 节转向算术：整基与素理想分解归结为模 $p$ 的多项式分解，后者在有限域上有确定性算法（Berlekamp）与概率算法（Cantor–Zassenhaus），再经 Hensel 提升回到 ${\mathbb{Z}}[x]$。
>
>   三大试水宇宙中，“消去首项”这一操作有三种形式。**算术**：${\mathbb{Z}}$ 的理想 $(a_1, \dots, a_s)$ 由 $\gcd$ 生成，成员判定就是整除判定；${\mathbb{Z}}^m$ 中有限生成子群的成员判定用整数矩阵的 Hermite 标准形，即只用整行变换的消元。**几何**：在 $k[x_1, \dots, x_n]$ 中按单项式序约化首项，约化 Gröbner 基是理想的完全不变量（定理 19.22）；字典序 Gröbner 基把方程组化为三角形，对应于把代数集逐次投影到坐标子空间。**非交换线性**：一组线性型的约化 Gröbner 基就是系数矩阵的简化行阶梯形，Buchberger 算法在这里就是 Gauss 消元；零维理想 $I$ 的商 $k[x_1, \dots, x_n]/I$ 是有限维线性空间，乘以 $x_i$ 给出两两交换的矩阵，$k$ 代数闭时其特征值恰为解的第 $i$ 个坐标（命题 19.29）；有限域上的 Berlekamp 算法把多项式分解化为 Frobenius 矩阵 $Q - I$ 的零空间计算。

## 19.1 单项式序与多元除法

本章 $k$ 表示域，$S = k[x_1, \dots, x_n]$。对 $\alpha = (\alpha_1, \dots, \alpha_n) \in {\mathbb{N}}^n$ 记 $x^\alpha = x_1^{\alpha_1}\cdots x_n^{\alpha_n}$，$|\alpha| = \alpha_1 + \cdots + \alpha_n$。单项式与 ${\mathbb{N}}^n$ 的元素一一对应，$x^\alpha \mid x^\beta$ 当且仅当 $\beta - \alpha \in {\mathbb{N}}^n$。多项式 $f = \sum_\alpha c_\alpha x^\alpha$ 中 $c_\alpha \ne 0$ 的 $x^\alpha$ 称为 $f$ 的单项式，$c_\alpha x^\alpha$ 称为 $f$ 的项。

### 19.1.1 单项式序

一元多项式按次数排列各项，带余除法每一步消去被除式的最高次项。多元时需要先规定哪一项是“最高”的。

> [!NOTE] 定义 19.1（单项式序）
> ${\mathbb{N}}^n$ 上（等价地，$S$ 的单项式集合上）的全序 $>$ 称为**单项式序**（monomial order），若 (i) $\alpha > \beta$ 蕴含 $\alpha + \gamma > \beta + \gamma$ 对一切 $\gamma \in {\mathbb{N}}^n$ 成立；(ii) $>$ 是良序，即 ${\mathbb{N}}^n$ 的每个非空子集有最小元。约定 $x_1 > x_2 > \cdots > x_n$，对 $\alpha \ne \beta$ 定义三个常用的序：
>
> - **字典序**（lex）：$\alpha >_{\mathrm{lex}} \beta$，若 $\alpha - \beta \in {\mathbb{Z}}^n$ 最左边的非零分量为正；
> - **分次字典序**（grlex）：$\alpha >_{\mathrm{grlex}} \beta$，若 $|\alpha| > |\beta|$，或 $|\alpha| = |\beta|$ 且 $\alpha >_{\mathrm{lex}} \beta$；
> - **分次反字典序**（grevlex）：$\alpha >_{\mathrm{grevlex}} \beta$，若 $|\alpha| > |\beta|$，或 $|\alpha| = |\beta|$ 且 $\alpha - \beta$ 最右边的非零分量为负。

三者都形如 $\alpha > \beta \iff \alpha - \beta \in P$，其中 $P \subseteq {\mathbb{Z}}^n$ 对加法封闭且 ${\mathbb{Z}}^n \setminus \{0\} = P \sqcup (-P)$（例如 lex 的 $P$ 是最左边的非零分量为正的向量之集），故都是满足 (i) 的全序；良序性在 Dickson 引理之后证明（推论 19.10）。lex 用于消元；grevlex 在同次单项式中把含末尾变元次数低的排在前面，实际计算中它给出的 Gröbner 基通常较小。$n = 1$ 时只有一个单项式序：若 $1 > x$，则 $1 > x > x^2 > \cdots$ 无最小元，故必有 $x > 1$，从而 $x^a > x^b \iff a > b$。

> [!NOTE] 定义 19.2（多重次数与首项）
> 取定单项式序。对非零 $f = \sum_\alpha c_\alpha x^\alpha$，令 $\operatorname{multideg}(f) = \max\{\alpha : c_\alpha \ne 0\}$，首系数 $\operatorname{LC}(f) = c_{\operatorname{multideg}(f)}$，首单项式 $\operatorname{LM}(f) = x^{\operatorname{multideg}(f)}$，首项 $\operatorname{LT}(f) = \operatorname{LC}(f)\operatorname{LM}(f)$。由 (i) 得 $\operatorname{multideg}(fg) = \operatorname{multideg}(f) + \operatorname{multideg}(g)$；若 $f + g \ne 0$，则 $\operatorname{multideg}(f + g) \le \max\{\operatorname{multideg}(f), \operatorname{multideg}(g)\}$，且两者不等时取等号。

#### 例 19.3（同一多项式在三个序下的首项）

  在 $k[x, y, z]$ 中取 $f = x^3 + 2xy^3 - 3x^2yz$。lex 下 $f = x^3 - 3x^2yz + 2xy^3$，$\operatorname{LT}(f) = x^3$；grlex 下两个四次单项式按 lex 比较，$f = -3x^2yz + 2xy^3 + x^3$，$\operatorname{LT}(f) = -3x^2yz$；grevlex 下 $(1,3,0) - (2,1,1) = (-1, 2, -1)$ 最右边的非零分量为负，故 $xy^3 > x^2yz$，$f = 2xy^3 - 3x^2yz + x^3$，$\operatorname{LT}(f) = 2xy^3$。

### 19.1.2 多元带余除法

> [!IMPORTANT] 定理 19.4（多元带余除法）
> 取定单项式序与非零多项式的有序组 $F = (f_1, \dots, f_s)$。每个 $f \in S$ 可写成
>
> $$
> f = a_1f_1 + \cdots + a_sf_s + r, \qquad a_i, r \in S,
> $$
>
>   使得：(1) $r = 0$，或 $r$ 的每个单项式都不被任何 $\operatorname{LT}(f_i)$ 整除；(2) 若 $a_if_i \ne 0$，则 $\operatorname{multideg}(a_if_i) \le \operatorname{multideg}(f)$。由下面的算法得到的 $r$ 称为 $f$ 关于 $F$ 的**余式**，记作 $\overline{f}^F$。

**证明.** 置 $p = f$，$a_1 = \cdots = a_s = 0$，$r = 0$，在 $p \ne 0$ 时重复：若有 $i$ 使 $\operatorname{LT}(f_i) \mid \operatorname{LT}(p)$，取最小的这样的 $i$，令 $m = \operatorname{LT}(p)/\operatorname{LT}(f_i)$，$a_i \leftarrow a_i + m$，$p \leftarrow p - mf_i$（除法步）；否则令 $r \leftarrow r + \operatorname{LT}(p)$，$p \leftarrow p - \operatorname{LT}(p)$（余式步）。每一步之后 $f = \sum_ia_if_i + p + r$ 仍成立，且 $r$ 的单项式都不被任何 $\operatorname{LT}(f_i)$ 整除。除法步中 $\operatorname{LT}(mf_i) = \operatorname{LT}(p)$，故新的 $p$ 为零或多重次数严格变小；余式步同样如此。于是 $\operatorname{multideg}(p)$ 构成关于 $>$ 的严格递减序列，由良序性，过程在有限步后以 $p = 0$ 终止。最后，$a_i$ 是若干项 $m$ 之和，每个 $m$ 满足 $\operatorname{multideg}(m) + \operatorname{multideg}(f_i) = \operatorname{multideg}(p) \le \operatorname{multideg}(f)$（$p$ 取当时的值），故 $\operatorname{multideg}(a_if_i) = \operatorname{multideg}(a_i) + \operatorname{multideg}(f_i) \le \operatorname{multideg}(f)$。 $\blacksquare$

#### 例 19.5（余式依赖于除式的次序）

  在 $k[x, y]$ 中取 lex（$x > y$），$f = xy^2 - x$，$f_1 = xy - 1$，$f_2 = y^2 - 1$。按 $(f_1, f_2)$ 做除法：$\operatorname{LT}(f) = xy^2$ 被 $xy$ 整除，$f - yf_1 = -x + y$，其中 $-x$ 与 $y$ 都不被 $xy$、$y^2$ 整除，于是 $f = y f_1 + (-x + y)$。按 $(f_2, f_1)$ 做除法：$xy^2$ 先被 $y^2$ 整除，$f - xf_2 = 0$，余式为 $0$。所以 $f \in (f_1, f_2)$，而关于 $(f_1, f_2)$ 的余式非零：余式为零是 $f \in (f_1, \dots, f_s)$ 的充分条件，对任意生成元组而言并不必要。

### 19.1.3 单项式理想与 Dickson 引理

> [!NOTE] 定义 19.6（单项式理想）
> 由单项式生成的理想 $I = (x^\alpha : \alpha \in A)$（$A \subseteq {\mathbb{N}}^n$）称为**单项式理想**（monomial ideal）。

> [!IMPORTANT] 引理 19.7
> 设 $I = (x^\alpha : \alpha \in A)$。(1) 单项式 $x^\beta \in I$ 当且仅当有 $\alpha \in A$ 使 $x^\alpha \mid x^\beta$。(2) $f \in I$ 当且仅当 $f$ 的每个单项式都属于 $I$。因此单项式理想由它所含的单项式完全确定。

**证明.** $I$ 的元素形如有限和 $\sum_jh_jx^{\alpha(j)}$，$\alpha(j) \in A$；把 $h_j$ 展开成项可见，它的每个单项式都被某个 $x^{\alpha(j)}$ 整除，从而属于 $I$。这给出 (1)(2) 的必要性；充分性是直接的。 $\blacksquare$

> [!IMPORTANT] 引理 19.8
> ${\mathbb{N}}^n$ 中任意序列 $\alpha(1), \alpha(2), \dots$ 有子序列 $\alpha(j_1), \alpha(j_2), \dots$（$j_1 < j_2 < \cdots$）使 $x^{\alpha(j_1)} \mid x^{\alpha(j_2)} \mid \cdots$。

**证明.** 对 $n$ 归纳。$n = 1$ 时，取 $j_1$ 使 $\alpha(j_1)$ 为全体项的最小值，再依次取 $j_{t+1}$ 为 $j > j_t$ 中使 $\alpha(j)$ 最小的下标，所得子序列单调不减。设 $n \ge 2$，由归纳假设先取子序列使前 $n - 1$ 个分量逐个单调不减，再对第 $n$ 个分量应用 $n = 1$ 的情形。 $\blacksquare$

> [!IMPORTANT] 定理 19.9（Dickson 引理）
> 单项式理想 $I = (x^\alpha : \alpha \in A)$ 可由 $A$ 中有限个 $\alpha(1), \dots, \alpha(s)$ 对应的单项式生成。

**证明.** 若不然，可归纳地取 $\alpha(1), \alpha(2), \dots \in A$ 使 $x^{\alpha(j)} \notin (x^{\alpha(1)}, \dots, x^{\alpha(j-1)})$：否则 $A$ 中全部生成元已落在这个有限生成的理想中。由引理 19.7(1)，对一切 $i < j$ 有 $x^{\alpha(i)} \nmid x^{\alpha(j)}$，与引理 19.8 矛盾。 $\blacksquare$

> [!IMPORTANT] 推论 19.10
> 设 $>$ 是 ${\mathbb{N}}^n$ 上满足定义 19.1(i) 的全序，且 $\alpha \ge 0$ 对一切 $\alpha$ 成立，则 $>$ 是良序。特别地，lex、grlex、grevlex 都是单项式序。在任一单项式序下，$x^\alpha \mid x^\beta$ 蕴含 $\beta \ge \alpha$。

**证明.** 若 $\beta = \alpha + \gamma$，$\gamma \in {\mathbb{N}}^n$，则由 $\gamma \ge 0$ 与 (i) 得 $\beta \ge \alpha$。若有严格递减序列 $\alpha(1) > \alpha(2) > \cdots$，由引理 19.8 有 $i < j$ 使 $x^{\alpha(i)} \mid x^{\alpha(j)}$，于是 $\alpha(j) \ge \alpha(i)$，矛盾。对三个常用序，$\alpha \ne 0$ 时 $\alpha$ 最左边的非零分量为正且 $|\alpha| > 0$，故 $\alpha > 0$。最后，任一单项式序都满足 $\gamma \ge 0$：若 $0 > \gamma$，则 $0 > \gamma > 2\gamma > \cdots$ 无最小元。 $\blacksquare$

#### 例 19.11（对称多项式基本定理的算法证明）

  设 $R$ 为交换环，$e_1, \dots, e_n$ 为 $R[x_1, \dots, x_n]$ 中的初等对称多项式。在 lex 下 $\operatorname{LM}(e_i) = x_1x_2\cdots x_i$，故 $\operatorname{LM}(e_1^{d_1}\cdots e_n^{d_n}) = x_1^{d_1 + \cdots + d_n}x_2^{d_2 + \cdots + d_n}\cdots x_n^{d_n}$，首系数为 $1$。设 $P$ 对称，$\operatorname{LT}(P) = cx^\beta$；$P$ 含 $x^\beta$ 的一切置换，而其中 lex 最大者是分量按降序排列的那个，故 $\beta_1 \ge \cdots \ge \beta_n$。令 $P_1 = P - c\,e_1^{\beta_1 - \beta_2}\cdots e_{n-1}^{\beta_{n-1} - \beta_n}e_n^{\beta_n}$，它仍对称且 $\operatorname{LM}(P_1) < \operatorname{LM}(P)$。由良序性，重复有限次后得到 $P \in R[e_1, \dots, e_n]$。

### 19.1.4 Hilbert 基定理与理想成员问题

对理想 $I \ne 0$，记 $(\operatorname{LT}(I))$ 为 $\{\operatorname{LT}(f) : 0 \ne f \in I\}$ 生成的单项式理想。

> [!IMPORTANT] 定理 19.12（Hilbert 基定理，域上的情形）
> 设 $I \subseteq S$ 为非零理想。则存在 $g_1, \dots, g_t \in I$ 使 $(\operatorname{LT}(I)) = (\operatorname{LT}(g_1), \dots, \operatorname{LT}(g_t))$；对任何这样的 $g_1, \dots, g_t$ 都有 $I = (g_1, \dots, g_t)$。特别地，$S$ 是 Noether 环。

**证明.** $(\operatorname{LT}(I))$ 由单项式 $\operatorname{LM}(g)$（$0 \ne g \in I$）生成，由 Dickson 引理，其中有限个 $\operatorname{LM}(g_1), \dots, \operatorname{LM}(g_t)$ 已经生成它。设 $f \in I$，按定理 19.4 用 $(g_1, \dots, g_t)$ 去除，得 $f = \sum_ia_ig_i + r$。于是 $r \in I$。若 $r \ne 0$，则 $\operatorname{LT}(r) \in (\operatorname{LT}(I)) = (\operatorname{LT}(g_1), \dots, \operatorname{LT}(g_t))$，由引理 19.7(1) 它被某个 $\operatorname{LT}(g_i)$ 整除，与余式的性质矛盾。故 $r = 0$，$f \in (g_1, \dots, g_t)$。 $\blacksquare$

这一证明与第 9.1 节对一般 Noether 环 $A$ 证明 $A[x]$ 是 Noether 环的方法不同，它只适用于域上的多项式环，但同时指出了计算所需的信息：只要生成元组的首项生成 $(\operatorname{LT}(I))$，带余除法就能判定成员关系。

**理想成员问题**（ideal membership problem）是：给定 $f, f_1, \dots, f_s \in S$，判定 $f \in (f_1, \dots, f_s)$ 是否成立。$n = 1$ 时 $(f_1, \dots, f_s) = (g)$，$g = \gcd(f_1, \dots, f_s)$ 由 Euclid 算法求出，$f$ 属于该理想当且仅当 $g$ 除 $f$ 的余式为零。例 19.5 表明多元时对任意生成元组做除法不足以判定；定理 19.12 的证明表明，首项生成 $(\operatorname{LT}(I))$ 的生成元组可以判定。这样的生成元组就是下节的 Gröbner 基。

## 19.2 Gröbner 基与消元

### 19.2.1 Gröbner 基与 Buchberger 判据

> [!NOTE] 定义 19.13（Gröbner 基）
> 取定单项式序。理想 $I \ne 0$ 的有限子集 $G = \{g_1, \dots, g_t\}$ 称为 $I$ 的 **Gröbner 基**（Gröbner basis），若 $(\operatorname{LT}(g_1), \dots, \operatorname{LT}(g_t)) = (\operatorname{LT}(I))$，即 $I$ 中每个非零元素的首项都被某个 $\operatorname{LT}(g_i)$ 整除。

由定理 19.12，每个非零理想都有 Gröbner 基，且 Gröbner 基生成该理想。

> [!IMPORTANT] 命题 19.14（正规形）
> 设 $G$ 是 $I$ 的 Gröbner 基，$f \in S$。则存在唯一的 $r \in S$，使 $r$ 的单项式都不被任何 $\operatorname{LT}(g_i)$ 整除且 $f - r \in I$。因此 $\overline{f}^G$ 与 $G$ 中元素的排列次序无关，且 $f \in I$ 当且仅当 $\overline{f}^G = 0$。

**证明.** 存在性由定理 19.4。若 $r, r'$ 都满足条件，则 $r - r' \in I$；若 $r - r' \ne 0$，则 $\operatorname{LT}(r - r')$ 被某个 $\operatorname{LT}(g_i)$ 整除，但 $r - r'$ 的单项式都是 $r$ 或 $r'$ 的单项式，矛盾。若 $f \in I$，则 $0$ 满足条件，由唯一性 $\overline{f}^G = 0$；反之显然。 $\blacksquare$

不属于 $(\operatorname{LT}(I))$ 的单项式称为**标准单项式**（standard monomial）。

> [!IMPORTANT] 推论 19.15（标准单项式基）
> 标准单项式在 $S/I$ 中的像构成一组 $k$-基。若 $I$ 是齐次理想，则对每个 $t$，$t$ 次标准单项式的像构成 $(S/I)_t$ 的基；因此 $S/I$ 与 $S/(\operatorname{LT}(I))$ 的 Hilbert 函数相同。

**证明.** 由命题 19.14，每个 $f$ 模 $I$ 同余于标准单项式的线性组合 $\overline{f}^G$。若标准单项式的非零线性组合 $r$ 属于 $I$，则 $\operatorname{LT}(r) \in (\operatorname{LT}(I))$，而 $\operatorname{LM}(r)$ 是标准单项式，矛盾；故线性无关。若 $I$ 齐次，$f$ 为 $t$ 次齐次多项式，取 $f - \overline{f}^G \in I$ 的 $t$ 次齐次分量，它仍属于 $I$，可见 $f$ 模 $I$ 同余于 $t$ 次标准单项式的组合。 $\blacksquare$

> [!NOTE] 定义 19.16（S-多项式）
> 设 $f, g \in S$ 非零，$x^\gamma = \operatorname{lcm}(\operatorname{LM}(f), \operatorname{LM}(g))$。$f$ 与 $g$ 的 **S-多项式**（S-polynomial）为
>
> $$
> S(f, g) = \frac{x^\gamma}{\operatorname{LT}(f)}\,f - \frac{x^\gamma}{\operatorname{LT}(g)}\,g.
> $$
>
>   两项的首项相消，故 $S(f, g) = 0$ 或 $\operatorname{multideg} S(f, g) < \gamma$。

> [!IMPORTANT] 引理 19.17（消去引理）
> 设 $p_1, \dots, p_m$ 的多重次数都等于 $\delta$，$c_i \in k$，且 $\sum_ic_ip_i = 0$ 或 $\operatorname{multideg}\bigl(\sum_ic_ip_i\bigr) < \delta$。则 $\sum_ic_ip_i$ 是诸 $S(p_j, p_l)$ 的 $k$-线性组合，每个 $S(p_j, p_l)$ 为零或多重次数小于 $\delta$。若 $p_j = x^{\alpha}g_j$，$p_l = x^{\beta}g_l$，则 $S(p_j, p_l) = x^{\delta - \gamma_{jl}}S(g_j, g_l)$，其中 $x^{\gamma_{jl}} = \operatorname{lcm}(\operatorname{LM}(g_j), \operatorname{LM}(g_l))$。

**证明.** 记 $d_i = \operatorname{LC}(p_i)$，$q_i = p_i/d_i$。比较 $x^\delta$ 的系数得 $\sum_ic_id_i = 0$。因 $\operatorname{LM}(p_i) = x^\delta$，有 $S(p_j, p_l) = q_j - q_l$。令 $s_j = c_1d_1 + \cdots + c_jd_j$，则 $s_m = 0$，且
  
$$
\textstyle\sum_ic_ip_i = \sum_{j=1}^{m-1}s_j(q_j - q_{j+1}) + s_mq_m = \sum_{j=1}^{m-1}s_j\,S(p_j, p_{j+1}).
$$

  最后，$\operatorname{LM}(g_j)$ 与 $\operatorname{LM}(g_l)$ 都整除 $x^\delta$，故 $x^{\gamma_{jl}} \mid x^\delta$，且
  
$$
S(p_j, p_l) = \frac{x^\delta}{\operatorname{LT}(g_j)}g_j - \frac{x^\delta}{\operatorname{LT}(g_l)}g_l = x^{\delta - \gamma_{jl}}S(g_j, g_l). \qedhere
$$ $\blacksquare$

> [!IMPORTANT] 定理 19.18（Buchberger 判据）
> 设 $G = \{g_1, \dots, g_t\}$ 由非零多项式组成，$I = (g_1, \dots, g_t)$。下列条件等价：
>
> 1. $G$ 是 $I$ 的 Gröbner 基；
> 2. 对一切 $i < j$，$S(g_i, g_j)$ 关于 $G$（按某个固定次序）的余式为零；
> 3. 对一切 $i < j$，$S(g_i, g_j)$ 有**标准表示**（standard representation）$S(g_i, g_j) = \sum_la_lg_l$，其中凡 $a_lg_l \ne 0$ 者都满足 $\operatorname{multideg}(a_lg_l) \le \operatorname{multideg} S(g_i, g_j)$（$S(g_i, g_j) = 0$ 时取全部 $a_l = 0$）。

**证明.** (1) $\Rightarrow$(2)：$S(g_i, g_j) \in I$，用命题 19.14。(2) $\Rightarrow$(3)：由定理 19.4(2)。

  (3) $\Rightarrow$(1)：设 $0 \ne f \in I$。在 $f$ 的全部表示 $f = \sum_ih_ig_i$ 中，取使 $\delta = \max\{\operatorname{multideg}(h_ig_i) : h_ig_i \ne 0\}$ 最小的一个（良序性）。于是 $\operatorname{multideg}(f) \le \delta$。设 $\operatorname{multideg}(f) < \delta$。令 $T = \{i : \operatorname{multideg}(h_ig_i) = \delta\}$，$\operatorname{LT}(h_i) = c_ix^{\alpha(i)}$，把 $f$ 写成
  
$$
\textstyle f = \sum_{i \in T}c_ix^{\alpha(i)}g_i + \sum_{i \in T}\bigl(h_i - \operatorname{LT}(h_i)\bigr)g_i + \sum_{i \notin T}h_ig_i.
$$

  后两个和中每项的多重次数都小于 $\delta$，故第一个和 $f_0$ 为零或多重次数小于 $\delta$。由引理 19.17，$f_0$ 是诸 $x^{\delta - \gamma_{jl}}S(g_j, g_l)$ 的 $k$-线性组合，且这些多项式的多重次数都小于 $\delta$。由 (3)，$S(g_j, g_l) = \sum_\nu a_\nu g_\nu$ 是标准表示，于是 $x^{\delta - \gamma_{jl}}S(g_j, g_l) = \sum_\nu x^{\delta - \gamma_{jl}}a_\nu g_\nu$，右边每项的多重次数不超过左边的多重次数，从而小于 $\delta$。代回去便得到 $f$ 的一个表示，其中每项的多重次数都小于 $\delta$，与 $\delta$ 的极小性矛盾。故 $\operatorname{multideg}(f) = \delta = \operatorname{multideg}(h_ig_i)$ 对某个 $i$ 成立，$\operatorname{LT}(g_i) \mid \operatorname{LT}(f)$。于是 $(\operatorname{LT}(I)) \subseteq (\operatorname{LT}(g_1), \dots, \operatorname{LT}(g_t))$，反包含显然。 $\blacksquare$

#### 例 19.19（扭三次曲线的理想）

  在 $k[x, y, z]$ 中取 lex（$x > y > z$），$I = (g_1, g_2)$，$g_1 = x^2 - y$，$g_2 = x^3 - z$。$S(g_1, g_2) = xg_1 - g_2 = -xy + z$，其首项 $-xy$ 不被 $x^2$、$x^3$ 整除，加入 $g_3 = xy - z$。$S(g_1, g_3) = yg_1 - xg_3 = xz - y^2$，加入 $g_4 = xz - y^2$。$S(g_3, g_4) = zg_3 - yg_4 = y^3 - z^2$，加入 $g_5 = y^3 - z^2$。其余各对的余式都为零，例如 $S(g_1, g_4) = xy^2 - yz = y\,g_3$，$S(g_3, g_5) = xz^2 - y^2z = z\,g_4$。由 Buchberger 判据，$\{g_1, \dots, g_5\}$ 是 Gröbner 基；$g_2$ 的首项被 $x^2$ 整除，可以删去，得到
  
$$
G = \{x^2 - y,\ xy - z,\ xz - y^2,\ y^3 - z^2\}.
$$

  $G \cap k[y, z] = \{y^3 - z^2\}$：曲线 $(t, t^2, t^3)$ 在 $yz$ 平面上的投影是尖点三次曲线 $y^3 = z^2$（定理 19.23）。

### 19.2.2 Buchberger 算法与约化 Gröbner 基

> [!IMPORTANT] 定理 19.20（Buchberger 算法）
> 输入非零多项式 $f_1, \dots, f_s$。令 $G = \{f_1, \dots, f_s\}$，反复执行：对 $G$ 中每一对 $p \ne q$ 计算 $r = \overline{S(p, q)}^G$，把非零的 $r$ 加入 $G$；直到某一轮中全部余式为零。该过程在有限步后终止，输出 $I = (f_1, \dots, f_s)$ 的一个包含 $f_1, \dots, f_s$ 的 Gröbner 基。

**证明.** 加入的 $r$ 都属于 $I$，故 $G$ 始终生成 $I$；终止时由 Buchberger 判据 (2) 知 $G$ 是 Gröbner 基。若 $r \ne 0$ 被加入，则 $\operatorname{LT}(r)$ 不被原 $G$ 中任何首项整除，故 $(\operatorname{LT}(G))$ 严格增大。单项式理想的严格升链不可能无限：其并仍是单项式理想，由 Dickson 引理由有限个单项式生成，这些单项式落在链中某一项里，此后链不再增大。故只能加入有限个元素，之后的一轮不再有非零余式，算法终止。 $\blacksquare$

实际实现中只需处理新产生的对，并跳过首单项式互素的对：这时 $S$-多项式自动有标准表示（乘积判据，习题 19.5），由判据 (3)，跳过它们不影响结论。在两个极端情形中，Buchberger 算法化为熟知的算法。$n = 1$ 时，对 $\deg f \ge \deg g$ 有 $S(f, g) = f/\operatorname{LC}(f) - x^{\deg f - \deg g}g/\operatorname{LC}(g)$，约化过程就是 Euclid 算法，约化 Gröbner 基是 $\{\gcd(f_1, \dots, f_s)\}$。若各 $f_i$ 都是一次多项式，则首项是第一个系数非零的变元，首项变元相同的两个 $f_i$ 的 S-多项式就是一次消去该变元的行变换，首项变元不同的对其首单项式互素；最后的约化 Gröbner 基就是系数矩阵（含常数列）的简化行阶梯形的非零行，Buchberger 算法化为 Gauss–Jordan 消元。

> [!NOTE] 定义 19.21（极小与约化 Gröbner 基）
> $I$ 的 Gröbner 基 $G$ 称为**极小的**（minimal），若对每个 $g \in G$ 有 $\operatorname{LC}(g) = 1$ 且 $\operatorname{LT}(g) \notin (\operatorname{LT}(G \setminus \{g\}))$；称为**约化的**（reduced），若对每个 $g \in G$ 有 $\operatorname{LC}(g) = 1$ 且 $g$ 的每个单项式都不属于 $(\operatorname{LT}(G \setminus \{g\}))$。

> [!IMPORTANT] 定理 19.22（约化 Gröbner 基的存在与唯一）
> 取定单项式序。每个非零理想 $I$ 恰有一个约化 Gröbner 基。因此两个理想相等当且仅当它们关于同一单项式序的约化 Gröbner 基相同。

**证明.** **存在**。设 $G$ 为 Gröbner 基。若 $\operatorname{LT}(g) \in (\operatorname{LT}(G \setminus \{g\}))$，则 $G \setminus \{g\}$ 的首项仍生成 $(\operatorname{LT}(I))$，可删去 $g$；反复删去并把首系数化为 $1$，得到极小 Gröbner 基。对极小 Gröbner 基 $G$，$\{\operatorname{LM}(g) : g \in G\}$ 恰是 $(\operatorname{LT}(I))$ 中关于整除极小的单项式之集：极小单项式 $m$ 被某个 $\operatorname{LM}(g) \in (\operatorname{LT}(I))$ 整除，故 $m = \operatorname{LM}(g)$；反之，对 $g \in G$ 取整除 $\operatorname{LM}(g)$ 的一个极小单项式 $m$（由良序性存在），则 $m = \operatorname{LM}(g')$ 对某个 $g' \in G$ 成立，由 $G$ 的极小性 $g' = g$，即 $\operatorname{LM}(g)$ 本身极小。所以这个集合只依赖于 $I$，且 $G$ 的元素首项两两不同。对 $g \in G$，令 $g' = \overline{g}^{\,G \setminus \{g\}}$。除法第一步把 $\operatorname{LT}(g)$ 移入余式，其余各项小于 $\operatorname{LT}(g)$，故 $\operatorname{LT}(g') = \operatorname{LT}(g)$，用 $g'$ 替换 $g$ 后仍是极小 Gröbner 基，且 $g'$ 的单项式都不在 $(\operatorname{LT}(G \setminus \{g\}))$ 中。由于首项集合在替换中不变，对 $G$ 的元素逐个替换后便得到约化 Gröbner 基。

  **唯一**。设 $G, \tilde G$ 都是约化的，由上段 $\operatorname{LM}(G) = \operatorname{LM}(\tilde G)$。对 $g \in G$ 取 $\tilde g \in \tilde G$ 使 $\operatorname{LT}(\tilde g) = \operatorname{LT}(g)$。$g - \tilde g \in I$，首项相消；其余单项式不属于 $(\operatorname{LT}(G \setminus \{g\})) = (\operatorname{LT}(\tilde G \setminus \{\tilde g\}))$，又小于 $\operatorname{LM}(g)$，由推论 19.10 不被 $\operatorname{LM}(g)$ 整除。于是 $g - \tilde g$ 的单项式都不在 $(\operatorname{LT}(I))$ 中，它满足命题 19.14 中对 $f = g - \tilde g$ 的正规形条件，而 $0$ 也满足，故 $g = \tilde g$。 $\blacksquare$

### 19.2.3 消元理论及其应用

对 $0 \le l < n$，$I_l = I \cap k[x_{l+1}, \dots, x_n]$ 称为 $I$ 的第 $l$ 个**消元理想**（elimination ideal）。

> [!IMPORTANT] 定理 19.23（消元定理）
> 设 $G$ 是 $I$ 关于 lex（$x_1 > \cdots > x_n$）的 Gröbner 基。则 $G_l = G \cap k[x_{l+1}, \dots, x_n]$ 是 $I_l$ 关于诱导的 lex 的 Gröbner 基。

**证明.** $G_l \subseteq I_l$。设 $0 \ne f \in I_l$，则 $\operatorname{LT}(g) \mid \operatorname{LT}(f)$ 对某个 $g \in G$ 成立，于是 $\operatorname{LT}(g)$ 不含 $x_1, \dots, x_l$。在 lex 下，含 $x_1, \dots, x_l$ 中某个变元的单项式大于一切不含它们的单项式，故 $g$ 的全部单项式都不含 $x_1, \dots, x_l$，$g \in G_l$。所以 $I_l$ 中每个非零元的首项被某个 $\operatorname{LT}(g)$（$g \in G_l$）整除。 $\blacksquare$

部分解能否扩张，由结式控制。

> [!NOTE] 定义 19.24（结式）
> 设 $A$ 为交换环，$l \ge 1$，$m \ge 0$，$f = a_lx^l + \cdots + a_0$，$g = b_mx^m + \cdots + b_0 \in A[x]$，其中 $l, m$ 视为形式次数（允许 $a_l$ 或 $b_m$ 为零）。记 $A[x]_{<d}$ 为次数小于 $d$ 的多项式构成的自由 $A$-模。线性映射 $\varphi : A[x]_{<m} \times A[x]_{<l} \to A[x]_{<l+m}$，$(u, v) \mapsto uf + vg$ 在定义域的基 $(x^{m-1}, 0), \dots, (1, 0), (0, x^{l-1}), \dots, (0, 1)$ 与值域的基 $x^{l+m-1}, \dots, x, 1$ 下的 $l + m$ 阶方阵称为 Sylvester 矩阵，其行列式 $\operatorname{Res}(f, g) = \operatorname{Res}_x(f, g)$ 称为 $f, g$ 的**结式**（resultant）。

> [!IMPORTANT] 引理 19.25（结式的基本性质）
> (1) 存在 $u, v \in A[x]$ 使 $uf + vg = \operatorname{Res}(f, g)$，从而 $\operatorname{Res}(f, g) \in (f, g) \cap A$。对环同态 $\sigma : A \to A'$，在形式次数不变的约定下 $\operatorname{Res}(\sigma f, \sigma g) = \sigma(\operatorname{Res}(f, g))$。(2) 设 $A = K$ 为域，$a_l \ne 0$，在 $K$ 的代数闭包 $\bar K$ 上 $f = a_l\prod_{i=1}^l(x - \alpha_i)$。则 $\operatorname{Res}(f, g) = a_l^m\prod_{i=1}^lg(\alpha_i)$（不要求 $b_m \ne 0$）；特别地，$\operatorname{Res}(f, g) = 0$ 当且仅当 $f, g$ 在 $\bar K$ 中有公共根。

**证明.** (1) 记 Sylvester 矩阵为 $M$，则 $M\cdot\operatorname{adj}(M) = \det(M)\,I$。取 $\operatorname{adj}(M)$ 中对应值域基向量 $1$ 的那一列作为 $(u, v)$ 的系数向量，即得 $uf + vg = \det M$。Sylvester 矩阵的元素是 $f, g$ 的系数，行列式是这些元素的整系数多项式，故与 $\sigma$ 交换。

  (2) 记 $V_d = K[x]_{<d}$，令 $\psi : V_m \times V_l \to V_{l+m}$，$(u, v) \mapsto uf + v$。对 $v \in V_l$ 作带余除法 $vg = q_vf + r_v$，$\deg r_v < l$；由 $\deg(vg) < l + m$ 得 $q_v \in V_m$。于是 $\varphi(u, v) = (u + q_v)f + r_v = \psi(\theta(u, v))$，其中 $\theta(u, v) = (u + q_v, r_v)$ 是 $V_m \times V_l$ 的线性自映射。在定义中的基下，$\theta$ 的矩阵是分块上三角阵 $\left(\begin{smallmatrix} I & * \\ 0 & M_g \end{smallmatrix}\right)$，$M_g$ 是 $V_l \cong K[x]/(f)$ 上乘以 $g$ 的映射 $m_g$ 的矩阵；$\psi$ 的矩阵是分块下三角阵 $\left(\begin{smallmatrix} L & 0 \\ * & I \end{smallmatrix}\right)$，其中 $x^{m-1-i}f$ 的 $x^{l+m-1-j}$ 项系数在 $j < i$ 时为零、在 $j = i$ 时为 $a_l$，故 $L$ 是对角元为 $a_l$ 的 $m$ 阶下三角阵。因此 $\operatorname{Res}(f, g) = \det\psi\cdot\det\theta = a_l^m\det m_g$。最后，$m_g = g(m_x)$，而 $m_x$ 的特征多项式是 $f/a_l$；在 $\bar K$ 上把 $m_x$ 三角化，对角元为 $\alpha_1, \dots, \alpha_l$，则 $g(m_x)$ 的对角元为 $g(\alpha_i)$，故 $\det m_g = \prod_ig(\alpha_i)$。 $\blacksquare$

> [!IMPORTANT] 定理 19.26（扩张定理）
> 设 $k$ 代数闭，$I = (f_1, \dots, f_s) \subseteq k[x_1, \dots, x_n]$。把每个 $f_i$ 写成 $f_i = c_i(x_2, \dots, x_n)x_1^{N_i} + (\text{关于 }x_1\text{ 次数低于 }N_i\text{ 的项})$，$c_i \ne 0$。若 $a' = (a_2, \dots, a_n) \in V(I_1)$ 且 $a' \notin V(c_1, \dots, c_s)$，则存在 $a_1 \in k$ 使 $(a_1, a') \in V(I)$。

**证明.** 不妨设 $c_1(a') \ne 0$。若 $N_1 = 0$，则 $f_1 = c_1 \in I_1$，与 $a' \in V(I_1)$ 矛盾，故 $N_1 \ge 1$。必要时把 $f_1$ 重复列入生成元组，可设 $s \ge 2$。引入新变元 $u_2, \dots, u_s$，令 $A = k[u_2, \dots, u_s, x_2, \dots, x_n]$，$F = \sum_{i \ge 2}u_if_i \in A[x_1]$，$m = \max_{i \ge 2}N_i$。把 $f_1$ 与 $F$ 分别视为关于 $x_1$ 的形式次数为 $N_1$ 与 $m$ 的多项式，令 $R = \operatorname{Res}_{x_1}(f_1, F) \in A$。由引理 19.25(1)，$R = Pf_1 + QF$，$P, Q \in A[x_1]$。把两边按 $u$ 的单项式展开为 $R = \sum_\gamma R_\gamma u^\gamma$，比较系数可见每个 $R_\gamma \in k[x_2, \dots, x_n]$ 都是 $f_1, \dots, f_s$ 的 $k[x_1, \dots, x_n]$-线性组合，故 $R_\gamma \in I_1$，$R_\gamma(a') = 0$。

  另一方面，取 $\sigma : A \to k[u_2, \dots, u_s]$ 为代入 $(x_2, \dots, x_n) = a'$ 的同态。由上段，$\sigma(R) = \sum_\gamma R_\gamma(a')u^\gamma = 0$；由引理 19.25(1)，$\sigma(R) = \operatorname{Res}(h, \tilde F)$，其中 $h = f_1(x_1, a')$ 的首项系数为 $c_1(a') \ne 0$，$\tilde F = \sum_{i \ge 2}u_if_i(x_1, a')$ 取形式次数 $m$。$k$ 代数闭，$h = c_1(a')\prod_{j=1}^{N_1}(x_1 - \beta_j)$，$\beta_j \in k$。在域 $k(u_2, \dots, u_s)$ 上应用引理 19.25(2)，得 $c_1(a')^m\prod_j\tilde F(\beta_j) = 0$。$k[u_2, \dots, u_s]$ 是整环，故有某个 $j$ 使 $\tilde F(\beta_j) = \sum_{i \ge 2}u_if_i(\beta_j, a') = 0$，比较 $u_i$ 的系数得 $f_i(\beta_j, a') = 0$（$i \ge 2$）；又 $f_1(\beta_j, a') = h(\beta_j) = 0$。取 $a_1 = \beta_j$ 即可。 $\blacksquare$

若某个 $c_i$ 是非零常数，则 $V(I_1)$ 中的每个部分解都能扩张。

> [!WARNING] 投影未必是闭集：部分解可能无法扩张
> 在 ${\mathbb{C}}[x, y]$ 中取 $I = (xy - 1)$，消去 $x$：$I_1 = 0$，$V(I_1) = {\mathbb{C}}$，但部分解 $y = 0$ 不能扩张。扩张定理中的首项系数是 $c_1 = y$，失效点恰在 $V(c_1)$ 上：双曲线到 $y$ 轴的投影是 ${\mathbb{C}} \setminus \{0\}$，它不是 Zariski 闭集。一般地（$k$ 代数闭），由扩张定理，$V(I_1)$ 与投影像之差含于 $V(c_1, \dots, c_s)$；$V(I_1)$ 恰是投影像的 Zariski 闭包（闭包定理，证明从略）。在 ${\mathbb{R}}$ 上，即使 $c_1 = 1$ 也可能失效：$I = (x^2 - y)$ 的实部分解 $y = -1$ 没有实扩张，实数上的投影由 Tarski–Seidenberg 定理描述，结果一般只是半代数集。另一个常见错误是对任意一组生成元做齐次化：仿射理想 $J = (x_1, x_2 - x_1^2)$ 的零点只有原点，把这两个生成元齐次化得到 $(x_1, x_0x_2 - x_1^2)$，它在 ${\mathbb{P}}^2$ 中多出点 $(0{:}0{:}1)$；关于分次序的 Gröbner 基 $\{x_1, x_2\}$ 齐次化后才给出射影闭包的理想。

**应用一：隐式化。**给定参数化，求包含其像的最小代数集。

> [!IMPORTANT] 命题 19.27（多项式参数化的隐式化）
> 设 $k$ 为无限域，$f_1, \dots, f_n \in k[t_1, \dots, t_m]$，$F : k^m \to k^n$，$t \mapsto (f_1(t), \dots, f_n(t))$。令 $J = (x_1 - f_1, \dots, x_n - f_n) \subseteq k[t, x]$，$J_m = J \cap k[x_1, \dots, x_n]$。则 $J_m$ 恰为在 $F(k^m)$ 上取零值的多项式全体；因此 $V(J_m)$ 是包含 $F(k^m)$ 的最小代数集，它由 $t_1 > \cdots > t_m > x_1 > \cdots > x_n$ 的 lex Gröbner 基中不含 $t$ 的元素定义。

**证明.** 若 $p \in J_m$，写 $p = \sum_ih_i(t, x)(x_i - f_i(t))$，代入 $x = F(t)$ 得 $p(F(t)) = 0$。反之设 $p \in k[x]$ 在 $F(k^m)$ 上为零，则 $p(f_1(t), \dots, f_n(t)) \in k[t]$ 在 $k^m$ 上处处为零，$k$ 无限，故它是零多项式。$k[t]$-代数同态 $\varphi : k[t, x] \to k[t]$，$x_i \mapsto f_i$ 的核是 $J$（对任意 $h \in k[t, x]$，模 $J$ 把各 $x_i$ 换成 $f_i$ 得 $h \equiv \varphi(h)$），而 $\varphi(p) = 0$，故 $p \in J \cap k[x] = J_m$。最后一句由消元定理。 $\blacksquare$

例如 $x = uv$，$y = v$，$z = u^2$ 消去 $u, v$ 得 $J_2 = (x^2 - y^2z)$（Whitney 伞面）。在 ${\mathbb{C}}$ 上参数化是满的；在 ${\mathbb{R}}$ 上，$V(J_2)$ 中的半直线 $\{(0, 0, z) : z < 0\}$ 不在像中，它属于像的 Zariski 闭包。

**应用二：解方程组。**lex Gröbner 基把方程组化为三角形，最后一个元素只含最后一个变元。

#### 例 19.28（一个三元方程组）

  方程组 $x^2 + y^2 + z^2 = 4$，$x^2 + 2y^2 = 5$，$xz = 1$ 生成的理想关于 lex（$x > y > z$）的约化 Gröbner 基为
  
$$
x + 2z^3 - 3z,\quad y^2 - z^2 - 1,\quad z^4 - \tfrac32z^2 + \tfrac12
$$

  （第 19.4 节用代码复核）。$z^4 - \frac32z^2 + \frac12 = (z^2 - 1)(z^2 - \frac12)$ 给出 $z = \pm1, \pm\frac{1}{\sqrt2}$；前两个元素关于 $x$、$y$ 的首项系数为 $1$，由扩张定理（在 ${\mathbb{C}}$ 上）每个部分解都能扩张：$x = 3z - 2z^3 = 1/z$，$y = \pm\sqrt{1 + z^2}$。共 $8$ 个解：$(\pm1, \pm\sqrt2, \pm1)$（$x$ 与 $z$ 同号）与 $(\pm\sqrt2, \pm\frac{\sqrt6}{2}, \pm\frac{1}{\sqrt2})$（$x$ 与 $z$ 同号）。

当 $\dim_kS/I < \infty$（零维理想）时，还可以用线性代数求解。

> [!IMPORTANT] 命题 19.29（乘法矩阵的特征值）
> 设 $k$ 代数闭，$A = S/I$ 是有限维 $k$-线性空间。对 $f \in S$，记 $m_f : A \to A$ 为乘以 $f$ 的线性映射。则 $m_f$ 的特征值集合恰为 $\{f(p) : p \in V(I)\}$。特别地，$V(I)$ 是有限集，$m_{x_i}$ 的特征值是 $V(I)$ 中各点的第 $i$ 个坐标。

**证明.** 设 $p \in V(I)$。赋值 $\operatorname{ev}_p : A \to k$，$[g] \mapsto g(p)$ 是定义良好的非零线性泛函，且 $\operatorname{ev}_p \circ m_f = f(p)\,\operatorname{ev}_p$，即 $\operatorname{ev}_p$ 是对偶映射 $m_f^*$ 属于特征值 $f(p)$ 的特征向量；$m_f$ 与 $m_f^*$ 的特征值相同。反之设 $\lambda$ 不等于任何 $f(p)$，则 $V(I + (f - \lambda)) = \varnothing$，由弱零点定理（第 9.2 节）$1 = a + b(f - \lambda)$，$a \in I$，于是 $m_b \circ m_{f - \lambda} = \mathrm{id}_A$，$m_f - \lambda$ 可逆。取 $f = x_i$，$V(I)$ 中各点的每个坐标只有有限种取值，故 $V(I)$ 有限。 $\blacksquare$

由推论 19.15，标准单项式 $b_1, \dots, b_D$ 构成 $A$ 的基，$m_{x_i}$ 的矩阵由各 $x_ib_j$ 的正规形读出，这些矩阵两两交换。由上面的证明，赋值泛函 $\operatorname{ev}_p$（$p \in V(I)$）是全部对偶映射 $m_{x_i}^*$ 的公共特征向量，它在对偶基下的坐标为 $(b_1(p), \dots, b_D(p))$。若 $I$ 是根理想，由零点定理与中国剩余定理 $A \cong k^{V(I)}$，$D = |V(I)|$，诸 $\operatorname{ev}_p$ 构成 $A^*$ 的基；当 $1, x_1, \dots, x_n$ 都是标准单项式时，把转置矩阵 $m_{x_i}^\top$ 的公共特征向量按 $1$ 对应的坐标归一化，即可直接读出各点（习题 19.3）。数值上求特征值的方法见卷六·第 2 章。

**应用三：理想的交与商。**对理想 $I$ 与 $g \in S$，记 $I : g = \{h \in S : hg \in I\}$。

> [!IMPORTANT] 命题 19.30（交与商）
> 设 $I = (f_1, \dots, f_r)$，$J = (h_1, \dots, h_s)$，$t$ 为新变元。(1) $I \cap J = L \cap S$，其中 $L = (tf_1, \dots, tf_r, (1 - t)h_1, \dots, (1 - t)h_s) \subseteq S[t]$。(2) 设 $0 \ne g \in S$，$I \cap (g) = (p_1, \dots, p_u)$，则 $p_j/g \in S$ 且 $I : g = (p_1/g, \dots, p_u/g)$。

**证明.** (1) 若 $f \in I \cap J$，则 $f = tf + (1 - t)f \in L$。反之若 $f(x) = t\sum_ia_if_i + (1 - t)\sum_jb_jh_j$，$a_i, b_j \in S[t]$，令 $t = 0$ 得 $f \in J$，令 $t = 1$ 得 $f \in I$。(2) $h \in I : g$ 当且仅当 $hg \in I \cap (g)$。$p_j = gq_j$，$q_jg \in I$；若 $hg = \sum_jc_jp_j = g\sum_jc_jq_j$，由 $S$ 是整环得 $h = \sum_jc_jq_j$。 $\blacksquare$

例如 $I = (x^2, xy) = (x) \cap (x^2, y)$：$I \cap (x) = I$，故 $I : x = (x, y)$；$I \cap (y) = (xy)$，故 $I : y = (x)$。两个商分别检出嵌入素理想 $(x, y)$ 与孤立素理想 $(x)$，与第 9.1 节的准素分解一致。由 (1) 用消元计算交，再由 (2) 得到商；重复取商可计算饱和 $I : g^\infty$，它去掉 $V(I)$ 中含于 $V(g)$ 的分支。

### 19.2.4 复杂度与柱形代数分解

Buchberger 算法总会终止，但代价可能很高。Mayr 与 Meyer 构造了变量数为 $n$、生成元次数有界的理想，其中成员关系 $f = \sum_ia_if_i$ 的任何表示所需的系数次数关于 $n$ 是双指数的；${\mathbb{Q}}$ 上的理想成员问题是 EXPSPACE 完全的。相应地，约化 Gröbner 基的次数在最坏情形下关于 $n$ 是双指数的，一般上界形如 $d^{2^{O(n)}}$（$d$ 为生成元次数）。零维情形好得多：解的个数不超过 $\prod_i\deg f_i$（Bézout 型上界，平面曲线的情形见第 12.2 节），计算 Gröbner 基所需的运算次数关于 $d^n$ 是多项式的。实践中先计算 grevlex Gröbner 基（次数通常较低），零维时再借助 $S/I$ 上的线性代数换到 lex（FGLM 方法，运算量关于 $D = \dim_kS/I$ 是三次的），或直接使用命题 19.29；现代实现（F4、F5 算法）把许多约化合并为大型稀疏矩阵的行消元。

实数上的问题含不等式与量词，需要另一套工具。

> [!NOTE] 定义 19.31（半代数集）
> 设 $R$ 为实闭域（第 8.3 节），例如 ${\mathbb{R}}$。$R^n$ 的子集称为**半代数集**（semialgebraic set），若它可由形如 $\{x : p(x) = 0\}$、$\{x : p(x) > 0\}$（$p \in R[x_1, \dots, x_n]$）的集合经有限次并、交、补得到。

> [!IMPORTANT] 定理 19.32（Tarski–Seidenberg）
> 设 $R$ 为实闭域，$\pi : R^{n+1} \to R^n$ 为去掉最后一个坐标的投影。则 $\pi$ 把半代数集映为半代数集。等价地，实闭域的一阶理论（语言为 $0, 1, +, \cdot, <$）允许量词消去：每个公式等价于一个无量词公式，后者可由前者能行地算出。

下面用柱形代数分解说明构造思路。对不含自由变量的句子，消去量词后只需判定整数之间的等式与不等式，故实闭域的一阶理论可判定。若公式含有基域参数，无量词条件在实闭扩域中保持不变，这就得到第 8.3 节证明 Hilbert 第 17 问题时所用的转移原理。

> [!NOTE] 定义 19.33（柱形代数分解）
> ${\mathbb{R}}^n$ 的**柱形代数分解**（cylindrical algebraic decomposition，CAD）是把 ${\mathbb{R}}^n$ 分成有限个两两不交的半代数集（称为胞腔）的分解，递归定义如下：$n = 1$ 时由有限个点 $r_1 < \cdots < r_m$ 与它们分出的 $m + 1$ 个开区间组成；$n > 1$ 时，存在 ${\mathbb{R}}^{n-1}$ 的柱形代数分解，使对其每个胞腔 $C$，有连续半代数函数 $\xi_1 < \cdots < \xi_l : C \to {\mathbb{R}}$，而 $C \times {\mathbb{R}}$ 中的胞腔恰为图像 $\{(c, \xi_j(c))\}$ 与带形 $\{(c, y) : \xi_j(c) < y < \xi_{j+1}(c)\}$（$\xi_0 = -\infty$，$\xi_{l+1} = +\infty$）。给定有限集 $\mathcal F \subseteq {\mathbb{R}}[x_1, \dots, x_n]$，若每个 $f \in \mathcal F$ 在每个胞腔上符号不变，称该分解**适配于**（adapted to）$\mathcal F$。

> [!IMPORTANT] 定理 19.34（Collins）
> 对每个有限集 $\mathcal F \subseteq {\mathbb{Q}}[x_1, \dots, x_n]$，存在适配于 $\mathcal F$ 的柱形代数分解，且可以能行地算出各胞腔的样本点与定义条件；若 $\mathcal F$ 含 $s \ge 1$ 个次数不超过 $d \ge 1$ 的多项式，则胞腔个数不超过 $(2sd)^{2^{O(n)}}$。

**证明要点.** *投影阶段*：令 $\operatorname{Proj}(\mathcal F) \subseteq {\mathbb{R}}[x_1, \dots, x_{n-1}]$ 由各 $f \in \mathcal F$ 关于 $x_n$ 的系数、判别式 $\operatorname{Res}_{x_n}(f, \partial f/\partial x_n)$、两两结式 $\operatorname{Res}_{x_n}(f, g)$ 以及相应的子结式系数组成。关键引理是：在 ${\mathbb{R}}^{n-1}$ 的连通半代数集 $C$ 上，若 $\operatorname{Proj}(\mathcal F)$ 中各多项式符号不变，则各 $f(c, x_n)$ 的实根个数不变，并由互不相交的连续函数给出（可描绘性）。递归地对 $\operatorname{Proj}(\mathcal F)$ 构造 ${\mathbb{R}}^{n-1}$ 的分解。*提升阶段*：在每个底胞腔的样本点 $c$ 处，用 Sturm 序列隔离 $\prod_ff(c, x_n)$ 的实根，得到其上方的胞腔。每次投影使多项式的个数与次数大致平方，$n$ 次递归给出双指数界。 $\blacksquare$

> [!IMPORTANT] 定理 19.35（Sturm）
> 设 $R$ 为实闭域，$f \in R[x]$ 非常数。令 $f_0 = f$，$f_1 = f'$，$f_{i+1} = -\operatorname{rem}(f_{i-1}, f_i)$，直到 $f_{m+1} = 0$。对 $c \in R$ 记 $w(c)$ 为 $f_0(c), \dots, f_m(c)$ 去掉零之后的变号次数。若 $a < b$ 都不是 $f$ 的根，则 $f$ 在 $(a, b)$ 中互异根的个数等于 $w(a) - w(b)$。

证明从略，其要点是 $w(c)$ 只在 $f$ 的根处改变，且经过每个根时恰好减少 $1$。例如 $f = x^3 - 3x + 1$ 的 Sturm 序列为 $f$、$3x^2 - 3$、$2x - 1$、$\frac94$，在 $-\infty, 0, +\infty$ 处的变号次数为 $3, 2, 0$，故 $f$ 有一个负根与两个正根。

#### 例 19.36（圆的柱形代数分解与量词消去）

  取 $\mathcal F = \{x^2 + y^2 - 1\}$。投影：关于 $y$ 的首项系数为 $1$，判别式 $\operatorname{Res}_y(f, 2y) = 4(x^2 - 1)$ 在 $x = \pm1$ 处为零，${\mathbb{R}}$ 被分为 $(-\infty, -1)$、$\{-1\}$、$(-1, 1)$、$\{1\}$、$(1, \infty)$。提升：在样本点 $x = -2, -1, 0, 1, 2$ 处 $f(x, y)$ 的实根个数为 $0, 1, 2, 1, 0$，其上方分别有 $1, 3, 5, 3, 1$ 个胞腔，共 $13$ 个。由此读出 $\exists y\,(x^2 + y^2 - 1 = 0) \iff -1 \le x \le 1$：右边是上方有使 $f = 0$ 的胞腔的那些底胞腔之并。同样可得 $\exists x\,(ax^2 + bx + c = 0)$ 的无量词形式
  
$$
\begin{aligned} &(a \ne 0 \wedge b^2 - 4ac \ge 0) \\ \vee\ &(a = 0 \wedge b \ne 0) \vee (a = b = c = 0). \end{aligned}
$$

柱形代数分解的双指数代价在最坏情形下无法避免：Davenport 与 Heintz 构造了量词交替的公式族，其无量词形式本身的规模就是双指数的。只含存在量词的问题（判定半代数集是否非空）则有单指数算法。平方和与半定规划给出另一类实代数证书（第 8.3 节、卷六·第 11 章）。

## 19.3 数域与有限域上的基本算法

本节设 $K = {\mathbb{Q}}(\alpha)$ 为 $n$ 次数域，$\alpha \in {\mathcal{O}}_K$ 的极小多项式为首一的 $f \in {\mathbb{Z}}[x]$，算法的输入就是 $f$。由第 11.1 节，

$$
\operatorname{disc}(f) = D(1, \alpha, \dots, \alpha^{n-1}) = [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]^2\,d_K. \tag{19.1}
$$

${\mathcal{O}}_K$ 中作为 ${\mathbb{Z}}$-模秩为 $n$ 的子环称为**序**（order），例如 ${\mathbb{Z}}[\alpha]$。称序 ${\mathcal{O}}$ 是 **$p$-极大的**（$p$-maximal），若 $p \nmid [{\mathcal{O}}_K : {\mathcal{O}}]$。由 (19.1)，只有满足 $p^2 \mid \operatorname{disc}(f)$ 的素数 $p$ 可能整除指数，对其余素数 ${\mathbb{Z}}[\alpha]$ 自动是 $p$-极大的。

### 19.3.1 整基、$p$-极大性与 Dedekind 判据

> [!IMPORTANT] 定理 19.37（Dedekind 判据）
> 设 $p$ 为素数，$\bar f = \prod_{i=1}^g\bar g_i^{e_i}$ 是 ${\mathbb{F}}_p[x]$ 中的分解（$\bar g_i$ 互异、首一、不可约），$g_i \in {\mathbb{Z}}[x]$ 为首一提升，$F = \bigl(f - \prod_ig_i^{e_i}\bigr)/p \in {\mathbb{Z}}[x]$。则 ${\mathbb{Z}}[\alpha]$ 是 $p$-极大的当且仅当不存在 $i$ 使 $e_i \ge 2$ 且 $\bar g_i \mid \bar F$。等价地，记 $\bar g = \prod_i\bar g_i$，$\bar h = \prod_i\bar g_i^{e_i - 1}$，条件为 $\gcd(\bar F, \bar g, \bar h) = 1$。

**证明.** 记 ${\mathcal{O}} = {\mathbb{Z}}[\alpha] \cong {\mathbb{Z}}[x]/(f)$，${\mathfrak{m}}_i = (p, g_i(\alpha))$。由 ${\mathcal{O}}/p{\mathcal{O}} \cong {\mathbb{F}}_p[x]/(\bar f)$，${\mathcal{O}}$ 中含 $p$ 的极大理想恰为诸 ${\mathfrak{m}}_i$，剩余域为 $\kappa_i = {\mathbb{F}}_p[x]/(\bar g_i)$。

  **第一步**：$p \nmid N = [{\mathcal{O}}_K : {\mathcal{O}}]$ 当且仅当每个 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 是离散赋值环。若 $p \nmid N$，则 $N \notin {\mathfrak{m}}_i$ 在 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 中可逆，而 $N{\mathcal{O}}_K \subseteq {\mathcal{O}}$，故 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 等于 ${\mathcal{O}}_K$ 在 ${\mathcal{O}} \setminus {\mathfrak{m}}_i$ 处的局部化；后者是 Dedekind 整环的局部化，为 Noether 整闭局部整环且维数为 $1$，由第 11.1 节离散赋值环的等价刻画，它是离散赋值环。反之，令 $T = {\mathbb{Z}} \setminus p{\mathbb{Z}}$，$B = T^{-1}{\mathcal{O}}$。${\mathcal{O}}$ 的非零素理想位于某个素数 $\ell$ 之上，与 $T$ 不交者恰是 $\ell = p$ 的那些，故 $B$ 的极大理想恰为 $T^{-1}{\mathfrak{m}}_i$，$B$ 在其处的局部化是 ${\mathcal{O}}_{{\mathfrak{m}}_i}$。若这些都是离散赋值环，则 $B$ 整闭：若 $x \in K$ 在 $B$ 上整，则 $x$ 在每个 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 上整，而离散赋值环整闭，故 $x \in \bigcap_i{\mathcal{O}}_{{\mathfrak{m}}_i}$；整环等于它在全部极大理想处的局部化之交，故 $x \in B$。每个 $\beta \in {\mathcal{O}}_K$ 在 ${\mathbb{Z}} \subseteq B$ 上整，故 $\beta \in B$，即有 $t \in T$ 使 $t\beta \in {\mathcal{O}}$。于是有限群 ${\mathcal{O}}_K/{\mathcal{O}}$ 没有 $p$ 阶元，$p \nmid N$。

  **第二步**：令 $Q_i = \prod_{j \ne i}g_j^{e_j}$，则 $f = g_i^{e_i}Q_i + pF$，于是 $g_i(\alpha)^{e_i}Q_i(\alpha) = -pF(\alpha)$。$\bar g_i \nmid \bar Q_i$，故 $Q_i(\alpha) \notin {\mathfrak{m}}_i$，在 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 中可逆。若 $e_i = 1$，则 $g_i(\alpha) \in p{\mathcal{O}}_{{\mathfrak{m}}_i}$，${\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i} = (p)$。若 $e_i \ge 2$ 而 $\bar g_i \nmid \bar F$，则 $F(\alpha)$ 可逆，$p \in g_i(\alpha){\mathcal{O}}_{{\mathfrak{m}}_i}$，${\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i} = (g_i(\alpha))$。两种情形极大理想都是主理想，${\mathcal{O}}_{{\mathfrak{m}}_i}$ 是离散赋值环。设 $e_i \ge 2$ 且 $\bar g_i \mid \bar F$。在 ${\mathbb{Z}}[x]$ 中令 ${\mathfrak{n}} = (p^2, pg_i, g_i^2)$；由 $F \in (p, g_i)$ 得 $f \in {\mathfrak{n}}$，故 ${\mathfrak{m}}_i/{\mathfrak{m}}_i^2 \cong (p, g_i)/{\mathfrak{n}}$。映射 $\kappa_i^2 \to (p, g_i)/{\mathfrak{n}}$，$(\bar a, \bar b) \mapsto pa + g_ib$ 定义良好且满。它是单射：若 $pa + g_ib \in {\mathfrak{n}}$，模 $p$ 得 $\bar g_i^2 \mid \bar g_i\bar b$，故 $b \in (p, g_i)$，$g_ib \in {\mathfrak{n}}$；再由 $pa = p^2u + pg_iv + g_i^2w$ 模 $p$ 得 $p \mid w$，两边除以 $p$ 得 $a \in (p, g_i)$。局部化不改变 $\kappa_i$-线性空间 ${\mathfrak{m}}_i/{\mathfrak{m}}_i^2$，于是 $\dim_{\kappa_i}{\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i}/{\mathfrak{m}}_i^2{\mathcal{O}}_{{\mathfrak{m}}_i} = 2$，${\mathcal{O}}_{{\mathfrak{m}}_i}$ 不是离散赋值环。

  合并两步即得判据。$\bar g_i$ 整除 $\gcd(\bar g, \bar h)$ 当且仅当 $e_i \ge 2$，且 $\prod_ig_i^{e_i}$ 恰是 $\bar g\bar h$ 的提升，故两种表述等价。 $\blacksquare$

> **注 19.38（扩大序与 Round 2 算法）**：
  判据不成立时，记 $\bar T = \gcd(\bar F, \bar g, \bar h)$，$U \in {\mathbb{Z}}[x]$ 为 $\bar f/\bar T$ 的提升，则 ${\mathcal{O}}' = {\mathbb{Z}}[\alpha] + p^{-1}U(\alpha){\mathbb{Z}}[\alpha]$ 是序，$[{\mathcal{O}}' : {\mathbb{Z}}[\alpha]] = p^{\deg\bar T}$（证明从略）。对一般的序 ${\mathcal{O}}$，令 $I_p = \{x \in {\mathcal{O}} : x^m \in p{\mathcal{O}} \text{ 对某个 } m\}$ 为 $p$ 的根理想，${\mathcal{O}}' = \{x \in K : xI_p \subseteq I_p\}$，则 ${\mathcal{O}} \subseteq {\mathcal{O}}' \subseteq p^{-1}{\mathcal{O}}$，且 ${\mathcal{O}}$ 是 $p$-极大的当且仅当 ${\mathcal{O}}' = {\mathcal{O}}$（Pohst–Zassenhaus）。证明要点：$p \in I_p$ 给出 $p{\mathcal{O}}' \subseteq {\mathcal{O}}$；行列式技巧给出 ${\mathcal{O}}' \subseteq {\mathcal{O}}_K$；若 ${\mathcal{O}}$ 是 $p$-极大的，则 ${\mathcal{O}}'/{\mathcal{O}}$ 是 ${\mathcal{O}}_K/{\mathcal{O}}$ 中被 $p$ 零化的子群，只能为零。反之若 ${\mathcal{O}}$ 不是 $p$-极大的，取 $\beta \in {\mathcal{O}}_K \setminus {\mathcal{O}}$ 使 $p\beta \in {\mathcal{O}}$；$I_p/p{\mathcal{O}}$ 是有限环 ${\mathcal{O}}/p{\mathcal{O}}$ 的诣零根，故 $I_p^j \subseteq p{\mathcal{O}}$ 对充分大的 $j$ 成立，取使 $\beta I_p^j \subseteq {\mathcal{O}}$ 的最小 $j \ge 1$，则 $\beta I_p^{j-1}$ 中不属于 ${\mathcal{O}}$ 的元素 $\gamma$ 满足 $\gamma I_p \subseteq {\mathcal{O}}$，且 $\gamma I_p$ 中元素的幂落在 $p{\mathcal{O}}_K \cap {\mathcal{O}}$ 中。由 Lying over 定理（第 9.2 节），${\mathcal{O}}$ 的每个含 $p$ 的素理想都是 ${\mathcal{O}}_K$ 的某个素理想与 ${\mathcal{O}}$ 之交，从而包含 $p{\mathcal{O}}_K \cap {\mathcal{O}}$；所以 $p{\mathcal{O}}_K \cap {\mathcal{O}} \subseteq I_p$，于是 $\gamma I_p \subseteq I_p$，$\gamma \in {\mathcal{O}}' \setminus {\mathcal{O}}$。反复以 ${\mathcal{O}}'$ 代替 ${\mathcal{O}}$ 便得到 $p$-极大序，再对 $\operatorname{disc}(f)$ 的每个平方因子素数执行一遍，得到 ${\mathcal{O}}_K$ 的整基；经 Hermite 标准形，整基可取成三角形状 $\omega_i = \bigl(\sum_{j \le i}a_{ij}\alpha^{j-1}\bigr)/N_i$，$a_{ij}, N_i \in {\mathbb{Z}}$。整个算法中通常最费时的一步是分解 $\operatorname{disc}(f)$ 以找出其平方因子。

> [!NOTE] 定义 19.39（行 Hermite 标准形）
> 设 $H = (h_{ij}) \in {\mathbb{Z}}^{m \times n}$ 的秩为 $r$。称 $H$ 处于**行 Hermite 标准形**（row Hermite normal form，HNF），若：(1) 前 $r$ 行非零，后 $m - r$ 行为零；(2) 记第 $i$ 行首个非零元所在列为 $j_i$（$1 \le i \le r$），则主元列严格递增 $1 \le j_1 < j_2 < \cdots < j_r \le n$，且每个主元 $h_{i, j_i} > 0$；(3) 对任意 $1 \le k < i \le r$，主元正上方的元素满足 $0 \le h_{k, j_i} < h_{i, j_i}$。

> [!IMPORTANT] 定理 19.40（Hermite 标准形的存在与唯一）
> 对每个整数矩阵 $A \in {\mathbb{Z}}^{m \times n}$，存在幺模矩阵 $U \in \mathrm{GL}_m({\mathbb{Z}})$ 使 $H = UA$ 处于行 Hermite 标准形，且 $H$ 仅由行格 $L \coloneqq {\mathbb{Z}}^m A \subseteq {\mathbb{Z}}^n$ 唯一确定。特别地：
>
> 1. 当 $\operatorname{rank} A = n$ 时，$H$ 的前 $n$ 行构成上三角方阵，给出 $L$ 的规范 ${\mathbb{Z}}$-基，且指数 $[{\mathbb{Z}}^n : L] = \prod_{j=1}^n h_{jj}$；
> 2. 任意向量 $v \in {\mathbb{Z}}^n$ 属于 $L$，当且仅当按 $i = 1, \dots, r$ 依次以主元 $h_{i, j_i}$ 对 $v$ 作整除消去时每次均整除且最终余向量为零。

**证明.** **存在**。对主元行 $i = 1, \dots, r$ 依次作 $\mathrm{GL}_m({\mathbb{Z}})$ 中的初等整行变换（换行、某行取负、一行的整数倍加到另一行）：在第 $i, \dots, m$ 行中取最左边的非零列 $j_i$；只要该列在 $i, \dots, m$ 行中有至少两个非零元，便取绝对值最小的正元素所在行，用带余除法消去其余行的该列分量，使最小正绝对值严格下降，有限步后仅剩一个非零元，换至第 $i$ 行并化正。随后对每个 $k < i$ 从第 $k$ 行减去 $\lfloor h_{k, j_i}/h_{i, j_i} \rfloor$ 倍第 $i$ 行，使 $0 \le h_{k, j_i} < h_{i, j_i}$；因 $h_{i, j} = 0$（$j < j_i$），这一步不破坏已约化的前序主元列。

  **唯一**。设 $H, H'$ 为行格同为 $L$ 的两个行 Hermite 标准形，其秩必相等。记 $H_1, \dots, H_r$ 为 $H$ 的非零行。对非零向量 $w = \sum_{s=1}^r c_s H_s \in L$，取最小下标 $i_0$ 使 $c_{i_0} \ne 0$，则 $w$ 的首个非零坐标必在第 $j_{i_0}$ 列且为 $c_{i_0} h_{i_0, j_{i_0}}$。由此，全体非零向量 $w \in L$ 的首非零列指标集合恰为 $\{j_1, \dots, j_r\}$，故 $H$ 与 $H'$ 的主元列完全一致；且对每个 $i$，令 $L_{j_i} \coloneqq \{w \in L : w_1 = \cdots = w_{j_i - 1} = 0\}$，则 $h_{i, j_i} = \min\{w_{j_i} > 0 : w \in L_{j_i}\} = h'_{i, j_i}$。再对 $i = r, r - 1, \dots, 1$ 逆向归纳证明 $H_i = H'_i$：设 $t > i$ 时已有 $H_t = H'_t$。由于 $H_i - H'_i \in L_{j_i}$ 且其第 $j_i$ 坐标为零，可写 $H_i - H'_i = \sum_{t = i+1}^r c_t H_t$（$c_t \in {\mathbb{Z}}$）。若系数不全为零，取最小下标 $t_0 > i$ 使 $c_{t_0} \ne 0$，比较第 $j_{t_0}$ 坐标得 $h_{i, j_{t_0}} - h'_{i, j_{t_0}} = c_{t_0} h_{t_0, j_{t_0}}$，但 $|h_{i, j_{t_0}} - h'_{i, j_{t_0}}| < h_{t_0, j_{t_0}}$，矛盾。故 $H_i = H'_i$。最后，(1)(2) 由上三角基与首非零坐标刻画直接得出。 $\blacksquare$

在矩阵消元中，朴素的整行变换可能引起中间系数指数膨胀；当已知满秩格指数的正整数倍数 $D$（例如数域序算法中的 $D = |\operatorname{disc}(f)|$）时，在模 $D$ 意义下执行消元（模行列式 HNF 算法），即可在关于 $m, n$ 与输入位长的多项式时间内算出 $H$，并给出注记注 19.38 中的三角整基。

#### 例 19.41（Dedekind 的三次域）

  $f = x^3 + x^2 - 2x + 8$，$\operatorname{disc}(f) = -2012 = -2^2\cdot503$，只需检查 $p = 2$。$\bar f = x^2(x + 1)$，取 $g_1 = x$（$e_1 = 2$），$g_2 = x + 1$，$f - x^2(x + 1) = -2x + 8$，$F = -x + 4$，$\bar F = x$ 被 $\bar g_1$ 整除，故 $2 \mid [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$。$\bar T = x$，$U = x^2 + x$，$\beta = (\alpha^2 + \alpha)/2 \in {\mathcal{O}}_K$，其极小多项式为 $x^3 - 2x^2 + 3x - 10$。${\mathbb{Z}} + {\mathbb{Z}}\alpha + {\mathbb{Z}}\beta$ 的判别式为 $-2012/4 = -503$，无平方因子，故它就是 ${\mathcal{O}}_K$，$d_K = -503$。对二次域 ${\mathbb{Q}}(\sqrt d)$，同样的计算表明 ${\mathbb{Z}}[\sqrt d]$ 是 $2$-极大的当且仅当 $d \not\equiv 1 \pmod 4$，与第 11.1 节一致。

### 19.3.2 范数、迹、结式与素理想分解

$f = x^n + a_1x^{n-1} + \cdots + a_n$ 的**友矩阵**（companion matrix）$C_f$ 是乘以 $\alpha$ 在基 $1, \alpha, \dots, \alpha^{n-1}$ 下的矩阵：前 $n - 1$ 列为 $e_2, \dots, e_n$，最后一列为 $(-a_n, \dots, -a_1)^\top$。

> [!IMPORTANT] 命题 19.42（范数、迹与判别式的计算）
> 设 $g \in {\mathbb{Q}}[x]$，$\beta = g(\alpha)$，$\alpha_1, \dots, \alpha_n$ 为 $f$ 在 ${\mathbb{C}}$ 中的根。则 $\beta$ 的乘法矩阵为 $g(C_f)$，且
>
> $$
> \operatorname{N}_{K/{\mathbb{Q}}}(\beta) = \det g(C_f) = \operatorname{Res}(f, g), \quad \operatorname{Tr}_{K/{\mathbb{Q}}}(\beta) = \operatorname{tr} g(C_f),
> $$
>
>   $\operatorname{disc}(f) = (-1)^{n(n-1)/2}\operatorname{Res}(f, f')$。若 $g \equiv g_1 \pmod f$，则 $\operatorname{Res}(f, g) = \operatorname{Res}(f, g_1)$。

**证明.** $m_{g(\alpha)} = g(m_\alpha)$ 的矩阵为 $g(C_f)$。$C_f$ 的特征多项式是 $f$，在 ${\mathbb{C}}$ 上可三角化，对角元为 $\alpha_i$，故 $g(C_f)$ 可三角化，对角元为 $g(\alpha_i)$，于是行列式与迹分别为 $\prod_ig(\alpha_i)$ 与 $\sum_ig(\alpha_i)$；由引理 19.25(2) 与 $f$ 首一，$\prod_ig(\alpha_i) = \operatorname{Res}(f, g)$，最后一句随之成立。又 $f'(\alpha_i) = \prod_{j \ne i}(\alpha_i - \alpha_j)$，故
  
$$
\textstyle\operatorname{disc}(f) = \prod_{i<j}(\alpha_i - \alpha_j)^2 = (-1)^{\frac{n(n-1)}{2}}\prod_if'(\alpha_i). \qedhere
$$ $\blacksquare$

于是范数与判别式可以完全在 ${\mathbb{Q}}$ 中计算，过程与 Euclid 算法相同：对首项系数为 $a_l$ 的 $f$ 与 $r = g \bmod f \ne 0$，由引理 19.25(2) 得 $\operatorname{Res}(f, g) = a_l^{\deg g - \deg r}\operatorname{Res}(f, r)$；交换两个多项式的位置相当于交换 Sylvester 矩阵的两组列，$\operatorname{Res}(g, f) = (-1)^{\deg f\deg g}\operatorname{Res}(f, g)$。例如 $f = x^3 + ax + b$ 时 $\operatorname{disc}(f) = -4a^3 - 27b^2$。对 $f = x^3 - x - 1$，$\operatorname{disc}(f) = -23$ 无平方因子，${\mathcal{O}}_K = {\mathbb{Z}}[\alpha]$；$\operatorname{N}(1 + \alpha) = \operatorname{Res}(f, x + 1) = -f(-1) = 1$，$1 + \alpha = \alpha^3$ 是单位。

**素理想分解。**确定 ${\mathbb{Z}}[\alpha]$ 是 $p$-极大之后（定理 19.37），在 ${\mathbb{F}}_p[x]$ 中分解 $\bar f = \prod_i\bar g_i^{e_i}$，由第 11.2 节的 Dedekind–Kummer 定理，$p{\mathcal{O}}_K = \prod_i(p, g_i(\alpha))^{e_i}$，剩余次数为 $\deg g_i$。$p$ 整除指数时，设 $p{\mathcal{O}}_K = \prod_i{\mathfrak{P}}_i^{e_i}$，改为在整基下计算有限维 ${\mathbb{F}}_p$-代数 ${\mathcal{O}}_K/p{\mathcal{O}}_K \cong \prod_i{\mathcal{O}}_K/{\mathfrak{P}}_i^{e_i}$：它的诣零根非零当且仅当 $p$ 分歧；模去诣零根后的约化代数同构于 $\prod_i{\mathcal{O}}_K/{\mathfrak{P}}_i$，是有限域之积，其各因子可用下一小节 Berlekamp 方法中的子代数 $\{h : h^p = h\}$ 分开。于是素理想分解的核心是有限域上的多项式分解。

#### 例 19.43（判别式相同的两个三次域）

  $f_1 = x^3 + 10x + 1$ 与 $f_2 = x^3 - 8x + 15$ 的判别式都是 $-4027$（素数），两者的根生成的域 $K_1, K_2$ 都有 ${\mathcal{O}}_{K_i} = {\mathbb{Z}}[\alpha_i]$，$d_{K_i} = -4027$。模 $17$：$f_1$ 不可约，而 $f_2 \equiv (x + 4)(x + 6)(x + 7)$。故 $17$ 在 $K_1$ 中惯性、在 $K_2$ 中完全分裂，两个域不同构：次数与判别式不是数域的完全不变量。模 $4027$ 两者都形如（一次）$\cdot$（一次）$^2$，例如 $f_1 \equiv (x - 403)(x - 1812)^2$，与 $4027 \mid d_K$ 时分歧相符。

同样的模 $p$ 分解也用于计算 Galois 群：若 $p \nmid \operatorname{disc}(f)$，$\bar f$ 的不可约因子次数给出 Galois 群中某个元素在根集上的轮换型（第 8.1 节）。例如 $x^5 - x - 1$（判别式 $2869 = 19\cdot151$）模 $2$ 分解为 $(x^2 + x + 1)(x^3 + x^2 + 1)$、模 $3$ 不可约。后者说明它在 ${\mathbb{Q}}$ 上不可约，Galois 群在 $5$ 个根上传递并含 $5$-轮换；前者给出 $(2, 3)$ 型元素，其立方是对换。素数次传递置换群含对换时必为全对称群，故 Galois 群为 $S_5$。

> [!WARNING] $p$ 整除指数时，$f$ 模 $p$ 的分解不反映 $p$ 的分解
> 在例 19.41 的域中 $\bar f = x^2(x + 1)$ 有重因子，若照搬 Dedekind–Kummer 定理会得出“$2$ 分歧”。但 $2 \nmid d_K = -503$，$2$ 不分歧。事实上，在整基 $1, \alpha, \beta$ 下 $\alpha^2 = -\alpha + 2\beta$，$\alpha\beta = \alpha - 4$，$\beta^2 = \beta - 2\alpha - 2$，模 $2$ 后 $\bar\alpha^2 = \bar\alpha$，$\bar\beta^2 = \bar\beta$，$\bar\alpha\bar\beta = \bar\alpha$，${\mathcal{O}}_K/2{\mathcal{O}}_K$ 的 $8$ 个元素都是幂等元，故 ${\mathcal{O}}_K/2{\mathcal{O}}_K \cong {\mathbb{F}}_2^3$，$2$ 完全分裂为三个剩余次数为 $1$ 的素理想。更进一步，对任何生成 $K$ 的 $\gamma \in {\mathcal{O}}_K$，若 $2 \nmid [{\mathcal{O}}_K : {\mathbb{Z}}[\gamma]]$，Dedekind–Kummer 定理要求 $\gamma$ 的极小多项式模 $2$ 有三个互异的一次因子，而 ${\mathbb{F}}_2[x]$ 中只有 $x$ 与 $x + 1$ 两个首一一次多项式；所以 $2$ 整除每个 $[{\mathcal{O}}_K : {\mathbb{Z}}[\gamma]]$，${\mathcal{O}}_K$ 不是单生成的（第 11.2 节对同一个域有相同的讨论）。障碍由指数 $[{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$ 度量，正确的对象是 ${\mathbb{F}}_p$-代数 ${\mathcal{O}}_K/p{\mathcal{O}}_K$，而不是 $\bar f$。

### 19.3.3 有限域上的分解：无平方、不同次与 Berlekamp

设 $q$ 为素数 $p$ 的幂。${\mathbb{F}}_q$ 是完全域，$a \mapsto a^p$ 是 ${\mathbb{F}}_q$ 的自同构，${\mathbb{F}}_q$ 上的不可约多项式都可分（第 7.2–7.3 节）。分解首一的 $f \in {\mathbb{F}}_q[x]$ 分三步：无平方分解、不同次分解、等次分解。

> [!IMPORTANT] 命题 19.44（无平方部分）
> 设 $f = \prod_iP_i^{a_i}$，$P_i$ 为互异首一不可约多项式。则
>
> $$
> \gcd(f, f') = \prod_{p \nmid a_i}P_i^{a_i - 1}\prod_{p \mid a_i}P_i^{a_i}.
> $$
>
>   特别地，$f$ 无平方因子当且仅当 $\gcd(f, f') = 1$；$f' = 0$ 当且仅当 $f$ 是某个多项式的 $p$ 次幂。

**证明.** $f' = \sum_ia_iP_i'P_i^{a_i - 1}\prod_{j \ne i}P_j^{a_j}$。固定 $i$，和式中 $j \ne i$ 的各项都被 $P_i^{a_i}$ 整除。若 $p \mid a_i$，第 $i$ 项为零，故 $P_i^{a_i} \mid f'$。若 $p \nmid a_i$，由 $P_i$ 可分，$P_i' \ne 0$ 且 $P_i \nmid P_i'$，故第 $i$ 项恰被 $P_i^{a_i - 1}$ 整除，$P_i$ 在 $f'$ 中的指数恰为 $a_i - 1$。这给出公式。$f' = 0$ 时上式迫使每个 $a_i$ 被 $p$ 整除，$f = \bigl(\prod_iP_i^{a_i/p}\bigr)^p$；反之显然。 $\blacksquare$

由此得到无平方分解算法：令 $u = \gcd(f, f')$，$w = f/u = \prod_{p \nmid a_i}P_i$；反复计算 $y = \gcd(w, u)$，第 $j$ 次得到 $w/y = \prod_{a_i = j,\, p \nmid a_i}P_i$，再以 $y$、$u/y$ 代替 $w$、$u$；当 $w = 1$ 时剩下的 $u$ 满足 $u' = 0$，对系数开 $p$ 次方（$c \mapsto c^{q/p}$，$x^{pk} \mapsto x^k$）后递归。以下设 $f$ 首一无平方因子，$\deg f = n$。

> [!IMPORTANT] 命题 19.45（不同次分解）
> 令 $f_0 = f$，对 $d = 1, 2, \dots$ 令 $D_d = \gcd(f_{d-1}, x^{q^d} - x)$，$f_d = f_{d-1}/D_d$。则 $D_d$ 是 $f$ 的全部 $d$ 次不可约因子之积。若 $f_d \ne 1$ 且 $\deg f_d < 2(d + 1)$，则 $f_d$ 不可约。

**证明.** 由第 7.3 节，$x^{q^d} - x$ 是 ${\mathbb{F}}_q$ 上全部次数整除 $d$ 的首一不可约多项式之积。归纳地，$f_{d-1}$ 无平方因子且其不可约因子的次数都至少为 $d$，故 $D_d$ 是其中次数恰为 $d$ 的因子之积。$f_d$ 的不可约因子次数都至少为 $d + 1$，若它可约则次数至少为 $2(d + 1)$。$x^{q^d} \bmod f_{d-1}$ 由前一步的结果作一次 $q$ 次幂（反复平方，$O(\log q)$ 次模乘）得到。 $\blacksquare$

> [!IMPORTANT] 定理 19.46（Berlekamp）
> 设 $f = P_1\cdots P_r$，$P_i$ 为互异首一不可约多项式，$A = {\mathbb{F}}_q[x]/(f)$。令 $Q = (q_{ij})_{0 \le i, j < n}$，$x^{iq} \equiv \sum_jq_{ij}x^j \pmod f$。
>
> 1. $B = \{h \in A : h^q = h\}$ 是 $A$ 的 $r$ 维 ${\mathbb{F}}_q$-子代数，$h = \sum_iv_ix^i$ 属于 $B$ 当且仅当行向量 $v$ 满足 $v(Q - I) = 0$；故 $r = n - \operatorname{rank}(Q - I)$。
> 2. 对 $h \in B$ 有 $f = \prod_{c \in {\mathbb{F}}_q}\gcd(f, h - c)$；$h \notin {\mathbb{F}}_q$ 时这是非平凡分解。
> 3. 对 $B$ 的任一组基 $h_1, \dots, h_r$ 与任意 $i \ne j$，有某个 $h_l$ 与 $c \in {\mathbb{F}}_q$ 使 $P_i \mid h_l - c$ 而 $P_j \nmid h_l - c$；因此用全部 $h_l - c$ 依次与已得因子取 $\gcd$，可得到完全分解。

**证明.** 由中国剩余定理 $A \cong \prod_i{\mathbb{F}}_q[x]/(P_i)$，每个因子是有限域 ${\mathbb{F}}_{q^{\deg P_i}}$，其中满足 $c^q = c$ 的元素恰为 ${\mathbb{F}}_q$。故 $B \cong {\mathbb{F}}_q^r$，$\dim B = r$。对 $h = \sum_iv_ix^i$，由 $v_i^q = v_i$ 与 Frobenius 的可加性，$h^q = \sum_iv_ix^{iq} \equiv \sum_j(vQ)_jx^j$，得 (1)。设 $h \in B$ 的分量为 $(c_1, \dots, c_r) \in {\mathbb{F}}_q^r$，则 $P_i \mid h - c$ 当且仅当 $c = c_i$，故 $\gcd(f, h - c) = \prod_{c_i = c}P_i$，乘起来得 $f$；$h \notin {\mathbb{F}}_q$ 即诸 $c_i$ 不全相等，分解非平凡。若每个 $h_l$ 的第 $i$、$j$ 分量都相等，则 $B$ 的每个元素亦然，但 $B \cong {\mathbb{F}}_q^r$ 含第 $i$ 分量为 $1$、其余为 $0$ 的元素，矛盾，得 (3)。 $\blacksquare$

#### 例 19.47（$x^4 + 1$ 在 ${\mathbb{F}}_3$ 上）

  $f = x^4 + 1$，$q = 3$：$x^0 = 1$，$x^3$，$x^6 \equiv -x^2$，$x^9 \equiv x$，故 $Q$ 的四行为 $(1,0,0,0)$、$(0,0,0,1)$、$(0,0,2,0)$、$(0,1,0,0)$。$vQ = v$ 化为 $v_2 = 0$，$v_1 = v_3$，故 $r = 2$，$B$ 由 $1$ 与 $h = x^3 + x$ 张成。在 ${\mathbb{F}}_3[x]/(x^2 + x + 2)$ 中 $h \equiv 2$，在 ${\mathbb{F}}_3[x]/(x^2 + 2x + 2)$ 中 $h \equiv 1$，于是 $\gcd(f, h - 1) = x^2 + 2x + 2$，$\gcd(f, h - 2) = x^2 + x + 2$，$\gcd(f, h) = 1$。

计算 $Q$（先用反复平方以 $O(\log q)$ 次模乘求出 $x^q \bmod f$，再逐次乘以它）与其零空间共需 $O(n^2\log q + n^3)$ 次域运算，但 (2) 要对 $q$ 个常数取 $\gcd$，运算量关于 $q$（而非 $\log q$）是多项式的。$q$ 很大时改用随机化：对随机的 $h \in B$ 计算 $\gcd(f, h^{(q-1)/2} - 1)$，原理与下面的定理相同。

### 19.3.4 Cantor–Zassenhaus 与 ${\mathbb{Z}}[x]$ 上的 Hensel 提升

不同次分解之后，只需分解不可约因子次数都等于 $d$ 的无平方多项式。

> [!IMPORTANT] 定理 19.48（Cantor–Zassenhaus 等次分解）
> 设 $q$ 为奇数，$f \in {\mathbb{F}}_q[x]$ 首一无平方因子，$\deg f = n = rd$，$r \ge 2$，其不可约因子 $P_1, \dots, P_r$ 的次数都是 $d$。在 $\deg a < n$ 的多项式中均匀随机地取 $a$，令 $b \equiv a^{(q^d-1)/2} \pmod f$。则 $\gcd(f, a)$ 与 $\gcd(f, b - 1)$ 都不是 $f$ 的真因子的概率等于 $q^{-dr} + 2^{1-r}(1 - q^{-d})^r$，不超过 $2^{1-r} \le \frac12$。

**证明.** 由中国剩余定理，$a \mapsto (a \bmod P_1, \dots, a \bmod P_r)$ 是 $\deg a < n$ 的多项式到 $\prod_i{\mathbb{F}}_q[x]/(P_i) \cong {\mathbb{F}}_{q^d}^r$ 的双射，故各分量 $a_i$ 独立且在 ${\mathbb{F}}_{q^d}$ 中均匀分布。${\mathbb{F}}_{q^d}^\times$ 是偶数阶 $q^d - 1$ 的循环群，$c \mapsto c^{(q^d-1)/2}$ 取值 $\pm1$，取 $1$ 当且仅当 $c$ 是平方，平方元恰有 $(q^d-1)/2$ 个。$\gcd(f, a) = \prod_{a_i = 0}P_i$，$\gcd(f, b - 1) = \prod_{b_i = 1}P_i$。若部分而非全部 $a_i = 0$，前者是真因子。若 $a_i$ 全不为零，则各 $b_i$ 独立地以概率 $\frac12$ 取 $\pm1$，后者不是真因子当且仅当 $b_i$ 全相等，概率为 $2^{1-r}$。$a = 0$ 时两者都不是真因子。合计得失败概率 $q^{-dr} + 2^{1-r}(1 - q^{-d})^r$。由 $(1 - q^{-d})^r \le 1 - q^{-d}$ 与 $q^{-dr} \le 2^{1-r}q^{-d}$（因 $q^d \ge 3$），它不超过 $2^{1-r}$。 $\blacksquare$

对两个真因子递归，直到每个因子的次数为 $d$；每次尝试的主要代价是计算 $a^{(q^d-1)/2} \bmod f$ 所需的 $O(d\log q)$ 次模乘，总期望运算量关于 $n$ 与 $\log q$ 是多项式的。$q = 2^s$ 时把 $a^{(q^d-1)/2}$ 换成 $a + a^2 + a^4 + \cdots + a^{2^{sd-1}}$（它在每个分量上是 ${\mathbb{F}}_{q^d} \to {\mathbb{F}}_2$ 的迹），论证类似。对大素数 $p$，是否存在 ${\mathbb{F}}_p[x]$ 上关于 $n$ 与 $\log p$ 为多项式时间的确定性分解算法，至今未知。

回到 ${\mathbb{Z}}[x]$：模 $p$ 的分解经 Hensel 提升成为模 $p^k$ 的分解。这是第 11.3 节 Hensel 引理在因子层面的形式。

> [!IMPORTANT] 定理 19.49（Hensel 提升）
> 设 $f \in {\mathbb{Z}}[x]$，$p$ 为素数，$g, h \in {\mathbb{Z}}[x]$，$g$ 首一，$f \equiv gh \pmod p$，且 $\bar g, \bar h$ 在 ${\mathbb{F}}_p[x]$ 中互素。则对每个 $k \ge 1$，存在 $g_k, h_k \in {\mathbb{Z}}[x]$，$g_k$ 首一且 $\deg g_k = \deg g$，$g_k \equiv g$，$h_k \equiv h \pmod p$，$f \equiv g_kh_k \pmod{p^k}$；并且 $g_k, h_k$ 模 $p^k$ 唯一。

**证明.** **存在**：对 $k$ 归纳，$k = 1$ 取 $g, h$。设 $g_k, h_k$ 已有，$m = \deg g$，$e = (f - g_kh_k)/p^k \in {\mathbb{Z}}[x]$。取 $s, t$ 使 $\bar s\bar g + \bar t\bar h = 1$。在 ${\mathbb{F}}_p[x]$ 中写 $\bar e\bar t = \bar c\bar g + \bar u$，$\deg\bar u < m$，令 $\bar v = \bar e\bar s + \bar c\bar h$，则 $\bar u\bar h + \bar v\bar g = \bar e$。取 $u, v$ 为提升（$\deg u < m$），令 $g_{k+1} = g_k + p^ku$，$h_{k+1} = h_k + p^kv$。由 $2k \ge k + 1$，
  
$$
g_{k+1}h_{k+1} \equiv g_kh_k + p^k(uh_k + vg_k) \equiv f \pmod{p^{k+1}},
$$

  且 $g_{k+1}$ 首一、次数为 $m$。**唯一**：设 $(g', h')$ 也满足条件，且已知 $g' \equiv g_k$，$h' \equiv h_k \pmod{p^j}$，$1 \le j < k$。写 $g' = g_k + p^ju$，$h' = h_k + p^jv$，$\deg u < m$。由 $g'h' - g_kh_k = p^j(uh_k + vg_k) + p^{2j}uv \equiv 0 \pmod{p^k}$ 得 $\bar u\bar h + \bar v\bar g = 0$，于是 $\bar g \mid \bar u$，由次数 $\bar u = 0$，进而 $\bar v = 0$，即同余对 $p^{j+1}$ 成立。归纳到 $j = k$。 $\blacksquare$

**Zassenhaus 方法**。设 $f \in {\mathbb{Z}}[x]$ 首一且无平方因子（先在 ${\mathbb{Q}}[x]$ 中做无平方分解；首项系数为 $c$ 的 $n$ 次本原多项式 $f$ 经 $c^{n-1}f(x/c)$ 化为首一情形，再把所得因子 $g_j$ 换成 $g_j(cx)$ 的本原部分）。(i) 取素数 $p \nmid \operatorname{disc}(f)$，于是 $\bar f$ 无平方因子；(ii) 在 ${\mathbb{F}}_p[x]$ 中分解 $\bar f = \bar g_1\cdots\bar g_r$；(iii) 反复应用定理 19.49 得 $f \equiv g_1\cdots g_r \pmod{p^k}$，其中 $p^k > 2C$，$C$ 是 $f$ 的首一因子的系数绝对值的上界；(iv) 对 $\{1, \dots, r\}$ 的子集 $S$ 按大小递增，取 $\prod_{i \in S}g_i \bmod p^k$ 的系数落在 $(-p^k/2, p^k/2]$ 中的代表 $G_S$，在 ${\mathbb{Z}}[x]$ 中试除 $f$，成功则记录因子 $G_S$，以 $f/G_S$ 代替 $f$，并从指标集中去掉 $S$。正确性：若 $f = GH$，$G$ 首一，则 $\bar G = \prod_{i \in S}\bar g_i$ 对某个 $S$ 成立，由提升的唯一性 $G \equiv \prod_{i \in S}g_i \pmod{p^k}$，而 $G$ 的系数绝对值不超过 $C < p^k/2$，故 $G = G_S$。系数界可取如下：若 $f = x^n + a_1x^{n-1} + \cdots + a_n$，$B = \max_i|a_i|$，则 $f$ 的复根 $z$ 满足 $|z| < 1 + B$（否则 $|a_1z^{n-1} + \cdots + a_n| \le B\frac{|z|^n - 1}{|z| - 1} < |z|^n$），故 $m$ 次首一因子的 $x^{m-j}$ 项系数不超过 $\binom mj(1 + B)^j$。

#### 例 19.50（$x^4 + 1$ 与 $x^4 + 4$）

  取 $p = 3$（两者判别式为 $2^8$ 与 $2^{14}$）。模 $3$ 两者相同：$x^4 + 1 \equiv x^4 + 4 \equiv (x^2 + x + 2)(x^2 + 2x + 2)$，$r = 2$，可能的首一因子是二次的。对 $x^4 + 1$，$B = 1$，二次首一因子的系数不超过 $\binom2j2^j \le 4$，取 $p^k = 9 > 8$；对 $x^4 + 4$，试除成功本身就给出分解，不需要系数界。提升到模 $9$：$x^4 + 1 \equiv (x^2 + 4x - 1)(x^2 - 4x - 1)$，而 $(x^2 + 4x - 1)(x^2 - 4x - 1) = x^4 - 18x^2 + 1 \ne x^4 + 1$，试除失败，故 $x^4 + 1$ 在 ${\mathbb{Z}}[x]$ 中不可约；$x^4 + 4 \equiv (x^2 - 2x + 2)(x^2 + 2x + 2)$，试除成功，这就是 $x^4 + 4$ 在 ${\mathbb{Z}}[x]$ 中的分解。

步骤 (iv) 在最坏情形下要检查 $2^{r-1}$ 个子集。$x^4 - 10x^2 + 1$（$\sqrt2 + \sqrt3$ 的极小多项式）在 ${\mathbb{Q}}$ 上不可约，但其 Galois 群 $({\mathbb{Z}}/2)^2$ 不含 $4$-轮换，故模每个不整除判别式 $2^{14}\cdot3^2$ 的素数都至少有两个不可约因子（模 $2$、$3$ 时它分别是 $(x + 1)^4$ 与 $(x^2 + 1)^2$）；对 $m$ 个互异素数的平方根之和的极小多项式（次数 $2^m$，Galois 群 $({\mathbb{Z}}/2)^m$），模每个不整除判别式的素数 $p$ 都至少有 $2^{m-1}$ 个因子，重组的代价关于次数是指数的。

**LLL 多项式时间分解算法。**为了消除步骤 (iv) 的指数重组瓶颈，Lenstra–Lenstra–Lovász 利用格基约化（卷五·第 20 章）将因子重组转化为低维格中的短向量搜索。对 $u = \sum_j u_j x^j \in {\mathbb{Z}}[x]$，记其 Euclid 范数 $\|u\|_2 \coloneqq \bigl(\sum_j u_j^2\bigr)^{1/2}$。由 Landau–Mignotte 不等式，若 $g \in {\mathbb{Z}}[x]$ 整除 $f \in {\mathbb{Z}}[x]$ 且 $\deg g = s$，则 $\|g\|_2 \le 2^s \|f\|_2$。

> [!IMPORTANT] 定理 19.51（${\mathbb{Z}}[x]$ 上的 LLL 多项式时间分解）
> 设 $f \in {\mathbb{Z}}[x]$ 为 $n$ 次本原无平方多项式（$n \ge 2$），首项系数为 $a_n > 0$，素数 $p \nmid a_n\operatorname{disc}(f)$。设 $\bar h \in {\mathbb{F}}_p[x]$ 为 $\bar f$ 的一个 $d$ 次首一不可约因子（$d < n$），$h_k \in {\mathbb{Z}}[x]$ 是其按定理 19.49 提升至模 $p^k$ 的首一因子（$h_k \mid f \pmod{p^k}$），其中 $k$ 取使
>
> $$
> p^{kd} > 2^{5n^2/2}\|f\|_2^{2n}
> $$
>
>   成立的最小正整数。对每个试探次数 $m \in \{d, d + 1, \dots, n - 1\}$，在 ${\mathbb{Z}}[x]_{\le m} \cong {\mathbb{Z}}^{m+1}$ 中定义满秩格
>
> $$
> L_m \coloneqq \{u \in {\mathbb{Z}}[x] : \deg u \le m,\ h_k \mid u \pmod{p^k}\},
> $$
>
>   其一组显式 ${\mathbb{Z}}$-基为 $\{p^k, p^k x, \dots, p^k x^{d-1}, h_k, xh_k, \dots, x^{m-d}h_k\}$。按 $m = d, d + 1, \dots, n - 1$ 递增对 $L_m$ 运行 LLL 格基约化并取首基向量 $b_1$：
>
> 1. 若存在首次使 $(2^n\|f\|_2)^m \|b_1\|_2^n < p^{kd}$ 成立的 $m$，则 $b_1$ 的本原部分 $\pm g_0$ 恰是 $f$ 在 ${\mathbb{Z}}[x]$ 中满足 $\bar h \mid \bar g_0$ 的唯一本原不可约因子，且 $\deg g_0 = m$；
> 2. 若对一切 $m < n$ 上述不等式皆不成立，则 $f$ 在 ${\mathbb{Z}}[x]$ 中不可约。
>
>   反复提取不可约因子，即可在关于 $n$ 与 $\log\|f\|_2$ 的确定性多项式时间内完成 $f$ 在 ${\mathbb{Z}}[x]$ 中的完全分解。

**证明.** 因 $h_k$ 首一且次数为 $d$，每个 $u \in {\mathbb{Z}}[x]_{\le m}$ 在 ${\mathbb{Z}}[x]$ 中唯一地写为 $u = q h_k + r$（$\deg q \le m - d$，$\deg r < d$），于是 $h_k \mid u \pmod{p^k}$ 当且仅当 $p^k \mid r$，这证明给定集合确为 $L_m$ 的 ${\mathbb{Z}}$-基。

  因 $\bar f$ 无平方因子，$f$ 在 ${\mathbb{Z}}[x]$ 中恰有一个本原不可约因子 $g_0$ 满足 $\bar h \mid \bar g_0$；由 Hensel 提升的唯一性有 $h_k \mid g_0 \pmod{p^k}$。记 $s = \deg g_0 \in [d, n]$，由 Landau–Mignotte 界得 $\|g_0\|_2 \le 2^s \|f\|_2 \le 2^n \|f\|_2$。我们先证关键断言：对任意非零 $u \in L_m$，若 $\|g_0\|_2^m \|u\|_2^s < p^{kd}$，则必有 $g_0 \mid u$。反设 $g_0 \nmid u$，因 $g_0$ 本原不可约，故 $\gcd(g_0, u) = 1$。记 $m' = \deg u \le m$，由引理 19.25(2) 知结式 $\operatorname{Res}(g_0, u) \in {\mathbb{Z}}$ 非零。考虑 Sylvester 线性映射 $\varphi : {\mathbb{Z}}[x]_{<m'} \times {\mathbb{Z}}[x]_{<s} \to {\mathbb{Z}}[x]_{<s+m'}$，$(A, B) \mapsto A g_0 + B u$，其像在 ${\mathbb{Z}}[x]_{<s+m'}$ 中的指数等于 $|\det\varphi| = |\operatorname{Res}(g_0, u)|$。因 $s + m' \ge s \ge d$，自然商映射 $\pi : {\mathbb{Z}}[x]_{<s+m'} \to ({\mathbb{Z}}/p^k{\mathbb{Z}})[x]/(h_k)$ 是满射，且像环的阶为 $p^{kd}$；又因 $h_k$ 模 $p^k$ 同时整除 $g_0$ 与 $u$，故 $\operatorname{im}(\varphi) \subseteq \operatorname{ker}(\pi)$，从而 $p^{kd} \mid |\operatorname{Res}(g_0, u)|$。另一方面，对 Sylvester 矩阵的列应用 Hadamard 不等式（由列向量的 Gram–Schmidt 正交化即得）给出
  
$$
p^{kd} \le |\operatorname{Res}(g_0, u)| \le \|g_0\|_2^{m'} \|u\|_2^s \le \|g_0\|_2^m \|u\|_2^s,
$$

  与假设矛盾，断言得证。

  现在按 $m = d, \dots, n - 1$ 递增检验。当 $m < s$ 时，$\deg b_1 \le m < \deg g_0$，故 $g_0 \nmid b_1$；由断言与 $\|b_1\|_2 \ge 1$ 必有 $(2^n\|f\|_2)^m \|b_1\|_2^n \ge \|g_0\|_2^m \|b_1\|_2^s \ge p^{kd}$，不等式必不成立。当 $s = n$ 时对一切 $m < n$ 均落入此情形，证得 (2)。若 $s < n$，则当 $m = s$ 时 $g_0 \in L_s \setminus \{0\}$；由 $\operatorname{rank} L_s = s + 1$ 及 LLL 约化基的短向量上界（卷五·第 20 章）得 $\|b_1\|_2 \le 2^{s/2}\|g_0\|_2 \le 2^{3s/2}\|f\|_2$。于是
  
$$
\begin{aligned}
    (2^n\|f\|_2)^s \|b_1\|_2^n &\le (2^n\|f\|_2)^{n-1}\bigl(2^{3(n-1)/2}\|f\|_2\bigr)^n \\
    &= 2^{5n(n-1)/2}\|f\|_2^{2n-1} < 2^{5n^2/2}\|f\|_2^{2n} < p^{kd},
  \end{aligned}
$$

  不等式必然成立；由断言推出 $g_0 \mid b_1$。再由 $b_1 \ne 0$ 且 $\deg b_1 \le s = \deg g_0$，知 $b_1$ 是 $g_0$ 的非零整数倍，其本原部分恰为 $\pm g_0$，证得 (1)。最后，因 $|\operatorname{disc}(f)| \le n^n\|f\|_2^{2n-2}$，最小素数 $p \nmid a_n\operatorname{disc}(f)$ 满足 $p = O(n\log(n\|f\|_2))$，故在 ${\mathbb{F}}_p[x]$ 上用 Berlekamp 算法分解、Hensel 提升至 $k = O(n^2 + n\log\|f\|_2)$ 以及至多 $n$ 次 LLL 约化的总位运算数均为 $n$ 与 $\log\|f\|_2$ 的确定性多项式。 $\blacksquare$

### 19.3.5 微分域与 Risch 符号积分算法

在微积分中，许多初等函数（如 $e^{-x^2}$、$(\sin x)/x$ 与 $1/\ln x$）不存在初等原函数。第 8.1 节用微分域与 Picard–Vessiot 扩张刻画了线性微分方程的解结构（定义 8.21、定理 8.22）；将同一微分代数视角应用于不定积分方程 $y' = f$，便得到 Liouville 结构定理与 **Risch 符号积分算法**（Risch algorithm）。

> [!NOTE] 定义 19.52（初等微分扩张）
> 设 $(K, \partial)$ 为特征零的微分域，常数域 $C \coloneqq \operatorname{ker}\partial$。微分域扩张 $L/K$ 称为**初等扩张**（elementary extension），若存在有限塔 $K = K_0 \subset K_1 \subset \cdots \subset K_r = L$，使每一步 $K_i = K_{i-1}(t_i)$ 满足以下三种情形之一：
>
> 1. **对数扩张**（logarithmic）：存在 $a_i \in K_{i-1}^\times$ 使 $\partial t_i = \partial a_i / a_i$（记作 $t_i = \log a_i$）；
> 2. **指数扩张**（exponential）：存在 $a_i \in K_{i-1}$ 使 $\partial t_i = (\partial a_i)\,t_i$（记作 $t_i = \exp a_i$）；
> 3. **代数扩张**（algebraic）：$t_i$ 在 $K_{i-1}$ 上代数。

在 ${\mathbb{C}}$ 上，三角函数与反三角函数均可通过 $\exp(\pm ix)$ 与 $\log$ 纳入初等扩张。不定积分是否“能用初等函数表出”，由下面的定理给出精确的代数刻画（证明可沿扩张塔对每步的超越或代数生成元作分式分解与留数比较，此处略去一般情形的证明细节）。

> [!IMPORTANT] 定理 19.53（Liouville 初等积分定理）
> 设 $(K, \partial)$ 为特征零的微分域，常数域 $C = \operatorname{ker}\partial$ 代数闭，$f \in K$。则存在保持常数域仍为 $C$ 的初等扩张 $L/K$ 以及 $y \in L$ 使 $\partial y = f$，当且仅当存在 $v_0 \in K$、常数 $c_1, \dots, c_m \in C$ 与非零元 $u_1, \dots, u_m \in K^\times$，使得
>
> $$
> f = \partial v_0 + \sum_{i=1}^m c_i \frac{\partial u_i}{u_i}.
> $$

Liouville 定理将无穷多种可能的初等扩张塔压缩为单个有限对数和：新引入的超越元只能以常数倍对数的形式出现，不可能引入新的指数或嵌套对数。

#### 例 19.54（$\int e^{-x^2}\,dx$ 的非初等性）

  取 $K = {\mathbb{C}}(x, t)$，$\partial x = 1$，$\partial t = -2xt$（对应 $t = e^{-x^2}$，在 ${\mathbb{C}}(x)$ 上超越，且常数域为 ${\mathbb{C}}$）。设 $t$ 在初等扩张中有原函数，由定理 19.53 存在 $v_0 \in {\mathbb{C}}(x, t)$、$c_i \in {\mathbb{C}}$ 与 $u_i \in {\mathbb{C}}(x, t)^\times$ 使 $t = \partial v_0 + \sum_i c_i\,\partial u_i / u_i$。将每个 $u_i$ 在 ${\mathbb{C}}(x)[t]$ 中分解为 $t$ 的幂与首一不可约多项式 $p_j(t) \ne t$ 之积，因 $\partial t / t = -2x \in {\mathbb{C}}(x)$ 且 $\partial p_j$ 在 $t$ 中的次数不超过 $\deg_t p_j$，故 $\sum_i c_i\,\partial u_i / u_i$ 对 $t$ 作部分分式展开时，多项式部分仅含 $t^0$ 项，且在任何 $p_j \ne t$ 处极点阶数至多为 $1$。若 $v_0$ 在某个 $p_j \ne t$ 处有 $r \ge 1$ 阶极点，因 $p_j \nmid \partial p_j$（否则 $p_j/t^{\deg p_j}$ 导数为零，迫使 $p_j$ 为 $t$ 的幂），$\partial v_0$ 在 $p_j$ 处产生 $r + 1 \ge 2$ 阶极点，无法与其余项抵消。故 $v_0 \in {\mathbb{C}}(x)[t, t^{-1}]$；写 $v_0 = \sum_k a_k(x)t^k$（$a_k \in {\mathbb{C}}(x)$），比较 $t^1$ 的系数得
  
$$
a_1'(x) - 2x\,a_1(x) = 1.
$$

  若 $a_1 \in {\mathbb{C}}(x)$ 有有限极点 $x_0$（阶为 $r \ge 1$），则 $a_1'$ 在 $x_0$ 处有 $r + 1$ 阶极点，与 $-2x a_1$ 的阶 $\le r$ 矛盾；故 $a_1 \in {\mathbb{C}}[x]$。但此时 $\deg(-2x a_1) = \deg a_1 + 1 > \deg a_1'$，左端次数至少为 $1$，不可能等于 $1$。因此 $\int e^{-x^2}\,dx$ 不是初等函数。

**Risch 算法框架。**对于由有理函数 $C(x)$ 出发、逐步添加超越对数或指数生成元构成的纯超越初等塔 $K_0 = C(x) \subset K_1 \subset \cdots \subset K_r$（要求每步不引入新常数），Risch 算法按扩张层数递归判定 $f \in K_r$ 是否存在初等原函数，并在存在时将其显式求出：

- **基底层 $K_0 = C(x)$（Hermite 约化与 Rothstein–Trager 算法）**：对有理函数 $f = p/q \in C(x)$，先经无平方分解（命题 19.44）与扩展 Euclid 算法作**Hermite 约化**（Hermite reduction），仅在基域运算下将 $f$ 写为 $f = \partial v_0 + g/h$，其中 $h \in C[x]$ 无平方因子且 $\deg g < \deg h$；随后构造结式 $R(z) \coloneqq \operatorname{Res}_x(h, g - z h') \in C[z]$，其互异根 $c_1, \dots, c_m \in C$ 恰为全部对数留数，且对应自变量为 $u_i = \gcd(h, g - c_i h')$（无需完全分解 $h$）。
- **对数步 $K = K_0(t)$（$\partial t = \partial a / a$）**：将 $f \in K_0(t)$ 分解为多项式部分与真分式部分。真分式部分同样以 Hermite 约化与 Rothstein–Trager 结式处理，并检验所有留数是否属于常数域 $C$；多项式部分 $\sum_{j=0}^N f_j t^j$ 按 $j$ 降幂递归，每一步归结为低层域 $K_0$ 中的积分问题。
- **指数步 $K = K_0(t)$（$\partial t = (\partial a)\,t$）**：将 $f \in K_0(t)$ 分解为 Laurent 多项式部分 $\sum_{k} f_k t^k \in K_0[t, t^{-1}]$ 与不含 $t = 0$ 极点的真分式部分；后者仍由 Hermite 约化与结式处理，$k = 0$ 项下放至 $K_0$ 积分，而每个 $k \ne 0$ 项则归结为在低层域 $K_0$ 中求解 **Risch 微分方程**（Risch differential equation）
  
$$
\partial y + (k\,\partial a)\,y = f_k \qquad (y \in K_0),
$$

  正如例 19.54 中的 $a_1' - 2x a_1 = 1$。该方程同样沿塔递归求解，无解即证原积分非初等。

> **注 19.55（常数零判定与代数情形的边界）**：
  在纯超越初等扩张塔上，Risch 算法的每一步都归结为多项式最大公因式、结式与线性方程组求解，前提是能判定常数表达式是否为零（**常数问题**，与 Richardson 不可判定定理及超越数论中的 Schanuel 猜想相连）。当被积函数涉及代数扩张（如椭圆积分 $\int dx/\sqrt{x^3 + ax + b}$）时，对数项的留数条件转化为代数曲线 Jacobian 中的挠点判定问题（第 12–13 章、第 18 章），构成了符号积分与算术代数几何的深刻交汇。

## 19.4 代码镜像：Buchberger 算法与 Cantor–Zassenhaus 分解

### 19.4.1 手写 Buchberger 算法与 `sympy.groebner` 对照

——

#### 数值与代码镜像：Python / SymPy：字典表示的 Buchberger 算法

多项式表示为字典“指数元组 $\mapsto$ 有理系数”，单项式序取 `sympy.polys.orderings.lex`。`rem` 实现定理 19.4 的除法（每步取第一个可除的除式），`spoly` 即定义 19.16，`buchberger` 按定理 19.20 逐对约化 S-多项式，并按乘积判据跳过首单项式互素的对（由判据 (3)，这不影响结论），最后按定理 19.22 证明中的步骤极小化、约化、首一化，再与 `sympy.groebner` 的输出（首一化后）作为集合比较。两个测试分别是扭三次曲线 $(t, t^2, t^3)$ 的隐式化（lex，$t > x > y > z$）与例 19.28 的方程组。

```python
from fractions import Fraction as Fr
from itertools import combinations
from sympy import symbols, groebner, Poly, QQ, Rational, prod
from sympy.polys.orderings import lex

def D(e, gens):  # 表达式转为字典: 指数元组到有理系数
    return {m: Fr(int(c.p), int(c.q)) for m, c in Poly(e, *gens, domain=QQ).terms()}
def E(f, gens):  # 字典转回表达式
    return sum(Rational(c.numerator, c.denominator) * prod(v**k for v, k in zip(gens, m))
               for m, c in f.items())
def lt(f): m = max(f, key=lex); return m, f[m]
def dv(a, b): return all(i <= j for i, j in zip(a, b))
def sub(a, b): return tuple(i - j for i, j in zip(a, b))
def axpy(f, c, m, g):  # 计算 f 减去 c 倍单项式 m 与 g 之积
    h = dict(f)
    for mg, cg in g.items():
        k = tuple(i + j for i, j in zip(m, mg)); h[k] = h.get(k, 0) - c * cg
        if h[k] == 0: del h[k]
    return h
def rem(f, G):  # 多元带余除法的余式
    p, r = dict(f), {}
    while p:
        m, c = lt(p)
        g = next((g for g in G if dv(lt(g)[0], m)), None)
        if g is None: r[m] = p.pop(m)
        else: p = axpy(p, c / lt(g)[1], sub(m, lt(g)[0]), g)
    return r
def spoly(f, g):
    (a, ca), (b, cb) = lt(f), lt(g); l = tuple(map(max, a, b))
    return axpy(axpy({}, -1 / ca, sub(l, a), f), 1 / cb, sub(l, b), g)
def buchberger(F):
    G, cnt = list(F), [0, 0, 0]  # 处理的对数, 乘积判据跳过数, 非零余式数
    pairs = list(combinations(range(len(G)), 2))
    while pairs:
        i, j = pairs.pop(); cnt[0] += 1
        if all(min(u, v) == 0 for u, v in zip(lt(G[i])[0], lt(G[j])[0])):
            cnt[1] += 1; continue
        r = rem(spoly(G[i], G[j]), G)
        if r: cnt[2] += 1; pairs += [(k, len(G)) for k in range(len(G))]; G.append(r)
    M = []
    for g in sorted(G, key=lambda g: lt(g)[0]):  # 极小化
        if not any(dv(lt(h)[0], lt(g)[0]) for h in M): M.append(g)
    R = [rem(g, M[:i] + M[i + 1:]) for i, g in enumerate(M)]  # 约化并首一化
    return [{m: c / lt(r)[1] for m, c in r.items()} for r in R], cnt

def run(name, F, gens):
    G, cnt = buchberger([D(f, gens) for f in F])
    ref = [D(e, gens) for e in groebner(F, *gens, order='lex').exprs]
    ref = {frozenset((m, c / lt(d)[1]) for m, c in d.items()) for d in ref}
    print(name, [E(g, gens) for g in G])
    print("  pairs, skipped, nonzero:", cnt, " same as sympy:",
          {frozenset(g.items()) for g in G} == ref)
    return G

t, x, y, z = symbols('t x y z')
G = run("twisted cubic", [x - t, y - t**2, z - t**3], (t, x, y, z))
print("  I cap k[x,y,z]:", [E(g, (t, x, y, z)) for g in G if all(m[0] == 0 for m in g)])
G = run("system", [x**2 + y**2 + z**2 - 4, x**2 + 2*y**2 - 5, x*z - 1], (x, y, z))
print("  roots of", E(G[0], (x, y, z)), ":", Poly(E(G[0], (x, y, z)), z).nroots(n=6))
```

  **运行结果**：第一行输出扭三次曲线理想的约化 Gröbner 基 `[y**3 - z**2, x*z - y**2, x*y - z, x**2 - y, t - x]`，第二行为 `pairs, skipped, nonzero: [66, 39, 9]` 与 `same as sympy: True`：共处理 $66$ 个对，其中 $39$ 个因首单项式互素被跳过，其余 $27$ 个中有 $9$ 个余式非零，基一度增至 $12$ 个元素，极小化与约化后剩 $5$ 个，与 `sympy.groebner` 的结果一致。第三行列出不含 $t$ 的四个元素 `[y**3 - z**2, x*z - y**2, x*y - z, x**2 - y]`，由消元定理它们是 $I \cap k[x, y, z]$ 的 Gröbner 基，与例 19.19 的手算相同。第二个测试输出 `[z**4 - 3*z**2/2 + 1/2, y**2 - z**2 - 1, x + 2*z**3 - 3*z]` 与计数 `[21, 11, 4]`，同样与 SymPy 一致，即例 19.28 中的三角形方程组；最后一行给出 $z$ 的四个根 `[-1.00000, -0.707107, 0.707107, 1.00000]`，即 $\pm1$ 与 $\pm1/\sqrt2$。

——

### 19.4.2 Cantor–Zassenhaus 等次分解

——

#### 数值与代码镜像：Python / SymPy：${\mathbb{F}}_5$ 上的不同次分解与随机等次分解

取 $f = (x^{12} - 1)\Phi_{31}(x) \in {\mathbb{F}}_5[x]$，$\deg f = 42$。由第 7.3 节，$\Phi_m$ 模 $5$ 的不可约因子次数为 $5$ 在 $({\mathbb{Z}}/m)^\times$ 中的阶，故预期 $f$ 有 $4$ 个一次因子（来自 $\Phi_1, \Phi_2, \Phi_4$）、$4$ 个二次因子（来自 $\Phi_3, \Phi_6, \Phi_{12}$）与 $10$ 个三次因子（来自 $\Phi_{31}$，$5^3 \equiv 1 \pmod{31}$）。`ddf` 实现命题 19.45，`cz_try` 是定理 19.48 中的一次随机尝试，`edf` 对两个真因子递归。最后对 $x^4 + x^2 + 1 = \Phi_3\Phi_6$（${\mathbb{F}}_5$ 上两个二次不可约因子之积）作 $4000$ 次独立尝试，比较失败频率与定理中的精确概率。

```python
import random
from sympy import symbols, Poly, cyclotomic_poly

x = symbols('x')
p = 5
def P(e): return Poly(e, x, modulus=p)

def powmod(a, e, f):  # 反复平方计算 a 的 e 次幂模 f
    r, a = P(1), a.rem(f)
    while e:
        if e & 1: r = (r * a).rem(f)
        a, e = (a * a).rem(f), e >> 1
    return r

def ddf(f):  # 不同次分解: d 对应 f 的全部 d 次不可约因子之积
    out, h, d = {}, P(x), 0
    while f.degree() >= 2 * (d + 1):
        d += 1
        h = powmod(h, p, f)  # 此时 h 为 x 的 p 的 d 次幂模 f
        g = f.gcd(h - P(x))
        if g.degree() > 0:
            out[d], f = g, f.quo(g)
            h = h.rem(f)
    if f.degree() > 0: out[f.degree()] = f
    return out

def cz_try(f, d, rng):  # 一次随机分裂: 成功返回真因子, 失败返回 None
    n = f.degree()
    a = Poly([rng.randrange(p) for _ in range(n)], x, modulus=p)
    for g in (f.gcd(a), f.gcd(powmod(a, (p**d - 1) // 2, f) - P(1))):
        if 0 < g.degree() < n: return g
    return None

def edf(f, d, rng, log):  # 等次分解, log 记录尝试次数
    if f.degree() == d: return [f.monic()]
    while True:
        log[0] += 1
        g = cz_try(f, d, rng)
        if g is not None:
            return edf(g.monic(), d, rng, log) + edf(f.quo(g).monic(), d, rng, log)

rng = random.Random(2026)
f = P((x**12 - 1) * cyclotomic_poly(31, x))
print("deg f =", f.degree(), "squarefree:", f.gcd(f.diff(x)).degree() == 0)
mine = []
for d, g in ddf(f).items():
    log = [0]
    fac = edf(g, d, rng, log)
    print(f"  d={d}: deg g_d = {g.degree()}, factors = {len(fac)}, trials = {log[0]}")
    mine += fac
ref = [g.monic() for g, e in f.factor_list()[1]]
print("matches sympy factor_list:", sorted(map(str, mine)) == sorted(map(str, ref)))

g2, N = P(x**4 + x**2 + 1), 4000  # 两个二次不可约因子之积
fails = sum(cz_try(g2, 2, rng) is None for _ in range(N))
print(f"r=2, q^d=25: failure rate {fails / N:.4f}, exact {1 / 25**2 + (24 / 25)**2 / 2:.4f}")
```

  **运行结果**：第一行为 `deg f = 42 squarefree: True`。不同次分解给出三行：`d=1: deg g_d = 4, factors = 4, trials = 5`，`d=2: deg g_d = 8, factors = 4, trials = 3`，`d=3: deg g_d = 30, factors = 10, trials = 9`，因子个数与上面由分圆多项式得出的预期一致。把 $r$ 个因子完全分开恰需 $r - 1$ 次成功的分裂，故 $d = 2, 3$ 时每次尝试都成功，$d = 1$ 时有 $2$ 次失败，这与定理 19.48 相容：$q^d = 5$、$r = 2$ 时单次失败概率为 $5^{-2} + \frac12(\frac45)^2 = 0.36$，$r$ 更大时失败概率更小。下一行 `matches sympy factor_list: True` 表明得到的 $18$ 个首一因子与 SymPy 的完全分解相同。最后一行 `failure rate 0.4632, exact 0.4624`：$4000$ 次尝试的失败频率与定理 19.48 的精确值 $25^{-2} + \frac12(\frac{24}{25})^2 = 0.4624$ 相差约 $0.0008$，在一个标准差（约 $0.008$）之内，且低于上界 $2^{1-r} = 0.5$。

——

> [!NOTE] 分类账本与跨章联系：计算代数
> - **理想的完全不变量**。取定单项式序，理想 $I \subseteq k[x_1, \dots, x_n]$ 由其约化 Gröbner 基完全确定（定理 19.22）；$I = J$、$I \subseteq J$、$f \in I$ 都化为正规形计算。标准单项式给出 $S/I$ 的基与 Hilbert 函数，从而给出维数与次数（第 9.3 节）；零维时，交换矩阵族 $(m_{x_1}, \dots, m_{x_n})$ 的联合特征值就是 $V(I)$ 的点（命题 19.29）。$n = 1$ 时不变量是首一的 $\gcd$，线性情形是简化行阶梯形。
> - **实半代数集**。适配于 $\mathcal F$ 的柱形代数分解把 ${\mathbb{R}}^n$ 按 $\mathcal F$ 的符号条件分类；Tarski–Seidenberg 定理即量词消去，它支撑第 8.3 节的转移原理与 Hilbert 第 17 问题，二次方程的消去实例见卷五·第 10 章，平方和证书的半定规划方法见卷六·第 11 章。
> - **数域与整数格**。次数与判别式不是数域的完全不变量（例 19.43）。素数 $p$ 的分解型由 ${\mathbb{F}}_p$-代数 ${\mathcal{O}}_K/p{\mathcal{O}}_K$ 决定；$p \nmid [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$ 时由 $f \bmod p$ 读出（第 11.2 节），否则由 Dedekind 判据、Round 2 与行 Hermite 标准形（定理 19.40）求 $p$-极大序与规范整基。
> - **多项式分解与符号积分**。有限域上无平方多项式的不可约因子个数等于 Berlekamp 子代数的维数 $n - \operatorname{rank}(Q - I)$，不同次分解对应 Frobenius 轮换型（第 7.3、8.1 节）；经 Hensel 提升后，LLL 格基约化将 ${\mathbb{Z}}[x]$ 上的因子重组化为多项式时间算法（定理 19.51）。微分域上，Liouville 定理与 Risch 算法（定理 19.53）延续第 8.1 节的 Picard–Vessiot 框架，将初等函数的不定积分归结为有理函数约化、结式与 Risch 微分方程。
> - **跨卷接口**。结式与 Bézout 计数见第 12 章；有限域变换、求值码与格基约化分别见卷五·第 17、18、20 章；乘法矩阵的数值特征值计算见卷六·第 2 章。

## 本章习题

1. **19.1** **[基础]**
    在 $k[x, y]$ 中取 lex（$x > y$），$f = x^2y + xy^2 + y^2$，$f_1 = xy - 1$，$f_2 = y^2 - 1$。(a) 分别按 $(f_1, f_2)$ 与 $(f_2, f_1)$ 的次序作带余除法，写出商与余式，验证两个余式不同。(b) 用 Buchberger 判据说明 $\{f_1, f_2\}$ 不是 Gröbner 基，并求 $(f_1, f_2)$ 的约化 Gröbner 基。(c) 判定 $f$ 是否属于 $(f_1, f_2)$，并验证 (a) 中两个余式关于约化 Gröbner 基的正规形相同。
2. **19.2** **[基础]**
    设 $f = x^5 + x^4 + 1 \in {\mathbb{F}}_2[x]$。(a) 验证 $\gcd(f, f') = 1$。(b) 按命题 19.45 求 $D_1, D_2$，并说明余下的因子不可约。(c) 写出 Berlekamp 矩阵 $Q$，求 Berlekamp 子代数 $B$ 的维数与一个非常数元素 $h$，由 $\gcd(f, h)$ 与 $\gcd(f, h + 1)$ 得到 $f$ 的分解，并与 (b) 对照。
3. **19.3** **[进阶]**
    设 $I = (x^2 + y^2 - 5,\ xy - 2) \subseteq {\mathbb{C}}[x, y]$。(a) 证明在 grevlex（$x > y$）下 $\{x^2 + y^2 - 5,\ xy - 2,\ y^3 + 2x - 5y\}$ 是 $I$ 的约化 Gröbner 基，并列出标准单项式。(b) 在标准单项式基下写出乘法矩阵 $m_x$ 与 $m_y$，验证二者交换并求其特征值。(c) 由命题 19.29 与公共特征向量求出 $V(I)$ 的全部点，再用 lex（$x > y$）Gröbner 基 $\{2x + y^3 - 5y,\ y^4 - 5y^2 + 4\}$ 核对。
4. **19.4** **[进阶]**
    设 $\alpha = \sqrt[3]{2}$，$K = {\mathbb{Q}}(\alpha)$，$f = x^3 - 2$。(a) 计算 $\operatorname{disc}(f)$，用 Dedekind 判据证明 ${\mathbb{Z}}[\alpha]$ 是 $2$-极大与 $3$-极大的，从而 ${\mathcal{O}}_K = {\mathbb{Z}}[\alpha]$，$d_K = -108$。(b) 用友矩阵证明 $\operatorname{N}_{K/{\mathbb{Q}}}(a + b\alpha + c\alpha^2) = a^3 + 2b^3 + 4c^3 - 6abc$；由此说明 $(1 + \alpha)$ 是范数为 $3$ 的素理想，且 $3{\mathcal{O}}_K = (1 + \alpha)^3$。(c) 求 $2$、$5$、$31$ 在 ${\mathcal{O}}_K$ 中的素理想分解。
5. **19.5** **[挑战]**
    （乘积判据）设 $f, g \in S$ 非零，$\operatorname{LC}(f) = \operatorname{LC}(g) = 1$，且 $\operatorname{LM}(f)$ 与 $\operatorname{LM}(g)$ 互素。(a) 记 $f = \operatorname{LM}(f) + f'$，$g = \operatorname{LM}(g) + g'$。证明 $S(f, g) = f'g - g'f$，且当 $f', g'$ 都非零时 $f'g$ 与 $g'f$ 的多重次数不同；由此 $S(f, g)$ 关于 $\{f, g\}$ 有标准表示。(b) 设 $f_1, \dots, f_n \in k[x_1, \dots, x_n]$ 关于某个单项式序满足 $\operatorname{LM}(f_i) = x_i^{d_i}$，$d_i \ge 1$。证明 $\{f_1, \dots, f_n\}$ 是 $I = (f_1, \dots, f_n)$ 的 Gröbner 基，且 $\dim_kS/I = d_1\cdots d_n$。(c) 设 $k$ 代数闭，在 (b) 的条件下证明 $V(I)$ 至多有 $d_1\cdots d_n$ 个点。（提示：$V(I)$ 中互异的点给出 $S/I$ 上线性无关的赋值泛函。）
6. **19.6** **[编程]**
    用 SymPy 实现 Zassenhaus 方法：对首一无平方因子的 $f \in {\mathbb{Z}}[x]$，选取奇素数 $p \nmid \operatorname{disc}(f)$，在 ${\mathbb{F}}_p$ 上分解 $\bar f$（可调用第 19.4 节的不同次分解与等次分解），按定理 19.49 把因子提升到模 $p^k$，使 $p^k$ 大于正文系数界的两倍，再对因子子集重组试除。(a) 对 $x^4 + 1$ 与 $x^4 + 4$ 取 $p = 3$，复现例 19.50。(b) 对 $(x^3 + x + 1)(x^3 - x + 1)(x^2 + 3)$ 与 $x^4 - 10x^2 + 1$ 运行，并与 `sympy.factor_list` 对照。(c) 对 $x^4 - 10x^2 + 1$ 统计每个素数 $p < 200$（$p \nmid \operatorname{disc}$）下模 $p$ 的不可约因子个数，说明重组步骤为何不能省略。
