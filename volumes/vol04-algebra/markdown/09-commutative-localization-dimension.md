# 第 9 章 交换代数核心：局部化、准素分解与维数理论

> [!TIP] 从素因子分解到簇的维数
> 整数的算术依赖三件事：可以只看一个素数 $p$（把与 $p$ 互素的整数都视为可逆）；每个整数唯一地分解为素数幂之积；素理想链至多只有 $0 \subsetneq (p)$ 一层，即 ${\mathbb{Z}}$ 是一维的。本章把这三件事推广到一般交换环。**局部化**把“只看一个素理想附近”变成环的构造；**准素分解**把素因子分解推广为理想的有限交分解，并确定其中与分解方式无关的部分；**Krull 维数**以素理想链的长度度量环的大小，它在域上有限生成的整环上等于分式域的超越次数，在 Noether 局部环上等于 Hilbert–Samuel 多项式的次数。贯穿三部分的工具是 Nakayama 引理、Noether 条件与整扩张。
>
>   三大试水宇宙中，同一组概念的形态如下。
>
> - **算术**：${\mathbb{Z}}_{(p)}$ 只保留素数 $p$ 的信息；$(n) = \bigcap_i (p_i^{e_i})$ 是准素分解；$\dim {\mathbb{Z}} = 1$；${\mathbb{Z}}$ 在 ${\mathbb{Q}}(\sqrt d)$ 中的整闭包是二次整数环。
> - **几何**：$k[x_1, \dots, x_n]$ 在点 $a$ 处的局部化描述 $a$ 的任意小邻域；$(x^2, xy) = (x) \cap (x^2, y)$ 描述“直线 $x = 0$ 加上原点处的嵌入点”；$\dim k[x_1, \dots, x_n] = n$ 是独立参数的个数。
> - **非交换线性**：方阵 $T \in M_n(k)$ 生成的交换子代数 $k[T] \cong k[t]/(m_T)$ 是零维环。若 $m_T = \prod_i (t - \lambda_i)^{e_i}$，则 $(m_T)$ 的准素分解经中国剩余定理把 $k[T]$ 分解为局部环之积，对应 $k^n$ 的广义特征子空间分解；Cayley–Hamilton 定理说明 $T$ 在 $k$ 上是整的，它是本章行列式技巧的原型。

本章中“环”指交换含幺环，环同态保幺。$\operatorname{Jac}(A)$ 表示 $A$ 的 Jacobson 根，即全体极大理想之交（见第 4.1 节）；$\ell_A(M)$ 表示 $A$-模 $M$ 的长度；对理想 $I$ 与 $a \in A$ 记 $(I : a) = \{x \in A \mid xa \in I\}$，$\sqrt I$ 为 $I$ 的根；满足 $\sqrt 0 = 0$、即不含非零幂零元的环称为**约化环**（reduced ring），本卷统一以“约化”对译 reduced，而将“不可约”与“既约”保留用于 irreducible。

## 9.1 局部化、Nakayama 引理与准素分解

### 9.1.1 局部化：构造、泛性质与正合性

> [!NOTE] 定义 9.1（乘法子集与局部化）
> 子集 $S \subseteq A$ 称为**乘法子集**（multiplicative subset），若 $1 \in S$ 且 $S$ 对乘法封闭。在 $A \times S$ 上规定 $(a, s) \sim (b, t)$ 当且仅当存在 $u \in S$ 使 $u(at - bs) = 0$，等价类记为 $a/s$。集合 $S^{-1}A$ 配以
>
> $$
> \frac as + \frac bt = \frac{at + bs}{st}, \qquad \frac as \cdot \frac bt = \frac{ab}{st}
> $$
>
>   成为环，称为 $A$ 关于 $S$ 的**局部化**（localization），并有典范同态 $\iota \colon A \to S^{-1}A$，$a \mapsto a/1$。对 $A$-模 $M$，在 $M \times S$ 上以“$(m, s) \sim (n, t)$ 当且仅当存在 $u \in S$ 使 $u(tm - sn) = 0$”规定等价关系，同样得到 $S^{-1}A$-模 $S^{-1}M$。常用记号：$f \in A$ 而 $S = \{1, f, f^2, \dots\}$ 时记 $A_f$、$M_f$；${\mathfrak{p}}$ 为素理想而 $S = A \setminus {\mathfrak{p}}$ 时记 $A_{\mathfrak{p}}$、$M_{\mathfrak{p}}$，并令 $\kappa({\mathfrak{p}}) = A_{\mathfrak{p}}/{\mathfrak{p}} A_{\mathfrak{p}}$。

传递性的验证说明了因子 $u$ 的作用：若 $u(at - bs) = 0$ 且 $v(br - ct) = 0$，则

$$
tuv(ar - cs) = vr \cdot u(at - bs) + us \cdot v(br - ct) = 0,
$$

而 $tuv \in S$。当 $S$ 含零因子时，不带 $u$ 的关系一般不传递。由定义，$a/1 = 0$ 当且仅当存在 $u \in S$ 使 $ua = 0$，所以 $\iota$ 是单射当且仅当 $S$ 不含零因子，$S^{-1}A = 0$ 当且仅当 $0 \in S$。例如在 $A = k[x,y]/(xy)$ 中取 $S = \{x^n\}$，由 $x \cdot y = 0$ 得 $y/1 = 0$：函数 $y$ 在开集 $\{x \neq 0\}$ 上恒为零。

> [!IMPORTANT] 命题 9.2（泛性质）
> 设 $\varphi \colon A \to B$ 为环同态且 $\varphi(S) \subseteq B^\times$。则存在唯一的环同态 $\psi \colon S^{-1}A \to B$ 使 $\psi \circ \iota = \varphi$，且 $\psi(a/s) = \varphi(a)\varphi(s)^{-1}$：
>
> ```mermaid
flowchart LR
    n0_0["A"]
    n0_1["S^-1A"]
    n1_1["B"]
    n0_0 -->|"ι"| n0_1
    n0_0 -->|"φ"| n1_1
    n0_1 -.->|"ψ"| n1_1
```

**证明.** 唯一性：$\psi(1/s)\varphi(s) = \psi(1/s)\psi(s/1) = 1$，故 $\psi(1/s) = \varphi(s)^{-1}$，从而 $\psi(a/s) = \varphi(a)\varphi(s)^{-1}$。存在性：若 $u(at - bs) = 0$，则 $\varphi(u)\bigl(\varphi(a)\varphi(t) - \varphi(b)\varphi(s)\bigr) = 0$，而 $\varphi(u)$ 可逆，故 $\varphi(a)\varphi(s)^{-1} = \varphi(b)\varphi(t)^{-1}$，$\psi$ 良定义；保持加法与乘法可直接验证。 $\blacksquare$

用范畴语言说，$\iota$ 是“$A$ 上使 $S$ 中元素都可逆的代数”所成范畴的始对象。在模的层次上，$S^{-1}A$-模恰是 $S$ 中每个元素都作用为自同构的 $A$-模，而 $M \mapsto S^{-1}M$ 是这一全子范畴的包含函子的左伴随（见卷一·第 6 章）。

> [!IMPORTANT] 命题 9.3（局部化的正合性）
> (1) $S^{-1}M \cong S^{-1}A \otimes_A M$，对应为 $m/s \leftrightarrow (1/s) \otimes m$。
>
>   (2) 若 $M' \xrightarrow{f} M \xrightarrow{g} M''$ 在 $M$ 处正合，则 $S^{-1}M' \to S^{-1}M \to S^{-1}M''$ 在 $S^{-1}M$ 处正合。于是 $S^{-1}A$ 是平坦 $A$-模（见第 5.2 节），局部化与核、像、商以及子模的有限和、有限交交换。

**证明.** (2) 由 $gf = 0$ 得 $(S^{-1}g)(S^{-1}f) = 0$。反之设 $g(m)/s = 0$，则有 $u \in S$ 使 $g(um) = ug(m) = 0$，故 $um = f(m')$，于是 $m/s = f(m')/(us)$ 属于 $S^{-1}f$ 的像。

  (1) 映射 $(a/s, m) \mapsto am/s$ 良定义且双线性，诱导 $\alpha \colon S^{-1}A \otimes_A M \to S^{-1}M$。反向令 $\beta(m/s) = (1/s) \otimes m$；若 $u(tm - sn) = 0$，则
  
$$
\frac1s \otimes m = \frac{1}{uts} \otimes utm = \frac{1}{uts} \otimes usn = \frac1t \otimes n,
$$

  故 $\beta$ 良定义，且 $\alpha, \beta$ 在生成元上互逆。有限交的情形由 $N_1 \cap N_2 = \operatorname{ker}(M \to M/N_1 \oplus M/N_2)$ 与 (2) 得到。 $\blacksquare$

> [!IMPORTANT] 命题 9.4（局部化的素理想与局部环）
> (1) ${\mathfrak{p}} \mapsto S^{-1}{\mathfrak{p}}$ 与 ${\mathfrak{P}} \mapsto \iota^{-1}({\mathfrak{P}})$ 是 $A$ 中与 $S$ 不交的素理想之集与 $S^{-1}A$ 的素理想之集之间互逆的保序双射。
>
>   (2) $A_{\mathfrak{p}}$ 是**局部环**（local ring，即只有一个极大理想），其极大理想为 ${\mathfrak{p}} A_{\mathfrak{p}}$，剩余域 $\kappa({\mathfrak{p}}) \cong \operatorname{Frac}(A/{\mathfrak{p}})$；$A_{\mathfrak{p}}$ 的素理想对应于 $A$ 中含于 ${\mathfrak{p}}$ 的素理想。

**证明.** (1) 设 ${\mathfrak{p}} \cap S = \emptyset$，则 $S^{-1}{\mathfrak{p}} = \{a/s \mid a \in {\mathfrak{p}}, s \in S\}$。若 $a/1 = b/s$ 且 $b \in {\mathfrak{p}}$，则 $u(as - b) = 0$，$us \cdot a \in {\mathfrak{p}}$ 而 $us \notin {\mathfrak{p}}$，故 $a \in {\mathfrak{p}}$；这说明 $\iota^{-1}(S^{-1}{\mathfrak{p}}) = {\mathfrak{p}}$，特别地 $S^{-1}{\mathfrak{p}}$ 是真理想。若 $(a/s)(b/t) = c/r$ 且 $c \in {\mathfrak{p}}$，则 $v(abr - cst) = 0$，$vr \cdot ab \in {\mathfrak{p}}$，故 $a \in {\mathfrak{p}}$ 或 $b \in {\mathfrak{p}}$，$S^{-1}{\mathfrak{p}}$ 是素理想。反之，素理想 ${\mathfrak{P}}$ 的原像 $\iota^{-1}({\mathfrak{P}})$ 是素理想，且与 $S$ 不交（$S$ 的像可逆）；由 $a/s \in {\mathfrak{P}} \iff a/1 \in {\mathfrak{P}}$ 得 $S^{-1}\iota^{-1}({\mathfrak{P}}) = {\mathfrak{P}}$。

  (2) $a \notin {\mathfrak{p}}$ 时 $a/s$ 有逆 $s/a$，故 $A_{\mathfrak{p}} \setminus {\mathfrak{p}} A_{\mathfrak{p}}$ 由单位组成，$A_{\mathfrak{p}}$ 是局部环。由正合性，$A_{\mathfrak{p}}/{\mathfrak{p}} A_{\mathfrak{p}} \cong (A/{\mathfrak{p}})_{\mathfrak{p}}$，后者是整环 $A/{\mathfrak{p}}$ 在其全体非零元处的局部化，即 $\operatorname{Frac}(A/{\mathfrak{p}})$。 $\blacksquare$

> [!IMPORTANT] 命题 9.5（局部性质）
> 对 $A$-模 $M$，下列条件等价：$M = 0$；对一切素理想 ${\mathfrak{p}}$ 有 $M_{\mathfrak{p}} = 0$；对一切极大理想 ${\mathfrak{m}}$ 有 $M_{\mathfrak{m}} = 0$。因此模同态是单射（满射、同构）当且仅当它在每个极大理想处的局部化如此，序列的正合性也可以逐个极大理想检验。

**证明.** 设 $0 \neq m \in M$。$\operatorname{Ann}(m)$ 是真理想，含于某个极大理想 ${\mathfrak{m}}$；对 $u \notin {\mathfrak{m}}$ 有 $um \neq 0$，故 $m/1 \neq 0$ 于 $M_{\mathfrak{m}}$。对同态 $h$，由命题 9.3 有 $(\operatorname{ker} h)_{\mathfrak{m}} = \operatorname{ker} h_{\mathfrak{m}}$、$(\operatorname{coker} h)_{\mathfrak{m}} = \operatorname{coker} h_{\mathfrak{m}}$，再用前半部分；正合性同理用于 $\operatorname{ker} g/\operatorname{im} f$。 $\blacksquare$

#### 例 9.6（算术与几何中的局部化）

  (1) ${\mathbb{Z}}_{(p)} = \{a/b \mid p \nmid b\}$ 是局部环，极大理想 $p{\mathbb{Z}}_{(p)}$，剩余域 ${\mathbb{F}}_p$，素理想只有 $0$ 与 $p{\mathbb{Z}}_{(p)}$；在元素 $p$ 处的局部化 ${\mathbb{Z}}[1/p]$ 的非零素理想则是 $q{\mathbb{Z}}[1/p]$（$q \neq p$）。两种局部化分别“只保留”与“删去”素数 $p$。

  (2) 设 $A = k[x,y]/(xy)$。在 ${\mathfrak{m}} = (x - 1, y)$ 处，$x \notin {\mathfrak{m}}$ 在 $A_{\mathfrak{m}}$ 中可逆，由 $xy = 0$ 得 $y = 0$ 于 $A_{\mathfrak{m}}$，故 $A_{\mathfrak{m}} \cong k[x]_{(x-1)}$ 是整环：点 $(1, 0)$ 附近只有直线 $y = 0$ 一个分支。在原点 ${\mathfrak{n}} = (x, y)$ 处，$x$ 的零化子 $(y)$ 含于 ${\mathfrak{n}}$，故 $x/1 \neq 0$，同理 $y/1 \neq 0$，而 $(x/1)(y/1) = 0$，$A_{\mathfrak{n}}$ 不是整环。可见 $A_{\mathfrak{p}}$ 是否为整环随 ${\mathfrak{p}}$ 变化；而且即使每个 $A_{\mathfrak{m}}$ 都是整环，$A$ 也未必是整环（习题 9.1），整环性不是局部性质。

### 9.1.2 Nakayama 引理

> [!IMPORTANT] 引理 9.7（行列式技巧）
> 设 $A$-模 $M$ 由 $n$ 个元素生成，$I$ 为理想，$\varphi \in \operatorname{End}_A(M)$ 满足 $\varphi(M) \subseteq IM$。则存在 $a_i \in I^i$（$1 \le i \le n$）使 $\varphi^n + a_1\varphi^{n-1} + \cdots + a_n = 0$。

**证明.** 设 $M = Am_1 + \cdots + Am_n$，$\varphi(m_i) = \sum_j a_{ij}m_j$，$a_{ij} \in I$。$\operatorname{End}_A(M)$ 中由 $A$ 的像与 $\varphi$ 生成的子环 $A[\varphi]$ 是交换环，$M$ 是 $A[\varphi]$-模。令 $\Delta = \varphi E_n - (a_{ij}) \in M_n(A[\varphi])$，则 $\Delta\,(m_1, \dots, m_n)^{\mathsf T} = 0$。左乘伴随矩阵 $\operatorname{adj}(\Delta)$ 得 $\det(\Delta)m_j = 0$（$\forall j$），故 $\det \Delta = 0 \in \operatorname{End}_A(M)$。展开得 $\det \Delta = \varphi^n + a_1\varphi^{n-1} + \cdots + a_n$，其中 $(-1)^i a_i$ 是 $(a_{jk})$ 的全体 $i$ 阶主子式之和，属于 $I^i$。 $\blacksquare$

取 $M = k^n$、$A = I = k$、$\varphi = T \in M_n(k)$，引理即 Cayley–Hamilton 定理；取 $M$ 为环 $B$ 中作为 $A$-模有限生成的子环、$\varphi$ 为乘以某元素，引理给出整性（第 9.2 节）。

> [!IMPORTANT] 定理 9.8（Nakayama 引理）
> 设 $M$ 为有限生成 $A$-模，$I$ 为理想，$IM = M$。则 (1) 存在 $a \in I$ 使 $(1 + a)M = 0$；(2) 若 $I \subseteq \operatorname{Jac}(A)$，则 $M = 0$。

**证明.** 对 $\varphi = \mathrm{id}_M$ 应用引理 9.7，得 $(1 + a_1 + \cdots + a_n)M = 0$，取 $a = \sum_i a_i \in I$。若 $I \subseteq \operatorname{Jac}(A)$，则 $1 + a$ 不属于任何极大理想（否则 $1 = (1 + a) - a$ 属于该极大理想），故为单位，$M = 0$。 $\blacksquare$

> [!IMPORTANT] 推论 9.9（局部环上的极小生成元）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为局部环，$M$ 为有限生成 $A$-模。(1) 若子模 $N$ 满足 $M = N + {\mathfrak{m}} M$，则 $M = N$。(2) $m_1, \dots, m_r$ 生成 $M$ 当且仅当它们的像张成 $\kappa$-线性空间 $M/{\mathfrak{m}} M$；因此 $M$ 的每个极小生成元组都恰含 $\mu(M) = \dim_\kappa M/{\mathfrak{m}} M$ 个元素。

**证明.** (1) ${\mathfrak{m}}(M/N) = M/N$ 且 $M/N$ 有限生成，由定理得 $M/N = 0$。(2) 令 $N = \sum_i Am_i$，“像张成 $M/{\mathfrak{m}} M$”等价于 $M = N + {\mathfrak{m}} M$。极小生成元组的像若线性相关，可去掉其中一个而仍张成 $M/{\mathfrak{m}} M$，由 (1) 仍生成 $M$，与极小性矛盾；故其像是一组基。 $\blacksquare$

第 4 章定理 4.12 对一般非交换环已用极小生成元法证明了定理 9.8(2) 与推论 9.9（此处 $\operatorname{Jac}(A)$ 即第 4 章记作 $J(A)$ 的 Jacobson 根）；本节的行列式技巧在交换情形额外给出了不要求 $I \subseteq \operatorname{Jac}(A)$ 的结论 (1)。有限生成的假设不可省：${\mathbb{Z}}_{(p)}$-模 ${\mathbb{Q}}$ 满足 $p{\mathbb{Q}} = {\mathbb{Q}}$，且 $p{\mathbb{Z}}_{(p)} = \operatorname{Jac}({\mathbb{Z}}_{(p)})$，但 ${\mathbb{Q}} \neq 0$。

### 9.1.3 Noether 环与 Hilbert 基定理

> [!NOTE] 定义 9.10（Noether 模与 Noether 环）
> 对 $A$-模 $M$，下列条件等价：(a) $M$ 的每个子模有限生成；(b) 子模的升链 $N_1 \subseteq N_2 \subseteq \cdots$ 终将稳定；(c) 子模的每个非空集合有极大元。满足这些条件的模称为 **Noether 模**（Noetherian module）；$A$ 作为自身的模是 Noether 模时称 $A$ 为 **Noether 环**（Noetherian ring）。

等价性：(a)$\Rightarrow$(b) 升链之并是子模，其有限个生成元落在某个 $N_m$ 中，此后链不变；(b)$\Rightarrow$(c) 若某非空集合无极大元，由相关选择公理可构造严格升链；(c)$\Rightarrow$(a) 取子模 $N$ 的有限生成子模中的极大元 $N_0$，若 $N_0 \neq N$，添加 $N \setminus N_0$ 中一个元素即与极大性矛盾。

> [!IMPORTANT] 命题 9.11（Noether 性的传递）
> 对正合列 $0 \to M' \to M \to M'' \to 0$，$M$ 是 Noether 模当且仅当 $M'$ 与 $M''$ 都是。因此 Noether 环上的有限生成模是 Noether 模，Noether 环的商环与局部化仍是 Noether 环。

**证明.** 必要性：$M'$ 的子模是 $M$ 的子模，$M''$ 的子模的原像是 $M$ 的子模。充分性：若子模 $N \subseteq P$ 与 $M'$ 之交相同、在 $M''$ 中的像也相同，则对 $p \in P$ 可取 $n \in N$ 与之同像，$p - n \in M' \cap P = M' \cap N$，故 $N = P$。于是 $M$ 中的升链在其与 $M'$ 之交及在 $M''$ 中的像都稳定之后也稳定。由此归纳得 $A^n$ 是 Noether 模，其商亦然。对局部化，$S^{-1}A$ 的理想 $J$ 满足 $J = S^{-1}\iota^{-1}(J)$，故 $S^{-1}A$ 中的升链来自 $A$ 中的升链。 $\blacksquare$

> [!IMPORTANT] 定理 9.12（Hilbert 基定理）
> 若 $A$ 是 Noether 环，则 $A[x]$ 是 Noether 环。因此 Noether 环上的有限生成代数都是 Noether 环；特别地，$k[x_1, \dots, x_n]$、${\mathbb{Z}}[x_1, \dots, x_n]$ 及其商环都是 Noether 环。

**证明.** 设 ${\mathfrak{a}} \subseteq A[x]$ 为理想。对 $i \ge 0$，令 $L_i({\mathfrak{a}})$ 为 $0$ 与 ${\mathfrak{a}}$ 中全体 $i$ 次多项式的首项系数所成之集。若 $f, g \in {\mathfrak{a}}$ 为 $i$ 次、首项系数为 $a, b$，则 $f + g$ 与 $rf$ 的 $x^i$ 系数为 $a + b$ 与 $ra$，它们或为零或为 ${\mathfrak{a}}$ 中 $i$ 次元素的首项系数；故 $L_i({\mathfrak{a}})$ 是 $A$ 的理想，且乘以 $x$ 得 $L_i({\mathfrak{a}}) \subseteq L_{i+1}({\mathfrak{a}})$。

  **第一步**（比较原理）：若理想 ${\mathfrak{b}} \subseteq {\mathfrak{a}}$ 满足 $L_i({\mathfrak{b}}) = L_i({\mathfrak{a}})$ 对一切 $i$ 成立，则 ${\mathfrak{b}} = {\mathfrak{a}}$。否则取 $f \in {\mathfrak{a}} \setminus {\mathfrak{b}}$ 使其次数 $i$ 最小；有 $g \in {\mathfrak{b}}$ 与 $f$ 同次且首项系数相同，于是 $f - g \in {\mathfrak{a}}$ 为零或次数小于 $i$，由极小性 $f - g \in {\mathfrak{b}}$，从而 $f \in {\mathfrak{b}}$，矛盾。

  **第二步**：升链 $L_0({\mathfrak{a}}) \subseteq L_1({\mathfrak{a}}) \subseteq \cdots$ 在某个 $d$ 处稳定。对 $i \le d$ 取 $L_i({\mathfrak{a}})$ 的有限个非零生成元 $c_{ij}$，并取 $f_{ij} \in {\mathfrak{a}}$，$\deg f_{ij} = i$，首项系数为 $c_{ij}$。令 ${\mathfrak{b}} = (f_{ij})_{i \le d,\, j} \subseteq {\mathfrak{a}}$。对 $i \le d$，若 $0 \neq c = \sum_j r_jc_{ij}$，则 $\sum_j r_jf_{ij} \in {\mathfrak{b}}$ 次数不超过 $i$ 且 $x^i$ 系数为 $c$，故 $c \in L_i({\mathfrak{b}})$；对 $i > d$，$L_i({\mathfrak{a}}) = L_d({\mathfrak{a}}) = L_d({\mathfrak{b}}) \subseteq L_i({\mathfrak{b}})$。由第一步，${\mathfrak{a}} = {\mathfrak{b}}$ 有限生成。

  多元情形由 $A[x_1, \dots, x_n] = A[x_1, \dots, x_{n-1}][x_n]$ 归纳，商环情形由命题 9.11。 $\blacksquare$

#### 例 9.13（Noether 性的边界）

  无穷多元多项式环 $k[x_1, x_2, \dots]$ 有严格升链 $(x_1) \subsetneq (x_1, x_2) \subsetneq \cdots$。Noether 性也不传给子环：在 $B = k[x, xy, xy^2, \dots] = k + x\,k[x,y] \subseteq k[x,y]$ 中，理想 $J = x\,k[x,y]$ 满足 $J^2 = x^2k[x,y]$，$J/J^2$ 是以 $\{xy^b\}_{b \ge 0}$ 为基的 $B/J = k$-线性空间。若 $J$ 由有限个元素生成，则其像张成 $J/J^2$，矛盾；故 $B$ 不是 Noether 环。

### 9.1.4 相伴素理想与准素分解

> [!NOTE] 定义 9.14（相伴素理想）
> 素理想 ${\mathfrak{p}}$ 称为 $A$-模 $M$ 的**相伴素理想**（associated prime），若存在 $m \in M$ 使 ${\mathfrak{p}} = \operatorname{Ann}(m)$。其全体记为 $\operatorname{Ass}_A(M)$。对理想 $I$，$\operatorname{Ass}_A(A/I)$ 由形如 $(I : a)$ 的素理想组成。

> [!IMPORTANT] 命题 9.15（相伴素理想的基本性质）
> 设 $A$ 为 Noether 环，$M$ 为 $A$-模。
>   (1) 集合 $\{\operatorname{Ann}(m) \mid 0 \neq m \in M\}$ 的极大元都是素理想；特别地 $M \neq 0$ 时 $\operatorname{Ass}_A(M) \neq \emptyset$。
>   (2) $M$ 上的零因子之集等于 $\bigcup_{{\mathfrak{p}} \in \operatorname{Ass}_A(M)} {\mathfrak{p}}$。
>   (3) 若 $M$ 有限生成，则存在子模链 $0 = M_0 \subsetneq M_1 \subsetneq \cdots \subsetneq M_r = M$ 使 $M_i/M_{i-1} \cong A/{\mathfrak{p}}_i$（${\mathfrak{p}}_i$ 为素理想），且 $\operatorname{Ass}_A(M) \subseteq \{{\mathfrak{p}}_1, \dots, {\mathfrak{p}}_r\}$；特别地 $\operatorname{Ass}_A(M)$ 有限。

**证明.** (1) 设 ${\mathfrak{a}} = \operatorname{Ann}(m)$ 为极大元，$ab \in {\mathfrak{a}}$ 而 $b \notin {\mathfrak{a}}$。则 $bm \neq 0$，$\operatorname{Ann}(bm) \supseteq {\mathfrak{a}}$，由极大性 $\operatorname{Ann}(bm) = {\mathfrak{a}}$，而 $a \in \operatorname{Ann}(bm)$，故 $a \in {\mathfrak{a}}$。${\mathfrak{a}} \neq A$ 因 $m \neq 0$。Noether 性保证极大元存在。

  (2) 相伴素理想的元素显然是零因子。反之若 $am = 0$，$m \neq 0$，取 $\{\operatorname{Ann}(m') \mid 0 \neq m' \in M,\ \operatorname{Ann}(m') \supseteq \operatorname{Ann}(m)\}$ 的极大元；此集合对 $m' \mapsto bm'$（$bm' \neq 0$）封闭，(1) 的论证表明该极大元是素理想，且含 $a$。

  (3) 由 (1) 取 $m_1$ 使 $\operatorname{Ann}(m_1) = {\mathfrak{p}}_1$ 为素理想，$M_1 = Am_1 \cong A/{\mathfrak{p}}_1$；若 $M/M_1 \neq 0$ 再对之重复。$M$ 是 Noether 模，所得升链必终止于 $M$。再设 $\operatorname{Ann}(m) = {\mathfrak{p}}$ 为素理想，取最小的 $i$ 使 $m \in M_i$，则 $m$ 在 $M_i/M_{i-1} \cong A/{\mathfrak{p}}_i$ 中的像非零，故 ${\mathfrak{p}} \subseteq {\mathfrak{p}}_i$。若 ${\mathfrak{p}} \neq {\mathfrak{p}}_i$，取 $f \in {\mathfrak{p}}_i \setminus {\mathfrak{p}}$，则 $fm \in M_{i-1}$ 且 $\operatorname{Ann}(fm) = {\mathfrak{p}}$（因 $xf \in {\mathfrak{p}} \iff x \in {\mathfrak{p}}$），对 $i$ 归纳即得 ${\mathfrak{p}} \in \{{\mathfrak{p}}_1, \dots, {\mathfrak{p}}_r\}$。 $\blacksquare$

> [!NOTE] 定义 9.16（准素理想）
> 真理想 ${\mathfrak{q}}$ 称为**准素理想**（primary ideal），若由 $xy \in {\mathfrak{q}}$、$x \notin {\mathfrak{q}}$ 可推出某个 $y^n \in {\mathfrak{q}}$；等价地，$A/{\mathfrak{q}}$ 的零因子都是幂零的。此时 ${\mathfrak{p}} = \sqrt{{\mathfrak{q}}}$ 是素理想：若 $xy \in {\mathfrak{p}}$ 而 $y \notin {\mathfrak{p}}$，则 $x^my^m \in {\mathfrak{q}}$ 且 $y^m \notin {\mathfrak{q}}$，故 $x^{mn} \in {\mathfrak{q}}$，$x \in {\mathfrak{p}}$。称 ${\mathfrak{q}}$ 为 **${\mathfrak{p}}$-准素的**；它等价于 $\sqrt{\mathfrak{q}} = {\mathfrak{p}}$ 且“$xy \in {\mathfrak{q}}$、$y \notin {\mathfrak{p}}$ 蕴含 $x \in {\mathfrak{q}}$”。

> [!IMPORTANT] 引理 9.17（准素理想的判别与运算）
> (1) 若 $\sqrt{\mathfrak{q}} = {\mathfrak{m}}$ 为极大理想，则 ${\mathfrak{q}}$ 是 ${\mathfrak{m}}$-准素的；特别地 ${\mathfrak{m}}^n$ 是 ${\mathfrak{m}}$-准素的。
>   (2) 有限个 ${\mathfrak{p}}$-准素理想之交是 ${\mathfrak{p}}$-准素的。
>   (3) 设 ${\mathfrak{q}}$ 为 ${\mathfrak{p}}$-准素理想。若 $a \in {\mathfrak{q}}$ 则 $({\mathfrak{q}} : a) = A$；若 $a \notin {\mathfrak{q}}$ 则 $({\mathfrak{q}} : a)$ 是 ${\mathfrak{p}}$-准素的。
>   (4) 若 $A$ 是 Noether 环，${\mathfrak{q}}$ 是 ${\mathfrak{p}}$-准素的，则存在 $N$ 使 ${\mathfrak{p}}^N \subseteq {\mathfrak{q}}$。

**证明.** (1) 含 ${\mathfrak{q}}$ 的素理想含 $\sqrt{\mathfrak{q}} = {\mathfrak{m}}$，故 $A/{\mathfrak{q}}$ 只有一个素理想 ${\mathfrak{m}}/{\mathfrak{q}}$，它等于幂零根；$A/{\mathfrak{q}}$ 中的元素或为单位或为幂零元，零因子不是单位，故幂零。(2) 交的根是各根之交 ${\mathfrak{p}}$；若 $xy$ 属于交而 $y \notin {\mathfrak{p}}$，则 $x$ 属于每一个，从而属于交。(3) 若 $a \notin {\mathfrak{q}}$，由 $xa \in {\mathfrak{q}}$ 得 $x \in {\mathfrak{p}}$，故 ${\mathfrak{q}} \subseteq ({\mathfrak{q}} : a) \subseteq {\mathfrak{p}}$，取根得 $\sqrt{({\mathfrak{q}}:a)} = {\mathfrak{p}}$；若 $xy \in ({\mathfrak{q}} : a)$ 且 $y \notin {\mathfrak{p}}$，则 $(xa)y \in {\mathfrak{q}}$，故 $xa \in {\mathfrak{q}}$，即 $x \in ({\mathfrak{q}} : a)$。(4) 设 ${\mathfrak{p}} = (p_1, \dots, p_s)$，$p_i^{n_i} \in {\mathfrak{q}}$，取 $N = \sum_i (n_i - 1) + 1$。 $\blacksquare$

> [!IMPORTANT] 定理 9.18（Lasker–Noether 存在定理）
> 设 $A$ 为 Noether 环。称真理想 ${\mathfrak{q}}$ **不可约**（irreducible），若 ${\mathfrak{q}} = {\mathfrak{b}} \cap \mathfrak{c}$ 蕴含 ${\mathfrak{q}} = {\mathfrak{b}}$ 或 ${\mathfrak{q}} = \mathfrak{c}$。则 (1) 每个真理想是有限个不可约理想之交；(2) 不可约理想是准素的。因此每个真理想 $I$ 有**准素分解**（primary decomposition）$I = {\mathfrak{q}}_1 \cap \cdots \cap {\mathfrak{q}}_n$，并可取为**极小**的：诸 $\sqrt{{\mathfrak{q}}_i}$ 两两不同，且没有一个 ${\mathfrak{q}}_i$ 包含其余之交。

**证明.** (1) 若反例之集非空，取其极大元 ${\mathfrak{a}}$。${\mathfrak{a}}$ 不是不可约的，故 ${\mathfrak{a}} = {\mathfrak{b}} \cap \mathfrak{c}$，${\mathfrak{b}}, \mathfrak{c} \supsetneq {\mathfrak{a}}$。${\mathfrak{b}}$、$\mathfrak{c}$ 都是真理想（否则 ${\mathfrak{a}}$ 等于另一者），由极大性它们都是有限个不可约理想之交，于是 ${\mathfrak{a}}$ 也是，矛盾。

  (2) 设 ${\mathfrak{q}}$ 不可约，在 $\bar A = A/{\mathfrak{q}}$ 中零理想不可约。设 $ab = 0$，$b \neq 0$。升链 $\operatorname{Ann}(a) \subseteq \operatorname{Ann}(a^2) \subseteq \cdots$ 在某个 $m$ 处稳定。若 $c \in (b) \cap (a^m)$，则 $ca = 0$；写 $c = da^m$，得 $da^{m+1} = 0$，$d \in \operatorname{Ann}(a^{m+1}) = \operatorname{Ann}(a^m)$，故 $c = 0$。于是 $(b) \cap (a^m) = 0$，由零理想不可约与 $b \neq 0$ 得 $a^m = 0$。

  极小化：用引理 9.17(2) 合并根相同的分支，再删去多余分支。 $\blacksquare$

> [!IMPORTANT] 定理 9.19（第一唯一性定理）
> 设 $A$ 为 Noether 环，$I = {\mathfrak{q}}_1 \cap \cdots \cap {\mathfrak{q}}_n$ 为极小准素分解，${\mathfrak{p}}_i = \sqrt{{\mathfrak{q}}_i}$。则 $\{{\mathfrak{p}}_1, \dots, {\mathfrak{p}}_n\} = \operatorname{Ass}_A(A/I)$。特别地，极小准素分解的分支个数及其根之集与分解的选取无关。

**证明.** 对 $b \in A$，$(I : b) = \bigcap_i ({\mathfrak{q}}_i : b)$，由引理 9.17(3) 取根得 $\sqrt{(I : b)} = \bigcap_{i:\, b \notin {\mathfrak{q}}_i} {\mathfrak{p}}_i$。

  “$\supseteq$”：若 ${\mathfrak{p}} = (I : b)$ 是素理想，则 $b \notin I$，指标集非空，${\mathfrak{p}}$ 等于有限个 ${\mathfrak{p}}_i$ 之交。这些 ${\mathfrak{p}}_i$ 之积含于 ${\mathfrak{p}}$，故某个 ${\mathfrak{p}}_i \subseteq {\mathfrak{p}}$，而 ${\mathfrak{p}} \subseteq {\mathfrak{p}}_i$，所以 ${\mathfrak{p}} = {\mathfrak{p}}_i$。

  “$\subseteq$”：固定 $i$。由极小性取 $a \in \bigcap_{j \neq i}{\mathfrak{q}}_j \setminus {\mathfrak{q}}_i$，则 $(I : a) = ({\mathfrak{q}}_i : a)$ 是 ${\mathfrak{p}}_i$-准素的，由引理 9.17(4) 存在最小的 $N$ 使 ${\mathfrak{p}}_i^N a \subseteq I$，且 $N \ge 1$（因 $a \notin I$）。取 $c \in {\mathfrak{p}}_i^{N-1}$ 使 $b = ca \notin I$。则 ${\mathfrak{p}}_i b \subseteq I$，即 ${\mathfrak{p}}_i \subseteq (I : b)$；又 $b \in {\mathfrak{q}}_j$（$j \neq i$）而 $b \notin I$，故 $b \notin {\mathfrak{q}}_i$，$(I : b) = ({\mathfrak{q}}_i : b) \subseteq {\mathfrak{p}}_i$。所以 ${\mathfrak{p}}_i = (I : b) = \operatorname{Ann}(\bar b) \in \operatorname{Ass}_A(A/I)$。 $\blacksquare$

含 $I$ 的素理想必含某个 ${\mathfrak{q}}_i$，从而含 ${\mathfrak{p}}_i$；所以 $\operatorname{Ass}_A(A/I)$ 的极小元恰是含 $I$ 的极小素理想，称为**孤立素理想**（isolated prime），其余的称为**嵌入素理想**（embedded prime）。特别地，Noether 环中含给定理想的极小素理想只有有限个。

> [!IMPORTANT] 定理 9.20（第二唯一性定理）
> 记号同上。若 ${\mathfrak{p}}_i$ 是孤立素理想，则 ${\mathfrak{q}}_i = \iota^{-1}(IA_{{\mathfrak{p}}_i})$，其中 $\iota \colon A \to A_{{\mathfrak{p}}_i}$。因此孤立分支与分解的选取无关。

**证明.** 先证：若 ${\mathfrak{q}}$ 是 ${\mathfrak{p}}$-准素的，则 $\iota^{-1}(S^{-1}{\mathfrak{q}}) = {\mathfrak{q}}$（当 $S \cap {\mathfrak{p}} = \emptyset$）或 $= A$（当 $S \cap {\mathfrak{p}} \neq \emptyset$）。后者：$s \in S \cap {\mathfrak{p}}$ 时某个 $s^N \in {\mathfrak{q}}$，$1 = s^N/s^N \in S^{-1}{\mathfrak{q}}$。前者：若 $a/1 = x/s$，$x \in {\mathfrak{q}}$，则 $u(as - x) = 0$，$(us)a \in {\mathfrak{q}}$ 而 $us \notin {\mathfrak{p}}$，故 $a \in {\mathfrak{q}}$。由命题 9.3，$S^{-1}I = \bigcap_j S^{-1}{\mathfrak{q}}_j$，而取原像与有限交可交换。取 $S = A \setminus {\mathfrak{p}}_i$：对 $j \neq i$，${\mathfrak{p}}_j \not\subseteq {\mathfrak{p}}_i$（${\mathfrak{p}}_i$ 极小且诸根互异），故 $S \cap {\mathfrak{p}}_j \neq \emptyset$，只剩 ${\mathfrak{q}}_i$。 $\blacksquare$

#### 例 9.21（嵌入分支）

  在 $A = k[x,y]$ 中令 $I = (x^2, xy)$，${\mathfrak{m}} = (x, y)$。对 $f \in A$，$xf \in (x^2, y)$ 当且仅当 $f(x, 0) \in (x)$，即 $f \in {\mathfrak{m}}$；同理 $xf \in {\mathfrak{m}}^2$ 当且仅当 $f \in {\mathfrak{m}}$。于是
  
$$
I = x{\mathfrak{m}} = (x) \cap (x^2, y) = (x) \cap {\mathfrak{m}}^2,
$$

  两者都是极小准素分解（$(x^2, y)$ 与 ${\mathfrak{m}}^2$ 的根为极大理想 ${\mathfrak{m}}$，由引理 9.17(1) 是准素的）。$\operatorname{Ass}(A/I) = \{(x), {\mathfrak{m}}\}$ 分别由 $(I : y) = (x)$ 与 $(I : x) = {\mathfrak{m}}$ 实现。$V(I)$ 只是直线 $x = 0$，嵌入素理想 ${\mathfrak{m}}$ 对应原点处的“嵌入点”：$\bar x \neq 0$ 于 $A/I$，但它被 ${\mathfrak{m}}$ 零化。孤立分支 $(x)$ 是唯一的；嵌入分支不唯一：对每个 $c \in k$，同样的论证给出 $I = (x) \cap (x^2, y + cx)$。

  在其余两个宇宙中：${\mathbb{Z}}$ 中 $(n) = \bigcap_i (p_i^{e_i})$ 没有嵌入素理想。对 $T \in M_n(k)$，若 $m_T = \prod_i (t - \lambda_i)^{e_i}$（$\lambda_i$ 互异），则 $(m_T) = \bigcap_i ((t - \lambda_i)^{e_i})$，中国剩余定理给出
  
$$
k[T] \cong \prod\nolimits_i k[t]/\bigl((t - \lambda_i)^{e_i}\bigr),
$$

  第 $i$ 个因子是 $k[T]$ 在极大理想 $(T - \lambda_i)$ 处的局部化；相应的幂等元把 $k^n$ 投影到广义特征子空间 $\operatorname{ker}(T - \lambda_i)^{e_i}$。

> [!WARNING] 素理想的幂、准素理想与嵌入分支
> (1) *素理想的幂不必准素。*在 $A = k[x,y,z]/(xz - y^2)$ 中，${\mathfrak{p}} = (\bar x, \bar y)$ 是素理想（$A/{\mathfrak{p}} \cong k[z]$），但 $\bar x\bar z = \bar y^2 \in {\mathfrak{p}}^2$，而 $\bar x \notin {\mathfrak{p}}^2$（${\mathfrak{p}}^2$ 落在次数 $\ge 2$ 的部分），$\bar z \notin {\mathfrak{p}}$。事实上 ${\mathfrak{p}}^2 = (\bar x) \cap {\mathfrak{n}}^2$，${\mathfrak{n}} = (\bar x, \bar y, \bar z)$，其中 $(\bar x)$ 是 ${\mathfrak{p}}$-准素的（$A/(\bar x) \cong k[y,z]/(y^2)$），所以 $\operatorname{Ass}(A/{\mathfrak{p}}^2) = \{{\mathfrak{p}}, {\mathfrak{n}}\}$：锥顶是嵌入素理想。${\mathfrak{p}}^2$ 的 ${\mathfrak{p}}$-准素分支是**符号幂**（symbolic power） ${\mathfrak{p}}^{(2)} = {\mathfrak{p}}^2A_{\mathfrak{p}} \cap A = (\bar x)$。
>
>   (2) *准素理想不必是素理想的幂。*$(x^2, y) \subseteq k[x,y]$ 是 ${\mathfrak{m}}$-准素的，但 ${\mathfrak{m}}^2 \subsetneq (x^2, y) \subsetneq {\mathfrak{m}}$。
>
>   (3) *嵌入分支不唯一。*例 9.21 中有无穷多个不同的嵌入分支 $(x^2, y + cx)$。
>
>   度量这些现象的不变量是 $\operatorname{Ass}(A/I)$ 与 $I$ 的极小素理想集之差：差集非空时，$I$ 带有 $V(I)$ 看不见的嵌入信息，只有根集与孤立分支由 $I$ 唯一确定。

## 9.2 整扩张与零点定理

### 9.2.1 整元、有限扩张与整闭包

> [!NOTE] 定义 9.22（整元、有限与整扩张）
> 设 $A \subseteq B$ 为环扩张。$b \in B$ 称为在 $A$ 上**整**（integral），若它满足首一多项式方程 $b^n + a_1b^{n-1} + \cdots + a_n = 0$（$a_i \in A$）。若 $B$ 的每个元素都在 $A$ 上整，称 $B$ 在 $A$ 上整；若 $B$ 是有限生成 $A$-模，称 $B$ 在 $A$ 上**有限**（finite）。$B$ 中在 $A$ 上整的元素全体称为 $A$ 在 $B$ 中的**整闭包**（integral closure）；整环 $A$ 在 $\operatorname{Frac}(A)$ 中整闭时称为**正规整环**（normal domain）。对一般的环同态 $A \to B$，以 $A$ 的像代替 $A$。

> [!IMPORTANT] 命题 9.23（整性的模刻画）
> 设 $A \subseteq B$，$b \in B$。下列等价：(i) $b$ 在 $A$ 上整；(ii) $A[b]$ 是有限生成 $A$-模；(iii) 存在子环 $C$，$A[b] \subseteq C \subseteq B$，$C$ 是有限生成 $A$-模。

**证明.** (i)$\Rightarrow$(ii)：由 $b^n = -(a_1b^{n-1} + \cdots + a_n)$ 归纳得 $A[b] = \sum_{i < n} Ab^i$。(ii)$\Rightarrow$(iii)：取 $C = A[b]$。(iii)$\Rightarrow$(i)：对 $M = C$、$I = A$ 与 $\varphi$ 为乘以 $b$ 应用引理 9.7，得 $(b^n + a_1b^{n-1} + \cdots + a_n)C = 0$，作用于 $1 \in C$ 即得首一方程。 $\blacksquare$

> [!IMPORTANT] 推论 9.24（有限、整与传递性）
> (1) $B$ 在 $A$ 上有限当且仅当 $B$ 在 $A$ 上整且是有限生成 $A$-代数。(2) 若 $A \subseteq B \subseteq C$，$B$ 在 $A$ 上整，$C$ 在 $B$ 上整，则 $C$ 在 $A$ 上整。(3) 整闭包是 $B$ 的子环。(4) 若 $B$ 在 $A$ 上整，则对 $B$ 的理想 ${\mathfrak{b}}$，$B/{\mathfrak{b}}$ 在 $A/({\mathfrak{b}} \cap A)$ 上整；对 $A$ 的乘法子集 $S$，$S^{-1}B$ 在 $S^{-1}A$ 上整。

**证明.** (1) 有限则对每个 $b$ 取 $C = B$ 用 (iii)；反之 $B = A[b_1, \dots, b_m]$，$b_i$ 满足 $n_i$ 次首一方程，则单项式 $b_1^{e_1}\cdots b_m^{e_m}$（$e_i < n_i$）生成 $B$。(2) $c \in C$ 满足 $c^n + b_1c^{n-1} + \cdots + b_n = 0$，$b_i \in B$；$A' = A[b_1, \dots, b_n]$ 在 $A$ 上有限，$A'[c]$ 在 $A'$ 上有限，故 $A'[c]$ 在 $A$ 上有限（两组生成元之积生成），由 (iii) $c$ 在 $A$ 上整。(3) 若 $b, b'$ 整，$A[b, b']$ 在 $A$ 上有限且含 $b \pm b'$、$bb'$。(4) 把整方程模去 ${\mathfrak{b}}$；或对 $b/s$ 用方程除以 $s^n$。 $\blacksquare$

> [!IMPORTANT] 引理 9.25（正规整环上的极小多项式）
> 设 $A$ 为正规整环，$K = \operatorname{Frac}(A)$，$L \supseteq K$ 为域扩张，$\alpha \in L$ 在 $A$ 上整。则 $\alpha$ 在 $K$ 上的极小多项式 $f$ 属于 $A[t]$。

**证明.** 设 $g \in A[t]$ 首一且 $g(\alpha) = 0$，则 $f \mid g$ 于 $K[t]$。在 $f$ 的分裂域中，$f$ 的每个根都是 $g$ 的根，故在 $A$ 上整；$f$ 的系数是这些根的初等对称多项式（差一符号），由推论 9.24(3) 在 $A$ 上整，又属于 $K$，由正规性属于 $A$。 $\blacksquare$

#### 例 9.26（二次整数环与结点的正规化）

  (1) 唯一分解整环是正规的：若既约分数 $p/q$ 满足首一方程，乘以 $q^n$ 得 $q \mid p^n$，故 $q$ 为单位。于是 ${\mathbb{Z}}$、$k[x_1, \dots, x_n]$ 正规。

  (2) 设 $d \neq 0, 1$ 无平方因子，$\alpha = a + b\sqrt d$，$b \neq 0$，其极小多项式为 $t^2 - 2at + (a^2 - db^2)$。由引理 9.25，$\alpha$ 在 ${\mathbb{Z}}$ 上整当且仅当 $2a \in {\mathbb{Z}}$ 且 $a^2 - db^2 \in {\mathbb{Z}}$。此时 $4db^2 = (2a)^2 - 4(a^2 - db^2) \in {\mathbb{Z}}$，$d$ 无平方因子迫使 $2b \in {\mathbb{Z}}$；记 $a' = 2a$、$b' = 2b$，条件化为 $a'^2 \equiv db'^2 \pmod 4$。$d \equiv 2, 3 \pmod 4$ 时它迫使 $a', b'$ 皆为偶数，$d \equiv 1 \pmod 4$ 时它等价于 $a' \equiv b' \pmod 2$。所以 ${\mathbb{Z}}$ 在 ${\mathbb{Q}}(\sqrt d)$ 中的整闭包当 $d \equiv 2, 3 \pmod 4$ 时为 ${\mathbb{Z}}[\sqrt d]$，当 $d \equiv 1 \pmod 4$ 时为 ${\mathbb{Z}}[(1 + \sqrt d)/2]$。例如 $(1 + \sqrt{-3})/2$ 是 $t^2 - t + 1$ 的根，所以 ${\mathbb{Z}}[\sqrt{-3}]$ 不正规。

  (3) 设 $\operatorname{char} k \neq 2$，$A = k[x,y]/(y^2 - x^2 - x^3)$（结点曲线）。$t = y/x \in \operatorname{Frac}(A)$ 满足 $t^2 = 1 + x$，在 $A$ 上整；但 $t \notin A$，否则 $y = tx \in xA$，而在 $A/xA \cong k[y]/(y^2)$ 中 $y \neq 0$。故 $A$ 不正规。由 $x = t^2 - 1$、$y = t^3 - t$ 得 $A[t] = k[t]$；$k[t]$ 正规且在 $A$ 上整，故它就是 $A$ 的整闭包。几何上 $t \mapsto (t^2 - 1, t^3 - t)$ 是结点的正规化，$t = \pm 1$ 都映到原点：正规化把两个分支分开。

### 9.2.2 Lying over、Going-up 与 Going-down

> [!IMPORTANT] 引理 9.27（域与整扩张）
> 设 $A \subseteq B$ 为整环且 $B$ 在 $A$ 上整，则 $A$ 是域当且仅当 $B$ 是域。因此对一般的整扩张 $A \subseteq B$ 与 $B$ 的素理想 ${\mathfrak{q}}$，${\mathfrak{q}}$ 极大当且仅当 ${\mathfrak{q}} \cap A$ 极大。

**证明.** 设 $A$ 是域，$0 \neq b \in B$ 满足次数最小的整方程 $b^n + a_1b^{n-1} + \cdots + a_n = 0$。由 $B$ 是整环与 $n$ 的极小性，$a_n \neq 0$，于是 $b \cdot (b^{n-1} + \cdots + a_{n-1})(-a_n^{-1}) = 1$。反之设 $B$ 是域，$0 \neq a \in A$，$a^{-1} \in B$ 满足 $a^{-m} + a_1a^{-m+1} + \cdots + a_m = 0$，乘以 $a^{m-1}$ 得 $a^{-1} = -(a_1 + a_2a + \cdots + a_ma^{m-1}) \in A$。后一结论用于整扩张 $A/({\mathfrak{q}} \cap A) \subseteq B/{\mathfrak{q}}$。 $\blacksquare$

> [!IMPORTANT] 定理 9.28（Lying over、不可比性与 Going-up）
> 设 $B$ 在 $A \subseteq B$ 上整。
>   (1) **Lying over**：对 $A$ 的每个素理想 ${\mathfrak{p}}$，存在 $B$ 的素理想 ${\mathfrak{q}}$ 使 ${\mathfrak{q}} \cap A = {\mathfrak{p}}$。
>   (2) **不可比性**：若素理想 ${\mathfrak{q}} \subseteq {\mathfrak{q}}'$ 满足 ${\mathfrak{q}} \cap A = {\mathfrak{q}}' \cap A$，则 ${\mathfrak{q}} = {\mathfrak{q}}'$。
>   (3) **Going-up**：若 ${\mathfrak{p}} \subseteq {\mathfrak{p}}'$ 为 $A$ 的素理想，${\mathfrak{q}} \cap A = {\mathfrak{p}}$，则存在素理想 ${\mathfrak{q}}' \supseteq {\mathfrak{q}}$ 使 ${\mathfrak{q}}' \cap A = {\mathfrak{p}}'$。

**证明.** (1) 令 $S = A \setminus {\mathfrak{p}}$。由正合性 $A_{\mathfrak{p}} \subseteq B_{\mathfrak{p}}$，且 $B_{\mathfrak{p}}$ 在 $A_{\mathfrak{p}}$ 上整（推论 9.24(4)），$B_{\mathfrak{p}} \neq 0$。取 $B_{\mathfrak{p}}$ 的极大理想 ${\mathfrak{n}}$，由引理 9.27，${\mathfrak{n}} \cap A_{\mathfrak{p}}$ 是极大理想，即 ${\mathfrak{p}} A_{\mathfrak{p}}$。令 ${\mathfrak{q}}$ 为 ${\mathfrak{n}}$ 在 $B$ 中的原像，则 ${\mathfrak{q}} \cap A$ 是 ${\mathfrak{p}} A_{\mathfrak{p}}$ 在 $A$ 中的原像，由命题 9.4 等于 ${\mathfrak{p}}$。

  (2) 设 ${\mathfrak{p}} = {\mathfrak{q}} \cap A$，且有 $b \in {\mathfrak{q}}' \setminus {\mathfrak{q}}$。$\bar b \neq 0$ 于整环 $B/{\mathfrak{q}}$，它在 $A/{\mathfrak{p}}$ 上满足次数最小的整方程 $\bar b^n + \bar a_1\bar b^{n-1} + \cdots + \bar a_n = 0$，由极小性 $\bar a_n \neq 0$。但 $a_n \in -b(b^{n-1} + \cdots) + {\mathfrak{q}} \subseteq {\mathfrak{q}}'$，故 $a_n \in {\mathfrak{q}}' \cap A = {\mathfrak{p}}$，$\bar a_n = 0$，矛盾。

  (3) 对整扩张 $A/{\mathfrak{p}} \subseteq B/{\mathfrak{q}}$ 与素理想 ${\mathfrak{p}}'/{\mathfrak{p}}$ 应用 (1)。 $\blacksquare$

> [!IMPORTANT] 定理 9.29（Going-down）
> 设 $A \subseteq B$ 为整环，$A$ 正规，$B$ 在 $A$ 上整。若 ${\mathfrak{p}}' \subseteq {\mathfrak{p}}$ 为 $A$ 的素理想，${\mathfrak{q}}$ 为 $B$ 的素理想且 ${\mathfrak{q}} \cap A = {\mathfrak{p}}$，则存在素理想 ${\mathfrak{q}}' \subseteq {\mathfrak{q}}$ 使 ${\mathfrak{q}}' \cap A = {\mathfrak{p}}'$。

**证明要点.** **第一步**（化归）：$B$ 中含于 ${\mathfrak{q}}$ 的素理想对应 $B_{\mathfrak{q}}$ 的素理想，故只需在扩张 $A \subseteq B_{\mathfrak{q}}$ 中找位于 ${\mathfrak{p}}'$ 之上的素理想。一般地，扩张 $A \subseteq C$ 中存在位于 ${\mathfrak{p}}'$ 之上的素理想，当且仅当 ${\mathfrak{p}}'C \cap A = {\mathfrak{p}}'$（在 $A \setminus {\mathfrak{p}}'$ 处局部化后取包含 ${\mathfrak{p}}'C$ 的极大理想）。
  **第二步**（极小多项式）：设 $x = y/s \in {\mathfrak{p}}'B_{\mathfrak{q}} \cap A$，$y \in {\mathfrak{p}}'B$，$s \in B \setminus {\mathfrak{q}}$。${\mathfrak{p}}'B$ 的元素满足非首项系数属于 ${\mathfrak{p}}'$ 的首一方程（对 $y = \sum_i p_ib_i$ 与有限 $A$-代数 $A[b_1, \dots, b_k]$ 用引理 9.7）。$y$ 在 $K = \operatorname{Frac}(A)$ 上的各共轭元满足同一方程，故属于 $\sqrt{{\mathfrak{p}}'C}$，其中 $C$ 是 $A$ 在 $y$ 的极小多项式的分裂域中的整闭包；极小多项式 $t^m + c_1t^{m-1} + \cdots + c_m$ 的系数是共轭元的初等对称多项式（差一符号），属于 $\sqrt{{\mathfrak{p}}'C} \cap K$。由 $A$ 的正规性 $c_i \in A$，再由 lying over 得 $\sqrt{{\mathfrak{p}}'C} \cap A = {\mathfrak{p}}'$，故 $c_i \in {\mathfrak{p}}'$。
  **第三步**：若 $x \neq 0$，则 $s = y/x$ 的极小多项式是 $t^m + (c_1/x)t^{m-1} + \cdots + c_m/x^m$，由引理 9.25 其系数 $c_i/x^i \in A$。若 $x \notin {\mathfrak{p}}'$，由 $c_i = x^i \cdot (c_i/x^i) \in {\mathfrak{p}}'$ 得 $c_i/x^i \in {\mathfrak{p}}'$，于是 $s^m \in {\mathfrak{p}}'B \subseteq {\mathfrak{q}}$，$s \in {\mathfrak{q}}$，矛盾。故 $x \in {\mathfrak{p}}'$。 $\blacksquare$

两个假设都不可省。先看 $B$ 为整环的假设：设 $A = k[x]$，$B = k[x,y]/(y^2 - y, xy) \cong k[x] \times k$（$y$ 是幂等元，满足首一方程 $y^2 - y = 0$），${\mathfrak{q}} = (x, y - 1)$ 位于 $(x)$ 之上；在 $B_{\mathfrak{q}}$ 中 $y$ 可逆，故 $x = 0$、$y = 1$，$B_{\mathfrak{q}} \cong k$，${\mathfrak{q}}$ 内只有它自己，没有位于 $(0)$ 之上的素理想。再看 $A$ 的正规性：设 $B = k[s,t]$，$A = \{f \in B \mid f(0, t) = f(1, t)\}$，几何上是把直线 $s = 0$ 与 $s = 1$ 粘合。$A$ 是整环，$s$ 满足 $s^2 - s - (s^2 - s) = 0$ 且 $s^2 - s \in A$，故 $B$ 在 $A$ 上整；$s = (s^3 - s^2)/(s^2 - s) \in \operatorname{Frac}(A) \setminus A$，故 $A$ 不正规。令 ${\mathfrak{q}} = (s - 1, t)$，则 ${\mathfrak{q}} \cap A = (s, t) \cap A = \{f \in A \mid f(0,0) = 0\} \eqqcolon {\mathfrak{p}}$，而 ${\mathfrak{p}}' = (s - t) \cap A \subseteq {\mathfrak{p}}$。若有素理想 ${\mathfrak{q}}' \subseteq {\mathfrak{q}}$ 位于 ${\mathfrak{p}}'$ 之上，则 ${\mathfrak{q}}' \neq 0$（${\mathfrak{p}}'$ 含 $(s - t)(s^2 - s)$），${\mathfrak{q}}' \neq {\mathfrak{q}}$（$t \in {\mathfrak{p}} \setminus {\mathfrak{p}}'$），由 $\dim B = 2$ 知 ${\mathfrak{q}}'$ 的高度为 $1$，在唯一分解整环 $B$ 中 ${\mathfrak{q}}' = (h)$，$h$ 不可约。由 $(s - t)s(s - 1) \in (h)$ 与 $h \in {\mathfrak{q}}$ 得 $h$ 与 $s - 1$ 相伴；但 $s^2 - s \in (s - 1) \cap A = {\mathfrak{p}}'$ 而 $s^2 - s \notin (s - t)$，矛盾。

除正规整扩张外，**平坦态射**（flat morphism）同样满足 Going-down 性质，这一事实在几何中是开映照定理与纤维维数公式的代数基础。

> [!IMPORTANT] 命题 9.30（平坦态射的 Going-down 性质）
> 设 $\varphi \colon A \to B$ 为平坦环同态（即 $B$ 通过 $\varphi$ 成为平坦 $A$-模）。若 ${\mathfrak{p}}' \subseteq {\mathfrak{p}}$ 为 $A$ 的素理想，${\mathfrak{q}} \in \operatorname{Spec} B$ 满足 $\varphi^{-1}({\mathfrak{q}}) = {\mathfrak{p}}$，则存在素理想 ${\mathfrak{q}}' \subseteq {\mathfrak{q}}$ 使 $\varphi^{-1}({\mathfrak{q}}') = {\mathfrak{p}}'$。特别地，若 $(A, {\mathfrak{m}}) \to (B, {\mathfrak{n}})$ 为局部环之间的平坦局部同态，则 $\operatorname{Spec} B \to \operatorname{Spec} A$ 是满射。

**证明.** 由命题 9.3，局部化与基变换保持平坦性，故 $A_{\mathfrak{p}} \to B_{\mathfrak{q}} \cong (B \otimes_A A_{\mathfrak{p}})_{\mathfrak{q}}$ 是平坦局部同态，且 ${\mathfrak{p}}' B_{\mathfrak{q}} \subseteq {\mathfrak{q}} B_{\mathfrak{q}} \subsetneq B_{\mathfrak{q}}$，从而 $B_{\mathfrak{q}}/{\mathfrak{p}}' B_{\mathfrak{q}} \neq 0$。令 $S \coloneqq A_{\mathfrak{p}} \setminus {\mathfrak{p}}' A_{\mathfrak{p}}$。由于 ${\mathfrak{p}}' A_{\mathfrak{p}}$ 是素理想，对任意 $s \in S$，乘以 $s$ 在 $A_{\mathfrak{p}}/{\mathfrak{p}}' A_{\mathfrak{p}}$ 上是单射。由 $B_{\mathfrak{q}}$ 的平坦性，张量 $B_{\mathfrak{q}}$ 后乘以 $\varphi(s)$ 在 $B_{\mathfrak{q}}/{\mathfrak{p}}' B_{\mathfrak{q}}$ 上仍是单射，故 $1 \in B_{\mathfrak{q}}/{\mathfrak{p}}' B_{\mathfrak{q}}$ 不被任何 $\varphi(s)$ 零化，即 $S^{-1}(B_{\mathfrak{q}}/{\mathfrak{p}}' B_{\mathfrak{q}}) \neq 0$。取该非零环的任意素理想，其在 $B$ 中的原像 ${\mathfrak{q}}'$ 满足 ${\mathfrak{q}}' \subseteq {\mathfrak{q}}$、${\mathfrak{p}}' \subseteq \varphi^{-1}({\mathfrak{q}}')$ 且 $\varphi^{-1}({\mathfrak{q}}') \cap (A \setminus {\mathfrak{p}}') = \emptyset$，于是 $\varphi^{-1}({\mathfrak{q}}') = {\mathfrak{p}}'$。后一断言取 ${\mathfrak{p}} = {\mathfrak{m}}$、${\mathfrak{q}} = {\mathfrak{n}}$ 即得。 $\blacksquare$

满足“平坦且 $\operatorname{Spec} B \to \operatorname{Spec} A$ 为满射”的环同态称为**忠实平坦**（faithfully flat）同态；它等价于“序列 $M' \to M \to M''$ 正合当且仅当张量 $B$ 后正合”。命题 9.30 表明，局部环之间的非零平坦局部同态必然忠实平坦；平坦性的同调判据见第 10.2 节。

### 9.2.3 Noether 正规化

> [!IMPORTANT] 引理 9.31（变量替换）
> 设 $0 \neq f \in k[x_1, \dots, x_n]$，$n \ge 1$，整数 $m$ 大于 $f$ 中出现的一切指数。令 $\tau$ 为 $k$-代数自同构 $x_i \mapsto x_i + x_n^{m^i}$（$i < n$），$x_n \mapsto x_n$。则 $\tau(f) = cx_n^N + \sum_{j < N} g_jx_n^j$，其中 $c \in k^\times$，$g_j \in k[x_1, \dots, x_{n-1}]$；若 $f$ 不是常数，则 $N \ge 1$。

**证明.** 单项式 $x^\alpha$ 变为 $x_n^{w(\alpha)}$ 加上关于 $x_n$ 次数较低的项，其中 $w(\alpha) = \alpha_n + \alpha_1m + \alpha_2m^2 + \cdots + \alpha_{n-1}m^{n-1}$。因 $0 \le \alpha_i < m$，$w(\alpha)$ 是以 $\alpha_n, \alpha_1, \dots, \alpha_{n-1}$ 为数字的 $m$ 进制数，不同的 $\alpha$ 给出不同的 $w(\alpha)$。$f$ 中使 $w$ 最大的那一项 $c_\alpha x^\alpha$ 给出首项 $c_\alpha x_n^{w(\alpha)}$，取 $c = c_\alpha$、$N = w(\alpha)$；$f$ 非常数时 $\alpha \neq 0$ 可取，$N \ge 1$。 $\blacksquare$

> [!IMPORTANT] 定理 9.32（Noether 正规化）
> 设 $A \neq 0$ 是有限生成 $k$-代数。则存在在 $k$ 上代数无关的 $y_1, \dots, y_d \in A$，使 $A$ 在 $k[y_1, \dots, y_d]$ 上有限。

**证明.** 对生成元个数 $n$ 归纳，$n = 0$ 时 $A = k$。设 $A = k[x_1, \dots, x_n]$。若 $x_1, \dots, x_n$ 代数无关，取 $d = n$。否则有 $0 \neq f$ 使 $f(x_1, \dots, x_n) = 0$，$f$ 非常数。按引理 9.31 取 $m$，令 $z_i = x_i - x_n^{m^i}$（$i < n$），则 $f(z_1 + x_n^m, \dots, z_{n-1} + x_n^{m^{n-1}}, x_n) = 0$，除以 $c$ 后是 $x_n$ 在 $A' = k[z_1, \dots, z_{n-1}] \subseteq A$ 上的首一方程。又 $x_i = z_i + x_n^{m^i}$，故 $A = A'[x_n]$ 在 $A'$ 上有限。由归纳假设 $A'$ 在某个 $k[y_1, \dots, y_d]$ 上有限，由传递性即得。 $\blacksquare$

当 $k$ 无限时，可取 $y_i$ 为生成元的线性组合。几何上，定理给出有限满射 $\operatorname{Spec} A \to {\mathbb{A}}^d_k$（满射性来自 lying over），纤维有限；第 9.3 节将证明 $d = \dim A$。例如 $A = k[x,y]/(xy - 1)$ 在 $k[x]$ 上不是整的（素理想 $(x)$ 之上没有素理想，lying over 失效），但令 $u = x + y$，则 $x^2 - ux + 1 = 0$ 且 $y = u - x$，$A$ 在 $k[u]$ 上有限；$u$ 在 $k$ 上超越，否则 $A \cong k[x, x^{-1}]$ 将是有限维的。

### 9.2.4 Zariski 引理、零点定理与 Jacobson 环

> [!IMPORTANT] 定理 9.33（Zariski 引理）
> 设 $k \subseteq K$ 为域，$K$ 是有限生成 $k$-代数，则 $[K : k] < \infty$。

**证明.** 由定理 9.32，$K$ 在某个 $k[y_1, \dots, y_d]$ 上有限。$K$ 是域，由引理 9.27，$k[y_1, \dots, y_d]$ 也是域，这迫使 $d = 0$（多项式环中 $y_1$ 不可逆）。故 $K$ 是有限维 $k$-线性空间。 $\blacksquare$

> [!IMPORTANT] 推论 9.34（弱零点定理）
> (1) 有限生成 $k$-代数 $A$ 的极大理想 ${\mathfrak{m}}$ 的剩余域 $A/{\mathfrak{m}}$ 是 $k$ 的有限扩张。(2) 设 $k$ 代数闭，则 $k[x_1, \dots, x_n]$ 的极大理想恰为 $(x_1 - a_1, \dots, x_n - a_n)$，$a \in k^n$；每个真理想 $I$ 在 $k^n$ 中有公共零点。

**证明.** (1) 由 Zariski 引理。(2) $k[x]/{\mathfrak{m}}$ 是 $k$ 的有限扩张而 $k$ 代数闭，故 $k \to k[x]/{\mathfrak{m}}$ 是同构；设 $x_i \mapsto a_i$，则 $(x_1 - a_1, \dots, x_n - a_n) \subseteq {\mathfrak{m}}$，左端已是极大理想，故相等。真理想含于某个极大理想，其对应点即公共零点。 $\blacksquare$

> [!IMPORTANT] 定理 9.35（强零点定理）
> 设 $k$ 代数闭，$I \subseteq k[x_1, \dots, x_n]$ 为理想，$V(I) \subseteq k^n$ 为其零点集。若 $h$ 在 $V(I)$ 上恒为零，则某个 $h^N \in I$；即 $I(V(I)) = \sqrt I$。因此 $V$ 与 $I$ 给出根理想与 $k^n$ 的代数子集之间的反序双射，素理想对应不可约子集，极大理想对应点。

**证明.** 不妨 $h \neq 0$。由 Hilbert 基定理 $I = (g_1, \dots, g_m)$。在 $k[x_1, \dots, x_n, y]$ 中，理想 $(g_1, \dots, g_m, 1 - yh)$ 没有公共零点（在 $V(I)$ 上 $1 - yh = 1$），由弱零点定理它是单位理想：
  
$$
1 = \sum\nolimits_{i=1}^m f_i(x, y)\,g_i(x) + f_0(x, y)\,(1 - yh(x)).
$$

  在 $k(x_1, \dots, x_n)$ 中代入 $y = 1/h$，得 $1 = \sum_i f_i(x, 1/h)\,g_i$；乘以足够大的 $h^N$ 消去分母，得 $h^N = \sum_i \bigl(h^Nf_i(x, 1/h)\bigr)g_i \in I$。 $\blacksquare$

上述引入新变量 $y$ 的论证称为 Rabinowitsch 技巧。

> [!NOTE] 定义 9.36（Jacobson 环）
> 环 $A$ 称为 **Jacobson 环**，若它的每个素理想都是极大理想之交；等价地，对每个理想 $I$ 有 $\sqrt I = \bigcap_{{\mathfrak{m}} \supseteq I} {\mathfrak{m}}$。

> [!IMPORTANT] 定理 9.37（有限生成代数是 Jacobson 环）
> (1) 有限生成 $k$-代数 $A$ 是 Jacobson 环；有限生成 $k$-代数之间的 $k$-同态 $\varphi \colon A \to B$ 把极大理想拉回为极大理想。(2) ${\mathbb{Z}}$ 是 Jacobson 环；Jacobson 环上的有限生成代数仍是 Jacobson 环（例如 ${\mathbb{Z}}[x_1, \dots, x_n]$），证明从略。(3) ${\mathbb{Z}}_{(p)}$ 与 $k[[t]]$ 不是 Jacobson 环。

**证明.** (1) 设 $f \notin \sqrt I$，则 $(A/I)_f \neq 0$（否则某 $f^n \in I$）。取 $(A/I)_f$ 的极大理想 ${\mathfrak{n}}$，令 ${\mathfrak{m}}$ 为其在 $A$ 中的原像，则 $I \subseteq {\mathfrak{m}}$、$f \notin {\mathfrak{m}}$。$(A/I)_f$ 是有限生成 $k$-代数（添加生成元 $1/f$），由 Zariski 引理其剩余域 $K$ 在 $k$ 上有限，而 $k \subseteq A/{\mathfrak{m}} \subseteq K$，$A/{\mathfrak{m}}$ 是有限维 $k$-线性空间中的整环，乘以非零元是单射从而是满射，故 $A/{\mathfrak{m}}$ 是域。于是 $\bigcap_{{\mathfrak{m}} \supseteq I}{\mathfrak{m}} \subseteq \sqrt I$，反包含显然。对 $\varphi$，$A/\varphi^{-1}({\mathfrak{m}}) \hookrightarrow B/{\mathfrak{m}}$，后者在 $k$ 上有限，同理 $A/\varphi^{-1}({\mathfrak{m}})$ 是域。
  (2) 的前半：${\mathbb{Z}}$ 的非零素理想极大，而 $(0) = \bigcap_p (p)$。(3) ${\mathbb{Z}}_{(p)}$ 的唯一极大理想是 $(p)$，素理想 $0$ 不是极大理想之交；$k[[t]]$ 同理。 $\blacksquare$

在 Jacobson 环中，闭子集由其中的闭点（极大理想）决定，这是经典代数簇只考虑点而不丢失信息的原因（见第 11 章）。

## 9.3 维数理论与完备化

### 9.3.1 Krull 维数、高度与主理想定理

> [!NOTE] 定义 9.38（Krull 维数与高度）
> 素理想链 ${\mathfrak{p}}_0 \subsetneq {\mathfrak{p}}_1 \subsetneq \cdots \subsetneq {\mathfrak{p}}_n$ 的**长度**为 $n$。环 $A$ 的 **Krull 维数** $\dim A$ 是素理想链长度的上确界；素理想 ${\mathfrak{p}}$ 的**高度**（height）$\operatorname{ht} {\mathfrak{p}}$ 是以 ${\mathfrak{p}}$ 结尾的素理想链长度的上确界；理想 $I$ 的高度 $\operatorname{ht} I$ 是含 $I$ 的素理想高度的最小值。

由命题 9.4，$\operatorname{ht} {\mathfrak{p}} = \dim A_{\mathfrak{p}}$，且 $\dim A = \sup_{\mathfrak{m}} \operatorname{ht} {\mathfrak{m}}$；拼接链得 $\operatorname{ht} {\mathfrak{p}} + \dim A/{\mathfrak{p}} \le \dim A$。域的维数为 $0$；不是域的主理想整环（如 ${\mathbb{Z}}$、$k[t]$）维数为 $1$。可以证明（Hopkins）：$A$ 是 Artin 环当且仅当 $A$ 是 Noether 环且 $\dim A = 0$，此时 $A$ 是有限个 Artin 局部环之积，有限生成 $A$-模的长度有限（证明从略）。

> [!IMPORTANT] 定理 9.39（Krull 主理想定理与高度定理）
> 设 $A$ 为 Noether 环。(1) 若 ${\mathfrak{p}}$ 是含 $(a)$ 的极小素理想，则 $\operatorname{ht} {\mathfrak{p}} \le 1$。(2) 若 ${\mathfrak{p}}$ 是含 $(a_1, \dots, a_r)$ 的极小素理想，则 $\operatorname{ht} {\mathfrak{p}} \le r$。(3) 反之，高度为 $r$ 的素理想是某个由 $r$ 个元素生成的理想的极小素理想。特别地，Noether 环中每个素理想的高度有限。

**证明要点.** (1) **第一步**：以 $A_{\mathfrak{p}}$ 代替 $A$，可设 $(A, {\mathfrak{p}})$ 为 Noether 局部环，${\mathfrak{p}}$ 是含 $a$ 的唯一素理想，于是 $A/(a)$ 是零维 Noether 环，从而是 Artin 环。设 ${\mathfrak{q}}' \subseteq {\mathfrak{q}} \subsetneq {\mathfrak{p}}$ 为素理想，模去 ${\mathfrak{q}}'$ 可设 $A$ 是整环、${\mathfrak{q}}' = 0$，需证 ${\mathfrak{q}} = 0$。
  **第二步**：符号幂 ${\mathfrak{q}}^{(n)} = \iota^{-1}({\mathfrak{q}}^nA_{\mathfrak{q}})$ 是递降的 ${\mathfrak{q}}$-准素理想。Artin 环 $A/(a)$ 中的降链 $({\mathfrak{q}}^{(n)} + (a))/(a)$ 稳定，故对大的 $n$ 有 ${\mathfrak{q}}^{(n)} \subseteq {\mathfrak{q}}^{(n+1)} + (a)$。若 $x = y + ra \in {\mathfrak{q}}^{(n)}$，$y \in {\mathfrak{q}}^{(n+1)}$，则 $ra \in {\mathfrak{q}}^{(n)}$ 而 $a \notin {\mathfrak{q}}$，故 $r \in {\mathfrak{q}}^{(n)}$；于是 ${\mathfrak{q}}^{(n)} = {\mathfrak{q}}^{(n+1)} + a{\mathfrak{q}}^{(n)}$，Nakayama 引理给出 ${\mathfrak{q}}^{(n)} = {\mathfrak{q}}^{(n+1)}$。
  **第三步**：在 $A_{\mathfrak{q}}$ 中 ${\mathfrak{q}}^nA_{\mathfrak{q}} = {\mathfrak{q}} \cdot {\mathfrak{q}}^nA_{\mathfrak{q}}$，再用 Nakayama 引理得 ${\mathfrak{q}}^nA_{\mathfrak{q}} = 0$；$A$ 是整环，故 ${\mathfrak{q}} = 0$。
  (2) 对 $r$ 归纳。先由 (1) 证明：若 $a \in {\mathfrak{p}}$，则以 ${\mathfrak{p}}$ 结尾、长为 $n$ 的任一链 ${\mathfrak{p}}_0 \subsetneq \cdots \subsetneq {\mathfrak{p}}_n = {\mathfrak{p}}$ 可换成以 ${\mathfrak{p}}$ 结尾、同长且第二项含 $a$ 的链（对 $n$ 归纳：若 $a \notin {\mathfrak{p}}_{n-1}$，取 ${\mathfrak{p}}$ 内包含 ${\mathfrak{p}}_{n-2} + (a)$ 的极小素理想 ${\mathfrak{q}}$，在 $A/{\mathfrak{p}}_{n-2}$ 中用 (1) 得 ${\mathfrak{p}}_{n-2} \subsetneq {\mathfrak{q}} \subsetneq {\mathfrak{p}}$，再对以 ${\mathfrak{q}}$ 结尾的链用归纳假设）。取 $a = a_r$，模去 $a_r$ 后得到 $A/(a_r)$ 中以 ${\mathfrak{p}}/(a_r)$ 结尾、长为 $n - 1$ 的链，而 ${\mathfrak{p}}/(a_r)$ 是含 $(\bar a_1, \dots, \bar a_{r-1})$ 的极小素理想，由归纳假设 $n - 1 \le r - 1$。(3) 用素理想回避逐个选取 $a_i \in {\mathfrak{p}}$，使 $a_i$ 不属于 $(a_1, \dots, a_{i-1})$ 的任何高度为 $i - 1$ 的极小素理想，于是 $(a_1, \dots, a_i)$ 的高度为 $i$。 $\blacksquare$

> [!IMPORTANT] 推论 9.40（局部环的维数上界）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环，则 $\dim A \le \dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2 < \infty$。等号成立时称 $A$ 为**正则局部环**（regular local ring）。

**证明.** 由推论 9.9，${\mathfrak{m}}$ 可由 $r = \dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$ 个元素生成；${\mathfrak{m}}$ 是含 ${\mathfrak{m}}$ 的极小素理想，由定理 9.39(2)，$\dim A = \operatorname{ht} {\mathfrak{m}} \le r$。 $\blacksquare$

正则局部环的同调刻画与深度理论见第 10 章。

### 9.3.2 多项式环与有限生成代数的维数

> [!IMPORTANT] 命题 9.41（整扩张保持维数）
> 若 $B$ 在 $A \subseteq B$ 上整，则 $\dim A = \dim B$。

**证明.** $A$ 中的链 ${\mathfrak{p}}_0 \subsetneq \cdots \subsetneq {\mathfrak{p}}_n$ 由 lying over 与 going-up 提升为 $B$ 中同长的链（提升后仍严格，因收缩不同）；$B$ 中的严格链与 $A$ 相交后由不可比性仍严格（定理 9.28）。 $\blacksquare$

> [!IMPORTANT] 定理 9.42（多项式环的维数）
> $\dim k[x_1, \dots, x_n] = n$。

**证明.** 链 $0 \subsetneq (x_1) \subsetneq (x_1, x_2) \subsetneq \cdots \subsetneq (x_1, \dots, x_n)$ 给出 $\ge$。对 $n$ 归纳证明任一链 $P_0 \subsetneq P_1 \subsetneq \cdots \subsetneq P_m$ 满足 $m \le n$；$n = 0$ 时显然，设 $n \ge 1$、$m \ge 1$。取 $0 \neq f \in P_1$，它不是常数。用引理 9.31 的自同构 $\tau$ 把整条链换成 $\tau(P_i)$，可设 $f = cx_n^N + (\text{关于 } x_n \text{ 的低次项})$，$c \in k^\times$，$N \ge 1$。于是 $B = k[x_1, \dots, x_n]/(f)$ 在 $A' = k[x_1, \dots, x_{n-1}]$ 上有限，且 $A' \to B$ 是单射（$f$ 的非零倍式关于 $x_n$ 的次数至少为 $N \ge 1$）。$P_1/(f) \subsetneq \cdots \subsetneq P_m/(f)$ 是 $B$ 中长度为 $m - 1$ 的链，与 $A'$ 相交后由不可比性仍严格，由归纳假设 $m - 1 \le n - 1$。 $\blacksquare$

> [!IMPORTANT] 定理 9.43（维数等于超越次数）
> 设 $A$ 是有限生成 $k$-代数且为整环，$K = \operatorname{Frac}(A)$。则 $\dim A = \operatorname{trdeg}_k K$（超越次数见第 7.1 节）。进而，$A$ 的每条不可加细的极大素理想链的长度都是 $\dim A$；于是对每个素理想 ${\mathfrak{p}}$ 有 $\operatorname{ht} {\mathfrak{p}} + \dim A/{\mathfrak{p}} = \dim A$，每个极大理想的高度都是 $\dim A$。

**证明.** 由 Noether 正规化，$A$ 在 $k[y_1, \dots, y_d]$ 上有限，由命题 9.41 与定理 9.42，$\dim A = d$。$A$ 的元素在 $k[y]$ 上整，从而在 $k(y_1, \dots, y_d)$ 上代数，代数元构成域，故 $K$ 在 $k(y_1, \dots, y_d)$ 上代数，$\{y_i\}$ 是超越基，$\operatorname{trdeg}_k K = d$。

  后一结论只给证明要点。设 $0 = {\mathfrak{q}}_0 \subsetneq {\mathfrak{q}}_1 \subsetneq \cdots \subsetneq {\mathfrak{q}}_n$ 是 $A$ 中不可加细的链且 ${\mathfrak{q}}_n$ 极大，对 $d$ 归纳证明 $n = d$（$d = 0$ 时 $A$ 在 $k$ 上有限，由引理 9.27 是域）。不可加细给出 $\operatorname{ht} {\mathfrak{q}}_1 = 1$。由不可比性 ${\mathfrak{p}}_1 = {\mathfrak{q}}_1 \cap k[y] \neq 0$；由 going-down（$k[y]$ 正规，定理 9.29），$k[y]$ 中以 ${\mathfrak{p}}_1$ 结尾的链可提升为 $A$ 中以 ${\mathfrak{q}}_1$ 结尾的链，故 $\operatorname{ht} {\mathfrak{p}}_1 \le \operatorname{ht} {\mathfrak{q}}_1 = 1$。于是 ${\mathfrak{p}}_1$ 是唯一分解整环 $k[y]$ 中高度为 $1$ 的素理想，由一个不可约多项式 $g$ 生成。由定理 9.42 证明中的变量替换，$k[y]/(g)$ 的分式域超越次数为 $d - 1$；$A/{\mathfrak{q}}_1$ 在 $k[y]/(g)$ 上有限，其分式域的超越次数也是 $d - 1$。对 $A/{\mathfrak{q}}_1$ 中不可加细的链 $0 \subsetneq {\mathfrak{q}}_2/{\mathfrak{q}}_1 \subsetneq \cdots \subsetneq {\mathfrak{q}}_n/{\mathfrak{q}}_1$ 用归纳假设，得 $n - 1 = d - 1$。 $\blacksquare$

#### 例 9.44（维数的计算）

  (1) $\dim k[x,y,z]/(xz - y^2) = 2$：$\bar x, \bar y$ 代数无关，$\bar z = \bar y^2/\bar x$。(2) $A = k[x,y,z]/(xy, xz)$ 不是整环，$(xy, xz) = (x) \cap (y, z)$，极小素理想为 $(x)$ 与 $(y,z)$，因任一素理想链都可从某个极小素理想开始，$\dim A = \max\{\dim A/(x), \dim A/(y,z)\} = \max\{2, 1\} = 2$。(3) ${\mathbb{Z}}[x]$ 不在定理的范围内，但可以证明 $\dim {\mathbb{Z}}[x] = 2$，其极大理想形如 $(p, g)$，$g$ 模 $p$ 不可约。

> [!WARNING] 极大链长度与极大理想的高度
> 定理 9.43 中“每条极大链长度相同”依赖两个假设：整环与在域上有限生成。去掉前者：在例 9.44(2) 中，$(y, z) \subsetneq (x - 1, y, z)$ 是长度为 $1$ 的极大链（$(y,z)$ 是极小素理想，$A/(y,z) \cong k[x]$ 是一维的），而 $\dim A = 2$；$A$ 在点 $(1, 0, 0)$ 处的局部维数是 $1$，在原点处是 $2$。去掉后者：设 $R = {\mathbb{Z}}_{(p)}$，$A = R[t]$ 是二维 Noether 整环，但 ${\mathfrak{m}} = (pt - 1)$ 是极大理想（$A/{\mathfrak{m}} \cong R[1/p] = {\mathbb{Q}}$），由主理想定理其高度为 $1$，而极大理想 $(p, t)$ 的高度为 $2$。度量这种失效的是局部维数函数 ${\mathfrak{m}} \mapsto \operatorname{ht} {\mathfrak{m}}$ 的不恒定性；在域上有限生成的整环中它恒等于 $\operatorname{trdeg}_k K$。

### 9.3.3 $I$-进完备化、Artin–Rees 引理与 Krull 交定理

> [!NOTE] 定义 9.45（$I$-进滤过与完备化）
> 设 $I$ 为 $A$ 的理想，$M$ 为 $A$-模。子模降链 $M = M_0 \supseteq M_1 \supseteq \cdots$ 若满足 $IM_n \subseteq M_{n+1}$ 称为 **$I$-滤过**，若对充分大的 $n$ 有 $IM_n = M_{n+1}$ 则称为**稳定的**。$I$-进滤过 $(I^nM)$ 是稳定的。$M$ 的 **$I$-进完备化**（$I$-adic completion）为 $\widehat M = \varprojlim_n M/I^nM$，典范映射 $M \to \widehat M$ 的核是 $\bigcap_n I^nM$。

稳定 $I$-滤过与 $I$-进滤过定义同一拓扑：$I^nM \subseteq M_n$，且 $M_{n + n_0} = I^nM_{n_0} \subseteq I^nM$。例如 ${\mathbb{Z}}$ 与 ${\mathbb{Z}}_{(p)}$ 的 $p$-进完备化都是 $p$-进整数环 ${\mathbb{Z}}_p = \varprojlim {\mathbb{Z}}/p^n{\mathbb{Z}}$；$k[x_1, \dots, x_n]$ 在 $(x_1, \dots, x_n)$ 处的完备化是形式幂级数环 $k[[x_1, \dots, x_n]]$。

> [!IMPORTANT] 引理 9.46（Artin–Rees 引理）
> 设 $A$ 为 Noether 环，$I$ 为理想，$M$ 为有限生成 $A$-模，$N \subseteq M$ 为子模。则存在 $c \ge 0$，使对一切 $n \ge c$ 有
>
> $$
> I^nM \cap N = I^{n-c}(I^cM \cap N).
> $$
>
>   即 $(I^nM \cap N)_n$ 是 $N$ 上的稳定 $I$-滤过。

**证明.** 设 $I = (a_1, \dots, a_s)$。Rees 代数 $R = \bigoplus_{n \ge 0} I^nt^n \subseteq A[t]$ 等于 $A[a_1t, \dots, a_st]$，是有限生成 $A$-代数，由 Hilbert 基定理是 Noether 环。$M^* = \bigoplus_n I^nM$ 是分次 $R$-模，由 $M$ 的生成元（置于 $0$ 次）生成。$N^* = \bigoplus_n (I^nM \cap N)$ 是其分次子模，因为 $I \cdot (I^nM \cap N) \subseteq I^{n+1}M \cap N$；故 $N^*$ 有限生成，可取齐次生成元 $\xi_j \in I^{d_j}M \cap N$。令 $c = \max_j d_j$。对 $n \ge c$，$I^nM \cap N$ 的元素可写为 $\sum_j r_j\xi_j$，$r_j \in I^{n-d_j} = I^{n-c}I^{c-d_j}$，而 $I^{c-d_j}\xi_j \subseteq I^cM \cap N$，故左端含于右端；反包含显然。 $\blacksquare$

> [!IMPORTANT] 定理 9.47（Krull 交定理）
> 设 $A$ 为 Noether 环，$I$ 为理想，$M$ 为有限生成 $A$-模，$N = \bigcap_n I^nM$。则存在 $a \in I$ 使 $(1 + a)N = 0$。因此：若 $I \subseteq \operatorname{Jac}(A)$，则 $N = 0$，特别地 Noether 局部环满足 $\bigcap_n {\mathfrak{m}}^n = 0$，$A \to \widehat A$ 是单射；若 $A$ 是整环且 $I \neq A$，则 $\bigcap_n I^n = 0$。

**证明.** 对一切 $n$ 有 $N = I^nM \cap N$。取 Artin–Rees 引理中的 $c$，则 $N = I^{c+1}M \cap N = I(I^cM \cap N) \subseteq IN \subseteq N$，故 $N = IN$。$N$ 有限生成，由定理 9.8(1) 得结论。整环情形：$1 + a \neq 0$（因 $I \neq A$），由 $(1 + a)N = 0$ 得 $N = 0$。 $\blacksquare$

Noether 条件不可省：在原点处光滑函数芽构成的局部环中，$f(x) = e^{-1/x^2}$（$f(0) = 0$）的各阶导数在 $0$ 处为零，于是对每个 $n$，$f = x^n \cdot (f/x^n)$ 且 $f/x^n$ 是光滑芽，$f \in \bigcap_n {\mathfrak{m}}^n$ 但 $f \neq 0$。

> [!IMPORTANT] 命题 9.48（完备化的正合性与平坦性）
> 设 $A$ 为 Noether 环，$I$ 为理想。(1) $M \mapsto \widehat M$ 在有限生成模上正合；(2) 对有限生成模 $M$，$\widehat A \otimes_A M \cong \widehat M$；(3) $\widehat A$ 是平坦 $A$-代数，且是 Noether 环。

**证明要点.** (1) 对 $0 \to N \to M \to M'' \to 0$，序列 $0 \to N/(N \cap I^nM) \to M/I^nM \to M''/I^nM'' \to 0$ 正合；由 Artin–Rees 引理，左端的滤过稳定，其逆向极限是 $\widehat N$，而满射逆向系的逆向极限保持正合。(2) 对 $M = A^q$ 显然；对有限表示 $A^p \to A^q \to M \to 0$ 用两侧的右正合性与五引理。(3) 由 (1)(2)，$\widehat A \otimes_A -$ 在有限生成模上正合，由平坦性的理想判据（第 5.2 节）得平坦；Noether 性证明从略。 $\blacksquare$

#### 例 9.49（结点的完备化）

  设 $\operatorname{char} k \neq 2$，$A = k[x,y]/(y^2 - x^2 - x^3)$，${\mathfrak{m}} = (x, y)$。$A_{\mathfrak{m}}$ 是整环，但由正合性 $\widehat{A_{\mathfrak{m}}} \cong k[[x,y]]/(y^2 - x^2(1 + x))$，而 $1 + x = u^2$，$u = \sum_{j \ge 0}\binom{1/2}{j}x^j \in k[[x]]$（系数的分母是 $2$ 的幂），于是
  
$$
y^2 - x^2(1 + x) = (y - xu)(y + xu),
$$

  完备化不是整环：在形式邻域中结点分裂为两个分支。尖点 $y^2 = x^3$ 的完备化同构于 $k[[t^2, t^3]] \subseteq k[[t]]$，仍是整环，在形式邻域中只有一个分支。

完备 Noether 局部环的内部结构由下面的经典定理彻底刻画：在形式邻域中，一切奇点都是形式幂级数环（或混合特征下离散赋值环上幂级数环）的商，而正则点在等特征情形下只有形式幂级数环这一种模型。

> [!IMPORTANT] 定理 9.50（Cohen 结构定理）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为完备 Noether 局部环（即 $A \xrightarrow{\sim} \widehat A$），并设 ${\mathfrak{m}}$ 由 $n$ 个元素生成。
>
> 1. **等特征情形**（$\operatorname{char} A = \operatorname{char} \kappa$，等价于 $A$ 包含域）：存在 $A$ 的子域 $k \subseteq A$ 使复合 $k \hookrightarrow A \twoheadrightarrow \kappa$ 为同构，称 $k$ 为**系数域**（coefficient field）。由此存在连续满环同态 $k[\![x_1, \dots, x_n]\!] \twoheadrightarrow A$。特别地，若 $A$ 是维数 $d$ 的等特征完备正则局部环，则 $A \cong k[\![x_1, \dots, x_d]\!]$。
> 2. **混合特征情形**（$\operatorname{char} A \neq \operatorname{char} \kappa$，即 $\operatorname{char} \kappa = p > 0$ 且 $\operatorname{char} A = 0$ 或 $p^k$，$k \ge 2$）：存在以 $p$ 为一致化元、剩余域同构于 $\kappa$ 的完备离散赋值环 $(C, pC, \kappa)$（称为 **Cohen 环**，Cohen ring；当 $\kappa$ 为完全域时即 Witt 向量环 $W(\kappa)$），以及连续满同态 $C[\![x_1, \dots, x_n]\!] \twoheadrightarrow A$。特别地，每个完备 Noether 局部环都是完备正则局部环的商环。

**证明要点.** 先证等特征情形中系数域 $k$ 给出满射与正则同构。设 ${\mathfrak{m}} = (a_1, \dots, a_n)$。由 $A$ 的完备性，每个形式幂级数 $\sum_\alpha c_\alpha x^\alpha \in k[\![x_1, \dots, x_n]\!]$ 的部分和在 $A$ 中构成 ${\mathfrak{m}}$-进 Cauchy 列，收敛到唯一元素，从而定义连续环同态 $\varphi \colon R \coloneqq k[\![x_1, \dots, x_n]\!] \to A$，$x_i \mapsto a_i$。因 $k \xrightarrow{\sim} \kappa$ 且 $a_i$ 生成 ${\mathfrak{m}}/{\mathfrak{m}}^2$，诱导的分次同态 $\operatorname{gr}_{(x)}(R) \to \operatorname{gr}_{\mathfrak{m}}(A)$ 在 $0$ 次与 $1$ 次为满射，从而在一切次数为满射。对任意 $b \in A$，逐阶取齐次提升 $f_j \in (x)^j \subseteq R$ 使 $b - \varphi(\sum_{j=0}^m f_j) \in {\mathfrak{m}}^{m+1}$，则 $f = \sum_{j \ge 0} f_j \in R$ 满足 $b - \varphi(f) \in \bigcap_m {\mathfrak{m}}^m = 0$（定理 9.47），故 $\varphi$ 为满射。若 $A$ 为 $d$ 维正则局部环，可取 $n = d$。此时 $R = k[\![x_1, \dots, x_d]\!]$ 是 $d$ 维整环（维数由下节定理 9.53 给出）；若 $\operatorname{ker} \varphi \neq 0$，则 $\dim A = \dim(R/\operatorname{ker} \varphi) < d$，矛盾，故 $\varphi$ 是同构。

  系数域的存在性在 $\operatorname{char} \kappa = 0$ 时由 Zorn 引理与 Hensel 提升得到：取 $A$ 中极大子域 $k$（含 ${\mathbb{Q}}$）；若 $k \subsetneq \kappa$，任取 $\bar\alpha \in \kappa \setminus k$。若 $\bar\alpha$ 在 $k$ 上超越，任取提升 $\alpha \in A$，则 $k[\alpha]$ 的非零元不在 ${\mathfrak{m}}$ 中因而可逆，得更大子域 $k(\alpha)$，矛盾；若 $\bar\alpha$ 在 $k$ 上代数，其极小多项式 $f \in k[t]$ 在 $\operatorname{char} \kappa = 0$ 下可分，故 $f'(\bar\alpha) \neq 0$，由 Newton 迭代（卷六·第 1.3 节 Hensel 引理）可唯一提升为 $f$ 在 $A$ 中的根 $\alpha$，得更大子域 $k(\alpha)$，矛盾。等特征 $p > 0$ 与混合特征的情形需构造 $p$-基提升或 Cohen 环（完全剩余域情形由 $p$ 次幂序列的极限 $x \mapsto \lim_{r \to \infty} \tilde x_r^{p^r}$ 得到乘法代表元），细节从略；$C[\![x_1, \dots, x_n]\!]$ 的正则性来自 $p, x_1, \dots, x_n$ 为极大理想的极小生成元且个数等于维数 $n + 1$。 $\blacksquare$

### 9.3.4 Hilbert–Samuel 函数与维数定理

> [!IMPORTANT] 定理 9.51（Hilbert）
> 设 $S = \bigoplus_{t \ge 0} S_t$ 为分次环，$S_0$ 是 Artin 环，$S$ 作为 $S_0$-代数由 $r$ 个 $1$ 次元素 $x_1, \dots, x_r$ 生成；$M = \bigoplus_t M_t$ 为有限生成分次 $S$-模。则 $H_M(t) = \ell_{S_0}(M_t)$ 有限，且存在次数不超过 $r - 1$ 的多项式 $P_M \in {\mathbb{Q}}[t]$ 使 $t \gg 0$ 时 $H_M(t) = P_M(t)$。称 $H_M$ 为 **Hilbert 函数**，$P_M$ 为 **Hilbert 多项式**。

**证明.** $M_t$ 由齐次生成元乘以 $x$ 的单项式生成，是有限生成 $S_0$-模，长度有限。对 $r$ 归纳。$r = 0$ 时 $S = S_0$，$M_t$ 对大的 $t$ 为零。$r \ge 1$ 时，令 $K = \operatorname{ker}(x_r \colon M \to M)$、$L = M/x_rM$，有分次正合列
  
$$
0 \to K_t \to M_t \xrightarrow{x_r} M_{t+1} \to L_{t+1} \to 0.
$$

  $S$ 是 Noether 环（Hilbert 基定理），$K$、$L$ 是被 $x_r$ 零化的有限生成分次模，即由 $x_1, \dots, x_{r-1}$ 生成的分次环上的模。由长度的可加性，$H_M(t+1) - H_M(t) = H_L(t+1) - H_K(t)$，由归纳假设对大的 $t$ 是次数 $\le r - 2$ 的多项式；差分为多项式的函数本身是高一次的多项式（用 $\binom{t}{j}$ 的求和公式），故 $H_M$ 终为次数 $\le r - 1$ 的多项式。 $\blacksquare$

例如 $S = k[x_0, \dots, x_n]$ 有 $H_S(t) = \binom{t+n}{n}$。若 $f$ 是 $e$ 次齐次多项式，乘以 $f$ 是单射，故 $H_{S/(f)}(t) = \binom{t+n}{n} - \binom{t-e+n}{n}$（$t \ge e$）；$n = 2$ 时它等于 $et + 1 - \tfrac{(e-1)(e-2)}{2}$，常数项中出现平面曲线的算术亏格。

> [!NOTE] 定义 9.52（Hilbert–Samuel 函数与重数）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为 Noether 局部环，${\mathfrak{q}}$ 为 ${\mathfrak{m}}$-准素理想，$M$ 为有限生成 $A$-模。**Hilbert–Samuel 函数**为 $\chi^M_{\mathfrak{q}}(n) = \ell_A(M/{\mathfrak{q}}^nM)$。

$A/{\mathfrak{q}}$ 是 Artin 环，$\operatorname{gr}_{\mathfrak{q}}(A) = \bigoplus_n {\mathfrak{q}}^n/{\mathfrak{q}}^{n+1}$ 由 ${\mathfrak{q}}$ 的生成元的像（$1$ 次）生成，$\operatorname{gr}_{\mathfrak{q}}(M)$ 是有限生成分次模。由定理 9.51，$n \mapsto \ell({\mathfrak{q}}^nM/{\mathfrak{q}}^{n+1}M)$ 终为多项式，于是 $\chi^M_{\mathfrak{q}}$ 终为次数不超过 ${\mathfrak{q}}$ 的生成元个数的多项式。由 ${\mathfrak{m}}^s \subseteq {\mathfrak{q}} \subseteq {\mathfrak{m}}$ 得 $\chi^M_{\mathfrak{m}}(n) \le \chi^M_{\mathfrak{q}}(n) \le \chi^M_{\mathfrak{m}}(sn)$，故其次数 $d(M)$ 与 ${\mathfrak{q}}$ 无关。若 $\chi^M_{\mathfrak{q}}(n)$ 的首项为 $e\,n^{d}/d!$，称 $e({\mathfrak{q}}, M)$ 为**重数**（multiplicity），并记 $e(A) = e({\mathfrak{m}}, A)$。

> [!IMPORTANT] 定理 9.53（维数定理）
> 设 $(A, {\mathfrak{m}})$ 为 Noether 局部环，$d(A) = \deg \chi^A_{\mathfrak{m}}$，$\delta(A)$ 为 ${\mathfrak{m}}$-准素理想所需生成元个数的最小值。则
>
> $$
> \dim A = d(A) = \delta(A).
> $$

**证明要点.** 证明循环不等式 $\delta(A) \ge d(A) \ge \dim A \ge \delta(A)$。(i) 若 ${\mathfrak{q}}$ 由 $\delta$ 个元素生成，上面已说明 $\deg \chi_{\mathfrak{q}} \le \delta$。(ii) 对 $d(A)$ 归纳证明 $\dim A \le d(A)$。$d(A) = 0$ 时对大的 $n$ 有 ${\mathfrak{m}}^n = {\mathfrak{m}}^{n+1}$，由 Nakayama 引理 ${\mathfrak{m}}^n = 0$，每个素理想都含 ${\mathfrak{m}}$，$\dim A = 0$。一般地，给定链 ${\mathfrak{p}}_0 \subsetneq {\mathfrak{p}}_1 \subsetneq \cdots \subsetneq {\mathfrak{p}}_e = {\mathfrak{m}}$，取 $x \in {\mathfrak{p}}_1 \setminus {\mathfrak{p}}_0$，则 $x$ 在 $M = A/{\mathfrak{p}}_0$ 上不是零因子。由满射 $A \to M$ 得 $d(M) \le d(A)$，其中 $d(M) = \deg \chi^M_{\mathfrak{m}}$。由 Artin–Rees 引理，存在 $c$ 使 $xM \cap {\mathfrak{m}}^nM \subseteq x{\mathfrak{m}}^{n-c}M$，而 $xM \cong M$，故
  
$$
\ell(M/(xM + {\mathfrak{m}}^nM)) \le \chi^M_{\mathfrak{m}}(n) - \chi^M_{\mathfrak{m}}(n - c),
$$

  右端对大的 $n$ 是次数 $d(M) - 1$ 的多项式，从而 $d(A/({\mathfrak{p}}_0 + xA)) \le d(A) - 1$。链 ${\mathfrak{p}}_1 \subsetneq \cdots \subsetneq {\mathfrak{p}}_e$ 在 $A/({\mathfrak{p}}_0 + xA)$ 中给出长为 $e - 1$ 的链，由归纳假设 $e - 1 \le d(A) - 1$。(iii) 由素理想回避逐个选取 $x_1, \dots, x_{\dim A} \in {\mathfrak{m}}$，使每一步避开所有使维数达到最大的极小素理想，从而 $\dim A/(x_1, \dots, x_i) = \dim A - i$，最后得到由 $\dim A$ 个元素生成的 ${\mathfrak{m}}$-准素理想。 $\blacksquare$

由此重新得到 $\dim A < \infty$、$\dim A \le \dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$ 与高度定理。又因 $A/{\mathfrak{m}}^n \cong \widehat A/\widehat{\mathfrak{m}}^n$，$A$ 与其 ${\mathfrak{m}}$-进完备化有相同的 Hilbert–Samuel 函数，故 $\dim \widehat A = \dim A$。对 $S_0 = k$ 且由有限个 $1$ 次元素生成的分次 $k$-代数 $S$，把定理用于 $S$ 在 $S_+$ 处的局部化可以证明：$\dim S = \deg P_S + 1$，且 $P_S$ 的首项系数乘以 $(\deg P_S)!$ 是 $\operatorname{Proj} S$ 的次数（证明从略）。

#### 例 9.54（光滑点、结点与尖点）

  (1) $A = k[x_1, \dots, x_n]_{(x)}$：$\ell(A/{\mathfrak{m}}^s)$ 等于次数小于 $s$ 的单项式个数 $\binom{s+n-1}{n}$，故 $d = n$、$e = 1$，$A$ 是正则局部环。(2) 对 $R = k[x,y]_{(x,y)}$ 与 $0 \neq f \in (x,y)$，设 $f$ 的最低次齐次部分 $f_*$ 的次数为 $e$。$\operatorname{gr}_{\mathfrak{m}}(R) = k[x,y]$ 是整环，故 $(f)$ 的首项理想由 $f_*$ 生成，$\operatorname{gr}_{\mathfrak{m}}(R/(f)) \cong k[x,y]/(f_*)$。对结点 $f = y^2 - x^2 - x^3$，$f_* = y^2 - x^2$，故 $B = R/(f)$ 满足 $\dim_k {\mathfrak{m}}^t B/{\mathfrak{m}}^{t+1}B = 2$（$t \ge 1$），$\ell(B/{\mathfrak{m}}^sB) = 2s - 1$，$d = 1$、$e(B) = 2$，而 $\dim_k {\mathfrak{m}} B/{\mathfrak{m}}^2B = 2 > 1$：原点是奇点。$\operatorname{char} k \neq 2$ 时 $f_* = (y - x)(y + x)$，重数 $2$ 对应过原点的两个分支。尖点的情形见习题 9.4。

## 9.4 形式化与符号镜像

### 9.4.1 Lean 4：局部化、Noether 环与 Hilbert 基定理

Mathlib 中 `IsNoetherianRing R` 表示“$R$ 作为自身的模是 Noether 模”，即每个理想有限生成；`Localization M` 是在子幺半群 `M` 处的局部化，谓词 `IsLocalization M S` 则用泛性质刻画“$S$ 是 $R$ 在 $M$ 处的局部化”。Hilbert 基定理以类型类实例的形式出现，因此可由实例推断直接得到。

——

#### 数值与代码镜像：Lean 4：Hilbert 基定理与局部化的泛性质

```lean
import Mathlib

-- Hilbert 基定理：Noether 环上的一元多项式环是 Noether 环
example (R : Type) [CommRing R] [IsNoetherianRing R] :
    IsNoetherianRing (Polynomial R) := inferInstance

-- 有限多个变量的情形
example (R : Type) [CommRing R] [IsNoetherianRing R] (n : Nat) :
    IsNoetherianRing (MvPolynomial (Fin n) R) := inferInstance

-- Noether 环的每个理想有限生成（理想即 R 作为自身模的子模）
example (R : Type) [CommRing R] [IsNoetherianRing R] (I : Ideal R) :
    Submodule.FG I := IsNoetherian.noetherian I

-- 泛性质的存在部分：psi 与 iota 的复合等于 f
example (R S : Type) [CommRing R] [CommRing S] (M : Submonoid R)
    (f : RingHom R S) (hf : forall y : M, IsUnit (f y)) (r : R) :
    (IsLocalization.lift hf : RingHom (Localization M) S)
      (algebraMap R (Localization M) r) = f r :=
  IsLocalization.lift_eq hf r

-- 泛性质的唯一部分：与 iota 复合相等的两个同态相等
example (R S : Type) [CommRing R] [CommRing S] (M : Submonoid R)
    (j k : RingHom (Localization M) S)
    (h : j.comp (algebraMap R (Localization M))
      = k.comp (algebraMap R (Localization M))) : j = k :=
  IsLocalization.ringHom_ext M h
```

  前两个 `example` 陈述 Hilbert 基定理的一元与有限多元形式，证明交给实例推断：Mathlib 把定理 9.12 注册为多项式环上的 `IsNoetherianRing` 实例。第三个从 Noether 性取出理想的有限生成性，对应定义 9.10 的条件 (a)。后两个对应命题 9.2：`IsLocalization.lift` 构造 $\psi$，`lift_eq` 说明 $\psi \circ \iota = \varphi$，`ringHom_ext` 说明与 $\iota$ 复合相同的两个同态相等。这里 `algebraMap R (Localization M)` 即典范映射 $\iota$。Mathlib 以谓词 `IsLocalization` 而非具体构造来陈述局部化的性质，任何满足泛性质的环都可以使用同一套引理。

——

### 9.4.2 SymPy：由 Gröbner 基计算 Hilbert 函数

设 $I \subseteq S = k[x_1, \dots, x_n]$ 为齐次理想，取定单项式序。不被 Gröbner 基首单项式整除的单项式称为**标准单项式**（standard monomial），其中 $t$ 次的那些构成 $(S/I)_t$ 的一组 $k$-基（见第 17 章），所以 $S/I$ 与 $S/(\operatorname{LT}(I))$ 的 Hilbert 函数相同，计算化为单项式计数。下面的脚本对两个理想计算 Hilbert 函数，用后段的值插值出 Hilbert 多项式，并按第 9.3 节末尾的结论读出 $\dim S/I = \deg P + 1$ 与次数 $(\deg P)! \cdot \operatorname{LC}(P)$。

——

#### 数值与代码镜像：SymPy：Hilbert 函数、维数与次数

```python
from itertools import combinations_with_replacement
from sympy import symbols, groebner, Poly, interpolate, factorial, expand

def standard_count(lms, nvars, t):
    # 次数为 t 且不被任何首单项式整除的单项式个数
    count = 0
    for c in combinations_with_replacement(range(nvars), t):
        e = [c.count(i) for i in range(nvars)]
        if not any(all(e[i] >= m[i] for i in range(nvars)) for m in lms):
            count += 1
    return count

def report(name, F, gens, tmax=10):
    G = groebner(F, *gens, order='grevlex')
    lms = [Poly(g, *gens).monoms(order='grevlex')[0] for g in G.exprs]
    hf = [standard_count(lms, len(gens), t) for t in range(tmax + 1)]
    T = symbols('t')
    P = expand(interpolate([(t, hf[t]) for t in range(tmax - 3, tmax + 1)], T))
    d = Poly(P, T).degree()
    t0 = min(s for s in range(tmax + 1)
             if all(P.subs(T, u) == hf[u] for u in range(s, tmax + 1)))
    print(name)
    print("  leading monomials:", lms)
    print("  H(t), t=0..10:", hf)
    print(f"  P(t) = {P} for t >= {t0}; Krull dim = {d + 1}, "
          f"degree = {Poly(P, T).LC() * factorial(d)}")

x, y, z, w = symbols('x y z w')
report("k[x,y,z]/(xy, xz)", [x*y, x*z], (x, y, z))
report("twisted cubic", [x*z - y**2, y*w - z**2, x*w - y*z], (x, y, z, w))
```

  **运行结果**：对 $k[x,y,z]/(xy, xz)$，首单项式为 `(1, 1, 0)` 与 `(1, 0, 1)`（即 $xy, xz$ 本身），Hilbert 函数为 `[1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]`，输出 `P(t) = t + 2 for t >= 1; Krull dim = 2, degree = 1`。$t$ 次标准单项式是 $x^t$ 与 $y^bz^c$（$b + c = t$），共 $t + 2$ 个；$H(0) = 1 \neq P(0)$，多项式只在 $t \ge 1$ 时与 Hilbert 函数一致。维数 $2$ 来自平面分支 $x = 0$，次数 $1$ 是该平面的次数；直线分支 $y = z = 0$ 维数较低，只影响常数项。这与例 9.44(2) 的计算一致。对扭三次曲线的理想 $(xz - y^2, yw - z^2, xw - yz)$，grevlex 序下首单项式为 `(0, 2, 0, 0)`、`(0, 1, 1, 0)`、`(0, 0, 2, 0)`，即 $y^2, yz, z^2$，Hilbert 函数为 `[1, 4, 7, 10, 13, 16, 19, 22, 25, 28, 31]`，输出 `P(t) = 3*t + 1 for t >= 0; Krull dim = 2, degree = 3`：仿射锥是二维的，射影曲线的次数为 $3$，常数项 $1$ 表明其算术亏格为 $0$。

——

> [!NOTE] 分类不变量账本与跨章联系
> - **理想的分解**：Noether 环中理想 $I$ 的 $\operatorname{Ass}_A(A/I)$（有限集）与孤立准素分支由 $I$ 唯一确定，嵌入分支不唯一（定理 9.19、定理 9.20）。在 Dedekind 整环中非零准素理想是素理想的幂，准素分解成为理想的唯一素分解（见卷六·第 1 章）。
> - **局部不变量**：Noether 局部环 $(A, {\mathfrak{m}}, \kappa)$ 的 $\dim A = d(A) = \delta(A)$、嵌入维数 $\dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$、重数 $e(A)$ 与整个 Hilbert–Samuel 多项式，在完备化下不变。$\dim A = \dim_\kappa {\mathfrak{m}}/{\mathfrak{m}}^2$ 刻画正则局部环，Cohen 结构定理将完备 Noether 局部环归结为完备正则局部环（等特征情形即形式幂级数环）的商；其同调刻画与深度、Cohen–Macaulay 性质见第 10 章。
> - **整体不变量**：域上有限生成整环的维数等于超越次数，等于 Noether 正规化中多项式环的变量个数，也等于每条极大素理想链的长度；分次代数的 Hilbert 多项式记录维数、次数与算术亏格。
> - **跨章接口**：局部化的泛性质是伴随函子的实例（卷一·第 6 章）；素谱、嵌入点与 Jacobson 性质的几何解释见第 11 章；Hilbert 函数与准素分解的算法基于 Gröbner 基（第 17 章）。正则点处 Krull 维数等于切空间维数 $\dim_\kappa ({\mathfrak{m}}/{\mathfrak{m}}^2)^\vee$，与光滑流形的维数概念相对应（卷五·第 1 章）。

## 本章习题

1. **9.1** **[基础]**
    设 $S$ 为 $A$ 的乘法子集，$I$ 为理想。(a) 证明 $S^{-1}\sqrt I = \sqrt{S^{-1}I}$。(b) 由此证明：$A$ 是约化环当且仅当对每个极大理想 ${\mathfrak{m}}$，$A_{\mathfrak{m}}$ 是约化环。(c) 说明 $A = k \times k$ 在两个极大理想处的局部化都是域，但 $A$ 不是整环。
2. **9.2** **[基础]**
    设 $A = k[x,y]/(y^2 - x^3)$。(a) 证明 $x \mapsto t^2$、$y \mapsto t^3$ 给出同构 $A \cong k[t^2, t^3] \subseteq k[t]$（提示：$A$ 的元素可唯一地写成 $p(x) + yq(x)$）。(b) 证明 $\operatorname{Frac}(A) = k(t)$，$t$ 在 $A$ 上整，$A$ 的整闭包是 $k[t]$，且 $k[t]$ 作为 $A$-模由 $1, t$ 生成。
3. **9.3** **[进阶]**
    在 $k[x,y,z]$ 中令 $I = (x, y)(x, z)$，${\mathfrak{m}} = (x, y, z)$。证明 $I = (x, y) \cap (x, z) \cap {\mathfrak{m}}^2$ 是极小准素分解，求 $\operatorname{Ass}(k[x,y,z]/I)$，指出哪个是嵌入素理想，并对每个相伴素理想 ${\mathfrak{p}}$ 给出 $b$ 使 $(I : b) = {\mathfrak{p}}$。
4. **9.4** **[进阶]**
    沿用习题 9.2 的 $A$，令 ${\mathfrak{m}} = (x, y)$，$R = A_{\mathfrak{m}}$。(a) 证明 $\dim R = 1$。(b) 证明对 $n \ge 1$ 有 $\dim_k {\mathfrak{m}}^n/{\mathfrak{m}}^{n+1} = 2$，从而 $\ell_R(R/{\mathfrak{m}}^nR) = 2n - 1$，重数 $e(R) = 2$。(c) 说明 $R$ 不是正则局部环；设 $\operatorname{char} k \neq 2$，与例 9.54 中的结点比较：两者的 Hilbert–Samuel 函数相同，但完备化一个是整环，一个不是（参看例 9.49）。
5. **9.5** **[挑战]**
    设 $A$ 为 Noether 整环。证明：$A$ 是唯一分解整环当且仅当 $A$ 的每个高度为 $1$ 的素理想都是主理想。（提示：充分性中，先用主理想的升链条件说明非零非单位元是有限个不可约元之积；再对不可约元 $a$ 取含 $(a)$ 的极小素理想 ${\mathfrak{p}}$，用 Krull 主理想定理说明 $\operatorname{ht} {\mathfrak{p}} = 1$，从而 $(a) = {\mathfrak{p}}$ 是素理想。）
6. **9.6** **[编程]**
    改写第 9.4 节的脚本，在 ${\mathbb{Q}}[x,y,z,w]$ 中比较两条射影曲线：两条异面直线 $I_1 = (x,y) \cap (z,w) = (xz, xw, yz, yw)$ 与一条平面二次曲线 $I_2 = (w, xz - y^2)$。(a) 计算两者的 Gröbner 基与 $t \le 12$ 的 Hilbert 函数，拟合 Hilbert 多项式；(b) 验证两者的维数与次数相同，而常数项不同，并用 $P(t) = et + 1 - g$ 解释其中的算术亏格；(c) 记 $S = {\mathbb{Q}}[x,y,z,w]$，结合定理 9.19 说明 $I_1$ 没有嵌入素理想，并求 $\operatorname{Ass}(S/I_1)$。
