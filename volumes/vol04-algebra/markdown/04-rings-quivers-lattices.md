# 第 4 章 结合环结构、箭图表示与格论对偶

> [!TIP] 从整除到矩阵分块，再到真值格
> 本章从三个层次研究结合环。第一层是理想与因子分解：在 ${\mathbb{Z}}$ 中每个理想由一个整数生成，素数恰好生成素理想；在 ${\mathbb{Z}}[\sqrt{-5}]$ 中却有 $6 = 2 \cdot 3 = (1+\sqrt{-5})(1-\sqrt{-5})$ 两种本质不同的不可约分解。我们按“欧氏整环 $\subset$ 主理想整环 $\subset$ 唯一分解整环 $\subset$ 整环”的阶梯整理这些现象，并引入 Jacobson 根，即零化一切单模的元素全体。第二层是半单性与表示：$M_n(k)$ 作为左模是 $n$ 个列空间的直和，Artin–Wedderburn 定理断言每个半单环都是除环上矩阵环的有限积；除环部分由 Brauer 群组织，而对不半单的有限维代数，路代数与箭图表示把问题化为有向图上的线性代数，Gabriel 定理说明有限表示型恰由 ADE 型 Dynkin 图刻画。第三层是格：理想、子模、子空间按包含关系成格，分配律是否成立区分了组合型与线性型的结构；布尔代数经 Stone 对偶等同于一类紧拓扑空间，与 $\operatorname{Spec}$ 对偶、Gelfand 对偶同属“代数等于空间上的函数”这一模式。
>
>   在三大试水宇宙中：${\mathbb{Z}}$ 与二次域的整数环提供因子分解阶梯的全部典型例子；$k[x_1, \dots, x_n]$ 是唯一分解整环而 $n \ge 2$ 时不是主理想整环，其 Jacobson 根为零；$M_n(k)$ 是单环的原型，其上三角子代数 $T_n(k)$ 同构于线性定向的 $A_n$ 型箭图的路代数，Jacobson 根恰为严格上三角矩阵。

## 4.1 理想、因子分解阶梯与 Jacobson 根

本节中环含幺而不必交换；讨论素理想与因子分解时（第 4.1.2 小节）环为交换环，此时左理想、右理想与双边理想一致，简称理想。

### 4.1.1 素理想、极大理想与 Zorn 引理

> [!NOTE] 定义 4.1（素理想与极大理想）
> 设 $R$ 为交换环。理想 ${\mathfrak{p}} \ne R$ 称为**素理想**（prime ideal），若 $ab \in {\mathfrak{p}}$ 蕴含 $a \in {\mathfrak{p}}$ 或 $b \in {\mathfrak{p}}$；理想 ${\mathfrak{m}} \ne R$ 称为**极大理想**（maximal ideal），若不存在理想 ${\mathfrak{a}}$ 使 ${\mathfrak{m}} \subsetneq {\mathfrak{a}} \subsetneq R$。等价地，${\mathfrak{p}}$ 为素理想当且仅当 $R/{\mathfrak{p}}$ 是整环，${\mathfrak{m}}$ 为极大理想当且仅当 $R/{\mathfrak{m}}$ 是域；故极大理想都是素理想。理想 ${\mathfrak{a}}$ 的**根**（radical）为 $\sqrt{{\mathfrak{a}}} = \{f \in R : f^r \in {\mathfrak{a}} \text{ 对某个 } r \ge 1\}$，$\operatorname{nil}(R) = \sqrt{0}$ 称为**幂零根**（nilradical）。对一般的环，极大左理想与极大双边理想按包含关系同样定义。

> [!IMPORTANT] 定理 4.2（极大理想与素理想的存在性）
> 1. 设 $R$ 为环，$I \ne R$ 为左理想（或双边理想），则存在包含 $I$ 的极大左理想（相应地，极大双边理想）。特别地，非零环有极大左理想。
> 2. 设 $R$ 交换，$S \subseteq R$ 为乘法集（$1 \in S$ 且 $S$ 对乘法封闭），${\mathfrak{a}}$ 为与 $S$ 不交的理想。则“包含 ${\mathfrak{a}}$ 且与 $S$ 不交的理想”之集有极大元，且每个这样的极大元都是素理想。
> 3. 对交换环 $R$ 的理想 ${\mathfrak{a}}$，$\sqrt{{\mathfrak{a}}}$ 等于包含 ${\mathfrak{a}}$ 的全体素理想之交；特别地，$\operatorname{nil}(R)$ 是 $R$ 的全体素理想之交。

**证明.** (1) 令 $\Sigma$ 为包含 $I$ 且不含 $1$ 的左理想之集，按包含关系偏序，$I \in \Sigma$。$\Sigma$ 中非空链的并仍是左理想（任两元素落在链中同一成员内），且不含 $1$，是该链的上界。由 Zorn 引理 $\Sigma$ 有极大元 ${\mathfrak{m}}$；含 $1$ 的左理想就是 $R$，故 ${\mathfrak{m}}$ 是极大左理想。双边理想情形逐字相同。

  (2) 存在性同 (1)，因为链的并仍与 $S$ 不交。设 $\mathfrak{c}$ 为极大元，$b, b' \notin \mathfrak{c}$ 而 $bb' \in \mathfrak{c}$。则 $\mathfrak{c} + (b)$ 与 $\mathfrak{c} + (b')$ 都真包含 $\mathfrak{c}$，从而都与 $S$ 相交：有 $s = c + rb \in S$、$s' = c' + r'b' \in S$，其中 $c, c' \in \mathfrak{c}$。于是 $ss' = cc' + cr'b' + c'rb + rr'bb' \in \mathfrak{c} \cap S$，矛盾。又 $1 \in S$ 保证 $\mathfrak{c} \ne R$，故 $\mathfrak{c}$ 是素理想。

  (3) 若 $f^r \in {\mathfrak{a}} \subseteq {\mathfrak{p}}$ 且 ${\mathfrak{p}}$ 为素理想，则 $f \in {\mathfrak{p}}$，故 $\sqrt{{\mathfrak{a}}}$ 含于该交。反之若 $f \notin \sqrt{{\mathfrak{a}}}$，则乘法集 $\{1, f, f^2, \dots\}$ 与 ${\mathfrak{a}}$ 不交，由 (2) 存在素理想 ${\mathfrak{p}} \supseteq {\mathfrak{a}}$ 使 $f \notin {\mathfrak{p}}$。 $\blacksquare$

#### 例 4.3（三大试水宇宙中的理想）

  （算术）${\mathbb{Z}}$ 的非零素理想是 $(p)$，它们都是极大的。在 ${\mathbb{Z}}[x]$ 中，$(x)$ 是素理想但不极大（${\mathbb{Z}}[x]/(x) \cong {\mathbb{Z}}$）；若 $f \in {\mathbb{Z}}[x]$ 模 $p$ 的约化 $\bar f$ 在 ${\mathbb{F}}_p[x]$ 中不可约，则 ${\mathbb{Z}}[x]/(p, f) \cong {\mathbb{F}}_p[x]/(\bar f)$ 是域，故 $(p, f)$ 极大。（几何）对 $a \in k^n$，赋值同态 $f \mapsto f(a)$ 的核 ${\mathfrak{m}}_a = (x_1 - a_1, \dots, x_n - a_n)$ 是 $k[x_1, \dots, x_n]$ 的极大理想；$k$ 不代数闭时还有别的极大理想，如 $(x^2+1) \subset {\mathbb{R}}[x]$。（非交换线性）$M_n(k)$ 的双边理想只有 $0$ 与 $M_n(k)$，左理想却很多：对子空间 $U \subseteq k^n$，$I_U = \{A : A|_U = 0\}$ 是左理想，$U \mapsto I_U$ 是子空间与左理想之间的反序双射（每个左理想形如 $M_n(k)e = I_{\operatorname{im}(1-e)}$，$e$ 为幂等元），极大左理想恰为 $I_{kv}$（$v \ne 0$）。对一般的环，双边理想 $P \ne R$ 称为素理想，若 $aRb \subseteq P$ 蕴含 $a \in P$ 或 $b \in P$；单环 $M_n(k)$ 的零理想是素理想，而 $M_n(k)$ 有零因子，可见非交换情形下素环不必是整环。

### 4.1.2 因子分解阶梯：ED、PID 与 UFD

> [!NOTE] 定义 4.4（不可约元、素元与三类整环）
> 设 $R$ 为整环。非零非单位 $a$ 称为**不可约元**（irreducible element），若 $a = bc$ 蕴含 $b$ 或 $c$ 为单位；称为**素元**（prime element），若 $(a)$ 是素理想，即 $a \mid bc$ 蕴含 $a \mid b$ 或 $a \mid c$。
>
> 1. $R$ 称为**唯一分解整环**（unique factorization domain, UFD），若每个非零非单位都是有限个不可约元之积，且在相差单位与次序的意义下唯一；
> 2. $R$ 称为**主理想整环**（principal ideal domain, PID），若每个理想都由一个元素生成；
> 3. $R$ 称为**欧氏整环**（Euclidean domain, ED），若有函数 $\delta : R \setminus \{0\} \to {\mathbb{N}}$，使对任意 $a$ 与 $b \ne 0$ 存在 $q, r$ 满足 $a = qb + r$，其中 $r = 0$ 或 $\delta(r) < \delta(b)$。

> [!IMPORTANT] 引理 4.5（唯一分解的判别）
> 设 $R$ 为整环。(1) 素元都是不可约元。(2) 若 $R$ 为 UFD，则不可约元都是素元。(3) 若 $R$ 的主理想满足升链条件（ACCP），则每个非零非单位都是有限个不可约元之积。(4) 若每个非零非单位都是有限个不可约元之积，且每个不可约元都是素元，则 $R$ 是 UFD。

**证明.** (1) 设 $a$ 为素元且 $a = bc$，则 $a \mid b$ 或 $a \mid c$，不妨 $b = aq$；由 $a = aqc$ 消去得 $qc = 1$，$c$ 为单位。(2) 设 $a$ 不可约且 $bc = aq$。若 $b$ 或 $c$ 为零，结论平凡；若 $b$ 为单位，则 $c = b^{-1}aq$，$a \mid c$，$c$ 为单位的情形同理。其余情形把 $b, c, q$ 分解为不可约元之积并比较两边，由唯一性，$a$ 与 $b$ 或 $c$ 的某个不可约因子相伴，故 $a \mid b$ 或 $a \mid c$。(3) 若有不能分解的非零非单位，由 ACCP 可在它们生成的主理想中取极大者 $(a)$。$a$ 不是不可约元，故 $a = bc$，$b, c$ 都非单位，$(a) \subsetneq (b)$、$(a) \subsetneq (c)$；由极大性 $b, c$ 可分解，于是 $a$ 可分解，矛盾。(4) 设 $a_1 \cdots a_m = \varepsilon\, b_1 \cdots b_n$，诸 $a_i, b_j$ 不可约，$\varepsilon$ 为单位。$a_1$ 为素元故整除某个 $b_j$，不妨 $b_1 = a_1 u$；$b_1$ 不可约迫使 $u$ 为单位。消去 $a_1$ 得 $a_2 \cdots a_m = \varepsilon u\, b_2 \cdots b_n$，对 $m$ 归纳（$m = 1$ 时由 $a_1$ 不可约得 $n = 1$），即得 $m = n$ 且适当重排后 $a_i$ 与 $b_i$ 相伴。 $\blacksquare$

> [!IMPORTANT] 定理 4.6（ED $\Rightarrow$ PID $\Rightarrow$ UFD）
> 欧氏整环是主理想整环，主理想整环是唯一分解整环。

**证明.** 设 $R$ 为 ED，$I \ne 0$ 为理想，取 $b \in I \setminus \{0\}$ 使 $\delta(b)$ 最小。对 $a \in I$ 作带余除法 $a = qb + r$，则 $r = a - qb \in I$，由最小性 $r = 0$，故 $I = (b)$。

  设 $R$ 为 PID。若 $(a_1) \subseteq (a_2) \subseteq \cdots$，则并集是理想，等于某个 $(a)$，而 $a$ 属于某个 $(a_N)$，故链从 $N$ 起稳定，ACCP 成立。若 $a$ 不可约且 $(a) \subseteq (c) \ne R$，则 $a = cd$ 而 $c$ 非单位，于是 $d$ 为单位，$(c) = (a)$；故 $(a)$ 是极大理想，从而 $a$ 是素元。由引理 4.5(3)(4)，$R$ 是 UFD。 $\blacksquare$

设 $R$ 为 UFD，$F = \operatorname{Frac}(R)$。非零 $f \in R[x]$ 的系数的最大公因子（相差单位）记为 $c(f)$，称为**容度**（content）；$c(f)$ 为单位时称 $f$ 为**本原多项式**（primitive polynomial）。每个非零 $f \in F[x]$ 可写成 $f = c f_1$，$c \in F^\times$，$f_1 \in R[x]$ 本原，且 $c$ 在相差 $R^\times$ 的意义下唯一，仍记 $c(f) = c$。于是 $f \in R[x]$ 当且仅当 $c(f) \in R$。

> [!IMPORTANT] 引理 4.7（Gauss 引理）
> 设 $R$ 为 UFD。两个本原多项式之积仍是本原的；因而对非零 $f, g \in F[x]$ 有 $c(fg) = c(f)c(g)$（相差单位）。

**证明.** 设 $f, g \in R[x]$ 本原，$p$ 为 $R$ 的素元。$(R/(p))[x]$ 是整环，$f, g$ 的像 $\bar f, \bar g$ 非零，故 $\overline{fg} = \bar f \bar g \ne 0$，即 $p$ 不整除 $fg$ 的全部系数。UFD 中每个非零非单位都有素因子，故 $fg$ 的系数没有公共的非单位因子。一般情形写 $f = c(f) f_1$、$g = c(g) g_1$，则 $fg = c(f)c(g) \, f_1 g_1$ 且 $f_1 g_1$ 本原。 $\blacksquare$

> [!IMPORTANT] 定理 4.8（多项式环的唯一分解性）
> 若 $R$ 为 UFD，则 $R[x]$ 为 UFD；$R[x]$ 的不可约元恰为 $R$ 的不可约元，以及在 $F[x]$ 中不可约的正次数本原多项式。特别地，${\mathbb{Z}}[x_1, \dots, x_n]$ 与 $k[x_1, \dots, x_n]$ 都是 UFD。

**证明.** 先证两点。(a) 若 $f \in R[x]$ 本原、$\deg f > 0$ 且在 $R[x]$ 中不可约，则 $f$ 在 $F[x]$ 中不可约：若 $f = gh$，$g, h \in F[x]$ 均为正次数，则由引理 4.7，$c(g)c(h) = c(f)$ 为单位，$f = c(g)c(h) \, g_1 h_1$ 是 $R[x]$ 中两个正次数多项式之积，矛盾。(b) 若 $f \in R[x]$ 本原，$q \in F[x]$ 且 $fq \in R[x]$，则 $c(q) = c(fq) \in R$，故 $q \in R[x]$。

  分解的存在性：写 $f = c(f) f_1$ 并在 $R$ 中分解 $c(f)$（$R$ 的不可约元在 $R[x]$ 中仍不可约，因为 $R[x]$ 的单位就是 $R$ 的单位，常数的因子都是常数）。若 $f_1$ 可约，则其因子都不能是非单位常数（否则 $f_1$ 不本原），故都是次数更低的本原多项式，对次数归纳即可。素性：设 $a$ 为 $R[x]$ 的不可约元且 $a \mid gh$。若 $a = p \in R$，则 $p \mid c(gh) = c(g)c(h)$，故 $p \mid c(g)$ 或 $p \mid c(h)$，即 $p \mid g$ 或 $p \mid h$。若 $a = f$ 为正次数本原多项式，由 (a) 它在 PID $F[x]$ 中不可约从而是素元，不妨 $g = fq$，$q \in F[x]$，由 (b) 得 $q \in R[x]$。由引理 4.5(4)，$R[x]$ 是 UFD；对不可约元的描述已含于上述论证。 $\blacksquare$

#### 例 4.9（阶梯的严格性）

  (1) ${\mathbb{Z}}$、$k[x]$ 与 Gauss 整数环 ${\mathbb{Z}}[i]$ 是 ED，$\delta$ 分别取绝对值、次数与范数 $a^2 + b^2$。 (2) ${\mathbb{Z}}[x]$ 是 UFD 但不是 PID：若 $(2, x) = (d)$，则 $d \mid 2$ 且 $d \mid x$，故 $d = \pm 1$；但 ${\mathbb{Z}}[x]/(2, x) \cong {\mathbb{F}}_2 \ne 0$。同理 $(x, y) \subset k[x, y]$ 不是主理想。 (3) ${\mathbb{Z}}[\sqrt{-5}]$ 不是 UFD：范数 $\operatorname{N}(a + b\sqrt{-5}) = a^2 + 5b^2$ 可乘，单位只有 $\pm 1$，且没有范数为 $2$ 或 $3$ 的元素，故范数为 $4, 9, 6, 6$ 的 $2, 3, 1 \pm \sqrt{-5}$ 都不可约且两两不相伴，而
  
$$
6 = 2 \cdot 3 = (1 + \sqrt{-5})(1 - \sqrt{-5}).
$$

  (4) 设 $\theta = (1 + \sqrt{-19})/2$，则 ${\mathbb{Z}}[\theta]$ 是 PID 但不是 ED。

结论 (4) 的两半难度不同。非 ED 的部分是初等的：不是域的 ED 必有“万有旁因子”，而 ${\mathbb{Z}}[\theta]$ 中没有（习题 4.5）。PID 的部分证明从略，它依赖 Dedekind 整环的类群理论（卷六·第 1 章）：关键在于用 Minkowski 界把需要检验的素理想限制到范数不超过 $2$ 者，再验证 $2$ 在 ${\mathbb{Z}}[\theta]$ 中惰性，从而类数为 $1$。

> [!WARNING] 不可约不等于素；好的性质不一定传递
> (1) 在一般整环中，“不可约”严格弱于“素”。${\mathbb{Z}}[\sqrt{-5}]$ 中 $2 \mid (1 + \sqrt{-5})(1 - \sqrt{-5})$，而 $2$ 不整除任一因子；理想 ${\mathfrak{p}} = (2, 1 + \sqrt{-5})$ 不是主理想且 ${\mathfrak{p}}^2 = (2) $。对 Dedekind 整环，唯一分解失效的程度由理想类群 $\operatorname{Cl}(R)$ 度量：$R$ 是 UFD 当且仅当 $\operatorname{Cl}(R) = 0$，此处 $\operatorname{Cl} \cong {\mathbb{Z}}/2$（卷六·第 1 章）。 (2) PID 性质不传给多项式环（$k[x]$ 是 PID，$k[x, y]$ 不是），UFD 性质则传递（定理 4.8）。 (3) UFD 的子环不必是 UFD。几何宇宙中尖点曲线的坐标环 $k[x^2, x^3] \subset k[x]$ 里有 $x^6 = (x^2)^3 = (x^3)^2$，而 $x^2, x^3$ 在子环中都不可约（子环没有一次元素）。障碍在于 $k[x^2, x^3]$ 不是整闭的：$x = x^3/x^2$ 属于其分式域、满足 $T^2 - x^2 = 0$，却不在该环中。

### 4.1.3 Jacobson 根与非交换 Nakayama 引理

> [!NOTE] 定义 4.10（Jacobson 根与单模）
> 环 $R$ 的**Jacobson 根**（Jacobson radical）$J(R)$ 是全体极大左理想之交。左 $R$-模 $M$ 称为**单模**（simple module），若 $M \ne 0$ 且其子模只有 $0$ 与 $M$。对左模 $M$，$\operatorname{Ann}_R(M) = \{r \in R : rM = 0\}$ 是双边理想。

> [!IMPORTANT] 定理 4.11（Jacobson 根的刻画）
> 对 $a \in R$，下列条件等价：
>
> 1. $a \in J(R)$；
> 2. 对每个 $r \in R$，$1 - ra$ 有左逆；
> 3. 对任意 $r, s \in R$，$1 - ras$ 是（双边）单位；
> 4. $a$ 零化每个单左 $R$-模。
>
>   因此 $J(R) = \bigcap_M \operatorname{Ann}_R(M)$（$M$ 取遍单左模）是双边理想；由于 (3) 关于左右对称，$J(R)$ 也等于全体极大右理想之交。

**证明.** (1) $\Rightarrow$(2)：若 $1 - ra$ 无左逆，则 $R(1 - ra)$ 是真左理想，由定理 4.2(1) 含于某极大左理想 ${\mathfrak{m}}$；又 $ra \in {\mathfrak{m}}$，于是 $1 = (1 - ra) + ra \in {\mathfrak{m}}$，矛盾。

  (2) $\Rightarrow$(4)：设 $M$ 为单模，$m \in M$ 而 $am \ne 0$，则 $R(am) = M$，有 $r$ 使 $m = ram$，即 $(1 - ra)m = 0$；左乘 $1 - ra$ 的左逆得 $m = 0$，与 $am \ne 0$ 矛盾。

  (4) $\Rightarrow$(1)：对极大左理想 ${\mathfrak{m}}$，$R/{\mathfrak{m}}$ 是单模，$a \cdot (1 + {\mathfrak{m}}) = 0$ 即 $a \in {\mathfrak{m}}$。

  至此 $J(R) = \bigcap_M \operatorname{Ann}_R(M)$ 是双边理想。(2) $\Rightarrow$(3)：先设 $b \in J(R)$，取 $u$ 使 $u(1 - b) = 1$。则 $u = 1 + ub$，而 $-ub \in J(R)$，对它用 (2)（取 $r = 1$）知 $u$ 有左逆 $v$。于是 $v = vu(1 - b) = 1 - b$，从而 $(1 - b)u = vu = 1$，$1 - b$ 是单位。对 $b = ras \in J(R)$ 应用即得 (3)。(3) $\Rightarrow$(2)：取 $s = 1$。 $\blacksquare$

> [!IMPORTANT] 定理 4.12（Nakayama 引理）
> 设 $M$ 为有限生成左 $R$-模，$I \subseteq J(R)$ 为左理想（例如 $I = J(R)$）。
>
> 1. 若 $IM = M$，则 $M = 0$。
> 2. 若子模 $N \subseteq M$ 满足 $N + IM = M$，则 $N = M$。
> 3. 设 $(A, {\mathfrak{m}}, \kappa)$ 为交换局部环，则 $x_1, \dots, x_n \in M$ 生成 $M$ 当且仅当其像张成 $\kappa$-向量空间 $M/{\mathfrak{m}} M$；$M$ 的极小生成元个数等于 $\dim_\kappa M/{\mathfrak{m}} M$。

**证明.** (1) 设 $M \ne 0$，取元素个数最少的生成组 $m_1, \dots, m_n$（$n \ge 1$）。由 $m_n \in IM \subseteq J(R)M$ 且 $J(R)$ 是双边理想，可写 $m_n = \sum_i a_i m_i$，$a_i \in J(R)$，即 $(1 - a_n) m_n = \sum_{i < n} a_i m_i$。由定理 4.11，$1 - a_n$ 是单位，故 $m_n$ 属于 $m_1, \dots, m_{n-1}$ 生成的子模，与 $n$ 的最小性矛盾。(2) 对有限生成模 $M/N$ 用 (1)：$I(M/N) = (IM + N)/N = M/N$。(3) 在 (2) 中取 $N = \sum_i A x_i$，并注意局部环的 $J(A) = {\mathfrak{m}}$；后一断言由此与线性代数得出。 $\blacksquare$

> [!IMPORTANT] 命题 4.13（有限维代数的根）
> 设 $A$ 为域 $k$ 上的有限维代数。则 $J(A)$ 是幂零理想，且包含 $A$ 的每个幂零左理想；故 $J(A)$ 是 $A$ 的最大幂零双边理想。

**证明.** 因维数有限，左模 $A$ 有合成列 $0 = A_0 \subsetneq A_1 \subsetneq \cdots \subsetneq A_n = A$，各商 $A_i/A_{i-1}$ 为单模。由定理 4.11(4)，$J(A) A_i \subseteq A_{i-1}$，故 $J(A)^n \subseteq J(A)^n A \subseteq A_0 = 0$。若 $I$ 是幂零左理想而 $I \not\subseteq {\mathfrak{m}}$（${\mathfrak{m}}$ 为某极大左理想），则 $I + {\mathfrak{m}} = A$，$1 = x + y$，$x \in I$、$y \in {\mathfrak{m}}$；$x$ 幂零，$y = 1 - x$ 有逆 $1 + x + x^2 + \cdots$，与 ${\mathfrak{m}} \ne A$ 矛盾。 $\blacksquare$

#### 例 4.14（Jacobson 根的计算）

  (1) $J({\mathbb{Z}}) = \bigcap_p p{\mathbb{Z}} = 0$。$J(k[x_1, \dots, x_n]) = 0$：若 $0 \ne f \in J$，则 $1 - x_1 f$ 应为单位，但它的次数至少为 $1$。 (2) 局部环的 Jacobson 根是其唯一极大理想：$J({\mathbb{Z}}_{(p)}) = p{\mathbb{Z}}_{(p)}$，$J(k[[x]]) = (x)$。 (3) 上三角矩阵代数 $T_n(k)$ 中，严格上三角矩阵构成幂零双边理想 $N_n$，由命题 4.13，$N_n \subseteq J(T_n(k))$。另一方面 $R/I$ 的单模也是 $R$ 的单模，故 $J(R)$ 在 $R \to R/I$ 下的像含于 $J(R/I)$；$T_n(k)/N_n \cong k^n$ 且 $J(k^n) = 0$，所以 $J(T_n(k)) = N_n$。 (4) $J(M_n(k)) = 0$：$k^n$ 是忠实的单 $M_n(k)$-模。

> **注 4.15（极大双边理想之交可以更大）**：
  用极大双边理想之交来定义根会得到不同的对象。设 $V$ 为可数无限维 $k$-向量空间，$R = \operatorname{End}_k(V)$。$R$ 在 $V$ 的非零向量上传递地作用，$V$ 是忠实的单 $R$-模，故 $J(R) = 0$。另一方面，有限秩算子全体 $F$ 是非零的真双边理想（$\mathrm{id}_V \notin F$），而每个非零双边理想都含全部秩一算子从而含 $F$。极大双边理想存在（定理 4.2(1)）且非零（因 $0 \subsetneq F \subsetneq R$），故都含 $F$，它们的交包含 $F \ne 0 = J(R)$。

### 4.1.4 非交换局部化：Ore 条件与 Goldie 定理

对交换整环，可无条件构造分式域 $\operatorname{Frac}(R)$（一般交换局部化见第 9.1 节）。在非交换环中，把形式分式 $a s^{-1}$ 与 $b t^{-1}$ 相乘或通分，需要能把“左分母”改写为“右分母”，这就引出 Ore 条件。

> [!NOTE] 定义 4.16（右 Ore 条件与右分式环）
> 设 $R$ 为环，$S \subseteq R$ 为含 $1$ 且不含 $0$ 的乘法闭子集。称 $S$ 满足**右 Ore 条件**（right Ore condition），若对任意 $a \in R$、$s \in S$，存在 $b \in R$、$t \in S$ 使 $at = sb$；称 $S$ **右可逆约**，若 $sa = 0$（$s \in S$）蕴含存在 $t \in S$ 使 $at = 0$（当 $S$ 全由非零因子构成时自动满足）。满足这两条的 $S$ 称为**右分母集**（right denominator set）；此时存在满足泛性质的**右分式环**（right ring of fractions）$R S^{-1} = \{as^{-1} : a \in R,\ s \in S\}$，其中加法借公右分母 $s_1 t_1 = s_2 t_2$ 定义，乘法由 $(a_1 s_1^{-1})(a_2 s_2^{-1}) = (a_1 b)(s_2 t)^{-1}$（$a_2 t = s_1 b$）给出。

> [!IMPORTANT] 命题 4.17（右 Noether 整环是右 Ore 整环）
> 无零因子的环 $R$（非交换整环）存在右分式除环 $Q(R) = R(R \setminus \{0\})^{-1}$，当且仅当 $R$ 满足右 Ore 条件（即对任意非零 $a, b \in R$ 有 $aR \cap bR \ne 0$）。每个右 Noether 整环都是右 Ore 整环。

**证明.** 第一句由定义 4.16 即得（无零因子自动保证右可逆约与嵌入 $R \hookrightarrow Q(R)$）。若 $R$ 右 Noether 且存在非零 $a, b$ 使 $aR \cap bR = 0$，则右理想之和 $\sum_{n \ge 0} a^n b R$ 是直和：若 $\sum_{k=m}^N a^k b r_k = 0$ 且 $r_m \ne 0$，消去左因子 $a^m$ 得 $b r_m = -a\sum_{k > m} a^{k-m-1} b r_k \in aR \cap bR = 0$，矛盾。于是无穷直和 $\bigoplus_{n \ge 0} a^n b R$ 产生右理想的严格升链，与右 Noether 性矛盾。 $\blacksquare$

自由代数 $k\langle x, y \rangle$ 不是 Ore 整环（$xR \cap yR = 0$），故没有形如 $as^{-1}$ 的分式除环。对含零因子的非交换环，刻画何时存在半单 Artin 经典右分式环 $Q(R) = RS^{-1}$（$S$ 为全体非零因子，即既非左零因子也非右零因子的正规元）的核心结论是 Goldie 定理。称环 $R$ 为**半素环**（semiprime ring），若双边理想 $I$ 满足 $I^2 = 0$ 必有 $I = 0$；称为**素环**（prime ring），若 $IJ = 0$ 蕴含 $I = 0$ 或 $J = 0$；称为**右 Goldie 环**（right Goldie ring），若 $R$ 对右零化子理想满足升链条件（ACC）且不含非零右理想的无穷直和（有限右一致维数）。右 Noether 环皆为右 Goldie 环。

> [!IMPORTANT] 定理 4.18（Goldie 定理）
> 环 $R$ 具有半单 Artin 经典右分式环 $Q(R) \cong \prod_{i=1}^r M_{n_i}(D_i)$（见定理 4.22），当且仅当 $R$ 是半素右 Goldie 环。进一步，$Q(R)$ 是单 Artin 环 $M_n(D)$，当且仅当 $R$ 是素右 Goldie 环。

特别地，每个素右 Noether 环（例如 Weyl 代数 $A_n(k)$ 及有限维李代数的泛包络代数 $U({\mathfrak{g}})$，第 14 章）皆可经典局部化为除环上的矩阵环 $M_n(D)$（无零因子情形即为分式除环 $D$）。

## 4.2 半单环、中心单代数与箭图表示

### 4.2.1 半单模、Schur 引理与 Artin–Wedderburn 定理

> [!IMPORTANT] 命题 4.19（半单模的等价刻画）
> 对左 $R$-模 $M$，下列条件等价：(a) $M$ 是单子模的直和；(b) $M$ 是单子模的和；(c) $M$ 的每个子模都是直和项。满足这些条件的模称为**半单模**（semisimple module）。半单模的子模、商模与直和仍是半单模。

**证明.** 关键断言：若 $M = \sum_{i \in I} S_i$（$S_i$ 单），$N \subseteq M$ 为子模，则有 $I' \subseteq I$ 使 $M = N \oplus S_{I'}$，其中 $S_{I'} = \bigoplus_{i \in I'} S_i$。由 Zorn 引理取极大的 $I'$，使 $\sum_{i \in I'} S_i$ 是直和且与 $N$ 交为零（这两个条件都只涉及有限个指标，在链的并下保持）。对任意 $i \in I$，$S_i \cap (N \oplus S_{I'})$ 是 $S_i$ 的子模，为 $0$ 或 $S_i$；若为 $0$，则 $I' \cup \{i\}$ 仍满足条件，与极大性矛盾。故每个 $S_i \subseteq N \oplus S_{I'}$，$M = N \oplus S_{I'}$。取 $N = 0$ 得 (b)$\Rightarrow$(a)，一般的 $N$ 给出 (b)$\Rightarrow$(c)；(a)$\Rightarrow$(b) 显然。

  (c)$\Rightarrow$(b)：首先 (c) 传给子模：若 $P \subseteq N \subseteq M$ 且 $M = P \oplus P'$，则由模律 $N = P \oplus (P' \cap N)$（命题 4.55）。其次每个非零子模含单子模：取 $m \ne 0$，循环模 $Rm \cong R/\operatorname{Ann}(m)$ 由定理 4.2(1) 有极大子模 $L$，$Rm = L \oplus L''$，$L'' \cong Rm/L$ 是单模。令 $M_0$ 为全体单子模之和，$M = M_0 \oplus C$；若 $C \ne 0$，$C$ 含单子模，与 $M_0$ 的定义矛盾。最后，由第一点与 (c)$\Rightarrow$(b)，半单模的子模仍半单；商模 $M/N$ 同构于 $N$ 的补，因而半单；直和由 (b) 显然。 $\blacksquare$

> [!IMPORTANT] 引理 4.20（Schur 引理）
> 设 $S, S'$ 为单左 $R$-模。则每个非零同态 $S \to S'$ 都是同构；特别地 $\operatorname{End}_R(S)$ 是除环，且 $S \not\cong S'$ 时 $\operatorname{Hom}_R(S, S') = 0$。若 $R$ 是代数闭域 $k$ 上的代数且 $\dim_k S < \infty$，则 $\operatorname{End}_R(S) = k$。

**证明.** 与第 3 章引理 3.5 完全相同的论证（非零同态的核与像均为子模，以及代数闭域上对任意 $\varphi \in \operatorname{End}_R(S)$ 取特征值 $\lambda \in k$ 使 $\varphi - \lambda\,\mathrm{id}_S$ 不可逆）仅依赖模的单性，由 $k[G]$-模原样推广至任意结合环上的单左 $R$-模即得。 $\blacksquare$

环 $R$ 称为**半单环**（semisimple ring），若左正则模 ${}_R R$ 是半单模。此时每个左 $R$-模都是自由模的商，从而半单。

> [!IMPORTANT] 引理 4.21
> (1) $\varphi \mapsto \varphi(1)$ 是环同构 $\operatorname{End}_R({}_R R) \cong R^{\mathrm{op}}$。(2) 对左模 $S$，$\operatorname{End}_R(S^{\oplus n}) \cong M_n(\operatorname{End}_R(S))$。(3) 对除环 $D$，转置给出环同构 $M_n(D)^{\mathrm{op}} \cong M_n(D^{\mathrm{op}})$。

**证明.** (1) $R$-线性映射满足 $\varphi(x) = x\varphi(1)$，由 $\varphi(1)$ 决定；右乘 $\rho_a(x) = xa$ 满足 $\rho_a \circ \rho_b = \rho_{ba}$。(2) 按分量把自同态写成 $n \times n$ 矩阵。(3) 逐项核对 $(BA)^{T} = A^{T} \circ B^{T}$，其中 $\circ$ 表示 $M_n(D^{\mathrm{op}})$ 中的乘法。 $\blacksquare$

> [!IMPORTANT] 定理 4.22（Artin–Wedderburn 结构定理）
> 环 $R$ 是半单环当且仅当存在除环 $D_1, \dots, D_r$ 与正整数 $n_1, \dots, n_r$ 使
>
> $$
> R \cong M_{n_1}(D_1) \times \cdots \times M_{n_r}(D_r).
> $$
>
>   此时 $r$ 等于单左 $R$-模的同构类个数；若 $S_i$ 是第 $i$ 类单模，则 $D_i \cong \operatorname{End}_R(S_i)^{\mathrm{op}}$，$n_i$ 是 $S_i$ 作为 $\operatorname{End}_R(S_i)$ 上向量空间的维数。特别地，$(n_i, D_i)$ 在相差次序与同构的意义下由 $R$ 唯一确定。

**证明.** ($\Leftarrow$) 有限积的情形逐因子处理，只需看 $M_n(D)$。令 $L_j$ 为仅第 $j$ 列非零的矩阵之集，则 $M_n(D) = L_1 \oplus \cdots \oplus L_n$，且 $L_j$ 同构于列向量模 $D^n$。$D^n$ 是单模：对 $v \ne 0$ 取 $v_l \ne 0$，矩阵 $E_{il} v_l^{-1}$ 把 $v$ 变为第 $i$ 个标准基向量，故 $M_n(D) v = D^n$。

  ($\Rightarrow$) 设 ${}_R R = \bigoplus_{\lambda \in \Lambda} T_\lambda$ 为单子模的直和。$1$ 只有有限个非零分量，落在一个有限子和中，而 $R = R \cdot 1$，故 $\Lambda$ 有限。把同构的 $T_\lambda$ 归并，得 ${}_R R \cong S_1^{n_1} \oplus \cdots \oplus S_r^{n_r}$，$S_i$ 两两不同构。由引理 4.20，不同类之间的 $\operatorname{Hom}$ 为零，且 $E_i = \operatorname{End}_R(S_i)$ 为除环；由引理 4.21(1)(2)，
  
$$
R^{\mathrm{op}} \cong \operatorname{End}_R(R) \cong \prod_{i=1}^r M_{n_i}(E_i),
$$

  再由 (3) 得 $R \cong \prod_i M_{n_i}(E_i^{\mathrm{op}})$。每个单模 $S = Rs$ 是 $R$ 的商，$R \to S$ 在某个 $S_i$ 上非零，由 Schur 引理 $S \cong S_i$，故 $r$ 是单模类数。唯一性：由上一段，$M_n(D)$ 的单模只有 $D^n$。其自同态环是右乘给出的 $D^{\mathrm{op}}$：若 $f$ 为自同态，则 $f(e_1) = f(E_{11}e_1) = E_{11}f(e_1)$，可记 $f(e_1) = e_1 d$；每个 $v \in D^n$ 可写成 $v = Ae_1$（$A$ 的第一列为 $v$），故 $f(v) = Af(e_1) = vd$。$D^n$ 作为右 $D$-向量空间的维数为 $n$；积 $\prod_i M_{n_i}(D_i)$ 的单模恰为某一个因子的单模。 $\blacksquare$

> [!IMPORTANT] 推论 4.23
> 设 $k$ 代数闭，$A$ 为有限维半单 $k$-代数，则 $A \cong \prod_{i=1}^r M_{d_i}(k)$，其中 $d_i$ 是单模的维数，$\dim_k A = \sum_i d_i^2$，$r = \dim_k Z(A)$。对任意域上的有限维代数 $A$，$A/J(A)$ 是半单的。

**证明.** 代数闭域上的有限维除代数 $D$ 等于 $k$：对 $\alpha \in D$，交换子代数 $k[\alpha]$ 是有限维整环从而是 $k$ 的有限扩域，故 $\alpha \in k$。由 $Z(M_d(k)) = k$ 得 $r = \dim Z(A)$。对最后一句：$\bar A = A/J(A)$ 的极大左理想对应于 $A$ 中的极大左理想（它们都含 $J(A)$），故 $J(\bar A) = 0$。由维数有限，$0$ 是有限个极大左理想 ${\mathfrak{m}}_1, \dots, {\mathfrak{m}}_s$ 之交，于是 $\bar A \to \bigoplus_l \bar A/{\mathfrak{m}}_l$ 是单射，$\bar A$ 是半单模的子模，从而半单。 $\blacksquare$

#### 例 4.24（群代数与三个宇宙中的半单代数）

  (1) 当 $\operatorname{char} k \nmid |G|$ 时群代数 $k[G]$ 半单（Maschke 定理，第 3.1 节）。${\mathbb{C}}[S_3]$ 有平凡、符号与二维标准表示三个单模，故 ${\mathbb{C}}[S_3] \cong {\mathbb{C}} \times {\mathbb{C}} \times M_2({\mathbb{C}})$，$6 = 1 + 1 + 2^2$。 (2) 除环不必是基域：${\mathbb{R}}[x]/(x^3 - 1) \cong {\mathbb{R}} \times {\mathbb{C}}$。 (3) 对 $f = \prod_i p_i^{e_i} \in k[x]$，由中国剩余定理 $k[x]/(f) \cong \prod_i k[x]/(p_i^{e_i})$，它半单当且仅当所有 $e_i = 1$（$e_i \ge 2$ 时出现非零幂零元，$J \ne 0$）；几何上这是有限个点组成的约化簇的坐标环。 (4) $n \ge 2$ 时 $T_n(k)$ 不半单，$T_n(k)/J(T_n(k)) \cong k^n$。

定理 4.22 表明，$M_n(D)$ 与除环 $D$ 虽不同构（$n \ge 2$），但各自恰有一个单模且其模范畴等价。一般环之间模范畴的等价性由 Morita 理论刻画。

> [!NOTE] 定义 4.25（Morita 等价与投射生成元）
> 称环 $R$ 与 $S$ **Morita 等价**（Morita equivalent，记作 $R \sim_M S$），若左模范畴等价：$R\text{-}{\mathbf{Mod}} \simeq S\text{-}{\mathbf{Mod}}$。左 $R$-模 $P$ 称为**投射生成元**（progenerator），若 $P$ 是有限生成投射模（第 5.2 节）且 ${}_R R$ 同构于某个 $P^{\oplus m}$ 的直和项（即 $P$ 生成 $R\text{-}{\mathbf{Mod}}$）。

> [!IMPORTANT] 定理 4.26（Morita 等价定理）
> 对环 $R, S$，以下条件等价：
>
> 1. $R$ 与 $S$ Morita 等价（$R\text{-}{\mathbf{Mod}} \simeq S\text{-}{\mathbf{Mod}}$）；
> 2. 存在 $R\text{-}{\mathbf{Mod}}$ 中的投射生成元 $P$ 使 $S \cong \operatorname{End}_R(P)^{\mathrm{op}}$；
> 3. 存在双模 ${}_R P_S$ 与 ${}_S Q_R$ 使 $P \otimes_S Q \cong R$（作为 $(R, R)$-双模）且 $Q \otimes_R P \cong S$（作为 $(S, S)$-双模），此时 $Q \otimes_R -$ 与 $P \otimes_S -$ 互为拟逆等价。
>
>   特别地，取 $P = R^n$ 立得对一切 $n \ge 1$ 皆有 $R \sim_M M_n(R)$。

**证明要点.** (1) $\Rightarrow$ (2)：设 $F \colon S\text{-}{\mathbf{Mod}} \xrightarrow{\sim} R\text{-}{\mathbf{Mod}}$ 为范畴等价，令 $P = F({}_S S)$。由于“有限生成投射生成元”可完全用 $\operatorname{Hom}$ 保持余积、满射提升等范畴性质刻画，$P$ 继承 ${}_S S$ 的该性质；再由引理 4.21(1) 得 $S \cong \operatorname{End}_S({}_S S)^{\mathrm{op}} \cong \operatorname{End}_R(P)^{\mathrm{op}}$。(2) $\Rightarrow$ (3)：由 $p \cdot s \coloneqq s(p)$ 将 $P$ 视为 $(R, S)$-双模 ${}_R P_S$，并令 $Q = \operatorname{Hom}_R(P, R)$，以 $(s \cdot f)(p) \coloneqq f(s(p))$ 与 $(f \cdot r)(p) \coloneqq f(p)r$ 赋予其 $(S, R)$-双模结构 ${}_S Q_R$；由求值映射与对偶基分别构造双模同构 $P \otimes_S Q \xrightarrow{\sim} R$（满射因 $P$ 是生成元）与 $Q \otimes_R P \xrightarrow{\sim} \operatorname{End}_R(P)^{\mathrm{op}} \cong S$（因 $P$ 有限生成投射）。(3) $\Rightarrow$ (1) 由张量积结合律直接得到。 $\blacksquare$

Morita 等价保持中心（$Z(R) \cong \operatorname{End}(\mathrm{id}_{R\text{-}{\mathbf{Mod}}}) \cong Z(S)$，故两个交换环 Morita 等价当且仅当同构）、双边理想格、半单性、Noether/Artin 性、整体同调维数、代数 $K$-群（第 5.3 节）以及 Hochschild 上同调（第 6.2 节）。由定理 4.26，单 Artin 环 $M_n(D)$ 总是 Morita 等价于除环 $D$。

### 4.2.2 中心单代数、四元数代数与 Brauer 群

本小节 $k$ 为域，代数均指有限维 $k$-代数。

> [!NOTE] 定义 4.27（中心单代数）
> $k$-代数 $A$ 称为**中心单代数**（central simple algebra），若其中心 $Z(A) = k$ 且 $A$ 的双边理想只有 $0$ 与 $A$。

单代数 $A$ 是半单的：取极小左理想 $S$，则 $\sum_{a \in A} Sa$ 是非零双边理想，故等于 $A$；而每个 $Sa$ 是 $S$ 在右乘 $a$ 下的像，为 $0$ 或同构于 $S$。于是由定理 4.22，$A \cong M_n(D)$，$D$ 为除代数，且 $Z(A) = Z(D)$；$A$ 中心单当且仅当 $D$ 是中心除代数。

> [!IMPORTANT] 定理 4.28（中心单代数的基本性质）
> 设 $A, B$ 为中心单 $k$-代数。
>
> 1. $A \otimes_k B$ 是中心单 $k$-代数；对任意扩域 $L/k$，$A \otimes_k L$ 是中心单 $L$-代数。
> 2. $a \otimes b \mapsto (x \mapsto axb)$ 给出同构 $A \otimes_k A^{\mathrm{op}} \cong \operatorname{End}_k(A) \cong M_m(k)$，$m = \dim_k A$。
> 3. $\dim_k A$ 是平方数。
> 4. （Skolem–Noether）若 $C$ 为单 $k$-代数，$f, g : C \to A$ 为代数同态，则有 $u \in A^\times$ 使 $f(c) = u \, g(c) \, u^{-1}$ 对一切 $c \in C$ 成立。特别地 $\operatorname{Aut}_k(M_n(k)) = \mathrm{PGL}_n(k)$。

**证明要点.** (1) 中心：取 $B$ 的 $k$-基 $\{f_l\}$，$A \otimes B$ 的元素唯一地写成 $\sum_l a_l \otimes f_l$；与 $A \otimes 1$ 交换迫使 $a_l \in Z(A) = k$，再与 $1 \otimes B$ 交换得中心为 $k \otimes Z(B) = k$；以 $L$ 代替 $B$，同样得 $Z(A \otimes_k L) = L$。单性：更一般地，设 $C$ 为单 $k$-代数（$C = A$ 或 $C = L$），$B$ 为中心单代数，证明 $C \otimes_k B$ 是单的。取 $C$ 的 $k$-基 $\{e_i\}$，元素唯一地写成 $\sum_i e_i \otimes b_i$。设 $I \ne 0$ 为理想，取 $I$ 中非零系数个数最少的非零元素，记其非零系数的指标集为 $T$，固定 $i_0 \in T$。$I$ 中指标集含于 $T$ 的元素在 $i_0$ 处的系数构成 $B$ 的非零双边理想，故含 $1$；取这样的 $\beta = \sum_i e_i \otimes b_i$ 使 $b_{i_0} = 1$。对 $b \in B$，$(1 \otimes b)\beta - \beta(1 \otimes b) = \sum_i e_i \otimes (bb_i - b_ib)$ 在 $i_0$ 处系数为零，由极小性它为零，故诸 $b_i \in Z(B) = k$，$\beta = c \otimes 1$，$c \ne 0$。由 $C$ 的单性有 $1 = \sum_l x_l c y_l$，于是 $1 \otimes 1 = \sum_l (x_l \otimes 1)\beta(y_l \otimes 1) \in I$。(2) 由 (1) 左边是单代数，该同态为单射；两边维数都是 $m^2$。(3) $A \otimes_k \bar k$ 是 $\bar k$ 上的中心单代数，由推论 4.23 同构于某个 $M_n(\bar k)$。(4) 先设 $A = M_n(k)$：$f, g$ 在 $k^n$ 上给出两个维数相同的 $C$-模结构，单代数的模由维数决定，二者之间的模同构 $u$ 满足 $f(c)u = ug(c)$。一般情形对 $f \otimes 1, g \otimes 1 : C \otimes A^{\mathrm{op}} \to A \otimes A^{\mathrm{op}} \cong M_m(k)$ 应用前一情形（$C \otimes A^{\mathrm{op}}$ 由 (1) 的论证是单代数），再取 $1 \otimes A^{\mathrm{op}}$ 的中心化子 $A \otimes 1$ 回到 $A$。 $\blacksquare$

> [!NOTE] 定义 4.29（Brauer 群）
> 中心单 $k$-代数 $A, B$ 称为**相似**（similar），若存在 $m, n$ 使 $A \otimes_k M_m(k) \cong B \otimes_k M_n(k)$；由 Artin–Wedderburn 定理的唯一性，这等价于 $A \cong M_s(D)$、$B \cong M_t(D')$ 中的中心除代数 $D \cong D'$。相似类之集在 $[A][B] = [A \otimes_k B]$ 下构成交换群，单位元为 $[k]$，$[A]^{-1} = [A^{\mathrm{op}}]$（定理 4.28(2)），称为 $k$ 的 **Brauer 群**（Brauer group），记作 $\operatorname{Br}(k)$。

> [!NOTE] 定义 4.30（四元数代数）
> 设 $\operatorname{char} k \ne 2$，$a, b \in k^\times$。**四元数代数**（quaternion algebra）$(a, b)_k$ 是以 $1, i, j, ij$ 为基的 $k$-代数，乘法由
>
> $$
> i^2 = a, \qquad j^2 = b, \qquad ij = -ji
> $$
>
>   决定。对 $x = w + x_1 i + x_2 j + x_3 ij$，令 $\bar x = w - x_1 i - x_2 j - x_3 ij$，$\operatorname{N}(x) = x \bar x$。

这样的结合代数存在：令 $\Lambda = k[t]/(t^2 - a)$，在 $M_2(\Lambda)$ 中取 $i = \left(\begin{smallmatrix} t & 0 \\ 0 & -t \end{smallmatrix}\right)$、$j = \left(\begin{smallmatrix} 0 & b \\ 1 & 0 \end{smallmatrix}\right)$，则 $i^2 = a$、$j^2 = b$、$ij = -ji$，且 $1, i, j, ij$ 在 $k$ 上线性无关，其 $k$-线性张成对乘法封闭，即为 $(a, b)_k$。

> [!IMPORTANT] 命题 4.31（四元数代数的二择一）
> $(a, b)_k$ 是 $4$ 维中心单代数，且
>
> $$
> \begin{gathered}
> \operatorname{N}(x) = w^2 - a x_1^2 - b x_2^2 + ab \, x_3^2 \in k, \\
>     \operatorname{N}(xy) = \operatorname{N}(x)\operatorname{N}(y).
> \end{gathered}
> $$
>
>   若二次型 $\operatorname{N}$ 只在 $x = 0$ 处为零，则 $(a, b)_k$ 是除代数；否则 $(a, b)_k \cong M_2(k)$。

**证明.** 在基元上核对 $\overline{xy} = \bar y \bar x$（如 $\overline{ij} = -ij = ji = (-j)(-i) = \bar j \, \bar i$），并直接计算 $x \bar x$：交叉项因 $ij = -ji$ 两两抵消，$(ij)^2 = -ab$。于是 $\operatorname{N}(xy) = xy\bar y \bar x = \operatorname{N}(y) \, x \bar x = \operatorname{N}(x)\operatorname{N}(y)$。

  中心单性：记 $c_u(x) = uxu^{-1}$。$c_i$ 固定 $1, i$ 而把 $j, ij$ 变号，$c_j$ 固定 $1, j$ 而把 $i, ij$ 变号。若 $x$ 与 $i, j$ 都交换，则 $x - c_i(x) = 2(x_2 j + x_3 ij) = 0$、$x - c_j(x) = 2(x_1 i + x_3 ij) = 0$，由 $\operatorname{char} k \ne 2$ 得 $x_1 = x_2 = x_3 = 0$，故 $Z = k$。若 $I$ 为非零双边理想，$0 \ne x \in I$，则
  
$$
\tfrac14 \bigl( x + c_i(x) + c_j(x) + c_{ij}(x) \bigr) = w \in I;
$$

  把 $x$ 换成 $x i^{-1}, x j^{-1}, x (ij)^{-1}$，可依次使 $x_1, x_2, x_3$ 成为标量部分，故 $I$ 含非零标量，$I = (a, b)_k$。

  二择一：若 $\operatorname{N}$ 无非平凡零点，则 $x \ne 0$ 时 $x^{-1} = \bar x / \operatorname{N}(x)$。若 $\operatorname{N}(x) = 0$ 而 $x \ne 0$，则 $x \bar x = 0$ 且 $\bar x \ne 0$，$x$ 是零因子，$(a, b)_k$ 不是除代数。由 Artin–Wedderburn 定理 $(a, b)_k \cong M_n(D)$，$4 = n^2 \dim_k D$ 且 $n > 1$，只能 $n = 2$、$D = k$。 $\blacksquare$

#### 例 4.32（四元数代数的典型例子）

  (1) Hamilton 四元数 $\mathbb{H} = (-1, -1)_{\mathbb{R}}$ 的范数 $w^2 + x_1^2 + x_2^2 + x_3^2$ 正定，故 $\mathbb{H}$ 是除代数；同理 $(-1, -1)_{\mathbb{Q}}$ 是除代数。 (2) $(1, b)_k \cong M_2(k)$：$\operatorname{N}(1 + i) = 0$。具体地，$i \mapsto \left(\begin{smallmatrix} 1 & 0 \\ 0 & -1 \end{smallmatrix}\right)$、$j \mapsto \left(\begin{smallmatrix} 0 & b \\ 1 & 0 \end{smallmatrix}\right)$ 给出同构。 (3) 一切 $(a, b)_{\mathbb{C}}$ 都分裂，$\mathbb{H} \otimes_{\mathbb{R}} {\mathbb{C}} \cong M_2({\mathbb{C}})$。 (4) 可以证明 $(a, b)_k \cong M_2(k)$ 当且仅当二次曲线 $aX^2 + bY^2 = Z^2$ 有非平凡的 $k$-点；当 $a$ 不是平方时，这又等价于 $b$ 是 $k(\sqrt a)/k$ 的范数。

> [!IMPORTANT] 定理 4.33（若干域的 Brauer 群）
> (1) 若 $k$ 代数闭，则 $\operatorname{Br}(k) = 0$；特别地 $\operatorname{Br}({\mathbb{C}}) = 0$。(2)（Wedderburn 小定理）有限除环都是交换的，因而 $\operatorname{Br}({\mathbb{F}}_q) = 0$。(3)（Frobenius）${\mathbb{R}}$ 上的有限维除代数只有 ${\mathbb{R}}, {\mathbb{C}}, \mathbb{H}$，其中以 ${\mathbb{R}}$ 为中心的是 ${\mathbb{R}}$ 与 $\mathbb{H}$；因而 $\operatorname{Br}({\mathbb{R}}) = \{[{\mathbb{R}}], [\mathbb{H}]\} \cong {\mathbb{Z}}/2$。

**证明要点.** (1) 见推论 4.23 的证明。(2) 设 $D$ 为有限除环，中心 $F = {\mathbb{F}}_q$，$\dim_F D = n^2$。$D$ 的极大子域都是 $F$ 的 $n$ 次扩张（这一步用到中心单代数的双中心化子定理），从而都同构于 ${\mathbb{F}}_{q^n}$，由 Skolem–Noether 定理它们彼此共轭；每个元素都落在某个极大子域 $L$ 的共轭中，于是 $D^\times = \bigcup_u u L^\times u^{-1}$。但有限群不能是一个真子群全体共轭之并：共轭至多有指数个，且都含单位元，并集的元素个数小于群的阶。故 $L = D$。(3) 证明从略；关键步骤是：中心为 ${\mathbb{R}}$ 的非交换除代数 $D$ 含子域 ${\mathbb{C}}$，由 Skolem–Noether 定理有 $j \in D$ 使 $jzj^{-1} = \bar z$（$z \in {\mathbb{C}}$），进而 $D = {\mathbb{C}} \oplus {\mathbb{C}} j$ 且 $j^2 \in {\mathbb{R}}_{<0}$，即 $D \cong \mathbb{H}$。 $\blacksquare$

> **注 4.34**：
  对一般的域有 $\operatorname{Br}(k) \cong H^2(\operatorname{Gal}(k^{\mathrm{s}}/k), (k^{\mathrm{s}})^\times)$，$k^{\mathrm{s}}$ 为可分闭包；由此 $\operatorname{Br}(k)$ 总是挠群。这一描述使 Brauer 群成为类域论中的核心对象，例如 $\operatorname{Br}({\mathbb{Q}}_p) \cong {\mathbb{Q}}/{\mathbb{Z}}$。

定理 4.33(3) 中的 Frobenius 定理假定了乘法结合律。若放宽结合律而仅要求存在正定可乘范数，则恰好再多出一个 $8$ 维结构。对带对合 $x \mapsto \bar x$ 的实代数 $A$，**Cayley–Dickson 倍增构造**在 $A \oplus A$ 上定义乘法 $(a, b)(c, d) \coloneqq (ac - \bar d b, da + b\bar c)$ 与对合 $\overline{(a, b)} \coloneqq (\bar a, -b)$。从 ${\mathbb{R}}$ 出发逐次倍增得到 ${\mathbb{R}} \subset {\mathbb{C}} \subset \mathbb{H} \subset \mathbb{O}$，其中 $8$ 维代数 $\mathbb{O}$ 称为**八元数代数**（octonion algebra）。每倍增一次便失去一条代数律：${\mathbb{C}}$ 失去全序，$\mathbb{H}$ 失去交换律，$\mathbb{O}$ 失去结合律但仍为**交错代数**（任意两元生成结合子代数，满足 $x(xy) = x^2 y$ 与 $(yx)x = yx^2$），其正定范数 $N(x) = x\bar x$ 仍满足 $N(xy) = N(x)N(y)$（对应第 1.2 节 $3$-重 Pfister 型的八平方恒等式）；再次倍增得到的 $16$ 维十六元数则出现零因子。

> [!IMPORTANT] 定理 4.35（Hurwitz 1, 2, 4, 8 定理）
> 若有限维含幺实代数 $A$（不必结合）配备正定二次范数 $N$ 满足 $N(xy) = N(x)N(y)$（**赋范可除代数**，normed division algebra），则 $A$ 同构于 ${\mathbb{R}}, {\mathbb{C}}, \mathbb{H}, \mathbb{O}$ 之一，其维数必为 $1, 2, 4, 8$。

**证明要点.** 设 $n = \dim_{\mathbb{R}} A \ge 2$，令 $V = 1^\perp$（$\dim V = n - 1$）。由 $N(xy) = N(x)N(y)$ 极化可知，对纯虚元 $v \in V$，左乘算子 $L_v \in \operatorname{End}_{\mathbb{R}}(A)$ 满足 $L_v^* = -L_v$ 且 $L_v^2 = -N(v)\mathrm{id}_A$。由 Clifford 代数的泛性质（第 1.3 节定义 1.54），$A$ 成为 $\operatorname{C\ell}_{n-1} = \operatorname{C\ell}({\mathbb{R}}^{n-1}, -\|v\|^2)$ 的 $n$ 维实表示。由 $\operatorname{C\ell}_{n-1}$ 的结构分类（周期 $8$），其最小非零实表示维数随 $n$ 呈指数增长（$n > 8$ 时恒严格大于 $n$），迫使 $n \in \{1, 2, 4, 8\}$；逐维验证乘法表即得 ${\mathbb{R}}, {\mathbb{C}}, \mathbb{H}, \mathbb{O}$。 $\blacksquare$

若连可乘范数也去掉，仅要求有限维实可除代数，Adams 借代数拓扑中的 Hopf 不变量为 $1$ 问题仍证明维数只能是 $1, 2, 4, 8$（对应可平行化球面 $S^0, S^1, S^3, S^7$，见卷五·第 10 章）。

在另一方向上，将域上的中心单代数（定理 4.28(2)）推广到任意交换环 $R$ 上，便得到 Azumaya 代数。

> [!NOTE] 定义 4.36（Azumaya 代数与交换环的 Brauer 群）
> 设 $R$ 为交换环。$R$-代数 $A$ 称为 **Azumaya 代数**（Azumaya algebra），若：(1) $A$ 是有限生成、投射且忠实的 $R$-模；(2) 典范 $R$-代数同态 $\Phi \colon A \otimes_R A^{\mathrm{op}} \to \operatorname{End}_R(A)$，$a \otimes b \mapsto (x \mapsto axb)$，为同构。

等价地，有限生成投射 $R$-模上的代数 $A$ 是 Azumaya 代数，当且仅当对 $R$ 的每个极大理想 ${\mathfrak{m}}$，纤维 $A \otimes_R (R/{\mathfrak{m}})$ 是剩余域 $R/{\mathfrak{m}}$ 上的中心单代数（亦等价于存在忠实平坦 étale 覆盖 $R \to S$ 使 $A \otimes_R S \cong \operatorname{End}_S(P)$）。特别地，对任意有限生成忠实投射 $R$-模 $P$，$\operatorname{End}_R(P)$ 都是 Azumaya 代数。将 Azumaya 代数按等价关系 $A \sim B \iff A \otimes_R \operatorname{End}_R(P) \cong B \otimes_R \operatorname{End}_R(Q)$（本质即 $R$-线性 Morita 等价）分类，在张量积下构成交换环的 **Brauer 群** $\operatorname{Br}(R)$（逆元为 $[A^{\mathrm{op}}]$），它推广了域的 Brauer 群，并在概形上推广为嵌入 étale 上同调群 $H^2_{\text{ét}}(X, {\mathbb{G}_m})$ 的几何 Brauer 群。

### 4.2.3 路代数、箭图表示与 Krull–Schmidt 定理

> [!NOTE] 定义 4.37（箭图与路代数）
> **箭图**（quiver）$Q = (Q_0, Q_1, s, t)$ 由有限顶点集 $Q_0 = \{1, \dots, n\}$、有限箭头集 $Q_1$ 以及始点与终点映射 $s, t : Q_1 \to Q_0$ 组成。长度 $m \ge 1$ 的路是箭头序列 $p = \alpha_m \cdots \alpha_1$，满足 $t(\alpha_l) = s(\alpha_{l+1})$，记 $s(p) = s(\alpha_1)$、$t(p) = t(\alpha_m)$；每个顶点 $i$ 另有长度为零的平凡路 $e_i$，$s(e_i) = t(e_i) = i$。**路代数**（path algebra）$kQ$ 是以全体路为基的 $k$-向量空间，基元的乘积为：若 $t(p') = s(p)$，则 $p \cdot p'$ 是先走 $p'$ 再走 $p$ 的拼接路，否则为 $0$（与映射复合的次序一致）。

$e_i$ 是两两正交的幂等元，$1 = \sum_i e_i$；$kQ$ 有限维当且仅当 $Q$ 无有向圈。一个顶点一个环的箭图给出 $k[T]$，一个顶点 $r$ 个环给出自由代数 $k\langle T_1, \dots, T_r \rangle$。对线性定向的 $A_n$ 箭图 $1 \to 2 \to \cdots \to n$，从 $i$ 到 $j$ 的路当 $i \le j$ 时恰有一条，把它映为矩阵单位 $E_{ji}$ 给出 $kQ$ 与下三角矩阵代数的同构，后者又经反序置换矩阵共轭同构于 $T_n(k)$。

> [!NOTE] 定义 4.38（箭图表示）
> $Q$ 的 $k$-**表示**（representation）$V$ 由每个顶点 $i$ 处的有限维向量空间 $V_i$ 与每个箭头 $\alpha$ 处的线性映射 $V_\alpha : V_{s(\alpha)} \to V_{t(\alpha)}$ 组成；态射 $\varphi : V \to W$ 是一族线性映射 $\varphi_i : V_i \to W_i$，满足 $W_\alpha \varphi_{s(\alpha)} = \varphi_{t(\alpha)} V_\alpha$。它们构成 $k$-线性范畴 ${\mathbf{Rep}}_k(Q)$。$\underline{\dim}\, V = (\dim V_1, \dots, \dim V_n)$ 称为**维数向量**（dimension vector）；$S(i)$ 表示在顶点 $i$ 处取空间 $k$、其余顶点处均为零空间，且对全体箭头 $\alpha \in Q_1$ 均取零映射 $S(i)_\alpha = 0$ 的单表示。表示称为**不可分解的**（indecomposable），若它非零且不同构于两个非零表示的直和。

函子 $V \mapsto \bigoplus_i V_i$（路 $\alpha_m \cdots \alpha_1$ 作用为 $V_{\alpha_m} \circ \cdots \circ V_{\alpha_1}$，$e_i$ 作用为到 $V_i$ 的投影）与 $M \mapsto (e_i M)_i$ 互为拟逆，给出 ${\mathbf{Rep}}_k(Q)$ 与有限维左 $kQ$-模范畴的等价（卷一·第 3 章）。

> [!IMPORTANT] 引理 4.39（Fitting 引理）
> 设 $A$ 为 $k$-代数，$V$ 为不可分解 $A$-模且 $\dim_k V < \infty$。则 $V$ 的每个自同态或幂零或可逆，且 $\operatorname{End}_A(V)$ 是局部环：不可逆元全体构成理想。

**证明.** 对 $\varphi \in \operatorname{End}_A(V)$，像链 $\operatorname{im}\varphi^m$ 与核链 $\operatorname{ker}\varphi^m$ 在 $m = N$ 充分大时稳定，且 $V = \operatorname{im}\varphi^N \oplus \operatorname{ker}\varphi^N$：$\varphi^N$ 在 $\operatorname{im}\varphi^N$ 上是双射，故二者交为零，而维数之和为 $\dim V$。$V$ 不可分解迫使其一为零：$\operatorname{ker}\varphi^N = 0$ 时 $\varphi$ 可逆，$\operatorname{im}\varphi^N = 0$ 时 $\varphi$ 幂零。若 $\theta_1, \theta_2$ 都不可逆而 $\theta = \theta_1 + \theta_2$ 可逆，则 $\theta^{-1}\theta_1 + \theta^{-1}\theta_2 = 1$，两项都不可逆从而幂零；但 $\theta^{-1}\theta_1 = 1 - \theta^{-1}\theta_2$ 是 $1$ 减去幂零元，可逆，矛盾。故不可逆元对加法封闭；又不可逆的 $\theta$ 不是双射，$\psi\theta$ 与 $\theta\psi$ 也都不是双射，故不可逆元全体是理想。 $\blacksquare$

> [!IMPORTANT] 定理 4.40（Krull–Schmidt 定理）
> 设 $A$ 为 $k$-代数。每个有限维 $A$-模都可分解为有限个不可分解模的直和，且分解在相差同构与次序的意义下唯一。特别地，对任意有限箭图 $Q$，${\mathbf{Rep}}_k(Q)$ 中对象的同构类由其不可分解直和项的重数完全决定。

**证明要点.** 存在性对维数归纳。唯一性：设 $V = V_1 \oplus \cdots \oplus V_m = V'_1 \oplus \cdots \oplus V'_n$，记 $\iota_s, \pi_s$ 与 $\iota'_s, \pi'_s$ 为相应的嵌入与投影。在 $V_1$ 上 $\sum_s \pi_1 \iota'_s \pi'_s \iota_1 = \mathrm{id}_{V_1}$，由引理 4.39 某一项可逆，不妨是 $s = 1$；于是 $\pi'_1 \iota_1 : V_1 \to V'_1$ 是可裂单射，$V'_1$ 不可分解迫使它为同构。再验证复合 $\bigoplus_{j > 1} V_j \to V \to \bigoplus_{j > 1} V'_j$ 是单射从而是同构，对 $m$ 归纳。 $\blacksquare$

> [!IMPORTANT] 命题 4.41（Euler 型与遗传性）
> 在 ${\mathbb{Z}}^n$ 上定义 **Euler 型**（Euler form）与 **Tits 型**（Tits form）
>
> $$
> \begin{gathered}
> \langle x, y \rangle = \sum_{i \in Q_0} x_i y_i - \sum_{\alpha \in Q_1} x_{s(\alpha)} y_{t(\alpha)}, \\
>     q_Q(x) = \langle x, x \rangle,
> \end{gathered}
> $$
>
>   以及对称化 $(x, y) = \langle x, y \rangle + \langle y, x \rangle$。则对任意有限维表示 $X, Y$，$\operatorname{Ext}^m_{kQ}(X, Y) = 0$（$m \ge 2$），且
>
> $$
> \dim \operatorname{Hom}(X, Y) - \dim \operatorname{Ext}^1(X, Y) = \langle \underline{\dim}\, X, \underline{\dim}\, Y \rangle.
> $$

**证明要点.** $P_i = kQ e_i$（以 $i$ 为始点的路张成）是 $kQ$ 的直和项从而投射，且 $\operatorname{Hom}(P_i, Y) \cong e_i Y = Y_i$。每个表示 $X$ 有**标准分解**（standard resolution）
  
$$
\begin{aligned}
      0 \to{} & \textstyle\bigoplus_{\alpha \in Q_1} P_{t(\alpha)} \otimes_k X_{s(\alpha)} \\
      \xrightarrow{f}{} & \textstyle\bigoplus_{i \in Q_0} P_i \otimes_k X_i \xrightarrow{g} X \to 0,
    \end{aligned}
$$

  其中 $g(p \otimes x) = px$，$f(p \otimes x) = p\alpha \otimes x - p \otimes \alpha x$（第一项在第 $s(\alpha)$ 个分量，第二项在第 $t(\alpha)$ 个分量）。对路长度归纳可验证其正合，这是长度为 $1$ 的投射分解；用 $\operatorname{Hom}(-, Y)$ 作用，$\operatorname{Hom}(P_i \otimes X_i, Y) \cong \operatorname{Hom}_k(X_i, Y_i)$，比较维数即得公式。 $\blacksquare$

对称化型 $(\cdot, \cdot)$ 与定向无关。若 $Q$ 没有环（从顶点到自身的箭头），其矩阵为 $2I - R$，$R$ 为底图 $\Gamma$ 的邻接矩阵（$r_{ij}$ 为连接 $i, j$ 的边数），于是 $q_Q(x) = \sum_i x_i^2 - \sum_{\text{边 } i - j} x_i x_j$ 只依赖于 $\Gamma$，记作 $q_\Gamma$。

#### 例 4.42（$A_2$ 与矩阵的秩标准形）

  $A_2$ 箭图 $1 \to 2$ 的表示就是线性映射 $A : V \to W$。取 $V = \operatorname{ker} A \oplus V'$、$W = \operatorname{im} A \oplus W'$，令 $r = \operatorname{rank} A$，则
  
$$
\begin{aligned}
      (V \xrightarrow{A} W) \cong{} & (k \to 0)^{\oplus(\dim V - r)} \oplus (k \xrightarrow{1} k)^{\oplus r} \\
      & \oplus (0 \to k)^{\oplus(\dim W - r)}.
    \end{aligned}
$$

  故 $A_2$ 恰有三个不可分解表示，维数向量为 $(1,0), (1,1), (0,1)$；维数向量为 $(m, n)$ 的表示同构类由 $r \in \{0, \dots, \min(m, n)\}$ 分类。这正是 $\mathrm{GL}_n(k) \times \mathrm{GL}_m(k)$ 作用下 $n \times m$ 矩阵的秩标准形。

### 4.2.4 Tits 型、Gabriel 定理与反射函子

> [!NOTE] 定义 4.43（Dynkin 图与根）
> 设 $\Gamma$ 为无环（可有重边）的有限连通图，顶点为 $1, \dots, n$。若 $q_\Gamma$ 在 ${\mathbb{R}}^n$ 上正定，称 $\Gamma$ 为 **Dynkin 图**（Dynkin diagram）。此时 $\Phi = \{x \in {\mathbb{Z}}^n : q_\Gamma(x) = 1\}$ 的元素称为**根**（root），坐标全非负的根称为正根，其集合记为 $\Phi^+$；$e_i$ 称为单根，$s_i(x) = x - (x, e_i)\, e_i$ 称为单反射。

> [!IMPORTANT] 定理 4.44（Dynkin 图的分类）
> 连通 Dynkin 图恰为 $A_n$（$n \ge 1$）、$D_n$（$n \ge 4$）、$E_6$、$E_7$、$E_8$，即根系理论中单边（simply laced）的 Dynkin 图（见第 13.3 节）。

**证明要点.** 对 $A_n, D_n, E_6, E_7, E_8$ 用顺序主子式（Sylvester 判据）验证正定，例如 $\det(2I - R_{A_n}) = n + 1$。反之，对带二重边的图、圈 $\tilde A_n$ 以及扩展图 $\tilde D_n, \tilde E_6, \tilde E_7, \tilde E_8$，可写出正整数向量 $\delta$ 使 $q(\delta) = 0$（如对圈取 $\delta = (1, \dots, 1)$）；把 $\delta$ 用零延拓可知含它们为子图的图都不是 Dynkin 图，而不含这些子图的连通图恰为 ADE 型。 $\blacksquare$

> [!IMPORTANT] 引理 4.45（Dynkin 图的根）
> 设 $\Gamma$ 为 Dynkin 图。
>
> 1. $\Phi$ 是有限集。
> 2. 每个根或为正根或为负根。
> 3. 每个 $s_i$ 保持 $(\cdot, \cdot)$ 与 $q_\Gamma$，从而置换 $\Phi$；它们生成的 Weyl 群 $W$ 有限。
> 4. Coxeter 元 $c = s_1 s_2 \cdots s_n$ 没有非零不动向量；因此对任意非零 $x \in {\mathbb{N}}^n$，存在 $m$ 使 $c^m x$ 有负坐标。

**证明.** (1) $\Phi$ 由正定二次型下一个有界集中的格点组成。(2) 设根 $x = x^+ - x^-$，$x^\pm \in {\mathbb{N}}^n$ 支集不交且都非零。由 $(y, z) = 2\sum_i y_i z_i - \sum_{\text{边 } i - j} (y_i z_j + y_j z_i)$ 得 $(x^+, x^-) \le 0$；正定整值型在非零整向量上取值至少为 $1$，故
  
$$
1 = q(x) = q(x^+) + q(x^-) - (x^+, x^-) \ge 2,
$$

  矛盾。(3) $(e_i, e_i) = 2$，$s_i$ 是关于 $(\cdot, \cdot)$ 的正交反射。$\Phi$ 含单根从而张成 ${\mathbb{Z}}^n$，$W$ 忠实地置换有限集 $\Phi$，故 $W$ 有限。(4) 若 $cv = v$，则 $s_1 v = s_2 \cdots s_n v$；左边与 $v$ 至多在第 $1$ 个坐标不同，右边与 $v$ 至多在第 $2, \dots, n$ 个坐标不同，故两边都等于 $v$，$(v, e_1) = 0$ 且 $s_2 \cdots s_n v = v$；归纳得 $(v, e_i) = 0$ 对一切 $i$ 成立，由非退化性 $v = 0$。取 $h$ 使 $c^h = 1$，则 $(c - 1)(1 + c + \cdots + c^{h-1}) = 0$ 且 $c - 1$ 是单射，故 $\sum_{m < h} c^m x = 0$；若所有 $c^m x \in {\mathbb{N}}^n$，非负向量之和为零迫使 $x = 0$。 $\blacksquare$

#### 例 4.46（$A_n$ 的根）

  对 $A_n$（底图 $1 - 2 - \cdots - n$），令 $x_0 = x_{n+1} = 0$，则
  
$$
2 q(x) = \sum_{i=0}^{n} (x_{i+1} - x_i)^2.
$$

  $q(x) = 1$ 意味着 $n + 1$ 个整数差中恰有两个为 $\pm 1$、其余为零；又诸差之和为零，故 $x = \pm(e_i + e_{i+1} + \cdots + e_j)$，$1 \le i \le j \le n$。于是 $|\Phi^+| = n(n+1)/2$。$A_3$ 的六个正根为 $100, 010, 001, 110, 011, 111$。

> [!IMPORTANT] 定理 4.47（Gabriel 定理）
> 设 $k$ 代数闭，$Q$ 为有限连通箭图，$\Gamma$ 为其底图。
>
> 1. $Q$ 在同构意义下只有有限个不可分解表示，当且仅当 $\Gamma$ 是 ADE 型 Dynkin 图。
> 2. 此时 $V \mapsto \underline{\dim}\, V$ 给出不可分解表示同构类与正根集 $\Phi^+$ 之间的双射，与 $Q$ 的定向无关。不可分解表示的个数对 $A_n$ 为 $n(n+1)/2$，对 $D_n$ 为 $n(n-1)$，对 $E_6, E_7, E_8$ 分别为 $36, 63, 120$。

结论 (2) 与 (1) 中“$\Leftarrow$”的方向对任意域成立，下面的反射函子证明不用代数闭性。结合 Krull–Schmidt 定理，Dynkin 箭图的维数向量为 $d$ 的表示同构类，与把 $d$ 写成正根之和（计重数、不计次序）的方式一一对应。

> [!NOTE] 定义 4.48（反射函子）
> 若与顶点 $i$ 相连的箭头都指向 $i$，称 $i$ 为**汇点**（sink）；都从 $i$ 出发则称为**源点**（source）。记 $\sigma_i Q$ 为把与 $i$ 相连的箭头全部反向所得的箭图。对汇点 $i$，令 $\phi_i : \bigoplus_{\alpha : j \to i} V_j \to V_i$ 为诸 $V_\alpha$ 之和，定义**反射函子**（reflection functor）$F_i^+ : {\mathbf{Rep}}_k(Q) \to {\mathbf{Rep}}_k(\sigma_i Q)$：$(F_i^+ V)_j = V_j$（$j \ne i$），$(F_i^+ V)_i = \operatorname{ker} \phi_i$，新箭头 $i \to j$ 取为 $\operatorname{ker}\phi_i \hookrightarrow \bigoplus V_j$ 后接到 $V_j$ 的投影。对源点 $i$ 对偶地定义 $F_i^-$，以 $\psi_i : V_i \to \bigoplus_{\alpha : i \to j} V_j$ 的余核代替核。

> [!IMPORTANT] 命题 4.49（反射函子的基本性质）
> 设 $i$ 为 $Q$ 的汇点，$V$ 为不可分解表示。
>
> 1. 或者 $V \cong S(i)$，或者 $\phi_i$ 是满射。
> 2. 若 $\phi_i$ 满，则 $F_i^- F_i^+ V \cong V$，$F_i^+ V$ 不可分解，且 $\underline{\dim}\, F_i^+ V = s_i(\underline{\dim}\, V)$。
> 3. $F_i^+ S(i) = 0$。对源点与 $F_i^-$ 有对偶的结论。

**证明.** (1) 取 $\operatorname{im} \phi_i$ 在 $V_i$ 中的补 $W$。因 $i$ 是汇点，$V = V' \oplus W[i]$，其中 $W[i]$ 是仅在 $i$ 处为 $W$ 的表示，$V'$ 在 $i$ 处为 $\operatorname{im}\phi_i$。$V$ 不可分解，故 $W = 0$（$\phi_i$ 满），或 $V = W[i]$，此时 $\dim W = 1$，$V \cong S(i)$。

  (2) 维数：$\dim \operatorname{ker}\phi_i = \sum_{j \to i} \dim V_j - \dim V_i$（按箭头计重数），而 $(x, e_i) = 2x_i - \sum_{j \to i} x_j$，故新的第 $i$ 个坐标为 $x_i - (x, e_i)$，即 $s_i(x)$ 的第 $i$ 个坐标。$F_i^- F_i^+ V$ 在 $i$ 处为 $\bigl(\bigoplus V_j\bigr)/\operatorname{ker}\phi_i \cong \operatorname{im} \phi_i = V_i$，与 $V$ 典范同构；特别地 $F_i^+ V \ne 0$。若 $F_i^+ V = X \oplus Y$ 且 $X, Y \ne 0$，则 $F_i^+ V$ 在 $i$ 处的 $\psi_i$ 是包含映射，故 $X, Y$ 的 $\psi_i$ 也是单射，对偶地 $F_i^+ F_i^- X \cong X \ne 0$，从而 $F_i^- X \ne 0$，同理 $F_i^- Y \ne 0$；于是 $V \cong F_i^- X \oplus F_i^- Y$，与 $V$ 不可分解矛盾。(3) 由定义。 $\blacksquare$

**Gabriel 定理的证明要点.** **第一步（维数向量是正根）**。设 $\Gamma$ 为 Dynkin 图。$\Gamma$ 是树，可把顶点编号使每个箭头 $i \to j$ 满足 $i < j$；于是 $n$ 是 $Q$ 的汇点，$n - 1$ 是 $\sigma_n Q$ 的汇点，依此类推，依次作用 $F_n^+, F_{n-1}^+, \dots, F_1^+$ 后箭图回到 $Q$，维数向量（若每步 $\phi$ 都满）变为 $c(\underline{\dim}\, V)$，$c = s_1 \cdots s_n$。对不可分解的 $V$ 反复进行这一过程；由命题 4.49 每步得到的仍是不可分解表示，而由引理 4.45(4) 维数向量不能永远保持非负，故必在某步遇到 $\phi$ 不满的顶点 $p$，此时的表示为 $S(p)$。于是 $\underline{\dim}\, V = s_{i_1} \cdots s_{i_m}(e_p)$，由引理 4.45(3) 它是根，且坐标非负，故为正根。

  **第二步（唯一性）**。维数向量相同的两个不可分解表示在同一步到达同一个 $S(p)$，逐步用 $F^-$ 还原即知二者同构。

  **第三步（存在性）**。对 $\alpha \in \Phi^+$ 按同样次序作用单反射，必在某步首次变为负根；变号前的正根 $\beta$ 满足 $s_p \beta$ 为负根，而 $s_p$ 只改变第 $p$ 个坐标，故 $\beta = e_p$。对 $S(p)$ 逆序作用相应的 $F^-$，即得维数向量为 $\alpha$ 的不可分解表示。

  **第四步（“$\Rightarrow$”方向）**。设 $Q$ 只有有限个不可分解表示。对 $\alpha \in {\mathbb{N}}^n$，维数向量为 $\alpha$ 的表示同构类就是代数群 $G(\alpha) = \prod_i \mathrm{GL}_{\alpha_i}(k)$ 在仿射空间 $\prod_{\beta \in Q_1} \operatorname{Hom}(k^{\alpha_{s(\beta)}}, k^{\alpha_{t(\beta)}})$ 上的轨道；由 Krull–Schmidt 定理只有有限个轨道，故有一个轨道的维数等于该空间的维数。标量 $k^\times$ 平凡地作用，轨道维数至多为 $\dim G(\alpha) - 1$，于是
  
$$
\sum_{\beta \in Q_1} \alpha_{s(\beta)} \alpha_{t(\beta)} \le \sum_i \alpha_i^2 - 1,
$$

  即 $q_Q(\alpha) \ge 1$ 对一切非零 $\alpha \in {\mathbb{N}}^n$ 成立。若 $Q$ 有环则 $q_Q(e_i) \le 0$，故 $Q$ 无环；由 $q(x) \ge q(|x|)$ 知 $q$ 在 ${\mathbb{Z}}^n \setminus \{0\}$ 从而在 ${\mathbb{Q}}^n \setminus \{0\}$ 上为正，于是 $q$ 半正定，其迷向向量构成有理矩阵的核，若非零则含非零有理向量，矛盾；故 $q$ 正定，由定理 4.44，$\Gamma$ 为 ADE 型。 $\blacksquare$

#### 例 4.50（$D_4$ 与三个子空间）

  对箭头全部指向中心顶点 $4$ 的 $D_4$ 箭图，若三个映射 $V_i \to V_4$ 都是单射，表示就是 $V_4$ 中的三个子空间。$D_4$ 有 $12$ 个正根，最高根 $(1,1,1,2)$ 对应 $k^2$ 中三条两两不同的直线；由于 $\mathrm{PGL}_2(k)$ 在 ${\mathbb{P}}^1(k)$ 上三点传递，这样的直线组在同构意义下唯一，与 Gabriel 定理的唯一性一致。四条直线则有交比这一连续参数，它对应扩展图 $\tilde D_4$ 的向量 $\delta = (1,1,1,1,2)$，$q(\delta) = 0$。

> [!WARNING] 不可分解不等于单；有限型的失效由 Tits 型度量
> (1) 表示 $k \xrightarrow{1} k$ 不可分解，却不是单的：它含子表示 $S(2)$，商为 $S(1)$，而这一扩张不可裂。障碍由 $\operatorname{Ext}^1(S(1), S(2))$ 度量，由命题 4.41 其维数为 $-\langle e_1, e_2 \rangle = 1$。 (2) 一个顶点一个环的箭图的表示就是一个线性算子，不可分解表示是 Jordan 块 $J_m(\lambda)$，有无穷多个，此时 $q(x) = x^2 - x^2 = 0$。Kronecker 箭图（两个箭头 $1 \rightrightarrows 2$）的 Tits 型为 $(x_1 - x_2)^2$，$\delta = (1, 1)$ 满足 $q(\delta) = 0$；两映射为 $\lambda, \mu$ 的表示 $k \rightrightarrows k$ 按 $[\lambda : \mu] \in {\mathbb{P}}^1(k)$ 给出一族两两不同构的不可分解表示（习题 4.4）。在这种 $q = 0$ 的方向上 $\dim \operatorname{Ext}^1(V, V) = \dim \operatorname{End}(V) - q(\underline{\dim}\, V) \ge 1$，表示可以连续形变。 (3) Krull–Schmidt 定理依赖于有限长度（自同态环为局部环）。在 Dedekind 整环 $R = {\mathbb{Z}}[\sqrt{-5}]$ 上取非主理想 ${\mathfrak{p}} = (2, 1 + \sqrt{-5})$，由 Steinitz 同构 ${\mathfrak{p}} \oplus {\mathfrak{p}} \cong R \oplus {\mathfrak{p}}^2$ 与 ${\mathfrak{p}}^2 = (2) \cong R$ 得 ${\mathfrak{p}} \oplus {\mathfrak{p}} \cong R \oplus R$，而 ${\mathfrak{p}} \not\cong R$，且整环的非零理想作为模不可分解（两个非零理想 $I, J$ 满足 $IJ \subseteq I \cap J \ne 0$）。失效由类群 $\operatorname{Cl}(R) \cong {\mathbb{Z}}/2$ 度量（卷六·第 1 章）。

### 4.2.5 丛代数、箭图突变与 Laurent 现象

定理 4.47 中 ADE 型 Dynkin 图的有限表示型分类在现代组合代数中有一处深刻回响：Fomin 与 Zelevinsky 引入的**丛代数**（cluster algebra）将箭图的局域变形与有理函数域中的双有理变换结合起来，在全正性、Grassmann 流形坐标环与曲面 Teichmüller 理论中普遍出现。

> [!NOTE] 定义 4.51（箭图突变与丛代数）
> 设 $Q$ 为无自环且无 $2$-圈（即不存在 $i \rightleftarrows j$）的有限箭图，顶点集 $Q_0 = \{1, \dots, n\}$。在顶点 $k \in Q_0$ 处的**箭图突变**（quiver mutation）$\mu_k(Q)$ 按三步构造：(1) 对每条过 $k$ 的长为 $2$ 的路 $i \to k \to j$，添加一条新箭头 $i \to j$；(2) 将所有与 $k$ 相连的箭头反向；(3) 删去步骤 (1) 产生的一组极大 $2$-圈集合。显然 $\mu_k(\mu_k(Q)) = Q$。
>
>   取有理函数域 $\mathcal{F} = {\mathbb{Q}}(x_1, \dots, x_n)$，称对 $(Q, \mathbf{x})$（$\mathbf{x} = (x_1, \dots, x_n)$）为初始**种子**（seed）。在顶点 $k$ 处的**种子突变**将 $(Q, \mathbf{x})$ 变为 $(\mu_k(Q), \mathbf{x}')$，其中 $x'_i = x_i$（$i \ne k$），$x'_k$ 由**交换关系**（exchange relation）
>
> $$
> x_k x'_k = \prod_{\alpha \colon i \to k} x_i + \prod_{\beta \colon k \to j} x_j
> $$
>
>   唯一决定（空乘积取 $1$）。对全部顶点反复施行突变所生成的变量组 $\mathbf{x}'$ 称为**丛**（cluster），其中出现的全部有理函数称为**丛变量**（cluster variable）；全体丛变量在 $\mathcal{F}$ 中生成的 ${\mathbb{Z}}$-子代数 $\mathcal{A}(Q)$ 称为 $Q$ 的**丛代数**。

#### 例 4.52（$A_2$ 丛代数的五周期性）

  对 $A_2$ 箭图 $1 \to 2$ 与初始丛 $(x_1, x_2)$，交替执行突变 $\mu_1, \mu_2, \mu_1$ 依次得到新的丛变量
  
$$
x_3 = \frac{1 + x_2}{x_1}, \qquad
    x_4 = \frac{1 + x_1 + x_2}{x_1 x_2}, \qquad
    x_5 = \frac{1 + x_1}{x_2},
$$

  继续执行突变 $\mu_2, \mu_1$ 依次给出 $x_6 = (1 + x_5)/x_4 = x_1$ 与 $x_7 = (1 + x_1)/x_5 = x_2$，回到初始丛 $\{x_1, x_2\}$（顺序互换），形成五周期。全部丛变量恰有 $5 = 2 + 3$ 个（$2$ 个初始变量加 $A_2$ 的 $3$ 个正根），且每个有理函数的分母都恰好约简为 $x_1, x_2$ 的单项式。

> [!IMPORTANT] 定理 4.53（Laurent 现象与有限型丛代数分类）
> 设 $\mathcal{A}(Q)$ 为无自环、无 $2$-圈箭图 $Q$ 定义的丛代数。
>
> 1. （**Laurent 现象**，Laurent phenomenon）对任一固定丛 $(x_1, \dots, x_n)$，$\mathcal{A}(Q)$ 的每个丛变量均落入 Laurent 多项式环 ${\mathbb{Z}}[x_1^{\pm 1}, \dots, x_n^{\pm 1}]$ 中（且其展开系数皆为非负整数）。
> 2. （**有限型分类**）若 $Q$ 连通，则 $\mathcal{A}(Q)$ 仅有有限多个丛变量，当且仅当 $Q$ 经有限次箭图突变等价于某个单边 ADE 型 Dynkin 图的定向。此时丛变量总数恰为 $n + |\Phi^+|$，与**几乎正根**集合 $\Phi_{\ge -1} \coloneqq \Phi^+ \cup \{-e_1, \dots, -e_n\}$ 一一对应。

在几何实现中，Grassmann 流形 $\operatorname{Gr}(2, n + 3)$ 的齐次坐标环是 $A_n$ 型丛代数（带冻结变量），其丛对应正 $(n+3)$ 边形的三角剖分，箭图突变对应对角线翻转，而交换关系恰为 Plücker 坐标的 Ptolemy 恒等式；从箭图表示一侧，通过丛范畴可将丛变量与无自扩张刚性不可分解对象一一对应，从而把定理 4.47 的正根双射自然延拓为几乎正根双射。

## 4.3 格论与 Stone 对偶

### 4.3.1 格、模格与分配格

> [!NOTE] 定义 4.54（格、模格与分配格）
> 偏序集 $(L, \le)$ 称为**格**（lattice），若任意两元 $a, b$ 有上确界 $a \vee b$（并）与下确界 $a \wedge b$（交）；有最小元 $0$ 与最大元 $1$ 时称为有界格。等价地，格是带两个二元运算的集合 $(L, \vee, \wedge)$，两运算都满足交换律与结合律，并满足吸收律 $a \vee (a \wedge b) = a = a \wedge (a \vee b)$；偏序由 $a \le b \iff a \wedge b = a$ 恢复。格称为**模格**（modular lattice），若 $a \le c$ 蕴含 $a \vee (b \wedge c) = (a \vee b) \wedge c$；称为**分配格**（distributive lattice），若 $a \wedge (b \vee c) = (a \wedge b) \vee (a \wedge c)$ 对一切 $a, b, c$ 成立（它与对偶的分配律等价）。

任何格中，当 $a \le c$ 时恒有 $a \vee (b \wedge c) \le (a \vee b) \wedge c$。分配格是模格：$a \le c$ 时 $(a \vee b) \wedge c = (a \wedge c) \vee (b \wedge c) = a \vee (b \wedge c)$。

> [!IMPORTANT] 命题 4.55（Dedekind 模律）
> 对任意环 $R$ 与左 $R$-模 $M$，子模全体 $\operatorname{Sub}_R(M)$ 在 $\vee = +$、$\wedge = \cap$ 下是模格：若 $A \subseteq C$，则 $A + (B \cap C) = (A + B) \cap C$。特别地，向量空间的子空间格、交换环的理想格与群的正规子群格都是模格。

**证明.** “$\subseteq$”在任何格中成立。反之若 $x = a + b \in C$，$a \in A$、$b \in B$，则 $b = x - a \in C$（因 $A \subseteq C$），故 $x \in A + (B \cap C)$。正规子群的情形把和换成积，论证相同。 $\blacksquare$

#### 例 4.56（格的例子与两个基本反例）

  (1) 幂集 $\mathcal{P}(S)$ 在 $\cup, \cap$ 下是分配格。 (2) 正整数在整除序下是分配格，$a \wedge b = \gcd(a, b)$、$a \vee b = \operatorname{lcm}(a, b)$：取 $p$ 进赋值后它们变为 $\min$ 与 $\max$，而全序集上的 $\min, \max$ 满足分配律。 (3) 菱形 $\mathsf{M}_3 = \{0, a, b, c, 1\}$（$a, b, c$ 两两不可比）是模格而非分配格：$a \wedge (b \vee c) = a \ne 0 = (a \wedge b) \vee (a \wedge c)$。$k^2$ 的三条不同直线连同 $0$ 与 $k^2$ 构成 $\mathsf{M}_3$，故 $n \ge 2$ 时 $k^n$ 的子空间格不是分配格。 (4) 五边形 $\mathsf{N}_5 = \{0 < a < c < 1\} \cup \{b\}$（$b$ 与 $a, c$ 都不可比）不是模格：$a \vee (b \wedge c) = a \ne c = (a \vee b) \wedge c$。它出现在 $8$ 阶二面体群 $\langle r, s \mid r^4 = s^2 = 1, \ srs^{-1} = r^{-1} \rangle$ 的子群格中：取 $a = \langle s \rangle \subset c = \langle r^2, s \rangle$、$b = \langle sr \rangle$，则 $b \cap c = 1$，而 $\langle s, sr \rangle$ 含 $r$，是全群。

这两个反例是仅有的障碍。可以证明（Dedekind、Birkhoff）：格是模格当且仅当它不含同构于 $\mathsf{N}_5$ 的子格，是分配格当且仅当它不含同构于 $\mathsf{N}_5$ 或 $\mathsf{M}_3$ 的子格。证明从略；关键在于：若 $a \le c$ 而 $a \vee (b \wedge c) < (a \vee b) \wedge c$，则 $b \wedge c$、$a \vee (b \wedge c)$、$(a \vee b) \wedge c$、$a \vee b$ 与 $b$ 构成 $\mathsf{N}_5$；模格中违反分配律的三元组则可经 $d = (a \wedge b) \vee (b \wedge c) \vee (c \wedge a)$、$u = (a \vee b) \wedge (b \vee c) \wedge (c \vee a)$ 改造成 $\mathsf{M}_3$。

### 4.3.2 有限分配格的 Birkhoff 表示定理

> [!NOTE] 定义 4.57（并不可约元与下集）
> 设 $L$ 为有限格。元素 $j \ne 0$ 称为**并不可约的**（join-irreducible），若 $j = a \vee b$ 蕴含 $j = a$ 或 $j = b$；其全体在诱导序下记为 $\mathcal{J}(L)$。偏序集 $P$ 的子集 $D$ 称为**下集**（down-set），若 $x \le y \in D$ 蕴含 $x \in D$；下集全体 $\mathcal{O}(P)$ 在 $\cup, \cap$ 下是 $\mathcal{P}(P)$ 的子格，从而是分配格。

> [!IMPORTANT] 引理 4.58
> (1) 有限格中每个元素 $a$ 都是 $\{j \in \mathcal{J}(L) : j \le a\}$ 的并（空集之并为 $0$）。(2) 若 $L$ 是分配格，$j \in \mathcal{J}(L)$ 且 $j \le a_1 \vee \cdots \vee a_m$，则存在 $l$ 使 $j \le a_l$。

**证明.** (1) 在有限偏序中对 $a$ 归纳：$a = 0$ 或 $a$ 并不可约时显然；否则 $a = b \vee c$，$b, c < a$，由归纳假设 $b, c$ 都是其下方并不可约元的并，$a$ 亦然。(2) $j = j \wedge (a_1 \vee \cdots \vee a_m) = (j \wedge a_1) \vee \cdots \vee (j \wedge a_m)$；$j \ne 0$ 故 $m \ge 1$，由并不可约性对 $m$ 归纳得某个 $j = j \wedge a_l$。 $\blacksquare$

> [!IMPORTANT] 定理 4.59（Birkhoff 表示定理）
> 设 $L$ 为有限分配格，则
>
> $$
> \eta : L \to \mathcal{O}(\mathcal{J}(L)), \qquad a \mapsto \{ j \in \mathcal{J}(L) : j \le a \}
> $$
>
>   是格同构。反之，对有限偏序集 $P$，$x \mapsto {\downarrow}x = \{y : y \le x\}$ 给出 $P \cong \mathcal{J}(\mathcal{O}(P))$。因此有限分配格与有限偏序集在同构意义下一一对应，且 $|L|$ 等于 $\mathcal{J}(L)$ 中反链的个数。

**证明.** $\eta(a)$ 是下集，$\eta(a \wedge b) = \eta(a) \cap \eta(b)$ 由下确界的定义得到；$\eta(a \vee b) \supseteq \eta(a) \cup \eta(b)$ 显然，反向包含即引理 4.58(2)。由引理 4.58(1)，$a = \bigvee \eta(a)$，故 $\eta$ 是单射。对下集 $D$ 令 $a = \bigvee D$，则 $D \subseteq \eta(a)$；若 $j \in \eta(a)$，由引理 4.58(2) 有 $d \in D$ 使 $j \le d$，从而 $j \in D$；故 $\eta$ 是满射。反过来，$\mathcal{O}(P)$ 中的非空下集 $D$ 是其各极大元的主下集之并，并不可约迫使 $D = {\downarrow}x$；而 ${\downarrow}x = A \cup B$ 时 $x \in A$ 或 $x \in B$，故 ${\downarrow}x$ 并不可约。最后，下集由其极大元组成的反链唯一决定。 $\blacksquare$

#### 例 4.60（整除格）

  设 $n = \prod_p p^{e_p}$，$L$ 为 $n$ 的正因子在整除序下的格。并不可约元恰为素数幂 $p^m$（$1 \le m \le e_p$），$\mathcal{J}(L)$ 是元素个数分别为 $e_p$ 的若干条链的无交并；下集由每条链上的截断高度 $0 \le m_p \le e_p$ 决定，故 $|L| = \prod_p (e_p + 1)$，这正是因子个数公式。对 $n = 12$，$\mathcal{J}(L) = \{2 < 4\} \sqcup \{3\}$，共有 $6$ 个下集。

#### 例 4.61（半单模的子模格）

  设 $S_1, \dots, S_r$ 为两两不同构的单模，$M = S_1 \oplus \cdots \oplus S_r$。$M$ 的子模 $N$ 是半单的；若单子模 $T \subseteq N$ 同构于 $S_i$，则由 Schur 引理 $T$ 到各 $S_l$（$l \ne i$）的投影为零，故 $T = S_i$。于是子模恰为 $\bigoplus_{i \in I} S_i$，$\operatorname{Sub}(M) \cong \mathcal{P}(\{1, \dots, r\})$ 是分配格。若 $M = S \oplus S$，则 $S \oplus 0$、$0 \oplus S$ 与对角线 $\{(x, x)\}$ 连同 $0, M$ 构成 $\mathsf{M}_3$，$\operatorname{Sub}(M)$ 不再分配。对有限长度的半单模，子模格的分配性恰好刻画了“各单模重数至多为 $1$”。

### 4.3.3 布尔代数与布尔环

> [!NOTE] 定义 4.62（布尔代数与布尔环）
> 有界分配格 $B$ 称为**布尔代数**（Boolean algebra），若每个 $a \in B$ 有补元 $\neg a$：$a \wedge \neg a = 0$、$a \vee \neg a = 1$。布尔代数同态是保持 $\vee, \wedge, 0, 1$ 的映射（从而保持补元）。环 $R$ 称为**布尔环**（Boolean ring），若对一切 $x \in R$ 有 $x^2 = x$。

分配格中补元唯一：若 $b, b'$ 都是 $a$ 的补元，则 $b = b \wedge (a \vee b') = (b \wedge a) \vee (b \wedge b') = b \wedge b'$，对称地 $b' = b \wedge b'$。布尔环必交换且特征为 $2$：由 $x + x = (x + x)^2 = 4x$ 得 $2x = 0$；由 $(x + y)^2 = x + y$ 得 $xy + yx = 0$，即 $xy = -yx = yx$。

> [!IMPORTANT] 定理 4.63（布尔代数与布尔环的等价）
> 在布尔代数 $B$ 上令
>
> $$
> a + b = (a \wedge \neg b) \vee (\neg a \wedge b), \qquad ab = a \wedge b,
> $$
>
>   则 $(B, +, \cdot, 0, 1)$ 是布尔环。在布尔环 $R$ 上令
>
> $$
> a \wedge b = ab, \quad a \vee b = a + b + ab, \quad \neg a = 1 + a,
> $$
>
>   则 $R$ 是布尔代数，序为 $a \le b \iff ab = a$。两种构造互逆，且同态对应于同态，给出布尔代数范畴与布尔环范畴的同构。有限布尔代数同构于其原子集合的幂集，元素个数为 $2^n$。

**证明.** 从布尔环出发：吸收律 $a(a + b + ab) = a + ab + ab = a$ 与 $a + ab + a \cdot ab = a$；分配律 $a(b + c + bc) = ab + ac + (ab)(ac)$；补元 $a(1 + a) = 0$ 与 $a + (1 + a) + a(1 + a) = 1$；其余格公理同样直接验证。

  从布尔代数出发，先看有限情形。由定理 4.59，有限布尔代数 $B \cong \mathcal{O}(\mathcal{J}(B))$。在布尔代数中并不可约元 $j$ 必为原子：若 $0 < a < j$，则 $j = j \wedge (a \vee \neg a) = a \vee (j \wedge \neg a)$，由 $j \ne a$ 得 $j \le \neg a$，与 $a \le j$ 合得 $a = a \wedge \neg a = 0$，矛盾。故 $\mathcal{J}(B)$ 是反链，$B \cong \mathcal{P}(\mathcal{J}(B))$；格同构保持补元，于是 $+$ 对应对称差、乘法对应交，环公理成立。一般情形：每条环公理至多涉及三个元素 $a_1, a_2, a_3$，而它们生成的子代数由 $2^3$ 个“极小项” $a_1^{\pm} \wedge a_2^{\pm} \wedge a_3^{\pm}$（$a^+ = a$、$a^- = \neg a$）的并组成，是有限布尔代数，公理在其中成立。两构造互逆以及同态的对应可逐条核对。 $\blacksquare$

> [!IMPORTANT] 命题 4.64（布尔环的理想与素理想）
> 在布尔环 $B$ 中，理想恰为非空、向下封闭且对 $\vee$ 封闭的子集；每个素理想都是极大理想，且 $B/{\mathfrak{p}} \cong {\mathbb{F}}_2$。于是 ${\mathfrak{p}} \mapsto (B \to B/{\mathfrak{p}} = {\mathbb{F}}_2)$ 给出双射 $\operatorname{Spec} B \cong \operatorname{Hom}_{{\mathbf{Ring}}}(B, {\mathbb{F}}_2)$。

**证明.** 若 $I$ 是理想，$a, b \in I$，$c \le a$，则 $c = ca \in I$，且 $a \vee b = a + b + ab \in I$。反之，这样的子集对乘以任意元素封闭（$ra \le a$），对加法封闭，因为 $(a + b)(a \vee b) = a + b$，即 $a + b \le a \vee b$。$B/{\mathfrak{p}}$ 是布尔整环，$x(x - 1) = x^2 - x = 0$ 迫使 $x \in \{0, 1\}$，故 $B/{\mathfrak{p}} \cong {\mathbb{F}}_2$ 是域。 $\blacksquare$

#### 例 4.65（布尔代数的来源）

  (1) $\mathcal{P}(S) \cong {\mathbb{F}}_2^S$：子集对应示性函数，对称差对应加法。 (2) ${\mathbb{N}}$ 的有限子集与余有限子集构成可数无限的布尔代数 $\mathrm{FC}({\mathbb{N}})$；它不同构于任何幂集，因为幂集或有限或不可数。 (3) 交换环 $A$ 的幂等元集合 $E(A)$ 在 $e \wedge f = ef$、$e \vee f = e + f - ef$、$\neg e = 1 - e$ 下是布尔代数，它对应于 $\operatorname{Spec} A$ 的既开又闭子集（第 11.1 节）。对半单环 $\prod_{i=1}^r M_{n_i}(D_i)$，中心幂等元构成 $\mathcal{P}(\{1, \dots, r\})$，对应 Artin–Wedderburn 分解中的各个因子。

### 4.3.4 Stone 对偶与三大对偶

> [!NOTE] 定义 4.66（Stone 空间）
> 拓扑空间称为 **Stone 空间**（Stone space），若它紧致、Hausdorff 且完全不连通（连通子集只有单点与空集）。对布尔代数 $B$，令
>
> $$
> \operatorname{St}(B) = \operatorname{Hom}(B, \mathbf{2}) \subseteq \mathbf{2}^B, \qquad U_a = \{h : h(a) = 1\},
> $$
>
>   其中 $\mathbf{2} = \{0, 1\}$ 是二元布尔代数，$\mathbf{2}^B$ 取乘积拓扑；同态 $h$ 由**超滤子**（ultrafilter）$h^{-1}(1)$ 决定，这里超滤子指对 $\wedge$ 封闭、向上封闭，且对每个 $a \in B$ 恰含 $a$ 与 $\neg a$ 之一的子集 $F \subseteq B$（$h(a) = 1 \iff a \in F$）。对 Stone 空间 $X$，令 $\operatorname{Clop}(X)$ 为 $X$ 的既开又闭子集构成的布尔代数。

> [!IMPORTANT] 引理 4.67
> 紧 Hausdorff 空间 $X$ 完全不连通，当且仅当任意两个不同点可被一个既开又闭集分离。

**证明.** “$\Leftarrow$”显然。“$\Rightarrow$”：对 $x \in X$，令 $Q$ 为含 $x$ 的全体既开又闭集之交，只需证 $Q$ 连通，从而 $Q = \{x\}$。设 $Q = A \sqcup B$，$A, B$ 在 $Q$ 中从而在 $X$ 中闭，且 $x \in A$。由正规性取不交开集 $U \supseteq A$、$V \supseteq B$。紧集 $X \setminus (U \cup V)$ 被含 $x$ 的既开又闭集的补所覆盖，取有限子覆盖，得含 $x$ 的既开又闭集 $C \subseteq U \cup V$。于是 $C \cap U = C \setminus V$ 是含 $x$ 的既开又闭集，$Q \subseteq C \cap U$，故 $B \subseteq U \cap V = \varnothing$。 $\blacksquare$

> [!IMPORTANT] 定理 4.68（Stone 对偶）
> 1. 对布尔代数 $B$，$\operatorname{St}(B)$ 是 Stone 空间，且 $a \mapsto U_a$ 是布尔代数同构 $B \cong \operatorname{Clop}(\operatorname{St}(B))$。
> 2. 对 Stone 空间 $X$，映射 $\varepsilon_X : X \to \operatorname{St}(\operatorname{Clop}(X))$，$\varepsilon_X(x)(C) = 1 \iff x \in C$，是同胚。
> 3. $B \mapsto \operatorname{St}(B)$（$f \mapsto (h \mapsto h \circ f)$）与 $X \mapsto \operatorname{Clop}(X)$（$g \mapsto g^{-1}$）给出范畴的反等价 $\mathbf{Bool}^{\mathrm{op}} \simeq \mathbf{Stone}$。

**证明要点.** **拓扑**。$\operatorname{St}(B)$ 由 $h(a \wedge b) = h(a)h(b)$、$h(\neg a) = 1 - h(a)$、$h(1) = 1$ 这类条件刻画，每个条件只涉及有限个坐标，故它是紧 Hausdorff 空间 $\mathbf{2}^B$（Tychonoff 定理，卷三·第 2 章）的闭子集。$U_a$ 构成拓扑基（$U_a \cap U_b = U_{a \wedge b}$），$U_a$ 与其补 $U_{\neg a}$ 都是开集，不同的 $h, h'$ 被某个 $U_a$ 分离，故 $\operatorname{St}(B)$ 是 Stone 空间。

  **(1)**。$a \mapsto U_a$ 保持运算。单射：若 $a \ne b$，在对应的布尔环中 $c = a + b \ne 0$，乘法集 $\{1, c\}$ 与零理想不交，由定理 4.2(2) 有素理想 ${\mathfrak{p}} \not\ni c$；由命题 4.64，商映射 $h : B \to B/{\mathfrak{p}} = {\mathbb{F}}_2$ 满足 $h(a) \ne h(b)$。满射：既开又闭集 $C$ 是基本开集 $U_a$ 之并，又是紧集，故 $C = U_{a_1} \cup \cdots \cup U_{a_m} = U_{a_1 \vee \cdots \vee a_m}$。

  **(2)**。$\varepsilon_X^{-1}(U_C) = C$，故 $\varepsilon_X$ 连续；由引理 4.67 它是单射。满射：给定 $h$，族 $\mathcal{F} = \{C : h(C) = 1\}$ 对有限交封闭且不含空集，由紧性 $\bigcap \mathcal{F} \ne \varnothing$；取其中一点 $x$，对 $h(C) = 0$ 有 $h(X \setminus C) = 1$，从而 $x \notin C$，故 $\varepsilon_X(x) = h$。紧空间到 Hausdorff 空间的连续双射是同胚。

  **(3)**。$\operatorname{St}(f)^{-1}(U_a) = U_{f(a)}$ 说明 $\operatorname{St}(f)$ 连续；(1) 与 (2) 中的同构关于 $B$ 与 $X$ 自然，由此得到反等价（卷一·第 3 章）。 $\blacksquare$

> [!IMPORTANT] 推论 4.69（布尔环的谱）
> 对布尔环 $B$，$\operatorname{Spec} B$ 的 Zariski 拓扑与 $\operatorname{St}(B)$ 的拓扑一致（$D(a) = U_a$），且 $a \mapsto ({\mathfrak{p}} \mapsto a \bmod {\mathfrak{p}})$ 给出环同构
>
> $$
> B \cong C(\operatorname{Spec} B, {\mathbb{F}}_2),
> $$
>
>   右边为到离散空间 ${\mathbb{F}}_2$ 的连续函数（即局部常值函数）之环。

**证明.** 由命题 4.64，${\mathfrak{p}} \in D(a) \iff a \notin {\mathfrak{p}} \iff h_{\mathfrak{p}}(a) = 1$。到 ${\mathbb{F}}_2$ 的连续函数等同于既开又闭集（取 $1$ 的原像），逐点运算对应对称差与交，再用定理 4.68(1)。 $\blacksquare$

#### 例 4.70（Stone 对偶的典型例子）

  (1) 有限布尔代数 $\mathcal{P}(S)$ 对应有限离散空间 $S$。 (2) $\mathrm{FC}({\mathbb{N}})$ 的超滤子是主超滤子 $\{A : n \in A\}$ 与全体余有限集组成的超滤子，其 Stone 空间为一点紧化 ${\mathbb{N}} \cup \{\infty\}$。 (3) $\mathcal{P}({\mathbb{N}})$ 的 Stone 空间是 Stone–Čech 紧化 $\beta{\mathbb{N}}$。 (4) Cantor 集的既开又闭集构成可数无原子布尔代数，它在同构意义下唯一。

推论 4.69 说明，Stone 对偶是 $\operatorname{Spec}$ 对偶在布尔环上的限制：布尔环在素理想处的局部化都是 ${\mathbb{F}}_2$，结构层就是局部常值 ${\mathbb{F}}_2$ 值函数层。它与 Gelfand 对偶（卷三·第 13 章）和 $\operatorname{Spec}$ 对偶（第 11.1 节）有相同的形式：点是到某个基本对象的同态（或其核），代数被还原为点集上的函数代数。

{

| 对偶 | 代数侧 $\to$ 空间侧 | 点与函数表示 |
| --- | --- | --- |
| Stone | 布尔代数 $\to$ Stone 空间 | 同态 $B \to {\mathbb{F}}_2$；$B \cong C(X, {\mathbb{F}}_2)$ |
| Gelfand | 交换含幺 $C^*$-代数 $\to$ 紧 Hausdorff 空间 | 特征 $A \to {\mathbb{C}}$；$A \cong C(X, {\mathbb{C}})$ |
| $\operatorname{Spec}$ | 交换环 $\to$ 仿射概形 | 素理想；$A \cong {\mathcal{O}}(\operatorname{Spec} A)$ |
}

> [!WARNING] 无限布尔代数与“点”的不足
> (1) 无限布尔代数不必是幂集：$\mathrm{FC}({\mathbb{N}})$ 是可数的，而无限幂集不可数。Stone 表示 $B \cong \operatorname{Clop}(\operatorname{St}(B))$ 中的 $\operatorname{Clop}$ 一般不是全部子集，拓扑不可省略；而且点的存在不是构造性的，定理 4.68(1) 的单射性用到了 Zorn 引理（实际所需的是较弱的布尔素理想定理）。 (2) 有限分配格的 Birkhoff 表示在无限情形不能照搬：在分配格 $[0, 1]$（通常序）中每个非零元都并不可约，但下集 $(0, \tfrac12) \subset \mathcal{J}$ 不等于任何 $\eta(a) = (0, a]$，故 $\eta$ 不是满射。无限分配格需改用素滤子与带序拓扑空间的对偶（Priestley 对偶）。

## 4.4 形式化与符号镜像

### 4.4.1 Lean 4：整系数四元数与非交换环

非交换环的最小例子之一是整系数 Hamilton 四元数。下面在核心语言中把它定义为四个整数分量的结构，写出 Hamilton 乘法，并陈述非交换性与范数的乘性；最后两个 `example` 借助 Mathlib 的类型类推断取得 `Quaternion` 上的环与除环结构。

——

#### 数值与代码镜像：Lean 4：四元数的非交换乘法与范数乘性

结构 `IntQuat` 的乘法按 $i^2 = j^2 = k^2 = ijk = -1$ 写出。三个小定理对具体元素求值：$ij = k$、$ji = -k$，从而乘法不交换，证明交给 `decide`。定理 `nrm_mul` 陈述 $\operatorname{N}(x) = w^2 + x_1^2 + x_2^2 + x_3^2$ 的乘性：用 `simp only` 展开定义后，它就是 Euler 四平方恒等式，交给 `ring` 处理。两个 `example` 要求 Mathlib 给出 `Quaternion Int` 上的 `Ring` 实例与 `Quaternion Real` 上的 `DivisionRing` 实例，对应命题 4.31 中 $\mathbb{H} = (-1, -1)_{\mathbb{R}}$ 为除代数的结论。

```lean
import Mathlib

-- 在核心语言中自建整系数 Hamilton 四元数
structure IntQuat where
  re : Int
  i : Int
  j : Int
  k : Int
  deriving DecidableEq, Repr

namespace IntQuat

-- Hamilton 乘法：ij = k，jk = i，ki = j
def mul (p q : IntQuat) : IntQuat :=
  { re := p.re * q.re - p.i * q.i - p.j * q.j - p.k * q.k,
    i := p.re * q.i + p.i * q.re + p.j * q.k - p.k * q.j,
    j := p.re * q.j - p.i * q.k + p.j * q.re + p.k * q.i,
    k := p.re * q.k + p.i * q.j - p.j * q.i + p.k * q.re }

instance : Mul IntQuat where
  mul := IntQuat.mul

def qi : IntQuat := { re := 0, i := 1, j := 0, k := 0 }
def qj : IntQuat := { re := 0, i := 0, j := 1, k := 0 }
def qk : IntQuat := { re := 0, i := 0, j := 0, k := 1 }

theorem qi_mul_qj : qi * qj = qk := by decide
theorem qj_mul_qi :
    qj * qi = ({ re := 0, i := 0, j := 0, k := -1 } : IntQuat) := by
  decide
theorem not_comm : Ne (qi * qj) (qj * qi) := by decide

-- 范数的乘性即 Euler 四平方恒等式
def nrm (p : IntQuat) : Int :=
  p.re * p.re + p.i * p.i + p.j * p.j + p.k * p.k

theorem nrm_mul (p q : IntQuat) :
    nrm (IntQuat.mul p q) = nrm p * nrm q := by
  simp only [nrm, IntQuat.mul]
  ring

end IntQuat

-- Mathlib 的四元数：整系数为环，实系数为除环
example : Nonempty (Ring (Quaternion Int)) :=
  Nonempty.intro inferInstance
example : Nonempty (DivisionRing (Quaternion Real)) :=
  Nonempty.intro inferInstance
```

  **解读**：Euler 四平方恒等式是 $(-1, -1)$ 型四元数代数的范数乘性 $\operatorname{N}(xy) = \operatorname{N}(x)\operatorname{N}(y)$ 在整点上的特例，由它可知两个四平方和之积仍是四平方和。整系数四元数构成环而非除环：若 $x$ 在其中可逆，则 $\operatorname{N}(x)\operatorname{N}(x^{-1}) = 1$ 迫使 $\operatorname{N}(x) = 1$，这样的元素恰为 $\pm 1, \pm i, \pm j, \pm k$ 共 $8$ 个。把系数扩大到 ${\mathbb{R}}$ 后，非零元的逆为 $\bar x/\operatorname{N}(x)$，这正是 `DivisionRing` 实例所表达的结构。

——

### 4.4.2 SymPy：$A_3$ 箭图的正根与不可分解表示

对线性定向的 $A_3$ 箭图 $1 \to 2 \to 3$，Gabriel 定理断言恰有 $6$ 个不可分解表示，即例 4.46 中的六个正根所对应的区间表示。下面的脚本从 Tits 型与 $\operatorname{Hom}$ 空间两个方向核对这一点。

——

#### 数值与代码镜像：SymPy：$A_3$ 的 Tits 型、正根与区间表示

脚本做四件事：(1) 写出 Euler 型矩阵 $E$ 与对称化矩阵 $C = E + E^{T}$，用顺序主子式检验正定；(2) 在 $\{0, 1, 2, 3\}^3$ 中枚举 $q(x) = 1$ 的非零向量；(3) 对每个正根构造区间表示（相邻非零顶点间取恒等映射），解交换条件的线性方程组求 $\dim \operatorname{Hom}$，再由命题 4.41 得 $\dim \operatorname{Ext}^1 = \dim \operatorname{Hom} - \langle \cdot, \cdot \rangle$；(4) 计算维数向量 $(1, 2, 1)$ 写成正根之和的方式数。

```python
from itertools import product
import sympy as sp

# A3 箭图 1 -> 2 -> 3：Euler 型矩阵 E 与对称化矩阵 C
n, arrows = 3, [(0, 1), (1, 2)]
E = sp.eye(n)
for s, t in arrows:
    E[s, t] -= 1
C = E + E.T
print("C =", C.tolist(),
      " minors:", [C[:k, :k].det() for k in (1, 2, 3)])

def euler(a, b):
    return (sp.Matrix([a]) * E * sp.Matrix(b))[0, 0]

roots = [x for x in product(range(4), repeat=n)
         if any(x) and euler(x, x) == 1]
print("positive roots:", roots, " count:", len(roots))

# 区间表示：相邻非零顶点间取恒等映射；解交换条件求 Hom 维数
def rep_map(d, s, t):
    return sp.eye(d[t], d[s]) if d[s] * d[t] else sp.zeros(d[t], d[s])

def hom_dim(a, b):
    phi = [sp.Matrix(b[i], a[i], lambda r, c: sp.Symbol(f"p{i}{r}{c}"))
           for i in range(n)]
    unknowns = [v for m in phi for v in m]
    eqs = [e for s, t in arrows for e in
           rep_map(b, s, t) * phi[s] - phi[t] * rep_map(a, s, t) if e != 0]
    if not eqs:
        return len(unknowns)
    M, _ = sp.linear_eq_to_matrix(eqs, unknowns)
    return len(unknowns) - M.rank()

print("dim End:", [hom_dim(r, r) for r in roots])
ext = {(a, b): hom_dim(a, b) - euler(a, b) for a in roots for b in roots}
print("Ext1(X,X):", [ext[(r, r)] for r in roots],
      " nonzero Ext1 pairs:", sum(v != 0 for v in ext.values()))

# 维数向量 (1,2,1) 写成正根之和的方式数
def parts(d, rs):
    if not any(d):
        return 1
    if not rs or min(d) < 0:
        return 0
    sub = tuple(d[i] - rs[0][i] for i in range(n))
    return parts(d, rs[1:]) + parts(sub, rs)

print("isoclasses with dim (1,2,1):", parts((1, 2, 1), roots))
```

  **运行结果**：对称化矩阵为 `[[2, -1, 0], [-1, 2, -1], [0, -1, 2]]`，顺序主子式为 $2, 3, 4$，全为正，Tits 型正定。枚举得到 6 个正根（输出 `count: 6`）$(0,0,1), (0,1,0), (0,1,1), (1,0,0), (1,1,0), (1,1,1)$，与例 4.46 一致。六个区间表示的 `dim End` 都是 $1$，`Ext1(X,X)` 都是 $0$：它们的自同态代数为 $k$，因而不可分解且没有自扩张，由 Gabriel 定理它们就是全部不可分解表示。$36$ 个有序对中 $\operatorname{Ext}^1$ 非零的恰有 `5` 对，其中包括 $\operatorname{Ext}^1(S(1), S(2))$，即误区盒中 $k \xrightarrow{1} k$ 所代表的不可裂扩张。最后，维数向量 $(1, 2, 1)$ 的表示恰有 `5` 个同构类，对应 $5$ 种正根分拆，例如 $(1,1,1) + (0,1,0)$ 与 $(1,1,0) + (0,1,1)$。

——

> [!NOTE] 分类不变量账本与跨章贯通
> - **因子分解与非交换局部化**：整环是 UFD 当且仅当每个非零非单位可分解且不可约元都是素元；对 Dedekind 整环，UFD、PID 与 $\operatorname{Cl}(R) = 0$ 三者等价（卷六·第 1 章）。非交换环的右分式环由右 Ore 条件控制，半素右 Goldie 环的经典右分式环恰为半单 Artin 环（Goldie 定理）。
> - **半单环与 Morita 等价**：半单环的同构类由多重集 $\{(n_i, D_i)\}$ 完全分类；Morita 等价由投射生成元的自同态环刻画（$R \sim_M M_n(R)$），保持中心、理想格、同调维数与 $K$-群。代数闭域上的有限维半单代数对应第 3.1 节的 $|G| = \sum_i (\dim V_i)^2$。
> - **中心单代数、赋范可除代数与 Azumaya 代数**：$A \cong M_n(D)$ 由 $n$ 与 $[A] \in \operatorname{Br}(k)$ 决定；$\operatorname{Br}({\mathbb{C}}) = \operatorname{Br}({\mathbb{F}}_q) = 0$，$\operatorname{Br}({\mathbb{R}}) \cong {\mathbb{Z}}/2$ 由 $[\mathbb{H}]$ 生成；放宽结合律的实赋范可除代数仅限于 $1, 2, 4, 8$ 维的 ${\mathbb{R}}, {\mathbb{C}}, \mathbb{H}, \mathbb{O}$（Hurwitz 定理）；交换环上的推广为 Azumaya 代数与 $\operatorname{Br}(R)$。
> - **箭图表示与丛代数**：由 Krull–Schmidt 定理，有限维表示由不可分解直和项的重数决定；Dynkin 箭图的不可分解表示由正根标记（Gabriel 定理），而箭图突变生成的丛代数满足 Laurent 现象，其有限型同样由 ADE 型 Dynkin 图（与几乎正根）分类，与第 13.3 节单边型复单李代数呼应。
> - **格与对偶**：有限分配格与有限偏序集经 $L \mapsto \mathcal{J}(L)$ 一一对应；布尔代数与 Stone 空间反等价。后者与 Gelfand 对偶（卷三·第 13 章）、$\operatorname{Spec}$ 对偶（第 11.1 节）同属“代数即空间上的函数”型的范畴反等价（卷一·第 3 章）。

## 本章习题

1. **4.1** **[基础]**
    在 $R = {\mathbb{Z}}[\sqrt{-5}]$ 中利用范数 $\operatorname{N}(a + b\sqrt{-5}) = a^2 + 5b^2$：(a) 证明 $R^\times = \{\pm 1\}$，且 $2, 3, 1 \pm \sqrt{-5}$ 都是不可约元、两两不相伴；(b) 证明 $2$ 不是素元；(c) 证明 ${\mathfrak{p}} = (2, 1 + \sqrt{-5})$ 不是主理想，并验证 ${\mathfrak{p}}^2 = (2) $。
2. **4.2** **[基础]**
    设 $B$ 为布尔环。(a) 证明 $B$ 的每个有限生成理想都是主理想（提示：$(a, b) = (a + b + ab)$）；(b) 证明 $J(B) = \operatorname{nil}(B) = 0$；(c) 利用命题 4.64 与中国剩余定理证明有限布尔环同构于某个 ${\mathbb{F}}_2^n$。
3. **4.3** **[进阶]**
    （四元数代数）(a) 设 $p$ 为奇素数，证明存在 $x, y \in {\mathbb{F}}_p$ 使 $x^2 + y^2 = -1$（提示：集合 $\{x^2\}$ 与 $\{-1 - y^2\}$ 各有 $(p+1)/2$ 个元素），并由命题 4.31 推出 $(-1, -1)_{{\mathbb{F}}_p} \cong M_2({\mathbb{F}}_p)$。(b) 证明 $(-1, -1)_{\mathbb{Q}} \otimes_{\mathbb{Q}} {\mathbb{Q}}(\sqrt{-1}) \cong M_2({\mathbb{Q}}(\sqrt{-1}))$，而 $(-1, -1)_{\mathbb{Q}} \otimes_{\mathbb{Q}} {\mathbb{Q}}(\sqrt 2)$ 仍是除代数。(c) 证明 $x \mapsto \bar x$ 是 $(a, b)_k$ 到其反代数的代数同构，从而 $[(a, b)_k]$ 在 $\operatorname{Br}(k)$ 中的阶整除 $2$；由此说明 $\operatorname{Br}({\mathbb{Q}})$ 含 $2$ 阶元。
4. **4.4** **[进阶]**
    （Kronecker 箭图）设 $k$ 为域，$K$ 为有两个箭头 $\alpha, \beta : 1 \to 2$ 的箭图。(a) 写出 $K$ 的 Euler 型并证明 $q_K(x) = (x_1 - x_2)^2$。(b) 对 $(\lambda, \mu) \in k^2 \setminus \{0\}$，令 $V_{\lambda, \mu}$ 为 $V_1 = V_2 = k$、$V_\alpha = \lambda$、$V_\beta = \mu$ 的表示。证明 $\operatorname{End}(V_{\lambda, \mu}) = k$，从而它不可分解；并证明 $V_{\lambda, \mu} \cong V_{\lambda', \mu'}$ 当且仅当 $[\lambda : \mu] = [\lambda' : \mu']$ 在 ${\mathbb{P}}^1(k)$ 中相等。(c) 用命题 4.41 计算 $\dim \operatorname{Ext}^1(V_{\lambda, \mu}, V_{\lambda, \mu})$，并说明 $k$ 无限时 $K$ 有无穷多个不可分解表示，这与 Gabriel 定理一致。
5. **4.5** **[挑战]**
    （PID 而非 ED）设 $\theta = (1 + \sqrt{-19})/2$，$R = {\mathbb{Z}}[\theta]$。称非零非单位 $u \in R$ 为*万有旁因子*，若每个 $x \in R$ 都可写成 $x = qu + r$，其中 $r = 0$ 或 $r$ 为单位。(a) 证明：不是域的欧氏整环必有万有旁因子（取 $\delta$ 值最小的非零非单位）。(b) 证明 $\operatorname{N}(a + b\theta) = a^2 + ab + 5b^2$，$R^\times = \{\pm 1\}$，且 $R$ 中没有范数为 $2$ 或 $3$ 的元素。(c) 利用 $|R/uR| = \operatorname{N}(u)$（$u \ne 0$）证明 $R$ 没有万有旁因子，从而 $R$ 不是欧氏整环。（$R$ 是 PID 这一事实来自卷六·第 1 章的类数计算。）
6. **4.6** **[编程]**
    编写 SymPy 脚本：(a) 对箭头全部指向中心顶点的 $D_4$ 箭图，枚举 Tits 型的正根，验证共 $12$ 个且最高根为 $(1,1,1,2)$，并用单反射从单根生成全部根加以核对；(b) 对 $n = 360$ 的整除格，计算并不可约元集 $\mathcal{J}(L)$ 及其下集个数，验证它等于因子个数 $24$；(c) 对 Kronecker 箭图求非零整向量 $\delta$ 使 $q(\delta) = 0$，并计算其对称化矩阵的全部主子式与特征值，说明 $q$ 半正定而不正定。
