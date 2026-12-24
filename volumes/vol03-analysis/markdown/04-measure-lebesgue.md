# 第 4 章 测度构造与 Lebesgue 积分引擎

> [!TIP] 为何需要重构积分理论？
> Riemann 积分把定义域 $[a,b]$ 切成细小区间，用每段上的极值夹逼面积。面对光滑或仅有有限个间断点的函数，这套机制运转良好；但在处理逐点极限与函数空间完备化时却会失效：将 $[0,1]\cap\mathbb{Q}$ 枚举为 $\{q_1,q_2,\dots\}$，令 $f_n = \mathbf{1}_{\{q_1,\dots,q_n\}}$。每个 $f_n$ 仅有有限个间断点，Riemann 可积且 $\int_0^1 f_n\,\mathrm{d} x = 0$；然而单调递增极限 $f_n \uparrow \mathbf{1}_{[0,1]\cap\mathbb{Q}}$ 是第 1 章例 1.12 中的 Dirichlet 函数，Riemann 不可积。更重要的是，配备 $L^1$ 距离 $\int |f-g|\,\mathrm{d} x$ 的 Riemann 可积函数空间并不完备。
>
>   Lebesgue 的关键思路在于**从剖分自变量轴改为剖分值域轴**：与其把横轴切碎再问函数值落在何处，不如把纵轴切出窄带 $[y_k, y_{k+1})$，再称量对应水平集 $\{x \mid y_k \le f(x) < y_{k+1}\}$ 的“广义长度”。只要能够给足够丰富的集合族赋予可数可加的测度，逐点极限、极限与积分换序以及 $L^p$ 空间的完备性便得以统一建立。

## 4.1 $\sigma$-代数、Carathéodory 外测度扩张与 Lebesgue 测度

要同时保持平移不变性与可数可加性，我们无法对 $\mathbb{R}^d$ 的*全部*子集都赋予合理的体积（见下文 Vitali 不可测集）。因此必须先限定可测集合的范围。

> [!NOTE] 定义 4.1（$\sigma$-代数、Borel 集与测度空间）
> 设 $X$ 为非空集合。称子集族 $\mathcal{F} \subseteq \mathcal{P}(X)$ 为 $X$ 上的一个 **$\sigma$-代数**（$\sigma$-algebra），若满足：
>
> 1. $\emptyset \in \mathcal{F}$；
> 2. **补集封闭**：$E \in \mathcal{F} \implies E^c \coloneqq X \setminus E \in \mathcal{F}$；
> 3. **可数并封闭**：$E_1, E_2, \dots \in \mathcal{F} \implies \bigcup_{n=1}^{\infty} E_n \in \mathcal{F}$。
>
>   二元组 $(X, \mathcal{F})$ 称为**可测空间**。对任意集族 $\mathcal{E} \subseteq \mathcal{P}(X)$，包含 $\mathcal{E}$ 的所有 $\sigma$-代数之交记为 $\sigma(\mathcal{E})$，称为 $\mathcal{E}$ 生成的 $\sigma$-代数。当 $X$ 为拓扑空间时，由全体开集生成的 $\sigma$-代数 $\mathcal{B}(X)$ 称为 **Borel $\sigma$-代数**。
>
>   映射 $\mu : \mathcal{F} \to [0, \infty]$ 称为 $(X, \mathcal{F})$ 上的**（正）测度**，若 $\mu(\emptyset) = 0$，且对任意两两不相交列 $\{E_n\}_{n=1}^\infty \subseteq \mathcal{F}$ 满足**可数可加性**：
>
> $$
> \mu\Bigl(\bigsqcup_{n=1}^{\infty} E_n\Bigr) = \sum_{n=1}^{\infty} \mu(E_n).
> $$
>
>   三元组 $(X, \mathcal{F}, \mu)$ 称为**测度空间**。若 $\mu(X) < \infty$ 称其为**有限测度空间**（若 $\mu(X)=1$ 则为**概率空间**）；若存在 $X_n \in \mathcal{F}$ 使 $X = \bigcup_{n=1}^\infty X_n$ 且 $\mu(X_n) < \infty$，称其为**$\sigma$-有限测度空间**；若对任意零测集 $N \in \mathcal{F}$（$\mu(N)=0$）的一切子集 $A \subseteq N$ 均有 $A \in \mathcal{F}$，称测度空间是**完备的**（complete）。

由 De Morgan 律，$\sigma$-代数自动对可数交与集差封闭。可数可加性立刻赋予测度优良的极限连续性。

> [!IMPORTANT] 命题 4.2（测度的基本单调与连续性质）
> 设 $(X, \mathcal{F}, \mu)$ 为测度空间，$A, B, A_n \in \mathcal{F}$：
>
> 1. **单调性与可数次可加性**：若 $A \subseteq B$ 则 $\mu(A) \le \mu(B)$；对任意列 $\{A_n\}$，有 $\mu\bigl(\bigcup_{n=1}^\infty A_n\bigr) \le \sum_{n=1}^\infty \mu(A_n)$。
> 2. **下连续性**：若 $A_1 \subseteq A_2 \subseteq \cdots$，则 $\mu\bigl(\bigcup_{n=1}^\infty A_n\bigr) = \lim_{n\to\infty} \mu(A_n)$。
> 3. **上连续性**：若 $A_1 \supseteq A_2 \supseteq \cdots$ 且**$\mu(A_1) < \infty$**，则 $\mu\bigl(\bigcap_{n=1}^\infty A_n\bigr) = \lim_{n\to\infty} \mu(A_n)$。

**证明.** (1) 若 $A \subseteq B$，则 $B = A \sqcup (B \setminus A)$，故 $\mu(B) = \mu(A) + \mu(B \setminus A) \ge \mu(A)$。对一般集列令 $D_1 = A_1$、$D_n = A_n \setminus \bigcup_{j=1}^{n-1} A_j$，则 $D_n$ 两两不交且 $\bigcup A_n = \bigsqcup D_n$，由 $D_n \subseteq A_n$ 得 $\mu(\bigcup A_n) = \sum \mu(D_n) \le \sum \mu(A_n)$。

  (2) 令 $A_0 = \emptyset$ 与 $D_n = A_n \setminus A_{n-1}$，则 $\bigcup_{n=1}^\infty A_n = \bigsqcup_{n=1}^\infty D_n$ 且 $\sum_{k=1}^n \mu(D_k) = \mu(A_n)$，取 $n \to \infty$ 即得。

  (3) 令 $B_n = A_1 \setminus A_n$，则 $B_1 \subseteq B_2 \subseteq \cdots$ 且 $\bigcup B_n = A_1 \setminus \bigcap A_n$。由 (2) 得 $\mu(A_1 \setminus \bigcap A_n) = \lim_{n\to\infty} \mu(A_1 \setminus A_n)$。因 $\mu(A_1) < \infty$，有限值可合法相减：$\mu(A_1) - \mu(\bigcap A_n) = \lim_{n\to\infty} (\mu(A_1) - \mu(A_n))$，消去 $\mu(A_1)$ 即证。 $\blacksquare$

注意上连续性中 $\mu(A_1) < \infty$ 不可或缺：在 $\mathbb{R}$ 上取 $A_n = [n, +\infty)$，则 $\bigcap A_n = \emptyset$（测度 $0$），却恒有 $m(A_n) = +\infty$。

### 4.1.1 Carathéodory 外测度扩张定理

直接在一整个 $\sigma$-代数上验证可数可加性较为困难；Carathéodory 的构造策略分为两步：先在全体幂集 $\mathcal{P}(X)$ 上定义只要求次可加的**外测度**，再用一条代数切分准则筛出使之严格可加的极大 $\sigma$-代数。

> [!NOTE] 定义 4.3（外测度与 Carathéodory 可测性）
> 称映射 $\mu^* : \mathcal{P}(X) \to [0, \infty]$ 为 $X$ 上的**外测度**（outer measure），若满足：
>
> 1. $\mu^*(\emptyset) = 0$；
> 2. **单调性**：$A \subseteq B \implies \mu^*(A) \le \mu^*(B)$；
> 3. **可数次可加性**：$\mu^*\bigl(\bigcup_{n=1}^\infty A_n\bigr) \le \sum_{n=1}^\infty \mu^*(A_n)$。
>
>   称子集 $E \subseteq X$ 是 **Carathéodory $\mu^*$-可测的**，若它对**任意**测试集 $A \subseteq X$ 满足可加切分条件：
>
> $$
> \mu^*(A) = \mu^*(A \cap E) + \mu^*(A \setminus E), \qquad \forall A \subseteq X. \tag{4.1}
> $$
>
>   记全体 $\mu^*$-可测子集之族为 $\mathcal{M}(\mu^*)$。由于次可加性恒保证 $\mu^*(A) \le \mu^*(A \cap E) + \mu^*(A \setminus E)$，验证 (4.1) 只需对满足 $\mu^*(A) < \infty$ 的测试集检验反向不等式“$\ge$”。

> [!IMPORTANT] 定理 4.4（Carathéodory 扩张定理）
> 设 $\mu^*$ 为 $X$ 上的外测度，则：
>
> 1. $\mathcal{M}(\mu^*)$ 是 $X$ 上的 $\sigma$-代数；
> 2. 限制 $\mu \coloneqq \mu^*|_{\mathcal{M}(\mu^*)}$ 是 $(X, \mathcal{M}(\mu^*))$ 上的**完备测度**（一切满足 $\mu^*(N)=0$ 的集合均属 $\mathcal{M}(\mu^*)$）。

**证明.** 分四步严格证明：

  **第一步（空集、零测集与补集封闭）**。因 $\mu^*(\emptyset) = 0$，显然 $\emptyset \in \mathcal{M}(\mu^*)$；若 $\mu^*(N) = 0$，则由单调性 $\mu^*(A \cap N) \le \mu^*(N) = 0$ 且 $\mu^*(A \setminus N) \le \mu^*(A)$，故 $\mu^*(A \cap N) + \mu^*(A \setminus N) \le \mu^*(A)$，从而 $N \in \mathcal{M}(\mu^*)$，这同时蕴含完备性。由 (4.1) 关于 $E$ 与 $E^c$ 的对称性，立即有 $E \in \mathcal{M}(\mu^*) \iff E^c \in \mathcal{M}(\mu^*)$。

  **第二步（有限并封闭与不交有限可加）**。设 $E_1, E_2 \in \mathcal{M}(\mu^*)$，任取 $A \subseteq X$。先用 $E_1$ 切分 $A$，再用 $E_2$ 切分 $A \setminus E_1$：
  
$$
\begin{aligned}
\mu^*(A)
    &= \mu^*(A \cap E_1) + \mu^*(A \setminus E_1) \\
    &= \mu^*(A \cap E_1) + \mu^*\bigl((A \setminus E_1) \cap E_2\bigr) \\
    &\quad + \mu^*\bigl(A \setminus (E_1 \cup E_2)\bigr).
\end{aligned}
$$

  注意 $A \cap (E_1 \cup E_2) = (A \cap E_1) \cup ((A \setminus E_1) \cap E_2)$，由次可加性立得
  
$$
\mu^*(A) \ge \mu^*\bigl(A \cap (E_1 \cup E_2)\bigr) + \mu^*\bigl(A \setminus (E_1 \cup E_2)\bigr),
$$

  故 $E_1 \cup E_2 \in \mathcal{M}(\mu^*)$。特别地，$\mathcal{M}(\mu^*)$ 构成布尔代数（对有限并、有限交与集差封闭）。进一步，若 $E_1 \cap E_2 = \emptyset$，在 $E_1$ 的切分准则中取测试集 $A \cap (E_1 \cup E_2)$，即得
  
$$
\mu^*\bigl(A \cap (E_1 \cup E_2)\bigr) = \mu^*(A \cap E_1) + \mu^*(A \cap E_2).
$$

  **第三步（不交可数并封闭与可数可加）**。设 $\{E_k\}_{k=1}^\infty \subseteq \mathcal{M}(\mu^*)$ 两两不相交，记 $F_n \coloneqq \bigsqcup_{k=1}^n E_k$ 与 $E \coloneqq \bigsqcup_{k=1}^\infty E_k$。由第二步归纳知 $F_n \in \mathcal{M}(\mu^*)$ 且对一切测试集 $A \subseteq X$ 有
  
$$
\mu^*(A \cap F_n) = \sum_{k=1}^n \mu^*(A \cap E_k).
$$

  再利用 $F_n$ 的切分准则及 $A \setminus E \subseteq A \setminus F_n$ 的单调性，得
  
$$
\begin{aligned}
\mu^*(A)
    &= \mu^*(A \cap F_n) + \mu^*(A \setminus F_n) \\
    &\ge \sum_{k=1}^n \mu^*(A \cap E_k) + \mu^*(A \setminus E).
\end{aligned}
$$

  令 $n \to \infty$，结合外测度的可数次可加性，可得不等式链：
  
$$
\begin{aligned}
\mu^*(A)
    &\ge \sum_{k=1}^{\infty} \mu^*(A \cap E_k) + \mu^*(A \setminus E) \\
    &\ge \mu^*(A \cap E) + \mu^*(A \setminus E) \ge \mu^*(A).
\end{aligned}
$$

  于是中间所有不等号皆取等。其一，$\mu^*(A) = \mu^*(A \cap E) + \mu^*(A \setminus E)$ 证明了 $E \in \mathcal{M}(\mu^*)$；其二，在上式取测试集 $A = E$，即得可数可加性
  
$$
\mu^*(E) = \sum_{k=1}^{\infty} \mu^*(E_k).
$$

  **第四步（一般可数并封闭）**。对任意列 $\{G_k\}_{k=1}^\infty \subseteq \mathcal{M}(\mu^*)$，令 $E_1 = G_1$、$E_k = G_k \setminus \bigcup_{j=1}^{k-1} G_j$。因 $\mathcal{M}(\mu^*)$ 是布尔代数，每个 $E_k \in \mathcal{M}(\mu^*)$ 且两两不交，故由第三步 $\bigcup_{k=1}^\infty G_k = \bigsqcup_{k=1}^\infty E_k \in \mathcal{M}(\mu^*)$。证毕。 $\blacksquare$

当外测度由预测度 $\mu_0 : \mathcal{A}_0 \to [0,\infty]$（定义在布尔代数 $\mathcal{A}_0$ 上且当不交并仍落回 $\mathcal{A}_0$ 时可数可加）按

$$
\mu^*(A) \coloneqq \inf\Bigl\{\sum_{k=1}^\infty \mu_0(E_k) \;\Big|\; A \subseteq \bigcup_{k=1}^\infty E_k,\; E_k \in \mathcal{A}_0\Bigr\}
$$

诱导时，定理 4.4 自动推出 $\mathcal{A}_0 \subseteq \mathcal{M}(\mu^*)$ 且 $\mu^*|_{\mathcal{A}_0} = \mu_0$（即 **Hahn–Kolmogorov 扩张**）；若 $\mu_0$ 是 $\sigma$-有限的，则在 $\sigma(\mathcal{A}_0)$ 上的扩张唯一。

### 4.1.2 Lebesgue 测度与 Vitali 不可测集

在 $\mathbb{R}^d$ 上，对每个开长方体 $Q = \prod_{j=1}^d (a_j, b_j)$ 记体积 $\operatorname{vol}(Q) = \prod_{j=1}^d (b_j - a_j)$，定义 **Lebesgue 外测度**

$$
\begin{aligned}
    m^*(A) \coloneqq \inf\Bigl\{\sum_{k=1}^{\infty} \operatorname{vol}(Q_k) \;\Big|\;
    &A \subseteq \bigcup_{k=1}^{\infty} Q_k, \\
    &Q_k \text{ 为开长方体}\Bigr\}.
  \end{aligned} \tag{4.2}
$$

容易验证 $m^*$ 是 $\mathbb{R}^d$ 上的外测度；将定理 4.4 应用于 $m^*$，所得 $\sigma$-代数 $\mathcal{L}(\mathbb{R}^d) \coloneqq \mathcal{M}(m^*)$ 称为 **Lebesgue 可测集族**，其上的完备测度 $m \coloneqq m^*|_{\mathcal{L}(\mathbb{R}^d)}$ 称为 $d$ 维 **Lebesgue 测度**。

> [!IMPORTANT] 命题 4.5（Lebesgue 测度的基本几何与正则性）
> Lebesgue 测度空间 $(\mathbb{R}^d, \mathcal{L}(\mathbb{R}^d), m)$ 满足：
>
> 1. **覆盖 Borel 集与初等体积一致**：$\mathcal{B}(\mathbb{R}^d) \subsetneq \mathcal{L}(\mathbb{R}^d)$，且对任意开/闭长方体 $Q$ 均有 $m(Q) = \operatorname{vol}(Q)$；
> 2. **平移与仿射变换律**：对任意 $E \in \mathcal{L}(\mathbb{R}^d)$、$h \in \mathbb{R}^d$ 及线性映射 $T : \mathbb{R}^d \to \mathbb{R}^d$，均有 $m(E + h) = m(E)$ 与 $m(T(E)) = |\det T|\, m(E)$；
> 3. **Borel 正则性**：对任意 $E \in \mathcal{L}(\mathbb{R}^d)$，同时存在外开逼近与内紧逼近：
>
> $$
> m(E) = \inf_{\substack{U \supseteq E \\ U \text{ 开}}} m(U) = \sup_{\substack{K \subseteq E \\ K \text{ 紧}}} m(K).
> $$
>
>     特别地，每个 Lebesgue 可测集皆可表为一个 $F_\sigma$ 集并一个零测集（或一个 $G_\delta$ 集挖去一个零测集）。

为何 $\mathcal{B}(\mathbb{R}^d) \subsetneq \mathcal{L}(\mathbb{R}^d)$ 是真包含？从第 1 章定理 1.10 可知，Cantor 三分集 $\mathcal{C} \subset [0,1]$ 测度为零却有连续统势 $|\mathcal{C}| = 2^{\aleph_0}$。因 $m$ 完备，$\mathcal{C}$ 的全部 $2^{2^{\aleph_0}}$ 个子集皆属 $\mathcal{L}(\mathbb{R})$；而由超限递归生成 Borel 层次（沿首个不可数序数 $\omega_1$ 递推）可证 $|\mathcal{B}(\mathbb{R})| = 2^{\aleph_0} < 2^{2^{\aleph_0}} = |\mathcal{L}(\mathbb{R})|$。

那么 $\mathcal{L}(\mathbb{R})$ 能否涵盖整个 $\mathcal{P}(\mathbb{R})$？选择公理（第 1 章定理 1.4）给出了否定答案。

> [!IMPORTANT] 定理 4.6（Vitali 不可测集的存在性）
> 在 ZFC 公理下，存在子集 $V \subseteq [0, 1]$ 使得 $V \notin \mathcal{L}(\mathbb{R})$。更一般地，任何具有正 Lebesgue 外测度的集合均包含不可测子集。

**证明.** 在 $[0, 1]$ 上定义等价关系：$x \sim y \iff x - y \in \mathbb{Q}$。由选择公理，从每个等价类中恰选取一个代表元组成集合 $V \subseteq [0, 1]$。将可数集 $\mathbb{Q} \cap [-1, 1]$ 枚举为 $\{q_k\}_{k=1}^\infty$，并考察平移族 $V_k \coloneqq V + q_k$。

  **第一步（两两不相交）**。若存在 $z \in V_j \cap V_k$，则 $z = v_j + q_j = v_k + q_k$（$v_j, v_k \in V$），于是 $v_j - v_k = q_k - q_j \in \mathbb{Q}$，即 $v_j \sim v_k$。因 $V$ 在每类中仅取一员，必有 $v_j = v_k$，进而 $q_j = q_k$，即 $j = k$。

  **第二步（夹逼包含）**。一方面，$V \subseteq [0,1]$ 且 $q_k \in [-1,1]$，故 $\bigsqcup_{k=1}^\infty V_k \subseteq [-1, 2]$。另一方面，任取 $x \in [0, 1]$，按构造存在唯一 $v \in V$ 使 $x \sim v$，于是 $q \coloneqq x - v \in \mathbb{Q} \cap [-1, 1]$，必等于某个 $q_k$，故 $x = v + q_k \in V_k$。综上得
  
$$
[0, 1] \subseteq \bigsqcup_{k=1}^{\infty} V_k \subseteq [-1, 2].
$$

  **第三步（导出矛盾）**。反设 $V \in \mathcal{L}(\mathbb{R})$。由平移不变性与可数可加性，每个 $V_k \in \mathcal{L}(\mathbb{R})$ 且 $m(V_k) = m(V)$，从而
  
$$
1 = m([0, 1]) \le \sum_{k=1}^{\infty} m(V_k) = \sum_{k=1}^{\infty} m(V) \le m([-1, 2]) = 3.
$$

  然而无穷个相同非负数之和只能取 $0$（当 $m(V) = 0$）或 $+\infty$（当 $m(V) > 0$），不可能落入 $[1, 3]$。矛盾表明 $V \notin \mathcal{L}(\mathbb{R})$。 $\blacksquare$

## 4.2 可测函数、Lebesgue 积分与三大收敛定理

### 4.2.1 可测函数与简单函数逼近

设 $(X, \mathcal{F})$ 为可测空间。函数 $f : X \to [-\infty, \infty]$ 称为**$\mathcal{F}$-可测函数**，若对一切 $a \in \mathbb{R}$ 均有 $\{x \in X \mid f(x) > a\} \in \mathcal{F}$（等价地，对实值函数，任意 Borel 集原像皆属 $\mathcal{F}$）。可测函数类对逐点上下确界与上下极限封闭，实值可测函数还对四则运算（分母非零）及与 Borel 函数复合封闭——这也是它优于 Riemann 可积函数类的重要原因。

若可测函数仅取有限个非负实值，即 $\varphi = \sum_{k=1}^m c_k \mathbf{1}_{E_k}$（$c_k \ge 0,\; E_k \in \mathcal{F}$ 两两不交），称为**非负简单函数**。下面的二进水平集截断把任意非负可测函数纳入简单函数的单调阶梯之中。

> [!IMPORTANT] 命题 4.7（简单函数单调逼近定理）
> 对任意非负可测函数 $f : X \to [0, \infty]$，存在单调不减的非负简单函数列 $0 \le \varphi_1 \le \varphi_2 \le \cdots \le f$ 处处逐点收敛于 $f$；且若 $f$ 有界，收敛是一致的。

**证明.** 对每个 $n \ge 1$，将值域 $[0, n)$ 二进等分为 $n 2^n$ 段并截断顶端：
  
$$
\begin{aligned}
\varphi_n(x) &\coloneqq \sum_{k=0}^{n 2^n - 1} \frac{k}{2^n}\,\mathbf{1}_{\{k 2^{-n} \le f(x) < (k+1) 2^{-n}\}}(x) \\
    &\quad + n\,\mathbf{1}_{\{f(x) \ge n\}}(x).
\end{aligned}
$$

  每次 $n \to n+1$，原区间 $[k 2^{-n}, (k+1) 2^{-n})$ 裂为两半，下半取值不变、上半增加 $2^{-(n+1)}$，顶端阈值也从 $n$ 抬升至 $n+1$，故 $0 \le \varphi_n \le \varphi_{n+1} \le f$。若 $f(x) = \infty$ 则 $\varphi_n(x) = n \to \infty$；若 $f(x) < \infty$，当 $n > f(x)$ 时恒有 $0 \le f(x) - \varphi_n(x) \le 2^{-n} \to 0$，且当 $f \le M$ 且 $n > M$ 时该误差界与 $x$ 无关，即为一致收敛。 $\blacksquare$

> [!NOTE] 定义 4.8（Lebesgue 积分）
> 设 $(X, \mathcal{F}, \mu)$ 为测度空间（约定 $0 \cdot \infty = 0$）。
>
> 1. 对非负简单函数 $\varphi = \sum_{k=1}^m c_k \mathbf{1}_{E_k}$，定义 $\int_X \varphi\,\mathrm{d}\mu \coloneqq \sum_{k=1}^m c_k \mu(E_k) \in [0, \infty]$（不依赖表示方式）。
> 2. 对任意非负可测函数 $f : X \to [0, \infty]$，定义
>
> $$
> \int_X f\,\mathrm{d}\mu \coloneqq \sup\Bigl\{\int_X \varphi\,\mathrm{d}\mu \;\Big|\; 0 \le \varphi \le f,\; \varphi \text{ 为简单函数}\Bigr\}.
> $$
> 3. 对一般实值可测函数 $f$，分解 $f = f^+ - f^-$（$f^\pm = \max(\pm f, 0)$）。若 $\int_X |f|\,\mathrm{d}\mu = \int_X f^+\,\mathrm{d}\mu + \int_X f^-\,\mathrm{d}\mu < \infty$，称 $f$ **Lebesgue 可积**，记作 $f \in L^1(X, \mu)$，并定义 $\int_X f\,\mathrm{d}\mu \coloneqq \int_X f^+\,\mathrm{d}\mu - \int_X f^-\,\mathrm{d}\mu$。复值函数则按实虚部分别定义。

### 4.2.2 三大收敛定理：MCT、Fatou 引理与 DCT

Lebesgue 积分的核心优势不仅在于扩大了可积函数类，更在于以下三条系统的极限与积分换序定理。

> [!IMPORTANT] 定理 4.9（单调收敛定理（MCT / Beppo Levi））
> 设 $\{f_n\}_{n=1}^\infty$ 为 $X$ 上满足 $0 \le f_1 \le f_2 \le \cdots$ 的非负可测函数列，逐点极限记为 $f(x) \coloneqq \lim_{n\to\infty} f_n(x)$。则
>
> $$
> \lim_{n\to\infty} \int_X f_n\,\mathrm{d}\mu = \int_X f\,\mathrm{d}\mu \in [0, \infty].
> $$

**证明.** 由积分单调性，$\int_X f_n\,\mathrm{d}\mu$ 单调不减且以 $\int_X f\,\mathrm{d}\mu$ 为上界，故极限 $L \coloneqq \lim_{n\to\infty} \int_X f_n\,\mathrm{d}\mu$ 存在且满足 $L \le \int_X f\,\mathrm{d}\mu$。

  为证反向不等式 $L \ge \int_X f\,\mathrm{d}\mu$，任取简单函数 $0 \le \varphi \le f$ 及常数 $c \in (0, 1)$，令
  
$$
E_n \coloneqq \{x \in X \mid f_n(x) \ge c\,\varphi(x)\} \in \mathcal{F}.
$$

  因 $f_n$ 递增，有 $E_1 \subseteq E_2 \subseteq \cdots$。再检验 $\bigcup_{n=1}^\infty E_n = X$：对任意 $x \in X$，若 $\varphi(x) = 0$ 则 $x \in E_1$；若 $\varphi(x) > 0$，因 $f_n(x) \uparrow f(x) \ge \varphi(x) > c\,\varphi(x)$，必存在 $n$ 使 $f_n(x) \ge c\,\varphi(x)$，即 $x \in E_n$。

  设 $\varphi = \sum_{j=1}^m a_j \mathbf{1}_{A_j}$。由测度下连续性（命题 4.2(2)），$\mu(A_j \cap E_n) \uparrow \mu(A_j)$，于是对每个 $n$ 有
  
$$
\int_X f_n\,\mathrm{d}\mu \ge \int_{E_n} f_n\,\mathrm{d}\mu \ge c \int_{E_n} \varphi\,\mathrm{d}\mu = c \sum_{j=1}^m a_j \mu(A_j \cap E_n).
$$

  先令 $n \to \infty$ 得 $L \ge c \int_X \varphi\,\mathrm{d}\mu$；再令 $c \uparrow 1$ 得 $L \ge \int_X \varphi\,\mathrm{d}\mu$；最后对一切满足 $0 \le \varphi \le f$ 的简单函数取上确界，立得 $L \ge \int_X f\,\mathrm{d}\mu$。 $\blacksquare$

由定理 4.9 与命题 4.7 立即推得：非负可测函数积分满足可加性 $\int (f+g) = \int f + \int g$，以及非负级数逐项积分恒等式 $\int_X \sum_{n=1}^\infty g_n\,\mathrm{d}\mu = \sum_{n=1}^\infty \int_X g_n\,\mathrm{d}\mu$。当单调性不成立时，积分质量可能在极限过程中向无穷远处逃逸或向零测集集中，但不会凭空增加，这正是 Fatou 引理的直观含义。

> [!IMPORTANT] 引理 4.10（Fatou 引理）
> 设 $\{f_n\}_{n=1}^\infty$ 为任意非负可测函数列，则
>
> $$
> \int_X \liminf_{n\to\infty} f_n\,\mathrm{d}\mu \le \liminf_{n\to\infty} \int_X f_n\,\mathrm{d}\mu.
> $$

**证明.** 对每个 $k \ge 1$，定义 $g_k \coloneqq \inf_{n \ge k} f_n$。则 $g_k$ 非负可测，单调递增且 $g_k \uparrow \liminf_{n\to\infty} f_n$。对一切 $n \ge k$ 均有 $g_k \le f_n$，从而 $\int_X g_k\,\mathrm{d}\mu \le \inf_{n \ge k} \int_X f_n\,\mathrm{d}\mu$。两边令 $k \to \infty$ 并对左端应用单调收敛定理 4.9，即得
  
$$
\int_X \liminf_{n\to\infty} f_n\,\mathrm{d}\mu = \lim_{k\to\infty} \int_X g_k\,\mathrm{d}\mu \le \liminf_{n\to\infty} \int_X f_n\,\mathrm{d}\mu. \qedhere
$$ $\blacksquare$

严格不等号极易发生：取 $f_n = \mathbf{1}_{[n, n+1]}$（质量逃向无穷）或 $f_n = n\,\mathbf{1}_{(0, 1/n)}$（质量塌缩为尖峰），均有 $f_n \to 0$ 处处成立，但 $0 = \int \liminf f_n < \liminf \int f_n = 1$。为排除质量逃逸与集中现象，只需给出一个可积的控制函数 $g$。

> [!IMPORTANT] 定理 4.11（Lebesgue 控制收敛定理（DCT））
> 设 $\{f_n\}_{n=1}^\infty$ 与 $f$ 为实/复值可测函数（若 $\mu$ 完备则 $f$ 的可测性自动成立），满足 $f_n \to f$ $\mu$-a.e.，且存在非负可积函数 $g \in L^1(X, \mu)$ 使 $|f_n| \le g$ $\mu$-a.e. 对一切 $n$ 成立。则 $f \in L^1(X, \mu)$，且
>
> $$
> \lim_{n\to\infty} \int_X |f_n - f|\,\mathrm{d}\mu = 0, \qquad \lim_{n\to\infty} \int_X f_n\,\mathrm{d}\mu = \int_X f\,\mathrm{d}\mu.
> $$

**证明.** 在零测集上修正不影响积分，不妨设收敛、控制与 $g < \infty$ 处处成立。由 $|f| = \lim |f_n| \le g \in L^1$ 知 $f \in L^1(\mu)$，且 $|f_n - f| \le 2g$。对非负函数列 $h_n \coloneqq 2g - |f_n - f| \ge 0$ 应用 Fatou 引理 4.10：
  
$$
\begin{aligned}
\int_X 2g\,\mathrm{d}\mu
    &= \int_X \liminf_{n\to\infty} \bigl(2g - |f_n - f|\bigr)\,\mathrm{d}\mu \\
    &\le \liminf_{n\to\infty} \int_X \bigl(2g - |f_n - f|\bigr)\,\mathrm{d}\mu \\
    &= \int_X 2g\,\mathrm{d}\mu - \limsup_{n\to\infty} \int_X |f_n - f|\,\mathrm{d}\mu.
\end{aligned}
$$

  因 $\int_X 2g\,\mathrm{d}\mu < \infty$，两边消去得 $\limsup_{n\to\infty} \int_X |f_n - f|\,\mathrm{d}\mu \le 0$，即 $\int_X |f_n - f|\,\mathrm{d}\mu \to 0$；再由 $|\int f_n - \int f| \le \int |f_n - f|$ 即证极限换序。 $\blacksquare$

控制收敛定理给出了 $L^1$ 收敛的充分条件，但在概率论与鞅论（卷七·第 2 章）中往往无法找到单一控制函数 $g \in L^1$。精确刻画 $L^1$ 收敛的充要条件需要引入**依测度收敛**与**一致可积性**：

> [!NOTE] 定义 4.12（依测度收敛与一致可积性）
> 设 $(X, \mathcal{F}, \mu)$ 为测度空间，$\{f_n\}_{n=1}^\infty$ 与 $f$ 为实/复值可测函数。
>
> 1. 称 $f_n$ **依测度收敛**（convergence in measure）于 $f$，记作 $f_n \xrightarrow{\mu} f$，若对一切 $\eta > 0$ 均有 $\lim_{n\to\infty} \mu\bigl(\{|f_n - f| > \eta\}\bigr) = 0$。
> 2. 称集族 $\mathcal{C} \subseteq L^1(X, \mu)$ 是**等度可积的**（equi-integrable），若对任意 $\varepsilon > 0$ 存在 $\delta > 0$，使对一切满足 $\mu(E) < \delta$ 的 $E \in \mathcal{F}$ 皆有 $\sup_{f \in \mathcal{C}} \int_E |f|\,\mathrm{d}\mu < \varepsilon$。在有限测度空间（$\mu(X) < \infty$）中，称 $\mathcal{C}$ **一致可积**（uniformly integrable, UI），若
>
> $$
> \lim_{K \to \infty} \sup_{f \in \mathcal{C}} \int_{\{|f| > K\}} |f|\,\mathrm{d}\mu = 0.
> $$

容易验证，当 $\mu(X) < \infty$ 时，**一致可积等价于 $L^1$ 一致有界（$\sup_{f \in \mathcal{C}} \|f\|_1 < \infty$）且等度可积**：若一致可积，取 $K$ 使截断尾部积分 $< \varepsilon/2$，立得 $\|f\|_1 \le K\mu(X) + \varepsilon/2$，且当 $\mu(E) < \delta \coloneqq \varepsilon/(2K)$ 时 $\int_E |f| \le K\mu(E) + \varepsilon/2 < \varepsilon$；反之由 Markov 不等式 $\mu(\{|f|>K\}) \le K^{-1}\sup\|f\|_1$，取 $K$ 充分大使测度小于 $\delta$ 即得截断尾趋零。典型例子包括被单一 $g \in L^1$ 控制的族，以及 $L^p$（$p > 1$）一致有界族（由 $\int_{\{|f|>K\}} |f| \le K^{1-p}\|f\|_p^p \to 0$）。

> [!IMPORTANT] 定理 4.13（Vitali 收敛定理）
> 设 $(X, \mathcal{F}, \mu)$ 为有限测度空间（$\mu(X) < \infty$），$\{f_n\}_{n=1}^\infty \subseteq L^1(X, \mu)$，$f$ 为可测函数。则以下两条等价：
>
> 1. $f \in L^1(X, \mu)$ 且 $f_n \to f$ 于 $L^1(X, \mu)$ 中强收敛（$\lim_{n\to\infty} \int_X |f_n - f|\,\mathrm{d}\mu = 0$）；
> 2. $f_n \xrightarrow{\mu} f$ 且函数列 $\{f_n\}_{n=1}^\infty$ **一致可积**。

**证明.** **(i) $\Rightarrow$ (ii)**：由 Markov 不等式，$\mu(\{|f_n - f| > \eta\}) \le \eta^{-1}\|f_n - f\|_1 \to 0$，故 $f_n \xrightarrow{\mu} f$，且明显 $\sup_n \|f_n\|_1 < \infty$。任给 $\varepsilon > 0$，取 $N$ 使对一切 $n > N$ 有 $\|f_n - f\|_1 < \varepsilon/2$。对单个 $L^1$ 函数 $h$，由 DCT 易知 $\lim_{\mu(E)\to 0} \int_E |h|\,\mathrm{d}\mu = 0$（可先截断 $|h|\wedge M$）。对有限族 $\{f, f_1, \dots, f_N\}$ 选取公共 $\delta > 0$，使当 $\mu(E) < \delta$ 时有 $\int_E |f|\,\mathrm{d}\mu < \varepsilon/2$ 且 $\max_{1\le n\le N}\int_E |f_n|\,\mathrm{d}\mu < \varepsilon$。对 $n > N$，则有 $\int_E |f_n|\,\mathrm{d}\mu \le \|f_n - f\|_1 + \int_E |f|\,\mathrm{d}\mu < \varepsilon$，故 $\{f_n\}$ 等度可积，从而一致可积。

  **(ii) $\Rightarrow$ (i)**：先证 $f \in L^1(\mu)$。因 $f_n \xrightarrow{\mu} f$，可逐项抽取递增下标 $n_k$ 使 $\mu(A_k) < 2^{-k}$，其中 $A_k \coloneqq \{|f_{n_k} - f| > 2^{-k}\}$。由命题 4.2(1)，对任意 $N$ 有 $\mu\bigl(\bigcap_{m=1}^\infty \bigcup_{k=m}^\infty A_k\bigr) \le \sum_{k=N}^\infty 2^{-k} = 2^{1-N} \to 0$，故子列 $f_{n_k} \to f$ $\mu$-a.e.。再由 Fatou 引理 4.10 与一致可积蕴含的 $L^1$ 有界性，立得 $\int_X |f|\,\mathrm{d}\mu \le \liminf_{k\to\infty} \int_X |f_{n_k}|\,\mathrm{d}\mu \le \sup_n \|f_n\|_1 < \infty$，即 $f \in L^1(\mu)$。

  现任取 $\varepsilon > 0$。由 $\{f_n\}$ 等度可积及 $f \in L^1(\mu)$，取 $\delta > 0$ 使当 $\mu(E) < \delta$ 时同时有 $\sup_n \int_E |f_n|\,\mathrm{d}\mu < \varepsilon/3$ 与 $\int_E |f|\,\mathrm{d}\mu < \varepsilon/3$。令 $\eta \coloneqq \frac{\varepsilon}{3(\mu(X)+1)}$ 并记 $E_n \coloneqq \{|f_n - f| > \eta\}$。因 $f_n \xrightarrow{\mu} f$，存在 $N$ 使对一切 $n \ge N$ 均有 $\mu(E_n) < \delta$。于是对一切 $n \ge N$：
  
$$
\begin{aligned}
\int_X |f_n - f|\,\mathrm{d}\mu
    &= \int_{E_n} |f_n - f|\,\mathrm{d}\mu + \int_{X \setminus E_n} |f_n - f|\,\mathrm{d}\mu \\
    &\le \int_{E_n} |f_n|\,\mathrm{d}\mu + \int_{E_n} |f|\,\mathrm{d}\mu + \eta\,\mu(X) \\
    &< \frac{\varepsilon}{3} + \frac{\varepsilon}{3} + \frac{\varepsilon}{3} = \varepsilon,
\end{aligned}
$$

  即证 $f_n \to f$ 于 $L^1(X, \mu)$。 $\blacksquare$

> **注 4.14（一般测度空间上的 Vitali 定理）**：
  当 $\mu(X) = \infty$ 时，除等度可积性外，还需排除质量逃向无穷远，即补充**一致胎紧条件**（uniform tightness）：对任意 $\varepsilon > 0$，存在有限测度集 $F \in \mathcal{F}$（$\mu(F) < \infty$）使 $\sup_n \int_{X \setminus F} |f_n|\,\mathrm{d}\mu < \varepsilon$。在此两条与 $f_n \xrightarrow{\mu} f$ 同时成立时，仍有 $f_n \to f$ 于 $L^1(X, \mu)$（反之亦然）；控制收敛定理 4.11 恰为其特例。该定理将在卷七·第 2 章一致可积闭鞅定理中直接作为核心工具使用。

### 4.2.3 Littlewood 三原则：Egorov 与 Lusin 定理

Littlewood 曾精辟总结测度论的几何直觉：在有限测度空间上，*几乎每个可测集近乎有限个区间之并，几乎每个可测函数近乎连续函数，几乎每个逐点收敛序列近乎一致收敛*。后两条分别对应下面的 Egorov 定理与 Lusin 定理。

> [!IMPORTANT] 定理 4.15（Egorov 定理）
> 设 $(X, \mathcal{F}, \mu)$ 为**有限测度空间**（$\mu(X) < \infty$），实/复值可测函数列 $f_n \to f$ $\mu$-a.e.。则对任意 $\varepsilon > 0$，存在可测集 $E \in \mathcal{F}$ 满足 $\mu(X \setminus E) < \varepsilon$，使得 $f_n \to f$ 在 $E$ 上**一致收敛**。

**证明.** 挖去零测集不妨设 $f_n \to f$ 处处成立。对每对正整数 $k, N \ge 1$，构造“尾部越界集”
  
$$
B_{k, N} \coloneqq \bigcup_{n=N}^{\infty} \Bigl\{x \in X \;\Big|\; |f_n(x) - f(x)| \ge \frac{1}{k}\Bigr\} \in \mathcal{F}.
$$

  固定 $k$，当 $N \uparrow \infty$ 时集列 $B_{k,N}$ 单调递降，且因 $f_n \to f$ 处处成立，有 $\bigcap_{N=1}^\infty B_{k,N} = \emptyset$。由于 $\mu(X) < \infty$，由测度上连续性（命题 4.2(3)）得 $\lim_{N\to\infty} \mu(B_{k,N}) = 0$。从而对每个 $k \ge 1$ 可选定整数 $N_k$ 使 $\mu(B_{k, N_k}) < \varepsilon / 2^k$。令
  
$$
F \coloneqq \bigcup_{k=1}^{\infty} B_{k, N_k}, \qquad E \coloneqq X \setminus F.
$$

  则 $\mu(X \setminus E) = \mu(F) \le \sum_{k=1}^\infty \mu(B_{k, N_k}) < \sum_{k=1}^\infty \varepsilon 2^{-k} = \varepsilon$。而对任意 $k \ge 1$、一切 $n \ge N_k$ 及任意 $x \in E$，因 $x \notin B_{k, N_k}$，均有 $|f_n(x) - f(x)| < 1/k$，故 $f_n \to f$ 在 $E$ 上一致收敛。 $\blacksquare$

> [!IMPORTANT] 定理 4.16（Lusin 定理）
> 设 $E \in \mathcal{L}(\mathbb{R}^d)$ 满足 $m(E) < \infty$，$f : E \to \mathbb{R}$ 为 Lebesgue 可测函数（几乎处处有限）。则对任意 $\varepsilon > 0$，存在紧子集 $K \subseteq E$ 使得 $m(E \setminus K) < \varepsilon$，且限制函数 $f|_K : K \to \mathbb{R}$ 在子空间拓扑下**连续**。

**证明.** **第一步（简单函数情形）**。设 $\varphi = \sum_{j=1}^N c_j \mathbf{1}_{A_j}$，其中 $E = \bigsqcup_{j=1}^N A_j$ 为可测分划。由 Lebesgue 测度的内紧正则性（命题 4.5(3)），对每个 $j$ 取紧集 $K_j \subseteq A_j$ 使 $m(A_j \setminus K_j) < \varepsilon / N$。令 $K = \bigcup_{j=1}^N K_j$，则 $K$ 紧致且 $m(E \setminus K) < \varepsilon$。因两两不交的有限族紧集间具有严格正距离，$\varphi$ 在 $K$ 的每个点附近局部常值，故 $\varphi|_K$ 连续。

  **第二步（一般可测函数）**。按 $f = f^+ - f^-$ 与命题 4.7，存在简单函数列 $\varphi_n \to f$ $m$-a.e.。对每个 $n \ge 1$ 应用第一步，取紧集 $K_n \subseteq E$ 使 $m(E \setminus K_n) < \varepsilon / 2^{n+1}$ 且 $\varphi_n|_{K_n}$ 连续。再由 Egorov 定理 4.15，存在可测集 $B \subseteq E$ 使 $m(E \setminus B) < \varepsilon / 4$ 且 $\varphi_n \to f$ 在 $B$ 上一致收敛；最后取紧集 $K_0 \subseteq B$ 使 $m(B \setminus K_0) < \varepsilon / 4$。令
  
$$
K \coloneqq K_0 \cap \bigcap_{n=1}^{\infty} K_n.
$$

  则 $K \subseteq E$ 为紧集（闭集交紧集），且
  
$$
m(E \setminus K) \le m(E \setminus K_0) + \sum_{n=1}^{\infty} m(E \setminus K_n) < \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon.
$$

  在 $K$ 上，连续函数列 $\varphi_n|_K$ 一致收敛于 $f|_K$，故 $f|_K$ 连续。 $\blacksquare$

注意 Lusin 定理断言的是*限制* $f|_K$ 连续，而非 $f$ 在 $K$ 中各点作为 $\mathbb{R}^d$ 上函数连续：例如 Dirichlet 函数 $D = \mathbf{1}_\mathbb{Q}$ 处处不连续，但挖去零测集 $\mathbb{Q}$ 后 $D|_{\mathbb{R}\setminus\mathbb{Q}} \equiv 0$ 连续。结合第 2 章 Tietze 延拓定理（定理 2.8），甚至可构造全局连续函数 $g \in C(\mathbb{R}^d)$ 使 $m(\{f \neq g\}) < \varepsilon$。

## 4.3 乘积测度、单调类思路与 Fubini–Tonelli 换序定理

微积分中的重积分化累次积分在一般测度空间上如何严密化？设 $(X, \mathcal{F}_1, \mu)$ 与 $(Y, \mathcal{F}_2, \nu)$ 为两个测度空间。在笛卡尔积 $X \times Y$ 上，定义**乘积 $\sigma$-代数** $\mathcal{F}_1 \otimes \mathcal{F}_2$ 为全体可测矩形 $\{A \times B \mid A \in \mathcal{F}_1,\, B \in \mathcal{F}_2\}$ 生成的 $\sigma$-代数（按卷一·第 5 章视角，它是使两个坐标投影均成为可测态射的最粗 $\sigma$-代数）。对 $E \subseteq X \times Y$ 与 $x \in X, y \in Y$，定义**截面** $E_x \coloneqq \{y \in Y \mid (x, y) \in E\}$ 与 $E^y \coloneqq \{x \in X \mid (x, y) \in E\}$。

为将矩形上的性质推广到整个 $\mathcal{F}_1 \otimes \mathcal{F}_2$，我们需要测度论中常用的集合归纳工具——Dynkin $\pi$-$\lambda$ 定理（与 Halmos 单调类定理等价）。

> [!IMPORTANT] 引理 4.17（Dynkin $\pi$-$\lambda$ 定理）
> 设 $\mathcal{P} \subseteq \mathcal{P}(\Omega)$ 是对有限交封闭的**$\pi$-系**，$\mathcal{D} \subseteq \mathcal{P}(\Omega)$ 是包含 $\Omega$、对真差（$A \subseteq B \Rightarrow B \setminus A \in \mathcal{D}$）及递增可数并封闭的**$\lambda$-系（Dynkin 系）**。若 $\mathcal{P} \subseteq \mathcal{D}$，则必有 $\sigma(\mathcal{P}) \subseteq \mathcal{D}$。

**证明.** 令 $\mathcal{D}_0$ 为包含 $\mathcal{P}$ 的最小 $\lambda$-系。只需证明 $\mathcal{D}_0$ 对有限交封闭，因为既对有限交封闭又对补与递增并封闭的集族必是 $\sigma$-代数。对任一 $A \in \mathcal{D}_0$，考察 $\mathcal{D}_A \coloneqq \{B \in \mathcal{D}_0 \mid A \cap B \in \mathcal{D}_0\}$，容易逐条验证 $\mathcal{D}_A$ 仍是 $\lambda$-系。若 $A \in \mathcal{P}$，因 $\mathcal{P}$ 是 $\pi$-系故 $\mathcal{P} \subseteq \mathcal{D}_A$，由最小性得 $\mathcal{D}_0 \subseteq \mathcal{D}_A$。由此反推：对任意 $B \in \mathcal{D}_0$ 皆有 $\mathcal{P} \subseteq \mathcal{D}_B$，再由最小性得 $\mathcal{D}_0 \subseteq \mathcal{D}_B$，即 $\mathcal{D}_0$ 对有限交封闭。故 $\sigma(\mathcal{P}) \subseteq \mathcal{D}_0 \subseteq \mathcal{D}$。 $\blacksquare$

> [!IMPORTANT] 定理 4.18（乘积测度的存在唯一性）
> 设 $(X, \mathcal{F}_1, \mu)$ 与 $(Y, \mathcal{F}_2, \nu)$ 为**$\sigma$-有限测度空间**。则对任意 $E \in \mathcal{F}_1 \otimes \mathcal{F}_2$：
>
> 1. 一切截面满足 $E_x \in \mathcal{F}_2$、$E^y \in \mathcal{F}_1$，且映射 $x \mapsto \nu(E_x)$ 与 $y \mapsto \mu(E^y)$ 分别 $\mathcal{F}_1$-可测与 $\mathcal{F}_2$-可测；
> 2. 存在唯一测度 $\mu \times \nu$（称为**乘积测度**）于 $(X \times Y, \mathcal{F}_1 \otimes \mathcal{F}_2)$ 上满足 $(\mu \times \nu)(A \times B) = \mu(A)\nu(B)$，且由截面公式给出：
>
> $$
> (\mu \times \nu)(E) = \int_X \nu(E_x)\,\mathrm{d}\mu(x) = \int_Y \mu(E^y)\,\mathrm{d}\nu(y).
> $$

**证明梗概.** 先设 $\mu(X) < \infty, \nu(Y) < \infty$。令 $\mathcal{D}$ 为满足 $x \mapsto \nu(E_x)$、$y \mapsto \mu(E^y)$ 可测且 $\int_X \nu(E_x)\,\mathrm{d}\mu(x) = \int_Y \mu(E^y)\,\mathrm{d}\nu(y)$ 的全部集合 $E \in \mathcal{F}_1 \otimes \mathcal{F}_2$。显然矩形族 $\mathcal{P} = \{A \times B\}$ 是 $\pi$-系且 $\mathcal{P} \subseteq \mathcal{D}$；利用有限测度下集差可减性与单调收敛定理，立知 $\mathcal{D}$ 是 $\lambda$-系，故由引理 4.17 得 $\mathcal{D} = \mathcal{F}_1 \otimes \mathcal{F}_2$。定义 $(\mu\times\nu)(E) \coloneqq \int_X \nu(E_x)\,\mathrm{d}\mu(x)$，由 MCT 验得其为测度；若另一测度 $\pi$ 在矩形上与 $\mu\times\nu$ 一致，则 $\{\pi(E)=(\mu\times\nu)(E)\}$ 亦构成包含 $\mathcal{P}$ 的 $\lambda$-系，从而 $\pi = \mu \times \nu$。对一般 $\sigma$-有限空间，取递增有限测度耗尽 $X_k \uparrow X,\; Y_k \uparrow Y$，限制在 $X_k \times Y_k$ 上应用有限情形再令 $k \to \infty$ 借 MCT 过渡即证。 $\blacksquare$

由乘积测度出发，沿“指示函数 $\to$ 简单函数 $\to$ 非负可测函数 $\to$ $L^1$ 函数”的标准逼近路径，即可得到重积分换序的基本定理：

```mermaid
flowchart LR
    n0_0["1_E"]
    n0_1["简单函数  φ"]
    n0_2["f ≥ 0 （Tonelli）"]
    n0_3["f ∈ L^1 （Fubini）"]
    n0_0 -->|"线性性"| n0_1
    n0_1 -->|"MCT"| n0_2
    n0_2 -->|"f=f^+-f^-"| n0_3
```

> [!IMPORTANT] 定理 4.19（Tonelli 与 Fubini 换序定理）
> 设 $(X, \mathcal{F}_1, \mu)$ 与 $(Y, \mathcal{F}_2, \nu)$ 为 $\sigma$-有限测度空间，$f : X \times Y \to [-\infty, \infty]$ 为 $\mathcal{F}_1 \otimes \mathcal{F}_2$-可测函数。
>
> 1. **（Tonelli 定理，非负情形）** 若 $f \ge 0$，则 $x \mapsto \int_Y f(x,y)\,\mathrm{d}\nu(y)$ 与 $y \mapsto \int_X f(x,y)\,\mathrm{d}\mu(x)$ 分别可测，且允许无条件换序（取值为 $[0,\infty]$）：
>
> $$
> \begin{aligned}
> \int_{X \times Y} f\,\mathrm{d}(\mu \times \nu)
>       &= \int_X \Bigl(\int_Y f(x,y)\,\mathrm{d}\nu(y)\Bigr)\mathrm{d}\mu(x) \\
>       &= \int_Y \Bigl(\int_X f(x,y)\,\mathrm{d}\mu(x)\Bigr)\mathrm{d}\nu(y).
> \end{aligned}
> $$
> 2. **（Fubini 定理，可积情形）** 若 $f \in L^1(\mu \times \nu)$（实践中常先对 $|f|$ 应用 Tonelli 判定任一累次积分有限），则对 $\mu$-a.e. $x$ 有 $f(x,\cdot) \in L^1(\nu)$，对 $\nu$-a.e. $y$ 有 $f(\cdot,y) \in L^1(\mu)$，两累次积分函数分属 $L^1(\mu)$ 与 $L^1(\nu)$，且上式等号精确成立。

**证明.** (1) 当 $f = \mathbf{1}_E$ 时即为定理 4.18(2)；由积分线性性立即推广至一切非负简单函数。对一般 $f \ge 0$，取单调逼近简单函数列 $0 \le \varphi_n \uparrow f$（命题 4.7），对固定 $x$ 有 $\varphi_n(x, \cdot) \uparrow f(x, \cdot)$，由 MCT 得 $g_n(x) \coloneqq \int_Y \varphi_n(x, y)\,\mathrm{d}\nu(y) \uparrow \int_Y f(x,y)\,\mathrm{d}\nu(y)$（从而后者可测），再对外层积分用一次 MCT 即得 Tonelli 恒等式。

  (2) 将 $f = f^+ - f^-$ 拆为正负部。因 $f^\pm \le |f| \in L^1(\mu \times \nu)$，对 $f^+$ 与 $f^-$ 应用 (1) 知 $\int_X (\int_Y f^\pm\,\mathrm{d}\nu)\,\mathrm{d}\mu < \infty$，从而使内层积分为 $+\infty$ 的 $x$ 构成 $\mu$-零测集。在此零测集外 $f(x, \cdot) \in L^1(\nu)$ 且 $\int_Y f = \int_Y f^+ - \int_Y f^-$，将 $f^+$ 与 $f^-$ 的 Tonelli 恒等式相减即得 Fubini 恒等式。 $\blacksquare$

特别提醒：在 $\mathbb{R}^{d_1} \times \mathbb{R}^{d_2}$ 上，$\mathcal{L}(\mathbb{R}^{d_1}) \otimes \mathcal{L}(\mathbb{R}^{d_2}) \subsetneq \mathcal{L}(\mathbb{R}^{d_1+d_2})$（例如 $\{0\} \times V$ 是 $\mathbb{R}^2$ 的零测集因而是 Lebesgue 可测集，但其 $x=0$ 截面为 Vitali 不可测集 $V$），完备化 $\overline{m_{d_1} \times m_{d_2}}$ 才给出完整的 $m_{d_1+d_2}$，相应版本下“截面可测”仅需在几乎处处意义下成立，定理 4.19 依然成立。此外，作为 Tonelli 定理的几何特例，对非负可测函数 $f$ 考察图下区域 $U_f = \{(x, t) \in X \times (0, \infty) \mid t < f(x)\}$，立得**层蛋糕公式**（第 6 章命题 6.11 的基石）：

$$
\int_X f\,\mathrm{d}\mu = \int_0^{\infty} \mu\bigl(\{x \in X \mid f(x) > t\}\bigr)\,\mathrm{d} t.
$$

> [!WARNING] Fubini 换序的两个关键前提：绝对可积性与 $\sigma$-有限性
> 1. **丢失 $L^1$ 绝对可积条件**：在单位正方形 $[0, 1]^2$ 上考察奇异核函数
>
> $$
> f(x, y) \coloneqq \frac{x^2 - y^2}{(x^2 + y^2)^2} \qquad ((x,y) \neq (0,0)), \qquad f(0,0)=0.
> $$
>
>     注意到 $\partial_y \bigl(\frac{y}{x^2+y^2}\bigr) = \frac{x^2 - y^2}{(x^2+y^2)^2}$，于是先对 $y$ 积分再对 $x$ 积分得
>
> $$
> \int_0^1 \Bigl(\int_0^1 \frac{x^2 - y^2}{(x^2+y^2)^2}\,\mathrm{d} y\Bigr)\mathrm{d} x = \int_0^1 \frac{\mathrm{d} x}{1 + x^2} = \frac{\pi}{4}.
> $$
>
>     然而由反对称性 $f(y, x) = -f(x, y)$，交换次序却得相反数：
>
> $$
> \int_0^1 \Bigl(\int_0^1 \frac{x^2 - y^2}{(x^2+y^2)^2}\,\mathrm{d} x\Bigr)\mathrm{d} y = -\frac{\pi}{4} \neq \frac{\pi}{4}.
> $$
>
>     原因在于极坐标下 $|f(r\cos\theta, r\sin\theta)| = r^{-2}|\cos 2\theta|$，从而 $\iint_{[0,1]^2} |f|\,\mathrm{d} x\,\mathrm{d} y \ge \int_0^1 r^{-2} \cdot r\,\mathrm{d} r \int_0^{\pi/2}|\cos 2\theta|\,\mathrm{d}\theta = +\infty$，正负奇异质量在原点处对数发散且彼此抵消，因此不可跳过对 $|f|$ 的 Tonelli 可积性检验而直接换序。
> 2. **丢失 $\sigma$-有限条件**：在 $[0,1] \times [0,1]$ 上令 $\mu = m$（Lebesgue 测度）、$\nu = \#$（不可数集上的计数测度，**非 $\sigma$-有限**），取对角线示性函数 $f(x,y) = \mathbf{1}_{\{x=y\}}$。则 $\int_0^1 (\int_0^1 f\,\mathrm{d}\nu(y))\,\mathrm{d}\mu(x) = \int_0^1 1\,\mathrm{d} x = 1$，而 $\int_0^1 (\int_0^1 f\,\mathrm{d}\mu(x))\,\mathrm{d}\nu(y) = \int_0^1 0\,\mathrm{d}\#(y) = 0$，即使 $f \ge 0$ 也不能交换积分次序。

### 4.3.1 无穷乘积概率空间与 Kolmogorov 扩张定理

定理 4.18 处理了有限个空间的乘积测度。要严格构造随机序列 $(X_1, X_2, \dots)$ 或连续时间随机过程 $(X_t)_{t \in [0, \infty)}$（卷七·第 1–3 章），必须在任意指标集 $T$ 的无穷乘积空间 $\Omega \coloneqq \prod_{t \in T} S_t$ 上，从相容的有限维分布拼装出唯一的全局概率测度。

对 $T$ 中每个由两两互异元素组成的非空有限有序元组 $F = (t_1, \dots, t_k)$，记有限乘积 $S_F \coloneqq \prod_{j=1}^k S_{t_j}$ 及典范投影 $\pi_F : \Omega \to S_F$；当 $F$ 的全部坐标均出现于互异元组 $G$ 中时，记相应坐标投影为 $\pi_{G, F} : S_G \to S_F$。无穷乘积 $\sigma$-代数 $\bigotimes_{t \in T} \mathcal{B}(S_t)$ 定义为由全部**可测柱集**（cylinder sets）$\pi_F^{-1}(B)$ 生成的 $\sigma$-代数，其中 $F$ 遍历 $T$ 中所有由两两互异指标组成的非空有限元组，$B \in \mathcal{B}(S_F)$。

> [!IMPORTANT] 定理 4.20（Kolmogorov 扩张（相容性）定理）
> 设 $T$ 为任意非空指标集，对每个 $t \in T$ 设 $(S_t, d_t)$ 为 **Polish 空间**（完备可分度量空间，如 $\mathbb{R}^d$），配 Borel $\sigma$-代数 $\mathcal{B}(S_t)$。假设对 $T$ 中每个由两两互异指标组成的非空有限有序元组 $F = (t_1, \dots, t_k)$ 均给定概率测度 $\mu_F$ 于 $(S_F, \mathcal{B}(S_F))$ 上，满足以下两条**相容性条件**：
>
> 1. **置换不变性**：对任意置换 $\sigma \in S_k$，坐标重排映射 $\tau_\sigma(x_1, \dots, x_k) \coloneqq (x_{\sigma(1)}, \dots, x_{\sigma(k)})$ 满足 $(\tau_\sigma)_* \mu_{(t_1,\dots,t_k)} = \mu_{(t_{\sigma(1)},\dots,t_{\sigma(k)})}$；
> 2. **边缘相容性**：对任意两两互异的有限元组 $F = (t_1, \dots, t_k)$ 与任一不在 $F$ 中的新增指标 $t_{k+1}$，边缘投影满足
>
> $$
> \mu_{(t_1,\dots,t_k, t_{k+1})}(B \times S_{t_{k+1}}) = \mu_F(B), \qquad \forall B \in \mathcal{B}(S_F).
> $$
>
>   则存在**唯一的**概率测度 $\mathbb{P}$ 于 $\bigl(\prod_{t\in T} S_t,\, \bigotimes_{t\in T} \mathcal{B}(S_t)\bigr)$ 上，使得对一切由两两互异指标组成的非空有限元组 $F$ 均有 $(\pi_F)_* \mathbb{P} = \mu_F$。

**证明.** 令 $\mathcal{A}_0$ 为全部可测柱集 $\pi_F^{-1}(B)$ 构成的布尔代数。由两条相容性条件，集合函数 $\mathbb{P}_0(\pi_F^{-1}(B)) \coloneqq \mu_F(B)$ 不依赖表示元组 $F$ 的选取，在 $\mathcal{A}_0$ 上良定义且有限可加，并满足 $\mathbb{P}_0(\Omega) = 1$。若能证明 $\mathbb{P}_0$ 是 $\mathcal{A}_0$ 上的预测度（等价于对递降柱集列 $C_1 \supseteq C_2 \supseteq \cdots$，若 $\bigcap_{m=1}^\infty C_m = \emptyset$ 则 $\lim_{m\to\infty} \mathbb{P}_0(C_m) = 0$），则由 Hahn–Kolmogorov 扩张（定理 4.4）立得 $\sigma(\mathcal{A}_0) = \bigotimes_{t\in T}\mathcal{B}(S_t)$ 上的扩张 $\mathbb{P}$，且因 $\mathcal{A}_0$ 是 $\pi$-系，由 Dynkin $\pi$-$\lambda$ 引理 4.17 立得唯一性。

  采用逆否法证空交连续性：设递降柱集列 $C_1 \supseteq C_2 \supseteq \cdots$ 满足 $\mathbb{P}_0(C_m) \ge \varepsilon > 0$（$\forall m \ge 1$），须证 $\bigcap_{m=1}^\infty C_m \neq \emptyset$。按需扩充有限指标集（补乘全空间因子），不妨设 $C_m = \pi_{F_m}^{-1}(B_m)$，其中递增有限集 $F_1 \subseteq F_2 \subseteq \cdots$（记并集 $\bigcup_{m=1}^\infty F_m = \{t_1, t_2, \dots\}$）。因有限乘积 $S_{F_m}$ 仍是 Polish 空间，其上任意 Borel 概率测度具有**内紧正则性**（Ulam 胎紧引理：借可分性将空间覆以可数个半径 $1/j$ 闭球，由测度下连续性逐级取有限并之交，结合完备性即得任意逼近的紧子集）。从而对每个 $m \ge 1$ 可选紧子集 $K_m \subseteq B_m$ 使 $\mu_{F_m}(B_m \setminus K_m) < \varepsilon / 2^{m+1}$。

  令截断紧柱集 $\widetilde{K}_m \coloneqq \bigcap_{j=1}^m \pi_{F_j}^{-1}(K_j) \subseteq C_m$。由有限次可加性，
  
$$
\begin{aligned}
\mathbb{P}_0(C_m \setminus \widetilde{K}_m)
    &\le \sum_{j=1}^{m} \mathbb{P}_0\bigl(\pi_{F_j}^{-1}(B_j \setminus K_j)\bigr) \\
    &< \sum_{j=1}^{m} \frac{\varepsilon}{2^{j+1}} < \frac{\varepsilon}{2},
\end{aligned}
$$

  故 $\mathbb{P}_0(\widetilde{K}_m) > \varepsilon/2 > 0$，特别地 $\widetilde{K}_m \neq \emptyset$。对每个 $m \ge 1$ 任取一点 $x^{(m)} \in \widetilde{K}_m$。对每个指标 $t_r \in \bigcup_m F_m$，记首次含 $t_r$ 的阶数为 $m_r$，则一切 $m \ge m_r$ 均满足 $x^{(m)}_{t_r} \in \pi_{F_{m_r}, \{t_r\}}(K_{m_r})$（该投影作为紧集连续像仍为紧致度量空间）。应用 Cantor 对角线抽取法，得子列 $(x^{(m_\ell)})_{\ell \ge 1}$ 使得对每一个 $r \ge 1$ 均有坐标收敛 $x^{(m_\ell)}_{t_r} \to x^*_{t_r} \in S_{t_r}$；对 $t \notin \bigcup_m F_m$ 任定一值 $x^*_t \in S_t$，拼得全局点 $x^* \in \Omega$。对每个固定 $j \ge 1$，当 $m_\ell \ge j$ 时有 $\pi_{F_j}(x^{(m_\ell)}) \in K_j$；因 $K_j$ 紧（从而闭），令 $\ell \to \infty$ 得 $\pi_{F_j}(x^*) \in K_j \subseteq B_j$，故 $x^* \in \bigcap_{j=1}^\infty C_j \neq \emptyset$。证毕。 $\blacksquare$

Kolmogorov 扩张定理以 Polish 空间的拓扑完备性为支撑，奠定了现代随机过程理论的测度基础：一方面，它直接保证独立同分布随机变量列、离散/连续时间 Markov 链及一般高斯过程（卷七·第 1–2 章）的存在性；另一方面，当 $T = [0, 1]$ 不可数时，乘积 $\sigma$-代数 $\bigotimes_{t \in [0, 1]} \mathcal{B}(\mathbb{R})$ 中的任意事件仅依赖至多可数个时刻，因此“轨道连续”集 $C([0, 1])$ 甚至不是 $\bigotimes_{t\in[0,1]}\mathcal{B}(\mathbb{R})$-可测集——这正是卷七·第 3 章构造布朗运动时，必须在 Kolmogorov 扩张之外进一步借助 Kolmogorov 连续性修正定理或 Prokhorov 紧性（第 5 章定理 5.22）的原因。

## 4.4 数值镜像：胖 Cantor 集可积性对照与 Fubini 奇异核检验

在计算数学中，Riemann 可积与 Lebesgue 可积的鸿沟具象为“确定性网格求积”与“测度采样（Monte Carlo）”的本质差异：Smith–Volterra–Cantor 胖 Cantor 集 $C_{\text{fat}} \subset [0, 1]$（第 $k$ 步从剩余 $2^{k-1}$ 段中各挖去长度为 $4^{-k}$ 的中心开区间）处处无内点却具有正测度 $m(C_{\text{fat}}) = 1 - \sum_{k=1}^\infty 2^{k-1} 4^{-k} = 1/2$，其示性函数 $\mathbf{1}_{C_{\text{fat}}}$ 的下 Darboux 和恒为 $0$、上 Darboux 积分为 $1/2$，因而 Riemann 不可积，却拥有精确 Lebesgue 积分 $1/2$。

——

#### 数值与代码镜像：Python / NumPy / SciPy：胖 Cantor 集采样对照与 Fubini 奇异核

下方代码执行两项实验：(1) 构造 $10$ 阶胖 Cantor 集，并列对比其上/下 Darboux 积分界与随机均匀采样的 Lebesgue 积分估计；(2) 用 `scipy.integrate.quad` 沿截断域 $[\varepsilon, 1] \times [0, 1]$ 数值验证 $f(x,y)=(x^2-y^2)/(x^2+y^2)^2$ 的两次累次积分如何分别逼近 $+\pi/4$ 与 $-\pi/4$，同时追踪绝对积分 $\iint_{[\varepsilon,1]^2} |f|$ 的对数发散。

```python
import numpy as np
from scipy import integrate

def demo_fat_cantor(steps: int = 10, n_samples: int = 200000) -> None:
    # 构造 k 阶胖 Cantor 集: 每步从各段中点挖去长度 4 的负 k 次方
    intervals = [(0.0, 1.0)]
    for k in range(1, steps + 1):
        cut = 4.0 ** (-k)
        nxt = []
        for a, b in intervals:
            mid = 0.5 * (a + b)
            nxt.append((a, mid - 0.5 * cut))
            nxt.append((mid + 0.5 * cut, b))
        intervals = nxt
    upper_sum = sum(b - a for a, b in intervals)
    # 胖 Cantor 集内点为空, 故任意分划的下 Darboux 和恒为 0
    rng = np.random.default_rng(42)
    xs = rng.random(n_samples)
    starts = np.array([a for a, _ in intervals])
    ends = np.array([b for _, b in intervals])
    idx = np.searchsorted(starts, xs, side="right") - 1
    inside = (idx >= 0) & (xs <= ends[np.clip(idx, 0, len(ends) - 1)])
    mc_est = float(np.mean(inside))
    print(
        f"Stage {steps}: upper={upper_sum:.6f}, "
        f"lower=0.000000, MC={mc_est:.6f}"
    )

def demo_fubini_counterexample() -> None:
    def ker(x: float, y: float) -> float:
        r2 = x * x + y * y
        return (x * x - y * y) / (r2 * r2)

    print(f"Exact +/- pi/4 = +/- {np.pi / 4.0:.6f}")
    for eps in [1e-1, 1e-2, 1e-3]:
        fy = lambda x: integrate.quad(
            lambda y: ker(x, y), 0.0, 1.0, limit=100
        )[0]
        i_xy, _ = integrate.quad(fy, eps, 1.0, limit=100)
        fx = lambda y: integrate.quad(
            lambda x: ker(x, y), 0.0, 1.0, limit=100
        )[0]
        i_yx, _ = integrate.quad(fx, eps, 1.0, limit=100)
        # 在 [eps, 1] 方形上积分 |f|, 对角线 x=y 为奇异折点需显式指定
        fabs_y = lambda x: integrate.quad(
            lambda y: abs(ker(x, y)), eps, 1.0, points=[x], limit=100
        )[0]
        i_abs, _ = integrate.quad(fabs_y, eps, 1.0, limit=100)
        print(
            f"eps={eps:.0e}: dxdy={i_xy:+.6f}, "
            f"dydx={i_yx:+.6f}, L1={i_abs:.4f}"
        )

if __name__ == "__main__":
    demo_fat_cantor()
    demo_fubini_counterexample()
```

  **现象解读**：在 $10$ 阶胖 Cantor 集上，覆盖给出的上 Darboux 积分界为 $0.500488$、下 Darboux 和恒为 $0$（Riemann 积分上下界之差达 $1/2$），而 $2 \times 10^5$ 次独立均匀采样给出的 Lebesgue 积分估计为 $0.500715$，接近理论测度值 $1/2$。在 Fubini 反例中，随截断 $\varepsilon = 10^{-1}, 10^{-2}, 10^{-3}$ 递降，两次累次积分分别单调逼近 $+\pi/4 \approx 0.785398$（$\varepsilon = 10^{-3}$ 时为 $+0.784398$）与 $-\pi/4$（$-0.784398$），而绝对积分 $\iint_{[\varepsilon,1]^2} |f|$ 则按对数律 $0.9311 \to 3.0544 \to 5.3390$ 发散（每缩小 $10$ 倍增幅约 $\ln 10 \approx 2.30$），直观反映了 Tonelli 可积条件不成立的原因。

——

> [!NOTE] 多维视角贯通：构造扩张、极限引擎与下游接口
> - **软硬分析交汇视角**：Carathéodory 扩张用简洁的切分公理奠定了一般测度构造的基础（第 5 章 Hausdorff 测度与 Lebesgue–Stieltjes 测度皆为特例），而 Vitali 反例明确界定了选择公理与平移不变可数可加性的兼容边界。
> - **收敛引擎视角**：MCT、Fatou 与 DCT 构成了后续全部函数空间分析（第 6 章 Riesz–Fischer、第 9 章 Fourier 变换、第 15 章 Sobolev 弱收敛）的核心工具；Egorov 与 Lusin 则将抽象可测性还原为紧集上的一致收敛与连续性。
> - **概率与计算接口**：Dynkin $\pi$-$\lambda$ 引理是卷七·第 1 章概率独立性与分布唯一性的关键工具；Fubini–Tonelli 则直接驱动第 6 章卷积估计与层蛋糕公式，并为卷十高维 Monte Carlo 积分提供测度理论基石。

## 本章习题

1. **4.1** **[基础]**
    **（第一 Borel–Cantelli 引理）** 设 $(X, \mathcal{F}, \mu)$ 为测度空间，$\{A_n\}_{n=1}^\infty \subseteq \mathcal{F}$ 满足 $\sum_{n=1}^\infty \mu(A_n) < \infty$。证明上极限集 $\limsup_{n\to\infty} A_n \coloneqq \bigcap_{N=1}^\infty \bigcup_{n=N}^\infty A_n$ 是零测集，即 $\mu(\limsup_{n\to\infty} A_n) = 0$。
2. **4.2** **[基础]**
    **（积分号下求导与 Frullani 积分）** 设 $(X, \mathcal{F}, \mu)$ 为测度空间，$f : X \times (a, b) \to \mathbb{R}$ 对每个 $t \in (a, b)$ 满足 $f(\cdot, t) \in L^1(\mu)$，对每个 $x \in X$ 关于 $t$ 可微，且存在 $g \in L^1(\mu)$ 使 $|\partial_t f(x, t)| \le g(x)$ 对一切 $(x, t)$ 成立。利用 DCT 证明 $F(t) \coloneqq \int_X f(x, t)\,\mathrm{d}\mu(x)$ 可微且 $F'(t) = \int_X \partial_t f(x, t)\,\mathrm{d}\mu(x)$，并据此计算对任意 $0 < \alpha < \beta$：
    
$$
\int_0^{\infty} \frac{e^{-\alpha x} - e^{-\beta x}}{x}\,\mathrm{d} x = \ln\frac{\beta}{\alpha}.
$$
3. **4.3** **[进阶]**
    **（Scheffé 引理）** 设 $\{f_n\}_{n=1}^\infty$ 与 $f$ 均为 $(X, \mathcal{F}, \mu)$ 上的非负可积函数，满足 $f_n \to f$ $\mu$-a.e. 且 $\lim_{n\to\infty} \int_X f_n\,\mathrm{d}\mu = \int_X f\,\mathrm{d}\mu$。证明 $f_n \to f$ 在 $L^1(\mu)$ 中强收敛：$\lim_{n\to\infty} \int_X |f_n - f|\,\mathrm{d}\mu = 0$（提示：考察 $g_n \coloneqq (f - f_n)^+ = \max(f - f_n, 0)$，利用 $|f - f_n| = 2(f - f_n)^+ - (f - f_n)$ 与 DCT）。
4. **4.4** **[进阶]**
    (a) 给出反例证明 Egorov 定理 4.15 中“$\mu(X) < \infty$”不可或缺；
    (b) 严格证明胖 Cantor 集（Smith–Volterra–Cantor 集）$C_{\text{fat}} \subset [0, 1]$ 满足 $m(C_{\text{fat}}) = 1/2$ 且其内点为空，进而证明示性函数 $\mathbf{1}_{C_{\text{fat}}}$ 的下 Darboux 积分为 $0$、上 Darboux 积分为 $1/2$（故 Riemann 不可积），但 Lebesgue 积分为 $1/2$。
5. **4.5** **[挑战]**
    **（Dirichlet 反常积分的 Fubini–DCT 严格求值）** 证明 $\frac{\sin x}{x} \notin L^1(0, \infty)$，但广义积分收敛于 $\pi/2$：
    
$$
\lim_{R \to \infty} \int_0^R \frac{\sin x}{x}\,\mathrm{d} x = \frac{\pi}{2}.
$$

    严格步骤如下：(a) 对有限 $R > 0$，利用 $\frac{1}{x} = \int_0^\infty e^{-xy}\,\mathrm{d} y$ 验证 $e^{-xy}\sin x \in L^1([0, R] \times (0, \infty))$，应用 Fubini 定理证得
    
$$
\int_0^R \frac{\sin x}{x}\,\mathrm{d} x = \frac{\pi}{2} - \int_0^{\infty} e^{-Ry}\,\frac{y\sin R + \cos R}{1 + y^2}\,\mathrm{d} y;
$$

    (b) 利用 DCT 证明当 $R \to \infty$ 时右端余项趋于 $0$。
6. **4.6** **[编程]**
    编写 Python 脚本完成两项数值验证：(a) 在 $[0,1]$ 上对比 Fatou 严格空隙列 $f_n(x) = n\,\mathbf{1}_{(0, 1/n)}(x)$ 与在 $(0, 1]$ 上逐点收敛于 $1$ 的 Scheffé 强收敛列 $g_n(x) = (1 + 1/n) x^{1/n}$，量化检验两者的积分与 $L^1$ 误差；(b) 对 $R \in \{10, 50, 200\}$ 用 `scipy.integrate.quad` 数值核对习题 4.5 中的 Fubini 精确恒等式，确认左右两端吻合至双精度机器误差（$< 10^{-14}$）。
