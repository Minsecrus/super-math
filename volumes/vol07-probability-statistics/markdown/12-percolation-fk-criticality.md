# 第 12 章 渗流理论、FKG/BK 不等式、随机簇模型与临界指数

> [!TIP] 局部随机连通性如何触发宏观相变与共形不变性
> 将多孔介质抽象为格点图 ${\mathbb{Z}}^d$ 的随机子图：每条边以概率 $p\in[0,1]$ 独立保持开放、以概率 $1-p$ 关闭，水只能沿开放边流动。尽管局域规则仅涉及独立同分布的 Bernoulli 试验，宏观连通性却在某一临界阈值 $p_c({\mathbb{Z}}^d)\in(0,1)$ 处发生陡峭相变：当 $p < p_c$ 时所有连通团簇几乎必然有限且直径尾概率呈指数衰减；当 $p > p_c$ 时整个空间几乎必然涌现出唯一的无穷大连通团簇；而恰好处于临界点 $p = p_c$ 时，系统失去特征长度尺度，在二维平面上呈现出分形几何、精确的幂律临界指数以及标度极限下的共形不变性。
>
>   本章循着“基础工具—二维精确理论—相依推广与高维临界”三条主线展开：
>
> 1. **关联不等式与锋利相变**：建立单调耦合、Harris–FKG 正关联不等式与平方根技巧，完整证明 van den Berg–Kesten（BK）互斥发生不等式与 Margulis–Russo 微分公式，并经由边界连通和泛函 $\varphi_p(S)$ 给出任意维数 $d\ge 2$ 下 $p_T = p_c$、亚临界指数衰减与超临界平均场下界的极简自包含证明；
> 2. **二维平面渗流的精确结构**：结合平面自对偶性、Burton–Keane 无穷团簇唯一性定理与 Russo–Seymour–Welsh（RSW）长方形穿越估计，完整证明 Kesten 定理 $p_c({\mathbb{Z}}^2) = 1/2$ 与临界无渗流 $\theta(1/2)=0$，进而经由离散全纯拟费米子可观测量阐明三角格位渗流 Cardy 穿越公式的共形不变性及经 $\mathrm{SLE}_6$ 导出的精确临界指数；
> 3. **随机簇模型与高维平均场**：引入 Fortuin–Kasteleyn（FK）随机簇测度与 Edwards–Sokal 耦合，统一渗流、Ising 与 Potts 模型（衔接卷八第 11–12 章），推导二维自对偶临界点 $p_c(q)=\frac{\sqrt{q}}{1+\sqrt{q}}$，刻画 $1\le q\le 4$ 连续相变与 $q>4$ 一级相变的二分机制，并概览高维 $d\ge 11$ 蕾丝展开与平均场临界行为。

## 12.1 关联不等式、锋利阈值与亚临界指数衰减

设 $d\ge 2$ 为整数，考虑 $d$ 维超立方格 ${\mathbb{Z}}^d$，其顶点集为 ${\mathbb{Z}}^d$，边集为 $E({\mathbb{Z}}^d) \coloneqq \{\{x,y\}\subset{\mathbb{Z}}^d : \|x-y\|_1 = 1\}$（简记边为 $xy$）。对任意整数 $n\ge 1$，记中心立方盒 $\Lambda_n \coloneqq [-n,n]^d \cap {\mathbb{Z}}^d$，其内部边集记作 $E_n \coloneqq \{xy\in E({\mathbb{Z}}^d) : x,y\in\Lambda_n\}$，内顶点边界为 $\partial\Lambda_n \coloneqq \{x\in\Lambda_n : \|x\|_\infty = n\}$。对一般有限子集 $S\subset{\mathbb{Z}}^d$，定义其定向**边边界**（edge boundary）为

$$
\Delta S \coloneqq \bigl\{(x,y)\in S\times({\mathbb{Z}}^d\setminus S) : \|x-y\|_1 = 1\bigr\}.
$$

> [!NOTE] 定义 12.1（Bernoulli 键渗流、渗流概率与临界阈值）
> **渗流构型空间**（percolation configuration space）定义为 $\Omega \coloneqq \{0,1\}^{E({\mathbb{Z}}^d)}$，赋予乘积 $\sigma$-代数 $\mathcal{F}$。对构型 $\omega = (\omega_e)_{e\in E({\mathbb{Z}}^d)}\in\Omega$，若 $\omega_e = 1$ 称边 $e$ 为**开放**（open），否则称其为**关闭**（closed）。参数 $p\in[0,1]$ 的**Bernoulli 键渗流测度**（Bernoulli bond percolation measure）定义为乘积测度 ${\mathbb{P}}_p \coloneqq \bigotimes_{e\in E({\mathbb{Z}}^d)}\mathrm{Bernoulli}(p)$，对应期望记作 $\mathbb{E}_p$。
>
>   若存在由开放边组成的路径连接 $x$ 与 $y$（或连接集合 $A$ 与 $B$），记作 $x \leftrightarrow y$（或 $A \leftrightarrow B$）；若该路径的所有顶点均落在子集 $S\subseteq{\mathbb{Z}}^d$ 内，记作 $x \xleftrightarrow{S} y$。记原点的开放连通分支（团簇）为 $C(0) \coloneqq \{x\in{\mathbb{Z}}^d : 0 \leftrightarrow x\}$，定义：
>
> 1. **渗流概率与有限盒连通概率**：
>
> $$
> \theta(p) \coloneqq {\mathbb{P}}_p\bigl(|C(0)| = \infty\bigr) = {\mathbb{P}}_p(0 \leftrightarrow \infty),
>       \qquad
>       \theta_n(p) \coloneqq {\mathbb{P}}_p(0 \leftrightarrow \partial\Lambda_n);
> $$
> 2. **磁化率（期望团簇体积）**：$\chi(p) \coloneqq \mathbb{E}_p[|C(0)|] = \sum_{x\in{\mathbb{Z}}^d}{\mathbb{P}}_p(0\leftrightarrow x)$；
> 3. **渗流临界概率与磁化率临界概率**：
>
> $$
> p_c({\mathbb{Z}}^d) \coloneqq \inf\bigl\{p\in[0,1] : \theta(p) > 0\bigr\},
>       \qquad
>       p_T({\mathbb{Z}}^d) \coloneqq \sup\bigl\{p\in[0,1] : \chi(p) < \infty\bigr\}.
> $$

在 $\Omega$ 上引入逐坐标偏序：$\omega \le \omega'$ 当且仅当对所有 $e\in E({\mathbb{Z}}^d)$ 有 $\omega_e \le \omega'_e$。若函数 $f:\Omega\to{\mathbb{R}}$ 满足 $\omega\le\omega' \implies f(\omega)\le f(\omega')$，称 $f$ 为**递增函数**（increasing function）；若指示函数 $\mathbf{1}_A$ 递增，称事件 $A\in\mathcal{F}$ 为**递增事件**（increasing event），其补集 $A^c$ 称为**递减事件**（decreasing event）。例如 $\{x\leftrightarrow y\}$、$\{0\leftrightarrow\partial\Lambda_n\}$ 与 $\{0\leftrightarrow\infty\}$ 均为递增事件。

取独立同分布均匀变量 $(U_e)_{e\in E({\mathbb{Z}}^d)}\stackrel{\text{i.i.d.}}{\sim}\mathrm{Unif}[0,1]$，令 $\omega_e^p \coloneqq \mathbf{1}_{\{U_e\le p\}}$，则对任意 $p\le p'$ 几乎必然有 $\omega^p \le \omega^{p'}$ 且边际分布为 ${\mathbb{P}}_p$。这一**单调耦合**（monotone coupling）立得：对任意递增事件 $A$，映射 $p\mapsto {\mathbb{P}}_p(A)$ 单调不减；特别地，$p\mapsto \theta(p)$ 单调不减，且显然 $p_T({\mathbb{Z}}^d) \le p_c({\mathbb{Z}}^d)$。此外，若 $0\leftrightarrow\infty$，则对每个 $n\ge 1$ 存在长为 $n$ 的自回避开放路径自原点出发；由于第一步至多有 $2d$ 种选择、后续每步至多有 $2d-1$ 种选择，并界给出 $\theta(p) \le 2d p\bigl((2d-1)p\bigr)^{n-1}$，当 $p < \frac{1}{2d-1}$ 时令 $n\to\infty$ 得 $\theta(p)=0$，即 $p_c({\mathbb{Z}}^d) \ge \frac{1}{2d-1}$。反之，在二维平面上用 Peierls 对偶闭回路计数可证 $p_c({\mathbb{Z}}^2) \le \frac{2}{3}$（见习题 12.1），而嵌入 ${\mathbb{Z}}^2\hookrightarrow{\mathbb{Z}}^d$ 给出 $p_c({\mathbb{Z}}^d) \le p_c({\mathbb{Z}}^2)$，故对一切 $d\ge 2$ 均有非平凡相变 $0 < p_c({\mathbb{Z}}^d) < 1$（而在一维 ${\mathbb{Z}}$ 上显然 $p_c({\mathbb{Z}})=1$）。

控制不相交或重叠几何事件交集的概率，是渗流理论的第一块基石。下面两条方向相反的关联不等式分别给出下界与上界。

> [!IMPORTANT] 定理 12.2（Harris–FKG 正关联不等式与平方根技巧）
> 1. **Harris–FKG 不等式**：对任意有界可测递增函数 $f,g:\Omega\to{\mathbb{R}}$ 与任意 $p\in[0,1]$，均有
>
> $$
> \mathbb{E}_p[fg] \ge \mathbb{E}_p[f]\,\mathbb{E}_p[g]. \tag{12.1}
> $$
>
>     特别地，若 $A,B\in\mathcal{F}$ 同为递增事件或同为递减事件，则 ${\mathbb{P}}_p(A\cap B)\ge {\mathbb{P}}_p(A){\mathbb{P}}_p(B)$；若一增一减，则反向不等式成立。更一般地，对有限集合 $E$ 上的严格正概率测度 $\mu$，若其满足 **FKG 格条件**（FKG lattice condition）
>
> $$
> \mu(\omega\vee\omega')\,\mu(\omega\wedge\omega') \ge \mu(\omega)\,\mu(\omega'), \qquad \forall \omega,\omega'\in\{0,1\}^E, \tag{12.2}
> $$
>
>     其中 $(\omega\vee\omega')_e \coloneqq \max(\omega_e,\omega'_e)$、$(\omega\wedge\omega')_e \coloneqq \min(\omega_e,\omega'_e)$，则 (12.1) 对 $\mu$ 同样成立。
> 2. **平方根技巧（Square-Root Trick）**：若 $A_1,\dots,A_m\in\mathcal{F}$ 为递增事件，则
>
> $$
> \max_{1\le i\le m}{\mathbb{P}}_p(A_i) \ge 1 - \Bigl(1 - {\mathbb{P}}_p\!\Bigl(\bigcup_{i=1}^m A_i\Bigr)\Bigr)^{1/m}. \tag{12.3}
> $$

**证明.** (1) 对 Bernoulli 乘积测度 ${\mathbb{P}}_p$，取边集枚举 $E({\mathbb{Z}}^d) = \{e_1,e_2,\dots\}$ 及滤子 $\mathcal{F}_n \coloneqq \sigma(\omega_{e_1},\dots,\omega_{e_n})$。令 $f_n \coloneqq \mathbb{E}_p[f\mid\mathcal{F}_n]$、$g_n \coloneqq \mathbb{E}_p[g\mid\mathcal{F}_n]$；由独立性，$f_n,g_n$ 仍是仅依赖前 $n$ 条边的有界递增函数。若已对有限条边证明 $\mathbb{E}_p[f_n g_n] \ge \mathbb{E}_p[f_n]\mathbb{E}_p[g_n]$（对 $n$ 的完整归纳证明留作习题 12.3），则由 Lévy 鞅收敛定理（第 2 章）知 $f_n\to f$、$g_n\to g$ 几乎必然且在 $L^2({\mathbb{P}}_p)$ 中收敛，令 $n\to\infty$ 即得 (12.1)。同为递减事件时对 $1-\mathbf{1}_A$、$1-\mathbf{1}_B$ 应用 (12.1) 即得正关联。满足 (12.2) 的一般测度可类似地对 $|E|$ 归纳（或经由 Holley 随机支配准则）证明。

  (2) 各补事件 $A_1^c,\dots,A_m^c$ 均为递减事件。反复应用递减事件的 Harris–FKG 不等式得

$$
1 - {\mathbb{P}}_p\!\Bigl(\bigcup_{i=1}^m A_i\Bigr)
    = {\mathbb{P}}_p\!\Bigl(\bigcap_{i=1}^m A_i^c\Bigr)
    \ge \prod_{i=1}^m {\mathbb{P}}_p(A_i^c)
    \ge \Bigl(1 - \max_{1\le i\le m}{\mathbb{P}}_p(A_i)\Bigr)^m.
$$

  两端开 $m$ 次方并移项即得 (12.3)。 $\blacksquare$

若要给“两条边不相交开放路径同时出现”的概率提供上界，则需要互斥发生概念。设 $E$ 为有限边集，对构型 $\omega\in\{0,1\}^E$ 与子集 $I\subseteq E$，定义柱集 $[\omega]_I \coloneqq \{\omega'\in\{0,1\}^E : \omega'_e = \omega_e,\;\forall e\in I\}$。若 $[\omega]_I\subseteq A$，称 $I$ 为事件 $A$ 在构型 $\omega$ 下的**验证集**（witness）。定义两个事件 $A,B\subseteq\{0,1\}^E$ 的**互斥发生**（disjoint occurrence）为

$$
A \circ B \coloneqq \bigl\{\omega\in\{0,1\}^E : \exists I,J\subseteq E,\; I\cap J=\emptyset,\; [\omega]_I\subseteq A,\; [\omega]_J\subseteq B\bigr\}.
$$

注意验证集 $I,J$ 允许随机地依赖于构型 $\omega$；当 $A,B$ 为递增事件时，若 $I$ 是 $A$ 在 $\omega$ 下的验证集，则其开放子集 $I_1 \coloneqq \{e\in I : \omega_e=1\}$ 必仍是验证集（任意 $\omega'\in[\omega]_{I_1}$ 均支配在 $I_1$ 上取 $1$、其余取 $0$ 的构型 $\omega''\in[\omega]_I\subseteq A$，由递增性得 $\omega'\in A$）。

> [!IMPORTANT] 定理 12.3（van den Berg–Kesten（BK）与 Reimer 互斥发生不等式）
> 设 $E$ 为有限边集，${\mathbb{P}} = \bigotimes_{e\in E}\mathrm{Bernoulli}(p_e)$ 为任意乘积测度（$p_e\in[0,1]$）。
>
> 1. **BK 不等式**：对任意两个递增事件 $A,B\subseteq\{0,1\}^E$，均有
>
> $$
> {\mathbb{P}}(A \circ B) \le {\mathbb{P}}(A)\,{\mathbb{P}}(B). \tag{12.4}
> $$
> 2. **Reimer 不等式**：不等式 (12.4) 对任意两个（未必单调的）事件 $A,B\subseteq\{0,1\}^E$ 同样成立。

**BK 不等式的完整归纳证明.** 设 $E = \{e_1,\dots,e_n\}$。引入 $n$ 条独立复制边 $e'_1,\dots,e'_n$（$e'_k$ 与 $e_k$ 同分布于 $\mathrm{Bernoulli}(p_{e_k})$），在扩充空间上构造 $n+1$ 步**边分裂**（edge splitting）序列：第 $k$ 步（$0\le k\le n$）将事件 $A$ 的前 $k$ 条边替换为 $e'_1,\dots,e'_k$（记作 $A^{(k)}$），而事件 $B$ 始终定义在原边集 $\{e_1,\dots,e_n\}$ 上。当 $k=0$ 时有 $A^{(0)}\circ B = A\circ B$；当 $k=n$ 时 $A^{(n)}$ 与 $B$ 依赖两套完全不相交的独立边集，故 $A^{(n)}\circ B = A^{(n)}\cap B$ 且 ${\mathbb{P}}(A^{(n)}\circ B) = {\mathbb{P}}(A){\mathbb{P}}(B)$。因此只需对单条共享边 $e\in E$ 证明一步分裂不等式 ${\mathbb{P}}(A\circ B) \le {\mathbb{P}}(A'\circ B)$（其中 $A'$ 将 $A$ 中对 $e$ 的依赖改为独立副本 $e'$，其余共享边保留）。

  固定 $E\setminus\{e\}$ 上任意构型 $\tilde\omega$，定义递增截面事件 $A_s \coloneqq \{\tilde\omega : (\tilde\omega, s)\in A\}$ 与 $B_s \coloneqq \{\tilde\omega : (\tilde\omega, s)\in B\}$（$s\in\{0,1\}$），显然 $A_0\subseteq A_1$ 且 $B_0\subseteq B_1$。利用递增事件只需开放边作验证集的性质：

- 当 $\omega_e=0$ 时，任何开放验证集不含 $e$，故 $(\tilde\omega,0)\in A\circ B \iff \tilde\omega\in A_0\circ B_0$；
- 当 $\omega_e=1$ 时，一对不相交开放验证集 $(I,J)$ 至多其一含 $e$，故 $(\tilde\omega,1)\in A\circ B \iff \tilde\omega\in (A_0\circ B_1)\cup(A_1\circ B_0)$；
- 在分裂构型中，$e'$ 仅作用于 $A'$、$e$ 仅作用于 $B$ 且天然不相交，故 $(\tilde\omega,\omega_{e'}=s,\omega_e=t)\in A'\circ B \iff \tilde\omega\in A_s\circ B_t$（$s,t\in\{0,1\}$）。

  对固定的 $\tilde\omega$，令 $x_{st} \coloneqq \mathbf{1}_{\{\tilde\omega\in A_s\circ B_t\}}\in\{0,1\}$，并记 $\ell \coloneqq \min(x_{01},x_{10})$、$m \coloneqq \max(x_{01},x_{10})$。由单调性知 $x_{00}\le \ell\le m\le x_{11}$ 且 $x_{01}+x_{10} = \ell + m$。设 $p = p_e$，条件概率之差精确化简为

$$
\begin{aligned}
&{\mathbb{P}}(A'\circ B\mid\tilde\omega) - {\mathbb{P}}(A\circ B\mid\tilde\omega) \\
    &\quad = (1-p)^2 x_{00} + p(1-p)(\ell+m) + p^2 x_{11} - (1-p)x_{00} - p m \\
    &\quad = p(1-p)(\ell - x_{00}) + p^2(x_{11} - m) \ge 0.
\end{aligned}
$$

  对 $\tilde\omega$ 取期望即得 ${\mathbb{P}}(A\circ B)\le {\mathbb{P}}(A'\circ B)$。沿 $k=0,1,\dots,n-1$ 逐边递推即证 (12.4)。 $\blacksquare$

Reimer 不等式突破了单调性限制（允许验证集同时包含开放边与关闭边），其证明基于超立方体上的蝴蝶双射组合论证，此处从略。

#### 例 12.4（交集与互斥发生的定量分野）

  考虑两条边 $e_1,e_2$ 并联连接顶点 $u,v$，在 $p\in(0,1)$ 下取递增事件 $A = B = \{u\leftrightarrow v\} = \{\omega_{e_1}+\omega_{e_2}\ge 1\}$。显然 ${\mathbb{P}}_p(A) = 1-(1-p)^2 = 2p-p^2$，而 $A\cap B = A$ 满足 ${\mathbb{P}}_p(A\cap B) = 2p-p^2 > (2p-p^2)^2 = {\mathbb{P}}_p(A){\mathbb{P}}_p(B)$（FKG 正关联）；反之，互斥发生 $A\circ B = \{\omega_{e_1}=\omega_{e_2}=1\}$ 要求存在两条边不相交开放路径，其概率为 ${\mathbb{P}}_p(A\circ B) = p^2 < (2p-p^2)^2 = {\mathbb{P}}_p(A){\mathbb{P}}_p(B)$（严格满足 BK 不等式）。这一简单对比直观揭示了两条不等式的几何分工：共享资源（同一条开放边可同时促成 $A$ 与 $B$）产生正关联，强迫消耗互斥资源则产生负关联。

考察事件概率 $p\mapsto {\mathbb{P}}_p(A)$ 随参数 $p$ 的变化率，需要引入**关键边**（pivotal edge）概念。对有限边集 $E$、构型 $\omega\in\{0,1\}^E$ 及 $e\in E$，记 $\omega^{e,1}$ 与 $\omega^{e,0}$ 分别为仅将 $\omega$ 在边 $e$ 处强制改为 $1$ 与 $0$ 所得构型。若 $\mathbf{1}_A(\omega^{e,1}) \neq \mathbf{1}_A(\omega^{e,0})$，称边 $e$ 在构型 $\omega$ 下对事件 $A$ 是**关键的**（pivotal），记此事件为 $\mathrm{Piv}_e(A)$。当 $A$ 递增时，等价于 $\omega^{e,1}\in A$ 且 $\omega^{e,0}\notin A$。显然事件 $\mathrm{Piv}_e(A)$ 与 $\omega_e$ 相互独立。

> [!IMPORTANT] 定理 12.5（Margulis–Russo 微分公式）
> 设 $E$ 为有限边集。对任意函数 $f:\{0,1\}^E\to{\mathbb{R}}$ 与 $p\in(0,1)$，均有
>
> $$
> \frac{\mathrm{d}}{\mathrm{d} p}\mathbb{E}_p[f] = \frac{1}{p(1-p)}\sum_{e\in E}\operatorname{Cov}_p(f,\omega_e). \tag{12.5}
> $$
>
>   特别地，对任意递增事件 $A\subseteq\{0,1\}^E$，记 $N_{\mathrm{piv}}(A) \coloneqq \sum_{e\in E}\mathbf{1}_{\mathrm{Piv}_e(A)}$ 为关键边总数，则
>
> $$
> \frac{\mathrm{d}}{\mathrm{d} p}{\mathbb{P}}_p(A) = \sum_{e\in E}{\mathbb{P}}_p\bigl(\mathrm{Piv}_e(A)\bigr) = \mathbb{E}_p\bigl[N_{\mathrm{piv}}(A)\bigr]. \tag{12.6}
> $$

**证明.** 展开多项式 $\mathbb{E}_p[f] = \sum_{\omega\in\{0,1\}^E} f(\omega)p^{|\omega|}(1-p)^{|E|-|\omega|}$（其中 $|\omega|\coloneqq\sum_{e\in E}\omega_e$）并对 $p$ 逐项求导：

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} p}\mathbb{E}_p[f]
    &= \frac{1}{p}\mathbb{E}_p[f(\omega)|\omega|] - \frac{1}{1-p}\mathbb{E}_p\bigl[f(\omega)(|E|-|\omega|)\bigr] \\
    &= \frac{1}{p(1-p)}\sum_{e\in E}\mathbb{E}_p\bigl[f(\omega)(\omega_e - p)\bigr]
     = \frac{1}{p(1-p)}\sum_{e\in E}\operatorname{Cov}_p(f,\omega_e),
\end{aligned}
$$

  即得 (12.5)。当 $f = \mathbf{1}_A$ 且 $A$ 递增时，在 $\mathrm{Piv}_e(A)^c$ 上 $f(\omega)$ 不依赖 $\omega_e$，故 $\mathbb{E}_p[f(\omega)(\omega_e-p)\mathbf{1}_{\mathrm{Piv}_e(A)^c}] = \mathbb{E}_p[\omega_e-p]\,\mathbb{E}_p[f(\omega)\mathbf{1}_{\mathrm{Piv}_e(A)^c}] = 0$。而在 $\mathrm{Piv}_e(A)$ 上必有 $f(\omega) = \omega_e$，再由 $\mathrm{Piv}_e(A)$ 与 $\omega_e$ 的独立性得

$$
\operatorname{Cov}_p(\mathbf{1}_A,\omega_e)
    = \mathbb{E}_p\bigl[\omega_e(\omega_e-p)\mathbf{1}_{\mathrm{Piv}_e(A)}\bigr]
    = p(1-p)\,{\mathbb{P}}_p\bigl(\mathrm{Piv}_e(A)\bigr).
$$

  代入 (12.5) 即证 (12.6)。 $\blacksquare$

> **注 12.6（锋利阈值、影响力与随机决策树不等式）**：
  公式 (12.6) 揭示了**锋利阈值**（sharp threshold）现象的几何机理：只要递增事件在过渡区间内的期望关键边数 $\mathbb{E}_p[N_{\mathrm{piv}}(A)]\gg 1$，其概率便随 $p$ 急剧从接近 $0$ 跃升至接近 $1$。在离散 Fourier 分析中（衔接卷九第 5 章），BKKKL 与 Talagrand 影响力不等式给出

$$
\operatorname{Var}_p(f) \le c(p)\sum_{e\in E}\frac{\operatorname{Cov}_p(f,\omega_e)}{\ln\bigl(1/\operatorname{Cov}_p(f,\omega_e)\bigr)},
$$

  而基于随机决策树算法的 OSSS（O'Donnell–Saks–Schramm–Servedio）不等式对任意计算递增布尔函数 $f$ 的揭示算法 $T$ 给出

$$
\operatorname{Var}_p(f) \le 2\sum_{e\in E}\delta_e(T)\,\operatorname{Cov}_p(f,\omega_e), \tag{12.7}
$$

  其中 $\delta_e(T)$ 为算法 $T$ 停机前查询边 $e$ 的概率。只要能构造使每条边揭示概率一致很小的探索算法，结合 (12.5) 便直接导出微分不等式并证明相变锋利性；尤为关键的是，(12.7) 并不实质依赖独立性，可直接推广至第 12.3 节的相依随机簇测度。

对于 Bernoulli 渗流，利用边边界连通和泛函可绕开复杂分析，在所有维数 $d\ge 2$ 上一步证明相变锋利性（即 Menshikov 与 Aizenman–Barsky 经典定理的极简证明）。对任意有限子集 $S\subset{\mathbb{Z}}^d$，定义

$$
\varphi_p(S) \coloneqq p \sum_{(x,y)\in\Delta S} {\mathbb{P}}_p\bigl(0 \xleftrightarrow{S} x\bigr), \tag{12.8}
$$

并约定若 $0\notin S$ 则 $\varphi_p(S) \coloneqq 0$。进一步定义辅助阈值

$$
\tilde{p}_c \coloneqq \sup\bigl\{p\in[0,1] : \exists\text{ 有限集 }S\ni 0\text{ 满足 }\varphi_p(S) < 1\bigr\}.
$$

> [!IMPORTANT] 定理 12.7（锋利相变定理：$p_T = p_c$、亚临界指数衰减与平均场下界）
> 对任意维数 $d\ge 2$ 上的超立方格 ${\mathbb{Z}}^d$，成立 $p_T({\mathbb{Z}}^d) = p_c({\mathbb{Z}}^d) = \tilde{p}_c$，且：
>
> 1. **亚临界指数衰减**：对一切 $p < p_c$，存在常数 $c_p > 0$ 使对所有 $n\ge 1$ 有
>
> $$
> \theta_n(p) = {\mathbb{P}}_p(0 \leftrightarrow \partial\Lambda_n) \le e^{-c_p n},
> $$
>
>     从而磁化率有限 $\chi(p) < \infty$（且进一步可由粗粒化导出体积指数衰减 ${\mathbb{P}}_p(|C(0)|\ge n)\le C_p e^{-c'_p n}$）；
> 2. **超临界平均场下界与临界发散**：对一切 $p > p_c$ 均有
>
> $$
> \theta(p) \ge \frac{p - p_c}{p(1 - p_c)}, \tag{12.9}
> $$
>
>     而在临界点处 $\chi(p_c) = \infty$。

**证明.** 证明由以下两个引理式的核心断言组成。

  **断言 1**：若存在含原点的有限集 $S\subset{\mathbb{Z}}^d$ 使 $\varphi_p(S) < 1$，则存在 $c_p > 0$ 使对所有 $n\ge 1$ 有 $\theta_n(p)\le e^{-c_p n}$。

  事实上，取整数 $L\ge 1$ 使 $S\subseteq\Lambda_{L-1}$，则对任意 $(x,y)\in\Delta S$ 均有 $y\in\Lambda_L$。对任意 $k\ge 1$，若 $0\leftrightarrow\partial\Lambda_{kL}$，沿一条从 $0$ 到 $\partial\Lambda_{kL}$ 的自回避开放路径取其首次离开 $S$ 的边 $(x,y)\in\Delta S$，则 $0$ 到 $x$ 的路径段位于 $S$ 内、边 $xy$ 开放、而 $y$ 到 $\partial\Lambda_{kL}$ 的剩余路径段与前两者边不相交。应用并界与定理 12.3 的 BK 不等式（所有事件仅依赖 $\Lambda_{kL}$ 内有限条边）：

$$
\begin{aligned}
\theta_{kL}(p)
    &\le \sum_{(x,y)\in\Delta S}{\mathbb{P}}_p\bigl(\{0\xleftrightarrow{S} x\}\circ\{\omega_{xy}=1\}\circ\{y\leftrightarrow\partial\Lambda_{kL}\}\bigr) \\
    &\le p\sum_{(x,y)\in\Delta S}{\mathbb{P}}_p\bigl(0\xleftrightarrow{S} x\bigr)\,{\mathbb{P}}_p(y\leftrightarrow\partial\Lambda_{kL}).
\end{aligned}
$$

  因 $y\in\Lambda_L$，盒 $y+\Lambda_{(k-1)L}\subseteq\Lambda_{kL}$，由平移不变性得 ${\mathbb{P}}_p(y\leftrightarrow\partial\Lambda_{kL}) \le \theta_{(k-1)L}(p)$，故 $\theta_{kL}(p) \le \varphi_p(S)\,\theta_{(k-1)L}(p)$。归纳得 $\theta_{kL}(p) \le \varphi_p(S)^k$。对任意 $n\ge 1$，当 $n\ge L$ 时取 $k = \lfloor n/L\rfloor \ge n/(2L)$ 得 $\theta_n(p) \le \varphi_p(S)^{n/(2L)}$；当 $1\le n < L$ 时有 $\theta_n(p)\le \theta_1(p) = 1-(1-p)^{2d} < 1$（因 $\varphi_p(S)<1$ 迫使 $p<1$）。合并两段即存在 $c_p > 0$ 使 $\theta_n(p)\le e^{-c_p n}$ 对一切 $n\ge 1$ 成立。进而由 $|\partial\Lambda_n|\le 2d(2n+1)^{d-1}$ 得 $\chi(p) \le 1 + \sum_{n=1}^\infty |\partial\Lambda_n|e^{-c_p n} < \infty$，因此 $p\le p_T\le p_c$，由此立得 $\tilde{p}_c \le p_T \le p_c$。

  **断言 2**：对每个 $n\ge 1$，记随机顶点集 $\mathcal{S} \coloneqq \{z\in\Lambda_n : z\not\leftrightarrow\partial\Lambda_n \text{ 于 }\Lambda_n\text{ 内}\}\subseteq\Lambda_n\setminus\partial\Lambda_n$。则对任意 $p\in(0,1)$ 成立精确微分恒等式

$$
\theta_n'(p) = \frac{1}{p(1-p)}\mathbb{E}_p\bigl[\varphi_p(\mathcal{S})\bigr]. \tag{12.10}
$$

  为证 (12.10)，由定理 12.5 及 $\mathrm{Piv}_e$ 与 $\omega_e$ 的独立性，有

$$
\theta_n'(p) = \frac{1}{1-p}\sum_{e\in E_n}{\mathbb{P}}_p\bigl(\omega_e = 0,\; \mathrm{Piv}_e(0\leftrightarrow\partial\Lambda_n)\bigr).
$$

  边 $e = xy\in E_n$ 同时关闭且对 $\{0\leftrightarrow\partial\Lambda_n\}$ 关键，当且仅当 $0\not\leftrightarrow\partial\Lambda_n$（即 $0\in\mathcal{S}$），且 $e$ 恰有一端 $x$ 在 $\Lambda_n$ 内与 $0$ 连通（因不与 $\partial\Lambda_n$ 连通，该路径必完全留在 $\mathcal{S}$ 内，即 $0\xleftrightarrow{\mathcal{S}} x$）、另一端 $y$ 与 $\partial\Lambda_n$ 连通（即 $y\notin\mathcal{S}$，从而 $(x,y)\in\Delta\mathcal{S}$）。注意一旦 $y\notin\mathcal{S}$ 且 $x\in\mathcal{S}$，边 $xy$ 必自动关闭。按 $\mathcal{S}$ 的全部可能实现 $S\subseteq\Lambda_n\setminus\partial\Lambda_n$（满足 $0\in S$）作互斥分解：事件 $\{\mathcal{S}=S\}$ 完全等价于“$\Lambda_n\setminus S$ 内各点仅用两端皆在 $\Lambda_n\setminus S$ 的开放边连通至 $\partial\Lambda_n$，且 $\Delta S$ 中所有边均关闭”，故 $\{\mathcal{S}=S\}$ 仅依赖至少一端在 $S$ 外的边，与仅依赖两端皆在 $S$ 内的事件 $\{0\xleftrightarrow{S} x\}$ 相互独立。并且因 $S\subseteq\Lambda_n\setminus\partial\Lambda_n$，其 ${\mathbb{Z}}^d$ 边边界 $\Delta S$ 全落于 $E_n$ 内。于是

$$
\begin{aligned}
\theta_n'(p)
    &= \frac{1}{1-p}\sum_{\substack{S\subseteq\Lambda_n\setminus\partial\Lambda_n\\ 0\in S}}
       \sum_{(x,y)\in\Delta S}{\mathbb{P}}_p\bigl(0\xleftrightarrow{S} x\bigr)\,{\mathbb{P}}_p(\mathcal{S}=S) \\
    &= \frac{1}{p(1-p)}\mathbb{E}_p\bigl[\varphi_p(\mathcal{S})\bigr],
\end{aligned}
$$

  即证 (12.10)。

  最后完成主定理证明：对任意 $q > \tilde{p}_c$，按 $\tilde{p}_c$ 定义，任何含原点的有限集 $S$ 皆满足 $\varphi_q(S)\ge 1$，故 (12.10) 给出

$$
\theta_n'(q) \ge \frac{1}{q(1-q)}{\mathbb{P}}_q(0\in\mathcal{S}) = \frac{1-\theta_n(q)}{q(1-q)},
$$

  即 $\frac{\mathrm{d}}{\mathrm{d} q}\ln\frac{1}{1-\theta_n(q)} \ge \frac{\mathrm{d}}{\mathrm{d} q}\ln\frac{q}{1-q}$。在 $[\tilde{p}_c, p]$ 上积分并利用 $\theta_n(\tilde{p}_c)\ge 0$ 得

$$
\frac{1}{1-\theta_n(p)} \ge \frac{p(1-\tilde{p}_c)}{\tilde{p}_c(1-p)}
    \implies \theta_n(p) \ge \frac{p - \tilde{p}_c}{p(1 - \tilde{p}_c)}.
$$

  令 $n\to\infty$ 即得 $\theta(p) \ge \frac{p-\tilde{p}_c}{p(1-\tilde{p}_c)} > 0$，从而 $p_c \le \tilde{p}_c$。综上 $p_T = p_c = \tilde{p}_c$ 且 (12.9) 成立。又因每个 $\varphi_p(S)$ 是 $p$ 的多项式，集合 $\{p : \exists\text{ 有限 }S\ni 0,\;\varphi_p(S)<1\}$ 为开集，必不含其上确界 $p_c$，故对一切 $n\ge 0$ 有 $\varphi_{p_c}(\Lambda_n)\ge 1$；对 $n$ 求和注意到每个 $x\in{\mathbb{Z}}^d$ 仅属于唯一的 $\partial\Lambda_{\|x\|_\infty}$ 且至多有 $2d$ 条出边，立得 $2d\,p_c\,\chi(p_c) \ge \sum_{n=0}^\infty \varphi_{p_c}(\Lambda_n) = \infty$，即 $\chi(p_c)=\infty$。 $\blacksquare$

## 12.2 二维平面渗流：唯一性、RSW 理论、Kesten 定理与共形不变性

在二维方格 ${\mathbb{Z}}^2$ 上，平面拓扑赋予渗流极强的自对偶结构。定义**对偶格**（dual lattice）$({\mathbb{Z}}^2)^* \coloneqq {\mathbb{Z}}^2 + (\frac{1}{2},\frac{1}{2})$：${\mathbb{Z}}^2$ 的每条边 $e$ 均在其中点被唯一一条对偶边 $e^*\in E(({\mathbb{Z}}^2)^*)$ 垂直相交。对任意构型 $\omega\in\{0,1\}^{E({\mathbb{Z}}^2)}$，定义**对偶构型**（dual configuration）$\omega^*_{e^*} \coloneqq 1 - \omega_e$，即对偶边开放当且仅当原边关闭。若 $\omega\sim{\mathbb{P}}_p$，则 $\omega^*$ 服从 $({\mathbb{Z}}^2)^*$ 上的 ${\mathbb{P}}_{1-p}$ 分布，特别在自对偶点 $p = 1/2$ 处 $\omega$ 与 $\omega^*$ 同分布。

对任意矩形 $R = [a,b]\times[c,d]\cap{\mathbb{Z}}^2$，记 $H(R)$（或简记 $H(m,k)$ 当 $R=[0,m]\times[0,k]$）为存在完全位于 $R$ 内的开放路径连接左边 $\{a\}\times[c,d]$ 与右边 $\{b\}\times[c,d]$ 的事件，记 $V(R)$（或 $V(m,k)$）为上下穿越事件。考察近正方形 $R_n \coloneqq [0,n]\times[0,n-1]\cap{\mathbb{Z}}^2$ 并记 $H_n \coloneqq H(R_n)$：删去左右边界上的竖边不改变左右穿越，而剩余的 $n^2$ 条横边与 $(n-1)^2$ 条内部竖边之对偶图经旋转 $\pi/2$ 后与原图精确同构。由平面拓扑互补性，$H_n$ 与对偶上下穿越 $V_n^*$ 互斥且穷尽整个样本空间（见习题 12.2），从而 ${\mathbb{P}}_p(H_n) + {\mathbb{P}}_{1-p}(H_n) = 1$，特别地

$$
{\mathbb{P}}_{1/2}(H_n) = \frac{1}{2}, \qquad \forall n\ge 1. \tag{12.11}
$$

要将自对偶恒等式 (12.11) 转化为严格的临界点定理，首先需确立超临界相中无穷团簇的唯一性。记 $N_\infty$ 为 $\omega$ 中无穷大开放连通分支的个数。由于 Bernoulli 乘积测度 ${\mathbb{P}}_p$ 在 ${\mathbb{Z}}^d$ 平移群作用下遍历（利用有限柱集逼近与独立性易证），平移不变事件 $\{N_\infty = k\}$ 的概率非 $0$ 即 $1$，故 $N_\infty$ 几乎必然等于某一常数 $k\in\{0,1,2,\dots,\infty\}$。

> [!IMPORTANT] 定理 12.8（Burton–Keane 无穷团簇唯一性定理）
> 对任意维数 $d\ge 2$ 与 $p\in[0,1]$，均有 ${\mathbb{P}}_p(N_\infty \le 1) = 1$。从而当 $\theta(p)>0$ 时几乎必然存在唯一的无穷大开放团簇；进而映射 $p\mapsto\theta(p)$ 在 $[0,1]\setminus\{p_c\}$ 上连续，并在 $p_c$ 处右连续。

**证明要点.** 当 $p\in\{0,1\}$ 时结论平凡，下设 $p\in(0,1)$。若 $2\le N_\infty < \infty$ 几乎必然成立，则存在足够大的 $n$ 使“全部无穷团簇均与 $\Lambda_n$ 相交”的事件 $F_n$ 满足 ${\mathbb{P}}_p(F_n) > 0$。注意到 $F_n$ 的等价表述“删去 $E_n$ 中的边后所有无穷团簇均与 $\partial\Lambda_n$ 相交”与 $E_n$ 内的边相互独立，故强制打开 $E_n$ 内全部边（概率 $p^{|E_n|}>0$）将所有无穷团簇粘合为一，导出 ${\mathbb{P}}_p(N_\infty = 1) \ge p^{|E_n|}{\mathbb{P}}_p(F_n) > 0$，与遍历性矛盾。

  再排除 $N_\infty = \infty$ 几乎必然的情形。称顶点 $x\in{\mathbb{Z}}^d$ 为**三分叉点**（trifurcation，记事件 $T_x$），若 $x$ 位于某无穷团簇中且删去 $x$ 后该团簇裂解为至少 $3$ 个互不连通的无穷分支。若 $N_\infty = \infty$ 几乎必然成立，可取大盒 $\Lambda_m$ 使至少三个不同无穷团簇与之相交的事件有正概率。沿各团簇的一条无穷自回避路径取最后离盒的边，便找到通往盒外三个不同无穷分支的出口。条件于盒外两端均在 $\Lambda_m$ 外的边，选定这样的三个出口，只打开这三条出边和盒内连接其内端点的一棵极小树，关闭其余与盒相接的边。这一有限修改有正概率，且三个出口在树中的汇合点为三分叉点。由平移不变性得 ${\mathbb{P}}_p(T_0)>0$。另一方面，对任意大盒 $\Lambda_n$（$n\ge 2$），先破除 $\omega|_{\Lambda_n}$ 中所有圈得到生成森林，再反复剪除不落在 $\partial\Lambda_n$ 上的度为 $1$ 的叶顶点并丢弃孤立点；位于 $\Lambda_{n-1}$ 内的每个三分叉点在修剪后的森林中度数仍至少为 $3$，而所有叶顶点皆落于 $\partial\Lambda_n$。由有限森林的度数恒等式 $\sum_{k\ge 3}(k-2)|V_k| = |V_1| - 2c$，确定性地成立 $|T\cap\Lambda_{n-1}| \le |\partial\Lambda_n|$（详细构造与证明见习题 12.4）。利用平移不变性取期望得

$$
{\mathbb{P}}_p(T_0) = \frac{\mathbb{E}_p[|T\cap\Lambda_{n-1}|]}{|\Lambda_{n-1}|}
    \le \frac{|\partial\Lambda_n|}{|\Lambda_{n-1}|}
    = O\!\left(\frac{1}{n}\right) \xrightarrow{n\to\infty} 0,
$$

  矛盾，故 ${\mathbb{P}}_p(N_\infty \le 1) = 1$。关于连续性：$\theta(p) = \inf_n\theta_n(p)$ 是连续递增多项式的递减极限，故处处右连续；在 $p_0 > p_c$ 处借助单调耦合与唯一无穷团簇的存在性，若 $0\in C^{p_0}_\infty$ 但对一切 $p<p_0$ 有 $0\notin C^p_\infty$，则 $0$ 连接到某固定 $p_1\in(p_c,p_0)$ 的唯一无穷团簇的有限路径上必存在边 $e$ 满足 $U_e = p_0$，而可数并 ${\mathbb{P}}(\exists e : U_e = p_0)=0$，故左连续。 $\blacksquare$

#### 例 12.9（反例：非顺从正则树上的无穷多无穷团簇）

  上述证明依赖 ${\mathbb{Z}}^d$ 的**顺从性**（amenability）：边界体积比 $|\partial\Lambda_n|/|\Lambda_{n-1}|\to 0$。考虑每个顶点度数为 $d+1$（$d\ge 2$）的无穷正则树 $\mathbb{T}_d$，其任意有限子树均满足 $|\partial F|/|F| \ge (d-1)/d > 0$（非顺从图）。在 $\mathbb{T}_d$ 上，原点沿 $d+1$ 条初边各自独立生长出子代分布为 $\mathrm{Bin}(d, p)$ 的 Galton–Watson 分枝树（见第 8 章），故临界概率为 $p_c(\mathbb{T}_d) = 1/d$；但对任意 $p\in(1/d, 1)$，可沿一条无穷射线选取无穷多个互不相交的侧枝。每条侧枝的入口边关闭且内部根点存活的概率为同一正常数，这些事件相互独立，故几乎必然存在无穷多个无穷团簇，唯一性阈值满足 $p_u(\mathbb{T}_d) = 1 > p_c(\mathbb{T}_d)$。

将锋利相变定理 12.7、唯一性定理 12.8 与自对偶式 (12.11) 汇合，便一步得到平面渗流的里程碑定理。

> [!IMPORTANT] 定理 12.10（Kesten 定理）
> 二维方格 ${\mathbb{Z}}^2$ 上 Bernoulli 键渗流的临界概率精确等于 $p_c({\mathbb{Z}}^2) = \frac{1}{2}$，且在临界点处不存在无穷团簇，即 $\theta(\frac{1}{2}) = 0$。

**证明.** **第一步（证明 $\theta(\frac{1}{2}) = 0$，从而 $p_c({\mathbb{Z}}^2) \ge \frac{1}{2}$）**：只需证若 $\theta(p)>0$，则 $\lim_{m\to\infty}{\mathbb{P}}_p(H_{2m+1}) = 1$（从而与 (12.11) 在 $p=1/2$ 处矛盾）。设 $\theta(p)>0$，对任意固定整数 $k\ge 1$ 及 $m > k+1$，令 $n = 2m+1$，在矩形 $R_n = [0,2m+1]\times[0,2m]$ 中考虑两个同尺度的正方形 $Q \coloneqq [0,2m]^2$ 与 $Q' \coloneqq [1,2m+1]\times[0,2m]$，及其中心附近的小盒 $B_k \coloneqq (m,m)+\Lambda_k$ 与 $B'_k \coloneqq (m+1,m)+\Lambda_k$，两者均包含于 $W_k \coloneqq (m,m)+\Lambda_{k+1}$。若 $B_k\leftrightarrow\infty$，其路径必在 $Q$ 内触及 $Q$ 的四条边之一；由正方形对称性与平方根技巧 (12.3)，

$$
{\mathbb{P}}_p\bigl(B_k \xleftrightarrow{Q} \text{左边界}(R_n)\bigr)
    \ge 1 - {\mathbb{P}}_p(\Lambda_k\not\leftrightarrow\infty)^{1/4},
$$

  同理 ${\mathbb{P}}_p(B'_k \xleftrightarrow{Q'} \text{右边界}(R_n)) \ge 1 - {\mathbb{P}}_p(\Lambda_k\not\leftrightarrow\infty)^{1/4}$。记这两事件之交为 $A_{m,k}$，由并界得 ${\mathbb{P}}_p(A_{m,k}) \ge 1 - 2{\mathbb{P}}_p(\Lambda_k\not\leftrightarrow\infty)^{1/4}$。另一方面，若 $A_{m,k}$ 发生但左右穿越 $H_n$ 不发生，则在正方形 $Q = (m,m)+\Lambda_m$ 内必存在两个互不相交的开放团簇同时连接 $W_k$ 至 $\partial Q$。平移至原点，记 $D_{k,m}$ 为 $\Lambda_m$ 内存在两个不相交开放团簇同时连接 $\Lambda_{k+1}$ 至 $\partial\Lambda_m$ 的事件。显然 $D_{k,m}$ 随 $m$ 递减；若 $\omega\in\bigcap_{m>k+1} D_{k,m}$，由 $\Lambda_{k+1}$ 有限及鸽巢原理，必存在一对顶点 $u,v\in\Lambda_{k+1}$ 对无穷多个 $m$ 落在 $\Lambda_m$ 内两个不同的大团簇中，故 $u,v$ 均在无穷团簇内但无法由任何有限路径相连，即 $\bigcap_m D_{k,m}\subseteq\{N_\infty\ge 2\}$。由定理 12.8 得 $\lim_{m\to\infty}{\mathbb{P}}_p(D_{k,m})=0$，于是

$$
\liminf_{m\to\infty}{\mathbb{P}}_p(H_{2m+1})
    \ge \liminf_{m\to\infty}\bigl({\mathbb{P}}_p(A_{m,k}) - {\mathbb{P}}_p(D_{k,m})\bigr)
    \ge 1 - 2{\mathbb{P}}_p(\Lambda_k\not\leftrightarrow\infty)^{1/4}.
$$

  由于 $\theta(p)>0$ 且由遍历性几乎必然存在无穷团簇，令 $k\to\infty$ 有 ${\mathbb{P}}_p(\Lambda_k\not\leftrightarrow\infty)\to 0$，即得 $\lim_{m\to\infty}{\mathbb{P}}_p(H_{2m+1}) = 1$。

  **第二步（证明 $p_c({\mathbb{Z}}^2) \le \frac{1}{2}$）**：对任意 $p < p_c({\mathbb{Z}}^2)$，由定理 12.7 存在 $c_p > 0$ 使 $\theta_n(p) \le e^{-c_p n}$。若 $R_n = [0,n]\times[0,n-1]$ 被左右穿越，则左边界 $n$ 个顶点中必至少有一点连通至距离 $n$ 处，由并界与平移不变性得

$$
{\mathbb{P}}_p(H_n) \le n\,\theta_n(p) \le n e^{-c_p n} \xrightarrow{n\to\infty} 0.
$$

  对比 (12.11) 知 $p = 1/2$ 不可能严格小于 $p_c({\mathbb{Z}}^2)$，故 $p_c({\mathbb{Z}}^2)\le 1/2$。两步合即得 $p_c({\mathbb{Z}}^2)=1/2$ 与 $\theta(1/2)=0$。 $\blacksquare$

自对偶性仅给出近正方形穿越概率为 $1/2$；要刻画临界点处的宏观几何、证明一点至边界的幂律衰减并建立共形不变性的紧性前提，核心工具是将正方形穿越概率提升至任意长宽比矩形的 **Russo–Seymour–Welsh（RSW）理论**。

> [!IMPORTANT] 定理 12.11（Russo–Seymour–Welsh（RSW）定理与临界幂律衰减）
> 在二维方格 ${\mathbb{Z}}^2$ 临界点 $p = 1/2$ 处：
>
> 1. 对任意整数 $n\ge 1$，长宽比 $3:2$ 的矩形水平穿越满足一致下界 ${\mathbb{P}}_{1/2}\bigl(H(3n,2n)\bigr) \ge \frac{1}{128}$；更一般地，对任意长宽比 $\rho > 0$，存在仅依赖 $\rho$ 的常数 $c(\rho) > 0$ 使对一切 $n\ge 1$ 有
>
> $$
> c(\rho) \le {\mathbb{P}}_{1/2}\bigl(H(\lceil \rho n\rceil, n)\bigr) \le 1 - c(\rho); \tag{12.12}
> $$
> 2. 存在绝对常数 $\alpha > 0$ 与 $C > 0$，使对一切 $n\ge 1$ 成立双侧幂律界
>
> $$
> \frac{1}{2n} \le \theta_n\!\left(\frac{1}{2}\right) \le C n^{-\alpha}. \tag{12.13}
> $$

**证明.** (1) 构造矩形 $R \coloneqq [-n,2n]\times[-n,n]$、中央正方形 $S \coloneqq [0,n]^2$ 以及左右两个大正方形 $S' \coloneqq [-n,n]^2$、$S'' \coloneqq [0,2n]\times[-n,n]$。由于 $S$ 包含 $[0,n]\times[0,n-1]$ 及其旋转，由 (12.11) 知 ${\mathbb{P}}_{1/2}(H(S)) = {\mathbb{P}}_{1/2}(V(S)) \ge 1/2$，同理 ${\mathbb{P}}_{1/2}(H(S')) \ge 1/2$。定义递增事件 $B$ 为：$S$ 存在上下开放穿越，且该穿越在 $S'$ 内连通至 $S'$ 的左边界 $L \coloneqq \{-n\}\times[-n,n]$。对称定义 $B'$ 为：$S$ 存在上下开放穿越在 $S''$ 内连通至右边界 $\{2n\}\times[-n,n]$。

  当 $V(S)$ 发生时，取 $S$ 内最靠右的上下开放穿越 $\Gamma$。对任意固定自回避上下路径 $\gamma$，事件 $\{V(S),\,\Gamma = \gamma\}$ 仅依赖 $\gamma$ 上的边及 $S$ 中严格位于 $\gamma$ 右侧的边（无更靠右穿越等价于右侧存在对偶路径），从而与所有严格位于 $\gamma$ 左侧或下半平面 $y<0$ 的边完全独立。令 $\sigma(\gamma)$ 为 $\gamma$ 关于横轴 $y=0$ 的反射，则 $\gamma\cup\sigma(\gamma)$ 构成 $S'$ 的对称上下分割线。记 $U(\gamma)$ 为 $S'$ 中至少一端严格位于 $\gamma\cup\sigma(\gamma)$ 左侧的边集，则 $U(\gamma)$ 关于反射 $\sigma$ 严格对称且与 $\{V(S),\Gamma=\gamma\}$ 完全独立。在 $U(\gamma)$ 上，任何横跨 $S'$ 的开放路径在首次触及 $\gamma\cup\sigma(\gamma)$ 前的边均落于 $U(\gamma)$ 内，故 $H(S') \subseteq \{L\xleftrightarrow{U(\gamma)}\gamma\}\cup\{L\xleftrightarrow{U(\gamma)}\sigma(\gamma)\}$。由反射对称性与并界得

$$
{\mathbb{P}}_{1/2}\bigl(L \xleftrightarrow{U(\gamma)} \gamma\bigr)
    \ge \frac{1}{2}{\mathbb{P}}_{1/2}\bigl(H(S')\bigr) \ge \frac{1}{4}.
$$

  对全部可能路径 $\gamma$ 求和并利用独立性，立即得到

$$
{\mathbb{P}}_{1/2}(B)
    \ge \sum_\gamma {\mathbb{P}}_{1/2}\bigl(L \xleftrightarrow{U(\gamma)} \gamma\bigr)\,{\mathbb{P}}_{1/2}(V(S),\Gamma=\gamma)
    \ge \frac{1}{4}{\mathbb{P}}_{1/2}(V(S)) \ge \frac{1}{8},
$$

  由左右对称性 ${\mathbb{P}}_{1/2}(B') = {\mathbb{P}}_{1/2}(B) \ge 1/8$。现在观察：若 $H(S)\cap B\cap B'$ 同时发生，则 $S$ 内的水平穿越必与 $B$、$B'$ 提供的两条 $S$ 内竖直穿越均相交，从而将 $R$ 的左边界与右边界在 $R$ 内相连，即 $H(S)\cap B\cap B'\subseteq H(R)$。应用 Harris–FKG 不等式 (12.1) 立得

$$
{\mathbb{P}}_{1/2}\bigl(H(3n,2n)\bigr)
    \ge {\mathbb{P}}_{1/2}(H(S))\,{\mathbb{P}}_{1/2}(B)\,{\mathbb{P}}_{1/2}(B')
    \ge \frac{1}{2}\cdot\frac{1}{8}\cdot\frac{1}{8} = \frac{1}{128}.
$$

  对一般 $\rho > 1$，将宽度为 $\lceil\rho n\rceil$ 的长条用有限个沿水平步长 $n/2$ 重叠的 $3:2$ 矩形覆盖，并在每个重叠正方形处要求同时发生竖直穿越，重复应用 FKG 即得一致下界 $c(\rho) > 0$；对偶矩形的竖直穿越下界给出对称上界 $1 - c(\rho)$。

  (2) 下界由 $n\,\theta_n(1/2) \ge {\mathbb{P}}_{1/2}(H_n) = 1/2$ 直接得出。对上界，对每个尺度 $m = 4^{k-1}$，在环域 $\Lambda_{3m}\setminus\Lambda_{2m}\subseteq\Lambda_{4m}\setminus\Lambda_m$ 内放置四条长宽比 $6:1$ 的对偶矩形带（如 $[-3m,3m]\times[2m,3m]$ 及其三个 $\pi/2$ 旋转）。当四条带均沿长方向存在对偶开放穿越时，它们在四角相交围成一条隔离 $\Lambda_m$ 与 $\partial\Lambda_{4m}$ 的对偶闭回路。由 (1) 的对偶版本与 FKG 不等式，该回路概率至少为 $c_0^4 > 0$，从而 ${\mathbb{P}}_{1/2}(\partial\Lambda_{4^{k-1}}\leftrightarrow\partial\Lambda_{4^k})\le 1 - c_0^4$。利用各环域边集互不相交的独立性，对 $k=1,\dots,\lfloor\log_4 n\rfloor$ 连乘即得 $\theta_n(1/2) \le (1-c_0^4)^{\lfloor\log_4 n\rfloor} \le C n^{-\alpha}$（$\alpha = -\log_4(1-c_0^4) > 0$）。 $\blacksquare$

RSW 理论表明临界二维渗流在任意宏观拓扑矩形内的穿越概率都与尺度无关地远离 $0$ 和 $1$，这直接指向一个更深层的几何对称性：当格距 $\delta\to 0$ 时，穿越概率的标度极限是否具备**共形不变性**（conformal invariance）？为获得精确的离散复分析结构，转向**三角格位渗流**（site percolation on the triangular lattice $\mathbb{T}$）：等价地将对偶六角格 $\mathbb{H}$ 的每个六边形面以概率 $1/2$ 独立染黑（开放）或染白（关闭），该模型天然自对偶且 $p_c^{\mathrm{site}}(\mathbb{T}) = 1/2$。

设 $(\Omega, a, b, c, d)$ 为带四个按逆时针排列边界点的单连通 Jordan 区域（**拓扑矩形**），用网格步长 $\delta > 0$ 的六角格有限子区域 $(\Omega_\delta, a_\delta, b_\delta, c_\delta, d_\delta)$ 在 Carathéodory 意义下逼近之。令 $j \coloneqq e^{2\pi i/3}$，$T \subset {\mathbb{C}}$ 为顶点依次位于 $1, j, j^2$ 的等边三角形。

> [!IMPORTANT] 定理 12.12（Smirnov 定理与 Cardy–Carleson 共形穿越公式）
> 设 $\Phi:\Omega\to T$ 为唯一将 $(a,b,c)$ 映至 $(1,j,j^2)$ 的共形映射，并记 $\Phi(d) = x + (1-x)j^2$（其中 $x\in[0,1]$ 为 $\Phi(d)$ 在边 $[j^2,1]$ 上的线性坐标）。则在三角格临界位渗流中，
>
> $$
> \lim_{\delta\to 0}{\mathbb{P}}_{1/2}\bigl((a_\delta b_\delta) \xleftrightarrow{\Omega_\delta} (c_\delta d_\delta)\bigr) = x, \tag{12.14}
> $$
>
>   其中 $(a_\delta b_\delta)$、$(c_\delta d_\delta)$ 为沿 $\partial\Omega_\delta$ 逆时针方向的边界弧段。

**证明要点.** 利用三角格染色与六角格**环路 $O(1)$ 模型**（loop $O(1)$ model）的界面对应：用六角格边刻画黑白面色墙，记 $\mathcal{E}_\Omega^\emptyset$ 为 $\Omega_\delta$ 内全体无自交闭环路构型（偶数度子图，$|\mathcal{E}_\Omega^\emptyset| = 2^N$，$N$ 为六边形面数），记 $\mathcal{E}_\Omega^{az,bc}$ 为包含闭环路以及两条互不相交的自回避路径（一条从边界中边 $a_\delta$ 至内部中边 $z$，另一条从 $b_\delta$ 至 $c_\delta$）的构型集。定义三点**拟费米子可观测量**（parafermionic observable）：

$$
F_a^\delta(z) \coloneqq 2^{-N}\bigl|\mathcal{E}_\Omega^{az,bc}\bigr|,
    \qquad
    F^\delta(z) \coloneqq F_a^\delta(z) + j F_b^\delta(z) + j^2 F_c^\delta(z)
$$

  （$F_b^\delta, F_c^\delta$ 轮换 $a,b,c$ 定义）。核心证明分四步：

1. **单位分解与边界值**：对称差双射给出 $F_a^\delta(z) + F_b^\delta(z) + F_c^\delta(z) \equiv 1$，故 $F^\delta(\Omega_\delta)\subseteq T$。在边界弧 $(a_\delta b_\delta)$、$(b_\delta c_\delta)$、$(c_\delta a_\delta)$ 上分别有 $F_c^\delta=0$、$F_a^\delta=0$、$F_b^\delta=0$，即 $\partial\Omega_\delta$ 映入 $\partial T$ 的三条边；特别地，对 $z = d_\delta\in(c_\delta a_\delta)$，界面双射直接给出 $F_a^\delta(d_\delta) = {\mathbb{P}}_{1/2}((a_\delta b_\delta)\xleftrightarrow{\Omega_\delta}(c_\delta d_\delta))$。
2. **离散 Morera 关系（局域三元组对消）**：对 $\Omega_\delta$ 的任意内部顶点 $v$ 及其周围逆时针排列的三条中边 $p,q,r$，将 $\mathcal{E}_\Omega^{a\cdot,bc}\cup\mathcal{E}_\Omega^{b\cdot,ca}\cup\mathcal{E}_\Omega^{c\cdot,ab}$ 中的构型按在 $v$ 处增删两条半边配成三元组 $(\omega_1,\omega_2,\omega_3)$，利用 $1+j+j^2 = 0$ 逐组精确对消，得

$$
(p - v)F^\delta(p) + (q - v)F^\delta(q) + (r - v)F^\delta(r) = 0.
$$

    上式恰表明 $F^\delta$ 沿每个对偶基本三角形的离散围道积分为零，从而沿任意闭折线积分为零。
3. **预紧性**：借助三角格上的 RSW 穿越估计（定理 12.11 的位渗流版本），$|F_a^\delta(z) - F_a^\delta(z')|$ 受控于某界面恰好分离 $z$ 与 $z'$ 的事件概率，故在每个内部紧集上存在 $\alpha > 0$ 使 $|F^\delta(z) - F^\delta(z')|\le C|z-z'|^\alpha$ 一致成立。由 Arzelà–Ascoli 定理，$(F^\delta)_{\delta>0}$ 在紧子集上一致预紧。
4. **极限唯一识别**：由离散围道积分归零及经典 Morera 定理，任意子列极限 $F$ 在 $\Omega$ 内全纯。再由边界处的 RSW 估计控制跨越小横截线的振荡，得连续边界值，将三段边界弧分别映入对应三条边，且 $(a,b,c)\mapsto(1,j,j^2)$。故边界像绕三角形内每一点的绕数为一，由辐角原理，$F$ 是所求的共形映射 $\Phi$。比对 $z = d$ 在边 $[j^2, 1]$ 上的线性坐标即证 (12.14)。 $\blacksquare$

由 Smirnov 定理出发，进一步可证三角格临界位渗流的探索界面在标度极限下收敛至第 13 章的 Schramm–Loewner 演化 $\mathrm{SLE}_6$，结合 Kesten 标度关系便可严格计算一系列二维临界指数。

> [!IMPORTANT] 命题 12.13（二维临界渗流的臂指数与精确临界指数）
> 记 $\mathcal{A}_1(n) \coloneqq \{0\leftrightarrow\partial\Lambda_n\}$ 为单臂事件，$\mathcal{A}_4(n)$ 为原点邻域至 $\partial\Lambda_n$ 同时存在四条交错颜色（开放–关闭–开放–关闭）不相交路径的四臂关键事件。对三角格临界位渗流，借助 $\mathrm{SLE}_6$ 的鞅计算可得单臂与四臂指数分别为
>
> $$
> \alpha_1 = \frac{5}{48}, \qquad \alpha_4 = \frac{5}{4},
> $$
>
>   即 ${\mathbb{P}}_{1/2}(\mathcal{A}_1(n)) = n^{-5/48+o(1)}$、${\mathbb{P}}_{1/2}(\mathcal{A}_4(n)) = n^{-5/4+o(1)}$。由此经由 Kesten 标度关系导出临界团簇分形维数 $d_f = 2 - \alpha_1 = \frac{91}{48}$，以及下列临界指数：
>
> $$
> \begin{aligned}
> \nu &= \frac{1}{2 - \alpha_4} = \frac{4}{3},
>     &\beta &= \alpha_1 \nu = \frac{5}{36},
>     &\gamma &= (2 - 2\alpha_1)\nu = \frac{43}{18}, \\
>     \eta &= 2\alpha_1 = \frac{5}{24},
>     &\delta &= \frac{2}{\alpha_1} - 1 = \frac{91}{5},
>     &\tau &= 2 + \frac{1}{\delta} = \frac{187}{91}.
> \end{aligned}
> $$
>
>   其中关联长度 $\xi(p) = |p-p_c|^{-\nu+o(1)}$，渗流概率 $\theta(p) = (p-p_c)^{\beta+o(1)}$（$p\downarrow p_c$），磁化率 $\chi(p) = (p_c-p)^{-\gamma+o(1)}$（$p\uparrow p_c$），临界两点函数 ${\mathbb{P}}_{p_c}(0\leftrightarrow x) = |x|^{-\eta+o(1)}$；单位体积内尺寸为 $s$ 的团簇数密度按 $n_s \approx s^{-\tau}$ 衰减，而原点所属团簇的尺寸尾概率满足 ${\mathbb{P}}_{p_c}(|C(0)|\ge s) = s^{-1/\delta+o(1)}$（由 ${\mathbb{P}}_{p_c}(|C(0)|\ge s)=\sum_{t\ge s}t\,n_t$ 得出指数关系）。

按普适性猜想，上述指数对二维方格 ${\mathbb{Z}}^2$ 键渗流同样精确成立（第 12.4 节将直接数值检验 $\tau = 187/91$）。

## 12.3 Fortuin–Kasteleyn 随机簇模型、Potts 耦合与高维临界行为

Bernoulli 渗流是边状态完全独立的乘积测度；统计物理中更广泛的相变模型（如 Ising 与 $q$-态 Potts 自旋模型，见卷八第 11–12 章）可通过**Fortuin–Kasteleyn（FK）随机簇模型**统一纳入相依键渗流框架。

> [!NOTE] 定义 12.14（Fortuin–Kasteleyn（FK）随机簇测度）
> 设 $G=(V,E)$ 为有限图（可带有指定边界子集 $\partial G\subseteq V$），参数 $p\in[0,1]$ 称为**边权**，$q > 0$ 称为**簇权**。对边界条件 $\xi\in\{0,1\}$（$\xi=0$ 表示**自由边界**，$\xi=1$ 表示将 $\partial G$ 上所有顶点粘合为单一顶点的**有线边界**），定义构型 $\omega\in\{0,1\}^E$ 的**随机簇测度**（random-cluster measure）为
>
> $$
> \phi_{G,p,q}^\xi(\omega)
>     \coloneqq \frac{1}{Z^\xi(G,p,q)}\,p^{|\omega|}(1-p)^{|E|-|\omega|}\,q^{k^\xi(\omega)}, \tag{12.15}
> $$
>
>   其中 $|\omega| = \sum_{e\in E}\omega_e$ 为开放边数，$k^\xi(\omega)$ 为在边界条件 $\xi$ 下所得图 $(V,\omega)$ 的连通分支数，$Z^\xi(G,p,q)$ 为归一化配分函数。

当 $q=1$ 时，$\phi_{G,p,1}^\xi$ 退化为独立 Bernoulli 键渗流 ${\mathbb{P}}_p$；当 $p, q\to 0^+$ 且 $q/p\to 0$ 时，自由边界测度收敛于连通图 $G$ 上的均匀生成树（与第 10 章行列式点过程相通）。当 $q\ge 1$ 时，由于图拟阵的秩函数 $r^\xi(\omega) \coloneqq |V^\xi| - k^\xi(\omega)$ 次模，连通分支数 $k^\xi(\omega)$ 满足**超模性**（supermodularity）：

$$
k^\xi(\omega\vee\omega') + k^\xi(\omega\wedge\omega') \ge k^\xi(\omega) + k^\xi(\omega'),
$$

再结合 $|\omega\vee\omega'| + |\omega\wedge\omega'| = |\omega| + |\omega'|$，立知当 $q\ge 1$ 时 $\phi_{G,p,q}^\xi$ 满足 FKG 格条件 (12.2)。由此推出对一切 $q\ge 1$：(1) 测度 $\phi_{G,p,q}^\xi$ 满足 FKG 正关联不等式；(2) 关于边界条件单调 $\phi_{G,p,q}^0 \preceq_{\mathrm{st}} \phi_{G,p,q}^1$；(3) 在任意子图 $H\subset G$ 上满足**区域 Markov 性**（条件于外部构型 $\omega|_{E\setminus E(H)}$ 等价于施加外部连通诱导的边界条件）；(4) 沿递增盒 $\Lambda_n\uparrow{\mathbb{Z}}^d$ 存在极小与极大无限体积弱极限测度 $\phi_{p,q}^0 \preceq_{\mathrm{st}} \phi_{p,q}^1$。反之，当 $0 < q < 1$ 时 格条件的不等号反向，仅凭这一点无法推出负关联。

对整数簇权 $q\in\{2,3,4,\dots\}$，随机簇模型与有限图 $G=(V,E)$ 上的铁磁 $q$-态 Potts 模型

$$
\pi_{G,\beta,q}(\sigma)
  \coloneqq \frac{1}{Z_{\mathrm{Potts}}(G,\beta,q)}\exp\!\left(\beta\sum_{\{u,v\}\in E}\mathbf{1}_{\{\sigma_u=\sigma_v\}}\right),
  \qquad \sigma\in\{1,\dots,q\}^V
$$

之间存在精确的概率耦合。

> [!IMPORTANT] 命题 12.15（Edwards–Sokal 耦合与自旋–连通恒等式）
> 设 $q\in\{2,3,\dots\}$，$\beta > 0$，令 $p \coloneqq 1 - e^{-\beta}$。在乘积空间 $\{1,\dots,q\}^V\times\{0,1\}^E$ 上定义联合概率测度
>
> $$
> \mu_{\mathrm{ES}}(\sigma,\omega)
>     \coloneqq \frac{1}{Z_{\mathrm{ES}}}\prod_{e=\{u,v\}\in E}
>     \Bigl[(1-p)\mathbf{1}_{\{\omega_e=0\}} + p\,\mathbf{1}_{\{\omega_e=1,\,\sigma_u=\sigma_v\}}\Bigr].
> $$
>
>   则：
>
> 1. $\mu_{\mathrm{ES}}$ 关于自旋 $\sigma$ 的边际分布恰为 Potts 测度 $\pi_{G,\beta,q}$，关于键构型 $\omega$ 的边际分布恰为自由边界随机簇测度 $\phi_{G,p,q}^0$；
> 2. 两个条件分布显式刻画为：(a) 给定 $\omega$，对 $\omega$ 的每个连通团簇独立等概率赋予 $\{1,\dots,q\}$ 中的同一种颜色；(b) 给定 $\sigma$，对每条同色边（$\sigma_u=\sigma_v$）以概率 $p$ 独立打开，其余异色边全部关闭。交替执行两步保持 $\mu_{\mathrm{ES}}$ 不变，每轮记录自旋构型便得到关于 $\pi_{G,\beta,q}$ 可逆的 **Swendsen–Wang 团簇采样链**；
> 3. 对任意两顶点 $x,y\in V$，成立自旋–连通恒等式
>
> $$
> \pi_{G,\beta,q}(\sigma_x = \sigma_y) - \frac{1}{q}
>       = \left(1 - \frac{1}{q}\right)\phi_{G,p,q}^0(x \leftrightarrow y). \tag{12.16}
> $$

**证明.** (1) 对 $\omega\in\{0,1\}^E$ 求和，每条边 $e=\{u,v\}$ 独立贡献因子 $(1-p) + p\mathbf{1}_{\{\sigma_u=\sigma_v\}} = e^{-\beta}\cdot e^{\beta\mathbf{1}_{\{\sigma_u=\sigma_v\}}}$，提出常数 $e^{-\beta|E|}$ 即得边际分布 $\pi_{G,\beta,q}(\sigma)$。反之，固定 $\omega$，乘积非零当且仅当 $\sigma$ 在 $\omega$ 的每个连通分支上取常数，共有 $q^{k^0(\omega)}$ 种兼容着色，每种权值均为 $p^{|\omega|}(1-p)^{|E|-|\omega|}$，故对 $\sigma$ 求和精确得 $\phi_{G,p,q}^0(\omega)$。

  (2) 由联合权重除以边际分布即得 (a) 与 (b)，两步各自保持联合分布不变。自旋链的一步转移概率 $P$ 满足 $\pi_{G,\beta,q}(\sigma)P(\sigma,\sigma')=\sum_\omega\phi_{G,p,q}^0(\omega)\mu_{\mathrm{ES}}(\sigma\mid\omega)\mu_{\mathrm{ES}}(\sigma'\mid\omega)$，右侧关于 $\sigma,\sigma'$ 对称，即得细致平衡。

  (3) 条件于 $\omega$：若 $x\leftrightarrow y$ 则 $\sigma_x=\sigma_y$ 必发生；若 $x\not\leftrightarrow y$ 则两团簇颜色独立均匀抽取，同色概率为 $1/q$。取期望得 $\pi_{G,\beta,q}(\sigma_x=\sigma_y) = \phi_{G,p,q}^0(x\leftrightarrow y) + \frac{1}{q}\bigl(1-\phi_{G,p,q}^0(x\leftrightarrow y)\bigr)$，移项即证 (12.16)。 $\blacksquare$

> **注 12.16（与 Ising 模型常规逆温标度的换算）**：
  对于卷八第 12 章中采用 $\tau_u\in\{\pm 1\}$、Hamilton 量 $-\sum_{\{u,v\}}\tau_u\tau_v$ 的 Ising 模型，因 $\tau_u\tau_v = 2\mathbf{1}_{\{\tau_u=\tau_v\}}-1$，对应关系为 $\beta = 2\beta_{\mathrm{Ising}}$，即 $p = 1 - e^{-2\beta_{\mathrm{Ising}}}$；且由 (12.16) 直接得两点关联 $\mathbb{E}[\tau_x\tau_y] = \phi_{G,p,2}^0(x\leftrightarrow y)$，自发磁化强度恰好等于有线渗流概率 $\theta(p,2) \coloneqq \phi_{p,2}^1(0\leftrightarrow\infty)$。

在二维方格 ${\mathbb{Z}}^2$ 上，平面自对偶性自然推广到任意簇权 $q \ge 1$，不仅给出精确临界点公式，而且揭示出 $q = 4$ 处连续相变与一级相变的尖锐分野。

> [!IMPORTANT] 定理 12.17（二维随机簇模型的自对偶临界点与连续性二分）
> 对任意簇权 $q\ge 1$，考虑 ${\mathbb{Z}}^2$ 上的 FK 随机簇模型，定义临界概率 $p_c(q) \coloneqq \inf\{p\in[0,1] : \phi_{p,q}^1(0\leftrightarrow\infty) > 0\}$。则：
>
> 1. **精确自对偶临界点与全维锋利性**：在 ${\mathbb{Z}}^2$ 上
>
> $$
> p_c(q) = p_{\mathrm{sd}}(q) \coloneqq \frac{\sqrt{q}}{1 + \sqrt{q}}, \tag{12.17}
> $$
>
>     特别在 $q=2$ 时由 $\beta_c^{\mathrm{Ising}} = -\frac{1}{2}\ln(1-p_c(2))$ 精确复现 Onsager 临界逆温 $\frac{1}{2}\ln(1+\sqrt{2})$。而且在任意维数 $d\ge 2$ 与 $q\ge 1$ 下相变皆锋利（此时 $p_c(q)$ 取对应维数的临界值）：对一切 $p < p_c(q)$，存在 $c(p,q)>0$ 使 $\phi_{p,q}^1(0\leftrightarrow\partial\Lambda_n) \le e^{-c(p,q)n}$ 对所有 $n\ge 1$ 成立。
> 2. **连续与一级相变二分（Baxter 阈值 $q_c(2) = 4$）**：在二维临界点 $p = p_c(q)$ 处，
>
> - 当 $1 \le q \le 4$ 时发生**连续相变**（二阶相变）：极限测度唯一 $\phi_{p_c,q}^0 = \phi_{p_c,q}^1$，临界无渗流 $\theta(p_c,q)=0$，且满足强 RSW 穿越界与多项式混合性，$c n^{-1} \le \phi_{p_c,q}^0(0\leftrightarrow\partial\Lambda_n) \le n^{-c}$；
> - 当 $q > 4$ 时发生**不连续相变**（一级相变）：临界点存在有序/无序相共存 $\phi_{p_c,q}^0 \neq \phi_{p_c,q}^1$，有序相满足 $\phi_{p_c,q}^1(0\leftrightarrow\infty) > 0$（序参量跳变与潜热非零），而自由相仍呈指数衰减 $\phi_{p_c,q}^0(0\leftrightarrow\partial\Lambda_n) \le e^{-\tau(q)n}$（$\tau(q)>0$）。

**对偶公式推导与二分机制要点.** 先完整推导平面自对偶点 $p_{\mathrm{sd}}(q)$。设 $G=(V,E)$ 为有限连通平面图，对偶图 $G^*=(V^*,E^*)$ 的顶点数对应 $G$ 的面数。对构型 $\omega\in\{0,1\}^E$ 及其对偶 $\omega^*_{e^*}=1-\omega_e$，子图 $(V,\omega)$ 的每个面恰好对应对偶子图 $(V^*,\omega^*)$ 的一个连通分支，故面数 $f(\omega) = k(\omega^*)$。由平面图 Euler 公式 $|V| - |\omega| + f(\omega) = 1 + k(\omega)$，得 $k(\omega) = |V| - 1 - |\omega| + k(\omega^*)$。代入权重并利用 $|\omega| = |E| - |\omega^*|$：

$$
\begin{aligned}
p^{|\omega|}(1-p)^{|E|-|\omega|} q^{k(\omega)}
    &= q^{|V|-1}\!\left(\frac{p}{q}\right)^{|E|-|\omega^*|}(1-p)^{|\omega^*|} q^{k(\omega^*)} \\
    &\propto \left(\frac{q(1-p)}{p}\right)^{|\omega^*|} q^{k(\omega^*)}
     \propto (p^*)^{|\omega^*|}(1-p^*)^{|E|-|\omega^*|} q^{k(\omega^*)},
\end{aligned}
$$

  其中对偶参数 $p^*$ 由 $\frac{p^*}{1-p^*} = \frac{q(1-p)}{p}$ 确定，即 $\frac{p p^*}{(1-p)(1-p^*)} = q$（且自由与有线边界条件互为对偶）。令 $p^* = p$ 即得唯一自对偶点 $p_{\mathrm{sd}}(q) = \frac{\sqrt{q}}{1+\sqrt{q}}$。

  证明 $p_c(q) = p_{\mathrm{sd}}(q)$ 与全维锋利性的关键在于克服相依性：在一般 $q\ge 1$ 下 BK 不等式失效，但将 OSSS 随机决策树不等式 (12.7) 推广至单调测度 $\phi_{p,q}^\xi$ 后，沿随机半径 $k\in\{1,\dots,n\}$ 探索与 $\partial\Lambda_k$ 相交的团簇，仍导出微分不等式 $\theta_n'(p,q) \ge c\frac{n}{S_n}\theta_n(1-\theta_n)$（$S_n=\sum_{k=0}^{n-1}\theta_k$），从而确立全维 $d\ge 2$ 的亚临界指数衰减；在二维结合相依 RSW 重正化即可排除自对偶点以外的临界区间，锁定 (12.17)。

  关于 $q_c(2)=4$ 二分：先对带自由边界条件的矩形穿越概率作尺度重正化，建立一般性二分——临界点要么满足多项式混合性与强 RSW（连续相变），要么自由边界连通概率呈指数衰减 $\tau(q)>0$（一级相变）。再分两侧裁决：(a) 当 $1\le q\le 4$ 时，FK 模型的拟费米子可观测量仍满足离散围道积分归零，由此导出 $\phi_{p_c,q}^0(0\leftrightarrow\partial\Lambda_n)$ 至多按多项式衰减，排除指数衰减分支，确证连续相变；(b) 当 $q > 4$ 时，经由与**六顶点模型**（six-vertex model）的精确映射，利用传递矩阵与 Bethe 拟设（衔接卷八第 3 章）解析计算 Perron–Frobenius 特征值比值，严格证得逆关联长度 $\tau(q) > 0$，确证一级相变。 $\blacksquare$

#### 例 12.18（弱一级相变警示：$q=5$ 的巨观关联长度）

  尽管定理 12.17 严格确立 $q=5 > 4$ 在二维方格上属于一级相变，其由六顶点精确解算出的临界自由相关联长度却高达 $\xi(p_c,5) \approx 2512$ 个格距（相比之下，$q=10$ 时 $\xi(p_c,10)\approx 10.6$）。因此在 $L\le 100$ 的常见数值模拟网格中，$q=5$ 呈现出极难与连续相变区分的“伪临界”行为，直到尺度超过千格以上才会显露双峰相共存；而 $q=10$ 在 $L=40$ 上即可观测到明显的滞后跳变（见习题 12.6）。

转入高维空间 ${\mathbb{Z}}^d$，平面拓扑与自对偶工具全部失效，取而代之的是受临界树启发的平均场理论。

> [!IMPORTANT] 命题 12.19（高维渗流的三角形条件、蕾丝展开与平均场临界指数）
> 定义 Bernoulli 键渗流的**三角形图和**（triangle diagram）
>
> $$
> \nabla(p) \coloneqq \sum_{x,y\in{\mathbb{Z}}^d} {\mathbb{P}}_p(0\leftrightarrow x)\,{\mathbb{P}}_p(x\leftrightarrow y)\,{\mathbb{P}}_p(y\leftrightarrow 0).
> $$
>
>   若临界点满足**三角形条件** $\nabla(p_c) < \infty$，则必有临界无渗流 $\theta(p_c)=0$，且$\beta,\gamma,\delta$ 取平均场数值：
>
> $$
> \beta = 1, \quad \gamma = 1, \quad \delta = 2.
> $$
>
>   对最近邻超立方格 ${\mathbb{Z}}^d$，当 $d\ge 11$ 时，利用**蕾丝展开**（lace expansion）将两点函数 $\tau_p(x) = {\mathbb{P}}_p(0\leftrightarrow x)$ 围绕简单随机游走 Green 函数按关键边作容斥展开，可严格证明红外上界 $\widehat{\tau}_{p_c}(k) \le C|k|^{-2}$ 与三角形条件 $\nabla(p_c) < \infty$。进一步结合近临界两点函数估计，可得 $\nu=1/2$ 与 $\eta=0$。团簇数密度对应的标度指数为 $\tau=2+1/\delta=5/2$。

按量纲分析，若临界两点函数渐近为 $\tau_{p_c}(x) \asymp |x|^{2-d}$，则三角形和对应的双积分 $\iint |x|^{2-d}|y-x|^{2-d}|y|^{2-d}\,\mathrm{d} x\,\mathrm{d} y$ 在无穷远处收敛当且仅当 $2d - 3(d-2) < 0 \iff d > 6$，这表明渗流的**上临界维数**（upper critical dimension）为 $d_c = 6$。表 12.1 汇总了二维与高维平均场临界指数的定量对照。




**表 12.1：Bernoulli 渗流在二维与高维平均场区的临界指数对照（幂律仅表示指数，略去常数与次幂修正）**


| 临界指数与物理意义 | 二维（$d=2$，三角格位渗流） | 高维平均场（$d\ge 11$，键渗流） |
| --- | --- | --- |
| $\beta$（渗流概率 $\theta(p)\sim (p-p_c)^\beta$） | $5/36$ | $1$ |
| $\gamma$（磁化率 $\chi(p)\sim (p_c-p)^{-\gamma}$） | $43/18$ | $1$ |
| $\delta$（原点团簇尾 ${\mathbb{P}}_{p_c}(\|C(0)\|\ge s)\sim s^{-1/\delta}$） | $91/5$ | $2$ |
| $\nu$（关联长度 $\xi(p)\sim \|p-p_c\|^{-\nu}$） | $4/3$ | $1/2$ |
| $\eta$（两点函数 ${\mathbb{P}}_{p_c}(0\leftrightarrow x)\sim \|x\|^{2-d-\eta}$） | $5/24$ | $0$ |
| $\tau = 2+1/\delta$（团簇数密度 $n_s\sim s^{-\tau}$） | $187/91$ | $5/2$ |

> **注 12.20（中间维数的临界行为）**：
  二维的对偶论证和高维的蕾丝展开并未覆盖所有维数。以 ${\mathbb{Z}}^3$ 上的最近邻 Bernoulli 键渗流为例，若能给出单臂概率的上界 $\theta_n(p_c)\le Cn^{-\alpha}$，无论 $\alpha>0$ 多小，令 $n\to\infty$ 就得到 $\theta(p_c)=0$。要确定衰减指数，还需要相匹配的下界。对 $d\ge3$ 的 FK 模型，$q=2$（Ising）的连续相变可用随机流证明，而充分大的 $q$ 对应一级相变。

> [!WARNING] 三个高频误区：BK 不等式边界、团簇尺寸标度与弱一级相变
> 1. **误将 BK 不等式套用于相依 FK 测度**：定理 12.3 的 BK 与 Reimer 不等式本质依赖乘积测度结构，对 $q > 1$ 的 FK 随机簇测度一般不成立（否则易与强正关联矛盾）。对相依模型，可借助 OSSS 决策树不等式 (12.7) 证明相变的锋利性。
> 2. **混淆团簇数密度指数 $\tau$ 与原点团簇尾指数 $1/\delta$**：遍历网格内所有连通分支并统计尺寸频数时，每个尺寸为 $s$ 的团簇仅计数一次，服从 $n_s\propto s^{-\tau}$（二维 $\tau=187/91\approx 2.055$，故互补累积分布按 $s^{-(\tau-1)} = s^{-96/91}$ 衰减）；而随机抽样一个顶点记录其所属团簇尺寸时，尺寸为 $s$ 的团簇被抽中的概率按 $s$ 加权，其尾概率按 $s^{-1/\delta} = s^{-5/91}\approx s^{-0.055}$ 极慢衰减。
> 3. **以小网格数值模拟误判 $q=5$ 的相变阶数**：如例 12.18 所示，一级相变并不保证在任意小网格上出现剧烈跳变——当系统尺寸 $L\ll \xi(p_c,q)$ 时，有限尺度涨落会完全掩盖相共存的双峰结构。

## 12.4 数值实验：键渗流锋利跃迁、Cardy 公式与临界幂律验证

本节以自包含 Python（NumPy 与 SciPy 连通分支 / 快速并查集，固定随机种子）从三个维度直接验证本章核心理论：

1. **二维方格键渗流 S-曲线**：在自对偶近正方形 $R_L = [0,L]\times[0,L-1]$（$L=50,100,200$）上用单调耦合 $\omega_e^p = \mathbf{1}_{\{U_e\le p\}}$ 与路径压缩并查集同步评估 $p\in\{0.46,0.48,0.50,0.52,0.54\}$ 的水平穿越概率，检验 $p=0.50$ 处稳守 $1/2$ 且随 $L$ 增大呈现锋利跃迁；
2. **三角格等边三角形位渗流 Cardy 公式**：在边长 $N=60$ 的等边三角格上划分四条互不相交边界弧，对 $x\in\{0.2,0.4,0.5,0.6,0.8\}$ 检验临界穿越概率精准贴合线性预测 $f(x) = x$；
3. **临界点团簇尺寸幂律指数**：在 $250\times 250$ 周期方格上于 $p=0.50$ 采样全部有限团簇尺寸（剔除每次实现的一个最大团簇以减弱有限尺度平台效应），由对数–对数回归检验互补累积分布斜率 $-(\tau-1)$ 对应的 $\tau\approx 187/91\approx 2.055$。

### 二维键渗流 S-曲线、三角格 Cardy 线性律与临界团簇幂律检验

```python
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

rng = np.random.default_rng(12)

# 1. 方格自对偶矩形键渗流 S-曲线 (单调耦合 + 路径压缩并查集)
def uf_find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x

def sq_scurve(L, ps, trials, rng):
    nr, nc = L, L + 1
    N = nr * nc
    idx = np.arange(N).reshape(nr, nc)
    eu = np.concatenate([idx[:, :-1].ravel(),
                         idx[:-1, 1:-1].ravel()])
    ev = np.concatenate([idx[:, 1:].ravel(),
                         idx[1:, 1:-1].ravel()])
    m, hits = len(eu), np.zeros(len(ps), dtype=int)
    for _ in range(trials):
        par = list(range(N + 2))
        for r in range(nr):
            par[r * nc], par[r * nc + nc - 1] = N, N + 1
        U, prev, crossed = rng.random(m), 0.0, False
        for k, p in enumerate(ps):
            if not crossed:
                sel = np.nonzero((U > prev) & (U <= p))[0]
                for ie in sel.tolist():
                    a = uf_find(par, int(eu[ie]))
                    b = uf_find(par, int(ev[ie]))
                    if a != b:
                        par[a] = b
                crossed = (uf_find(par, N) == uf_find(par, N + 1))
            if crossed:
                hits[k] += 1
            prev = p
    return hits / trials

ps = [0.46, 0.48, 0.50, 0.52, 0.54]
curves = {}
for L, tr in ((50, 200), (100, 120), (200, 60)):
    vals = sq_scurve(L, ps, tr, rng)
    curves[L] = vals
    assert vals[0] < vals[2] < vals[4]
    assert abs(vals[2] - 0.5) < 0.12
    s = " ".join(f"{v:.2f}" for v in vals)
    print(f"Sq L={L:3d}: [{s}]")
assert curves[200][1] < curves[50][1]
assert curves[200][3] > curves[50][3]

# 2. 三角格等边三角形位渗流 Cardy 线性公式 f(x)=x
N_tri = 60
pts = [(i, j) for i in range(N_tri + 1)
       for j in range(N_tri + 1 - i)]
cid = {pt: k for k, pt in enumerate(pts)}
nv = len(pts)
eu_l, ev_l = [], []
for (i, j), u in cid.items():
    for di, dj in ((1, 0), (0, 1), (-1, 1)):
        nb = (i + di, j + dj)
        if nb in cid:
            eu_l.append(u)
            ev_l.append(cid[nb])
eu_t = np.array(eu_l, dtype=np.int32)
ev_t = np.array(ev_l, dtype=np.int32)
ab = np.array([cid[(i, 0)] for i in range(1, N_tri + 1)])
xs = [0.2, 0.4, 0.5, 0.6, 0.8]
cds = [np.array([cid[(0, j)]
       for j in range(N_tri - round(x * N_tri) + 1,
                      N_tri + 1)]) for x in xs]
hits_c = np.zeros(len(xs), dtype=int)
tr_c = 600
for _ in range(tr_c):
    ov = rng.random(nv) < 0.5
    em = ov[eu_t] & ov[ev_t]
    ones = np.ones(int(em.sum()), dtype=np.int8)
    adj = coo_matrix((ones, (eu_t[em], ev_t[em])),
                     shape=(nv, nv))
    _, lab = connected_components(adj, directed=False)
    abo = lab[ab[ov[ab]]]
    for k, cd in enumerate(cds):
        cdo = lab[cd[ov[cd]]]
        if len(abo) and len(cdo) and np.any(np.isin(abo, cdo)):
            hits_c[k] += 1
errs = []
for x, h in zip(xs, hits_c):
    p_hat = h / tr_c
    errs.append(abs(p_hat - x))
    print(f"Cardy x={x:.1f}: p_hat={p_hat:.3f}")
assert max(errs) < 0.05

# 3. 临界点 p=0.5 团簇尺寸分布验证幂律指数 tau=187/91
L_c = 250
N_c = L_c * L_c
ic = np.arange(N_c).reshape(L_c, L_c)
eu_c = np.concatenate([ic.ravel(), ic.ravel()])
ev_c = np.concatenate([np.roll(ic, -1, 1).ravel(),
                       np.roll(ic, -1, 0).ravel()])
all_sz = []
for _ in range(25):
    mc = rng.random(len(eu_c)) < 0.5
    ones = np.ones(int(mc.sum()), dtype=np.int8)
    adj = coo_matrix((ones, (eu_c[mc], ev_c[mc])),
                     shape=(N_c, N_c))
    _, lab = connected_components(adj, directed=False)
    _, cnt = np.unique(lab, return_counts=True)
    all_sz.append(np.delete(cnt, np.argmax(cnt)))
sizes = np.concatenate(all_sz)
sg = np.array([16, 32, 64, 128, 256, 512])
ccdf = np.array([np.mean(sizes >= s) for s in sg])
slope, _ = np.polyfit(np.log(sg), np.log(ccdf), 1)
tau_est = 1.0 - slope
tau_th = 187.0 / 91.0
assert abs(tau_est - tau_th) < 0.08
print(f"Crit tau: est={tau_est:.3f} (prediction={tau_th:.3f})")
```

**实际运行输出与解读**：

```text
Sq L= 50: [0.04 0.20 0.57 0.85 0.97]
Sq L=100: [0.00 0.05 0.53 0.95 1.00]
Sq L=200: [0.00 0.02 0.52 0.98 1.00]
Cardy x=0.2: p_hat=0.188
Cardy x=0.4: p_hat=0.387
Cardy x=0.5: p_hat=0.473
Cardy x=0.6: p_hat=0.568
Cardy x=0.8: p_hat=0.753
Crit tau: est=2.084 (prediction=2.055)
```

实验结果从三个侧面清晰印证了本章理论：(1) 在 $p=0.50$ 处三条曲线始终钉扎于自对偶值 $1/2$ 附近，而在偏离临界点仅 $\pm 0.02$ 的 $p=0.48, 0.52$ 处，随格距从 $L=50$ 增至 $L=200$，穿越概率迅速由 $0.20, 0.85$ 锐化至 $0.02, 0.98$，直观呈现定理 12.7 与定理 12.10 的锋利跃迁；(2) 三角格等边三角形的五个测试点全部落在 $f(x)=x$ 误差 $0.05$ 之内，印证了 Smirnov 共形不变性公式 (12.14)；(3) 临界方格的团簇尺寸互补累积分布拟合得 $\widehat{\tau} = 2.084$，紧密贴合二维普适理论值 $\tau = 187/91 \approx 2.055$。

> [!NOTE] 多维视角与跨卷贯通：渗流、格点统计力学、共形几何与离散分析的枢纽
> 渗流与随机簇理论在整套十卷本体系中承前启后、横向联通四个分支：
>
> 1. **统计物理与场论接口**：经由命题 12.15 的 Edwards–Sokal 耦合，本章将卷八第 11–12 章中的 Gibbs/DLR 测度、Ising/Potts 自发磁化与相变阶数转化为纯粹的随机连通几何问题；六顶点传递矩阵与 Bethe 拟设回调卷八第 3 章量子可积系统，而临界标度极限的共形对称性呼应卷八第 15 章二维共形场论。
> 2. **随机几何与连续标度极限接口**：Smirnov 定理及探索界面收敛直接开启本卷第 13 章的 Schramm–Loewner 演化（$\mathrm{SLE}_6$ 与 Ising 的 $\mathrm{SLE}_3 / \mathrm{SLE}_{16/3}$）、高斯自由场与 Liouville 量子引力；同时 $p\to0^+$、$q/p\to 0^+$ 的均匀生成树极限与第 10 章行列式点过程直接接轨，而树上临界行为与 Swendsen–Wang 混合时间回调第 8 章分枝过程与 Markov 链。
> 3. **组合与离散分析接口**：Margulis–Russo 微分公式、BKKKL 影响力界与 OSSS 决策树不等式是卷九第 4–5 章概率方法、随机图锋利阈值与布尔函数 Fourier 分析的核心工具，将在噪声敏感性分析中持续发挥作用。

## 本章习题

1. **12.1** **[基础]**  **Peierls 计数界定二维临界点**：利用自回避路径计数与对偶格 $({\mathbb{Z}}^2)^*$ 上的 Peierls 闭回路论证，严格证明二维方格键渗流的临界概率满足 $\frac{1}{3} \le p_c({\mathbb{Z}}^2) \le \frac{2}{3}$。（提示：上界证明中需考虑包围大盒 $\Lambda_M$ 的对偶开放回路并结合 $E(\Lambda_M)$ 内全开事件的独立性，以确保对任意 $p > 2/3$ 均有 $\theta(p) > 0$。）
2. **12.2** **[基础]**  **自对偶近正方形的精确穿越概率**：对任意整数 $n\ge 1$，考虑方格矩形 $R_n \coloneqq [0,n]\times[0,n-1]\cap{\mathbb{Z}}^2$ 及其左右穿越事件 $H_n$。写出删去左右边界竖边后的有效边集及其对偶边集，证明对偶图经旋转 $\pi/2$ 后与原图同构且 $H_n$ 与对偶上下穿越 $V_n^*$ 互斥穷尽，从而导出 ${\mathbb{P}}_{1/2}(H_n) = \frac{1}{2}$；并简述若改用正方形 $[0,n]^2$ 为何精确等式不再成立。
3. **12.3** **[进阶]**  **Harris–FKG 不等式的完整归纳证明**：先对仅依赖有限条边 $e_1,\dots,e_n$ 的有界递增函数 $f,g:\{0,1\}^n\to{\mathbb{R}}$，对边数 $n$ 施数学归纳法证明 $\mathbb{E}_p[fg]\ge\mathbb{E}_p[f]\mathbb{E}_p[g]$（须显式验证条件期望 $\mathbb{E}_p[f\mid\omega_1,\dots,\omega_{n-1}]$ 保持递增性）；再利用 Lévy 鞅收敛定理推广至无穷边集 $E({\mathbb{Z}}^d)$，并推证两个递减事件同样正关联。
4. **12.4** **[进阶]**  **二维无穷团簇唯一性的 Burton–Keane 证明**：在 ${\mathbb{Z}}^2$ 上完整补齐定理 12.8 中排除 $N_\infty = \infty$ 的两步细节：(1) 假定 ${\mathbb{P}}_p(N_\infty = \infty) = 1$（$p\in(0,1)$），显式构造盒 $\Lambda_m$ 内的重连事件，证明三分叉概率 ${\mathbb{P}}_p(T_0) > 0$；(2) 对任意大盒 $\Lambda_n$（$n\ge 2$），严格证明破圈加剪叶所得森林中每个 $\Lambda_{n-1}$ 内的三分叉点度数不小于 $3$ 且所有叶顶点位于 $\partial\Lambda_n$，进而由森林度数恒等式推出 $|T\cap\Lambda_{n-1}| \le |\partial\Lambda_n|$ 并导出矛盾。
5. **12.5** **[挑战]**  **锋利相变差分不等式与一般传递图磁化率界**：沿用 (12.8) 的记号 $\varphi_p(S)$ 与随机集 $\mathcal{S} = \{z\in\Lambda_n : z\not\leftrightarrow\partial\Lambda_n\text{ 于 }\Lambda_n\text{ 内}\}$。(1) 由 Margulis–Russo 公式与条件独立性完整推导差分不等式

$$
\frac{\mathrm{d}}{\mathrm{d} p}{\mathbb{P}}_p(0\leftrightarrow\partial\Lambda_n)
    \ge \frac{1}{p(1-p)}\Bigl(\inf_{0\in S\subseteq\Lambda_n\setminus\partial\Lambda_n}\varphi_p(S)\Bigr)\,
    {\mathbb{P}}_p(0\not\leftrightarrow\partial\Lambda_n),
$$

  并积分推出对一切 $p > \tilde{p}_c$ 有 $\theta(p) \ge \frac{p-\tilde{p}_c}{p(1-\tilde{p}_c)}$；(2) 若存在含原点的有限集 $S$ 满足 $\varphi_p(S) < 1$，证明对任意 $n\ge 1$ 成立直接磁化率界 $\sum_{y\in\Lambda_n}{\mathbb{P}}_p(0\xleftrightarrow{\Lambda_n} y) \le \frac{|S|}{1-\varphi_p(S)}$，从而不依赖边界体积多项式增长即得 $\chi(p) < \infty$。
6. **12.6** **[编程]**  **Swendsen–Wang 耦合模拟二维随机簇相变阶数**：编写自包含 Python 程序，在 $40\times 40$ 周期方格上实现命题 12.15 的 Swendsen–Wang 团簇采样算法，分别对 $q = 2, 3, 5$ 以及强一级相变参照 $q = 10$ 在临界点 $p_c(q) = \frac{\sqrt{q}}{1+\sqrt{q}}$ 及其两侧 $p_c(q)\pm 0.03$ 处计算 Potts 序参量 $m = \frac{q\max_c n_c / N - 1}{q-1}$；在 $p_c(q)$ 处分别从完全有序与完全无序初态出发比较有限步平均值的差距，对比 $1\le q\le 4$ 连续相变与 $q > 4$ 一级相变滞后效应，并结合关联长度解释 $q=5$ 的有限尺度表现。
