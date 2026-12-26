# 第 7 章 完整大偏差理论：Sanov、Gärtner–Ellis 与 Freidlin–Wentzell 原理

> [!TIP] 用速率函数统一刻画经验测度与小噪声随机过程的指数罕见事件
> 第 1 章已通过 Cramér 定理刻画了独立同分布标量样本均值偏离期望达 $O(1)$ 的指数衰减率。然而在现代概率论、统计力学与随机动力系统中，罕见事件往往发生在更丰富的无穷维或相依结构之上：随机变量列可能存在强相依性（如 Markov 链或相互作用粒子系统）；观测对象可能是整个样本的经验分布 $L_n = \frac{1}{n}\sum_{i=1}^n \delta_{X_i}$ 而非单一均值；或连续时间小噪声扩散在势阱间发生指数罕见的亚稳态跃迁。
>
> 大偏差理论通过三层递进架构将这些现象统一于同一套变分原理：
>
> 1. **抽象框架与通用变换**：在 Polish 空间上定义良速率函数、全/弱大偏差原理（LDP）与指数紧性，借收缩原理、Dawson–Gärtner 投射极限与 Varadhan 积分引理实现速率函数的跨空间推送与 Laplace 渐近求值；
> 2. **第一、二层级大偏差**：以本性光滑性为枢纽证明处理一般相依序列的 Gärtner–Ellis 定理，并建立测度层面的 Sanov 相对熵定理、Gibbs 条件极限定理（最大熵原理）与 Donsker–Varadhan Markov 链占据测度大偏差；
> 3. **路径空间与小噪声扩散**：从 Schilder 布朗路径大偏差出发，导出 Freidlin–Wentzell 作用量泛函、准势函数、无时间参数的几何最小作用量表征以及 Eyring–Kramers 亚稳态逃逸时间定律。

## 7.1 抽象 LDP、收缩原理与 Varadhan 引理

设 $\mathcal{X}$ 为可分完备度量空间，即**Polish 空间**（Polish space），配 Borel $\sigma$-代数 $\mathcal{B}(\mathcal{X})$。记集合 $A\subseteq\mathcal{X}$ 的内部为 $A^\circ$、闭包为 $\overline{A}$。

> [!NOTE] 定义 7.1（速率函数、大偏差原理与指数紧性）
> 设 $\{\mu_n\}_{n\ge 1}$ 为 $(\mathcal{X}, \mathcal{B}(\mathcal{X}))$ 上的概率测度列，正实数列 $a_n \to +\infty$ 称为**速度**（speed；连续参数情形常记 $a_\varepsilon = \varepsilon^{-1}\to +\infty$）。
>
> 1. 函数 $I : \mathcal{X} \to [0, +\infty]$ 称为**速率函数**（rate function），若 $I$ 下半连续，即对任意 $\alpha \in [0, +\infty)$，子水平集 $\Psi_I(\alpha) \coloneqq \{x \in \mathcal{X} : I(x) \le \alpha\}$ 均为闭集。若所有 $\Psi_I(\alpha)$ 均为紧集，则称 $I$ 为**良速率函数**（good rate function）。
> 2. 若对一切闭集 $F \subseteq \mathcal{X}$ 与一切开集 $G \subseteq \mathcal{X}$ 分别成立
>
> $$
> \begin{align*}
> \limsup_{n\to\infty} \frac{1}{a_n}\ln \mu_n(F) &\le -\inf_{x \in F} I(x), \tag{7.1} \\
>     \liminf_{n\to\infty} \frac{1}{a_n}\ln \mu_n(G) &\ge -\inf_{x \in G} I(x) \tag{7.2}
> \end{align*}
> $$
>
>   （约定 $\inf_\emptyset I = +\infty$），则称 $\{\mu_n\}$ 以速度 $a_n$ 满足速率函数为 $I$ 的**大偏差原理**（large deviation principle，简称 LDP）。若上界 (7.1) 仅对所有*紧集* $K \subseteq \mathcal{X}$ 成立，则称其满足**弱大偏差原理**（weak LDP）。
> 3. 若对任意 $M \in (0, +\infty)$，存在紧集 $K_M \subseteq \mathcal{X}$ 使
>
> $$
> \limsup_{n\to\infty} \frac{1}{a_n}\ln \mu_n(K_M^c) \le -M, \tag{7.3}
> $$
>
>   则称 $\{\mu_n\}$ 以速度 $a_n$ 是**指数紧的**（exponentially tight）。

在 Polish 空间中，速率函数不仅由测度列唯一决定，而且指数紧性是连接弱 LDP 与良速率函数全 LDP 的充要桥梁。

> [!IMPORTANT] 命题 7.2（唯一性、下半连续正则化与弱 LDP 升级）
> 设 $\mathcal{X}$ 为 Polish 空间，$\{\mu_n\}$ 为其上的概率测度列，速度为 $a_n \to +\infty$。
>
> 1. **正则化与唯一性**：若某任意函数 $J : \mathcal{X}\to[0,\infty]$ 满足 (7.1)–(7.2)（或弱 LDP），则其下半连续正则化 $J_{\mathrm{lsc}}(x) \coloneqq \sup\{\inf_O J : x \in O,\; O \text{ 开}\}$ 亦满足同一界。特别地，在 Polish（更一般，正则 Hausdorff）空间上，全 LDP 的速率函数必唯一；若 $\mathcal{X}$ 局部紧（或测度列指数紧），则弱 LDP 的速率函数亦唯一。
> 2. **弱 LDP 加指数紧性推全 LDP**：若 $\{\mu_n\}$ 满足速率函数为 $I$ 的弱 LDP 且指数紧，则 $I$ 必为良速率函数，且 $\{\mu_n\}$ 满足速率函数为 $I$ 的全 LDP。

**证明.** (1) 对任意开集 $O$ 显然 $\inf_O J_{\mathrm{lsc}} = \inf_O J$，且对一切 $x\in\mathcal{X}$ 有 $J_{\mathrm{lsc}}(x)\le J(x)$，故开集下界与闭集（或紧集）上界均得以保持。对全 LDP 速率函数唯一性，设 $I_1, I_2$ 均为速率函数，任取 $x\in\mathcal{X}$ 与开球列 $\{B_{1/k}(x)\}$。由开闭夹逼

$$
-\inf_{B_{1/k}(x)} I_1
  \le \liminf \frac{1}{a_n}\ln\mu_n\bigl(B_{1/k}(x)\bigr)
  \le \limsup \frac{1}{a_n}\ln\mu_n\bigl(\overline{B_{1/k}(x)}\bigr)
  \le -\inf_{\overline{B_{1/k}(x)}} I_2,
$$

令 $k\to\infty$ 并利用 $I_2$ 的下半连续性（对任意 $\alpha < I_2(x)$，存在 $k$ 使 $\overline{B_{1/k}(x)} \subseteq \{I_2 > \alpha\}$）即得 $I_2(x) \le I_1(x)$，对称立得 $I_1 \equiv I_2$。若 $\mathcal{X}$ 局部紧，对充分大的 $k$ 闭球 $\overline{B_{1/k}(x)}$ 紧，上述论证对弱 LDP 原样成立；若满足指数紧性，则先由 (2) 升级为全 LDP 再得唯一性。

(2) 任取闭集 $F \subseteq \mathcal{X}$ 与 $M > 0$，由指数紧性取紧集 $K_M$ 满足 (7.3)。此时 $F \cap K_M$ 为紧集，且 $\mu_n(F) \le \mu_n(F \cap K_M) + \mu_n(K_M^c)$。利用基本指数极大法则 $\limsup \frac{1}{a_n}\ln(u_n + v_n) = \max\bigl(\limsup \frac{1}{a_n}\ln u_n,\; \limsup \frac{1}{a_n}\ln v_n\bigr)$ 以及弱 LDP 紧集上界：

$$
\limsup_{n\to\infty}\frac{1}{a_n}\ln\mu_n(F)
  \le \max\!\left(-\inf_{F \cap K_M} I,\; -M\right)
  \le \max\!\left(-\inf_F I,\; -M\right).
$$

令 $M \to +\infty$ 即得闭集上界 (7.1)。为证 $I$ 为良速率函数，对任意 $\alpha \in [0,\infty)$ 取 $M = \alpha + 1$ 与对应紧集 $K_M$。由于 $K_M^c$ 为开集，由开集下界与指数紧性得

$$
-\inf_{x \in K_M^c} I(x)
  \le \liminf_{n\to\infty} \frac{1}{a_n}\ln \mu_n(K_M^c)
  \le -(\alpha + 1),
$$

故对一切 $x \notin K_M$ 均有 $I(x) \ge \alpha + 1 > \alpha$，从而闭集 $\Psi_I(\alpha) \subseteq K_M$ 必为紧集。 $\blacksquare$

#### 例 7.3（指数紧性缺失导致弱 LDP 成立而全 LDP 失效）

在 $\mathcal{X} = {\mathbb{R}}$ 上构造测度列 $\mu_n \coloneqq (1 - e^{-n})\delta_0 + e^{-n}\delta_n$，取速度 $a_n = n$。考察良速率函数 $I(0) = 0$、$I(x) = +\infty$（$x \neq 0$）。对任意开集 $G \subseteq {\mathbb{R}}$：若 $0 \in G$，则 $\mu_n(G) \ge 1 - e^{-n} \to 1$，故 $\liminf \frac{1}{n}\ln\mu_n(G) = 0 = -\inf_G I$；若 $0 \notin G$，则 $-\inf_G I = -\infty$，下界自动成立。对任意紧集 $K \subseteq {\mathbb{R}}$：若 $0 \in K$，上界右端为 $0$ 自动成立；若 $0 \notin K$，因 $K$ 有界，当 $n > \sup K$ 时 $\mu_n(K) = 0$，故 $\limsup \frac{1}{n}\ln\mu_n(K) = -\infty = -\inf_K I$。因此 $\{\mu_n\}$ 满足速率函数为 $I$ 的**弱 LDP**。但取闭集 $F = [1, +\infty)$，恒有 $\mu_n(F) = e^{-n}$，导致 $\lim \frac{1}{n}\ln\mu_n(F) = -1 > -\infty = -\inf_F I$，全 LDP 失效。根源恰在于指数紧性被破坏：对任意紧集 $K \subset {\mathbb{R}}$，充分大的 $n$ 落入 $K^c$，使 $\limsup \frac{1}{n}\ln\mu_n(K^c) \ge -1$ 无法随 $K$ 扩大趋于 $-\infty$。

在大偏差理论中，绝大多数复杂空间上的 LDP 并非从零证明，而是通过连续映射推送、指数等价逼近与投射极限自基本模型导出。

> [!IMPORTANT] 定理 7.4（收缩原理、指数等价与 Dawson–Gärtner 投射极限）
> 1. **收缩原理**（contraction principle）：设 $\mathcal{X}, \mathcal{Y}$ 为 Hausdorff 拓扑空间，$f : \mathcal{X} \to \mathcal{Y}$ 连续。若 $\{\mu_n\}$ 在 $\mathcal{X}$ 上以速度 $a_n$ 满足良速率函数为 $I$ 的 LDP，则推送测度列 $\{\mu_n \circ f^{-1}\}$ 在 $\mathcal{Y}$ 上以同一速度满足良速率函数为
>
> $$
> J(y) \coloneqq \inf\bigl\{I(x) : x \in \mathcal{X},\; f(x) = y\bigr\} \tag{7.4}
> $$
>
>   的 LDP。
> 2. **指数等价**（exponential equivalence）：设定义于同一概率空间上的随机元列 $Y_n, \widetilde{Y}_n$ 取值于度量空间 $(\mathcal{X}, d)$，且对一切 $\delta > 0$ 满足
>
> $$
> \limsup_{n\to\infty} \frac{1}{a_n}\ln {\mathbb{P}}\bigl(d(Y_n, \widetilde{Y}_n) > \delta\bigr) = -\infty. \tag{7.5}
> $$
>
>   若 $\{Y_n\}$ 满足良速率函数为 $I$ 的 LDP，则 $\{\widetilde{Y}_n\}$ 亦满足同一良速率函数 $I$ 的 LDP。
> 3. **Dawson–Gärtner 投射极限**：设 $(J, \le)$ 为有向指标集，$\{(\mathcal{X}_j, p_{ij})\}$ 为 Hausdorff 空间的投射系，其投射极限为 $\mathcal{X} = \varprojlim \mathcal{X}_j$（配由典范投射 $p_j : \mathcal{X}\to\mathcal{X}_j$ 诱导的初拓扑）。若对每个 $j\in J$，推送列 $\{\mu_n \circ p_j^{-1}\}$ 均以速度 $a_n$ 满足良速率函数为 $I_j$ 的 LDP，则 $\{\mu_n\}$ 在 $\mathcal{X}$ 上以速度 $a_n$ 满足良速率函数为
>
> $$
> I(x) \coloneqq \sup_{j \in J} I_j\bigl(p_j(x)\bigr)
> $$
>
>   的 LDP。

**证明.** **(1) 收缩原理**：先证 $J$ 为良速率函数。因 $I$ 良且 $\mathcal{Y}$ Hausdorff，对任意 $y \in \mathcal{Y}$ 且 $J(y) < \infty$，集合列 $K_k \coloneqq \Psi_I(J(y)+1/k)\cap f^{-1}(\{y\})$ 构成紧集 $\Psi_I(J(y)+1)$ 中的非空递减闭子集列；由紧集有限交性质知 $\bigcap_{k=1}^\infty K_k \neq \emptyset$，任取 $x_0 \in \bigcap_{k=1}^\infty K_k$ 即满足 $f(x_0) = y$ 且 $I(x_0) \le J(y)$，故 (7.4) 中的下确界必可达。于是对任意 $\alpha \in [0,\infty)$ 有 $\Psi_J(\alpha) = f(\Psi_I(\alpha))$，紧集的连续像必紧（在 Hausdorff 空间中亦闭），故 $J$ 为良速率函数。

对任意闭集 $F\subseteq\mathcal{Y}$，$f^{-1}(F)$ 为 $\mathcal{X}$ 中闭集，故

$$
\limsup \frac{1}{a_n}\ln \mu_n\bigl(f^{-1}(F)\bigr)
  \le -\inf_{x \in f^{-1}(F)} I(x) = -\inf_{y \in F} J(y).
$$

对任意开集 $G\subseteq\mathcal{Y}$，$f^{-1}(G)$ 为开集，同理得 $\liminf \frac{1}{a_n}\ln\mu_n(f^{-1}(G)) \ge -\inf_{x\in f^{-1}(G)} I(x) = -\inf_{y\in G} J(y)$。

**(2) 指数等价**：对任意闭集 $F\subseteq\mathcal{X}$ 与 $\delta > 0$，记闭 $\delta$-邻域 $F^\delta \coloneqq \{x : \operatorname{dist}(x, F) \le \delta\}$。由 ${\mathbb{P}}(\widetilde{Y}_n \in F) \le {\mathbb{P}}(Y_n \in F^\delta) + {\mathbb{P}}(d(Y_n,\widetilde{Y}_n) > \delta)$ 及 (7.5) 立得

$$
\limsup \frac{1}{a_n}\ln {\mathbb{P}}(\widetilde{Y}_n \in F)
  \le \limsup \frac{1}{a_n}\ln {\mathbb{P}}(Y_n \in F^\delta)
  \le -\inf_{x \in F^\delta} I(x).
$$

因 $I$ 为良速率函数，对任意 $\alpha < \inf_F I$，紧集 $\Psi_I(\alpha)$ 与闭集 $F$ 不交，故 $\operatorname{dist}(\Psi_I(\alpha), F) > 0$；取更小的 $\delta > 0$ 便有 $F^\delta \cap \Psi_I(\alpha) = \emptyset$，从而 $\inf_{F^\delta} I \ge \alpha$。令 $\alpha \uparrow \inf_F I$ 即证闭集上界。对开集 $G$ 与任意 $x\in G$，取 $\delta>0$ 使 $B_{2\delta}(x)\subseteq G$；因 ${\mathbb{P}}(Y_n\in B_\delta(x)) \le {\mathbb{P}}(\widetilde{Y}_n\in G) + {\mathbb{P}}(d(Y_n,\widetilde{Y}_n)>\delta)$，结合 (7.5) 立得 $\liminf \frac{1}{a_n}\ln{\mathbb{P}}(\widetilde{Y}_n\in G) \ge -I(x)$，对 $x\in G$ 取上确界即证下界。

**(3) 投射极限（证明要点）**：由收缩原理，$I_j$ 满足投射相容性；对任意 $\alpha\ge 0$，子水平集 $\Psi_I(\alpha) = \bigcap_{j\in J} p_j^{-1}(\Psi_{I_j}(\alpha))$ 作为紧空间之积 $\prod_j \Psi_{I_j}(\alpha)$ 中的闭子集，由 Tychonoff 定理为紧集，故 $I$ 为良速率函数。开集下界直接由初拓扑基元 $p_j^{-1}(G_j)$ 上的下界导出；对紧集 $K$ 先以有限开柱集覆盖证得弱 LDP 上界，再对闭集 $F$ 利用 $p_j(F)$ 逼近并由 $\Psi_I(\alpha)$ 的紧性完成全闭集上界。 $\blacksquare$

Varadhan 引理将经典 Laplace 渐近积分推广至无穷维概率空间，是联系大偏差原理与统计物理自由能的核心枢纽。

> [!IMPORTANT] 定理 7.5（Varadhan 拉普拉斯积分引理与 Bryc 逆定理）
> 设 $\mathcal{X}$ 为 Polish 空间，$\{\mu_n\}$ 为概率测度列，速度 $a_n \to +\infty$。
>
> 1. **Varadhan 积分引理**：设 $\{\mu_n\}$ 满足良速率函数为 $I$ 的 LDP，连续函数 $f : \mathcal{X} \to {\mathbb{R}}$ 满足指数矩条件：存在 $\gamma > 1$ 使
>
> $$
> \limsup_{n\to\infty} \frac{1}{a_n}\ln \int_{\mathcal{X}} e^{\gamma a_n f(x)}\,\mathrm{d}\mu_n(x) < +\infty \tag{7.6}
> $$
>
>   （特别地，一切上有界连续函数 $f$ 自动满足 (7.6)）。则
>
> $$
> \lim_{n\to\infty} \frac{1}{a_n}\ln \int_{\mathcal{X}} e^{a_n f(x)}\,\mathrm{d}\mu_n(x)
>     = \sup_{x \in \mathcal{X}} \bigl(f(x) - I(x)\bigr). \tag{7.7}
> $$
> 2. **Bryc 逆定理**：反之，若 $\{\mu_n\}$ 指数紧，且对一切有界连续函数 $f \in C_b(\mathcal{X})$ 均存在有限极限
>
> $$
> \Lambda_f \coloneqq \lim_{n\to\infty} \frac{1}{a_n}\ln \int_{\mathcal{X}} e^{a_n f(x)}\,\mathrm{d}\mu_n(x),
> $$
>
>   则 $\{\mu_n\}$ 满足 LDP，且其良速率函数由 Legendre 型变分式给出：
>
> $$
> I(x) = \sup_{f \in C_b(\mathcal{X})} \bigl(f(x) - \Lambda_f\bigr).
> $$

**证明.** **(1) Varadhan 引理的完整证明**：先证下界。任取 $x_0 \in \mathcal{X}$ 与 $\delta > 0$，由 $f$ 连续性取开邻域 $G \ni x_0$ 使 $G$ 上恒有 $f(x) > f(x_0) - \delta$。则

$$
\int_{\mathcal{X}} e^{a_n f}\,\mathrm{d}\mu_n
  \ge \int_G e^{a_n (f(x_0) - \delta)}\,\mathrm{d}\mu_n
  = e^{a_n(f(x_0)-\delta)}\mu_n(G).
$$

取 $\frac{1}{a_n}\ln$ 并应用 LDP 下界 (7.2) 得 $\liminf \frac{1}{a_n}\ln \int e^{a_n f}\,\mathrm{d}\mu_n \ge f(x_0) - \delta - I(x_0)$。令 $\delta \downarrow 0$ 并对 $x_0 \in \mathcal{X}$ 取上确界即证下界。

再证上界。先设 $f$ 有上界 $M \coloneqq \sup_{\mathcal{X}} f < \infty$。任取 $\alpha > 0$ 与 $\delta > 0$。因 $\Psi_I(\alpha)$ 紧，对每个 $y \in \Psi_I(\alpha)$，由 $f$ 连续及 $I$ 下半连续，存在开邻域 $U_y \ni y$ 使对一切 $x \in \overline{U_y}$ 同时有 $f(x) \le f(y) + \delta$ 与 $I(x) \ge I(y) - \delta$。从 $\{U_y\}$ 中抽取有限子覆盖 $U_{y_1},\dots,U_{y_N}$ 覆盖 $\Psi_I(\alpha)$，令闭集 $F_0 \coloneqq \bigl(\bigcup_{j=1}^N U_{y_j}\bigr)^c$，则 $\inf_{F_0} I \ge \alpha$。将积分按 $\overline{U_{y_1}},\dots,\overline{U_{y_N}}$ 与 $F_0$ 分解，利用指数极大法则与闭集上界 (7.1)：

$$
\begin{aligned}
\limsup_{n\to\infty}\frac{1}{a_n}\ln\int_{\mathcal{X}} e^{a_n f}\,\mathrm{d}\mu_n
  &\le \max\!\Bigl\{\max_{1\le j\le N}\bigl(f(y_j)+\delta - (I(y_j)-\delta)\bigr),\; M - \alpha\Bigr\} \\
  &\le \max\!\Bigl\{\sup_{x\in\mathcal{X}}\bigl(f(x) - I(x)\bigr) + 2\delta,\; M - \alpha\Bigr\}.
\end{aligned}
$$

先后令 $\alpha \to +\infty$ 与 $\delta \downarrow 0$，即得上有界情形的上界。

对一般满足 (7.6) 的 $f$，记截断函数 $f_L \coloneqq f \wedge L$（$L > 0$），并记 (7.6) 左端上极限为 $C < \infty$。在集合 $\{f > L\}$ 上应用 Hölder 不等式（或直接利用 $e^{a_n f} \le e^{-(\gamma - 1)a_n L} e^{\gamma a_n f}$）：

$$
\int_{\{f > L\}} e^{a_n f}\,\mathrm{d}\mu_n
  \le e^{-(\gamma - 1)a_n L}\int_{\mathcal{X}} e^{\gamma a_n f}\,\mathrm{d}\mu_n,
$$

故截断尾部满足 $\limsup \frac{1}{a_n}\ln \int_{\{f>L\}} e^{a_n f}\,\mathrm{d}\mu_n \le C - (\gamma - 1)L$。另一方面对有界连续函数 $f_L$ 已证上界 $\le \sup(f_L - I) \le \sup(f - I)$。合并后令 $L \to +\infty$ 即证 (7.7)。

**(2) Bryc 逆定理（证明要点）**：由 $I$ 为一族连续函数 $x \mapsto f(x) - \Lambda_f$ 的上确界知其下半连续，且 $f \equiv 0$ 给出 $I \ge 0$。对紧集 $K$，任取 $\alpha < \inf_K I$，对每点 $y \in K$ 取 $f_y \in C_b(\mathcal{X})$ 使 $f_y(y) - \Lambda_{f_y} > \alpha$，由连续性取开覆盖 $U_y \coloneqq \{z : f_y(z) - \Lambda_{f_y} > \alpha\}$ 的有限子覆盖 $\{U_{y_j}\}_{j=1}^N$，结合 Markov 不等式 $\mu_n(K) \le \sum_j e^{-a_n(\alpha + \Lambda_{f_{y_j}})}\int e^{a_n f_{y_j}}\,\mathrm{d}\mu_n$ 导出紧集上界；对开集 $G \ni x$ 构造满足 $h_M \le 0$、$h_M(x) = 0$ 且 $h_M|_{G^c} \equiv -M$ 的连续截断函数 $h_M \in C_b(\mathcal{X})$，令 $M\to\infty$ 即得开集下界，最终结合指数紧性由命题 7.2(2) 升为全 LDP。 $\blacksquare$

## 7.2 Gärtner–Ellis 定理与 Sanov 经验测度定理

当随机向量列 $Z_n \in {\mathbb{R}}^d$ 并非独立同分布和（例如 Markov 链泛函、时间序列或相互作用系统）时，标度对数矩母函数替代了单变量对数矩母函数。

> [!NOTE] 定义 7.6（标度对数矩母函数、本性光滑性与暴露点）
> 设 $\{Z_n\}$ 为取值于 ${\mathbb{R}}^d$ 的随机向量列，速度 $a_n \to +\infty$。假设对一切 $\lambda \in {\mathbb{R}}^d$，极限
>
> $$
> \Lambda(\lambda) \coloneqq \lim_{n\to\infty} \frac{1}{a_n}\ln \mathbb{E}\bigl[e^{a_n \langle \lambda, Z_n \rangle}\bigr] \in [-\infty, +\infty] \tag{7.8}
> $$
>
> 存在（作为广义实数），记有效定义域 $\mathcal{D}_\Lambda \coloneqq \{\lambda \in {\mathbb{R}}^d : \Lambda(\lambda) < +\infty\}$，记其 Fenchel–Legendre 凸共轭为
>
> $$
> \Lambda^*(x) \coloneqq \sup_{\lambda \in {\mathbb{R}}^d} \bigl(\langle \lambda, x \rangle - \Lambda(\lambda)\bigr), \qquad x \in {\mathbb{R}}^d.
> $$
>
>
> 1. 称凸函数 $\Lambda$ 为**本性光滑的**（essentially smooth），若：(i) 内部 $\mathcal{D}_\Lambda^\circ \neq \emptyset$；(ii) $\Lambda$ 在 $\mathcal{D}_\Lambda^\circ$ 上处处可微；(iii) **陡峭性**（steepness）：对任意满足 $\lambda_k \in \mathcal{D}_\Lambda^\circ$ 且 $\lambda_k \to \lambda \in \partial \mathcal{D}_\Lambda$ 的点列，恒有 $\|\nabla \Lambda(\lambda_k)\|_2 \to +\infty$。
> 2. 称点 $x \in {\mathbb{R}}^d$ 为 $\Lambda^*$ 的**暴露点**（exposed point），若存在**暴露超平面** $\eta \in {\mathbb{R}}^d$ 使对一切 $y \neq x$ 严格成立
>
> $$
> \langle \eta, x \rangle - \Lambda^*(x) > \langle \eta, y \rangle - \Lambda^*(y).
> $$
>
>   记暴露超平面落于 $\mathcal{D}_\Lambda^\circ$ 内的全体暴露点集合为 $\mathcal{F}$。

由 Hölder 不等式，$\Lambda_n(\lambda) \coloneqq \ln\mathbb{E}[e^{a_n\langle\lambda, Z_n\rangle}]$ 为凸函数，在下述原点内点条件下，$a_n^{-1}\Lambda_n$ 的逐点极限 $\Lambda$ 不取 $-\infty$ 且为凸函数；$\Lambda^*$ 作为仿射函数族的上确界恒为下半连续凸函数，且因 $\Lambda(0) = 0$ 而非负。

> [!IMPORTANT] 定理 7.7（Gärtner–Ellis 定理）
> 设 $\{Z_n\}$ 的标度对数矩母函数 $\Lambda$ 由 (7.8) 存在，且原点落入有效定义域内部：$0 \in \mathcal{D}_\Lambda^\circ$。则：
>
> 1. **闭集上界**：$\Lambda^*$ 为良速率函数，且对一切闭集 $F \subseteq {\mathbb{R}}^d$ 成立
>
> $$
> \limsup_{n\to\infty} \frac{1}{a_n}\ln {\mathbb{P}}(Z_n \in F) \le -\inf_{x \in F} \Lambda^*(x).
> $$
> 2. **暴露点开集下界**：对一切开集 $G \subseteq {\mathbb{R}}^d$ 成立
>
> $$
> \liminf_{n\to\infty} \frac{1}{a_n}\ln {\mathbb{P}}(Z_n \in G) \ge -\inf_{x \in G \cap \mathcal{F}} \Lambda^*(x).
> $$
> 3. **全大偏差原理**：若 $\Lambda$ 还是本性光滑且下半连续的，则 $\{Z_n\}$ 在 ${\mathbb{R}}^d$ 上以速度 $a_n$ 满足良速率函数为 $\Lambda^*$ 的全 LDP。

**证明.** **(1) 闭集上界**：因 $0 \in \mathcal{D}_\Lambda^\circ$，存在 $r > 0$ 使闭球 $\overline{B_r(0)} \subset \mathcal{D}_\Lambda$，记 $C_r \coloneqq \max_{1\le i\le d}\max(\Lambda(r e_i), \Lambda(-r e_i)) < \infty$。对任意坐标 $i$ 与 $L > 0$，由 Markov 不等式：

$$
{\mathbb{P}}(|Z_{n,i}| > L)
  \le e^{-a_n r L}\bigl(\mathbb{E}[e^{a_n r Z_{n,i}}] + \mathbb{E}[e^{-a_n r Z_{n,i}}]\bigr),
$$

取对数除以 $a_n$ 得 $\limsup \frac{1}{a_n}\ln{\mathbb{P}}(\|Z_n\|_\infty > L) \le C_r - r L \to -\infty$（$L\to\infty$）。故 $\{Z_n\}$ 指数紧。再由 $r\|x\|_2 - \max_{\|\lambda\|_2=r}\Lambda(\lambda) \le \Lambda^*(x)$ 知子水平集 $\Psi_{\Lambda^*}(\alpha)$ 有界闭，即 $\Lambda^*$ 为良速率函数。

据命题 7.2(2)，只需对紧集 $K \subseteq {\mathbb{R}}^d$ 证明上界。任取 $\delta > 0$，令 $\ell_\delta \coloneqq \min(\inf_K \Lambda^* - \delta,\, \delta^{-1})$。对每点 $y \in K$，存在 $\lambda_y \in {\mathbb{R}}^d$ 使 $\langle\lambda_y, y\rangle - \Lambda(\lambda_y) > \ell_\delta$；取开球 $U_y \ni y$ 使对 $x \in U_y$ 成立 $|\langle\lambda_y, x - y\rangle| < \delta$。抽取有限覆盖 $U_{y_1},\dots,U_{y_N} \supseteq K$，对每块用指数 Markov 界：

$$
\begin{aligned}
{\mathbb{P}}(Z_n \in U_{y_j})
  &\le \mathbb{E}\Bigl[\exp\!\bigl(a_n\langle\lambda_{y_j}, Z_n\rangle - a_n(\langle\lambda_{y_j}, y_j\rangle - \delta)\bigr)\Bigr] \\
  &= \exp\!\bigl(-a_n(\langle\lambda_{y_j}, y_j\rangle - \delta) + \Lambda_n(\lambda_{y_j})\bigr).
\end{aligned}
$$

对 $j = 1,\dots,N$ 求和并取 $\limsup \frac{1}{a_n}\ln$，得

$$
\limsup \frac{1}{a_n}\ln {\mathbb{P}}(Z_n \in K)
  \le \max_{1\le j\le N}\bigl(\Lambda(\lambda_{y_j}) - \langle\lambda_{y_j}, y_j\rangle + \delta\bigr)
  \le -\ell_\delta + \delta.
$$

令 $\delta \downarrow 0$ 即证紧集上界，借指数紧性升级为全闭集上界。

**(2) 暴露点开集下界**：任取开集 $G$ 与 $x \in G \cap \mathcal{F}$，设 $\eta \in \mathcal{D}_\Lambda^\circ$ 为其暴露超平面。对充分大的 $n$ 均有 $\Lambda_n(\eta) < \infty$，定义指数倾斜测度

$$
\frac{\mathrm{d}\widetilde{\mu}_n}{\mathrm{d}\mu_n}(z) \coloneqq \exp\bigl(a_n\langle\eta, z\rangle - \Lambda_n(\eta)\bigr).
$$

直接计算知倾斜列 $\{\widetilde{\mu}_n\}$ 的标度对数矩母函数为 $\widetilde{\Lambda}(\lambda) = \Lambda(\lambda + \eta) - \Lambda(\eta)$，因 $\eta \in \mathcal{D}_\Lambda^\circ$ 故仍有 $0 \in \mathcal{D}_{\widetilde{\Lambda}}^\circ$，从而 (1) 对 $\{\widetilde{\mu}_n\}$ 适用，其良速率函数为

$$
\widetilde{\Lambda}^*(y) = \Lambda^*(y) - \langle\eta, y\rangle + \Lambda(\eta).
$$

由于有限凸函数 $\Lambda$ 在开集 $\mathcal{D}_\Lambda^\circ$ 上连续，由 Fenchel–Moreau 对偶在 $\eta \in \mathcal{D}_\Lambda^\circ$ 处有 $\Lambda(\eta) = \Lambda^{**}(\eta) = \sup_{y\in{\mathbb{R}}^d}(\langle\eta, y\rangle - \Lambda^*(y))$。因 $\widetilde{\Lambda}^*$ 具有紧子水平集，下确界 $\inf_y (\Lambda^*(y) - \langle\eta, y\rangle)$ 必可达；又由暴露点严格不等式，其唯一全局极小点为 $y = x$，故 $\widetilde{\Lambda}^*(x) = 0$ 且对一切 $y \neq x$ 严格有 $\widetilde{\Lambda}^*(y) > 0$。

取 $\delta > 0$ 使 $B_\delta(x) \subseteq G$。对闭集 $B_\delta(x)^c$ 应用 (1) 与 $\widetilde{\Lambda}^*$ 的紧子水平集性质，得 $\inf_{B_\delta(x)^c}\widetilde{\Lambda}^* > 0$，从而 $\limsup \frac{1}{a_n}\ln \widetilde{\mu}_n(B_\delta(x)^c) < 0$，即 $\widetilde{\mu}_n(B_\delta(x)) \to 1$。反代 Radon–Nikodym 导数：

$$
\begin{aligned}
\mu_n(G)
  &\ge \int_{B_\delta(x)} e^{-a_n\langle\eta, z\rangle + \Lambda_n(\eta)}\,\mathrm{d}\widetilde{\mu}_n(z) \\
  &\ge e^{-a_n(\langle\eta, x\rangle + \|\eta\|_2\delta) + \Lambda_n(\eta)}\,\widetilde{\mu}_n\bigl(B_\delta(x)\bigr).
\end{aligned}
$$

取 $\liminf \frac{1}{a_n}\ln$ 后令 $\delta \downarrow 0$，并利用 $\Lambda(\eta) = \langle\eta, x\rangle - \Lambda^*(x)$，即得 $\liminf \frac{1}{a_n}\ln\mu_n(G) \ge -\Lambda^*(x)$。对 $x\in G\cap\mathcal{F}$ 取上确界即证 (2)。

**(3) 本性光滑性闭合全 LDP**：只需证对任意开集 $G$ 有 $\inf_{G \cap \mathcal{F}} \Lambda^* \le \inf_G \Lambda^*$。设 $x \in G$ 满足 $\Lambda^*(x) < \infty$。由凸分析，若 $x$ 落于有效定义域 $\mathcal{D}_{\Lambda^*}$ 的相对内部，则次微分 $\partial\Lambda^*(x)$ 非空；任取 $\eta \in \partial\Lambda^*(x)$，则 $\Lambda(\eta) = \Lambda^{**}(\eta) = \langle\eta, x\rangle - \Lambda^*(x) < \infty$，即 $\eta \in \mathcal{D}_\Lambda$。若 $\eta \in \partial\mathcal{D}_\Lambda$，按本性光滑的陡峭性与凸函数单调性必有 $\partial\Lambda(\eta) = \emptyset$，与 $x \in \partial\Lambda(\eta)$ 矛盾。故必有 $\eta \in \mathcal{D}_\Lambda^\circ$，又 $\Lambda$ 在 $\eta$ 处可微说明次微分 $\partial\Lambda(\eta) = \{\nabla\Lambda(\eta)\} = \{x\}$ 唯一，即 $x$ 是以 $\eta \in \mathcal{D}_\Lambda^\circ$ 为暴露超平面的暴露点，从而 $\mathrm{ri}(\mathcal{D}_{\Lambda^*}) \subseteq \mathcal{F}$。因凸函数 $\Lambda^*$ 在 $\mathcal{D}_{\Lambda^*}$ 内沿线段连续，对任意 $x \in G \cap \mathcal{D}_{\Lambda^*}$ 可沿连接相对内点与 $x$ 的线段取 $x_k \in G \cap \mathrm{ri}(\mathcal{D}_{\Lambda^*}) \subseteq G \cap \mathcal{F}$ 使 $\Lambda^*(x_k) \to \Lambda^*(x)$，从而 $\inf_{G \cap \mathcal{F}} \Lambda^* = \inf_G \Lambda^*$。 $\blacksquare$

#### 例 7.8（非可微 $\Lambda(\lambda)$ 导致上下界分离与一阶相变）

设随机变量 $Z_n$ 服从两相均等高斯混合分布 $\mu_n = \frac{1}{2}\mathcal{N}(-1, 1/n) + \frac{1}{2}\mathcal{N}(+1, 1/n)$，取速度 $a_n = n$。直接求对数矩母函数：

$$
\mathbb{E}\bigl[e^{n\lambda Z_n}\bigr]
  = \frac{1}{2}e^{-n\lambda + n\lambda^2/2} + \frac{1}{2}e^{n\lambda + n\lambda^2/2}
  = \cosh(n\lambda)\,e^{n\lambda^2/2}.
$$

于是 $\Lambda(\lambda) = |\lambda| + \frac{1}{2}\lambda^2$ 在 $\lambda = 0$ 处存在尖点不可微（次微分为 $[-1, 1]$），违背本性光滑性。其凸共轭为

$$
\Lambda^*(x) =
  \begin{cases}
    0, & |x| \le 1, \\
    \frac{1}{2}(|x| - 1)^2, & |x| > 1.
  \end{cases}
$$

然而由直接计算知 $\{Z_n\}$ 实际满足 LDP，其**真实速率函数**为非凸双井函数 $I(x) = \min\bigl(\frac{1}{2}(x-1)^2,\; \frac{1}{2}(x+1)^2\bigr)$，而 $\Lambda^*$ 仅为 $I$ 的凸包。在开区间 $G = (-1/2, 1/2)$ 上，真实指数率为 $\lim \frac{1}{n}\ln{\mathbb{P}}(Z_n \in G) = -\inf_G I = -\frac{1}{8}$，而 Gärtner–Ellis 上界仅给出 $-\inf_G \Lambda^* = 0$，且 $(-1, 1)$ 内不存在任何暴露点。统计物理中（如铁磁自旋系统在临界温度以下），自由能 $\Lambda(\lambda)$ 出现折点不可微正是一阶相变与两相共存的数学标志。

> [!WARNING] 大偏差分析中的三类常见陷阱
> 1. **混淆弱 LDP 与全 LDP**：在非紧状态空间（如 ${\mathbb{R}}^d$ 或函数空间）上，仅由局部邻域估计只能得到紧集上界（弱 LDP）；如例 7.3 所示，若未验证指数紧性 (7.3)，质量逃逸至无穷远会使闭集上界与 Varadhan 引理失效。
> 2. **忽视 $\Lambda(\lambda)$ 的本性光滑性**：Gärtner–Ellis 定理仅能通过 $\Lambda^*$ 恢复速率函数的凸包；一旦 $\Lambda$ 存在不可微点或边界不陡峭（如例 7.8），非暴露点处上下界可能发生分裂，此时应回到测度或路径空间更高层级的大偏差再用收缩原理投影。
> 3. **在非梯度扩散中套用梯度上升路径**：对含非梯度循环漂移的 SDE，逆转漂移或沿势能梯度直接爬坡均非最小作用量路径（见例 7.17），必须求解完整 Freidlin–Wentzell 几何最小作用量问题。

下面将大偏差从第一层级（样本均值）提升至第二层级（经验概率测度）。设 $\mathcal{X}$ 为 Polish 空间，记 $\mathcal{P}(\mathcal{X})$ 为其上全体 Borel 概率测度构成的 Polish 空间（配弱收敛拓扑）。对 $\nu, \mu \in \mathcal{P}(\mathcal{X})$，相对熵（Kullback–Leibler 散度）定义为

$$
D_{\mathrm{KL}}(\nu \,\|\, \mu) \coloneqq
  \begin{cases}
    \displaystyle\int_{\mathcal{X}} \ln\!\left(\frac{\mathrm{d}\nu}{\mathrm{d}\mu}\right)\mathrm{d}\nu, & \nu \ll \mu, \\
    +\infty, & \text{其他}.
  \end{cases}
$$

> [!IMPORTANT] 定理 7.9（Sanov 经验测度大偏差定理）
> 设 $X_1, X_2, \dots$ 为取值于 Polish 空间 $\mathcal{X}$、独立同分布于 $\mu \in \mathcal{P}(\mathcal{X})$ 的随机元列，定义经验测度 $L_n \coloneqq \frac{1}{n}\sum_{i=1}^n \delta_{X_i} \in \mathcal{P}(\mathcal{X})$。则 $\{L_n\}$ 在 $\mathcal{P}(\mathcal{X})$（弱拓扑）上以速度 $a_n = n$ 满足良速率函数为 $I(\nu) = D_{\mathrm{KL}}(\nu \,\|\, \mu)$ 的 LDP。此外，相对熵满足 Donsker–Varadhan 变分公式：
>
> $$
> D_{\mathrm{KL}}(\nu \,\|\, \mu)
>   = \sup_{f \in C_b(\mathcal{X})} \left(\int_{\mathcal{X}} f\,\mathrm{d}\nu - \ln \int_{\mathcal{X}} e^f\,\mathrm{d}\mu\right). \tag{7.9}
> $$

**证明.** **情形 1（有限字母表 $\mathcal{X} = \{1,\dots,m\}$ 的完整证明）**：此时 $\mathcal{P}(\mathcal{X})$ 为单纯形 $\Delta_{m-1} \subset {\mathbb{R}}^m$。记可能出现的经验分布即**型**（type）的集合为 $\mathcal{T}_n \coloneqq \{\nu \in \Delta_{m-1} : n\nu_k \in {\mathbb{Z}}_{\ge 0}\}$，由组合插板法知其基数仅为多项式阶：

$$
|\mathcal{T}_n| = \binom{n + m - 1}{m - 1} \le (n + 1)^m.
$$

对任意 $\nu \in \mathcal{T}_n$，设样本序列 $x = (x_1,\dots,x_n)$ 的型为 $\nu$（即第 $k$ 个字母出现 $n\nu_k$ 次），则单序列概率为 $\mu^{\otimes n}(\{x\}) = \prod_{k=1}^m \mu_k^{n\nu_k} = \exp\bigl(-n H(\nu) - n D_{\mathrm{KL}}(\nu\,\|\,\mu)\bigr)$（其中 $H(\nu) = -\sum_k \nu_k\ln\nu_k$ 为 Shannon 熵）。由于在 $\nu^{\otimes n}$ 下全体型为 $\nu$ 的序列集合 $T_n(\nu)$ 具有最大概率且共有 $|\mathcal{T}_n|$ 个型，直接由 $\nu^{\otimes n}(T_n(\nu)) \le 1$ 得 $|T_n(\nu)| \le e^{n H(\nu)}$；反之，多项式系数比较表明对任意 $\tilde{\nu}\in\mathcal{T}_n$ 均有 $\nu^{\otimes n}(T_n(\tilde{\nu})) \le \nu^{\otimes n}(T_n(\nu))$，从而 $1 = \sum_{\tilde{\nu}\in\mathcal{T}_n}\nu^{\otimes n}(T_n(\tilde{\nu})) \le |\mathcal{T}_n|\,\nu^{\otimes n}(T_n(\nu))$，即 $|T_n(\nu)| \ge (n+1)^{-m} e^{n H(\nu)}$。乘以单序列概率立得精确型界：

$$
(n+1)^{-m} e^{-n D_{\mathrm{KL}}(\nu\,\|\,\mu)}
  \le {\mathbb{P}}(L_n = \nu)
  \le e^{-n D_{\mathrm{KL}}(\nu\,\|\,\mu)}. \tag{7.10}
$$

对任意闭集 $F \subseteq \Delta_{m-1}$，由 (7.10) 求和得

$$
{\mathbb{P}}(L_n \in F)
  = \sum_{\nu \in F \cap \mathcal{T}_n} {\mathbb{P}}(L_n = \nu)
  \le (n+1)^m \exp\!\left(-n\inf_{\nu \in F} D_{\mathrm{KL}}(\nu\,\|\,\mu)\right),
$$

取 $\limsup \frac{1}{n}\ln$ 即证上界。对任意开集 $G \subseteq \Delta_{m-1}$ 与 $\nu \in G$ 且 $D_{\mathrm{KL}}(\nu\,\|\,\mu) < \infty$，存在型列 $\nu^{(n)} \in G \cap \mathcal{T}_n$ 使 $\nu^{(n)} \to \nu$ 且 $\operatorname{supp}(\nu^{(n)}) \subseteq \operatorname{supp}(\nu) \subseteq \operatorname{supp}(\mu)$，故 $D_{\mathrm{KL}}(\nu^{(n)}\,\|\,\mu) \to D_{\mathrm{KL}}(\nu\,\|\,\mu)$。由 (7.10) 得 ${\mathbb{P}}(L_n\in G) \ge {\mathbb{P}}(L_n = \nu^{(n)}) \ge (n+1)^{-m} e^{-n D_{\mathrm{KL}}(\nu^{(n)}\|\mu)}$，取 $\liminf \frac{1}{n}\ln$ 即证下界。

**情形 2（一般 Polish 空间升级与变分公式）**：先证 (7.9)。对任意 $f \in C_b(\mathcal{X})$，定义倾斜概率测度 $\mathrm{d}\mu_f \coloneqq e^f (\int e^f\,\mathrm{d}\mu)^{-1}\mathrm{d}\mu$，则当 $\nu\ll\mu$ 时有 $D_{\mathrm{KL}}(\nu\,\|\,\mu) - (\int f\,\mathrm{d}\nu - \ln\int e^f\,\mathrm{d}\mu) = D_{\mathrm{KL}}(\nu\,\|\,\mu_f) \ge 0$；反向对简单函数逼近 $\ln(\mathrm{d}\nu/\mathrm{d}\mu)$ 并用 Lusin 定理化为 $C_b(\mathcal{X})$ 即得等号。若 $\nu\not\ll\mu$，取 $\mu(A)=0$、$\nu(A)>0$ 的集合，对每个 $M>0$ 用有界连续函数在 $L^1(\mu+\nu)$ 中逼近 $M\mathbf 1_A$（保持值域在 $[0,M]$），则上确界至少为 $M\nu(A)$，故为无穷。由此亦见 $D_{\mathrm{KL}}(\cdot\,\|\,\mu)$ 下半连续且凸。

一般空间的下界可直接换测度。任取开集 $G$ 中满足 $D=D_{\mathrm{KL}}(\nu\|\mu)<\infty$ 的 $\nu$，令 $r=\mathrm{d}\nu/\mathrm{d}\mu$。在 $\nu^{\otimes n}$ 下，由大数律，$L_n\in G$ 且 $\sum_{i=1}^n\ln r(X_i)\le n(D+\delta)$ 的概率趋于 $1$。在此事件上换回 $\mu^{\otimes n}$，得 ${\mathbb{P}}(L_n\in G)\ge e^{-n(D+\delta)}(1-o(1))$。令 $\delta\downarrow0$ 并对 $\nu$ 优化即得下界。

对紧集 $K$，取 $\alpha<\inf_K D_{\mathrm{KL}}(\cdot\|\mu)$。由变分公式，形如 $\{\nu:\int f\,\mathrm{d}\nu-\ln\int e^f\,\mathrm{d}\mu>\alpha\}$ 的开集可有限覆盖 $K$。每个开集的概率由指数 Markov 不等式至多为 $e^{-n\alpha}$，故得紧集上界。再由紧性选紧集 $K_r\subseteq\mathcal X$ 使 $\mu(K_r^c)\le e^{-2r^2}$。对整数 $R\ge1$，集合

$$
\mathcal K_R=\{\nu:\nu(K_r^c)\le 1/r\text{ 对所有整数 }r\ge R\}
$$

闭且一致紧，由 Prokhorov 定理为紧集。二项展开给出

$$
{\mathbb{P}}(L_n\notin\mathcal K_R)\le\sum_{r\ge R}2^n\mu(K_r^c)^{n/r}
 \le 2^n\sum_{r\ge R}e^{-2nr}.
$$

因此经验测度列指数紧，由命题 7.2(2) 即得全 LDP。 $\blacksquare$

Sanov 定理的直接推论为统计物理中微正则系综与正则系综等价性的数学基础——最大熵原理的严格概率论表述。

> [!IMPORTANT] 命题 7.10（Gibbs 条件极限定理与最大熵原理）
> 在定理 7.9 的设定下，设 $\Gamma \subseteq \mathcal{P}(\mathcal{X})$ 为闭凸集，满足正则条件 $\inf_{\nu\in\Gamma^\circ} D_{\mathrm{KL}}(\nu\,\|\,\mu) = \inf_{\nu\in\Gamma} D_{\mathrm{KL}}(\nu\,\|\,\mu) \eqqcolon \alpha < \infty$，且存在唯一的 **$I$-投影**（$I$-projection，亦称信息投影）$\nu^* = \operatorname*{arg\,min}_{\nu\in\Gamma} D_{\mathrm{KL}}(\nu\,\|\,\mu)$。则：
>
> 1. **条件经验测度指数集中**：对 $\nu^*$ 的任意弱开邻域 $U \subseteq \mathcal{P}(\mathcal{X})$，存在常数 $c_U > 0$ 使
>
> $$
> \limsup_{n\to\infty} \frac{1}{n}\ln {\mathbb{P}}\bigl(L_n \notin U \mid L_n \in \Gamma\bigr) \le -c_U < 0.
> $$
> 2. **有限维边缘收敛与混沌传播**：对任意固定整数 $k \ge 1$，在条件 $\{L_n \in \Gamma\}$ 下，前 $k$ 个样本 $(X_1,\dots,X_k)$ 的条件联合分布弱收敛至乘积测度 $(\nu^*)^{\otimes k}$。特别地，当 $\Gamma = \{\nu : \int \phi\,\mathrm{d}\nu \in C\}$ 为有界连续矩约束且相应的熵最小化问题存在有限的对偶最优乘子时，$\nu^*$ 为指数倾斜 Gibbs 态 $\frac{\mathrm{d}\nu^*}{\mathrm{d}\mu} \propto \exp(\langle\lambda^*, \phi\rangle)$（衔接卷八第 11 章的 Lanford–Ruelle 系综等价理论）。

**证明.** (1) 由 Sanov 定理及正则条件，$\lim_{n\to\infty} \frac{1}{n}\ln{\mathbb{P}}(L_n \in \Gamma) = -\alpha$。对任意含 $\nu^*$ 的弱开邻域 $U$，集合 $F_U \coloneqq \Gamma \setminus U$ 为闭集且不含唯一极小点 $\nu^*$。因 $D_{\mathrm{KL}}(\cdot\,\|\,\mu)$ 为良速率函数，其在闭集 $F_U$ 上必可达下确界，故 $\beta_U \coloneqq \inf_{F_U} D_{\mathrm{KL}}(\cdot\,\|\,\mu) > \alpha$。由 Sanov 上界得

$$
\limsup_{n\to\infty} \frac{1}{n}\ln{\mathbb{P}}(L_n \notin U \mid L_n \in \Gamma)
  = \limsup_{n\to\infty} \frac{1}{n}\ln\frac{{\mathbb{P}}(L_n \in F_U)}{{\mathbb{P}}(L_n \in \Gamma)}
  \le -(\beta_U - \alpha) < 0.
$$

(2) 先证 $k=1$。因 $(X_1,\dots,X_n)$ 可交换且事件 $\{L_n \in \Gamma\}$ 关于指标置换不变，对任意 $f \in C_b(\mathcal{X})$ 有

$$
\mathbb{E}\bigl[f(X_1) \mid L_n \in \Gamma\bigr]
  = \mathbb{E}\left[\frac{1}{n}\sum_{i=1}^n f(X_i) \,\Big|\, L_n \in \Gamma\right]
  = \mathbb{E}\bigl[\langle f, L_n\rangle \mid L_n \in \Gamma\bigr].
$$

由 (1) 知在条件测度下 $L_n \to \nu^*$ 依概率弱收敛，结合 $f$ 有界连续及控制收敛定理立得 $\mathbb{E}[f(X_1)\mid L_n\in\Gamma] \to \langle f, \nu^*\rangle$。对一般固定 $k \ge 2$ 与 $f_1,\dots,f_k \in C_b(\mathcal{X})$，仍由可交换性，不重复指标 $(i_1,\dots,i_k)$ 之和占全部 $n^k$ 项的比例为 $1 - O(k^2/n)$，故

$$
\mathbb{E}\Bigl[\prod_{j=1}^k f_j(X_j) \,\Big|\, L_n \in \Gamma\Bigr]
  = \mathbb{E}\Bigl[\prod_{j=1}^k \langle f_j, L_n\rangle \,\Big|\, L_n \in \Gamma\Bigr] + O\!\left(\frac{k^2}{n}\right)
  \xrightarrow{n\to\infty} \prod_{j=1}^k \langle f_j, \nu^*\rangle,
$$

从而条件联合分布弱收敛至 $(\nu^*)^{\otimes k}$。 $\blacksquare$

若将独立同分布抽样放宽为齐次 Markov 链，经验测度（占据测度）仍服从大偏差原理，但速率函数由简单相对熵升级为 Donsker–Varadhan 变分泛函。

> [!IMPORTANT] 定理 7.11（Donsker–Varadhan Markov 链占据测度 LDP）
> 设 $\{X_k\}_{k\ge 0}$ 为有限状态空间 $\mathcal{X}$ 上的不可约离散时间 Markov 链，转移矩阵为 $P$（假设存在 $r\ge 1$ 使 $P^r > 0$，更一般可放宽至紧 Polish 空间上的强 Feller 不可约链）。定义占据测度 $L_n \coloneqq \frac{1}{n}\sum_{k=0}^{n-1} \delta_{X_k} \in \mathcal{P}(\mathcal{X})$。则对任意初始状态 $x_0 \in \mathcal{X}$，$\{L_n\}$ 以速度 $a_n = n$ 满足良速率函数为
>
> $$
> I_{\mathrm{DV}}(\nu)
>   \coloneqq \sup_{u > 0} \sum_{x \in \mathcal{X}} \nu(x)\ln\!\left(\frac{u(x)}{(Pu)(x)}\right) \tag{7.11}
> $$
>
> 的 LDP（上确界取遍一切严格正函数 $u : \mathcal{X} \to (0,\infty)$）。此外，$I_{\mathrm{DV}}$ 具有等价的转移核相对熵表征：
>
> $$
> I_{\mathrm{DV}}(\nu)
>   = \inf\Bigl\{D_{\mathrm{KL}}(\nu \otimes Q \,\|\, \nu \otimes P) : Q \text{ 为转移核且 } \nu Q = \nu\Bigr\}, \tag{7.12}
> $$
>
> 其中 $(\nu \otimes Q)(x,y) \coloneqq \nu(x) Q(x,y)$，且若 $P$ 仅是单步独立抽样（$P(x,\cdot)=\mu$），式 (7.12) 立即退化为 Sanov 速率 $D_{\mathrm{KL}}(\nu\,\|\,\mu)$。

**证明.** **上界（指数鞅法）**：任取严格正函数 $u : \mathcal{X}\to(0,\infty)$，构造乘积过程

$$
M_n \coloneqq \prod_{k=0}^{n-1} \frac{u(X_{k+1})}{(Pu)(X_k)}.
$$

由 Markov 性有 $\mathbb{E}\bigl[\frac{u(X_{k+1})}{(Pu)(X_k)} \mid \mathcal{F}_k\bigr] = \frac{(Pu)(X_k)}{(Pu)(X_k)} = 1$，故 $\{M_n\}$ 为均值恒为 $1$ 的正鞅。作裂项重组：

$$
M_n
  = \frac{u(X_n)}{u(X_0)}\prod_{k=0}^{n-1}\frac{u(X_k)}{(Pu)(X_k)}
  = \frac{u(X_n)}{u(X_0)} \exp\!\left(n\sum_{x\in\mathcal{X}} L_n(x)\ln\frac{u(x)}{(Pu)(x)}\right).
$$

因 $\mathcal{X}$ 有限且 $u>0$，常数 $c_u \coloneqq \min_{x,y} \frac{u(y)}{u(x)} > 0$。由 $1 = \mathbb{E}_{x_0}[M_n]$ 立得对任意可测集 $A \subseteq \mathcal{P}(\mathcal{X})$：

$$
{\mathbb{P}}_{x_0}(L_n \in A)
  \le c_u^{-1}\exp\!\left(-n \inf_{\nu\in A}\left\langle \ln\frac{u}{Pu},\, \nu\right\rangle\right).
$$

对闭（从而紧）集 $F \subseteq \mathcal{P}(\mathcal{X})$ 与任意 $\alpha < \inf_F I_{\mathrm{DV}}$，模仿定理 7.7(1) 为每点 $\nu \in F$ 选 $u_\nu > 0$ 使 $\langle \ln(u_\nu/Pu_\nu), \nu\rangle > \alpha$，由有限开覆盖并求和即得 $\limsup \frac{1}{n}\ln{\mathbb{P}}_{x_0}(L_n \in F) \le -\inf_F I_{\mathrm{DV}}$。

**下界与熵表征等价（倾斜 Markov 链）**：任取满足 $\nu Q=\nu$ 且 $D_{\mathrm{KL}}(\nu\otimes Q\|\nu\otimes P)<\infty$ 的平稳流 $\nu\otimes Q$。设 $\pi$ 为 $P$ 的平稳分布，将此流与 $\pi\otimes P$ 按权重 $1-\delta,\delta$ 混合。由两边缘相同可得新的平稳流 $\nu_\delta\otimes Q_\delta$，其核与 $P$ 支集相同，故不可约。令 $\delta\downarrow0$，边缘收敛至 $\nu$，相对熵也收敛（写成有限和并约定 $0\ln 0=0$）。故只需证明 $Q$ 与 $P$ 支集相同时的下界。记 $\mathbb Q_{x_0}$ 为以 $Q$ 为转移核的链分布，则前 $n$ 步的 Radon–Nikodym 导数为

$$
\frac{\mathrm{d}{\mathbb{P}}_{x_0}}{\mathrm{d}\mathbb{Q}_{x_0}}(X_0,\dots,X_n)
  = \prod_{k=0}^{n-1} \frac{P(X_k, X_{k+1})}{Q(X_k, X_{k+1})}
  = \exp\!\left(-n\sum_{x,y} L_n^{(2)}(x,y)\ln\frac{Q(x,y)}{P(x,y)}\right),
$$

其中 $L_n^{(2)} \coloneqq \frac{1}{n}\sum_{k=0}^{n-1}\delta_{(X_k, X_{k+1})}$ 为对经验测度。在 $\mathbb{Q}_{x_0}$ 下，由不可约 Markov 链遍历定理知 $L_n \to \nu$ 且 $L_n^{(2)} \to \nu \otimes Q$ 几乎必然成立。对含 $\nu$ 的任意开集 $G$ 与 $\delta>0$，将积分限缩于事件 $\{L_n\in G\} \cap \bigl\{\bigl|\langle\ln(Q/P), L_n^{(2)}\rangle - D_{\mathrm{KL}}(\nu\otimes Q\,\|\,\nu\otimes P)\bigr| < \delta\bigr\}$（其 $\mathbb{Q}_{x_0}$ 概率趋于 $1$），立即导出

$$
\liminf_{n\to\infty}\frac{1}{n}\ln{\mathbb{P}}_{x_0}(L_n \in G)
  \ge -D_{\mathrm{KL}}(\nu\otimes Q \,\|\, \nu\otimes P).
$$

对所有满足 $\nu Q = \nu$ 的 $Q$ 取下确界即得下界，其与上界在变分对偶下重合：由极小极大定理将 $\sup_{u>0}\sum \nu(x)\ln\frac{u(x)}{(Pu)(x)}$ 改写为以 $\ln u$ 为 Lagrange 乘子的边缘约束 $\nu Q = \nu$ 对偶，即证 (7.12)。 $\blacksquare$

> **注 7.12（第三层级过程大偏差与相对熵率）**：
若进一步考察全轨道经验过程 $R_n \coloneqq \frac{1}{n}\sum_{k=0}^{n-1}\delta_{(X_k, X_{k+1},\dots)} \in \mathcal{P}(\mathcal{X}^{{\mathbb{Z}}_{\ge 0}})$，只需先对任意有限块长 $\ell \ge 1$ 考察 $\ell$-步滑动窗口的经验测度 $R_n^{(\ell)}$（其本质为 $\mathcal{X}^\ell$ 上 Markov 链的第二层级占据测度），再应用定理 7.4(3) 的 Dawson–Gärtner 投射极限，即可导出第三层级过程大偏差原理：其速率函数 $I^{(3)}(\mu) = \sup_{\ell\ge 1} I_\ell(\mu|_{\mathcal{X}^\ell})$ 为平移不变测度 $\mu$ 相对于具有同一转移核的平稳 Markov 过程律的**比相对熵**（specific relative entropy），对非平移不变测度则为 $+\infty$；在非齐次或随机环境游走中，若底环境测度的绝对连续性条件破坏下半连续性，对凸的熵泛函 $H$ 可用双共轭 $H^{**} = H_{\mathrm{lsc}}$ 作下半连续正则化。

## 7.3 Schilder 与 Freidlin–Wentzell 小噪声扩散

现在转向连续时间路径空间上的大偏差理论。固定时间区间 $[0, T]$，记 $C_0([0, T]; {\mathbb{R}}^d) \coloneqq \{w \in C([0, T]; {\mathbb{R}}^d) : w(0) = 0\}$，配一致范数 $\|w\|_\infty \coloneqq \sup_{0\le t\le T} |w(t)|$（Polish 空间）。

> [!NOTE] 定义 7.13（Cameron–Martin 空间与 Wiener 能量泛函）
> 定义 **Cameron–Martin 空间**（Cameron–Martin space）$H_0^1([0, T]; {\mathbb{R}}^d)$ 为满足 $\phi(0) = 0$、绝对连续且弱导数 $\dot{\phi} \in L^2([0, T]; {\mathbb{R}}^d)$ 的全体路径构成的空间。定义其上的 **Wiener 能量速率函数** $I_W : C_0([0, T]; {\mathbb{R}}^d) \to [0, +\infty]$ 为
>
> $$
> I_W(\phi) \coloneqq
>   \begin{cases}
>     \displaystyle\frac{1}{2}\int_0^T |\dot{\phi}(t)|^2\,\mathrm{d} t, & \phi \in H_0^1([0, T]; {\mathbb{R}}^d), \\
>     +\infty, & \text{其他}.
>   \end{cases} \tag{7.13}
> $$

虽然标准布朗运动轨道几乎必然处处不可微（第 3 章），因而落入 $H_0^1$ 的概率为零，但当噪声按 $\sqrt{\varepsilon}$ 缩小时，轨道围绕零路径的大偏离恰好由光滑能量 $I_W$ 精确支配。

> [!IMPORTANT] 定理 7.14（Schilder 小噪声布朗运动大偏差定理）
> 设 $B = (B_t)_{0\le t\le T}$ 为标准 $d$ 维布朗运动。当 $\varepsilon \to 0^+$ 时，缩放布朗运动 $W^\varepsilon \coloneqq \sqrt{\varepsilon} B$ 在 $(C_0([0, T]; {\mathbb{R}}^d), \|\cdot\|_\infty)$ 上以速度 $\varepsilon^{-1}$ 满足良速率函数为 $I_W$ 的 LDP。

**证明.** **步骤 1（$I_W$ 为良速率函数）**：对任意 $\alpha \in [0,\infty)$ 与 $\phi \in \Psi_{I_W}(\alpha)$，由 Cauchy–Schwarz 不等式有

$$
|\phi(t) - \phi(s)|
  = \left|\int_s^t \dot{\phi}(r)\,\mathrm{d} r\right|
  \le \sqrt{2\alpha}\,|t - s|^{1/2},
$$

结合 $\phi(0)=0$ 可知 $\Psi_{I_W}(\alpha)$ 一致有界且等度连续，由 Arzelà–Ascoli 定理在 $C_0([0,T];{\mathbb{R}}^d)$ 中相对紧。另一方面，由泛函分析基本恒等式，

$$
I_W(\phi)
  = \sup_{0=t_0 < t_1 < \dots < t_m = T} \frac{1}{2}\sum_{k=1}^m \frac{|\phi(t_k) - \phi(t_{k-1})|^2}{t_k - t_{k-1}},
$$

右端是连续泛函族的上确界，故 $I_W$ 下半连续，从而 $\Psi_{I_W}(\alpha)$ 闭且紧。

**步骤 2（开集下界：Girsanov 变换 + 对称性 + Jensen）**：只需证对任意 $\phi \in H_0^1([0,T];{\mathbb{R}}^d)$ 与 $\delta > 0$ 成立 $\liminf_{\varepsilon\to 0}\varepsilon\ln{\mathbb{P}}(\|\sqrt{\varepsilon}B - \phi\|_\infty < \delta) \ge -I_W(\phi)$。由第 3 章 Girsanov 定理，在等价测度

$$
\frac{\mathrm{d}\mathbb{Q}}{\mathrm{d}{\mathbb{P}}}
  \coloneqq \exp\!\left(\frac{1}{\sqrt{\varepsilon}}\int_0^T \dot{\phi}(t)\cdot\mathrm{d} B_t - \frac{1}{2\varepsilon}\int_0^T |\dot{\phi}(t)|^2\,\mathrm{d} t\right)
$$

下，平移过程 $\widetilde{B}_t \coloneqq B_t - \varepsilon^{-1/2}\phi(t)$ 为标准 $d$ 维布朗运动，且 $\sqrt{\varepsilon}B - \phi = \sqrt{\varepsilon}\widetilde{B}$。记对称事件 $A_\varepsilon \coloneqq \{\|\sqrt{\varepsilon}\widetilde{B}\|_\infty < \delta\}$ 与高斯随机变量 $Z \coloneqq \int_0^T \dot{\phi}(t)\cdot\mathrm{d}\widetilde{B}_t$，反写密度得

$$
{\mathbb{P}}\bigl(\|\sqrt{\varepsilon}B - \phi\|_\infty < \delta\bigr)
  = e^{-I_W(\phi)/\varepsilon}\,\mathbb{E}_{\mathbb{Q}}\bigl[e^{-\varepsilon^{-1/2} Z}\mathbf{1}_{A_\varepsilon}\bigr].
$$

因 $\widetilde{B}$ 与 $-\widetilde{B}$ 同分布，$A_\varepsilon$ 在反射下不变而 $Z$ 变号，故 $\mathbb{E}_{\mathbb{Q}}[Z \mid A_\varepsilon] = 0$。对条件测度 $\mathbb{Q}(\cdot \mid A_\varepsilon)$ 应用 Jensen 不等式即得

$$
\mathbb{E}_{\mathbb{Q}}\bigl[e^{-\varepsilon^{-1/2} Z}\mathbf{1}_{A_\varepsilon}\bigr]
  \ge \mathbb{Q}(A_\varepsilon)\exp\!\bigl(-\varepsilon^{-1/2}\mathbb{E}_{\mathbb{Q}}[Z\mid A_\varepsilon]\bigr)
  = \mathbb{Q}(A_\varepsilon).
$$

当 $\varepsilon \to 0^+$ 时 $\mathbb{Q}(A_\varepsilon) = {\mathbb{P}}(\|B\|_\infty < \delta/\sqrt{\varepsilon}) \to 1$，取 $\varepsilon\ln$ 即证下界。

**步骤 3（闭集上界：折线指数逼近）**：对正整数 $m$，取等分节点 $t_k = kT/m$（$k=0,\dots,m$），令 $W^{\varepsilon,(m)}$ 为 $W^\varepsilon$ 在节点 $\{t_k\}$ 上的分段线性插值。由于增量向量 $\bigl(\sqrt{\varepsilon}(B_{t_k}-B_{t_{k-1}})\bigr)_{k=1}^m$ 服从 ${\mathbb{R}}^{md}$ 上中心高斯分布，直接由密度或 Gärtner–Ellis 与连续线性插值收缩可知，$W^{\varepsilon,(m)}$ 在 $C_0([0,T];{\mathbb{R}}^d)$ 上满足 LDP，速率函数 $I_m(\psi)$ 在折线路径上等于 $I_W(\psi)$、其余路径上为 $+\infty$，故恒有 $I_m \ge I_W$。

另一方面，估计一致逼近误差：在每段 $[t_{k-1}, t_k]$ 上 $|W^\varepsilon_t - W^{\varepsilon,(m)}_t| \le 2\sup_{s\in[t_{k-1},t_k]}|W^\varepsilon_s - W^\varepsilon_{t_{k-1}}|$。由坐标并界与一维布朗运动反射原理（第 3 章），

$$
{\mathbb{P}}\bigl(\|W^\varepsilon - W^{\varepsilon,(m)}\|_\infty > \delta\bigr)
  \le 4 d m \exp\!\left(-\frac{m \delta^2}{8 d T \varepsilon}\right),
$$

从而 $\lim_{m\to\infty}\limsup_{\varepsilon\to 0}\varepsilon\ln{\mathbb{P}}(\|W^\varepsilon - W^{\varepsilon,(m)}\|_\infty > \delta) = -\infty$。对任意闭集 $F$ 与 $\delta > 0$，由 ${\mathbb{P}}(W^\varepsilon \in F) \le {\mathbb{P}}(W^{\varepsilon,(m)} \in F^\delta) + {\mathbb{P}}(\|W^\varepsilon - W^{\varepsilon,(m)}\|_\infty > \delta)$ 先令 $\varepsilon \to 0^+$ 再令 $m \to \infty$ 得 $\limsup_{\varepsilon\to 0}\varepsilon\ln{\mathbb{P}}(W^\varepsilon \in F) \le -\inf_{F^\delta} I_W$。最后利用 $I_W$ 的良速率性令 $\delta \downarrow 0$ 即证闭集上界。 $\blacksquare$

将 Schilder 定理沿 Itô 微分方程映射推送，即得小噪声随机微分方程的路径大偏差原理。

> [!IMPORTANT] 定理 7.15（Freidlin–Wentzell 小噪声扩散大偏差定理）
> 考察 $d$ 维小噪声 Itô 随机微分方程（初值确定为 $x_0 \in {\mathbb{R}}^d$）：
>
> $$
> \mathrm{d} X^\varepsilon_t = b(X^\varepsilon_t)\,\mathrm{d} t + \sqrt{\varepsilon}\,\sigma(X^\varepsilon_t)\,\mathrm{d} B_t,
>   \qquad X^\varepsilon_0 = x_0. \tag{7.14}
> $$
>
> 设漂移 $b : {\mathbb{R}}^d \to {\mathbb{R}}^d$ 与扩散系数 $\sigma : {\mathbb{R}}^d \to {\mathbb{R}}^{d\times d}$ 一致有界且全局 Lipschitz，且扩散矩阵 $a(x) \coloneqq \sigma(x)\sigma(x)^\top$ 一致正定（存在 $c_0 > 0$ 使 $a(x) \succeq c_0 I_d$）。则当 $\varepsilon \to 0^+$ 时，路径 $X^\varepsilon$ 在 $(C([0, T]; {\mathbb{R}}^d), \|\cdot\|_\infty)$ 上以速度 $\varepsilon^{-1}$ 满足良速率函数为
>
> $$
> I_{[0,T]}(\varphi) \coloneqq
>   \begin{cases}
>     \displaystyle\frac{1}{2}\int_0^T \bigl(\dot{\varphi} - b(\varphi)\bigr)^\top a(\varphi)^{-1}\bigl(\dot{\varphi} - b(\varphi)\bigr)\,\mathrm{d} t, & \varphi\in H^1,\;\varphi(0)=x_0, \\
>     +\infty, & \text{其他}
>   \end{cases} \tag{7.15}
> $$
>
> 的 LDP（当 $\sigma \equiv I_d$ 时化为 $\frac{1}{2}\int_0^T |\dot{\varphi}(t) - b(\varphi(t))|^2\,\mathrm{d} t$）。

**加性噪声的完整证明与一般乘性噪声证明要点.** **加性噪声情形（$\sigma(x) \equiv \sigma$ 为常可逆阵）**：对任意路径 $w \in C_0([0,T];{\mathbb{R}}^d)$，考虑积分方程

$$
\varphi(t) = x_0 + \int_0^t b\bigl(\varphi(s)\bigr)\,\mathrm{d} s + \sigma w(t),
  \qquad t \in [0, T].
$$

因 $b$ 具全局 Lipschitz 常数 $L$，由 Banach 不动点定理方程存在唯一连续解 $\varphi = \Phi(w)$，且对任意 $w_1, w_2 \in C_0([0,T];{\mathbb{R}}^d)$ 与 $t \in [0, T]$ 成立

$$
|\varphi_1(t) - \varphi_2(t)|
  \le L\int_0^t |\varphi_1(s) - \varphi_2(s)|\,\mathrm{d} s + \|\sigma\|_{\mathrm{op}}\|w_1 - w_2\|_\infty.
$$

由 Grönwall 不等式立得 $\|\Phi(w_1) - \Phi(w_2)\|_\infty \le e^{LT}\|\sigma\|_{\mathrm{op}}\|w_1 - w_2\|_\infty$，即映射 $\Phi : C_0([0,T];{\mathbb{R}}^d) \to C([0,T];{\mathbb{R}}^d)$ 一致连续，且 $X^\varepsilon = \Phi(W^\varepsilon)$。直接对定理 7.14 应用收缩原理（定理 7.4(1)），并注意 $\varphi = \Phi(w)$ 等价于 $w(t) = \sigma^{-1}\bigl(\varphi(t) - x_0 - \int_0^t b(\varphi(s))\,\mathrm{d} s\bigr)$（双射对应），即得良速率函数

$$
I_{[0,T]}(\varphi) = I_W\bigl(\Phi^{-1}(\varphi)\bigr)
  = \frac{1}{2}\int_0^T \bigl|\sigma^{-1}\bigl(\dot{\varphi}(t) - b(\varphi(t))\bigr)\bigr|^2\,\mathrm{d} t,
$$

恰与 (7.15) 重合。

**一般乘性噪声情形（证明要点）**：当 $\sigma(x)$ 依赖状态时，Itô 积分 $\int_0^t \sigma(X^\varepsilon_s)\,\mathrm{d} W^\varepsilon_s$ 关于驱动路径 $W^\varepsilon$ 在一致范数下不再连续，无法直接套用收缩原理。标准处理是引入步长为 $T/m$ 的 Euler–Maruyama 离散化 $X^{\varepsilon,(m)}$（在每个子区间 $[t_{k-1},t_k]$ 冻结系数为 $\sigma(X^{\varepsilon,(m)}_{t_{k-1}})$）：对固定 $m$，映射 $W^\varepsilon \mapsto X^{\varepsilon,(m)}$ 仅依赖有限个节点增量，在一致范数下连续，借收缩原理立得其 LDP；再利用鞅指数不等式证明 $\lim_{m\to\infty}\limsup_{\varepsilon\to 0}\varepsilon\ln{\mathbb{P}}(\|X^\varepsilon - X^{\varepsilon,(m)}\|_\infty > \delta) = -\infty$（指数良逼近），取 $m\to\infty$ 即得 (7.15)。 $\blacksquare$

Freidlin–Wentzell 作用量不仅决定有限时间窗口内的罕见轨迹概率，更通过自由时间变分导出刻画长时亚稳态逃逸的准势函数与 Eyring–Kramers 定律。

> [!IMPORTANT] 定理 7.16（准势函数、几何最小作用量与 Eyring–Kramers 逃逸定律）
> 在定理 7.15 的设定下（取 $\sigma \equiv I_d$，一般常矩阵 $a$ 只需以 $a^{-1}$-内积替换欧氏内积）：
>
> 1. **准势与几何最小作用量**：定义从 $x_0$ 到 $y$ 的**准势函数**（quasipotential）为
>
> $$
> Q(x_0, y) \coloneqq \inf\bigl\{I_{[0,T]}(\varphi) : T > 0,\; \varphi(0) = x_0,\; \varphi(T) = y\bigr\}. \tag{7.16}
> $$
>
>   将任意光滑曲线重参数化为 $\gamma : [0,1] \to {\mathbb{R}}^d$（$\gamma(0)=x_0, \gamma(1)=y$），在所有时间参数化中优化瞬时速率可得无时间参数的**几何作用量**（geometric action）：
>
> $$
> Q(x_0, y) = \inf_{\gamma} \widehat{S}(\gamma), \quad
>     \widehat{S}(\gamma) \coloneqq \int_0^1 \Bigl(|\gamma'(s)|\,|b(\gamma(s))| - \langle\gamma'(s), b(\gamma(s))\rangle\Bigr)\,\mathrm{d} s, \tag{7.17}
> $$
>
>   最优时间参数化满足 $|\dot{\varphi}(t)| = |b(\varphi(t))|$。
> 2. **正交非梯度分解**：若漂移可分解为 $b(x) = -\nabla V(x) + \ell(x)$ 且处处正交 $\langle\nabla V(x), \ell(x)\rangle = 0$，则对吸引子 $x_0$ 及其吸引域内任意点 $y$ 成立 $Q(x_0, y) \ge 2\bigl(V(y) - V(x_0)\bigr)$；若存在沿反势加旋流 $\dot{\varphi} = \nabla V(\varphi) + \ell(\varphi)$ 从 $x_0$ 趋向 $y$ 的异宿轨，则取等 $Q(x_0, y) = 2\bigl(V(y) - V(x_0)\bigr)$。
> 3. **Eyring–Kramers 逃逸时间定律**：设 $D \subset {\mathbb{R}}^d$ 为光滑有界开域，其闭包 $\overline{D}$ 落在确定性流 $\dot{x} = b(x)$ 的渐近稳定平衡点 $x_0 \in D$ 的吸引域内（从 $\overline{D}$ 任一点出发的确定性轨线均收敛至 $x_0$），且边界 $\partial D$ 上漂移严格指向内部（$\langle b(x), n(x)\rangle < 0$）。记首出时 $\tau^\varepsilon \coloneqq \inf\{t \ge 0 : X^\varepsilon_t \notin D\}$，记最小势垒 $\bar{Q} \coloneqq \inf_{y \in \partial D} Q(x_0, y)$。则：
>
> $$
> \lim_{\varepsilon\to 0^+} \varepsilon \ln \mathbb{E}_{x_0}[\tau^\varepsilon] = \bar{Q},
>     \qquad
>     \frac{\tau^\varepsilon}{\mathbb{E}_{x_0}[\tau^\varepsilon]} \xrightarrow{d} \mathrm{Exp}(1).
> $$
>
>   进一步，对在两端至少线性增长的一维光滑双井势 $b(x) = -V'(x)$（非退化局部极小点 $x_0$、相邻非退化鞍点 $x_s$ 与右势阱极小点 $x_1$，势垒 $\Delta V \coloneqq V(x_s) - V(x_0)$），首达右阱 $x_1$ 的平均逃逸时间满足精确 Eyring–Kramers 渐近公式：
>
> $$
> \mathbb{E}_{x_0}[\tau^\varepsilon_{x_1}]
>     \sim \frac{2\pi}{\sqrt{V''(x_0)\,|V''(x_s)|}}\exp\!\left(\frac{2\Delta V}{\varepsilon}\right) \tag{7.18}
> $$
>
>   （若噪声写作热浴标度 $\sqrt{2\varepsilon}\,\mathrm{d} B_t$，则将上式指数中的 $\varepsilon$ 换为 $2\varepsilon$，指数项化为 $e^{\Delta V/\varepsilon}$，前置因子保持不变）。

**(1)–(2) 的完整推导与 (3) 的证明要点.** **(1)** 设 $\varphi(t) = \gamma(s(t))$，其中 $s : [0,T] \to [0,1]$ 严格递增，记 $v(s) \coloneqq \dot{s}(t(s)) > 0$，则 $\dot{\varphi} = v\gamma'$ 且 $\mathrm{d} t = \mathrm{d} s / v$。代入作用量并用算术–几何平均不等式：

$$
\begin{aligned}
I_{[0,T]}(\varphi)
  &= \frac{1}{2}\int_0^1 \left(v(s)|\gamma'(s)|^2 + \frac{|b(\gamma(s))|^2}{v(s)}\right)\mathrm{d} s - \int_0^1 \langle\gamma'(s), b(\gamma(s))\rangle\,\mathrm{d} s \\
  &\ge \int_0^1 \Bigl(|\gamma'(s)|\,|b(\gamma(s))| - \langle\gamma'(s), b(\gamma(s))\rangle\Bigr)\,\mathrm{d} s
   = \widehat{S}(\gamma),
\end{aligned}
$$

当且仅当 $v(s) = |b(\gamma(s))|/|\gamma'(s)|$（即 $|\dot{\varphi}| = |b(\varphi)|$）时取等（在平衡点 $b=0$ 邻域由极限 $T\to\infty$ 逼近），即证 (7.17)。

**(2)** 将 $b = -\nabla V + \ell$ 代入并利用 $\langle\nabla V, \ell\rangle = 0$ 直接配平方：

$$
\begin{aligned}
|\dot{\varphi} - b(\varphi)|^2
  &= |\dot{\varphi} + \nabla V - \ell|^2 \\
  &= |\dot{\varphi} - (\nabla V + \ell)|^2 + 4\langle\dot{\varphi}, \nabla V\rangle - 4\langle\ell, \nabla V\rangle \\
  &= |\dot{\varphi} - (\nabla V + \ell)|^2 + 4\frac{\mathrm{d}}{\mathrm{d} t} V\bigl(\varphi(t)\bigr).
\end{aligned}
$$

沿 $[0,T]$ 积分并乘以 $\frac{1}{2}$ 得

$$
I_{[0,T]}(\varphi)
  = \frac{1}{2}\int_0^T |\dot{\varphi} - (\nabla V + \ell)|^2\,\mathrm{d} t + 2\bigl(V(\varphi(T)) - V(\varphi(0))\bigr),
$$

从而 $I_{[0,T]}(\varphi) \ge 2(V(y) - V(x_0))$，当且仅当 $\dot{\varphi} = \nabla V(\varphi) + \ell(\varphi)$ 时第一项为零并取等。

**(3) 证明要点**：在 $x_0$ 周围取两个同心小球 $B_\rho(x_0)\subset B_{2\rho}(x_0) \subset D$，利用强 Markov 性将逃逸过程分解为重复尝试：每次从 $\partial B_{2\rho}$ 出发，以压倒性概率在 $O(1)$ 时间内回落至 $B_\rho$，而单次尝试先触及 $\partial D$ 的概率由定理 7.15 的大偏差上下界夹逼为 $\exp(-(\bar{Q} \pm \eta)/\varepsilon)$。由此把 $\tau^\varepsilon$ 近似为几何次数的尝试和，同时导出 $\varepsilon\ln\mathbb{E}[\tau^\varepsilon]\to\bar{Q}$ 与无记忆指数分布极限 $\tau^\varepsilon/\mathbb{E}[\tau^\varepsilon]\xrightarrow{d}\mathrm{Exp}(1)$。对一维梯度系统，平均首达时间 $u(x) \coloneqq \mathbb{E}_x[\tau^\varepsilon_{x_1}]$ 满足 Kolmogorov 后向方程（第 3 章）$-V'(x) u'(x) + \frac{\varepsilon}{2}u''(x) = -1$，解得精确双积分

$$
u(x_0) = \frac{2}{\varepsilon}\int_{x_0}^{x_1} e^{2V(y)/\varepsilon}\!\left(\int_{-\infty}^y e^{-2V(z)/\varepsilon}\,\mathrm{d} z\right)\mathrm{d} y,
$$

内层积分在极小点 $x_0$ 附近、外层积分在鞍点 $x_s$ 附近分别用二阶 Laplace 展开，即得精确公式 (7.18)。 $\blacksquare$

#### 例 7.17（二维双井非梯度循环漂移系统：梯度上升为何失效）

考察二维双井势 $V(x, y) = \frac{1}{4}(x^2 - 1)^2 + \frac{1}{2}y^2$（极小点 $x_\pm = (\pm 1, 0)$ 处 $V = 0$，鞍点 $x_s = (0, 0)$ 处 $V = \frac{1}{4}$），配非梯度旋流漂移

$$
b(x, y) \coloneqq -\nabla V(x, y) + \alpha J \nabla V(x, y),
  \qquad J = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix},
$$

其中 $\alpha > 0$ 为旋流强度。反势流在鞍点处有两条稳定分支。沿其中向左的一支反向追踪，$V$ 以速率 $-|\nabla V|^2$ 下降，轨线被限制在 $V<1/4$ 的左侧有界分支内，故趋于该分支中唯一的临界点 $x_-$。这给出了所需异宿轨。因 $\langle \nabla V, J\nabla V\rangle \equiv 0$，定理 7.16(2) 给出从 $(-1,0)$ 逃逸至鞍点 $(0,0)$ 的精确准势仍为 $Q(x_-, x_s) = 2\Delta V = 0.5000$，但最概然逃逸路径遵循 $\dot{\varphi} = \nabla V + \alpha J \nabla V$，离开 $x$ 轴向上爬升。若直觉地取纯梯度上升直线路径 $\gamma_{\mathrm{grad}}(s) = (-1 + s, 0)$（$s \in [0,1]$），沿该路径有 $\nabla V(u, 0) = (u(u^2-1), 0)$ 且 $b(u, 0) = (-u(u^2-1), \alpha u(u^2-1))$，代入几何作用量 (7.17) 得

$$
\widehat{S}(\gamma_{\mathrm{grad}})
  = \int_{-1}^0 \bigl(\sqrt{1 + \alpha^2} + 1\bigr) u(u^2 - 1)\,\mathrm{d} u
  = \frac{1 + \sqrt{1 + \alpha^2}}{4} > \frac{1}{2}.
$$

当 $\alpha = 1.5$ 时，$\widehat{S}(\gamma_{\mathrm{grad}}) \approx 0.7007$ 远高于真实最小作用量 $0.5000$：在小噪声极限下，沿直线逃逸的概率较螺旋最优路径呈指数级压制 $\exp(-0.2007/\varepsilon)$。

## 7.4 数值实验：指数倾斜重要性采样与二维非梯度 gMAM

本节以纯 Python（NumPy 与 SciPy，固定随机种子）实现两项大偏差计算实验：

1. **指数倾斜重要性采样**：估计独立同分布 $X_i \sim \mathrm{Exp}(1)$ 样本均值满足 $\bar{X}_n = S_n/n > 2.5$ 的极罕见尾概率（$n = 100$ 时真值约 $1.17\times 10^{-27}$，朴素蒙特卡洛完全失效）。按定理 7.7 选取最优倾斜参数 $\lambda^* = 1 - 1/a = 0.6$（使倾斜分布为均值等于 $2.5$ 的 $\mathrm{Exp}(0.4)$），将经验斜率 $-\frac{1}{n}\ln \widehat{p}_n$ 与精确 Gamma 生存函数及 Cramér/Sanov 速率 $I(2.5) = 2.5 - 1 - \ln 2.5 \approx 0.5837$ 逐项比对；
2. **二维非梯度双井逃逸的几何最小作用量法（gMAM）**：在例 7.17（$\alpha = 1.5$）上对离散几何作用量 (7.17) 执行解析梯度 L-BFGS-B 优化并交替等弧长重参数化，自动收敛至螺旋最优路径，定量验证其作用量精确逼近 $2\Delta V = 0.5000$ 且严格优于梯度上升直线路径（$0.7007$）。

### 指数倾斜重要性采样与二维非梯度双井 SDE 的 gMAM 求解

```python
import numpy as np
from scipy.optimize import minimize
from scipy.stats import gamma

rng = np.random.default_rng(7)

# 1. 指数倾斜重要性采样: Exp(1) 样本均值超过 2.5
a = 2.5
lam = 1.0 - 1.0 / a
lam_cgf = -np.log(1.0 - lam)
rate_exact = a - 1.0 - np.log(a)

for n in (20, 50, 100):
    m = 40000
    x_tilt = rng.exponential(scale=a, size=(m, n))
    s_n = x_tilt.sum(axis=1)
    w = (s_n > n * a) * np.exp(-lam * s_n + n * lam_cgf)
    p_hat = float(np.mean(w))
    p_ex = float(gamma.sf(n * a, a=n))
    slope = -np.log(p_hat) / n
    rel = abs(p_hat - p_ex) / p_ex
    assert rel < 0.05
    print(
        f"IS n={n:3d}: p={p_hat:.3e} ex={p_ex:.3e} "
        f"rel={rel:.3f} r={slope:.4f}"
    )
assert abs(slope - rate_exact) < 0.05
print(f"Exact Cramer/Sanov rate I(2.5) = {rate_exact:.4f}")

# 2. 二维双井非梯度循环漂移 SDE 的几何最小作用量法 (gMAM)
alpha = 1.5
n_pts = 101
x0 = np.array([-1.0, 0.0])
xs = np.array([0.0, 0.0])

def drift_jac(xy):
    x, y = xy[:, 0], xy[:, 1]
    ux = x * (x * x - 1.0)
    b = np.column_stack([-ux - alpha * y, -y + alpha * ux])
    uxx = 3.0 * x * x - 1.0
    jac = np.zeros((len(x), 2, 2))
    jac[:, 0, 0], jac[:, 0, 1] = -uxx, -alpha
    jac[:, 1, 0], jac[:, 1, 1] = alpha * uxx, -1.0
    return b, jac

def geom_action_grad(flat):
    pts = np.empty((n_pts, 2))
    pts[0], pts[-1] = x0, xs
    pts[1:-1] = flat.reshape(-1, 2)
    dp = pts[1:] - pts[:-1]
    mid = 0.5 * (pts[:-1] + pts[1:])
    b, jac = drift_jac(mid)
    dn = np.linalg.norm(dp, axis=1) + 1e-15
    bn = np.linalg.norm(b, axis=1) + 1e-15
    val = float(np.sum(dn * bn - np.sum(dp * b, axis=1)))
    g_dp = (bn / dn)[:, None] * dp - b
    g_b = (dn / bn)[:, None] * b - dp
    g_mid = np.einsum("kji,kj->ki", jac, g_b)
    grad = np.zeros_like(pts)
    grad[1:] += g_dp + 0.5 * g_mid
    grad[:-1] += -g_dp + 0.5 * g_mid
    return val, grad[1:-1].ravel()

def reparam(pts):
    ds = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(ds)])
    s /= s[-1]
    su = np.linspace(0.0, 1.0, len(pts))
    return np.column_stack([
        np.interp(su, s, pts[:, 0]),
        np.interp(su, s, pts[:, 1]),
    ])

tg = np.linspace(0.0, 1.0, n_pts)
p_grad = np.column_stack([-1.0 + tg, np.zeros(n_pts)])
s_grad, _ = geom_action_grad(p_grad[1:-1].ravel())
s_grad_th = 0.25 * (np.sqrt(1.0 + alpha ** 2) + 1.0)

pts = p_grad.copy()
pts[:, 1] = 0.2 * np.sin(np.pi * tg)
for _ in range(5):
    res = minimize(
        geom_action_grad, pts[1:-1].ravel(),
        jac=True, method="L-BFGS-B",
        options={"maxiter": 150},
    )
    pts[1:-1] = res.x.reshape(-1, 2)
    pts = reparam(pts)
s_gmam, _ = geom_action_grad(pts[1:-1].ravel())
y_max = float(np.max(np.abs(pts[:, 1])))
assert abs(s_grad - s_grad_th) < 1e-3
assert abs(s_gmam - 0.5) < 2e-3 and y_max > 0.30
assert s_gmam < s_grad - 0.19
print(f"gMAM grad-path: S={s_grad:.4f} (th={s_grad_th:.4f})")
print(f"gMAM opt-path:  S={s_gmam:.4f} (2dV=0.5000) |y|={y_max:.3f}")
```

**实际运行输出与解读**：

```text
IS n= 20: p=4.699e-07 ex=4.791e-07 rel=0.019 r=0.7285
IS n= 50: p=7.968e-15 ex=7.767e-15 rel=0.026 r=0.6493
IS n=100: p=1.191e-27 ex=1.174e-27 rel=0.015 r=0.6199
Exact Cramer/Sanov rate I(2.5) = 0.5837
gMAM grad-path: S=0.7007 (th=0.7007)
gMAM opt-path:  S=0.5003 (2dV=0.5000) |y|=0.342
```

实验结果清晰印证了两部分核心理论：(1) 在 $n=100$、真尾概率低至 $1.174\times 10^{-27}$ 的极端罕见事件下，仅用 $4\times 10^4$ 次指数倾斜抽样便获得相对误差 $1.5\%$ 的无偏估计 $1.191\times 10^{-27}$；随 $n$ 增大，经验对数速率由 $0.7285$、$0.6493$ 收敛至 $0.6199$，逼近精确 Cramér/Sanov 速率 $0.5837$（余项来自 $O(\frac{\ln n}{2n})$ 的多项式前置因子）；(2) 在非梯度循环漂移双井势上，梯度上升直线路径作用量高达 $0.7007$（精确吻合解析值），而 gMAM 通过向 $y$ 方向偏出最大幅度 $0.342$ 构造螺旋逃逸轨线，将几何作用量降至 $0.5003$，在数值离散精度内精确吻合理论准势 $2\Delta V = 0.5000$。

> [!NOTE] 多维视角与跨卷贯通：凸对偶、统计物理、信息论与最优控制
> 完整大偏差理论横跨分析、物理、信息与优化四条主轴：
>
> 1. **凸分析与变分对偶接口**：Varadhan 引理与 Bryc 逆定理本质上是无穷维测度空间上相对熵与对数矩母函数的 Fenchel–Moreau 对偶（衔接卷三第 11 章泛函凸对偶与卷十第 11 章凸优化）；当对偶空间上 $\Lambda$ 不可微时，双共轭仅还原速率函数的凸包。
> 2. **统计物理与相变接口**：Sanov 定理与 Gibbs 条件极限定理将最大熵原理与正则/微正则系综等价性建立在严格测度论之上（直接输出至卷八第 11 章统计力学热力学极限与 Lanford–Ruelle 理论），而 $\Lambda(\lambda)$ 的折点不可微则精确对应一阶相变。
> 3. **信息论与组合型方法接口**：有限字母表 Sanov 定理所用的型方法与相对熵界 (7.10) 与卷九第 17 章 Shannon 编码定理及假设检验 Stein 引理共享同一套熵几何框架。
> 4. **随机控制与科学计算接口**：Freidlin–Wentzell 作用量极小化可视为控制漂移 $u_t = \dot{\varphi}_t - b(\varphi_t)$ 的确定性最优控制问题，其值函数（准势）满足 Hamilton–Jacobi 方程（呼应本卷第 3 章 HJB 方程），而指数倾斜与 gMAM 则分别构成罕见事件高效采样与化学反应/气候临界跃迁路径计算的核心算法（对接卷十第 10、14–15 章）。

## 本章习题

1. **7.1** **[基础]**  独立抛掷 $n$ 次公平硬币（$X_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Bernoulli}(1/2)$）。利用定理 7.9（Sanov 定理）求正面比例不少于 $3/4$ 的事件 $\bigl\{\frac{1}{n}\sum_{i=1}^n X_i \ge \frac{3}{4}\bigr\}$ 的精确大偏差指数速率（以相对熵表示并化简为显式对数数值），并与第 4 章 Hoeffding 不等式给出的指数速率作定量比较。
2. **7.2** **[基础]**  设 $\mathcal{X}, \mathcal{Y}$ 为 Hausdorff 空间，$f : \mathcal{X} \to \mathcal{Y}$ 为连续双射（不假定 $f^{-1}$ 连续）。若概率测度列 $\{\mu_n\}$ 在 $\mathcal{X}$ 上以良速率函数 $I$ 满足 LDP，证明由收缩原理直接可得推送列 $\{\mu_n \circ f^{-1}\}$ 满足 LDP，其速率函数恰为 $J(y) = I(f^{-1}(y))$ 且自动为良速率函数；并说明若反过来仅知 $\{\mu_n \circ f^{-1}\}$ 满足 LDP，为何在 $f^{-1}$ 不连续时不能直接推回 $\{\mu_n\}$ 的 LDP（需补充何种条件？）。
3. **7.3** **[进阶]**  设 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$，考察二维统计量 $Z_n \coloneqq \bigl(\frac{1}{n}\sum_{i=1}^n X_i,\; \frac{1}{n}\sum_{i=1}^n X_i^2\bigr) \in {\mathbb{R}}^2$。(a) 计算其标度对数矩母函数 $\Lambda(\lambda_1, \lambda_2)$ 与有效定义域 $\mathcal{D}_\Lambda$，严格验证 $\Lambda$ 满足定理 7.7 的本性光滑性（含边界陡峭性），并求出显式二维良速率函数 $\Lambda^*(u, v)$；(b) 分别对连续映射 $(u,v) \mapsto v$ 与 $(u,v) \mapsto v - u^2$ 应用收缩原理，推导归一化卡方统计量 $\chi_n^2 / n = \frac{1}{n}\sum_{i=1}^n X_i^2$ 与经验方差 $\widehat{\sigma}_n^2 = \frac{1}{n}\sum_{i=1}^n (X_i - \bar{X}_n)^2$ 的精确速率函数。
4. **7.4** **[进阶]**  设 $X_1, \dots, X_n$ 独立同分布于概率测度 $\mu \in \mathcal{P}({\mathbb{R}})$，假设其对数矩母函数 $\Lambda(\theta) = \ln\int_{\mathbb{R}} e^{\theta x}\,\mathrm{d}\mu(x)$ 在原点某邻域内有限，均值 $\mu_0 = \mathbb{E}[X_1]$，且存在位于 $\Lambda$ 有效定义域内部的 $\theta^* > 0$ 使 $\Lambda'(\theta^*) = a > \mu_0$。证明 (a) 指数倾斜测度 $\mathrm{d}\nu^*(x) \coloneqq e^{\theta^* x - \Lambda(\theta^*)}\,\mathrm{d}\mu(x)$ 是约束集 $\Gamma_a \coloneqq \{\nu \in \mathcal{P}({\mathbb{R}}) : \int |x|\,\mathrm{d}\nu < \infty,\ \int x\,\mathrm{d}\nu \ge a\}$ 上 $D_{\mathrm{KL}}(\cdot\,\|\,\mu)$ 的唯一极小点，且极小值恰为 $\Lambda^*(a)$；(b) 在条件 $\{\bar{X}_n \ge a\}$ 下，$X_1$ 的条件分布弱收敛至 $\nu^*$。有界支集情形可用命题 7.10，一般情形可在倾斜测度下考察有界连续函数的样本均值。
5. **7.5** **[挑战]**  考虑一维双井梯度小噪声扩散 $\mathrm{d} X^\varepsilon_t = -V'(X^\varepsilon_t)\,\mathrm{d} t + \sqrt{\varepsilon}\,\mathrm{d} B_t$，其中 $V \in C^2({\mathbb{R}})$ 在 $x_0$ 处取严格局部极小、在相邻鞍点 $x_s > x_0$ 处取局部极大，且在开区间 $(x_0, x_s)$ 上严格满足 $V'(x) > 0$。严格证明：从 $x_0$ 到达 $x_s$ 的 Freidlin–Wentzell 准势函数精确等于 $Q(x_0, x_s) = 2\bigl(V(x_s) - V(x_0)\bigr)$（须同时给出下界证明与可达上界路径族构造），并指出最小作用量在有限时间 $T$ 内无法严格达到、只能由时间反转梯度上升异宿轨 $\dot{\varphi} = +V'(\varphi)$ 在 $T \to +\infty$ 时渐近实现。
6. **7.6** **[编程]**  编写自包含 Python 程序模拟一维双井势 $V(x) = \frac{1}{4}(x^2 - 1)^2$（势垒 $\Delta V = V(0) - V(-1) = \frac{1}{4}$）上的小噪声 Langevin 扩散 $\mathrm{d} X^\varepsilon_t = -V'(X^\varepsilon_t)\,\mathrm{d} t + \sqrt{2\varepsilon}\,\mathrm{d} B_t$（从左势阱 $x_0 = -1$ 出发，记录首达右势阱 $x_1 = +1$ 的逃逸时间 $\tau^\varepsilon$）。在 $\varepsilon \in \{0.10, 0.08, 0.065, 0.055\}$ 上各模拟 $500$ 条轨道：(a) 对最小 $\varepsilon$ 检验归一化逃逸时间 $\tau^\varepsilon / \widehat{\mathbb{E}}[\tau^\varepsilon]$ 与标准指数分布 $\mathrm{Exp}(1)$ 分箱概率的 $\ell^1$ 距离（包含尾箱）、变异系数及 Kolmogorov–Smirnov 统计量；(b) 将样本平均逃逸时间与精确一维后向 ODE 双积分及一阶 Kramers 公式比对，并对 $\ln\widehat{\mathbb{E}}[\tau^\varepsilon]$ 关于 $1/\varepsilon$ 作线性回归，验证 Kramers 对数斜率吻合理论值 $\Delta V = 0.25$。
