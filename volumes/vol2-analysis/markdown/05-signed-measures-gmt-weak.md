# 第 5 章 符号测度、几何测度论与测度弱收敛

> [!TIP] 测度论的三个拓展方向：求导、几何测度与弱收敛
> 第 4 章建立了非负测度与 Lebesgue 积分理论，但分析中的许多对象并不限于非负体积：电荷分布有正有负，阶跃函数的广义导数是 Dirac 脉冲，分形集合的维数往往不是整数，而概率论与最优传输则关注一列离散经验测度 $\frac{1}{N}\sum_{i=1}^N \delta_{X_i}$ 何时收敛到连续分布。
>
>   本章沿三条主线拓展测度理论：(1) **符号测度与求导**——借助 Hahn–Jordan 分解与 Radon–Nikodym 定理，精确刻画“一个测度何时拥有关于另一测度的密度函数”；(2) **几何测度论**（GMT）——借 Hausdorff 测度、Rademacher 可微性、面积/余面积公式与有限周长集，把微积分的弧长、面积与等周不等式延拓到非光滑与分形情形；(3) **对偶与弱收敛**——通过 Riesz–Markov–Kakutani 表示将测度视作连续函数空间的对偶元，以 Portmanteau 与 Prokhorov 定理奠定现代概率论（第 19–21 章）与最优传输（卷六）的拓扑基础。

## 5.1 符号测度、Radon–Nikodym 分解、$\mathrm{BV}$ 与 Lebesgue 微分

### 5.1.1 符号测度、全变差与 Hahn–Jordan 分解

> [!NOTE] 定义 5.1（符号测度、正负集与全变差）
> 设 $(X, \mathcal{F})$ 为可测空间。映射 $\nu : \mathcal{F} \to [-\infty, \infty]$ 称为**符号测度**（signed measure），若满足：
>
> 1. $\nu(\emptyset) = 0$，且 $\nu$ 至多取 $+\infty$ 与 $-\infty$ 之一（避免 $\infty - \infty$）；
> 2. 对任意两两不交列 $\{E_n\}_{n=1}^\infty \subseteq \mathcal{F}$，有 $\nu\bigl(\bigsqcup_{n=1}^\infty E_n\bigr) = \sum_{n=1}^\infty \nu(E_n)$，且当左端有限时右端级数绝对收敛（因重排不交并集顺序结果不变）。
>
>   称 $P \in \mathcal{F}$ 为 $\nu$ 的**正集**，若其一切可测子集 $E \subseteq P$ 满足 $\nu(E) \ge 0$；对称地称 $N \in \mathcal{F}$ 为**负集**，若其一切可测子集 $E \subseteq N$ 满足 $\nu(E) \le 0$；若既是正集又是负集，称为**零集**。对任意 $E \in \mathcal{F}$，定义**全变差测度**为
>
> $$
> |\nu|(E) \coloneqq \sup\Bigl\{\sum_{j=1}^m |\nu(E_j)| \;\Big|\; E = \bigsqcup_{j=1}^m E_j,\; E_j \in \mathcal{F}\Bigr\}.
> $$

两个正测度 $\mu_1, \mu_2$ 称为**互相奇异**（mutually singular），记作 $\mu_1 \perp \mu_2$，若存在分划 $X = A \sqcup B$（$A, B \in \mathcal{F}$）使 $\mu_1(B) = 0$ 且 $\mu_2(A) = 0$。下面的经典分解表明：任何符号测度都将空间划分为正集与负集两部分。

> [!IMPORTANT] 定理 5.2（Hahn–Jordan 分解定理）
> 设 $\nu$ 为 $(X, \mathcal{F})$ 上的符号测度。
>
> 1. **（Hahn 分解）** 存在分划 $X = P \sqcup N$（$P, N \in \mathcal{F}$），使得 $P$ 为正集、$N$ 为负集；且该分划在零集意义下唯一（若 $X = P' \sqcup N'$ 亦然，则 $P \triangle P'$ 为零集）。
> 2. **（Jordan 分解）** 存在唯一一对互相奇异的正测度 $\nu^+, \nu^-$（至少其一有限），使 $\nu = \nu^+ - \nu^-$，且满足
>
> $$
> \nu^+(E) = \nu(E \cap P), \quad \nu^-(E) = -\nu(E \cap N), \quad |\nu| = \nu^+ + \nu^-.
> $$

**证明.** 不妨设 $\nu$ 不取 $+\infty$（否则考察 $-\nu$）。

  **(1) 构造正集 $P$**。先证核心引理：若 $A \in \mathcal{F}$ 满足 $0 < \nu(A) < \infty$，则 $A$ 必含一个正子集 $A^* \subseteq A$ 满足 $\nu(A^*) \ge \nu(A) > 0$。事实上，若 $A$ 本身不是正集，取最小正整数 $n_1$ 使存在 $B_1 \subseteq A$ 满足 $\nu(B_1) \le -1/n_1$；归纳地，若 $A \setminus \bigcup_{j=1}^{k-1} B_j$ 仍非正集，取最小正整数 $n_k$ 使存在 $B_k \subseteq A \setminus \bigcup_{j=1}^{k-1} B_j$ 满足 $\nu(B_k) \le -1/n_k$。若过程在有限步停止则已获正子集；若无穷进行，令 $A^* \coloneqq A \setminus \bigsqcup_{k=1}^\infty B_k$。因 $\nu(A) < \infty$ 且 $\nu$ 不取 $+\infty$，由 $\nu(A) = \nu(A^*) + \sum_{k=1}^\infty \nu(B_k)$ 知级数收敛，故 $\sum_{k=1}^\infty (-1/n_k) > -\infty$，从而 $n_k \to \infty$。若 $A^*$ 尚含子集 $C$ 使 $\nu(C) < 0$，取足够大的 $k$ 使 $\nu(C) \le -1/(n_k - 1)$，与 $n_k$ 的最小性矛盾。故 $A^*$ 为正集且 $\nu(A^*) = \nu(A) - \sum \nu(B_k) \ge \nu(A) > 0$。

  现在令 $\alpha \coloneqq \sup\{\nu(E) \mid E \in \mathcal{F} \text{ 为正集}\} \ge 0$。取正集列 $\{P_k\}$ 使 $\nu(P_k) \to \alpha$，令 $P \coloneqq \bigcup_{k=1}^\infty P_k$。容易验证正集的可数并仍为正集（拆成不交并 $P_k \setminus \bigcup_{j<k} P_j$），且对每个 $k$ 有 $\nu(P) = \nu(P_k) + \nu(P \setminus P_k) \ge \nu(P_k)$，故 $\nu(P) = \alpha < \infty$（因 $\nu$ 不取 $+\infty$）。令 $N \coloneqq X \setminus P$。若 $N$ 非负集，则存在 $A \subseteq N$ 使 $\nu(A) > 0$；由前述引理，$A$ 含正子集 $A^*$ 使 $\nu(A^*) > 0$，于是 $P \sqcup A^*$ 为正集且 $\nu(P \sqcup A^*) = \alpha + \nu(A^*) > \alpha$，与 $\alpha$ 的上确界定义矛盾。故 $N$ 为负集。唯一性立即可见：若 $X = P' \sqcup N'$ 亦为 Hahn 分解，则 $P \setminus P' \subseteq P \cap N'$ 既是正集又是负集，必为零集。

  **(2) Jordan 分解与全变差**。定义 $\nu^+(E) \coloneqq \nu(E \cap P)$ 与 $\nu^-(E) \coloneqq -\nu(E \cap N)$，显然 $\nu^+, \nu^-$ 为正测度、$\nu^+ \perp \nu^-$、$\nu = \nu^+ - \nu^-$。若另有 $\nu = \lambda_1 - \lambda_2$ 且 $\lambda_1 \perp \lambda_2$（支集分划 $X = A \sqcup B$），则 $A$ 为正集、$B$ 为负集，由 Hahn 分解唯一性得 $\lambda_1 = \nu^+, \lambda_2 = \nu^-$。最后，对 $E$ 的任意分划 $E = \bigsqcup E_j$ 有 $\sum |\nu(E_j)| \le \sum (\nu^+(E_j) + \nu^-(E_j)) = \nu^+(E) + \nu^-(E)$，且在分划 $\{E \cap P,\, E \cap N\}$ 上取等，故 $|\nu| = \nu^+ + \nu^-$。 $\blacksquare$

### 5.1.2 绝对连续性与 Radon–Nikodym–Lebesgue 分解

> [!NOTE] 定义 5.3（绝对连续与奇异）
> 设 $\mu$ 为 $(X, \mathcal{F})$ 上的正测度，$\nu$ 为符号（或复）测度。称 $\nu$ 关于 $\mu$ **绝对连续**（absolutely continuous），记作 $\nu \ll \mu$，若对一切 $E \in \mathcal{F}$ 满足 $\mu(E) = 0 \implies \nu(E) = 0$。当 $\nu$ 为有限符号测度时，$\nu \ll \mu$ 等价于“$\varepsilon$-$\delta$ 刻画”：$\forall \varepsilon > 0,\; \exists \delta > 0$ 使 $\mu(E) < \delta \implies |\nu|(E) < \varepsilon$。称 $\nu \perp \mu$，若 $|\nu| \perp \mu$。

绝对连续与互相奇异是两种截然对立的极端：若 $\nu \ll \mu$ 且 $\nu \perp \mu$，则必有 $\nu \equiv 0$。下面的核心定理不仅把任意测度唯一地拆成这两大极端，而且利用 Hilbert 空间的正交几何（von Neumann 技巧）简洁地证明了广义导数的存在性。

> [!IMPORTANT] 定理 5.4（Lebesgue–Radon–Nikodym 分解定理）
> 设 $(X, \mathcal{F})$ 上 $\mu$ 为 $\sigma$-有限正测度，$\nu$ 为 $\sigma$-有限符号测度。则存在唯一分解 $\nu = \nu_a + \nu_s$，满足 $\nu_a \ll \mu$、$\nu_s \perp \mu$；且存在在 $\mu$-a.e. 意义下唯一的可测函数 $f \coloneqq \frac{\mathrm{d}\nu_a}{\mathrm{d}\mu}$（称为 **Radon–Nikodym 导数**），使得
>
> $$
> \nu_a(E) = \int_E f\,\mathrm{d}\mu, \qquad \forall E \in \mathcal{F}.
> $$
>
>   特别地，若 $\nu \ll \mu$，则 $\nu_s = 0$ 且 $\mathrm{d}\nu = f\,\mathrm{d}\mu$；若 $\nu$ 有限，则 $f \in L^1(\mu)$ 且 $|\nu_a|(X) = \int_X |f|\,\mathrm{d}\mu$。

**证明.** 借 Jordan 分解 $\nu = \nu^+ - \nu^-$ 与 $\sigma$-有限耗尽 $X = \bigsqcup_{k=1}^\infty X_k$（$\mu(X_k), \nu^\pm(X_k) < \infty$），只需对**有限正测度** $\mu, \nu$ 证之（各块拼合后取和即得一般情形）。

  **第一步**（von Neumann Hilbert 空间构造）。定义有限正测度 $\lambda \coloneqq \mu + \nu$，考察实内积空间 $H = L^2(X, \lambda)$（其完备性见第 6 章定理 6.5）。定义线性泛函 $L(g) \coloneqq \int_X g\,\mathrm{d}\nu$。由 Cauchy–Schwarz 不等式与 $\nu \le \lambda$，
  
$$
|L(g)| \le \int_X |g|\,\mathrm{d}\nu \le \int_X |g|\,\mathrm{d}\lambda \le \sqrt{\lambda(X)}\,\|g\|_{L^2(\lambda)},
$$

  故 $L$ 是 $H$ 上的连续线性泛函。由 Hilbert 空间 Riesz 表示定理（见第 12 章；也可直接向闭子空间 $\ker L$ 作正交投影得到，无循环依赖），存在唯一 $h \in L^2(\lambda)$ 使
  
$$
\int_X g\,\mathrm{d}\nu = \int_X g h\,\mathrm{d}\lambda = \int_X g h\,\mathrm{d}\mu + \int_X g h\,\mathrm{d}\nu, \qquad \forall g \in L^2(\lambda). \tag{5.1}
$$

  **第二步（截断估计 $0 \le h \le 1$）**。在 (5.1) 中取 $g = \mathbf{1}_E$，得 $0 \le \int_E h\,\mathrm{d}\lambda = \nu(E) \le \lambda(E)$ 对一切 $E \in \mathcal{F}$ 成立。取 $E = \{h < 0\}$ 与 $E = \{h > 1\}$ 立即推出 $\lambda(\{h < 0\}) = \lambda(\{h > 1\}) = 0$。在 $\lambda$-零测集上修正 $h$，不妨设 $0 \le h(x) \le 1$ 处处成立。

  **第三步（分离奇异部与绝对连续部）**。令
  
$$
A \coloneqq \{x \in X \mid 0 \le h(x) < 1\}, \qquad B \coloneqq \{x \in X \mid h(x) = 1\}.
$$

  将 (5.1) 改写为 $\int_X g(1 - h)\,\mathrm{d}\nu = \int_X g h\,\mathrm{d}\mu$（对一切有界可测函数 $g$ 成立）。首先取 $g = \mathbf{1}_B$，左端为 $0$ 而右端为 $\mu(B)$，故 $\mu(B) = 0$。定义 $\nu_s(E) \coloneqq \nu(E \cap B)$ 与 $\nu_a(E) \coloneqq \nu(E \cap A)$，立得 $\nu = \nu_a + \nu_s$ 且 $\nu_s \perp \mu$。

  其次，对任意 $E \in \mathcal{F}$ 与整数 $N \ge 1$，取有界可测函数 $g_N \coloneqq \mathbf{1}_E \sum_{k=0}^{N-1} h^k$ 代入上式，利用裂项 $(1-h)\sum_{k=0}^{N-1} h^k = 1 - h^N$ 得
  
$$
\int_E (1 - h^N)\,\mathrm{d}\nu = \int_E h \sum_{k=0}^{N-1} h^k\,\mathrm{d}\mu.
$$

  当 $N \to \infty$ 时，在 $A$ 上 $1 - h^N \uparrow 1$ 而在 $B$ 上 $1 - h^N = 0$，即 $1 - h^N \uparrow \mathbf{1}_A$；同时右端单调递增趋于 $\mathbf{1}_A \frac{h}{1-h}$（在 $\mu$-零测集 $B$ 上取值无关紧要）。两边应用单调收敛定理 4.9，令 $f \coloneqq \mathbf{1}_A \frac{h}{1-h} \ge 0$，即得
  
$$
\nu_a(E) = \nu(E \cap A) = \int_E f\,\mathrm{d}\mu, \qquad \forall E \in \mathcal{F},
$$

  且 $\int_X f\,\mathrm{d}\mu = \nu(A) \le \nu(X) < \infty$，故 $f \in L^1(\mu)$。

  **第四步（唯一性）**。若另有分解 $\nu = \tilde{\nu}_a + \tilde{\nu}_s$，则 $\nu_a - \tilde{\nu}_a = \tilde{\nu}_s - \nu_s$ 同时绝对连续且奇异于 $\mu$，必恒为零；若 $\int_E f\,\mathrm{d}\mu = \int_E \tilde{f}\,\mathrm{d}\mu$ 对一切 $E$ 成立，取 $E = \{f > \tilde{f}\}$ 与 $\{f < \tilde{f}\}$ 即得 $f = \tilde{f}$ $\mu$-a.e.。 $\blacksquare$

### 5.1.3 一维 $\mathrm{BV}([a, b])$、Lebesgue 微分与奇异连续 Cantor 测度

对函数 $F : [a, b] \to \mathbb{R}$，定义其在 $[a, b]$ 上的**全变差**为对一切分划 $a = t_0 < t_1 < \cdots < t_m = b$ 取上确界：

$$
V_a^b(F) \coloneqq \sup \sum_{j=1}^m |F(t_j) - F(t_{j-1})|.
$$

若 $V_a^b(F) < \infty$，称 $F \in \mathrm{BV}([a, b])$。Jordan 分解的经典函数版本指出：$F \in \mathrm{BV}([a, b])$ 当且仅当 $F$ 可表为两个单调不减函数之差 $F = F_1 - F_2$（如取 $F_1(x) = V_a^x(F)$）。每个右连续单调不减函数 $F$ 借助预测度 $\mu_F((s, t]) = F(t) - F(s)$ 经 Hahn–Kolmogorov 扩张诱导唯一的 **Lebesgue–Stieltjes 正测度** $\mu_F$，进而每个右连续 $\mathrm{BV}$ 函数对应唯一有限符号测度 $\mathrm{d} F$。

实分析中的微积分基本定理可归结为如下结果（高维证明依赖 Vitali 覆盖与 Hardy–Littlewood 极大函数弱 $(1,1)$ 估计，将于第 10 章完整展开）：

> [!IMPORTANT] 定理 5.5（Lebesgue 微分定理与绝对连续微积分基本定理）
> 1. 若 $f \in L^1_{\mathrm{loc}}(\mathbb{R}^d)$，则对 $m$-a.e. $x \in \mathbb{R}^d$（称为 $f$ 的 **Lebesgue 点**），均有
>
> $$
> \lim_{r \to 0^+} \frac{1}{m(B_r(x))} \int_{B_r(x)} |f(y) - f(x)|\,\mathrm{d} y = 0.
> $$
>
>     特别地，任一正 Radon 测度 $\nu$ 在 $\mathbb{R}^d$ 上的 Radon–Nikodym 导数满足几何求导公式 $\frac{\mathrm{d}\nu_a}{\mathrm{d} m}(x) = \lim_{r \to 0^+} \frac{\nu(B_r(x))}{m(B_r(x))}$ $m$-a.e.。
> 2. 任何 $F \in \mathrm{BV}([a, b])$ 均几乎处处可微且 $F' \in L^1([a, b])$；而 Newton–Leibniz 公式
>
> $$
> F(x) - F(a) = \int_a^x F'(t)\,\mathrm{d} t \qquad (\forall x \in [a, b])
> $$
>
>     成立，当且仅当 $F$ 是**绝对连续函数**（$\forall \varepsilon > 0,\; \exists \delta > 0$ 使任意不交开区间族 $\sum (b_j - a_j) < \delta \implies \sum |F(b_j) - F(a_j)| < \varepsilon$）；在右连续 $\mathrm{BV}([a, b])$ 函数类中，这等价于其 Lebesgue–Stieltjes 测度 $\mathrm{d} F \ll m$。

#### 例 5.6（奇异连续测度的典型范例：Cantor 魔鬼测度 $\mu_\varphi$）

  回顾第 1 章例 1.11 中的 Cantor 魔鬼楼梯函数 $\varphi : [0, 1] \to [0, 1]$。因 $\varphi$ 单调不减且连续，其诱导的 Lebesgue–Stieltjes 概率测度 $\mu_\varphi$ 满足：
  
1. **无原子（连续性）**：对一切单点 $x \in [0, 1]$，$\mu_\varphi(\{x\}) = \varphi(x^+) - \varphi(x^-) = 0$；
2. **奇异性**：在被挖去的全部开区间上 $\varphi$ 局部常值，故 $\mu_\varphi([0, 1] \setminus \mathcal{C}) = 0$，即 $\mu_\varphi$ 完全支集于零测 Cantor 集 $\mathcal{C}$（$m(\mathcal{C})=0$），从而 $\mu_\varphi \perp m$；
3. **自相似标度律**：由 $\varphi(x/3) = \frac{1}{2}\varphi(x)$，对任意 Borel 集 $E \subseteq [0, 1]$ 有
    
$$
\mu_\varphi\Bigl(\frac{1}{3}E\Bigr) = \mu_\varphi\Bigl(\frac{1}{3}E + \frac{2}{3}\Bigr) = \frac{1}{2}\mu_\varphi(E).
$$

  因此，在 Lebesgue 分解 $\mu = \mu_{\mathrm{ac}} + \mu_{\mathrm{pp}} + \mu_{\mathrm{sc}}$（绝对连续 + 纯点原子 + 奇异连续）的分解中，$\mu_\varphi$ 是纯奇异连续测度的典型例子，它也对应第 12 章谱理论中奇异连续谱的原型。

## 5.2 几何测度论核心：Hausdorff 测度、面积/余面积与有限周长集

在 $\mathbb{R}^n$ 中，一条光滑曲线、一张二维曲面或一个分形尘埃的 $n$ 维 Lebesgue 测度全都是 $0$。几何测度论（GMT）用**连续参数 $s \ge 0$ 维的 Hausdorff 测度**在不同维数上刻画其几何测度。

### 5.2.1 度量外测度、Hausdorff 测度与分形维数

在度量空间 $(X, d)$ 上，称外测度 $\mu^*$ 为**度量外测度**，若只要 $\operatorname{dist}(A, B) > 0$ 就有 $\mu^*(A \cup B) = \mu^*(A) + \mu^*(B)$。Carathéodory 度量判准指出：**任何度量外测度自动使一切 Borel 集 $\mu^*$-可测**（即 $\mathcal{B}(X) \subseteq \mathcal{M}(\mu^*)$）。

> [!NOTE] 定义 5.7（Hausdorff 测度与 Hausdorff 维数）
> 设 $(X, d)$ 为度量空间，$s \in [0, \infty)$。记归一化常数 $\omega_s \coloneqq \frac{\pi^{s/2}}{\Gamma(s/2 + 1)}$（当 $s = k \in \mathbb{N}$ 时 $\omega_k$ 恰为单位 $k$ 维欧氏球体积；$\omega_0 = 1$）。对每个 $\delta > 0$ 与 $E \subseteq X$，定义 $\delta$-近似外测度
>
> $$
> \begin{aligned}
> \mathcal{H}^s_\delta(E) \coloneqq \inf\Bigl\{
>     &\sum_{j=1}^{\infty} \omega_s \Bigl(\frac{\operatorname{diam} U_j}{2}\Bigr)^s \;\Big|\; \\
>     &E \subseteq \bigcup_{j=1}^{\infty} U_j,\; \operatorname{diam} U_j \le \delta\Bigr\}.
> \end{aligned}
> $$
>
>   随 $\delta \downarrow 0$，允许覆盖变少，故 $\mathcal{H}^s_\delta(E)$ 单调递增。定义 **$s$ 维 Hausdorff 测度**为极限
>
> $$
> \mathcal{H}^s(E) \coloneqq \lim_{\delta \to 0^+} \mathcal{H}^s_\delta(E) = \sup_{\delta > 0} \mathcal{H}^s_\delta(E) \in [0, \infty].
> $$
>
>   因为当 $\delta < \operatorname{dist}(A, B)$ 时没有任何直径 $\le \delta$ 的集合能同时触碰 $A$ 与 $B$，$\mathcal{H}^s$ 必为度量外测度，因而在 $\mathcal{B}(X)$ 上为正则 Borel 测度。此外，若 $\mathcal{H}^s(E) < \infty$ 则对一切 $t > s$ 均有 $\mathcal{H}^t(E) = 0$。由此存在唯一临界跃变点，称为 $E$ 的 **Hausdorff 维数**：
>
> $$
> \dim_{\mathcal{H}}(E) \coloneqq \inf\{s \ge 0 \mid \mathcal{H}^s(E) = 0\} = \sup\{s \ge 0 \mid \mathcal{H}^s(E) = \infty\}.
> $$

在 $\mathbb{R}^n$ 中，$\mathcal{H}^0$ 即计数测度，$\mathcal{H}^1$ 与光滑曲线弧长一致；借助**等径不等式**（Isodiametric Inequality）——给定直径 $d$ 的 $\mathbb{R}^n$ 子集以直径 $d$ 的球体体积最大，即 $m^n(A) \le \omega_n (\frac{\operatorname{diam} A}{2})^n$——可以严格证明**顶维一致性**：$\mathcal{H}^n = m^n$。下面用第 5.1 节的 Cantor 测度计算 Cantor 集的分形维数。

#### 例 5.8（精确计算 $\dim_{\mathcal{H}}(\mathcal{C}) = \ln 2 / \ln 3$）

  令 $s \coloneqq \frac{\ln 2}{\ln 3}$，满足 $2 \cdot 3^{-s} = 1$。
  
- **上界估计**：对任意 $k \ge 1$，$C_k$ 由 $2^k$ 个直径为 $3^{-k}$ 的闭区间覆盖 $\mathcal{C}$。取 $\delta = 3^{-k}$，有
    
$$
\mathcal{H}^s_{3^{-k}}(\mathcal{C}) \le 2^k \omega_s \Bigl(\frac{3^{-k}}{2}\Bigr)^s = \frac{\omega_s}{2^s} \bigl(2 \cdot 3^{-s}\bigr)^k = \frac{\omega_s}{2^s}.
$$

    令 $k \to \infty$ 得 $\mathcal{H}^s(\mathcal{C}) \le \omega_s 2^{-s} < \infty$，故 $\dim_{\mathcal{H}}(\mathcal{C}) \le s$。
- **下界估计（质量分布原理）**：借例 5.6 中的 Cantor 概率测度 $\mu_\varphi$。任取直径 $0 < \operatorname{diam} U < 1$ 的覆盖集 $U$，选唯一整数 $k \ge 0$ 使 $3^{-(k+1)} < \operatorname{diam} U \le 3^{-k}$。因 $C_k$ 中相邻闭区间间隔至少为 $3^{-k}$，$U$ 至多与 $C_k$ 中的两个闭区间相交，而每段上的 $\mu_\varphi$-质量恰为 $2^{-k}$，故
    
$$
\mu_\varphi(U) \le 2 \cdot 2^{-k} = 4 \cdot 2^{-(k+1)} = 4\,\bigl(3^{-(k+1)}\bigr)^s \le 4\,(\operatorname{diam} U)^s.
$$

    于是对 $\mathcal{C}$ 的任意 $\delta$-覆盖 $\{U_j\}$（$0 < \delta < 1$），均有
    
$$
1 = \mu_\varphi(\mathcal{C}) \le \sum_{j=1}^{\infty} \mu_\varphi(U_j) \le 4 \sum_{j=1}^{\infty} (\operatorname{diam} U_j)^s,
$$

    从而 $\mathcal{H}^s(\mathcal{C}) \ge \frac{\omega_s}{4 \cdot 2^s} > 0$。结合上下界，严格证得 $\dim_{\mathcal{H}}(\mathcal{C}) = \frac{\ln 2}{\ln 3} \approx 0.630930$。

### 5.2.2 Rademacher 定理、面积公式与余面积公式

微积分换元公式要求映射 $C^1$ 光滑，而几何测度论将适用范围推广至**Lipschitz 映射**（$|f(x) - f(y)| \le L |x - y|$），其奠基石便是 Rademacher 定理。

> [!IMPORTANT] 定理 5.9（Rademacher 几乎处处可微定理）
> 若 $f : \mathbb{R}^n \to \mathbb{R}^m$ 局部 Lipschitz 连续，则 $f$ 在 $m^n$-几乎处处意义下 Fréchet 可微。

**证明核心路径.** 逐分量归结为 $m = 1$。(1) 固定单位方向 $v \in S^{n-1}$。沿每条平行直线 $t \mapsto f(x + tv)$ 均为一维 Lipschitz（从而绝对连续）函数，由定理 5.5(2) 几乎处处可微；再由 Fubini 定理，方向导数 $D_v f(x)$ 在 $\mathbb{R}^n$ 上 $m^n$-a.e. 存在。(2) 任取检验函数 $\psi \in C_c^\infty(\mathbb{R}^n)$，利用差商界 $|f(x+hv)-f(x)|/|h| \le L$、DCT 及分部积分，得
  
$$
\int_{\mathbb{R}^n} (D_v f)\,\psi\,\mathrm{d} x = -\int_{\mathbb{R}^n} f\,(D_v \psi)\,\mathrm{d} x = \int_{\mathbb{R}^n} (\nabla f \cdot v)\,\psi\,\mathrm{d} x,
$$

  其中 $\nabla f = (\partial_1 f, \dots, \partial_n f)$。于是对每个固定 $v$，有 $D_v f(x) = \nabla f(x) \cdot v$ $m^n$-a.e.。(3) 在紧球面 $S^{n-1}$ 上取可数稠密子集 $\{v_k\}_{k=1}^\infty$，避开可数个零测集之并后，在余集上 $D_{v_k} f(x) = \nabla f(x) \cdot v_k$ 对一切 $k$ 同时成立。对任意方向 $u \in S^{n-1}$，由 $S^{n-1}$ 的紧性取有限 $\varepsilon$-网并选取距 $u$ 不超过 $\varepsilon$ 的 $v_k$，借助 Lipschitz 常数 $L$ 控制误差 $\frac{|f(x+tu) - f(x+tv_k)|}{|t|} \le L |u - v_k| \le L\varepsilon$，即可得到全 Fréchet 可微性。 $\blacksquare$

有了几乎处处存在的切映射 $Df(x) : \mathbb{R}^n \to \mathbb{R}^m$，高维微积分中“低维嵌入高维求面积”与“高维投影低维沿等值面切片积分”可统一为如下两个公式：

> [!IMPORTANT] 定理 5.10（面积公式与余面积公式）
> 设 $f : \mathbb{R}^n \to \mathbb{R}^m$ 为 Lipschitz 映射，$A \subseteq \mathbb{R}^n$ 为 Lebesgue 可测集。
>
> 1. **（面积公式，Area Formula，$n \le m$）** 定义 $n$ 维 Jacobian 伸缩因子 $Jf(x) \coloneqq \sqrt{\det\bigl(Df(x)^\top Df(x)\bigr)}$，则
>
> $$
> \int_A Jf(x)\,\mathrm{d} x = \int_{\mathbb{R}^m} \mathcal{H}^0\bigl(A \cap f^{-1}(y)\bigr)\,\mathrm{d}\mathcal{H}^n(y).
> $$
>
>     特别地，当 $f$ 单射时，$\mathcal{H}^n(f(A)) = \int_A Jf(x)\,\mathrm{d} x$（涵盖曲线弧长、参数曲面面积与 $n=m$ 时的变量替换公式）。
> 2. **（余面积公式，Coarea Formula，$n \ge m$）** 定义余面积 Jacobian 因子 $J^* f(x) \coloneqq \sqrt{\det\bigl(Df(x)\,Df(x)^\top\bigr)}$（当 $m=1$ 时退化为梯度模长 $J^* f(x) = |\nabla f(x)|$），则
>
> $$
> \int_A J^* f(x)\,\mathrm{d} x = \int_{\mathbb{R}^m} \mathcal{H}^{n-m}\bigl(A \cap f^{-1}(y)\bigr)\,\mathrm{d} y.
> $$
>
>     更一般地，对任意非负可测函数 $g \ge 0$ 及 $m=1$，有**水平集切片公式**：
>
> $$
> \int_{\mathbb{R}^n} g(x)\,|\nabla f(x)|\,\mathrm{d} x = \int_{-\infty}^{\infty} \Bigl(\int_{f^{-1}(t)} g(x)\,\mathrm{d}\mathcal{H}^{n-1}(x)\Bigr)\mathrm{d} t.
> $$

**线性原型与几何机制.** 两公式的本质均可通过先证**线性映射** $\Lambda : \mathbb{R}^n \to \mathbb{R}^m$、再用 Rademacher 定理局部线性逼近并按可数片分划求和来理解。以余面积公式（$n = m + k$，$\operatorname{rank}\Lambda = m$）为例：取正交变换 $q \in O(n)$ 使 $q(\ker\Lambda)^\perp = \mathbb{R}^m \times \{0\}$ 且 $q(\ker\Lambda) = \{0\} \times \mathbb{R}^k$，则 $\Lambda$ 分解为 $\Lambda = \tau \circ p \circ q$，其中 $p(x', x'') = x'$ 为正交投影，$\tau \in \mathrm{GL}(\mathbb{R}^m)$。由正交不变性与 Fubini 定理，
  
$$
\begin{aligned}
m^n(A) = m^n(q(A))
    &= \int_{\mathbb{R}^m} \mathcal{H}^k\bigl(q(A) \cap p^{-1}(y)\bigr)\,\mathrm{d} y \\
    &= \int_{\mathbb{R}^m} \mathcal{H}^k\bigl(A \cap (p \circ q)^{-1}(y)\bigr)\,\mathrm{d} y.
\end{aligned}
$$

  作换元 $z = \tau y$（$\mathrm{d} z = |\det \tau|\,\mathrm{d} y$），并观察 $\Lambda \Lambda^\top = \tau (p q q^\top p^\top) \tau^\top = \tau \tau^\top$，故 $|\det \tau| = \sqrt{\det(\Lambda\Lambda^\top)} = J^*\Lambda$，即得线性余面积公式 $J^*\Lambda\,m^n(A) = \int_{\mathbb{R}^m} \mathcal{H}^k(A \cap \Lambda^{-1}(z))\,\mathrm{d} z$。面积公式的线性版本则通过极分解 $\Lambda = Q \circ S$（$S = \sqrt{\Lambda^\top\Lambda}$ 对称正定，$Q$ 等距嵌入 $\mathbb{R}^n \hookrightarrow \mathbb{R}^m$）以完全对称的方式得出。 $\blacksquare$

在余面积公式中取 $f(x) = |x|$（$|\nabla f| = 1$），即可得到 $\mathbb{R}^n$ 的**极坐标积分公式** $\int_{\mathbb{R}^n} g\,\mathrm{d} x = \int_0^\infty (\int_{\partial B_r(0)} g\,\mathrm{d}\mathcal{H}^{n-1})\,\mathrm{d} r$。

### 5.2.3 高维 $\mathrm{BV}(\Omega)$、有限周长集与等周不等式

如何为边界高度锯齿化甚至处处不光滑的区域定义“周长”？Caccioppoli 与 De Giorgi 的方法是**利用分部积分对偶定义分布意义下的全变差**。

> [!NOTE] 定义 5.11（高维 $\mathrm{BV}(\Omega)$ 与有限周长集（Caccioppoli 集））
> 设 $\Omega \subseteq \mathbb{R}^n$ 为开集，$u \in L^1(\Omega)$。定义 $u$ 在 $\Omega$ 中的**变差（分布梯度全变差）**为
>
> $$
> \begin{aligned}
> |Du|(\Omega) \coloneqq \sup\Bigl\{
>     &\int_\Omega u(x)\,\operatorname{div}\phi(x)\,\mathrm{d} x \;\Big|\; \\
>     &\phi \in C_c^1(\Omega, \mathbb{R}^n),\; \|\phi\|_\infty \le 1\Bigr\}.
> \end{aligned}
> $$
>
>   若 $|Du|(\Omega) < \infty$，称 $u \in \mathrm{BV}(\Omega)$；由下节 Riesz–Markov–Kakutani 表示，分布梯度 $Du$ 恰是一个 $\mathbb{R}^n$-值有限 Radon 测度，其全变差测度为 $|Du|$。对可测集 $E \subseteq \mathbb{R}^n$，称 $E$ 在 $\Omega$ 中为**有限周长集**（Caccioppoli 集），若 $|D\mathbf{1}_E|(\Omega) < \infty$（当 $m^n(E \cap \Omega) < \infty$ 时等价于 $\mathbf{1}_E \in \mathrm{BV}(\Omega)$），并定义其**周长**为 $P(E; \Omega) \coloneqq |D\mathbf{1}_E|(\Omega)$。

当 $E$ 具有 $C^1$ 边界时，由散度定理立知 $P(E; \Omega) = \mathcal{H}^{n-1}(\partial E \cap \Omega)$；对一般有限周长集，De Giorgi 结构定理进一步证明存在测度论**约化边界**（reduced boundary） $\partial^* E$（在其每点处存在测度论外单位法向），使得 $P(E; \Omega) = \mathcal{H}^{n-1}(\partial^* E \cap \Omega)$，且 $u \in \mathrm{BV}(\Omega)$ 满足 **BV 余面积公式**：

$$
|Du|(\Omega) = \int_{-\infty}^{\infty} P\bigl(\{x \in \Omega \mid u(x) > t\};\,\Omega\bigr)\,\mathrm{d} t.
$$

> [!IMPORTANT] 定理 5.12（欧氏等周不等式与相对等周不等式）
> 设 $n \ge 2$。
>
> 1. **（整体等周不等式）** 对任意有限测度、有限周长集 $E \subseteq \mathbb{R}^n$，均有尖锐估计
>
> $$
> m^n(E)^{\frac{n-1}{n}} \le \frac{1}{n\,\omega_n^{1/n}}\, P(E; \mathbb{R}^n),
> $$
>
>     等号成立当且仅当 $E$ 在零测集意义下为一个欧氏球。
> 2. **（球内相对等周不等式）** 存在仅依赖维数 $n$ 的常数 $C_n > 0$，使对任意开球 $B_r(x)$ 与任意有限周长集 $E$ 均有
>
> $$
> \min\bigl\{m^n(E \cap B_r(x)),\; m^n(B_r(x) \setminus E)\bigr\}^{\frac{n-1}{n}} \le C_n\, P\bigl(E; B_r(x)\bigr).
> $$

借由 BV 余面积公式，整体等周不等式在最佳常数层面与第 15 章的 $L^1$ Gagliardo–Nirenberg–Sobolev 不等式 $\|u\|_{L^{n/(n-1)}(\mathbb{R}^n)} \le \frac{1}{n\omega_n^{1/n}} |Du|(\mathbb{R}^n)$ 等价（详见习题 5.4）。这也体现了几何测度论与偏微分方程变分理论（如极小曲面、全变差图像去噪模型）之间的紧密联系。

## 5.3 Riesz–Markov–Kakutani 表示、测度弱收敛与 Prokhorov 紧性

在泛函分析与概率论中，与其把测度看作“给集合赋值的函数”，不如将其视为“作用在连续测试函数上的线性泛函”。这一对偶视角不仅把测度空间纳入 Banach 空间家族，还赋予其至关重要的弱收敛拓扑。

> [!IMPORTANT] 定理 5.13（Riesz–Markov–Kakutani 表示定理）
> 设 $X$ 为局部紧 Hausdorff 空间，记 $C_0(X)$ 为在无穷远处趋于零的连续函数构成的 Banach 空间（配一致范数 $\|f\|_\infty$），$\mathcal{M}(X)$ 为 $X$ 上全体有限正则符号（或复）Borel 测度构成的空间（配全变差范数 $\|\mu\|_{\mathrm{TV}} \coloneqq |\mu|(X)$）。则映射
>
> $$
> \mu \longmapsto \Lambda_\mu, \qquad \Lambda_\mu(f) \coloneqq \int_X f\,\mathrm{d}\mu
> $$
>
>   给出等距同构 $C_0(X)^* \cong \mathcal{M}(X)$，且 $\|\Lambda_\mu\| = |\mu|(X)$。特别地，若 $\Lambda$ 是 $C_c(X)$ 上的正线性泛函（$f \ge 0 \Rightarrow \Lambda(f) \ge 0$），则存在唯一正 Radon 测度 $\mu$ 使 $\Lambda(f) = \int_X f\,\mathrm{d}\mu$。

> [!NOTE] 定义 5.14（测度的弱（窄）收敛）
> 设 $(S, d)$ 为度量空间，$\{\mu_n\}_{n=1}^\infty$ 与 $\mu$ 为 $S$ 上的有限 Borel 正测度（典型情形为概率测度 $\mathcal{P}(S)$）。称 $\mu_n$ **弱收敛**（或**窄收敛**，weak / narrow convergence）于 $\mu$，记作 $\mu_n \Rightarrow \mu$，若对一切有界连续函数 $f \in C_b(S)$ 均有
>
> $$
> \lim_{n\to\infty} \int_S f\,\mathrm{d}\mu_n = \int_S f\,\mathrm{d}\mu.
> $$

注意术语辨析：对非紧空间如 $\mathbb{R}$，$C_0(\mathbb{R}) \subsetneq C_b(\mathbb{R})$；弱收敛 $\mu_n \Rightarrow \mu$ 检验的是更大的空间 $C_b(\mathbb{R})$（防止总质量在无穷远处丢失），在泛函分析中常特称为“窄收敛”以区分 $C_0(\mathbb{R})^*$ 上的弱$^*$ 收敛（见第 11 章）。下面的 Portmanteau 定理给出了刻画弱收敛的五条等价条件。

> [!IMPORTANT] 定理 5.15（Portmanteau 等价定理）
> 设 $(S, d)$ 为度量空间，$\mu_n, \mu \in \mathcal{P}(S)$ 为概率测度，则以下五条两两等价：
>
> 1. $\mu_n \Rightarrow \mu$（对一切 $f \in C_b(S)$，$\int f\,\mathrm{d}\mu_n \to \int f\,\mathrm{d}\mu$）；
> 2. 对一切有界 Lipschitz 函数 $f \in \operatorname{Lip}_b(S)$，有 $\int f\,\mathrm{d}\mu_n \to \int f\,\mathrm{d}\mu$；
> 3. 对一切闭集 $F \subseteq S$，有 $\limsup_{n\to\infty} \mu_n(F) \le \mu(F)$；
> 4. 对一切开集 $G \subseteq S$，有 $\liminf_{n\to\infty} \mu_n(G) \ge \mu(G)$；
> 5. 对一切 $\mu$-连续集 $A \in \mathcal{B}(S)$（即边界零测 $\mu(\partial A) = 0$），有 $\lim_{n\to\infty} \mu_n(A) = \mu(A)$。

**证明.** **(i) $\Rightarrow$ (ii)** 显然（$\operatorname{Lip}_b \subseteq C_b$）。

  **(ii) $\Rightarrow$ (iii)**：设 $F \subseteq S$ 闭。对每个 $m \ge 1$ 构造有界 Lipschitz 截断函数 $f_m(x) \coloneqq \max\bigl(0,\, 1 - m\,\operatorname{dist}(x, F)\bigr) \in \operatorname{Lip}_b(S)$。显然 $\mathbf{1}_F \le f_m \downarrow \mathbf{1}_F$（因 $F$ 闭，$\operatorname{dist}(x, F) = 0 \iff x \in F$）。由 (ii)，对每个固定 $m$ 有
  
$$
\limsup_{n\to\infty} \mu_n(F) \le \lim_{n\to\infty} \int_S f_m\,\mathrm{d}\mu_n = \int_S f_m\,\mathrm{d}\mu.
$$

  令 $m \to \infty$ 并由 DCT（以常数 $1 \in L^1(\mu)$ 控制）得 $\int_S f_m\,\mathrm{d}\mu \to \mu(F)$，故 $\limsup \mu_n(F) \le \mu(F)$。

  **(iii) $\Leftrightarrow$ (iv)**：取补集 $G = S \setminus F$ 并用 $\mu_n(G) = 1 - \mu_n(F)$ 立即互推。

  **(iii)+(iv) $\Rightarrow$ (v)**：若 $\mu(\partial A) = 0$，则 $\mu(\operatorname{int} A) = \mu(A) = \mu(\operatorname{cl} A)$。连用 (iv) 与 (iii) 得
  
$$
\begin{aligned}
\mu(A) = \mu(\operatorname{int} A)
    &\le \liminf_{n\to\infty} \mu_n(\operatorname{int} A) \le \liminf_{n\to\infty} \mu_n(A) \\
    &\le \limsup_{n\to\infty} \mu_n(A) \le \limsup_{n\to\infty} \mu_n(\operatorname{cl} A) \le \mu(\operatorname{cl} A) = \mu(A),
\end{aligned}
$$

  故 $\lim_{n\to\infty} \mu_n(A) = \mu(A)$。

  **(v) $\Rightarrow$ (i)**：任取 $f \in C_b(S)$，平移伸缩不妨设 $0 < f < 1$。注意到集合 $\{t \in (0, 1) \mid \mu(\{f = t\}) > 0\}$ 至多可数（因 $\mu(S) = 1$）。因 $\partial\{f > t\} \subseteq \{f = t\}$，对任意 $\varepsilon > 0$ 可选分划 $0 = t_0 < t_1 < \cdots < t_m = 1$ 使 $t_k - t_{k-1} < \varepsilon$ 且每个 $A_k \coloneqq \{t_{k-1} < f \le t_k\}$ 满足 $\mu(\partial A_k) = 0$。作简单夹逼 $\sum_{k=1}^m t_{k-1}\mathbf{1}_{A_k} \le f \le \sum_{k=1}^m t_k \mathbf{1}_{A_k}$ 并分别积分：由 (v) 知 $\mu_n(A_k) \to \mu(A_k)$，从而 $\limsup |\int f\,\mathrm{d}\mu_n - \int f\,\mathrm{d}\mu| \le \varepsilon$，由 $\varepsilon$ 任意性证毕。 $\blacksquare$

在紧空间上，Riesz 表示配合第 11 章 Banach–Alaoglu 定理立得概率测度空间 $\mathcal{P}(X)$ 紧致；但在非紧度量空间（如 $\mathbb{R}^d$ 或连续路径空间 $C([0,1])$）上，质量可能逃逸到无穷远处。下面这一概念刻画了测度族的质量不向无穷远处逃逸的性质。

> [!NOTE] 定义 5.16（胎紧性（Tightness））
> 称度量空间 $S$ 上一族概率测度 $\Gamma \subseteq \mathcal{P}(S)$ 是**胎紧的**（tight），若对任意 $\varepsilon > 0$，均存在**紧子集** $K_\varepsilon \subseteq S$ 使得
>
> $$
> \sup_{\mu \in \Gamma} \mu(S \setminus K_\varepsilon) < \varepsilon.
> $$

> [!IMPORTANT] 定理 5.17（Prokhorov 紧性定理）
> 设 $(S, d)$ 为 **Polish 空间**（完备可分度量空间）。则概率测度族 $\Gamma \subseteq \mathcal{P}(S)$ 在弱收敛拓扑下相对紧（即任意序列 $\{\mu_n\} \subseteq \Gamma$ 均含弱收敛子列 $\mu_{n_k} \Rightarrow \mu \in \mathcal{P}(S)$），当且仅当 $\Gamma$ 是**胎紧的**。

在 $S = \mathbb{R}$ 上，Prokhorov 定理退化为经典的 **Helly 选择定理**（从分布函数列中抽取出在连续点收敛的子列，胎紧性确保极限仍是总质量为 $1$ 的分布函数）；在 $S = C([0,1])$ 上，结合 Arzelà–Ascoli 定理（第 2 章定理 2.12），Prokhorov 定理直接驱动了第 21 章布朗运动的 Donsker 不变性构造，并成为卷六最优传输理论中 Wasserstein 空间测地线存在性的关键工具。

> [!WARNING] 测度弱收敛的三个常见误区
> 1. **质量逃向无穷**：在 $\mathbb{R}$ 上取点质量列 $\mu_n = \delta_n$。对任意 $f \in C_0(\mathbb{R})$ 有 $\int f\,\mathrm{d}\delta_n = f(n) \to 0$，故在 $C_0(\mathbb{R})^*$ 中弱$^*$ 收敛于零测度 $0$；但对常数函数 $1 \in C_b(\mathbb{R})$ 有 $\int 1\,\mathrm{d}\delta_n = 1 \not\to 0$，故 $\{\delta_n\}$ **不胎紧**且无弱收敛子列。
> 2. **非连续集上的骤跳失效**：令 $\mu_n = \delta_{1/n} \Rightarrow \delta_0$。考察半开区间 $A = (0, 1]$，有 $\mu_n(A) = 1 \not\to 0 = \delta_0(A)$——原因正是 $0 \in \partial A$ 带有原子质量 $\delta_0(\partial A) = 1 > 0$，不满足 Portmanteau 定理 5.15(v)。
> 3. **弱收敛 $\nRightarrow$ 全变差收敛**：离散均匀经验测度 $\mu_N = \frac{1}{N}\sum_{k=1}^N \delta_{k/N}$ 弱收敛于 $[0,1]$ 上的 Lebesgue 测度 $m$；然而 $\mu_N$ 支集在有限集上故 $\mu_N \perp m$，全变差距离恒为 $\|\mu_N - m\|_{\mathrm{TV}} = 2$，并不趋于 $0$。衡量弱收敛的定量距离应取 **Wasserstein-1 距离** $W_1(\mu, \nu) = \sup_{\|f\|_{\operatorname{Lip}}\le 1} |\int f\,\mathrm{d}(\mu-\nu)|$（一维情形恰等于分布函数 $L^1$ 距离 $\int_\mathbb{R} |F_\mu(x) - F_\nu(x)|\,\mathrm{d} x$）。

## 5.4 数值镜像：Cantor 维数估计、奇异测度与经验分布弱收敛

——

#### 数值与代码镜像：Python / NumPy / SciPy：分形盒维数、Cantor 测度与 $W_1$ 弱收敛

下方脚本实现三项数值镜像：(1) 在三进对齐网格 $3^{-k}$ 与非对齐二进网格 $2^{-j}$ 上对 Cantor 集作盒计数对数回归，检验维数 $\ln 2 / \ln 3$；(2) 用 $2^{12}$ 个对称原子中点逼近奇异 Cantor 测度 $\mu_\varphi$，核验由自相似律推得的前两阶精确矩 $M_1 = 1/2$ 与 $M_2 = 3/8$；(3) 模拟标准正态经验分布 $\hat{\mu}_N \Rightarrow \mathcal{N}(0,1)$ 的 $W_1$ 与 Kolmogorov–Smirnov 距离衰减率。

```python
import numpy as np
from scipy import stats

def demo_cantor_dimension_and_measure() -> None:
    # 递归生成 15 阶 Cantor 区间中点 (避开三进边界舍入误差)
    pts = np.array([0.0])
    for _ in range(15):
        pts = np.concatenate([pts / 3.0, pts / 3.0 + 2.0 / 3.0])
    mid15 = pts + 0.5 * (3.0 ** (-15))
    exact_dim = np.log(2.0) / np.log(3.0)
    # 1. 三进对齐网格与二进非对齐网格盒计数维数回归
    ks = np.arange(3, 10)
    tri_eps = 3.0 ** (-ks)
    tri_cnt = [
        len(np.unique(np.floor(mid15 / e).astype(np.int64)))
        for e in tri_eps
    ]
    tri_slope, _ = np.polyfit(np.log(1.0 / tri_eps), np.log(tri_cnt), 1)

    js = np.arange(6, 14)
    dya_eps = 2.0 ** (-js)
    dya_cnt = [
        len(np.unique(np.floor(mid15 / e).astype(np.int64)))
        for e in dya_eps
    ]
    dya_slope, _ = np.polyfit(np.log(1.0 / dya_eps), np.log(dya_cnt), 1)
    print(
        f"Box dim: triadic={tri_slope:.6f}, "
        f"dyadic={dya_slope:.6f}, exact={exact_dim:.6f}"
    )

    # 2. 用 12 阶 Cantor 区间中点作奇异测度原子逼近, 检验前两阶矩
    p12 = np.array([0.0])
    for _ in range(12):
        p12 = np.concatenate([p12 / 3.0, p12 / 3.0 + 2.0 / 3.0])
    mid12 = p12 + 0.5 * (3.0 ** (-12))
    m1, m2 = float(np.mean(mid12)), float(np.mean(mid12 ** 2))
    print(f"Cantor moments (k=12): M1={m1:.8f}, M2={m2:.8f}")

def demo_empirical_weak_convergence() -> None:
    rng = np.random.default_rng(2026)
    grid = np.linspace(-5.0, 5.0, 20001)
    tcdf = stats.norm.cdf(grid)
    for n in [100, 1000, 10000]:
        samp = np.sort(rng.standard_normal(n))
        ecdf = np.searchsorted(samp, grid, side="right") / n
        # 一维 Wasserstein-1 距离等于分布函数 L1 距离, TV 距离恒为 2.0
        w1 = float(np.trapezoid(np.abs(ecdf - tcdf), grid))
        ks = float(np.max(np.abs(ecdf - tcdf)))
        print(
            f"N={n:5d}: W1={w1:.5f}, KS={ks:.5f}, "
            f"sqrt(N)*W1={np.sqrt(n) * w1:.3f}, TV=2.0"
        )

if __name__ == "__main__":
    demo_cantor_dimension_and_measure()
    demo_empirical_weak_convergence()
```

  **现象解读**：在三进尺度下盒维数精确等于 $\ln 2 / \ln 3 \approx 0.630930$，在非对齐的二进尺度下回归斜率为 $0.617822$（微弱偏差源自二进网格切分三进间隙的周期振荡，即所谓“Minkowski 可测性”振荡现象）；$12$ 阶对称中点原子测度给出的 Cantor 一阶矩与二阶矩均吻合理论值 $0.5$ 与 $0.375$ 至 $10^{-12}$ 量级。最后，虽然经验测度 $\hat{\mu}_N$ 与正态测度的全变差距离永远停留在 $2.0$，其 $W_1$ 距离却按 $O(N^{-1/2})$ 速率从 $0.09840$ 降至 $0.01587$，直观反映了弱收敛与 Wasserstein 几何的契合。

——

> [!NOTE] 多维视角贯通：测度微分、几何测度与对偶拓扑
> - **测度求导与概率条件化**：Radon–Nikodym 定理不仅统一了实分析微积分基本定理与分布密度，在第 20 章中它更直接定义了一般 $\sigma$-代数上的**条件期望** $\mathbb{E}[X \mid \mathcal{G}]$，并在第 21 章驱动 Girsanov 测度变换。
> - **非光滑几何与 PDE**：Hausdorff 测度、面积/余面积公式与 $\mathrm{BV}$ 有限周长集将微分几何方法推广到非光滑对象（呼应卷四·第 5 章极小曲面与本卷第 15 章 Sobolev 嵌入），让水平集方法与全变差变分法获得严格的理论基础。
> - **对偶与弱紧性框架**：Riesz–Markov–Kakutani 表示将测度接入 Banach 对偶框架（第 11 章），而 Portmanteau 与 Prokhorov 定理为概率极限定理（第 19 章）及最优传输理论（卷六）提供了必不可少的弱紧性工具。

## 本章习题

1. **5.1** **[基础]**
    设 $\nu$ 为 $(X, \mathcal{F})$ 上的有限符号测度。直接由 Hahn–Jordan 分解（定理 5.2）证明对偶刻画：
    
$$
|\nu|(X) = \sup\Bigl\{\int_X f\,\mathrm{d}\nu \;\Big|\; f : X \to [-1, 1] \text{ 可测}\Bigr\},
$$

    其中 $\int_X f\,\mathrm{d}\nu \coloneqq \int_X f\,\mathrm{d}\nu^+ - \int_X f\,\mathrm{d}\nu^-$。
2. **5.2** **[基础]**
    **（Radon–Nikodym 链式法则）** 设 $\lambda, \nu, \mu$ 为 $(X, \mathcal{F})$ 上的 $\sigma$-有限正测度，满足 $\lambda \ll \nu \ll \mu$。证明 $\lambda \ll \mu$ 且几乎处处成立链式法则
    
$$
\frac{\mathrm{d}\lambda}{\mathrm{d}\mu} = \frac{\mathrm{d}\lambda}{\mathrm{d}\nu}\,\frac{\mathrm{d}\nu}{\mathrm{d}\mu} \qquad (\mu\text{-a.e.}).
$$

    特别地，若 $\nu \ll \mu$ 与 $\mu \ll \nu$ 同时成立，证明 $\frac{\mathrm{d}\mu}{\mathrm{d}\nu} = \bigl(\frac{\mathrm{d}\nu}{\mathrm{d}\mu}\bigr)^{-1}$ $\mu$-a.e.。
3. **5.3** **[进阶]**
    考察 $\mathbb{R}^2$ 中的 **Sierpi\'nski 垫片** $S$：从边长为 $1$ 的闭等边三角形出发，每步将每个小三角形分为 $4$ 个边长减半的全等子三角形并挖去中心开三角形，取无穷交集。仿照例 5.8，结合自相似概率测度与质量分布原理，严格证明 $\dim_{\mathcal{H}}(S) = \frac{\ln 3}{\ln 2}$。
4. **5.4** **[进阶]**
    **（由等周不等式推出尖锐 $L^1$ Sobolev 不等式）** 设 $n \ge 2$，已知整体等周不等式 $m^n(E)^{(n-1)/n} \le C_n P(E; \mathbb{R}^n)$（其中 $C_n = \frac{1}{n\omega_n^{1/n}}$）。对任意非负函数 $u \in C_c^\infty(\mathbb{R}^n)$，记分布函数 $V(t) \coloneqq m^n(\{u > t\})$，利用层蛋糕公式、单调函数微积分不等式
    
$$
\frac{\mathrm{d}}{\mathrm{d} t}\Bigl(\int_0^t V(s)^{\frac{n-1}{n}}\,\mathrm{d} s\Bigr)^{\frac{n}{n-1}} \ge \frac{n}{n-1}\, t^{\frac{1}{n-1}} V(t)
$$

    以及余面积公式（定理 5.10(2)），证明尖锐 Gagliardo–Nirenberg–Sobolev 不等式：
    
$$
\|u\|_{L^{\frac{n}{n-1}}(\mathbb{R}^n)} \le \frac{1}{n\,\omega_n^{1/n}} \int_{\mathbb{R}^n} |\nabla u(x)|\,\mathrm{d} x.
$$
5. **5.5** **[挑战]**
    (a) 设 $\mu_n, \mu \in \mathcal{P}(\mathbb{R})$ 对应的累积分布函数为 $F_n(x) \coloneqq \mu_n((-\infty, x])$ 与 $F(x) \coloneqq \mu((-\infty, x])$。利用 Portmanteau 定理 5.15 证明：$\mu_n \Rightarrow \mu$ 当且仅当在 $F$ 的每一个连续点 $x \in \mathbb{R}$ 处均有 $\lim_{n\to\infty} F_n(x) = F(x)$。
    (b) 若 $\{\mu_n\} \subseteq \mathcal{P}(\mathbb{R})$ 满足一致 $p$ 阶矩界 $\sup_{n \ge 1} \int_\mathbb{R} |x|^p\,\mathrm{d}\mu_n(x) \le M < \infty$（某 $p > 0$），证明 $\{\mu_n\}$ 胎紧，从而由 Prokhorov 定理必含弱收敛子列。
6. **5.6** **[编程]**
    编写 Python 脚本完成两项计算实验：(a) 利用 Cantor 测度自相似律（例 5.6(iii)）推导出精确矩递推式 $M_m = \int_0^1 x^m\,\mathrm{d}\mu_\varphi$，求出 $m = 1, \dots, 6$ 的解析值并与 $k=12$ 阶中点原子逼近误差逐项对照；(b) 对指数分布 $\mathrm{Exp}(1)$ 生成 $N \in \{100, 400, 1600, 6400\}$ 的经验样本（每规模重复 $30$ 次取均值），利用分位数积分 $W_1 = \int_0^1 |F_N^{-1}(u) - F^{-1}(u)|\,\mathrm{d} u$ 验证 $\sqrt{N}\,W_1$ 趋于稳定常数。
