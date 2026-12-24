# 第 8 章 根式可解、Kummer 理论、射有限群与实闭域

> [!TIP] 从“能否用根号写出”到“能否写成平方和”
> 第 7 章建立了有限 Galois 扩张的中间域与子群之间的反序对应。本章用这一对应回答几类具体问题：哪些复数可以用直尺圆规作出，哪些多项式方程可以用根式求解，哪些扩张由一个 $n$ 次根生成；随后把对应推广到无限扩张，并用纯代数的方式刻画“与实数域相像”的域。处理方式是一致的：把扩张的性质翻译为群的性质。可作图对应 Galois 闭包的群是 $2$-群，根式可解对应可解群，在基域含 $n$ 次单位根时由 $n$ 次根生成的扩张对应指数整除 $n$ 的交换群，无限扩张的中间域对应射有限群的闭子群，而实闭域恰是绝对 Galois 群为 ${\mathbb{Z}}/2$ 的域。
>
>   在三大试水宇宙中，这些现象各有对应。算术的 ${\mathbb{Q}}(\sqrt d)$：二次域由 $d$ 在 ${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$ 中的类唯一决定，这是 $n = 2$ 的 Kummer 理论；${\mathbb{Q}}(\sqrt d)$ 中范数为 $1$ 的元素都形如 $\beta/\sigma(\beta)$（$\sigma$ 为非平凡自同构），这是 Hilbert 定理 90，它给出二次曲线 $x^2 - dy^2 = 1$ 的有理参数化；${\mathbb{Z}}_p$ 与 $\widehat{{\mathbb{Z}}}$ 作为逆向极限出现在分圆域与有限域的 Galois 群中。几何的 $k[x_1, \dots, x_n]$：特征 $p$ 的函数域 ${\mathbb{F}}_p(t)$ 上方程 $y^p - y = t$ 给出 Kummer 理论无法描述的 $p$ 次循环扩张；实系数非负多项式能否写成平方和，是 Hilbert 第 17 问题。非交换线性的 $M_n(k)$：$n$ 次多项式的 Galois 群经置换矩阵嵌入 $\mathrm{GL}_n(k)$；Hilbert 定理 90 的矩阵形式 $H^1(G, \mathrm{GL}_n(L)) = 1$ 即向量空间的 Galois 下降；“多项式是平方和”等价于某个 Gram 矩阵半正定，这使检验问题可以交给半定规划。

本章约定：$\bar K$ 为域 $K$ 的一个固定代数闭包；$\mu_n(K)$ 为 $K$ 中 $n$ 次单位根构成的群。对可分多项式 $f \in F[x]$，记其分裂域为 $F_f$，Galois 群 $G_f = \operatorname{Gal}(F_f/F)$ 通过它在根集上的作用视为对称群的子群。可解群的定义与基本性质取自第 2.2 节：有限群 $G$ 可解当且仅当存在子群链 $G = G_0 \supset G_1 \supset \cdots \supset G_m = 1$，$G_j \trianglelefteq G_{j-1}$ 且 $G_{j-1}/G_j$ 交换；可解群的子群与商群可解，可解群被可解群的扩张可解；有限可解群的上述链可加细为商因子都是素数阶循环群；$n \ge 5$ 时 $S_n$ 不可解。

## 8.1 尺规作图与根式可解

### 8.1.1 可作图数与 2-幂次判据

把平面等同于 ${\mathbb{C}}$。尺规作图问题因此成为一个关于 ${\mathbb{C}}$ 的子域的问题。

> [!NOTE] 定义 8.1（可作图数）
> 从点集 $\{0, 1\} \subset {\mathbb{C}}$ 出发，反复进行两种操作：过两个已得点作直线；以一个已得点为圆心、以两个已得点之间的距离为半径作圆。把所作直线与圆两两相交（直线与直线、直线与圆、圆与圆）得到的交点加入已得点集。有限步内可以得到的复数称为**可作图数**（constructible number），其全体记为 $\mathcal{C}$。

> [!IMPORTANT] 引理 8.2（作图的代数刻画）
> (1) $\mathcal{C}$ 是 ${\mathbb{C}}$ 的子域，在复共轭下封闭，含 $i$，并且 $z \in \mathcal{C}$ 的两个平方根都属于 $\mathcal{C}$。
>
>   (2) 设 $K \subseteq {\mathbb{C}}$ 是含 $i$ 且在复共轭下封闭的子域。由 $K$ 中的点所确定的直线与圆（圆的半径为 $K$ 中两点间的距离）相交所得的点，都属于某个扩张 $K(\sqrt e)$，其中 $e \in K \cap {\mathbb{R}}$，$e \ge 0$；$K(\sqrt e)$ 仍含 $i$ 且在复共轭下封闭，$[K(\sqrt e) : K] \le 2$。

**证明.** (1) 只需列出所用的初等作图。用垂线与平行线的作法得到点 $i$、一点在坐标轴上的投影与关于实轴的对称点，故 $z \in \mathcal{C}$ 当且仅当 $\operatorname{Re} z, \operatorname{Im} z \in \mathcal{C}$，且 $\bar z \in \mathcal{C}$。加法用平行四边形；正实数的积与商用相似三角形；复数的乘法与求逆按 $(a + bi)(c + di) = (ac - bd) + (ad + bc)i$ 与 $z^{-1} = \bar z/|z|^2$ 化为实数运算。以长为 $1 + r$ 的线段为直径作半圆，在分点处作垂线，得长 $\sqrt r$；对 $z = r e^{i\theta}$ 再作角平分线，得 $\pm\sqrt r\, e^{i\theta/2}$。

  (2) 因 $i \in K$ 且 $K$ 在复共轭下封闭，$K$ 中点的实部与虚部都属于 $K_0 = K \cap {\mathbb{R}}$。过两个 $K$-点的直线有方程 $ax + by + c = 0$（$a, b, c \in K_0$）；圆心为 $K$-点、半径为两个 $K$-点间距离的圆有方程 $(x - u)^2 + (y - v)^2 = s$（$u, v, s \in K_0$）。两直线的交点由 Cramer 法则给出，坐标在 $K_0$ 中。两圆方程相减得到一条直线，故两圆的交点即一圆与一直线的交点；把直线方程代入圆方程，得到 $K_0$ 上的二次方程，交点坐标属于 $K_0(\sqrt e)$，$e \ge 0$ 为其判别式。于是交点 $x + iy \in K(\sqrt e)$；因 $\sqrt e$ 是实数，$K(\sqrt e)$ 在共轭下封闭。 $\blacksquare$

> [!IMPORTANT] 定理 8.3（可作图判据）
> 对 $z \in {\mathbb{C}}$，以下三条等价：
>
> 1. $z$ 可作图；
> 2. 存在子域塔 ${\mathbb{Q}} = K_0 \subset K_1 \subset \cdots \subset K_r \subset {\mathbb{C}}$，$[K_j : K_{j-1}] = 2$，且 $z \in K_r$；
> 3. $z$ 在 ${\mathbb{Q}}$ 上代数，且 ${\mathbb{Q}}(z)$ 在 ${\mathbb{C}}$ 中的 Galois 闭包 $M$ 满足 $[M : {\mathbb{Q}}]$ 是 $2$ 的幂。
>
>   特别地，可作图数 $z$ 的次数 $[{\mathbb{Q}}(z) : {\mathbb{Q}}]$ 是 $2$ 的幂。

**证明.** (1) $\Rightarrow$(2)：$[{\mathbb{Q}}(i) : {\mathbb{Q}}] = 2$。从 $K = {\mathbb{Q}}(i)$ 出发，对作图步数归纳，引理 8.2(2) 表明有限步后所得的点都落在一个从 ${\mathbb{Q}}$ 出发、每步次数 $\le 2$ 的塔的顶端；删去次数为 $1$ 的步骤即得 (2)。

  (2) $\Rightarrow$(3)：特征 $0$ 的二次扩张由平方根生成：若 $[K_j : K_{j-1}] = 2$，取 $\alpha \in K_j \setminus K_{j-1}$，其极小多项式 $x^2 + bx + c$ 给出 $K_j = K_{j-1}(\sqrt{b^2 - 4c})$。设 $L = K_r$，$\sigma_1, \dots, \sigma_s$ 为 $L$ 到 ${\mathbb{C}}$ 的全部嵌入，则 $L$ 的 Galois 闭包 $N$ 是 $\sigma_1(L), \dots, \sigma_s(L)$ 的合成。依次添加 $\sigma_1(\sqrt{e_1}), \dots, \sigma_1(\sqrt{e_r}), \sigma_2(\sqrt{e_1}), \dots, \sigma_s(\sqrt{e_r})$（其中 $K_j = K_{j-1}(\sqrt{e_j})$），每一步添加的元素的平方 $\sigma_k(e_j) \in \sigma_k(K_{j-1})$ 已在前一个域中，故每步次数为 $1$ 或 $2$，$[N : {\mathbb{Q}}]$ 是 $2$ 的幂。$z \in L \subseteq N$ 且 $N/{\mathbb{Q}}$ Galois，故 $M \subseteq N$，$[M : {\mathbb{Q}}]$ 整除 $[N : {\mathbb{Q}}]$。

  (3) $\Rightarrow$(1)：$G = \operatorname{Gal}(M/{\mathbb{Q}})$ 是 $2$-群，故有子群链 $G = H_0 \supset H_1 \supset \cdots \supset H_m = 1$，$[H_{j-1} : H_j] = 2$（有限 $p$-群可解，其合成因子都是 $p$ 阶循环群，第 2.2 节）。不动域 $K_j = M^{H_j}$ 构成每步次数为 $2$ 的塔，且 $K_j = K_{j-1}(\sqrt{e_j})$。由引理 8.2(1) 归纳得 $K_j \subseteq \mathcal{C}$，故 $z \in M \subseteq \mathcal{C}$。最后一句由 $[{\mathbb{Q}}(z) : {\mathbb{Q}}] \mid [M : {\mathbb{Q}}]$ 得到。 $\blacksquare$

> [!IMPORTANT] 推论 8.4（三个古典作图问题）
> (1) 倍立方不可能：$\sqrt[3]{2}$ 的极小多项式 $x^3 - 2$ 由 Eisenstein 判别法不可约，次数 $3$ 不是 $2$ 的幂。(2) $60^\circ$ 角不能三等分：若 $e^{i\pi/9}$ 可作图，则 $y = 2\cos 20^\circ$ 可作图；由 $\cos 3\theta = 4\cos^3\theta - 3\cos\theta$ 得 $y^3 - 3y - 1 = 0$，该多项式无有理根（$\pm 1$ 都不是根），故不可约，次数为 $3$。(3) 化圆为方不可能：它要求 $\sqrt\pi$ 可作图，但由 Lindemann 定理 $\pi$ 是超越数，$\sqrt\pi$ 不是代数数。

> [!IMPORTANT] 定理 8.5（Gauss–Wantzel）
> 正 $n$ 边形（$n \ge 3$）可尺规作图，当且仅当 $\varphi(n)$ 是 $2$ 的幂，当且仅当 $n = 2^k p_1 \cdots p_s$，其中 $p_1, \dots, p_s$ 是互不相同的 Fermat 素数，即形如 $2^{2^m} + 1$ 的素数。

**证明.** 正 $n$ 边形可作图当且仅当 $\zeta_n = e^{2\pi i/n}$ 可作图。由第 7.3 节，分圆多项式 $\Phi_n$ 在 ${\mathbb{Q}}$ 上不可约，${\mathbb{Q}}(\zeta_n)/{\mathbb{Q}}$ 是 $\varphi(n)$ 次 Galois 扩张，它就是 ${\mathbb{Q}}(\zeta_n)$ 的 Galois 闭包。由定理 8.3，$\zeta_n$ 可作图当且仅当 $\varphi(n)$ 是 $2$ 的幂。写 $n = 2^k \prod_{p \text{ 奇}} p^{a_p}$，则 $\varphi(n) = \varphi(2^k)\prod p^{a_p - 1}(p - 1)$，它是 $2$ 的幂当且仅当每个奇素因子 $p$ 满足 $a_p = 1$ 且 $p - 1$ 是 $2$ 的幂。若 $p = 2^m + 1$ 是素数而 $m = rs$，$s > 1$ 为奇数，则 $2^r + 1$ 是 $2^{rs} + 1$ 的真因子，矛盾；故 $m$ 是 $2$ 的幂。 $\blacksquare$

已知的 Fermat 素数只有 $3, 5, 17, 257, 65537$，而 $2^{32} + 1 = 641 \times 6700417$。

> [!WARNING] 次数是 $2$ 的幂并不足以保证可作图
> 定理 8.3 的条件 (3) 针对 Galois 闭包，而不是 ${\mathbb{Q}}(z)$ 本身。$f = x^4 - 4x + 2$ 由 Eisenstein 判别法（$p = 2$）不可约，其根 $\alpha$ 满足 $[{\mathbb{Q}}(\alpha) : {\mathbb{Q}}] = 4$；但例 8.17 将算出 $G_f = S_4$，Galois 闭包的次数为 $24$，故 $\alpha$ 不可作图。用群论可以看得更具体：${\mathbb{Q}}(\alpha)$ 甚至没有二次子域。这样的子域对应 $S_4$ 中包含 $\operatorname{Gal}(F_f/{\mathbb{Q}}(\alpha))$（$\alpha$ 的稳定子群，$6$ 阶）的 $12$ 阶子群，只能是 $A_4$；而 $A_4$ 没有 $6$ 阶子群。障碍由 Galois 群是否为 $2$-群度量，单个元素的次数看不出来。

### 8.1.2 根式扩张与可解 Galois 群

> [!NOTE] 定义 8.6（根式扩张与根式可解）
> 域 $F$ 的有限扩张 $E$ 称为**根式扩张**（radical extension），若存在塔 $F = F_0 \subset F_1 \subset \cdots \subset F_m = E$，$F_j = F_{j-1}(\alpha_j)$，且对某个正整数 $r_j$ 有 $\alpha_j^{r_j} \in F_{j-1}$。多项式 $f \in F[x]$ 称为**根式可解**（solvable by radicals），若 $f$ 的某个分裂域包含于 $F$ 的某个根式扩张。

> [!IMPORTANT] 引理 8.7（分圆扩张与纯方程）
> 设 $\operatorname{char} F \nmid n$。
>   (1) $x^n - 1$ 在 $F$ 上的分裂域为 $F(\zeta)$，$\zeta$ 为本原 $n$ 次单位根，且 $\sigma \mapsto a_\sigma \bmod n$（其中 $\sigma(\zeta) = \zeta^{a_\sigma}$）给出单同态 $\operatorname{Gal}(F(\zeta)/F) \hookrightarrow ({\mathbb{Z}}/n)^\times$；特别地 $\operatorname{Gal}(F(\zeta)/F)$ 交换。
>   (2) 设 $|\mu_n(F)| = n$，$a \in F^\times$，$\alpha^n = a$。则 $F(\alpha)/F$ 是 Galois 扩张，$\sigma \mapsto \sigma(\alpha)/\alpha$ 是单同态 $\operatorname{Gal}(F(\alpha)/F) \hookrightarrow \mu_n(F)$；特别地 $\operatorname{Gal}(F(\alpha)/F)$ 是循环群，阶 $d$ 整除 $n$，且 $\alpha^d \in F$。

**证明.** (1) 见第 7.3 节：$x^n - 1$ 与其导数 $n x^{n-1}$ 互素，故有 $n$ 个不同的根，构成循环群，任一生成元 $\zeta$ 生成分裂域；$\sigma(\zeta)$ 仍为本原根，$\sigma(\zeta) = \zeta^{a_\sigma}$，$\sigma$ 由 $a_\sigma \bmod n$ 决定。

  (2) $x^n - a$ 的根为 $\xi\alpha$（$\xi \in \mu_n(F)$），互不相同且都在 $F(\alpha)$ 中，故 $F(\alpha)$ 是可分多项式的分裂域，为 Galois 扩张。$(\sigma(\alpha)/\alpha)^n = \sigma(a)/a = 1$，故 $\sigma(\alpha)/\alpha \in \mu_n(F)$。因 $\mu_n(F) \subseteq F$ 被 $\sigma$ 固定，
  
$$
\frac{\sigma\tau(\alpha)}{\alpha} = \sigma\Bigl(\frac{\tau(\alpha)}{\alpha}\Bigr)\frac{\sigma(\alpha)}{\alpha} = \frac{\tau(\alpha)}{\alpha} \cdot \frac{\sigma(\alpha)}{\alpha},
$$

  这是同态；$\sigma$ 由 $\sigma(\alpha)$ 决定，故为单射。循环群 $\mu_n(F)$ 的子群是 $d$ 阶循环群 $\mu_d$，于是对一切 $\sigma$ 有 $\sigma(\alpha^d) = \alpha^d$，$\alpha^d \in F$。 $\blacksquare$

> [!IMPORTANT] 引理 8.8（扩大基域）
> 设 $f \in F[x]$ 可分，$F \subseteq F'$。则 $f$ 在 $F'$ 上的 Galois 群同构于 $G_f$ 的一个子群。

**证明.** 设 $E'$ 是 $f$ 在 $F'$ 上的分裂域，$\alpha_1, \dots, \alpha_m$ 为 $f$ 在 $E'$ 中的根，则 $E = F(\alpha_1, \dots, \alpha_m)$ 是 $f$ 在 $F$ 上的分裂域。$\sigma \in \operatorname{Gal}(E'/F')$ 置换诸 $\alpha_i$，故 $\sigma(E) = E$；限制映射 $\operatorname{Gal}(E'/F') \to \operatorname{Gal}(E/F)$ 是同态，且因 $E' = F'(\alpha_1, \dots, \alpha_m)$ 而为单射。 $\blacksquare$

> [!IMPORTANT] 定理 8.9（Galois 根式可解判据）
> 设 $\operatorname{char} F = 0$，$f \in F[x]$（特征 $0$ 时可把 $f$ 换成其无平方因子部分而不改变分裂域，故不妨设 $f$ 可分）。则 $f$ 根式可解当且仅当 $G_f$ 是可解群。

**证明.** **必要性。**设 $F = F_0 \subset \cdots \subset F_m$ 是根式塔，$F_j = F_{j-1}(\alpha_j)$，$\alpha_j^{r_j} \in F_{j-1}$（不妨设 $\alpha_j \ne 0$），且 $F_m$ 含 $f$ 的分裂域 $E$。令 $n = r_1 \cdots r_m$，$\zeta$ 为本原 $n$ 次单位根，$\Omega$ 为 $F_m(\zeta)$ 在 $\bar F$ 中关于 $F$ 的正规闭包（特征 $0$，故 $\Omega/F$ 是有限 Galois 扩张）。设 $\operatorname{Gal}(\Omega/F) = \{\sigma_1, \dots, \sigma_s\}$，则 $\Omega$ 是诸 $\sigma_k(F_m(\zeta)) = F(\zeta, \sigma_k\alpha_1, \dots, \sigma_k\alpha_m)$ 的合成。从 $L_0 = F$ 出发依次添加
  
$$
\zeta;\ \sigma_1\alpha_1, \dots, \sigma_1\alpha_m;\ \sigma_2\alpha_1, \dots;\ \dots;\ \sigma_s\alpha_m,
$$

  得到塔 $F = L_0 \subset L_1 \subset \cdots \subset L_T = \Omega$。$L_1/L_0$ 由引理 8.7(1) 是交换 Galois 扩张。添加 $\sigma_k\alpha_j$ 时，前一个域 $L$ 已含 $\zeta$ 与 $\sigma_k\alpha_1, \dots, \sigma_k\alpha_{j-1}$，从而含 $\sigma_k(F_{j-1})$ 与 $(\sigma_k\alpha_j)^{r_j} = \sigma_k(\alpha_j^{r_j})$；又 $r_j \mid n$，$L$ 含 $r_j$ 个 $r_j$ 次单位根。由引理 8.7(2)，$L(\sigma_k\alpha_j)/L$ 是循环 Galois 扩张。令 $H_t = \operatorname{Gal}(\Omega/L_t)$。对 Galois 扩张 $\Omega/L_{t-1}$ 应用 Galois 基本定理（第 7.2 节）：$L_t/L_{t-1}$ 是 Galois 扩张，故 $H_t \trianglelefteq H_{t-1}$ 且 $H_{t-1}/H_t \cong \operatorname{Gal}(L_t/L_{t-1})$ 交换。于是 $\operatorname{Gal}(\Omega/F) = H_0 \supset \cdots \supset H_T = 1$ 说明 $\operatorname{Gal}(\Omega/F)$ 可解。$E \subseteq \Omega$ 且 $E/F$ 是 Galois 扩张，$G_f \cong \operatorname{Gal}(\Omega/F)/\operatorname{Gal}(\Omega/E)$ 是可解群的商，故可解。

  **充分性。**设 $G_f$ 可解，$E$ 为 $f$ 在 $F$ 上的分裂域，$N = [E : F]$。取本原 $N$ 次单位根 $\zeta$，令 $F' = F(\zeta)$，$E' = E(\zeta)$，后者是 $f$ 在 $F'$ 上的分裂域。由引理 8.8，$H = \operatorname{Gal}(E'/F')$ 同构于 $G_f$ 的子群，故可解且 $|H|$ 整除 $N$。取子群链 $H = H_0 \supset H_1 \supset \cdots \supset H_m = 1$，$H_j \trianglelefteq H_{j-1}$，$H_{j-1}/H_j$ 是 $p_j$ 阶循环群，$p_j$ 为素数，$p_j \mid N$。令 $K_j = (E')^{H_j}$，则 $F' = K_0 \subset \cdots \subset K_m = E'$，$K_j/K_{j-1}$ 是 $p_j$ 次循环扩张，而 $K_{j-1} \supseteq F'$ 含 $\zeta^{N/p_j}$，即含 $p_j$ 个 $p_j$ 次单位根。由第 8.2 节的定理 8.29(2)（其证明只用 Hilbert 定理 90，不依赖本定理），$K_j = K_{j-1}(\beta_j)$，$\beta_j^{p_j} \in K_{j-1}$。连同 $\zeta^N = 1 \in F$，塔 $F \subset F(\zeta) = K_0 \subset \cdots \subset K_m = E'$ 是根式塔，且含 $E$。 $\blacksquare$

> **注 8.10**：特征 $p > 0$ 时定理的表述失效，原因有二：$f$ 可能不可分；更本质的是，$p$ 次循环扩张一般不由 $p$ 次根生成（第 8.2 节 Artin–Schreier 理论），而添加 $p$ 次根得到的是纯不可分扩张。若根式塔中只允许添加 $p \nmid r$ 的 $r$ 次根，并同时允许添加形如 $x^p - x - a$ 的多项式的根，则对可分多项式，定理在特征 $p$ 下依然成立。

### 8.1.3 判别式与三次、四次多项式的 Galois 群

> [!NOTE] 定义 8.11（判别式）
> 设 $f \in F[x]$ 首一、$n$ 次，在分裂域中 $f = \prod_{i=1}^n (x - \alpha_i)$。令 $\Delta(f) = \prod_{i<j}(\alpha_i - \alpha_j)$，称 $D(f) = \Delta(f)^2 = \operatorname{disc}(f)$ 为 $f$ 的**判别式**（discriminant）。$D(f) \ne 0$ 当且仅当 $f$ 可分。常用公式：$D(x^2 + bx + c) = b^2 - 4c$，$D(x^3 + px + q) = -4p^3 - 27q^2$。

> [!IMPORTANT] 命题 8.12（判别式判定 $G_f \subseteq A_n$）
> 设 $f \in F[x]$ 首一可分，$\operatorname{char} F \ne 2$。则对 $\sigma \in G_f$ 有 $\sigma\Delta(f) = \operatorname{sgn}(\sigma)\Delta(f)$；$D(f) \in F$；$G_f \cap A_n$ 的不动域是 $F(\Delta(f))$；因此 $G_f \subseteq A_n$ 当且仅当 $D(f)$ 是 $F$ 中的平方。

**证明.** $\sigma$ 置换诸根，乘积 $\prod_{i<j}(\alpha_{\sigma(i)} - \alpha_{\sigma(j)})$ 与 $\Delta$ 相差的符号恰为 $\sigma$ 的逆序数的奇偶性，即 $\operatorname{sgn}(\sigma)$。平方后 $D$ 被 $G_f$ 固定，由 Galois 基本定理 $D \in F$。因 $\Delta \ne 0$ 且 $\operatorname{char} F \ne 2$，$\Delta \ne -\Delta$，故 $\sigma$ 固定 $\Delta$ 当且仅当 $\sigma \in A_n$，即 $\operatorname{Gal}(F_f/F(\Delta)) = G_f \cap A_n$。最后，$G_f \subseteq A_n$ 当且仅当 $\Delta \in F$；若 $D = c^2$，$c \in F$，则 $\Delta = \pm c \in F$，反之显然。 $\blacksquare$

> [!IMPORTANT] 命题 8.13（不可约与传递性）
> 设 $f \in F[x]$ 可分。则 $f$ 不可约当且仅当 $G_f$ 在 $f$ 的根集上传递。

**证明.** 若 $f$ 不可约，任意两根 $\alpha, \beta$ 有相同极小多项式，$F$-同构 $F(\alpha) \to F(\beta)$，$\alpha \mapsto \beta$ 可延拓为 $F_f$ 的自同构（分裂域的同构延拓，第 7.1 节）。反之，设 $g$ 是 $f$ 的不可约因子，$g(\alpha) = 0$；对 $f$ 的任一根 $\beta = \sigma\alpha$，有 $g(\beta) = \sigma(g(\alpha)) = 0$，故 $f$ 的根都是 $g$ 的根，$f$ 与 $g$ 相伴。 $\blacksquare$

#### 例 8.14（三次多项式）

  设 $\operatorname{char} F \ne 2, 3$，$f$ 为不可约三次多项式。则 $G_f$ 是 $S_3$ 的传递子群，只能是 $A_3$ 或 $S_3$，按 $D(f)$ 是否为平方区分。$x^3 - 3x + 1$ 的判别式为 $81 = 9^2$，Galois 群为 $A_3$；$x^3 + 3x + 1$ 的判别式为 $-135$，Galois 群为 $S_3$。推论 8.4 中的 $y^3 - 3y - 1$（根为 $2\cos 20^\circ$）判别式也是 $81$，其分裂域是 ${\mathbb{Q}}(\zeta_9)$ 的三次子域。

对四次多项式，利用 $S_4$ 的正规子群 $V = \{1, (12)(34), (13)(24), (14)(23)\}$。设 $f = \prod_{i=1}^4 (x - \alpha_i)$ 可分，令

$$
\theta_1 = \alpha_1\alpha_2 + \alpha_3\alpha_4, \quad \theta_2 = \alpha_1\alpha_3 + \alpha_2\alpha_4, \quad \theta_3 = \alpha_1\alpha_4 + \alpha_2\alpha_3,
$$

称 $g(x) = (x - \theta_1)(x - \theta_2)(x - \theta_3)$ 为 $f$ 的**预解三次式**（resolvent cubic）。

> [!IMPORTANT] 引理 8.15（预解三次式）
> (1) $\theta_1 - \theta_2 = (\alpha_1 - \alpha_4)(\alpha_2 - \alpha_3)$，$\theta_1 - \theta_3 = (\alpha_1 - \alpha_3)(\alpha_2 - \alpha_4)$，$\theta_2 - \theta_3 = (\alpha_1 - \alpha_2)(\alpha_3 - \alpha_4)$；故诸 $\theta_i$ 互异且 $D(g) = D(f)$。
>   (2) $S_4$ 通过置换 $\{\theta_1, \theta_2, \theta_3\}$ 作用，核为 $V$；$g \in F[x]$。对 $f = x^4 + bx^3 + cx^2 + dx + e$，
>
> $$
> g = x^3 - cx^2 + (bd - 4e)x - b^2 e + 4ce - d^2.
> $$
>
>   (3) $M = F(\theta_1, \theta_2, \theta_3)$ 是 $g$ 的分裂域，是 $G_f \cap V$ 的不动域，且 $\operatorname{Gal}(M/F) \cong G_f/(G_f \cap V)$。

**证明.** (1) 直接展开验证；六个差 $\alpha_i - \alpha_j$ 各出现一次，平方相乘即 $D(g) = D(f)$。(2) $S_4$ 置换 $\{1,2,3,4\}$ 分成两对的三种方式 $\{12|34\}, \{13|24\}, \{14|23\}$，$\theta_i$ 依次对应之；逐一检查可知固定三种分法的置换恰为 $V$ 的元素。$g$ 的系数是诸 $\alpha_i$ 的对称多项式，属于 $F$；把 $b, c, d, e$ 写成诸 $\alpha_i$ 的初等对称多项式（带符号）后直接展开即得所列表达式，计算从略。(3) 因诸 $\theta_i$ 互异，$\sigma \in G_f$ 固定每个 $\theta_i$ 当且仅当 $\sigma \in V$；由 Galois 基本定理 $\operatorname{Gal}(F_f/M) = G_f \cap V$。$V \trianglelefteq S_4$ 蕴含 $G_f \cap V \trianglelefteq G_f$，故 $M/F$ 是 Galois 扩张，群为商群。 $\blacksquare$

> [!IMPORTANT] 定理 8.16（四次多项式的 Galois 群）
> 设 $\operatorname{char} F \ne 2$，$f \in F[x]$ 为首一不可约可分四次多项式，$g$ 为其预解三次式，$D = D(f)$。则 $G_f$ 由下表决定：
>
>
>
> | $G_f$ | $\|G_f \cap V\|$ | $[M : F]$ | 判别条件 |
| --- | --- | --- | --- |
| $S_4$ | $4$ | $6$ | $g$ 不可约，$D$ 非平方 |
| $A_4$ | $4$ | $3$ | $g$ 不可约，$D$ 为平方 |
| $V$ | $4$ | $1$ | $g$ 在 $F$ 上分裂为一次因子 |
| $D_4$ | $4$ | $2$ | $g$ 恰有一个根在 $F$ 中，$f$ 在 $F(\sqrt D)$ 上不可约 |
| $C_4$ | $2$ | $2$ | $g$ 恰有一个根在 $F$ 中，$f$ 在 $F(\sqrt D)$ 上可约 |

**证明.** 由命题 8.13，$G_f$ 是 $S_4$ 的传递子群，阶被 $4$ 整除。$S_4$ 的传递子群在共轭意义下只有 $S_4, A_4, D_4$（$8$ 阶，即 Sylow $2$-子群）、$C_4$（由 $4$-循环生成）与 $V$。$V$ 是正规 $2$-子群，含于每个 Sylow $2$-子群，故 $D_4 \cap V = V$；而 $\langle (1234) \rangle \cap V = \{1, (13)(24)\}$。由此得表中第二、三列，其中 $[M : F] = [G_f : G_f \cap V]$（引理 8.15(3)）。$g$ 可分（$D(g) = D \ne 0$）。若 $g$ 不可约，$3 \mid [M : F]$，$G_f \in \{S_4, A_4\}$，由命题 8.12 区分。若 $g$ 分裂，$[M:F] = 1$，$G_f = V$。若 $g$ 恰有一个根在 $F$ 中，$[M : F] = 2$，$G_f \in \{D_4, C_4\}$；此时 $g = (x - r)q$，$r \in F$，$q$ 为 $F$ 上不可约二次式，$M$ 是 $q$ 的分裂域；由 $D(g) = D(q)\,q(r)^2$ 且 $q(r) \ne 0$ 得 $M = F(\sqrt{D(q)}) = F(\sqrt{D(g)}) = F(\sqrt D)$。$\operatorname{Gal}(F_f/M) = G_f \cap V$ 在 $D_4$ 情形为 $V$，在根上传递；在 $C_4$ 情形为 $\{1, (13)(24)\}$，不传递。由命题 8.13，前者 $f$ 在 $M$ 上不可约，后者可约。 $\blacksquare$

#### 例 8.17（五类四次多项式）

  (1) $x^4 - 4x + 2$：$g = x^3 - 8x - 16$ 模 $5$ 无根故不可约，$D = -4864$ 非平方，$G_f = S_4$。(2) $x^4 + 8x + 12$：$g = x^3 - 48x - 64$ 无有理根故不可约，$D = 331776 = 576^2$，$G_f = A_4$。(3) $x^4 - 10x^2 + 4$：$g = (x + 10)(x - 4)(x + 4)$，$G_f = V$。(4) $x^4 - 2$：$g = x(x^2 + 8)$，$D = -2048$，$F(\sqrt D) = {\mathbb{Q}}(\sqrt{-2})$，$f$ 在其上不可约，$G_f = D_4$。(5) $x^4 + 4x^2 + 2$：$g = (x - 4)(x^2 - 8)$，$D = 2048$，$F(\sqrt D) = {\mathbb{Q}}(\sqrt 2)$，而 $f = (x^2 + 2 - \sqrt2)(x^2 + 2 + \sqrt 2)$，$G_f = C_4$。

### 8.1.4 不可根式求解的五次方程

> [!IMPORTANT] 命题 8.18
> 设 $p$ 为素数。(1) $S_p$ 由任意一个对换与任意一个 $p$-循环生成。(2) 若 $f \in {\mathbb{Q}}[x]$ 不可约，次数为 $p$，且在 ${\mathbb{C}}$ 中恰有两个非实根，则 $G_f = S_p$。

**证明.** (1) 重新编号使对换为 $(1\,2)$。$p$-循环 $\sigma$ 的某个幂把 $1$ 映到 $2$，因 $p$ 是素数它仍是 $p$-循环；再重新编号使之为 $(1\,2\,\cdots\,p)$。于是 $\sigma^k (1\,2) \sigma^{-k} = (k{+}1\ \ k{+}2)$，这些相邻对换生成 $S_p$。(2) 对根 $\alpha$，$p = [{\mathbb{Q}}(\alpha) : {\mathbb{Q}}]$ 整除 $|G_f|$，由 Cauchy 定理（第 2.1 节）$G_f$ 含 $p$ 阶元，而 $S_p$ 中的 $p$ 阶元只有 $p$-循环。复共轭限制在 ${\mathbb{Q}}_f \subset {\mathbb{C}}$ 上，交换两个非实根而固定其余根，是一个对换。由 (1)，$G_f = S_p$。 $\blacksquare$

#### 例 8.19（$x^5 - 6x + 3$ 不能用根式求解）

  $f = x^5 - 6x + 3$ 由 Eisenstein 判别法（$p = 3$）不可约。$f'(x) = 5x^4 - 6$ 的实零点为 $\pm c$，$c = (6/5)^{1/4} > 1$。由 $c^4 = 6/5$ 得 $f(-c) = 3 + \tfrac{24}{5}c > 0$，$f(c) = 3 - \tfrac{24}{5}c < 0$；$f$ 在 $(-\infty, -c]$ 与 $[c, \infty)$ 上递增、在 $[-c, c]$ 上递减，故恰有三个实根、两个非实根。由命题 8.18，$G_f = S_5$。$S_5$ 不可解（$A_5$ 是单群），由定理 8.9，$f$ 不能用根式求解。与之相符，$D(f) = -1737531 < 0$：实系数多项式的判别式符号为 $(-1)^s$，$2s$ 为非实根个数。

> **注 8.20（一般多项式与模 $p$ 约化）**：
  $S_n$ 置换 $F(X_1, \dots, X_n)$ 的变量，不动域含 $F(s_1, \dots, s_n)$（$s_i$ 为初等对称多项式）；$X_i$ 是 $F(s)$ 上一个 $n$ 次多项式的全部根，扩张次数 $\le n!$，结合 Artin 引理（第 7.2 节）得不动域恰为 $F(s)$。比较超越次数知 $s_i$ 代数无关，故系数为不定元 $t_i$ 的一般 $n$ 次多项式的 Galois 群为 $S_n$，$n \ge 5$ 时没有一般的根式求根公式（Abel–Ruffini）。具体多项式可用 Dedekind 约化定理估计：若 $f \in {\mathbb{Z}}[x]$ 首一且 $p \nmid D(f)$，$f \bmod p$ 分解为次数 $m_1, \dots, m_r$ 的不可约因子之积，则 $G_f$ 含循环型为 $(m_1, \dots, m_r)$ 的置换（证明从略，需要卷六·第 1.3 节的分解群与 Frobenius 元）。例如 $f = x^5 - x - 1$，$D(f) = 2869 = 19 \cdot 151$。模 $5$ 时 $f$ 是 Artin–Schreier 多项式，由第 8.2 节的定理 8.32(1)（$1 \notin \wp({\mathbb{F}}_5) = \{0\}$）不可约，故 $f$ 在 ${\mathbb{Q}}$ 上不可约且 $G_f$ 含 $5$-循环；模 $2$ 时 $f \equiv (x^2 + x + 1)(x^3 + x^2 + 1)$，故 $G_f$ 含型为 $(2,3)$ 的元，其立方是对换。由命题 8.18(1)，$G_f = S_5$。

### 8.1.5 微分 Galois 理论与 Picard–Vessiot 扩张

多项式方程的根式可解性在常微分方程中存在严格的平行理论：用带导子的微分域取代普通域，用齐次线性微分方程取代多项式方程，有限 Galois 群随之升级为线性代数群，而根式可解升级为 Liouville 初等可积性。

> [!NOTE] 定义 8.21（微分域与 Picard–Vessiot 扩张）
> **微分域**（differential field）是配备导子 $\partial \colon K \to K$（满足可加性与 Leibniz 法则 $\partial(ab) = (\partial a)b + a(\partial b)$）的域 $(K, \partial)$，以下设 $\operatorname{char} K = 0$，常记 $a' = \partial a$。子域 $C_K \coloneqq \{c \in K : c' = 0\}$ 称为 $K$ 的**常数域**（field of constants），本小节假定 $C \coloneqq C_K$ 代数闭（如 $K = {\mathbb{C}}(x)$，$\partial = \tfrac{\mathrm{d}}{\mathrm{d}x}$，$C = {\mathbb{C}}$）。
>
>   考虑 $K$ 上的 $n$ 阶齐次线性微分方程 $L(y) = y^{(n)} + a_{n-1}y^{(n-1)} + \cdots + a_0 y = 0$（等价于一阶矩阵系统 $Y' = AY$，$A \in M_n(K)$）。微分域扩张 $E/K$ 称为该方程的 **Picard–Vessiot 扩张**（Picard–Vessiot extension），若：
>
> 1. $E$ 作为微分域由 $L(y) = 0$ 的一组 $C$-线性无关解（基本解系 $y_1, \dots, y_n$，或等价地由满足 $Y' = AY$ 的基本解矩阵 $Y \in \mathrm{GL}_n(E)$ 的矩阵元）在 $K$ 上生成；
> 2. 不引入新常数：$C_E = C_K = C$。
>
>   称 $E$ 的保持 $K$ 且与导子交换的全体域自同构群
>
> $$
> \operatorname{Gal}_\partial(E/K) \coloneqq \{\sigma \in \operatorname{Aut}_K(E) : \sigma \circ \partial = \partial \circ \sigma\}
> $$
>
>   为 $E/K$ 的**微分 Galois 群**（differential Galois group）。

在常数域 $C$ 代数闭时，Picard–Vessiot 扩张存在且在微分 $K$-同构意义下唯一。对任一 $\sigma \in \operatorname{Gal}_\partial(E/K)$ 与基本解矩阵 $Y \in \mathrm{GL}_n(E)$，有 $\sigma(Y)' = \sigma(Y') = A\sigma(Y)$，故 $(Y^{-1}\sigma(Y))' = 0$，从而存在唯一常数矩阵 $M_\sigma \in \mathrm{GL}_n(C)$ 使 $\sigma(Y) = Y M_\sigma$。映射 $\sigma \mapsto M_\sigma$ 将 $\operatorname{Gal}_\partial(E/K)$ 忠实嵌入 $\mathrm{GL}_n(C)$，其像由保持 $Y$ 之矩阵元间全部微分多项式关系的条件刻画，因而是 $C$ 上的**线性代数群**（Zariski 闭子群，见第 15.1 节）。

称微分扩张 $E/K$ 为 **Liouville 扩张**（Liouvillian extension），若 $E$ 含于不引入新常数（$C_{K_m} = C$）的有限塔 $K = K_0 \subset K_1 \subset \cdots \subset K_m$，其中每步 $K_j = K_{j-1}(\alpha_j)$ 满足以下三种情形之一：(a) 求积分（$\alpha_j' \in K_{j-1}$）；(b) 取积分的指数（$\alpha_j'/\alpha_j \in K_{j-1}$）；(c) $\alpha_j$ 在 $K_{j-1}$ 上代数。这正是“用初等积分、指数函数与代数运算求解”的严格表述。

> [!IMPORTANT] 定理 8.22（微分 Galois 基本定理与 Kolchin 可解性判据）
> 设 $E/K$ 为 Picard–Vessiot 扩张（$C_K = C$ 代数闭），$G = \operatorname{Gal}_\partial(E/K) \le \mathrm{GL}_n(C)$。
>
> 1. $H \mapsto E^H$ 与 $M \mapsto \operatorname{Gal}_\partial(E/M)$ 给出 $G$ 的 Zariski 闭子群与微分中间域 $K \subseteq M \subseteq E$ 之间互逆的反序双射；闭子群 $H$ 正规当且仅当 $E^H/K$ 是 Picard–Vessiot 扩张，此时 $\operatorname{Gal}_\partial(E^H/K) \cong G/H$；并且超越次数满足 $\operatorname{tr.deg}_K(E) = \dim G$。
> 2. （**Kolchin 定理**）$E/K$ 含于某个 Liouville 扩张（即方程可由初等积分求解），当且仅当 $G$ 的单位连通分支 $G^\circ$ 是可解线性代数群（等价地，在 $\mathrm{GL}_n(C)$ 中共轭于上三角矩阵群的子群）。

#### 例 8.23（基本微分 Galois 群与 Airy 方程）

  取 $K = {\mathbb{C}}(x)$，$\partial = \tfrac{\mathrm{d}}{\mathrm{d}x}$。
  (1) $y' = y$ 的解 $e^x$ 在 ${\mathbb{C}}(x)$ 上超越，自同构 $e^x \mapsto c e^x$（$c \in {\mathbb{C}}^\times$）给出 $\operatorname{Gal}_\partial({\mathbb{C}}(x, e^x)/{\mathbb{C}}(x)) \cong {\mathbb{G}_m}({\mathbb{C}}) = {\mathbb{C}}^\times$；而 $y' = \tfrac{1}{nx}y$ 的解 $x^{1/n}$ 代数，$\operatorname{Gal}_\partial \cong \mu_n$。
  (2) 非齐次方程 $y' = 1/x$ 对应的二阶齐次线性方程为 $y'' + \tfrac{1}{x}y' = 0$，其基本解系为 $\{1, \ln x\}$；因 $\ln x$ 在 ${\mathbb{C}}(x)$ 上超越，微分自同构 $\ln x \mapsto \ln x + c$（$c \in {\mathbb{C}}$）给出 $\operatorname{Gal}_\partial({\mathbb{C}}(x, \ln x)/{\mathbb{C}}(x)) \cong {\mathbb{G}_a}({\mathbb{C}}) = ({\mathbb{C}}, +)$。${\mathbb{G}_a}$ 与 ${\mathbb{G}_m}$ 可解，恰为 Liouville 塔的基本建筑块（分别平行于 Artin–Schreier 与 Kummer 扩张）。
  (3) **Airy 方程** $y'' - xy = 0$ 的微分 Galois 群 $G$ 恰为 $\mathrm{SL}_2({\mathbb{C}})$。基本解系 $y_1, y_2$ 的 Wronskian $W = y_1 y_2' - y_1' y_2$ 满足 $W' = 0$，故 $W \in {\mathbb{C}}^\times$ 且 $G \le \mathrm{SL}_2({\mathbb{C}})$。若 $G \subsetneq \mathrm{SL}_2({\mathbb{C}})$，则 $\dim G^\circ \le 2$，二维以下的连通代数群皆可解，从而 $G^\circ$ 在解空间中固定一条直线 ${\mathbb{C}} y_1$；由此对数导数 $u = y_1'/y_1$ 落在有限代数扩张 $E^{G^\circ}/{\mathbb{C}}(x)$ 中，并满足 Riccati 方程 $u' + u^2 = x$。在任意有限点 $x_0 \in {\mathbb{C}}$ 处将 $u$ 展为 $t = x - x_0$ 的 Puiseux 级数，比较最低次项可知 $u$ 至多有留数为 $1$ 的简单极点，再比较最低非整数次幂项可知其系数必为零，故 $u$ 在 ${\mathbb{C}}$ 上处处不分歧。由 ${\mathbb{C}}$ 的单连通性，只在 $\infty$ 处可能分歧的有限代数扩张必平凡，遂得 $u \in {\mathbb{C}}(x)$；然而对有理函数 $u$，当 $x \to \infty$ 时 $u' + u^2$ 的次数只能为非负偶数或不大于 $-2$，不可能等于 $1$，矛盾。因此 $G = \mathrm{SL}_2({\mathbb{C}})$ 连通且不可解；由定理 8.22(2)，Airy 函数不能用 Liouville 初等函数与积分表出——这正是五次方程不可根式求解在微分方程领域的对应物。

## 8.2 Hilbert 定理 90、Kummer 与 Artin–Schreier 理论

### 8.2.1 Dedekind 特征标线性无关

> [!IMPORTANT] 定理 8.24（Dedekind）
> (1) 设 $G$ 为群，$L$ 为域，$\chi_1, \dots, \chi_m : G \to L^\times$ 为互不相同的群同态。则它们作为 $G \to L$ 的函数在 $L$ 上线性无关。(2) 因而域 $K$ 到域 $L$ 的互不相同的同态在 $L$ 上线性无关。特别地，若 $L/K$ 是有限 Galois 扩张，则对不全为零的 $c_\sigma \in L$，映射 $\sum_\sigma c_\sigma \sigma : L \to L$ 不恒为零；迹 $\operatorname{Tr}_{L/K} = \sum_\sigma \sigma$ 不恒为零。

**证明.** (1) 对 $m$ 归纳，$m = 1$ 显然。设 $\sum_{i=1}^m a_i \chi_i(x) = 0$ 对一切 $x \in G$ 成立。取 $g \in G$ 使 $\chi_1(g) \ne \chi_2(g)$，以 $gx$ 代 $x$ 得 $\sum_i a_i \chi_i(g)\chi_i(x) = 0$；与原式乘以 $\chi_1(g)$ 相减得 $\sum_{i \ge 2} a_i(\chi_i(g) - \chi_1(g))\chi_i = 0$。由归纳假设诸系数为零，特别地 $a_2 = 0$；再对 $\chi_1, \chi_3, \dots, \chi_m$ 用归纳假设得其余 $a_i = 0$。(2) 对诸同态在 $K^\times$ 上的限制应用 (1)。 $\blacksquare$

### 8.2.2 Hilbert 定理 90

设 $G$ 为有限群，$M$ 为 $G$-模（第 6.1 节）。映射 $f : G \to M$ 称为 **1-上循环**（1-cocycle）或交叉同态，若 $f(\sigma\tau) = f(\sigma) + \sigma f(\tau)$；形如 $\sigma \mapsto \sigma m - m$ 者称为 1-上边缘。$H^1(G, M)$ 是二者之商，与第 6.1 节由 Bar 分解定义的 $H^1$ 一致。对乘法写的 $G$-模 $L^\times$，上循环条件为 $f(\sigma\tau) = f(\sigma)\,\sigma(f(\tau))$，上边缘为 $\sigma \mapsto \sigma(b)/b$。

> [!IMPORTANT] 定理 8.25（Hilbert 定理 90）
> 设 $L/K$ 是有限 Galois 扩张，$G = \operatorname{Gal}(L/K)$。则
>
> $$
> H^1(G, L^\times) = 1, \qquad H^1(G, L) = 0.
> $$

**证明.** **乘法形式。**设 $f$ 是 $G$ 在 $L^\times$ 中的 1-上循环。因诸 $f(\tau) \ne 0$，由定理 8.24(2)，存在 $a \in L$ 使 $b = \sum_{\tau \in G} f(\tau)\,\tau(a) \ne 0$。对 $\sigma \in G$，
  
$$
\sigma(b) = \sum_\tau \sigma(f(\tau))\,\sigma\tau(a) = \sum_\tau f(\sigma)^{-1} f(\sigma\tau)\,\sigma\tau(a) = f(\sigma)^{-1} b,
$$

  因为 $\sigma\tau$ 与 $\tau$ 同样跑遍 $G$。于是 $f(\sigma) = b/\sigma(b) = \sigma(b^{-1})/b^{-1}$ 是上边缘。

  **加法形式。**设 $f$ 是 $G$ 在 $L$ 中的 1-上循环。由定理 8.24(2) 取 $c \in L$ 使 $t = \operatorname{Tr}_{L/K}(c) \ne 0$，令 $b = t^{-1}\sum_\tau f(\tau)\,\tau(c)$。则
  
$$
\sigma(b) = t^{-1}\sum_\tau \bigl(f(\sigma\tau) - f(\sigma)\bigr)\sigma\tau(c) = b - f(\sigma),
$$

  这里用了 $t \in K$ 与 $\sum_\tau \sigma\tau(c) = t$。故 $f(\sigma) = \sigma(-b) - (-b)$。 $\blacksquare$

> [!IMPORTANT] 推论 8.26（循环扩张的 Hilbert 定理 90）
> 设 $L/K$ 是 $n$ 次循环扩张，$\sigma$ 生成 $\operatorname{Gal}(L/K)$。则
>   (1) $\operatorname{N}_{L/K}(a) = 1$ 当且仅当存在 $b \in L^\times$ 使 $a = b/\sigma(b)$；
>   (2) $\operatorname{Tr}_{L/K}(a) = 0$ 当且仅当存在 $b \in L$ 使 $a = b - \sigma(b)$。

**证明.** (1) 充分性：$\operatorname{N}(b/\sigma b) = \prod_i \sigma^i(b)/\prod_i \sigma^{i+1}(b) = 1$。必要性：令 $f(\sigma^i) = a\,\sigma(a)\cdots\sigma^{i-1}(a)$（$0 \le i < n$）。当 $i + k < n$ 时 $f(\sigma^{i+k}) = f(\sigma^i)\,\sigma^i(f(\sigma^k))$ 由定义直接成立；当 $i + k \ge n$ 时，右边是 $\sigma^0(a)\cdots\sigma^{i+k-1}(a)$，利用 $\prod_{j=0}^{n-1}\sigma^j(a) = \operatorname{N}(a) = 1$ 删去前 $n$ 个因子即得 $f(\sigma^{i+k-n})$。故 $f$ 是 1-上循环，由定理 $a = f(\sigma) = \sigma(c)/c$，取 $b = c^{-1}$。(2) 同理，用加法记号。 $\blacksquare$

#### 例 8.27（勾股数的参数化）

  取 $L = {\mathbb{Q}}(i)$，$K = {\mathbb{Q}}$，$\sigma$ 为复共轭。若 $a^2 + b^2 = 1$（$a, b \in {\mathbb{Q}}$），即 $\operatorname{N}(a + bi) = 1$，则存在 $\beta = s + ti \ne 0$ 使
  
$$
a + bi = \frac{s + ti}{s - ti} = \frac{s^2 - t^2}{s^2 + t^2} + \frac{2st}{s^2 + t^2}\, i .
$$

  这给出单位圆上全部有理点的参数化；取 $s, t \in {\mathbb{Z}}$ 并去分母即得勾股数 $(s^2 - t^2, 2st, s^2 + t^2)$ 的经典公式。对一般的 $d$，同样的论证参数化 $x^2 - dy^2 = 1$ 的有理解（习题 8.2）。

> **注 8.28（矩阵形式与 Galois 下降）**：
  定理 8.25 是下述命题在 $n = 1$ 时的情形：对有限 Galois 扩张 $L/K$，非交换上同调集 $H^1(G, \mathrm{GL}_n(L))$ 只含一个元素。等价地，若 $L$-向量空间 $V$ 带有半线性 $G$-作用（$\sigma(cv) = \sigma(c)\sigma(v)$），则自然映射 $L \otimes_K V^G \to V$ 是同构，即 $V$ 有一组 $G$-不变的基。证明从略；单射性用定理 8.24 式的极小关系论证，满射性用映射 $v \mapsto \sum_\sigma \sigma(cv)$ 构造不变向量。这是非交换线性宇宙 $\mathrm{GL}_n$ 中的 Hilbert 定理 90，也是忠实平坦下降（第 12.3 节）在 Galois 扩张情形的原型。

### 8.2.3 Kummer 理论

本小节固定正整数 $n$ 与域 $K$，假设 $\operatorname{char} K \nmid n$ 且 $|\mu_n(K)| = n$，即 $K$ 含本原 $n$ 次单位根 $\zeta$。对 $K^\times$ 的子群 $B$，记 $K(B^{1/n}) \subseteq \bar K$ 为添加所有满足 $\alpha^n \in B$ 的 $\alpha$ 所得的域。

> [!IMPORTANT] 定理 8.29（循环扩张即根式扩张）
> (1) 对 $a \in K^\times$ 与 $\alpha^n = a$，$K(\alpha)/K$ 是循环 Galois 扩张，次数 $d \mid n$，且 $\alpha^d \in K$。
>   (2) 反之，若 $L/K$ 是 $n$ 次循环扩张，则存在 $\alpha \in L$ 使 $L = K(\alpha)$ 且 $\alpha^n \in K$。

**证明.** (1) 即引理 8.7(2)。(2) 设 $\sigma$ 生成 $\operatorname{Gal}(L/K)$。$\zeta \in K$，故 $\operatorname{N}_{L/K}(\zeta) = \zeta^n = 1$。由推论 8.26，存在 $\beta \in L^\times$ 使 $\zeta = \beta/\sigma(\beta)$，即 $\sigma(\beta) = \zeta^{-1}\beta$。于是 $\sigma^i(\beta) = \zeta^{-i}\beta$（$0 \le i < n$）互不相同，$\beta$ 在 $K$ 上有 $n$ 个共轭，$[K(\beta) : K] = n$，$K(\beta) = L$。又 $\sigma(\beta^n) = \zeta^{-n}\beta^n = \beta^n$，故 $\beta^n \in L^G = K$。取 $\alpha = \beta$。 $\blacksquare$

> [!IMPORTANT] 定理 8.30（Kummer 对应）
> 在上述假设下，映射
>
> $$
> L \longmapsto B_L = K^\times \cap L^{\times n}, \qquad B \longmapsto K(B^{1/n})
> $$
>
>   是以下两个集合之间互逆的双射：$\bar K$ 中 Galois 群交换且指数整除 $n$ 的有限 Galois 扩张 $L/K$；满足 $K^{\times n} \subseteq B \subseteq K^\times$ 且 $(B : K^{\times n}) < \infty$ 的子群 $B$。并且配对
>
> $$
> B_L/K^{\times n} \times \operatorname{Gal}(L/K) \to \mu_n, \qquad \langle a, \sigma\rangle = \sigma(\alpha)/\alpha \quad (\alpha^n = a) \tag{8.1}
> $$
>
>   是完全配对，故 $B_L/K^{\times n} \cong \operatorname{Hom}(\operatorname{Gal}(L/K), \mu_n)$，$[L : K] = (B_L : K^{\times n})$。

**证明.** **第一步（配对有定义）。**对 $a \in B_L$，$a$ 的 $n$ 次根彼此相差 $\mu_n \subseteq K$ 中的因子，故都在 $L$ 中。另取 $\alpha' = \xi\alpha$（$\xi \in \mu_n$）不改变 $\sigma(\alpha)/\alpha$；它是 $n$ 次单位根；对 $a$ 可乘（对 $aa'$ 取 $\alpha\alpha'$），对 $\sigma$ 可乘（引理 8.7(2) 的计算）；$a \in K^{\times n}$ 时可取 $\alpha \in K$，配对为 $1$。

  **第二步（$B_L/K^{\times n} \cong \operatorname{Hom}(G, \mu_n)$）。**设 $L/K$ 交换、指数整除 $n$，$G = \operatorname{Gal}(L/K)$，$\kappa(a) = \langle a, \cdot\rangle$。若 $\kappa(a) = 1$，则 $\alpha$ 被 $G$ 固定，$\alpha \in K$，$a \in K^{\times n}$，故 $\kappa$ 单。任取 $\chi \in \operatorname{Hom}(G, \mu_n)$；$G$ 在 $\mu_n \subseteq K$ 上平凡作用，故 $\chi(\sigma\tau) = \chi(\sigma)\sigma(\chi(\tau))$，$\chi$ 是 $L^\times$ 中的 1-上循环。由定理 8.25，$\chi(\sigma) = \sigma(\beta)/\beta$，$\beta \in L^\times$；于是 $\sigma(\beta^n) = \chi(\sigma)^n\beta^n = \beta^n$，$a = \beta^n \in B_L$ 且 $\kappa(a) = \chi$，故 $\kappa$ 满。由有限交换群结构定理（第 5.1 节），$G \cong \bigoplus {\mathbb{Z}}/d_i$，$d_i \mid n$，$|\operatorname{Hom}(G, \mu_n)| = \prod d_i = |G|$，且 $\operatorname{Hom}(G, \mu_n)$ 分离 $G$ 的元素。这给出完全性与 $(B_L : K^{\times n}) = [L : K]$。

  **第三步（$L = K(B_L^{1/n})$）。**显然 $L' = K(B_L^{1/n}) \subseteq L$。若 $\sigma \in \operatorname{Gal}(L/L')$，则 $\sigma$ 固定所有 $\alpha^n \in B_L$ 的 $\alpha$，故对一切 $\chi = \kappa(a)$ 有 $\chi(\sigma) = 1$，从而 $\sigma = 1$，$L' = L$。

  **第四步（$B = B_{K(B^{1/n})}$）。**设 $B/K^{\times n}$ 由 $a_1, \dots, a_r$ 的类生成，$\alpha_i^n = a_i$，则 $L = K(B^{1/n}) = K(\alpha_1, \dots, \alpha_r)$ 是可分多项式 $\prod (x^n - a_i)$ 的分裂域；$\sigma \mapsto (\sigma\alpha_i/\alpha_i)_i$ 把 $G = \operatorname{Gal}(L/K)$ 嵌入 $\mu_n^r$，故 $G$ 交换、指数整除 $n$。显然 $B \subseteq B_L$。配对限制到 $B/K^{\times n} \times G$ 上，右核平凡（固定所有 $\alpha_i$ 的 $\sigma$ 是恒等），故 $G \hookrightarrow \operatorname{Hom}(B/K^{\times n}, \mu_n)$，$|G| \le (B : K^{\times n})$。但第二步给出 $|G| = (B_L : K^{\times n}) \ge (B : K^{\times n})$，故 $B = B_L$。第三、四步说明两个映射互逆。 $\blacksquare$

#### 例 8.31（${\mathbb{Q}}$ 上的二次与多二次扩张）

  取 $K = {\mathbb{Q}}$，$n = 2$。${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$ 是 ${\mathbb{F}}_2$-向量空间，以 $-1$ 与全体素数的类为基。二次扩张一一对应于其中的一维子空间，即无平方因子整数 $d \ne 1$，对应 ${\mathbb{Q}}(\sqrt d)$。$B = \langle 2, 3\rangle{\mathbb{Q}}^{\times 2}$ 对应 ${\mathbb{Q}}(\sqrt 2, \sqrt 3)$，次数 $(B : {\mathbb{Q}}^{\times 2}) = 4$，其三个二次子域 ${\mathbb{Q}}(\sqrt2), {\mathbb{Q}}(\sqrt3), {\mathbb{Q}}(\sqrt6)$ 对应 $B/{\mathbb{Q}}^{\times 2}$ 的三个非零元。对 $n = 3$ 取 $K = {\mathbb{Q}}(\zeta_3) = {\mathbb{Q}}(\sqrt{-3})$：$K(\sqrt[3]{2})/K$ 是 $3$ 次循环扩张；而 ${\mathbb{Q}}(\sqrt[3]{2})/{\mathbb{Q}}$ 甚至不是 Galois 扩张，原因是 $\mu_3 \not\subseteq {\mathbb{Q}}$。

> [!WARNING] 没有单位根时 $x^n - a$ 的不可约性
> 在 $\mu_n \subseteq K$ 的假设下，由定理 8.30，$[K(\sqrt[n]{a}) : K]$ 等于 $a$ 在 $K^\times/K^{\times n}$ 中的类的阶，故 $x^n - a$ 不可约当且仅当此阶为 $n$；由于 $\mu_{n/p} \subseteq K^{\times p}$，这又等价于对每个素数 $p \mid n$ 有 $a \notin K^{p}$。去掉单位根的假设后，后一判据会失效：$-4$ 不是 ${\mathbb{Q}}$ 中的平方，但
>
> $$
> x^4 + 4 = (x^2 + 2x + 2)(x^2 - 2x + 2).
> $$
>
>   一般的正确判据（Capelli 定理）是：$x^n - a$ 在 $K$ 上不可约，当且仅当对每个素数 $p \mid n$ 有 $a \notin K^p$，并且当 $4 \mid n$ 时 $a \notin -4K^4$；$-4 = -4 \cdot 1^4$ 正是被额外排除的情形。出现偏差的原因是 $\mu_n$ 不再是平凡 Galois 模：一般地 $K^\times/K^{\times n} \cong H^1(G_K, \mu_n)$（注 8.44），它只在 $\mu_n \subseteq K$ 时化为 $\operatorname{Hom}(G_K, \mu_n)$；本例中 $\mu_4 \not\subseteq {\mathbb{Q}}$，而 $x^4 + 4$ 的根 $\pm 1 \pm i$ 都落在 ${\mathbb{Q}}(i) = {\mathbb{Q}}(\mu_4)$ 中。

### 8.2.4 Artin–Schreier 理论

设 $\operatorname{char} K = p > 0$。Artin–Schreier 映射 $\wp(x) = x^p - x$ 是 $K$ 的加法自同态，核为 ${\mathbb{F}}_p$。$p$ 次循环扩张在 Kummer 理论中缺席，原因是 $\mu_p(K) = 1$；$\wp$ 承担了 $x \mapsto x^n$ 的角色。

> [!IMPORTANT] 定理 8.32（Artin–Schreier）
> (1) 设 $a \in K$，$f = x^p - x - a$，$\alpha$ 为其在 $\bar K$ 中的根。则 $f$ 的根为 $\alpha + i$（$i \in {\mathbb{F}}_p$），互不相同。若 $a \in \wp(K)$，$f$ 在 $K$ 上分裂；否则 $f$ 不可约，$K(\alpha)/K$ 是 $p$ 次循环扩张，$\operatorname{Gal}(K(\alpha)/K)$ 由 $\alpha \mapsto \alpha + 1$ 生成。
>   (2) 反之，任一 $p$ 次循环扩张 $L/K$ 形如 $L = K(\alpha)$，$\wp(\alpha) \in K$。

**证明.** (1) $\wp(\alpha + i) = \wp(\alpha) + \wp(i) = a$。设 $h \in K[x]$ 是 $f$ 的 $r$ 次首一因子，$0 < r < p$，则 $h = \prod_{i \in S}(x - \alpha - i)$，$|S| = r$，其 $x^{r-1}$ 项系数 $-(r\alpha + \sum_{i \in S} i) \in K$；$r$ 在 ${\mathbb{F}}_p$ 中可逆，故 $\alpha \in K$，$a \in \wp(K)$，$f$ 的根全在 $K$ 中。于是当 $a \notin \wp(K)$ 时 $f$ 不可约；$K(\alpha)$ 含全部根，是 $p$ 次 Galois 扩张，其群为 $p$ 阶循环群，把 $\alpha$ 映到共轭 $\alpha + 1$ 的自同构是生成元。

  (2) 设 $\sigma$ 生成 $\operatorname{Gal}(L/K)$。$\operatorname{Tr}_{L/K}(-1) = -p = 0$，由推论 8.26(2) 有 $\beta \in L$ 使 $-1 = \beta - \sigma(\beta)$，即 $\sigma(\beta) = \beta + 1$。于是 $\beta \notin K$，$[L : K] = p$ 为素数，$L = K(\beta)$；又 $\sigma(\wp(\beta)) = \wp(\beta + 1) = \wp(\beta)$，故 $\wp(\beta) \in K$。 $\blacksquare$

> **注 8.33（加法 Kummer 对应）**：
  与定理 8.30 平行：$\bar K$ 中 Galois 群交换且指数整除 $p$ 的有限 Galois 扩张 $L/K$，一一对应于满足 $\wp(K) \subseteq B \subseteq K$、$(B : \wp(K)) < \infty$ 的加法子群 $B$，$L \mapsto K \cap \wp(L)$，$B \mapsto K(\wp^{-1}(B))$；配对 $(a, \sigma) \mapsto \sigma(\alpha) - \alpha \in {\mathbb{F}}_p$（$\wp(\alpha) = a$）是完全的。证明要点：把定理 8.30 证明中的乘法 Hilbert 定理 90 换成加法形式，$\mu_n$ 换成 ${\mathbb{F}}_p$，$x \mapsto x^n$ 换成 $\wp$，其余步骤平行。

#### 例 8.34（有限域与函数域）

  (1) $K = {\mathbb{F}}_p$：$\wp$ 在 ${\mathbb{F}}_p$ 上恒为零，故对 $a \in {\mathbb{F}}_p^\times$，$x^p - x - a$ 在 ${\mathbb{F}}_p$ 上不可约，分裂域为 ${\mathbb{F}}_{p^p}$。(2) 几何宇宙中的 $K = {\mathbb{F}}_p(t)$：$t \notin \wp(K)$。否则 $t = g^p - g$，$g \in K$；若 $g$ 在 ${\mathbb{P}}^1$ 的某点有 $m \ge 1$ 阶极点，则 $g^p - g$ 在该点有 $pm$ 阶极点，而 $t$ 只在 $\infty$ 处有一阶极点，矛盾；于是 $g$ 无极点而为常数，与 $t$ 非常数矛盾。故 $y^p - y = t$ 定义 ${\mathbb{F}}_p(t)$ 的 $p$ 次循环扩张，即仿射直线的 Artin–Schreier 覆叠；它不由任何 $p$ 次根生成。

## 8.3 无限 Galois 扩张、射有限群与实闭域

### 8.3.1 Krull 拓扑与射有限群

代数扩张 $\Omega/K$（不必有限）称为 Galois 扩张，若它正规且可分。等价地，$\Omega$ 是其有限 Galois 子扩张的并：每个 $\alpha \in \Omega$ 的极小多项式在 $\Omega$ 中的分裂域是有限 Galois 子扩张；反之有限 Galois 扩张之并显然可分且正规。例如 $K$ 的可分闭包 $K^{\mathrm{sep}}$ 是 Galois 扩张，$G_K = \operatorname{Gal}(K^{\mathrm{sep}}/K)$ 称为 $K$ 的**绝对 Galois 群**（absolute Galois group）。

> [!NOTE] 定义 8.35（Krull 拓扑）
> 设 $\Omega/K$ 是 Galois 扩张，$G = \operatorname{Aut}_K(\Omega)$。以 $\{\operatorname{Gal}(\Omega/E) : K \subseteq E \subseteq \Omega,\ [E : K] < \infty\}$ 为单位元的邻域基、以其陪集为开集基所生成的拓扑称为 **Krull 拓扑**（Krull topology）。带此拓扑的 $G$ 记为 $\operatorname{Gal}(\Omega/K)$。直观地说，两个自同构在一个“大”的有限子扩张上一致时相互接近。

> [!NOTE] 定义 8.36（逆向极限与射有限群）
> 设 $(I, \le)$ 为有向集。群的**逆向系统**（inverse system）是一族群 $G_i$ 与同态 $\varphi_{ij} : G_j \to G_i$（$i \le j$），满足 $\varphi_{ii} = \mathrm{id}$，$\varphi_{ij}\varphi_{jk} = \varphi_{ik}$（$i \le j \le k$）。其**逆向极限**（inverse limit）为
>
> $$
> \varprojlim G_i = \Bigl\{ (g_i) \in \prod_{i \in I} G_i : \varphi_{ij}(g_j) = g_i \ (i \le j) \Bigr\},
> $$
>
>   它是范畴 ${\mathbf{Grp}}$ 中的极限（卷一·第 5 章）。当各 $G_i$ 为有限离散群时，赋予 $\prod G_i$ 乘积拓扑及其子空间拓扑；同构于这种逆向极限的拓扑群称为**射有限群**（profinite group）。

#### 例 8.37（$\widehat{{\mathbb{Z}}}$、${\mathbb{Z}}_p$ 与射有限完备化）

  以整除关系为序，$\widehat{{\mathbb{Z}}} = \varprojlim {\mathbb{Z}}/n{\mathbb{Z}}$；${\mathbb{Z}}_p = \varprojlim {\mathbb{Z}}/p^k{\mathbb{Z}}$（与卷六·第 1.3 节的 $p$-进整数环一致），${\mathbb{Z}}_p^\times = \varprojlim ({\mathbb{Z}}/p^k{\mathbb{Z}})^\times$。中国剩余定理 ${\mathbb{Z}}/n \cong \prod_p {\mathbb{Z}}/p^{v_p(n)}$ 与转移映射相容，给出拓扑环同构 $\widehat{{\mathbb{Z}}} \cong \prod_p {\mathbb{Z}}_p$。一般群 $\Gamma$ 的射有限完备化 $\widehat\Gamma = \varprojlim \Gamma/N$（$N$ 跑遍有限指数正规子群）；$\widehat{{\mathbb{Z}}}$ 是 ${\mathbb{Z}}$ 的射有限完备化。

> [!IMPORTANT] 命题 8.38（射有限群的拓扑）
> (1) 有限离散群的逆向极限 $G$ 是紧 Hausdorff、完全不连通的拓扑群，诸投影的核 $U_j = \operatorname{ker}(G \to G_j)$ 构成单位元的开正规子群邻域基。
>   (2) 反之，紧 Hausdorff 且完全不连通的拓扑群是射有限群。

**证明.** (1) $\prod G_i$ 由 Tychonoff 定理紧致且 Hausdorff。若 $(x_i) \notin G$，则有 $i \le j$ 使 $\varphi_{ij}(x_j) \ne x_i$，开集 $\{(y_k) : y_i = x_i, y_j = x_j\}$ 与 $G$ 不交；故 $G$ 闭，从而紧。单位元的基本开邻域只约束有限个坐标 $i_1, \dots, i_r$；取 $j \ge i_1, \dots, i_r$，则 $U_j$ 含于其中。开子群的补集是开陪集之并，故开子群也是闭的；含 $1$ 的连通分支含于每个 $U_j$，而 $\bigcap_j U_j = 1$，由齐性 $G$ 完全不连通。

  (2) 证明要点：在紧 Hausdorff 完全不连通空间中，开闭集构成拓扑基；对含 $1$ 的开闭集 $W$，利用紧性找到开子群 $U \subseteq W$，其有限多个共轭之交是开正规子群。于是开正规子群构成 $1$ 的邻域基，自然映射 $G \to \varprojlim G/U$ 是连续单射且像稠密，由紧性它是同构。 $\blacksquare$

> [!IMPORTANT] 引理 8.39（自同构延拓）
> 设 $\Omega/K$ 是 Galois 扩张，$K \subseteq M \subseteq \Omega$，$\varphi : M \to \Omega$ 为 $K$-嵌入。则 $\varphi$ 可延拓为 $\Omega$ 的 $K$-自同构。

**证明.** 由 Zorn 引理取 $\varphi$ 的极大延拓 $\varphi' : M' \to \Omega$。若 $x \in \Omega \setminus M'$，设 $h$ 为 $x$ 在 $M'$ 上的极小多项式，$g$ 为其在 $K$ 上的极小多项式；$h \mid g$ 故 $\varphi'(h) \mid g$，而 $g$ 在 $\Omega$ 中分裂（正规性），故 $\varphi'(h)$ 在 $\Omega$ 中有根，$\varphi'$ 可延拓到 $M'(x)$，与极大性矛盾。所以 $M' = \Omega$。对 $a \in \Omega$，$\varphi'$ 把 $a$ 的极小多项式在 $\Omega$ 中的有限根集单射地映入自身，从而满射，$a$ 在像中。 $\blacksquare$

> [!IMPORTANT] 命题 8.40（Galois 群是射有限群）
> 设 $\Omega/K$ 是 Galois 扩张，$\mathcal{E}$ 为其有限 Galois 子扩张之集（按包含关系有向）。限制映射给出拓扑群同构 $\operatorname{Gal}(\Omega/K) \xrightarrow{\sim} \varprojlim_{E \in \mathcal{E}} \operatorname{Gal}(E/K)$，且每个限制 $\operatorname{Gal}(\Omega/K) \to \operatorname{Gal}(E/K)$ 是满射。

**证明.** $\mathcal{E}$ 有向，因为两个有限 Galois 扩张的合成仍是有限 Galois 扩张。$\Omega = \bigcup \mathcal{E}$，故 $\sigma$ 由其诸限制决定，映射单。相容族 $(\sigma_E)$ 在 $\Omega = \bigcup E$ 上拼成一个 $K$-自同态，它在每个 $E$ 上是自同构，故为 $\Omega$ 的自同构，映射满。每个有限子扩张含于其 Galois 闭包，故 $\{\operatorname{Gal}(\Omega/E) : E \in \mathcal{E}\}$ 已构成 Krull 拓扑的邻域基，它恰是逆向极限中投影之核的原像，因此映射是同胚。限制映射的满射性由引理 8.39 得到。 $\blacksquare$

### 8.3.2 无限 Galois 基本定理与两个典型例子

> [!IMPORTANT] 定理 8.41（无限 Galois 基本定理）
> 设 $\Omega/K$ 是 Galois 扩张，$G = \operatorname{Gal}(\Omega/K)$。
>
> 1. 对中间域 $M$，$\operatorname{Gal}(\Omega/M)$ 是 $G$ 的闭子群，且 $\Omega^{\operatorname{Gal}(\Omega/M)} = M$。
> 2. 对任意子群 $H \subseteq G$，$\operatorname{Gal}(\Omega/\Omega^H) = \overline{H}$（闭包）。
> 3. 因此 $H \mapsto \Omega^H$ 与 $M \mapsto \operatorname{Gal}(\Omega/M)$ 是闭子群集与中间域集之间互逆的反序双射；$H$ 为开子群当且仅当 $[\Omega^H : K] < \infty$，此时 $(G : H) = [\Omega^H : K]$；闭子群 $H$ 正规当且仅当 $\Omega^H/K$ 是 Galois 扩张，此时 $\operatorname{Gal}(\Omega^H/K) \cong G/H$（拓扑群同构）。

**证明.** (1) $\operatorname{Gal}(\Omega/M) = \bigcap_S \operatorname{Gal}(\Omega/K(S))$，$S$ 跑遍 $M$ 的有限子集；每个 $\operatorname{Gal}(\Omega/K(S))$ 是开子群，从而闭，交集闭。若 $x \in \Omega \setminus M$，$x$ 在 $M$ 上的极小多项式次数 $\ge 2$，因 $\Omega/K$ 正规可分，它在 $\Omega$ 中另有根 $y \ne x$；$M$-嵌入 $M(x) \to \Omega$，$x \mapsto y$ 由引理 8.39 延拓为 $\sigma \in \operatorname{Gal}(\Omega/M)$，$\sigma(x) \ne x$。

  (2) $\operatorname{Gal}(\Omega/\Omega^H)$ 由 (1) 是含 $H$ 的闭子群，故含 $\overline H$。反之设 $\sigma \notin \overline H$，则有有限 Galois 子扩张 $E$ 使 $\sigma\operatorname{Gal}(\Omega/E) \cap H = \varnothing$。记 $\pi : G \to \operatorname{Gal}(E/K)$ 为限制，则 $\pi(\sigma) \notin \pi(H)$。由有限 Galois 理论，$\pi(H) = \operatorname{Gal}(E/E^{\pi(H)})$，故存在 $y \in E^{\pi(H)}$ 使 $\sigma(y) \ne y$；而 $H$ 经 $\pi$ 作用于 $E$，故 $y \in \Omega^H$，$\sigma \notin \operatorname{Gal}(\Omega/\Omega^H)$。

  (3) 双射由 (1)(2) 得到。若 $[M : K] < \infty$，$\operatorname{Gal}(\Omega/M)$ 由定义是开子群；由引理 8.39，$\sigma \mapsto \sigma|_M$ 诱导双射 $G/\operatorname{Gal}(\Omega/M) \to \operatorname{Hom}_K(M, \Omega)$，后者有 $[M : K]$ 个元素。若 $H$ 开，它含某个 $\operatorname{Gal}(\Omega/E)$，$[E : K] < \infty$，于是 $\Omega^H \subseteq E$ 有限。由 $\operatorname{Gal}(\Omega/\sigma M) = \sigma\operatorname{Gal}(\Omega/M)\sigma^{-1}$，$H$ 正规当且仅当 $M = \Omega^H$ 在一切 $\sigma \in G$ 下稳定；由引理 8.39，这等价于 $M$ 含其元素的全部共轭，即 $M/K$ 正规（可分性自动成立）。此时限制 $G \to \operatorname{Gal}(M/K)$ 连续、满（引理 8.39）、核为 $H$；$G/H$ 紧而 $\operatorname{Gal}(M/K)$ Hausdorff，连续双射是同胚。 $\blacksquare$

#### 例 8.42（$\operatorname{Gal}(\overline{{\mathbb{F}}}_q/{\mathbb{F}}_q) \cong \widehat{{\mathbb{Z}}}$）

  由第 7.3 节，$\overline{{\mathbb{F}}}_q$ 的有限子扩张恰为 ${\mathbb{F}}_{q^n}$，${\mathbb{F}}_{q^m} \subseteq {\mathbb{F}}_{q^n}$ 当且仅当 $m \mid n$，且 $\operatorname{Gal}({\mathbb{F}}_{q^n}/{\mathbb{F}}_q) \cong {\mathbb{Z}}/n$，$\operatorname{Frob} : x \mapsto x^q$ 对应 $1$；限制映射对应约化 ${\mathbb{Z}}/n \to {\mathbb{Z}}/m$。由命题 8.40，$\operatorname{Gal}(\overline{{\mathbb{F}}}_q/{\mathbb{F}}_q) \cong \varprojlim {\mathbb{Z}}/n = \widehat{{\mathbb{Z}}}$，$\operatorname{Frob} \mapsto 1$。$\widehat{{\mathbb{Z}}}$ 的开子群为 $n\widehat{{\mathbb{Z}}}$，对应 ${\mathbb{F}}_{q^n}$；$\widehat{{\mathbb{Z}}} \cong \prod_\ell {\mathbb{Z}}_\ell$ 中的闭子群 $\prod_{\ell' \ne \ell}{\mathbb{Z}}_{\ell'}$ 对应 $\bigcup_k {\mathbb{F}}_{q^{\ell^k}}$（习题 8.4）。

> [!WARNING] 非闭子群：Galois 对应只对闭子群成立
> 在 $\widehat{{\mathbb{Z}}} = \operatorname{Gal}(\overline{{\mathbb{F}}}_q/{\mathbb{F}}_q)$ 中，$\operatorname{Frob}$ 生成的子群 ${\mathbb{Z}}$ 是稠密的：它在每个有限商 ${\mathbb{Z}}/n$ 上满射。故 $\overline{{\mathbb{Z}}} = \widehat{{\mathbb{Z}}}$，${\mathbb{Z}}$ 的不动域与 $\widehat{{\mathbb{Z}}}$ 的不动域同为 ${\mathbb{F}}_q$；但 ${\mathbb{Z}} \ne \widehat{{\mathbb{Z}}}$（后者不可数）。把有限情形的“子群 $\leftrightarrow$ 中间域”照搬到无限扩张是错误的，偏差恰由闭包 $\overline H$ 度量。更进一步，有限指数子群也未必是开子群。在 $\widehat{{\mathbb{Z}}}$ 中不会出现这种情形：指数为 $n$ 的子群含 $n\widehat{{\mathbb{Z}}}$，因而是开的。但 $\operatorname{Gal}({\mathbb{Q}}(\sqrt{-1}, \sqrt2, \sqrt3, \sqrt5, \dots)/{\mathbb{Q}})$ 同构于以 $-1$ 与全体素数为指标的 ${\mathbb{Z}}/2$ 的直积，含稠密子群 $\bigoplus {\mathbb{Z}}/2$；借助 Zorn 引理可取包含它的指数为 $2$ 的子群，它不是闭的，不对应任何二次域。

#### 例 8.43（分圆特征标 $\operatorname{Gal}({\mathbb{Q}}(\zeta_{p^\infty})/{\mathbb{Q}}) \cong {\mathbb{Z}}_p^\times$）

  令 ${\mathbb{Q}}(\zeta_{p^\infty}) = \bigcup_k {\mathbb{Q}}(\zeta_{p^k})$，$\zeta_{p^k} = e^{2\pi i/p^k}$，则 $\zeta_{p^k}^p = \zeta_{p^{k-1}}$。由第 7.3 节，$\operatorname{Gal}({\mathbb{Q}}(\zeta_{p^k})/{\mathbb{Q}}) \cong ({\mathbb{Z}}/p^k)^\times$，$\sigma(\zeta_{p^k}) = \zeta_{p^k}^{a}$；它与限制及约化 $({\mathbb{Z}}/p^k)^\times \to ({\mathbb{Z}}/p^{k-1})^\times$ 相容。诸 ${\mathbb{Q}}(\zeta_{p^k})$ 在全体有限子扩张中共尾，由命题 8.40 取逆向极限得拓扑群同构
  
$$
\chi : \operatorname{Gal}({\mathbb{Q}}(\zeta_{p^\infty})/{\mathbb{Q}}) \xrightarrow{\sim} {\mathbb{Z}}_p^\times, \qquad \sigma(\zeta) = \zeta^{\chi(\sigma)} \ (\zeta \in \mu_{p^\infty}),
$$

  称为**分圆特征标**（cyclotomic character）。$p$ 为奇素数时 ${\mathbb{Z}}_p^\times \cong {\mathbb{Z}}/(p-1) \times {\mathbb{Z}}_p$（习题 8.5），${\mathbb{Q}}(\zeta_{p^\infty})$ 含唯一的子域 ${\mathbb{Q}}_\infty$ 使 $\operatorname{Gal}({\mathbb{Q}}_\infty/{\mathbb{Q}}) \cong {\mathbb{Z}}_p$。一般地，连续同态 $\operatorname{Gal}({\overline{\mathbb{Q}}}/{\mathbb{Q}}) \to \mathrm{GL}_n({\mathbb{Z}}_\ell)$ 称为 $\ell$-进 Galois 表示，$\chi$（与限制映射复合）是 $n = 1$、$\ell = p$ 的情形；第 13.3、18.3 节由平展上同调与椭圆曲线的挠点构造高维的例子。把所有分圆域合在一起，$\operatorname{Gal}({\mathbb{Q}}^{\mathrm{ab}}/{\mathbb{Q}}) \cong \widehat{{\mathbb{Z}}}^\times$，其中 ${\mathbb{Q}}^{\mathrm{ab}} = \bigcup_n {\mathbb{Q}}(\zeta_n)$ 由 Kronecker–Weber 定理是 ${\mathbb{Q}}$ 的最大交换扩张（陈述，见卷六·第 1.3 节）。

> **注 8.44（射有限群的上同调与 Kummer 理论）**：
  对射有限群 $G$ 与离散 $G$-模 $M$（每个元素的稳定子群为开子群），用连续上链定义 $H^r(G, M)$；可以证明 $H^r(G, M) = \varinjlim_U H^r(G/U, M^U)$，$U$ 跑遍开正规子群，右边是第 6.1 节的有限群上同调经膨胀映射构成的正向极限。取极限，定理 8.25 给出 $H^1(G_K, (K^{\mathrm{sep}})^\times) = 1$。当 $\operatorname{char} K \nmid n$ 时，正合列 $1 \to \mu_n \to (K^{\mathrm{sep}})^\times \xrightarrow{x^n} (K^{\mathrm{sep}})^\times \to 1$ 的长正合列给出
  
$$
K^\times/K^{\times n} \cong H^1(G_K, \mu_n),
$$

  它不要求 $\mu_n \subseteq K$；当 $\mu_n \subseteq K$ 时右边为 $\operatorname{Hom}_{\mathrm{cont}}(G_K, \mu_n)$，即定理 8.30。同样 $K/\wp(K) \cong H^1(G_K, {\mathbb{F}}_p)$ 是 Artin–Schreier 理论的上同调形式。

### 8.3.3 有序域与 Artin–Schreier 实闭域理论

> [!NOTE] 定义 8.45（序与形式实域）
> 域 $K$ 的一个**序**（ordering）由**正锥**（positive cone）$P \subseteq K$ 给出：$P + P \subseteq P$，$PP \subseteq P$，且 $K = P \sqcup \{0\} \sqcup (-P)$；令 $a < b$ 当且仅当 $b - a \in P$。若 $-1$ 不能写成 $K$ 中的平方和，则称 $K$ 为**形式实域**（formally real field）。记 $\Sigma K^2$ 为 $K$ 中平方和之集。

有序域是形式实域：平方非负，$-1 < 0$。形式实域特征为 $0$（否则 $-1 = 1 + \cdots + 1$ 是平方和）。${\mathbb{Q}}$ 只有一个序；${\mathbb{Q}}(\sqrt 2)$ 有两个序，分别来自两个嵌入 ${\mathbb{Q}}(\sqrt2) \hookrightarrow {\mathbb{R}}$；${\mathbb{R}}(t)$ 有无穷多个序，例如令 $t$ 大于一切实数，或令 $t$ 为正无穷小。${\mathbb{F}}_p$ 与 ${\mathbb{C}}$ 不是形式实域。

> [!IMPORTANT] 定理 8.46（Artin–Schreier 序定理）
> (1) 形式实域有序。(2) 设 $K$ 形式实，$a \in K^\times$，则 $a$ 在 $K$ 的每个序下为正，当且仅当 $a \in \Sigma K^2$。

**证明.** 称 $T \subseteq K$ 为**预序**（preordering），若 $T + T \subseteq T$，$TT \subseteq T$，$K^2 \subseteq T$，$-1 \notin T$。$K$ 形式实当且仅当 $\Sigma K^2$ 是预序。

  **断言：**若 $T$ 是预序且 $a \notin T$，则 $T - aT = \{t_1 - a t_2\}$ 是预序。对加法封闭显然；$(t_1 - at_2)(s_1 - as_2) = (t_1s_1 + a^2t_2s_2) - a(t_1s_2 + t_2s_1)$，故对乘法封闭；若 $-1 = t_1 - at_2$，则 $t_2 \ne 0$（否则 $-1 \in T$），$a = (1 + t_1)t_2 \cdot (t_2^{-1})^2 \in T$，矛盾。

  (1) 预序之链的并是预序，由 Zorn 引理存在包含 $\Sigma K^2$ 的极大预序 $T$。由断言与极大性，$a \notin T$ 蕴含 $-a \in T$，即 $T \cup (-T) = K$。若 $t, -t \in T$ 且 $t \ne 0$，则 $-1 = (-t)\,t\,(t^{-1})^2 \in T$，矛盾；故 $P = T \setminus \{0\}$ 满足 $P \cap (-P) = \varnothing$。若 $t_1 + t_2 = 0$，$t_1, t_2 \in P$，则 $t_2 = -t_1$，同样矛盾，故 $P + P \subseteq P$；$PP \subseteq P$ 因域无零因子。$P$ 是正锥。

  (2) 平方和在每个序下非负，非零者为正。反之若 $a \notin \Sigma K^2$，由断言 $\Sigma K^2 - a\Sigma K^2$ 是预序，按 (1) 的论证扩充为序的正锥 $P \cup \{0\}$，它含 $-a$，故在此序下 $a < 0$。 $\blacksquare$

> [!NOTE] 定义 8.47（实闭域）
> 形式实域 $R$ 称为**实闭域**（real closed field），若它没有真的形式实代数扩张。

> [!IMPORTANT] 定理 8.48（Artin–Schreier 实闭域刻画）
> 对域 $R$，以下三条等价：
>
> 1. $R$ 是实闭域；
> 2. $R$ 有一个序，其正锥恰为 $R^{\times 2}$，且 $R[x]$ 中每个奇数次多项式在 $R$ 中有根；
> 3. $-1$ 不是 $R$ 中的平方，且 $R(\sqrt{-1})$ 代数闭。
>
>   此时 $R$ 的序唯一，正元素恰为非零平方，$\operatorname{Gal}(\bar R/R) \cong {\mathbb{Z}}/2$。

**证明.** (1) $\Rightarrow$(2)：**第一步。**若 $a \in R^\times$ 不是平方，则 $R(\sqrt a)$ 是真代数扩张，不是形式实域：$-1 = \sum (x_i + y_i\sqrt a)^2$，比较基 $1, \sqrt a$ 的系数得 $-1 = \sum x_i^2 + a\sum y_i^2$。$s = \sum y_i^2 \ne 0$（否则 $-1 \in \Sigma R^2$），于是 $-a = (1 + \sum x_i^2)s \cdot (s^{-1})^2 \in \Sigma R^2$。**第二步。**若 $c \in \Sigma R^2$ 非零且不是平方，由第一步 $-c \in \Sigma R^2$，则 $-1 = (-c)c(c^{-1})^2 \in \Sigma R^2$，矛盾；故 $\Sigma R^2 = R^2$。结合第一步，对 $a \in R^\times$，$a$ 与 $-a$ 中至少一个是平方；二者不能都是平方，否则 $-1 = (-a)/a$ 是平方。于是 $P = R^{\times 2}$ 对乘法封闭，对加法封闭（$\Sigma R^2 = R^2$，且非零平方之和非零），$R^\times = P \sqcup (-P)$，$P$ 是正锥。任一序的正锥含所有非零平方，故等于 $P$，序唯一。**第三步。**对奇数 $n$ 归纳证明 $n$ 次多项式有根。设 $n > 1$，$f$ 无根；$f$ 有奇数次不可约因子，若其次数 $< n$ 由归纳有根，故可设 $f$ 不可约。$R[x]/(f)$ 是 $n$ 次真扩张，不是形式实域，故 $-1 = \sum g_i^2 + hf$，$\deg g_i \le n - 1$。设 $m = \max \deg g_i$；$\sum g_i^2$ 的 $x^{2m}$ 项系数是若干非零元的平方和，在形式实域中非零，故 $\deg \sum g_i^2 = 2m$。若 $m = 0$，则 $hf$ 为常数，$h = 0$，$-1 \in \Sigma R^2$，矛盾；故 $\deg(hf) = 2m$，$\deg h = 2m - n$ 为奇数且 $\le n - 2$。由归纳 $h$ 有根 $c$，代入得 $-1 = \sum g_i(c)^2$，矛盾。

  (2) $\Rightarrow$(3)：$-1 < 0$ 不是平方。令 $C = R(i)$，$i^2 = -1$。对 $a + bi \in C$，令 $r = \sqrt{a^2 + b^2} \ge |a|$，$c = \sqrt{(r + a)/2}$，$d = \pm\sqrt{(r - a)/2}$，符号取得使 $2cd = b$（因 $(2cd)^2 = r^2 - a^2 = b^2$），则 $(c + di)^2 = a + bi$。故 $C$ 中每个元素有平方根，$C$ 没有二次扩张。有序域特征为 $0$，故 $R$ 的有限扩张可分。设 $E/C$ 有限，$N$ 为 $E$ 在 $R$ 上的 Galois 闭包，$G = \operatorname{Gal}(N/R)$，$S$ 为 Sylow $2$-子群。$N^S$ 在 $R$ 上次数为奇数，由本原元定理 $N^S = R(\theta)$，$\theta$ 的极小多项式不可约且为奇数次，必为一次，故 $G = S$ 是 $2$-群。若 $\operatorname{Gal}(N/C) \ne 1$，它作为 $2$-群有指数 $2$ 的子群，其不动域是 $C$ 的二次扩张，矛盾。故 $N = C$，$C$ 代数闭。

  (3) $\Rightarrow$(1)：$\operatorname{char} R \ne 2$（否则 $-1 = 1^2$）。对 $a, b \in R$，取 $z = c + di \in C$ 使 $z^2 = a + bi$；取范数 $\operatorname{N}_{C/R}$ 得 $a^2 + b^2 = (c^2 + d^2)^2$。归纳得 $\Sigma R^2 = R^2$，而 $-1 \notin R^2$，故 $R$ 形式实。$R$ 的代数扩张可 $R$-嵌入代数闭域 $C$ 中，次数 $\le 2$；二次扩张同构于 $C$，含 $\sqrt{-1}$，不是形式实域。故 $R$ 实闭。最后一句由 (2)(3) 得到。 $\blacksquare$

对实数域 ${\mathbb{R}}$，介值定理保证条件 (2) 成立，由此得到代数基本定理（${\mathbb{C}} = {\mathbb{R}}(i)$ 代数闭）的纯代数证法；其复分析与拓扑异路证法分别见卷三·第 7 章与卷五·第 1、9 章。

> [!IMPORTANT] 定理 8.49（实闭包）
> 每个有序域 $(K, P)$ 有**实闭包**（real closure）：$K$ 的代数扩张 $R$，$R$ 实闭且其唯一的序限制到 $K$ 上为 $P$。实闭包在唯一的 $K$-同构下唯一。

**证明要点.** 存在性：在 $\bar K$ 中用 Zorn 引理取 $(K, P)$ 的极大有序代数扩张 $(R, P_R)$。有序域的序可以延拓到添加正元素平方根所得的扩张上，也可以延拓到任一奇数次扩张上，故由极大性，$R$ 的正元素都是平方、奇数次多项式都有根，即 $R$ 满足定理 8.48(2)。唯一性的关键是 Sturm 定理：它只用 $K$ 中的序就算出 $K[x]$ 中多项式在实闭包中的根的个数与相对位置，由此逐个元素地构造保序的 $K$-同构。 $\blacksquare$

${\mathbb{Q}}$ 的实闭包是实代数数域 ${\overline{\mathbb{Q}}} \cap {\mathbb{R}}$。${\mathbb{Q}}(\sqrt 2)$ 的两个序的实闭包作为域都是 ${\overline{\mathbb{Q}}} \cap {\mathbb{R}}$，但作为 ${\mathbb{Q}}(\sqrt 2)$ 的扩张不同构：两种嵌入相差 $\sqrt 2 \mapsto -\sqrt 2$。实闭包依赖于序，而不仅依赖于域。实闭域不必阿基米德：在 Puiseux 级数域 $\bigcup_n {\mathbb{R}}((t^{1/n}))$ 中令 $t$ 为正无穷小，它是实闭域。Artin 与 Schreier 还证明了逆命题：若域 $K$ 的可分闭包 $K^{\mathrm{sep}}$ 是 $K$ 的有限非平凡扩张，则 $\operatorname{char} K = 0$，$K$ 实闭，且 $K^{\mathrm{sep}} = \bar K = K(\sqrt{-1})$（证明从略：用 Artin–Schreier 理论排除 $\operatorname{char} K$ 次的循环子扩张，用 Kummer 理论排除其余素数次的循环子扩张）。因此有限的绝对 Galois 群只能是平凡群或 ${\mathbb{Z}}/2$。

#### 例 8.50（单变量非负多项式是两个平方之和）

  设 $R$ 实闭，$f \in R[x]$ 非零且在 $R$ 上处处非负。由定理 8.48，$C = R(i)$ 代数闭，$f = c\prod_j (x - a_j)^{m_j}\prod_k (x - z_k)(x - \bar z_k)$，$a_j \in R$ 互异，$z_k = u_k + v_k i$，$v_k \ne 0$。每个 $(x - z_k)(x - \bar z_k) = (x - u_k)^2 + v_k^2$ 在 $R$ 上取正值；一次因子 $x - a_l$ 在不含 $a_l$ 的区间上不变号。若某个 $m_j$ 为奇数，在 $a_j$ 附近不含其他实根的区间上，其余因子之积不变号，而 $(x - a_j)^{m_j}$ 在 $a_j$ 两侧变号，与 $f \ge 0$ 矛盾；故诸 $m_j$ 为偶数，再令 $x$ 充分大得 $c > 0$。令 $q = \sqrt c\prod_j (x - a_j)^{m_j/2}\prod_k (x - z_k) = g + ih$，$g, h \in R[x]$，则 $f = q\bar q = g^2 + h^2$。

### 8.3.4 Hilbert 第 17 问题与实 Positivstellensatz

设 $R$ 为实闭域（例如 ${\mathbb{R}}$）。称 $f \in R[x_1, \dots, x_n]$ **半正定**（positive semidefinite），若 $f(a) \ge 0$ 对一切 $a \in R^n$ 成立；称其为**平方和**（sum of squares, SOS），若 $f = \sum g_i^2$，$g_i \in R[x_1, \dots, x_n]$。平方和显然半正定。Hilbert（1888）证明：$m$ 元 $d$ 次（$d \ge 2$ 为偶数）齐次多项式中半正定与平方和两类重合，当且仅当 $m \le 2$、或 $d = 2$、或 $(m, d) = (3, 4)$。例 8.50 是 $m = 2$ 的非齐次形式。Hilbert 第 17 问题问：半正定多项式是否总是有理函数的平方和。

> [!IMPORTANT] 定理 8.51（Artin, 1927）
> 设 $R$ 实闭，$f \in R[x_1, \dots, x_n]$ 半正定。则 $f$ 是 $R(x_1, \dots, x_n)$ 中的平方和。

**证明要点.** 令 $K = R(x_1, \dots, x_n)$。$K$ 是形式实域：若 $-1 = \sum_i (g_i/h)^2$，取 $a \in R^n$ 使 $h(a) \ne 0$，代入得 $R$ 中的矛盾。设 $f \notin \Sigma K^2$，则 $f \ne 0$，由定理 8.46(2)，$K$ 有一个序使 $f < 0$。取 $(K, <)$ 的实闭包 $R'$（定理 8.49），则 $R \subseteq R'$ 都是实闭域，$R'$ 的序限制到 $R$ 上就是 $R$ 的唯一序。在 $R'$ 中点 $\xi = (x_1, \dots, x_n) \in R'^n$ 满足 $f(\xi) < 0$，即带有 $R$ 中参数的语句“$\exists y_1\cdots\exists y_n,\ f(y_1,\dots,y_n)<0$”在 $R'$ 中成立。由第 17.2 节的 Tarski–Seidenberg 定理，可将它化为关于系数的无量词公式。扩域不改变这些系数间的等式与序关系，故同一语句在 $R$ 中也成立，与 $f$ 半正定矛盾。 $\blacksquare$

Pfister 进一步证明 $2^n$ 个有理函数的平方即足够。分母一般不可去掉，Motzkin 多项式是第一个显式例子。为说明这一点，记 $\operatorname{New}(f)$ 为 $f$ 的指数向量集的凸包（Newton 多面体）。

> [!IMPORTANT] 引理 8.52（Gram 矩阵）
> 设 $R$ 实闭，$\mathbf{m} = (x^\beta)_{\beta \in \mathcal{B}}$ 为有限个单项式组成的列向量，$f \in R[x_1, \dots, x_n]$。$f = \sum_i g_i^2$ 且每个 $g_i \in R[x_1, \dots, x_n]$ 的单项式都在 $\mathcal{B}$ 中，当且仅当存在半正定对称矩阵 $Q$（元素在 $R$ 中）使 $f = \mathbf{m}^{\mathsf T} Q\, \mathbf{m}$。

**证明.** 若 $g_i = c_i^{\mathsf T}\mathbf{m}$，则 $Q = \sum_i c_i c_i^{\mathsf T}$ 半正定。反之，二次型 $Q$ 可经可逆线性变换对角化（第 1.2 节）：$Q = P^{\mathsf T}\operatorname{diag}(d_j)P$，半正定性给出 $d_j \ge 0$，在实闭域中 $d_j = e_j^2$，故 $f = \sum_j (e_j (P\mathbf{m})_j)^2$。 $\blacksquare$

> [!IMPORTANT] 引理 8.53（Newton 多面体）
> 在有序域上，若 $f = \sum_i g_i^2$，则 $\operatorname{New}(g_i) \subseteq \tfrac12 \operatorname{New}(f)$ 对每个 $i$ 成立。

**证明.** 令 $\Pi$ 为诸 $\operatorname{New}(g_i)$ 之并的凸包，$v$ 为 $\Pi$ 的顶点。若 $u + w = 2v$，$u, w \in \Pi$，则 $v = (u + w)/2$ 是端点，迫使 $u = w = v$。故 $\sum g_i^2$ 中 $x^{2v}$ 的系数为 $\sum_i c_{i,v}^2$，其中 $c_{i,v}$ 为 $g_i$ 中 $x^v$ 的系数；因 $v$ 是某个 $g_i$ 的指数，此和在有序域中为正。于是 $2v \in \operatorname{New}(f)$ 对 $\Pi$ 的每个顶点成立，$2\Pi \subseteq \operatorname{New}(f)$。 $\blacksquare$

> [!IMPORTANT] 命题 8.54（Motzkin 多项式）
> $M(x, y) = x^4y^2 + x^2y^4 - 3x^2y^2 + 1$ 在 ${\mathbb{R}}^2$ 上半正定，不是 ${\mathbb{R}}[x, y]$ 中的平方和，但
>
> $$
> (x^2 + y^2)^2 M = x^2y^2(x^2 + y^2 + 1)(x^2 + y^2 - 2)^2 + (x^2 - y^2)^2,
> $$
>
>   从而 $M$ 是 ${\mathbb{R}}(x, y)$ 中的平方和。

**证明.** 对非负数 $x^4y^2, x^2y^4, 1$ 用算术–几何平均不等式：$x^4y^2 + x^2y^4 + 1 \ge 3(x^6y^6)^{1/3} = 3x^2y^2$，故 $M \ge 0$，等号在 $(\pm1, \pm1)$ 处取得。$\operatorname{New}(M)$ 是以 $(4,2), (2,4), (0,0)$ 为顶点的三角形（$(2,2)$ 是重心），$\tfrac12\operatorname{New}(M)$ 以 $(2,1), (1,2), (0,0)$ 为顶点，其中的格点只有 $(0,0), (1,1), (2,1), (1,2)$。若 $M = \sum g_i^2$，由引理 8.53，$g_i = a_i + b_i xy + c_i x^2y + d_i xy^2$。这四个单项式两两乘积共十个，互不相同，其中 $x^2y^2$ 只能来自 $(xy)^2$，故 $\sum g_i^2$ 中 $x^2y^2$ 的系数为 $\sum b_i^2 \ge 0$，不等于 $-3$。等价地，在引理 8.52 中 Gram 矩阵被唯一确定为 $\operatorname{diag}(1, -3, 1, 1)$，不半正定。恒等式由展开验证（第 8.4 节）；右边等于 $(x^2y\,u)^2 + (xy^2u)^2 + (xy\,u)^2 + (x^2 - y^2)^2$，$u = x^2 + y^2 - 2$。除以 $(x^2 + y^2)^2$ 即得有理函数的平方和表示。 $\blacksquare$

Artin 定理处理的是整个 $R^n$ 上的非负性。对由多项式不等式定义的半代数集，相应的证书由 Positivstellensatz 给出。给定 $f_1, \dots, f_s \in R[x] = R[x_1, \dots, x_n]$，令 $S = \{a \in R^n : f_1(a) \ge 0, \dots, f_s(a) \ge 0\}$，并令

$$
T = \Bigl\{ \sum_{e \in \{0,1\}^s} \sigma_e f_1^{e_1}\cdots f_s^{e_s} : \sigma_e \in \Sigma R[x]^2 \Bigr\}
$$

为 $f_1, \dots, f_s$ 生成的预序。

> [!IMPORTANT] 定理 8.55（实 Positivstellensatz（Krivine 1964，Stengle 1974））
> 设 $R$ 实闭，$g \in R[x]$。则
>
> 1. $S = \varnothing$ 当且仅当 $-1 \in T$；
> 2. $g > 0$ 于 $S$ 当且仅当存在 $p, q \in T$ 使 $pg = 1 + q$；
> 3. $g \ge 0$ 于 $S$ 当且仅当存在 $p, q \in T$ 与 $m \ge 0$ 使 $pg = g^{2m} + q$；
> 4. $g = 0$ 于 $S$ 当且仅当存在 $m \ge 0$ 使 $-g^{2m} \in T$。

各条中“当”的方向是初等的。例如 (2)：若 $a \in S$，则 $p(a), q(a) \ge 0$，$p(a)g(a) = 1 + q(a) \ge 1$，故 $p(a) > 0$ 且 $g(a) > 0$。“仅当”的方向证明从略：(1) 的证明与定理 8.51 同一思路，若 $-1 \notin T$，则 $T$ 可扩充为 $R[x]$ 的某个素理想剩余域上的序（实谱中的点），在其实闭包中 $S$ 有点，再由 Tarski–Seidenberg 转移原理得到 $R^n$ 中的点；(2)–(4) 把关于 $g$ 的条件（$-g \ge 0$、$g \ne 0$ 等）并入 $f_1, \dots, f_s$ 后化归为 (1)，其中条件 $g \ne 0$ 用添加新变量 $z$ 与方程 $gz = 1$ 的办法（Rabinowitsch 技巧）表达。取 $f_i = -h_i^2$（$1 \le i \le s$），则 $S$ 是 $h_1, \dots, h_s$ 的公共零点集，(4) 化为实零点定理：$g$ 在 $S$ 上恒为零，当且仅当存在 $m \ge 0$ 与 $\sigma \in \Sigma R[x]^2$ 使 $g^{2m} + \sigma \in (h_1, \dots, h_s)$。最小的例子：$f_1 = x$，$f_2 = -1 - x$ 时 $S = \varnothing$，证书为 $-1 = f_1 + f_2$；$f_1 = \tfrac14 - x^2$，$g = 1 - x^2$ 时 $g > 0$ 于 $S = [-\tfrac12, \tfrac12]$，证书为 $\tfrac43 g = 1 + \tfrac43 f_1$，其中 $\tfrac43$ 是平方。

限定 $\sigma_e$ 的次数后，寻找证书是关于诸 $\sigma_e$ 的 Gram 矩阵的半定可行性问题（引理 8.52），逐次提高次数得到半定规划层级；当 $R = {\mathbb{R}}$ 且 $f_1, \dots, f_s$ 生成的二次模 $\{\sigma_0 + \sum_i \sigma_i f_i\}$ 满足 Archimedes 条件（这蕴含 $S$ 紧）时，Putinar 定理给出不含乘积项的表示 $g = \sigma_0 + \sum_i \sigma_i f_i$（$g > 0$ 于 $S$）。这些数值方法见卷十·第 11 章；须注意求解器给出的近似 Gram 矩阵只在容差内满足约束，严格的证书还需有理化或精确验证；实闭域的量词消去与柱形代数分解见本卷第 17.2 节。

## 8.4 符号与形式化镜像

### 8.4.1 SymPy：Galois 群判定、2-进相容根系与平方和检验

——

#### 数值与代码镜像：Python / SymPy：判别式、预解式、$2$-进提升与 Gram 矩阵

下面的脚本做三件事。(1) 按定理 8.16 的判别式与预解三次式规则判定例 8.14 与例 8.17 中多项式的 Galois 群，并与 SymPy 内置的 `galois_group` 对照；对 $x^5 - 6x + 3$ 统计实根个数。(2) 对 $x^2 + 7$ 计算模 $2^k$ 的根集 $R_k$（$k \le 17$），以及 $R_{17}$ 在 ${\mathbb{Z}}/2^k$ 中的像，即能提升到第 $17$ 层的根；后者构成 $\varprojlim R_k \subseteq {\mathbb{Z}}_2$ 的有限层近似。(3) 平方和：按例 8.50 的构造，取上半平面中的复根作 $q$，把 $(x+1)^4 + 4$ 写成 $g^2 + h^2$；对 Motzkin 多项式，在半 Newton 多面体的单项式基 $(1, xy, x^2y, xy^2)$ 下求出被唯一确定的 Gram 矩阵（对角元取 $\mathbf{m}_i^2$ 的系数，非对角元取 $\mathbf{m}_i\mathbf{m}_j$ 的系数之半），并精确核对命题 8.54 中的四平方和表示。

```python
from sympy import symbols, Poly, discriminant, sqrt, factor_list, expand, Matrix, integer_nthroot
from sympy import roots, im, I, prod
from sympy.polys.numberfields.galoisgroups import galois_group
x, y = symbols('x y')

def is_square(n):
    return n >= 0 and integer_nthroot(n, 2)[1]

def group_by_resolvent(f):
    # 判别式与预解三次式判定不可约三次、四次多项式的 Galois 群
    c = Poly(f, x).all_coeffs()
    D = discriminant(f, x)
    if len(c) == 4:
        return 'A3' if is_square(D) else 'S3'
    _, b, cc, d, e = c
    g = x**3 - cc*x**2 + (b*d - 4*e)*x - b**2*e + 4*cc*e - d**2
    degs = sorted(Poly(h, x).degree() for h, _ in factor_list(g)[1])
    if degs == [3]:
        return 'A4' if is_square(D) else 'S4'
    if degs == [1, 1, 1]:
        return 'V'
    return 'D4' if len(factor_list(f, extension=sqrt(D))[1]) == 1 else 'C4'

for f in [x**3 - 3*x + 1, x**3 + 3*x + 1, x**4 - 4*x + 2, x**4 + 8*x + 12,
          x**4 - 10*x**2 + 4, x**4 - 2, x**4 + 4*x**2 + 2]:
    G = galois_group(Poly(f, x), by_name=True)[0].name
    print(f, '| D =', discriminant(f, x), '|', group_by_resolvent(f), '| sympy:', G)
f5 = Poly(x**5 - 6*x + 3, x)
print('x^5-6x+3: real roots', len(f5.real_roots()), '| sympy:', galois_group(f5, by_name=True)[0].name)

# x 平方加 7 在模 2 的 k 次方下的根，以及其中能提升到第 17 层的根
N = 16
R = {k: [r for r in range(2**k) if (r*r + 7) % 2**k == 0] for k in range(1, N + 2)}
live = {k: sorted({r % 2**k for r in R[N + 1]}) for k in range(1, N + 1)}
print('roots mod 2^k :', [len(R[k]) for k in range(1, N + 1)])
print('liftable      :', [len(live[k]) for k in range(1, N + 1)])
alpha = [r for r in live[N] if r % 4 == 1][0]
print('coherent alpha:', [alpha % 2**k for k in range(1, N + 1)])

# 单变量：取上半平面中的复根作 q，则 f = q 乘 q 的共轭 = g 平方 + h 平方
f1 = expand((x + 1)**4 + 4)
q = prod([x - z for z in roots(f1, x) if im(z) > 0])
g, h = expand((q + q.subs(I, -I))/2), expand((q - q.subs(I, -I))/(2*I))
print('univariate:', f1, '= (', g, ')^2 + (', h, ')^2 :', expand(g**2 + h**2 - f1) == 0)

# Motzkin 多项式：半 Newton 多面体中的单项式基下 Gram 矩阵被唯一确定
M = x**4*y**2 + x**2*y**4 - 3*x**2*y**2 + 1
m = [1, x*y, x**2*y, x*y**2]
print('pairwise products distinct:', len({expand(a*b) for a in m for b in m}) == 10)
Q = Matrix(4, 4, lambda i, j: Poly(M, x, y).coeff_monomial(m[i]*m[j]) / (1 if i == j else 2))
print('forced Gram matrix: diagonal', Q.is_diagonal(), list(Q.diagonal()), '| eigenvalues:', sorted(Q.eigenvals()))
u = x**2 + y**2 - 2
sos = [x**2*y*u, x*y**2*u, x*y*u, x**2 - y**2]
print('(x^2+y^2)^2*M - sum of squares =', expand((x**2 + y**2)**2*M - sum(s**2 for s in sos)), '| M(1,1) =', M.subs({x: 1, y: 1}))
```

  **运行结果。**七个多项式的判别式与按预解式规则得到的群依次为
  
$$
\begin{aligned}
      D &: 81,\ -135,\ -4864,\ 331776,\ 451584,\ -2048,\ 2048, \\
      G_f &: A_3,\ S_3,\ S_4,\ A_4,\ V,\ D_4,\ C_4,
    \end{aligned}
$$

  与 `galois_group` 的输出逐一相同；$x^5 - 6x + 3$ 有 $3$ 个实根，内置函数给出 $S_5$，与例 8.19 一致。对 $x^2 + 7$，根集大小为 $|R_k| = 1, 2, 4, 4, \dots, 4$（$k = 1, \dots, 16$），而能提升到 ${\mathbb{Z}}/2^{17}$ 的根在每层只有 $1, 2, 2, \dots, 2$ 个：$k \ge 3$ 时 $R_k$ 中的 $\pm\alpha + 2^{k-1}$ 两个根不能提升到下一层。取 $\alpha \equiv 1 \pmod 4$ 的那一支，相容根系为
  
$$
\alpha \bmod 2^k = 1, 1, 5, 5, 21, 53, 53, 181, \dots, 181, 16565, 49333,
$$

  其中 $181$ 从 $k = 8$ 重复到 $k = 14$，即 $\alpha = 1 + 2^2 + 2^4 + 2^5 + 2^7 + 2^{14} + 2^{15} + \cdots$。这与 Hensel 引理的 Newton 形式（卷六·第 1.3 节）一致：$a = 1$ 满足 $|a^2 + 7|_2 = 2^{-3} < |2a|_2^2 = 2^{-2}$，故 $-7$ 是 ${\mathbb{Z}}_2$ 中的平方（等价地 $-7 \equiv 1 \pmod 8$），$x^2 + 7$ 在 ${\mathbb{Q}}_2$ 上分裂，素数 $2$ 在 ${\mathbb{Q}}(\sqrt{-7})$ 中分裂。逆向极限 $\varprojlim R_k = \{\pm\alpha\}$ 非空，正是有限非空集之逆向极限非空（紧性）的实例。平方和部分输出：$(x+1)^4 + 4 = (x^2 + 2x - 1)^2 + (-2x - 2)^2$；Motzkin 多项式的十个两两乘积互不相同，被迫的 Gram 矩阵是对角阵，对角线为 $[1, -3, 1, 1]$，特征值为 $\{-3, 1\}$；$(x^2 + y^2)^2 M$ 与四个平方之和的差为 $0$，且 $M(1,1) = 0$。

——

### 8.4.2 Lean 4：可解群与有限域上的 Artin–Schreier 多项式

——

#### 数值与代码镜像：Lean 4 / Mathlib：可解性的遗传、$S_5$ 不可解与 ${\mathbb{F}}_5$ 上的穷举

下面的陈述把定理 8.9 用到的群论事实与定理 8.32 的一个具体实例写成 Lean 4 命题。

```lean
import Mathlib

open Equiv

-- 交换群可解：Kummer 扩张与分圆扩张的 Galois 群都是交换群
example (G : Type) [CommGroup G] : Group.IsSolvable G := inferInstance

-- 可解性沿单射拉回（子群），沿满射推出（商群）
example {G H : Type} [Group G] [Group H] (f : MonoidHom G H)
    (hf : Function.Injective f) [Group.IsSolvable H] : Group.IsSolvable G :=
  Group.isSolvable_of_isSolvable_injective hf

example {G H : Type} [Group G] [Group H] (f : MonoidHom G H)
    (hf : Function.Surjective f) [Group.IsSolvable G] : Group.IsSolvable H :=
  Group.isSolvable_of_surjective hf

-- 五次方程的群论障碍：五个文字上的对称群不可解
example : Not (Group.IsSolvable (Perm (Fin 5))) := Equiv.Perm.not_isSolvable_fin_5

-- Artin--Schreier：在 F5 上 a 的五次方减 a 恒为零，故 x 的五次方减 x 减 1 无根
example : forall a : ZMod 5, a ^ 5 - a = 0 := by decide
example : forall a : ZMod 5, Not (a ^ 5 - a - 1 = 0) := by decide
```

  **形式化说明。**前三个陈述对应定理 8.9 证明中用到的群论事实：交换群可解，可解性对子群与商群保持；它们分别由 Mathlib 的类型类实例与引理 `Group.isSolvable_of_isSolvable_injective`、`Group.isSolvable_of_surjective` 给出（可解性类为 `Group.IsSolvable`）。第四个陈述 $S_5$ 不可解是例 8.19 中不可解性的来源，引用 Mathlib 定理 `Equiv.Perm.not_isSolvable_fin_5`。最后两个陈述在 ${\mathbb{F}}_5 =$ `ZMod 5` 上逐点验证 $\wp(a) = a^5 - a = 0$，从而 $x^5 - x - 1$ 无根，再由定理 8.32(1) 知它不可约，这正是注 8.20 中用到的模 $5$ 不可约性；`decide` 对有限类型上的可判定命题穷举求值。

——

> [!NOTE] 分类不变量账本与跨章联系
> - **扩张的分类账本**：设 $\operatorname{char} K \nmid n$ 且 $\mu_n \subseteq K$，则 $\bar K$ 中指数整除 $n$ 的有限交换扩张由 $K^\times/K^{\times n}$ 的有限子群完全分类，$n$ 次循环扩张由其中的 $n$ 阶循环子群分类；特征 $p$ 下指数 $p$ 的交换扩张由 $K/\wp(K)$ 的有限子群分类。一般地 $K^\times/K^{\times n} \cong H^1(G_K, \mu_n)$。
> - **低次 Galois 群与微分 Galois 理论**：不可约三次式的 Galois 群由“$D$ 是否为平方”决定；不可约四次式的 Galois 群由三元组（预解三次式的分解型、$D$ 是否为平方、$f$ 在 $F(\sqrt D)$ 上是否不可约）完全决定。可作图与根式可解分别由“Galois 群是 $2$-群”“Galois 群可解”刻画；线性微分方程的平行理论由 Picard–Vessiot 扩张与线性代数群 $\operatorname{Gal}_\partial(E/K)$（第 15.1 节）给出，Liouville 初等可解性等价于连通分支 $G^\circ$ 可解（Kolchin 定理）。
> - **无限扩张与序**：Galois 扩张的中间域与闭子群一一对应；有序域的实闭包由序唯一决定，实闭域由“绝对 Galois 群 $\cong {\mathbb{Z}}/2$”刻画；对形式实域 $K$，在每个序下都为正的元素恰为非零平方和。
> - **本卷内的联系**：$H^1$ 的消失与第 6.1 节的群上同调；$H^2(\operatorname{Gal}(L/K), L^\times)$ 一般不为零，它同构于相对 Brauer 群 $\operatorname{Br}(L/K) = \operatorname{ker}(\operatorname{Br}(K) \to \operatorname{Br}(L))$（Brauer 群见第 4.2 节）；${\mathbb{Z}}_p$、Hensel 引理与 Kronecker–Weber 定理见卷六·第 1.3 节；射有限群的 $\ell$-进表示见第 13.3、18.3 节；第 1.2 节的 Sylvester 惯性定理与 $W({\mathbb{R}}) \cong {\mathbb{Z}}$ 只用到 ${\mathbb{R}}^\times/{\mathbb{R}}^{\times 2} = \{\pm 1\}$ 与序，故对任意实闭域 $R$ 同样有 $W(R) \cong {\mathbb{Z}}$；柱形代数分解见第 17.2 节。
> - **跨卷联系**：实闭域的量词消去与 Tarski 判定定理见本卷第 17.2 节，二次方程的消去实例见卷二·第 1 章；平方和、Gram 矩阵与 Positivstellensatz 层级通往卷十·第 11 章的半定规划；逆向极限是卷一·第 5 章意义下的极限。

## 本章习题

1. **8.1** **[基础]**
    （正七边形）令 $\zeta = e^{2\pi i/7}$，$\theta = \zeta + \zeta^{-1} = 2\cos(2\pi/7)$。(a) 由 $1 + \zeta + \cdots + \zeta^6 = 0$ 证明 $\theta$ 是 $x^3 + x^2 - 2x - 1$ 的根，并证明该多项式在 ${\mathbb{Q}}$ 上不可约；由此说明正七边形不能尺规作图。(b) 计算该多项式的判别式（答案为 $49$），确定其 Galois 群，并说明这与 ${\mathbb{Q}}(\theta) \subseteq {\mathbb{Q}}(\zeta)$ 且 $\operatorname{Gal}({\mathbb{Q}}(\zeta)/{\mathbb{Q}})$ 交换一致。
2. **8.2** **[基础]**
    （Hilbert 定理 90 与二次曲线）设 $d \in {\mathbb{Z}}$ 不是平方数，$L = {\mathbb{Q}}(\sqrt d)$。(a) 用推论 8.26 证明：$L$ 中范数为 $1$ 的元素恰为 $(s + t\sqrt d)/(s - t\sqrt d)$，$(s, t) \in {\mathbb{Q}}^2 \setminus \{(0,0)\}$。(b) 推出 $x^2 - dy^2 = 1$ 的全部有理解为
    
$$
x = \frac{s^2 + dt^2}{s^2 - dt^2}, \qquad y = \frac{2st}{s^2 - dt^2},
$$

    并对 $d = 2$、$(s, t) = (1, 1)$ 写出对应的解。
3. **8.3** **[进阶]**
    （Kummer 对应的计算）(a) 证明 $2, 3, 5$ 的类在 ${\mathbb{F}}_2$-向量空间 ${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$ 中线性无关，从而 $L = {\mathbb{Q}}(\sqrt2, \sqrt3, \sqrt5)$ 满足 $[L : {\mathbb{Q}}] = 8$，并列出 $L$ 的全部七个二次子域。(b) 判断 $\sqrt7$、$\sqrt{30}$ 是否属于 $L$。(c) 设 $K = {\mathbb{Q}}(\sqrt{-3})$。利用范数 $\operatorname{N}_{K/{\mathbb{Q}}}$ 证明 $2$ 与 $3$ 在 $K^\times/K^{\times 3}$ 中生成不同的循环子群，由此用定理 8.30 说明 $K(\sqrt[3]{2}) = K(\sqrt[3]{4}) \ne K(\sqrt[3]{3})$。
4. **8.4** **[进阶]**
    （射有限群 $\widehat{{\mathbb{Z}}}$）(a) 证明拓扑环同构 $\widehat{{\mathbb{Z}}} \cong \prod_p {\mathbb{Z}}_p$。(b) 在 $\operatorname{Gal}(\overline{{\mathbb{F}}}_q/{\mathbb{F}}_q) \cong \widehat{{\mathbb{Z}}}$ 中，对素数 $\ell$ 令 $H_\ell = \prod_{p \ne \ell}{\mathbb{Z}}_p$（视为 $\prod_p {\mathbb{Z}}_p$ 中第 $\ell$ 个分量为零的闭子群）。证明 $H_\ell$ 的不动域为 $\bigcup_{k \ge 0}{\mathbb{F}}_{q^{\ell^k}}$，其在 ${\mathbb{F}}_q$ 上的 Galois 群同构于 ${\mathbb{Z}}_\ell$。(c) 证明 $\widehat{{\mathbb{Z}}}$ 的每个开子群形如 $n\widehat{{\mathbb{Z}}}$，从而再次得到 $\overline{{\mathbb{F}}}_q$ 中 ${\mathbb{F}}_q$ 的有限扩张恰为诸 ${\mathbb{F}}_{q^n}$。
5. **8.5** **[挑战]**
    （分圆 ${\mathbb{Z}}_p$-扩张）设 $p$ 为奇素数。(a) 对 $k \ge 1$ 证明 $(1 + p)^{p^{k-1}} \equiv 1 + p^k \pmod{p^{k+1}}$，由此 $1 + p$ 生成 $({\mathbb{Z}}/p^{k+1})^\times$ 中由模 $p$ 余 $1$ 的类组成的 $p^k$ 阶子群；推出 $1 + p{\mathbb{Z}}_p$ 作为拓扑群由 $1 + p$ 生成，且 $1 + p{\mathbb{Z}}_p \cong {\mathbb{Z}}_p$。(b) 证明 ${\mathbb{Z}}_p^\times \cong \mu_{p-1} \times (1 + p{\mathbb{Z}}_p)$（提示：用 Hensel 引理或 $({\mathbb{Z}}/p^k)^\times$ 的循环性构造 $\mu_{p-1} \subseteq {\mathbb{Z}}_p^\times$）。(c) 推出 $\operatorname{Gal}({\mathbb{Q}}(\zeta_{p^\infty})/{\mathbb{Q}}) \cong {\mathbb{Z}}/(p-1) \times {\mathbb{Z}}_p$，并证明对每个 $k \ge 0$，${\mathbb{Q}}(\zeta_{p^\infty})$ 含唯一的子域 ${\mathbb{Q}}_k$ 使 ${\mathbb{Q}}_k/{\mathbb{Q}}$ 是 $p^k$ 次循环扩张，且 ${\mathbb{Q}}_\infty = \bigcup_k {\mathbb{Q}}_k$ 满足 $\operatorname{Gal}({\mathbb{Q}}_\infty/{\mathbb{Q}}) \cong {\mathbb{Z}}_p$。
6. **8.6** **[编程]**
    编写 SymPy 脚本完成以下实验。(a) 对 $a, b \in \{-5, \dots, 5\}$、$b \ne 0$，筛选出在 ${\mathbb{Q}}$ 上不可约的 $f = x^4 + ax^2 + b$，用定理 8.16 判定其 Galois 群并统计各类出现次数；证明预解三次式总有有理根 $a$，从而 $S_4$、$A_4$ 不会出现。(b) 推广第 8.4 节的提升实验：对 $u \in \{1, 3, 5, 7, 9, 17, 33\}$ 计算 $x^2 - u$ 在 ${\mathbb{Z}}/2^k$（$k \le 16$）中能一直提升的根的个数，验证 $u \in {\mathbb{Z}}_2^\times$ 是平方当且仅当 $u \equiv 1 \pmod 8$。(c) 对 Choi–Lam 多项式 $S(x, y) = x^4y^2 + y^4 + x^2 - 3x^2y^2$，求半 Newton 多面体中的格点，验证相应单项式的两两乘积互不相同，写出被唯一确定的 Gram 矩阵并说明 $S$ 半正定但不是平方和。
