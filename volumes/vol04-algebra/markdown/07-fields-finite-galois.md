# 第 7 章 域扩张、有限域与 Galois 基本定理

> [!TIP] 从多项式的根到对称群
> 给定域 $K$ 上的多项式 $f$，它的根一般不在 $K$ 中，而在某个更大的域里。这些根之间满足哪些以 $K$ 中元素为系数的代数关系？Galois 的做法是考察保持全部这类关系的根的置换所成的群。本章先建立域扩张的基本语言（扩张次数、代数元与超越元、分裂域、代数闭包、超越次数），再找出使“中间域与子群一一对应”成立的条件，即可分性与正规性，并证明 Galois 基本定理；最后把理论用于两类可以完全算清的扩张：有限域（Galois 群是由 Frobenius 生成的循环群）与分圆域（Galois 群是 $({\mathbb{Z}}/n)^\times$）。
>
>   三大试水宇宙中各有一个模型。**算术**：$d \in {\mathbb{Z}}$ 不是平方数时，${\mathbb{Q}}(\sqrt d)/{\mathbb{Q}}$ 是 $2$ 次扩张，唯一的非平凡自同构 $\sigma : a + b\sqrt d \mapsto a - b\sqrt d$ 的不动域恰为 ${\mathbb{Q}}$，范数 $\operatorname{N}(\alpha) = \alpha\,\sigma(\alpha) = a^2 - db^2$ 就是“把全部共轭乘起来”。**几何**：$\operatorname{char} k \ne 2$ 时 $k(t)/k(t^2)$ 是 $2$ 次扩张，自同构 $t \mapsto -t$ 是二重覆叠 $t \mapsto t^2$ 的覆叠变换；有理函数域 $k(x_1, \dots, x_n)$ 的超越次数 $n$ 就是仿射空间 ${\mathbb{A}}^n_k$ 的维数。**非交换线性**：若 $A \in M_n(k)$ 的特征多项式 $\chi_A$ 在 $k$ 上不可约，则 $k[A] \subseteq M_n(k)$ 是同构于 $k[x]/(\chi_A)$ 的 $n$ 次扩域，例如 $J = \left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right)$ 给出 ${\mathbb{Q}}[J] \cong {\mathbb{Q}}(i)$；反过来，$n$ 次扩张的每个元素通过乘法作用成为 $M_n(k)$ 中的矩阵（例 7.7）。

## 7.1 代数扩张与超越扩张

本章中 $K, L, M, E, \Omega$ 均表示域。若 $K$ 是 $L$ 的子域，称 $L/K$ 为**域扩张**（field extension）；$L$ 自然是 $K$-向量空间，其维数 $[L:K]$ 称为**扩张次数**（degree），$[L:K] < \infty$ 时称 $L/K$ 为有限扩张。两个扩张 $L/K$、$L'/K$ 之间的 **$K$-同态**是限制在 $K$ 上为恒等的环同态 $L \to L'$。域同态的核是真理想，只能为零，故域同态总是单射。$L$ 的 $K$-自同构全体构成群 $\operatorname{Aut}(L/K)$。对子集 $S \subseteq L$，记 $K[S]$ 与 $K(S)$ 为 $L$ 中包含 $K \cup S$ 的最小子环与最小子域。

### 7.1.1 塔定律、代数元与极小多项式

> [!IMPORTANT] 定理 7.1（塔定律）
> 设 $K \subseteq M \subseteq L$。若 $(e_i)_{i \in I}$ 是 $M$ 的 $K$-基，$(l_j)_{j \in J}$ 是 $L$ 的 $M$-基，则 $(e_i l_j)_{(i,j) \in I \times J}$ 是 $L$ 的 $K$-基。特别地，$L/K$ 有限当且仅当 $L/M$ 与 $M/K$ 都有限，此时 $[L:K] = [L:M]\,[M:K]$。

**证明.** 张成：任一 $\gamma \in L$ 可写成有限和 $\gamma = \sum_j \beta_j l_j$（$\beta_j \in M$），而 $\beta_j = \sum_i a_{ij} e_i$（$a_{ij} \in K$），故 $\gamma = \sum_{i,j} a_{ij} e_i l_j$。线性无关：若 $\sum_{i,j} a_{ij} e_i l_j = 0$，改写为 $\sum_j (\sum_i a_{ij} e_i)\, l_j = 0$，由 $(l_j)$ 在 $M$ 上线性无关得每个 $\sum_i a_{ij} e_i = 0$，再由 $(e_i)$ 在 $K$ 上线性无关得 $a_{ij} = 0$。由此 $|I \times J| = |I|\,|J|$ 给出次数公式与有限性的等价。 $\blacksquare$

> [!IMPORTANT] 引理 7.2
> 设整环 $R$ 包含域 $K$ 且 $\dim_K R < \infty$，则 $R$ 是域。

**证明.** 对 $0 \ne a \in R$，乘法 $x \mapsto ax$ 是有限维 $K$-向量空间 $R$ 上的单射线性映射，从而是满射，存在 $b$ 使 $ab = 1$。 $\blacksquare$

> [!NOTE] 定义 7.3（代数元与极小多项式）
> 设 $L/K$ 为扩张，$\alpha \in L$，$\operatorname{ev}_\alpha : K[x] \to L$，$g \mapsto g(\alpha)$ 为求值同态。若 $\operatorname{ev}_\alpha$ 是单射，称 $\alpha$ 在 $K$ 上**超越**（transcendental）；否则称 $\alpha$ 在 $K$ 上**代数**（algebraic），此时 $\operatorname{ker}\operatorname{ev}_\alpha$ 是 $K[x]$ 的非零素理想（$L$ 是整环），由唯一的首一不可约多项式生成，记作 $m_{\alpha,K}$，称为 $\alpha$ 在 $K$ 上的**极小多项式**（minimal polynomial）。若 $L$ 的每个元素都在 $K$ 上代数，称 $L/K$ 为**代数扩张**（algebraic extension）。

> [!IMPORTANT] 命题 7.4（单扩张的结构）
> 设 $L/K$ 为扩张，$\alpha \in L$。
>
> 1. 若 $\alpha$ 代数，$f = m_{\alpha,K}$，$d = \deg f$，则 $K[\alpha] = K(\alpha) \cong K[x]/(f)$，$1, \alpha, \dots, \alpha^{d-1}$ 是 $K$-基，$[K(\alpha):K] = d$；$f$ 是唯一的首一、以 $\alpha$ 为根且整除每个以 $\alpha$ 为根的 $g \in K[x]$ 的多项式。
> 2. 若 $\alpha$ 超越，则 $K[\alpha] \cong K[x]$，$K(\alpha) \cong K(x)$，$[K(\alpha):K] = \infty$。

**证明.** (1) $\operatorname{ev}_\alpha$ 诱导同构 $K[x]/(f) \cong K[\alpha]$；$f$ 不可约，$(f)$ 是极大理想，故 $K[\alpha]$ 是域，等于 $K(\alpha)$（也可由引理 7.2 看出：$K[\alpha]$ 是 $L$ 中的有限维整环）。带余除法表明每个陪集有唯一次数小于 $d$ 的代表元，给出所述的基。整除性质就是 $\operatorname{ker}\operatorname{ev}_\alpha = (f)$。(2) $\operatorname{ev}_\alpha$ 是同构 $K[x] \cong K[\alpha]$，延拓到分式域；$1, \alpha, \alpha^2, \dots$ 线性无关。 $\blacksquare$

> [!IMPORTANT] 命题 7.5
> 1. 有限扩张是代数扩张。
> 2. 若 $L = K(\alpha_1, \dots, \alpha_r)$ 且各 $\alpha_i$ 在 $K$ 上代数，则 $L/K$ 有限，$[L:K] \le \prod_i [K(\alpha_i):K]$。
> 3. 若 $L/M$ 与 $M/K$ 都是代数扩张，则 $L/K$ 是代数扩张。
> 4. 对任意扩张 $L/K$，$L$ 中在 $K$ 上代数的元素全体是 $L$ 的子域，称为 $K$ 在 $L$ 中的代数闭包。

**证明.** (1) 若 $[L:K] = n$，则 $1, \alpha, \dots, \alpha^n$ 线性相关。(2) 令 $K_i = K(\alpha_1, \dots, \alpha_i)$。$\alpha_i$ 在 $K_{i-1}$ 上的极小多项式整除 $m_{\alpha_i,K}$，故 $[K_i:K_{i-1}] \le [K(\alpha_i):K]$，再用塔定律。(3) 设 $\alpha \in L$ 的 $M$-极小多项式为 $x^m + c_{m-1}x^{m-1} + \dots + c_0$。由 (2)，$K' = K(c_0, \dots, c_{m-1})$ 在 $K$ 上有限，而 $K'(\alpha)$ 在 $K'$ 上有限，故 $K'(\alpha)/K$ 有限，由 (1) 知 $\alpha$ 在 $K$ 上代数。(4) 若 $\alpha, \beta$ 在 $K$ 上代数，由 (2) $K(\alpha, \beta)/K$ 有限，由 (1) $\alpha \pm \beta$、$\alpha\beta$ 以及 $\beta \ne 0$ 时的 $\alpha/\beta$ 都在 $K$ 上代数。 $\blacksquare$

#### 例 7.6（算术宇宙中的计算）

  (a) 对素数 $2$ 用 Eisenstein 判别法，$x^3 - 2$ 在 ${\mathbb{Q}}$ 上不可约，故 $\theta = \sqrt[3]{2}$ 满足 $[{\mathbb{Q}}(\theta):{\mathbb{Q}}] = 3$，基为 $1, \theta, \theta^2$。由 $(1 + \theta)(1 - \theta + \theta^2) = 1 + \theta^3 = 3$ 得 $(1+\theta)^{-1} = \tfrac13(1 - \theta + \theta^2)$。一般地，若 $g(\alpha) \ne 0$，则 $\gcd(f, g) = 1$，由 $K[x]$ 中的 Bézout 等式 $af + bg = 1$ 得 $g(\alpha)^{-1} = b(\alpha)$。

  (b) $[{\mathbb{Q}}(\sqrt2, \sqrt3):{\mathbb{Q}}] = 4$：只需证 $\sqrt3 \notin {\mathbb{Q}}(\sqrt2)$。若 $(a + b\sqrt2)^2 = 3$（$a, b \in {\mathbb{Q}}$），比较系数得 $2ab = 0$ 且 $a^2 + 2b^2 = 3$，于是 $a^2 = 3$ 或 $b^2 = 3/2$，均无有理解。由塔定律，$[{\mathbb{Q}}(\sqrt2,\sqrt3):{\mathbb{Q}}] = 2 \cdot 2$。

#### 例 7.7（正则表示：域元素作为矩阵）

  设 $[L:K] = n$，$\alpha \in L$，$f = m_{\alpha,K}$，$d = \deg f$，$e = [L:K(\alpha)]$。乘法映射 $m_\alpha : y \mapsto \alpha y$ 是 $L$ 上的 $K$-线性变换，选定基后成为 $M_n(K)$ 中的矩阵，$\alpha \mapsto m_\alpha$ 是单的 $K$-代数同态 $L \hookrightarrow M_n(K)$。取 $K(\alpha)$ 的基 $1, \alpha, \dots, \alpha^{d-1}$ 与 $L$ 的 $K(\alpha)$-基 $l_1, \dots, l_e$，由塔定律 $\{\alpha^i l_j\}$ 是 $L$ 的 $K$-基；在此基下 $m_\alpha$ 由 $e$ 个相同的对角块组成，每块都是 $f$ 的友矩阵 $C_f$。因此 $m_\alpha$ 的特征多项式为 $f^{e}$，其迹与行列式就是 $L/K$ 的迹 $\operatorname{Tr}_{L/K}(\alpha)$ 与范数 $\operatorname{N}_{L/K}(\alpha)$（卷六·第 1 章、第 17.3 节）。例如在 ${\mathbb{Q}}(i)$ 的基 $1, i$ 下，$m_i$ 就是导言中的矩阵 $J$。

> [!IMPORTANT] 命题 7.8（单扩张上同态的延拓）
> 设 $\sigma : K \to \Omega$ 为域同态，$\alpha$ 在 $K$ 上代数，$f = m_{\alpha,K}$，$\sigma f \in \Omega[x]$ 表示对 $f$ 的系数作用 $\sigma$ 所得的多项式。则 $\tau \mapsto \tau(\alpha)$ 是从“$\sigma$ 的延拓 $\tau : K(\alpha) \to \Omega$ 全体”到“$\sigma f$ 在 $\Omega$ 中的根全体”的双射。特别地，这样的延拓的个数等于 $\sigma f$ 在 $\Omega$ 中互异根的个数，不超过 $\deg f$。

**证明.** 若 $\tau$ 延拓 $\sigma$，对 $f(\alpha) = 0$ 作用 $\tau$ 得 $(\sigma f)(\tau(\alpha)) = 0$；又 $K(\alpha) = K[\alpha]$，$\tau$ 由 $\tau(\alpha)$ 决定。反之，若 $\beta \in \Omega$ 是 $\sigma f$ 的根，环同态 $K[x] \to \Omega$，$g \mapsto (\sigma g)(\beta)$ 的核包含 $f$，经 $K[x]/(f) \cong K(\alpha)$ 诱导出把 $\alpha$ 送到 $\beta$ 的延拓。 $\blacksquare$

> [!IMPORTANT] 推论 7.9
> 设 $L/K$ 有限，$\sigma : K \to \Omega$ 为域同态，则 $\sigma$ 到 $L$ 的延拓 $L \to \Omega$ 至多有 $[L:K]$ 个。特别地，$\operatorname{Aut}(L/K)$ 是有限群，$|\operatorname{Aut}(L/K)| \le [L:K]$。

**证明.** 写 $L = K(\alpha_1, \dots, \alpha_r)$，$K_i = K(\alpha_1, \dots, \alpha_i)$。由命题 7.8，$K_{i-1} \to \Omega$ 的每个同态延拓到 $K_i$ 的方式不超过 $[K_i:K_{i-1}]$ 种，逐层相乘并用塔定律。取 $\Omega = L$、$\sigma$ 为包含映射即得后一断言。 $\blacksquare$

### 7.1.2 分裂域与代数闭包

> [!NOTE] 定义 7.10（分裂域）
> 设 $f \in K[x]$，$\deg f = n \ge 1$。若在 $L[x]$ 中 $f = c\prod_{i=1}^n (x - \alpha_i)$，称 $f$ 在 $L$ 上**分裂**（splits）；若进一步 $L = K(\alpha_1, \dots, \alpha_n)$，称 $L$ 为 $f$ 在 $K$ 上的**分裂域**（splitting field）。

> [!IMPORTANT] 定理 7.11（分裂域的存在与唯一）
> 设 $f \in K[x]$，$\deg f = n \ge 1$。
>
> 1. $f$ 在 $K$ 上存在分裂域 $L$，且 $[L:K] \le n!$。
> 2. 设 $\sigma : K \to K'$ 为域同构，$L$ 为 $f$ 在 $K$ 上的分裂域，$L'$ 为 $\sigma f$ 在 $K'$ 上的分裂域。则 $\sigma$ 可延拓为同构 $L \to L'$，延拓的个数不超过 $[L:K]$；若 $\sigma f$ 在 $L'$ 中无重根，则恰为 $[L:K]$ 个。特别地 $[L:K] = [L':K']$，且 $f$ 在 $K$ 上的任意两个分裂域 $K$-同构。

**证明.** (1) 对 $n$ 归纳。取 $f$ 的首一不可约因子 $g$，令 $K_1 = K[x]/(g)$，它是包含 $g$ 的根 $\alpha_1$（$x$ 的像）的域，$[K_1:K] = \deg g \le n$。在 $K_1[x]$ 中 $f = (x - \alpha_1) f_1$，$\deg f_1 = n - 1$。由归纳假设，$f_1$ 在 $K_1$ 上有分裂域 $L$，$[L:K_1] \le (n-1)!$；$L$ 在 $K$ 上由 $\alpha_1$ 与 $f_1$ 的根生成，故是 $f$ 的分裂域，且 $[L:K] \le n \cdot (n-1)!$。

  (2) 对 $[L:K]$ 归纳。若 $[L:K] = 1$，则 $f$ 在 $K$ 上分裂，$\sigma f$ 在 $K'$ 上分裂，$L' = K'$，唯一的延拓是 $\sigma$。设 $[L:K] > 1$，则 $f$ 有根 $\alpha \in L \setminus K$；记 $\pi = m_{\alpha,K}$，$d = \deg \pi > 1$。$\sigma\pi$ 是 $\sigma f$ 的不可约因子，在 $L'$ 上分裂，在 $L'$ 中至多有 $d$ 个根；若 $\sigma f$ 在 $L'$ 中无重根，则恰有 $d$ 个。由命题 7.8，$\sigma$ 到 $K(\alpha)$ 的延拓 $\sigma' : K(\alpha) \to L'$ 与 $\sigma\pi$ 在 $L'$ 中的根 $\beta$ 一一对应，且 $\sigma'$ 是同构 $K(\alpha) \to K'(\beta)$。$L$ 也是 $f$ 在 $K(\alpha)$ 上的分裂域，$L'$ 也是 $\sigma' f = \sigma f$ 在 $K'(\beta)$ 上的分裂域，而 $[L:K(\alpha)] = [L:K]/d < [L:K]$。由归纳假设，每个 $\sigma'$ 都可延拓为同构 $L \to L'$，延拓数不超过 $[L:K(\alpha)]$（无重根时取等号）。$\sigma$ 的每个延拓 $\tilde\sigma : L \to L'$ 恰是它在 $K(\alpha)$ 上的限制的延拓，故 $\sigma$ 的延拓总数不超过 $d\,[L:K(\alpha)] = [L:K]$，无重根时取等号。最后，同构 $\tilde\sigma$ 把 $L$ 的 $K$-基映为 $L'$ 的 $K'$-基，故 $[L:K] = [L':K']$；取 $K' = K$、$\sigma = \mathrm{id}$ 即得唯一性。 $\blacksquare$

> **注 7.12**：取 $K' = K$、$L' = L$、$\sigma = \mathrm{id}$：若 $L$ 是 $f$ 的分裂域且 $f$ 在 $L$ 中无重根，则 $|\operatorname{Aut}(L/K)| = [L:K]$。两个分裂域之间的同构一般不唯一，把它们“等同”时须指明所用的同构。同理，若 $f$ 可约，“由 $f$ 的一个根生成的域”没有确定的意义。

> [!NOTE] 定义 7.13（代数闭域与代数闭包）
> 域 $\Omega$ 称为**代数闭**（algebraically closed）的，若下列等价条件之一成立：$\Omega[x]$ 中每个非常数多项式在 $\Omega$ 中有根；每个非常数多项式在 $\Omega$ 上分裂；$\Omega[x]$ 中的不可约多项式都是一次的；$\Omega$ 没有真有限扩张（最后一条与前面的等价性由命题 7.4 得到）。若 $\Omega/K$ 是代数扩张且 $\Omega$ 代数闭，称 $\Omega$ 为 $K$ 的**代数闭包**（algebraic closure），记作 $\overline K$。

> [!IMPORTANT] 命题 7.14
> 若 $\Omega/K$ 是代数扩张，且 $K[x]$ 中每个非常数多项式都在 $\Omega$ 上分裂，则 $\Omega$ 代数闭，从而是 $K$ 的代数闭包。

**证明.** 设 $g \in \Omega[x]$ 非常数，$\alpha$ 是 $g$ 在某扩张 $\Omega'/\Omega$ 中的根。$\alpha$ 在 $\Omega$ 上代数，$\Omega$ 在 $K$ 上代数，由命题 7.5(3)，$\alpha$ 在 $K$ 上代数。$h = m_{\alpha,K}$ 在 $\Omega$ 上分裂，它在 $\Omega'$ 中的根都落在 $\Omega$ 中，故 $\alpha \in \Omega$。 $\blacksquare$

> [!IMPORTANT] 定理 7.15（代数闭包的存在与唯一）
> 1. 每个域 $K$ 都有代数闭包。
> 2. 设 $L/K$ 是代数扩张，$\Omega$ 代数闭，$\sigma : K \to \Omega$ 为域同态，则 $\sigma$ 可延拓为 $L \to \Omega$。
> 3. $K$ 的任意两个代数闭包之间存在 $K$-同构（一般不唯一）。

**证明要点.** (1) 令 $\mathcal P$ 为 $K[x]$ 中非常数首一多项式的集合，$A = K[X_f : f \in \mathcal P]$ 为以 $\mathcal P$ 为指标的多元多项式环，$I$ 为由全体 $f(X_f)$ 生成的理想。若 $1 \in I$，则 $1 = \sum_{i=1}^r g_i f_i(X_{f_i})$ 只涉及有限个 $f_i$；由定理 7.11(1) 取一个使每个 $f_i$ 都有根 $\alpha_i$ 的有限扩张，令 $X_{f_i} \mapsto \alpha_i$、其余变元 $\mapsto 0$，得 $1 = 0$，矛盾。故 $I$ 含于某个极大理想 ${\mathfrak{m}}$（Zorn 引理，第 4.1 节）。$E_1 = A/{\mathfrak{m}}$ 是由 $K$ 上的代数元生成的域，由命题 7.5(4) 在 $K$ 上代数，且每个 $f \in \mathcal P$ 在 $E_1$ 中有根。对 $E_1$ 重复这一构造得 $E_2$，依此得到链 $E_1 \subseteq E_2 \subseteq \cdots$。并集 $E$ 是 $K$ 的代数扩张；$E[x]$ 中任一多项式的系数落在某个 $E_m$ 中，从而在 $E_{m+1}$ 中有根，故 $E$ 代数闭。

  (2) 考虑二元组 $(M, \tau)$，其中 $K \subseteq M \subseteq L$，$\tau : M \to \Omega$ 延拓 $\sigma$，按“域包含且映射延拓”定义偏序。链的并给出上界，由 Zorn 引理有极大元 $(M, \tau)$。若有 $\alpha \in L \setminus M$，则 $\alpha$ 在 $M$ 上代数，对 $m_{\alpha,M}$ 的系数作用 $\tau$ 所得的多项式 $\tau m_{\alpha,M}$ 在代数闭域 $\Omega$ 中有根，由命题 7.8 可把 $\tau$ 延拓到 $M(\alpha)$，与极大性矛盾。故 $M = L$。

  (3) 设 $\Omega, \Omega'$ 都是 $K$ 的代数闭包，由 (2) 有 $K$-同态 $\tau : \Omega' \to \Omega$。$\tau(\Omega')$ 代数闭，而 $\Omega$ 在 $\tau(\Omega')$ 上代数，故 $\Omega = \tau(\Omega')$。 $\blacksquare$

由命题 7.14，代数闭域 $\Omega$ 中 $K$ 的代数闭包（命题 7.5(4) 意义下）就是 $K$ 的一个代数闭包；例如 ${\overline{\mathbb{Q}}}$ 可取为 ${\mathbb{C}}$ 中全体代数数。有限域的代数闭包 $\overline{{\mathbb{F}}}_p$ 将在第 7.3 节具体描述；${\mathbb{C}}$ 是 ${\mathbb{R}}$ 的代数闭包，这是第 8.3 节实闭域理论（$K$ 实闭当且仅当 $K(\sqrt{-1})$ 代数闭）的特例。

### 7.1.3 超越基、交换引理与超越次数

> [!NOTE] 定义 7.16（代数无关与超越基）
> 设 $L/K$ 为扩张。子集 $S \subseteq L$ 称为在 $K$ 上**代数无关**（algebraically independent），若对任意互异的 $s_1, \dots, s_n \in S$，求值同态 $K[X_1, \dots, X_n] \to L$，$X_i \mapsto s_i$ 都是单射；此时 $K(S)$ 同构于以 $S$ 为变元的有理函数域，称为**纯超越扩张**（purely transcendental extension）。代数无关且使 $L/K(S)$ 为代数扩张的子集 $S$ 称为 $L/K$ 的**超越基**（transcendence basis）。

> [!IMPORTANT] 引理 7.17
> 设 $S$ 在 $K$ 上代数无关，$\beta \in L \setminus S$。则 $S \cup \{\beta\}$ 代数无关当且仅当 $\beta$ 在 $K(S)$ 上超越。

**证明.** 若 $\beta$ 在 $K(S)$ 上代数，去分母得到系数在 $K[S]$ 中、不全为零的关系 $\sum_i c_i \beta^i = 0$；把 $c_i$ 写成 $S$ 中有限个元素的多项式，即得 $S \cup \{\beta\}$ 上的非零多项式关系。反之，设非零多项式 $F$ 满足 $F(s_1, \dots, s_n, \beta) = 0$，按 $Y$ 展开 $F = \sum_i g_i(X)\,Y^i$。某个 $g_i \ne 0$，由 $S$ 代数无关得 $g_i(s) \ne 0$，于是 $\sum_i g_i(s)\,Y^i \in K(S)[Y]$ 是以 $\beta$ 为根的非零多项式，$\beta$ 在 $K(S)$ 上代数。 $\blacksquare$

> [!IMPORTANT] 引理 7.18（交换引理）
> 设 $S \subseteq L$，$\alpha, \beta \in L$。若 $\beta$ 在 $K(S \cup \{\alpha\})$ 上代数而在 $K(S)$ 上超越，则 $\alpha$ 在 $K(S \cup \{\beta\})$ 上代数。

**证明.** 记 $K_0 = K(S)$。$\beta$ 在 $K_0(\alpha)$ 上代数，去分母可得 $F(X, Y) \in K_0[X, Y]$，使 $F(\alpha, \beta) = 0$ 且 $F(\alpha, Y) \ne 0$。写 $F = \sum_i a_i(Y)\,X^i$，$a_i \in K_0[Y]$；$F \ne 0$，故某个 $a_i \ne 0$。因 $\beta$ 在 $K_0$ 上超越，$a_i(\beta) \ne 0$，于是 $F(X, \beta) \in K_0(\beta)[X]$ 是以 $\alpha$ 为根的非零多项式。 $\blacksquare$

> [!IMPORTANT] 定理 7.19（超越次数）
> 设 $L/K$ 为扩张。
>
> 1. 若 $L$ 在 $K(B)$ 上代数，$B$ 有限，$A \subseteq L$ 在 $K$ 上代数无关，则 $|A| \le |B|$。
> 2. $L$ 中任一极大代数无关子集都是超越基，故超越基存在；若 $L$ 在 $K(B)$ 上代数（例如 $L = K(B)$），则 $B$ 的任一极大代数无关子集是超越基。
> 3. 任意两个超越基等势，其公共基数称为 $L/K$ 的**超越次数**（transcendence degree），记作 $\operatorname{trdeg}_K L$。

**证明.** (1) 若 $A$ 无限，取其 $|B| + 1$ 元子集即可，故设 $A = \{\alpha_1, \dots, \alpha_m\}$，$B = \{\beta_1, \dots, \beta_n\}$。对 $k = 0, 1, \dots, m$ 归纳证明：适当重排 $B$ 后，$k \le n$ 且 $L$ 在 $K(\alpha_1, \dots, \alpha_k, \beta_{k+1}, \dots, \beta_n)$ 上代数。$k = 0$ 即假设。设结论对某个 $k < m$ 成立，记 $T = \{\alpha_1, \dots, \alpha_k\}$。$\alpha_{k+1}$ 在 $K(T \cup \{\beta_{k+1}, \dots, \beta_n\})$ 上代数，但由 $A$ 代数无关及引理 7.17，它在 $K(T)$ 上超越。于是 $k < n$，且存在最小的 $j > k$ 使 $\alpha_{k+1}$ 在 $K(T \cup \{\beta_{k+1}, \dots, \beta_j\})$ 上代数。对 $S = T \cup \{\beta_{k+1}, \dots, \beta_{j-1}\}$ 用交换引理，$\beta_j$ 在 $K(S \cup \{\alpha_{k+1}\})$ 上代数。交换 $\beta_j$ 与 $\beta_{k+1}$ 的编号后，$K(T \cup \{\beta_{k+1}, \dots, \beta_n\})$ 由在 $K(T \cup \{\alpha_{k+1}, \beta_{k+2}, \dots, \beta_n\})$ 上代数的元素生成，由命题 7.5(4)(3) 完成归纳。取 $k = m$ 得 $m \le n$。

  (2) 若 $S$ 是极大代数无关子集，由引理 7.17，每个 $\beta \in L \setminus S$ 都在 $K(S)$ 上代数。代数无关性只涉及有限子集，故代数无关子集的链的并仍代数无关，由 Zorn 引理极大者存在。若 $L$ 在 $K(B)$ 上代数，$S \subseteq B$ 是 $B$ 中极大的代数无关子集，则同理 $B$ 的元素都在 $K(S)$ 上代数；由命题 7.5(4)，$K(B)$ 在 $K(S)$ 上代数，再由命题 7.5(3)，$L$ 在 $K(S)$ 上代数。

  (3) 若某个超越基有限，由 (1) 两个超越基互相控制基数。若 $A, B$ 都无限，每个 $a \in A$ 在 $K(B_a)$ 上代数，$B_a \subseteq B$ 有限；令 $B' = \bigcup_a B_a$，则 $L$ 在 $K(B')$ 上代数。若有 $b \in B \setminus B'$，则 $b$ 在 $K(B')$ 上代数，与 $B$ 代数无关矛盾，故 $B = B'$，$|B| \le |A| \cdot \aleph_0 = |A|$；对称地 $|A| \le |B|$。 $\blacksquare$

#### 例 7.20（几何宇宙：超越次数即维数）

  (a) $k(x_1, \dots, x_n)$ 在 $k$ 上的超越次数为 $n$。(b) 设 $e_1, \dots, e_n$ 为 $x_1, \dots, x_n$ 的初等对称多项式。每个 $x_i$ 是 $\prod_j (T - x_j) = T^n - e_1 T^{n-1} + \dots + (-1)^n e_n$ 的根，故 $k(x_1, \dots, x_n)$ 在 $k(e_1, \dots, e_n)$ 上代数；由定理 7.19(2)，$\{e_1, \dots, e_n\}$ 含一个超越基，而超越基恰有 $n$ 个元素，故 $e_1, \dots, e_n$ 代数无关。(c) 设 $\operatorname{char} k \ne 2$。$x^3 - x$ 在 $k(x)$ 中不是平方，曲线 $y^2 = x^3 - x$ 的函数域 $k(x)[y]/(y^2 - x^3 + x)$ 以 $\{x\}$ 为超越基，超越次数为 $1$。一般地，有限生成的 $k$-代数整环的 Krull 维数等于其分式域的超越次数（第 9.3 节）。

> **注 7.21**：由定理 7.15 与定理 7.19，两个代数闭域同构当且仅当它们的特征相同，且在素域上的超越次数相同。取 ${\mathbb{C}}/{\mathbb{Q}}$ 的一个超越基 $S$（不可数集），$S$ 的任一置换诱导 ${\mathbb{Q}}(S)$ 的自同构，再由定理 7.15(2)(3) 延拓为 ${\mathbb{C}}$ 的自同构；因此 $\operatorname{Aut}({\mathbb{C}})$ 非常大，而其中连续的只有恒等映射与复共轭。

## 7.2 可分、正规与 Galois 基本定理

### 7.2.1 可分性与完全域

多项式 $f = \sum a_i x^i \in K[x]$ 的形式导数为 $f' = \sum i a_i x^{i-1}$，满足通常的求导法则；但在特征 $p$ 中 $(x^p)' = 0$。

> [!IMPORTANT] 引理 7.22
> 设 $L/K$ 为扩张，$f, g \in K[x]$ 不全为零。则 $f, g$ 在 $K[x]$ 中的首一最大公因式也是它们在 $L[x]$ 中的最大公因式。特别地，$K[x]$ 中互异的首一不可约多项式在任何扩张中都没有公共根。

**证明.** 设 $r = \gcd_{K}(f,g)$，$r_L = \gcd_{L}(f,g)$。$r$ 是 $f, g$ 在 $L[x]$ 中的公因式，故 $r \mid r_L$；而 Bézout 等式 $r = af + bg$（$a, b \in K[x]$）表明 $r_L \mid r$。两者首一，故相等。 $\blacksquare$

> [!IMPORTANT] 命题 7.23（导数判据）
> 设 $0 \ne f \in K[x]$，$L$ 为 $f$ 的分裂域。
>
> 1. $f$ 的根 $\alpha$ 是重根当且仅当 $f'(\alpha) = 0$。
> 2. $f$ 在 $L$ 中无重根当且仅当 $\gcd(f, f') = 1$。
> 3. 若 $f$ 不可约，则 $f$ 有重根 $\iff$ $f' = 0$ $\iff$ $\operatorname{char} K = p > 0$ 且 $f \in K[x^p]$。

**证明.** (1) 写 $f = (x - \alpha)^m g$，$g(\alpha) \ne 0$，则 $f' = m(x-\alpha)^{m-1} g + (x-\alpha)^m g'$，故 $f'(\alpha) = 0 \iff m \ge 2$。(2) 若 $\gcd(f, f') = 1$，由引理 7.22，二者在 $L$ 中无公共根，由 (1) 无重根；若 $r = \gcd(f, f')$ 非常数，则 $r \mid f$ 在 $L$ 上分裂，$r$ 的根是 $f$ 与 $f'$ 的公共根，即重根。(3) $f$ 不可约且 $\deg f' < \deg f$，故 $\gcd(f, f') \ne 1$ 当且仅当 $f' = 0$；而 $f' = \sum i a_i x^{i-1} = 0$ 当且仅当对一切 $i$ 有 $i a_i = 0$，即 $\operatorname{char} K = p > 0$ 且 $a_i \ne 0$ 仅当 $p \mid i$。 $\blacksquare$

> [!NOTE] 定义 7.24（可分性）
> 非零多项式 $f \in K[x]$ 称为**可分**（separable）的，若 $\gcd(f, f') = 1$，即 $f$ 在分裂域中无重根。代数元 $\alpha$ 称为在 $K$ 上可分，若 $m_{\alpha,K}$ 可分；代数扩张 $L/K$ 称为**可分扩张**，若 $L$ 的每个元素都在 $K$ 上可分。

由于 $\gcd(f, f')$ 可用 Euclid 算法在 $K[x]$ 中算出，域同构 $\sigma$ 保持可分性：$f$ 可分当且仅当 $\sigma f$ 可分。因此定理 7.11(2) 中“$\sigma f$ 在 $L'$ 中无重根”等价于“$f$ 可分”。若 $\alpha$ 在 $K$ 上可分，则对任意中间域 $M$，$m_{\alpha,M} \mid m_{\alpha,K}$，故 $\alpha$ 在 $M$ 上也可分。

> [!NOTE] 定义 7.25（完全域）
> 域 $K$ 称为**完全域**（perfect field），若 $\operatorname{char} K = 0$，或 $\operatorname{char} K = p > 0$ 且 Frobenius 映射 $a \mapsto a^p$ 是 $K$ 到自身的满射，即 $K = K^p$。

> [!IMPORTANT] 定理 7.26
> 域 $K$ 完全，当且仅当 $K[x]$ 中每个不可约多项式可分，当且仅当 $K$ 的每个代数扩张都可分。

**证明.** 后两个条件等价，因为代数元的极小多项式不可约，而首一不可约多项式是它的任一根的极小多项式。特征 $0$ 时，由命题 7.23(3) 不可约多项式都可分。设 $\operatorname{char} K = p$。若 $K = K^p$，则 $K[x^p]$ 中的多项式 $\sum a_i x^{ip} = (\sum b_i x^i)^p$（取 $b_i^p = a_i$）都不是不可约的，于是不可约多项式不在 $K[x^p]$ 中，从而可分。反之设 $a \in K$ 不是 $p$ 次幂，取 $x^p - a$ 在某扩张中的根 $\beta$，则 $x^p - a = (x - \beta)^p$。它的首一因子形如 $(x - \beta)^r$；当 $0 < r < p$ 时，其 $x^{r-1}$ 项系数 $-r\beta$ 不在 $K$ 中（否则 $\beta \in K$，$a = \beta^p$），故 $x^p - a$ 不可约且不可分。 $\blacksquare$

#### 例 7.27

  (a) 有限域是完全域：Frobenius 是单射，在有限集上即为满射。代数闭域是完全域。(b) $K = {\mathbb{F}}_p(t)$ 不是完全域：$t$ 不是 $p$ 次幂（若 $t\,h^p = g^p$，$g, h \in {\mathbb{F}}_p[t]$，$h \ne 0$，则左端次数模 $p$ 余 $1$，右端次数被 $p$ 整除），$x^p - t$ 在 $K$ 上不可约，而在其分裂域 ${\mathbb{F}}_p(t^{1/p})$ 中等于 $(x - t^{1/p})^p$，扩张 ${\mathbb{F}}_p(t^{1/p})/{\mathbb{F}}_p(t)$ 不可分。

> **注 7.28（可分性的几何刻画）**：
  设 $L/K$ 有限。$L/K$ 可分当且仅当 $L \otimes_K \overline K$ 是约化环，此时 $L \otimes_K \overline K \cong \overline K^{\,[L:K]}$。对单扩张 $L = K[x]/(f)$ 这可直接看出：$L \otimes_K \overline K \cong \overline K[x]/(f)$，由中国剩余定理它约化当且仅当 $f$ 在 $\overline K$ 中无重根；一般情形：若 $L/K$ 可分，由本原元定理（定理 7.39）归结到单扩张；若有不可分元 $\alpha \in L$，则非约化环 $K(\alpha) \otimes_K \overline K$ 是 $L \otimes_K \overline K$ 的子环（$\overline K$ 在 $K$ 上平坦）。有限个有限可分扩张的乘积称为 $K$ 上的（有限）平展代数，它们是域的平展景的基本对象（第 12.3 节）。对有限生成的非代数扩张，可分性借助可分超越基（使 $L/K(S)$ 为可分代数扩张的超越基 $S$）来定义；一般扩张称为可分的，若它的每个有限生成子扩张都有可分超越基。完全域恰是其一切扩张都可分的域。

### 7.2.2 正规扩张、Artin 引理与 Galois 扩张

> [!NOTE] 定义 7.29（正规扩张）
> 代数扩张 $L/K$ 称为**正规**（normal）的，若 $K[x]$ 中每个在 $L$ 中有根的不可约多项式都在 $L$ 上分裂。

> [!IMPORTANT] 定理 7.30
> 有限扩张 $L/K$ 正规，当且仅当 $L$ 是某个 $f \in K[x]$ 在 $K$ 上的分裂域。

**证明.** 若 $L/K$ 正规，写 $L = K(\alpha_1, \dots, \alpha_r)$，则 $L$ 是 $\prod_i m_{\alpha_i,K}$ 的分裂域。反之设 $L$ 是 $f$ 的分裂域，$\pi \in K[x]$ 不可约且有根 $\alpha \in L$。取 $\pi$ 在 $L$ 上的分裂域 $E$，设 $\beta \in E$ 是 $\pi$ 的任一根，要证 $\beta \in L$。由命题 7.8，有 $K$-同构 $\sigma : K(\alpha) \to K(\beta)$，$\alpha \mapsto \beta$。$L$ 是 $f$ 在 $K(\alpha)$ 上的分裂域，$L(\beta)$ 是 $f = \sigma f$ 在 $K(\beta)$ 上的分裂域；由定理 7.11(2)，$[L:K(\alpha)] = [L(\beta):K(\beta)]$。又 $[K(\alpha):K] = [K(\beta):K] = \deg\pi$，故 $[L:K] = [L(\beta):K]$，而 $L \subseteq L(\beta)$，所以 $L = L(\beta)$，$\beta \in L$。 $\blacksquare$

> [!NOTE] 定义 7.31（Galois 扩张）
> 有限扩张 $L/K$ 称为 **Galois 扩张**（Galois extension），若它既正规又可分；此时记 $\operatorname{Gal}(L/K) = \operatorname{Aut}(L/K)$，称为 $L/K$ 的 Galois 群。对 $L$ 的自同构群的子群 $H$，记其**不动域**（fixed field）为 $L^H = \{a \in L \mid \sigma(a) = a,\ \forall \sigma \in H\}$。

> [!IMPORTANT] 引理 7.32（Artin 引理）
> 设 $G$ 是域 $E$ 的有限自同构群，$F = E^G$，则 $[E:F] \le |G|$。

**证明.** 设 $G = \{\sigma_1 = \mathrm{id}, \sigma_2, \dots, \sigma_m\}$，$\alpha_1, \dots, \alpha_n \in E$，$n > m$，要证它们在 $F$ 上线性相关。考虑 $E$ 上的齐次线性方程组
  
$$
\textstyle\sum_{j=1}^n \sigma_i(\alpha_j)\, x_j = 0 \qquad (i = 1, \dots, m).
$$

  它有 $m$ 个方程、$n > m$ 个未知数，故有非零解。取非零分量个数最少的解 $c = (c_1, \dots, c_n)$，重排 $\alpha_j$ 并把 $c$ 整体乘以非零常数后可设 $c_1 = 1$。若某个 $c_j \notin F$，取 $\tau \in G$ 使 $\tau(c_j) \ne c_j$。把 $\tau$ 作用于方程组，由于 $\{\tau\sigma_1, \dots, \tau\sigma_m\} = G$ 只是重排了方程，$\tau(c) = (\tau(c_1), \dots, \tau(c_n))$ 仍是解。于是 $c - \tau(c)$ 是解，其第一个分量为 $0$、第 $j$ 个分量非零，且在 $c$ 为零的位置也为零，它是非零分量比 $c$ 更少的非零解，矛盾。故 $c \in F^n$，而 $\sigma_1 = \mathrm{id}$ 对应的方程给出非平凡关系 $\sum_j c_j \alpha_j = 0$。 $\blacksquare$

> [!IMPORTANT] 定理 7.33（Galois 扩张的等价刻画）
> 对有限扩张 $L/K$，以下条件等价：
>
> 1. $L$ 是 $K$ 上某个可分多项式的分裂域；
> 2. $|\operatorname{Aut}(L/K)| = [L:K]$；
> 3. $L^{\operatorname{Aut}(L/K)} = K$；
> 4. 存在 $L$ 的有限自同构群 $G$ 使 $K = L^G$；
> 5. $L/K$ 正规且可分，即 $L/K$ 是 Galois 扩张。
>
>   并且 (d) 中的 $G$ 必等于 $\operatorname{Gal}(L/K)$。

**证明.** (a)$\Rightarrow$(b)：在定理 7.11(2) 中取 $K' = K$、$L' = L$、$\sigma = \mathrm{id}_K$。

  (b)$\Rightarrow$(c)：令 $G = \operatorname{Aut}(L/K)$，$F = L^G \supseteq K$。$G$ 中的元素固定 $F$，故 $G = \operatorname{Aut}(L/F)$；由推论 7.9，$[L:K] = |G| \le [L:F] \le [L:K]$，于是 $[F:K] = 1$。

  (c)$\Rightarrow$(d)：取 $G = \operatorname{Aut}(L/K)$，它是有限群（推论 7.9）。

  (d)$\Rightarrow$(e)：任取 $\alpha \in L$，设其 $G$-轨道由互异元素 $\alpha = \alpha_1, \dots, \alpha_r$ 组成，令 $g = \prod_{i=1}^r (x - \alpha_i)$。$G$ 的元素置换这些 $\alpha_i$，从而固定 $g$ 的系数，$g \in L^G[x] = K[x]$，于是 $m_{\alpha,K} \mid g$。另一方面每个 $\alpha_i = \sigma(\alpha)$ 都是 $m_{\alpha,K}$ 的根，故 $m_{\alpha,K} = g$：它在 $L$ 上分裂且无重根。

  (e)$\Rightarrow$(a)：写 $L = K(\alpha_1, \dots, \alpha_r)$，令 $f$ 为互异的 $m_{\alpha_i,K}$ 之积。每个因子可分且在 $L$ 上分裂；由引理 7.22，互异的首一不可约因子无公共根，故 $f$ 可分，$L$ 是 $f$ 的分裂域。

  最后，在 (d) 中 $G \subseteq \operatorname{Gal}(L/K)$，由推论 7.9 与 Artin 引理，$|\operatorname{Gal}(L/K)| \le [L:K] \le |G|$，故 $G = \operatorname{Gal}(L/K)$。 $\blacksquare$

> [!IMPORTANT] 推论 7.34（Artin 定理）
> 设 $G$ 是域 $E$ 的有限自同构群，则 $E/E^G$ 是 Galois 扩张，$\operatorname{Gal}(E/E^G) = G$，$[E:E^G] = |G|$。

**证明.** 由 Artin 引理 $E/E^G$ 有限，再用定理 7.33 的 (d) 与 (b)。 $\blacksquare$

> **注 7.35**：
  (d)$\Rightarrow$(e) 的证明表明：若 $L/K$ 是 Galois 扩张，则 $\alpha \in L$ 的极小多项式是 $\prod_i (x - \alpha_i)$，$\alpha_i$ 跑遍 $\alpha$ 的 $\operatorname{Gal}(L/K)$-轨道，即 $\alpha$ 的共轭恰为它的轨道。另外，若 $L/K$ 是 Galois 扩张且 $K \subseteq M \subseteq L$，则 $L/M$ 也是 Galois 扩张：$L$ 仍是同一个可分多项式在 $M$ 上的分裂域。

> [!IMPORTANT] 命题 7.36（正规闭包）
> 设 $L = K(\alpha_1, \dots, \alpha_r)$ 是有限扩张，$f = \prod_i m_{\alpha_i,K}$，$N$ 为 $f$ 在 $L$ 上的分裂域。则 $N$ 也是 $f$ 在 $K$ 上的分裂域，故 $N/K$ 是有限正规扩张；若中间域 $L \subseteq N' \subseteq N$ 使 $N'/K$ 正规，则 $N' = N$。若 $L/K$ 可分，则 $N/K$ 是 Galois 扩张。称 $N$ 为 $L/K$ 的**正规闭包**（normal closure），$L/K$ 可分时也称 **Galois 闭包**（Galois closure）。

**证明.** 各 $\alpha_i$ 是 $f$ 的根，故 $N = L(f \text{ 的根}) = K(f \text{ 的根})$ 是 $f$ 在 $K$ 上的分裂域，由定理 7.30 正规。若 $N' \supseteq L$ 且 $N'/K$ 正规，则不可约的 $m_{\alpha_i,K}$ 在 $N'$ 中有根 $\alpha_i$，从而在 $N'$ 上分裂，$f$ 的根全在 $N'$ 中，$N' = N$。若 $L/K$ 可分，各 $m_{\alpha_i,K}$ 可分，互异者之积 $g$ 可分（引理 7.22），而 $N$ 也是 $g$ 在 $K$ 上的分裂域，由定理 7.33(a) 知 $N/K$ 是 Galois 扩张。 $\blacksquare$

### 7.2.3 Galois 基本定理

> [!IMPORTANT] 定理 7.37（Galois 基本定理）
> 设 $L/K$ 是有限 Galois 扩张，$G = \operatorname{Gal}(L/K)$。则映射
>
> $$
> H \longmapsto L^H, \qquad M \longmapsto \operatorname{Gal}(L/M)
> $$
>
>   是 $G$ 的子群集合与中间域 $K \subseteq M \subseteq L$ 集合之间互逆的双射，且反转包含关系：$H_1 \subseteq H_2 \iff L^{H_1} \supseteq L^{H_2}$。对相互对应的 $H \leftrightarrow M$：
>
> 1. $|H| = [L:M]$，$[G:H] = [M:K]$；
> 2. 对 $\sigma \in G$，有 $\sigma(M) \leftrightarrow \sigma H \sigma^{-1}$；
> 3. $M/K$ 是 Galois 扩张当且仅当 $H \trianglelefteq G$；此时限制映射 $G \to \operatorname{Gal}(M/K)$ 是满射，核为 $H$，故 $G/H \cong \operatorname{Gal}(M/K)$；
> 4. 若 $M_i \leftrightarrow H_i$（$i = 1, 2$），则合成域 $M_1M_2 \leftrightarrow H_1 \cap H_2$，$M_1 \cap M_2 \leftrightarrow \langle H_1, H_2\rangle$。

```mermaid
flowchart LR
    n0_0["L"]
    n0_1["\1\"]
    n1_0["M }'']"]
    n1_1["H"]
    n2_0["K"]
    n2_1["G"]
    n0_0 -->|"|H|"| n1_0
    n0_1 --> n1_1
    n1_0 --> n2_0
    n1_1 --> n2_1
```

**证明.** **双射**。对子群 $H$，由 Artin 定理（推论 7.34），$\operatorname{Gal}(L/L^H) = H$。对中间域 $M$，$L/M$ 是 Galois 扩张（注 7.35），由定理 7.33(c)，$L^{\operatorname{Gal}(L/M)} = M$。两个映射显然都反转包含关系，互逆后即得“当且仅当”。

  (1) 由 Artin 定理 $[L:L^H] = |H|$，再由塔定律 $[M:K] = [L:K]/[L:M] = |G|/|H|$。

  (2) 对 $\tau \in G$：$\tau \in \operatorname{Gal}(L/\sigma M)$ 当且仅当 $\tau\sigma(a) = \sigma(a)$ 对一切 $a \in M$ 成立，当且仅当 $\sigma^{-1}\tau\sigma \in H$，即 $\tau \in \sigma H\sigma^{-1}$。

  (3) $L$ 的元素在 $K$ 上可分，故 $M/K$ 自动可分，只需考察正规性。断言：$M/K$ 正规当且仅当对一切 $\sigma \in G$ 有 $\sigma(M) = M$。若 $M/K$ 正规，$a \in M$，则 $\sigma(a)$ 是 $m_{a,K}$ 的根，而 $m_{a,K}$ 在 $M$ 上分裂，故 $\sigma(M) \subseteq M$，比较次数得等号。反之，由注 7.35，$m_{a,K}$ 的根是诸 $\sigma(a)$（$\sigma \in G$），都在 $M$ 中。由 (2) 与双射，“$\sigma(M) = M$ 对一切 $\sigma$ 成立”等价于“$\sigma H\sigma^{-1} = H$ 对一切 $\sigma$ 成立”。此时限制给出同态 $G \to \operatorname{Aut}(M/K) = \operatorname{Gal}(M/K)$，其核为 $\{\sigma : \sigma|_M = \mathrm{id}\} = H$；像的阶为 $|G|/|H| = [M:K] = |\operatorname{Gal}(M/K)|$，故为满射。

  (4) $M_1M_2$ 是包含 $M_1, M_2$ 的最小中间域，在反序双射下对应包含于 $H_1, H_2$ 的最大子群 $H_1 \cap H_2$；同理 $M_1 \cap M_2$ 对应包含 $H_1, H_2$ 的最小子群 $\langle H_1, H_2\rangle$。 $\blacksquare$

> **注 7.38**：
  两个中间域 $M, M'$ 在 $K$ 上同构当且仅当对应的子群共轭。事实上，若 $\varphi : M \to M'$ 是 $K$-同构，取 $f \in K[x]$ 可分且以 $L$ 为分裂域，则 $L$ 同时是 $f$ 在 $M$ 与 $M'$ 上的分裂域，由定理 7.11(2)，$\varphi$ 延拓为某个 $\sigma \in G$，于是 $M' = \sigma(M)$，再用 (2)。

### 7.2.4 本原元定理与三个范例

> [!IMPORTANT] 定理 7.39（本原元定理）
> 设 $L = K(\alpha, \beta_1, \dots, \beta_r)$ 是有限扩张，且 $\beta_1, \dots, \beta_r$ 在 $K$ 上可分，则存在 $\gamma \in L$ 使 $L = K(\gamma)$。特别地，有限可分扩张都是单扩张。

**证明.** 若 $K$ 有限，则 $L$ 有限，$L^\times$ 是循环群（命题 7.44），取其生成元为 $\gamma$ 即可。设 $K$ 无限。由于 $K(\alpha, \beta_1) = K(\alpha')$ 后可继续处理 $K(\alpha', \beta_2, \dots)$，只需证 $L = K(\alpha, \beta)$、$\beta$ 可分的情形。设 $f = m_{\alpha,K}$，$g = m_{\beta,K}$，在 $fg$ 的一个包含 $L$ 的分裂域 $N$ 中，$f$ 的根为 $\alpha = a_1, \dots, a_s$，$g$ 的根为互异的 $\beta = b_1, \dots, b_t$。对 $j \ne 1$，方程 $a_i + cb_j = \alpha + c\beta$ 至多有一个解 $c$；$K$ 无限，可取 $c \in K$ 避开这有限个值。令 $\gamma = \alpha + c\beta$。多项式 $g(x)$ 与 $h(x) = f(\gamma - cx)$ 都属于 $K(\gamma)[x]$，并以 $\beta$ 为公共根；若某个 $b_j$（$j \ne 1$）是 $h$ 的根，则 $\gamma - cb_j = a_i$ 对某个 $i$ 成立，与 $c$ 的选取矛盾。$g$ 无重根，故在 $N[x]$ 中 $\gcd(g, h) = x - \beta$；由引理 7.22，它也是二者在 $K(\gamma)[x]$ 中的最大公因式，于是 $\beta \in K(\gamma)$，$\alpha = \gamma - c\beta \in K(\gamma)$。 $\blacksquare$

> **注 7.40**：
  若 $L/K$ 是 Galois 扩张，由注 7.35，$[K(\gamma):K]$ 等于 $\gamma$ 的 $\operatorname{Gal}(L/K)$-轨道长度；故 $\gamma$ 是本原元当且仅当它不被任何非平凡元素固定。没有可分性假设时本原元可以不存在：$K = {\mathbb{F}}_p(s, t)$、$L = K(s^{1/p}, t^{1/p})$ 时 $[L:K] = p^2$，但每个 $\gamma \in L$ 满足 $\gamma^p \in K$，$[K(\gamma):K] \le p$（习题 7.5）。

#### 例 7.41（${\mathbb{Q}}(\sqrt2, \sqrt3)$ 与 Klein 四元群）

  $L = {\mathbb{Q}}(\sqrt2, \sqrt3)$ 是可分多项式 $(x^2-2)(x^2-3)$ 的分裂域，$[L:{\mathbb{Q}}] = 4$（例 7.6(b)），故 $|\operatorname{Gal}(L/{\mathbb{Q}})| = 4$。每个自同构把 $\sqrt2 \mapsto \pm\sqrt2$、$\sqrt3 \mapsto \pm\sqrt3$，至多四种选择，因而全部实现：$G = \{1, \sigma, \tau, \sigma\tau\} \cong {\mathbb{Z}}/2 \times {\mathbb{Z}}/2$，其中 $\sigma$ 只改变 $\sqrt2$ 的符号，$\tau$ 只改变 $\sqrt3$ 的符号。三个 $2$ 阶子群 $\langle\sigma\rangle, \langle\tau\rangle, \langle\sigma\tau\rangle$ 分别对应 ${\mathbb{Q}}(\sqrt3), {\mathbb{Q}}(\sqrt2), {\mathbb{Q}}(\sqrt6)$，它们是 $L$ 的全部二次子域。$\gamma = \sqrt2 + \sqrt3$ 的轨道 $\{\pm\sqrt2 \pm \sqrt3\}$ 有 $4$ 个元素，故 $L = {\mathbb{Q}}(\gamma)$，且
  
$$
m_{\gamma,{\mathbb{Q}}} = \textstyle\prod (x \mp \sqrt2 \mp \sqrt3) = x^4 - 10x^2 + 1.
$$

#### 例 7.42（${\mathbb{Q}}(\sqrt[3]{2}, \omega)$ 与 $S_3$）

  令 $\theta = \sqrt[3]2 \in {\mathbb{R}}$，$\omega = e^{2\pi i/3}$。$L = {\mathbb{Q}}(\theta, \omega)$ 是 $x^3 - 2$ 的分裂域，根为 $\theta, \omega\theta, \omega^2\theta$。$[{\mathbb{Q}}(\theta):{\mathbb{Q}}] = 3$，$\omega \notin {\mathbb{Q}}(\theta) \subseteq {\mathbb{R}}$，故 $[L:{\mathbb{Q}}] = 6$。$G = \operatorname{Gal}(L/{\mathbb{Q}})$ 忠实地置换三个根，$|G| = 6$，故 $G \cong S_3$。令
  
$$
\begin{aligned}
      \sigma &: \theta \mapsto \omega\theta,\ \ \omega \mapsto \omega, \\
      \tau &: \theta \mapsto \theta,\ \ \omega \mapsto \omega^2,
    \end{aligned}
$$

  则 $\sigma^3 = \tau^2 = 1$，$\tau\sigma\tau = \sigma^{-1}$。子群与不动域的对应为：$\langle\sigma\rangle \leftrightarrow {\mathbb{Q}}(\omega)$（$2$ 次，Galois）；$\langle\tau\rangle \leftrightarrow {\mathbb{Q}}(\theta)$，$\langle\sigma\tau\rangle \leftrightarrow {\mathbb{Q}}(\omega^2\theta)$，$\langle\sigma^2\tau\rangle \leftrightarrow {\mathbb{Q}}(\omega\theta)$（$3$ 次，非 Galois，三者两两共轭）。例如 $\sigma\tau(\omega^2\theta) = \sigma(\omega\theta) = \omega^2\theta$，而 $[{\mathbb{Q}}(\omega^2\theta):{\mathbb{Q}}] = 3 = [G:\langle\sigma\tau\rangle]$。若写 $\rho(\omega) = \omega^{a}$、$\rho(\theta) = \omega^{b}\theta$（$a \in {\mathbb{F}}_3^\times$，$b \in {\mathbb{F}}_3$），则 $\rho \mapsto \left(\begin{smallmatrix} a & b \\ 0 & 1 \end{smallmatrix}\right)$ 是 $G$ 到 $\mathrm{GL}_2({\mathbb{F}}_3)$ 中仿射子群的同构：$\rho_1\rho_2(\theta) = \omega^{a_1b_2 + b_1}\theta$ 恰与矩阵乘法一致。

#### 例 7.43（$x^4 - 2$ 的分裂域与 $D_4$）

  令 $\theta = \sqrt[4]2 > 0$。由 Eisenstein 判别法 $x^4 - 2$ 在 ${\mathbb{Q}}$ 上不可约，根为 $\pm\theta, \pm i\theta$，分裂域 $L = {\mathbb{Q}}(\theta, i)$。由 ${\mathbb{Q}}(\theta) \subseteq {\mathbb{R}}$ 得 $[L:{\mathbb{Q}}] = 8$。$\sigma(\theta) \in \{\pm\theta, \pm i\theta\}$、$\sigma(i) = \pm i$ 至多 $8$ 种组合，而 $|G| = 8$，故全部实现。令 $r : \theta \mapsto i\theta,\ i \mapsto i$；$s : \theta \mapsto \theta,\ i \mapsto -i$（复共轭）。则 $r^4 = s^2 = 1$，$srs = r^{-1}$，$G = \langle r, s\rangle \cong D_4$，即以四个根为顶点的正方形的对称群。$D_4$ 的 $10$ 个子群与不动域如下表；验证时只需检查表中的域被子群固定，且其次数等于子群的指数。例如 $rs((1+i)\theta) = (1-i)\cdot i\theta = (1+i)\theta$，$r^2$ 固定 $\theta^2 = \sqrt2$ 与 $i$。

  
    
    
| 子群 $H$ | $\|H\|$ | 不动域 $L^H$ | $H \trianglelefteq G$ |
| --- | --- | --- | --- |
| $\{1\}$ | 1 | ${\mathbb{Q}}(\theta, i)$ | 是 |
| $\langle r^2\rangle$ | 2 | ${\mathbb{Q}}(\sqrt2, i)$ | 是 |
| $\langle s\rangle$ | 2 | ${\mathbb{Q}}(\theta)$ | 否 |
| $\langle r^2 s\rangle$ | 2 | ${\mathbb{Q}}(i\theta)$ | 否 |
| $\langle rs\rangle$ | 2 | ${\mathbb{Q}}((1+i)\theta)$ | 否 |
| $\langle r^3 s\rangle$ | 2 | ${\mathbb{Q}}((1-i)\theta)$ | 否 |
| $\langle r\rangle$ | 4 | ${\mathbb{Q}}(i)$ | 是 |
| $\langle r^2, s\rangle$ | 4 | ${\mathbb{Q}}(\sqrt2)$ | 是 |
| $\langle r^2, rs\rangle$ | 4 | ${\mathbb{Q}}(\sqrt{-2})$ | 是 |
| $G$ | 8 | ${\mathbb{Q}}$ | 是 |

  
  子域格如下（连线表示包含，自下而上每步次数为 $2$）：${\mathbb{Q}}(\sqrt2)$ 含于 ${\mathbb{Q}}(\theta)$、${\mathbb{Q}}(i\theta)$、${\mathbb{Q}}(\sqrt2, i)$，因为 $\theta^2 = \sqrt2$、$(i\theta)^2 = -\sqrt2$；${\mathbb{Q}}(\sqrt{-2})$ 含于 ${\mathbb{Q}}(\sqrt2, i)$、${\mathbb{Q}}((1 \pm i)\theta)$，因为 $((1 \pm i)\theta)^2 = \pm 2\sqrt{-2}$。
  
```mermaid
flowchart LR
    n0_2["L"]
    n1_0["Q(θ)"]
    n1_1["Q(iθ)"]
    n1_2["Q(\sqrt2, i)"]
    n1_3["Q((1+i)θ)"]
    n1_4["Q((1-i)θ)"]
    n2_1["Q(\sqrt2)"]
    n2_2["Q(i)"]
    n2_3["Q(\sqrt-2)"]
    n3_2["Q"]
    n0_2 --> n1_0
    n0_2 --> n1_1
    n0_2 --> n1_2
    n0_2 --> n1_3
    n0_2 --> n1_4
    n2_1 --> n1_0
    n2_1 --> n1_1
    n2_1 --> n1_2
    n2_2 --> n1_2
    n2_3 --> n1_2
    n2_3 --> n1_3
    n2_3 --> n1_4
    n3_2 --> n2_1
    n3_2 --> n2_2
    n3_2 --> n2_3
```

  正规子群恰对应 Galois 子扩张。$r\langle s\rangle r^{-1} = \langle r^2 s\rangle$ 与 $r({\mathbb{Q}}(\theta)) = {\mathbb{Q}}(i\theta)$ 相互印证（注 7.38）。$((1+i)\theta)^2 = 2i\sqrt2$，故 $(1+i)\theta$ 的极小多项式是 $x^4 + 8$。

> [!WARNING] Galois 对应失效的两种方式与正规性的传递
> - **缺少正规性**：令 $\theta = \sqrt[3]2 \in {\mathbb{R}}$。${\mathbb{Q}}(\theta)/{\mathbb{Q}}$ 可分但不正规，$x^3 - 2$ 的另两个根不是实数。任何自同构把 $\theta$ 送到 $x^3 - 2$ 在 ${\mathbb{Q}}(\theta)$ 中的根，只能是 $\theta$ 本身，故 $\operatorname{Aut}({\mathbb{Q}}(\theta)/{\mathbb{Q}}) = 1$，其不动域是 ${\mathbb{Q}}(\theta) \ne {\mathbb{Q}}$。补救办法是换成 Galois 闭包 ${\mathbb{Q}}(\theta, \omega)$（命题 7.36）。
> - **缺少可分性**：$L = {\mathbb{F}}_p(t^{1/p})$ 是 $x^p - t$ 在 $K = {\mathbb{F}}_p(t)$ 上的分裂域，因而正规，但 $x^p - t = (x - t^{1/p})^p$ 只有一个根，$|\operatorname{Aut}(L/K)| = 1 < p = [L:K]$。这一障碍无法通过扩大 $L$ 消除：Galois 扩张中的元素都可分，而 $t^{1/p}$ 不可分。度量它的是不可分次数 $[L:K]/[L:K]_s$，其中可分次数 $[L:K]_s$ 是 $L$ 到 $\overline K$ 的 $K$-嵌入个数，此例中为 $1$。
> - **正规性不可传递**：${\mathbb{Q}} \subset {\mathbb{Q}}(\sqrt2) \subset {\mathbb{Q}}(\sqrt[4]2)$ 每一步都是 $2$ 次扩张，从而正规（$2$ 次多项式有一根则另一根也在域内），但 ${\mathbb{Q}}(\sqrt[4]2)/{\mathbb{Q}}$ 不正规。在例 7.43 中这对应于 $\langle s\rangle \trianglelefteq \langle r^2, s\rangle \trianglelefteq G$，而 $\langle s\rangle$ 在 $G$ 中不正规。

## 7.3 有限域与分圆扩张

### 7.3.1 有限域的存在、唯一与 Frobenius

> [!IMPORTANT] 命题 7.44
> 域 $K$ 的乘法群 $K^\times$ 的任一有限子群 $G$ 都是循环群。

**证明.** 设 $|G| = n$，对 $d \mid n$ 记 $\psi(d)$ 为 $G$ 中阶为 $d$ 的元素个数。若有阶为 $d$ 的元素 $a$，则 $\langle a\rangle$ 的 $d$ 个元素都是 $x^d - 1$ 的根；该多项式在 $K$ 中至多有 $d$ 个根，故 $G$ 中阶为 $d$ 的元素都在 $\langle a\rangle$ 中，共 $\varphi(d)$ 个。因此 $\psi(d) \in \{0, \varphi(d)\}$。又 $\sum_{d \mid n}\psi(d) = n = \sum_{d\mid n}\varphi(d)$（后一等式按阶统计 ${\mathbb{Z}}/n$ 的元素），故 $\psi(d) = \varphi(d)$ 对一切 $d \mid n$ 成立，特别地 $\psi(n) = \varphi(n) \ge 1$。 $\blacksquare$

> [!IMPORTANT] 定理 7.45（有限域的结构）
> 设 $p$ 为素数。
>
> 1. 有限域 $E$ 的特征是某个素数 $p$，且 $|E| = p^n$，$n = [E:{\mathbb{F}}_p]$。
> 2. 对每个 $q = p^n$，$x^q - x$ 在 ${\mathbb{F}}_p$ 上的分裂域恰由 $x^q - x$ 的 $q$ 个根组成；每个 $q$ 元域都是 $x^q - x$ 的分裂域，因而彼此同构。记之为 ${\mathbb{F}}_q$。
> 3. ${\mathbb{F}}_{q^n}/{\mathbb{F}}_q$ 是 Galois 扩张，$\operatorname{Gal}({\mathbb{F}}_{q^n}/{\mathbb{F}}_q)$ 是由 **Frobenius 自同构**（Frobenius automorphism）$\operatorname{Frob}_q : a \mapsto a^q$ 生成的 $n$ 阶循环群。
> 4. ${\mathbb{F}}_{p^n}$ 的子域与 $n$ 的正因子一一对应：对 $m \mid n$，唯一的 $p^m$ 元子域是 $\{a \in {\mathbb{F}}_{p^n} \mid a^{p^m} = a\}$。

**证明.** (1) $E$ 的素子域是 ${\mathbb{F}}_p = {\mathbb{Z}}/p$，$E$ 是 $n$ 维 ${\mathbb{F}}_p$-向量空间。

  (2) 设 $E$ 为 $x^q - x$ 的分裂域。其导数为 $-1$，故 $x^q - x$ 可分，有 $q$ 个互异根，记根集为 $S$。在特征 $p$ 中，二项式系数 $\binom{p}{k}$（$0 < k < p$）被 $p$ 整除，故 $(a - b)^p = a^p - b^p$，迭代得 $(a - b)^q = a^q - b^q$；又 $(ab)^q = a^qb^q$，故 $S$ 是子域。$E$ 由 $S$ 生成，所以 $E = S$，$|E| = q$。反之若 $|E| = q$，则 $E^\times$ 的阶为 $q - 1$，每个 $a \in E$ 满足 $a^q = a$，于是 $E$ 恰由 $x^q - x$ 的 $q$ 个根组成，是其分裂域；由定理 7.11(2)，任意两个 $q$ 元域同构。

  (3) 先设 $q = p$，$E = {\mathbb{F}}_{p^n}$。$\operatorname{Frob}_p$ 是 $E$ 的域自同态，单射，从而在有限集上是双射。若 $\operatorname{Frob}_p^k = \mathrm{id}$，则 $E$ 的 $p^n$ 个元素都是 $x^{p^k} - x$ 的根，故 $k \ge n$；又 $\operatorname{Frob}_p^n = \mathrm{id}$。所以 $\langle\operatorname{Frob}_p\rangle$ 的阶为 $n$，其不动域 $\{a : a^p = a\}$ 由 $x^p - x$ 的 $p$ 个根组成，恰为 ${\mathbb{F}}_p$。由 Artin 定理，$E/{\mathbb{F}}_p$ 是 Galois 扩张，$\operatorname{Gal}(E/{\mathbb{F}}_p) = \langle\operatorname{Frob}_p\rangle \cong {\mathbb{Z}}/n$。

  (4) $n$ 阶循环群对每个 $m \mid n$ 恰有一个指数为 $m$ 的子群 $\langle\operatorname{Frob}_p^m\rangle$。由基本定理，其不动域 $\{a : a^{p^m} = a\}$ 是 $E$ 唯一的 $m$ 次子域，有 $p^m$ 个元素；而由塔定律，$E$ 的任一子域在 ${\mathbb{F}}_p$ 上的次数整除 $n$。

  一般的 $q = p^m$：在 $p^{mn}$ 元域中，${\mathbb{F}}_q$ 是 $\langle\operatorname{Frob}_p^m\rangle = \langle\operatorname{Frob}_q\rangle$ 的不动域，由 Artin 定理，这一 $n$ 阶循环群就是 $\operatorname{Gal}({\mathbb{F}}_{q^n}/{\mathbb{F}}_q)$。 $\blacksquare$

#### 例 7.46

  ${\mathbb{F}}_4 = {\mathbb{F}}_2[x]/(x^2+x+1) = \{0, 1, \omega, \omega^2\}$，$\omega^2 = \omega + 1$，$\operatorname{Frob}_2$ 交换 $\omega$ 与 $\omega^2$。${\mathbb{F}}_8 = {\mathbb{F}}_2[x]/(x^3+x+1)$；${\mathbb{F}}_8^\times$ 的阶 $7$ 是素数，故 ${\mathbb{F}}_8$ 中除 $0, 1$ 以外的 $6$ 个元素都是 ${\mathbb{F}}_8^\times$ 的生成元。${\mathbb{F}}_{16}$ 含 ${\mathbb{F}}_4$ 而不含 ${\mathbb{F}}_8$，因为 $2 \mid 4$ 而 $3 \nmid 4$。

> **注 7.47**：
  在 ${\mathbb{F}}_p$ 的代数闭包 $\overline{{\mathbb{F}}}_p$ 中，对每个 $n$ 恰有一个 $p^n$ 元子域（$x^{p^n} - x$ 的根集），且 ${\mathbb{F}}_{p^m} \subseteq {\mathbb{F}}_{p^n} \iff m \mid n$。因此 $\overline{{\mathbb{F}}}_p = \bigcup_n {\mathbb{F}}_{p^{n!}}$，有限子域构成的偏序集同构于按整除排序的正整数集，$\operatorname{Gal}(\overline{{\mathbb{F}}}_p/{\mathbb{F}}_p)$ 是射有限群 $\widehat{\mathbb{Z}}$（第 8.3 节）。在非交换线性宇宙中，若 $f \in {\mathbb{F}}_q[x]$ 是 $n$ 次首一不可约多项式，其友矩阵 $C_f$ 生成的子代数 ${\mathbb{F}}_q[C_f] \subseteq M_n({\mathbb{F}}_q)$ 同构于 ${\mathbb{F}}_q[x]/(f) \cong {\mathbb{F}}_{q^n}$（$C_f$ 的极小多项式是 $f$）；若 $f$ 的根生成 ${\mathbb{F}}_{q^n}^\times$，则 $C_f \in \mathrm{GL}_n({\mathbb{F}}_q)$ 的阶为 $q^n - 1$（Singer 循环）。

### 7.3.2 不可约多项式的计数

记 $\mathcal P_q(d)$ 为 ${\mathbb{F}}_q[x]$ 中 $d$ 次首一不可约多项式的集合，$N_q(d) = |\mathcal P_q(d)|$。Möbius 函数 $\mu$ 定义为：$\mu(1) = 1$；$n$ 有平方因子时 $\mu(n) = 0$；$n$ 为 $r$ 个互异素数之积时 $\mu(n) = (-1)^r$。展开 $\prod_{\ell}(1 - 1)$（$\ell$ 跑遍 $n$ 的素因子）可知 $n > 1$ 时 $\sum_{d \mid n}\mu(d) = 0$。

> [!IMPORTANT] 定理 7.48（不可约多项式计数）
> 在 ${\mathbb{F}}_q[x]$ 中
>
> $$
> x^{q^n} - x = \prod_{d \mid n}\ \prod_{f \in \mathcal P_q(d)} f,
> $$
>
>   因此 $q^n = \sum_{d \mid n} d\,N_q(d)$，且
>
> $$
> N_q(n) = \frac1n \sum_{d \mid n} \mu(d)\, q^{n/d}. \tag{7.1}
> $$

**证明.** $x^{q^n} - x$ 的导数为 $-1$，故它是互异首一不可约多项式之积。只需证明：$f \in \mathcal P_q(d)$ 整除 $x^{q^n} - x$ 当且仅当 $d \mid n$。令 $E = {\mathbb{F}}_q[x]/(f) = {\mathbb{F}}_q(\alpha)$，$\alpha$ 为 $x$ 的像，$|E| = q^d$。若 $d \mid n$，由定理 7.45，$\alpha^{q^d} = \alpha$，反复作用得 $\alpha^{q^n} = \alpha$，于是 $f = m_{\alpha,{\mathbb{F}}_q}$ 整除 $x^{q^n} - x$。反之若 $f \mid x^{q^n} - x$，则 $\alpha^{q^n} = \alpha$，$\operatorname{Frob}_q^n$ 固定 ${\mathbb{F}}_q$ 与 $\alpha$，从而是 $E$ 上的恒等映射；$\operatorname{Frob}_q$ 在 $E$ 上的阶为 $d$，故 $d \mid n$。比较两边次数得 $q^n = \sum_{d \mid n} dN_q(d)$。最后用 Möbius 反演：若 $g(n) = \sum_{d \mid n} h(d)$ 对一切 $n$ 成立，则
  
$$
\textstyle\sum_{d \mid n}\mu(d)\,g(n/d) = \sum_{e \mid n} h(e) \sum_{d \mid n/e}\mu(d) = h(n);
$$

  取 $h(d) = dN_q(d)$、$g(n) = q^n$ 即得 (7.1)（此处经典 Möbius 反演可推广至一般偏序集的关联代数，见卷九·第 1 章）。 $\blacksquare$

> [!IMPORTANT] 推论 7.49
> 对一切 $n \ge 1$ 有 $N_q(n) \ge 1$，且 $\bigl|N_q(n) - q^n/n\bigr| \le 2q^{n/2}/n$。

**证明.** $n = 1$ 时 $N_q(1) = q$。设 $n \ge 2$，$m = \lfloor n/2\rfloor$。$d > 1$ 时 $n/d \le m$，且不同的 $d$ 给出不同的 $n/d$，故
  
$$
\bigl|nN_q(n) - q^n\bigr| \le \sum_{k=1}^{m} q^k < \frac{q^{m+1}}{q-1}.
$$

  右端不超过 $q^{m+1} \le q^n$，故 $nN_q(n) > 0$；它也不超过 $2q^m \le 2q^{n/2}$。 $\blacksquare$

#### 例 7.50

  $N_2(1), \dots, N_2(6)$ 依次为 $2, 1, 2, 3, 6, 9$；例如 $N_2(6) = (2^6 - 2^3 - 2^2 + 2)/6 = 9$。$N_7(3) = (7^3 - 7)/3 = 112$，$N_3(4) = (3^4 - 3^2)/4 = 18$。当 $n = \ell$ 为素数时 $N_q(\ell) = (q^\ell - q)/\ell$，其整除性给出 $q^\ell \equiv q \pmod \ell$（$q$ 为素数幂）的一个证明。定理 7.48 也是有限域上不同次分解算法的基础：对首一的 $f \in {\mathbb{F}}_q[x]$，$\gcd(f, x^{q^d} - x)$ 恰是 $f$ 的次数整除 $d$ 的互异首一不可约因子之积（第 17.3 节）。

### 7.3.3 分圆多项式与分圆域

设 $\operatorname{char} K \nmid n$。$x^n - 1$ 的导数 $nx^{n-1}$ 与它互素，故 $x^n - 1$ 在 $\overline K$ 中有 $n$ 个互异根，构成 $\overline K^\times$ 的 $n$ 阶子群 $\mu_n$，由命题 7.44 它是循环群；其生成元称为**本原 $n$ 次单位根**（primitive $n$-th root of unity），共 $\varphi(n)$ 个。

> [!NOTE] 定义 7.51（分圆多项式）
> 第 $n$ 个**分圆多项式**（cyclotomic polynomial）是 $\Phi_n(x) = \prod_{\zeta} (x - \zeta) \in {\mathbb{C}}[x]$，$\zeta$ 跑遍 ${\mathbb{C}}$ 中的本原 $n$ 次单位根。

每个 $n$ 次单位根恰是唯一一个 $d \mid n$ 的本原 $d$ 次单位根，故 $x^n - 1 = \prod_{d \mid n} \Phi_d(x)$，$\deg \Phi_n = \varphi(n)$。由此 $\Phi_n = (x^n - 1)/\prod_{d \mid n,\, d < n}\Phi_d$ 可归纳计算；整系数多项式被首一整系数多项式整除时，带余除法表明商仍为整系数，故 $\Phi_n \in {\mathbb{Z}}[x]$。例如 $\Phi_p = x^{p-1} + \dots + x + 1$，$\Phi_4 = x^2 + 1$，$\Phi_6 = x^2 - x + 1$，$\Phi_8 = x^4 + 1$，$\Phi_{12} = x^4 - x^2 + 1$。对任意域 $K$，把 $\Phi_n$ 的系数映到 $K$ 中；当 $\operatorname{char} K \nmid n$ 时，$\Phi_n$ 在 $\overline K$ 中的根恰为本原 $n$ 次单位根（对 $n$ 归纳：$x^n - 1$ 无重根，而 $d < n$ 时 $\Phi_d$ 的根恰是本原 $d$ 次单位根）。

> [!IMPORTANT] 命题 7.52
> 设 $\operatorname{char} K \nmid n$，$\zeta \in \overline K$ 为本原 $n$ 次单位根。则 $K(\zeta)$ 是 $x^n - 1$ 的分裂域，是 Galois 扩张；对 $\sigma \in \operatorname{Gal}(K(\zeta)/K)$，存在唯一的 $a_\sigma \in ({\mathbb{Z}}/n)^\times$ 使 $\sigma(\xi) = \xi^{a_\sigma}$ 对一切 $\xi \in \mu_n$ 成立，且 $\chi : \sigma \mapsto a_\sigma$ 是单同态 $\operatorname{Gal}(K(\zeta)/K) \hookrightarrow ({\mathbb{Z}}/n)^\times$。

**证明.** $\mu_n = \langle\zeta\rangle$，故 $K(\zeta)$ 是可分多项式 $x^n - 1$ 的分裂域。$\sigma(\zeta)$ 仍是本原 $n$ 次单位根，可写作 $\zeta^{a}$，$\gcd(a, n) = 1$；对 $\xi = \zeta^k$ 有 $\sigma(\xi) = \zeta^{ak} = \xi^a$。由 $\sigma\tau(\zeta) = \sigma(\zeta^{a_\tau}) = \zeta^{a_\sigma a_\tau}$ 知 $\chi$ 是同态；$\sigma$ 由 $\sigma(\zeta)$ 决定，故 $\chi$ 是单射。 $\blacksquare$

> [!IMPORTANT] 定理 7.53（分圆多项式的不可约性）
> $\Phi_n$ 在 ${\mathbb{Q}}[x]$ 中不可约。因此 $[{\mathbb{Q}}(\zeta_n):{\mathbb{Q}}] = \varphi(n)$，且 $\chi : \operatorname{Gal}({\mathbb{Q}}(\zeta_n)/{\mathbb{Q}}) \to ({\mathbb{Z}}/n)^\times$ 是同构。

**证明.** 设 $\zeta$ 为本原 $n$ 次单位根，$f = m_{\zeta,{\mathbb{Q}}}$。$f$ 是首一整系数多项式 $\Phi_n$ 的首一因子，由 Gauss 引理（第 4.1 节），$f \in {\mathbb{Z}}[x]$，于是 $\Phi_n = fg$，$g \in {\mathbb{Z}}[x]$ 首一。

  **断言**：若 $\xi$ 是 $f$ 的根，$p$ 是不整除 $n$ 的素数，则 $\xi^p$ 也是 $f$ 的根。否则，$\xi^p$ 作为本原 $n$ 次单位根是 $\Phi_n$ 的根，只能是 $g$ 的根，于是 $\xi$ 是 $g(x^p)$ 的根。$f$ 是 $\xi$ 的极小多项式，故 $f \mid g(x^p)$；因 $f$ 首一，带余除法给出 $g(x^p) = f h$，$h \in {\mathbb{Z}}[x]$。记 $u \mapsto \bar u$ 为模 $p$ 约化 ${\mathbb{Z}}[x] \to {\mathbb{F}}_p[x]$。由于 ${\mathbb{F}}_p$ 中 $a^p = a$，且特征 $p$ 中 $(u + v)^p = u^p + v^p$，有 $\bar g(x^p) = \bar g(x)^p$，故 $\bar f\,\bar h = \bar g^{\,p}$。取 $\bar f$ 的一个不可约因子 $\pi$（$\bar f$ 首一且非常数），则 $\pi \mid \bar g$，于是 $\pi^2 \mid \bar f\bar g = \bar\Phi_n$，而 $\bar\Phi_n \mid x^n - 1$。但 $p \nmid n$ 时 $x^n - 1$ 在 ${\mathbb{F}}_p$ 上可分，矛盾。

  对任意与 $n$ 互素的正整数 $a$，写 $a = p_1 \cdots p_k$（素数，都不整除 $n$），反复使用断言知 $\zeta^a$ 是 $f$ 的根。于是全部 $\varphi(n)$ 个本原 $n$ 次单位根都是 $f$ 的根，$f = \Phi_n$。其余结论由命题 7.52 与 $|\operatorname{Gal}({\mathbb{Q}}(\zeta_n)/{\mathbb{Q}})| = [{\mathbb{Q}}(\zeta_n):{\mathbb{Q}}]$ 得出。 $\blacksquare$

#### 例 7.54（${\mathbb{Q}}(\zeta_8)$ 与 ${\mathbb{Q}}(\zeta_7)$）

  (a) 取 $\zeta = \zeta_8 = (1+i)/\sqrt2$，$\Phi_8 = x^4 + 1$，$G \cong ({\mathbb{Z}}/8)^\times = \{1, 3, 5, 7\} \cong {\mathbb{Z}}/2 \times {\mathbb{Z}}/2$（每个元素的平方为 $1$）。三个二次子域：$i = \zeta^2$ 被 $a = 5$ 固定，给出 ${\mathbb{Q}}(i)$；$\zeta + \zeta^{7} = \sqrt2$ 被 $a = 7$ 固定，给出 ${\mathbb{Q}}(\sqrt2)$；$\zeta + \zeta^3 = i\sqrt2$ 被 $a = 3$ 固定，给出 ${\mathbb{Q}}(\sqrt{-2})$。

  (b) 取 $\zeta = \zeta_7$，$G \cong ({\mathbb{Z}}/7)^\times$ 是由 $3$ 生成的 $6$ 阶循环群。$2$ 阶子群 $\{\pm1\}$ 的不动域是 ${\mathbb{Q}}(\zeta + \zeta^{-1})$，$\zeta + \zeta^{-1} = 2\cos(2\pi/7)$ 的极小多项式为 $x^3 + x^2 - 2x - 1$。$3$ 阶子群 $\{1, 2, 4\}$ 的不动域由 $\eta = \zeta + \zeta^2 + \zeta^4$ 生成；记 $\eta' = \zeta^3 + \zeta^5 + \zeta^6$，直接计算得 $\eta + \eta' = -1$、$\eta\eta' = 2$，故 $\eta$ 是 $x^2 + x + 2$ 的根，判别式为 $-7$，该二次子域为 ${\mathbb{Q}}(\sqrt{-7})$。

### 7.3.4 有限域上分圆多项式的分解

> [!IMPORTANT] 定理 7.55
> 设 $q$ 为素数幂，$\gcd(n, q) = 1$，$d = \operatorname{ord}_n(q)$ 为 $q$ 在 $({\mathbb{Z}}/n)^\times$ 中的阶。则在 ${\mathbb{F}}_q[x]$ 中，$\Phi_n$ 是 $\varphi(n)/d$ 个互异的 $d$ 次首一不可约多项式之积。特别地，$\Phi_n$ 在 ${\mathbb{F}}_q$ 上不可约当且仅当 $q$ 生成 $({\mathbb{Z}}/n)^\times$。

**证明.** $\Phi_n \mid x^n - 1$，后者在 ${\mathbb{F}}_q$ 上可分，故 $\Phi_n$ 的不可约因子互异。设 $\pi$ 为其一，$\zeta \in \overline{{\mathbb{F}}}_q$ 为 $\pi$ 的根，则 $\zeta$ 是本原 $n$ 次单位根，且 $\deg\pi = [{\mathbb{F}}_q(\zeta):{\mathbb{F}}_q]$。由定理 7.45，${\mathbb{F}}_q(\zeta)$ 是包含 $\zeta$ 的最小的 ${\mathbb{F}}_{q^m}$；而 $\zeta \in {\mathbb{F}}_{q^m}$ 当且仅当 $\zeta^{q^m} = \zeta$，即 $\zeta^{q^m - 1} = 1$，即 $n \mid q^m - 1$。故 $\deg\pi = \min\{m \ge 1 : q^m \equiv 1 \pmod n\} = d$。 $\blacksquare$

> **注 7.56**：
  在 ${\mathbb{F}}_q(\zeta)/{\mathbb{F}}_q$ 上 $\operatorname{Frob}_q(\zeta) = \zeta^q$，即命题 7.52 中的 $\chi(\operatorname{Frob}_q) = q \bmod n$，其像是 $\langle q\rangle \subseteq ({\mathbb{Z}}/n)^\times$。对 $K = {\mathbb{Q}}$ 与素数 $p \nmid n$，把 ${\mathbb{Z}}[\zeta_n]$ 对 $p$ 上方的一个素理想作约化，剩余域上的 Frobenius 提升为 $\operatorname{Gal}({\mathbb{Q}}(\zeta_n)/{\mathbb{Q}})$ 中满足 $\chi(\sigma_p) = p$ 的元素 $\sigma_p$；$\Phi_n$ 模 $p$ 的分解型 $(d, \dots, d)$ 正是 $\sigma_p$ 在根集上的轨道型。这是卷六·第 1 章素理想分解与 Frobenius 元的原型。

#### 例 7.57

  $\operatorname{ord}_7(2) = 3$，故在 ${\mathbb{F}}_2$ 上 $\Phi_7 = (x^3 + x + 1)(x^3 + x^2 + 1)$；这两个因子恰是 ${\mathbb{F}}_2$ 上全部 $N_2(3) = 2$ 个不可约三次多项式，与例 7.46 中“${\mathbb{F}}_8 \setminus {\mathbb{F}}_2$ 的元素都是本原 $7$ 次单位根”一致。$\operatorname{ord}_8(3) = 2$，在 ${\mathbb{F}}_3$ 上 $x^4 + 1 = (x^2 + x + 2)(x^2 + 2x + 2)$。$11 \equiv 1 \pmod 5$，$\Phi_5$ 在 ${\mathbb{F}}_{11}$ 上分裂为一次因子。$\operatorname{ord}_{13}(3) = 3$，$\Phi_{13}$ 在 ${\mathbb{F}}_3$ 上是 $4$ 个三次因子之积。

> [!WARNING] 模每个素数都可约，不推出在 ${\mathbb{Q}}$ 上可约
> 若首一的 $f \in {\mathbb{Z}}[x]$ 模某个素数不可约，则它在 ${\mathbb{Q}}$ 上不可约；反之不成立。$\Phi_8 = x^4 + 1$ 在 ${\mathbb{Q}}$ 上不可约（定理 7.53），却模每个素数都可约：$p = 2$ 时 $x^4 + 1 = (x+1)^4$；$p$ 为奇素数时，$({\mathbb{Z}}/8)^\times \cong {\mathbb{Z}}/2 \times {\mathbb{Z}}/2$ 中没有 $4$ 阶元，$\operatorname{ord}_8(p) \le 2$，由定理 7.55，$\Phi_8$ 分解为次数不超过 $2$ 的因子。障碍在于 Galois 群的结构：若 $f$ 模 $p$ 不可约，则 $f \bmod p$ 可分（有限域完全），$p$ 不整除判别式，此时 $f \bmod p$ 的分解型等于一个 Frobenius 元在根集上的轨道型（卷六·第 1 章），而 Frobenius 元生成循环子群；若 Galois 群中没有在根集上作为 $\deg f$-轮换的元素，$f$ 就模任何素数都可约。$x^4 - 10x^2 + 1$（Galois 群为 ${\mathbb{Z}}/2 \times {\mathbb{Z}}/2$，例 7.41）是同类的例子。

## 7.4 形式化与符号镜像

### 7.4.1 Lean 4：中间域格与 Galois 对应

——

#### 数值与代码镜像：Lean 4 / Mathlib：IntermediateField、IsGalois 与基本定理

在 Mathlib 中，$E/F$ 的中间域构成类型 `IntermediateField F E`，带有完备格结构；$\operatorname{Aut}(E/F)$ 写作 `AlgEquiv F E E`；类 `IsGalois F E` 表示 $E/F$ 可分且正规。`IntermediateField.fixedField H` 是子群 $H$ 的不动域 $E^H$，`IntermediateField.fixingSubgroup K` 是 $\operatorname{Gal}(E/K)$。下面第一个陈述把定理 7.37 打包为中间域格到子群格的对偶序（`OrderDual`）的序同构，“对偶”即包含关系的反转；第二、三个陈述是两个复合映射为恒等，其中第三个不需要 Galois 假设，对应 Artin 定理（推论 7.34）；最后两个分别是有限域中的 $a^q = a$ 与 $2^3 \equiv 1 \pmod 7$。

```lean
import Mathlib

-- 有限 Galois 扩张：中间域格与 Gal(E/F) 子群格的反序同构
example (F E : Type*) [Field F] [Field E] [Algebra F E]
    [FiniteDimensional F E] [IsGalois F E] :
    OrderIso (IntermediateField F E)
      (OrderDual (Subgroup (AlgEquiv F E E))) :=
  IsGalois.intermediateFieldEquivSubgroup

-- 中间域 K：先取固定子群再取不动域，回到 K
example (F E : Type*) [Field F] [Field E] [Algebra F E]
    [FiniteDimensional F E] [IsGalois F E]
    (K : IntermediateField F E) :
    IntermediateField.fixedField
      (IntermediateField.fixingSubgroup K) = K :=
  IsGalois.fixedField_fixingSubgroup K

-- 子群 H：先取不动域再取固定子群，回到 H（Artin 定理）
example (F E : Type*) [Field F] [Field E] [Algebra F E]
    [FiniteDimensional F E] (H : Subgroup (AlgEquiv F E E)) :
    IntermediateField.fixingSubgroup
      (IntermediateField.fixedField H) = H :=
  IntermediateField.fixingSubgroup_fixedField H

-- 有限域 K 中每个元素都是 q 次 Frobenius 的不动点
example (K : Type*) [Field K] [Fintype K] (a : K) :
    a ^ Fintype.card K = a :=
  FiniteField.pow_card a

-- 2 在 (Z/7) 乘法群中阶为 3，故 Phi7 在 F2 上分为两个三次因子
example : (2 : ZMod 7) ^ 3 = 1 := by decide
```

  前四个陈述都直接引用库中的定理。序同构的构造正是以 `fixedField` 与 `fixingSubgroup` 为互逆映射，其互逆性由后两条给出，而这两条的证明路线与正文一致：一侧利用 $L/M$ 为 Galois 扩张时 $L^{\operatorname{Gal}(L/M)} = M$，另一侧利用 Artin 引理的维数估计 $[E:E^H] \le |H|$。第四个陈述对应定理 7.45(2) 证明中由 $|E^\times| = q - 1$ 推出 $a^q = a$ 的一步；最后一行由 `decide` 在 ${\mathbb{Z}}/7$ 中直接计算，结合 $2 \ne 1$ 即得 $\operatorname{ord}_7(2) = 3$。

——

### 7.4.2 SymPy：${\mathbb{F}}_p$ 上的分解与 Möbius 计数

——

#### 数值与代码镜像：Python / SymPy：分解 $x^{p^n} - x$ 与 $\Phi_n \bmod p$

脚本在 ${\mathbb{F}}_p$ 上完整分解 $x^{p^n} - x$，按次数统计首一不可约因子，并与公式 (7.1) 对照；再分解若干 $\Phi_n \bmod p$，检验定理 7.55 中的因子次数 $\operatorname{ord}_n(p)$，并对 $2 \le n \le 30$、素数 $p \le 31$（$p \nmid n$）的全部情形批量检验；最后搜索使 $\Phi_8$ 模 $p$ 不可约的奇素数 $p < 200$。

```python
from sympy import (Poly, symbols, divisors, factorint, cyclotomic_poly,
                   n_order, primerange, totient)

x = symbols("x")

def mobius(n):
    e = factorint(n).values()
    return 0 if any(k > 1 for k in e) else (-1) ** len(e)

def count_by_formula(q, n):
    # Moebius 反演公式给出的 n 次首一不可约多项式个数
    return sum(mobius(d) * q ** (n // d) for d in divisors(n)) // n

def count_by_factoring(p, n):
    # 在 Fp 上分解 x 的 p 的 n 次幂减 x，按次数统计不可约因子
    _, facs = Poly(x ** (p ** n) - x, x, modulus=p).factor_list()
    assert all(e == 1 for _, e in facs)  # 无重因子
    return sum(1 for g, _ in facs if g.degree() == n)

for p, nmax in [(2, 6), (3, 4), (5, 3)]:
    row = [(count_by_factoring(p, n), count_by_formula(p, n))
           for n in range(1, nmax + 1)]
    print(f"p={p}: N(n) =", [a for a, _ in row],
          "formula agrees:", all(a == b for a, b in row))

def cyclo_degrees(n, p):
    # Fp 上分圆多项式的不可约因子次数（按升序）
    _, facs = Poly(cyclotomic_poly(n, x), x, modulus=p).factor_list()
    return sorted(g.degree() for g, _ in facs)

for n, p in [(7, 2), (8, 3), (13, 3), (5, 11)]:
    print(f"Phi_{n} mod {p}: degrees", cyclo_degrees(n, p),
          "ord =", n_order(p, n))
print(Poly(cyclotomic_poly(7, x), x, modulus=2).factor_list()[1])

# 对 n 不超过 30、p 不超过 31 且 p 不整除 n 的情形检验分解定理
ok = all(cyclo_degrees(n, p) == [n_order(p, n)] * (totient(n) // n_order(p, n))
         for n in range(2, 31) for p in primerange(2, 32) if n % p != 0)
print("factorization theorem holds for all tested (n, p):", ok)

bad = [p for p in primerange(3, 200) if len(cyclo_degrees(8, p)) == 1]
print("odd primes p < 200 with Phi_8 irreducible mod p:", bad)
```

  **运行结果**：前三行输出 `p=2: N(n) = [2, 1, 2, 3, 6, 9]`、`p=3: N(n) = [3, 3, 8, 18]`、`p=5: N(n) = [5, 10, 40]`，每行都附 `formula agrees: True`，即由分解直接计数的结果与公式 (7.1) 完全一致；脚本中的断言也确认了 $x^{p^n} - x$ 没有重因子。接下来四行给出 $\Phi_7 \bmod 2$、$\Phi_8 \bmod 3$、$\Phi_{13} \bmod 3$、$\Phi_5 \bmod 11$ 的因子次数 `[3, 3]`、`[2, 2]`、`[3, 3, 3, 3]`、`[1, 1, 1, 1]`，分别等于 `ord = 3, 2, 3, 1`；$\Phi_7$ 在 ${\mathbb{F}}_2$ 上的两个因子打印为 $x^3 + x + 1$ 与 $x^3 + x^2 + 1$，与例 7.57 相同。批量检验输出 `True`；最后一行输出空列表 `[]`：小于 $200$ 的奇素数中没有一个使 $\Phi_8$ 模 $p$ 不可约，与第二个误区盒中由 $({\mathbb{Z}}/8)^\times$ 非循环得出的结论一致。

——

> [!NOTE] 分类账本与跨章联系：域扩张与 Galois 理论
> - **完全不变量**。有限域由元素个数 $q = p^n$ 完全分类；在固定的 $\overline{{\mathbb{F}}}_p$ 中 ${\mathbb{F}}_{p^m} \subseteq {\mathbb{F}}_{p^n} \iff m \mid n$，${\mathbb{F}}_q$ 的 $n$ 次扩张唯一，Galois 群为 $\langle\operatorname{Frob}_q\rangle \cong {\mathbb{Z}}/n$。代数闭域由特征与在素域上的超越次数完全分类。有限生成扩张的超越次数就是几何维数（第 9.3 节）。
> - **Galois 对应**。有限 Galois 扩张 $L/K$ 的中间域格与 $\operatorname{Gal}(L/K)$ 的子群格反序同构；$K$-同构的中间域对应共轭子群，Galois 子扩张对应正规子群。对一般有限扩张 $|\operatorname{Aut}(L/K)| \le [L:K]$，等号成立当且仅当 $L/K$ 是 Galois 扩张；偏差来自不正规（以正规闭包补救）与不可分（由不可分次数度量，无法补救）。
> - **分圆与 Frobenius**。$\operatorname{Gal}({\mathbb{Q}}(\zeta_n)/{\mathbb{Q}}) \cong ({\mathbb{Z}}/n)^\times$；对素数 $p \nmid n$，$\Phi_n$ 模 $p$ 的分解型由 $\operatorname{ord}_n(p)$ 决定。计数公式 $\sum_{d\mid n} dN_q(d) = q^n$ 是 $x^{q^n} - x$ 分解的直接推论。
> - **跨章接口**。根式可解、Kummer 与 Artin–Schreier 理论、Hilbert 定理 90、无限 Galois 理论与 $\operatorname{Gal}(\overline{{\mathbb{F}}}_q/{\mathbb{F}}_q) \cong \widehat{\mathbb{Z}}$ 见第 8 章；数域、素理想分解与 Frobenius 元见卷六·第 1 章；平展代数与 Galois 集合的对应见第 12.3 节；有限域上多项式的无平方分解、不同次分解与等次分解见第 17.3 节；有限域上的数论变换见卷九·第 16 章。BCH 码中的分圆陪集与 Reed–Solomon 码的多项式求值构造见卷九·第 17 章。

## 本章习题

1. **7.1** **[基础]**
    设 $L/K$ 为有限扩张，$G = \operatorname{Aut}(L/K)$，$F = L^G$。利用 Artin 定理证明 $|G| = [L:F]$，从而 $|\operatorname{Aut}(L/K)|$ 整除 $[L:K]$。求 $\operatorname{Aut}({\mathbb{Q}}(\sqrt[4]2)/{\mathbb{Q}})$，并验证它的阶整除 $4$ 但不等于 $4$。
2. **7.2** **[基础]**
    考虑 ${\mathbb{F}}_{64} = {\mathbb{F}}_{2^6}$。(a) 列出它的全部子域及包含关系；(b) 求满足 ${\mathbb{F}}_2(\alpha) = {\mathbb{F}}_{64}$ 的元素 $\alpha$ 的个数；(c) 由 (b) 推出 $N_2(6) = 9$，并与公式 (7.1) 对照。
3. **7.3** **[进阶]**
    设 $E/F$ 是有限 Galois 扩张，$G = \operatorname{Gal}(E/F)$，$H \le G$，$L = E^H$。证明 $\operatorname{Aut}(L/F) \cong N_G(H)/H$，其中 $N_G(H)$ 为 $H$ 在 $G$ 中的正规化子；由此重新得到“$L/F$ 是 Galois 扩张当且仅当 $H \trianglelefteq G$”。对例 7.42 中的 ${\mathbb{Q}}(\sqrt[3]2)$ 与例 7.43 中的 ${\mathbb{Q}}(\sqrt[4]2)$ 分别验证。
4. **7.4** **[进阶]**
    设 $p$ 为奇素数，$\zeta = e^{2\pi i/p}$，$G = \operatorname{Gal}({\mathbb{Q}}(\zeta)/{\mathbb{Q}}) \cong ({\mathbb{Z}}/p)^\times$，$H$ 为平方剩余构成的指数 $2$ 子群。令 $\eta_0 = \sum_{a \in H}\zeta^a$，$\eta_1 = \sum_{a \notin H}\zeta^a$（$a$ 跑遍 $({\mathbb{Z}}/p)^\times$），$g = \eta_0 - \eta_1 = \sum_{a=1}^{p-1}\bigl(\tfrac{a}{p}\bigr)\zeta^a$。(a) 证明 $\eta_0, \eta_1$ 被 $H$ 固定、被 $G \setminus H$ 交换，且 $\eta_0 + \eta_1 = -1$。(b) 证明 $g^2 = \bigl(\tfrac{-1}{p}\bigr)p$。（提示：$g^2 = \sum_{a,b}\bigl(\tfrac{ab}{p}\bigr)\zeta^{a+b}$，令 $b = ac$ 后先对 $a$ 求和。）(c) 推出 ${\mathbb{Q}}(\zeta)$ 唯一的二次子域是 ${\mathbb{Q}}(\sqrt{p^*})$，$p^* = (-1)^{(p-1)/2}p$，并与例 7.54(b) 对照。
5. **7.5** **[挑战]**
    （Steinitz 定理）(a) 证明有限扩张 $L/K$ 是单扩张当且仅当它只有有限多个中间域。（提示：若 $L = K(\gamma)$，中间域 $M$ 由 $m_{\gamma,M}$ 的系数在 $K$ 上生成，而 $m_{\gamma,M}$ 是 $m_{\gamma,K}$ 在 $L[x]$ 中的首一因子；反之，对无限的 $K$ 考察 $K(\alpha + c\beta)$，$c \in K$。）(b) 设 $K = {\mathbb{F}}_p(s, t)$，$s, t$ 在 ${\mathbb{F}}_p$ 上代数无关，$L = K(s^{1/p}, t^{1/p})$。证明 $[L:K] = p^2$，每个 $\gamma \in L$ 满足 $\gamma^p \in K$，从而 $L/K$ 不是单扩张；并直接验证 $c \in K$ 时 $K(s^{1/p} + c\,t^{1/p})$ 两两不同，构成无穷多个中间域。
6. **7.6** **[编程]**
    用 SymPy 编写脚本：(a) 对 $p \in \{2, 3, 5, 7\}$ 与满足 $p^n \le 2500$ 的 $n$ 分解 $x^{p^n} - x$，检验 $\sum_{d\mid n} dN_p(d) = p^n$ 与公式 (7.1)；(b) 对 $2 \le n \le 40$ 与素数 $p \le 50$（$p \nmid n$）检验定理 7.55；(c) 验证 $x^4 - 10x^2 + 1$ 模每个素数 $p < 1000$ 都可约，并用其 Galois 群 ${\mathbb{Z}}/2 \times {\mathbb{Z}}/2$ 解释；(d) 找出全部 $n \le 50$，使存在素数 $p < 1000$ 令 $\Phi_n$ 模 $p$ 不可约，并与“$({\mathbb{Z}}/n)^\times$ 是循环群当且仅当 $n = 1, 2, 4, \ell^k, 2\ell^k$（$\ell$ 为奇素数）”对照。
