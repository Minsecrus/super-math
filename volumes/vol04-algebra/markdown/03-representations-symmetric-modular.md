# 第 3 章 有限群表示、对称群与模表示导引

> [!TIP] 用线性变换研究有限对称
> 有限群 $G$ 的表示是群同态 $\rho\colon G \to \mathrm{GL}(V)$，即把抽象的对称操作实现为向量空间上的可逆线性变换。表示论的基本问题是在同构意义下分类这些同态。本章的主线是：在复数域上，每个表示都分解为不可约表示的直和（Maschke 定理）；不可约表示由其迹函数（特征标）唯一确定，个数恰为共轭类的个数；于是分类问题归结为一张方阵，即特征标表。基本工具是群代数 $k[G]$：$G$ 的表示就是 $k[G]$-模，表示的分类就是 $k[G]$ 的结构问题。
>
>   三个试水宇宙给出同一现象的不同侧面。在算术宇宙中，有限交换群 $({\mathbb{Z}}/n)^\times$ 的不可约复表示都是一维的，即 Dirichlet 特征 $\chi\colon ({\mathbb{Z}}/n)^\times \to {\mathbb{C}}^\times$，特征标的正交关系就是有限 Fourier 分析；但在 ${\mathbb{Q}}$ 上 ${\mathbb{Q}}[{\mathbb{Z}}/3] \cong {\mathbb{Q}} \times {\mathbb{Q}}(\sqrt{-3})$，其中二维的不可约有理表示要扩域到二次域 ${\mathbb{Q}}(\sqrt{-3})$ 上才分裂为两个一维表示。在几何宇宙中，$S_n$ 置换多项式环 $k[x_1, \dots, x_n]$ 的变量，每个齐次分量都是 $S_n$ 的表示；对称多项式是不变量，Vandermonde 积 $\prod_{i<j}(x_i - x_j)$ 张成符号表示，一次型 $x_i - x_j$ 张成 $n-1$ 维标准表示，对称群表示的组合学（Young 图、Schur 多项式）由此进入。在非交换线性宇宙中，${\mathbb{C}}[G]$ 同构于矩阵代数之积 $\prod_i M_{d_i}({\mathbb{C}})$，每个不可约表示恰对应一个矩阵块。
>
>   当域的特征 $p$ 整除 $|G|$ 时，这一图景失效：${\mathbb{Z}}/p$ 可以经 Jordan 块 $\left(\begin{smallmatrix} 1 & 1 \\ 0 & 1 \end{smallmatrix}\right)$ 作用在 ${\mathbb{F}}_p^2$ 上，留下一条不变直线，却没有不变的补直线。这种不可分裂的扩张由 $\operatorname{Ext}^1$ 度量，是模表示论的起点。

## 3.1 群代数与特征标理论

本章 $G$ 恒为有限群，$k$ 为域；除明确说明者外，表示都是有限维的。

### 3.1.1 表示、群代数与 Maschke 定理

> [!NOTE] 定义 3.1（表示与群代数）
> $G$ 在 $k$ 上的一个**表示**（representation）是二元组 $(V, \rho)$，其中 $V$ 是 $k$-向量空间，$\rho\colon G \to \mathrm{GL}(V)$ 是群同态，$\dim V$ 称为表示的次数。两个表示之间的**同态**（intertwiner）是满足 $f\rho_V(g) = \rho_W(g) f$（$\forall g \in G$）的线性映射 $f\colon V \to W$，其全体记为 $\operatorname{Hom}_G(V, W)$。$G$-稳定的子空间称为子表示；若 $V \ne 0$ 且只有子表示 $0$ 与 $V$，则称 $V$ **不可约**（irreducible）；若 $V \ne 0$ 且不能写成两个非零子表示的直和，则称 $V$ **不可分解**（indecomposable）。**群代数**（group algebra）$k[G]$ 是以 $G$ 的元素为基的 $k$-向量空间，乘法由群乘法双线性延拓：$\bigl(\sum_g a_g g\bigr)\bigl(\sum_h b_h h\bigr) = \sum_x \bigl(\sum_{gh = x} a_g b_h\bigr) x$。

> [!IMPORTANT] 命题 3.2（表示即 $k[G]$-模）
> 对任意 $k$-代数 $A$，$k$-代数同态 $k[G] \to A$ 与群同态 $G \to A^\times$ 经限制一一对应。取 $A = \operatorname{End}_k(V)$ 即知：$G$ 的表示与左 $k[G]$-模一一对应，$(\sum_g a_g g)v = \sum_g a_g \rho(g)v$；表示的同态、子表示与不可约表示分别对应于模同态、子模与单模。允许任意维数时有范畴同构 ${\mathbf{Rep}}_k(G) \cong k[G]\text{-}{\mathbf{Mod}}$；限制到有限维表示时，右侧相应取有限维模。

**证明.** 群同态 $\varphi\colon G \to A^\times$ 唯一地线性延拓为线性映射 $\tilde\varphi\colon k[G] \to A$；乘法由基元素之积双线性确定，故 $\tilde\varphi$ 保持乘法与单位元。反之，代数同态把 $g$ 送到可逆元，限制到 $G$ 即得群同态。其余对应按定义逐条核对。 $\blacksquare$

用伴随的语言（卷一第 6 章），$G \mapsto k[G]$ 是函子 ${\mathbf{Alg}}_k \to {\mathbf{Grp}}$，$A \mapsto A^\times$ 的左伴随。

#### 例 3.3（基本例子）

  (1) 平凡表示 $k$：$\rho(g) = 1$。(2) 符号表示：$S_n \to \{\pm 1\} \subset k^\times$，$\sigma \mapsto \operatorname{sgn} \sigma$。(3) 置换表示：$G$ 作用于有限集 $X$ 时，$k[X]$ 以 $\{e_x\}_{x \in X}$ 为基，$g e_x = e_{gx}$；$X = G$ 带左乘作用时得到**正则表示**（regular representation）$k[G]$。(4) 循环群：令 $\zeta = e^{2\pi i/n}$，则 $\rho_j(m) = \zeta^{jm}$（$0 \le j < n$）给出 ${\mathbb{Z}}/n$ 的 $n$ 个一维复表示；而在特征 $p$ 的域上，$m \mapsto \left(\begin{smallmatrix} 1 & m \\ 0 & 1 \end{smallmatrix}\right)$ 是 ${\mathbb{Z}}/p$ 的二维表示，直线 $k e_1$ 是子表示，但任一补直线 $k(a, b)$（$b \ne 0$）被生成元映为 $k(a+b, b) \ne k(a, b)$，故没有不变补空间。

> [!IMPORTANT] 定理 3.4（Maschke）
> 设 $\operatorname{char} k \nmid |G|$。则 $G$ 的任意表示 $V$ 的任意子表示 $W$ 都有 $G$-稳定的补空间；从而每个有限维表示都是不可约表示的直和，$k[G]$ 是半单代数。反之，若 $\operatorname{char} k$ 整除 $|G|$，则正则表示的子表示 $kN$（$N = \sum_{g \in G} g$）没有 $G$-稳定的补空间，$k[G]$ 不是半单代数。

**证明.** 取任一线性投影 $\pi_0\colon V \to W$（即 $\pi_0|_W = \mathrm{id}_W$ 且像含于 $W$），令
  
$$
\pi = \frac{1}{|G|}\sum_{g \in G} \rho(g)\,\pi_0\,\rho(g)^{-1}.
$$

  因 $W$ 是 $G$-稳定的，$\pi$ 的像含于 $W$；对 $w \in W$ 有 $\rho(g)^{-1}w \in W$，故 $\pi_0\rho(g)^{-1}w = \rho(g)^{-1}w$，从而 $\pi(w) = w$。于是 $\pi^2 = \pi$ 且 $\operatorname{im} \pi = W$。又对 $h \in G$，作代换 $g \mapsto hg$ 得 $\rho(h)\pi\rho(h)^{-1} = \frac{1}{|G|}\sum_g \rho(hg)\pi_0\rho(hg)^{-1} = \pi$，故 $\pi$ 是 $G$-同态，$W' = \operatorname{ker} \pi$ 是 $G$-稳定的，且 $V = W \oplus W'$。对 $\dim V$ 归纳即得有限维表示的完全可约性；正则表示完全可约，即 $k[G]$ 是半单代数（一般理论见第 4.2 节）。

  反之设 $\operatorname{char} k = p$ 整除 $|G|$。对一切 $g$ 有 $gN = N$，故 $kN$ 是子表示。若 $k[G] = kN \oplus W'$ 且 $W'$ 是 $G$-稳定的，记 $\pi\colon k[G] \to kN$ 为相应的 $G$-等变投影，设 $\pi(1) = cN$。则 $\pi(g) = g\pi(1) = c\,gN = cN$，对 $g$ 求和得 $\pi(N) = |G|\,cN = 0$；但 $N \in kN$ 蕴含 $\pi(N) = N \ne 0$，矛盾。 $\blacksquare$

> [!IMPORTANT] 引理 3.5（Schur 引理）
> (1) 设 $V, W$ 是不可约表示，$f \in \operatorname{Hom}_G(V, W)$ 非零，则 $f$ 是同构；特别地 $\operatorname{End}_G(V)$ 是可除代数。(2) 若 $k$ 代数闭、$V$ 是有限维不可约表示，则 $\operatorname{End}_G(V) = k \cdot \mathrm{id}_V$。

**证明.** (1) $\operatorname{ker} f$ 与 $\operatorname{im} f$ 都是子表示；$f \ne 0$ 迫使 $\operatorname{ker} f \ne V$、$\operatorname{im} f \ne 0$，由不可约性得 $\operatorname{ker} f = 0$、$\operatorname{im} f = W$。(2) 因 $k$ 代数闭，$f \in \operatorname{End}_G(V)$ 有特征值 $\lambda \in k$；$f - \lambda\,\mathrm{id}_V$ 是不可逆的 $G$-自同态，由 (1) 只能为零。 $\blacksquare$

> [!IMPORTANT] 推论 3.6
> 若 $k$ 代数闭且 $G$ 交换，则 $G$ 的有限维不可约表示都是一维的：每个 $\rho(g)$ 与全部 $\rho(h)$ 交换，即 $\rho(g) \in \operatorname{End}_G(V) = k \cdot \mathrm{id}_V$，于是每个子空间都是子表示，不可约性迫使 $\dim V = 1$。

### 3.1.2 群代数的结构

> [!IMPORTANT] 命题 3.7（群代数的中心）
> 对 $G$ 的共轭类 $C$，令 $\widehat C = \sum_{g \in C} g \in k[G]$。则诸 $\widehat C$ 构成中心 $Z(k[G])$ 的一组基；特别地，$\dim_k Z(k[G])$ 等于 $G$ 的共轭类个数。

**证明.** $a = \sum_x a_x x$ 属于中心当且仅当对一切 $g$ 有 $gag^{-1} = a$。由 $gag^{-1} = \sum_x a_x\, gxg^{-1} = \sum_x a_{g^{-1}xg}\, x$，这等价于 $x \mapsto a_x$ 在每个共轭类上取常值，即 $a$ 是诸 $\widehat C$ 的线性组合。不同的 $\widehat C$ 支集不交，故线性无关。 $\blacksquare$

> [!IMPORTANT] 定理 3.8（群代数的 Artin–Wedderburn 分解）
> 设 $k$ 代数闭且 $\operatorname{char} k \nmid |G|$，$V_1, \dots, V_r$ 是 $G$ 的两两不同构的不可约表示的完全代表系，$d_i = \dim V_i$。则：(1) $r < \infty$，且每个不可约表示都是有限维的；(2) 作为左 $k[G]$-模，$k[G] \cong \bigoplus_{i=1}^r V_i^{\oplus d_i}$，从而 $|G| = \sum_{i=1}^r d_i^2$；(3) $\Phi\colon k[G] \to \prod_{i=1}^r \operatorname{End}_k(V_i)$，$a \mapsto (\rho_i(a))_i$ 是代数同构；(4) $r$ 等于 $G$ 的共轭类个数。

**证明.** **第一步**：设 $V$ 不可约（先不假定有限维），取 $0 \ne v \in V$，则 $a \mapsto av$ 是非零的 $G$-同态 $k[G] \to V$，由不可约性为满射，故 $\dim V \le |G|$。由 Maschke 定理，$k[G] = W_1 \oplus \cdots \oplus W_m$，$W_j$ 不可约；上述满射在某个 $W_j$ 上非零，由 Schur 引理 $V \cong W_j$。故不可约表示只有有限多个同构类，(1) 成立。

  **第二步**：对任意表示 $V$，$f \mapsto f(1)$ 给出线性同构 $\operatorname{Hom}_G(k[G], V) \cong V$，其逆为 $v \mapsto (a \mapsto av)$。设 $k[G] \cong \bigoplus_j V_j^{\oplus m_j}$，由 Schur 引理 (2)，$\dim \operatorname{Hom}_G(k[G], V_i) = \sum_j m_j \dim \operatorname{Hom}_G(V_j, V_i) = m_i$，而左边等于 $d_i$。于是 $m_i = d_i$，比较维数得 (2)。

  **第三步**：$\Phi$ 是代数同态。若 $\Phi(a) = 0$，则 $a$ 在每个 $V_i$ 上作用为零，从而在 $k[G] \cong \bigoplus_i V_i^{\oplus d_i}$ 上作用为零，故 $a = a \cdot 1 = 0$。$\Phi$ 是单射，两边维数同为 $\sum_i d_i^2 = |G|$，故为同构。

  **第四步**：$\prod_i \operatorname{End}_k(V_i)$ 的中心是 $\prod_i k\cdot\mathrm{id}_{V_i} \cong k^r$，与命题 3.7 比较维数即得 (4)。 $\blacksquare$

> [!WARNING] 代数闭性与特征条件都不能省
> 定理 3.8 的两条假设各有反例。(a) **域不代数闭**：${\mathbb{R}}[{\mathbb{Z}}/3] \cong {\mathbb{R}}[x]/(x^3 - 1) \cong {\mathbb{R}} \times {\mathbb{C}}$，只有两个不可约实表示（平凡表示与旋转 $120^\circ$ 的二维表示），少于 $3$ 个共轭类；同理 ${\mathbb{Q}}[{\mathbb{Z}}/3] \cong {\mathbb{Q}} \times {\mathbb{Q}}(\sqrt{-3})$，二次域作为一个单分量出现。更深的例子是 ${\mathbb{R}}[Q_8] \cong {\mathbb{R}}^4 \times \mathbb{H}$：$Q_8 \subset \mathbb{H}^\times$ 在四元数代数 $\mathbb{H}$ 上左乘给出四维不可约实表示，其自同态代数由右乘给出，同构于可除代数 $\mathbb{H}$，在 Brauer 群 $\operatorname{Br}({\mathbb{R}}) \cong {\mathbb{Z}}/2$ 中是非平凡类（第 4.2 节）。此时 Schur 引理只给出可除代数 $\operatorname{End}_G(V)$，度量偏差的不变量是这些可除代数的 Brauer 类。(b) **特征整除 $|G|$**：由 Maschke 定理的逆命题，有限维代数 $k[G]$ 的 Jacobson 根 $J$ 非零（第 4.1 节）；$k$ 代数闭时 $k[G]/J \cong \prod_i M_{d_i}(k)$，于是 $\sum_i d_i^2 = |G| - \dim J < |G|$；例如 ${\mathbb{F}}_p[{\mathbb{Z}}/p]$ 只有平凡表示这一个不可约表示（第 3.3.4 小节）。

### 3.1.3 特征标与正交关系

> [!NOTE] 定义 3.9（特征标）
> 表示 $(V, \rho)$ 的**特征标**（character）是函数 $\chi_V\colon G \to k$，$\chi_V(g) = \operatorname{tr} \rho(g)$。由 $\operatorname{tr}(AB) = \operatorname{tr}(BA)$，它是**类函数**（class function），即在每个共轭类上取常值。不可约表示的特征标称为不可约特征标，其全体记为 $\operatorname{Irr}(G) = \{\chi_1, \dots, \chi_r\}$，约定 $\chi_1$ 为平凡特征标。在 $k = {\mathbb{C}}$ 时，复值类函数全体 $\mathcal{C}(G)$ 带有正定 Hermite 内积
>
> $$
> \langle \varphi, \psi \rangle_G = \frac{1}{|G|}\sum_{g \in G} \varphi(g)\overline{\psi(g)}.
> $$
>
>   本卷约定 Hermite 内积对第二变元共轭线性（与卷三第 12 章对第一变元共轭线性的约定互为共轭）。

本小节其余部分取 $k = {\mathbb{C}}$。由 $\rho(g)^{|G|} = 1$ 及 $x^{|G|} - 1$ 在 ${\mathbb{C}}$ 上无重根，$\rho(g)$ 可对角化且特征值 $\varepsilon_j$ 都是单位根，于是 $\chi_V(g^{-1}) = \sum_j \varepsilon_j^{-1} = \overline{\chi_V(g)}$。由此得到：$\chi_V(1) = \dim V$，$\chi_{V \oplus W} = \chi_V + \chi_W$，$\chi_{V \otimes W} = \chi_V\chi_W$，$\chi_{V^*} = \overline{\chi_V}$；而 $\operatorname{Hom}_{\mathbb{C}}(V, W) \cong V^* \otimes W$（$G$ 作用为 $(gf)(v) = g f(g^{-1}v)$）的特征标为 $\overline{\chi_V}\,\chi_W$，其不动向量恰为 $\operatorname{Hom}_G(V, W)$。

> [!IMPORTANT] 引理 3.10（不变量的维数）
> 令 $e = \frac{1}{|G|}\sum_{g \in G} g \in {\mathbb{C}}[G]$。则 $e$ 是中心幂等元，在任意表示 $V$ 上作用为到 $V^G = \{v \in V : gv = v,\ \forall g\}$ 的投影；因此 $\dim V^G = \frac{1}{|G|}\sum_{g} \chi_V(g)$。

**证明.** 对任意 $h$ 有 $he = e = eh$，故 $e$ 在中心中，且 $e^2 = \frac{1}{|G|}\sum_h he = e$。$e$ 的像由 $G$-不动向量组成，而对 $v \in V^G$ 有 $ev = v$，故 $e|_V$ 是到 $V^G$ 的投影，其迹等于秩 $\dim V^G$；另一方面这个迹等于 $\frac{1}{|G|}\sum_g \chi_V(g)$。 $\blacksquare$

> [!IMPORTANT] 定理 3.11（第一正交关系）
> 对 $G$ 的复表示 $V, W$，有 $\langle \chi_W, \chi_V \rangle_G = \dim \operatorname{Hom}_G(V, W)$。特别地，不可约特征标满足 $\langle \chi_i, \chi_j \rangle_G = \delta_{ij}$。

**证明.** $\operatorname{Hom}_G(V, W) = \operatorname{Hom}_{\mathbb{C}}(V, W)^G$，由引理 3.10 与 $\chi_{\operatorname{Hom}(V, W)} = \overline{\chi_V}\chi_W$ 得
  
$$
\dim \operatorname{Hom}_G(V, W) = \frac{1}{|G|}\sum_g \overline{\chi_V(g)}\,\chi_W(g) = \langle \chi_W, \chi_V \rangle_G.
$$

  对不可约的 $V_i, V_j$，由 Schur 引理右边为 $\delta_{ij}$。 $\blacksquare$

> [!IMPORTANT] 推论 3.12
> (a) 任意复表示 $V \cong \bigoplus_i V_i^{\oplus m_i}$，其中 $m_i = \langle \chi_V, \chi_i \rangle_G$；因而复表示由其特征标确定到同构。(b) $\langle \chi_V, \chi_V \rangle_G = \sum_i m_i^2$，故 $V$ 不可约当且仅当 $\langle \chi_V, \chi_V \rangle_G = 1$。(c) 若虚特征标 $\theta = \sum_i n_i\chi_i$（$n_i \in {\mathbb{Z}}$）满足 $\langle \theta, \theta \rangle_G = 1$ 且 $\theta(1) > 0$，则 $\theta \in \operatorname{Irr}(G)$。

**证明.** 由 Maschke 定理 $V \cong \bigoplus_j V_j^{\oplus m_j}$，于是 $\langle \chi_V, \chi_i \rangle_G = \sum_j m_j \langle \chi_j, \chi_i \rangle_G = m_i$，(a)(b) 随之成立。(c) 中 $\sum_i n_i^2 = 1$ 迫使恰有一个 $n_i = \pm 1$、其余为零，再由 $\theta(1) > 0$ 得 $n_i = 1$。 $\blacksquare$

> [!IMPORTANT] 定理 3.13（不可约特征标构成标准正交基）
> $\operatorname{Irr}(G)$ 是 $(\mathcal{C}(G), \langle \cdot, \cdot \rangle_G)$ 的标准正交基；特别地，$|\operatorname{Irr}(G)|$ 等于共轭类个数。

**证明.** 由定理 3.11，$\operatorname{Irr}(G)$ 标准正交，从而线性无关；由定理 3.8(4)，其元素个数等于共轭类个数，即 $\dim \mathcal{C}(G)$。 $\blacksquare$

> [!IMPORTANT] 定理 3.14（第二正交关系）
> 对 $g, h \in G$，若 $g$ 与 $h$ 共轭，则 $\sum_{\chi \in \operatorname{Irr}(G)} \chi(g)\overline{\chi(h)} = |C_G(g)|$；否则此和为 $0$。

**证明.** 设共轭类为 $C_1, \dots, C_r$，取代表元 $g_j \in C_j$，令 $U_{ij} = \chi_i(g_j)\sqrt{|C_j|/|G|}$。第一正交关系即 $\sum_j U_{ij}\overline{U_{lj}} = \langle \chi_i, \chi_l \rangle_G = \delta_{il}$，即 $UU^* = I$。由定理 3.13，$U$ 是方阵，故 $U^*U = I$，即
  
$$
\sum_i \overline{\chi_i(g_j)}\,\chi_i(g_l)\,\frac{\sqrt{|C_j|\,|C_l|}}{|G|} = \delta_{jl}.
$$

  由轨道–稳定子定理 $|G|/|C_j| = |C_G(g_j)|$（第 2.1 节），取复共轭即得结论。 $\blacksquare$

> [!IMPORTANT] 定理 3.15（Frobenius 整除性）
> 不可约复表示的维数整除 $|G|$。

**证明要点.** 设 $\chi = \chi_V$ 不可约，$d = \dim V$，$g_C$ 为共轭类 $C$ 的代表元。(i) 类和 $\widehat C$ 属于中心，由 Schur 引理在 $V$ 上作用为纯量 $\omega(C)$；取迹得 $|C|\chi(g_C) = d\,\omega(C)$。(ii) 诸 $\widehat C$ 的 ${\mathbb{Z}}$-线性组合构成中心 $Z({\mathbb{Z}}[G])$，它是结构常数为非负整数、作为 ${\mathbb{Z}}$-模有限生成的环；$\widehat C \mapsto \omega(C)$ 延拓为环同态 $Z({\mathbb{Z}}[G]) \to {\mathbb{C}}$，其像是有限生成 ${\mathbb{Z}}$-模，故每个 $\omega(C)$ 都是代数整数（整性的有限生成模判据，第 9.2 节）。(iii) $\overline{\chi(g_C)} = \chi(g_C^{-1})$ 是单位根之和，也是代数整数。(iv) 由 $\langle \chi, \chi \rangle_G = 1$，
  
$$
\frac{|G|}{d} = \sum_C \frac{|C|\chi(g_C)}{d}\,\overline{\chi(g_C)} = \sum_C \omega(C)\,\overline{\chi(g_C)}
$$

  是代数整数且为有理数，而 ${\mathbb{Z}}$ 在 ${\mathbb{Q}}$ 中整闭，故 $|G|/d \in {\mathbb{Z}}$。 $\blacksquare$

例如 $|G| = p^2$（$p$ 素数）时，每个 $d_i \in \{1, p\}$；若某个 $d_i = p$，则连同平凡表示有 $\sum_i d_i^2 \ge 1 + p^2 > |G|$，矛盾。故所有 $d_i = 1$，${\mathbb{C}}[G] \cong {\mathbb{C}}^{p^2}$ 交换，$G$ 是交换群。

### 3.1.4 特征标表实例

以不可约特征标为行、共轭类为列的 $r \times r$ 方阵称为 $G$ 的**特征标表**（character table）。第一行全为 $1$，第一列是各不可约表示的维数；行在加权内积下标准正交，列满足第二正交关系。下面各例的行标记沿用第 3.3 节对称群表示的分拆记号。

#### 例 3.16（$S_3$）

  $S_3$ 有三个共轭类：$e$、对换（3 个）、3-轮换（2 个）。由 $\sum d_i^2 = 6$，不可约表示维数为 $1, 1, 2$：平凡表示 $\chi^{(3)}$、符号表示 $\chi^{(1^3)}$，以及 $S_3$ 在 $\{x \in {\mathbb{C}}^3 : x_1 + x_2 + x_3 = 0\}$ 上的标准表示 $\chi^{(2,1)}$，后者等于置换特征标（不动点个数 $3, 1, 0$）减去平凡特征标。由 $\langle \chi^{(2,1)}, \chi^{(2,1)} \rangle = (4 + 0 + 2)/6 = 1$ 知它不可约。
  
| $S_3$ | $e$ | $(12)$ | $(123)$ |
| --- | --- | --- | --- |
| 类长 | $1$ | $3$ | $2$ |
| $\chi^{(3)}$ | $1$ | $1$ | $1$ |
| $\chi^{(1^3)}$ | $1$ | $-1$ | $1$ |
| $\chi^{(2,1)}$ | $2$ | $0$ | $-1$ |

#### 例 3.17（$A_4$）

  $A_4$ 有四个共轭类：$e$、$(12)(34)$ 型（3 个）、$(123)$ 所在类与 $(132)$ 所在类（各 4 个；$(123)$ 在 $S_4$ 中的中心化子 $\langle (123) \rangle$ 含于 $A_4$，故其 $S_4$-共轭类在 $A_4$ 中分裂为两类）。$V_4 = \{e, (12)(34), (13)(24), (14)(23)\}$ 正规且 $A_4/V_4 \cong {\mathbb{Z}}/3$，拉回得三个一维表示 $1, \chi_\omega, \chi_{\omega^2}$（$\omega = e^{2\pi i/3}$，$\chi_\omega((123)) = \omega$）。由 $12 = 1 + 1 + 1 + d^2$ 知余下一个三维表示 $\psi$；以第一列与其他列的第二正交关系求其值：$3 + 3\psi((12)(34)) = 0$，$1 + \omega + \omega^2 + 3\psi((123)) = 0$。
  
| $A_4$ | $e$ | $(12)(34)$ | $(123)$ | $(132)$ |
| --- | --- | --- | --- | --- |
| 类长 | $1$ | $3$ | $4$ | $4$ |
| $1$ | $1$ | $1$ | $1$ | $1$ |
| $\chi_\omega$ | $1$ | $1$ | $\omega$ | $\omega^2$ |
| $\chi_{\omega^2}$ | $1$ | $1$ | $\omega^2$ | $\omega$ |
| $\psi$ | $3$ | $-1$ | $0$ | $0$ |

#### 例 3.18（$S_4$）

  $S_4$ 的共轭类按轮换型为 $e, (12), (12)(34), (123), (1234)$，类长 $1, 6, 3, 8, 6$。除平凡表示与符号表示外：经满同态 $S_4 \to S_4/V_4 \cong S_3$ 拉回 $\chi^{(2,1)}$ 得二维表示 $\chi^{(2,2)}$（$(1234)$ 的像是对换，$(12)(34) \in V_4$ 的像是 $e$）；置换特征标减去平凡特征标得标准表示 $\chi^{(3,1)}$（不动点数 $4, 2, 0, 1, 0$ 各减 $1$）；$\chi^{(2,1,1)} = \chi^{(3,1)}\cdot\operatorname{sgn}$。维数平方和 $1 + 1 + 4 + 9 + 9 = 24$，故表已完整。$\chi^{(2,1,1)}$ 也是 $S_4$ 作为立方体旋转群（置换四条体对角线）的三维表示：转角 $\theta$ 的旋转迹为 $1 + 2\cos\theta$，对 $(12), (12)(34), (123), (1234)$ 分别取 $\theta = \pi, \pi, 2\pi/3, \pi/2$。
  
| $S_4$ | $e$ | $(12)$ | $(12)(34)$ | $(123)$ | $(1234)$ |
| --- | --- | --- | --- | --- | --- |
| 类长 | $1$ | $6$ | $3$ | $8$ | $6$ |
| $\chi^{(4)}$ | $1$ | $1$ | $1$ | $1$ | $1$ |
| $\chi^{(1^4)}$ | $1$ | $-1$ | $1$ | $1$ | $-1$ |
| $\chi^{(2,2)}$ | $2$ | $0$ | $2$ | $-1$ | $0$ |
| $\chi^{(3,1)}$ | $3$ | $1$ | $-1$ | $0$ | $-1$ |
| $\chi^{(2,1,1)}$ | $3$ | $-1$ | $-1$ | $0$ | $1$ |

#### 例 3.19（$D_4$ 与 $Q_8$：特征标表相同的不同构群）

  设 $D_4 = \langle a, b \mid a^4 = b^2 = 1,\ bab^{-1} = a^{-1} \rangle$（正方形的对称群），$Q_8 = \{\pm 1, \pm i, \pm j, \pm k\}$。两者的中心 $Z = \{1, a^2\}$、$\{\pm 1\}$ 都是二阶的，商群都同构于 ${\mathbb{Z}}/2 \times {\mathbb{Z}}/2$；共轭类分别为 $\{1\}, \{a^2\}, \{a, a^3\}, \{b, a^2b\}, \{ab, a^3b\}$ 与 $\{1\}, \{-1\}, \{\pm i\}, \{\pm j\}, \{\pm k\}$。经商群拉回得四个一维表示，平方和公式 $8 = 4 + d^2$ 给出一个二维表示，其值由第二正交关系确定。记 $z$ 为中心的非单位元（$a^2$ 或 $-1$），在对应 $a \leftrightarrow i$、$b \leftrightarrow j$、$ab \leftrightarrow k$ 下两张表完全相同：
  
|  | $1$ | $z$ | $a \,/\, i$ | $b \,/\, j$ | $ab \,/\, k$ |
| --- | --- | --- | --- | --- | --- |
| 类长 | $1$ | $1$ | $2$ | $2$ | $2$ |
| $\chi_1$ | $1$ | $1$ | $1$ | $1$ | $1$ |
| $\chi_2$ | $1$ | $1$ | $1$ | $-1$ | $-1$ |
| $\chi_3$ | $1$ | $1$ | $-1$ | $1$ | $-1$ |
| $\chi_4$ | $1$ | $1$ | $-1$ | $-1$ | $1$ |
| $\chi_5$ | $2$ | $-2$ | $0$ | $0$ | $0$ |

  然而 $D_4$ 有 5 个二阶元，$Q_8$ 只有 1 个，二者不同构。特征标表不记录 $g \mapsto g^2$ 这一幂映射；Frobenius–Schur 指标 $\nu(\chi) = \frac{1}{|G|}\sum_g \chi(g^2)$ 用到了它：对二维表示，$D_4$ 中 $\nu = (2 + 2 - 2 - 2 + 4 \cdot 2)/8 = 1$，$Q_8$ 中 $\nu = (2 + 2 - 6 \cdot 2)/8 = -1$。前者可在 ${\mathbb{R}}$ 上实现（正方形对称的实矩阵），后者不能，这与 ${\mathbb{R}}[Q_8] \cong {\mathbb{R}}^4 \times \mathbb{H}$ 一致（习题 3.5）。

### 3.1.5 应用：Burnside $p^a q^b$ 定理

将特征标的正交关系（定理 3.14）与代数整数的整除性质（定理 3.15 的证明机制）结合起来，可以推导出有限群结构论中纯群论方法极难直接证得的经典定理。

> [!IMPORTANT] 引理 3.20（共轭类素数幂阶的障碍）
> 设 $G$ 为有限群，$\chi \in \operatorname{Irr}(G)$ 对应表示 $(V, \rho)$ 且 $d = \chi(1)$，$C$ 为含代表元 $g$ 的共轭类。
>
> 1. 若 $\gcd(d, |C|) = 1$，则或者 $\chi(g) = 0$，或者 $|\chi(g)| = d$（此时 $\rho(g)$ 为纯量矩阵）。
> 2. 非交换有限单群不存在阶为素数幂 $p^k$（$k \ge 1$）的共轭类。

**证明.** (1) 由定理 3.15 的证明，$\omega(C) = |C|\chi(g)/d$ 与 $\chi(g)$ 皆为代数整数。因 $\gcd(d, |C|) = 1$，存在 $u, v \in {\mathbb{Z}}$ 使 $ud + v|C| = 1$，于是
  
$$
\alpha \coloneqq \frac{\chi(g)}{d} = u\,\chi(g) + v\,\frac{|C|\chi(g)}{d} = u\,\chi(g) + v\,\omega(C)
$$

  是代数整数。设 $\rho(g)$ 的特征值为 $|G|$ 次单位根 $\zeta_1, \dots, \zeta_d$，则 $\alpha = \frac{1}{d}\sum_{j=1}^d \zeta_j \in K \coloneqq {\mathbb{Q}}(e^{2\pi i/|G|})$。对每个自同构 $\sigma \in \operatorname{Gal}(K/{\mathbb{Q}})$，$\sigma(\alpha) = \frac{1}{d}\sum_j \sigma(\zeta_j)$ 仍是 $d$ 个单位根的算术平均，故 $|\sigma(\alpha)| \le 1$。乘积 $N \coloneqq \prod_{\sigma \in \operatorname{Gal}(K/{\mathbb{Q}})} \sigma(\alpha)$ 被 $\operatorname{Gal}(K/{\mathbb{Q}})$ 固定从而属于 ${\mathbb{Q}}$，同时是代数整数，故 $N \in {\mathbb{Z}}$ 且 $|N| \le 1$。因此或有 $N = 0$（从而 $\alpha = 0$，即 $\chi(g) = 0$），或有 $|N| = 1$（迫使对每个 $\sigma$ 有 $|\sigma(\alpha)| = 1$，特别地 $|\alpha| = 1$，即 $\zeta_1 = \dots = \zeta_d$，$\rho(g)$ 为纯量矩阵）。

  (2) 反设非交换有限单群 $G$ 有阶为 $p^k$（$k \ge 1$）的共轭类 $C$，取代表元 $g \in C$（$g \ne 1$）。对 $g$ 与 $1$ 用第二正交关系（定理 3.14）得
  
$$
0 = \sum_{\chi \in \operatorname{Irr}(G)} \chi(1)\,\chi(g) = 1 + \sum_{\chi \ne \chi_1} \chi(1)\,\chi(g). \tag{3.1}
$$

  若某非平凡 $\chi \in \operatorname{Irr}(G)$ 满足 $\chi(g) \ne 0$ 且 $p \nmid \chi(1)$，则 $\gcd(\chi(1), |C|) = 1$，由 (1) 知对应的 $\rho(g)$ 为纯量矩阵。于是正规子群 $N \coloneqq \{x \in G : \rho(x) \in {\mathbb{C}}^\times I_V\}$ 含 $g \ne 1$；因 $G$ 单，必有 $N = G$，即 $\rho(G)$ 全由纯量矩阵组成。由不可约性 $\dim V = 1$，故 $[G, G] \subseteq \operatorname{ker}\rho$；但 $G$ 非交换单群满足 $[G, G] = G$，从而 $\chi = \chi_1$，矛盾。因此 (3.1) 中每个满足 $\chi(g) \ne 0$ 的非平凡特征标都有 $p \mid \chi(1)$。将 (3.1) 两端除以 $p$ 得
  
$$
-\frac{1}{p} = \sum_{\substack{\chi \ne \chi_1 \\ \chi(g) \ne 0}} \frac{\chi(1)}{p}\,\chi(g).
$$

  右端为整数与代数整数乘积之和，因而是代数整数，而 $-1/p \in {\mathbb{Q}} \setminus {\mathbb{Z}}$ 不是代数整数，矛盾。 $\blacksquare$

> [!IMPORTANT] 定理 3.21（Burnside $p^a q^b$ 定理）
> 设 $p, q$ 为素数，$a, b \ge 0$。则阶为 $p^a q^b$ 的有限群 $G$ 必为可解群。

**证明.** 对 $|G|$ 归纳。若 $a = 0$ 或 $b = 0$，则 $G$ 为素数幂阶群，从而幂零且可解（第 2.2 节命题 2.25）。以下设 $a, b \ge 1$ 且 $p \ne q$。若 $G$ 存在非平凡真正规子群 $N$，则 $N$ 与 $G/N$ 的阶均形如 $p^{a'}q^{b'}$ 且严格小于 $|G|$，由归纳假设二者可解，从而 $G$ 可解。若 $G$ 为单群：交换情形平凡；反设 $G$ 非交换单，取 Sylow $q$-子群 $Q \in \operatorname{Syl}_q(G)$（$|Q| = q^b > 1$）。由第 2.1 节定理 2.7，$Z(Q) \ne 1$，取 $1 \ne g \in Z(Q)$。则 $Q \subseteq C_G(g)$，故 $g$ 的共轭类大小 $|C| = [G : C_G(g)]$ 整除 $[G : Q] = p^a$，从而 $|C| = p^k$。因 $G$ 非交换单，中心 $Z(G) = 1$，故 $g \notin Z(G)$ 即 $k \ge 1$，这与引理 3.20(2) 矛盾。 $\blacksquare$

## 3.2 诱导表示与 Frobenius 互反律

本节 $H \le G$ 为子群。涉及特征标的公式取 $k = {\mathbb{C}}$，其余结论对任意域成立。

### 3.2.1 限制与诱导

> [!NOTE] 定义 3.22（限制与诱导）
> $G$ 的表示 $V$ 限制到 $H$ 得到 $\operatorname{Res}^G_H V$。对 $H$ 的表示 $W$，把 $k[G]$ 视为 $(k[G], k[H])$-双模，定义**诱导表示**（induced representation）
>
> $$
> \operatorname{Ind}_H^G W = k[G] \otimes_{k[H]} W,
> $$
>
>   $G$ 经左乘作用于第一个因子。

> [!IMPORTANT] 命题 3.23（诱导表示的结构）
> 设 $s_1, \dots, s_m$ 是左陪集 $G/H$ 的代表元，$m = [G : H]$。(1) $\operatorname{Ind}_H^G W = \bigoplus_{i=1}^m s_i \otimes W$，从而 $\dim \operatorname{Ind}_H^G W = [G : H]\dim W$。(2) 对 $g \in G$，写 $g s_i = s_{\sigma(i)} h_i$（$h_i \in H$，$\sigma$ 为置换），则 $g(s_i \otimes w) = s_{\sigma(i)} \otimes h_i w$。(3) $\operatorname{Ind}_H^G k \cong k[G/H]$ 是置换表示，$\operatorname{Ind}_{\{1\}}^G k = k[G]$；对 $K \le H \le G$ 有 $\operatorname{Ind}_H^G \operatorname{Ind}_K^H \cong \operatorname{Ind}_K^G$。

**证明.** 由 $G = \bigsqcup_i s_i H$，$k[G] = \bigoplus_i s_i k[H]$ 是以 $\{s_i\}$ 为基的自由右 $k[H]$-模；张量积与直和交换，且 $s_i k[H] \otimes_{k[H]} W \cong s_i \otimes W \cong W$，得 (1)。(2) 由 $g s_i \otimes w = s_{\sigma(i)} h_i \otimes w = s_{\sigma(i)} \otimes h_i w$ 得到。(3) 的第一式由 (1)(2) 在 $W = k$ 时得到（$s_i \otimes 1 \leftrightarrow s_i H$），传递性来自张量积的结合律 $k[G] \otimes_{k[H]} (k[H] \otimes_{k[K]} U) \cong k[G] \otimes_{k[K]} U$。 $\blacksquare$

由 (2)，$\operatorname{Ind}_H^G W$ 中每个 $\rho(g)$ 是“分块置换矩阵”：它把第 $i$ 块经 $h_i$ 搬到第 $\sigma(i)$ 块。例如 $\operatorname{Ind}_{S_{n-1}}^{S_n} k = k^n$ 是 $S_n$ 的自然置换表示。

### 3.2.2 Frobenius 互反律作为伴随

> [!IMPORTANT] 定理 3.24（Frobenius 互反律）
> 对 $H$ 的表示 $W$ 与 $G$ 的表示 $V$，有关于 $V, W$ 自然的同构
>
> $$
> \operatorname{Hom}_G(\operatorname{Ind}_H^G W, V) \cong \operatorname{Hom}_H(W, \operatorname{Res}^G_H V),
> $$
>
>   即 $\operatorname{Ind}_H^G \dashv \operatorname{Res}^G_H$。又 $\operatorname{Ind}_H^G W$ 同构于余诱导 $\operatorname{CoInd}_H^G W = \operatorname{Hom}_{k[H]}(k[G], W)$，后者是 $\operatorname{Res}^G_H$ 的右伴随，故 $\operatorname{Ind}_H^G$ 同时是 $\operatorname{Res}^G_H$ 的左伴随与右伴随。

**证明.** 定义 $\Phi(f)(w) = f(1 \otimes w)$ 与 $\Psi(\varphi)(a \otimes w) = a\varphi(w)$。$\Psi(\varphi)$ 在 $k[H]$ 上平衡：对 $h \in H$，$\Psi(\varphi)(ah \otimes w) = ah\varphi(w) = a\varphi(hw) = \Psi(\varphi)(a \otimes hw)$，这用到 $\varphi$ 是 $H$-同态；$\Psi(\varphi)$ 显然 $G$-等变，$\Phi(f)$ 是 $H$-同态。又 $\Phi\Psi(\varphi)(w) = \varphi(w)$，$\Psi\Phi(f)(a \otimes w) = af(1 \otimes w) = f(a \otimes w)$，二者互逆，自然性按定义核对。这正是张量–$\operatorname{Hom}$ 伴随 $\operatorname{Hom}_{k[G]}(k[G] \otimes_{k[H]} W, V) \cong \operatorname{Hom}_{k[H]}(W, \operatorname{Hom}_{k[G]}(k[G], V))$ 与 $\operatorname{Hom}_{k[G]}(k[G], V) \cong V$ 的复合。

  对余诱导（$G$ 作用为 $(gF)(x) = F(xg)$），另一个张量–$\operatorname{Hom}$ 伴随给出 $\operatorname{Hom}_G(V, \operatorname{Hom}_{k[H]}(k[G], W)) \cong \operatorname{Hom}_H(\operatorname{Res}^G_H V, W)$。定义 $\theta\colon \operatorname{Ind}_H^G W \to \operatorname{CoInd}_H^G W$，$\theta(g \otimes w)(x) = (xg)w$（当 $xg \in H$），否则为 $0$（$x \in G$，再线性延拓）。直接验证 $\theta$ 良定义、$H$-线性且 $G$-等变；$\theta$ 把 $s_i \otimes W$ 同构地映到支集在陪集 $Hs_i^{-1}$ 上的函数所成子空间，而 $G = \bigsqcup_i Hs_i^{-1}$，故 $\theta$ 为同构。 $\blacksquare$

> **注 3.25（Kan 扩张的观点）**：
  把 $G$ 视为单对象范畴 $\mathbf{B}G$，则表示就是函子 $\mathbf{B}G \to {\mathbf{Vect}}_k$，限制是沿包含 $\iota\colon \mathbf{B}H \to \mathbf{B}G$ 的预复合 $\iota^*$。卷一第 8 章的逐点公式给出左 Kan 扩张在唯一对象处的值为余端 $\int^{\mathbf{B}H} k[\operatorname{Hom}_{\mathbf{B}G}(\iota(-), \ast)] \otimes W(-) = k[G] \otimes_{k[H]} W$，右 Kan 扩张为 $\operatorname{Hom}_{k[H]}(k[G], W)$；Frobenius 互反律正是 $\operatorname{Lan}_\iota \dashv \iota^* \dashv \operatorname{Ran}_\iota$。对有限群，同构 $\theta$ 使左、右 Kan 扩张重合；对无限指数的子群二者一般不同。逻辑超学说中存在量词与拉回函子的同名伴随恒等式见卷一第 16 章。

> [!IMPORTANT] 推论 3.26（特征标形式）
> 设 $k = {\mathbb{C}}$，$\psi$ 为 $H$ 的特征标，$\chi$ 为 $G$ 的特征标，则 $\langle \operatorname{Ind}_H^G \psi, \chi \rangle_G = \langle \psi, \operatorname{Res}^G_H \chi \rangle_H$。特别地，对不可约的 $V$ 与 $W$，$V$ 在 $\operatorname{Ind}_H^G W$ 中的重数等于 $W$ 在 $\operatorname{Res}^G_H V$ 中的重数。

**证明.** 两边分别等于 $\dim \operatorname{Hom}_G(\operatorname{Ind}_H^G W, V)$ 与 $\dim \operatorname{Hom}_H(W, \operatorname{Res}^G_H V)$（定理 3.11，两数为实数故内积次序无关），由定理 3.24 相等。 $\blacksquare$

### 3.2.3 诱导特征标公式与 Mackey 公式

> [!IMPORTANT] 定理 3.27（诱导特征标公式）
> 设 $\psi = \chi_W$，$s_1, \dots, s_m$ 如命题 3.23。则
>
> $$
> \chi_{\operatorname{Ind}_H^G W}(g) = \sum_{\substack{1 \le i \le m \\ s_i^{-1}gs_i \in H}} \psi(s_i^{-1}gs_i) = \frac{1}{|H|}\sum_{\substack{x \in G \\ x^{-1}gx \in H}} \psi(x^{-1}gx),
> $$
>
>   其中第二个等号要求 $\operatorname{char} k \nmid |H|$。特别地，$\chi_{\operatorname{Ind}_H^G 1}(g)$ 是 $g$ 在 $G/H$ 上的不动点个数。

**证明.** 由命题 3.23(2)，$\rho(g)$ 把块 $s_i \otimes W$ 映到块 $s_{\sigma(i)} \otimes W$，对迹有贡献的只有 $\sigma(i) = i$ 的块，即 $gs_iH = s_iH$，亦即 $s_i^{-1}gs_i \in H$；此时 $h_i = s_i^{-1}gs_i$，该块上的作用为 $\rho_W(h_i)$，贡献 $\psi(s_i^{-1}gs_i)$。第二种写法中令 $x = s_ih$（$h \in H$），则 $x^{-1}gx = h^{-1}(s_i^{-1}gs_i)h$，$\psi$ 是 $H$ 上的类函数，每个陪集贡献 $|H|$ 个相同的项。 $\blacksquare$

> [!IMPORTANT] 定理 3.28（Mackey 公式）
> 设 $H, K \le G$，$S$ 是双陪集 $K \backslash G / H$ 的代表元集。对 $s \in S$，令 $K_s = K \cap sHs^{-1}$，$W^s$ 为 $W$ 上的 $K_s$-表示 $x \mapsto \rho_W(s^{-1}xs)$。则
>
> $$
> \operatorname{Res}^G_K \operatorname{Ind}_H^G W \cong \bigoplus_{s \in S} \operatorname{Ind}_{K_s}^K W^s.
> $$

**证明要点.** $\operatorname{Ind}_H^G W = \bigoplus_{s \in S} X_s$，其中 $X_s = k[KsH] \otimes_{k[H]} W$ 是 $K$-稳定的；映射 $x \otimes w \mapsto xs \otimes w$ 在 $k[K_s]$ 上平衡（对 $y \in K_s$，$xys \otimes w = xs \otimes (s^{-1}ys)w$），并经 $K/K_s \cong KsH/H$，$xK_s \mapsto xsH$ 给出同构 $\operatorname{Ind}_{K_s}^K W^s \cong X_s$。 $\blacksquare$

> [!IMPORTANT] 推论 3.29（Mackey 不可约判据）
> 设 $k = {\mathbb{C}}$，$H_s = H \cap sHs^{-1}$。则 $\operatorname{Ind}_H^G W$ 不可约，当且仅当 $W$ 不可约，且对每个 $s \in G \setminus H$，$H_s$ 的表示 $W^s$ 与 $\operatorname{Res}^H_{H_s} W$ 没有公共的不可约成分。当 $H \trianglelefteq G$ 时，后一条件即：对 $s \notin H$，$W^s \not\cong W$。

**证明.** 由推论 3.26 与 Mackey 公式（取 $K = H$），
  
$$
\langle \operatorname{Ind} W, \operatorname{Ind} W \rangle_G = \langle \operatorname{Res}_H \operatorname{Ind} W, W \rangle_H = \sum_{s \in H \backslash G/H} \langle W^s, \operatorname{Res}_{H_s} W \rangle_{H_s}.
$$

  $s = 1$ 的项为 $\langle W, W \rangle_H \ge 1$，其余各项非负；总和为 $1$ 当且仅当 $\langle W, W \rangle_H = 1$ 且其余各项为零。 $\blacksquare$

### 3.2.4 用诱导构造不可约表示

#### 例 3.30（由 $A_3$ 诱导 $S_3$ 的二维表示）

  $A_3 = \langle c \rangle$，$c = (123)$，$\chi_\omega(c) = \omega$。$\operatorname{Ind}_{A_3}^{S_3}\chi_\omega$ 是二维的；以 $1, (12)$ 为陪集代表元，其特征标在 $e$ 上为 $2$，在 $c$ 上为 $\chi_\omega(c) + \chi_\omega(c^2) = \omega + \omega^2 = -1$，在对换上为 $0$（对换不共轭于 $A_3$ 中的元素）。这正是 $\chi^{(2,1)}$。与 Mackey 判据一致：$\chi_\omega^{(12)} = \chi_{\omega^2} \ne \chi_\omega$。

#### 例 3.31（仿射群 $\operatorname{Aff}({\mathbb{F}}_q)$）

  设 $G = \{x \mapsto ax + b : a \in {\mathbb{F}}_q^\times, b \in {\mathbb{F}}_q\}$，$|G| = q(q - 1)$；平移子群 $N = \{t_b\} \cong {\mathbb{F}}_q$ 正规，$G/N \cong {\mathbb{F}}_q^\times$。记 $m_a(x) = ax$，则 $m_a^{-1} t_b m_a = t_{a^{-1}b}$。取 ${\mathbb{F}}_q$ 的非平凡加法特征 $\psi$（有限交换群的对偶群与原群同阶），以 $\{m_a\}$ 为陪集代表元，由诱导特征标公式，$\chi = \chi_{\operatorname{Ind}_N^G\psi}$ 满足 $\chi(1) = q - 1$；对 $b \ne 0$，$\chi(t_b) = \sum_{a \in {\mathbb{F}}_q^\times} \psi(a^{-1}b) = \sum_{c \in {\mathbb{F}}_q}\psi(c) - 1 = -1$；在 $N$ 外 $\chi = 0$（$N$ 正规，$N$ 外的元素不共轭于 $N$ 中元素）。于是
  
$$
\langle \chi, \chi \rangle_G = \frac{(q-1)^2 + (q - 1)\cdot 1}{q(q-1)} = 1,
$$

  $\operatorname{Ind}_N^G\psi$ 是 $q - 1$ 维不可约表示。连同由 $G/N$ 拉回的 $q - 1$ 个一维表示，$(q - 1) + (q - 1)^2 = |G|$，这就是全部不可约表示；$G$ 恰有 $q$ 个共轭类。

#### 例 3.32（由 $S_3$ 诱导到 $S_4$）

  把例 3.18 的特征标限制到 $S_3$（列 $e, (12), (123)$）：$\chi^{(2,2)} \mapsto (2, 0, -1) = \chi^{(2,1)}$，$\chi^{(3,1)} \mapsto (3, 1, 0) = \chi^{(3)} + \chi^{(2,1)}$，$\chi^{(2,1,1)} \mapsto (3, -1, 0) = \chi^{(1^3)} + \chi^{(2,1)}$。由推论 3.26，
  
$$
\begin{aligned}
      \operatorname{Ind}_{S_3}^{S_4}\chi^{(3)} &= \chi^{(4)} + \chi^{(3,1)}, \qquad \operatorname{Ind}_{S_3}^{S_4}\chi^{(1^3)} = \chi^{(1^4)} + \chi^{(2,1,1)}, \\
      \operatorname{Ind}_{S_3}^{S_4}\chi^{(2,1)} &= \chi^{(3,1)} + \chi^{(2,2)} + \chi^{(2,1,1)}.
    \end{aligned}
$$

  维数分别为 $4 = 1 + 3$、$4 = 1 + 3$、$8 = 3 + 2 + 3$。右边的分拆恰是在左边的 Young 图上添加一个方格所得的全部 Young 图，这是第 3.3.2 小节分支律的特例。

### 3.2.5 Clifford 理论、射影表示与 Schur 乘子

当 $N \trianglelefteq G$ 为正规子群时，把 $G$ 的不可约表示限制到 $N$ 上如何分解？这一与 Mackey 公式互补的问题由 Clifford 理论回答，并自然引出射影表示与群上同调 $H^2(G, {\mathbb{C}}^\times)$。以下取 $k = {\mathbb{C}}$。

> [!IMPORTANT] 定理 3.33（Clifford 定理）
> 设 $N \trianglelefteq G$，$V$ 为 $G$ 的不可约表示，$W$ 为 $\operatorname{Res}^G_N V$ 的一个不可约子表示。对 $g \in G$，定义共轭 $N$-表示 $W^g$（底层空间为 $W$，作用 $n \cdot_g w \coloneqq (g^{-1}ng)w$），并称
>
> $$
> I_G(W) \coloneqq \{g \in G : W^g \cong W\} \ge N
> $$
>
>   为 $W$ 在 $G$ 中的**惯性群**（inertia group）。则：
>
> 1. $\operatorname{Res}^G_N V$ 分解为 $W$ 的互不同构共轭表示的等重直和：
>
> $$
> \operatorname{Res}^G_N V \cong \bigoplus_{g \in G/I_G(W)} (W^g)^{\oplus e} \qquad (e \ge 1).
> $$
> 2. 令 $V_W$ 为 $\operatorname{Res}^G_N V$ 中同构于 $W$ 的全部不可约 $N$-子表示之和（$W$-同型分量）。则 $V_W$ 是 $I_G(W)$ 的不可约表示，满足 $\operatorname{Res}^{I_G(W)}_N V_W \cong W^{\oplus e}$，且 $V \cong \operatorname{Ind}_{I_G(W)}^G V_W$。

**证明.** (1) $\sum_{g \in G} gW$ 是 $V$ 的非零 $G$-子表示，故等于 $V$；每个 $gW$ 作为 $N$-表示同构于 $W^g$，依次加入 $gW$ 时，它与已有之和的交是其子表示，由不可约性，或为零或等于 $gW$。舍去后一种情形，便把 $\operatorname{Res}^G_N V$ 写为部分 $gW$ 的直和。按同构类归并为 $N$-同型分量 $V_{W^g}$；对任意 $h \in G$，左乘 $h$ 将 $V_W$ 线性同构地映至 $V_{W^h}$，因而 $G$ 在全部不同的同型分量上传递作用，且 $V_W$ 的稳定子恰为 $I_G(W)$。由此各同型分量维数相等，重数同为 $e$。

  (2) $V_W$ 为 $I_G(W)$-子表示，且 $V = \bigoplus_{g \in G/I_G(W)} g V_W$，由命题 3.23 得 $V \cong \operatorname{Ind}_{I_G(W)}^G V_W$。若 $V_W$ 有非零真 $I_G(W)$-子表示 $U$，则 $\operatorname{Ind}_{I_G(W)}^G U$ 为 $V$ 的非零真 $G$-子表示，与 $V$ 不可约矛盾。 $\blacksquare$

定理 3.33 把 $G$ 的不可约表示归结为惯性群 $I_G(W)$ 上满足 $\operatorname{Res}^{I_G(W)}_N V_W \cong W^{\oplus e}$ 的情形；此时往往只需研究 $I_G(W) = G$ 的情形。然而即便对一切 $g \in G$ 有 $W^g \cong W$，$W$ 本身也未必能延拓为 $G$ 的普通线性表示：由 Schur 引理，每个 $g \in G$ 对应唯一相差标量的可逆算子 $A(g) \in \mathrm{GL}(W)$ 使 $A(g)\rho_W(g^{-1}ng)A(g)^{-1} = \rho_W(n)$，从而 $A(g)A(h) = \alpha(g, h)A(gh)$（$\alpha(g, h) \in {\mathbb{C}}^\times$），这是一个射影表示。

> [!NOTE] 定义 3.34（射影表示与 Schur 乘子）
> 有限群 $G$ 在复空间 $V$ 上的**射影表示**（projective representation）是群同态 $\bar\rho \colon G \to \mathrm{PGL}(V)$；选取提升 $\rho \colon G \to \mathrm{GL}(V)$（$\rho(1) = \mathrm{id}_V$），则存在函数 $\alpha \colon G \times G \to {\mathbb{C}}^\times$ 满足 $\rho(g)\rho(h) = \alpha(g, h)\rho(gh)$。乘法结合律给出**$2$-上循环条件**
>
> $$
> \alpha(h, k)\,\alpha(g, hk) = \alpha(g, h)\,\alpha(gh, k).
> $$
>
>   将提升改换为 $\rho'(g) = c(g)\rho(g)$（$c(g) \in {\mathbb{C}}^\times$）使 $\alpha$ 乘以上边缘 $c(g)c(h)c(gh)^{-1}$，故 $\bar\rho$ 唯一决定上同调类 $[\alpha] \in H^2(G, {\mathbb{C}}^\times)$（平凡作用，见第 6.1 节）。有限交换群 $M(G) \coloneqq H^2(G, {\mathbb{C}}^\times)$ 称为 $G$ 的 **Schur 乘子**（Schur multiplier）。

> [!IMPORTANT] 命题 3.35（射影表示的线性化与 Clifford 障碍）
> (1) 射影表示 $\bar\rho$ 可提升为普通线性表示 $G \to \mathrm{GL}(V)$，当且仅当 $[\alpha] = 1 \in H^2(G, {\mathbb{C}}^\times)$。
>   (2) 对任一有限群 $G$，存在有限中心扩张 $1 \to A \to \widetilde{G} \to G \to 1$（称为 **Schur 覆叠群**，Schur cover），满足 $A \subseteq Z(\widetilde{G}) \cap [\widetilde{G}, \widetilde{G}]$ 且 $A \cong M(G)$，使 $G$ 的每个射影表示都提升为 $\widetilde{G}$ 的线性表示。
>   (3) 在定理 3.33 中若 $I_G(W) = G$，则 $W$ 延拓为 $G$ 的带 $2$-上循环 $\alpha$（下降至 $H^2(G/N, {\mathbb{C}}^\times)$）的射影表示 $\widetilde{W}$，且存在 $G/N$ 的带逆上循环 $\alpha^{-1}$ 的不可约射影表示 $U$ 使 $V \cong \widetilde{W} \otimes U$（特别地 $e = \dim U \mid [G : N]$）。

**证明要点.** (1) 提升存在等价于存在 $c\colon G \to {\mathbb{C}}^\times$ 使 $\alpha(g, h) = c(g)c(h)c(gh)^{-1}$，即 $[\alpha] = 1$。(2) 由第 6.1 节，$H^2(G, {\mathbb{C}}^\times)$ 是有限群，其上循环类可由有限阶单位根实现，从而拉回构造有限中心扩张 $\widetilde{G}$ 使映射 $\operatorname{Hom}(A, {\mathbb{C}}^\times) \to H^2(G, {\mathbb{C}}^\times)$ 满射，进而一切射影表示经 $\widetilde{G}$ 线性化。(3) 在 $V \cong W \otimes_{\mathbb{C}} \operatorname{Hom}_N(W, V)$ 中，$g \in G$ 同时通过 $\widetilde{W}$ 与 $\operatorname{Hom}_N(W, V)$ 作用；两者各自的标量歧义互为倒数，抵消后构成 $G$ 的线性表示 $V$。 $\blacksquare$

经典例子：Klein 四元群 $V_4$ 的 Schur 乘子 $M(V_4) \cong {\mathbb{Z}}/2$，Pauli 矩阵给出的二维射影表示 $V_4 \to \mathrm{PGL}_2({\mathbb{C}})$ 无法线性化为 $V_4$ 的表示（$V_4$ 交换，无二维不可约线性表示），但提升为 Schur 覆叠群 $Q_8$（或 $D_4$）的二维不可约表示（例 3.19）。对交错群，$n \ge 4$ 且 $n \ne 6, 7$ 时 $M(A_n) \cong {\mathbb{Z}}/2$（$n = 6, 7$ 时为 ${\mathbb{Z}}/6$），对应的二重覆叠 $2.A_n$ 产生对称群与交错群的旋量表示，与第 1.3 节中 $\mathrm{Spin}(n) \to \mathrm{SO}(n)$ 平行。

## 3.3 对称群表示与模表示导引

### 3.3.1 分拆、Young 表与 Specht 模

> [!NOTE] 定义 3.36（分拆、Young 图与 Young 表）
> $n$ 的**分拆**（partition）$\lambda \vdash n$ 是正整数列 $\lambda_1 \ge \lambda_2 \ge \cdots \ge \lambda_\ell > 0$，$\sum_i \lambda_i = n$，$\ell = \ell(\lambda)$ 为其长度；重复部分记为幂，如 $(2, 1, 1) = (2, 1^2)$。其 **Young 图**（Young diagram）是方格集 $\{(i, j) : 1 \le i \le \ell,\ 1 \le j \le \lambda_i\}$（第 $i$ 行左对齐放 $\lambda_i$ 格）；转置所得分拆记为 $\lambda'$。形状为 $\lambda$ 的 **Young 表**（Young tableau）是把 $1, \dots, n$ 不重复地填入方格；若每行自左向右、每列自上向下递增，则称为**标准 Young 表**（standard Young tableau），其个数记为 $f^\lambda$。分拆按字典序比较：$\lambda > \mu$ 指第一个非零的 $\lambda_i - \mu_i$ 为正。

$S_n$ 中两个置换共轭当且仅当轮换型相同，故共轭类与 $n$ 的分拆一一对应；含 $a_m$ 个 $m$-轮换的类有 $n!/z_\mu$ 个元素，$z_\mu = \prod_m m^{a_m}a_m!$ 是中心化子的阶。于是 $S_n$ 恰有 $p(n)$ 个不可约复表示，$p(n)$ 为分拆数。本节的目标是对每个 $\lambda \vdash n$ 在 ${\mathbb{Q}}$ 上具体构造一个不可约表示。

$S_n$ 按 $(\sigma T)(i, j) = \sigma(T(i, j))$ 作用于 Young 表。对 Young 表 $T$，记 $R_T$ 为保持 $T$ 每一行（作为集合）的置换所成的**行群**（row group），$C_T$ 为**列群**（column group）；显然 $R_{\sigma T} = \sigma R_T\sigma^{-1}$，$C_{\sigma T} = \sigma C_T \sigma^{-1}$，且 $R_T \cap C_T = \{1\}$。令 $T_\lambda$ 为按行依次填入 $1, \dots, n$ 的 Young 表，$P_\lambda = R_{T_\lambda}$，$Q_\lambda = C_{T_\lambda}$，并在 ${\mathbb{Q}}[S_n]$ 中定义

$$
a_\lambda = \sum_{p \in P_\lambda} p, \qquad b_\lambda = \sum_{q \in Q_\lambda} \operatorname{sgn}(q)\,q, \qquad c_\lambda = a_\lambda b_\lambda .
$$

$c_\lambda$ 称为 **Young 对称化子**（Young symmetrizer）。由 $P_\lambda \cap Q_\lambda = \{1\}$，乘积 $pq$ 两两不同，故 $c_\lambda = \sum_{p, q}\operatorname{sgn}(q)\,pq$ 中单位元的系数为 $1$，$c_\lambda \ne 0$。

> [!NOTE] 定义 3.37（Specht 模）
> 称左理想 $S^\lambda = {\mathbb{Q}}[S_n]\,c_\lambda$ 为 **Specht 模**，记其特征标为 $\chi^\lambda$。对其他形状为 $\lambda$ 的表 $T = \sigma T_\lambda$，$c_T = \sigma c_\lambda\sigma^{-1}$，右乘 $\sigma^{-1}$ 给出左模同构 ${\mathbb{Q}}[S_n]c_\lambda \cong {\mathbb{Q}}[S_n]c_T$，故 $S^\lambda$ 只依赖于形状。

> [!IMPORTANT] 引理 3.38（组合引理）
> 设 $T, T'$ 分别是形状 $\lambda, \mu$ 的 Young 表，$\lambda \ge \mu$。若 $T$ 中同行的任意两个数在 $T'$ 中都不同列，则 $\lambda = \mu$，且存在 $p \in R_T$、$q' \in C_{T'}$ 使 $pT = q'T'$。

**证明.** $T$ 第一行的 $\lambda_1$ 个数在 $T'$ 中两两不同列，而 $T'$ 只有 $\mu_1$ 列，故 $\mu_1 \ge \lambda_1$；结合 $\lambda \ge \mu$ 得 $\lambda_1 = \mu_1$，于是 $T'$ 的每一列恰含其中一个数，存在 $q'_1 \in C_{T'}$ 把它们都移到第一行，即 $q'_1T'$ 与 $T$ 的第一行作为集合相同。$q'_1T'$ 与 $T'$ 的列集合相同，假设仍成立；去掉两表的第一行，对余下的行归纳（余下形状仍满足字典序条件），逐行得到 $\lambda_i = \mu_i$ 以及 $q' = q'_\ell \cdots q'_1 \in C_{T'}$，使 $q'T'$ 与 $T$ 各行作为集合相同；于是存在 $p \in R_T$ 使 $pT = q'T'$。 $\blacksquare$

> [!IMPORTANT] 引理 3.39（Young 对称化子的基本引理）
> (1) 对任意 $x \in {\mathbb{Q}}[S_n]$，$a_\lambda x b_\lambda \in {\mathbb{Q}} c_\lambda$。(2) 若 $\lambda > \mu$，则对任意 $x \in {\mathbb{Q}}[S_n]$，$a_\lambda x b_\mu = 0$。(3) $c_\lambda^2 = n_\lambda c_\lambda$，其中 $n_\lambda = n!/\dim S^\lambda \ne 0$。

**证明.** 由线性，(1)(2) 只需对 $x = g \in S_n$ 验证。先看一个机制：若有对换 $t \in P_\lambda$ 使 $g^{-1}tg \in Q_\mu$，则由 $a_\lambda t = a_\lambda$ 与 $(g^{-1}tg)b_\mu = -b_\mu$ 得
  
$$
a_\lambda g b_\mu = a_\lambda t g b_\mu = a_\lambda g (g^{-1}tg) b_\mu = -a_\lambda g b_\mu,
$$

  故 $a_\lambda gb_\mu = 0$。(2) 对 $T = T_\lambda$ 与 $T' = gT_\mu$ 应用组合引理：$\lambda \ne \mu$，故存在 $i \ne j$ 在 $T_\lambda$ 中同行、在 $gT_\mu$ 中同列；$t = (i\,j)$ 满足 $t \in P_\lambda$ 且 $t \in C_{gT_\mu} = gQ_\mu g^{-1}$，由上述机制得 $a_\lambda g b_\mu = 0$。(1) 若 $g = pq$（$p \in P_\lambda$，$q \in Q_\lambda$），则 $a_\lambda g b_\lambda = \operatorname{sgn}(q)\,c_\lambda$。若 $g \notin P_\lambda Q_\lambda$，对 $T_\lambda$ 与 $gT_\lambda$ 应用组合引理：倘若不存在所述的一对数，则 $pT_\lambda = q'gT_\lambda$，其中 $q' = gqg^{-1} \in C_{gT_\lambda}$，于是 $pT_\lambda = gqT_\lambda$，$p = gq$，$g = pq^{-1} \in P_\lambda Q_\lambda$，矛盾；故机制适用，$a_\lambda g b_\lambda = 0$。

  (3) 由 (1)，$c_\lambda^2 = a_\lambda(b_\lambda a_\lambda)b_\lambda = n_\lambda c_\lambda$，$n_\lambda \in {\mathbb{Q}}$。考虑右乘 $R\colon x \mapsto xc_\lambda$。在基 $S_n$ 下，$gc_\lambda$ 中 $g$ 的系数等于 $c_\lambda$ 中单位元的系数 $1$，故 $\operatorname{tr} R = n!$。$R$ 的像为 $S^\lambda$，且在 $S^\lambda$ 上作用为乘以 $n_\lambda$，故 $R^2 = n_\lambda R$。若 $n_\lambda = 0$，则 $R$ 幂零，迹为 $0 \ne n!$，矛盾。于是 $R/n_\lambda$ 是到 $S^\lambda$ 的投影，$n!/n_\lambda = \operatorname{tr}(R/n_\lambda) = \dim S^\lambda$。 $\blacksquare$

> [!IMPORTANT] 定理 3.40（Specht 模给出 $S_n$ 的全部不可约表示）
> (1) 对每个 $\lambda \vdash n$，$S^\lambda$ 是不可约 ${\mathbb{Q}}[S_n]$-模，且 $\operatorname{End}_{S_n}(S^\lambda) = {\mathbb{Q}}$；对任意特征 $0$ 的域 $K$，$K \otimes_{\mathbb{Q}} S^\lambda$ 仍不可约。(2) $\lambda \ne \mu$ 时 $S^\lambda \not\cong S^\mu$。(3) $\{S^\lambda : \lambda \vdash n\}$ 是 $S_n$ 在 ${\mathbb{Q}}$ 上与在 ${\mathbb{C}}$ 上的不可约表示的完全代表系；特别地，$S_n$ 的每个不可约复表示都可由有理矩阵实现。

**证明.** 记 $A = {\mathbb{Q}}[S_n]$，$e_\lambda = c_\lambda/n_\lambda$ 为幂等元。对幂等元 $e$ 与 $A$-模 $M$，$f \mapsto f(e)$ 给出 $\operatorname{Hom}_A(Ae, M) \cong eM$（$f(e) = f(e^2) = ef(e)$；逆映射为 $m \mapsto (a \mapsto am)$）。于是由引理 3.39(1)，
  
$$
\operatorname{End}_A(S^\lambda) \cong e_\lambda A e_\lambda \subseteq a_\lambda A b_\lambda = {\mathbb{Q}} c_\lambda,
$$

  而 $e_\lambda \ne 0$ 属于左边，故 $\operatorname{End}_A(S^\lambda)$ 是一维的。由 Maschke 定理 $S^\lambda$ 是不可约模的直和；若直和项至少有两个，则各直和项上的投影线性无关，自同态代数的维数至少为 $2$，故 $S^\lambda$ 不可约。对 $K \supseteq {\mathbb{Q}}$ 重复同一计算（$c_\lambda K[S_n] c_\lambda \subseteq Kc_\lambda$），得 (1)。若 $\lambda > \mu$，由引理 3.39(2)，$\operatorname{Hom}_A(S^\lambda, S^\mu) \cong e_\lambda A c_\mu \subseteq a_\lambda A b_\mu = 0$，得 (2)。由 (1)(2)，${\mathbb{C}} \otimes S^\lambda$ 是 $p(n)$ 个两两不同构的不可约复表示，而不可约复表示恰有 $p(n)$ 个（定理 3.13），故已全部列出。在 ${\mathbb{Q}}$ 上，任一不可约 ${\mathbb{Q}}[S_n]$-模 $U$ 满足 ${\mathbb{C}} \otimes U$ 含某个 ${\mathbb{C}} \otimes S^\lambda$，而 $\operatorname{Hom}$ 与基域扩张交换，故 $\operatorname{Hom}_A(S^\lambda, U) \ne 0$，由 Schur 引理 $U \cong S^\lambda$，得 (3)。 $\blacksquare$

#### 例 3.41

  $\lambda = (n)$ 时 $P_\lambda = S_n$、$Q_\lambda = \{1\}$，$c_\lambda = \sum_g g$，$S^{(n)}$ 是平凡表示；$\lambda = (1^n)$ 时 $c_\lambda = \sum_g \operatorname{sgn}(g)\,g$，$S^{(1^n)}$ 是符号表示。$S^{(n-1,1)}$ 是 $n - 1$ 维标准表示（习题 3.4），$S^{(2,2)}$ 是例 3.18 中的二维表示。一般地 $S^{\lambda'} \cong S^\lambda \otimes \operatorname{sgn}$（证明从略），这与 $S_4$ 特征标表中 $\chi^{(2,1,1)} = \chi^{(3,1)}\operatorname{sgn}$、$\chi^{(2,2)}\operatorname{sgn} = \chi^{(2,2)}$ 一致。

> [!IMPORTANT] 命题 3.42（Young 规则的三角形式）
> 令 $U^\lambda = \operatorname{Ind}_{P_\lambda}^{S_n}{\mathbb{Q}}$，它是 $S_n$ 在形状 $\lambda$ 的 tabloid（各行作为无序集合的 Young 表）上的置换表示。则
>
> $$
> U^\lambda \cong S^\lambda \oplus \bigoplus_{\mu > \lambda} (S^\mu)^{\oplus K_{\mu\lambda}}, \qquad K_{\mu\lambda} \in {\mathbb{Z}}_{\ge 0}.
> $$

**证明.** $x \otimes 1 \mapsto xa_\lambda$ 给出 $U^\lambda \cong Aa_\lambda$：它是良定义的满射，且对不同陪集 $sP_\lambda$，$sa_\lambda$ 的支集不交，故两边维数同为 $[S_n : P_\lambda]$。$a_\lambda/|P_\lambda|$ 是幂等元，故 $\operatorname{Hom}_A(Aa_\lambda, S^\mu) \cong a_\lambda A a_\mu b_\mu \subseteq a_\lambda A b_\mu$。$\mu < \lambda$ 时它为零（引理 3.39(2)）；$\mu = \lambda$ 时它含于 ${\mathbb{Q}} c_\lambda$ 且含非零元 $a_\lambda \cdot a_\lambda b_\lambda = |P_\lambda|c_\lambda$，为一维。由 $\operatorname{End}(S^\mu) = {\mathbb{Q}}$，重数等于 $\operatorname{Hom}$ 的维数。 $\blacksquare$

由定理 3.27，$\chi_{U^\lambda}(g)$ 等于 $g$ 固定的 tabloid 个数。这给出计算 $\chi^\lambda$ 的递归算法：按字典序从大到小，从 $\chi_{U^\lambda}$ 中扣除已求得的 $\chi^\mu$（$\mu > \lambda$）的分量，余项即 $\chi^\lambda$。第 3.4 节用它自动生成特征标表。

### 3.3.2 钩长公式与 Frobenius 特征标公式

方格 $(i, j)$ 的**钩**（hook）由它本身、它右方同行的方格与下方同列的方格组成，钩长 $h(i, j) = \lambda_i - j + \lambda'_j - i + 1$。下图为 $\lambda = (4, 2, 1)$ 各方格的钩长，其乘积为 $144$。

![矢量示意图](./figures/tikz-fd4040359a.svg)

> [!IMPORTANT] 定理 3.43（钩长公式）
> 对 $\lambda \vdash n$，
>
> $$
> \dim S^\lambda = f^\lambda = \frac{n!}{\prod_{(i, j) \in \lambda} h(i, j)}.
> $$

**证明要点.** 取 $N \ge \ell(\lambda)$，令 $l_i = \lambda_i + N - i$（严格递减）。由下面的 Frobenius 公式，$\dim S^\lambda = \chi^\lambda(1)$ 是 $\Delta(x)(x_1 + \cdots + x_N)^n$ 中 $x^{l}$ 的系数；用多项式展开与 Vandermonde 行列式可得
  
$$
\dim S^\lambda = \frac{n!}{l_1! \cdots l_N!}\prod_{i < j}(l_i - l_j).
$$

  再逐行约分：$l_1!/\prod_{j > 1}(l_1 - l_j)$ 恰为第一行各方格钩长之积，删去第一行后归纳。等式 $\dim S^\lambda = f^\lambda$ 可由分支律得到：两边都满足递推 $f^\lambda = \sum f^{\lambda^-}$（$\lambda^-$ 取遍删去一个角格所得的分拆），因为标准 Young 表中 $n$ 必位于某个角格。 $\blacksquare$

例如 $\dim S^{(3,1)} = 24/(4 \cdot 2 \cdot 1 \cdot 1) = 3$，$\dim S^{(2,2)} = 24/(3 \cdot 2 \cdot 2 \cdot 1) = 2$，$\dim S^{(3,2)} = 120/24 = 5$，$\dim S^{(4,2,1)} = 5040/144 = 35$。

> [!IMPORTANT] 定理 3.44（Frobenius 特征标公式）
> 取 $N \ge \ell(\lambda)$，记 $\Delta(x) = \prod_{1 \le i < j \le N}(x_i - x_j)$，幂和 $p_m(x) = x_1^m + \cdots + x_N^m$，对轮换型 $\mu = (1^{a_1}2^{a_2}\cdots)$ 令 $p_\mu = \prod_m p_m^{a_m}$。则 $\chi^\lambda(\mu)$ 等于 $\Delta(x)p_\mu(x)$ 中单项式 $x_1^{l_1}\cdots x_N^{l_N}$ 的系数，$l_i = \lambda_i + N - i$。等价地，记 Schur 多项式 $s_\lambda = \det(x_i^{\lambda_j + N - j})/\det(x_i^{N - j})$，有
>
> $$
> p_\mu = \sum_{\lambda \vdash n,\ \ell(\lambda) \le N} \chi^\lambda(\mu)\, s_\lambda .
> $$

**证明要点.** 由诱导特征标公式，$\chi_{U^\lambda}(\mu)$ 是 $p_\mu$ 中 $x^\lambda$ 的系数。把 $\Delta(x)p_\mu$ 的系数 $\theta_\lambda$ 按 $\Delta$ 的行列式展开，得到 $\theta_\lambda = \sum_{w \in S_N}\operatorname{sgn}(w)\,\chi_{U^{\lambda + \delta - w\delta}}$（$\delta = (N-1, \dots, 0)$，分量重排为分拆、含负分量的项删去），结合命题 3.42 知 $\theta_\lambda = \chi^\lambda + \sum_{\mu > \lambda} L_{\mu\lambda}\chi^\mu$，$L_{\mu\lambda} \in {\mathbb{Z}}$。再由 Cauchy 恒等式 $\sum_\mu p_\mu(x)p_\mu(y)/z_\mu = \prod_{i, j}(1 - x_iy_j)^{-1}$ 算出 $\langle \theta_\lambda, \theta_\lambda \rangle = 1 + \sum_\mu L_{\mu\lambda}^2 = 1$，故诸 $L_{\mu\lambda} = 0$，$\theta_\lambda = \chi^\lambda$。 $\blacksquare$

例如 $\lambda = (2, 1)$、$N = 2$、$\mu = (3) $：$\Delta p_3 = (x_1 - x_2)(x_1^3 + x_2^3)$ 中 $x_1^3x_2$ 的系数为 $-1 = \chi^{(2,1)}((123))$；$\mu = (1^3)$ 时 $(x_1 - x_2)(x_1 + x_2)^3$ 中该系数为 $3 - 1 = 2$。

> [!IMPORTANT] 定理 3.45（分支律）
> $\operatorname{Res}^{S_n}_{S_{n-1}} S^\lambda \cong \bigoplus_{\lambda^-} S^{\lambda^-}$，其中 $\lambda^-$ 取遍从 $\lambda$ 的 Young 图删去一个角格所得的分拆；由 Frobenius 互反律等价地，$\operatorname{Ind}_{S_{n-1}}^{S_n} S^\mu \cong \bigoplus_{\mu^+} S^{\mu^+}$（添加一个方格）。两者都是无重数的。（证明从略。）

### 3.3.3 Schur–Weyl 对偶

设 $V = {\mathbb{C}}^N$。$\mathrm{GL}(V)$ 在 $V^{\otimes n}$ 上对角作用 $g(v_1 \otimes \cdots \otimes v_n) = gv_1 \otimes \cdots \otimes gv_n$，$S_n$ 置换张量因子 $\sigma(v_1 \otimes \cdots \otimes v_n) = v_{\sigma^{-1}(1)} \otimes \cdots \otimes v_{\sigma^{-1}(n)}$，两个作用交换。

> [!IMPORTANT] 定理 3.46（Schur–Weyl 对偶）
> 记 $\mathcal{A} \subseteq \operatorname{End}(V^{\otimes n})$ 为 ${\mathbb{C}}[S_n]$ 的像，$\mathcal{B}$ 为 $\{g^{\otimes n} : g \in \mathrm{GL}(V)\}$ 的线性张成。则 (1) $\mathcal{A}$ 与 $\mathcal{B}$ 互为中心化子；(2) 作为 $\mathrm{GL}(V) \times S_n$ 的表示，
>
> $$
> V^{\otimes n} \cong \bigoplus_{\lambda \vdash n,\ \ell(\lambda) \le N} S_\lambda V \otimes S^\lambda,
> $$
>
>   其中 $S_\lambda V = \operatorname{Hom}_{S_n}(S^\lambda, V^{\otimes n})$ 是两两不同构的不可约 $\mathrm{GL}(V)$-表示，且 $\ell(\lambda) > N$ 时 $S_\lambda V = 0$；(3) $S_{(n)}V = \operatorname{Sym}^n V$，$S_{(1^n)}V = \bigwedge^n V$；$g$ 的特征值为 $x_1, \dots, x_N$ 时，$\operatorname{tr}(g|_{S_\lambda V}) = s_\lambda(x_1, \dots, x_N)$，且
>
> $$
> \dim S_\lambda V = \prod_{1 \le i < j \le N}\frac{\lambda_i - \lambda_j + j - i}{j - i}.
> $$

**证明要点.** (i) **双中心化子**：$\mathcal{A}$ 半单，按同型分量分解 $V^{\otimes n} = \bigoplus_\lambda S^\lambda \otimes \operatorname{Hom}_{S_n}(S^\lambda, V^{\otimes n})$，由 Schur 引理 $\operatorname{End}_{\mathcal{A}}(V^{\otimes n}) \cong \prod_\lambda \operatorname{End}(S_\lambda V)$，于是交换子代数的不可约模恰为非零的 $S_\lambda V$，且两两不同构，$\mathcal{A}$ 也是其交换子代数的中心化子。(ii) $\operatorname{End}_{\mathcal{A}}(V^{\otimes n})$ 是 $(\operatorname{End} V)^{\otimes n}$ 中的对称张量，特征 $0$ 时由极化恒等式它由诸 $b^{\otimes n}$（$b \in \operatorname{End} V$）张成；$(t + b)^{\otimes n}$ 是 $t$ 的多项式，且除有限个 $t$ 外 $t + b$ 可逆，故 $b^{\otimes n} \in \mathcal{B}$，$\mathcal{B} = \operatorname{End}_{\mathcal{A}}(V^{\otimes n})$。(iii) 对型为 $\mu$ 的 $\sigma$，$\operatorname{tr}(g^{\otimes n}\sigma) = p_\mu(x)$；另一方面它等于 $\sum_\lambda \chi^\lambda(\mu)\operatorname{tr}(g|_{S_\lambda V})$；与 Frobenius 公式比较，并用特征标表的可逆性，得 $\ell(\lambda) \le N$ 时 $\operatorname{tr}(g|_{S_\lambda V}) = s_\lambda(x)$，$\ell(\lambda) > N$ 时 $S_\lambda V = 0$；维数为 $s_\lambda(1, \dots, 1)$。 $\blacksquare$

例：$n = 2$ 时 $V \otimes V = \operatorname{Sym}^2 V \otimes \mathbf{1} \oplus \bigwedge^2 V \otimes \operatorname{sgn}$。$n = 3$、$N = 3$ 时，$\dim S_{(3)}V = 10$，$\dim S_{(2,1)}V = 2 \cdot 2 \cdot 2 = 8$，$\dim S_{(1^3)}V = 1$，与 $27 = 10 \cdot 1 + 8 \cdot 2 + 1 \cdot 1$ 相符；$N = 2$ 时 $\bigwedge^3{\mathbb{C}}^2 = 0$，$8 = 4 \cdot 1 + 2 \cdot 2$。在几何宇宙中，$\operatorname{Sym}(V) = \bigoplus_n \operatorname{Sym}^n V$ 就是多项式环 ${\mathbb{C}}[x_1, \dots, x_N]$，Schur 多项式 $s_\lambda$ 是其中的对称多项式。李代数一侧，$S_\lambda V$ 是 ${\mathfrak{gl}}_N$ 以 $\lambda$ 为最高权的不可约表示（第 14 章）；把 ${\mathbb{C}}[S_n]$ 形变为 Hecke 代数、把 $\mathrm{GL}_N$ 换为量子群，得到量子化的 Schur–Weyl 对偶（第 15.3 节）。

借助对称多项式环的基，Schur 多项式 $s_\lambda$ 既有行列式显式公式，又有乘积展开的组合规则。记 $h_k(x) \coloneqq \sum_{i_1 \le \dots \le i_k} x_{i_1}\cdots x_{i_k}$ 为 $k$ 次**完全齐次对称多项式**（complete homogeneous symmetric polynomial），$e_k(x) \coloneqq \sum_{i_1 < \dots < i_k} x_{i_1}\cdots x_{i_k}$ 为 $k$ 次**初等对称多项式**（约定 $h_0 = e_0 = 1$，$k < 0$ 时 $h_k = e_k = 0$）。

> [!IMPORTANT] 定理 3.47（Jacobi–Trudi 恒等式）
> 设 $\lambda$ 为分拆，$\ell(\lambda) \le r$，共轭分拆 $\lambda'$ 满足 $\ell(\lambda') = \lambda_1 \le s$。则
>
> $$
> s_\lambda = \det\bigl(h_{\lambda_i - i + j}\bigr)_{1 \le i, j \le r}
>     = \det\bigl(e_{\lambda'_i - i + j}\bigr)_{1 \le i, j \le s}.
> $$

**证明要点.** 取变量数 $N \ge r$，记 $e_m^{(i)}$ 为去掉 $x_i$ 后其余 $N - 1$ 个变量的 $m$ 次初等对称多项式。由生成函数恒等式 $\prod_{m \ne i}(1 - x_m t) \cdot \prod_{m=1}^N (1 - x_m t)^{-1} = (1 - x_i t)^{-1}$，比较 $t^d$ 系数得 $\sum_{m=0}^{N-1} (-1)^m e_m^{(i)} h_{d - m}(x) = x_i^d$（$d \ge 0$）。取 $d = \lambda_j + N - j$ 并令 $m = N - k$，将 $N \times N$ 矩阵 $E_{ik} \coloneqq (-1)^{N-k} e_{N-k}^{(i)}$ 与 $H_{kj} \coloneqq h_{\lambda_j - j + k}$ 相乘，即得 $(EH)_{ij} = x_i^{\lambda_j + N - j}$。当 $\lambda = 0$ 时 $H = (h_{k-j})$ 是对角元为 $1$ 的下三角阵，故 $\det E = \det(x_i^{N-j}) = \Delta(x)$。对一般 $\lambda$ 两边取行列式并除以 $\Delta(x)$，转置即得 $s_\lambda = \det(h_{\lambda_i - i + j})_{1 \le i, j \le N}$；当 $i > r$ 时 $\lambda_i = 0$，右下角为对角元 $1$ 的上三角块，约去即得 $r \times r$ 行列式。对称函数环上交换 $h_k \leftrightarrow e_k$ 的对合 $\omega$ 满足 $\omega(s_\lambda) = s_{\lambda'}$（对应表示论中张量乘以 $\operatorname{sgn}$），由此立得第二式（对偶 Jacobi–Trudi 恒等式）。 $\blacksquare$

> [!IMPORTANT] 定理 3.48（Littlewood–Richardson 规则）
> 在对称多项式展开 $s_\mu s_\nu = \sum_{\lambda \vdash |\mu| + |\nu|} c^\lambda_{\mu\nu}\, s_\lambda$ 中，非负整数 $c^\lambda_{\mu\nu}$（**Littlewood–Richardson 系数**）同时刻画了两类基本分解的重数：
>
> $$
> \begin{gathered}
> S_\mu V \otimes S_\nu V \cong \bigoplus_{\lambda} (S_\lambda V)^{\oplus c^\lambda_{\mu\nu}}, \\
>     \operatorname{Ind}_{S_m \times S_n}^{S_{m+n}}(S^\mu \otimes S^\nu) \cong \bigoplus_{\lambda} (S^\lambda)^{\oplus c^\lambda_{\mu\nu}}
> \end{gathered}
> $$
>
>   （$m = |\mu|$，$n = |\nu|$）。组合上，$c^\lambda_{\mu\nu}$ 等于形状为斜 Young 图 $\lambda/\mu$、内容为 $\nu$（含 $\nu_1$ 个 $1$、$\nu_2$ 个 $2$ 等）、每行弱递增、每列严格递增，且其**逆读词**（自上而下、每行自右向左读出的数字串）为**格词**（lattice word：任一前缀中数字 $i$ 的个数均不少于 $i + 1$ 的个数）的半标准斜 Young 表个数。

当 $\nu = (k)$ 或 $(1^k)$ 时，定理 3.48 退化为 **Pieri 规则**：$s_\mu h_k$（相应地 $s_\mu e_k$）是所有在 $\mu$ 上添加 $k$ 个不同列（相应地不同行）方格所得 $s_\lambda$ 的无重数和，而 $k = 1$ 即分支律（定理 3.45）。例如计算 $s_{(2,1)} s_{(1,1)}$：在 $\lambda/(2,1)$ 中填入一个 $1$ 与一个 $2$ 且逆读词为 $12$，迫使 $1$ 位于 $2$ 的严格上方，恰给出四种形状，于是

$$
s_{(2,1)} s_{(1,1)} = s_{(3,2)} + s_{(3,1,1)} + s_{(2,2,1)} + s_{(2,1^3)},
$$

对应 $S_5$ 中维数等式 $\binom{5}{2}\cdot 2 \cdot 1 = 5 + 6 + 5 + 4 = 20$，亦对应 $\mathrm{GL}_3({\mathbb{C}})$ 中 $8 \cdot 3 = 15 + 6 + 3 = 24$（长度大于 $3$ 的项 $(2,1^3)$ 消失）。

### 3.3.4 模表示导引：Maschke 定理的失效与块

本小节 $\operatorname{char} k = p > 0$ 且 $p$ 整除 $|G|$，此时 $k[G]$-模的理论称为**模表示论**（modular representation theory）。

#### 例 3.49（循环 $p$-群）

  设 $G = \langle g \rangle \cong {\mathbb{Z}}/p$。$k[x] \to k[G]$，$x \mapsto g$ 是满射，核含 $x^p - 1$，两边维数比较得 $k[G] \cong k[x]/(x^p - 1) = k[x]/((x - 1)^p)$；令 $y = x - 1$，$k[G] \cong k[y]/(y^p)$。这是局部环：非零元都形如 $y^ju$（$u$ 可逆），理想恰为链 $k[G] = (y^0) \supsetneq (y) \supsetneq \cdots \supsetneq (y^p) = 0$。因此：(1) 唯一的不可约表示是平凡表示 $k[G]/(y)$；(2) 正则表示不可分解（局部环只有平凡幂等元），却有 $p$ 个合成因子，都是平凡表示，$g$ 在其上作用为单个 Jordan 块 $J_p(1)$；(3) 由 Jordan 标准型，不可分解表示恰为 $J_m(1)$（$1 \le m \le p$），而子表示 $kN = (y^{p-1})$（$N = \sum_i g^i = (x-1)^{p-1}$）没有补空间，这是 Maschke 定理逆命题的具体形态。

> [!IMPORTANT] 命题 3.50（$p$-群的模表示）
> 设 $G$ 是 $p$-群，$\operatorname{char} k = p$。则平凡表示是唯一的不可约 $k[G]$-模；增广理想 $I = \{\sum a_g g : \sum a_g = 0\}$ 是 $k[G]$ 的 Jacobson 根，$k[G]$ 是局部环。

**证明.** 设 $V$ 不可约，$0 \ne v \in V$。${\mathbb{F}}_p \subseteq k$，轨道 $Gv$ 的 ${\mathbb{F}}_p$-线性张成 $U$ 是 $G$-稳定的有限集，$|U| = p^m$，$m \ge 1$。$G$ 作用于 $U \setminus \{0\}$，各轨道长度整除 $|G|$，都是 $p$ 的幂；而 $|U \setminus \{0\}| = p^m - 1$ 不被 $p$ 整除，故存在长度为 $1$ 的轨道，即非零的不动向量。于是 $V^G \ne 0$ 是子表示，$V = V^G$，不可约性迫使 $V \cong k$。Jacobson 根是全体单模零化子之交（第 4.1 节），此处即平凡模的零化子 $I$；$k[G]/I \cong k$，故 $k[G]$ 局部。 $\blacksquare$

> [!NOTE] 定义 3.51（块）
> 把 $k[G]$ 分解为不可分解双边理想之积 $k[G] = B_1 \times \cdots \times B_s$，对应于中心本原幂等元分解 $1 = e_1 + \cdots + e_s$；诸 $B_i$ 称为 $k[G]$ 的**块**（block）。每个不可分解模 $M$ 满足 $M = e_iM$ 对唯一的 $i$ 成立，称 $M$ 属于块 $B_i$；含平凡模的块称为主块。

$\operatorname{char} k \nmid |G|$ 且 $k$ 代数闭时，块就是矩阵块 $\operatorname{End}(V_i)$，每块恰含一个单模。模表示中一个块可以含多个单模，它们由非分裂扩张联系在一起。

#### 例 3.52（$S_3$ 在特征 $2$）

  设 $\operatorname{char} k = 2$，$c = (123)$，$t = (12)$，$e = 1 + c + c^2$（单位元与 3-轮换两个类和之和），则 $e$ 在中心中，且 $e^2 = 3e = e$。令 $D = k^2$，$S_3 \cong \mathrm{GL}_2({\mathbb{F}}_2) \subseteq \mathrm{GL}_2(k)$ 经此作用于 $D$。$c$ 对应 $\mathrm{GL}_2({\mathbb{F}}_2)$ 中的 3 阶元，如 $\left(\begin{smallmatrix} 0 & 1 \\ 1 & 1 \end{smallmatrix}\right)$，其特征多项式为 $x^2 + x + 1$，没有根 $1$；故 $c$ 在 $D$ 上没有非零不动向量，且 $1 + c + c^2$ 在 $D$ 上为零。$D$ 的不变直线必是 $c$ 的特征直线 $kv$，$cv = \omega v$，$\omega^2 + \omega + 1 = 0$；由 $tct^{-1} = c^{-1}$ 得 $c(tv) = tc^{-1}v = \omega^2\,tv$，而 $\omega^2 \ne \omega$，故 $tv \notin kv$。因此 $D$ 没有不变直线，是二维不可约表示，且在 $k$ 的任意扩域上仍不可约（即 $S^{(2,1)}$ 模 $2$ 的约化）。$e$ 在 $D$ 上作用为零，在平凡模上作用为 $3 = 1$。于是 $k[S_3] = k[S_3]e \times k[S_3](1 - e)$：(1) 因 $ce = e$，$k[S_3]e$ 由 $e, te$ 张成，$x \mapsto xe$ 给出代数同构 $k[\langle t \rangle] \cong k[S_3]e$，即 $k[y]/(y^2)$，这是主块，平凡模与符号模在特征 $2$ 下重合；(2) $\mathrm{GL}_2({\mathbb{F}}_2)$ 的 6 个矩阵张成 $M_2({\mathbb{F}}_2)$，故 $k[S_3] \to \operatorname{End}_k(D)$ 是满射，它通过 $k[S_3](1 - e)$ 分解，比较维数 $4 = 4$ 得 $k[S_3](1 - e) \cong M_2(k)$。故 $k[S_3] \cong k[y]/(y^2) \times M_2(k)$：两个块，两个单模；$D$ 独占一个块，是投射模。

> [!IMPORTANT] 定理 3.53（Brauer：单模的个数）
> 设 $k$ 代数闭，$\operatorname{char} k = p > 0$。称阶与 $p$ 互素的元素为 $p$-正则元，其共轭类为 $p$-正则类。则单 $k[G]$-模的同构类个数等于 $G$ 的 $p$-正则类个数。

**证明要点.** 记 $A = k[G]$，$J$ 为其 Jacobson 根。$A/J \cong \prod_i M_{d_i}(k)$（第 4.2 节），各矩阵因子对应单模，且 $[A/J, A/J] = \prod_i {\mathfrak{sl}}_{d_i}(k)$，故单模个数等于 $\dim_k A/(J + [A, A])$。关键一步是证明 $J + [A, A]$ 恰由满足 $a^{p^m} \in [A, A]$（对某个 $m$）的元素组成，并利用 $(a + b)^p \equiv a^p + b^p \pmod{[A, A]}$ 把每个群元素 $g$ 模此子空间约化到其 $p$-正则部分；由此商空间以 $p$-正则类为基。细节从略。 $\blacksquare$

例如 $S_3$：$p = 2$ 时 $2$-正则类为 $\{e\}$ 与 3-轮换类，对应平凡模与 $D$；$p = 3$ 时 $3$-正则类为 $\{e\}$ 与对换类，对应平凡模与符号模。$p = 3$ 时这两个单模位于同一个块：标准表示 $E = \{x \in k^3 : x_1 + x_2 + x_3 = 0\}$ 含子表示 $k(1,1,1)$（因 $1 + 1 + 1 = 0$），商为符号模；若 $E = k(1,1,1) \oplus L$，则 $L$ 中的非零向量被 $3$-轮换固定，只能是常向量，落在 $k(1,1,1)$ 中，矛盾。故 $0 \to k \to E \to \operatorname{sgn} \to 0$ 不分裂，$E$ 不可分解，其两个合成因子属于同一个块；每个块至少含一个单模，故 $k[S_3]$ 只有一个块。对一般的 $S_n$，特征 $0$ 的 Specht 模在约化模 $p$ 时，其单商结构依赖于整格的选取。虽然在 ${\mathbb{Q}}$ 上左理想 ${\mathbb{Q}}[S_n]\,b_\lambda a_\lambda$ 与定义 3.37 中的 $S^\lambda = {\mathbb{Q}}[S_n]\,a_\lambda b_\lambda$ 同构，但模表示论取 tabloid 置换整模 ${\mathbb{Z}}[S_n]\,a_\lambda$ 中的典范 James 多表整格 $S^\lambda_{\mathbb{Z}} \coloneqq {\mathbb{Z}}[S_n]\,b_\lambda a_\lambda$，再令 $S^\lambda_{{\mathbb{F}}_p} \coloneqq {\mathbb{F}}_p \otimes_{\mathbb{Z}} S^\lambda_{\mathbb{Z}}$ 为其模 $p$ 约化。在 $k = {\mathbb{F}}_3$ 时，前述 $S_3$ 的表示 $E$ 正是 $S^{(2,1)}_{{\mathbb{F}}_3}$，其唯一单商为 $\operatorname{sgn}$；若直接照搬定义 3.37 的顺序取整格 ${\mathbb{Z}}[S_3]\,a_{(2,1)} b_{(2,1)}$ 再约化模 $3$，则所得单商反为平凡模，与 $D^{(3)}$ 重合。称没有部分重复 $p$ 次或以上的分拆 $\lambda$ 为 $p$-正则分拆；此时 James 定理断言 $S^\lambda_{{\mathbb{F}}_p}$ 具有唯一的单商模 $D^\lambda$，且随着 $\lambda$ 取遍全体 $p$-正则分拆，$\{D^\lambda\}$ 构成单 ${\mathbb{F}}_p[S_n]$-模的完全代表系（证明从略）。$p$-正则分拆的个数等于没有部分被 $p$ 整除的分拆个数，即 $p$-正则类的个数，与 Brauer 定理相符；如 $n = 4$、$p = 2$ 时两者都是 $2$：$(4), (3,1)$ 与轮换型 $(1^4), (3,1)$。

为定量追踪特征 $0$ 不可约表示在模 $p$ 约化后的合成因子与投射覆盖的内部结构，引入**$p$-模系统**（$p$-modular system）$(K, R, k)$：其中 $R$ 是完备离散赋值环（第 9、11 章），分式域 $K$ 特征为 $0$ 且含全部 $|G|$ 次单位根，剩余域 $k = R/{\mathfrak{m}}$ 特征为 $p$ 且为 $G$ 的分裂域（例如代数闭域）。记 $G_{p'}$ 为 $G$ 中全体 $p$-正则元构成的集合，固定 $k^\times$ 中阶与 $p$ 互素的单位根群到 $K^\times \subset {\mathbb{C}}^\times$ 的乘法同构提升 $\theta$（Teichmüller 提升）。

> [!NOTE] 定义 3.54（Brauer 特征标、分解矩阵与 Cartan 矩阵）
> 1. 对有限维 $k[G]$-模 $M$ 与 $g \in G_{p'}$，若 $g$ 在 $M$ 上的特征值为 $\bar\zeta_1, \dots, \bar\zeta_d \in k^\times$，定义其 **Brauer 特征标**（Brauer character）为
>
> $$
> \varphi_M(g) \coloneqq \sum_{j=1}^d \theta(\bar\zeta_j) \in {\mathbb{C}} \qquad (g \in G_{p'}).
> $$
>
>     它对短正合列可加，仅依赖于 $M$ 的合成因子；单模 $S_1, \dots, S_\ell$ 的不可约 Brauer 特征标 $\varphi_1, \dots, \varphi_\ell$ 构成 $G_{p'}$ 上类函数空间的基。
> 2. 对每个常不可约 $K[G]$-模 $V_i$（特征标 $\chi_i$，$1 \le i \le r$），取其中 $G$-稳定的自由 $R$-格 $L_i$；约化 $\overline{L}_i \coloneqq L_i/{\mathfrak{m}} L_i$ 中单模 $S_j$ 的合成重数 $d_{ij} \coloneqq [\overline{L}_i : S_j]$ 与格 $L_i$ 的选取无关，并满足 $\chi_i|_{G_{p'}} = \sum_{j=1}^\ell d_{ij}\varphi_j$。$r \times \ell$ 矩阵 $D = (d_{ij})$ 称为**分解矩阵**（decomposition matrix）。
> 3. 记 $P_j$ 为单模 $S_j$ 的**投射覆盖**（projective cover，即 $k[G]$ 的不可分解直和项使 $P_j / J(k[G])P_j \cong S_j$）。$\ell \times \ell$ 矩阵 $C = (c_{jk})$，$c_{jk} \coloneqq [P_j : S_k]$，称为 $k[G]$ 的 **Cartan 矩阵**（Cartan matrix）。

> [!IMPORTANT] 定理 3.55（Brauer 互反律与 $C = D^{\mathsf T} D$）
> 每个投射覆盖 $P_j$ 唯一提升为投射 $R[G]$-模 $\widetilde{P}_j$，其常特征标 $\Phi_j$ 满足 $\Phi_j = \sum_{i=1}^r d_{ij}\chi_i$。从而分解矩阵与 Cartan 矩阵满足
>
> $$
> C = D^{\mathsf T} D.
> $$
>
>   特别地，$C$ 是对称正定整数矩阵（且 $\det C$ 为 $p$ 的方幂），$D$ 按块分解为分块对角阵，使得两个常不可约特征标属于同一块当且仅当它们通过共享模合成因子连通。

**证明要点.** 因 $R$ 完备，幂等元可从 $k[G]$ 提升至 $R[G]$，给出投射提升 $\widetilde{P}_j$。对任意 $R$-格 $L_i$，$\operatorname{Hom}_{R[G]}(\widetilde{P}_j, L_i)$ 自由，其秩既等于 $\dim_K \operatorname{Hom}_{K[G]}(K \otimes_R \widetilde{P}_j, V_i) = \langle \Phi_j, \chi_i \rangle_G$，又等于 $\dim_k \operatorname{Hom}_{k[G]}(P_j, \overline{L}_i) = [\overline{L}_i : S_j] = d_{ij}$，故 $\Phi_j = \sum_i d_{ij}\chi_i$。将等式限制到 $G_{p'}$ 并以不可约 Brauer 特征标展开得
  
$$
\begin{aligned}
      \sum_{k=1}^\ell c_{jk}\varphi_k &= \varphi_{P_j} = \Phi_j|_{G_{p'}} = \sum_{i=1}^r d_{ij}\chi_i|_{G_{p'}} \\
      &= \sum_{k=1}^\ell \Bigl(\sum_{i=1}^r d_{ij} d_{ik}\Bigr)\varphi_k.
    \end{aligned}
$$

  由 $\{\varphi_k\}$ 线性无关即得 $c_{jk} = \sum_i d_{ij} d_{ik}$，即 $C = D^{\mathsf T} D$。 $\blacksquare$

以 $S_3$ 为例（顺序取 $\mathbf{1}, \operatorname{sgn}, \chi^{(2,1)}$）：当 $p = 2$ 时单模为 $\mathbf{1}, D$（例 3.52），有

$$
D = \begin{pmatrix} 1 & 0 \\ 1 & 0 \\ 0 & 1 \end{pmatrix}, \qquad
  C = D^{\mathsf T} D = \begin{pmatrix} 2 & 0 \\ 0 & 1 \end{pmatrix},
$$

分块对角结构恰对应 $k[S_3] \cong k[y]/(y^2) \times M_2(k)$ 的两个块。当 $p = 3$ 时单模为 $\mathbf{1}, \operatorname{sgn}$，二维表示约化后合成因子为 $\mathbf{1}$ 与 $\operatorname{sgn}$，故

$$
D = \begin{pmatrix} 1 & 0 \\ 0 & 1 \\ 1 & 1 \end{pmatrix}, \qquad
  C = D^{\mathsf T} D = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix},
$$

$\det C = 3$，$k[S_3]$ 仅有一个块。

> [!WARNING] 模表示中的三个误区
> (a) **不可分解不等于不可约**：${\mathbb{F}}_p[{\mathbb{Z}}/p]$ 本身不可分解，却有 $p$ 个合成因子。(b) **特征标不再决定表示**：$J_2(1)$ 与 $k \oplus k$ 的特征标都恒等于 $2$；$V^{\oplus p}$ 的特征标恒为零；所以模表示论改用定义在 $p$-正则元上的 Brauer 特征标，而它也只能确定合成因子，不能确定模本身。(c) **单模个数不等于共轭类个数**：${\mathbb{Z}}/p$ 在特征 $p$ 下只有一个单模，却有 $p$ 个共轭类。失效的障碍是扩张类：非分裂正合列 $0 \to k \to J_2(1) \to k \to 0$ 是 $\operatorname{Ext}^1_{k[G]}(k, k) \cong H^1(G, k) = \operatorname{Hom}(G, k)$ 中的非零元（第 6.1 节）；$\operatorname{char} k \nmid |G|$ 时 $k[G]$-模的高阶 $\operatorname{Ext}$ 全部为零，这正是 Maschke 定理的上同调形式。

## 3.4 形式化与符号计算

### 3.4.1 由置换特征标自动生成特征标表

——

#### Python / SymPy：Young 规则生成特征标表、钩长公式与 Jordan 块

下面的脚本实现第 3.3 节的递归算法：对每个分拆 $\lambda$（按字典序从大到小），由诱导特征标公式把 $\chi_{U^\lambda}(g)$ 计算为 $g$ 固定的 tabloid 个数，再按命题 3.42 用内积 $\langle u, \chi \rangle = \sum_\mu u(\mu)\chi(\mu)/z_\mu$ 扣除已求出的 $\chi^\mu$（$\mu > \lambda$）的分量；余项应满足推论 3.12(c) 的判据 $\langle u, u \rangle = 1$、$u(1) > 0$，脚本以 `assert` 检查。随后验证 $S_4$ 的行、列正交关系，对 $n = 4, 5, 6$ 比较维数、钩长公式与标准 Young 表的递归计数，最后在 ${\mathbb{F}}_5$ 上计算 $(g - 1)^j$ 的秩，检验 ${\mathbb{F}}_5[{\mathbb{Z}}/5]$ 的正则表示是单个 Jordan 块。

```python
from itertools import combinations
from math import factorial, prod
from sympy import Matrix, Rational, GF
from sympy.polys.matrices import DomainMatrix
from sympy.utilities.iterables import partitions
def parts(n):  # n 的全部分拆，按字典序从大到小
    return sorted((tuple(sorted((k for k, m in p.items() for _ in range(m)), reverse=True))
                   for p in partitions(n)), reverse=True)
def rep(mu):  # 轮换型为 mu 的代表元，记为像的元组
    g, s = [], 0
    for m in mu:
        g, s = g + [s + (i + 1) % m for i in range(m)], s + m
    return tuple(g)
def tabloids(lam, rest):  # 形状 lam 的 tabloid：各行的无序集合
    if not lam:
        yield ()
        return
    for row in combinations(sorted(rest), lam[0]):
        for t in tabloids(lam[1:], rest - set(row)):
            yield (frozenset(row),) + t
def char_table(n):
    cls = parts(n)[::-1]
    z = [prod(m ** mu.count(m) * factorial(mu.count(m)) for m in set(mu)) for mu in cls]
    ip = lambda a, b: sum(Rational(x * y, w) for x, y, w in zip(a, b, z))
    table = {}
    for lam in parts(n):  # 置换特征标 = 固定 tabloid 数，再扣除字典序更大的成分
        u = [sum(all(frozenset(rep(mu)[i] for i in r) == r for r in t)
                 for t in tabloids(lam, set(range(n)))) for mu in cls]
        for chi in list(table.values()):
            c = ip(u, chi)
            u = [x - c * y for x, y in zip(u, chi)]
        assert ip(u, u) == 1 and u[0] > 0
        table[lam] = u
    return cls, z, table, ip
def hook(lam):
    conj = [sum(1 for r in lam if r > j) for j in range(lam[0])]
    return factorial(sum(lam)) // prod(lam[i] - j + conj[j] - i - 1
                                       for i in range(len(lam)) for j in range(lam[i]))
def syt(lam):  # 标准 Young 表计数：删去最大数所在的角格后递归
    if sum(lam) == 0:
        return 1
    return sum(syt(tuple(x - (j == i) for j, x in enumerate(lam))) for i in range(len(lam))
               if lam[i] > (lam[i + 1] if i + 1 < len(lam) else 0))
cls, z, T, ip = char_table(4)
print("S4 classes:", cls, "centralizers:", z)
for lam, chi in T.items():
    print(" ", lam, chi)
rows = list(T.values())
print("rows orthonormal:", all(ip(a, b) == (1 if a is b else 0) for a in rows for b in rows))
print("columns orthogonal:", all(sum(r[i] * r[j] for r in rows) == (z[i] if i == j else 0)
                                 for i in range(5) for j in range(5)))
for n in (4, 5, 6):
    cls, z, T, ip = char_table(n)
    dims = [chi[0] for chi in T.values()]
    print("n =", n, "dims", dims, "sum of squares = n!:", sum(d * d for d in dims) == factorial(n),
          "dim = hook = SYT:", all(chi[0] == hook(l) == syt(l) for l, chi in T.items()))
p = 5
P = Matrix(p, p, lambda i, j: 1 if i == (j + 1) % p else 0)
N = DomainMatrix.from_Matrix(P - Matrix.eye(p)).convert_to(GF(p))
print("ranks of (g-1)^j over F5:", [(N ** j).rank() for j in range(1, p + 1)])
```

  **运行结果**：$S_4$ 的列按轮换型依次为 $(1,1,1,1)$、$(2,1,1)$、$(2,2)$、$(3,1)$、$(4)$，中心化子阶 $[24, 4, 8, 3, 4]$；生成的五行特征标为 $(4)\colon[1,1,1,1,1]$，$(3,1)\colon[3,1,-1,0,-1]$，$(2,2)\colon[2,0,2,-1,0]$，$(2,1,1)\colon[3,-1,-1,0,1]$，$(1,1,1,1)\colon[1,-1,1,1,-1]$，与例 3.18 的表逐项一致；`rows orthonormal` 与 `columns orthogonal` 均为 `True`，且每一步的 `assert` 都通过。维数列表为：$n = 4$ 时 $[1, 3, 2, 3, 1]$，$n = 5$ 时 $[1, 4, 5, 6, 5, 4, 1]$，$n = 6$ 时 $[1, 5, 9, 10, 5, 16, 10, 5, 9, 5, 1]$；三种情形的平方和都等于 $n!$，维数、钩长公式与标准 Young 表计数三者全部相等（均输出 `True`）。最后一行输出 $(g - 1)^j$（$j = 1, \dots, 5$）在 ${\mathbb{F}}_5$ 上的秩为 $[4, 3, 2, 1, 0]$：每次乘方秩恰减 $1$，说明 $g$ 在 ${\mathbb{F}}_5[{\mathbb{Z}}/5]$ 上作用为单个 Jordan 块 $J_5(1)$，与例 3.49 一致。

——

### 3.4.2 Lean 4 中的表示与群代数

——

#### Lean 4：Representation、MonoidAlgebra 与 $S_3$ 特征标表的核验

Mathlib 把 $k$ 上的表示定义为幺半群同态 `Representation k G V`，即 $G \to \operatorname{End}_k(V)$；群代数为 `MonoidAlgebra k G`，其中 `MonoidAlgebra.of k G` 是幺半群同态 $G \to k[G]$。第一个陈述说 $\rho(g)\rho(g^{-1}) = 1$：先用 `map_mul` 把左边合并为 $\rho(gg^{-1})$，再由 `simp` 化简 $gg^{-1} = 1$ 与 $\rho(1) = 1$。第二个陈述说 $k[G]$ 中基元素的乘法就是群乘法，它是 `map_mul` 的反向。第三部分只用核心语言：把 $S_3$ 的特征标表写成整数列表，按类长加权计算行的 Gram 矩阵（第一正交关系乘以 $|G| = 6$）与各列的平方和（第二正交关系给出中心化子阶 $6, 2, 3$），由 `decide` 让内核逐项计算等式两边。

```lean
import Mathlib
namespace RepDemo
variable {k G V : Type} [Field k] [Group G] [AddCommGroup V] [Module k V]
-- 表示是幺半群同态 G 到 End(V)：rho(g) 与 rho(g 的逆) 互为逆元
theorem rep_mul_inv (rho : Representation k G V) (g : G) :
    rho g * rho (Inv.inv g) = 1 := by
  rw [<- map_mul rho g (Inv.inv g)]
  simp
-- 群代数 k[G] 中基元素的乘法就是群乘法
theorem of_mul_of (g h : G) :
    MonoidAlgebra.of k G g * MonoidAlgebra.of k G h =
      MonoidAlgebra.of k G (g * h) :=
  (map_mul (MonoidAlgebra.of k G) g h).symm
end RepDemo
namespace S3Table
-- 列依次为 e、对换、3-轮换，类长 1, 3, 2
def classSize : List Int := [1, 3, 2]
def chi : List (List Int) := [[1, 1, 1], [1, -1, 1], [2, 0, -1]]
-- 按类长加权的和，等于群阶 6 乘以内积
def pair (a b : List Int) : Int :=
  ((List.zip classSize (List.zip a b)).map
    (fun t => t.1 * t.2.1 * t.2.2)).foldr (fun x y => x + y) 0
-- 第一正交关系：Gram 矩阵是 6 倍单位阵
theorem rows_orth : chi.map (fun a => chi.map (fun b => pair a b)) =
    [[6, 0, 0], [0, 6, 0], [0, 0, 6]] := by decide
-- 第二正交关系：各列平方和为中心化子的阶
theorem cols_orth : [0, 1, 2].map (fun j =>
    (chi.map (fun r => r.getD j 0 * r.getD j 0)).foldr
      (fun x y => x + y) 0) = [6, 2, 3] := by decide
end S3Table
```

——

> [!NOTE] 分类账本与跨章联系：有限群表示
> - **完全不变量与群论应用**：$k$ 代数闭且 $\operatorname{char} k \nmid |G|$ 时，有限维表示由各不可约表示的重数向量 $(m_i)_i$ 完全分类；$k = {\mathbb{C}}$ 时 $m_i = \langle \chi_V, \chi_i \rangle$，特征标是完全不变量；不可约表示个数等于共轭类个数，$k[G] \cong \prod_i M_{d_i}(k)$，$\sum_i d_i^2 = |G|$，$d_i \mid |G|$。结合代数整数性质，第二正交关系导出 Burnside $p^a q^b$ 定理。特征标表本身不决定群（$D_4$ 与 $Q_8$），加上幂映射后可区分二者。
> - **诱导、限制与射影表示**：诱导与余诱导是限制函子的左、右 Kan 扩张，Frobenius 互反律即伴随关系（卷一第 8 章）；限制到正规子群的分解由 Clifford 理论刻画，其延拓障碍由射影表示与 Schur 乘子 $H^2(G, {\mathbb{C}}^\times)$ 度量（衔接第 6.1 节）。非代数闭域还需记录可除代数 $\operatorname{End}_G(V_i)$ 及其 Brauer 类（第 4.2 节）。
> - **对称群**：不可约表示 $\leftrightarrow$ $n$ 的分拆，维数由钩长公式给出，特征标由 Frobenius 公式给出，全部定义在 ${\mathbb{Q}}$ 上；Schur 多项式满足 Jacobi–Trudi 行列式公式，其乘积与张量/诱导重数由 Littlewood–Richardson 规则给出。经 Schur–Weyl 对偶，$\mathrm{GL}_N$ 在 $V^{\otimes n}$ 中的不可约成分 $\leftrightarrow$ 行数不超过 $N$ 的分拆（第 14 章最高权理论，第 15.3 节量子化版本）。
> - **模表示**：$k$ 代数闭、$\operatorname{char} k = p \mid |G|$ 时单模个数等于 $p$-正则类个数；Brauer 特征标、分解矩阵 $D$ 与 Cartan 矩阵 $C = D^{\mathsf T} D$ 通过 Brauer 互反律联系特征 $0$ 与特征 $p$ 表示，并刻画块分解。非分裂扩张由 $\operatorname{Ext}^1_{k[G]}(U, V)$ 的非零类刻画；只看 $\operatorname{Ext}^1_{k[G]}(k, k) = H^1(G, k)$ 并不足够，例如特征 $3$ 时 $S_3$ 的这个群为零，但上面的标准表示仍不分裂（第 6.1 节）。

## 本章习题

1. **3.1** **[基础]**  设 $D_5 = \langle r, s \mid r^5 = s^2 = 1,\ srs^{-1} = r^{-1} \rangle$ 为 $10$ 阶二面体群，$\zeta = e^{2\pi i/5}$。(a) 求 $D_5$ 的共轭类及其长度。(b) 证明 $\rho_j\colon r \mapsto \operatorname{diag}(\zeta^j, \zeta^{-j})$，$s \mapsto \left(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\right)$（$j = 1, 2$）是两个互不同构的二维不可约表示，并连同两个一维表示写出 $D_5$ 的特征标表。(c) 验证第二正交关系。
2. **3.2** **[基础]**  $S_4$ 作用于 $\{1, 2, 3, 4\}$ 的 $6$ 个二元子集，也作用于 $3$ 个完美匹配 $\{\{1,2\},\{3,4\}\}$、$\{\{1,3\},\{2,4\}\}$、$\{\{1,4\},\{2,3\}\}$。求这两个置换表示的特征标，并利用例 3.18 的特征标表与第一正交关系把它们分解为不可约表示的直和；说明第二个表示正是经满同态 $S_4 \to S_3$ 拉回的 $S_3$ 的自然置换表示。
3. **3.3** **[进阶]**  (a) 设 $A \le G$ 是交换子群。用 Frobenius 互反律证明：$G$ 的每个不可约复表示的维数不超过 $[G : A]$。(b) 设 $D_n$（$n \ge 3$）为 $2n$ 阶二面体群。求其换位子群与一维表示的个数，并结合 (a) 与平方和公式，分别对 $n$ 为奇数与偶数确定二维不可约表示的个数。
4. **3.4** **[进阶]**  (a) 由命题 3.42 证明 $S^{(n-1,1)}$ 同构于标准表示 $\{x \in {\mathbb{Q}}^n : \sum_i x_i = 0\}$，并且 $\chi^{(n-1,1)}(\sigma) = \operatorname{fix}(\sigma) - 1$，其中 $\operatorname{fix}(\sigma)$ 为 $\sigma$ 的不动点个数。(b) 利用 Burnside 引理（$S_n$ 在 $\{1, \dots, n\}^2$ 上的轨道个数）直接验证 $\langle \chi^{(n-1,1)}, \chi^{(n-1,1)} \rangle = 1$（$n \ge 2$）。(c) 用钩长公式求 $\dim S^{(n-2,2)}$ 与 $\dim S^{(n-2,1,1)}$（$n \ge 4$），并与第 3.4 节中 $n = 5$ 的维数列表比对。
5. **3.5** **[挑战]**  （**Frobenius–Schur 指标**）设 $V$ 是有限群 $G$ 的不可约复表示，$\chi = \chi_V$，$\nu(\chi) = \frac{1}{|G|}\sum_{g \in G}\chi(g^2)$。(a) 证明 $\chi_{\operatorname{Sym}^2 V}(g) = \frac{1}{2}(\chi(g)^2 + \chi(g^2))$，$\chi_{\bigwedge^2 V}(g) = \frac{1}{2}(\chi(g)^2 - \chi(g^2))$。(b) 证明 $\nu(\chi) = \dim(\operatorname{Sym}^2 V)^G - \dim(\bigwedge^2 V)^G$；再由 $(V \otimes V)^G \cong \operatorname{Hom}_G(V^*, V)$ 推出 $\nu(\chi) \in \{1, 0, -1\}$，且 $\nu(\chi) \ne 0$ 当且仅当 $\chi$ 取实值。(c) 说明 $\nu(\chi) = 1$（相应地 $-1$）当且仅当 $V$ 上存在非零的 $G$-不变对称（相应地交错）双线性型。(d) 证明：若 $V$ 可由实矩阵实现，则 $\nu(\chi) = 1$；由例 3.19 的计算推出 $Q_8$ 的二维不可约表示不能由实矩阵实现。
6. **3.6** **[编程]**  在第 3.4 节脚本的基础上编写程序：(a) 输出 $S_5$ 的完整特征标表，并验证两种正交关系；(b) 对 $1 \le n \le 8$，用钩长公式计算 $\sum_{\lambda \vdash n} f^\lambda$，并与 $S_n$ 中满足 $\sigma^2 = 1$ 的元素个数比较（这一等式可由习题 3.5 推出：类函数 $g \mapsto |\{x \in G : x^2 = g\}|$ 按不可约特征标展开的系数恰为 $\nu(\chi)$，在 $g = 1$ 处取值，再用 $S_n$ 的不可约表示均可由有理矩阵实现）；(c) 计算 $S_4$ 中 $\chi^{(3,1)}\chi^{(3,1)}$ 的不可约分解。
