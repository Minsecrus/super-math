# 第 2 章 有限群、自由群与组合/几何群论

> [!TIP] 计数、分解与几何：群论的三个层次
> 群论在本章要回答三类问题。第一类是*计数*：群 $G$ 作用于集合 $X$ 时，轨道长度整除 $|G|$；$p$-群作用时，不动点个数与 $|X|$ 模 $p$ 同余，由此仅凭 $|G|$ 的素因子分解就能迫使某些子群存在、彼此共轭并且个数受到约束，这就是 Sylow 理论。第二类是*分解*：有限群可以沿合成列拆成单群因子，Jordan–Hölder 定理保证因子与拆法无关；但由这些因子重新组合成群的方式并不唯一，它由群扩张描述；当正规子群交换时，给定作用下的扩张由第 6.1 节的 $H^2$ 分类。第三类是*无限群的表示与比较*：自由群与展示 $\langle S \mid R\rangle$ 用生成元与关系写出群，而几何群论把有限生成群看作度量空间（Cayley 图），在拟等距意义下研究它。
>
>   三大试水宇宙中处处可见这些结构。算术方面，$\mathrm{SL}_2({\mathbb{Z}})$ 以整系数线性替换作用于二元二次型 $ax^2 + bxy + cy^2$；对负的基本判别式 $D$，判别式为 $D$ 的本原正定型只有有限多个轨道，个数等于 ${\mathbb{Q}}(\sqrt D)$ 的类数（卷六·第 1 章）。$\mathrm{SL}_2({\mathbb{Z}})$ 本身既含秩 $2$ 的自由子群，又分解为自由融积 ${\mathbb{Z}}/4 *_{{\mathbb{Z}}/2} {\mathbb{Z}}/6$。几何方面，$S_n$ 置换 $k[x_1, \dots, x_n]$ 的变量，单项式的轨道和构成对称多项式的基，所以 $d$ 次对称多项式空间的维数等于 $d$ 次单项式的轨道数；多项式的 Galois 群是 $S_n$ 的子群（第 7 章）。非交换线性方面，$\mathrm{GL}_n(k)$ 在 $M_n(k)$ 上的共轭作用的轨道就是相似类（由有理标准型分类，见第 1.1 节与第 5.1 节）；当 $k = {\mathbb{F}}_q$（$q = p^f$）时，对角元为 $1$ 的上三角矩阵群 $U_n$ 是 $\mathrm{GL}_n({\mathbb{F}}_q)$ 的一个 Sylow $p$-子群，上三角群 $B_n = U_n \rtimes T_n$ 是可解群与半直积的原型。

## 2.1 群作用与 Sylow 理论

### 2.1.1 群作用、轨道–稳定子定理与 Burnside 引理

> [!NOTE] 定义 2.1（群作用）
> 群 $G$ 在集合 $X$ 上的（左）**作用**（group action）是映射 $G \times X \to X$，$(g, x) \mapsto gx$，满足 $1x = x$ 与 $(gh)x = g(hx)$；等价地，它是群同态 $\rho \colon G \to \operatorname{Sym}(X)$。$Gx = \{gx \mid g \in G\}$ 称为 $x$ 的**轨道**（orbit），$\operatorname{Stab}(x) = \{g \in G \mid gx = x\}$ 称为 $x$ 的**稳定子**（stabilizer），$X^g = \{x \in X \mid gx = x\}$ 为 $g$ 的不动点集，轨道全体记作 $G\backslash X$。只有一个轨道时称作用**传递**（transitive）；$\operatorname{ker}\rho = \bigcap_{x}\operatorname{Stab}(x)$ 平凡时称作用**忠实**（faithful）。

基本例子：$G$ 以左乘忠实地作用于自身，由此得到 Cayley 定理 $G \hookrightarrow \operatorname{Sym}(G)$；$G$ 以左乘作用于左陪集集合 $G/H$；$G$ 以共轭 $x \mapsto gxg^{-1}$ 作用于自身，轨道为**共轭类**（conjugacy class），$x$ 的稳定子为中心化子 $C_G(x)$；$G$ 以共轭作用于子群集合，$H$ 的稳定子为正规化子 $N_G(H)$，因此 $H$ 的共轭子群个数为 $[G : N_G(H)]$。

> [!IMPORTANT] 定理 2.2（轨道–稳定子定理）
> 设 $G$ 作用于 $X$，$x \in X$。则 $\operatorname{Stab}(gx) = g\,\operatorname{Stab}(x)\,g^{-1}$，且 $g\operatorname{Stab}(x) \mapsto gx$ 是 $G$-集同构 $G/\operatorname{Stab}(x) \xrightarrow{\sim} Gx$。特别地，$G$ 有限时 $|Gx| = [G : \operatorname{Stab}(x)]$ 整除 $|G|$；每个传递 $G$-集都同构于某个 $G/H$。

**证明.** 若 $h \in \operatorname{Stab}(x)$，则 $(ghg^{-1})(gx) = gx$，故 $g\operatorname{Stab}(x)g^{-1} \subseteq \operatorname{Stab}(gx)$；对点 $gx$ 与元素 $g^{-1}$ 用同一论证得反向包含。映射 $g\operatorname{Stab}(x) \mapsto gx$ 良定义且单：$gx = g'x \iff g^{-1}g' \in \operatorname{Stab}(x) \iff g\operatorname{Stab}(x) = g'\operatorname{Stab}(x)$。它的像是 $Gx$，并且与 $G$ 的左作用交换。 $\blacksquare$

> [!IMPORTANT] 引理 2.3（Burnside 引理）
> 有限群 $G$ 作用于有限集 $X$ 时，轨道个数等于不动点个数的平均值：
>
> $$
> |G\backslash X| = \frac{1}{|G|}\sum_{g \in G} |X^g| .
> $$

**证明.** 对集合 $\{(g, x) \in G \times X \mid gx = x\}$ 双重计数。按 $g$ 求和得 $\sum_g |X^g|$；按 $x$ 求和得 $\sum_x |\operatorname{Stab}(x)| = \sum_x |G|/|Gx|$。一个轨道 $O$ 中的 $|O|$ 个点各贡献 $|G|/|O|$，合计 $|G|$，所以后一和式等于 $|G| \cdot |G\backslash X|$。 $\blacksquare$

#### 例 2.4（项链计数）

  用 $3$ 种颜色给正六边形的 $6$ 个顶点着色，在旋转与翻转（二面体群 $D_6$，阶 $12$）下等价者视为相同。元素 $g$ 固定的着色数为 $3^{c(g)}$，$c(g)$ 为 $g$ 作为顶点置换的轮换个数（含不动点）。六个旋转的 $c$ 依次为 $6, 1, 2, 3, 2, 1$；过一对对顶点的三条对称轴给出 $c = 4$，过一对对边中点的三条给出 $c = 3$。于是不同项链个数为
  
$$
\tfrac{1}{12}\bigl(3^6 + 2\cdot 3 + 2\cdot 3^2 + 3^3 + 3 \cdot 3^4 + 3\cdot 3^3\bigr) = \tfrac{1104}{12} = 92 .
$$

  把 $3^{c(g)}$ 换成按轮换型记录的单项式，便得到 Pólya 计数中的循环指标（见卷九·第 1 章）。

### 2.1.2 类方程、$p$-群与 Cauchy 定理

> [!IMPORTANT] 命题 2.5（类方程）
> 设 $G$ 有限，$y_1, \dots, y_r$ 是元素个数大于 $1$ 的共轭类的代表元，则
>
> $$
> |G| = |Z(G)| + \sum_{i=1}^{r}\, [G : C_G(y_i)], \tag{2.1}
> $$
>
>   其中每个 $[G : C_G(y_i)]$ 大于 $1$ 且整除 $|G|$。

**证明.** 共轭类划分 $G$；单元素共轭类恰由中心元素组成，其余类的大小由定理 2.2 等于 $[G : C_G(y_i)]$。 $\blacksquare$

> [!IMPORTANT] 引理 2.6（$p$-群作用的不动点同余）
> 设 $p$-群 $H$（$|H| = p^a$）作用于有限集 $X$，$X^H$ 为公共不动点集，则 $|X| \equiv |X^H| \pmod p$。

**证明.** 由定理 2.2，每个轨道的长度整除 $p^a$，因而或为 $1$ 或被 $p$ 整除；长度为 $1$ 的轨道恰由 $X^H$ 的点组成。 $\blacksquare$

> [!IMPORTANT] 定理 2.7（$p$-群的中心）
> 非平凡有限 $p$-群 $P$ 的中心非平凡。因此阶为 $p^2$ 的群都是交换群，从而同构于 ${\mathbb{Z}}/p^2$ 或 $({\mathbb{Z}}/p)^2$。

**证明.** 令 $P$ 以共轭作用于自身，不动点集为 $Z(P)$，由引理 2.6 得 $|Z(P)| \equiv |P| \equiv 0 \pmod p$；又 $1 \in Z(P)$，故 $|Z(P)| \ge p$。设 $|P| = p^2$ 而 $P$ 不交换，则 $|Z(P)| = p$，$P/Z(P)$ 为 $p$ 阶循环群。取 $a$ 使其像生成 $P/Z(P)$，则每个元素形如 $a^i z$（$z \in Z(P)$），任意两个这样的元素可交换，矛盾。 $\blacksquare$

> [!IMPORTANT] 定理 2.8（Cauchy）
> 若素数 $p$ 整除有限群 $G$ 的阶，则 $G$ 含 $p$ 阶元。

**证明.** 令 $X = \{(x_1, \dots, x_p) \in G^p \mid x_1 x_2 \cdots x_p = 1\}$。前 $p - 1$ 个分量可任取，最后一个随之唯一确定，故 $|X| = |G|^{p-1} \equiv 0 \pmod p$。${\mathbb{Z}}/p$ 以循环移位作用于 $X$：若 $x_1\cdots x_p = 1$，则 $x_2\cdots x_p x_1 = x_1^{-1}(x_1\cdots x_p)x_1 = 1$。不动点恰为满足 $x^p = 1$ 的对角元 $(x, \dots, x)$。由引理 2.6，不动点个数被 $p$ 整除；它至少含 $(1, \dots, 1)$，故至少有 $p$ 个，于是存在 $x \ne 1$ 使 $x^p = 1$。 $\blacksquare$

### 2.1.3 Sylow 定理

> [!NOTE] 定义 2.9（Sylow 子群）
> 设 $|G| = p^r m$，$p$ 为素数且 $p \nmid m$。阶为 $p^r$ 的子群称为 $G$ 的 **Sylow $p$-子群**（Sylow $p$-subgroup），其全体记作 $\operatorname{Syl}_p(G)$，个数记作 $n_p$。

> [!IMPORTANT] 定理 2.10（Sylow 定理）
> 设 $|G| = p^r m$，$p \nmid m$。
>
> 1. （存在）$\operatorname{Syl}_p(G) \ne \varnothing$。
> 2. （包含与共轭）$G$ 的每个 $p$-子群都含于某个 Sylow $p$-子群；任两个 Sylow $p$-子群在 $G$ 中共轭。
> 3. （计数）对 $P \in \operatorname{Syl}_p(G)$ 有 $n_p = [G : N_G(P)]$，从而 $n_p \mid m$；并且 $n_p \equiv 1 \pmod p$。

**证明.** **(1)** 令 $\mathcal{X}$ 为 $G$ 的全部 $p^r$ 元子集，$G$ 以左乘作用于 $\mathcal{X}$。先说明 $p \nmid |\mathcal{X}|$：
  
$$
|\mathcal{X}| = \binom{p^r m}{p^r} = m \prod_{i=1}^{p^r - 1}\frac{p^r m - i}{p^r - i},
$$

  而当 $0 < i < p^r$ 时，$p^r m - i$ 与 $p^r - i$ 中 $p$ 的最高方幂都等于 $i$ 中 $p$ 的最高方幂，故右端的 $p$-进赋值为 $0$。于是存在轨道 $\mathcal{O}$ 使 $p \nmid |\mathcal{O}|$。取 $A \in \mathcal{O}$，$H = \operatorname{Stab}(A)$，则 $[G : H] = |\mathcal{O}|$ 与 $p$ 互素，故 $p^r \mid |H|$。另一方面，任取 $a \in A$，$h \mapsto ha$ 是 $H \to A$ 的单射，故 $|H| \le p^r$。所以 $|H| = p^r$。

  **(2)(3)** 先证：若 $P \in \operatorname{Syl}_p(G)$，$Q$ 为 $p$-子群且 $Q \subseteq N_G(P)$，则 $Q \subseteq P$。事实上 $P \trianglelefteq N_G(P)$ 使 $QP$ 成为子群，$|QP| = |Q||P|/|Q\cap P|$ 是 $p$ 的方幂且不小于 $|P|$；由 $p^r$ 是 $|G|$ 中 $p$ 的最高方幂得 $QP = P$，即 $Q \subseteq P$。

  固定 $P \in \operatorname{Syl}_p(G)$，令 $\Sigma = \{gPg^{-1} \mid g \in G\}$。$P$ 以共轭作用于 $\Sigma$：若 $P$ 固定 $P' \in \Sigma$，则 $P \subseteq N_G(P')$，由上段 $P \subseteq P'$，比较阶得 $P = P'$；所以 $P$-不动点只有 $P$ 自身，引理 2.6 给出 $|\Sigma| \equiv 1 \pmod p$。设 $Q$ 是任一 $p$-子群，令 $Q$ 以共轭作用于 $\Sigma$。因为 $p \nmid |\Sigma|$，引理 2.6 给出某个不动点 $P' \in \Sigma$，即 $Q \subseteq N_G(P')$，于是 $Q \subseteq P'$，这就是包含性。若 $Q$ 本身是 Sylow 子群，比较阶得 $Q = P' \in \Sigma$，故全部 Sylow $p$-子群构成单个共轭类，$n_p = |\Sigma| \equiv 1 \pmod p$。最后由轨道–稳定子定理 $n_p = [G : N_G(P)]$，而 $P \subseteq N_G(P)$ 给出 $n_p \mid [G : P] = m$。 $\blacksquare$

由 (2)，Sylow $p$-子群正规当且仅当 $n_p = 1$。结合定理 2.7（对 $p$-群的中心取 $p$ 阶元并对商归纳），阶为 $p^r$ 的群对每个 $k \le r$ 都有 $p^k$ 阶正规子群，因此 $G$ 对每个整除 $|G|$ 的素数幂 $p^k$ 都有 $p^k$ 阶子群。

#### 例 2.11（$\mathrm{GL}_n({\mathbb{F}}_q)$ 的 Sylow 子群）

  设 $q = p^f$。$\mathrm{GL}_n({\mathbb{F}}_q)$ 中矩阵的列构成 ${\mathbb{F}}_q^n$ 的基，逐列计数得
  
$$
|\mathrm{GL}_n({\mathbb{F}}_q)| = \prod_{i=0}^{n-1}(q^n - q^i) = q^{n(n-1)/2}\prod_{j=1}^{n}(q^j - 1),
$$

  其中 $p$ 的最高方幂为 $q^{n(n-1)/2}$。对角元全为 $1$ 的上三角矩阵群 $U_n$ 恰有 $q^{n(n-1)/2}$ 个元素，故 $U_n \in \operatorname{Syl}_p(\mathrm{GL}_n({\mathbb{F}}_q))$。$U_n$ 是保持标准完全旗 $0 \subset \langle e_1\rangle \subset \langle e_1, e_2\rangle \subset \cdots \subset {\mathbb{F}}_q^n$ 的每一层、并在各相邻商上作用为恒等的元素全体；它的正规化子是上三角群 $B_n$，所以 Sylow $p$-子群与完全旗一一对应。$n = 2$ 时 $n_p = [\mathrm{GL}_2 : B_2] = q + 1$（${\mathbb{F}}_q^2$ 中直线的条数），确有 $q + 1 \equiv 1 \pmod p$。

> [!WARNING] Lagrange 定理的逆命题不成立
> Sylow 理论只保证素数幂阶子群的存在。$A_4$ 的阶为 $12$，却没有 $6$ 阶子群：指数 $2$ 的子群 $H$ 正规，且对 $3$ 阶元 $g$，$gH$ 在 $2$ 阶群 $A_4/H$ 中的阶整除 $\gcd(3, 2) = 1$，故 $H$ 含全部 $8$ 个 $3$ 阶元，超出 $6$。对可解群，Hall 定理（陈述，证明从略）保证：若 $|G| = ab$ 且 $\gcd(a, b) = 1$，则存在 $a$ 阶子群；$12 = 6 \cdot 2$ 不是互素分解，所以 $A_4$ 与之并不矛盾。有限幂零群则对 $|G|$ 的每个因子都有相应阶的子群（由定理 2.27 化为 $p$-群情形）。

### 2.1.4 低阶群的非单性与 $A_5$ 的单性

群 $G \ne 1$ 称为**单群**（simple group），若它的正规子群只有 $1$ 与 $G$。由于 $n_p = 1$ 当且仅当唯一的 Sylow $p$-子群正规，判定非单性的常用手段是证明某个 $n_p = 1$，常与元素计数结合使用。

> [!IMPORTANT] 命题 2.12（若干阶的群不单）
> 设 $p < q$ 为素数。阶为 $pq$、$12$、$30$、$56$ 的群都不是单群。若进一步 $p \nmid q - 1$，则 $pq$ 阶群是循环群。

**证明.** **阶 $pq$。**$n_q \mid p$ 且 $n_q \equiv 1 \pmod q$，而 $p < q$，故 $n_q = 1$，Sylow $q$-子群正规。若 $p \nmid q - 1$，则 $n_p \mid q$ 与 $n_p \equiv 1 \pmod p$ 迫使 $n_p = 1$；两个正规 Sylow 子群 $P, Q$ 的交平凡，换位子 $[x, y] \in P \cap Q = 1$，所以 $G \cong {\mathbb{Z}}/p \times {\mathbb{Z}}/q \cong {\mathbb{Z}}/pq$。

  **阶 $12$。**$n_3 \in \{1, 4\}$。若 $n_3 = 4$，四个 $3$ 阶子群两两交于 $1$，给出 $8$ 个 $3$ 阶元；余下 $4$ 个元素恰好组成一个 $4$ 阶 Sylow $2$-子群，故 $n_2 = 1$。

  **阶 $30$。**$n_3 \in \{1, 10\}$，$n_5 \in \{1, 6\}$。若二者都大于 $1$，则有 $20$ 个 $3$ 阶元与 $24$ 个 $5$ 阶元，总数超过 $30$。

  **阶 $56$。**$n_7 \in \{1, 8\}$。若 $n_7 = 8$，则有 $48$ 个 $7$ 阶元，余下 $8$ 个元素恰组成唯一的 Sylow $2$-子群。 $\blacksquare$

> [!IMPORTANT] 定理 2.13（$A_5$ 是单群）
> 交错群 $A_5$（阶 $60$）是单群。

**证明.** $S_5$ 中两个置换共轭当且仅当轮换型相同。$A_5$ 的元素按轮换型分为：单位元（$1$ 个）、$(ab)(cd)$ 型（$15$ 个）、$3$-轮换（$20$ 个）、$5$-轮换（$24$ 个）。在 $A_5$ 内，$(12)(34)$ 的中心化子是 $\{1, (12)(34), (13)(24), (14)(23)\}$；$(123)$ 在 $S_5$ 中的中心化子为 $\langle(123)\rangle \times \langle(45)\rangle$，其中的偶置换只有 $\langle (123)\rangle$；$(12345)$ 的中心化子为 $\langle(12345)\rangle$。由轨道–稳定子定理，$A_5$ 的共轭类大小为 $1, 15, 20, 12, 12$（$24$ 个 $5$-轮换分裂为两类）。正规子群 $N$ 是含 $\{1\}$ 的若干共轭类之并，且 $|N|$ 整除 $60$。含 $1$ 的可能子和为 $13, 16, 21, 25, 28, 33, 36, 40, 45, 48$ 与 $1, 60$，前十个都不整除 $60$，所以 $N = 1$ 或 $N = A_5$。 $\blacksquare$

> **注 2.14**：
  更一般地，$n \ge 5$ 时 $A_n$ 是单群（习题 2.5），因此 $S_n$ 的正规子群只有 $1, A_n, S_n$。$A_5$ 是阶最小的非交换单群：对 $60$ 以下的各阶，可用命题 2.12 式的 Sylow 计数、向 Sylow 子群集合的共轭作用（得到到 $S_{n_p}$ 的同态）逐一排除，证明从略。

### 2.1.5 转移同态与 Burnside 正规 $p$-补定理

要证明群 $G$ 具有正规子群（从而非单），除直接统计 Sylow 子群个数外，另一条有效途径是构造从 $G$ 到某个交换商的非平凡同态。若 $H \le G$ 具有有限指数，利用 $G$ 在陪集 $G/H$ 上的作用可将 $G$ 中的元素“平均”映入 $H$ 的交换化 $H^{\mathrm{ab}} \coloneqq H/[H, H]$。

> [!NOTE] 定义 2.15（转移同态）
> 设 $H \le G$ 为有限指数子群，$n = [G : H]$，取 $H$ 在 $G$ 中的左陪集代表系 $T = \{t_1, \dots, t_n\}$。对任意 $g \in G$ 与 $1 \le i \le n$，存在唯一的置换 $\sigma \in S_n$ 与 $h_i(g) \in H$ 使 $g t_i = t_{\sigma(i)} h_i(g)$。定义**转移同态**（transfer homomorphism，德语称 *Verlagerung*）$V_{G \to H} \colon G \to H^{\mathrm{ab}}$ 为
>
> $$
> V_{G \to H}(g) \coloneqq \prod_{i=1}^{n} h_i(g) \pmod{[H, H]}.
> $$

> [!IMPORTANT] 命题 2.16（转移同态的良定义与轨道乘积公式）
> (1) $V_{G \to H} \colon G \to H^{\mathrm{ab}}$ 是与代表系 $T$ 无关的群同态（从而分解过 $G^{\mathrm{ab}} \to H^{\mathrm{ab}}$）。
>   (2) 对给定 $g \in G$，设 $\langle g \rangle$ 在左陪集集 $G/H$ 上的作用分解为长为 $m_1, \dots, m_r$（$\sum_j m_j = n$）的轨道，代表元为 $x_1 H, \dots, x_r H$，则 $x_j^{-1} g^{m_j} x_j \in H$ 且
>
> $$
> V_{G \to H}(g) = \prod_{j=1}^{r} x_j^{-1} g^{m_j} x_j \pmod{[H, H]}. \tag{2.2}
> $$

**证明.** (1) 若将代表元换为 $t'_i = t_i u_i$（$u_i \in H$），则 $g t'_i = t'_{\sigma(i)}\bigl(u_{\sigma(i)}^{-1} h_i(g) u_i\bigr)$；在交换群 $H^{\mathrm{ab}}$ 中，$\prod_i u_{\sigma(i)}^{-1} u_i = 1$，故乘积不变。对 $g_1, g_2 \in G$，$g_1 g_2 t_i = g_1 t_{\sigma_2(i)} h_i(g_2) = t_{\sigma_1(\sigma_2(i))} h_{\sigma_2(i)}(g_1) h_i(g_2)$；在 $H^{\mathrm{ab}}$ 中重排因子即得 $V_{G \to H}(g_1 g_2) = V_{G \to H}(g_1) V_{G \to H}(g_2)$。

  (2) 依 (1) 选取代表系 $\{g^k x_j : 1 \le j \le r,\ 0 \le k < m_j\}$。对 $k < m_j - 1$ 有 $g(g^k x_j) = (g^{k+1} x_j)\cdot 1$，贡献 $1$；对 $k = m_j - 1$ 有 $g(g^{m_j-1} x_j) = x_j (x_j^{-1} g^{m_j} x_j)$，贡献 $x_j^{-1} g^{m_j} x_j \in H$。各轨道乘积即得 (2.2)。 $\blacksquare$

> [!IMPORTANT] 定理 2.17（Burnside 正规 $p$-补定理）
> 设 $G$ 为有限群，$P \in \operatorname{Syl}_p(G)$。若 $P \subseteq Z(N_G(P))$（等价地，$N_G(P) = C_G(P)$），则 $P$ 在 $G$ 中有**正规 $p$-补**（normal $p$-complement），即存在正规子群 $K \trianglelefteq G$ 使 $K \cap P = 1$ 且 $KP = G$（从而 $G = K \rtimes P$，$|K| = [G : P]$ 与 $p$ 互素）。

**证明.** 首先注意，条件 $P \subseteq Z(N_G(P))$ 蕴含 $P$ 交换；进而（Burnside 融合引理），$P$ 中任意两个在 $G$ 中共轭的元素必相等。事实上，若 $x, y \in P$ 且 $y = gxg^{-1}$，则由 $P$ 交换知 $P$ 与 $gPg^{-1}$ 皆为 $C_G(y)$ 的 Sylow $p$-子群；由定理 2.10(2)，存在 $c \in C_G(y)$ 使 $c(gPg^{-1})c^{-1} = P$。于是 $cg \in N_G(P) = C_G(P)$，故 $y = cyc^{-1} = (cg)x(cg)^{-1} = x$。

  考虑转移同态 $V = V_{G \to P} \colon G \to P^{\mathrm{ab}} = P$。对任意 $g \in P$，在轨道公式 (2.2) 中每个因子 $x_j^{-1} g^{m_j} x_j \in P$ 与 $g^{m_j} \in P$ 在 $G$ 中共轭，由上段必有 $x_j^{-1} g^{m_j} x_j = g^{m_j}$。因此
  
$$
V(g) = \prod_{j=1}^{r} g^{m_j} = g^{\sum_j m_j} = g^{[G : P]}.
$$

  因 $\gcd([G : P], |P|) = 1$，$g \mapsto g^{[G : P]}$ 是 $P$ 的自同构，故 $V|_P \colon P \xrightarrow{\sim} P$。令 $K \coloneqq \operatorname{ker} V \trianglelefteq G$，则 $K \cap P = \operatorname{ker}(V|_P) = 1$，且 $|G/K| = |\operatorname{im} V| = |P|$，于是 $|K| = [G : P]$ 且 $KP = G$。 $\blacksquare$

> [!IMPORTANT] 推论 2.18（循环 Sylow 极小素因子情形）
> 若 $p$ 为整除 $|G|$ 的最小素数且 $P \in \operatorname{Syl}_p(G)$ 循环，则 $G$ 有正规 $p$-补。特别地，阶无平方因子的有限群皆可解。

**证明.** 商群 $N_G(P)/C_G(P)$ 嵌入 $\operatorname{Aut}(P)$，故其阶整除 $|\operatorname{Aut}(P)| = p^{r-1}(p-1)$（$|P| = p^r$）；另一方面 $P \subseteq C_G(P)$，故 $|N_G(P)/C_G(P)|$ 整除 $[G : P]$，后者的素因子皆大于 $p$。由此 $N_G(P)/C_G(P) = 1$，由定理 2.17 得正规 $p$-补。对无平方因子阶的群，其全部 Sylow 子群皆为素数阶循环群，反复剥离最小素因子的正规补即得可解性。 $\blacksquare$

转移同态在群同调中恰是一次转移（限制）映射 $\mathrm{tr} \colon H_1(G, {\mathbb{Z}}) \to H_1(H, {\mathbb{Z}})$（即 Tate 上同调限制映射 $\mathrm{Res} \colon \widehat{H}^{-2}(G, {\mathbb{Z}}) \to \widehat{H}^{-2}(H, {\mathbb{Z}})$，见第 6.1 节），并在类域论的主理想定理（Hilbert 类域的转移映射平凡）中起核心作用。

## 2.2 正规列、合成列与扩张

### 2.2.1 正规列、Schreier 加细与 Jordan–Hölder 定理

> [!NOTE] 定义 2.19（次正规列与合成列）
> 群 $G$ 的**次正规列**（subnormal series）是子群链 $G = G_0 \trianglerighteq G_1 \trianglerighteq \cdots \trianglerighteq G_s = 1$，其中每个 $G_{i+1}$ 正规于 $G_i$（不必正规于 $G$），商 $G_i/G_{i+1}$ 称为它的**因子**。在链中插入更多子群而仍保持次正规，所得链称为原链的**加细**（refinement）。两条次正规列称为**等价**（equivalent），若它们的因子（计重数）在某个双射下逐一同构。各因子均为非平凡单群的次正规列称为**合成列**（composition series），其因子称为**合成因子**（composition factor）。

有限群总有合成列：取 $G_1$ 为 $G$ 的极大真正规子群，再取 $G_2$ 为 $G_1$ 的极大真正规子群，依此类推。

> [!IMPORTANT] 引理 2.20（Zassenhaus 蝴蝶引理）
> 设 $A' \trianglelefteq A \le G$，$B' \trianglelefteq B \le G$。则 $A'(A \cap B') \trianglelefteq A'(A \cap B)$，$B'(A' \cap B) \trianglelefteq B'(A \cap B)$，并且
>
> $$
> \frac{A'(A \cap B)}{A'(A \cap B')} \cong \frac{A \cap B}{(A' \cap B)(A \cap B')} \cong \frac{B'(A \cap B)}{B'(A' \cap B)} .
> $$

**证明.** $A \cap B$ 正规化 $A'$，故 $A'(A \cap B)$ 是子群；$A' \cap B = A' \cap (A \cap B)$ 与 $A \cap B'$ 都正规于 $A \cap B$，故 $D = (A' \cap B)(A \cap B')$ 正规于 $A \cap B$。定义 $\varphi \colon A'(A \cap B) \to (A \cap B)/D$，$\varphi(ax) = xD$（$a \in A'$，$x \in A \cap B$）。若 $ax = a_1x_1$，则 $x_1x^{-1} = a_1^{-1}a \in A' \cap B \subseteq D$，故 $\varphi$ 良定义。由 $(ax)(a_1x_1) = a(xa_1x^{-1})\cdot xx_1$ 与 $xa_1x^{-1} \in A'$ 知 $\varphi$ 是满同态，其核为 $A'D = A'(A \cap B')$。这给出第一个正规性与第一个同构；关于 $B$ 的一侧对称可得。 $\blacksquare$

> [!IMPORTANT] 定理 2.21（Schreier 加细定理）
> 群 $G$ 的任意两条次正规列都有等价的加细。

**证明.** 设 $G = G_0 \trianglerighteq \cdots \trianglerighteq G_s = 1$ 与 $G = H_0 \trianglerighteq \cdots \trianglerighteq H_t = 1$。令
  
$$
G_{i,j} = G_{i+1}(G_i \cap H_j), \qquad H_{j,i} = H_{j+1}(H_j \cap G_i),
$$

  前者 $0 \le i < s$、$0 \le j \le t$，后者 $0 \le j < t$、$0 \le i \le s$。则 $G_{i,0} = G_i$，$G_{i,t} = G_{i+1}$，对 $A = G_i$、$A' = G_{i+1}$、$B = H_j$、$B' = H_{j+1}$ 用引理 2.20 得 $G_{i,j+1} \trianglelefteq G_{i,j}$，所以 $(G_{i,j})$ 是第一条列的加细；同理 $(H_{j,i})$ 是第二条列的加细。两者各有 $st$ 个因子，且引理给出 $G_{i,j}/G_{i,j+1} \cong H_{j,i}/H_{j,i+1}$。 $\blacksquare$

> [!IMPORTANT] 定理 2.22（Jordan–Hölder）
> 若群 $G$ 有合成列，则它的任意两条合成列等价：长度相同，合成因子（计重数）在适当重排后逐一同构。

**证明.** 合成列的加细只能插入重复项：若 $G_i \trianglerighteq K \trianglerighteq G_{i+1}$，则 $K/G_{i+1}$ 是单群 $G_i/G_{i+1}$ 的正规子群，故 $K = G_i$ 或 $K = G_{i+1}$。对两条合成列应用定理 2.21 得到等价的加细，它们的非平凡因子恰是原来两条合成列的因子；等价双射把平凡因子对应到平凡因子，删去后即得原两列等价。 $\blacksquare$

#### 例 2.23

  (1) 在算术宇宙中，${\mathbb{Z}}/n$ 的合成列逐个剥离 $n$ 的素因子，合成因子为 ${\mathbb{Z}}/p_1, \dots, {\mathbb{Z}}/p_k$（$n = p_1 \cdots p_k$）；Jordan–Hölder 定理因此蕴含整数素因子分解的唯一性。(2) $S_4 \trianglerighteq A_4 \trianglerighteq V_4 \trianglerighteq \langle (12)(34)\rangle \trianglerighteq 1$ 是合成列，因子为 ${\mathbb{Z}}/2, {\mathbb{Z}}/3, {\mathbb{Z}}/2, {\mathbb{Z}}/2$，其中 $V_4 = \{1, (12)(34), (13)(24), (14)(23)\}$。(3) $n \ge 5$ 时 $S_n \trianglerighteq A_n \trianglerighteq 1$ 是 $S_n$ 唯一的合成列（注 2.14）。(4) 在矩阵宇宙中，${\mathbb{F}}_p^n$ 的任一完全旗都是加法群 ${\mathbb{F}}_p^n$ 的合成列，因子为 $n$ 个 ${\mathbb{Z}}/p$。

### 2.2.2 可解群与幂零群

记换位子 $[x, y] = xyx^{-1}y^{-1}$，$[H, K]$ 为全体 $[h, k]$（$h \in H, k \in K$）生成的子群。**导出列**（derived series）为 $G^{(0)} = G$，$G^{(i+1)} = [G^{(i)}, G^{(i)}]$；$G/[G, G]$ 是 $G$ 的最大交换商，有限生成交换群的完全分类见第 5.1 节。

> [!NOTE] 定义 2.24（可解群与幂零群）
> 若存在 $k$ 使 $G^{(k)} = 1$，称 $G$ 为**可解群**（solvable group）。令 $Z_0(G) = 1$，$Z_{i+1}(G)$ 为 $Z(G/Z_i(G))$ 在 $G$ 中的原像，得到**上中心列**（upper central series）$1 = Z_0 \le Z_1 = Z(G) \le Z_2 \le \cdots$；若存在 $c$ 使 $Z_c(G) = G$，称 $G$ 为**幂零群**（nilpotent group），最小的这样的 $c$ 称为幂零类。

> [!IMPORTANT] 命题 2.25（可解性与幂零性的基本性质）
> (1) $G$ 可解当且仅当它有因子全为交换群的次正规列；有限群可解当且仅当其合成因子都是素数阶循环群。(2) 可解群的子群与商群可解；若 $N \trianglelefteq G$ 且 $N$ 与 $G/N$ 都可解，则 $G$ 可解。(3) 幂零群可解；有限 $p$-群幂零。

**证明.** (1) 导出列本身是因子交换的次正规列。反之，若 $G = G_0 \trianglerighteq \cdots \trianglerighteq G_s = 1$ 的因子交换，则 $[G_i, G_i] \subseteq G_{i+1}$，归纳得 $G^{(i)} \subseteq G_i$，故 $G^{(s)} = 1$。有限情形下，因子交换的列的任一加细的因子仍交换，把它加细为合成列，交换单群恰为素数阶循环群；由定理 2.22，这一判别与合成列的选取无关。(2) $H^{(i)} \subseteq G^{(i)}$；$(G/N)^{(i)}$ 是 $G^{(i)}$ 的像；若 $(G/N)^{(k)} = 1$ 且 $N^{(l)} = 1$，则 $G^{(k)} \subseteq N$，从而 $G^{(k+l)} \subseteq N^{(l)} = 1$。(3) 上中心列的因子 $Z_{i+1}/Z_i$ 交换，故幂零蕴含可解。若 $P$ 是有限 $p$-群且 $Z_i(P) \ne P$，由定理 2.7，$Z(P/Z_i) \ne 1$，故 $Z_i \subsetneq Z_{i+1}$，上中心列在有限步内达到 $P$。 $\blacksquare$

#### 例 2.26（上三角群）

  在矩阵宇宙中，$B_n(k) = U_n \rtimes T_n$，其中 $T_n \cong (k^\times)^n$ 为对角矩阵群。令 $U^{(j)}$ 为前 $j - 1$ 条次对角线上元素全为零的 $U_n$ 中元素，则 $U_n = U^{(1)} \trianglerighteq U^{(2)} \trianglerighteq \cdots \trianglerighteq U^{(n)} = 1$，相邻商同构于加法群 $k^{n-j}$。直接计算矩阵乘积可得 $[U_n, U^{(j)}] \subseteq U^{(j+1)}$，即 $U^{(j)}/U^{(j+1)}$ 落在 $U_n/U^{(j+1)}$ 的中心里；对 $i$ 归纳得 $U^{(n-i)} \subseteq Z_i(U_n)$，所以 $Z_{n-1}(U_n) = U_n$，$U_n$ 幂零（$n \ge 2$ 时幂零类恰为 $n - 1$），而 $B_n/U_n \cong T_n$ 交换，故 $B_n$ 可解。当 $|k| > 2$ 时 $B_2$ 不幂零：取 $x \in k^\times \setminus \{1\}$，与 $\operatorname{diag}(x, 1)$ 及 $\left(\begin{smallmatrix} 1 & 1 \\ 0 & 1\end{smallmatrix}\right)$ 都交换的元素只有纯量矩阵，故 $Z(B_2)$ 是纯量矩阵群；若 $gZ(B_2) \in Z(B_2/Z(B_2))$，则对一切 $h \in B_2$，换位子 $[g, h]$ 既是纯量矩阵又属于 $U_2$，只能等于 $1$，故 $g \in Z(B_2)$。于是 $Z(B_2/Z(B_2)) = 1$，上中心列停在纯量矩阵群。$S_3$ 同样可解而不幂零；$D_4$ 与 $Q_8$ 是 $2$-群，因而幂零。

> [!IMPORTANT] 定理 2.27（有限幂零群的结构）
> 有限群 $G$ 幂零，当且仅当它的每个 Sylow 子群都正规，当且仅当 $G$ 是它的 Sylow 子群的直积。

**证明.** **幂零 $\Rightarrow$ Sylow 子群正规。**先证幂零群 $G$ 的真子群 $H$ 满足 $H \subsetneq N_G(H)$：取最大的 $i$ 使 $Z_i(G) \subseteq H$，则 $i < c$；取 $z \in Z_{i+1}(G) \setminus H$，对 $h \in H$ 有 $zhz^{-1} = [z, h]\,h$ 且 $[z, h] \in Z_i(G) \subseteq H$，故 $z \in N_G(H) \setminus H$。再设 $P \in \operatorname{Syl}_p(G)$，$N = N_G(P)$。若 $g \in N_G(N)$，则 $gPg^{-1} \subseteq N$ 是 $N$ 的 Sylow $p$-子群，而 $P \trianglelefteq N$ 是 $N$ 唯一的 Sylow $p$-子群，故 $gPg^{-1} = P$，$g \in N$；即 $N_G(N) = N$。由前一结论，$N$ 不能是真子群，所以 $N = G$，$P \trianglelefteq G$。

  **Sylow 子群正规 $\Rightarrow$ 直积。**设 $P_1, \dots, P_k$ 为对应于 $|G|$ 的各素因子的 Sylow 子群。$i \ne j$ 时 $[P_i, P_j] \subseteq P_i \cap P_j = 1$，故乘法映射 $P_1 \times \cdots \times P_k \to G$ 是同态。若 $x_1 \cdots x_k = 1$，则 $x_1 = (x_2 \cdots x_k)^{-1}$ 的阶同时整除 $|P_1|$ 与 $|P_2|\cdots|P_k|$，故 $x_1 = 1$，归纳知该同态单；两边阶相等，故为同构。

  **直积 $\Rightarrow$ 幂零。**$p$-群幂零（命题 2.25），且 $Z_i(A \times B) = Z_i(A) \times Z_i(B)$，故有限个幂零群的直积幂零。 $\blacksquare$

### 2.2.3 群扩张、半直积与分裂

> [!NOTE] 定义 2.28（扩张与半直积）
> 正合列 $1 \to N \xrightarrow{\iota} G \xrightarrow{\pi} Q \to 1$ 称为 $Q$ 被 $N$ 的**扩张**（extension）；若存在同态 $s \colon Q \to G$ 使 $\pi s = \mathrm{id}_Q$，称扩张**分裂**（split）。给定同态 $\theta \colon Q \to \operatorname{Aut}(N)$，在集合 $N \times Q$ 上定义
>
> $$
> (n, q)(n', q') = \bigl(n\,\theta(q)(n'),\ qq'\bigr),
> $$
>
>   所得的群记作 $N \rtimes_\theta Q$，称为**半直积**（semidirect product）；单位元为 $(1, 1)$，$(n, q)^{-1} = (\theta(q^{-1})(n^{-1}), q^{-1})$。

> [!IMPORTANT] 命题 2.29（分裂判据）
> 对扩张 $1 \to N \to G \xrightarrow{\pi} Q \to 1$（把 $N$ 视为 $G$ 的正规子群），下列条件等价：(1) 扩张分裂；(2) 存在子群 $K \le G$ 使 $N \cap K = 1$ 且 $NK = G$（称 $K$ 为 $N$ 的**补**，complement）；(3) 存在 $\theta$ 与同构 $N \rtimes_\theta Q \xrightarrow{\sim} G$，它在 $N$ 上为恒等并与到 $Q$ 的投影相容。此时 $\theta(q)(n) = s(q)\,n\,s(q)^{-1}$。

**证明.** (1) $\Rightarrow$(2)：取 $K = s(Q)$；$\pi|_K$ 是同构，故 $N \cap K = 1$，且 $g = \bigl(g\,s(\pi g)^{-1}\bigr)\,s(\pi g) \in NK$。(2) $\Rightarrow$(3)：$\pi|_K \colon K \to Q$ 是同构，令 $s = (\pi|_K)^{-1}$ 与 $\theta(q)(n) = s(q)ns(q)^{-1}$；映射 $(n, q) \mapsto n\,s(q)$ 由 $NK = G$ 与 $N \cap K = 1$ 是双射，而 $n s(q)\, n' s(q') = n\,\bigl(s(q)n's(q)^{-1}\bigr)\,s(qq')$ 说明它是同态。(3) $\Rightarrow$(1)：$q \mapsto (1, q)$ 给出截面。 $\blacksquare$

#### 例 2.30

  (1) $D_n \cong {\mathbb{Z}}/n \rtimes {\mathbb{Z}}/2$，生成元以 $r \mapsto r^{-1}$ 作用；$S_n = A_n \rtimes \langle (12)\rangle$。(2) 在矩阵宇宙中，$\operatorname{diag}(a, d)$ 把 $\left(\begin{smallmatrix} 1 & b\\ 0 & 1\end{smallmatrix}\right)$ 共轭为 $\left(\begin{smallmatrix} 1 & ab/d\\ 0 & 1\end{smallmatrix}\right)$，这就是 $B_2 = U_2 \rtimes T_2$ 中的作用；仿射群 $\operatorname{Aff}(k) = k \rtimes k^\times$。(3) 若 $p \mid q - 1$，$\operatorname{Aut}({\mathbb{Z}}/q) \cong ({\mathbb{Z}}/q)^\times$ 是 $q - 1$ 阶循环群，有唯一的 $p$ 阶子群，各非平凡同态 $\theta \colon {\mathbb{Z}}/p \to \operatorname{Aut}({\mathbb{Z}}/q)$ 相差 ${\mathbb{Z}}/p$ 的一个自同构，给出同构的半直积；于是 $pq$ 阶群恰有 ${\mathbb{Z}}/pq$ 与非交换的 ${\mathbb{Z}}/q \rtimes {\mathbb{Z}}/p$ 两类。(4) 不分裂的例子：$0 \to {\mathbb{Z}}/p \to {\mathbb{Z}}/p^2 \to {\mathbb{Z}}/p \to 0$（${\mathbb{Z}}/p^2$ 只有一个 $p$ 阶子群）；$1 \to \{\pm 1\} \to Q_8 \to ({\mathbb{Z}}/2)^2 \to 1$（$Q_8$ 唯一的 $2$ 阶元 $-1$ 在 $N$ 中）；以及 $0 \to {\mathbb{Z}} \xrightarrow{n} {\mathbb{Z}} \to {\mathbb{Z}}/n \to 0$（${\mathbb{Z}}$ 无挠）。

> [!IMPORTANT] 定理 2.31（Schur–Zassenhaus）
> 设 $G$ 有限，$N \trianglelefteq G$ 且 $\gcd(|N|, [G : N]) = 1$。则 $N$ 在 $G$ 中有补，即 $G \cong N \rtimes G/N$；并且 $N$ 的任两个补在 $G$ 中共轭。

**证明要点.** $N$ 交换时，扩张给出 $H^2(G/N, N)$ 中的类（注 2.32），而该群同时被 $[G:N]$ 与 $|N|$ 零化（第 6.1 节），故为零，扩张分裂；补的共轭由 $H^1(G/N, N) = 0$ 得到。一般情形对 $|G|$ 归纳：取 $N$ 的 Sylow $p$-子群 $P$，Frattini 论证（$gPg^{-1}$ 与 $P$ 在 $N$ 中共轭）给出 $G = N\,N_G(P)$。若 $N_G(P) \ne G$，对 $N_G(P)$ 及其正规子群 $N \cap N_G(P)$ 用归纳假设；否则 $P \trianglelefteq G$，先在 $G/Z(P)$ 中取补，再对其原像与交换正规子群 $Z(P)$ 用交换情形。补的共轭性在一般情形下需要 $N$ 或 $G/N$ 可解，由于二者之一的阶为奇数，这由 Feit–Thompson 定理（奇数阶群可解）保证，这是整个证明中最深的一步。 $\blacksquare$

> **注 2.32（扩张分类导向 $H^2$）**：
  设 $N$ 交换（写作加法）。扩张 $1 \to N \to G \to Q \to 1$ 经共轭诱导 $Q$ 在 $N$ 上的作用 $q \cdot n = \tilde q\, n\, \tilde q^{-1}$，与提升 $\tilde q$ 的选取无关。取满足 $s(1) = 1$ 的集合论截面 $s$，令 $f(x, y) = s(x)s(y)s(xy)^{-1} \in N$。分别把 $s(x)s(y)s(z)$ 写成 $f(x,y)f(xy,z)s(xyz)$ 与 $(x\cdot f(y,z))f(x,yz)s(xyz)$，得到
  
$$
x \cdot f(y, z) - f(xy, z) + f(x, yz) - f(x, y) = 0, \tag{2.3}
$$

  即 $f$ 是 $2$-上循环；把 $s$ 换成 $c(x)s(x)$ 使 $f$ 改变上边缘 $x \cdot c(y) - c(xy) + c(x)$。于是扩张给出良定义的类 $[f] \in H^2(Q, N)$，分裂扩张对应 $[f] = 0$；第 6.1 节证明这给出给定作用下扩张等价类与 $H^2(Q, N)$ 之间的双射。例如平凡作用下 $H^2({\mathbb{Z}}/2, {\mathbb{Z}}/2) \cong {\mathbb{Z}}/2$，两个类分别对应 $({\mathbb{Z}}/2)^2$ 与 ${\mathbb{Z}}/4$。

> [!WARNING] 合成因子不决定群，扩张类也不决定中间群
> Jordan–Hölder 定理只确定合成因子的多重集：${\mathbb{Z}}/4$ 与 $({\mathbb{Z}}/2)^2$、${\mathbb{Z}}/6$ 与 $S_3$ 分别有相同的合成因子，区别在于因子之间如何组合，由作用 $\theta$ 与 $H^2$ 中的类度量。反过来，不同的扩张类可以给出同构的中间群：$Q = ({\mathbb{Z}}/2)^2$ 平凡地作用于 $N = {\mathbb{Z}}/2$ 时，$H^2(Q, N) \cong ({\mathbb{Z}}/2)^3$ 有 $8$ 个类，对应的中间群为 $({\mathbb{Z}}/2)^3$（$1$ 类）、${\mathbb{Z}}/4 \times {\mathbb{Z}}/2$（$3$ 类）、$D_4$（$3$ 类）、$Q_8$（$1$ 类）。原因是扩张的等价要求在 $N$ 与 $Q$ 上都是恒等，而群同构没有这一要求。另须注意幂零性对扩张不封闭：$1 \to U_2 \to B_2 \to T_2 \to 1$ 两端交换，$|k| > 2$ 时 $B_2$ 却不幂零。另一方面，若 $N \subseteq Z(G)$ 且 $G/N$ 幂零，则 $G$ 幂零（$Z_{i+1}(G)$ 包含 $Z_i(G/N)$ 的原像）。

### 2.2.4 有限单群分类概览

Jordan–Hölder 定理（定理 2.22）将有限群拆解为单群构成的合成因子，因此分类全部有限单群成为有限群论的纲领性问题。20 世纪后半叶完成的**有限单群分类定理**（Classification of Finite Simple Groups，CFSG）给出了完整清单：任一有限单群皆同构于下表四大类之一。

| **家族** | **代表记号与参数范围** | **结构来源与备注** |
| --- | --- | --- |
| 素数阶循环群 | ${\mathbb{Z}}/p$（$p$ 素数） | 唯一的交换有限单群；阶为 $p$ |
| 交错群 | $A_n$（$n \ge 5$） | 偶置换群，阶为 $n!/2$（定理 2.13、习题 2.5） |
| Lie 型单群（无扭，9 族） | 经典：$A_n(q), B_n(q), C_n(q), D_n(q)$；例外：$G_2(q), F_4(q), E_6(q), E_7(q), E_8(q)$（$q = p^f$） | Chevalley 群，对应第 13 章单李代数 Dynkin 图，如 $A_n(q) = \mathrm{PSL}_{n+1}({\mathbb{F}}_q)$；须除去四个低阶非单例外：可解的 $A_1(2), A_1(3)$ 与不可解的 $B_2(2) \cong C_2(2) \cong S_6$、$G_2(2)$ |
| Lie 型单群（扭转，7 族） | Steinberg：${}^2 A_n, {}^2 D_n, {}^3 D_4, {}^2 E_6$；Suzuki–Ree：${}^2 B_2, {}^2 G_2, {}^2 F_4$（及 Tits 群 ${}^2 F_4(2)'$） | Steinberg 族由 Dynkin 图自同构与 Frobenius 自同构组合构造，如 ${}^2 A_n(q^2) = \mathrm{PSU}_{n+1}(q)$；Suzuki–Ree 族则在特征 $p = 2, 3$ 下由交换长短根且平方为 Frobenius 态射的特殊同源构造 |
| 散在单群（26 个） | 5 个 Mathieu 群 $M_{11}, \dots, M_{24}$；15 个魔群子商（含 Conway、Fischer、Baby Monster $\mathbb{B}$、魔群 $\mathbb{M}$）；6 个独立群 $J_1, J_3, J_4, \mathrm{Ru}, \mathrm{Ly}, \mathrm{O'N}$ | 不落入任何无限参数族；最小者 $\|M_{11}\| = 7920$，最大者魔群 $\|\mathbb{M}\| \approx 8.08 \times 10^{53}$ |

> **注 2.33（低阶重合、Feit–Thompson 定理与外自同构）**：
  上述家族在低阶处存在少量重合，如 $\mathrm{PSL}_2({\mathbb{F}}_4) \cong \mathrm{PSL}_2({\mathbb{F}}_5) \cong A_5$（阶 $60$），$\mathrm{PSL}_2({\mathbb{F}}_7) \cong \mathrm{PSL}_3({\mathbb{F}}_2)$（阶 $168$），$\mathrm{PSL}_2({\mathbb{F}}_9) \cong A_6$（阶 $360$），$\mathrm{PSL}_4({\mathbb{F}}_2) \cong A_8$（阶 $20160$）。分类证明的起点之一是 Feit–Thompson 奇阶定理（每个非交换有限单群的阶皆为偶数，从而必含对合元素，使中心化子分析得以启动）。CFSG 的重要推论包括 **Schreier 猜想**：对任一有限单群 $S$，其外自同构群 $\operatorname{Out}(S) = \operatorname{Aut}(S)/\operatorname{Inn}(S)$ 皆可解。在 26 个散在群中，魔群 $\mathbb{M}$ 的最小忠实复表示维数为 $196883$，与模函数 $j(\tau)$ 的一次 Fourier 系数 $196884 = 1 + 196883$ 之间存在深刻的表示论联系。

## 2.3 无限群基石与几何群论导引

### 2.3.1 自由群、Nielsen–Schreier 定理与群展示

> [!NOTE] 定义 2.34（自由群）
> 设 $X$ 为集合。群 $F(X)$ 连同映射 $\iota \colon X \to F(X)$ 称为 $X$ 上的**自由群**（free group），若对任意群 $G$ 与映射 $\varphi \colon X \to G$，存在唯一同态 $\Phi \colon F(X) \to G$ 使 $\Phi \circ \iota = \varphi$。换言之，$\operatorname{Hom}_{{\mathbf{Grp}}}(F(X), G) \cong \operatorname{Hom}_{{\mathbf{Set}}}(X, UG)$ 对 $X$ 与 $G$ 自然，自由函子 $F$ 是遗忘函子 $U \colon {\mathbf{Grp}} \to {\mathbf{Set}}$ 的左伴随（卷一·第 6 章）。

由泛性质，自由群在唯一同构意义下唯一。构造如下：令 $X^{-1} = \{x^{-1} \mid x \in X\}$ 为一组新符号，**字**（word）是字母表 $X \sqcup X^{-1}$ 上的有限序列；不含相邻的 $xx^{-1}$ 或 $x^{-1}x$ 的字称为**既约字**（reduced word）。删去或插入这样一对字母生成字之间的等价关系 $\sim$。

> [!IMPORTANT] 定理 2.35（既约字正规形式）
> 每个字恰与一个既约字等价。既约字全体在“连接后约化”的运算下成群，且它是 $X$ 上的自由群。

**证明.** 存在性对字长归纳：若 $a_2 \cdots a_n \sim b_1 \cdots b_k$（既约），当 $a_1 \ne b_1^{-1}$ 时 $a_1 b_1 \cdots b_k$ 既约，否则 $a_1 \cdots a_n \sim b_2 \cdots b_k$。唯一性用一个作用来证明。对字母 $a$，在既约字集合上定义
  
$$
L_a(b_1 \cdots b_k) =
    \begin{cases}
      b_2 \cdots b_k, & a = b_1^{-1},\\
      a b_1 \cdots b_k, & \text{否则}.
    \end{cases}
$$

  直接验证 $L_a L_{a^{-1}} = \mathrm{id}$，故 $L_a$ 是双射。对字 $w = a_1 \cdots a_n$ 令 $L_w = L_{a_1} \circ \cdots \circ L_{a_n}$；删去或插入 $aa^{-1}$ 不改变 $L_w$，所以 $w \sim w'$ 蕴含 $L_w = L_{w'}$。记空字为 $\varnothing$。若 $w = au$ 既约，则 $u$ 不以 $a^{-1}$ 开头，归纳得 $L_w(\varnothing) = L_a(u) = w$。因此若既约字 $v \sim w$，则 $v = L_v(\varnothing) = L_w(\varnothing) = w$。由于 $\sim$ 与连接相容，连接诱导出既约字上的运算，其结合律来自连接的结合律，逆元为 $(a_1 \cdots a_n)^{-1} = a_n^{-1} \cdots a_1^{-1}$。给定 $\varphi \colon X \to G$，令 $\Phi(a_1 \cdots a_n) = \varphi(a_1)\cdots\varphi(a_n)$（约定 $\varphi(x^{-1}) = \varphi(x)^{-1}$），它在等价的字上取值相同，因此是同态；唯一性因为 $X$ 生成 $F(X)$。 $\blacksquare$

$F(X)$ 模去全体平方生成的子群后同构于以 $X$ 为基的 ${\mathbb{F}}_2$-向量空间，所以 $F(X) \cong F(Y)$ 当且仅当 $|X| = |Y|$；$|X|$ 称为自由群的**秩**（rank），秩 $n$ 的自由群记作 $F_n$。

> [!IMPORTANT] 定理 2.36（Nielsen–Schreier）
> 自由群的子群都是自由群。若 $F$ 是秩 $n$ 的自由群，$H \le F$ 且 $[F : H] = i < \infty$，则 $H$ 是秩为 $1 + i(n - 1)$ 的自由群。

**证明要点.** 关键刻画是：群自由当且仅当它能自由且无边反转地作用于一棵树。$F = F(X)$ 关于 $X \sqcup X^{-1}$ 的 Cayley 图（第 2.3.3 小节，$X$ 无限时同样定义）是 $2|X|$ 正则树 $T$，$F$ 以左乘自由地作用于 $T$，子群 $H$ 亦然。反方向：若 $H$ 自由作用于树 $T$，用 Zorn 引理取一棵与每个 $H$-轨道恰交于一个顶点的子树 $T_0$，把各平移 $hT_0$ 收缩为点；连接 $T_0$ 与其他平移的边给出 $H$ 的生成元，树中路径的唯一性保证它们之间没有非平凡关系。若 $[F : H] = i$，商图 $H\backslash T$ 有 $i$ 个顶点与 $in$ 条边，$H$ 同构于这个连通有限图的基本群，即秩为 $in - i + 1$ 的自由群。借助圆束覆叠空间给出的拓扑证法见卷五·第 9 章（习题 9.5）。 $\blacksquare$

> [!NOTE] 定义 2.37（群展示）
> 设 $S$ 为集合，$R \subseteq F(S)$，$\langle\!\langle R\rangle\!\rangle$ 为 $R$ 在 $F(S)$ 中的正规闭包。称 $\langle S \mid R\rangle = F(S)/\langle\!\langle R\rangle\!\rangle$ 为以 $S$ 为生成元、$R$ 为**定义关系**（defining relations）的**群展示**（group presentation）；$S$ 与 $R$ 都有限时称为有限展示。

由自由群与商群的泛性质立得 **von Dyck 定理**：若映射 $\varphi \colon S \to H$ 使 $R$ 中每个字在 $H$ 中取值为 $1$，则 $\varphi$ 唯一地延拓为同态 $\langle S \mid R\rangle \to H$。每个群都有展示：取 $S = G$，$R$ 为 $F(G) \to G$ 的核。

#### 例 2.38（常见展示）

  (1) $\langle r, s \mid r^n, s^2, (sr)^2\rangle \cong D_n$：二面体群中的旋转与翻转满足这些关系，由 von Dyck 定理得到到 $D_n$ 的满同态；关系 $sr = r^{-1}s$ 使左边每个元素可写成 $r^i s^j$（$0 \le i < n$，$j \in \{0, 1\}$），故左边的阶至多为 $2n$，满同态是同构。(2) ${\mathbb{Z}}^2 = \langle a, b \mid aba^{-1}b^{-1}\rangle$；亏格 $g$ 闭可定向曲面的基本群为 $\langle a_1, b_1, \dots, a_g, b_g \mid [a_1, b_1]\cdots[a_g, b_g]\rangle$（卷五·第 9 章）。(3) Baumslag–Solitar 群 $\mathrm{BS}(1, 2) = \langle a, t \mid tat^{-1}a^{-2}\rangle \cong {\mathbb{Z}}[\tfrac12] \rtimes {\mathbb{Z}}$，其中 $t$ 以乘 $2$ 作用。(4) Coxeter 群 $\langle s_1, \dots, s_r \mid (s_i s_j)^{m_{ij}}\rangle$（$m_{ii} = 1$），$r = 2$、$m_{12} = n$ 时即 $D_n$，一般理论见第 13.3 节。

用展示给出的群往往难以计算。**字问题**（word problem）问：是否有算法判定一个字在 $\langle S \mid R\rangle$ 中是否等于 $1$。对自由群答案是肯定的（化为既约字即可）；但 Novikov 与 Boone 构造了字问题不可判定的有限展示群，而且群是否平凡、是否有限等性质都没有一般的判定算法。第 2.3.4 小节的双曲群构成字问题可由 Dehn 算法解决的一大类群。

### 2.3.2 自由融积、HNN 扩张与乒乓引理

> [!NOTE] 定义 2.39（自由融积与 HNN 扩张）
> 设 $\iota_i \colon H \hookrightarrow G_i$（$i = 1, 2$）为单同态，$G_1 * G_2$ 是合并 $G_1, G_2$ 的生成元与关系所得的自由积。**自由融积**（amalgamated free product）定义为
>
> $$
> G_1 *_H G_2 = (G_1 * G_2)\big/\langle\!\langle \iota_1(h)\iota_2(h)^{-1} \mid h \in H\rangle\!\rangle,
> $$
>
>   它是 ${\mathbf{Grp}}$ 中图表 $G_1 \leftarrow H \to G_2$ 的推出。设 $H \le G$，$\phi \colon H \hookrightarrow G$ 为单同态，**HNN 扩张**（HNN extension）定义为 $G *_\phi = \langle G, t \mid tht^{-1} = \phi(h),\ h \in H\rangle$。

```mermaid
flowchart LR
    n0_0["H"]
    n0_1["G_1"]
    n1_0["G_2"]
    n1_1["G_1 *_H G_2"]
    n0_0 -->|"ι_1"| n0_1
    n0_0 -->|"ι_2"| n1_0
    n0_1 --> n1_1
    n1_0 --> n1_1
```

同一商群公式在 $\iota_i$ 不单时也给出 ${\mathbf{Grp}}$ 中的推出。Seifert–van Kampen 定理（卷五·第 9 章）断言：若空间 $X$ 是道路连通开集 $U, V$ 之并且 $U \cap V$ 道路连通，取基点 $x_0 \in U \cap V$，则 $\pi_1(X) \cong \pi_1(U) *_{\pi_1(U \cap V)} \pi_1(V)$（这里的推出不要求两个映射单）。类似地，若道路连通子空间 $A, B \subseteq Y$ 的包含映射诱导基本群的单射，$f \colon A \to B$ 为同胚，把柱面 $A \times [0, 1]$ 的两端分别沿包含映射与 $f$ 粘到道路连通空间 $Y$ 上，则（适当选取基点与连接道路后）所得空间的基本群是 $\pi_1(Y)$ 关于 $f_*$ 的 HNN 扩张。下面的正规形式定理在两个映射都单时给出推出中元素的具体描述。

> [!IMPORTANT] 定理 2.40（正规形式与 Britton 引理）
> (1) 在 $G_1 *_H G_2$ 中取 $H$ 在 $G_i$ 中含 $1$ 的右陪集代表系 $T_i$，则每个元素可唯一地写成 $h\, t_1 t_2 \cdots t_n$，其中 $h \in H$，$t_j \in T_{i_j} \setminus \{1\}$ 且相邻的 $t_j$ 来自不同因子。特别地，$G_i \to G_1 *_H G_2$ 是单射；若 $n \ge 1$，$g_j \in G_{i_j} \setminus H$ 且 $i_j \ne i_{j+1}$，则 $g_1 \cdots g_n \ne 1$。(2)（Britton 引理）在 $G *_\phi$ 中，若 $n \ge 1$ 且 $g_0 t^{\varepsilon_1} g_1 \cdots t^{\varepsilon_n} g_n = 1$（$g_j \in G$，$\varepsilon_j = \pm 1$），则它含有片段 $t g_j t^{-1}$（$g_j \in H$）或 $t^{-1} g_j t$（$g_j \in \phi(H)$）。特别地，$G \to G *_\phi$ 是单射。

**证明要点.** 存在性：把每个因子中的元素写成“$H$ 中元素乘代表元”，并从右向左把 $H$ 中的元素推到最左端。唯一性仿照定理 2.35：在正规形式的集合 $\Omega$ 上分别构造 $G_1$ 与 $G_2$ 的作用，验证二者限制到 $H$ 上一致，由推出的泛性质得到 $G_1 *_H G_2$ 在 $\Omega$ 上的作用，而正规形式 $\omega$ 作用于空形式恰得 $\omega$。Britton 引理可用同样的方法证明，也可由下文 Bass–Serre 树上的作用读出。 $\blacksquare$

> [!IMPORTANT] 引理 2.41（乒乓引理）
> 设群 $\Gamma$ 作用于集合 $X$，$g, h \in \Gamma$，$A, B \subseteq X$ 非空且 $A \not\subseteq B$。若对一切整数 $n \ne 0$ 有 $g^n(A) \subseteq B$ 与 $h^n(B) \subseteq A$，则 $g, h$ 生成以 $\{g, h\}$ 为自由基的秩 $2$ 自由子群。

**证明.** 设 $w$ 是 $\{g, h\}$ 上的非空既约字，要证 $w \ne 1$。先把 $w$ 共轭为 $g^{n_1}h^{m_1}g^{n_2}\cdots h^{m_{k-1}}g^{n_k}$（指数均非零）的形式：若 $w$ 以 $h$ 的幂开头且以 $h$ 的幂结尾，考虑 $gwg^{-1}$；若以 $g^{n_1}$ 开头、以 $h$ 的幂结尾，考虑 $g^{m}wg^{-m}$（$m \ne 0, -n_1$）；若以 $h$ 的幂开头、以 $g^{n_k}$ 结尾，考虑 $g^{m}wg^{-m}$（$m \ne 0, n_k$）。共轭不改变是否等于 $1$。对上述形式从右向左逐次应用假设：
  
$$
w(A) \subseteq g^{n_1}h^{m_1}\cdots h^{m_{k-1}}(B) \subseteq \cdots \subseteq g^{n_1}(A) \subseteq B .
$$

  若 $w = 1$，则 $A \subseteq B$，矛盾。 $\blacksquare$

#### 例 2.42（$\mathrm{SL}_2({\mathbb{Z}})$ 中的自由子群）

  令 $g = \left(\begin{smallmatrix} 1 & 2\\ 0 & 1\end{smallmatrix}\right)$，$h = \left(\begin{smallmatrix} 1 & 0\\ 2 & 1\end{smallmatrix}\right)$ 线性地作用于 ${\mathbb{R}}^2$，$A = \{(x, y) \mid |x| < |y|\}$，$B = \{(x, y) \mid |x| > |y|\}$。对 $n \ne 0$ 与 $(x, y) \in A$，$g^n(x, y) = (x + 2ny, y)$ 满足 $|x + 2ny| \ge 2|y| - |x| > |y|$，故 $g^n(A) \subseteq B$；同理 $h^n(x, y) = (x, y + 2nx)$ 把 $B$ 映入 $A$。由引理 2.41，$\langle g, h\rangle$ 是秩 $2$ 的自由群。若把 $2$ 换成 $1$，结论失效：此时 $gh^{-1}g = h^{-1}gh^{-1} = \left(\begin{smallmatrix} 0 & 1\\ -1 & 0\end{smallmatrix}\right)$，给出长为 $6$ 的关系 $gh^{-1}ghg^{-1}h = 1$。

### 2.3.3 Cayley 图、拟等距与 Švarc–Milnor 引理

设 $G$ 由有限集 $S = S^{-1}$ 生成。**Cayley 图**（Cayley graph）$\operatorname{Cay}(G, S)$ 以 $G$ 为顶点集，$g$ 与 $gs$（$s \in S$，$s \ne 1$）之间连边；把每条边视为长 $1$ 的线段，便得到测地度量空间，$G$ 以左乘等距地作用于其上。限制到顶点上得到**字度量**（word metric）$d_S(g, h) = |g^{-1}h|_S$，其中 $|g|_S$ 是把 $g$ 写成 $S$ 中元素之积所需的最少个数。例如 $\operatorname{Cay}({\mathbb{Z}}, \{\pm 1\})$ 是直线，$\operatorname{Cay}({\mathbb{Z}}^2, \{\pm e_1, \pm e_2\})$ 是平面方格，$\operatorname{Cay}(F(a, b), \{a^{\pm 1}, b^{\pm 1}\})$ 是 $4$ 正则树。若 $S'$ 是另一有限生成集，令 $C$ 为 $|s|_{S'}$（$s \in S$）与 $|s'|_S$（$s' \in S'$）的最大值，则 $C^{-1}d_S \le d_{S'} \le C\,d_S$，所以字度量在双 Lipschitz 意义下与生成集无关。

> [!NOTE] 定义 2.43（拟等距）
> 设 $L \ge 1$，$C \ge 0$。度量空间之间的映射 $f \colon X \to Y$ 称为 $(L, C)$-**拟等距嵌入**（quasi-isometric embedding），若对一切 $x, x' \in X$，
>
> $$
> \tfrac{1}{L}\,d(x, x') - C \le d\bigl(f(x), f(x')\bigr) \le L\,d(x, x') + C ;
> $$
>
>   若此外 $Y$ 中每一点到 $f(X)$ 的距离不超过 $C$，则称 $f$ 为**拟等距**（quasi-isometry）。拟等距有拟逆，且复合仍是拟等距，因而“拟等距”是度量空间之间的等价关系。

例如 ${\mathbb{Z}} \hookrightarrow {\mathbb{R}}$ 与 ${\mathbb{Z}}^n \hookrightarrow {\mathbb{R}}^n$ 是拟等距，有界空间拟等距于一点，所以有限群都拟等距于平凡群。

> [!IMPORTANT] 定理 2.44（Švarc–Milnor 引理）
> 设 $(X, d)$ 是真（闭球紧）测地度量空间，群 $G$ 以等距作用于 $X$，作用是真不连续的（对每个紧集 $K$，$\{g \mid gK \cap K \ne \varnothing\}$ 有限）且余紧的。则 $G$ 有限生成，且对任一 $x_0 \in X$ 与任一有限生成集 $S$，轨道映射 $g \mapsto gx_0$ 是拟等距 $(G, d_S) \to X$。

**证明.** 由余紧性与 $X$ 真，存在 $D > 0$ 使闭球 $B = \bar B(x_0, D)$ 满足 $G \cdot B = X$。令 $S = \{s \in G \mid d(x_0, sx_0) \le 2D + 1\}$。若 $s \in S$，则 $sx_0 \in s\bar B(x_0, 2D+1) \cap \bar B(x_0, 2D+1)$，由真不连续性 $S$ 有限，且 $S = S^{-1}$。任取 $g \in G$，令 $k = \max\{1, \lceil d(x_0, gx_0)\rceil\}$，在测地线 $[x_0, gx_0]$ 上取点 $y_0 = x_0, y_1, \dots, y_k = gx_0$，相邻两点距离不超过 $1$。取 $h_i \in G$ 使 $y_i \in h_i B$，并取 $h_0 = 1$、$h_k = g$。则
  
$$
d(x_0, h_i^{-1}h_{i+1}x_0) \le d(h_ix_0, y_i) + d(y_i, y_{i+1}) + d(y_{i+1}, h_{i+1}x_0) \le 2D + 1,
$$

  故 $s_i = h_i^{-1}h_{i+1} \in S$，$g = s_0 s_1 \cdots s_{k-1}$。这说明 $S$ 生成 $G$，且 $|g|_S \le d(x_0, gx_0) + 1$。反之，令 $\lambda = \max_{s \in S} d(x_0, sx_0)$，由三角不等式与作用的等距性得 $d(x_0, gx_0) \le \lambda\,|g|_S$。以 $g^{-1}g'$ 代替 $g$，得到
  
$$
d_S(g, g') - 1 \le d(gx_0, g'x_0) \le \lambda\, d_S(g, g'),
$$

  而 $G \cdot B = X$ 说明轨道在 $X$ 中 $D$-稠密，所以轨道映射是拟等距。换成其他有限生成集只改变双 Lipschitz 常数。 $\blacksquare$

Švarc–Milnor 引理有三个直接推论。其一，闭黎曼流形 $M$ 的基本群有限生成，并拟等距于万有覆叠 $\tilde M$；例如亏格 $g \ge 2$ 的闭曲面群拟等距于双曲平面 $\mathbb{H}^2$，而 ${\mathbb{Z}}^n$ 拟等距于 ${\mathbb{R}}^n$。其二，有限生成群 $G$ 的有限指数子群 $H$ 有限生成，并且拟等距于 $G$（$H$ 在 $\operatorname{Cay}(G, S)$ 上的作用满足定理条件）。其三，若 $G$ 有限生成，$N \trianglelefteq G$ 有限，则 $G$ 与 $G/N$ 拟等距（$G$ 在 $G/N$ 的 Cayley 图上的作用满足定理条件）。

### 2.3.4 双曲群、Dehn 算法与 Bass–Serre 树

> [!NOTE] 定义 2.45（双曲空间与双曲群）
> 测地度量空间 $X$ 称为 $\delta$-**双曲**的，若每个测地三角形都是 $\delta$-**细的**（thin）：每条边都含于另两条边之并的 $\delta$-邻域。有限生成群 $G$ 称为**双曲群**（hyperbolic group），若对某个有限生成集 $S$ 与某个 $\delta \ge 0$，$\operatorname{Cay}(G, S)$ 是 $\delta$-双曲的。

双曲性是测地空间之间的拟等距不变量（证明从略，关键困难在于 Morse 引理：双曲空间中的拟测地线与端点相同的测地线之间的距离有一致的上界）。因此双曲性不依赖生成集；由定理 2.44，在真测地双曲空间上有几何作用的群都是双曲群。树是 $0$-双曲的，所以自由群是双曲群；有限群是双曲群；$\mathbb{H}^2$ 的测地三角形都是 $\log(1 + \sqrt 2)$-细的，所以亏格 $g \ge 2$ 的闭曲面群是双曲群；含有限指数自由子群的群（如下文的 $\mathrm{PSL}_2({\mathbb{Z}})$ 与 $\mathrm{SL}_2({\mathbb{Z}})$）也是双曲群。

#### 例 2.46（${\mathbb{Z}}^2$ 不是双曲群）

  在 $\operatorname{Cay}({\mathbb{Z}}^2, \{\pm e_1, \pm e_2\})$ 中取顶点 $x = (0, 0)$、$y = (2n, 0)$、$z = (n, n)$，两两距离都是 $2n$。取测地线 $[x, y]$ 为横轴上的线段，$[x, z]$ 先竖直到 $(0, n)$ 再水平到 $z$，$[z, y]$ 先水平到 $(2n, n)$ 再竖直到 $y$。点 $(n, 0) \in [x, y]$ 到另两边之并的距离为 $n$，所以这个三角形不是 $(n-1)$-细的。由于 $n$ 任意，${\mathbb{Z}}^2$ 对这一生成集不双曲；由拟等距不变性，对任何生成集都不双曲。

> [!NOTE] 定义 2.47（Dehn 展示）
> 有限展示 $\langle S \mid R\rangle$ 称为 **Dehn 展示**（Dehn presentation），若 $R$ 对取逆与循环置换封闭，并且每个代表 $1$ 的非空既约字 $w$ 都含有某个关系子的超过一半：存在 $r = uv \in R$，$|u| > |v|$，$u$ 是 $w$ 的子字。

> [!IMPORTANT] 命题 2.48（Dehn 算法）
> 若 $G$ 有 Dehn 展示，则 $G$ 的字问题可解。

**证明.** 给定字 $w$，先自由约化。若 $w$ 非空且含某个 $r = uv \in R$ 的子字 $u$（$|u| > |v|$），则在 $G$ 中 $u = v^{-1}$，把 $u$ 换成 $v^{-1}$ 得到更短且在 $G$ 中与 $w$ 相等的字，再自由约化。每一步都严格缩短字长，而 $R$ 有限使每步的检查是有限的，所以过程至多 $|w|$ 步后停于某个字 $w'$。若 $w'$ 为空，则 $w = 1$；否则 $w'$ 是不含任何关系子超过一半的非空既约字，由定义 $w' \ne 1$，从而 $w \ne 1$。 $\blacksquare$

> [!IMPORTANT] 定理 2.49（Gromov）
> 有限生成群 $G$ 是双曲群，当且仅当它有 Dehn 展示，也当且仅当它有满足线性等周不等式的有限展示：存在 $K$ 使每个长为 $n$ 的平凡字都能写成至多 $Kn$ 个关系子的共轭之积。特别地，双曲群有限展示且字问题可解。

**证明要点.** 设 $\operatorname{Cay}(G, S)$ 是 $\delta$-双曲的，取 $R$ 为长度不超过某个只依赖于 $\delta$ 的常数的全部平凡字。关键的几何事实是：在 $\delta$-双曲空间中，当 $k > 8\delta$ 时，每段长度不超过 $k$ 的子路都是测地线的路（$k$-局部测地线）是拟测地线，因而长度超过某个常数的闭路不可能是 $k$-局部测地线；于是每个足够长的平凡字都含有一段长度不超过 $k$ 的非测地子字，用更短的等值字替换它，恰好是“用掉某个关系子的超过一半”，而较短的平凡字本身就在 $R$ 中。反方向，Dehn 算法每步只用一个关系子，给出线性等周不等式；再由线性等周不等式推出三角形细，这一步需要较细致的面积估计。 $\blacksquare$

> [!IMPORTANT] 定理 2.50（Bass–Serre：树作用与融积）
> 设群 $G$ 无边反转地作用于树 $T$，商图 $G\backslash T$ 是一条线段（即含两个不同顶点的单边），并设这条边提升为 $T$ 中的边 $e$，端点为 $v, w$。则 $G \cong G_v *_{G_e} G_w$，其中 $G_v, G_w, G_e$ 为相应的稳定子。反之，对任一 $G = G_1 *_H G_2$，以 $G/G_1 \sqcup G/G_2$ 为顶点、$G/H$ 为边（$gH$ 连接 $gG_1$ 与 $gG_2$）的图是一棵树（**Bass–Serre 树**，Bass–Serre tree），$G$ 在其上无边反转地作用，商为一条线段。

**证明要点.** 由推出的泛性质得到自然同态 $\Phi \colon G_v *_{G_e} G_w \to G$；$T$ 的连通性推出 $G$ 由 $G_v \cup G_w$ 生成，故 $\Phi$ 满。设 $g = g_1 \cdots g_n$（$n \ge 1$），$g_i$ 交错地取自 $G_v \setminus G_e$ 与 $G_w \setminus G_e$。边列 $e, g_1e, g_1g_2e, \dots, ge$ 中相邻两边共享顶点 $g_1 \cdots g_i x_{i+1}$（$x_{i+1} \in \{v, w\}$ 是 $g_{i+1}$ 固定的端点），又因 $g_{i+1} \notin G_e$ 而互不相同；交错性保证每条边以两个不同的端点分别与前后两边相接，所以这是一条无回溯的边路。树中无回溯的边路不会回到起始边，故 $ge \ne e$，特别地 $g \ne 1$。结合定理 2.40 的正规形式，$\Phi$ 是单射。反方向中“图是树”与正规形式定理等价。若商图是一个自环，同样的论证给出 HNN 扩张。 $\blacksquare$

> [!IMPORTANT] 定理 2.51（$\mathrm{SL}_2({\mathbb{Z}})$ 的融积分解）
> 令 $a = \left(\begin{smallmatrix} 0 & 1\\ -1 & 0\end{smallmatrix}\right)$（$4$ 阶），$b = \left(\begin{smallmatrix} 0 & -1\\ 1 & 1\end{smallmatrix}\right)$（$6$ 阶），则 $a^2 = b^3 = -I$，并且
>
> $$
> \mathrm{SL}_2({\mathbb{Z}}) = \langle a\rangle *_{\langle -I\rangle} \langle b\rangle \cong {\mathbb{Z}}/4 *_{{\mathbb{Z}}/2} {\mathbb{Z}}/6, \qquad \mathrm{PSL}_2({\mathbb{Z}}) \cong {\mathbb{Z}}/2 * {\mathbb{Z}}/3 .
> $$

**证明要点.** $\mathrm{SL}_2({\mathbb{Z}})$ 以 Möbius 变换作用于上半平面 $\mathbb{H}$，$a$ 固定 $i$，$b$ 固定 $\rho = e^{2\pi i/3}$。单位圆上从 $i$ 到 $\rho$ 的圆弧（标准基本区域边界的一部分）在 $\mathrm{SL}_2({\mathbb{Z}})$ 下的全部平移之并是 $\mathbb{H}$ 中的一棵树，顶点分为 $i$ 型（度 $2$）与 $\rho$ 型（度 $3$），稳定子分别共轭于 $\langle a\rangle$ 与 $\langle b\rangle$，边的稳定子为 $\{\pm I\}$，商为一条线段；由定理 2.50 得第一个同构。也可直接用乒乓论证：$a$ 在 $\mathrm{PSL}_2({\mathbb{Z}})$ 中的像 $z \mapsto -1/z$ 把负无理数集 $N$ 映入正无理数集 $P$，$b$ 的像 $z \mapsto -1/(z+1)$ 及其平方 $z \mapsto -(z+1)/z$ 都把 $P$ 映入 $N$，所以交错乘积不等于 $1$；再由 $a^{-1}$ 与 $ab = \left(\begin{smallmatrix} 1 & 1\\ 0 & 1\end{smallmatrix}\right)$ 生成 $\mathrm{SL}_2({\mathbb{Z}})$（Euclid 辗转相除），得 $\mathrm{PSL}_2({\mathbb{Z}}) \cong {\mathbb{Z}}/2 * {\mathbb{Z}}/3$。${\mathbb{Z}}/2 * {\mathbb{Z}}/3 \to {\mathbb{Z}}/2 \times {\mathbb{Z}}/3$ 的核与各顶点稳定子的共轭交平凡，因而自由地作用于 Bass–Serre 树，是指数 $6$ 的自由子群；所以 $\mathrm{PSL}_2({\mathbb{Z}})$ 是双曲群，而 $\mathrm{SL}_2({\mathbb{Z}}) \to \mathrm{PSL}_2({\mathbb{Z}})$ 的核有限，二者拟等距，$\mathrm{SL}_2({\mathbb{Z}})$ 也是双曲群。 $\blacksquare$

> [!WARNING] 有限生成性不遗传；平凡字未必含关系子的大半
> 有限生成群的子群可以不是有限生成的：$F(a, b)$ 的换位子群以 $\{a^n b^m a b^{-m} a^{-n-1} \mid n \in {\mathbb{Z}},\ m \ne 0\}$ 为自由基（取右陪集代表系 $\{a^n b^m\}$ 计算 Schreier 生成元），秩无限。有限指数子群则一定有限生成（定理 2.36 的秩公式或 Švarc–Milnor 引理）。另一方面，Dehn 算法依赖展示的选取，也依赖群本身的双曲性：在 ${\mathbb{Z}}^2 = \langle a, b \mid aba^{-1}b^{-1}\rangle$ 中，既约字 $a^2b^2a^{-2}b^{-2}$ 等于 $1$，但它的长为 $3$ 的子字都含两个相邻的同类字母，而关系子的循环置换及其逆中长为 $3$ 的片段都是 $a^{\pm1}, b^{\pm1}$ 交替出现的，所以这个展示（对称化之后）不是 Dehn 展示；例 2.46 与定理 2.49 说明 ${\mathbb{Z}}^2$ 没有任何 Dehn 展示，其等周函数是二次的。

### 2.3.5 顺从群、Kazhdan 性质 (T)、多项式增长与 Tits 择一定理

除双曲性与树作用外，现代几何群论还从分析平均、酉表示刚性、体积增长与线性子群结构四个维度刻画无限群的大尺度行为。

> [!NOTE] 定义 2.52（顺从群与 Følner 判据）
> 离散群 $G$ 称为**顺从群**（amenable group），若存在左不变有限可加概率测度（均值）$\mu \colon \mathcal{P}(G) \to [0, 1]$，满足 $\mu(G) = 1$ 且对一切 $g \in G$、$A \subseteq G$ 有 $\mu(gA) = \mu(A)$（等价地，$\ell^\infty(G)$ 上存在左不变正线性泛函 $m$ 使 $m(\mathbf{1}) = 1$）。

> [!IMPORTANT] 定理 2.53（Følner 判据）
> 离散群 $G$ 顺从，当且仅当对任意有限集 $K \subseteq G$ 与任意 $\varepsilon > 0$，存在非空有限子集 $F \subseteq G$（称为 **Følner 集**）满足
>
> $$
> \frac{|gF \triangle F|}{|F|} < \varepsilon \qquad (\forall\, g \in K).
> $$
>
>   当 $G = \langle S \rangle$ 有限生成时，这等价于 Cayley 图中存在有限顶点集序列 $(F_n)$ 使边边界与体积之比 $|\partial_S F_n|/|F_n| \to 0$。

**证明要点.** 充分性：对每个有限集 $K \subseteq G$ 与 $\varepsilon > 0$ 取对应的 Følner 集 $F_{K,\varepsilon}$，定义有界函数空间 $\ell^\infty(G)$ 上的状态 $m_{K,\varepsilon}(f) \coloneqq |F_{K,\varepsilon}|^{-1}\sum_{x \in F_{K,\varepsilon}} f(x)$。由 Banach–Alaoglu 定理（卷三·第 11 章），该网在弱-$*$ 紧单位球中存在极限点 $m$。对任意 $g \in K$ 与 $f \in \ell^\infty(G)$，$|m_{K,\varepsilon}(g\cdot f) - m_{K,\varepsilon}(f)| \le \|f\|_\infty |g^{-1}F_{K,\varepsilon} \triangle F_{K,\varepsilon}|/|F_{K,\varepsilon}| < \varepsilon \|f\|_\infty$，取极限即得左不变均值 $m$。必要性由 Hahn–Banach 分离定理将均值逼近为 $\ell^1(G)$ 中的几乎不变概率分布，再用层饼分解（coarea 公式）从水平集取出 Følner 集。 $\blacksquare$

有限群、交换群（在 ${\mathbb{Z}}^d$ 中取方盒 $F_N = [-N, N]^d$ 即得 $|\partial F_N|/|F_N| = O(N^{-1}) \to 0$）都是顺从群；顺从性对子群、商群、群扩张与定向并封闭，故全部可解群皆顺从。相反，自由群 $F_2 = F(a, b)$ 不顺从：按既约字首字母将 $F_2$ 划分为 $\{1\} \sqcup W(a) \sqcup W(a^{-1}) \sqcup W(b) \sqcup W(b^{-1})$，因 $W(a) \sqcup a W(a^{-1}) = F_2$ 与 $W(b) \sqcup b W(b^{-1}) = F_2$，若存在左不变概率测度 $\mu$，则 $1 = \mu(F_2) \ge \mu(W(a)) + \mu(W(a^{-1})) + \mu(W(b)) + \mu(W(b^{-1})) = 2\mu(F_2) = 2$，矛盾。这一矛盾分解亦是 Banach–Tarski 分球悖论的群论内核（$F_2 \hookrightarrow \mathrm{SO}(3)$）。

与顺从性相对的刚性性质是 Kazhdan 性质 (T)。

> [!NOTE] 定义 2.54（Kazhdan 性质 (T)）
> 设 $\pi \colon G \to \mathcal{U}(\mathcal{H})$ 为离散群 $G$ 在 Hilbert 空间 $\mathcal{H}$ 上的酉表示。称 $\pi$ 具有**几乎不变向量**（almost invariant vectors），若对任一有限集 $K \subseteq G$ 与 $\varepsilon > 0$，存在单位向量 $v \in \mathcal{H}$ 使 $\|\pi(g)v - v\| < \varepsilon$ 对一切 $g \in K$ 成立。若 $G$ 的每个具有几乎不变向量的酉表示都必有非零 $G$-不变向量，称 $G$ 具有 **Kazhdan 性质 (T)**（Kazhdan's property (T)）。等价地，存在有限**Kazhdan 集** $Q \subseteq G$ 与常数 $\kappa > 0$，使任一无非零不变向量的酉表示均满足 $\max_{g \in Q}\|\pi(g)v - v\| \ge \kappa\|v\|$（$\forall\, v \in \mathcal{H}$）。

> [!IMPORTANT] 命题 2.55（顺从性与性质 (T) 的对立）
> (1) 离散群 $G$ 顺从，当且仅当其左正则表示 $\lambda \colon G \to \mathcal{U}(\ell^2(G))$ 具有几乎不变向量（Hulanicki–Reiter 判据）。
>   (2) 离散群 $G$ 同时顺从且具有性质 (T)，当且仅当 $G$ 有限。
>   (3) 具有性质 (T) 的离散群必有限生成且其交换化 $G^{\mathrm{ab}}$ 有限。

**证明.** (1) 若 $G$ 顺从，对 Følner 集 $F$ 取单位向量 $v_F = |F|^{-1/2}\mathbf{1}_F \in \ell^2(G)$，则 $\|\lambda(g)v_F - v_F\|_2^2 = |gF \triangle F|/|F| < \varepsilon$，故 $\lambda$ 有几乎不变向量；反之取单位几乎不变向量 $v \in \ell^2(G)$，函数 $|v|^2 \in \ell^1(G)$ 为几乎不变概率分布，经层饼分解可得 Følner 集。
  (2) 有限群显然兼具两性质；反之若 $G$ 兼具两性质，则由 (1) 与性质 (T)，左正则表示 $\lambda$ 存在非零 $G$-不变函数 $f \in \ell^2(G)$；左不变性迫使 $f$ 为非零常数，而常数函数属于 $\ell^2(G)$ 当且仅当 $|G| < \infty$。
  (3) 性质 (T) 对商群遗传，若 $G^{\mathrm{ab}}$ 无限，则它作为顺从的无限群不具性质 (T)（由 (2)），矛盾；有限生成性可通过对 $G$ 的全体有限生成子群的商空间 $\bigoplus_{H}\ell^2(G/H)$ 构造具几乎不变向量的表示推出。 $\blacksquare$

高秩算术格 $\mathrm{SL}_n({\mathbb{Z}})$（$n \ge 3$）具有性质 (T)，而 $\mathrm{SL}_2({\mathbb{Z}})$（含有限指数自由子群 $F_2$，见定理 2.51）则不具性质 (T)。若对具有性质 (T) 的离散群 $G$ 固定一个有限对称生成集 $S$，并取 $G$ 的一列阶数趋于无穷的有限商群 $G/N_i$，以 $S$ 在各商群中的像为生成集，则所得 Cayley 图序列度数一致有界且沿整族共享来自 $(G, S)$ 的一致 Kazhdan 常数，自动构成**扩张图**（expander graph）族，在随机游走混合时间与编码理论中有重要应用（卷九、卷十）。

另一类基本拟等距不变量刻画 Cayley 图中球的体积增长。对有限生成群 $G = \langle S \rangle$，定义**增长函数**（growth function）$\beta_{G, S}(r) \coloneqq |\{g \in G : |g|_S \le r\}|$。在由预序 $\beta_1 \preceq \beta_2$（存在 $C \ge 1$ 使对一切 $r \ge 1$ 有 $\beta_1(r) \le C\beta_2(Cr)$）诱导的等价关系 $\beta_1 \sim \beta_2$（即 $\beta_1 \preceq \beta_2$ 且 $\beta_2 \preceq \beta_1$）下，增长型是拟等距不变量：若存在 $C, d > 0$ 使对一切 $r \ge 1$ 有 $\beta_{G,S}(r) \le C r^d$，称 $G$ 具有**多项式增长**（polynomial growth）；若 $\lim_{r\to\infty}\beta_{G,S}(r)^{1/r} > 1$，称 $G$ 具有**指数增长**（exponential growth，如 $F_2$ 与非初等双曲群）。此外，Grigorchuk 构造了既非多项式亦非指数的**中间增长**群。

称群 $G$ 具有性质**几乎 $\mathcal{P}$**（virtually $\mathcal{P}$），若 $G$ 含有一个具有性质 $\mathcal{P}$ 的有限指数子群。有限生成幂零群具有多项式增长，其精确次数由 Bass–Guivarc'h 公式给出：$d = \sum_{i \ge 1} i \cdot \operatorname{rank}(\gamma_i(G)/\gamma_{i+1}(G))$（其中 $\gamma_1 = G$，$\gamma_{i+1} = [G, \gamma_i]$；例如 ${\mathbb{Z}}^n$ 的增长次数为 $n$，三维整数海森堡群 $U_3({\mathbb{Z}})$ 的增长次数为 $1 \cdot 2 + 2 \cdot 1 = 4$）。Gromov 证明了其逆命题：

> [!IMPORTANT] 定理 2.56（Gromov 多项式增长定理）
> 有限生成群 $G$ 具有多项式增长，当且仅当 $G$ 几乎幂零。

该定理的几何思路是将伸缩度量空间 $(G, d_S/r_k)$ 沿子列取 Gromov–Hausdorff 极限（渐近锥），利用多项式增长与 Bishop–Gromov 式倍增性质证明极限空间局部紧且有限维，借 Hilbert 第五问题（Montgomery–Zippin 定理）将 $G$ 映入有限维李群，再结合下述线性群的二分定理化归为幂零情形。

> [!IMPORTANT] 定理 2.57（Tits 择一定理）
> 设 $k$ 为域，$G \le \mathrm{GL}_n(k)$ 为有限生成线性群。则下述二者必居其一：
>
> 1. $G$ 几乎可解；
> 2. $G$ 包含非交换自由子群 $F_2$。
>
>   当 $\operatorname{char} k = 0$ 时，上述二分对任意（不必有限生成的）线性群 $G \le \mathrm{GL}_n(k)$ 均成立。

Tits 择一定理的证明先考察 $G$ 的 Zariski 闭包 $\overline{G}$ 及其有限指数的单位连通分支 $\overline{G}^\circ$：若 $\overline{G}^\circ$ 可解，则 $G \cap \overline{G}^\circ$ 构成 $G$ 的有限指数可解子群，故 $G$ 几乎可解；若 $\overline{G}^\circ$ 不可解，则将 $G$ 换为有限指数子群 $G \cap \overline{G}^\circ$ 并模去可解根基化归至连通半单情形，再通过恰当的局部域完备化在射影空间上寻找一对邻近变换（proximal elements），借乒乓引理（引理 2.41，推广例 2.42）生成 $F_2$。结合顺从性推论可知：有限生成线性群顺从当且仅当它几乎可解；而在非线性的无限群中，存在既不顺从亦不含 $F_2$ 的群（如 Ol'shanskii 构造的 Tarski 怪兽群）。

## 2.4 形式化与符号镜像

### 2.4.1 Lean 4：Sylow 定理、轨道–稳定子与字约化

——

#### 数值与代码镜像：Lean 4：Mathlib 中的 Sylow 与群作用接口，以及核心语言中的既约化

下面第一部分调用 Mathlib：Sylow 第一定理的强形式（$p^n$ 整除 $|G|$ 时存在 $p^n$ 阶子群）、类型 `Sylow p G` 的元素携带底层子群，以及轨道–稳定子定理：轨道 $Gx$ 与陪集空间 $G/\operatorname{Stab}(x)$ 之间存在等价 $Gx \simeq G/\operatorname{Stab}(x)$。第二部分不依赖 Mathlib，用列表实现定理 2.35 证明中的作用 $L_a$：`pushLetter` 把一个字母压入已约化的字，若与首字母互逆则二者相消；`freeReduce` 从右向左逐个压入，恰好计算 $L_w(\varnothing)$。末尾两个例子用 `decide` 对具体的字验证约化结果。

```lean
import Mathlib
-- Sylow 第一定理的强形式：p 的方幂整除群阶时存在该阶子群
example {G : Type*} [Group G] [Finite G] (p : Nat) {n : Nat}
    [Fact (Nat.Prime p)] (hdvd : Dvd.dvd (p ^ n) (Nat.card G)) :
    exists K : Subgroup G, Nat.card K = p ^ n :=
  Sylow.exists_subgroup_card_pow_prime p hdvd
-- Sylow p G 是扩展 Subgroup G 的结构体，可取出底层子群
example {G : Type*} [Group G] (p : Nat) (P : Sylow p G) : Subgroup G :=
  P.toSubgroup
-- 轨道--稳定子：轨道与陪集空间之间存在等价（陈述为命题 Nonempty）
example {G X : Type*} [Group G] [MulAction G X] (x : X) :
    Nonempty (Equiv (MulAction.orbit G x)
      (HasQuotient.Quotient G (MulAction.stabilizer G x))) :=
  Nonempty.intro (MulAction.orbitEquivQuotientStabilizer G x)
-- 字母记为（生成元编号，是否为正幂）；pushLetter 把字母压入既约字
def pushLetter (x : Prod Nat Bool) :
    List (Prod Nat Bool) -> List (Prod Nat Bool)
  | [] => [x]
  | y :: ys => if x.1 == y.1 && x.2 != y.2 then ys else x :: y :: ys
-- 从右向左逐个压入，得到既约形式
def freeReduce (w : List (Prod Nat Bool)) : List (Prod Nat Bool) :=
  w.foldr pushLetter []
-- 字 a b b' a' c 约化为 c（撇号表示逆元）
example : freeReduce [(0, true), (1, true), (1, false), (0, false), (2, true)]
    = [(2, true)] := by decide
-- 换位子 a b a' b' 已经既约，不会约成空字
example : Ne (freeReduce [(0, true), (1, true), (0, false), (1, false)]) [] := by
  decide
```

  **说明**：前三个 `example` 只陈述类型并引用 Mathlib 中的定理或构造，证明项分别是 Sylow 存在定理、结构体的投影与轨道–稳定子等价（第三个包在 `Nonempty` 中，使陈述成为命题，不涉及可计算性）；这里使用的名称以 Mathlib 当前接口为准，版本变动时可能需要调整。后两个例子中 `freeReduce` 是由列表的右折叠定义的可计算函数，`decide` 通过求值比较两个列表。

——

### 2.4.2 SymPy：合成列、Sylow 计数与字约简

——

#### 数值与代码镜像：Python / SymPy：置换群的合成列与 Sylow 子群、自由群的字约简与乒乓引理的检验

脚本用 `sympy.combinatorics` 计算 $S_4$ 的合成列与导出列、$A_5$ 的可解性与各 Sylow 子群个数，用 Burnside 引理重算例 2.4，用 `free_groups` 做字约简，并逐层枚举 $\{g, h\}$ 上的既约字，检验例 2.42 中的矩阵（把其中非对角元 $2$ 换成整数参数 $k$）在 $k = 2$ 时没有短关系、在 $k = 1$ 时有长为 $6$ 的关系，最后验证定理 2.51 中的 $a^2 = b^3 = -I$。

```python
from sympy.combinatorics.named_groups import SymmetricGroup, AlternatingGroup, DihedralGroup
from sympy.combinatorics.free_groups import free_group
# 合成列与导出列：S4 可解但不幂零，其 Sylow 2-子群幂零
S4 = SymmetricGroup(4)
cs = [H.order() for H in S4.composition_series()]
print("S4 composition orders:", cs, "factors:", [cs[i] // cs[i + 1] for i in range(len(cs) - 1)])
print("S4 derived orders:", [H.order() for H in S4.derived_series()],
      "nilpotent:", S4.is_nilpotent, "Syl2 nilpotent:", S4.sylow_subgroup(2).is_nilpotent)
# Sylow 子群个数：用全部元素共轭一个 Sylow 子群，统计不同的共轭子群
def sylow_count(G, p):
    P = G.sylow_subgroup(p)
    conj = {frozenset(y ^ x for y in P.elements) for x in G.elements}
    return P.order(), len(conj)
A5 = AlternatingGroup(5)
print("A5 solvable:", A5.is_solvable, "derived order:", A5.derived_subgroup().order())
for p in (2, 3, 5):
    q, n = sylow_count(A5, p)
    print("A5 p =", p, "|P| =", q, "n =", n, "n mod p =", n % p, "n divides 60/|P|:", (60 // q) % n == 0)
# Burnside 引理：6 珠 3 色项链在二面体群下的等价类数
D6 = DihedralGroup(6)
print("necklaces:", sum(3 ** g.cycles for g in D6.elements) // D6.order())
# 自由群中的字自动约化
F, a, b = free_group("a, b")
w = a * b * b**-1 * a**-1 * a**2 * b
print("reduced word:", w, "length:", len(w), "commutator length:", len(a * b * a**-1 * b**-1))
# 乒乓引理的数值检验：逐层枚举既约字，返回等于单位阵的最短字长
def mul(X, Y):
    return (X[0] * Y[0] + X[1] * Y[2], X[0] * Y[1] + X[1] * Y[3],
            X[2] * Y[0] + X[3] * Y[2], X[2] * Y[1] + X[3] * Y[3])
def shortest_relation(k, L):
    gens = [(1, k, 0, 1), (1, -k, 0, 1), (1, 0, k, 1), (1, 0, -k, 1)]
    inv, layer, count = [1, 0, 3, 2], [((1, 0, 0, 1), None)], 0
    for n in range(1, L + 1):
        layer = [(mul(M, gens[s]), s) for M, last in layer
                 for s in range(4) if last is None or s != inv[last]]
        count += len(layer)
        if any(M == (1, 0, 0, 1) for M, _ in layer):
            return n, count
    return None, count
for k in (1, 2):
    print("k =", k, "shortest relation (length, words checked):", shortest_relation(k, 10 if k == 2 else 6))
# SL2(Z) 的两个有限循环子群：阶 4 与阶 6，平方与立方都等于 -I
A, B = (0, 1, -1, 0), (0, -1, 1, 1)
print("A^2 =", mul(A, A), "B^3 =", mul(mul(B, B), B))
```

  **运行结果**：脚本输出 `S4 composition orders: [24, 12, 4, 2, 1] factors: [2, 3, 2, 2]`，与例 2.23 的合成列一致；导出列的阶为 `[24, 12, 4, 1]`，并报告 `nilpotent: False`、`Syl2 nilpotent: True`，即 $S_4$ 可解而不幂零，它的 $8$ 阶 Sylow $2$-子群幂零。对 $A_5$ 得到 `A5 solvable: False`、`derived order: 60`（$A_5$ 等于自身的换位子群），三行 Sylow 数据为 $|P| = 4, 3, 5$ 时 $n = 5, 10, 6$，每行都有 `n mod p = 1` 与 `n divides 60/|P|: True`，与定理 2.10 一致。项链计数输出 `necklaces: 92`。字 $abb^{-1}a^{-1}a^2b$ 约简为 `a**2*b`，长度 $3$，换位子长度 $4$。乒乓检验输出 `k = 1 ... (6, 1456)`：$k = 1$ 时在检查了长度不超过 $6$ 的全部 $1456$ 个既约字后，在长度 $6$ 处首次出现等于单位阵的字；`k = 2 ... (None, 118096)`：$k = 2$ 时长度不超过 $10$ 的全部 $118096$ 个非空既约字都不等于单位阵。这与引理 2.41 的结论相符，但有限枚举只是检验，不能代替证明。最后一行 `A\^{}2 = (-1, 0, 0, -1) B\^{}3 = (-1, 0, 0, -1)` 确认 $a^2 = b^3 = -I$。

——

> [!NOTE] 分类不变量账本与跨章联系
> - **$G$-集与转移**：传递 $G$-集在同构意义下由稳定子的共轭类完全分类（$X \cong G/\operatorname{Stab}(x)$），有限 $G$-集是传递 $G$-集的不交并；轨道个数由 Burnside 引理计算，其加权形式即 Pólya 计数（卷九·第 1 章）。陪集作用上的平均导出转移同态 $V_{G \to H} \colon G \to H^{\mathrm{ab}}$ 与 Burnside 正规 $p$-补定理，也是第 6.1 节群同调转移（Tate 上同调限制）映射的低次原型。置换表示的特征标是第 3 章特征标理论的第一批例子。
> - **有限群与单群分类**：合成因子（计重数）是有限群的不变量（Jordan–Hölder），有限单群分类定理（CFSG）将其归结为素数阶循环群、交错群 $A_n$（$n \ge 5$）、16 族 Lie 型单群（含 Tits 群）与 26 个散在群。$N$ 交换时，给定作用下的扩张由 $H^2(Q, N)$ 完全分类（第 6.1 节）；有限交换群由初等因子完全分类（第 5.1 节）；有限幂零群恰是 $p$-群的直积；互素阶扩张总分裂（Schur–Zassenhaus）。
> - **可解性**：有限群可解当且仅当合成因子都是素数阶循环群，这正是多项式根式可解的群论条件（第 8.1 节）；李代数中的可解与幂零见第 13.1 节。
> - **自由群与展示**：自由函子左伴随于遗忘函子（卷一·第 6 章）；自由群由秩分类，子群仍自由，有限指数时秩由 Schreier 公式给出；有限展示群的字问题一般不可判定；Coxeter 展示见第 13.3 节。
> - **无限群的几何与大尺度二分**：有限生成群的拟等距类是几何群论的基本对象，双曲性、增长型与顺从性都是拟等距不变量。自由融积与 HNN 扩张对应树上的作用（Bass–Serre），与 Seifert–van Kampen 定理（卷五·第 9 章）相互印证；顺从性（Følner 判据）与 Kazhdan 性质 (T) 互相对立，Gromov 定理将多项式增长刻画为几乎幂零，Tits 择一定理将有限生成线性群二分为几乎可解与含 $F_2$ 两类。

## 本章习题

1. **2.1** **[基础]**
    用 $k$ 种颜色给正方形的 $4$ 个顶点着色，在正方形的对称群 $D_4$（阶 $8$）作用下等价的着色视为相同。用 Burnside 引理证明不同着色的个数为 $\frac{1}{8}(k^4 + 2k^3 + 3k^2 + 2k)$，并对 $k = 2$ 列出全部 $6$ 种。
2. **2.2** **[基础]**
    证明 $45$ 阶群都是交换群，并由此说明它同构于 ${\mathbb{Z}}/45$ 或 ${\mathbb{Z}}/3 \times {\mathbb{Z}}/15$。（提示：先求 $n_3$ 与 $n_5$，再用定理 2.7 与定理 2.27。）
3. **2.3** **[进阶]**
    设 $|G| = 2m$，$m > 1$ 为奇数。(a) 设 $\lambda \colon G \to \operatorname{Sym}(G)$ 为左正则表示，$t \in G$ 为 $2$ 阶元（由定理 2.8 存在）。证明 $\lambda(t)$ 是 $m$ 个不交对换之积，从而是奇置换。(b) 由此证明 $\operatorname{sgn} \circ \lambda \colon G \to \{\pm 1\}$ 是满同态，$G$ 有指数 $2$ 的正规子群，因而不是单群。
4. **2.4** **[进阶]**
    设 $F = F(x, y)$，$\alpha \colon F \to {\mathbb{Z}}/2$ 把 $x$ 与 $y$ 都映为生成元。(a) 证明 $\operatorname{ker}\alpha$ 由全体长度为偶数的既约字组成，并且由 $x^2$、$xy$、$yx^{-1}$ 生成（提示：把偶数长的字两两分组，逐一表示 $16$ 种字母对）。(b) 用定理 2.36 的秩公式说明 $\operatorname{ker}\alpha$ 是秩 $3$ 的自由群，从而秩 $2$ 的自由群含有秩 $3$ 的自由子群。
5. **2.5** **[挑战]**
    （$A_n$ 的单性）设 $n \ge 5$。(a) 证明 $n \ge 3$ 时 $A_n$ 由 $3$-轮换生成（提示：$(ij)(jk) = (ijk)$，$(ij)(kl) = (ijk)(jkl)$）。(b) 证明任两个 $3$-轮换在 $A_n$ 中共轭（提示：若共轭元 $g$ 是奇置换，用一个与目标轮换不交的对换修正 $g$）。(c) 设 $1 \ne N \trianglelefteq A_n$，取 $\sigma \in N \setminus \{1\}$ 使其不动点最多。若 $\sigma$ 不是 $3$-轮换，适当选取 $3$-轮换 $\gamma$，证明 $1 \ne \gamma\sigma\gamma^{-1}\sigma^{-1} \in N$ 的不动点比 $\sigma$ 多，从而得出矛盾。(d) 由 (a)(b)(c) 推出 $A_n$ 是单群，并证明 $S_n$ 的正规子群只有 $1$、$A_n$、$S_n$。
6. **2.6** **[编程]**
    编写 Python/SymPy 脚本：(a) 把 $5$ 个互不同构的 $12$ 阶群 ${\mathbb{Z}}/12$、${\mathbb{Z}}/2 \times {\mathbb{Z}}/6$、$A_4$、$D_6$、${\mathbb{Z}}/3 \rtimes {\mathbb{Z}}/4$ 实现为置换群（后者可取 $(123)$ 与 $(12)(4567)$ 生成），对每个群计算 $n_2$、$n_3$、合成因子的阶以及是否幂零，核对命题 2.12 与定理 2.27；(b) 推广正文中的既约字枚举，对 $k = 2, 3$ 验证长度不超过 $12$ 的非空既约字都不等于单位阵，并对 $k = 1$ 列出长度为 $6$ 的全部平凡既约字。
