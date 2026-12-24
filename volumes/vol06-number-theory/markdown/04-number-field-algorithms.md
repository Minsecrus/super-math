# 第 4 章 数域算术与多项式时间分解

> [!TIP] 从整环理论到可计算数域
> 承接第 1 章 Dedekind 整环与第 6 章 LLL 格基约简，本章给出代数数域中的核心算法：以 Dedekind 判据与 Round 2 构造 $p$-极大序，借行 Hermite 标准形求规范三角整基，用友矩阵与结式计算范数、迹与素理想分解，并最终以 LLL 格基约化消除 Zassenhaus 因子重组的指数瓶颈。有限域多项式分解与 Hensel 提升本身见卷四·第 17 章。

## 4.1 整基、Hermite 标准形与素理想分解

本节设 $K = {\mathbb{Q}}(\alpha)$ 为 $n$ 次数域，$\alpha \in {\mathcal{O}}_K$ 的极小多项式为首一的 $f \in {\mathbb{Z}}[x]$，算法的输入就是 $f$。由第 1.1 节，

$$
\operatorname{disc}(f) = D(1, \alpha, \dots, \alpha^{n-1}) = [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]^2\,d_K. \tag{4.1}
$$

${\mathcal{O}}_K$ 中作为 ${\mathbb{Z}}$-模秩为 $n$ 的子环称为**序**（order），例如 ${\mathbb{Z}}[\alpha]$。称序 ${\mathcal{O}}$ 是 **$p$-极大的**（$p$-maximal），若 $p \nmid [{\mathcal{O}}_K : {\mathcal{O}}]$。由 (4.1)，只有满足 $p^2 \mid \operatorname{disc}(f)$ 的素数 $p$ 可能整除指数，对其余素数 ${\mathbb{Z}}[\alpha]$ 自动是 $p$-极大的。

### 4.1.1 整基、$p$-极大性与 Dedekind 判据

> [!IMPORTANT] 定理 4.1（Dedekind 判据）
> 设 $p$ 为素数，$\bar f = \prod_{i=1}^g\bar g_i^{e_i}$ 是 ${\mathbb{F}}_p[x]$ 中的分解（$\bar g_i$ 互异、首一、不可约），$g_i \in {\mathbb{Z}}[x]$ 为首一提升，$F = \bigl(f - \prod_ig_i^{e_i}\bigr)/p \in {\mathbb{Z}}[x]$。则 ${\mathbb{Z}}[\alpha]$ 是 $p$-极大的当且仅当不存在 $i$ 使 $e_i \ge 2$ 且 $\bar g_i \mid \bar F$。等价地，记 $\bar g = \prod_i\bar g_i$，$\bar h = \prod_i\bar g_i^{e_i - 1}$，条件为 $\gcd(\bar F, \bar g, \bar h) = 1$。

**证明.** 记 ${\mathcal{O}} = {\mathbb{Z}}[\alpha] \cong {\mathbb{Z}}[x]/(f)$，${\mathfrak{m}}_i = (p, g_i(\alpha))$。由 ${\mathcal{O}}/p{\mathcal{O}} \cong {\mathbb{F}}_p[x]/(\bar f)$，${\mathcal{O}}$ 中含 $p$ 的极大理想恰为诸 ${\mathfrak{m}}_i$，剩余域为 $\kappa_i = {\mathbb{F}}_p[x]/(\bar g_i)$。

  **第一步**：$p \nmid N = [{\mathcal{O}}_K : {\mathcal{O}}]$ 当且仅当每个 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 是离散赋值环。若 $p \nmid N$，则 $N \notin {\mathfrak{m}}_i$ 在 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 中可逆，而 $N{\mathcal{O}}_K \subseteq {\mathcal{O}}$，故 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 等于 ${\mathcal{O}}_K$ 在 ${\mathcal{O}} \setminus {\mathfrak{m}}_i$ 处的局部化；后者是 Dedekind 整环的局部化，为 Noether 整闭局部整环且维数为 $1$，由第 1.1 节离散赋值环的等价刻画，它是离散赋值环。反之，令 $T = {\mathbb{Z}} \setminus p{\mathbb{Z}}$，$B = T^{-1}{\mathcal{O}}$。${\mathcal{O}}$ 的非零素理想位于某个素数 $\ell$ 之上，与 $T$ 不交者恰是 $\ell = p$ 的那些，故 $B$ 的极大理想恰为 $T^{-1}{\mathfrak{m}}_i$，$B$ 在其处的局部化是 ${\mathcal{O}}_{{\mathfrak{m}}_i}$。若这些都是离散赋值环，则 $B$ 整闭：若 $x \in K$ 在 $B$ 上整，则 $x$ 在每个 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 上整，而离散赋值环整闭，故 $x \in \bigcap_i{\mathcal{O}}_{{\mathfrak{m}}_i}$；整环等于它在全部极大理想处的局部化之交，故 $x \in B$。每个 $\beta \in {\mathcal{O}}_K$ 在 ${\mathbb{Z}} \subseteq B$ 上整，故 $\beta \in B$，即有 $t \in T$ 使 $t\beta \in {\mathcal{O}}$。于是有限群 ${\mathcal{O}}_K/{\mathcal{O}}$ 没有 $p$ 阶元，$p \nmid N$。

  **第二步**：令 $Q_i = \prod_{j \ne i}g_j^{e_j}$，则 $f = g_i^{e_i}Q_i + pF$，于是 $g_i(\alpha)^{e_i}Q_i(\alpha) = -pF(\alpha)$。$\bar g_i \nmid \bar Q_i$，故 $Q_i(\alpha) \notin {\mathfrak{m}}_i$，在 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 中可逆。若 $e_i = 1$，则 $g_i(\alpha) \in p{\mathcal{O}}_{{\mathfrak{m}}_i}$，${\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i} = (p)$。若 $e_i \ge 2$ 而 $\bar g_i \nmid \bar F$，则 $F(\alpha)$ 可逆，$p \in g_i(\alpha){\mathcal{O}}_{{\mathfrak{m}}_i}$，${\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i} = (g_i(\alpha))$。两种情形极大理想都是主理想，${\mathcal{O}}_{{\mathfrak{m}}_i}$ 是离散赋值环。设 $e_i \ge 2$ 且 $\bar g_i \mid \bar F$。在 ${\mathbb{Z}}[x]$ 中令 ${\mathfrak{n}} = (p^2, pg_i, g_i^2)$；由 $F \in (p, g_i)$ 得 $f \in {\mathfrak{n}}$，故 ${\mathfrak{m}}_i/{\mathfrak{m}}_i^2 \cong (p, g_i)/{\mathfrak{n}}$。映射 $\kappa_i^2 \to (p, g_i)/{\mathfrak{n}}$，$(\bar a, \bar b) \mapsto pa + g_ib$ 定义良好且满。它是单射：若 $pa + g_ib \in {\mathfrak{n}}$，模 $p$ 得 $\bar g_i^2 \mid \bar g_i\bar b$，故 $b \in (p, g_i)$，$g_ib \in {\mathfrak{n}}$；再由 $pa = p^2u + pg_iv + g_i^2w$ 模 $p$ 得 $p \mid w$，两边除以 $p$ 得 $a \in (p, g_i)$。局部化不改变 $\kappa_i$-线性空间 ${\mathfrak{m}}_i/{\mathfrak{m}}_i^2$，于是 $\dim_{\kappa_i}{\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i}/{\mathfrak{m}}_i^2{\mathcal{O}}_{{\mathfrak{m}}_i} = 2$，${\mathcal{O}}_{{\mathfrak{m}}_i}$ 不是离散赋值环。

  合并两步即得判据。$\bar g_i$ 整除 $\gcd(\bar g, \bar h)$ 当且仅当 $e_i \ge 2$，且 $\prod_ig_i^{e_i}$ 恰是 $\bar g\bar h$ 的提升，故两种表述等价。 $\blacksquare$

> **注 4.2（扩大序与 Round 2 算法）**：
  判据不成立时，记 $\bar T = \gcd(\bar F, \bar g, \bar h)$，$U \in {\mathbb{Z}}[x]$ 为 $\bar f/\bar T$ 的提升，则 ${\mathcal{O}}' = {\mathbb{Z}}[\alpha] + p^{-1}U(\alpha){\mathbb{Z}}[\alpha]$ 是序，$[{\mathcal{O}}' : {\mathbb{Z}}[\alpha]] = p^{\deg\bar T}$（证明从略）。对一般的序 ${\mathcal{O}}$，令 $I_p = \{x \in {\mathcal{O}} : x^m \in p{\mathcal{O}} \text{ 对某个 } m\}$ 为 $p$ 的根理想，${\mathcal{O}}' = \{x \in K : xI_p \subseteq I_p\}$，则 ${\mathcal{O}} \subseteq {\mathcal{O}}' \subseteq p^{-1}{\mathcal{O}}$，且 ${\mathcal{O}}$ 是 $p$-极大的当且仅当 ${\mathcal{O}}' = {\mathcal{O}}$（Pohst–Zassenhaus）。证明要点：$p \in I_p$ 给出 $p{\mathcal{O}}' \subseteq {\mathcal{O}}$；行列式技巧给出 ${\mathcal{O}}' \subseteq {\mathcal{O}}_K$；若 ${\mathcal{O}}$ 是 $p$-极大的，则 ${\mathcal{O}}'/{\mathcal{O}}$ 是 ${\mathcal{O}}_K/{\mathcal{O}}$ 中被 $p$ 零化的子群，只能为零。反之若 ${\mathcal{O}}$ 不是 $p$-极大的，取 $\beta \in {\mathcal{O}}_K \setminus {\mathcal{O}}$ 使 $p\beta \in {\mathcal{O}}$；$I_p/p{\mathcal{O}}$ 是有限环 ${\mathcal{O}}/p{\mathcal{O}}$ 的诣零根，故 $I_p^j \subseteq p{\mathcal{O}}$ 对充分大的 $j$ 成立，取使 $\beta I_p^j \subseteq {\mathcal{O}}$ 的最小 $j \ge 1$，则 $\beta I_p^{j-1}$ 中不属于 ${\mathcal{O}}$ 的元素 $\gamma$ 满足 $\gamma I_p \subseteq {\mathcal{O}}$，且 $\gamma I_p$ 中元素的幂落在 $p{\mathcal{O}}_K \cap {\mathcal{O}}$ 中。由 Lying over 定理（卷四·第 9.2 节），${\mathcal{O}}$ 的每个含 $p$ 的素理想都是 ${\mathcal{O}}_K$ 的某个素理想与 ${\mathcal{O}}$ 之交，从而包含 $p{\mathcal{O}}_K \cap {\mathcal{O}}$；所以 $p{\mathcal{O}}_K \cap {\mathcal{O}} \subseteq I_p$，于是 $\gamma I_p \subseteq I_p$，$\gamma \in {\mathcal{O}}' \setminus {\mathcal{O}}$。反复以 ${\mathcal{O}}'$ 代替 ${\mathcal{O}}$ 便得到 $p$-极大序，再对 $\operatorname{disc}(f)$ 的每个平方因子素数执行一遍，得到 ${\mathcal{O}}_K$ 的整基；经 Hermite 标准形，整基可取成三角形状 $\omega_i = \bigl(\sum_{j \le i}a_{ij}\alpha^{j-1}\bigr)/N_i$，$a_{ij}, N_i \in {\mathbb{Z}}$。整个算法中通常最费时的一步是分解 $\operatorname{disc}(f)$ 以找出其平方因子。

> [!NOTE] 定义 4.3（行 Hermite 标准形）
> 设 $H = (h_{ij}) \in {\mathbb{Z}}^{m \times n}$ 的秩为 $r$。称 $H$ 处于**行 Hermite 标准形**（row Hermite normal form，HNF），若：(1) 前 $r$ 行非零，后 $m - r$ 行为零；(2) 记第 $i$ 行首个非零元所在列为 $j_i$（$1 \le i \le r$），则主元列严格递增 $1 \le j_1 < j_2 < \cdots < j_r \le n$，且每个主元 $h_{i, j_i} > 0$；(3) 对任意 $1 \le k < i \le r$，主元正上方的元素满足 $0 \le h_{k, j_i} < h_{i, j_i}$。

> [!IMPORTANT] 定理 4.4（Hermite 标准形的存在与唯一）
> 对每个整数矩阵 $A \in {\mathbb{Z}}^{m \times n}$，存在幺模矩阵 $U \in \mathrm{GL}_m({\mathbb{Z}})$ 使 $H = UA$ 处于行 Hermite 标准形，且 $H$ 仅由行格 $L \coloneqq {\mathbb{Z}}^m A \subseteq {\mathbb{Z}}^n$ 唯一确定。特别地：
>
> 1. 当 $\operatorname{rank} A = n$ 时，$H$ 的前 $n$ 行构成上三角方阵，给出 $L$ 的规范 ${\mathbb{Z}}$-基，且指数 $[{\mathbb{Z}}^n : L] = \prod_{j=1}^n h_{jj}$；
> 2. 任意向量 $v \in {\mathbb{Z}}^n$ 属于 $L$，当且仅当按 $i = 1, \dots, r$ 依次以主元 $h_{i, j_i}$ 对 $v$ 作整除消去时每次均整除且最终余向量为零。

**证明.** **存在**。对主元行 $i = 1, \dots, r$ 依次作 $\mathrm{GL}_m({\mathbb{Z}})$ 中的初等整行变换（换行、某行取负、一行的整数倍加到另一行）：在第 $i, \dots, m$ 行中取最左边的非零列 $j_i$；只要该列在 $i, \dots, m$ 行中有至少两个非零元，便取绝对值最小的正元素所在行，用带余除法消去其余行的该列分量，使最小正绝对值严格下降，有限步后仅剩一个非零元，换至第 $i$ 行并化正。随后对每个 $k < i$ 从第 $k$ 行减去 $\lfloor h_{k, j_i}/h_{i, j_i} \rfloor$ 倍第 $i$ 行，使 $0 \le h_{k, j_i} < h_{i, j_i}$；因 $h_{i, j} = 0$（$j < j_i$），这一步不破坏已约化的前序主元列。

  **唯一**。设 $H, H'$ 为行格同为 $L$ 的两个行 Hermite 标准形，其秩必相等。记 $H_1, \dots, H_r$ 为 $H$ 的非零行。对非零向量 $w = \sum_{s=1}^r c_s H_s \in L$，取最小下标 $i_0$ 使 $c_{i_0} \ne 0$，则 $w$ 的首个非零坐标必在第 $j_{i_0}$ 列且为 $c_{i_0} h_{i_0, j_{i_0}}$。由此，全体非零向量 $w \in L$ 的首非零列指标集合恰为 $\{j_1, \dots, j_r\}$，故 $H$ 与 $H'$ 的主元列完全一致；且对每个 $i$，令 $L_{j_i} \coloneqq \{w \in L : w_1 = \cdots = w_{j_i - 1} = 0\}$，则 $h_{i, j_i} = \min\{w_{j_i} > 0 : w \in L_{j_i}\} = h'_{i, j_i}$。再对 $i = r, r - 1, \dots, 1$ 逆向归纳证明 $H_i = H'_i$：设 $t > i$ 时已有 $H_t = H'_t$。由于 $H_i - H'_i \in L_{j_i}$ 且其第 $j_i$ 坐标为零，可写 $H_i - H'_i = \sum_{t = i+1}^r c_t H_t$（$c_t \in {\mathbb{Z}}$）。若系数不全为零，取最小下标 $t_0 > i$ 使 $c_{t_0} \ne 0$，比较第 $j_{t_0}$ 坐标得 $h_{i, j_{t_0}} - h'_{i, j_{t_0}} = c_{t_0} h_{t_0, j_{t_0}}$，但 $|h_{i, j_{t_0}} - h'_{i, j_{t_0}}| < h_{t_0, j_{t_0}}$，矛盾。故 $H_i = H'_i$。最后，(1)(2) 由上三角基与首非零坐标刻画直接得出。 $\blacksquare$

在矩阵消元中，朴素的整行变换可能引起中间系数指数膨胀；当已知满秩格指数的正整数倍数 $D$（例如数域序算法中的 $D = |\operatorname{disc}(f)|$）时，在模 $D$ 意义下执行消元（模行列式 HNF 算法），即可在关于 $m, n$ 与输入位长的多项式时间内算出 $H$，并给出注记注 4.2 中的三角整基。

#### 例 4.5（Dedekind 的三次域）

  $f = x^3 + x^2 - 2x + 8$，$\operatorname{disc}(f) = -2012 = -2^2\cdot503$，只需检查 $p = 2$。$\bar f = x^2(x + 1)$，取 $g_1 = x$（$e_1 = 2$），$g_2 = x + 1$，$f - x^2(x + 1) = -2x + 8$，$F = -x + 4$，$\bar F = x$ 被 $\bar g_1$ 整除，故 $2 \mid [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$。$\bar T = x$，$U = x^2 + x$，$\beta = (\alpha^2 + \alpha)/2 \in {\mathcal{O}}_K$，其极小多项式为 $x^3 - 2x^2 + 3x - 10$。${\mathbb{Z}} + {\mathbb{Z}}\alpha + {\mathbb{Z}}\beta$ 的判别式为 $-2012/4 = -503$，无平方因子，故它就是 ${\mathcal{O}}_K$，$d_K = -503$。对二次域 ${\mathbb{Q}}(\sqrt d)$，同样的计算表明 ${\mathbb{Z}}[\sqrt d]$ 是 $2$-极大的当且仅当 $d \not\equiv 1 \pmod 4$，与第 1.1 节一致。

### 4.1.2 范数、迹、结式与素理想分解

$f = x^n + a_1x^{n-1} + \cdots + a_n$ 的**友矩阵**（companion matrix）$C_f$ 是乘以 $\alpha$ 在基 $1, \alpha, \dots, \alpha^{n-1}$ 下的矩阵：前 $n - 1$ 列为 $e_2, \dots, e_n$，最后一列为 $(-a_n, \dots, -a_1)^\top$。

> [!IMPORTANT] 命题 4.6（范数、迹与判别式的计算）
> 设 $g \in {\mathbb{Q}}[x]$，$\beta = g(\alpha)$，$\alpha_1, \dots, \alpha_n$ 为 $f$ 在 ${\mathbb{C}}$ 中的根。则 $\beta$ 的乘法矩阵为 $g(C_f)$，且
>
> $$
> \operatorname{N}_{K/{\mathbb{Q}}}(\beta) = \det g(C_f) = \operatorname{Res}(f, g), \quad \operatorname{Tr}_{K/{\mathbb{Q}}}(\beta) = \operatorname{tr} g(C_f),
> $$
>
>   $\operatorname{disc}(f) = (-1)^{n(n-1)/2}\operatorname{Res}(f, f')$。若 $g \equiv g_1 \pmod f$，则 $\operatorname{Res}(f, g) = \operatorname{Res}(f, g_1)$。

**证明.** $m_{g(\alpha)} = g(m_\alpha)$ 的矩阵为 $g(C_f)$。$C_f$ 的特征多项式是 $f$，在 ${\mathbb{C}}$ 上可三角化，对角元为 $\alpha_i$，故 $g(C_f)$ 可三角化，对角元为 $g(\alpha_i)$，于是行列式与迹分别为 $\prod_ig(\alpha_i)$ 与 $\sum_ig(\alpha_i)$；由卷四·第 17.2 节结式引理 与 $f$ 首一，$\prod_ig(\alpha_i) = \operatorname{Res}(f, g)$，最后一句随之成立。又 $f'(\alpha_i) = \prod_{j \ne i}(\alpha_i - \alpha_j)$，故

$$
\textstyle\operatorname{disc}(f) = \prod_{i<j}(\alpha_i - \alpha_j)^2 = (-1)^{\frac{n(n-1)}{2}}\prod_if'(\alpha_i).
$$ $\blacksquare$

于是范数与判别式可以完全在 ${\mathbb{Q}}$ 中计算，过程与 Euclid 算法相同：对首项系数为 $a_l$ 的 $f$ 与 $r = g \bmod f \ne 0$，由卷四·第 17.2 节结式引理 得 $\operatorname{Res}(f, g) = a_l^{\deg g - \deg r}\operatorname{Res}(f, r)$；交换两个多项式的位置相当于交换 Sylvester 矩阵的两组列，$\operatorname{Res}(g, f) = (-1)^{\deg f\deg g}\operatorname{Res}(f, g)$。例如 $f = x^3 + ax + b$ 时 $\operatorname{disc}(f) = -4a^3 - 27b^2$。对 $f = x^3 - x - 1$，$\operatorname{disc}(f) = -23$ 无平方因子，${\mathcal{O}}_K = {\mathbb{Z}}[\alpha]$；$\operatorname{N}(1 + \alpha) = \operatorname{Res}(f, x + 1) = -f(-1) = 1$，$1 + \alpha = \alpha^3$ 是单位。

**素理想分解。**确定 ${\mathbb{Z}}[\alpha]$ 是 $p$-极大之后（定理 4.1），在 ${\mathbb{F}}_p[x]$ 中分解 $\bar f = \prod_i\bar g_i^{e_i}$，由第 1.2 节的 Dedekind–Kummer 定理，$p{\mathcal{O}}_K = \prod_i(p, g_i(\alpha))^{e_i}$，剩余次数为 $\deg g_i$。$p$ 整除指数时，设 $p{\mathcal{O}}_K = \prod_i{\mathfrak{P}}_i^{e_i}$，改为在整基下计算有限维 ${\mathbb{F}}_p$-代数 ${\mathcal{O}}_K/p{\mathcal{O}}_K \cong \prod_i{\mathcal{O}}_K/{\mathfrak{P}}_i^{e_i}$：它的诣零根非零当且仅当 $p$ 分歧；模去诣零根后的约化代数同构于 $\prod_i{\mathcal{O}}_K/{\mathfrak{P}}_i$，是有限域之积，其各因子可用下一小节 Berlekamp 方法中的子代数 $\{h : h^p = h\}$ 分开。于是素理想分解的核心是有限域上的多项式分解。

#### 例 4.7（判别式相同的两个三次域）

  $f_1 = x^3 + 10x + 1$ 与 $f_2 = x^3 - 8x + 15$ 的判别式都是 $-4027$（素数），两者的根生成的域 $K_1, K_2$ 都有 ${\mathcal{O}}_{K_i} = {\mathbb{Z}}[\alpha_i]$，$d_{K_i} = -4027$。模 $17$：$f_1$ 不可约，而 $f_2 \equiv (x + 4)(x + 6)(x + 7)$。故 $17$ 在 $K_1$ 中惯性、在 $K_2$ 中完全分裂，两个域不同构：次数与判别式不是数域的完全不变量。模 $4027$ 两者都形如（一次）$\cdot$（一次）$^2$，例如 $f_1 \equiv (x - 403)(x - 1812)^2$，与 $4027 \mid d_K$ 时分歧相符。

同样的模 $p$ 分解也用于计算 Galois 群：若 $p \nmid \operatorname{disc}(f)$，$\bar f$ 的不可约因子次数给出 Galois 群中某个元素在根集上的轮换型（卷四·第 8.1 节）。例如 $x^5 - x - 1$（判别式 $2869 = 19\cdot151$）模 $2$ 分解为 $(x^2 + x + 1)(x^3 + x^2 + 1)$、模 $3$ 不可约。后者说明它在 ${\mathbb{Q}}$ 上不可约，Galois 群在 $5$ 个根上传递并含 $5$-轮换；前者给出 $(2, 3)$ 型元素，其立方是对换。素数次传递置换群含对换时必为全对称群，故 Galois 群为 $S_5$。

> [!WARNING] $p$ 整除指数时，$f$ 模 $p$ 的分解不反映 $p$ 的分解
> 在例 4.5 的域中 $\bar f = x^2(x + 1)$ 有重因子，若照搬 Dedekind–Kummer 定理会得出“$2$ 分歧”。但 $2 \nmid d_K = -503$，$2$ 不分歧。事实上，在整基 $1, \alpha, \beta$ 下 $\alpha^2 = -\alpha + 2\beta$，$\alpha\beta = \alpha - 4$，$\beta^2 = \beta - 2\alpha - 2$，模 $2$ 后 $\bar\alpha^2 = \bar\alpha$，$\bar\beta^2 = \bar\beta$，$\bar\alpha\bar\beta = \bar\alpha$，${\mathcal{O}}_K/2{\mathcal{O}}_K$ 的 $8$ 个元素都是幂等元，故 ${\mathcal{O}}_K/2{\mathcal{O}}_K \cong {\mathbb{F}}_2^3$，$2$ 完全分裂为三个剩余次数为 $1$ 的素理想。更进一步，对任何生成 $K$ 的 $\gamma \in {\mathcal{O}}_K$，若 $2 \nmid [{\mathcal{O}}_K : {\mathbb{Z}}[\gamma]]$，Dedekind–Kummer 定理要求 $\gamma$ 的极小多项式模 $2$ 有三个互异的一次因子，而 ${\mathbb{F}}_2[x]$ 中只有 $x$ 与 $x + 1$ 两个首一一次多项式；所以 $2$ 整除每个 $[{\mathcal{O}}_K : {\mathbb{Z}}[\gamma]]$，${\mathcal{O}}_K$ 不是单生成的（第 1.2 节对同一个域有相同的讨论）。障碍由指数 $[{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$ 度量，正确的对象是 ${\mathbb{F}}_p$-代数 ${\mathcal{O}}_K/p{\mathcal{O}}_K$，而不是 $\bar f$。

## 4.2 LLL 多项式时间分解算法

为了消除步骤 (iv) 的指数重组瓶颈，Lenstra–Lenstra–Lovász 利用格基约化（第 6 章）将因子重组转化为低维格中的短向量搜索。对 $u = \sum_j u_j x^j \in {\mathbb{Z}}[x]$，记其 Euclid 范数 $\|u\|_2 \coloneqq \bigl(\sum_j u_j^2\bigr)^{1/2}$。由 Landau–Mignotte 不等式，若 $g \in {\mathbb{Z}}[x]$ 整除 $f \in {\mathbb{Z}}[x]$ 且 $\deg g = s$，则 $\|g\|_2 \le 2^s \|f\|_2$。

> [!IMPORTANT] 定理 4.8（${\mathbb{Z}}[x]$ 上的 LLL 多项式时间分解）
> 设 $f \in {\mathbb{Z}}[x]$ 为 $n$ 次本原无平方多项式（$n \ge 2$），首项系数为 $a_n > 0$，素数 $p \nmid a_n\operatorname{disc}(f)$。设 $\bar h \in {\mathbb{F}}_p[x]$ 为 $\bar f$ 的一个 $d$ 次首一不可约因子（$d < n$），$h_k \in {\mathbb{Z}}[x]$ 是其按卷四·第 17.3 节 Hensel 提升定理 提升至模 $p^k$ 的首一因子（$h_k \mid f \pmod{p^k}$），其中 $k$ 取使
>
> $$
> p^{kd} > 2^{5n^2/2}\|f\|_2^{2n}
> $$
>
>   成立的最小正整数。对每个试探次数 $m \in \{d, d + 1, \dots, n - 1\}$，在 ${\mathbb{Z}}[x]_{\le m} \cong {\mathbb{Z}}^{m+1}$ 中定义满秩格
>
> $$
> L_m \coloneqq \{u \in {\mathbb{Z}}[x] : \deg u \le m,\ h_k \mid u \pmod{p^k}\},
> $$
>
>   其一组显式 ${\mathbb{Z}}$-基为 $\{p^k, p^k x, \dots, p^k x^{d-1}, h_k, xh_k, \dots, x^{m-d}h_k\}$。按 $m = d, d + 1, \dots, n - 1$ 递增对 $L_m$ 运行 LLL 格基约化并取首基向量 $b_1$：
>
> 1. 若存在首次使 $(2^n\|f\|_2)^m \|b_1\|_2^n < p^{kd}$ 成立的 $m$，则 $b_1$ 的本原部分 $\pm g_0$ 恰是 $f$ 在 ${\mathbb{Z}}[x]$ 中满足 $\bar h \mid \bar g_0$ 的唯一本原不可约因子，且 $\deg g_0 = m$；
> 2. 若对一切 $m < n$ 上述不等式皆不成立，则 $f$ 在 ${\mathbb{Z}}[x]$ 中不可约。
>
>   反复提取不可约因子，即可在关于 $n$ 与 $\log\|f\|_2$ 的确定性多项式时间内完成 $f$ 在 ${\mathbb{Z}}[x]$ 中的完全分解。

**证明.** 因 $h_k$ 首一且次数为 $d$，每个 $u \in {\mathbb{Z}}[x]_{\le m}$ 在 ${\mathbb{Z}}[x]$ 中唯一地写为 $u = q h_k + r$（$\deg q \le m - d$，$\deg r < d$），于是 $h_k \mid u \pmod{p^k}$ 当且仅当 $p^k \mid r$，这证明给定集合确为 $L_m$ 的 ${\mathbb{Z}}$-基。

  因 $\bar f$ 无平方因子，$f$ 在 ${\mathbb{Z}}[x]$ 中恰有一个本原不可约因子 $g_0$ 满足 $\bar h \mid \bar g_0$；由 Hensel 提升的唯一性有 $h_k \mid g_0 \pmod{p^k}$。记 $s = \deg g_0 \in [d, n]$，由 Landau–Mignotte 界得 $\|g_0\|_2 \le 2^s \|f\|_2 \le 2^n \|f\|_2$。我们先证关键断言：对任意非零 $u \in L_m$，若 $\|g_0\|_2^m \|u\|_2^s < p^{kd}$，则必有 $g_0 \mid u$。反设 $g_0 \nmid u$，因 $g_0$ 本原不可约，故 $\gcd(g_0, u) = 1$。记 $m' = \deg u \le m$，由卷四·第 17.2 节结式引理 知结式 $\operatorname{Res}(g_0, u) \in {\mathbb{Z}}$ 非零。考虑 Sylvester 线性映射 $\varphi : {\mathbb{Z}}[x]_{<m'} \times {\mathbb{Z}}[x]_{<s} \to {\mathbb{Z}}[x]_{<s+m'}$，$(A, B) \mapsto A g_0 + B u$，其像在 ${\mathbb{Z}}[x]_{<s+m'}$ 中的指数等于 $|\det\varphi| = |\operatorname{Res}(g_0, u)|$。因 $s + m' \ge s \ge d$，自然商映射 $\pi : {\mathbb{Z}}[x]_{<s+m'} \to ({\mathbb{Z}}/p^k{\mathbb{Z}})[x]/(h_k)$ 是满射，且像环的阶为 $p^{kd}$；又因 $h_k$ 模 $p^k$ 同时整除 $g_0$ 与 $u$，故 $\operatorname{im}(\varphi) \subseteq \operatorname{ker}(\pi)$，从而 $p^{kd} \mid |\operatorname{Res}(g_0, u)|$。另一方面，对 Sylvester 矩阵的列应用 Hadamard 不等式（由列向量的 Gram–Schmidt 正交化即得）给出

$$
p^{kd} \le |\operatorname{Res}(g_0, u)| \le \|g_0\|_2^{m'} \|u\|_2^s \le \|g_0\|_2^m \|u\|_2^s,
$$

  与假设矛盾，断言得证。

  现在按 $m = d, \dots, n - 1$ 递增检验。当 $m < s$ 时，$\deg b_1 \le m < \deg g_0$，故 $g_0 \nmid b_1$；由断言与 $\|b_1\|_2 \ge 1$ 必有 $(2^n\|f\|_2)^m \|b_1\|_2^n \ge \|g_0\|_2^m \|b_1\|_2^s \ge p^{kd}$，不等式必不成立。当 $s = n$ 时对一切 $m < n$ 均落入此情形，证得 (2)。若 $s < n$，则当 $m = s$ 时 $g_0 \in L_s \setminus \{0\}$；由 $\operatorname{rank} L_s = s + 1$ 及 LLL 约化基的短向量上界（第 6 章）得 $\|b_1\|_2 \le 2^{s/2}\|g_0\|_2 \le 2^{3s/2}\|f\|_2$。于是

$$
\begin{aligned}
    (2^n\|f\|_2)^s \|b_1\|_2^n &\le (2^n\|f\|_2)^{n-1}\bigl(2^{3(n-1)/2}\|f\|_2\bigr)^n \\
    &= 2^{5n(n-1)/2}\|f\|_2^{2n-1} < 2^{5n^2/2}\|f\|_2^{2n} < p^{kd},
  \end{aligned}
$$

  不等式必然成立；由断言推出 $g_0 \mid b_1$。再由 $b_1 \ne 0$ 且 $\deg b_1 \le s = \deg g_0$，知 $b_1$ 是 $g_0$ 的非零整数倍，其本原部分恰为 $\pm g_0$，证得 (1)。最后，因 $|\operatorname{disc}(f)| \le n^n\|f\|_2^{2n-2}$，最小素数 $p \nmid a_n\operatorname{disc}(f)$ 满足 $p = O(n\log(n\|f\|_2))$，故在 ${\mathbb{F}}_p[x]$ 上用 Berlekamp 算法分解、Hensel 提升至 $k = O(n^2 + n\log\|f\|_2)$ 以及至多 $n$ 次 LLL 约化的总位运算数均为 $n$ 与 $\log\|f\|_2$ 的确定性多项式。 $\blacksquare$

## 本章习题

1. **4.1** **[进阶]**
    设 $\alpha = \sqrt[3]{2}$，$K = {\mathbb{Q}}(\alpha)$，$f = x^3 - 2$。(a) 计算 $\operatorname{disc}(f)$，用 Dedekind 判据证明 ${\mathbb{Z}}[\alpha]$ 是 $2$-极大与 $3$-极大的，从而 ${\mathcal{O}}_K = {\mathbb{Z}}[\alpha]$，$d_K = -108$。(b) 用友矩阵证明 $\operatorname{N}_{K/{\mathbb{Q}}}(a + b\alpha + c\alpha^2) = a^3 + 2b^3 + 4c^3 - 6abc$；由此说明 $(1 + \alpha)$ 是范数为 $3$ 的素理想，且 $3{\mathcal{O}}_K = (1 + \alpha)^3$。(c) 求 $2$、$5$、$31$ 在 ${\mathcal{O}}_K$ 中的素理想分解。
