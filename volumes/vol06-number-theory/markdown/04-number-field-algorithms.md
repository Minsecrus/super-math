# 第 4 章 数域算术与多项式时间分解

> [!TIP] 从整环理论到可计算数域
> 承接第 1 章 Dedekind 整环与第 6 章 LLL 格基约简，本章建立代数数域中的四套核心算法工具：
>
> 1. 以 Dedekind 判据与 Pohst–Zassenhaus Round 2 算法构造 $p$-极大序，并借助行 Hermite 标准形（HNF）生成规范三角整基；
> 2. 利用友矩阵与 Sylvester 结式在有理数域内精确计算范数、迹、判别式（含 Hadamard 上界）及非指数素数上的素理想分解；
> 3. 证明 Landau–Mignotte 因子系数界，进而以 LLL 格基约化彻底消除 Zassenhaus 因子重组的指数瓶颈，实现 ${\mathbb{Z}}[x]$ 上的确定性多项式时间分解；
> 4. 以 Python（NumPy / SymPy）代码验证行 HNF、Dedekind 判据、三次域整基扩大与素理想分解。
>
> 有限域多项式分解与 Hensel 提升本身见卷四第 17 章。

## 4.1 整基、$p$-极大性、Dedekind 判据与 Hermite 标准形

本节设 $K = {\mathbb{Q}}(\alpha)$ 为 $n$ 次数域，$\alpha \in {\mathcal{O}}_K$ 的极小多项式为首一的 $f \in {\mathbb{Z}}[x]$，算法的输入就是 $f$。由第 1.1 节，

$$
\operatorname{disc}(f) = D(1, \alpha, \dots, \alpha^{n-1}) = [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]^2\,d_K. \tag{4.1}
$$

${\mathcal{O}}_K$ 中作为 ${\mathbb{Z}}$-模秩为 $n$ 的子环称为**序**（order），例如 ${\mathbb{Z}}[\alpha]$。称序 ${\mathcal{O}}$ 是 **$p$-极大的**（$p$-maximal），若 $p \nmid [{\mathcal{O}}_K : {\mathcal{O}}]$。由 (4.1)，只有满足 $p^2 \mid \operatorname{disc}(f)$ 的素数 $p$ 可能整除指数，对其余素数 ${\mathbb{Z}}[\alpha]$ 自动是 $p$-极大的。

> [!IMPORTANT] 定理 4.1（Dedekind 判据）
> 设 $p$ 为素数，$\bar f = \prod_{i=1}^g\bar g_i^{e_i}$ 是 ${\mathbb{F}}_p[x]$ 中的分解（$\bar g_i$ 互异、首一、不可约），$g_i \in {\mathbb{Z}}[x]$ 为首一提升，$F = \bigl(f - \prod_ig_i^{e_i}\bigr)/p \in {\mathbb{Z}}[x]$。则 ${\mathbb{Z}}[\alpha]$ 是 $p$-极大的当且仅当不存在 $i$ 使 $e_i \ge 2$ 且 $\bar g_i \mid \bar F$。等价地，记 $\bar g = \prod_i\bar g_i$，$\bar h = \prod_i\bar g_i^{e_i - 1}$，条件为 $\gcd(\bar F, \bar g, \bar h) = 1$。

**证明.** 记 ${\mathcal{O}} = {\mathbb{Z}}[\alpha] \cong {\mathbb{Z}}[x]/(f)$，${\mathfrak{m}}_i = (p, g_i(\alpha))$。由 ${\mathcal{O}}/p{\mathcal{O}} \cong {\mathbb{F}}_p[x]/(\bar f)$，${\mathcal{O}}$ 中含 $p$ 的极大理想恰为诸 ${\mathfrak{m}}_i$，剩余域为 $\kappa_i = {\mathbb{F}}_p[x]/(\bar g_i)$。

  **第一步**：$p \nmid N = [{\mathcal{O}}_K : {\mathcal{O}}]$ 当且仅当每个 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 是离散赋值环。若 $p \nmid N$，则 $N \notin {\mathfrak{m}}_i$ 在 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 中可逆，而 $N{\mathcal{O}}_K \subseteq {\mathcal{O}}$，故 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 等于 ${\mathcal{O}}_K$ 在 ${\mathcal{O}} \setminus {\mathfrak{m}}_i$ 处的局部化；后者是 Dedekind 整环的局部化，为 Noether 整闭局部整环且维数为 $1$，由第 1.1 节离散赋值环的等价刻画，它是离散赋值环。反之，令 $T = {\mathbb{Z}} \setminus p{\mathbb{Z}}$，$B = T^{-1}{\mathcal{O}}$。${\mathcal{O}}$ 的非零素理想位于某个素数 $\ell$ 之上，与 $T$ 不交者恰是 $\ell = p$ 的那些，故 $B$ 的极大理想恰为 $T^{-1}{\mathfrak{m}}_i$，$B$ 在其处的局部化是 ${\mathcal{O}}_{{\mathfrak{m}}_i}$。若这些都是离散赋值环，则 $B$ 整闭：若 $x \in K$ 在 $B$ 上整，则 $x$ 在每个 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 上整，而离散赋值环整闭，故 $x \in \bigcap_i{\mathcal{O}}_{{\mathfrak{m}}_i}$；整环等于它在全部极大理想处的局部化之交，故 $x \in B$。每个 $\beta \in {\mathcal{O}}_K$ 在 ${\mathbb{Z}} \subseteq B$ 上整，故 $\beta \in B$，即有 $t \in T$ 使 $t\beta \in {\mathcal{O}}$。于是有限群 ${\mathcal{O}}_K/{\mathcal{O}}$ 没有 $p$ 阶元，$p \nmid N$。

  **第二步**：令 $Q_i = \prod_{j \ne i}g_j^{e_j}$，则 $f = g_i^{e_i}Q_i + pF$，于是 $g_i(\alpha)^{e_i}Q_i(\alpha) = -pF(\alpha)$。$\bar g_i \nmid \bar Q_i$，故 $Q_i(\alpha) \notin {\mathfrak{m}}_i$，在 ${\mathcal{O}}_{{\mathfrak{m}}_i}$ 中可逆。若 $e_i = 1$，则 $g_i(\alpha) \in p{\mathcal{O}}_{{\mathfrak{m}}_i}$，${\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i} = (p)$。若 $e_i \ge 2$ 而 $\bar g_i \nmid \bar F$，则 $F(\alpha)$ 可逆，$p \in g_i(\alpha){\mathcal{O}}_{{\mathfrak{m}}_i}$，${\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i} = (g_i(\alpha))$。两种情形极大理想都是主理想，${\mathcal{O}}_{{\mathfrak{m}}_i}$ 是离散赋值环。设 $e_i \ge 2$ 且 $\bar g_i \mid \bar F$。在 ${\mathbb{Z}}[x]$ 中令 ${\mathfrak{n}} = (p^2, pg_i, g_i^2)$；由 $F \in (p, g_i)$ 得 $f \in {\mathfrak{n}}$，故 ${\mathfrak{m}}_i/{\mathfrak{m}}_i^2 \cong (p, g_i)/{\mathfrak{n}}$。映射 $\kappa_i^2 \to (p, g_i)/{\mathfrak{n}}$，$(\bar a, \bar b) \mapsto pa + g_ib$ 定义良好且满。它是单射：若 $pa + g_ib \in {\mathfrak{n}}$，模 $p$ 得 $\bar g_i^2 \mid \bar g_i\bar b$，故 $b \in (p, g_i)$，$g_ib \in {\mathfrak{n}}$；再由 $pa = p^2u + pg_iv + g_i^2w$ 模 $p$ 得 $p \mid w$，两边除以 $p$ 得 $a \in (p, g_i)$。局部化不改变 $\kappa_i$-线性空间 ${\mathfrak{m}}_i/{\mathfrak{m}}_i^2$，于是 $\dim_{\kappa_i}{\mathfrak{m}}_i{\mathcal{O}}_{{\mathfrak{m}}_i}/{\mathfrak{m}}_i^2{\mathcal{O}}_{{\mathfrak{m}}_i} = 2$，${\mathcal{O}}_{{\mathfrak{m}}_i}$ 不是离散赋值环。

  合并两步即得判据。$\bar g_i$ 整除 $\gcd(\bar g, \bar h)$ 当且仅当 $e_i \ge 2$，且 $\prod_ig_i^{e_i}$ 恰是 $\bar g\bar h$ 的提升，故两种表述等价。 $\blacksquare$

> [!IMPORTANT] 命题 4.2（Pohst–Zassenhaus 根理想扩大定理（Round 2 核心））
> 设 ${\mathcal{O}} \subseteq {\mathcal{O}}_K$ 为任意序，$p$ 为素数。定义 $p{\mathcal{O}}$ 的根理想及其左乘子环（multiplier ring）为
>
> $$
> I_p \coloneqq \{x \in {\mathcal{O}} : \exists m\ge 1,\ x^m \in p{\mathcal{O}}\},
>   \qquad
>   {\mathcal{O}}' \coloneqq \{x \in K : x I_p \subseteq I_p\}.
> $$
>
> 则：(1) ${\mathcal{O}}'$ 是满足 ${\mathcal{O}} \subseteq {\mathcal{O}}' \subseteq {\mathcal{O}}_K \cap p^{-1}{\mathcal{O}}$ 的序；(2) ${\mathcal{O}}$ 是 $p$-极大的当且仅当 ${\mathcal{O}}' = {\mathcal{O}}$；(3) 若 ${\mathcal{O}} \neq {\mathcal{O}}'$，则 $[{\mathcal{O}}' : {\mathcal{O}}] \ge p$ 且 $[{\mathcal{O}}_K : {\mathcal{O}}'] \le [{\mathcal{O}}_K : {\mathcal{O}}]/p$。

**证明.** (1) 因 $I_p$ 是 ${\mathcal{O}}$ 的理想，${\mathcal{O}} \subseteq {\mathcal{O}}'$；因 $p \in I_p$，任意 $x \in {\mathcal{O}}'$ 满足 $px \in I_p \subseteq {\mathcal{O}}$，故 ${\mathcal{O}}' \subseteq p^{-1}{\mathcal{O}}$。又 $I_p$ 是秩为 $n$ 的自由 ${\mathbb{Z}}$-模（因 $p{\mathcal{O}} \subseteq I_p \subseteq {\mathcal{O}}$），每个 $x \in {\mathcal{O}}'$ 通过左乘诱导 ${\mathbb{Z}}$-自同态 $I_p \to I_p$；由 Cayley–Hamilton 定理，$x$ 满足该整数矩阵的首一特征多项式，故 $x \in {\mathcal{O}}_K$。从而 ${\mathcal{O}}'$ 为 ${\mathcal{O}}_K$ 中含 ${\mathcal{O}}$ 的子环，即是一个序。

(2) 若 ${\mathcal{O}}$ 是 $p$-极大的，则 $p \nmid [{\mathcal{O}}_K : {\mathcal{O}}]$；而 ${\mathcal{O}}'/{\mathcal{O}}$ 是 ${\mathcal{O}}_K/{\mathcal{O}}$ 中被 $p$ 零化的子群，其阶必为 $p$ 的幂又整除 $[{\mathcal{O}}_K : {\mathcal{O}}]$，故只能为零，即 ${\mathcal{O}}' = {\mathcal{O}}$。反之设 $p \mid [{\mathcal{O}}_K : {\mathcal{O}}]$，由 Cauchy 定理取 $\beta \in {\mathcal{O}}_K \setminus {\mathcal{O}}$ 使 $p\beta \in {\mathcal{O}}$。注意到 $I_p / p{\mathcal{O}}$ 是有限环 ${\mathcal{O}}/p{\mathcal{O}}$ 的诣零根（由有限个幂零元生成，从而本身幂零），故存在充分大的 $m \ge 1$ 使 $I_p^m \subseteq p{\mathcal{O}}$，于是 $\beta I_p^m \subseteq p\beta{\mathcal{O}} \subseteq {\mathcal{O}}$。取使 $\beta I_p^j \subseteq {\mathcal{O}}$ 的最小整数 $j \ge 1$，由 $\beta \notin {\mathcal{O}}$ 可知 $\beta I_p^{j-1} \not\subseteq {\mathcal{O}}$（约定 $I_p^0 = {\mathcal{O}}$）。选取 $\gamma \in \beta I_p^{j-1} \setminus {\mathcal{O}}$，则 $\gamma I_p \subseteq \beta I_p^j \subseteq {\mathcal{O}}$。另一方面，因 $\gamma \in {\mathcal{O}}_K$，任意 $y \in \gamma I_p \subseteq \gamma{\mathcal{O}}_K \cap {\mathcal{O}}$ 满足 $y^m \in \gamma^m I_p^m \subseteq p{\mathcal{O}}_K \cap {\mathcal{O}}$。由 Lying over 定理（卷四第 9.2 节），${\mathcal{O}}$ 的每个含 $p$ 的素理想均形如 ${\mathfrak{P}} \cap {\mathcal{O}}$（${\mathfrak{P}} \subset {\mathcal{O}}_K$ 素理想且 $p \in {\mathfrak{P}}$），从而包含 $p{\mathcal{O}}_K \cap {\mathcal{O}}$；因根理想等于所有含 $p$ 素理想之交，故 $p{\mathcal{O}}_K \cap {\mathcal{O}} \subseteq I_p$。于是 $y^m \in I_p$，推得 $y \in I_p$。这说明 $\gamma I_p \subseteq I_p$，即 $\gamma \in {\mathcal{O}}' \setminus {\mathcal{O}}$。

(3) 因 ${\mathcal{O}} \subsetneq {\mathcal{O}}' \subseteq p^{-1}{\mathcal{O}}$，商群 ${\mathcal{O}}'/{\mathcal{O}}$ 是非平凡有限 $p$-群，故 $[{\mathcal{O}}' : {\mathcal{O}}] \ge p$。由塔式指数关系 $[{\mathcal{O}}_K : {\mathcal{O}}] = [{\mathcal{O}}_K : {\mathcal{O}}'][{\mathcal{O}}' : {\mathcal{O}}]$ 即得。 $\blacksquare$

> **注 4.3（Round 2 算法实现与三角整基）**：
在判据不成立时，记 $\bar T = \gcd(\bar F, \bar g, \bar h)$，$U \in {\mathbb{Z}}[x]$ 为 $\bar f/\bar T$ 的提升，首步即可直接将 ${\mathbb{Z}}[\alpha]$ 扩大至 ${\mathcal{O}}_1 = {\mathbb{Z}}[\alpha] + p^{-1}U(\alpha){\mathbb{Z}}[\alpha]$（满足 $[{\mathcal{O}}_1 : {\mathbb{Z}}[\alpha]] = p^{\deg\bar T}$）。此后按命题 4.2 计算有限 ${\mathbb{F}}_p$-代数 ${\mathcal{O}}/p{\mathcal{O}}$ 的诣零根（即 Frobenius 核 $\operatorname{ker}(x \mapsto x^{p^e})$，$p^e \ge n$）以确定 $I_p$，并用 ${\mathbb{F}}_p$-线性方程组求出乘子环 ${\mathcal{O}}' / {\mathcal{O}} = \{x \in p^{-1}{\mathcal{O}}/{\mathcal{O}} : x I_p \subseteq I_p\}$，至多迭代 $v_p([{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]])$ 轮即终止于 $p$-极大序。对 $\operatorname{disc}(f)$ 的每个平方因子素数执行一遍后合并即可得 ${\mathcal{O}}_K$ 的整基；计算瓶颈通常是分解 $\operatorname{disc}(f)$ 以找出平方因子。

> [!NOTE] 定义 4.4（行 Hermite 标准形）
> 设 $H = (h_{ij}) \in {\mathbb{Z}}^{m \times n}$ 的秩为 $r$。称 $H$ 处于**行 Hermite 标准形**（row Hermite normal form，HNF），若：(1) 前 $r$ 行非零，后 $m - r$ 行为零；(2) 记第 $i$ 行首个非零元所在列为 $j_i$（$1 \le i \le r$），则主元列严格递增 $1 \le j_1 < j_2 < \cdots < j_r \le n$，且每个主元 $h_{i, j_i} > 0$；(3) 对任意 $1 \le k < i \le r$，主元正上方的元素满足 $0 \le h_{k, j_i} < h_{i, j_i}$。

> [!IMPORTANT] 定理 4.5（Hermite 标准形的存在与唯一）
> 对每个整数矩阵 $A \in {\mathbb{Z}}^{m \times n}$，存在幺模矩阵 $U \in \mathrm{GL}_m({\mathbb{Z}})$ 使 $H = UA$ 处于行 Hermite 标准形，且 $H$ 仅由行格 $L \coloneqq {\mathbb{Z}}^m A \subseteq {\mathbb{Z}}^n$ 唯一确定。特别地：
>
> 1. 当 $\operatorname{rank} A = n$ 时，$H$ 的前 $n$ 行构成上三角方阵，给出 $L$ 的规范 ${\mathbb{Z}}$-基，且指数 $[{\mathbb{Z}}^n : L] = \prod_{j=1}^n h_{jj}$；
> 2. 任意向量 $v \in {\mathbb{Z}}^n$ 属于 $L$，当且仅当按 $i = 1, \dots, r$ 依次以主元 $h_{i, j_i}$ 对 $v$ 作整除消去时每次均整除且最终余向量为零。

**证明.** **存在**。对主元行 $i = 1, \dots, r$ 依次作 $\mathrm{GL}_m({\mathbb{Z}})$ 中的初等整行变换（换行、某行取负、一行的整数倍加到另一行）：在第 $i, \dots, m$ 行中取最左边的非零列 $j_i$；只要该列在 $i, \dots, m$ 行中有至少两个非零元，便取绝对值最小的正元素所在行，用带余除法消去其余行的该列分量，使最小正绝对值严格下降，有限步后仅剩一个非零元，换至第 $i$ 行并化正。随后对每个 $k < i$ 从第 $k$ 行减去 $\lfloor h_{k, j_i}/h_{i, j_i} \rfloor$ 倍第 $i$ 行，使 $0 \le h_{k, j_i} < h_{i, j_i}$；因 $h_{i, j} = 0$（$j < j_i$），这一步不破坏已约化的前序主元列。

  **唯一**。设 $H, H'$ 为行格同为 $L$ 的两个行 Hermite 标准形，其秩必相等。记 $H_1, \dots, H_r$ 为 $H$ 的非零行。对非零向量 $w = \sum_{s=1}^r c_s H_s \in L$，取最小下标 $i_0$ 使 $c_{i_0} \ne 0$，则 $w$ 的首个非零坐标必在第 $j_{i_0}$ 列且为 $c_{i_0} h_{i_0, j_{i_0}}$。由此，全体非零向量 $w \in L$ 的首非零列指标集合恰为 $\{j_1, \dots, j_r\}$，故 $H$ 与 $H'$ 的主元列完全一致；且对每个 $i$，令 $L_{j_i} \coloneqq \{w \in L : w_1 = \cdots = w_{j_i - 1} = 0\}$，则 $h_{i, j_i} = \min\{w_{j_i} > 0 : w \in L_{j_i}\} = h'_{i, j_i}$。再对 $i = r, r - 1, \dots, 1$ 逆向归纳证明 $H_i = H'_i$：设 $t > i$ 时已有 $H_t = H'_t$。由于 $H_i - H'_i \in L_{j_i}$ 且其第 $j_i$ 坐标为零，可写 $H_i - H'_i = \sum_{t = i+1}^r c_t H_t$（$c_t \in {\mathbb{Z}}$）。若系数不全为零，取最小下标 $t_0 > i$ 使 $c_{t_0} \ne 0$，比较第 $j_{t_0}$ 坐标得 $h_{i, j_{t_0}} - h'_{i, j_{t_0}} = c_{t_0} h_{t_0, j_{t_0}}$，但 $|h_{i, j_{t_0}} - h'_{i, j_{t_0}}| < h_{t_0, j_{t_0}}$，矛盾。故 $H_i = H'_i$。最后，(1)(2) 由上三角基与首非零坐标刻画直接得出。 $\blacksquare$

在矩阵消元中，朴素的整行变换可能引起中间系数指数膨胀；当已知满足 $D{\mathbb{Z}}^n \subseteq L$ 的正整数 $D$（如满秩格指数的倍数，或数域序算法中的 $D = |\operatorname{disc}(f)|$）时，在模 $D$ 意义下执行消元（模行列式 HNF 算法），即可在关于 $m, n$ 与输入位长的多项式时间内算出 $H$，并给出三角整基 $\omega_i = (\sum_{j\le i} a_{ij}\alpha^{j-1})/N_i$。

#### 例 4.6（Dedekind 的三次域）

  $f = x^3 + x^2 - 2x + 8$，$\operatorname{disc}(f) = -2012 = -2^2\cdot503$，只需检查 $p = 2$。$\bar f = x^2(x + 1)$，取 $g_1 = x$（$e_1 = 2$），$g_2 = x + 1$，$f - x^2(x + 1) = -2x + 8$，$F = -x + 4$，$\bar F = x$ 被 $\bar g_1$ 整除，故 $2 \mid [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$。$\bar T = x$，$U = x^2 + x$，$\beta = (\alpha^2 + \alpha)/2 \in {\mathcal{O}}_K$，其极小多项式为 $x^3 - 2x^2 + 3x - 10$。${\mathbb{Z}} + {\mathbb{Z}}\alpha + {\mathbb{Z}}\beta$ 的判别式为 $-2012/4 = -503$，无平方因子，故它就是 ${\mathcal{O}}_K$，$d_K = -503$。对二次域 ${\mathbb{Q}}(\sqrt d)$（$d$ 无平方因子），同样的计算表明 ${\mathbb{Z}}[\sqrt d]$ 是 $2$-极大的当且仅当 $d \not\equiv 1 \pmod 4$，与第 1.1 节一致。

## 4.2 范数、迹、结式与素理想分解

$f = x^n + a_1x^{n-1} + \cdots + a_n$ 的**友矩阵**（companion matrix）$C_f$ 是乘以 $\alpha$ 在基 $1, \alpha, \dots, \alpha^{n-1}$ 下的矩阵：前 $n - 1$ 列为 $e_2, \dots, e_n$，最后一列为 $(-a_n, \dots, -a_1)^\top$。

> [!IMPORTANT] 命题 4.7（范数、迹与判别式的计算）
> 设 $g \in {\mathbb{Q}}[x]$，$\beta = g(\alpha)$，$\alpha_1, \dots, \alpha_n$ 为 $f$ 在 ${\mathbb{C}}$ 中的根。则 $\beta$ 的乘法矩阵为 $g(C_f)$，且
>
> $$
> \operatorname{N}_{K/{\mathbb{Q}}}(\beta) = \det g(C_f) = \operatorname{Res}(f, g), \quad \operatorname{Tr}_{K/{\mathbb{Q}}}(\beta) = \operatorname{tr} g(C_f),
> $$
>
>   $\operatorname{disc}(f) = (-1)^{n(n-1)/2}\operatorname{Res}(f, f')$。若 $g \equiv g_1 \pmod f$，则 $\operatorname{Res}(f, g) = \operatorname{Res}(f, g_1)$。

**证明.** $m_{g(\alpha)} = g(m_\alpha)$ 的矩阵为 $g(C_f)$。$C_f$ 的特征多项式是 $f$，在 ${\mathbb{C}}$ 上可三角化，对角元为 $\alpha_i$，故 $g(C_f)$ 可三角化，对角元为 $g(\alpha_i)$，于是行列式与迹分别为 $\prod_ig(\alpha_i)$ 与 $\sum_ig(\alpha_i)$；由卷四第 17.2 节结式引理与 $f$ 首一，$\prod_ig(\alpha_i) = \operatorname{Res}(f, g)$，最后一句随之成立。又 $f'(\alpha_i) = \prod_{j \ne i}(\alpha_i - \alpha_j)$，故

$$
\textstyle\operatorname{disc}(f) = \prod_{i<j}(\alpha_i - \alpha_j)^2 = (-1)^{\frac{n(n-1)}{2}}\prod_if'(\alpha_i).
$$ $\blacksquare$

于是范数与判别式可以完全在 ${\mathbb{Q}}$ 中按 Euclid 算法计算：对首项系数为 $a_l$ 的 $f$ 与 $r = g \bmod f \ne 0$，有 $\operatorname{Res}(f, g) = a_l^{\deg g - \deg r}\operatorname{Res}(f, r)$；交换两个多项式的位置得 $\operatorname{Res}(g, f) = (-1)^{\deg f\deg g}\operatorname{Res}(f, g)$。例如 $f = x^3 + ax + b$ 时 $\operatorname{disc}(f) = -4a^3 - 27b^2$。

> [!IMPORTANT] 引理 4.8（判别式的 Hadamard 系数上界）
> 设 $f(x) = a_n x^n + \cdots + a_0 \in {\mathbb{Z}}[x]$（$n \ge 2, a_n \neq 0$），记 Euclid 范数 $\|f\|_2 \coloneqq \bigl(\sum_{j=0}^n a_j^2\bigr)^{1/2}$。则
>
> $$
> |\operatorname{disc}(f)| \le n^n \|f\|_2^{2n - 2}.
> $$

**证明.** 记 $f(x) = a_n x^n + \cdots + a_0$，$f'(x) = n a_n x^{n-1} + \cdots + a_1$。由 $\operatorname{disc}(f) = (-1)^{n(n-1)/2} a_n^{-1}\operatorname{Res}(f, f')$，写出 $(2n-1)\times(2n-1)$ 阶 Sylvester 矩阵 $S(f, f')$：前 $n-1$ 列由 $f$ 平移构成（每列 $\ell_2$-范数为 $\|f\|_2$），后 $n$ 列由 $f'$ 平移构成（每列 $\ell_2$-范数为 $\|f'\|_2$）。注意到第 $1$ 行仅有两处非零元：第 $1$ 列的 $a_n$ 与第 $n$ 列的 $n a_n$。从第 $n$ 列减去 $n$ 倍第 $1$ 列，第 $1$ 行仅余首元 $a_n$；按第 $1$ 行展开消去 $a_n^{-1}$ 后，剩余 $(2n-2)\times(2n-2)$ 子阵由 $n-2$ 列 $f$、$n-1$ 列 $f'$ 及 $1$ 列多项式 $xf'(x) - nf(x)$ 的系数向量 $v$（非零分量为 $(-a_{n-1}, -2a_{n-2}, \dots, -(n-1)a_1, -na_0)^\top$，满足 $\|v\|_2 \le n\|f\|_2$）组成。对这 $2n-2$ 列应用 Hadamard 不等式（结合 $\|f'\|_2 \le n\|f\|_2$）即得

$$
|\operatorname{disc}(f)| \le \|f\|_2^{n-2} \cdot \|f'\|_2^{n-1} \cdot \|v\|_2
  \le n^n \|f\|_2^{2n-2}.
$$ $\blacksquare$

**素理想分解与约化有限代数拆分。**确定 ${\mathbb{Z}}[\alpha]$ 是 $p$-极大之后（定理 4.1），在 ${\mathbb{F}}_p[x]$ 中分解 $\bar f = \prod_i\bar g_i^{e_i}$，由第 1.2 节的 Dedekind–Kummer 定理得 $p{\mathcal{O}}_K = \prod_i(p, g_i(\alpha))^{e_i}$。当 $p \mid [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$ 时，设 $p{\mathcal{O}}_K = \prod_i{\mathfrak{P}}_i^{e_i}$，改为计算有限维 ${\mathbb{F}}_p$-代数 $A \coloneqq {\mathcal{O}}_K/p{\mathcal{O}}_K \cong \prod_i {\mathcal{O}}_K/{\mathfrak{P}}_i^{e_i}$ 及其约化商代数 $\bar A \coloneqq A / \mathrm{rad}(A) \cong \prod_{i=1}^g {\mathcal{O}}_K/{\mathfrak{P}}_i$（有限域之积）。

> [!IMPORTANT] 命题 4.9（Berlekamp Frobenius 子代数拆分）
> 设 $\bar A \cong \prod_{i=1}^g K_i$ 为有限域之积（$\operatorname{char} K_i = p$）。则 Frobenius 不动点子代数
>
> $$
> \mathcal{B} \coloneqq \{h \in \bar A : h^p = h\}
> $$
>
> 恰好同构于 ${\mathbb{F}}_p^g$（从而 $\dim_{{\mathbb{F}}_p}\mathcal{B} = g$ 给出 $p{\mathcal{O}}_K$ 的互异素理想因子个数）。进一步，任取非平凡元 $h \in \mathcal{B} \setminus {\mathbb{F}}_p\cdot 1$，则存在至少两个 $c \in {\mathbb{F}}_p$ 使商分量 $\bar A / \bar A(h - c)$ 非零，从而中国剩余定理分解 $\bar A \cong \bigoplus_{c\in{\mathbb{F}}_p} \bar A / \bar A(h - c)$ 将 $\bar A$ 严格拆为更小的直积。

**证明.** 在每个有限域因子 $K_i$ 中，方程 $x^p - x = 0$ 的解集恰为素域 ${\mathbb{F}}_p$。因 Frobenius 映射 $x\mapsto x^p$ 在直积上逐分量作用，故 $\mathcal{B} = \prod_{i=1}^g {\mathbb{F}}_p \cong {\mathbb{F}}_p^g$，维数恰好为 $g$。由于 $x\mapsto x^p - x$ 是 ${\mathbb{F}}_p$-线性映射，$\mathcal{B}$ 可经 ${\mathbb{F}}_p$ 上高斯消元在多项式时间内求出一组基。若 $g \ge 2$，任取 $h = (c_1,\dots,c_g)\in\mathcal{B}\setminus{\mathbb{F}}_p\cdot 1$，其各分量 $c_i \in {\mathbb{F}}_p$ 不全相等；于是由中国剩余定理，成对互素的幂等理想 $(h-c)$（对所有 $c\in{\mathbb{F}}_p$）诱导直积分解 $\bar A \cong \bigoplus_{c\in{\mathbb{F}}_p} \bar A/\bar A(h-c)$，且至少存在两个非零分量，严格降低了因子个数。递归拆分即得全部剩余域 $K_i = {\mathcal{O}}_K/{\mathfrak{P}}_i$，再将各分量投影的核拉回 ${\mathcal{O}}_K$ 即得素理想 ${\mathfrak{P}}_i$。分歧指数由原代数 $A$ 恢复：$A$ 在相应极大理想处的局部化同构于 ${\mathcal{O}}_K/{\mathfrak{P}}_i^{e_i}$，其 ${\mathbb{F}}_p$-维数为 $e_i[K_i:{\mathbb{F}}_p]$。 $\blacksquare$

#### 例 4.10（判别式相同的两个三次域）

  $f_1 = x^3 + 10x + 1$ 与 $f_2 = x^3 - 8x + 15$ 的判别式都是 $-4027$（素数），两者的根生成的域 $K_1, K_2$ 都有 ${\mathcal{O}}_{K_i} = {\mathbb{Z}}[\alpha_i]$，$d_{K_i} = -4027$。模 $17$：$f_1$ 不可约，而 $f_2 \equiv (x + 4)(x + 6)(x + 7)$。故 $17$ 在 $K_1$ 中惯性、在 $K_2$ 中完全分裂，两个域不同构：次数与判别式不是数域的完全不变量。模 $4027$ 两者都形如（一次）$\cdot$（一次）$^2$，例如 $f_1 \equiv (x - 403)(x - 1812)^2$，与 $4027 \mid d_K$ 时分歧相符。

> [!WARNING] $p$ 整除指数时，$f$ 模 $p$ 的分解不反映 $p$ 的分解
> 在例 4.6 的域中 $\bar f = x^2(x + 1)$ 有重因子，若照搬 Dedekind–Kummer 定理会得出“$2$ 分歧”。但 $2 \nmid d_K = -503$，$2$ 不分歧。事实上，在整基 $1, \alpha, \beta$ 下 $\alpha^2 = -\alpha + 2\beta$，$\alpha\beta = \alpha - 4$，$\beta^2 = \beta - 2\alpha - 2$，模 $2$ 后 $\bar\alpha^2 = \bar\alpha$，$\bar\beta^2 = \bar\beta$，$\bar\alpha\bar\beta = \bar\alpha$，${\mathcal{O}}_K/2{\mathcal{O}}_K$ 的 $8$ 个元素都是幂等元，故 ${\mathcal{O}}_K/2{\mathcal{O}}_K \cong {\mathbb{F}}_2^3$，$2$ 完全分裂为三个剩余次数为 $1$ 的素理想。更进一步，对任何生成 $K$ 的 $\gamma \in {\mathcal{O}}_K$，若 $2 \nmid [{\mathcal{O}}_K : {\mathbb{Z}}[\gamma]]$，Dedekind–Kummer 定理要求 $\gamma$ 的极小多项式模 $2$ 有三个互异的一次因子，而 ${\mathbb{F}}_2[x]$ 中只有 $x$ 与 $x + 1$ 两个首一一次多项式；所以 $2$ 整除每个 $[{\mathcal{O}}_K : {\mathbb{Z}}[\gamma]]$，${\mathcal{O}}_K$ 不是单生成的（第 1.2 节对同一个域有相同的讨论）。障碍由指数 $[{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$ 度量，正确的对象是 ${\mathbb{F}}_p$-代数 ${\mathcal{O}}_K/p{\mathcal{O}}_K$，而不是 $\bar f$。

## 4.3 Landau–Mignotte 界与 LLL 多项式时间分解算法

为了消除 Zassenhaus 因子重组的指数瓶颈，Lenstra–Lenstra–Lovász 利用格基约化（第 6 章）将因子重组转化为低维格中的短向量搜索。其关键前置是一个完全初等的因子系数上界。

> [!IMPORTANT] 引理 4.11（Mahler 测度与 Landau–Mignotte 不等式）
> 对非零复多项式 $f(x) = a_n\prod_{i=1}^n(x - \alpha_i) \in {\mathbb{C}}[x]$（$a_n \neq 0$），定义其 **Mahler 测度**为 $M(f) \coloneqq |a_n|\prod_{i=1}^n \max(1, |\alpha_i|)$。则：
>
> 1. **（Landau 不等式）** $M(f) \le \|f\|_2$；
> 2. **（Landau–Mignotte 界）** 若 $g(x) \in {\mathbb{Z}}[x]$ 整除 $f(x) \in {\mathbb{Z}}[x]$ 且 $\deg g = s$，则 $\|g\|_2 \le 2^s \|f\|_2$。

**证明.** (1) 构造全纯函数 $h(x) \coloneqq a_n\prod_{|\alpha_i|>1}(1 - \bar\alpha_i x)\prod_{|\alpha_i|\le 1}(x - \alpha_i)$（即对单位圆外各根作反射 $\alpha_i \mapsto 1/\bar\alpha_i$）。在单位圆 $|x|=1$ 上，对每个 $|\alpha|>1$ 都有 $|1 - \bar\alpha x| = |\bar x - \bar\alpha| = |x - \alpha|$，故处处成立 $|h(x)| = |f(x)|$。由 Parseval 恒等式，两多项式系数平方和相等：$\|h\|_2^2 = \frac{1}{2\pi}\int_0^{2\pi}|h(e^{i\theta})|^2\,\mathrm{d}\theta = \frac{1}{2\pi}\int_0^{2\pi}|f(e^{i\theta})|^2\,\mathrm{d}\theta = \|f\|_2^2$。另一方面，$h(x)$ 的首项系数为 $a_n\prod_{|\alpha_i|>1}(-\bar\alpha_i)$，其模长恰好等于 $M(f)$。因此 $M(f) \le \|h\|_2 = \|f\|_2$。

(2) 设 $f = gq$，其中 $g(x) = b_s\prod_{j=1}^s(x - \beta_j)$ 与 $q$ 均为非零整系数多项式。因 $M$ 具乘性且 $M(q) \ge 1$，有 $M(g) \le M(g)M(q) = M(f) \le \|f\|_2$。按 Vieta 公式，第 $s-k$ 项系数满足

$$
|b_{s-k}| = |b_s|\left|\sum_{1\le j_1<\dots<j_k\le s}\beta_{j_1}\cdots\beta_{j_k}\right|
  \le \binom{s}{k} |b_s|\prod_{j=1}^s \max(1, |\beta_j|) = \binom{s}{k} M(g).
$$

对 $k=0,\dots,s$ 取平方和并用 $\sum_{k=0}^s \binom{s}{k}^2 \le \bigl(\sum_{k=0}^s \binom{s}{k}\bigr)^2 = 4^s$，得 $\|g\|_2 \le 2^s M(g) \le 2^s \|f\|_2$（实为更紧的 $\binom{2s}{s}^{1/2}\|f\|_2 \le 2^s\|f\|_2$）。 $\blacksquare$

> [!IMPORTANT] 定理 4.12（${\mathbb{Z}}[x]$ 上的 LLL 多项式时间分解）
> 设 $f \in {\mathbb{Z}}[x]$ 为 $n$ 次本原无平方多项式（$n \ge 2$），首项系数为 $a_n > 0$，素数 $p \nmid a_n\operatorname{disc}(f)$。设 $\bar h \in {\mathbb{F}}_p[x]$ 为 $\bar f$ 的一个 $d$ 次首一不可约因子（$d < n$），$h_k \in {\mathbb{Z}}[x]$ 是其按卷四第 17.3 节 Hensel 提升定理提升至模 $p^k$ 的首一因子（$h_k \mid f \pmod{p^k}$），其中 $k$ 取使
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

  因 $\bar f$ 无平方因子，$f$ 在 ${\mathbb{Z}}[x]$ 中恰有一个本原不可约因子 $g_0$ 满足 $\bar h \mid \bar g_0$；由 Hensel 提升的唯一性有 $h_k \mid g_0 \pmod{p^k}$。记 $s = \deg g_0 \in [d, n]$，由引理 4.11 得 $\|g_0\|_2 \le 2^s \|f\|_2 \le 2^n \|f\|_2$。我们先证关键断言：对任意非零 $u \in L_m$，若 $\|g_0\|_2^m \|u\|_2^s < p^{kd}$，则必有 $g_0 \mid u$。反设 $g_0 \nmid u$，因 $g_0$ 本原不可约，故 $\gcd(g_0, u) = 1$。记 $m' = \deg u \le m$，由卷四第 17.2 节结式引理知结式 $\operatorname{Res}(g_0, u) \in {\mathbb{Z}}$ 非零。考虑 Sylvester 线性映射 $\varphi : {\mathbb{Z}}[x]_{<m'} \times {\mathbb{Z}}[x]_{<s} \to {\mathbb{Z}}[x]_{<s+m'}$，$(A, B) \mapsto A g_0 + B u$，其像在 ${\mathbb{Z}}[x]_{<s+m'}$ 中的指数等于 $|\det\varphi| = |\operatorname{Res}(g_0, u)|$。因 $s + m' \ge s \ge d$，自然商映射 $\pi : {\mathbb{Z}}[x]_{<s+m'} \to ({\mathbb{Z}}/p^k{\mathbb{Z}})[x]/(h_k)$ 是满射，且像环的阶为 $p^{kd}$；又因 $h_k$ 模 $p^k$ 同时整除 $g_0$ 与 $u$，故 $\operatorname{im}(\varphi) \subseteq \operatorname{ker}(\pi)$，从而 $p^{kd} \mid |\operatorname{Res}(g_0, u)|$。另一方面，对 Sylvester 矩阵的列应用 Hadamard 不等式给出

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

  不等式必然成立；由断言推出 $g_0 \mid b_1$。再由 $b_1 \ne 0$ 且 $\deg b_1 \le s = \deg g_0$，知 $b_1$ 是 $g_0$ 的非零整数倍，其本原部分恰为 $\pm g_0$，证得 (1)。最后，由引理 4.8 知 $|\operatorname{disc}(f)| \le n^n\|f\|_2^{2n-2}$，最小素数 $p \nmid a_n\operatorname{disc}(f)$ 满足 $p = O(n\log(n\|f\|_2))$，故在 ${\mathbb{F}}_p[x]$ 上用 Berlekamp 算法分解、Hensel 提升至 $k = O(n^2 + n\log\|f\|_2)$ 以及至多 $n$ 次 LLL 约化的总位运算数均为 $n$ 与 $\log\|f\|_2$ 的确定性多项式。 $\blacksquare$

## 4.4 算法实现：Python 行 HNF、Dedekind 判据与素理想分解

### Python / SymPy：行 Hermite 标准形、Dedekind 判据与素理想分解

```python
import sympy as sp

def row_hnf(A_in):
    """Exact row Hermite normal form over Z."""
    M = [list(map(int, row)) for row in A_in]
    m, n = len(M), len(M[0])
    r = 0
    for col in range(n):
        if r == m:
            break
        while True:
            nz = [i for i in range(r, m) if M[i][col] != 0]
            if not nz:
                break
            piv = min(nz, key=lambda i: abs(M[i][col]))
            if M[piv][col] < 0:
                M[piv] = [-v for v in M[piv]]
            if len(nz) == 1:
                M[r], M[piv] = M[piv], M[r]
                break
            for i in nz:
                if i != piv:
                    q = M[i][col] // M[piv][col]
                    M[i] = [M[i][j] - q * M[piv][j] for j in range(n)]
        if M[r][col] != 0:
            for k in range(r):
                q = M[k][col] // M[r][col]
                M[k] = [M[k][j] - q * M[r][j] for j in range(n)]
            r += 1
    return M

def dedekind_test(coeffs, p):
    """Check if Z[alpha] is p-maximal for monic f with coeffs high->low."""
    x = sp.Symbol("x")
    f = sp.Poly(coeffs, x, domain=sp.ZZ)
    f_mod = sp.Poly(coeffs, x, modulus=p)
    _, facs = f_mod.factor_list()
    prod_full = sp.Poly(1, x, domain=sp.ZZ)
    g_sqfree = sp.Poly(1, x, modulus=p)
    h_rep = sp.Poly(1, x, modulus=p)
    for gi_mod, ei in facs:
        gi_int = sp.Poly([int(c) for c in gi_mod.all_coeffs()], x, domain=sp.ZZ)
        prod_full = prod_full * (gi_int ** ei)
        g_sqfree = g_sqfree * gi_mod
        if ei >= 2:
            h_rep = h_rep * (gi_mod ** (ei - 1))
    diff = (f - prod_full).all_coeffs()
    assert all(c % p == 0 for c in diff)
    F_mod = sp.Poly([int(c // p) for c in diff], x, modulus=p)
    T = sp.gcd(sp.gcd(F_mod, g_sqfree), h_rep)
    return T.degree() == 0, T

# 1. HNF uniqueness check on two unimodularly equivalent matrices
A1 = [[2, 4, 6], [1, 3, 5], [3, 5, 7]]
A2 = [[1, 3, 5], [0, -2, -4], [4, 8, 12]]
assert row_hnf(A1) == row_hnf(A2)
print("HNF:", row_hnf(A1))

# 2. Dedekind cubic x3 + x2 - 2x + 8 at p=2 (not 2-maximal)
ok2, T2 = dedekind_test([1, 1, -2, 8], 2)
print("x^3+x^2-2x+8 at p=2: maximal=", ok2, "T=", T2.as_expr())
assert not ok2 and T2.degree() == 1

# 3. Q(cbrt(2)): x3 - 2 at p=2,3,5,31
for p in (2, 3, 5, 31):
    okp, _ = dedekind_test([1, 0, 0, -2], p)
    x = sp.Symbol("x")
    _, fl = sp.Poly([1, 0, 0, -2], x, modulus=p).factor_list()
    print(f"x^3-2 at p={p}: maximal={okp}, mod p={(len(fl))} factors")
    assert okp
```

> [!NOTE] 多维视角与跨卷贯通：从有限域分解到代数数论引擎
> 1. **与卷四计算代数的接口**：本章的友矩阵结式、Hensel 提升与 Berlekamp 拆分直接调用卷四第 17 章有限域多项式算术，同时把 Sylvester 行列式转化为指数和格重组问题。
> 2. **与本卷第 1、5、6 章的闭环**：第 1 章提供 Dedekind 整环与 $\sum e_i f_i = n$ 的理论骨架；第 6 章 LLL 格约简驱动本章多项式时间分解；而本章的范数与素理想因子基则反过来支撑第 5 章普通数域筛法（GNFS）的双侧平滑筛选。

## 本章习题

1. **4.1** **[进阶]**
    设 $\alpha = \sqrt[3]{2}$，$K = {\mathbb{Q}}(\alpha)$，$f = x^3 - 2$。(a) 计算 $\operatorname{disc}(f)$，用 Dedekind 判据证明 ${\mathbb{Z}}[\alpha]$ 是 $2$-极大与 $3$-极大的，从而 ${\mathcal{O}}_K = {\mathbb{Z}}[\alpha]$，$d_K = -108$。(b) 用友矩阵证明 $\operatorname{N}_{K/{\mathbb{Q}}}(a + b\alpha + c\alpha^2) = a^3 + 2b^3 + 4c^3 - 6abc$；由此说明 $(1 + \alpha)$ 是范数为 $3$ 的素理想，且 $3{\mathcal{O}}_K = (1 + \alpha)^3$。(c) 求 $2$、$5$、$31$ 在 ${\mathcal{O}}_K$ 中的素理想分解。
2. **4.2** **[基础]**
    将整数矩阵 $A = \begin{pmatrix} 2 & 3 & 1 \\ 4 & 1 & 5 \\ 2 & 8 & -2 \end{pmatrix}$ 化为行 Hermite 标准形 $H$，显式写出满足 $UA = H$ 的幺模矩阵 $U \in \mathrm{GL}_3({\mathbb{Z}})$，计算行格指数 $[{\mathbb{Z}}^3 : {\mathbb{Z}}^3 A]$，并用定理 4.5(2) 判断向量 $v = (2, 3, 1)$ 与 $w = (1, 0, 0)$ 是否属于该行格。
3. **4.3** **[基础]**
    对二次无平方整数 $d \in {\mathbb{Z}} \setminus \{0, 1\}$（$f(x) = x^2 - d$），直接应用定理 4.1（Dedekind 判据）验证 ${\mathbb{Z}}[\sqrt{d}]$ 对所有奇素数 $p$ 均是 $p$-极大的，且它是 $2$-极大的当且仅当 $d \not\equiv 1 \pmod 4$；当 $d \equiv 1 \pmod 4$ 时，显式求出 $\bar T$ 与 $U$ 并证明扩大序 ${\mathcal{O}}_1 = {\mathbb{Z}} + {\mathbb{Z}}\frac{1+\sqrt{d}}{2}$ 即为极大序 ${\mathcal{O}}_K$。
4. **4.4** **[进阶]**
    考察 Sophie Germain 多项式 $f(x) = x^4 + 4$（其在 ${\mathbb{Z}}[x]$ 上可分解为 $(x^2 - 2x + 2)(x^2 + 2x + 2)$）。(a) 验证引理 4.11 中 Mahler 测度 $M(f)$、$\|f\|_2$ 与因子范数 $\|g_0\|_2$ 的数值对比；(b) 在 $p = 3$ 处核验 $p \nmid \operatorname{disc}(f)$ 且求 $\bar f$ 在 ${\mathbb{F}}_3[x]$ 中的分解，显式写出定理 4.12 中对应 $d = 2, m = 2$ 的格 $L_2$ 的 ${\mathbb{Z}}$-基（保留符号参数 $k$）。
5. **4.5** **[挑战]**
    证明例 4.6 中的纯代数事实：对 $f = x^3 + x^2 - 2x + 8$ 与 $\beta = (\alpha^2 + \alpha)/2$，直接计算乘法表验证 ${\mathcal{O}}_K = {\mathbb{Z}} + {\mathbb{Z}}\alpha + {\mathbb{Z}}\beta$ 是对乘法封闭的子环（即验证 $\alpha^2, \alpha\beta, \beta^2 \in {\mathcal{O}}_K$），计算 ${\mathcal{O}}_K/2{\mathcal{O}}_K$ 的 Frobenius 子代数 $\mathcal{B} = \{h : h^2 = h\}$ 并显式找出分解 ${\mathcal{O}}_K/2{\mathcal{O}}_K \cong {\mathbb{F}}_2^3$ 的三个正交本原幂等元（及对应三个素理想 ${\mathfrak{P}}_1, {\mathfrak{P}}_2, {\mathfrak{P}}_3$）。
6. **4.6** **[编程]**
    编写自包含 Python（SymPy）程序：(a) 实现并验证例 4.6 中 ${\mathcal{O}}_K = {\mathbb{Z}}[\alpha, \beta]$ 在基 $(1, \alpha, \beta)$ 下的判别式为 $-503$ 以及 ${\mathcal{O}}_K/2{\mathcal{O}}_K$ 中全部 $8$ 个元素均为幂等元；(b) 实现友矩阵结式核验 $f_1 = x^3 + 10x + 1$ 与 $f_2 = x^3 - 8x + 15$ 的判别式均为 $-4027$ 且模 $17$ 分裂型不同；(c) 对 $f = x^4 + 4$ 在 $p = 3$ 上执行模 $3^k$ Hensel 提升并在低维格中检验短因子 $(x^2 - 2x + 2)$ 确实落入 $L_2$。
