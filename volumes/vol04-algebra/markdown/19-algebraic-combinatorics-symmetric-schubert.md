# 第 19 章 代数组合：对称函数、Schubert 演算与组合 Hodge 理论

> [!TIP] 用表示论与代数几何不变量解决离散计数与单峰性猜想
> 第 3 章建立了对称群 $S_n$ 的 Specht 模、钩长公式与 Schur–Weyl 对偶，第 11 章引入了 Grassmannian $\operatorname{Gr}(k, n)$ 的 Plücker 嵌入。本章将这两条线索汇合为现代代数组合的三大支柱：
>
> - **对称函数 Hopf 代数与 Schur 基**：将所有 $n \ge 0$ 的对称群表示特征标环 $\bigoplus_{n \ge 0} R(S_n)$ 通过 Frobenius 特征映射等距同构到无限变元对称函数环 $\Lambda$；$e_\lambda, h_\lambda, p_\lambda, m_\lambda, s_\lambda$ 五组基之间的转移矩阵、Hall 内积与 Cauchy 恒等式构成组合表示论的计算中枢，其自对偶 Hopf 代数结构回调第 15 章。
> - **RSK 对应与 Schubert 演算**：Schensted 行插入将有限支撑非负整数矩阵双射到同形半标准 Young 表偶，直接证明 Cauchy 恒等式、Erdős–Szekeres 定理与最长递增子序列刻画；Schur 函数同时实现 $\operatorname{Gr}(k, n)$ 上同调环的 Schubert 胞腔基，而一般旗流形上的 Lascoux–Schützenberger 分差算子给出 Schubert 多项式。
> - **组合 Hodge 理论**：即使一个无环拟阵根本不能在任何域上实现为向量组，仍可对它的 Bergman 扇构造形式化的 Chow 环 $A^*(M)$，并证明 Kähler 包装三定律（Poincaré 对偶、Hard Lefschetz 与 Hodge–Riemann 双线性关系），从而一举解决半个世纪悬而未决的 Heron–Rota–Welsh 对数凹性猜想。

## 19.1 对称函数环 $\Lambda$、Schur 函数与 Hopf 代数

### 19.1.1 五组经典基与 Kostka 数

记 $x = (x_1, x_2, \dots)$ 为可数无穷个独立变元，对每个 $n \ge 0$ 记 $\Lambda^n$ 为 ${\mathbb{Z}}[\![x_1, x_2, \dots]\!]$ 中在一切有限置换群作用下不变的 $n$ 次齐次有界度形式幂级数构成的自由 ${\mathbb{Z}}$-模。令 $\Lambda \coloneqq \bigoplus_{n \ge 0} \Lambda^n$（有时也标量扩张至 ${\mathbb{Q}}$ 记作 $\Lambda_{\mathbb{Q}} \coloneqq \Lambda \otimes_{\mathbb{Z}} {\mathbb{Q}}$），称为**对称函数环**（ring of symmetric functions）。其分次维数恰为分拆数 $\operatorname{rank}_{\mathbb{Z}} \Lambda^n = p(n)$（与第 3 章 $S_n$ 的共轭类数相等）。

设 $\lambda = (\lambda_1 \ge \lambda_2 \ge \cdots \ge \lambda_\ell > 0)$ 为 $n$ 的分拆（记作 $\lambda \vdash n$，长度 $\ell(\lambda) = \ell$，大小 $|\lambda| = n$），$\lambda'$ 为其共轭（转置）分拆。我们在 $\Lambda^n$（及 $\Lambda_{\mathbb{Q}}^n$）中定义五组基本对称函数：

1. **单项对称函数**（monomial symmetric functions）：$m_\lambda \coloneqq \sum_\alpha x^\alpha$，其中 $\alpha$ 遍历 $\lambda$ 的所有互异重排（补零至无穷长）。显然 $\{m_\lambda\}_{\lambda \vdash n}$ 构成 $\Lambda^n$ 的 ${\mathbb{Z}}$-基。
2. **初等对称函数**（elementary symmetric functions）：$e_k \coloneqq m_{(1^k)} = \sum_{i_1 < \cdots < i_k} x_{i_1}\cdots x_{i_k}$（$e_0 = 1$），并设 $e_\lambda \coloneqq e_{\lambda_1}\cdots e_{\lambda_\ell}$。
3. **完全齐次对称函数**（complete homogeneous symmetric functions）：$h_k \coloneqq \sum_{i_1 \le \cdots \le i_k} x_{i_1}\cdots x_{i_k}$（$h_0 = 1$），并设 $h_\lambda \coloneqq h_{\lambda_1}\cdots h_{\lambda_\ell}$。
4. **幂和对称函数**（power-sum symmetric functions）：$p_k \coloneqq \sum_{i \ge 1} x_i^k$（$k \ge 1$，$p_0 = 1$），并设 $p_\lambda \coloneqq p_{\lambda_1}\cdots p_{\lambda_\ell}$。
5. **Schur 函数**（Schur functions）：记 $\operatorname{SSYT}(\lambda)$ 为形状为 $\lambda$、填数取自正整数、*行弱增、列严格增*的**半标准 Young 表**（semistandard Young tableau，简称 SSYT）之集；对 $T \in \operatorname{SSYT}(\lambda)$，记 $x^T \coloneqq \prod_{i \ge 1} x_i^{\#\{i \text{ 在 } T \text{ 中出现次数}\}}$，定义
  
$$
s_\lambda(x) \coloneqq \sum_{T \in \operatorname{SSYT}(\lambda)} x^T.
$$

若将上述定义限制在有限变元 $x_1, \dots, x_m$ 上，则 $s_\lambda(x_1, \dots, x_m)$ 在 $\ell(\lambda) > m$ 时为零，在 $\ell(\lambda) \le m$ 时亦可通过经典双交错行列式比值 $\det(x_i^{\lambda_j + m - j}) / \det(x_i^{m - j})$ 给出（衔接第 3.3 节 Schur–Weyl 对偶中 $\mathrm{GL}_m({\mathbb{C}})$ 不可约多项式表示的特征标）。由生成函数

$$
E(t) \coloneqq \sum_{k \ge 0} e_k t^k = \prod_{i \ge 1} (1 + x_i t), \qquad
  H(t) \coloneqq \sum_{k \ge 0} h_k t^k = \prod_{i \ge 1} \frac{1}{1 - x_i t}
$$

立得基本恒等式 $H(t) E(-t) = 1$，即对一切 $n \ge 1$ 有

$$
\sum_{i=0}^n (-1)^i e_i h_{n-i} = 0.
$$

对 $H(t)$ 取对数微分还给出 $H'(t)/H(t) = \sum_{k \ge 1} p_k t^{k-1}$，从而 $n h_n = \sum_{k=1}^n p_k h_{n-k}$ 与 $n e_n = \sum_{k=1}^n (-1)^{k-1} p_k e_{n-k}$。定义**Kostka 数**（Kostka number）$K_{\lambda\mu}$ 为权重（各整数出现次数向量）等于 $\mu$ 的形状 $\lambda$ 半标准 Young 表的个数，则 $s_\lambda = \sum_{\mu \vdash n} K_{\lambda\mu} m_\mu$。在分拆的**支配序**（dominance order）$\lambda \trianglerighteq \mu$（定义为对一切 $k \ge 1$ 有 $\sum_{i=1}^k \lambda_i \ge \sum_{i=1}^k \mu_i$）下，若 $K_{\lambda\mu} > 0$ 则 $\lambda \trianglerighteq \mu$ 且 $K_{\lambda\lambda} = 1$（因为任何填有权重 $\mu$ 的 SSYT 中数字 $1, \dots, k$ 必全落入前 $k$ 行，由列严格增性强制如此）。因此 $\{s_\lambda\}_{\lambda \vdash n}$ 与 $\{m_\lambda\}_{\lambda \vdash n}$ 之间通过上单位三角整矩阵相互转换，立得 $\{s_\lambda\}$ 亦为 $\Lambda^n$ 的 ${\mathbb{Z}}$-基。

> [!IMPORTANT] 命题 19.1（五组基的整/有理地位）
> 对每个 $n \ge 0$：$\{m_\lambda\}$, $\{e_\lambda\}$, $\{h_\lambda\}$, $\{s_\lambda\}$（$\lambda \vdash n$）都是 $\Lambda^n$ 的 ${\mathbb{Z}}$-基，且 $\Lambda = {\mathbb{Z}}[e_1, e_2, \dots] = {\mathbb{Z}}[h_1, h_2, \dots]$ 为自由多项式环；而 $\{p_\lambda\}_{\lambda \vdash n}$ 是 $\Lambda_{\mathbb{Q}}^n$ 的 ${\mathbb{Q}}$-基，且 $\Lambda_{\mathbb{Q}} = {\mathbb{Q}}[p_1, p_2, \dots]$（但在 ${\mathbb{Z}}$ 上不是基，如 $e_2 = \frac{1}{2}(p_1^2 - p_2)$）。

**证明.** 例 17.11 的对称多项式基本定理对任意有限变元数 $m \ge n$ 均成立，且系数独立于 $m$，故 $\{e_\lambda\}$ 为 $\Lambda^n$ 的 ${\mathbb{Z}}$-基且诸 $e_k$ 代数无关。定义 ${\mathbb{Z}}$-代数自同态 $\omega : \Lambda \to \Lambda$，令 $\omega(e_k) \coloneqq h_k$。将 $H(t)E(-t) = 1$ 改写为 $E(t)H(-t) = 1$ 并用关系式比较系数，知 $\omega(h_k) = e_k$，故 $\omega$ 是对合自同构（称为**基本对合**），它将 $\{e_\lambda\}$ 映为 $\{h_\lambda\}$，证得 $\{h_\lambda\}$ 亦为 ${\mathbb{Z}}$-基。至于 $\omega(p_k) = (-1)^{k-1} p_k$，只需对 $\sum_{k \ge 1} p_k t^{k-1} = H'(t)/H(t)$ 施加 $\omega$ 得 $E'(t)/E(t) = \sum_{i \ge 1} x_i/(1 + x_i t) = \sum_{k \ge 1} (-1)^{k-1} p_k t^{k-1}$。在 $\Lambda_{\mathbb{Q}}$ 中，$n e_n = \sum_{k=1}^n (-1)^{k-1} p_k e_{n-k}$ 递归地说明 $p_n$ 与 $e_n$ 在 ${\mathbb{Q}}$ 上互相多项式表出（因 $n$ 在 ${\mathbb{Q}}$ 中可逆），故 $\{p_\lambda\}$ 为 $\Lambda_{\mathbb{Q}}^n$ 的 ${\mathbb{Q}}$-基。$\{s_\lambda\}$ 已由 $K_{\lambda\mu}$ 单位三角性证毕。 $\blacksquare$

### 19.1.2 Hall 内积、Cauchy 恒等式与自对偶 Hopf 代数

> [!NOTE] 定义 19.2（Hall 内积与共轭稳定系数）
> 对分拆 $\lambda = (1^{m_1} 2^{m_2} \cdots)$，记 $z_\lambda \coloneqq \prod_{i \ge 1} i^{m_i} m_i!$（它恰为轮换型为 $\lambda$ 的置换在 $S_{|\lambda|}$ 中的中心化子阶数）。在 $\Lambda$ 上定义对称双线性型（**Hall 内积**）$\langle -, - \rangle : \Lambda \times \Lambda \to {\mathbb{Z}}$，使 $\{h_\lambda\}$ 与 $\{m_\mu\}$ 互为对偶基：
>
> $$
> \langle h_\lambda, m_\mu \rangle \coloneqq \delta_{\lambda\mu}.
> $$

> [!IMPORTANT] 定理 19.3（Cauchy 恒等式、Schur 正交性与 Jacobi–Trudi 公式）
> 设 $x = (x_1, x_2, \dots)$ 与 $y = (y_1, y_2, \dots)$ 为两组独立变元，定义 Cauchy 核 $\Omega(x, y) \coloneqq \prod_{i, j \ge 1} (1 - x_i y_j)^{-1}$。则：
>
> 1. **Cauchy 恒等式与对偶基刻画**：
>
> $$
> \Omega(x, y) = \sum_\lambda h_\lambda(x) m_\lambda(y) = \sum_\lambda z_\lambda^{-1} p_\lambda(x) p_\lambda(y) = \sum_\lambda s_\lambda(x) s_\lambda(y).
> $$
>
>     一般地，两组齐次基 $\{u_\lambda\}$ 与 $\{v_\lambda\}$ 满足 $\langle u_\lambda, v_\mu \rangle = \delta_{\lambda\mu}$ 当且仅当 $\sum_\lambda u_\lambda(x) v_\lambda(y) = \Omega(x, y)$。特别地，
>
> $$
> \langle p_\lambda, p_\mu \rangle = z_\lambda \delta_{\lambda\mu}, \qquad \langle s_\lambda, s_\mu \rangle = \delta_{\lambda\mu},
> $$
>
>     故 $\{s_\lambda\}$ 构成 $\Lambda$ 的标准正交基，且 Hall 内积正定对称、基本对合 $\omega$ 为等距算子（且满足 $\omega(s_\lambda) = s_{\lambda'}$）。
> 2. **Jacobi–Trudi 恒等式**：对任意分拆 $\lambda$（设 $\ell(\lambda) \le r$，约定 $h_0 = e_0 = 1$、负数下标为零），
>
> $$
> s_\lambda = \det\bigl(h_{\lambda_i - i + j}\bigr)_{1 \le i, j \le r} = \det\bigl(e_{\lambda'_i - i + j}\bigr)_{1 \le i, j \le \ell(\lambda')}.
> $$

**证明.** (1) 第一等式直接展开 $\prod_i H(x_i) = \prod_i \sum_{k \ge 0} h_k(y) x_i^k = \sum_\alpha x^\alpha h_\alpha(y) = \sum_\lambda m_\lambda(x) h_\lambda(y)$（对称交换 $x, y$）。第二等式由
  
$$
\log \Omega(x, y) = \sum_{i, j} \sum_{k \ge 1} \frac{(x_i y_j)^k}{k} = \sum_{k \ge 1} \frac{p_k(x) p_k(y)}{k}
$$

  取指数即得 $\prod_{k \ge 1} \sum_{m_k \ge 0} \frac{(p_k(x) p_k(y))^{m_k}}{k^{m_k} m_k!} = \sum_\lambda z_\lambda^{-1} p_\lambda(x) p_\lambda(y)$。对任意两套齐次基 $\{u_\lambda\}, \{v_\lambda\}$，令 $u_\lambda = \sum_\alpha a_{\lambda\alpha} h_\alpha$、$v_\mu = \sum_\beta b_{\mu\beta} m_\beta$，则 $\langle u_\lambda, v_\mu \rangle = (A B^\top)_{\lambda\mu}$，而 $\sum_\lambda u_\lambda(x) v_\lambda(y) = \sum_{\alpha,\beta} (A^\top B)_{\alpha\beta} h_\alpha(x) m_\beta(y)$；因方阵 $A B^\top = I \iff A^\top B = I$，便得对偶基等价于展开式等于 $\Omega(x, y)$。由此立即读出 $\langle p_\lambda, p_\mu \rangle = z_\lambda \delta_{\lambda\mu}$，且 $\omega$ 保持 $\{p_\lambda\}$ 的内积故为等距。至于 $\sum_\lambda s_\lambda(x) s_\lambda(y) = \Omega(x, y)$，它正是下一节 RSK 双射（定理 19.4）的直接推论。一旦获此等式，即刻推出 $\langle s_\lambda, s_\mu \rangle = \delta_{\lambda\mu}$。

  (2) 先取有限变元 $x_1,\dots,x_m$（$m\ge r$）。在 ${\mathbb{Z}}\times\{1,\ldots,m\}$ 中取起点 $A_i=(1-i,1)$ 与终点 $B_j=(\lambda_j-j+1,m)$。向右走一步赋权 $x_c$（$c$ 为高度），向上走一步赋权 $1$。从 $A_i$ 到 $B_j$ 恰需 $\lambda_j-j+i$ 个水平步，其高度弱增，故所有路径的权重之和为 $h_{\lambda_j-j+i}(x_1,\dots,x_m)$（步数为负时无路径）。由 Lindström–Gessel–Viennot 引理，行列式 $\det(h_{\lambda_j-j+i})$ 是各组互不相交路径的带符号权重和。起点和终点的左右次序相同，非恒等配对必相交，故只需将 $A_i$ 连到 $B_i$。把第 $i$ 条路径的水平步高度依次填入第 $i$ 行，则相邻路径不相交恰对应列严格增，得到所需的 SSYT 计数。令 $m\to\infty$ 即得第一式。再对形状 $\lambda'$ 做同样的计数，把水平步改成从高度 $c$ 走到 $c+1$ 的右上斜步（权 $x_c$），终点高度改为 $m+1$。斜步起始高度严格递增，路径和变为 $e_{\lambda'_j-j+i}$，不相交对应列弱增；所得表转置后正是形状 $\lambda$ 的 SSYT。这便给出第二式，两式相互比较还得到 $\omega(s_\lambda)=s_{\lambda'}$。 $\blacksquare$

**自对偶 Hopf 代数与 Frobenius 特征映射**。回调第 15.2 节的 Hopf 代数公理：$\Lambda$ 不仅是一个交换分次代数，而且通过**变元分裂**（plethystic splitting）赋予余乘法 $\Delta : \Lambda \to \Lambda \widehat{\otimes} \Lambda$（在分次下恰落入 $\Lambda \otimes \Lambda$）：对 $f \in \Lambda$，令 $\Delta(f)(x, y) \coloneqq f(x, y)$（把两组变元合并为一套可数变元），余单位 $\varepsilon(f) \coloneqq f(0)$ 为常数项。对 $n\ge 1$ 直接计算得

$$
\Delta(e_n) = \sum_{i+j=n} e_i \otimes e_j, \qquad
  \Delta(h_n) = \sum_{i+j=n} h_i \otimes h_j, \qquad
  \Delta(p_n) = p_n \otimes 1 + 1 \otimes p_n,
$$

即正次幂和 $p_n$ 全是本原元（primitive elements）。对极 $S : \Lambda \to \Lambda$ 由 $S(p_n) = -p_n$ 唯一确定，并满足 $S(e_n) = (-1)^n h_n = (-1)^n \omega(e_n)$ 与 $S(s_\lambda) = (-1)^{|\lambda|} s_{\lambda'}$。尤为关键的是，Hall 内积使乘法与余乘法互为伴随：

$$
\langle f g, h \rangle = \langle f \otimes g, \Delta(h) \rangle, \qquad \forall f, g, h \in \Lambda,
$$

只需在 $p_\lambda$ 基上校验即可（$\Delta(p_n) = p_n \otimes 1 + 1 \otimes p_n$ 与 $\langle p_\lambda, p_\mu \rangle = z_\lambda \delta_{\lambda\mu}$ 给出精确因子匹配）。因此 $\Lambda$ 是分次**自对偶交换且余交换 Hopf 代数**。

在表示论一侧，记 $R \coloneqq \bigoplus_{n \ge 0} R(S_n)$ 为对称群虚特征标的分次环，配备归纳乘法 $\chi \cdot \psi \coloneqq \operatorname{Ind}_{S_m \times S_n}^{S_{m+n}}(\chi \boxtimes \psi)$、限制余乘法 $\Delta(\chi) \coloneqq \sum_{i+j=n} \operatorname{Res}_{S_i \times S_j}^{S_n}(\chi)$ 及通常特征标内积（第 3.1–3.2 节）。Frobenius 互反律正是 $\langle \chi \cdot \psi, \eta \rangle = \langle \chi \otimes \psi, \Delta(\eta) \rangle$。定义**Frobenius 特征映射**（Frobenius characteristic map）$\operatorname{ch} : R \to \Lambda$ 为

$$
\operatorname{ch}(\chi) \coloneqq \frac{1}{n!} \sum_{w \in S_n} \chi(w)\,p_{\operatorname{ct}(w)} = \sum_{\lambda \vdash n} z_\lambda^{-1} \chi(\lambda)\,p_\lambda \qquad (\chi \in R(S_n)),
$$

其中 $\operatorname{ct}(w)$ 是 $w$ 的轮换型。它是一个**保内积的分次 Hopf 代数等距同构**，将第 3.3 节不可约 Specht 模特征标 $\chi^\lambda$ 精确映至 Schur 函数：

$$
\operatorname{ch}(\chi^\lambda) = s_\lambda,
$$

从而 $S_n$ 的诱导/限制分解与 Schur 函数的乘法/余乘法系数 $c^\lambda_{\mu\nu} = \langle s_\mu s_\nu, s_\lambda \rangle = \langle s_\mu \otimes s_\nu, \Delta(s_\lambda) \rangle$ 完全一致。

## 19.2 RSK 对应、Littlewood–Richardson 规则与饱和性

### 19.2.1 Schensted 行插入与 RSK 双射

设 $T$ 为填有正整数的 SSYT，定义**Schensted 行插入**（row insertion）$T \leftarrow x$：欲将正整数 $x$ 插入第 $1$ 行，若第 $1$ 行所有元素均 $\le x$，则把 $x$ 直接附于第 $1$ 行末尾并终止；否则找到第 $1$ 行中最左侧严格大于 $x$ 的元素 $y$，用 $x$ 替换 $y$（称为**挤出** $y$，记作 bumping），再递归地将 $y$ 插入第 $2$ 行。若触及空行则新建仅含当前元素的行并终止。每次插入恰新增一个外角格子 $(r, c)$，且新表仍为 SSYT（行弱增直接成立；而被挤出的 $y$ 与其下一行新落点所在列左侧元素满足列严格增，因为每一行挤出位置单调弱左移）。

> [!IMPORTANT] 定理 19.4（RSK 对应）
> 存在显式双射（Robinson–Schensted–Knuth 对应）
>
> $$
> A \in \mathrm{Mat}_{\infty \times \infty}^{\mathrm{fin}}({\mathbb{Z}}_{\ge 0}) \;\xleftrightarrow{\ \sim\ }\; (P, Q) \in \bigsqcup_\lambda \operatorname{SSYT}(\lambda) \times \operatorname{SSYT}(\lambda),
> $$
>
>   其中 $A = (a_{ij})$ 为仅有限个非零元的非负整数矩阵，$(P, Q)$ 为形状相同 $\operatorname{sh}(P) = \operatorname{sh}(Q)$ 的半标准 Young 表偶，且满足：
>
> 1. **权重守恒**：对一切 $j$，$P$ 中 $j$ 的出现次数为列和 $\sum_i a_{ij}$；对一切 $i$，$Q$ 中 $i$ 的出现次数为行和 $\sum_j a_{ij}$。因此对 $x^P y^Q$ 求和立得 Cauchy 恒等式 $\sum_\lambda s_\lambda(x) s_\lambda(y) = \prod_{i, j} (1 - x_i y_j)^{-1}$。
> 2. **转置对称性**：若 $A \mapsto (P, Q)$，则转置矩阵 $A^\top \mapsto (Q, P)$。特别地，对称矩阵 $A = A^\top$ 双射至 $P = Q$ 的单个 SSYT，而置换矩阵（$w \in S_n$）双射至同形**标准 Young 表**（SYT）偶，从而 $\sum_{\lambda \vdash n} (f^\lambda)^2 = n!$ 且对合个数等于 $\sum_{\lambda \vdash n} f^\lambda$。
> 3. **最长弱增子序列（Schensted 定理）**：若 $w \in S_n$ 对应 $(P, Q)$，则 $P$ 的第一行长度 $\lambda_1$ 等于 $w$ 的最长递增子序列（LIS）长度，第一列长度 $\lambda'_1$ 等于 $w$ 的最长递减子序列（LDS）长度。由此立即导出 Erdős–Szekeres 定理：任意 $rs + 1$ 个互异实数必含长 $r + 1$ 的递增子序列或长 $s + 1$ 的递减子序列。

**证明.** 将矩阵 $A = (a_{ij})$ 展开为按字典序排列的双行阵列（generalized permutation）
  
$$
\begin{pmatrix} i_1 & i_2 & \cdots & i_N \\ j_1 & j_2 & \cdots & j_N \end{pmatrix},
$$

  其中每个数对 $(i, j)$ 恰重复 $a_{ij}$ 次，且要求 $i_1 \le i_2 \le \cdots \le i_N$，而当 $i_t = i_{t+1}$ 时 $j_t \le j_{t+1}$。从空表 $(P_0, Q_0) = (\emptyset, \emptyset)$ 出发，依次令 $P_t \coloneqq P_{t-1} \leftarrow j_t$，并在 $P_t \setminus P_{t-1}$ 的新增角格内填入 $i_t$ 得到 $Q_t$，最后置 $(P, Q) \coloneqq (P_N, Q_N)$。**半标准性验证**：同一次扫描中若 $i_t = i_{t+1}$，则 $j_t \le j_{t+1}$；由**行插入引理**，若 $x \le x'$，则依次插入 $x$ 再插入 $x'$ 时，后一条挤出路径严格位于前一条右侧，从而新增角格列指标 $c' > c$、行指标 $r' \le r$。因此同一批 $i$ 填入 $Q$ 的格子不可能在同一列出现，必构成水平带（horizontal strip），即 $Q$ 行弱增且列严格增。

  **可逆性**：在 $Q$ 中取最大数 $i$ 所在的最右一格，同时删去两表的这一角格。设从 $P$ 中取出的数为 $x$。逐行向上，每到一行，就从右向左找出第一个严格小于 $x$ 的数，与 $x$ 交换。越过首行时，$x$ 便是与 $i$ 配对的 $j$。如此反复即可按逆序读出全部数对，复原 $A$。

  (1) 与 (2) 中的权重守恒是显然的；转置对称性可通过 Viennot 几何影线构造（在网格中以 $(i, j)$ 处放 $a_{ij}$ 颗点并逐层提取东北边界阶梯线）直接看出该构造关于对角线 $i = j$ 完全对称，故交换行列恰交换 $(P, Q)$。(3) 对 $w = w_1\cdots w_n$，由归纳法断言：每一步插入 $w_t$ 后，$P_t$ 第 $1$ 行第 $c$ 个元素恰是 $w_1\cdots w_t$ 中所有长度为 $c$ 的递增子序列末项的最小值。确实，插入 $w_t$ 时若替换第 $1$ 行最左大于 $w_t$ 的位置 $c$，则以 $w_t$ 结尾且长 $c$ 的递增子序列存在（可接在前一位置元素 $< w_t$ 之后）且末项更小；若附于末尾 $c = \lambda_1 + 1$，则最长递增子序列长度恰好加 $1$。因此 $\lambda_1 = \operatorname{LIS}(w)$；将 $w$ 逆序（等价于对 $P$ 取转置，参见 jeu de taquin 对偶）即得 $\lambda'_1 = \operatorname{LDS}(w)$。若 $\lambda_1 \le r$ 且 $\lambda'_1 \le s$，则 $\lambda$ 含于 $r \times s$ 矩形内，故 $n = |\lambda| \le rs$，反证 Erdős–Szekeres 定理。 $\blacksquare$

### 19.2.2 Littlewood–Richardson 规则与 Knutson–Tao 饱和性

在 $\Lambda$ 的 Schur 基下，乘积结构常数 $s_\mu s_\nu = \sum_\lambda c^\lambda_{\mu\nu} s_\lambda$ 称为 **Littlewood–Richardson（LR）系数**（与第 3.3 节 $\mathrm{GL}_m({\mathbb{C}})$ 不可约表示张量积 $V_\mu \otimes V_\nu \cong \bigoplus_\lambda V_\lambda^{\oplus c^\lambda_{\mu\nu}}$ 及 $S_m \times S_n$ 诱导到 $S_{m+n}$ 的重数完全相同）。为刻画 $c^\lambda_{\mu\nu}$ 的组合正性，引入偏斜形状 $\lambda/\mu$（$\mu \subseteq \lambda$，即 Young 图 $\lambda$ 挖去 $\mu$ 后的格子集）。

> [!NOTE] 定义 19.5（格子词与 jeu de taquin）
> 给定偏斜半标准 Young 表 $T$（行弱增、列严格增），自顶行至底行、每行自右向左依次读取 $T$ 中的填数，得到一个单词 $w(T)$（称为**反向读字**）。称 $w(T)$ 为**格子词**（lattice word / Yamanouchi word），若在 $w(T)$ 的*每一个前缀*中，数字 $i$ 的出现次数不少于数字 $i + 1$ 的出现次数（对一切 $i \ge 1$）。若一个偏斜 SSYT 的反向读字为格子词，则称之为 **Littlewood–Richardson 表**（LR tableau）。

> [!IMPORTANT] 定理 19.6（Littlewood–Richardson 规则与饱和性定理）
> 1. **LR 规则**：对任意分拆 $\mu, \nu, \lambda$（满足 $|\lambda| = |\mu| + |\nu|$ 且 $\mu \subseteq \lambda$），系数 $c^\lambda_{\mu\nu}$ 等于形状为 $\lambda/\mu$、权重等于 $\nu$ 的 Littlewood–Richardson 表的个数（特别地，$c^\lambda_{\mu\nu} \in {\mathbb{Z}}_{\ge 0}$）。其等价表述基于 Schützenberger 的 **jeu de taquin 滑动**（反复将内角空格与其右、下两邻居中较小者交换，相等时取下方，直至滑出外角，从而把偏斜表整流为唯一标准形状 SSYT）：$c^\lambda_{\mu\nu}$ 等于整流为固定 SSYT $U_\nu$ 的形状 $\lambda/\mu$ 的 SSYT 个数。
> 2. **Knutson–Tao 饱和性定理**（1999，陈述）：对任意分拆 $\mu, \nu, \lambda$ 与任意正整数 $N \ge 1$，
>
> $$
> c^{N\lambda}_{N\mu,\, N\nu} > 0 \;\Longleftrightarrow\; c^\lambda_{\mu\nu} > 0.
> $$
>
>     该定理借助三角网格上的**蜂窝模型**（honeycombs，其整数点恰计数 $c^\lambda_{\mu\nu}$）得以证明，并彻底解决了 Horn 猜想（关于两个 Hermite 矩阵之和的特征值谱锥刻画）。

#### 例 19.7（$s_{(2,1)}^2$ 的 LR 分解）

求 $s_{(2,1)} \cdot s_{(2,1)}$（$\mu = \nu = (2, 1)$，$|\lambda| = 6$）。需在 $\lambda/(2,1)$ 中填入两个 $1$ 和一个 $2$，满足行弱增、列严格增且反向读字为格子词。第一行只可填 $1$（否则前缀首字为 $2$ 违背格子词条件）。按新增两格 $1$ 与一格 $2$ 的位置枚举全部合法填法，得：
  
- $\lambda = (4, 2)$：$(1,3),(1,4)$ 填 $1$，$(2,2)$ 填 $2$，读字 $112$（$1$ 个）；
- $\lambda = (4, 1, 1)$：$(1,3),(1,4)$ 填 $1$，$(3,1)$ 填 $2$，读字 $112$（$1$ 个）；
- $\lambda = (3, 3)$：$(1,3),(2,2)$ 填 $1$，$(2,3)$ 填 $2$，读字 $121$（$1$ 个）；
- $\lambda = (3, 2, 1)$：有 $2$ 种——其一 $(1,3),(2,2)$ 填 $1$、$(3,1)$ 填 $2$（读字 $112$）；其二 $(1,3),(3,1)$ 填 $1$、$(2,2)$ 填 $2$（读字 $121$）。
- $\lambda = (3, 1, 1, 1)$：$(1,3),(3,1)$ 填 $1$、$(4,1)$ 填 $2$（读字 $112$，$1$ 个）；
- $\lambda = (2, 2, 2)$：$(2,2),(3,1)$ 填 $1$、$(3,2)$ 填 $2$（读字 $121$，$1$ 个）；
- $\lambda = (2, 2, 1, 1)$：$(2,2),(3,1)$ 填 $1$、$(4,1)$ 填 $2$（读字 $112$，$1$ 个）。

  （注：验算维数。在 $\mathrm{GL}_3$ 上 $s_{(2,1)}(1,1,1) = 8$，平方为 $64$；而上述各形状 $\ell \le 3$ 的维数为 $s_{(4,2)} = 27$、$s_{(4,1,1)} = 10$、$s_{(3,3)} = 10$、$s_{(3,2,1)} = 8$（重数 $2$）、$s_{(2,2,2)} = 1$，总和 $27 + 10 + 10 + 2\cdot 8 + 1 = 64$，精确吻合。）

## 19.3 Grassmannian 与旗流形 Schubert 演算

### 19.3.1 Grassmannian 上同调环、Pieri 与 Giambelli 公式

回调第 11.2 节的复 Grassmannian $\operatorname{Gr}(k, n)$（${\mathbb{C}}^n$ 中全部 $k$ 维子空间构成的光滑射影簇，复维数为 $k(n-k)$）及卷五第 10 章的胞腔上同调。取定标准完全旗 $0 = V_0 \subset V_1 \subset \cdots \subset V_n = {\mathbb{C}}^n$（$V_j = \operatorname{span}(e_1, \dots, e_j)$）。对任一含于 $k \times (n - k)$ 矩形框 $B_{k,n}$ 的分拆 $\lambda = (\lambda_1 \ge \cdots \ge \lambda_k \ge 0)$（满足 $\lambda_1 \le n - k$），定义**Schubert 簇**（Schubert variety）

$$
\Omega_\lambda(V_\bullet) \coloneqq \bigl\{W \in \operatorname{Gr}(k, n) \;\big|\; \dim(W \cap V_{n - k + i - \lambda_i}) \ge i,\ 1 \le i \le k\bigr\}.
$$

其在 $\operatorname{Gr}(k, n)$ 中的复余维数为 $|\lambda|$；对应的开胞腔 $\Omega_\lambda^\circ$（满足精确跃迁维数）同胚于 ${\mathbb{C}}^{k(n-k) - |\lambda|}$。因全部胞腔均为偶数实维，胞腔边缘映射恒为零，故 Schubert 类 $\sigma_\lambda \coloneqq [\Omega_\lambda] \in H^{2|\lambda|}(\operatorname{Gr}(k, n), {\mathbb{Z}})$ 构成 $H^*(\operatorname{Gr}(k, n), {\mathbb{Z}})$ 的自由 ${\mathbb{Z}}$-基（Poincaré 对偶下，当 $|\lambda|+|\mu|=k(n-k)$ 时，$\sigma_\lambda \cdot \sigma_{\mu} = \delta_{\mu, \lambda^\vee} [\mathrm{pt}]$，其中 $\lambda^\vee = (n - k - \lambda_k, \dots, n - k - \lambda_1)$ 为矩形补形旋转 $180^\circ$）。

> [!IMPORTANT] 定理 19.8（Grassmannian 上同调环的 Schur 呈示）
> 存在自然的环同构
>
> $$
> \Phi : \Lambda \big/ I_{k, n} \;\xrightarrow{\ \sim\ }\; H^*(\operatorname{Gr}(k, n), {\mathbb{Z}}), \qquad s_\lambda \longmapsto \begin{cases} \sigma_\lambda, & \lambda \subseteq k \times (n - k), \\ 0, & \text{否则}, \end{cases}
> $$
>
>   其中理想 $I_{k, n}$ 由全体不含于矩形 $k \times (n - k)$ 的 Schur 函数 $s_\lambda$ 张成（亦由 $h_{n-k+1}, \dots, h_n$ 与 $e_{k+1}, e_{k+2}, \dots$ 生成）。在此同构下：
>
> 1. **Pieri 公式**：与单行类 $\sigma_{(r)}$（称为特殊 Schubert 类）相乘满足
>
> $$
> \sigma_\lambda \cdot \sigma_{(r)} = \sum_{\mu} \sigma_\mu,
> $$
>
>     求和遍历全部含于 $k \times (n - k)$ 且 $\mu/\lambda$ 为大小 $r$ 的**水平带**（任意两格不同列）的分拆 $\mu$。
> 2. **Giambelli 公式**：一般 Schubert 类由特殊类经 Jacobi–Trudi 行列式表达：$\sigma_\lambda = \det\bigl(\sigma_{(\lambda_i - i + j)}\bigr)_{1 \le i, j \le k}$。
> 3. **一般相乘**：$\sigma_\mu \cdot \sigma_\nu = \sum_{\lambda \subseteq k \times (n-k)} c^\lambda_{\mu\nu}\,\sigma_\lambda$，系数正是 LR 系数，故恒为非负整数（其几何含义是一般位置平移下三个 Schubert 簇交点的个数）。

#### 例 19.9（经典枚举：${\mathbb{P}}^3$ 中相交于四条一般直线的直线数）

${\mathbb{P}}^3$ 中的直线即 $\operatorname{Gr}(2, 4)$ 的点（复维数 $2 \times 2 = 4$）。所有与给定直线相交的直线构成余维 $1$ 的 Schubert 除子 $\Omega_{(1)}$，其类为 $\sigma_1$。反复应用 Pieri 公式（限制在 $2 \times 2$ 框内）：
  
$$
\sigma_1^2 = \sigma_{(2)} + \sigma_{(1,1)}, \qquad
    \sigma_1^3 = (\sigma_{(2,1)}) + (\sigma_{(2,1)}) = 2\sigma_{(2,1)}, \qquad
    \sigma_1^4 = 2\sigma_{(2,2)} = 2[\mathrm{pt}].
$$

  因此四条一般位置的直线恰有 $2$ 条公共横截直线。

### 19.3.2 完全旗流形、分差算子与 Schubert 多项式

设 $B$ 与 $B^-$ 分别为 $\mathrm{GL}_n({\mathbb{C}})$ 的上、下三角子群。完全旗流形 $\mathrm{Fl}(n) = \mathrm{GL}_n({\mathbb{C}})/B$ 的 Borel 呈示为

$$
H^*(\mathrm{Fl}(n), {\mathbb{Z}}) \cong {\mathbb{Z}}[x_1, \dots, x_n] / (e_1, \dots, e_n),
  \qquad x_i = -c_1(\mathcal{S}_i/\mathcal{S}_{i-1}).
$$

在 Bruhat 分解中，胞腔 $BwB/B$ 的复维数等于逆序数 $\ell(w)$。相反胞腔 $B^-wB/B$ 的复余维数为 $\ell(w)$，其闭包定义次数为 $2\ell(w)$ 的 Schubert 类 $\sigma_w$。

为选取 $H^*(\mathrm{Fl}(n), {\mathbb{Z}})$ 的 Schubert 类在多项式环 ${\mathbb{Z}}[x_1, \dots, x_n]$ 中的典范代表元，Lascoux 与 Schützenberger 引入了作用于 ${\mathbb{Z}}[x_1, \dots, x_n]$ 的**分差算子**（divided difference / Demazure operator）：

$$
\partial_i(f) \coloneqq \frac{f - s_i(f)}{x_i - x_{i+1}} \qquad (1 \le i \le n - 1),
$$

其中 $s_i$ 交换 $x_i$ 与 $x_{i+1}$。因 $f - s_i(f)$ 在 $x_i = x_{i+1}$ 处取零，商必落在 ${\mathbb{Z}}[x_1, \dots, x_n]$ 内。可直接验算 $\partial_i$ 满足**幂零关系与辫关系**（即构成**幂零 Coxeter 代数**（nilCoxeter algebra） 的表示）：

$$
\partial_i^2 = 0, \qquad
  \partial_i \partial_j = \partial_j \partial_i \;(|i - j| \ge 2), \qquad
  \partial_i \partial_{i+1} \partial_i = \partial_{i+1} \partial_i \partial_{i+1},
$$

以及扭曲 Leibniz 律 $\partial_i(fg) = \partial_i(f)\,g + s_i(f)\,\partial_i(g)$。

> [!NOTE] 定义 19.10（Schubert 多项式）
> 设 $w_0 = (n, n-1, \dots, 1) \in S_n$ 为最长元。定义最长元对应的 **Schubert 多项式**为阶梯单项式 $\mathfrak{S}_{w_0}(x) \coloneqq x_1^{n-1} x_2^{n-2} \cdots x_{n-1}$。对任意 $w \in S_n$，取任意满足 $\ell(ws_i) < \ell(w)$ 的 $i$，递归定义
>
> $$
> \mathfrak{S}_{ws_i} \coloneqq \partial_i(\mathfrak{S}_w).
> $$
>
>   因 $\partial_i$ 满足辫关系，由 Matsumoto 约化字定理知 $\mathfrak{S}_w$ 不依赖所取约化分解。由管道梦（pipe dream）公式还可知，它是次数等于 $\ell(w)$ 的非负整系数齐次多项式；在自然嵌入 $S_n \hookrightarrow S_{n+1}$ 下稳定（故同时为全体 $S_\infty$ 定义），当 $w$ 为唯一向右下降在位置 $k$ 的 Grassmannian 置换时，$\mathfrak{S}_w$ 恰退化为 Schur 多项式 $s_{\lambda(w)}(x_1, \dots, x_k)$。

在 Borel 呈示中，$\mathfrak{S}_w$ 代表 $\sigma_w$。设 $\sigma_w^\vee$ 为与 $\sigma_w$ 对偶的 Schubert 基元。由 Kleiman 横截性定理，乘积 $\sigma_u\sigma_v=\sum_w c^w_{uv}\,\sigma_w$ 中，当 $\ell(w)=\ell(u)+\ell(v)$ 时，系数 $c^w_{uv}$ 等于一般位置上代表 $\sigma_u,\sigma_v,\sigma_w^\vee$ 的三个 Schubert 簇的交点数，因而是非负整数。一般旗流形上的 Littlewood–Richardson 问题，就是用排列 $u,v,w$ 的组合数据来计数这些交点。

## 19.4 组合 Hodge 理论与拟阵对数凹性

### 19.4.1 拟阵的 Bergman 扇与 Chow 环

回调卷九第 8 章的无环拟阵（loopless matroid）$M = (E, \mathcal{F})$：有限基集 $E = \{0, 1, \dots, m\}$（通常 $m + 1$ 个元素），秩为 $r \coloneqq d + 1$（$d \ge 0$），$\mathcal{L}(M)$ 为其**平坦格**（lattice of flats），记 $\mathcal{P}(M) \coloneqq \mathcal{L}(M) \setminus \{\emptyset, E\}$ 为全体**非空真平坦**集合。拟阵的**特征多项式**（characteristic polynomial）定义为

$$
\chi_M(t) \coloneqq \sum_{F \in \mathcal{L}(M)} \mu(\emptyset, F)\,t^{r - \operatorname{rank}(F)} = \sum_{k=0}^r (-1)^k w_k\,t^{r-k},
$$

其中 $\mu$ 为平坦格上的 Möbius 函数，非负整数 $w_k$ 称为第 $k$ 个**无符号 Whitney 数**（对图形拟阵 $M(G)$，图 $G$ 的色多项式为 $P_G(t) = t^{c(G)} \chi_{M(G)}(t)$）。由于 $\chi_M(1) = 0$，可定义**约化特征多项式**（reduced characteristic polynomial）

$$
\overline{\chi}_M(t) \coloneqq \frac{\chi_M(t)}{t - 1} = \sum_{k=0}^d (-1)^k \mu^k\,t^{d-k}, \qquad \mu^k \in {\mathbb{Z}}_{>0}.
$$

> [!NOTE] 定义 19.11（拟阵的 Chow 环（Feichtner–Yuzvinsky 呈示））
> 设 $M$ 为基集 $E$ 上秩为 $d + 1$ 的无环拟阵。引入以非空真平坦 $F \in \mathcal{P}(M)$ 为下标的变元 $x_F$，定义**拟阵 Chow 环** $A^*(M)$ 为交换分次环 ${\mathbb{R}}[x_F : F \in \mathcal{P}(M)] / (I_M + J_M)$，其中：
>
> 1. **Stanley–Reisner 不可比关系** $I_M \coloneqq \bigl\langle x_F x_G \;\big|\; F, G \in \mathcal{P}(M) \text{ 互不包含}\bigr\rangle$；
> 2. **线性等价关系** $J_M \coloneqq \bigl\langle \sum_{F \ni i} x_F - \sum_{G \ni j} x_G \;\big|\; i, j \in E\bigr\rangle$（等价地，对任意 $i \ne j$ 有 $\sum_{i \in F \not\ni j} x_F = \sum_{j \in G \not\ni i} x_G$）。
>
>   几何上，当 $M$ 可在 ${\mathbb{C}}$ 上实现为超平面排列的补集 $U \subset {\mathbb{P}}^d$ 时，$A^*(M)$ 恰为将所有非空真平坦所对应子空间依维数递增依次吹胀（De Concini–Procesi 极佳紧化）所得光滑射影簇 $X_M$的实系数 Chow / 上同调环 $H^{2*}(X_M, {\mathbb{R}})$。

$A^*(M)$ 是集中在度数 $0 \le k \le d$ 的 Artin Gorenstein 分次代数：存在唯一的线性**度映射** $\deg : A^d(M) \xrightarrow{\sim} {\mathbb{R}}$，满足对任意长度 $d$ 的真平坦极大链 $F_1 \subsetneq F_2 \subsetneq \cdots \subsetneq F_d$ 都有 $\deg(x_{F_1} x_{F_2} \cdots x_{F_d}) = 1$。特别地，定义两个典范类 $\alpha, \beta \in A^1(M)$：取任意基元 $i \in E$，令

$$
\alpha \coloneqq \sum_{F \ni i} x_F, \qquad \beta \coloneqq \sum_{G \not\ni i} x_G
$$

（由线性关系 $J_M$ 知 $\alpha$ 与 $\beta$ 均不依赖 $i$ 的选取，在可实现情形，它们分别来自原射影嵌入和坐标取倒数后的超平面类）。计算表明，约化特征多项式的系数恰由 $\alpha, \beta$ 的混合交数给出：

$$
\mu^k = \deg\bigl(\alpha^{d-k} \beta^k\bigr) \qquad (0 \le k \le d).
$$

### 19.4.2 Kähler 包装与 Heron–Rota–Welsh 猜想

对于非空真子集 $S \subsetneq E$，若函数 $c : 2^E \to {\mathbb{R}}$ 满足 $c(\emptyset) = c(E) = 0$ 及严格次模性 $c(S_1) + c(S_2) > c(S_1 \cup S_2) + c(S_1 \cap S_2)$（只要 $S_1, S_2$ 互不包含），则称 $\ell = \sum_{F \in \mathcal{P}(M)} c(F) x_F \in A^1(M)$ 为**丰沛锥**（ample cone）$\mathcal{K}(M)$ 中的元素（例如 $c(F) = |F|(|E| - |F|)$ 即给出一个典范丰沛类，且 $\alpha, \beta$ 均位于闭包 $\overline{\mathcal{K}(M)}$ 内）。

> [!IMPORTANT] 定理 19.12（Adiprasito–Huh–Katz 组合 Kähler 包装定理）
> 设 $M$ 为秩 $d + 1$ 的无环拟阵，$\ell \in \mathcal{K}(M)$ 为任意丰沛类。对照卷五第 18 章紧 Kähler 流形的 Hodge 定理，拟阵 Chow 环 $A^*(M)$ 满足以下三条性质：
>
> 1. **Poincaré 对偶（PD）**：对每个 $0 \le k \le d$，双线性配对 $A^k(M) \times A^{d-k}(M) \to {\mathbb{R}}$，$(a, b) \mapsto \deg(ab)$ 非退化（特别地 $\dim A^k(M) = \dim A^{d-k}(M)$）。
> 2. **Hard Lefschetz（HL）**：对每个 $0 \le k \le d/2$，乘法映射 $L_\ell^{d-2k} : A^k(M) \to A^{d-k}(M)$，$a \mapsto \ell^{d-2k} a$ 为线性同构。
> 3. **Hodge–Riemann 双线性关系（HR）**：对每个 $0 \le k \le d/2$，定义本原空间 $P^k(M) \coloneqq \operatorname{ker}\bigl(L_\ell^{d-2k+1} : A^k(M) \to A^{d-k+1}(M)\bigr)$，则对称双线性型
>
> $$
> Q^k_\ell(a, b) \coloneqq (-1)^k \deg\bigl(a b\,\ell^{d-2k}\bigr)
> $$
>
>     在 $P^k(M)$ 上严格正定。

> [!IMPORTANT] 推论 19.13（Heron–Rota–Welsh 对数凹性定理）
> 对任意无环拟阵 $M$，约化特征多项式与原特征多项式的系数均满足对数凹性：
>
> $$
> (\mu^k)^2 \ge \mu^{k-1} \mu^{k+1} \quad (1 \le k \le d - 1), \qquad
>     w_k^2 \ge w_{k-1} w_{k+1} \quad (1 \le k \le r - 1).
> $$
>
>   特别地，任何有限图的色多项式系数绝对值序列均单峰且对数凹。

**证明.** 固定 $1\le k\le d-1$。这里用到上述定理的一次混合形式：对丰沛类 $\ell_1,\dots,\ell_{d-2}$，配对 $Q(a,b)=\deg(ab\,\ell_1\cdots\ell_{d-2})$ 在 $A^1(M)$ 上的惯性指数为 $(1,\dim A^1-1)$，且丰沛类的混合顶交数为正。取 $u,v\in\mathcal K(M)$，则 $Q(u,u)>0$。由 Sylvester 惯性定理，$u,v$ 的 Gram 矩阵
  
$$
\begin{pmatrix} \deg(u^2 \ell_1\cdots\ell_{d-2}) & \deg(uv\,\ell_1\cdots\ell_{d-2}) \\ \deg(uv\,\ell_1\cdots\ell_{d-2}) & \deg(v^2 \ell_1\cdots\ell_{d-2}) \end{pmatrix}
$$

  不可能正定（否则 $Q$ 将有两个正特征值），故其行列式必 $\le 0$，即 Alexandrov–Fenchel 型不等式
  
$$
\deg(uv\,\ell_1\cdots\ell_{d-2})^2 \ge \deg(u^2\,\ell_1\cdots\ell_{d-2})\,\deg(v^2\,\ell_1\cdots\ell_{d-2}).
$$

  取 $\ell_1 = \cdots = \ell_{d-k-1} \to \alpha$、$\ell_{d-k} = \cdots = \ell_{d-2} \to \beta$ 及 $u \to \alpha, v \to \beta$，由连续性立即得到 $(\mu^k)^2 \ge \mu^{k-1}\mu^{k+1}$。最后因 $\chi_M(t) = (t - 1)\overline{\chi}_M(t)$ 给出 $w_k = \mu^k + \mu^{k-1}$，两个非负对数凹序列与二项卷积（或直接展开 $(a+b)^2 - (c+a)(b+d) \ge 0$ 由 $\mu^k/\mu^{k-1}$ 递减）立得 $w_k^2 \ge w_{k-1} w_{k+1}$。 $\blacksquare$

组合 Hodge 理论的关键在于无需假设拟阵可实现。对于独立集计数，更强的 **Mason 猜想** 可由 Lorentz 多项式理论证明：设 $n=|E|$，$I_k$ 为大小为 $k$ 的独立集数，则 $I_k^2 \ge \frac{k+1}{k}\cdot\frac{n-k+1}{n-k}\,I_{k-1}I_{k+1}$（$1\le k<n$）。

> [!WARNING] 对数凹性与强对数凹性的区分，以及不可实现拟阵
> 并非所有组合单峰序列都来自射影簇上同调。例如 **Vámos 拟阵**（$8$ 元秩 $4$ 拟阵）在任何域上都不可线性实现，因而不能用上述复超平面排列的紧化构造；但定理 19.12 对它依然成立。另一方面，单纯从 $w_k$ 对数凹（$w_k^2 \ge w_{k-1}w_{k+1}$）*并不能*推出其生成多项式全为实根（例如某些图形拟阵色多项式有复根），反之实根性经 Newton 不等式必蕴含超对数凹性。

## 19.5 代码：RSK、Cauchy 恒等式与 $K_4$ 拟阵 Chow 环

——

#### Python / SymPy / NumPy：RSK 验证、Schubert 多项式与拟阵 Hodge–Riemann 关系

下方脚本完成三组核验：(A) 实现 Schensted 行插入与逆 RSK 映射，遍历全部 $n \le 6$ 的 $873$ 个排列验证双射性与最长递增子序列定理 $\lambda_1 = \operatorname{LIS}(w)$，并用钩–内容公式验证 $m = 3, d \le 5$ 时 Cauchy 恒等式维度计数 $\sum_{\lambda \vdash d, \ell \le m} s_\lambda(1^m)^2 = \binom{m^2+d-1}{d}$；(B) 用分差算子 $\partial_i$ 递归生成 $S_3$ 全部 $6$ 个 Schubert 多项式；(C) 显式构造完全图 $K_4$ 图形拟阵（$13$ 个非空真平坦、秩 $3$）的 Chow 环 $A^*(M(K_4))$，解出精确度矩阵 $\deg(x_F x_G)$ 并检验 $A^1$ 上双线性型 $Q$ 的特征值符号（恰为 $1$ 正 $7$ 负）及色多项式对数凹性。

```python
import bisect, itertools, math
from fractions import Fraction
import numpy as np
import sympy as sp

def rsk_insert(P, val):
    P = [list(row) for row in P]
    cur = val
    for r, row in enumerate(P):
        idx = next((j for j, v in enumerate(row) if v > cur), None)
        if idx is None:
            row.append(cur)
            return P, r, len(row) - 1
        cur, row[idx] = row[idx], cur
    P.append([cur])
    return P, len(P) - 1, 0

def rsk_pairs(pairs):
    P, Q = [], []
    for i, j in pairs:
        P, r, _ = rsk_insert(P, j)
        (Q.append([i]) if r == len(Q) else Q[r].append(i))
    return P, Q

def rsk_inv(P, Q):
    P, Q, out = [list(r) for r in P], [list(r) for r in Q], []
    while any(Q):
        mq, mc, mr = max((v, c, r) for r, row in enumerate(Q) for c, v in enumerate(row))
        Q[mr].pop(mc)
        cur = P[mr].pop(mc)
        if not Q[mr]:
            Q.pop(mr); P.pop(mr)
        for r in range(mr - 1, -1, -1):
            idx = max(j for j, v in enumerate(P[r]) if v < cur)
            cur, P[r][idx] = P[r][idx], cur
        out.append((mq, cur))
    return out[::-1]

def lis_len(seq):
    tails = []
    for v in seq:
        k = bisect.bisect_left(tails, v)
        if k == len(tails): tails.append(v)
        else: tails[k] = v
    return len(tails)

# (A) Verify RSK bijection and LIS = lambda-1 for all n <= 6
cnt = 0
for n in range(1, 7):
    for p in itertools.permutations(range(1, n + 1)):
        pairs = [(i + 1, p[i]) for i in range(n)]
        P, Q = rsk_pairs(pairs)
        assert rsk_inv(P, Q) == pairs and len(P[0]) == lis_len(p)
        cnt += 1
print(f"RSK verified for {cnt} permutations (n<=6).")
for pairs in [[(1,2), (1,2), (2,1)], [(1,2), (2,1), (2,2)]]:
    assert rsk_inv(*rsk_pairs(pairs)) == pairs

# Hook-content formula for partitions with at most three rows
def dim3(lam):
    ans = Fraction(1)
    for i, size in enumerate(lam):
        for j in range(size):
            hook = size - j + sum(k > j for k in lam[i+1:])
            ans *= Fraction(3 + j - i, hook)
    return ans

for d in range(1, 6):
    total = sum(dim3((a,b,c))**2
                for a,b,c in itertools.product(range(d+1), repeat=3)
                if a >= b >= c and a+b+c == d)
    assert total == math.comb(8+d, d)
    print("Cauchy:", d, total)

# (B) S-3 Schubert polynomials via divided differences
x1, x2, x3 = sp.symbols("x1 x2 x3")
xs = [x1, x2, x3]
def ddiff(f, i):
    g = f.subs({xs[i]: xs[i+1], xs[i+1]: xs[i]}, simultaneous=True)
    return sp.expand(sp.cancel((f - g) / (xs[i] - xs[i+1])))

schub = {(3, 2, 1): x1**2 * x2}
queue = [(3, 2, 1)]
while queue:
    w = queue.pop(0)
    for i in range(2):
        if w[i] > w[i+1]:
            u = list(w); u[i], u[i+1] = u[i+1], u[i]; u = tuple(u)
            if u not in schub:
                schub[u] = ddiff(schub[w], i); queue.append(u)
print("S_3 Schubert:", {w: str(schub[w]) for w in sorted(schub)})

# (C) K-4 graphical matroid Chow ring A*(M(K-4))
flats = [frozenset([i]) for i in range(6)] + [
    frozenset([0,1,3]), frozenset([0,2,4]), frozenset([1,2,5]),
    frozenset([3,4,5]), frozenset([0,5]), frozenset([1,4]), frozenset([2,3])
]
nf = len(flats)
A_lin = np.array([
    [(1 if (0 in F and j not in F) else (-1 if (j in F and 0 not in F) else 0)) for F in flats]
    for j in range(1, 6)
], dtype=float)
key = lambda a, b: (a, b) if a <= b else (b, a)
vlist = [key(a, b) for a in range(nf) for b in range(a, nf)]
vidx = {k: i for i, k in enumerate(vlist)}
rows, rhs = [], []
for a in range(nf):
    for b in range(a, nf):
        if not (flats[a] <= flats[b] or flats[b] <= flats[a]):
            r = np.zeros(len(vlist)); r[vidx[(a, b)]] = 1.0; rows.append(r); rhs.append(0.0)
r0 = np.zeros(len(vlist)); r0[vidx[(0, 6)]] = 1.0; rows.append(r0); rhs.append(1.0)
for i in range(6):
    for j in range(i + 1, 6):
        c = {k: (1 if (i in F and j not in F) else (-1 if (j in F and i not in F) else 0))
             for k, F in enumerate(flats)}
        for h in range(nf):
            r = np.zeros(len(vlist))
            for k, val in c.items():
                if val: r[vidx[key(k, h)]] += val
            rows.append(r); rhs.append(0.0)
system = sp.Matrix(np.array(rows, dtype=int).tolist())
sol, = sp.linsolve((system, sp.Matrix([int(b) for b in rhs])))
assert all(v.is_Integer for v in sol)
D = np.zeros((nf, nf))
for (a, b), idx in vidx.items(): D[a, b] = D[b, a] = sol[idx]
_, _, Vt = np.linalg.svd(A_lin)
N = Vt[np.linalg.matrix_rank(A_lin):].T
eigs = np.sort(np.linalg.eigvalsh(N.T @ D @ N))
print("K_4 self-intersections:", Fraction(D[0,0]).limit_denominator(5),
      Fraction(D[6,6]).limit_denominator(5), Fraction(D[10,10]).limit_denominator(5))
print("K_4 HR eigenvalues (A^1):", np.round(eigs, 4))
t = sp.Symbol("t")
poly = sp.Poly(t*(t-1)*(t-2)*(t-3), t)
w = [abs(a) for a in poly.all_coeffs()]
assert all(b*b >= a*c for a,b,c in zip(w, w[1:], w[2:]))
```

  **运行结果与解读**：(A) 全部 $873$ 个排列（$1!+2!+3!+4!+5!+6! = 873$）均满足逆 RSK 精确还原与 $\lambda_1 = \operatorname{LIS}(w)$；对 $m = 3$，$d = 1,\dots,5$ 的 $\sum_{\lambda \vdash d, \ell \le 3} s_\lambda(1,1,1)^2$ 依次为 $9, 45, 165, 495, 1287$，精确等于 $\binom{8+d}{d}$。(B) 所得 $S_3$ 的 $6$ 个 Schubert 多项式依次为 $1, x_1+x_2, x_1, x_1x_2, x_1^2, x_1^2x_2$，全为非负整系数。(C) $K_4$ 图形拟阵有 $6$ 条边（秩 $1$ 平坦）、$4$ 个三角形与 $3$ 个对边匹配（秩 $2$ 平坦），共 $13$ 个非空真平坦；$5$ 个独立线性关系给出 $\dim A^1 = 8$。精确解出 $\deg(x_e^2) = -2$、$\deg(x_T^2) = -1$、$\deg(x_M^2) = -1$，且 $A^1$ 上配对矩阵 $Q$ 的 $8$ 个特征值为 $-4.3723, -3, -3, -3, -3, -3, -1, +1.3723$，恰好 $1$ 个正特征值与 $7$ 个负特征值（且对全一向量 $\ell = \sum x_F$ 有 $\deg(\ell^2) = 17 > 0$），数值检验了定理 19.12 中 $d = 2, k = 1$ 情形的 Hodge–Riemann 双线性关系。而 $K_4$ 图形拟阵的特征多项式 $\chi_{K_4}(t) = t^3 - 6t^2 + 11t - 6$（约化 $\overline{\chi}_{K_4}(t) = t^2 - 5t + 6$）系数显然满足 $5^2 = 25 \ge 6$ 与 $6^2 = 36 \ge 11, 11^2 = 121 \ge 36$。

——

> [!NOTE] 不变量账本与跨章联系：代数组合
> - **表示论与 Hopf 对偶**。Frobenius 特征映射把对称群特征标环与对称函数环 $\Lambda$ 等距同构（第 3、15 章），把 $\operatorname{Ind}$/$\operatorname{Res}$ 化为乘法/余乘法，把不同阶对称群表示的外张量积经归纳后化为 Schur 函数乘积。同阶表示的内张量积则对应 Kronecker 积。
> - **几何实现**。$H^*(\operatorname{Gr}(k,n), {\mathbb{Z}}) \cong \Lambda/I_{k,n}$ 将组合 LR 系数化为 Schubert 簇的交数（第 11 章）；旗流形 $\mathrm{Fl}(n)$ 上的分差算子直接接续第 15 章 Weyl 群与第 20 章 Hecke 代数及 Soergel 双模。
> - **非几何 Kähler 包装**。拟阵 Chow 环的 Hodge–Riemann 关系（定理 19.12）在无任何光滑复流形承载的条件下，复制了卷五第 18 章的紧 Kähler 流形 Hodge 指标定理，并与第 20 章 Soergel 双模 Hodge 理论共同构成“组合 Hodge 理论”双壁。

## 本章习题

1. **19.1** **[基础]**
    利用对称函数恒等式 $e_2 = s_{(1,1)}$ 与 Pieri/LR 规则计算 $e_2^2$ 的 Schur 基展开（并直接展开单项式验证系数）；同时在 $H^*(\operatorname{Gr}(2, 4), {\mathbb{Z}})$ 中用 Pieri 公式计算 $\sigma_1^4$ 与 $\sigma_{(2)}^2$，解释二者的几何含义（${\mathbb{P}}^3$ 中与四条一般直线相交的直线数，以及经过两个给定异点的直线数）。
2. **19.2** **[基础]**
    对分拆 $\lambda = (2, 1)$，显式写出 Jacobi–Trudi 行列式 $\det(h_{\lambda_i - i + j})_{1 \le i, j \le 2}$ 与对偶行列式 $\det(e_{\lambda'_i - i + j})_{1 \le i, j \le 2}$，将它们化为单项对称函数 $m_{(2,1)}, m_{(1,1,1)}$ 的线性组合，并与直接枚举 $\operatorname{SSYT}(2, 1)$ 所得结果及 Kostka 数 $K_{(2,1),\mu}$ 核对。
3. **19.3** **[进阶]**
    设矩阵 $A \in \mathrm{Mat}_{\infty \times \infty}^{\mathrm{fin}}({\mathbb{Z}}_{\ge 0})$ 经 RSK 双射映至 $(P, Q)$。(a) 利用 $A \mapsto (P, Q)$ 与 $A^\top \mapsto (Q, P)$ 的对称性（可结合 $n = 3$ 全部 $6$ 个排列显式验证），证明 $S_n$ 中对合（满足 $w^2 = \mathrm{id}$ 的排列）个数等于 $\sum_{\lambda \vdash n} f^\lambda$，其中 $f^\lambda = |\operatorname{SYT}(\lambda)|$；(b) 验证 $n = 4$ 的对合个数等于 $10$，并写出 $S_n$ 对合计数指数生成函数 $\exp(x + x^2/2)$（衔接卷九第 1 章）与 Schur 求和 $\sum_\lambda s_\lambda(x) = \prod_i(1 - x_i)^{-1} \prod_{i < j}(1 - x_i x_j)^{-1}$ 的联系。
4. **19.4** **[进阶]**
    利用 Lascoux–Schützenberger 分差算子 $\partial_1, \partial_2$，从 $\mathfrak{S}_{321} = x_1^2 x_2$ 出发手工逐一计算 $S_3$ 全部 $6$ 个 Schubert 多项式，并验证：(a) $\partial_1 \partial_2 \partial_1(\mathfrak{S}_{321}) = \partial_2 \partial_1 \partial_2(\mathfrak{S}_{321}) = 1$；(b) 对每个 Grassmannian 置换（下降位置唯一），其 Schubert 多项式恰等于对应 Schur 多项式；(c) 在 $H^*(\mathrm{Fl}(3), {\mathbb{Z}}) = {\mathbb{Z}}[x_1, x_2, x_3]/(e_1, e_2, e_3)$ 中验证 $\mathfrak{S}_{213} \cdot \mathfrak{S}_{132} = \mathfrak{S}_{312} + \mathfrak{S}_{231}$。
5. **19.5** **[挑战]**
    对于完全图 $K_4$ 的图形拟阵 $M(K_4)$（$6$ 条边，$13$ 个非空真平坦，秩 $r = 3, d = 2$）：(a) 利用 Chow 环线性关系与不可比关系，严格推导出所有自交数 $\deg(x_e^2) = -2$（边 $e$）、$\deg(x_T^2) = -1$（三角形 $T$）与 $\deg(x_M^2) = -1$（对边匹配 $M$）；(b) 验证类 $\alpha = \sum_{F \ni e_0} x_F$ 与 $\beta = \sum_{G \not\ni e_0} x_G$ 满足 $\deg(\alpha^2) = 1, \deg(\alpha\beta) = 5, \deg(\beta^2) = 6$，对照约化特征多项式 $\overline{\chi}_{K_4}(t) = t^2 - 5t + 6$；(c) 说明由 $Q(\alpha, \alpha) > 0$ 与 $\dim A^1 = 8$ 上对称矩阵 $Q$ 的符号特征 $(1, 7)$，直接推出 $Q$ 限制在 $\ell^\perp$（任意满足 $\deg(\ell^2) > 0$ 的类 $\ell \in A^1$）上严格负定，即 $1$ 维 Hodge–Riemann 指标定理。
6. **19.6** **[编程]**
    编写 Python 脚本（可基于第 19.5 节代码扩展）：(a) 验证 $n = 1, \dots, 6$ 全部 $873$ 个排列经 RSK 所得形状第一行长度等于最长递增子序列长度、第一列长度等于最长递减子序列长度；(b) 实现基于 LR 规则（反向读字为格子词）或双变元多项式乘积分解的 $c^\lambda_{\mu\nu}$ 计算器，核验 $s_{(2,1)}^2$ 的全部 $8$ 项展开与 $\mathrm{GL}_3$ 维数恒等式 $8^2 = 64$；(c) 对均匀拟阵 $U_{3, 5}$ 构造其 Chow 环 $A^1$ 的度矩阵并验证 Hodge–Riemann 符号特征恰为 $(1, \dim A^1 - 1)$。
