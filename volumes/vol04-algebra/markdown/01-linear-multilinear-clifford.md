# 第 1 章 高等线性与多重线性代数

> [!TIP] 本章要解决的三个分类问题
> 线性代数的高等部分围绕三个分类问题展开。第一，给定有限维向量空间 $V$ 上的线性算子 $T$，在相似变换 $T \mapsto S T S^{-1}$ 下它的完全不变量是什么；第二，给定 $V$ 上的双线性型，在基变换 $G \mapsto P^{\mathsf T} G P$（合同）下它的完全不变量是什么；第三，如何从 $V$ 出发，以泛性质而非坐标构造出张量积、张量代数、对称代数、外代数与 Clifford 代数，并在其中读出行列式与旋量。
>
>   本卷的三大试水宇宙为这些问题提供对照。在算术宇宙中，有限阿贝尔群即有限的 ${\mathbb{Z}}$-模，${\mathbb{Z}}/4$ 与 ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/2$ 阶相同而不同构；二次域 ${\mathbb{Q}}(\sqrt d)$ 的范数 $x^2 - d y^2$ 是一个二元二次型，其判别式 $-d$ 在模平方的意义下决定了这个二次域。在几何宇宙中，把 $T$ 作用下的 $V$ 看成多项式环 $k[x]$ 上的模 $V_T$，其支集由 $m_T$ 的不可约因子组成（$k$ 代数闭时即 $T$ 的特征值）；$\operatorname{Sym}(V^*) \cong k[x_1, \dots, x_n]$ 是 $V$ 上的多项式函数环，二次型是其中的二次齐次元。在非交换线性宇宙中，$M_n(k)$ 中的相似类就是 $\mathrm{GL}_n(k)$ 的共轭轨道，而 $\operatorname{C\ell}({\mathbb{R}}^2, -x^2-y^2)$ 恰好是四元数代数 $\mathbb{H}$。三者的共同点是：$k[x]$-模的不变因子与 ${\mathbb{Z}}$-模的不变因子遵循同一个 PID 结构定理（第 5.1 节），而 ${\mathbb{Z}}/4 \not\cong {\mathbb{Z}}/2\oplus{\mathbb{Z}}/2$ 与 $J_2(1) \not\sim I_2$ 是同一现象在 ${\mathbb{Z}}$ 与 $k[x]$ 上的两种表现。

本章 $k$ 表示域，$V$ 表示 $k$ 上的 $n$ 维向量空间，$T \in \operatorname{End}_k(V)$。矩阵 $A \in M_n(k)$ 等同于 $k^n$ 上的算子 $v \mapsto Av$。特征多项式记 $\chi_T(x) = \det(xI - T)$，它是首一 $n$ 次多项式。

## 1.1 不变子空间、有理标准型与 Jordan 标准型

### 1.1.1 不变子空间、最小多项式与 Cayley–Hamilton 定理

> [!NOTE] 定义 1.1（不变子空间与 $k[x]$-模 $V_T$）
> 子空间 $U \subseteq V$ 称为 **$T$-不变子空间**（$T$-invariant subspace），若 $T(U) \subseteq U$。令 $f \cdot v \coloneqq f(T)v$（$f \in k[x]$），$V$ 成为 $k[x]$-模，记为 $V_T$。$T$-不变子空间恰为 $V_T$ 的 $k[x]$-子模；与 $T, T'$ 交换的线性映射 $S\colon V \to V'$（$ST = T'S$）恰为 $k[x]$-模同态；于是 $T$ 与 $T'$ **相似**（similar，即存在可逆 $S$ 使 $T' = STS^{-1}$）当且仅当 $V_T \cong V'_{T'}$ 作为 $k[x]$-模。

代入同态 $\mathrm{ev}_T\colon k[x] \to \operatorname{End}_k(V)$，$f \mapsto f(T)$，是 $k$-代数同态。因 $\dim_k \operatorname{End}_k(V) = n^2 < \infty$，$I, T, \dots, T^{n^2}$ 线性相关，故 $\operatorname{ker} \mathrm{ev}_T \ne 0$。$k[x]$ 是主理想整环，于是：

> [!NOTE] 定义 1.2（最小多项式）
> $\operatorname{ker} \mathrm{ev}_T$ 的唯一首一生成元记为 $m_T$，称为 $T$ 的**最小多项式**（minimal polynomial）。于是 $f(T) = 0 \iff m_T \mid f$，且 $k[T] \cong k[x]/(m_T)$。对 $v \in V$，理想 $\{f : f(T)v = 0\}$ 的首一生成元记为 $m_{T,v}$（$v$ 的 $T$-零化多项式），子空间 $Z(v) \coloneqq k[T]v$ 称为由 $v$ 生成的**循环子空间**（cyclic subspace）。

> [!IMPORTANT] 命题 1.3（最小多项式的根即特征值）
> $\lambda \in k$ 是 $T$ 的特征值当且仅当 $m_T(\lambda) = 0$。

**证明.** 若 $Tv = \lambda v$，$v \ne 0$，则 $0 = m_T(T)v = m_T(\lambda)v$，故 $m_T(\lambda) = 0$。反之，写 $m_T = (x - \lambda)g$，因 $\deg g < \deg m_T$ 有 $g(T) \ne 0$，取 $v$ 使 $w = g(T)v \ne 0$，则 $(T - \lambda)w = m_T(T)v = 0$。 $\blacksquare$

对首一多项式 $f = x^d + c_{d-1}x^{d-1} + \dots + c_0$，其**友矩阵**（companion matrix）为

$$
C(f) = \begin{pmatrix} 0 & & & -c_0 \\ 1 & 0 & & -c_1 \\ & \ddots & \ddots & \vdots \\ & & 1 & -c_{d-1} \end{pmatrix} \in M_d(k).
$$

> [!IMPORTANT] 引理 1.4（循环子空间）
> 设 $v \ne 0$，$d = \deg m_{T,v}$。则 $v, Tv, \dots, T^{d-1}v$ 是 $Z(v)$ 的基，$T|_{Z(v)}$ 在此基下的矩阵为 $C(m_{T,v})$，且对任意首一 $f$ 有 $\det(xI - C(f)) = f$。

**证明.** 若 $\sum_{j<d} a_j T^j v = 0$ 非平凡，则得到次数小于 $d$ 的非零多项式零化 $v$，矛盾；任意 $f(T)v = r(T)v$，其中 $r$ 为 $f$ 除以 $m_{T,v}$ 的余式，故它们张成 $Z(v)$。由 $T(T^j v) = T^{j+1}v$（$j < d-1$）与 $T^d v = -\sum_j c_j T^j v$ 即得矩阵为 $C(m_{T,v})$。对 $\det(xI - C(f))$ 沿第一行展开：$(1,1)$ 位余子式是 $\det(xI - C(f_1))$，其中 $f_1 = x^{d-1} + c_{d-1}x^{d-2} + \dots + c_1$；$(1,d)$ 位的余子式是对角元全为 $-1$ 的上三角阵的行列式 $(-1)^{d-1}$，代数余子式符号为 $(-1)^{1+d}$。于是 $\det(xI - C(f)) = x f_1 + c_0 = f$，对 $d$ 归纳即得。 $\blacksquare$

> [!IMPORTANT] 定理 1.5（Cayley–Hamilton 定理）
> 对任意域 $k$ 与 $T \in \operatorname{End}_k(V)$，有 $\chi_T(T) = 0$。因而 $m_T \mid \chi_T$，$\deg m_T \le n$。

**证明.** 只需证 $\chi_T(T)v = 0$ 对每个 $v \ne 0$ 成立。令 $Z = Z(v)$，$f = m_{T,v}$。把引理 1.4 中 $Z$ 的基扩充为 $V$ 的基，$T$ 的矩阵成为分块上三角形 $\left(\begin{smallmatrix} C(f) & * \\ 0 & B \end{smallmatrix}\right)$，故 $\chi_T = \det(xI - C(f))\det(xI - B) = f \cdot \chi_B$。于是 $\chi_T(T)v = \chi_B(T)\bigl(f(T)v\bigr) = 0$。 $\blacksquare$

#### 例 1.6（由最小多项式识别投影）

  设 $A = \left(\begin{smallmatrix} 0 & -1 & 1 \\ 1 & 2 & -1 \\ 1 & 1 & 0 \end{smallmatrix}\right) \in M_3({\mathbb{Q}})$。$\chi_A = x(x-1)^2$，由定理 1.5 与命题 1.3，$m_A \in \{x(x-1), x(x-1)^2\}$。直接计算得 $A^2 = A$，故 $m_A = x(x-1)$。第 1.1.2 节的推论 1.9 将说明 $A$ 可对角化，它是 ${\mathbb{Q}}^3$ 沿直线 $\operatorname{ker} A$ 到平面 $\operatorname{im} A$ 的投影。

### 1.1.2 广义特征空间分解与幂零算子的结构

> [!IMPORTANT] 引理 1.7（核分解引理）
> 设 $f = f_1 f_2 \cdots f_s$，其中 $f_i \in k[x]$ 两两互素。则 $\operatorname{ker} f(T) = \bigoplus_{i} \operatorname{ker} f_i(T)$，并且存在多项式 $h_i$ 使 $p_i \coloneqq h_i(T)$ 在 $\operatorname{ker} f(T)$ 上是到第 $i$ 个直和项的投影。

**证明.** 令 $g_i = \prod_{j \ne i} f_j$。任一不可约多项式若整除 $g_1$，则整除某 $f_j$（$j \ne 1$），从而不整除 $g_j$；故 $\gcd(g_1, \dots, g_s) = 1$，存在 $a_i$ 使 $\sum_i a_i g_i = 1$。令 $h_i = a_i g_i$。在 $W = \operatorname{ker} f(T)$ 上 $\sum_i p_i = \mathrm{id}$，且 $f_i(T)p_i = a_i(T)f(T) = 0$，故 $p_i W \subseteq \operatorname{ker} f_i(T)$，这给出 $W = \sum_i \operatorname{ker} f_i(T)$（显然 $\operatorname{ker} f_i(T) \subseteq W$）。若 $\sum_i w_i = 0$，$w_i \in \operatorname{ker} f_i(T)$：当 $i \ne j$ 时 $f_j \mid g_i$，故 $p_i w_j = 0$，从而 $w_j = \sum_i p_i w_j = p_j w_j$；把 $p_j$ 作用于 $\sum_i w_i = 0$ 得 $w_j = 0$。 $\blacksquare$

> [!IMPORTANT] 定理 1.8（准素分解）
> 设 $m_T = \pi_1^{e_1} \cdots \pi_s^{e_s}$，$\pi_i$ 为互异的首一不可约多项式，令 $V_i = \operatorname{ker} \pi_i(T)^{e_i}$。则
>
> 1. $V = V_1 \oplus \dots \oplus V_s$，每个 $V_i$ 是 $T$-不变的，到 $V_i$ 的投影是 $T$ 的多项式；
> 2. $T|_{V_i}$ 的最小多项式为 $\pi_i^{e_i}$；
> 3. $\chi_{T|_{V_i}} = \pi_i^{r_i}$，$r_i \deg \pi_i = \dim V_i$，且 $\chi_T = \prod_i \pi_i^{r_i}$。特别地，$m_T$ 与 $\chi_T$ 有相同的不可约因子，且 $\chi_T \mid m_T^n$。

**证明.** (1) 对 $f = m_T$ 与 $f_i = \pi_i^{e_i}$ 用引理 1.7，并注意 $\operatorname{ker} m_T(T) = V$；$V_i$ 是与 $T$ 交换的算子之核，故 $T$-不变。(2) $T|_{V_i}$ 的最小多项式整除 $\pi_i^{e_i}$，故为 $\pi_i^{f_i}$，$f_i \le e_i$；而 $\prod_i \pi_i^{f_i}(T)$ 零化每个 $V_i$，从而零化 $V$，故 $m_T \mid \prod_i \pi_i^{f_i}$，得 $f_i = e_i$。(3) 先证：若 $S \in \operatorname{End}_k(U)$ 满足 $\pi(S)^e = 0$（$\pi$ 不可约），则 $\chi_S$ 是 $\pi$ 的幂。对 $\dim U$ 归纳：取 $u \ne 0$，$m_{S,u} \mid \pi^e$，由唯一分解它是 $\pi^t$（$t \ge 1$）；由引理 1.4 与定理 1.5 证明中的分块，$\chi_S = \pi^t \chi_{\bar S}$，其中 $\bar S$ 是 $S$ 在 $U/Z(u)$ 上的诱导算子，仍满足 $\pi(\bar S)^e = 0$，由归纳假设 $\chi_{\bar S}$ 是 $\pi$ 的幂。对 $S = T|_{V_i}$ 用此结论，比较次数得 $r_i \deg \pi_i = \dim V_i$；$T$ 在 (1) 的分解下是分块对角的，故 $\chi_T = \prod_i \chi_{T|_{V_i}}$。最后 $r_i \le \dim V_i \le n \le n e_i$，故 $\chi_T \mid m_T^n$。 $\blacksquare$

> [!IMPORTANT] 推论 1.9（可对角化判别）
> $T$ 在 $k$ 上可对角化当且仅当 $m_T$ 在 $k[x]$ 中分裂为互异一次因子之积。

**证明.** 若 $V$ 有特征向量基，特征值互异者为 $\lambda_1, \dots, \lambda_r$，则 $\prod_i (T - \lambda_i)$ 零化每个基向量，故 $m_T \mid \prod_i (x - \lambda_i)$。反之若 $m_T = \prod_i (x - \lambda_i)$ 互异，则定理 1.8 中 $V_i = \operatorname{ker}(T - \lambda_i)$ 是特征子空间，$V$ 是它们的直和。 $\blacksquare$

当 $m_T$ 在 $k$ 上分裂，$m_T = \prod_i (x - \lambda_i)^{e_i}$ 时，$V_i$ 称为**广义特征空间**（generalized eigenspace），记 $G(\lambda_i, T)$。它等于 $\bigcup_j \operatorname{ker}(T-\lambda_i)^j$：若 $(T - \lambda_i)^N v = 0$，把 $v$ 按定理 1.8(1) 分解，$j \ne i$ 的分量落在 $\operatorname{ker}(T-\lambda_i)^N \cap \operatorname{ker}(T-\lambda_j)^{e_j}$ 中，由引理 1.7（两多项式互素）它为 $0$。又 $e_i \le \deg m_T \le n$，故 $G(\lambda_i, T) = \operatorname{ker}(T - \lambda_i)^n$。由定理 1.8(3)，$\dim G(\lambda_i, T)$ 等于 $\lambda_i$ 在 $\chi_T$ 中的重数，且 $(T - \lambda_i)|_{G(\lambda_i, T)}$ 是幂零的。称 $N$ **幂零**（nilpotent），若某 $N^m = 0$；由定理 1.8(3)，这等价于 $\chi_N = x^n$，从而等价于 $N^n = 0$。

> [!IMPORTANT] 定理 1.10（幂零算子的 Jordan 基）
> 设 $N \in \operatorname{End}_k(V)$ 幂零（$k$ 为任意域）。则存在 $v_1, \dots, v_r \in V$ 与整数 $m_1 \ge \dots \ge m_r \ge 1$，使 $N^{m_i}v_i = 0$ 且 $\{N^j v_i : 1 \le i \le r,\ 0 \le j < m_i\}$ 是 $V$ 的基。分拆 $(m_1, \dots, m_r)$ 由 $N$ 唯一决定：
>
> $$
> \#\{i : m_i \ge j\} = \dim \operatorname{ker} N^j - \dim \operatorname{ker} N^{j-1} \quad (j \ge 1). \tag{1.1}
> $$

**证明.** **存在性**：对 $\dim V$ 归纳，$V = 0$ 时平凡。设 $V \ne 0$，$m$ 为使 $N^m = 0$ 的最小正整数，取 $u$ 使 $N^{m-1}u \ne 0$，令 $U = \operatorname{span}(u, Nu, \dots, N^{m-1}u)$。这 $m$ 个向量线性无关：若 $\sum_{j \ge j_0} c_j N^j u = 0$ 且 $c_{j_0} \ne 0$，作用 $N^{m-1-j_0}$ 得 $c_{j_0}N^{m-1}u = 0$，矛盾。取线性函数 $\varphi \in V^*$ 使 $\varphi(N^{m-1}u) \ne 0$，令
  
$$
W = \{ v \in V : \varphi(N^j v) = 0,\ 0 \le j \le m-1 \}.
$$

  因 $N^m = 0$，$W$ 是 $N$-不变的。若 $0 \ne v = \sum_{j \ge j_0} c_j N^j u \in U$，$c_{j_0} \ne 0$，则 $\varphi(N^{m-1-j_0}v) = c_{j_0}\varphi(N^{m-1}u) \ne 0$，故 $v \notin W$，即 $U \cap W = 0$。$W$ 是线性映射 $V \to k^m$，$v \mapsto (\varphi(N^j v))_j$ 的核，故 $\dim W \ge n - m$。于是 $V = U \oplus W$，且 $\dim W < n$。对 $N|_W$ 用归纳假设，与 $U$ 的基 $u, \dots, N^{m-1}u$ 合并即可。

  **唯一性**：在 $v_i$ 生成的块上，$N^j$ 的核由 $N^{\max(m_i - j, 0)}v_i, \dots, N^{m_i - 1}v_i$ 张成，维数为 $\min(j, m_i)$。故 $\dim \operatorname{ker} N^j = \sum_i \min(j, m_i)$，相邻作差即得 (1.1)。 $\blacksquare$

在有序基 $N^{m_i-1}v_i, \dots, Nv_i, v_i$ 下，$N$ 在第 $i$ 块上的矩阵是 $J_{m_i}(0)$，其中 **Jordan 块**（Jordan block）为

$$
J_m(\lambda) = \begin{pmatrix} \lambda & 1 & & \\ & \ddots & \ddots & \\ & & \lambda & 1 \\ & & & \lambda \end{pmatrix} \in M_m(k).
$$

### 1.1.3 Jordan 标准型与 $k[x]$-模观点下的有理标准型

> [!IMPORTANT] 定理 1.11（Jordan 标准型）
> 设 $\chi_T$ 在 $k$ 上分裂（例如 $k$ 代数闭）。则存在 $V$ 的基使 $T$ 的矩阵为分块对角阵 $\operatorname{diag}(J_{m_1}(\lambda_1), \dots, J_{m_r}(\lambda_r))$；对每个 $\lambda \in k$ 与 $j \ge 1$，块 $J_j(\lambda)$ 出现的次数为
>
> $$
> 2\dim \operatorname{ker}(T-\lambda)^j - \dim \operatorname{ker}(T-\lambda)^{j-1} - \dim\operatorname{ker}(T-\lambda)^{j+1}.
> $$
>
>   因此 $\chi$ 分裂的两个矩阵 $A, B \in M_n(k)$ 相似，当且仅当它们的 Jordan 块（计重数、不计次序）相同。

**证明.** 由定理 1.8，$V = \bigoplus_i G(\lambda_i, T)$，每块上 $T = \lambda_i + N_i$，$N_i$ 幂零。对每个 $N_i$ 取定理 1.10 的 Jordan 基并合并，即得存在性。对 $\lambda$ 是特征值的情形，$\operatorname{ker}(T - \lambda)^j \subseteq G(\lambda, T)$，其维数等于 $N_\lambda = (T-\lambda)|_{G(\lambda,T)}$ 的 $\dim\operatorname{ker} N_\lambda^j$；令 $a_j = \dim\operatorname{ker}(T-\lambda)^j - \dim\operatorname{ker}(T-\lambda)^{j-1}$，由 (1.1)，恰为 $j$ 阶块的个数是 $a_j - a_{j+1}$，即所示公式；$\lambda$ 不是特征值时公式给出 $0$。相似变换保持 $\dim\operatorname{ker}(A-\lambda)^j$，故相似矩阵的块相同；反之块相同则二者相似于同一矩阵。 $\blacksquare$

#### 例 1.12（由核维数读出 Jordan 型）

  设 $A = \left(\begin{smallmatrix} 1 & 2 & -2 & 1 \\ 0 & 2 & 0 & 0 \\ -1 & 1 & 1 & 1 \\ -3 & 4 & -4 & 5 \end{smallmatrix}\right) \in M_4({\mathbb{Q}})$，$\chi_A = (x-2)^3(x-3)$。计算得 $\dim\operatorname{ker}(A - 2I)^j = 2, 3, 3$（$j = 1, 2, 3$），故 $a_1 = 2$，$a_2 = 1$，$a_3 = 0$：特征值 $2$ 有一个 $2$ 阶块与一个 $1$ 阶块；特征值 $3$ 有一个 $1$ 阶块。于是 $A \sim \operatorname{diag}(J_2(2), J_1(2), J_1(3))$，$m_A = (x-2)^2(x-3)$。第 1.4 节用符号计算复核这一结果。

当 $\chi_T$ 不分裂时（例如 ${\mathbb{R}}$ 上的旋转 $\left(\begin{smallmatrix} 0 & -1 \\ 1 & 0\end{smallmatrix}\right)$，$\chi = x^2+1$），Jordan 型不存在，需要用 $V_T$ 的模结构。$V_T$ 是有限生成的挠 $k[x]$-模（被 $m_T$ 零化），而 $k[x]$ 是主理想整环。

> [!IMPORTANT] 定理 1.13（有理标准型）
> 存在唯一一组首一非常数多项式 $d_1 \mid d_2 \mid \cdots \mid d_r$（**不变因子**，invariant factors），使
>
> $$
> V_T \cong k[x]/(d_1) \oplus \dots \oplus k[x]/(d_r);
> $$
>
>   等价地，存在 $V$ 的基使 $T$ 的矩阵为 $\operatorname{diag}(C(d_1), \dots, C(d_r))$（**有理标准型**，rational canonical form）。并且 $m_T = d_r$，$\chi_T = d_1 d_2 \cdots d_r$。把每个 $d_i$ 分解为不可约多项式的幂，所得的幂的多重集称为 $T$ 的**初等因子**（elementary divisors），它与不变因子组相互决定。

**证明要点.** 存在性与唯一性正是主理想整环上有限生成模的结构定理（第 5.1 节）应用于 $V_T$。直和项 $k[x]/(d)$ 以 $1, x, \dots, x^{\deg d - 1}$ 为基时 $x$ 的作用矩阵是 $C(d)$（引理 1.4）。$V_T$ 的零化理想是 $(\operatorname{lcm}(d_i)) = (d_r)$，故 $m_T = d_r$；由引理 1.4，$\chi_T = \prod_i \det(xI - C(d_i)) = \prod_i d_i$。 $\blacksquare$

不变因子可以不经任何基的选取直接算出。对 $A \in M_n(k)$，令 $D_j(A)$ 为 $xI - A \in M_n(k[x])$ 的全体 $j$ 阶子式的首一最大公因式（**行列式因子**，determinantal divisor），$D_0 = 1$。

> [!IMPORTANT] 命题 1.14（$xI - A$ 是 $V_A$ 的表现）
> 令 $\varepsilon\colon k[x]^n \to V_A = k^n$，$\sum_i f_i \mathbf{e}_i \mapsto \sum_i f_i(A)\mathbf{e}_i$。则 $0 \to k[x]^n \xrightarrow{xI - A} k[x]^n \xrightarrow{\varepsilon} V_A \to 0$ 是 $k[x]$-模正合列。

**证明.** $\varepsilon$ 显然满射且 $k[x]$-线性。$xI - A$ 的第 $j$ 列 $x\mathbf{e}_j - \sum_i a_{ij}\mathbf{e}_i$ 被映为 $A\mathbf{e}_j - \sum_i a_{ij}\mathbf{e}_i = 0$。记 $L$ 为 $xI - A$ 的列生成的子模。模 $L$ 有 $x\mathbf{e}_j \equiv \sum_i a_{ij}\mathbf{e}_i$，反复使用可把任意向量的各分量降到常数，即 $k[x]^n = k^n + L$；而 $\varepsilon|_{k^n}$ 是恒等同构，故 $\operatorname{ker} \varepsilon = L$。$\det(xI - A) = \chi_A \ne 0$，而 $k[x]$ 是整环，故 $xI - A$ 单射。 $\blacksquare$

> [!IMPORTANT] 定理 1.15（不变因子的计算与相似判别）
> $D_{j-1} \mid D_j$，并且 $D_1/D_0, \dots, D_n/D_{n-1}$ 去掉其中的 $1$ 后恰为 $A$ 的不变因子 $d_1, \dots, d_r$。因此 $A \sim B$ 当且仅当 $D_j(A) = D_j(B)$ 对一切 $j$ 成立，当且仅当 $xI - A$ 与 $xI - B$ 在 $M_n(k[x])$ 中等价。

**证明要点.** 由第 5.1 节的 Smith 标准型，存在 $P, Q \in \mathrm{GL}_n(k[x])$ 使 $P(xI-A)Q = \operatorname{diag}(s_1, \dots, s_n)$，$s_1 \mid \cdots \mid s_n$。由 Cauchy–Binet 公式（定理 1.53(4)），乘以可逆矩阵不改变 $j$ 阶子式的最大公因式，故 $D_j = s_1 \cdots s_j$。由命题 1.14，$V_A \cong \operatorname{coker}(xI - A) \cong \bigoplus_i k[x]/(s_i)$，再由定理 1.13 的唯一性，非单位的 $s_i$ 就是不变因子。 $\blacksquare$

> [!IMPORTANT] 推论 1.16
> (1) $A \sim A^{\mathsf T}$。(2) 若 $A, B \in M_n(k)$ 在某个扩域 $K \supseteq k$ 上相似，则它们在 $k$ 上相似。

**证明.** (1) $xI - A^{\mathsf T} = (xI - A)^{\mathsf T}$ 与 $xI - A$ 的子式相同。(2) $D_j$ 是 $k[x]$ 中多项式的最大公因式，由 Euclid 算法在 $k[x]$ 中算出，扩域后不变。 $\blacksquare$

> **注 1.17（两条证明路线的互证）**：
  第一，定理 1.13 的初等因子形式蕴含 Jordan 型：若 $\chi_T$ 分裂，初等因子为 $(x - \lambda)^e$，而 $k[x]/((x-\lambda)^e)$ 以 $(x-\lambda)^{e-1}, \dots, (x - \lambda), 1$ 为基时 $x$ 的矩阵正是 $J_e(\lambda)$。第二，第 1.1.2 节的直接论证反过来证明了 PID 结构定理在挠 $k[x]$-模、零化多项式分裂这一情形的全部内容：引理 1.7 是中国剩余定理的模版本，定理 1.10 是 $k[x]/(x^m)$ 上有限生成模的分类，而 (1.1) 中的 $\dim\operatorname{ker} N^j - \dim\operatorname{ker} N^{j-1}$ 对应于第 5.1 节唯一性证明中的不变量 $\dim_\kappa\bigl(p^{j-1}M/p^jM\bigr)$（$p$ 为素元，$\kappa = R/(p)$）：取 $R = k[x]$、$p = x$、$M = V_N$，有 $\dim_k\bigl(N^{j-1}V/N^jV\bigr) = \operatorname{rank} N^{j-1} - \operatorname{rank} N^j = \dim\operatorname{ker} N^j - \dim\operatorname{ker} N^{j-1}$。算术宇宙中，${\mathbb{Z}}/4$ 与 ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/2$ 的区别和 $k[x]/((x-1)^2)$ 与 $k[x]/(x-1) \oplus k[x]/(x-1)$（即 $J_2(1)$ 与 $I_2$）的区别是同一回事：阶（特征多项式）相同，指数（最小多项式）不同。

### 1.1.4 同时对角化、交换算子族与 Jordan–Chevalley 分解

> [!IMPORTANT] 定理 1.18（同时对角化）
> 设 $\mathcal{F} \subseteq \operatorname{End}_k(V)$ 由可对角化算子组成。则存在一组基使 $\mathcal{F}$ 中算子同时为对角阵，当且仅当 $\mathcal{F}$ 中算子两两交换。

**证明.** 对角阵两两交换，必要性显然。充分性：$\mathcal{F}$ 张成的子空间有限维，取其中的基 $T_1, \dots, T_s \in \mathcal{F}$，同时对角化 $T_1, \dots, T_s$ 即同时对角化其一切线性组合。对 $s$ 归纳：$V = \bigoplus_\mu \operatorname{ker}(T_s - \mu)$；若 $v \in \operatorname{ker}(T_s - \mu)$，则 $T_s T_i v = T_i T_s v = \mu T_i v$，故每个特征子空间对 $T_1, \dots, T_{s-1}$ 不变；限制后仍两两交换，且仍可对角化（$m_{T_i|_U} \mid m_{T_i}$ 分裂且无重根，用推论 1.9）。由归纳假设在每个 $\operatorname{ker}(T_s - \mu)$ 中取公共特征基，合并即可。 $\blacksquare$

> [!IMPORTANT] 定理 1.19（交换族的公共特征向量与同时三角化）
> 设 $\mathcal{F} \subseteq \operatorname{End}_k(V)$ 两两交换，且每个 $T \in \mathcal{F}$ 的 $\chi_T$ 在 $k$ 上分裂，$V \ne 0$。则 $\mathcal{F}$ 有公共特征向量，并且存在基使 $\mathcal{F}$ 中算子同时为上三角阵。

**证明.** 取对 $\mathcal{F}$ 全体不变的非零子空间中维数最小者 $W$。对 $T \in \mathcal{F}$，$\chi_{T|_W} \mid \chi_T$ 分裂，故 $T|_W$ 有特征值 $\lambda_T$；$\operatorname{ker}(T|_W - \lambda_T) \ne 0$ 因交换性而对 $\mathcal{F}$ 不变，由极小性等于 $W$。故 $\mathcal{F}$ 中每个算子在 $W$ 上是数乘，$W$ 中任一非零向量 $w$ 是公共特征向量。对 $V/kw$ 上的诱导族（仍交换、$\chi$ 仍分裂）归纳，把所得基提升并与 $w$ 合并，即得同时上三角化。 $\blacksquare$

> [!IMPORTANT] 定理 1.20（Jordan–Chevalley 分解）
> 设 $\chi_T$ 在 $k$ 上分裂。则存在唯一的一对 $(S, N)$，$S$ 可对角化，$N$ 幂零，$SN = NS$，$T = S + N$。并且 $S, N$ 都是 $T$ 的多项式。

**证明.** 存在性：设 $p_i$ 为定理 1.8 中到 $G(\lambda_i, T)$ 的投影，它们是 $T$ 的多项式。令 $S = \sum_i \lambda_i p_i$，$N = T - S$。$S$ 在 $G(\lambda_i, T)$ 上为数乘 $\lambda_i$，故可对角化；$N$ 在 $G(\lambda_i, T)$ 上等于 $T - \lambda_i$，故幂零；二者都是 $T$ 的多项式，故交换。唯一性：设另有 $T = S' + N'$。$S'$ 与 $N'$ 交换，从而与 $T$ 交换，进而与 $T$ 的多项式 $S, N$ 交换。由定理 1.18，$S - S'$ 可对角化；由二项式展开，交换的幂零算子之差 $N' - N$ 幂零。等式 $S - S' = N' - N$ 两边既可对角化又幂零，最小多项式只能是 $x$，故为 $0$。 $\blacksquare$

这一分解在第 13.1 节用于 ${\mathfrak{gl}}(V)$ 中的伴随作用，并在第 13.2 节被推广为半单李代数中的抽象 Jordan 分解。

> [!WARNING] 相似分类中的常见误判
> - **特征多项式与最小多项式合起来仍不是完全不变量**。$N_1 = \operatorname{diag}(J_2(0), J_2(0))$ 与 $N_2 = \operatorname{diag}(J_2(0), J_1(0), J_1(0))$ 都满足 $\chi = x^4$，$m = x^2$，但 $\operatorname{rank} N_1 = 2 \ne 1 = \operatorname{rank} N_2$，二者不相似。完全不变量是不变因子组：前者为 $(x^2, x^2)$，后者为 $(x, x, x^2)$。在 $n \le 3$ 时 $\chi$ 与 $m$ 才足以区分（习题 1.1）。
> - **交换不等于可同时对角化**。$\left(\begin{smallmatrix} 1 & a \\ 0 & 1\end{smallmatrix}\right)$（$a \in k$）两两交换，但 $a \ne 0$ 时都不可对角化；定理 1.18 要求每个算子先可对角化。反过来，不交换的可对角化算子之和可能不可对角化：$\left(\begin{smallmatrix} 1 & 0 \\ 0 & 2 \end{smallmatrix}\right) + \left(\begin{smallmatrix} 0 & 1 \\ 0 & -1\end{smallmatrix}\right) = \left(\begin{smallmatrix} 1 & 1 \\ 0 & 1\end{smallmatrix}\right)$。
> - **Jordan 型对扰动不连续**。$A_\varepsilon = \left(\begin{smallmatrix} 1 + \varepsilon & 1 \\ 0 & 1 \end{smallmatrix}\right)$ 在 $\varepsilon \ne 0$ 时可对角化，$\varepsilon = 0$ 时为 $J_2(1)$。因此数值计算 Jordan 型是病态问题，符号计算须在精确域上进行。
> - **Jordan 型依赖于域**。不分裂的障碍由 $\chi_T$ 在 $k[x]$ 中的不可约因子度量；此时应使用有理标准型，而推论 1.16(2) 保证相似性本身不依赖于域的扩张。

### 1.1.5 谱分解、极分解与奇异值分解

当基域取为 $\mathbb{K} \in \{{\mathbb{R}}, {\mathbb{C}}\}$ 且有限维空间 $V$ 配备内积 $\langle \cdot, \cdot \rangle$（$\mathbb{K} = {\mathbb{R}}$ 时对称正定，$\mathbb{K} = {\mathbb{C}}$ 时关于第一变元线性、第二变元共轭线性且正定）时，任一算子 $T \in \operatorname{End}_{\mathbb{K}}(V)$ 都有唯一的**伴随算子**（adjoint operator）$T^*$，满足 $\langle Tv, w \rangle = \langle v, T^* w \rangle$（矩阵语言下为共轭转置 $A^* = \overline{A}^{\mathsf T}$）。称 $T$ 为**自伴的**（self-adjoint）若 $T^* = T$；**酉的 / 正交的**（unitary / orthogonal）若 $T^* T = I$；**正规的**（normal）若 $T^* T = T T^*$；**半正定的**（positive semidefinite，记 $T \succeq 0$）若 $T^* = T$ 且 $\langle Tv, v \rangle \ge 0$ 对一切 $v \in V$ 成立（若对 $v \ne 0$ 严格大于 $0$ 则称**正定的**，记 $T \succ 0$）。

> [!IMPORTANT] 定理 1.21（有限维谱定理）
> (1) 复内积空间 $V$ 上的算子 $T$ 可在某标准正交基下对角化（酉对角化），当且仅当 $T$ 正规。(2) 实内积空间 $V$ 上的算子 $T$ 可在某标准正交基下对角化（正交对角化），当且仅当 $T$ 对称（$T^* = T$），此时全部特征值皆为实数。

**证明.** (1) 必要性显然：标准正交基下的对角阵与其共轭转置交换。充分性对 $\dim V$ 归纳。因 ${\mathbb{C}}$ 代数闭，$T$ 有特征值 $\lambda$ 与非零特征向量 $v$。正规性给出
  
$$
\begin{aligned}
      \|(T^* - \bar\lambda)v\|^2 &= \langle (T - \lambda)(T^* - \bar\lambda)v, v \rangle \\
      &= \|(T - \lambda)v\|^2 = 0,
    \end{aligned}
$$

  故 $T^* v = \bar\lambda v$。于是若 $w \in ({\mathbb{C}} v)^\perp$，则 $\langle Tw, v \rangle = \langle w, T^* v \rangle = \lambda\langle w, v \rangle = 0$ 且 $\langle T^* w, v \rangle = \langle w, Tv \rangle = 0$，即 $({\mathbb{C}} v)^\perp$ 对 $T$ 与 $T^*$ 同时不变。限制到 $({\mathbb{C}} v)^\perp$ 上 $T$ 仍正规，归纳即得。

  (2) 必要性显然。充分性：将 $T$ 复化为 ${\mathbb{C}}^n$ 上的矩阵 $A$，它满足 $A^* = A^{\mathsf T} = A$。若 $Az = \lambda z$（$z \in {\mathbb{C}}^n \setminus \{0\}$），则 $\lambda \langle z, z \rangle = \langle Az, z \rangle = \langle z, Az \rangle = \bar\lambda \langle z, z \rangle$，故 $\lambda \in {\mathbb{R}}$；从而 $T$ 在实空间 $V$ 上有特征向量 $v$。由 $T^* = T$，$({\mathbb{R}} v)^\perp$ 为 $T$-不变子空间，对 $\dim V$ 归纳即得标准正交特征基。 $\blacksquare$

由定理 1.21，半正定算子 $S \succeq 0$ 有唯一的半正定平方根 $S^{1/2}$：在 $S$ 的标准正交特征基下，将非负特征值 $\lambda_i$ 逐一替换为 $\sqrt{\lambda_i}$ 即得存在性；若另有 $P \succeq 0$ 满足 $P^2 = S$，则 $P$ 与 $S$ 交换，由定理 1.18 可在公共特征基下同时对角化，由非负实数算术平方根的唯一性得 $P = S^{1/2}$。

> [!IMPORTANT] 定理 1.22（极分解与奇异值分解）
> 设 $\mathbb{K} \in \{{\mathbb{R}}, {\mathbb{C}}\}$。
>
> 1. （**极分解**，polar decomposition）任一 $T \in \operatorname{End}_{\mathbb{K}}(V)$ 可写为 $T = UP$，其中 $P = (T^* T)^{1/2} \succeq 0$ 唯一决定，$U$ 为酉（实情形正交）算子；当 $T$ 可逆时 $U$ 亦唯一。
> 2. （**奇异值分解**，singular value decomposition，SVD）任一矩阵 $A \in M_{m \times n}(\mathbb{K})$ 均可分解为 $A = U \Sigma V^*$，其中 $U \in \mathrm{U}(m)$、$V \in \mathrm{U}(n)$（实情形分别属于 $\mathrm{O}(m), \mathrm{O}(n)$），$\Sigma \in M_{m \times n}({\mathbb{R}})$ 仅在主对角线前 $r = \operatorname{rank} A$ 个位置上取正实数 $\sigma_1 \ge \dots \ge \sigma_r > 0$（称为 $A$ 的**奇异值**，singular values），其余元素皆为零。$\sigma_1^2, \dots, \sigma_r^2$ 恰为 $A^* A$ 的全部非零特征值（计重数）。

**证明.** (1) 令 $P = (T^* T)^{1/2}$。对任意 $v \in V$，$\|Pv\|^2 = \langle P^2 v, v \rangle = \langle T^* T v, v \rangle = \|Tv\|^2$。因而 $\operatorname{ker} P = \operatorname{ker} T$，且映射 $U_0 \colon \operatorname{im} P \to \operatorname{im} T$，$Pv \mapsto Tv$ 良定义并保持内积，故为等距同构。因 $\dim(\operatorname{im} P)^\perp = \dim(\operatorname{im} T)^\perp$，取二者之间的任一等距同构 $U_1$，令 $U = U_0 \oplus U_1$，即得酉（或正交）算子满足 $T = UP$。若另有 $T = U' P'$，则 $P'^2 = T^* T = P^2$，由半正定平方根的唯一性 $P' = P$；$T$ 可逆时 $P$ 可逆，$U = TP^{-1}$ 唯一。

  (2) $A^* A \in M_n(\mathbb{K})$ 半正定，由定理 1.21 取其标准正交特征基 $v_1, \dots, v_n$，特征值按降序排为 $\sigma_1^2 \ge \dots \ge \sigma_r^2 > 0 = \sigma_{r+1}^2 = \dots = \sigma_n^2$（因 $\operatorname{ker}(A^*A) = \operatorname{ker} A$，非零特征值个数为 $r = \operatorname{rank} A$）。对 $1 \le i \le r$ 令 $u_i \coloneqq \sigma_i^{-1} A v_i \in \mathbb{K}^m$，则
  
$$
\begin{aligned}
      \langle u_i, u_j \rangle &= (\sigma_i \sigma_j)^{-1}\langle A^* A v_i, v_j \rangle \\
      &= \sigma_i \sigma_j^{-1}\delta_{ij} = \delta_{ij}.
    \end{aligned}
$$

  将 $\{u_1, \dots, u_r\}$ 扩充为 $\mathbb{K}^m$ 的标准正交基 $\{u_1, \dots, u_m\}$，以 $u_i, v_j$ 为列组成 $U, V$，即有 $AV = U\Sigma$，从而 $A = U\Sigma V^*$。 $\blacksquare$

奇异值分解给出了内积空间上矩阵在双边酉（正交）等价 $A \mapsto U^* A V$ 下的完全不变量，其数值计算、低秩逼近（Eckart–Young 定理）与条件数分析见卷十·第 2 章，无穷维紧算子的对应版本见卷三·第 12 章。

### 1.1.6 非负矩阵与 Perron–Frobenius 定理

在 Markov 链、图论、组合计数与动力系统中，矩阵元素常受非负性约束，此时其主特征值与主特征向量具有比一般复矩阵更强的刚性。对矩阵 $A = (a_{ij}) \in M_n({\mathbb{R}})$，记 $A \ge 0$ 表示 $a_{ij} \ge 0$（**非负矩阵**，nonnegative matrix），$A > 0$ 表示 $a_{ij} > 0$（**正矩阵**，positive matrix）；向量 $x \ge 0$ 与 $x > 0$ 定义相同。记 $A$ 的**谱半径**（spectral radius）为 $\rho(A) \coloneqq \max\{|\lambda| : \lambda \in {\mathbb{C}},\ \chi_A(\lambda) = 0\}$。

> [!NOTE] 定义 1.23（不可约与本原非负矩阵）
> 非负矩阵 $A \in M_n({\mathbb{R}})$ 称为**不可约的**（irreducible），若不存在置换矩阵 $P$ 使 $P^{\mathsf T} A P$ 化为分块上三角形式 $\left(\begin{smallmatrix} B & C \\ 0 & D \end{smallmatrix}\right)$（其中 $B, D$ 为非空方阵）；等价地，以 $\{1, \dots, n\}$ 为顶点、$a_{ij} > 0$ 时连有向边 $i \to j$ 所得的有向图强连通，亦等价于 $(I + A)^{n-1} > 0$。若存在正整数 $k$ 使 $A^k > 0$，称 $A$ 为**本原矩阵**（primitive matrix）。

> [!IMPORTANT] 定理 1.24（Perron–Frobenius 定理）
> 设 $A \in M_n({\mathbb{R}})$ 为非负不可约矩阵（$n \ge 2$，或 $n = 1$ 且 $A > 0$），$r \coloneqq \rho(A)$。则：
>
> 1. $r > 0$ 是 $A$ 的特征值，且其代数重数为 $1$（从而几何重数亦为 $1$）；
> 2. 存在严格正的特征向量 $v > 0$ 满足 $Av = rv$；且在正数倍意义下，$v$ 是 $A$ 唯一的非负特征向量（对应任意特征值）；
> 3. 若 $A > 0$，则 $A$ 的任一其他特征值 $\lambda \ne r$ 满足 $|\lambda| < r$；一般地，若 $A$ 恰有 $h$ 个模等于 $r$ 的特征值（$h$ 称为**非本原指数**，imprimitivity index），则它们恰为 $r e^{2\pi i k/h}$（$k = 0, 1, \dots, h - 1$），且每个皆为单根；$A$ 本原当且仅当 $h = 1$。

**证明.** 令 $B \coloneqq (I + A)^{n-1}$。因有向图强连通，任意两顶点间存在长度不超过 $n - 1$ 的有向路，展开 $(I+A)^{n-1}$ 知 $B > 0$，且 $AB = BA$。在紧单纯形 $\Delta \coloneqq \{x \in {\mathbb{R}}^n : x \ge 0,\ \sum_i x_i = 1\}$ 上定义 Collatz–Wielandt 泛函
  
$$
f(x) \coloneqq \sup\{\alpha \ge 0 : Ax \ge \alpha x\} = \min_{x_i > 0} \frac{(Ax)_i}{x_i}.
$$

  将 $(Ax)_i \ge \alpha x_i$ 对 $i$ 求和得 $\alpha \le \max_j \sum_i a_{ij}$，故 $r_0 \coloneqq \sup_{x \in \Delta} f(x) < \infty$。由不可约性，$A$ 无全零行，对 $\mathbf{1} = (1, \dots, 1)^{\mathsf T}$ 有 $A\mathbf{1} > 0$，故 $r_0 \ge f(\mathbf{1}/n) > 0$。取序列 $x^{(m)} \in \Delta$ 使 $A x^{(m)} \ge (r_0 - 1/m) x^{(m)}$；由 $\Delta$ 紧，取收敛子列得 $v \in \Delta$ 满足 $Av \ge r_0 v$。

  **第一步：存在 $v > 0$ 使 $Av = r_0 v$。**令 $w \coloneqq Av - r_0 v \ge 0$。若 $w \ne 0$，由 $B > 0$ 得 $A(Bv) - r_0(Bv) = Bw > 0$，故对充分小的 $\varepsilon > 0$ 有 $A(Bv) \ge (r_0 + \varepsilon) Bv$，将 $Bv > 0$ 归一化入 $\Delta$ 即与 $r_0$ 的极大性矛盾。因此 $Av = r_0 v$。于是 $(1 + r_0)^{n-1} v = Bv > 0$（因 $B > 0$ 且 $v \ge 0, v \ne 0$），从而 $v > 0$。

  **第二步：$r_0 = \rho(A)$，且 $A > 0$ 时严格占优。**设 $Az = \lambda z$（$z \in {\mathbb{C}}^n \setminus \{0\}$），记 $|z| = (|z_1|, \dots, |z_n|)^{\mathsf T}$。由三角不等式，
  
$$
|\lambda|\,|z_i| = \Bigl|\sum_{j=1}^n a_{ij} z_j\Bigr| \le \sum_{j=1}^n a_{ij} |z_j| = (A|z|)_i, \tag{1.2}
$$

  故 $A|z| \ge |\lambda|\,|z|$，从而 $|\lambda| \le f(|z|/\|z\|_1) \le r_0$。因 $r_0$ 已是特征值，得 $r_0 = \rho(A) = r$。若 $|\lambda| = r$，则 $A|z| \ge r|z|$，重复第一步论证必有 $A|z| = r|z|$ 且 $|z| > 0$，于是 (1.2) 对每个 $i$ 取等号。当 $A > 0$ 时，所有 $a_{ij}|z_j| > 0$，取等号迫使各 $z_j$ 辐角相同，即 $z = e^{i\theta}|z|$，进而 $\lambda e^{i\theta}|z| = A(e^{i\theta}|z|) = r e^{i\theta}|z|$，得 $\lambda = r$。

  **第三步：几何单重性与非负特征向量唯一性。**若 $Au = ru$（$u \in {\mathbb{R}}^n$），取 $t = \min_i(u_i/v_i)$（因 $v > 0$），则 $y \coloneqq u - tv \ge 0$ 满足 $Ay = ry$ 且至少有一个分量为 $0$。若 $y \ne 0$，则 $(1+r)^{n-1} y = By > 0$，矛盾；故 $u = tv$。由实矩阵的实特征值之几何重数在 ${\mathbb{R}}$ 与 ${\mathbb{C}}$ 上一致，得 $\dim\operatorname{ker}(A - rI) = 1$。对不可约矩阵 $A^{\mathsf T}$ 同样存在左特征向量 $u > 0$ 满足 $u^{\mathsf T} A = r u^{\mathsf T}$。若非负非零向量 $x$ 满足 $Ax = \mu x$，则 $r(u^{\mathsf T} x) = u^{\mathsf T} A x = \mu(u^{\mathsf T} x)$；因 $u^{\mathsf T} x > 0$，必有 $\mu = r$，从而 $x$ 是 $v$ 的正数倍。

  **第四步：代数重数为 $1$。**若 $r$ 的代数重数至少为 $2$，因 $\dim\operatorname{ker}(A - rI) = 1$，存在广义特征向量 $w$ 使 $(A - rI)w = v$。左乘 $u^{\mathsf T} > 0$ 得 $0 = u^{\mathsf T}(A - rI)w = u^{\mathsf T} v > 0$，矛盾。故 $r$ 是 $\chi_A$ 的单根。

  **第五步：外周谱结构。**设 $Az = \lambda z$ 且 $\lambda = r e^{i\theta}$。由第二步 $A|z| = r|z|$ 且 $|z| > 0$，由第三步适当缩放 $z$ 可使 $|z| = v$，即 $z = Dv$，其中 $D = \operatorname{diag}(e^{i\phi_1}, \dots, e^{i\phi_n})$。于是 $(e^{-i\theta} D^{-1} A D)v = rv = Av$。比较实部并利用 $v > 0$ 及 $|(e^{-i\theta} D^{-1} A D)_{jk}| = a_{jk}$，对每个满足 $a_{jk} > 0$ 的项必有 $e^{-i\theta} e^{i(\phi_k - \phi_j)} = 1$，即 $D^{-1} A D = e^{i\theta} A$。因此乘以 $e^{i\theta}$ 保持 $A$ 的全体特征值（计代数重数）。满足此条件的 $e^{i\theta}$ 构成单位圆的有限子群，故为某个 $h$ 次单位根群 $\{e^{2\pi i k/h}\}$，从而模等于 $r$ 的特征值恰为 $r e^{2\pi i k/h}$ 且皆为单根。若 $A^k > 0$，对 $A^k$ 用 (3) 的正矩阵情形知 $r^k$ 为唯一模极大特征值，故 $h = 1$；反之若 $h = 1$，由 Jordan 分解知 $(A/r)^k \to (u^{\mathsf T} v)^{-1} v u^{\mathsf T} > 0$（$k \to \infty$），故 $k$ 充分大时 $A^k > 0$。 $\blacksquare$

对有限状态不可约 Markov 链的转移矩阵 $P$（行和为 $1$ 的非负矩阵），$P\mathbf{1} = \mathbf{1}$ 蕴含 $\rho(P) = 1$，定理 1.24 立即给出唯一严格正平稳分布 $\pi^{\mathsf T} P = \pi^{\mathsf T}$，并在本原（非周期）情形保证 $P^k$ 指数收敛到秩 $1$ 矩阵 $\mathbf{1}\pi^{\mathsf T}$（与卷三、卷十中的随机矩阵与 PageRank 迭代直接衔接）。

## 1.2 双线性型、二次型分类与 Witt 群结构

### 1.2.1 双线性型、Gram 矩阵与合同

> [!NOTE] 定义 1.25（双线性型与 Gram 矩阵）
> $V$ 上的**双线性型**（bilinear form）是对每个变元线性的映射 $\beta\colon V \times V \to k$。取基 $e_1, \dots, e_n$，其 **Gram 矩阵**为 $G = (\beta(e_i, e_j))_{i,j}$，于是 $\beta(u, v) = [u]^{\mathsf T} G [v]$。换基 $e' = eP$（$P \in \mathrm{GL}_n(k)$）时 $G' = P^{\mathsf T} G P$；以此关联的矩阵称为**合同**（congruent）。$\beta$ 称为**对称的**（symmetric）、**交错的**（alternating），若分别有 $\beta(u,v) = \beta(v,u)$、$\beta(v,v) = 0$ 对一切 $u, v$ 成立。对这两类型，$\operatorname{rad}\beta = \{u : \beta(u, V) = 0\}$ 称为**根基**（radical）；$\beta$ **非退化**（nondegenerate）指 $\operatorname{rad}\beta = 0$，等价于 $\det G \ne 0$，等价于 $V \to V^*$，$u \mapsto \beta(u, -)$ 为同构。非退化时 $\operatorname{disc} \beta \coloneqq \det G \in k^\times/k^{\times 2}$ 与基无关，称为**判别式**（discriminant）。

交错型满足 $0 = \beta(u+v, u+v) = \beta(u,v) + \beta(v,u)$，故反对称。以下除第 1.2.3 节外设 $\operatorname{char} k \ne 2$。此时对称双线性型 $\beta$ 与**二次型**（quadratic form）$q(v) = \beta(v,v)$ 相互决定：$\beta(u,v) = \tfrac12\bigl(q(u+v) - q(u) - q(v)\bigr)$。称 $(V, q)$ 为**二次空间**（quadratic space），保持 $q$ 的线性同构称为**等距**（isometry），记 $q \cong q'$。$\langle a_1, \dots, a_n\rangle$ 表示 Gram 矩阵为 $\operatorname{diag}(a_1, \dots, a_n)$ 的型；二次空间的直和 $q \oplus q'$ 一律指**正交直和**，其 Gram 矩阵为分块对角阵。本卷约定 $q(v) = \beta(v,v)$，这与第 1.3.4 节 Clifford 关系 $v^2 = q(v)$ 相容。

#### 例 1.26（三大宇宙中的二次型）

  算术：$K = {\mathbb{Q}}(\sqrt d)$（$d$ 非平方）上范数 $\operatorname{N}(x + y\sqrt d) = x^2 - d y^2$ 是 ${\mathbb{Q}}$ 上的二次型 $\langle 1, -d\rangle$，判别式为 $-d$；$K$ 是域，故 $\operatorname{N}(\alpha) = 0 \Rightarrow \alpha = 0$。几何：$k[x_1, \dots, x_n]$ 中的二次齐次多项式就是 $k^n$ 上的二次型，$q = 0$ 定义一个二次超曲面。非交换线性：$M_2(k)$ 上 $\det$ 是二次型，$\det(x_{ij}) = x_{11}x_{22} - x_{12}x_{21}$ 是两个形如 $xy$ 的型的正交和；$\mathrm{SL}_2(k) \times \mathrm{SL}_2(k)$ 通过 $(g, h)\cdot X = g X h^{-1}$ 保持它。

> [!IMPORTANT] 命题 1.27（正交分裂）
> 设 $\beta$ 对称或交错，$W \subseteq V$ 子空间且 $\beta|_W$ 非退化，$W^\perp = \{v : \beta(W, v) = 0\}$。则 $V = W \oplus W^\perp$。

**证明.** $W \cap W^\perp = \operatorname{rad}(\beta|_W) = 0$。对 $v \in V$，线性函数 $w \mapsto \beta(w, v)$ 在 $W$ 上由某个 $w_0 \in W$ 表示：$\beta(w, v) = \beta(w, w_0)$ 对一切 $w \in W$ 成立（$\beta|_W$ 非退化）。于是 $v - w_0 \in W^\perp$，$v = w_0 + (v - w_0)$。 $\blacksquare$

命题 1.27 的矩阵版本即分块消元与 Schur 补。

> [!IMPORTANT] 命题 1.28（Schur 补与分块合同）
> 设分块矩阵 $M = \left(\begin{smallmatrix} A & B \\ C & D \end{smallmatrix}\right) \in M_{p+q}(k)$ 且 $A \in \mathrm{GL}_p(k)$。称 $M/A \coloneqq D - C A^{-1} B \in M_q(k)$ 为 $A$ 在 $M$ 中的 **Schur 补**（Schur complement）。则有分块分解
>
> $$
> \begin{aligned}
>       &\begin{pmatrix} I_p & 0 \\ -CA^{-1} & I_q \end{pmatrix}
>       \begin{pmatrix} A & B \\ C & D \end{pmatrix}
>       \begin{pmatrix} I_p & -A^{-1}B \\ 0 & I_q \end{pmatrix} \\
>       &\qquad = \begin{pmatrix} A & 0 \\ 0 & M/A \end{pmatrix},
>     \end{aligned}
> $$
>
>   从而 $\det M = \det A \cdot \det(M/A)$ 且 $\operatorname{rank} M = p + \operatorname{rank}(M/A)$。特别地，若 $M$ 对称（$A^{\mathsf T} = A$，$C = B^{\mathsf T}$，$D^{\mathsf T} = D$），令 $P = \left(\begin{smallmatrix} I_p & -A^{-1}B \\ 0 & I_q \end{smallmatrix}\right)$，则得到**分块合同**（block congruence）$P^{\mathsf T} M P = \operatorname{diag}(A, D - B^{\mathsf T} A^{-1} B)$，它正是 $V = W \oplus W^\perp$ 在基下的实现；当 $k = {\mathbb{R}}$ 时，$M \succ 0$ 当且仅当 $A \succ 0$ 且 $M/A \succ 0$。

**证明.** 直接作分块乘法即验证分解等式；左右两个单位三角块矩阵的行列式皆为 $1$ 且可逆，立得行列式与秩的公式。对称情形下左乘矩阵恰为 $P^{\mathsf T}$；实情形中合同保持正定性，而分块对角阵 $\operatorname{diag}(A, M/A)$ 正定当且仅当两对角块皆正定。 $\blacksquare$

对 $p = 1, \dots, n - 1$ 逐次应用命题 1.28，立得实对称矩阵正定的 Sylvester 顺序主子式判据（$M \succ 0$ 当且仅当各阶顺序主子式皆为正），以及数值线性代数中分块 Cholesky/$\mathrm{LDL}^{\mathsf T}$ 分解与半定规划中的线性矩阵不等式转化（卷十·第 2、4 章）。

### 1.2.2 正交基、Sylvester 惯性定理与 ${\mathbb{C}}$、${\mathbb{F}}_q$ 上的分类

> [!IMPORTANT] 定理 1.29（正交基存在）
> 设 $\operatorname{char} k \ne 2$。$V$ 上任一对称双线性型都有正交基，即 $q \cong \langle a_1, \dots, a_n\rangle$。

**证明.** 对 $n$ 归纳。若 $\beta = 0$ 则任意基均可。否则由极化公式，$q$ 不恒为零（否则 $\beta = 0$），取 $v$ 使 $q(v) \ne 0$；$\beta|_{kv}$ 非退化，由命题 1.27，$V = kv \oplus v^\perp$，对 $v^\perp$ 用归纳假设。 $\blacksquare$

矩阵语言中，这就是对称的初等行列变换：若 $G_{11} = 0$ 而某 $G_{jj} \ne 0$，交换第 $1, j$ 行列；若对角元全为 $0$ 而 $G_{1j} \ne 0$，把第 $j$ 行列加到第 $1$ 行列，新的 $(1,1)$ 元为 $2G_{1j} \ne 0$（此处用到 $\operatorname{char} k \ne 2$）；然后消去第一行列的其余元素。在特征 $2$ 时定理失效：${\mathbb{F}}_2^2$ 上 Gram 矩阵为 $\left(\begin{smallmatrix} 0 & 1 \\ 1 & 0\end{smallmatrix}\right)$ 的对称双线性型满足 $\beta(v, v) = 0$ 对一切 $v$ 成立，若有正交基则 Gram 矩阵为零，矛盾；同样，二次型 $x^2 + xy + y^2$ 的极化 $q(u+v) - q(u) - q(v)$ 非零，而对角型 $ax^2 + by^2$ 的极化恒为零，故它不等距于任何对角型。

若 $k$ 中每个元素都是平方（例如 $k = {\mathbb{C}}$），则 $\langle a \rangle \cong \langle 1 \rangle$（$a \ne 0$），对称型在合同下仅由秩分类：$q \cong \langle 1, \dots, 1, 0, \dots, 0\rangle$。

> [!IMPORTANT] 定理 1.30（Sylvester 惯性定理）
> 实二次型 $q$ 等距于唯一的 $\langle 1^{(p)}, (-1)^{(s)}, 0^{(z)}\rangle$（上标为重数）。其中 $p$ 是使 $q|_U$ 正定的子空间 $U$ 的最大维数，$s$ 同理对负定而言，$z = \dim\operatorname{rad} q$。$(p, s)$ 称为 $q$ 的**惯性指数**（signature）。

**证明.** 由定理 1.29 得正交基，把 $e_i$ 换成 $e_i/\sqrt{|q(e_i)|}$（$q(e_i) \ne 0$ 时）即得存在性。设在基 $e_1, \dots, e_n$ 下 $q = \sum_{i \le p} x_i^2 - \sum_{p < i \le p+s} x_i^2$。$\operatorname{span}(e_1, \dots, e_p)$ 上 $q$ 正定。若 $W$ 上 $q$ 正定且 $\dim W > p$，则 $\dim W + (n - p) > n$，故 $W \cap \operatorname{span}(e_{p+1}, \dots, e_n)$ 含非零向量 $w$，而该处 $q(w) \le 0$，矛盾。故 $p$ 是内蕴量，同理 $s$ 亦然，$z = n - \operatorname{rank} G$ 也是。 $\blacksquare$

> [!IMPORTANT] 引理 1.31（有限域上二元型的普遍性）
> 设 $q$ 为奇数，$a, b \in {\mathbb{F}}_q^\times$，$c \in {\mathbb{F}}_q$。则 $a x^2 + b y^2 = c$ 在 ${\mathbb{F}}_q$ 中有解。

**证明.** 因 $\operatorname{char} {\mathbb{F}}_q \ne 2$，平方映射 ${\mathbb{F}}_q^\times \to {\mathbb{F}}_q^\times$ 是二对一的，故 $\{x^2 : x \in {\mathbb{F}}_q\}$ 恰有 $(q+1)/2$ 个元素。于是 $\{a x^2\}$ 与 $\{c - b y^2\}$ 各有 $(q+1)/2$ 个元素，二者之和 $q + 1 > q$，必相交。 $\blacksquare$

> [!IMPORTANT] 定理 1.32（有限域上二次型的分类）
> 设 $q$ 为奇数。${\mathbb{F}}_q$ 上 $n \ge 1$ 维非退化二次型由维数与判别式 $\operatorname{disc} \in {\mathbb{F}}_q^\times/{\mathbb{F}}_q^{\times 2} \cong {\mathbb{Z}}/2$ 完全分类：任一此类型等距于 $\langle 1, \dots, 1, \delta\rangle$，$\delta = \operatorname{disc}$。

**证明.** 由引理 1.31 的证明，$|{\mathbb{F}}_q^{\times 2}| = (q-1)/2$，故平方类群的阶为 $2$。对 $n$ 归纳，$n = 1$ 时 $\langle a \rangle \cong \langle \delta\rangle$ 当且仅当 $a/\delta$ 是平方。$n \ge 2$ 时取正交基，$\langle a_1, a_2\rangle$ 由引理表示 $1$，即有 $v$ 使 $q(v) = 1$。$V = kv \oplus v^\perp$，$v^\perp$ 非退化、维数 $n - 1$、判别式仍为 $\delta$，由归纳假设即得。 $\blacksquare$

#### 例 1.33

  $x^2 + y^2$ 在 ${\mathbb{F}}_3$ 上只有零解，在 ${\mathbb{F}}_5$ 上则有 $1^2 + 2^2 = 0$。原因在于 $-1$ 在 ${\mathbb{F}}_q$ 中是平方当且仅当 $q \equiv 1 \pmod 4$（${\mathbb{F}}_q^\times$ 是 $q - 1$ 阶循环群，见第 7.3 节），而 $\langle 1, 1\rangle$ 与双曲型 $\langle 1, -1 \rangle$ 的判别式相差因子 $-1$；由定理 1.32，$q \equiv 1 \pmod 4$ 时二者等距。

### 1.2.3 交错型与辛基

本小节 $k$ 为任意域。

> [!IMPORTANT] 定理 1.34（辛基）
> 设 $\beta$ 为 $V$ 上交错型。则存在基 $e_1, f_1, \dots, e_r, f_r, z_1, \dots, z_t$，使 $\beta(e_i, f_i) = 1 = -\beta(f_i, e_i)$，其余基向量对之值均为 $0$。特别地 $\operatorname{rank}\beta = 2r$ 为偶数，交错型在合同下仅由秩分类；非退化交错型（**辛型**，symplectic form）只存在于偶数维，其 Gram 矩阵可化为 $\left(\begin{smallmatrix} 0 & I_r \\ -I_r & 0\end{smallmatrix}\right)$。

**证明.** 若 $\beta = 0$，取任意基。否则取 $e, f$ 使 $\beta(e, f) \ne 0$，把 $f$ 除以 $\beta(e,f)$ 使其为 $1$。$P = \operatorname{span}(e, f)$ 上 Gram 矩阵为 $\left(\begin{smallmatrix} 0 & 1 \\ -1 & 0\end{smallmatrix}\right)$，非退化（$e, f$ 线性无关，因为 $\beta(e, e) = 0 \ne \beta(e, f)$）。由命题 1.27，$V = P \oplus P^\perp$，对 $P^\perp$ 归纳。 $\blacksquare$

> [!IMPORTANT] 推论 1.35
> 若 $G \in M_n(k)$ 反对称且对角元为 $0$，则 $\det G$ 是 $k$ 中的平方。

**证明.** 由定理 1.34，$G = P^{\mathsf T} J P$，$J$ 是辛基下的 Gram 矩阵，$\det J \in \{0, 1\}$，故 $\det G = (\det P)^2 \det J$。 $\blacksquare$

例如 $k^2$ 上 $\beta(u, v) = \det(u \mid v)$ 是辛型，且 $\det(gu \mid gv) = \det g \cdot \det(u \mid v)$，故 $(k^2, \beta)$ 的等距群 $\mathrm{Sp}_2(k)$ 等于 $\mathrm{SL}_2(k)$。

### 1.2.4 双曲平面、Witt 消去、Witt 分解与 Witt 环

以下 $\operatorname{char} k \ne 2$。非零向量 $v$ 称为**迷向的**（isotropic），若 $q(v) = 0$；不含迷向向量的二次空间称为**各向异性的**（anisotropic）。Gram 矩阵为 $\left(\begin{smallmatrix} 0 & 1 \\ 1 & 0\end{smallmatrix}\right)$ 的二维空间称为**双曲平面**（hyperbolic plane），记为 $\mathcal{H}$，$q(x, y) = 2xy$；它也等距于 $\langle 1, -1\rangle$。例 1.26 中 $(M_2(k), \det) \cong \mathcal{H} \oplus \mathcal{H}$。

> [!IMPORTANT] 命题 1.36（迷向即含双曲平面）
> 设 $(V, q)$ 非退化，$v$ 迷向。则存在 $w$ 使 $\operatorname{span}(v, w) \cong \mathcal{H}$，从而 $V \cong \mathcal{H} \oplus V'$，$V'$ 非退化。特别地 $\langle a, -a\rangle \cong \mathcal{H}$，且非退化的迷向空间表示 $k^\times$ 中一切元素。

**证明.** 非退化性给出 $w_0$ 使 $\beta(v, w_0) = 1$。令 $w = w_0 - \tfrac12 q(w_0) v$，则 $q(w) = q(w_0) - q(w_0)\beta(v, w_0) = 0$，$\beta(v, w) = 1$，故 $v, w$ 的 Gram 矩阵为 $\left(\begin{smallmatrix} 0 & 1 \\ 1 & 0\end{smallmatrix}\right)$。由命题 1.27 分裂出 $V'$，$\operatorname{rad}V' \subseteq \operatorname{rad}V = 0$。$\langle a, -a\rangle$ 中 $e_1 + e_2$ 迷向，故等距于 $\mathcal{H}$；$\mathcal{H}$ 上 $q(\tfrac{c}{2}v + w) = c$ 取遍 $k$。 $\blacksquare$

对各向异性向量 $v$，定义**反射**（reflection）$\tau_v(x) = x - \frac{2\beta(x, v)}{q(v)}v$。它固定 $v^\perp$，把 $v$ 变为 $-v$，在 $kv \oplus v^\perp$ 的基下为 $\operatorname{diag}(-1, 1, \dots, 1)$，故是等距且 $\det\tau_v = -1$。

> [!IMPORTANT] 引理 1.37（反射的传递性）
> 若 $x, y \in V$，$q(x) = q(y) \ne 0$，则存在至多两个反射之积 $\sigma$ 使 $\sigma(x) = y$。

**证明.** $q(x + y) + q(x - y) = 4q(x) \ne 0$，故 $x - y$ 与 $x + y$ 至少一个各向异性。若 $q(x - y) \ne 0$，由 $q(x-y) = 2(q(x) - \beta(x, y)) = 2\beta(x, x - y)$ 得 $\tau_{x-y}(x) = x - (x - y) = y$。否则 $q(x + y) \ne 0$，同理 $\tau_{x+y}(x) = -y$，再作用 $\tau_y$ 得 $y$。 $\blacksquare$

> [!IMPORTANT] 定理 1.38（Cartan–Dieudonné 定理）
> 设 $\operatorname{char} k \ne 2$，$(V, q)$ 为 $n$ 维非退化二次空间。则正交群 $\mathrm{O}(V, q)$ 中的任一等距 $g$ 均可表为至多 $n$ 个反射之积。

**证明.** 对 $n = \dim V$ 归纳。$n = 1$ 时 $g = \pm\mathrm{id}$，需 $0$ 或 $1$ 个反射。$n = 2$ 时，若存在各向异性向量 $v$ 使 $g(v) = v$，则 $g|_{v^\perp} = \pm\mathrm{id}$，需至多 $1$ 个反射；若存在各向异性 $v$ 使 $w \coloneqq g(v) - v$ 各向异性，则如引理 1.37 有 $\tau_w g(v) = v$，故 $g = \tau_w(\tau_w g)$ 需至多 $2$ 个反射。若上述两者皆不成立，任取各向异性 $v$，则 $g(v) - v \ne 0$ 迷向，故 $V \cong \mathcal{H} = \operatorname{span}(e, f)$（$q(e) = q(f) = 0$，$\beta(e, f) = 1$）。$g$ 置换仅有的两条迷向直线 $ke, kf$：若 $g(e) = \lambda e$、$g(f) = \lambda^{-1} f$（$\lambda \ne 1$），则对各向异性 $v = e + f$ 有 $q(g(v) - v) = -2(\lambda - 1)^2/\lambda \ne 0$；若 $g(e) = \lambda f$、$g(f) = \lambda^{-1} e$，则 $g$ 固定各向异性向量 $e + \lambda f$，均与假设矛盾。

  设 $n \ge 3$ 且对 $n - 1$ 维成立。情形一：存在各向异性 $v$ 使 $g(v) = v$，对 $g|_{v^\perp}$ 用归纳假设即得至多 $n - 1$ 个反射。情形二：存在各向异性 $v$ 使 $w = g(v) - v$ 各向异性，则 $\tau_w g$ 固定 $v$，由情形一得 $g = \tau_w(\tau_w g)$ 为至多 $n$ 个反射之积。情形三：对一切各向异性 $v$，均有 $g(v) \ne v$ 且 $q(g(v) - v) = 0$。令 $Q_g(u) \coloneqq q((g - \mathrm{id})u)$；它对一切各向异性 $v$ 取零。对任一非零迷向向量 $x$，由命题 1.36 分解 $V = H \oplus W$，其中 $x \in H \cong \mathcal{H}$ 且 $\dim W = n - 2 \ge 1$；取各向异性 $w \in W$，由 $x \perp w$ 知 $q(x \pm w) = q(w) \ne 0$，故 $w, x \pm w$ 均各向异性。对 $Q_g$ 用平行四边形恒等式得
  
$$
0 = Q_g(x + w) + Q_g(x - w) = 2Q_g(x) + 2Q_g(w) = 2Q_g(x),
$$

  故 $Q_g(x) = 0$。由此 $U \coloneqq \operatorname{im}(g - \mathrm{id})$ 上 $q$ 恒为零，即 $U$ 全迷向（极化得 $U \subseteq U^\perp$）。由等距性 $\beta(x, (g - \mathrm{id})y) = \beta((g^{-1} - \mathrm{id})x, y)$ 知 $U^\perp = \operatorname{ker}(g^{-1} - \mathrm{id}) = \operatorname{ker}(g - \mathrm{id})$；它不含各向异性向量（非情形一），故 $U^\perp$ 亦全迷向，于是 $U^\perp \subseteq (U^\perp)^\perp = U$，从而 $U = U^\perp = \operatorname{ker}(g - \mathrm{id})$。这同时给出：(a) $n = \dim U + \dim U^\perp = 2\dim U$ 为偶数；(b) $(g - \mathrm{id})^2 = 0$，故 $g$ 幂幺，$\det g = 1$。任取各向异性 $v \in V$ 并令 $h \coloneqq \tau_v g$，则 $\det h = -\det g = -1 \ne 1$，故 $h$ 不落入情形三，而必落入情形一或二，从而 $h$ 是 $r \le n$ 个反射之积。又 $(-1)^r = \det h = -1$ 蕴含 $r$ 为奇数；因 $n$ 为偶数，必有 $r \le n - 1$，于是 $g = \tau_v h$ 是 $r + 1 \le n$ 个反射之积。 $\blacksquare$

> [!IMPORTANT] 定理 1.39（Witt 消去定理）
> 设 $q$ 非退化，$q_1, q_2$ 为任意二次型。若 $q \oplus q_1 \cong q \oplus q_2$，则 $q_1 \cong q_2$。

**证明.** 对 $q$ 取正交基 $q = \langle a_1, \dots, a_m\rangle$，$a_i \ne 0$，逐个消去，只需处理 $q = \langle a\rangle$。设 $X_1 = kx \oplus U_1$，$X_2 = kx' \oplus U_2$，$q(x) = q(x') = a$，$\phi\colon X_1 \to X_2$ 为等距。令 $y = \phi^{-1}(x')$，则 $q(y) = a = q(x)$，由引理 1.37 有等距 $\sigma$ 使 $\sigma(x) = y$。因 $\beta(x, -) \ne 0$，$x^\perp$ 是 $X_1$ 的超平面且包含 $U_1$，故 $U_1 = x^\perp$；同理 $\phi^{-1}(U_2) = y^\perp$。$\sigma$ 把 $x^\perp$ 映满 $y^\perp$，于是 $\phi \circ \sigma$ 限制为等距 $U_1 \to U_2$。 $\blacksquare$

> [!IMPORTANT] 定理 1.40（Witt 分解）
> 非退化二次型 $q$ 可写为 $q \cong m\mathcal{H} \oplus q_{\mathrm{an}}$，$q_{\mathrm{an}}$ 各向异性；整数 $m$（**Witt 指数**，Witt index）与 $q_{\mathrm{an}}$ 的等距类（**各向异性核**，anisotropic kernel）由 $q$ 唯一决定。

**证明.** 存在性：若 $q$ 迷向，由命题 1.36 分出 $\mathcal{H}$，对补空间归纳。唯一性：若 $m\mathcal{H} \oplus q_a \cong m'\mathcal{H} \oplus q'_a$ 且 $m \le m'$，由定理 1.39 消去 $m\mathcal{H}$ 得 $q_a \cong (m' - m)\mathcal{H} \oplus q'_a$；$q_a$ 各向异性迫使 $m' = m$，从而 $q_a \cong q'_a$。 $\blacksquare$

> [!NOTE] 定义 1.41（Witt 环）
> 称非退化型 $q, q'$ **Witt 等价**（Witt equivalent），若存在 $a, b$ 使 $q \oplus a\mathcal{H} \cong q' \oplus b\mathcal{H}$。等价类的集合记为 $W(k)$，加法为 $\oplus$，乘法由张量积给出：$\langle a_i\rangle_i \otimes \langle b_j\rangle_j = \langle a_i b_j\rangle_{i,j}$（Gram 矩阵的 Kronecker 积，合同关系 $(P \otimes P')^{\mathsf T}(G \otimes G')(P \otimes P') = P^{\mathsf T}GP \otimes P'^{\mathsf T}G'P'$ 保证良定义）。称 $W(k)$ 为 $k$ 的 **Witt 环**（Witt ring）。

运算良定义来自 $\mathcal{H} \otimes \langle a_1, \dots, a_n\rangle = \bigoplus_i \langle a_i, -a_i\rangle \cong n\mathcal{H}$。$\oplus$ 与 $\otimes$ 的结合律、交换律与分配律在等距类层面已经成立；又 $[q] + [\langle -1\rangle \otimes q] = [\bigoplus_i \langle a_i, -a_i\rangle] = 0$，每个类都有加法逆元，故 $W(k)$ 是交换环。由定理 1.40，每个 Witt 类恰含一个各向异性型（至多差等距）；$\dim q \bmod 2$ 给出满环同态 $W(k) \to {\mathbb{Z}}/2$，其核 $I(k)$ 称为**基本理想**（fundamental ideal）。

> [!IMPORTANT] 定理 1.42（若干 Witt 环）
> (1) $W({\mathbb{C}}) \cong {\mathbb{Z}}/2$；(2) 惯性指数差 $p - s$ 诱导环同构 $W({\mathbb{R}}) \cong {\mathbb{Z}}$；(3) 设 $q$ 为奇数，则 $|W({\mathbb{F}}_q)| = 4$，且
>
> $$
> W({\mathbb{F}}_q) \cong \begin{cases} {\mathbb{Z}}/4, & q \equiv 3 \pmod 4, \\ {\mathbb{F}}_2[\varepsilon]/(\varepsilon^2), & q \equiv 1 \pmod 4. \end{cases}
> $$

**证明.** (1) ${\mathbb{C}}$ 上非退化型均为 $\langle 1, \dots, 1\rangle$，而 $\langle 1, 1\rangle \cong \langle 1, -1\rangle = \mathcal{H}$，故各向异性型只有 $0$ 与 $\langle 1\rangle$。(2) $\sigma(q) = p - s$ 在 $\mathcal{H}$ 上为 $0$，对 $\oplus$ 可加，对对角型的张量积可乘，故是环同态，且 $\sigma(\langle\pm 1\rangle) = \pm 1$ 给出满射。若 $q = \langle 1^{(p)}, (-1)^{(s)}\rangle$ 各向异性，则 $\min(p,s) = 0$（否则 $e_1 + e_{p+1}$ 迷向），于是 $\sigma(q) = 0$ 推出 $q = 0$，即单射。(3) 由引理 1.31，三元非退化型 $\langle a, b, c\rangle$ 必迷向（$\langle a, b\rangle$ 表示 $-c$），故各向异性型维数至多为 $2$：维数 $0$ 的一个，维数 $1$ 的 $\langle 1\rangle$、$\langle u\rangle$（$u$ 非平方）两个；$\langle a, b\rangle$ 各向异性当且仅当 $-ab$ 非平方，由定理 1.32 这样的二元型恰成一个等距类。故 $|W({\mathbb{F}}_q)| = 4$。若 $q \equiv 3 \pmod 4$，$-1$ 非平方，$\langle 1, 1\rangle$ 各向异性，$2\cdot[\langle 1\rangle] \ne 0$；加法群的阶为 $4$，由 Lagrange 定理 $1$ 的加法阶只能为 $4$，于是 $W({\mathbb{F}}_q) = {\mathbb{Z}}/4 \cdot 1 \cong {\mathbb{Z}}/4$。若 $q \equiv 1 \pmod 4$，$-1$ 为平方，$\langle a, a\rangle \cong \langle a, -a\rangle \cong \mathcal{H}$，故 $W({\mathbb{F}}_q)$ 是 ${\mathbb{F}}_2$ 上以 $1, t = [\langle u\rangle]$ 为基的二维代数，$t^2 = [\langle u^2\rangle] = 1$，于是 $W({\mathbb{F}}_q) \cong {\mathbb{F}}_2[t]/(t^2 - 1) = {\mathbb{F}}_2[\varepsilon]/(\varepsilon^2)$，$\varepsilon = 1 + t$。 $\blacksquare$

为刻画一般域上 Witt 环的滤过 $W(k) \supset I(k) \supset I(k)^2 \supset \cdots$，引入两类核心对象：Pfister 型与 Hasse–Witt 不变量。记 $D(q) \coloneqq \{q(v) : v \in V\} \cap k^\times$ 为二次型 $q$ 表示的非零元集合。

> [!NOTE] 定义 1.43（Pfister 型）
> 设 $m \ge 1$，$a_1, \dots, a_m \in k^\times$。$2^m$ 维二次型
>
> $$
> \langle\!\langle a_1, \dots, a_m \rangle\!\rangle \coloneqq \langle 1, -a_1 \rangle \otimes \cdots \otimes \langle 1, -a_m \rangle
> $$
>
>   称为**$m$-重 Pfister 型**（$m$-fold Pfister form）；另约定 $0$-重 Pfister 型为 $\langle 1 \rangle$。对任意 $m \ge 1$，基本理想的幂 $I(k)^m$ 正是由全体 $m$-重 Pfister 型在 $W(k)$ 中加法生成的；而 $I(k)^0 = W(k)$ 则由全体非退化一维型 $\langle a \rangle$ 加法生成。

低重情形恰好给出经典代数结构的范数型：对任意 $a \in k^\times$，$\langle\!\langle a \rangle\!\rangle = \langle 1, -a \rangle$ 是二次平展代数 $k[t]/(t^2 - a)$ 的范数型——当 $a \notin k^{\times 2}$ 时它就是二次扩域 $k(\sqrt{a})$ 的范数型（例 1.26），而当 $a \in k^{\times 2}$ 时该代数分裂为 $k \times k$，其范数型成为双曲平面；$\langle\!\langle a, b \rangle\!\rangle = \langle 1, -a, -b, ab \rangle$ 是四元数代数 $(a, b)_k$ 的约化范数型（第 4.2 节）；$\langle\!\langle a, b, c \rangle\!\rangle$ 则是八元数代数的范数型。

> [!IMPORTANT] 定理 1.44（Pfister 型的可乘性与双曲二分律）
> 设 $\varphi = \langle\!\langle a_1, \dots, a_m \rangle\!\rangle$ 为 $m$-重 Pfister 型。则：
>
> 1. 对任意 $c \in D(\varphi)$ 有 $\langle c \rangle \otimes \varphi \cong \varphi$；特别地，$D(\varphi)$ 是 $k^\times$ 的子群（由此推广二、四、八平方恒等式为任意 $2^m$ 平方恒等式）。
> 2. $\varphi$ 迷向当且仅当 $\varphi$ 双曲（即 $\varphi \cong 2^{m-1}\mathcal{H}$，$[\varphi] = 0 \in W(k)$）。

**证明.** 对 $m$ 归纳。$m = 0$ 时 $\varphi = \langle 1 \rangle$，显然。对 $m = 1$，$\varphi = \langle 1, -a \rangle$：若 $c = x^2 - a y^2 \ne 0$，则 $(x, y)$ 与 $(ay, x)$ 正交且取值 $c$ 与 $-ac$，故 $\langle 1, -a \rangle \cong \langle c, -ac \rangle = \langle c \rangle \otimes \varphi$；又 $\langle 1, -a \rangle$ 迷向当且仅当 $a \in k^{\times 2}$，此时 $\langle 1, -a \rangle \cong \mathcal{H}$。

  设对 $m - 1$ 成立，写 $\varphi = \psi \otimes \langle 1, -a \rangle = \psi \oplus \langle -a \rangle \psi$，其中 $\psi$ 为 $(m-1)$-重 Pfister 型。(1) 设 $c = u - aw \in D(\varphi)$，其中 $u, w$ 分别由 $\psi$ 表示。若 $u = 0$，则 $w \in D(\psi)$，由归纳假设 $\langle w \rangle \psi \cong \psi$，故 $\langle c \rangle \varphi = \langle -aw \rangle \psi \oplus \langle a^2 w \rangle \psi \cong \langle -a \rangle \psi \oplus \psi \cong \varphi$；$w = 0$ 同理。若 $u, w \ne 0$，则 $\langle u \rangle \psi \cong \psi \cong \langle w \rangle \psi$，于是
  
$$
\varphi \cong \langle u \rangle \psi \oplus \langle -aw \rangle \psi = \psi \otimes \langle u, -aw \rangle.
$$

  二元型 $\langle u, -aw \rangle$ 表示 $c = u - aw$ 且判别式为 $-uaw$，故 $\langle u, -aw \rangle \cong \langle c, -cuaw \rangle$。代入并由归纳假设 $\langle uw \rangle \psi \cong \langle u \rangle (\langle w \rangle \psi) \cong \psi$ 得
  
$$
\begin{aligned}
      \varphi &\cong \langle c \rangle \psi \oplus \langle -ca \rangle(\langle uw \rangle \psi) \\
      &\cong \langle c \rangle(\psi \oplus \langle -a \rangle \psi) = \langle c \rangle \varphi.
    \end{aligned}
$$

  因 $\varphi$ 表示 $1$，$D(\varphi)$ 非空且由 $\langle c \rangle \varphi \cong \varphi$ 对乘法与取逆封闭，故为 $k^\times$ 的子群。

  (2) 设 $\varphi = \psi \oplus \langle -a \rangle \psi$ 迷向。若 $\psi$ 迷向，由归纳假设 $\psi$ 双曲，从而 $\varphi = \psi \otimes \langle 1, -a \rangle$ 双曲。若 $\psi$ 各向异性，则存在非零向量 $u, w$ 使 $\psi(u) - a \psi(w) = 0$，两者取值皆非零，故 $a = \psi(u)\psi(w)^{-1} \in D(\psi)$。由归纳假设 (1) 得 $\langle a \rangle \psi \cong \psi$，从而 $\varphi \cong \psi \oplus \langle -1 \rangle \psi \cong 2^{m-1}\mathcal{H}$。 $\blacksquare$

> [!NOTE] 定义 1.45（Hasse–Witt 不变量与 Clifford 不变量）
> 设 $\operatorname{char} k \ne 2$，非退化二次型 $q \cong \langle a_1, \dots, a_n \rangle$。定义其 **Hasse–Witt 不变量**（Hasse–Witt invariant）为 Brauer 群 $2$-挠子群 $\operatorname{Br}_2(k)$（第 4.2 节）中的类
>
> $$
> s(q) \coloneqq \prod_{1 \le i < j \le n} [(a_i, a_j)_k] \in \operatorname{Br}_2(k),
> $$
>
>   其中 $(a, b)_k \coloneqq \operatorname{C\ell}(k^2, \langle a, b \rangle)$ 是四元数代数（例 1.56(3)）。与之密切相关的是 **Clifford 不变量**（Clifford invariant）$c(q) \in \operatorname{Br}_2(k)$，定义为 $n$ 偶数时取 $[\operatorname{C\ell}(V, q)]$、$n$ 奇数时取 $[\operatorname{C\ell}^0(V, q)]$。

$s(q)$ 与正交基的选取无关（可由 Witt 链等价验证，或由 $c(q)$ 与 $s(q)$ 仅差依赖于 $\dim q \bmod 8$ 与 $\operatorname{disc} q$ 的显式四元数类看出，而 $c(q)$ 按 Clifford 代数内蕴定义）。对基本理想滤过 $W(k) \supset I(k) \supset I(k)^2 \supset \cdots$，维数模 $2$ 给出同构 $e_0 \colon W(k)/I(k) \xrightarrow{\sim} {\mathbb{Z}}/2$；带符号判别式 $d_{\pm}(q) \coloneqq (-1)^{n(n-1)/2}\operatorname{disc}(q)$ 给出同构 $e_1 \colon I(k)/I(k)^2 \xrightarrow{\sim} k^\times/k^{\times 2}$；Clifford 不变量在 $I(k)^2$ 上诱导出群同态 $e_2 \colon I(k)^2/I(k)^3 \to \operatorname{Br}_2(k)$（将 $2$-重 Pfister 型 $\langle\!\langle a, b \rangle\!\rangle$ 映至 $[(a, b)_k]$）。Merkurjev 定理断言 $e_2$ 是同构，而 Voevodsky 证明的 Milnor 猜想将这一序列推广至一切次数：$I(k)^m/I(k)^{m+1} \cong K_m^M(k)/2 \cong H^m_{\text{ét}}(k, \mu_2)$，从而把二次型理论与代数 $K$-理论（第 5.3 节）及 Galois 上同调（第 6、8 章）紧密相连。

> [!WARNING] 二次型分类中的障碍
> - **特征 $2$**。除 $x^2 + xy + y^2$ 不可对角化外，对称双线性型的 Witt 消去也失效：在 ${\mathbb{F}}_2^3$ 上标准内积 $\langle 1, 1, 1\rangle$ 中，$v_1 = (1,1,1)$，$v_2 = (1,1,0)$，$v_3 = (1,0,1)$ 构成基，Gram 矩阵为 $\langle 1\rangle \oplus \left(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\right)$。记 $\beta_0$ 为 ${\mathbb{F}}_2^2$ 上 Gram 矩阵为 $\left(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\right)$ 的对称双线性型，则 $\langle 1\rangle \oplus \beta_0 \cong \langle 1\rangle \oplus \langle 1, 1\rangle$；但 $\beta_0$ 交错而 $\langle 1, 1\rangle$ 不交错，二者不等距。
> - **${\mathbb{Q}}$ 上维数、判别式与惯性指数不够**。$\langle 1, 1\rangle$ 与 $\langle 3, 3\rangle$ 维数、判别式（$9 \equiv 1$）、实惯性指数都相同。若二者等距，则 $x^2 + y^2$ 表示 $3$，即有整数 $a, b, c$（$c \ne 0$）使 $a^2 + b^2 = 3c^2$；模 $3$ 得 $3 \mid a, b$，于是 $3 \mid c$，无穷递降得矛盾。区分它们的是 $p = 2, 3$ 处的 Hasse 不变量，它们记录四元数代数 $(3, 3)_{\mathbb{Q}}$ 在局部 Brauer 群中的类（第 4.2 节），完整的分类由 Hasse–Minkowski 局部–整体原理给出（卷六·第 1.3 节）。
> - **合同不是相似**。合同变换 $P^{\mathsf T}GP$ 不保持 $G$ 的特征值，只保持（实情形下）特征值的符号个数；判别式只在模平方的意义下有定义。

## 1.3 张量代数、对称代数、外代数与 Clifford 代数

本节 $R$ 为交换环，模为 $R$-模；$R = k$ 时即向量空间。

### 1.3.1 张量积：泛性质、构造与基

> [!NOTE] 定义 1.46（张量积）
> $R$-模 $M, N$ 的**张量积**（tensor product）是一个 $R$-模 $M \otimes_R N$ 连同双线性映射 $\otimes\colon M \times N \to M \otimes_R N$，使任一双线性映射 $\beta\colon M \times N \to P$ 唯一地经线性映射 $L$ 分解：
>
> ```mermaid
flowchart LR
    n0_0["M × N"]
    n0_1["M ⊗_R N"]
    n1_1["P"]
    n0_0 -->|"⊗"| n0_1
    n0_0 -->|"β"| n1_1
    n0_1 -->|"∃!  L"| n1_1
```

由泛性质的一般论证（卷一·第 2 章），张量积若存在则在唯一同构下唯一。构造：在以集合 $M \times N$ 为基的自由模 $F$ 中，取由 $(m + m', n) - (m, n) - (m', n)$、$(m, n + n') - (m, n) - (m, n')$、$(rm, n) - r(m, n)$、$(m, rn) - r(m,n)$ 生成的子模 $D$，令 $M \otimes_R N = F/D$，$m \otimes n$ 为 $(m, n)$ 的像。$\beta$ 在 $F$ 上的线性延拓零化 $D$，从而下降到 $F/D$；因 $\{m \otimes n\}$ 张成 $F/D$，下降映射唯一。形如 $m \otimes n$ 的元素称为**纯张量**（pure tensor）；一般元素只是纯张量之和。

> [!IMPORTANT] 定理 1.47（自由模的张量积）
> 若 $M, N$ 分别是以 $\{e_i\}$、$\{f_j\}$ 为基的自由模，则 $\{e_i \otimes f_j\}$ 是 $M \otimes_R N$ 的基。特别地 $\dim_k(V \otimes_k W) = \dim V \cdot \dim W$。

**证明.** 纯张量张成 $M \otimes N$，展开坐标知 $\{e_i \otimes f_j\}$ 张成。对固定的 $(i_0, j_0)$，坐标乘积 $(m, n) \mapsto m_{i_0} n_{j_0}$ 是双线性的，诱导线性函数 $\ell$ 满足 $\ell(e_i \otimes f_j) = \delta_{ii_0}\delta_{jj_0}$。把 $\ell$ 作用于关系 $\sum c_{ij}\, e_i \otimes f_j = 0$ 得 $c_{i_0 j_0} = 0$。 $\blacksquare$

#### 例 1.48（三大宇宙中的张量积）

  (1) ${\mathbb{Z}}/a \otimes_{\mathbb{Z}} {\mathbb{Z}}/b \cong {\mathbb{Z}}/\gcd(a,b)$：$1 \otimes 1$ 生成且被 $a, b$ 零化，由 Bézout 等式也被 $\gcd(a,b)$ 零化，故张量积至多有 $\gcd(a,b)$ 个元素；双线性映射 $(x, y) \mapsto xy \bmod \gcd(a,b)$ 诱导到 ${\mathbb{Z}}/\gcd(a,b)$ 的满射，于是它是同构。更一般地 $R/I \otimes_R M \cong M/IM$。(2) ${\mathbb{Q}}(\sqrt d) \otimes_{\mathbb{Q}} {\mathbb{R}} \cong {\mathbb{R}}[x]/(x^2 - d)$，按中国剩余定理在 $d > 0$ 时为 ${\mathbb{R}} \times {\mathbb{R}}$，$d < 0$ 时为 ${\mathbb{C}}$；这对应实二次域与虚二次域的区分。(3) $k[x] \otimes_k k[y] \cong k[x, y]$，$f \otimes g \mapsto f(x)g(y)$。(4) $k^m \otimes k^n \cong M_{m \times n}(k)$，$v \otimes w \mapsto v w^{\mathsf T}$：纯张量恰对应秩 $\le 1$ 的矩阵，故 $e_1 \otimes e_1 + e_2 \otimes e_2$ 不是纯张量。更一般地，有限维时 $V^* \otimes W \cong \operatorname{Hom}_k(V, W)$。

线性映射 $f\colon M \to M'$、$g\colon N \to N'$ 诱导 $f \otimes g$，$m \otimes n \mapsto f(m) \otimes g(n)$；在张量基下其矩阵是 Kronecker 积 $A \otimes B$。基变换（扩张纯量）$M \mapsto S \otimes_R M$ 把 $R$-模变为 $S$-模，例如复化 ${\mathbb{C}} \otimes_{\mathbb{R}} V$；第 1.2 节中 ${\mathbb{R}}$ 上的二次型经此变为 ${\mathbb{C}}$ 上的二次型，惯性指数信息随之消失。

### 1.3.2 张量代数、对称代数与外代数

> [!NOTE] 定义 1.49（张量代数）
> $T(M) = \bigoplus_{j \ge 0} M^{\otimes j}$（$M^{\otimes 0} = R$），乘法由 $(m_1 \otimes \dots \otimes m_a)\cdot(m'_1 \otimes \dots \otimes m'_b) = m_1 \otimes \dots \otimes m_a \otimes m'_1 \otimes \dots \otimes m'_b$ 双线性延拓。它是分次结合 $R$-代数。

> [!IMPORTANT] 命题 1.50（泛性质）
> (1) 对任一结合 $R$-代数 $A$ 与线性映射 $f\colon M \to A$，存在唯一代数同态 $F\colon T(M) \to A$ 延拓 $f$。(2) 令 $\operatorname{Sym}(M) = T(M)/(m \otimes m' - m' \otimes m)$，则线性映射 $f$ 若取值于交换代数，便唯一延拓为 $\operatorname{Sym}(M) \to A$。(3) 令 $\bigwedge M = T(M)/(m \otimes m)$，则满足 $f(m)^2 = 0$ 的线性映射 $f$ 唯一延拓为 $\bigwedge M \to A$。

**证明.** (1) 多重线性映射 $(m_1, \dots, m_j) \mapsto f(m_1)\cdots f(m_j)$ 诱导 $F_j\colon M^{\otimes j} \to A$，令 $F = \sum_j F_j$，$F_0(r) = r \cdot 1$；在纯张量上验证可乘性，唯一性因 $M$ 生成 $T(M)$。(2)(3) 在相应条件下 $F$ 零化定义理想的生成元，从而零化理想。 $\blacksquare$

两个定义理想都由齐次元生成，故 $\operatorname{Sym}(M) = \bigoplus_j \operatorname{Sym}^j M$ 与 $\bigwedge M = \bigoplus_j \bigwedge^j M$ 是分次代数。在 $\bigwedge M$ 中 $0 = (u + v)^2 - u^2 - v^2 = u \wedge v + v \wedge u$，因此交换相邻两个因子改变符号，$m_{\sigma(1)} \wedge \dots \wedge m_{\sigma(j)} = \operatorname{sgn}(\sigma)\, m_1 \wedge \dots \wedge m_j$，并且 $\omega \wedge \eta = (-1)^{ab}\eta \wedge \omega$（$\omega \in \bigwedge^a$，$\eta \in \bigwedge^b$）。

> [!IMPORTANT] 定理 1.51（对称幂与外幂的基）
> 设 $M$ 是以 $e_1, \dots, e_n$ 为基的自由 $R$-模。则 (1) $\operatorname{Sym}(M) \cong R[x_1, \dots, x_n]$，$\operatorname{Sym}^j M$ 自由且秩为 $\binom{n + j - 1}{j}$；(2) $\{e_I = e_{i_1} \wedge \dots \wedge e_{i_j} : i_1 < \dots < i_j\}$ 是 $\bigwedge^j M$ 的基，$\bigwedge^j M$ 秩为 $\binom{n}{j}$（$j > n$ 时为 $0$），$\bigwedge M$ 秩为 $2^n$。

**证明.** (1) 由命题 1.50(2)，$e_i \mapsto x_i$ 诱导 $\operatorname{Sym}(M) \to R[x_1, \dots, x_n]$；由多项式环的泛性质，$x_i \mapsto e_i$ 诱导反方向同态；二者在生成元上互逆，故互逆。(2) 由反交换性，$e_I$（$I$ 递增）张成 $\bigwedge^j M$。考虑多重线性映射 $(m_1, \dots, m_j) \mapsto \sum_{\sigma \in S_j}\operatorname{sgn}(\sigma)\, m_{\sigma(1)} \otimes \dots \otimes m_{\sigma(j)}$：若 $m_i = m_{i+1}$，则 $\sigma$ 与 $(i\ i{+}1) \circ \sigma$ 两项的张量相同而符号相反，两两相消，故它零化 $(m \otimes m)$ 在 $M^{\otimes j}$ 中的部分，诱导 $\alpha_j\colon \bigwedge^j M \to M^{\otimes j}$。$\alpha_j(e_I)$ 是基张量 $e_{i_{\sigma(1)}} \otimes \dots \otimes e_{i_{\sigma(j)}}$ 的 $\pm 1$ 组合，不同 $I$ 涉及的基张量两两不同，且 $e_{i_1} \otimes \dots \otimes e_{i_j}$ 的系数为 $1$。故 $\sum_I c_I e_I = 0$ 经 $\alpha_j$ 比较系数得 $c_I = 0$。 $\blacksquare$

> [!IMPORTANT] 命题 1.52
> 在向量空间中，$v_1 \wedge \dots \wedge v_j = 0$ 当且仅当 $v_1, \dots, v_j$ 线性相关。

**证明.** 若某 $v_i$ 是其余的线性组合，展开后每项含重复因子，故为 $0$。若线性无关，扩充为基，则 $v_1 \wedge \dots \wedge v_j$ 是定理 1.51 中的基元素，非零。 $\blacksquare$

几何宇宙中，$\operatorname{Sym}(V^*)$ 是 $V$ 上的多项式函数环；$\bigwedge(V^*)$ 中的元素在卷五·第 3 章成为微分形式的逐点值。$\operatorname{Sym}(V)$ 与 $\bigwedge(V^*)$ 都是二次代数（由一次元生成、关系为二次），并且互为 Koszul 对偶；二者的 Hilbert 级数分别为 $(1-t)^{-n}$ 与 $(1+t)^n$，满足 $H_{\operatorname{Sym}}(t)\,H_{\bigwedge}(-t) = 1$。一般理论见第 16.2 节。

### 1.3.3 行列式作为顶次外幂上的作用

设 $M$ 自由，秩为 $n$。$\bigwedge^n M$ 自由，秩为 $1$，故任一 $\phi \in \operatorname{End}_R(M)$ 诱导的 $\bigwedge^n\phi$ 是乘以某个唯一的纯量。

> [!IMPORTANT] 定理 1.53（行列式）
> 定义 $\det\phi \in R$ 使 $\phi(m_1) \wedge \dots \wedge \phi(m_n) = \det\phi \cdot m_1 \wedge \dots \wedge m_n$。则
>
> 1. $\det(\phi\psi) = \det\phi \det\psi$，$\det\mathrm{id} = 1$；
> 2. 若 $\phi(e_j) = \sum_i a_{ij}e_i$，则 $\det\phi = \sum_{\sigma \in S_n}\operatorname{sgn}(\sigma)\prod_j a_{\sigma(j) j}$；
> 3. $R = k$ 为域时，$\phi$ 可逆当且仅当 $\det\phi \ne 0$；
> 4. $\bigwedge^j\phi(e_J) = \sum_I \det(A_{I,J})\, e_I$，其中 $A_{I,J}$ 是行标 $I$、列标 $J$ 的子矩阵；因而 $AB$ 的 $j$ 阶子式等于 $\sum_I \det A_{K,I}\det B_{I,L}$（Cauchy–Binet）。

**证明.** (1) 由函子性 $\bigwedge^n(\phi\psi) = \bigwedge^n\phi \circ \bigwedge^n\psi$。(2) 展开 $\phi(e_1) \wedge \dots \wedge \phi(e_n) = \sum_{i_1, \dots, i_n} a_{i_1 1}\cdots a_{i_n n}\, e_{i_1} \wedge \dots \wedge e_{i_n}$，指标有重复的项为 $0$，其余项指标为置换 $\sigma$，且 $e_{\sigma(1)} \wedge \dots \wedge e_{\sigma(n)} = \operatorname{sgn}(\sigma)\, e_1 \wedge \dots \wedge e_n$。(3) 可逆时 $\det\phi\det\phi^{-1} = 1$；不可逆时 $\phi(e_1), \dots, \phi(e_n)$ 线性相关，由命题 1.52 其外积为 $0$。(4) 与 (2) 同样展开，按指标集 $I$ 归并；Cauchy–Binet 即 $\bigwedge^j(AB) = \bigwedge^j A \circ \bigwedge^j B$ 的矩阵元。 $\blacksquare$

上述定义对任意交换环成立，因此 $\chi_A(x) = \det(xI - A)$ 可直接在 $R = k[x]$ 上理解，相似不变性来自 (1)。(4) 说明第 1.1.3 节的行列式因子 $D_j$ 是 $\bigwedge^j(xI - A)$ 的矩阵元的最大公因式。第 1.2 节的判别式是 Gram 矩阵的行列式，而推论 1.35 中的平方根（Pfaffian）在外代数中表现为：辛型 $\omega = \sum_i e_i^* \wedge f_i^*$ 满足 $\omega^{\wedge r} = r!\, e_1^* \wedge f_1^* \wedge \dots \wedge e_r^* \wedge f_r^*$。

### 1.3.4 Clifford 代数与 Spin 群初见

> [!NOTE] 定义 1.54（Clifford 代数）
> 设 $(V, q)$ 是任意域 $k$ 上的二次空间，即 $q\colon V \to k$ 满足 $q(\lambda v) = \lambda^2 q(v)$ 且极化 $B_q(u, v) \coloneqq q(u+v) - q(u) - q(v)$ 为对称双线性型（$\operatorname{char} k \ne 2$ 时 $B_q = 2\beta$，$q(v) = \beta(v, v)$）。其 **Clifford 代数**（Clifford algebra）为
>
> $$
> \operatorname{C\ell}(V, q) = T(V)/(v \otimes v - q(v)\cdot 1 : v \in V).
> $$
>
>   它满足泛性质：若 $A$ 是结合 $k$-代数，线性映射 $f\colon V \to A$ 满足 $f(v)^2 = q(v)\cdot 1$，则 $f$ 唯一延拓为代数同态 $\operatorname{C\ell}(V, q) \to A$。

在 $\operatorname{C\ell}(V, q)$ 中，$uv + vu = q(u+v) - q(u) - q(v) = B_q(u, v)$（$\operatorname{char} k \ne 2$ 时即 $2\beta(u, v)$），于是正交向量（$B_q(u, v) = 0$）反交换（在黎曼与旋量几何中，如卷五·第 16 章，常取 $q = -g$ 使 $v \cdot w + w \cdot v = -2g(v, w)$）。$q = 0$ 时 $\operatorname{C\ell}(V, 0) = \bigwedge V$，一般的 $\operatorname{C\ell}(V,q)$ 可看作外代数的形变。定义关系 $v \otimes v - q(v)$ 位于偶次部分，故理想对 $T(V) = T^{\mathrm{even}} \oplus T^{\mathrm{odd}}$ 齐次，得到 ${\mathbb{Z}}/2$-分次 $\operatorname{C\ell} = \operatorname{C\ell}^0 \oplus \operatorname{C\ell}^1$，$\operatorname{C\ell}^a\operatorname{C\ell}^b \subseteq \operatorname{C\ell}^{a+b}$。

> [!IMPORTANT] 定理 1.55（Clifford 代数的基）
> 设 $e_1, \dots, e_n$ 是 $(V, q)$ 关于 $B_q$ 的正交基（即 $i \ne j$ 时 $B_q(e_i, e_j) = 0$；$\operatorname{char} k \ne 2$ 时由定理 1.29 存在），$a_i = q(e_i)$。则 $\{e_I = e_{i_1}\cdots e_{i_j} : i_1 < \dots < i_j\}$（$e_\varnothing = 1$）是 $\operatorname{C\ell}(V, q)$ 的基。特别地 $\dim\operatorname{C\ell}(V, q) = 2^n$，$V \to \operatorname{C\ell}(V,q)$ 单射，$\dim\operatorname{C\ell}^0 = \dim\operatorname{C\ell}^1 = 2^{n-1}$（$n \ge 1$）。

**证明.** 由 $e_i^2 = a_i$ 与 $e_ie_j = -e_je_i$（$i \ne j$），任一单项式可重排、约化为某个 $\pm(\prod a)\, e_I$，故 $\{e_I\}$ 张成。为证线性无关，取以 $\{\varepsilon_I : I \subseteq \{1, \dots, n\}\}$ 为基的 $2^n$ 维空间 $\Lambda$，记 $s_i(I) = \#\{j \in I : j < i\}$，定义 $\gamma_i \in \operatorname{End}_k(\Lambda)$：
  
$$
\gamma_i\varepsilon_I = \begin{cases} (-1)^{s_i(I)}\varepsilon_{I \cup \{i\}}, & i \notin I, \\ (-1)^{s_i(I)}a_i\,\varepsilon_{I \setminus \{i\}}, & i \in I. \end{cases}
$$

  两次作用 $\gamma_i$ 时 $s_i$ 不变，符号平方为 $1$，且恰好出现一次 $a_i$，故 $\gamma_i^2 = a_i$。对 $i \ne j$，$\gamma_i\gamma_j\varepsilon_I$ 与 $\gamma_j\gamma_i\varepsilon_I$ 都是 $\varepsilon_{I \triangle \{i,j\}}$ 的同一倍数乘以符号，符号之比为 $(-1)^{[j<i] + [i<j]} = -1$（因为 $s_i(I \triangle \{j\}) \equiv s_i(I) + [j < i] \pmod 2$），故 $\gamma_i\gamma_j = -\gamma_j\gamma_i$。于是 $f(\sum x_ie_i) = \sum x_i\gamma_i$ 满足 $f(v)^2 = \sum a_ix_i^2 = q(v)$，由泛性质得代数同态 $\Phi\colon \operatorname{C\ell}(V,q) \to \operatorname{End}_k(\Lambda)$。对递增的 $I$，依次添加更小的指标，所有符号为 $+1$，故 $\Phi(e_I)\varepsilon_\varnothing = \varepsilon_I$。因 $\{\varepsilon_I\}$ 线性无关，$\{e_I\}$ 线性无关。 $\blacksquare$

#### 例 1.56（小维数的 Clifford 代数）

  (1) $\operatorname{C\ell}({\mathbb{R}}, -x^2) = {\mathbb{R}}[e]/(e^2 + 1) \cong {\mathbb{C}}$。(2) $\operatorname{C\ell}({\mathbb{R}}^2, -x^2 - y^2)$：令 $\mathbf{i} = e_1$，$\mathbf{j} = e_2$，$\mathbf{k} = e_1e_2$，则 $\mathbf{i}^2 = \mathbf{j}^2 = -1$，$\mathbf{k}^2 = -e_1^2e_2^2 = -1$，$\mathbf{ij} = \mathbf{k} = -\mathbf{ji}$，$\mathbf{jk} = -e_1e_2^2 = \mathbf{i}$，$\mathbf{ki} = -e_1^2e_2 = \mathbf{j}$；按维数 $4$，$\operatorname{C\ell}({\mathbb{R}}^2, -x^2-y^2) \cong \mathbb{H}$。(3) 偶部分 $\operatorname{C\ell}^0(k^2, \langle a, b\rangle) = k \oplus k e_1e_2$，$(e_1e_2)^2 = -ab$。对 ${\mathbb{Q}}(\sqrt d)$ 的范数型 $\langle 1, -d\rangle$ 得 $(e_1e_2)^2 = d$，故 $\operatorname{C\ell}^0 \cong {\mathbb{Q}}[t]/(t^2 - d) = {\mathbb{Q}}(\sqrt d)$：二次域是其自身范数型的偶 Clifford 代数。整个 $\operatorname{C\ell}({\mathbb{Q}}^2, \langle a, b\rangle)$ 是四元数代数 $(a, b)_{\mathbb{Q}}$（第 4.2 节）。

在 ${\mathbb{C}}$ 上有如下结构结论（这里只述证明思路）：若 $q$ 非退化，则 $\operatorname{C\ell}({\mathbb{C}}^{2m}, q) \cong M_{2^m}({\mathbb{C}})$，$\operatorname{C\ell}({\mathbb{C}}^{2m+1}, q) \cong M_{2^m}({\mathbb{C}}) \times M_{2^m}({\mathbb{C}})$。偶数维时取基 $a_1, \dots, a_m, b_1, \dots, b_m$ 使 $a_ia_j + a_ja_i = b_ib_j + b_jb_i = 0$，$a_ib_j + b_ja_i = \delta_{ij}$，令 $a_i$ 在 $\bigwedge(\operatorname{span}\{a_i\}) \cong \bigwedge{\mathbb{C}}^m$ 上作外乘、$b_i$ 作相应的收缩，得到同态 $\operatorname{C\ell} \to M_{2^m}({\mathbb{C}})$；关键在于验证 $2^{2m}$ 个元素 $a_Ib_J$ 的像线性无关，然后比较维数。更一般地，$\operatorname{char} k \ne 2$ 时非退化偶数维二次空间的 Clifford 代数是中心单代数（第 4.2 节）。

> [!IMPORTANT] 引理 1.57（扭转共轭即反射）
> 设 $\operatorname{char} k \ne 2$，$v \in V$ 各向异性。则 $v$ 在 $\operatorname{C\ell}(V,q)$ 中可逆，$v^{-1} = v/q(v)$，并且对 $x \in V$ 有 $v x v^{-1} = -\tau_v(x) \in V$。

**证明.** $v \cdot v = q(v)$ 给出逆元。由 $xv = -vx + 2\beta(x, v)$，$vxv = -v^2x + 2\beta(x,v)v = -q(v)x + 2\beta(x, v)v$，除以 $q(v)$ 即 $vxv^{-1} = -\bigl(x - \tfrac{2\beta(x,v)}{q(v)}v\bigr)$。 $\blacksquare$

取 $V = {\mathbb{R}}^n$，$q = -(x_1^2 + \dots + x_n^2)$，记 $\operatorname{C\ell}_n = \operatorname{C\ell}({\mathbb{R}}^n, q)$。令

$$
\mathrm{Spin}(n) = \{ v_1 v_2 \cdots v_{2r} : r \ge 0,\ v_i \in {\mathbb{R}}^n,\ q(v_i) = -1 \} \subseteq \operatorname{C\ell}_n^0.
$$

单位向量满足 $v^{-1} = -v$，故 $(v_1\cdots v_{2r})^{-1} = v_{2r}\cdots v_1$，$\mathrm{Spin}(n)$ 是群。

> [!IMPORTANT] 定理 1.58（$\mathrm{Spin}(n)$ 是 $\mathrm{SO}(n)$ 的二重覆叠）
> 设 $n \ge 2$。$\rho(g)(x) = gxg^{-1}$ 定义满同态 $\rho\colon\mathrm{Spin}(n) \to \mathrm{SO}(n)$，其核为 $\{\pm 1\}$。

**证明.** 由引理 1.57，$\rho(v_1\cdots v_{2r}) = (-1)^{2r}\tau_{v_1}\cdots\tau_{v_{2r}}$ 是偶数个反射之积，属于 $\mathrm{SO}(n)$；$\rho$ 显然是同态。满射：对 $g \in \mathrm{O}(n)$ 关于 $n$ 归纳，若 $ge_1 \ne e_1$，则 $ge_1 - e_1$ 各向异性（$q$ 定），由引理 1.37 的证明 $\tau_{ge_1 - e_1}g$ 固定 $e_1$，从而保持 $e_1^\perp$；故 $g$ 是至多 $n$ 个反射之积，$\det g = 1$ 时个数为偶数；把各向异性向量正规化为 $q(v) = -1$ 不改变 $\tau_v$，于是 $g \in \operatorname{im}\rho$。核：设 $g = \sum_{|I|\text{偶}} c_Ie_I$ 与每个 $e_i$ 交换。对偶数 $|J|$，$e_i$ 与 $e_J$ 在 $i \notin J$ 时交换、$i \in J$ 时反交换，故 $e_ig - ge_i = 2\sum_{J \ni i} c_J e_ie_J$，而 $e_ie_J = \pm a_i e_{J \setminus\{i\}}$（$J \ni i$）是互不相同的基元素的非零倍数，于是 $c_J = 0$ 对一切非空 $J$ 成立，$g = c \in {\mathbb{R}}$。设 $t$ 为由 $V \to \operatorname{C\ell}_n^{\mathrm{op}}$，$v \mapsto v$ 经泛性质诱导的反自同构（$t(v_1\cdots v_j) = v_j \cdots v_1$，$t$ 固定纯量）。对 $g = v_1\cdots v_{2r}$ 有 $g\,t(g) = \prod_i q(v_i) = 1$；而 $g = c$ 时 $g\,t(g) = c^2$，故 $c = \pm 1$。反之 $-1 = e_1e_1 \in \mathrm{Spin}(n)$ 且 $\rho(-1) = \mathrm{id}$。 $\blacksquare$

#### 例 1.59（$\mathrm{Spin}(2)$ 与 $\mathrm{Spin}(3)$）

  $n = 2$：$J = e_1e_2$ 满足 $J^2 = -1$，$g_\theta = \cos\theta + \sin\theta\, J = e_1 \cdot (-\cos\theta\, e_1 + \sin\theta\, e_2) \in \mathrm{Spin}(2)$。由 $Je_1 = -e_1J$ 得 $g_\theta e_1 g_\theta^{-1} = e_1 g_{-\theta}^{2} = \cos 2\theta\, e_1 + \sin 2\theta\, e_2$，即 $\rho(g_\theta)$ 是转角 $2\theta$ 的旋转；$\mathrm{Spin}(2) \cong \mathrm{U}(1)$，$\rho$ 是 $z \mapsto z^2$。$n = 3$：$\operatorname{C\ell}_3^0$ 以 $1, e_2e_3, e_3e_1, e_1e_2$ 为基，满足四元数关系，故 $\operatorname{C\ell}_3^0 \cong \mathbb{H}$，$\mathrm{Spin}(3)$ 是单位四元数群 $\cong \mathrm{SU}(2) \cong S^3$，$\rho$ 是 $\mathrm{SU}(2) \to \mathrm{SO}(3)$ 的二重覆叠。这一构造在卷五·第 16 章用于构造旋量丛与 Dirac 算子。

## 1.4 形式化与符号镜像

### 1.4.1 Lean 4：线性映射、张量积与 Clifford 代数的类型

——

#### 数值与代码镜像：Lean 4 / Mathlib：LinearMap、TensorProduct、CliffordAlgebra

第一段在 Mathlib 中陈述：多项式代入 $P \mapsto P(f)$（`aeval`）是代数同态，这正是 $V$ 成为 $k[x]$-模的来源（定义 1.1）；Cayley–Hamilton 定理（定理 1.5）对应引理 `LinearMap.aeval_self_charpoly`；双线性映射 $B\colon V \to \operatorname{Hom}(W, K)$ 经 `TensorProduct.lift` 成为张量积上的线性映射且在纯张量上取值 $B(v)(w)$（定义 1.46 的泛性质）；`CliffordAlgebra Q` 是二次型 `Q` 上的类型构造。线性映射类型写作 `LinearMap (RingHom.id K) V W`，即通常带下标箭头记号的展开形式。Mathlib 中 Clifford 代数的生成映射以希腊字母命名，不便用 ASCII 书写，因此第二段在不依赖 Mathlib 的核心语言中定义整系数四元数乘法，并以 `decide` 判定 $e_1 = \mathbf{i}$、$e_2 = \mathbf{j}$ 满足 $\operatorname{C\ell}({\mathbb{R}}^2, -x^2-y^2)$ 的定义关系（例 1.56(2)）。

```lean
import Mathlib

section LinearAlgebraMirror
open Polynomial
variable {K : Type*} [Field K]
variable {V W : Type*} [AddCommGroup V] [Module K V]
variable [AddCommGroup W] [Module K W]

-- 多项式代入是代数同态：V 由此成为 K[X]-模
example (f : Module.End K V) (P Q : Polynomial K) :
    aeval f (P * Q) = aeval f P * aeval f Q :=
  map_mul (aeval f) P Q
-- Cayley-Hamilton 定理
example [FiniteDimensional K V] (f : Module.End K V) :
    aeval f (LinearMap.charpoly f) = 0 :=
  LinearMap.aeval_self_charpoly f
-- 泛性质：lift 把双线性映射 B 变为张量积上的线性映射
example (B : LinearMap (RingHom.id K) V
      (LinearMap (RingHom.id K) W K)) (v : V) (w : W) :
    TensorProduct.lift B (TensorProduct.tmul K v w) = B v w := by
  rw [TensorProduct.lift.tmul]
-- Clifford 代数是二次型上的类型构造
example (Q : QuadraticForm K V) : Type _ := CliffordAlgebra Q
end LinearAlgebraMirror

namespace CliffordDemo
structure Quat where
  re : Int
  x : Int
  y : Int
  z : Int
  deriving DecidableEq
-- Hamilton 乘法，分量依次为 1, i, j, k
def qmul (p q : Quat) : Quat :=
  Quat.mk (p.re * q.re - p.x * q.x - p.y * q.y - p.z * q.z)
    (p.re * q.x + p.x * q.re + p.y * q.z - p.z * q.y)
    (p.re * q.y - p.x * q.z + p.y * q.re + p.z * q.x)
    (p.re * q.z + p.x * q.y - p.y * q.x + p.z * q.re)
def e1 : Quat := Quat.mk 0 1 0 0
def e2 : Quat := Quat.mk 0 0 1 0
def minusOne : Quat := Quat.mk (-1) 0 0 0
-- 定义关系：e1 e1 = -1，e2 e2 = -1，e1 e2 = -(e2 e1)
theorem clifford_relations : qmul e1 e1 = minusOne /\
    qmul e2 e2 = minusOne /\
    qmul e1 e2 = qmul minusOne (qmul e2 e1) := by decide
end CliffordDemo
```

  证明思路：前两个例子直接引用 Mathlib 中的 `map_mul` 与 `aeval_self_charpoly`；张量积的例子以 `rw` 改写引理 `TensorProduct.lift.tmul`；四元数部分是具体整数运算，由 `decide` 判定。

——

### 1.4.2 SymPy：Jordan 型、不变因子与惯性指数

——

#### 数值与代码镜像：Python / SymPy：例 1.12 的复核与实对称型的合同对角化

脚本做三件事：(一) 以幺模整数矩阵 $P$ 构造 $A = P\,\operatorname{diag}(J_2(2), J_1(2), J_1(3))\,P^{-1}$，调用 `jordan_form` 并计算 $\dim\operatorname{ker}(A - 2I)^j$；(二) 对 $xI - A$ 分别用 SymPy 的 Smith 型不变因子与行列式因子之比 $D_j/D_{j-1}$（定理 1.15）求不变因子；(三) 按定理 1.29 之后描述的对称初等变换把实对称矩阵 $B$ 合同对角化，比较对角元符号与特征值符号（定理 1.30）。

```python
from itertools import combinations
import numpy as np
from sympy import Matrix, symbols, eye, diag, gcd, factor, QQ
from sympy.matrices.normalforms import invariant_factors

x = symbols('x')
# 一：与 J2(2), J1(2), J1(3) 之和相似的整数矩阵
J = diag(Matrix([[2, 1], [0, 2]]), 2, 3)
P = Matrix([[1, 1, 0, 0], [0, 1, 1, 0],
            [0, 0, 1, 1], [1, 0, 0, 2]])
A = P * J * P.inv()
print("det P =", P.det(), " A =", A.tolist())
print("Jordan J =", A.jordan_form()[1].tolist())
N = A - 2 * eye(4)
print("dim ker N^k:", [4 - (N**k).rank() for k in (1, 2, 3)])
# 二：xI - A 的不变因子，两种算法互相核对
C = x * eye(4) - A
inv = invariant_factors(C, domain=QQ[x])
print("Smith:", [factor(f.as_expr()) for f in inv])
D = [1]
for k in range(1, 5):
    g = 0
    for r in combinations(range(4), k):
        for c in combinations(range(4), k):
            g = gcd(g, C.extract(list(r), list(c)).det())
    D.append(g)
print("D_k/D_(k-1):",
      [factor(D[k] / D[k - 1]) for k in range(1, 5)])
# 三：实对称矩阵的合同对角化
def congruence_diag(S):
    S, n = Matrix(S), S.rows
    E = eye(n)
    for i in range(n):
        if S[i, i] == 0:
            j = next((j for j in range(i + 1, n)
                      if S[i, j] != 0), None)
            if j is None:
                continue
            if S[j, j] != 0:  # 交换第 i, j 行列
                S.row_swap(i, j); S.col_swap(i, j)
                E.col_swap(i, j)
            else:  # 把第 j 行列加到第 i 行列
                S[:, i] += S[:, j]; S[i, :] += S[j, :]
                E[:, i] += E[:, j]
        for j in range(i + 1, n):
            t = S[j, i] / S[i, i]
            S[:, j] -= t * S[:, i]; S[j, :] -= t * S[i, :]
            E[:, j] -= t * E[:, i]
    return S, E

B = Matrix([[0, 1, 2], [1, 0, 3], [2, 3, 0]])
S, E = congruence_diag(B)
d = [S[i, i] for i in range(3)]
print("E^T B E diagonal:", E.T * B * E == diag(*d), d)
sig = lambda v: (sum(1 for t in v if t > 0),
                 sum(1 for t in v if t < 0))
ev = np.linalg.eigvalsh(np.array(B, dtype=float))
print("inertia:", sig(d), "eigen:", sig(ev))
```

  **运行结果**：脚本输出 `det P = 1`，$A$ 即例 1.12 中的矩阵 `[[1, 2, -2, 1], [0, 2, 0, 0], [-1, 1, 1, 1], [-3, 4, -4, 5]]`；Jordan 型为 `[[2, 1, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 3]]`，即 $\operatorname{diag}(J_2(2), J_1(2), J_1(3))$；`dim ker N\^{}k: [2, 3, 3]`，与例 1.12 按公式 (1.1) 的推算一致。两种算法给出相同的不变因子 `[1, 1, x - 2, (x - 3)*(x - 2)**2]`：非平凡不变因子为 $d_1 = x - 2$，$d_2 = (x-2)^2(x-3) = m_A$，初等因子 $(x-2)$、$(x-2)^2$、$(x-3)$ 恰对应三个 Jordan 块。对 $B$（对角元全为零，触发“加行列”分支）得到 `E\^{}T B E diagonal: True [2, -1/2, -12]`，对角元的符号给出惯性指数 `(1, 2)`，与 NumPy 求得的特征值符号 `(1, 2)` 相同；对角元乘积 $12 = \det B$，与 $\det E = \pm 1$ 相符。

——

> [!NOTE] 分类不变量账本与跨章联系
> - **算子的相似分类与谱理论**：域 $k$ 上有限维空间的线性算子在相似下由不变因子组 $d_1 \mid \cdots \mid d_r$ 完全分类（等价地由初等因子；$\chi$ 分裂时由 Jordan 块的多重集），$\chi_T = \prod d_i$，$m_T = d_r$；相似性不随域扩张而改变。这是第 5.1 节 PID 结构定理在 $k[x]$ 上的情形，其 ${\mathbb{Z}}$ 上的对应物是有限生成阿贝尔群的分类。可对角化的交换族可同时对角化；Jordan–Chevalley 分解 $T = S + N$ 在第 13.2 节推广为半单李代数中的抽象 Jordan 分解。配备内积时，正规/实对称算子的谱定理导出极分解 $T = UP$ 与奇异值分解 $A = U\Sigma V^*$（卷十·第 2 章）；非负不可约矩阵的主谱由 Perron–Frobenius 定理控制。
> - **双线性型的合同分类**：交错型在任意域上仅由秩分类；$\operatorname{char} k \ne 2$ 时对称型经 Schur 补分块合同可逐块正交分裂：${\mathbb{C}}$ 上由秩，${\mathbb{R}}$ 上由 $(p, s, z)$，${\mathbb{F}}_q$ 上由秩与判别式分类；正交群 $\mathrm{O}(V, q)$ 由至多 $n$ 个反射生成（Cartan–Dieudonné 定理）。一般域上由 Witt 指数与各向异性核分类，后者的总体由 Witt 环刻画：$W({\mathbb{C}}) \cong {\mathbb{Z}}/2$，$W({\mathbb{R}}) \cong {\mathbb{Z}}$，$|W({\mathbb{F}}_q)| = 4$；其基本理想滤过 $I(k)^m$ 由 $m$-重 Pfister 型生成，二次层不变量由 Hasse–Witt / Clifford 不变量给出（${\mathbb{Q}}$ 上对 $\langle a_1, \dots, a_n\rangle$ 为 $\prod_{i<j}(a_i, a_j)_\ell$，见例 1.56 与第 4.2 节），并由 Hasse–Minkowski 原理拼合（卷六·第 1.3 节）。
> - **多重线性构造**：张量积由卷一·第 2 章的泛性质刻画；$\operatorname{Sym}(V) \cong k[x_1,\dots,x_n]$ 是几何宇宙的坐标环（第 9、12 章）；$\bigwedge V$ 给出行列式与子式，从而给出行列式因子；$\operatorname{Sym}(V)$ 与 $\bigwedge(V^*)$ 互为 Koszul 对偶（第 16.2 节）；$\operatorname{C\ell}(V,q)$ 是 $\bigwedge V$ 的形变，其可逆元给出 $\mathrm{Spin}(n) \to \mathrm{SO}(n)$ 的二重覆叠，供卷五·第 16 章构造旋量与 Dirac 算子。

## 本章习题

1. **1.1** **[基础]**  (a) 证明：当 $n \le 3$ 时，$A, B \in M_n(k)$ 相似当且仅当 $\chi_A = \chi_B$ 且 $m_A = m_B$；特别地，$n \le 3$ 时两个幂零矩阵相似当且仅当它们的最小多项式相同。(b) 列出 $M_4(k)$ 中幂零矩阵的全部相似类（对应 $4$ 的分拆），对每一类写出秩、最小多项式与不变因子组，并指出哪两类具有相同的 $\chi$ 与 $m$。
2. **1.2** **[基础]**  (a) 证明 $M_n({\mathbb{R}})$ 上 $\beta(A, B) = \operatorname{tr}(AB)$ 是非退化对称双线性型，并求其惯性指数。（提示：对称矩阵与反对称矩阵关于 $\beta$ 正交。）(b) 设 $d \ne 0, 1$ 为无平方因子整数，$K = {\mathbb{Q}}(\sqrt d)$。求迹型 $(\alpha, \gamma) \mapsto \operatorname{Tr}_{K/{\mathbb{Q}}}(\alpha\gamma)$ 在基 $1, \sqrt d$ 下的 Gram 矩阵、判别式类与扩张到 ${\mathbb{R}}$ 后的惯性指数，并与范数型 $\langle 1, -d\rangle$ 比较。
3. **1.3** **[进阶]**  设 $A = \operatorname{diag}(C(x^2 + 1), C(x^2 + 1))$，$B = C((x^2+1)^2)$，均属于 $M_4({\mathbb{Q}})$。(a) 用行列式因子求二者的不变因子与初等因子，说明它们 $\chi$ 相同但不相似。(b) 求二者在 ${\mathbb{C}}$ 上的 Jordan 型，并验证推论 1.16(2) 在此例中的含义。(c) 设 $B = S + N$ 是 $B$ 在 ${\mathbb{C}}$ 上的 Jordan–Chevalley 分解（定理 1.20）。证明 $S, N$ 的矩阵元属于 ${\mathbb{Q}}(i)$，再对矩阵元作复共轭并利用分解的唯一性证明 $S, N \in M_4({\mathbb{Q}})$；最后验证 $N \ne 0$，$N^2 = 0$。
4. **1.4** **[进阶]**  设 $\operatorname{char} k \ne 2$。(a) 证明 $\operatorname{C\ell}({\mathbb{R}}^2, x^2 + y^2) \cong M_2({\mathbb{R}})$ 与 $\operatorname{C\ell}({\mathbb{R}}^2, x^2 - y^2) \cong M_2({\mathbb{R}})$，而 $\operatorname{C\ell}({\mathbb{R}}^2, -x^2-y^2) \cong \mathbb{H}$ 是可除代数；说明这三个型中哪些判别式相同。(b) 对 $a, b \in k^\times$，证明 $\operatorname{C\ell}^0(k^2, \langle a, b\rangle) \cong k[t]/(t^2 + ab)$，并由此说明该偶 Clifford 代数是域当且仅当 $\langle a, b\rangle$ 各向异性。
5. **1.5** **[挑战]**  设 $A \in M_n(k)$ 的不变因子为 $d_1 \mid \cdots \mid d_r$，$\mathcal{C}(A) = \{B \in M_n(k) : AB = BA\}$。(a) 证明 $\mathcal{C}(A) \cong \operatorname{End}_{k[x]}(V_A)$，且对非零的 $a, b \in k[x]$ 有 $\operatorname{Hom}_{k[x]}(k[x]/(a), k[x]/(b)) \cong k[x]/(\gcd(a, b))$。(b) 证明
    
$$
\dim_k \mathcal{C}(A) = \sum_{i=1}^r (2r - 2i + 1)\deg d_i.
$$

    (c) 推出 $\dim_k\mathcal{C}(A) \ge n$，且等号成立当且仅当 $m_A = \chi_A$，当且仅当 $\mathcal{C}(A) = k[A]$。
6. **1.6** **[编程]**  用 SymPy 编写脚本：(a) 取 $J = \operatorname{diag}(J_3(1), J_1(1), J_1(-1))$ 与一个行列式为 $1$ 的整数矩阵 $P$，令 $A = PJP^{-1}$，计算行列式因子与不变因子，验证 $d_r(A) = 0$ 且 $d_r$ 的任一真因子都不零化 $A$，并与 `jordan_form` 对照。(b) 对 $n = 2, \dots, 8$，把 ${\mathbb{Q}}^n$ 上的二次型 $\sum_{i<j}x_ix_j$ 合同对角化，求其扩张到 ${\mathbb{R}}$ 后的惯性指数，猜出一般公式并证明之。(c) 验证 Pauli 矩阵 $\sigma_1, \sigma_2, \sigma_3$ 满足 $\sigma_i\sigma_j + \sigma_j\sigma_i = 2\delta_{ij}I$，并计算 $8$ 个乘积 $\sigma_I$ 作为 ${\mathbb{R}}$-向量在 $M_2({\mathbb{C}}) \cong {\mathbb{R}}^8$ 中的秩，由此给出同构 $\operatorname{C\ell}({\mathbb{R}}^3, x^2 + y^2 + z^2) \cong M_2({\mathbb{C}})$。
