# 第 12 章 层上同调、平展上同调与代数曲线

> [!TIP] 从粘合障碍到有限域上的点数
> 第 11 章把交换环几何化为概形，并在其上定义了准凝聚层、除子与 Picard 群。本章处理两个相互关联的问题。其一，局部有解的问题何时有整体解：整体截面函子 $\Gamma(X,-)$ 只是左正合的，它的右导出函子 $H^i(X,-)$ 度量局部截面粘合为整体截面的障碍。其二，定义在有限域上的几何对象有多少个有理点：Weil 猜想断言 $\#X({\mathbb{F}}_{q^m})$ 由某种上同调上 Frobenius 作用的特征值控制。Zariski 拓扑过于粗糙，给不出这样的上同调，因此需要 Grothendieck 的平展拓扑。
>
>   三大试水宇宙中的对照如下。几何一侧：在 ${\mathbb{A}}^n_k = \operatorname{Spec} k[x_1, \dots, x_n]$ 上，准凝聚层的高阶上同调全部为零，准凝聚层的满射在取整体截面后仍满；而在 ${\mathbb{P}}^1_k$ 上 $H^1({\mathbb{P}}^1, {\mathcal{O}}(-2)) \cong k$ 非零，这个一维空间正是 Serre 对偶与曲线亏格的起点。算术一侧：对二次域 $K = {\mathbb{Q}}(\sqrt d)$，$\operatorname{Spec} {\mathcal{O}}_K$ 上可逆层的同构类群 $\operatorname{Pic}(\operatorname{Spec} {\mathcal{O}}_K) = H^1(\operatorname{Spec}{\mathcal{O}}_K, {\mathcal{O}}^\times)$ 就是理想类群 $\operatorname{Cl}(K)$；而 $\operatorname{Spec}{\mathbb{Q}}$ 的平展上同调就是 Galois 上同调，二次域 ${\mathbb{Q}}(\sqrt d)$ 恰好对应 $H^1({\mathbb{Q}}, {\mathbb{Z}}/2) \cong {\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$ 的非零元。非交换线性一侧：$H^1(k, \mathrm{GL}_n) = 1$ 说明 $k^n$ 没有非平凡的 Galois 扭形，而 $H^1(k, \mathrm{PGL}_n)$ 分类 $n^2$ 维中心单代数，即 $M_n(k)$ 的扭形（第 4.2 节 Brauer 群）。
>
>   本章路线：第 12.1 节建立凝聚层上同调、${\mathbb{P}}^n$ 上的完整计算与 Serre 对偶；第 12.2 节引入 Kähler 微分、光滑与平展态射，并对代数曲线证明 Riemann–Roch 定理与 Riemann–Hurwitz 公式；第 12.3 节定义平展景与 $\ell$-进上同调，陈述 Weil 猜想并对曲线证明 zeta 函数的有理性；第 12.4 节用 SymPy 在有限域上数点，由前几个点数确定 $P(T)$ 并预测其余点数。

## 12.1 凝聚层上同调与 Serre 对偶

本节中 $X$ 为概形，$k$ 为域。准凝聚层 $\widetilde M$、射影概形 $\operatorname{Proj} S$ 与扭转层 ${\mathcal{O}}(d)$ 的定义见第 12.2–12.3 节；导出函子的一般理论见第 5 章与卷一第 10 章。

### 12.1.1 导出函子上同调与 Čech 上同调

> [!NOTE] 定义 12.1（层上同调）
> 设 $X$ 为拓扑空间，${\mathbf{Ab}}(X)$ 为 $X$ 上阿贝尔群层的范畴（层与 Topos 的一般理论见卷一第 11 章）；它是有足够多内射对象的阿贝尔范畴，整体截面函子 $\Gamma(X,-)\colon {\mathbf{Ab}}(X) \to {\mathbf{Ab}}$ 左正合。层 $F$ 的第 $i$ 个**层上同调群**（sheaf cohomology group）定义为右导出函子 $H^i(X, F) \coloneqq R^i\Gamma(X, F)$：取内射分解 $0 \to F \to I^0 \to I^1 \to \cdots$，$H^i(X, F)$ 是复形 $\Gamma(X, I^\bullet)$ 的第 $i$ 个上同调。

由导出函子的一般性质：$H^0(X, F) = \Gamma(X, F)$；层的短正合列 $0 \to F' \to F \to F'' \to 0$ 函子性地给出长正合列 $\cdots \to H^i(X, F) \to H^i(X, F'') \xrightarrow{\delta} H^{i+1}(X, F') \to \cdots$。若 $(X, {\mathcal{O}}_X)$ 为环化空间，用内射 ${\mathcal{O}}_X$-模分解计算得到同一组群（内射 ${\mathcal{O}}_X$-模是松弛层，而松弛层是 $\Gamma$-零调的），且当 $X$ 为 $k$-概形、$F$ 为 ${\mathcal{O}}_X$-模时 $H^i(X, F)$ 自然是 $k$-向量空间，记 $h^i(X, F) = \dim_k H^i(X, F)$。导出函子便于建立理论，计算则依赖 Čech 复形。

> [!NOTE] 定义 12.2（Čech 复形）
> 设 $\mathcal U = \{U_0, \dots, U_r\}$ 为 $X$ 的有限开覆盖，$F$ 为阿贝尔群层，记 $U_{i_0 \cdots i_p} = U_{i_0} \cap \cdots \cap U_{i_p}$。令 $\check C^p(\mathcal U, F) = \prod_{i_0 < \cdots < i_p} F(U_{i_0\cdots i_p})$，微分为
>
> $$
> (dc)_{i_0\cdots i_{p+1}} = \sum_{s=0}^{p+1} (-1)^s\, c_{i_0 \cdots \widehat{i_s} \cdots i_{p+1}}\big|_{U_{i_0\cdots i_{p+1}}}.
> $$
>
>   所得复形的上同调记为 $\check H^p(\mathcal U, F)$。在复形前添加 $\check C^{-1} = F(X)$ 与限制映射 $F(X) \to \check C^0$ 得到**增广 Čech 复形**。

在上式中，两个指标 $i_s, i_t$ 同时被删去的项在 $d \circ d$ 中恰出现两次且符号相反，故 $d \circ d = 0$。层公理正好说明增广复形在 $F(X)$ 与 $\check C^0$ 处正合，即 $\check H^0(\mathcal U, F) = F(X)$。把上链按交错规则延拓到任意指标组（交换两个指标变号，重复指标处取零），上述微分公式对任意指标组仍成立；下面的证明使用这一约定。

> [!IMPORTANT] 定理 12.3（仿射概形上 Čech 上同调消失）
> 设 $X = \operatorname{Spec} A$，$F = \widetilde M$ 为准凝聚层，$\mathcal U$ 为 $X$ 的有限仿射开覆盖。则增广 Čech 复形正合；特别地 $\check H^0(\mathcal U, F) = M$，且 $\check H^p(\mathcal U, F) = 0$（$p > 0$）。

**证明.** **第一步（覆盖中含全空间）**。设某个 $U_j = X$，$F$ 为任意层。定义 $h\colon \check C^p \to \check C^{p-1}$（$p \ge 0$）为 $(hc)_{i_0 \cdots i_{p-1}} = c_{j\, i_0 \cdots i_{p-1}}$，其中 $U_{j i_0 \cdots i_{p-1}} = U_{i_0\cdots i_{p-1}}$，$p = 0$ 时 $hc = c_j \in F(X)$。对 $c \in \check C^p$ 直接计算：
  
$$
\begin{aligned}
(hdc)_{i_0\cdots i_p} &= c_{i_0\cdots i_p} - \sum_{s=0}^{p} (-1)^s c_{j\, i_0\cdots\widehat{i_s}\cdots i_p}, \\
    (dhc)_{i_0\cdots i_p} &= \sum_{s=0}^{p} (-1)^s c_{j\, i_0\cdots\widehat{i_s}\cdots i_p},
\end{aligned}
$$

  故 $dh + hd = \mathrm{id}$（$j$ 出现在指标组中时按交错约定计算，结论相同）；在 $\check C^{-1} = F(X)$ 上 $hd(\sigma) = \sigma|_{U_j} = \sigma$。增广复形可缩，从而正合。

  **第二步（局部化归约）**。$X$ 仿射从而分离，故每个 $U_I$ 仿射，增广复形 $K^\bullet$ 是 $A$-模复形。取 $f_1, \dots, f_s \in A$ 生成单位理想，且每个 $D(f_j)$ 含于某个 $U_{i(j)}$。对仿射开集 $U_I$，$U_I \cap D(f_j)$ 是 $U_I$ 的主开集，由准凝聚性 $F(U_I)_{f_j} = F(U_I \cap D(f_j))$。于是 $(K^\bullet)_{f_j}$ 是 $F|_{D(f_j)}$ 关于覆盖 $\{U_i \cap D(f_j)\}_i$ 的增广 Čech 复形，而该覆盖含 $U_{i(j)} \cap D(f_j) = D(f_j)$；由第一步它正合。设 $H$ 为 $K^\bullet$ 某处的上同调模，局部化正合给出 $H_{f_j} = 0$ 对一切 $j$ 成立。对 $x \in H$ 取 $N$ 使 $f_j^N x = 0$（一切 $j$），由 $(f_1^N, \dots, f_s^N) = A$ 得 $x = 0$。 $\blacksquare$

> [!IMPORTANT] 定理 12.4（Serre 仿射消失定理与 Leray 比较定理）
> (1) 设 $X$ 为 Noether 仿射概形，$F$ 为准凝聚层，则 $H^i(X, F) = 0$ 对一切 $i > 0$ 成立。(2) 设 $X$ 为 Noether 分离概形，$\mathcal U$ 为有限仿射开覆盖，$F$ 为准凝聚层，则存在与长正合列相容的自然同构 $\check H^i(\mathcal U, F) \cong H^i(X, F)$。（两条结论去掉 Noether 假设仍成立。）

**证明要点.** (1) 设 $X = \operatorname{Spec} A$，$F = \widetilde M$。把 $M$ 嵌入内射 $A$-模 $I$；Noether 环上 $\widetilde I$ 是松弛层，从而 $\Gamma$-零调。商层 $\widetilde{I/M}$ 仍准凝聚，长正合列给出 $H^1(X, F) = \operatorname{coker}(I \to I/M) = 0$ 与 $H^{i}(X, F) \cong H^{i-1}(X, \widetilde{I/M})$（$i \ge 2$），对 $i$ 归纳即得。(2) 把 $F$ 嵌入松弛准凝聚层 $G$，商层 $R$ 准凝聚。分离性保证每个 $U_I$ 仿射，由 (1) 得 $0 \to F(U_I) \to G(U_I) \to R(U_I) \to 0$ 正合，于是 Čech 上同调也有长正合列；松弛层的 Čech 与导出函子高阶上同调都为零。两侧同作维数平移并对 $i$ 归纳，即得同构。 $\blacksquare$

#### 例 12.5（${\mathbb{A}}^2_k \setminus \{0\}$ 不是仿射概形）

  设 $U = {\mathbb{A}}^2_k \setminus \{0\}$，用覆盖 $U_1 = D(x)$、$U_2 = D(y)$ 计算。$\check C^0 = k[x,y]_x \oplus k[x,y]_y$，$\check C^1 = k[x,y]_{xy}$，$d(f, g) = g - f$。以 Laurent 单项式 $x^a y^b$ 为基：$k[x,y]_x$ 由 $b \ge 0$ 的单项式张成，$k[x,y]_y$ 由 $a \ge 0$ 的张成。于是 $\check H^0 = k[x,y]$，而 $\check H^1$ 以全部 $x^a y^b$（$a, b < 0$）为基，是无限维的。若 $U$ 仿射，则由定理 12.3，仿射覆盖 $\{U_1, U_2\}$ 的 $\check H^1$ 应为零；故 $U$ 不是仿射的。由于 $U$ 分离，定理 12.4(2) 说明这也就是 $H^0(U, {\mathcal{O}}_U) = k[x,y]$ 与 $H^1(U, {\mathcal{O}}_U)$。这是试水宇宙 $k[x_1, \dots, x_n]$ 中上同调检测“非仿射性”的最小例子。

### 12.1.2 射影空间的上同调

先对 ${\mathbb{P}}^1$ 做完整的 Čech 计算。记 $S = k[x_0, x_1]$，$U_i = D_+(x_i)$，则 $\Gamma(U_0, {\mathcal{O}}(d)) = (S_{x_0})_d$ 由 $x_0^a x_1^b$（$a + b = d$，$b \ge 0$）张成，$\Gamma(U_1, {\mathcal{O}}(d)) = (S_{x_1})_d$ 由 $a \ge 0$ 的单项式张成，$\Gamma(U_{01}, {\mathcal{O}}(d)) = (S_{x_0x_1})_d$ 由全部 $a + b = d$ 的 Laurent 单项式张成。Čech 微分 $(f, g) \mapsto g - f$ 的核是 $(S_{x_0})_d \cap (S_{x_1})_d = S_d$，像由 $a \ge 0$ 或 $b \ge 0$ 的单项式张成，余核以 $a, b \le -1$ 的单项式为基。因此

$$
h^0({\mathbb{P}}^1, {\mathcal{O}}(d)) = \max(d+1, 0), \qquad h^1({\mathbb{P}}^1, {\mathcal{O}}(d)) = \max(-d-1, 0).
$$

特别地 $H^1({\mathbb{P}}^1, {\mathcal{O}}(-2)) = k \cdot (x_0x_1)^{-1}$。一般维数的情形用同样的单项式记账加上定理 12.3 第一步的同伦。

> [!IMPORTANT] 定理 12.6（${\mathbb{P}}^n$ 上扭转层的上同调）
> 设 $A$ 为环（例如域 $k$），$S = A[x_0, \dots, x_n]$，$n \ge 1$，$d \in {\mathbb{Z}}$。则
>
> 1. $H^0({\mathbb{P}}^n_A, {\mathcal{O}}(d)) \cong S_d$，是秩为 $\binom{n+d}{n}$ 的自由 $A$-模（$d < 0$ 时为零）；
> 2. $H^n({\mathbb{P}}^n_A, {\mathcal{O}}(d))$ 是以 Laurent 单项式 $x_0^{a_0}\cdots x_n^{a_n}$（全部 $a_i \le -1$，$\sum a_i = d$）的类为基的自由 $A$-模，秩为 $\binom{-d-1}{n}$（$d > -n-1$ 时为零）；
> 3. $0 < i < n$ 时 $H^i({\mathbb{P}}^n_A, {\mathcal{O}}(d)) = 0$；$i > n$ 时亦为零。

**证明.** ${\mathbb{P}}^n_A$ 分离，由定理 12.4(2)（定理末已说明 Noether 假设可以去掉）可用覆盖 $U_i = D_+(x_i)$ 的 Čech 复形计算。对 $I \subseteq \{0, \dots, n\}$，$\Gamma(U_I, {\mathcal{O}}(d)) = (S_{x_I})_d$（$x_I = \prod_{i \in I} x_i$）以 $\sum a_i = d$ 且 $a_i \ge 0$（$i \notin I$）的 Laurent 单项式 $x^a$ 为基，限制映射是包含。因此 Čech 复形按多重次数 $a \in {\mathbb{Z}}^{n+1}$ 分解为直和。在 $\check C^0$ 之前添加 $S_d$（$I = \varnothing$ 的项，经对角映射进入 $\check C^0$）。记 $N(a) = \{i : a_i < 0\}$，则多重次数 $a$ 的部分为 $\widetilde C_a^p = \bigoplus_{I \supseteq N(a),\, |I| = p+1} A\, x^a$，微分取 Čech 符号。若 $N(a) \ne \{0, \dots, n\}$，取 $j \notin N(a)$，令 $(hc)_I = c_{\{j\} \cup I}$（按交错约定）。$I \supseteq N(a)$ 蕴含 $\{j\} \cup I \supseteq N(a)$，而 $dh + hd$ 展开式中删去某个 $i_s \in N(a)$ 的项在两边都不在复形中，按零计；其余项与定理 12.3 第一步逐项相同，故 $dh + hd = \mathrm{id}$，$\widetilde C_a^\bullet$ 正合。于是：$N(a) = \varnothing$ 时多重次数 $a$ 只贡献 $H^0$ 中的一维（$x^a \in S_d$ 的像），这同时证明了 $H^0 = S_d$；$\varnothing \ne N(a) \ne \{0,\dots,n\}$ 时无贡献；$N(a) = \{0, \dots, n\}$ 时复形只有 $p = n$ 一项，贡献 $H^n$ 中的一维。计数：$\sum a_i = d$、$a_i \ge 0$ 的解数为 $\binom{n+d}{n}$；令 $b_i = -a_i - 1 \ge 0$，$\sum b_i = -d-n-1$ 的解数为 $\binom{-d-1}{n}$。$i > n$ 时 Čech 复形为零。 $\blacksquare$

### 12.1.3 有限性、Serre 消失与 Euler 示性数

> [!IMPORTANT] 定理 12.7（Serre 有限性与消失定理）
> 设 $A$ 为 Noether 环，$X$ 为射影 $A$-概形（${\mathbb{P}}^N_A$ 的闭子概形），$F$ 为凝聚层。则
>
> 1. 每个 $H^i(X, F)$ 是有限生成 $A$-模，且 $i > N$ 时为零；
> 2. 存在 $m_0$，使 $H^i(X, F(m)) = 0$ 对一切 $i > 0$、$m \ge m_0$ 成立。

**证明.** 设 $j\colon X \hookrightarrow P = {\mathbb{P}}^N_A$ 为闭浸入。用覆盖 $\{U_i \cap X\}$ 计算知 $H^i(X, F) = H^i(P, j_*F)$，且 $j_*(F(m)) = (j_*F)(m)$，故可设 $X = P$。由 Serre 定理（$m \gg 0$ 时 $F(m)$ 由整体截面生成），存在 $m_1$ 与满射 ${\mathcal{O}}(-m_1)^{\oplus s} \twoheadrightarrow F$，其核 $G$ 仍为凝聚层。$i > N$ 时由 $N+1$ 个仿射开集的 Čech 复形知 $H^i = 0$。对 $i$ 从 $N$ 向下归纳，命题对*一切*凝聚层同时考虑。(1) 长正合列 $H^i({\mathcal{O}}(-m_1))^{\oplus s} \to H^i(F) \to H^{i+1}(G)$ 中左端有限生成（定理 12.6），右端由归纳假设有限生成，$A$ 为 Noether 环，故 $H^i(F)$ 有限生成。(2) 设 $i \ge 1$。把短正合列扭 $m$ 次得 $0 \to G(m) \to {\mathcal{O}}(m - m_1)^{\oplus s} \to F(m) \to 0$；当 $m - m_1 > -N-1$ 时 $H^i({\mathcal{O}}(m - m_1)) = 0$，由归纳假设 $m \gg 0$ 时 $H^{i+1}(G(m)) = 0$，夹在其间的 $H^i(F(m))$ 为零。 $\blacksquare$

特别地，射影 $k$-概形上凝聚层的各上同调群（包括整体截面空间）都是有限维的。对射影 $k$-概形 $X$ 与凝聚层 $F$，定义 **Euler 示性数**（Euler characteristic）$\chi(X, F) = \sum_i (-1)^i h^i(X, F)$。长正合列与有限维向量空间正合列的交错维数和为零，给出可加性：短正合列 $0 \to F' \to F \to F'' \to 0$ 满足 $\chi(F) = \chi(F') + \chi(F'')$。由定理 12.6，对一切 $d \in {\mathbb{Z}}$ 有

$$
\chi({\mathbb{P}}^n_k, {\mathcal{O}}(d)) = \frac{(d+1)(d+2)\cdots(d+n)}{n!},
$$

右边在 $d \ge 0$ 时为 $h^0 = \binom{n+d}{n}$，在 $-n \le d \le -1$ 时为零，在 $d \le -n-1$ 时为 $(-1)^n \binom{-d-1}{n} = (-1)^n h^n$。一般地，$m \mapsto \chi(X, F(m))$ 是 $m$ 的多项式（证明要点：必要时扩张基域使 $k$ 无限，取不含 $F$ 的相伴点的超平面 $H$，由正合列 $0 \to F(m-1) \to F(m) \to F|_H(m) \to 0$ 与可加性对 $\dim \operatorname{Supp} F$ 归纳）；由定理 12.7(2)，$m \gg 0$ 时它等于 $h^0(X, F(m))$，即第 11.2 节的 Hilbert 多项式。因此 Hilbert 多项式在一切 $m \in {\mathbb{Z}}$ 处的值都有上同调解释。

> [!WARNING] 整体截面不右正合，Čech 覆盖的选择
> 在 ${\mathbb{P}}^1_k$ 上，$P = (1:0)$、$Q = (0:1)$，乘以 $x_0x_1$ 给出正合列 $0 \to {\mathcal{O}}(-2) \to {\mathcal{O}} \to \kappa(P) \oplus \kappa(Q) \to 0$，但整体截面 $k \to k^2$ 不满。缺口恰由 $H^1({\mathbb{P}}^1, {\mathcal{O}}(-2)) \cong k$ 度量，连接同态由 Čech 计算显式给出（习题 12.1）。另一方面，Čech 上同调只有在覆盖足够细时才等于层上同调：若用只含 ${\mathbb{P}}^1$ 自身的平凡覆盖，得到 $\check H^1 = 0$，与 $H^1({\mathbb{P}}^1, {\mathcal{O}}(-2)) = k$ 不符。只要各非空有限交对所取的层都没有高阶上同调，Leray 比较定理就适用。分离概形的仿射开覆盖对准凝聚层满足这一条件，而在非分离概形上，两个仿射开集之交可能不再仿射。例如把两个 ${\mathbb{A}}^2_k$ 沿 ${\mathbb{A}}^2 \setminus \{0\}$ 粘合得到原点加倍的平面 $X$，两片之交是例 12.5 中的 ${\mathbb{A}}^2 \setminus \{0\}$。两片覆盖的 Čech 复形只有两项，故 $\check H^2 = 0$；而 Mayer–Vietoris 长正合列给出 $H^2(X, {\mathcal{O}}_X) \cong H^1({\mathbb{A}}^2 \setminus \{0\}, {\mathcal{O}}) \ne 0$。

### 12.1.4 Serre 对偶

> [!IMPORTANT] 命题 12.8（${\mathbb{P}}^n$ 上的 Serre 对偶）
> 记 $\omega = {\mathcal{O}}_{{\mathbb{P}}^n_k}(-n-1)$，则 $H^n({\mathbb{P}}^n_k, \omega) = k \cdot (x_0\cdots x_n)^{-1} \cong k$，且对一切 $i, d$，乘法配对
>
> $$
> H^i({\mathbb{P}}^n, {\mathcal{O}}(d)) \times H^{n-i}({\mathbb{P}}^n, {\mathcal{O}}(-d-n-1)) \to H^n({\mathbb{P}}^n, \omega) \cong k
> $$
>
>   是完全配对。

**证明.** $0 < i < n$ 时两侧均为零。$i = 0$ 时，$H^0$ 的基 $x^a$（$a_i \ge 0$，$\sum a_i = d$）与 $H^n$ 的基 $x^b$（$b_i \le -1$，$\sum b_i = -d-n-1$）相乘得 $x^{a+b}$，其在 $H^n(\omega)$ 中的类非零当且仅当一切 $a_i + b_i \le -1$；结合 $\sum (a_i + b_i) = -n-1$，这迫使 $b = -a - \mathbf 1$。故两组基互为对偶基。$i = n$ 的情形对称。 $\blacksquare$

一般射影概形上的对偶需要一个替代 ${\mathcal{O}}(-n-1)$ 的层。设 $X$ 为域 $k$ 上纯 $n$ 维射影概形，若凝聚层 $\omega_X$ 与线性映射 $t\colon H^n(X, \omega_X) \to k$ 使得对一切凝聚层 $F$，配对 $\operatorname{Hom}(F, \omega_X) \times H^n(X, F) \to H^n(X, \omega_X) \xrightarrow{t} k$ 完全，则称 $(\omega_X, t)$ 为 $X$ 的**对偶化层**（dualizing sheaf）。由表示函子的唯一性（卷一第 4 章），对偶化层若存在则在唯一同构下唯一。

> [!IMPORTANT] 定理 12.9（Serre 对偶定理）
> 设 $X$ 为域 $k$ 上纯 $n$ 维射影概形。
>
> 1. $X$ 有对偶化层 $(\omega_X, t)$；若 $X \subseteq {\mathbb{P}}^N$ 为闭子概形，则 $\omega_X \cong \mathcal{E}\!\mathit{xt}^{N-n}_{{\mathcal{O}}_{{\mathbb{P}}^N}}({\mathcal{O}}_X, {\mathcal{O}}_{{\mathbb{P}}^N}(-N-1))$。
> 2. 若 $X$ 是 Cohen–Macaulay 的（例如光滑），则对一切凝聚层 $F$ 与一切 $i$ 有自然同构 $\operatorname{Ext}^{n-i}_X(F, \omega_X) \cong H^i(X, F)^\vee$；特别地，对局部自由层 $E$，配对 $H^i(X, E) \times H^{n-i}(X, E^\vee \otimes \omega_X) \to H^n(X, \omega_X) \xrightarrow{t} k$ 完全。
> 3. 若 $X$ 在 $k$ 上光滑，则 $\omega_X \cong \bigwedge^n \Omega_{X/k}$（$\Omega_{X/k}$ 见第 12.2 节）。
> 4. 若 $X$ 是 Cohen–Macaulay 的，则 $\omega_X$ 可逆当且仅当 $X$ 的一切局部环是 Gorenstein 环。

**证明要点.** 对 $X = {\mathbb{P}}^N$，命题 12.8 与 $\operatorname{Hom}({\mathcal{O}}(m), \omega) = H^0(\omega(-m))$ 给出 ${\mathcal{O}}(-N-1)$ 的对偶性，再用 $\bigoplus {\mathcal{O}}(m_j) \twoheadrightarrow F$ 的表现与 $\operatorname{Hom}$、$H^N$ 的正合性推到一切凝聚层。对闭子概形 $X \subseteq {\mathbb{P}}^N$，有

$$
\operatorname{Hom}_X(F, \mathcal{E}\!\mathit{xt}^{N-n}({\mathcal{O}}_X, \omega_{{\mathbb{P}}^N})) \cong \operatorname{Ext}^{N-n}_{{\mathbb{P}}^N}(F, \omega_{{\mathbb{P}}^N}),
$$

  后者由 ${\mathbb{P}}^N$ 上的对偶与 Serre 消失化为 $H^n(X, F)^\vee$。(2) 的关键是：$i < N - n$ 时 $\mathcal{E}\!\mathit{xt}^i({\mathcal{O}}_X, \omega_{{\mathbb{P}}^N}) = 0$ 总成立，而 $i > N - n$ 时的消失由 Auslander–Buchsbaum 公式等价于各局部环深度等于维数，即 Cohen–Macaulay 条件（第 10.3 节），从而高阶 $\operatorname{Ext}$ 不产生额外项。(3) 需比较 $\mathcal{E}\!\mathit{xt}$ 与 $\det\Omega$，用 Koszul 复形计算正则嵌入的 $\mathcal{E}\!\mathit{xt}$。(4) 是第 10.3 节局部判据（对偶化模与环同构当且仅当环为 Gorenstein）的整体化。 $\blacksquare$

对 ${\mathbb{P}}^N$ 中次数为 $d_1, \dots, d_c$ 的完全交 $X$，伴随公式给出 $\omega_X \cong {\mathcal{O}}_X(d_1 + \cdots + d_c - N - 1)$；完全交是 Gorenstein 的，与 (4) 相符。对光滑射影几何整曲线 $C$ 与可逆层 $L$，定理 12.9 化为

$$
H^1(C, L) \cong H^0(C, \omega_C \otimes L^{-1})^\vee, \qquad \omega_C = \Omega_{C/k}. \tag{12.1}
$$

定义 $C$ 的**亏格**（genus）为 $g = h^1(C, {\mathcal{O}}_C) = h^0(C, \omega_C)$。

### 12.1.5 Stein 分解、Zariski 主定理与 GAGA

真态射（第 11.3 节）的凝聚层高阶直像 $R^i f_*\mathcal{F}$ 仍是凝聚层（Grothendieck 有限性定理，推广定理 12.7(1)），这一有限性是下面两个结构定理的共同基础。

> [!IMPORTANT] 定理 12.10（Stein 分解与 Zariski 主定理）
> 设 $f \colon X \to Y$ 为 Noether 概形之间的态射。
>
> 1. **Stein 分解**（Stein factorization）：若 $f$ 真，则 $f_*{\mathcal{O}}_X$ 是有限凝聚 ${\mathcal{O}}_Y$-代数；令 $Y' \coloneqq \underline{\operatorname{Spec}}_Y(f_*{\mathcal{O}}_X)$，则 $f$ 分解为 $X \xrightarrow{f'} Y' \xrightarrow{g} Y$，其中 $g$ 有限，$f'$ 真且 $f'_*{\mathcal{O}}_X = {\mathcal{O}}_{Y'}$，从而 $f'$ 的每个几何纤维非空且连通。
> 2. **Zariski 主定理**（Zariski's Main Theorem）：
>     (a) 若 $X, Y$ 为整概形、$Y$ 正规且 $f$ 为双有理真态射，则 $f_*{\mathcal{O}}_X = {\mathcal{O}}_Y$，因而 $f$ 的所有纤维连通；
>     (b) 一般地，任意分离有限型拟有限态射（纤维皆为有限集）$f \colon X \to Y$ 可分解为开浸入 $X \hookrightarrow \overline X$ 后接有限态射 $\overline X \to Y$。

**证明要点.** (1) 由真态射的凝聚有限性，$f_*{\mathcal{O}}_X$ 凝聚，故 $g$ 为有限态射；因 $f$ 经 $g$ 分解，由 $f_*{\mathcal{O}}_X = g_*f'_*{\mathcal{O}}_X$ 与相对仿射性得 $f'_*{\mathcal{O}}_X = {\mathcal{O}}_{Y'}$。$f'$ 的纤维连通性来自形式函数定理 $\widehat{(f'_*{\mathcal{O}}_X)}_{y'} \cong \varprojlim_n H^0(X_n, {\mathcal{O}}_{X_n})$：若纤维不连通则存在非平凡幂等元，它提升为局部环 $\widehat{{\mathcal{O}}}_{Y',y'}$ 中的非平凡幂等元，与局部环无非平凡幂等元矛盾。(2a) 对 Stein 分解中的有限双有理态射 $g \colon Y' \to Y$，在仿射开集上 $B$ 是正规整环 $A$ 的有限扩张且 $\operatorname{Frac} B = \operatorname{Frac} A$，由正规性 $B = A$，故 $g$ 是同构，(2a) 即从 (1) 得出。(2b) 证明从略（构造 ${\mathcal{O}}_Y$ 在 $f_*{\mathcal{O}}_X$ 中的整闭包并验证拟有限点处的开性）。 $\blacksquare$

当基域为 ${\mathbb{C}}$ 时，射影代数几何的凝聚层上同调与复解析几何（卷五第 18 章）之间存在严格等价。对 ${\mathbb{C}}$ 上有限型概形 $X$，在复点集 $X({\mathbb{C}})$ 上取经典拓扑，局部用环境空间的全纯函数层模去定义 $X$ 的方程生成的理想层，得到复解析空间 $X^{\mathrm{an}}$，并有态射 $\iota \colon X^{\mathrm{an}} \to X$ 与解析化函子 $\mathcal{F} \mapsto \mathcal{F}^{\mathrm{an}} \coloneqq \iota^*\mathcal{F} = \iota^{-1}\mathcal{F} \otimes_{\iota^{-1}{\mathcal{O}}_X} {\mathcal{O}}_{X^{\mathrm{an}}}$。

> [!IMPORTANT] 定理 12.11（Serre GAGA 原理）
> 设 $X$ 为 ${\mathbb{C}}$ 上射影（更一般地，真）概形。则解析化函子 $\mathcal{F} \mapsto \mathcal{F}^{\mathrm{an}}$ 满足：
>
> 1. 对任意凝聚代数层 $\mathcal{F}$ 与 $i \ge 0$，典范映射 $H^i(X, \mathcal{F}) \xrightarrow{\sim} H^i(X^{\mathrm{an}}, \mathcal{F}^{\mathrm{an}})$ 为同构；
> 2. $\mathcal{F} \mapsto \mathcal{F}^{\mathrm{an}}$ 是 $X$ 上凝聚代数层范畴到 $X^{\mathrm{an}}$ 上凝聚解析层范畴的等价。

证明从略（核心是对 ${\mathbb{P}}^n_{\mathbb{C}}$ 比较 ${\mathcal{O}}(d)$ 的代数与解析上同调并结合 Cartan–Serre 解析有限性定理对维数归纳）。直接推论之一是 **Chow 定理**：${\mathbb{C}}{\mathbb{P}}^n$ 的任意闭复解析子空间（对应凝聚解析理想层）必为射影闭子概形的解析化；且复射影簇之间的全纯映射皆为代数态射（由其图在 $X \times Y$ 中的代数性得出）。

## 12.2 光滑、平展与代数曲线

### 12.2.1 Kähler 微分、光滑与平展态射

> [!NOTE] 定义 12.12（Kähler 微分）
> 设 $\varphi\colon B \to A$ 为环同态。**Kähler 微分模**（module of Kähler differentials）$\Omega_{A/B}$ 是由符号 $da$（$a \in A$）生成、服从 $d(a + a') = da + da'$、$d(aa') = a\,da' + a'\,da$、$d\varphi(b) = 0$ 的 $A$-模。它满足泛性质 $\operatorname{Hom}_A(\Omega_{A/B}, M) \cong \operatorname{Der}_B(A, M)$，其中 $\operatorname{Der}_B(A, M)$ 是 $B$-线性导子 $A \to M$ 之集。对概形态射 $X \to Y$，仿射局部的 $\Omega$ 与局部化交换（$\Omega_{S^{-1}A/B} = S^{-1}\Omega_{A/B}$），粘合为准凝聚层 $\Omega_{X/Y}$。

> [!IMPORTANT] 命题 12.13（Jacobi 表现）
> 若 $A = B[x_1, \dots, x_N]/(f_1, \dots, f_r)$，则 $\Omega_{A/B} = \bigl(\bigoplus_j A\,dx_j\bigr)\big/\bigl(\textstyle\sum_j \frac{\partial f_i}{\partial x_j} dx_j\bigr)_{i=1}^r$，即 Jacobi 矩阵转置 $A^r \to A^N$ 的余核。

**证明.** 由泛性质，只需描述导子 $D\colon A \to M$（$M$ 为 $A$-模）。$B[x]$ 上的 $B$-导子由任意指定的 $D(x_j) = m_j$ 唯一决定，$D(g) = \sum_j \frac{\partial g}{\partial x_j} m_j$。它下降到 $A$ 当且仅当它在理想 $(f_i)$ 上为零；由于 $D(g f_i) = g D(f_i) + f_i D(g)$ 且 $f_i M = 0$，这等价于 $\sum_j \frac{\partial f_i}{\partial x_j} m_j = 0$ 对每个 $i$ 成立。这正是右边模的泛性质。 $\blacksquare$

例如：$\Omega_{k[x_1,\dots,x_n]/k}$ 是以 $dx_j$ 为基的自由模。对可分代数扩张 $L/K$，任意 $\alpha \in L$ 的极小多项式 $f$ 满足 $0 = d(f(\alpha)) = f'(\alpha)\,d\alpha$ 且 $f'(\alpha) \ne 0$，故 $\Omega_{L/K} = 0$；而 $\Omega_{{\mathbb{F}}_p(t)/{\mathbb{F}}_p(t^p)} = {\mathbb{F}}_p(t)\,dt \ne 0$。对 $\operatorname{char} k \ne 2$ 的曲线 $y^2 = x^3 - x$，$\Omega$ 由 $dx, dy$ 生成，关系为 $2y\,dy = (3x^2 - 1)\,dx$；$D(y)$ 与 $D(3x^2 - 1)$ 覆盖整条曲线（$y = 0$ 时 $x \in \{0, \pm 1\}$，此时 $3x^2 - 1 \in \{-1, 2\}$ 非零），在两片上分别由 $dx$、$dy$ 生成，故 $\Omega$ 可逆。尖点 $y^2 = x^3$ 在原点处 $\Omega$ 的纤维为二维，不是秩 1 局部自由的。

> [!NOTE] 定义 12.14（光滑与平展态射）
> 态射 $\pi\colon X \to Y$ 称为**相对维数 $n$ 的光滑态射**（smooth morphism），若存在 $X, Y$ 的开覆盖使 $\pi$ 局部形如某开子概形 $W \subseteq \operatorname{Spec} B[x_1, \dots, x_{n+r}]/(f_1, \dots, f_r) \to \operatorname{Spec} B$，且 $r \times r$ 子式 $\det(\partial f_i/\partial x_j)_{i, j \le r}$ 在 $W$ 上可逆。相对维数 $0$ 的光滑态射称为**平展态射**（étale morphism）。特别地，若 $f \in B[T]$ 首一，$g \in B[T]$，且 $f'$ 在 $(B[T]/(f))_g$ 中可逆，则 $\operatorname{Spec} (B[T]/(f))_g \to \operatorname{Spec} B$ 平展，称为**标准平展**（standard étale）的。

由定义，光滑与平展在基变换与复合下稳定，开浸入是平展的，${\mathbb{A}}^n_Y \to Y$ 光滑。下面的刻画把定义与“平坦族”“局部同构”的直观联系起来。

> [!IMPORTANT] 定理 12.15（光滑与平展的刻画）
> 设 $\pi\colon X \to Y$ 局部有限表现。
>
> 1. $\pi$ 光滑且相对维数为 $n$ $\iff$ $\pi$ 平坦且每个纤维 $X_y$ 是 $\kappa(y)$ 上纯 $n$ 维光滑概形 $\iff$ $\pi$ 平坦、纤维纯 $n$ 维且 $\Omega_{X/Y}$ 局部自由秩 $n$。
> 2. $\pi$ 平展 $\iff$ $\pi$ 平坦且非分歧（即 $\Omega_{X/Y} = 0$；等价地，对每个 $x \mapsto y$，${\mathfrak{m}}_y{\mathcal{O}}_{X,x} = {\mathfrak{m}}_x$ 且 $\kappa(x)/\kappa(y)$ 为有限可分扩张）$\iff$ $\pi$ 平坦且每个纤维是若干 $\operatorname{Spec} K_i$ 的无交并，$K_i/\kappa(y)$ 有限可分。
> 3. （Jacobi 判据）设 $k$ 代数闭，$X = \operatorname{Spec} k[x_1, \dots, x_N]/(f_1, \dots, f_s)$ 在闭点 $x$ 附近纯 $n$ 维。则 $X \to \operatorname{Spec} k$ 在 $x$ 处光滑 $\iff$ $\operatorname{rank}\bigl(\partial f_i/\partial x_j(x)\bigr) = N - n$ $\iff$ $\dim_k {\mathfrak{m}}_x/{\mathfrak{m}}_x^2 = n$。

**证明要点.** (3) 由命题 12.13，$\Omega_{X/k} \otimes \kappa(x)$ 是 $J(x)^{\mathsf T}$ 的余核，维数 $N - \operatorname{rank} J(x)$，且与余切空间 ${\mathfrak{m}}_x/{\mathfrak{m}}_x^2$ 同构。秩等于 $N - n$ 时，可选出 $N - n$ 个方程与 $N - n$ 个变量，使对应的 Jacobi 子式在 $x$ 处非零；这些方程在 $x$ 附近定义一个满足定义 12.14 的 $n$ 维概形 $X' \supseteq X$，其在 $x$ 处的局部环是 $n$ 维正则局部环，从而是整环。满射 ${\mathcal{O}}_{X',x} \twoheadrightarrow {\mathcal{O}}_{X,x}$ 的两端维数都是 $n$，而 $n$ 维 Noether 局部整环模去非零理想后维数严格下降，故它是同构，即其余方程在 $x$ 附近是多余的。(1) 光滑蕴含平坦：对方程逐个切片，用纤维上的 Jacobi 条件与平坦性的局部判据（定理 10.31 与推论 10.32）。反向用纤维的 Jacobi 判据选出局部坐标，再由平坦性把纤维上的表现提升到基上。(2) 是 (1) 在 $n = 0$ 时的特例，纤维描述来自域上平展代数的结构（定理 12.30(1)）。 $\blacksquare$

#### 例 12.16（几何与算术中的平展态射）

  (a) 设 $n \in k^\times$。${\mathbb{G}_m} \to {\mathbb{G}_m}$，$t \mapsto t^n$ 对应 $k[u^{\pm 1}] \to k[u^{\pm 1}][t]/(t^n - u)$，导数 $nt^{n-1}$ 可逆，故平展。但 $n \ge 2$ 时函数域扩张 $k(t)/k(t^n)$ 次数为 $n$，不存在非空 Zariski 开集使其限制为同构：平展是“无穷小同构”而不是 Zariski 局部同构。
  (b) ${\mathbb{Z}}[\tfrac12] \to {\mathbb{Z}}[i][\tfrac12] = {\mathbb{Z}}[\tfrac12][T]/(T^2 + 1)$ 的导数 $2T$ 可逆，是标准平展的；在 $2$ 之上，$\Omega_{{\mathbb{Z}}[i]/{\mathbb{Z}}} = {\mathbb{Z}}[i]/(2i)$ 支撑在分歧素理想 $(1+i)$ 上。$\Omega$ 的支集正是卷六第 1.2 节中的分歧素理想（习题 12.3）。
  (c) 闭浸入 $\operatorname{Spec} k \to \operatorname{Spec} k[\varepsilon]/(\varepsilon^2)$ 非分歧但不平坦；特征 $p$ 中 $k[t] \to k[t]$，$t \mapsto t^p$ 平坦且在闭点上是双射，但 $\Omega = k[t]\,dt \ne 0$，不是非分歧的。二者都不平展。

### 12.2.2 曲线、除子与亏格

本节余下部分中，**曲线**（curve）指域 $k$ 上光滑、射影、几何整的一维概形 $C$。每个闭点 $P$ 的局部环是离散赋值环，赋值记为 $\operatorname{ord}_P$。除子群 $\operatorname{Div}(C)$ 是闭点生成的自由阿贝尔群，$\deg \sum n_P P = \sum n_P [\kappa(P):k]$。非零有理函数 $f$ 给出主除子 $\operatorname{div}(f) = \sum \operatorname{ord}_P(f) P$；非常值 $f$ 定义有限态射 $f\colon C \to {\mathbb{P}}^1$，其次数 $[k(C):k(f)]$ 等于极点除子 $(f)_\infty$ 的次数，也等于零点除子的次数，故 $\deg\operatorname{div}(f) = 0$（卷六第 1.2 节 $\sum e_i f_i = n$ 的几何形式）。$\operatorname{Pic}(C) = \operatorname{Div}(C)/\{\operatorname{div}(f)\}$ 与可逆层同构类群一致（第 11.3 节）。对除子 $D$ 令

$$
L(D) = H^0(C, {\mathcal{O}}_C(D)) = \{f \in k(C)^\times : \operatorname{div}(f) + D \ge 0\} \cup \{0\},
$$

$\ell(D) = \dim_k L(D)$，由定理 12.7 有限。基本事实：(i) 几何整的射影概形满足 $H^0(C, {\mathcal{O}}_C) = k$，故 $\ell(0) = 1$；(ii) 若 $\deg D < 0$ 则 $\ell(D) = 0$，因为非零 $f \in L(D)$ 给出次数为 $\deg D$ 的有效除子 $\operatorname{div}(f) + D$；(iii) 若 $\deg D = 0$，则 $\ell(D) \le 1$，等号成立当且仅当 $D \sim 0$（此时 $\operatorname{div}(f) + D$ 是零次有效除子，只能为零）。$\Omega_{C/k}$ 是可逆层，非零有理微分 $\omega$ 的除子 $K = \operatorname{div}(\omega)$ 称为**典范除子**（canonical divisor），其线性等价类不依赖于 $\omega$，且 ${\mathcal{O}}_C(K) \cong \omega_C$。

#### 例 12.17（${\mathbb{P}}^1$ 与椭圆曲线的典范除子）

  在 ${\mathbb{P}}^1$ 上取坐标 $x$，$dx$ 在 ${\mathbb{A}}^1$ 上无零点与极点；在 $\infty$ 附近 $u = 1/x$，$dx = -u^{-2}\,du$，故 $\operatorname{div}(dx) = -2\infty$，$\Omega_{{\mathbb{P}}^1} \cong {\mathcal{O}}(-2)$，与命题 12.8 中 $\omega = {\mathcal{O}}(-n-1)$ 一致。对 $\operatorname{char} k \ne 2, 3$ 的 $E\colon y^2 = x^3 + ax + b$（$4a^3 + 27b^2 \ne 0$），$\omega = dx/(2y) = dy/(3x^2 + a)$ 在仿射部分处处正则且非零；在无穷远点 $x, y$ 分别有 $2$、$3$ 阶极点，$x/y$ 为单值化参数，同样验证 $\omega$ 无零点与极点。于是 $K_E = 0$，$g = \ell(K) = 1$。

### 12.2.3 Riemann–Roch 定理

> [!IMPORTANT] 定理 12.18（Riemann–Roch 定理）
> 设 $C$ 为域 $k$ 上亏格 $g$ 的曲线，$K$ 为典范除子。对一切除子 $D$，
>
> $$
> \ell(D) - \ell(K - D) = \deg D + 1 - g.
> $$

**证明.** 先证 $\chi(C, {\mathcal{O}}_C(D)) = \deg D + 1 - g$。$D = 0$ 时 $\chi({\mathcal{O}}_C) = h^0 - h^1 = 1 - g$。对闭点 $P$，把 $0 \to {\mathcal{O}}_C(-P) \to {\mathcal{O}}_C \to \kappa(P) \to 0$ 与可逆层 ${\mathcal{O}}_C(D)$ 作张量积，得正合列
  
$$
0 \to {\mathcal{O}}_C(D - P) \to {\mathcal{O}}_C(D) \to {\mathcal{O}}_C(D)|_P \to 0,
$$

  其中 ${\mathcal{O}}_C(D)|_P$ 是支撑在 $P$ 上、茎为一维 $\kappa(P)$-向量空间的摩天大楼层，$h^0 = \deg P$，$h^1 = 0$。由 $\chi$ 的可加性，$\chi({\mathcal{O}}_C(D)) = \chi({\mathcal{O}}_C(D - P)) + \deg P$。对 $\sum_P |n_P|$ 归纳（向上或向下各用一次此式）即得。再由 Serre 对偶 (12.1)，$h^1({\mathcal{O}}_C(D)) = h^0(\omega_C \otimes {\mathcal{O}}_C(-D)) = \ell(K - D)$。 $\blacksquare$

> [!IMPORTANT] 推论 12.19（Riemann–Roch 的推论）
> 设 $C$ 为亏格 $g$ 的曲线。
>
> 1. $\ell(K) = g$，$\deg K = 2g - 2$。
> 2. 若 $\deg D > 2g - 2$，则 $\ell(D) = \deg D + 1 - g$。
> 3. 若 $g = 0$ 且 $C(k) \ne \varnothing$，则 $C \cong {\mathbb{P}}^1_k$。
> 4. 若 $g = 1$ 且 $O \in C(k)$，则 $C$ 同构于 Weierstrass 三次曲线 $y^2 + a_1xy + a_3y = x^3 + a_2x^2 + a_4x + a_6$，且 $P \mapsto [P - O]$ 是双射 $C(k) \to \operatorname{Pic}^0(C)$。

**证明.** (1) 取 $D = 0$ 得 $1 - \ell(K) = 1 - g$；取 $D = K$ 得 $g - 1 = \deg K + 1 - g$。(2) $\deg(K - D) < 0$，故 $\ell(K - D) = 0$。(3) 取 $P \in C(k)$，由 (2) $\ell(P) = 2$，存在非常值 $f \in L(P)$，其极点除子恰为 $P$，故 $f\colon C \to {\mathbb{P}}^1$ 的次数为 $1$，$k(C) = k(f)$，从而 $C \cong {\mathbb{P}}^1_k$（光滑射影曲线由函数域决定）。(4) 由 (2)，$n \ge 1$ 时 $\ell(nO) = n$。$\ell(2O) > \ell(O) = 1$ 给出在 $O$ 处恰有二阶极点的 $x$，同理有恰为三阶极点的 $y$。$L(6O)$ 是 $6$ 维的，含 $1, x, y, x^2, xy, x^3, y^2$ 七个函数，极点阶为 $0, 2, 3, 4, 5, 6, 6$，故有非平凡线性关系；阶数互异的函数不能相消，所以 $y^2$ 与 $x^3$ 的系数均非零。把关系写成 $Ay^2 + \cdots = Bx^3 + \cdots$（$AB \ne 0$），将 $x, y$ 分别换成 $ABx$、$AB^2y$ 并除以 $A^3B^4$，得 Weierstrass 方程。双射：若 $P \ne Q$ 而 $P - O \sim Q - O$，则存在 $f$ 使 $\operatorname{div}(f) = P - Q$，$f$ 是次数 $1$ 的映射，迫使 $C \cong {\mathbb{P}}^1$，与 $g = 1$ 矛盾，故单射；对 $D \in \operatorname{Div}^0$，$\ell(D + O) = 1$，非零 $f \in L(D + O)$ 给出一次有效除子 $\operatorname{div}(f) + D + O = P$，$P$ 是有理点且 $[P - O] = [D]$，故满射。 $\blacksquare$

(4) 中 $(x : y : 1)$ 把 $C$ 映到 Weierstrass 三次曲线 $W \subseteq {\mathbb{P}}^2$；由 $[k(C):k(x)] = 2$、$[k(C):k(y)] = 3$ 知 $k(C) = k(x, y)$，映射是双有理的，再由 $\deg 3O = 3 \ge 2g + 1$ 时 $L(3O)$ 给出闭嵌入（证明要点：$\ell(3O - P - Q) = \ell(3O) - 2$ 在基变换到代数闭包后对任意两个几何点 $P,Q$（允许重合）成立，于是线性系分离点与切向量）得 $C \cong W$。经由 $C(k) \cong \operatorname{Pic}^0(C)$ 搬运过来的群结构就是卷六第 3 章的弦切法群律，其结合律由此自动成立。

#### 例 12.20（代数几何码）

  设 $C$ 为 ${\mathbb{F}}_q$ 上亏格 $g$ 的曲线，$P_1, \dots, P_n \in C({\mathbb{F}}_q)$ 互异，除子 $G$ 的支集不含 $P_i$，且满足 $\deg G < n$ 与 $L(G) \ne 0$。赋值映射 $\mathrm{ev}\colon L(G) \to {\mathbb{F}}_q^n$，$f \mapsto (f(P_1), \dots, f(P_n))$ 的像是一个非零线性码，称为**代数几何码**（algebraic-geometric code）。若非零 $f \in L(G)$ 在 $S \subseteq \{P_i\}$ 处为零，则 $f \in L(G - \sum_{P \in S} P)$，故 $|S| \le \deg G$。于是 $\mathrm{ev}$ 单射，码的维数 $\dim = \ell(G) \ge \deg G + 1 - g$（当 $\deg G > 2g - 2$ 时取等号），且最小距离满足 $d \ge n - \deg G$，从而 $\dim + d \ge n + 1 - g$。这一下界与 Singleton 界 $\dim + d \le n + 1$ 相差 $g$。取 $C={\mathbb{P}}^1$、$G=(k-1)[\infty]$、$1\le k\le n$，并在仿射直线上选取互异的 $P_i$，则 $L(G)$ 由次数小于 $k$ 的多项式组成，求值后恰得卷九第 17 章的 Reed–Solomon 码。

### 12.2.4 Riemann–Hurwitz 公式与平面曲线的亏格

设 $k$ 代数闭，$f\colon X \to Y$ 为曲线之间的非常值态射，次数 $n = [k(X):k(Y)]$，并设 $k(X)/k(Y)$ 可分。对 $P \in X$，$Q = f(P)$，取单值化参数 $t_P, t_Q$，记 $f^*t_Q = u\, t_P^{e_P}$（$u$ 为单位），$e_P$ 称为**分歧指数**（ramification index）。基本等式 $\sum_{P \mapsto Q} e_P = n$（剩余域都是 $k$）。令 $\delta_P = \operatorname{ord}_P\bigl(d(f^*t_Q)/dt_P\bigr)$。由 $d(u t_P^{e}) = (e u + t_P \tfrac{du}{dt_P}) t_P^{e-1} dt_P$ 知 $\delta_P \ge e_P - 1$，且当 $\operatorname{char} k \nmid e_P$（**驯分歧**，tame ramification）时取等号；$\operatorname{char} k \mid e_P$ 时 $\delta_P \ge e_P$（**野分歧**，wild ramification）。可分性保证只有有限个 $P$ 使 $\delta_P > 0$，记**分歧除子**（ramification divisor）$R = \sum_P \delta_P P$。

> [!IMPORTANT] 定理 12.21（Riemann–Hurwitz 公式）
> 在上述假设下，$2g_X - 2 = n(2g_Y - 2) + \deg R$。若全部分歧驯顺，则 $\deg R = \sum_P (e_P - 1)$。

**证明.** 取 $Y$ 上非零有理微分 $\omega$。可分性给出 $\Omega_{k(X)/k(Y)} = 0$，故 $f^*\colon \Omega_{k(Y)/k} \otimes k(X) \to \Omega_{k(X)/k}$ 是一维空间之间的满射，因而 $f^*\omega \ne 0$。在 $Q$ 附近写 $\omega = h\, dt_Q$，则 $f^*\omega = (h \circ f)\, \tfrac{d(f^*t_Q)}{dt_P}\, dt_P$，故 $\operatorname{ord}_P(f^*\omega) = e_P \operatorname{ord}_Q(\omega) + \delta_P$。对 $P$ 求和并用基本等式，
  
$$
\deg\operatorname{div}(f^*\omega) = \sum_{Q} \operatorname{ord}_Q(\omega) \sum_{P \mapsto Q} e_P + \deg R = n \deg\operatorname{div}(\omega) + \deg R .
$$

  由推论 12.19(1)，两边的典范除子次数分别为 $2g_X - 2$ 与 $2g_Y - 2$。 $\blacksquare$

#### 例 12.22（超椭圆曲线与 Fermat 曲线的亏格）

  (a) 设 $\operatorname{char} k \ne 2$，$h \in k[x]$ 无重根且 $\deg h = d \ge 1$。曲线 $y^2 = h(x)$ 的光滑射影模型 $C$ 由仿射片 $y^2 = h(x)$ 与 $z^2 = u^{2e} h(1/u)$（$u = 1/x$，$z = yu^{e}$，$e = \lceil d/2 \rceil$）粘合而成。$x\colon C \to {\mathbb{P}}^1$ 为二次可分覆盖，在 $h$ 的 $d$ 个根上分歧（$e_P = 2$，驯顺）；在 $\infty$ 处，$u^{2e}h(1/u)$ 在 $u = 0$ 有单根当且仅当 $d$ 为奇数。分支点数 $B = d + (d \bmod 2) = 2e$，Riemann–Hurwitz 给出 $2g - 2 = 2 \cdot (-2) + 2e$，即 $g = \lceil d/2\rceil - 1$。所以 $d = 2g + 1$ 或 $2g + 2$ 给出亏格 $g$：$d = 3, 4$ 为椭圆曲线，$d = 5, 6$ 为亏格 $2$。
  (b) 设 $\operatorname{char} k \nmid d$，Fermat 曲线 $x^d + y^d = z^d$ 在 ${\mathbb{P}}^2$ 中光滑。投影 $(x:y:z) \mapsto (x:z)$ 在其上处处有定义（$(0:1:0)$ 不在曲线上），次数为 $d$；纤维只在 $a^d = 1$ 的 $d$ 个点 $(a:1)$ 上退化为单点（$y = 0$），每点 $e = d$。于是 $2g - 2 = -2d + d(d-1)$，$g = (d-1)(d-2)/2$。

> [!IMPORTANT] 命题 12.23（平面曲线的亏格）
> 设 $C \subseteq {\mathbb{P}}^2_k$ 为 $d$ 次平面曲线（$d \ge 1$），则 $h^0(C, {\mathcal{O}}_C) = 1$，$h^1(C, {\mathcal{O}}_C) = (d-1)(d-2)/2$。特别地，光滑平面曲线的亏格为 $(d-1)(d-2)/2$，且 $\omega_C \cong {\mathcal{O}}_C(d-3)$。

**证明.** 由正合列 $0 \to {\mathcal{O}}_{{\mathbb{P}}^2}(-d) \to {\mathcal{O}}_{{\mathbb{P}}^2} \to {\mathcal{O}}_C \to 0$ 与定理 12.6：$H^0({\mathcal{O}}(-d)) = H^1({\mathcal{O}}(-d)) = 0$ 给出 $H^0({\mathcal{O}}_C) \cong H^0({\mathcal{O}}_{{\mathbb{P}}^2}) = k$；$H^1({\mathcal{O}}_{{\mathbb{P}}^2}) = H^2({\mathcal{O}}_{{\mathbb{P}}^2}) = 0$ 给出 $H^1({\mathcal{O}}_C) \cong H^2({\mathcal{O}}_{{\mathbb{P}}^2}(-d))$，其维数为 $\binom{d-1}{2}$。$\omega_C$ 的表达式是伴随公式的特例，其次数 $d(d-3) = 2g - 2$ 与之相符。 $\blacksquare$

> [!WARNING] 平展不是局部同构；不可分与野分歧
> (1) 例 12.16(a) 中平展映射 $t \mapsto t^n$ 在任何非空 Zariski 开集上都不是同构，所以平展态射的“局部”必须理解为平展拓扑意义下的局部（第 12.3 节）。(2) Riemann–Hurwitz 公式要求 $k(X)/k(Y)$ 可分：特征 $p$ 中 Frobenius ${\mathbb{P}}^1 \to {\mathbb{P}}^1$ 次数为 $p$，$f^*\omega = 0$，公式失效。(3) 特征 $p$ 中，$y \mapsto y^p - y$ 定义 ${\mathbb{P}}^1 \to {\mathbb{P}}^1$，次数 $p$，在 ${\mathbb{A}}^1$ 上平展（导数为 $-1$），只在 $\infty$ 处完全分歧。Riemann–Hurwitz 给出 $-2 = -2p + \delta_\infty$，即 $\delta_\infty = 2p - 2 > e_\infty - 1 = p - 1$：这是野分歧。因此特征 $p$ 中 ${\mathbb{A}}^1$ 有非平凡的连通有限平展覆盖（Artin–Schreier 覆盖）。特征 $0$ 中则不存在：${\mathbb{A}}^1$ 的连通有限平展覆盖延拓为 $f\colon X \to {\mathbb{P}}^1$，只在 $\infty$ 上驯分歧，Riemann–Hurwitz 给出 $2g_X - 2 = -n - \#f^{-1}(\infty)$，迫使 $n = 1$。野分歧的程度由 $\delta_P - (e_P - 1) > 0$ 度量。

### 12.2.5 相交理论、Chow 环与 Grothendieck–Riemann–Roch

曲线上的 Riemann–Roch 定理（定理 12.18）与平面曲线的 Bézout 定理（定理 11.19）在高维统一为代数循环的相交理论。设 $X$ 为域 $k$ 上 $n$ 维光滑拟射影簇。

> [!NOTE] 定义 12.24（Chow 群与 Chow 环）
> $X$ 上余维数为 $p$ 的不可约闭子簇生成的自由阿贝尔群记作 $Z^p(X)$，其元素称为**代数循环**（algebraic cycle）。对每个余维数为 $p - 1$ 的不可约闭子簇 $W$ 及有理函数 $f \in K(W)^\times$，其主除子 $\operatorname{div}(f) \in Z^p(X)$ 生成子群 $\mathrm{Rat}^p(X)$；商群 $A^p(X) \coloneqq Z^p(X)/\mathrm{Rat}^p(X)$ 称为第 $p$ 个 **Chow 群**（Chow group）。在光滑簇 $X$ 上，横向相交（一般情形经形变到法锥构造）在 $A^*(X) \coloneqq \bigoplus_{p=0}^n A^p(X)$ 上诱导交换分次环结构，称为 **Chow 环**（Chow ring）。

按定义，$A^0(X) = {\mathbb{Z}}[X]$，$A^1(X) = \operatorname{Cl}(X) = \operatorname{Pic}(X)$；真态射 $f \colon X \to Y$ 诱导按维数守恒的前推 $f_* \colon A_d(X) \to A_d(Y)$，光滑簇间任意态射诱导分次环拉回 $f^* \colon A^*(Y) \to A^*(X)$。射影空间的 Chow 环为 $A^*({\mathbb{P}}^n_k) \cong {\mathbb{Z}}[H]/(H^{n+1})$（$H$ 为超平面类），平面 Bézout 定理恰为 $(dH) \cdot (eH) = de H^2 \in A^2({\mathbb{P}}^2_k)$。若 $X$ 真，前推至单点给出次数映射 $\int_X \colon A^n(X) \to {\mathbb{Z}}$。

> [!IMPORTANT] 命题 12.25（向量丛的 Chern 类与分裂原理）
> 对光滑拟射影簇 $X$ 上任意秩 $r$ 向量丛（局部自由层）$E$，存在唯一的 **Chern 类**（Chern classes）$c_i(E) \in A^i(X)$（$0 \le i \le r$，$c_0(E) = 1$；总 Chern 类记作 $c(E) = \sum_{i=0}^r c_i(E)$），由下列公理唯一确定：
>
> 1. 对线丛 $L = {\mathcal{O}}_X(D)$，$c_1(L) = [D] \in A^1(X)$；
> 2. （自然性）对任意态射 $f \colon X' \to X$ 有 $f^* c(E) = c(f^* E)$；
> 3. （Whitney 乘积公式）对向量丛短正合列 $0 \to E' \to E \to E'' \to 0$ 有 $c(E) = c(E') c(E'')$。
>
>   借助射影丛 $\pi \colon {\mathbb{P}}(E) \to X$ 的单射拉回 $\pi^* \colon A^*(X) \hookrightarrow A^*({\mathbb{P}}(E))$，任何涉及 Chern 类的恒等式均可假定 $E$ 具有一维商滤链（**分裂原理**，splitting principle），从而形式地写 $c(E) = \prod_{j=1}^r (1 + \alpha_j)$（$\alpha_j$ 称为 Chern 根）。

利用 Chern 根，在 $A^*(X)_{\mathbb{Q}} \coloneqq A^*(X) \otimes_{\mathbb{Z}} {\mathbb{Q}}$ 中定义**Chern 特征标**（Chern character）与 **Todd 类**（Todd class）：

$$
\begin{aligned}
    \operatorname{ch}(E) &\coloneqq \sum_{j=1}^r e^{\alpha_j} = r + c_1 + \tfrac12(c_1^2 - 2c_2) + \cdots, \\
    \operatorname{td}(E) &\coloneqq \prod_{j=1}^r \frac{\alpha_j}{1 - e^{-\alpha_j}} = 1 + \tfrac12 c_1 + \tfrac{1}{12}(c_1^2 + c_2) + \cdots.
  \end{aligned}
$$

Chern 特征标满足 $\operatorname{ch}(E \oplus F) = \operatorname{ch}(E) + \operatorname{ch}(F)$ 与 $\operatorname{ch}(E \otimes F) = \operatorname{ch}(E)\operatorname{ch}(F)$，因而诱导从凝聚层 Grothendieck 群 $K_0(X)$ 到 $A^*(X)_{\mathbb{Q}}$ 的环同态（光滑簇上每个凝聚层有有限长局部自由分解，故 $K_0(X)$ 由向量丛生成）。

> [!IMPORTANT] 定理 12.26（Grothendieck–Riemann–Roch 定理）
> 设 $f \colon X \to Y$ 为域 $k$ 上光滑拟射影簇之间的真态射，定义前推 $f_! \colon K_0(X) \to K_0(Y)$ 为 $f_![\mathcal{F}] \coloneqq \sum_{i \ge 0}(-1)^i [R^i f_*\mathcal{F}]$。则对一切 $\alpha \in K_0(X)$，在 $A^*(Y)_{\mathbb{Q}}$ 中成立
>
> $$
> \operatorname{ch}(f_!\alpha) \cdot \operatorname{td}(T_Y) = f_*\bigl(\operatorname{ch}(\alpha) \cdot \operatorname{td}(T_X)\bigr),
> $$
>
>   其中 $T_X \coloneqq \Omega_{X/k}^\vee$ 为切丛。

证明从略（将 $f$ 分解为闭浸入 $X \hookrightarrow Y \times {\mathbb{P}}^N$ 与投影 $Y \times {\mathbb{P}}^N \to Y$ 分别验证）。取 $Y = \operatorname{Spec} k$ 即得**Hirzebruch–Riemann–Roch 定理**：对光滑射影簇 $X$ 上向量丛 $E$，

$$
\chi(X, E) = \int_X \operatorname{ch}(E) \cdot \operatorname{td}(T_X).
$$

当 $X = C$ 为亏格 $g$ 的光滑曲线、$E = {\mathcal{O}}_C(D)$ 时，$\operatorname{ch}(E) = 1 + D$，$\operatorname{td}(T_C) = 1 + \frac12 c_1(T_C) = 1 - \frac12 K_C$，积分恰得 $\chi(C, {\mathcal{O}}_C(D)) = \deg D - \frac12(2g - 2) = \deg D + 1 - g$，精确复现定理 12.18（复流形情形与卷五第 16、19 章的示性类及 Atiyah–Singer 指标定理相呼应）。

## 12.3 平展上同调与 Weil 猜想

### 12.3.1 Grothendieck 拓扑与平展景

> [!NOTE] 定义 12.27（景与层）
> **Grothendieck 拓扑**（Grothendieck topology）由范畴 $\mathcal C$ 与每个对象 $U$ 的一族“覆盖” $\{U_i \to U\}_{i \in I}$ 组成，满足：(a) 若 $\{U_i \to U\}$ 为覆盖、$V \to U$ 为态射，则纤维积 $U_i \times_U V$ 存在且 $\{U_i \times_U V \to V\}$ 为覆盖；(b) 覆盖的覆盖的复合仍为覆盖；(c) 同构 $\{V \xrightarrow{\sim} U\}$ 是覆盖。配有 Grothendieck 拓扑的范畴称为**景**（site）。预层 $F\colon \mathcal C^{\mathrm{op}} \to {\mathbf{Set}}$ 称为**层**，若对每个覆盖，
>
> $$
> F(U) \to \prod_i F(U_i) \rightrightarrows \prod_{i,j} F(U_i \times_U U_j)
> $$
>
>   是等化子。景上的层范畴称为 **topos**（卷一第 11 章）。概形 $X$ 的**平展景**（étale site）$X_{\text{ét}}$ 以平展态射 $U \to X$ 为对象、$X$-态射为态射，覆盖为联合满射的平展态射族。

拓扑空间的开集范畴（覆盖为通常开覆盖，纤维积为交）给出 Zariski 景 $X_{\mathrm{Zar}}$。对射有限群 $G$，以有限离散连续 $G$-集为对象、满射族为覆盖，得到景 $T_G$。检验平展层只需对 Zariski 覆盖与单个满射平展态射 $\operatorname{Spec} B \to \operatorname{Spec} A$ 验证层条件（由覆盖的拟紧性化归）。后者依赖下面的下降引理。

> [!IMPORTANT] 引理 12.28（忠实平坦下降）
> 若 $A \to B$ 忠实平坦，则 $0 \to A \to B \xrightarrow{\,b \mapsto 1\otimes b - b \otimes 1\,} B \otimes_A B$ 正合。

**证明.** 若 $A \to B$ 有环同态截面 $s$（$s \circ \varphi = \mathrm{id}_A$），令 $\kappa(b \otimes b') = b\, \varphi s(b')$，则 $\kappa(1 \otimes b - b \otimes 1) = \varphi s(b) - b$；故 $1 \otimes b = b \otimes 1$ 蕴含 $b = \varphi(s(b)) \in \varphi(A)$，且 $\varphi$ 单射。一般情形，忠实平坦性使正合性可在作 $- \otimes_A B$ 之后检验，而所得序列是 $B \to B \otimes_A B$ 的同类序列，后者有截面 $b \otimes b' \mapsto bb'$。 $\blacksquare$

由此，对仿射 $X$-概形 $Z$，$U \mapsto \operatorname{Hom}_X(U, Z)$ 是 $X_{\text{ét}}$ 上的层（一般的 $Z$ 由 Zariski 粘合得到）。于是 ${\mathbb{G}_a}(U) = \Gamma(U, {\mathcal{O}}_U)$、${\mathbb{G}_m}(U) = \Gamma(U, {\mathcal{O}}_U)^\times$、$\mu_n(U) = \{a : a^n = 1\}$、$\mathrm{GL}_n(U) = \mathrm{GL}_n(\Gamma(U, {\mathcal{O}}_U))$ 以及常值层 ${\mathbb{Z}}/n$ 都是平展层。

> [!IMPORTANT] 命题 12.29（Kummer 正合列）
> 若 $n$ 在 $\Gamma(X, {\mathcal{O}}_X)$ 中可逆，则 $0 \to \mu_n \to {\mathbb{G}_m} \xrightarrow{\,a \mapsto a^n\,} {\mathbb{G}_m} \to 0$ 是 $X_{\text{ét}}$ 上的正合列。

**证明.** 只需证满射局部成立。设 $U = \operatorname{Spec} A$，$a \in A^\times$。$A \to A' = A[T]/(T^n - a)$ 是秩 $n$ 自由的，从而忠实平坦；$T$ 在 $A'$ 中可逆（$T^n = a$），故导数 $nT^{n-1}$ 可逆，$\operatorname{Spec} A' \to U$ 是满射平展覆盖，而 $a = T^n$ 在 $A'$ 中成为 $n$ 次幂。在 Zariski 拓扑中这一论证不成立：$n \ge 2$ 时 ${\mathbb{G}_m} \xrightarrow{n} {\mathbb{G}_m}$ 作为 $\operatorname{Spec} {\mathbb{Q}}$ 上的 Zariski 层不是满射，因为 $\operatorname{Spec}{\mathbb{Q}}$ 只有平凡的 Zariski 覆盖，而 ${\mathbb{Q}}^\times \to {\mathbb{Q}}^\times$，$a \mapsto a^n$ 不满。 $\blacksquare$

> [!IMPORTANT] 定理 12.30（域的平展景与 Galois 集合）
> 设 $k$ 为域，$k^s$ 为可分闭包，$G = \operatorname{Gal}(k^s/k)$。
>
> 1. 平展 $k$-代数恰为有限个有限可分扩张的乘积，且 $A \mapsto \operatorname{Hom}_k(A, k^s)$ 是平展 $k$-代数范畴到有限连续 $G$-集范畴的反等价。
> 2. 层 $F \mapsto M_F = \varinjlim_{k'} F(\operatorname{Spec} k')$（$k'$ 过 $k^s$ 中有限 Galois 子扩张）给出 $(\operatorname{Spec} k)_{\text{ét}}$ 上阿贝尔群层范畴与离散 $G$-模范畴之间的等价，且 $\Gamma(\operatorname{Spec} k, F) = M_F^G$。

**证明要点.** (1) 平展 $k$-代数 $A$ 的 $\Omega_{A/k} = 0$ 且有限型，维数为零，故为 Artin 环，是局部 Artin 环之积；非分歧条件迫使每个因子是可分扩域。反等价是 Galois 基本定理（第 7.2 节）及其射有限形式（第 8.3 节）的重述：开子群 $H \le G$（必为有限指数）对应不动域 $(k^s)^H$。(2) 对 Galois 覆盖 $\operatorname{Spec} K \to \operatorname{Spec} k'$，$K \otimes_{k'} K \cong \prod_{\operatorname{Gal}(K/k')} K$，层条件化为 $F(k') = F(K)^{\operatorname{Gal}(K/k')}$；由此 $M_F$ 是离散 $G$-模，逆函子为 $M \mapsto (A \mapsto \operatorname{Hom}_G(\operatorname{Hom}_k(A, k^s), M))$。 $\blacksquare$

### 12.3.2 平展上同调、Galois 上同调与 $\ell$-进上同调

$X_{\text{ét}}$ 上阿贝尔群层范畴是有足够多内射对象的阿贝尔范畴，定义平展上同调 $H^i_{\text{ét}}(X, F) = R^i\Gamma(X, F)$。它有长正合列，对态射逆变。

> [!IMPORTANT] 定理 12.31（$\operatorname{Spec} k$ 的平展上同调即 Galois 上同调）
> 在定理 12.30 的记号下，$H^i_{\text{ét}}(\operatorname{Spec} k, F) \cong H^i(G, M_F)$，右边是射有限群的连续上同调 $\varinjlim_{k'} H^i(\operatorname{Gal}(k'/k), M_F^{\operatorname{Gal}(k^s/k')})$。

**证明.** 阿贝尔范畴之间的等价保持内射对象与正合性，并把 $\Gamma(\operatorname{Spec} k, -)$ 对应到 $M \mapsto M^G$。两侧都是对应左正合函子的右导出函子，故同构。离散 $G$-模的上同调等于有限商群上同调的余极限，是第 6.1 节群上同调的射有限版本。 $\blacksquare$

由此得到试水宇宙中的一批具体结论。设 $\operatorname{char} k \nmid n$。Kummer 正合列的长正合列与 Hilbert 定理 90（$H^1(k, {\mathbb{G}_m}) = 0$，第 8.2 节）给出 $H^1(k, \mu_n) \cong k^\times/k^{\times n}$，以及 $H^2(k, \mu_n) \cong \operatorname{Br}(k)[n]$（用到 $H^2(k, {\mathbb{G}_m}) \cong \operatorname{Br}(k)$；Brauer 群见第 4.2 节）。取 $k = {\mathbb{Q}}$、$n = 2$：$H^1({\mathbb{Q}}, {\mathbb{Z}}/2) = \operatorname{Hom}_{\mathrm{cont}}(G_{\mathbb{Q}}, {\mathbb{Z}}/2) \cong {\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$，非零元恰对应二次域 ${\mathbb{Q}}(\sqrt d)$。取 $k = {\mathbb{F}}_q$：$G \cong \widehat{\mathbb{Z}}$ 由 Frobenius $\varphi$ 拓扑生成，对有限 $G$-模 $M$ 有 $H^1({\mathbb{F}}_q, M) = M/(\varphi - 1)M$ 与 $H^i({\mathbb{F}}_q, M) = 0$（$i \ge 2$）。非交换系数时 $H^1$ 是带基点集合：$H^1(k, \mathrm{GL}_n)$ 平凡（Hilbert 90 的一般形式），$H^1(k, \mathrm{PGL}_n)$ 与 $n^2$ 维中心单 $k$-代数的同构类一一对应（Skolem–Noether 定理给出 $\operatorname{Aut}(M_n) = \mathrm{PGL}_n$）。对一般概形，Hilbert 90 推广为 $H^1_{\text{ét}}(X, {\mathbb{G}_m}) \cong \operatorname{Pic}(X)$；对 $X = \operatorname{Spec}{\mathcal{O}}_K$ 即 $\operatorname{Cl}(K)$。

> [!IMPORTANT] 定理 12.32（曲线的平展上同调）
> 设 $k$ 代数闭，$X$ 为 $k$ 上亏格 $g$ 的连通光滑射影曲线，$\operatorname{char} k \nmid n$。则 $H^0_{\text{ét}}(X, \mu_n) = \mu_n(k)$，$H^1_{\text{ét}}(X, \mu_n) \cong \operatorname{Pic}^0(X)[n] \cong ({\mathbb{Z}}/n)^{2g}$，$H^2_{\text{ét}}(X, \mu_n) \cong {\mathbb{Z}}/n$，$i > 2$ 时为零。

**证明要点.** Kummer 列给出 $\operatorname{Pic}(X) \xrightarrow{n} \operatorname{Pic}(X) \to H^2(X, \mu_n) \to H^2(X, {\mathbb{G}_m})$ 等。关键输入：$H^0(X, {\mathbb{G}_m}) = k^\times$ 是 $n$-可除的；$H^1(X, {\mathbb{G}_m}) = \operatorname{Pic}(X)$，其中 $\operatorname{Pic}^0(X)$ 是 $g$ 维 Abel 簇（Jacobi 簇）的 $k$-点，$n$-可除且 $n$-挠为 $({\mathbb{Z}}/n)^{2g}$；$i \ge 2$ 时 $H^i(X, {\mathbb{G}_m}) = 0$（Tsen 定理：代数闭域上一元函数域的 Brauer 群为零）。由 $\operatorname{Pic}/\operatorname{Pic}^0 \cong {\mathbb{Z}}$ 得 $H^2 \cong {\mathbb{Z}}/n$。 $\blacksquare$

> [!NOTE] 定义 12.33（$\ell$-进上同调）
> 设 $X$ 为可分闭域 $k$ 上有限型分离概形，$\ell \ne \operatorname{char} k$ 为素数。定义 $H^i(X, {\mathbb{Z}}_\ell) = \varprojlim_n H^i_{\text{ét}}(X, {\mathbb{Z}}/\ell^n)$，$H^i(X, {\mathbb{Q}}_\ell) = H^i(X, {\mathbb{Z}}_\ell) \otimes_{{\mathbb{Z}}_\ell} {\mathbb{Q}}_\ell$。Tate 扭转 ${\mathbb{Q}}_\ell(1) = (\varprojlim_n \mu_{\ell^n}) \otimes {\mathbb{Q}}_\ell$。

对 $\dim X = d$ 的连通光滑射影 $X$，$H^i(X, {\mathbb{Q}}_\ell)$ 是有限维的，$i \notin [0, 2d]$ 时为零；有 Poincaré 对偶 $H^i \times H^{2d-i}(d) \to H^{2d}(d) \cong {\mathbb{Q}}_\ell$、Künneth 公式与循环类映射；若 $k = {\mathbb{C}}$，比较定理给出 $H^i_{\text{ét}}(X, {\mathbb{Z}}/n) \cong H^i(X({\mathbb{C}}), {\mathbb{Z}}/n)$，故 $\dim H^i(X, {\mathbb{Q}}_\ell)$ 等于经典 Betti 数 $b_i$（这些结论的证明从略，核心困难是真基变换定理与光滑基变换定理）。对曲线，由定理 12.32，$H^0, H^1, H^2$ 的维数为 $1, 2g, 1$。若 $X$ 由有限域 ${\mathbb{F}}_q$ 上的 $X_0$ 基变换而来，$\operatorname{Gal}(\bar{\mathbb{F}}_q/{\mathbb{F}}_q)$ 经第二个因子作用于 $X = X_0 \times_{{\mathbb{F}}_q} \bar{\mathbb{F}}_q$，从而连续地作用于 $H^i(X, {\mathbb{Q}}_\ell)$；对数域上的簇作同样的构造，就得到卷六第 3.3 节的 $\ell$-进 Galois 表示。对椭圆曲线 $E$，$H^1(E, {\mathbb{Q}}_\ell)$ 是 Tate 模 $V_\ell(E)$ 的对偶。

> [!WARNING] 为什么必须用平展拓扑与 $\ell$-进系数
> (1) 不可约拓扑空间上常值层是松弛的，故 $H^i_{\mathrm{Zar}}(X, {\mathbb{Z}}/n) = 0$（$i > 0$）：Zariski 上同调看不到亏格。(2) 系数不能取 ${\mathbb{Z}}$：对正规整概形 $X$，$H^1_{\text{ét}}(X, {\mathbb{Z}})$ 单射到泛点处的 $H^1(k(X), {\mathbb{Z}}) = \operatorname{Hom}_{\mathrm{cont}}(G_{k(X)}, {\mathbb{Z}})$，而射有限群到离散群 ${\mathbb{Z}}$ 的连续同态像为有限子群，只能为零，故 $H^1_{\text{ét}}(X, {\mathbb{Z}}) = 0$；复曲线却有 $H^1(X({\mathbb{C}}), {\mathbb{Z}}) \cong {\mathbb{Z}}^{2g}$。所以先取有限系数 ${\mathbb{Z}}/\ell^n$ 再取逆向极限。(3) 不能取 $\ell = p = \operatorname{char} k$：Artin–Schreier 列 $0 \to {\mathbb{Z}}/p \to {\mathbb{G}_a} \xrightarrow{a \mapsto a^p - a} {\mathbb{G}_a} \to 0$ 给出 $H^1_{\text{ét}}({\mathbb{A}}^1_{\bar{\mathbb{F}}_p}, {\mathbb{Z}}/p) \cong \bar{\mathbb{F}}_p[x]/\{f^p - f\}$，它作为 ${\mathbb{F}}_p$-向量空间是无限维的（$p \nmid i$ 的单项式 $x^i$ 的类线性无关），与 ${\mathbb{A}}^1$ 的 Betti 数 $b_1 = 0$ 不符（参见第 12.2 节的野分歧覆盖）。

### 12.3.3 zeta 函数与 Weil 猜想

> [!NOTE] 定义 12.34（zeta 函数）
> 设 $X_0$ 为 ${\mathbb{F}}_q$ 上有限型概形，$N_m = \#X_0({\mathbb{F}}_{q^m})$。定义 $Z(X_0, T) = \exp\bigl(\sum_{m \ge 1} N_m T^m/m\bigr) \in {\mathbb{Q}}[[T]]$。

> [!IMPORTANT] 命题 12.35（Euler 乘积）
> $Z(X_0, T) = \prod_{x} (1 - T^{\deg x})^{-1}$，乘积过 $X_0$ 的闭点，$\deg x = [\kappa(x):{\mathbb{F}}_q]$。特别地 $Z(X_0, T) \in 1 + T{\mathbb{Z}}[[T]]$。

**证明.** ${\mathbb{F}}_{q^m}$-点即态射 $\operatorname{Spec}{\mathbb{F}}_{q^m} \to X_0$；像为 $x$ 者对应 ${\mathbb{F}}_q$-嵌入 $\kappa(x) \hookrightarrow {\mathbb{F}}_{q^m}$，其个数在 $\deg x \mid m$ 时为 $\deg x$，否则为 $0$（第 7.3 节）。故 $N_m = \sum_{\deg x \mid m} \deg x$。另一方面 $\log(1 - T^{e})^{-1} = \sum_{j \ge 1} T^{je}/j$，其 $T^m/m$ 的系数在 $e \mid m$ 时为 $e$。对 $x$ 求和后取指数即得。 $\blacksquare$

例如 $N_m({\mathbb{A}}^n) = q^{mn}$ 给出 $Z({\mathbb{A}}^n, T) = (1 - q^nT)^{-1}$；$N_m({\mathbb{P}}^n) = 1 + q^m + \cdots + q^{nm}$ 给出 $Z({\mathbb{P}}^n, T) = \prod_{i=0}^n (1 - q^iT)^{-1}$。

> [!IMPORTANT] 定理 12.36（Weil 猜想）
> 设 $X_0$ 为 ${\mathbb{F}}_q$ 上 $d$ 维光滑射影几何不可约簇，$X = X_0 \times_{{\mathbb{F}}_q} \bar{\mathbb{F}}_q$。
>
> 1. （有理性）$Z(X_0, T) = \dfrac{P_1(T) P_3(T) \cdots P_{2d-1}(T)}{P_0(T) P_2(T) \cdots P_{2d}(T)}$，其中 $P_0 = 1 - T$，$P_{2d} = 1 - q^dT$，$P_r \in 1 + T{\mathbb{Z}}[T]$。
> 2. （函数方程）$Z(X_0, 1/(q^dT)) = \pm q^{dE/2} T^E Z(X_0, T)$，$E = \sum_r (-1)^r \deg P_r$ 为对角线的自交数。
> 3. （Riemann 假设）$P_r(T) = \prod_i (1 - \alpha_{r,i}T)$，每个 $\alpha_{r,i}$ 是代数整数，其一切复共轭的绝对值都等于 $q^{r/2}$。
> 4. （Betti 数）若 $X_0$ 是数域上光滑射影簇 $Y$ 的好约化，则 $\deg P_r = b_r(Y({\mathbb{C}}))$。

**证明要点.** 取 $P_r(T) = \det(1 - FT \mid H^r(X, {\mathbb{Q}}_\ell))$，$F$ 为 $q$ 次幂 Frobenius 自同态。$F^m$ 的不动点恰为 $X_0({\mathbb{F}}_{q^m})$，且因 $dF = 0$ 每个不动点重数为 $1$。Lefschetz 不动点公式（Poincaré 对偶与 Künneth 公式的形式推论）给出
  
$$
N_m = \sum_{r=0}^{2d} (-1)^r \operatorname{Tr}\bigl(F^m \mid H^r(X, {\mathbb{Q}}_\ell)\bigr).
$$

  线性代数引理：若 $\varphi$ 的特征多项式 $\det(1 - \varphi T) = \prod (1 - c_iT)$，则 $\operatorname{Tr}(\varphi^m) = \sum c_i^m$，从而 $\log \det(1 - \varphi T)^{-1} = \sum_m \operatorname{Tr}(\varphi^m) T^m/m$（三角化即见）。代入 $Z$ 的定义得 $Z = \prod_r P_r^{(-1)^{r+1}}$，系数先在 ${\mathbb{Q}}_\ell$ 中；由 Hankel 行列式判据，${\mathbb{Q}}[[T]]$ 中的幂级数若在 ${\mathbb{Q}}_\ell(T)$ 中则在 ${\mathbb{Q}}(T)$ 中。函数方程来自 Poincaré 对偶：$F^*$ 在 $H^r$ 与 $H^{2d-r}$ 上的特征值以 $\alpha \leftrightarrow q^d/\alpha$ 对应。(3) 是 Deligne 的定理，证明从略。 $\blacksquare$

以 $X_0 = {\mathbb{P}}^n_{{\mathbb{F}}_q}$ 检验上述陈述：$Z({\mathbb{P}}^n, T) = \prod_{i=0}^n (1 - q^iT)^{-1}$，即 $P_{2i} = 1 - q^iT$（$0 \le i \le n$），奇数次 $P_r = 1$；倒数根 $q^i$ 的绝对值为 $q^{2i/2}$，符合 Riemann 假设；$\deg P_r$ 依次为 $1, 0, 1, 0, \dots, 1$，正是 ${\mathbb{C}}{\mathbb{P}}^n$ 的 Betti 数；$E = n + 1$ 是 ${\mathbb{P}}^n$ 的 Euler 示性数。

对曲线，有理性与函数方程可以只用本章前两节的工具（Riemann–Roch 定理）证明，不需要平展上同调；Riemann 假设则需要另外的论证。

> [!IMPORTANT] 定理 12.37（曲线 zeta 函数的有理性）
> 设 $C$ 为 ${\mathbb{F}}_q$ 上亏格 $g$ 的曲线，且 $C$ 上存在次数为 $1$ 的除子（例如 $C({\mathbb{F}}_q) \ne \varnothing$）。则 $h = \#\operatorname{Pic}^0(C)$ 有限，且
>
> $$
> Z(C, T) = \frac{P(T)}{(1 - T)(1 - qT)}, \qquad P \in {\mathbb{Z}}[T],
> $$
>
>   $P(0) = 1$，$\deg P = 2g$，首项系数为 $q^g$，$P(1) = h$。

**证明.** 由 Euler 乘积，$Z(C, T) = \sum_{n \ge 0} A_n T^n$，$A_n$ 为 $n$ 次有效 ${\mathbb{F}}_q$-有理除子的个数，有限（次数有界的闭点只有有限个）。固定一次除子 $D_1$，$D \mapsto D + nD_1$ 给出 $\operatorname{Pic}^0 \cong \operatorname{Pic}^n$。$n \ge g$ 时由 Riemann–Roch，每个 $n$ 次类含有效除子，故 $\#\operatorname{Pic}^n \le A_n < \infty$，从而 $h$ 有限。一个类 $[D]$ 中的有效除子与 $(L(D)\setminus 0)/{\mathbb{F}}_q^\times$ 一一对应，个数为 $(q^{\ell(D)} - 1)/(q - 1)$。$n > 2g - 2$ 时 $\ell(D) = n + 1 - g$，于是
  
$$
\sum_{n \ge 2g-1} A_n T^n = \frac{h}{q-1}\Bigl(\frac{q^g T^{2g-1}}{1 - qT} - \frac{T^{2g-1}}{1 - T}\Bigr).
$$

  （$g = 0$ 时求和从 $n = 0$ 起，结论相同。）因此 $P(T) \coloneqq (1-T)(1-qT)Z(T) = (1-T)(1-qT)Q(T) + \frac{h}{q-1}T^{2g-1}\bigl(q^g(1-T) - (1-qT)\bigr)$，其中 $Q = \sum_{n \le 2g-2} A_nT^n$；这是次数 $\le 2g$ 的整系数多项式（$Z \in 1 + T{\mathbb{Z}}[[T]]$），$P(0) = 1$，代入 $T = 1$ 得 $P(1) = h$。设 $g \ge 1$（$g = 0$ 时 $P = 1$），$T^{2g}$ 的系数为 $qA_{2g-2} - hq(q^{g-1}-1)/(q-1)$。在次数 $2g - 2$ 中，$[D] \ne [K]$ 时 $K - D$ 为非主的零次除子，$\ell(D) = g - 1$；$[D] = [K]$ 时 $\ell = g$。故 $A_{2g-2} = \bigl((h-1)(q^{g-1}-1) + q^g - 1\bigr)/(q-1)$，代入得 $T^{2g}$ 的系数为 $q^g$。 $\blacksquare$

记 $P(T) = \prod_{i=1}^{2g}(1 - \alpha_iT)$，取对数得

$$
N_m = q^m + 1 - \sum_{i=1}^{2g} \alpha_i^m . \tag{12.2}
$$

Riemann–Roch 还给出函数方程 $P(T) = q^gT^{2g}P(1/(qT))$，即 $\alpha_i \mapsto q/\alpha_i$ 是 $\{\alpha_i\}$ 的置换（习题 12.5）。因此 $P(T) = 1 + a_1T + \cdots + a_{2g}T^{2g}$ 满足 $a_{2g-i} = q^{g-i}a_i$，只有 $a_1, \dots, a_g$ 未知，而它们由 $N_1, \dots, N_g$ 经 Newton 恒等式确定，所以前 $g$ 个点数决定一切 $N_m$。曲线的 Riemann 假设 $|\alpha_i| = \sqrt q$ 由 Weil 于 1948 年证明（证明从略：可用 Jacobi 簇上 Frobenius 与 Rosati 对合的正性，也有 Stepanov–Bombieri 的初等方法），它等价于对一切 $m$ 成立的 **Hasse–Weil 界**（Hasse–Weil bound）$|N_m - q^m - 1| \le 2g\, q^{m/2}$。$g = 1$ 时 $P(T) = 1 - aT + qT^2$，$a = q + 1 - N_1$，Riemann 假设即 Hasse 界 $|a| \le 2\sqrt q$，且 $P(1) = N_1 = \#E({\mathbb{F}}_q)$ 与推论 12.19(4) 一致（卷六第 3 章）。

> **注 12.38（亏格的多重身份）**：
  对曲线，下列整数全都等于 $2g$：$2h^1(C, {\mathcal{O}}_C)$；$2h^0(C, \Omega_C)$；$\dim H^1(C, {\mathbb{Q}}_\ell)$；$\deg P(T)$；当 $C$ 来自复曲线时 $b_1(C({\mathbb{C}}))$。最后一条与 Hodge 分解 $H^1(C({\mathbb{C}}), {\mathbb{C}}) = H^{1,0} \oplus H^{0,1}$、$h^{1,0} = h^{0,1} = g$ 相符（卷五第 18.2 节）。

### 12.3.4 六函子形式与 Verdier 对偶

Poincaré 对偶、真基变换与 Lefschetz 迹公式的统一范畴框架是 **Grothendieck 六函子形式**（six-functor formalism）。对可分闭域 $k$ 上有限型分离概形 $X$（$\ell \neq \operatorname{char} k$），以 $D^b_c(X, {\mathbb{Q}}_\ell)$ 记可构造 $\ell$-进层的有界导出范畴（导出范畴与三角范畴见卷一第 17 章）。对有限型分离态射 $f \colon X \to Y$，有六种基本导出运算：

- 内部运算：导出张量积 $\otimes^{\mathbb{L}}$ 与导出内 Hom 函子 $R\mathcal{H}\!\mathit{om}$，满足伴随 $-\otimes^{\mathbb{L}} \mathcal{F} \dashv R\mathcal{H}\!\mathit{om}(\mathcal{F}, -)$；
- 普通拉回与前推：$f^* \colon D^b_c(Y, {\mathbb{Q}}_\ell) \to D^b_c(X, {\mathbb{Q}}_\ell)$ 与右导出前推 $Rf_* \colon D^b_c(X, {\mathbb{Q}}_\ell) \to D^b_c(Y, {\mathbb{Q}}_\ell)$，满足 $f^* \dashv Rf_*$；
- **紧支前推**（pushforward with compact supports）$Rf_!$ 与**例外拉回**（exceptional pullback）$f^!$：取 Nagata 紧化 $f = \bar f \circ j$（$j \colon X \hookrightarrow \overline X$ 为开浸入，$\bar f \colon \overline X \to Y$ 为真态射），令 $Rf_! \coloneqq R\bar f_* \circ j_!$（$j_!$ 为零延拓，结果与紧化无关）。取 $a \colon X \to \operatorname{Spec} k$ 时，$H^i_c(X, \mathcal{F}) \coloneqq H^i(Ra_!\mathcal{F})$ 即紧支平展上同调。

它们满足**真基变换** $g^* Rf_! \cong Rf'_! g'^*$ 与**投影公式** $Rf_!(\mathcal{F} \otimes^{\mathbb{L}} f^*\mathcal{G}) \cong Rf_!\mathcal{F} \otimes^{\mathbb{L}} \mathcal{G}$，而 $Rf_!$ 与 $f^!$ 的伴随关系构成现代对偶定理的核心。

> [!IMPORTANT] 定理 12.39（Verdier 对偶）
> 对有限型分离态射 $f \colon X \to Y$，函子 $Rf_! \colon D^b_c(X, {\mathbb{Q}}_\ell) \to D^b_c(Y, {\mathbb{Q}}_\ell)$ 存在右伴随 $f^! \colon D^b_c(Y, {\mathbb{Q}}_\ell) \to D^b_c(X, {\mathbb{Q}}_\ell)$，即自然同构
>
> $$
> R\operatorname{Hom}_Y(Rf_!\mathcal{F}, \mathcal{G}) \cong R\operatorname{Hom}_X(\mathcal{F}, f^!\mathcal{G}).
> $$
>
>   记 $a \colon X \to \operatorname{Spec} k$，称 $\omega_X \coloneqq a^!{\mathbb{Q}}_\ell$ 为 $X$ 的**对偶化复形**（dualizing complex），定义 Verdier 对偶函子 $\mathbb{D}_X(\mathcal{F}) \coloneqq R\mathcal{H}\!\mathit{om}_X(\mathcal{F}, \omega_X)$。则 $\mathbb{D}_X^2 \cong \mathrm{id}$，且 $\mathbb{D}_Y \circ Rf_* \cong Rf_! \circ \mathbb{D}_X$。若 $X$ 为光滑 $d$ 维簇，则 $\omega_X \cong {\mathbb{Q}}_\ell(d)[2d]$，从而对常值层给出 Poincaré–Verdier 对偶
>
> $$
> H^i_c(X, {\mathbb{Q}}_\ell)^\vee \cong H^{2d-i}(X, {\mathbb{Q}}_\ell(d)).
> $$

证明从略。当 $X$ 真时 $Rf_! = Rf_*$，即回退到第 13.3.2 小节的平展 Poincaré 对偶；在复代数簇 $X$ 的解析空间 $X^{\mathrm{an}}$ 上，${\mathbb{C}}$-系数可构造层的有界导出范畴 $D^b_c(X^{\mathrm{an}}, {\mathbb{C}})$ 同样满足上述六函子形式与 Verdier 对偶公式。在凝聚层的下有界导出范畴 $D^+_{\mathrm{coh}}$ 上，对应的 Grothendieck 对偶将定理 12.9 的 Serre 对偶推广至任意真态射 $f \colon X \to Y$，给出 $Rf_*$ 的右伴随 $f^! \colon D^+_{\mathrm{coh}}(Y) \to D^+_{\mathrm{coh}}(X)$；当 $f$ 具有有限 $\operatorname{Tor}$-维数时，例如 $f$ 平坦或 $Y$ 正则，$f^!$ 保持有界导出范畴 $D^b_{\mathrm{coh}}$，特别地对相对 $d$ 维光滑真态射满足 $f^!\mathcal{G} \cong f^*\mathcal{G} \otimes \omega_{X/Y}[d]$。无论在 $D^b_c(X, {\mathbb{Q}}_\ell)$ 还是复解析情形的 $D^b_c(X^{\mathrm{an}}, {\mathbb{C}})$ 中，由 $\mathbb{D}_X$ 保持的典范自对偶 $t$-结构之心均称为**反常层**（perverse sheaves）范畴；当 $k = {\mathbb{C}}$ 且 $X$ 为光滑复代数簇时，$X^{\mathrm{an}}$ 上 ${\mathbb{C}}$-系数反常层范畴 $\mathrm{Perv}(X^{\mathrm{an}}, {\mathbb{C}})$ 经第 15.3 节的 Riemann–Hilbert 对应与 $X$ 上正则完整 $\mathcal{D}_X$-模范畴等价。

### 12.3.5 模空间与代数叠

代数几何的分类问题常常要求将一类几何对象（如亏格 $g$ 的曲线、给定 Hilbert 多项式的子概形或向量丛）本身组织为一个概形。按第 11.1 节的点函子观点，这归结为考察逆变**模函子**（moduli functor）$\mathcal{M} \colon {\mathbf{Sch}}^{\mathrm{op}} \to {\mathbf{Set}}$，其中 $\mathcal{M}(S)$ 是基概形 $S$ 上所研究对象的平坦族的同构类之集。

> [!NOTE] 定义 12.40（精细模空间与粗模空间）
> 1. 若模函子 $\mathcal{M}$ 可表，即存在概形 $M$ 与函子同构 $\mathcal{M} \cong h_M = \operatorname{Hom}_{{\mathbf{Sch}}}(-, M)$，称 $M$ 为**精细模空间**（fine moduli space）；由米田引理，$\mathrm{id}_M \in \mathcal{M}(M)$ 对应唯一的**泛族**（universal family），任意 $S$ 上的族都是泛族沿唯一态射 $S \to M$ 的拉回。
> 2. 若自然变换 $\phi \colon \mathcal{M} \to h_M$ 满足：对任意代数闭域 $k$ 诱导双射 $\mathcal{M}(\operatorname{Spec} k) \xrightarrow{\sim} M(k)$，且对任意概形 $N$ 与自然变换 $\psi \colon \mathcal{M} \to h_N$ 存在唯一态射 $M \to N$ 使 $\psi$ 经 $\phi$ 分解，则称 $M$ 为**粗模空间**（coarse moduli space）。

两类最重要的精细模空间由 Grothendieck 构造（证明从略，利用 Castelnuovo–Mumford 正则性与 Grassmannian 嵌入）：

- **Hilbert 概形**（Hilbert scheme）$\operatorname{Hilb}^P_{X/S}$：对射影态射 $X \to S$ 与多项式 $P \in {\mathbb{Q}}[t]$，它表示“$X_T \to T$ 中平坦于 $T$、纤维具有 Hilbert 多项式 $P$ 的闭子概形”之函子，且在 $S$ 上射影；
- **Picard 概形**（Picard scheme）$\mathbf{Pic}_{X/S}$：对具有截面的光滑射影曲线（或一般满足良好条件的真平坦族）$X \to S$，它表示相对可逆层模基拉回的函子；对曲线 $C/k$，其零次连通分支 $\mathbf{Pic}^0_{C/k}$ 即 $g$ 维 Jacobi 簇（第 13.3.2 小节）。

不同于 $\mathbf{Pic}_{X/S}$ 借助截面或模去基拉回消去标量自同构的情形，当模函子直接分类带非平凡自同构的对象、且允许经有效平展下降构造出整体非平凡的局部平凡族时，精细模空间便不存在。例如对任意复椭圆曲线 $E_0$，借助 $[-1]$ 自同构沿平展二重覆盖 $S' = \operatorname{Spec} {\mathbb{C}}[t^{\pm 1/2}] \to S = \operatorname{Spec} {\mathbb{C}}[t^{\pm 1}]$ 粘合，可得一个在 $S'$ 上拉回为常值族 $E_0 \times S'$、但在 $S$ 上整体非平凡的二次扭曲族；若存在精细模空间 $M$，该族对应的分类态射 $f \colon S \to M$ 经 $S' \to S$ 拉回后为常值，由忠实平坦下降（引理 12.28）迫使 $f$ 本身亦为常值，从而该族必为常值族，矛盾。此时在概形范畴内只能退到粗模空间，例如椭圆曲线的 $j$-直线 ${\mathbb{A}}^1_j$（见卷六第 3.1 节）。

根治之道是保留自同构信息：把集合值函子升级为群胚值伪函子，即卷一第 16 章在纤维范畴与 Grothendieck 下降框架下定义的**叠**（stack，要求对象与同构态射在平展或 fppf 拓扑下皆满足有效下降）。

> [!NOTE] 定义 12.41（Deligne–Mumford 叠与 Artin 叠）
> 设 $\mathcal{X}$ 为 fppf 景上的叠，且对角态射 $\Delta \colon \mathcal{X} \to \mathcal{X} \times \mathcal{X}$ 可由代数空间表示（从而任意 $S$-点 $x, y$ 的同构函子 $\underline{\operatorname{Isom}}_S(x, y)$ 由代数空间表示）。
>
> 1. 若存在概形 $U$ 及满射**平展**态射 $U \to \mathcal{X}$（平展图册），称 $\mathcal{X}$ 为 **Deligne–Mumford 叠**（Deligne–Mumford stack，简称 DM 叠）。
> 2. 若存在概形 $U$ 及满射**光滑**态射 $U \to \mathcal{X}$（光滑图册），称 $\mathcal{X}$ 为 **Artin 叠**（Artin stack，或代数叠）。

一般 DM 叠的对角态射非分歧，故其几何点具有非分歧自同构群；当对角态射拟紧时，例如对分离或具有有限惯性群的 DM 叠，每个几何点的自同构群进一步是有限非分歧群。典范例子包括带基点椭圆曲线的模叠 $\mathcal{M}_{1,1}$ 以及亏格 $g \ge 2$ 光滑曲线的模叠 $\mathcal{M}_g$（维数 $3g - 3$，其 Deligne–Mumford 紧化 $\overline{\mathcal{M}}_g$ 参数化稳定结点曲线）。若将定义 12.40(2) 中的粗模空间从概形范畴放宽至**代数空间**（algebraic space，即自同构群处处平凡的 DM 叠，可由概形按平展等价关系粘合而成），则 Keel–Mori 定理断言，具有有限惯性群的局部有限表现代数叠——包括一切分离的局部有限表现 DM 叠——总存在粗模代数空间，但该空间一般未必是概形。Artin 叠则允许正维数自同构群：典范例子是代数群 $G$ 作用在概形 $X$ 上构成的**商叠**（quotient stack）$[X/G]$（其 $S$-点为带 $G$-等变态射 $P \to X$ 的主 $G$-丛 $P \to S$），以及曲线 $C$ 上秩 $r$ 向量丛的模叠 $\operatorname{Bun}_r(C)$。第 15.1 节的几何不变量理论（GIT）商 $X/\!\!/G$ 则是在稳定性条件下用概形逼近商叠 $[X/G]$ 的核心工具。

## 12.4 符号计算：有限域上的点数与 zeta 函数

### 12.4.1 点计数与 $P(T)$ 的预测

实验对象是 ${\mathbb{F}}_5$ 上的椭圆曲线 $E\colon y^2 = x^3 + x + 1$ 与亏格 $2$ 的超椭圆曲线 $C\colon y^2 = x^5 + x^3 + x + 1$。两者右边的多项式在 ${\mathbb{F}}_5$ 上无重根（脚本用 $\gcd(h, h') = 1$ 检验），次数为奇数，故无穷远处恰有一个有理点（例 12.22），亏格由 Riemann–Hurwitz 给出 $g = \lceil d/2 \rceil - 1$。脚本用 SymPy 的有限域多项式运算构造 ${\mathbb{F}}_{5^m}$（$m \le 5$），枚举 $x$ 并以平方集合判断 $h(x)$ 是否为平方，得到 $N_m$；再由 $N_1, \dots, N_g$ 的级数 $\exp(\sum N_mT^m/m)(1-T)(1-qT)$ 读出 $a_1, \dots, a_g$，用函数方程补全 $P(T)$，由 $\log P$ 的展开按式 (12.2) 预测其余 $N_m$，并与穷举结果比较。

——

#### Python / SymPy：曲线点数、zeta 有理性与 Riemann 假设的数值检验

```python
from itertools import product
from sympy import symbols, series, log, exp, expand, Poly, Rational, sqrt
from sympy.polys.domains import ZZ
from sympy.polys.galoistools import (gf_add, gf_mul, gf_rem, gf_strip,
                                     gf_gcd, gf_diff, gf_irreducible_p)

T = symbols('T')

def count(h, p, m):
    # 在 p 元域的 m 次扩张上数 y2 = h(x) 的射影点；h 为奇次，无穷远点恰一个
    mod = next([1] + list(c) for c in product(range(p), repeat=m)
               if gf_irreducible_p([1] + list(c), p, ZZ))
    elems = [gf_strip(list(c)) for c in product(range(p), repeat=m)]
    mul = lambda a, b: gf_rem(gf_mul(a, b, p, ZZ), mod, p, ZZ)
    squares = {tuple(mul(y, y)) for y in elems}
    total = 1
    for x in elems:
        v = []
        for c in h:
            v = gf_add(mul(v, x), [c % p] if c % p else [], p, ZZ)
        total += 1 if not v else (2 if tuple(v) in squares else 0)
    return total

def study(name, h, p, M):
    assert gf_gcd(h, gf_diff(h, p, ZZ), p, ZZ) == [1]   # h 无重根
    d = len(h) - 1
    g = (d + d % 2) // 2 - 1          # Riemann--Hurwitz：分支点数 = 2g + 2
    N = [count(h, p, m) for m in range(1, M + 1)]
    logZ = sum(Rational(N[m - 1], m) * T**m for m in range(1, g + 1))
    S = expand(series(exp(logZ) * (1 - T) * (1 - p*T), T, 0, g + 1).removeO())
    a = [S.coeff(T, i) for i in range(g + 1)]
    a += [p**(j - g) * a[2*g - j] for j in range(g + 1, 2*g + 1)]  # 函数方程
    P = sum(a[j] * T**j for j in range(2*g + 1))
    L = expand(series(log(P), T, 0, M + 1).removeO())
    pred = [m * L.coeff(T, m) + 1 + p**m for m in range(1, M + 1)]
    dev = max(abs(1 / abs(r) - sqrt(p).evalf()) for r in Poly(P, T).nroots())
    print(name, "genus", g, " P(T) =", P)
    print("  N brute   :", N)
    print("  N from P  :", pred, " used N1..N%d only" % g)
    print("  max | |alpha| - sqrt(q) | = %.1e" % dev, "  P(1) =", P.subs(T, 1))

study("E : y^2 = x^3 + x + 1 over F5,", [1, 0, 1, 1], 5, 5)
study("C : y^2 = x^5 + x^3 + x + 1 over F5,", [1, 0, 1, 0, 1, 1], 5, 5)
```

  **运行结果**（SymPy 1.14）：

```python
E : y^2 = x^3 + x + 1 over F5, genus 1  P(T) = 5*T**2 + 3*T + 1
  N brute   : [9, 27, 108, 675, 3069]
  N from P  : [9, 27, 108, 675, 3069]  used N1..N1 only
  max | |alpha| - sqrt(q) | = 0.0e+00   P(1) = 9
C : y^2 = x^5 + x^3 + x + 1 over F5, genus 2  P(T) = 25*T**4 + 5*T**3 + 4*T**2 + T + 1
  N brute   : [7, 33, 130, 689, 2987]
  N from P  : [7, 33, 130, 689, 2987]  used N1..N2 only
  max | |alpha| - sqrt(q) | = 4.4e-16   P(1) = 36
```

  **结果解读**：对 $E$，仅由 $N_1 = 9$ 得 $a = q + 1 - N_1 = -3$，$P(T) = 1 + 3T + 5T^2$，预测的 $N_2, \dots, N_5 = 27, 108, 675, 3069$ 与在 ${\mathbb{F}}_{25}, \dots, {\mathbb{F}}_{3125}$ 上的穷举完全一致；$|a| = 3 \le 2\sqrt 5$ 满足 Hasse 界，$P(1) = 9 = \#E({\mathbb{F}}_5)$ 与 $E({\mathbb{F}}_5) \cong \operatorname{Pic}^0(E)$ 相符。对 $C$，由 $N_1 = 7$、$N_2 = 33$ 得 $a_1 = N_1 - q - 1 = 1$、$a_2 = 4$，再由函数方程补出 $a_3 = qa_1 = 5$、$a_4 = q^2 = 25$，得 $P(T) = 1 + T + 4T^2 + 5T^3 + 25T^4$。次数 $4 = 2g$ 与这些系数关系是按 Riemann–Hurwitz 算出的 $g = 2$ 与函数方程构造进去的，不构成独立检验；独立的检验是它预测的 $N_3, N_4, N_5 = 130, 689, 2987$ 均被穷举证实。Frobenius 特征值 $\alpha_i$（$P$ 的根的倒数）的绝对值与 $\sqrt 5$ 的最大偏差对 $E$ 为 $0$、对 $C$ 为 $4.4 \times 10^{-16}$（浮点舍入量级），这是曲线 Riemann 假设的数值检验；$P(1) = 36$ 是 $C$ 的 Jacobi 簇在 ${\mathbb{F}}_5$ 上的有理点数，即 $h = \#\operatorname{Pic}^0(C)$（定理 12.37）。

——

### 12.4.2 本章不变量账本

> [!NOTE] 分类不变量账本与跨章贯通：上同调、亏格与 Frobenius 特征值
> - **完全不变量**：代数闭域上，亏格 $0$ 的曲线只有 ${\mathbb{P}}^1$；带有理点的亏格 $1$ 曲线由 Weierstrass 方程给出，同构类由 $j$-不变量分类（卷六第 3 章）；亏格 $g \ge 2$ 的曲线构成 $3g - 3$ 维模空间。曲线上的可逆层（取定一个闭点后）由次数与 $\operatorname{Pic}^0$（$g$ 维 Jacobi 簇）中的点完全分类。${\mathbb{F}}_q$ 上的曲线 $C$，其全部点数 $\{N_m\}$ 等价于 $P(T)$，而 $P(T)$ 由 $N_1, \dots, N_g$ 决定，且 $P(1) = \#\operatorname{Pic}^0(C)$。
> - **上同调作为障碍**：$H^1$ 度量粘合障碍（$H^1({\mathbb{P}}^1, {\mathcal{O}}(-2))$、${\mathbb{A}}^2 \setminus 0$ 的非仿射性）；平展 $H^1$ 分类扭形与挠子（$k^\times/k^{\times n}$ 分类 $\mu_n$-挠子（$n$ 在 $k$ 中可逆），$H^1(k, \mathrm{PGL}_n)$ 分类 $n^2$ 维中心单代数）；$H^2(k, {\mathbb{G}_m}) = \operatorname{Br}(k)$ 接续第 4.2 节。
> - **跨章接口**：Serre 对偶与第 10.3 节 Gorenstein 环（$\omega$ 可逆），光滑态射的平坦性依赖第 10.2 节平坦性的局部判据；Riemann–Hurwitz 的基本等式即卷六第 1.2 节 $\sum e_if_i = n$，$\Omega_{{\mathcal{O}}_L/{\mathcal{O}}_K}$ 的支集即分歧素理想，$\operatorname{Pic}(\operatorname{Spec}{\mathcal{O}}_K) = \operatorname{Cl}(K)$；除子、真态射与 Hilbert 多项式来自第 11 章，Grothendieck–Riemann–Roch 与 Chow 环统一了 Bézout 定理与曲线 Riemann–Roch；商叠 $[X/G]$ 与第 15.1 节 GIT 商互为对照，Verdier 对偶与反常层经第 15.3 节连接 $D$-模；Hasse 界、$\mathcal{M}_{1,1}$ 与 $\ell$-进 Galois 表示见卷六第 3 章；Topos 与叠分别见卷一第 11、16 章；GAGA、Hodge 分解与 Atiyah–Singer 指标定理见卷五第 16–18 章；Riemann–Roch 给出卷九第 17 章代数几何码的参数界 $\dim + d \ge n + 1 - g$。

## 本章习题

1. **12.1** **[基础]**
    在 ${\mathbb{P}}^1_k$ 上取 $P = (1:0)$、$Q = (0:1)$。(a) 证明 $0 \to {\mathcal{O}}(-2) \xrightarrow{\cdot x_0x_1} {\mathcal{O}} \to \kappa(P) \oplus \kappa(Q) \to 0$ 是层的正合列，其中最后一个映射为在 $P, Q$ 处取值。(b) 写出其上同调长正合列，利用第 12.1 节的计算说明整体截面映射 $k \to k^2$ 不是满射。(c) 用覆盖 $U_0 = D_+(x_0)$、$U_1 = D_+(x_1)$ 的 Čech 复形显式求出连接同态 $\delta\colon k^2 \to H^1({\mathbb{P}}^1, {\mathcal{O}}(-2)) = k \cdot (x_0x_1)^{-1}$，验证 $\delta(a, b) = (b - a)(x_0x_1)^{-1}$。
2. **12.2** **[基础]**
    设 $k$ 代数闭。用 Riemann–Hurwitz 公式证明：(a) 不存在从亏格 $2$ 曲线到亏格 $3$ 曲线的非常值可分态射；(b) 若非常值可分态射 $f\colon X \to {\mathbb{P}}^1$ 的分歧除子为零，则 $f$ 是同构；(c) 若 $g_X = 0$ 且存在非常值可分态射 $X \to Y$，则 $g_Y = 0$。(d) 设 $\operatorname{char} k = p > 0$。说明 Frobenius 态射 ${\mathbb{P}}^1 \to {\mathbb{P}}^1$（$t \mapsto t^p$）是次数为 $p$ 的双射但不是同构，且它把一切微分拉回为零，因而 (b) 的论证不适用；再对 $y \mapsto y^p - y$ 求出分歧除子，说明它在 ${\mathbb{A}}^1$ 上平展但次数为 $p$，所以 (b) 中“分歧除子为零”不能减弱为“在 ${\mathbb{A}}^1$ 上不分歧”。
3. **12.3** **[进阶]**
    （二次整数环的微分与分歧）设 $d \ne 0, 1$ 为无平方因子整数，${\mathcal{O}}$ 为 ${\mathbb{Q}}(\sqrt d)$ 的整数环。(a) 若 $d \equiv 2, 3 \pmod 4$，${\mathcal{O}} = {\mathbb{Z}}[T]/(T^2 - d)$，证明 $\Omega_{{\mathcal{O}}/{\mathbb{Z}}} \cong {\mathcal{O}}/(2\sqrt d)$，并证明 $\operatorname{Spec}{\mathcal{O}} \to \operatorname{Spec}{\mathbb{Z}}$ 在非零素理想 ${\mathfrak{P}}$ 处平展当且仅当 ${\mathfrak{P}} \cap {\mathbb{Z}} = (p)$ 满足 $p \nmid 2d$。(b) 若 $d \equiv 1 \pmod 4$，${\mathcal{O}} = {\mathbb{Z}}[\omega]$，$\omega = (1 + \sqrt d)/2$，证明 $\Omega_{{\mathcal{O}}/{\mathbb{Z}}} \cong {\mathcal{O}}/(\sqrt d)$，分歧素数恰为 $p \mid d$。(c) 把所得结论与卷六第 1.2 节中判别式 $4d$ 或 $d$ 的素因子刻画分歧素数的结论对照。
4. **12.4** **[进阶]**
    （Kummer 理论的上同调形式）设 $k$ 为域，$\operatorname{char} k \nmid n$。(a) 由 Kummer 正合列与 Hilbert 定理 90 证明 $H^1(k, \mu_n) \cong k^\times/k^{\times n}$。(b) 取 $k = {\mathbb{Q}}$、$n = 2$，说明 $H^1({\mathbb{Q}}, {\mathbb{Z}}/2)$ 的非零元与二次域 ${\mathbb{Q}}(\sqrt d)$ 一一对应，并把它们解释为 $\operatorname{Spec}{\mathbb{Q}}$ 的连通平展二次覆盖。(c) 取 $k = {\mathbb{F}}_q$，利用 $H^1(\widehat{\mathbb{Z}}, M) = M/(\varphi - 1)M$（$\varphi$ 在 $\mu_n(\bar{\mathbb{F}}_q)$ 上作用为 $q$ 次幂）与 (a) 两种方法计算 $\#H^1({\mathbb{F}}_q, \mu_n) = \gcd(n, q - 1)$。
5. **12.5** **[挑战]**
    （曲线 zeta 函数的函数方程与类数估计）设 $C$ 为 ${\mathbb{F}}_q$ 上亏格 $g$ 的曲线，且存在次数 $1$ 的除子，沿用定理 12.37 的记号。(a) 把 $Z(T)$ 写成对除子类求和 $\sum_{[D]} \frac{q^{\ell(D)} - 1}{q - 1} T^{\deg D}$ 的形式（求和过一切次数 $\ge 0$ 的除子类；$\ell(D) = 0$ 时该项为零），利用 $D \mapsto K - D$ 与 Riemann–Roch 证明 $Z(1/(qT)) = q^{1-g}T^{2-2g}Z(T)$，进而 $P(T) = q^gT^{2g}P(1/(qT))$。(b) 假设 Riemann 假设 $|\alpha_i| = \sqrt q$ 成立，证明 $(\sqrt q - 1)^{2g} \le \#\operatorname{Pic}^0(C) \le (\sqrt q + 1)^{2g}$。(c) 对 $g = 1$ 推出 Hasse 界 $|\#E({\mathbb{F}}_q) - q - 1| \le 2\sqrt q$。
6. **12.6** **[编程]**
    推广第 12.4 节的脚本。(a) 对偶次的 $h$，无穷远处有理点个数为 $1 + \chi(c)$，$c$ 为 $h$ 的首项系数，$\chi$ 为 ${\mathbb{F}}_{q^m}$ 上的二次特征。据此修改计数函数，对 ${\mathbb{F}}_7$ 上的 $y^2 = x^6 + x + 1$（先验证 $h$ 无重根）用 Riemann–Hurwitz 求亏格，计算 $N_1, \dots, N_4$，由 $N_1, N_2$ 确定 $P(T)$ 并验证 $N_3, N_4$ 的预测、$|\alpha_i| = \sqrt 7$ 以及 $P(1)$。(b) 对 ${\mathbb{F}}_3$ 上的 Fermat 四次曲线 $x^4 + y^4 + z^4 = 0$，由命题 12.23 写出亏格，在 ${\mathbb{P}}^2({\mathbb{F}}_{3^m})$ 中穷举计算 $N_1, \dots, N_4$，由 $N_1, N_2, N_3$ 确定 $P(T)$ 并验证 $N_4$，说明所得 $P(T)$ 的分解形式。
