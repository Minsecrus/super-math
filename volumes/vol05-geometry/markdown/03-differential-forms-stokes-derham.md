# 第 3 章 外微分形式、Stokes 定理与 de Rham 上同调

> [!TIP] 从微积分基本定理到整体拓扑障碍
> 在欧氏空间中，梯度、旋度与散度貌似三个互不相干的微分算子，并分别配有 Newton–Leibniz 公式、Green 公式、经典 Stokes 公式与 Gauss 散度定理。进入光滑流形后，只要将标量函数、协变向量场与通量密度统一表述为**微分 $k$-形式**，上述算子便坍缩为唯一一个与坐标和度规无关的外微分算子 $\mathrm{d}$，而 $\operatorname{curl}\operatorname{grad} = 0$ 与 $\operatorname{div}\operatorname{curl} = 0$ 共同化归为代数恒等式 $\mathrm{d}^2 = 0$，所有微积分积分定理则凝练为唯一的广义 Stokes 公式 $\int_M \mathrm{d}\omega = \int_{\partial M}\omega$。
>
> 回到四大几何标本更能看清分析与拓扑的咬合：在圆周 $S^1$ 上，角形式 $\mathrm{d}\theta$ 局部处处是函数的微分，却因 $\int_{S^1}\mathrm{d}\theta = 2\pi \neq 0$ 而无法写成整体函数的微分；在球面 $S^2$ 与环面 $T^2$ 上，处处非零的面积形式赋予流形定向并生成非平凡的顶阶上同调类，而 $S^{2m}$ 上的对径映射翻转定向，故实射影空间 ${\mathbb{RP}}^{2m}$（$m\ge 1$）不存在整体体积形式。刻画“闭形式是否必为恰当形式”的商空间 $H^k_{\mathrm{dR}}(M)$，正是将微积分转化为同伦不变拓扑不变量的桥梁。

## 3.1 微分 $k$-形式、拉回、外微分与 Cartan 魔术公式

设 $M$ 为 $n$ 维光滑流形。由卷四第 1 章的外代数理论，对每一点 $p \in M$ 与整数 $0 \le k \le n$，余切空间 $T_p^*M$ 的 $k$ 次外幂 $\bigwedge^k T_p^*M$ 与 $T_p M$ 上的 $k$ 重交错多重线性形式空间自然同构。将各点纤维拼合，便得 $M$ 上的光滑向量丛 $\bigwedge^k T^*M \to M$（秩为 $\binom{n}{k}$），当 $k > n$ 或 $k < 0$ 时约定为零丛。

> [!NOTE] 定义 3.1（微分 $k$-形式与外积）
> 向量丛 $\bigwedge^k T^*M$ 的全体光滑截面空间记为 $\Omega^k(M) \coloneqq \Gamma(\bigwedge^k T^*M)$，其元素称为 $M$ 上的**微分 $k$-形式**（特别地，$\Omega^0(M) = C^\infty(M)$）。对 $\alpha \in \Omega^p(M)$ 与 $\beta \in \Omega^q(M)$，采用行列式（无 $\frac{1}{2}$ 因子）约定逐点定义其**外积**（楔积）$\alpha \wedge \beta \in \Omega^{p+q}(M)$：对任意 $v_1,\dots,v_{p+q} \in T_p M$，
>
> $$
> \begin{gathered}
> (\alpha \wedge \beta)_p(v_1,\dots,v_{p+q}) \\
>   = \frac{1}{p!\,q!}\sum_{\sigma \in S_{p+q}} \operatorname{sgn}(\sigma)\,
>     \alpha_p(v_{\sigma(1)},\dots,v_{\sigma(p)})\,
>     \beta_p(v_{\sigma(p+1)},\dots,v_{\sigma(p+q)}).
> \end{gathered}
> $$
>
> 特别地，对两个 $1$-形式 $\alpha,\beta \in \Omega^1(M)$，有
>
> $$
> (\alpha \wedge \beta)(X, Y) = \alpha(X)\beta(Y) - \alpha(Y)\beta(X). \tag{3.1}
> $$

在此约定下，直和 $\Omega^*(M) = \bigoplus_{k=0}^n \Omega^k(M)$ 构成结合且分级交换的 ${\mathbb{R}}$-代数，即对 $\alpha \in \Omega^p(M), \beta \in \Omega^q(M)$ 满足 $\alpha \wedge \beta = (-1)^{pq}\beta \wedge \alpha$。在局部图卡 $(U; x^1,\dots,x^n)$ 中，基底 $k$-形式 $\mathrm{d} x^I \coloneqq \mathrm{d} x^{i_1} \wedge \cdots \wedge \mathrm{d} x^{i_k}$（$I = (i_1 < \cdots < i_k)$）满足 $(\mathrm{d} x^{i_1}\wedge\cdots\wedge\mathrm{d} x^{i_k})(v_1,\dots,v_k) = \det(\mathrm{d} x^{i_a}(v_b))$，任意 $\alpha \in \Omega^k(M)$ 在 $U$ 上可唯一展开为

$$
\alpha|_U = \sum_{1 \le i_1 < \cdots < i_k \le n}
  a_{i_1\cdots i_k}(x)\,\mathrm{d} x^{i_1} \wedge \cdots \wedge \mathrm{d} x^{i_k},
$$

其中系数 $a_{i_1\cdots i_k} = \alpha(\partial_{x^{i_1}},\dots,\partial_{x^{i_k}}) \in C^\infty(U)$。

与切向量场不同，微分形式沿任意光滑映射（不要求微分同胚）都可自然逆变拉回。

> [!IMPORTANT] 命题 3.2（拉回的函子性与代数同态性）
> 设 $F : M \to N$ 为光滑映射。定义**拉回映射** $F^* : \Omega^k(N) \to \Omega^k(M)$ 如下：对 $k=0$，$F^*g \coloneqq g \circ F$；对 $k \ge 1$ 与 $v_1,\dots,v_k \in T_p M$，
>
> $$
> (F^*\alpha)_p(v_1,\dots,v_k) \coloneqq \alpha_{F(p)}(\mathrm{d} F_p(v_1),\dots,\mathrm{d} F_p(v_k)).
> $$
>
> 则 $F^* : \Omega^*(N) \to \Omega^*(M)$ 为分级代数同态，即 $F^*(\alpha \wedge \beta) = F^*\alpha \wedge F^*\beta$；且对复合映射满足 $(G \circ F)^* = F^* \circ G^*$ 与 $\mathrm{id}_M^* = \mathrm{id}_{\Omega^*(M)}$。

**证明.** 对 $\alpha \in \Omega^p(N)$ 与 $\beta \in \Omega^q(N)$，在切向量 $v_1,\dots,v_{p+q} \in T_p M$ 上按定义 3.1 展开 $(F^*(\alpha\wedge\beta))_p(v_1,\dots,v_{p+q})$，每一置换项中的因子恰为 $\alpha_{F(p)}(\mathrm{d} F_p v_{\sigma(1)},\dots,\mathrm{d} F_p v_{\sigma(p)}) = (F^*\alpha)_p(v_{\sigma(1)},\dots,v_{\sigma(p)})$ 与 $(F^*\beta)_p(v_{\sigma(p+1)},\dots,v_{\sigma(p+q)})$，故与 $(F^*\alpha \wedge F^*\beta)_p(v_1,\dots,v_{p+q})$ 逐项相等。复合律由微分链式法则 $\mathrm{d}(G \circ F)_p = \mathrm{d} G_{F(p)} \circ \mathrm{d} F_p$ 直接得出。 $\blacksquare$

外微积分的核心算子是仅依赖光滑结构（不依赖度规或联络）的外微分。

> [!IMPORTANT] 定理 3.3（外微分的公理存在唯一性与自然性）
> 对任意光滑流形 $M$，存在唯一的 ${\mathbb{R}}$-线性映射族 $\mathrm{d} : \Omega^k(M) \to \Omega^{k+1}(M)$（$k \ge 0$），称为**外微分**，满足：
>
> 1. 若 $f \in \Omega^0(M)$，则 $\mathrm{d} f \in \Omega^1(M)$ 为函数微分，即 $(\mathrm{d} f)(X) = X(f)$；
> 2. 幂零性：$\mathrm{d}^2 \coloneqq \mathrm{d} \circ \mathrm{d} = 0$；
> 3. 分级 Leibniz 律：对 $\alpha \in \Omega^p(M)$ 与 $\beta \in \Omega^q(M)$，
>
> $$
> \mathrm{d}(\alpha \wedge \beta) = \mathrm{d}\alpha \wedge \beta + (-1)^p \alpha \wedge \mathrm{d}\beta.
> $$
>
> 此外，外微分具有局部性且与拉回交换：对任意光滑映射 $F : M \to N$ 与 $\alpha \in \Omega^k(N)$，有 $\mathrm{d}(F^*\alpha) = F^*(\mathrm{d}\alpha)$。

**证明.** **步骤 1（局部性）**：设满足 (1)–(3) 的算子 $\mathrm{d}$ 存在，且 $\alpha \in \Omega^k(M)$ 在开集 $U \subset M$ 上为零。对任意 $p \in U$，取光滑鼓包函数 $\chi \in C^\infty(M)$ 满足 $\chi(p) = 1$ 且 $\operatorname{supp}\chi \subset U$。于是 $\chi\alpha \equiv 0$，由 (3) 得 $0 = \mathrm{d}(\chi\alpha) = \mathrm{d}\chi \wedge \alpha + \chi\,\mathrm{d}\alpha$。在点 $p$ 处 $\alpha_p = 0$ 且 $\chi(p) = 1$，故 $(\mathrm{d}\alpha)_p = 0$。这表明 $(\mathrm{d}\alpha)_p$ 仅依赖 $\alpha$ 在 $p$ 任意小邻域上的取值。

**步骤 2（局部存在性与唯一性）**：在图卡 $(U; x^1,\dots,x^n)$ 中，对 $\alpha = \sum_I a_I\,\mathrm{d} x^I$（$I = (i_1 < \cdots < i_k)$）定义

$$
\mathrm{d}_U \alpha \coloneqq \sum_I \mathrm{d} a_I \wedge \mathrm{d} x^I
  = \sum_{j=1}^n \sum_I \frac{\partial a_I}{\partial x^j}\,
    \mathrm{d} x^j \wedge \mathrm{d} x^I. \tag{3.2}
$$

当 $k=0$ 时显然满足 (1)。再次作用 $\mathrm{d}_U$，得

$$
\mathrm{d}_U^2 \alpha = \sum_{r,j=1}^n \sum_I
  \frac{\partial^2 a_I}{\partial x^r \partial x^j}\,
  \mathrm{d} x^r \wedge \mathrm{d} x^j \wedge \mathrm{d} x^I = 0,
$$

因光滑函数的二阶混合偏导数关于 $(r,j)$ 对称，而 $\mathrm{d} x^r \wedge \mathrm{d} x^j$ 关于 $(r,j)$ 反对称，故成对抵消，证得 (2)。对单项式 $\alpha = f\,\mathrm{d} x^I$（$p$ 阶）与 $\beta = g\,\mathrm{d} x^J$，因 $\mathrm{d}(fg) = f\,\mathrm{d} g + g\,\mathrm{d} f$ 且 $\mathrm{d} g$ 与 $\mathrm{d} x^I$ 交换产生符号 $(-1)^p$，有

$$
\begin{aligned}
\mathrm{d}_U(\alpha \wedge \beta)
  &= (f\,\mathrm{d} g + g\,\mathrm{d} f) \wedge \mathrm{d} x^I \wedge \mathrm{d} x^J \\
  &= \mathrm{d} f \wedge \mathrm{d} x^I \wedge (g\,\mathrm{d} x^J)
     + (-1)^p (f\,\mathrm{d} x^I) \wedge \mathrm{d} g \wedge \mathrm{d} x^J \\
  &= \mathrm{d}_U\alpha \wedge \beta + (-1)^p \alpha \wedge \mathrm{d}_U\beta,
\end{aligned}
$$

由线性性知 (3) 成立。另一方面，任何满足 (1)–(3) 的算子 $\mathrm{d}$ 在 $U$ 上必满足 $\mathrm{d}(\mathrm{d} x^i) = \mathrm{d}^2 x^i = 0$，从而由 (3) 归纳得 $\mathrm{d}(\mathrm{d} x^I) = 0$，继而 $\mathrm{d}(a_I\,\mathrm{d} x^I) = \mathrm{d} a_I \wedge \mathrm{d} x^I = \mathrm{d}_U(a_I\,\mathrm{d} x^I)$。这就证明了在任意图卡上 $\mathrm{d}$ 唯一等于 $\mathrm{d}_U$。

**步骤 3（整体拼合与自然性）**：在任意两张图卡交叠处 $U \cap V$，因 $\mathrm{d}_U$ 与 $\mathrm{d}_V$ 均满足公理 (1)–(3)，由步骤 2 的唯一性必有 $\mathrm{d}_U|_{U\cap V} = \mathrm{d}_V|_{U\cap V}$，故拼成整体唯一的外微分算子 $\mathrm{d}$。

最后证自然性 $\mathrm{d}(F^*\alpha) = F^*(\mathrm{d}\alpha)$。对 $f \in \Omega^0(N)$ 与 $v \in T_p M$，有 $(F^*\mathrm{d} f)_p(v) = \mathrm{d} f_{F(p)}(\mathrm{d} F_p v) = \mathrm{d}(f \circ F)_p(v) = (\mathrm{d} F^*f)_p(v)$。在 $N$ 的局部图卡中写 $\alpha = \sum_I a_I\,\mathrm{d} y^I$，利用命题 3.2 与 $\mathrm{d}(F^*\mathrm{d} y^i) = \mathrm{d}^2(F^*y^i) = 0$ 得

$$
\begin{aligned}
\mathrm{d}(F^*\alpha)
  &= \sum_I \mathrm{d}(F^*a_I) \wedge F^*\mathrm{d} y^{i_1} \wedge \cdots \wedge F^*\mathrm{d} y^{i_k} \\
  &= \sum_I F^*(\mathrm{d} a_I) \wedge F^*(\mathrm{d} y^I) = F^*(\mathrm{d}\alpha). 
\end{aligned}
$$ $\blacksquare$

外微分亦可脱离图卡，用向量场的方向导数与 Lie 括号直接刻画。

> [!IMPORTANT] 命题 3.4（外微分的 Cartan 无坐标公式）
> 对任意 $\alpha \in \Omega^k(M)$ 与向量场 $X_0,\dots,X_k \in {\mathfrak{X}}(M)$，有
>
> $$
> \begin{gathered}
> (\mathrm{d}\alpha)(X_0,\dots,X_k)
>   = \sum_{i=0}^k (-1)^i X_i\bigl(\alpha(X_0,\dots,\widehat{X_i},\dots,X_k)\bigr) \\
>   + \sum_{0 \le i < j \le k} (-1)^{i+j}
>     \alpha\bigl([X_i, X_j], X_0,\dots,\widehat{X_i},\dots,\widehat{X_j},\dots,X_k\bigr).
> \end{gathered} \tag{3.3}
> $$
>
> 特别地，对 $1$-形式 $\alpha \in \Omega^1(M)$，
>
> $$
> (\mathrm{d}\alpha)(X, Y) = X\bigl(\alpha(Y)\bigr) - Y\bigl(\alpha(X)\bigr) - \alpha([X, Y]). \tag{3.4}
> $$

**证明.** 记式 (3.3) 右端为 $D\alpha(X_0,\dots,X_k)$。直接检验可知 $D\alpha$ 关于 $(X_0,\dots,X_k)$ 交错且 ${\mathbb{R}}$-多重线性。再验证对 $f \in C^\infty(M)$ 在第 $0$ 个变元处的 $C^\infty(M)$-线性性：将 $X_0$ 换为 $f X_0$，第一和中 $i=0$ 项给出 $f X_0(\alpha(X_1,\dots,X_k))$，而 $i \ge 1$ 项多出 $\sum_{i=1}^k (-1)^i X_i(f)\,\alpha(X_0,\dots,\widehat{X_i},\dots,X_k)$；第二和中利用 $[f X_0, X_j] = f[X_0, X_j] - X_j(f) X_0$，多出

$$
\sum_{j=1}^k (-1)^{0+j}(-X_j(f))\,\alpha(X_0, X_1,\dots,\widehat{X_j},\dots,X_k),
$$

恰好与前项逐一抵消，故 $D\alpha(f X_0, X_1,\dots,X_k) = f\,D\alpha(X_0,\dots,X_k)$。由反对称性知 $D\alpha$ 在全部变元上皆 $C^\infty(M)$-线性，因而是合法的 $(k+1)$-形式。

既然 $\mathrm{d}\alpha$ 与 $D\alpha$ 均为张量场，只需在局部图卡 $(U; x^1,\dots,x^n)$ 中对 $\alpha = g\,\mathrm{d} x^{r_1}\wedge\cdots\wedge\mathrm{d} x^{r_k}$ 及坐标基向量 $X_i = \partial_{x^{s_i}}$ 检验相等。由于 $[\partial_{x^{s_i}}, \partial_{x^{s_j}}] = 0$，第二和为零，而第一和化为

$$
\sum_{i=0}^k (-1)^i \frac{\partial g}{\partial x^{s_i}}\,
  (\mathrm{d} x^{r_1}\wedge\cdots\wedge\mathrm{d} x^{r_k})
  (\partial_{x^{s_0}},\dots,\widehat{\partial_{x^{s_i}}},\dots,\partial_{x^{s_k}}).
$$

按行列式沿第一行展开法则，这恰好等于 $(\mathrm{d} g \wedge \mathrm{d} x^{r_1}\wedge\cdots\wedge\mathrm{d} x^{r_k})(\partial_{x^{s_0}},\dots,\partial_{x^{s_k}}) = (\mathrm{d}\alpha)(\partial_{x^{s_0}},\dots,\partial_{x^{s_k}})$。当 $k=1$ 时即得 (3.4)。 $\blacksquare$

为将向量场生成的局部流作用与外微分联系起来，引入缩并（内积）算子。

> [!NOTE] 定义 3.5（内积算子）
> 给定向量场 $X \in {\mathfrak{X}}(M)$，定义**内积**（缩并）算子 $\iota_X : \Omega^k(M) \to \Omega^{k-1}(M)$：对 $k=0$ 置 $\iota_X f \coloneqq 0$；对 $k \ge 1$ 置
>
> $$
> (\iota_X\alpha)(X_2,\dots,X_k) \coloneqq \alpha(X, X_2,\dots,X_k).
> $$

由外积定义直接验证，$\iota_X$ 是次数为 $-1$ 的分级反导子：对 $\alpha \in \Omega^p(M), \beta \in \Omega^q(M)$ 有 $\iota_X(\alpha \wedge \beta) = (\iota_X\alpha)\wedge\beta + (-1)^p \alpha \wedge (\iota_X\beta)$，且由交错性立即得 $\iota_X^2 = 0$。

回忆对向量场 $X \in {\mathfrak{X}}(M)$ 生成的局部单参数微分同胚流 $\phi_t$，微分形式 $\alpha \in \Omega^k(M)$ 沿 $X$ 的 Lie 导数定义为 $\mathcal{L}_X\alpha \coloneqq \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} \phi_t^*\alpha$。

> [!IMPORTANT] 定理 3.6（Cartan 魔术公式）
> 对任意向量场 $X \in {\mathfrak{X}}(M)$ 与微分形式 $\alpha \in \Omega^k(M)$，恒有
>
> $$
> \mathcal{L}_X \alpha = \mathrm{d}(\iota_X \alpha) + \iota_X(\mathrm{d} \alpha). \tag{3.5}
> $$

**证明.** 记 $R_X \coloneqq \mathrm{d} \circ \iota_X + \iota_X \circ \mathrm{d} : \Omega^k(M) \to \Omega^k(M)$。先检验 $R_X$ 与 $\mathcal{L}_X$ 同为保持阶数的分级（$0$ 阶）导子且均与 $\mathrm{d}$ 交换：

- 与 $\mathrm{d}$ 交换：因 $\mathrm{d}^2 = 0$，有 $\mathrm{d} R_X = \mathrm{d} \iota_X \mathrm{d} = R_X \mathrm{d}$；同时由定理 3.3 知 $\phi_t^*(\mathrm{d}\alpha) = \mathrm{d}(\phi_t^*\alpha)$，对 $t$ 在 $0$ 处求导即得 $\mathcal{L}_X(\mathrm{d}\alpha) = \mathrm{d}(\mathcal{L}_X\alpha)$。
- $0$ 阶导子律：对 $\alpha \in \Omega^p(M)$ 与 $\beta \in \Omega^q(M)$，由 $\mathrm{d}$ 与 $\iota_X$ 的分级反导子律展开：
  
$$
\begin{aligned}
\mathrm{d}\iota_X(\alpha\wedge\beta)
    &= \mathrm{d}(\iota_X\alpha\wedge\beta + (-1)^p\alpha\wedge\iota_X\beta) \\
    &= (\mathrm{d}\iota_X\alpha)\wedge\beta + (-1)^{p-1}\iota_X\alpha\wedge\mathrm{d}\beta \\
    &\quad + (-1)^p\mathrm{d}\alpha\wedge\iota_X\beta + \alpha\wedge\mathrm{d}\iota_X\beta, \\
    \iota_X\mathrm{d}(\alpha\wedge\beta)
    &= \iota_X(\mathrm{d}\alpha\wedge\beta + (-1)^p\alpha\wedge\mathrm{d}\beta) \\
    &= (\iota_X\mathrm{d}\alpha)\wedge\beta + (-1)^{p+1}\mathrm{d}\alpha\wedge\iota_X\beta \\
    &\quad + (-1)^p\iota_X\alpha\wedge\mathrm{d}\beta + \alpha\wedge\iota_X\mathrm{d}\beta.
\end{aligned}
$$

  两式相加，交叉项符号恰好两两相反抵消，故 $R_X(\alpha\wedge\beta) = (R_X\alpha)\wedge\beta + \alpha\wedge(R_X\beta)$。对 $\phi_t^*(\alpha\wedge\beta) = \phi_t^*\alpha \wedge \phi_t^*\beta$ 在 $t=0$ 处求导，亦得 $\mathcal{L}_X(\alpha\wedge\beta) = (\mathcal{L}_X\alpha)\wedge\beta + \alpha\wedge(\mathcal{L}_X\beta)$。

任取局部图卡 $(U; x^1,\dots,x^n)$，因任意 $k$-形式可表为函数与 $\mathrm{d} x^i$ 的有限线性组合及楔积，而两个与 $\mathrm{d}$ 交换的 $0$ 阶导子只要在 $\Omega^0(U)$ 上相等，便在 $\mathrm{d} x^i$ 及所有形式上全等。对 $f \in C^\infty(M)$，有

$$
R_X f = \mathrm{d}(\iota_X f) + \iota_X(\mathrm{d} f) = 0 + (\mathrm{d} f)(X) = X(f) = \mathcal{L}_X f,
$$

故 $\mathcal{L}_X = R_X$ 在 $\Omega^*(M)$ 上恒成立。 $\blacksquare$

作为 Cartan 公式与左不变形式的典范应用，我们在李群上引入 Maurer–Cartan 形式，它将在第 15 章主丛规范场论中充当平坦规范势的原型。

> [!IMPORTANT] 命题 3.7（Maurer–Cartan 1-形式与结构方程）
> 设 $G$ 为李群，${\mathfrak{g}} = T_e G$ 为其李代数。定义左不变的 ${\mathfrak{g}}$-值 $1$-形式 $\theta \in \Omega^1(G; {\mathfrak{g}})$ 为
>
> $$
> \theta_g(v) \coloneqq (\mathrm{d} L_{g^{-1}})_g(v), \qquad v \in T_g G,
> $$
>
> 称为**左不变 Maurer–Cartan 1-形式**（对矩阵李群 $G \subset \mathrm{GL}(m,{\mathbb{R}})$ 简记为 $\theta = g^{-1}\mathrm{d} g$）。记 ${\mathfrak{g}}$-值 $1$-形式的括号 $[\alpha,\beta](X,Y) \coloneqq [\alpha(X),\beta(Y)] - [\alpha(Y),\beta(X)]$，则 $\theta$ 满足**Maurer–Cartan 结构方程**
>
> $$
> \mathrm{d}\theta + \frac{1}{2}[\theta, \theta] = 0. \tag{3.6}
> $$
>
> 对矩阵李群，式 (3.6) 亦可写为 $\mathrm{d}\theta + \theta \wedge \theta = 0$。

**证明.** 取 ${\mathfrak{g}}$ 的一组基 $\{E_a\}$，展开 $\theta = \sum_a \theta^a E_a$，则每个 $\theta^a \in \Omega^1(G)$ 是左不变标量 $1$-形式。对任意左不变向量场 $X, Y \in {\mathfrak{X}}(G)$（由 $X_e, Y_e \in {\mathfrak{g}}$ 生成），函数 $\theta(X) \equiv X_e$ 与 $\theta(Y) \equiv Y_e$ 均为 ${\mathfrak{g}}$-值常函数。由式 (3.4) 逐分量计算得

$$
(\mathrm{d}\theta)(X, Y) = X(\theta(Y)) - Y(\theta(X)) - \theta([X, Y])
  = -[X_e, Y_e].
$$

另一方面，按定义 $[\theta, \theta](X, Y) = [\theta(X), \theta(Y)] - [\theta(Y), \theta(X)] = 2[X_e, Y_e]$。因左不变向量场在每一点 $T_g G$ 张成切空间，故 $\mathrm{d}\theta + \frac{1}{2}[\theta,\theta] = 0$。在矩阵群中，矩阵值 $1$-形式楔积满足 $(\theta\wedge\theta)(X,Y) = \theta(X)\theta(Y) - \theta(Y)\theta(X) = [\theta(X),\theta(Y)] = \frac{1}{2}[\theta,\theta](X,Y)$，且亦可直接由 $\mathrm{d}(g^{-1}g) = 0 \implies \mathrm{d}(g^{-1}) = -g^{-1}(\mathrm{d} g)g^{-1}$ 推出 $\mathrm{d}(g^{-1}\mathrm{d} g) = \mathrm{d}(g^{-1}) \wedge \mathrm{d} g = -(g^{-1}\mathrm{d} g)\wedge(g^{-1}\mathrm{d} g)$。 $\blacksquare$

## 3.2 流形定向、流形积分与广义 Stokes 定理

欧氏积分换元公式中含有 Jacobian 行列式的绝对值 $|\det J|$，但顶阶微分形式在坐标变换下变换因子为带符号的 $\det J$：

$$
\mathrm{d} y^1 \wedge \cdots \wedge \mathrm{d} y^n = \det\!\Bigl(\frac{\partial y^i}{\partial x^j}\Bigr)\,\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^n.
$$

为使微分形式的积分脱离坐标选取而良定义，流形必须配备一致的定向。

> [!IMPORTANT] 命题 3.8（流形定向的等价刻画）
> 对 $n$ 维光滑流形 $M$，以下两条件等价：
>
> 1. $M$ 存在一个**定向图册** $\{(U_\alpha, \varphi_\alpha)\}$，使得在任意交叠 $U_\alpha \cap U_\beta \neq \varnothing$ 上，转移映射的 Jacobian 行列式恒为正：$\det \mathrm{d}(\varphi_\beta \circ \varphi_\alpha^{-1}) > 0$；
> 2. $M$ 上存在处处非零的顶阶光滑微分形式 $\mu \in \Omega^n(M)$（称为**体积形式**或定向形式）。
>
> 满足上述条件的流形称为**可定向流形**；两个处处非零 $n$-形式 $\mu, \mu'$ 若满足 $\mu' = f\mu$（$f > 0$）则定义同一**定向**。

**证明.** $(2)\Rightarrow(1)$：设 $\mu \in \Omega^n(M)$ 处处非零。在任意连通图卡 $(U; x^1,\dots,x^n)$ 中写 $\mu|_U = f(x)\,\mathrm{d} x^1\wedge\cdots\wedge\mathrm{d} x^n$，因 $\mu$ 处处非零且 $U$ 连通，$f$ 恒正或恒负。若 $f < 0$，仅需令 $\tilde x^1 = -x^1, \tilde x^j = x^j$（$j \ge 2$）即得正系数图卡。在两张此类图卡交叠处，$g(y)\det(\partial y^i/\partial x^j) = f(x)$，由 $f > 0, g > 0$ 立即推出 $\det(\partial y^i/\partial x^j) > 0$。

$(1)\Rightarrow(2)$：取从属于定向图册 $\{U_\alpha\}$ 的光滑单位分解 $\{\rho_\alpha\}$，记 $\varphi_\alpha = (x_\alpha^1,\dots,x_\alpha^n)$，令

$$
\mu \coloneqq \sum_\alpha \rho_\alpha\,\mathrm{d} x_\alpha^1 \wedge \cdots \wedge \mathrm{d} x_\alpha^n \in \Omega^n(M).
$$

在任一图卡 $U_\beta$ 上，记转移 Jacobian 为 $J_{\alpha\beta} = \det(\partial x_\alpha^i / \partial x_\beta^j) > 0$，则

$$
\mu|_{U_\beta} = \Bigl(\sum_\alpha \rho_\alpha J_{\alpha\beta}\Bigr)\,
  \mathrm{d} x_\beta^1 \wedge \cdots \wedge \mathrm{d} x_\beta^n.
$$

由于每点至少有一个 $\rho_\alpha > 0$ 且其余 $\rho_\alpha \ge 0$、$J_{\alpha\beta} > 0$，括号内系数严格为正，故 $\mu$ 处处非零。 $\blacksquare$

#### 例 3.9（四大标本的可定向性对比）

(1) 单位球面 $S^n \subset {\mathbb{R}}^{n+1}$ 可定向：取径向外法场 $N = \sum_{i=1}^{n+1} x^i \partial_{x^i}$，限制 $n$-形式 $\mu_{S^n} \coloneqq (\iota_N(\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^{n+1}))|_{S^n}$ 到 $S^n$ 上，因 $N$ 处处横截于 $S^n$，故 $\mu_{S^n}$ 处处非零。
(2) 环面 $T^2 = S^1 \times S^1$ 配备全局无奇点的 $2$-形式 $\mathrm{d}\theta^1 \wedge \mathrm{d}\theta^2$，故可定向。
(3) 考察商映射 $S^n \to {\mathbb{RP}}^n = S^n / \{x \sim -x\}$。球面上的对径映射 $a(x) = -x$ 在 ${\mathbb{R}}^{n+1}$ 上拉回体积形式满足 $a^*(\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^{n+1}) = (-1)^{n+1}\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^{n+1}$，且 $a_* N = N$，因而 $a^*\mu_{S^n} = (-1)^{n+1}\mu_{S^n}$。当 $n = 2m \ge 2$ 为正偶数时，$S^{2m}$ 连通且 $a$ 翻转 $\mu_{S^{2m}}$ 的符号，故 ${\mathbb{RP}}^{2m}$ 不存在处处非零的 $2m$-形式，从而**不可定向**；当 $n = 2m+1$ 为奇数（或退化情形 $n = 0$）时，${\mathbb{RP}}^n$ 可定向。类似地，尽管 Möbius 带的边界 $S^1$ 本身可定向，带面却因绕中心圆一周翻转法向而不可定向。

> [!NOTE] 定义 3.10（带边流形与外法向优先边界定向）
> 记闭上半空间为 ${\mathbb{R}}^n_+ \coloneqq \{(x^1,\dots,x^n) \in {\mathbb{R}}^n : x^n \ge 0\}$。**$n$ 维带边光滑流形** $M$ 是指第二可数 Hausdorff 空间，配备映射到 ${\mathbb{R}}^n_+$ 中开集的图卡图册，且转移映射可局部光滑延拓至 ${\mathbb{R}}^n$ 中的开集。所有映射到边界超平面 $\{x^n = 0\}$ 的点组成其**边界** $\partial M$，它自然成为无边 $(n-1)$ 维光滑流形。
>
> 若 $M$ 已定向（由正定向体积形式 $\mu$ 给出），设 $\nu$ 为沿 $\partial M$ 处处指向外部的向量场（在 ${\mathbb{R}}^n_+$ 边界图卡中如 $\nu = -\partial_{x^n}$）。按**外法向优先法则**，规定 $\partial M$ 上的**诱导边界定向**由 $(n-1)$-形式 $\iota_\nu\mu|_{\partial M}$ 给出；换言之，$T_p(\partial M)$ 的基底 $(v_1,\dots,v_{n-1})$ 为正定向，当且仅当 $(\nu_p, v_1,\dots,v_{n-1})$ 为 $T_p M$ 的正定向基底。

在 ${\mathbb{R}}^n_+$ 的正定向边界图卡 $(U; x^1,\dots,x^n)$ 中，取 $\mu = \mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^n$ 与外法向 $\nu = -\partial_{x^n}$，则直接算得诱导边界定向形式为

$$
\iota_{-\partial_{x^n}}(\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^n)\big|_{x^n=0}
  = (-1)^n\,\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^{n-1}. \tag{3.7}
$$

在两张边界图卡交叠处，因 $y^n|_{x^n=0} \equiv 0$ 且 $x^n > 0 \Rightarrow y^n > 0$，必有 $\partial y^n / \partial x^j|_{x^n=0} = 0$（$j < n$）与 $\partial y^n / \partial x^n|_{x^n=0} > 0$，故 Jacobian 分块三角阵给出 $\det(J_M) = \det(J_{\partial M})\cdot (\partial y^n/\partial x^n) > 0 \Rightarrow \det(J_{\partial M}) > 0$，证明了诱导边界定向完全良定义。

> [!NOTE] 定义 3.11（定向流形上的微分形式积分）
> 设 $M$ 为定向 $n$ 维（可带边）光滑流形，$\omega \in \Omega^n_c(M)$ 为紧支 $n$-形式。若 $\operatorname{supp}\omega$ 落在单张正定向图卡 $(U, \varphi)$ 内，且 $(\varphi^{-1})^*\omega = f(x)\,\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^n$，定义
>
> $$
> \int_M \omega \coloneqq \int_{\varphi(U)} f(x)\,\mathrm{d} x^1 \cdots \mathrm{d} x^n.
> $$
>
> 对一般 $\omega \in \Omega^n_c(M)$，任取从属于正定向图册 $\{U_\alpha\}$ 的光滑单位分解 $\{\rho_\alpha\}$，定义有限和
>
> $$
> \int_M \omega \coloneqq \sum_\alpha \int_M \rho_\alpha \omega.
> $$

在两张正定向图卡交叠处，因 $\det(\partial y^i/\partial x^j) > 0$，普通重积分换元公式中的 $|\det J|$ 与微分形式拉回因子 $\det J$ 完全一致，再对两组单位分解 $\{\rho_\alpha\}, \{\tau_\beta\}$ 取双和 $\sum_{\alpha,\beta} \int_M \rho_\alpha \tau_\beta \omega$，即证 $\int_M \omega$ 与图册和单位分解的选择均无关。

> [!IMPORTANT] 定理 3.12（广义 Stokes 定理）
> 设 $M$ 为定向 $n$ 维带边光滑流形，$\partial M$ 配备诱导边界定向，记包含映射为 $i : \partial M \hookrightarrow M$。则对任意紧支 $(n-1)$-形式 $\omega \in \Omega^{n-1}_c(M)$，成立
>
> $$
> \int_M \mathrm{d}\omega = \int_{\partial M} i^*\omega. \tag{3.8}
> $$
>
> 特别地，若 $\partial M = \varnothing$，则 $\int_M \mathrm{d}\omega = 0$。

**证明.** 取从属于正定向图册 $\{U_\alpha\}$ 的单位分解 $\{\rho_\alpha\}$，将 $\omega$ 拆为有限和 $\omega = \sum_\alpha \rho_\alpha\omega$（紧支集仅与有限多个 $\operatorname{supp}\rho_\alpha$ 相交）。由外微分与积分的线性性，只需证明对支集落在单张正定向图卡 $U$ 内的紧支形式 $\eta = \rho_\alpha\omega$ 有 $\int_M \mathrm{d}\eta = \int_{\partial M} i^*\eta$。在图卡中写出

$$
\eta = \sum_{j=1}^n (-1)^{j-1} a_j(x)\,\mathrm{d} x^1 \wedge \cdots \wedge \widehat{\mathrm{d} x^j} \wedge \cdots \wedge \mathrm{d} x^n,
$$

其中 $a_j$ 在坐标像内具紧支集，直接算得

$$
\mathrm{d}\eta = \Bigl(\sum_{j=1}^n \frac{\partial a_j}{\partial x^j}\Bigr)\,
  \mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^n.
$$

分两种情形：

1. **内部图卡**（$U \cap \partial M = \varnothing$，像在 ${\mathbb{R}}^n$ 中）：此时 $i^*\eta = 0$，且存在 $R > 0$ 使 $\operatorname{supp} a_j \subset [-R, R]^n$。由 Fubini 定理与微积分基本定理，对每个 $j$ 有 $\int_{-R}^R \frac{\partial a_j}{\partial x^j}\,\mathrm{d} x^j = a_j|_{x^j=-R}^{x^j=R} = 0$，故 $\int_M \mathrm{d}\eta = 0 = \int_{\partial M} i^*\eta$。
2. **边界图卡**（像在 ${\mathbb{R}}^n_+ = \{x^n \ge 0\}$ 中）：对 $1 \le j \le n-1$，沿 $x^j \in [-R, R]$ 积分仍为零；对 $j = n$，沿 $x^n \in [0, R]$ 积分得
  
$$
\begin{aligned}
\int_M \mathrm{d}\eta
    &= \int_{{\mathbb{R}}^{n-1}} \Bigl(\int_0^R \frac{\partial a_n}{\partial x^n}\,\mathrm{d} x^n\Bigr)\,\mathrm{d} x^1\cdots\mathrm{d} x^{n-1} \\
    &= -\int_{{\mathbb{R}}^{n-1}} a_n(x^1,\dots,x^{n-1},0)\,\mathrm{d} x^1\cdots\mathrm{d} x^{n-1}.
\end{aligned}
$$

  另一方面，在 $\partial M$（即 $x^n = 0$）上 $\mathrm{d} x^n$ 拉回为零，仅余 $j = n$ 一项：
  
$$
i^*\eta = (-1)^{n-1} a_n(x^1,\dots,x^{n-1},0)\,\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^{n-1}.
$$

  对比式 (3.7) 中的诱导边界定向 $(-1)^n \mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^{n-1}$，可见 $i^*\eta = -a_n(x^1,\dots,x^{n-1},0)\,\bigl((-1)^n \mathrm{d} x^1\wedge\cdots\wedge\mathrm{d} x^{n-1}\bigr)$，因此
  
$$
\int_{\partial M} i^*\eta
    = -\int_{{\mathbb{R}}^{n-1}} a_n(x^1,\dots,x^{n-1},0)\,\mathrm{d} x^1\cdots\mathrm{d} x^{n-1}
    = \int_M \mathrm{d}\eta.
$$

对所有 $\alpha$ 求和即证得式 (3.8)。 $\blacksquare$

> **注 3.13（经典矢量分析积分定理的统一）**：
广义 Stokes 定理在不同维度与形式阶数下回收全部经典微积分定理，总结如下：

| 维度 | 形式 $\omega$ | $\int_M \mathrm{d}\omega = \int_{\partial M}\omega$ 的经典特例 |
| --- | --- | --- |
| $n=1$ | $0$-形式 $f$ | 微积分基本定理 $\int_a^b f'\,\mathrm{d} x = f(b)-f(a)$ |
| $n=2$ | ${\mathbb{R}}^2$ 中 $P\,\mathrm{d} x + Q\,\mathrm{d} y$ | Green 公式 $\iint_D(Q_x-P_y)\,\mathrm{d} x\mathrm{d} y = \oint_{\partial D}P\,\mathrm{d} x+Q\,\mathrm{d} y$ |
| $n=2$ | ${\mathbb{R}}^3$ 曲面上的 $1$-形式 | 经典 Stokes 公式 $\iint_S (\operatorname{curl} \mathbf{F})\cdot\mathbf{n}\,\mathrm{d} S = \oint_{\partial S}\mathbf{F}\cdot\mathrm{d}\mathbf{r}$ |
| $n=3$ | ${\mathbb{R}}^3$ 中通量 $2$-形式 | Gauss 散度定理 $\iiint_\Omega \operatorname{div}\mathbf{F}\,\mathrm{d} V = \iint_{\partial\Omega}\mathbf{F}\cdot\mathbf{n}\,\mathrm{d} S$ |

> [!IMPORTANT] 推论 3.14（紧致定向无边流形顶阶非零与 Brouwer 不动点）
> (1) 若 $M$ 为紧致定向无边 $n$ 维流形，则其体积形式 $\mu \in \Omega^n(M)$ 满足 $\int_M \mu > 0$，从而 $\mu$ 不可能是任何 $(n-1)$-形式的外微分。
> (2) （光滑 Brouwer 不动点定理）任意光滑映射 $F : B^n \to B^n$（$B^n = \{x \in {\mathbb{R}}^n : \|x\| \le 1\}$）必有不动点。

**证明.** (1) 若 $\mu = \mathrm{d}\omega$，因 $M$ 紧致无边，定理 3.12 给出 $\int_M \mu = \int_M \mathrm{d}\omega = 0$，与 $\int_M \mu > 0$ 矛盾。
(2) 反证：设 $F(x) \neq x$ 对一切 $x \in B^n$ 成立。从 $x$ 出发沿远离 $F(x)$ 的方向 $v(x) \coloneqq x - F(x)$ 作射线 $\{x + s\,v(x) : s \ge 0\}$，该射线与边界 $S^{n-1} = \partial B^n$ 交于唯一点 $r(x)$。直接解二次方程 $\|x + s\,v(x)\|^2 = 1$ 并取唯一的非负根 $s(x) \ge 0$，由习题 3.4 的判别式检验可知 $r : B^n \to S^{n-1}$ 处处光滑且满足 $r|_{S^{n-1}} = \mathrm{id}_{S^{n-1}}$。取 $S^{n-1}$ 上满足 $\int_{S^{n-1}}\mu = 1$ 的体积形式 $\mu$，因 $\dim S^{n-1} = n - 1$ 必有 $\mathrm{d}\mu = 0$，则由定理 3.12 与自然性得

$$
1 = \int_{S^{n-1}} \mu = \int_{\partial B^n} i^*(r^*\mu)
  = \int_{B^n} \mathrm{d}(r^*\mu) = \int_{B^n} r^*(\mathrm{d}\mu) = 0,
$$

矛盾。故 $F$ 必有不动点。 $\blacksquare$

> [!NOTE] 坐标计算、无坐标结构与对偶配对视角
> 广义 Stokes 定理揭示了微分几何中三层递进视角：在**局部坐标层**，外微分化为混合偏导与 Fubini 积分的计算规则；在**无坐标几何层**，$\mathrm{d}$ 与 $\int$ 仅依赖光滑结构与定向，成为微分同胚不变量；在**范畴与对偶层**（呼应卷一第 8 章的余楔刻画），积分把微分形式空间与带边子流形（链）配对成双线性型 $\langle \partial c, \omega \rangle = \langle c, \mathrm{d}\omega \rangle$，表明外微分 $\mathrm{d}$ 正是几何边界算子 $\partial$ 的形式伴随。这一对偶将在第 10 章发展为 de Rham 定理（上同调与奇异上同调的同构）。

## 3.3 de Rham 上同调、同伦不变性与 Poincaré 引理

因 $\mathrm{d}^2 = 0$，序列

$$
0 \longrightarrow \Omega^0(M) \xrightarrow{\;\mathrm{d}\;} \Omega^1(M)
  \xrightarrow{\;\mathrm{d}\;} \cdots \xrightarrow{\;\mathrm{d}\;} \Omega^n(M) \longrightarrow 0
$$

构成一个上链复形，称为 $M$ 的**de Rham 复形**。

> [!NOTE] 定义 3.15（闭形式、恰当形式与 de Rham 上同调）
> 称 $\alpha \in \Omega^k(M)$ 为**闭形式**，若 $\mathrm{d}\alpha = 0$；称为**恰当形式**，若存在 $\beta \in \Omega^{k-1}(M)$ 满足 $\alpha = \mathrm{d}\beta$。记 $Z^k_{\mathrm{dR}}(M) \coloneqq \operatorname{ker}(\mathrm{d} : \Omega^k \to \Omega^{k+1})$ 与 $B^k_{\mathrm{dR}}(M) \coloneqq \operatorname{im}(\mathrm{d} : \Omega^{k-1} \to \Omega^k)$（约定 $B^0_{\mathrm{dR}}(M) = 0$），则商空间
>
> $$
> H^k_{\mathrm{dR}}(M) \coloneqq Z^k_{\mathrm{dR}}(M) / B^k_{\mathrm{dR}}(M)
> $$
>
> 称为 $M$ 的**$k$ 阶 de Rham 上同调群**。

直接验证可知：$H^0_{\mathrm{dR}}(M)$ 是 $M$ 上局部常值函数空间，故对连通流形 $H^0_{\mathrm{dR}}(M) \cong {\mathbb{R}}$；当 $k > \dim M$ 时 $H^k_{\mathrm{dR}}(M) = 0$。外积在商空间上诱导出良定义的分级交换乘法 $[\alpha] \smile [\beta] \coloneqq [\alpha \wedge \beta]$（若 $\alpha' = \alpha + \mathrm{d}\gamma$ 且 $\mathrm{d}\beta = 0$，则 $\alpha'\wedge\beta - \alpha\wedge\beta = \mathrm{d}(\gamma\wedge\beta)$），使 $H^*_{\mathrm{dR}}(M) \coloneqq \bigoplus_{k=0}^n H^k_{\mathrm{dR}}(M)$ 成为分级交换 ${\mathbb{R}}$-代数。再由 $\mathrm{d}(F^*\alpha) = F^*(\mathrm{d}\alpha)$，每个光滑映射 $F : M \to N$ 诱导分级代数同态 $F^* : H^*_{\mathrm{dR}}(N) \to H^*_{\mathrm{dR}}(M)$，构成从光滑流形范畴到分级交换代数范畴的逆变函子。

> [!IMPORTANT] 定理 3.16（de Rham 上同调的同伦不变性）
> 设 $F_0, F_1 : M \to N$ 光滑同伦，即存在光滑映射 $F : M \times [0,1] \to N$（可光滑延拓至 $M \times (-\varepsilon, 1+\varepsilon)$）满足 $F(x,0) = F_0(x)$ 与 $F(x,1) = F_1(x)$。则诱导同态完全相等：
>
> $$
> F_0^* = F_1^* : H^k_{\mathrm{dR}}(N) \longrightarrow H^k_{\mathrm{dR}}(M) \qquad (\forall k \ge 0).
> $$
>
> 特别地，光滑同伦等价的流形具有同构的 de Rham 上同调代数。

**证明.** 记 $i_t : M \to M \times [0,1]$ 为切片包含 $i_t(x) = (x, t)$，记 $\partial_t$ 为 $[0,1]$ 方向的标准向量场。定义**同伦算子** $K : \Omega^k(M \times [0,1]) \to \Omega^{k-1}(M)$（$k \ge 1$，对 $k=0$ 置 $K=0$）：对任意 $x \in M$ 与 $v_1,\dots,v_{k-1} \in T_x M$，

$$
(K\eta)_x(v_1,\dots,v_{k-1}) \coloneqq \int_0^1
  \bigl(i_t^*(\iota_{\partial_t}\eta)\bigr)_x(v_1,\dots,v_{k-1})\,\mathrm{d} t.
$$

我们证明链同伦恒等式：对任意 $\eta \in \Omega^k(M \times [0,1])$，

$$
\mathrm{d}_M(K\eta) + K(\mathrm{d}\eta) = i_1^*\eta - i_0^*\eta, \tag{3.9}
$$

其中 $\mathrm{d}_M$ 为 $M$ 上的外微分，$\mathrm{d}$ 为 $M \times [0,1]$ 上的外微分。实际上，对局部平移流 $\tau_s(x, t) = (x, t+s)$（由 $\partial_t$ 生成），有 $i_{t+s} = \tau_s \circ i_t$，因此

$$
\frac{\mathrm{d}}{\mathrm{d} t}(i_t^*\eta)
  = \left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=0} i_t^*(\tau_s^*\eta)
  = i_t^*(\mathcal{L}_{\partial_t}\eta).
$$

应用 Cartan 魔术公式（定理 3.6）以及 $i_t^*$ 与外微分的交换性，得

$$
\frac{\mathrm{d}}{\mathrm{d} t}(i_t^*\eta)
  = i_t^*\bigl(\mathrm{d}(\iota_{\partial_t}\eta) + \iota_{\partial_t}(\mathrm{d}\eta)\bigr)
  = \mathrm{d}_M\bigl(i_t^*(\iota_{\partial_t}\eta)\bigr) + i_t^*\bigl(\iota_{\partial_t}(\mathrm{d}\eta)\bigr).
$$

将上式关于 $t \in [0, 1]$ 积分，并利用光滑紧区间上积分与 $\mathrm{d}_M$ 的可交换性（微积分含参变量求导定理），立得

$$
i_1^*\eta - i_0^*\eta
  = \mathrm{d}_M \int_0^1 i_t^*(\iota_{\partial_t}\eta)\,\mathrm{d} t
    + \int_0^1 i_t^*(\iota_{\partial_t}\mathrm{d}\eta)\,\mathrm{d} t
  = \mathrm{d}_M(K\eta) + K(\mathrm{d}\eta).
$$

今任取闭形式 $\alpha \in Z^k_{\mathrm{dR}}(N)$，令 $\eta = F^*\alpha$，则 $\mathrm{d}\eta = F^*(\mathrm{d}\alpha) = 0$。由于 $F \circ i_0 = F_0$ 且 $F \circ i_1 = F_1$，式 (3.9) 立即给出

$$
F_1^*\alpha - F_0^*\alpha = i_1^*(F^*\alpha) - i_0^*(F^*\alpha) = \mathrm{d}_M\bigl(K(F^*\alpha)\bigr),
$$

故 $F_1^*[\alpha] = F_0^*[\alpha]$。 $\blacksquare$

> [!IMPORTANT] 推论 3.17（Poincaré 引理与偶维球面毛球定理）
> 1. （**Poincaré 引理**）设 $U \subset {\mathbb{R}}^n$ 为关于 $a \in U$ 星形的开集（即 $\forall x \in U, t \in [0,1]$ 有 $(1-t)a + tx \in U$），则 $H^0_{\mathrm{dR}}(U) \cong {\mathbb{R}}$ 且对所有 $k \ge 1$ 有 $H^k_{\mathrm{dR}}(U) = 0$。更一般地，$H^k_{\mathrm{dR}}(M \times {\mathbb{R}}^m) \cong H^k_{\mathrm{dR}}(M)$。
> 2. （偶维球面毛球定理）偶维球面 $S^{2m}$ 上不存在处处非零的光滑切向量场（与第 1 章推论 1.21 经由映射度的证明构成独立的外微分形式证法）。

**证明.** (1) 光滑同伦 $F(x, t) = (1-t)a + tx$ 将常值映射 $F_0 \equiv a$ 同伦于 $\mathrm{id}_U = F_1$。对 $k \ge 1$，$F_0^* = 0$ 而 $F_1^* = \mathrm{id}$，由定理 3.16 得 $H^k_{\mathrm{dR}}(U) = 0$。对 $M \times {\mathbb{R}}^m$，形变收缩 $H(p, y, t) = (p, ty)$ 给出同理结论。
(2) 若 $S^{2m} \subset {\mathbb{R}}^{2m+1}$ 上存在处处非零切向量场，归一化后得光滑映射 $v : S^{2m} \to S^{2m}$ 满足 $x \cdot v(x) = 0$。定义同伦 $F(x, t) = \cos(\pi t)\,x + \sin(\pi t)\,v(x) \in S^{2m}$，连接 $F_0 = \mathrm{id}$ 与对径映射 $F_1 = a$。由例 3.9，标准体积形式满足 $a^*\mu = (-1)^{2m+1}\mu = -\mu$。于是定理 3.16 蕴含 $[\mu] = F_0^*[\mu] = F_1^*[\mu] = -[\mu]$，故 $[\mu] = 0$，与推论 3.14(1) 矛盾。 $\blacksquare$

> [!WARNING] 闭形式未必恰当：穿孔平面中的整体障碍
> 由 Poincaré 引理，正次数的闭形式在每个小坐标球内都恰当，但这一结论不能自动延拓到整体。典型反例是穿孔平面 $M = {\mathbb{R}}^2 \setminus \{0\}$ 上的角 $1$-形式
>
> $$
> \omega = \frac{-y\,\mathrm{d} x + x\,\mathrm{d} y}{x^2 + y^2} \in \Omega^1({\mathbb{R}}^2 \setminus \{0\}).
> $$
>
> 直接微分可验 $\partial_x\bigl(\frac{x}{x^2+y^2}\bigr) = \frac{y^2-x^2}{(x^2+y^2)^2} = \partial_y\bigl(\frac{-y}{x^2+y^2}\bigr)$，故 $\mathrm{d}\omega = 0$。然而沿单位圆 $S^1$（参数 $x=\cos t, y=\sin t$）积分得 $\int_{S^1}\omega = \int_0^{2\pi} \mathrm{d} t = 2\pi \neq 0$。若存在整体光滑函数 $f \in C^\infty({\mathbb{R}}^2\setminus\{0\})$ 使 $\omega = \mathrm{d} f$，则由 Stokes 定理必有 $\int_{S^1}\omega = \int_{S^1}\mathrm{d} f = 0$，矛盾。在沿负实轴割开的星形开集 ${\mathbb{R}}^2 \setminus {\mathbb{R}}_{\le 0}$ 上，$\omega$ 可写成极角函数的微分 $\mathrm{d}\theta$。因此 $S^1$ 上习称的“$\mathrm{d}\theta$”实质上是一个非恰当的闭 $1$-形式，而非任何单值整体函数的外微分。

为系统计算复杂流形的 de Rham 上同调，需要将流形分解为简单开集的并并追踪交集上的粘贴障碍。

> [!IMPORTANT] 定理 3.18（Mayer–Vietoris 长正合序列）
> 设流形 $M = U \cup V$ 为两个开子集之并，记各包含映射为 $i_U : U \hookrightarrow M, i_V : V \hookrightarrow M, j_U : U \cap V \hookrightarrow U, j_V : U \cap V \hookrightarrow V$。则存在自然的长正合序列
>
> $$
> \cdots \to H^k_{\mathrm{dR}}(M) \xrightarrow{\;i^*\;} H^k_{\mathrm{dR}}(U) \oplus H^k_{\mathrm{dR}}(V)
>   \xrightarrow{\;j^*\;} H^k_{\mathrm{dR}}(U \cap V) \xrightarrow{\;\delta^*\;} H^{k+1}_{\mathrm{dR}}(M) \to \cdots \tag{3.10}
> $$
>
> 其中 $i^*([\alpha]) = ([i_U^*\alpha], [i_V^*\alpha])$，$j^*([\beta], [\gamma]) = [j_V^*\gamma - j_U^*\beta]$。

**证明.** 先证在微分形式层面上序列

$$
0 \longrightarrow \Omega^k(M) \xrightarrow{\;i^*\;}
  \Omega^k(U) \oplus \Omega^k(V) \xrightarrow{\;j^*\;}
  \Omega^k(U \cap V) \longrightarrow 0
$$

逐阶正合，其中 $i^*(\alpha) = (\alpha|_U, \alpha|_V)$，$j^*(\beta, \gamma) = \gamma|_{U\cap V} - \beta|_{U\cap V}$。单射性显然，且 $j^* \circ i^* = 0$；若 $\gamma|_{U\cap V} = \beta|_{U\cap V}$，则 $\beta, \gamma$ 拼成 $M$ 上唯一光滑形式 $\alpha$ 满足 $i^*\alpha = (\beta,\gamma)$，故在中间正合。为证 $j^*$ 满射，取从属于 $\{U, V\}$ 的单位分解 $\{\rho_U, \rho_V\}$。对任意 $\eta \in \Omega^k(U \cap V)$，因 $\operatorname{supp}\rho_V \subset V$，将 $-\rho_V\eta$ 在 $U \setminus \operatorname{supp}\rho_V$ 上零延拓得光滑形式 $\beta \in \Omega^k(U)$；同理将 $\rho_U\eta$ 在 $V \setminus \operatorname{supp}\rho_U$ 上零延拓得 $\gamma \in \Omega^k(V)$。在 $U \cap V$ 上有 $\gamma - \beta = (\rho_U + \rho_V)\eta = \eta$，故 $j^*$ 满射。

上述短正合列与外微分 $\mathrm{d}$ 交换，从而成为上链复形的短正合列。借助 $\{\rho_U, \rho_V\}$ 显式构造连接同态 $\delta^* : H^k_{\mathrm{dR}}(U\cap V) \to H^{k+1}_{\mathrm{dR}}(M)$：对闭形式 $\eta \in Z^k_{\mathrm{dR}}(U \cap V)$，在 $U \cap V$ 上因 $\mathrm{d}\eta = 0$ 与 $\rho_U + \rho_V = 1$ 有 $\mathrm{d}(\rho_U\eta) = -\mathrm{d}(\rho_V\eta)$，故可定义整体闭 $(k+1)$-形式

$$
\delta^*\eta \coloneqq \begin{cases}
    -\mathrm{d}(\rho_V\eta) & \text{在 } U \text{ 上}, \\
    \mathrm{d}(\rho_U\eta) & \text{在 } V \text{ 上}.
  \end{cases}
$$

由蛇引理（或直接追踪代表元）：若 $\eta = \mathrm{d}\tau$，则 $\delta^*\eta$ 在 $U$ 上为 $-\mathrm{d}(\rho_V\mathrm{d}\tau) = \mathrm{d}(\mathrm{d}\rho_V \wedge \tau)$、在 $V$ 上为 $\mathrm{d}(\rho_U\mathrm{d}\tau) = -\mathrm{d}(\mathrm{d}\rho_U \wedge \tau)$，且两者在 $U\cap V$ 上恰为 $\mathrm{d}(\mathrm{d}\rho_V\wedge\tau)$（因 $\mathrm{d}\rho_U = -\mathrm{d}\rho_V$），故 $\delta^*[\eta]$ 良定义且不依赖单位分解。再逐项验证三处正合性：

- 在 $H^k(U)\oplus H^k(V)$ 处：$j^* i^* = 0$ 显然；若 $j^*([\beta],[\gamma]) = 0$，则 $\gamma - \beta = \mathrm{d}\tau$（$\tau \in \Omega^{k-1}(U\cap V)$），将 $\beta$ 替换为同类的 $\tilde\beta = \beta + \mathrm{d}(\rho_V\tau)$、$\gamma$ 替换为 $\tilde\gamma = \gamma - \mathrm{d}(\rho_U\tau)$（$\rho_V\tau$ 在 $U\setminus\operatorname{supp}\rho_V$ 上零延拓，$\rho_U\tau$ 同理），则在 $U\cap V$ 上 $\tilde\gamma - \tilde\beta = \gamma - \beta - \mathrm{d}\tau = 0$，可拼成整体闭形式 $\alpha$ 满足 $i^*[\alpha] = ([\beta],[\gamma])$。
- 在 $H^k(U\cap V)$ 处：若 $\eta = \gamma - \beta$（均闭），则 $\delta^*\eta$ 在 $U$ 上为 $-\mathrm{d}(\rho_V(\gamma-\beta)) = -\mathrm{d}(\rho_U\beta + \rho_V\gamma)$（因 $\mathrm{d}\beta = 0$ 且 $\rho_V\beta = \beta - \rho_U\beta$），在 $V$ 上为 $\mathrm{d}(\rho_U(\gamma-\beta)) = -\mathrm{d}(\rho_U\beta + \rho_V\gamma)$（因 $\mathrm{d}\gamma = 0$），故为整体恰当形式，即 $\delta^* j^* = 0$。反之若 $\delta^*\eta = \mathrm{d}\alpha$（$\alpha \in \Omega^k(M)$），令 $\beta = -\rho_V\eta - \alpha|_U$ 与 $\gamma = \rho_U\eta - \alpha|_V$，二者均闭且 $\gamma - \beta = \eta$。
- 在 $H^{k+1}(M)$ 处：$i^*(\delta^*\eta) = ([-\mathrm{d}(\rho_V\eta)], [\mathrm{d}(\rho_U\eta)]) = (0,0)$；反之若 $\alpha \in Z^{k+1}_{\mathrm{dR}}(M)$ 满足 $\alpha|_U = \mathrm{d}\beta$ 且 $\alpha|_V = \mathrm{d}\gamma$，则 $\eta \coloneqq \gamma - \beta \in Z^k_{\mathrm{dR}}(U\cap V)$，且在 $U$ 上 $\delta^*\eta - \alpha = -\mathrm{d}(\rho_V(\gamma-\beta)) - \mathrm{d}\beta = -\mathrm{d}(\rho_U\beta + \rho_V\gamma)$，在 $V$ 上 $\delta^*\eta - \alpha = \mathrm{d}(\rho_U(\gamma-\beta)) - \mathrm{d}\gamma = -\mathrm{d}(\rho_U\beta + \rho_V\gamma)$。因此 $\delta^*\eta - \alpha$ 整体恰当，即 $[\alpha] = \delta^*[\gamma-\beta]$。 $\blacksquare$

#### 例 3.19（球面 $S^n$ 与环面 $T^2$ 的 de Rham 上同调）

**(1) 圆周与 $n$ 维球面**：对 $S^1 = {\mathbb{R}} / 2\pi{\mathbb{Z}}$，任何 $1$-形式 $\alpha = g(\theta)\,\mathrm{d}\theta$（$g$ 以 $2\pi$ 为周期）均闭；令 $c = \frac{1}{2\pi}\int_0^{2\pi} g(s)\,\mathrm{d} s$ 与 $f(\theta) = \int_0^\theta (g(s) - c)\,\mathrm{d} s$，则 $f$ 以 $2\pi$ 为周期且 $\alpha = c\,\mathrm{d}\theta + \mathrm{d} f$，结合 $\int_{S^1}\mathrm{d}\theta = 2\pi \neq 0$ 得 $H^0_{\mathrm{dR}}(S^1) \cong {\mathbb{R}}, H^1_{\mathrm{dR}}(S^1) \cong {\mathbb{R}}$（由 $[\mathrm{d}\theta]$ 生成）。

对 $n \ge 2$，将 $S^n$ 覆盖为去北极开集 $U = S^n \setminus \{N\} \cong {\mathbb{R}}^n$ 与去南极开集 $V = S^n \setminus \{S\} \cong {\mathbb{R}}^n$，则交集 $U \cap V \cong S^{n-1} \times {\mathbb{R}}$ 同伦等价于 $S^{n-1}$。由 Poincaré 引理，$H^k_{\mathrm{dR}}(U) = H^k_{\mathrm{dR}}(V) = 0$（$k \ge 1$），且 $U, V, U\cap V$ 均连通。代入 Mayer–Vietoris 序列 (3.10)：

- 在低阶处，$0 \to H^0(S^n) \to {\mathbb{R}} \oplus {\mathbb{R}} \xrightarrow{j^*} {\mathbb{R}} \xrightarrow{\delta^*} H^1(S^n) \to 0$ 中 $j^*(a,b)=b-a$ 满射，故 $H^1_{\mathrm{dR}}(S^n) = 0$；
- 对 $k \ge 2$，序列缩为 $0 \to H^{k-1}_{\mathrm{dR}}(S^{n-1}) \xrightarrow{\;\delta^*\;} H^k_{\mathrm{dR}}(S^n) \to 0$，即 $\delta^*$ 为同构。

由此对 $n$ 归纳立得

$$
H^k_{\mathrm{dR}}(S^n) \cong \begin{cases}
    {\mathbb{R}}, & k = 0 \text{ 或 } k = n, \\
    0, & \text{其他情形}.
  \end{cases}
$$

**(2) 环面 $T^2 = S^1 \times S^1$**：设 $S^1 = A \cup B$ 为两段开弧覆盖（$A, B \cong {\mathbb{R}}$ 且 $A \cap B$ 为两段不相交开区间），置 $U = S^1 \times A \simeq S^1$、$V = S^1 \times B \simeq S^1$，则 $U \cap V \simeq S^1 \sqcup S^1$。利用已知的 $H^*_{\mathrm{dR}}(S^1)$ 代入序列 (3.10)：

- $0 \to H^0(T^2) \to {\mathbb{R}}^2 \xrightarrow{j_0^*} {\mathbb{R}}^2 \xrightarrow{\delta_0^*} H^1(T^2) \to H^1(U)\oplus H^1(V) \xrightarrow{j_1^*} H^1(U\cap V) \xrightarrow{\delta_1^*} H^2(T^2) \to 0$；
- $j_0^*(a,b) = (b-a, b-a)$ 的秩为 $1$，故 $\operatorname{coker} j_0^* \cong {\mathbb{R}}$；
- 记两支 $S^1$ 切片的生成元均为 $[\mathrm{d}\theta^1]$，则 $j_1^*(\lambda_1, \lambda_2) = (\lambda_2-\lambda_1, \lambda_2-\lambda_1)$ 的核为一维（$\lambda_1 = \lambda_2$）、余核亦为一维。

由正合性立即读出 $H^0_{\mathrm{dR}}(T^2) \cong {\mathbb{R}}$、$H^1_{\mathrm{dR}}(T^2) \cong {\mathbb{R}}^2$（由 $[\mathrm{d}\theta^1], [\mathrm{d}\theta^2]$ 生成）以及 $H^2_{\mathrm{dR}}(T^2) \cong {\mathbb{R}}$（由 $[\mathrm{d}\theta^1 \wedge \mathrm{d}\theta^2]$ 生成）。

## 3.4 数值实验：环路绕数、同伦不变性与 Stokes 数值验证

——

#### 穿孔平面闭形式绕数积分与 ${\mathbb{R}}^3$ 中 Stokes 定理检验

本节用纯 `numpy`/`scipy` 实现两项核心数值实验：

1. 对穿孔平面 ${\mathbb{R}}^2 \setminus \{0\}$ 上的闭而非恰当 $1$-形式 $\omega = \frac{-y\,\mathrm{d} x + x\,\mathrm{d} y}{x^2 + y^2}$，沿四条闭曲线作周期梯形谱精度线积分：单位圆 $C_1$（绕数 $1$）、偏心椭圆 $C_2$（与 $C_1$ 同伦）、双绕变形环 $C_3$（绕数 $2$）以及不包围原点的闭环 $C_4$（零伦，绕数 $0$），验证 $\int_C \omega \in 2\pi{\mathbb{Z}}$ 的拓扑量子化与同伦不变性；
2. 对 ${\mathbb{R}}^3$ 中抛物面帽 $S = \{(r\cos\theta, r\sin\theta, 1-r^2) : r \in [0,1]\}$（边界 $\partial S = S^1 \times \{0\}$）与 $1$-形式 $\alpha = -y^3\,\mathrm{d} x + (x^3 + yz)\,\mathrm{d} y + x^2 y\,\mathrm{d} z$，其外微分为 $\mathrm{d}\alpha = 3(x^2+y^2)\,\mathrm{d} x\wedge\mathrm{d} y + 2xy\,\mathrm{d} x\wedge\mathrm{d} z + (x^2-y)\,\mathrm{d} y\wedge\mathrm{d} z$，通过二重积分与边界线积分数值检验 $\iint_S \mathrm{d}\alpha = \oint_{\partial S}\alpha = \frac{3\pi}{2}$。

```python
import numpy as np
from scipy.integrate import dblquad

# 计算穿孔平面角 1-形式沿周期闭曲线的数值线积分
def int_omega(xf, yf, dxf, dyf, n=4000):
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    dt = 2.0 * np.pi / n
    x, y, dx, dy = xf(t), yf(t), dxf(t), dyf(t)
    return float(np.sum((-y*dx + x*dy) / (x*x + y*y)) * dt)

loops = [
    ('C1_circle',
     lambda t: np.cos(t), lambda t: np.sin(t),
     lambda t: -np.sin(t), lambda t: np.cos(t)),
    ('C2_ellipse',
     lambda t: 0.4 + 2.0 * np.cos(t),
     lambda t: -0.3 + 1.2 * np.sin(t),
     lambda t: -2.0 * np.sin(t), lambda t: 1.2 * np.cos(t)),
    ('C3_double',
     lambda t: (1.5 + 0.3 * np.cos(t)) * np.cos(2.0 * t),
     lambda t: (1.5 + 0.3 * np.cos(t)) * np.sin(2.0 * t),
     lambda t: (-0.3 * np.sin(t) * np.cos(2.0 * t)
                - 2.0 * (1.5 + 0.3*np.cos(t)) * np.sin(2*t)),
     lambda t: (-0.3 * np.sin(t) * np.sin(2.0 * t)
                + 2.0 * (1.5 + 0.3*np.cos(t)) * np.cos(2*t))),
    ('C4_outside',
     lambda t: 2.0 + 0.8 * np.cos(t),
     lambda t: 0.5 + 0.6 * np.sin(t),
     lambda t: -0.8 * np.sin(t), lambda t: 0.6 * np.cos(t)),
]
for name, xf, yf, dxf, dyf in loops:
    v = int_omega(xf, yf, dxf, dyf)
    print(f'{name:10s}: int={v:13.9f}, w={v/(2*np.pi):7.4f}')

# 拉回 d(alpha) 至极坐标 (r, th) 检验抛物面帽 Stokes 定理
def dalpha_pb(r, th):
    c, s = np.cos(th), np.sin(th)
    x, y = r * c, r * s
    j_xy, j_xz, j_yz = r, -2.0 * r * r * s, 2.0 * r * r * c
    return 3*(x*x + y*y)*j_xy + 2*x*y*j_xz + (x*x - y)*j_yz

s_val, _ = dblquad(
    dalpha_pb, 0.0, 2.0*np.pi, lambda th: 0.0, lambda th: 1.0,
    epsabs=1e-12, epsrel=1e-12
)
t = np.linspace(0.0, 2.0 * np.pi, 4000, endpoint=False)
x, y, dx, dy = np.cos(t), np.sin(t), -np.sin(t), np.cos(t)
b_val = float(np.sum(-y**3*dx + x**3*dy) * (2*np.pi / 4000))
print(f'Stokes: surf={s_val:.10f}, bdy={b_val:.10f}, '
      f'diff={abs(s_val - b_val):.2e}')
```

**实测数值输出与解读**：运行上述代码得到

| 环路 / 检验项 | 积分值 | 绕数 $w$ | 几何与上同调意义 |
| --- | --- | --- | --- |
| `C1_circle` | $6.283185307$ | $1.0000$ | 单位圆，精确等于 $2\pi$ |
| `C2_ellipse` | $6.283185307$ | $1.0000$ | 偏心椭圆与 $C_1$ 同伦，积分不变 |
| `C3_double` | $12.566370614$ | $2.0000$ | 双绕闭曲线，精确等于 $4\pi$ |
| `C4_outside` | $0.000000000$ | $0.0000$ | 零伦闭环，由 Stokes 积分为 $0$ |
| `Stokes` | $4.7123889804$ | 误差 $0.00\times 10^{0}$ | 曲面与边界积分均精确等于 $\frac{3\pi}{2}$ |

这四条环路上的被积函数都是解析周期函数，故周期梯形公式的误差随节点数增加而指数衰减，直至达到舍入误差量级；尽管 $C_1$ 与 $C_2$ 的几何形状与曲率截然不同，但因二者在 ${\mathbb{R}}^2\setminus\{0\}$ 中同伦，闭形式 $\omega$ 的周期积分严格保持为 $2\pi$；而在不包围原点的 $C_4$ 上，$\omega$ 在所围单连通区域内恰当，积分为零。

——

## 本章习题

1. **3.1** **[基础]**  设 ${\mathbb{R}}^3$ 上的 $1$-形式 $\alpha = (y^2 z + x)\,\mathrm{d} x + (2xyz - z^3)\,\mathrm{d} y + (xy^2 - 3yz^2 + 2z)\,\mathrm{d} z$。直接计算 $\mathrm{d}\alpha$ 并验证 $\mathrm{d}^2\alpha = 0$；再判断 $\alpha$ 是否在 ${\mathbb{R}}^3$ 上恰当，若恰当请显式求出势函数 $f \in C^\infty({\mathbb{R}}^3)$ 使 $\alpha = \mathrm{d} f$。
2. **3.2** **[基础]**  在 ${\mathbb{R}}^3$ 上考察 $2$-形式 $\omega = x\,\mathrm{d} y\wedge\mathrm{d} z + y\,\mathrm{d} z\wedge\mathrm{d} x + z\,\mathrm{d} x\wedge\mathrm{d} y$ 与径向向量场 $X = x\partial_x + y\partial_y + z\partial_z$。
(a) 计算 $\mathrm{d}\omega$、$\iota_X\omega$ 与 $\mathcal{L}_X\omega$，直接验证 Cartan 魔术公式 $\mathcal{L}_X\omega = \mathrm{d}\iota_X\omega + \iota_X\mathrm{d}\omega$；
(b) 证明 $\omega = \iota_X(\mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z)$，并据此说明限制形式 $i^*\omega$ 在单位球面 $S^2$ 上处处非零且 $\int_{S^2} i^*\omega = 4\pi$。
3. **3.3** **[进阶]**  设 $G \subset \mathrm{GL}(m, {\mathbb{C}})$ 为紧致矩阵李群（经共轭可落入 $\mathrm{U}(m)$），$\theta = g^{-1}\mathrm{d} g \in \Omega^1(G; {\mathfrak{g}})$ 为左不变 Maurer–Cartan $1$-形式。定义 $G$ 上的标量 $3$-形式（称为 Cartan $3$-形式）$\eta \coloneqq \operatorname{tr}(\theta \wedge \theta \wedge \theta) \in \Omega^3(G)$（对紧致子群自动取实值）。
(a) 证明对任意矩阵值形式 $A \in \Omega^p(G; {\mathfrak{gl}}(m, {\mathbb{C}}))$ 与 $B \in \Omega^q(G; {\mathfrak{gl}}(m, {\mathbb{C}}))$，有 $\operatorname{tr}(A \wedge B) = (-1)^{pq}\operatorname{tr}(B \wedge A)$；
(b) 利用 Maurer–Cartan 方程 $\mathrm{d}\theta + \theta \wedge \theta = 0$ 证明 $\mathrm{d}\eta = 0$；
(c) 对 $G = \mathrm{SU}(2) \cong S^3$ 证明 $\eta \neq 0$，从而给出 $H^3_{\mathrm{dR}}(\mathrm{SU}(2)) \cong {\mathbb{R}}$ 的非零生成元。
4. **3.4** **[进阶]**  补全推论 3.14(2) 中光滑 Brouwer 不动点定理的解析细节：给定无不动点的光滑映射 $F : B^n \to B^n$，写出射线收缩映射 $r : B^n \to S^{n-1}$ 的显式代数公式，严格证明其根号内判别式在 $B^n$ 上严格为正（从而 $r$ 处处光滑）且 $r|_{S^{n-1}} = \mathrm{id}_{S^{n-1}}$。
5. **3.5** **[挑战]**  设 $C = \{(x,y,0) \in {\mathbb{R}}^3 : x^2 + y^2 = 1\}$ 为 ${\mathbb{R}}^3$ 中的单位圆周，令 $M \coloneqq {\mathbb{R}}^3 \setminus C$。选取 $M$ 与 $C$ 的开管状邻域 $V$ 构成 ${\mathbb{R}}^3 = M \cup V$ 的开覆盖，利用 Mayer–Vietoris 长正合序列（定理 3.18）完整计算 $M$ 的全部 de Rham 上同调群 $H^k_{\mathrm{dR}}({\mathbb{R}}^3 \setminus C)$（$k=0,1,2,3$），并说明 $H^1_{\mathrm{dR}}(M)$ 与 $H^2_{\mathrm{dR}}(M)$ 的几何生成含义。
6. **3.6** **[编程]**  在穿孔三维空间 ${\mathbb{R}}^3 \setminus \{0\}$ 上考虑立体角闭 $2$-形式

$$
\eta = \frac{x\,\mathrm{d} y\wedge\mathrm{d} z + y\,\mathrm{d} z\wedge\mathrm{d} x + z\,\mathrm{d} x\wedge\mathrm{d} y}{(x^2 + y^2 + z^2)^{3/2}}.
$$

先解析证明 $\mathrm{d}\eta = 0$；再编写自包含 `numpy`/`scipy` 代码，利用球坐标参数化分别计算 $\eta$ 沿 (i) 单位球面 $S^2$、(ii) 包围原点的偏心椭球 $\frac{(x-0.3)^2}{4} + \frac{(y+0.2)^2}{2.25} + (z-0.1)^2 = 1$、(iii) 不包围原点的平移球面 $(x-3)^2 + y^2 + z^2 = 1$ 的曲面积分，验证 $[\eta] \neq 0 \in H^2_{\mathrm{dR}}({\mathbb{R}}^3\setminus\{0\})$ 与通量 $4\pi{\mathbb{Z}}$ 量子化。
