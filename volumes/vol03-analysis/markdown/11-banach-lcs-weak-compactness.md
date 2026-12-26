# 第 11 章 Banach 空间、局部凸空间与弱紧性

> [!TIP] 无穷维线性空间的特征与核心定理
> 在有限维空间 $\mathbb{R}^d$ 或 $\mathbb{C}^d$ 中，一切范数皆等价、一切线性映射皆连续、闭单位球皆紧致，且任何空间与二次对偶自然等同。然而一旦踏入无穷维函数空间（如 $C([0,1])$、$L^p(\Omega)$ 或 $\mathcal{S}(\mathbb{R}^n)$），这些有限维性质不再普遍成立：
>
> 1. 借助 Hamel 基可以造出处处不连续的线性泛函，因此“存在足够多*连续*线性泛函来分离点”绝非显然；
> 2. 闭单位球不再紧致（Riesz 引理），使得直接从有界极小化序列抽取强收敛子列的路径失效；
> 3. 许多重要函数空间（如 $C^\infty(\Omega)$ 与缓增分布空间 $\mathcal{S}'(\mathbb{R}^n)$）甚至根本无法用单一范数刻画。
>
>   本章以 Zorn 引理、Baire 纲定理与 Tychonoff 定理为工具，建立线性泛函分析的四类基本结果：**Hahn–Banach 延拓与分离**（构造连续线性泛函）、**一致有界性、开映射与闭图像定理**（由完备性推出算子连续性）、**Banach–Alaoglu 与 Krein–Milman 定理**（在弱$^*$ 拓扑下恢复紧致性与极点表示），并将框架推广至局部凸与 Fréchet 空间及 Schwartz 核定理。

## 11.1 Hahn–Banach 延拓、几何分离与不连续泛函陷阱

设标量域 $\mathbb{K} \in \{\mathbb{R}, \mathbb{C}\}$。配备范数 $\|\cdot\|$ 的 $\mathbb{K}$-向量空间 $(X, \|\cdot\|)$ 若关于诱导度量 $d(x,y) = \|x - y\|$ 完备，则称为 **Banach 空间**。对赋范空间 $X, Y$，全体有界（等价于连续）线性算子构成赋范空间 $\mathcal{B}(X, Y)$，配备算子范数

$$
\|T\| \coloneqq \sup_{\|x\|_X \le 1} \|Tx\|_Y = \sup_{x \neq 0} \frac{\|Tx\|_Y}{\|x\|_X}.
$$

当 $Y$ 完备时 $\mathcal{B}(X, Y)$ 必为 Banach 空间；特别地，**拓扑对偶空间** $X^* \coloneqq \mathcal{B}(X, \mathbb{K})$ 对任意赋范空间 $X$ 恒为 Banach 空间（见习题 11.1）。令 $\mathbf{Ban}$ 表示 Banach 空间与有界线性算子（或压缩映射 $\mathbf{Ban}_1$）构成的范畴。

### 11.1.1 Hahn–Banach 分析延拓定理

在无穷维空间中，若仅在某子空间 $M \subset X$ 上构造了一个有界线性泛函 $f_0$，能否在不放大其范数的前提下将其延拓至全空间 $X$？回答这一问题需要次线性泛函的凸支配机制与 Zorn 引理（定理 1.4）。

> [!NOTE] 定义 11.1（次线性泛函与半范数）
> 设 $X$ 为实向量空间。映射 $p : X \to \mathbb{R}$ 称为**次线性泛函**（sublinear functional），若对一切 $x, y \in X$ 与 $\lambda \ge 0$ 满足：
>
> $$
> p(x + y) \le p(x) + p(y), \qquad p(\lambda x) = \lambda\, p(x).
> $$
>
>   若 $X$ 为 $\mathbb{K}$-向量空间且 $p : X \to [0, \infty)$ 满足三角不等式与绝对齐次性 $p(\alpha x) = |\alpha|\,p(x)$（$\forall \alpha \in \mathbb{K}$），则称 $p$ 为**半范数**（seminorm）。

> [!IMPORTANT] 定理 11.2（Hahn–Banach 分析延拓定理）
> 1. **实情形（次线性支配）**：设 $X$ 为实向量空间，$p : X \to \mathbb{R}$ 为次线性泛函，$M \subseteq X$ 为线性子空间。若线性泛函 $f_0 : M \to \mathbb{R}$ 满足 $f_0(x) \le p(x)$（$\forall x \in M$），则存在线性延拓 $f : X \to \mathbb{R}$ 使 $f|_M = f_0$ 且 $f(x) \le p(x)$（$\forall x \in X$）。
> 2. **复情形**（Bohnenblust–Sobczyk）：设 $X$ 为复向量空间，$p : X \to [0, \infty)$ 为半范数，$M \subseteq X$ 为复子空间。若复线性泛函 $f_0 : M \to \mathbb{C}$ 满足 $|f_0(x)| \le p(x)$（$\forall x \in M$），则存在复线性延拓 $f : X \to \mathbb{C}$ 使 $f|_M = f_0$ 且 $|f(x)| \le p(x)$（$\forall x \in X$）。

**证明.** **(1) 实情形证明**：分“单步增维”与“Zorn 超限极大化”两步。

  *第一步（单步延拓）*：设 $M \neq X$ 并任取 $x_0 \in X \setminus M$，记 $M_1 \coloneqq M \oplus \mathbb{R} x_0$。任何延拓 $f_1 : M_1 \to \mathbb{R}$ 由 $\alpha \coloneqq f_1(x_0) \in \mathbb{R}$ 唯一确定为 $f_1(y + t x_0) = f_0(y) + t\alpha$。要求对一切 $y \in M$ 与 $t \in \mathbb{R}$ 满足 $f_0(y) + t\alpha \le p(y + t x_0)$：
  
- 当 $t > 0$ 时，同除 $t$ 并以 $z = y/t \in M$ 代换，等价于 $\alpha \le p(z + x_0) - f_0(z)$（$\forall z \in M$）；
- 当 $t < 0$ 时，同除 $(-t) > 0$ 并以 $y' = y/(-t) \in M$ 代换，等价于 $f_0(y') - p(y' - x_0) \le \alpha$（$\forall y' \in M$）。

  此类 $\alpha \in \mathbb{R}$ 存在的充要条件是左端上确界不超过右端下确界。对任意 $y', z \in M$，利用 $f_0$ 线性性与 $p$ 的次可加性立得：
  
$$
\begin{aligned}
f_0(y') + f_0(z) &= f_0(y' + z) \le p(y' + z) \\
                     &= p\bigl((y' - x_0) + (z + x_0)\bigr) \le p(y' - x_0) + p(z + x_0),
\end{aligned}
$$

  移项即 $f_0(y') - p(y' - x_0) \le p(z + x_0) - f_0(z)$。故由实数确界原理（定理 1.8）存在实数 $\alpha$ 落在两者之间，单步延拓 $f_1 \le p$ 成立。

  *第二步（Zorn 引理）*：考察所有满足 $M \subseteq N \subseteq X$、$g|_M = f_0$ 且 $g \le p|_N$ 的线性延拓对 $(N, g)$ 构成的偏序集 $\mathcal{P}$，偏序规定为 $(N_1, g_1) \preceq (N_2, g_2) \iff N_1 \subseteq N_2 \text{ 且 } g_2|_{N_1} = g_1$。显然 $(M, f_0) \in \mathcal{P}$；对任意全序链 $\{(N_\gamma, g_\gamma)\}$，令 $N^* = \bigcup_\gamma N_\gamma$ 并在其上拼合定义 $g^*(x) = g_\gamma(x)$（$x \in N_\gamma$），易验 $(N^*, g^*) \in \mathcal{P}$ 为链之上界。由 Zorn 引理（定理 1.4），$\mathcal{P}$ 存在极大元 $(X_0, f)$。若 $X_0 \neq X$，第一步可严格扩张 $(X_0, f)$，矛盾。故 $X_0 = X$。

  **(2) 复情形证明**：将 $X$ 视作实向量空间，记实部 $u_0(x) \coloneqq \operatorname{Re} f_0(x)$（$x \in M$）。则 $u_0 : M \to \mathbb{R}$ 为实线性泛函且满足 $u_0(x) \le |f_0(x)| \le p(x)$，并且由复线性性知
  
$$
f_0(x) = \operatorname{Re} f_0(x) + i\operatorname{Im} f_0(x) = u_0(x) - i\, u_0(i x) \qquad (\forall x \in M).
$$

  按 (1) 将 $u_0$ 实线性延拓至全空间 $u : X \to \mathbb{R}$ 使 $u(x) \le p(x)$，再定义 $f(x) \coloneqq u(x) - i\,u(ix)$。显然 $f|_M = f_0$，实线性且满足
  
$$
f(ix) = u(ix) - i\,u(-x) = i\bigl(u(x) - i\,u(ix)\bigr) = i f(x),
$$

  故 $f$ 是 $\mathbb{C}$-线性的。最后任取 $x \in X$，选模长 $|\theta| = 1$ 的复数使 $\theta f(x) = |f(x)| \in [0, \infty)$，则
  
$$
|f(x)| = \theta f(x) = f(\theta x) = \operatorname{Re} f(\theta x) = u(\theta x) \le p(\theta x) = |\theta|\,p(x) = p(x).
$$

  证毕。 $\blacksquare$

在赋范空间中取半范数 $p(x) = \|f_0\|\cdot \|x\|$，即可得到赋范空间中最常用的四个推论。

> [!IMPORTANT] 推论 11.3（保范延拓、点分离与二次对偶等距嵌入）
> 设 $(X, \|\cdot\|)$ 为 $\mathbb{K}$-赋范空间。
>
> 1. **保范延拓**：子空间 $M \subseteq X$ 上任意 $f_0 \in M^*$ 皆可延拓为 $f \in X^*$ 且 $\|f\|_{X^*} = \|f_0\|_{M^*}$。
> 2. **支撑泛函与对偶范数公式**：对每个 $x_0 \in X \setminus \{0\}$，存在 $\varphi \in X^*$ 满足 $\|\varphi\| = 1$ 且 $\varphi(x_0) = \|x_0\|$。从而 $X^*$ 分离 $X$ 中的点，且
>
> $$
> \|x\| = \sup_{\varphi \in X^*,\, \|\varphi\| \le 1} |\varphi(x)| \qquad (\forall x \in X).
> $$
> 3. **典范嵌入 $J : X \hookrightarrow X^{**}$**：定义求值映射 $(Jx)(\varphi) \coloneqq \varphi(x)$，则 $J : X \to X^{**}$ 是线性**等距嵌入**（$\|Jx\|_{X^{**}} = \|x\|_X$）。
> 4. **到闭子空间的距离分离**：若 $M \subseteq X$ 为闭子空间且 $x_0 \notin M$，记 $d \coloneqq \operatorname{dist}(x_0, M) > 0$，则存在 $\varphi \in X^*$ 满足 $\varphi|_M = 0$、$\|\varphi\| = 1$ 且 $\varphi(x_0) = d$。

**证明.** (1) 在定理 11.2 中取 $p(x) = \|f_0\|\,\|x\|$ 即得。(2) 在一维子空间 $M = \mathbb{K} x_0$ 上定义 $f_0(\alpha x_0) = \alpha\|x_0\|$，显然 $\|f_0\| = 1$，由 (1) 保范延拓得 $\varphi$；因 $|\psi(x)| \le \|x\|$（$\|\psi\| \le 1$）且 $\varphi$ 处取等，即得对偶范数公式与 (3) 中的等距性 $\|Jx\|_{X^{**}} = \sup_{\|\varphi\|\le 1}|\varphi(x)| = \|x\|$。(4) 在 $M_1 = M \oplus \mathbb{K} x_0$ 上定义 $f_0(m + \alpha x_0) = \alpha d$，对 $\alpha \neq 0$ 有
  
$$
\|m + \alpha x_0\| = |\alpha|\,\|x_0 + \alpha^{-1} m\| \ge |\alpha|\,d = |f_0(m + \alpha x_0)|,
$$

  故 $\|f_0\| \le 1$；取 $m_k \in M$ 使 $\|x_0 - m_k\| \to d$ 知 $\|f_0\| = 1$，由 (1) 保范延拓至全空间即得所求 $\varphi$。 $\blacksquare$

### 11.1.2 Hahn–Banach 几何分离定理

Hahn–Banach 定理的几何形式即凸几何中的**超平面分离定理**。设 $U \subseteq X$ 为包含原点的凸开集（特别地，对任意 $x \in X$ 存在 $\lambda > 0$ 使 $x \in \lambda U$，称为**吸收的**）。定义其 **Minkowski 规范泛函**（gauge）

$$
p_U(x) \coloneqq \inf\{\lambda > 0 \mid x \in \lambda U\}.
$$

易验 $p_U : X \to [0, \infty)$ 是次线性泛函，且精确满足 $U = \{x \in X \mid p_U(x) < 1\}$（利用 $U$ 开性及凸性：$p_U(x) < 1 \iff \exists t \in (0,1),\, x \in tU \implies x = t(x/t) + (1-t)\cdot 0 \in U$）。

> [!IMPORTANT] 定理 11.4（Hahn–Banach 几何分离定理）
> 设 $X$ 为赋范空间（更一般地，任意 Hausdorff 局部凸空间，见定义 11.18），$A, B \subseteq X$ 为非空不相交的**凸子集**。
>
> 1. **第一几何形式**：若 $A$ 为开集，则存在非零连续线性泛函 $\varphi \in X^* \setminus \{0\}$ 与实数 $\gamma \in \mathbb{R}$，使得
>
> $$
> \operatorname{Re}\varphi(a) < \gamma \le \operatorname{Re}\varphi(b) \qquad (\forall a \in A,\; \forall b \in B).
> $$
> 2. **第二几何形式（严格分离）**：若 $A$ 闭且 $B$ 紧，则存在 $\varphi \in X^*$ 与 $\gamma_1 < \gamma_2$，使得
>
> $$
> \operatorname{Re}\varphi(a) \le \gamma_1 < \gamma_2 \le \operatorname{Re}\varphi(b) \qquad (\forall a \in A,\; \forall b \in B).
> $$

**证明.** 先证实向量空间情形（复情形只需令 $\varphi(x) = u(x) - i u(ix)$ 即由实连续泛函 $u$ 复化得到）。

  **(1)** 任选 $a_0 \in A,\, b_0 \in B$，记 $x_0 \coloneqq b_0 - a_0$ 并构造平移差集 $U \coloneqq A - B + x_0 = \{a - b + x_0 \mid a \in A, b \in B\}$。则 $U$ 是包含原点 $0$ 的凸开集；又因 $A \cap B = \emptyset$，故 $x_0 \notin U$，从而其 Minkowski 规范满足 $p_U(x_0) \ge 1$。在一维子空间 $\mathbb{R} x_0$ 上定义 $u_0(t x_0) \coloneqq t$：当 $t \ge 0$ 时 $u_0(tx_0) = t \le t p_U(x_0) = p_U(tx_0)$，当 $t < 0$ 时 $u_0(tx_0) < 0 \le p_U(tx_0)$。由定理 11.2(1) 将 $u_0$ 延拓为实线性泛函 $u : X \to \mathbb{R}$ 使 $u \le p_U$。由于 $U$ 是 $0$ 的邻域且 $u(x) < 1$（$\forall x \in U$）、$u(x) > -1$（$\forall x \in -U$），故 $u$ 在 $U \cap (-U)$ 上有界，从而 $u$ 连续。此外对一切 $a \in A, b \in B$ 有 $a - b + x_0 \in U$，故 $u(a) - u(b) + 1 = u(a - b + x_0) < 1$，即 $u(a) < u(b)$。令 $\gamma \coloneqq \inf_{b\in B} u(b)$；因 $u \neq 0$ 为非平凡线性泛函，它将开集 $A$ 映为 $\mathbb{R}$ 中的开区间，故必有 $u(a) < \gamma \le u(b)$。

  **(2)** 因 $A$ 闭、$B$ 紧且 $A \cap B = \emptyset$，由局部凸性与紧集有限子覆盖存在对称凸开邻域 $V \ni 0$ 使 $(A + V) \cap (B + V) = \emptyset$（在赋范空间中直接取半径 $r = \frac{1}{3}\operatorname{dist}(A, B) > 0$ 的开球 $V = B_r(0)$）。将 (1) 应用于凸开集 $A' = A + V$ 与凸集 $B' = B + V$，得非零 $u \in X^*$ 使 $u(a + v_1) < u(b + v_2)$ 对一切 $a \in A, b \in B, v_1, v_2 \in V$ 成立。因 $u \neq 0$ 且 $V$ 含原点开邻域，记 $\eta \coloneqq \sup_{v\in V} u(v) > 0$，立得 $u(a) + \eta \le u(b) - \eta$，从而取 $\gamma_1 = \sup_{a\in A} u(a) < \inf_{b\in B} u(b) = \gamma_2$ 完成严格分离。（有限维空间 $\mathbb{R}^n$ 中免选择公理的闭凸集投影构造证法及其凸对偶应用见卷十第 11 章。） $\blacksquare$

> [!WARNING] 无穷维陷阱：借助 Hamel 基构造处处不连续的线性泛函
> 在有限维赋范空间中，线性自动蕴含连续。然而在**任意无穷维赋范空间** $(X, \|\cdot\|)$ 上，总存在**不连续（无界）的线性泛函**。
>
>   **构造**（Hamel 基法）：由 Zorn 引理（参见例 1.5），$X$ 存在一组代数线性基（Hamel 基）$\{e_i\}_{i \in I}$，其中指标集 $I$ 无限。挑出可数子列 $\{e_{i_n}\}_{n=1}^\infty$，在基元上定义
>
> $$
> \varphi(e_{i_n}) \coloneqq n\,\|e_{i_n}\| \quad (n \ge 1), \qquad \varphi(e_i) \coloneqq 0 \quad (i \notin \{i_n\}),
> $$
>
>   再按线性性唯一延拓至全空间 $X$。显然 $\varphi$ 是严格线性的，但在单位球面上 $|\varphi(e_{i_n}/\|e_{i_n}\|)| = n \to \infty$，故 $\varphi$ 无界。其核 $\ker\varphi$ 还是一个在 $X$ 中**稠密的真超平面**（比较：连续泛函的核必闭）。
>
>   在具体函数空间中甚至无需 Zorn 引理就能遇到不连续泛函：例如在配备 $L^2$-范数的空间 $(C([0,1]), \|\cdot\|_2)$ 上，点求值泛函 $\delta_0(f) = f(0)$ 是无界的（考察细尖峰 $f_n(x) = \max(1 - nx, 0)$，有 $\delta_0(f_n) = 1$ 而 $\|f_n\|_2 = (3n)^{-1/2} \to 0$）；在 $(C^1([0,1]), \|\cdot\|_\infty)$ 上，求导泛函 $f \mapsto f'(0)$ 同样无界。

## 11.2 完备性与 Baire 纲定理的三大推论：一致有界性、开映射与闭图像

Hahn–Banach 仅需线性与范数（不要求完备性）；而接下来的三大定理则全部依赖空间**完备性**，其共同基础是第 2 章的 Baire 纲定理（定理 2.17）。

### 11.2.1 一致有界性原理（Banach–Steinhaus 定理）

> [!IMPORTANT] 定理 11.5（一致有界性原理 / Banach–Steinhaus 定理）
> 设 $X$ 为 **Banach 空间**，$Y$ 为赋范空间，$\{T_\alpha\}_{\alpha \in A} \subseteq \mathcal{B}(X, Y)$ 为一族有界线性算子。若该算子族**逐点有界**，即对每个 $x \in X$ 均有 $\sup_{\alpha \in A} \|T_\alpha x\|_Y < \infty$，则它必**一致有界**：
>
> $$
> \sup_{\alpha \in A} \|T_\alpha\|_{\mathcal{B}(X, Y)} < \infty.
> $$

**证明.** 对每个正整数 $n \ge 1$，定义集合
  
$$
\begin{aligned}
F_n &\coloneqq \bigl\{x \in X \;\big|\; \sup_{\alpha \in A} \|T_\alpha x\|_Y \le n\bigr\} \\
        &= \bigcap_{\alpha \in A} \{x \in X \mid \|T_\alpha x\|_Y \le n\}.
\end{aligned}
$$

  因每个 $T_\alpha$ 连续，$F_n$ 是闭集之交从而必为闭集。由逐点有界假设，$X = \bigcup_{n=1}^\infty F_n$。因为 $X$ 是完备度量空间，由 Baire 纲定理（定理 2.17），至少存在某个 $n_0 \ge 1$ 使 $F_{n_0}$ 的内部非空。于是存在 $x_0 \in X$ 与半径 $r > 0$ 使闭球 $\overline{B}_r(x_0) \subseteq F_{n_0}$。任取单位向量 $z \in X$（$\|z\| \le 1$），则 $x_0 + rz \in \overline{B}_r(x_0) \subseteq F_{n_0}$ 且 $x_0 \in F_{n_0}$。对任意 $\alpha \in A$，由线性性与三角不等式：
  
$$
\begin{aligned}
r\,\|T_\alpha z\|_Y &= \|T_\alpha(x_0 + r z) - T_\alpha x_0\|_Y \\
                        &\le \|T_\alpha(x_0 + rz)\|_Y + \|T_\alpha x_0\|_Y \le 2 n_0.
\end{aligned}
$$

  两边除以 $r$ 并对 $\|z\| \le 1$ 与 $\alpha \in A$ 取上确界，立得 $\sup_{\alpha \in A}\|T_\alpha\| \le 2n_0 / r < \infty$。 $\blacksquare$

> **注 11.6（定理 11.5 的典型应用：强极限有界性与发散现象）**：
  
1. **强收敛极限自动有界**：若 $T_n \in \mathcal{B}(X, Y)$（$X$ 完备）逐点收敛于 $Tx = \lim_{n\to\infty} T_n x$，则 $\{T_n x\}$ 收敛必有界，故 $\sup_n \|T_n\| < \infty$，从而 $T \in \mathcal{B}(X, Y)$ 且 $\|T\| \le \liminf_{n\to\infty}\|T_n\|$。
2. **Fourier 级数在 $C(\mathbb{T})$ 中的泛型发散**（呼应第 9 章）：考察 $N$ 阶 Fourier 部分和在原点处的求值泛函 $\Lambda_N : C(\mathbb{T}) \to \mathbb{C}$，
    
$$
\begin{aligned}
\Lambda_N(f) &\coloneqq (S_N f)(0) = \int_{-1/2}^{1/2} f(t)\, D_N(t)\,\mathrm{d} t, \\
      D_N(t) &= \frac{\sin((2N+1)\pi t)}{\sin(\pi t)}.
\end{aligned}
$$

    不难证明 $\|\Lambda_N\|_{C(\mathbb{T})^*} = \|D_N\|_{L^1(\mathbb{T})} = \frac{4}{\pi^2}\ln N + O(1) \to \infty$（见习题 11.6 数值验证）。若每个连续周期函数的 Fourier 级数都在 $0$ 点收敛，则 $\{\Lambda_N\}$ 逐点有界，与定理 11.5 矛盾。事实上，令开集 $U_k = \{f \in C(\mathbb{T}) \mid \sup_N |\Lambda_N(f)| > k\}$，上述论证结合 Baire 纲表明 $\bigcap_{k=1}^\infty U_k$ 在 $C(\mathbb{T})$ 中构成稠密 $G_\delta$ 残差集，表明**绝大多数连续函数的 Fourier 级数在原点发散**。
3. **Runge 等距插值发散**（呼应第 2.4 节）：类似地，$n + 1$ 个等距节点上的 $n$ 次 Lagrange 插值算子 $P_n : C([0,1]) \to C([0,1])$ 的算子范数（Lebesgue 常数）按 $\Lambda_n \sim \frac{2^{n+1}}{e\,n\ln n}$ 呈指数增长，故由一致有界性原理必存在连续函数 $f$ 使 $\sup_n\|P_nf\|_\infty=\infty$。

### 11.2.2 开映射定理、有界逆定理与闭图像定理

> [!IMPORTANT] 定理 11.7（Banach–Schauder 开映射定理）
> 设 $X, Y$ 均为 **Banach 空间**，$T \in \mathcal{B}(X, Y)$ 是**满射**。则 $T$ 是**开映射**（将 $X$ 中每个开集映为 $Y$ 中的开集）。等价地，存在常数 $\delta > 0$ 使 $B^Y_\delta(0) \subseteq T\bigl(B^X_1(0)\bigr)$。

**证明.** 记 $B^X_r = \{x \in X \mid \|x\| < r\}$ 与 $B^Y_r = \{y \in Y \mid \|y\| < r\}$。由线性平移与伸缩不变性，只需证明存在 $\delta > 0$ 使 $B^Y_{\delta/2} \subseteq T(B^X_1)$。分两步完成：

  **第一步（借 Baire 纲捕捉闭包内的开球）**：因 $T$ 满射且 $X = \bigcup_{n=1}^\infty B^X_n$，有 $Y = \bigcup_{n=1}^\infty \overline{T(B^X_n)}$。由于 $Y$ 完备，Baire 纲定理（定理 2.17）保证存在某 $n_0$ 使闭集 $\overline{T(B^X_{n_0})}$ 含有一个非空开球 $B^Y_\varepsilon(y_0)$。由缩放不变性（同除 $n_0$），不妨设 $B^Y_\delta(z_0) \subseteq \overline{T(B^X_1)}$（其中 $\delta = \varepsilon/n_0,\, z_0 = y_0/n_0$）。因 $T(B^X_1)$ 关于原点对称且凸，其闭包亦然：对任意 $w \in B^Y_\delta(0)$，既有 $z_0 + w \in B^Y_\delta(z_0) \subseteq \overline{T(B^X_1)}$，又有 $-z_0 \in -\overline{T(B^X_1)} = \overline{T(B^X_1)}$，取凸中点即得
  
$$
\frac{w}{2} = \frac{1}{2}(z_0 + w) + \frac{1}{2}(-z_0) \in \overline{T(B^X_1)}.
$$

  将 $\delta/2$ 重记为 $\delta > 0$，我们已得到核心先验包含关系：
  
$$
B^Y_{r\delta} \subseteq \overline{T(B^X_r)} \qquad (\forall r > 0). \tag{11.1}
$$

  **第二步（借 $X$ 完备性消去闭包）**：任取 $y \in B^Y_{\delta/2}$。在式 (11.1) 中取 $r = 1/2$ 得 $y \in \overline{T(B^X_{1/2})}$，故存在 $x_1 \in B^X_{1/2}$ 满足 $\|y - T x_1\| < \delta/4$。数学归纳地，若已选定 $x_1, \dots, x_k$ 使 $x_j \in B^X_{2^{-j}}$ 且残差 $r_k \coloneqq y - \sum_{j=1}^k T x_j \in B^Y_{\delta 2^{-(k+1)}}$，则在式 (11.1) 中取 $r = 2^{-(k+1)}$ 得 $r_k \in \overline{T(B^X_{2^{-(k+1)}})}$, 从而存在 $x_{k+1} \in B^X_{2^{-(k+1)}}$ 使
  
$$
\Bigl\|y - \sum_{j=1}^{k+1} T x_j\Bigr\| = \|r_k - T x_{k+1}\| < \delta\, 2^{-(k+2)}.
$$

  因为绝对级数 $\sum_{k=1}^\infty \|x_k\|_X < \sum_{k=1}^\infty 2^{-k} = 1$ 且 $X$ 是 Banach 空间，级数 $x \coloneqq \sum_{k=1}^\infty x_k$ 在 $X$ 中收敛，且 $\|x\|_X \le \sum_{k=1}^\infty \|x_k\|_X < 1$（即 $x \in B^X_1$）。最后由 $T$ 连续性：
  
$$
T x = \lim_{N \to \infty} \sum_{k=1}^N T x_k = y.
$$

  于是 $B^Y_{\delta/2} \subseteq T(B^X_1)$，证毕。 $\blacksquare$

> [!IMPORTANT] 推论 11.8（Banach 有界逆定理与等价范数判准）
> 1. 设 $X, Y$ 为 Banach 空间，$T \in \mathcal{B}(X, Y)$ 为**双射**，则其逆算子自动有界：$T^{-1} \in \mathcal{B}(Y, X)$。
> 2. 若向量空间 $X$ 上两个范数 $\|\cdot\|_1, \|\cdot\|_2$ 均使 $X$ 完备，且存在 $C > 0$ 使 $\|x\|_1 \le C\|x\|_2$（$\forall x \in X$），则两范数必等价（存在 $c > 0$ 使 $c\|x\|_2 \le \|x\|_1$）。

**证明.** (1) 由开映射定理，$T$ 将开集映为开集，等价于 $(T^{-1})^{-1}(U)$ 对一切开集 $U \subseteq X$ 皆开，即 $T^{-1}$ 连续。(2) 对恒等双射 $\mathrm{id} : (X, \|\cdot\|_2) \to (X, \|\cdot\|_1)$ 应用 (1) 立得。 $\blacksquare$

> [!IMPORTANT] 定理 11.9（闭图像定理）
> 设 $X, Y$ 为 **Banach 空间**，$T : X \to Y$ 为线性映射。则 $T \in \mathcal{B}(X, Y)$，当且仅当其图像
>
> $$
> \Gamma(T) \coloneqq \{(x, Tx) \mid x \in X\} \subseteq X \times Y
> $$
>
>   是乘积空间 $X \times Y$（赋予范数 $\|(x,y)\| = \|x\|_X + \|y\|_Y$）中的**闭子空间**。等价地：只要 $x_n \to x$（在 $X$ 中）且 $T x_n \to y$（在 $Y$ 中），就有 $y = Tx$。

**证明.** 必要性显然：若 $T$ 连续且 $x_n \to x,\, Tx_n \to y$，则 $y = \lim Tx_n = Tx$。下证充分性：若 $\Gamma(T)$ 在完备空间 $X \times Y$ 中闭，则 $\Gamma(T)$ 自身是 Banach 空间。考察两个典范坐标投影 $\pi_1(x, Tx) = x$ 与 $\pi_2(x, Tx) = Tx$。二者皆满足 $\|\pi_1(x, Tx)\|_X \le \|x\|_X + \|Tx\|_Y$、$\|\pi_2(x, Tx)\|_Y \le \|x\|_X + \|Tx\|_Y$，故均有界；且 $\pi_1 : \Gamma(T) \to X$ 是**线性双射**。由有界逆定理（推论 11.8(1)），$\pi_1^{-1} : X \to \Gamma(T)$ 有界。因此复合映射 $T = \pi_2 \circ \pi_1^{-1} \in \mathcal{B}(X, Y)$ 必有界。 $\blacksquare$

闭图像定理的实用之处在于**允许预先假定像序列收敛**：直接验证连续性需证明“$x_n \to x \implies Tx_n$ 收敛且收敛于 $Tx$”，而闭图像定理只需在假定 $Tx_n \to y$ 的前提下校验 $y = Tx$（通常只需在稠密对偶族上检验配对）。反过来，若某处处定义的线性算子无界，它的图像必然不闭——这正是第 12 章无界闭算子（如微分算子）**不可能定义在全 Hilbert 空间上**的深层原因（参见习题 11.2 的 Hellinger–Toeplitz 定理）。

在求解线性算子方程 $Tx = y$ 与对偶方程 $T^* \psi = \varphi$ 时，值域是否闭是决定可解性的关键障碍。设 $T \in \mathcal{B}(X, Y)$，定义其 **Banach 共轭（对偶）算子** $T^* \in \mathcal{B}(Y^*, X^*)$ 为 $(T^* \psi)(x) \coloneqq \psi(Tx)$（满足 $\|T^*\| = \|T\|$）；对子集 $M \subseteq X$ 与 $N \subseteq X^*$，定义零化子 $M^\perp \coloneqq \{\varphi \in X^* \mid \varphi|_M = 0\}$ 与前零化子 ${}^\perp N \coloneqq \{x \in X \mid \varphi(x) = 0,\; \forall \varphi \in N\}$。

> [!IMPORTANT] 定理 11.10（Banach 闭值域定理（Closed Range Theorem））
> 设 $X, Y$ 为 Banach 空间，$T \in \mathcal{B}(X, Y)$。则以下四条等价：
>
> 1. 值域 $\operatorname{ran}(T)$ 在 $Y$ 中闭；
> 2. 共轭值域 $\operatorname{ran}(T^*)$ 在 $X^*$ 中闭；
> 3. $\operatorname{ran}(T) = {}^\perp(\ker T^*)$（即方程 $Tx = y$ 有解 $\iff$ 对一切 $\psi \in \ker T^*$ 有 $\psi(y) = 0$）；
> 4. $\operatorname{ran}(T^*) = (\ker T)^\perp$（即方程 $T^* \psi = \varphi$ 有解 $\iff$ 对一切 $x \in \ker T$ 有 $\varphi(x) = 0$）。
>
>   （本定理对 Banach 空间之间稠定闭算子同样成立，是第 12 章 Fredholm 择一性与第 16 章椭圆边值可解性的直接基础。）

**证明.** 由 Hahn–Banach 距离分离推论 11.3(4) 易验 $\overline{\operatorname{ran}(T)} = {}^\perp(\ker T^*)$ 恒成立，故 (i) $\Leftrightarrow$ (iii) 立见；同时恒有 $\operatorname{ran}(T^*) \subseteq (\ker T)^\perp$，而 $(\ker T)^\perp$ 必在 $X^*$ 中闭，故 (iv) $\Rightarrow$ (ii) 亦立见。

  **(i) $\Rightarrow$ (iv)**：设 $R \coloneqq \operatorname{ran}(T)$ 在 $Y$ 中闭，从而 $R$ 为 Banach 空间。对满射 $T : X \to R$ 施用开映射定理 11.7，存在常数 $c > 0$ 使每个 $y \in R$ 皆有原像 $x \in X$ 满足 $Tx = y$ 与 $\|x\|_X \le c\|y\|_Y$。任取 $\varphi \in (\ker T)^\perp$，在 $R$ 上定义线性泛函 $\psi_0(Tx) \coloneqq \varphi(x)$（若 $Tx_1 = Tx_2$ 则 $x_1 - x_2 \in \ker T$，故 $\varphi(x_1) = \varphi(x_2)$，良定义）。对任意 $y \in R$ 取上述原像 $x$，得 $|\psi_0(y)| = |\varphi(x)| \le c\|\varphi\|_{X^*}\|y\|_Y$，故 $\psi_0 \in R^*$。由 Hahn–Banach 推论 11.3(1) 将 $\psi_0$ 延拓为 $\psi \in Y^*$，则 $(T^*\psi)(x) = \psi(Tx) = \varphi(x)$，即 $\varphi = T^* \psi \in \operatorname{ran}(T^*)$。

  **(ii) $\Rightarrow$ (i)**：令闭子空间 $Z \coloneqq \overline{\operatorname{ran}(T)} \subseteq Y$，考察满稠密算子 $T_0 : X \to Z$（$T_0 x = Tx$）。由 Hahn–Banach 延拓知 $\operatorname{ran}(T_0^*) = \operatorname{ran}(T^*)$ 在 $X^*$ 中闭，且因 $\operatorname{ran}(T_0)$ 在 $Z$ 中稠密故 $T_0^* : Z^* \to \operatorname{ran}(T_0^*)$ 为双射。由有界逆定理（推论 11.8(1)），存在 $c > 0$ 使 $\|T_0^* \psi\|_{X^*} \ge c\|\psi\|_{Z^*}$（$\forall \psi \in Z^*$）。断言闭球 $B^Z_c(0) \subseteq \overline{T_0(B^X_1(0))}$：若存在 $z_0 \in B^Z_c(0) \setminus \overline{T_0(B^X_1(0))}$，由严格几何分离定理 11.4(2) 存在 $\psi \in Z^*$ 使 $\|T_0^*\psi\|_{X^*} = \sup_{x \in B^X_1} \operatorname{Re}\psi(T_0 x) < \operatorname{Re}\psi(z_0) \le c\|\psi\|_{Z^*}$，矛盾。最后复用开映射定理 11.7 证明第二步的完备性级数消闭包论证，得 $B^Z_{c/2}(0) \subseteq T_0(B^X_1(0))$，故 $\operatorname{ran}(T) = Z$ 闭。 $\blacksquare$

## 11.3 弱拓扑、弱$^*$ 紧性、极点与局部凸/Fréchet 空间

在无穷维 Banach 空间中，闭单位球 $B_X = \{x \in X \mid \|x\| \le 1\}$ 在范数拓扑下绝不紧致（否则有限 $1/2$-网将迫使 $X$ 有限维）。为了在变分法与 PDE 弱解构造（第 15–16 章）中重新获得紧致性，分析学家放粗拓扑——这就是**弱拓扑**与**弱$^*$ 拓扑**。

### 11.3.1 弱拓扑、弱$^*$ 拓扑与 Banach–Alaoglu 定理

> [!NOTE] 定义 11.11（弱拓扑与弱$^*$ 拓扑）
> 设 $X$ 为赋范空间。
>
> 1. $X$ 上的**弱拓扑**（weak topology） $\sigma(X, X^*)$ 是使全部 $\varphi \in X^*$ 保持连续的最粗拓扑（初拓扑）。网 $(x_\alpha)$ 弱收敛于 $x$（记 $x_\alpha \rightharpoonup x$），当且仅当 $\varphi(x_\alpha) \to \varphi(x)$（$\forall \varphi \in X^*$）。
> 2. 对偶空间 $X^*$ 上的**弱$^*$ 拓扑**（weak$^*$ topology） $\sigma(X^*, X)$ 是使全部求值映射 $Jx : \varphi \mapsto \varphi(x)$（$x \in X$）保持连续的最粗拓扑。网 $(\varphi_\alpha)$ 弱$^*$ 收敛于 $\varphi$（记 $\varphi_\alpha \stackrel{*}{\rightharpoonup} \varphi$），当且仅当 $\varphi_\alpha(x) \to \varphi(x)$（$\forall x \in X$）。

由推论 11.3(2)，$X^*$ 分离 $X$ 的点，故 $\sigma(X, X^*)$ 与 $\sigma(X^*, X)$ 皆为 Hausdorff 拓扑，当 $X$ 是无穷维 Banach 空间时，二者在各自的整个空间上均**不可度量化**。若只要求 $X$ 为无穷维赋范空间，则弱$^*$ 拓扑可能可度量化，例如 $X=c_{00}$ 时，它就是 $X^*$ 上逐坐标收敛的拓扑。然而对**凸集**而言，严格几何分离定理 11.4(2) 立即给出 **Mazur 引理**：*凸子集 $C \subseteq X$ 在范数拓扑下闭，当且仅当它在弱拓扑 $\sigma(X, X^*)$ 下闭*。因此只要 $x_n \rightharpoonup x$，必存在有限凸组合列 $y_k \in \operatorname{conv}\{x_n \mid n \ge k\}$ 在**范数意义下强收敛**于 $x$。

借助第 2 章的 Tychonoff 乘积紧致性定理（定理 2.12），可以简明地证明对偶闭单位球的弱$^*$ 紧致性：

> [!IMPORTANT] 定理 11.12（Banach–Alaoglu 弱$^*$ 紧致性定理）
> 对任意赋范空间 $X$，其对偶空间的闭单位球
>
> $$
> B_{X^*} \coloneqq \{\varphi \in X^* \mid \|\varphi\|_{X^*} \le 1\}
> $$
>
>   在弱$^*$ 拓扑 $\sigma(X^*, X)$ 下必为**紧致 Hausdorff 空间**。特别地，若 $X$ 可分，则 $(B_{X^*}, \sigma(X^*, X))$ 可度量化，从而每个有界泛函列都有弱$^*$ 收敛子列。

**证明.** 对每个 $x \in X$，记标量域中的紧闭圆盘（或闭区间）$D_x \coloneqq \{\lambda \in \mathbb{K} \mid |\lambda| \le \|x\|\}$。由 Tychonoff 定理（定理 2.12），配备乘积拓扑的笛卡尔积
  
$$
P \coloneqq \prod_{x \in X} D_x
$$

  是紧致 Hausdorff 空间。构造映射 $\Phi : B_{X^*} \to P$ 为 $\Phi(\varphi) \coloneqq (\varphi(x))_{x \in X}$。因 $\|\varphi\| \le 1 \Rightarrow |\varphi(x)| \le \|x\|$，映射良定义且显然单射；再比较初拓扑定义，网 $\varphi_\alpha \stackrel{*}{\rightharpoonup} \varphi \iff \forall x \in X,\, \varphi_\alpha(x) \to \varphi(x) \iff \Phi(\varphi_\alpha) \to \Phi(\varphi)$（乘积拓扑中），故 $\Phi$ 是 $B_{X^*}$ 到其像 $\Phi(B_{X^*})$ 的**同胚**。

  最后验证 $\Phi(B_{X^*})$ 在 $P$ 中闭：一个元素 $f = (f_x)_{x\in X} \in P$ 属于 $\Phi(B_{X^*})$，当且仅当它保持一切线性组合，即
  
$$
\begin{gathered}
\Phi(B_{X^*}) = \bigcap_{x, y \in X,\; \alpha, \beta \in \mathbb{K}}
      \bigl\{f \in P \;\big|\; f_{\alpha x + \beta y} - \alpha f_x - \beta f_y = 0\bigr\}.
\end{gathered}
$$

  由于每个坐标投影 $f \mapsto f_z$ 在乘积拓扑下连续，右端是闭集之交，故 $\Phi(B_{X^*})$ 为紧空间 $P$ 的闭子集，从而紧致。经由同胚 $\Phi^{-1}$，$(B_{X^*}, \sigma(X^*, X))$ 紧致。若 $X$ 可分并取稠密子列 $\{x_k\} \subseteq B_X$，度量 $d(\varphi, \psi) = \sum_{k=1}^\infty 2^{-k}|\varphi(x_k) - \psi(x_k)|$ 在紧集 $B_{X^*}$ 上诱导更粗的 Hausdorff 拓扑，故与弱$^*$ 拓扑同胚（见习题 2.1）。 $\blacksquare$

### 11.3.2 自反空间、Goldstine 稠密性与 Kakutani 判准

> [!NOTE] 定义 11.13（自反空间）
> 称 Banach 空间 $X$ 为**自反的**（reflexive），若推论 11.3(3) 中的典范等距嵌入 $J : X \hookrightarrow X^{**}$ 是**满射**（即 $J(X) = X^{**}$）。

所有 Hilbert 空间（第 12 章）以及 $L^p(\Omega)$、$\ell^p$（$1 < p < \infty$，第 6 章）皆为自反空间；相反，$c_0$、$\ell^1$、$L^1([0,1])$、$L^\infty([0,1])$ 与 $C([0,1])$ 均**非自反**。自反性精确等价于原空间闭单位球的弱紧性：

> [!IMPORTANT] 定理 11.14（Goldstine 定理与 Kakutani 弱紧判准）
> 设 $X$ 为 Banach 空间。
>
> 1. **Goldstine 定理**：典范像 $J(B_X)$ 在二次对偶闭单位球 $B_{X^{**}}$ 中关于弱$^*$ 拓扑 $\sigma(X^{**}, X^*)$ 稠密。
> 2. **Kakutani 定理**：$X$ 是自反的，当且仅当闭单位球 $B_X$ 在弱拓扑 $\sigma(X, X^*)$ 下紧致。

**证明.** **(1)** 记 $K \coloneqq \overline{J(B_X)}^{\sigma(X^{**}, X^*)} \subseteq B_{X^{**}}$。反证：若存在 $\Lambda \in B_{X^{**}} \setminus K$，注意到配备弱$^*$ 拓扑的局部凸空间 $(X^{**}, \sigma(X^{**}, X^*))$ 的连续对偶恰为 $X^*$（通过 $\Lambda \mapsto \Lambda(\varphi)$），而 $K$ 凸闭、$\{\Lambda\}$ 紧，由严格几何分离定理 11.4(2) 存在 $\varphi \in X^*$ 与 $c \in \mathbb{R}$ 满足
  
$$
\begin{aligned}
\sup_{x \in B_X} \operatorname{Re} \varphi(x)
    &= \sup_{x \in B_X} \operatorname{Re} (Jx)(\varphi) \\
    &\le c < \operatorname{Re}\Lambda(\varphi).
\end{aligned}
$$

  然而左端恰好等于 $\|\varphi\|_{X^*}$（对 $\varphi(x)$ 旋转相位即见），右端满足 $\operatorname{Re}\Lambda(\varphi) \le |\Lambda(\varphi)| \le \|\Lambda\|_{X^{**}}\|\varphi\|_{X^*} \le \|\varphi\|_{X^*}$，矛盾。故 $K = B_{X^{**}}$。

  **(2)** 映射 $J : (X, \sigma(X, X^*)) \to (J(X), \sigma(X^{**}, X^*))$ 由定义即为同胚。若 $X$ 自反，则 $J(B_X) = B_{X^{**}}$，由 Banach–Alaoglu 定理 11.12 知 $B_{X^{**}}$ 弱$^*$ 紧，故 $B_X$ 弱紧。反之若 $B_X$ 弱紧，则 $J(B_X)$ 是 Hausdorff 空间 $(X^{**}, \sigma(X^{**}, X^*))$ 的紧子集从而必为弱$^*$ 闭集；结合 (1) 的 Goldstine 稠密性立得 $J(B_X) = B_{X^{**}}$，按伸缩性即 $J(X) = X^{**}$。 $\blacksquare$

虽然一般无穷维空间上的弱拓扑不可度量化（在一般拓扑空间中紧致性与序列紧致性并不等价，见第 2 章命题 2.14），但在 Banach 空间的弱拓扑中，两者精确重合——这正是变分法与 PDE 弱解构造（第 15 章）抽取弱收敛子列的理论依据：

> [!IMPORTANT] 定理 11.15（Eberlein–Šmulian 定理）
> 设 $X$ 为 Banach 空间，$A \subseteq X$。以下三条等价：
>
> 1. $A$ 是**弱相对紧的**（其弱闭包 $\overline{A}^w$ 在 $(X, \sigma(X, X^*))$ 中紧致）；
> 2. $A$ 是**弱相对序列紧的**（$A$ 中任意序列均有在 $X$ 中弱收敛的子列）；
> 3. $A$ 是**弱相对可数紧的**（$A$ 中任意序列在 $(X, \sigma(X, X^*))$ 中均有聚点）。
>
>   特别地，集合 $K \subseteq X$ 弱紧当且仅当它弱序列紧；结合 Kakutani 定理 11.14(2)，**在任意自反 Banach 空间中，每个有界序列必存在弱收敛子列**。

**证明.** **(i) $\Rightarrow$ (ii)（完整证明）**：设 $\overline{A}^w$ 弱紧，任取序列 $(x_n)_{n=1}^\infty \subseteq A$。考虑闭线性张成 $Y \coloneqq \overline{\operatorname{span}}\{x_n \mid n \ge 1\} \subseteq X$，则 $Y$ 是**可分** Banach 空间。由 Mazur 引理，$Y$ 亦弱闭，故 $K \coloneqq \overline{A}^w \cap Y$ 是 $(X, \sigma(X, X^*))$ 中的弱紧子集；再由 Hahn–Banach 延拓知限制拓扑 $\sigma(X, X^*)|_Y$ 恰等于 $\sigma(Y, Y^*)$，从而 $K$ 在 $(Y, \sigma(Y, Y^*))$ 中紧致且 $(x_n) \subseteq K$。又因对每个 $\varphi \in Y^*$，连续函数 $|\varphi|$ 在紧集 $K$ 上有界，由一致有界性原理（定理 11.5）知 $K$ 必范数有界：$M \coloneqq \sup_{u \in K}\|u\| < \infty$。

  因 $Y$ 可分，取 $Y$ 的可数稠密子集 $\{y_m\}_{m=1}^\infty$。对每个 $m \ge 1$，由推论 11.3(2) 选 $\varphi_m \in Y^*$ 满足 $\|\varphi_m\|_{Y^*} = 1$ 且 $\varphi_m(y_m) = \|y_m\|$。断言可数族 $\{\varphi_m\}$ 分离 $Y$ 的点：若 $u \in Y$ 使 $\varphi_m(u) = 0$（$\forall m$），对任意 $\varepsilon > 0$ 取 $y_m$ 使 $\|u - y_m\| < \varepsilon$，则 $\|y_m\| = \varphi_m(y_m) = \varphi_m(y_m - u) \le \varepsilon$，从而 $\|u\| < 2\varepsilon$，迫使 $u = 0$。据此在 $Y$ 上定义度量
  
$$
d(u, v) \coloneqq \sum_{m=1}^{\infty} 2^{-m}\,|\varphi_m(u - v)|.
$$

  在有界集 $K$ 上，余项 $\sum_{m > N} 2^{-m}|\varphi_m(u - v)| \le 2M \cdot 2^{-N}$ 一致趋于 $0$，且每项 $\varphi_m$ 弱连续，故恒等双射 $\mathrm{id} : (K, \sigma(Y, Y^*)) \to (K, d)$ 连续。从紧空间到 Hausdorff 空间的连续双射必为同胚（习题 2.1），故 $(K, \sigma(Y, Y^*))$ 是紧致度量空间，从而序列 $(x_n) \subseteq K$ 必含弱收敛子列。

  **(ii) $\Rightarrow$ (iii)** 显然。
  **(iii) $\Rightarrow$ (i)（证明骨架）**：若 $A$ 弱相对可数紧，则每个 $\varphi \in X^*$ 在 $A$ 上有界，由一致有界性原理知 $A$ 范数有界，故由 Banach–Alaoglu 定理 11.12，其弱$^*$ 闭包 $K^{**} \coloneqq \overline{J(A)}^{\sigma(X^{**}, X^*)} \subseteq X^{**}$ 弱$^*$ 紧。只需证明 $K^{**} \subseteq J(X)$：任取 $\Lambda \in K^{**}$，令 $E_0=\{0\}$。已知有限维子空间 $E_{n-1}\subseteq X^*$ 后，由弱$^*$ 闭包的定义及有限维空间上范数的等价性，取 $x_n\in A$ 使

$$
\sup_{\varphi\in B_{E_{n-1}}}|(\Lambda-Jx_n)(\varphi)|\le 1/n.
$$

  再令 $F_n=\operatorname{span}\{\Lambda,Jx_1,\ldots,Jx_n\}$。由 $F_n$ 的单位球面紧，可选有限个 $\varphi\in B_{X^*}$，使每个单位向量 $\Psi\in F_n$ 都对其中某个 $\varphi$ 满足 $|\Psi(\varphi)|>1/2$。将这些泛函加入 $E_{n-1}$ 并取线性张成得到 $E_n$，则

$$
\|\Psi\|\le 2\sup_{\varphi\in B_{E_n}}|\Psi(\varphi)|\qquad(\Psi\in F_n).
$$

  由 (iii)，$(x_n)$ 有弱聚点 $x\in X$，故 $\Lambda-Jx$ 在每个 $E_n$ 上均为零。又 $\overline{\operatorname{span}}\{x_n\}$ 弱闭，故含 $x$，从而 $\Lambda-Jx\in\overline{\bigcup_n F_n}$。上式将右端的 $B_{E_n}$ 换为 $\bigcup_n B_{E_n}$ 后可由连续性延拓到此闭包，故 $\|\Lambda-Jx\|=0$。于是 $J^{-1}(K^{**}) = \overline{A}^w$ 弱紧。 $\blacksquare$

怎样不直接计算 $X^{**}$ 就能判定一个 Banach 空间自反？下面的几何定理揭示：单位球的定量严格圆润性自动蕴含自反性，它与第 6 章 Clarkson 不等式（定理 6.10）联手给出了 $L^p$（$1 < p < \infty$）自反性的纯几何证明。

> [!NOTE] 定义 11.16（一致凸 Banach 空间）
> 称 Banach 空间 $(X, \|\cdot\|)$ 为**一致凸的**（uniformly convex），若对任意 $\varepsilon \in (0, 2]$，其凸性模严格为正：
>
> $$
> \delta(\varepsilon) \coloneqq \inf\left\{1 - \left\|\frac{x + y}{2}\right\| \;\middle|\;
>       \|x\| \le 1,\; \|y\| \le 1,\; \|x - y\| \ge \varepsilon\right\} > 0.
> $$

> [!IMPORTANT] 定理 11.17（Milman–Pettis 定理）
> 任意一致凸 Banach 空间 $X$ 必为**自反空间**。

**证明.** 任取 $\Lambda \in X^{**}$ 满足 $\|\Lambda\|_{X^{**}} = 1$，须证 $\Lambda \in J(X)$。因 $J : X \hookrightarrow X^{**}$ 为等距嵌入且 $X$ 完备，像集 $J(X)$ 在 $X^{**}$ 中范数闭；故只需对任意给定 $\varepsilon \in (0, 2]$，找到 $x_0 \in B_X$ 使 $\|\Lambda - J x_0\|_{X^{**}} \le \varepsilon$。

  记 $\delta \coloneqq \delta(\varepsilon) > 0$。由 $\|\Lambda\|_{X^{**}} = 1$，选定 $\varphi \in X^*$ 使 $\|\varphi\|_{X^*} = 1$ 且 $\operatorname{Re}\Lambda(\varphi) > 1 - \delta$。考察 $\Lambda$ 的弱$^*$ 开邻域
  
$$
V \coloneqq \bigl\{\Psi \in X^{**} \;\big|\; \operatorname{Re}\Psi(\varphi) > 1 - \delta\bigr\}.
$$

  由 Goldstine 定理 11.14(1)，$J(B_X)$ 在 $B_{X^{**}}$ 中弱$^*$ 稠密，故 $V \cap J(B_X)$ 非空。任取 $x_0 \in B_X$ 使 $J x_0 \in V$。对**任意** $x \in B_X$ 满足 $J x \in V$，均有 $\operatorname{Re}\varphi(x) > 1 - \delta$ 与 $\operatorname{Re}\varphi(x_0) > 1 - \delta$，从而
  
$$
\left\|\frac{x + x_0}{2}\right\|_X
    \ge \operatorname{Re}\varphi\!\left(\frac{x + x_0}{2}\right) > 1 - \delta = 1 - \delta(\varepsilon).
$$

  由一致凸性定义 11.16，立得 $\|x - x_0\|_X < \varepsilon$，即 $V \cap J(B_X) \subseteq J x_0 + \varepsilon B_{X^{**}}$。由于 $V$ 是弱$^*$ 开集而 $J(B_X)$ 在 $B_{X^{**}}$ 中弱$^*$ 稠密，必有 $\Lambda \in V \cap B_{X^{**}} \subseteq \overline{V \cap J(B_X)}^{\sigma(X^{**}, X^*)}$；又由 Banach–Alaoglu 定理 11.12，平移闭球 $J x_0 + \varepsilon B_{X^{**}}$ 弱$^*$ 紧从而弱$^*$ 闭，故
  
$$
\Lambda \in \overline{V \cap J(B_X)}^{\sigma(X^{**}, X^*)} \subseteq J x_0 + \varepsilon B_{X^{**}},
$$

  亦即 $\|\Lambda - J x_0\|_{X^{**}} \le \varepsilon$。由 $\varepsilon$ 任意性得 $\Lambda \in J(X)$，证毕。 $\blacksquare$

 （一致凸空间同时满足 **Radon–Riesz 性质**：若 $x_n \rightharpoonup x$ 且 $\|x_n\| \to \|x\|$，则必有强收敛 $\|x_n - x\| \to 0$，这也是变分法中由弱收敛升级为强收敛的常用途径。）

### 11.3.3 局部凸空间、Fréchet 空间、Krein–Milman 与 Schwartz 核定理

对于 $C^\infty(\Omega)$ 或快速下降函数空间 $\mathcal{S}(\mathbb{R}^n)$（第 9 章），我们不再有单一范数，而是有一族半范数刻画各阶导数与权衰减。

> [!NOTE] 定义 11.18（局部凸空间与 Fréchet 空间）
> 设 $X$ 为 $\mathbb{K}$-向量空间，$\{p_\alpha\}_{\alpha \in A}$ 为 $X$ 上一族**分离点的半范数**（即 $\bigcap_{\alpha\in A}\ker p_\alpha=\{0\}$）。由全体有限交半范数球 $V_{\alpha_1,\dots,\alpha_m;\,\varepsilon} = \{x \in X \mid \max_{1\le j\le m} p_{\alpha_j}(x) < \varepsilon\}$ 作为原点邻域基生成的拓扑使 $X$ 成为 Hausdorff **局部凸拓扑向量空间**（LCS）（同时构成第 2.1 节的一致空间）。若半范数族可数 $\{p_k\}_{k=1}^\infty$ 且 $X$ 关于诱导平移不变度量
>
> $$
> d(x, y) \coloneqq \sum_{k=1}^\infty 2^{-k} \frac{p_k(x - y)}{1 + p_k(x - y)}
> $$
>
>   完备，则称 $X$ 为 **Fréchet 空间**。

经典 Fréchet 空间范例包括：(i) 配备紧集穷竭半范数 $p_{K, m}(f) = \sup_{x \in K,\, |\alpha|\le m}|\partial^\alpha f(x)|$ 的光滑函数空间 $C^\infty(\Omega)$；(ii) 配备半范数族 $\|f\|_{N, M} = \sup_{x\in\mathbb{R}^n,\, |\alpha|\le M} \langle x\rangle^N |\partial^\alpha f(x)|$（等价于 $\bigcap_{N,M \ge 0} \langle x\rangle^{-N} H^M(\mathbb{R}^n)$）的 Schwartz 空间 $\mathcal{S}(\mathbb{R}^n)$。

在任意 Hausdorff 局部凸空间中，严格几何分离定理 11.4(2) 依旧成立，由此可得紧致凸集的极点表示定理——**Krein–Milman 定理**：

> [!NOTE] 定义 11.19（极子集、面与极点）
> 设 $K$ 为向量空间 $X$ 中的凸集。非空子集 $F \subseteq K$ 称为 $K$ 的**极子集**（extreme subset），若对一切 $x, y \in K$ 与 $t \in (0, 1)$，只要 $t x + (1-t)y \in F$ 就必有 $x, y \in F$；若极子集 $F$ 本身也是凸集，则称其为 $K$ 的一个**面**（face）。若单点集 $\{e\}$ 是 $K$ 的极子集，即 $e$ 不落在 $K$ 中任何非退化开线段内部，则称 $e$ 为 $K$ 的**极点**（extreme point），全体极点记为 $\operatorname{ext}(K)$。

> [!IMPORTANT] 定理 11.20（Krein–Milman 极点定理）
> 设 $X$ 为 Hausdorff 局部凸空间，$K \subseteq X$ 为非空**紧致凸子集**。则 $\operatorname{ext}(K) \neq \emptyset$，且 $K$ 等于其全体极点凸包的闭包：
>
> $$
> K = \overline{\operatorname{conv}}\bigl(\operatorname{ext}(K)\bigr).
> $$

**证明.** **第一步：证 $K$ 的任意非空紧极子集 $F$ 必含 $K$ 的一个极点。**
  考虑由 $K$ 的全部含于 $F$ 的非空紧极子集构成的族 $\mathcal{E}$，赋予**反向包含**偏序（$E_1 \preceq E_2 \iff E_2 \subseteq E_1$）。显然 $F \in \mathcal{E}$。对任意全序链 $\mathcal{C} \subseteq \mathcal{E}$，由于其成员皆为紧空间 $F$ 的非空闭子集且满足有限交性质（命题 2.11(ii)），交集 $E^* \coloneqq \bigcap_{E\in\mathcal{C}} E$ 非空且紧；易验极子集之交仍为极子集，故 $E^* \in \mathcal{E}$ 是链之上界。由 Zorn 引理（定理 1.4），$\mathcal{E}$ 存在关于包含关系的极小元 $F_0$，即 $\mathcal{E}$ 中不存在严格真含于 $F_0$ 的成员。

  断言 $F_0$ 必为单点集。反证：若存在 $x_1 \neq x_2 \in F_0$，因 $X$ 为 Hausdorff 局部凸空间，由严格分离定理 11.4(2) 存在 $\varphi \in X^*$ 使 $\operatorname{Re}\varphi(x_1) < \operatorname{Re}\varphi(x_2)$。记实连续函数 $u \coloneqq \operatorname{Re}\varphi$ 在紧集 $F_0$ 上的最大值 $M \coloneqq \max_{z \in F_0} u(z)$，令支撑切片
  
$$
F_1 \coloneqq \{z \in F_0 \mid u(z) = M\}.
$$

  显然 $F_1$ 非空、紧致，且因 $u(x_1) < u(x_2) \le M$ 故 $x_1 \notin F_1$，即 $F_1 \subsetneq F_0$。更关键地，$F_1$ 是 $K$ 的极子集：若 $x, y \in K,\, t\in(0,1)$ 且 $tx + (1-t)y \in F_1 \subseteq F_0$，先由 $F_0$ 是极子集知 $x, y \in F_0$，于是 $u(x), u(y) \le M$；又 $t u(x) + (1-t)u(y) = u(tx+(1-t)y) = M$，迫使 $u(x) = u(y) = M$，即 $x, y \in F_1$。这与 $F_0$ 的极小性矛盾。故 $F_0 = \{e\}$，且 $e \in \operatorname{ext}(K) \cap F$。

  **第二步：证 $C \coloneqq \overline{\operatorname{conv}}(\operatorname{ext}(K)) = K$。**
  因 $K$ 闭凸且 $\operatorname{ext}(K) \subseteq K$，故 $C \subseteq K$。反证：若存在 $z_0 \in K \setminus C$，由于 $C$ 闭凸、$\{z_0\}$ 紧，由严格分离定理 11.4(2) 存在 $\psi \in X^*$ 使 $\sup_{x \in C} \operatorname{Re}\psi(x) < \operatorname{Re}\psi(z_0)$。设 $v \coloneqq \operatorname{Re}\psi$ 在 $K$ 上取最大值 $M' = \max_{z\in K} v(z) \ge v(z_0)$，则极大切片 $F' \coloneqq \{z \in K \mid v(z) = M'\}$ 如前所述是 $K$ 的非空紧极子集，且完全与 $C$ 不交（因 $C$ 上 $v < M'$）。然而由第一步，$F'$ 必包含 $K$ 的某个极点 $e \in \operatorname{ext}(K) \subseteq C$，矛盾。故 $K = C$。 $\blacksquare$

Krein–Milman 定理在后续各章有重要应用：与 Banach–Alaoglu 定理结合，可立即排除 $c_0$ 作为任何 Banach 空间的对偶（习题 11.3）；在概率论中给出遍历不变测度的极点分解（卷七第 1 章）；在第 13 章则保证任意幺 $C^*$-代数拥有足够的**纯态**（态空间 $\mathcal{S}(A)$ 的极点）以支撑不可约 GNS 表示。

作为局部凸与 Fréchet 空间理论在偏微分方程与微局部分析中的重要应用，我们简要陈述 **Schwartz 核定理**：

> [!IMPORTANT] 定理 11.21（Schwartz 核定理概览）
> 对任意连续线性算子 $T : \mathcal{S}(\mathbb{R}^n) \to \mathcal{S}'(\mathbb{R}^m)$（等价于存在 $C > 0$ 与 $N, M \in \mathbb{N}$ 使 $|\langle T\varphi, \psi\rangle| \le C\,\|\varphi\|_{N,N}\,\|\psi\|_{M,M}$），存在**唯一的缓增分布核** $K_T \in \mathcal{S}'(\mathbb{R}^{m+n})$ 满足
>
> $$
> \langle T\varphi, \psi\rangle = \bigl\langle K_T,\, \psi \otimes \varphi\bigr\rangle
>     \quad \bigl(\varphi \in \mathcal{S}(\mathbb{R}^n),\; \psi \in \mathcal{S}(\mathbb{R}^m)\bigr),
> $$
>
>   其中 $(\psi \otimes \varphi)(x, y) \coloneqq \psi(x)\varphi(y)$。亦即存在典范线性同构
>
> $$
> \mathcal{B}\bigl(\mathcal{S}(\mathbb{R}^n),\, \mathcal{S}'(\mathbb{R}^m)\bigr) \;\cong\; \mathcal{S}'(\mathbb{R}^{m+n}).
> $$

在有限维中，每个线性算子都由矩阵 $(K_{ij})$ 表示；在 $L^2(\mathbb{R}^n)$ 这类 Banach 空间中却不存在普遍的 $L^2$-积分核（例如恒等算子 $I$ 的“核”是奇异 Dirac 分布 $\delta(x - y) \notin L^2(\mathbb{R}^{2n})$，微分算子 $P = \sum_{|\alpha|\le m} a_\alpha(x) D_x^\alpha$ 的核则是 $K_P(x,y) = \sum_{|\alpha|\le m} a_\alpha(x) D_x^\alpha \delta(x - y)$）。正是因为 $\mathcal{S}(\mathbb{R}^n)$ 具有超越一般 Banach 空间的**核性**（nuclearity）（由半范数间嵌入为迹类/Hilbert–Schmidt 算子所刻画），Schwartz 核定理才能把无穷维中的*所有*连续分布算子统一还原为分布核 $K_T$，为第 9 章常系数 PDE 基本解与第 18 章拟微分算子量化 $\mathrm{Op}(a)$ 提供统一框架。

> **注 11.22（Schauder 基、逼近性质与 Enflo 反例）**：
  与不含拓扑信息的代数 Hamel 基不同，称可分 Banach 空间 $X$ 中的序列 $(e_n)_{n=1}^\infty$ 为 **Schauder 基**（Schauder basis），若每个 $x \in X$ 均有唯一的范数收敛展开 $x = \sum_{n=1}^\infty c_n(x) e_n$（由闭图像与一致有界性原理，坐标泛函 $c_n \in X^*$ 连续且部分和投影 $P_N x = \sum_{n=1}^N c_n(x) e_n$ 一致有界）。经典可分空间如 $c_0$、$\ell^p$（$1 \le p < \infty$）、$L^p([0,1])$（Haar 阶梯系）与 $C([0,1])$（Faber–Schauder 折线系）皆有 Schauder 基。更弱地，称 Banach 空间 $X$ 具有**逼近性质**（approximation property, AP），若任意 Banach 空间 $Y$ 到 $X$ 的每个紧算子均可被有限秩算子按算子范数逼近（等价于恒等算子在任意紧子集上可被有限秩算子一致逼近）。拥有 Schauder 基的空间与一切 Hilbert 空间（第 12 章）均具逼近性质；但 Enflo（1973）构造出**不具有逼近性质（从而无任何 Schauder 基）的可分 Banach 空间**，揭示了一般 Banach 空间几何与 Hilbert 空间正交展开之间的本质差异。

## 11.4 数值实验：极点凸重构与弱收敛振荡序列

——

#### Python / NumPy / SciPy：$\ell^1$ 极点凸组合与 $L^2(0,1)$ 弱收敛检验

下面脚本完成两组核心数值验证：(1) 展示 $\mathbb{R}^4$ 中 $\ell^1$ 闭单位球 $B_{\ell^1_4}$ 仅需 $2d = 8$ 个极点 $\{\pm e_j\}$ 即可精确凸重构内部任意点，并通过 `scipy.optimize.linprog` 求解欠定方程 $\min \|x\|_1$（Basis Pursuit），直观呈现 $\ell^1$ 极点几何如何自动诱导出稀疏解（对比 $\ell^2$ 稠密解）；(2) 在 $L^2(0,1)$ 中构造标准正交高频振荡序列 $e_n(x) = \sqrt{2}\sin(n\pi x)$，验证其 $L^2$-范数恒为 $1$（绝不强收敛于 $0$），而与测试函数的内积趋于 $0$（弱收敛于 $0$），并实测 由正交性得到的 Cesàro 凸平均按 $N^{-1/2}$ 强收敛于 $0$。

```python
import numpy as np
from scipy.optimize import linprog

def demo_l1_extreme_reconstruction() -> None:
    x = np.array([0.25, -0.35, 0.15, -0.10])
    d = len(x)
    l1_norm = float(np.sum(np.abs(x)))
    # 单位球极点为正负标准基向量, 共 2d 个
    verts = np.vstack([np.eye(d), -np.eye(d)])
    weights = np.zeros(2 * d)
    for j in range(d):
        if x[j] >= 0.0:
            weights[j] = x[j]
        else:
            weights[d + j] = -x[j]
    # 剩余凸权均匀分配到一对相反极点以抵消为零
    slack = 1.0 - l1_norm
    weights[0] += 0.5 * slack
    weights[d] += 0.5 * slack
    err = float(np.linalg.norm(weights @ verts - x))
    print(f"L1 recon: ||x||1={l1_norm:.2f}, sum(w)={weights.sum():.4f}, "
          f"err={err:.2e}")

    # 欠定方程 L1 极小化 (极点稀疏) 与 L2 极小化 (稠密) 对比
    rng = np.random.default_rng(11)
    A = rng.standard_normal((3, 8))
    x_true = np.array([0.0, 1.2, 0.0, -0.8, 0.0, 0.0, 0.5, 0.0])
    b = A @ x_true
    res = linprog(np.ones(16), A_eq=np.hstack([A, -A]),
                  b_eq=b, bounds=(0.0, None))
    x_l1 = res.x[:8] - res.x[8:]
    x_l2, *_ = np.linalg.lstsq(A, b, rcond=None)
    nnz_l1 = int(np.sum(np.abs(x_l1) > 1e-7))
    nnz_l2 = int(np.sum(np.abs(x_l2) > 1e-7))
    print(f"Basis pursuit: L1 nnz={nnz_l1}, ||xL1||1="
          f"{np.sum(np.abs(x_l1)):.4f}; L2 nnz={nnz_l2}, "
          f"||xL2||1={np.sum(np.abs(x_l2)):.4f}")

def demo_weak_vs_strong() -> None:
    x = np.linspace(0.0, 1.0, 4001)
    dx = x[1] - x[0]
    w = np.full_like(x, dx)
    w[0] *= 0.5
    w[-1] *= 0.5
    f1 = x ** 2
    f2 = ((x >= 0.15) & (x <= 0.73)).astype(float)
    print("Weak convergence of sqrt(2)*sin(n*pi*x) in L2(0,1):")
    for n in [1, 5, 20, 80, 199]:
        en = np.sqrt(2.0) * np.sin(n * np.pi * x)
        norm_en = float(np.sqrt(np.sum(w * en * en)))
        ip1 = float(np.sum(w * en * f1))
        ip2 = float(np.sum(w * en * f2))
        print(f"  n={n:3d}: ||en||2={norm_en:.5f}, "
              f"<en,x^2>={ip1:+.5f}, <en,f2>={ip2:+.5f}")
    # 正交列的凸组合: Cesaro 平均按 1/sqrt(N) 强收敛于 0
    for N in [10, 40, 160]:
        avg = sum(np.sqrt(2.0) * np.sin(n * np.pi * x)
                  for n in range(1, N + 1)) / N
        norm_avg = float(np.sqrt(np.sum(w * avg * avg)))
        print(f"  Cesaro N={N:3d}: ||avg||2={norm_avg:.5f} "
              f"(1/sqrt(N)={N ** -0.5:.5f})")

if __name__ == "__main__":
    demo_l1_extreme_reconstruction()
    demo_weak_vs_strong()
```

  **现象解读**：在第一组实验中，$B_{\ell^1_4}$ 的 $8$ 个极点以机器精度（$0.00\times 10^0$）重构内部向量，而本例中 $\ell^1$ 极小解仅含 $3$ 个非零坐标（相比之下 $\ell^2$ 极小范数解 $8$ 个分量全非零），这正是压缩感知与稀疏优化（直供卷十）的 Krein–Milman 几何本质。在第二组实验中，高频振荡列 $e_n$ 的 $L^2$-范数始终保持为 $1.00000$，而与 $x^2$ 及指示函数 $\mathbf{1}_{[0.15, 0.73]}$ 的内积随 $n$ 迅速衰减至 $O(1/n)$（弱收敛的“能量逃往高频”图景）；由正交性，前 $N$ 项的 Cesàro 平均满足 $\|N^{-1}\sum_{n=1}^N e_n\|_2=N^{-1/2}$（$N=10, 40, 160$ 时分别为 $0.31623, 0.15811, 0.07906$）。一般的 Mazur 引理只保证存在强收敛的尾部凸组合，并未指定平均方式或收敛速度。

——

> [!NOTE] 知识脉络与跨章联系：Banach 空间与对偶理论
> - **三大基本工具的分工**：Zorn 引理支撑 Hahn–Banach 与 Krein–Milman 定理（保证对偶泛函与极点的存在性）；Baire 纲定理支撑一致有界性、开映射与闭图像定理（由完备性导出算子连续性与稳定性）；Tychonoff 定理支撑 Banach–Alaoglu 定理（在弱$^*$ 拓扑下恢复对偶闭单位球的紧致性）。
> - **几何与变分桥梁**：自反空间闭单位球的弱紧性（Kakutani 定理）配合范数的弱下半连续性（习题 11.4），将在第 15 章用于建立变分直接法；而凸集强弱闭包一致（Mazur 引理）解释了为何振荡极限的凸包络可以强收敛。
> - **向分布算子与谱理论的接口**：Schwartz 核定理把 Fréchet 空间 $\mathcal{S}(\mathbb{R}^n)$ 上的全部连续分布算子化归为核分布（直通第 9、18 章）；而闭图像定理的逆否形式则预告了第 12 章无界自伴微分算子的定义域精密几何。

## 本章习题

1. **11.1** **[基础]**
    设 $X$ 为赋范空间（*未必完备*）。
    (a) 证明拓扑对偶空间 $X^* = \mathcal{B}(X, \mathbb{K})$ 必为 Banach 空间。
    (b) 证明若 $X^*$ 可分，则 $X$ 也必可分（提示：取 $X^*$ 单位球面的可数稠密子集 $\{\varphi_n\}$，各挑 $x_n \in B_X$ 使 $|\varphi_n(x_n)| \ge 1/2$，再用推论 11.3(4) 证明 $\operatorname{span}\{x_n\}$ 在 $X$ 中稠密），并举例说明逆命题不成立（例如 $X = \ell^1$）。
2. **11.2** **[基础]**
    （**Hellinger–Toeplitz 定理**）设 $H$ 为 Hilbert 空间，$T : H \to H$ 是定义在*全空间*上的线性算子，且对一切 $x, y \in H$ 满足对称性 $\langle Tx, y\rangle = \langle x, Ty\rangle$。利用闭图像定理（定理 11.9）证明：$T$ 必为有界算子。（由此立即看出，量子力学中无界自伴算子绝不可能定义在整个 Hilbert 空间上。）
3. **11.3** **[进阶]**
    考察无穷远趋零序列空间 $c_0(\mathbb{N}) = \{(a_n) \mid \lim_{n\to\infty} a_n = 0\}$（配备 $\|\cdot\|_\infty$ 范数）。
    (a) 证明 $c_0(\mathbb{N})$ 的闭单位球 $B_{c_0}$ **没有任何极点**（$\operatorname{ext}(B_{c_0}) = \emptyset$）。
    (b) 结合 Banach–Alaoglu 定理（定理 11.12）与 Krein–Milman 定理（定理 11.20），推导出 $c_0(\mathbb{N})$ **不可能等距同构于任何 Banach 空间 $Y$ 的对偶空间 $Y^*$**。
4. **11.4** **[进阶]**
    设 $X$ 为 Banach 空间，序列 $(x_n) \subseteq X$ 弱收敛于 $x \in X$（$x_n \rightharpoonup x$）。
    (a) 利用一致有界性原理（定理 11.5）与典范嵌入 $J : X \hookrightarrow X^{**}$ 证明：$(x_n)$ 必按范数有界，即 $\sup_n \|x_n\| < \infty$。
    (b) 利用 Hahn–Banach 推论 11.3(2) 证明范数的**弱下半连续性**：$\|x\| \le \liminf_{n\to\infty} \|x_n\|$，并给出严格不等号成立的实例。
5. **11.5** **[挑战]**
    （**Banach 广义极限**）在实有界序列空间 $\ell^\infty(\mathbb{N}, \mathbb{R})$ 上定义左移位算子 $(Sx)_k \coloneqq x_{k+1}$ 与泛函
    
$$
p(x) \coloneqq \limsup_{n \to \infty} \frac{1}{n} \sum_{k=1}^{n} x_k.
$$

    证明 $p$ 是次线性泛函，并借 Hahn–Banach 定理 11.2(1) 构造一个连续线性泛函 $\mathrm{LIM} \in (\ell^\infty(\mathbb{N}, \mathbb{R}))^*$（称为 **Banach 极限**），同时满足：(i) $\|\mathrm{LIM}\| = 1$ 且正性 $x_k \ge 0 \Rightarrow \mathrm{LIM}(x) \ge 0$；(ii) 对一切收敛序列有 $\mathrm{LIM}(x) = \lim_{k\to\infty} x_k$；(iii) 平移不变性 $\mathrm{LIM}(Sx) = \mathrm{LIM}(x)$。
6. **11.6** **[编程]**
    编写 Python 脚本完成以下两项数值实验：
    (a) 对 $N \in \{4, 8, 16, 32, 64, 128, 256\}$，用高精度复合梯形求积计算环面 Dirichlet 核的 $L^1$-范数 $\|D_N\|_{L^1(\mathbb{T})} = \int_{-1/2}^{1/2} \bigl|\frac{\sin((2N+1)\pi t)}{\sin(\pi t)}\bigr|\,\mathrm{d} t$，并数值检验差值 $\|D_N\|_{L^1(\mathbb{T})} - \frac{4}{\pi^2}\ln N$ 趋于稳定常数（约 $1.270$），为一致有界性原理驱动的 Fourier 级数发散提供定量证据；
    (b) 利用 `scipy.optimize.linprog` 求解高斯随机欠定线性系统 $Ax = b$（$A \in \mathbb{R}^{5\times 20}$）的 $\ell^1$ 极小解，统计所得极点最优解的非零元个数并与线性方程数 $m = 5$ 对比，验证 Krein–Milman 极点最优解的稀疏性。
