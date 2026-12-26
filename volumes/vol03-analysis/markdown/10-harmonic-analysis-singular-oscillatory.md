# 第 10 章 现代调和分析：奇异积分、频率分解与振荡积分

> [!TIP] 奇异积分与振荡积分：覆盖、抵消与相干干涉
> 第 9 章的 Plancherel 定理给出了 $L^2(\mathbb{R}^n)$ 上的等距性质，但当 $p \neq 2$ 时，Fourier 变换不再保范数；同时许多来自偏微分方程的卷积核（如 $\frac{1}{x}$ 与 $\partial_j\partial_k G(x) \sim |x|^{-n}$）处于局部可积的临界奇异指数 $-n$ 上，Young 卷积不等式不再适用。现代调和分析围绕以下三个核心工具处理这类问题：
>
> - **几何覆盖与停时分解**：**Vitali 覆盖引理**与 **Calderón–Zygmund 立方体分解**把函数切分为“有界好部”与“零均值坏部”，通过弱 $(1,1)$ 估计与第 6 章 Marcinkiewicz 实插值恢复整个开区间 $1 < p < \infty$ 的有界性。
> - **奇异抵消与端点替代**：**Calderón–Zygmund 奇异积分算子**（以 Hilbert 与 Riesz 变换为代表）凭借核的奇对称抵消与 Hörmander 光滑性在 $1 < p < \infty$ 保持有界；而在强有界性失效的端点 $p = 1, \infty$，**实变 Hardy 空间 $H^1$** 与 **有界平均振荡空间 $\mathrm{BMO}$** 通过 Fefferman 对偶 $(H^1)^* \cong \mathrm{BMO}$ 构成合适的替代空间。
> - **二进频率与相位干涉**：**Littlewood–Paley 分解**把信号按二进频壳拆解为近正交平方和；**van der Corput 引理与稳相法**则定量刻画高速振荡 $e^{i\lambda\phi(x)}$ 的相消衰减，为第 17 章色散 PDE 与第 18 章微局部分析提供核心工具。

## 10.1 覆盖引理、Hardy–Littlewood 极大函数与 Calderón–Zygmund 分解

### 10.1.1 Vitali 覆盖引理与 Hardy–Littlewood 极大不等式

对欧氏空间 $\mathbb{R}^n$ 中的开球 $B = B_r(x)$ 与倍率 $c > 0$，记同心放大球 $cB \coloneqq B_{cr}(x)$，并记 $|E|$ 为可测集 $E \subseteq \mathbb{R}^n$ 的 $n$ 维 Lebesgue 测度。

> [!IMPORTANT] 引理 10.1（Vitali 有限覆盖引理）
> 设 $\{B_1, \dots, B_m\}$ 为 $\mathbb{R}^n$ 中任意有限族开球。则存在两两不相交的子族 $B_{i_1}, \dots, B_{i_k}$ 使得
>
> $$
> \bigcup_{j=1}^{m} B_j \subseteq \bigcup_{l=1}^{k} 3 B_{i_l}, \qquad
>     \left|\bigcup_{j=1}^{m} B_j\right| \le 3^n \sum_{l=1}^{k} |B_{i_l}|.
> $$

**证明.** 采用按半径从大到小的**贪心筛选**：先取 $\{B_1, \dots, B_m\}$ 中半径最大的球记为 $B_{i_1}$；归纳地，若已选出 $B_{i_1}, \dots, B_{i_l}$，剔除所有与 $\bigcup_{s=1}^l B_{i_s}$ 相交的球，在剩余球（若非空）中再选半径最大者记为 $B_{i_{l+1}}$。因总数有限，经 $k \le m$ 步终止，所得 $B_{i_1}, \dots, B_{i_k}$ 两两不相交。

  任取原族中的球 $B_j$。若 $B_j$ 已被选中，显然 $B_j \subseteq 3B_j$；否则设 $l$ 是使 $B_j \cap B_{i_l} \neq \emptyset$ 的最小下标。由贪心选取规则必有半径 $r(B_j) \le r(B_{i_l})$。任取交点 $z \in B_j \cap B_{i_l}$，则对一切 $x \in B_j$，三角不等式给出
  
$$
\begin{aligned}
|x - c(B_{i_l})| &\le |x - z| + |z - c(B_{i_l})| \\
    &< 2\,r(B_j) + r(B_{i_l}) \le 3\,r(B_{i_l}),
\end{aligned}
$$

  即 $B_j \subseteq 3 B_{i_l}$。对并集取测度并利用 $|3B| = 3^n|B|$ 即得测度界。 $\blacksquare$

 （若面对无穷族有界半径球，因未必存在最大半径，可将半径按二进尺度分层，由大到小逐层选取与已选球不交的极大不交子族，此时放大因子由 $3$ 变为 $5$；而在测度内正则性配合下，上述有限 $3B$ 引理已足以建立极大函数估计。）

> [!NOTE] 定义 10.2（Hardy–Littlewood 极大函数）
> 对局部可积函数 $f \in L^1_{\mathrm{loc}}(\mathbb{R}^n)$，定义其中心 **Hardy–Littlewood 极大函数**为
>
> $$
> Mf(x) \coloneqq \sup_{r > 0} \frac{1}{|B_r(x)|}\int_{B_r(x)} |f(y)|\,\mathrm{d} y, \qquad x \in \mathbb{R}^n.
> $$

对任意 $\lambda > 0$，上水平集 $E_\lambda \coloneqq \{x \in \mathbb{R}^n \mid Mf(x) > \lambda\}$ 是开集（若 $x$ 处某球均值严格大于 $\lambda$，微小移动球心后稍扩大半径仍大于 $\lambda$），故 $Mf$ 是下半连续的 Borel 可测函数；此外显然次线性：$M(f+g) \le Mf + Mg$。

> [!IMPORTANT] 定理 10.3（Hardy–Littlewood 极大不等式）
> 1. **弱 $(1,1)$ 型估计**：对一切 $f \in L^1(\mathbb{R}^n)$ 与 $\lambda > 0$，
>
> $$
> \bigl|\{x \in \mathbb{R}^n \mid Mf(x) > \lambda\}\bigr| \le \frac{3^n}{\lambda}\|f\|_{L^1(\mathbb{R}^n)}.
> $$
> 2. **强 $(p,p)$ 型估计**：对每个 $1 < p \le \infty$，存在常数 $C_{n,p} > 0$ 使
>
> $$
> \|Mf\|_{L^p(\mathbb{R}^n)} \le C_{n,p}\|f\|_{L^p(\mathbb{R}^n)}, \qquad \forall f \in L^p(\mathbb{R}^n).
> $$

**证明.** (1) 设 $K \subseteq E_\lambda = \{Mf > \lambda\}$ 为任意紧子集。对每一点 $x \in K$，存在 $r_x > 0$ 使 $\int_{B_{r_x}(x)} |f| > \lambda |B_{r_x}(x)|$。由 $K$ 的紧致性抽取有限子覆盖 $B_1, \dots, B_m$，再用 Vitali 引理（引理 10.1）抽出两两不相交子族 $B_{i_1}, \dots, B_{i_k}$ 满足 $K \subseteq \bigcup_{l=1}^k 3B_{i_l}$。于是
  
$$
\begin{aligned}
|K| &\le 3^n \sum_{l=1}^{k} |B_{i_l}| < \frac{3^n}{\lambda}\sum_{l=1}^{k}\int_{B_{i_l}} |f(y)|\,\mathrm{d} y \\
    &\le \frac{3^n}{\lambda}\|f\|_{L^1(\mathbb{R}^n)}.
\end{aligned}
$$

  由 Lebesgue 测度的内正则性（第 4 章），对一切紧子集 $K \subseteq E_\lambda$ 取上确界即得 $|E_\lambda| \le \frac{3^n}{\lambda}\|f\|_{L^1(\mathbb{R}^n)}$。

  (2) 端点 $p = \infty$ 显然有 $\|Mf\|_{L^\infty} \le \|f\|_{L^\infty}$。因 $M$ 次线性，且同时具弱 $(1,1)$ 型与强 $(\infty, \infty)$ 型，直接调用第 6 章 **Marcinkiewicz 实插值定理**即得对一切 $1 < p < \infty$ 均强 $(p,p)$ 有界。具体地，将 $f$ 截断为 $f_1 = f\mathbf{1}_{|f|>\lambda/2}$ 与 $f_2 = f\mathbf{1}_{|f|\le \lambda/2}$，由 $Mf_2 \le \lambda/2$ 推出 $\{Mf > \lambda\} \subseteq \{Mf_1 > \lambda/2\}$，经层蛋糕公式积分可得显式常数 $C_{n,p} = 2\bigl(\frac{3^n p}{p-1}\bigr)^{1/p}$，清晰标示出 $p \to 1^+$ 时的 $(p-1)^{-1}$ 奇性。 $\blacksquare$

> [!WARNING] $M$ 在 $L^1(\mathbb{R}^n)$ 上无界
> 若 $f \in L^1(\mathbb{R}^n)$ 非几乎处处为零，则当 $|x|$ 充分大时，取半径 $r = 2|x|$ 的球涵盖固定紧支质量，立得 $Mf(x) \ge c_f |x|^{-n}$（习题 10.1）。由于 $|x|^{-n}$ 在无穷远处不可积，**没有任何非零 $L^1$ 函数的极大函数属于 $L^1(\mathbb{R}^n)$**。因此弱 $(1,1)$ 估计已是 $p = 1$ 处的最佳可能结果。

借弱 $(1,1)$ 估计与稠密光滑逼近的“振荡泛函法”，可直接导出第 5 章的 **Lebesgue 微分定理**：

> [!IMPORTANT] 推论 10.4（以极大函数导出 Lebesgue 微分定理）
> 对任意 $f \in L^1_{\mathrm{loc}}(\mathbb{R}^n)$，几乎处处有
>
> $$
> \lim_{r \to 0^+} \frac{1}{|B_r(x)|}\int_{B_r(x)} |f(y) - f(x)|\,\mathrm{d} y = 0,
> $$
>
>   特别地 $\lim_{r\to 0^+} \frac{1}{|B_r(x)|}\int_{B_r(x)} f(y)\,\mathrm{d} y = f(x)$ a.e.。

**证明.** 按局域化不妨设 $f \in L^1(\mathbb{R}^n)$。定义振荡泛函
  
$$
Tf(x) \coloneqq \limsup_{r \to 0^+} \frac{1}{|B_r(x)|}\int_{B_r(x)} |f(y) - f(x)|\,\mathrm{d} y.
$$

  对任意连续紧支函数 $g \in C_c(\mathbb{R}^n)$，显然 $Tg \equiv 0$。对一般 $f$，三角不等式给出 $Tf(x) \le T(f-g)(x) \le M(f-g)(x) + |f(x) - g(x)|$。故对任意 $\alpha > 0$，由定理 10.3(1) 与 Chebyshev 不等式：
  
$$
\begin{aligned}
\bigl|\{Tf > \alpha\}\bigr|
    &\le \bigl|\{M(f-g) > \alpha/2\}\bigr| + \bigl|\{|f-g| > \alpha/2\}\bigr| \\
    &\le \frac{2(3^n + 1)}{\alpha}\|f - g\|_{L^1(\mathbb{R}^n)}.
\end{aligned}
$$

  由 $C_c(\mathbb{R}^n)$ 在 $L^1(\mathbb{R}^n)$ 中稠密，令 $\|f-g\|_{L^1} \to 0$ 得 $|\{Tf > \alpha\}| = 0$（$\forall \alpha > 0$），从而 $Tf = 0$ a.e.。 $\blacksquare$

### 10.1.2 Calderón–Zygmund 立方体分解定理

当面对带有符号抵消的奇异积分算子时，仅靠极大函数还不够，我们需要一种按尺度进行的函数拆分，将 $L^1$ 函数分解为有界的“好部”与局部零均值的“坏部”：

> [!IMPORTANT] 定理 10.5（Calderón–Zygmund 立方体分解）
> 设 $f \in L^1(\mathbb{R}^n)$ 且高度阈值 $\alpha > 0$。则存在可数族两两不相交的半开二进立方体 $\{Q_j\}_{j \ge 1}$ 以及分解 $f = g + b = g + \sum_{j \ge 1} b_j$，满足：
>
> 1. **好部估计**：$|g(x)| \le 2^n \alpha$ a.e.，$\|g\|_{L^1} \le \|f\|_{L^1}$，从而 $\|g\|_{L^2}^2 \le 2^n \alpha \|f\|_{L^1}$；
> 2. **坏部支集与大小**：$b_j$ 在 $Q_j$ 外为零，总测度 $\sum_j |Q_j| \le \frac{1}{\alpha}\|f\|_{L^1}$，单块 $\|b_j\|_{L^1} \le 2^{n+1}\alpha |Q_j|$，且 $\sum_j \|b_j\|_{L^1} \le 2\|f\|_{L^1}$；
> 3. **零均值抵消**：对每个 $j \ge 1$ 均有 $\displaystyle\int_{Q_j} b_j(x)\,\mathrm{d} x = 0$。

**证明.** 将 $\mathbb{R}^n$ 剖分为边长 $L = 2^m$ 充分大的半开二进立方体网格，使 $L^{-n}\|f\|_{L^1} \le \alpha$，从而每个初始立方体均满足均值 $\frac{1}{|Q|}\int_Q |f| \le \alpha$。对所有未选中的立方体迭代执行**停时二等分算法**：将其各边二等分为 $2^n$ 个半边长子立方体 $Q'$；
  
- 若 $\frac{1}{|Q'|}\int_{Q'} |f| > \alpha$，则**停止细分**并将 $Q'$ 收录为选中族 $\{Q_j\}$ 的成员；
- 否则继续对 $Q'$ 执行下一轮二等分。

  如此得到的 $\{Q_j\}$ 两两不相交。由于每个选中立方体 $Q_j$ 的父立方体 $\widetilde{Q}_j$ 未被选中（且 $|\widetilde{Q}_j| = 2^n|Q_j|$），立得双侧均值控制：
  
$$
\alpha < \frac{1}{|Q_j|}\int_{Q_j} |f| \le \frac{2^n}{|\widetilde{Q}_j|}\int_{\widetilde{Q}_j} |f| \le 2^n \alpha.
$$

  据此立刻有 $\sum_j |Q_j| < \frac{1}{\alpha}\sum_j \int_{Q_j} |f| \le \frac{1}{\alpha}\|f\|_{L^1}$。记 $\Omega \coloneqq \bigcup_j Q_j$ 及好区域 $F \coloneqq \mathbb{R}^n \setminus \Omega$。对任意 $x \in F$，存在一列收缩于 $x$ 的未选中立方体 $Q^{(k)} \ni x$ 满足均值 $\le \alpha$；由推论 10.4（将 $|f(y)-f(x)|$ 的立方体均值与以 $x$ 为心、半径为立方体直径的球均值比较），得 $|f(x)| \le \alpha$ 对几乎所有 $x \in F$ 成立。

  现在逐点构造好部与坏部：
  
$$
g(x) \coloneqq
    \begin{cases}
      f(x), & x \in F, \\
      \dfrac{1}{|Q_j|}\int_{Q_j} f(y)\,\mathrm{d} y, & x \in Q_j,
    \end{cases}
$$

  并令 $b_j(x) \coloneqq \bigl(f(x) - \frac{1}{|Q_j|}\int_{Q_j} f\bigr)\mathbf{1}_{Q_j}(x)$。显然 $f = g + \sum_j b_j$ 且 $\int_{Q_j} b_j = 0$。在 $F$ 上 $|g| \le \alpha \le 2^n\alpha$ a.e.，在 $Q_j$ 上 $|g| \le \frac{1}{|Q_j|}\int_{Q_j}|f| \le 2^n\alpha$；再由三角不等式得 $\|g\|_{L^1} \le \int_F |f| + \sum_j \int_{Q_j}|f| = \|f\|_{L^1}$，而 $\|b_j\|_{L^1} \le 2\int_{Q_j}|f| \le 2^{n+1}\alpha|Q_j|$，求和即得 $\sum_j \|b_j\|_{L^1} \le 2\|f\|_{L^1}$。 $\blacksquare$

## 10.2 Calderón–Zygmund 奇异积分、Hilbert 变换与 Riesz 变换

> [!IMPORTANT] 定理 10.6（Calderón–Zygmund 奇异积分 $L^p$ 有界性定理）
> 设 $T : L^2(\mathbb{R}^n) \to L^2(\mathbb{R}^n)$ 为有界线性算子（$\|Tf\|_{L^2} \le A\|f\|_{L^2}$），对应 $\mathbb{R}^n \setminus \{0\}$ 上的局部可积核 $K$ 满足：
>
> 1. **支集外积分表示**：对任意紧支函数 $f \in L^1(\mathbb{R}^n) \cap L^2(\mathbb{R}^n)$ 及几乎所有 $x \notin \operatorname{supp} f$，有 $Tf(x) = \int_{\mathbb{R}^n} K(x-y) f(y)\,\mathrm{d} y$；
> 2. **Hörmander 光滑性条件**：存在常数 $B > 0$ 使
>
> $$
> \int_{|x| \ge 2|y|} |K(x - y) - K(x)|\,\mathrm{d} x \le B, \qquad \forall y \in \mathbb{R}^n \setminus \{0\}.
> $$
>
>     （特别地，只要 $|\nabla K(x)| \le C|x|^{-n-1}$，中值定理即自动保证此条件。）
>
>   则：(a) $T$ 是**弱 $(1,1)$ 型**算子，即对一切 $f \in L^1 \cap L^2$ 与 $\alpha > 0$，
>
> $$
> \bigl|\{x \in \mathbb{R}^n \mid |Tf(x)| > \alpha\}\bigr| \le \frac{C_n(A + B)}{\alpha}\|f\|_{L^1(\mathbb{R}^n)};
> $$
>
>   (b) 对每个 $1 < p < \infty$，$T$ 唯一延拓为 $L^p(\mathbb{R}^n)$ 上的有界线性算子：$\|Tf\|_{L^p} \le C_{n,p}(A + B)\|f\|_{L^p}$。

**证明.** 不妨设 $A > 0$（否则 $T = 0$）。给定 $f \in L^1 \cap L^2$ 与 $\alpha > 0$，以标度高度 $\gamma \coloneqq \alpha / A$ 对 $f$ 施行 Calderón–Zygmund 分解（定理 10.5）：$f = g + b = g + \sum_j b_j$。注意到 $g \in L^1 \cap L^\infty \subseteq L^2$，从而 $b = f - g \in L^2$，且由于各 $b_j$ 仅在两两不交的立方体内非零，部分和 $\sum_{j=1}^N b_j$ 在 $L^2(\mathbb{R}^n)$ 中强收敛于 $b$；由 $T$ 的 $L^2$ 有界性，$\sum_{j=1}^N Tb_j \to Tb$ 于 $L^2(\mathbb{R}^n)$，故几乎处处有 $|Tb(x)| \le \sum_j |Tb_j(x)|$。

  **第一步：好部 $Tg$ 的 $L^2$ 控制。**由 Chebyshev 不等式与 $\|g\|_{L^2}^2 \le 2^n\gamma\|f\|_{L^1}$：
  
$$
\begin{aligned}
\bigl|\{|Tg| > \alpha/2\}\bigr|
    &\le \frac{4}{\alpha^2}\|Tg\|_{L^2}^2 \le \frac{4 A^2}{\alpha^2}\|g\|_{L^2}^2 \\
    &\le \frac{2^{n+2} A^2 \gamma}{\alpha^2}\|f\|_{L^1} = \frac{2^{n+2} A}{\alpha}\|f\|_{L^1}.
\end{aligned}
$$

  **第二步：坏部 $Tb$ 在放大立方体外的抵消估计。**记 $Q_j$ 的中心为 $c_j$、边长为 $\ell_j$，作同心放大立方体 $Q_j^* \coloneqq 2\sqrt{n}\,Q_j$，令 $\Omega^* \coloneqq \bigcup_j Q_j^*$。一方面，坏区总测度受控：
  
$$
\begin{aligned}
|\Omega^*| &\le (2\sqrt{n})^n \sum_j |Q_j| \\
    &\le \frac{(2\sqrt{n})^n}{\gamma}\|f\|_{L^1} = \frac{(2\sqrt{n})^n A}{\alpha}\|f\|_{L^1}.
\end{aligned}
$$

  另一方面，对任意 $x \notin Q_j^*$ 与 $y \in Q_j$，几何关系保证 $|x - c_j| \ge \sqrt{n}\,\ell_j \ge 2|y - c_j|$。此时利用**零均值条件 $\int_{Q_j} b_j = 0$**，可在核中减去常数 $K(x - c_j)$：
  
$$
Tb_j(x) = \int_{Q_j} \bigl(K(x - y) - K(x - c_j)\bigr) b_j(y)\,\mathrm{d} y \qquad (x \notin Q_j^*).
$$

  在 $\mathbb{R}^n \setminus \Omega^*$ 上积分并由 Tonelli 交换次序，代入 Hörmander 条件（令 $u = x - c_j,\, v = y - c_j$）：
  
$$
\begin{aligned}
\int_{\mathbb{R}^n \setminus \Omega^*} |Tb(x)|\,\mathrm{d} x
    &\le \sum_j \int_{Q_j} |b_j(y)| \int_{|u|\ge 2|v|} |K(u-v) - K(u)|\,\mathrm{d} u\,\mathrm{d} y \\
    &\le B \sum_j \|b_j\|_{L^1} \le 2B\,\|f\|_{L^1}.
\end{aligned}
$$

  由 Chebyshev 不等式，$\bigl|\{x \notin \Omega^* \mid |Tb(x)| > \alpha/2\}\bigr| \le \frac{4B}{\alpha}\|f\|_{L^1}$。合并三项即证弱 $(1,1)$ 界：
  
$$
\bigl|\{|Tf| > \alpha\}\bigr| \le \frac{\bigl(2^{n+2} + (2\sqrt{n})^n\bigr)A + 4B}{\alpha}\|f\|_{L^1}.
$$

  **第三步：插值与对偶通达 $1 < p < \infty$。**对 $1 < p < 2$，在弱 $(1,1)$ 与强 $(2,2)$ 之间施用第 6 章 Marcinkiewicz 实插值定理即得 $\|Tf\|_{L^p} \le C_{n,p}(A+B)\|f\|_{L^p}$。对 $2 < p < \infty$，考察 $L^2$-伴随算子 $T^*$：其核 $K^*(x) = \overline{K(-x)}$ 满足完全相同的 Hörmander 条件且 $\|T^*\|_{L^2\to L^2} \le A$，故 $T^*$ 在共轭空间 $L^{p'}(\mathbb{R}^n)$（$1 < p' < 2$）上有界；由 $L^p$–$L^{p'}$ 对偶（第 6 章）立即得 $\|T\|_{L^p\to L^p} = \|T^*\|_{L^{p'}\to L^{p'}}$，证毕。 $\blacksquare$

### 10.2.1 两类基本算子：Hilbert 变换与 Riesz 变换

#### 例 10.7（Hilbert 变换的 $L^p$ 有界性与 Fourier 级数 $L^p$ 收敛）

  在一维实直线 $\mathbb{R}$ 上，定义 **Hilbert 变换**为与 Cauchy 主值核的卷积：
  
$$
Hf(x) \coloneqq \frac{1}{\pi}\operatorname{p.v.}\int_\mathbb{R} \frac{f(y)}{x - y}\,\mathrm{d} y
    = \lim_{\varepsilon \to 0^+} \frac{1}{\pi}\int_{|x-y|>\varepsilon} \frac{f(y)}{x - y}\,\mathrm{d} y.
$$

  直接调用第 9 章例 9.19(2) 中的主值 Fourier 变换 $\widehat{\operatorname{p.v.}(1/x)}(\xi) = -i\pi\operatorname{sgn}(\xi)$，立得 Fourier 乘子表达：
  
$$
\widehat{Hf}(\xi) = -i\operatorname{sgn}(\xi)\,\widehat{f}(\xi).
$$

  因 $|-i\operatorname{sgn}(\xi)| = 1$ a.e.，由 Plancherel 定理立得**$L^2$ 等距性** $\|Hf\|_{L^2(\mathbb{R})} = \|f\|_{L^2(\mathbb{R})}$ 与反演关系 $H^2 = -I$。又核 $K(x) = \frac{1}{\pi x}$ 满足 $|K'(x)| = \frac{1}{\pi x^2}$，从而满足 Hörmander 条件，故定理 10.6 直接给出 **M. Riesz 定理**：$H$ 是弱 $(1,1)$ 型算子，且对一切 $1 < p < \infty$ 在 $L^p(\mathbb{R})$ 上有界。

  为把实线上的估计转到环面 $\mathbb{T}$，令 $a=N+\tfrac12$。乘子 $\mathbf{1}_{[-a,a]}(\xi)=\tfrac12(\operatorname{sgn}(\xi+a)-\operatorname{sgn}(\xi-a))$（端点外）由调制后的 Hilbert 变换给出，故 $L^p(\mathbb{R})$ 算子范数与 $N$ 无关。取非零 $\eta\in\mathcal{S}(\mathbb{R})$ 使 $\operatorname{supp}\widehat\eta\subset[-1/4,1/4]$。对三角多项式 $f$ 和 $0<\varepsilon<1$，该乘子将 $\eta(\varepsilon x)f(x)$ 映为 $\eta(\varepsilon x)S_Nf(x)$。由周期性和 Riemann 和，$\varepsilon\|\eta(\varepsilon\cdot)f\|_{L^p(\mathbb{R})}^p\to\|\eta\|_{L^p(\mathbb{R})}^p\|f\|_{L^p(\mathbb{T})}^p$，对 $S_N f$ 亦然。于是环面 Fourier 部分和算子 $S_N$ 对一切 $1 < p < \infty$ 满足一致界 $\|S_N f\|_{L^p(\mathbb{T})} \le C_p \|f\|_{L^p(\mathbb{T})}$，继而由三角多项式稠密性证得**对一切 $1 < p < \infty$ 均有 $\|S_N f - f\|_{L^p(\mathbb{T})} \to 0$**（这与第 9 章 $p = 1$ 处的发散情形形成鲜明对比）。

#### 例 10.8（高维 Riesz 变换与椭圆 PDE 的 Calderón–Zygmund 估计）

  在 $\mathbb{R}^n$ 中，对 $j = 1, \dots, n$ 定义第 $j$ 个 **Riesz 变换** $R_j$ 为 Fourier 乘子算子与奇异积分：
  
$$
\begin{aligned}
\widehat{R_j f}(\xi) &\coloneqq -i\frac{\xi_j}{|\xi|}\,\widehat{f}(\xi), \\
    R_j f(x) &= c_n \operatorname{p.v.}\int_{\mathbb{R}^n} \frac{x_j - y_j}{|x - y|^{n+1}}\,f(y)\,\mathrm{d} y,
\end{aligned}
$$

  其中 $c_n = \frac{\Gamma((n+1)/2)}{\pi^{(n+1)/2}}$。当 $n = 1$ 时 $R_1 = H$。因乘子模 $\le 1$，$R_j$ 在 $L^2(\mathbb{R}^n)$ 上有界（且 $\sum_{j=1}^n R_j^2 = -I$）；核 $K_j(x) = c_n x_j |x|^{-n-1}$ 齐次度为 $-n$ 且满足 $|\nabla K_j(x)| \lesssim |x|^{-n-1}$，故定理 10.6 保证 $R_j$ 在一切 $L^p(\mathbb{R}^n)$（$1 < p < \infty$）上有界。

  现在考虑第 9 章的 Poisson 方程 $-\Delta u = f$（$u \in \mathcal{S}(\mathbb{R}^n)$）。在频率空间直接对比二阶偏导与 Laplacian（注意 $\widehat{-\Delta u}(\xi) = 4\pi^2|\xi|^2 \widehat{u}(\xi)$）：
  
$$
\begin{aligned}
\widehat{\partial_j \partial_k u}(\xi) &= -4\pi^2 \xi_j \xi_k \widehat{u}(\xi) \\
    &= \left(-i\frac{\xi_j}{|\xi|}\right)\left(-i\frac{\xi_k}{|\xi|}\right)\widehat{(-\Delta u)}(\xi),
\end{aligned}
$$

  亦即精确算子恒等式 $\partial_j \partial_k u = -R_j R_k(\Delta u)$（在空间域显式写作 $\partial_j\partial_k u = \operatorname{p.v.} K_{jk} * \Delta u + \frac{1}{n}\delta_{jk}\Delta u$，其中 $K_{jk}(x) = \frac{1}{|S^{n-1}|\,|x|^n}(\delta_{jk} - n\frac{x_j x_k}{|x|^2})$ 球面平均为零，$|S^{n-1}| = n\omega_n$ 为单位球面面积）。复合有界性立得椭圆 PDE 正则性的基石——**Calderón–Zygmund $L^p$ 先验估计**（直供第 15–16 章）：
  
$$
\|\partial_j \partial_k u\|_{L^p(\mathbb{R}^n)} \le C_{n,p}\|\Delta u\|_{L^p(\mathbb{R}^n)}, \qquad \forall 1 < p < \infty.
$$

## 10.3 Littlewood–Paley 频率分解、$H^1/\mathrm{BMO}$ 对偶与振荡积分稳相法

### 10.3.1 Littlewood–Paley 二进频率分解与平方函数

选定径向光滑截断函数 $\varphi \in C_c^\infty(\mathbb{R}^n)$，满足 $0 \le \varphi \le 1$、在 $|\xi| \le 1$ 上恒为 $1$ 且 $\operatorname{supp}\varphi \subseteq \{|\xi| \le 2\}$。令 $\psi(\xi) \coloneqq \varphi(\xi) - \varphi(2\xi)$（支集含于二进圆环 $\{\frac{1}{2} \le |\xi| \le 2\}$），作二进伸缩 $\psi_j(\xi) \coloneqq \psi(2^{-j}\xi)$（$j \in \mathbb{Z}$）。伸缩相消给出光滑**二进单位分解**：

$$
\sum_{j \in \mathbb{Z}} \psi_j(\xi) = 1, \qquad \forall \xi \in \mathbb{R}^n \setminus \{0\},
$$

且对每个 $\xi \neq 0$ 至多相邻两项非零。定义第 $j$ 个 **Littlewood–Paley 频率投影算子** $P_j f \coloneqq \mathcal{F}^{-1}(\psi_j \widehat{f}) = \check{\psi}_j * f$（核 $\check{\psi}_j(x) = 2^{nj}\check{\psi}(2^j x)$），以及 **Littlewood–Paley 平方函数**：

$$
Sf(x) \coloneqq \left(\sum_{j \in \mathbb{Z}} |P_j f(x)|^2\right)^{1/2}.
$$

> [!IMPORTANT] 定理 10.9（Littlewood–Paley $L^p$ 范数等价定理）
> 对每个 $1 < p < \infty$，存在常数 $c_{n,p}, C_{n,p} > 0$ 使对一切 $f \in \mathcal{S}(\mathbb{R}^n)$ 均有
>
> $$
> c_{n,p}\|f\|_{L^p(\mathbb{R}^n)} \le \|Sf\|_{L^p(\mathbb{R}^n)} \le C_{n,p}\|f\|_{L^p(\mathbb{R}^n)}.
> $$

**证明.** **$p = 2$ 情形**：因每个 $\xi \neq 0$ 处至多两个非负 $\psi_j(\xi)$ 非零且和为 $1$，故 $\frac{1}{2} \le \sum_j \psi_j(\xi)^2 \le 1$；由 Plancherel 立得 $\frac{1}{\sqrt{2}}\|f\|_{L^2} \le \|Sf\|_{L^2} \le \|f\|_{L^2}$。

  **上界（$1 < p < \infty$）**：引入独立 Rademacher 随机符号 $\varepsilon_j \in \{\pm 1\}$（各取概率 $1/2$），定义随机乘子算子 $T_\varepsilon f \coloneqq \sum_{j\in\mathbb{Z}} \varepsilon_j P_j f$。其频率乘子 $m_\varepsilon(\xi) = \sum_j \varepsilon_j \psi_j(\xi)$ 满足一致界 $|m_\varepsilon(\xi)| \le 2$（故 $\|T_\varepsilon\|_{L^2\to L^2} \le 2$）；其空间核 $K_\varepsilon(x) = \sum_j \varepsilon_j 2^{nj}\check{\psi}(2^j x)$ 由 $\check{\psi} \in \mathcal{S}(\mathbb{R}^n)$ 的速降性满足与 $\varepsilon$ 无关的梯度界
  
$$
|\nabla K_\varepsilon(x)| \le \sum_{j \in \mathbb{Z}} 2^{j(n+1)} \frac{C}{(1 + 2^j |x|)^{n+2}} \lesssim_n |x|^{-n-1},
$$

  从而一致满足 Hörmander 条件。由定理 10.6，存在与 $\varepsilon$ 无关的常数使 $\|T_\varepsilon f\|_{L^p}^p \le C_{n,p}^p \|f\|_{L^p}^p$。对随机符号 $\varepsilon$ 取数学期望并用 Fubini 换序，再对每个 $x$ 调用经典 **Khintchine 不等式** $\mathbb{E}_\varepsilon \bigl|\sum_j \varepsilon_j a_j\bigr|^p \asymp_p \bigl(\sum_j |a_j|^2\bigr)^{p/2}$，立得 $\|Sf\|_{L^p} \lesssim_{n,p} \|f\|_{L^p}$。

  **下界（对偶论证）**：令 $\widetilde{\psi}_j \coloneqq \psi_{j-1} + \psi_j + \psi_{j+1}$ 及 $\widetilde{P}_j f = \mathcal{F}^{-1}(\widetilde{\psi}_j \widehat{f})$，则 $\widetilde{\psi}_j \psi_j = \psi_j$。对任意 $h \in \mathcal{S}(\mathbb{R}^n)$，利用 Plancherel、Cauchy–Schwarz 与 Hölder 不等式，结合已证的 $\widetilde{S}$ 上界：
  
$$
\begin{aligned}
|\langle f, h\rangle|
    &= \left|\sum_{j\in\mathbb{Z}} \langle P_j f, \widetilde{P}_j h\rangle\right| \le \int_{\mathbb{R}^n} Sf(x)\,\widetilde{S}h(x)\,\mathrm{d} x \\
    &\le \|Sf\|_{L^p}\,\|\widetilde{S}h\|_{L^{p'}} \lesssim_{n,p} \|Sf\|_{L^p}\,\|h\|_{L^{p'}},
\end{aligned}
$$

  对 $\|h\|_{L^{p'}} \le 1$ 取上确界即得 $\|f\|_{L^p} \lesssim_{n,p} \|Sf\|_{L^p}$。 $\blacksquare$

 频率局域化的核心优势在于**导数等价于尺度乘法**（**Bernstein 不等式**）：因 $\widehat{P_j f}$ 支集在 $|\xi| \asymp 2^j$，Young 卷积不等式给出 $\|\partial^\alpha P_j f\|_{L^q} \lesssim 2^{j(|\alpha| + n(\frac{1}{p}-\frac{1}{q}))}\|P_j f\|_{L^p}$（$1 \le p \le q \le \infty$），这是第 15 章 Sobolev/Besov 嵌入（定理 15.11）与第 17 章非线性 PDE 频率分析的基本工具。

将上述二进频壳分解与 Calderón–Zygmund 奇异积分定理 10.6 相结合，即可在频率空间直接给出判定 $L^p$ 有界乘子的标准准则——**Mikhlin–Hörmander 乘子定理**：

> [!IMPORTANT] 定理 10.10（Mikhlin–Hörmander Fourier 乘子定理）
> 设 $m \in L^\infty(\mathbb{R}^n)$，定义 $L^2(\mathbb{R}^n)$ 上的有界线性乘子算子 $\widehat{T_m f}(\xi) \coloneqq m(\xi)\widehat{f}(\xi)$。假设存在常数 $B > 0$ 使下列条件之一成立：
>
> 1. **（Mikhlin 逐点条件）** 令 $k \coloneqq \lfloor n/2 \rfloor + 1$，$m \in C^k(\mathbb{R}^n \setminus \{0\})$ 且对一切多重指标 $|\alpha| \le k$ 均有
>
> $$
> \sup_{\xi \neq 0} |\xi|^{|\alpha|} \bigl|\partial^\alpha m(\xi)\bigr| \le B;
> $$
> 2. **（Hörmander Sobolev 条件）** 对上述光滑圆环截断 $\psi \in C_c^\infty(\{\frac{1}{2} \le |\xi| \le 2\})$ 及某个 Sobolev 指标 $s > n/2$，成立一致二进界
>
> $$
> \sup_{j \in \mathbb{Z}} \bigl\|m(2^j \cdot)\,\psi(\cdot)\bigr\|_{H^s(\mathbb{R}^n)} \le B.
> $$
>
>   则 $T_m$ 是弱 $(1, 1)$ 型算子，并对一切 $1 < p < \infty$ 唯一延拓为 $L^p(\mathbb{R}^n)$ 上的有界算子：$\|T_m f\|_{L^p(\mathbb{R}^n)} \le C_{n, p, s}\,B\,\|f\|_{L^p(\mathbb{R}^n)}$。

**证明.** 显然条件 (1) 蕴含 $s = \lfloor n/2 \rfloor + 1 > n/2$ 时的条件 (2)，且因 $\sum_j \psi(2^{-j}\xi) = 1$ 与 $H^s(\mathbb{R}^n) \hookrightarrow L^\infty(\mathbb{R}^n)$（$s > n/2$），恒有 $\|m\|_\infty \lesssim B$，从而 $\|T_m\|_{L^2 \to L^2} \lesssim B$。下证核 $K = \mathcal{F}^{-1} m$ 满足定理 10.6 的 Hörmander 条件。

  按二进单位分解拆写 $m(\xi) = \sum_{j \in \mathbb{Z}} m_j(\xi)$（$m_j(\xi) \coloneqq m(\xi)\psi(2^{-j}\xi)$），空间核相应拆为 $K(x) = \sum_{j \in \mathbb{Z}} K_j(x)$，其中 $K_j(x) = 2^{nj}\widetilde{K}_j(2^j x)$ 且 $\widetilde{K}_j \coloneqq \mathcal{F}^{-1}\bigl(m(2^j \cdot)\psi\bigr)$。由 Cauchy–Schwarz 不等式与 Plancherel 定理，对任意半径 $R \ge 0$（注意 $s > n/2$ 保证 $(1+|x|)^{-2s}$ 可积）：
  
$$
\begin{aligned}
\int_{|x| \ge R} |\widetilde{K}_j(x)|\,\mathrm{d} x
    &\le \left(\int_{|x| \ge R} (1 + |x|)^{-2s}\,\mathrm{d} x\right)^{1/2} \bigl\|(1 + |x|)^s \widetilde{K}_j\bigr\|_{L^2} \\
    &\lesssim (1 + R)^{-(s - n/2)}\,\|m(2^j\cdot)\psi\|_{H^s}
     \lesssim B\,(1 + R)^{-(s - n/2)}.
\end{aligned}
$$

  特别取 $R = 0$ 并对 $\nabla\widetilde{K}_j = \mathcal{F}^{-1}\bigl(2\pi i \xi\, m(2^j\xi)\psi(\xi)\bigr)$ 重复同一步骤（$\psi$ 紧支故乘以 $2\pi i \xi$ 不破坏 $H^s$ 界），得 $\|\nabla \widetilde{K}_j\|_{L^1} \lesssim B$。现固定 $y \neq 0$，将级数按频率与 $|y|^{-1}$ 的大小拆为低频与高频两段：
  
- *低频段 $2^j |y| \le 1$*：由中值积分估计 $\int_{\mathbb{R}^n} |K_j(x-y) - K_j(x)|\,\mathrm{d} x \le |y|\,\|\nabla K_j\|_{L^1} = 2^j |y|\,\|\nabla\widetilde{K}_j\|_{L^1} \lesssim B\, 2^j |y|$，对 $2^j |y| \le 1$ 几何求和得 $\lesssim B$；
- *高频段 $2^j |y| > 1$*：在 $|x| \ge 2|y|$ 上恒有 $|x - y| \ge |y|$，故 $\int_{|x|\ge 2|y|} |K_j(x-y) - K_j(x)|\,\mathrm{d} x \le 2\int_{|u|\ge |y|} |K_j(u)|\,\mathrm{d} u = 2\int_{|v|\ge 2^j|y|} |\widetilde{K}_j(v)|\,\mathrm{d} v \lesssim B\,(2^j|y|)^{-(s - n/2)}$，因 $s - n/2 > 0$ 几何求和亦得 $\lesssim B$。

  两段相加即证 $\int_{|x|\ge 2|y|} |K(x-y) - K(x)|\,\mathrm{d} x \lesssim B$。调用定理 10.6 即得全部 $1 < p < \infty$ 有界性（例 10.8 的 Riesz 乘子 $-i\xi_j/|\xi|$ 与 Bessel 位势 $(1+|\xi|^2)^{-s/2}$ 皆为其直接特例）。 $\blacksquare$

### 10.3.2 Besov 空间、Triebel–Lizorkin 空间与 Bony 仿积分解

为对标第 15 章 Sobolev 空间并处理第 17 章非线性 PDE 及卷七第 3 章奇异随机微分方程中的函数乘积，我们引入非齐次 Littlewood–Paley 块算子：令低频投影 $\Delta_0 f \coloneqq \mathcal{F}^{-1}(\varphi\widehat{f})$（频域支集 $\{|\xi| \le 2\}$），对 $j \ge 1$ 令 $\Delta_j f \coloneqq P_j f = \mathcal{F}^{-1}(\psi_j \widehat{f})$（频域支集 $\{2^{j-1} \le |\xi| \le 2^{j+1}\}$），其中 $\varphi(\xi) + \sum_{j=1}^\infty \psi_j(\xi) \equiv 1$ 给出全空间分解 $f = \sum_{j=0}^\infty \Delta_j f$（在 $\mathcal{S}'(\mathbb{R}^n)$ 中）；同时记低频部分和 $S_m f \coloneqq \sum_{j=0}^{m-1} \Delta_j f$（$m \ge 1$，频域支集 $\{|\xi| \le 2^m\}$）。

> [!NOTE] 定义 10.11（Besov 空间 $B^s_{p,q}$ 与 Triebel–Lizorkin 空间 $F^s_{p,q}$）
> 设正则度指标 $s \in \mathbb{R}$，$1 \le p, q \le \infty$。对缓增分布 $f \in \mathcal{S}'(\mathbb{R}^n)$，按“先空间 $L^p$、后频率 $\ell^q$”与“先频率 $\ell^q$、后空间 $L^p$”两种次序分别定义 **Besov 空间**（Besov space）与 **Triebel–Lizorkin 空间**（Triebel–Lizorkin space，要求 $p < \infty$）：
>
> $$
> \begin{aligned}
> \|f\|_{B^s_{p, q}(\mathbb{R}^n)} &\coloneqq \left(\sum_{j=0}^{\infty} \Bigl(2^{js}\|\Delta_j f\|_{L^p(\mathbb{R}^n)}\Bigr)^q\right)^{1/q}, \\
>     \|f\|_{F^s_{p, q}(\mathbb{R}^n)} &\coloneqq \left\|\left(\sum_{j=0}^{\infty} \Bigl(2^{js}|\Delta_j f(\cdot)|\Bigr)^q\right)^{1/q}\right\|_{L^p(\mathbb{R}^n)}
> \end{aligned}
> $$
>
>   （当 $q = \infty$ 时 $\ell^q$ 求和改为 $\sup_{j \ge 0}$）。上述两空间均在等价范数意义下不依赖截断函数 $\varphi$ 的选取，且均为 Banach 空间。

> [!IMPORTANT] 命题 10.12（经典函数空间的 Littlewood–Paley 统一刻画）
> 在范数等价意义下，有如下核心等同与嵌入（与第 15 章分数阶 Sobolev 与 Besov 理论完全衔接，参见定义 15.10 与定理 15.11）：
>
> 1. **$L^2$-Sobolev 空间**：对一切 $s \in \mathbb{R}$，有 $B^s_{2, 2}(\mathbb{R}^n) = F^s_{2, 2}(\mathbb{R}^n) = H^s(\mathbb{R}^n)$（直接由 Plancherel 定理即见）；
> 2. **$L^p$-Sobolev 与 Bessel 位势空间**：对 $1 < p < \infty$ 与 $s \in \mathbb{R}$，由定理 10.9 与定理 10.10 得 $F^s_{p, 2}(\mathbb{R}^n) = (I - \Delta)^{-s/2} L^p(\mathbb{R}^n)$；特别地，对任意整数 $k \in \mathbb{N}_0$ 与 $1 < p < \infty$ 有 $F^k_{p, 2}(\mathbb{R}^n) = W^{k, p}(\mathbb{R}^n)$；
> 3. **Hölder–Zygmund 空间**：对非整数 $s > 0$，有 $B^s_{\infty, \infty}(\mathbb{R}^n) = C^{\lfloor s\rfloor,\, s - \lfloor s\rfloor}(\mathbb{R}^n)$（整数阶 $B^k_{\infty,\infty}$ 给出 Zygmund 空间 $\mathcal{C}^k_*$）；
> 4. **临界嵌入**：由 Bernstein 不等式，若 $1 \le p_1 \le p_2 \le \infty$ 且 $s_1 - \frac{n}{p_1} = s_2 - \frac{n}{p_2}$，则 $B^{s_1}_{p_1, q}(\mathbb{R}^n) \hookrightarrow B^{s_2}_{p_2, q}(\mathbb{R}^n)$。特别在临界阶处，对 $1 \le p < \infty$ 有 $B^{n/p}_{p, 1}(\mathbb{R}^n) \hookrightarrow C_0(\mathbb{R}^n) \cap L^\infty(\mathbb{R}^n)$，而 $p = \infty$ 时有 $B^0_{\infty,1}(\mathbb{R}^n) \hookrightarrow C_b(\mathbb{R}^n)$。当 $1 < p < \infty$ 时，经典临界 Sobolev 空间满足 $W^{n/p, p}(\mathbb{R}^n) \not\hookrightarrow L^\infty(\mathbb{R}^n)$，上述 $q = 1$ 精细 Besov 嵌入恰好弥补了这一端点缺口；相比之下，在 $p = 1$ 处沿 $n$ 个坐标依次积分即可直接给出 $W^{n, 1}(\mathbb{R}^n) \hookrightarrow C_0(\mathbb{R}^n) \cap L^\infty(\mathbb{R}^n)$。

当非线性偏微分方程或随机偏微分方程中出现两个低正则函数的乘积 $f g$ 时，借助非齐次二进块将其按频率高低关系拆分为三项，即为 **Bony 仿积分解**（paraproduct decomposition）：

> [!IMPORTANT] 定理 10.13（Bony 仿积分解与双线性正则估计）
> 对两个缓增分布 $f, g \in \mathcal{S}'(\mathbb{R}^n)$，将乘积 $fg = \sum_{j, k \ge 0} \Delta_j f \cdot \Delta_k g$ 形式地拆分为三项：
>
> $$
> f g = T_f g + T_g f + R(f, g),
> $$
>
>   其中**仿积算子**（paraproduct）与**共振余项**（resonant remainder）分别定义为
>
> $$
> \begin{aligned}
> T_f g &\coloneqq \sum_{k = 3}^{\infty} (S_{k-2} f)\,(\Delta_k g), \\
>     T_g f &\coloneqq \sum_{j = 3}^{\infty} (S_{j-2} g)\,(\Delta_j f), \\
>     R(f, g) &\coloneqq \sum_{|j - k| \le 2} (\Delta_j f)\,(\Delta_k g).
> \end{aligned}
> $$
>
>   则成立如下频率局域化与正则估计（设 $1 \le p, p_1, p_2, q, q_1, q_2 \le \infty$ 且 $\frac{1}{p} = \frac{1}{p_1} + \frac{1}{p_2},\; \frac{1}{q} = \frac{1}{q_1} + \frac{1}{q_2}$，临界共振估计另列次指标条件）：
>
> 1. **仿积无条件良定义**：每项 $(S_{k-2} f)(\Delta_k g)$ 的频率支集仍严格落在二进圆环 $\{2^{k-2} \le |\zeta| \le \frac{9}{4} \cdot 2^k\}$ 内。对一切 $s \in \mathbb{R}$ 有 $\|T_f g\|_{B^s_{p,q}} \lesssim \|f\|_{L^\infty}\|g\|_{B^s_{p,q}}$；更一般地，当 $s_1 < 0$ 时有 $\|T_f g\|_{B^{s_1 + s_2}_{p, q}} \lesssim \|f\|_{B^{s_1}_{p_1, q_1}} \|g\|_{B^{s_2}_{p_2, q_2}}$。
> 2. **共振项需正正则度之和**：每项 $(\Delta_j f)(\Delta_k g)$（$|j-k| \le 2$）的频率支集落入包含原点的球 $\{|\zeta| \le 5 \cdot 2^{\min(j,k)+1}\}$——高频相互抵消可落回低频。只要**正则度之和严格为正** $s_1 + s_2 > 0$，共振级数便绝对收敛并满足
>
> $$
> \|R(f, g)\|_{B^{s_1 + s_2}_{p, q}} \lesssim \|f\|_{B^{s_1}_{p_1, q_1}}\,\|g\|_{B^{s_2}_{p_2, q_2}}.
> $$
>
>     在临界情形 $s_1 + s_2 = 0$ 且 $\frac{1}{q_1} + \frac{1}{q_2} \ge 1$ 时，级数仍在 $L^p(\mathbb{R}^n)$ 中绝对收敛并映入 $B^0_{p, \infty}(\mathbb{R}^n)$；而当 $s_1 + s_2 < 0$ 时，对一般 $f \in B^{s_1}_{p_1, q_1}$ 与 $g \in B^{s_2}_{p_2, q_2}$，共振级数即使在分布意义下也未必收敛。

**证明核心机制.** (1) 由卷积频率支集加法，$(S_{k-2} f)(\Delta_k g)$ 的 Fourier 支集位于 $\{|\xi| \le 2^{k-2}\} + \{2^{k-1} \le |\eta| \le 2^{k+1}\} \subseteq \{2^{k-2} \le |\zeta| \le \frac{9}{4}\cdot 2^k\}$，故对每个固定的 $\ell$，$\Delta_\ell(T_f g)$ 至多与有限个相邻指标 $|k - \ell| \le 3$ 相互作用。利用 Hölder 不等式与 $\|S_{k-2} f\|_{L^\infty} \lesssim \|f\|_{L^\infty}$（当 $s_1 < 0$ 时，由 $2^{k s_1}\|S_{k-2} f\|_{L^{p_1}} \le \sum_{j < k-2} 2^{(k-j)s_1}\bigl(2^{j s_1}\|\Delta_j f\|_{L^{p_1}}\bigr)$ 对 $k$ 施用离散 Young 卷积得 $\ell^{q_1}$ 界，再与 $\Delta_k g$ 的 $\ell^{q_2}$ 界作 Hölder 配对）即得仿积界。
  (2) 记 $\widetilde{\Delta}_k=\sum_{j\ge0,\,|j-k|\le2}\Delta_j$。对共振项，$\Delta_\ell(R(f, g))$ 仅接收满足 $2^{\min(j,k)} \gtrsim 2^\ell$ 的高频对贡献。于是 $2^{\ell(s_1+s_2)}\|\Delta_\ell R(f,g)\|_{L^p} \lesssim \sum_{k \ge \ell - 4} 2^{(\ell - k)(s_1 + s_2)} \bigl(2^{k s_1}\|\Delta_k f\|_{L^{p_1}}\bigr)\bigl(2^{k s_2}\|\widetilde{\Delta}_k g\|_{L^{p_2}}\bigr)$；当 $s_1 + s_2 > 0$ 时，离散卷积核 $2^{-m(s_1+s_2)}\mathbf{1}_{m \ge -4} \in \ell^1$，应用 Young 离散卷积不等式即证估计。当 $s_1 + s_2 = 0$ 且 $\frac{1}{q_1} + \frac{1}{q_2} \ge 1$ 时，由 Hölder 不等式与 $\ell^{q}$ 嵌套得 $\sum_{|j-k|\le 2} \|\Delta_j f\,\Delta_k g\|_{L^p} \lesssim \|f\|_{B^{s_1}_{p_1, q_1}}\|g\|_{B^{s_2}_{p_2, q_2}}$，故级数在 $L^p \hookrightarrow B^0_{p, \infty}$ 中绝对收敛。反之，若 $s_1 + s_2 < 0$，取频域支集靠近原点的非零实函数 $\chi \in \mathcal{S}(\mathbb{R}^n)$，令 $f = \sum_{k\ge 4} 2^{-k s_1} k^{-2} e^{2\pi i 2^k e_1\cdot x}\chi(x)$ 与 $g = \sum_{k\ge 4} 2^{-k s_2} k^{-2} e^{-2\pi i 2^k e_1\cdot x}\chi(x)$，则 $f \in B^{s_1}_{p_1, q_1}$、$g \in B^{s_2}_{p_2, q_2}$，但对角共振和 $\sum_{k\ge 4} 2^{-k(s_1+s_2)} k^{-4}\chi(x)^2$ 在分布意义下发散至 $+\infty$，证实 $s_1 + s_2 > 0$ 为尖锐阈值。 $\blacksquare$

Bony 分解在现代非线性分析中具有两项标志性推论：(1) 对 $s > 0$，合并三项立得第 17 章非线性 PDE 常用的**温和乘积估计（Moser 估计）** $\|fg\|_{H^s} \lesssim \|f\|_{L^\infty}\|g\|_{H^s} + \|g\|_{L^\infty}\|f\|_{H^s}$（从而 $H^s(\mathbb{R}^n)$ 在 $s > n/2$ 时构成 Banach 代数）；(2) 当 $s_1 + s_2 \le 0$ 时，仿积 $T_f g$ 与 $T_g f$ 仍无障碍良定义，全部奇异性仅集中于共振项 $R(f, g)$——例如对正则度为 $\alpha$ 的随机路径与 $\alpha - 1$ 阶导数的乘积，条件 $s_1 + s_2 = 2\alpha - 1 > 0 \iff \alpha > \frac{1}{2}$ 正是卷七第 3 章 Young 积分与粗糙路径理论的精确临界阈值。

### 10.3.3 端点空间 $H^1(\mathbb{R}^n)$ 与 $\mathrm{BMO}(\mathbb{R}^n)$ 及其 Fefferman 对偶

一般而言，Calderón–Zygmund 奇异积分算子在 $p = 1$ 与 $p = \infty$ 端点处未必强有界，典型例子如 Hilbert 变换满足 $H(\mathbf{1}_{[0,1]})(x) = \frac{1}{\pi}\ln\left|\frac{x}{x-1}\right|$，既无界又不可积。为此，现代调和分析引入以下两个端点替代空间：

> [!NOTE] 定义 10.14（有界平均振荡空间 $\mathrm{BMO}(\mathbb{R}^n)$ 与实变 Hardy 空间 $H^1(\mathbb{R}^n)$）
> 1. 对 $f \in L^1_{\mathrm{loc}}(\mathbb{R}^n)$ 与立方体 $Q \subset \mathbb{R}^n$，记均值 $f_Q \coloneqq \frac{1}{|Q|}\int_Q f$。称 $f \in \mathrm{BMO}(\mathbb{R}^n)$（**有界平均振荡**），若
>
> $$
> \|f\|_{\mathrm{BMO}} \coloneqq \sup_{Q} \frac{1}{|Q|}\int_Q |f(x) - f_Q|\,\mathrm{d} x < \infty.
> $$
>
>     在模去常函数意义下，$(\mathrm{BMO}(\mathbb{R}^n), \|\cdot\|_{\mathrm{BMO}})$ 为 Banach 空间，严格包含 $L^\infty(\mathbb{R}^n)$（$\|f\|_{\mathrm{BMO}} \le 2\|f\|_{L^\infty}$），标志性无界成员是 $\ln|x| \in \mathrm{BMO}(\mathbb{R}^n) \setminus L^\infty(\mathbb{R}^n)$（习题 10.3）。
> 2. 固定 $\phi \in \mathcal{S}(\mathbb{R}^n)$ 满足 $\int \phi = 1$，记 $\phi_t(x) = t^{-n}\phi(x/t)$。定义**实变 Hardy 空间**为
>
> $$
> H^1(\mathbb{R}^n) \coloneqq \Bigl\{f \in L^1(\mathbb{R}^n) \;\Big|\; \|f\|_{H^1} \coloneqq \Bigl\|\sup_{t>0} |\phi_t * f|\Bigr\|_{L^1(\mathbb{R}^n)} < \infty\Bigr\}.
> $$
>
>     $H^1(\mathbb{R}^n)$ 严格含于 $L^1(\mathbb{R}^n)$（任何 $f \in H^1$ 必具零均值 $\int_{\mathbb{R}^n} f = 0$），并等价地刻画为：① Riesz 变换刻画：$f \in L^1$ 且 $R_j f \in L^1$（$j=1,\dots,n$）；② **原子分解**：$f = \sum_k \lambda_k a_k$（$\sum|\lambda_k| < \infty$），其中每个**原子**满足 $\operatorname{supp} a_k \subseteq Q_k$、$\|a_k\|_\infty \le |Q_k|^{-1}$ 且 $\int_{Q_k} a_k = 0$。

> [!IMPORTANT] 命题 10.15（Calderón–Zygmund 算子映 $L^\infty(\mathbb{R}^n)$ 入 $\mathrm{BMO}(\mathbb{R}^n)$）
> 设 $T$ 为定理 10.6 中的奇异积分算子。若 $f \in L^\infty(\mathbb{R}^n)$，则（在模去常数意义下）$Tf \in \mathrm{BMO}(\mathbb{R}^n)$ 且 $\|Tf\|_{\mathrm{BMO}} \le C_n(A + B)\|f\|_{L^\infty}$。

**证明.** 采用等价的球平均 $\mathrm{BMO}$ 范数：先设 $f$ 紧支。任取球 $B_0 = B_r(x_0)$，只需寻找常数 $c_{B_0}$ 使 $\frac{1}{|B_0|}\int_{B_0} |Tf - c_{B_0}| \lesssim (A+B)\|f\|_\infty$（三角不等式随即给出 $\frac{1}{|B_0|}\int_{B_0} |Tf - (Tf)_{B_0}| \le \frac{2}{|B_0|}\int_{B_0} |Tf - c_{B_0}|$）。将 $f$ 拆为近部 $f_1 \coloneqq f\mathbf{1}_{2B_0}$ 与远部 $f_2 \coloneqq f\mathbf{1}_{\mathbb{R}^n\setminus 2B_0}$。对近部由 Cauchy–Schwarz 与 $L^2$ 有界性：
  
$$
\begin{aligned}
\frac{1}{|B_0|}\int_{B_0} |Tf_1| &\le \frac{\|Tf_1\|_{L^2}}{|B_0|^{1/2}} \\
    &\le \frac{A\|f_1\|_{L^2}}{|B_0|^{1/2}} \le 2^{n/2} A\|f\|_{L^\infty}.
\end{aligned}
$$

  对远部，取 $c_{B_0} \coloneqq \int_{\mathbb{R}^n\setminus 2B_0} K(x_0 - y) f(y)\,\mathrm{d} y$。对一切 $x \in B_0$ 与 $y \notin 2B_0$ 恒有 $|x_0 - y| \ge 2|x - x_0|$，调用 Hörmander 条件即得逐点界：
  
$$
\begin{aligned}
|Tf_2(x) - c_{B_0}|
    &\le \int_{|x_0-y|\ge 2|x-x_0|} |K(x-y) - K(x_0-y)|\,\|f\|_{L^\infty}\,\mathrm{d} y \\
    &\le B\|f\|_{L^\infty}.
\end{aligned}
$$

  在 $B_0$ 上取平均并与近部相加，得球平均振荡不超过 $2(2^{n/2}A + B)\|f\|_{L^\infty}$，从而 $\|Tf\|_{\mathrm{BMO}} \le C_n(A + B)\|f\|_{L^\infty}$。 对一般 $f\in L^\infty$，先截断到递增大球。减去相应的 $c_{B_0}$ 后，近部最终不变，远部由上述可积差值核控制，在 $L^1(B_0)$ 中收敛。不同球上的局部极限在交叠处只差常数，沿同心球穷竭即可拼成模常数的 $Tf$，估计保持不变。 $\blacksquare$

> [!IMPORTANT] 定理 10.16（John–Nirenberg 指数衰减与 Fefferman 对偶定理）
> 1. **John–Nirenberg 不等式**：存在仅依赖维数的常数 $c_1, c_2 > 0$，使对一切 $f \in \mathrm{BMO}(\mathbb{R}^n)$、立方体 $Q \subset \mathbb{R}^n$ 及 $\lambda > 0$，
>
> $$
> \bigl|\{x \in Q \mid |f(x) - f_Q| > \lambda\}\bigr| \le c_1 |Q|\,\exp\!\left(-\frac{c_2 \lambda}{\|f\|_{\mathrm{BMO}}}\right).
> $$
>
>     （这说明 $\mathrm{BMO}$ 函数的局部偏离呈指数尾衰减，对数奇性 $\ln|x|$ 是 $\mathrm{BMO}$ 所能允许的临界奇性。）
> 2. **Fefferman 对偶定理**：$H^1(\mathbb{R}^n)$ 的连续对偶空间典范同构于 $\mathrm{BMO}(\mathbb{R}^n)$：
>
> $$
> \bigl(H^1(\mathbb{R}^n)\bigr)^* \cong \mathrm{BMO}(\mathbb{R}^n).
> $$

 在原子分解下，Fefferman 对偶的“简单方向”一目了然：对支集在 $Q$ 上且零均值的 $H^1$-原子 $a$，有 $|\int f a| = |\int_Q (f - f_Q) a| \le |Q|^{-1}\int_Q |f - f_Q| \le \|f\|_{\mathrm{BMO}}$；由此借助命题 10.15（应用于伴随算子 $T^*$）与对偶性，立见定理 10.6 中的每个 Calderón–Zygmund 算子均有界地将 $H^1(\mathbb{R}^n)$ 映入 $L^1(\mathbb{R}^n)$。若 $T$ 进一步为卷积型（平移不变）Calderón–Zygmund 算子（如 Hilbert 与 Riesz 变换；非卷积标准 C–Z 算子则须满足消去条件 $T(1) = T^*(1) = 0$），则由 $T$ 与 Riesz 变换可交换及对偶性，它亦有界映 $H^1(\mathbb{R}^n) \to H^1(\mathbb{R}^n)$ 与 $\mathrm{BMO}(\mathbb{R}^n) \to \mathrm{BMO}(\mathbb{R}^n)$，由此补全端点谱系：

| **空间谱系** | $H^1 \subsetneq L^1$ | $L^p$（$1<p<\infty$） | $L^\infty \subsetneq \mathrm{BMO}$ |
| --- | --- | --- | --- |
| **卷积 C–Z 算子** | $H^1 \to H^1 \hookrightarrow L^1$；$L^1 \to L^{1,\infty}$ | $L^p \to L^p$（强有界） | $L^\infty \to \mathrm{BMO}$；$\mathrm{BMO} \to \mathrm{BMO}$ |
| **对偶配对** | $(H^1)^* \cong \mathrm{BMO}$ | $(L^p)^* \cong L^{p'}$ | $(L^1)^* \cong L^\infty$ |

### 10.3.4 振荡积分、van der Corput 引理与稳相渐近法

考察含大频率参数 $\lambda > 0$ 的**振荡积分**

$$
I(\lambda) \coloneqq \int_{\mathbb{R}^n} e^{i\lambda \phi(x)}\,a(x)\,\mathrm{d} x,
$$

其中实相位 $\phi \in C^\infty(\mathbb{R}^n, \mathbb{R})$，振幅 $a \in C_c^\infty(\mathbb{R}^n, \mathbb{C})$。当 $\lambda \to +\infty$ 时，复指数 $e^{i\lambda\phi(x)}$ 高速旋转，除非相位停驻（$\nabla\phi = 0$），相邻贡献将相互抵消。

> [!IMPORTANT] 命题 10.17（非驻相快速衰减原理）
> 若对一切 $x \in \operatorname{supp} a$ 均有 $\nabla\phi(x) \neq 0$，则对任意整数 $N \ge 0$ 存在 $C_N > 0$ 使 $|I(\lambda)| \le C_N (1 + \lambda)^{-N}$（$\forall \lambda > 0$）。

**证明.** 在 $\operatorname{supp} a$ 邻域内定义一阶微分算子 $L \coloneqq \frac{1}{i\lambda|\nabla\phi|^2}\nabla\phi \cdot \nabla$，显然 $L(e^{i\lambda\phi}) = e^{i\lambda\phi}$。连续分部积分 $N$ 次（因 $a \in C_c^\infty$ 无边界项）得
  
$$
I(\lambda) = \int_{\mathbb{R}^n} e^{i\lambda\phi(x)}\,(L^*)^N a(x)\,\mathrm{d} x,
$$

  其中形式转置 $L^* g = -\frac{1}{i\lambda}\operatorname{div}\bigl(\frac{\nabla\phi}{|\nabla\phi|^2} g\bigr)$ 每作用一次就提取出一个 $\lambda^{-1}$ 因子，同时保持支集含于 $\operatorname{supp} a$ 且光滑，故 $|I(\lambda)| \le C_N' \lambda^{-N}$；结合平凡界 $|I(\lambda)| \le \|a\|_{L^1}$ 即得证。 $\blacksquare$

若相位存在驻点（$\phi'(x_0) = 0$），相消速度就取决于相位在驻点处“有多弯曲”（高阶导数非零阶数 $k$）。一维定量估计的基石是如下引理：

> [!IMPORTANT] 引理 10.18（van der Corput 引理（$k = 1, 2$ 完整证明））
> 设实函数 $\phi \in C^2([a, b], \mathbb{R})$，$k \in \{1, 2\}$，满足 $|\phi^{(k)}(x)| \ge 1$（$\forall x \in [a, b]$）；当 $k = 1$ 时额外假设 $\phi'$ 在 $[a, b]$ 上单调。则对一切 $\lambda > 0$，有与区间长度无关的一致界：
>
> $$
> \left|\int_a^b e^{i\lambda\phi(x)}\,\mathrm{d} x\right| \le c_k\,\lambda^{-1/k} \qquad (c_1 = 3,\; c_2 = 8).
> $$
>
>   进一步，若 $\psi \in C^1([a, b], \mathbb{C})$，则
>
> $$
> \begin{aligned}
> \left|\int_a^b e^{i\lambda\phi(x)}\,\psi(x)\,\mathrm{d} x\right|
>     &\le c_k\,\lambda^{-1/k}\!\left(|\psi(b)| + \int_a^b |\psi'(x)|\,\mathrm{d} x\right).
> \end{aligned}
> $$

**证明.** **情形 $k = 1$**：不妨设 $\phi'(x) \ge 1$ 且单调。利用 $e^{i\lambda\phi} = \frac{1}{i\lambda\phi'}\frac{\mathrm{d}}{\mathrm{d} x}(e^{i\lambda\phi})$ 分部积分：
  
$$
\int_a^b e^{i\lambda\phi(x)}\,\mathrm{d} x
    = \left[\frac{e^{i\lambda\phi(x)}}{i\lambda\phi'(x)}\right]_a^b
    - \frac{1}{i\lambda}\int_a^b e^{i\lambda\phi(x)}\,\frac{\mathrm{d}}{\mathrm{d} x}\!\left(\frac{1}{\phi'(x)}\right)\mathrm{d} x.
$$

  首项模 $\le \frac{1}{\lambda}(\frac{1}{\phi'(b)} + \frac{1}{\phi'(a)}) \le \frac{2}{\lambda}$。关键之处在于 $\phi'$ 单调 $\implies \frac{\mathrm{d}}{\mathrm{d} x}(1/\phi')$ 在 $[a, b]$ 上**恒不变号**，于是绝对值可移出积分号：
  
$$
\int_a^b \left|\frac{\mathrm{d}}{\mathrm{d} x}\!\left(\frac{1}{\phi'(x)}\right)\right|\mathrm{d} x
    = \left|\frac{1}{\phi'(b)} - \frac{1}{\phi'(a)}\right| \le 1.
$$

  相加即得 $\left|\int_a^b e^{i\lambda\phi}\,\mathrm{d} x\right| \le \frac{3}{\lambda}$。

  **情形 $k = 2$**：不妨设 $\phi''(x) \ge 1$，故 $\phi'$ 严格递增，从而 $|\phi'|$ 在某唯一点 $x_0 \in [a, b]$ 处取达最小值。任取待定半径 $\delta > 0$，挖去开区间 $I_\delta \coloneqq (x_0 - \delta, x_0 + \delta) \cap [a, b]$：
  
- 在 $I_\delta$ 上采用平凡界：$\left|\int_{I_\delta} e^{i\lambda\phi}\,\mathrm{d} x\right| \le |I_\delta| \le 2\delta$。
- 剩余部分 $[a, b] \setminus I_\delta$ 至多由两段闭区间 $J_1 \subseteq [a, x_0 - \delta]$ 与 $J_2 \subseteq [x_0 + \delta, b]$ 组成。若 $J_2$ 非空，则必有 $\phi'(x_0) \ge 0$（否则 $x_0 < b$ 处 $|\phi'|$ 还可向右侧减小），故对一切 $x \in J_2$ 有 $\phi'(x) = \phi'(x_0) + \int_{x_0}^x \phi''(t)\,\mathrm{d} t \ge x - x_0 \ge \delta$；同理若 $J_1$ 非空，必有 $\phi'(x_0) \le 0$，故对一切 $x \in J_1$ 有 $\phi'(x) \le -\delta$。在 $J_1, J_2$ 上 $\phi'$ 均严格递增且 $|\phi'| \ge \delta$，将相位缩放为 $\phi/\delta$（等效参数 $\lambda\delta$）施用 $k = 1$ 结论，得
    
$$
\begin{aligned}
\left|\int_{J_1} e^{i\lambda\phi}\,\mathrm{d} x\right| + \left|\int_{J_2} e^{i\lambda\phi}\,\mathrm{d} x\right|
      &\le \frac{3}{\lambda\delta} + \frac{3}{\lambda\delta} = \frac{6}{\lambda\delta}.
\end{aligned}
$$

  合并并选取平衡尺度 $\delta = \lambda^{-1/2}$，立得 $\left|\int_a^b e^{i\lambda\phi}\,\mathrm{d} x\right| \le 2\delta + \frac{6}{\lambda\delta} = 8\lambda^{-1/2}$。

  **含振幅 $\psi$ 的推广**：令 $F(x) \coloneqq \int_a^x e^{i\lambda\phi(t)}\,\mathrm{d} t$，则 $|F(x)| \le c_k \lambda^{-1/k}$ 且 $F(a) = 0$。分部积分 $\int_a^b F'\psi = F(b)\psi(b) - \int_a^b F\psi'$ 后取模即证。 $\blacksquare$

 （沿同一“挖去小邻域 + 缩放平衡 $\delta$”归纳法，可证明任意阶 $k \ge 2$ 均有 $|\int_a^b e^{i\lambda\phi}\,\mathrm{d} x| \le c_k \lambda^{-1/k}$；注意 $k = 1$ 时去掉 $\phi'$ 单调性将导致 $1/\phi'$ 剧烈振荡，结论失效。）

当高维相位 $\phi$ 的驻点为非退化临界点时，我们甚至可以写出精确主项与任意高阶渐近展开：

> [!IMPORTANT] 定理 10.19（高维稳相渐近公式（Method of Stationary Phase））
> 设 $\phi \in C^\infty(\mathbb{R}^n, \mathbb{R})$ 在 $a \in C_c^\infty(\mathbb{R}^n)$ 的支集内只有一个驻点 $x_0$，且它是**非退化的**（即 $\nabla\phi(x_0) = 0$ 且 Hessian 矩阵 $H \coloneqq D^2\phi(x_0)$ 可逆），记 $H$ 的符号差为 $\sigma \coloneqq n_+ - n_-$（正、负特征值个数之差）。则当 $\lambda \to +\infty$ 时，
>
> $$
> \begin{aligned}
> \int_{\mathbb{R}^n} e^{i\lambda\phi(x)}\,a(x)\,\mathrm{d} x
>     &= \left(\frac{2\pi}{\lambda}\right)^{n/2} \frac{e^{i\lambda\phi(x_0) + i\frac{\pi}{4}\sigma}}{|\det D^2\phi(x_0)|^{1/2}}\,a(x_0) \\
>     &\quad + O(\lambda^{-n/2 - 1}).
> \end{aligned}
> $$

 **推导骨架**：先用单位分解将 $a$ 拆成 $x_0$ 的小邻域部分与外部部分（后者由命题 10.17 呈 $O(\lambda^{-N})$ 衰减）。在 $x_0$ 附近借 Morse 引理作局部光滑变量替换将相位拉直为标准二次型 $\phi(y) = \phi(x_0) + \frac{1}{2}\sum_{j=1}^n \mu_j y_j^2$（$\mu_j$ 为 $H$ 的特征值，Jacobian 在 $0$ 处为 $1$）。利用一维 Fresnel 高斯积分的 Fourier 变换（$\varepsilon \to 0^+$ 正则化）：

$$
\begin{aligned}
\int_\mathbb{R} e^{i\frac{\lambda\mu}{2} y^2} b(y)\,\mathrm{d} y
  &= \sqrt{\frac{2\pi}{\lambda|\mu|}}\,e^{i\frac{\pi}{4}\operatorname{sgn}(\mu)} \\
  &\quad \cdot \int_\mathbb{R} e^{-i\frac{2\pi^2}{\lambda\mu}\xi^2}\,\widehat{b}(\xi)\,\mathrm{d}\xi,
\end{aligned}
$$

将右端指数按 $\lambda^{-1}$ Taylor 展开，首项 $\int \widehat{b}(\xi)\,\mathrm{d}\xi = b(0)$ 恰给出主项系数，次项为 $O(\lambda^{-3/2})$，逐维相乘即得定理公式。

> **注 10.20（与第 17 章色散 PDE 及第 18 章微局部分析的联系）**：
  自由 Schrödinger 方程 $i\partial_t u + \Delta u = 0$ 的解由卷积核 $K_t(x) = \int_{\mathbb{R}^n} e^{2\pi i x\cdot\xi - 4\pi^2 i t|\xi|^2}\,\mathrm{d}\xi$ 给出。相位对 $\xi$ 的 Hessian 恰为 $-8\pi^2 t I_n$，由稳相/Fresnel 公式立即读出关键的**色散衰减估计** $\|e^{it\Delta}f\|_{L^\infty(\mathbb{R}^n)} \le (4\pi|t|)^{-n/2}\|f\|_{L^1(\mathbb{R}^n)}$——它将与第 6 章插值结合，在第 17 章导出 Strichartz 估计；同时，稳相展开也是第 18 章拟微分算子复合符号渐近展开的计算核心。

## 10.4 数值实验：Hilbert 变换、Littlewood–Paley 频带拆解与稳相衰减

——

#### Python / NumPy / SciPy：Hilbert 主值、二进频带重构与稳相标度律

下方脚本依次完成三项调和分析数值实验：(1) 在零均值测试函数 $f(x) = \frac{1-x^2}{(1+x^2)^2} \in H^1(\mathbb{R})$ 上对比 FFT 乘子法 $\widehat{Hf}(\xi) = -i\operatorname{sgn}(\xi)\widehat{f}(\xi)$ 与交错半网格离散主值卷积 $y_j = x_j + \frac{1}{2}\Delta x$（利用反对称网格自动抵消 $1/(x-y)$ 奇点），验证精确解 $Hf(x) = \frac{2x}{(1+x^2)^2}$、$L^2$ 等距与 $H^2 f = -f$；(2) 用 $C^\infty$ 过渡函数构造一维 Littlewood–Paley 单位分解 $\sum_j \psi_j = 1$，验证机器精度级重构及平方函数比值 $\|Sf\|_{L^p}/\|f\|_{L^p}$ 在 $p \in \{1.5, 2.0, 4.0\}$ 下的稳定性；(3) 用高精度数值积分测量振荡积分 $I(\lambda) = \int_{-1}^1 e^{i\lambda x^2} e^{-x^2}\,\mathrm{d} x$，检验 $\lambda^{1/2}|I(\lambda)| \to \sqrt{\pi}$、相位 $\arg I(\lambda) \to \pi/4$ 与对数斜率 $-0.5$。

```python
import numpy as np
from scipy.integrate import quad

def demo_hilbert() -> None:
    N, L = 4096, 64.0
    dx = 2.0 * L / N
    x = -L + np.arange(N) * dx
    y = x + 0.5 * dx  # 交错半网格实现主值对称抵消
    f_x = (1.0 - x ** 2) / ((1.0 + x ** 2) ** 2)
    f_y = (1.0 - y ** 2) / ((1.0 + y ** 2) ** 2)
    hf_exact = 2.0 * x / ((1.0 + x ** 2) ** 2)
    xi = np.fft.fftfreq(N, d=dx)
    mult = -1j * np.sign(xi)
    hf_fft = np.real(np.fft.ifft(mult * np.fft.fft(f_x)))
    h2f = np.real(np.fft.ifft(mult * np.fft.fft(hf_fft)))
    win = np.where(np.abs(x) <= 8.0)[0]
    hf_pv = np.array([
        (dx / np.pi) * np.sum(f_y / (x[i] - y)) for i in win
    ])
    err_fft = np.max(np.abs(hf_fft[win] - hf_exact[win]))
    err_pv = np.max(np.abs(hf_pv - hf_exact[win]))
    n_f = np.sqrt(np.sum(f_x ** 2) * dx)
    n_hf = np.sqrt(np.sum(hf_fft ** 2) * dx)
    err_h2 = np.max(np.abs(h2f[win] + f_x[win]))
    print(f"Hilbert err: FFT={err_fft:.3e}, p.v.={err_pv:.3e}")
    print(f"L2 diff={abs(n_hf - n_f):.3e}, ||H2f+f||={err_h2:.3e}")

def demo_littlewood_paley() -> None:
    M = 2048
    t = np.linspace(0.0, 1.0, M, endpoint=False)
    env = np.exp(-200.0 * (t - 0.5) ** 2)
    sig = (np.sin(2.0 * np.pi * 5 * t)
           + 0.7 * np.cos(2.0 * np.pi * 23 * t)
           + 0.4 * env * np.cos(2.0 * np.pi * 95 * t))
    sig -= np.mean(sig)
    freqs = np.abs(np.fft.fftfreq(M, d=1.0 / M))
    def bump(r: np.ndarray) -> np.ndarray:
        out = np.zeros_like(r, dtype=float)
        out[r <= 1.0] = 1.0
        mid = (r > 1.0) & (r < 2.0)
        u = r[mid] - 1.0
        a, b = np.exp(-1.0 / u), np.exp(-1.0 / (1.0 - u))
        out[mid] = b / (a + b)
        return out
    F_sig = np.fft.fft(sig)
    psi_sum = bump(freqs / 2.0)
    blocks = [np.real(np.fft.ifft(F_sig * psi_sum))]
    for j in range(1, 11):
        psi_j = bump(freqs / (2.0 ** (j + 1))) - bump(freqs / (2.0 ** j))
        psi_sum += psi_j
        blocks.append(np.real(np.fft.ifft(F_sig * psi_j)))
    blocks_arr = np.array(blocks)
    Sf = np.sqrt(np.sum(blocks_arr ** 2, axis=0))
    rec_err = np.max(np.abs(np.sum(blocks_arr, axis=0) - sig))
    print(f"LP recon err={rec_err:.2e}")
    for p in [1.5, 2.0, 4.0]:
        lp_s = np.mean(Sf ** p) ** (1.0 / p)
        lp_f = np.mean(np.abs(sig) ** p) ** (1.0 / p)
        print(f"p={p:.1f}: ||Sf||p / ||f||p = {lp_s / lp_f:.4f}")

def demo_stationary_phase() -> None:
    lams = np.array([20.0, 80.0, 320.0, 1280.0])
    mags = []
    for lam in lams:
        f_re = lambda x: np.cos(lam * x * x) * np.exp(-x * x)
        f_im = lambda x: np.sin(lam * x * x) * np.exp(-x * x)
        re_v, _ = quad(f_re, -1.0, 1.0, limit=400)
        im_v, _ = quad(f_im, -1.0, 1.0, limit=400)
        val = re_v + 1j * im_v
        mags.append(abs(val))
        sc = np.sqrt(lam) * abs(val)
        ang = np.angle(val)
        print(f"lam={lam:6.1f}: sqrt(lam)|I|={sc:.5f}, arg={ang:.5f}")
    slope = np.polyfit(np.log(lams), np.log(mags), 1)[0]
    print(f"Log-log decay slope: {slope:.4f} (theory -0.5000)")

if __name__ == "__main__":
    demo_hilbert()
    demo_littlewood_paley()
    demo_stationary_phase()
```

  **现象解读**：对零均值测试函数 $f(x) = \frac{1-x^2}{(1+x^2)^2}$，FFT 乘子法与交错半网格离散主值卷积在 $[-8, 8]$ 上的最大误差分别低至 $1.36 \times 10^{-5}$ 与 $6.54 \times 10^{-6}$，$L^2$ 范数等距偏差仅 $4.30 \times 10^{-6}$（提示：若函数均值非零，离散 FFT 的 $\xi = 0$ 截断会剔除直流分量，这恰是 $H^1$ 零均值结构的数值映照）。Littlewood–Paley 频带重构误差为 $8.88 \times 10^{-16}$，且 $\|Sf\|_{L^p}/\|f\|_{L^p}$ 在 $p = 1.5, 2.0, 4.0$ 上稳定保持在 $0.9228,\, 0.8728,\, 0.7702$。在振荡积分实验中，$\lambda^{1/2}|I(\lambda)|$ 从 $\lambda=20$ 处的 $1.79846$ 收敛至 $\lambda=1280$ 处的 $1.76679$（理论值 $\sqrt{\pi} \approx 1.77245$），相位 $\arg I(\lambda)$ 收敛至 $0.78986$（理论值 $\pi/4 \approx 0.78540$），双对数回归斜率为 $-0.5036$，与稳相标度律 $\lambda^{-1/2}$ 一致。

——

> [!NOTE] 多维视角：现代调和分析的标度与分解方法
> - **几何与频域结合**：Calderón–Zygmund 理论将几何覆盖、$L^2$ Fourier 乘子与 Marcinkiewicz 插值（第 6 章）结合起来，把 $L^p$ 奇异积分有界性归结为弱 $(1,1)$ 与 $L^2$ 两项估计。
> - **与椭圆及色散 PDE 的接口**：Riesz 变换直接给出椭圆二阶导数 $L^p$ 估计（第 16 章），Littlewood–Paley 二进块用于刻画现代 Sobolev/Besov 正则空间（第 15 章），而 van der Corput 引理与稳相渐近则是色散方程衰减估计（第 17 章）与微局部拟微分演算（第 18 章）的基础。
> - **端点对偶结构**：$H^1 \subsetneq L^1$ 与 $L^\infty \subsetneq \mathrm{BMO}$ 的对偶结构表明，通过零均值条件可保持奇异积分的闭合性，而以平均振荡替代逐点有界性则可刻画其对偶端点空间。

## 本章习题

1. **10.1** **[基础]**
    设 $f \in L^1(\mathbb{R}^n)$ 满足 $\|f\|_{L^1(\mathbb{R}^n)} > 0$。证明存在常数 $c > 0$ 与 $R > 0$，使得对一切 $|x| \ge R$ 均有 $Mf(x) \ge c|x|^{-n}$，由此严格推出 $Mf \notin L^1(\mathbb{R}^n)$（故 Hardy–Littlewood 极大算子不在 $L^1(\mathbb{R}^n)$ 上有界）。
2. **10.2** **[基础]**
    显式计算区间示性函数 $\mathbf{1}_{[a, b]}$（$a < b$）的 Hilbert 变换 $H(\mathbf{1}_{[a, b]})(x)$，验证其既不属于 $L^1(\mathbb{R})$ 也不属于 $L^\infty(\mathbb{R})$，并直接利用命题 10.15（或直接计算）说明 $H(\mathbf{1}_{[a, b]}) \in \mathrm{BMO}(\mathbb{R})$。
3. **10.3** **[进阶]**
    证明：(a) 对任意维数 $n \ge 1$，无界函数 $f(x) = \ln|x|$ 属于 $\mathrm{BMO}(\mathbb{R}^n)$（提示：利用伸缩与平移不变性将所有球分为“靠近原点”与“远离原点”两类）；(b) 与之相反，在一维实直线上，函数 $g(x) = \operatorname{sgn}(x)\ln|x|$ **不属于** $\mathrm{BMO}(\mathbb{R})$（说明符号翻转会破坏对数奇性的均值抵消）。
4. **10.4** **[进阶]**
    对任意 $u \in C_c^\infty(\mathbb{R}^n)$，利用例 10.8 中的 Riesz 变换恒等式 $\partial_j \partial_k u = -R_j R_k(\Delta u)$，证明：(a) 对每个 $1 < p < \infty$ 均有 Calderón–Zygmund 估计 $\sum_{j,k=1}^n \|\partial_j\partial_k u\|_{L^p(\mathbb{R}^n)} \le C_{n,p}\|\Delta u\|_{L^p(\mathbb{R}^n)}$；(b) 在 $p = 2$ 时借助 Plancherel 定理证明精确的 **Hessian $L^2$ 等距恒等式**：
    
$$
\sum_{j,k=1}^{n} \|\partial_j \partial_k u\|_{L^2(\mathbb{R}^n)}^2 = \|\Delta u\|_{L^2(\mathbb{R}^n)}^2.
$$
5. **10.5** **[挑战]**
    （**Airy 振荡积分的色散衰减**）考虑 Airy 函数的反常振荡积分表示 $\operatorname{Ai}(s) = \frac{1}{2\pi}\int_{-\infty}^\infty e^{i(t^3/3 + s t)}\,\mathrm{d} t$。对 $s = -R < 0$（$R \ge 1$），作换元 $t = R^{1/2} u$ 化为
    
$$
\begin{aligned}
\operatorname{Ai}(-R) &= \frac{R^{1/2}}{2\pi}\int_{-\infty}^{\infty} e^{i\lambda\phi(u)}\,\mathrm{d} u, \\
      \lambda &= R^{3/2}, \qquad \phi(u) = \frac{u^3}{3} - u.
\end{aligned}
$$

    将积分轴拆分为中段 $[-1/2, 0] \cup [0, 1/2]$（满足 $|\phi'(u)| \ge \frac{3}{4}$ 且 $\phi'$ 在两半段各自单调）与两侧 $|u| \ge \frac{1}{2}$（含两驻点 $u = \pm 1$，满足 $|\phi''(u)| = 2|u| \ge 1$），直接施用 van der Corput 引理（引理 10.18，在无穷远处取截断极限）证明一致衰减界 $|\operatorname{Ai}(-R)| \lesssim R^{-1/4}$（$\forall R \ge 1$）。
6. **10.6** **[编程]**
    编写 Python 脚本：(a) 在二维周期网格 $[-8, 8]^2$ 上通过 2D FFT 构造 Riesz 乘子 $R_1, R_2$，对测试函数 $u(x, y) = (xy + \frac{1}{2}x^2)e^{-\frac{1}{2}(x^2+y^2)}$ 数值验证恒等式 $\partial_x\partial_y u = -R_1 R_2(\Delta u)$ 及习题 10.4(b) 中的 Hessian $L^2$ 等距 $\sum_{j,k}\|\partial_j\partial_k u\|_2^2 = \|\Delta u\|_2^2$；(b) 对 $R \in [2, 100]$ 比较 Airy 函数 $\operatorname{Ai}(-R)$（调用 `scipy.special.airy`）、截断振荡积分数值计算与稳相渐近公式 $\pi^{-1/2} R^{-1/4}\sin(\frac{2}{3}R^{3/2} + \frac{\pi}{4})$，检验各窗口内最大包络 $\max R^{1/4}|\operatorname{Ai}(-R)|$ 精确逼近 $\pi^{-1/2} \approx 0.56419$。
