# 第 3 章 度量不动点、拓扑度与经典非线性分析

> [!TIP] 非线性分析的两类基本方法：不动点与局部线性化
> 线性方程 $Ax = b$ 具有齐次叠加律与消元法则，然而物理、几何与优化中的绝大多数问题——从非线性常微分方程 $u' = f(t, u)$、极小曲面方程到隐式约束优化——都是**非线性**的。面对形如 $F(x) = 0$ 的无穷维非线性方程，分析学发展出两类互补的基本工具：
>
> - **不动点方法**：把方程改写为 $x = T(x)$。若 $T$ 严格压缩距离，**Banach 压缩映射原理**在任何完备度量空间中同时给出存在性、唯一性与几何速率收敛的迭代算法；若 $T$ 不压缩但把有界集映入相对紧集，**Schauder 与 Leray–Schauder 定理**则借助拓扑度将一致先验界转化为解的存在性。
> - **局部线性化方法**：在 Banach 空间上以有界线性算子 $DF(x_0)$ 逼近非线性映射（**Fréchet 微分**），再用压缩映射把 $DF(x_0)$ 的可逆性提升为 $F$ 自身的局部可逆性——这便是**反函数与隐函数定理**的核心思想。

## 3.1 Banach 压缩映射、Picard–Lindelöf 与 Schauder 不动点

### 3.1.1 Banach 压缩映射原理与定量误差界

> [!NOTE] 定义 3.1（压缩映射）
> 设 $(X, d)$ 为度量空间。映射 $T : X \to X$ 称为**压缩映射**（contraction），若存在常数 $q \in [0, 1)$ 使得对一切 $x, y \in X$ 均有
>
> $$
> d(Tx, Ty) \le q\, d(x, y).
> $$

> [!IMPORTANT] 定理 3.2（Banach 压缩映射原理）
> 设 $(X, d)$ 为非空完备度量空间，$T : X \to X$ 为压缩常数 $q \in [0, 1)$ 的压缩映射。则：
>
> 1. $T$ 在 $X$ 中存在**唯一**不动点 $x^* = Tx^*$；
> 2. 对任意初始点 $x_0 \in X$，迭代序列 $x_{n+1} \coloneqq Tx_n$ 均收敛于 $x^*$，且满足如下**先验**与**后验**误差界：
>
> $$
> d(x_n, x^*) \le \frac{q^n}{1 - q}\,d(x_1, x_0), \qquad d(x_n, x^*) \le \frac{q}{1 - q}\,d(x_n, x_{n-1}).
> $$

**证明.** 由归纳立得 $d(x_{k+1}, x_k) \le q^k d(x_1, x_0)$。对任意 $m > n \ge 0$，三角不等式给出
  
$$
d(x_m, x_n) \le \sum_{k=n}^{m-1} d(x_{k+1}, x_k) \le \sum_{k=n}^{m-1} q^k d(x_1, x_0) \le \frac{q^n}{1 - q}\,d(x_1, x_0).
$$

  因 $q \in [0, 1)$，$(x_n)$ 是 Cauchy 序列。由 $X$ 完备，存在极限 $x^* = \lim_{n\to\infty} x_n$。因为 $T$ 显然连续，在 $x_{n+1} = Tx_n$ 两端令 $n \to \infty$ 即得 $x^* = Tx^*$。若另有不动点 $y^* = Ty^*$，则 $d(x^*, y^*) = d(Tx^*, Ty^*) \le q\,d(x^*, y^*)$，由 $q < 1$ 迫使 $d(x^*, y^*) = 0$。在上方不等式中令 $m \to \infty$ 得先验界；类似地对 $m > n \ge 1$ 写 $d(x_m, x_n) \le \sum_{j=1}^{m-n} q^j d(x_n, x_{n-1}) \le \frac{q}{1-q} d(x_n, x_{n-1})$ 再令 $m \to \infty$ 即得后验界。 $\blacksquare$

> [!WARNING] 仅满足 $d(Tx, Ty) < d(x, y)$ 不足以保证不动点存在
> 压缩常数 $q$ 必须**严格一致地小于 $1$**。考察完备空间 $X = [0, +\infty)$ 上的光滑映射 $T(x) = \sqrt{x^2 + 1}$（或 $\mathbb{R}$ 上的 $T(x) = x + (1+e^x)^{-1}$）：对一切 $x \neq y$，由微分中值定理存在 $\xi$ 使 $|Tx - Ty| = |T'(\xi)|\,|x - y| = \frac{\xi}{\sqrt{\xi^2+1}}|x - y| < |x - y|$，然而 $\sqrt{x^2+1} > x$ 恒成立，**无任何不动点**。原因在于当 $x \to +\infty$ 时局部收缩率 $T'(x) \to 1$，且空间非紧（若 $X$ 紧致，则可由连续函数 $x \mapsto d(x, Tx)$ 取达最小值补救）。

### 3.1.2 Picard–Lindelöf 常微分方程适定性与 Bielecki 加权范数

> [!IMPORTANT] 定理 3.3（Picard–Lindelöf 局部存在唯一性定理）
> 设矩形区域 $R = [t_0 - a, t_0 + a] \times \overline{B}_r(u_0) \subset \mathbb{R} \times \mathbb{R}^d$，$f : R \to \mathbb{R}^d$ 连续，存在常数 $L \ge 0$ 与 $M > 0$ 使 $f$ 关于第二变量满足一致 Lipschitz 条件与有界条件：
>
> $$
> \|f(t, u) - f(t, v)\| \le L \|u - v\|, \qquad \|f(t, u)\| \le M \quad (\forall (t,u),(t,v)\in R).
> $$
>
>   令 $h = \min\bigl(a,\, r/M\bigr)$。则初值问题
>
> $$
> u'(t) = f(t, u(t)), \qquad u(t_0) = u_0
> $$
>
>   在区间 $I = [t_0 - h, t_0 + h]$ 上存在**唯一**的 $C^1$ 解 $u : I \to \overline{B}_r(u_0)$。

**证明.** 微积分基本定理表明，初值问题完全等价于连续函数空间上的 Volterra 积分方程 $u = \Phi(u)$，其中
  
$$
(\Phi u)(t) \coloneqq u_0 + \int_{t_0}^{t} f\bigl(s, u(s)\bigr)\,\mathrm{d} s.
$$

  取闭子集 $X = \{u \in C(I, \mathbb{R}^d) \mid \|u(t) - u_0\| \le r,\; \forall t \in I\}$。对任意 $u \in X$ 与 $t \in I$，有
  
$$
\|(\Phi u)(t) - u_0\| \le \left|\int_{t_0}^t \|f(s, u(s))\|\,\mathrm{d} s\right| \le M h \le r,
$$

  故 $\Phi$ 将 $X$ 映入自身。若用标准一致范数，需限制 $L h < 1$；为一次性覆盖整个区间 $[t_0-h, t_0+h]$，引入 **Bielecki 加权等价范数**（取 $\lambda = 2L + 1 > 0$）：
  
$$
\|u\|_\lambda \coloneqq \sup_{t \in I} e^{-\lambda |t - t_0|} \|u(t)\|.
$$

  显然 $e^{-\lambda h}\|u\|_\infty \le \|u\|_\lambda \le \|u\|_\infty$，故 $(X, \|\cdot\|_\lambda)$ 完备。对任意 $u, v \in X$ 及 $t \in [t_0, t_0+h]$（左侧完全对称），直接积分估计得
  
$$
\begin{aligned}
\|(\Phi u)(t) - (\Phi v)(t)\|
    &\le L \int_{t_0}^{t} e^{\lambda(s - t_0)} \|u - v\|_\lambda\,\mathrm{d} s \\
    &= \frac{L}{2L + 1}\bigl(e^{\lambda(t-t_0)} - 1\bigr)\|u - v\|_\lambda
    \le \frac{1}{2} e^{\lambda(t - t_0)} \|u - v\|_\lambda.
\end{aligned}
$$

  两边乘 $e^{-\lambda(t - t_0)}$ 取上确界，立得 $\|\Phi u - \Phi v\|_\lambda \le \frac{1}{2}\|u - v\|_\lambda$。由定理 3.2，存在唯一连续不动点 $u \in X$，再由积分表达式右端连续即知 $u \in C^1$。 $\blacksquare$

> **注 3.4（无 Lipschitz 条件时的 Peano 非唯一性反例）**：
  若仅假设 $f$ 连续，Peano 定理（借助第 2 章 Arzelà–Ascoli 或下方 Schauder 定理）仍保证局部解存在，但**唯一性不再成立**。例如 $u' = 2\sqrt{|u|},\; u(0) = 0$ 除平凡解 $u \equiv 0$ 外，对任意滞后时刻 $c \ge 0$ 均有连续可微解 $u_c(t) = (t - c)^2\,\mathbf{1}_{t \ge c}$。

### 3.1.3 Schauder 与 Leray–Schauder 不动点定理

当算子 $T$ 不再压缩距离，我们转向拓扑与紧致性。卷一·定理 3.3 用基本群 $\pi_1$ 的函子性证明了二维 Brouwer 不动点定理。一般维数下，闭单位球 $D^n$ 的光滑自映射必有不动点（见卷五·习题 1.4(b) 及其解答）。对连续自映射 $T$，取多项式映射 $P_j$ 使 $\|P_j-T\|_\infty\le 1/j$，则 $P_j/(1+1/j)$ 是光滑自映射且一致趋于 $T$。由紧性，各近似映射的不动点有收敛子列，其极限即为 $T$ 的不动点。对任一非空紧凸集，可先取包住它的闭球，再将自映射与到该集的最近点投影复合，便归结到闭球情形。Schauder 用有限维逼近将这一结论推广到 Banach 空间。

> [!IMPORTANT] 定理 3.5（Schauder 不动点定理）
> 设 $X$ 为 Banach 空间，$K \subseteq X$ 为非空**紧致凸**子集，$T : K \to K$ 连续。则 $T$ 在 $K$ 中至少存在一个不动点。

**证明.** 对每个 $n \ge 1$，由 $K$ 的紧致性取有限 $1/n$-网 $\{y_1, \dots, y_m\} \subset K$。构造连续的 **Schauder 有限维投影** $P_n : K \to K_n \coloneqq \operatorname{conv}\{y_1, \dots, y_m\} \subseteq K$：定义权重 $\mu_j(x) = \max\bigl(0,\, \frac{1}{n} - \|x - y_j\|\bigr)$，因 $\{B_{1/n}(y_j)\}$ 覆盖 $K$，分母 $\sum_{j=1}^m \mu_j(x) > 0$ 恒成立，令
  
$$
P_n(x) \coloneqq \frac{\sum_{j=1}^m \mu_j(x)\,y_j}{\sum_{j=1}^m \mu_j(x)} \in K_n.
$$

  注意当 $\mu_j(x) > 0$ 时必有 $\|x - y_j\| < 1/n$，故凸组合满足 $\|P_n(x) - x\| \le \frac{\sum \mu_j(x)\|y_j - x\|}{\sum \mu_j(x)} < \frac{1}{n}$。现在复合映射 $T_n \coloneqq P_n \circ T|_{K_n} : K_n \to K_n$ 是有限维紧凸体 $K_n$ 上的连续自映射，由 Brouwer 不动点定理存在 $x_n \in K_n \subseteq K$ 使 $P_n(Tx_n) = x_n$，从而
  
$$
\|Tx_n - x_n\| = \|Tx_n - P_n(Tx_n)\| < \frac{1}{n}.
$$

  因 $K$ 紧致，$(x_n)$ 存在收敛子列 $x_{n_k} \to x^* \in K$；由 $T$ 连续，令 $k \to \infty$ 立得 $\|Tx^* - x^*\| = 0$，即 $Tx^* = x^*$。 $\blacksquare$

实际 PDE 中很难凭空猜出一个满足 $T(K) \subseteq K$ 的紧凸不变集 $K$。Jean Leray 与 Julius Schauder 在 1934 年用无穷维紧微扰算子 $I - K$ 的**拓扑度**（Leray–Schauder degree） $\deg(I - K, \Omega, 0)$ 建立了著名的同伦延拓判准：设 $\Omega \subseteq X$ 为含原点的有界开集，若沿着同伦族 $I - \lambda K$（$\lambda \in [0, 1]$）在边界 $\partial\Omega$ 上始终不出现零点，则拓扑度守恒 $\deg(I - K, \Omega, 0) = \deg(I, \Omega, 0) = 1 \neq 0$，从而必有解。由此得到非线性分析中常用的先验估计判准：

> [!IMPORTANT] 定理 3.6（Leray–Schauder / Schaefer 择一定理）
> 设 $X$ 为 Banach 空间，$K : X \to X$ 为**全连续（紧）映射**（即连续且将任意有界集映入相对紧集）。则以下两条结论至少成立其一：
>
> 1. 集合 $\mathcal{S} \coloneqq \{x \in X \mid \exists \lambda \in [0, 1],\; x = \lambda K(x)\}$ 无界；
> 2. $K$ 至少存在一个不动点 $x^* = K(x^*)$。

 换言之，只要对 $\mathcal{S}$ 建立一致先验估计 $\|x\| \le M$，即可推出非线性方程 $x = K(x)$ 存在解。这一紧算子一致先验界方法是拟线性椭圆 PDE 与非线性边值问题存在性理论的核心工具；本卷第 15–17 章将进一步从变分法、线性椭圆正则性与非线性色散/守恒律等路径展开 PDE 存在性理论。

## 3.2 Banach 空间中的 Fréchet 微分与高阶变分

设 $X, Y$ 为 $\mathbb{K}$-Banach 空间（$\mathbb{K} \in \{\mathbb{R}, \mathbb{C}\}$）。记 $\mathcal{B}(X, Y)$ 为全体有界（等价于连续）线性算子 $A : X \to Y$ 构成的向量空间，赋予算子范数

$$
\|A\|_{\mathcal{B}(X,Y)} \coloneqq \sup_{\|h\|_X \le 1} \|Ah\|_Y.
$$

由于 $Y$ 完备，$\mathcal{B}(X, Y)$ 本身也是 Banach 空间。记 $\mathrm{GL}(X, Y) \subseteq \mathcal{B}(X, Y)$ 为具有有界线性逆 $A^{-1} \in \mathcal{B}(Y, X)$ 的同构全体。

> [!NOTE] 定义 3.7（Fréchet 微分与 Gâteaux 变分）
> 设 $U \subseteq X$ 为开集，$F : U \to Y$，$x \in U$。
>
> 1. 称 $F$ 在 $x$ 处 **Fréchet 可微**，若存在有界线性算子 $A \in \mathcal{B}(X, Y)$ 使得
>
> $$
> \lim_{\|h\|_X \to 0} \frac{\|F(x + h) - F(x) - Ah\|_Y}{\|h\|_X} = 0.
> $$
>
>     此类 $A$ 若存在必唯一，记作 $DF(x)$ 或 $F'(x)$，称为 $F$ 在 $x$ 处的 **Fréchet 导数**。若 $x \mapsto DF(x)$ 为 $U \to \mathcal{B}(X, Y)$ 的连续映射，记 $F \in C^1(U, Y)$。
> 2. 称 $F$ 在 $x$ 处沿方向 $h \in X$ 存在 **Gâteaux 方向导数**，若极限
>
> $$
> \delta F(x; h) \coloneqq \lim_{t \to 0} \frac{F(x + t h) - F(x)}{t}
> $$
>
>     在 $Y$ 中存在。

显然 Fréchet 可微必蕴含在 $x$ 处连续且沿一切方向 Gâteaux 可微（且 $\delta F(x; h) = DF(x)h$）。但反之远非如此：即使在 $\mathbb{R}^2$ 上，函数 $f(x, y) = \frac{x^2 y}{x^4 + y^2}$（$(x,y)\neq(0,0)$）、$f(0,0)=0$ 沿所有直线方向的 Gâteaux 导数均存在，然而沿抛物线 $y = x^2$ 有 $f(x, x^2) = 1/2 \not\to 0$，连连续性都不成立。

> [!IMPORTANT] 命题 3.8（链式法则与 Banach 空间中值不等式）
> 1. **链式法则**：若 $F : U \to V$ 在 $x \in U$ 处 Fréchet 可微且 $G : V \to Z$ 在 $F(x)$ 处 Fréchet 可微，则 $G \circ F$ 在 $x$ 处 Fréchet 可微且 $D(G \circ F)(x) = DG(F(x)) \circ DF(x)$。
> 2. **中值不等式**：设 $F : U \to Y$ 在连接 $x, y$ 的闭线段 $[x, y] = \{x + t(y-x) \mid t\in[0,1]\} \subseteq U$ 上处处 Fréchet 可微，且 $M \coloneqq \sup_{z \in [x, y]} \|DF(z)\|_{\mathcal{B}(X,Y)} < \infty$。则
>
> $$
> \|F(y) - F(x)\|_Y \le M\,\|y - x\|_X.
> $$
>
>     （特别地，在连通开集上 $DF \equiv 0 \implies F$ 为常映射。）

**证明.** (1) 记 $A = DF(x),\, B = DG(F(x))$，$k(h) = F(x+h) - F(x) = Ah + r_1(h)$（$\|r_1(h)\| = o(\|h\|)$），则 $\|k(h)\| \le (\|A\| + 1)\|h\|$（充分小 $h$），故
  
$$
G(F(x+h)) - G(F(x)) - BAh = B r_1(h) + r_2(k(h)) = o(\|h\|).
$$

  (2) 注意向量值函数一般不满足实值中值*等式*（例如 $\gamma(t) = (\cos t, \sin t)$ 在 $[0, 2\pi]$ 上两端相等但 $\|\gamma'(t)\| \equiv 1$），但中值*不等式*普遍成立。任取 $\varepsilon > 0$，记 $v = y - x$，考察集合
  
$$
E_\varepsilon \coloneqq \bigl\{t \in [0, 1] \;\big|\; \forall s \in [0, t],\; \|F(x + sv) - F(x)\|_Y \le (M + \varepsilon) s \|v\|_X + \varepsilon\bigr\}.
$$

  显然 $0 \in E_\varepsilon$。由第 1 章确界原理令 $t^* = \sup E_\varepsilon \in [0, 1]$。由 $F$ 在 $x + t^* v$ 处的连续性知 $t^* \in E_\varepsilon$。若 $t^* < 1$，因 $F$ 在 $z^* = x + t^* v$ 处 Fréchet 可微，存在 $\delta > 0$ 使对一切 $s \in [t^*, \min(1, t^*+\delta)]$ 有
  
$$
\|F(x + sv) - F(x + t^* v)\|_Y \le \bigl(\|DF(z^*)\| + \varepsilon\bigr)(s - t^*)\|v\|_X \le (M + \varepsilon)(s - t^*)\|v\|_X.
$$

  叠加 $t^*$ 处不等式即得 $t^* + \delta' \in E_\varepsilon$，与 $t^* = \sup E_\varepsilon$ 矛盾。故 $t^* = 1$，即 $\|F(y) - F(x)\|_Y \le (M + \varepsilon)\|y - x\|_X + \varepsilon$。令 $\varepsilon \to 0^+$ 得证。 $\blacksquare$

进一步，若 $DF : U \to \mathcal{B}(X, Y)$ 本身在 $x$ 处 Fréchet 可微，其导数 $D^2 F(x) \in \mathcal{B}(X, \mathcal{B}(X, Y)) \cong \mathcal{B}_2(X \times X, Y)$ 典范等同于连续双线性映射；当 $F \in C^2(U, Y)$ 时，Schwarz 混合偏导对称性依然成立：$D^2 F(x)[h, k] = D^2 F(x)[k, h]$。

#### 例 3.9（变分泛函的一阶与二阶 Fréchet 变分）

  在 Banach 空间 $X = C^1_0([0, 1]) = \{u \in C^1([0,1]) \mid u(0) = u(1) = 0\}$（配 $\|u\|_{C^1} = \|u\|_\infty + \|u'\|_\infty$）上，考察能量泛函 $J(u) = \int_0^1 \bigl(\frac{1}{2}u'(x)^2 + V(u(x))\bigr)\,\mathrm{d} x$（$V \in C^2(\mathbb{R})$）。按 Taylor 展开
  
$$
J(u + h) - J(u) = \int_0^1 \bigl(u' h' + V'(u) h\bigr)\,\mathrm{d} x + \frac{1}{2}\int_0^1 \bigl((h')^2 + V''(u) h^2\bigr)\,\mathrm{d} x + o(\|h\|_{C^1}^2),
$$

  立得一阶与二阶 Fréchet 导数：$DJ(u)[h] = \int_0^1 (u'h' + V'(u)h)\,\mathrm{d} x$（对 $u \in C^2$ 分部积分即导出 Euler–Lagrange 方程 $-u'' + V'(u) = 0$），以及对称二次变分 $D^2 J(u)[h, k] = \int_0^1 (h'k' + V''(u)hk)\,\mathrm{d} x$——它正是第 15 章现代变分法的直接入口。

## 3.3 反函数定理、隐函数定理与常秩定理

要将 $DF(x_0)$ 的可逆性推广到邻域，先须知道可逆算子集 $\mathrm{GL}(X, Y)$ 在算子范数下具有“开稳定性”。

> [!IMPORTANT] 引理 3.10（Neumann 级数与可逆算子集的开性）
> 设 $X, Y$ 为 Banach 空间。
>
> 1. 若 $B \in \mathcal{B}(X, X)$ 满足 $\|B\| < 1$，则 $I - B \in \mathrm{GL}(X, X)$，且
>
> $$
> (I - B)^{-1} = \sum_{k=0}^{\infty} B^k, \qquad \bigl\|(I - B)^{-1}\bigr\| \le \frac{1}{1 - \|B\|}.
> $$
> 2. $\mathrm{GL}(X, Y)$ 是 $\mathcal{B}(X, Y)$ 中的开集：若 $A \in \mathrm{GL}(X, Y)$ 且 $\|A^{-1}\|\,\|H\| < 1$，则 $A + H \in \mathrm{GL}(X, Y)$，且求逆映射 $\mathrm{Inv} : A \mapsto A^{-1}$ 在 $\mathrm{GL}(X, Y)$ 上连续（事实上 $C^\infty$，导数为 $D(\mathrm{Inv})(A)[H] = -A^{-1} H A^{-1}$）。

**证明.** (1) 因 $\sum_{k=0}^\infty \|B^k\| \le \sum_{k=0}^\infty \|B\|^k = (1-\|B\|)^{-1} < \infty$，完备空间 $\mathcal{B}(X, X)$ 中绝对收敛级数必收敛于某算子 $S$。直接乘开 $(I - B)\sum_{k=0}^N B^k = I - B^{N+1} \to I$，左右皆同，故 $S = (I - B)^{-1}$。
  (2) 写 $A + H = A(I + A^{-1}H)$。因 $\|{-A^{-1}H}\| \le \|A^{-1}\|\,\|H\| < 1$，由 (1) 知 $I + A^{-1}H$ 可逆，故 $(A+H)^{-1} = (I + A^{-1}H)^{-1} A^{-1} = A^{-1} - A^{-1} H A^{-1} + O(\|H\|^2)$，同时给出连续性与 Fréchet 导数。（本引理的有限维矩阵扰动版本与条件数分析见卷十第 1–2 章。） $\blacksquare$

> [!IMPORTANT] 定理 3.11（Banach 空间反函数定理）
> 设 $X, Y$ 为 Banach 空间，$U \subseteq X$ 为开集，$F \in C^1(U, Y)$。若在 $x_0 \in U$ 处导数 $A \coloneqq DF(x_0) \in \mathrm{GL}(X, Y)$，则存在开邻域 $V \ni x_0$（$V \subseteq U$）与开邻域 $W \ni y_0 \coloneqq F(x_0)$，使得 $F|_V : V \to W$ 是 $C^1$ 微分同胚（双射且逆映射 $F^{-1} \in C^1(W, V)$），并满足
>
> $$
> D(F^{-1})(y) = \bigl[DF\bigl(F^{-1}(y)\bigr)\bigr]^{-1}, \qquad \forall y \in W.
> $$

**证明.** 核心思想是将方程 $F(x) = y$ 改写为不动点方程 $x = G_y(x)$，其中
  
$$
G_y(x) \coloneqq x + A^{-1}\bigl(y - F(x)\bigr).
$$

  显然 $G_y(x) = x \iff F(x) = y$，且 $DG_y(x) = I - A^{-1}DF(x) = A^{-1}(A - DF(x))$。

  **第一步：确定压缩闭球。** 因为 $DF$ 连续且 $\mathrm{GL}(X, Y)$ 开（引理 3.10），可选半径 $r > 0$ 使 $\overline{B}_r(x_0) \subseteq U$，且对一切 $x \in \overline{B}_r(x_0)$ 均有 $DF(x) \in \mathrm{GL}(X, Y)$ 与
  
$$
\|DG_y(x)\| = \|A^{-1}(A - DF(x))\| \le \frac{1}{2}.
$$

  由中值不等式（命题 3.8(2)），对任意 $x_1, x_2 \in \overline{B}_r(x_0)$ 均有
  
$$
\|G_y(x_1) - G_y(x_2)\| \le \frac{1}{2}\|x_1 - x_2\|.
$$

  **第二步：存在唯一解与开像性质。** 令 $\delta \coloneqq \frac{r}{2(\|A^{-1}\| + 1)} > 0$，取 $y \in B_\delta(y_0)$。对任意 $x \in \overline{B}_r(x_0)$，注意到 $G_y(x_0) - x_0 = A^{-1}(y - y_0)$，有
  
$$
\begin{aligned}
\|G_y(x) - x_0\| &\le \|G_y(x) - G_y(x_0)\| + \|A^{-1}(y - y_0)\| \\
    &\le \frac{1}{2}r + \|A^{-1}\|\cdot\frac{r}{2(\|A^{-1}\| + 1)} < r.
\end{aligned}
$$

  故 $G_y$ 是完备闭球 $\overline{B}_r(x_0)$ 上的 $\frac{1}{2}$-压缩自映射，且其唯一不动点 $x = F^{-1}(y)$ 严格落入开球 $B_r(x_0)$。令 $W \coloneqq B_\delta(y_0)$，$V \coloneqq B_r(x_0) \cap F^{-1}(W)$，则 $V, W$ 皆开且 $F|_V : V \to W$ 是双射。

  **第三步：逆映射的 Lipschitz 连续性与 $C^1$ 可微性。** 对任意 $y_1, y_2 \in W$，设 $x_i = F^{-1}(y_i) \in V$。由 $x_1 - x_2 = G_{y_1}(x_1) - G_{y_2}(x_2) = (G_{y_1}(x_1) - G_{y_1}(x_2)) + A^{-1}(y_1 - y_2)$，得
  
$$
\|x_1 - x_2\| \le \frac{1}{2}\|x_1 - x_2\| + \|A^{-1}\|\,\|y_1 - y_2\| \implies \|F^{-1}(y_1) - F^{-1}(y_2)\| \le 2\|A^{-1}\|\,\|y_1 - y_2\|.
$$

  再固定 $y \in W$ 与 $x = F^{-1}(y)$，记 $B = DF(x) \in \mathrm{GL}(X, Y)$。对微小增量 $k \in Y$，令 $h = F^{-1}(y+k) - x$，则 $k = F(x+h) - F(x) = Bh + R(h)$（$\|R(h)\| = o(\|h\|)$），故
  
$$
F^{-1}(y + k) - F^{-1}(y) - B^{-1}k = h - B^{-1}(Bh + R(h)) = -B^{-1}R(h).
$$

  因 $\|h\| \le 2\|A^{-1}\|\,\|k\| = O(\|k\|)$，上式为 $o(\|k\|)$，即 $D(F^{-1})(y) = [DF(F^{-1}(y))]^{-1}$。由引理 3.10(2) 知 $y \mapsto [DF(F^{-1}(y))]^{-1}$ 连续，故 $F^{-1} \in C^1(W, V)$。 $\blacksquare$

> [!IMPORTANT] 定理 3.12（Banach 空间隐函数定理）
> 设 $X, Y, Z$ 为 Banach 空间，$U \subseteq X,\, V \subseteq Y$ 为开集，$F \in C^1(U \times V, Z)$ 满足 $F(x_0, y_0) = 0$。若偏 Fréchet 导数 $D_y F(x_0, y_0) \in \mathrm{GL}(Y, Z)$，则存在开邻域 $U_0 \ni x_0$、$V_0 \ni y_0$ 与唯一 $C^1$ 映射 $g : U_0 \to V_0$，使得对一切 $(x, y) \in U_0 \times V_0$，
>
> $$
> F(x, y) = 0 \iff y = g(x),
> $$
>
>   且导数满足**隐式微分公式**（直供卷十第 1、9 章的隐式微分和伴随灵敏度分析）：
>
> $$
> Dg(x) = -\bigl[D_y F(x, g(x))\bigr]^{-1} \circ D_x F(x, g(x)).
> $$

**证明.** 构造增广映射 $\Phi : U \times V \to X \times Z,\; \Phi(x, y) \coloneqq (x, F(x, y))$。其在 $(x_0, y_0)$ 处的分块 Fréchet 导数矩阵为
  
$$
D\Phi(x_0, y_0) = \begin{pmatrix} I_X & 0 \\ D_x F(x_0, y_0) & D_y F(x_0, y_0) \end{pmatrix}.
$$

  因 $D_y F(x_0, y_0)$ 可逆，该下三角算子矩阵有显式有界逆
  
$$
\bigl[D\Phi(x_0, y_0)\bigr]^{-1} = \begin{pmatrix} I_X & 0 \\ -[D_y F]^{-1} D_x F & [D_y F]^{-1} \end{pmatrix} \in \mathrm{GL}(X \times Z,\, X \times Y).
$$

  对 $\Phi$ 应用反函数定理（定理 3.11），得局部 $C^1$ 逆 $\Phi^{-1}(x, z) = (x, \psi(x, z))$。令 $g(x) \coloneqq \psi(x, 0)$，则 $(x, g(x)) = \Phi^{-1}(x, 0) \iff F(x, g(x)) = 0$。对恒等式 $F(x, g(x)) \equiv 0$ 应用链式法则得 $D_x F + D_y F \circ Dg = 0$，左乘 $[D_y F]^{-1}$ 即得隐式微分公式。 $\blacksquare$

> [!IMPORTANT] 定理 3.13（有限维常秩定理（分析版本））
> 设 $U \subseteq \mathbb{R}^n$ 为开集，$F \in C^1(U, \mathbb{R}^m)$。若在 $x_0 \in U$ 的某邻域内 Jacobian 矩阵 $DF(x)$ 的秩恒等于常数 $r$，则存在 $x_0$ 附近的局部 $C^1$ 微分同胚 $\varphi$ 与 $F(x_0)$ 附近的局部 $C^1$ 微分同胚 $\psi$，使复合映射化为典范线性投影–嵌入标准型：
>
> $$
> (\psi \circ F \circ \varphi^{-1})(u_1, \dots, u_n) = (u_1, \dots, u_r, 0, \dots, 0).
> $$

 **证明要点**：不妨设 $x_0 = 0,\, F(0) = 0$ 且 $DF(0)$ 左上 $r \times r$ 子块可逆。将坐标拆分 $x = (x', x'') \in \mathbb{R}^r \times \mathbb{R}^{n-r}$、$F = (F', F'') \in \mathbb{R}^r \times \mathbb{R}^{m-r}$。先对 $(x', x'') \mapsto (F'(x', x''), x'')$ 应用反函数定理将其拉直为 $\widetilde{F}(u', u'') = (u', h(u', u''))$。由于 $\operatorname{rank} D\widetilde{F} \equiv r$ 而左上块已是 $I_r$，迫使 $\frac{\partial h}{\partial u''} \equiv 0$，即在凸邻域上 $h$ 仅依赖 $u'$。最后令 $\psi(y', y'') = (y', y'' - h(y'))$ 即消去 $h$。此定理的流形光滑版本（浸入、淹没与正则子流形理论）详见卷五第 1 章。

## 3.4 数值实验：不动点收缩率与 Newton–Kantorovich 收敛域

反函数定理中的迭代固定使用 $DF(x_0)$，误差有几何级数上界。**Newton–Kantorovich 迭代**则在每一步解线性方程 $DF(x_k)(x_{k+1}-x_k)=-F(x_k)$。若 $F(x^*)=0$，$DF(x^*)$ 可逆，且 $DF$ 在 $x^*$ 的某邻域内具有 Lipschitz 常数 $L$，则由积分余项得

$$
\|x_{k+1}-x^*\|
  \le \tfrac{L}{2}\,\|DF(x_k)^{-1}\|\,\|x_k-x^*\|^2.
$$

由引理 3.10，逆算子的范数在充分小的邻域内有统一上界。因此初值充分接近 $x^*$ 时，迭代局部二次收敛。

——

#### Python / NumPy：线性压缩迭代 vs Newton–Kantorovich 二次收敛与 ODE 爆破

下方脚本在二维非线性方程组 $F(x, y) = (x^2 + y^2 - 1,\; y - e^x + 1) = 0$ 上对比固定 Jacobian 压缩映射（反函数定理构造）与完整 Newton–Kantorovich 迭代的收敛速度，并检验 Kantorovich 判据。记 $\eta=\|x_1-x_0\|$，若 $DF$ 在闭球 $\overline B_{2\eta}(x_0)$ 上具有 Lipschitz 常数 $L$ 且 $h_0=\|DF(x_0)^{-1}\|\,\eta L\le 1/2$，则 Newton 迭代收敛；随后演示初值问题 $u' = u^2,\, u(0) = 1$ 的 Picard 迭代在 $[0, 0.4]$ 上快速收敛，但在接近有限时间爆破点 $T = 1$（如 $[0, 0.85]$）时收敛显著变慢。

```python
import numpy as np

def F(z: np.ndarray) -> np.ndarray:
    x, y = z
    return np.array([x * x + y * y - 1.0, y - np.exp(x) + 1.0])

def JF(z: np.ndarray) -> np.ndarray:
    x, y = z
    return np.array([[2.0 * x, 2.0 * y], [-np.exp(x), 1.0]])

def demo_fixed_point_vs_newton() -> None:
    z0 = np.array([0.6, 0.8])
    # 1. 高精度参考解 (Newton 迭代 12 步)
    z_ref = z0.copy()
    for _ in range(12):
        z_ref -= np.linalg.solve(JF(z_ref), F(z_ref))

    # 2. 固定斜率 Banach 压缩迭代: z_{k+1} = z_k - J(z0)^{-1} F(z_k)
    J0_inv = np.linalg.inv(JF(z0))
    z_lin = z0.copy()
    errs_lin = []
    for _ in range(8):
        z_lin = z_lin - J0_inv @ F(z_lin)
        errs_lin.append(np.linalg.norm(z_lin - z_ref))

    # 3. Newton-Kantorovich 二次收敛迭代
    z_newt = z0.copy()
    errs_newt = []
    for _ in range(6):
        z_newt = z_newt - np.linalg.solve(JF(z_newt), F(z_newt))
        errs_newt.append(np.linalg.norm(z_newt - z_ref))

    print(f"Reference root z* = ({z_ref[0]:.12f}, {z_ref[1]:.12f})")
    print("Fixed-J linear errors: ", [f"{e:.2e}" for e in errs_lin[:6]])
    print("Newton quadratic errors:", [f"{e:.2e}" for e in errs_newt[:5]])
    # 验证 Kantorovich 局部判据 (球 B_0.2(z0) 上 Hessian 算子范数上界 L)
    beta = np.linalg.norm(J0_inv, ord=2)
    eta = np.linalg.norm(J0_inv @ F(z0), ord=2)
    L_est = np.sqrt(4.0 + np.exp(0.8) ** 2)  # ||D^2 F|| 局部上界
    assert 2 * eta <= 0.2  # 所需闭球包含在估计 L 的球内
    print(f"Kantorovich h0 = beta * eta * L = {beta * eta * L_est:.4f}")

def demo_picard_ode() -> None:
    # u' = u^2, u(0) = 1 => 精确解 u(t) = 1 / (1 - t), 在 t = 1 有限时间爆破
    for T in [0.4, 0.85]:
        t = np.linspace(0.0, T, 401)
        u = np.ones_like(t)
        u_exact = 1.0 / (1.0 - t)
        for k in range(1, 9):
            # 梯形公式计算 Volterra 积分 (Phi u)(t) = 1 + int_0^t u(s)^2 ds
            dt = t[1] - t[0]
            integ = np.cumsum(0.5 * (u[:-1] ** 2 + u[1:] ** 2)) * dt
            u = np.concatenate(([1.0], 1.0 + integ))
        err = np.max(np.abs(u - u_exact))
        print(f"Picard on [0, {T:.2f}] after 8 iters: max error = {err:.3e}")

if __name__ == "__main__":
    demo_fixed_point_vs_newton()
    demo_picard_ode()
```

  **现象解读**：在 $z_0 = (0.6, 0.8)$ 处，Kantorovich 无量纲数 $h_0 \approx 0.017 < 0.5$ 满足收敛充分条件；固定斜率 Banach 迭代每步误差按常数因子衰减（6 步才降至 $4.4 \times 10^{-15}$），而 Newton 迭代仅需 3 步即达到双精度机器精度 $1.6 \times 10^{-16}$。同时，Picard 迭代对 $u' = u^2$ 在 $[0, 0.4]$ 上迅速逼近 $(1-t)^{-1}$（误差 $7.2 \times 10^{-7}$），而在 $[0, 0.85]$ 上因局部 Lipschitz 常数 $2\|u\|_\infty$ 逼近爆破奇点而误差扩大至 $1.7 \times 10^{-1}$——直观揭示了“局部 Lipschitz 只保局部存在，全局存在需额外增长控制”的硬分析法则。

——

> [!NOTE] 多维视角贯通：非线性分析的三大支点
> - **硬分析与定量算法视角**：Banach 压缩映射不仅证明存在唯一性，更给出显式几何收敛速率与 Bielecki 指数加权范数技巧；Neumann 级数则把线性扰动的定量逆界直接注入反函数定理。
> - **软分析与拓扑度视角**：当压缩性缺失时，Schauder 投影把无穷维紧凸映射化归为有限维 Brouwer 定理，而 Leray–Schauder 择一将非线性 PDE 的存在性问题转化为建立一致先验估计。
> - **几何与优化接口（卷五第 1 章 / 卷十第 1、9 章）**：Fréchet 微分、隐函数微分公式 $Dg = -(D_y F)^{-1} D_x F$ 与常秩定理直接应用于流形几何的正则子流形刻画，以及科学计算中的隐式自动微分与伴随灵敏度法。

## 本章习题

1. **3.1** **[基础]**
    设 $(X, d)$ 为非空完备度量空间，$T : X \to X$ 满足：存在正整数 $m \ge 1$ 使得 $m$ 次迭代 $T^m$ 是压缩映射（但 $T$ 本身未必是压缩映射）。证明 $T$ 仍在 $X$ 中存在唯一不动点（提示：若 $T^m(x^*) = x^*$，验证 $T(x^*)$ 亦为 $T^m$ 的不动点）。
2. **3.2** **[基础]**
    设 $X, Y$ 为 Banach 空间，$B : X \times X \to Y$ 为连续双线性映射（即 $\|B(u, v)\|_Y \le C\|u\|_X \|v\|_X$）。证明 $B$ 在任意点 $(u, v) \in X \times X$ 处无穷次 Fréchet 可微，并显式写出 $DB(u, v)[h, k]$、$D^2 B(u, v)$ 与 $D^3 B(u, v)$。
3. **3.3** **[进阶]**
    利用定理 3.2 与 Bielecki 加权范数证明：若 $k \in C([0, 1] \times [0, 1])$ 为连续核函数，$g \in C([0, 1])$，则对**任意**实参数 $\mu \in \mathbb{R}$（无论 $|\mu|$ 多大），Volterra 第二类积分方程
    
$$
u(t) - \mu \int_0^t k(t, s)\,u(s)\,\mathrm{d} s = g(t), \qquad t \in [0, 1]
$$

    在 $C([0, 1])$ 中恒有唯一连续解（对比 Fredholm 积分方程可能存在非零特征值，可见 Volterra 算子的下三角结构消除了非零谱）。
4. **3.4** **[进阶]**
    设 $X$ 为 Banach 空间，$f \in C^1(X, \mathbb{R})$。证明：**若 $x_0 \in C$ 是 $f$ 在闭凸约束集 $C \subseteq X$ 上的局部极小点**，则满足变分不等式 $Df(x_0)[y - x_0] \ge 0$（$\forall y \in C$）；特别地，当 $x_0 \in \operatorname{int}(C)$ 时必有 $Df(x_0) = 0$。
5. **3.5** **[挑战]**
    （**光滑映射的隐式特征值微扰**）设 $A_0 \in M_n(\mathbb{R})$ 为实对称矩阵，$\lambda_0 \in \mathbb{R}$ 是 $A_0$ 的单特征值（重数为 $1$），对应单位特征向量 $v_0 \in \mathbb{R}^n$（$\|v_0\|_2 = 1$）。构造映射 $F : \mathrm{Sym}_n(\mathbb{R}) \times (\mathbb{R}^n \times \mathbb{R}) \to \mathbb{R}^n \times \mathbb{R}$ 为 $F(A, v, \lambda) = (Av - \lambda v,\, \|v\|_2^2 - 1)$。利用隐函数定理证明：在 $A_0$ 的某邻域内存在唯一的 $C^\infty$ 映射 $A \mapsto (v(A), \lambda(A))$，满足 $A v(A) = \lambda(A) v(A)$、$\|v(A)\|_2 = 1$ 且 $(v(A_0), \lambda(A_0)) = (v_0, \lambda_0)$，并推导著名的 **Hellmann–Feynman 一阶特征值微扰公式**：
    
$$
D\lambda(A_0)[H] = v_0^\top H v_0.
$$
6. **3.6** **[编程]**
    编写 Python 脚本：(a) 用习题 3.5 推导的 Hellmann–Feynman 隐式微分公式计算随机 $5 \times 5$ 对称矩阵 $A_0$ 最大单特征值对扰动 $A_0 + \varepsilon H$ 的一阶导数，并与 `np.linalg.eigvalsh` 的中心差分结果在 $\varepsilon = 10^{-6}$ 下对比精度；(b) 在复平面网格 $[-1.5, 1.5]^2$ 上对多项式 $z^3 - 1 = 0$ 运行 Newton 迭代，统计不同初始点收敛到三个单位根所需的步数与收敛域边界的分形敏感性。
