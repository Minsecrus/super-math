# 第 9 章 连分数、Thue–Siegel–Roth 定理、Baker 对数线性型与 Subspace 定理

> [!TIP] 控制代数数被有理数逼近的极限定量边界
> 本章横跨丢番图逼近与超越数论的三大高峰：
>
> 1. 由 Dirichlet 鸽巢原理、Legendre 连分数最佳逼近判准与 Hurwitz 定理刻画一般实数的最优有理逼近极限 $1/\sqrt{5}$，衔接 Markov 三元组与周期连分数/Pell 方程，并概述 Khintchine 度量零一律；
> 2. 从初等 Liouville 不等式跃升至 **Thue–Siegel–Roth 定理**（无理代数数无理度 $\mu(\alpha) = 2$），剖析借助 Siegel 引理构造多变量辅助多项式的证明主干、无效性障碍，以及高维 Schmidt 子空间定理与 $S$-单位方程应用；
> 3. 转入超越数论与给出**有效**下界的 **Baker 对数线性型定理**，完整证明 $e$ 的超越性与 Hermite–Lindemann 机制，直连 Thue 方程有效求解与九个 Heegner 数。

## 9.1 连分数、Hurwitz 定理、Pell 方程与 Khintchine 定理

给定实数 $\alpha \in {\mathbb{R}}$，通过迭代取整与倒数得到简单连分数 $\alpha = [a_0; a_1, a_2, \dots]$（$a_0 \in {\mathbb{Z}}$，$a_k \in {\mathbb{Z}}_{>0}$ 对 $k \ge 1$）。定义第 $k$ 个渐近分数 $p_k / q_k = [a_0; a_1, \dots, a_k]$，满足递推 $p_k = a_k p_{k-1} + p_{k-2}$、$q_k = a_k q_{k-1} + q_{k-2}$（初值 $p_{-2}=0, p_{-1}=1, q_{-2}=1, q_{-1}=0$）及行列式恒等式

$$
p_k q_{k-1} - p_{k-1} q_k = (-1)^{k-1}. \tag{9.1}
$$

> [!IMPORTANT] 定理 9.1（Dirichlet 逼近、Legendre 判准与 Hurwitz 定理）
> 1. **（Dirichlet 定理）** 对任意实数 $\alpha \in {\mathbb{R}}$ 与正整数 $Q \ge 1$，存在整数 $p, q$（$1 \le q \le Q$）使 $|q\alpha - p| < 1/Q$；特别地，若 $\alpha \notin {\mathbb{Q}}$，存在无穷多既约分数 $p/q$ 使 $|\alpha - p/q| < 1/q^2$。
> 2. **（Legendre 判准）** 若整数 $p, q$（$q \ge 1, \gcd(p,q)=1$）满足 $|\alpha - p/q| < \frac{1}{2q^2}$，则 $p/q$ 必是 $\alpha$ 的某个连分数渐近分数 $p_k/q_k$。
> 3. **（Hurwitz 定理）** 对任意无理数 $\alpha \in {\mathbb{R}}\setminus{\mathbb{Q}}$，存在无穷多既约分数 $p/q$ 满足
>
> $$
> \left|\alpha - \frac{p}{q}\right| < \frac{1}{\sqrt{5}\,q^2}.
> $$
>
>   常数 $1/\sqrt{5}$ 最优：对黄金比例 $\varphi = \frac{1+\sqrt{5}}{2} = [1; 1, 1, \dots]$ 与任意 $c > \sqrt{5}$，仅有有限个分数满足 $|\varphi - p/q| < \frac{1}{c q^2}$。

**证明.** (1) 考察 $Q + 1$ 个小数部分 $\{0\cdot\alpha\}, \{1\cdot\alpha\}, \dots, \{Q\cdot\alpha\} \in [0, 1)$，将 $[0, 1)$ 等分为 $Q$ 个左闭右开子区间 $[(j-1)/Q, j/Q)$。由鸽巢原理存在 $0 \le q_1 < q_2 \le Q$ 落入同一区间，置 $q \coloneqq q_2 - q_1 \in [1, Q]$ 与 $p \coloneqq \lfloor q_2\alpha\rfloor - \lfloor q_1\alpha\rfloor$ 即得 $|q\alpha - p| < 1/Q$。对无理数不断加大 $Q$ 可迫使 $|q\alpha - p|$ 严格递减，产出无穷多既约分数。

(2) 参见习题 9.1（利用 $q_k \le q < q_{k+1}$ 时由行列式 (9.1) 得 $|\frac{p}{q} - \frac{p_k}{q_k}| \ge \frac{1}{qq_k}$，与三角不等式 $|\frac{p}{q}-\alpha| + |\alpha-\frac{p_k}{q_k}|$ 对比导出矛盾）。

(3) 证明任意连续三个渐近分数 $p_{k-1}/q_{k-1},\ p_k/q_k,\ p_{k+1}/q_{k+1}$ 中必至少有一个满足 $|\alpha - p_j/q_j| < \frac{1}{\sqrt{5}q_j^2}$。记 $r_j \coloneqq q_j\alpha - p_j$ 及 $\beta_j \coloneqq q_j |r_j|$，因 $r_{j-1}$ 与 $r_j$ 异号，由 (9.1) 得

$$
\frac{1}{q_j q_{j-1}} = \left|\frac{p_j}{q_j} - \frac{p_{j-1}}{q_{j-1}}\right|
  = \left|\alpha - \frac{p_j}{q_j}\right| + \left|\alpha - \frac{p_{j-1}}{q_{j-1}}\right|
  = \frac{\beta_j}{q_j^2} + \frac{\beta_{j-1}}{q_{j-1}^2}.
$$

反设 $\beta_j \ge 1/\sqrt{5}$ 对 $j = k-1, k, k+1$ 同时成立。令 $t \coloneqq q_k / q_{k-1}$，则上式化为 $t + t^{-1} \le \sqrt{5}$，即 $t^2 - \sqrt{5}\,t + 1 \le 0$，从而

$$
\frac{1}{\sqrt{5}}\Bigl(\frac{q_k}{q_{k-1}} + \frac{q_{k-1}}{q_k}\Bigr) \le 1
  \implies t = \frac{q_k}{q_{k-1}} < \frac{\sqrt{5} + 1}{2} = \varphi
$$

（因 $q_k/q_{k-1}$ 为有理数不可能等于无理数 $\varphi$，故严格不等号成立）。同理对 $(k, k+1)$ 有 $s \coloneqq q_{k+1}/q_k < \varphi$。但另一方面，递推式 $q_{k+1} = a_{k+1} q_k + q_{k-1} \ge q_k + q_{k-1}$ 两边除以 $q_k$ 给出 $s \ge 1 + t^{-1} > 1 + \varphi^{-1} = \varphi$，矛盾。故必有一项满足 $|\alpha - p_j/q_j| < \frac{1}{\sqrt{5}q_j^2}$。至于 $\varphi$ 的最优性：其渐近分数为 $p_k/q_k = F_{k+2}/F_{k+1}$，由 $|F_{k+1}\varphi - F_{k+2}| = \varphi^{-(k+1)}$ 得 $q_k^2|\varphi - p_k/q_k| = \frac{F_{k+1}}{\varphi^{k+1}} \to \frac{1}{\sqrt{5}}$，故对任何 $c > \sqrt{5}$，充分大的 $k$ 均违背 $|\varphi - p_k/q_k| < \frac{1}{cq_k^2}$；再结合 Legendre 判准（因 $c > \sqrt{5} > 2$，满足条件的分数必为渐近分数），仅有有限解。 $\blacksquare$

**Lagrange 谱、Markov 三元组与 Pell 方程。**无理数 $\alpha$ 的 **Lagrange 常数**定义为

$$
L(\alpha) \coloneqq \liminf_{q\to\infty} q^2 \min_{p\in{\mathbb{Z}}}|\alpha - p/q| \in [0, 1/\sqrt{5}].
$$

由 Markov 定理，大于 $1/3$ 的谱点恰为 $1/\sqrt{9 - 4/z^2}$，其中 $z$ 是**Markov 方程**

$$
x^2 + y^2 + z^2 = 3xyz \qquad (x, y, z \in {\mathbb{Z}}_{>0},\ x \le y \le z)
$$

的正整数解中的最大分量（前数个为 $(1,1,1)\to 1/\sqrt{5}$、$(1,1,2)\to 1/\sqrt{8}$、$(1,2,5)\to 5/\sqrt{221}$、$(1,5,13)\to 13/\sqrt{1517}$，构成单株三叉 Vieta 跳变树，极限恰为 $1/3$）。

对于代数次数 $2$ 的实数，**Lagrange 周期定理**断言：$\alpha \in {\mathbb{R}}\setminus{\mathbb{Q}}$ 的简单连分数最终周期，当且仅当 $\alpha$ 是二次无理数。特别地，对非平方正整数 $d$，**Pell 方程** $x^2 - dy^2 = 1$ 的全部正整数解恰由 $\sqrt{d}$ 的周期连分数渐近分数 $(p_k, q_k)$ 生成（若最小周期长为 $L$，则首个解在 $k = L - 1$ 当 $L$ 偶、$k = 2L - 1$ 当 $L$ 奇处取得，且 $(x_m, y_m)$ 满足 $x_m + y_m\sqrt{d} = (x_1 + y_1\sqrt{d})^m$）。例如 $d = 61$ 的周期长为 $11$（奇数），导致最小正整数解竟高达 $x_1 = 1\,766\,319\,049,\ y_1 = 226\,153\,980$。

**度量丢番图逼近：Khintchine 与 Duffin–Schaeffer。**转向 $[0, 1]$ 上的 Lebesgue 测度：设 $\psi : {\mathbb{Z}}_{>0} \to [0, \infty)$ 满足 $q\psi(q)$ 单调非增，**Khintchine 定理**断言 $[0, 1]$ 中使不等式 $|\alpha - p/q| < \psi(q)/q$ 有无穷多整数解 $(p, q)$ 的集合测度为 $1$ 当且仅当 $\sum_{q=1}^\infty \psi(q) = \infty$（否则测度为 $0$）。若去掉单调性假设且限定既约分数 $\gcd(p, q) = 1$，则 **Duffin–Schaeffer 定理**（Koukoulopoulos–Maynard 证明）断言相应的 $[0, 1]$ 子集测度为 $1$ 当且仅当 $\sum_{q=1}^\infty \frac{\varphi(q)}{q}\psi(q) = \infty$。

## 9.2 Liouville 界、Thue–Siegel–Roth 定理与 Schmidt 子空间定理

对于任意实数 $\alpha \in {\mathbb{R}}\setminus{\mathbb{Q}}$，定义其**无理度**（irrationality measure）$\mu(\alpha) \coloneqq \sup\{\mu : \exists^\infty\, p/q,\ |\alpha - p/q| < q^{-\mu}\}$。由 Dirichlet 定理恒有 $\mu(\alpha) \ge 2$，而由 Khintchine 定理几乎所有实数均满足 $\mu(\alpha) = 2$。那么代数无理数是否会被极度逼近？

> [!IMPORTANT] 定理 9.2（Liouville 不等式）
> 设 $\alpha \in {\mathbb{R}}$ 为次数 $d \ge 2$ 的实代数数。则存在仅依赖 $\alpha$ 的常数 $c(\alpha) > 0$，使得对一切有理数 $p/q \in {\mathbb{Q}}$（$q \ge 1$）均有
>
> $$
> \left|\alpha - \frac{p}{q}\right| \;\ge\; \frac{c(\alpha)}{q^d},
> $$
>
> 从而 $\mu(\alpha) \le d$。

**证明.** 取 $\alpha$ 的整系数本原极小多项式 $f(x) \in {\mathbb{Z}}[x]$（$\deg f = d$，在 ${\mathbb{Q}}$ 上不可约）。因 $d \ge 2$，任何有理数 $p/q$ 均不是 $f$ 的根，故 $q^d f(p/q)$ 是非零整数，满足 $|q^d f(p/q)| \ge 1$。若 $|\alpha - p/q| \ge 1$ 则取 $c(\alpha) \le 1$ 平凡成立。否则 $p/q \in [\alpha - 1, \alpha + 1]$，置 $M \coloneqq \max_{|t - \alpha|\le 1}|f'(t)| > 0$。由中值定理存在 $\xi$ 介于 $\alpha$ 与 $p/q$ 之间使

$$
\frac{1}{q^d} \le \left|f\!\left(\frac{p}{q}\right)\right|
  = \left|f\!\left(\frac{p}{q}\right) - f(\alpha)\right|
  = |f'(\xi)|\,\left|\alpha - \frac{p}{q}\right|
  \le M\left|\alpha - \frac{p}{q}\right|.
$$

取 $c(\alpha) \coloneqq \min(1, 1/M) > 0$ 即证。 $\blacksquare$

（由此，若一个无理数具有 $\mu(\alpha) = \infty$——例如 Liouville 常数 $L \coloneqq \sum_{k=1}^\infty 10^{-k!}$——它必然是**超越数**；这历史上首次给出了超越数的显式构造，详见习题 9.2。）

把上界指数从 $d$ 一举压缩至极限值 $2$ 的里程碑便是 Thue–Siegel–Roth 定理。

> [!IMPORTANT] 定理 9.3（Thue–Siegel–Roth 定理）
> 设 $\alpha \in {\mathbb{R}}$ 为任意实代数无理数（次数 $d \ge 2$）。则对任意实数 $\varepsilon > 0$，不等式
>
> $$
> \left|\alpha - \frac{p}{q}\right| < \frac{1}{q^{2 + \varepsilon}} \tag{9.2}
> $$
>
> 至多仅有**有限个**既约有理数解 $p/q$（$q \ge 1$）。等价地，每个实代数无理数的无理度精确等于 $\mu(\alpha) = 2$。

**证明主干与核心机制.** 反设存在无穷多既约分数满足 (9.2)，从中选取充分大的变量个数 $m$ 以及 $m$ 个分母极度递增的解 $p_1/q_1, \dots, p_m/q_m$（满足 $q_1$ 充分大，且 $\ln q_{j+1} / \ln q_j$ 充分大，控制各分母尺度互不干扰）。固定小参数 $\delta \in (0, 1/2)$，按四步导出矛盾：

1. **（辅助多项式：调用第 7 章 Siegel 引理）** 选取目标次数 $r_j \approx \frac{\ln q_1}{\ln q_j} r_1$（使所有 $q_j^{r_j}$ 处于同一量级 $Q$），构造非零整系数 $m$ 元多项式

$$
P(x_1, \dots, x_m) = \sum_{i_1=0}^{r_1}\cdots\sum_{i_m=0}^{r_m} c_{i_1,\dots,i_m} x_1^{i_1}\cdots x_m^{i_m} \in {\mathbb{Z}}[x_1,\dots,x_m],
$$

  要求在点 $(\alpha, \dots, \alpha)$ 处所有满足加权指标 $\sum_{j=1}^m \frac{k_j}{r_j} \le m(\frac{1}{2} - \delta)$ 的规范化偏导数 $\partial_{k_1,\dots,k_m} P(\alpha,\dots,\alpha)$ 全部为零（其中 $\partial_{k_1,\dots,k_m} \coloneqq \frac{1}{k_1!\cdots k_m!}\frac{\partial^{k_1+\cdots+k_m}}{\partial x_1^{k_1}\cdots\partial x_m^{k_m}}$）。当 $m$ 足够大时，中心极限定理（或 Hoeffding 界）表明满足该条件的方程个数显著少于总系数个数 $\prod (r_j+1)$ 的一半；由 **Siegel 引理**（定理 7.6，将代数数 $\alpha$ 按其整基展开为整线性方程组）必存在非零整解 $P$ 且系数高度受控 $\|P\|_\infty \le B^{r_1+\cdots+r_m}$（$B$ 仅依赖 $\alpha, m, \delta$）。
2. **（Roth 引理：有理点处的加权指标上界）** 定义多项式 $P$ 在点 $\mathbf{p}/\mathbf{q} = (p_1/q_1, \dots, p_m/q_m)$ 处的**加权指标** $\operatorname{ind}_{\mathbf{r}}(P; \mathbf{p}/\mathbf{q}) \coloneqq \min\{\sum_{j=1}^m k_j/r_j : \partial_{\mathbf{k}} P(\mathbf{p}/\mathbf{q}) \neq 0\}$。**Roth 引理**断言：若 $r_j/r_{j+1}$ 与 $q_j$ 充分极端且 $P$ 高度不致过大，则必有 $\operatorname{ind}_{\mathbf{r}}(P; \mathbf{p}/\mathbf{q}) \le \eta$（其中 $\eta > 0$ 可随 $m$ 任意压小；证明依托 Wronskian 行列式与对变量个数的归纳）。
3. **（指标下界与 Taylor 展开）** 选取达到指标最小值 $\operatorname{ind}_{\mathbf{r}}(P; \mathbf{p}/\mathbf{q}) = \theta \le \eta$ 的多重指标 $\mathbf{k}$，置 $R \coloneqq \partial_{\mathbf{k}} P \in {\mathbb{Z}}[x_1,\dots,x_m]$。一方面，$R(\mathbf{p}/\mathbf{q}) \neq 0$，故乘以分母得非零整数：

$$
\bigl|R(\mathbf{p}/\mathbf{q})\bigr| \;\ge\; \prod_{j=1}^m q_j^{-r_j}.
$$

  另一方面，对 $R$ 在 $(\alpha, \dots, \alpha)$ 处作 Taylor 展开。凡加权指标仍 $\le m(\frac{1}{2}-\delta) - \eta$ 的偏导数项全为零；其余每项均含乘积 $\prod_{j=1}^m (p_j/q_j - \alpha)^{s_j}$，结合假设 $|p_j/q_j - \alpha| < q_j^{-2-\varepsilon}$ 与 $q_j^{r_j} \approx Q$ 给出上界

$$
\bigl|R(\mathbf{p}/\mathbf{q})\bigr| \;\le\; C^{r_1+\cdots+r_m}\, Q^{-(2+\varepsilon)m(\frac{1}{2}-\delta-\eta/m)}.
$$
4. **（指数冲突）** 比较上下界：只要选定 $\delta, \eta$ 足够小使 $(2+\varepsilon)(\frac{1}{2}-\delta-\eta/m) > 1$（例如 $\delta + \eta/m < \frac{\varepsilon}{4(2+\varepsilon)}$），右侧负指数严格压倒左侧 $Q^{-m}$，当 $q_1$ 充分大时得出矛盾。 $\blacksquare$

**Roth 定理的无效性（Ineffectiveness）。**仔细审视上述反证法：它假设了无穷多解从而能挑选满足 $q_1$ 极大、$\ln q_{j+1}/\ln q_j$ 极大的 $m$ 元组 $(p_1/q_1, \dots, p_m/q_m)$，但一旦假设存在哪怕一个“极大反例”分母 $q_1$ 之后，无法从反证逻辑推出 $q_1$ 的显式上界。因此 Roth 定理虽证明解集有限，却不直接给出穷举求全解的终止界。

> [!IMPORTANT] 推论 9.4（Thue 方程整数解的有限性）
> 设 $F(x, y) \in {\mathbb{Z}}[x, y]$ 为次数 $d \ge 3$ 的不可约齐次多项式，$k \in {\mathbb{Z}}\setminus\{0\}$。则 Thue 方程 $F(x, y) = k$ 至多有有限组整数解 $(x, y) \in {\mathbb{Z}}^2$。

**证明.** 详见习题 9.4（将 $F(x, y) = a_0\prod_{i=1}^d (x - \alpha_i y) = k$ 除以 $y^d$，最近根 $\alpha_j$ 满足 $|\alpha_j - x/y| \ll |k| |y|^{-d}$；因 $d \ge 3$，取 $\varepsilon = 1/2$ 即可由 Roth 定理判定只有有限个解）。 $\blacksquare$

**高维推广：Schmidt 子空间定理与 $S$-单位方程。**Roth 定理的高维多线性型推广是 **Schmidt 子空间定理**：设 $n\ge 2$，$L_1, \dots, L_n$ 是 ${\mathbb{R}}^n$ 中 $n$ 个线性无关的代数系数线性型，则对任意 $\varepsilon > 0$，所有满足

$$
\prod_{i=1}^n |L_i(x)| < \|x\|_\infty^{-\varepsilon}
$$

的非零整数向量 $x \in {\mathbb{Z}}^n\setminus\{0\}$ 均落入**有限多个** ${\mathbb{Q}}$-有理真子空间之内（进一步还可包含有限个 $p$-进位 $v \in S$）。这一强力几何定理（与第 19–20 章算术张量几何及 Vojta 猜想遥相呼应）立刻导出两个惊人推论：(1) 任意高阶 $S$-单位方程 $u_1 + u_2 + \cdots + u_n = 1$（要求无非空真子集满足 $\sum_{i\in I} u_i = 0$，其中 $u_i$ 为数域 $K$ 中 $S$-单位群元素）仅有有限解；(2) 非退化 $n$ 维广义范数型方程亦仅有有限解。

## 9.3 超越数论与 Baker 对数线性型

超越数论不仅判断数是否非代数，更通过解析函数构造导出可计算的**有效**丢番图下界。

> [!IMPORTANT] 定理 9.5（$e$ 的超越性与 Hermite–Lindemann 定理）
> 1. 自然常数 $e$ 是超越数；
> 2. （Hermite–Lindemann 定理）对任意非零代数数 $\alpha \in {\overline{\mathbb{Q}}}^\times$，$e^\alpha$ 必为超越数（特别地，取 $\alpha = \pi i$ 得 $\pi$ 为超越数，否定古希腊化圆为方问题）。

**证明.** 这里给出 (1) 的完整自包含证明（(2) 的共轭对称推广见习题 9.5）。反设 $e$ 为代数数，满足整系数方程

$$
c_0 + c_1 e + c_2 e^2 + \cdots + c_m e^m = 0 \qquad (c_i \in {\mathbb{Z}},\ c_0 \neq 0,\ m \ge 1).
$$

选取充分大的素数 $p > \max(m, |c_0|)$，构造 Hermite 辅助多项式（次数 $d = mp + p - 1$）：

$$
f(x) \coloneqq \frac{x^{p-1}(x - 1)^p (x - 2)^p \cdots (x - m)^p}{(p - 1)!}.
$$

置 $F(x) \coloneqq \sum_{j=0}^d f^{(j)}(x)$，注意到 $\frac{\mathrm{d}}{\mathrm{d} x}(e^{-x} F(x)) = -e^{-x} f(x)$，从而对任意整数 $k \in \{0, 1, \dots, m\}$ 均有

$$
e^k F(0) - F(k) = e^k \int_0^k e^{-t} f(t)\,\mathrm{d} t.
$$

对 $k = 0, \dots, m$ 乘以 $c_k$ 并求和，利用假设 $\sum_{k=0}^m c_k e^k = 0$ 得

$$
-\underbrace{\sum_{k=0}^m c_k F(k)}_{\eqqcolon\, I}
  = \underbrace{\sum_{k=1}^m c_k e^k \int_0^k e^{-t} f(t)\,\mathrm{d} t}_{\eqqcolon\, J}.
$$

*整数性与非零性*：检查 $f^{(j)}(k)$ 的整除性。当 $k \ge 1$ 时，$(x-k)^p$ 为 $f$ 的因子，故仅 $j \ge p$ 时 $f^{(j)}(k) \neq 0$，且每项在求导后含 $p!$ 除以 $(p-1)!$ 得因子 $p$，从而 $p \mid F(k)$。当 $k = 0$ 时，$x^{p-1}$ 使 $j < p - 1$ 项为零；$j \ge p$ 项同理被 $p$ 整除；而唯一余项为 $j = p - 1$：

$$
f^{(p-1)}(0) = (-1)^{mp} (m!)^p.
$$

因 $p > \max(m, |c_0|)$，故 $p \nmid c_0 f^{(p-1)}(0)$。于是 $I = \sum_{k=0}^m c_k F(k) \equiv c_0 (-1)^{mp}(m!)^p \not\equiv 0 \pmod p$，特别地 $I$ 是非零整数，$|I| \ge 1$。

*解析衰减上界*：对一切 $t \in [0, m]$，有 $|f(t)| \le \frac{m^{p-1} m^{mp}}{(p-1)!} = \frac{m^{(m+1)p - 1}}{(p-1)!}$，故

$$
|J| \le \sum_{k=1}^m |c_k| e^k \cdot k \cdot \frac{m^{(m+1)p - 1}}{(p-1)!}
  \le C_m \frac{(m^{m+1})^p}{(p-1)!},
$$

其中 $C_m$ 仅依赖 $c_0, \dots, c_m$ 与 $m$（与素数 $p$ 无关）。当素数 $p \to \infty$ 时，阶乘 $(p-1)!$ 压倒指数 $(m^{m+1})^p$，使 $|J| < 1$，与 $|J| = |I| \ge 1$ 矛盾。故 $e$ 必为超越数。 $\blacksquare$

**Lindemann–Weierstrass、Gelfond–Schneider 与 Baker 有效界。**同一辅助函数思想一路延伸出三座高峰：

1. **Lindemann–Weierstrass 定理**：若 $\alpha_1, \dots, \alpha_n \in {\overline{\mathbb{Q}}}$ 在 ${\mathbb{Q}}$ 上线性无关，则 $e^{\alpha_1}, \dots, e^{\alpha_n}$ 在 ${\overline{\mathbb{Q}}}$ 上代数无关。
2. **Gelfond–Schneider 定理（Hilbert 第七问题）**：若 $\alpha \in {\overline{\mathbb{Q}}}\setminus\{0, 1\}$ 且 $\beta \in {\overline{\mathbb{Q}}}\setminus{\mathbb{Q}}$，则 $\alpha^\beta = e^{\beta\ln\alpha}$ 必为超越数（如 $2^{\sqrt{2}}$ 与 $e^\pi = (-1)^{-i}$ 均为超越数）。
3. **Baker 对数线性型定理**（将定性超越推进为**定量有效下界**）：设 $\alpha_1, \dots, \alpha_n \in {\overline{\mathbb{Q}}}^\times$ 为代数数，其对数 $\ln\alpha_1, \dots, \ln\alpha_n$ 在 ${\mathbb{Q}}$ 上线性无关，则任意非零整线性组合 $\Lambda \coloneqq b_1 \ln\alpha_1 + \cdots + b_n \ln\alpha_n$（$b_i \in {\mathbb{Z}}$，$B \coloneqq \max(2, \max_i |b_i|)$）均满足**显式可计算**下界：

$$
|\Lambda| \;>\; B^{-C(\alpha_1, \dots, \alpha_n)}, \tag{9.3}
$$

  其中常数 $C(\alpha_1, \dots, \alpha_n) > 0$ 完全可由诸 $\alpha_i$ 的次数与高度显式算出（典型形式为 $C_0(n, d)\prod_{i=1}^n \ln A_i$）。

Baker 有效下界 (9.3) 直接催生了两项里程碑突破：(a) **Thue 方程有效求解**：对 $F(x, y) = k$（$\deg F \ge 3$），将单位群分解代入取对数得极小线性型 $|b_1\ln|\eta_1| + \cdots + b_r\ln|\eta_r| + \ln\gamma| \ll |y|^{-d}$，联立 (9.3) 立即锁死 $\max(|x|, |y|) \le C_{\mathrm{eff}}(F, k)$，化有限为可穷举；(b) **虚二次域类数 $1$ 问题**（Baker–Stark–Heegner 定理）：结合 $h(D) = 1$ 时 $e^{\pi\sqrt{|D|}}$ 极度接近整数的性质（例如 $e^{\pi\sqrt{163}} \approx 640320^3 + 744 - 7.5\times 10^{-13}$），利用两/三项对数线性型下界一举锁死 $|D|$ 的显式上限，最终完全确立全部九个类数 $1$ 的虚二次域基本判别式为

$$
D \in \{-3,\, -4,\, -7,\, -8,\, -11,\, -19,\, -43,\, -67,\, -163\}.
$$

> [!WARNING] 丢番图逼近与超越理论中的三类常见陷阱
> 1. **误将 Roth 定理当作有效终止判据**：尽管 Roth 证明了 $|\sqrt[3]{2} - p/q| < q^{-2.01}$ 仅有限解，但绝不可仅凭 Roth 宣称某界以外无解；若需显式上界 $q \le Q_0$，另需在这一指数下有效的逼近估计。Thue 方程中使用的 Baker 界并不直接给出这样的估计。
> 2. **忽视 $S$-单位方程的“退化子集”条件**：在 $u_1 + u_2 + u_3 = 1$ 中，若允许部分和为零（如 $u_1 = 1,\ u_2 = -u_3$），则 $u_2$ 可取任意 $S$-单位，当 $S$-单位群无限时就有无穷多解。定理只保证非退化解的集合有限。
> 3. **误以为 $e^{\pi\sqrt{163}}$ 是整数或误用 Gelfond–Schneider**：Ramanujan 近似整数 $e^{\pi\sqrt{163}}$ 与 $640320^3 + 744$ 相差约 $7.5\times 10^{-13}$（绝非零，实际上 $e^{\pi\sqrt{163}} = (-1)^{-i\sqrt{163}}$ 由 Gelfond–Schneider 定理确为超越数）。

## 9.4 算法实现：Pell 方程、Markov 树与近似整数检验

### Python (`decimal` / 精确整数)：Pell 方程、Markov 三元组与 $e^{\pi\sqrt{163}}$

```python
import math
from decimal import Decimal, getcontext

# (1) Periodic continued fraction and minimal Pell solution x2 - d*y2 = 1
def pell_minimal(d):
    a0 = math.isqrt(d)
    assert a0 * a0 != d
    m, k, a = 0, 1, a0
    p0, p1 = 0, 1
    q0, q1 = 1, 0
    period = []
    while True:
        p = a * p1 + p0
        q = a * q1 + q0
        if p * p - d * q * q == 1:
            return p, q, period
        p0, p1 = p1, p
        q0, q1 = q1, q
        m = k * a - m
        k = (d - m * m) // k
        a = (a0 + m) // k
        period.append(a)

for d in (2, 7, 13, 61, 109):
    x, y, per = pell_minimal(d)
    assert x * x - d * y * y == 1
    print(f"Pell d={d:3d}: x={x}, y={y}")

# (2) Generate first Markov triples x2 + y2 + z2 = 3xyz via BFS Vieta jumping
triples = {(1, 1, 1), (1, 1, 2), (1, 2, 5)}
queue = [(1, 2, 5)]
while len(triples) < 20:
    x, y, z = queue.pop(0)
    for nxt in (
        tuple(sorted((x, z, 3 * x * z - y))),
        tuple(sorted((y, z, 3 * y * z - x))),
    ):
        if nxt not in triples and nxt[0] * nxt[0] + nxt[1] * nxt[1] + nxt[2] * nxt[2] == 3 * nxt[0] * nxt[1] * nxt[2]:
            triples.add(nxt)
            queue.append(nxt)
top = sorted(triples, key=lambda t: t[2])[:10]
for x, y, z in top:
    L = 1.0 / math.sqrt(9.0 - 4.0 / (z * z))
    print(f"Markov {str((x, y, z)):14s} -> Lagrange={L:.6f} (limit 1/3={1/3:.6f})")

# (3) High-precision Ramanujan near-integer exp(pi*sqrt(163)) vs 640320 cubed + 744
getcontext().prec = 50
# Compute pi via Chudnovsky-free Machin formula: pi/4 = 4*atan(1/5) - atan(1/239)
def atan_inv(n):
    n2 = Decimal(n * n)
    term = Decimal(1) / Decimal(n)
    s = term
    k = 1
    while True:
        term = -term / n2
        add = term / Decimal(2 * k + 1)
        if add == 0:
            break
        s += add
        k += 1
    return s

pi_hp = 4 * (4 * atan_inv(5) - atan_inv(239))
val = (pi_hp * Decimal(163).sqrt()).exp()
tgt = Decimal(640320 ** 3 + 744)
diff = tgt - val
print(f"640320^3+744 - e^(pi*sqrt(163)) = {float(diff):.3e}")
assert Decimal("7e-13") < diff < Decimal("8e-13")
```

> [!NOTE] 多维视角与跨卷贯通：丢番图逼近、类数与算术几何前沿
> 1. **与卷六前八章的闭环**：第 7 章 Siegel 引理驱动本章 Roth 定理的多变量辅助多项式；第 8 章不定二元型与类数 $h(-d)=1$ 直接与本章 Pell 方程周期和 Heegner 数 $163$ 对应的近似整数 $e^{\pi\sqrt{163}}$ 合流；第 1 章单位定理与 $S$-单位群是 Thue 方程有效化的代数框架。
> 2. **通往第 14–20 章前沿**：Roth 与 Schmidt 子空间定理将在第 14 章升级为曲线上的 Faltings 定理与高度机器，并在第 19–20 章的算术张量几何与 Schanuel/Vojta 猜想路线中得到全新几何视角。

## 本章习题

1. **9.1** **[基础]**  补全定理 9.1(2)（Legendre 判准）的完整证明：设 $\alpha \in {\mathbb{R}}$、$p, q \in {\mathbb{Z}}$（$q \ge 1, \gcd(p,q)=1$）满足 $|\alpha - p/q| < \frac{1}{2q^2}$，证明 $p/q$ 必为 $\alpha$ 的某个简单连分数渐近分数 $p_k/q_k$。
2. **9.2** **[基础]**  考虑 Liouville 常数 $L \coloneqq \sum_{k=1}^\infty 10^{-k!}$。证明 $L$ 为无理数且对任意正整数 $d \ge 1$ 均存在无穷多既约分数 $p_n/q_n$ 满足 $|L - p_n/q_n| < q_n^{-d}$（即无理度 $\mu(L) = \infty$），进而由定理 9.2 推出 $L$ 是超越数。
3. **9.3** **[进阶]**  展开 $\sqrt{61}$ 的简单连分数（验证其周期长度为 $11$，回文对称），并核验 $x = 1\,766\,319\,049,\ y = 226\,153\,980$ 是 Pell 方程 $x^2 - 61y^2 = 1$ 的最小正整数解（说明为何第 $10$ 渐近分数给出的是 $x^2 - 61y^2 = -1$ 而须推进至第 $21$ 渐近分数）。
4. **9.4** **[进阶]**  结合 Roth 定理 9.3 完整证明推论 9.4（Thue 方程 $F(x, y) = k$ 在 $\deg F \ge 3$ 且 $F$ 在 ${\mathbb{Q}}$ 上不可约时至多有有限组整解；特别给出 $x^3 - 2y^3 = k$ 的具体参数验证）。
5. **9.5** **[挑战]**  证明 $\pi$ 是超越数（仿照定理 9.5(1) 的 Hermite 辅助积分法：反设 $\pi$ 代数，则 $\alpha \coloneqq i\pi$ 为代数数且满足 $e^\alpha + 1 = 0$，展开 $\prod_{j=1}^d (1 + e^{\alpha_j}) = 0$ 并构造对称辅助多项式导出非零整数与指数衰减上界的矛盾）。
6. **9.6** **[编程]**  编写自包含 Python（`decimal` 高精度）程序：计算 $\alpha_1 = \sqrt[3]{2}$ 与 $\alpha_2 = \pi$ 的简单连分数渐近分数（扫描全部 $q \le 10^5$），逐一计算其有效逼近品质 $\mu_{\mathrm{eff}}(p/q) \coloneqq -\ln|\alpha - p/q|/\ln q$，验证 $\sqrt[3]{2}$ 逼近品质贴合 Roth 极限 $2$，而 $\pi$ 的异常好逼近 $355/113$（品质约 $3.20$）对应其连分数中的大偏商 $292$。
