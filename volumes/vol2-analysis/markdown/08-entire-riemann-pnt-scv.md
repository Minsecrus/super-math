# 第 8 章 整函数分解、黎曼面、解析数论与多复变导引

> [!TIP] 由零极点重构全局函数，以及高维复分析的几何现象
> 一个复多项式由其零点集（计重数）唯一决定到只差一个非零常数倍：$P(z) = c\prod_{k=1}^d (z - a_k)$。但超越整函数（如 $\sin(\pi z)$）拥有无穷多个零点，直接相乘往往发散；如何由给定的零点或极点构造整函数与亚纯函数？Weierstrass 乘积分解、Hadamard 增长阶分解与 Mittag–Leffler 极点指定定理是这一全局构造理论的三项核心结果。
>
>   借助这些工具，复分析自然延伸到解析数论、复几何与多复变领域：一方面，Riemann $\zeta(s)$ 的解析延拓、函数方程与 Newman 复解析陶伯定理仅由边界线 $\operatorname{Re} s = 1$ 无零点即导出素数定理 $\pi(x) \sim x/\ln x$；另一方面，复环面 $\mathbb{C}/\Lambda$ 引出联系代数几何的椭圆函数 $\wp(z)$ 与黎曼面单值化，而在多复变空间 $\mathbb{C}^n$（$n \ge 2$）中，Hartogs 延拓现象与 $\mathbb{B}^2 \not\cong \mathbb{D}^2$ 呈现出与一维截然不同的特征，并将延拓问题引向 Levi 伪凸性与非齐次 $\overline{\partial}$-方程。

## 8.1 整函数与亚纯函数的全局构造

### 8.1.1 无穷乘积收敛判准与 Weierstrass 乘积分解

> [!NOTE] 定义 8.1（无穷乘积的收敛与绝对收敛）
> 设 $\{a_n\}_{n=1}^\infty \subset \mathbb{C}$。称无穷乘积 $\prod_{n=1}^\infty (1 + a_n)$**收敛**，若存在下标 $N$ 使得对一切 $n > N$ 有 $1 + a_n \neq 0$，且尾段部分积 $P_M^{(N)} \coloneqq \prod_{n=N+1}^M (1 + a_n)$ 在 $M \to \infty$ 时趋于一个**非零**有限极限 $P^{(N)} \neq 0$；此时定义乘积值为 $\bigl(\prod_{n=1}^N (1+a_n)\bigr) P^{(N)}$。若 $\prod_{n=1}^\infty (1 + |a_n|)$ 收敛，称原乘积**绝对收敛**。

之所以强制要求尾段极限非零，是为确保“无穷乘积为零当且仅当至少有一个因子为零”——否则像 $\prod_{n=1}^\infty \frac{1}{2} = \lim_{N\to\infty} 2^{-N} = 0$ 这样每项非零却“发散到零”的乘积会破坏零点重数的严格对应。在复分析中，无穷乘积与对数级数精准对应：

> [!IMPORTANT] 命题 8.2（无穷乘积绝对收敛判准）
> $\prod_{n=1}^\infty (1 + a_n)$ 绝对收敛（从而收敛且任意重排不改极限）$\iff \sum_{n=1}^\infty |a_n| < \infty$。进一步，若函数列 $f_n \in \mathcal{O}(\Omega)$ 满足 $\sum_{n=1}^\infty |f_n(z)|$ 在 $\Omega$ 的每个紧集上一致收敛，则 $F(z) \coloneqq \prod_{n=1}^\infty (1 + f_n(z))$ 在 $\Omega$ 局部一致收敛为全纯函数，其零点集恰为各因子零点之并（计重数），且在非零点处对数导数可逐项求导：$\frac{F'(z)}{F(z)} = \sum_{n=1}^\infty \frac{f_n'(z)}{1 + f_n(z)}$。

**证明.** 利用初等不等式 $1 + x \le e^x$（$x \ge 0$）及当 $|w| \le \frac{1}{2}$ 时 $\frac{1}{2}|w| \le |\operatorname{Log}(1+w)| \le 2|w|$（由 Taylor 级数 $|\sum_{k=1}^\infty \frac{(-1)^{k-1}w^k}{k}| \le |w|\sum_{k=0}^\infty 2^{-k} = 2|w|$）。若 $\sum |f_n|$ 在紧集 $K$ 一致收敛，取 $N$ 使 $n > N$ 时 $\sup_K |f_n| \le \frac{1}{2}$，则 $\sum_{n>N} \operatorname{Log}(1 + f_n(z))$ 在 $K$ 上绝对一致收敛于全纯函数 $H(z)$，取指数立得尾段乘积一致收敛至处处非零的全纯函数 $e^{H(z)}$。对数导数逐项求导由第 7 章全纯一致极限可微性（定理 7.6(5)）即得。 $\blacksquare$

当给定零点序列 $|a_n| \to \infty$ 但 $\sum |a_n|^{-1} = \infty$（例如 $a_n = n$）时，朴素乘积 $\prod (1 - z/a_n)$ 发散。Weierstrass 的方法是在每个线性因子外乘以无零点的指数收敛因子，以抵消对数展开的前 $p$ 阶项。

> [!NOTE] 定义 8.3（Weierstrass 典范因子）
> 记 $\mathbb{N}_0 \coloneqq \{0, 1, 2, \dots\}$。对每个非负整数 $p \in \mathbb{N}_0$，定义 $p$ 阶 **Weierstrass 典范因子**（elementary factor）为
>
> $$
> \begin{gathered}
> E_0(z) \coloneqq 1 - z, \\
>     E_p(z) \coloneqq (1 - z)\exp\!\left(z + \frac{z^2}{2} + \cdots + \frac{z^p}{p}\right)
>     \quad (p \ge 1).
> \end{gathered}
> $$

> [!IMPORTANT] 引理 8.4（典范因子尾项界）
> 当 $|z| \le \frac{1}{2}$ 时，对任意 $p \ge 0$ 皆有 $|1 - E_p(z)| \le 4|z|^{p+1}$。

**证明.** $p=0$ 显然。对 $p \ge 1$ 与 $|z| \le \frac{1}{2}$，记 $w \coloneqq \operatorname{Log} E_p(z) = -\sum_{k=p+1}^\infty \frac{z^k}{k}$，则
  
$$
|w| \le \sum_{k=p+1}^{\infty} \frac{|z|^k}{p+1}
    \le |z|^{p+1} \sum_{j=0}^{\infty} 2^{-j} = 2|z|^{p+1} \le 1.
$$

  因 $|w| \le 1$ 时 $|1 - e^w| = \bigl|\sum_{m=1}^\infty \frac{w^m}{m!}\bigr| \le |w|\sum_{m=1}^\infty \frac{1}{m!} = (e-1)|w| < 2|w|$，立得 $|1 - E_p(z)| \le 4|z|^{p+1}$。 $\blacksquare$

> [!IMPORTANT] 定理 8.5（Weierstrass 乘积分解定理）
> 设 $\{a_n\}_{n=1}^\infty \subset \mathbb{C}\setminus\{0\}$ 为任意无有限聚点的序列（允许重复以表重数，故 $|a_n| \to \infty$），$m \in \mathbb{N}_0$。则存在非负整数列 $\{p_n\}$（例如直接取 $p_n = n - 1$）使典范乘积 $P(z) = z^m \prod_{n=1}^\infty E_{p_n}(z/a_n)$ 在 $\mathbb{C}$ 上局部一致收敛为恰以 $0$（$m$ 重）及 $\{a_n\}$ 为零点的整函数。进而，**任意非零整函数 $f \in \mathcal{O}(\mathbb{C})$ 皆可分解为**
>
> $$
> f(z) = e^{g(z)} z^m \prod_{n=1}^{\infty} E_{p_n}\!\left(\frac{z}{a_n}\right),
> $$
>
>   其中 $g \in \mathcal{O}(\mathbb{C})$ 为某整函数（若非零零点只有有限个，则乘积退化为有限乘积或空积）。

**证明.** 对任意半径 $R > 0$，因 $|a_n| \to \infty$，存在 $N$ 使一切 $n > N$ 满足 $|a_n| \ge 2R$，从而当 $|z| \le R$ 时 $|z/a_n| \le \frac{1}{2}$。取 $p_n = n - 1$，由引理 8.4 知
  
$$
\left|1 - E_{n-1}\!\left(\frac{z}{a_n}\right)\right|
    \le 4\left|\frac{z}{a_n}\right|^n \le 4 \cdot 2^{-n},
$$

  级数 $\sum 4 \cdot 2^{-n}$ 收敛。由命题 8.2，乘积 $P(z)$ 在任意闭盘 $|z| \le R$ 上一致收敛为整函数且恰好拥有预设零点。最后，对任意与 $P$ 同零点（含重数）的整函数 $f$，商 $f/P$ 的全部奇点皆可去且处处非零；因 $\mathbb{C}$ 单连通，存在全纯对数 $g \in \mathcal{O}(\mathbb{C})$ 使 $f/P = e^g$，证毕。 $\blacksquare$

#### 例 8.6（$\sin(\pi z)$ 无穷乘积与 Euler 巴塞尔级数）

  $\sin(\pi z)$ 的零点为全体整数 $\mathbb{Z}$（皆为单零点）。由于 $\sum_{n\neq 0} |n|^{-2} < \infty$，统一取 $p_n = 1$ 即可收敛；将正负配对 $E_1(z/n)E_1(-z/n) = 1 - z^2/n^2$ 合并，立得 $P(z) = \pi z \prod_{n=1}^\infty \bigl(1 - \frac{z^2}{n^2}\bigr)$ 为恰具相同零点的整函数，且 $\lim_{z\to 0} \frac{\sin(\pi z)}{P(z)} = 1$。计算两者的对数导数，借由 $\pi\cot(\pi z)$ 的极点部分分式展开（可由留数定理或倍角恒等式 $\cot z = \frac{1}{2}[\cot\frac{z}{2} - \tan\frac{z}{2}]$ 证得）
  
$$
\pi\cot(\pi z) = \frac{1}{z} + \sum_{n=1}^{\infty} \frac{2z}{z^2 - n^2} = \frac{P'(z)}{P(z)},
$$

  故 $\bigl(\frac{\sin(\pi z)}{P(z)}\bigr)' \equiv 0$，即得经典乘积恒等式
  
$$
\sin(\pi z) = \pi z \prod_{n=1}^{\infty} \left(1 - \frac{z^2}{n^2}\right).
$$

  比较等式两边 $z^3$ 项系数：$-\frac{\pi^3}{6} = -\pi \sum_{n=1}^\infty \frac{1}{n^2}$，立即得到 $\zeta(2) = \sum_{n=1}^\infty \frac{1}{n^2} = \frac{\pi^2}{6}$。

### 8.1.2 整函数增长阶、Hadamard 分解与 Mittag–Leffler 定理

Weierstrass 分解中的指数因子 $e^{g(z)}$ 增长速度不受限制。若对整函数在无穷远处的模长施加有限阶指数型增长界，则 $g(z)$ 必退化为有限次多项式。

> [!NOTE] 定义 8.7（整函数的增长阶）
> 设 $f$ 为非常数整函数，记 $M_f(r) \coloneqq \max_{|z|=r}|f(z)|$。定义 $f$ 的**增长阶**（order of growth）为
>
> $$
> \rho(f) \coloneqq \limsup_{r \to \infty} \frac{\ln\ln M_f(r)}{\ln r} \in [0, +\infty].
> $$
>
>   等价地，$\rho(f)$ 是使对一切 $\varepsilon > 0$ 皆存在 $A_\varepsilon, B_\varepsilon > 0$ 满足 $|f(z)| \le A_\varepsilon \exp(B_\varepsilon |z|^{\rho + \varepsilon})$ 的最小下确界。例如 $\rho(e^{z^k}) = k$、$\rho(\sin(\pi z)) = 1$、$\rho(\cos\sqrt{z}) = 1/2$，而 $\rho(e^{e^z}) = +\infty$。

建立整函数增长阶与零点分布定量关系的两项基本前置工具是 **Jensen 公式**（把圆盘内零点模长与圆周对数模均值精确相连）与 **Borel–Carathéodory 不等式**（由全纯函数实部的上界反控其全模长）：

> [!IMPORTANT] 定理 8.8（Jensen 公式与 Borel–Carathéodory 不等式）
> 1. **（Jensen 公式）** 设 $f$ 在闭圆盘 $\overline{D}_R(0)$（$R > 0$）的某开邻域上全纯，$f(0) \neq 0$，且 $f$ 在开圆盘 $D_R(0)$ 内的全部零点（计重数）为 $a_1, \dots, a_N$（假设圆周 $|z| = R$ 上无零点；若圆周上有零点，公式在广义 Lebesgue 积分意义下依然成立）。则
>
> $$
> \ln|f(0)| + \sum_{k=1}^{N} \ln\frac{R}{|a_k|}
>       = \frac{1}{2\pi}\int_{0}^{2\pi} \ln\bigl|f(R e^{i\theta})\bigr|\,\mathrm{d}\theta.
> $$
> 2. **（Borel–Carathéodory 不等式）** 设 $g$ 在 $\overline{D}_R(0)$ 的某开邻域上全纯，记圆周实部极大值 $A(R) \coloneqq \max_{|z| = R} \operatorname{Re} g(z)$。则对一切 $0 < r < R$ 均有
>
> $$
> \max_{|z| \le r} |g(z)|
>       \le \frac{2r}{R - r}\,A(R) + \frac{R + r}{R - r}\,|g(0)|.
> $$

**证明.** **(1)** 逐一除以 Blaschke 因子以消去圆盘内的全部零点：定义
  
$$
h(z) \coloneqq f(z) \prod_{k=1}^{N} \frac{R^2 - \overline{a_k}\, z}{R(a_k - z)}.
$$

  每个因子在 $z = a_k$ 处的单极点恰抵消 $f$ 的零点，且其零点 $R^2/\overline{a_k}$ 位于闭圆盘外部（$|R^2/\overline{a_k}| > R$），故 $h$ 在 $\overline{D}_R(0)$ 的某开邻域上全纯且处处非零。从而 $\ln|h(z)|$ 在该邻域上调和，由调和函数的平均值性质（第 7 章）得
  
$$
\ln|h(0)| = \frac{1}{2\pi}\int_{0}^{2\pi} \ln\bigl|h(R e^{i\theta})\bigr|\,\mathrm{d}\theta.
$$

  在圆周 $|z| = R$ 上，因 $z\bar{z} = R^2$，每个因子的模恒为 $1$：
  
$$
\left|\frac{R^2 - \overline{a_k}\, z}{R(a_k - z)}\right|
    = \left|\frac{z(\bar{z} - \overline{a_k})}{R(a_k - z)}\right| = \frac{|z|}{R} = 1,
$$

  故 $|h(R e^{i\theta})| = |f(R e^{i\theta})|$；而 $|h(0)| = |f(0)|\prod_{k=1}^N \frac{R}{|a_k|}$，取对数即得 Jensen 公式。

  **(2)** 先设 $g(0) = 0$（且 $g \not\equiv 0$）。由调和函数 $\operatorname{Re} g$ 的极大值原理知 $A(R) > \operatorname{Re} g(0) = 0$。构造 Cayley 分式函数
  
$$
\varphi(z) \coloneqq \frac{g(z)}{2A(R) - g(z)}.
$$

  对一切 $|z| \le R$，因 $\operatorname{Re} g(z) \le A(R)$，有 $\operatorname{Re} g(z) \le 2A(R) - \operatorname{Re} g(z)$ 且二者平方对比立得 $|g(z)| \le |2A(R) - g(z)|$（且分母不取零），故 $\varphi$ 在 $\overline{D}_R(0)$ 上全纯，满足 $\varphi(0) = 0$ 与 $|\varphi(z)| \le 1$。由 Schwarz 引理（第 7 章），对 $|z| \le r < R$ 有 $|\varphi(z)| \le r/R$。反解 $g(z) = \frac{2A(R)\varphi(z)}{1 + \varphi(z)}$ 即得 $|g(z)| \le \frac{2r}{R - r} A(R)$。对一般 $g(0) \neq 0$，将上式应用于 $g_1(z) \coloneqq g(z) - g(0)$（其满足 $A_{g_1}(R) = A(R) - \operatorname{Re} g(0) \le A(R) + |g(0)|$），由三角不等式立得 $|g(z)| \le \frac{2r}{R - r}(A(R) + |g(0)|) + |g(0)| = \frac{2r}{R - r} A(R) + \frac{R + r}{R - r}|g(0)|$。 $\blacksquare$

> [!IMPORTANT] 定理 8.9（Hadamard 分解定理与 Mittag–Leffler 定理）
> 1. **Hadamard 分解定理**：设非常数整函数 $f$ 具有有限增长阶 $\rho < \infty$，令 $k \coloneqq \lfloor \rho \rfloor$，非零零点列为 $\{a_n\}$（计重数）。则对一切 $\varepsilon > 0$ 级数 $\sum |a_n|^{-(\rho+\varepsilon)} < \infty$（特别 $\sum |a_n|^{-(k+1)} < \infty$），且存在次数**至多为 $k$** 的多项式 $P(z)$ 使得
>
> $$
> f(z) = e^{P(z)} z^m \prod_{n=1}^{\infty} E_k\!\left(\frac{z}{a_n}\right).
> $$
> 2. **Mittag–Leffler 极点指定定理**：设 $\{b_n\}_{n=1}^\infty \subset \mathbb{C}$ 为无有限聚点的互异点列，每点处预设主部多项式 $Q_n(z) = \sum_{j=1}^{m_n} \frac{c_{n,j}}{(z - b_n)^j}$。则存在 $\mathbb{C}$ 上的亚纯函数 $f$，其全部极点恰为 $\{b_n\}$ 且在每个 $b_n$ 处的主部恰为 $Q_n(z)$。

**证明.** (1) *证明核心骨架*：不妨设 $f(0) \neq 0$（否则先除以 $z^m$）。对闭盘 $|z| \le r$ 内全部零点 $a_1, \dots, a_N$ 与 $R = 2r$，由 Jensen 公式（定理 8.8(1)）得 $\ln\frac{R^N}{|a_1\cdots a_N|} \le \frac{1}{2\pi}\int_0^{2\pi}\ln|f(Re^{i\theta})|\,\mathrm{d}\theta - \ln|f(0)|$，从而导出零点计数 $n(r) \le C_\varepsilon r^{\rho+\varepsilon}$，进而由分部求和立得 $\sum |a_n|^{-(k+1)} < \infty$，故典范乘积 $\Pi(z) = z^m\prod E_k(z/a_n)$ 收敛且本身增长阶 $\le \rho$。写出 $e^{g(z)} = f(z)/\Pi(z)$：在避开零点的圆周 $|z| = R_j \to \infty$ 上有下界估计 $|\Pi(z)| \ge \exp(-C R_j^{\rho+\varepsilon})$，故 $\operatorname{Re} g(z) \le C' R_j^{\rho+\varepsilon}$。最后应用 Borel–Carathéodory 不等式（定理 8.8(2)）与 Cauchy 估计于 $g$，得 $|g^{(k+1)}(0)| \le C'' R_j^{\rho+\varepsilon-(k+1)} \to 0$（取 $\varepsilon$ 充分小使 $\rho+\varepsilon < k + 1$），故 $g$ 为次数 $\le k$ 的多项式。

  (2) 若某点位于原点（记为 $b_0=0$）则单独保留 $Q_0$，否则置 $Q_0 \equiv 0$，不妨设其余极点满足 $0 < |b_1| \le |b_2| \le \cdots \to \infty$。对每个 $n \ge 1$，$Q_n(z)$ 在圆盘 $|z| < |b_n|$ 内全纯，故其原点 Taylor 展开在闭盘 $|z| \le \frac{1}{2}|b_n|$ 上一致收敛。取截断 Taylor 多项式 $P_n(z)$ 使 $\sup_{|z| \le |b_n|/2} |Q_n(z) - P_n(z)| \le 2^{-n}$。定义
  
$$
f(z) \coloneqq Q_0(z) + \sum_{n=1}^{\infty} \bigl(Q_n(z) - P_n(z)\bigr).
$$

  对任意闭盘 $|z| \le R$，除有限项 $|b_n| < 2R$ 外，其余各项满足 $|Q_n(z) - P_n(z)| \le 2^{-n}$，故余项级数一致收敛为全纯函数。因此 $f$ 在全平面亚纯且在每点 $b_n$ 处主部恰为 $Q_n(z)$。 $\blacksquare$

### 8.1.3 Runge 有理逼近、Phragmén–Lindelöf 原理与全纯 Hardy 空间

上述全局构造刻画了整函数与亚纯函数的奇点谱；下面补充单复变中与逼近、无界域最大模和圆盘边界值密切相关的三项结构定理。

> [!IMPORTANT] 定理 8.10（Runge 有理逼近定理与 Phragmén–Lindelöf 原理）
> 1. **（Runge 定理）** 设 $K \subset \mathbb{C}$ 为紧集，$f$ 在含 $K$ 的某开邻域 $U$ 上全纯。在 Riemann 球面补集 $\widehat{\mathbb{C}} \setminus K$ 的每个连通分支中各任取一点组成集合 $E$，则存在仅在 $E$ 中有极点的有理函数列在 $K$ 上**一致收敛**于 $f$。特别地，若 $\mathbb{C} \setminus K$ 连通，则 $f$ 可在 $K$ 上被复多项式一致逼近。
> 2. **（Phragmén–Lindelöf 原理）** 设开扇形域 $S \coloneqq \{r e^{i\theta} \mid r > 0,\; |\theta| < \frac{\pi}{2\alpha}\}$（$\alpha > \frac{1}{2}$），$f \in C(\overline{S}) \cap \mathcal{O}(S)$ 满足边界界 $|f(z)| \le M$（$\forall z \in \partial S$）及亚临界增长条件：存在 $\beta < \alpha$ 与常数 $A, C > 0$ 使 $|f(z)| \le C \exp(A|z|^\beta)$（$\forall z \in S$）。则必有 $|f(z)| \le M$ 对一切 $z \in S$ 成立。

**证明.** **(1) 证明骨架**。在 $U \setminus K$ 内取围绕 $K$ 的有限折线闭链 $\Gamma$，由 Cauchy 积分公式 $f(z) = \frac{1}{2\pi i}\int_\Gamma \frac{f(\zeta)}{\zeta - z}\,\mathrm{d}\zeta$ 的 Riemann 和逼近，先得极点落于 $\Gamma \subset \mathbb{C} \setminus K$ 的有理函数一致逼近 $f$。继而运用**移极引理**：若 $a, b$ 属 $\widehat{\mathbb{C}} \setminus K$ 的同一连通分支，以有限点列 $a = p_0, p_1, \dots, p_m = b$ 连接使相邻距离 $|p_{j+1} - p_j| < \operatorname{dist}(p_{j+1}, K)$，将 $(z - p_j)^{-k}$ 逐次展开为关于 $(z - p_{j+1})^{-1}$ 的绝对一致收敛幂级数并截断（若 $b = \infty$，则取末前有限点满足 $|p_{m-1}| > \max_{z \in K}|z|$，再将 $(z - p_{m-1})^{-k}$ 展为关于 $z$ 的幂级数并截断为多项式），即可将全部极点推入 $E$ 中。

  **(2)** 选取中间指数 $\gamma \in (\beta, \alpha)$，对任意 $\varepsilon > 0$ 构造阻尼全纯函数 $g_\varepsilon(z) \coloneqq f(z)\exp(-\varepsilon z^\gamma)$（取实轴正分支）。在 $\overline{S}$ 上有 $\cos(\gamma\theta) \ge \cos(\frac{\gamma\pi}{2\alpha}) \eqqcolon c_0 > 0$，故在边界 $\partial S$ 上 $|g_\varepsilon(z)| \le M e^{-\varepsilon c_0 |z|^\gamma} \le M$，而在扇形内部 $|g_\varepsilon(z)| \le C \exp(A |z|^\beta - \varepsilon c_0 |z|^\gamma) \to 0$（$|z| \to \infty$，因 $\gamma > \beta$）。在有界截断扇形 $S \cap \{|z| < R\}$ 上施用最大模原理并令 $R \to \infty$，得 $|g_\varepsilon(z)| \le M$；最后令 $\varepsilon \to 0^+$ 即得 $|f(z)| \le M$（临界指数 $\beta = \alpha$ 处 $e^{z^\alpha}$ 说明增长界尖锐；同理在竖直带形域上给出第 6 章 Hadamard 三线引理的无界推广及 $\zeta(\sigma + it)$ 的垂直增长凸性界）。 $\blacksquare$

> [!NOTE] 定义 8.11（全纯 Hardy 空间 $H^p(\mathbb{D})$ 与内外分解）
> 对 $0 < p < \infty$，定义单位圆盘上的**全纯 Hardy 空间**（holomorphic Hardy space）为
>
> $$
> \begin{aligned}
> H^p(\mathbb{D}) &\coloneqq \bigl\{f \in \mathcal{O}(\mathbb{D}) \;\big|\; \|f\|_{H^p} < \infty\bigr\}, \\
>     \|f\|_{H^p} &\coloneqq \sup_{0 \le r < 1} \left(\frac{1}{2\pi}\int_{0}^{2\pi} \bigl|f(r e^{i\theta})\bigr|^p\,\mathrm{d}\theta\right)^{1/p},
> \end{aligned}
> $$
>
>   并记有界全纯函数空间 $H^\infty(\mathbb{D}) \coloneqq \{f \in \mathcal{O}(\mathbb{D}) \mid \|f\|_{H^\infty} = \sup_{\mathbb{D}} |f| < \infty\}$（特别地，$H^2(\mathbb{D})$ 与仅含非负频率的 $\ell^2(\mathbb{N}_0)$ 及 $L^2(S^1)$ 闭子空间等距同构）。

综合 Fatou 径向极限理论与 Jensen 公式（定理 8.8(1)），可得出 $H^p(\mathbb{D})$ 函数的精细边界结构：任意非零 $f \in H^p(\mathbb{D})$（$p > 0$）在圆周 $S^1$ 上几乎处处存在非切向边界极限 $f^*(e^{i\theta}) \coloneqq \lim_{r \to 1^-} f(r e^{i\theta}) \in L^p(S^1)$，满足 $\|f\|_{H^p} = \|f^*\|_{L^p(S^1)}$ 与 $\ln|f^*| \in L^1(S^1)$（因而非零 $H^p$ 函数不可能在正测度边界集上为零）；其全部零点 $\{a_k\}$ 必满足 **Blaschke 条件** $\sum_k (1 - |a_k|) < \infty$。更进一步，任意非零 $f \in H^p(\mathbb{D})$ 皆有唯一的**典范内外分解**（inner–outer factorization）$f = c\,B \cdot S \cdot F$（$|c| = 1$）：

- **Blaschke 乘积** $B(z) = z^m \prod_k \frac{|a_k|}{a_k}\frac{a_k - z}{1 - \overline{a_k} z}$ 吸收全部零点且边界模 $|B^*| = 1$ a.e.；
- **奇异内函数** $S(z) = \exp\bigl(-\int_{S^1} \frac{e^{i\theta}+z}{e^{i\theta}-z}\,\mathrm{d}\sigma(\theta)\bigr)$（$\sigma \ge 0$ 为奇异于 Lebesgue 测度的正测度）无零点且 $|S^*| = 1$ a.e.；
- **外函数** $F(z) = \exp\bigl(\frac{1}{2\pi}\int_0^{2\pi} \frac{e^{i\theta}+z}{e^{i\theta}-z}\ln|f^*(e^{i\theta})|\,\mathrm{d}\theta\bigr)$ 无零点且精确复原边界模长 $|F^*| = |f^*|$ a.e.。

这一内外结构与第 10 章实变 Hardy 空间 $H^1(\mathbb{R}^n)$ 及 Beurling 移位不变子空间定理紧密相连。

## 8.2 $\Gamma$ 函数、Riemann $\zeta$ 函数与素数定理

### 8.2.1 Euler $\Gamma$ 函数、余元公式与 Stirling 渐近

> [!IMPORTANT] 定理 8.12（Euler $\Gamma$ 函数的解析性质）
> 对 $\operatorname{Re} s > 0$，定义 **Euler $\Gamma$ 函数**为绝对收敛的广义积分
>
> $$
> \Gamma(s) \coloneqq \int_{0}^{\infty} t^{s-1} e^{-t}\,\mathrm{d} t.
> $$
>
>
> 1. **函数方程与亚纯延拓**：$\Gamma(s+1) = s\Gamma(s)$（特别 $\Gamma(n+1) = n!$），据此可逐带唯一亚纯延拓至全平面 $\mathbb{C}$，全部奇点为非正整数 $s = -n$（$n \in \mathbb{N}_0$）处的单极点，留数 $\operatorname{Res}(\Gamma, -n) = \frac{(-1)^n}{n!}$。
> 2. **Euler 余元（反射）公式与无零点性**：对一切 $s \in \mathbb{C} \setminus \mathbb{Z}$，
>
> $$
> \Gamma(s)\Gamma(1-s) = \frac{\pi}{\sin(\pi s)}.
> $$
>
>     特别地 $\Gamma(\tfrac{1}{2}) = \sqrt{\pi}$，$\Gamma(s)$ 处处非零，且 $1/\Gamma(s)$ 为 $1$ 阶整函数，满足 Weierstrass 分解 $\frac{1}{\Gamma(s)} = s e^{\gamma s}\prod_{n=1}^\infty \bigl(1+\frac{s}{n}\bigr)e^{-s/n}$（$\gamma$ 为 Euler–Mascheroni 常数）。
> 3. **Stirling 渐近公式**：对任意固定 $\delta \in (0, \pi)$，当 $|s| \to \infty$ 且 $|\arg s| \le \pi - \delta$ 时，
>
> $$
> \Gamma(s) = \sqrt{2\pi}\, s^{s - \frac{1}{2}} e^{-s} \bigl(1 + O(|s|^{-1})\bigr).
> $$

**证明.** (1) 对任意紧子集 $K \subset \{\operatorname{Re} s > 0\}$，由控制收敛与 Morera 定理立知 $\Gamma$ 在右半平面全纯；分部积分得 $\Gamma(s+1) = [-t^s e^{-t}]_0^\infty + s\int_0^\infty t^{s-1}e^{-t}\,\mathrm{d} t = s\Gamma(s)$。反复写为 $\Gamma(s) = \frac{\Gamma(s+n+1)}{s(s+1)\cdots(s+n)}$ 即延拓至 $\operatorname{Re} s > -n-1$，并在 $s = -n$ 处算出留数 $\frac{\Gamma(1)}{(-n)(-n+1)\cdots(-1)} = \frac{(-1)^n}{n!}$。

  (2) 对 $0 < \operatorname{Re} s < 1$，将 $\Gamma(s)\Gamma(1-s) = \int_0^\infty\int_0^\infty u^{s-1} v^{-s} e^{-(u+v)}\,\mathrm{d} u\,\mathrm{d} v$ 作变量代换 $x = u+v,\; y = u/v$（Jacobian $x/(1+y)^2$），积分立解耦为
  
$$
\begin{aligned}
\Gamma(s)\Gamma(1-s)
    &= \left(\int_0^\infty e^{-x}\,\mathrm{d} x\right) \int_0^\infty \frac{y^{s-1}}{1+y}\,\mathrm{d} y \\
    &= \int_0^\infty \frac{y^{s-1}}{1+y}\,\mathrm{d} y.
\end{aligned}
$$

  沿正实轴割缝的钥匙孔围道（内圆绕 $0$，外圆半径 $R\to\infty$）对 $y^{s-1}/(1+y)$ 用留数定理，内部仅有 $y = e^{i\pi}$ 处单极点，得 $(1 - e^{2\pi i s})\int_0^\infty \frac{y^{s-1}}{1+y}\,\mathrm{d} y = 2\pi i\, e^{i\pi(s-1)} = -2\pi i\, e^{i\pi s}$，整理即得 $\frac{\pi}{\sin(\pi s)}$。再由唯一性定理延拓至全平面 $\mathbb{C} \setminus \mathbb{Z}$。由公式右端恒非零即知 $\Gamma(s)$ 处处非零，从而 $1/\Gamma(s)$ 为整函数。

  (3) 实轴 $s = x \to +\infty$ 处令 $t = x + \sqrt{x}\,u$，则 $\Gamma(x+1) = x^{x+1/2} e^{-x} \int_{-\sqrt{x}}^\infty \bigl(1+\frac{u}{\sqrt{x}}\bigr)^x e^{-\sqrt{x}\,u}\,\mathrm{d} u \to x^{x+1/2} e^{-x} \int_{-\infty}^\infty e^{-u^2/2}\,\mathrm{d} u = \sqrt{2\pi}\,x^{x+1/2} e^{-x}$；一般复扇形域 $|\arg s| \le \pi - \delta$ 上的渐近可由围道变形的鞍点法（或结合 (2) 所得的 Hankel 围道表示 $\frac{1}{\Gamma(s)} = \frac{1}{2\pi i}\int_{\mathcal{H}} (-t)^{-s} e^{-t}\,\mathrm{d} t$）导出，而卷五·第 2 章将应用 $\Gamma$ 函数的这一 Hankel 围道表示开展奇点迁移渐近分析。 $\blacksquare$

### 8.2.2 Riemann $\zeta(s)$：Euler 乘积、解析延拓与函数方程

> [!IMPORTANT] 定理 8.13（Riemann $\zeta(s)$ 的 Euler 乘积、全局延拓与函数方程）
> 对 $\operatorname{Re} s > 1$，定义 **Riemann $\zeta$ 函数**为绝对局部一致收敛的 Dirichlet 级数 $\zeta(s) \coloneqq \sum_{n=1}^\infty n^{-s}$。则：
>
> 1. **Euler 乘积与右半平面无零点**：在 $\operatorname{Re} s > 1$ 上局部一致成立
>
> $$
> \zeta(s) = \prod_{p \text{ 素数}} \left(1 - p^{-s}\right)^{-1},
> $$
>
>     且 $\zeta(s) \neq 0$ 于一切 $\operatorname{Re} s > 1$。
> 2. **初等延拓至 $\operatorname{Re} s > 0$**：对 $\operatorname{Re} s > 0$（$s \neq 1$），有
>
> $$
> \zeta(s) = \frac{1}{s - 1} + 1 - s \int_{1}^{\infty} \frac{x - \lfloor x \rfloor}{x^{s+1}}\,\mathrm{d} x,
> $$
>
>     表明 $\zeta(s)$ 亚纯延拓至 $\operatorname{Re} s > 0$，在 $s=1$ 有单极点且留数为 $1$。
> 3. **全局亚纯延拓与 Riemann 函数方程**：定义完备函数 $\xi(s) \coloneqq \pi^{-s/2}\Gamma(s/2)\zeta(s)$ 与 Jacobi 尾项 $\psi(t) \coloneqq \sum_{n=1}^\infty e^{-\pi n^2 t}$（$t > 0$）。则对一切 $s \in \mathbb{C} \setminus \{0, 1\}$ 恒有积分表示
>
> $$
> \xi(s) = \frac{1}{s(s-1)} + \int_{1}^{\infty} \psi(t)\bigl(t^{s/2} + t^{(1-s)/2}\bigr)\frac{\mathrm{d} t}{t},
> $$
>
>     由此 $\zeta(s)$ 亚纯延拓至全平面 $\mathbb{C}$（唯一极点为 $s=1$ 处单极点），并满足对称**函数方程**：
>
> $$
> \begin{gathered}
> \xi(s) = \xi(1 - s) \;\Longleftrightarrow \\
>       \zeta(s) = 2^s \pi^{s-1} \sin\!\left(\frac{\pi s}{2}\right)\Gamma(1 - s)\zeta(1 - s).
> \end{gathered}
> $$
>
>     因此 $\zeta(s)$ 在负偶数 $-2, -4, -6, \dots$ 处有**平凡零点**，其余全部**非平凡零点**皆落入**临界带** $0 \le \operatorname{Re} s \le 1$ 且关于临界线 $\operatorname{Re} s = \frac{1}{2}$ 与实轴双重对称。

**证明.** (1) 由算术基本定理（唯一素因子分解），将每个几何级数 $(1 - p^{-s})^{-1} = \sum_{k=0}^\infty p^{-ks}$ 在 $p \le N$ 上有限相乘，恰包含所有质因子 $\le N$ 的整数 $n^{-s}$（特别包含全部 $1 \le n \le N$）。故对 $\operatorname{Re} s \ge \sigma > 1$ 有
  
$$
\left|\zeta(s) - \prod_{p \le N} (1 - p^{-s})^{-1}\right|
    \le \sum_{n > N} n^{-\sigma} \xrightarrow{N \to \infty} 0.
$$

  各部分乘积处处非零且极限 $\zeta \not\equiv 0$，由 Hurwitz 推论（定理 7.12(3)）立得 $\zeta(s) \neq 0$ 于 $\operatorname{Re} s > 1$。

  (2) 对 $\operatorname{Re} s > 2$ 做 Abel 分部求和：
  
$$
\begin{aligned}
\zeta(s) &= \sum_{n=1}^\infty \frac{n - (n-1)}{n^s}
    = \sum_{n=1}^\infty n\left(\frac{1}{n^s} - \frac{1}{(n+1)^s}\right) \\
    &= s\sum_{n=1}^\infty \int_n^{n+1} \frac{\lfloor x \rfloor}{x^{s+1}}\,\mathrm{d} x
    = s\int_1^\infty \frac{x - (x - \lfloor x \rfloor)}{x^{s+1}}\,\mathrm{d} x,
\end{aligned}
$$

  代入 $s\int_1^\infty x^{-s}\,\mathrm{d} x = \frac{s}{s-1} = 1 + \frac{1}{s-1}$ 即得目标恒等式。由于 $0 \le x - \lfloor x \rfloor < 1$，当 $\operatorname{Re} s \ge \sigma > 0$ 时 $\int_1^\infty |x - \lfloor x \rfloor| x^{-\sigma-1}\,\mathrm{d} x \le 1/\sigma < \infty$，故由 Morera 与控制收敛知右端积分在 $\operatorname{Re} s > 0$ 全纯。

  (3) **基于 Jacobi $\theta$ 函数的完整推导**：取 $\operatorname{Re} s > 1$，在 $\Gamma(s/2) = \int_0^\infty u^{s/2-1}e^{-u}\,\mathrm{d} u$ 中令 $u = \pi n^2 t$（$n \ge 1$），得 $\pi^{-s/2}\Gamma(s/2) n^{-s} = \int_0^\infty t^{s/2-1} e^{-\pi n^2 t}\,\mathrm{d} t$。对 $n \ge 1$ 求和并由 Fubini–Tonelli 换序（第 4 章）得
  
$$
\begin{aligned}
\xi(s) &= \pi^{-s/2}\Gamma\!\left(\frac{s}{2}\right)\zeta(s)
    = \int_{0}^{\infty} \psi(t)\, t^{s/2} \frac{\mathrm{d} t}{t} \\
    &= \int_{0}^{1} \psi(t)\, t^{s/2} \frac{\mathrm{d} t}{t} + \int_{1}^{\infty} \psi(t)\, t^{s/2} \frac{\mathrm{d} t}{t}.
\end{aligned}
$$

  记 Jacobi $\theta$ 函数 $\theta(t) \coloneqq \sum_{n=-\infty}^\infty e^{-\pi n^2 t} = 1 + 2\psi(t)$（$t > 0$）。由高斯核的自对偶 Fourier 变换与 Poisson 求和公式（第 9 章严格证明），$\theta(t)$ 满足精确模变换方程
  
$$
\begin{gathered}
\theta\!\left(\frac{1}{t}\right) = \sqrt{t}\,\theta(t) \\
    \implies\;
    \psi\!\left(\frac{1}{t}\right) = \sqrt{t}\,\psi(t) + \frac{\sqrt{t} - 1}{2}.
\end{gathered}
$$

  在 $\int_0^1 \psi(t) t^{s/2-1}\,\mathrm{d} t$ 中作反演代换 $t \mapsto 1/t$：
  
$$
\begin{aligned}
\int_{0}^{1} \psi(t)\, t^{s/2}\frac{\mathrm{d} t}{t}
    &= \int_{1}^{\infty} \psi\!\left(\frac{1}{t}\right) t^{-s/2}\frac{\mathrm{d} t}{t} \\
    &= \int_{1}^{\infty} \psi(t)\, t^{(1-s)/2}\frac{\mathrm{d} t}{t}
      + \frac{1}{2}\int_{1}^{\infty} \bigl(t^{(1-s)/2} - t^{-s/2}\bigr)\frac{\mathrm{d} t}{t}.
\end{aligned}
$$

  由于 $\operatorname{Re} s > 1$，后一初等积分直接算出 $\frac{1}{2}\bigl(\frac{2}{s-1} - \frac{2}{s}\bigr) = \frac{1}{s(s-1)}$。合并两段即得 $\xi(s)$ 的全局表示。因 $t \ge 1$ 时 $\psi(t) \le \sum_{n=1}^\infty e^{-\pi n t} = O(e^{-\pi t})$ 呈超指数衰减，积分项对**任意** $s \in \mathbb{C}$ 定义整函数，且在 $s \leftrightarrow 1 - s$ 替换下显式不变，故 $\xi(s) = \xi(1-s)$。最后借 $\Gamma(s/2)$ 的极点与 Legendre 倍元公式即等价改写为 $\zeta(s)$ 的显式函数方程，并读出负偶数平凡零点（抵消 $\Gamma(s/2)$ 之极点）。 $\blacksquare$

### 8.2.3 边界线无零点、Newman 陶伯定理与素数定理（PNT）

> [!IMPORTANT] 定理 8.14（临界带右边界无零点）
> 对任意实数 $t \in \mathbb{R}$，均有 $\zeta(1 + it) \neq 0$。

**证明.** $t = 0$ 时 $s=1$ 为极点显然非零。先在单连通右半平面 $\operatorname{Re} s > 1$ 取 $\ln\zeta(s)$ 的实分支（$\sigma > 1$ 时取实值）。由 Euler 乘积与 $-\ln(1 - w) = \sum_{k=1}^\infty w^k/k$ 得绝对收敛级数
  
$$
\begin{gathered}
\ln\zeta(s) = \sum_{p} \sum_{k=1}^{\infty} \frac{1}{k\, p^{ks}}
    = \sum_{n=1}^{\infty} \frac{c_n}{n^s}, \\
    c_n \coloneqq \begin{cases} 1/k, & n = p^k, \\ 0, & \text{其余}. \end{cases}
\end{gathered}
$$

  取实部得 $\ln|\zeta(\sigma + it)| = \sum_{n=1}^\infty \frac{c_n}{n^\sigma}\cos(t\ln n)$（$\sigma > 1$）。现利用非负三角恒等式
  
$$
3 + 4\cos\theta + \cos(2\theta) = 2(1 + \cos\theta)^2 \ge 0 \qquad (\forall \theta \in \mathbb{R}),
$$

  结合 $c_n \ge 0$ 立得对一切 $\sigma > 1$ 与 $t \in \mathbb{R}$ 皆有
  
$$
\begin{aligned}
&\ln\bigl|\zeta^3(\sigma)\,\zeta^4(\sigma + it)\,\zeta(\sigma + 2it)\bigr| \\
    &\quad = \sum_{n=1}^{\infty} \frac{c_n}{n^\sigma}\bigl[3 + 4\cos(t\ln n) + \cos(2t\ln n)\bigr] \ge 0,
\end{aligned}
$$

  即 $|\zeta^3(\sigma)\,\zeta^4(\sigma + it)\,\zeta(\sigma + 2it)| \ge 1$。反证：若存在 $t_0 \neq 0$ 使 $\zeta(1 + i t_0) = 0$，考察亚纯函数 $F(s) \coloneqq \zeta^3(s)\zeta^4(s + it_0)\zeta(s + 2it_0)$。在 $s = 1$ 处，$\zeta^3(s)$ 有 $3$ 阶极点，$\zeta^4(s + it_0)$ 至少有 $4$ 阶零点，而 $\zeta(s + 2it_0)$ 全纯（唯一极点不在 $1 + 2it_0$）。因此 $F(s)$ 在 $s = 1$ 处为可去奇点且 $F(1) = 0$，导致 $\lim_{\sigma \to 1^+} |F(\sigma)| = 0$，与 $|F(\sigma)| \ge 1$ 矛盾。 $\blacksquare$

> [!IMPORTANT] 定理 8.15（Newman 复解析陶伯定理与素数定理（PNT））
> 1. **Newman 陶伯定理**：设 $f : [0, \infty) \to \mathbb{C}$ 有界（$\|f\|_\infty < \infty$）且在任意有限区间分段连续。若其 Laplace 变换 $g(z) \coloneqq \int_0^\infty f(t) e^{-zt}\,\mathrm{d} t$（$\operatorname{Re} z > 0$）可全纯延拓至包含闭右半平面 $\{\operatorname{Re} z \ge 0\}$ 的某个开邻域 $\Omega$，则广义积分 $\int_0^\infty f(t)\,\mathrm{d} t$ 收敛且恰等于 $g(0)$。
> 2. **素数定理**（Prime Number Theorem）：记素数计数函数 $\pi(x) \coloneqq \#\{p \le x \mid p \text{ 素数}\}$ 与对数积分 $\operatorname{Li}(x) \coloneqq \int_2^x \frac{\mathrm{d} t}{\ln t}$，则当 $x \to \infty$ 时
>
> $$
> \pi(x) \sim \operatorname{Li}(x) \sim \frac{x}{\ln x}
>       \qquad \left(\text{即 } \lim_{x \to \infty} \frac{\pi(x)}{x / \ln x} = 1\right).
> $$

**证明.** **(1) Newman 定理的围道证明**：对每个 $T > 0$，定义截断整函数 $g_T(z) \coloneqq \int_0^T f(t) e^{-zt}\,\mathrm{d} t$，目标即证 $\lim_{T\to\infty} g_T(0) = g(0)$。直接积分得两项基本尾估计：
  
$$
\begin{gathered}
|g(z) - g_T(z)| \le \|f\|_\infty \frac{e^{-T\operatorname{Re} z}}{\operatorname{Re} z}\quad (\operatorname{Re} z > 0), \\
    |g_T(z)| \le \|f\|_\infty \frac{e^{-T\operatorname{Re} z}}{|\operatorname{Re} z|}\quad (\operatorname{Re} z < 0).
\end{gathered}
$$

  任固定大半径 $R > 0$。因虚轴闭线段 $[-iR, iR] \subset \Omega$ 紧致，存在 $\delta_R \in (0, R)$ 使被直线 $\operatorname{Re} z = -\delta_R$ 截出的“左平切圆盘”围道 $C_R \coloneqq \{|z| = R,\, \operatorname{Re} z \ge -\delta_R\} \cup \{\operatorname{Re} z = -\delta_R,\, |z| \le R\}$ 及其内部全落入 $\Omega$。现在对 $g_T(z) - g(z)$ 在 $C_R$ 上乘以辅助权因子 $e^{zT}(1 + z^2/R^2)$（在原点取值为 $1$），由 Cauchy 积分公式得
  
$$
\begin{gathered}
g_T(0) - g(0) \\
    = \frac{1}{2\pi i}\oint_{C_R} \bigl(g_T(z) - g(z)\bigr)\, e^{zT}\!\left(1 + \frac{z^2}{R^2}\right)\frac{\mathrm{d} z}{z}.
\end{gathered}
$$

  该权因子的关键性质在于圆周 $|z| = R$ 上的恒等式：
  
$$
\begin{aligned}
\left|\frac{1}{z}\!\left(1 + \frac{z^2}{R^2}\right)\right|
    &= \frac{1}{R^2}\left|\frac{R^2}{z} + z\right| \\
    &= \frac{|\bar{z} + z|}{R^2} = \frac{2|\operatorname{Re} z|}{R^2},
\end{aligned}
$$

  分母 $|\operatorname{Re} z|$ 与分子的 $|\operatorname{Re} z|$ 正好相消。将 $C_R$ 拆为右半圆 $C_R^+ = C_R \cap \{\operatorname{Re} z \ge 0\}$ 与左弧 $C_R^- = C_R \cap \{\operatorname{Re} z \le 0\}$：
  
- *右半圆 $C_R^+$*：结合 $|e^{zT}| = e^{T\operatorname{Re} z}$ 与第一尾估计，积分模长至多为 $\frac{1}{2\pi}\cdot \frac{\|f\|_\infty}{\operatorname{Re} z}\cdot \frac{2\operatorname{Re} z}{R^2}\cdot \pi R = \frac{\|f\|_\infty}{R}$。
- *左弧 $C_R^-$ 上的 $g_T$ 项*：因 $g_T$ 整函数，由 Cauchy 定理可将 $C_R^-$ 向左同伦变形至完整左半圆 $\{|z|=R,\, \operatorname{Re} z \le 0\}$。复用第二尾估计与同一恒等式，其贡献同样至多为 $\frac{\|f\|_\infty}{R}$。
- *左弧 $C_R^-$ 上的 $g$ 项*：在 $C_R^-$ 上除两个端点 $\pm iR$ 外处处有 $\operatorname{Re} z < 0$，故被积函数被常数 $M_R$ 一致控制且逐点随 $T \to \infty$ 指数衰减至 $0$，由控制收敛定理（第 4 章）其积分趋于 $0$。

  三项汇总得 $\limsup_{T\to\infty}|g_T(0) - g(0)| \le \frac{2\|f\|_\infty}{R}$。令 $R \to \infty$ 即证 $\lim_{T\to\infty} g_T(0) = g(0)$。

  **(2) 素数定理的完整推演骨架**：定义 Chebyshev 函数 $\vartheta(x) \coloneqq \sum_{p \le x}\ln p$ 与素数 Dirichlet 级数 $\Phi(s) \coloneqq \sum_p \frac{\ln p}{p^s}$。
  *第一步（Chebyshev 线性上界）*：对任意正整数 $n$，所有满足 $n < p \le 2n$ 的素数必整除二项式系数 $\binom{2n}{n} = \frac{(2n)!}{(n!)^2}$，故 $\exp[\vartheta(2n)-\vartheta(n)] = \prod_{n<p\le 2n} p \le \binom{2n}{n} < 2^{2n}$，取对数得 $\vartheta(2n) - \vartheta(n) \le 2n\ln 2$，二进伸缩求和立得 $\vartheta(x) \le (4\ln 2) x < 3x$。
  *第二步（$\Phi(s)$ 的延拓与 Laplace 表示）*：对 $\ln\zeta(s) = -\sum_p \ln(1 - p^{-s})$ 逐项求导得
  
$$
-\frac{\zeta'(s)}{\zeta(s)} = \sum_{p} \frac{\ln p}{p^s - 1}
    = \Phi(s) + \sum_{p} \frac{\ln p}{p^s(p^s - 1)}.
$$

  右末项在 $\operatorname{Re} s > \frac{1}{2}$ 绝对一致收敛从而全纯；而由定理 8.13(2) 与定理 8.14，$-\frac{\zeta'(s)}{\zeta(s)} - \frac{1}{s-1}$ 在 $\operatorname{Re} s \ge 1$ 上无极点，故 $\Phi(s) - \frac{1}{s-1}$ 解析延拓至包含 $\operatorname{Re} s \ge 1$ 的开邻域。另一方面，同定理 8.13(2) 分部求和与换元 $x = e^t$ 给出 $\frac{\Phi(s)}{s} = \int_0^\infty \vartheta(e^t)e^{-st}\,\mathrm{d} t$（$\operatorname{Re} s > 1$）。
  *第三步（调用 Newman 定理得 $\vartheta(x) \sim x$）*：令 $f(t) \coloneqq \vartheta(e^t)e^{-t} - 1$，由第一步 $|f(t)| \le 4$ 有界，其 Laplace 变换
  
$$
g(z) = \frac{\Phi(z+1)}{z+1} - \frac{1}{z}
$$

  解析延拓至 $\operatorname{Re} z \ge 0$ 的开邻域。由 (1) 立得 $\int_0^\infty (\vartheta(e^t)e^{-t}-1)\,\mathrm{d} t = \int_1^\infty \frac{\vartheta(x) - x}{x^2}\,\mathrm{d} x$ 收敛。据此反证 $\vartheta(x) \sim x$：若存在 $\alpha > 1$ 与任意大 $x$ 使 $\vartheta(x) > \alpha x$，由 $\vartheta$ 递增知
  
$$
\begin{aligned}
\int_{x}^{\alpha x} \frac{\vartheta(t) - t}{t^2}\,\mathrm{d} t
    &\ge \int_{x}^{\alpha x} \frac{\alpha x - t}{t^2}\,\mathrm{d} t \\
    &= \alpha - 1 - \ln\alpha > 0,
\end{aligned}
$$

  与积分收敛的 Cauchy 尾趋零矛盾。同理若存在 $\beta \in (0,1)$ 与任意大 $x$ 使 $\vartheta(x) < \beta x$，在 $[\beta x, x]$ 上积分 $\le 1 - \beta + \ln\beta < 0$ 亦矛盾，故 $\lim_{x\to\infty} \vartheta(x)/x = 1$。
  *第四步（抵达 PNT）*：上界由 $\vartheta(x) \le \pi(x)\ln x$ 直接得 $\liminf \frac{\pi(x)\ln x}{x} \ge 1$；下界对任意 $\varepsilon \in (0,1)$ 截断 $\vartheta(x) \ge \sum_{x^{1-\varepsilon} < p \le x}\ln p \ge (1-\varepsilon)(\pi(x) - x^{1-\varepsilon})\ln x$，除以 $x$ 取上极限得 $(1-\varepsilon)\limsup \frac{\pi(x)\ln x}{x} \le 1$，令 $\varepsilon \to 0^+$ 即证 $\pi(x) \sim x/\ln x$；最后 L'H\^opital 法则立验 $\operatorname{Li}(x) \sim x/\ln x$。 $\blacksquare$

Newman 定理简洁地给出了 $\pi(x) \sim x/\ln x$，但未给出误差阶。若将定理 8.14 的三角不等式与 Hadamard 分解结合，便可把无零点线向临界带内部推进一段对数宽度的区域，并借助围道积分直接建立素数分布与 $\zeta$ 零点谱之间的精确桥梁：

> [!IMPORTANT] 定理 8.16（de la Vallée Poussin 无零点区域与 von Mangoldt 显式公式）
> 定义 von Mangoldt 函数 $\Lambda(n) \coloneqq \ln p$（若 $n = p^k$ 为素数幂，否则取 $0$）及第二 Chebyshev 函数 $\psi(x) \coloneqq \sum_{n \le x} \Lambda(n)$，在跳跃点处取左右极限均值 $\psi_0(x) \coloneqq \frac{1}{2}(\psi(x^+) + \psi(x^-))$。
>
> 1. **（de la Vallée Poussin 无零点区域）** 存在绝对常数 $c > 0$，使得 $\zeta(\sigma + it) \neq 0$ 在如下经典无零点区域内处处成立：
>
> $$
> \sigma \ge 1 - \frac{c}{\ln(|t| + 2)}.
> $$
>
>     由此推出带定量误差项的素数定理（存在常数 $c' > 0$）：
>
> $$
> \pi(x) = \operatorname{Li}(x) + O\!\left(x \exp\!\left(-c'\sqrt{\ln x}\right)\right).
> $$
> 2. **（von Mangoldt 显式公式）** 对一切实数 $x > 1$，精确成立
>
> $$
> \psi_0(x) = x - \sum_{\rho} \frac{x^\rho}{\rho} - \ln(2\pi) - \frac{1}{2}\ln\bigl(1 - x^{-2}\bigr),
> $$
>
>     其中求和按对称截断 $\lim_{T\to\infty}\sum_{|\operatorname{Im}\rho| \le T}$ 遍历 $\zeta(s)$ 的全体非平凡零点 $\rho$（计重数），末项 $-\frac{1}{2}\ln(1-x^{-2}) = \sum_{m=1}^\infty \frac{x^{-2m}}{2m}$ 来自负偶数平凡零点 $s = -2m$，常数项 $-\ln(2\pi) = -\frac{\zeta'(0)}{\zeta(0)}$ 来自原点。

**核心推导机制.** **(1)** 完备整函数 $s(s-1)\xi(s)$ 具有增长阶 $1$，由 Hadamard 分解（定理 8.9(1)）取对数导数得 $-\frac{\zeta'}{\zeta}(s) = \frac{1}{s-1} - \sum_\rho \frac{1}{s-\rho} + O(\ln(|t|+2))$（在 $\sigma \in (1, 2]$、$|t| \ge 2$ 上），其中每项满足 $\operatorname{Re}\frac{1}{s - \rho} > 0$。若存在非平凡零点 $\rho_0 = \beta + it$（$|t| \ge 2$），则仅保留 $\rho_0$ 的贡献得 $-\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + it) \le C\ln(|t|+2) - \frac{1}{\sigma - \beta}$，而 $-\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + 2it) \le C\ln(|t|+2)$ 且 $-\frac{\zeta'}{\zeta}(\sigma) \le \frac{1}{\sigma - 1} + C$。将其代入源于 $3 + 4\cos\theta + \cos 2\theta \ge 0$ 的对数导数不等式
  
$$
-3\frac{\zeta'}{\zeta}(\sigma) - 4\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + it)
    - \operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + 2it) \ge 0,
$$

  立得 $\frac{4}{\sigma - \beta} \le \frac{3}{\sigma - 1} + 8C\ln(|t|+2)$。取 $\sigma = 1 + \frac{\delta}{\ln(|t|+2)}$（$\delta$ 充分小使 $8C\delta < \frac{1}{2}$），解出 $1 - \beta \ge \frac{c}{\ln(|t|+2)}$（对 $|t| < 2$ 由紧集与定理 8.14 补全）。

  **(2)** 在 $\operatorname{Re} s > 1$ 上有 Dirichlet 级数 $-\frac{\zeta'(s)}{\zeta(s)} = \sum_{n=1}^\infty \Lambda(n) n^{-s}$。利用 Mellin–Perron 截断反演公式 $\frac{1}{2\pi i}\int_{c-i\infty}^{c+i\infty} y^s\,\frac{\mathrm{d} s}{s} = \mathbf{1}_{\{y > 1\}} + \frac{1}{2}\mathbf{1}_{\{y = 1\}}$（$c > 0$），逐项积分得
  
$$
\psi_0(x) = \frac{1}{2\pi i}\int_{c - i\infty}^{c + i\infty}
      \left(-\frac{\zeta'(s)}{\zeta(s)}\right)\frac{x^s}{s}\,\mathrm{d} s \qquad (c > 1).
$$

  将竖直围道逐次向左平移至 $\operatorname{Re} s \to -\infty$（在零点间避开奇点的水平线上控制积分衰减），留数定理依次拾取 $s = 1$（留数 $x$）、全体非平凡零点 $s = \rho$（留数 $-x^\rho/\rho$）、$s = 0$（留数 $-\zeta'(0)/\zeta(0) = -\ln(2\pi)$）以及平凡零点 $s = -2m$（留数 $x^{-2m}/(2m)$），汇总即得 von Mangoldt 显式公式。将 (1) 的无零点区域代入截断显式公式并平衡截断高度 $T = \exp(\sqrt{\ln x})$，即得定量素数定理误差项。 $\blacksquare$

> **注 8.17（Dirichlet $L$-函数、Riemann 猜想与跨卷接口）**：
  
1. **Dirichlet $L$-函数与等差数列素数**：给定模 $q$ 的乘法特征 $\chi : (\mathbb{Z}/q\mathbb{Z})^\times \to S^1$（扩充到 $\mathbb{Z}$ 时对 $\gcd(n,q)>1$ 取 $0$），定义 $L(s, \chi) \coloneqq \sum_{n=1}^\infty \chi(n) n^{-s} = \prod_p (1 - \chi(p) p^{-s})^{-1}$。对非主特征 $\chi \neq \chi_0$，$L(s, \chi)$ 延拓为 $\operatorname{Re} s > 0$ 的全纯函数，关键非零性 $L(1, \chi) \neq 0$ 导出任意互素等差数列 $\{qk + a\}$（$\gcd(a,q)=1$）含无穷多素数（Dirichlet 定理）；进一步由 $L(1 + it, \chi) \neq 0$（$t \in \mathbb{R}$，类比定理 8.14）可得其渐近密度 $\frac{1}{\varphi(q)}\frac{x}{\ln x}$。
2. **Riemann 猜想（RH）与误差阶**：若 $\zeta(s)$ 在半平面 $\operatorname{Re} s > \sigma$（$\frac{1}{2} \le \sigma < 1$）无零点，则素数计数误差满足 $|\pi(x) - \operatorname{Li}(x)| \le C_\sigma x^\sigma \ln x$。著名的 **Riemann 猜想**断言全部非平凡零点皆位于临界线 $\operatorname{Re} s = \frac{1}{2}$ 上，精确等价于最优波动界 $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\ln x)$。
3. **跨卷直连**：本节的 $\zeta(s)$、$L$-函数与解析延拓范式直连**卷三·第 11 章**（数域上的 Dedekind $\zeta_K(s)$ 与局部域类域论）及**卷三·第 18 章**（模形式 $L$-函数、$\ell$-进 Galois 表示与 Langlands 纲领）。

## 8.3 复环面椭圆函数、黎曼面单值化与多复变初探

### 8.3.1 复环面 $\mathbb{C}/\Lambda$、Weierstrass $\wp$ 函数与黎曼面单值化

单周期亚纯函数（如 $e^{2\pi i z}$ 与 $\cot(\pi z)$）自然生活在圆柱面 $\mathbb{C}/\mathbb{Z}$ 上；若同时施加两个 $\mathbb{R}$-线性无关的周期，则进入紧复环面 $\mathbb{C}/\Lambda$ 的双周期世界。

> [!NOTE] 定义 8.18（格、复环面与椭圆函数）
> 设 $\omega_1, \omega_2 \in \mathbb{C}\setminus\{0\}$ 满足 $\tau \coloneqq \omega_2/\omega_1 \notin \mathbb{R}$（不妨设 $\operatorname{Im}\tau > 0$），称离散加法子群 $\Lambda \coloneqq \mathbb{Z}\omega_1 \oplus \mathbb{Z}\omega_2$ 为 $\mathbb{C}$ 中的**格**（lattice），商空间 $\mathbb{C}/\Lambda$ 配备商复结构后构成紧致一维复流形（**复环面**）。定义在 $\mathbb{C}$ 上且满足 $f(z + \omega) = f(z)$（$\forall \omega \in \Lambda$）的亚纯函数称为关于 $\Lambda$ 的**椭圆函数**（elliptic function）。

记基本平行四边形 $\Pi_a = \{a + t_1\omega_1 + t_2\omega_2 \mid 0 \le t_1, t_2 < 1\}$。由于闭包 $\overline{\Pi_a}$ 紧致，任何**全纯**椭圆函数在 $\mathbb{C}$ 上有界，由 Liouville 定理必为**常数**。进一步，取边界 $\partial\Pi_a$ 不经极点，对边平移积分因双周期性两两反向抵消，故 $\oint_{\partial\Pi_a} f(z)\,\mathrm{d} z = 0$，由留数定理得椭圆函数在一个基本域内**留数之和恒为零**——这立即排除了“仅含一个单极点”的非常数椭圆函数。因此最简非平凡椭圆函数在基本域内极点总阶数至少为 $2$。Weierstrass 恰以 $2$ 阶极点构造出整个椭圆函数域的生成元。

> [!IMPORTANT] 定理 8.19（Weierstrass $\wp$ 函数与三次代数微分方程）
> 对格 $\Lambda \subset \mathbb{C}$，定义 **Weierstrass $\wp$ 函数**
>
> $$
> \wp(z) \coloneqq \frac{1}{z^2} + \sum_{\omega \in \Lambda\setminus\{0\}} \left(\frac{1}{(z - \omega)^2} - \frac{1}{\omega^2}\right).
> $$
>
>
> 1. 级数在 $\mathbb{C} \setminus \Lambda$ 的每个紧子集上绝对一致收敛，定义偶双周期亚纯函数，在每个格点 $\omega \in \Lambda$ 处恰有 $2$ 阶极点；其导数 $\wp'(z) = -2\sum_{\omega\in\Lambda} (z-\omega)^{-3}$ 为奇椭圆函数，在三个半周期 $\frac{\omega_1}{2}, \frac{\omega_2}{2}, \frac{\omega_1+\omega_2}{2}$ 处恰有单零点。
> 2. 定义 **Eisenstein 级数** $G_{2k}(\Lambda) \coloneqq \sum_{\omega \in \Lambda\setminus\{0\}} \omega^{-2k}$（$k \ge 2$）与模不变量 $g_2 \coloneqq 60 G_4(\Lambda),\; g_3 \coloneqq 140 G_6(\Lambda)$。则 $\wp(z)$ 全局满足三次非线性代数微分方程：
>
> $$
> \bigl(\wp'(z)\bigr)^2 = 4\wp(z)^3 - g_2 \wp(z) - g_3.
> $$

**证明.** (1) 当 $|z| \le R$ 且 $|\omega| \ge 2R$ 时，
  
$$
\left|\frac{1}{(z-\omega)^2} - \frac{1}{\omega^2}\right|
    = \frac{|z(2\omega - z)|}{|\omega|^2 |z - \omega|^2}
    \le \frac{10 R}{|\omega|^3}.
$$

  而二维格点环带求和 $\sum_{\omega\neq 0} |\omega|^{-s}$ 当且仅当 $s > 2$ 时绝对收敛（因半径 $n \le |\omega| < n+1$ 内有 $O(n)$ 个格点，故 $\sum n \cdot n^{-s} < \infty \Leftrightarrow s > 2$），因此 $\wp$ 局部绝对一致收敛，且由 $-\Lambda = \Lambda$ 显然偶函数 $\wp(-z) = \wp(z)$。逐项求导得 $\wp'(z) = -2\sum_{\omega\in\Lambda} (z-\omega)^{-3}$，因格平移仅重排绝对收敛级数，故 $\wp'(z + \omega_j) = \wp'(z)$ 双周期。积分得 $\wp(z + \omega_j) - \wp(z) = c_j$ 为常数；代入 $z = -\omega_j/2$ 并用偶性得 $c_j = \wp(\omega_j/2) - \wp(-\omega_j/2) = 0$，故 $\wp$ 自身亦双周期。同时在半周期 $z_h = \omega_h/2$ 处由奇性与周期性有 $\wp'(z_h) = -\wp'(-z_h) = -\wp'(z_h) = 0$。

  (2) 在原点去心邻域内，对每个 $\omega \neq 0$ 展开 $\frac{1}{(z-\omega)^2} - \frac{1}{\omega^2} = \sum_{m=1}^\infty (m+1)\frac{z^m}{\omega^{m+2}}$。对所有 $\omega \neq 0$ 求和时奇数次项因 $-\Lambda = \Lambda$ 严格抵消，立得原点 Laurent 展开：
  
$$
\begin{aligned}
\wp(z) &= z^{-2} + 3 G_4 z^2 + 5 G_6 z^4 + O(z^6), \\
    \wp'(z) &= -2 z^{-3} + 6 G_4 z + 20 G_6 z^3 + O(z^5).
\end{aligned}
$$

  分别计算平方与立方（只保留到 $O(z^2)$）：
  
$$
\begin{aligned}
\wp'(z)^2 &= 4 z^{-6} - 24 G_4 z^{-2} - 80 G_6 + O(z^2), \\
    4\wp(z)^3 &= 4 z^{-6} + 36 G_4 z^{-2} + 60 G_6 + O(z^2), \\
    60 G_4 \wp(z) &= 60 G_4 z^{-2} + O(z^2).
\end{aligned}
$$

  于是构造差函数 $F(z) \coloneqq \wp'(z)^2 - 4\wp(z)^3 + g_2 \wp(z) + g_3$（$g_2 = 60 G_4,\; g_3 = 140 G_6$），其 $z^{-6}, z^{-2}, z^0$ 项**全部精确抵消**，即 $F(z) = O(z^2)$ 在原点可去且 $F(0) = 0$。因 $F$ 仍是关于 $\Lambda$ 的椭圆函数且在基本域内无极点，由 Liouville 定理 $F$ 必为常数，结合 $F(0)=0$ 立得 $F(z) \equiv 0$。 $\blacksquare$

由此可见，映射 $z \mapsto [\wp(z) : \wp'(z) : 1]$（并将 $0 \bmod \Lambda$ 映至无穷远点 $[0:1:0]$）将复环面 $\mathbb{C}/\Lambda$ 双全纯同构为射影平面 $\mathbb{CP}^2$ 中的光滑**三次椭圆曲线** $y^2 = 4x^3 - g_2 x - g_3$，其上复加法群结构化为著名的割线–切线代数群律（**显式直连卷三·第 18 章**椭圆曲线 Mordell–Weil 定理与上半平面模形式）。

> [!IMPORTANT] 定理 8.20（黎曼面单值化定理概览（Koebe–Poincaré））
> 将第 7 章 Riemann 映射定理推广至任意一维复流形（**黎曼面**）：每一个**单连通**黎曼面必双全纯等价于以下三大标准几何模型之一：
>
> $$
>
> | **几何类型** | **单连通模型** | **常高斯曲率** | **紧黎曼面商模型（亏格 $g$）** |
| --- | --- | --- | --- |
| 椭圆型 | Riemann 球面 $\mathbb{CP}^1$ | $K = +1$ | $g = 0$（球面自身） |
| 抛物型 | 复平面 $\mathbb{C}$ | $K = 0$ | $g = 1$（复环面 $\mathbb{C}/\Lambda$） |
| 双曲型 | 上半平面 $\mathbb{H} \cong \mathbb{D}$ | $K = -1$ | $g \ge 2$（Fuchsian 商 $\mathbb{H}/\Gamma$） |
>
> $$
>
>   从而一切连通黎曼面皆可表示为这三大万有覆叠空间模去离散自由全纯自同构群的商（衔接卷四·第 9、13 章万有覆叠与双曲曲面几何）。

### 8.3.2 多复变函数（SCV）初探：Hartogs 现象、伪凸性与 $\overline{\partial}$-问题

当自变量从单复变 $z \in \mathbb{C}$ 迈向高维复欧氏空间 $z = (z_1, \dots, z_n) \in \mathbb{C}^n$（$n \ge 2$），多复变分析呈现出与一维截然不同的刚性与几何特征。

> [!NOTE] 定义 8.21（多圆盘、特征边界与多复变全纯函数）
> 对中心 $a \in \mathbb{C}^n$ 与多半径 $\rho = (\rho_1, \dots, \rho_n) \in \mathbb{R}_{>0}^n$，定义**多圆盘**（polydisc） $\Delta_\rho(a) \coloneqq \{z \in \mathbb{C}^n \mid |z_k - a_k| < \rho_k,\; 1 \le k \le n\}$（特别记单位多圆盘 $\mathbb{D}^n = \Delta_1(0)$ 与单位欧氏球 $\mathbb{B}^n = \{z \in \mathbb{C}^n \mid \|z\| < 1\}$）。开集 $U \subseteq \mathbb{C}^n$ 上的函数 $f : U \to \mathbb{C}$ 称为**全纯的**（$f \in \mathcal{O}(U)$），若它局部有界且对每个变元 $z_k$ 分别复可微（等价地，实可微且满足全纯方程组 $\overline{\partial} f \coloneqq \sum_{k=1}^n \frac{\partial f}{\partial\bar{z}_k}\,\mathrm{d}\bar{z}_k = 0$；事实上 Hartogs 定理表明“分别全纯”本身已自动蕴含局部有界）。
>
>   迭代应用一维 Cauchy 公式，对 $f \in C(\overline{\Delta_\rho(a)}) \cap \mathcal{O}(\Delta_\rho(a))$ 立即得到**多圆盘 Cauchy 积分公式**：
>
> $$
> \begin{gathered}
> f(z) = \frac{1}{(2\pi i)^n}\int_{\Gamma} \frac{f(\zeta_1, \dots, \zeta_n)}{(\zeta_1 - z_1)\cdots(\zeta_n - z_n)} \\
>     \mathrm{d}\zeta_1 \wedge \cdots \wedge \mathrm{d}\zeta_n,
> \end{gathered}
> $$
>
>   其中 $\Gamma \coloneqq \partial\Delta_{\rho_1}(a_1) \times \cdots \times \partial\Delta_{\rho_n}(a_n)$ 称为**特征边界**（distinguished boundary）。注意 $\Gamma$ 仅为 $n$ 维实环面，其维数远小于拓扑边界 $\partial\Delta_\rho(a)$ 的实维数 $2n - 1$。

多圆盘内的函数值完全由维数更低的特征边界 $\Gamma$ 决定，这一现象直接引出了多复变中特有的**Hartogs 延拓现象**。

> [!IMPORTANT] 定理 8.22（Hartogs 延拓现象与紧支 $\overline{\partial}$-求解）
> 设复维数 $n \ge 2$。
>
> 1. **Hartogs 图延拓（基于 Cauchy 积分）**：将 $\mathbb{C}^n = \mathbb{C}^m \times \mathbb{C}^k$（$m, k \ge 1$），给定 $0 < a, b < 1$，定义 **Hartogs 图**
>
> $$
> \begin{aligned}
> H &\coloneqq \bigl\{(z, w) \in \mathbb{D}^{m+k} \;\big|\; \forall \ell,\; |z_\ell| > a\bigr\} \\
>         &\quad \cup \bigl\{(z, w) \in \mathbb{D}^{m+k} \;\big|\; \forall j,\; |w_j| < b\bigr\}.
> \end{aligned}
> $$
>
>     则任意 $f \in \mathcal{O}(H)$ 唯一全纯延拓至整个多圆盘 $\mathbb{D}^{m+k}$。
> 2. **推论（无孤立奇点与孤立零点）**：设 $U \subseteq \mathbb{C}^n$（$n \ge 2$）开且 $p \in U$，则每个 $f \in \mathcal{O}(U \setminus \{p\})$ 自动全纯延拓至 $U$。从而 $n \ge 2$ 时全纯函数**没有孤立奇点，也没有孤立零点**（否则对 $1/f$ 应用本推论立导矛盾）。
> 3. **一般 Hartogs 紧洞延拓定理（基于紧支 $\overline{\partial}$-问题）**：设 $K \subset U \subseteq \mathbb{C}^n$（$n \ge 2$）为紧子集且 $U \setminus K$ 连通。则任意 $f \in \mathcal{O}(U \setminus K)$ 唯一全纯延拓至 $U$。

**证明.** (1) 任取 $c \in (a, 1)$，记特征边界 $\Gamma_c \coloneqq \{\xi \in \mathbb{C}^m \mid |\xi_\ell| = c,\; 1 \le \ell \le m\}$。对一切 $(z, w) \in c\mathbb{D}^m \times \mathbb{D}^k$，由于 $(\xi, w) \in H$，多圆盘 Cauchy 积分
  
$$
\begin{gathered}
F_c(z, w) \coloneqq \frac{1}{(2\pi i)^m} \int_{\Gamma_c} \frac{f(\xi, w)}{(\xi_1 - z_1)\cdots(\xi_m - z_m)} \\
    \mathrm{d}\xi_1 \wedge \cdots \wedge \mathrm{d}\xi_m
\end{gathered}
$$

  良定义。在积分号下关于 $w$ 求 $\overline{\partial}_w$ 为零且 Cauchy 核关于 $z$ 全纯，故 $F_c \in \mathcal{O}(c\mathbb{D}^m \times \mathbb{D}^k)$。而对任意固定 $w \in b\mathbb{D}^k$，映射 $\xi \mapsto f(\xi, w)$ 在整个 $\mathbb{D}^m$ 全纯，由多圆盘 Cauchy 公式即得 $F_c(z, w) = f(z, w)$ 于非空开集 $c\mathbb{D}^m \times b\mathbb{D}^k$。对任意 $a < c_1 < c_2 < 1$，$F_{c_1}$ 与 $F_{c_2}$ 在连通域 $c_1\mathbb{D}^m \times \mathbb{D}^k$ 上于 $c_1\mathbb{D}^m \times b\mathbb{D}^k$ 重合，由唯一性定理知二者一致；随 $c \to 1^-$ 拼接即得 $F \in \mathcal{O}(\mathbb{D}^{m+k})$。又因 $H$ 连通且 $F$ 与 $f$ 在非空开集 $\mathbb{D}^m \times b\mathbb{D}^k \subset H$ 上相等，故 $F|_H = f$，即得 $\mathbb{D}^{m+k}$ 上的唯一全纯延拓。

  (2) 平移缩放坐标使 $\mathbb{D}^n \subset U$ 且 $p = (0, \dots, 0, \frac{3}{4})$。取 $m = n - 1, k = 1, a = b = \frac{1}{2}$，则 Hartogs 图 $H \subset U \setminus \{p\}$ 而 $p \in \mathbb{D}^n \setminus H$，直接应用 (1) 即越过 $p$ 全纯延拓。

  (3) 任取光滑截断函数 $\chi \in C_c^\infty(U)$ 使 $\chi \equiv 1$ 于 $K$ 的某开邻域，令 $f_0 \coloneqq (1 - \chi) f$（在 $K$ 附近补零，故 $f_0 \in C^\infty(U)$ 且在 $\operatorname{supp}(\chi)$ 外等于 $f$）。构造紧支光滑 $(0,1)$-形式
  
$$
g \coloneqq \overline{\partial} f_0 = -f\,\overline{\partial}\chi = \sum_{j=1}^{n} g_j\,\mathrm{d}\bar{z}_j
$$

  （延拓至全空间 $\mathbb{C}^n$ 时在 $U$ 外置零），显然满足相容（$\overline{\partial}$-闭）条件 $\frac{\partial g_k}{\partial\bar{z}_\ell} = \frac{\partial g_\ell}{\partial\bar{z}_k}$。现显式求解**非齐次 $\overline{\partial}$-方程** $\overline{\partial}\psi = g$：沿第一坐标做一维 Cauchy–Pompeiu 积分
  
$$
\begin{aligned}
\psi(z) &\coloneqq \frac{1}{2\pi i}\int_{\mathbb{C}} \frac{g_1(\zeta, z_2, \dots, z_n)}{\zeta - z_1}\,\mathrm{d}\zeta \wedge \mathrm{d}\bar\zeta \\
    &= \frac{1}{2\pi i}\int_{\mathbb{C}} \frac{g_1(\zeta + z_1, z_2, \dots, z_n)}{\zeta}\,\mathrm{d}\zeta \wedge \mathrm{d}\bar\zeta.
\end{aligned}
$$

  利用一维广义 Cauchy–Pompeiu 公式 $h(z_1) = \frac{1}{2\pi i}\int_\mathbb{C} \frac{\partial_{\bar\zeta} h(\zeta)}{\zeta - z_1}\,\mathrm{d}\zeta\wedge\mathrm{d}\bar\zeta$（对紧支光滑 $h$）与相容条件 $\partial_{\bar{z}_k} g_1 = \partial_{\bar{z}_1} g_k$，直接算出对一切 $1 \le k \le n$ 均有
  
$$
\begin{aligned}
\frac{\partial\psi}{\partial\bar{z}_k}(z)
    &= \frac{1}{2\pi i}\int_{\mathbb{C}} \frac{\partial_{\bar{z}_1} g_k(\zeta + z_1, z_2, \dots, z_n)}{\zeta}\,\mathrm{d}\zeta\wedge\mathrm{d}\bar\zeta \\
    &= g_k(z),
\end{aligned}
$$

  即 $\overline{\partial}\psi = g$。关键一步用到 $n \ge 2$：因 $g$ 紧支，只要 $|z_2|$ 充分大就有 $g_1(\cdot, z_2, \dots, z_n) \equiv 0$，从而 $\psi(z) \equiv 0$。又在 $\mathbb{C}^n \setminus \operatorname{supp}(g)$ 的唯一无界连通分支 $W_\infty$ 上 $\overline{\partial}\psi = 0$（全纯），由唯一性定理 $\psi$ 在 $W_\infty$ 上恒等于 $0$——即 $\psi$ 自动具有紧支集。由于 $\operatorname{supp}(\chi) \subset U$ 紧致，在 $\operatorname{supp}(\chi)$ 模长极大点外侧的邻域即落入非空开集 $W_\infty \cap (U \setminus \operatorname{supp}(\chi))$。于是 $F \coloneqq f_0 - \psi$ 满足 $\overline{\partial} F = g - g = 0$（在 $U$ 上全纯）且在该非空开集上等于 $f_0 = f$，由 $U \setminus K$ 连通性与唯一性定理即得 $F|_{U\setminus K} = f$。 $\blacksquare$

> [!WARNING] Riemann 映射定理在 $\mathbb{C}^n$（$n\ge 2$）不再成立
> 在 $\mathbb{C}^1$ 中，定理 7.16 保证任意两个有界单连通域（如圆盘与正方形）皆双全纯等价。但在 $\mathbb{C}^2$ 中，同为有界、凸、单连通的**单位球 $\mathbb{B}^2 = \{|z_1|^2 + |z_2|^2 < 1\}$ 与单位双圆盘 $\mathbb{D}^2 = \{|z_1| < 1,\, |z_2| < 1\}$ 并不双全纯等价**（Poincaré 定理）。几何本质在于边界复结构不可兼容：$\partial\mathbb{D}^2$ 含一整族复解析圆盘 $\{e^{i\theta}\} \times \mathbb{D}$，而单位球面 $\partial\mathbb{B}^2 = S^3$ 因严格凸性不含任何非常数解析圆盘（完整严格证明见习题 8.5）。

既然单复变中任意开集都是某个全纯函数的自然边界（可在边界稠密集外构造奇点），而 $\mathbb{C}^n$（$n \ge 2$）中的挖洞域却强制所有全纯函数自动填满空洞，哪些区域才真正是全纯函数的“自然存在域”？

> [!NOTE] 定义 8.23（全纯域、Levi 形式与伪凸性）
> 若区域 $\Omega \subseteq \mathbb{C}^n$ 上不存在连通开集 $W \not\subseteq \Omega$ 满足“$W \cap \Omega$ 的某连通分支上每个 $f \in \mathcal{O}(\Omega)$ 都能全纯延拓至 $W$”，称 $\Omega$ 为**全纯域**（domain of holomorphy）。设 $\Omega = \{z \in \mathbb{C}^n \mid r(z) < 0\}$ 具有 $C^2$ 光滑定义函数 $r$（$\mathrm{d} r|_{\partial\Omega} \neq 0$）。在边界点 $p \in \partial\Omega$，定义**全纯切空间**
>
> $$
> T_p^{(1,0)}(\partial\Omega) \coloneqq \left\{a \in \mathbb{C}^n \;\middle|\; \sum_{k=1}^{n} \frac{\partial r}{\partial z_k}(p)\, a_k = 0\right\}
> $$
>
>   以及 Hermite 二次型——**Levi 形式**（Levi form）：
>
> $$
> \begin{gathered}
> L_p(a) \coloneqq \sum_{k, \ell = 1}^{n} \frac{\partial^2 r}{\partial z_k\,\partial\bar{z}_\ell}(p)\, a_k \bar{a}_\ell, \\
>     a \in T_p^{(1,0)}(\partial\Omega).
> \end{gathered}
> $$
>
>   若对每个 $p \in \partial\Omega$ 与任意非零 $a \in T_p^{(1,0)}(\partial\Omega)$ 皆有 $L_p(a) \ge 0$（resp. $L_p(a) > 0$），称 $\Omega$ 为**（强）Levi 伪凸域**。

实凸域必是 Levi 伪凸域，但 Levi 伪凸性是纯双全纯不变量（远弱于欧氏凸性）。多复变理论的核心结果——**Oka–Cartan–Grauert–Hörmander 定理**（Levi 问题的解答）——建立了几何、分析与上同调三者的等价性：

$$
\begin{gathered}
\Omega \text{ 是全纯域}
  \;\Longleftrightarrow\;
  \Omega \text{ 是伪凸域} \\
  \Longleftrightarrow\;
  \forall q \ge 1,\; H^{0,q}_{\overline{\partial}}(\Omega) = 0
\end{gathered}
$$

（即任意 $\overline{\partial}$-闭 $(0,q)$-形式在 $\Omega$ 上均存在全局解 $\overline{\partial} u = g$）。现代复分析与复几何解决上述 $\overline{\partial}$-方程的核心引擎，是将边界 Levi 伪凸性转化为区域内部的**多次调和权函数**与 **Hörmander 加权 $L^2$ 估计**：

> [!NOTE] 定义 8.24（多次调和函数（Plurisubharmonic Function））
> 设 $\Omega \subseteq \mathbb{C}^n$ 为开集。上半连续函数 $\varphi : \Omega \to [-\infty, \infty)$（在每个连通分支上不恒为 $-\infty$）称为**多次调和函数**（plurisubharmonic, PSH），若其沿每一条复直线 $\zeta \mapsto \varphi(z + \zeta a)$ 皆为一维次调和函数。当 $\varphi \in C^2(\Omega, \mathbb{R})$ 时，这等价于其**复 Hessian 矩阵**（Levi 形式的内域化）
>
> $$
> H_\varphi(z; a) \coloneqq \sum_{j, k = 1}^{n} \frac{\partial^2 \varphi}{\partial z_j\,\partial\bar{z}_k}(z)\,a_j \bar{a}_k
>     \ge 0 \qquad (\forall z \in \Omega,\; a \in \mathbb{C}^n).
> $$
>
>   若对一切非零 $a \in \mathbb{C}^n$ 严格有 $H_\varphi(z; a) > 0$，称 $\varphi$ 为**严格多次调和函数**，例如 $\varphi(z) = |z|^2$；而对在 $\Omega$ 的每个连通分支上均不恒为零的全纯函数 $f \in \mathcal{O}(\Omega)$，函数 $\ln|f|$ 均为多次调和函数。区域 $\Omega$ 是伪凸域，当且仅当 $\Omega$ 上存在光滑严格多次调和**穷竭函数** $\varphi : \Omega \to \mathbb{R}$（即对一切 $c \in \mathbb{R}$ 子水平集 $\{\varphi < c\} \subset\subset \Omega$）。

> [!IMPORTANT] 定理 8.25（Hörmander 加权 $L^2$ $\overline{\partial}$-存在性定理）
> 设 $\Omega \subseteq \mathbb{C}^n$ 为伪凸域，$\varphi \in C^2(\Omega, \mathbb{R})$ 为严格多次调和权函数，且存在连续正函数 $c : \Omega \to (0, \infty)$ 使复 Hessian 满足曲率下界 $H_\varphi(z; a) \ge c(z)|a|^2$（$\forall z \in \Omega,\; a \in \mathbb{C}^n$）。则对任意满足 $\overline{\partial} g = 0$（分布意义）且加权可积的 $(0, 1)$-形式 $g = \sum_{j=1}^n g_j\,\mathrm{d}\bar{z}_j$，即
>
> $$
> \int_{\Omega} \frac{|g(z)|^2}{c(z)}\,e^{-\varphi(z)}\,\mathrm{d} m(z) < \infty,
> $$
>
>   均存在解 $u \in L^2(\Omega, e^{-\varphi})$ 满足 $\overline{\partial} u = g$ 以及尖锐加权能量估计：
>
> $$
> \int_{\Omega} |u(z)|^2\,e^{-\varphi(z)}\,\mathrm{d} m(z)
>     \le \int_{\Omega} \frac{|g(z)|^2}{c(z)}\,e^{-\varphi(z)}\,\mathrm{d} m(z).
> $$

**加权伴随与交换子估计架构.** 在加权 Hilbert 空间 $L^2(\Omega, e^{-\varphi})$ 中考察闭稠定算子 $T = \overline{\partial} : L^2_\varphi(\Omega) \to L^2_{\varphi,(0,1)}(\Omega)$ 及其下一个复形算子 $S = \overline{\partial} : L^2_{\varphi,(0,1)} \to L^2_{\varphi,(0,2)}$（满足 $ST = 0$）。对紧支光滑 $(0,1)$-形式 $\alpha = \sum_j \alpha_j\,\mathrm{d}\bar{z}_j$，分部积分给出形式伴随 $T^*_\varphi \alpha = -\sum_{j=1}^n \delta_j \alpha_j$，其中 $\delta_j w \coloneqq e^\varphi \frac{\partial}{\partial z_j}(e^{-\varphi} w) = \frac{\partial w}{\partial z_j} - \frac{\partial \varphi}{\partial z_j} w$。关键交换子计算立得
  
$$
\left[\delta_j,\, \frac{\partial}{\partial\bar{z}_k}\right] = \frac{\partial^2 \varphi}{\partial z_j\,\partial\bar{z}_k},
$$

  由此导出平直空间中的 **Bochner–Kodaira–Hörmander 能量恒等式**：
  
$$
\begin{aligned}
\|T^*_\varphi \alpha\|_{L^2_\varphi}^2 + \|S\alpha\|_{L^2_\varphi}^2
    &= \sum_{j,k=1}^{n} \int_\Omega \left|\frac{\partial\alpha_j}{\partial\bar{z}_k}\right|^2 e^{-\varphi}\,\mathrm{d} m \\
    &\quad + \sum_{j,k=1}^{n} \int_\Omega \frac{\partial^2\varphi}{\partial z_j\,\partial\bar{z}_k}\,\alpha_j\bar{\alpha}_k\,e^{-\varphi}\,\mathrm{d} m \\
    &\ge \int_\Omega c(z)\,|\alpha(z)|^2 e^{-\varphi(z)}\,\mathrm{d} m(z).
\end{aligned}
$$

  借伪凸域的穷竭权逼近将此先验估计推广至全体 $\alpha \in \mathcal{D}(T^*_\varphi) \cap \mathcal{D}(S)$。对 $g \in \ker S$，由 Cauchy–Schwarz 不等式有 $|\langle \alpha, g\rangle_\varphi| \le \bigl(\int c^{-1}|g|^2 e^{-\varphi}\bigr)^{1/2} \|T^*_\varphi \alpha\|_\varphi$（在 $\ker S$ 上 $S\alpha = 0$，而在 $(\ker S)^\perp$ 上 $\langle \alpha, g\rangle_\varphi = 0$）。在 Hilbert 空间 $L^2_\varphi$ 中应用 Hahn–Banach 与 Riesz 表示定理（第 11–12 章），即存在唯一极小范数解 $u \in L^2(\Omega, e^{-\varphi})$ 满足 $\langle T^*_\varphi \alpha, u\rangle_\varphi = \langle \alpha, g\rangle_\varphi$（即 $\overline{\partial} u = g$）及目标 $L^2$ 估计。 $\blacksquare$

上述 $\overline{\partial}$-复形、Dolbeault 上同调与加权 $L^2$ 曲率正性方法构成了**卷四·第 18 章**（复流形、Kähler 几何、Kodaira 消没定理与 Calabi–Yau 流形）的直接分析入口。

## 8.4 数值镜像：$\zeta(\frac{1}{2}+it)$ 零点追踪、素数计数与 $\wp(z)$ 微分方程

在临界带 $0 < \operatorname{Re} s < 1$ 内，原始级数 $\sum n^{-s}$ 发散。数值计算 $\zeta(s)$ 的常用方法是转向交错 Dirichlet $\eta$ 函数 $\eta(s) = (1 - 2^{1-s})\zeta(s) = \sum_{n=1}^\infty (-1)^{n-1} n^{-s}$ 并施加 Chebyshev/Borwein 权因子加速，仅需 $35$ 项即可在临界线上达到接近机器精度。

——

#### 数值与代码镜像：Python / NumPy / SciPy：$\zeta$ 零点追踪、$\pi(x)$ 误差与 $\wp(z)$ 校验

下方脚本实现三项解析数论与椭圆函数实证：(1) 用 $35$ 项 Borwein 加速 $\eta(s)$ 追踪临界线 $\operatorname{Re} s = \frac{1}{2}$ 上首批 $5$ 个非平凡零点；(2) 用埃拉托色尼筛法计算至 $10^6$ 的 $\pi(x)$，对比 $x/\ln x$ 与 $\operatorname{Li}(x)$ 相对误差；(3) 在斜格 $\Lambda = \mathbb{Z} + (0.25 + 1.2i)\mathbb{Z}$ 上以对称截断 $M=80$ 计算 $\wp(z), \wp'(z), g_2, g_3$，直接验证双周期性与三次微分方程 $(\wp')^2 = 4\wp^3 - g_2\wp - g_3$。

```python
import math
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import expi

def make_zeta_borwein(n: int = 35):
    # Borwein 加速权重: 以 (3+sqrt(8)) 的负 n 次方几何速率收敛
    c = [n * math.factorial(n + j - 1) * (4 ** j)
         // (math.factorial(n - j) * math.factorial(2 * j))
         for j in range(n + 1)]
    d = [sum(c[:k + 1]) for k in range(n + 1)]
    dn = d[n]
    w = np.array([((-1) ** k) * (dn - d[k]) / dn for k in range(n)])
    ks = np.arange(1, n + 1, dtype=float)
    def zeta(s: complex) -> complex:
        eta = np.sum(w * (ks ** (-complex(s))))
        return eta / (1.0 - 2.0 ** (1.0 - complex(s)))
    return zeta

def demo_zeta_zeros() -> None:
    zeta = make_zeta_borwein(35)
    print("--- 1. First 5 nontrivial zeros on Re(s) = 1/2 ---")
    ts = np.linspace(12.0, 35.0, 2301)
    mags = np.array([abs(zeta(0.5 + 1j * t)) for t in ts])
    idx = 0
    for i in range(1, len(ts) - 1):
        if (mags[i] < mags[i - 1] and mags[i] < mags[i + 1]
                and mags[i] < 0.2):
            res = minimize_scalar(lambda t: abs(zeta(0.5 + 1j * t)),
                                  bounds=(ts[i - 1], ts[i + 1]),
                                  method="bounded")
            idx += 1
            print(f"zero {idx}: t={res.x:.6f}, |zeta|={res.fun:.2e}")

def demo_pnt_errors() -> None:
    print("\n--- 2. Prime counting pi(x) vs x/ln(x) vs Li(x) ---")
    nmax = 1000000
    is_p = np.ones(nmax + 1, dtype=bool)
    is_p[:2] = False
    for p in range(2, int(nmax ** 0.5) + 1):
        if is_p[p]:
            is_p[p * p :: p] = False
    pi_arr = np.cumsum(is_p)
    for exp in [2, 3, 4, 5, 6]:
        x = 10 ** exp
        px = int(pi_arr[x])
        pnt = x / math.log(x)
        li_x = float(expi(math.log(x)) - expi(math.log(2.0)))
        print(f"x=10^{exp}: pi={px:6d}, pi/(x/lnx)={px/pnt:.5f}, "
              f"err_pnt={(px-pnt)/px:+.4f}, err_Li={(px-li_x)/px:+.5f}")

def demo_weierstrass_p() -> None:
    print("\n--- 3. Weierstrass p-function lattice ODE check ---")
    tau, m_cut = 0.25 + 1.2j, 80
    idx = np.arange(-m_cut, m_cut + 1)
    grid = idx[:, None] + tau * idx[None, :]
    om = grid[grid != 0]
    g2 = 60.0 * np.sum(om ** (-4))
    g3 = 140.0 * np.sum(om ** (-6))
    def wp_pair(z: complex):
        p = (1.0 / (z ** 2)
             + np.sum(1.0 / ((z - om) ** 2) - 1.0 / (om ** 2)))
        pp = -2.0 / (z ** 3) - 2.0 * np.sum(1.0 / ((z - om) ** 3))
        return p, pp
    z0 = 0.4 + 0.5 * tau
    p0, pp0 = wp_pair(z0)
    p1, _ = wp_pair(z0 + 1.0)
    p2, _ = wp_pair(z0 + tau)
    lhs, rhs = pp0 ** 2, 4.0 * (p0 ** 3) - g2 * p0 - g3
    print(f"period diff: |wp(z+1)-wp(z)|={abs(p1-p0):.2e}, "
          f"|wp(z+tau)-wp(z)|={abs(p2-p0):.2e}")
    print(f"ODE rel residual: {abs(lhs - rhs) / abs(lhs):.2e}")

if __name__ == "__main__":
    demo_zeta_zeros()
    demo_pnt_errors()
    demo_weierstrass_p()
```

  **现象解读**：(1) Borwein 加速算法仅用 $35$ 项即准确算出临界线首批 $5$ 个零点虚部 $t_1 \approx 14.134723$、$t_2 \approx 21.022039$、$t_3 \approx 25.010859$、$t_4 \approx 30.424878$、$t_5 \approx 32.935063$（模长谷底均压至 $10^{-6}$ 量级）。(2) 素数计数比值 $\pi(x)/(x/\ln x)$ 随 $x$ 从 $10^3$ 增至 $10^6$ 由 $1.16050$ 稳步回落至 $1.08449$；而 $\operatorname{Li}(x)$ 的相对误差在 $x = 10^6$ 处已缩小至 $-0.164\%$，较 $x/\ln x$ 的 $+7.79\%$ 精确近五十倍，印证了 Riemann 猜想所对应的 $O(\sqrt{x}\ln x)$ 级涨落。(3) 在对称格截断 $M=80$ 下，奇次 $|\omega|^{-3}$ 尾项两两抵消，故周期失配仅 $2.44\times 10^{-4}$ 与 $3.43\times 10^{-4}$，三次代数微分方程相对残差达 $3.65\times 10^{-4}$（吻合 $O(M^{-2})$ 理论截断率）。

——

> [!NOTE] 多维视角贯通：零点谱、素数分布与高维全纯障碍
> - **全局构造与增长视角**：Weierstrass 典范因子与 Hadamard 分解把“无穷零点谱”与“无穷远增长阶”联系起来，Mittag–Leffler 则对偶地实现全局极点指定。
> - **算术与解析对偶视角**：Euler 乘积把整数乘法结构编码为 $\zeta(s)$ 的零极点谱；$\operatorname{Re} s = 1$ 无零点经由 Newman 陶伯定理直接转化为素数宏观渐近律 $\pi(x) \sim x/\ln x$（直通卷三·第 11、18 章）。
> - **几何与高维上同调视角**：Weierstrass $\wp$ 把复环面 $\mathbb{C}/\Lambda$ 化为射影椭圆曲线；而进入 $\mathbb{C}^n$（$n \ge 2$）后，Hartogs 延拓排除了孤立奇点，将“全纯域的刻画”归结为 Levi 伪凸性与 $\overline{\partial}$-上同调消没问题（直通卷四·第 18 章）。

## 本章习题

1. **8.1** **[基础]**
    利用正弦无穷乘积 $\sin(\pi z) = \pi z \prod_{n=1}^\infty \bigl(1 - \frac{z^2}{n^2}\bigr)$ 与倍角恒等式 $\cos(\pi z) = \frac{\sin(2\pi z)}{2\sin(\pi z)}$，严格导出余弦乘积展开
    
$$
\cos(\pi z) = \prod_{n=0}^{\infty} \left(1 - \frac{4z^2}{(2n+1)^2}\right),
$$

    并代换 $z = \frac{1}{2}$ 于正弦乘积中导出经典的 **Wallis 乘积公式** $\frac{\pi}{2} = \prod_{n=1}^\infty \frac{(2n)^2}{(2n-1)(2n+1)}$。
2. **8.2** **[基础]**
    利用 $\Gamma(s+1) = s\Gamma(s)$ 与 Euler 余元公式 $\Gamma(s)\Gamma(1-s) = \frac{\pi}{\sin(\pi s)}$，严格计算 $\Gamma(\frac{1}{2})$、$\Gamma(-\frac{3}{2})$，并证明对一切实数 $t \in \mathbb{R}$ 成立模长恒等式
    
$$
\left|\Gamma\!\left(\frac{1}{2} + it\right)\right|^2 = \frac{\pi}{\cosh(\pi t)}.
$$
3. **8.3** **[进阶]**
    (a) 借助 $\ln\zeta(\sigma) = \sum_p \ln\bigl((1 - p^{-\sigma})^{-1}\bigr)$ 在 $\sigma \to 1^+$ 时的发散性及不等式 $\ln\frac{1}{1-x} \le 2x$（$0 \le x \le \frac{1}{2}$），证明 Euler 的**素数倒数发散定理** $\sum_{p \text{ 素数}} \frac{1}{p} = +\infty$；
    (b) 结合定理 8.13(2) 的延拓公式 $\zeta(s) = \frac{1}{s-1} + 1 - s\int_1^\infty \frac{x-\lfloor x\rfloor}{x^{s+1}}\,\mathrm{d} x$，证明 $\lim_{s \to 1}\bigl(\zeta(s) - \frac{1}{s-1}\bigr) = \gamma$（Euler–Mascheroni 常数 $\gamma = \lim_{N\to\infty}(\sum_{k=1}^N \frac{1}{k} - \ln N)$）。
4. **8.4** **[进阶]**
    设 $\Lambda = \mathbb{Z} \oplus i\mathbb{Z}$ 为正方形 Gauss 整数格。利用旋转对称性 $i\Lambda = \Lambda$ 严格证明：
    (a) 模不变量满足 $g_3(\Lambda) = 0$ 而 $g_2(\Lambda) > 0$；
    (b) 恒等式 $\wp(iz) = -\wp(z)$ 成立，进而求得三个半周期值 $e_1 = \wp(\frac{1}{2}),\; e_2 = \wp(\frac{i}{2}),\; e_3 = \wp(\frac{1+i}{2})$ 满足 $e_3 = 0$ 与 $e_2 = -e_1$。
5. **8.5** **[挑战]**
    **Poincaré 定理：$\mathbb{B}^2$ 与 $\mathbb{D}^2$ 在 $\mathbb{C}^2$ 中不双全纯等价**。
    (a) 证明单位球面 $\partial\mathbb{B}^2 = S^3$ 不包含任何非常数解析圆盘：若全纯映射 $g = (g_1, g_2) : \mathbb{D} \to \mathbb{C}^2$ 满足 $|g_1(\zeta)|^2 + |g_2(\zeta)|^2 \equiv 1$，则 $g$ 必为常值映射（提示：作用二维 Laplacian $4\frac{\partial^2}{\partial\zeta\,\partial\bar\zeta}$）；
    (b) 反证：设存在双全纯映射 $F : \mathbb{D}^2 \to \mathbb{B}^2$（双全纯必为**真映射**，即逼近 $\partial\mathbb{D}^2$ 的序列之像的聚点皆落入 $\partial\mathbb{B}^2$）。固定任意 $e^{i\theta} \in \partial\mathbb{D}$ 与序列 $w_k \in \mathbb{D}$ 使 $w_k \to e^{i\theta}$，对 $g_k(\zeta) \coloneqq F(\zeta, w_k)$ 应用 Montel 定理与 (a) 证明 $\frac{\partial F}{\partial z_1}(\zeta, w_k) \to 0$，继而对全纯函数 $w \mapsto \frac{\partial F}{\partial z_1}(\zeta, w)$ 用最大模原理导出 $F$ 为常数的矛盾。
6. **8.6** **[编程]**
    编写 Python 脚本完成两项数值验证：(a) 计算 $\sin(\pi z)$ 的有限 Weierstrass 乘积 $P_N(z) = \pi z \prod_{n=1}^N (1 - z^2/n^2)$ 在 $z = 0.5$ 与 $z = 0.3 + 0.4i$ 处（$N = 10, 100, 1000$）的误差以验证 $O(1/N)$ 收敛阶，并检验 Euler 余元公式 $\Gamma(s)\Gamma(1-s) = \pi/\sin(\pi s)$ 在 $s = 0.3 + 0.7i$ 处的机器精度；(b) 借助 Borwein 加速 $\zeta(s)$ 验证完备函数 $\xi(s) = \pi^{-s/2}\Gamma(s/2)\zeta(s)$ 在非对称点 $s = 0.3 + 5i$ 与 $s = 0.25 + 14.13i$ 处的函数方程对称性 $\xi(s) = \xi(1-s)$，并筛法计算第二 Chebyshev 函数 $\psi(x) = \sum_{p^k \le x} \ln p$ 在 $x = 10^2, \dots, 10^6$ 处检验 $\psi(x)/x \to 1$。
