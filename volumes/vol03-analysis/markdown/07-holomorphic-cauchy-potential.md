# 第 7 章 全纯刚性、Cauchy 积分、留数与调和位势

> [!TIP] 一维复可微为何蕴含解析刚性？
> 在实分析中，正则性是逐级递进的：存在处处 $C^1$ 却处处不 $C^2$ 的函数，也存在紧支光滑函数 $C_c^\infty(\mathbb{R})$，这意味着实光滑函数在局部区间上的取值对外部几乎没有约束。然而在复平面 $\mathbb{C}$ 上，情形截然不同：只要一个函数在开集上**一次复可微**，它便自动无穷次可微、在任意内圆盘上展为收敛幂级数，在每个连通分支上，只要给出它在分支内有聚点的子集上的值，就唯一确定它在该分支上的值。
>
>   这种**全纯刚性**（holomorphic rigidity）源自复数乘法的几何约束：作为 $\mathbb{R}^2 \to \mathbb{R}^2$ 的映射，复可微迫使其 $2\times 2$ 实 Jacobian 矩阵落入“伸缩复合旋转”的二维共形子空间（Cauchy–Riemann 方程），使 $\partial_{\bar{z}} f = 0$ 成为一阶椭圆偏微分方程组，实部与虚部均满足 Laplace 方程 $\Delta u = \Delta v = 0$。本章从 Wirtinger 算子与 Goursat 引理出发，建立 Cauchy 积分理论、留数与 Rouché 零点计数理论，并贯通 Riemann 共形映射定理与调和位势论。

## 7.1 Cauchy–Riemann 方程、Goursat 引理与 Cauchy 积分公式

### 7.1.1 复可微、Wirtinger 算子与 Cauchy–Riemann 方程

> [!NOTE] 定义 7.1（复可微、全纯函数与整函数）
> 设 $\Omega \subseteq \mathbb{C}$ 为开集，$f : \Omega \to \mathbb{C}$，$z_0 \in \Omega$。若复极限
>
> $$
> f'(z_0) \coloneqq \lim_{h \to 0} \frac{f(z_0 + h) - f(z_0)}{h} \qquad (h \in \mathbb{C} \setminus \{0\})
> $$
>
>   存在，称 $f$ 在 $z_0$ 处**复可微**（complex-differentiable）。若 $f$ 在 $z_0$ 的某个开邻域内每点都复可微，称 $f$ 在 $z_0$ 处**全纯**（holomorphic，或解析）；若在开集 $\Omega$ 每点全纯，记 $f \in \mathcal{O}(\Omega)$。全平面 $\mathbb{C}$ 上全纯的函数称为**整函数**（entire function）。

将 $z = x + iy$ 与 $\bar{z} = x - iy$ 视为形式独立坐标（$x = \frac{z+\bar{z}}{2},\; y = \frac{z-\bar{z}}{2i}$），自然诱导出复微分算子的标准基底。

> [!NOTE] 定义 7.2（Wirtinger 微分算子）
> 对 $\Omega \subseteq \mathbb{C}$ 上实可微复值函数 $f(x+iy) = u(x,y) + i v(x,y)$，定义 **Wirtinger 算子**：
>
> $$
> \begin{gathered}
> \frac{\partial}{\partial z} \coloneqq \frac{1}{2}\!\left(\frac{\partial}{\partial x} - i\frac{\partial}{\partial y}\right), \\
>     \frac{\partial}{\partial \bar{z}} \coloneqq \frac{1}{2}\!\left(\frac{\partial}{\partial x} + i\frac{\partial}{\partial y}\right).
> \end{gathered}
> $$
>
>   直接验证得 $\frac{\partial z}{\partial z} = 1,\; \frac{\partial \bar{z}}{\partial z} = 0,\; \frac{\partial z}{\partial \bar{z}} = 0,\; \frac{\partial \bar{z}}{\partial \bar{z}} = 1$，全微分可拆分为
>
> $$
> \mathrm{d} f = \frac{\partial f}{\partial z}\,\mathrm{d} z + \frac{\partial f}{\partial \bar{z}}\,\mathrm{d}\bar{z},
> $$
>
>   且当 $f \in C^2(\Omega)$ 时，Laplace 算子可写作
>
> $$
> \Delta f \coloneqq f_{xx} + f_{yy} = 4\frac{\partial^2 f}{\partial z\,\partial\bar{z}}.
> $$

> [!IMPORTANT] 定理 7.3（Cauchy–Riemann 方程与共形几何刻画）
> 设 $f = u + iv : \Omega \to \mathbb{C}$，$z_0 = x_0 + i y_0 \in \Omega$。以下三款等价：
>
> 1. $f$ 在 $z_0$ 处复可微；
> 2. $f$ 视作 $\mathbb{R}^2 \to \mathbb{R}^2$ 映射在 $(x_0, y_0)$ 处实 Fréchet 可微（见第 3 章），且满足 **Cauchy–Riemann 方程**：
>
> $$
> u_x(z_0) = v_y(z_0), \qquad u_y(z_0) = -v_x(z_0);
> $$
> 3. $f$ 在 $(x_0, y_0)$ 处实可微，且 $\frac{\partial f}{\partial \bar{z}}(z_0) = 0$。
>
>   此时 $f'(z_0) = \frac{\partial f}{\partial z}(z_0) = u_x(z_0) + i v_x(z_0)$，其实 Jacobian 矩阵
>
> $$
> \begin{aligned}
> Df(z_0) &= \begin{pmatrix} u_x & u_y \\ v_x & v_y \end{pmatrix}
>     = \begin{pmatrix} a & -b \\ b & a \end{pmatrix} \\
>     &= |f'(z_0)| \begin{pmatrix} \cos\alpha & -\sin\alpha \\ \sin\alpha & \cos\alpha \end{pmatrix}
> \end{aligned}
> $$
>
>   （$f'(z_0) = a + ib = |f'(z_0)|e^{i\alpha}$）精确表示为**均匀伸缩 $|f'(z_0)|$ 复合逆时针旋转 $\alpha$**，且 $\det Df(z_0) = |f'(z_0)|^2$。特别地，当 $f'(z_0) \neq 0$ 时，$f$ 在 $z_0$ 处保持光滑曲线间的有向夹角（即**保角 / 共形，conformal**）。

**证明.** 设 $f$ 在 $z_0$ 复可微且 $f'(z_0) = a + ib$，则当 $h = h_1 + i h_2 \to 0$ 时，
  
$$
f(z_0 + h) - f(z_0) = (a + ib)(h_1 + i h_2) + o(|h|),
$$

  按实虚部分离恰得线性主部 $\begin{pmatrix} a & -b \\ b & a \end{pmatrix}\begin{pmatrix} h_1 \\ h_2 \end{pmatrix}$ 加 $o(\|h\|)$，这表明 $f$ 实可微且 $u_x = v_y = a,\; v_x = -u_y = b$。反之，若 $f$ 实可微且满足 Cauchy–Riemann 方程，令 $a = u_x(z_0),\; b = v_x(z_0)$，则线性映射 $Df(z_0)(h_1, h_2)$ 恰等于复数乘法 $(a+ib)(h_1+ih_2)$，从而 $[f(z_0+h)-f(z_0)]/h \to a+ib$。至于 (2) $\Leftrightarrow$ (3)，展开即见
  
$$
2\frac{\partial f}{\partial \bar{z}} = (u_x + i v_x) + i(u_y + i v_y) = (u_x - v_y) + i(v_x + u_y).
$$

  最后，若两光滑曲线 $\gamma_1, \gamma_2$ 过 $z_0$ 且切向量非零，链式法则给出 $(f\circ \gamma_j)'(0) = f'(z_0)\gamma_j'(0)$，两切向量同时被乘以同一非零复数 $f'(z_0)$，故有向夹角保持不变。 $\blacksquare$

> [!WARNING] 单点复可微不等价于全纯，偏导满足 CR 亦非充分条件
> 1. **复可微但处处不全纯**：考察 $f(z) = \bar{z}^2$（或 $g(z) = |z|^2 = z\bar{z}$）。在原点 $|f(h) - f(0)|/|h| = |h| \to 0$，故 $f'(0) = 0$。但对任意 $z_0 \neq 0$，沿射线 $h = r e^{i\phi}$ 计算差商得
>
> $$
> \frac{(\bar{z}_0 + r e^{-i\phi})^2 - \bar{z}_0^2}{r e^{i\phi}}
>       = 2\bar{z}_0 e^{-2i\phi} + r e^{-3i\phi} \xrightarrow{r \to 0} 2\bar{z}_0 e^{-2i\phi},
> $$
>
>     极限依赖趋近方向 $\phi$，因此 $f$ 仅在单点 $0$ 复可微，在任何开邻域上皆**不全纯**。
> 2. **满足 CR 方程却不可微**：令 $f(x+iy) = \sqrt{|xy|}$。沿两坐标轴 $f \equiv 0$，故原点处四个一阶偏导全为零，形式上满足 CR 方程；然而沿对角线 $y = x$，$f(t + it)/(t + it) = |t|/[t(1+i)]$ 在 $t \to 0$ 时极限不存在。要由 CR 方程反推复可微，必须额外保证实可微（例如偏导数在邻域存在且在 $z_0$ 连续）。

### 7.1.2 Goursat 引理、Cauchy 积分定理与 Cauchy 积分公式

若预先假定 $f' \in C(\Omega)$，由 Green 公式立即得出 $\oint_{\partial D} f\,\mathrm{d} z = 2i\iint_D \frac{\partial f}{\partial\bar{z}}\,\mathrm{d} x\,\mathrm{d} y = 0$。复分析的一个关键事实在于：**不需要预先假设 $f'$ 连续**，仅凭定义 7.1 中的逐点复可微即可推出积分为零，继而导出 $f \in C^\infty$。这由 Goursat 的闭三角形四等分论证给出。

> [!IMPORTANT] 引理 7.4（Goursat 三角形引理）
> 设 $f \in \mathcal{O}(\Omega)$，闭三角形 $\Delta \subset \Omega$（含内部与边界 $\partial\Delta$，取正向）。则
>
> $$
> \oint_{\partial\Delta} f(z)\,\mathrm{d} z = 0.
> $$

**证明.** 记 $I \coloneqq \bigl|\oint_{\partial\Delta} f(z)\,\mathrm{d} z\bigr|$，$\Delta^{(0)} \coloneqq \Delta$。连接 $\Delta^{(0)}$ 三边中点，将其剖分为四个全等小闭三角形 $\Delta_1, \Delta_2, \Delta_3, \Delta_4$。各内部公用边在相邻小三角形中定向相反、积分严格抵消，故
  
$$
\oint_{\partial\Delta^{(0)}} f(z)\,\mathrm{d} z = \sum_{j=1}^4 \oint_{\partial\Delta_j} f(z)\,\mathrm{d} z.
$$

  由三角不等式，必存在至少一个小三角形记为 $\Delta^{(1)}$，满足 $\bigl|\oint_{\partial\Delta^{(1)}} f\,\mathrm{d} z\bigr| \ge \frac{1}{4}\bigl|\oint_{\partial\Delta^{(0)}} f\,\mathrm{d} z\bigr|$。反复四等分得递降闭三角形套 $\Delta^{(0)} \supset \Delta^{(1)} \supset \cdots$，其周长 $L_k = 2^{-k} L_0$、直径 $d_k = 2^{-k} d_0 \to 0$，且
  
$$
I \le 4^k \left|\oint_{\partial\Delta^{(k)}} f(z)\,\mathrm{d} z\right|.
$$

  由 $\mathbb{C}$ 的完备性（Cantor 闭集套），交集 $\bigcap_{k=0}^\infty \Delta^{(k)} = \{z_*\}$ 为单点 $z_* \in \Delta \subset \Omega$。因 $f$ 在 $z_*$ 复可微，任给 $\varepsilon > 0$，存在 $\delta > 0$ 使 $|z - z_*| < \delta$ 时
  
$$
f(z) = f(z_*) + f'(z_*)(z - z_*) + \eta(z)(z - z_*), \qquad |\eta(z)| < \varepsilon.
$$

  常数与线性函数有显式原函数 $z$ 与 $\frac{1}{2}(z-z_*)^2$，沿闭路 $\partial\Delta^{(k)}$ 积分为零。取充分大的 $k$ 使 $d_k < \delta$，则对一切 $z \in \partial\Delta^{(k)}$ 有 $|z - z_*| \le d_k$，从而
  
$$
\begin{aligned}
\left|\oint_{\partial\Delta^{(k)}} f(z)\,\mathrm{d} z\right|
    &= \left|\oint_{\partial\Delta^{(k)}} \eta(z)(z - z_*)\,\mathrm{d} z\right| \\
    &\le \varepsilon\, d_k L_k = \varepsilon\, 4^{-k} d_0 L_0.
\end{aligned}
$$

  代回前式得 $I \le \varepsilon\, d_0 L_0$。因 $\varepsilon > 0$ 任意，必有 $I = 0$。 $\blacksquare$

> [!IMPORTANT] 定理 7.5（Cauchy 积分定理与 Cauchy 积分公式）
> 设 $\Omega \subseteq \mathbb{C}$ 为开集，$f \in \mathcal{O}(\Omega)$。
>
> 1. **星形域原函数与 Cauchy 定理**：若 $\Omega$ 关于某中心 $z_0$ 星形（任意 $z\in\Omega$ 与 $z_0$ 的连线段 $[z_0, z] \subset \Omega$），则 $F(z) \coloneqq \int_{[z_0,z]} f(\zeta)\,\mathrm{d}\zeta$ 满足 $F' = f$，故沿 $\Omega$ 内任意分段光滑闭路 $\gamma$ 皆有 $\oint_\gamma f(z)\,\mathrm{d} z = 0$。一般地，在任意区域 $\Omega$ 上，若闭路 $\gamma_0, \gamma_1$ 在 $\Omega$ 中自由同伦（记 $\gamma_0 \sim_\Omega \gamma_1$），则 $\oint_{\gamma_0} f\,\mathrm{d} z = \oint_{\gamma_1} f\,\mathrm{d} z$；特别沿零伦闭路（$\gamma \sim_\Omega 0$）积分为零。
> 2. **Cauchy 积分公式与解析性**：若闭圆盘 $\overline{D_R(z_0)} \subset \Omega$，则对一切 $z \in D_R(z_0)$ 及任意非负整数 $n \ge 0$，$f$ 在 $D_R(z_0)$ 内无穷次复可微、可展为收敛幂级数 $f(z) = \sum_{n=0}^\infty a_n (z - z_0)^n$，且
>
> $$
> \begin{gathered}
> f^{(n)}(z) = \frac{n!}{2\pi i}\oint_{|\zeta - z_0| = R} \frac{f(\zeta)}{(\zeta - z)^{n+1}}\,\mathrm{d}\zeta, \\
>       a_n = \frac{f^{(n)}(z_0)}{n!}.
> \end{gathered}
> $$

**证明.** (1) 对充分小的 $h \in \mathbb{C}$，由星形性闭三角形 $\Delta(z_0, z, z+h) \subset \Omega$。由引理 7.4，$F(z+h) - F(z) = \int_{[z, z+h]} f(\zeta)\,\mathrm{d}\zeta$，进而
  
$$
\begin{aligned}
\left|\frac{F(z+h)-F(z)}{h} - f(z)\right|
    &= \left|\frac{1}{h}\int_{[z,z+h]} [f(\zeta)-f(z)]\,\mathrm{d}\zeta\right| \\
    &\le \sup_{\zeta\in[z,z+h]} |f(\zeta) - f(z)| \xrightarrow{h\to 0} 0.
\end{aligned}
$$

  故 $F' = f$，由微积分基本定理沿任意闭路积分 $\oint_\gamma f\,\mathrm{d} z = 0$。对于一般区域的同伦 $H : [0,1]^2 \to \Omega$，由紧致性存在 Lebesgue 数 $\delta > 0$ 将 $[0,1]^2$ 剖分为网格小矩形，使每个小矩形之像落入 $\Omega$ 内某个圆盘（星形域）。用各盘内原函数的端点差给网格边赋值，两盘相交时原函数在交集上只差常数，故公共边的贡献抵消。边界上的分段光滑路径按原函数计算，即得 $\oint_{\gamma_0} f\,\mathrm{d} z = \oint_{\gamma_1} f\,\mathrm{d} z$。

  (2) 固定 $z \in D_R(z_0)$，令 $g(\zeta) = \frac{f(\zeta) - f(z)}{\zeta - z}$（$\zeta \neq z$）并补定义 $g(z) = f'(z)$。$g$ 在 $\Omega$ 上连续且在去心区域 $\Omega \setminus \{z\}$ 上全纯。任取 $\varepsilon > 0$ 使 $\overline{D_\varepsilon(z)} \subset D_R(z_0)$，沿从 $z$ 出发的射线在 $\Omega \setminus \{z\}$ 中将边界圆 $|\zeta - z_0| = R$ 同伦变形至小圆 $|\zeta - z| = \varepsilon$，再由 $g$ 有界知
  
$$
\begin{aligned}
\left|\oint_{|\zeta - z_0|=R} g(\zeta)\,\mathrm{d}\zeta\right|
    &= \left|\oint_{|\zeta - z|=\varepsilon} g(\zeta)\,\mathrm{d}\zeta\right| \\
    &\le 2\pi \varepsilon \sup_{|\zeta-z|=\varepsilon} |g(\zeta)| \xrightarrow{\varepsilon \to 0} 0.
\end{aligned}
$$

  由于 $\oint_{|\zeta-z_0|=R} \frac{\mathrm{d}\zeta}{\zeta - z} = \oint_{|\zeta-z|=\varepsilon} \frac{\mathrm{d}\zeta}{\zeta - z} = 2\pi i$，移项即得 $n=0$ 情形：
  
$$
f(z) = \frac{1}{2\pi i}\oint_{|\zeta - z_0| = R} \frac{f(\zeta)}{\zeta - z}\,\mathrm{d}\zeta.
$$

  现在将 Cauchy 核按几何级数展开：当 $|z - z_0| = r < R = |\zeta - z_0|$ 时，$\left|\frac{z-z_0}{\zeta-z_0}\right| = \frac{r}{R} < 1$，故
  
$$
\frac{1}{\zeta - z} = \frac{1}{(\zeta - z_0)\bigl(1 - \frac{z-z_0}{\zeta-z_0}\bigr)}
    = \sum_{n=0}^{\infty} \frac{(z - z_0)^n}{(\zeta - z_0)^{n+1}}
$$

  关于 $\zeta \in \partial D_R(z_0)$ 一致收敛。乘以连续函数 $f(\zeta)$ 逐项积分，立得在 $D_R(z_0)$ 内收敛的幂级数 $f(z) = \sum_{n=0}^\infty a_n (z - z_0)^n$，其中 $a_n = \frac{1}{2\pi i}\oint_{|\zeta-z_0|=R} \frac{f(\zeta)}{(\zeta-z_0)^{n+1}}\,\mathrm{d}\zeta$。幂级数在收敛圆内可无穷次逐项求导，故 $f \in C^\infty$ 且 $f^{(n)}(z_0) = n!\, a_n$；对圆内任意点 $z$ 在积分号下归纳求导即得一般 $n$ 阶 Cauchy 积分公式。 $\blacksquare$

借助 Cauchy 积分公式，可以直接推出复分析的五项基本刚性结论。

> [!IMPORTANT] 定理 7.6（全纯刚性五联定理）
> 1. **Cauchy 估计**：若 $f$ 在含 $\overline{D_R(z_0)}$ 的开集上全纯，令 $M(R) \coloneqq \sup_{|\zeta-z_0|=R}|f(\zeta)|$，则
>
> $$
> |f^{(n)}(z_0)| \le \frac{n!\, M(R)}{R^n}, \qquad \forall n \ge 0.
> $$
> 2. **Liouville 定理**：任何全平面有界的整函数 $f \in \mathcal{O}(\mathbb{C})$ 必为常函数。
> 3. **代数基本定理**：任意次数 $d \ge 1$ 的复系数多项式 $P(z)$ 在 $\mathbb{C}$ 中至少存在一个根。
> 4. **唯一性定理**：设 $\Omega \subseteq \mathbb{C}$ 为连通开集，$f, g \in \mathcal{O}(\Omega)$。若相等点集 $E = \{z \in \Omega \mid f(z) = g(z)\}$ 在 $\Omega$ 中存在聚点，则 $f \equiv g$ 于整个 $\Omega$。
> 5. **Morera 逆定理**：若 $f \in C(\Omega)$ 满足沿 $\Omega$ 内任意闭三角形 $\Delta \subset \Omega$ 的边界积分 $\oint_{\partial\Delta} f\,\mathrm{d} z = 0$，则 $f \in \mathcal{O}(\Omega)$。特别地，全纯函数列局部一致收敛的极限必仍全纯（Weierstrass 极限全纯定理）。

**证明.** (1) 对定理 7.5(2) 直接取模估计：$|f^{(n)}(z_0)| \le \frac{n!}{2\pi} \cdot \frac{M(R)}{R^{n+1}} \cdot 2\pi R = \frac{n! M(R)}{R^n}$。

  (2) 若 $|f(z)| \le M$ 对一切 $z \in \mathbb{C}$ 成立，取 $n=1$ 的 Cauchy 估计得 $|f'(z_0)| \le M/R \xrightarrow{R\to\infty} 0$，故 $f' \equiv 0$，$f$ 为常数。

  (3) 反证：设 $P(z) = c_d z^d + \dots + c_0$（$c_d \neq 0, d \ge 1$）无根，则 $1/P$ 为整函数。因 $|P(z)| \to \infty$（$|z|\to\infty$），存在 $R>0$ 使 $|z|>R$ 时 $|1/P(z)| \le 1$；闭盘 $|z|\le R$ 紧致故 $|1/P|$ 有界。由 Liouville 定理 $1/P$ 为常数，矛盾。（代数基本定理经由 Sylow $2$-群与 Galois 理论的代数证法见卷四第 8 章，经由映射度与基本群 $\pi_1$ 的拓扑证法见卷五第 1、9 章。）

  (4) 考察 $h = f - g \in \mathcal{O}(\Omega)$，令 $U = \{z \in \Omega \mid \forall n \ge 0,\; h^{(n)}(z) = 0\}$。因 $h^{(n)}$ 皆连续，$U$ 在 $\Omega$ 中相对闭；另一方面，若 $z_0 \in U$，则 $h$ 在以 $z_0$ 为心的开圆盘上的 Taylor 级数系数全零，故该圆盘全落入 $U$，$U$ 又开。现设 $z_* \in \Omega$ 是零点集 $Z(h)$ 的聚点，若存在最小 $m \ge 0$ 使 $h^{(m)}(z_*) \neq 0$，则局部展开 $h(z) = (z - z_*)^m \phi(z)$ 且 $\phi(z_*) \neq 0$，由连续性 $z_*$ 某去心邻域内 $h$ 处处非零，与聚点矛盾。故 $z_* \in U \neq \emptyset$。由 $\Omega$ 连通性得 $U = \Omega$，即 $f \equiv g$。

  (5) 在任意内圆盘 $D \subset \Omega$ 上，沿半径积分定义 $F(z) = \int_{[z_0,z]} f\,\mathrm{d}\zeta$，三角形积分为零立得 $F' = f$，从而 $F \in \mathcal{O}(D)$；由定理 7.5(2)，$F$ 无穷次全纯，故其导数 $f = F' \in \mathcal{O}(D)$。对局部一致收敛列 $f_k \to f$，逐项取极限保持三角形积分为零，立得 $f$ 全纯。 $\blacksquare$

## 7.2 孤立奇点、Laurent 展开、留数与 Rouché 定理

### 7.2.1 Laurent 展开与孤立奇点三分法

在圆盘上全纯函数展为非负幂 Taylor 级数；若挖去中心得到圆环，则须同时引入负幂项来刻画内部奇性。

> [!IMPORTANT] 定理 7.7（Laurent 级数展开）
> 设 $f$ 在圆环 $A(z_0; r, R) = \{z \in \mathbb{C} \mid r < |z - z_0| < R\}$（允许 $r=0$ 或 $R=\infty$）上全纯。则 $f$ 在该圆环内有唯一的双边级数展开（在任意紧子环上绝对一致收敛）：
>
> $$
> \begin{gathered}
> f(z) = \sum_{n=-\infty}^{\infty} c_n (z - z_0)^n, \\
>     c_n = \frac{1}{2\pi i}\oint_{|\zeta - z_0| = \rho} \frac{f(\zeta)}{(\zeta - z_0)^{n+1}}\,\mathrm{d}\zeta,
> \end{gathered}
> $$
>
>   其中半径 $\rho \in (r, R)$ 任取。负幂和 $\sum_{n=1}^\infty c_{-n}(z-z_0)^{-n}$ 称为 $f$ 在 $z_0$ 处的**主部**（principal part）。

**证明.** 固定 $z \in A(z_0; r, R)$，取 $r < r_1 < |z - z_0| < R_1 < R$。沿连接内外圆周的割线将圆环边界化为简单闭路（两割线往返积分抵消），由 Cauchy 积分公式得
  
$$
\begin{aligned}
f(z) &= \frac{1}{2\pi i}\oint_{|\zeta - z_0| = R_1} \frac{f(\zeta)}{\zeta - z}\,\mathrm{d}\zeta \\
         &\quad - \frac{1}{2\pi i}\oint_{|\zeta - z_0| = r_1} \frac{f(\zeta)}{\zeta - z}\,\mathrm{d}\zeta.
\end{aligned}
$$

  对外圈 $|\zeta - z_0| = R_1 > |z - z_0|$ 展开 $\frac{1}{\zeta - z} = \sum_{n=0}^\infty \frac{(z-z_0)^n}{(\zeta-z_0)^{n+1}}$；对内圈 $|\zeta - z_0| = r_1 < |z - z_0|$ 展开
  
$$
-\frac{1}{\zeta - z} = \frac{1}{(z - z_0)\bigl(1 - \frac{\zeta-z_0}{z-z_0}\bigr)}
    = \sum_{k=1}^{\infty} \frac{(\zeta - z_0)^{k-1}}{(z - z_0)^k}.
$$

  两级数均一致收敛，逐项积分并借同伦不变性将积分半径统一换作任意 $\rho \in (r, R)$，即得展开式。唯一性由将 $\sum c_k (\zeta - z_0)^k$ 乘以 $(\zeta - z_0)^{-n-1}$ 后沿 $|\zeta - z_0| = \rho$ 逐项积分立得。 $\blacksquare$

> [!IMPORTANT] 定理 7.8（孤立奇点分类与 Casorati–Weierstrass 定理）
> 设 $f$ 在去心圆盘 $0 < |z - z_0| < R$ 全纯（称 $z_0$ 为**孤立奇点**），其 Laurent 展开为 $\sum_{n=-\infty}^\infty c_n(z-z_0)^n$。则 $z_0$ 必属以下三类之一：
>
> 1. **可去奇点**（removable singularity）：$c_n = 0$（$\forall n < 0$）$\iff$ 补定义 $f(z_0)=c_0$ 后全纯 $\iff$ **Riemann 定理**：$f$ 在 $z_0$ 某去心邻域内有界；
> 2. **极点**（pole）：存在最大正整数 $m \ge 1$（称为极点的**阶**）使 $c_{-m} \neq 0$ 且 $c_n = 0$（$\forall n < -m$）$\iff$ 存在 $z_0$ 某邻域内全纯且满足 $g(z_0) \neq 0$ 的函数 $g$ 使 $f(z) = (z - z_0)^{-m} g(z)$ $\iff$ $\lim_{z\to z_0}|f(z)| = \infty$；
> 3. **本性奇点**（essential singularity）：存在无穷多个 $n < 0$ 使 $c_n \neq 0$ $\iff$ **Casorati–Weierstrass 定理**：对任意 $\delta \in (0, R)$，像集 $f\bigl(D_\delta(z_0)\setminus\{z_0\}\bigr)$ 在 $\mathbb{C}$ 中稠密。

**证明.** (1) **Riemann 可去奇点定理**：若 $|f(z)| \le M$ 于 $0 < |z - z_0| < r$，定义辅助函数 $h(z) = (z - z_0)^2 f(z)$（$z\neq z_0$）且 $h(z_0) = 0$。因 $|h(z)/(z-z_0)| = |z-z_0||f(z)| \le M|z-z_0| \to 0$，故 $h$ 在 $z_0$ 复可微且 $h'(z_0) = 0$，从而 $h \in \mathcal{O}(D_r(z_0))$ 且其 Taylor 展开从二次项起：$h(z) = \sum_{n=2}^\infty a_n (z-z_0)^n$。除以 $(z-z_0)^2$ 即得 $f$ 在 $z_0$ 全纯。

  (2) 若 $\lim_{z\to z_0}|f(z)| = \infty$，则 $1/f$ 在去心邻域全纯且有界，由 (1) 可去延拓且 $(1/f)(z_0)=0$；因 $1/f \not\equiv 0$，设零点重数为 $m \ge 1$，写 $1/f(z) = (z-z_0)^m \phi(z)$（$\phi(z_0)\neq 0$），取倒数即得 $m$ 阶极点。反之显然。

  (3) **Casorati–Weierstrass 定理**：反证。设 $z_0$ 为本性奇点，却存在 $w \in \mathbb{C}$ 与 $\varepsilon, \delta > 0$ 使 $0 < |z - z_0| < \delta$ 时恒有 $|f(z) - w| \ge \varepsilon$。令 $g(z) = \frac{1}{f(z) - w}$，则 $g$ 在去心圆盘全纯且 $|g(z)| \le 1/\varepsilon$ 有界。由 (1)，$g$ 在 $z_0$ 可去全纯延拓。若 $g(z_0) \neq 0$，则 $f(z) = w + 1/g(z)$ 在 $z_0$ 全纯（可去奇点）；若 $g(z_0) = 0$，则 $1/g$ 在 $z_0$ 有有限阶极点，从而 $f$ 有极点。两种情形皆与本性奇点矛盾。 $\blacksquare$

> **注 7.9（Picard 大定理的进一步强化）**：Casorati–Weierstrass 定理断言本性奇点任意小去心邻域之像**稠密**；更强的 **Picard 大定理**进一步指出，该像集实际上无穷多次取遍复平面 $\mathbb{C}$ 中**至多遗漏一个点**的一切复数值（典型例子：$e^{1/z}$ 在 $z=0$ 任意小去心邻域内无穷多次取遍 $\mathbb{C} \setminus \{0\}$ 中每一值）。

### 7.2.2 留数定理、辐角原理与 Rouché 定理

在开集 $\Omega$ 内除孤立极点外处处全纯的函数称为**亚纯函数**（meromorphic function）。Laurent 展开中唯一对闭围道积分做出非零贡献的恰是 $-1$ 次幂系数 $c_{-1}$。

> [!IMPORTANT] 定理 7.10（Cauchy 留数定理）
> 定义 $f$ 在孤立奇点 $a$ 处的**留数**（residue）为 Laurent 系数 $\operatorname{Res}(f, a) \coloneqq c_{-1}$。设 $\Omega \subseteq \mathbb{C}$ 为区域，$\gamma$ 为 $\Omega$ 内正向简单闭分段光滑围道且 $\gamma \sim_\Omega 0$，$f$ 在 $\Omega$ 除 $\gamma$ 内部有限个孤立奇点 $a_1, \dots, a_k$ 外全纯（且 $\gamma$ 不经奇点）。则
>
> $$
> \oint_\gamma f(z)\,\mathrm{d} z = 2\pi i \sum_{j=1}^{k} \operatorname{Res}(f, a_j).
> $$
>
>   若 $a$ 是 $f$ 的 $m$ 阶极点，则有速算公式
>
> $$
> \operatorname{Res}(f, a) = \frac{1}{(m-1)!}\lim_{z \to a} \frac{\mathrm{d}^{m-1}}{\mathrm{d} z^{m-1}}\Bigl[(z - a)^m f(z)\Bigr];
> $$
>
>   特别地，若 $f = p/q$（$p, q$ 在 $a$ 处全纯）且 $q(a)=0,\; q'(a)\neq 0$，则 $\operatorname{Res}(f, a) = p(a)/q'(a)$。

**证明.** 以各奇点 $a_j$ 为心取互不相交且含于 $\gamma$ 内部的小正向圆周 $C_j = \{|z - a_j| = \varepsilon\}$。在 $\gamma$ 内部挖去这些小圆盘后（作连接割线消去往返积分）应用 Cauchy 定理，得
  
$$
\oint_\gamma f(z)\,\mathrm{d} z = \sum_{j=1}^k \oint_{C_j} f(z)\,\mathrm{d} z.
$$

  而在 $C_j$ 上将 $f$ 展为 Laurent 级数逐项积分，由 $\oint_{C_j} (z-a_j)^n\,\mathrm{d} z = 2\pi i\,\delta_{n,-1}$ 即得每项恰等于 $2\pi i\,\operatorname{Res}(f, a_j)$。对于 $m$ 阶极点，全纯函数 $h(z) = (z-a)^m f(z) = \sum_{n=0}^\infty c_{n-m}(z-a)^n$ 的 $(m-1)$ 次 Taylor 系数恰为 $c_{-1} = h^{(m-1)}(a)/(m-1)!$。 $\blacksquare$

#### 例 7.11（留数定理应用：Fourier 衰减积分）

  设 $\alpha > 0,\; a > 0$，欲求 $I = \int_{-\infty}^\infty \frac{\cos(\alpha x)}{x^2 + a^2}\,\mathrm{d} x$。考察亚纯函数 $f(z) = \frac{e^{i\alpha z}}{z^2 + a^2}$ 与上半平面半圆围道 $\gamma_R = [-R, R] \cup \{R e^{i\theta} \mid 0 \le \theta \le \pi\}$（$R > a$）。围道内部仅有单极点 $z = ia$，留数 $\operatorname{Res}(f, ia) = \frac{e^{-\alpha a}}{2ia}$。沿上半圆弧 $C_R$，因 $\operatorname{Im} z = R\sin\theta \ge 0$ 有 $|e^{i\alpha z}| = e^{-\alpha R\sin\theta} \le 1$，故
  
$$
\left|\int_{C_R} f(z)\,\mathrm{d} z\right| \le \frac{\pi R}{R^2 - a^2} \xrightarrow{R \to \infty} 0.
$$

  令 $R \to \infty$ 并取实部，由定理 7.10 算得
  
$$
\begin{aligned}
\int_{-\infty}^{\infty} \frac{\cos(\alpha x)}{x^2 + a^2}\,\mathrm{d} x
    &= \operatorname{Re}\!\left(2\pi i \cdot \frac{e^{-\alpha a}}{2ia}\right) \\
    &= \frac{\pi}{a}\, e^{-\alpha a}.
\end{aligned}
$$

  此即第 9 章中 Cauchy 分布（Poisson 核）与双边指数函数互为 Fourier 变换的精确解析核心。

留数定理的另一重要应用，是通过**对数导数** $f'/f$ 计算围道内部的零点与极点个数。

> [!IMPORTANT] 定理 7.12（辐角原理、Rouché 定理与 Hurwitz 推论）
> 设 $\gamma$ 为区域 $\Omega$ 内正向简单闭围道且 $\gamma \sim_\Omega 0$。
>
> 1. **辐角原理**（Argument Principle）：若 $f$ 在 $\Omega$ 亚纯且 $\gamma$ 不经过 $f$ 的任何零点与极点，记 $Z(f,\gamma)$ 与 $P(f,\gamma)$ 分别为 $f$ 在 $\gamma$ 内部的零点总数与极点总数（均按重数/阶数计数），则
>
> $$
> \frac{1}{2\pi i}\oint_\gamma \frac{f'(z)}{f(z)}\,\mathrm{d} z = Z(f, \gamma) - P(f, \gamma).
> $$
> 2. **Rouché 定理**：若 $f, g \in \mathcal{O}(\Omega)$ 且沿 $\gamma$ 处处满足严格支配不等式 $|f(z)| > |g(z)|$，则 $f + g$ 与 $f$ 在 $\gamma$ 内部零点个数相同：
>
> $$
> Z(f + g, \gamma) = Z(f, \gamma).
> $$
> 3. **Hurwitz 推论**：设连通开集 $\Omega$ 上全纯函数列 $f_k \to f$ 局部一致收敛。若每个 $f_k$ 在 $\Omega$ 处处非零，则极限 $f$ 要么恒等于零，要么在 $\Omega$ 处处非零。

**证明.** (1) 若 $a$ 是 $f$ 的 $m$ 阶零点（$m>0$）或 $(-m)$ 阶极点（$m<0$），写 $f(z) = (z-a)^m h(z)$（$h(a)\neq 0$），取对数导数得
  
$$
\frac{f'(z)}{f(z)} = \frac{m}{z - a} + \frac{h'(z)}{h(z)},
$$

  因 $h'/h$ 在 $a$ 处全纯，故 $\operatorname{Res}(f'/f, a) = m$。对围道内全部有限个零极点应用留数定理（定理 7.10）即得 (1)。

  (2) 由 $|f| > |g|$ 于 $\gamma$ 上，知 $f$ 与 $f + g$ 在 $\gamma$ 上均无零点，且沿 $\gamma$ 满足
  
$$
\left|\frac{g(z)}{f(z)}\right| < 1 \implies 1 + \frac{g(z)}{f(z)} \in D_1(1) \subset \mathbb{C} \setminus (-\infty, 0].
$$

  在裂平面 $\mathbb{C} \setminus (-\infty, 0]$ 上主枝对数 $\operatorname{Log}(w)$ 全纯，故复合函数 $H(z) = \operatorname{Log}\bigl(1 + g(z)/f(z)\bigr)$ 在 $\gamma$ 的开邻域内全纯，其导数恰为 $\frac{(1+g/f)'}{1+g/f}$。由微积分基本定理其闭围道积分为零，于是
  
$$
\begin{aligned}
Z(f+g,\gamma) - Z(f,\gamma)
    &= \frac{1}{2\pi i}\oint_\gamma \frac{(f+g)'}{f+g}\,\mathrm{d} z - \frac{1}{2\pi i}\oint_\gamma \frac{f'}{f}\,\mathrm{d} z \\
    &= \frac{1}{2\pi i}\oint_\gamma H'(z)\,\mathrm{d} z = 0.
\end{aligned}
$$

  (3) 反证：设 $f \not\equiv 0$ 却存在 $z_0 \in \Omega$ 使 $f(z_0)=0$。由唯一性定理零点孤立，存在闭圆盘 $\overline{D_r(z_0)} \subset \Omega$ 使 $f$ 在圆周 $C = \partial D_r(z_0)$ 上无零点，记 $m = \min_{z\in C} |f(z)| > 0$。当 $k$ 充分大时 $\sup_{z\in C} |f_k(z) - f(z)| < m \le |f(z)|$，由 Rouché 定理得 $Z(f_k, C) = Z(f, C) \ge 1$，与 $f_k$ 处处非零矛盾。 $\blacksquare$

#### 例 7.13（用 Rouché 定理确定环域零点个数）

  考察超越整函数 $h(z) = z^5 - 4z^2 + e^{z/3} + 1$。在圆周 $|z| = 1$ 上，取主部 $f_1(z) = -4z^2$、扰动 $g_1(z) = z^5 + e^{z/3} + 1$，有 $|g_1(z)| \le 1 + e^{1/3} + 1 \approx 3.396 < 4 = |f_1(z)|$，故 $h$ 在 $|z| < 1$ 内恰有 $Z(f_1) = 2$ 个零点。在圆周 $|z| = 2$ 上，取主部 $f_2(z) = z^5$、扰动 $g_2(z) = -4z^2 + e^{z/3} + 1$，有 $|g_2(z)| \le 16 + e^{2/3} + 1 \approx 18.948 < 32 = |f_2(z)|$，故 $h$ 在 $|z| < 2$ 内恰有 $5$ 个零点，从而在圆环 $1 < |z| < 2$ 内恰有 $5 - 2 = 3$ 个零点。第 7.4 节将用数值围道积分验证这一结论。

## 7.3 最大模原理、共形映射与调和位势论

### 7.3.1 最大模原理、Schwarz 引理与 Riemann 映射定理

> [!IMPORTANT] 定理 7.14（开映射定理与最大模原理）
> 设 $\Omega \subseteq \mathbb{C}$ 为连通开集，$f \in \mathcal{O}(\Omega)$ 为非常数全纯函数。
>
> 1. **开映射定理**：$f(\Omega)$ 是 $\mathbb{C}$ 中的开集；
> 2. **最大模原理**：$|f|$ 在 $\Omega$ 内部不能取得局部极大值；特别地，若 $\Omega$ 有界且 $f \in C(\overline{\Omega}) \cap \mathcal{O}(\Omega)$，则 $\max_{z\in\overline{\Omega}}|f(z)| = \max_{z\in\partial\Omega}|f(z)|$。

**证明.** (1) 任取 $z_0 \in \Omega$，记 $w_0 = f(z_0)$。因 $f$ 非常数，由唯一性定理存在闭盘 $\overline{D_r(z_0)} \subset \Omega$ 使 $f(z) - w_0$ 在圆周 $C = \partial D_r(z_0)$ 上处处非零，设 $\delta = \min_{z\in C} |f(z) - w_0| > 0$。对任意 $w \in D_\delta(w_0)$，在 $C$ 上有 $|w_0 - w| < \delta \le |f(z) - w_0|$。由 Rouché 定理，$f(z) - w = [f(z) - w_0] + (w_0 - w)$ 在 $D_r(z_0)$ 内的零点个数等于 $Z(f - w_0, C) \ge 1$，故 $w \in f(D_r(z_0)) \subseteq f(\Omega)$，即 $D_\delta(w_0) \subseteq f(\Omega)$。

  (2) 若 $|f|$ 在 $z_0$ 达到局部极大值，取小圆盘 $D$ 使 $|f(z)|\le |f(z_0)|$ 于 $D$ 上成立。由唯一性定理，$f$ 在 $D$ 上非常数。由 (1)，$f(D)$ 含 $f(z_0)$ 的开邻域，因而含模更大的点，矛盾。有界情形的边界结论随即成立。 $\blacksquare$

单位圆盘 $\mathbb{D} \coloneqq \{z \in \mathbb{C} \mid |z| < 1\}$ 上的有界全纯自映射具有显著的度量刚性。

> [!IMPORTANT] 定理 7.15（Schwarz 引理与单位圆盘自同构群）
> 设 $f : \mathbb{D} \to \mathbb{D}$ 全纯且 $f(0) = 0$。则：
>
> 1. 对一切 $z \in \mathbb{D}$ 有 $|f(z)| \le |z|$，且 $|f'(0)| \le 1$；
> 2. 若存在 $z_0 \in \mathbb{D}\setminus\{0\}$ 使 $|f(z_0)| = |z_0|$，或 $|f'(0)| = 1$，则必存在常数 $\theta \in \mathbb{R}$ 使 $f(z) = e^{i\theta} z$。
> 3. **推论（$\operatorname{Aut}(\mathbb{D})$ 完整刻画）**：$\mathbb{D}$ 的全部双全纯自同构（biholomorphisms）构成三维实群
>
> $$
> \begin{gathered}
> \operatorname{Aut}(\mathbb{D}) = \left\{\, e^{i\theta}\psi_a(z) \;\middle|\; \theta \in \mathbb{R},\; a \in \mathbb{D} \,\right\}, \\
>       \psi_a(z) \coloneqq \frac{z - a}{1 - \bar{a} z},
> \end{gathered}
> $$
>
>     同构于 $\operatorname{PSU}(1,1) \cong \operatorname{PSL}_2(\mathbb{R})$（即卷五第 13 章 Poincaré 双曲圆盘保定向等距群）。

**证明.** (1)–(2) 定义 $g(z) = f(z)/z$（$z \neq 0$）与 $g(0) = f'(0)$。因 $f(0)=0$，$g \in \mathcal{O}(\mathbb{D})$。对任意 $0 < r < 1$，在圆周 $|z|=r$ 上有 $|g(z)| = |f(z)|/r < 1/r$。由最大模原理，对一切 $|z| \le r$ 有 $|g(z)| \le 1/r$；令 $r \to 1^-$ 立得 $|g(z)| \le 1$（即 $|f(z)| \le |z|$ 与 $|f'(0)| = |g(0)| \le 1$）。若等号在某内点成立，则 $|g|$ 在内点达极大值 $1$，由最大模原理 $g \equiv e^{i\theta}$ 为单位模常数。

  (3) 对任意 $a \in \mathbb{D}$，当 $|z|=1$ 时 $|\psi_a(z)| = \left|\frac{z-a}{z\overline{(z-a)}}\right| = 1$ 且 $\psi_a(a) = 0$，又易验 $\psi_a \circ \psi_{-a} = \mathrm{id}_{\mathbb{D}}$，故 $e^{i\theta}\psi_a \in \operatorname{Aut}(\mathbb{D})$。反之，任取 $f \in \operatorname{Aut}(\mathbb{D})$，记 $a = f^{-1}(0) \in \mathbb{D}$，则 $h \coloneqq f \circ \psi_{-a} \in \operatorname{Aut}(\mathbb{D})$ 满足 $h(0) = 0$ 且逆映射 $h^{-1}$ 也满足 $h^{-1}(0)=0$。对 $h$ 与 $h^{-1}$ 分别用 Schwarz 引理得 $|h(z)| \le |z|$ 与 $|z| = |h^{-1}(h(z))| \le |h(z)|$，故 $|h(z)| \equiv |z|$，由 (2) 得 $h(z) = e^{i\theta} z$，从而 $f = h \circ \psi_a = e^{i\theta}\psi_a$。 $\blacksquare$

将第 2 章的 Arzelà–Ascoli 定理（定理 2.20）与 Cauchy 估计结合，即可通过变分极值方法证明单复变的核心几何分类定理。

> [!IMPORTANT] 定理 7.16（Montel 正规族与 Riemann 映射定理）
> 1. **Montel 定理**：若全纯函数族 $\mathcal{F} \subseteq \mathcal{O}(\Omega)$ 在 $\Omega$ 的每个紧子集上一致有界（即局部一致有界），则 $\mathcal{F}$ 中任意序列均含在 $\Omega$ 上局部一致收敛的子列。
> 2. **Riemann 映射定理**：设 $\Omega \subsetneq \mathbb{C}$ 为非空**单连通**真区域（连通开集），给定基点 $z_0 \in \Omega$，则存在唯一的双全纯映射 $f : \Omega \xrightarrow{\sim} \mathbb{D}$ 满足规范化条件 $f(z_0) = 0$ 与 $f'(z_0) > 0$。

**证明.** (1) 对任意紧集 $K \subset \Omega$，取 $\delta > 0$ 使闭邻域 $\{z \in \mathbb{C} \mid \operatorname{dist}(z, K) \le 2\delta\} \subset \Omega$，设 $M = \sup_{f\in\mathcal{F},\,\operatorname{dist}(z,K)\le 2\delta}|f(z)| < \infty$。由 Cauchy 估计（定理 7.6(1)），在 $\operatorname{dist}(z,K)\le\delta$ 上一致有 $|f'(z)| \le M/\delta$，故 $\mathcal{F}|_K$ 满足一致 Lipschitz 等度连续性。由第 2 章 Arzelà–Ascoli 定理，在递增紧耗竭 $K_1 \subset K_2 \subset \cdots \to \Omega$ 上逐级抽子列并取对角线，即得局部一致收敛子列（其极限由 Morera 定理必全纯）。

  (2) **唯一性**：若 $f_1, f_2$ 均满足条件，则 $h = f_2 \circ f_1^{-1} \in \operatorname{Aut}(\mathbb{D})$ 且 $h(0)=0,\; h'(0) = f_2'(z_0)/f_1'(z_0) > 0$；由定理 7.15(3) 必有 $h = \mathrm{id}_{\mathbb{D}}$，故 $f_1 = f_2$。

  **存在性**（Koebe–Carathéodory 变分极值证明）：考察单射全纯映射族
  
$$
\mathcal{F} \coloneqq \bigl\{g : \Omega \to \mathbb{D} \text{ 全纯单射} \;\big|\; g(z_0) = 0,\; g'(z_0) > 0\bigr\}.
$$

  *第一步（$\mathcal{F}$ 非空）*：因 $\Omega \neq \mathbb{C}$，取外点 $w_0 \in \mathbb{C} \setminus \Omega$。因 $\Omega$ 单连通，$z - w_0$ 在 $\Omega$ 无零点，故存在全纯平方根分支 $\varphi(z) = \sqrt{z - w_0}$ 满足 $\varphi^2(z) = z - w_0$。显见 $\varphi$ 单射，且若 $w \in \varphi(\Omega)$ 则 $-w \notin \varphi(\Omega)$。由开映射定理 $\varphi(\Omega)$ 含某开盘 $D_r(c)$，于是 $\varphi(\Omega)$ 与 $D_r(-c)$ 互不相交，从而 $|\varphi(z) + c| > r$。定义有界单射全纯函数 $g_0(z) = \frac{r}{\varphi(z) + c}$（映入 $\mathbb{D}$），再复合圆盘自同构 $\psi_{g_0(z_0)}$ 与适当旋转使导数为正，即得成员 $g_1 \in \mathcal{F}$。

  *第二步（极值元存在）*：设 $s \coloneqq \sup_{g \in \mathcal{F}} g'(z_0) > 0$。取紧盘 $\overline{D_\rho(z_0)} \subset \Omega$，Cauchy 估计给出 $g'(z_0) \le 1/\rho$，故 $s < \infty$。取极大化序列 $g_n \in \mathcal{F}$ 使 $g_n'(z_0) \to s$。因 $|g_n| < 1$，由 Montel 定理抽局部一致收敛子列 $g_{n_k} \to f \in \mathcal{O}(\Omega)$，满足 $f(z_0) = 0$ 与 $f'(z_0) = s > 0$（故 $f$ 非常数）。由最大模原理 $f(\Omega) \subseteq \mathbb{D}$。再证 $f$ 单射：对任意固定 $z_1 \in \Omega$，全纯列 $g_{n_k}(z) - g_{n_k}(z_1)$ 在 $\Omega \setminus \{z_1\}$ 处处非零且极限 $f(z) - f(z_1) \not\equiv 0$，由 Hurwitz 推论（定理 7.12(3)）它在 $\Omega \setminus \{z_1\}$ 处处非零。于是 $f \in \mathcal{F}$。

  *第三步（满射性反证）*：假设存在漏点 $\alpha \in \mathbb{D} \setminus f(\Omega)$（必有 $\alpha \neq 0$）。则复合 $\psi_\alpha \circ f : \Omega \to \mathbb{D}\setminus\{0\}$ 在单连通域 $\Omega$ 上处处非零，故存在单射全纯平方根 $h = \sqrt{\psi_\alpha \circ f} : \Omega \to \mathbb{D}$，满足 $h(z_0)^2 = \psi_\alpha(0) = -\alpha$。令 $\beta = h(z_0)$（$|\beta| = \sqrt{|\alpha|} > 0$），再构造规范化成员 $\tilde{f} = e^{i\theta}\psi_\beta \circ h \in \mathcal{F}$。直接应用链式法则与 $|\psi_a'(a)| = (1-|a|^2)^{-1},\; |\psi_a'(0)| = 1 - |a|^2$ 算得
  
$$
\begin{aligned}
\tilde{f}'(z_0) &= |\psi_\beta'(\beta)| \cdot \frac{|\psi_\alpha'(0)|}{2|\beta|} f'(z_0) \\
    &= \frac{1}{1 - |\alpha|} \cdot \frac{1 - |\alpha|^2}{2\sqrt{|\alpha|}}\, s
    = \frac{1 + |\alpha|}{2\sqrt{|\alpha|}}\, s > s,
\end{aligned}
$$

  最后严格不等式源自算术–几何均值不等式 $(1 - \sqrt{|\alpha|})^2 > 0$。这与 $s = \sup_{g\in\mathcal{F}} g'(z_0)$ 矛盾。故 $f(\Omega) = \mathbb{D}$，证毕。 $\blacksquare$

> **注 7.17（Schwarz–Christoffel 多边形映射公式）**：Riemann 映射定理是纯存在性定理；但若 $\Omega$ 为内角分别为 $\alpha_1\pi, \dots, \alpha_m\pi$ 的简单多边形，从上半平面 $\mathbb{H} \to \Omega$ 的共形映射可显式写为 **Schwarz–Christoffel 积分**：
  
$$
f(z) = C_1 \int_{z_0}^z \prod_{k=1}^{m} (\zeta - x_k)^{\alpha_k - 1}\,\mathrm{d}\zeta + C_2,
$$

  其中实轴原像点 $x_1 < \dots < x_m$ 由边长比例的非线性参数方程数值确定。

### 7.3.2 调和函数位势论：Poisson 核、Harnack 不等式与 Perron 方法

> [!NOTE] 定义 7.18（调和函数与共轭调和函数）
> 设 $\Omega \subseteq \mathbb{C}$ 为开集。称 $u \in C^2(\Omega, \mathbb{R})$ 为**调和函数**（harmonic function），若它满足二维 Laplace 方程 $\Delta u = u_{xx} + u_{yy} = 0$。若存在 $v \in C^2(\Omega, \mathbb{R})$ 使 $f = u + iv \in \mathcal{O}(\Omega)$，称 $v$ 为 $u$ 的**共轭调和函数**。

若 $f = u + iv \in \mathcal{O}(\Omega)$，由 Cauchy–Riemann 方程 $u_{xx} + u_{yy} = v_{yx} - v_{xy} = 0$，实部与虚部均调和。反之，在**单连通**区域 $\Omega$ 上，给定调和函数 $u$，令 $h \coloneqq u_x - i u_y$，易验 $h$ 满足 CR 方程（$(u_x)_x = -(u_y)_y$ 且 $(u_x)_y = -(-u_y)_x$），故 $h \in \mathcal{O}(\Omega)$。由单连通性，$h$ 有全纯原函数 $F = \tilde{u} + iv$ 满足 $F' = \tilde{u}_x - i \tilde{u}_y = u_x - i u_y$，故 $\tilde{u} - u$ 为常数，补齐常数即得 $u = \operatorname{Re} F$。由此立得二维调和函数的局部无穷光滑性（$u \in C^\infty$）、**圆周均值性质** $u(z_0) = \frac{1}{2\pi}\int_0^{2\pi} u(z_0 + r e^{i\theta})\,\mathrm{d}\theta$（取 Cauchy 公式实部）以及**强极值原理**（非常数调和函数不在连通域内点取极值）。

> [!IMPORTANT] 定理 7.19（圆盘 Poisson 积分公式与 Harnack 不等式）
> 定义单位圆盘 $\mathbb{D}$ 上的 **Poisson 核**（$0 \le r < 1,\; \theta \in \mathbb{R}$）：
>
> $$
> \begin{aligned}
> P_r(\theta) &\coloneqq \operatorname{Re}\!\left(\frac{1 + r e^{i\theta}}{1 - r e^{i\theta}}\right)
>     = \frac{1 - r^2}{1 - 2r\cos\theta + r^2} \\
>     &= \sum_{n=-\infty}^{\infty} r^{|n|} e^{i n \theta}.
> \end{aligned}
> $$
>
>
> 1. **圆盘 Dirichlet 问题精确解**：对任意连续边界数据 $h \in C(\partial\mathbb{D}, \mathbb{R})$，定义
>
> $$
> u(r e^{i\theta}) \coloneqq \frac{1}{2\pi}\int_{-\pi}^{\pi} P_r(\theta - \varphi)\, h(\varphi)\,\mathrm{d}\varphi
>       \qquad (0 \le r < 1).
> $$
>
>     则 $u$ 是 $\mathbb{D}$ 内唯一连续延拓至 $\overline{\mathbb{D}}$ 且满足 $\Delta u = 0$ 于 $\mathbb{D}$、$u|_{\partial\mathbb{D}} = h$ 的调和函数。
> 2. **Harnack 不等式**：若 $u$ 在 $\mathbb{D}$ 上调和且非负（$u \ge 0$），则对一切 $0 \le r < 1$ 与 $\theta \in \mathbb{R}$，
>
> $$
> \frac{1 - r}{1 + r}\, u(0) \le u(r e^{i\theta}) \le \frac{1 + r}{1 - r}\, u(0).
> $$

**证明.** (1) 唯一性直接来自极值原理：两解之差在边界为零，故在 $\overline{\mathbb{D}}$ 恒零。存在性：记 $z = r e^{i\theta}$，注意到 $P_r(\theta - \varphi) = \operatorname{Re}\frac{e^{i\varphi}+z}{e^{i\varphi}-z}$，积分号下把实部提至外层可见 $u(z) = \operatorname{Re}\bigl[\frac{1}{2\pi}\int_{-\pi}^\pi \frac{e^{i\varphi}+z}{e^{i\varphi}-z} h(\varphi)\,\mathrm{d}\varphi\bigr]$ 是全纯函数的实部，因而在 $\mathbb{D}$ 内调和。再检验 $P_r(\theta)$ 构成**近似恒等核**（good kernel）的三大性质：
  
- **正性**：$1 - 2r\cos\theta + r^2 \ge (1-r)^2 > 0$，故 $P_r(\theta) > 0$；
- **归一化**：由级数展开逐项积分得 $\frac{1}{2\pi}\int_{-\pi}^\pi P_r(\theta)\,\mathrm{d}\theta = 1$；
- **质量集中**：对任意固定 $\delta \in (0, \pi)$，当 $\delta \le |\theta| \le \pi$ 时 $1 - 2r\cos\theta + r^2 \ge 1 - 2r\cos\delta + r^2 \ge 4r\sin^2(\delta/2)$，故 $\sup_{\delta \le |\theta| \le \pi} P_r(\theta) \le \frac{1-r^2}{4r\sin^2(\delta/2)} \xrightarrow{r \to 1^-} 0$。

  以下角度差均按模 $2\pi$ 取绝对值最小的代表。固定边界点 $e^{i\theta_0}$ 与 $\varepsilon > 0$。由 $h$ 连续取 $\delta > 0$ 使 $|\varphi - \theta_0| < 2\delta \Rightarrow |h(\varphi) - h(\theta_0)| < \varepsilon/2$。当 $|\theta - \theta_0| < \delta$ 时，将误差拆为 $|\varphi - \theta| < \delta$ 与 $|\varphi - \theta| \ge \delta$ 两段：
  
$$
\begin{aligned}
|u(r e^{i\theta}) - h(\theta_0)|
    &\le \frac{1}{2\pi}\int_{|\varphi-\theta|<\delta} P_r(\theta-\varphi)|h(\varphi)-h(\theta_0)|\,\mathrm{d}\varphi \\
    &\quad + \frac{1}{2\pi}\int_{|\varphi-\theta|\ge\delta} P_r(\theta-\varphi)\cdot 2\|h\|_\infty\,\mathrm{d}\varphi \\
    &\le \frac{\varepsilon}{2} + 2\|h\|_\infty \sup_{\delta\le |\psi|\le\pi} P_r(\psi) < \varepsilon
\end{aligned}
$$

  （只要 $r$ 足够接近 $1$）。故 $u(r e^{i\theta}) \to h(\theta_0)$，边界连续性证毕。

  (2) 对任意 $0 < \rho < 1$，将 (1) 应用于缩放函数 $u_\rho(z) = u(\rho z)$（在 $\overline{\mathbb{D}}$ 连续），结合基本放缩 $\frac{1-r}{1+r} = \frac{1-r^2}{(1+r)^2} \le P_r(\theta - \varphi) \le \frac{1-r^2}{(1-r)^2} = \frac{1+r}{1-r}$ 与 $u_\rho \ge 0$、$\frac{1}{2\pi}\int_{-\pi}^\pi u_\rho(e^{i\varphi})\,\mathrm{d}\varphi = u(0)$，得 $\frac{1-r}{1+r} u(0) \le u(\rho r e^{i\theta}) \le \frac{1+r}{1-r} u(0)$，令 $\rho \to 1^-$ 即得 Harnack 不等式。 $\blacksquare$

Harnack 不等式有直接而深刻的应用：若 $u \ge 0$ 在全平面 $\mathbb{C}$ 调和，对任意固定 $z$ 取半径 $R > |z|$ 的圆盘得 $\frac{R-|z|}{R+|z|} u(0) \le u(z) \le \frac{R+|z|}{R-|z|} u(0)$，令 $R \to \infty$ 即可推出**非负调和函数的 Liouville 定理**（必为常数）；同样可推出递增调和函数列要么局部一致发散至 $+\infty$、要么局部一致收敛至调和函数（**Harnack 原理**）。

\paragraph{Perron 次调和包络法简介}
如何脱离圆盘共形对称性，在任意一般有界区域 $\Omega \subset \mathbb{C}$ 上对连续边值 $h \in C(\partial\Omega, \mathbb{R})$ 求解 Dirichlet 问题 $\Delta u = 0,\; u|_{\partial\Omega} = h$？**Perron 方法**提供了通向现代椭圆 PDE（第 16 章）与粘性解（第 17 章）的变分构造：称 $v \in C(\Omega, \mathbb{R})$ 为**次调和函数**（subharmonic），若对任意内闭圆盘 $\overline{D_r(z_0)} \subset \Omega$ 均有 $v(z_0) \le \frac{1}{2\pi}\int_0^{2\pi} v(z_0 + r e^{i\theta})\,\mathrm{d}\theta$。定义 **Perron 族**

$$
\begin{gathered}
\mathcal{P}_h \coloneqq \Bigl\{v \text{ 次调和于 } \Omega \;\Big|\; \\
  \limsup_{z \to \zeta} v(z) \le h(\zeta),\; \forall \zeta \in \partial\Omega\Bigr\},
\end{gathered}
$$

并取逐点上包络 $u(z) \coloneqq \sup_{v \in \mathcal{P}_h} v(z)$。由于两个次调和函数取逐点极大 $\max(v_1, v_2)$ 仍次调和，且在任意内圆盘 $D$ 内用 Poisson 核将 $v$ 替换为边界值相同的调和函数（**Poisson 修正**）只增不减并留在 $\mathcal{P}_h$ 内，结合 Harnack 原理可严格证明**上包络 $u$ 必在 $\Omega$ 内部调和**。而边界点 $\zeta_0 \in \partial\Omega$ 是否对所有连续边值 $h$ 都有 $\lim_{z\to\zeta_0}u(z)=h(\zeta_0)$，精确取决于 $\zeta_0$ 处是否存在局部**障碍函数**（barrier）（局部正调和函数且在 $\zeta_0$ 趋于 $0$；例如任意满足外锥条件的光滑或分片光滑边界点皆存在障碍函数）。

> [!WARNING] 去心圆盘的 Dirichlet 不可解反例：孤立边界点无障碍函数
> 考察去心单位圆盘 $\Omega = \mathbb{D} \setminus \{0\}$，其拓扑边界为 $\partial\Omega = \partial\mathbb{D} \cup \{0\}$。指定连续边界数据 $h(e^{i\theta}) \equiv 0$ 与 $h(0) = 1$。尽管 $\Omega$ 有界且 $h$ 在 $\partial\Omega$ 连续，该 Dirichlet 问题却**不存在经典解**。原因在于：对任意 $\varepsilon > 0$，函数 $w_\varepsilon(z) = -\varepsilon\ln|z|$ 在 $\Omega$ 内调和，在 $|z|=1$ 为 $0$ 而在 $z\to 0$ 趋于 $+\infty$。若存在有界调和解 $u$ 满足 $u|_{\partial\mathbb{D}} = 0$，极值原理给出 $|u(z)| \le -\varepsilon\ln|z|$；令 $\varepsilon \to 0^+$ 迫使 $u \equiv 0$，故无法在原点连续取到 $1$（孤立边界点对数容量为零，无法构造障碍函数）。

## 7.4 数值实验：围道留数积分、零点计数与圆盘 Poisson 求解

在数值复分析中，一个值得注意的现象是：**对解析周期函数，等距梯形公式呈指数级收敛**（实数区间上的复合梯形法一般只有 $O(N^{-2})$ 精度，而圆周上解析函数的周期梯形求积因 Fourier 系数指数衰减，误差按 $O(\rho^{-N})$ 迅速降至机器精度）。

——

#### Python / NumPy：复围道指数收敛、辐角原理与 Poisson 核

下方脚本一次性验证本章三大核心定理：(1) 沿圆周 $|z|=2$ 用周期梯形公式计算 $\frac{1}{2\pi i}\oint_{|z|=2} \frac{e^z}{z^2+1}\,\mathrm{d} z = \sin 1$，实测 $N=8,16,32,64$ 的指数级收敛；(2) 对例 7.13 中的超越函数 $h(z)=z^5-4z^2+e^{z/3}+1$ 数值积分辐角原理，验证 $R=1,2$ 处的拓扑零点数；(3) 用 Poisson 核求解正边界数据 $h(\varphi)=2+\cos\varphi+0.5\sin(2\varphi)$ 的圆盘 Dirichlet 问题，同步检验精度与 Harnack 不等式。

```python
import numpy as np

def demo_contour_residue() -> None:
    # 留数定理验证: 沿半径 2 的圆周积分 exp(z)/(z*z+1) 等于 sin(1)
    exact = np.sin(1.0)
    print("--- 1. Contour trapezoidal rule (exponential decay) ---")
    for n in [8, 16, 32, 64]:
        th = 2.0 * np.pi * np.arange(n) / n
        z = 2.0 * np.exp(1j * th)
        # 代换 dz = i z dtheta, 故 (1/(2pi i)) f(z) dz = z f(z) dtheta/(2pi)
        approx = np.mean(z * np.exp(z) / (z**2 + 1.0))
        err = abs(approx - exact)
        print(f"N={n:2d}: approx={approx.real:.15f}, err={err:.3e}")

def demo_argument_principle() -> None:
    # 超越函数 h(z) = z**5 - 4*z**2 + exp(z/3) + 1 的圆盘零点计数
    def h(z):
        return z**5 - 4.0 * z**2 + np.exp(z / 3.0) + 1.0
    def hp(z):
        return 5.0 * z**4 - 8.0 * z + np.exp(z / 3.0) / 3.0

    print("\n--- 2. Argument principle zero counting ---")
    n = 128
    th = 2.0 * np.pi * np.arange(n) / n
    for radius in [1.0, 2.0]:
        z = radius * np.exp(1j * th)
        zeros = np.mean(z * hp(z) / h(z))
        print(f"R={radius:.1f}: Z(h)={zeros.real:.12f} "
              f"(im={zeros.imag:.1e})")

def demo_poisson_harnack() -> None:
    # 圆盘 Dirichlet 问题: h(phi) = 2 + cos(phi) + 0.5 sin(2 phi) > 0
    print("\n--- 3. Disk Poisson integral and Harnack bounds ---")
    m = 128
    phi = 2.0 * np.pi * np.arange(m) / m
    h_vals = 2.0 + np.cos(phi) + 0.5 * np.sin(2.0 * phi)
    u0 = np.mean(h_vals)
    thetas = np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False)
    for r in [0.2, 0.5, 0.8]:
        diff = thetas[:, None] - phi[None, :]
        kernel = (1.0 - r**2) / (1.0 - 2.0 * r * np.cos(diff) + r**2)
        u_num = np.mean(kernel * h_vals[None, :], axis=1)
        u_ex = (2.0 + r * np.cos(thetas)
                + 0.5 * (r**2) * np.sin(2.0 * thetas))
        err = np.max(np.abs(u_num - u_ex))
        lo, hi = (1.0 - r) / (1.0 + r) * u0, (1.0 + r) / (1.0 - r) * u0
        print(f"r={r:.1f}: max_err={err:.2e}, range=[{u_num.min():.3f}, "
              f"{u_num.max():.3f}] in [{lo:.3f}, {hi:.3f}]")

if __name__ == "__main__":
    demo_contour_residue()
    demo_argument_principle()
    demo_poisson_harnack()
```

  **现象解读**：(1) 在围道 $|z|=2$ 上（距最近极点 $\pm i$ 的半径比为 $2:1$），节点数每翻倍一次，误差约按平方级下降：从 $N=8$ 的 $4.00\times 10^{-3}$、$N=16$ 的 $1.28\times 10^{-5}$、$N=32$ 的 $1.96\times 10^{-10}$ 至 $N=64$ 已达机器精度 $1.13\times 10^{-16}$。这正是解析函数周期梯形公式按 $O(2^{-N})$ 几何收敛的直观体现。(2) 辐角原理积分给出 $R=1$ 内零点数 $2.000000000008$、$R=2$ 内零点数 $5.000000000035$，与 Rouché 定理预测完全一致。(3) 对光滑正边值，Poisson 数值积分在 $r=0.2, 0.5$ 达到 $4.44\times 10^{-16}$ 机器误差，在 $r=0.8$ 达 $2.38\times 10^{-12}$，且所有圆周极值严格落于 Harnack 界 $\bigl[\frac{1-r}{1+r}u(0), \frac{1+r}{1-r}u(0)\bigr]$ 之内。

——

> [!NOTE] 多维视角贯通：全纯刚性、拓扑绕数与位势对偶
> - **微分与椭圆视角**：Cauchy–Riemann 方程 $\partial_{\bar{z}} f = 0$ 是最原型的一阶椭圆系统；全纯刚性（一次可微 $\Rightarrow C^\infty$ 与解析性）正是第 16 章椭圆正则性的二维典型情形。
> - **拓扑与计数视角**：Cauchy 定理把积分变成同伦不变量，留数定理与辐角原理把连续积分转化为离散整数绕数（直连卷五第 3 章 de Rham 上同调与卷九第 2 章解析组合学主奇点渐近分析）。
> - **几何与位势视角**：Schwarz 引理揭示双曲圆盘自同构群 $\operatorname{Aut}(\mathbb{D})$，Riemann 映射定理将复平面上所有非空单连通真区域的共形分类收归唯一模型 $\mathbb{D}$，而 Poisson 核与 Perron 方法架起了复分析通向高维调和位势与椭圆 Green 函数的桥梁。

## 本章习题

1. **7.1** **[基础]**
    验证实函数 $u(x, y) = e^x(x\cos y - y\sin y)$ 在全平面 $\mathbb{R}^2$ 上调和，利用 Cauchy–Riemann 方程显式求其全体共轭调和函数 $v(x, y)$，并将所得全纯函数 $f = u + iv$ 写成纯复变量 $z$ 的封闭初等表达式。
2. **7.2** **[基础]**
    利用上半平面半圆围道与 Cauchy 留数定理，严格计算实反常积分
    
$$
\int_{0}^{\infty} \frac{\mathrm{d} x}{1 + x^4},
$$

    并说明为何在圆弧段 $C_R$ 上积分随 $R \to \infty$ 趋于零。
3. **7.3** **[进阶]**
    利用 Rouché 定理严格确定多项式 $p(z) = z^4 - 6z + 3$ 在开单位圆盘 $\{|z| < 1\}$ 与开圆环 $\{1 < |z| < 2\}$ 内各自的零点个数；并进一步证明 $p(z)$ 的全部四个复根均为单根（无重根）。
4. **7.4** **[进阶]**
    **Schwarz–Pick 不变引理**：设 $f : \mathbb{D} \to \mathbb{D}$ 全纯。借助圆盘自同构 $\psi_a(z) = \frac{z-a}{1-\bar{a}z}$ 与 Schwarz 引理，证明对一切 $z \in \mathbb{D}$ 成立
    
$$
\frac{|f'(z)|}{1 - |f(z)|^2} \le \frac{1}{1 - |z|^2},
$$

    且等号在某点 $z_0 \in \mathbb{D}$ 成立当且仅当 $f \in \operatorname{Aut}(\mathbb{D})$（表明全纯自映射在 Poincaré 双曲度规 $\mathrm{d} s = \frac{2|\mathrm{d} z|}{1-|z|^2}$ 下恒为距离不增压缩）。
5. **7.5** **[挑战]**
    **Hadamard 三圆定理**：设 $0 < r_1 < r_2$，函数 $f$ 在包含闭圆环 $A \coloneqq \{z \in \mathbb{C} \mid r_1 \le |z| \le r_2\}$ 的开集 $\Omega$ 上全纯，记 $M(r) \coloneqq \max_{|z|=r} |f(z)|$。证明当 $f$ 在包含 $A$ 的连通分支上不恒为零时，$\ln M(r)$ 是 $\ln r$ 的凸函数，并且对一切情形与任意 $r \in [r_1, r_2]$ 均成立
    
$$
M(r) \le M(r_1)^{1-\theta} M(r_2)^{\theta},
      \qquad \theta \coloneqq \frac{\ln(r/r_1)}{\ln(r_2/r_1)}
$$

    （提示：先对有理数 $p/q \in \mathbb{Q}$ 考察辅助全纯函数 $z^p f(z)^q$ 并应用圆环最大模原理，再由有理数稠密性过渡到实数指数；可比较第 6 章 Riesz–Thorin 插值中的 Hadamard 三线引理）。
6. **7.6** **[编程]**
    编写 Python 脚本完成两项复分析数值实验：(a) 针对方程 $f(z) = e^z - 3z^2 = 0$，先用 Rouché 定理说明其在 $|z| < 1$ 内恰有 $2$ 个零点，再沿 $|z|=1$ 用梯形公式计算零点数 $N$ 与零点幂和 $S_k = \frac{1}{2\pi i}\oint_{|z|=1} z^k \frac{f'(z)}{f(z)}\,\mathrm{d} z$（$k=1,2$），由 Newton 恒等式直接还原二次方程并求出两个零点的数值近似，检验残差 $|f(z_j)|$（Delves–Lyness 围道求根法）；(b) 对不连续阶跃边值 $h(\varphi) = \mathbf{1}_{(0,\pi)}(\varphi)$，用 $M=512$ 节点 Poisson 核计算 $r = 0.5, 0.9, 0.99$ 处的调和延拓，与精确解析解 $u(re^{i\theta}) = \frac{1}{2} + \frac{1}{\pi}\arctan\bigl(\frac{2r\sin\theta}{1-r^2}\bigr)$ 比对并观察近边界层误差增长。
