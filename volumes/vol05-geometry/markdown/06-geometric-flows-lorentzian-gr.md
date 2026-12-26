# 第 6 章 几何流与伪 Riemann 时空导引

> [!TIP] 让度规随曲率演化，并翻转时间维的符号
> 第 5 章在静态、正定的 Riemann 度规下建立了曲率、变分与比较理论。本章沿两个自然方向突破这一框架，触及现代几何分析与理论物理的核心。
>
> 第一个方向是**动态演化**：不再把度规 $g$ 视为固定背景，而是令其按曲率驱动的偏微分方程随时间演化。在变形的二维球面 $S^2$ 或环面 $T^2$ 上，Ricci 流使正曲率区域收缩、负曲率区域扩张，经保面积归一化后，度规最终趋于常曲率几何；在三维球面或 ${\mathbb{RP}}^3$ 上，则可能形成局部“颈缩”奇点，需借助 Perelman 熵与手术加以控制。第二个方向是**符号翻转**：仅将度规矩阵对角线上的一个 $+1$ 改为 $-1$，便从正定 Riemann 空间跃入 Lorentz 时空。单位类时向量构成双叶双曲面，零长度的非零向量构成光锥，未来类时向量满足反向三角不等式，足够短的类时测地段使固有时局部**极大**；而由第二 Bianchi 恒等式自动守恒的 Einstein 张量，则直接把时空曲率与物质能动张量耦合在一起。

## 6.1 Ricci 流、平均曲率流与三维几何化鸟瞰

本节中，$M^n$ 记紧致无边（闭）光滑流形。遵循几何分析中热方程的通行约定，记非正定的粗糙联络 Laplace 算子为 $\Delta \coloneqq g^{ij}\nabla^2_{i,j} = -\nabla^*\nabla$；作用于函数（$0$-形式）时，它化为分析型 Laplace–Beltrami 算子 $\Delta f = \operatorname{div}(\operatorname{grad} f)$，恰与第 17–20 章中正半定的 Hodge–Laplacian $\Delta_H = \mathrm{d}\mathrm{d}^* + \mathrm{d}^*\mathrm{d}$ 相差一个负号，从而标准热方程写作 $\partial_t u = \Delta u$。需要区分的是，对 $k \ge 1$ 阶微分形式，由第 5 章定理 5.23 的 Bochner–Weitzenböck 公式，$\Delta_H$ 与 $-\Delta = \nabla^*\nabla$ 之间还相差一个零阶曲率项。

### 6.1.1 Ricci 流方程、特殊解与孤立子

> [!NOTE] 定义 6.1（Ricci 流）
> 称光滑单参数 Riemann 度规族 $g(t)$（$t \in [0, T)$）满足**Ricci 流**（Ricci flow）方程，若
>
> $$
> \frac{\partial g}{\partial t} = -2\operatorname{Ric}(g). \tag{6.1}
> $$
>
> 在调和坐标系下可验证 $R_{ij} = -\frac{1}{2}g^{k\ell}\partial_k\partial_\ell g_{ij} + \text{低阶项}$，故 (6.1) 直观上可视为度规张量自身的非线性热方程。

Ricci 流具有**抛物标度不变性**：若 $g(t)$ 是 $[0, T]$ 上的 Ricci 流，$\lambda > 0$ 为常数，则 $\hat g(x, t) \coloneqq \lambda g(x, t/\lambda)$ 也是 $[0, \lambda T]$ 上的 Ricci 流，因为 $\operatorname{Ric}(\lambda g) = \operatorname{Ric}(g)$。

#### 例 6.2（Einstein 流形与 Ricci 孤立子）

1. **Einstein 均匀缩放解**：若初始度规满足 $\operatorname{Ric}(g_0) = \lambda g_0$（$\lambda \in {\mathbb{R}}$ 常数），则
  
$$
g(t) = (1 - 2\lambda t) g_0
$$

  是 (6.1) 的显式解。特别地，对 $n \ge 2$，单位圆球 $(S^n, g_0)$（或 ${\mathbb{RP}}^n$）满足 $\operatorname{Ric}(g_0) = (n - 1)g_0$，故
  
$$
g(t) = \big(1 - 2(n - 1)t\big) g_0
$$

  保持圆球形状并在有限**灭绝时间** $T = \frac{1}{2(n - 1)}$ 缩为一点；$n$ 维常负曲率双曲流形满足 $\operatorname{Ric}(g_0) = -(n - 1)g_0$，则 $g(t) = (1 + 2(n - 1)t) g_0$ 对所有 $t \ge 0$ 永存并均匀扩张。
2. **梯度 Ricci 孤立子**：一般地，若存在光滑函数 $f : M \to {\mathbb{R}}$ 与常数 $\lambda \in {\mathbb{R}}$ 满足
  
$$
\operatorname{Ric}(g_0) + \operatorname{Hess}_{g_0}(f) = \lambda g_0, \tag{6.2}
$$

  则称 $(M, g_0, f)$ 为**梯度 Ricci 孤立子**（$\lambda > 0, =0, <0$ 分别称收缩、稳态、扩张孤立子）。置 $\sigma(t) = 1 - 2\lambda t$ 并积分时变向量场 $X(t) = \sigma(t)^{-1}\operatorname{grad}_{g_0} f$ 得微分同胚族 $\psi_t$（$\psi_0 = \mathrm{id}$），利用 $\mathcal{L}_{\operatorname{grad} f} g_0 = 2\operatorname{Hess}_{g_0}(f)$ 直接求导可知 $\hat g(t) \coloneqq \sigma(t)\psi_t^* g_0$ 恰为 Ricci 流。除平坦 ${\mathbb{R}}^n$ 上的 Gauss 孤立子 $f(x) = \frac{\lambda}{2}|x|^2$ 外，二维重要稳态孤立子为**Hamilton 雪茄孤立子**：$({\mathbb{R}}^2, g_0)$ 配 $g_0 = (1 + x^2 + y^2)^{-1}(\mathrm{d} x^2 + \mathrm{d} y^2) = \mathrm{d} s^2 + \tanh^2 s\,\mathrm{d}\theta^2$，其 Gauss 曲率 $K = 2\operatorname{sech}^2 s$，势函数 $f = -2\ln\cosh s$（见习题 6.1）。

### 6.1.2 微分同胚不变性与 DeTurck 技巧

Ricci 张量在微分同胚群 $\operatorname{Diff}(M)$ 作用下自然等变：$\operatorname{Ric}(\varphi^* g) = \varphi^* \operatorname{Ric}(g)$。这一几何对称性导致方程 (6.1) **并非严格抛物**。记非线性算子 $Q(g) \coloneqq -2\operatorname{Ric}(g)$，沿变分 $\partial_t g = h \in \Gamma(\operatorname{Sym}^2 T^* M)$，由 Palatini 变分公式 $\delta R_{ij} = \nabla_k(\delta\Gamma^k_{ij}) - \nabla_j(\delta\Gamma^k_{ik})$ 与 $\delta\Gamma^k_{ij} = \frac{1}{2}g^{k\ell}(\nabla_i h_{j\ell} + \nabla_j h_{i\ell} - \nabla_\ell h_{ij})$ 展开并交换协变导数，得线性化算子：

$$
DQ(g)h = \Delta_L h + \mathcal{L}_{(\delta_G h)^\sharp} g, \tag{6.3}
$$

其中 $\Delta_L h = \Delta h + \text{零阶曲率项}$ 为 Lichnerowicz Laplace 算子，而 Bianchi 规范算子定义为

$$
(\delta_G h)_\ell \coloneqq -(\operatorname{div} h)_\ell + \frac{1}{2}\nabla_\ell(\operatorname{tr}_g h)
= -g^{ij}\nabla_i h_{j\ell} + \frac{1}{2}\nabla_\ell(g^{ij}h_{ij}).
$$

对任意非零余切向量 $\xi \in T_x^* M$，按主象征定义 $\sigma(L)(x, \xi)h = \lim_{s\to\infty} s^{-2} e^{-s\varphi} L(e^{s\varphi} h)$（$\mathrm{d}\varphi(x) = \xi$）逐项计算 (6.3)，得到

$$
\begin{aligned}
\sigma(DQ(g))(x, \xi)h &= |\xi|^2 h - \xi \otimes h(\xi^\sharp, \cdot) - h(\xi^\sharp, \cdot) \otimes \xi \\
&\quad + (\xi \otimes \xi)\operatorname{tr}_g h.
\end{aligned} \tag{6.4}
$$

令 $h = \xi \otimes \xi \neq 0$，则 $h(\xi^\sharp, \cdot) = |\xi|^2 \xi$ 且 $\operatorname{tr}_g h = |\xi|^2$，代入 (6.4) 立得

$$
\sigma(DQ(g))(x, \xi)(\xi \otimes \xi) = |\xi|^2(1 - 1 - 1 + 1)\,\xi \otimes \xi = 0.
$$

更一般地，形如 $\xi \otimes \omega + \omega \otimes \xi$ 的纯规范模式皆落入主象征核中，故标准抛物方程存在性定理无法直接套用。

> [!IMPORTANT] 定理 6.3（Ricci 流短时存在唯一性（DeTurck 技巧））
> 设 $(M^n, g_0)$ 为闭光滑 Riemann 流形，则存在 $\varepsilon > 0$ 与光滑度规族 $g(t)$（$t \in [0, \varepsilon]$）满足 Ricci 流方程 (6.1) 及初值 $g(0) = g_0$，且在任意给定存在区间上解唯一。

**证明.** 固定光滑背景度规 $\bar g$（例如取 $\bar g = g_0$），其 Christoffel 符号记为 $\bar\Gamma^k_{ij}$。因两个联络之差是张量，对任意度规 $\tilde g$ 可定义全局光滑向量场 $W = W(\tilde g) \in {\mathfrak{X}}(M)$：

$$
W^k \coloneqq \tilde g^{ij}\big(\tilde\Gamma^k_{ij} - \bar\Gamma^k_{ij}\big). \tag{6.5}
$$

考虑修正后的**Ricci–DeTurck 流**方程：

$$
\frac{\partial\tilde g}{\partial t} = P(\tilde g) \coloneqq -2\operatorname{Ric}(\tilde g) + \mathcal{L}_{W(\tilde g)} \tilde g, \qquad \tilde g(0) = g_0. \tag{6.6}
$$

**第一步：严格抛物性与短时存在性。**沿变分 $\partial_t \tilde g = h$ 对 (6.5) 线性化，注意到 $\bar\Gamma$ 固定，含 $h$ 一阶导数的最高阶项恰好来自 $\tilde g^{ij}\delta\tilde\Gamma^k_{ij}$：

$$
(\delta W)^k = \tilde g^{k\ell}\left(\tilde g^{ij}\tilde\nabla_i h_{j\ell} - \frac{1}{2}\tilde\nabla_\ell(\operatorname{tr}_{\tilde g} h)\right) + \text{零阶项}
= -(\delta_G h)^{\sharp k} + \text{零阶项}.
$$

对 $\mathcal{L}_W \tilde g$ 线性化，最高二阶导数项为 $\mathcal{L}_{\delta W}\tilde g = -\mathcal{L}_{(\delta_G h)^\sharp}\tilde g + \text{低阶项}$，恰好与 (6.3) 中的规范项精确抵消。于是

$$
DP(\tilde g)h = \Delta h + \text{低阶项}, \qquad \sigma(DP(\tilde g))(x, \xi)h = |\xi|^2 h.
$$

对一切 $\xi \neq 0$ 与 $h \neq 0$ 有 $\langle \sigma(DP)(x, \xi)h, h \rangle = |\xi|^2 |h|^2 > 0$，故 (6.6) 是严格抛物拟线性系统。由闭流形上严格抛物方程的标准短时存在唯一性定理，存在 $\varepsilon > 0$ 与光滑解 $\tilde g(t)$（$t \in [0, \varepsilon]$）。

**第二步：拉回还原 Ricci 流。**在闭流形 $M$ 上求解含时 ODE：

$$
\frac{\partial \psi_t}{\partial t}(x) = -W(\tilde g(t))(\psi_t(x)), \qquad \psi_0 = \mathrm{id}_M,
$$

得到光滑单参数微分同胚族 $\psi_t : M \to M$（$t \in [0, \varepsilon]$）。定义拉回度规 $g(t) \coloneqq \psi_t^* \tilde g(t)$，则 $g(0) = g_0$ 且

$$
\begin{aligned}
\frac{\partial g}{\partial t}
&= \psi_t^*\!\left(\frac{\partial\tilde g}{\partial t} + \mathcal{L}_{-W(\tilde g)} \tilde g\right) \\
&= \psi_t^*\big(-2\operatorname{Ric}(\tilde g) + \mathcal{L}_W \tilde g - \mathcal{L}_W \tilde g\big) \\
&= -2\psi_t^*(\operatorname{Ric}(\tilde g)) = -2\operatorname{Ric}(g),
\end{aligned}
$$

故 $g(t)$ 即所求 Ricci 流。

**唯一性机制。**向量场 $-W(\tilde g)$ 恰为恒等映射 $(M, \tilde g) \to (M, \bar g)$ 的张力场。给定两个初值相同的 Ricci 流 $g_1(t), g_2(t)$，分别求解严格抛物的调和映射热流 $\partial_t \psi_i = \tau_{g_i(t), \bar g}(\psi_i)$（$\psi_i(0) = \mathrm{id}$），则推前度规 $(\psi_i)_* g_i(t)$ 均以 $g_0$ 为初值满足严格抛物方程 (6.6)，由抛物唯一性必重合，进而 $\psi_1 = \psi_2$ 且 $g_1 = g_2$。 $\blacksquare$

### 6.1.3 标量曲率演化、Perelman 熵与平均曲率流

> [!IMPORTANT] 命题 6.4（标量曲率演化与正标量曲率保持）
> 沿闭流形 $M^n$ 上的 Ricci 流 $\partial_t g = -2\operatorname{Ric}$，标量曲率满足反应-扩散方程
>
> $$
> \frac{\partial \operatorname{Scal}}{\partial t} = \Delta \operatorname{Scal} + 2|\operatorname{Ric}|^2. \tag{6.7}
> $$
>
> 特别地，若初始度规满足 $\operatorname{Scal}(g_0) \ge c > 0$，则在整个存在区间 $[0, T)$ 内恒有 $\operatorname{Scal}(g(t)) \ge \frac{c}{1 - \frac{2c}{n}t} > 0$，且最大存在时间满足 $T \le \frac{n}{2c}$。

**证明.** 对 $\operatorname{Scal} = g^{ij} R_{ij}$ 沿 $h = \partial_t g = -2\operatorname{Ric}$ 求变分，利用 $\partial_t g^{ij} = -h^{ij} = 2 R^{ij}$ 及 Palatini 公式缩并 $g^{ij}\delta R_{ij} = \operatorname{div}(\operatorname{div} h) - \Delta(\operatorname{tr}_g h)$：

$$
\partial_t \operatorname{Scal} = 2 R^{ij} R_{ij} + \operatorname{div}(\operatorname{div}(-2\operatorname{Ric})) - \Delta(\operatorname{tr}_g(-2\operatorname{Ric})).
$$

由缩并第二 Bianchi 恒等式（详见定理 6.15）知 $\operatorname{div}(\operatorname{Ric}) = \frac{1}{2}\mathrm{d}\operatorname{Scal}$，故 $\operatorname{div}(\operatorname{div}(-2\operatorname{Ric})) = -\Delta\operatorname{Scal}$；又 $\operatorname{tr}_g(-2\operatorname{Ric}) = -2\operatorname{Scal}$，从而

$$
\partial_t \operatorname{Scal} = 2|\operatorname{Ric}|^2 - \Delta\operatorname{Scal} + 2\Delta\operatorname{Scal} = \Delta\operatorname{Scal} + 2|\operatorname{Ric}|^2.
$$

再由矩阵 Cauchy–Schwarz 不等式 $|\operatorname{Ric}|^2 \ge \frac{1}{n}\operatorname{Scal}^2$，得 $\partial_t\operatorname{Scal} \ge \Delta\operatorname{Scal} + \frac{2}{n}\operatorname{Scal}^2$。在任意时刻 $t$ 的空间极小值点处 $\Delta\operatorname{Scal} \ge 0$，由抛物极值原理可将 $\operatorname{Scal}_{\min}(t)$ 与常微分方程 $\dot y = \frac{2}{n}y^2$（$y(0) = c$）的解 $y(t) = \frac{c}{1 - \frac{2c}{n}t}$ 比较，立得 $\operatorname{Scal}(x, t) \ge y(t) > 0$ 且 $T \le \frac{n}{2c}$。 $\blacksquare$

当 $n = 2$ 时，$\operatorname{Ric} = K g$，$\operatorname{Scal} = 2K$。引入保面积的**归一化二维 Ricci 流** $\partial_t g = 2(\bar K - K)g$（其中 $\bar K = \frac{2\pi\chi(M)}{\operatorname{Area}(M)}$ 为平均 Gauss 曲率），度规保持共形类 $g(t) = e^{2u(t)} g_0$，曲率趋向常数 $\bar K$，从而给出了闭连通曲面**单值化定理**的几何分析证明。其常曲率模型由 Euler 示性数的符号决定，万有覆叠在适当缩放后分别为 $S^2$、${\mathbb{R}}^2$ 或 ${\mathbb{H}}^2$。

在三维（$n = 3$）中，Hamilton 证明了闭流形若存在 $\operatorname{Ric} > 0$ 的度规，则归一化 Ricci 流收敛至常正截面曲率度规（球空间形式）；但对一般三维流形，横截面 $S^2$ 的正曲率会驱动局部**颈缩奇点**（neck pinch，放缩极限形如 $S^2 \times {\mathbb{R}}$）。分析奇点的关键瓶颈在于排除有限时间内局部体积相对曲率尺度发生塌缩（例如出现雪茄孤立子乘 ${\mathbb{R}}$ 的爆破极限）。Perelman 引入了两个单调泛函，将 Ricci 流纳入梯度流框架并解决了非局部塌缩问题。

> [!IMPORTANT] 定理 6.5（Perelman $\mathcal{F}$-泛函与 $\mathcal{W}$-熵单调性）
> 在闭流形 $M^n$ 上定义 Perelman $\mathcal{F}$-泛函与 $\mathcal{W}$-熵泛函：
>
> $$
> \begin{align*}
> \mathcal{F}(g, f) &\coloneqq \int_M (\operatorname{Scal} + |\nabla f|^2) e^{-f}\,\mathrm{d} V_g, \tag{6.8}\\
> \mathcal{W}(g, f, \tau) &\coloneqq \int_M \big[\tau(\operatorname{Scal} + |\nabla f|^2) + f - n\big] u\,\mathrm{d} V_g, \tag{6.9}
> \end{align*}
> $$
>
> 其中 $\tau > 0$ 为尺度参数，$u \coloneqq (4\pi\tau)^{-n/2} e^{-f}$ 满足概率归一化 $\int_M u\,\mathrm{d} V_g = 1$。
>
> 1. 若 $(g, f, \tau)$ 沿耦合系统（其中 $u$ 满足共轭热方程 $-\partial_t u - \Delta u + \operatorname{Scal}\, u = 0$）演化：
>
> $$
> \frac{\partial g}{\partial t} = -2\operatorname{Ric}, \qquad
>   \frac{\mathrm{d}\tau}{\mathrm{d} t} = -1, \qquad
>   \frac{\partial f}{\partial t} = -\Delta f + |\nabla f|^2 - \operatorname{Scal} + \frac{n}{2\tau},
> $$
>
>   则归一化 $\int_M u\,\mathrm{d} V_g = 1$ 守恒，且 $\mathcal{W}$-熵单调递增：
>
> $$
> \frac{\mathrm{d}}{\mathrm{d} t}\mathcal{W}(g, f, \tau)
>   = 2\tau \int_M \left|\operatorname{Ric} + \operatorname{Hess}(f) - \frac{g}{2\tau}\right|^2 u\,\mathrm{d} V_g \ge 0, \tag{6.10}
> $$
>
>   等号仅在收缩梯度 Ricci 孤立子上成立。类似地，沿修正 Ricci 流 $\partial_t g = -2(\operatorname{Ric} + \operatorname{Hess} f)$、$\partial_t f = -\Delta f - \operatorname{Scal}$（逐点保持测度 $\mathrm{d} m = e^{-f}\mathrm{d} V_g$ 不变），或经 $\nabla f$ 的流拉回至标准 Ricci 流 $\partial_t g = -2\operatorname{Ric}$ 与 $\partial_t f = -\Delta f + |\nabla f|^2 - \operatorname{Scal}$（$e^{-f}$ 满足共轭热方程，总积分 $\int_M e^{-f}\mathrm{d} V_g$ 守恒），均有 $\frac{\mathrm{d}}{\mathrm{d} t}\mathcal{F} = 2\int_M |\operatorname{Ric} + \operatorname{Hess} f|^2 e^{-f}\,\mathrm{d} V_g \ge 0$。
> 2. 泛函具有标度不变性 $\mathcal{W}(g, f, \tau) = \mathcal{W}(\tau^{-1} g, f, 1)$；在欧氏空间 ${\mathbb{R}}^n$ 上，对满足归一化与有限梯度能量条件的光滑函数 $f$，由 Gross 对数 Sobolev 不等式知 $\mathcal{W}(g_{\mathrm{Euc}}, f, \tau) \ge 0$（见习题 6.5）。
> 3. **非局部塌缩定理**：设 $g(t)$（$t \in [0, T)$，$T < \infty$）为闭流形上的 Ricci 流，$\rho > 0$。则存在仅依赖 $g(0)$、$T$ 与 $\rho$ 的常数 $\kappa > 0$，使对任意 $t \in [0, T)$、$x \in M$ 及 $0 < r \le \rho$，只要在 $B_t(x, r)$ 内曲率满足 $|\operatorname{Riem}| \le r^{-2}$，便有体积下界 $\operatorname{Vol}_{g(t)}(B_t(x, r)) \ge \kappa r^n$（尺度上界 $\rho$ 不可去：静态平坦环面上 $r \to \infty$ 即为反例）。

借助 $\mathcal{W}$-熵单调性与非局部塌缩定理，Perelman 建立了**典范邻域定理**：闭可定向三维流形上的 Ricci 流在有限时间奇点附近的高曲率点必落入三类标准局部或整体几何结构之一，即近似于 $S^2 \times (-\varepsilon^{-1}, \varepsilon^{-1})$ 的 $\varepsilon$-颈、微分同胚于 $B^3$ 或 ${\mathbb{RP}}^3 \setminus \overline{B^3}$ 的 $\varepsilon$-帽，以及整体具有正截面曲率并微分同胚于球面空间形式 $S^3/\Gamma$ 的闭连通分支——后者称为 $C$-分支，正对应例 6.2(1) 中 $S^3$ 或 ${\mathbb{RP}}^3$ 式的整体收缩灭绝。由此可在奇点形成前实施拓扑**带手术 Ricci 流**：直接移除整体灭绝的闭正曲率分支，并沿 $S^2$ 细颈切开后用两个标准三维球帽封口，继续演化。任意有限时间内仅需有限次手术。结合长期演化的厚薄分解与薄部的塌缩分析，便可确定素分解与 JSJ 环面分解所得各块的几何结构，完成了第 13 章将进一步讨论的 Thurston 三维几何化纲领（含 Poincaré 猜想）。

> **注 6.6（外蕴对应：平均曲率流）**：
与内蕴 Ricci 流平行的经典外蕴几何流是**平均曲率流**（mean curvature flow，MCF）：对欧氏空间中的超曲面族 $F_t : M^m \to {\mathbb{R}}^{m+1}$，令其沿第 5 章定义的平均曲率向量演化：

$$
\frac{\partial F}{\partial t} = H\nu,
$$

其中 $H\nu = \operatorname{tr}_g \mathrm{I\!I}$（取内法向 $\nu$ 时凸超曲面 $H > 0$）。由面积第一变分公式知 $\frac{\mathrm{d}}{\mathrm{d} t}\operatorname{Area}(F_t) = -\int_{M_t} H^2\,\mathrm{d}\mu_t \le 0$，故 MCF 恰好是面积泛函的 $L^2$-负梯度流。半径为 $R(t)$ 的球面满足 $\dot R = -m/R$，显式收缩为 $R(t) = \sqrt{R_0^2 - 2mt}$ 并在 $T = R_0^2/(2m)$ 灭绝。仿照 Perelman 熵的角色，MCF 拥有**Huisken 单调性公式**：对反向热核 $\Phi_{(x_0,t_0)}(x,t) = (4\pi(t_0-t))^{-m/2}\exp\!\big(-\frac{|x-x_0|^2}{4(t_0-t)}\big)$，成立

$$
\frac{\mathrm{d}}{\mathrm{d} t}\int_{M_t} \Phi_{(x_0,t_0)}\,\mathrm{d}\mu_t
= -\int_{M_t} \left|H\nu + \frac{(x - x_0)^\perp}{2(t_0 - t)}\right|^2 \Phi_{(x_0,t_0)}\,\mathrm{d}\mu_t \le 0,
$$

其零点恰好刻画了自相似收缩子。

### 6.1.4 Yamabe 问题与 Brendle–Schoen 微分球面定理

在二维曲面上，归一化 Ricci 流把任意度规在共形类内演变为常 Gauss 曲率度规。当维数 $n \ge 3$ 时，这一几何均匀化问题自然分化为两条深刻主线：固定共形类寻找常标量曲率度规的**Yamabe 问题**，以及高维正曲率夹紧流形沿 Ricci 流演变为圆球面的**微分球面定理**。

> [!IMPORTANT] 定理 6.7（Yamabe 问题与 Yamabe–Trudinger–Aubin–Schoen 解决）
> 设 $(M^n, g)$（$n \ge 3$）为闭连通 Riemann 流形。作共形变换 $\tilde g = u^{\frac{4}{n-2}} g$（$u \in C^\infty(M),\, u > 0$），则新度规的标量曲率为常数 $\lambda \in {\mathbb{R}}$ 当且仅当 $u$ 满足临界半线性椭圆方程（**Yamabe 方程**）：
>
> $$
> L_g u \coloneqq -\frac{4(n - 1)}{n - 2}\Delta_g u + \operatorname{Scal}_g\, u = \lambda\, u^{\frac{n+2}{n-2}}, \tag{6.11}
> $$
>
> 其中 $L_g$ 称为**共形 Laplace 算子**。定义**Yamabe 泛函**与共形不变量**Yamabe 常数**（记临界 Sobolev 指数 $p^* \coloneqq \frac{2n}{n-2}$）：
>
> $$
> \begin{aligned}
> Q(u) &\coloneqq \frac{\displaystyle\int_M \Bigl(\frac{4(n-1)}{n-2}|\nabla_g u|^2 + \operatorname{Scal}_g\, u^2\Bigr)\,\mathrm{d} V_g}{\Bigl(\displaystyle\int_M |u|^{p^*}\,\mathrm{d} V_g\Bigr)^{2/p^*}}, \\
>   Y(M, [g]) &\coloneqq \inf_{u \in C^\infty(M)\setminus\{0\}} Q(u).
> \end{aligned}
> $$
>
> 则任意闭流形 $(M^n, g)$（$n \ge 3$）的共形类 $[g]$ 中总存在光滑度规 $\tilde g \in [g]$ 达到下确界 $Y(M, [g])$，因而具有常标量曲率。

方程 (6.11) 的核心分析困难在于指数 $p^* = \frac{2n}{n-2}$ 恰为 Sobolev 嵌入 $H^1(M) \hookrightarrow L^{p^*}(M)$ 丧失紧性的临界值（能量可能集中为球面“气泡”）。该问题的完整解决历经四个阶段：(1) Trudinger 证明了 $Y(M,[g]) \le 0$ 情形并确立一般紧性判据——只要严格不等式 $Y(M,[g]) < Y(S^n, [g_{\mathrm{round}}])$ 成立，极小化列便不发生冒泡从而存在光滑解；(2) Aubin 在 $n \ge 6$ 且 $(M, g)$ 非局部共形平坦时，利用第 4.2 节 Weyl 张量 $|W|^2 > 0$ 构造局部集中测试函数证得 $Y(M,[g]) < Y(S^n)$；(3) Schoen 在剩余情形（$n = 3, 4, 5$ 或局部共形平坦而非共形球面）利用 $L_g$ 的 Green 函数将流形共形展开为渐近平坦空间，并借助广义相对论的**正质量定理**（ADM 质量严格为正）最终证明严格不等式 $Y(M,[g]) < Y(S^n)$。此外，在共形类内演化的**Yamabe 流** $\partial_t g = (\bar{\operatorname{Scal}} - \operatorname{Scal})g$ 亦提供了求解式 (6.11) 的抛物演化路径。

另一方面，Ricci 流在维数 $n \ge 4$ 同样取得了突破经典拓扑比较方法的微分刚性成果。

> [!IMPORTANT] 定理 6.8（Brendle–Schoen $1/4$-夹紧微分球面定理）
> 设 $(M^n, g)$（$n \ge 4$）为闭连通 Riemann 流形，且在每一点 $p \in M$ 处满足**严格逐点 $1/4$-夹紧条件**：对 $T_p M$ 中任意两个二维切平面 $\pi_1, \pi_2$，均有
>
> $$
> 0 < \frac{1}{4} K_p(\pi_2) < K_p(\pi_1)
> $$
>
> （即在每点处 $K_{\min}>K_{\max}/4>0$）。
> 则归一化 Ricci 流从 $g$ 出发对所有时间 $t \ge 0$ 存在，并光滑指数收敛于常正截面曲率度规。特别地，$M$ **微分同胚**于球面空间形式 $S^n/\Gamma$；若 $M$ 单连通，则 $M$ 微分同胚于标准球面 $S^n$。

经典的 Berger–Klingenberg 球面定理假定 $M^n$ 紧致且**单连通**，在整体严格 $1/4$-夹紧条件下仅通过比较几何证得 $M$ 与 $S^n$ *同胚*，无法排除 Milnor 怪球等异种光滑结构。Brendle 与 Schoen 证明：严格逐点 $1/4$-夹紧蕴含乘积 $M \times {\mathbb{R}}^2$ 具有**非负迷向曲率**，即弱 PIC2 条件——由于平坦因子 ${\mathbb{R}}^2$ 的曲率分量为零，形如 $\operatorname{span}_{\mathbb{C}}\{e_1+ie_2, v_1+iv_2\}$ 的迷向平面曲率恒为零，乘积空间不可能处处严格为正；更精确地，在 $T_p M$ 上成立**严格 PIC2 条件**：对任意标准正交 $4$-标架 $\{e_1,e_2,e_3,e_4\} \subset T_p M$ 与 $\lambda, \mu \in [0, 1]$，复化曲率均满足 $\langle R(e_1+i\lambda e_2, e_3+i\mu e_4)(e_3-i\mu e_4), e_1-i\lambda e_2 \rangle > 0$。这一代数曲率锥条件在 Hamilton 张量极值原理下沿 Ricci 流严格保持不变，迫使曲率夹紧比不断改善并最终流向常曲率圆球面，从而确立了微分同胚刚性。夹紧常数 $1/4$ 不可放宽：配备 Fubini–Study 度规的复射影空间 ${\mathbb{CP}}^m$（$m \ge 2$）截面曲率落于闭区间 $[1, 4]$，但与球面并不同胚。

## 6.2 伪 Riemann 流形与 Lorentz 因果结构

从本节起转向不定号度规几何，建立相对论时空的数学基础。

### 6.2.1 伪 Riemann 度规、光锥与因果关系

> [!NOTE] 定义 6.9（伪 Riemann 与 Lorentz 流形）
> 流形 $M^n$ 上的**伪 Riemann 度规**（pseudo-Riemannian metric）是处处光滑、对称且**非退化**的 $(0,2)$-张量场 $g$。在连通流形上，$g_p$ 的负特征值个数 $p$（**指标**）为常数，记号差为 $(p, q)$（$p + q = n$）。当号差为 $(1, n - 1)$，即局部标准正交基下度规矩阵为 $\eta = \operatorname{diag}(-1, +1, \dots, +1)$ 时，称 $(M^n, g)$ 为**Lorentz 流形**（Lorentzian manifold）；四维连通时间可定向 Lorentz 流形称为**时空**（spacetime）。

由于 Koszul 公式的推导仅需度规对称且非退化（无须正定性），**Riemann 几何基本定理对任意伪 Riemann 流形原样成立**：存在唯一无挠且度规相容的 Levi-Civita 联络 $\nabla$；由此曲率张量 $R$、截面曲率（对非退化二维平面）、Ricci 张量 $\operatorname{Ric}$、标量曲率 $\operatorname{Scal}$ 以及测地线方程 $D_\lambda \dot\gamma = 0$ 与第二 Bianchi 恒等式均照常定义并成立。

> [!NOTE] 定义 6.10（因果分类、时间定向与因果未来）
> 设 $(M^n, g)$ 为号差 $(-, +, \dots, +)$ 的 Lorentz 流形，$p \in M$。
>
> 1. 非零切向量 $v \in T_p M$ 按 $g_p(v, v)$ 的符号分为三类：
>
> $$
> g_p(v, v) \begin{cases}
>   < 0, & \text{类时（timelike）}, \\
>   = 0, & \text{类光 / 零性（null / lightlike）}, \\
>   > 0, & \text{类空（spacelike）}
>   \end{cases}
> $$
>
>   （零向量通常归入类空）。全体类光向量构成 $T_p M$ 中的双叶**光锥**（light cone），将类时向量集分成两个不交凸开锥。
> 2. 若 $M$ 上存在全局光滑且处处类时的向量场 $T \in {\mathfrak{X}}(M)$，称 $(M, g)$ **时间可定向**（time-orientable）。选定 $T$ 后，称类时或类光向量 $v$ **未来定向**（future-directed），若 $g(v, T) < 0$；若 $g(v, T) > 0$ 则称过去定向。
> 3. 定义事件 $p \in M$ 的**时序未来** $I^+(p)$ 为所有从 $p$ 出发可由分段光滑未来定向**类时**曲线到达的点集（恒为开集）；定义**因果未来** $J^+(p)$ 为由分段光滑未来定向**因果**（类时或类光）曲线到达的点集（含 $p$ 自身）。对偶定义过去集合 $I^-(p), J^-(p)$。

最基本的平直模型是**Minkowski 时空** ${\mathbb{R}}^{1,3} = ({\mathbb{R}}^4, \eta)$，度规为

$$
\mathrm{d} s^2 = \eta_{\mu\nu}\,\mathrm{d} x^\mu \mathrm{d} x^\nu = -(\mathrm{d} x^0)^2 + (\mathrm{d} x^1)^2 + (\mathrm{d} x^2)^2 + (\mathrm{d} x^3)^2
$$

（取光速 $c = 1$，$x^0 = t$）。保持 $\eta$ 不变的线性变换构成**Lorentz 群**

$$
\mathrm{O}(1, 3) \coloneqq \{\Lambda \in \mathrm{GL}(4, {\mathbb{R}}) : \Lambda^\top \eta \Lambda = \eta\}.
$$

因 $\det\Lambda = \pm 1$ 且 $(\Lambda^0{}_0)^2 = 1 + \sum_{i=1}^3 (\Lambda^i{}_0)^2 \ge 1$（故 $\Lambda^0{}_0 \ge 1$ 或 $\le -1$），$\mathrm{O}(1, 3)$ 有四个连通分支，其中保持空间定向与时间定向的单位分支为固有正时 Lorentz 群 $\mathrm{SO}^+(1, 3)$，全 Lorentz 群与平移群生成的半直积 ${\mathbb{R}}^{1,3} \rtimes \mathrm{O}(1, 3)$ 即 Poincaré 群。

### 6.2.2 固有时极大化与双生子佯谬

对光滑类时曲线 $\gamma : [a, b] \to M$，定义沿该世界线流逝的**固有时**（proper time）为

$$
\tau(\gamma) \coloneqq \int_a^b \sqrt{-g(\dot\gamma(\lambda), \dot\gamma(\lambda))}\,\mathrm{d}\lambda.
$$

对未来定向类时向量 $u$，记其 Lorentz 模长 $|u|_L \coloneqq \sqrt{-g(u, u)} > 0$。与欧氏空间相反，Lorentz 几何服从**反向 Cauchy–Schwarz 不等式**（证明见习题 6.2）：对任意两个未来定向类时向量 $u, v \in T_p M$，

$$
-g(u, v) \ge |u|_L |v|_L, \qquad |u + v|_L \ge |u|_L + |v|_L, \tag{6.12}
$$

等号成立当且仅当 $u, v$ 正比例共线。这一符号翻转带来深刻的变分后果。

> [!IMPORTANT] 定理 6.11（类时测地线局部极大化固有时）
> 在时间定向 Lorentz 流形 $(M, g)$ 的法凸邻域 $U$ 内，若 $q$ 可由 $U$ 内的未来定向类时曲线从 $p$ 到达，则连接 $p$ 到 $q$ 的唯一未来定向类时测地线 $\gamma_0 \subset U$ **极大化**一切位于 $U$ 内连接 $p$ 到 $q$ 的分段光滑未来定向类时曲线的固有时，且等号成立当且仅当该曲线在保定向重参数化意义下与 $\gamma_0$ 重合。

**证明.** 在 $U$ 内取以 $p$ 为中心的法坐标，记 $C$ 为法坐标中未来类时锥对应的区域。由 Lorentz 版 Gauss 引理（其证明仅依赖联络的无挠性与度规相容性，与第 5.2 节的 Gauss 引理完全相同），函数 $r(\exp_p(w)) \coloneqq \sqrt{-g_p(w, w)}$ 在 $C$ 上光滑，且向量场 $N \coloneqq -\operatorname{grad} r$ 恰为沿径向测地线的单位未来定向切向量场，满足 $g(N, N) = -1$ 且 $g(\dot c, N) = -\mathrm{d} r(\dot c)$。

任取 $U$ 内从 $p$ 到 $q$ 的分段光滑未来定向类时曲线 $c : [0, 1] \to U$。因 $\dot c(0)$ 未来定向类时，$c$ 从 $p$ 出发即进入 $C$。只要 $c$ 留在 $C$ 内，$\dot c$ 与 $N$ 均未来定向类时，应用反向 Cauchy–Schwarz 不等式 (6.12)：

$$
\frac{\mathrm{d}}{\mathrm{d}\lambda} r(c(\lambda)) = -g(\dot c(\lambda), N) \ge |\dot c(\lambda)|_L \cdot |N|_L = |\dot c(\lambda)|_L.
$$

故 $r$ 沿 $c$ 严格递增。因 $r$ 在 $C$ 的相对边界上连续趋于零，$c$ 不可能离开 $C$。于是 $q=\exp_p(Tv)$，其中 $|v|_L=1$、$T=r(q)$。沿 $c$ 积分并与径向测地线 $\gamma_0(t)=\exp_p(tv)$（$0\le t\le T$）比较，即得

$$
\tau(c) = \int_0^1 |\dot c(\lambda)|_L\,\mathrm{d}\lambda \le r(q) - r(p) = T = \tau(\gamma_0).
$$

等号成立当且仅当 $\dot c$ 处处正比例于 $N$，即 $c$ 重参数化后必与测地线 $\gamma_0$ 重合。 $\blacksquare$

在 Minkowski 时空 ${\mathbb{R}}^{1,3}$ 中，惯性观察者沿直线 $\gamma_0(t) = (t, 0, 0, 0)$ 从 $(0, 0)$ 到 $(T, 0)$ 的固有时为 $T$，而任何加速往返的孪生兄弟沿世界线 $c(t) = (t, \mathbf{x}(t))$（$|\dot{\mathbf{x}}| < 1$）经历的固有时为

$$
\tau(c) = \int_0^T \sqrt{1 - |\dot{\mathbf{x}}(t)|^2}\,\mathrm{d} t < T,
$$

这正是**双生子佯谬**的严格几何本质：它并非逻辑悖论，而是 Lorentz 反向三角不等式 (6.12) 的直接体现。

> [!WARNING] 易错警示：Riemann 几何直觉在 Lorentz 时空中的三处失效
> 将第 5 章定理直接套用到 Lorentz 流形容易出错：
>
> 1. **极值方向反转**：在时序相关的两点间，取各段都接近类光的未来定向类时折线，可使固有时任意接近 $0$，故不存在“最短”类时曲线。法凸邻域内的类时测地段在该邻域内使固有时**极大**。
> 2. **Hopf–Rinow 定理失效**：Lorentz 度规不诱导流形上的度量空间结构，**紧致** Lorentz 流形未必测地完备。经典反例是**Clifton–Pohl 环面**：在 ${\mathbb{R}}^2 \setminus \{0\}$ 上赋予度规 $g = \frac{2\,\mathrm{d} u\,\mathrm{d} v}{u^2 + v^2}$ 并对缩放 $(u, v) \mapsto (2u, 2v)$ 取商，得紧致 Lorentz 环面 $T^2$，但沿 $v = 0$ 的类光测地线满足 $\ddot u - \frac{2}{u}\dot u^2 = 0$，解为 $u(\lambda) = -(c\lambda + d)^{-1}$，在有限仿射参数内爆破（见习题 6.5(b)）。
> 3. **极值测地线未必存在**：即使在测地完备的 Lorentz 流形（如反 de Sitter 时空）中，因果相连的两点间也未必存在连接它们的测地线。

### 6.2.3 全局双曲性、Raychaudhuri 方程与 Penrose–Hawking 奇点定理

为了在广义相对论中既保证场方程初值问题（Cauchy 问题）良定，又恢复因果点对间极值测地线的存在性，需要引入 Lorentz 因果理论中最强的正则性条件——全局双曲性。

> [!NOTE] 定义 6.12（Cauchy 超曲面与全局双曲时空）
> 设 $(M^n, g)$ 为时间定向时空。
>
> 1. 称子集 $\Sigma \subset M$ 为**Cauchy 超曲面**（Cauchy hypersurface），若每条不可延拓的类时曲线都恰好与 $\Sigma$ 相交一次（且 $\Sigma$ 上任意两点间无类时曲线相连）。
> 2. 称 $(M, g)$ 为**全局双曲时空**（globally hyperbolic spacetime），若它满足因果性（无闭合因果曲线）且对任意 $p, q \in M$，因果菱形 $J^+(p) \cap J^-(q)$ 均为紧集。

**Geroch–Bernal–Sánchez 分裂定理**表明：$(M, g)$ 全局双曲当且仅当它存在光滑类空 Cauchy 超曲面 $\Sigma$；此时时空整体等距分裂为 $M \cong {\mathbb{R}} \times \Sigma$，度规形如 $g = -\beta\,\mathrm{d} t^2 + g_t$（$\beta > 0$ 光滑，$g_t$ 为 $\Sigma$ 上的光滑 Riemann 度规族，每片 $\{t\}\times\Sigma$ 均为类空 Cauchy 超曲面）。全局双曲性恰是 Lorentz 版的 Hopf–Rinow 替代条件：对任意满足 $q \in J^+(p)$ 的两点，必存在连接 $p$ 到 $q$ 的极值因果测地线以实现最大固有时；同时，两点间的极大因果测地段在内部没有与起点共轭的点。从类空子流形 $S$ 正交出发的未来类光测地线一旦越过 $S$ 的焦点，便进入 $I^+(S)$，不再生成因果边界 $\partial J^+(S)$。需要指出的是，其逆命题并不成立：即便全局双曲时空处处无共轭点，如平坦柱面 $({\mathbb{R}} \times S^1, -\mathrm{d} t^2 + \mathrm{d}\theta^2)$，两条等长的类光测地线仍可在割点处相遇，越过该点后便离开因果边界并丧失整体极大性。

下面在四维时空中建立刻画引力汇聚效应的核心微分方程。设 $U$ 为单位未来定向类时测地线簇的切向量场（$g(U, U) = -1$，$\nabla_U U = 0$，仿射参数记为固有时 $\tau$）。记正交空间投影张量 $h_{\mu\nu} \coloneqq g_{\mu\nu} + U_\mu U_\nu$，将速度梯度张量 $B_{\mu\nu} \coloneqq \nabla_\nu U_\mu$（因 $U^\mu B_{\mu\nu} = U^\nu B_{\mu\nu} = 0$ 而纯空间）分解为三部分：

$$
B_{\mu\nu} = \frac{1}{3}\theta\, h_{\mu\nu} + \sigma_{\mu\nu} + \omega_{\mu\nu},
$$

其中**膨胀标量** $\theta \coloneqq \nabla_\mu U^\mu = h^{\mu\nu}B_{\mu\nu}$ 度量截面体积的相对变化率，无迹对称部分**剪切张量** $\sigma_{\mu\nu} \coloneqq B_{(\mu\nu)} - \frac{1}{3}\theta h_{\mu\nu}$ 度量形状畸变，反对称部分**涡旋张量** $\omega_{\mu\nu} \coloneqq B_{[\mu\nu]}$ 度量旋转（当 $U$ 正交于一族超曲面时，由 Frobenius 定理有 $\omega_{\mu\nu} \equiv 0$）。

> [!IMPORTANT] 命题 6.13（Raychaudhuri 方程与聚焦定理）
> 1. 在四维时空中，沿单位类时测地线簇 $U$，膨胀标量满足**Raychaudhuri 方程**：
>
> $$
> \frac{\mathrm{d}\theta}{\mathrm{d}\tau}
>     = -\frac{1}{3}\theta^2 - \sigma_{\mu\nu}\sigma^{\mu\nu}
>       + \omega_{\mu\nu}\omega^{\mu\nu} - \operatorname{Ric}(U, U). \tag{6.13}
> $$
>
>   类似地，对四维时空中超曲面正交（无涡旋）的类光测地线簇 $K$（仿射参数 $\lambda$，横向屏幕空间维数为 $2$），系数 $\frac{1}{3}$ 换为 $\frac{1}{2}$：
>
> $$
> \frac{\mathrm{d}\theta}{\mathrm{d}\lambda}
>     = -\frac{1}{2}\theta^2 - \hat\sigma_{AB}\hat\sigma^{AB} - \operatorname{Ric}(K, K). \tag{6.14}
> $$
> 2. **聚焦定理**：设测地线簇无涡旋（$\omega = 0$），满足汇聚条件 $\operatorname{Ric}(U, U) \ge 0$（类时情形，在 $\Lambda=0$ 时对应强能量条件）或 $\operatorname{Ric}(K, K) \ge 0$（类光情形，对应类光能量条件），且初值满足 $\theta(0) = \theta_0 < 0$。若测地线可延拓至仿射参数 $\tau = 3/|\theta_0|$（类光情形延拓至 $\lambda = 2/|\theta_0|$），则必在有限仿射参数 $\tau_* \le 3/|\theta_0|$（类光情形 $\lambda_* \le 2/|\theta_0|$）处出现 $\theta \to -\infty$，即测地线簇聚焦产生共轭点或焦点；换言之，若测地线簇在该参数范围内不聚焦，则测地线必不完备。

**证明.** (1) 利用曲率交换子 $(\nabla_\rho\nabla_\mu - \nabla_\mu\nabla_\rho)U^\mu = R^\mu{}_{\lambda\rho\mu} U^\lambda = -R_{\lambda\rho} U^\lambda$（见下节定理 6.15 证明中的缩并符号）及 $\nabla_U U = 0$，计算：

$$
\begin{aligned}
\frac{\mathrm{d}\theta}{\mathrm{d}\tau}
  &= U^\rho\nabla_\rho(\nabla_\mu U^\mu)
   = U^\rho\nabla_\mu(\nabla_\rho U^\mu) - R_{\lambda\rho} U^\lambda U^\rho \\
  &= \nabla_\mu(U^\rho\nabla_\rho U^\mu) - (\nabla_\mu U^\rho)(\nabla_\rho U^\mu) - \operatorname{Ric}(U, U) \\
  &= -B^\rho{}_\mu B^\mu{}_\rho - \operatorname{Ric}(U, U).
\end{aligned}
$$

代入分解 $B_{\mu\nu} = \frac{1}{3}\theta h_{\mu\nu} + \sigma_{\mu\nu} + \omega_{\mu\nu}$，因三项正交且 $\omega_{\mu\nu}\omega^{\nu\mu} = -\omega_{\mu\nu}\omega^{\mu\nu}$，得 $B^\rho{}_\mu B^\mu{}_\rho = \frac{1}{3}\theta^2 + \sigma_{\mu\nu}\sigma^{\mu\nu} - \omega_{\mu\nu}\omega^{\mu\nu}$，立得式 (6.13)。类光情形在二维商屏幕空间上同理。

(2) 由 $\sigma_{\mu\nu}\sigma^{\mu\nu} \ge 0$、$\omega = 0$ 与 $\operatorname{Ric}(U, U) \ge 0$，式 (6.13) 化为 Riccati 不等式 $\frac{\mathrm{d}\theta}{\mathrm{d}\tau} \le -\frac{1}{3}\theta^2$。只要 $\theta(\tau)$ 保持有限负值且测地线继续延拓，便有 $\frac{\mathrm{d}}{\mathrm{d}\tau}(\theta^{-1}) \ge \frac{1}{3}$，积分得 $\theta(\tau)^{-1} \ge \theta_0^{-1} + \frac{1}{3}\tau$。因 $\theta_0^{-1} < 0$，若测地线可延拓至 $\tau = 3/|\theta_0|$，右端至迟在该时刻前穿越零点，迫使 $\theta(\tau) \to -\infty$ 于某 $\tau_* \le 3/|\theta_0|$。类光情形将 $3$ 换为 $2$ 即证。 $\blacksquare$

结合全局双曲性与聚焦定理，Penrose 与 Hawking 证明了引力坍缩与膨胀宇宙中时空奇点（测地不完备性）的普遍必然性，无需任何球对称假设。

> [!IMPORTANT] 定理 6.14（Penrose 与 Hawking 奇点定理）
> 设 $(M^4, g)$ 为四维全局双曲时空。
>
> 1. **Penrose 黑洞奇点定理**：若 $M$ 包含一个非紧致 Cauchy 超曲面 $\Sigma$，满足类光汇聚条件 $\operatorname{Ric}(K, K) \ge 0$（对一切类光向量 $K$），且存在一个**闭陷俘曲面**（closed trapped surface，即紧致无边类空二维曲面 $S \subset M$，其未来定向外向与内向两族正交类光法测地线的初始膨胀率均严格为负：$\theta_+ < 0$ 且 $\theta_- < 0$），则 $(M, g)$ 必为**未来类光测地不完备**（存在在有限仿射参数内不可延拓的未来定向类光测地线）。
> 2. **Hawking 宇宙学奇点定理**：若 $M$ 满足类时汇聚条件 $\operatorname{Ric}(U, U) \ge 0$（对一切类时向量 $U$），且存在光滑类空 Cauchy 超曲面 $\Sigma$，其未来法向平均曲率（宇宙膨胀率）一致有正下界 $\theta \ge \theta_0 > 0$（等价于向过去方向一致汇聚 $\le -\theta_0$），则自 $\Sigma$ 出发的任意过去定向类时测地线的固有时长不超过 $3/\theta_0$，故 $(M, g)$ 必为**过去类时测地不完备**。

Penrose 定理的证明综合了因果拓扑与聚焦分析：反设全部未来类光测地线完备。因 $S$ 紧且 $\theta_\pm < 0$，由命题 6.13(2) 知自 $S$ 出发的每条正交类光测地线均在一致有界仿射参数内遭遇焦点，而越过焦点后的曲线不再落于因果未来边界 $\partial J^+(S)$ 上（类似第 5.2 节测地线越过共轭点即丧失极值性），从而推出 $\partial J^+(S)$ 紧致；另一方面，$\partial J^+(S)$ 是无边非类时拓扑三维流形，沿全局类时向量场积分流将其连续单射投射到 Cauchy 超曲面 $\Sigma$ 中，由区域不变性像集既开又紧（从而闭），迫使像为整个 $\Sigma$，与 $\Sigma$ 非紧矛盾。Hawking 定理则类似地利用全局双曲性从极大化过去类时测地线与聚焦界 $3/\theta_0$ 直接导出矛盾。

## 6.3 Einstein 场方程、Schwarzschild 真空解与测地偏离

本节从第二 Bianchi 恒等式导出 Einstein 场方程及其变分原理，在球对称真空假设下严格求解 Schwarzschild 度规并区分视界与真奇点，最后由测地偏离方程揭示潮汐力的曲率本质。

### 6.3.1 Einstein 张量、场方程与 Einstein–Hilbert 作用量

> [!IMPORTANT] 定理 6.15（缩并第二 Bianchi 恒等式与 Einstein 张量守恒）
> 在任意伪 Riemann 流形 $(M^n, g)$ 上，定义对称 $(0,2)$-张量——**Einstein 张量**：
>
> $$
> G_{\mu\nu} \coloneqq R_{\mu\nu} - \frac{1}{2}\operatorname{Scal}\, g_{\mu\nu}. \tag{6.15}
> $$
>
> 则 $G$ 自动满足协变散度为零：
>
> $$
> \nabla^\mu G_{\mu\nu} = 0, \qquad \text{等价于 } \nabla^\mu R_{\mu\nu} = \frac{1}{2}\nabla_\nu \operatorname{Scal}. \tag{6.16}
> $$

**证明.** 将第 5.1 节的第二 Bianchi 恒等式写成坐标分量形式（记 $R(\partial_\rho, \partial_\sigma)\partial_\nu = R^\mu{}_{\nu\rho\sigma}\partial_\mu$，Ricci 分量 $R_{\nu\sigma} = R^\mu{}_{\nu\mu\sigma}$）：

$$
\nabla_\lambda R^\mu{}_{\nu\rho\sigma} + \nabla_\rho R^\mu{}_{\nu\sigma\lambda} + \nabla_\sigma R^\mu{}_{\nu\lambda\rho} = 0.
$$

对指标 $\mu$ 与 $\rho$ 缩并，并利用 $R^\mu{}_{\nu\lambda\mu} = -R^\mu{}_{\nu\mu\lambda} = -R_{\nu\lambda}$：

$$
\nabla_\lambda R_{\nu\sigma} + \nabla_\mu R^\mu{}_{\nu\sigma\lambda} - \nabla_\sigma R_{\nu\lambda} = 0.
$$

再与逆度规 $g^{\nu\sigma}$ 缩并（由 $\nabla g^{-1} = 0$，可移入协变导数内）：

$$
\nabla_\lambda \operatorname{Scal} + \nabla_\mu(g^{\nu\sigma} R^\mu{}_{\nu\sigma\lambda}) - \nabla^\nu R_{\nu\lambda} = 0.
$$

利用前二指标反对称性 $R_{\alpha\nu\sigma\lambda} = -R_{\nu\alpha\sigma\lambda}$，计算中间缩并项：

$$
g^{\nu\sigma} R^\mu{}_{\nu\sigma\lambda}
= g^{\mu\alpha} g^{\nu\sigma} R_{\alpha\nu\sigma\lambda}
= -g^{\mu\alpha} g^{\nu\sigma} R_{\nu\alpha\sigma\lambda}
= -g^{\mu\alpha} R_{\alpha\lambda} = -R^\mu{}_\lambda.
$$

代回上式得 $\nabla_\lambda \operatorname{Scal} - 2\nabla^\mu R_{\mu\lambda} = 0$，由此立证 $\nabla^\mu\!\left(R_{\mu\lambda} - \frac{1}{2}\operatorname{Scal}\, g_{\mu\lambda}\right) = 0$。 $\blacksquare$

由等效原理，弯曲时空中物质能量-动量张量 $T_{\mu\nu}$ 满足局部守恒律 $\nabla^\mu T_{\mu\nu} = 0$。要求几何侧同样是度规及其一二阶导数构成的对称无散 $(0,2)$-张量，结合弱场静极限 $g_{00} \approx -(1 + 2\Phi)$ 与 Newton Poisson 方程 $\nabla^2\Phi = 4\pi G\rho$ 确定耦合系数 $8\pi G$（取 $c = 1$），即得带宇宙学常数 $\Lambda$ 的**Einstein 场方程**：

$$
G_{\mu\nu} + \Lambda g_{\mu\nu} = R_{\mu\nu} - \frac{1}{2}\operatorname{Scal}\, g_{\mu\nu} + \Lambda g_{\mu\nu} = 8\pi G T_{\mu\nu}. \tag{6.17}
$$

> [!IMPORTANT] 定理 6.16（Einstein–Hilbert 变分原理）
> 考虑四维时空总作用量 $S[g] \coloneqq S_{\mathrm{EH}}[g] + S_M[g]$，其中**Einstein–Hilbert 作用量**定义为
>
> $$
> S_{\mathrm{EH}}[g] \coloneqq \frac{1}{16\pi G}\int_M (\operatorname{Scal} - 2\Lambda)\sqrt{-g}\,\mathrm{d}^4 x, \tag{6.18}
> $$
>
> $g \coloneqq \det(g_{\mu\nu}) < 0$，物质能动张量由 $T_{\mu\nu} \coloneqq -\frac{2}{\sqrt{-g}}\frac{\delta S_M}{\delta g^{\mu\nu}}$ 定义。则对一切紧支集度规变分 $\delta g^{\mu\nu}$，Euler–Lagrange 方程 $\delta S = 0$ 恰为 Einstein 场方程 (6.17)。

**证明.** 对 $S_{\mathrm{EH}}$ 关于逆度规 $g^{\mu\nu}$ 作一阶变分，利用 $\operatorname{Scal} = g^{\mu\nu} R_{\mu\nu}$ 分裂为三项：

$$
\begin{aligned}
16\pi G\,\delta S_{\mathrm{EH}}
&= \int_M \Big(g^{\mu\nu}\delta R_{\mu\nu}\,\sqrt{-g} + R_{\mu\nu}\delta g^{\mu\nu}\,\sqrt{-g} \\
&\qquad\quad + (\operatorname{Scal} - 2\Lambda)\,\delta\sqrt{-g}\Big)\,\mathrm{d}^4 x.
\end{aligned}
$$

**第一项**（Palatini 恒等式）：联络变分 $\delta\Gamma^\lambda_{\mu\nu}$ 是 $(1,2)$-型张量，在局部法坐标中直接检验得 $\delta R^\rho{}_{\mu\lambda\nu} = \nabla_\lambda(\delta\Gamma^\rho_{\nu\mu}) - \nabla_\nu(\delta\Gamma^\rho_{\lambda\mu})$，缩并 $\rho = \lambda$ 得 $\delta R_{\mu\nu} = \nabla_\lambda(\delta\Gamma^\lambda_{\mu\nu}) - \nabla_\nu(\delta\Gamma^\lambda_{\mu\lambda})$。由 $\nabla g = 0$ 改写为纯散度：

$$
g^{\mu\nu}\delta R_{\mu\nu} = \nabla_\sigma\!\Big(g^{\mu\nu}\delta\Gamma^\sigma_{\mu\nu} - g^{\mu\sigma}\delta\Gamma^\lambda_{\mu\lambda}\Big).
$$

由 Stokes 散度定理及 $\delta g^{\mu\nu}$ 紧支集，第一项积分为零。

**第三项（行列式变分）**：由矩阵恒等式 $\delta(\ln|\det A|) = \operatorname{tr}(A^{-1}\delta A)$ 应用于 $A = (g^{\mu\nu})$（$\det A = g^{-1}$），得 $\delta(g^{-1}) = g^{-1} g_{\mu\nu}\delta g^{\mu\nu}$，从而

$$
\delta\sqrt{-g} = \delta\big((-g^{-1})^{-1/2}\big) = -\frac{1}{2}\sqrt{-g}\, g_{\mu\nu}\delta g^{\mu\nu}.
$$

合并第二、第三项与物质项 $\delta S_M = -\frac{1}{2}\int_M T_{\mu\nu}\delta g^{\mu\nu}\sqrt{-g}\,\mathrm{d}^4 x$，得到

$$
\delta S = \frac{1}{16\pi G}\int_M \Big(R_{\mu\nu} - \frac{1}{2}\operatorname{Scal}\, g_{\mu\nu} + \Lambda g_{\mu\nu} - 8\pi G T_{\mu\nu}\Big)\delta g^{\mu\nu}\sqrt{-g}\,\mathrm{d}^4 x.
$$

由 $\delta g^{\mu\nu}$ 任意性，临界条件 $\delta S = 0$ 精确等价于 (6.17)。 $\blacksquare$

### 6.3.2 Schwarzschild 真空解、事件视界与光线偏折

在真空无宇宙学常数情形（$T_{\mu\nu} = 0, \Lambda = 0$），取迹知 $\operatorname{Scal} = 0$，故 Einstein 场方程化为 Ricci 平坦方程 $R_{\mu\nu} = 0$。下在几何单位制（$G = c = 1$）下求解球对称真空时空。

> [!IMPORTANT] 定理 6.17（Schwarzschild 真空解与 Birkhoff 定理）
> 四维球对称真空 Einstein 方程 $R_{\mu\nu} = 0$ 的任意解均局部等距于极大延拓的 **Schwarzschild 时空**的某个开区域，且必存在额外的局部超曲面正交 Killing 向量场 $\xi$。在面积半径梯度 $\nabla r$ 满足 $|\nabla r|^2 = 1 - 2M/r \neq 0$ 的开区域上，度规在局部坐标 $(t, r, \theta, \phi)$ 下化为唯一的**Schwarzschild 度规**：
>
> $$
> \mathrm{d} s^2 = -\left(1 - \frac{2M}{r}\right)\mathrm{d} t^2
> + \left(1 - \frac{2M}{r}\right)^{-1}\mathrm{d} r^2
> + r^2(\mathrm{d}\theta^2 + \sin^2\theta\,\mathrm{d}\phi^2), \tag{6.19}
> $$
>
> 其中常数 $M$ 为渐近 Newton 质量，额外 Killing 场为 $\xi = \partial_t$ 且满足 $g(\xi, \xi) = -(1 - 2M/r)$：在视界外部区域 $r > 2M$ 中 $\nabla r$ 类空、$\xi$ 类时，故时空局部静态；在视界内部区域 $0 < r < 2M$ 中 $\nabla r$ 类时、$\xi$ 类空，故该区域动态而非静态；在视界 $r = 2M$ 上 $\xi$ 的模长平方为零，在未来与过去视界相交的分岔球面上 $\xi$ 本身为零。其 Kretschmann 曲率不变量为
>
> $$
> \mathcal{K}(r) \coloneqq R_{\alpha\beta\gamma\delta} R^{\alpha\beta\gamma\delta} = \frac{48 M^2}{r^6}. \tag{6.20}
> $$

**证明.** 由球对称性，$\mathrm{SO}(3)$ 以面积为 $4\pi r^2$ 的二维圆球面为轨道作等距作用，时空局部呈扭曲乘积 $Q^2 \times_r S^2$，其中 $(Q^2, h)$ 为正交于球面轨道的二维 Lorentz 流形，$r > 0$ 为内蕴面积半径函数。不对 $\nabla r$ 的因果类型作任何先验假定，我们在二维 Lorentz 流形 $(Q^2, h)$ 上选取局部双类光坐标 $(u, v)$，将一般球对称度规写作

$$
\mathrm{d} s^2 = -2\Omega(u, v)\,\mathrm{d} u\,\mathrm{d} v + r(u, v)^2(\mathrm{d}\theta^2 + \sin^2\theta\,\mathrm{d}\phi^2),
$$

其中 $\Omega = e^{2\lambda(u,v)} > 0$。直接由 Christoffel 符号算得非零 Ricci 分量（下标 $u, v$ 表偏导）：

$$
\begin{aligned}
R_{uu} &= -\frac{2\Omega}{r}\,\partial_u\!\left(\frac{r_u}{\Omega}\right), \qquad
R_{vv} = -\frac{2\Omega}{r}\,\partial_v\!\left(\frac{r_v}{\Omega}\right), \\
R_{\theta\theta} &= 1 + \frac{2}{\Omega}(r r_{uv} + r_u r_v), \qquad
R_{uv} = -2\lambda_{uv} - \frac{2 r_{uv}}{r},
\end{aligned}
$$

且 $R_{\phi\phi} = R_{\theta\theta}\sin^2\theta$。由真空方程 $R_{uu} = R_{vv} = 0$ 立知存在光滑一元函数 $A(v), B(u)$ 使得

$$
r_u = A(v)\,\Omega, \qquad r_v = B(u)\,\Omega.
$$

记 Misner–Sharp 质量函数 $m(u, v) \coloneqq \frac{r}{2}(1 - |\nabla r|^2) = \frac{r}{2}\!\left(1 + \frac{2 r_u r_v}{\Omega}\right)$。结合 $\partial_u(r_u/\Omega) = \partial_v(r_v/\Omega) = 0$ 与 $R_{\theta\theta} = 0$ 直接求导：

$$
\partial_u m = \frac{r_u}{2}\!\left(1 + \frac{2 r_u r_v}{\Omega} + \frac{2 r r_{uv}}{\Omega}\right) = \frac{r_u}{2} R_{\theta\theta} = 0,
$$

同理 $\partial_v m = \frac{r_v}{2} R_{\theta\theta} = 0$。故在连通开区域上 $m \equiv M$ 为常数，从而处处成立

$$
|\nabla r|^2 = -\frac{2 r_u r_v}{\Omega} = -2\Omega A(v)B(u) = 1 - \frac{2M}{r}.
$$

接着构造局部向量场 $\xi \coloneqq B(u)\,\partial_u - A(v)\,\partial_v$。直接验算知 $\xi(r) = B(u)r_u - A(v)r_v = 0$，且

$$
\begin{aligned}
\mathcal{L}_\xi(\Omega\,\mathrm{d} u\,\mathrm{d} v)
&= \bigl(B\Omega_u - A\Omega_v + B'\Omega - A'\Omega\bigr)\,\mathrm{d} u\,\mathrm{d} v \\
&= \bigl(\partial_u(B\Omega) - \partial_v(A\Omega)\bigr)\,\mathrm{d} u\,\mathrm{d} v
 = (r_{uv} - r_{vu})\,\mathrm{d} u\,\mathrm{d} v = 0,
\end{aligned}
$$

故 $\mathcal{L}_\xi g = 0$，即 $\xi$ 为额外的局部 Killing 向量场。因 $\xi$ 切于二维商流形 $Q^2$，其对偶 $1$-形式 $\xi^\flat = r_u\,\mathrm{d} u - r_v\,\mathrm{d} v$ 自动满足 $\xi^\flat \wedge \mathrm{d}\xi^\flat = 0$，故 $\xi$ 超曲面正交；其模长平方为

$$
g(\xi, \xi) = 2\Omega A(v)B(u) = -|\nabla r|^2 = -\!\left(1 - \frac{2M}{r}\right).
$$

由此证得 **Birkhoff 定理**的完整形态：在 $r > 2M$ 的外部区域中 $g(\xi, \xi) < 0$，$\xi$ 为类时超曲面正交 Killing 场，时空局部静态；在 $0 < r < 2M$ 的黑洞内部区域中 $g(\xi, \xi) > 0$，$\xi$ 变为类空而 $\nabla r$ 为类时，该区域随半径 $r$ 演化而动态非静态；在视界 $r = 2M$ 上 $g(\xi, \xi) = 0$，且 $\xi=0$ 当且仅当 $A=B=0$。

在任意满足 $r \neq 2M$ 的开区域（包括 $r > 2M$ 与 $0 < r < 2M$ 两类区域），由 $-2\Omega A(v)B(u) = 1 - 2M/r \neq 0$ 知 $A(v), B(u)$ 均非零。引入局部坐标 $t$ 满足 $\mathrm{d} t = \frac{\mathrm{d} u}{2B(u)} - \frac{\mathrm{d} v}{2A(v)}$，则 $\xi(t) = 1$、$\xi(r) = 0$ 即 $\xi = \partial_t$。将 $\mathrm{d} r = A\Omega\,\mathrm{d} u + B\Omega\,\mathrm{d} v$ 与 $\Omega = -\frac{1 - 2M/r}{2AB}$ 直接代入展开，交叉项以外的 $\mathrm{d} u^2$ 与 $\mathrm{d} v^2$ 项精确抵消：

$$
-\!\left(1 - \frac{2M}{r}\right)\mathrm{d} t^2 + \left(1 - \frac{2M}{r}\right)^{-1}\mathrm{d} r^2 = -2\Omega\,\mathrm{d} u\,\mathrm{d} v,
$$

故度规在 $r > 2M$ 与 $0 < r < 2M$ 均化为 (6.19)，此时亦可直接核验 $R_{uv} = -2\lambda_{uv} - 2r_{uv}/r = 0$ 自动满足。令 $r \to \infty$ 对照弱场渐近 $g_{tt} \approx -(1 + 2\Phi) = -(1 - 2M/r)$ 即确定常数 $M$ 为渐近 Newton 质量。

对 $M>0$，还可在双类光坐标中直接跨越视界。由 $R_{\theta\theta}=R_{uv}=0$ 和质量公式得 $r_{uv}=-M\Omega/r^2$。令 $D=(r/M)e^{r/(2M)}\Omega$，则

$$
(\ln D)_{uv}=-\frac{r_{uv}}{r}-\frac{r_ur_v}{r^2}+\frac{r_{uv}}{2M}=0.
$$

故局部可写 $D=P(u)Q(v)$，其中 $P,Q>0$。取 $U=P(u)B(u)$、$V=Q(v)A(v)$，由 $\partial_u(DB)=\partial_u((r/M)e^{r/(2M)}r_v)=-D/(4M)$ 及对称的另一式，得 $U'=-P/(4M)$、$V'=-Q/(4M)$。于是

$$
UV=\left(1-\frac{r}{2M}\right)e^{r/(2M)},\qquad
  -2\Omega\,\mathrm{d} u\,\mathrm{d} v=-\frac{32M^3}{r}e^{-r/(2M)}\,\mathrm{d} U\,\mathrm{d} V.
$$

这正是 Schwarzschild 时空的 Kruskal–Szekeres 坐标形式，在两支视界及其交集 $U=V=0$ 上都光滑非退化。

最后，在 $r > 2M$ 区域利用正交标架直接计算非零独立曲率分量（记 $f = 1 - 2M/r$；全部指标下置，$R_{\hat a\hat b\hat c\hat d} = \langle R(e_{\hat c}, e_{\hat d})e_{\hat b}, e_{\hat a}\rangle$）：

$$
\begin{aligned}
R_{\hat t\hat r\hat t\hat r} &= -\frac{2M}{r^3}, \quad
R_{\hat\theta\hat\phi\hat\theta\hat\phi} = \frac{2M}{r^3}, \\
R_{\hat t\hat\theta\hat t\hat\theta} &= R_{\hat t\hat\phi\hat t\hat\phi} = \frac{M}{r^3}, \quad
R_{\hat r\hat\theta\hat r\hat\theta} = R_{\hat r\hat\phi\hat r\hat\phi} = -\frac{M}{r^3}.
\end{aligned}
$$

（例如 $R^{\hat r}{}_{\hat t\hat t\hat r} = -R_{\hat t\hat r\hat t\hat r} = 2M/r^3$ 在 $M>0$ 时给出径向潮汐拉伸，与下文测地偏离方程 (6.22) 一致。）计入成对指标与前后反对称引起的每组 $4$ 个等值分量，并注意每个非零分量含偶数个 $\hat t$ 指标，故 $R_{\hat a\hat b\hat c\hat d}R^{\hat a\hat b\hat c\hat d}$ 中各项均为正（共 $4 \times \big[(-2)^2 + 2^2 + 1^2 + 1^2 + (-1)^2 + (-1)^2\big] = 4 \times 12 = 48$），立得 $\mathcal{K}(r) = \frac{48 M^2}{r^6}$；在 $0 < r < 2M$ 区域交换类时与类空基向量亦得同一表达式，并由光滑性延拓至视界 $r = 2M$。 $\blacksquare$

**视界与真奇点的严格区分。**以下取 $M>0$。在 (6.19) 中度规分量于 $r = 2M$ 和 $r = 0$ 均发散，但 Kretschmann 标量 (6.20) 在 $r = 2M$ 处有限光滑（$\mathcal{K}(2M) = \frac{3}{4M^4}$），仅在 $r \to 0$ 时发散至无穷大。由此断定 $r = 0$ 为不可消除的**真曲率奇点**，而 $r = 2M$ 仅为**坐标奇点**。引入乌龟坐标 $r_* \coloneqq r + 2M\ln\!\left|\frac{r}{2M} - 1\right|$ 与入射**Eddington–Finkelstein 坐标** $v \coloneqq t + r_*$，度规变为

$$
\mathrm{d} s^2 = -\left(1 - \frac{2M}{r}\right)\mathrm{d} v^2 + 2\,\mathrm{d} v\,\mathrm{d} r + r^2\mathrm{d}\Omega^2,
$$

其行列式 $\det g = -r^4\sin^2\theta$ 在 $r = 2M$ 处严格非零。沿径向类光曲线（$\mathrm{d} s^2 = 0$）得 $\frac{\mathrm{d} v}{\mathrm{d} r} = 0$（入射光线畅通穿过 $r = 2M$）或 $\frac{\mathrm{d} v}{\mathrm{d} r} = 2(1 - 2M/r)^{-1}$。当 $r < 2M$ 时，光锥完全向 $r$ 减小方向倾倒，任何未来定向因果曲线都无法逃回 $r > 2M$，故光滑类光超曲面 $r = 2M$ 构成黑洞的**事件视界**（进一步引入 Kruskal–Szekeres 坐标可得极大解析延拓）。

**赤道面类光测地线与光线偏折。**考虑从无穷远入射的非径向光线，利用球对称性取轨道在赤道面 $\theta = \pi/2$ 上并选取 $\dot\phi>0$。Killing 向量场 $\partial_t$ 与 $\partial_\phi$ 给出守恒能量 $E = (1 - 2M/r)\dot t$ 与角动量 $L = r^2\dot\phi$。代入类光条件 $\mathrm{d} s^2 = 0$ 并置 $u(\phi) \coloneqq 1/r(\phi)$、瞄准距 $b \coloneqq L/E$，得轨道一阶积分与二阶方程：

$$
(u'(\phi))^2 + u^2 - 2M u^3 = \frac{1}{b^2}, \qquad
u''(\phi) + u = 3M u^2. \tag{6.21}
$$

- **弱场光线偏折**（$M/b \ll 1$）：以平直解 $u_0(\phi) = \frac{1}{b}\sin\phi$ 代入右端微扰求解 $u_1'' + u_1 = \frac{3M}{b^2}\sin^2\phi$，得 $u(\phi) \approx \frac{\sin\phi}{b} + \frac{M}{b^2}(1 + \cos^2\phi)$，令 $u \to 0$ 得渐近偏折角 $\Delta\phi \approx \frac{4M}{b}$（二阶修正为 $\frac{4M}{b} + \frac{15\pi}{4}\frac{M^2}{b^2}$），为 Newton 微粒估计的两倍。
- **强场光子球**：常解 $u = 3M u^2$ 给出 $r = 3M$ 处的不稳定圆轨道（**光子球**），对应临界瞄准距 $b_c = 3\sqrt{3} M \approx 5.1962 M$：瞄准距 $b < b_c$ 的光子必然落入视界被捕获，$b \to b_c^+$ 的光子则会绕黑洞盘旋多圈后逃逸。

> **注 6.18（旋转黑洞：Kerr 真空度规概览）**：
若将球对称条件放宽为轴对称稳态真空（$R_{\mu\nu} = 0$），广义相对论给出由质量 $M > 0$ 与单位质量角动量 $a = J/M$（$0 \le |a| \le M$）双参数确定的**Kerr 度规**。在 Boyer–Lindquist 坐标 $(t, r, \theta, \phi)$ 下，记 $\Sigma \coloneqq r^2 + a^2\cos^2\theta$ 与 $\Delta \coloneqq r^2 - 2Mr + a^2$，线元为

$$
\begin{aligned}
\mathrm{d} s^2 &= -\!\left(1 - \frac{2Mr}{\Sigma}\right)\mathrm{d} t^2
             - \frac{4Mar\sin^2\theta}{\Sigma}\,\mathrm{d} t\,\mathrm{d}\phi
             + \frac{\Sigma}{\Delta}\,\mathrm{d} r^2 \\
          &\quad + \Sigma\,\mathrm{d}\theta^2
             + \!\left(r^2 + a^2 + \frac{2Ma^2 r\sin^2\theta}{\Sigma}\right)
               \sin^2\theta\,\mathrm{d}\phi^2.
\end{aligned}
$$

当 $a = 0$ 时它精确退化为 Schwarzschild 度规 (6.19)；当 $a \neq 0$ 时呈现四项全新几何特征：(1) 虽存在对易 Killing 场 $\partial_t, \partial_\phi$（稳态轴对称），但交叉项 $g_{t\phi} \neq 0$ 使 $\partial_t$ 不再超曲面正交（非静态），产生物理上的**参考系拖拽**效应；(2) $\Delta = 0$ 给出外事件视界与内 Cauchy 视界 $r_\pm = M \pm \sqrt{M^2 - a^2}$；(3) 在静态极限面 $r_{\mathrm{erg}}(\theta) = M + \sqrt{M^2 - a^2\cos^2\theta}$（$g_{tt} = 0$）与外视界 $r_+$ 之间构成**能层**（ergosphere），其中 $\partial_t$ 变为类空，任意观察者被迫随黑洞同向旋转，且允许通过 Penrose 过程提取黑洞转动能；(4) 真曲率奇点位于 $\Sigma = 0$（即 $r = 0, \theta = \pi/2$），形成半径为 $|a|$ 的赤道**环状奇点**。在视界连通、非退化且外部区域正则的四维渐近平坦解析时空中，黑洞唯一性定理将稳态真空黑洞的外部几何确定为 Kerr 族。

### 6.3.3 测地偏离方程：潮汐力即 Riemann 曲率

> [!IMPORTANT] 定理 6.19（测地偏离方程）
> 设 $\gamma_s(\tau)$ 为光滑单参数测地线族（$\tau$ 为每条测地线的仿射参数），记切向量场 $T = \partial_\tau\gamma$ 与偏离向量场 $S = \partial_s\gamma$。则邻近测地线间的相对协变加速度满足
>
> $$
> D_\tau^2 S^\mu \coloneqq T^\rho\nabla_\rho(T^\sigma\nabla_\sigma S^\mu) = R^\mu{}_{\nu\rho\sigma} T^\nu T^\rho S^\sigma. \tag{6.22}
> $$

**证明.** 因 $T, S$ 为二维参数曲面 $(s, \tau)$ 的坐标基向量场，故 $[T, S] = 0$；由无挠性得 $\nabla_T S = \nabla_S T$。利用 $T$ 满足测地线方程 $\nabla_T T = 0$ 及第 5.1 节的曲率定义（即 $R(T, S)T = \nabla_T\nabla_S T - \nabla_S\nabla_T T$），一步即得无坐标形式：

$$
D_\tau^2 S = \nabla_T(\nabla_T S) = \nabla_T(\nabla_S T)
= \nabla_S(\nabla_T T) + R(T, S)T = R(T, S)T.
$$

按分量约定 $R(\partial_\rho, \partial_\sigma)\partial_\nu = R^\mu{}_{\nu\rho\sigma}\partial_\mu$ 展开 $R(T, S)T = T^\rho S^\sigma T^\nu R(\partial_\rho, \partial_\sigma)\partial_\nu$，立得 (6.22)。 $\blacksquare$

对比第 5 章的 Jacobi 方程 $D_t^2 J + R(J, \dot\gamma)\dot\gamma = 0$，测地偏离方程 (6.22) 正是它在任意伪 Riemann 流形上的等价坐标写法。在广义相对论中，单颗自由落体粒子在局部惯性系内感受不到引力，但两颗邻近自由落体粒子之间的相对潮汐加速度直接正比于 $R^\mu{}_{\nu\rho\sigma} T^\nu T^\rho S^\sigma$——物理上可测量的**引力潮汐力正是时空 Riemann 曲率张量本身**。

> [!NOTE] 跨章贯通：微分同胚规范对称性的双重面貌
> 回顾本章两段看似迥异的推导，一个共同结构贯穿始终：**微分同胚不变性**既是分析障碍也是守恒源泉。在 Ricci 流中，它使主象征沿规范方向 $\xi \otimes \omega + \omega \otimes \xi$ 退化，唯有借助 DeTurck 规范固定项 $\mathcal{L}_W g$ 才能恢复严格抛物性；在广义相对论中，同样的微分同胚不变性通过 Noether 第二定理体现为缩并第二 Bianchi 恒等式 $\nabla^\mu G_{\mu\nu} = 0$，它一方面自动保证能动张量守恒，另一方面使 Einstein 方程的 $10$ 个分量中仅有 $6$ 个独立方程，求解初值问题时同样需要施加调和（de Donder）规范固定以化为严格双曲波动方程。这一“规范冗余 $\leftrightarrow$ Bianchi 恒等式 $\leftrightarrow$ 规范固定”的三位一体机制，将在第 15 章主丛与 Yang–Mills 规范场论中以更普遍的 Lie 群形式再度重现。

## 6.4 数值实验：离散 Ricci 流均匀化与黑洞光线偏折

——

#### 三角网格上的离散共形 Yamabe/Ricci 流与 Schwarzschild 光线追踪

以下自包含 Python 代码（仅用 `numpy` 与 `scipy`）数值演练本章两大核心动力学：

1. **离散共形 Ricci/Yamabe 流**：将正八面体经两次中点细分投影到球面（$V = 66$ 顶点、$F = 128$ 三角面、Euler 示性数 $\chi = 2$），再拉伸为半轴 $(1.5, 1.0, 0.75)$ 的非均匀椭球网格。赋予顶点共形因子 $u_i$，边长按 $\ell_{ij}(u) = e^{(u_i+u_j)/2}\ell_{ij}^0$ 缩放，离散 Gauss 曲率为角亏 $K_i(u) = 2\pi - \sum_{T\ni i}\theta_i^T$，目标常曲率 $\bar K = 4\pi/V$。积分归一化流 $\dot u_i = -(K_i - \bar K)$，观测曲率方差呈指数衰减至零，而离散 Gauss–Bonnet 总曲率 $\sum K_i = 4\pi$ 严格守恒。
2. **Schwarzschild 光线偏折与光子球**：数值积分赤道面类光测地线方程 $u''(\phi) + u = 3M u^2$（$M = 1$），对比弱场偏折角与 $\frac{4M}{b}$ 及二阶解析式，并验证临界瞄准距 $b_c = 3\sqrt{3}M \approx 5.1962$ 两侧的光子逃逸与黑洞捕获分界。

——

```python
import numpy as np
from scipy.integrate import solve_ivp

# 1. 正八面体两次细分构造椭球封闭三角网格与离散 Ricci 流
def make_mesh():
    V = np.array([
        [1,0,0], [-1,0,0], [0,1,0],
        [0,-1,0], [0,0,1], [0,0,-1]
    ], dtype=float)
    F = np.array([
        [0,2,4], [2,1,4], [1,3,4], [3,0,4],
        [2,0,5], [1,2,5], [3,1,5], [0,3,5]
    ], dtype=int)
    for _ in range(2):
        verts, mid, faces = V.tolist(), {}, []
        def get_mid(a, b):
            k = (min(a, b), max(a, b))
            if k not in mid:
                p = 0.5*(np.array(verts[a])+np.array(verts[b]))
                p /= np.linalg.norm(p)
                mid[k] = len(verts)
                verts.append(p.tolist())
            return mid[k]
        for i, j, k in F:
            a, b = get_mid(i, j), get_mid(j, k)
            c = get_mid(k, i)
            faces += [[i,a,c], [j,b,a], [k,c,b], [a,b,c]]
        V, F = np.array(verts), np.array(faces)
    return V * np.array([1.5, 1.0, 0.75]), F

V, F = make_mesh()
nV = len(V)
i0, i1, i2 = F[:, 0], F[:, 1], F[:, 2]
L0 = np.linalg.norm(V[i1] - V[i2], axis=1)
L1 = np.linalg.norm(V[i2] - V[i0], axis=1)
L2 = np.linalg.norm(V[i0] - V[i1], axis=1)

def disc_K(u):
    a = np.exp(0.5 * (u[i1] + u[i2])) * L0
    b = np.exp(0.5 * (u[i2] + u[i0])) * L1
    c = np.exp(0.5 * (u[i0] + u[i1])) * L2
    t0 = np.arccos(np.clip((b*b+c*c-a*a)/(2*b*c), -1, 1))
    t1 = np.arccos(np.clip((c*c+a*a-b*b)/(2*c*a), -1, 1))
    t2 = np.arccos(np.clip((a*a+b*b-c*c)/(2*a*b), -1, 1))
    ang = np.zeros(nV)
    np.add.at(ang, i0, t0)
    np.add.at(ang, i1, t1)
    np.add.at(ang, i2, t2)
    return 2.0 * np.pi - ang

Kbar = 4.0 * np.pi / nV
sol = solve_ivp(
    lambda t, u: -(disc_K(u) - Kbar), (0.0, 12.0), np.zeros(nV),
    t_eval=[0, 1, 2, 4, 8, 12], rtol=1e-9, atol=1e-11
)
for t, u in zip(sol.t, sol.y.T):
    K = disc_K(u)
    var = np.mean((K - Kbar)**2)
    print(f"t={t:4.1f}: sumK={K.sum():.6f}, Var={var:.3e}, "
          f"K=[{K.min():.5f}, {K.max():.5f}]")

# 2. Schwarzschild 赤道面类光测地线偏折与光子球临界捕获
M = 1.0
ev_inf = lambda phi, y: y[0]
ev_inf.terminal, ev_inf.direction = True, -1
ev_hor = lambda phi, y: y[0] - 0.5 / M
ev_hor.terminal, ev_hor.direction = True, 1

for rmin in [100.0, 50.0, 20.0, 4.0, 3.05]:
    u0 = 1.0 / rmin
    b = 1.0 / np.sqrt(u0*u0 - 2*M*u0**3)
    s = solve_ivp(
        lambda ph, y: [y[1], 3*M*y[0]**2 - y[0]], (0, 30),
        [u0, 0.0], events=ev_inf, rtol=1e-11, atol=1e-13
    )
    dp = 2.0 * s.t_events[0][0] - np.pi
    print(
        f"rmin={rmin:5.2f}, b={b:7.3f}: "
        f"dphi={dp:.6f}, 4M/b={4/b:.6f}"
    )

for bv in [5.25, 5.20, 5.19]:
    ui = 1e-4
    upi = np.sqrt(1.0/(bv*bv) - ui*ui + 2*M*ui**3)
    s = solve_ivp(
        lambda ph, y: [y[1], 3*M*y[0]**2 - y[0]], (0, 30),
        [ui, upi], events=[ev_inf, ev_hor],
        rtol=1e-11, atol=1e-13
    )
    cap = len(s.t_events[1]) > 0
    msg = 'CAPTURED' if cap else (
        f"ESCAPED, dphi={s.t_events[0][0] - np.pi:.4f}")
    print(f"b={bv:.2f}: {msg}")
```

**实测输出与几何解读。**上述代码实际运行结果汇总于下表与要点：

| 时间 $t$ | $\sum_i K_i$ | $[\min K_i, \max K_i]$ | $\operatorname{Var}(K)$ |
| --- | --- | --- | --- |
| $0.0$ | $12.566371$ | $[0.05841, 0.42354]$ | $9.219 \times 10^{-3}$ |
| $1.0$ | $12.566371$ | $[0.12762, 0.27705]$ | $2.036 \times 10^{-3}$ |
| $2.0$ | $12.566371$ | $[0.16202, 0.23428]$ | $5.444 \times 10^{-4}$ |
| $4.0$ | $12.566371$ | $[0.18204, 0.20235]$ | $4.136 \times 10^{-5}$ |
| $8.0$ | $12.566371$ | $[0.18973, 0.19131]$ | $2.419 \times 10^{-7}$ |
| $12.0$ | $12.566371$ | $[0.19035, 0.19047]$ | $1.412 \times 10^{-9}$ |

- **离散均匀化与拓扑守恒**：网格含 $V = 66$ 顶点、$F = 128$ 三角面（$\chi = 2$，目标 $\bar K = 0.190400$）。整个演化过程中总曲率 $\sum_i K_i = 12.566371 = 4\pi$ 精确守恒，而曲率方差在 $t = 12$ 内从 $9.219\times 10^{-3}$ 指数衰减逾六个数量级至 $1.412\times 10^{-9}$，再现了二维 Ricci 流将椭球均匀化为常曲率球面的过程。
- **光线偏折与光子球阈值**：在弱场 $r_{\min} = 100$（$b = 101.015$）处，数值偏折角 $\Delta\phi = 0.040796\text{ rad}$ 紧贴一阶公式 $4M/b = 0.039598$ 与二阶公式 $0.040753$；而在强场 $r_{\min} = 3.05$（逼近光子球 $r = 3M$，$b = 5.198$）处，光线绕黑洞多转逾一整圈（$\Delta\phi = 7.427790\text{ rad} > 2\pi$）。测试临界值 $b_c = 3\sqrt{3} \approx 5.1962$ 两侧：$b = 5.25$ 与 $b = 5.20$ 均成功逃逸（自 $r = 10^4 M$ 处起算的偏折角分别达 $4.1943$ 与 $6.8099\text{ rad}$），而 $b = 5.19 < b_c$ 不可逆地落入事件视界 $r = 2M$ 被捕获。

## 本章习题

1. **6.1** **[基础]**  **Einstein 显式解与 Hamilton 雪茄孤立子。**
(a) 设 $\operatorname{Ric}(g_0) = \lambda g_0$（$\lambda \in {\mathbb{R}}$）。直接验证 $g(t) = (1 - 2\lambda t)g_0$ 满足 Ricci 流方程 (6.1)，并分别确定 $\lambda > 0$、$\lambda = 0$、$\lambda < 0$ 时的最大存在时间区间。
(b) 在 ${\mathbb{R}}^2$ 上考察共形度规 $g_0 = (1 + x^2 + y^2)^{-1}(\mathrm{d} x^2 + \mathrm{d} y^2)$。利用二维共形 Gauss 曲率公式 $K = -\rho^{-2}\Delta_{\mathrm{Euc}}\ln\rho$（$\rho^2 = (1 + x^2 + y^2)^{-1}$）计算 $K$，并验证向量场 $Y = -2(x\partial_x + y\partial_y)$ 满足 $-2\operatorname{Ric}(g_0) = \mathcal{L}_Y g_0$，即 $g_0$ 为稳态 Ricci 孤立子。
2. **6.2** **[基础]**  **反向 Cauchy–Schwarz 不等式与双生子佯谬。**
(a) 在 Minkowski 空间 ${\mathbb{R}}^{1, n-1}$ 中，设 $u, v$ 为任意两个未来定向类时向量。证明反向 Cauchy–Schwarz 不等式 $-g(u, v) \ge |u|_L |v|_L$，并指出等号成立的充要条件。
(b) 由此推导反向三角不等式 $|u + v|_L \ge |u|_L + |v|_L$，并证明在 ${\mathbb{R}}^{1,3}$ 中连接两事件 $p$ 与 $q \in I^+(p)$ 的所有分段光滑未来定向类时曲线中，直测地线段在保定向重参数化意义下唯一极大化固有时。
3. **6.3** **[进阶]**  **二维归一化 Ricci 流与曲率保号性。**
设 $(M^2, g_0)$ 为闭曲面，以 $g_0$ 为初值的度规族 $g(t) = e^{2u(t)} g_0$ 满足归一化二维 Ricci 流 $\partial_t g = 2(\bar K - K_g)g$，其中 $\bar K = \frac{2\pi\chi(M)}{\operatorname{Area}(M, g_0)}$。
(a) 结合共形曲率公式 $K_g = e^{-2u}(K_0 - \Delta_0 u)$，将该流化为标量偏微分方程 $\partial_t u = e^{-2u}(\Delta_0 u - K_0) + \bar K$，并借助 Gauss–Bonnet 定理证明总面积 $A(t) = \int_M e^{2u}\,\mathrm{d} V_{g_0}$ 恒为常数。
(b) 由命题 6.4（二维时 $\operatorname{Scal} = 2K_g$，$|\operatorname{Ric}|^2 = 2K_g^2$）推导归一化流下 Gauss 曲率的演化方程 $\partial_t K_g = \Delta_g K_g + 2 K_g(K_g - \bar K)$，证明若初值 $K_0 > 0$（或 $K_0 < 0$）则该符号沿流始终保持。
4. **6.4** **[进阶]**  **带宇宙学常数的 Einstein 方程与迹反演形式。**
(a) 在任意维数 $n \ge 3$ 中对作用量 $S[g] = \frac{1}{16\pi G}\int_M (\operatorname{Scal} - 2\Lambda)\sqrt{-g}\,\mathrm{d}^n x + S_M$ 变分，求场方程，并对其取迹以用 $T \coloneqq g^{\mu\nu} T_{\mu\nu}$ 表示 $\operatorname{Scal}$。
(b) 当 $n = 4$ 时，推导**迹反演** Einstein 方程

$$
R_{\mu\nu} = 8\pi G\!\left(T_{\mu\nu} - \frac{1}{2}T g_{\mu\nu}\right) + \Lambda g_{\mu\nu}.
$$

由此说明在真空（$T_{\mu\nu} = 0$）但 $\Lambda \neq 0$ 时，任何解必是 Einstein 流形 $\operatorname{Ric} = \Lambda g$（常曲率解分别对应 $\Lambda > 0$ 的 de Sitter 时空与 $\Lambda < 0$ 的反 de Sitter 时空）。
5. **6.5** **[挑战]**  **欧氏 $\mathcal{W}$-熵非负性与紧致不完备 Lorentz 环面。**
(a) 已知 ${\mathbb{R}}^n$ 上关于 Gauss 测度 $\mathrm{d}\mu = (2\pi)^{-n/2}e^{-|x|^2/2}\,\mathrm{d} x$ 的 Gross 对数 Sobolev 不等式：对任意满足 $\int_{{\mathbb{R}}^n} v^2\,\mathrm{d}\mu = 1$ 且 $|\nabla v| \in L^2({\mathbb{R}}^n, \mathrm{d}\mu)$ 的光滑函数 $v$，均有 $\int_{{\mathbb{R}}^n} v^2\ln|v|\,\mathrm{d}\mu \le \int_{{\mathbb{R}}^n} |\nabla v|^2\,\mathrm{d}\mu$，且等号成立当且仅当 $v = \pm e^{a\cdot x - |a|^2}$（$a \in {\mathbb{R}}^n$；其在 Langevin 采样指数收敛中的密度形式见卷十第 15 章）。设光滑函数 $f$ 满足归一化条件 $\int_{{\mathbb{R}}^n}(4\pi\tau)^{-n/2}e^{-f}\,\mathrm{d} x = 1$、有限梯度能量 $\int_{{\mathbb{R}}^n}|\nabla f|^2 e^{-f}\,\mathrm{d} x < \infty$ 以及有限二阶矩 $\int_{{\mathbb{R}}^n}|x|^2 e^{-f}\,\mathrm{d} x < \infty$。通过替换 $v = e^{|x|^2/4 - f/2}$ 先证 $\tau = 1/2$ 时的 $\mathcal{W}(g_{\mathrm{Euc}}, f, 1/2) \ge 0$ 并严格处理交叉项的分部积分，再利用标度不变性证对一切 $\tau > 0$ 有 $\mathcal{W}(g_{\mathrm{Euc}}, f, \tau) \ge 0$，且等号成立当且仅当 $f(x) = \frac{|x - x_0|^2}{4\tau}$（$x_0 \in {\mathbb{R}}^n$）；进一步说明借助紧支截断逼近，不等式 $\mathcal{W}(g_{\mathrm{Euc}}, f, \tau) \ge 0$ 本身可去除有限二阶矩假定而对所有满足归一化与有限梯度能量的光滑 $f$ 成立。
(b) 在 Clifton–Pohl 环面 $T^2 = ({\mathbb{R}}^2 \setminus \{0\})/\langle(u, v) \mapsto (2u, 2v)\rangle$ 上赋予 Lorentz 度规 $g = \frac{2\,\mathrm{d} u\,\mathrm{d} v}{u^2 + v^2}$。计算联络分量 $\Gamma^u_{uu}$，求解沿 $v = 0$ 的类光测地线，证明它在有限仿射参数内不可延拓（故紧致 Lorentz 流形未必测地完备）。
6. **6.6** **[编程]**  **Schwarzschild Kretschmann 标量有限差分验证与径向自由下落。**
编写自包含 Python 代码（仅用 `numpy` 与 `scipy`）：
(a) 直接对 Schwarzschild 度规矩阵 $g_{\mu\nu}(r, \theta)$（$M = 1$）作中心有限差分求 Christoffel 符号 $\Gamma^\mu_{\alpha\beta}$ 与四阶 Riemann 张量 $R^\mu{}_{\nu\rho\sigma}$，缩并计算 Kretschmann 标量 $\mathcal{K}_{\mathrm{num}}(r) = R_{\alpha\beta\gamma\delta} R^{\alpha\beta\gamma\delta}$，在 $r = 6.0, 3.0, 2.01, 1.0$ 处与精确式 $48 M^2/r^6$ 比较（同时观察 $r = 2.01$ 处坐标奇点对有限差分精度的轻微影响及 $r = 1.0$ 视界内部的高精度吻合）；
(b) 对从 $r_0 = 6M$ 静止释放的径向自由落体粒子（能量 $E = \sqrt{1 - 2M/r_0}$，满足 $\frac{\mathrm{d} r}{\mathrm{d}\tau} = -\sqrt{\frac{2M}{r} - \frac{2M}{r_0}}$），数值积分求其穿越视界 $r = 2M$ 及抵达真奇点 $r = 0$ 所需的有限固有时 $\Delta\tau$（并与解析值 $\frac{\pi}{2}\sqrt{r_0^3/(2M)}$ 核对），同时计算外部坐标时 $t(r_0 \to 2.001M)$ 与 $t(r_0 \to 2.00001M)$ 以验证其对数发散。
