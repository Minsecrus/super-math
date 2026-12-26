# 第 1 章 Lagrange 与 Hamilton 力学、Noether 定理与 Hamilton–Jacobi 理论

> [!TIP] 用变分原理与辛相空间统一经典力学的对称性与可积结构
> 本章在变分法（卷三第 15 章）与辛流形（卷五第 8 章）之间建立经典分析力学的完整几何框架，核心推进分为三条主线：
>
> 1. 在位形切丛 $TQ$ 上由固定端点作用量变分导出广义坐标协变的 Euler–Lagrange 方程，辨析完整约束与 Frobenius 不可积非完整约束的动力学差异，并以 Noether 定理系统刻画连续对称性与守恒荷的对应；
> 2. 经由 Legendre 纤维微分同胚跃迁至余切丛相空间 $(T^*Q, \omega)$，统一 Hamilton 正则方程、Poisson 括号、Liouville 相体积守恒、四类生成函数正则变换，并通过 Lie 群动量映射约化导出李–Poisson 括号与刚体 Euler–Poinsot 方程；
> 3. 借助 Hamilton–Jacobi 偏微分方程与 Liouville–Arnold 定理，将 $n$ 个对合首次积分转化为不变环面 ${\mathbb{T}}^n$ 上的作用量–角变量，进而剖析慢变系统的绝热不变量与近可积微扰中的共振小分母障碍。

## 1.1 Hamilton 原理、约束与 Noether 定理

经典力学系统的位形空间建模为一个 $n$ 维光滑流形 $Q$，局部图卡记作广义坐标 $q = (q^1, \dots, q^n)$；切丛 $TQ$ 称为**速度相空间**（velocity phase space），其诱导局部坐标记作 $(q^i, \dot{q}^i)$。下文对重复上下指标默认采用 Einstein 求和约定。

> [!NOTE] 定义 1.1（拉格朗日量与作用量泛函）
> 称光滑函数 $L \in C^\infty(TQ \times {\mathbb{R}})$ 为系统在位形流形 $Q$ 上的**拉格朗日量**（Lagrangian）。对固定时间区间 $[t_0, t_1]$ 与固定端点 $q_0, q_1 \in Q$，记端点固定的光滑路径空间为
>
> $$
> \mathcal{P}(q_0, q_1; [t_0, t_1]) \coloneqq \bigl\{\gamma \in C^\infty([t_0, t_1], Q) : \gamma(t_0) = q_0,\ \gamma(t_1) = q_1\bigr\}.
> $$
>
> 定义该路径空间上的**作用量泛函**（action functional）为
>
> $$
> \mathcal{S}[\gamma] \coloneqq \int_{t_0}^{t_1} L\bigl(\gamma(t), \dot{\gamma}(t), t\bigr)\,\mathrm{d} t. \tag{1.1}
> $$

> [!IMPORTANT] 定理 1.2（Hamilton 原理与 Euler–Lagrange 方程的协变性）
> 1. **（驻定作用量条件）** 路径 $\gamma \in \mathcal{P}(q_0, q_1; [t_0, t_1])$ 是作用量泛函 $\mathcal{S}$ 的临界点（即对任意保持端点不动的单参数光滑变分族 $\gamma_s(t)$ 满足 $\left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=0}\mathcal{S}[\gamma_s] = 0$），当且仅当在任意局部图卡中满足 **Euler–Lagrange 方程**（Euler–Lagrange equations）：
>
> $$
> \mathcal{E}_i(L) \coloneqq \frac{\mathrm{d}}{\mathrm{d} t}\!\left(\frac{\partial L}{\partial \dot{q}^i}\right) - \frac{\partial L}{\partial q^i} = 0 \qquad (i = 1, \dots, n). \tag{1.2}
> $$
> 2. **（广义坐标协变性）** 设 $\tilde{q}^a = \tilde{q}^a(q, t)$ 为光滑可逆的（可含时）坐标变换，置 $\tilde{L}(\tilde{q}, \dot{\tilde{q}}, t) \coloneqq L\bigl(q(\tilde{q}, t), \dot{q}(\tilde{q}, \dot{\tilde{q}}, t), t\bigr)$，则变分算子按余切向量（1-形式）规律协变变换：
>
> $$
> \frac{\mathrm{d}}{\mathrm{d} t}\!\left(\frac{\partial \tilde{L}}{\partial \dot{\tilde{q}}^a}\right) - \frac{\partial \tilde{L}}{\partial \tilde{q}^a}
>     = \frac{\partial q^i}{\partial \tilde{q}^a}\left[\frac{\mathrm{d}}{\mathrm{d} t}\!\left(\frac{\partial L}{\partial \dot{q}^i}\right) - \frac{\partial L}{\partial q^i}\right]. \tag{1.3}
> $$
>
>   特别地，Euler–Lagrange 方程在任意广义坐标变换下形式完全不变。
> 3. **（边界项规范等价）** 对任意光滑函数 $F \in C^\infty(Q \times {\mathbb{R}})$，将拉格朗日量替换为 $L' = L + \frac{\mathrm{d} F(q, t)}{\mathrm{d} t}$ 不改变 Euler–Lagrange 方程。

**证明.** (1) 设局部图卡内变分族为 $q_s^i(t) = q^i(t) + s\,\eta^i(t) + O(s^2)$，其中 $\eta^i \in C_c^\infty((t_0, t_1))$ 满足 $\eta^i(t_0) = \eta^i(t_1) = 0$。对 (1.1) 求导并分部积分，得

$$
\begin{aligned}
\left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=0}\mathcal{S}[q_s]
  &= \int_{t_0}^{t_1} \left(\frac{\partial L}{\partial q^i}\eta^i + \frac{\partial L}{\partial \dot{q}^i}\dot{\eta}^i\right)\mathrm{d} t \\
  &= \left[\frac{\partial L}{\partial \dot{q}^i}\eta^i\right]_{t_0}^{t_1}
   + \int_{t_0}^{t_1} \left(\frac{\partial L}{\partial q^i} - \frac{\mathrm{d}}{\mathrm{d} t}\frac{\partial L}{\partial \dot{q}^i}\right)\eta^i\,\mathrm{d} t.
\end{aligned}
$$

边界项因 $\eta^i(t_0) = \eta^i(t_1) = 0$ 而为零；由变分法基本引理（卷三第 15 章），右端积分对一切 $\eta^i \in C_c^\infty((t_0, t_1))$ 为零当且仅当 (1.2) 逐点成立。

(2) 速度变换为 $\dot{q}^i = \frac{\partial q^i}{\partial \tilde{q}^b}\dot{\tilde{q}}^b + \frac{\partial q^i}{\partial t}$，故 $\frac{\partial \dot{q}^i}{\partial \dot{\tilde{q}}^a} = \frac{\partial q^i}{\partial \tilde{q}^a}$ 且

$$
\frac{\partial \dot{q}^i}{\partial \tilde{q}^a}
  = \frac{\partial^2 q^i}{\partial \tilde{q}^a \partial \tilde{q}^b}\dot{\tilde{q}}^b + \frac{\partial^2 q^i}{\partial \tilde{q}^a \partial t}
  = \frac{\mathrm{d}}{\mathrm{d} t}\!\left(\frac{\partial q^i}{\partial \tilde{q}^a}\right).
$$

由链式法则，$\frac{\partial \tilde{L}}{\partial \dot{\tilde{q}}^a} = \frac{\partial L}{\partial \dot{q}^i}\frac{\partial q^i}{\partial \tilde{q}^a}$ 与 $\frac{\partial \tilde{L}}{\partial \tilde{q}^a} = \frac{\partial L}{\partial q^i}\frac{\partial q^i}{\partial \tilde{q}^a} + \frac{\partial L}{\partial \dot{q}^i}\frac{\partial \dot{q}^i}{\partial \tilde{q}^a}$。对前者求全时间导数再减去后者，含 $\frac{\mathrm{d}}{\mathrm{d} t}(\frac{\partial q^i}{\partial \tilde{q}^a})$ 的两项严格相消，直接得到 (1.3)。因 Jacobian 矩阵 $(\frac{\partial q^i}{\partial \tilde{q}^a})$ 可逆，$\mathcal{E}_a(\tilde{L}) = 0 \iff \mathcal{E}_i(L) = 0$。

(3) 替换后新作用量仅增加与路径内部无关的端点常数 $\mathcal{S}'[\gamma] = \mathcal{S}[\gamma] + F(q_1, t_1) - F(q_0, t_0)$，故变分完全相同（也可直接验证 $\mathcal{E}_i(\dot{F}) \equiv 0$）。 $\blacksquare$

实际力学系统往往受几何或运动学约束限制，须严格区分可积约束与不可积约束的变分机制。

> [!IMPORTANT] 命题 1.3（完整约束、非完整约束与 d'Alembert–Lagrange 原理）
> 1. **（完整约束与乘子等价性）** 设系统受 $m$ 个独立**完整约束**（holonomic constraints）$f_\alpha(q, t) = 0$（$\alpha = 1, \dots, m$，$\operatorname{rank}(\frac{\partial f_\alpha}{\partial q^i}) = m$），定义时刻 $t$ 的光滑子流形 $S_t \subset Q$。增广拉格朗日量 $L' \coloneqq L + \lambda^\alpha f_\alpha$ 导出的乘子方程 $\mathcal{E}_i(L) = \lambda^\alpha \frac{\partial f_\alpha}{\partial q^i}$ 连同 $f_\alpha = 0$，与将 $L$ 直接拉回至 $S_t$ 上 $(n - m)$ 个独立广义坐标后的无约束 Euler–Lagrange 方程等价。
> 2. **（非完整约束与 d'Alembert–Lagrange 方程）** 设系统受 $m$ 个线性速度约束 $\omega_\alpha(\dot{q}) \coloneqq a_{\alpha i}(q)\dot{q}^i = 0$（$\alpha = 1, \dots, m$），其中 $\omega_1, \dots, \omega_m \in \Omega^1(Q)$ 逐点线性无关，定义秩 $(n-m)$ 的光滑分布 $\mathcal{D} \coloneqq \bigcap_{\alpha=1}^m \ker\omega_\alpha \subset TQ$。由 Frobenius 定理（卷五第 2 章），该约束可局部积分化为完整约束当且仅当分布 $\mathcal{D}$ 对合（即 $\mathrm{d}\omega_\alpha|_{\mathcal{D}} = 0$）；否则称为**非完整约束**（nonholonomic constraint）。理想非完整约束遵循 **Lagrange–d'Alembert 原理**（要求虚位移 $\delta q \in \mathcal{D}_q$ 满足 $a_{\alpha i}(q)\delta q^i = 0$）：
>
> $$
> \frac{\mathrm{d}}{\mathrm{d} t}\!\left(\frac{\partial L}{\partial \dot{q}^i}\right) - \frac{\partial L}{\partial q^i} = \lambda^\alpha a_{\alpha i}(q),
>     \qquad a_{\alpha i}(q)\dot{q}^i = 0. \tag{1.4}
> $$
> 3. **（与 vakonomic 变分方程的本质差异）** 若改对约束泛函 $\tilde{\mathcal{S}}[q, \mu] \coloneqq \int_{t_0}^{t_1} (L + \mu^\alpha a_{\alpha i}(q)\dot{q}^i)\,\mathrm{d} t$ 作自由变分，则得 **vakonomic 方程**：
>
> $$
> \mathcal{E}_i(L) = -\dot{\mu}^\alpha a_{\alpha i} + \mu^\alpha\left(\frac{\partial a_{\alpha j}}{\partial q^i} - \frac{\partial a_{\alpha i}}{\partial q^j}\right)\dot{q}^j. \tag{1.5}
> $$
>
>   右端第二项即外微分曲率 $-\mu^\alpha(\iota_{\dot{q}}\mathrm{d}\omega_\alpha)_i$。当 $\mathcal{D}$ 不可积时，该项可能对允许虚位移做非零虚功，故 (1.4) 与 (1.5) 一般给出不同的动力学轨线；刚体无滑动滚动等物理力学系统遵从 (1.4)，而非 (1.5)。

**证明.** (1) 利用子流形适配坐标，令前 $n-m$ 个坐标 $u^1, \dots, u^{n-m}$ 参数化 $S_t$，后 $m$ 个坐标取为 $v^\alpha = f_\alpha(q, t)$。由定理 1.2(2) 的协变性，在 $(u, v)$ 坐标下 $L' = L(u, v, \dot{u}, \dot{v}, t) + \lambda^\alpha v^\alpha$。对 $u^r$ 的方程为 $\mathcal{E}_r(L) = 0$，将 $v^\alpha \equiv 0, \dot{v}^\alpha \equiv 0$ 代入即得约束拉回拉格朗日量 $L|_{TS_t}$ 的无约束方程；对 $v^\alpha$ 的方程 $\mathcal{E}_\alpha(L) = \lambda^\alpha$ 仅用于反解约束反力乘子 $\lambda^\alpha$。

(2) 理想约束力 $R_i$ 对一切满足 $a_{\alpha i}\delta q^i = 0$ 的允许虚位移做零虚功：$R_i\delta q^i = 0$。由有限维线性代数中的零化子定理，余向量 $R$ 必落入 $\{\omega_\alpha\}$ 的线性张成空间，即存在乘子 $\lambda^\alpha(t)$ 使 $R_i = \lambda^\alpha a_{\alpha i}(q)$。将该约束力并入变分式 $\int (\mathcal{E}_i(L) - R_i)\delta q^i\,\mathrm{d} t = 0$ 立得 (1.4)。

(3) 直接对 $\tilde{L} = L + \mu^\alpha a_{\alpha j}(q)\dot{q}^j$ 计算 $\mathcal{E}_i(\tilde{L}) = 0$：

$$
\frac{\mathrm{d}}{\mathrm{d} t}\!\left(\frac{\partial L}{\partial \dot{q}^i} + \mu^\alpha a_{\alpha i}\right) - \frac{\partial L}{\partial q^i} - \mu^\alpha\frac{\partial a_{\alpha j}}{\partial q^i}\dot{q}^j = 0.
$$

展开 $\frac{\mathrm{d}}{\mathrm{d} t}(\mu^\alpha a_{\alpha i}) = \dot{\mu}^\alpha a_{\alpha i} + \mu^\alpha \frac{\partial a_{\alpha i}}{\partial q^j}\dot{q}^j$ 并移项即得 (1.5)。若约束完整，可将其写成等价形式 $\omega_\alpha = \mathrm{d} f_\alpha$，此时交叉导数项 $\frac{\partial a_{\alpha j}}{\partial q^i} - \frac{\partial a_{\alpha i}}{\partial q^j} \equiv 0$，令 $\lambda^\alpha \coloneqq -\dot{\mu}^\alpha$ 即重合；非完整情形下至少一个 $\mathrm{d}\omega_\alpha|_{\mathcal{D}}$ 不恒为零，上述化简一般不成立（具体斜坡滚动圆盘检验见习题 1.1）。 $\blacksquare$

分析力学的核心结构之一，是将作用量的连续对称群与运动守恒律建立严格对应。

> [!IMPORTANT] 定理 1.4（Noether 第一定理）
> 设单参数光滑变换族 $(t, q) \mapsto (t_\varepsilon, q_\varepsilon)$（允许生成元依赖速度）在 $\varepsilon = 0$ 处为恒等映射，其无穷小生成元为
>
> $$
> \tau \coloneqq \left.\frac{\partial t_\varepsilon}{\partial \varepsilon}\right|_{\varepsilon=0},
>   \qquad
>   \eta^i \coloneqq \left.\frac{\partial q_\varepsilon^i}{\partial \varepsilon}\right|_{\varepsilon=0}.
> $$
>
> 若该变换构成拉格朗日量 $L$ 的**准对称**（quasi-symmetry），即存在光滑函数 $K(q, \dot{q}, t)$ 使得对任意光滑路径（无需满足运动方程）恒有
>
> $$
> \left.\frac{\mathrm{d}}{\mathrm{d} \varepsilon}\right|_{\varepsilon=0}\!\left[L\!\left(q_\varepsilon, \frac{\mathrm{d} q_\varepsilon}{\mathrm{d} t_\varepsilon}, t_\varepsilon\right)\frac{\mathrm{d} t_\varepsilon}{\mathrm{d} t}\right]
>   = \frac{\mathrm{d} K}{\mathrm{d} t}, \tag{1.6}
> $$
>
> 则沿 Euler–Lagrange 方程 (1.2) 的任意解曲线，**Noether 守恒荷**（Noether charge）
>
> $$
> Q \coloneqq \frac{\partial L}{\partial \dot{q}^i}\bigl(\eta^i - \dot{q}^i \tau\bigr) + L\tau - K \tag{1.7}
> $$
>
> 满足 $\frac{\mathrm{d} Q}{\mathrm{d} t} = 0$。

**证明.** 引入保持时间参数不动的**特征变分**（characteristic variation）$\bar{\delta}q^i \coloneqq \eta^i - \dot{q}^i\tau$。按链式法则展开 $q_\varepsilon^i(t) = q^i(t_\varepsilon) + \varepsilon\bar{\delta}q^i(t) + O(\varepsilon^2)$，并对 $t_\varepsilon = t + \varepsilon\tau + O(\varepsilon^2)$ 计算速度变分：

$$
\frac{\mathrm{d} q_\varepsilon^i}{\mathrm{d} t_\varepsilon}
  = \frac{\dot{q}^i + \varepsilon\dot{\eta}^i}{1 + \varepsilon\dot{\tau}} + O(\varepsilon^2)
  = \dot{q}^i + \varepsilon\bigl(\dot{\eta}^i - \dot{q}^i\dot{\tau}\bigr) + O(\varepsilon^2)
  = \dot{q}^i + \varepsilon\Bigl(\frac{\mathrm{d}}{\mathrm{d} t}\bar{\delta}q^i + \ddot{q}^i\tau\Bigr) + O(\varepsilon^2).
$$

将上式代入 (1.6) 左端展开：

$$
\begin{aligned}
\text{LHS}
  &= \frac{\partial L}{\partial q^i}(\bar{\delta}q^i + \dot{q}^i\tau)
   + \frac{\partial L}{\partial \dot{q}^i}\Bigl(\frac{\mathrm{d}}{\mathrm{d} t}\bar{\delta}q^i + \ddot{q}^i\tau\Bigr)
   + \frac{\partial L}{\partial t}\tau + L\dot{\tau} \\
  &= \frac{\partial L}{\partial q^i}\bar{\delta}q^i
   + \frac{\partial L}{\partial \dot{q}^i}\frac{\mathrm{d}}{\mathrm{d} t}\bar{\delta}q^i
   + \frac{\mathrm{d}}{\mathrm{d} t}(L\tau).
\end{aligned}
$$

再利用恒等式 $\frac{\partial L}{\partial \dot{q}^i}\frac{\mathrm{d}}{\mathrm{d} t}\bar{\delta}q^i = \frac{\mathrm{d}}{\mathrm{d} t}\!\left(\frac{\partial L}{\partial \dot{q}^i}\bar{\delta}q^i\right) - \left(\frac{\mathrm{d}}{\mathrm{d} t}\frac{\partial L}{\partial \dot{q}^i}\right)\bar{\delta}q^i$，与右端 $\frac{\mathrm{d} K}{\mathrm{d} t}$ 移项合并，即得离壳恒等式（off-shell Noether identity）：

$$
\frac{\mathrm{d}}{\mathrm{d} t}\!\left[\frac{\partial L}{\partial \dot{q}^i}\bar{\delta}q^i + L\tau - K\right]
  = \left[\frac{\mathrm{d}}{\mathrm{d} t}\!\left(\frac{\partial L}{\partial \dot{q}^i}\right) - \frac{\partial L}{\partial q^i}\right]\bar{\delta}q^i. \tag{1.8}
$$

沿任意满足 Euler–Lagrange 方程 (1.2) 的轨线，右端为零，从而 $\frac{\mathrm{d} Q}{\mathrm{d} t} = 0$。 $\blacksquare$

由定理 1.4 立刻读出全部基本经典守恒律（具体检验见习题 1.2）：
(1) 空间平移不变（$\tau = 0,\ \eta = \mathbf{n},\ K = 0$）给出总线性动量 $P_{\mathbf{n}} = \mathbf{n}\cdot \sum_a \mathbf{p}_a$ 守恒；
(2) 空间旋转不变（$\tau = 0,\ \eta = \mathbf{n}\times \mathbf{r},\ K = 0$）给出总角动量 $L_{\mathbf{n}} = \mathbf{n}\cdot \sum_a (\mathbf{r}_a \times \mathbf{p}_a)$ 守恒；
(3) 自治系统的时间平移不变（$\tau = 1,\ \eta = 0,\ K = 0$）给出广义能量 $E \coloneqq \dot{q}^i\frac{\partial L}{\partial \dot{q}^i} - L$ 守恒（取反号 $Q = -E$）；
(4) Galilei 助推 $\mathbf{r}_a \mapsto \mathbf{r}_a + \varepsilon \mathbf{v} t$ 是典型 $K \neq 0$ 准对称，导出质心匀速运动守恒量 $\mathbf{G} = \mathbf{P}t - M\mathbf{R}$。

此外，定理 1.4 的证明对依赖速度的**动力学隐藏对称性**（dynamical symmetry）同样严格有效。

#### 例 1.5（Kepler 问题的隐藏对称性与 Laplace–Runge–Lenz 向量）

考虑三维 Kepler 问题 $L(\mathbf{r}, \dot{\mathbf{r}}) = \frac{1}{2}m\dot{\mathbf{r}}^2 + \frac{k}{r}$（$m, k > 0,\ r = \norm{\mathbf{r}}$）。任取常向量 $\mathbf{e} \in {\mathbb{R}}^3$，考察时间不变（$\tau = 0$）的速度依赖无穷小变换

$$
\eta = \delta\mathbf{r} \coloneqq 2(\mathbf{e}\cdot\mathbf{r})\dot{\mathbf{r}} - (\mathbf{e}\cdot\dot{\mathbf{r}})\mathbf{r} - (\mathbf{r}\cdot\dot{\mathbf{r}})\mathbf{e}.
$$

在任意光滑路径上（完全无需使用运动方程）直接计算 $\delta L = -\frac{k}{r^3}\mathbf{r}\cdot\delta\mathbf{r} + m\dot{\mathbf{r}}\cdot\frac{\mathrm{d}}{\mathrm{d} t}(\delta\mathbf{r})$：

$$
\begin{aligned}
m\dot{\mathbf{r}}\cdot\delta\dot{\mathbf{r}}
  &= m\bigl[2(\mathbf{e}\cdot\mathbf{r})(\dot{\mathbf{r}}\cdot\ddot{\mathbf{r}})
    - (\mathbf{r}\cdot\dot{\mathbf{r}})(\mathbf{e}\cdot\ddot{\mathbf{r}})
    - (\mathbf{r}\cdot\ddot{\mathbf{r}})(\mathbf{e}\cdot\dot{\mathbf{r}})\bigr] \\
  &= \frac{\mathrm{d}}{\mathrm{d} t}\bigl[m\dot{\mathbf{r}}^2(\mathbf{e}\cdot\mathbf{r}) - m(\mathbf{r}\cdot\dot{\mathbf{r}})(\mathbf{e}\cdot\dot{\mathbf{r}})\bigr], \\
  -\frac{k}{r^3}\mathbf{r}\cdot\delta\mathbf{r}
  &= \frac{k}{r^3}\bigl[(\mathbf{e}\cdot\dot{\mathbf{r}})r^2 - (\mathbf{e}\cdot\mathbf{r})(\mathbf{r}\cdot\dot{\mathbf{r}})\bigr]
   = \frac{\mathrm{d}}{\mathrm{d} t}\!\left(k\frac{\mathbf{e}\cdot\mathbf{r}}{r}\right).
\end{aligned}
$$

其中动能变分里 $(\mathbf{e}\cdot\dot{\mathbf{r}})\dot{\mathbf{r}}^2$ 的系数 $2 - 1 - 1 = 0$ 严格相消。因此 $\delta L = \frac{\mathrm{d} K}{\mathrm{d} t}$ 离壳恒成立，边界项为

$$
K = m\dot{\mathbf{r}}^2(\mathbf{e}\cdot\mathbf{r}) - m(\mathbf{r}\cdot\dot{\mathbf{r}})(\mathbf{e}\cdot\dot{\mathbf{r}}) + k\frac{\mathbf{e}\cdot\mathbf{r}}{r}.
$$

由定理 1.4，对应的 Noether 守恒荷为

$$
Q = m\dot{\mathbf{r}}\cdot\delta\mathbf{r} - K
    = \frac{1}{m}\mathbf{e}\cdot\Bigl(\mathbf{p}\times\mathbf{L} - mk\frac{\mathbf{r}}{r}\Bigr),
$$

其中 $\mathbf{p} = m\dot{\mathbf{r}},\ \mathbf{L} = \mathbf{r}\times\mathbf{p}$。由于 $\mathbf{e} \in {\mathbb{R}}^3$ 任意，这给出了 **Laplace–Runge–Lenz 向量**

$$
\mathbf{A} \coloneqq \mathbf{p}\times\mathbf{L} - mk\frac{\mathbf{r}}{r} \tag{1.9}
$$

的精确守恒。该向量指向椭圆轨道的近日点且满足 $\mathbf{A}\cdot\mathbf{L} = 0$ 与 $\norm{\mathbf{A}} = mke$（$e$ 为轨道偏心率），其对应的隐藏对称群在负能量面构成 $\mathrm{SO}(4)$（详见习题 1.3）。

> **注 1.6（Noether 第二定理预告：局部规范对称性与微分恒等式）**：
定理 1.4 对应有限维全局李群对称（参数 $\varepsilon$ 为常数）。若作用量在依赖任意光滑函数 $\epsilon^a(t)$（及其有限阶导数）的无穷维**局部规范对称**（local gauge symmetry）下不变，则令 $\epsilon^a(t)$ 具紧支集并在 (1.8) 两端对 $[t_0, t_1]$ 积分：边界项自动消失，分部积分后得到 Euler–Lagrange 表达式之间必须满足的**离壳微分恒等式**：电磁场与 Yang–Mills 理论给出 $D_\mu D_\nu F^{\mu\nu} \equiv 0$，广义相对论给出缩并 Bianchi 恒等式 $\nabla_\mu G^{\mu\nu} \equiv 0$。这类系统的速度 Hessian $\frac{\partial^2 L}{\partial\dot{q}^i\partial\dot{q}^j}$ 必然退化（奇异拉格朗日量），其严格约束量子化与 BRST 上同调构成本卷第 16 章的核心内容。

## 1.2 Legendre 变换、Poisson 括号与刚体 Euler 方程

从二阶速度方程转向一阶辛相空间流的关键桥梁，是切丛 $TQ$ 与余切丛 $T^*Q$ 之间的纤维 Legendre 映射。

> [!NOTE] 定义 1.7（Legendre 变换与超正则拉格朗日量）
> 给定拉格朗日量 $L \in C^\infty(TQ \times {\mathbb{R}})$，定义其**纤维导数**（**Legendre 映射**，Legendre transform）$\mathbb{F}L_t : TQ \to T^*Q$ 为在每条纤维 $T_q Q$ 上取垂直微分：
>
> $$
> \mathbb{F}L_t(q, \dot{q}) \coloneqq (q, p), \qquad p_i \coloneqq \frac{\partial L}{\partial \dot{q}^i}(q, \dot{q}, t), \tag{1.10}
> $$
>
> 其中 $p_i$ 称为与 $q^i$ 共轭的**广义动量**（generalized momentum）。若速度 Hessian 矩阵 $\bigl(\frac{\partial^2 L}{\partial \dot{q}^i \partial \dot{q}^j}\bigr)$ 处处非退化，则称 $L$ **正则**（regular）；若 $\mathbb{F}L_t : TQ \to T^*Q$ 是全局微分同胚，则称 $L$ **超正则**（hyperregular），此时在 $T^*Q \times {\mathbb{R}}$ 上良定义**哈密顿量**（Hamiltonian）：
>
> $$
> H(q, p, t) \coloneqq \bigl[p_i \dot{q}^i - L(q, \dot{q}, t)\bigr]\Big|_{\dot{q} = (\mathbb{F}L_t)^{-1}(q, p)}. \tag{1.11}
> $$

余切丛 $T^*Q$ 天然携带典范**Liouville 1-形式** $\theta \coloneqq p_i\,\mathrm{d} q^i$ 与典范**辛 2-形式** $\omega \coloneqq -\mathrm{d}\theta = \mathrm{d} q^i \wedge \mathrm{d} p_i$（卷五第 8 章）。这一辛结构完全决定了正则动力学与相体积守恒。

> [!IMPORTANT] 定理 1.8（Hamilton 方程、Poisson 括号与 Liouville 定理）
> 设 $L$ 超正则且 $H$ 由 (1.11) 定义。
>
> 1. **（Hamilton 正则方程）** 曲线 $q(t)$ 满足 Euler–Lagrange 方程 (1.2) 当且仅当 $(q(t), p(t)) = \mathbb{F}L_t(q(t), \dot{q}(t))$ 满足 **Hamilton 方程**：
>
> $$
> \dot{q}^i = \frac{\partial H}{\partial p_i}, \qquad
>     \dot{p}_i = -\frac{\partial H}{\partial q^i} \qquad (i = 1, \dots, n), \tag{1.12}
> $$
>
>   在几何上即由 $\iota_{X_H}\omega = \mathrm{d} H$ 唯一确定的 Hamilton 向量场 $X_H$ 的积分曲线。
> 2. **（Poisson 代数）** 在 $C^\infty(T^*Q)$ 上定义典范**Poisson 括号**（Poisson bracket）：
>
> $$
> \{f, g\} \coloneqq \omega(X_f, X_g) = \sum_{i=1}^n \left(\frac{\partial f}{\partial q^i}\frac{\partial g}{\partial p_i} - \frac{\partial f}{\partial p_i}\frac{\partial g}{\partial q^i}\right). \tag{1.13}
> $$
>
>   则 $\{\cdot, \cdot\}$ 满足双线性、反对称性、Leibniz 导子律 $\{f, gh\} = \{f, g\}h + g\{f, h\}$ 与 Jacobi 恒等式 $\{f, \{g, h\}\} + \{g, \{h, f\}\} + \{h, \{f, g\}\} = 0$。沿任意 Hamilton 轨线，可观测量 $f(q, p, t)$ 满足演化方程 $\frac{\mathrm{d} f}{\mathrm{d} t} = \{f, H\} + \frac{\partial f}{\partial t}$；特别地，不含时函数 $I$ 是首次积分当且仅当 $\{I, H\} = 0$，且任意两个首次积分的 Poisson 括号仍是首次积分（Poisson 定理）。
> 3. **（Liouville 相体积定理）** 设 $\Phi_t$ 为 $X_H$ 生成的局部相流，则 $\Phi_t^*\omega = \omega$（保辛映射），从而保持 Liouville 体积形式
>
> $$
> \Omega_L \coloneqq \frac{(-1)^{n(n-1)/2}}{n!}\,\omega^{\wedge n} = \mathrm{d} q^1 \wedge \cdots \wedge \mathrm{d} q^n \wedge \mathrm{d} p_1 \wedge \cdots \wedge \mathrm{d} p_n.
> $$
>
>   因此相空间中任意可测区域在 Hamilton 流下体积严格不变。

**证明.** (1) 对 (1.11) 取全微分，并利用 $p_i = \frac{\partial L}{\partial \dot{q}^i}$ 消去 $\mathrm{d}\dot{q}^i$ 系数：

$$
\mathrm{d} H = \dot{q}^i\,\mathrm{d} p_i + \Bigl(p_i - \frac{\partial L}{\partial \dot{q}^i}\Bigr)\mathrm{d}\dot{q}^i - \frac{\partial L}{\partial q^i}\,\mathrm{d} q^i - \frac{\partial L}{\partial t}\,\mathrm{d} t
  = \dot{q}^i\,\mathrm{d} p_i - \frac{\partial L}{\partial q^i}\,\mathrm{d} q^i - \frac{\partial L}{\partial t}\,\mathrm{d} t.
$$

比较系数立即得 $\frac{\partial H}{\partial p_i} = \dot{q}^i$、$\frac{\partial H}{\partial q^i} = -\frac{\partial L}{\partial q^i}$ 及 $\frac{\partial H}{\partial t} = -\frac{\partial L}{\partial t}$。由此 Euler–Lagrange 方程 $\dot{p}_i = \frac{\partial L}{\partial q^i}$ 精确等价于 $\dot{p}_i = -\frac{\partial H}{\partial q^i}$。对 $X_H = \frac{\partial H}{\partial p_i}\partial_{q^i} - \frac{\partial H}{\partial q^i}\partial_{p_i}$ 计算内积即验证 $\iota_{X_H}(\mathrm{d} q^i \wedge \mathrm{d} p_i) = \frac{\partial H}{\partial p_i}\mathrm{d} p_i + \frac{\partial H}{\partial q^i}\mathrm{d} q^i = \mathrm{d} H$。

(2) 反对称性与 Leibniz 律直接由定义 (1.13) 读出。Jacobi 恒等式源于外微分闭性 $\mathrm{d}\omega = 0$（亦可利用导子对易子 $[X_f, X_g] = -X_{\{f, g\}}$ 展开验证二阶导数全部抵消）。沿流由链式法则得 $\frac{\mathrm{d} f}{\mathrm{d} t} = \frac{\partial f}{\partial q^i}\dot{q}^i + \frac{\partial f}{\partial p_i}\dot{p}_i + \frac{\partial f}{\partial t} = \{f, H\} + \frac{\partial f}{\partial t}$。若 $\{I_1, H\} = \{I_2, H\} = 0$，由 Jacobi 恒等式有 $\{\{I_1, I_2\}, H\} = -\{\{I_2, H\}, I_1\} - \{\{H, I_1\}, I_2\} = 0$。

(3) 由 Cartan 魔术公式及 $\mathrm{d}\omega = 0$、$\iota_{X_H}\omega = \mathrm{d} H$：

$$
\mathcal{L}_{X_H}\omega = \mathrm{d}(\iota_{X_H}\omega) + \iota_{X_H}(\mathrm{d}\omega) = \mathrm{d}(\mathrm{d} H) + 0 = 0.
$$

故 $\frac{\mathrm{d}}{\mathrm{d} t}(\Phi_t^*\omega) = \Phi_t^*(\mathcal{L}_{X_H}\omega) = 0$，即 $\Phi_t^*\omega = \omega$。由于 $\Omega_L$ 是 $\omega$ 的 $n$ 次外积常数倍，拉回保持外积故 $\Phi_t^*\Omega_L = \Omega_L$（在局部坐标下等价于相流散度 $\operatorname{div}(X_H) = \sum_i (\frac{\partial^2 H}{\partial q^i\partial p_i} - \frac{\partial^2 H}{\partial p_i\partial q^i}) = 0$）。 $\blacksquare$

由 Liouville 定理立刻导出一个经典拓扑推论：若自治 Hamilton 流的某个不变区域 $\mathcal{U}$ 具有有限相体积，则由**Poincaré 回归定理**（Poincaré recurrence theorem），$\mathcal{U}$ 中几乎所有点都将无穷次返回其任意小邻域。

在相空间上，比位形坐标变换更广的对称变换是保持辛形式（进而保持 Hamilton 方程结构）的正则变换。

> [!IMPORTANT] 命题 1.9（正则变换、辛群 $\mathrm{Sp}(2n, {\mathbb{R}})$ 与四类生成函数）
> 1. **（辛矩阵判准）** 记 $z = (q, p)^\top \in {\mathbb{R}}^{2n}$ 与标准辛矩阵 $J \coloneqq \bigl(\begin{smallmatrix} 0 & I_n \\ -I_n & 0 \end{smallmatrix}\bigr)$。光滑微分同胚 $\Psi : z \mapsto Z = (Q, P)^\top$ 称为**正则变换**（canonical transformation，即 $\Psi^*\omega = \omega$），当且仅当其 Jacobian 矩阵 $M(z) \coloneqq \frac{\partial Z}{\partial z}$ 逐点属于**实辛群**（real symplectic group）
>
> $$
> \mathrm{Sp}(2n, {\mathbb{R}}) \coloneqq \bigl\{ M \in \mathrm{GL}(2n, {\mathbb{R}}) : M^\top J M = J \bigr\}. \tag{1.14}
> $$
>
>   等价地，基本 Poisson 括号保持不变：$\{Q^i, Q^j\} = \{P_i, P_j\} = 0,\ \{Q^i, P_j\} = \delta^i_j$。
> 2. **（四类生成函数）** 若含时正则变换 $(q, p) \mapsto (Q, P)$ 将哈密顿量 $H(q, p, t)$ 映为新哈密顿量 $K(Q, P, t)$，则在单连通局部区域内，Poincaré–Cartan 1-形式之差必为恰当微分：
>
> $$
> \bigl(p_i\,\mathrm{d} q^i - H\,\mathrm{d} t\bigr) - \bigl(P_i\,\mathrm{d} Q^i - K\,\mathrm{d} t\bigr) = \mathrm{d} F. \tag{1.15}
> $$
>
>   选取新旧变量中的 $n$ 对独立坐标作为自变量并作 Legendre 替换，得到全部四类**生成函数**（generating functions），均满足 $K = H + \frac{\partial F_a}{\partial t}$，关系如表 1.1所示。



**表 1.1：四类正则变换生成函数及其偏导关系**



| 类型 | 定义与自变量 | 坐标–动量关系 | 非退化条件 |
| --- | --- | --- | --- |
| 第一类 | $F_1(q, Q, t)$ | $p_i = \frac{\partial F_1}{\partial q^i},\ P_i = -\frac{\partial F_1}{\partial Q^i}$ | $\det\bigl(\frac{\partial^2 F_1}{\partial q^i \partial Q^j}\bigr)\neq 0$ |
| [2.5pt] 第二类 | $F_2(q, P, t) = F_1 + P_i Q^i$ | $p_i = \frac{\partial F_2}{\partial q^i},\ Q^i = \frac{\partial F_2}{\partial P_i}$ | $\det\bigl(\frac{\partial^2 F_2}{\partial q^i \partial P_j}\bigr)\neq 0$ |
| [2.5pt] 第三类 | $F_3(p, Q, t) = F_1 - p_i q^i$ | $q^i = -\frac{\partial F_3}{\partial p_i},\ P_i = -\frac{\partial F_3}{\partial Q^i}$ | $\det\bigl(\frac{\partial^2 F_3}{\partial p_i \partial Q^j}\bigr)\neq 0$ |
| [2.5pt] 第四类 | $F_4(p, P, t) = F_1 - p_i q^i + P_i Q^i$ | $q^i = -\frac{\partial F_4}{\partial p_i},\ Q^i = \frac{\partial F_4}{\partial P_i}$ | $\det\bigl(\frac{\partial^2 F_4}{\partial p_i \partial P_j}\bigr)\neq 0$ |

**证明.** (1) 在坐标表示下 $\omega(u, v) = u^\top J v$，故 $(\Psi^*\omega)_z(u, v) = (Mu)^\top J (Mv) = u^\top (M^\top J M) v$，其恒等于 $u^\top J v$ 当且仅当 $M^\top J M = J$。又因对任意函数 $f, g$ 有 $\{f, g\} = (\nabla_z f)^\top J (\nabla_z g)$，令 $f, g$ 遍历新坐标分量即得 $(M J M^\top)_{ab} = \{Z_a, Z_b\}$；而 $M^\top J M = J \iff M J M^\top = J$（由 $J^{-1} = -J$ 两边取逆立证）。

(2) 固定时刻下 $\Psi^*\omega = \omega$ 即 $\mathrm{d}(p_i\,\mathrm{d} q^i - P_i\,\mathrm{d} Q^i) = 0$，由 Poincaré 引理局部存在 $F_1$ 使 $p_i\,\mathrm{d} q^i - P_i\,\mathrm{d} Q^i = \mathrm{d} F_1$（含时情形由修正作用量变分 $\delta\int(p_i\dot{q}^i - H)\,\mathrm{d} t = \delta\int(P_i\dot{Q}^i - K + \frac{\mathrm{d} F}{\mathrm{d} t})\,\mathrm{d} t$ 给出 (1.15)）。以第二类为例，将 $P_i\,\mathrm{d} Q^i = \mathrm{d}(P_i Q^i) - Q^i\,\mathrm{d} P_i$ 代入 (1.15) 并置 $F_2 \coloneqq F_1 + P_i Q^i$，得

$$
p_i\,\mathrm{d} q^i + Q^i\,\mathrm{d} P_i + (K - H)\,\mathrm{d} t = \mathrm{d} F_2(q, P, t).
$$

逐项比较系数即得表 1.1第二行；其余三类同理。非退化条件由隐函数定理保证可局部反解 $(Q, P)$ 为 $(q, p)$ 的光滑函数。 $\blacksquare$

切丛 Lagrange 力学、余切丛 Hamilton 力学、正则变换与 Lie 群动量映射约化之间的几何关联可统一概括为如下交换图：

![矢量示意图](./figures/tikz-b399adf904.svg)

当位形流形 $Q = G$ 是一个 Lie 群且拉格朗日量具有左 $G$-不变性时，余切丛 $T^*G$ 可通过左平移全局平凡化为 $G \times {\mathfrak{g}}^*$，从而经由动量映射约化（卷五第 8 章）把 $2\dim G$ 维正则动力学压缩为对偶李代数 ${\mathfrak{g}}^*$ 上的非正则 Poisson 动力学。

> [!IMPORTANT] 定理 1.10（李–Poisson 括号与刚体 Euler–Poinsot 方程）
> 1. **（李–Poisson 约化）** 设 $G$ 为 Lie 群，李代数为 ${\mathfrak{g}}$，对偶空间为 ${\mathfrak{g}}^*$。在左平凡化 $T^*G \cong G \times {\mathfrak{g}}^*$ 下，典范辛结构向商空间 $T^*G/G \cong {\mathfrak{g}}^*$ 诱导（负）**李–Poisson 括号**（Lie–Poisson bracket）：
>
> $$
> \{F, H\}_{\mathrm{LP}}(\mu) \coloneqq -\bigl\langle \mu,\ [\mathrm{d} F(\mu),\ \mathrm{d} H(\mu)]_{{\mathfrak{g}}} \bigr\rangle \qquad (\mu \in {\mathfrak{g}}^*), \tag{1.16}
> $$
>
>   其中 $\mathrm{d} F(\mu) \in ({\mathfrak{g}}^*)^* \cong {\mathfrak{g}}$ 表示微分映射。对左不变哈密顿量 $H \in C^\infty({\mathfrak{g}}^*)$，约化演化方程为
>
> $$
> \dot{\mu} = \operatorname{ad}^*_{\mathrm{d} H(\mu)}\mu, \tag{1.17}
> $$
>
>   其辛叶恰为余伴随轨道 $\mathcal{O}_\mu \coloneqq \{\operatorname{Ad}^*_g\mu : g \in G\} \subset {\mathfrak{g}}^*$ 的连通分支。
> 2. **（刚体 Euler–Poinsot 方程）** 专化至自由刚体构型群 $G = \mathrm{SO}(3)$，利用帽同构 $({\mathfrak{so}}(3), [\cdot,\cdot]) \cong ({\mathbb{R}}^3, \times)$ 将体坐标系角动量 $\Pi = (\Pi_1, \Pi_2, \Pi_3) \in {\mathbb{R}}^3$ 与角速度 $\Omega = \mathbb{I}^{-1}\Pi$ 认同（主转动惯量 $0 < I_1 \le I_2 \le I_3$）。则左不变李–Poisson 括号与哈密顿量为
>
> $$
> \{\Pi_i, \Pi_j\}_{\mathrm{LP}} = -\varepsilon_{ijk}\Pi_k,
>     \qquad
>     H(\Pi) = \frac{1}{2}\left(\frac{\Pi_1^2}{I_1} + \frac{\Pi_2^2}{I_2} + \frac{\Pi_3^2}{I_3}\right),
> $$
>
>   约化方程 (1.17) 精确给出 **Euler 刚体方程** $\dot{\Pi} = \Pi \times \Omega$，即分量形式
>
> $$
> \dot{\Pi}_1 = \left(\frac{1}{I_3} - \frac{1}{I_2}\right)\Pi_2\Pi_3,\quad
>     \dot{\Pi}_2 = \left(\frac{1}{I_1} - \frac{1}{I_3}\right)\Pi_3\Pi_1,\quad
>     \dot{\Pi}_3 = \left(\frac{1}{I_2} - \frac{1}{I_1}\right)\Pi_1\Pi_2. \tag{1.18}
> $$
>
>   方程同时守恒动能 $H(\Pi) = E$ 与 Casimir 函数 $C(\Pi) \coloneqq \frac{1}{2}\norm{\Pi}^2 = \frac{1}{2}\ell^2$（满足 $\{C, F\}_{\mathrm{LP}} \equiv 0$ 对一切 $F$）。

**证明.** (1) 设 $e_1, \dots, e_r$ 为 ${\mathfrak{g}}$ 的一组基，$[e_a, e_b] = c_{ab}^d e_d$，对偶基记作 $e^1, \dots, e^r$，线性坐标 $\mu_a(\mu) \coloneqq \langle \mu, e_a \rangle$。与左平移 $L_g$ 对应的无穷小生成元为右不变向量场，而左不变向量场 $X_a(g) = (L_g)_* e_a$ 满足 $[X_a, X_b] = c_{ab}^d X_d$；它在 $T^*G$ 上的动量函数 $J_a(\alpha_g) \coloneqq \langle \alpha_g, X_a(g)\rangle = \mu_a$ 满足典范括号 $\{J_a, J_b\} = -c_{ab}^d J_d$，这是余切丛上动量函数的一般恒等式 $\{J_X, J_Y\} = -J_{[X, Y]}$ 的特例。对任意 $F, H \in C^\infty({\mathfrak{g}}^*)$，利用 Leibniz 律得

$$
\{F, H\}_{\mathrm{LP}}(\mu) = \frac{\partial F}{\partial \mu_a}\frac{\partial H}{\partial \mu_b}\{\mu_a, \mu_b\}_{\mathrm{LP}}
  = -c_{ab}^d \mu_d \frac{\partial F}{\partial \mu_a}\frac{\partial H}{\partial \mu_b}
  = -\langle \mu, [\mathrm{d} F(\mu), \mathrm{d} H(\mu)]_{\mathfrak{g}}\rangle.
$$

由于结构常数满足 ${\mathfrak{g}}$ 的 Jacobi 恒等式，上式自动满足 Poisson 代数的 Jacobi 恒等式。对任意 $\xi \in {\mathfrak{g}}$，记线性函数 $F_\xi(\mu) \coloneqq \langle \mu, \xi\rangle$，则

$$
\langle \dot{\mu}, \xi \rangle = \{F_\xi, H\}_{\mathrm{LP}}(\mu)
  = -\langle \mu, [\xi, \mathrm{d} H(\mu)]_{\mathfrak{g}}\rangle
  = \langle \mu, \operatorname{ad}_{\mathrm{d} H(\mu)}\xi\rangle
  = \langle \operatorname{ad}^*_{\mathrm{d} H(\mu)}\mu, \xi\rangle,
$$

即 (1.17)（此处按惯例取余伴随作用 $\langle \operatorname{ad}^*_\eta \mu, \xi\rangle \coloneqq \langle \mu, [\eta, \xi]\rangle$ 使 $\dot{\mu}$ 切于 $\operatorname{Ad}^*$-轨道，从而余伴随轨道 $\mathcal{O}_\mu$ 在流下保持不变）。

(2) 对 $G = \mathrm{SO}(3)$，在标准正交基下 $c_{ij}^k = \varepsilon_{ijk}$，故 $\{\Pi_i, \Pi_j\}_{\mathrm{LP}} = -\varepsilon_{ijk}\Pi_k$。直接计算

$$
\dot{\Pi}_1 = \{\Pi_1, H\}_{\mathrm{LP}}
  = \frac{\Pi_2}{I_2}\{\Pi_1, \Pi_2\}_{\mathrm{LP}} + \frac{\Pi_3}{I_3}\{\Pi_1, \Pi_3\}_{\mathrm{LP}}
  = -\frac{\Pi_2\Pi_3}{I_2} + \frac{\Pi_3\Pi_2}{I_3}
  = \left(\frac{1}{I_3} - \frac{1}{I_2}\right)\Pi_2\Pi_3,
$$

循环置换下标 $(1, 2, 3)$ 即得 (1.18)。因 $\nabla C(\Pi) = \Pi$，对任意 $F$ 有 $\{C, F\}_{\mathrm{LP}} = -\Pi \cdot (\Pi \times \nabla F) \equiv 0$，故 $C$ 为 Casimir 不变量，其水平集即角动量球面 $S^2_\ell \subset {\mathbb{R}}^3$（$\mathrm{SO}(3)$ 的余伴随轨道）。 $\blacksquare$

#### 例 1.11（非对称刚体的 Poinsot 几何与中间轴 Dzhanibekov 翻转）

设自由刚体三主转动惯量严格递增 $0 < I_1 < I_2 < I_3$。由定理 1.10(2)，任意轨线必为角动量球面 $\Pi_1^2 + \Pi_2^2 + \Pi_3^2 = \ell^2$ 与动能椭球 $\frac{\Pi_1^2}{I_1} + \frac{\Pi_2^2}{I_2} + \frac{\Pi_3^2}{I_3} = 2E$ 的交线（允许能量范围为 $\frac{\ell^2}{2I_3} \le E \le \frac{\ell^2}{2I_1}$）。系统在球面 $S^2_\ell$ 上共有六个平衡点 $(\pm\ell, 0, 0)$、$(0, \pm\ell, 0)$、$(0, 0, \pm\ell)$：

- 在最小主轴 $(\pm\ell, 0, 0)$ 与最大主轴 $(0, 0, \pm\ell)$ 附近，构造能量–Casimir 函数 $V_k(\Pi) \coloneqq 2H(\Pi) - \frac{1}{I_k}\norm{\Pi}^2$（$k = 1, 3$）：$V_1 = (\frac{1}{I_2} - \frac{1}{I_1})\Pi_2^2 + (\frac{1}{I_3} - \frac{1}{I_1})\Pi_3^2 \le 0$ 局部严格负定，$V_3 = (\frac{1}{I_1} - \frac{1}{I_3})\Pi_1^2 + (\frac{1}{I_2} - \frac{1}{I_3})\Pi_2^2 \ge 0$ 局部严格正定。因此它们皆为 **Lyapunov 稳定**的椭圆中心，附近轨线构成绕主轴的小闭圈。
- 在中间主轴 $(0, \pm\ell, 0)$ 处，$2E = \ell^2/I_2$，能量–Casimir 差为不定二次型：

$$
\left(\frac{1}{I_1} - \frac{1}{I_2}\right)\Pi_1^2 - \left(\frac{1}{I_2} - \frac{1}{I_3}\right)\Pi_3^2 = 0
    \iff \Pi_1 = \pm\sqrt{\frac{I_1(I_3 - I_2)}{I_3(I_2 - I_1)}}\,\Pi_3.
$$

  这在球面 $S^2_\ell$ 上切出两个大圆，形成连接 $(0, +\ell, 0)$ 与对跖点 $(0, -\ell, 0)$ 的四条**异宿分界线**（heteroclinic separatrices）。故绕中间轴的定轴旋转是**双曲不稳定**的（严格非线性证明见习题 1.5）；落在分界线外的微小横向扰动会使刚体沿贴近分界线的闭轨在有限时间内完成近 $180^\circ$ 的周期性倒转（即失重环境下直观可见的 **Dzhanibekov 翻转**或网球拍效应）。

## 1.3 Hamilton–Jacobi 方程与作用量–角变量

既然正则变换能保持 Hamilton 方程结构，最彻底的求解策略便是寻找一个正则变换将新哈密顿量变为零（从而新坐标与新动量全部成为运动常数），或仅依赖新动量（从而演化退化为环面上的匀速直线流）。

> [!IMPORTANT] 定理 1.12（Hamilton–Jacobi 方程与 Jacobi 完备积分定理）
> 1. **（Hamilton 主函数与偏微分方程）** 若第二类生成函数 $S(q, P, t)$ 诱导的正则变换使新哈密顿量恒为零（$K \equiv 0$），则 $S$ 满足一阶非线性偏微分方程——**Hamilton–Jacobi 方程**（Hamilton–Jacobi equation）：
>
> $$
> \frac{\partial S}{\partial t} + H\!\left(q^1, \dots, q^n,\, \frac{\partial S}{\partial q^1}, \dots, \frac{\partial S}{\partial q^n},\, t\right) = 0. \tag{1.19}
> $$
>
>   当 $H$ 不显含时间 $t$ 时，分离变量 $S(q, \alpha, t) = W(q, \alpha) - E(\alpha)\,t$，其中**Hamilton 特征函数**（characteristic function）$W(q, \alpha)$ 满足定态方程 $H\bigl(q, \frac{\partial W}{\partial q}\bigr) = E(\alpha)$。
> 2. **（Jacobi 完备积分定理）** 设 $S(q, \alpha_1, \dots, \alpha_n, t)$ 是 (1.19) 含 $n$ 个参数 $\alpha = (\alpha_1, \dots, \alpha_n)$ 的**完备解**（complete integral），满足非退化条件
>
> $$
> \det\!\left(\frac{\partial^2 S}{\partial q^i \partial \alpha_j}\right) \neq 0. \tag{1.20}
> $$
>
>   则对任意常向量 $\beta = (\beta^1, \dots, \beta^n)$，由代数方程组 $\frac{\partial S}{\partial \alpha_j}(q, \alpha, t) = \beta^j$ 隐式解出的 $q(t; \alpha, \beta)$ 连同 $p_i(t) \coloneqq \frac{\partial S}{\partial q^i}(q(t), \alpha, t)$ 精确给出原 Hamilton 方程 (1.12) 的 $2n$ 参数通解。

**证明.** (1) 直接由命题 1.9(2) 表 1.1 第二类生成函数关系 $p_i = \frac{\partial S}{\partial q^i}$ 与 $K = H + \frac{\partial S}{\partial t} \equiv 0$ 导出。

(2) 将 $P_j = \alpha_j$ 视为新动量，$Q^j = \beta^j = \frac{\partial S}{\partial \alpha_j}$ 视为新坐标。由条件 (1.20) 与隐函数定理，方程 $\frac{\partial S}{\partial \alpha_j}(q, \alpha, t) = \beta^j$ 可局部唯一光滑反解为 $q = q(\alpha, \beta, t)$。直接验证其满足 Hamilton 方程：对恒等式 $\frac{\partial S}{\partial \alpha_j}(q(t), \alpha, t) = \beta^j$ 关于 $t$ 求全导数，得

$$
\frac{\partial^2 S}{\partial \alpha_j \partial q^i}\dot{q}^i + \frac{\partial^2 S}{\partial \alpha_j \partial t} = 0.
$$

另一方面，对 Hamilton–Jacobi 方程 (1.19) 关于 $\alpha_j$ 求偏导，得

$$
\frac{\partial^2 S}{\partial \alpha_j \partial t} + \frac{\partial H}{\partial p_i}\frac{\partial^2 S}{\partial \alpha_j \partial q^i} = 0.
$$

两式相减给出 $\frac{\partial^2 S}{\partial \alpha_j \partial q^i}\bigl(\dot{q}^i - \frac{\partial H}{\partial p_i}\bigr) = 0$。因矩阵 $\bigl(\frac{\partial^2 S}{\partial \alpha_j \partial q^i}\bigr)$ 非奇异，必有 $\dot{q}^i = \frac{\partial H}{\partial p_i}$。类似地，对 $p_i(t) = \frac{\partial S}{\partial q^i}(q(t), \alpha, t)$ 求全时间导数并与 (1.19) 对 $q^i$ 的偏导相减：

$$
\dot{p}_i = \frac{\partial^2 S}{\partial q^i \partial q^k}\dot{q}^k + \frac{\partial^2 S}{\partial q^i \partial t}
  = \frac{\partial^2 S}{\partial q^i \partial q^k}\frac{\partial H}{\partial p_k} - \left(\frac{\partial H}{\partial q^i} + \frac{\partial H}{\partial p_k}\frac{\partial^2 S}{\partial q^k \partial q^i}\right)
  = -\frac{\partial H}{\partial q^i},
$$

即得全部正则方程。从变分几何视角看，主函数 $S(q, q_0, t)$ 恰是沿连接 $(q_0, t_0)$ 与 $(q, t)$ 的经典驻定轨线求得的在壳作用量；而在量子力学的短波渐近 $\psi \sim A e^{iS/\hbar}$（$\hbar \to 0$）中，(1.19) 正是 Schrödinger 方程的主阶程函方程（衔接本卷第 8 章）。 $\blacksquare$

#### 例 1.13（分离变量法：简谐振子与平面 Kepler 轨道）

**(1) 一维简谐振子。**对 $H = \frac{p^2}{2m} + \frac{1}{2}m\omega^2 q^2$，定态 Hamilton–Jacobi 方程为 $\frac{1}{2m}(W')^2 + \frac{1}{2}m\omega^2 q^2 = E$，积分得特征函数

$$
W(q, E) = \int \sqrt{2mE - m^2\omega^2 q^2}\,\mathrm{d} q.
$$

令 $\beta = \frac{\partial S}{\partial E} = \frac{\partial W}{\partial E} - t = \int \frac{m\,\mathrm{d} q}{\sqrt{2mE - m^2\omega^2 q^2}} - t = \frac{1}{\omega}\arcsin\!\left(q\sqrt{\frac{m\omega^2}{2E}}\right) - t$，立得通解 $q(t) = \sqrt{\frac{2E}{m\omega^2}}\sin\bigl(\omega(t + \beta)\bigr)$。沿闭轨一周的相空间面积给出作用量变量

$$
I \coloneqq \frac{1}{2\pi}\oint p\,\mathrm{d} q = \frac{E}{\omega} \implies H(I) = \omega I.
$$

**(2) 平面 Kepler 问题与轨道闭合机制。**在极坐标 $(r, \varphi)$ 下，$H = \frac{1}{2m}\bigl(p_r^2 + \frac{p_\varphi^2}{r^2}\bigr) - \frac{k}{r}$（取非圆椭圆轨道，$E < 0$，选定极角正向使 $L=p_\varphi>0$）。因 $\varphi$ 为循环坐标，作可分离拟设 $W(r, \varphi; E, L) = L\varphi + W_r(r)$，代入定态方程得

$$
p_r = W_r'(r) = \pm\sqrt{2m\Bigl(E + \frac{k}{r}\Bigr) - \frac{L^2}{r^2}}.
$$

记两径向折返点为 $0 < r_{\min} < r_{\max}$，它们是二次方程 $r^2 + \frac{k}{E}r - \frac{L^2}{2mE} = 0$ 的正根，满足 $r_{\min} + r_{\max} = \frac{k}{|E|}$ 与 $r_{\min}r_{\max} = \frac{L^2}{2m|E|}$。计算两个基本周期的作用量积分：角向作用量 $I_\varphi = \frac{1}{2\pi}\int_0^{2\pi} L\,\mathrm{d}\varphi = L$；径向作用量利用标准围道积分（对支割线 $[r_{\min}, r_{\max}]$ 收缩至 $r = 0$ 与 $r = \infty$ 留数）算得

$$
\begin{aligned}
I_r &= \frac{1}{2\pi}\oint p_r\,\mathrm{d} r
       = \frac{\sqrt{2m|E|}}{\pi}\int_{r_{\min}}^{r_{\max}} \frac{\sqrt{(r_{\max} - r)(r - r_{\min})}}{r}\,\mathrm{d} r \\
      &= \sqrt{2m|E|}\left(\frac{r_{\min} + r_{\max}}{2} - \sqrt{r_{\min}r_{\max}}\right)
       = \sqrt{\frac{m}{2|E|}}\,k - L.
\end{aligned}
$$

反解能量即得仅依赖总和 $I_r + I_\varphi$ 的作用量哈密顿量：

$$
H(I_r, I_\varphi) = -\frac{mk^2}{2(I_r + I_\varphi)^2}. \tag{1.21}
$$

由此径向与角向基本频率严格简并：$\omega_r = \frac{\partial H}{\partial I_r} = \frac{\partial H}{\partial I_\varphi} = \omega_\varphi$，这从相空间环面几何的角度彻底解释了为何负能量 Kepler 轨道总是闭合椭圆（与例 1.5 的隐藏对称性遥相呼应）。

上述作用量–角变量结构并非偶然特例，而是所有完全可积系统的普适正规形。

> [!IMPORTANT] 定理 1.14（Liouville–Arnold 可积性定理与作用量–角变量）
> 设 $(M^{2n}, \omega)$ 为 $2n$ 维辛流形，存在 $n$ 个光滑函数 $F_1 = H, F_2, \dots, F_n \in C^\infty(M)$ 满足：
> (1) **两两对合**（in involution）：$\{F_i, F_j\} = 0$ 对所有 $1 \le i, j \le n$；
> (2) **独立性**：在公共水平集 $\{x \in M : F_i(x) = f_i\}$ 的某个紧致连通分支 $M_f$ 上，微分 $\mathrm{d} F_1, \dots, \mathrm{d} F_n$ 处处线性无关。
> 则：
>
> 1. $M_f$ 是紧致拉格朗日子流形（$\omega|_{M_f} = 0$），且微分同胚于 $n$ 维环面 ${\mathbb{T}}^n \coloneqq ({\mathbb{R}}/2\pi{\mathbb{Z}})^n$；
> 2. 在 $M_f$ 的一个饱和邻域 $U \times {\mathbb{T}}^n$ 内存在正则**作用量–角变量**（action–angle variables）$(I_1, \dots, I_n; \theta^1, \dots, \theta^n)$，使得 $\omega = \sum_{k=1}^n \mathrm{d}\theta^k \wedge \mathrm{d} I_k$ 且 $H = H(I)$ 仅依赖作用量。当 $\omega = -\mathrm{d}\theta_{\mathrm{L}}$ 全局恰当时，沿 ${\mathbb{T}}^n$ 的 $n$ 个基本同调闭路 $\gamma_1, \dots, \gamma_n$ 显式给出
>
> $$
> I_k(f) \coloneqq \frac{1}{2\pi}\oint_{\gamma_k} p_i\,\mathrm{d} q^i,
>     \qquad
>     \dot{I}_k = 0,\qquad \dot{\theta}^k = \omega^k(I) \coloneqq \frac{\partial H}{\partial I_k}. \tag{1.22}
> $$

**证明.** *第一步（环面拓扑与拉格朗日性）。*由独立性，$M_f$ 是 $n$ 维光滑子流形。对任意 $i, j$，因 $X_{F_i}(F_j) = \{F_j, F_i\} = 0$，各 Hamilton 向量场 $X_{F_i}$ 均切于 $M_f$ 且逐点线性无关，从而张成 $TM_f$。进一步，$\omega(X_{F_i}, X_{F_j}) = \{F_i, F_j\} = 0$，故 $\omega|_{M_f} \equiv 0$，即 $M_f$ 为拉格朗日子流形。由对合性及 $[X_{F_i}, X_{F_j}] = -X_{\{F_i, F_j\}} = 0$，诸向量场两两交换；结合 $M_f$ 紧致，各流 $\Phi^{F_i}_{t_i}$ 均全局完备且互换，定义光滑传递作用 $\Psi : {\mathbb{R}}^n \times M_f \to M_f,\ (t, x) \mapsto \Phi^{F_1}_{t_1} \circ \cdots \circ \Phi^{F_n}_{t_n}(x)$。任取基点 $x_0 \in M_f$，轨道映射 $t \mapsto \Psi(t, x_0)$ 是局部微分同胚，故稳定子群 $\Gamma_f \coloneqq \{t \in {\mathbb{R}}^n : \Psi(t, x_0) = x_0\}$ 是 ${\mathbb{R}}^n$ 的离散子群。因 ${\mathbb{R}}^n/\Gamma_f \cong M_f$ 紧致，$\Gamma_f$ 必为满秩格 ${\mathbb{Z}} e_1(f) \oplus \cdots \oplus {\mathbb{Z}} e_n(f)$，从而 $M_f \cong {\mathbb{R}}^n/\Gamma_f \cong {\mathbb{T}}^n$。

*第二步（作用量–角正则坐标）。*取格基 $e_1(f), \dots, e_n(f)$ 光滑依赖 $f$，诱导闭路 $\gamma_k(s) \coloneqq \Psi(s\,e_k(f), x_0)$（$s \in [0, 1]$）构成 $H_1(M_f; {\mathbb{Z}})$ 的基底。因 $\omega|_{M_f} = -\mathrm{d}\theta_{\mathrm{L}}|_{M_f} = 0$，$\theta_{\mathrm{L}}|_{M_f}$ 为闭 1-形式，由 Stokes 定理 (1.22) 中的积分 $I_k(f)$ 仅依赖同调类 $[\gamma_k]$ 而与闭路选取无关。对 $I_k$ 求微分可验证 Jacobian 矩阵 $\bigl(\frac{\partial I_k}{\partial f_j}\bigr)$ 恰为周期矩阵的 $(2\pi)^{-1}$ 倍，处处非奇异，故 $I = (I_1, \dots, I_n)$ 可作为环面族的横截坐标，且 $H = H(I)$。选取与 $M_f$ 横截的局部拉格朗日截面 $\Sigma$，以 $W(x, I) \coloneqq \int_{x_0(I)}^x \theta_{\mathrm{L}}$（沿 $M_{f(I)}$ 内路径）作为生成函数定义多值函数 $\theta^k \coloneqq \frac{\partial W}{\partial I_k}$；沿第 $j$ 条闭路 $\gamma_j$ 绕行一周的增量为

$$
\Delta_{\gamma_j}\theta^k = \frac{\partial}{\partial I_k}\oint_{\gamma_j} \theta_{\mathrm{L}}
  = \frac{\partial}{\partial I_k}(2\pi I_j) = 2\pi \delta^k_j,
$$

从而 $\theta^k \pmod{2\pi}$ 是良定义的 ${\mathbb{T}}^n$ 角坐标且 $\mathrm{d} W = p_i\,\mathrm{d} q^i + \theta^k\,\mathrm{d} I_k$，取外微分立即给出 $\mathrm{d} q^i \wedge \mathrm{d} p_i = \mathrm{d}\theta^k \wedge \mathrm{d} I_k$，Hamilton 方程随即化为 $\dot{I}_k = -\frac{\partial H}{\partial \theta^k} = 0$ 与 $\dot{\theta}^k = \frac{\partial H}{\partial I_k} = \omega^k(I)$。 $\blacksquare$

作用量变量 $I$ 的核心物理地位不仅体现在定常可积系统的严格守恒，更体现在参数缓慢调制时的长期稳健性。

> [!IMPORTANT] 命题 1.15（一维慢变系统的作用量绝热不变量定理）
> 设一维哈密顿系统 $H(q, p; \lambda)$ 光滑依赖参数 $\lambda = \lambda(\varepsilon t)$（$0 < \varepsilon \ll 1$，$\lambda \in C^2$），在固定 $\lambda$ 时具有闭合周期轨线族，对应瞬时作用量–角变量 $(I, \theta)$ 及有界正频率 $\omega(I, \lambda) = \frac{\partial \tilde{H}(I, \lambda)}{\partial I} \ge \omega_0 > 0$。则沿长达 $O(\varepsilon^{-1})$ 的时间区间，作用量变量保持近守恒：
>
> $$
> \bigl|I(t) - I(0)\bigr| \le C\,\varepsilon \qquad \bigl(0 \le t \le T_0\varepsilon^{-1}\bigr), \tag{1.23}
> $$
>
> 即 $I = \frac{1}{2\pi}\oint p\,\mathrm{d} q$ 是系统的**绝热不变量**（adiabatic invariant）。

**证明.** 设固定 $\lambda$ 时从 $(q, p)$ 映至 $(\theta, I)$ 的第二类生成函数为 $F_2(q, I; \lambda)$。当 $\lambda = \lambda(\varepsilon t)$ 随时间变化时，由命题 1.9(2)，新哈密顿量获得一项 $O(\varepsilon)$ 附加项：

$$
K(\theta, I, \varepsilon t) = \tilde{H}(I; \lambda) + \varepsilon\lambda'(\varepsilon t)\,\Lambda(\theta, I; \lambda),
  \qquad
  \Lambda(\theta, I; \lambda) \coloneqq \left.\frac{\partial F_2}{\partial \lambda}\right|_{q = q(\theta, I; \lambda)},
$$

且因 $F_2(q, I; \lambda)$ 沿闭轨绕行一周的增量 $2\pi I$ 与 $\lambda$ 无关，其对 $\lambda$ 的偏导 $\Lambda(\theta, I; \lambda)$ 关于 $\theta$ 严格单值且以 $2\pi$ 为周期。记平均项 $\bar{\Lambda}(I; \lambda) \coloneqq \frac{1}{2\pi}\int_0^{2\pi}\Lambda(\theta, I; \lambda)\,\mathrm{d}\theta$，则正则方程为

$$
\dot{I} = -\varepsilon\lambda'\frac{\partial \Lambda}{\partial \theta},
  \qquad
  \dot{\theta} = \omega(I, \lambda) + \varepsilon\lambda'\frac{\partial \Lambda}{\partial I}.
$$

定义修正作用量 $\tilde{I} \coloneqq I + \varepsilon\lambda'(\varepsilon t)\,\frac{\Lambda(\theta, I; \lambda) - \bar{\Lambda}(I; \lambda)}{\omega(I, \lambda)}$。求全时间导数：

$$
\frac{\mathrm{d} \tilde{I}}{\mathrm{d} t}
  = -\varepsilon\lambda'\frac{\partial \Lambda}{\partial \theta}
  + \varepsilon\lambda'\frac{\partial \Lambda}{\partial \theta}\cdot\frac{\dot{\theta}}{\omega}
  + O(\varepsilon^2)
  = O(\varepsilon^2),
$$

其中 $O(\varepsilon)$ 主项因 $\dot{\theta}/\omega = 1 + O(\varepsilon)$ 严格抵消。在区间 $[0, T_0\varepsilon^{-1}]$ 上积分即得 $|\tilde{I}(t) - \tilde{I}(0)| \le C_1\varepsilon^2\cdot T_0\varepsilon^{-1} = C_1 T_0\varepsilon$；再由 $|\tilde{I} - I| \le C_2\varepsilon$ 结合三角不等式立得 (1.23)。 $\blacksquare$

当自由度 $n \ge 2$ 且可积系统受到小正则微扰时，试图用微扰级数延拓不变环面会遭遇核心数学障碍。

> [!IMPORTANT] 命题 1.16（Poincaré–von Zeipel 正则微扰与共振小分母障碍）
> 考虑近可积哈密顿系统 $H(I, \theta) = H_0(I) + \varepsilon H_1(I, \theta)$（$(I, \theta) \in U \times {\mathbb{T}}^n,\ n \ge 2$），记无扰频率 $\omega(I) \coloneqq \nabla H_0(I)$。若寻求近恒等第二类生成函数 $S(I', \theta) = I'\cdot\theta + \varepsilon S_1(I', \theta) + O(\varepsilon^2)$ 使新哈密顿量 $K(I') = H_0(I') + \varepsilon K_1(I') + O(\varepsilon^2)$ 消去全部角变量，则 $O(\varepsilon)$ 阶须满足**同调方程**（homological equation）：
>
> $$
> \omega(I')\cdot \frac{\partial S_1}{\partial \theta}(I', \theta) + H_1(I', \theta) = K_1(I'). \tag{1.24}
> $$
>
> 展开 Fourier 级数 $H_1(I', \theta) = \sum_{k \in {\mathbb{Z}}^n} h_k(I') e^{i k\cdot \theta}$，取平均项 $K_1(I') = h_0(I')$，在非共振频率处得形式解
>
> $$
> S_1(I', \theta) = \sum_{k \in {\mathbb{Z}}^n \setminus \{0\}} \frac{i\,h_k(I')}{k \cdot \omega(I')}\,e^{i k\cdot \theta}. \tag{1.25}
> $$

**证明.** 将 $I = \frac{\partial S}{\partial \theta} = I' + \varepsilon \frac{\partial S_1}{\partial \theta} + O(\varepsilon^2)$ 代入能量等式 $H_0(I) + \varepsilon H_1(I, \theta) = K(I')$ 并关于 $\varepsilon$ 作 Taylor 展开：

$$
H_0(I') + \varepsilon\Bigl(\nabla H_0(I')\cdot\frac{\partial S_1}{\partial \theta} + H_1(I', \theta)\Bigr) + O(\varepsilon^2)
  = H_0(I') + \varepsilon K_1(I') + O(\varepsilon^2).
$$

比较 $O(\varepsilon)$ 系数即得 (1.24)。代入 $S_1(I', \theta) = \sum_k s_k(I') e^{i k\cdot \theta}$ 得 $i(k\cdot\omega(I'))s_k(I') + h_k(I') = K_1(I')\delta_{k,0}$，令 $k = 0$ 定出 $K_1 = h_0$，当 $k\cdot\omega(I')\ne 0$ 时相除即给出 (1.25) 中的相应系数。若 $k\ne 0$ 而 $k\cdot\omega(I')=0$，则必须有 $h_k(I')=0$ 才能消去这一模。 $\blacksquare$

当系统满足 Kolmogorov 非退化条件 $\det(\frac{\partial^2 H_0}{\partial I^2}) \neq 0$ 时，满足**共振条件** $k\cdot\omega(I') = 0$（$k \in {\mathbb{Z}}^n\setminus\{0\}$）的共振面在作用量域 $U$ 中处处稠密；即使避开精确共振面，由 Dirichlet 逼近定理，任一非共振频率 $\omega(I')$（$n \ge 2$）的分母 $|k\cdot\omega(I')|$ 仍会沿某列 $|k|\to\infty$ 任意趋近于零，这就是**小分母障碍**（small divisors problem）。因此一般不能保证经典幂级数在开集上一致收敛。经典 KAM 方法施加 Diophantine 非共振条件 $|k\cdot\omega| \ge \gamma |k|^{-\tau}$（衔接卷六第 9 章丢番图逼近）并采用超线性收敛的 Newton 型迭代，最终导出保证绝大多数非共振不变环面得以幸存的 **KAM 定理**（详见卷三第 14、19 章）。

> [!WARNING] 分析力学与辛结构中的四类常见误区
> 1. **混淆非完整约束的 d'Alembert 方程与 vakonomic 变分方程**：当速度约束分布 $\mathcal{D}$ 不可积时，绝不可先将约束以乘子项 $\mu^\alpha a_{\alpha i}\dot{q}^i$ 并入拉格朗日量再自由变分，亦不可将非完整约束直接代入拉格朗日量消去速度变量；必须先写出无约束变分，再对虚位移施加 $a_{\alpha i}\delta q^i = 0$。
> 2. **将广义能量 $h \coloneqq p_i\dot{q}^i - L$ 恒等同于机械能 $T + V$**：以恒定角速度绕竖直轴旋转的光滑圆环上的珠子，其位形约束显含时间而拉格朗日量不显含时间，故 $h$ 严格守恒；但动能 $T = T_2 + T_0$ 除速度二次项 $T_2$ 外还有与速度无关的离心项 $T_0$，于是 $h = T_2 - T_0 + V \neq T + V$，机械能本身并不守恒。
> 3. **误解辛积分器的能量保持机制**：对解析哈密顿量与留在紧集内的数值轨道，二阶对称辛积分（如 Störmer–Verlet）通常不精确守恒原哈密顿量 $H$，但当步长充分小时，可在长达 $e^{c/h}$ 量级的时间内以指数小误差保持**影子哈密顿量** $\tilde{H} = H + h^2 H_2 + O(h^4)$；由此原能量误差在同样长的时间内表现为有界振荡而无线性漂移，这一点恰与非辛方法（如 RK4）的长期耗散形成鲜明对比。
> 4. **误将 $n$ 个守恒量等同于 Liouville 可积性**：定理 1.14 严格要求 $n$ 个首次积分**两两对合**（$\{F_i, F_j\} = 0$）且微分独立。例如三维中心力场中角动量三分量 $(L_1, L_2, L_3)$ 均守恒，但 $\{L_1, L_2\} = L_3 \neq 0$，只有 $\{H, \norm{\mathbf{L}}^2, L_3\}$ 才构成 $3$ 个对合首次积分。

## 1.4 数值实验：辛积分、混沌截面与刚体进动

以下自包含 Python 脚本结合 NumPy 与 SciPy 同步验证本章三个核心动力学现象：(1) 在近似相同的力函数求值代价下（Verlet 复用上一步末端力），对比 Störmer–Verlet 辛积分与经典 RK4 对偏心率 $e = 0.6$ Kepler 轨道的能量、角动量与 Laplace–Runge–Lenz 向量模长的长期漂移；(2) 计算平面双摆在 $\theta_1 = 0, \dot{\theta}_1 > 0$ 上的 Poincaré 截面交点与邻近轨线分离，呈现低能 KAM 规则区与高能混沌区的本质分野；(3) 采用精确保 Casimir 球面的刚体旋转分裂积分器，复现非对称自由刚体绕最小/最大主轴的稳定进动与绕中间主轴的 Dzhanibekov 周期翻转。

### Python（NumPy / SciPy）：Kepler 辛积分、双摆截面与刚体翻转

```python
import numpy as np
from scipy.integrate import solve_ivp

# (1) Kepler orbit (e = 0.6): equal-cost Stormer-Verlet vs RK4
e_ecc = 0.6
q0 = np.array([1.0 - e_ecc, 0.0])
p0 = np.array([0.0, np.sqrt((1.0 + e_ecc) / (1.0 - e_ecc))])

def kepler_inv(q, p):
    r = np.hypot(q[0], q[1])
    E = 0.5 * (p[0] ** 2 + p[1] ** 2) - 1.0 / r
    Lz = q[0] * p[1] - q[1] * p[0]
    Ax, Ay = p[1] * Lz - q[0] / r, -p[0] * Lz - q[1] / r
    return E, Lz, np.hypot(Ax, Ay)

def kepler_rhs(z):
    q, p = z[:2], z[2:]
    r3 = (q[0] ** 2 + q[1] ** 2) ** 1.5
    return np.array([p[0], p[1], -q[0] / r3, -q[1] / r3])

def run_kepler(method, h, steps):
    q, p = q0.copy(), p0.copy()
    E0, L0, A0 = kepler_inv(q, p)
    mE = mL = mA = 0.0
    if method == "verlet":
        force = -q / ((q[0] ** 2 + q[1] ** 2) ** 1.5)
    for _ in range(steps):
        if method == "verlet":
            p += 0.5 * h * force
            q += h * p
            force = -q / ((q[0] ** 2 + q[1] ** 2) ** 1.5)
            p += 0.5 * h * force
        else:
            z = np.concatenate([q, p])
            k1 = kepler_rhs(z)
            k2 = kepler_rhs(z + 0.5 * h * k1)
            k3 = kepler_rhs(z + 0.5 * h * k2)
            k4 = kepler_rhs(z + h * k3)
            z = z + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            q, p = z[:2], z[2:]
        E, Lz, A = kepler_inv(q, p)
        mE, mL, mA = max(mE, abs(E - E0)), max(mL, abs(Lz - L0)), max(mA, abs(A - A0))
    return mE, mL, mA

sv_E, sv_L, sv_A = run_kepler("verlet", h=0.02, steps=16000)
rk_E, rk_L, rk_A = run_kepler("rk4", h=0.08, steps=4000)
print(f"Verlet: dE={sv_E:.2e}, dL={sv_L:.2e}, dA={sv_A:.2e}")
print(f"RK4:    dE={rk_E:.2e}, dL={rk_L:.2e}, dA={rk_A:.2e}")
assert sv_L < 1e-12 and rk_L > 1e-4 and sv_E < 0.2 * rk_E and sv_A < 0.2 * rk_A

# (2) Double pendulum Poincare section: regular vs chaotic
def dp_rhs(t, y):
    th1, th2, w1, w2 = y
    cd, sd = np.cos(th1 - th2), np.sin(th1 - th2)
    den = 2.0 - cd * cd
    dw1 = (-2.0 * np.sin(th1) + np.sin(th2) * cd - sd * (w2 * w2 + w1 * w1 * cd)) / den
    dw2 = (2.0 * sd * (w1 * w1 + np.cos(th1) + 0.5 * w2 * w2 * cd)) / den
    return [w1, w2, dw1, dw2]

def dp_section(y0, t_end=150.0):
    cross = lambda t, y: y[0]
    cross.direction = 1
    sol = solve_ivp(dp_rhs, (0.0, t_end), y0, method="DOP853",
                    rtol=1e-10, atol=1e-12, events=cross)
    return sol.y_events[0], sol.y[:, -1]

pts_r, er = dp_section([0.18, 0.25, 0.0, 0.0])
_, erp = dp_section([0.18 + 1e-6, 0.25, 0.0, 0.0])
pts_c, ec = dp_section([2.1, 2.2, 0.0, 0.0])
_, ecp = dp_section([2.1 + 1e-6, 2.2, 0.0, 0.0])
sep_r, sep_c = float(np.linalg.norm(er - erp)), float(np.linalg.norm(ec - ecp))
print(f"DP regular: n={len(pts_r)}, sep={sep_r:.2e}; chaotic: n={len(pts_c)}, sep={sep_c:.2e}")
assert len(pts_r) >= 15 and len(pts_c) >= 15 and sep_r < 1e-4 and sep_c > 1.0

# (3) Rigid body Euler-Poinsot splitting (exact Casimir)
I_diag = np.array([1.0, 2.0, 3.0])

def rot_step(Pi, axis, dt):
    ang = (Pi[axis] / I_diag[axis]) * dt
    c, s = np.cos(ang), np.sin(ang)
    p = Pi.copy()
    i, j = (axis + 1) % 3, (axis + 2) % 3
    p[i], p[j] = c * Pi[i] + s * Pi[j], -s * Pi[i] + c * Pi[j]
    return p

def rigid_sim(Pi0, dt=0.02, steps=1200):
    Pi, C0, E0 = Pi0.copy(), float(np.dot(Pi0, Pi0)), float(0.5 * np.sum(Pi0 * Pi0 / I_diag))
    hist = np.empty((steps + 1, 3))
    hist[0] = Pi
    for k in range(steps):
        for ax, w in ((0, 0.5), (1, 0.5), (2, 1.0), (1, 0.5), (0, 0.5)):
            Pi = rot_step(Pi, ax, w * dt)
        hist[k + 1] = Pi
    dC = float(np.max(np.abs(np.sum(hist * hist, axis=1) - C0)))
    dE = float(np.max(np.abs(0.5 * np.sum(hist * hist / I_diag, axis=1) - E0)))
    return hist, dC, dE

h1, dC1, _ = rigid_sim(np.array([1.0, 0.02, 0.0]))
h2, dC2, dE2 = rigid_sim(np.array([0.02, 1.0, 0.0]))
h3, dC3, _ = rigid_sim(np.array([0.0, 0.02, 1.0]))
print(f"Rigid min(Pi1,Pi2,Pi3)=({h1[:,0].min():.3f}, {h2[:,1].min():.3f}, {h3[:,2].min():.3f})")
assert max(dC1, dC2, dC3) < 1e-12 and dE2 < 1e-5
assert h1[:, 0].min() > 0.99 and h3[:, 2].min() > 0.99 and h2[:, 1].min() < -0.95
```

> [!NOTE] 多维视角与跨卷贯通：分析力学的几何闭环与前沿延伸
> 1. **与卷三、卷五、卷六的底层交汇**：变分法基本引理与二阶变分（卷三第 15 章）构成本章作用量原理的分析基础；Frobenius 不可积定理（卷五第 2 章）精确定量了非完整约束的曲率障碍；辛流形与 Marsden–Weinstein 动量映射约化（卷五第 8 章）统一了余切丛相空间与李–Poisson 刚体方程；而近可积系统的小分母问题直接将丢番图逼近（卷六第 9 章）嵌入 KAM 稳定环面理论（卷三第 14、19 章）。
> 2. **通往本卷后续核心章节的桥梁**：第 2 章经典可积系统将 Liouville–Arnold 对合积分簇进一步代数化为 Lax 对与谱曲线；第 7–8 章严格量子力学将典范 Poisson 括号 $\{q^i, p_j\} = \delta^i_j$ 与 Hamilton–Jacobi 主函数提升为 Weyl 正则对易关系与半经典 WKB 渐近；第 16 章规范场论则将注 1.6 预告的 Noether 第二定理与奇异拉格朗日量全面发展为 Dirac 约束体系与 BRST 上同调。

## 本章习题

1. **1.1** **[基础]**  考虑质量为 $m$、半径为 $R$、绕对称轴与竖直直径的转动惯量分别为 $I_1, I_2$ 的均质圆盘，始终垂直于倾角为 $\alpha \in (0, \pi/2)$ 的斜面作无滑动滚动。沿最大坡度向下取 $x$ 轴（记 $g_\alpha \coloneqq g\sin\alpha > 0$），设位形坐标为 $(x, y, \varphi, \psi)$（$\varphi$ 为滚动自转角，$\psi$ 为盘面与 $x$ 轴的航向夹角），拉格朗日量 $L = \frac{1}{2}m(\dot{x}^2 + \dot{y}^2) + \frac{1}{2}I_1\dot{\varphi}^2 + \frac{1}{2}I_2\dot{\psi}^2 + mg_\alpha x$，无滑动约束为 $\dot{x} - R\cos\psi\,\dot{\varphi} = 0$、$\dot{y} - R\sin\psi\,\dot{\varphi} = 0$。验证该分布的 Frobenius 不可积性，写出 d'Alembert–Lagrange 方程与 vakonomic 变分方程，并证明圆盘沿斜向角 $\psi(t) \equiv \psi_0$（$\sin\psi_0 \neq 0$，$\dot\varphi\not\equiv0$）无滑滚动的 d'Alembert 解不满足 vakonomic 方程。
2. **1.2** **[基础]**  考虑 $N$ 个质点通过仅依赖相对距离的中心势 $V(\{\norm{\mathbf{r}_a - \mathbf{r}_b}\})$ 相互作用的封闭孤立系统，拉格朗日量为 $L = \sum_{a=1}^N \frac{1}{2}m_a\dot{\mathbf{r}}_a^2 - V$。严格应用定理 1.4，分别从 (1) 空间旋转对称群 $\mathrm{SO}(3)$、(2) 时间平移对称群 ${\mathbb{R}}$ 与 (3) Galilei 助推准对称 $\mathbf{r}_a \mapsto \mathbf{r}_a + \varepsilon\mathbf{v}t$ 导出总角动量 $\mathbf{L}$、总能量 $E$ 与质心守恒向量 $\mathbf{G} = \mathbf{P}t - M\mathbf{R}$ 的守恒律。
3. **1.3** **[进阶]**  对三维 Kepler 哈密顿量 $H = \frac{\norm{\mathbf{p}}^2}{2m} - \frac{k}{r}$（$r = \norm{\mathbf{r}}$），设角动量 $\mathbf{L} = \mathbf{r}\times\mathbf{p}$ 与 Laplace–Runge–Lenz 向量 $\mathbf{A} = \mathbf{p}\times\mathbf{L} - mk\frac{\mathbf{r}}{r}$。由典范 Poisson 括号严格计算并验证：

$$
\{L_i, L_j\} = \varepsilon_{ijk}L_k,\quad
    \{L_i, A_j\} = \varepsilon_{ijk}A_k,\quad
    \{A_i, A_j\} = -2mH\,\varepsilon_{ijk}L_k,
$$

  以及 $\{A_i, H\} = 0$ 与代数恒等式 $\norm{\mathbf{A}}^2 = 2mH\norm{\mathbf{L}}^2 + m^2k^2$。进而说明在固定负能量面 $H = E < 0$ 上，重标向量 $\mathbf{D} \coloneqq (-2mE)^{-1/2}\mathbf{A}$ 与 $\mathbf{L}$ 构成李代数 ${\mathfrak{so}}(4) \cong {\mathfrak{so}}(3)\oplus{\mathfrak{so}}(3)$。
4. **1.4** **[进阶]**  用定态 Hamilton–Jacobi 方程与分离变量法求解二维各向异性谐振子 $H = \frac{p_1^2 + p_2^2}{2m} + \frac{1}{2}m(\omega_1^2 q_1^2 + \omega_2^2 q_2^2)$（$\omega_1, \omega_2 > 0$）：求出特征函数 $W(q_1, q_2; E_1, E_2)$、作用量–角变量 $(I_1, I_2; \theta^1, \theta^2)$ 及作用量表示 $H(I_1, I_2)$；进一步判别轨道在位形平面内闭合（周期轨道）与稠密填充矩形区域（拟周期轨道）的充要条件。
5. **1.5** **[挑战]**  考虑主转动惯量满足 $0 < I_1 < I_2 < I_3$ 的自由非对称刚体 Euler 方程 (1.18)。证明绕中间主轴的定轴旋转平衡点 $\Pi_* = (0, \ell, 0)$（$\ell > 0$）在非线性意义下是**Lyapunov 不稳定**的：在球面 $\norm{\Pi}^2 = \ell^2$ 与能量面 $2E = \ell^2/I_2$ 的交线上显式构造满足 (1.18) 的解析异宿轨线，证明对任意 $\delta > 0$ 均存在初值满足 $\norm{\Pi(0) - \Pi_*} < \delta$ 且在有限时刻 $t_0 > 0$ 达到 $\norm{\Pi(t_0) - \Pi_*} = \sqrt{2}\,\ell$（并给出翻转特征时间标度）。
6. **1.6** **[编程]**  编写自包含 Python（NumPy）程序，研究含慢变频率 $\omega(t) = 1 + 0.5\sin(\varepsilon t)$ 的一维谐振子 $H(q, p, t) = \frac{1}{2}p^2 + \frac{1}{2}\omega(t)^2 q^2$。在近似相等的力求值代价下（复用 Verlet 末端力）（Störmer–Verlet 取 $h = 0.05$，RK4 取 $h = 0.20$），于多个慢调制尺度 $\varepsilon \in \{0.02, 0.01, 0.005\}$ 上积分长达两个完整慢周期 $T = 4\pi/\varepsilon$，数值比较两种格式对绝热不变量 $I(t) = E(t)/\omega(t)$ 的最大偏差与终端偏差，观察在此参数范围内辛格式的最大偏差是否近似符合命题 1.15 预言的 $O(\varepsilon)$ 标度，并考察 RK4 因数值耗散产生的随 $T \propto \varepsilon^{-1}$ 增长的长期漂移。
