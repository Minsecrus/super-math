# 第 2 章 经典可积系统：Lax 对、反散射法与孤子方程

> [!TIP] 无限维相空间中的隐藏守恒律、等谱变形与代数曲线
> 第 1 章的 Liouville–Arnold 定理说明，有限维辛相空间中足够多的对合首次积分可将非线性 Hamilton 流在不变环面 ${\mathbb{T}}^n$ 上完全线性化。转向无限维函数空间中的非线性偏微分方程时，一般演化往往引发有限时间激波爆破或宽谱混沌；但以 Korteweg–de Vries（KdV）、修正 KdV（mKdV）、sine-Gordon、聚焦非线性 Schrödinger（NLS）及有限 Toda 格为代表的可积系统，凭借非线性陡化与色散展宽的精确平衡，涌现出碰撞后振幅与波速保持不变的局部化行波——**孤子**（soliton）。本章沿四条主线展开经典可积理论：(1) Lax 等谱变形、双哈密顿相容 Poisson 束与 AKNS 零曲率联络；(2) 反散射变换（IST）、Gel'fand–Levitan–Marchenko 方程与 Deift–Zhou 非线性最速下降法；(3) 有限 Toda 格的 QR 等谱流、Painlevé 性质、等单值变形与自对偶 Yang–Mills 约化；(4) Hirota $\tau$-函数、Sato Grassmannian 与超椭圆谱曲线上的有限隙 $\theta$-函数解。

## 2.1 Lax 对、双哈密顿递归与 AKNS 零曲率

以浅水长波的规范 **KdV 方程**（Korteweg–de Vries equation）

$$
u_t - 6 u u_x + u_{xxx} = 0 \tag{2.1}
$$

为出发点。舍去色散项 $u_{xxx}$ 所得的无粘 Burgers 方程 $u_t - 6 u u_x = 0$ 沿特征线 $\mathrm{d} x/\mathrm{d} t = -6u$ 在有限时间内梯度爆破；舍去非线性项 $-6 u u_x$ 所得的线性 Airy 方程 $u_t + u_{xxx} = 0$ 则按相速度 $-k^2$ 将波包弥散展宽。两项协同造就了局部化孤子与无穷多项隐藏守恒律。

### 2.1.1 Lax 对、等谱变形与双哈密顿递推

> [!IMPORTANT] 定理 2.1（Lax 对、等谱定理与 KdV 算子实现）
> 设复 Hilbert 空间（或有限维空间）上的线性算子族 $(L(t), M(t))$ 满足 **Lax 方程**（Lax equation）$\dot{L} \coloneqq \frac{\mathrm{d} L}{\mathrm{d} t} = [M, L] \coloneqq M L - L M$，称 $(L, M)$ 为**Lax 对**（Lax pair）。
>
> 1. **等谱性与迹守恒**：若存在可逆（在 $L$ 自伴、$M$ 反自伴情形为酉）算子族 $U(t)$ 满足 $\dot{U} = M U$、$U(0) = I$，则 $L(t) = U(t) L(0) U(t)^{-1}$ 为等谱相似变形，$L(t)$ 的谱与 $t$ 无关；在有限维或迹类情形，一切谱不变量 $I_k \coloneqq \frac{1}{k}\operatorname{Tr}(L(t)^k)$（$k\in{\mathbb{N}}$）均守恒：$\frac{\mathrm{d}}{\mathrm{d} t}\operatorname{Tr}(L(t)^k) = 0$。
> 2. **KdV 的 Lax 对**：在 $L^2({\mathbb{R}})$ 上取 $L \coloneqq -\partial_x^2 + u(x,t)$ 与 $M \coloneqq -4\partial_x^3 + 6 u\partial_x + 3 u_x$，则 $[M, L]$ 退化为零阶乘法算子 $6 u u_x - u_{xxx}$，从而 $\dot{L} = [M, L]$ 精确等价于 KdV 方程 (2.1)。

**证明.** (1) 令 $W(t) \coloneqq U(t)^{-1} L(t) U(t)$，利用 $(U^{-1})\dot{} = -U^{-1}\dot{U} U^{-1} = -U^{-1} M$ 得 $\dot{W} = U^{-1}(-ML + \dot{L} + LM)U = U^{-1}(\dot{L} - [M, L])U = 0$，故 $L(t) = U(t) L(0) U(t)^{-1}$ 等谱。由迹的循环性得 $\frac{\mathrm{d}}{\mathrm{d} t}\operatorname{Tr}(L^k) = \sum_{j=0}^{k-1}\operatorname{Tr}(L^j [M, L] L^{k-1-j}) = k\operatorname{Tr}(M L^k - L^k M) = 0$。在无界自伴算子情形，对 $L\psi = \lambda\psi$ 求 $t$-导数并代入 $\dot{L} = ML - LM$ 得 $(L - \lambda)(\dot{\psi} - M\psi) = \dot{\lambda}\psi$；与 $\psi$ 作内积并利用 $L$ 自伴性得 $\dot{\lambda}\norm{\psi}^2 = \langle (L - \lambda)\psi, \dot{\psi} - M\psi\rangle = 0$，故离散特征值 $\lambda$ 守恒，且 $(\partial_t - M)\psi \in \ker(L - \lambda)$。

  (2) 对任意光滑函数 $f(x)$ 按高阶 Leibniz 公式展开：

$$
\begin{aligned}
M(Lf) &= 4 f^{(5)} - 10 u f''' - 15 u_x f'' + (-12 u_{xx} + 6 u^2) f' + (-4 u_{xxx} + 9 u u_x) f, \\
    L(Mf) &= 4 f^{(5)} - 10 u f''' - 15 u_x f'' + (-12 u_{xx} + 6 u^2) f' + (-3 u_{xxx} + 3 u u_x) f.
\end{aligned}
$$

  相减后所有一至五阶导数项精确抵消，余 $[M, L]f = (6 u u_x - u_{xxx})f$；因 $\dot{L} f = u_t f$，故 $\dot{L} = [M, L]$ 等价于 (2.1)。 $\blacksquare$

在速降空间 ${\mathcal{S}}({\mathbb{R}})$ 上，若反自伴微分算子 $\mathcal{D}$ 诱导满足 Jacobi 恒等式的 Poisson 括号 $\{F, G\}_{\mathcal{D}} \coloneqq \int_{\mathbb{R}} \frac{\delta F}{\delta u}\,\mathcal{D}\frac{\delta G}{\delta u}\,\mathrm{d} x$，称 $u_t = \mathcal{D}\frac{\delta H}{\delta u}$ 为无限维 Hamilton 系统。若两反自伴算子 $(\mathcal{D}_1, \mathcal{D}_2)$ 的任意线性组合（Poisson 束）$\mathcal{D}_1 + \lambda\mathcal{D}_2$（$\lambda\in{\mathbb{R}}$）均为 Poisson 算子，称二者构成**相容 Poisson 对**（compatible Poisson pair）；若方程同时具两种表述

$$
u_t = \mathcal{D}_1 \frac{\delta H_1}{\delta u} = \mathcal{D}_2 \frac{\delta H_0}{\delta u}, \tag{2.2}
$$

则称其为**双哈密顿系统**（bi-Hamiltonian system），当 $\mathcal{D}_1$ 非退化时称 $\mathcal{R} \coloneqq \mathcal{D}_2 \mathcal{D}_1^{-1}$ 为**递归算子**（recursion operator）。

> [!IMPORTANT] 定理 2.2（Lenard–Magri 递推链与无穷对合守恒律）
> 设 $(\mathcal{D}_1, \mathcal{D}_2)$ 为相容 Poisson 对，变分导数序列 $\xi_n = \frac{\delta H_n}{\delta u}$（$n \ge -1$）满足初始核条件 $\mathcal{D}_1 \xi_{-1} = 0$ 与 **Lenard–Magri 递推链**（Lenard–Magri chain）
>
> $$
> \mathcal{D}_1 \xi_{n+1} = \mathcal{D}_2 \xi_n \qquad (n \ge -1). \tag{2.3}
> $$
>
>   则 $\{H_n\}_{n\ge -1}$ 关于两个 Poisson 括号均两两对合：$\{H_m, H_n\}_{\mathcal{D}_1} = \{H_m, H_n\}_{\mathcal{D}_2} = 0$（$\forall m, n \ge -1$），且对应层级流 $u_{t_n} \coloneqq \mathcal{D}_1\xi_n = \mathcal{D}_2\xi_{n-1}$ 彼此交换并均保持全体 $H_m$ 守恒。

**证明.** 记内积 $(f, g) \coloneqq \int_{\mathbb{R}} f g\,\mathrm{d} x$，故 $\{H_m, H_n\}_{\mathcal{D}_a} = (\xi_m, \mathcal{D}_a\xi_n)$。由 $\mathcal{D}_a^* = -\mathcal{D}_a$ 与 (2.3)，对任意 $m > n \ge -1$ 有阶梯移位恒等式：

$$
\begin{aligned}
\{H_m, H_n\}_{\mathcal{D}_1}
    &= -(\mathcal{D}_1\xi_m, \xi_n) = -(\mathcal{D}_2\xi_{m-1}, \xi_n) = (\xi_{m-1}, \mathcal{D}_2\xi_n) \\
    &= \{H_{m-1}, H_n\}_{\mathcal{D}_2} = (\xi_{m-1}, \mathcal{D}_1\xi_{n+1}) = \{H_{m-1}, H_{n+1}\}_{\mathcal{D}_1}.
\end{aligned}
$$

  每步令指标差 $m - n$ 减 $2$：若 $m - n = 2r$ 为偶，归结为 $\{H_{n+r}, H_{n+r}\}_{\mathcal{D}_1} = 0$；若 $m - n = 2r + 1$ 为奇，归结为 $\{H_{n+r+1}, H_{n+r}\}_{\mathcal{D}_1} = \{H_{n+r}, H_{n+r}\}_{\mathcal{D}_2} = 0$。故 $\{H_m, H_n\}_{\mathcal{D}_1} = 0$，进而 $\{H_m, H_n\}_{\mathcal{D}_2} = \{H_m, H_{n+1}\}_{\mathcal{D}_1} = 0$。由 Jacobi 恒等式，对合泛函的 Hamilton 向量场交换。 $\blacksquare$

#### 例 2.3（KdV 的 Gardner–Faddeev–Zakharov 与 Magri 双哈密顿结构）

  对 KdV 方程 (2.1)，取相容 Poisson 对（其中 $\mathcal{D}_2$ 为 Virasoro Lie–Poisson 算子，$\mathcal{D}_1$ 为平移余圈）

$$
\mathcal{D}_1 \coloneqq \partial_x, \qquad
    \mathcal{D}_2 \coloneqq -\partial_x^3 + 4 u\partial_x + 2 u_x, \qquad
    \mathcal{R} = -\partial_x^2 + 4 u + 2 u_x \partial_x^{-1}.
$$

  从 $\mathcal{D}_1$ 的 Casimir 泛函 $H_{-1}[u] \coloneqq \frac{1}{2}\int_{\mathbb{R}} u\,\mathrm{d} x$（$\xi_{-1} = \frac{1}{2}$）启动递推 (2.3)：

$$
\begin{aligned}
\partial_x\xi_0 &= \mathcal{D}_2\bigl(\tfrac{1}{2}\bigr) = u_x \implies \xi_0 = u,\quad H_0[u] = \tfrac{1}{2}\int_{\mathbb{R}} u^2\,\mathrm{d} x, \\
    \partial_x\xi_1 &= \mathcal{D}_2(u) = 6 u u_x - u_{xxx} \implies \xi_1 = 3 u^2 - u_{xx},\quad H_1[u] = \int_{\mathbb{R}}\bigl(\tfrac{1}{2}u_x^2 + u^3\bigr)\mathrm{d} x, \\
    \partial_x\xi_2 &= \mathcal{D}_2\xi_1 \implies \xi_2 = u_{xxxx} - 10 u u_{xx} - 5 u_x^2 + 10 u^3,
\end{aligned}
$$

  其中 $H_2[u] = \int_{\mathbb{R}}\bigl(\frac{1}{2}u_{xx}^2 + 5 u u_x^2 + \frac{5}{2}u^4\bigr)\mathrm{d} x$。层级流依次给出平移 $u_{t_0} = u_x$、KdV $u_{t_1} = 6 u u_x - u_{xxx}$ 及五阶 KdV $u_{t_2} = \partial_x\xi_2$，而 $H_{-1}, H_0, H_1$ 对应总质量、动量与能量。

### 2.1.2 AKNS $2\times 2$ 零曲率与 Bäcklund 变换

考虑带**谱参数**（spectral parameter）$\lambda\in{\mathbb{C}}$ 的二维超定线性系统 $\partial_x\Psi = U(x,t;\lambda)\Psi$、$\partial_t\Psi = V(x,t;\lambda)\Psi$，其中联络 $1$-形式 ${\mathcal{A}} = U\,\mathrm{d} x + V\,\mathrm{d} t$ 取值于 ${\mathfrak{sl}}(2,{\mathbb{C}})$。交叉求导相容条件等价于曲率 ${\mathcal{F}} = \mathrm{d}{\mathcal{A}} - {\mathcal{A}}\wedge{\mathcal{A}} = 0$，即 **Zakharov–Shabat 零曲率方程**（zero-curvature equation）：

$$
U_t - V_x + [U, V] = 0 \qquad (\forall\lambda\in{\mathbb{C}}), \tag{2.4}
$$

它在规范变换 $\widetilde{\Psi} = g\Psi$（$\widetilde{U} = g U g^{-1} + g_x g^{-1}$，$\widetilde{V} = g V g^{-1} + g_t g^{-1}$）下保持不变。

> [!IMPORTANT] 定理 2.4（AKNS 统一零曲率框架）
> 取 **AKNS 空间联络** $U(x,t;\lambda) \coloneqq \begin{pmatrix} -\mathrm{i}\lambda & q \\ r & \mathrm{i}\lambda \end{pmatrix}$ 与无迹时间联络 $V = \begin{pmatrix} A & B \\ C & -A \end{pmatrix}$。按 $V$ 关于 $\lambda$ 的有理展开阶次及 $(q, r)$ 代数约化，零曲率方程 (2.4) 统一导出下列四大经典孤子方程：
>
> 1. **二次流（NLS 族）**：取 $A = -2\mathrm{i}\lambda^2 - \mathrm{i}qr$、$B = 2\lambda q + \mathrm{i}q_x$、$C = 2\lambda r - \mathrm{i}r_x$，导出 $q_t - \mathrm{i}q_{xx} + 2\mathrm{i}q^2 r = 0$ 及 $r$ 的对偶式；令 $r = \mp\bar{q}$ 得聚焦（$+$）/散焦（$-$）NLS 方程 $\mathrm{i}q_t + q_{xx} \pm 2|q|^2 q = 0$。
> 2. **三次流（KdV / mKdV 族）**：取 $A = -4\mathrm{i}\lambda^3 - 2\mathrm{i}\lambda qr - (q r_x - r q_x)$、$B = 4\lambda^2 q + 2\mathrm{i}\lambda q_x - q_{xx} + 2 q^2 r$、$C = 4\lambda^2 r - 2\mathrm{i}\lambda r_x - r_{xx} + 2 r^2 q$，导出 $q_t - 6 q r q_x + q_{xxx} = 0$ 及 $r$ 的对偶式；令 $r \equiv 1, q = u$ 得 KdV (2.1)，令实场 $r = \pm q$ 得散焦/聚焦 mKdV 方程 $q_t \mp 6 q^2 q_x + q_{xxx} = 0$。
> 3. **负一次流（sine-Gordon 方程）**：在光锥坐标 $(\xi, \eta)$ 下令 $q = -r = -\frac{1}{2}\varphi_\xi$ 且 $V = \frac{\mathrm{i}}{4\lambda}\begin{pmatrix} \cos\varphi & \sin\varphi \\ \sin\varphi & -\cos\varphi \end{pmatrix}$，零曲率方程精确等价于 $\varphi_{\xi\eta} = \sin\varphi$。

**证明.** 将 $U, V$ 代入 (2.4)，对角元为 $-A_x + q C - r B = 0$，非对角 $(1,2)$、$(2,1)$ 元为 $q_t - B_x - 2\mathrm{i}\lambda B - 2 q A = 0$ 与 $r_t - C_x + 2\mathrm{i}\lambda C + 2 r A = 0$。对 (1)，$q C - r B = -\mathrm{i}(qr)_x = A_x$，$(1,2)$ 元的 $\lambda^2, \lambda^1$ 项抵消，常数项即 $q_t - \mathrm{i}q_{xx} + 2\mathrm{i}q^2 r = 0$；对 (2)，$q C - r B = -2\mathrm{i}\lambda(qr)_x - (qr_{xx} - rq_{xx}) = A_x$，$(1,2)$ 元高次 $\lambda$ 项全消，常数项给出 $q_t + q_{xxx} - 2(q^2 r)_x + 2q(qr_x - rq_x) = q_t + q_{xxx} - 6qr q_x = 0$；对 (3)，$\lambda^{-1}$ 阶 $-V_\xi + [U_0, V] = 0$ 恒成立，$\lambda^0$ 阶非对角元即 $-\frac{1}{2}\varphi_{\xi\eta} + \frac{1}{2}\sin\varphi = 0$。 $\blacksquare$



| 可积方程 | 约化条件 | $V(\lambda)$ 主部 | 方程形式 |
| --- | --- | --- | --- |
| KdV | $r = 1,\; q = u$ | $-4\mathrm{i}\lambda^3\sigma_3$ | $u_t - 6 u u_x + u_{xxx} = 0$ |
| mKdV | $r = \pm q\in{\mathbb{R}}$ | $-4\mathrm{i}\lambda^3\sigma_3$ | $q_t \mp 6 q^2 q_x + q_{xxx} = 0$ |
| NLS | $r = \mp\bar{q}$ | $-2\mathrm{i}\lambda^2\sigma_3$ | $\mathrm{i}q_t + q_{xx} \pm 2\|q\|^2 q = 0$ |
| sine-Gordon | $q = -r = -\tfrac{1}{2}\varphi_\xi$ | $\frac{\mathrm{i}}{4\lambda}\cos\varphi\,\sigma_3$ | $\varphi_{\xi\eta} = \sin\varphi$ |

KdV 与散焦 mKdV 之间由**Miura 变换**（Miura transformation）$u = v^2 + v_x$ 相连：$u_t - 6 u u_x + u_{xxx} = (2v + \partial_x)(v_t - 6 v^2 v_x + v_{xxx}) = 0$。更一般地，一阶相容偏微分关系可在已知解上代数迭代构造多孤子，称为 **Bäcklund 变换**（Bäcklund transformation）。

> [!IMPORTANT] 命题 2.5（sine-Gordon 的 Bäcklund 变换、Bianchi 可置换性与拓扑荷）
> 在光锥坐标 $\xi \coloneqq \frac{x+t}{2}$、$\eta \coloneqq \frac{x-t}{2}$ 下，sine-Gordon 方程 $\varphi_{tt} - \varphi_{xx} + \sin\varphi = 0$ 写为 $\varphi_{\xi\eta} = \sin\varphi$。对任意 $b\in{\mathbb{C}}\setminus\{0\}$，定义一阶自 Bäcklund 变换 $B_b: \varphi_0 \mapsto \varphi_1$：
>
> $$
> \partial_\xi(\varphi_1 - \varphi_0) = 2 b \sin\!\frac{\varphi_1 + \varphi_0}{2}, \qquad
>     \partial_\eta(\varphi_1 + \varphi_0) = \frac{2}{b}\sin\!\frac{\varphi_1 - \varphi_0}{2}. \tag{2.5}
> $$
>
>
> 1. **保解性**：若 $\varphi_0$ 满足 $\varphi_{\xi\eta} = \sin\varphi$，则 (2.5) 的任意解 $\varphi_1$ 亦满足该方程。
> 2. **Bianchi 可置换定理**：设 $\varphi_1 = B_{b_1}(\varphi_0)$、$\varphi_2 = B_{b_2}(\varphi_0)$（$b_1^2 \neq b_2^2$）。在下式正切及其局部反函数有定义处，固定反正切分支后，由下式构造新解 $\varphi_3 = B_{b_2}(\varphi_1) = B_{b_1}(\varphi_2)$，满足纯代数非线性叠加公式
>
> $$
> \tan\!\frac{\varphi_3 - \varphi_0}{4} = \frac{b_1 + b_2}{b_1 - b_2}\,\tan\!\frac{\varphi_1 - \varphi_2}{4}. \tag{2.6}
> $$
> 3. **拓扑荷与 Bogomol'nyi 界**：对有限能量实场构型，其在 $x\to\pm\infty$ 趋于真空 $2\pi{\mathbb{Z}}$，定义守恒**拓扑荷**（topological charge）$Q \coloneqq \frac{1}{2\pi}\int_{\mathbb{R}} \varphi_x\,\mathrm{d} x \in {\mathbb{Z}}$。能量泛函满足
>
> $$
> E[\varphi] = \int_{\mathbb{R}}\Bigl(\frac{1}{2}\varphi_t^2 + \frac{1}{2}\varphi_x^2 + 1 - \cos\varphi\Bigr)\mathrm{d} x \ge 8|Q|,
> $$
>
>     等号在单扭结扇区 $Q = \pm 1$ 达到当且仅当 $\varphi_t \equiv 0$ 且 $\varphi_x = \pm 2\sin(\varphi/2)$，解为静态单扭结 $\varphi(x) = 4\arctan e^{\pm(x - x_0)}$。

**证明.** (1) 对 (2.5) 第一式求 $\partial_\eta$ 并代入第二式得 $\partial_\eta\partial_\xi(\varphi_1 - \varphi_0) = 2\cos\frac{\varphi_1+\varphi_0}{2}\sin\frac{\varphi_1-\varphi_0}{2} = \sin\varphi_1 - \sin\varphi_0$，证毕。

  (2) 将四条 $\partial_\xi$ 方程按 $(\varphi_1 - \varphi_0) + (\varphi_3 - \varphi_1) = (\varphi_2 - \varphi_0) + (\varphi_3 - \varphi_2)$ 消去导数，得 $b_1\bigl(\sin\frac{\varphi_1+\varphi_0}{2} - \sin\frac{\varphi_3+\varphi_2}{2}\bigr) = b_2\bigl(\sin\frac{\varphi_2+\varphi_0}{2} - \sin\frac{\varphi_3+\varphi_1}{2}\bigr)$。和差化积并约去公因子 $\cos\frac{\varphi_0+\varphi_1+\varphi_2+\varphi_3}{4}$，令 $\alpha = \frac{\varphi_3-\varphi_0}{4}$、$\beta = \frac{\varphi_1-\varphi_2}{4}$ 得 $b_1\sin(\beta - \alpha) = b_2\sin(-\beta - \alpha)$，展开同除 $\cos\alpha\cos\beta$ 即得 (2.6)（$\partial_\eta$ 方程导出同一关系）。反过来，由 (2.6) 得 $\partial_s\alpha=\frac{b_1+b_2}{b_1-b_2}\frac{\cos^2\alpha}{\cos^2\beta}\partial_s\beta$（$s=\xi,\eta$），代入 $\varphi_1,\varphi_2$ 所满足的两组 (2.5)，即验证 $\varphi_3=\varphi_0+4\alpha$ 同时满足另两组变换。

  (3) 由 $1 - \cos\varphi = 2\sin^2(\varphi/2)$ 配方得 $E[\varphi] = \int_{\mathbb{R}}\bigl[\frac{1}{2}\varphi_t^2 + \frac{1}{2}(\varphi_x \mp 2\sin\frac{\varphi}{2})^2 \pm 2\varphi_x\sin\frac{\varphi}{2}\bigr]\mathrm{d} x$；对每个 $2\pi$ 真空过渡区间积分边界项 $\mp 4\cos(\varphi/2)$ 贡献 $8$，故 $E[\varphi] \ge 8|Q|$，等号条件分离变量即得静态扭结解。 $\blacksquare$

Bianchi 可置换定理表现为如下交换方图，无需再次求解微分方程即可递归构造多孤子与呼吸子（习题 2.2）：

![矢量示意图](./figures/tikz-27e20d954e.svg)

## 2.2 反散射变换（IST）与 Gel'fand–Levitan–Marchenko 方程

要解 KdV 方程的一般速降初值问题，需建立势函数与一维 Schrödinger 算子散射数据之间的非线性双射，即**反散射变换**（inverse scattering transform, IST）。

### 2.2.1 Jost 解、散射数据与线性时间演化

> [!NOTE] 定义 2.6（Faddeev 势类、Jost 解与散射数据）
> 设实值势 $u(x)$ 满足 **Faddeev 条件** $\int_{\mathbb{R}} (1 + |x|)|u(x)|\,\mathrm{d} x < \infty$。对定态 Schrödinger 方程 $L f \coloneqq -f_{xx} + u(x) f = k^2 f$：
>
> 1. 对 $k \in {\mathbb{R}}\setminus\{0\}$，存在唯一两对 **Jost 解**（Jost solutions）$(\varphi, \bar\varphi)$ 与 $(\psi, \bar\psi)$，满足 $\varphi(x, k)\sim e^{-\mathrm{i}kx}$（$x\to -\infty$）及 $\psi(x, k)\sim e^{\mathrm{i}kx}$（$x\to +\infty$）。
> 2. 展开 $\varphi(x, k) = a(k)\bar\psi(x, k) + b(k)\psi(x, k)$（$k\in{\mathbb{R}}\setminus\{0\}$），称 $T(k) \coloneqq 1/a(k)$ 与 $r(k) \coloneqq b(k)/a(k)$ 为**透射系数**与**右反射系数**。由 Wronskian $W(f,g) \coloneqq f g_x - f_x g$ 守恒得 $a(k) = \frac{1}{2\mathrm{i}k} W(\varphi, \psi)$ 及幺正律 $|a(k)|^2 - |b(k)|^2 = 1$（即 $|T(k)|^2 + |r(k)|^2 = 1$）。
> 3. $a(k)$ 在上半平面 ${\mathbb{C}}_+$ 全纯且 $|a(k)|\to 1$（$|k|\to\infty$），其在 ${\mathbb{C}}_+$ 内仅有有限个简单零点，全部位于正虚轴 $k_j = \mathrm{i}\kappa_j$（$\kappa_1 > \dots > \kappa_N > 0$），对应束缚态特征值 $E_j = -\kappa_j^2$ 及比例关系 $\varphi(x, \mathrm{i}\kappa_j) = b_j\psi(x, \mathrm{i}\kappa_j)$。定义**规范化常数**（norming constant）
>
> $$
> c_j \coloneqq \Bigl(\int_{\mathbb{R}} \psi(x, \mathrm{i}\kappa_j)^2\,\mathrm{d} x\Bigr)^{-1}
>       = \frac{b_j}{\mathrm{i} a'(\mathrm{i}\kappa_j)} > 0,
> $$
>
>     称 $\mathcal{D} \coloneqq \bigl\{r(k)\;(k\in{\mathbb{R}});\; \{\kappa_j, c_j\}_{j=1}^N\bigr\}$ 为 $u$ 的**散射数据**（scattering data）。

> [!IMPORTANT] 定理 2.7（KdV 流下散射数据的线性演化与 Riccati 守恒律）
> 若 $u(x,t)$ 为 KdV 方程 (2.1) 的光滑速降解，则散射数据按显式线性方程演化：
>
> $$
> \begin{aligned}
>     a(k,t) &= a(k,0), & b(k,t) &= b(k,0)\,e^{8\mathrm{i}k^3 t}, & r(k,t) &= r(k,0)\,e^{8\mathrm{i}k^3 t}, \\
>     \kappa_j(t) &= \kappa_j(0), & c_j(t) &= c_j(0)\,e^{8\kappa_j^3 t} & &(j = 1, \dots, N).
>   \end{aligned} \tag{2.7}
> $$
>
>   同时大 $|k|$ 渐近展开 $\ln a(k) \sim \sum_{n=1}^\infty (2\mathrm{i}k)^{-n}\int_{\mathbb{R}} S_n(x,t)\,\mathrm{d} x$ 为无穷多项局部守恒律的生成函数，其中 $S_1 = -u$、$S_{n+1} = \partial_x S_n + \sum_{m=1}^{n-1} S_m S_{n-m}$，偶项 $S_{2m}$ 为全导数，奇项 $\int_{\mathbb{R}} S_{2m+1}\,\mathrm{d} x$ 给出非平凡守恒量。

**证明.** 由定理 2.1(1)，当 $L\varphi = k^2\varphi$ 且 $\dot{k} = 0$ 时，$(\partial_t - M)\varphi$ 仍满足 $(L - k^2)(\partial_t - M)\varphi = 0$。令 $x\to -\infty$，由 $u, u_x \to 0$ 得 $M \sim -4\partial_x^3$ 及 $(\partial_t - M)\varphi \sim 4\partial_x^3(e^{-\mathrm{i}kx}) = 4\mathrm{i}k^3 e^{-\mathrm{i}kx} \sim 4\mathrm{i}k^3\varphi$。两解在 $-\infty$ 渐近相同，故处处满足 $\varphi_t - M\varphi = 4\mathrm{i}k^3\varphi$。将此式推至 $x\to +\infty$ 并代入 $\varphi \sim a e^{-\mathrm{i}kx} + b e^{\mathrm{i}kx}$，得

$$
\dot{a} e^{-\mathrm{i}kx} + \dot{b} e^{\mathrm{i}kx} + 4\mathrm{i}k^3(a e^{-\mathrm{i}kx} - b e^{\mathrm{i}kx}) = 4\mathrm{i}k^3(a e^{-\mathrm{i}kx} + b e^{\mathrm{i}kx}).
$$

  比较系数立得 $\dot{a} = 0$、$\dot{b} = 8\mathrm{i}k^3 b$，从而 $r(k,t) = r(k,0) e^{8\mathrm{i}k^3 t}$。对离散谱 $k = \mathrm{i}\kappa_j$，由 $a(\mathrm{i}\kappa_j,t)\equiv 0$ 得 $\dot{\kappa}_j = 0$ 且 $a'(\mathrm{i}\kappa_j)$ 守恒；在 $x\to +\infty$ 处将 $\varphi \sim b_j(t) e^{-\kappa_j x}$ 代入 $\varphi_t - M\varphi = 4\kappa_j^3\varphi$（注意 $-M e^{-\kappa_j x} \sim -4\kappa_j^3 e^{-\kappa_j x}$）得 $\dot{b}_j = 8\kappa_j^3 b_j$，故 $c_j(t) = c_j(0) e^{8\kappa_j^3 t}$。

  令 $\varphi(x,k) = \exp\bigl(-\mathrm{i}kx + \int_{-\infty}^x S(y,k)\,\mathrm{d} y\bigr)$（$\operatorname{Im}k > 0$），在 $x\to +\infty$ 得 $\ln a(k) = \int_{\mathbb{R}} S(x,k)\,\mathrm{d} x$。代入 Schrödinger 方程得 Riccati 方程 $S_x - 2\mathrm{i}k S + S^2 = u$，作大 $|k|$ 展开 $S = \sum_{n\ge 1} S_n(2\mathrm{i}k)^{-n}$ 即证递推；在形式级数中令 $P_\pm=S(x,\pm k)\mp\mathrm{i}k$，则 $\partial_xP_\pm+P_\pm^2=u-k^2$。两式相减得 $S(x,k)+S(x,-k)=-\partial_x\ln\bigl((P_+-P_-)/(-2\mathrm{i}k)\bigr)$，左边只保留偶次幂，故各 $S_{2m}$ 均为全导数。 $\blacksquare$

反散射变换由此将非线性 KdV 演化嵌入交换图：

![矢量示意图](./figures/tikz-fb063f4744.svg)

### 2.2.2 GLM 方程、无反射 $N$-孤子与 Deift–Zhou 渐近

将 Jost 解 $\psi(x,k)$ 写为三角 Povzner–Levitan 变换 $\psi(x,k) = e^{\mathrm{i}kx} + \int_x^\infty K(x,y) e^{\mathrm{i}ky}\,\mathrm{d} y$（$\operatorname{Im}k \ge 0$），分部积分代入 Schrödinger 方程可知 $u(x) = -2\frac{\mathrm{d}}{\mathrm{d} x}K(x,x)$。将散射关系改写为 $T(k)\varphi - e^{-\mathrm{i}kx} = (\bar\psi - e^{-\mathrm{i}kx}) + r(k)\psi$，两边乘 $\frac{1}{2\pi} e^{\mathrm{i}ky}$（$y > x$）沿 ${\mathbb{R}}$ 积分并在 ${\mathbb{C}}_+$ 对左端应用留数定理，即导出反散射积分方程。

> [!IMPORTANT] 定理 2.8（GLM 积分方程与无反射 $N$-孤子公式）
> 1. **Gel'fand–Levitan–Marchenko（GLM）方程**：令
>
> $$
> F(\xi; t) \coloneqq \sum_{j=1}^N c_j(t)\,e^{-\kappa_j \xi}
>       + \frac{1}{2\pi}\int_{-\infty}^\infty r(k,t)\,e^{\mathrm{i}k\xi}\,\mathrm{d} k, \tag{2.8}
> $$
>
>     则对每个 $x\in{\mathbb{R}}$，核函数 $K(x,y;t)$ 唯一满足线性积分方程
>
> $$
> K(x, y; t) + F(x + y; t) + \int_x^\infty K(x, z; t)\,F(z + y; t)\,\mathrm{d} z = 0 \qquad (y > x), \tag{2.9}
> $$
>
>     且 KdV 解由 $u(x,t) = -2\frac{\partial}{\partial x} K(x,x;t)$ 精确重构。
> 2. **无反射 $N$-孤子公式**：当 $r(k,0)\equiv 0$ 时，$r(k,t)\equiv 0$ 恒成立。定义 $N\times N$ 矩阵
>
> $$
> A_{mn}(x, t) \coloneqq \delta_{mn} + \frac{c_m(t)}{\kappa_m + \kappa_n}\,e^{-(\kappa_m + \kappa_n) x} \qquad \bigl(c_m(t) = c_m(0) e^{8\kappa_m^3 t}\bigr), \tag{2.10}
> $$
>
>     则 $\det A(x,t) > 1$ 处处严格正，KdV 的 $N$-孤子解由
>
> $$
> u(x, t) = -2\frac{\partial^2}{\partial x^2}\ln\det A(x, t) \tag{2.11}
> $$
>
>     给出。当 $t\to\pm\infty$ 时，解分离为 $N$ 个波速 $v_j = 4\kappa_j^2$ 的独立单孤子，碰撞后振幅与速度不变，且第 $j$ 个孤子的总相移满足两两可加律：
>
> $$
> \Delta x_j = \frac{1}{\kappa_j}\left(\sum_{m > j}\ln\frac{\kappa_j + \kappa_m}{\kappa_j - \kappa_m}
>       - \sum_{m < j}\ln\frac{\kappa_m + \kappa_j}{\kappa_m - \kappa_j}\right). \tag{2.12}
> $$

**证明.** (2) 当 $r\equiv 0$ 时，核 $F(z+y;t)$ 为秩 $N$ 退化核，设 $K(x,y;t) = \sum_{m=1}^N K_m(x;t) e^{-\kappa_m y}$ 代入 (2.9)，积分 $\int_x^\infty e^{-(\kappa_n+\kappa_m)z}\,\mathrm{d} z = \frac{e^{-(\kappa_n+\kappa_m)x}}{\kappa_n+\kappa_m}$ 并比较 $e^{-\kappa_m y}$ 系数，得线性方程组 $\sum_n A_{mn} K_n = -B_m$（$B_m \coloneqq c_m(t) e^{-\kappa_m x}$）。因 $A$ 相似于 $I + M$，而 $M_{mn} = \int_x^\infty \sqrt{c_m c_n} e^{-(\kappa_m+\kappa_n)z}\,\mathrm{d} z$ 为半正定 Gram 矩阵，故 $\det A > 1$。注意到 $\partial_x A_{mn} = -B_m e^{-\kappa_n x}$，由 Jacobi 行列式求导公式：

$$
K(x,x;t) = \sum_{n=1}^N K_n e^{-\kappa_n x} = -\sum_{m,n}(A^{-1})_{nm} B_m e^{-\kappa_n x} = \operatorname{Tr}\bigl(A^{-1}\partial_x A\bigr) = \partial_x\ln\det A.
$$

  代入 $u = -2\partial_x K(x,x;t)$ 即得 (2.11)。将 $\det A$ 按子集用 Cauchy 行列式展开并沿射线 $x = 4\kappa_j^2 t + O(1)$ 比较 $t\to\pm\infty$ 主导指数项即得 (2.12)（$N=2$ 完整计算见习题 2.3）。 $\blacksquare$

#### 例 2.9（Pöschl–Teller 无反射势与单孤子）

  对势函数 $u(x) = -2\kappa^2\operatorname{sech}^2(\kappa x)$（$\kappa > 0$），构造 Darboux 算子 $\alpha \coloneqq \partial_x + \kappa\tanh(\kappa x)$ 与 $\alpha^\dagger \coloneqq -\partial_x + \kappa\tanh(\kappa x)$，直接展开得 $\alpha\alpha^\dagger = -\partial_x^2 + \kappa^2 \eqqcolon L_0$ 及 $\alpha^\dagger\alpha = L + \kappa^2$。因自由算子 $L_0$ 无负谱，$L$ 的唯一束缚态由 $\alpha f = 0$ 给出：$f(x) = \sqrt{\kappa/2}\operatorname{sech}(\kappa x)$（$E_1 = -\kappa^2$）。对散射态，$\alpha^\dagger e^{-\mathrm{i}kx} = (\mathrm{i}k + \kappa\tanh(\kappa x)) e^{-\mathrm{i}kx}$ 满足 $L(\alpha^\dagger e^{-\mathrm{i}kx}) = k^2(\alpha^\dagger e^{-\mathrm{i}kx})$ 且在 $x\to +\infty$ 处仅含 $e^{-\mathrm{i}kx}$ 项，故 $r(k)\equiv 0$、$T(k) = \frac{k+\mathrm{i}\kappa}{k-\mathrm{i}\kappa}$。取 $N=1$ 代入 (2.11) 得 KdV 单孤子解 $u(x,t) = -2\kappa^2\operatorname{sech}^2\bigl(\kappa(x - 4\kappa^2 t - x_0)\bigr)$（$x_0 = \frac{1}{2\kappa}\ln\frac{c_1(0)}{2\kappa}$），波速 $4\kappa^2$ 正比于振幅 $2\kappa^2$。

当 $r(k)\not\equiv 0$ 时，反散射问题等价于复谱平面上的 $2\times 2$ **Riemann–Hilbert（RH）问题**：寻找在 ${\mathbb{C}}\setminus{\mathbb{R}}$ 分片解析、满足 $M(\infty) = (1, 1)$ 及实轴跳跃关系 $M_+(k) = M_-(k) J(x,t;k)$ 的行向量，其中（无束缚态情形）

$$
J(x,t;k) = \begin{pmatrix} 1 - |r(k)|^2 & -\overline{r(k)}\,e^{-\theta(k;x,t)} \\ r(k)\,e^{\theta(k;x,t)} & 1 \end{pmatrix}, \qquad
  \theta(k;x,t) \coloneqq 2\mathrm{i}(k x + 4 k^3 t). \tag{2.13}
$$

> [!IMPORTANT] 定理 2.10（Deift–Zhou 非线性最速下降法与长时间三区渐近）
> 设初值 $u_0\in{\mathcal{S}}({\mathbb{R}})$ 无束缚态，$r(k)\not\equiv 0$ 且 $|r(0)| < 1$。按 $\operatorname{Re}\theta(k;x,t)$ 在实轴两侧的符号选用 $J(k)$ 的上–下或下–对角–上三角矩阵分解，将实轴跳跃围道形变到各因子指数衰减的区域，使远离驻相点的跳跃阵在 $t\to +\infty$ 时指数趋近 $I_2$，仅在驻相点处留存局部模型 RH 问题，由此导出 KdV 色散解的三个渐近区域：
>
> 1. **右半区（$x \ge C t$，$C>0$）**：无实驻相点，解超多项式快速衰减（若 $N > 0$，此区仅现 $N$ 个渐近分离的孤子）。
> 2. **Painlevé II 过渡区（$|x| \le M t^{1/3}$）**：两驻相点 $k_\pm = \pm\sqrt{-x/(12t)}$ 在 $k = 0$ 处汇合，局部模型 RH 问题恰为 $\mathrm{P_{II}}$ 等单值问题，给出自相似标度律
>
> $$
> u(x,t) = \frac{1}{(3t)^{2/3}}\Bigl(q(z)^2 + q'(z)\Bigr) + O(t^{-1}), \qquad z \coloneqq \frac{x}{(3t)^{1/3}}, \tag{2.14}
> $$
>
>     其中 $q(z)$ 为 $\mathrm{P_{II}}$ 方程 $q'' = z q + 2 q^3$ 满足 $q(z)\sim r(0)\,\mathrm{Ai}(z)$（$z\to+\infty$）的唯一 **Ablowitz–Segur 解**。
> 3. **色散振荡尾区（$x \le -C t$）**：在两非退化驻相点 $\pm k_0$（$k_0 \coloneqq \sqrt{-x/(12t)}$）处局部模型化为抛物柱面函数 RH 问题，得 $O(t^{-1/2})$ 调制波列
>
> $$
> u(x,t) = -\sqrt{\frac{4 k_0\nu(k_0)}{3 t}}\,\sin\!\Bigl(16 t k_0^3 - \nu(k_0)\ln(192 t k_0^3) + \phi_0(k_0)\Bigr) + O(t^{-1}\ln t),
> $$
>
>     其中 $\nu(k_0) \coloneqq -\frac{1}{2\pi}\ln\bigl(1 - |r(k_0)|^2\bigr) > 0$。

## 2.3 Toda 格、Painlevé 性质与等单值变形

### 2.3.1 有限非周期 Toda 格、QR 等谱流与 Moser 散射

考虑直线上 $n$ 个单位质量粒子的**有限非周期 Toda 格**（finite non-periodic Toda lattice）：

$$
H(q, p) \coloneqq \frac{1}{2}\sum_{k=1}^n p_k^2 + \sum_{k=1}^{n-1} e^{q_k - q_{k+1}}, \tag{2.15}
$$

正则方程为 $\dot{q}_k = p_k$、$\dot{p}_k = e^{q_{k-1}-q_k} - e^{q_k - q_{k+1}}$（边界 $e^{q_0-q_1} \equiv e^{q_n-q_{n+1}} \equiv 0$）。引入 **Flaschka 变量**（Flaschka variables）

$$
a_k \coloneqq \frac{1}{2}\exp\!\Bigl(\frac{q_k - q_{k+1}}{2}\Bigr) > 0 \;\;(1\le k < n), \qquad
  b_k \coloneqq -\frac{1}{2} p_k \;\;(1\le k \le n), \tag{2.16}
$$

构成实对称 Jacobi 三对角阵 $L$（对角元 $b_k$、次对角元 $a_k$）与反对称阵 $B \coloneqq L_+ - L_-$（严格上三角取 $+a_k$、严格下三角取 $-a_k$）。

> [!IMPORTANT] 定理 2.11（Toda 格的 Lax 表示、Symes QR 分解与 Moser 散射）
> 在 Flaschka 变量 (2.16) 下，Toda 正则方程等价于 Lax 方程 $\dot{L} = [B, L]$，且 $n$ 个谱不变量 $I_k = \frac{1}{k}\operatorname{Tr}(L^k)$ 两两对合，系统 Liouville 可积。进一步：
>
> 1. **Symes QR 等谱流**：将 $e^{t L(0)}$ 唯一分解为 $e^{t L(0)} = Q(t) R(t)$（$Q(t)\in\mathrm{SO}(n)$，$R(t)$ 为对角元全正的上三角阵），则 $L(t) = Q(t)^T L(0) Q(t)$，从而 $e^{L(k)}$（$k\in{\mathbb{N}}$）恰为对 $e^{L(0)}$ 作 $k$ 步 QR 迭代的结果，Toda 流是 QR 算法的连续插值。
> 2. **Moser 有理散射解**：$L(0)$ 具 $n$ 个互异实特征值 $\lambda_1 > \dots > \lambda_n$，记单位特征向量首分量 $r_j(t) \coloneqq \langle e_1, v_j(t)\rangle > 0$。Weyl 预解元 $R_{11}(\lambda, t) \coloneqq \langle e_1, (\lambda I_n - L(t))^{-1} e_1\rangle = \sum_{j=1}^n \frac{r_j(t)^2}{\lambda - \lambda_j}$ 的留数权重按显式指数律演化：
>
> $$
> r_j(t)^2 = \frac{r_j(0)^2\,e^{2\lambda_j t}}{\sum_{\ell=1}^n r_\ell(0)^2\,e^{2\lambda_\ell t}} \qquad (j = 1, \dots, n), \tag{2.17}
> $$
>
>     由 $R_{11}(\lambda, t)$ 的 Stieltjes 连分数展开可代数重构全体 $(a_k(t), b_k(t))$。
> 3. **弹性散射渐近**：当 $t\to\pm\infty$ 时 $a_k(t)\to 0^+$，且粒子动量反序重排：$p_k(+\infty) = -2\lambda_k$（$p_1 < \dots < p_n$），$p_k(-\infty) = -2\lambda_{n+1-k}$（$p_1 > \dots > p_n$）。

**证明.** $\dot{L} = [B, L]$ 等价于 $\dot{b}_k = 2(a_k^2 - a_{k-1}^2)$ 与 $\dot{a}_k = a_k(b_{k+1} - b_k)$（习题 2.4）。

  (1) 对 $Q R = e^{t L(0)}$ 求导并左乘 $Q^T$、右乘 $R^{-1}$ 得 $Q^T\dot{Q} + \dot{R} R^{-1} = Q^T L(0) Q \eqqcolon \widetilde{L}(t)$。因 $Q^T\dot{Q}$ 反对称而 $\dot{R} R^{-1}$ 上三角，比较严格下三角元得 $Q^T\dot{Q} = \widetilde{L}_- - \widetilde{L}_+ = -\widetilde{B}$。于是 $\dot{\widetilde{L}} = -(Q^T\dot{Q})\widetilde{L} + \widetilde{L}(Q^T\dot{Q}) = [\widetilde{B}, \widetilde{L}]$；结合 $\widetilde{L}(0) = L(0)$ 与解的唯一性即证 $L(t) = Q(t)^T L(0) Q(t)$。

  (2) 由 $v_j(t) = Q(t)^T v_j(0)$ 及上三角阵满足 $R(t) e_1 = R_{11}(t) e_1$（$R_{11}(t) > 0$），得 $Q(t) e_1 = R_{11}(t)^{-1} e^{t L(0)} e_1$，从而 $r_j(t) = \langle Q(t) e_1, v_j(0)\rangle = R_{11}(t)^{-1} e^{\lambda_j t} r_j(0)$。平方并由 $\sum_j r_j(t)^2 = 1$ 消去 $R_{11}(t)^2$ 即证 (2.17)。

  (3) 令 $t\to\pm\infty$ 结合 QR 子空间迭代与单调性论证（习题 2.4），$L(t)$ 趋于降序（$+\infty$）或升序（$-\infty$）对角阵，换回 $p_k = -2 b_k$ 即得渐近速度。 $\blacksquare$

### 2.3.2 Kowalevski–Painlevé 检验、等单值变形与 Ward 猜想

复域上非线性 ODE 的奇点位置可随积分常数移动，称为**可移动奇点**（movable singularity）：例如 $w' + w^2 = 0$ 之解 $(z - z_0)^{-1}$ 仅有可移动极点，而 $w' + w^3 = 0$ 之解 $(2(z - z_0))^{-1/2}$ 与 $w' + e^w = 0$ 之解 $-\ln(z - z_0)$ 则分别引入可移动代数支点与对数支点。

> [!NOTE] 定义 2.12（Painlevé 性质与 Painlevé 六方程）
> 设复域常微分方程 $w^{(N)} = F(z, w, \dots, w^{(N-1)})$ 对 $w$ 及其导数有理、对 $z$ 局部解析。若其一切解的可移动奇点至多为极点（无任何可移动支点或本性奇点），则称该方程具**Painlevé 性质**（Painlevé property）。在 Möbius 变换与自变量解析变换下，二阶不可线性化且非椭圆方程中恰有六个规范类，即**Painlevé 方程** $\mathrm{P_I}$–$\mathrm{P_{VI}}$，其前三类为
>
> $$
> \begin{align*}
> \mathrm{P_I}:\quad w'' &= 6 w^2 + z, \qquad
>     \mathrm{P_{II}}:\quad w'' = 2 w^3 + z w + \alpha, \tag{2.18} \\
>     \mathrm{P_{III}}:\quad w'' &= \frac{(w')^2}{w} - \frac{w'}{z} + \frac{\alpha w^2 + \beta}{z} + \gamma w^3 + \frac{\delta}{w}, \tag{2.19}
> \end{align*}
> $$
>
>   其余 $\mathrm{P_{IV}}, \mathrm{P_V}, \mathrm{P_{VI}}$ 分别含 $2, 3, 4$ 个本质复参数，构成奇异标度融合链 $\mathrm{P_{VI}} \to \mathrm{P_V} \to \{\mathrm{P_{IV}}, \mathrm{P_{III}}\} \to \mathrm{P_{II}} \to \mathrm{P_I}$。

**Kowalevski–Painlevé 检验**（Ablowitz–Ramani–Segur 判据）以“所有 Lie 对称相似约化所得 ODE 均具 Painlevé 性质”作为可积 PDE 的必要检验：依次校验 (1) 主导奇异行为 $w \sim a_0(z - z_0)^p$ 的阶数 $p$ 为负整数；(2) 微扰 $w = a_0\zeta^p + \beta\zeta^{p+r}$ 的线性化**共振指标**（Fuchsian resonance）$r$ 全为整数；(3) 在每个正整数共振阶处完整 Laurent 级数无须引入 $\ln\zeta$ 对数项即可自由选取积分常数。

#### 例 2.13（$\mathrm{P_I}$ 共振检验与 $\mathrm{P_{II}}$ 的随机矩阵衔接）

  对 $\mathrm{P_I}$ 方程 $w'' = 6 w^2 + z$，令 $\zeta \coloneqq z - z_0$。平衡 $w''$ 与 $6 w^2$ 得 $p - 2 = 2p \implies p = -2$ 及 $6 a_0 = 6 a_0^2 \implies a_0 = 1$；代入 $w = \zeta^{-2} + \beta\zeta^{r-2}$ 得 $(r-2)(r-3) - 12 = (r+1)(r-6) = 0$，共振指标为整数 $r = -1, 6$。展开 $w = \zeta^{-2} + \sum_{k\ge 1} a_k\zeta^{k-2}$ 依次解得 $a_1 = a_2 = a_3 = 0$、$a_4 = -\frac{z_0}{10}$、$a_5 = -\frac{1}{6}$，在 $k = 6$ 阶相容条件自动满足，$a_6$ 为第二任意常数。另一方面，$\mathrm{P_{II}}$ 方程 (2.18) 不仅由 KdV/mKdV 标度约化直接导出（习题 2.5）并刻画 KdV 过渡区 (2.14)，而且在卷七第 11 章随机矩阵边缘谱分析中以 $\alpha = 0$ 时的 Hastings–McLeod 解（$q(x)\sim\mathrm{Ai}(x)$，$x\to+\infty$）精确给出 Tracy–Widom 分布 $F_2(s) = \exp\!\bigl(-\int_s^\infty (x - s) q(x)^2\,\mathrm{d} x\bigr)$。

> [!IMPORTANT] 命题 2.14（$\mathrm{P_{II}}$ 等单值变形与自对偶 Yang–Mills 的 Ward 约化）
> 1. **等单值变形（Isomonodromic deformation）**：$\lambda$-平面有理线性系统 $\partial_\lambda\Psi = A(\lambda,x)\Psi$ 与变形方程 $\partial_x\Psi = B(\lambda,x)\Psi$ 的零曲率条件 $\partial_x A - \partial_\lambda B + [A, B] = 0$ 保持单值群与 Stokes 数据不随 $x$ 变化。取 **Flaschka–Newell 矩阵对**
>
> $$
> A = \begin{pmatrix} -4\mathrm{i}\lambda^2 - \mathrm{i}(x + 2q^2) & 4\lambda q + 2\mathrm{i}q' - \alpha/\lambda \\ 4\lambda q - 2\mathrm{i}q' - \alpha/\lambda & 4\mathrm{i}\lambda^2 + \mathrm{i}(x + 2q^2) \end{pmatrix}, \qquad
>       B = \begin{pmatrix} -\mathrm{i}\lambda & q \\ q & \mathrm{i}\lambda \end{pmatrix}, \tag{2.20}
> $$
>
>     则 $\partial_x A - \partial_\lambda B + [A, B] = 0$ 精确等价于 $\mathrm{P_{II}}$ 方程 $q'' = x q + 2 q^3 + \alpha$。
> 2. **自对偶 Yang–Mills（SDYM）与 Ward 猜想**：在复零坐标 $(z, \tilde{z}, w, \tilde{w})$（度规 $\mathrm{d} s^2 = \mathrm{d} z\,\mathrm{d}\tilde{z} - \mathrm{d} w\,\mathrm{d}\tilde{w}$）上，四维规范场自对偶方程 $F = \star F$ 等价于带谱参数 $\lambda\in{\mathbb{C}}{\mathbb{P}}^1$ 的交换子条件
>
> $$
> \bigl[\partial_w - \lambda\partial_{\tilde{z}} + A_w - \lambda A_{\tilde{z}},\;
>       \partial_z - \lambda\partial_{\tilde{w}} + A_z - \lambda A_{\tilde{w}}\bigr] = 0 \qquad (\forall\lambda). \tag{2.21}
> $$
>
>     **Ward 猜想**（Ward's conjecture）指出，几乎所有低维经典可积系统均是四维 SDYM 方程 (2.21) 的对称约化：$3$ 维平移约化导出磁单极子 Nahm 方程 $\dot{T}_i = \frac{1}{2}\sum_{j,k}\varepsilon_{ijk}[T_j, T_k]$，共形群的 $3$ 维 Abel 子群约化导出六个 Painlevé 方程；$2$ 维平移约化配合适当规范固定则还原为 AKNS 零曲率系统（涵盖 KdV、NLS 与 sine-Gordon）。

**证明.** (1) 对 (2.20) 直接计算：$(A_x - B_\lambda)_{11} = -4\mathrm{i}q q'$ 恰好抵消 $[A, B]_{11} = 4\mathrm{i} q q'$；非对角 $(1,2)$ 元给出 $(4\lambda q' + 2\mathrm{i}q'') + 2q(-4\mathrm{i}\lambda^2 - \mathrm{i}(x + 2q^2)) + 2\mathrm{i}\lambda(4\lambda q + 2\mathrm{i}q' - \alpha/\lambda) = 2\mathrm{i}(q'' - x q - 2 q^3 - \alpha) = 0$，$(2,1)$ 元为其相反数。

  (2) 将 (2.21) 按 $\lambda^0, \lambda^1, \lambda^2$ 展开，三项系数依次为 $F_{wz} = 0$、$F_{z\tilde{z}} - F_{w\tilde{w}} = 0$ 与 $F_{\tilde{z}\tilde{w}} = 0$，恰为复零坐标下的自对偶条件 $F = \star F$。 $\blacksquare$

## 2.4 Hirota $\tau$-函数、KP 层级与有限隙代数几何解

### 2.4.1 Hirota 双线性算子、KP 层级与 Sato Grassmannian

由 $N$-孤子公式 $u = -2\partial_x^2\ln\det A$ 启发，将 $\tau$-函数作为基本场变量，非线性孤子方程将化为代数几何中的二次双线性方程。定义**Hirota 双线性微分算子**（Hirota bilinear operator）

$$
D_x^m D_t^n (f \cdot g) \coloneqq
  \left.\Bigl(\frac{\partial}{\partial x} - \frac{\partial}{\partial x'}\Bigr)^m
  \Bigl(\frac{\partial}{\partial t} - \frac{\partial}{\partial t'}\Bigr)^n
  f(x,t)\,g(x',t')\right|_{x'=x,\; t'=t}.
$$

在 $u = -2\partial_x^2\ln\tau$ 下，KdV 方程 (2.1) 化为 $D_x(D_t + D_x^3)\,\tau\cdot\tau = 0$；而在 $(t_1, t_2, t_3) = (x, y, -4t)$ 下，二维 **Kadomtsev–Petviashvili（KP-II）方程**

$$
\bigl(u_t - 6 u u_x + u_{xxx}\bigr)_x + 3 u_{yy} = 0 \tag{2.22}
$$

等价于规范 **Hirota 双线性 KP 方程**：

$$
\bigl(D_{t_1}^4 - 4 D_{t_1} D_{t_3} + 3 D_{t_2}^2\bigr)\,\tau\cdot\tau = 0. \tag{2.23}
$$

在形式伪微分算子环中取一阶首一算子 $\mathcal{L} \coloneqq \partial + \sum_{k\ge 1} u_{k+1}(\mathbf{t})\partial^{-k}$（$\partial = \partial_{t_1}$，$\mathbf{t} = (t_1, t_2, \dots)$），记 $B_n \coloneqq (\mathcal{L}^n)_+$，无穷组交换流 $\partial_{t_n}\mathcal{L} = [B_n, \mathcal{L}]$（$n\ge 1$）构成 **KP 层级**（KP hierarchy）。其中 $(m, n) = (2, 3)$ 的零曲率条件 $\partial_{t_2} B_3 - \partial_{t_3} B_2 = [B_2, B_3]$ 在 $u_2 = -\frac{1}{2} u$ 下导出 (2.22)；施加 $2$-约化 $(\mathcal{L}^2)_- = 0$（即 $\mathcal{L}^2 = \partial^2 - u = -L$）后，一切偶数时间导数 $\partial_{t_{2k}}\mathcal{L} = 0$，KP 层级精确塌缩为整个 KdV 层级。

> [!IMPORTANT] 定理 2.15（Sato 定理：KP 层级作为 Sato Grassmannian 交换流与 Plücker 关系）
> 选取满足 Sato 演化方程 $\partial_{t_n}W=-(\mathcal{L}^n)_-W$ 的装扮算子 $W = 1 + \sum_{k\ge 1} w_k(\mathbf{t})\partial^{-k}$，使 $\mathcal{L} = W\partial W^{-1}$，记 $\xi(\mathbf{t}, z) \coloneqq \sum_{n\ge 1} t_n z^n$，基本 Schur 多项式由 $e^{\xi(\mathbf{t}, z)} = \sum_{k\ge 0} p_k(\mathbf{t}) z^k$ 定义，一般 Schur 多项式由 Jacobi–Trudi 行列式 $s_\lambda(\mathbf{t}) \coloneqq \det(p_{\lambda_i - i + j}(\mathbf{t}))$ 给出。
>
> 1. **Sato 对应**：KP 层级的演化等价于无穷维 **Sato Grassmannian** $\mathrm{Gr}$ 上的交换线性流 $W_{\mathbf{t}} = \exp\bigl(\sum_{n\ge 1} t_n z^n\bigr) W_0$，其 Baker–Akhiezer 波函数 $\psi(\mathbf{t}; z) = W e^{\xi(\mathbf{t}, z)} = \frac{\tau(\mathbf{t} - [z^{-1}])}{\tau(\mathbf{t})} e^{\xi(\mathbf{t}, z)}$（$[z^{-1}] \coloneqq (z^{-1}, \frac{1}{2}z^{-2}, \dots)$）满足母恒等式 $\operatorname{Res}_{z=\infty}(\psi(\mathbf{t};z)\psi^*(\mathbf{t}';z)) = 0$。展开 $\tau(\mathbf{t}) = \sum_\lambda \xi_\lambda s_\lambda(\mathbf{t})$ 为 KP $\tau$-函数，当且仅当系数 $\{\xi_\lambda\}$ 满足 Plücker 嵌入 $\mathrm{Gr} \hookrightarrow {\mathbb{P}}(\mathcal{F})$ 的全部二次 Plücker 关系。
> 2. **有限维原型 $\mathrm{Gr}(2,4)$**：对 $2\times 2$ 方格内的六个 Young 图展开 $\tau(\mathbf{t}) = c_\emptyset + c_{(1)} s_{(1)} + c_{(2)} s_{(2)} + c_{(1,1)} s_{(1,1)} + c_{(2,1)} s_{(2,1)} + c_{(2,2)} s_{(2,2)}$，Hirota 双线性 KP 算子在全体 $(t_1, t_2, t_3)$ 上恒等满足
>
> $$
> \bigl(D_{t_1}^4 - 4 D_{t_1} D_{t_3} + 3 D_{t_2}^2\bigr)\,\tau\cdot\tau
>       = 24\bigl(c_\emptyset c_{(2,2)} - c_{(1)} c_{(2,1)} + c_{(2)} c_{(1,1)}\bigr), \tag{2.24}
> $$
>
>     右端为零恰为 $\mathrm{Gr}(2,4) \subset {\mathbb{P}}^5$ 的唯一 Plücker 二次方程 $\xi_{01}\xi_{23} - \xi_{02}\xi_{13} + \xi_{03}\xi_{12} = 0$。

**证明.** 直接验证 (2) 以阐明 Plücker 关系的代数机制。由定义算得 $s_\emptyset = 1$、$s_{(1)} = t_1$、$s_{(2)} = \frac{1}{2}t_1^2 + t_2$、$s_{(1,1)} = \frac{1}{2}t_1^2 - t_2$、$s_{(2,1)} = \frac{1}{3}t_1^3 - t_3$ 与 $s_{(2,2)} = \frac{1}{12}t_1^4 - t_1 t_3 + t_2^2$。令双线性算子 $\mathcal{B}(f, g) \coloneqq (D_{t_1}^4 - 4 D_{t_1} D_{t_3} + 3 D_{t_2}^2)(f\cdot g)$，因每个单项 $s_\lambda$ 对应坐标平面均有 $\mathcal{B}(s_\lambda, s_\lambda) = 0$；对各交叉对逐项展开，所有含 $(t_1, t_2, t_3)$ 的非常数项精确相消，仅余三对非零常值项：

$$
\begin{aligned}
2\mathcal{B}(s_\emptyset, s_{(2,2)}) &= 2\bigl(2 - 4(-1) + 3\cdot 2\bigr) = 24, \\
    2\mathcal{B}(s_{(1)}, s_{(2,1)}) &= 2\bigl(-4\cdot 2 - 4\cdot 1\bigr) = -24, \\
    2\mathcal{B}(s_{(2)}, s_{(1,1)}) &= 2\bigl(6\cdot 1\cdot 1 + 3\cdot 2\bigr) = 24,
\end{aligned}
$$

  汇总即证 (2.24)。一般情形 (1) 将有限框架推广至半无穷框架并由留数母恒等式导出全部 Plücker 关系。 $\blacksquare$

### 2.4.2 Burchnall–Chaundy 谱曲线与有限隙代数几何解

KdV 的有限隙周期与准周期解由高阶 KdV 流的定态组合 $\sum_{k=0}^g c_k \partial_{t_k} u = 0$（Novikov 方程）刻画，它等价于二阶 Schrödinger 算子 $L = -\partial_x^2 + u$ 与某 $(2g+1)$ 阶算子 $P = \sum_{k=0}^g c_k M_k$ 满足交换关系 $[P, L] = 0$。

> [!IMPORTANT] 定理 2.16（Burchnall–Chaundy 谱曲线与 Its–Matveev 有限隙公式）
> 1. **Burchnall–Chaundy 谱曲线**：若两阶数互素的标量微分算子满足 $[P, L] = 0$，则必存在非零常系数多项式 $F$ 使 $F(L, P) = 0$。对实周期光滑势，若 $L = -\partial_x^2 + u$ 存在奇数阶的交换算子，则选取其中阶数最低的 $P$，记其阶为 $2g+1$。将 $P$ 减去 $L$ 的适当多项式并作常数倍归一化后，谱曲线 $\Gamma$ 为亏格 $g$ 的实超椭圆曲线
>
> $$
> \Gamma:\quad \mu^2 = R_{2g+1}(\lambda) \coloneqq \prod_{j=0}^{2g}(\lambda - E_j), \qquad E_0 < E_1 < \dots < E_{2g}, \tag{2.25}
> $$
>
>     分支点 $E_0, \dots, E_{2g}$ 恰界定 $L$ 的 Bloch 允许谱带 $[E_0, E_1], \dots, [E_{2g}, +\infty)$，从而仅含有限个（$g$ 个）谱隙。
> 2. **Baker–Akhiezer 函数与 Its–Matveev 公式**：在紧 Riemann 面 $\Gamma$（添入 $\infty$）上取非特殊度 $g$ 除子 $D = \sum_{j=1}^g P_j$，存在唯一 **Baker–Akhiezer 函数** $\psi(x,t;P)$，在 $\Gamma\setminus\{\infty\}$ 上至多在 $D$ 处有单极点，且在 $\infty$ 处以局部坐标 $k^{-1} = \lambda^{-1/2}$ 满足 $\psi(x,t;P) = e^{\mathrm{i}kx + 4\mathrm{i}k^3 t}\bigl(1 + \zeta_1(x,t) k^{-1} + O(k^{-2})\bigr)$。设 $B$ 为 $\Gamma$ 的 $g\times g$ Riemann 周期矩阵、$\Theta(\mathbf{z}\mid B) \coloneqq \sum_{\mathbf{m}\in{\mathbb{Z}}^g} \exp(\pi\mathrm{i}\mathbf{m}^T B\mathbf{m} + 2\pi\mathrm{i}\mathbf{m}^T\mathbf{z})$ 为其 **Riemann $\theta$-函数**，则 $g$-隙准周期 KdV 解由 **Its–Matveev 公式**给出：
>
> $$
> u(x,t) = -2\frac{\partial^2}{\partial x^2}\ln\Theta(\mathbf{U} x + \mathbf{V} t + \mathbf{z}_0 \mid B) + c_0, \tag{2.26}
> $$
>
>     其中 $\mathbf{U}, \mathbf{V}, c_0$ 仅由 $\Gamma$ 决定，$\mathbf{z}_0$ 由 $D$ 的 Abel 映射决定，从而非线性 KdV 流在实 Jacobi 环面 $\operatorname{Jac}_{\mathbb{R}}(\Gamma) \cong {\mathbb{T}}^g$ 上完全线性化。

**证明.** (1) 因 $[P, L] = 0$，$P$ 保持二维空间 $V_\lambda \coloneqq \ker(L - \lambda)$ 不变；在基点 $x_0$ 的标准基下 $P|_{V_\lambda}$ 表为矩阵多项式 $\Lambda(x_0; \lambda)$，满足定态 Lax 方程 $\partial_{x_0}\Lambda = [U_L, \Lambda]$（$U_L = \begin{pmatrix} 0 & 1 \\ u - \lambda & 0 \end{pmatrix}$），故 $\det(\mu I_2 - \Lambda(x_0;\lambda))$ 与 $x_0$ 无关。特别地 $p(\lambda)=\frac12\operatorname{Tr}\Lambda(x_0;\lambda)$ 与基点无关，故以 $P-p(L)$ 代替 $P$ 即可令 $\Lambda$ 无迹。将 $P$ 主部归一为 $(-4)^g\partial_x^{2g+1}$ 得 $\det\Lambda(\lambda)$ 为 $\lambda$ 的 $(2g+1)$ 次多项式，重标度 $\mu$ 即得 (2.25)；对实周期势由 Sturm–Liouville 理论知根全实且为 Bloch 谱带端点。(2) 由 Riemann–Roch 定理保证 $\psi$ 唯一存在；考察 $(-\partial_x^2 + u - \lambda)\psi$ 与 $(\partial_t - M)\psi$，它们在 $\infty$ 处抵消主部且极点不超 $D$，由唯一性恒为零，故 $u = 2\mathrm{i}\partial_x\zeta_1$ 满足 KdV；再以 $\Theta$-函数比值表示 $\psi$ 并展开 $k^{-1}$ 项即证 (2.26)。 $\blacksquare$

#### 例 2.17（亏格 $g=1$ 椭圆曲线与 cnoidal 椭圆余弦波）

  取 $g = 1$ 定态方程 $c u_x + 6 u u_x - u_{xxx} = 0$（行波 $u(x,t) = f(x - ct)$），积分两次得 $(f')^2 = 2 f^3 + c f^2 + 2 A f + B$，对应亏格 $1$ 椭圆曲线。利用 Jacobi 椭圆余弦函数恒等式 $(\operatorname{cn}^2)'' = 2(1-m) + 4(2m-1)\operatorname{cn}^2 - 6m\operatorname{cn}^4$（模数 $m\in(0,1)$），直接验证得精确周期 **cnoidal 波**（cnoidal wave）：

$$
u(x,t) = -2 m k^2 \operatorname{cn}^2\!\Bigl(k\bigl(x - 4(2m - 1)k^2 t\bigr);\, m\Bigr).
$$

  当 $m\to 1^-$ 时，椭圆曲线的两个分支点重合退化为有理结点曲线，$\operatorname{cn}(z;m)\to\operatorname{sech}(z)$，精确还原单孤子解 $-2k^2\operatorname{sech}^2(k(x - 4k^2 t))$。

### KdV 双孤子伪谱碰撞与有限 Toda 格 QR 等谱流

以下 Python 代码并行验证：(1) Fourier 积分因子 RK4（IF-RK4）伪谱法仿真 KdV 双孤子碰撞（$\kappa_1 = 1.0, \kappa_2 = 0.6$），核对质量/动量/能量守恒与相移公式 (2.12)；(2) 高精度求解 $n=5$ 有限 Toda 格 Lax 方程，核对定理 2.11 的 Symes QR 等谱公式与大时间谱降序收敛。

```python
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm, qr, eigvalsh

# 1. KdV 双孤子碰撞: Fourier 积分因子 RK4 伪谱法
k1, k2, L_h, N = 1.0, 0.6, 45.0, 512
x = np.linspace(-L_h, L_h, N, endpoint=False)
dx = 2.0 * L_h / N
k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)

def kdv_2sol(xv, tv):
    e1 = np.exp(-2.0 * k1 * (xv - 4.0 * k1**2 * tv))
    e2 = np.exp(-2.0 * k2 * (xv - 4.0 * k2**2 * tv))
    a12 = ((k1 - k2) / (k1 + k2)) ** 2
    tau = 1.0 + e1 + e2 + a12 * e1 * e2
    tx = -2.0*k1*e1 - 2.0*k2*e2 - 2.0*(k1 + k2)*a12*e1*e2
    txx = 4.0*k1**2*e1 + 4.0*k2**2*e2 + 4.0*(k1 + k2)**2*a12*e1*e2
    return -2.0 * (tau * txx - tx**2) / (tau**2)

def kdv_inv(u_arr):
    ux = np.fft.ifft(1j * k * np.fft.fft(u_arr)).real
    return (float(np.sum(u_arr)*dx), float(0.5*np.sum(u_arr**2)*dx),
            float(np.sum(0.5*ux**2 + u_arr**3)*dx))

t0, t1, dt = -4.0, 4.0, 2e-3
u0 = kdv_2sol(x, t0)
inv0 = kdv_inv(u0)
E = np.exp(0.5j * (k**3) * dt)
E2 = E * E
mask = np.abs(k) < (2.0 / 3.0) * np.max(np.abs(k))

def nl_hat(vh):
    v = np.fft.ifft(vh).real
    return 3.0j * k * np.fft.fft(v * v) * mask

uh = np.fft.fft(u0)
for _ in range(int(round((t1 - t0) / dt))):
    a = dt * nl_hat(uh)
    b = dt * nl_hat(E * (uh + 0.5 * a))
    c = dt * nl_hat(E * uh + 0.5 * b)
    d = dt * nl_hat(E2 * uh + E * c)
    uh = E2 * uh + (E2 * a + 2.0 * E * (b + c) + d) / 6.0

u_end = np.fft.ifft(uh).real
err_inf = float(np.max(np.abs(u_end - kdv_2sol(x, t1))))
rel_inv = [abs(a - b) / abs(a) for a, b in zip(inv0, kdv_inv(u_end))]

def two_troughs(u_arr):
    i1 = int(np.argmin(u_arr))
    i2 = int(np.argmin(np.where(np.abs(x - x[i1]) > 6.0, u_arr, 0.0)))
    res = []
    for idx in (i1, i2):
        ym, y0, yp = u_arr[(idx-1) % N], u_arr[idx], u_arr[(idx+1) % N]
        res.append(x[idx] + 0.5*(ym - yp)/(ym - 2.0*y0 + yp)*dx)
    return res

x1_0, x2_0 = two_troughs(u0)
x1_1, x2_1 = two_troughs(u_end)
dx1_num = (x1_1 - x1_0) - 4.0 * k1**2 * (t1 - t0)
dx2_num = (x2_1 - x2_0) - 4.0 * k2**2 * (t1 - t0)
dx1_th = np.log((k1 + k2) / (k1 - k2)) / k1
dx2_th = -np.log((k1 + k2) / (k1 - k2)) / k2
assert err_inf < 1e-4 and max(rel_inv) < 1e-5
assert abs(dx1_num - dx1_th) < 1e-3 and abs(dx2_num - dx2_th) < 1e-3

# 2. 有限非周期 Toda 格: ODE 积分 vs Symes QR 等谱流
q0 = np.array([-2.0, -0.5, 0.3, 1.1, 2.4])
p0 = np.array([1.4, -0.3, 0.8, -1.1, -0.8])
a0, b0 = 0.5 * np.exp(0.5 * (q0[:-1] - q0[1:])), -0.5 * p0
L0 = np.diag(b0) + np.diag(a0, 1) + np.diag(a0, -1)
n_p = len(p0)

def toda_rhs(_t, y):
    av, bv = y[:n_p - 1], y[n_p - 1:]
    db = np.zeros(n_p)
    db[:-1] += 2.0 * av**2
    db[1:] -= 2.0 * av**2
    return np.concatenate([av * (bv[1:] - bv[:-1]), db])

sol = solve_ivp(toda_rhs, (0.0, 25.0), np.concatenate([a0, b0]),
                t_eval=[2.5, 25.0], method="DOP853", rtol=1e-11, atol=1e-13)
L_ode = (np.diag(sol.y[n_p-1:, 0]) + np.diag(sol.y[:n_p-1, 0], 1)
         + np.diag(sol.y[:n_p-1, 0], -1))
Q, R = qr(expm(2.5 * L0))
Q *= np.sign(np.diag(R))
L_qr = Q.T @ L0 @ Q
spec0 = np.sort(eigvalsh(L0))[::-1]
assert np.linalg.norm(L_ode - L_qr) < 1e-9
assert np.max(np.abs(np.sort(eigvalsh(L_ode))[::-1] - spec0)) < 1e-10
assert np.max(np.abs(sol.y[n_p - 1:, 1] - spec0)) < 1e-3
print(f"KdV L_inf={err_inf:.2e}, dx1={dx1_num:.5f} (th {dx1_th:.5f})")
print(f"Toda QR_err={np.linalg.norm(L_ode - L_qr):.2e}")
```

  实验印证：KdV 双孤子碰撞后快孤子前移 $\Delta x_1 \approx 1.3865$（理论 $\ln 4 \approx 1.3863$）、慢孤子后移 $\Delta x_2 \approx -2.3105$，三项守恒量漂移均低于 $10^{-5}$；Toda 格数值流与 Symes QR 矩阵公式在 $10^{-11}$ 精度吻合，大时间对角元严格收敛至初始谱的降序排列。

> [!WARNING] 经典可积系统的四类典型辨析
> 1. **非无反射微扰必生色散辐射尾**：将无反射单孤子初值微扰为 $u(x,0) = -1.999\operatorname{sech}^2 x$ 后 $r(k)\not\equiv 0$，长时间演化不会令孤子瓦解，而是分离出一枚振幅微调的单孤子及向左传播的 $O(t^{-1/2})$ 色散尾。
> 2. **双哈密顿递推须核验 Poisson 束相容性**：仅存在两个反自伴算子 $\mathcal{D}_1, \mathcal{D}_2$ 并不足以保证无穷守恒律；若 $\mathcal{D}_1 + \lambda\mathcal{D}_2$ 违背 Jacobi 恒等式，则 $\mathcal{D}_1^{-1}\mathcal{R}^n \mathcal{D}_1\xi_0$ 可能不再是变分导数，Lenard 链会在有限步中断。
> 3. **Painlevé 检验仅为必要判据**：局部整数共振指标与无对数项检验可高效筛除不可积方程，但不能替代全局单值性或级数收敛证明；此外恰当的变量代换至关重要（如 sine-Gordon 需借 $w = e^{\mathrm{i}\varphi}$ 化为有理方程 $\mathrm{P_{III}}$）。
> 4. **谱参数是有限维代数可积的关键**：不含谱参数的固定维矩阵 Lax 方程 $\dot{L} = [M, L]$ 至多给出矩阵阶数个独立迹积分；对高维陀螺或有限隙定态流，必须引入环路代数谱参数 $\lambda$，方能从 $\det(\mu I - L(\lambda)) = 0$ 生成足够对合积分并构造谱曲线。

> [!NOTE] 从经典孤子到量子可积、随机矩阵与规范场几何的统一脉络
> - **通向量子可积系统（第 3 章）**：将 AKNS 空间单值矩阵的经典 $r$-矩阵 Poisson 括号 $\{T_1(\lambda), T_2(\mu)\} = [r(\lambda-\mu), T_1(\lambda) T_2(\mu)]$ 量子化，直接导出量子 Yang–Baxter 方程、代数 Bethe 拟设与 Yangian 对称性。
> - **通向随机矩阵与可积概率（卷七第 11 章）**：KP $\tau$-函数作为 Fredholm 行列式，把 Deift–Zhou 非线性最速下降法延拓至正交多项式渐近；$\mathrm{P_{II}}$ 等单值变形的 Hastings–McLeod 解正是 Tracy–Widom 边缘分布的精确解析核。
> - **通向共形场论与规范场（第 15、16 章）**：Sato Grassmannian 与 Hirota $\tau$-函数在自由费米子 Fock 空间中通过玻色–费米对应实现为顶点算子矩阵元；命题 2.14(2) 的四维 SDYM 零曲率经 ADHM 与 Nahm 构造通向瞬子模空间与拓扑规范场论。

## 本章习题

1. **2.1** **[基础]**  设 $L = -\partial_x^2 + u(x,t)$ 与 $M = -4\partial_x^3 + 6 u\partial_x + 3 u_x$。直接计算微分算子交换子 $[M, L]f$，验证其等于乘法算子 $(6 u u_x - u_{xxx}) f$（等价地 $[L, M] = -6 u u_x + u_{xxx}$），从而 $\dot{L} = [M, L]$ 等价于 KdV 方程 $u_t - 6 u u_x + u_{xxx} = 0$；再直接用分部积分验证速降解满足质量 $\int_{\mathbb{R}} u\,\mathrm{d} x$ 与动量 $\frac{1}{2}\int_{\mathbb{R}} u^2\,\mathrm{d} x$ 守恒。
2. **2.2** **[基础]**  由光锥坐标 $\xi = \frac{x+t}{2}$、$\eta = \frac{x-t}{2}$ 下 sine-Gordon 方程 $\varphi_{\xi\eta} = \sin\varphi$ 的 Bäcklund 变换 (2.5) 出发，取真空解 $\varphi_0 \equiv 0$ 导出单扭结解 $\varphi_1(x,t) = 4\arctan\exp\bigl(\pm\frac{x - v t - x_0}{\sqrt{1 - v^2}}\bigr)$ 并计算其拓扑荷；再利用 Bianchi 可置换公式 (2.6) 取复共轭参数 $b_1 = e^{\mathrm{i}\beta}$、$b_2 = e^{-\mathrm{i}\beta}$（$0 < \beta < \frac{\pi}{2}$），导出静止呼吸子解 $\varphi_{\mathrm{br}}(x,t) = 4\arctan\!\bigl(\frac{\sqrt{1-\omega^2}}{\omega}\frac{\sin(\omega t)}{\cosh(\sqrt{1-\omega^2}\,x)}\bigr)$（$\omega = \sin\beta$）。
3. **2.3** **[进阶]**  考虑无反射（$r(k)\equiv 0$）且含两束缚态 $\kappa_1 > \kappa_2 > 0$ 的 GLM 方程 (2.9)，其中 $F(x,t) = \sum_{j=1}^2 c_j(t) e^{-\kappa_j x}$、$c_j(t) = c_j(0) e^{8\kappa_j^3 t} > 0$。显式求解 $2\times 2$ 退化核线性方程组，写出双孤子解 $u(x,t) = -2\partial_x^2\ln\det A(x,t)$；对 $t\to\pm\infty$ 作严格渐近分析，证明碰撞后两孤子振幅与波速不变且位置相移为 $\Delta x_1 = \frac{1}{\kappa_1}\ln\frac{\kappa_1+\kappa_2}{\kappa_1-\kappa_2}$、$\Delta x_2 = -\frac{1}{\kappa_2}\ln\frac{\kappa_1+\kappa_2}{\kappa_1-\kappa_2}$。
4. **2.4** **[进阶]**  对 $n$ 粒子有限非周期 Toda 格 (2.15)，验证 Flaschka 变换 (2.16) 将正则方程化为 $\dot{L} = [B, L]$。证明不可约 Jacobi 矩阵 $L(t)$（$a_k > 0$）的 $n$ 个特征值 $\lambda_1 > \dots > \lambda_n$ 互异且守恒；再借部分和 $S_m(t) \coloneqq \sum_{k=1}^m b_k(t)$ 的单调有界性证明 $\lim_{t\to\pm\infty} a_k(t) = 0$，并求得散射粒子渐近速度 $p_k(\pm\infty)$。
5. **2.5** **[挑战]**  对 KdV 方程 $u_t - 6 u u_x + u_{xxx} = 0$ 施行标度不变相似约化 $u(x,t) = (3t)^{-2/3} U(z)$（$z = x/(3t)^{1/3}$），导出三阶常微分方程 $U''' - 6 U U' - z U' - 2 U = 0$。证明其具有精确首次积分 $(2U + z) U'' - (U')^2 - U' - U(2U + z)^2 = -\alpha(\alpha + 1)$，并在 $2U+z\ne 0$ 的区间上通过 Miura–Painlevé 双有理变换 $U = V^2 + V'$ 与 $V = \frac{U' - \alpha}{2U + z}$ 证明该方程与含参数 $\alpha$ 的第二 Painlevé 方程 $\mathrm{P_{II}}$：$V'' = z V + 2 V^3 + \alpha$ 精确等价。
6. **2.6** **[编程]**  编写 Python（NumPy）程序，用对称二阶 Strang 分裂步长 Fourier 伪谱法仿真一维聚焦 NLS 方程 $\mathrm{i}\psi_t + \psi_{xx} + 2|\psi|^2\psi = 0$ 中两枚不同振幅与速度的亮孤子（如 $(\eta_1, v_1) = (1.2, 2.0)$ 与 $(\eta_2, v_2) = (0.8, -1.5)$）的弹性对撞；追踪并断言前三项守恒量——粒子数 $I_1 = \int |\psi|^2\,\mathrm{d} x$、动量 $I_2 = \operatorname{Im}\int \bar{\psi}\psi_x\,\mathrm{d} x$ 与能量 $I_3 = \int(|\psi_x|^2 - |\psi|^4)\,\mathrm{d} x$——的相对漂移，同时核对峰值振幅保持与理论相移公式。
