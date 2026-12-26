# 第 17 章 非线性 PDE：双曲守恒律、粘性解与色散方程

> [!TIP] 非线性 PDE 的三类基本现象与广义解框架
> 第 16 章中的线性偏微分方程遵循叠加原理：初值的光滑性决定解的光滑性（热方程瞬时平滑，波动方程保持奇性阶数沿固定特征锥传播）。在**非线性 PDE** 中，波速或扩散率本身依赖未知函数 $u$，叠加原理不再成立，并引出三类典型的广义解框架：
>
> - **双曲守恒律（激波与熵解）**：光滑初值因特征线相交在有限时间内发生梯度爆破，形成间断**激波**；分布弱解不再唯一，需借助热力学启发的**熵不等式**选出唯一物理熵解。
> - **Hamilton–Jacobi 方程（折角与粘性解）**：经典解在焦散处产生梯度跳跃（$u$ 连续但出现尖角），方程无法写成散度形式，分布积分不再适用；借光滑测试函数在极值点处传递微分的 **Crandall–Lions 粘性解**可恢复比较原理与唯一性。
> - **色散方程与流体（振荡抵消与标度临界）**：线性色散算子（如 $e^{it\Delta}$）不提供逐点平滑，但不同频率以不同群速度散开，在混合时空范数（**Strichartz 估计**）下产生平均正则性以对抗非线性聚焦；而在三维不可压 **Navier–Stokes 方程**中，能量估计与临界标度之间存在半阶导数差距，这正是三维全局正则性公开问题的核心困难。

## 17.1 非线性双曲守恒律、激波与 Kruzhkov 熵解

### 17.1.1 特征线相交与有限时间梯度爆破

考察一维标量非线性双曲守恒律的 Cauchy 问题（$f \in C^2(\mathbb{R})$ 称为**通量函数**（flux），$u_0 \in C^1_b(\mathbb{R})$）：

$$
\partial_t u + \partial_x \bigl(f(u)\bigr) = 0 \quad (x \in \mathbb{R},\; t > 0), \qquad u(x, 0) = u_0(x). \tag{17.1}
$$

其最典范的模型是**无粘 Burgers 方程**（$f(u) = \frac{1}{2}u^2$），即 $u_t + u u_x = 0$。若 $u$ 是光滑古典解，沿特征曲线 $X'(t) = f'\bigl(u(X(t), t)\bigr)$（$X(0) = x_0$）求导得

$$
\frac{\mathrm{d}}{\mathrm{d} t} u\bigl(X(t), t\bigr) = u_t + f'(u)\, u_x = 0.
$$

于是解 $u$ 沿每条特征线保持常数 $u_0(x_0)$，进而特征斜率亦恒为常数，特征线是直线族

$$
X(t; x_0) = x_0 + f'\bigl(u_0(x_0)\bigr)\, t, \qquad u\bigl(X(t; x_0), t\bigr) = u_0(x_0). \tag{17.2}
$$

只要映射 $x_0 \mapsto X(t; x_0)$ 是微分同胚，即可隐式求得唯一 $C^1$ 解 $u(x, t) = u_0\bigl(x - f'(u(x,t)) t\bigr)$。然而一旦波速较大的后方状态追上波速较小的前方状态，特征线必然相交，单值古典解不复存在。

> [!IMPORTANT] 定理 17.1（特征线相交与有限时间梯度爆破）
> 设 $f \in C^2(\mathbb{R})$，$u_0 \in C^1_b(\mathbb{R})$，记特征速度斜率为 $a(x_0) \coloneqq \frac{\mathrm{d}}{\mathrm{d} x_0} f'\bigl(u_0(x_0)\bigr) = f''\bigl(u_0(x_0)\bigr) u_0'(x_0)$。令 $m \coloneqq \inf_{x_0 \in \mathbb{R}} a(x_0)$。
>
> 1. 若 $m \ge 0$，则 Cauchy 问题 (17.1) 存在唯一的全局 $C^1$ 古典解 $u \in C^1(\mathbb{R} \times [0, \infty))$。
> 2. 若 $m < 0$，则最大光滑存在时间为精确的有限爆破时刻
>
> $$
> T^* \coloneqq -\frac{1}{m} = -\frac{1}{\inf_{x_0 \in \mathbb{R}} \bigl(f''(u_0(x_0))\, u_0'(x_0)\bigr)} < \infty,
> $$
>
>     在 $[0, T^*)$ 上存在唯一 $C^1$ 解，且 $\lim_{t \to (T^*)^-} \|u_x(\cdot, t)\|_{L^\infty(\mathbb{R})} = +\infty$。特别地，对无粘 Burgers 方程（$f'' \equiv 1$），只要 $u_0$ 非单调不减，解便在 $T^* = -1 / \inf u_0'$ 处发生梯度爆破，随后形成**激波**（shock）。

**证明.** 对特征映射 $X(t; x_0) = x_0 + f'(u_0(x_0)) t$ 关于 $x_0$ 求偏导得 Jacobian 因子
  
$$
J(t; x_0) \coloneqq \frac{\partial X}{\partial x_0}(t; x_0) = 1 + t\, f''\bigl(u_0(x_0)\bigr)\, u_0'(x_0) = 1 + t\, a(x_0).
$$

  当 $0 \le t < T^*$（若 $m \ge 0$ 则取 $T^* = +\infty$）时，存在常数 $c_t = 1 + t\min(m, 0) > 0$ 使得 $J(t; x_0) \ge c_t > 0$ 对一切 $x_0 \in \mathbb{R}$ 一致成立。由一维严格单调性与 $X(t; x_0) \to \pm\infty$（$x_0 \to \pm\infty$），$x_0 \mapsto X(t; x_0)$ 是 $\mathbb{R} \to \mathbb{R}$ 的全局 $C^1$ 微分同胚（见第 3 章反函数定理）。由此通过 (17.2) 唯一定义 $u \in C^1(\mathbb{R} \times [0, T^*))$，且对恒等式 $u(X(t; x_0), t) = u_0(x_0)$ 关于 $x_0$ 求导立得
  
$$
u_x\bigl(X(t; x_0), t\bigr) = \frac{u_0'(x_0)}{1 + t\, f''\bigl(u_0(x_0)\bigr)\, u_0'(x_0)}.
$$

  当 $m < 0$ 时，任取点列 $x_k$ 使 $a(x_k) \to m < 0$；对固定 $t \in (0, T^*)$ 有 $1 + t a(x_k) \to 1 - t / T^*$，且 $f''(u_0(x_k))$ 有界（因 $u_0$ 有界且 $f \in C^2$），故 $|u_0'(x_k)|$ 有正下界，从而当 $t \to (T^*)^-$ 时 $\sup_{x} |u_x(x, t)| \ge \sup_k |u_0'(x_k)| / (1 + t a(x_k)) \to +\infty$，而对每个 $t>T^*$，$J(t;\cdot)$ 在某点为负，故趋向两端无穷的特征映射不再单射，古典解无法延拓至该时刻。 $\blacksquare$

### 17.1.2 分布弱解、Rankine–Hugoniot 条件与弱解非唯一性

为把解延续到激波形成之后，利用散度结构将微分通过分部积分转移到光滑测试函数上（衔接第 9 章分布理论）。

> [!NOTE] 定义 17.2（双曲守恒律的分布弱解）
> 设 $u_0 \in L^\infty(\mathbb{R})$。称 $u \in L^\infty(\mathbb{R} \times (0, T))$ 为 (17.1) 的**分布弱解**，若对一切紧支光滑测试函数 $\varphi \in C_c^\infty(\mathbb{R} \times [0, T))$ 均有
>
> $$
> \iint_{\mathbb{R} \times (0, T)} \bigl(u\,\varphi_t + f(u)\,\varphi_x\bigr)\,\mathrm{d} x\,\mathrm{d} t
>     + \int_\mathbb{R} u_0(x)\,\varphi(x, 0)\,\mathrm{d} x = 0. \tag{17.3}
> $$

间断弱解的激波传播速度并非任意，而由守恒律决定于如下代数关系。

> [!IMPORTANT] 定理 17.3（Rankine–Hugoniot 跳跃条件）
> 设 $\gamma \in C^1([0, T))$ 将时空区域 $\Omega = \mathbb{R} \times (0, T)$ 分割为左右两半 $\Omega_L = \{x < \gamma(t)\}$ 与 $\Omega_R = \{x > \gamma(t)\}$。假设 $u \in L^\infty(\Omega)$ 在 $\overline{\Omega}_L$ 与 $\overline{\Omega}_R$ 上分别 $C^1$，沿曲线 $x = \gamma(t)$ 两侧极限为 $u_L(t) \coloneqq u(\gamma(t)^-, t)$ 与 $u_R(t) \coloneqq u(\gamma(t)^+, t)$。则 $u$ 在 $\Omega$ 内为 (17.1) 的分布弱解（对一切 $\varphi \in C_c^\infty(\Omega)$），当且仅当 $u$ 在 $\Omega_L, \Omega_R$ 内满足古典方程，且沿间断线满足 **Rankine–Hugoniot 跳跃条件**（记 $[g] \coloneqq g_R - g_L$）：
>
> $$
> s(t)\,[u] = [f(u)], \qquad \text{当 } u_R(t) \neq u_L(t) \text{ 时即} \quad s(t) \coloneqq \gamma'(t) = \frac{f(u_R(t)) - f(u_L(t))}{u_R(t) - u_L(t)}. \tag{17.4}
> $$
>
>   若同时满足初始条件 $u(\cdot, 0) = u_0$（a.e.），则 $u$ 为 Cauchy 问题 (17.1) 的分布弱解。

**证明.** 任取支集与初始线 $t=0$ 不交的 $\varphi \in C_c^\infty(\Omega)$。在光滑区域 $\Omega_L$ 与 $\Omega_R$ 上对时空向量场 $V = (f(u)\varphi,\, u\varphi)$ 分别应用二维散度定理。$\Omega_L$ 在边界 $\Gamma = \{(\gamma(t), t)\}$ 上的单位外法向量为 $\nu_L = (1, -s(t))/\sqrt{1 + s(t)^2}$，弧长微元 $\mathrm{d}\sigma = \sqrt{1 + s(t)^2}\,\mathrm{d} t$，而 $\Omega_R$ 的单位外法向量恰为 $\nu_R = -\nu_L$。于是
  
$$
\begin{aligned}
\iint_{\Omega_L} (u\varphi_t + f(u)\varphi_x)\,\mathrm{d} x\,\mathrm{d} t
    &= -\iint_{\Omega_L} (u_t + f(u)_x)\varphi\,\mathrm{d} x\,\mathrm{d} t \\
    &\quad + \int_0^T \bigl(f(u_L) - s(t) u_L\bigr)\varphi(\gamma(t), t)\,\mathrm{d} t,
\end{aligned}
$$

  在 $\Omega_R$ 上同理得到带负号的边界项 $-\int_0^T (f(u_R) - s(t) u_R)\varphi(\gamma(t), t)\,\mathrm{d} t$。两式相加后，先取支集完全落于 $\Omega_L$ 或 $\Omega_R$ 的 $\varphi$，由变分基本引理知 $u_t + f(u)_x = 0$ 在两侧逐点成立；此时体积分消去， (17.3) 化为
  
$$
\int_0^T \Bigl(s(t)\bigl(u_R(t) - u_L(t)\bigr) - \bigl(f(u_R(t)) - f(u_L(t))\bigr)\Bigr)\varphi(\gamma(t), t)\,\mathrm{d} t = 0.
$$

  因 $\varphi(\gamma(t), t)$ 可取任意 $C_c^\infty(0, T)$ 函数，被积括号恒为零，即得 (17.4)。 $\blacksquare$

> [!WARNING] 分布弱解非唯一性：膨胀激波与稀疏波
> 考察无粘 Burgers 方程 $u_t + (\frac{1}{2}u^2)_x = 0$ 的**上升阶跃 Riemann 初值**：$u_0(x) = 0$（$x < 0$），$u_0(x) = 1$（$x > 0$）。左侧特征线斜率为 $0$，右侧特征线斜率为 $1$，中间扇形区 $0 < x < t$ 没有任何初值特征线抵达，导致至少存在两类不同的分布弱解：
>
> 1. **非物理膨胀激波**：$u_1(x, t) = 0$（$x < t/2$），$u_1(x, t) = 1$（$x > t/2$）。激波速度 $s = \frac{1}{2} = \frac{1/2 - 0}{1 - 0}$ 满足 Rankine–Hugoniot 条件 (17.4)，但特征线从间断线两侧*向外射出*，违背因果决定性。
> 2. **物理中心稀疏波**（rarefaction wave）：连续分段光滑解
>
> $$
> u_2(x, t) =
>       \begin{cases}
>         0, & x \le 0, \\
>         x / t, & 0 < x < t, \\
>         1, & x \ge t,
>       \end{cases}
> $$
>
>     在 $0 < x < t$ 内满足 $(x/t)_t + (x/t)(x/t)_x = -x/t^2 + x/t^2 = 0$，且无间断，自动为弱解。
>
>   此外还可构造无穷多个“混合间断–稀疏”弱解。因此，仅凭分布弱解条件不足以保证唯一性。

### 17.1.3 Lax 特征熵条件与 Kruzhkov $L^1$ 熵解唯一性

为剔除膨胀激波等非物理解，可考虑粘性消失正则化 $\varepsilon u^\varepsilon_{xx}$（$\varepsilon \to 0^+$）。在物理极限中，信息只在激波处耗散（特征线汇入激波），而不会从间断处向外产生。

> [!NOTE] 定义 17.4（Lax 熵条件、熵–熵流对与 Kruzhkov 熵解）
> 1. **Lax 特征熵条件**（针对严格凸通量 $f'' > 0$）：间断曲线 $x = \gamma(t)$ 称为容许激波，若特征速度满足
>
> $$
> f'(u_L) > s = \frac{f(u_R) - f(u_L)}{u_R - u_L} > f'(u_R) \quad (\text{等价于 } u_L > u_R).
> $$
> 2. **熵–熵流对**（entropy–entropy flux pair）：一对函数 $(\eta, q) \in C^2(\mathbb{R})^2$ 满足 $\eta$ 凸（$\eta'' \ge 0$）且 $q'(u) = \eta'(u) f'(u)$。对粘性正则方程 $u^\varepsilon_t + f(u^\varepsilon)_x = \varepsilon u^\varepsilon_{xx}$ 乘以 $\eta'(u^\varepsilon)$ 得
>
> $$
> \partial_t \eta(u^\varepsilon) + \partial_x q(u^\varepsilon) = \varepsilon\,\partial_{xx}\eta(u^\varepsilon) - \varepsilon\,\eta''(u^\varepsilon)(u^\varepsilon_x)^2 \le \varepsilon\,\partial_{xx}\eta(u^\varepsilon).
> $$
>
>     若 $u^\varepsilon$ 一致有界并在 $L^1_\mathrm{loc}$ 中收敛于 $u$，令 $\varepsilon\to0^+$ 即得分布意义下的**熵不等式** $\partial_t \eta(u) + \partial_x q(u) \le 0$。
> 3. **Kruzhkov 熵解**：取一族折线凸熵 $\eta_k(u) = |u - k|$ 及其对应熵流 $q_k(u) = \operatorname{sgn}(u - k)\bigl(f(u) - f(k)\bigr)$（$k \in \mathbb{R}$）。称 $u \in L^\infty(\mathbb{R} \times (0, T)) \cap C\bigl([0, T); L^1_\mathrm{loc}(\mathbb{R})\bigr)$ 为 (17.1) 的 **Kruzhkov 熵解**，若 $u(\cdot, 0) = u_0$ 且对一切 $k \in \mathbb{R}$ 与非负测试函数 $0 \le \varphi \in C_c^\infty(\mathbb{R} \times (0, T))$ 均有
>
> $$
> \iint_{\mathbb{R} \times (0, T)} \Bigl(|u - k|\,\varphi_t + \operatorname{sgn}(u - k)\bigl(f(u) - f(k)\bigr)\,\varphi_x\Bigr)\,\mathrm{d} x\,\mathrm{d} t \ge 0. \tag{17.5}
> $$

注：在 (17.5) 中分别取 $k > \|u\|_\infty$ 与 $k < -\|u\|_\infty$，并结合 $u(\cdot, 0) = u_0$ 与 $C([0, T); L^1_\mathrm{loc})$ 连续性，可推知 $u$ 自动满足分布弱解等式 (17.3)。进一步地，这族带参数 $k$ 的绝对值熵足以通过“双变量加倍技巧”直接证明 $L^1$ 收缩性与全局唯一性。

> [!IMPORTANT] 定理 17.5（Kruzhkov $L^1$ 收缩与唯一性定理）
> 设 $f \in C^1(\mathbb{R})$ 局部 Lipschitz，$u, v \in L^\infty(\mathbb{R} \times (0, T)) \cap C\bigl([0, T); L^1_\mathrm{loc}(\mathbb{R})\bigr)$ 是 (17.1) 对应初值 $u_0, v_0$ 的两个 Kruzhkov 熵解，记最大波速 $M \coloneqq \sup_{|w| \le \max(\|u\|_\infty, \|v\|_\infty)} |f'(w)|$。则：
>
> 1. **Kato 分布不等式**：对任意非负 $\varphi \in C_c^\infty(\mathbb{R} \times (0, T))$，
>
> $$
> \iint_{\mathbb{R}\times(0,T)} \Bigl(|u - v|\,\varphi_t + \operatorname{sgn}(u - v)\bigl(f(u) - f(v)\bigr)\,\varphi_x\Bigr)\,\mathrm{d} x\,\mathrm{d} t \ge 0. \tag{17.6}
> $$
> 2. **局部依赖域与 $L^1$ 压缩半群性**：对任意 $R > 0$ 与 $t \in [0, T)$ 有
>
> $$
> \int_{-R}^{R} |u(x, t) - v(x, t)|\,\mathrm{d} x \le \int_{-R - M t}^{R + M t} |u_0(x) - v_0(x)|\,\mathrm{d} x.
> $$
>
>     特别地，若 $u_0 - v_0 \in L^1(\mathbb{R})$，则 $\|u(\cdot, t) - v(\cdot, t)\|_{L^1(\mathbb{R})} \le \|u_0 - v_0\|_{L^1(\mathbb{R})}$；若 $u_0 = v_0$，则 $u \equiv v$，且比较原理 $u_0 \le v_0 \implies u \le v$ 成立。

**证明.** **第一步（双变量加倍导出 Kato 不等式）**：取非负偶磨光核 $\rho_\delta(z) = \delta^{-1}\rho(z/\delta)$（$\operatorname{supp}\rho \subset [-1, 1]$，$\int \rho = 1$）。对给定 $0 \le \varphi \in C_c^\infty(\mathbb{R} \times (0, T))$，构造四变量测试函数
  
$$
\psi_\delta(x, t, y, s) \coloneqq \varphi\!\left(\frac{x+y}{2},\, \frac{t+s}{2}\right)\rho_\delta\!\left(\frac{x-y}{2}\right)\rho_\delta\!\left(\frac{t-s}{2}\right) \ge 0.
$$

  在 $u(x,t)$ 的 Kruzhkov 不等式 (17.5) 中固定 $(y, s)$ 并令常数 $k = v(y, s)$，以 $(x,t) \mapsto \psi_\delta$ 为测试函数再对 $(y,s)$ 积分；对称地，在 $v(y,s)$ 的不等式中令 $k = u(x,t)$ 再对 $(x,t)$ 积分。注意到 $\operatorname{sgn}(u-v)(f(u)-f(v))$ 关于 $(u, v)$ 对称，且
  
$$
(\partial_t + \partial_s)\psi_\delta = \varphi_t\!\left(\tfrac{x+y}{2}, \tfrac{t+s}{2}\right)\rho_\delta\rho_\delta, \quad
    (\partial_x + \partial_y)\psi_\delta = \varphi_x\!\left(\tfrac{x+y}{2}, \tfrac{t+s}{2}\right)\rho_\delta\rho_\delta,
$$

  两重积分相加时 $\rho_\delta'$ 的奇异项相互抵消。于是
  
$$
\iiiint \Bigl(|u(x,t) - v(y,s)|\,\varphi_t + q(u(x,t), v(y,s))\,\varphi_x\Bigr)\rho_\delta\!\left(\tfrac{x-y}{2}\right)\rho_\delta\!\left(\tfrac{t-s}{2}\right) \ge 0.
$$

  换成两组变量的半和与半差，约去 Jacobian 因子 $4$，再由 $L^1_\mathrm{loc}$ 平移连续性令 $\delta\to0^+$，即得 (17.6)。

  **第二步（特征锥截断导出 $L^1$ 收缩）**：固定 $R > 0$ 与 $0 < t_1 < t_2 < T$，令梯形截断函数的光滑逼近 $\varphi_{\varepsilon, \eta}(x, t) = \chi_\varepsilon(t)\,\theta_\eta\bigl(R + M(t_2 - t) - |x|\bigr)$，其中 $\chi_\varepsilon \approx \mathbf{1}_{[t_1, t_2]}$，$\theta_\eta(r) \approx \mathbf{1}_{r \ge 0}$ 且 $\theta_\eta' \ge 0$。因 $|\operatorname{sgn}(u-v)(f(u)-f(v))| \le M |u - v|$，在梯形斜边处有
  
$$
|u - v|\,\partial_t \theta_\eta + q(u, v)\,\partial_x \theta_\eta = \theta_\eta'\bigl(-M |u-v| - \operatorname{sgn}(x)\, q(u, v)\bigr) \le 0.
$$

  将此代入 (17.6)，先令 $\eta \to 0^+$ 再令 $\varepsilon \to 0^+$，由 $u, v \in C([0,T); L^1_\mathrm{loc})$ 得
  
$$
\int_{|x|\le R} |u(x, t_2) - v(x, t_2)|\,\mathrm{d} x \le \int_{|x|\le R + M(t_2 - t_1)} |u(x, t_1) - v(x, t_1)|\,\mathrm{d} x.
$$

  最后令 $t_1 \to 0^+$ 即证 (2)；令 $R \to \infty$ 即得全局 $L^1$ 压缩与唯一性。将 Kato 不等式与两弱方程之差相加再除以 $2$，同理可得 $(u-v)^+$ 的局部估计，故比较原理成立。 $\blacksquare$

> **注 17.6（直供卷十第 8 章有限体积法（FVM））**：Kruzhkov 定理表明双曲守恒律的解算子是 $L^1$ 中的非线性压缩半群，这直接奠定了计算流体力学中**守恒型单调有限体积格式**（如 Godunov 与 Lax–Friedrichs 格式）的收敛性基石：在满足相应 CFL 条件的固定步长比下，单调相容的离散通量使数值解满足离散熵不等式与 TVD（总变差不增）性质，在网格加密时强收敛于唯一 Kruzhkov 熵解。

## 17.2 Hamilton–Jacobi 方程与 Crandall–Lions 粘性解

考察一阶非线性 **Hamilton–Jacobi（HJ）方程**的初值问题（$H \in C(\mathbb{R}^n \times \mathbb{R}^n)$ 称为**哈密顿量**）：

$$
u_t + H(x, Du) = 0 \quad (x \in \mathbb{R}^n,\; t > 0), \qquad u(x, 0) = g(x). \tag{17.7}
$$

一维情形中，若 $u$ 满足 $u_t + H(u_x) = 0$，令 $v = u_x$ 形式求导便得守恒律 $v_t + H(v)_x = 0$。这表明 $Du$ 可在有限时间内出现激波跳跃——等价于 $u$ 自身在焦散（caustics）处形成不可微的尖角。由于 $H(x, Du)$ 一般无法写成散度形式，且几乎处处满足方程的 Lipschitz 解不唯一（例如程函方程 $|u'| = 1$ 在 $(-1,1)$ 上满足 $u(\pm 1)=0$ 的几乎处处解既包含帐篷 $1-|x|$，也包含倒尖角 $|x|-1$ 与任意锯齿折线），需要一种不依赖分部积分的广义解定义。

### 17.2.1 粘性子解、超解与粘性消失法的稳定性

核心思路来自古典极值原理：若光滑函数 $u$ 与 $\varphi$ 在 $(x_0, t_0)$ 处使 $u - \varphi$ 取局部极大值，则在该点必有 $Du(x_0,t_0) = D\varphi(x_0,t_0)$、$u_t = \varphi_t$ 且 $D^2 u \le D^2 \varphi$。Crandall 与 Lions 据此将微分运算转移到光滑测试函数 $\varphi$ 上。

> [!NOTE] 定义 17.7（Crandall–Lions 粘性解）
> 设 $U = \mathbb{R}^n \times (0, T)$，$H \in C(\mathbb{R}^n \times \mathbb{R}^n)$。
>
> 1. 上半连续函数 $u \in \mathrm{USC}(U)$ 称为 (17.7) 的**粘性子解**（viscosity subsolution），若对任意 $\varphi \in C^1(U)$ 及 $u - \varphi$ 的任意局部极大值点 $(x_0, t_0) \in U$，均有
>
> $$
> \varphi_t(x_0, t_0) + H\bigl(x_0, D\varphi(x_0, t_0)\bigr) \le 0.
> $$
> 2. 下半连续函数 $u \in \mathrm{LSC}(U)$ 称为 (17.7) 的**粘性超解**（viscosity supersolution），若对任意 $\varphi \in C^1(U)$ 及 $u - \varphi$ 的任意局部极小值点 $(x_0, t_0) \in U$，均有
>
> $$
> \varphi_t(x_0, t_0) + H\bigl(x_0, D\varphi(x_0, t_0)\bigr) \ge 0.
> $$
> 3. 连续函数 $u \in C(U)$ 称为**粘性解**，若它同时为粘性子解与粘性超解。

注：该定义只需令测试函数 $\varphi \in C^2(U)$ 且考察严格局部极值点即与原定义完全等价；而且它无缝推广到任意二阶退化椭圆方程 $F(x, u, Du, D^2 u) = 0$（只要 $F$ 关于 Hessian 矩阵满足退化椭圆单调性 $X \le Y \implies F(x, r, p, X) \ge F(x, r, p, Y)$，便可直接用 $D^2\varphi$ 取代 $D^2 u$）。下方定理揭示了“粘性解”一词的真正由来。

> [!IMPORTANT] 定理 17.8（粘性消失法的稳定性）
> 设对每个 $\varepsilon > 0$，光滑函数 $u^\varepsilon \in C^{2,1}(U)$ 满足粘性正则抛物方程
>
> $$
> u^\varepsilon_t + H(x, Du^\varepsilon) = \varepsilon\,\Delta u^\varepsilon \qquad \text{于 } U = \mathbb{R}^n \times (0, T).
> $$
>
>   若当 $\varepsilon \to 0^+$ 时 $u^\varepsilon \to u$ 在 $U$ 上局部一致收敛，则极限函数 $u \in C(U)$ 必是 (17.7) 的粘性解。

**证明.** 仅证 $u$ 为粘性子解（超解完全对称）。取 $\varphi \in C^2(U)$，设 $(x_0, t_0) \in U$ 是 $u - \varphi$ 的局部极大值点。为保证极限点的稳定性，作二次扰动
  
$$
\tilde{\varphi}(x, t) \coloneqq \varphi(x, t) + |x - x_0|^2 + (t - t_0)^2 \in C^2(U),
$$

  则 $(x_0, t_0)$ 是 $u - \tilde{\varphi}$ 在某紧闭球 $\overline{B}_r(x_0, t_0) \subset U$ 上的**唯一严格极大值点**，且在 $(x_0, t_0)$ 处仍有 $\tilde{\varphi}_t = \varphi_t$、$D\tilde{\varphi} = D\varphi$。
  令 $(x_\varepsilon, t_\varepsilon) \in \overline{B}_r(x_0, t_0)$ 为连续函数 $u^\varepsilon - \tilde{\varphi}$ 在紧球上的最大值点。断言 $(x_\varepsilon, t_\varepsilon) \to (x_0, t_0)$：否则可取子列收敛到某 $(x_*, t_*) \neq (x_0, t_0)$，由一致收敛与极值性得
  
$$
(u - \tilde{\varphi})(x_*, t_*) = \lim_{k\to\infty}(u^{\varepsilon_k} - \tilde{\varphi})(x_{\varepsilon_k}, t_{\varepsilon_k}) \ge \lim_{k\to\infty}(u^{\varepsilon_k} - \tilde{\varphi})(x_0, t_0) = (u - \tilde{\varphi})(x_0, t_0),
$$

  与严格最大值点矛盾。故对充分小的 $\varepsilon > 0$，$(x_\varepsilon, t_\varepsilon)$ 落于开球内部 $B_r(x_0, t_0)$，构成内点局部极大值。由多元微积分一阶与二阶必要条件，在 $(x_\varepsilon, t_\varepsilon)$ 处必有
  
$$
u^\varepsilon_t = \tilde{\varphi}_t, \qquad Du^\varepsilon = D\tilde{\varphi}, \qquad D^2 u^\varepsilon \le D^2 \tilde{\varphi} \implies \Delta u^\varepsilon \le \Delta \tilde{\varphi}.
$$

  代入正则抛物方程（此处关键用到 $\varepsilon > 0$）：
  
$$
\tilde{\varphi}_t(x_\varepsilon, t_\varepsilon) + H\bigl(x_\varepsilon, D\tilde{\varphi}(x_\varepsilon, t_\varepsilon)\bigr) = \varepsilon\,\Delta u^\varepsilon(x_\varepsilon, t_\varepsilon) \le \varepsilon\,\Delta \tilde{\varphi}(x_\varepsilon, t_\varepsilon).
$$

  令 $\varepsilon \to 0^+$，由 $(x_\varepsilon, t_\varepsilon) \to (x_0, t_0)$ 与 $H, \tilde{\varphi}_t, D\tilde{\varphi}, \Delta\tilde{\varphi}$ 连续性，右端趋于 $0$，立得 $\varphi_t(x_0, t_0) + H(x_0, D\varphi(x_0, t_0)) \le 0$。 $\blacksquare$

### 17.2.2 比较原理、双变量加倍技巧与 Hopf–Lax 控制公式

粘性解理论的关键性质是不假定解具有可微性，仅靠“双变量加倍与二次惩罚”即可建立全局比较原理与唯一性。

> [!IMPORTANT] 定理 17.9（Hamilton–Jacobi 粘性解比较原理）
> 设 $H \in C(\mathbb{R}^n \times \mathbb{R}^n)$ 在任意 $\mathbb{R}^n \times B_R(0)$ 上一致连续，且满足结构连续模条件：存在连续函数 $\omega : [0, \infty) \to [0, \infty)$（$\omega(0) = 0$）使对一切 $x, y, p \in \mathbb{R}^n$ 均有 $|H(x, p) - H(y, p)| \le \omega\bigl(|x - y|(1 + |p|)\bigr)$（例如 $H = H(p)$ 仅依赖梯度，或 $H(x,p)=b(x)\cdot p$ 且 $b$ 有界、Lipschitz 连续）。设 $u, v \in UC(\mathbb{R}^n \times [0, T])$（一致连续）分别为 (17.7) 的粘性子解与粘性超解。若 $u(x, 0) \le v(x, 0)$（$\forall x \in \mathbb{R}^n$），则 $u(x, t) \le v(x, t)$ 对一切 $(x, t) \in \mathbb{R}^n \times [0, T]$ 成立。

**证明.** 先由一致连续性知存在常数 $C_1 > 0$ 使 $|w(x, t) - w(x', t')| \le C_1(|x - x'| + |t - t'| + 1)$（$w \in \{u, v\}$），结合 $u(\cdot, 0) \le v(\cdot, 0)$ 立得 $u(x, t) - v(y, s) = [u(x, t) - u(x, 0)] + [u(x, 0) - v(x, 0)] + [v(x, 0) - v(x, s)] + [v(x, s) - v(y, s)] \le C_0 + C_1|x - y|$（$C_0 \coloneqq C_1(2T + 3)$），特别地 $u - v$ 在 $\mathbb{R}^n \times [0, T]$ 上有上界。
  反证。假设 $\sigma \coloneqq \sup_{\mathbb{R}^n \times [0, T]} (u - v) > 0$。由 $u - v$ 在 $\mathbb{R}^n \times [0, T]$ 上的连续性，先选取 $(x_*, t_*) \in \mathbb{R}^n \times [0, T)$ 使 $u(x_*, t_*) - v(x_*, t_*) > 3\sigma / 4$，再选取充分小的 $\lambda > 0$ 使 $\frac{\lambda}{T - t_*} + \lambda t_* < \sigma / 4$。引入时间严格单调阻尼 $\tilde{u}(x, t) \coloneqq u(x, t) - \frac{\lambda}{T - t} - \lambda t$（使之在 $t \to T^-$ 处趋于 $-\infty$），则 $\tilde{u}$ 仍满足 $\tilde{u}_t + H(x, D\tilde{u}) \le -\lambda$（粘性意义）且 $\sup(\tilde{u} - v) \ge \tilde{u}(x_*, t_*) - v(x_*, t_*) > \sigma / 2$。为便于在无界空间取到最大值并分离 $(x,t)$ 与 $(y,s)$，对大参数 $\alpha > 0$ 与小惩罚 $\delta > 0$ 构造双变量加倍泛函：
  
$$
\Phi_{\alpha, \delta}(x, t, y, s) \coloneqq \tilde{u}(x, t) - v(y, s) - \frac{\alpha}{2}\bigl(|x - y|^2 + |t - s|^2\bigr) - \delta(|x|^2 + |y|^2).
$$

  对 $\alpha \ge 1$，由 $u(x, t) - v(y, s) \le C_0 + C_1|x - y|$ 与 Young 不等式得 $\Phi_{\alpha, \delta} \le C_0 + C_1^2 - \frac{\lambda}{T - t} - \frac{\alpha}{4}(|x - y|^2 + |t - s|^2) - \delta(|x|^2 + |y|^2)$，故当 $|x| + |y| \to \infty$ 或 $t \to T^-$ 时 $\Phi_{\alpha,\delta} \to -\infty$，必在某点 $(\hat{x}, \hat{t}, \hat{y}, \hat{s})$ 达到全局极大值 $M_{\alpha,\delta} \ge \sigma / 3$（对充分小 $\delta$）。记 $M_\alpha \coloneqq \sup_{\mathbb{R}^n\times[0,T)\times\mathbb{R}^n\times[0,T]}\bigl(\tilde{u}(x,t)-v(y,s)-\frac{\alpha}{2}(|x-y|^2+|t-s|^2)\bigr)$，则对固定 $\alpha$ 有 $\lim_{\delta\to 0^+} M_{\alpha,\delta} = M_\alpha$，且 $\alpha \mapsto M_\alpha$ 单调递减有下界故极限存在；又由极值定义
  
$$
M_{\alpha/2,\delta} \ge \Phi_{\alpha/2, \delta}(\hat{x}, \hat{t}, \hat{y}, \hat{s}) = M_{\alpha,\delta} + \frac{\alpha}{4}\bigl(|\hat{x}-\hat{y}|^2 + |\hat{t}-\hat{s}|^2\bigr),
$$

  先令 $\delta \to 0^+$ 再令 $\alpha \to \infty$，立得 $\lim_{\alpha\to\infty}\limsup_{\delta\to 0^+}\alpha(|\hat{x}-\hat{y}|^2 + |\hat{t}-\hat{s}|^2) = 0$。同时由 $\delta(|\hat{x}|^2 + |\hat{y}|^2) \le C$（$C$ 与 $\alpha,\delta$ 无关）知 $\delta|\hat{x}|, \delta|\hat{y}| \to 0$（$\delta \to 0^+$），且对固定 $\alpha$ 有 $|p_\alpha| \coloneqq \alpha|\hat{x}-\hat{y}|$ 关于 $\delta$ 一致有界。
  若 $\hat{t} = 0$ 或 $\hat{s} = 0$，由 $u, v$ 一致连续性、$u(\cdot, 0) \le v(\cdot, 0)$ 与 $|\hat{x}-\hat{y}| + |\hat{t}-\hat{s}| \to 0$，推出 $M_{\alpha,\delta} \le \tilde{u}(\hat{x},\hat{t}) - v(\hat{y},\hat{s}) \le o(1)$，与 $M_{\alpha,\delta} \ge \sigma/3$ 矛盾。
  从而对充分大 $\alpha$ 及充分小 $\delta$ 必有 $\hat{t}, \hat{s} \in (0, T)$。此时固定 $(\hat{y}, \hat{s})$，光滑函数 $\varphi_1(x,t) = \frac{\alpha}{2}(|x-\hat{y}|^2 + |t-\hat{s}|^2) + \delta|x|^2$ 使 $\tilde{u} - \varphi_1$ 在 $(\hat{x}, \hat{t})$ 取极大值；固定 $(\hat{x}, \hat{t})$，光滑函数 $\varphi_2(y,s) = -\frac{\alpha}{2}(|\hat{x}-y|^2 + |\hat{t}-s|^2) - \delta|y|^2$ 使 $v - \varphi_2$ 在 $(\hat{y}, \hat{s})$ 取极小值。套用粘性子解与超解定义（记 $p_\alpha \coloneqq \alpha(\hat{x} - \hat{y})$、$\tau_\alpha \coloneqq \alpha(\hat{t} - \hat{s})$）：
  
$$
\begin{aligned}
\tau_\alpha + H(\hat{x},\, p_\alpha + 2\delta\hat{x}) &\le -\lambda, \\
    \tau_\alpha + H(\hat{y},\, p_\alpha - 2\delta\hat{y}) &\ge 0.
\end{aligned}
$$

  两式相减消去 $\tau_\alpha$，利用 $H$ 在 $\mathbb{R}^n \times B_R(0)$ 上的一致连续性与 $\delta\hat{x}, \delta\hat{y} \to 0$，结合结构模条件得
  
$$
\lambda \le H(\hat{y}, p_\alpha) - H(\hat{x}, p_\alpha) + o_\delta(1) \le \omega\bigl(|\hat{x}-\hat{y}|(1 + \alpha|\hat{x}-\hat{y}|)\bigr) + o_\delta(1).
$$

  先令 $\delta \to 0^+$ 再令 $\alpha \to \infty$，右端趋于 $0$，与 $\lambda > 0$ 矛盾。 $\blacksquare$

当 $H = H(p)$ 仅依赖梯度且凸超线性增长时，粘性解拥有一个连接变分法与最优控制的显式闭式解。

> [!IMPORTANT] 命题 17.10（Hopf–Lax 公式与最优控制值函数）
> 设 $H : \mathbb{R}^n \to \mathbb{R}$ 凸且超线性（$\lim_{|p|\to\infty} H(p)/|p| = +\infty$），其 Legendre–Fenchel 共轭 Lagrangian 为 $L(v) \coloneqq H^*(v) = \sup_{p\in\mathbb{R}^n}(p\cdot v - H(p))$。设初值 $g \in \operatorname{Lip}(\mathbb{R}^n)$，则 $u_t + H(Du) = 0,\; u(\cdot, 0) = g$ 在 $UC(\mathbb{R}^n \times [0, T])$（任意 $T > 0$）中的唯一粘性解由 **Hopf–Lax 公式**给出：
>
> $$
> u(x, t) = \inf_{y \in \mathbb{R}^n} \left\{ g(y) + t\, L\!\left(\frac{x - y}{t}\right) \right\}
>     = \inf_{\substack{\gamma \in W^{1,1}([0,t];\mathbb{R}^n)\\ \gamma(t) = x}} \left\{ g(\gamma(0)) + \int_0^t L\bigl(\dot{\gamma}(s)\bigr)\,\mathrm{d} s \right\}. \tag{17.8}
> $$

**证明.** 第二个等号直接源于 $L$ 的凸性与 Jensen 不等式：$\frac{1}{t}\int_0^t L(\dot\gamma(s))\,\mathrm{d} s \ge L\bigl(\frac{1}{t}\int_0^t \dot\gamma(s)\,\mathrm{d} s\bigr) = L\bigl(\frac{x - \gamma(0)}{t}\bigr)$，等号在匀速直线轨迹 $\gamma(s) = y + \frac{s}{t}(x-y)$ 上取达。
  由轨迹拼接立得**动态规划半群原理**：对任意 $0 < h < t$，
  
$$
u(x, t) = \inf_{z \in \mathbb{R}^n} \left\{ u(z, t - h) + h\, L\!\left(\frac{x - z}{h}\right) \right\}.
$$

  由此立即验证 $u$ 是粘性解：
  (1) 若 $u - \varphi$ 在 $(x_0, t_0)$ 取局部极大值，则对任意固定速度 $v \in \mathbb{R}^n$ 及小 $h > 0$，取 $z = x_0 - h v$ 得 $\varphi(x_0, t_0) - \varphi(x_0 - h v, t_0 - h) \le u(x_0, t_0) - u(x_0 - h v, t_0 - h) \le h L(v)$。除以 $h$ 并令 $h \to 0^+$ 得 $\varphi_t(x_0, t_0) + v \cdot D\varphi(x_0, t_0) - L(v) \le 0$，对 $v \in \mathbb{R}^n$ 取上确界并利用凸共轭对合 $L^* = H$，即得 $\varphi_t + H(D\varphi) \le 0$。
  (2) 若 $u - \varphi$ 在 $(x_0, t_0)$ 取局部极小值，由 $L$ 的超线性与 $g$ 的 Lipschitz 性，存在抵达 $(x_0,t_0)$ 的最优直线，记其速度为 $v$。该直线的末段也最优，故

$$
\varphi(x_0,t_0)-\varphi(x_0-hv,t_0-h)
    \ge u(x_0,t_0)-u(x_0-hv,t_0-h)=hL(v).
$$

  除以 $h$ 取极限即得 $\varphi_t+H(D\varphi)\ge\varphi_t+v\cdot D\varphi-L(v)\ge0$。故 $u$ 为粘性解；又由 $g \in \operatorname{Lip}(\mathbb{R}^n)$ 与动态规划原理易验 $u \in \operatorname{Lip}(\mathbb{R}^n \times [0, T]) \subset UC(\mathbb{R}^n \times [0, T])$，再由定理 17.9 即得唯一性。 $\blacksquare$

此公式正是确定性最优控制值函数满足动态规划 HJB 方程的原型；在卷七第 3 章引入布朗噪声后，它演化为二阶随机 HJB 方程，并直供卷十第 14 章动态规划与最优控制数值方法。

### 17.2.3 完全非线性椭圆粘性解与障碍自由边界问题

在二阶随机控制（HJB 方程）、随机微分博弈（Isaacs 方程）与最优传输（Monge–Ampère 方程 $\det(D^2 u) = f$）中，未知函数的二阶导数 $D^2 u$ 以**完全非线性**方式出现：

$$
F(D^2 u) = f(x) \qquad \text{于 } \Omega \subset \mathbb{R}^n.
$$

延续定义 17.7 后的符号约定（对应 $F(M) = -\operatorname{tr}(M)$ 即 $-\Delta u = f$），称 $F : \mathcal{S}(n) \to \mathbb{R}$（对称矩阵空间）以常数 $0 < \theta \le \Lambda$ **一致椭圆**（uniformly elliptic），若对任意 $M \in \mathcal{S}(n)$ 与任意半正定矩阵 $P \succeq 0$ 均有

$$
-\Lambda\operatorname{tr}(P) \le F(M + P) - F(M) \le -\theta\operatorname{tr}(P),
$$

等价地受控于一对极值 **Pucci 算子** $\mathcal{M}^-_{\theta,\Lambda}(N) \le F(M+N)-F(M) \le \mathcal{M}^+_{\theta,\Lambda}(N)$，其中 $\mathcal{M}^+_{\theta,\Lambda}(N) \coloneqq -\theta\sum_{e_i>0} e_i - \Lambda\sum_{e_i<0} e_i$（$e_i$ 为 $N$ 的特征值，令 $\mathcal{M}^-_{\theta,\Lambda}(N) \coloneqq -\mathcal{M}^+_{\theta,\Lambda}(-N)$）。因为方程不再具散度形式，第 16 章的 Sobolev 能量法与 De Giorgi–Nash–Moser 估计无法直接施展；非散度与完全非线性椭圆正则性的三大基石依次为 **ABP 估计**、**Krylov–Safonov Harnack 不等式**与 **Evans–Krylov 定理**。

> [!IMPORTANT] 定理 17.11（ABP 极大值估计、Krylov–Safonov 与 Evans–Krylov 正则性）
> 设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$0 < \theta \le \Lambda$。
>
> 1. **Alexandrov–Bakelman–Pucci（ABP）估计**：设 $u \in C^2(\Omega) \cap C(\overline{\Omega})$ 满足非散度一致椭圆不等式 $-\sum_{i,j} a_{ij}(x)\partial_{ij} u \le f(x)$（系数 $a_{ij}$ 仅有界可测且 $\theta I \preceq A(x) \preceq \Lambda I$）。记 $u$ 的**上接触集**（upper contact set）
>
> $$
> \begin{aligned}
> \Gamma^+_u \coloneqq \bigl\{x \in \Omega \;\big|\; &\exists p \in \mathbb{R}^n,\; \forall y \in \Omega, \\
>       &u(y) \le u(x) + p\cdot(y - x)\bigr\}.
> \end{aligned}
> $$
>
>     则存在仅依赖维数 $n$ 的常数 $C(n) > 0$ 使
>
> $$
> \sup_{\Omega} u \le \sup_{\partial\Omega} u^+ + C(n)\,\frac{\operatorname{diam}(\Omega)}{\theta}\,\|f^+\|_{L^n(\Gamma^+_u)}.
> $$
> 2. **Krylov–Safonov Harnack 与 $C^{0,\alpha}$ 正则性**：对非散度一致椭圆方程 $-\sum_{i,j} a_{ij}(x)\partial_{ij} u = 0$（系数 $a_{ij} \in L^\infty(\Omega)$ 无需连续性），任意非负解（或粘性解）在 $B_{2r} \subset\subset \Omega$ 上满足 **Krylov–Safonov Harnack 不等式** $\sup_{B_r} u \le C(n, \Lambda/\theta)\inf_{B_r} u$，且一切解自动属 $C^{0,\alpha}_{\mathrm{loc}}(\Omega)$（$\alpha = \alpha(n, \Lambda/\theta) \in (0, 1)$）。
> 3. **Evans–Krylov $C^{2,\alpha}$ 定理**：若一致椭圆完全非线性方程 $F(D^2 u) = 0$ 中的 $F$ 关于对称矩阵变量 $M$ 是**凸函数或凹函数**（例如随机最优控制的 Bellman 算子 $F(M) = \sup_\alpha(-\operatorname{tr}(A_\alpha M))$），则其任意粘性解均属 $C^{2,\alpha}_{\mathrm{loc}}(\Omega)$，且对 $B_1 \subset\subset \Omega$ 有 $\|u\|_{C^{2,\alpha}(B_{1/2})} \le C(n, \Lambda/\theta)\|u\|_{L^\infty(B_1)}$。

**核心几何机制（面积公式导出 ABP 与凹性降阶）.** **(1) ABP 估计完整推导**：记 $d = \operatorname{diam}(\Omega)$，$M \coloneqq \sup_\Omega u - \sup_{\partial\Omega} u^+$。若 $M \le 0$ 结论平凡；设 $M > 0$，不妨设 $\sup_{\partial\Omega} u^+ = 0$。对任意斜率向量 $p \in B_{M/d}(0)$，移动超平面 $y \mapsto p\cdot y + c$ 从上方逼近 $u$ 的图像，因边界上 $u(y) \le 0$ 而在极大值点 $x_*$ 处 $u(x_*) - p\cdot(x_* - y) > M - \frac{M}{d}d = 0$，必在某内点 $x \in \Gamma^+_u$ 首次相切，满足 $\nabla u(x) = p$。故梯度像包含整个球：$B_{M/d}(0) \subseteq \nabla u(\Gamma^+_u)$。在每一点 $x \in \Gamma^+_u$，凹支撑性迫使 $-D^2 u(x) \succeq 0$；结合 $A(x) \succeq \theta I$ 及算术–几何均值不等式（对正半定阵 $A^{1/2}(-D^2 u)A^{1/2}$ 的特征值应用 AM–GM）：
  
$$
\begin{aligned}
\det\bigl(-D^2 u(x)\bigr)
    &\le \frac{1}{\det A(x)}\left(\frac{\operatorname{tr}(-A(x) D^2 u(x))}{n}\right)^n \\
    &\le \left(\frac{f^+(x)}{n\theta}\right)^n.
\end{aligned}
$$

  借助第 5 章面积公式估算梯度像的体积：
  
$$
\begin{aligned}
\omega_n \left(\frac{M}{d}\right)^n
    &= |B_{M/d}(0)| \le \int_{\Gamma^+_u} |\det D^2 u(x)|\,\mathrm{d} x \\
    &\le \frac{1}{(n\theta)^n}\int_{\Gamma^+_u} (f^+)^n\,\mathrm{d} x,
\end{aligned}
$$

  两端开 $n$ 次方即证 (1)（常数 $C(n) = (n\omega_n^{1/n})^{-1}$）。

  **(2)–(3) 骨架**：将 ABP 估计与第 10 章 Calderón–Zygmund 立方体分解结合，可证明非负超解若在某子集上具有正测度下界则必在更大球上整体抬升（弱 Harnack 测度增长引理），从而给出 Krylov–Safonov Harnack 与 $C^{0,\alpha}$ 振荡衰减。为说明 (3) 的先验估计，先设 $F,u$ 光滑且 $F$ 凸；对任意单位方向 $e$ 的二阶差分 $w_e^h(x) \coloneqq \frac{u(x+he) - 2u(x) + u(x-he)}{h^2}$，由 $F$ 的凸性知 $F(D^2 u(x + he)) + F(D^2 u(x - he)) \ge 2 F\bigl(\frac{D^2 u(x+he) + D^2 u(x-he)}{2}\bigr)$，令 $h \to 0$ 可见纯方向二阶导数 $u_{ee}$ 满足线性化非散度算子 $L_u(u_{ee}) \le 0$（次解）。对充分多方向同步应用 Krylov–Safonov 弱 Harnack 不等式，即可迫使整个 Hessian 矩阵 $D^2 u$ 的振荡按几何级数衰减，进而获得 $D^2 u \in C^{0,\alpha}_{\mathrm{loc}}$。 $\blacksquare$

粘性比较原理与变分法还共同引出了另一类基本非线性几何问题——**障碍问题与自由边界问题**（obstacle and free boundary problems）。给定有界 Lipschitz 域 $\Omega \subset \mathbb{R}^n$、光滑障碍函数 $\psi \in C^2(\overline{\Omega})$ 与边界数据 $g \in H^1(\Omega)$（满足 $g \ge \psi$ 于 $\partial\Omega$），考虑在闭凸约束集

$$
\begin{aligned}
\mathcal{K}_\psi \coloneqq \bigl\{v \in H^1(\Omega) \;\big|\; &v \ge \psi \text{ a.e. 于 } \Omega, \\
  &v - g \in H_0^1(\Omega)\bigr\}
\end{aligned}
$$

上极小化 Dirichlet 能量 $J(v) = \frac{1}{2}\int_\Omega |\nabla v|^2\,\mathrm{d} x$（物理上即受硬质障碍物 $\psi$ 顶托的弹性薄膜平衡形状）。由第 15 章变分直接法（定理 15.12）与严格凸性，存在唯一极小元 $u \in \mathcal{K}_\psi$。因为容许扰动 $u + t(v - u) \in \mathcal{K}_\psi$（$v \in \mathcal{K}_\psi,\; t \in [0, 1]$）仅能单侧取非负步长 $t \ge 0$，一阶极值条件不再是等式而是**变分不等式**（variational inequality）：

$$
\int_\Omega \nabla u \cdot \nabla(v - u)\,\mathrm{d} x \ge 0, \qquad \forall v \in \mathcal{K}_\psi. \tag{17.9}
$$

在几乎处处的意义下， (17.9) 等价于**互补条件**（complementarity system）：

$$
u \ge \psi, \qquad -\Delta u \ge 0, \qquad (u - \psi)\,\Delta u = 0 \qquad \text{于 } \Omega,
$$

亦可写作完全非线性方程 $\min(-\Delta u,\, u - \psi) = 0$。区域 $\Omega$ 由此自动分解为**重合集**（coincidence set）$\Lambda \coloneqq \{x \in \Omega \mid u(x) = \psi(x)\}$ 与调和**非重合集** $\Omega^+ \coloneqq \{x \in \Omega \mid u(x) > \psi(x)\}$（其上 $\Delta u = 0$），二者之间的未知交界面 $\Gamma \coloneqq \partial\Lambda \cap \Omega$ 称为**自由边界**（free boundary）。即使障碍 $\psi \in C^\infty$，$\Delta u$ 跨过 $\Gamma$ 时也可能从 $0$ 跳跃至 $\Delta\psi$，故一般只能保证 $u \in C^{1,1}_{\mathrm{loc}}(\Omega)$（跨界一阶导数连续即“光滑贴合条件” $\nabla u|_\Gamma = \nabla\psi|_\Gamma$）；而 Caffarelli 自由边界正则性理论证明在非退化正则点附近，$\Gamma$ 局部为 $C^{1,\alpha}$（当 $\psi$ 解析时甚至实解析）超曲面。障碍问题在随机分析中恰对应卷七第 2 章最优停时与 Snell 包络的连续时间扩散模型（如美式期权定价）。

## 17.3 色散 PDE（NLS / KdV）与 Navier–Stokes 弱解掠影

### 17.3.1 NLS 与 KdV 方程的守恒律与孤子平衡

**非线性 Schrödinger 方程**（NLS）与 **Korteweg–de Vries（KdV）方程**是两类典型的色散非线性波方程：

$$
\begin{align*}
i u_t + \Delta u &= \mu\, |u|^{p-1} u \qquad (x \in \mathbb{R}^n,\; \mu \in \{\pm 1\},\; p > 1), \tag{17.10} \\
  u_t + u_{xxx} + 6 u u_x &= 0 \qquad\qquad\quad (x \in \mathbb{R}). \tag{17.11}
\end{align*}
$$

在 NLS 方程 (17.10) 中，$\mu = +1$ 称为**散焦**（defocusing）（排斥自作用），$\mu = -1$ 称为**聚焦**（focusing）（吸引自作用）。将 (17.10) 分别与 $\overline{u}$ 取虚部、与 $\overline{u}_t$ 取实部并对全空间分部积分，立即得到两大基本守恒律：

$$
M[u] \coloneqq \int_{\mathbb{R}^n} |u|^2\,\mathrm{d} x, \qquad
  E[u] \coloneqq \frac{1}{2}\int_{\mathbb{R}^n} |\nabla u|^2\,\mathrm{d} x + \frac{\mu}{p+1}\int_{\mathbb{R}^n} |u|^{p+1}\,\mathrm{d} x.
$$

当线性色散展宽效应与聚焦非线性自吸引达成平衡时，可形成保持波形不变的**孤子**（soliton）：

- 一维聚焦三次 NLS（$i u_t + u_{xx} + |u|^2 u = 0$）存在精确驻波孤子 $u(x, t) = \sqrt{2}\,\operatorname{sech}(x)\,e^{it}$（以及任意 Galilei 助推孤子 $\sqrt{2\omega}\operatorname{sech}(\sqrt{\omega}(x-ct)) e^{i(cx/2 + (\omega - c^2/4)t)}$），其中驻波的质量 $M[u] = 4$、能量 $E[u] = -2/3$。
- KdV 方程 (17.11) 同时守恒 $\int u\,\mathrm{d} x$、$\frac{1}{2}\int u^2\,\mathrm{d} x$ 及哈密顿量 $H[u] = \int_\mathbb{R} (\frac{1}{2} u_x^2 - u^3)\,\mathrm{d} x$（且为无穷维完全可积系统，拥有无穷多守恒律），具有行波孤子 $u(x, t) = \frac{c}{2}\operatorname{sech}^2\!\bigl(\frac{\sqrt{c}}{2}(x - ct)\bigr)$（$c > 0$）：波幅越高、传播越快。

### 17.3.2 自由 Schrödinger 核色散衰减与 Strichartz 估计

沿用本卷统一的 Fourier 归一化约定 $\widehat{f}(\xi) = \int_{\mathbb{R}^n} f(x) e^{-2\pi i x\cdot\xi}\,\mathrm{d} x$。对线性 Schrödinger 方程 $i u_t + \Delta u = 0$ 取空间 Fourier 变换得 $\widehat{u}(\xi, t) = e^{-i\, 4\pi^2 |\xi|^2 t}\widehat{u}_0(\xi)$。虽然传播算子 $U(t) \coloneqq e^{it\Delta}$ 在 $L^2(\mathbb{R}^n)$ 上严格保距（不具抛物平滑效应），但高频波包以更快群速度远离原点，导致振幅在 $L^\infty$ 范数下呈现幂律衰减。

> [!IMPORTANT] 命题 17.12（自由 Schrödinger 核与色散衰减估计）
> 对任意 $t \neq 0$ 与 $u_0 \in \mathcal{S}(\mathbb{R}^n)$，自由传播子可表示为卷积 $(e^{it\Delta} u_0)(x) = (K_t * u_0)(x)$，其中
>
> $$
> K_t(x) = (4\pi i t)^{-n/2} \exp\!\left(\frac{i |x|^2}{4t}\right).
> $$
>
>   由此对任意 $2 \le p \le \infty$ 与共轭指数 $p' = p/(p-1)$，均有色散衰减估计：
>
> $$
> \|e^{it\Delta} u_0\|_{L^p(\mathbb{R}^n)} \le (4\pi |t|)^{-n(\frac{1}{2} - \frac{1}{p})}\, \|u_0\|_{L^{p'}(\mathbb{R}^n)}. \tag{17.12}
> $$

**证明.** 令正则化高斯函数 $g_\varepsilon(\xi) = e^{-\pi(\varepsilon + 4\pi i t)|\xi|^2}$（$\varepsilon > 0$）。由第 9 章高斯 Fourier 逆变换公式 $\mathcal{F}^{-1}(e^{-\pi\beta|\xi|^2})(x) = \beta^{-n/2} e^{-\pi|x|^2/\beta}$（$\operatorname{Re}\beta > 0$），取 $\beta = \varepsilon + 4\pi i t$ 并令 $\varepsilon \to 0^+$，立即得出 $K_t(x) = (4\pi i t)^{-n/2} e^{i|x|^2/(4t)}$（这亦与第 10 章稳相法吻合：振荡相位 $t\phi(\xi) = 2\pi t(\frac{x}{t}\cdot\xi - 2\pi|\xi|^2)$ 中 $\phi$ 的 Hessian 为非退化矩阵 $-8\pi^2 I_n$，贡献 $|t|^{-n/2}$ 衰减）。于是 $\|e^{it\Delta} u_0\|_{L^\infty} \le \|K_t\|_{L^\infty}\|u_0\|_{L^1} = (4\pi|t|)^{-n/2}\|u_0\|_{L^1}$；结合 Plancherel 等距 $\|e^{it\Delta} u_0\|_{L^2} = \|u_0\|_{L^2}$ 应用第 6 章 Riesz–Thorin 复插值定理，即得 (17.12)。 $\blacksquare$

色散衰减估计 (17.12) 将 $L^{p'}$ 映到 $L^p$，无法直接用于固定时刻的非线性迭代闭环。将时间积分纳入考量后，Strichartz 建立了混合时空范数下的平均平滑估计。

> [!IMPORTANT] 定理 17.13（Strichartz 混合时空估计）
> 称指标对 $(q, r)$ 为 **Schrödinger 可容许对**（admissible pair），若满足标度条件与范围限制：
>
> $$
> \frac{2}{q} + \frac{n}{r} = \frac{n}{2}, \qquad 2 \le q, r \le \infty, \qquad (q, r, n) \neq (2, \infty, 2). \tag{17.13}
> $$
>
>   则对任意两个可容许对 $(q, r)$ 与 $(\tilde{q}, \tilde{r})$，存在仅依赖 $n, q, \tilde{q}$ 的常数 $C > 0$ 使得：
>
> $$
> \begin{align*}
> \|e^{it\Delta} u_0\|_{L^q_t(\mathbb{R}; L^r_x(\mathbb{R}^n))} &\le C\,\|u_0\|_{L^2(\mathbb{R}^n)}, \tag{17.14} \\
>     \left\|\int_0^t e^{i(t-s)\Delta} F(s)\,\mathrm{d} s\right\|_{L^q_t(\mathbb{R}; L^r_x(\mathbb{R}^n))} &\le C\,\|F\|_{L^{\tilde{q}'}_t(\mathbb{R}; L^{\tilde{r}'}_x(\mathbb{R}^n))}. \tag{17.15}
> \end{align*}
> $$

**非端点情形（$2 < q < \infty$）的完整 $TT^*$ 证明.** 先做**标度检验**：线性解在缩放 $u_\lambda(x, t) = u(\lambda x, \lambda^2 t)$ 下保持不变，而 $\|u_\lambda(0)\|_{L^2} = \lambda^{-n/2}\|u(0)\|_{L^2}$，$\|u_\lambda\|_{L^q_t L^r_x} = \lambda^{-2/q - n/r}\|u\|_{L^q_t L^r_x}$，两者相等要求 $\frac{2}{q} + \frac{n}{r} = \frac{n}{2}$。情形 $(q, r) = (\infty, 2)$ 由 Plancherel 恒等式显然成立；下设 $2 < q < \infty$（此时 $n(\frac{1}{2} - \frac{1}{r}) = \frac{2}{q} \in (0, 1)$）。

  记线性算子 $(T u_0)(x, t) \coloneqq (e^{it\Delta} u_0)(x)$，其形式伴随为 $T^* F = \int_{-\infty}^\infty e^{-is\Delta} F(s)\,\mathrm{d} s$，从而 $(TT^* F)(t) = \int_{-\infty}^\infty e^{i(t-s)\Delta} F(s)\,\mathrm{d} s$。对任意 $F \in C_c^\infty(\mathbb{R}; \mathcal{S}(\mathbb{R}^n))$，先由 Minkowski 积分不等式与色散衰减 (17.12) 得
  
$$
\|(TT^* F)(t)\|_{L^r_x} \le C \int_{-\infty}^\infty |t - s|^{-2/q}\,\|F(s)\|_{L^{r'}_x}\,\mathrm{d} s.
$$

  注意到分数阶积分核指标满足 $1 + \frac{1}{q} = \frac{1}{q'} + \frac{2}{q}$（因 $\frac{1}{q'} = 1 - \frac{1}{q}$），且 $1 < q' < q < \infty$，直接套用一维 Hardy–Littlewood–Sobolev（HLS）分数阶积分不等式（第 6 章定理 6.17），立得
  
$$
\|TT^* F\|_{L^q_t L^r_x} \le C\,\|F\|_{L^{q'}_t L^{r'}_x}.
$$

  由此用对偶性推出齐次估计 (17.14)：对任意 $F \in C_c^\infty(\mathbb{R}; \mathcal{S})$，
  
$$
\|T^* F\|_{L^2_x}^2 = \langle T^* F, T^* F \rangle_{L^2_x} = \langle TT^* F, F \rangle_{L^2_{t,x}} \le \|TT^* F\|_{L^q_t L^r_x} \|F\|_{L^{q'}_t L^{r'}_x} \le C \|F\|_{L^{q'}_t L^{r'}_x}^2,
$$

  故 $T^* : L^{q'}_t L^{r'}_x \to L^2_x$ 有界，其伴随 $T : L^2_x \to L^q_t L^r_x$ 具有相同算子范数界，即得 (17.14)。推而广之，对任意两可容许对 $(q, r), (\tilde{q}, \tilde{r})$，因子分解 $T \tilde{T}^* : L^{\tilde{q}'}_t L^{\tilde{r}'}_x \to L^2_x \to L^q_t L^r_x$ 给出全时间积分估计；最后结合延迟截断（对 $q = \tilde{q} > 2$ 同样可直接套用 HLS，一般情形借 Christ–Kiselev 引理）即得 (17.15)。（端点情形 $q = 2, r = \frac{2n}{n-2}$ ($n \ge 3$) 由 Keel–Tao 实插值技巧补齐。） $\blacksquare$

**Duhamel 不动点局部适定性**：将 NLS (17.10) 改写为 Duhamel 积分方程

$$
(\Phi u)(t) \coloneqq e^{it\Delta} u_0 - i\mu \int_0^t e^{i(t-s)\Delta} \bigl(|u|^{p-1} u\bigr)(s)\,\mathrm{d} s.
$$

在 **$L^2$-次临界**（subcritical）区间 $1 < p < 1 + \frac{4}{n}$ 内，取 $r = p + 1$ 与 $q = \frac{4(p+1)}{n(p-1)} > 2$，使 $(q, r)$ 为可容许对。此时 $r' = \frac{p+1}{p} = \frac{r}{p}$，故 $\||u|^{p-1} u\|_{L^{r'}_x} = \|u\|_{L^r_x}^p$；在时间方向用 Hölder 不等式提取小时间步长因子 $T^\theta$（$\theta = 1 - \frac{n(p-1)}{4} > 0$）：

$$
\||u|^{p-1} u\|_{L^{q'}_t([0,T]; L^{r'}_x)} \le T^{\theta} \|u\|_{L^q_t([0,T]; L^r_x)}^p.
$$

在 Banach 空间 $X_T = C([0,T]; L^2) \cap L^q([0,T]; L^r)$ 的闭球上，由 Strichartz 估计 (17.14)–(17.15) 知 $\Phi$ 为压缩映射（见第 3 章 Banach 不动点原理），从而对任意 $u_0 \in L^2(\mathbb{R}^n)$ 存在局部唯一温和解，且生存时间 $T$ 仅依赖 $\|u_0\|_{L^2}$；再结合 $L^2$ 质量守恒 $M[u(t)] = M[u_0]$，可反复延拓得到**全局适定性**。更一般地，NLS 在标度变换 $u_\lambda(x,t) = \lambda^{\frac{2}{p-1}} u(\lambda x, \lambda^2 t)$ 下的临界 Sobolev 指数为 $s_c = \frac{n}{2} - \frac{2}{p-1}$（$s_c = 0$ 为质量临界，$s_c = 1$ 为能量临界）；当 $s_c \ge 0$ 且处于聚焦情形（$\mu = -1$）时，负能量初值可能在有限时间内发生自聚焦爆破（见习题 17.5）。

### 17.3.3 三维不可压 Navier–Stokes 方程、Leray–Hopf 弱解与标度缺口

在流体力学中，粘性不可压流体的速度场 $u : \mathbb{R}^3 \times [0, T) \to \mathbb{R}^3$ 与压强 $p$ 满足三维 **Navier–Stokes 方程**（运动粘性系数 $\nu > 0$）：

$$
\partial_t u + (u \cdot \nabla) u - \nu \Delta u + \nabla p = 0, \qquad \operatorname{div} u = 0. \tag{17.16}
$$

记 $L^2_\sigma(\mathbb{R}^3)$ 为 $C_{c,\sigma}^\infty(\mathbb{R}^3; \mathbb{R}^3) = \{v \in C_c^\infty \mid \operatorname{div} v = 0\}$ 在 $L^2$ 中的闭包（Helmholtz 分解 $L^2 = L^2_\sigma \oplus \nabla \dot{H}^1$），正交投影 $\mathbb{P} : L^2 \to L^2_\sigma$ 称为 **Leray–Helmholtz 投影**，可将压强项 $\nabla p$ 消去（压强本身由椭圆方程 $-\Delta p = \operatorname{div}\bigl((u \cdot \nabla) u\bigr)$ 瞬时决定）。

对光滑解将 (17.16) 与 $u$ 作 $L^2$ 内积，由不可压条件得对流项 $\int (u\cdot\nabla u)\cdot u = \frac{1}{2}\int u\cdot\nabla(|u|^2) = -\frac{1}{2}\int (\operatorname{div} u)|u|^2 = 0$ 与压强项 $\int \nabla p \cdot u = 0$ 双双精确抵消，产生基本能量恒等式：

$$
\frac{1}{2}\|u(t)\|_{L^2}^2 + \nu \int_0^t \|\nabla u(s)\|_{L^2}^2\,\mathrm{d} s = \frac{1}{2}\|u_0\|_{L^2}^2.
$$

> [!IMPORTANT] 定理 17.14（三维 Navier–Stokes 的 Leray–Hopf 弱解存在性）
> 对任意初值 $u_0 \in L^2_\sigma(\mathbb{R}^3)$，存在全局弱解 $u \in L^\infty(0, \infty; L^2_\sigma(\mathbb{R}^3)) \cap L^2(0, \infty; \dot{H}^1_\sigma(\mathbb{R}^3))$，满足分布弱形式
>
> $$
> \iint_{\mathbb{R}^3\times(0,\infty)} \bigl(-u\cdot\partial_t \phi - (u \otimes u) : \nabla \phi + \nu \nabla u : \nabla \phi\bigr)\,\mathrm{d} x\,\mathrm{d} t = \int_{\mathbb{R}^3} u_0 \cdot \phi(\cdot, 0)\,\mathrm{d} x
> $$
>
>   （对一切 $\phi \in C_{c,\sigma}^\infty(\mathbb{R}^3 \times [0, \infty))$），并满足**能量不等式**
>
> $$
> \frac{1}{2}\|u(t)\|_{L^2(\mathbb{R}^3)}^2 + \nu \int_0^t \|\nabla u(s)\|_{L^2(\mathbb{R}^3)}^2\,\mathrm{d} s \le \frac{1}{2}\|u_0\|_{L^2(\mathbb{R}^3)}^2 \quad (\text{a.e. } t > 0). \tag{17.17}
> $$

 **构造概览**：在全空间 $\mathbb{R}^3$ 上可将非线性项磨光正则化为 $((J_\varepsilon u^\varepsilon)\cdot\nabla) u^\varepsilon$，也可先在递增有界域 $\Omega_R \uparrow \mathbb{R}^3$ 上对具有离散谱的 Stokes 算子作有限维特征函数 Galerkin 投影再取区域扩张极限。正则方程保留精确能量恒等式，提供一致界 $u^\varepsilon \in L^\infty_t L^2_x \cap L^2_t \dot{H}^1_x$ 及时间导数界 $\partial_t u^\varepsilon \in L^{4/3}_t H^{-1}_\mathrm{loc}$。借由第 15 章 Rellich–Kondrachov 紧嵌入与 Aubin–Lions 紧性引理，抽出在 $L^2_t L^2_\mathrm{loc}$ 中强收敛的子列 $u^{\varepsilon_k} \to u$，从而合法通过二次非线性项 $u^{\varepsilon_k} \otimes u^{\varepsilon_k}$ 的极限；最后由范数的弱下半连续性（第 11 章）得到能量不等式 (17.17)（等号可能因小尺度涡旋耗散变为严格不等号）。

> [!WARNING] 三维 Navier–Stokes 的超临界标度缺口（千禧年难题核心）
> Navier–Stokes 方程在缩放 $u_\lambda(x, t) = \lambda\, u(\lambda x, \lambda^2 t)$、$p_\lambda(x, t) = \lambda^2 p(\lambda x, \lambda^2 t)$ 下严格不变。计算能量泛函在三维空间中的缩放律：
>
> $$
> \|u_\lambda(t)\|_{L^2(\mathbb{R}^3)}^2 = \lambda^{-1}\|u(\lambda^2 t)\|_{L^2(\mathbb{R}^3)}^2, \qquad
>     \int \|\nabla u_\lambda\|_{L^2(\mathbb{R}^3)}^2\,\mathrm{d} t = \lambda^{-1}\int \|\nabla u\|_{L^2(\mathbb{R}^3)}^2\,\mathrm{d} t.
> $$
>
>   当 $\lambda \to 0^+$（将局部微尺度放大至单位尺度）时，放大后解的能量范数按 $\lambda^{-1} \to +\infty$ 发散（等价地，当 $\lambda \to +\infty$ 将解压缩至微尺度 $\lambda^{-1}$ 时，任意小的能量 $\lambda^{-1} \to 0$ 仍可支撑任意大的速度振幅 $\lambda \to +\infty$），能量约束在微尺度上失去控制——换言之，三维能量范数是**超临界**（supercritical）的。与之对比，标度不变的临界空间是 $L^\infty_t L^3_x$、$L^\infty_t \dot{H}^{1/2}_x$ 或 Serrin 混合类 $L^q_t L^r_x$（$\frac{2}{q} + \frac{3}{r} = 1,\, r > 3$），它比能量控制 $L^\infty_t L^2_x \cap L^2_t \dot{H}^1_x$ 高出**半阶空间导数**。在二维空间中，$\|u_\lambda\|_{L^2(\mathbb{R}^2)}^2 = \|u\|_{L^2(\mathbb{R}^2)}^2$ 恰好临界，因此二维 Leray–Hopf 弱解已知全局唯一且无穷光滑；而跨越三维这半阶导数的临界差距，至今仍是七大千禧年数学难题之一。

### 17.3.4 可积 PDE、动理学方程与反问题 Carleman 估计

除了守恒律、粘性解、色散波与流体力学外，现代非线性与线性 PDE 理论还向外辐射出三个核心方向：完全可积系统的谱变换、介观粒子分布的动理学方程，以及由边界测量反演内部介质的反问题与唯一延拓。

**一、完全可积 PDE：KdV 的 Lax 对与反散射变换**。KdV 方程 (17.11)（$u_t + u_{xxx} + 6 u u_x = 0$）之所以拥有孤子弹性碰撞与无穷多守恒律，源于其隐藏的**等谱算子结构**。引入一对依赖于 $u(\cdot, t)$ 的微分算子——**Lax 对**（Lax pair）：

$$
L(t) \coloneqq -\partial_x^2 - u(x, t), \qquad
  P(t) \coloneqq -4\partial_x^3 - 6u\,\partial_x - 3u_x,
$$

其中 $L(t)$ 是 $L^2(\mathbb{R})$ 上的自伴一维 Schrödinger 算子，$P(t)$ 是反对称算子（$P^* = -P$）。直接展开交换子 $[P, L] \coloneqq PL - LP$ 可验证高阶微分项 $\partial_x^5, \partial_x^3, \partial_x^2, \partial_x$ 全部精确抵消，仅留零阶乘法算子 $[P, L] = u_{xxx} + 6u u_x$。由于 $L_t = -u_t$，非线性 KdV 方程精确等价于 **Lax 算子方程**：

$$
\frac{\mathrm{d} L}{\mathrm{d} t} = [P, L] \iff u_t + u_{xxx} + 6 u u_x = 0.
$$

记反对称算子 $P(t)$ 生成的酉演化族为 $U'(t) = P(t)U(t)$（$U(0) = I$），则 $\frac{\mathrm{d}}{\mathrm{d} t}\bigl(U(t)^{-1} L(t) U(t)\bigr) = U^{-1}(-PL + L_t + LP)U = 0$，即 $L(t) = U(t) L(0) U(t)^{-1}$ 是**等谱形变**（isospectral deformation）。因而 $L(t)$ 的全体离散负特征值 $-\kappa_1^2 < \cdots < -\kappa_N^2 < 0$ 严格不随时间改变（每个束缚态对应一个孤子，弹性碰撞后振幅与速度完全不变），其预解式渐近展开则自动生成无穷多局域守恒律。更进一步，**反散射变换**（Inverse Scattering Transform, IST）将非线性 KdV 求解转化为线性三步闭环：(1) 由初值 $u(x, 0)$ 计算 $L(0)$ 的散射数据（特征值 $\kappa_j$、归一化常数 $c_j(0)$ 与反射系数 $R(k, 0)$）；(2) 散射数据按显式线性常微分方程演化：$c_j(t) = c_j(0)e^{4\kappa_j^3 t}$、$R(k, t) = R(k, 0)e^{8ik^3 t}$；(3) 求解线性 Gel'fand–Levitan–Marchenko 积分方程由 $t$ 时刻散射数据唯一重构势函数 $u(x, t)$。

**二、动理学方程：Boltzmann 方程、$H$-定理与 Vlasov 系统**。介于微观牛顿粒子动力学与宏观 Navier–Stokes 连续流体之间，**动理学理论**以相空间粒子密度 $f(t, x, v) \ge 0$（$(x, v) \in \mathbb{R}^3 \times \mathbb{R}^3$）描述统计演化。稀薄气体遵循 **Boltzmann 方程**：

$$
\partial_t f + v \cdot \nabla_x f = Q(f, f),
$$

其中二次弹性碰撞算子定义为

$$
\begin{aligned}
Q(f, f)(v) \coloneqq \iint_{\mathbb{R}^3 \times S^2} &B(|v - v_*|, \sigma) \\
  &\cdot \bigl(f(v')f(v_*') - f(v)f(v_*)\bigr)\,\mathrm{d}\sigma\,\mathrm{d} v_*,
\end{aligned}
$$

碰后速度 $v', v_*'$ 满足动量与动能守恒 $v' + v_*' = v + v_*$、$|v'|^2 + |v_*'|^2 = |v|^2 + |v_*|^2$，设 $f$ 光滑、正且充分衰减，碰撞核 $B$ 几乎处处为正并满足微观可逆性。定义 Boltzmann 负熵泛函 $H[f](t) \coloneqq \iint_{\mathbb{R}^3 \times \mathbb{R}^3} f\ln f\,\mathrm{d} v\,\mathrm{d} x$。利用碰撞变量对称性 $(v, v_*) \leftrightarrow (v', v_*')$ 与 $(v, v_*) \leftrightarrow (v_*, v)$ 作四重对称平均，即得 **Boltzmann $H$-定理**：

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t} H[f](t)
  &= -\frac{1}{4}\iiiint B\bigl(f'f_*' - f f_*\bigr) \\
  &\qquad\quad \cdot \ln\frac{f'f_*'}{f f_*}\,\mathrm{d}\sigma\,\mathrm{d} v_*\,\mathrm{d} v\,\mathrm{d} x \le 0
\end{aligned}
$$

（因对一切 $a, b > 0$ 恒有 $(a - b)\ln(a/b) \ge 0$）。等号成立当且仅当 $\ln f$ 为碰撞不变量（质量、动量与能量的线性组合 $a + b\cdot v + c|v|^2$），即局部平衡态必为高斯型 **Maxwellian 分布** $M_{\rho, u, T}(v) = \rho(2\pi T)^{-3/2}e^{-|v - u|^2/(2T)}$，从而在纯时间可逆的微观碰撞中涌现出宏观熵增方向。在等离子体与星系动力学等长程力无碰撞情形中，碰撞项为零而粒子受自洽平均场驱动，导出 **Vlasov–Poisson 系统**：

$$
\partial_t f + v \cdot \nabla_x f + E(t, x)\cdot\nabla_v f = 0, \qquad
  E = -\nabla_x \phi,\quad -\Delta_x \phi = \int_{\mathbb{R}^3} f\,\mathrm{d} v - \rho_{\mathrm{bg}}.
$$

虽然 Vlasov 方程严格时间可逆且保持一切 Casimir 泛函 $\iint \Phi(f)\,\mathrm{d} x\,\mathrm{d} v$，但相空间丝化混合（phase mixing）仍可驱动宏观电场 $E(t, x)$ 衰减，即无碰撞**Landau 阻尼**（Landau damping）。

**三、Calderón 反问题与 Carleman 估计**。正问题由介质系数求 PDE 解；**反问题**则由边界观测反演内部系数。在有界光滑域 $\Omega \subset \mathbb{R}^n$（$n \ge 3$）上，设未知正电导率 $\gamma \in C^2(\overline{\Omega})$，对任意边界电势 $g \in H^{1/2}(\partial\Omega)$ 求解 $\nabla\cdot(\gamma\nabla u) = 0$（$u|_{\partial\Omega} = g$），测得边界电流通量定义了 **Dirichlet-to-Neumann（DtN）映射** $\Lambda_\gamma(g) \coloneqq \gamma\frac{\partial u}{\partial\nu}\big|_{\partial\Omega} \in H^{-1/2}(\partial\Omega)$。**Calderón 反问题**询问：$\Lambda_\gamma$ 是否唯一确定 $\Omega$ 内部的 $\gamma$？借助 Liouville 变换 $v \coloneqq \gamma^{1/2} u$ 将方程化为 Schrödinger 方程 $(-\Delta + q)v = 0$（$q \coloneqq \gamma^{-1/2}\Delta(\gamma^{1/2})$），利用 Green 恒等式导出 Alessandrini 恒等式：

$$
\begin{aligned}
\int_\Omega (q_1 - q_2)v_1 v_2\,\mathrm{d} x
  &= \bigl\langle (\Lambda_{q_1} - \Lambda_{q_2})v_1|_{\partial\Omega},\, \\
  &\qquad v_2|_{\partial\Omega}\bigr\rangle.
\end{aligned}
$$

Sylvester 与 Uhlmann（$n \ge 3$）构造高频**复几何光学解**（Complex Geometrical Optics, CGO）$v_j(x) = e^{x\cdot\zeta_j}(1 + r_j(x))$（其中 $\zeta_j \in \mathbb{C}^n$ 满足 $\zeta_j\cdot\zeta_j = 0$、$\zeta_1 + \zeta_2 = -2\pi i \xi$ 且 $|\zeta_j| \to \infty$，余项 $\|r_j\|_{L^2} \to 0$），代入后令 $|\zeta_j| \to \infty$ 得 $\widehat{q_1 - q_2}(\xi) = 0$，从而唯一确定 $q$ 与 $\gamma$。

构造 CGO 解以及证明椭圆方程**唯一延拓性质**（unique continuation：若 $u$ 在连通域 $\Omega$ 上满足 $(-\Delta + q)u = 0$，且在某非空开子集上恒为零，则 $u \equiv 0$ 遍及全 $\Omega$）的统一技术引擎是**指数加权 Carleman 估计**：对满足强伪凸性条件的光滑权函数 $\varphi \in C^2(\overline{\Omega})$（如指数权 $\varphi(x) = e^{\beta x_1}$，$\beta \gg 1$；而上述 CGO 构造所用的线性权为临界退化情形，仅具 $\tau^2$ 阶界），存在常数 $C, \tau_0 > 0$ 使对一切大参数 $\tau \ge \tau_0$ 与 $u \in C_c^\infty(\Omega)$ 均有

$$
\tau^3 \|e^{\tau\varphi} u\|_{L^2(\Omega)}^2 + \tau \|e^{\tau\varphi}\nabla u\|_{L^2(\Omega)}^2
  \le C\,\|e^{\tau\varphi}\Delta u\|_{L^2(\Omega)}^2. \tag{17.18}
$$

其证明机理如下：令 $w \coloneqq e^{\tau\varphi} u$，将共轭算子 $P_\tau \coloneqq e^{\tau\varphi}(-\Delta)e^{-\tau\varphi} = (-\Delta - \tau^2|\nabla\varphi|^2) + (2\tau\nabla\varphi\cdot\nabla + \tau\Delta\varphi) \eqqcolon S_\tau + A_\tau$ 分解为对称部 $S_\tau$ 与反对称部 $A_\tau$，展开内积得

$$
\|P_\tau w\|_{L^2}^2 = \|S_\tau w\|_{L^2}^2 + \|A_\tau w\|_{L^2}^2 + \langle [S_\tau, A_\tau]w, w \rangle_{L^2}.
$$

强伪凸性使交换子的主符号在特征集上严格为正，与两项平方范数合用可得 $\tau^3\|w\|_2^2 + \tau\|\nabla w\|_2^2$ 下界。一旦将 $q u$ 移至右端并取充分大的 $\tau$ 将 $\|q\|_\infty^2\|e^{\tau\varphi}u\|_2^2$ 吸收至左端 $\tau^3$ 项中，再配合沿权函数水平集 $\varphi = c$ 的截断，即可推出跨越水平集的局部唯一延拓。

## 17.4 数值实验：守恒格式激波捕捉与分裂步长孤子 NLS

——

#### Python / NumPy：Burgers 守恒熵格式与 Split-Step Fourier 孤子仿真

下方自包含脚本实现两项核心数值验证（高维自动微分与 GPU 加速版本可在 JAX 中直接替换数组后端）：(1) 对比 **Godunov 精确 Riemann 通量**与 **Lax–Friedrichs 通量**在无粘 Burgers 方程激波（$u_L=1, u_R=0$）与稀疏波（$u_L=0, u_R=1$）问题上相对精确 Kruzhkov 熵解的 $L^1$ 误差；(2) 用二阶 Strang **分裂步长 Fourier 法**（Split-Step Fourier）求解一维聚焦三次 NLS 精确孤子 $u(x, t) = \sqrt{2}\,\operatorname{sech}(x)\, e^{it}$，并监测离散质量 $M[u]$ 与哈密顿能量 $E[u]$ 的高精度守恒。

```python
import numpy as np

def f_burgers(u: np.ndarray) -> np.ndarray:
    return 0.5 * u * u

def godunov_flux(uL: np.ndarray, uR: np.ndarray) -> np.ndarray:
    # 凸通量 f(u)=u*u/2 的精确 Godunov 数值通量
    pos = np.maximum(uL, 0.0) ** 2
    neg = np.minimum(uR, 0.0) ** 2
    return 0.5 * np.maximum(pos, neg)

def solve_burgers_fvm(u0_fn, exact_fn, scheme="godunov", N=400, T=0.5):
    dx = 2.0 / N
    xc = np.linspace(-1.0, 1.0, N, endpoint=False) + 0.5 * dx
    u = u0_fn(xc).copy()
    t = 0.0
    while t < T - 1e-12:
        amax = max(float(np.max(np.abs(u))), 1e-6)
        dt = min(0.45 * dx / amax, T - t)
        u_pad = np.concatenate(([u[0]], u, [u[-1]]))
        uL, uR = u_pad[:-1], u_pad[1:]
        if scheme == "godunov":
            F = godunov_flux(uL, uR)
        else:
            avg = 0.5 * (f_burgers(uL) + f_burgers(uR))
            F = avg - 0.5 * (dx / dt) * (uR - uL)
        u = u - (dt / dx) * (F[1:] - F[:-1])
        t += dt
    return float(np.sum(np.abs(u - exact_fn(xc, T))) * dx)

def demo_burgers_riemann() -> None:
    shock_u0 = lambda x: np.where(x < 0.0, 1.0, 0.0)
    shock_ex = lambda x, t: np.where(x < 0.5 * t, 1.0, 0.0)
    rare_u0 = lambda x: np.where(x < 0.0, 0.0, 1.0)
    rare_ex = lambda x, t: np.where(
        x <= 0.0, 0.0, np.where(x < t, x / t, 1.0)
    )
    cases = [("Shock", shock_u0, shock_ex), ("Raref", rare_u0, rare_ex)]
    for name, u0f, exf in cases:
        e_god = solve_burgers_fvm(u0f, exf, "godunov")
        e_lf = solve_burgers_fvm(u0f, exf, "lf")
        print(f"Burgers {name:5s} L1: God={e_god:.4e}, LF={e_lf:.4e}")

def demo_nls_soliton() -> None:
    N, L = 512, 40.0
    dx = L / N
    x = np.linspace(-L / 2.0, L / 2.0, N, endpoint=False)
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    u = np.sqrt(2.0) / np.cosh(x) + 0.0j
    T, steps = 2.0, 400
    dt = T / steps
    lin_phase = np.exp(-1j * (k ** 2) * dt)

    def invariants(v: np.ndarray):
        mass = float(np.sum(np.abs(v) ** 2) * dx)
        vx = np.fft.ifft(1j * k * np.fft.fft(v))
        kin = 0.5 * np.abs(vx) ** 2
        pot = 0.25 * np.abs(v) ** 4
        return mass, float(np.sum(kin - pot) * dx)

    M0, E0 = invariants(u)
    for _ in range(steps):
        # Strang 二阶分裂: 半步非线性 + 整步频域色散 + 半步非线性
        u *= np.exp(0.5j * (np.abs(u) ** 2) * dt)
        u = np.fft.ifft(np.fft.fft(u) * lin_phase)
        u *= np.exp(0.5j * (np.abs(u) ** 2) * dt)
    M1, E1 = invariants(u)
    u_ex = (np.sqrt(2.0) / np.cosh(x)) * np.exp(1j * T)
    l2_err = float(np.sqrt(np.sum(np.abs(u - u_ex) ** 2) * dx))
    print(f"NLS T={T}: L2={l2_err:.3e}, M0={M0:.6f}, dM={abs(M1-M0):.2e}")
    print(f"  Energy: E0={E0:.6f}, dE={abs(E1-E0):.2e}")

if __name__ == "__main__":
    demo_burgers_riemann()
    demo_nls_soliton()
```

  **现象解读**：在 $N = 400$ 网格与 $T = 0.5$ 下，两种单调守恒格式均自动收敛至物理稀疏波而非膨胀激波；Godunov 格式凭借精确 Riemann 求解器大幅削减了数值粘性，激波 $L^1$ 误差为 $2.49 \times 10^{-3}$（Lax–Friedrichs 为 $1.55 \times 10^{-2}$），稀疏波误差为 $9.06 \times 10^{-3}$（Lax–Friedrichs 为 $3.21 \times 10^{-2}$）。在聚焦三次 NLS 孤子演化中，Strang 分裂步长法对线性酉群与非线性相位旋转分别精确保模，400 步后 $L^2$ 质量误差为 $2.71 \times 10^{-13}$（机器精度量级），能量漂移为 $1.77 \times 10^{-9}$（精确值 $M = 4, E = -2/3$），与解析孤子在终态的 $L^2$ 误差为 $7.53 \times 10^{-5}$。

——

> [!NOTE] 多维视角贯通：非线性 PDE 的三大广义解范式与跨卷流向
> | 方程原型 | 奇性机制 | 广义解与唯一性内核 | 后续章节 / 跨卷直供 |
| --- | --- | --- | --- |
| 守恒律 $u_t + f(u)_x = 0$ | 特征交汇激波 | Kruzhkov 熵不等式与 $L^1$ 收缩 | 卷十第 8 章 FVM / TVD 格式 |
| HJ 方程 $u_t + H(x, Du) = 0$ | 焦散折角 | Crandall–Lions 粘性比较原理 | 卷七第 3 章 HJB 控制 · 卷十第 14 章 |
| 色散 NLS / KdV | 色散 vs 聚焦 | Strichartz $L^q_t L^r_x$ 与 Duhamel | 第 18 章微局部传播 · 卷十谱法 |
| 3D Navier–Stokes | 涡旋拉伸 | Leray–Hopf 能量不等式（超临界） | 卷十流体计算 · 公开正则难题 |

## 本章习题

1. **17.1** **[基础]**
    考察无粘 Burgers 方程 $u_t + (\frac{1}{2}u^2)_x = 0$。利用定理 17.1 分别计算以下两个光滑初值的精确梯度爆破时间 $T^*$ 及爆破对应的特征线出发位置 $x_0^*$：(a) $u_0(x) = (1 + x^2)^{-1}$；(b) $u_0(x) = -\arctan x$。
2. **17.2** **[基础]**
    写出无粘 Burgers 方程对任意常值 Riemann 初值 $u_0(x) = u_L\,\mathbf{1}_{x < 0} + u_R\,\mathbf{1}_{x > 0}$（$u_L, u_R \in \mathbb{R}$）的唯一 Kruzhkov 熵解（分 $u_L > u_R$ 与 $u_L \le u_R$ 两种情形）。选取二次凸熵 $\eta(u) = \frac{1}{2}u^2$ 与熵流 $q(u) = \frac{1}{3}u^3$，直接验证在 Lax 激波情形（$u_L > u_R$）下分布熵产生率满足严格的耗散不等式 $\partial_t \eta(u) + \partial_x q(u) = -\frac{1}{12}(u_L - u_R)^3 \delta(x - st) < 0$，而在稀疏波情形下恒为零。
3. **17.3** **[进阶]**
    考虑一维程函方程 $|u'(x)| - 1 = 0$ 于区间 $(-1, 1)$ 上，配边值 $u(-1) = u(1) = 0$。严格依据 Crandall–Lions 粘性解定义（定义 17.7）证明：
    (a) 帐篷函数 $u_1(x) = 1 - |x|$ 是该边值问题的粘性解；
    (b) 倒尖角函数 $u_2(x) = |x| - 1$ 是粘性子解，但在 $x_0 = 0$ 处**违反**粘性超解条件，从而被粘性框架唯一淘汰。
4. **17.4** **[进阶]**
    对二次哈密顿量 $H(p) = \frac{1}{2}|p|^2$ 对应的 Hamilton–Jacobi 方程 $u_t + \frac{1}{2}|Du|^2 = 0,\; u(x,0) = g(x)$（$g \in \operatorname{Lip}(\mathbb{R}^n)$），其 Hopf–Lax 公式为 $u(x, t) = \inf_{y \in \mathbb{R}^n}\bigl\{g(y) + \frac{|x-y|^2}{2t}\bigr\}$。
    (a) 直接证明其满足半群性质 $u(x, t + s) = \inf_{z \in \mathbb{R}^n}\bigl\{u(z, t) + \frac{|x-z|^2}{2s}\bigr\}$（$\forall t, s > 0$）；
    (b) 显式计算一维初值 $g(x) = |x|$ 对应的粘性解 $u(x, t)$，并检验 $u_x(x, t)$ 恰是无粘 Burgers 方程对应初值 $\operatorname{sgn}(x)$ 的物理稀疏波。
5. **17.5** **[挑战]**
    （**聚焦三次 NLS 的维里恒等式与 Glassey 有限时间爆破**）设 $n \ge 2$，$u \in C^1\bigl([0, T); \mathcal{S}(\mathbb{R}^n)\bigr)$ 是聚焦三次 NLS 方程 $i u_t + \Delta u + |u|^2 u = 0$ 的光滑速降解。定义空间二阶矩（方差）泛函 $V(t) \coloneqq \int_{\mathbb{R}^n} |x|^2 |u(x, t)|^2\,\mathrm{d} x$。
    (a) 严格推导**维里恒等式**（virial identity）：
    
$$
V'(t) = 4\operatorname{Im}\int_{\mathbb{R}^n} (x \cdot \nabla u)\,\overline{u}\,\mathrm{d} x, \qquad
      V''(t) = 16\, E[u] - 2(n - 2)\int_{\mathbb{R}^n} |u|^4\,\mathrm{d} x,
$$

    其中 $E[u] = \frac{1}{2}\int_{\mathbb{R}^n} |\nabla u|^2\,\mathrm{d} x - \frac{1}{4}\int_{\mathbb{R}^n} |u|^4\,\mathrm{d} x$；
    (b) 由此证明 **Glassey 爆破定理**：凡满足初值能量 $E[u_0] < 0$（且 $n \ge 2$）的速降初值，不存在全局光滑解 $u \in C^1([0, \infty); \mathcal{S}(\mathbb{R}^n))$。
6. **17.6** **[编程]**
    编写自包含 Python（NumPy）数值脚本完成两项实验：(a) 在周期区间 $[-1, 1)$ 上用 Godunov 守恒格式求解无粘 Burgers 方程的两组邻近初值 $u_0(x) = -\sin(\pi x)$ 与 $v_0(x) = -\sin(\pi x) + 0.25\sin(2\pi x)$，演进至同时越过二者梯度爆破时刻 $T^*_u = 1/\pi$ 与 $T^*_v = 4/(3\pi)$ 的终态 $T = 0.6$，数值检验这两组解的 $L^1$ 距离严格减小 $\|u(T) - v(T)\|_{L^1} < \|u_0 - v_0\|_{L^1}$；(b) 用 Strang 分裂步长 Fourier 法模拟一维聚焦三次 NLS 两个相向运动的孤子 $u_0(x) = \sqrt{2}\operatorname{sech}(x+5)e^{ix} + \sqrt{2}\operatorname{sech}(x-5)e^{-ix}$ 在 $t \in [0, 5]$ 内的近似弹性碰撞过程，同时监测碰撞前后及演化全程的质量 $M[u]$ 与哈密顿能量 $E[u]$ 偏差。
