# 第 4 章 理想与粘性流体：Euler/Navier–Stokes 方程、涡量与 Onsager 猜想

> [!TIP] 保体积微分同胚群测地流、涡度拉伸与湍流耗散奇性
> 在卷三第 20 章中，我们通过抛物标度不变性、Leray–Hopf 弱解能量不等式与 Ladyzhenskaya–Prodi–Serrin 临界判准剖析了三维不可压 Navier–Stokes 方程的超临界结构，并借助平均双线性算子的有限时间爆破说明：仅依赖能量守恒律与抽象谐波分析估计不足以排除流体奇性。本章在此基础上补齐不可压流体力学的几何、物理与非线性分析全貌。在无粘极限侧，理想 Euler 方程不仅可通过涡量输运与 Biot–Savart 卷积刻画二维整体适定性（Yudovich 定理）与三维涡度拉伸爆破门槛（Beale–Kato–Majda 判准），而且在几何上正是保体积微分同胚群 $\mathrm{SDiff}(M)$ 上配备右不变 $L^2$ 度量的测地流（Arnold 定理），其二维环面截面上普遍存在的负曲率揭示了流体轨道对初值扰动的指数敏感性。引入粘性后，无滑移边界条件在壁面激发涡量通量，使 $\nu \to 0^+$ 成为高度奇异摄动问题：低雷诺数由 Stokes 最小耗散原理与 Oseen 修正主导，高雷诺数则呈现 Prandtl 边界层、逆压分离与 Kato 极薄耗散层判准，而脱离壁面的剪切层演化为具 Hadamard 不适定性的 Kelvin–Helmholtz 涡片。最终，在充分发展湍流的零粘性耗散反常背景下，Kolmogorov 标度律与精确的 $4/5$ 律自然指向 Onsager 猜想——恒等能量守恒与异常耗散之间的临界 Hölder 指数恰为 $\alpha = 1/3$，分别由 Constantin–E–Titi 交换子估计与 De Lellis–Székelyhidi–Isett 凸积分方法从刚性与柔性两侧完整闭合。

## 4.1 不可压 Euler 方程、涡量动力学与 Arnold 几何

设 $\Omega \subseteq {\mathbb{R}}^d$（$d \in \{2, 3\}$）为全空间 ${\mathbb{R}}^d$、周期环面 ${\mathbb{T}}^d \coloneqq ({\mathbb{R}} / 2\pi{\mathbb{Z}})^d$ 或具有光滑边界 $\partial\Omega$ 的有界区域，常密度归一化为 $\rho \equiv 1$，保守体积力吸收进压力场 $p$ 中。

> [!NOTE] 定义 4.1（不可压 Euler 方程与 Leray–Helmholtz 投影）
> **不可压 Euler 方程**（incompressible Euler equations）刻画无粘均质流体的速度场 $u(x, t) \in {\mathbb{R}}^d$ 与标量压力场 $p(x, t) \in {\mathbb{R}}$ 的演化：
>
> $$
> \partial_t u + (u \cdot \nabla) u = -\nabla p, \qquad \operatorname{div} u = 0, \qquad u|_{t=0} = u_0. \tag{4.1}
> $$
>
>   若 $\partial\Omega \neq \emptyset$，配以无穿透滑移边界条件 $u \cdot n|_{\partial\Omega} = 0$（$n$ 为外单位法向量）。记无散空间 $L^2_\sigma(\Omega) \coloneqq \overline{\{v \in C_c^\infty(\Omega; {\mathbb{R}}^d) : \operatorname{div} v = 0\}}^{L^2(\Omega)}$ 与梯度空间 $G(\Omega) \coloneqq \{\nabla q \in L^2(\Omega; {\mathbb{R}}^d) : q \in H^1_{\mathrm{loc}}(\Omega)\}$。由 Helmholtz–Hodge 正交分解 $L^2(\Omega; {\mathbb{R}}^d) = L^2_\sigma(\Omega) \oplus G(\Omega)$，正交投影算子 ${\mathbb{P}} : L^2(\Omega; {\mathbb{R}}^d) \to L^2_\sigma(\Omega)$ 称为 **Leray–Helmholtz 投影**（Leray–Helmholtz projection）。

在 ${\mathbb{R}}^d$ 或 ${\mathbb{T}}^d$ 上，${\mathbb{P}}$ 是零阶 Fourier 乘子：对非零波矢 $\xi$，

$$
(\widehat{{\mathbb{P}} v})_j(\xi) = \left(\delta_{jk} - \frac{\xi_j \xi_k}{|\xi|^2}\right)\widehat{v}_k(\xi), \qquad j = 1, \dots, d. \tag{4.2}
$$

将 ${\mathbb{P}}$ 作用在 (4.1) 上可消去压力项，得到投影形式 $\partial_t u + {\mathbb{P}}\bigl((u \cdot \nabla) u\bigr) = 0$；反之对 (4.1) 取散度，压力满足椭圆方程 $-\Delta p = \partial_i u_j \partial_j u_i = \operatorname{tr}\bigl((\nabla u)^2\bigr)$，体现压力作为维持 $\operatorname{div} u = 0$ 瞬时约束的 Lagrange 乘子角色。对光滑衰减解，将 (4.1) 与 $u$ 作 $L^2$ 内积，因 $\int_\Omega \bigl((u \cdot \nabla) u\bigr) \cdot u\,\mathrm{d} x = \frac{1}{2}\int_\Omega u \cdot \nabla(|u|^2)\,\mathrm{d} x = 0$，故总动能 $E(t) \coloneqq \frac{1}{2}\int_\Omega |u(x, t)|^2\,\mathrm{d} x$ 严格守恒。描述流体旋转结构的核心量是 **涡量**（vorticity）：三维情形 $\omega \coloneqq \operatorname{curl} u = \nabla \times u$；二维情形取标量涡量 $\omega \coloneqq \partial_1 u_2 - \partial_2 u_1$。

> [!IMPORTANT] 定理 4.2（涡量方程、Kelvin 环量定理与 Biot–Savart 公式）
> 设 $(u, p)$ 为 (4.1) 的光滑解，$X_t$ 为速度场 $u$ 生成的流映射（$\partial_t X_t(a) = u(X_t(a), t)$，$X_0(a) = a$）。
>
> 1. **涡量动力学**：在 $d = 3$ 时涡量满足
>
> $$
> \partial_t \omega + (u \cdot \nabla)\omega = (\omega \cdot \nabla) u, \tag{4.3}
> $$
>
>     右端为 **涡度拉伸项**（vortex stretching term），且 $\frac{1}{2}\frac{D|\omega|^2}{Dt} = \omega \cdot S\omega$（应变率张量 $S_{ij} \coloneqq \frac{1}{2}(\partial_i u_j + \partial_j u_i)$）。在 $d = 2$ 时拉伸项恒为零，标量涡量满足纯输运方程
>
> $$
> \partial_t \omega + (u \cdot \nabla)\omega = 0, \qquad \omega(X_t(a), t) = \omega_0(a), \tag{4.4}
> $$
>
>     从而对任意使积分收敛的 Borel 函数 $\Phi$，**Casimir 不变量**（Casimir invariant）$\int_\Omega \Phi(\omega)\,\mathrm{d} x$ 守恒；特别地，一切 $\|\omega(t)\|_{L^p}$（$1 \le p \le \infty$）与 **拟能**（enstrophy）$Z(t) \coloneqq \frac{1}{2}\int_\Omega |\omega(x, t)|^2\,\mathrm{d} x$ 均守恒。
> 2. **Kelvin 环量定理**：对任意光滑闭合曲线 $C_0 \subset \Omega$ 及其随流物质回路 $C(t) \coloneqq X_t(C_0)$，环量 $\Gamma(t) \coloneqq \oint_{C(t)} u(\cdot, t) \cdot \mathrm{d} x$ 满足 $\frac{\mathrm{d}}{\mathrm{d} t}\Gamma(t) = 0$。
> 3. **Biot–Savart 卷积恢复**：设 $\Omega = {\mathbb{R}}^d$ 且 $u$ 在无穷远趋于零、$\omega$ 适当衰减，记 $x^\perp \coloneqq (-x_2, x_1)$ 与 $\nabla^\perp \coloneqq (\partial_2, -\partial_1)$，则 $u = K_d * \omega$（带边界时还须考虑无散无旋的修正场）：
>
> $$
> \begin{align*}
> u(x, t) &= \frac{1}{4\pi}\int_{{\mathbb{R}}^3} \frac{\omega(y, t) \times (x - y)}{|x - y|^3}\,\mathrm{d} y && (d = 3), \tag{4.5} \\
>       u(x, t) &= \frac{1}{2\pi}\int_{{\mathbb{R}}^2} \frac{(x - y)^\perp}{|x - y|^2}\,\omega(y, t)\,\mathrm{d} y = \nabla^\perp \psi && (d = 2), \tag{4.6}
> \end{align*}
> $$
>
>     其中二维 **流函数**（stream function）$\psi(x, t) \coloneqq -\frac{1}{2\pi}\int_{{\mathbb{R}}^2} \ln|x - y|\,\omega(y, t)\,\mathrm{d} y$ 满足 $-\Delta\psi = \omega$。

**证明.** (1) 利用 $(u \cdot \nabla) u = \omega \times u + \frac{1}{2}\nabla|u|^2$ 将 (4.1) 写为 Lamb 形式 $\partial_t u + \omega \times u = -\nabla\bigl(p + \frac{1}{2}|u|^2\bigr)$。两端取旋度并利用 $\operatorname{curl}\nabla = 0$、$\operatorname{div} u = \operatorname{div}\omega = 0$ 及 $\operatorname{curl}(\omega \times u) = (u \cdot \nabla)\omega - (\omega \cdot \nabla) u$ 即得 (4.3)；与 $\omega$ 点乘并利用 $\omega_i \omega_j$ 对称性挑出 $S$。二维情形 $(\omega \cdot \nabla) u = \omega \partial_3 u = 0$，且 $\operatorname{div} u = 0$ 蕴含 $\det DX_t \equiv 1$，变量替换即证 Casimir 守恒。
  (2) 参数化 $C_0$ 为 $s \mapsto \gamma_0(s)$（$s \in [0, 1]$ 周期），则 $\gamma(s, t) = X_t(\gamma_0(s))$ 满足 $\partial_t\gamma = u(\gamma, t)$ 与 $\partial_t\partial_s\gamma = (\partial_s\gamma \cdot \nabla) u$。微分环量并代入 (4.1)：

$$
\frac{\mathrm{d} \Gamma}{\mathrm{d} t} = \int_0^1 \Bigl[\bigl(\partial_t u + (u \cdot \nabla) u\bigr) \cdot \partial_s\gamma + u \cdot \bigl((\partial_s\gamma \cdot \nabla) u\bigr)\Bigr]\,\mathrm{d} s
    = \int_0^1 \partial_s\!\left(\frac{1}{2}|u|^2 - p\right)\mathrm{d} s = 0.
$$

  (3) 三维情形取向量势 $A(x) = \frac{1}{4\pi}\int_{{\mathbb{R}}^3}\frac{\omega(y)}{|x - y|}\,\mathrm{d} y$，因 $\operatorname{div}\omega = 0$ 故 $\operatorname{div} A = 0$ 且 $\operatorname{curl}(\operatorname{curl} A) = -\Delta A = \omega$，取旋度即得 (4.5)。二维情形由 $-\Delta\bigl(-\frac{1}{2\pi}\ln|x|\bigr) = \delta_0$ 得 $-\Delta\psi = \omega$，作用 $\nabla^\perp = (\partial_2, -\partial_1)$ 即得 (4.6)。 $\blacksquare$

#### 例 4.3（二维 $N$-点涡系统的正则 Hamilton 结构）

  考虑奇异涡量分布 $\omega(x, t) = \sum_{j=1}^N \Gamma_j \delta(x - x_j(t))$（常数环量 $\Gamma_j \neq 0$）。除去自诱导奇异项后，由 (4.6) 得平流方程

$$
\dot{x}_j = \frac{1}{2\pi}\sum_{k \neq j} \Gamma_k \frac{(x_j - x_k)^\perp}{|x_j - x_k|^2}, \qquad j = 1, \dots, N. \tag{4.7}
$$

  定义 Kirchhoff–Routh Hamilton 量 $H(x_1, \dots, x_N) \coloneqq -\frac{1}{2\pi}\sum_{1 \le j < k \le N} \Gamma_j \Gamma_k \ln|x_j - x_k|$。记 $x_j = (q_j, p_j)$，直接求偏导得 $\Gamma_j \dot{q}_j = \partial_{p_j} H$、$\Gamma_j \dot{p}_j = -\partial_{q_j} H$，即 ${\mathbb{R}}^{2N}$ 上配备辛形式 $\varpi = \sum_{j=1}^N \Gamma_j\,\mathrm{d} q_j \wedge \mathrm{d} p_j$ 的 Hamilton 系统。平移与旋转对称性给出线冲量 $P = \sum_j \Gamma_j x_j$ 与角冲量 $I = \sum_j \Gamma_j |x_j|^2$ 守恒（详证见习题 4.1），故 $N \le 3$ 完全可积而 $N \ge 4$ 一般呈现非可积混沌。

二维涡量方程缺少拉伸项，保证 $\|\omega(t)\|_{L^\infty}$ 先验守恒，由此建立二维弱解整体适定性；三维涡度拉伸机制则导致潜在有限时间奇性，其唯一门槛由 Beale–Kato–Majda 判准刻画。

> [!IMPORTANT] 定理 4.4（二维 Yudovich 整体唯一性定理）
> 设 $\omega_0 \in L^1({\mathbb{R}}^2) \cap L^\infty({\mathbb{R}}^2)$，则二维不可压 Euler 方程存在唯一的整体弱解 $(u, \omega)$，满足 $\omega \in L^\infty({\mathbb{R}}_+; L^1({\mathbb{R}}^2) \cap L^\infty({\mathbb{R}}^2))$ 且 $u = K_2 * \omega$。

**证明.** 存在性由初值磨光光滑解列取弱星极限并借助 $\|\omega(t)\|_{L^p} = \|\omega_0\|_{L^p}$（$1 \le p \le \infty$）获证，下证核心先验估计与唯一性。

  **第一步：Calderón–Zygmund 线增长界与对数 Lipschitz 模**。因 $\nabla u = \nabla K_2 * \omega$ 是零阶 Calderón–Zygmund 奇异积分算子，Marcinkiewicz 插值定理给出绝对常数 $C > 0$ 使

$$
\|\nabla u(t)\|_{L^p({\mathbb{R}}^2)} \le C p \|\omega(t)\|_{L^p({\mathbb{R}}^2)} \le C p M_0, \qquad 2 \le p < \infty, \tag{4.8}
$$

  其中 $M_0 \coloneqq \|\omega_0\|_{L^1} + \|\omega_0\|_{L^\infty}$。将 $u(x) - u(y) = \int_{{\mathbb{R}}^2}\bigl(K_2(x - z) - K_2(y - z)\bigr)\omega(z)\,\mathrm{d} z$ 按 $|x - z| \le 2r$、$2r < |x - z| \le 1$ 与 $|x - z| > 1$（$r \coloneqq |x - y| \ll 1$）分三段估计：近场由 $|K_2(z)| \lesssim |z|^{-1}$ 得 $O(r\|\omega\|_{L^\infty})$，中场由 $|\nabla K_2(z)| \lesssim |z|^{-2}$ 得 $O(r\ln(r^{-1})\|\omega\|_{L^\infty})$，远场由 $\|\omega\|_{L^1}$ 控为 $O(r\|\omega\|_{L^1})$，于是 $u$ 满足 **对数 Lipschitz 估计**（log-Lipschitz estimate）$|u(x, t) - u(y, t)| \le C M_0 |x - y|(1 + \ln_+|x - y|^{-1})$。因 $\int_0^\delta \frac{\mathrm{d} r}{r(1 + \ln r^{-1})} = \infty$，Osgood 定理保证唯一保测流映射 $X_t$ 满足 $\omega(\cdot, t) = \omega_0 \circ X_t^{-1}$。

  **第二步：$L^2$ 能量差与唯一性**。设 $(u_1, p_1), (u_2, p_2)$ 同初值 $\omega_0$，记 $w \coloneqq u_1 - u_2$。由涡量方程得 $\omega_1 - \omega_2 = -\operatorname{div}\int_0^t (u_1\omega_1 - u_2\omega_2)\,\mathrm{d} s$，其中 $u_i\omega_i \in L^\infty({\mathbb{R}}_+; L^2)$，故 $w = K_2 * (\omega_1 - \omega_2)$ 是该积分的零阶 Calderón–Zygmund 变换，从而 $w \in L^\infty_{\mathrm{loc}}({\mathbb{R}}_+; L^2 \cap L^\infty)$。两方程相减与 $w$ 作内积，由 $\operatorname{div} w = 0$、Hölder 与插值不等式及 (4.8)，对任意 $p \ge 2$：

$$
\begin{aligned}
\frac{1}{2}\frac{\mathrm{d}}{\mathrm{d} t}\|w\|_{L^2}^2 &= -\int_{{\mathbb{R}}^2} \bigl((w \cdot \nabla) u_1\bigr) \cdot w\,\mathrm{d} x \le \|\nabla u_1\|_{L^p}\,\|w\|_{L^{2p/(p-1)}}^2 \\
    &\le C p M_0 \|w\|_{L^\infty}^{2/p}\,\|w\|_{L^2}^{2 - 2/p}.
\end{aligned}
$$

  记 $y(t) \coloneqq \|w(t)\|_{L^2}^2$，在 $[0, T]$ 上 $\|w\|_{L^\infty} \le W$ 一致有界，得 $\dot{y}(t) \le C_1 p\, y(t)^{1 - 1/p}$（$C_1 \coloneqq 2 C M_0 \max(1, W)$）。结合 $y(0) = 0$ 积分即得 $y(t)^{1/p} \le C_1 t$，故 $y(t) \le (C_1 t)^p$ 对一切 $p \ge 2$ 成立。在 $t \in [0, (2 C_1)^{-1}]$ 上令 $p \to \infty$ 得 $y(t) \equiv 0$，逐段迭代即证全局唯一性。 $\blacksquare$

> [!IMPORTANT] 定理 4.5（三维 Beale–Kato–Majda（BKM）爆破判准）
> 设 $u_0 \in H^s({\mathbb{R}}^3)$（$s > 5/2$ 且 $\operatorname{div} u_0 = 0$），$u \in C([0, T); H^s({\mathbb{R}}^3))$ 为三维不可压 Euler 方程在有限区间 $[0, T)$ 上的解。则 $u$ 可在 $H^s$ 类中延拓越过时刻 $T$，当且仅当
>
> $$
> \int_0^{T} \|\omega(t)\|_{L^\infty({\mathbb{R}}^3)}\,\mathrm{d} t < \infty. \tag{4.9}
> $$
>
>   因此，若最大存在时间 $T^*$ 有限，则 $\int_0^{T^*} \|\omega(t)\|_{L^\infty({\mathbb{R}}^3)}\,\mathrm{d} t = \infty$。

**证明.** 若解可延拓越过 $T$，由 Sobolev 嵌入 $H^s({\mathbb{R}}^3) \hookrightarrow W^{1,\infty}({\mathbb{R}}^3)$（$s > 5/2$）立知必要性成立。下证充分性：设 $M \coloneqq \int_0^{T}\|\omega(t)\|_{L^\infty}\,\mathrm{d} t < \infty$。对三维涡量方程 (4.3) 与 $\omega$ 作内积并利用 $\|\nabla u\|_{L^2} = \|\omega\|_{L^2}$，得 $\frac{1}{2}\frac{\mathrm{d}}{\mathrm{d} t}\|\omega\|_{L^2}^2 \le \|\omega\|_{L^\infty}\|\omega\|_{L^2}^2$，由 Gronwall 引理得 $\|\omega(t)\|_{L^2} \le \|\omega_0\|_{L^2} e^M \eqqcolon C_0$。其次，以 $\Lambda^s \coloneqq (1 - \Delta)^{s/2}$ 作用在 (4.1) 上并与 $\Lambda^s u$ 作内积，借助 Kato–Ponce 交换子估计 $\|[\Lambda^s, u \cdot \nabla] u\|_{L^2} \le C_s \|\nabla u\|_{L^\infty}\|u\|_{H^s}$，得

$$
\frac{\mathrm{d}}{\mathrm{d} t}\|u(t)\|_{H^s} \le C_s \|\nabla u(t)\|_{L^\infty}\,\|u(t)\|_{H^s}. \tag{4.10}
$$

  关键一步是将 $\nabla u$ 按 Littlewood–Paley 频率块分为低频（$|\xi| \le 1$）、中频（$1 < |\xi| \le 2^N$）与高频（$|\xi| > 2^N$）三段：低频由 Bernstein 不等式控为 $\lesssim \|\omega\|_{L^2}$；中频 $N$ 个壳层由 Calderón–Zygmund 有界性控为 $\lesssim N \|\omega\|_{L^\infty}$；高频因 $s > 5/2$ 控为 $\lesssim 2^{-N(s - 5/2)}\|u\|_{H^s}$。选取 $N \ge 1$ 使 $2^{N(s - 5/2)} \asymp 1 + \|u\|_{H^s} / \max(1, \|\omega\|_{L^\infty})$，得 BKM 对数 Sobolev 不等式

$$
\|\nabla u\|_{L^\infty} \le C\Bigl(1 + \|\omega\|_{L^2} + \|\omega\|_{L^\infty}\bigl(1 + \ln_+\|u\|_{H^s}\bigr)\Bigr). \tag{4.11}
$$

  将 (4.11) 代入 (4.10)，记 $Y(t) \coloneqq \ln\bigl(e + \|u(t)\|_{H^s}\bigr) \ge 1$ 并用 $\|\omega(t)\|_{L^2} \le C_0$，得 $\dot{Y}(t) \le C'\bigl(1 + \|\omega(t)\|_{L^\infty}\bigr) Y(t)$。再次应用 Gronwall 引理即得双重指数界 $\|u(t)\|_{H^s} \le \bigl(e + \|u_0\|_{H^s}\bigr)^{\exp(C'(T + M))} < \infty$，由局部适定性，解可延拓越过 $T$。 $\blacksquare$

从微分几何视角看，理想不可压流体与刚体自由转动同源，皆为 Lie 群上单边不变黎曼度量的测地流。

> [!IMPORTANT] 定理 4.6（Arnold 测地流定理与 ${\mathbb{T}}^2$ 负截面曲率）
> 设 $(M, g)$ 为紧致定向黎曼流形，$G \coloneqq \mathrm{SDiff}(M)$ 为保体积微分同胚群，其 Lie 代数 ${\mathfrak{g}} = \mathfrak{X}_\sigma(M)$ 为与 $\partial M$ 相切的无散向量场空间。在 $G$ 上赋予由恒等元处内积 $\langle u, v \rangle \coloneqq \int_M g(u, v)\,\mathrm{d}\mu$ 右平移生成的右不变黎曼度量。
>
> 1. **测地流等价性**：流映射曲线 $\eta(t) \in \mathrm{SDiff}(M)$ 为该度量的测地线，当且仅当欧拉速度场 $u(t) \coloneqq \dot{\eta}(t) \circ \eta(t)^{-1}$ 满足不可压 Euler 方程 $\partial_t u + {\mathbb{P}}\bigl((u \cdot \nabla) u\bigr) = 0$。
> 2. **截面曲率公式**：记向量场括号 $[u, v] \coloneqq (u \cdot \nabla) v - (v \cdot \nabla) u$，定义双线性算子 $B : {\mathfrak{g}} \times {\mathfrak{g}} \to {\mathfrak{g}}$ 使 $\langle B(u, v), w \rangle = \langle [v, w], u \rangle$。对标准正交对 $u, v \in {\mathfrak{g}}$，令 $\alpha \coloneqq \frac{1}{2}[u, v]$、$\delta \coloneqq \frac{1}{2}\bigl(B(u, v) + B(v, u)\bigr)$、$\beta \coloneqq \frac{1}{2}\bigl(B(u, v) - B(v, u)\bigr)$，则截面曲率为
>
> $$
> K(u, v) = \|\delta\|^2 + 2\langle \alpha, \beta \rangle - 3\|\alpha\|^2 - \langle B(u, u), B(v, v) \rangle. \tag{4.12}
> $$
> 3. **二维环面 ${\mathbb{T}}^2$ 负曲率显式计算**：取 $M = {\mathbb{T}}^2 = ({\mathbb{R}}/2\pi{\mathbb{Z}})^2$ 配归一化测度 $\mathrm{d}\mu = (4\pi^2)^{-1}\mathrm{d} x$。对非零整波矢 $k, l \in {\mathbb{Z}}^2 \setminus \{0\}$（$k \times l \coloneqq k_1 l_2 - k_2 l_1 \neq 0$），单模正弦定常流 $\xi_k(x) \coloneqq -\sqrt{2}\sin(k \cdot x)\frac{k^\perp}{|k|}$ 与 $\xi_l$ 张成平面的截面曲率严格为负：
>
> $$
> K(\xi_k, \xi_l) = -\frac{(k \times l)^4}{2 |k|^2 |l|^2}\left(\frac{1}{|k + l|^2} + \frac{1}{|k - l|^2}\right) < 0. \tag{4.13}
> $$
>
>     更一般地，对任意与 $\xi_k$ 线性无关的零均值无散场 $v$，二者所张平面满足 $K(\xi_k, v) \le 0$，等号当且仅当 $v$ 处处平行于 $k^\perp$。

**证明.** (1) 考察作用量 $\mathcal{E}[\eta] \coloneqq \frac{1}{2}\int_0^T \langle u, u \rangle\,\mathrm{d} t$。对固端变分 $\delta\eta = w \circ \eta$（$w \in \mathfrak{X}_\sigma(M)$，$w(0) = w(T) = 0$），对 $\dot{\eta} = u \circ \eta$ 变分得 $\delta u = \partial_t w + [u, w]$。分部积分给出 $\delta \mathcal{E} = \int_0^T \langle -\partial_t u + B(u, u),\, w \rangle\,\mathrm{d} t$。由 $\operatorname{div} u = \operatorname{div} w = 0$ 分部积分：

$$
\begin{aligned}
\langle B(u, u), w \rangle &= \int_M u \cdot \bigl((u \cdot \nabla) w - (w \cdot \nabla) u\bigr)\,\mathrm{d}\mu \\
    &= -\int_M \bigl((u \cdot \nabla) u\bigr) \cdot w\,\mathrm{d}\mu - \frac{1}{2}\int_M w \cdot \nabla|u|^2\,\mathrm{d}\mu = -\bigl\langle {\mathbb{P}}\bigl((u \cdot \nabla) u\bigr),\, w \bigr\rangle.
\end{aligned}
$$

  故 $B(u, u) = -{\mathbb{P}}\bigl((u \cdot \nabla) u\bigr)$，驻点条件 $\delta\mathcal{E} = 0$ 即 Euler 方程。
  (2) 对右不变场 $u^R, v^R, w^R$，左作用复合给出 $[u^R, v^R]|_{\mathrm{id}} = [u, v]$。因内积在 $G$ 上为常值，Koszul 公式化简为 $\nabla_{u^R} v^R = \frac{1}{2}\bigl([u, v] - B(u, v) - B(v, u)\bigr) = \alpha - \delta$，且 $\nabla_{u^R} u^R = -B(u, u)$。代入 $R(u, v)v = \nabla_u\nabla_v v - \nabla_v\nabla_u v - \nabla_{[u, v]} v$，由度量相容性得 $\langle\nabla_u\nabla_v v, u\rangle = -\langle B(v, v), B(u, u)\rangle$、$-\langle\nabla_v\nabla_u v, u\rangle = \|\delta\|^2 - \|\alpha\|^2$ 及 $-\langle\nabla_{[u,v]}v, u\rangle = 2\langle\alpha,\beta\rangle - 2\|\alpha\|^2$，相加即得 (4.12)。
  (3) 取复化基 $e_k(x) \coloneqq i\frac{k^\perp}{|k|}e^{i k \cdot x}$（满足 $\overline{e_k} = e_{-k}$ 与实配对 $(e_k, e_m) = \delta_{k+m,0}$），当 $k + l \neq 0$ 时算得 $[e_k, e_l] = -\frac{(k \times l)|k + l|}{|k||l|} e_{k+l}$ 与 $B(e_k, e_l) = -\frac{(k \times l)|k|}{|l||k + l|} e_{k+l}$。由 $B(\xi_k, \xi_k) = B(\xi_l, \xi_l) = 0$ 代入 (4.12)，$\pm(k+l)$ 与 $\pm(k-l)$ 模态中正比于 $k \cdot l$ 的项异号相消（完整推导见习题 4.3），得 (4.13)（未归一化面积 $S = 4\pi^2$ 时曲率整体乘 $S^{-1}$）。 $\blacksquare$

#### 例 4.7（Lagrangian 混沌与中长期天气预报可预测性极限）

  由 Jacobi 方程 $\frac{D^2 J}{Dt^2} + R(J, \dot{\eta})\dot{\eta} = 0$，相邻测地线沿负曲率方向的偏差约按 $e^{\sqrt{-K}\,t}$ 指数放大。在 (4.13) 中取正交大尺度模态 $k = (1, 0)$ 与 $l = (0, 1)$，归一化环面上 $K(\xi_k, \xi_l) = -\frac{1}{2}$；换算到半径 $R_E \approx 6.4 \times 10^6\,\mathrm{m}$、特征风速 $U \approx 20\,\mathrm{m/s}$ 的准二维大气环流，特征 $e$-折误差放大时间 $\tau \sim R_E\,(-K)^{-1/2} / U \approx 5$ 天，误差每月约放大 $10^{2.5}$ 倍。要将确定性预报窗口延长两个月，初始观测精度须提高约 $10^5$ 倍。尽管 $\mathrm{SDiff}({\mathbb{T}}^2)$ 的多模叠加切平面中偶有正曲率方向，但绝大多数切方向均严格负曲率，这为流体 Lagrangian 混沌与大气可预测性极限提供了几何刻画。

## 4.2 Navier–Stokes 边界层与无粘极限

在牛顿流体中，应力张量 $\sigma_{ij} = -p\delta_{ij} + 2\nu S_{ij}$（归一化密度 $\rho \equiv 1$，运动粘性系数 $\nu > 0$）给出 **不可压 Navier–Stokes 方程**（incompressible Navier–Stokes equations）：

$$
\partial_t u + (u \cdot \nabla) u = -\nabla p + \nu \Delta u, \qquad \operatorname{div} u = 0, \qquad u|_{\partial\Omega} = 0. \tag{4.14}
$$

无量纲化后系统仅由 **雷诺数**（Reynolds number）$\mathrm{Re} \coloneqq UL / \nu$ 控制。与 Euler 方程的滑移条件 $u \cdot n|_{\partial\Omega} = 0$ 根本不同，粘性流体在静止固壁上满足 **无滑移边界条件**（no-slip boundary condition）$u|_{\partial\Omega} = 0$。将切向动量方程限制在平直固壁 $y = 0$ 上，因 $u_1 = u_2 = \partial_t u_1 = \partial_x^2 u_1 = 0$ 且 $\omega = \partial_x u_2 - \partial_y u_1$，立得 **壁面涡量通量关系**（wall vorticity flux）：

$$
-\nu \partial_y \omega\big|_{y=0} = \nu \partial_y^2 u_1\big|_{y=0} = \partial_x p\big|_{y=0}. \tag{4.15}
$$

只要固壁上存在切向压力梯度，壁面即持续向内部流场注入涡量，使 $\nu \to 0^+$ 成为最高阶导数退化且边界条件丢失的奇异摄动问题。

> [!IMPORTANT] 命题 4.8（Stokes 最小耗散定理、Stokes 悖论与 Oseen 修正）
> 当 $\mathrm{Re} \ll 1$ 时忽略惯性项得定常线性 **Stokes 方程**（Stokes equations）：
>
> $$
> -\nu \Delta u + \nabla p = 0, \qquad \operatorname{div} u = 0 \qquad (\text{于 } \Omega). \tag{4.16}
> $$
>
>
> 1. **最小耗散定理**：在光滑有界域 $\Omega \subset {\mathbb{R}}^d$ 上，给定相容边界速度 $g$（$\int_{\partial\Omega} g \cdot n\,\mathrm{d} S = 0$），在一切满足 $\operatorname{div} v = 0$ 与 $v|_{\partial\Omega} = g$ 的光滑场 $v$ 中，Stokes 解 $u$ 唯一严格极小化粘性耗散泛函 $\Phi[v] \coloneqq 2\nu \int_\Omega |S(v)|^2\,\mathrm{d} x$。
> 2. **维数分化与 Oseen 修正**：三维 Stokes 基本解（Stokeslet）$G_{ij}(x) = \frac{1}{8\pi\nu}\bigl(\frac{\delta_{ij}}{r} + \frac{x_i x_j}{r^3}\bigr)$ 按 $r^{-1}$ 衰减，给出半径 $a$ 球体绕流精确阻力（$\rho \equiv 1$ 下）$F = 6\pi\nu a U$；但二维基本解呈 $\ln r$ 发散，导致外域均匀来流与圆柱无滑移条件无法匹配（**Stokes 悖论**）。在远场 $r \gtrsim \nu / U$ 必须保留线性化对流项，化为 **Oseen 方程**（Oseen equations）$(U \cdot \nabla) u = -\nabla p + \nu \Delta u$，由此消除二维悖论并刻画非对称尾流。

**证明.** 仅证 (1)。任取容许场 $v = u + w$（$\operatorname{div} w = 0$，$w|_{\partial\Omega} = 0$），展开 $\Phi[u + w] = \Phi[u] + \Phi[w] + 4\nu\int_\Omega S_{ij}(u) S_{ij}(w)\,\mathrm{d} x$。由 $S(u)$ 对称性与 $\operatorname{div} u = 0$ 知 $2\partial_j S_{ij}(u) = \Delta u_i$，结合 (4.16) 与 $w|_{\partial\Omega} = 0$ 分部积分得交叉项

$$
2\nu\int_\Omega S_{ij}(u)\partial_j w_i\,\mathrm{d} x = -\nu\int_\Omega (\Delta u_i) w_i\,\mathrm{d} x = -\int_\Omega (\partial_i p) w_i\,\mathrm{d} x = \int_\Omega p(\operatorname{div} w)\,\mathrm{d} x = 0.
$$

  再经两次分部积分，利用 $\operatorname{div} w = 0$ 与 $w|_{\partial\Omega} = 0$ 得 $\Phi[w] = \nu\int_\Omega |\nabla w|^2\,\mathrm{d} x + \nu\int_\Omega (\partial_i w_j)(\partial_j w_i)\,\mathrm{d} x = \nu\int_\Omega |\nabla w|^2\,\mathrm{d} x \ge 0$，等号仅当 $w \equiv 0$ 时成立。 $\blacksquare$

当 $\mathrm{Re} \gg 1$（$\nu \to 0^+$）时，远离壁面的外流近似为无粘 Euler 流，而紧邻壁面 $y = 0$ 处切向速度须在极薄层内从外流速度 $U(x, t)$ 降至零。平衡惯性 $U^2 / L$ 与法向粘性扩散 $\nu U / \delta^2$，即得边界层厚度 $\delta \sim \sqrt{\nu L / U} = L\,\mathrm{Re}^{-1/2}$。

> [!IMPORTANT] 命题 4.9（Prandtl 边界层渐近匹配方程）
> 在上半平面 $\{y > 0\}$ 引入拉伸变量 $Y \coloneqq y / \sqrt{\nu}$ 及展开 $u_1 = u^{\mathrm{P}}(x, Y, t) + O(\sqrt{\nu})$、$u_2 = \sqrt{\nu}\,v^{\mathrm{P}}(x, Y, t) + O(\nu)$、$p = p^{\mathrm{P}}(x, Y, t) + O(\sqrt{\nu})$，代入 (4.14) 并令 $\nu \to 0^+$，在领头阶得到 $\partial_Y p^{\mathrm{P}} = 0$（由外流 Euler 方程 $-\partial_x p^{\mathrm{P}} = \partial_t U + U\partial_x U$ 决定）及 **Prandtl 边界层方程**（Prandtl boundary layer equations）：
>
> $$
> \partial_t u^{\mathrm{P}} + u^{\mathrm{P}}\partial_x u^{\mathrm{P}} + v^{\mathrm{P}}\partial_Y u^{\mathrm{P}} - \partial_Y^2 u^{\mathrm{P}} = \partial_t U + U \partial_x U, \qquad \partial_x u^{\mathrm{P}} + \partial_Y v^{\mathrm{P}} = 0, \tag{4.17}
> $$
>
>   配以边界与远场匹配条件 $u^{\mathrm{P}}|_{Y=0} = v^{\mathrm{P}}|_{Y=0} = 0$、$\lim_{Y \to \infty} u^{\mathrm{P}}(x, Y, t) = U(x, t)$。

#### 例 4.10（平板 Blasius 解、Falkner–Skan 族与边界层分离奇性）

  考察定常外流 $U(x) = U_0 (x / L)^m$ 掠过半无限平板 $\{x > 0, y = 0\}$，取 $\delta(x) = \sqrt{\nu x / U(x)}$、$\eta = y / \delta(x)$ 与流函数 $\psi(x, y) = U(x)\delta(x) f(\eta)$。将 $u^{\mathrm{P}} = U f'$ 与 $\sqrt{\nu}\,v^{\mathrm{P}} = -\partial_x\psi$ 代入定常 Prandtl 方程，含 $\partial_x\eta$ 的项相消，化为 **Falkner–Skan 方程**（Falkner–Skan equation）：

$$
f''' + \frac{m + 1}{2} f f'' + m\bigl(1 - (f')^2\bigr) = 0, \qquad f(0) = f'(0) = 0, \quad f'(\infty) = 1.
$$

  当 $m = 0$ 时退化为 **Blasius 方程** $f''' + \frac{1}{2} f f'' = 0$，存在唯一单调解，壁面切应力 $f''(0) \approx 0.3321$。当 $m < 0$（逆压梯度 $\partial_x p > 0$）时，由 (4.15) 注入壁面的反向涡量使 $f''(0)$ 于临界值 $m_c \approx -0.0904$ 处归零，触发回流与 **边界层分离**（boundary layer separation）：定常解在分离点处呈 Goldstein 平方根奇性，非定常解则可在有限时间内爆发 van Dommelen–Shen 奇性，二者均使 $|\partial_x u^{\mathrm{P}}| \to \infty$。在缺乏 Oleinik 单调性（$\partial_Y u^{\mathrm{P}} > 0$）的一般情形下，Prandtl 方程在 Sobolev 空间中强不适定（线性化具 $\sim e^{c\sqrt{|k|}t}$ 高频增长模态），构成由 Prandtl 展开直接证明无粘极限的根本障碍。

尽管 Prandtl 展开在 Sobolev 空间受阻，Kato 证明：判定 $L^2$ 强无粘极限是否成立，等价于检验厚度仅为 $O(\nu)$（远薄于 Prandtl 厚度 $O(\nu^{1/2})$）的极薄粘性子层内的耗散消失。

> [!IMPORTANT] 定理 4.11（Kato 无粘极限边界层耗散判准）
> 设 $\Omega \subset {\mathbb{R}}^d$（$d \in \{2, 3\}$）为光滑有界区域，$u^0 \in C([0, T]; H^m(\Omega))$（$m > d/2 + 1$）为光滑 Euler 解，$u^\nu$ 为带无滑移条件的 Navier–Stokes Leray–Hopf 弱解且 $\|u^\nu_0 - u^0_0\|_{L^2(\Omega)} \to 0$。对任意常数 $c > 0$，记边界带 $\Gamma_{c\nu} \coloneqq \{x \in \Omega : \dist(x, \partial\Omega) < c\nu\}$。则以下四款等价：
>
> 1. $\sup_{t \in [0, T]} \|u^\nu(t) - u^0(t)\|_{L^2(\Omega)} \to 0$（$\nu \to 0^+$）；
> 2. 对一切 $t \in [0, T]$，$u^\nu(t) \rightharpoonup u^0(t)$ 于 $L^2(\Omega)$ 弱收敛；
> 3. $\lim_{\nu \to 0^+} \nu \int_0^T \int_\Omega |\nabla u^\nu|^2\,\mathrm{d} x\,\mathrm{d} t = 0$；
> 4. $\lim_{\nu \to 0^+} \nu \int_0^T \int_{\Gamma_{c\nu}} |\nabla u^\nu|^2\,\mathrm{d} x\,\mathrm{d} t = 0$。

**证明.** $(1) \Rightarrow (2)$ 与 $(3) \Rightarrow (4)$ 显然。对 $(2) \Rightarrow (3)$，由弱收敛范数下半连续性、Euler 能量守恒与 Navier–Stokes 能量不等式（卷三第 20 章）：

$$
\frac{1}{2}\|u^0_0\|_{L^2}^2 + \limsup_{\nu \to 0^+}\nu\int_0^T \|\nabla u^\nu\|_{L^2}^2\,\mathrm{d} t
    \le \liminf_{\nu \to 0^+}\frac{1}{2}\|u^\nu(T)\|_{L^2}^2 + \limsup_{\nu \to 0^+}\nu\int_0^T \|\nabla u^\nu\|_{L^2}^2\,\mathrm{d} t
    \le \frac{1}{2}\|u^0_0\|_{L^2}^2,
$$

  立得 $\nu \int_0^T \|\nabla u^\nu\|_{L^2}^2\,\mathrm{d} t \to 0$。核心为 $(4) \Rightarrow (1)$：构造支集落于 $\Gamma_{c\nu}$ 的光滑无散边界层校正子 $v^\nu$ 满足 $v^\nu|_{\partial\Omega} = u^0|_{\partial\Omega}$ 及尺度界 $\|v^\nu\|_{L^2} + \nu\|\nabla v^\nu\|_{L^2} + \|\partial_t v^\nu\|_{L^2} \lesssim \nu^{1/2}$、$\|v^\nu\|_{L^\infty} + \|d\,\nabla v^\nu\|_{L^\infty} \lesssim 1$（$d(x) \coloneqq \dist(x, \partial\Omega)$）。则 $\phi^\nu \coloneqq u^0 - v^\nu \in H^1_0(\Omega)$ 为容许无散测试场。以 $\phi^\nu$ 测试 Navier–Stokes 方程，结合能量不等式与 Euler 能量守恒，记 $w^\nu \coloneqq u^\nu - u^0$ 得

$$
\frac{1}{2}\|w^\nu(t)\|_{L^2}^2 + \nu\int_0^t \|\nabla u^\nu\|_{L^2}^2\,\mathrm{d} s
    \le \frac{1}{2}\|u^\nu_0 - u^0_0\|_{L^2}^2 - \int_0^t \int_\Omega \bigl((w^\nu \cdot \nabla) u^0\bigr)\cdot w^\nu\,\mathrm{d} x\,\mathrm{d} s + R_\nu(t).
$$

  余项 $R_\nu(t)$ 中最临界的非线性边界层项由 $u^\nu|_{\partial\Omega} = 0$ 导出的 Hardy 不等式 $\|u^\nu / d\|_{L^2(\Gamma_{c\nu})} \le C\|\nabla u^\nu\|_{L^2(\Gamma_{c\nu})}$ 与 $\|u^\nu\|_{L^2(\Gamma_{c\nu})} \le c\nu \|u^\nu / d\|_{L^2(\Gamma_{c\nu})}$ 控制：

$$
\left|\int_{\Gamma_{c\nu}} \bigl((u^\nu \cdot \nabla) v^\nu\bigr)\cdot u^\nu\,\mathrm{d} x\right|
    \le \|d\,\nabla v^\nu\|_{L^\infty}\left\|\frac{u^\nu}{d}\right\|_{L^2(\Gamma_{c\nu})}\|u^\nu\|_{L^2(\Gamma_{c\nu})}
    \le C \nu \|\nabla u^\nu\|_{L^2(\Gamma_{c\nu})}^2.
$$

  其余各分项经 Cauchy–Schwarz 与上述尺度界均控为 $o(1) + C\bigl(\nu\int_0^t\|\nabla u^\nu\|_{L^2(\Gamma_{c\nu})}^2\,\mathrm{d} s\bigr)^{1/2}$（显式构造与逐项详证见习题 4.5）。结合假设 (4) 知 $\sup_{t \in [0, T]} |R_\nu(t)| \to 0$，由 $\|\nabla u^0\|_{L^\infty} \le C$ 与 Gronwall 引理即推得 (1)。 $\blacksquare$

当边界层从壁面分离并在零粘性极限下压缩为切向速度间断面时，形成二维 **涡片**（vortex sheet）：涡量集中为曲线 $\Sigma(t) = \{z(\alpha, t) \in {\mathbb{C}}\}$ 上的线测度 $\omega = \gamma(\alpha)\,\mathrm{d}\alpha|_{\Sigma(t)}$，其中 $\alpha$ 是随涡片两侧平均速度运动的物质标号，切向速度跃变为 $\gamma(\alpha)/|\partial_\alpha z(\alpha, t)|$。

> [!IMPORTANT] 命题 4.12（Birkhoff–Rott 涡片方程与 Kelvin–Helmholtz 不稳定性）
> 1. **Birkhoff–Rott 方程**：将 (4.6) 写成复速度形式 $u_1 - i u_2 = \frac{1}{2\pi i}\int \frac{\omega(w)}{z - w}\,\mathrm{d}^2 w$，在涡片 $\Sigma(t)$ 上取 Plemelj–Sokhotski 主值（上下极限均值），得 **Birkhoff–Rott 奇异积分方程**：
>
> $$
> \partial_t \overline{z(\alpha, t)} = \frac{1}{2\pi i}\,\mathrm{p.v.}\int \frac{\gamma(\alpha')}{z(\alpha, t) - z(\alpha', t)}\,\mathrm{d}\alpha'. \tag{4.18}
> $$
> 2. **Kelvin–Helmholtz 不稳定性**：设上下两层无粘流体沿自由界面 $z = \eta(x, t)$ 作水平剪切运动（上层密度 $\rho_1$、速度 $U_1$，下层 $\rho_2$、$U_2$，重力 $g \ge 0$，表面张力 $\sigma \ge 0$）。对微扰 $\eta(x, t) = \eta_0 e^{i(kx - \omega t)}$（$k > 0$）线性化得色散关系
>
> $$
> \omega = \frac{k(\rho_1 U_1 + \rho_2 U_2)}{\rho_1 + \rho_2}
>       \pm \sqrt{\frac{k g(\rho_2 - \rho_1) + \sigma k^3}{\rho_1 + \rho_2} - \frac{\rho_1 \rho_2 k^2 (U_1 - U_2)^2}{(\rho_1 + \rho_2)^2}}. \tag{4.19}
> $$
>
>     当 $\rho_1 = \rho_2$ 且 $g = \sigma = 0$ 时，$\operatorname{Im}\omega = \pm\frac{1}{2}|U_1 - U_2|\,k$，高频增长率 $\propto k$ 使无粘涡片在任意 Sobolev 空间 $H^s$ 中均呈 Hadamard 不适定性。

**证明.** 仅证 (2)。在上下两层取调和势扰动 $\phi_1 = A_1 e^{-kz} e^{i(kx - \omega t)}$（$z > 0$）与 $\phi_2 = A_2 e^{kz} e^{i(kx - \omega t)}$（$z < 0$）。线性化运动学条件 $\partial_t\eta + U_j\partial_x\eta = \partial_z\phi_j|_{z=0}$ 给出 $A_1 = \frac{i(\omega - k U_1)}{k}\eta_0$ 与 $A_2 = -\frac{i(\omega - k U_2)}{k}\eta_0$。界面压力平衡 $p_1 - p_2 = \sigma\partial_x^2\eta$ 结合线性化 Bernoulli 方程 $p_j = -\rho_j(\partial_t\phi_j + U_j\partial_x\phi_j + g\eta)$ 给出

$$
\rho_1\bigl(-i(\omega - k U_1) A_1 + g\eta_0\bigr) - \rho_2\bigl(-i(\omega - k U_2) A_2 + g\eta_0\bigr) = \sigma k^2 \eta_0.
$$

  代入 $A_1, A_2$ 消去 $\eta_0$ 得 $\rho_1(\omega - k U_1)^2 + \rho_2(\omega - k U_2)^2 = k g(\rho_2 - \rho_1) + \sigma k^3$，求根即得 (4.19)。当 $\rho_1 = \rho_2, g = \sigma = 0$ 且 $U_1 \neq U_2$ 时，振幅 $e^{-k^{1/2}}$ 的 $H^s$ 级微扰在任意短时间 $t > 0$ 内被因子 $e^{\frac{1}{2}|U_1 - U_2|kt}$ 放大至无穷大，证毕。 $\blacksquare$

表面张力 $\sigma > 0$（对 $k > k_c$）与粘性 $\nu > 0$（对 $k \gtrsim |U_1 - U_2| / \nu$）均提供紫外截断；而在纯无粘零表面张力极限下，即使实解析涡片也可能在有限时间内产生 Moore 曲率奇性并卷起。

## 4.3 湍流标度律与 Onsager 猜想凸积分

在极高雷诺数的三维充分发展湍流中，实验与数值共同揭示了 **异常耗散**（anomalous dissipation）：平均能量耗散率 $\varepsilon \coloneqq \nu \langle |\nabla u|^2 \rangle$ 在 $\nu \to 0^+$ 时趋于严格正的有限常数，能量由宏观注入尺度 $L$ 经非线性交互级串至 **Kolmogorov 耗散尺度**（Kolmogorov dissipation scale）$\eta \coloneqq (\nu^3 / \varepsilon)^{1/4}$ 后被粘性耗散。

> [!NOTE] 定义 4.13（Kolmogorov K41 标度律与二维双级串）
> 在三维均匀各向同性湍流的 **惯性区**（inertial range）$\eta \ll r \ll L$ 内，K41 理论假设纵向速度增量 $\delta_r u_\parallel(x) \coloneqq \bigl(u(x + r) - u(x)\bigr) \cdot \hat{r}$（$\hat{r} \coloneqq r / |r|$）的统计仅由 $r$ 与 $\varepsilon$ 决定。量纲分析预言 $S_p(r) \coloneqq \langle |\delta_r u_\parallel|^p \rangle \sim (\varepsilon r)^{p/3}$；二阶结构函数 $S_{LL}(r) \sim (\varepsilon r)^{2/3}$ 经 Fourier 变换给出 **Kolmogorov $k^{-5/3}$ 能谱**：
>
> $$
> E(k) = C_K \varepsilon^{2/3} k^{-5/3}, \qquad L^{-1} \ll k \ll \eta^{-1}. \tag{4.20}
> $$
>
>   在二维湍流中，因无粘流同时守恒 $E = \int_0^\infty E(k)\,\mathrm{d} k$ 与 $Z = \int_0^\infty k^2 E(k)\,\mathrm{d} k$，Fj\o rtoft 波数约束与尺度局部性等假设引出 Kraichnan–Batchelor **双级串**（dual cascade）：在注入波数 $k_f$ 以下发生 **能量逆级串**（$E(k) \sim \varepsilon^{2/3} k^{-5/3}$），在 $k_f$ 以上发生由拟能耗散率 $\chi \coloneqq \nu\langle |\nabla\omega|^2 \rangle$ 主导的 **拟能正级串**（$E(k) \sim \chi^{2/3} k^{-3}$）。

虽然 K41 对高阶结构函数的预言存在间歇性偏离，但三阶纵向结构函数可由三维 Navier–Stokes 方程不借助任何封闭假设严格导出。

> [!IMPORTANT] 定理 4.14（von Kármán–Howarth 方程与 Kolmogorov $4/5$ 律）
> 考虑大尺度随机力 $f$ 驱动的三维统计均匀、各向同性不可压 Navier–Stokes 湍流，定义 $C_{ij}(r, t) \coloneqq \langle u_i(x, t) u_j(x + r, t) \rangle$、$\varepsilon_{ij}(r) \coloneqq \langle f_i(x) u_j(x + r) + u_i(x) f_j(x + r) \rangle$（能量注入率 $\varepsilon = \frac{1}{2}\varepsilon_{ii}(0) = \langle u \cdot f \rangle$），以及纵向结构函数 $S_{LL}(r, t) \coloneqq \langle (\delta_r u_\parallel)^2 \rangle$、$S_{LLL}(r, t) \coloneqq \langle (\delta_r u_\parallel)^3 \rangle$。
>
> 1. 横向与纵向关联满足 von Kármán 关系 $C_{TT}(r) = C_{LL}(r) + \frac{r}{2}\partial_r C_{LL}(r)$，且 $S_{LL}(r) = \frac{4}{3} E - 2 C_{LL}(r)$（$E = \frac{1}{2}\langle |u|^2 \rangle$）。
> 2. $S_{LL}$ 与 $S_{LLL}$ 严格满足 **von Kármán–Howarth 方程**：
>
> $$
> \partial_t S_{LL} = \frac{4}{3}\partial_t E - 2\varepsilon_{LL}(r) + \frac{2\nu}{r^4}\partial_r\!\left(r^4 \partial_r S_{LL}\right) - \frac{1}{3 r^4}\partial_r\!\left(r^4 S_{LLL}\right), \tag{4.21}
> $$
>
>     其中 $\varepsilon_{LL}(r) \coloneqq \hat{r}_i \hat{r}_j \varepsilon_{ij}(r) \to \frac{2}{3}\varepsilon$（$r \ll L$）。
> 3. **Kolmogorov $4/5$ 律**：统计定常状态下精确有
>
> $$
> S_{LLL}(r) = -\frac{6}{r^4}\int_0^r s^4\varepsilon_{LL}(s)\,\mathrm{d} s + 6\nu \partial_r S_{LL}(r), \tag{4.22}
> $$
>
>     因而在惯性区极限 $r/L\to0$、$\eta/r\to0$ 下，若 $\varepsilon_{LL}(s) = \frac23\varepsilon+o(\varepsilon)$ 在 $0\le s\le r$ 上一致成立且 $\nu\partial_r S_{LL}=o(\varepsilon r)$，则 $S_{LLL}(r) \sim -\frac{4}{5}\varepsilon r$。

**证明.** (1) 由各向同性 $C_{ij}(r) = C_{TT}\delta_{ij} + (C_{LL} - C_{TT})\hat{r}_i \hat{r}_j$，对 $\partial_{r_i} C_{ij} = 0$ 用 $\partial_{r_i}\hat{r}_j = r^{-1}(\delta_{ij} - \hat{r}_i\hat{r}_j)$ 得 $C_{LL}' + \frac{2}{r}(C_{LL} - C_{TT}) = 0$；再由 $\langle u_\parallel^2 \rangle = \frac{2}{3} E$ 得 $S_{LL} = \frac{4}{3} E - 2 C_{LL}$。
  (2) 记 $y = x + r$，由均匀性（$\partial_x = -\partial_r$，$\partial_y = \partial_r$）及各向同性无散性迫使 $\langle p(x) u_j(y) \rangle = 0$，得 $\partial_t C_{ij} = \partial_{r_k}(C_{ik,j} + C_{jk,i}) + 2\nu\Delta_r C_{ij} + \varepsilon_{ij}$，其中 $C_{ij,k}(r) \coloneqq \langle u_i(x) u_j(x) u_k(x + r) \rangle$ 奇对称且满足 $\partial_{r_k} C_{ij,k} = 0$，由单一标量 $A(r)$ 唯一确定：

$$
C_{ij,k}(r) = A\delta_{ij}\hat{r}_k - \frac{r A' + 2A}{2}(\delta_{ik}\hat{r}_j + \delta_{jk}\hat{r}_i) + (r A' - A)\hat{r}_i\hat{r}_j\hat{r}_k.
$$

  直接缩并得 $C_{ij,k}\hat{r}_i\hat{r}_j\hat{r}_k = -2A$、$S_{LLL} = 6 C_{ij,k}\hat{r}_i\hat{r}_j\hat{r}_k = -12 A$，并算得 $\hat{r}_i\hat{r}_j\partial_{r_k} C_{ik,j} = -\frac{1}{r^4}\partial_r(r^4 A)$ 与 $\hat{r}_i\hat{r}_j\Delta_r C_{ij} = \frac{1}{r^4}\partial_r(r^4\partial_r C_{LL})$。与 $\hat{r}_i\hat{r}_j$ 缩并得 $\partial_t C_{LL} = \frac{1}{6 r^4}\partial_r(r^4 S_{LLL}) + \frac{2\nu}{r^4}\partial_r(r^4\partial_r C_{LL}) + \varepsilon_{LL}$，代入 $C_{LL} = \frac{2}{3} E - \frac{1}{2} S_{LL}$ 即得 (4.21)。
  (3) 定常时， (4.21) 化为 $\partial_r\bigl[r^4(2\nu\partial_r S_{LL} - \frac{1}{3} S_{LLL})\bigr] = 2\varepsilon_{LL}(r) r^4$。由 $S_{LL}(0) = S_{LLL}(0) = 0$ 积分一次整理即得 (4.22)。当 $r\ll L$ 时，积分项的主部为 $-\frac45\varepsilon r$。在 $r \ll \eta$ 处由 Taylor 恒等式 $\varepsilon = 15\nu\langle(\partial_1 u_1)^2\rangle$ 得 $S_{LL} \approx \frac{\varepsilon}{15\nu} r^2$，使 $6\nu\partial_r S_{LL} \approx \frac{4}{5}\varepsilon r$ 精确抵消主项；在惯性区 $\eta \ll r \ll L$ 内，按 K41 标度估计粘性项的量级为 $(\eta/r)^{4/3}\varepsilon r$，故可忽略。 $\blacksquare$

由 $4/5$ 律中 $|\delta_r u_\parallel| \sim (\varepsilon r)^{1/3}$ 的标度洞察，Onsager（1949）提出核心猜想：零粘性异常耗散可完全由低正则三维 Euler 弱解承载，能量守恒与否的精确 Hölder 阈值是 $\alpha = 1/3$。

> [!IMPORTANT] 定理 4.15（Constantin–E–Titi 定理：Onsager 猜想正则性一侧）
> 设 $u \in L^3\bigl(0, T; B^\alpha_{3,\infty}({\mathbb{T}}^3)\bigr)$（特别地，$u \in L^3(0, T; C^\alpha({\mathbb{T}}^3))$）为周期三维不可压 Euler 方程的分布弱解，且 $\alpha > 1/3$。则 $u$ 严格保持总动能守恒：对几乎所有 $t_1, t_2 \in [0, T]$，$\|u(t_2)\|_{L^2({\mathbb{T}}^3)} = \|u(t_1)\|_{L^2({\mathbb{T}}^3)}$。

**证明.** 取非负径向磨光核 $\rho \in C_c^\infty({\mathbb{R}}^3)$（$\int_{{\mathbb{R}}^3}\rho = 1$），置 $\rho_\ell(x) \coloneqq \ell^{-3}\rho(x/\ell)$ 与 $f_\ell \coloneqq f * \rho_\ell$。将弱解方程与 $\rho_\ell$ 卷积，引入 **Reynolds 交换子应力**（Reynolds commutator stress）$r_\ell(u, u) \coloneqq (u \otimes u)_\ell - u_\ell \otimes u_\ell$，得 $\partial_t u_\ell + \operatorname{div}(u_\ell \otimes u_\ell) + \nabla p_\ell = -\operatorname{div} r_\ell(u, u)$。与光滑无散场 $u_\ell$ 作时空内积并由 $\operatorname{div} u_\ell = 0$ 消去对流项与压力项：

$$
\frac{1}{2}\|u_\ell(t_2)\|_{L^2}^2 - \frac{1}{2}\|u_\ell(t_1)\|_{L^2}^2 = \int_{t_1}^{t_2}\int_{{\mathbb{T}}^3} r_\ell(u, u) : \nabla u_\ell\,\mathrm{d} x\,\mathrm{d} t. \tag{4.23}
$$

  记 $\delta_y u(x) \coloneqq u(x - y) - u(x)$，直接展开验证恒等式

$$
r_\ell(u, u)(x) = \int_{{\mathbb{R}}^3} \rho_\ell(y)\,\delta_y u(x) \otimes \delta_y u(x)\,\mathrm{d} y - \bigl(u(x) - u_\ell(x)\bigr) \otimes \bigl(u(x) - u_\ell(x)\bigr). \tag{4.24}
$$

  必要时先由嵌入降低指数，使 $1/3<\alpha<1$。由 $\|\delta_y u\|_{L^3} \le C|y|^\alpha\|u\|_{B^\alpha_{3,\infty}}$ 与 Minkowski 不等式得 $\|u - u_\ell\|_{L^3} \le C \ell^\alpha\|u\|_{B^\alpha_{3,\infty}}$，进而 $\|r_\ell(u, u)\|_{L^{3/2}} \le C \ell^{2\alpha}\|u\|_{B^\alpha_{3,\infty}}^2$；又因 $\int \nabla\rho_\ell = 0$，有 $\nabla u_\ell(x) = \int \nabla\rho_\ell(y)\,\delta_y u(x)\,\mathrm{d} y$，故 $\|\nabla u_\ell\|_{L^3} \le C \ell^{\alpha - 1}\|u\|_{B^\alpha_{3,\infty}}$。将两界经 Hölder 不等式（$\frac{2}{3} + \frac{1}{3} = 1$）代入 (4.23)：

$$
\left|\int_{t_1}^{t_2}\int_{{\mathbb{T}}^3} r_\ell(u, u) : \nabla u_\ell\,\mathrm{d} x\,\mathrm{d} t\right| \le C \ell^{3\alpha - 1}\int_{t_1}^{t_2}\|u(t)\|_{B^\alpha_{3,\infty}}^3\,\mathrm{d} t.
$$

  因 $\alpha > 1/3$ 使 $3\alpha - 1 > 0$，令 $\ell \to 0^+$ 即证 $\|u(t_2)\|_{L^2} = \|u(t_1)\|_{L^2}$。 $\blacksquare$

与刚性侧截然相反，当 $\beta < 1/3$ 时，三维 Euler 方程呈现类似 Nash–Kuiper $C^1$ 等距嵌入的 $h$-原理柔性。

> [!IMPORTANT] 定理 4.16（De Lellis–Székelyhidi–Isett 凸积分定理）
> 对任意 Hölder 指数 $0 < \beta < 1/3$ 与任意光滑正能量轮廓 $e \in C^\infty([0, T]; {\mathbb{R}}_{>0})$，存在无穷多个三维周期不可压 Euler 弱解 $u \in C^\beta({\mathbb{T}}^3 \times [0, T])$ 满足 $\frac{1}{2}\int_{{\mathbb{T}}^3}|u(x, t)|^2\,\mathrm{d} x = e(t)$，特别地可取 $e$ 严格递减。此外，${\mathbb{T}}^3 \times {\mathbb{R}}$ 上存在关于时间紧支的非平凡 $C^\beta$ 弱解。

**凸积分高频振荡叠加机制**：证明将 (4.1) 松弛为带对称无迹 Reynolds 应力 $\mathring{R}_q$ 的 **Euler–Reynolds 方程组**（Euler–Reynolds system）：

$$
\partial_t u_q + \operatorname{div}(u_q \otimes u_q) + \nabla p_q = \operatorname{div} \mathring{R}_q, \qquad \operatorname{div} u_q = 0. \tag{4.25}
$$

迭代步 $q \mapsto q + 1$ 沿超指数频率 $\lambda_q \approx a^{b^q}$（$b > 1$）与振幅 $\delta_q \coloneqq \lambda_q^{-2\beta}$ 构造修正 $u_{q+1} = u_q + w_{q+1}$，包含三大环节：

1. **高频基本构建块与几何相消**：采用频率 $\sim \lambda_{q+1}$、支集两两不相交的圆柱管状 **Mikado 流**（Mikado flows）$W_k(\lambda_{q+1}\Phi_q(x))$（早期方案使用 Beltrami 旋度特征波，$\Phi_q$ 为粗尺度逆流映射），避免多方向波包交叉残差；借几何引理将 $\mathrm{Id} - \delta_{q+1}^{-1}\mathring{R}_q$ 分解为秩一张量正和 $\sum_k a_k^2(\mathring{R}_q)\,k \otimes k$，使主振荡自交互低频平均抵消旧应力：${\mathbb{P}}_{\le \lambda_q}(w_{q+1} \otimes w_{q+1}) + \mathring{R}_q = c(x, t)\mathrm{Id}$。
2. **逆散度增益与输运误差瓶颈**：新应力 $\mathring{R}_{q+1} = \mathcal{R}\bigl((\partial_t + u_q\cdot\nabla)w_{q+1} + (w_{q+1}\cdot\nabla)u_q + \text{高频残差}\bigr)$ 经逆散度算子 $\mathcal{R}$ 获得 $\lambda_{q+1}^{-1}$ 收益，但同时受粗尺度梯度 $\|\nabla u_q\|_{C^0} \lesssim \lambda_q \delta_q^{1/2}$ 带来的输运导数制约。
3. **粘合（gluing）步与 $1/3$ 阈值闭合**：在长度 $\tau_q \sim (\lambda_q \delta_q^{1/2})^{-1}$ 的互不相交短时间区间上用局部光滑 Euler 精确解粘合，将 $\mathring{R}_q$ 支集局部化于互不重叠的时间带，防止 Mikado 管道在剪切对流中碰撞。新误差满足 $\|\mathring{R}_{q+1}\|_{C^0} \lesssim \lambda_{q+1}^{-1}\lambda_q \delta_q^{1/2}\delta_{q+1}^{1/2} \ll \delta_{q+2}$，代入 $\delta_q = \lambda_q^{-2\beta}$ 与 $\lambda_{q+1} = \lambda_q^b$ 得 $\beta < \frac{1}{1 + 2b}$；令 $b \to 1^+$ 覆盖全部 $\beta < 1/3$。由此 $\sum_q \|w_{q+1}\|_{C^\gamma} \lesssim \sum_q \lambda_{q+1}^{\gamma - \beta} < \infty$（$\forall \gamma < \beta$），故迭代时取略高于目标指数的 $\beta<1/3$，即得所需正则性。由 $\mathring{R}_q\to 0$ 得到 Euler 弱解，选取递减能量轮廓即违反能量守恒。

> [!WARNING] 常见误区：维数混淆、奇异无粘极限与湍流标度的边界
> 1. **将二维拟能守恒外推至三维**：二维纯输运保证一切 $\|\omega\|_{L^p}$ 守恒与 Yudovich 整体适定，并导出能量逆级串与拟能正级串；三维因 $(\omega \cdot \nabla) u$ 涡度拉伸破坏拟能守恒，呈现能量正级串与 BKM 奇性门槛。
> 2. **在带边界问题中直接将方程内 $\nu$ 置零**：无滑移壁面涡量通量 (4.15) 使无粘极限高度奇异；一般区域上 Prandtl 方程发生分离与 Sobolev 不适定，无粘极限受 Kato 判准（定理 4.11）中 $O(\nu)$ 薄层耗散消失约束。
> 3. **混淆 K41 唯象标度、$4/5$ 律与粘性选择弱解**：K41 的 $S_p \sim r^{p/3}$ 在 $p \neq 3$ 处受间歇性修正，唯有三阶 $4/5$ 律 (4.22) 为精确结果；凸积分构造的 $C^{1/3-}$ Euler 弱解证实了反常耗散机制的数学存在性，但未必是 Navier–Stokes 零粘性极限的粘性选择弱解。

> [!NOTE] 多维视角贯通：几何曲率、谐波分析与双线性结构障碍
> 本章汇通流体力学的三条主线：几何上，Arnold 测地流将 Euler 方程嵌入 $\mathrm{SDiff}(M)$ 并以负截面曲率刻画 Lagrangian 混沌与天气预报极限；物理上，壁面涡量通量、Prandtl 分离、Kelvin–Helmholtz 卷起与双级串贯通层流边界层至湍流级串；分析上，Calderón–Zygmund 对数 Lipschitz 估计、BKM 对数 Sobolev 不等式、Hardy 边界层校正、Besov 交换子与凸积分 $h$-原理刻画不可压 PDE 刚性与柔性的精确分界。衔接卷三第 20 章平均三维 Navier–Stokes 有限时间爆破可见：仅凭能量正交性与二进频率标度律无法排除奇性，攻克真实三维 Navier–Stokes 整体正则性难题必须穿透双线性算子背后的物理空间涡量几何相消与拉伸耗竭结构。

## 4.4 伪谱数值实验：二维涡旋合并与拟能级串

在 ${\mathbb{T}}^2 = [0, 2\pi)^2$ 上，涡量–流函数方程 $\partial_t \omega + (u \cdot \nabla)\omega = \nu\Delta\omega$（$-\Delta\psi = \omega$，$u = \nabla^\perp\psi$）在 $N \times N$ 均匀网格的离散 Fourier 空间中直接代数反演 $\widehat{\psi}_k = |k|^{-2}\widehat{\omega}_k$（$k \neq 0$）与 $\widehat{u}_k = (i k_2, -i k_1)\widehat{\psi}_k$。非线性项 $-(u \cdot \nabla)\omega$ 在物理空间逐点相乘后变回频域，并施加 **Orszag $2/3$ 去混淆截断**（将 $\max(|k_1|, |k_2|) \ge N/3$ 清零），彻底消除二次混淆误差以在 $\nu = 0$ 时高精度保持动能与拟能。时间积分采用 **积分因子四阶 Runge–Kutta 法**（IF-RK4），以精确传播子 $E_1 = e^{-\nu|k|^2\Delta t / 2}$、$E_2 = E_1^2$ 消除高波数粘性刚性。

### Python / NumPy FFT：二维周期环面伪谱求解器与拟能级串验证

下方自包含脚本实现二维周期环面 Euler/Navier–Stokes 伪谱求解器，依次完成：(1) Taylor–Green 精确解析涡 $\omega(x, y, t) = 2 e^{-2\nu t}\cos x \cos y$ 机器精度基准验证；(2) 同号高斯双涡合并过程，监控中心涡量攀升及拟能相对动能的优先衰减；(3) $N = 128$ 高雷诺数衰减湍流仿真，拟合惯性拟能级串段 $k \in [8, 28]$ 的能谱 $E(k)$ 斜率并与理论值 $-3$ 对比。

```python
import numpy as np

def make_grid(N):
    x = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    X, Y = np.meshgrid(x, x, indexing="ij")
    kx = np.fft.fftfreq(N, d=1.0 / N)
    ky = np.fft.rfftfreq(N, d=1.0 / N)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2
    invK2 = np.zeros_like(K2)
    invK2[K2 > 0] = 1.0 / K2[K2 > 0]
    kc = N // 3
    dl = (np.abs(KX) < kc) & (KY < kc)
    return X, Y, KX, KY, K2, invK2, dl

def rhs_adv(wh, KX, KY, invK2, dl, N):
    ph = wh * invK2
    ux = np.fft.irfft2(1j * KY * ph, s=(N, N))
    uy = np.fft.irfft2(-1j * KX * ph, s=(N, N))
    wx = np.fft.irfft2(1j * KX * wh, s=(N, N))
    wy = np.fft.irfft2(1j * KY * wh, s=(N, N))
    return np.fft.rfft2(-(ux * wx + uy * wy)) * dl

def step_ifrk4(wh, dt, nu, KX, KY, K2, invK2, dl, N):
    E1 = np.exp(-0.5 * nu * K2 * dt)
    E2 = E1 * E1
    f = lambda a: dt * rhs_adv(a, KX, KY, invK2, dl, N)
    k1 = f(wh)
    k2 = f(E1 * (wh + 0.5 * k1))
    k3 = f(E1 * wh + 0.5 * k2)
    k4 = f(E2 * wh + E1 * k3)
    return (E2 * wh + (E2 * k1 + 2 * E1 * (k2 + k3) + k4) / 6) * dl

def energy_enstrophy(wh, K2, invK2, N):
    wt = np.ones_like(K2)
    wt[:, 1:-1] = 2.0
    a2 = np.abs(wh)**2 / (N**4)
    return 0.5 * float(np.sum(wt * a2 * invK2)), 0.5 * float(
        np.sum(wt * a2)
    )

def demo_2d_fluids():
    # 实验 1: Taylor-Green 涡精确解析验证
    N1, nu1, dt1, n1 = 64, 0.02, 0.02, 50
    X, Y, KX, KY, K2, invK2, dl = make_grid(N1)
    w0 = 2.0 * np.cos(X) * np.cos(Y)
    wh = np.fft.rfft2(w0)
    for _ in range(n1):
        wh = step_ifrk4(wh, dt1, nu1, KX, KY, K2, invK2, dl, N1)
    w_ex = w0 * np.exp(-2.0 * nu1 * dt1 * n1)
    err = float(np.max(np.abs(np.fft.irfft2(wh, (N1, N1)) - w_ex)))
    print(f"TG exact err = {err:.3e}")
    assert err < 1e-12

    # 实验 2: 同号双涡合并监控中心涡量与拟能衰减
    d2 = lambda A, a: ((A - a + np.pi) % (2 * np.pi) - np.pi)**2
    d0, sg = 0.75, 0.42
    r1 = d2(X, np.pi - d0) + d2(Y, np.pi)
    r2 = d2(X, np.pi + d0) + d2(Y, np.pi)
    wm = 5 * (np.exp(-r1 / (2 * sg**2)) + np.exp(-r2 / (2 * sg**2)))
    wm -= np.mean(wm)
    wh = np.fft.rfft2(wm) * dl
    E0m, Z0m = energy_enstrophy(wh, K2, invK2, N1)
    c0 = float(wm[N1 // 2, N1 // 2])
    for _ in range(250):
        wh = step_ifrk4(wh, 0.02, 1e-3, KX, KY, K2, invK2, dl, N1)
    w_end = np.fft.irfft2(wh, s=(N1, N1))
    E1m, Z1m = energy_enstrophy(wh, K2, invK2, N1)
    c1 = float(w_end[N1 // 2, N1 // 2])
    print(f"Merger: E/E0={E1m/E0m:.4f}, Z/Z0={Z1m/Z0m:.4f}, "
          f"c={c0:.3f}->{c1:.3f}")
    assert c1 > 1.5 * c0 and (Z1m / Z0m) < (E1m / E0m)

    # 实验 3: 高雷诺数二维衰减湍流与拟能级串能谱斜率
    N2 = 128
    _, _, KX, KY, K2, invK2, dl = make_grid(N2)
    Km = np.sqrt(K2)
    rng = np.random.default_rng(42)
    wh = rng.standard_normal(K2.shape) + 1j * rng.standard_normal(
        K2.shape
    )
    wh *= (Km >= 3.0) & (Km <= 6.0)
    wp = np.fft.irfft2(wh, s=(N2, N2))
    wp *= 6.0 / np.std(wp)
    wh = np.fft.rfft2(wp) * dl
    E0, Z0 = energy_enstrophy(wh, K2, invK2, N2)
    for _ in range(350):
        wh = step_ifrk4(wh, 0.01, 1.5e-4, KX, KY, K2, invK2, dl, N2)
    ET, ZT = energy_enstrophy(wh, K2, invK2, N2)
    wt = np.ones_like(K2)
    wt[:, 1:-1] = 2.0
    ek = 0.5 * wt * (np.abs(wh)**2 / (N2**4)) * invK2
    ks = np.arange(1, N2 // 3)
    Ek = np.array([ek[(Km >= k - 0.5) & (Km < k + 0.5)].sum()
                   for k in ks])
    fit = (ks >= 8) & (ks <= 28) & (Ek > 0)
    slope, _ = np.polyfit(np.log(ks[fit]), np.log(Ek[fit]), 1)
    print(f"Turb: E/E0={ET/E0:.4f}, Z/Z0={ZT/Z0:.4f}, "
          f"slope={slope:.3f}")
    assert ET / E0 > 0.95 and ZT / Z0 < 0.85 and -3.6 < slope < -2.6

if __name__ == "__main__":
    demo_2d_fluids()
```

  **现象解读**：在实验 (1) 中，IF-RK4 求解器在 $T = 1.0$ 处的最大误差为 $1.776 \times 10^{-15}$，达到双精度浮点舍入极限；在实验 (2) 中，两颗同号高斯涡核相互缠绕合并，中心点 $(\pi, \pi)$ 涡量由 $1.750$ 跃升至 $2.993$，同时动能维持 $97.98\%$ 而拟能因细涡丝耗散降至 $90.84\%$；在实验 (3) 中，高雷诺数（$\nu = 1.5 \times 10^{-4}$）二维衰减湍流演化至 $T = 3.5$ 后，动能维持 $98.23\%$、拟能衰减至 $80.73\%$，惯性拟能级串段 $k \in [8, 28]$ 实测能谱斜率为 $-3.036$，与 Kraichnan–Batchelor 拟能正级串理论 $k^{-3}$ 吻合。

## 本章习题

1. **4.1** **[基础]**
    （**二维 Biot–Savart 守恒量与点涡 Hamilton 方程**）(1) 设二维不可压 Euler 方程的光滑紧支涡量解 $\omega$ 满足 $u = K_2 * \omega$（式 (4.6)），直接由分部积分验证总环量 $\Gamma = \int_{{\mathbb{R}}^2}\omega\,\mathrm{d} x$、一阶矩 $P = \int_{{\mathbb{R}}^2} x\,\omega\,\mathrm{d} x$、角冲量 $I = \int_{{\mathbb{R}}^2}|x|^2\omega\,\mathrm{d} x$ 与拟能 $Z = \frac{1}{2}\int_{{\mathbb{R}}^2}\omega^2\,\mathrm{d} x$ 均守恒；(2) 对例 4.3 的 $N$-点涡方程 (4.7) 验证正则 Hamilton 形式 $\Gamma_j \dot{q}_j = \partial_{p_j} H$、$\Gamma_j \dot{p}_j = -\partial_{q_j} H$ 以及 $P, I$ 守恒，并求两等强同号点涡（$\Gamma_1 = \Gamma_2 = \Gamma$，间距 $d$）的精确绕转角速度。
2. **4.2** **[基础]**
    （**Kelvin 环量定理、微分形式拉回与螺旋度守恒**）设 $(u, p)$ 为三维理想正压流体（$\frac{1}{\rho}\nabla p = \nabla h(\rho)$）的光滑解，流映射为 $X_t$。(1) 引入速度 $1$-形式 $\alpha_t \coloneqq \sum_{i=1}^3 u_i\,\mathrm{d} x_i$，证明 Euler 方程等价于 $\partial_t \alpha_t + \mathcal{L}_u \alpha_t = \mathrm{d}\!\left(\frac{1}{2}|u|^2 - h(\rho)\right)$，由此利用拉回公式 $\frac{\mathrm{d}}{\mathrm{d} t}(X_t^*\alpha_t) = X_t^*(\partial_t\alpha_t + \mathcal{L}_u\alpha_t)$ 证明 Kelvin 环量定理与 $2$-形式涡通量 $\beta_t \coloneqq \mathrm{d}\alpha_t$ 的拉回不变性 $X_t^*\beta_t = \beta_0$；(2) 在不可压情形（$h = p$）下，若 $\omega$ 紧支于 ${\mathbb{R}}^3$，证明三维 **螺旋度**（helicity）$\mathcal{H}(t) \coloneqq \int_{{\mathbb{R}}^3} u \cdot \omega\,\mathrm{d} x = \int_{{\mathbb{R}}^3}\alpha_t \wedge \mathrm{d}\alpha_t$ 严格守恒。
3. **4.3** **[进阶]**
    （**二维环面 ${\mathbb{T}}^2$ 上 Arnold 截面曲率的显式推导**）在配归一化测度 $\mathrm{d}\mu = (4\pi^2)^{-1}\mathrm{d} x$ 的 ${\mathbb{T}}^2$ 上，沿用定理 4.6 的复化基 $e_k(x) = i\frac{k^\perp}{|k|}e^{i k \cdot x}$（$k \in {\mathbb{Z}}^2 \setminus \{0\}$）及实双线性配对 $(e_k, e_m) = \delta_{k+m, 0}$。(1) 显式计算 $[e_k, e_l]$、$B(e_k, e_l)$ 与联络 $\nabla_{e_k} e_l$；(2) 对单模正交对 $\xi_k = \frac{1}{\sqrt{2}}(e_k + e_{-k})$ 与 $\xi_l = \frac{1}{\sqrt{2}}(e_l + e_{-l})$（$k \neq \pm l$），逐项代入 (4.12) 证明式 (4.13) 并确定 $K(\xi_k, \xi_l) = 0$ 的充要几何条件；(3) 推广至任意与 $\xi_k$ 正交的零均值实无散单位向量场 $v = \sum_{m \neq 0} c_m e_m$（$c_{-m} = \overline{c_m}$），证明 $K(\xi_k, v) \le 0$ 恒成立。
4. **4.4** **[进阶]**
    （**Constantin–E–Titi 交换子估计与临界指数 $\alpha = 1/3$ 能流分析**）设 $u$ 为 ${\mathbb{T}}^3$ 上不可压 Euler 方程弱解，$\rho_\ell(x) = \ell^{-3}\rho(x/\ell)$ 为标准光滑磨光核。(1) 验证交换子恒等式 (4.24)；(2) 当 $u \in L^3(0, T; C^\alpha({\mathbb{T}}^3))$ 且 $\alpha > 1/3$ 时，显式写出 $\|r_\ell(u, u)\|_{L^{3/2}}$ 与 $\|\nabla u_\ell\|_{L^3}$ 的常数与指数界，证明对任意 $\phi \in C_c^\infty(0, T)$ 有 $\int_0^T \phi'(t)\|u(t)\|_{L^2}^2\,\mathrm{d} t = 0$；(3) 对临界情形 $\alpha = 1/3$，证明在一致小振荡条件 $\lim_{|y|\to 0}|y|^{-1}\int_0^T \|u(\cdot - y, t) - u(\cdot, t)\|_{L^3}^3\,\mathrm{d} t = 0$（如 $L^3(0, T; B^{1/3}_{3, c_0}({\mathbb{T}}^3))$）下能量依然守恒，并阐明总能流 $\Pi_\ell \coloneqq -\int_{{\mathbb{T}}^3} r_\ell(u, u) : \nabla u_\ell\,\mathrm{d} x$ 与异常耗散率 $\varepsilon$ 的联系。
5. **4.5** **[挑战]**
    （**上半平面 ${\mathbb{R}}^2_+$ 上 Kato 无粘极限边界层校正子与完整证明**）在 ${\mathbb{R}}^2_+ = \{(x_1, x_2) : x_2 > 0\}$ 上，设光滑衰减 Euler 解 $u^0 = \nabla^\perp\psi^0$ 满足 $\psi^0|_{x_2=0} = 0$，$u^\nu$ 为带无滑移条件的 Navier–Stokes 强解且 $\|u^\nu_0 - u^0_0\|_{L^2} \to 0$。取截断 $\varphi \in C_c^\infty([0, 1))$ 满足 $\varphi(0) = 1$、$\varphi'(0) = 0$，在 $\Gamma_\delta \coloneqq \{0 < x_2 < \delta\}$（$\delta \coloneqq c\nu$）上定义 $v^\nu \coloneqq \nabla^\perp\bigl(\varphi(x_2/\delta)\psi^0\bigr)$。(1) 验证 $\operatorname{div} v^\nu = 0$、$\operatorname{supp}(v^\nu) \subset \overline{\Gamma_\delta}$ 与 $v^\nu|_{x_2=0} = u^0|_{x_2=0}$；(2) 推导 $v^\nu, \partial_t v^\nu, \nabla v^\nu$ 在 $L^2(\Gamma_\delta)$ 与 $L^\infty(\Gamma_\delta)$（含权 $x_2$）下关于 $\nu$ 的精确标度上界；(3) 结合一维 Hardy 不等式 $\int_0^\delta |f(x_2)/x_2|^2\,\mathrm{d} x_2 \le 4\int_0^\delta |f'(x_2)|^2\,\mathrm{d} x_2$（$f(0) = 0$）逐项估计测试场 $u^0 - v^\nu$ 产生的全部余项，完成定理 4.11 充分性的完整证明。
6. **4.6** **[编程]**
    （**不同粘性下二维自由衰减湍流的动能与拟能衰减比数值对比**）在 ${\mathbb{T}}^2 = [0, 2\pi)^2$（$N = 64$ 网格，$2/3$ 去混淆，IF-RK4，$\Delta t = 0.01$，$T = 2.0$）上编写自包含 Python（NumPy FFT）脚本，从固定随机种子的带限涡量初值（$|k| \in [2, 5]$）出发，对 $\nu \in \{0, 10^{-3}, 5 \times 10^{-3}, 2 \times 10^{-2}\}$ 求解二维不可压 Euler/Navier–Stokes 方程。记录动能保持率 $E(T)/E(0)$、拟能保持率 $Z(T)/Z(0)$、选择性衰减比 $\bigl(Z(T)/Z(0)\bigr)/\bigl(E(T)/E(0)\bigr)$ 与有效质心波数 $k_{\mathrm{eff}}(t) \coloneqq \sqrt{Z(t)/E(t)}$，并用梯形积分断言检验精确能量耗散恒等式 $E(0) - E(T) = 2\nu\int_0^T Z(t)\,\mathrm{d} t$（相对误差 $< 10^{-4}$）、无粘守恒性与拟能选择性衰减（$k_{\mathrm{eff}}(T) < k_{\mathrm{eff}}(0)$）。
