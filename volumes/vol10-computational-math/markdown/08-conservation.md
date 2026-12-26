# 第 8 章 有限差分（FDM）、有限体积（FVM）与双曲守恒律

> [!TIP] 从微商离散到跨间断守恒：偏微分方程数值求解的根基
> 用显式差分求解一维线性对流方程 $u_t + c u_x = 0$（$c>0$）时，若时间取前向 Euler、空间取二阶中心差分，在固定非零 Courant 数下加密网格，某些高频扰动会随步数指数放大。反之，把空间差分顺着波的来向偏置为迎风格式，只要单步推进不超过一个网格宽度，数值解即可保持稳定；然而一旦进入非线性无粘 Burgers 方程 $u_t + (u^2/2)_x = 0$，具有压缩区的平滑初值会在有限时间内陡峭化为不连续的*激波*——此时微分形式失效，若仍用非守恒差分近似 $u u_x$，算出的激波甚至会以完全错误的波速传播。
>
> 本章建立偏微分方程有限差分与有限体积离散的核心理论体系：
>
> 1. **线性稳定性与收敛框架**：以局部截断误差刻画相容性，借 von Neumann 谱分析量化格式放大因子，并完整证明连接相容性、稳定性与收敛性的 Lax–Richtmyer 等价定理；
> 2. **守恒律与弱解理论**：从控制体积分平衡出发导出守恒型有限体积格式与 CFL 几何条件，证明 Lax–Wendroff 守恒弱解定理并构造精确的 Godunov 界面通量；
> 3. **熵选择与高分辨率格式**：以凸熵不等式唯一甄别物理激波与稀疏波，证明线性保单调格式至多一阶的 Godunov 障碍定理，再以 Harten TVD 引理与通量限制器在间断处无振荡地突破一阶瓶颈。

## 8.1 有限差分、相容性、von Neumann 稳定性与 Lax–Richtmyer 等价定理

考虑在 Banach 空间 $X$ 上的线性适定发展初值问题

$$
\frac{\mathrm{d} u}{\mathrm{d} t} = \mathcal{L} u \quad (0 < t \le T),
  \qquad u(0) = u_0 \in D(\mathcal{L}) \subseteq X, \tag{8.1}
$$

其精确解由强连续解算子族 $E(t): X \to X$ 给出：$u(t) = E(t)u_0$，且满足半群性质 $E(t+s)=E(t)E(s)$ 与有限时间适定界 $\sup_{0\le t\le T}\|E(t)\| \le M_T < \infty$。在步长 $\Delta t > 0$、空间网格间距 $h = \Delta x > 0$（通过固定网格关系 $\Delta t = \varphi(h)$ 同步趋于 $0$）下，离散近似由两层线性差分格式 $U^{n+1} = C_{\Delta t} U^n$ 推进，其中 $U^n \in X_h$ 近似 $u(t_n)$（$t_n = n\Delta t$）。以下等价定理先在同一 Banach 空间 $X_h=X$ 中表述。对变化的网格空间，可用一致有界的限制算子 $R_h:X\to X_h$ 与延拓算子 $P_h:X_h\to X$，并设 $R_h P_h=I_{X_h}$；此时各式中的连续解与初值均先取限制 $R_h$。

> [!NOTE] 定义 8.1（有限差分格式、局部截断误差与相容性）
> 设两层线性**有限差分格式**由步进算子 $C_{\Delta t}: X_h \to X_h$ 定义：$U^{n+1} = C_{\Delta t} U^n$（$n=0,1,\dots,N-1$，$N\Delta t \le T$）。
>
> 1. 对光滑精确解 $u(t)=E(t)u_0$，格式在时刻 $t_n$ 的**局部截断误差**（local truncation error）定义为单位时间步内的精确解残差：
>
> $$
> \tau^n(\Delta t) \coloneqq \frac{E(\Delta t)u(t_n) - C_{\Delta t} u(t_n)}{\Delta t}.
> $$
> 2. 若对稠密的光滑初值子空间 $\mathcal{D} \subseteq X$ 中的任意解 $u$，均有 $\sup_{0\le t_n \le T} \|\tau^n(\Delta t)\| \to 0$（当 $\Delta t \to 0$），称该格式与初值问题 (8.1) **相容**（consistent）；若进一步有 $\|\tau^n(\Delta t)\| = O(\Delta t^p + h^q)$，则称格式具有时间 $p$ 阶、空间 $q$ 阶精度。

仅凭局部截断误差趋于零并不能保证全局误差趋于零：每一步引入的微小截断误差或舍入误差会经后续步进算子反复乘积放大。因此必须要求步进算子幂次在有限时间内一致有界。

> [!NOTE] 定义 8.2（Lax–Richtmyer 稳定性与收敛性）
> 设步长关系 $\Delta t = \varphi(h)$ 已定，且 $T>0$ 为给定终止时刻。
>
> 1. 称格式 $U^{n+1}=C_{\Delta t}U^n$ 是 **Lax–Richtmyer 稳定**的，若存在常数 $K_T > 0$ 与 $\Delta t_0 > 0$，使得对一切 $0 < \Delta t \le \Delta t_0$ 及所有满足 $0 \le n\Delta t \le T$ 的非负整数 $n$，均有
>
> $$
> \|C_{\Delta t}^n\| \le K_T. \tag{8.2}
> $$
> 2. 称格式是**收敛**的，若对任意 $u_0 \in X$ 与任意 $t \in [0,T]$，只要 $n\Delta t \to t$（$\Delta t \to 0$），即有 $\|C_{\Delta t}^n u_0 - E(t) u_0\| \to 0$。

下面的经典定理构成了线性偏微分方程数值分析的基石：对适定线性问题，稳定性不仅是收敛的充分条件，而且是必要条件。

> [!IMPORTANT] 定理 8.3（Lax–Richtmyer 等价定理）
> 设线性发展问题 (8.1) 在 Banach 空间 $X$ 上适定，且有限差分格式 $U^{n+1}=C_{\Delta t} U^n$ 与之相容（其中每个 $C_{\Delta t}$ 为有界线性算子）。则在给定步长关系下，格式**收敛当且仅当它稳定**。

**证明.** （$\Leftarrow$：相容且稳定 $\implies$ 收敛）先取稠密子空间 $\mathcal{D}$ 中的光滑初值 $u_0$，记 $u(t_n)=E(t_n)u_0$、全局误差 $e^n \coloneqq U^n - u(t_n)$（取 $U^0 = u_0$ 故 $e^0 = 0$）。由定义 8.1 得 $u(t_{n+1}) = C_{\Delta t} u(t_n) + \Delta t\,\tau^n(\Delta t)$，与 $U^{n+1} = C_{\Delta t} U^n$ 相减得误差递推

$$
e^{n+1} = C_{\Delta t} e^n - \Delta t\,\tau^n(\Delta t).
$$

逐层展开至 $e^0 = 0$，并利用稳定性界 (8.2)：

$$
\begin{aligned}
\|e^n\|
  &= \Bigl\|-\Delta t \sum_{k=0}^{n-1} C_{\Delta t}^{n-1-k} \tau^k(\Delta t)\Bigr\| \\
  &\le \Delta t \sum_{k=0}^{n-1} K_T \|\tau^k(\Delta t)\|
  \le K_T T \max_{0\le k < n} \|\tau^k(\Delta t)\|.
\end{aligned}
$$

由相容性，当 $\Delta t \to 0$ 且 $n\Delta t \to t \in [0,T]$ 时，上式右端趋于 $0$；又由强连续性 $\|E(n\Delta t)u_0 - E(t)u_0\| \to 0$，故对所有 $u_0\in\mathcal{D}$ 有 $\|C_{\Delta t}^n u_0 - E(t)u_0\|\to 0$。

对任意一般初值 $v \in X$ 及 $\varepsilon > 0$，利用 $\mathcal{D}$ 的稠密性取 $u_0 \in \mathcal{D}$ 使 $\|v - u_0\| < \varepsilon$。由三角不等式与一致有界性得

$$
\begin{aligned}
\|C_{\Delta t}^n v - E(t)v\|
  &\le \|C_{\Delta t}^n(v-u_0)\| + \|C_{\Delta t}^n u_0 - E(t)u_0\|
       + \|E(t)(u_0-v)\| \\
  &\le (K_T + M_T)\varepsilon + \|C_{\Delta t}^n u_0 - E(t)u_0\|.
\end{aligned}
$$

令 $\Delta t \to 0$，上极限不超过 $(K_T+M_T)\varepsilon$；由 $\varepsilon$ 任意性即得收敛。

（$\Rightarrow$：收敛 $\implies$ 稳定）采用反证法，借助卷三第 11 章中的 Banach–Steinhaus 一致有界性原理。若格式不稳定，则存在序列 $\Delta t_k \to 0$ 与整数 $n_k \ge 0$ 满足 $0 \le t_k \coloneqq n_k \Delta t_k \le T$，而算子范数 $\|C_{\Delta t_k}^{n_k}\| \to \infty$。由于闭区间 $[0,T]$ 紧致，抽取子列（仍记为原指标）使 $t_k \to t_* \in [0,T]$。然而由格式收敛性，对*每一个*固定向量 $u_0 \in X$，均有

$$
\lim_{k\to\infty} C_{\Delta t_k}^{n_k} u_0 = E(t_*) u_0,
$$

从而序列 $\{C_{\Delta t_k}^{n_k} u_0\}_{k\ge 1}$ 在 $X$ 中逐点有界。因 $X$ 为 Banach 空间且每个 $C_{\Delta t_k}^{n_k}$ 均为有界线性算子，Banach–Steinhaus 定理迫使 $\sup_{k\ge 1}\|C_{\Delta t_k}^{n_k}\| < \infty$，与 $\|C_{\Delta t_k}^{n_k}\| \to \infty$ 矛盾。故格式必稳定。在上述变网格设定下，对 $C_{\Delta t_k}^{n_k}R_{h_k}$ 应用一致有界性原理（可将值域嵌入各 $X_{h_k}$ 的有界直和）。再由 $C_{\Delta t_k}^{n_k}=(C_{\Delta t_k}^{n_k}R_{h_k})P_{h_k}$ 和延拓算子的一致有界性即得同一结论。 $\blacksquare$

验证抽象算子范数界 (8.2) 往往困难，但对常系数周期（或全实轴 $\ell^2({\mathbb{Z}})$）线性差分格式，离散 Fourier 变换可将移位卷积算子完全对角化为标量乘法，从而导出可精确计算的 **von Neumann 稳定性分析**。

> [!IMPORTANT] 命题 8.4（von Neumann 谱判据与三大经典格式放大因子）
> 设常系数两层差分格式 $U_j^{n+1} = \sum_{m=-p}^{q} c_m U_{j+m}^n$ 定义在网格 $\Delta x {\mathbb{Z}}$ 的离散 $\ell^2$ 空间上（$\|U\|_2^2 \coloneqq \Delta x \sum_{j\in{\mathbb{Z}}} |U_j|^2$）。将单频模式 $e^{\mathrm{i}j\theta}$（$\theta = \xi\Delta x \in [-\pi,\pi]$）代入格式，定义**放大因子**（amplification factor）为
>
> $$
> G(\theta) \coloneqq \sum_{m=-p}^{q} c_m e^{\mathrm{i}m\theta}.
> $$
>
> 则步进算子的 $\ell^2$ 算子范数精确满足 $\|C_{\Delta t}\|_2 = \sup_{\theta\in[-\pi,\pi]} |G(\theta)|$；特别地，格式在 $\ell^2$ 下不扩张（从而在任意有限时间稳定）当且仅当 $|G(\theta)| \le 1$ 对一切 $\theta\in[-\pi,\pi]$ 成立（一般 Lax–Richtmyer 稳定充要条件为 $|G(\theta)| \le 1 + K\Delta t$）。在分别固定下列格式的无量纲参数 $r$ 或 $\nu$ 时，精确结果如下：
>
> 1. **热方程显式 FTCS**（$u_t = \kappa u_{xx}$，令 $r \coloneqq \kappa\Delta t/\Delta x^2$）：
>   $U_j^{n+1} = U_j^n + r(U_{j+1}^n - 2U_j^n + U_{j-1}^n)$，其放大因子为 $G(\theta) = 1 - 4r\sin^2(\theta/2)$，稳定当且仅当 $0 \le r \le \frac{1}{2}$。
> 2. **线性对流显式 FTCS**（$u_t + c u_x = 0$，令 $\nu \coloneqq c\Delta t/\Delta x$）：
>   $U_j^{n+1} = U_j^n - \frac{\nu}{2}(U_{j+1}^n - U_{j-1}^n)$，其放大因子满足 $|G(\theta)|^2 = 1 + \nu^2\sin^2\theta$，当 $\nu\neq 0$ 为固定常数时**无条件不稳定**。
> 3. **线性对流迎风格式**（$c>0$，$\nu = c\Delta t/\Delta x$）：
>   $U_j^{n+1} = U_j^n - \nu(U_j^n - U_{j-1}^n)$，其放大因子满足
>
> $$
> |G(\theta)|^2 = 1 - 4\nu(1-\nu)\sin^2(\theta/2), \tag{8.3}
> $$
>
>   稳定当且仅当 $0 \le \nu \le 1$。
> 4. **Lax–Wendroff 二阶格式**（$u_t + c u_x = 0$）：
>   $U_j^{n+1} = U_j^n - \frac{\nu}{2}(U_{j+1}^n - U_{j-1}^n) + \frac{\nu^2}{2}(U_{j+1}^n - 2U_j^n + U_{j-1}^n)$，其放大因子满足
>
> $$
> |G(\theta)|^2 = 1 - 4\nu^2(1-\nu^2)\sin^4(\theta/2), \tag{8.4}
> $$
>
>   稳定当且仅当 $|\nu| \le 1$。

**证明.** 对 $U\in\ell^2({\mathbb{Z}})$ 定义半离散 Fourier 变换 $\widehat{U}(\theta) \coloneqq \frac{1}{\sqrt{2\pi}}\sum_{j\in{\mathbb{Z}}} U_j e^{-\mathrm{i}j\theta}$。由离散 Parseval 恒等式 $\|U\|_2^2 = \Delta x \int_{-\pi}^{\pi} |\widehat{U}(\theta)|^2\,\mathrm{d}\theta$ 与移位性质 $\widehat{U_{\cdot+m}}(\theta) = e^{\mathrm{i}m\theta}\widehat{U}(\theta)$，步进关系化为 $\widehat{U^{n+1}}(\theta) = G(\theta)\widehat{U^n}(\theta)$，进而 $\widehat{U^n}(\theta) = G(\theta)^n \widehat{U^0}(\theta)$。由此立即得到

$$
\|C_{\Delta t}^n\|_2 = \sup_{\theta\in[-\pi,\pi]} |G(\theta)|^n
  = \Bigl(\sup_{\theta\in[-\pi,\pi]} |G(\theta)|\Bigr)^n.
$$

当 $C_{\Delta t}$ 仅依赖于无量纲固定常数（如 $\nu$ 或 $r$）而不显含 $\Delta t$ 时，在 $n = T/\Delta t \to \infty$ 下 $\|C_{\Delta t}^n\|_2 \le K_T$ 当且仅当 $\sup_\theta |G(\theta)| \le 1$。逐一计算四类格式的 $G(\theta)$：

(1) 热方程 FTCS：$G(\theta) = 1 + r(e^{\mathrm{i}\theta} - 2 + e^{-\mathrm{i}\theta}) = 1 + 2r(\cos\theta - 1) = 1 - 4r\sin^2(\theta/2)$。它在 $\theta\in[-\pi,\pi]$ 上取值范围为 $[1-4r, 1]$，故 $|G(\theta)|\le 1$ 当且仅当 $1-4r \ge -1$ 即 $0 \le r \le 1/2$。

(2) 对流 FTCS：$G(\theta) = 1 - \frac{\nu}{2}(e^{\mathrm{i}\theta}-e^{-\mathrm{i}\theta}) = 1 - \mathrm{i}\nu\sin\theta$，故 $|G(\theta)|^2 = 1 + \nu^2\sin^2\theta$。在 $\theta=\pi/2$ 处 $|G(\pi/2)| = \sqrt{1+\nu^2} > 1$；随着步数 $n=T/\Delta t$ 增长，$(1+\nu^2)^{n/2} \to \infty$，呈指数发散。若改用 $\Delta t=O(\Delta x^2)$，则 $\nu^2=O(\Delta t)$，故虽不满足单步不扩张性，却满足有限时间的 Lax–Richtmyer 稳定性。

(3) 迎风格式：$G(\theta) = 1 - \nu + \nu e^{-\mathrm{i}\theta} = \bigl(1 - \nu(1-\cos\theta)\bigr) - \mathrm{i}\nu\sin\theta$。记 $s \coloneqq \sin(\theta/2)$，利用 $1-\cos\theta = 2s^2$ 与 $\sin^2\theta = 4s^2(1-s^2)$ 展开模方：

$$
\begin{aligned}
|G(\theta)|^2
  &= (1 - 2\nu s^2)^2 + 4\nu^2 s^2(1-s^2) \\
  &= 1 - 4\nu s^2 + 4\nu^2 s^4 + 4\nu^2 s^2 - 4\nu^2 s^4
   = 1 - 4\nu(1-\nu)s^2,
\end{aligned}
$$

即 (8.3)。在 $\theta=\pi$（$s=1$）处 $|G(\pi)| = |1-2\nu|$，故 $|G(\theta)|\le 1$ 对一切 $\theta$ 成立当且仅当 $\nu(1-\nu)\ge 0$，即 $0\le\nu\le 1$。

(4) Lax–Wendroff 格式：$G(\theta) = 1 - \mathrm{i}\nu\sin\theta + \nu^2(\cos\theta - 1) = (1 - 2\nu^2 s^2) - \mathrm{i}\nu\sin\theta$。计算模方：

$$
\begin{aligned}
|G(\theta)|^2
  &= (1 - 2\nu^2 s^2)^2 + 4\nu^2 s^2(1-s^2) \\
  &= 1 - 4\nu^2 s^2 + 4\nu^4 s^4 + 4\nu^2 s^2 - 4\nu^2 s^4
   = 1 - 4\nu^2(1-\nu^2)s^4,
\end{aligned}
$$

即 (8.4)。显然 $|G(\theta)|^2 \le 1$ 对一切 $s\in[0,1]$ 成立当且仅当 $\nu^2(1-\nu^2)\ge 0$，即 $|\nu|\le 1$。 $\blacksquare$

热方程的稳定条件 $\Delta t \le \frac{\Delta x^2}{2\kappa}$ 暴露出抛物型显式格式的严苛瓶颈：空间网格加密一倍，时间步长必须缩为原来的 $\frac{1}{4}$。若改用第 7 章的后向 Euler 隐式离散，放大因子化为 $G(\theta) = \bigl(1 + 4r\sin^2(\theta/2)\bigr)^{-1} \in (0,1]$，无条件稳定且高频强衰减；而 Crank–Nicolson 虽也无条件稳定，但其放大因子 $\frac{1-2r\sin^2(\theta/2)}{1+2r\sin^2(\theta/2)}$ 在大 $r$ 下趋于 $-1$，会在初值间断处诱发交替振荡——这正是第 7 章 A 稳定与 L 稳定差异在偏微分方程中的直接映射。

#### 例 8.5（修正方程与数值耗散、色散的精确分解）

为何同样满足稳定性条件的迎风格式会使尖锐波形迅速平滑展宽，而 Lax–Wendroff 却会在阶跃后方拖出振荡波纹？将光滑解 $u(x,t)$ 代入离散格式作 Taylor 展开，再用原方程消去高阶时间导数，即可得到该离散格式以更高阶精度实际逼近的**修正方程**（modified equation）。

对迎风格式 $u(x,t+\Delta t) - u(x,t) + \nu\bigl(u(x,t) - u(x-\Delta x,t)\bigr) = 0$，展开至二阶并除以 $\Delta t$：

$$
u_t + c u_x + \frac{\Delta t}{2} u_{tt} - \frac{c\Delta x}{2} u_{xx} = O(\Delta x^2).
$$

对 $u_t + c u_x = O(\Delta x)$ 求偏导得 $u_{tt} = c^2 u_{xx} + O(\Delta x)$，回代即得迎风法的修正方程：

$$
u_t + c u_x = \frac{c\Delta x}{2}(1-\nu)\,u_{xx} + O(\Delta x^2). \tag{8.5}
$$

右端正系数 $\kappa_{\mathrm{num}} \coloneqq \frac{c\Delta x}{2}(1-\nu) \ge 0$（当 $0\le\nu\le 1$）正是**数值黏性**（人工耗散）：它既是迎风格式稳定的物理机制（当 $\nu>1$ 时变为负扩散，对应逆时热传导而严重失稳），也是将激波与接触间断抹宽的根源。

相反，对二阶 Lax–Wendroff 格式保留至三阶导数并消去 $u_{ttt}=-c^3 u_{xxx}$，修正方程为

$$
u_t + c u_x = -\frac{c\Delta x^2}{6}(1-\nu^2)\,u_{xxx} + O(\Delta x^3). \tag{8.6}
$$

首项误差是*奇数阶色散项* $u_{xxx}$ 而非耗散项：不同波数 $k$ 的 Fourier 分量相速度偏离 $c$（高频滞后），从而在间断后方分离出一串非物理色散波纹。

> [!WARNING] FTCS 对流格式：固定非零 Courant 数时满足依赖域仍可不稳定
> 许多初学者误以为只要步长满足 Courant 数 $|\nu| = |c|\Delta t/\Delta x \le 1$，显式差分格式就必然稳定。命题 8.4(2) 给出了明确反例：线性对流的 FTCS 格式其数值模板 $[x_{j-1}, x_{j+1}]$ 在 $|\nu|\le 1$ 时确实完整覆盖真实特征依赖点 $x_j - c\Delta t$，但计算其修正方程可得
>
> $$
> u_t + c u_x = -\frac{c^2\Delta t}{2} u_{xx} + O(\Delta x^2),
> $$
>
> 右端恒为**负扩散系数**。固定非零 Courant 数时，对 $\sin\theta\ne0$ 的模式，放大因子满足 $|G(\theta)| = \sqrt{1+\nu^2\sin^2\theta} > 1$。这说明 CFL 条件仅是显式格式对所有光滑初值收敛的**必要条件**，绝非充分条件。

## 8.2 双曲守恒律 CFL、有限体积守恒形式、Lax–Wendroff 弱解定理与 Godunov 通量

从气体动力学 Euler 方程到交通流模型，宏观物理量的演化遵循质量、动量与能量的积分平衡。考虑一维标量**双曲守恒律**（hyperbolic conservation law）：

$$
\partial_t u + \partial_x f(u) = 0,
  \qquad u(x,0) = u_0(x), \tag{8.7}
$$

其中光滑函数 $f:{\mathbb{R}}\to{\mathbb{R}}$ 为物理通量，特征波速为 $a(u)\coloneqq f'(u)$。当 $f$ 非线性（如无粘 Burgers 方程 $f(u)=u^2/2$，特征速度 $a(u)=u$）时，沿特征线 $\frac{\mathrm{d} x}{\mathrm{d} t}=f'(u)$ 解保持常值，若 $\max_x(-f''(u_0)u_0')>0$，快波将追上慢波使特征线交叉，导致经典可微解在有限时间 $t_* = \bigl(\max_x (-f''(u_0)u_0')\bigr)^{-1}$ 内破裂，形成间断。为此必须回到积分平衡框架定义弱解。

> [!NOTE] 定义 8.6（分布弱解与 Rankine–Hugoniot 跳跃条件）
> 称局部可积函数 $u \in L^\infty({\mathbb{R}}\times[0,\infty))$ 是守恒律 (8.7) 的**弱解**（weak solution），若对一切紧支光滑测试函数 $\varphi \in C_c^\infty({\mathbb{R}}\times[0,\infty))$，均有
>
> $$
> \int_0^\infty \int_{-\infty}^{\infty}
>   \bigl(u\,\varphi_t + f(u)\,\varphi_x\bigr)\,\mathrm{d} x\,\mathrm{d} t
>   + \int_{-\infty}^{\infty} u_0(x)\,\varphi(x,0)\,\mathrm{d} x = 0. \tag{8.8}
> $$
>
> 若弱解沿光滑曲线 $x = x_s(t)$ 存在跳跃间断，左右极限分别为 $u_L(t)$ 与 $u_R(t)$，则对支集跨过间断线的 $\varphi$ 分部积分立得 **Rankine–Hugoniot 跳跃条件**：间断传播速度 $s(t) \coloneqq x_s'(t)$ 必满足
>
> $$
> s\,(u_R - u_L) = f(u_R) - f(u_L),
>   \qquad \text{即}\quad
>   s = \frac{f(u_R) - f(u_L)}{u_R - u_L}. \tag{8.9}
> $$

在设计任何显式局部数值格式前，必须遵守双曲波传播速度的因果律限制。

> [!IMPORTANT] 命题 8.7（CFL 几何必要条件）
> 设一维显式有限差分/有限体积格式在推进单步 $\Delta t$ 时，单元 $j$ 的新值 $U_j^{n+1}$ 仅依赖相邻模板 $\{U_{j-p}^n, \dots, U_{j+q}^n\}$（$p,q\in{\mathbb{N}}$）。若固定网格比 $\mu = \Delta t/\Delta x$ 使格式对所有光滑初值收敛至特征速度为 $a(u)=f'(u)$ 的双曲问题解，则必须满足**数值依赖域包含真实物理依赖域**，即 **CFL 条件**：
>
> $$
> -q \le \frac{a(u)\Delta t}{\Delta x} \le p
>   \quad\text{（对对称三点模板 $p=q=1$ 即 }\;
>   \max_u |f'(u)|\,\frac{\Delta t}{\Delta x} \le 1\text{）}.
> $$

**证明.** 对常速线性对流 $u_t + a u_x = 0$（设 $a>0$），点 $(x_*, T)$ 处的精确解唯一决定于初值点 $x_0 = x_* - aT$。在固定 $\mu = \Delta t/\Delta x$ 下，经过 $n = T/\Delta t$ 步推进，数值解在 $x_*$ 处所依赖的初值支集为区间 $[x_* - p n\Delta x,\ x_* + q n\Delta x] = [x_* - p T/\mu,\ x_* + q T/\mu]$。若 $a\mu > p$，则物理依赖点 $x_0 = x_* - aT$ 严格位于数值依赖区间左端之外。此时在 $x_0$ 的一个极小邻域内修改初值 $u_0$（该邻域与数值依赖区间无交），所有加密网格上的数值解在 $(x_*, T)$ 处保持不变，而真实解却改变了任意指定的非零增量，故格式不可能收敛。$a<0$ 时同理得 $-q \le a\mu$。对一般光滑通量，在任一常值背景 $\bar u$ 附近取小振幅光滑扰动。若 $a(\bar u)\mu$ 越界，则可令扰动支集围绕 $x_*-a(\bar u)T$，完全避开数值依赖域。振幅充分小时特征线在 $T$ 前不相交，且终点的特征线足点仍处于扰动的非零区，故同样矛盾。 $\blacksquare$

为了在间断出现后仍严格满足控制体守恒律与 Rankine–Hugoniot 跳速，**有限体积法**（FVM）直接对每个控制体单元 $I_j = [x_{j-1/2}, x_{j+1/2}]$（宽度 $\Delta x$）上的积分守恒方程离散。

> [!NOTE] 定义 8.8（守恒型有限体积格式与相容数值通量）
> 记单元平均值 $U_j^n \approx \frac{1}{\Delta x}\int_{x_{j-1/2}}^{x_{j+1/2}} u(x,t_n)\,\mathrm{d} x$，令 $\mu \coloneqq \Delta t/\Delta x$。称显式更新式为**守恒型格式**（conservative scheme），若它可以写成通量差分形式
>
> $$
> U_j^{n+1} = U_j^n - \mu\bigl(F_{j+1/2}^n - F_{j-1/2}^n\bigr), \tag{8.10}
> $$
>
> 其中界面**数值通量** $F_{j+1/2}^n \coloneqq F(U_{j-p+1}^n, \dots, U_{j+q}^n)$（最常见为两点通量 $F(U_j^n, U_{j+1}^n)$）由相邻两单元共享。称数值通量 $F$ 与物理通量 $f$ **相容**（consistent），若对所有常值状态 $u\in{\mathbb{R}}$ 满足 $F(u,\dots,u) = f(u)$ 且 $F$ 在每个变量上局部 Lipschitz 连续。

由于相邻单元 $I_j$ 与 $I_{j+1}$ 严格共享界面通量 $F_{j+1/2}^n$，将 (8.10) 对所有单元求和时，内部通量成对精确抵消，从而天然保持离散总质量守恒。更为深刻的是，只要守恒格式在细化网格时收敛，其极限自动满足弱形式 (8.8) 与正确的激波速度。

> [!IMPORTANT] 定理 8.9（Lax–Wendroff 守恒弱解定理）
> 设 $U_h(x,t)$ 是由相容、Lipschitz 连续的守恒型格式 (8.10)（固定网比 $\mu = \Delta t/\Delta x$）生成的分段常值近似解序列：在单元矩形 $I_j \times [t_n, t_{n+1})$ 上取常值 $U_j^n$。假设当 $\Delta x \to 0$ 时：
>
> 1. 一致有界性：存在常数 $M>0$ 使 $\|U_h\|_{L^\infty} \le M$；
> 2. 强收敛性：存在函数 $u\in L^\infty({\mathbb{R}}\times[0,\infty))$ 使 $U_h \to u$ 在 $L^1_{\mathrm{loc}}({\mathbb{R}}\times[0,\infty))$ 中强收敛（且在紧集上几乎处处收敛），并且初值离散 $U_h(\cdot,0)\to u_0$ 于 $L^1_{\mathrm{loc}}({\mathbb{R}})$。
>
> 则极限函数 $u$ 必为守恒律 (8.7) 的弱解，满足弱形式 (8.8)。特别地，若该弱解沿光滑间断曲线 $x=x_s(t)$ 存在左右极限 $u_L(t)$ 与 $u_R(t)$，则其间断传播速度必然服从 Rankine–Hugoniot 条件 (8.9)；更一般地，当 $u\in BV_{\mathrm{loc}}({\mathbb{R}}\times[0,\infty))$ 时，该跳跃条件在其跳跃集上关于一维 Hausdorff 测度 $\mathcal{H}^1$ 几乎处处对左右近似迹成立。

**证明.** 任取紧支光滑测试函数 $\varphi \in C_c^\infty({\mathbb{R}}\times[0,\infty))$，记网格采样值 $\varphi_j^n \coloneqq \varphi(x_j, t_n)$。为清晰起见以两点数值通量 $F_{j+1/2}^n = F(U_j^n, U_{j+1}^n)$ 为例（多点模板完全相同）。将守恒式 (8.10) 两端乘以 $\varphi_j^n \Delta x$，并对所有 $n\ge 0$ 与 $j\in{\mathbb{Z}}$ 求和（因 $\varphi$ 紧支，仅有限项非零）：

$$
\sum_{n=0}^{\infty}\sum_{j\in{\mathbb{Z}}} \varphi_j^n (U_j^{n+1} - U_j^n)\Delta x
  + \sum_{n=0}^{\infty}\sum_{j\in{\mathbb{Z}}} \varphi_j^n (F_{j+1/2}^n - F_{j-1/2}^n)\Delta t = 0.
$$

对第一项关于时间指标 $n$ 作**分部求和**（Abel 变换），对第二项关于空间指标 $j$ 作分部求和（移位指标并利用 $\varphi$ 的紧支性使无穷远处边界项为零）：

$$
\begin{aligned}
&\sum_{n=0}^{\infty}\sum_{j\in{\mathbb{Z}}} \varphi_j^n (U_j^{n+1} - U_j^n)\Delta x \\
  &\quad= -\sum_{j\in{\mathbb{Z}}} \varphi_j^0 U_j^0 \Delta x
    - \sum_{n=1}^{\infty}\sum_{j\in{\mathbb{Z}}} U_j^n \frac{\varphi_j^n - \varphi_j^{n-1}}{\Delta t}\,\Delta x\Delta t, \\
  &\sum_{n=0}^{\infty}\sum_{j\in{\mathbb{Z}}} \varphi_j^n (F_{j+1/2}^n - F_{j-1/2}^n)\Delta t \\
  &\quad= -\sum_{n=0}^{\infty}\sum_{j\in{\mathbb{Z}}} F_{j+1/2}^n \frac{\varphi_{j+1}^n - \varphi_j^n}{\Delta x}\,\Delta x\Delta t.
\end{aligned}
$$

整理后等价于

$$
\sum_{n=1}^{\infty}\sum_{j\in{\mathbb{Z}}} U_j^n \frac{\varphi_j^n - \varphi_j^{n-1}}{\Delta t}\,\Delta x\Delta t
  + \sum_{n=0}^{\infty}\sum_{j\in{\mathbb{Z}}} F_{j+1/2}^n \frac{\varphi_{j+1}^n - \varphi_j^n}{\Delta x}\,\Delta x\Delta t
  + \sum_{j\in{\mathbb{Z}}} \varphi_j^0 U_j^0 \Delta x = 0. \tag{8.11}
$$

在 $\varphi$ 的紧支集 $K \subset {\mathbb{R}}\times[0,\infty)$ 上，因 $\varphi \in C_c^\infty$，差商一致收敛于偏导数：$\frac{\varphi_j^n-\varphi_j^{n-1}}{\Delta t} = \varphi_t(x,t) + O(\Delta t)$，$\frac{\varphi_{j+1}^n-\varphi_j^n}{\Delta x} = \varphi_x(x,t) + O(\Delta x)$。又由数值通量的相容性与 Lipschitz 连续性（常数记为 $L_F$），在单元矩形上成立

$$
\bigl|F(U_j^n, U_{j+1}^n) - f(U_j^n)\bigr|
  = \bigl|F(U_j^n, U_{j+1}^n) - F(U_j^n, U_j^n)\bigr|
  \le L_F |U_{j+1}^n - U_j^n|.
$$

因为 $U_h \to u$ 于 $L^1(K)$ 且 $L^1$ 平移算子连续，有

$$
\iint_K |U_h(x+\Delta x, t) - U_h(x,t)|\,\mathrm{d} x\,\mathrm{d} t \to 0
  \qquad (\Delta x \to 0).
$$

结合 $\|U_h\|_{L^\infty}\le M$ 及 $f$ 在 $[-M,M]$ 上连续，控制收敛定理保证 $f(U_h) \to f(u)$ 于 $L^1(K)$，进而分段常值通量 $F_h \to f(u)$ 于 $L^1(K)$。令 $\Delta x, \Delta t \to 0$，式 (8.11) 的三项分别收敛至 (8.8) 的三项积分，故 $u$ 为弱解。结合定义 8.6 的分部积分推导，即得任意具左右极限的光滑间断曲线皆服从 Rankine–Hugoniot 跳跃条件 (8.9)；在局部有界变差情形 $u\in BV_{\mathrm{loc}}({\mathbb{R}}\times[0,\infty))$ 下，由 Vol'pert 链式法则与散度定理可同理得出跳跃集上 $\mathcal{H}^1$-几乎处处的近似迹跳跃条件。 $\blacksquare$

若放弃守恒形式 (8.10) 而直接离散拟线性形式 $u_t + f'(u)u_x = 0$，即使格式对光滑解完全相容且稳定，在激波处也会得出严重的伪解。

#### 例 8.10（反例：非守恒迎风格式错算 Burgers 激波速度）

考虑无粘 Burgers 方程 $u_t + (u^2/2)_x = 0$，初值为向右推进的激波 $u_0(x) = 1$（$x<0$）、$u_0(x) = 0$（$x\ge 0$）。由 Rankine–Hugoniot 条件 (8.9)，真实激波速度为 $s = \frac{0 - 1/2}{0 - 1} = \frac{1}{2}$。

现在把方程写成等价的光滑形式 $u_t + u u_x = 0$，并采用看似自然的**非守恒迎风格式**（对 $U_j^n \ge 0$）：

$$
U_j^{n+1} = U_j^n - \mu\, U_j^n\,(U_j^n - U_{j-1}^n),
  \qquad 0 < \mu \le 1.
$$

代入阶跃初值 $U_j^0 = 1$（$j\le 0$）、$U_j^0 = 0$（$j\ge 1$）：

- 对所有 $j\le 0$，$U_j^0 - U_{j-1}^0 = 1 - 1 = 0$，故 $U_j^1 = 1$；
- 对 $j = 1$，虽然左邻差分 $U_1^0 - U_0^0 = -1$ 非零，但前缀系数 $U_1^0 = 0$ 直接将其乘灭，故 $U_1^1 = 0 - \mu\cdot 0\cdot(-1) = 0$；
- 对所有 $j\ge 2$，显然 $U_j^1 = 0$。

数学归纳立刻表明：$U_j^n \equiv U_j^0$ 对一切时间步 $n\ge 0$ 恒成立。无论网格怎样加密，非守恒格式都强收敛至一个**完全静止**（速度 $s_{\mathrm{num}}=0 \neq \frac{1}{2}$）的伪激波，违背了质量守恒。

在众多守恒数值通量中，最具物理洞察力的构造来自**局部 Riemann 问题**的精确解：将第 $n$ 步的单元平均值视为分段常数初值，在每个单元界面 $x_{j+1/2}$ 处精确求解局部间断分解问题，再将演进 $\Delta t$ 后的精确解重新在各单元上作体积平均。

> [!IMPORTANT] 命题 8.11（Godunov 数值通量与凸标量守恒律闭式解）
> 当 CFL 条件 $\max_u |f'(u)|\,\Delta t/\Delta x \le \frac{1}{2}$（对仅求通量的非交互界面放宽至 $\le 1$）成立时，由局部 Riemann 问题精确解 $w(x/t; U_L, U_R)$ 导出的 **Godunov 数值通量**为界面自相似状态处的物理通量 $F^{\mathrm{G}}(U_L, U_R) \coloneqq f\bigl(w(0; U_L, U_R)\bigr)$。对任意光滑标量通量 $f$（特别对凸通量 $f''>0$），它具有统一的极值表达：
>
> $$
> F^{\mathrm{G}}(u_L, u_R) =
>   \begin{cases}
>     \min_{u\in[u_L, u_R]} f(u), & u_L \le u_R, \\[2pt]
>     \max_{u\in[u_R, u_L]} f(u), & u_L > u_R.
>   \end{cases} \tag{8.12}
> $$
>
> 特别地，对无粘 Burgers 方程 $f(u) = u^2/2$，公式 (8.12) 化简为极紧凑的闭式
>
> $$
> F^{\mathrm{G}}(u_L, u_R)
>   = \frac{1}{2}\max\!\bigl(\max(u_L, 0)^2,\ \min(u_R, 0)^2\bigr). \tag{8.13}
> $$

**证明.** 对严格凸通量 $f''>0$，特征速度 $f'(u)$ 严格递增，局部 Riemann 问题仅有两类物理熵解（下节严格证明）：

- **情形 1（$u_L > u_R$，激波）**：特征线汇聚形成跳速为 $s = \frac{f(u_R)-f(u_L)}{u_R-u_L}$ 的激波。若 $s > 0$，界面 $x/t=0$ 落在激波左侧，故 $w(0)=u_L$，且此时 $f(u_L) - f(u_R) = s(u_L-u_R) > 0$；若 $s < 0$，界面落在激波右侧，故 $w(0)=u_R$ 且 $f(u_R) > f(u_L)$。又因 $f$ 严格凸，闭区间 $[u_R, u_L]$ 上的最大值必在端点取到，故统一有 $f(w(0)) = \max(f(u_L), f(u_R)) = \max_{u\in[u_R, u_L]} f(u)$。
- **情形 2（$u_L \le u_R$，稀疏波）**：特征扇展开于 $[f'(u_L), f'(u_R)]$。若 $f'(u_L)\ge 0$，整片稀疏扇右行，$w(0)=u_L$，且 $f$ 在 $[u_L,u_R]$ 上递增故最小值为 $f(u_L)$；若 $f'(u_R)\le 0$，稀疏扇左行，$w(0)=u_R$，且 $f$ 在 $[u_L,u_R]$ 上递减故最小值为 $f(u_R)$；若 $f'(u_L) < 0 < f'(u_R)$（跨音速稀疏波），界面 $x/t=0$ 恰处于唯一满足 $f'(u_s)=0$ 的音速点 $w(0)=u_s$，正是 $f$ 在 $[u_L, u_R]$ 上的最小值。

以上证明了严格凸情形。一般标量通量可用 Riemann 熵解的包络构造：当 $u_L<u_R$ 时，波速由 $f$ 在两态间的下凸包络的斜率给出，零速处选取包络的最小值；其值等于 $f$ 的最小值，因为常数 $\min f$ 是凸下界且在最小点接触 $f$。若最小段为水平线，静止激波两侧通量相同。当 $u_L>u_R$ 时对上凹包络取最大值，同理得 (8.12)。对 Burgers 通量 $f(u)=u^2/2$（$u_s=0$）：当 $u_L\le u_R$ 时，若 $0\in[u_L,u_R]$ 则 $\max(u_L,0)=\min(u_R,0)=0$ 恰给最小值 $0$，若 $0\le u_L\le u_R$ 则给出 $u_L^2/2$，若 $u_L\le u_R\le 0$ 则给出 $u_R^2/2$；当 $u_L > u_R$ 时，逐一核对 $u_L,u_R$ 同正、同负、左正右负三种符号组合均恰得 $\max(u_L^2, u_R^2)/2$，从而 (8.13) 处处成立。 $\blacksquare$

### 8.2.1 双曲守恒律方程组与近似 Riemann 求解器（Roe 与 HLL/HLLC）

实际流体力学与磁流体模拟面对的不是单个标量方程，而是包含质量、动量与能量耦合的向量型双曲守恒律方程组。在每个网格界面精确迭代求解非线性向量 Riemann 问题代价高昂，因此现代有限体积求解器普遍采用基于特征波分解或波速包络的**近似 Riemann 求解器**。

> [!NOTE] 定义 8.12（严格双曲守恒律方程组与特征波分解）
> 设状态向量 $U(x,t)\in{\mathbb{R}}^m$ 与光滑通量 $F:{\mathbb{R}}^m\to{\mathbb{R}}^m$ 满足守恒律方程组
>
> $$
> \partial_t U + \partial_x F(U) = 0, \tag{8.14}
> $$
>
> 记通量 Jacobian 矩阵为 $A(U) \coloneqq DF(U)\in{\mathbb{R}}^{m\times m}$。若对所有物理容许状态 $U$，$A(U)$ 均有 $m$ 个互异实特征值 $\lambda_1(U) < \lambda_2(U) < \cdots < \lambda_m(U)$（以及完备的右、左特征向量矩阵 $R(U)$ 与 $L(U)=R(U)^{-1}$，使 $A(U)=R(U)\Lambda(U)L(U)$），称方程组 (8.14) 为**严格双曲**（strictly hyperbolic）的。
>
> - **典型范例（一维可压缩 Euler 气体动力学方程组）**：取守恒量 $U=(\rho, \rho v, E)^T$、通量 $F(U) = (\rho v, \rho v^2 + p, v(E+p))^T$ 与理想气体状态方程 $p = (\gamma-1)(E - \frac{1}{2}\rho v^2)$（绝热指数 $\gamma>1$，声速 $c = \sqrt{\gamma p/\rho}$）。其三个特征波速为 $\lambda_1 = v-c < \lambda_2 = v < \lambda_3 = v+c$，分别对应左行声波、中间线性退化的**接触间断**（contact discontinuity，跨越时密度跳变而速度与压强连续）与右行声波。
> - **常系数特征解耦与迎风通量**：对线性系统 $U_t + A U_x = 0$，经特征变换 $W \coloneqq L U$ 解耦为 $m$ 个独立标量对流方程 $\partial_t W_p + \lambda_p \partial_x W_p = 0$，回代即得向量迎风通量 $F(U_L,U_R) = \frac{1}{2}(F_L + F_R) - \frac{1}{2}|A|(U_R - U_L)$，其中矩阵绝对值定义为 $|A| \coloneqq R\,\operatorname{diag}(|\lambda_1|,\dots,|\lambda_m|)\,L$。

将特征解耦与控制体波速包络推广至非线性系统 (8.14)，便得到计算流体力学中最核心的两大家族：Roe 线性化求解器与 HLL / HLLC 求解器。

> [!IMPORTANT] 命题 8.13（Roe 求解器的精确单波分辨与 HLL / HLLC 近似通量）
> 设相邻单元左右状态为 $U_L, U_R$，物理通量记为 $F_L = F(U_L),\ F_R = F(U_R)$。
>
> 1. **Roe 近似 Riemann 求解器**（Roe solver）：构造局部线性化矩阵 $\widehat{A} = \widehat{A}(U_L, U_R)\in{\mathbb{R}}^{m\times m}$，使其满足 **Roe 三性质**：(a) 实可对角化（具有完备特征分解 $\widehat{A}=\widehat{R}\widehat{\Lambda}\widehat{L}$）；(b) 相容性 $\widehat{A}(U,U)=DF(U)$；(c) 精确跳变守恒性（Property U）：
>
> $$
> F(U_R) - F(U_L) = \widehat{A}(U_L, U_R)\,(U_R - U_L) \tag{8.15}
> $$
>
>   （对 Euler 方程组，按密度平方根加权的**Roe 平均** $\tilde{v} = \frac{\sqrt{\rho_L}v_L + \sqrt{\rho_R}v_R}{\sqrt{\rho_L}+\sqrt{\rho_R}}$ 与总焓平均 $\tilde{H} = \frac{\sqrt{\rho_L}H_L + \sqrt{\rho_R}H_R}{\sqrt{\rho_L}+\sqrt{\rho_R}}$ 精确满足上述三性质）。定义 **Roe 数值通量**为
>
> $$
> F^{\mathrm{Roe}}(U_L, U_R)
>     \coloneqq \frac{1}{2}(F_L + F_R) - \frac{1}{2}\bigl|\widehat{A}(U_L, U_R)\bigr|(U_R - U_L).
> $$
>
>   则当 $(U_L, U_R)$ 由孤立的熵激波或接触间断连接（因而满足 Rankine–Hugoniot 条件 $F_R - F_L = s(U_R - U_L)$）时，Roe 数值通量*精确*等于对应的 Godunov 精确通量（$s>0$ 时为 $F_L$，$s<0$ 时为 $F_R$）。
> 2. **HLL 与 HLLC 通量**：设左右最快信号波速估计 $S_L \le S_R$ 包络局部 Riemann 问题 $(U_L,U_R)$ 的全部物理波速（特别满足 $S_L \le \min_p\{\lambda_p(U_L),\lambda_p(U_R)\}$ 与 $S_R \ge \max_p\{\lambda_p(U_L),\lambda_p(U_R)\}$，实用中常取含 Roe 特征值的 Einfeldt 估计 $S_L=\min(\lambda_1(U_L),\lambda_1(U_R),\widehat{\lambda}_1)$、$S_R=\max(\lambda_m(U_L),\lambda_m(U_R),\widehat{\lambda}_m)$）。在忽略内部波结构的单中间态假设下，**HLL 通量**（Harten–Lax–van Leer flux）具有无需任何特征分解的闭式表达：
>
> $$
> F^{\mathrm{HLL}}(U_L, U_R) \coloneqq
>     \begin{cases}
>       F_L, & S_L \ge 0, \\[2pt]
>       \dfrac{S_R F_L - S_L F_R + S_L S_R (U_R - U_L)}{S_R - S_L}, & S_L < 0 < S_R, \\[4pt]
>       F_R, & S_R \le 0.
>     \end{cases} \tag{8.16}
> $$
>
>   对 Euler 方程，若波速界确实包络整个熵解波扇，且一阶更新满足波扇不相交的 CFL 限制，HLL 可由波扇平均与凸性得到保正性和离散熵不等式，但因将全部中间波合并为单一平均态 $U_*$ 而严重抹宽接触间断。**HLLC 通量**（HLL-Contact）在 $S_L$ 与 $S_R$ 之间显式恢复中间接触波速 $S_*$，将星区划分为左右两态 $U_{*L}, U_{*R}$，由两侧 Rankine–Hugoniot 跳变关系 $F_{*K} = F_K + S_K(U_{*K} - U_K)$（$K\in\{L,R\}$）及跨接触波的速度压强连续条件唯一确定通量，从而改善接触间断分辨率。HLLC 的保正性与熵稳定性还取决于波速估计及通量构造。

**证明.** (1) 设 $(U_L, U_R)$ 满足孤立间断跳变条件 $F_R - F_L = s(U_R - U_L)$。代入 Roe 性质 (8.15) 得 $\widehat{A}(U_R - U_L) = s(U_R - U_L)$，即向量 $\Delta U \coloneqq U_R - U_L$ 恰为 $\widehat{A}$ 对应于特征值 $s$ 的特征向量。由矩阵绝对值定义立得 $|\widehat{A}|\Delta U = |s|\Delta U$。于是

$$
F^{\mathrm{Roe}}(U_L, U_R)
  = \frac{1}{2}(F_L + F_R) - \frac{1}{2}|s|\Delta U
  = \frac{1}{2}(F_L + F_R) - \frac{1}{2}\operatorname{sign}(s)(F_R - F_L),
$$

当 $s>0$ 时恰为 $F_L$，当 $s<0$ 时恰为 $F_R$，与精确 Godunov 通量一致。需要留意：在跨音速稀疏波（$\lambda_p(U_L) < 0 < \lambda_p(U_R)$）处，$\widehat{\lambda}_p$ 可能逼近零导致耗散不足并允许非物理膨胀激波，工程中须施加 Harten–Hyman 熵修正（在 $|\widehat{\lambda}_p|<\delta$ 内平滑抬高 $|\widehat{\lambda}_p|$）。

(2) 对时空控制体 $[x_L, x_R]\times[0, \Delta t]$（取 $x_L \le S_L\Delta t < 0 < S_R\Delta t \le x_R$）积分守恒律 (8.14)，得波扇内平均态 $U_* = \frac{S_R U_R - S_L U_L + F_L - F_R}{S_R - S_L}$。再仅对左半控制体 $[x_L, 0]\times[0,\Delta t]$ 积分守恒律，得界面通量 $F^{\mathrm{HLL}} = F_L + S_L(U_* - U_L)$；代入 $U_*$ 通分整理即得式 (8.16)，直接验证当 $U_L=U_R=U$ 时 $F^{\mathrm{HLL}}(U,U)=F(U)$ 满足相容性。 $\blacksquare$

## 8.3 熵条件、Godunov 单调性障碍、TVD 与通量限制器

Lax–Wendroff 定理 8.9 保证了守恒格式的极限是弱解，但弱解并不唯一。为了从无穷多弱解中挑选出与黏性极限 $u_t + f(u)_x = \varepsilon u_{xx}$（$\varepsilon\to 0^+$）一致的唯一物理**熵解**，必须引入热力学第二定律的数学对应——凸熵不等式。

> [!NOTE] 定义 8.14（凸熵对、Lax 熵条件与稀疏波）
> 称光滑函数对 $(\eta, q)$ 为守恒律 (8.7) 的**凸熵对**（convex entropy pair），若 $\eta''(u) > 0$ 且**熵通量** $q$ 满足相容关系 $q'(u) = \eta'(u) f'(u)$（本节侧重严格凸光滑熵 $\eta''>0$，与卷三第 17 章一般凸熵 $\eta''\ge 0$ 及 Kruzhkov 熵族完全衔接）。
>
> 1. 弱解 $u$ 称为**熵解**（entropy solution），若 $u(\cdot,t)\to u_0$ 于 $L^1_{\mathrm{loc}}$（$t\downarrow0$），且对任意凸熵对 $(\eta, q)$ 与任意非负测试函数 $0 \le \varphi \in C_c^\infty({\mathbb{R}}\times(0,\infty))$，在分布意义下成立**熵不等式** $\partial_t \eta(u) + \partial_x q(u) \le 0$，即
>
> $$
> \int_0^\infty\int_{-\infty}^{\infty}
>     \bigl(\eta(u)\,\varphi_t + q(u)\,\varphi_x\bigr)\,\mathrm{d} x\,\mathrm{d} t \ge 0. \tag{8.17}
> $$
> 2. 对严格凸通量 $f''>0$，式 (8.17) 在间断处等价于**Lax 特征熵条件**：特征线必须从两侧流入激波而非从激波射出，即
>
> $$
> f'(u_L) > s > f'(u_R).
> $$
> 3. 当 $f'(u_L) < f'(u_R)$ 时，连接两态的唯一物理熵解是连续自相似的**稀疏波**（rarefaction wave）：在扇形区 $f'(u_L) \le x/t \le f'(u_R)$ 内满足 $f'(u(x,t)) = x/t$。

#### 例 8.15（Burgers 方程的膨胀激波排斥与跨音速稀疏波）

对无粘 Burgers 方程 $f(u)=u^2/2$，取二次凸熵 $\eta(u)=u^2/2$，由 $q'(u)=u\cdot u=u^2$ 得熵通量 $q(u)=u^3/3$。对任意以跳速 $s=(u_L+u_R)/2$ 运动的间断，熵产生率集中在间断线上，其强度为

$$
[q] - s[\eta]
  = \frac{u_R^3 - u_L^3}{3} - \frac{u_L+u_R}{2}\cdot\frac{u_R^2 - u_L^2}{2}
  = \frac{(u_R - u_L)^3}{12}.
$$

熵不等式 $\partial_t\eta + \partial_x q \le 0$ 要求 $[q] - s[\eta] \le 0$，即 $(u_R-u_L)^3 \le 0 \iff u_L \ge u_R$。若给定左低右高初值 $u_L=0, u_R=1$，虽然以速度 $s=1/2$ 运动的“膨胀激波”满足弱形式 (8.8)，但它产生正熵率 $+1/12 > 0$，违背热力学不可逆性；唯一物理熵解是连续稀疏波 $u(x,t) = \operatorname{clip}(x/t, 0, 1)$，在扇形边缘连续且分片光滑，故分布意义下熵产生为零。

既然低阶迎风/Godunov 格式耗散过大，而二阶 Lax–Wendroff 又会在激波附近产生显著伪振荡，自然的问题是：是否存在一个*线性*二阶以上精度的格式，同时能保证永不产生新的极值或虚假振荡？下面的经典定理给出了否定的回答。

> [!IMPORTANT] 定理 8.16（Godunov 单调性障碍定理）
> 考虑求解线性对流方程 $u_t + c u_x = 0$（固定非整数 Courant 数 $\nu = c\Delta t/\Delta x \notin {\mathbb{Z}}$）的任意常系数线性两层格式
>
> $$
> U_j^{n+1} = \sum_{k=-p}^{q} c_k U_{j+k}^n.
> $$
>
> 若该格式**保单调性**（monotone / monotonicity-preserving，即单调初值在一步推进后仍单调），则：
>
> 1. 所有系数必非负：$c_k \ge 0$（对一切 $k$）；
> 2. 该格式的空间–时间精度**至多为一阶**。任何二阶及以上精度的线性格式必然破坏单调性，在间断附近产生非物理超调或下冲。

**证明.** (1) 为检验保单调性，取单调递增阶跃初值 $U_j^0 = 0$（$j < m$）、$U_j^0 = 1$（$j \ge m$）。由保单调性要求对任意 $j$ 有 $U_{j+1}^1 - U_j^1 \ge 0$。将格式展开得

$$
U_{j+1}^1 - U_j^1
  = \sum_{k=-p}^{q} c_k \bigl(U_{j+1+k}^0 - U_{j+k}^0\bigr)
  = c_{m - j - 1},
$$

因差分 $U_{j+1+k}^0 - U_{j+k}^0$ 仅在 $j+1+k=m$ 时为 $1$、其余全为 $0$。令 $j$ 遍历整数，立得对所有 $k$ 必有 $c_k \ge 0$。

(2) 将精确解 $u(x,t) = \phi(x - c(t-t_n))$ 代入格式作 Taylor 展开：

$$
\begin{aligned}
u(x_j, t_n + \Delta t)
  &= \phi(x_j - \nu\Delta x)
   = \phi(x_j) - \nu\Delta x\,\phi'(x_j) + \frac{\nu^2\Delta x^2}{2}\,\phi''(x_j) + O(\Delta x^3), \\
  \sum_{k} c_k u(x_{j+k}, t_n)
  &= \Bigl(\sum_k c_k\Bigr)\phi(x_j) + \Bigl(\sum_k k c_k\Bigr)\Delta x\,\phi'(x_j)
   + \Bigl(\sum_k k^2 c_k\Bigr)\frac{\Delta x^2}{2}\,\phi''(x_j) + O(\Delta x^3).
\end{aligned}
$$

要使格式达到二阶精度，零阶、一阶、二阶矩系数必须逐项匹配：

$$
\sum_k c_k = 1, \qquad
  \sum_k k c_k = -\nu, \qquad
  \sum_k k^2 c_k = \nu^2.
$$

因为 $c_k \ge 0$ 且 $\sum_k c_k = 1$，可将 $\{c_k\}$ 视作取值为整数的离散随机变量 $K$ 的概率分布。上三式即 $\mathbb{E}[K]=-\nu$ 且 $\mathbb{E}[K^2]=\nu^2$，从而方差

$$
\operatorname{Var}(K) = \sum_k c_k (k + \nu)^2 = \mathbb{E}[K^2] - (\mathbb{E}[K])^2 = \nu^2 - \nu^2 = 0.
$$

由于每项 $c_k(k+\nu)^2 \ge 0$，必有所有非零系数仅能集中在 $k = -\nu$ 处；而 $\nu \notin {\mathbb{Z}}$，对所有整数 $k$ 均有 $(k+\nu)^2 > 0$，矛盾。这证明任何线性保单调格式都必然残存严格正的数值扩散系数 $\frac{1}{2}\operatorname{Var}(K)\Delta x^2/\Delta t > 0$，精度至多为一阶。 $\blacksquare$

#### 例 8.17（反例：Lax–Wendroff 破坏单调性的显式机制）

将二阶 Lax–Wendroff 格式改写为系数形式 $U_j^{n+1} = c_{-1}U_{j-1}^n + c_0 U_j^n + c_1 U_{j+1}^n$，三个系数分别为

$$
c_{-1} = \frac{\nu(1+\nu)}{2}, \qquad
  c_0 = 1 - \nu^2, \qquad
  c_1 = -\frac{\nu(1-\nu)}{2}.
$$

对任意 $0 < \nu < 1$，右邻系数 $c_1 = -\frac{\nu(1-\nu)}{2} < 0$ 严格为负。若取单调阶跃初值 $U_j^0 = 0$（$j\le 0$）、$U_j^0 = 1$（$j\ge 1$），仅推进 $1$ 步便在 $j=0$ 处产生负下冲 $U_0^1 = c_1 < 0$（如 $\nu=0.5$ 时 $U_0^1 = -0.125$）。随着时间推进，这一越界不断向波后色散扩散，演化为经典 Gibbs 型伪振荡，在气体动力学中甚至会导致非物理负密度或负压强而使数值计算中断。

突破 Godunov 障碍的唯一出路，是放弃“线性”假设——构造**非线性自适应格式**：在解光滑处自动保持二阶精度，而在间断附近非线性切换回单调无振荡行为。度量振荡的核心标尺是解的离散**总变差**（total variation）：

$$
\mathrm{TV}(U^n) \coloneqq \sum_{j\in{\mathbb{Z}}} |U_{j+1}^n - U_j^n|.
$$

若格式对任意初值满足 $\mathrm{TV}(U^{n+1}) \le \mathrm{TV}(U^n)$，则称其为**总变差不增**（TVD）格式。若格式保持两端远场值，则单调数据的总变差已等于两端值之差，TVD 因而保持其单调性。对一般数据，仅凭全局总变差不增不能断言局部极值个数不增。再结合解的一致有界性、时间方向的平移估计与 Helly 选择定理，可提供 Lax–Wendroff 定理 8.9 所需的 $L^1_{\mathrm{loc}}$ 紧致性。

> [!IMPORTANT] 引理 8.18（Harten TVD 增量引理）
> 设守恒格式可以写成依赖当前解的增量形式
>
> $$
> U_j^{n+1} = U_j^n - C_{j-1/2}\,\Delta U_{j-1/2}^n + D_{j+1/2}\,\Delta U_{j+1/2}^n, \tag{8.18}
> $$
>
> 其中 $\Delta U_{j+1/2}^n \coloneqq U_{j+1}^n - U_j^n$，系数 $C_{j-1/2}, D_{j+1/2}$ 可非线性依赖于 $U^n$。若对一切 $j\in{\mathbb{Z}}$ 满足
>
> $$
> C_{j+1/2} \ge 0, \qquad
>   D_{j+1/2} \ge 0, \qquad
>   C_{j+1/2} + D_{j+1/2} \le 1, \tag{8.19}
> $$
>
> 则该格式必为 TVD：$\mathrm{TV}(U^{n+1}) \le \mathrm{TV}(U^n)$。

**证明.** 将 (8.18) 分别在 $j+1$ 与 $j$ 处相减，整理各项系数：

$$
\begin{aligned}
\Delta U_{j+1/2}^{n+1}
  &= U_{j+1}^{n+1} - U_j^{n+1} \\
  &= \bigl(1 - C_{j+1/2} - D_{j+1/2}\bigr)\Delta U_{j+1/2}^n
     + C_{j-1/2}\Delta U_{j-1/2}^n + D_{j+3/2}\Delta U_{j+3/2}^n.
\end{aligned}
$$

条件 (8.19) 保证括号内外的三个系数全部非负。两边取绝对值并应用三角不等式，再对所有 $j\in{\mathbb{Z}}$ 求和并平移指标（令 $j-1\to j$ 与 $j+1\to j$）：

$$
\begin{aligned}
\mathrm{TV}(U^{n+1})
  &\le \sum_{j\in{\mathbb{Z}}} \bigl(1 - C_{j+1/2} - D_{j+1/2}\bigr)|\Delta U_{j+1/2}^n| \\
  &\quad + \sum_{j\in{\mathbb{Z}}} C_{j-1/2}|\Delta U_{j-1/2}^n|
         + \sum_{j\in{\mathbb{Z}}} D_{j+3/2}|\Delta U_{j+3/2}^n| \\
  &= \sum_{j\in{\mathbb{Z}}} \bigl(1 - C_{j+1/2} - D_{j+1/2} + C_{j+1/2} + D_{j+1/2}\bigr)|\Delta U_{j+1/2}^n| \\
  &= \sum_{j\in{\mathbb{Z}}} |\Delta U_{j+1/2}^n| = \mathrm{TV}(U^n).
\end{aligned}
$$ $\blacksquare$

利用 Harten 引理，可通过**通量限制器**（flux limiter）或 **MUSCL 分段线性重构**将低阶单调通量与高阶通量非线性融合。

> [!IMPORTANT] 命题 8.19（通量限制器与 Sweby TVD 区域、MUSCL 重构）
> 考虑线性对流方程 $u_t + c u_x = 0$（$c>0$，$0 < \nu \le 1$）的高分辨率守恒通量：将迎风通量 $F_L = c U_j$ 与 Lax–Wendroff 通量 $F_H = c U_j + \frac{c(1-\nu)}{2}(U_{j+1}-U_j)$ 以**限制器函数** $\phi(r)$ 融合：
>
> $$
> F_{j+1/2}^n = c U_j^n + \frac{c(1-\nu)}{2}\,\phi(r_j^n)\,(U_{j+1}^n - U_j^n). \tag{8.20}
> $$
>
> 此处当 $U_{j+1}^n \neq U_j^n$ 时定义光滑度比值 $r_j^n \coloneqq \frac{U_j^n - U_{j-1}^n}{U_{j+1}^n - U_j^n}$；当相邻网格值相等即 $U_{j+1}^n = U_j^n$ 时，直接约定式 (8.20) 中的通量修正项 $\phi(r_j^n)(U_{j+1}^n - U_j^n) = 0$，从而避免常值区与平台边缘的除零奇异。
>
> 1. 若 $\phi(r) = 0$（$r\le 0$）且对所有 $r>0$ 满足 $0 \le \phi(r) \le \min(2r, 2)$（称 **Sweby TVD 区域**），则格式 (8.20) 对一切 $0<\nu\le 1$ 严格 TVD；若进一步在 $r=1$ 处满足 $\phi(1)=1$ 且 Lipschitz 连续，则在光滑非极值区达到二阶精度。
> 2. 典型 TVD 限制器包括：**minmod** $\phi_{\mathrm{mm}}(r) = \max(0, \min(1, r))$、**superbee** $\phi_{\mathrm{sb}}(r) = \max(0, \min(2r,1), \min(r,2))$ 与 **van Leer** $\phi_{\mathrm{vL}}(r) = \frac{r+|r|}{1+|r|}$。
> 3. 对一般非线性守恒律，采用 **MUSCL 分段线性重构**：在单元 $I_j$ 内取受限斜率 $\sigma_j = \operatorname{minmod}(\Delta U_{j-1/2}, \Delta U_{j+1/2})$，重构界面左右迹 $U_{j+1/2}^- = U_j + \frac{1}{2}\sigma_j$、$U_{j+1/2}^+ = U_{j+1} - \frac{1}{2}\sigma_{j+1}$ 后代入 Godunov 通量 $F^{\mathrm{G}}(U_{j+1/2}^-, U_{j+1/2}^+)$，再配合二阶强稳定保持 Runge–Kutta（SSP-RK2，即 Heun 法）：
>
> $$
> U^{(1)} = U^n + \Delta t\,\mathcal{F}(U^n), \qquad
>     U^{n+1} = \frac{1}{2} U^n + \frac{1}{2}\bigl(U^{(1)} + \Delta t\,\mathcal{F}(U^{(1)})\bigr).
> $$
>
>   只要前向 Euler 步在 $\Delta t \le \Delta t_{\mathrm{FE}}$ 下 TVD，SSP-RK2 作为两步 TVD 更新的凸组合必保持 $\mathrm{TV}(U^{n+1}) \le \mathrm{TV}(U^n)$。

**证明.** 记修正增量 $\psi_j^n \coloneqq \phi(r_j^n)\Delta U_{j+1/2}^n$，依上述约定当 $\Delta U_{j+1/2}^n = 0$ 时 $\psi_j^n = 0$。将 (8.20) 代入守恒更新得

$$
U_j^{n+1} - U_j^n
  = -\nu\,\Delta U_{j-1/2}^n
    - \frac{\nu(1-\nu)}{2}\bigl(\psi_j^n - \psi_{j-1}^n\bigr).
$$

将其改写为 Harten 增量形式 (8.18) 并取 $D_{j+1/2}\equiv 0$。当 $\Delta U_{j-1/2}^n = 0$ 时，必有 $\psi_{j-1}^n = 0$；至于 $\psi_j^n$，若 $\Delta U_{j+1/2}^n = 0$ 则依约定为零，若 $\Delta U_{j+1/2}^n \neq 0$ 则 $r_j^n = 0$ 从而 $\phi(0)=0$，故恒有 $\psi_j^n = 0$ 与 $U_j^{n+1}-U_j^n = 0$，任取 $C_{j-1/2} = \nu\in[0,1]$ 即满足增量形式。当 $\Delta U_{j-1/2}^n \neq 0$ 时，令 $\theta_j^n \coloneqq \psi_j^n / \Delta U_{j-1/2}^n$：若 $\Delta U_{j+1/2}^n \neq 0$ 则 $\theta_j^n = \phi(r_j^n)/r_j^n$，若 $\Delta U_{j+1/2}^n = 0$ 则 $\theta_j^n = 0$，这与由 $|\phi(r)|\le 2$ 导出的极限 $\lim_{|r|\to\infty}\phi(r)/r = 0$ 完全相容；同时 $\psi_{j-1}^n/\Delta U_{j-1/2}^n = \phi(r_{j-1}^n)$。于是系数统一写为

$$
C_{j-1/2} = \nu\left[1 + \frac{1-\nu}{2}\bigl(\theta_j^n - \phi(r_{j-1}^n)\bigr)\right].
$$

当 $0 \le \phi(r) \le 2$ 且对一切 $r>0$ 有 $0 \le \phi(r)/r \le 2$、对 $r\le 0$ 有 $\phi(r)=0$ 时，恒满足 $\theta_j^n\in[0,2]$ 与 $\phi(r_{j-1}^n)\in[0,2]$，故 $-2 \le \theta_j^n - \phi(r_{j-1}^n) \le 2$，进而

$$
C_{j-1/2} \ge \nu\bigl(1 - (1-\nu)\bigr) = \nu^2 \ge 0, \qquad
  C_{j-1/2} \le \nu\bigl(1 + (1-\nu)\bigr) = 2\nu - \nu^2 \le 1.
$$

由引理 8.18 立即得 $\mathrm{TV}(U^{n+1}) \le \mathrm{TV}(U^n)$。当解光滑且一阶导数非零时，$r_j = 1 + O(\Delta x)$，由 $\phi(1)=1$ 与 Lipschitz 连续性知 $\phi(r_j)=1+O(\Delta x)$，又有 $r_j-r_{j-1}=O(\Delta x^2)$，故相邻界面的 $\phi$ 值之差为 $O(\Delta x^2)$。数值通量与 Lax–Wendroff 之差为 $O(\Delta x^2)$，取相邻差后为 $O(\Delta x^3)$，故精度恢复二阶（而在极值点 $r_j \le 0$ 处 $\phi(r_j)=0$ 退回一阶迎风以阻止新极值诞生）。

对于 (3) 中的 SSP-RK2，因 $\mathrm{TV}(\cdot)$ 是半范数满足三角不等式与正齐次性，若记前向 Euler 算子 $\mathcal{E}(U)\coloneqq U+\Delta t\mathcal{F}(U)$ 满足 $\mathrm{TV}(\mathcal{E}(U))\le\mathrm{TV}(U)$，则

$$
\mathrm{TV}(U^{n+1}) = \mathrm{TV}\!\left(\frac{1}{2}U^n + \frac{1}{2}\mathcal{E}(\mathcal{E}(U^n))\right)
  \le \frac{1}{2}\mathrm{TV}(U^n) + \frac{1}{2}\mathrm{TV}(\mathcal{E}(\mathcal{E}(U^n))) \le \mathrm{TV}(U^n).
$$ $\blacksquare$

表 8.1 汇总了四类经典双曲格式的核心数学性质，展示精度、耗散、单调性与激波分辨力之间的内在权衡。




**表 8.1：四类经典双曲守恒律格式核心特性对比（$\nu = \max|f'(u)|\Delta t/\Delta x$）**


| 格式类别 | 光滑精度 | TVD / 熵解 | 激波表现与主要特征 |
| --- | --- | --- | --- |
| Lax–Friedrichs | $1$ 阶 | 是（$\nu\le 1$） | 强数值黏性，激波与接触间断严重抹宽 |
| 迎风 / Godunov | $1$ 阶 | 是（$\nu\le 1$） | 精确解局部 Riemann 问题，无振荡但一阶耗散 |
| Lax–Wendroff | $2$ 阶 | 否 | 光滑区精确，但激波后方出现 Gibbs 色散振荡 |
| TVD MUSCL | 非极值区 $2$ 阶 | 依通量与步长而定 | 极值处自适应限幅，兼得锐利激波与无振荡 |

### 8.3.1 高阶激波捕捉：WENO 非线性权重重构

尽管 TVD MUSCL 格式突破了线性格式的一阶障碍，但 Osher–Chakravarthy 定理表明：任意严格 TVD 格式在光滑局部极值点处（因斜率比 $r_j\le 0$ 迫使限制器归零）均不可避免地退化为一阶精度，从而削平波峰并限制了向三阶、五阶以上扩展。为了在光滑区（含光滑极值）保持一致高阶精度，同时在激波处实质消除 Gibbs 振荡，现代计算流体力学广泛采用**加权本质无振荡（WENO）格式**（Weighted Essentially Non-Oscillatory scheme）。

> [!IMPORTANT] 命题 8.20（五阶 WENO（WENO5）重构与 Jiang–Shu 非线性权重机制）
> 针对一维有限体积单元均值 $\{U_j\}$，在五点大模板 $\{I_{j-2}, I_{j-1}, I_j, I_{j+1}, I_{j+2}\}$ 上重构界面左侧点值 $u_{j+1/2}^-$：
>
> 1. **三组候选子模板重构**：在三个三点子模板 $S_k = \{I_{j+k-2}, I_{j+k-1}, I_{j+k}\}$（$k=0,1,2$）上构造唯一匹配单元均值的二次多项式 $p_k(x)$，其在右界面 $x_{j+1/2}$ 处的三阶精度点值分别为
>
> $$
> \begin{aligned}
> u_{j+1/2}^{(0)} &= \frac{1}{3}U_{j-2} - \frac{7}{6}U_{j-1} + \frac{11}{6}U_j, \\
>     u_{j+1/2}^{(1)} &= -\frac{1}{6}U_{j-1} + \frac{5}{6}U_j + \frac{1}{3}U_{j+1}, \\
>     u_{j+1/2}^{(2)} &= \frac{1}{3}U_j + \frac{5}{6}U_{j+1} - \frac{1}{6}U_{j+2}.
> \end{aligned}
> $$
>
>   以线性最优权重 $d_0 = \frac{1}{10},\ d_1 = \frac{6}{10},\ d_2 = \frac{3}{10}$ 作凸组合 $\sum_{k=0}^2 d_k u_{j+1/2}^{(k)}$ 恰好重现五点模板的唯一五阶精度重构 $u(x_{j+1/2}) + O(\Delta x^5)$。
> 2. **Jiang–Shu 光滑度指标与非线性权重**：定义每个候选多项式在单元 $I_j$ 内的归一化 $H^2$ 振荡能量作为**光滑度指标**（smoothness indicator）$\beta_k \coloneqq \sum_{\ell=1}^2 \int_{I_j} \Delta x^{2\ell-1} \bigl(p_k^{(\ell)}(x)\bigr)^2\,\mathrm{d} x$：
>
> $$
> \begin{aligned}
> \beta_0 &= \frac{13}{12}(U_{j-2}-2U_{j-1}+U_j)^2 + \frac{1}{4}(U_{j-2}-4U_{j-1}+3U_j)^2, \\
>     \beta_1 &= \frac{13}{12}(U_{j-1}-2U_j+U_{j+1})^2 + \frac{1}{4}(U_{j-1}-U_{j+1})^2, \\
>     \beta_2 &= \frac{13}{12}(U_j-2U_{j+1}+U_{j+2})^2 + \frac{1}{4}(3U_j-4U_{j+1}+U_{j+2})^2.
> \end{aligned}
> $$
>
>   取极小正参数 $\varepsilon > 0$ 防止分母为零，定义非线性权重
>
> $$
> \alpha_k \coloneqq \frac{d_k}{(\varepsilon + \beta_k)^2},
>     \qquad
>     \omega_k \coloneqq \frac{\alpha_k}{\sum_{r=0}^2 \alpha_r},
>     \qquad
>     u_{j+1/2}^- \coloneqq \sum_{k=0}^2 \omega_k\, u_{j+1/2}^{(k)}. \tag{8.21}
> $$
>
>   在渐近收敛分析中选取与网格尺度匹配的 $\varepsilon = O(\Delta x^2)$，则：(a) 在无间断且 $u'(x_j)\neq 0$ 的光滑区域，$\omega_k = d_k + O(\Delta x^2)$，重构 (8.21) 严格保持**五阶精度** $u_{j+1/2}^- = u(x_{j+1/2}) + O(\Delta x^5)$；(b) 若某子模板 $S_k$ 跨过激波间断使 $\beta_k = \Theta(1)$，而另一子模板 $S_r$ 保持光滑使 $\beta_r = O(\Delta x^2)$，则 $\omega_k / \omega_r = O(\Delta x^4)\to 0$，格式自动屏蔽跨激波模板、退化至光滑侧的本质无振荡三阶重构。实际固定网格计算中常直接取极小常数 $\varepsilon \sim 10^{-6}$：在 $\varepsilon \ll \beta_r \ll \beta_k$ 的预渐近区权重比仍按 $O(\Delta x^4)$ 衰减，而在 $\Delta x\to 0$ 极限或分段常值激波两侧的 $\beta_r=0$ 情形下，权重比收敛于极小的正常数 $\frac{d_k}{d_r}\bigl(\frac{\varepsilon}{\varepsilon+\beta_k}\bigr)^2 = O(\varepsilon^2)$，虽非严格趋零却已在数值上实质压制跨激波振荡。

**证明.** 在光滑区域将各单元均值在 $x_j$ 处作 Taylor 展开，易验证三个子重构均满足 $u_{j+1/2}^{(k)} = u(x_{j+1/2}) + c_k \Delta x^3 + O(\Delta x^4)$，且线性最优组合满足 $\sum_{k=0}^2 d_k u_{j+1/2}^{(k)} = u(x_{j+1/2}) + O(\Delta x^5)$。对三个光滑度指标展开主项：二阶差分为 $u''(x_j)\Delta x^2 + O(\Delta x^3)$，而三个一阶导数差分中 $\Delta x^2$ 项精确抵消、皆为 $\pm 2u'(x_j)\Delta x + O(\Delta x^3)$，因此三者共享相同首项

$$
\beta_k = \bigl(u'(x_j)\,\Delta x\bigr)^2 + O(\Delta x^4)
  = \bigl(u'(x_j)\,\Delta x\bigr)^2\bigl(1 + O(\Delta x^2)\bigr)
  \qquad (u'(x_j)\neq 0).
$$

当 $\varepsilon = c\,\Delta x^2$（$c\ge 0$）且 $u'(x_j)\neq 0$ 时，$\varepsilon + \beta_k = \bigl(c + u'(x_j)^2\bigr)\Delta x^2\bigl(1 + O(\Delta x^2)\bigr)$ 的首项与 $k$ 无关，代入 (8.21) 消去公因子后立得 $\omega_k = d_k + O(\Delta x^2)$；即使取固定常数 $\varepsilon > 0$，由于各 $\beta_k$ 之差为 $O(\Delta x^4)$，同样满足 $\omega_k = d_k + O(\Delta x^2)$。结合 $\sum_{k=0}^2(\omega_k - d_k) = 1 - 1 = 0$，计算总重构误差：

$$
\begin{aligned}
u_{j+1/2}^- - u(x_{j+1/2})
  &= \sum_{k=0}^2 d_k u_{j+1/2}^{(k)} - u(x_{j+1/2})
     + \sum_{k=0}^2 (\omega_k - d_k)\bigl(u_{j+1/2}^{(k)} - u(x_{j+1/2})\bigr) \\
  &= O(\Delta x^5) + \sum_{k=0}^2 O(\Delta x^2)\cdot O(\Delta x^3) = O(\Delta x^5).
\end{aligned}
$$

当间断穿越 $S_k$ 时，差分跳变为 $O(1)$ 使 $\beta_k = \Theta(1)$，而完全处于光滑侧的子模板 $S_r$ 保持 $\beta_r = O(\Delta x^2)$，此时精确有 $\frac{\omega_k}{\omega_r} = \frac{d_k}{d_r}\bigl(\frac{\varepsilon+\beta_r}{\varepsilon+\beta_k}\bigr)^2$。若取尺度相关参数 $\varepsilon = O(\Delta x^2)$，则分子为 $O(\Delta x^2)$ 而分母为 $\Theta(1)$，故 $\omega_k/\omega_r = O(\Delta x^4)\to 0$；若 $\varepsilon > 0$ 保持固定常数，则在 $\varepsilon \ll \beta_r \ll \beta_k$ 区域呈现 $O(\Delta x^4)$ 衰减，而在 $\Delta x\to 0$ 或 $\beta_r=0$ 时趋于正定小量 $\frac{d_k}{d_r}\bigl(\frac{\varepsilon}{\varepsilon+\beta_k}\bigr)^2 = O(\varepsilon^2)$。实用中将 WENO5 空间重构（向量方程组沿 Roe 局部特征方向逐分量执行）与三阶强稳定保持 Runge–Kutta（SSP-RK3）配对，并在光滑极值点处可改用 WENO-Z 全局指示子 $\tau_5 \coloneqq |\beta_0-\beta_2|$ 避免退阶。 $\blacksquare$

## 8.4 数值实验：无粘 Burgers 激波、稀疏波与高分辨率格式对比

本节以纯 Python（NumPy）实现一维无粘 Burgers 方程 $u_t + (u^2/2)_x = 0$ 的多格式对比实验（在计算流体力学与气象模拟的工业生产中，高维非结构网格上的同类有限体积与间断 Galerkin 求解常由 `CLAWPACK`、`OpenFOAM` 等框架实现）。在区间 $[0,1]$（$N=200$ 格，$\Delta x=0.005$，$\Delta t = 0.4\Delta x$，演进 $200$ 步至 $T=0.4$）上同台检验两类典型 Riemann 初值：

1. **激波测试**（$u_L=1, u_R=0$，初值间断位于 $x_0=0.25$，理论激波位置 $x_s(0.4)=0.45$、理论质量 $0.45$）：对比守恒 Godunov（迎风）、Lax–Friedrichs、Richtmyer 两步 Lax–Wendroff、minmod MUSCL + SSP-RK2 四种守恒格式以及例 8.10 的非守恒迎风格式，量化质量守恒误差、激波位置误差、总变差 $\mathrm{TV}$ 与极值越界；
2. **跨音速稀疏波测试**（$u_L=-0.5, u_R=1.0$，初值间断位于 $x_0=0.35$，含音速点 $u=0$）：将上述四种守恒格式与精确熵解 $u_{\mathrm{ex}}(x,T)=\operatorname{clip}((x-0.35)/T, -0.5, 1.0)$ 作对比，量化 $L^1$ 误差与 $\mathrm{TV}$ 单调性。

### 1D 无粘 Burgers 激波与跨音速稀疏波五格式同台对照

```python
import numpy as np

N = 200
dx = 1.0 / N
x = (np.arange(N) + 0.5) * dx
mu = 0.4
dt = mu * dx
steps = 200
T = steps * dt

def f_burgers(u):
    return 0.5 * u * u

def godunov_flux(uL, uR):
    return 0.5 * np.maximum(np.maximum(uL, 0.0) ** 2,
                            np.minimum(uR, 0.0) ** 2)

def lf_flux(uL, uR):
    avg = 0.5 * (f_burgers(uL) + f_burgers(uR))
    return avg - 0.5 * (uR - uL) / mu

def minmod(a, b):
    s = np.sign(a) * np.minimum(np.abs(a), np.abs(b))
    return np.where(a * b > 0.0, s, 0.0)

def rhs_godunov(u, bL, bR):
    v = np.concatenate([[bL], u, [bR]])
    F = godunov_flux(v[:-1], v[1:])
    return -(F[1:] - F[:-1]) / dx

def rhs_muscl(u, bL, bR):
    v = np.concatenate([[bL, bL], u, [bR, bR]])
    s = minmod(v[1:-1] - v[:-2], v[2:] - v[1:-1])
    uL = v[1:-2] + 0.5 * s[:-1]
    uR = v[2:-1] - 0.5 * s[1:]
    F = godunov_flux(uL, uR)
    return -(F[1:] - F[:-1]) / dx

def run_scheme(u0, bL, bR, mode):
    u = u0.copy()
    for _ in range(steps):
        if mode == "Godunov":
            u = u + dt * rhs_godunov(u, bL, bR)
        elif mode == "Lax-F":
            v = np.concatenate([[bL], u, [bR]])
            F = lf_flux(v[:-1], v[1:])
            u = u - mu * (F[1:] - F[:-1])
        elif mode == "Lax-W":
            v = np.concatenate([[bL], u, [bR]])
            uh = 0.5 * (v[:-1] + v[1:]) - 0.5 * mu * (
                f_burgers(v[1:]) - f_burgers(v[:-1]))
            F = f_burgers(uh)
            u = u - mu * (F[1:] - F[:-1])
        elif mode == "MUSCL":
            u1 = u + dt * rhs_muscl(u, bL, bR)
            u2 = u1 + dt * rhs_muscl(u1, bL, bR)
            u = 0.5 * (u + u2)
        elif mode == "NonCons":
            v = np.concatenate([[bL], u])
            u = u - mu * np.maximum(u, 0.0) * (u - v[:-1])
    return u

def tv(u):
    return float(np.sum(np.abs(np.diff(u))))

# 实验 1: 激波 (uL=1, uR=0, 精确位置 xs=0.45, 质量 M=0.45)
u0_s = np.where(x < 0.25, 1.0, 0.0)
xs_ex = 0.25 + 0.5 * T
print("Shock (xs_ex=0.450, TV0=1.000):")
for m in ("Godunov", "Lax-F", "Lax-W", "MUSCL", "NonCons"):
    u = run_scheme(u0_s, 1.0, 0.0, m)
    xs = float(dx * np.sum(u > 0.5))
    m_err = abs(float(dx * np.sum(u)) - xs_ex)
    print(f"{m:7s} xs={xs:.3f} merr={m_err:.1e} "
          f"TV={tv(u):.3f} max={u.max():.3f}")
    if m in ("Godunov", "Lax-F", "MUSCL"):
        assert m_err < 1e-12 and tv(u) <= 1.0 + 1e-12
    if m == "Lax-W":
        assert m_err < 1e-12 and tv(u) > 1.05
        assert u.max() > 1.02
    if m == "NonCons":
        assert abs(xs - 0.25) < 1e-12

# 实验 2: 跨音速稀疏波 (uL=-0.5, uR=1.0, 含音速点 u=0)
u0_r = np.where(x < 0.35, -0.5, 1.0)
u_ex = np.clip((x - 0.35) / T, -0.5, 1.0)
print("Transonic rarefaction (TV0=1.500):")
errs = {}
for m in ("Godunov", "Lax-F", "Lax-W", "MUSCL"):
    u = run_scheme(u0_r, -0.5, 1.0, m)
    l1 = float(dx * np.sum(np.abs(u - u_ex)))
    errs[m] = l1
    print(f"{m:7s} L1={l1:.4e} TV={tv(u):.3f}")
    if m in ("Godunov", "Lax-F", "MUSCL"):
        assert tv(u) <= 1.5 + 1e-12
assert errs["MUSCL"] < errs["Godunov"] < errs["Lax-F"]
```

**实际运行输出与解读**：

```text
Shock (xs_ex=0.450, TV0=1.000):
Godunov xs=0.450 merr=2.8e-16 TV=1.000 max=1.000
Lax-F   xs=0.450 merr=5.6e-17 TV=1.000 max=1.000
Lax-W   xs=0.450 merr=0.0e+00 TV=2.477 max=1.442
MUSCL   xs=0.450 merr=0.0e+00 TV=1.000 max=1.000
NonCons xs=0.250 merr=2.0e-01 TV=1.000 max=1.000
Transonic rarefaction (TV0=1.500):
Godunov L1=1.3054e-02 TV=1.500
Lax-F   L1=4.1805e-02 TV=1.497
Lax-W   L1=3.1209e-03 TV=1.500
MUSCL   L1=3.2171e-03 TV=1.500
```

实验数据展示了守恒性和振荡控制的区别：(1) 在激波测试中，四种守恒格式的总质量误差全部控制在双精度机器舍入级别（$\le 2.8\times 10^{-16}$），且以超过半高的网格数估计激波位置，得到 $x_s = 0.450$；唯独非守恒迎风格式使激波停留在初始位置 $0.250$，质量误差高达 $0.20$，说明放弃守恒形式可能得到错误跳速；(2) 二阶 Lax–Wendroff 虽保持守恒与正确波速，却在激波后方产生明显的非物理振荡（总变差从 $1.000$ 增至 $2.477$，极大值超调至 $1.442$），而 Godunov、Lax–Friedrichs 与 TVD MUSCL 均严格维持 $\mathrm{TV} = 1.000$ 与 $\max u = 1.000$；(3) 在跨音速稀疏波测试中，四种守恒格式在本次网格上均接近跨音速的物理熵解，且 TVD minmod MUSCL 的 $L^1$ 误差（$3.22\times 10^{-3}$）约为一阶 Godunov（$1.31\times 10^{-2}$）的四分之一、强耗散 Lax–Friedrichs（$4.18\times 10^{-2}$）的十三分之一，几乎与二阶 Lax–Wendroff（$3.12\times 10^{-3}$）持平，同时严格保持总变差不增。

> [!NOTE] 多维视角与跨卷贯通：守恒、单调性与物理因果的离散统一
> 本章建立的离散守恒律结构与全书前后各卷相互衔接：
>
> 1. **分析与泛函接口**：Lax–Richtmyer 等价定理是卷三第 11 章 Banach–Steinhaus 一致有界性原理在数值偏微分方程中的典范应用；而双曲熵解的唯一性与总变差紧致性直接呼应卷三第 5、15、17 章关于有界变差函数、分布导数与双曲守恒律弱解的理论。
> 2. **常微与图论接口**：抛物型隐式格式的 A/L 稳定性与第 7 章刚性常微分方程的绝对稳定域同源；有限体积中“共享界面通量正负抵消”的代数恒等式，与卷九第 6 章图论中的有向关联矩阵散度结构完全同构。
> 3. **后续章节接口**：下一章（第 9 章）将转向椭圆与抛物问题的变分弱形式与有限元/间断 Galerkin 离散，其中间断 Galerkin 正是通过在本章的单元界面上引入数值通量，把有限元的高阶局部逼近与有限体积的守恒激波捕捉融为一体。

## 本章习题

1. **8.1** **[基础]**  考察线性对流迎风格式 $U_j^{n+1}=(1-\nu)U_j^n+\nu U_{j-1}^n$（$c>0$）与热方程显式 FTCS 格式 $U_j^{n+1}=U_j^n + r(U_{j+1}^n - 2U_j^n + U_{j-1}^n)$。（a）说明迎风格式在 $\nu=1$ 时精确完成什么几何操作，并从修正方程 (8.5) 解释此时数值黏性为何消失；（b）对比两类方程稳定步长随空间步长 $\Delta x$ 缩小的阶数差异及其物理解释。
2. **8.2** **[基础]**  对无粘 Burgers 方程 $u_t + (u^2/2)_x = 0$，分别给定两组 Riemann 初值：（a）$u_L=2, u_R=-1$；（b）$u_L=-1, u_R=2$。计算相应的 Rankine–Hugoniot 跳速 $s$ 与凸熵 $\eta(u)=u^2/2$ 的间断熵产生率 $[q]-s[\eta]$，据此写出每组初值的唯一物理熵解，并计算界面 $x=0$ 处的 Godunov 数值通量 $F^{\mathrm{G}}(u_L,u_R)$。
3. **8.3** **[进阶]**  证明任意周期边界条件下的守恒型有限体积格式 (8.10)（无论数值通量是否线性）精确保持离散总质量 $M^n \coloneqq \Delta x \sum_{j=0}^{N-1} U_j^n$；再对线性对流方程构造一个显式阶跃初值，具体算出 Lax–Wendroff 格式在 $0<\nu<1$ 时推进 $1$ 步后的非物理负值下冲量。
4. **8.4** **[进阶]**  对周期网格上的线性对流 Lax–Wendroff 格式，利用离散 Fourier 变换与 Parseval 恒等式证明精确的离散能量耗散关系

$$
\|U^{n+1}\|_2^2 = \|U^n\|_2^2 - \frac{\nu^2(1-\nu^2)}{4}\,\|D^2 U^n\|_2^2,
$$

  其中 $(D^2 U)_j \coloneqq U_{j-1} - 2U_j + U_{j+1}$ 为未除 $\Delta x^2$ 的二阶中心差分算子；再构造偶网格交替向量 $U_j^0=(-1)^j$ 说明 $|\nu|>1$ 时能量必然发散。
5. **8.5** **[挑战]**  （Crandall–Tartar $L^1$ 收缩定理）设显式守恒格式 $U_j^{n+1} = H_j(U^n) \coloneqq U_j^n - \mu(F_{j+1/2}^n - F_{j-1/2}^n)$ 是单调的，即若 $U_k \le V_k$ 对一切 $k\in{\mathbb{Z}}$ 成立，则 $H_j(U) \le H_j(V)$ 对一切 $j\in{\mathbb{Z}}$ 成立。证明：对任意满足 $U-V\in\ell^1({\mathbb{Z}})$ 的两列初值，恒有 $L^1$ 收缩不等式 $\|H(U)-H(V)\|_{\ell^1} \le \|U-V\|_{\ell^1}$；并由此直接推出所有单调守恒格式必满足 TVD 性质与离散极大值原理。
6. **8.6** **[编程]**  编写自包含 Python 程序，在周期区间 $[0,1)$ 上求解线性对流方程 $u_t + u_x = 0$（初值为方波 $u_0(x)=\mathbf{1}_{[0.2,0.5]}(x)$，取 $N=240$ 格、Courant 数 $\nu=0.6$，精确演进 $400$ 步共 $1$ 个完整周期至 $T=1$），同台比较一阶迎风、Lax–Wendroff、minmod 通量限制器与 superbee 通量限制器四种格式的质量守恒误差、总变差 $\mathrm{TV}(U^n)$、极值范围 $[\min U, \max U]$ 与 $L^1$ 误差，验证通量限制器对伪振荡的消除及 superbee 的锐化效应。
