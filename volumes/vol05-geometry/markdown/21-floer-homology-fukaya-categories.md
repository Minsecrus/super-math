# 第 21 章 现代辛拓扑深入：Floer 同调、Lagrangian 交截与 Fukaya $A_\infty$-范畴

> [!TIP] 无限维回路空间上的 Morse 理论与伪全纯多边形代数
> 第 8 章介绍了辛流形、拉格朗日子流形、Gromov 非挤压定理与 Arnold 猜想导引，第 17 章建立了有限维流形上的 Morse 句柄理论与 Morse–Smale 复形。本章将这两条主线推进至现代辛拓扑的核心结构：
>
> - **伪全纯曲线与 Gromov 紧性**：借助与辛形式 $\omega$ 相容的近复结构 $J$，Cauchy–Riemann 方程 $\bar{\partial}_J u = 0$ 的解满足“Dirichlet 能量等于辛面积”恒等式；结合椭圆正则性、单调性引理与奇点移去定理，一致能量有界的曲线序列在 Gromov 拓扑下仅通过球面或圆盘气泡退化而紧致化。
> - **Hamiltonian 与 Lagrangian Floer 同调**：在可缩环路空间或两条横截 Lagrangian 子流形的路径空间上，辛作用泛函的 $L^2$-负梯度流恰为带微扰伪全纯圆柱或条带方程。Hamiltonian 情形（半正流形）中球面气泡具余维 $\ge 2$，不破坏 $\partial^2 = 0$，经 PSS 同构得出 $HF^*(M, H) \cong QH^*(M)$ 与 Arnold 猜想；Lagrangian 情形中余维 $1$ 圆盘气泡生成曲率障碍 $\mathfrak{m}_0$，须引入弱无障碍条件或 FOOO 边界形变消去障碍。
> - **Fukaya $A_\infty$-范畴与正合三角**：计数带面积权重 $T^{\omega(u)}$ 的刚性伪全纯 $(k+1)$-边形得到高阶运算 $\mu^k$，Stasheff 结合多面体边界分解自动给出 $A_\infty$-关系（呼应卷一·第 14、17 章与卷四·第 16、20 章）；经扭曲复形与映射锥可将拉格朗日球面 Dehn 扭转表达为精确三角。在二维辛环面 ${\mathbb{T}}^2$ 上，乘积 $\mu^2$ 显式给出带特征的 Jacobi $\theta$-函数，直接通往卷八·第 19 章同调镜像对称。

## 21.1 伪全纯曲线、能量恒等式与 Gromov 紧性

设 $(M, \omega)$ 为 $2n$ 维辛流形（闭流形或无穷远处具几何有界性）。回调第 8.3 与第 18.1 节：近复结构 $J \in \operatorname{End}(TM)$（满足 $J^2 = -\mathrm{id}$）称为**$\omega$-驯服的**（$\omega$-tamed），若对一切非零切向量 $v \in TM$ 有 $\omega(v, Jv) > 0$；称为**$\omega$-相容的**（$\omega$-compatible），若进一步满足 $\omega(Jv, Jw) = \omega(v, w)$，此时 $g_J(v, w) \coloneqq \omega(v, Jw)$ 定义一个 Riemann 度规。由于线性辛群在相容线性复结构上的作用传递且稳定子为酉群 $\mathrm{U}(n)$，纤维 $\mathrm{Sp}(2n, {\mathbb{R}})/\mathrm{U}(n)$ 可缩（同胚于 Siegel 上半空间），故相容近复结构空间 $\mathcal{J}(M, \omega)$ 非空且可缩。

> [!NOTE] 定义 21.1（伪全纯曲线）
> 设 $(\Sigma, j)$ 为带复结构 $j$ 的 Riemann 面（允许带边界，如单位圆盘 $\mathbb{D}$、条带 ${\mathbb{R}} \times [0, 1]$ 或圆柱 ${\mathbb{R}} \times S^1$）。光滑映射 $u : \Sigma \to M$ 的微分 $\mathrm{d} u : T\Sigma \to u^*TM$ 唯一分解为复线性部分 $\partial_J u$ 与复反线性部分 $\bar{\partial}_J u$：
>
> $$
> \partial_J u \coloneqq \frac{1}{2}\bigl(\mathrm{d} u - J(u) \circ \mathrm{d} u \circ j\bigr), \qquad
>     \bar{\partial}_J u \coloneqq \frac{1}{2}\bigl(\mathrm{d} u + J(u) \circ \mathrm{d} u \circ j\bigr).
> $$
>
>   若 $\bar{\partial}_J u = 0$（等价于 $\mathrm{d} u \circ j = J(u) \circ \mathrm{d} u$），称 $u$ 为**$J$-全纯曲线**（或**伪全纯曲线**，pseudoholomorphic curve）。在局部全纯坐标 $z = s + it$（满足 $j\partial_s = \partial_t, j\partial_t = -\partial_s$）中，方程化为非线性一阶椭圆偏微分方程
>
> $$
> \partial_s u + J(u)\,\partial_t u = 0.
> $$
>
>   若 $\Sigma$ 带边界 $\partial\Sigma$ 且给定 Lagrangian 子流形 $L \subset M$（或沿不同边界弧指定一族 Lagrangian 子流形），则附加全实边界条件 $u(\partial\Sigma) \subset L$。

> [!IMPORTANT] 命题 21.2（能量–辛面积恒等式）
> 设 $J \in \mathcal{J}(M, \omega)$，$g_J(v, w) = \omega(v, Jw)$。赋予 $\Sigma$ 任意共形相容度规，定义映射 $u : \Sigma \to M$ 的 Dirichlet 能量为 $E(u) \coloneqq \frac{1}{2}\int_\Sigma |\mathrm{d} u|_{g_J}^2\,\mathrm{d}\operatorname{Vol}_\Sigma$（在二维定义域上，该积分仅依赖共形类 $j$ 而与具体度规选取无关）。则恒有
>
> $$
> E(u) = \int_\Sigma u^*\omega + \int_\Sigma |\bar{\partial}_J u|_{g_J}^2\,\mathrm{d}\operatorname{Vol}_\Sigma, \tag{21.1}
> $$
>
>   其中 $|\bar{\partial}_J u|_{g_J}^2$ 为取 Hilbert–Schmidt 范数的平方（即在局部等温坐标 $\mathrm{d} s^2 + \mathrm{d} t^2$ 下等于 $\frac{1}{2}|u_s + J u_t|_{g_J}^2$）。特别地，若 $u$ 是 $J$-全纯曲线，则 $E(u) = \int_\Sigma u^*\omega \ge 0$，且 $E(u) = 0$ 当且仅当 $u$ 在每个连通分量上为常值映射。

**证明.** 先核验共形不变性：若度规作 Weyl 伸缩 $\tilde h = e^{2\varphi} h$，则二维面积元按 $\mathrm{d}\operatorname{Vol}_{\tilde h} = e^{2\varphi}\,\mathrm{d}\operatorname{Vol}_h$ 缩放，而 $1$-形式范数平方 $|\mathrm{d} u|_{\tilde h, g_J}^2 = e^{-2\varphi}|\mathrm{d} u|_{h, g_J}^2$ 按反比缩放，二者相消。

  取局部等温坐标 $z = s + it$（面积元 $\mathrm{d} s \wedge \mathrm{d} t$），简记 $u_s = \partial_s u, u_t = \partial_t u$。因 $J$ 保 $g_J$ 且 $g_J(u_s, J u_t) = \omega(u_s, J^2 u_t) = -\omega(u_s, u_t)$，展开得
  
$$
\bigl|u_s + J u_t\bigr|_{g_J}^2
    = |u_s|_{g_J}^2 + |J u_t|_{g_J}^2 + 2 g_J(u_s, J u_t)
    = |u_s|_{g_J}^2 + |u_t|_{g_J}^2 - 2\omega(u_s, u_t).
$$

  同除以 $2$，注意 $\frac{1}{2}(|u_s|_{g_J}^2 + |u_t|_{g_J}^2)\,\mathrm{d} s \wedge \mathrm{d} t = \frac{1}{2}|\mathrm{d} u|_{g_J}^2\,\mathrm{d}\operatorname{Vol}_\Sigma$、$\omega(u_s, u_t)\,\mathrm{d} s \wedge \mathrm{d} t = u^*\omega$，而 $\bar{\partial}_J u(\partial_s) = \frac{1}{2}(u_s + Ju_t)$、$\bar{\partial}_J u(\partial_t) = \frac{1}{2}(u_t - Ju_s) = -\frac{1}{2}J(u_s + Ju_t)$，故其 Hilbert–Schmidt 范数平方为
  
$$
|\bar{\partial}_J u|_{g_J}^2 = |\bar{\partial}_J u(\partial_s)|_{g_J}^2 + |\bar{\partial}_J u(\partial_t)|_{g_J}^2 = \frac{1}{2}|u_s + J u_t|_{g_J}^2.
$$

  因此局部恒有 $\frac{1}{2}|\mathrm{d} u|_{g_J}^2\,\mathrm{d}\operatorname{Vol}_\Sigma = u^*\omega + |\bar{\partial}_J u|_{g_J}^2\,\mathrm{d}\operatorname{Vol}_\Sigma$。借助单位分解逐图卡积分即证式 (21.1)。当 $\bar{\partial}_J u = 0$ 时立得 $E(u) = \int_\Sigma u^*\omega \ge 0$；若 $E(u) = 0$，则由正定性得 $\mathrm{d} u \equiv 0$，故 $u$ 在每个连通分量上常值。 $\blacksquare$

> [!IMPORTANT] 引理 21.3（单调性引理与能量量子化）
> 设 $(M, \omega)$ 为闭辛流形，$J \in \mathcal{J}(M, \omega)$，且 $L \subset M$ 为闭 Lagrangian 子流形。存在常数 $C_0, r_0 > 0$（仅依赖 $(M, \omega, J, L)$ 的有界几何量），使得对任意真 $J$-全纯曲线 $u : (\Sigma, \partial\Sigma) \to (M, L)$ 及任意 $x = u(z_0) \in M$，只要 $0 < r < r_0$ 且边界 $\Sigma$ 满足 $u(\partial\Sigma \setminus u^{-1}(L)) \cap B_r(x) = \emptyset$（其中 $B_r(x)$ 为 $g_J$-测地球），就有局部面积下界
>
> $$
> \int_{u^{-1}(B_r(x))} u^*\omega \ge C_0 r^2.
> $$
>
>   由此推得**能量量子化**：存在常数 $\hbar = \hbar(M, \omega, J, L) > 0$，使任意非常值闭 $J$-全纯球面 $v : S^2 \to M$ 或边界落于 $L$ 的非常值 $J$-全纯圆盘 $w : (\mathbb{D}, \partial\mathbb{D}) \to (M, L)$ 均满足 $E(v) \ge \hbar$ 与 $E(w) \ge \hbar$。

**证明要点.** 在 $x$ 附近的 Darboux 球内（当 $x \in L$ 时取 Weinstein 局部坐标使 $L$ 落为实线性子空间 ${\mathbb{R}}^n \subset {\mathbb{C}}^n$），将局部面积函数记为 $a(r) \coloneqq \int_{u^{-1}(B_r(x))} u^*\omega$。因 $u$ 为 $J$-全纯曲线，它在 $g_J$ 下是**共形极小浸入**（忽略孤立临界点）。对近欧氏情形（$J \equiv J_0$），用径向李雅普诺夫向量场 $Y = \frac{1}{2}\sum y^k\partial_{y^k}$ 得 $\omega = \mathrm{d}(\iota_Y \omega)$，结合 Stokes 定理与共余面积公式得
  
$$
a(r) = \int_{u^{-1}(\partial B_r(x))} \iota_Y\omega \le \frac{r}{2} \operatorname{Length}\bigl(u(\partial\Sigma_r)\bigr) \le \frac{r}{2} a'(r),
$$

  故 $\frac{\mathrm{d}}{\mathrm{d} r}\bigl(r^{-2} a(r)\bigr) \ge 0$。令 $r \to 0^+$，由 $u$ 过球心 $x$ 且在孤立临界点处重数 $m \ge 1$ 得 $\lim_{r\to 0^+} r^{-2} a(r) = m\pi \ge \pi$（内点）或 $\ge m\pi/2$（边界点，因 $L$ 局部将球切半），即 $a(r) \ge \pi r^2$。一般曲率与非恒定 $J$ 情形引入指数误差项 $e^{Kr} r^{-2} a(r)$ 仍单调不减，在 $r < r_0$ 给出 $a(r) \ge C_0 r^2$。对于非常值紧曲线 $v$（无自由边界），若其直径 $< r_0$ 则局部 $\omega = \mathrm{d}\lambda$（或对圆盘取 $\lambda|_L = 0$）迫使面积为零，矛盾；故必有某点 $x$ 使像集跨出 $B_{r_0/2}(x)$，代入即得 $\hbar \coloneqq C_0 (r_0/2)^2 > 0$。 $\blacksquare$

> [!IMPORTANT] 定理 21.4（椭圆正则性、奇点移去与 Gromov 紧性）
> 设 $(M, \omega)$ 为闭辛流形，$J \in \mathcal{J}(M, \omega)$，$L \subset M$ 为闭 Lagrangian 子流形。
>
> 1. **椭圆正则性**：若 $u \in W^{1, p}_{\mathrm{loc}}(\Sigma, M)$（$p > 2$，使 Sobolev 嵌入给出 $u$ 连续）弱满足 $\bar{\partial}_J u = 0$（并在 $\partial\Sigma$ 上满足 $u(\partial\Sigma) \subset L$），则 $u \in C^\infty(\Sigma, M)$。
> 2. **奇点移去定理**：若 $u : \mathbb{D} \setminus \{0\} \to M$（或穿孔半圆盘 $\mathbb{D}_+ \setminus \{0\} \to (M, L)$，实轴落入 $L$）为有限能量（$E(u) < \infty$）的 $J$-全纯曲线，则 $u$ 连续且光滑延拓至原点 $0$。
> 3. **Gromov 紧性定理**：设 $u_\nu : (\Sigma_\nu, j_\nu) \to M$ 为一族一致能量有界（$E(u_\nu) \le E_0$）的闭 $J$-全纯曲线或带边界条件 $u_\nu(\partial\Sigma_\nu) \subset L$ 的 $J$-全纯曲线。则在经过子列筛选后，$u_\nu$ 在 **Gromov 拓扑**下收敛于一条带有限个球面气泡与圆盘气泡的节点 $J$-全纯稳定映射 $u_\infty : \Sigma_\infty \to M$，且总能量严格守恒：
>
> $$
> \sum_\alpha E(u_{\infty, \alpha}) = \lim_{\nu \to \infty} E(u_\nu), \qquad
>       \sum_\alpha [u_{\infty, \alpha}] = [u_\nu].
> $$

**证明要点.** **(1)** 方程 $\partial_s u + J(u)\partial_t u = 0$ 的主符号恰为标准 Cauchy–Riemann 算子（椭圆，回调卷三·第 16 章）；因 $p > 2$ 时 $W^{1,p}$ 在二维为 Banach 代数，$J(u) \in W^{1,p}$ 保证对微分作自举（bootstrapping）迭代提升至 $W^{k, p}$ 对一切 $k \ge 1$，由 Sobolev 嵌入即得 $C^\infty$。

  **(2)** 改用圆柱坐标 $z = e^{-(s+it)}$（$s \in [0, \infty)$），有限能量等价于 $\int_0^\infty \int_{S^1} |\partial_s u|^2\,\mathrm{d} t\,\mathrm{d} s < \infty$。结合 $\varepsilon$-正则性估计（能量小于某阈值 $\varepsilon_0$ 的球上导数一致受控于 $C\sqrt{E}$），当 $s \to \infty$ 时尾部能量趋零迫使 $|\partial_s u(s, t)| \le C \sqrt{E([s-1, s+1]\times S^1)} \to 0$，由等周不等式推出指数衰减 $|\mathrm{d} u(s, t)| \le C e^{-\delta s}$（$\delta \in (0, 1)$），转回圆盘坐标即得 $u \in W^{1, p}(\mathbb{D})$（$p > 2$），再调用 (1) 得原点光滑。

  **(3)** 若 $|\mathrm{d} u_\nu|$ 一致有界，由 Arzelà–Ascoli 定理（卷三·第 2 章）与椭圆先验估计立得 $C^\infty$ 收敛子列。若 $M_\nu \coloneqq \sup_{\Sigma_\nu} |\mathrm{d} u_\nu| = |\mathrm{d} u_\nu(z_\nu)| \to \infty$，在爆破点 $z_\nu$ 按尺度 $\varepsilon_\nu = M_\nu^{-1} \to 0$ 作重标度 $\tilde u_\nu(w) \coloneqq u_\nu(z_\nu + \varepsilon_\nu w)$（若 $z_\nu$ 到边界距离 $d_\nu$ 满足 $d_\nu/\varepsilon_\nu \to \infty$ 则定义域扩充为 ${\mathbb{C}}$，若 $d_\nu/\varepsilon_\nu$ 有界则扩充为上半平面 $\mathbb{H}_+$）。重标度后 $|\mathrm{d} \tilde u_\nu| \le 1$、$|\mathrm{d} \tilde u_\nu(0)| = 1$ 且因能量共形不变而保持 $E(\tilde u_\nu) \le E_0$。抽取紧致一致收敛极限 $\tilde u : {\mathbb{C}} \to M$（或 $\mathbb{H}_+ \to (M, L)$），其非常值（$|\mathrm{d} \tilde u(0)| = 1$）且有限能量；由 (2) 移去无穷远奇点即得非常值 $J$-全纯球面（$S^2 = {\mathbb{C}} \cup \{\infty\}$）或圆盘（$\mathbb{D} \cong \mathbb{H}_+ \cup \{\infty\}$）。由引理 21.3，每个气泡至少带走能量 $\hbar > 0$，故爆破过程至多迭代 $\lfloor E_0/\hbar \rfloor$ 次即终止。同时若定义域共形类退化（颈部拉长），有限能量与指数衰减确保相邻分支在节点处连续拼接并守恒总能量与同调类。 $\blacksquare$

**线性化 Fredholm 算子与一般 $J$ 横截性**。将 $\bar{\partial}_J$ 在解 $u$ 处线性化（使用 $g_J$ 的 Levi-Civita 联络或任意无挠联络 $\nabla$），得到一阶实线性 Cauchy–Riemann 型算子 $D_u : W^{1, p}(\Sigma, u^*TM) \to L^p(\Sigma, \Omega^{0,1}_\Sigma \otimes u^*TM)$，写成 $D_u\xi = (\nabla\xi)^{0,1} + \frac{1}{2}(\nabla_\xi J) \circ \mathrm{d} u \circ j$。因主符号与标准 $\bar{\partial}$ 相同，$D_u$ 是 Fredholm 算子（卷三·第 12 章）。由第 19 章 Riemann–Roch 指标定理：

- 若 $\Sigma$ 为亏格 $g$ 的闭 Riemann 面，则实指标为
  
$$
\operatorname{ind}_{\mathbb{R}}(D_u) = 2n(1 - g) + 2\langle c_1(TM, J),\, [u]\rangle;
$$
- 若 $\Sigma = \mathbb{D}$ 且边界条件为 $u(\partial\mathbb{D}) \subset L$，则实指标由边界 Lagrangian 子空间环路 $t \mapsto T_{u(e^{it})} L \subset u^*TM$ 的 **Maslov 指标** $\mu(u) \in {\mathbb{Z}}$ 给出：$\operatorname{ind}_{\mathbb{R}}(D_u) = n + \mu(u)$。

若曲线 $u$ 是**单曲线**（somewhere injective，即存在内点 $z_0$ 使 $\mathrm{d} u(z_0) \ne 0$ 且 $u^{-1}(u(z_0)) = \{z_0\}$），则由 Sard–Smale 定理（无限维版本，回调第 1.3 节），对 Baire 第二纲意义下一般 $J \in \mathcal{J}(M, \omega)$，$D_u$ 处处满射（横截正则），故模空间成为维数等于 $\operatorname{ind}_{\mathbb{R}}(D_u)$ 的光滑流形。然而，**多覆叠球面**（如 $u = v \circ \varphi$，其中 $\deg\varphi = m \ge 2$ 且 $c_1(v) < 0$）破坏一般 $J$ 横截性，因为其预期维数 $2n + 2m c_1(v)$ 可能远低于底曲线 $v$ 所在模空间的维数 $2n + 2c_1(v)$；此时需借半正条件规避，或采用 Kuranishi 结构 / 虚拟基本循环（virtual perturbation）定义计数。

## 21.2 Hamiltonian 与 Lagrangian Floer 同调及障碍曲率

### 21.2.1 辛作用泛函、Hamiltonian Floer 同调与 Arnold 猜想

设 $(M, \omega)$ 为闭辛流形，$H : S^1 \times M \to {\mathbb{R}}$（$S^1 = {\mathbb{R}}/{\mathbb{Z}}$）为 $1$-周期光滑 Hamiltonian 函数，Hamiltonian 向量场 $X_{H_t}$ 由 $\iota_{X_{H_t}}\omega = -\mathrm{d} H_t$（第 8.1 节）定义，其时间-$1$ 流记为 $\varphi_H^1 \in \operatorname{Ham}(M, \omega)$。假定 $\varphi_H^1$ 的全部不动点皆**非退化**（即对每个 $x \in \mathrm{Fix}(\varphi_H^1)$ 有 $\det(\mathrm{d}\varphi_H^1(x) - I) \ne 0$，由紧性故仅有限个）。

> [!NOTE] 定义 21.5（辛作用泛函与 Floer 圆柱方程）
> 设 $\mathcal{L}_0 M$ 为 $M$ 中全体可缩光滑环路空间。考虑覆叠空间 $\widetilde{\mathcal{L}}_0 M$，其元素为加帽环路 $\tilde x = [x, \bar x]$（$x : S^1 \to M$，$\bar x : \mathbb{D} \to M$ 满足 $\bar x|_{\partial\mathbb{D}} = x$，等价关系 $[x, \bar x] \sim [x, \bar x']$ 当且仅当拼接球面 $A = \bar x \# (-\bar x') \in \pi_2(M)$ 满足 $\omega(A) = 0$ 且 $\langle c_1(TM), A\rangle = 0$；甲板群为 $\Gamma = \pi_2(M)/(\operatorname{ker}[\omega] \cap \operatorname{ker} c_1)$）。定义**辛作用泛函**
>
> $$
> \mathcal{A}_H([x, \bar x]) \coloneqq -\int_{\mathbb{D}} \bar x^*\omega + \int_0^1 H_t(x(t))\,\mathrm{d} t.
> $$
>
>   在 $\widetilde{\mathcal{L}}_0 M$ 上引入由 $1$-周期族 $J_t \in \mathcal{J}(M, \omega)$ 诱导的 $L^2$-度规 $\langle \xi, \eta \rangle_{L^2} \coloneqq \int_0^1 g_{J_t}(\xi(t), \eta(t))\,\mathrm{d} t$。

> [!IMPORTANT] 引理 21.6（作用泛函的一阶变分与负梯度流）
> 设 $\tilde x = [x, \bar x] \in \widetilde{\mathcal{L}}_0 M$，$\xi \in \Gamma(x^*TM)$ 为沿 $x$ 的光滑切向量场。则
>
> $$
> \mathrm{d}\mathcal{A}_H(\tilde x)(\xi) = \int_0^1 \omega\bigl(\dot x(t) - X_{H_t}(x(t)),\,\xi(t)\bigr)\,\mathrm{d} t
>     = \int_0^1 g_{J_t}\Bigl(J_t(x(t))\bigl(\dot x(t) - X_{H_t}(x(t))\bigr),\,\xi(t)\Bigr)\,\mathrm{d} t.
> $$
>
>   因而：(1) $\mathcal{A}_H$ 的临界点恰为全体可缩 $1$-周期轨道 $[x, \bar x]$；(2) $\mathcal{A}_H$ 的 $L^2$-负梯度流曲线 $u : {\mathbb{R}} \times S^1 \to M$（满足 $\partial_s u = -\operatorname{grad}\mathcal{A}_H(u(s, \cdot))$）恰为带微扰 **Floer 圆柱方程**
>
> $$
> \partial_s u + J_t(u)\bigl(\partial_t u - X_{H_t}(u)\bigr) = 0, \tag{21.2}
> $$
>
>   且连接两端点 $\tilde x_\pm = \lim_{s\to\pm\infty} [u(s, \cdot), \bar u_\pm]$（其中 $\bar u_+ = \bar u_- \# u$）的解满足能量恒等式
>
> $$
> E(u) \coloneqq \int_{{\mathbb{R}} \times S^1} |\partial_s u|_{g_{J_t}}^2\,\mathrm{d} s\,\mathrm{d} t = \mathcal{A}_H(\tilde x_-) - \mathcal{A}_H(\tilde x_+).
> $$

**证明.** 取单参数变分 $x_\tau(t)$（$\partial_\tau x_\tau|_{\tau=0} = \xi$），将帽盘 $\bar x$ 沿环带 $[0, \tau] \times S^1$ 延伸为 $\bar x_\tau$。取圆盘外法向优先定向 $\partial_\tau \wedge \partial_t$，由 $\mathrm{d}\omega = 0$ 与 Stokes 定理得
  
$$
-\frac{\mathrm{d}}{\mathrm{d}\tau}\Big|_{\tau=0}\int_{\mathbb{D}}\bar x_\tau^*\omega
    = -\int_0^1 \omega\bigl(\xi(t), \dot x(t)\bigr)\,\mathrm{d} t
    = \int_0^1 \omega\bigl(\dot x(t), \xi(t)\bigr)\,\mathrm{d} t.
$$

  另一方面，按本卷第 8.1 节约定 $\iota_{X_{H_t}}\omega = -\mathrm{d} H_t$，有
  
$$
\frac{\mathrm{d}}{\mathrm{d}\tau}\Big|_{\tau=0}\int_0^1 H_t(x_\tau(t))\,\mathrm{d} t
    = \int_0^1 \mathrm{d} H_t(\xi(t))\,\mathrm{d} t
    = -\int_0^1 \omega\bigl(X_{H_t}(x(t)), \xi(t)\bigr)\,\mathrm{d} t.
$$

  两项相加并利用 $g_{J_t}(J_t v, w) = \omega(J_t v, J_t w) = \omega(v, w)$，即得 $\operatorname{grad}\mathcal{A}_H(\tilde x) = J_t(x)(\dot x - X_{H_t}(x))$。其零点恰为 $\dot x = X_{H_t}(x)$，且负梯度流 $\partial_s u = -\operatorname{grad}\mathcal{A}_H(u)$ 精确化为式 (21.2)。最后沿解 $u$ 对 $s$ 求导并积分：
  
$$
\mathcal{A}_H(\tilde x_-) - \mathcal{A}_H(\tilde x_+)
    = -\int_{-\infty}^{+\infty} \frac{\mathrm{d}}{\mathrm{d} s}\mathcal{A}_H(u(s, \cdot))\,\mathrm{d} s
    = \int_{-\infty}^{+\infty} \langle \operatorname{grad}\mathcal{A}_H(u), -\partial_s u \rangle_{L^2}\,\mathrm{d} s
    = \int_{{\mathbb{R}}\times S^1} |\partial_s u|_{g_{J_t}}^2\,\mathrm{d} s\,\mathrm{d} t,
$$

  这同时说明沿任何非常值 Floer 圆柱，作用泛函 $\mathcal{A}_H$ 严格递减。 $\blacksquare$

利用帽盘 $\bar x$ 将 $x^*TM$ 平凡化为 ${\mathbb{C}}^n$，非退化流路径 $\Phi(t) = \mathrm{d}\varphi_H^t(x(0)) \in \mathrm{Sp}(2n, {\mathbb{R}})$（$\Phi(0) = I, \det(\Phi(1) - I) \ne 0$）决定一个整数 **Conley–Zehnder 指标** $\mu_{\mathrm{CZ}}(\tilde x) \in {\mathbb{Z}}$，满足重新加帽公式 $\mu_{\mathrm{CZ}}([x, \bar x \# A]) = \mu_{\mathrm{CZ}}([x, \bar x]) - 2\langle c_1(TM), A\rangle$（且对 $C^2$-小的自治 Morse 函数 $H$，临界点 $p$ 的常值轨道满足 $\mu_{\mathrm{CZ}}(p) = \operatorname{ind}_{\mathrm{Morse}}(p) - n$）。引进 **Novikov 环**（系数域 $\mathbb{F}$，常用 ${\mathbb{Q}}$）

$$
\Lambda_{\mathrm{Nov}} \coloneqq \Bigl\{\sum_{i=0}^\infty a_i T^{\lambda_i} \;\Big|\; a_i \in \mathbb{F},\ \lambda_i \in {\mathbb{R}},\ \lambda_i \to +\infty\Bigr\}
$$

（当考虑 ${\mathbb{Z}}$-分次或 $\Gamma$-作用时亦可取 $\Gamma$ 上按 $\omega(A) \to +\infty$ 完备化的群环 $\Lambda_\Gamma$）。Floer 复形 $CF^*(M, H)$ 由可缩非退化加帽轨道生成，其微分 $\partial$ 计数模去 ${\mathbb{R}}$-平移后 Fredholm 指标为 $1$ 的刚性 Floer 圆柱模空间 $\mathcal{M}(\tilde x_-, \tilde x_+)/{\mathbb{R}}$ 的带符号点数：

$$
\partial \tilde x_+ \coloneqq \sum_{\mu_{\mathrm{CZ}}(\tilde x_-) - \mu_{\mathrm{CZ}}(\tilde x_+) = 1} \#\bigl(\mathcal{M}(\tilde x_-, \tilde x_+)/{\mathbb{R}}\bigr)\,\tilde x_-.
$$

> [!IMPORTANT] 定理 21.7（Floer 同调良定义性、PSS 同构与 Arnold 猜想）
> 设 $(M, \omega)$ 为闭**半正**（weakly monotone）辛流形，即对任意 $A \in \pi_2(M)$，只要 $\omega(A) > 0$ 且 $c_1(A) \ge 3 - n$，就必有 $c_1(A) \ge 0$（例如 $\omega|_{\pi_2(M)} = 0$ 的辛非球流形、单调辛流形 $c_1 = \kappa[\omega]$ 及全部 $2n \le 6$ 维闭辛流形皆自动半正；一般闭辛流形需虚拟扰动理论）。则：
>
> 1. **$\partial^2 = 0$ 与 Hamiltonian 不变性**：对一般正则 $J_t$，指标差为 $2$ 的 $1$-维模空间 $\mathcal{M}(\tilde x_-, \tilde x_+)/{\mathbb{R}}$ 的 Gromov–Floer 紧致化边界恰由一次断裂的两段指标差 $1$ 圆柱组成：
>
> $$
> \partial\overline{\bigl(\mathcal{M}(\tilde x_-, \tilde x_+)/{\mathbb{R}}\bigr)}
>       = \bigsqcup_{\mu_{\mathrm{CZ}}(\tilde y) - \mu_{\mathrm{CZ}}(\tilde x_+) = 1} \bigl(\mathcal{M}(\tilde x_-, \tilde y)/{\mathbb{R}}\bigr) \times \bigl(\mathcal{M}(\tilde y, \tilde x_+)/{\mathbb{R}}\bigr).
> $$
>
>     因紧致定向 $1$-维带边流形的带符号边界点数之和为零，故 $\partial^2 = 0$。进一步，任意连接 $(H_0, J_0)$ 与 $(H_1, J_1)$ 的正则 $s$-依赖延拓路径 $(H_s, J_s)$ 诱导链映射 $\Phi_{10} : CF^*(H_0, J_0) \to CF^*(H_1, J_1)$，而路径间同伦给出链同伦，故 **Hamiltonian Floer 上同调** $HF^*(M; \Lambda_{\mathrm{Nov}}) \coloneqq H^*(CF^*(M, H), \partial)$ 不依赖于 $(H, J)$。
> 2. **PSS 同构**（Piunikhin–Salamon–Schwarz）：计数“一端渐近于 $1$-周期轨道、另一端为封闭帽且落入 Morse 不稳定流形”的带尖峰半无限圆柱，给出自然环同构
>
> $$
> \mathrm{PSS} : QH^*(M; \Lambda_{\mathrm{Nov}}) \;\xrightarrow{\ \sim\ }\; HF^*(M; \Lambda_{\mathrm{Nov}}),
> $$
>
>     其中 $QH^*(M; \Lambda_{\mathrm{Nov}}) = H^*(M; \Lambda_{\mathrm{Nov}})$ 为赋予 Gromov–Witten 量子杯积的**量子上同调环**（衔接卷八·第 19 章）。
> 3. **Arnold 猜想（非退化情形）**：对任意具非退化不动点的 Hamiltonian 微分同胚 $\varphi_H^1 \in \operatorname{Ham}(M, \omega)$，其不动点个数满足 Betti 数下界
>
> $$
> \#\mathrm{Fix}(\varphi_H^1) \ge \operatorname{rank}_{\Lambda_{\mathrm{Nov}}} CF^*(M, H) \ge \dim_{\Lambda_{\mathrm{Nov}}} HF^*(M; \Lambda_{\mathrm{Nov}}) = \sum_{k=0}^{2n} b_k(M; {\mathbb{Q}}).
> $$

**证明要点（核心机制：为何半正性排除球面气泡）.** 在 $1$-维 Floer 圆柱序列 $u_\nu \in \mathcal{M}(\tilde x_-, \tilde x_+)/{\mathbb{R}}$（$\mu_{\mathrm{CZ}}(\tilde x_-) - \mu_{\mathrm{CZ}}(\tilde x_+) = 2$）的 Gromov–Floer 紧致化中，除了圆柱断裂外，还可能出现能量 $\omega(A) > 0$ 的 $J_{t_0}$-全纯球面气泡 $v : S^2 \to M$，带走 Chern 指标 $2c_1(A)$ 后余下主圆柱 $u_0$ 的指标降为 $2 - 2c_1(A)$。记该气泡对应的约化单球面为 $v_{\mathrm{simp}}$（类 $B$，满足 $A = mB, m \ge 1$）。因 $v_{\mathrm{simp}}$ 为单曲线，对一般 $1$-参数族 $J_t$，其模空间及求值像在 $M$ 中的维数最多为 $(2n + 2c_1(B) - 6) + 2 + 1 = 2n + 2c_1(B) - 3$（含 $t_0 \in S^1$ 参数与去 $\mathrm{PSL}_2({\mathbb{C}})$ 重参数化）。欲使 $v_{\mathrm{simp}}$ 的像能与 $u_0$（模 ${\mathbb{R}}$-平移维数为 $2 - 2c_1(A) - 1 = 1 - 2c_1(A)$）的像在 $2n$ 维流形 $M$ 中横截相交，必有
  
$$
(1 - 2c_1(A)) + 2 + (2n + 2c_1(B) - 3) \ge 2n \iff c_1(B) \ge c_1(A).
$$

  若 $c_1(B) \le 0$，因一般 $1$-参数族 $J_t$ 下未参数化的单球面模空间维数为 $2n + 2c_1(B) - 6 + 1 = 2n + 2c_1(B) - 5$，其非空必迫使 $2n + 2c_1(B) - 5 \ge 0$，即整数 $c_1(B) \ge 3 - n$；由半正性假设 $\omega(B) > 0$ 蕴含 $c_1(B) \ge 0$，且若 $c_1(B) = 0$ 则求值像维数为 $2n - 3$（余维至少为 $3$，即使与圆柱求值像相交也至多余维 $2$ 发生，不会落在余维 $1$ 边界上；当 $c_1(B) > 0$ 时 $c_1(A) = m c_1(B) \ge 1$，使主圆柱指标 $2 - 2c_1(A) \le 0$，同样排除余维 $1$ 冒泡）。于是余维 $1$ 边界仅余圆柱断裂，结合 Floer 粘合定理即证 $\partial^2 = 0$。同伦延拓 $\Phi_{10}$ 满足 $\partial_1 \Phi_{10} = \Phi_{10} \partial_0$ 同理来自指标差 $1$ 延拓圆柱模空间的边界分解。最后 (3) 由代数基本事实 $\dim_{\Lambda_{\mathrm{Nov}}} H^*(CF^*) \le \operatorname{rank}_{\Lambda_{\mathrm{Nov}}} CF^*$ 与 (2) 中的同构立得。 $\blacksquare$

### 21.2.2 Lagrangian Floer 同调、Maslov 指标与障碍曲率 $\mathfrak{m}_0$

现设 $L_0, L_1 \subset (M, \omega)$ 为两个横截相交的闭 Lagrangian 子流形（$L_0 \pitchfork L_1$，故 $L_0 \cap L_1$ 有限）。定义 **Lagrangian Floer 复形** $CF^*(L_0, L_1) \coloneqq \bigoplus_{p \in L_0 \cap L_1} \Lambda_{\mathrm{Nov}}\cdot p$。微分 $\mu^1 : CF^*(L_0, L_1) \to CF^*(L_0, L_1)$ 计数满足边界条件 $u(s, 0) \in L_0, u(s, 1) \in L_1$、渐近于 $\lim_{s\to-\infty} u(s, t) = y$ 与 $\lim_{s\to+\infty} u(s, t) = x$ 的刚性 $J_t$-全纯条带（**全纯双角形**，bigon）$u : {\mathbb{R}} \times [0, 1] \to M$：

$$
\mu^1(x) \coloneqq \sum_{y \in L_0 \cap L_1} \sum_{\substack{[u] \in \mathcal{M}(y, x; [u])/{\mathbb{R}} \\ \operatorname{ind}(u) = 1}} \pm T^{\omega(u)}\,y
$$

（当 $L_0, L_1$ 装备平坦 $\mathrm{U}(1)$-线丛或一般局域系统 $\mathcal{E}_0, \mathcal{E}_1$ 时，还需附加沿边界弧平行移动的 holonomy 权重）。

> [!NOTE] 定义 21.8（Maslov 指标、Lagrangian 分次与相对 Spin 定向）
> 设 $(M, \omega)$ 满足 $2c_1(TM, J) = 0$，从而复行列式线丛 $(\bigwedge^n_{\mathbb{C}} TM)^{\otimes 2}$ 存在无处为零的全局全纯截面 $\Omega^2$（如 Calabi–Yau 流形中的全纯体积形式，回调第 18.3 节）。对每个 Lagrangian 子流形 $L \subset M$，定义平方相角映射
>
> $$
> \alpha_L : L \longrightarrow S^1 = {\mathbb{R}}/{\mathbb{Z}}, \qquad \alpha_L(p) \coloneqq \frac{1}{\pi}\arg\bigl(\Omega^2_p(e_1, \dots, e_n)\bigr) \pmod 1,
> $$
>
>   其中 $(e_1, \dots, e_n)$ 为 $T_p L$ 的任意实基（换基时行列式平方为正实数，故 $\alpha_L$ 良定义）。
>
> 1. **分次 Lagrangian**（graded Lagrangian）：若 $[\alpha_L] = 0 \in H^1(L; {\mathbb{Z}})$（即 $L$ 的 Maslov 类 $\mu_L = 0$），则可选择光滑提升 $\tilde\alpha_L : L \to {\mathbb{R}}$（满足 $e^{2\pi i \tilde\alpha_L} = e^{2\pi i \alpha_L}$）。
> 2. **绝对 Maslov 指标与 ${\mathbb{Z}}$-分次**：对带分次的一对横截 Lagrangian $(L_0, \tilde\alpha_0)$ 与 $(L_1, \tilde\alpha_1)$，在交点 $p \in L_0 \cap L_1$ 处可把 $T_p L_0, T_p L_1$ 酉对角化为 ${\mathbb{R}}^n$ 与 $(e^{i\pi\theta_1}{\mathbb{R}}, \dots, e^{i\pi\theta_n}{\mathbb{R}})$（$\theta_j \in (0, 1)$），则 $p$ 的整数指标定义为
>
> $$
> \deg(p) \coloneqq n + \tilde\alpha_1(p) - \tilde\alpha_0(p) - \sum_{j=1}^n \theta_j \;\in\; {\mathbb{Z}}.
> $$
>
>     此时连接 $y$ 到 $x$ 的任意 $J$-全纯条带 $u$ 的 Fredholm 指标精确等于 $\operatorname{ind}(u) = \deg(y) - \deg(x)$，使 $\mu^1$ 严格升阶 $+1$（否则仅有 ${\mathbb{Z}}/2$-分次，由交截符号决定）。
> 3. **相对 Spin 定向**：若 $L_0, L_1$ 配备相容的**相对 Spin 结构**（回调第 16.3 节，即 $w_2(TL_i)$ 等于某背景类 $\mathrm{st} \in H^2(M; {\mathbb{Z}}/2)$ 的限制且选定提升），则每个正则伪全纯条带或多边形模空间均获得典范相干定向，从而允许在任意特征域 $\mathbb{F}$（如 ${\mathbb{Q}}, {\mathbb{C}}$）上赋予 $\pm 1$ 符号；无相对 Spin 结构时须在 ${\mathbb{Z}}/2$ 系数上工作。

> [!WARNING] 盘冒泡与障碍曲率 $\mathfrak{m}_0$：$S^2$ 赤道与非赤道纬圆对比
> 与闭圆柱仅出现余维 $\ge 2$ 的球面气泡不同，Lagrangian 条带的 $1$-维模空间边界会以**余维 $1$** 发生**边界圆盘冒泡**（disk bubbling）：当 $y = x$ 时，条带序列可退化为常值条带与一个过点 $x$ 的 Maslov 指标 $2$ 的 $J$-全纯圆盘（边界完全落在 $L_0$ 或 $L_1$ 上）的节点并集。记 $\mathfrak{m}_0(L_i) \in CF^2(L_i, L_i)$ 为经一般点 $p \in L_i$ 的全部 Maslov-$2$ 圆盘按面积与 holonomy 加权之计数（当其与单元 $\mathbf{1}_{L_i}$ 成比例，即 $\mathfrak{m}_0(L_i) = W(L_i)\cdot\mathbf{1}_{L_i}$ 时，称 $L_i$ 为**弱无障碍的**，$W(L_i) \in \Lambda_{\mathrm{Nov}}$ 称为 Landau–Ginzburg **超势**）。此时精确恒等式为
>
> $$
> \bigl(\mu^1\bigr)^2(x) = \bigl(\mathfrak{m}_0(L_1) - \mathfrak{m}_0(L_0)\bigr)\,x
> $$
>
>   （右端取 $\mu^2$ 左/右乘作用）。在面积为 $4\pi$ 的单位球面 $(S^2, \omega)$ 上对比两类闭圆周（赋予 $S^1$ 标准 bounding Spin 结构与平坦 $\mathrm{U}(1)$-线丛 holonomy $\zeta \in \mathrm{U}(1)$；任意纬圆 $L_\theta = \{z = \cos\theta\}$ 将 $S^2$ 切为面积 $A_+ = 2\pi(1-\cos\theta)$ 与 $A_- = 2\pi(1+\cos\theta)$ 的北、南两球帽，分别对应过 $p \in L_\theta$ 的唯一一对 Maslov-$2$ 圆盘，边界定向相反）：
>
> 1. **赤道 $L_{\pi/2}$**（$A_+ = A_- = 2\pi$）：其超势为 $W(\zeta) = \zeta T^{2\pi} + \zeta^{-1} T^{2\pi}$。自配对时 $(\mu^1)^2 = (W(\zeta) - W(\zeta))x = 0$；取小 Morse 微扰（一极大 $q = \mathbf{1}_L$、一极小 $p$），两条连接 $p$ 到 $q$ 的全纯条带给出 $\mu^1(p) = (\zeta T^{2\pi} - \zeta^{-1} T^{2\pi})\,q$。恰在 $\zeta = \pm 1$ 处（也正是 $W(z) = z + T^{4\pi}/z$ 的两个临界点），两项相消得 $\mu^1 = 0$ 且 $HF^*((L_{\pi/2}, \pm 1), (L_{\pi/2}, \pm 1)) \cong H^*(S^1; \Lambda_{\mathrm{Nov}}) \ne 0$（注意此时 $\mathfrak{m}_0 = \pm 2T^{2\pi}\mathbf{1}_L \ne 0$，属于弱无障碍而非 $\mathfrak{m}_0 = 0$），因而赤道不可被 Hamiltonian 同痕移离自身。
> 2. **非赤道纬圆 $L_{\pi/3}$**（$A_+ = \pi, A_- = 3\pi$）：其超势为 $W(\zeta) = \zeta T^\pi + \zeta^{-1} T^{3\pi}$。尽管自配对仍满足 $(\mu^1)^2 = 0$，但微分 $\mu^1(p) = (\zeta T^\pi - \zeta^{-1} T^{3\pi})\,q$ 中的两项幂指数 $\pi \ne 3\pi$ 互异，对任意 $\zeta \in \mathrm{U}(1)$ 该系数都是 $\Lambda_{\mathrm{Nov}}$ 中的可逆元，故 $\mathbf{1}_L = q$ 为恰当元，$HF^*(L_{\pi/3}, L_{\pi/3}) = 0$。这与绕 $x$-轴旋转 $\pi$ 的 Hamiltonian 等距将 $L_{\pi/3}$ 完全推至 $L_{2\pi/3}$ 而不相交的事实一致。
>
>   一般情形下，FOOO 理论引入**边界形变上链**（bounding cochain）$b \in CF^1(L, L)$（要求具正能量估值以保级数收敛）求解曲率 Maurer–Cartan 方程 $\sum_{k \ge 0} \mu^k(b, \dots, b) = W(L, b)\cdot\mathbf{1}_L$；满足 $W(L_0, b_0) = W(L_1, b_1)$ 的一对对象即恢复 $(\mu^1_{b_0, b_1})^2 = 0$。

## 21.3 Fukaya $A_\infty$-范畴、正合三角与环面 ${\mathbb{T}}^2$ 显式算例

### 21.3.1 $A_\infty$-范畴公理与 Stasheff 多面体

回调卷一·第 14、17 章（算畴与 $A_\infty$-增强）、卷四·第 16 章（DGA）与第 20 章（Stasheff 结合多面体 $K_k$）。对于给定的无障碍（如满足 $[\omega]\cdot\pi_2(M, L) = 0$，或固定超势值 $W(L) = w$）闭辛流形 $(M, \omega)$，**Fukaya 范畴** $\mathcal{F}uk(M)$ 是一个 $\Lambda_{\mathrm{Nov}}$-线性**$A_\infty$-范畴**：

- **对象**：赋予相对 Spin 结构、分次与平坦 $\mathrm{U}(1)$-联络（或边界形变上链）的无障碍闭 Lagrangian 子流形 $L$；
- **态射空间**：分次自由 $\Lambda_{\mathrm{Nov}}$-模 $\hom(L_0, L_1) \coloneqq CF^*(L_0, L_1)$（若 $L_0, L_1$ 非横截，则引入相容的小 Hamiltonian 微扰数据使之横截）；
- **高阶运算**：对每个 $k \ge 1$，多重线性映射（次数为 $2 - k$）
  
$$
\mu^k : CF^*(L_{k-1}, L_k) \otimes \cdots \otimes CF^*(L_0, L_1) \longrightarrow CF^*(L_0, L_k)
$$

  计数满足如下条件的刚性 $J$-全纯 $(k+1)$-边形 $u : \mathbb{D} \setminus \{z_0, \dots, z_k\} \to M$（按面积权重 $\pm T^{\omega(u)}$ 与边界 holonomy 求和）：边界标记点 $z_0, z_1, \dots, z_k$ 沿 $\partial\mathbb{D}$ 逆时针排列，位于 $z_j$ 与 $z_{j+1}$ 之间的弧段（$z_{k+1} = z_0$）映入 $L_j$，输入尖点 $z_j$（$1 \le j \le k$）渐近于 $x_j \in L_{j-1} \cap L_j$，输出尖点 $z_0$ 渐近于 $y \in L_0 \cap L_k$。

> [!NOTE] 定义 21.9（$A_\infty$-关系）
> 记约化度数 $\|a\| \coloneqq |a| - 1$。一族次数为 $2 - k$ 的多重线性映射 $\{\mu^k\}_{k \ge 1}$ 称为构成（非弯曲）**$A_\infty$-范畴**，若对一切 $k \ge 1$ 及可复合输入 $(a_k, \dots, a_1)$ 满足
>
> $$
> \sum_{\ell = 1}^{k} \sum_{j = 0}^{k - \ell} (-1)^{\|a_1\| + \cdots + \|a_j\|}\,
>     \mu^{k + 1 - \ell}\bigl(a_k, \dots, a_{j+\ell+1},\, \mu^\ell(a_{j+\ell}, \dots, a_{j+1}),\, a_j, \dots, a_1\bigr) = 0 \tag{21.3}
> $$
>
>   （其中 $j = 0$ 时空和为 $0$，且 $\sum_{i=1}^j (|a_i| - 1) \equiv j + \sum_{i=1}^j |a_i| \pmod 2$；若包含曲率项 $\mu^0(1) = \mathfrak{m}_0$，则求和下限从 $\ell = 0$ 开始）。

> [!IMPORTANT] 定理 21.10（Fukaya 范畴的 $A_\infty$-关系）
> 假设对象族 $\{L_i\}$ 满足 $[\omega]\cdot\pi_2(M, L_i) = 0$（从而排除圆盘与球面气泡）且已选取正则相容扰动数据。则通过计数指标为 $2 - k$ 的刚性伪全纯 $(k+1)$-边形定义的运算 $\{\mu^k\}_{k \ge 1}$ 满足全部 $A_\infty$-关系 (21.3)。

**证明要点.** 带 $k+1$ 个逆时针边界标记点的圆盘共形模空间 $\mathcal{M}_{0, k+1}$（模去 $\mathrm{PSL}_2({\mathbb{R}})$ 作用）维数为 $k - 2$，其 Deligne–Mumford–Stasheff 紧致化 $\overline{\mathcal{M}}_{0, k+1}$ 恰同胚于 $(k-2)$-维 Stasheff 结合多面体 $K_k$：余维 $1$ 边面一一对应于圆盘分裂为节点并集 $\mathbb{D}_1 \cup \mathbb{D}_2$（其中一盘携带连续输入 $z_{j+1}, \dots, z_{j+\ell}$ 与节点，另一盘携带其余输入、输出 $z_0$ 与节点，且两盘各自至少含 $3$ 个特殊点，对应 $2 \le \ell \le k - 1$）。

  固定输入 $a_1, \dots, a_k$ 与输出 $y$，考虑预期维数为 $1$（即 $\operatorname{ind}(u) = 3 - k$）的模空间 $\mathcal{M}(y; a_k, \dots, a_1)$。由定理 21.4 与排除气泡假设，其紧致化为紧致定向 $1$-维带边流形，余维 $1$ 边界仅来自两类退化：(1) 定义域不变，而在某输入或输出尖点处发生一条指标 $1$ 的伪全纯条带断裂（分别对应 $\ell = 1$ 的 $\mu^{k}(\dots, \mu^1(a_{j+1}), \dots)$ 与 $\ell = k$ 的 $\mu^1(\mu^k(a_k, \dots, a_1))$）；(2) 定义域退化至 $\partial\overline{\mathcal{M}}_{0, k+1}$ 的某余维 $1$ 边面，分裂成一对指标分别为 $2 - \ell$ 与 $1 + \ell - k$ 的刚性多边形（对应 $2 \le \ell \le k - 1$ 的各项 $\mu^{k+1-\ell}(\dots, \mu^\ell(\dots), \dots)$）。由相对 Spin 相干定向算得符号为 $(-1)^{\|a_1\|+\cdots+\|a_j\|}$，边界带符号点数之和为零即证式 (21.3)。 $\blacksquare$

展开前三个低阶关系（严格遵循式 (21.3) 的符号）：

- $k = 1$：$\mu^1(\mu^1(a_1)) = 0$，即 $\mu^1$ 为微分，定义上同调 $HF^*(L_0, L_1) \coloneqq H^*(CF^*(L_0, L_1), \mu^1)$；
- $k = 2$：$\mu^1(\mu^2(a_2, a_1)) + \mu^2(a_2, \mu^1(a_1)) + (-1)^{\|a_1\|}\mu^2(\mu^1(a_2), a_1) = 0$，即分次 Leibniz 律；
- $k = 3$：
  
$$
\begin{aligned}
      &\mu^2\bigl(a_3, \mu^2(a_2, a_1)\bigr) + (-1)^{\|a_1\|}\mu^2\bigl(\mu^2(a_3, a_2), a_1\bigr) \\
      &\quad = -\Bigl(\mu^1\mu^3(a_3, a_2, a_1) + \mu^3(a_3, a_2, \mu^1 a_1) \\
      &\qquad + (-1)^{\|a_1\|}\mu^3(a_3, \mu^1 a_2, a_1)
      + (-1)^{\|a_1\|+\|a_2\|}\mu^3(\mu^1 a_3, a_2, a_1)\Bigr).
    \end{aligned}
$$

  因此 $\mu^2$ 在链层仅至同伦结合（由 $\mu^3$ 见证），但下降至**上同调范畴** $H^*(\mathcal{F}uk(M))$（Donaldson–Fukaya 范畴）并按 $[a_2]\cdot[a_1] \coloneqq (-1)^{|a_1|}[\mu^2(a_2, a_1)]$ 调整符号后严格结合（详见习题 21.3）。

### 21.3.2 扭曲复形、Dehn 扭转正合三角与环面 ${\mathbb{T}}^2$ 显式算例

> [!NOTE] 定义 21.11（扭曲复形、映射锥与分裂闭导出 Fukaya 范畴）
> 给定 $A_\infty$-范畴 $\mathcal{A}$，定义其**扭曲复形**（twisted complexes）范畴 $\mathrm{Tw}\,\mathcal{A}$：对象为有限形式直和 $X = \bigoplus_{i=1}^r L_i[n_i]$（$[n_i]$ 为分次平移）连同一个严格上三角矩阵 $\delta = (\delta_{ji}) \in \bigoplus_{j > i} \hom^1(L_i[n_i], L_j[n_j])$，满足广义 Maurer–Cartan 方程 $\sum_{k \ge 1} \mu^k(\delta, \dots, \delta) = 0$（因严格上三角故仅有限项非零）。特别地，给定闭态射 $f \in \hom^0(A, B)$，其**映射锥**为 $\mathrm{Cone}(f) \coloneqq \bigl(A[1] \oplus B,\, \left(\begin{smallmatrix} 0 & 0 \\ f & 0 \end{smallmatrix}\right)\bigr)$，构成三角化 $A_\infty$-范畴中的正合三角 $A \xrightarrow{f} B \to \mathrm{Cone}(f) \to A[1]$。再取 Karoubi（幂等元）分裂闭包，得到**分裂闭导出 Fukaya 范畴** $D^\pi\mathcal{F}uk(M)$。

对任意闭 Lagrangian 球面 $S \subset (M, \omega)$（$\dim S = n \ge 2$ 或 $n = 1$ 的圆周），由 Weinstein 邻域定理其管状邻域辛同胚于余切丛 $T^*S^n$ 的零截面邻域。在 $T^*S^n \setminus S^n$ 上利用沿余球面规范测地流的径向 Hamiltonian $h(\|p\|)$（从 $h(0) = \pi$ 光滑降至支撑边界外的 $0$），可在球面邻域内支集地定义辛微分同胚——**广义 Dehn 扭转**（Dehn twist）$\tau_S \in \operatorname{Symp}(M, \omega)$（其把 $S$ 对径映回自身，且与 $\tau_S$ 同痕类无关）。

> [!IMPORTANT] 定理 21.12（Seidel 正合三角与拉格朗日手术）
> 设 $S \subset (M, \omega)$ 为 Lagrangian 球面，$L$ 为 $\mathcal{F}uk(M)$ 中的任意对象。则在 $\mathrm{Tw}\,\mathcal{F}uk(M)$ 中存在典范正合三角
>
> ```mermaid
flowchart LR
    n0_0["HF^*(S, L) ⊗ S"]
    n0_2["L"]
    n1_1["τ_S(L) }']"]
    n0_0 -->|"ev"| n0_2
    n0_2 --> n1_1
    n1_1 --> n0_0
```
>
>   其中 $\mathrm{ev}$ 为典范求值态射（即 $\tau_S(L)$ 在 $\mathrm{Tw}\,\mathcal{F}uk(M)$ 中拟同构于 $\mathrm{ev}$ 的映射锥）。对任意测试对象 $T$ 应用 $HF^*(T, -)$，立即导出 Seidel 长正合列：
>
> $$
> \cdots \longrightarrow HF^*(S, L) \otimes HF^*(T, S) \xrightarrow{\ \mu^2\ } HF^*(T, L) \longrightarrow HF^*(T, \tau_S(L)) \longrightarrow \cdots.
> $$

（当 $L$ 与 $S$ 仅在单点横截相交时，$\tau_S(L)$ 恰 Hamiltonian 同痕于局部粘合颈管 $y_i = \varepsilon x_i/\|x\|^2$ 构造的**拉格朗日连通和（手术）** $L \# S$；在二维曲面情形 $\tau_S$ 退化为经典 Dehn 扭转，在 $D^\pi\mathcal{F}uk(M)$ 中诱导 Picard–Lefschetz 单值作用，亦为证明 Lefschetz 纤维化消失闭链生成定理的核心工具。此外，对非紧 Liouville 流形如余切丛 $T^*Q$，通过在柱端添加二次 Hamiltonian 绕转定义**缠绕 Fukaya 范畴** $\mathcal{W}(T^*Q)$，其单个余切纤维 $T_q^*Q$ 的自同态 $A_\infty$-代数拟同构于基空间底环路空间链代数 $C_{-*}(\Omega_q Q)$，并经由 Yoneda 嵌入连通 Heegaard Floer 拓扑不变量。）

#### 例 21.13（二维辛环面 ${\mathbb{T}}^2$ 上的 Polishchuk–Zaslow 三角形乘积与 Jacobi $\theta$-函数）

  取平坦辛环面 ${\mathbb{T}}^2 = {\mathbb{R}}^2/{\mathbb{Z}}^2$，配备标准辛形式 $\omega = \alpha\,\mathrm{d} x \wedge \mathrm{d} y$（面积 $\alpha > 0$）与相容复结构 $J\partial_x = \partial_y$（万有覆叠为 ${\mathbb{C}}$）。考虑全部负整数斜率带平移的闭测地线（Lagrangian 圆周）
  
$$
L_{m, b} \coloneqq \bigl\{\,(x, y) \in {\mathbb{T}}^2 \;\big|\; y \equiv -m x + b \pmod 1\,\bigr\} \qquad (m \in {\mathbb{Z}},\ b \in {\mathbb{R}}/{\mathbb{Z}}).
$$

  （取负斜率记号 $-m$ 恰好使 $m_0 < m_1 < m_2$ 时三角形边界按 $L_0 \to L_1 \to L_2$ 严格逆时针排列。）因万有覆叠 ${\mathbb{R}}^2$ 中两条不平行直线至多交于一点且直线自身可缩，不存在任何非常值全纯双角形或全纯圆盘（$\mathfrak{m}_0 \equiv 0$，详见习题 21.1），故对任意 $m_0 \ne m_1$ 恒有
  
$$
\mu^1 = 0, \qquad HF^*(L_{m_0, b_0}, L_{m_1, b_1}) = CF^*(L_{m_0, b_0}, L_{m_1, b_1}) \cong \Lambda_{\mathrm{Nov}}^{|m_1 - m_0|}.
$$

  现取 $m_0 < m_1 < m_2$，记 $d_{ij} \coloneqq m_j - m_i > 0$（注意 $d_{02} = d_{01} + d_{12}$）。在 ${\mathbb{R}}^2$ 中固定 $L_0$ 的提升 $y = -m_0 x + b_0$，则 $L_1$ 提升为 $y = -m_1 x + b_1 + n_1$（平移 $x \mapsto x + 1$ 改变 $n_1$ 值 $d_{01}$，故 $L_0 \cap L_1$ 由 $i_{01} = n_1 \bmod d_{01}$ 编号），$L_2$ 提升为 $y = -m_2 x + b_2 + n_3$（$L_1 \cap L_2$ 由 $i_{12} = (n_3 - n_1) \bmod d_{12}$ 编号，而输出交点 $L_0 \cap L_2$ 由 $k = n_3 \bmod d_{02}$ 编号）。三交点横坐标为
  
$$
x_{01} = -\frac{b_0 - b_1 - n_1}{d_{01}}, \qquad
    x_{12} = -\frac{b_1 + n_1 - b_2 - n_3}{d_{12}}, \qquad
    x_{02} = -\frac{b_0 - b_2 - n_3}{d_{02}} = \frac{d_{01} x_{01} + d_{12} x_{12}}{d_{02}}.
$$

  因为 $p_{12} - p_{01}$ 斜率为 $-m_1$ 而 $p_{02} - p_{01}$ 斜率为 $-m_0$，且 $x_{02} - x_{01} = \frac{d_{12}}{d_{02}}(x_{12} - x_{01})$，围成三角形 $p_{02} \xrightarrow{L_0} p_{01} \xrightarrow{L_1} p_{12} \xrightarrow{L_2} p_{02}$ 的带符号辛面积恒为非负（严格逆时针定向）：
  
$$
\operatorname{Area}(\Delta) = \frac{\alpha}{2}\det\begin{pmatrix} x_{12}-x_{01} & x_{02}-x_{01} \\ -m_1(x_{12}-x_{01}) & -m_0(x_{02}-x_{01}) \end{pmatrix}
    = \frac{\alpha}{2}\,\frac{d_{01} d_{12}}{d_{02}}\,(x_{12} - x_{01})^2 \ge 0.
$$

  特取 $(m_0, m_1, m_2) = (0, 1, 2)$（$d_{01} = d_{12} = 1, d_{02} = 2$，写 $n_1 = 0, n_3 = 2r + k$，$k \in \{0, 1\}, r \in {\mathbb{Z}}$）并置 $c \coloneqq 2b_1 - b_0 - b_2$，则 $x_{12} - x_{01} = 2r + k - c$，面积化为 $\alpha\bigl(r + \frac{k - c}{2}\bigr)^2$。于是 $\mu^2(e_{12}, e_{01}) = \sum_{k=0, 1} c_k\,e_{02}^{(k)}$ 的系数恰为带特征的 **Jacobi $\theta$-函数**（取 $q \coloneqq T^\alpha = e^{\pi i\tau}$，$\operatorname{Im}\tau > 0$）：
  
$$
c_k = \sum_{r \in {\mathbb{Z}}} q^{\bigl(r + \frac{k - c}{2}\bigr)^2} = \sum_{r \in {\mathbb{Z}}} q^{\bigl(r + \frac{k + c}{2}\bigr)^2}
    = \vartheta\!\left[\begin{smallmatrix} (k+c)/2 \\ 0 \end{smallmatrix}\right]\!(0,\, \tau)
$$

  （第二等式来自对 $k=0$ 取 $r \mapsto -r$、对 $k=1$ 取 $r \mapsto -r - 1$；若进一步在 $L_j$ 上赋予平坦 $\mathrm{U}(1)$ 联络 $e^{2\pi i\phi_j}$，则增加相位因子成为 $\vartheta\!\left[\begin{smallmatrix} (k+c)/2 \\ 0 \end{smallmatrix}\right]\!(z, \tau)$，其中 $z = 2\phi_1 - \phi_0 - \phi_2$）。对于四条严格递增斜率如 $(0, 1, 2, 3)$ 的直线（无非平凡 $\mu^3$），$A_\infty$-结合律 $\mu^2(\mu^2(a, b), c) = \mu^2(a, \mu^2(b, c))$ 精确等价于 Riemann 二次 $\theta$-加法恒等式，从而实现 Polishchuk–Zaslow 同调镜像等价 $\mathcal{F}uk({\mathbb{T}}^2) \simeq D^b\mathrm{Coh}(E_\tau)$（将 $L_{m, b}$ 映为镜像椭圆曲线 $E_\tau$ 上 $m$ 次线丛 ${\mathcal{O}}(m) \otimes \mathcal{L}_b$，直通卷八·第 19 章）；反之，对非单调斜率顺序如 $(0, 1, 0, 1)$，四边形计数给出非平凡 $\mu^3$ Massey 乘积（详见习题 21.5）。

#### 例 21.14（单调与非单调情形对比：${\mathbb{CP}}^1$ 与 ${\mathbb{T}}^2$ 的 Fukaya 范畴特征）

  将 ${\mathbb{T}}^2$ 与单位面积为 $4\pi$ 的 ${\mathbb{CP}}^1 \cong S^2$ 并列对比，可直观呈现“无障碍”与“弱无障碍”两类 Fukaya 范畴的本质差异：
  
- ${\mathbb{T}}^2$ 满足 $c_1(T{\mathbb{T}}^2) = 0$ 且 $\pi_2({\mathbb{T}}^2) = 0$，所有不可缩直线 Lagrangian $L_{m, b}$ 皆严格无障碍（$\mathfrak{m}_0 = 0$）且可赋予 ${\mathbb{Z}}$-分次；其镜像是光滑复椭圆曲线 $E_\tau$，属于紧 Calabi–Yau 镜像对称；
- ${\mathbb{CP}}^1$ 满足 $c_1(T{\mathbb{CP}}^1) = 2[\mathrm{pt}]$（正单调 Fano 情形），不可缩圆周仅赤道 $L_{\pi/2}$ 配备 holonomy $\zeta = \pm 1$ 时非零（$HF^* \cong H^*(S^1; \Lambda_{\mathrm{Nov}})$），且分裂为两个超势特征值 $W = \pm 2T^{2\pi}$ 的正交分块 $\mathcal{F}uk({\mathbb{CP}}^1) = \mathcal{F}uk_{+2T^{2\pi}} \oplus \mathcal{F}uk_{-2T^{2\pi}}$；其镜像是带超势函数 $W(z) = z + T^{4\pi}/z$ 的 Landau–Ginzburg 模型 $(\Lambda_{\mathrm{Nov}}^\times, W)$，两个临界点 $z = \pm T^{2\pi}$ 一一对应 ${\mathbb{CP}}^1$ 的两支赤道对象与量子上同调 $QH^*({\mathbb{CP}}^1) \cong \Lambda_{\mathrm{Nov}}[H]/(H^2 - T^{4\pi})$ 的两枚幂等元。

## 21.4 代码镜像：环面 ${\mathbb{T}}^2$ 上 $\mu^2$ 矩阵与结合恒等式

——

#### 数值与代码镜像：Python / NumPy：${\mathbb{T}}^2$ 全纯三角形面积枚举、$\theta$-函数与 $A_\infty$ 结合性检验

下方脚本在面积 $\alpha = 0.7$（权重 $T^{\operatorname{Area}} = e^{-\operatorname{Area}}$）的平坦辛环面 ${\mathbb{T}}^2 = {\mathbb{R}}^2/{\mathbb{Z}}^2$ 上，对任意递增整数斜率参数三元组 $(m_0, m_1, m_2)$（对应直线 $L_{m, b} : y \equiv -mx + b \pmod 1$）与截距 $(b_0, b_1, b_2)$ 自动枚举万有覆叠 ${\mathbb{R}}^2$ 中的全纯三角形面积级数，构建 $\mu^2$ 三阶张量并：(1) 与例 21.13 的 Jacobi $\theta$-函数解析公式比对；(2) 对四元组 $(0, 1, 2, 3)$ 与 $(0, 1, 2, 4)$ 验证 $A_\infty$-结合恒等式 $\mu^2(\mu^2(a, b), c) = \mu^2(a, \mu^2(b, c))$ 达到机器精度。

```python
import numpy as np

def mu2_torus(m0, b0, m1, b1, m2, b2, alpha=0.7, max_r=25):
    # Returns tensor M[k, i01, i12] = sum T**(area) for T = exp(-1)
    T = np.exp(-alpha)
    d01, d12, d02 = m1 - m0, m2 - m1, m2 - m0
    M = np.zeros((d02, d01, d12))
    for i01 in range(d01):
        n1 = i01
        x01 = -(b0 - b1 - n1) / d01
        for i12 in range(d12):
            for r in range(-max_r, max_r + 1):
                n3 = n1 + i12 + d12 * r
                k = n3 % d02
                x12 = -(b1 + n1 - b2 - n3) / d12
                area = 0.5 * (d01 * d12 / d02) * (x12 - x01) ** 2
                M[k, i01, i12] += T ** area
    return M

alpha = 0.7
b0, b1, b2, b3 = 0.0, 0.13, 0.29, 0.41

# (1) Compare mu**2(L0, L1, L2) for slopes (0, 1, 2) with Jacobi theta formula
M012 = mu2_torus(0, b0, 1, b1, 2, b2, alpha)
c = 2 * b1 - b0 - b2
theta = np.array([
    sum(np.exp(-alpha * (r + (k + c) / 2.0) ** 2) for r in range(-25, 26))
    for k in (0, 1)
])
print("mu2(0,1,2) =", np.round(M012[:, 0, 0], 10))
print("theta err  =", np.max(np.abs(M012[:, 0, 0] - theta)))

# (2) Verify A-infinity associativity for (0,1,2,3) and (0,1,2,4)
M023 = mu2_torus(0, b0, 2, b2, 3, b3, alpha)
M123 = mu2_torus(1, b1, 2, b2, 3, b3, alpha)
M013 = mu2_torus(0, b0, 1, b1, 3, b3, alpha)
lhs = np.einsum("kji,jlm->klm", M023, M012).reshape(3)
rhs = np.einsum("kil,ljm->kjm", M013, M123).reshape(3)
print("(0,1,2,3) LHS =", np.round(lhs, 10))
print("(0,1,2,3) max assoc err =", np.max(np.abs(lhs - rhs)))

M024 = mu2_torus(0, b0, 2, b2, 4, b3, alpha)
M124 = mu2_torus(1, b1, 2, b2, 4, b3, alpha)
M014 = mu2_torus(0, b0, 1, b1, 4, b3, alpha)
lhs2 = np.einsum("kji,jlm->kim", M024, M012).reshape(4, 2)
rhs2 = np.einsum("kil,ljm->kjm", M014, M124).reshape(4, 2)
print("(0,1,2,4) max assoc err =", np.max(np.abs(lhs2 - rhs2)))
```

  **运行结果与解读**：(1) 三元组 $(0, 1, 2)$ 的两个输出分量值为 $[2.11849073,\; 2.11848438]$，与 Jacobi $\theta$-级数精确重合（最大误差 $8.88 \times 10^{-16}$）；(2) 四元组 $(0, 1, 2, 3)$ 的 $\mu^2(\mu^2(a, b), c)$ 与 $\mu^2(a, \mu^2(b, c))$ 均给出 $[5.18228411,\; 5.18228379,\; 5.18228379]$，误差为精确的 $0.0$；四元组 $(0, 1, 2, 4)$ 的 $4 \times 2$ 矩阵最大误差为 $1.33 \times 10^{-15}$。每一项正面积幂指数的精确重排都印证了 $A_\infty$-关系背后的四边形边界劈裂机制与椭圆 $\theta$-加法公式的等价性。

——

> [!NOTE] 无坐标—坐标—计算对照与跨卷接口：现代辛拓扑
> - **从有限维 Morse 到无限维 Floer**。第 17 章 Morse 复形计有限维流形上梯度流线，本章 Floer 复形计 $\bar{\partial}_J u = 0$（或其微扰方程）的伪全纯圆柱/条带；在无坐标表述下，前者是实值函数 $f$ 的负梯度流，后者是辛作用泛函 $\mathcal{A}_H$ 在 $\widetilde{\mathcal{L}}_0 M$ 上的负梯度流。
> - **气泡余维与代数变形**。闭曲面球面气泡在半正流形中余维 $\ge 2$，不破坏 Hamiltonian 情形 $\partial^2 = 0$；边界圆盘气泡余维为 $1$，产生曲率障碍 $\mathfrak{m}_0$（如 ${\mathbb{CP}}^1$ 上赤道弱无障碍而纬圆 $HF^* = 0$）。
> - **跨卷接口**。Fredholm 指标调用第 19 章与卷三·第 12、16 章；相对 Spin 定向调用第 16 章；$A_\infty$-增强、算畴与 Stasheff 多面体分别呼应卷一·第 14、17 章与卷四·第 16、20 章；$\mathcal{F}uk({\mathbb{T}}^2) \simeq D^b\mathrm{Coh}(E_\tau)$ 直接通往卷八·第 19 章同调镜像对称。

## 本章习题

1. **21.1** **[基础]**
    设平坦辛环面 ${\mathbb{T}}^2 = {\mathbb{R}}^2 / {\mathbb{Z}}^2$ 配备标准相容复结构 $J$ 与两条非平行直线 $L_0, L_1$。利用万有覆叠 $\pi : {\mathbb{R}}^2 \to {\mathbb{T}}^2$ 与圆盘 $\mathbb{D}$ 的单连通性，证明不存在任何非常值 $J$-全纯双角形（连接 $x, y \in L_0 \cap L_1$ 且两边界分别落于 $L_0, L_1$），从而 $\mu^1 = 0$；同理证明不存在任何以 $L_0$ 为边界的非常值 $J$-全纯圆盘（故 $\mathfrak{m}_0(L_0) = 0$）。
2. **21.2** **[基础]**
    在面积为 $4\pi$ 的单位球面 $(S^2, \omega)$ 上，赋予闭圆周标准 bounding Spin 结构与平坦 $\mathrm{U}(1)$-线丛（holonomy $\zeta \in \mathrm{U}(1)$）。比较两类闭 Lagrangian 圆周：(a) 赤道 $L_{\pi/2}$，计算两球帽面积均为 $2\pi$，写出超势 $W(\zeta)$ 与自 Floer 微分 $\mu^1(p) = (\zeta T^{2\pi} - \zeta^{-1} T^{2\pi})\,q$，说明恰在 $\zeta = \pm 1$ 时 $L_{\pi/2}$ 弱无障碍且 $HF^*((L_{\pi/2}, \pm 1), (L_{\pi/2}, \pm 1)) \cong H^*(S^1; \Lambda_{\mathrm{Nov}}) \ne 0$；(b) 纬圆 $L_{\pi/3} = \{z = \frac{1}{2}\}$，计算两球帽面积为 $\pi$ 与 $3\pi$，验证对任意 $\zeta \in \mathrm{U}(1)$ 均有 $\zeta T^\pi - \zeta^{-1} T^{3\pi}$ 为 $\Lambda_{\mathrm{Nov}}$ 可逆元故 $HF^*(L_{\pi/3}, L_{\pi/3}) = 0$，并显式构造将 $L_{\pi/3}$ 推离自身的 Hamiltonian 等距。
3. **21.3** **[进阶]**
    按定义 21.9（约定 $\mu^0 = 0$ 与约化度数 $\|a\| = |a| - 1$），显式展开 $k = 1, 2, 3$ 三条 $A_\infty$-关系。进一步证明：若在 $HF^*(L_0, L_1) \coloneqq \operatorname{ker}\mu^1 / \operatorname{im}\mu^1$ 上定义乘积 $[a_2] \cdot [a_1] \coloneqq (-1)^{|a_1|}[\mu^2(a_2, a_1)]$，则 (a) 该乘积在同调类上良定义；(b) 它在 $H^*(\mathcal{F}uk(M))$ 上严格满足结合律 $([a_3]\cdot[a_2])\cdot[a_1] = [a_3]\cdot([a_2]\cdot[a_1])$。
4. **21.4** **[进阶]**
    设 $(M, \omega)$ 为闭辛流形，$J$ 为 $\omega$-相容近复结构，$u : (\Sigma, j) \to M$ 是闭 Riemann 面到 $M$ 的 $J$-全纯曲线。(a) 利用命题 21.2 证明若 $\omega$ 是恰当形式（$\omega = \mathrm{d}\lambda$）或 $[u] = 0 \in H_2(M; {\mathbb{R}})$，则 $u$ 必为常值映射（特别地，满足 $\omega|_{\pi_2(M)} = 0$ 的闭辛流形不含非常值 $J$-全纯球面）；(b) 对余切丛 $T^*Q$ 上的标准恰当辛形式 $\omega = -\mathrm{d}\theta$，验证任何闭 Lagrangian 零截面 $Q$ 上不含非常值 $J$-全纯圆盘（$\mathfrak{m}_0(Q) = 0$）。
5. **21.5** **[挑战]**
    （**环面 ${\mathbb{T}}^2$ 上的四边平行四边形与非平凡 $\mu^3$ Massey 乘积**）在单位面积平坦辛环面 ${\mathbb{T}}^2 = {\mathbb{R}}^2 / {\mathbb{Z}}^2$（$\omega = \mathrm{d} x \wedge \mathrm{d} y$）上，取四条斜率为 $(0, 1, 0, 1)$ 的平移直线：
    
$$
L_0 : y = 0, \qquad L_1 : y = x, \qquad L_2 : y = b, \qquad L_3 : y = x + c,
$$

    其中 $0 < b < c < \frac{1}{2}$。记四个唯一交点为 $p_{01} = (0, 0)$，$p_{12} = (b, b)$，$p_{23} = (b - c, b)$，$p_{30} = (-c, 0)$。
    (a) 确定万有覆叠 ${\mathbb{R}}^2$ 中由这四个顶点围成的平行四边形并验证其面积为 $bc$；验证边界沿 $p_{30} \to p_{01} \to p_{12} \to p_{23} \to p_{30}$ 逆时针依次经过 $L_0, L_1, L_2, L_3$ 且 $L_0 \parallel L_2, L_1 \parallel L_3$（故所有中间 $\mu^2$ 均退化）；
    (b) 固定 $\tilde p_{01} = (0, 0)$ 并允许整格平移 $L_2 : y = b + k$（$k \in {\mathbb{Z}}$）与 $L_3 : y = x + c + n$（$n \in {\mathbb{Z}}$），判定哪些 $(k, n)$ 给出正定向凸平行四边形，由此导出完整级数
    
$$
\mu^3(p_{23}, p_{12}, p_{01}) = \Biggl(\sum_{k \ge 0,\, n \ge 0} \pm T^{(b+k)(c+n)} + \sum_{k' \ge 1,\, n' \ge 1} \pm T^{(k'-b)(n'-c)}\Biggr)\,p_{30}
$$

    （其中首项为 $\pm T^{bc}$），并解释该非平凡 $\mu^3$ 为何对应镜像椭圆曲线上的三重 Massey 乘积。
6. **21.6** **[编程]**
    扩展第 21.4 节 Python 脚本完成：(a) 对四元组斜率 $(0, 1, 2, 3)$ 与 $10$ 组随机截距 $(b_0, b_1, b_2, b_3)$ 验证 $A_\infty$-结合恒等式误差 $< 10^{-14}$，并在 $\alpha = 1$ 下数值验证三角形劈裂两段面积和精确相等；(b) 对 $(m_0, m_1, m_2) = (0, 2, 5)$ 构建 $5 \times 2 \times 3$ 的 $\mu^2$ 张量并检验其与 $(0, 1, 2, 5)$ 的 $A_\infty$-结合性。
