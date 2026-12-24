# 第 20 章 偏微分方程深水区：均匀化、自由边界与流体奇性

> [!TIP] 多尺度微观振荡、未知接触界面与涡旋伸展级联
> 第 15–17 章建立了 Sobolev 变分法、经典线性 PDE 以及守恒律/粘性解/NLS 等非线性模型；本章深入现代偏微分方程研究中最具挑战性的三座高峰：
>
> - **周期均匀化与补偿紧性**：复合材料电导率 $A(x/\varepsilon)$ 以微尺度 $\varepsilon \to 0$ 剧烈振荡，解 $u_\varepsilon$ 的梯度仅*弱收敛*而非强收敛。常规非线性极限会失效，必须借助**双尺度展开**与 Tartar–Murat 的 **div–curl 补偿紧性引理**推导有效宏观张量 $A_{\mathrm{eff}}$。
> - **障碍问题与自由边界**：弹性薄膜压在刚性障碍物 $\psi$ 上方，未知的接触区边界 $\Gamma = \partial\{u > \psi\}$ 随解本身共同决定。变分不等式给出存在唯一性，但核心难点是证明解达到**最优 $C^{1,1}$ 正则性**并借 Caffarelli 爆破分类刻画自由边界的光滑性与奇异点结构。
> - **不可压缩 Navier–Stokes 方程与奇性探索**：三维 NS 方程在能量标度下处于超临界态，Leray–Hopf 弱解已知全局存在，却未知唯一性与光滑性。本章推导 Ladyzhenskaya–Prodi–Serrin 临界正则判准，并解析 Terence Tao 针对平均三维 NS 方程构造的**有限时间爆破级联机制**。

## 20.1 周期均匀化、双尺度展开与补偿紧性

### 20.1.1 一维精确均匀化与高维周期单元问题

设 $\Omega \subset \mathbb{R}^n$ 为有界光滑域，$Y \coloneqq [0, 1)^n$ 为单位周期胞元。矩阵值系数 $A : \mathbb{R}^n \to \mathbb{R}^{n\times n}$ 设为 $Y$-周期可测函数，并满足一致椭圆与有界条件：存在 $0 < \alpha \le \beta < \infty$ 使

$$
\alpha |\xi|^2 \le \langle A(y)\xi, \xi \rangle, \quad |A(y)\xi| \le \beta |\xi|, \qquad \forall \xi \in \mathbb{R}^n,\; \text{a.e. } y \in Y.
$$

考察快速振荡边值问题（$f \in H^{-1}(\Omega)$）：

$$
-\operatorname{div}\!\bigl(A(x/\varepsilon)\nabla u_\varepsilon\bigr) = f \;\text{ 于 } \Omega, \qquad u_\varepsilon \in H^1_0(\Omega). \tag{20.1}
$$

在**一维情形**（$\Omega = (0, 1)$），方程化为 $-(a(x/\varepsilon) u_\varepsilon')' = f$。记通量 $\sigma_\varepsilon \coloneqq a(x/\varepsilon) u_\varepsilon'$，则 $-\sigma_\varepsilon' = f$。由能量一致有界知 $u_\varepsilon \rightharpoonup u_0$ 于 $H^1_0$、$\sigma_\varepsilon \rightharpoonup \sigma_0$ 于 $L^2$，且因 $-\sigma_\varepsilon' = f$ 在 $H^{-1}$ 中强紧，由 Rellich–Kondrachov 知 $\sigma_\varepsilon \to \sigma_0$ 于 $L^2$ 强收敛（事实上若 $f \in L^2$ 则 $\sigma_\varepsilon \in H^1$ 强收敛于 $C([0,1])$）。于是除以 $a(x/\varepsilon)$ 得

$$
u_\varepsilon' = a(x/\varepsilon)^{-1} \sigma_\varepsilon \xrightharpoonup{\;L^2\;} \left(\int_0^1 \frac{\mathrm{d} y}{a(y)}\right) \sigma_0.
$$

因此有效系数必为**调和平均** $a_{\mathrm{eff}} = \bigl(\int_0^1 a(y)^{-1}\,\mathrm{d} y\bigr)^{-1}$，而非算术平均 $\int_0^1 a(y)\,\mathrm{d} y$！

高维情形中，由于各向异性与环流路径存在，有效张量 $A_{\mathrm{eff}}$ 不再是简单的调和平均，而由**周期单元问题（cell problem）**决定。设形式双尺度渐近展开 $u_\varepsilon(x) \approx u_0(x) + \varepsilon u_1(x, x/\varepsilon) + \varepsilon^2 u_2(x, x/\varepsilon) + \cdots$，代入算子 $\nabla = \nabla_x + \varepsilon^{-1}\nabla_y$：

- $O(\varepsilon^{-1})$ 项给出 $-\operatorname{div}_y\bigl(A(y)(\nabla_x u_0 + \nabla_y u_1)\bigr) = 0$。分离变量令 $u_1(x, y) = \sum_{k=1}^n \chi_k(y)\,\partial_{x_k} u_0(x)$，得每个坐标方向 $e_k$ 对应的零均值周期**校正子（corrector）** $\chi_k \in H^1_{\mathrm{per}}(Y)$：
  
$$
-\operatorname{div}_y\!\bigl(A(y)(e_k + \nabla_y \chi_k(y))\bigr) = 0 \quad \text{于 } \mathbb{T}^n = \mathbb{R}^n/\mathbb{Z}^n. \tag{20.2}
$$
- $O(1)$ 项对 $y \in Y$ 取平均（周期散度项积分归零），立得宏观**均匀化方程** $-\operatorname{div}(A_{\mathrm{eff}}\nabla u_0) = f$，其中有效常矩阵元素为
  
$$
(A_{\mathrm{eff}})_{jk} \coloneqq \int_Y e_j^\top A(y)\bigl(e_k + \nabla_y \chi_k(y)\bigr)\,\mathrm{d} y. \tag{20.3}
$$

（当 $A$ 对称时，$(A_{\mathrm{eff}})_{jk}$ 满足 Voigt–Reuss 界：$\bigl(\int_Y A^{-1}\bigr)^{-1} \le A_{\mathrm{eff}} \le \int_Y A$，详见习题 20.2。）

### 20.1.2 Tartar 振荡测试函数、div–curl 引理与 $H$-收敛

> [!IMPORTANT] 引理 20.1（Murat–Tartar div–curl 补偿紧性引理）
> 设 $\Omega \subset \mathbb{R}^n$ 为开集，向量场序列 $E_\varepsilon, B_\varepsilon \in L^2(\Omega; \mathbb{R}^n)$ 满足：
>
> $$
> E_\varepsilon \rightharpoonup E, \qquad B_\varepsilon \rightharpoonup B \quad \text{于 } L^2(\Omega; \mathbb{R}^n),
> $$
>
>   且 $\{\operatorname{div} B_\varepsilon\}$ 在 $H^{-1}_{\mathrm{loc}}(\Omega)$ 中预紧（例如一致有界于 $L^2(\Omega)$），同时 $\{\operatorname{curl} E_\varepsilon\}$（即分布矩阵 $(\partial_i E_{\varepsilon,j} - \partial_j E_{\varepsilon,i})_{i,j}$）在 $H^{-1}_{\mathrm{loc}}(\Omega)$ 中预紧。则在分布意义下必有
>
> $$
> E_\varepsilon \cdot B_\varepsilon \rightharpoonup E \cdot B \quad \text{于 } \mathcal{D}'(\Omega).
> $$

**$E_\varepsilon = \nabla u_\varepsilon$ 情形的简洁完整证明与一般机理.** 在均匀化核心场景中，我们有 $u_\varepsilon \rightharpoonup u$ 于 $H^1(\Omega)$（即 $E_\varepsilon = \nabla u_\varepsilon$ 满足 $\operatorname{curl} E_\varepsilon \equiv 0$）以及 $-\operatorname{div} B_\varepsilon \to g$ 于 $H^{-1}(\Omega)$ 强收敛。任取测试函数 $\varphi \in C_c^\infty(\Omega)$，直接分部积分：
  
$$
\begin{aligned}
\int_\Omega (\nabla u_\varepsilon \cdot B_\varepsilon)\,\varphi\,\mathrm{d} x
    &= \langle -\operatorname{div} B_\varepsilon,\, \varphi u_\varepsilon \rangle_{H^{-1}, H^1_0}
       - \int_\Omega u_\varepsilon\,(B_\varepsilon \cdot \nabla\varphi)\,\mathrm{d} x.
\end{aligned}
$$

  由 Rellich–Kondrachov 紧嵌入（第 15 章），$\varphi u_\varepsilon \to \varphi u$ 强收敛于 $L^2$ 且弱收敛于 $H^1_0$：第一项是 $H^{-1}$ **强收敛**与 $H^1_0$ 弱收敛之配对，收敛于 $\langle -\operatorname{div} B, \varphi u\rangle$；第二项是 $L^2$ **强收敛**（$u_\varepsilon \to u$）与 $L^2$ 弱收敛（$B_\varepsilon \cdot \nabla\varphi \rightharpoonup B\cdot\nabla\varphi$）之配对，收敛于 $-\int_\Omega u(B\cdot\nabla\varphi)\,\mathrm{d} x$。重新分部积分即得 $\int_\Omega (\nabla u \cdot B)\varphi\,\mathrm{d} x$！

  对于一般非无旋场 $E_\varepsilon$，在光滑截断 $\varphi$ 后通过 Hodge 分解（或频域符号投影 $\Pi_{\mathrm{grad}}(\xi) = \frac{\xi\otimes\xi}{|\xi|^2}$ 与 $\Pi_{\mathrm{div}}(\xi) = I - \frac{\xi\otimes\xi}{|\xi|^2}$）拆分：$\widehat{\varphi E_\varepsilon}$ 的散度部分与 $\widehat{\varphi B_\varepsilon}$ 的旋度部分在 Fourier 空间中逐点正交，余项均因 $\operatorname{curl} E_\varepsilon$ 与 $\operatorname{div} B_\varepsilon$ 的 $H^{-1}$ 紧性转化为强收敛，从而完成一般 div–curl 引理的证明。 $\blacksquare$

> [!IMPORTANT] 定理 20.2（周期均匀化收敛定理与 $H$-收敛）
> 设 $A(y)$ 满足一致椭圆与有界条件且 $Y$-周期，$u_\varepsilon \in H^1_0(\Omega)$ 为 (20.1) 的唯一弱解。则当 $\varepsilon \to 0^+$ 时：
>
> 1. $u_\varepsilon \rightharpoonup u_0$ 于 $H^1_0(\Omega)$ 且 $u_\varepsilon \to u_0$ 强收敛于 $L^2(\Omega)$；
> 2. 通量弱收敛：$A(x/\varepsilon)\nabla u_\varepsilon \rightharpoonup A_{\mathrm{eff}}\nabla u_0$ 于 $L^2(\Omega; \mathbb{R}^n)$；
> 3. $u_0 \in H^1_0(\Omega)$ 是常系数椭圆方程 $-\operatorname{div}(A_{\mathrm{eff}}\nabla u_0) = f$ 的唯一弱解，且 $A_{\mathrm{eff}}$ 一致椭圆（$\langle A_{\mathrm{eff}}\xi, \xi\rangle \ge \alpha |\xi|^2$）。
>
>   （对于非周期系数序列 $A_\varepsilon$，Murat–Tartar 定义 **$H$-收敛** $A_\varepsilon \xrightarrow{H} A_{\mathrm{eff}}$ 即对一切 $f \in H^{-1}$ 满足 (1)–(2)，并证得一致椭圆有界系数族关于 $H$-收敛**序列紧致**。）

**Tartar 能量方法完整证明.** 以 $u_\varepsilon$ 测试 (20.1) 得 $\alpha\|\nabla u_\varepsilon\|_{L^2}^2 \le \|f\|_{H^{-1}}\|u_\varepsilon\|_{H^1_0}$，借 Poincaré 不等式知 $\|u_\varepsilon\|_{H^1_0}$ 一致有界，从而通量 $\xi_\varepsilon \coloneqq A(x/\varepsilon)\nabla u_\varepsilon$ 在 $L^2$ 中一致有界。沿子列有 $u_\varepsilon \rightharpoonup u_0$ 于 $H^1_0$、$\xi_\varepsilon \rightharpoonup \xi_0$ 于 $L^2$，取极限立即得到 $-\operatorname{div}\xi_0 = f$。

  关键一步是识别 $\xi_0 = A_{\mathrm{eff}}\nabla u_0$。对任意固定方向 $\eta \in \mathbb{R}^n$，引入**伴随单元校正子** $w_k \in H^1_{\mathrm{per}}(Y)$ 满足 $-\operatorname{div}_y\bigl(A^\top(y)(e_k + \nabla_y w_k)\bigr) = 0$，并构造 Tartar 振荡测试函数
  
$$
v_\varepsilon(x) \coloneqq x_k + \varepsilon w_k(x/\varepsilon), \qquad \eta_\varepsilon(x) \coloneqq A^\top(x/\varepsilon)\nabla v_\varepsilon(x).
$$

  显然 $v_\varepsilon \rightharpoonup x_k$ 于 $H^1(\Omega)$ 且 $\operatorname{div}\eta_\varepsilon \equiv 0$（由链式法则与伴随单元方程精确消去）。同时 $\xi_\varepsilon = A(x/\varepsilon)\nabla u_\varepsilon$ 满足 $-\operatorname{div}\xi_\varepsilon = f$（$H^{-1}$ 常值强紧），而 $\nabla u_\varepsilon$ 与 $\nabla v_\varepsilon$ 皆无旋。对两对向量场分别应用引理 20.1 并利用精确逐点恒等式 $\xi_\varepsilon \cdot \nabla v_\varepsilon = \langle A(x/\varepsilon)\nabla u_\varepsilon, \nabla v_\varepsilon\rangle = \nabla u_\varepsilon \cdot \eta_\varepsilon$：
  
$$
\xi_\varepsilon \cdot \nabla v_\varepsilon \rightharpoonup \xi_0 \cdot e_k, \qquad
    \nabla u_\varepsilon \cdot \eta_\varepsilon \rightharpoonup \nabla u_0 \cdot \eta_0,
$$

  其中 $\eta_0 = \int_Y A^\top(y)(e_k + \nabla_y w_k)\,\mathrm{d} y$ 是周期函数弱极限的平均值。于是 $\xi_0 \cdot e_k = \nabla u_0 \cdot \eta_0$！核对矩阵元素：由校正子弱形式 $\int_Y \langle A\nabla\chi_j, e_k + \nabla w_k\rangle = 0$，有
  
$$
(\eta_0)_j = \int_Y \langle e_j, A^\top(e_k + \nabla w_k)\rangle = \int_Y \langle A(e_j + \nabla\chi_j), e_k\rangle = (A_{\mathrm{eff}})_{kj}.
$$

  由此立得 $\xi_0 = A_{\mathrm{eff}}\nabla u_0$。最后验证椭圆性：对任意 $\xi \in \mathbb{R}^n$，取 $\chi_\xi = \sum \xi_k\chi_k$，由单元问题弱形式得 $\langle A_{\mathrm{eff}}\xi, \xi\rangle = \int_Y \langle A(\xi + \nabla\chi_\xi), \xi + \nabla\chi_\xi\rangle\,\mathrm{d} y \ge \alpha\int_Y |\xi + \nabla\chi_\xi|^2\,\mathrm{d} y \ge \alpha|\xi|^2$（因 $\int_Y \nabla\chi_\xi\,\mathrm{d} y = 0$）。由极限唯一性，整列无需抽子列即收敛。 $\blacksquare$

## 20.2 障碍问题、最优 $C^{1,1}$ 正则性与自由边界

设 $\Omega \subset \mathbb{R}^n$ 为有界光滑域，$\psi \in C^2(\overline{\Omega})$ 为刚性**障碍物**（boundary 满足 $\psi < g$ 于 $\partial\Omega$），定义非空闭凸容许集

$$
\mathcal{K} \coloneqq \bigl\{v \in H^1(\Omega) \;\big|\; v \ge \psi \text{ a.e. 于 } \Omega,\; v|_{\partial\Omega} = g\bigr\}.
$$

**经典障碍问题**求 $u \in \mathcal{K}$ 极小化 Dirichlet 能量 $J(v) = \frac{1}{2}\int_\Omega |\nabla v|^2\,\mathrm{d} x$。由 Hilbert 空间闭凸集投影定理（第 12 章）立得存在唯一解 $u$，其等价刻画为**变分不等式**：

$$
\int_\Omega \nabla u \cdot \nabla(v - u)\,\mathrm{d} x \ge 0, \qquad \forall v \in \mathcal{K}. \tag{20.4}
$$

在强意义下，这等价于互补问题：$-\Delta u \ge 0$、$u \ge \psi$ 且 $(-\Delta u)(u - \psi) = 0$。将领域分为**接触集** $\Lambda \coloneqq \{u = \psi\}$、**非接触集** $U \coloneqq \{u > \psi\}$（其上 $u$ 严格调和 $\Delta u = 0$）以及待求的**自由边界** $\Gamma \coloneqq \partial U \cap \Omega$。

作标准化代换 $w \coloneqq u - \psi \ge 0$（设 $f \coloneqq -\Delta\psi \ge c_0 > 0$ 为严格凹障碍原型，如 $f \equiv 1$），则问题化为

$$
w \ge 0, \qquad \Delta w = \mathbf{1}_{\{w > 0\}} \quad \text{（记 } \{w > 0\} = U,\; \{w = 0\} = \Lambda \text{）}. \tag{20.5}
$$

> [!IMPORTANT] 定理 20.3（障碍问题的最优 $C^{1,1}$ 正则性与非退化性）
> 设 $w \in H^1(B_1)$ 为 (20.5) 在单位球 $B_1 \subset \mathbb{R}^n$ 中的解，且 $0 \in \Gamma = \partial\{w > 0\}$。则存在仅依赖维数 $n$ 的常数 $C_n, c_n > 0$ 使：
>
> 1. **二次增长上界**：对一切 $r \in (0, 1/2)$，均有 $\sup_{B_r(0)} w \le C_n r^2$；
> 2. **最优 $C^{1,1}$ 正则性**：$w \in C^{1,1}(B_{1/2})$，即 $\|D^2 w\|_{L^\infty(B_{1/2})} \le C_n$（注意 $\Delta w = \mathbf{1}_{\{w>0\}}$ 沿 $\Gamma$ 发生阶跃间断，故 $C^{1,1}$ 是**最优**正则性，不可提升至 $C^2$）；
> 3. **二次非退化下界**：对任意 $x_0 \in \overline{\{w > 0\}} \cap B_{1/2}$ 与 $B_r(x_0) \subset B_1$，均有
>
> $$
> \sup_{B_r(x_0)} w \ge \frac{1}{2n}\,r^2.
> $$

**(3) 非退化性与 (1)–(2) 尺度缩放推导.** **先证 (3)（极值原理简洁证法）**：先取 $x_0 \in \{w > 0\}$，构造辅助函数 $v(x) \coloneqq w(x) - \frac{1}{2n}|x - x_0|^2$。在开集 $D \coloneqq \{w > 0\} \cap B_r(x_0)$ 内，由 $\Delta w = 1$ 与 $\Delta(|x-x_0|^2) = 2n$ 得 $\Delta v \equiv 0$（精确调和！）。因 $x_0 \in D$ 且 $v(x_0) = w(x_0) > 0$，由调和函数极值原理（第 7/16 章）知 $\max_{\partial D} v \ge v(x_0) > 0$。然而在自由边界部分 $\partial D \cap \{w = 0\}$ 上，$v(x) = -\frac{1}{2n}|x - x_0|^2 < 0$，故正极大值*只能*出现在 $\partial B_r(x_0) \cap \{w > 0\}$ 上！因此存在 $y \in \partial B_r(x_0)$ 使 $w(y) - \frac{1}{2n}r^2 > 0$，即 $\sup_{B_r(x_0)} w \ge \frac{1}{2n}r^2$。再由连续性取极限推广至一切 $x_0 \in \overline{\{w > 0\}}$。

  **再证 (1)–(2)**：由惩罚逼近 $-\Delta w_\varepsilon + \beta_\varepsilon(w_\varepsilon) = 1$（$\beta_\varepsilon$ 单调光滑逼近阶跃函数）与 Harnack 不等式可先得 $w \in C^{1,\alpha}$ 与分布意义下 $0 \le \Delta w \le 1$；更进一步，证明存在 $C_n$ 使自由边界点 $0 \in \Gamma$ 附近满足 $\sup_{B_r} w \le C_n r^2$（若不成立，则用 $S_k = \sup_{B_{2^{-k}}} w$ 归一化后作抛物重标度 $w_k(x) = w(2^{-k}x)/S_k$ 抽出全局非负调和/次调和极限，结合 $w_k(0) = 0, \nabla w_k(0) = 0$ 与 Liouville/极值原理导出矛盾）。由此，在任意内点 $x \in \{w > 0\}$ 取到自由边界距离 $d = \operatorname{dist}(x, \Lambda)$，在球 $B_d(x)$ 内 $\Delta w = 1$ 且 $0 \le w \le C_n d^2$，代入椭圆内部二阶 Schauder/Cauchy 估计（第 16 章）立得 $|D^2 w(x)| \le \frac{C}{d^2}\sup_{B_d(x)} w \le C_n'$；而在接触集内部 $D^2 w = 0$ a.e.，故全域一致有界 $\|D^2 w\|_{L^\infty} \le C_n'$！ $\blacksquare$

> [!IMPORTANT] 定理 20.4（Caffarelli 爆破分类与自由边界正则性（核心陈述））
> 设 $w$ 为 (20.5) 之解，$x_0 \in \Gamma = \partial\{w > 0\}$。考虑二次缩放族 $w_r(x) \coloneqq \frac{w(x_0 + rx)}{r^2}$。由定理 20.3 的 $C^{1,1}$ 一致上界与非退化下界，任一序列 $r_k \to 0^+$ 均存在子列在 $C^{1,\alpha}_{\mathrm{loc}}(\mathbb{R}^n)$ 中收敛至非平凡全局解 $w_0$。Caffarelli 证明了仅有两种可能的**爆破轮廓（blow-up profiles）**：
>
> 1. **正则点**（half-space solution）：$w_0(x) = \frac{1}{2}\bigl((x \cdot e)_+\bigr)^2$（某个单位向量 $e \in S^{n-1}$）。此时存在 $r_0 > 0$ 使 $\Gamma \cap B_{r_0}(x_0)$ 是 $C^{1,\alpha}$（进而由 Kinderlehrer–Nirenberg 提升为 $C^\infty$ 乃至实解析）光滑超曲面！
> 2. **奇异点**（polynomial solution）：$w_0(x) = \frac{1}{2} x^\top Q x$（半正定对称矩阵 $Q \ge 0$ 且 $\operatorname{tr} Q = 1$）。奇异点集 $\Sigma$ 局部被包含于有限个低维 $C^1$ 流形的并集中（特别在二维中表现为尖点或孤立点）。

## 20.3 三维不可压缩 Navier–Stokes 方程与平均爆破机制

考察三维不可压缩 Navier–Stokes（NS）方程（运动粘性系数 $\nu > 0$）：

$$
\partial_t u + (u \cdot \nabla) u - \nu \Delta u = -\nabla p, \qquad \operatorname{div} u = 0, \qquad u|_{t=0} = u_0. \tag{20.6}
$$

**标度分析（量纲直觉）**：NS 方程在抛物伸缩 $u_\lambda(x, t) \coloneqq \lambda u(\lambda x, \lambda^2 t)$、$p_\lambda(x, t) \coloneqq \lambda^2 p(\lambda x, \lambda^2 t)$ 下严格不变。计算时空混合 Lebesgue 范数 $\|u_\lambda\|_{L^p_t L^q_x} = \lambda^{1 - 2/p - 3/q} \|u\|_{L^p_t L^q_x}$：

- **能量守恒量** $\sup_t \|u\|_{L^2_x}^2 + 2\nu\int_0^T \|\nabla u\|_{L^2_x}^2\,\mathrm{d} t \le \|u_0\|_{L^2_x}^2$（$p=\infty, q=2$）对应指数 $1 - 0 - \frac{3}{2} = -\frac{1}{2} < 0$，属于**能量超临界**（放大微尺度 $\lambda \to \infty$ 时能量反而变小，无法自动控制高频奇性！）；
- **临界（标度不变）空间**满足**Ladyzhenskaya–Prodi–Serrin（LPS）条件**：
  
$$
\frac{2}{p} + \frac{3}{q} = 1, \qquad 3 \le q \le \infty
    \quad \text{（含端点 } L^\infty_t L^3_x,\; L^2_t L^\infty_x \text{ 与 } \dot{H}^{1/2} \text{）}.
$$

> [!IMPORTANT] 定理 20.5（Leray–Hopf 弱解与 Ladyzhenskaya–Prodi–Serrin 正则性判准）
> 设 $u_0 \in L^2(\mathbb{R}^3)$ 且 $\operatorname{div} u_0 = 0$。
>
> 1. **全局弱解存在性（Leray 1934）**：存在全局分布弱解 $u \in L^\infty(0, \infty; L^2) \cap L^2(0, \infty; \dot{H}^1)$ 满足能量不等式
>
> $$
> \frac{1}{2}\|u(t)\|_{L^2}^2 + \nu\int_0^t \|\nabla u(s)\|_{L^2}^2\,\mathrm{d} s \le \frac{1}{2}\|u_0\|_{L^2}^2.
> $$
> 2. **LPS 正则性判准**：若某光滑解 $u$ 在最大存在区间 $[0, T^*)$（$T^* < \infty$）满足 $u \in L^p(0, T^*; L^q(\mathbb{R}^3))$，其中 $\frac{2}{p} + \frac{3}{q} = 1$ 且 $3 < q \le \infty$（端点 $L^\infty_t L^3_x$ 亦由 Escauriaza–Seregin–Šver\'ak 2003 攻克），则 $u$ 可光滑延拓越过 $T^*$（不发生爆破）。

**非端点 LPS 判准 $3 < q \le \infty$ 的完整能量估计推导.** 取 $H^1$ 能量（涡量/拟能 enstrophy）恒等式：将 (20.6) 与 $-\Delta u$ 作 $L^2$ 内积，压项因 $\operatorname{div}\Delta u = 0$ 消去，得
  
$$
\frac{1}{2}\frac{\mathrm{d}}{\mathrm{d} t}\|\nabla u\|_{L^2}^2 + \nu\|\Delta u\|_{L^2}^2
    = \int_{\mathbb{R}^3} \bigl((u \cdot \nabla)u\bigr) \cdot \Delta u\,\mathrm{d} x
    \le \|u\|_{L^q}\,\|\nabla u\|_{L^{r}}\,\|\Delta u\|_{L^2},
$$

  其中由三因子 Hölder 不等式选取 $\frac{1}{q} + \frac{1}{r} + \frac{1}{2} = 1$，即 $\frac{1}{r} = \frac{1}{2} - \frac{1}{q}$（因 $3 < q \le \infty$，故 $2 \le r < 6$）。
  对 $\|\nabla u\|_{L^r}$ 应用三维 Gagliardo–Nirenberg 插值不等式（第 6/15 章）：记 $\theta \coloneqq \frac{3}{q} \in [0, 1)$，核查指标 $\frac{1}{r} = (1 - \theta)\frac{1}{2} + \theta\frac{1}{6} = \frac{1}{2} - \frac{\theta}{3} = \frac{1}{2} - \frac{1}{q}$ 精确匹配，结合 Sobolev 嵌入 $\dot{H}^1(\mathbb{R}^3) \hookrightarrow L^6(\mathbb{R}^3)$ 得
  
$$
\|\nabla u\|_{L^r} \le C \|\nabla u\|_{L^2}^{1 - 3/q}\,\|\Delta u\|_{L^2}^{3/q}.
$$

  代入上式并使用 Young 不等式（共轭指数为 $\frac{2}{1 + 3/q}$ 与 $\frac{2}{1 - 3/q}$，注意因 $q > 3$ 故 $1 + \frac{3}{q} < 2$！）：
  
$$
\begin{aligned}
\frac{1}{2}\frac{\mathrm{d}}{\mathrm{d} t}\|\nabla u\|_{L^2}^2 + \nu\|\Delta u\|_{L^2}^2
    &\le C \|u\|_{L^q}\,\|\nabla u\|_{L^2}^{1 - 3/q}\,\|\Delta u\|_{L^2}^{1 + 3/q} \\
    &\le \frac{\nu}{2}\|\Delta u\|_{L^2}^2 + C_{\nu, q}\,\|u\|_{L^q}^{\frac{2q}{q-3}}\,\|\nabla u\|_{L^2}^2.
\end{aligned}
$$

  注意到指数 $\frac{2q}{q-3} = \frac{2}{1 - 3/q} = p$！吸收 $\frac{\nu}{2}\|\Delta u\|_{L^2}^2$ 后得到微分不等式 $\frac{\mathrm{d}}{\mathrm{d} t}\|\nabla u\|_{L^2}^2 \le 2C_{\nu, q}\|u\|_{L^q}^p \|\nabla u\|_{L^2}^2$。因 $u \in L^p(0, T^*; L^q)$，应用 Gronwall 引理即知 $\sup_{t \in [0, T^*)}\|\nabla u(t)\|_{L^2} < \infty$（进而所有高阶 Sobolev 范数一致有界），从而光滑解延拓越过 $T^*$！ $\blacksquare$

> **注 20.6（双线性结构平均化与平均三维 NS 有限时间爆破）**：记 Leray 投影 $\mathbb{P}$ 并将 NS 方程抽象写作 $\partial_t u + \nu A u = B(u, u)$（其中 $B(u, u) = -\mathbb{P}\operatorname{div}(u \otimes u)$ 为满足能量正交性 $\langle B(u, u), u \rangle = 0$ 且具备相同 $-1$ 阶标度与对称性的双线性算子）。Terence Tao（2016）证明了仅依赖这些抽象结构——*能量恒等式、标度对称性与局部频率交互*——不足以排除爆破：他对 $B$ 施加保持能量正交与标度律的群平均构造出平均双线性算子 $\tilde{B}$，在频域二进壳层上编码出**泵浦门、放大门与转子门**等二次逻辑电路，迫使单位能量波包依次沿几何级数高频壳层 $N_n \sim \lambda^n$ 无耗散地逐级传递并在有限时间 $T^* < \infty$ 内发生能量爆破（$\|u(t)\|_{\dot{H}^1} \to \infty$）。其启发在于：若三维真实 NS 方程全球正则，证明*必须*深度利用 $\tilde{B}$ 被抹平的具体几何相消与涡量结构；反之若要构造真实爆破，则需要超越壳层平均的物理空间涡旋编织机制。

## 20.4 数值镜像：周期均匀化收敛与 PSOR 障碍自由边界

——

#### 数值与代码镜像：Python / SciPy：一维周期均匀化 $O(\varepsilon)$ 误差阶与障碍问题自由边界定位

下方脚本演示两项经典 PDE 深水区数值检验：(A) 求解 $-(a(x/\varepsilon) u_\varepsilon')' = 1$（$x \in (0, 1)$，$u_\varepsilon(0) = u_\varepsilon(1) = 0$，$a(y) = 2 + \sin(2\pi y)$），精确调和平均为 $a_{\mathrm{eff}} = \bigl(\int_0^1 (2+\sin 2\pi y)^{-1}\,\mathrm{d} y\bigr)^{-1} = \sqrt{3} \approx 1.73205081$，验证 $\varepsilon = 1/8, 1/16, 1/32, 1/64$ 下 $\|u_\varepsilon - u_0\|_{L^\infty}$ 呈精确一阶 $O(\varepsilon)$ 收敛；(B) 采用投影超松弛法（PSOR，$\omega = 1.92$）求解 $[-1, 1]$ 上抛物障碍 $\psi(x) = 1 - 4x^2$ 的障碍问题，与解析自由边界 $a^* = 1 - \frac{\sqrt{3}}{2} \approx 0.133975$ 比对。

```python
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

def demo_homogenization():
    a_eff = np.sqrt(3.0)
    u0 = lambda x: 0.5 * x * (1.0 - x) / a_eff
    errs = []
    for m in (8, 16, 32, 64):
        eps = 1.0 / m
        N = 64 * m
        h = 1.0 / N
        x_mid = (np.arange(N) + 0.5) * h
        a_mid = 2.0 + np.sin(2.0 * np.pi * x_mid / eps)
        main_d = (a_mid[:-1] + a_mid[1:]) / h**2
        off_d = -a_mid[1:-1] / h**2
        A = sparse.diags([off_d, main_d, off_d], [-1, 0, 1], format="csc")
        u = spsolve(A, np.ones(N - 1))
        err = float(np.max(np.abs(u - u0(np.arange(1, N) * h))))
        errs.append((m, err))
    for i, (m, err) in enumerate(errs):
        rate = np.log2(errs[i - 1][1] / err) if i > 0 else float("nan")
        print(f"eps=1/{m:2d}: ||u_eps - u0||_inf={err:.6e}, rate={rate:.3f}")

def demo_obstacle():
    a_exact = 1.0 - np.sqrt(3.0) / 2.0
    N = 400
    x = np.linspace(-1.0, 1.0, N + 1)
    psi = 1.0 - 4.0 * x**2
    u = np.maximum(psi, 0.0)
    w = 1.92
    for _ in range(1200):
        for i in range(1, N):
            u[i] = max(psi[i], (1.0 - w) * u[i] + 0.5 * w * (u[i - 1] + u[i + 1]))
    contact = np.where(u <= psi + 1e-8)[0]
    a_num = 0.5 * (x[contact[-1]] - x[contact[0]])
    u_exact = np.where(
        np.abs(x) <= a_exact,
        psi,
        (1.0 - 4.0 * a_exact**2) * (1.0 - np.abs(x)) / (1.0 - a_exact),
    )
    print(f"Obstacle: exact a*={a_exact:.6f}, num a*={a_num:.6f}, "
          f"||u-u*||_inf={np.max(np.abs(u - u_exact)):.3e}")

if __name__ == "__main__":
    demo_homogenization()
    demo_obstacle()
```

  **现象解读**：在实验 (A) 中，随着 $\varepsilon$ 从 $1/8$ 逐次折半至 $1/64$，最大误差 $\|u_\varepsilon - u_0\|_\infty$ 依次为 $5.455\times 10^{-3}$、$2.894\times 10^{-3}$、$1.489\times 10^{-3}$、$7.550\times 10^{-4}$，实测收敛阶分别为 $0.915, 0.959, 0.980$，平滑趋近于理论最优阶 $1$；在实验 (B) 中，网格步长 $h = 0.005$ 下 PSOR 在 $1200$ 步迭代后将自由边界定位至 $a_{\mathrm{num}} = 0.135000$（精确值 $0.133975$，落入单个网格单元精度内），全场 $L^\infty$ 误差低至 $1.786 \times 10^{-5}$。

——

## 本章习题

1. **20.1** **[基础]**
    设 $a(y) = 2 + \cos(2\pi y)$ 为 $1$-周期电导率，考察一维均匀化问题 $-(a(x/\varepsilon) u_\varepsilon')' = f$，$u_\varepsilon(0) = u_\varepsilon(1) = 0$。
    (a) 用留数定理或半角代换精确计算调和平均 $a_{\mathrm{eff}} = \bigl(\int_0^1 a(y)^{-1}\,\mathrm{d} y\bigr)^{-1}$ 与算术平均 $\bar{a}$，验证严格不等式 $a_{\mathrm{eff}} < \bar{a}$；
    (b) 显式解出一维周期校正子 $\chi \in H^1_{\mathrm{per}}(0, 1)$（满足 $\bigl(a(y)(1 + \chi'(y))\bigr)' = 0$ 且 $\int_0^1 \chi = 0$），并验证式 (20.3) 恰给出 $\sqrt{3}$。
2. **20.2** **[基础]**
    在一维对称区间 $(-1, 1)$ 上求解障碍问题：极小化 $\frac{1}{2}\int_{-1}^1 (v')^2\,\mathrm{d} x$（约束 $v \ge \psi(x) \coloneqq 1 - 4x^2$ 与 $v(\pm 1) = 0$）。通过接触点处 $u$ 与 $\psi$ 的 $C^1$ 相切条件导出关于自由边界 $a \in (0, 1)$ 的二次方程，求得唯一解析解 $a^* = 1 - \frac{\sqrt{3}}{2}$，并直接验证 $u \in C^{1,1}(-1, 1) \setminus C^2(-1, 1)$（指出二阶导数在 $x = \pm a^*$ 处的跳跃值）。
3. **20.3** **[进阶]**
    （**Voigt–Reuss 对称有效张量双侧界**）设 $A(y)$ 为对称、一致椭圆有界且 $Y$-周期的 $n\times n$ 矩阵值函数。证明由单元问题 (20.2) 与式 (20.3) 定义的 $A_{\mathrm{eff}}$ 对称，且在对称矩阵 Loewner 序下满足
    
$$
\left(\int_Y A(y)^{-1}\,\mathrm{d} y\right)^{-1} \le A_{\mathrm{eff}} \le \int_Y A(y)\,\mathrm{d} y.
$$

    （提示：上界直接取变分极小值定义中的测试场 $\nabla\phi = 0$；下界利用余能量 $\int_Y \langle A^{-1}\sigma, \sigma\rangle\,\mathrm{d} y$ 在无散场上的极小性。）
4. **20.4** **[进阶]**
    设 $u_\varepsilon(x) = \varepsilon\sin(x_1/\varepsilon)$ 为 $\mathbb{R}^2$ 上振荡函数。检验：
    (a) $u_\varepsilon \to 0$ 于 $L^\infty$ 且 $\nabla u_\varepsilon \rightharpoonup 0$ 于 $L^2_{\mathrm{loc}}$ 弱收敛，但 $|\nabla u_\varepsilon|^2 \not\rightharpoonup 0$；
    (b) 将 $E_\varepsilon = \nabla u_\varepsilon$ 与 $B_\varepsilon = \nabla u_\varepsilon$ 代入 div–curl 引理 20.1，具体验证哪一条假设（$\operatorname{div} B_\varepsilon$ 的 $H^{-1}_{\mathrm{loc}}$ 紧性还是 $\operatorname{curl} E_\varepsilon$ 的紧性）失效；对比取 $B_\varepsilon = \nabla^\perp u_\varepsilon = (-\partial_2 u_\varepsilon, \partial_1 u_\varepsilon)$（此时 $\operatorname{div} B_\varepsilon \equiv 0$）后的内积极限。
5. **20.5** **[挑战]**
    （**二维层状复合材料的精确有效张量**）设二维 $Y$-周期材料仅沿 $x_1$ 方向振荡：$A(y_1, y_2) = a(y_1) I_2$（各向同性标量函数 $a$ 仅依赖 $y_1$）。显式解出两个方向的单元校正子 $\chi_1, \chi_2$ 与有效矩阵 $A_{\mathrm{eff}}$，证明沿分层垂直方向 $e_1$ 取**调和平均** $\bigl(\int_0^1 a^{-1}\bigr)^{-1}$，而沿分层平行方向 $e_2$ 取**算术平均** $\int_0^1 a$——直观对应电路串联（等电流）与并联（等电压）。
6. **20.6** **[编程]**
    编写自包含 Python（NumPy / SciPy）脚本求解 Tao 简化级联爆破原型 ODE（二进壳层模型）：$\dot{X}_n = \lambda^{n-1} X_{n-1}^2 - \lambda^n X_n X_{n+1} - \nu \lambda^{2n} X_n$（$n = 0, 1, \dots, 18$，$\lambda = 2.0$，初值 $X_0(0) = 1$ 其余为 $0$，截断 $X_{19} \equiv 0$），在无粘（$\nu = 0$）与小粘性（$\nu = 10^{-3}$）下验证总能量 $E(t) = \frac{1}{2}\sum_n X_n(t)^2$ 守恒（或严格耗散），并比较能量质心壳层 $\bar{n}(t) = \sum n X_n^2 / (2E)$ 与拟能（enstrophy）$\sum \lambda^{2n} X_n^2$ 的急剧爆破前兆。
