# 第 9 章 有限元（FEM/DG）、自适应网格、谱方法与伴随优化

> [!TIP] 从变分投影到亿级参数的 $O(1)$ 伴随梯度
> 一块几何形状复杂的导热芯片上布置了 $10$ 个温度传感器，而我们需要反演表面上 $10^5$ 个空间网格点处的未知热源分布，使模拟温度与实测数据吻合。首先，复杂边界与材料间断使规则差分网格难以适用，必须借助基于积分弱形式的*有限元方法*在非结构三角网格上建立稳定离散，并通过局部残差自动在热流奇异处加密网格；其次，若用有限差分逐个扰动 $10^5$ 个热源参数来求目标泛函的梯度，每步优化迭代都要求解 $10^5$ 次大型偏微分方程，计算代价极高。
>
> 本章将变分偏微分方程离散理论与现代 PDE 约束优化衔接起来，围绕三条主线展开：
>
> 1. **有限元、自适应网格、DG 与谱方法**：以 Lax–Milgram 与 Céa 引理建立先验收敛骨架，用 Aubin–Nitsche 对偶技巧将 $L^2$ 精度提升至 $O(h^2)$，导出可计算的后验残差自适应指示子，并延展至间断 Galerkin 与全局谱方法；
> 2. **反问题不适定性与正则化**：剖析热方程逆时反演的指数高频放大效应，揭示 Tikhonov 谱滤波与高斯贝叶斯后验众数（MAP）的内在等价性；
> 3. **伴随状态法与离散一致性**：以 Lagrange 乘子法导出与参数维数无关的 $O(1)$ 伴随梯度方法，辨明“先离散后伴随”与“先伴随后离散”两条路径的本质分野。

## 9.1 有限元弱形式、先验与后验误差、DG 与谱方法

考虑有界 Lipschitz 多边形区域 $\Omega \subset {\mathbb{R}}^d$（$d=1,2,3$）上的二阶椭圆边值问题

$$
-\operatorname{div}(\kappa \nabla u) = f \quad \text{于 }\Omega,
  \qquad u = 0 \quad \text{于 }\partial\Omega, \tag{9.1}
$$

其中扩散系数满足一致椭圆条件 $0 < \kappa_{\min} \le \kappa(x) \le \kappa_{\max} < \infty$，右端源项 $f\in L^2(\Omega)$。传统强解要求 $u\in C^2(\Omega)$，在拐角奇性或间断系数下往往不存在；将方程乘以光滑测试函数 $v\in C_c^\infty(\Omega)$ 并应用 Green 分部积分公式，即可把二阶导数均摊给试探函数与测试函数，从而将问题自然延拓至卷三第 15 章建立的 Sobolev 空间 $V \coloneqq H_0^1(\Omega)$。

> [!NOTE] 定义 9.1（变分弱形式与 P1 有限元刚度/质量矩阵）
> 定义双线性形式 $a: V\times V \to {\mathbb{R}}$ 与连续线性泛函 $\ell: V\to{\mathbb{R}}$ 分别为
>
> $$
> a(u, v) \coloneqq \int_\Omega \kappa \nabla u \cdot \nabla v\,\mathrm{d} x,
>   \qquad
>   \ell(v) \coloneqq \int_\Omega f v\,\mathrm{d} x.
> $$
>
>
> 1. 方程 (9.1) 的**变分弱形式**（weak form）为：求 $u\in V = H_0^1(\Omega)$ 使对一切 $v\in V$ 成立 $a(u,v) = \ell(v)$。此处 $u|_{\partial\Omega}=0$ 直接写入函数空间 $V$，称为**本质边界条件**（essential boundary condition）；而 Neumann 法向通量条件自动出现在分部积分边界项中，称为自然边界条件。
> 2. 将 $\Omega$ 剖分为协调三角形（或区间）网格 $\mathcal{T}_h$（最大单元直径记为 $h \coloneqq \max_{K\in\mathcal{T}_h} h_K$），构造连续分段线性**P1 有限元空间**
>
> $$
> V_h \coloneqq \bigl\{v_h \in C(\overline{\Omega}) : v_h|_K \in \mathbb{P}_1(K)\ (\forall K\in\mathcal{T}_h),\ v_h|_{\partial\Omega}=0\bigr\} \subset V.
> $$
>
>   在每个三角形 $K$ 上，三个局部节点基函数恰是该三角形的**重心坐标** $\lambda_1, \lambda_2, \lambda_3$（满足 $\lambda_i(p_j)=\delta_{ij}$ 且 $\sum_{i=1}^3 \lambda_i \equiv 1$），其梯度 $\nabla\lambda_i$ 在 $K$ 内为常向量。
> 3. 记 $V_h$ 的全局内部节点基为 $\{\varphi_1,\dots,\varphi_N\}$，写 $u_h = \sum_{j=1}^N U_j \varphi_j$，则 Galerkin 离散 $a(u_h, v_h)=\ell(v_h)$（$\forall v_h\in V_h$）等价于稀疏对称正定线性方程组 $K U = F$，其中
>
> $$
> K_{ij} \coloneqq a(\varphi_j, \varphi_i), \qquad
>     M_{ij} \coloneqq \int_\Omega \varphi_j \varphi_i\,\mathrm{d} x, \qquad
>     F_i \coloneqq \ell(\varphi_i)
> $$
>
>   分别称为全局**刚度矩阵**、**质量矩阵**（在含时演化与 $L^2$ 投影中扮演核心角色）与载荷向量。

由于双线性形式 $a$ 在实 Hilbert 空间 $V$ 上满足有界性 $|a(w,v)| \le M\|w\|_V\|v\|_V$ 与强制性 $a(v,v)\ge\alpha\|v\|_V^2$（$\alpha>0$，对 (9.1) 由 Poincaré 不等式直接成立），卷三第 16 章的 Lax–Milgram 定理保证连续解 $u\in V$ 与离散解 $u_h\in V_h$ 均存在唯一。有限元误差分析的第一块基石是下面的拟最优逼近引理。

> [!IMPORTANT] 引理 9.2（Galerkin 正交性与 Céa 引理）
> 设 $a: V\times V\to{\mathbb{R}}$ 满足连续性 $|a(w,v)|\le M\|w\|_V\|v\|_V$ 与强制性 $a(v,v)\ge\alpha\|v\|_V^2$（$\alpha>0$），$V_h \subseteq V$ 为任意闭（相容）子空间。记 $u\in V$ 与 $u_h\in V_h$ 分别为连续与离散弱解，则：
>
> 1. **Galerkin 正交性**：误差 $e_h \coloneqq u - u_h$ 满足
>
> $$
> a(u - u_h, v_h) = 0, \qquad \forall v_h \in V_h. \tag{9.2}
> $$
> 2. **Céa 引理**：离散解在 $V$-范数下达到直至常数因子 $M/\alpha$ 的拟最佳逼近：
>
> $$
> \|u - u_h\|_V \le \frac{M}{\alpha}\,\inf_{v_h \in V_h} \|u - v_h\|_V. \tag{9.3}
> $$

**证明.** (1) 因为 $V_h \subseteq V$，对任意 $v_h\in V_h$ 同时有 $a(u, v_h)=\ell(v_h)$ 与 $a(u_h, v_h)=\ell(v_h)$，两式相减立得 (9.2)。

(2) 任取 $v_h \in V_h$，则 $u_h - v_h \in V_h$。由强制性、Galerkin 正交性 (9.2) 与连续性依次推得

$$
\begin{aligned}
\alpha \|u - u_h\|_V^2
  &\le a(u - u_h, u - u_h) \\
  &= a(u - u_h, u - v_h) + a(u - u_h, v_h - u_h) \\
  &= a(u - u_h, u - v_h)
   \le M \|u - u_h\|_V \|u - v_h\|_V.
\end{aligned}
$$

若 $\|u-u_h\|_V = 0$ 则 (9.3) 平凡成立；否则两边消去 $\|u-u_h\|_V$ 并对一切 $v_h\in V_h$ 取下确界即证。 $\blacksquare$

> [!IMPORTANT] 推论 9.3（对称情形下的能量最优性与勾股定理）
> 若 $a$ 进一步对称，则能量范数 $\|v\|_a \coloneqq \sqrt{a(v,v)}$ 构成 $V$ 上等价内积范数。此时 $u_h$ 是 $u$ 在能量内积下到 $V_h$ 的**精确正交投影**，满足能量勾股公式与常数等于 $1$ 的最佳逼近：
>
> $$
> \|u - v_h\|_a^2 = \|u - u_h\|_a^2 + \|u_h - v_h\|_a^2 \quad (\forall v_h\in V_h),
>   \qquad
>   \|u - u_h\|_a = \inf_{v_h\in V_h} \|u - v_h\|_a.
> $$

**证明.** 记 $u - v_h = (u - u_h) + (u_h - v_h)$，展开能量平方 $\|u-v_h\|_a^2 = a(u-u_h,u-u_h) + 2a(u-u_h,u_h-v_h) + a(u_h-v_h,u_h-v_h)$。因为 $u_h - v_h \in V_h$，中间交叉项由 Galerkin 正交性 (9.2) 精确为零，立得勾股公式；舍去非负项 $\|u_h-v_h\|_a^2$ 并取下确界即知 $v_h=u_h$ 唯一极小化能量误差。 $\blacksquare$

Céa 引理将偏微分方程的求解误差转化为了纯函数逼近论中的*插值误差*问题。对 P1 有限元，结合插值估计与对偶论证，即可确立 $H^1$ 与 $L^2$ 两种范数下的最优收敛阶。

> [!IMPORTANT] 定理 9.4（P1 有限元 $H^1$ 先验误差与 Aubin–Nitsche 对偶 $L^2$ 估计）
> 设 $\Omega\subset{\mathbb{R}}^d$（$d\in\{1,2\}$）为凸多边形区域（或单位区间），网格族 $\{\mathcal{T}_h\}$ 形状正则（即最小内角一致有正下界），考虑 $-\Delta u = f$（$u|_{\partial\Omega}=0$）且真解 $u\in H^2(\Omega)\cap H_0^1(\Omega)$。则存在仅依赖区域与网格最小角的常数 $C_1, C_2 > 0$，使 P1 有限元解 $u_h\in V_h$ 满足：
>
> 1. **$H^1$ 能量误差为一阶**：$|u - u_h|_{H^1(\Omega)} \le C_1 h\,|u|_{H^2(\Omega)}$；
> 2. **$L^2$ 范数误差为二阶**：$\|u - u_h\|_{L^2(\Omega)} \le C_2 h^2\,|u|_{H^2(\Omega)}$。

**证明.** (1) 令 $I_h u \in V_h$ 为 $u$ 的全局节点线性插值（由 $d\le 2$ 下的 Sobolev 嵌入 $H^2(\Omega)\hookrightarrow C(\overline{\Omega})$ 良定）。先考察一维单区间 $K=[a,b]$（宽 $h_K=b-a$）：记 $\zeta \coloneqq u - I_h u$，因 $\zeta(a)=\zeta(b)=0$，由 Rolle 定理 $\zeta'$ 在 $K$ 内至少有一零点 $c$，且 $\zeta''=u''$。对任意 $x\in K$ 用 Cauchy–Schwarz 得

$$
|\zeta'(x)| = \Bigl|\int_c^x u''(t)\,\mathrm{d} t\Bigr| \le \sqrt{h_K}\,\|u''\|_{L^2(K)},
$$

平方积分得 $\|\zeta'\|_{L^2(K)} \le h_K \|u''\|_{L^2(K)}$（展开成正弦级数可得更锐利的 Wirtinger 常数 $h_K/\pi$）。在二维形状正则三角形 $K$ 上，经仿射变换 $x = F_K(\hat{x}) = B_K \hat{x} + b_K$ 映自参考三角形 $\widehat{K}$：由 Bramble–Hilbert 引理，$\|\widehat{\nabla}(\hat{u} - \widehat{I}\hat{u})\|_{L^2(\widehat{K})} \le \widehat{C} |\hat{u}|_{H^2(\widehat{K})}$；再利用几何缩放界 $\|B_K\|_2 \le c h_K$、$\|B_K^{-1}\|_2 \le c \rho_K^{-1}$（形状正则保证 $h_K/\rho_K \le \sigma_0$），变元替换得 $|u - I_h u|_{H^1(K)} \le C_1 h_K |u|_{H^2(K)}$。对所有单元平方求和并开方，再代入推论 9.3（此处 $\|v\|_a = |v|_{H^1(\Omega)}$）：

$$
|u - u_h|_{H^1(\Omega)} \le |u - I_h u|_{H^1(\Omega)} \le C_1 h\,|u|_{H^2(\Omega)}.
$$

(2) **Aubin–Nitsche 对偶技巧**：直接用 Poincaré 不等式只能从 (1) 得到粗糙的 $O(h)$ 界，为多赢一阶 $h$，以误差 $e_h \coloneqq u - u_h \in L^2(\Omega)$ 为右端载荷构造辅助**对偶椭圆问题**：求 $w \in H_0^1(\Omega)$ 满足

$$
-\Delta w = e_h \quad \text{于 }\Omega, \qquad w = 0 \quad \text{于 }\partial\Omega,
$$

其弱形式为 $a(v, w) = (e_h, v)_{L^2(\Omega)}$（$\forall v\in H_0^1(\Omega)$）。因为 $\Omega$ 是凸多边形，椭圆正则性理论保证 $w \in H^2(\Omega)\cap H_0^1(\Omega)$ 且存在仅依赖 $\Omega$ 的常数 $C_{\mathrm{reg}}$ 使

$$
|w|_{H^2(\Omega)} \le C_{\mathrm{reg}}\,\|e_h\|_{L^2(\Omega)}
  \quad\text{（例如在正方形 }(0,1)^2\text{ 上 } C_{\mathrm{reg}} = 1\text{）}. \tag{9.4}
$$

在对偶弱形式中取 $v = e_h$，再利用 Galerkin 正交性 $a(e_h, I_h w) = 0$ 与 Cauchy–Schwarz 不等式：

$$
\begin{aligned}
\|e_h\|_{L^2(\Omega)}^2
  &= a(e_h, w) = a(e_h, w - I_h w) \\
  &\le |e_h|_{H^1(\Omega)}\,|w - I_h w|_{H^1(\Omega)} \\
  &\le \bigl(C_1 h |u|_{H^2(\Omega)}\bigr)\bigl(C_1 h |w|_{H^2(\Omega)}\bigr)
   \le C_1^2 C_{\mathrm{reg}} h^2 |u|_{H^2(\Omega)}\,\|e_h\|_{L^2(\Omega)}.
\end{aligned}
$$

两边消去 $\|e_h\|_{L^2(\Omega)}$ 即得 $\|u - u_h\|_{L^2(\Omega)} \le C_2 h^2 |u|_{H^2(\Omega)}$（$C_2 \coloneqq C_1^2 C_{\mathrm{reg}}$）。 $\blacksquare$

然而当微分算子失去对称性且对流远强于扩散时，Céa 引理中的比率 $M/\alpha$ 显著增大，标准 Galerkin 有限元随之失效。

#### 例 9.5（反例：对流主导无稳定化标准 Galerkin 的 Péclet 振荡）

考虑一维常系数对流扩散方程 $-\varepsilon u'' + b u' = 0$（$\varepsilon, b > 0$，$x\in(0,1)$），边值 $u(0)=0, u(1)=1$。精确解 $u(x) = \frac{e^{bx/\varepsilon}-1}{e^{b/\varepsilon}-1}$ 严格单调递增，在右端 $x=1$ 附近形成厚度为 $O(\varepsilon/b)$ 的指数边界层。

在等距网格 $x_j = jh$（$h=1/N$）上采用标准 P1 Galerkin 有限元，内部节点方程恰好等价于中心差分：

$$
-\frac{\varepsilon}{h^2}(U_{j-1}-2U_j+U_{j+1}) + \frac{b}{2h}(U_{j+1}-U_{j-1}) = 0.
$$

定义**网格 Péclet 数** $\mathrm{Pe}_h \coloneqq \frac{bh}{2\varepsilon}$。上式改写为相邻增量比值递推

$$
(1 - \mathrm{Pe}_h)(U_{j+1} - U_j) = (1 + \mathrm{Pe}_h)(U_j - U_{j-1})
  \implies
  \frac{U_{j+1} - U_j}{U_j - U_{j-1}} = \frac{1 + \mathrm{Pe}_h}{1 - \mathrm{Pe}_h}.
$$

一旦粗网格满足 $\mathrm{Pe}_h > 1$（即 $h > 2\varepsilon/b$），公比 $\frac{1+\mathrm{Pe}_h}{1-\mathrm{Pe}_h} < 0$ 严格为负。离散解的相邻增量必然逐点正负交替变号，在整个区域内出现显著的非物理锯齿振荡。从 Céa 引理视角看，此时 $M/\alpha = O(b/\varepsilon) \gg 1$，放任离散解大幅偏离最佳逼近。工程上通过引入流线迎风稳定化（SUPG）或添加人工扩散 $\varepsilon_{\mathrm{art}} = O(bh)$ 即可压制振荡。

先验误差界依赖未知真解的 $|u|_{H^2(\Omega)}$，当区域存在凹角或源项存在局部奇性时，可能有 $u\notin H^2(\Omega)$ 且均匀加密极为浪费。为此需要仅利用已算出的 $u_h$ 评估局部误差，驱动**自适应网格加密**（AMR）。

> [!IMPORTANT] 命题 9.6（残差型后验误差估计子与自适应网格加密）
> 对 Poisson 问题 $-\Delta u = f$（$u|_{\partial\Omega}=0$）的有限元解 $u_h\in V_h$，记 $\mathcal{E}_h^{\mathrm{int}}$ 为所有内部边（面）的集合。定义每个单元 $K\in\mathcal{T}_h$ 上的局部**残差型误差指示子** $\eta_K$ 满足
>
> $$
> \eta_K^2 \coloneqq h_K^2 \|f + \Delta u_h\|_{L^2(K)}^2
>   + \frac{1}{2} \sum_{e \subset \partial K \cap \mathcal{E}_h^{\mathrm{int}}}
>     h_e \bigl\|[\partial_n u_h]_e\bigr\|_{L^2(e)}^2, \tag{9.5}
> $$
>
> 其中 $[\partial_n u_h]_e \coloneqq \nabla u_h|_{K_+}\cdot n_+ + \nabla u_h|_{K_-}\cdot n_-$ 为跨过内边 $e$ 的法向**通量跳跃**（注意对 P1 单元有 $\Delta u_h|_K \equiv 0$，故法向通量跳跃承载了主要误差信息）。则存在仅依赖网格形状正则性的常数 $C_{\mathrm{rel}} > 0$，满足全局可靠性上界
>
> $$
> |u - u_h|_{H^1(\Omega)} \le C_{\mathrm{rel}}\left(\sum_{K\in\mathcal{T}_h} \eta_K^2\right)^{1/2}.
> $$
>
> 据此按“求解（SOLVE）$\to$ 估计（ESTIMATE）$\to$ Dörfler 标记（MARK：选出贡献总误差平方至少 $\theta\in(0,1)$ 比例的最小单元子集）$\to$ 局部加密（REFINE）”闭环迭代，即可把自由度集中投放到奇异区域。在估计子满足局部稳定、加密缩减与离散可靠性等条件，加密具有适当复杂度且标记参数足够小时，可达到相应逼近类的最优代数阶。

**证明.** 令 $e \coloneqq u - u_h \in H_0^1(\Omega)$，并取 $e$ 在 $V_h$ 上的 Clément（或 Scott–Zhang）拟插值 $I_h e \in V_h$，它满足局部逼近界 $\|e - I_h e\|_{L^2(K)} \le C_I h_K |e|_{H^1(\omega_K)}$ 与迹估计 $\|e - I_h e\|_{L^2(e)} \le C_I h_e^{1/2} |e|_{H^1(\omega_e)}$（$\omega_K, \omega_e$ 为相邻单元片，重叠度由形状正则性一致有界）。由 Galerkin 正交性与逐单元分部积分：

$$
\begin{aligned}
|e|_{H^1(\Omega)}^2
  &= a(e, e - I_h e)
   = \int_\Omega f(e - I_h e)\,\mathrm{d} x - \sum_{K\in\mathcal{T}_h} \int_K \nabla u_h \cdot \nabla(e - I_h e)\,\mathrm{d} x \\
  &= \sum_{K\in\mathcal{T}_h} \int_K (f + \Delta u_h)(e - I_h e)\,\mathrm{d} x
     - \sum_{e\in\mathcal{E}_h^{\mathrm{int}}} \int_e [\partial_n u_h]_e (e - I_h e)\,\mathrm{d} s.
\end{aligned}
$$

对每一项应用 Cauchy–Schwarz 不等式并代入拟插值界（将每条内边的贡献平分给相邻两个单元），再对所有单元应用离散 Cauchy–Schwarz 并利用片重叠度有界性：

$$
|e|_{H^1(\Omega)}^2
  \le C_0 \left(\sum_{K\in\mathcal{T}_h} \eta_K^2\right)^{1/2} |e|_{H^1(\Omega)},
$$

两边约去 $|e|_{H^1(\Omega)}$ 即证可靠性上界。 $\blacksquare$

若放宽单元间的连续性要求、允许基函数跨单元界面间断，便得到融合有限体积通量与高阶有限元逼近的**间断 Galerkin 方法**（DG）；而若改用全局正交多项式或三角基，则进入高精度**谱方法**。

> [!NOTE] 定义 9.7（对称内罚间断 Galerkin（SIPG）弱形式）
> 在剖分 $\mathcal{T}_h$ 上定义完全间断的局部 $p$ 次多项式空间 $V_h^{\mathrm{DG}} \coloneqq \{v_h \in L^2(\Omega) : v_h|_K \in \mathbb{P}_p(K)\}$。对共享边 $e = \partial K_+\cap\partial K_-$，定义算术均值 $\{w\} \coloneqq \frac{1}{2}(w_+ + w_-)$ 与法向跳跃 $[\![ w]\!] \coloneqq w_+ n_+ + w_- n_-$（在边界边上取 $\{w\}=w, [\![ w]\!]=wn$）。求解 $-\Delta u = f$ 的**对称内罚 Galerkin（SIPG）**双线性形式为
>
> $$
> \begin{aligned}
> a_h^{\mathrm{DG}}(u_h, v_h)
>   &\coloneqq \sum_{K\in\mathcal{T}_h} \int_K \nabla u_h \cdot \nabla v_h\,\mathrm{d} x
>      - \sum_{e\in\mathcal{E}_h} \int_e \bigl(\{\nabla u_h\}\cdot[\![ v_h]\!] + \{\nabla v_h\}\cdot[\![ u_h]\!]\bigr)\,\mathrm{d} s \\
>   &\quad + \sum_{e\in\mathcal{E}_h} \frac{\sigma_p}{h_e} \int_e [\![ u_h]\!]\cdot[\![ v_h]\!]\,\mathrm{d} s.
> \end{aligned}
> $$
>
> 中间两项通过对称配对法向导数均值与函数跳跃保持变分相容性与伴随对称性；末项罚参数 $\sigma_p = O(p^2)$ 充分大时保证离散强制性。DG 天然具备单元局部质量守恒、易于悬挂节点 $hp$-自适应与极高并行度，且在双曲项上可直接嵌入第 8 章的迎风/Godunov 数值通量。

> [!IMPORTANT] 命题 9.8（全局谱方法的超代数与指数收敛性）
> 在周期区间 $[0,2\pi)$ 上采用 $N$-项 Fourier 截断投影 $P_N u(x) = \sum_{|k|\le N} \hat{u}_k e^{\mathrm{i}kx}$ 求解光滑常系数微分方程（对非周期有限区间 $[-1,1]$，则采用第 5 章的 Chebyshev 多项式展开并在 Gauss–Lobatto 节点配点，以消除等距 Runge 现象）：
>
> 1. 若 $u \in H^s_{\mathrm{per}}(0,2\pi)$（$s \ge 1$），则截断误差满足**谱精度** $\|u - P_N u\|_{L^2} \le N^{-s} \|u^{(s)}\|_{L^2}$，即对 $C^\infty$ 周期函数收敛快于 $N$ 的任意负幂；
> 2. 若 $u$ 可解析延拓至带状区域 $|\operatorname{Im} z| < \rho$ 且在边界一致有界 $|u(z)|\le M$，则误差呈指数衰减：$\|u - P_N u\|_{L^2} = O(e^{-\rho N})$。

**证明.** (1) 对 $k\neq 0$，反复分部积分 $s$ 次（周期边界项全部抵消）得 $\widehat{u^{(s)}}_k = (\mathrm{i}k)^s \hat{u}_k$。由 Parseval 恒等式：

$$
\|u - P_N u\|_{L^2}^2
  = 2\pi \sum_{|k|>N} |\hat{u}_k|^2
  = 2\pi \sum_{|k|>N} |k|^{-2s} |\widehat{u^{(s)}}_k|^2
  \le N^{-2s} \|u^{(s)}\|_{L^2}^2.
$$

(2) 由 Cauchy 积分定理将积分围道平移至 $\operatorname{Im} z = -\operatorname{sgn}(k)(\rho-\delta)$，立得 $|\hat{u}_k| \le M e^{-(\rho-\delta)|k|}$，代入 Parseval 级数求几何级数和即得指数收敛。然而当解含间断或拐角奇性时，全局系数仅按低幂衰减并出现 Gibbs 振荡，此时应回归局部有限元或 DG。 $\blacksquare$

### 9.1.1 混合有限元、LBB 稳定性与有限元外微积分（FEEC）

当偏微分方程包含不可压缩约束（如 Stokes 与 Navier–Stokes 流体方程中的 $\operatorname{div} u = 0$）或将通量变量独立引入弱形式（如多孔介质 Darcy 流中的 $\sigma = -\kappa\nabla u$）时，变分问题不再是正定极小化，而是定义在乘积空间 $V\times Q$ 上的不定**鞍点混合变分问题**（saddle-point mixed variational problem）：求 $(u, p)\in V\times Q$ 满足

$$
\begin{cases}
    a(u, v) + b(v, p) = \langle f, v\rangle, & \forall v\in V, \\
    b(u, q) = \langle g, q\rangle, & \forall q\in Q,
  \end{cases} \tag{9.6}
$$

其中 $a: V\times V\to{\mathbb{R}}$ 与 $b: V\times Q\to{\mathbb{R}}$ 均为有界双线性形式（连续性常数分别记作 $M_a, M_b$）。典型算例包括：

- **不可压缩 Stokes 方程**：$-\nu\Delta u + \nabla p = f,\ \operatorname{div} u = 0$，取速度空间 $V=[H_0^1(\Omega)]^d$、零均值压强空间 $Q=L_0^2(\Omega)$，$a(u,v)=\nu\int_\Omega \nabla u:\nabla v\,\mathrm{d} x$，$b(v,q)=-\int_\Omega q\,\operatorname{div} v\,\mathrm{d} x$；
- **混合 Poisson（Darcy 流）方程**：$\kappa^{-1}\sigma + \nabla u = 0,\ \operatorname{div}\sigma = f$，取 $V = H(\operatorname{div};\Omega)$、$Q = L^2(\Omega)$，$a(\sigma,\tau)=\int_\Omega \kappa^{-1}\sigma\cdot\tau\,\mathrm{d} x$，$b(\tau,q)=-\int_\Omega q\,\operatorname{div}\tau\,\mathrm{d} x$。

对鞍点问题，仅仅选取协调子空间 $V_h\subset V,\ Q_h\subset Q$ 并不能自动保证离散稳定；速度与压强离散空间必须匹配满足著名的 LBB（Ladyzhenskaya–Babuška–Brezzi）相容性条件。

> [!IMPORTANT] 定理 9.9（Brezzi 混合有限元稳定定理与 LBB（Inf-Sup）条件）
> 设 $V_h\subset V,\ Q_h\subset Q$ 为有限维子空间，定义离散零散度核空间 $K_h \coloneqq \{v_h\in V_h : b(v_h, q_h) = 0,\ \forall q_h\in Q_h\}$。假定对一切网格尺寸 $h$，存在与 $h$ 无关的常数 $\alpha_0, \beta_0 > 0$ 使下列两条 **Brezzi 稳定条件**成立：
>
> 1. **核上强制性**：$a(v_h, v_h) \ge \alpha_0 \|v_h\|_V^2$（$\forall v_h\in K_h$）；
> 2. **离散 LBB（Inf-Sup）条件**（Ladyzhenskaya–Babuška–Brezzi condition）：
>
> $$
> \inf_{0\neq q_h\in Q_h} \sup_{0\neq v_h\in V_h}
>     \frac{b(v_h, q_h)}{\|v_h\|_V\,\|q_h\|_Q} \ge \beta_0 > 0. \tag{9.7}
> $$
>
> 则离散混合问题 (9.6) 存在唯一解 $(u_h, p_h)\in V_h\times Q_h$，且存在仅依赖 $M_a, M_b, \alpha_0, \beta_0$ 的常数 $C$ 使准最优误差界成立：
>
> $$
> \|u - u_h\|_V + \|p - p_h\|_Q
>   \le C\left(\inf_{v_h\in V_h}\|u - v_h\|_V + \inf_{q_h\in Q_h}\|p - q_h\|_Q\right). \tag{9.8}
> $$

**证明.** 先证离散解的唯一性与稳定性：设 $f=0, g=0$。由第二式知 $u_h\in K_h$；在第一式取 $v_h = u_h$ 得 $a(u_h, u_h) = -b(u_h, p_h) = 0$，由核上强制性立即推出 $u_h = 0$。代回第一式得 $b(v_h, p_h) = 0$（$\forall v_h\in V_h$），再由 LBB 条件 (9.7) 立知 $\beta_0 \|p_h\|_Q \le \sup_{v_h\neq 0}\frac{b(v_h,p_h)}{\|v_h\|_V} = 0$，故 $p_h = 0$。有限维方阵零空间平凡故解存在唯一。

再证误差估计 (9.8)（以 $g=0$ 为例；一般 $g\neq 0$ 时 $u_h-\tilde{v}_h$ 仍落于 $K_h$ 中，证明完全相同）。记 $e_u = u - u_h,\ e_p = p - p_h$，由原方程与离散方程相减得 Galerkin 正交关系：

$$
a(e_u, v_h) + b(v_h, e_p) = 0 \quad (\forall v_h\in V_h),
  \qquad b(e_u, q_h) = 0 \quad (\forall q_h\in Q_h).
$$

对任意 $q_h\in Q_h$，结合 LBB 条件 (9.7) 与第一式得

$$
\begin{aligned}
\beta_0 \|p_h - q_h\|_Q
  &\le \sup_{0\neq v_h\in V_h} \frac{b(v_h, p_h - q_h)}{\|v_h\|_V}
   = \sup_{0\neq v_h\in V_h} \frac{b(v_h, p - q_h) + a(e_u, v_h)}{\|v_h\|_V} \\
  &\le M_b \|p - q_h\|_Q + M_a \|e_u\|_V.
\end{aligned}
$$

由三角不等式得 $\|e_p\|_Q \le (1 + M_b/\beta_0)\|p - q_h\|_Q + (M_a/\beta_0)\|e_u\|_V$。另一方面，任取 $v_h\in V_h$，由 LBB 条件存在离散提升 $w_h\in V_h$ 满足 $b(w_h, q_h) = b(u - v_h, q_h)$（$\forall q_h\in Q_h$）且 $\|w_h\|_V \le \frac{M_b}{\beta_0}\|u - v_h\|_V$，于是 $\tilde{v}_h \coloneqq v_h + w_h \in K_h$ 满足 $\|u - \tilde{v}_h\|_V \le (1 + M_b/\beta_0)\|u - v_h\|_V$。在核上取测试函数 $u_h - \tilde{v}_h\in K_h$，利用 $b(u_h-\tilde{v}_h, p_h-q_h)=0$ 及核强制性得

$$
\alpha_0 \|u_h - \tilde{v}_h\|_V^2
  \le a(u_h - \tilde{v}_h, u_h - \tilde{v}_h)
  = a(u - \tilde{v}_h, u_h - \tilde{v}_h) + b(u_h - \tilde{v}_h, p - q_h),
$$

消去 $\|u_h-\tilde{v}_h\|_V$ 并结合三角不等式立得 $\|e_u\|_V \le C_1(\|u - v_h\|_V + \|p - q_h\|_Q)$，代回压强界并取下确界即证 (9.8)。 $\blacksquare$

LBB 条件直接解释了有限元单元配对的成败与**体积锁死**（volumetric locking）现象：

- 在 Stokes 方程中，若取同阶连续 $\mathbb{P}_1$–$\mathbb{P}_1$ 配对，通常缺乏一致的 LBB 下界，某些网格上甚至存在非零棋盘格寄生压强模态满足 $b(v_h, q_h)=0$（$\beta_0=0$ 破坏 LBB）；若取 $\mathbb{P}_1$–$\mathbb{P}_0$（连续线性速度配分片常数压强），离散无散约束过多以致在典型网格上迫使 $K_h = \{0\}$，出现**体积锁死**（解退化为零）。经典 **Taylor–Hood 元（$\mathbb{P}_2$–$\mathbb{P}_1$）**将速度多项式提高一阶，在适当的网格族上满足一致 LBB 条件，对充分光滑的解可达速度能量范数与压强 $L^2$ 范数的最优 $O(h^2)$ 收敛；
- 在混合 Poisson / Darcy 方程中，**Raviart–Thomas 元（$\mathrm{RT}_k$）**在每个单纯形 $K$ 上取 $\mathrm{RT}_k(K) \coloneqq [\mathbb{P}_k(K)]^d + x\,\mathbb{P}_k(K)$ 且仅强制跨单元面的法向分量 $\sigma\cdot n$ 连续，与间断压强 $\mathbb{P}_k^{\mathrm{disc}}$ 配对严格满足 LBB 条件，并在每个单元上精确保持局部质量守恒 $\int_K \operatorname{div}\sigma_h\,\mathrm{d} x = \int_K f\,\mathrm{d} x$。

从更深层的几何拓扑视角看，Lagrange 节点元、Nédélec 边元、Raviart–Thomas 面元与分片常数元并非孤立发明，而是构成与卷五第 3 章 de Rham 上同调及卷五第 20 章离散外微积分（DEC）遥相呼应的完整代数链复形——这就是现代**有限元外微积分**（Finite Element Exterior Calculus，FEEC）。

> [!IMPORTANT] 命题 9.10（有限元外微积分（FEEC）与交换离散 de Rham 子复形）
> 在三维有界 Lipschitz 区域 $\Omega\subset{\mathbb{R}}^3$ 上，微分算子 $\nabla,\ \operatorname{curl},\ \operatorname{div}$ 构成连续 $L^2$ **de Rham 复形**（首行），对应 $0,1,2,3$-次微分形式空间；FEEC 构造协调有限元子空间族 $V_h^0\subset H^1(\Omega)$、$V_h^1\subset H(\operatorname{curl};\Omega)$、$V_h^2\subset H(\operatorname{div};\Omega)$、$V_h^3\subset L^2(\Omega)$ 及有界交换投影算子 $\pi_h^k$，形成如下严格交换的子复形图：
>
> ![矢量示意图](./figures/tikz-b1224ed99f.svg)
>
> 在四面体剖分上的最低阶典范实现为：$V_h^0 = \mathbb{P}_1$（Lagrange 节点元，$0$-形式）、$V_h^1 = \mathrm{ND}_0$（**Nédélec 切向连续边元**，$1$-形式）、$V_h^2 = \mathrm{RT}_0$（**Raviart–Thomas 法向连续面元**，$2$-形式）与 $V_h^3 = \mathbb{P}_0^{\mathrm{disc}}$（单元常数体积密度，$3$-形式）。该交换子复形结构带来两项核心性质：(1) 记连续复形为 $(V^\bullet,\mathrm{d})$、离散子复形为 $(V_h^\bullet,\mathrm{d})$，则离散复形满足 $\operatorname{im}(\nabla|_{V_h^0})\subseteq\ker(\operatorname{curl}|_{V_h^1})$ 等正合包含关系，且投影恒等式 $\pi_h^\bullet\circ\iota^\bullet = \mathrm{id}_{V_h^\bullet}$ 蕴含诱导上同调映射 $\iota_*:H^k(V_h^\bullet)\to H^k(V^\bullet)$ 单射、$(\pi_h)_*$ 满射，从而 $\dim H^k(V_h^\bullet)\le b_k$ 绝不滋生伪上同调模态；若 $\pi_h^k$ 进一步对一切非零连续调和形式 $q\in\mathfrak{H}^k \coloneqq \ker(\mathrm{d}^k)\cap\operatorname{im}(\mathrm{d}^{k-1})^\perp$ 满足逼近条件 $\|(I-\pi_h^k)q\|_{L^2} < \|q\|_{L^2}$，则 $(\pi_h)_*:H^k(V^\bullet)\to H^k(V_h^\bullet)$ 为同构，离散上同调精确复现区域的全部拓扑 Betti 数 $b_k$（卷五第 20 章 DEC 的高阶有限元对应）。上述最低阶 Whitney 复形由单纯形上链同构直接得到这一结论；(2) 离散散度满足一致 LBB 条件，单连通域上的离散旋度核恰为离散梯度像。

**证明.** (1) 记连续复形嵌入映射为 $\iota^k: V_h^k\hookrightarrow V^k$。因 $\pi_h^k$ 为投射到 $V_h^k$ 的交换投影，有 $\pi_h^k\circ\iota^k = \mathrm{id}_{V_h^k}$ 与 $\mathrm{d}^k\pi_h^k = \pi_h^{k+1}\mathrm{d}^k$，故 $\pi_h^\bullet$ 与 $\iota^\bullet$ 均为链映射，诱导上同调映射满足 $(\pi_h)_*\circ\iota_* = \mathrm{id}_{H^k(V_h^\bullet)}$。由此立知 $\iota_*: H^k(V_h^\bullet)\to H^k(V^\bullet)$ 单射且 $(\pi_h)_*$ 满射，故 $\dim H^k(V_h^\bullet)\le \dim H^k(V^\bullet) = b_k$。若进一步对所有非零调和形式 $q\in\mathfrak{H}^k$ 满足 $\|(I-\pi_h^k)q\|_{L^2} < \|q\|_{L^2}$，设上同调类 $[q]\in\ker(\pi_h)_*$，即存在 $v_h\in V_h^{k-1}\subset V^{k-1}$ 使 $\pi_h^k q = \mathrm{d}^{k-1} v_h$。由于 $q\in\operatorname{im}(\mathrm{d}^{k-1})^\perp$，必有 $\pi_h^k q\perp q$，按 $L^2$ 勾股定理得 $\|q - \pi_h^k q\|_{L^2}^2 = \|q\|_{L^2}^2 + \|\pi_h^k q\|_{L^2}^2 \ge \|q\|_{L^2}^2$，迫使 $q=0$。于是 $(\pi_h)_*$ 既满射又单射，构成上同调同构 $H^k(V_h^\bullet)\cong H^k(V^\bullet)$，从而精确复现全部 Betti 数 $b_k$。对最低阶 Whitney 有限元复形，Whitney 形式映射直接给出与剖分 $\mathcal{T}_h$ 上单纯形上链复形的链同构，因而在任意剖分尺度下均复现 $b_k$。

(2) 在单连通区域上（此时 $b_1=0$），由于 $\pi_h^k$ 为满射且一致有界（$\|\pi_h^k\|\le C$）并与外微分交换（如 $\operatorname{div}(\pi_h^2 \sigma) = \pi_h^3(\operatorname{div}\sigma)$），对任意非零 $q_h\in V_h^3$，由连续满射性存在 $\sigma\in H(\operatorname{div};\Omega)$ 使 $\operatorname{div}\sigma = q_h$ 且 $\|\sigma\|_{H(\operatorname{div})}\le C_0 \|q_h\|_{L^2}$。令 $\sigma_h \coloneqq \pi_h^2 \sigma \in V_h^2$，则交换性立得 $\operatorname{div}\sigma_h = \pi_h^3(\operatorname{div}\sigma) = \pi_h^3 q_h = q_h$ 且 $\|\sigma_h\|_{H(\operatorname{div})} \le C C_0 \|q_h\|_{L^2}$。此即 Fortin 算子构造：

$$
\sup_{0\neq \tau_h\in V_h^2} \frac{(\operatorname{div}\tau_h, q_h)_{L^2}}{\|\tau_h\|_{H(\operatorname{div})}}
  \ge \frac{(\operatorname{div}\sigma_h, q_h)_{L^2}}{\|\sigma_h\|_{H(\operatorname{div})}}
  = \frac{\|q_h\|_{L^2}^2}{\|\sigma_h\|_{H(\operatorname{div})}}
  \ge \frac{1}{C C_0}\|q_h\|_{L^2},
$$

直接证得与 $h$ 无关的一致 LBB 稳定性；同时由 (1) 知 $\dim H^1(V_h^\bullet) \le b_1 = 0$，即离散旋度零空间精确等于梯度像空间 $\ker(\operatorname{curl}|_{V_h^1}) = \operatorname{im}(\nabla|_{V_h^0})$。要保证 Maxwell 非零特征值的谱逼近无伪模态，还需相应的逼近性和离散紧性。 $\blacksquare$

### 9.1.2 模型降阶（MOR）、数值均匀化与界面偏微分方程方法

在工程实时仿真、多查询设计优化与多尺度复合材料计算中，即使单次精细网格有限元求解已达最优复杂度，面对数千次参数查询或微观尺度 $\varepsilon\ll h$ 仍代价高昂。以下三类现代 PDE 数值方法分别从低维解流形降阶、多尺度粗化与隐式界面追踪破除计算瓶颈。

> [!IMPORTANT] 命题 9.11（模型降阶（MOR）：本征正交分解（POD）、约化基法（RBM）与 $n$-宽度）
> 考虑参数化强制椭圆变分问题：对参数 $\mu\in\mathcal{P}$，求 $u_h(\mu)\in V_h$（高保真自由度 $N_h\gg 1$）满足 $a(u_h(\mu), v_h; \mu) = \ell(v_h; \mu)$（$\forall v_h\in V_h$），解流形记作 $\mathcal{M}_h \coloneqq \{u_h(\mu) : \mu\in\mathcal{P}\}$。构造 $r$ 维约化子空间 $V_r = \operatorname{span}\{\psi_1,\dots,\psi_r\} \subset V_h$（$r\ll N_h$），在 $V_r$ 上执行 Galerkin 投影求 $u_r(\mu)\in V_r$（当 $a,\ell$ 具仿射参数分解 $a(\cdot,\cdot;\mu) = \sum_{q=1}^{Q_a}\Theta_q(\mu)a_q(\cdot,\cdot)$ 时，离线预装配 $r\times r$ 小矩阵，在线单次查询仅耗 $O(r^3)$ 运算，与 $N_h$ 完全无关）。
>
> 1. **本征正交分解（POD）**：在采样参数 $\mu_1,\dots,\mu_M$ 下计算快照矩阵 $S = [U(\mu_1),\dots,U(\mu_M)]\in{\mathbb{R}}^{N_h\times M}$。在由对称正定权阵 $W = L^T L$ 诱导的能量内积下，对加权快照矩阵 $L S$ 作 SVD 得 $L S = \widetilde{U}\Sigma V^T$，取前 $r$ 列还原基底 $\Psi_r \coloneqq L^{-1}\widetilde{U}_{:,1:r}$。由第 2 章 Eckart–Young–Mirsky 定理，$V_r = \operatorname{range}(\Psi_r)$ 是极小化快照总投影误差的最优 $r$ 维子空间（当奇异值满足严格间隙 $\sigma_r(L S) > \sigma_{r+1}(L S)$ 时该子空间唯一），精确误差为
>
> $$
> \min_{\dim V_r = r} \sum_{j=1}^{M} \bigl\|U(\mu_j) - \Pi_{V_r}^W U(\mu_j)\bigr\|_W^2
>     = \sum_{i > r} \sigma_i(L S)^2.
> $$
> 2. **约化基法（RBM）与贪心后验认证**：利用离散残差对偶范数 $\|r_r(\cdot;\mu)\|_{V_h'}$ 与强制常数下界 $\alpha_{\mathrm{LB}}(\mu)\le\alpha(\mu)$，由 Lax–Milgram 稳定性立得严格且在上述固定项数仿射分解并预计算残差内积后可在线 $O(r^2)$ 快速求值的后验误差认证界
>
> $$
> \|u_h(\mu) - u_r(\mu)\|_V
>     \le \Delta_r(\mu) \coloneqq \frac{\|r_r(\cdot;\mu)\|_{V_h'}}{\alpha_{\mathrm{LB}}(\mu)}. \tag{9.9}
> $$
>
>   **贪心约化基算法**每步无需算全量高保真快照，仅在候选训练集上挑选 $\mu_{r+1} = \operatorname*{arg\,max}_\mu \Delta_r(\mu)$ 求解一次高保真解并正交并入 $V_r$。
> 3. **与 Kolmogorov $n$-宽度的关联**：记 $M(\mu)$ 为双线性形式 $a(\cdot,\cdot;\mu)$ 的连续性常数，并记全局最坏约化误差为 $\sigma_r \coloneqq \sup_{\mu\in\mathcal{P}}\|u_h(\mu)-u_r(\mu)\|_V$，第 5 章定理 5.23 定义的 Kolmogorov $n$-宽度为 $d_r \coloneqq d_r(\mathcal{M}_h; V)$，且 $d_0 \coloneqq \sup_{u\in\mathcal{M}_h}\|u\|_V$。设解流形紧，$C_G \coloneqq \sup_\mu M(\mu)/\alpha_{\mathrm{LB}}(\mu)$。若估计子有效率一致有下界 $\inf_{\mu\in\mathcal{P}}\frac{\alpha_{\mathrm{LB}}(\mu)}{M(\mu)} > 0$ 且候选训练集足够密致，使每步贪心选出的参数 $\mu_{r+1}$ 满足弱贪心条件 $\|u_h(\mu_{r+1})-u_r(\mu_{r+1})\|_V \ge \gamma\,\sigma_r$（常数 $\gamma\in(0,1]$），则由 Hilbert 空间弱贪心逼近理论成立比较界 $\sigma_{2r} \le \sqrt{2}\,C_G^2\gamma^{-1}\sqrt{d_0\,d_r}$。特别地，若 $d_r = O(r^{-\alpha})$ 呈代数衰减，则 $\sigma_r = O(r^{-\alpha})$ 保持相同代数阶；若 $d_r \le C_0 e^{-c r^\alpha}$ 呈指数或次指数衰减，则 $\sigma_r \le C_1 e^{-c' r^\alpha}$ 仍保持同类指数衰减，但指数常数满足 $0 < c' < c$，一般并不与 $d_r$ 构成逐阶常数倍的同阶关系。例如，连续平移的阶跃族 $\{\mathbf{1}_{[0,s]}:s\in[0,1]\}$ 在 $L^2(0,1)$ 中有 $d_r\gtrsim r^{-1/2}$，线性降阶难以高效逼近。

**证明.** 对 (1)，记 $Y \coloneqq L S$ 与正交投影 $\widetilde{P}_r \coloneqq \widetilde{U}_{:,1:r}\widetilde{U}_{:,1:r}^T$，则对任意 $W$-正交基 $\Phi\in{\mathbb{R}}^{N_h\times r}$（$\Phi^T W\Phi=I_r$），令 $Q = L\Phi$（$Q^T Q = I_r$），有 $\sum_j \|U(\mu_j)-\Phi\Phi^T W U(\mu_j)\|_W^2 = \|(I - Q Q^T)Y\|_F^2 \ge \sum_{i>r}\sigma_i(Y)^2$，当 $Q Q^T = \widetilde{P}_r$（即 $\operatorname{range}(Q) = \operatorname{range}(\widetilde{U}_{:,1:r})$）时取等（在 $\sigma_r(Y) > \sigma_{r+1}(Y)$ 时这也是取等的充要条件）。对 (2)，定义残差泛函 $\langle r_r(\cdot;\mu), v_h\rangle \coloneqq \ell(v_h;\mu) - a(u_r(\mu), v_h;\mu) = a(u_h(\mu)-u_r(\mu), v_h;\mu)$。取 $v_h = u_h(\mu)-u_r(\mu)$ 并利用强制性得 $\alpha_{\mathrm{LB}}(\mu)\|u_h(\mu)-u_r(\mu)\|_V^2 \le \|r_r(\cdot;\mu)\|_{V_h'}\|u_h(\mu)-u_r(\mu)\|_V$，消去范数即证 (9.9)。对 (3)，由连续性同时有 $\|r_r(\cdot;\mu)\|_{V_h'} \le M(\mu)\|u_h(\mu)-u_r(\mu)\|_V$，结合 (9.9) 得双边等价界 $\|u_h(\mu)-u_r(\mu)\|_V \le \Delta_r(\mu) \le \frac{M(\mu)}{\alpha_{\mathrm{LB}}(\mu)}\|u_h(\mu)-u_r(\mu)\|_V$。再配合训练集对参数域的致密覆盖，即 $\max_{\mu\in\mathcal{P}_{\mathrm{train}}}\Delta_r(\mu) \ge \theta\sup_{\mu\in\mathcal{P}}\Delta_r(\mu)$（$\theta\in(0,1]$），贪心所选参数 $\mu_{r+1}$ 满足弱贪心条件，取 $\gamma \coloneqq \theta\inf_{\mu\in\mathcal{P}}\frac{\alpha_{\mathrm{LB}}(\mu)}{M(\mu)} > 0$。令 $\delta_r=\sup_\mu\operatorname{dist}_V(u_h(\mu),V_r)$。由 Céa 引理，$\delta_r\le\sigma_r\le C_G\delta_r$，所选快照到 $V_r$ 的距离至少为 $\gamma\delta_r/C_G$。对这一距离应用 DeVore–Petrova–Wojtaszczyk 弱贪心定理，得 $\delta_{2r}\le\sqrt{2}(C_G/\gamma)\sqrt{d_0d_r}$ 及相应的代数、指数衰减率，再用 $\sigma_r\le C_G\delta_r$ 即得结论。 $\blacksquare$

> [!NOTE] 定义 9.12（数值均匀化与多尺度有限元（MsFEM））
> 考虑含快速微观振荡系数的椭圆方程 $-\operatorname{div}\bigl(A^\varepsilon(x)\nabla u^\varepsilon\bigr) = f$（$u^\varepsilon|_{\partial\Omega}=0$），其中振荡尺度 $\varepsilon \ll h$，直接分辨微观结构需 $O(\varepsilon^{-d})$ 自由度。
>
> 1. **周期均匀化**：若 $A^\varepsilon(x) = A(x/\varepsilon)$ 为周期 $Y=[0,1]^d$ 的一致椭圆对称张量，则当 $\varepsilon\to 0$ 时，$u^\varepsilon$ 在 $H_0^1(\Omega)$ 中弱收敛于宏观均匀化方程 $-\operatorname{div}\bigl(A^{\mathrm{hom}}\nabla u_0\bigr) = f$ 的解。常系数**有效张量**（homogenized tensor）由微观单胞问题决定：对每个坐标方向 $e_i$ 求解零均值周期**单胞修正子**（cell corrector）$\chi_i\in H^1_{\mathrm{per}}(Y)$ 满足 $-\operatorname{div}_y\bigl(A(y)(e_i + \nabla_y\chi_i)\bigr) = 0$，则
>
> $$
> A^{\mathrm{hom}}_{ij}
>     = \frac{1}{|Y|}\int_Y \bigl(e_i + \nabla_y\chi_i(y)\bigr)^T A(y)\bigl(e_j + \nabla_y\chi_j(y)\bigr)\,\mathrm{d} y.
> $$
>
>   注意 $A^{\mathrm{hom}}$ 在对称矩阵的 Loewner 序下恒满足调和平均下界与算术平均上界，即 $\bigl(\frac{1}{|Y|}\int_Y A(y)^{-1}\,\mathrm{d} y\bigr)^{-1} \preceq A^{\mathrm{hom}} \preceq \frac{1}{|Y|}\int_Y A(y)\,\mathrm{d} y$，但一般并不等于简单空间算术平均 $\frac{1}{|Y|}\int_Y A(y)\,\mathrm{d} y$；仅在单胞修正子全为零、即各列满足无散条件 $\operatorname{div}_y(A e_i) = 0$ 等特殊情形下，有效张量才恰好退化为算术平均。
> 2. **多尺度有限元（MsFEM）与局部正交分解（LOD）**：对无周期性或无尺度分离的非均匀多尺度介质，在粗网格（步长 $H\gg\varepsilon$）的每个粗单元 $K$ 上，MsFEM 将标准线性基 $\varphi_i$ 替换为满足局部微观方程 $-\operatorname{div}(A^\varepsilon\nabla\psi_i) = 0$（在周期情形可用过采样减小 $O(\varepsilon/H)$ 边界共振误差）的振荡多尺度基函数；进一步，**局部正交分解（LOD）**将细尺度修正局域化至粗节点周围 $O(H\log(1/H))$ 邻域片内，在系数一致有界且一致椭圆、局部问题充分分辨微观尺度时，无需周期假设即可相对细网格解达到与 $\varepsilon$ 无关的粗网格 $O(H)$ 收敛阶。

> **注 9.13（移动界面偏微分方程方法：水平集法与相场法）**：
在多相流、晶体生长与拓扑优化中，自由移动界面 $\Gamma(t)$ 常发生合并、断裂等拓扑变化，采用固定欧拉网格的隐式界面追踪方法避免了复杂的网格重构：(1) **水平集法**（level set method）将界面隐式表示为符号距离函数 $\phi(x,t)$ 的零等值面 $\Gamma(t)=\{x:\phi(x,t)=0\}$（$|\nabla\phi|=1$），在速度场 $v$ 驱动下求解 Hamilton–Jacobi 对流方程 $\phi_t + v\cdot\nabla\phi = 0$（曲率驱动时法向速度正比于平均曲率 $\kappa = \operatorname{div}(\nabla\phi/|\nabla\phi|)$），数值上以第 8 章高阶 WENO 迎风格式离散并定期重初始化 $\phi_\tau + \operatorname{sign}(\phi_0)(|\nabla\phi|-1)=0$ 保持距离性质；(2) **相场法**（phase-field method）引入弥散厚度为 $\varepsilon>0$ 的序参量 $u\in[-1,1]$ 与 Ginzburg–Landau 自由能 $E_\varepsilon(u) = \int_\Omega \bigl(\frac{\varepsilon}{2}|\nabla u|^2 + \frac{1}{\varepsilon}W(u)\bigr)\,\mathrm{d} x$（双阱势 $W(u)=\frac{1}{4}(u^2-1)^2$）：其 $L^2$ 梯度流导出非守恒的 **Allen–Cahn 方程** $u_t = \varepsilon\Delta u - \frac{1}{\varepsilon}W'(u)$（令 $s=\varepsilon t$，则 $u_s=\Delta u-\varepsilon^{-2}W'(u)$，在这一时间尺度下，光滑界面的尖锐极限为平均曲率运动），而 $H^{-1}$ 梯度流在周期或无通量边界条件下导出严格质量守恒的四阶 **Cahn–Hilliard 方程** $u_t = \Delta\bigl(-\varepsilon\Delta u + \frac{1}{\varepsilon}W'(u)\bigr)$（刻画相分离与粗化），常以混合有限元拆分二阶系统并配合第 7 章的 IMEX / 指数积分器或能量稳定凸分裂格式求解。

## 9.2 PDE 约束优化、反问题不适定性与正则化

正问题由已知参数（初值、源项、介质系数）$m \in \mathcal{M}$ 经 PDE 求解算子 $S: \mathcal{M} \to \mathcal{U}$ 预测状态 $u = S(m)$；**反问题**与 **PDE 约束优化**则反向而行——从含噪观测 $d = \mathcal{O} u + \eta$（$\mathcal{O}$ 为观测算子）重构未知参数 $m$，或设计控制量 $m$ 使目标泛函 $J(u, m)$ 极小：

$$
\min_{u\in\mathcal{U},\, m\in\mathcal{M}} J(u, m)
  \qquad \text{s.t.}\quad R(u, m) = 0, \tag{9.10}
$$

其中 $R(u,m)=0$ 为（连续或离散）PDE 状态方程。

> [!NOTE] 定义 9.14（Hadamard 适定性与紧算子反问题的不适定性）
> 称算子方程 $F m = d$ 是 **Hadamard 适定**的，若对任意数据 $d$ 解（i）存在、（ii）唯一，且（iii）连续依赖于数据 $d$。在线性椭圆方程的源项反演或热方程的初值反演中，前向参数–观测映射 $F = \mathcal{O} S: H_1 \to H_2$ 通常是无穷维 Hilbert 空间上的**紧线性算子**。当 $F$ 为有限秩算子时，例如仅采集有限个传感器读数，其正奇异值仅有有限个，问题因非平凡零空间而丧失唯一性；当 $F$ 为无穷秩紧算子时，其正奇异值构成无穷序列 $\sigma_1 \ge \sigma_2 \ge \cdots > 0$ 且必然满足 $\lim_{k\to\infty}\sigma_k = 0$。此时即便 $F$ 单射使精确逆算子 $F^{-1}:\operatorname{range}(F)\to H_1$ 存在，该无正则化逆算子以及更一般的 Moore–Penrose 广义逆 $F^+$ 也必然无界：数据中任意微小的测量噪声在高频奇异方向上被放大 $\sigma_k^{-1} \to \infty$ 倍，破坏连续依赖性，称问题**不适定**（ill-posed），若奇异值呈指数衰减则进一步称为**严重不适定**。

#### 例 9.15（反例：热方程逆时反演的高频指数放大）

考虑区间 $(0,1)$ 上的齐次 Dirichlet 热方程 $u_t = \kappa u_{xx}$（$\kappa>0$），由终态观测 $d(x) \approx u(x, T)$ 反推初始温度分布 $m(x) = u(x, 0)$。在正弦正交基 $\phi_k(x) = \sqrt{2}\sin(k\pi x)$（$k=1,2,\dots$）下，前向演化算子精确对角化：

$$
(F m)(x) = u(x, T) = \sum_{k=1}^{\infty} \sigma_k \langle m, \phi_k\rangle\,\phi_k(x),
  \qquad
  \sigma_k \coloneqq \exp(-\kappa k^2 \pi^2 T).
$$

若在终态数据中加入极微弱的高频扰动 $\delta d = \varepsilon \phi_k$，直接反演得到的初值误差为 $\delta m = \varepsilon e^{\kappa k^2 \pi^2 T} \phi_k$。以 $\kappa=1, T=0.05$ 为例：对 $k=10$ 模态，衰减因子 $\sigma_{10} = e^{-5\pi^2} \approx 3.7\times 10^{-22}$——即便观测误差小至双精度机器舍入 $\varepsilon = 10^{-16}$，直接反演也会将其放大 $2.7\times 10^{21}$ 倍至 $2.7\times 10^5$，使重构初值完全失真。由此可见，仅靠加密网格或增加传感器数量无法根治不适定性，必须引入先验正则化。

> [!IMPORTANT] 定理 9.16（Tikhonov 正则化的谱滤波与贝叶斯 MAP 等价性）
> 设线性前向算子 $F: {\mathbb{R}}^p \to {\mathbb{R}}^q$ 具有奇异值分解 $F = \sum_{k=1}^r \sigma_k u_k v_k^T$（$\sigma_k > 0$），含噪数据为 $d = F m_{\mathrm{true}} + \eta$。考虑 **Tikhonov 正则化**极小化问题（$\alpha > 0$）：
>
> $$
> \widehat{m}_\alpha \coloneqq \operatorname*{arg\,min}_{m\in{\mathbb{R}}^p}
>   \left\{\frac{1}{2}\|F m - d\|_2^2 + \frac{\alpha}{2}\|m\|_2^2\right\}. \tag{9.11}
> $$
>
>
> 1. **唯一解与谱滤波公式**：正规方程 $(F^T F + \alpha I)\widehat{m}_\alpha = F^T d$ 对一切 $\alpha>0$ 严格对称正定，唯一解具有闭式谱滤波展开
>
> $$
> \widehat{m}_\alpha = \sum_{k=1}^{r} \frac{\sigma_k^2}{\sigma_k^2 + \alpha}\,\frac{u_k^T d}{\sigma_k}\,v_k. \tag{9.12}
> $$
>
>   当 $\sigma_k \gg \sqrt{\alpha}$ 时滤波因子 $\frac{\sigma_k^2}{\sigma_k^2+\alpha} \approx 1$ 忠实保留主信号；当 $\sigma_k \ll \sqrt{\alpha}$ 时滤波因子以 $O(\sigma_k^2/\alpha)$ 强力压制噪声放大。
> 2. **贝叶斯后验众数等价性**：在贝叶斯统计反演框架下，若先验分布为各向同性高斯 $m \sim \mathcal{N}(0, \gamma^2 I)$、观测噪声独立满足 $\eta \sim \mathcal{N}(0, \sigma_\eta^2 I)$，则后验分布 $p(m\mid d)$ 仍为高斯分布，其**后验众数**（MAP 估计）精确等于 Tikhonov 解 $\widehat{m}_\alpha$，且正则化参数唯一对应信噪方差比 $\alpha = \sigma_\eta^2 / \gamma^2$；后验协方差矩阵为 $\Sigma_{\mathrm{post}} = (\sigma_\eta^{-2} F^T F + \gamma^{-2} I)^{-1}$。

**证明.** (1) 对 (9.11) 的二次严格凸目标函数求梯度并置零，得 $(F^T F + \alpha I)\widehat{m}_\alpha = F^T d$。代入 SVD $F = U\Sigma V^T$（$F^T F = V\Sigma^2 V^T$，$F^T d = \sum_{k=1}^r \sigma_k (u_k^T d) v_k$），因为 $V$ 列正交，直接求逆 $(F^T F + \alpha I)^{-1} = \sum_{k=1}^r (\sigma_k^2+\alpha)^{-1} v_k v_k^T + \alpha^{-1} P_{\ker F}$，作用在 $F^T d$ 上（与 $\ker F$ 正交）立得 (9.12)。

(2) 由 Bayes 定理，$p(m\mid d) \propto p(d\mid m)p(m)$。取负对数密度（省去与 $m$ 无关的归一化常数）：

$$
-\log p(m\mid d)
  = \frac{1}{2\sigma_\eta^2}\|F m - d\|_2^2 + \frac{1}{2\gamma^2}\|m\|_2^2 + \text{const}.
$$

两边同乘 $\sigma_\eta^2 > 0$，极小化 $-\log p(m\mid d)$（即极大化后验密度 $p(m\mid d)$ 求后验众数）完全等价于极小化 (9.11) 并取 $\alpha = \sigma_\eta^2/\gamma^2$。进一步对二次型配方即得后验精度矩阵 $\Sigma_{\mathrm{post}}^{-1} = \sigma_\eta^{-2} F^T F + \gamma^{-2} I$。更一般地，若采用平滑先验 $m\sim\mathcal{N}(0, \gamma^2 C_{\mathrm{pr}})$（如 $C_{\mathrm{pr}}^{-1}$ 对应离散 Laplace 算子 $K$），则惩罚项自然变为 $H^1$ 能量范数 $\frac{\alpha}{2} m^T K m$。 $\blacksquare$

### 9.2.1 Radon 变换层析反演与函数空间贝叶斯反问题

除抛物型扩散的指数级严重不适定反问题外，科学成像中的积分几何反问题（如 X 射线计算机断层扫描 CT）展示了温和代数不适定性的精确解析反演结构；而当未知参数本身是无穷维连续函数（如空间渗透率场）时，贝叶斯统计反演及其 MCMC 采样必须在无穷维函数空间上保持网格加密不变性。

> [!IMPORTANT] 定理 9.17（Radon 变换、Fourier 切片定理与滤波反投影（FBP））
> 对二维速降光滑函数 $f\in\mathcal{S}({\mathbb{R}}^2)$、投影角 $\theta\in[0,\pi)$（记单位法向 $\omega \coloneqq (\cos\theta,\sin\theta)^T$ 与切向 $\omega^\perp \coloneqq (-\sin\theta,\cos\theta)^T$）及有向截距 $s\in{\mathbb{R}}$，定义二维 **Radon 变换**（Radon transform）为沿直线的线积分：
>
> $$
> (\mathcal{R} f)(\theta, s)
>   \coloneqq \int_{-\infty}^{\infty} f\bigl(s\omega + t\omega^\perp\bigr)\,\mathrm{d} t. \tag{9.13}
> $$
>
> 记一维径向 Fourier 变换 $\widehat{(\mathcal{R}f)}(\theta, \sigma) \coloneqq \int_{\mathbb{R}} (\mathcal{R}f)(\theta, s) e^{-\mathrm{i}\sigma s}\,\mathrm{d} s$ 与二维 Fourier 变换 $\widehat{f}(\xi) \coloneqq \int_{{\mathbb{R}}^2} f(x) e^{-\mathrm{i}\xi\cdot x}\,\mathrm{d} x$。则：
>
> 1. **Fourier 切片定理**（Fourier slice theorem）：一维投影数据的频谱严格等于二维原像频谱沿极角 $\theta$ 径向切片上的取值：
>
> $$
> \widehat{(\mathcal{R} f)}(\theta, \sigma) = \widehat{f}(\sigma\omega),
>     \qquad \forall \theta\in[0,\pi),\ \sigma\in{\mathbb{R}}. \tag{9.14}
> $$
> 2. **滤波反投影反演公式（FBP）**（filtered backprojection）：定义伴随**反投影算子** $(\mathcal{R}^* g)(x) \coloneqq \int_0^\pi g(\theta, x\cdot\omega)\,\mathrm{d}\theta$，则精确反演由频域乘以**斜坡滤波器** $|\sigma|$ 后再反投影给出：
>
> $$
> f(x)
>     = \frac{1}{4\pi^2}\int_0^\pi \int_{-\infty}^{\infty}
>       |\sigma|\,\widehat{(\mathcal{R}f)}(\theta, \sigma)\,e^{\mathrm{i}\sigma(x\cdot\omega)}\,\mathrm{d}\sigma\,\mathrm{d}\theta. \tag{9.15}
> $$

**证明.** (1) 将式 (9.13) 代入一维 Fourier 变换，并作正交坐标变换 $x = s\omega + t\omega^\perp$（Jacobian 行列式恒为 $1$，且 $x\cdot\omega = s$）：

$$
\widehat{(\mathcal{R} f)}(\theta, \sigma)
  = \int_{\mathbb{R}} \int_{\mathbb{R}} f(s\omega + t\omega^\perp)\,e^{-\mathrm{i}\sigma s}\,\mathrm{d} t\,\mathrm{d} s
  = \int_{{\mathbb{R}}^2} f(x)\,e^{-\mathrm{i}(\sigma\omega)\cdot x}\,\mathrm{d} x
  = \widehat{f}(\sigma\omega).
$$

(2) 在二维 Fourier 逆变换 $f(x) = \frac{1}{4\pi^2}\int_{{\mathbb{R}}^2}\widehat{f}(\xi) e^{\mathrm{i}\xi\cdot x}\,\mathrm{d}\xi$ 中，引入带符号极坐标 $\xi = \sigma\omega$（$\theta\in[0,\pi),\ \sigma\in(-\infty,\infty)$，面积元 $\mathrm{d}\xi = |\sigma|\,\mathrm{d}\sigma\,\mathrm{d}\theta$），并将切片恒等式 (9.14) 代入即得 (9.15)。由于斜坡因子 $|\sigma|$ 与反投影算子 $\mathcal{R}^*$ 的 $-\frac{1}{2}$ 阶平滑复合后，净效应仅使高频噪声按 $|\sigma|^{1/2}$ 阶温和放大（Radon 变换具有 $\frac{1}{2}$ 阶平滑性，属温和不适定问题），实际 CT 重建需对 $|\sigma|$ 施加带限加窗截断（如 Ram-Lak 或 Shepp–Logan 窗），或在稀疏角度采样下改用总变差（TV）迭代正则化求解。 $\blacksquare$

转向一般非线性 PDE 的贝叶斯不确定性量化反演：定理 9.16 在固定有限维 ${\mathbb{R}}^p$ 中写出了后验密度，但当离散网格加密（$p = N_h\to\infty$）时，无穷维空间中不再存在平移不变的 Lebesgue 测度，直接套用有限维随机游走 Metropolis 采样会出现接受率随网格加密迅速坍塌的维度退化。将后验严格建立在函数空间高斯先验测度之上，可导出离散无关的 MCMC 算法。

> [!IMPORTANT] 命题 9.18（函数空间贝叶斯后验与离散无关 pCN 采样算法）
> 设未知参数场 $m$ 取值于可分 Hilbert 空间 $\mathcal{H}$，赋予紧迹类高斯先验测度 $\mu_0 = \mathcal{N}(0, \mathcal{C}_0)$，其中 $\operatorname{Tr}(\mathcal{C}_0)<\infty$，如二维以上区域取 Matérn 型分数阶逆椭圆协方差 $\mathcal{C}_0 = (\tau^2 I - \Delta)^{-\alpha}$（$\alpha > d/2$）以保证样本几乎必然属于 $L^2(\Omega)$。设连续前向映射 $F:\mathcal{H}\to{\mathbb{R}}^{m_d}$ 产生有限维含噪观测 $d = F(m) + \eta$（$\eta\sim\mathcal{N}(0, \Gamma)$ 与 $m$ 独立，$\Gamma\succ 0$），记非负连续数据失配势能 $\Phi(m; d) \coloneqq \frac{1}{2}\|\Gamma^{-1/2}(F(m)-d)\|_2^2$。则：
>
> 1. **函数空间 Bayes 公式**：归一化常数 $Z \coloneqq \int_{\mathcal{H}} \exp\bigl(-\Phi(m; d)\bigr)\,\mu_0(\mathrm{d} m) \in (0, 1]$ 有限且严格为正，后验测度 $\mu^d$ 关于先验测度 $\mu_0$ 绝对连续，其 Radon–Nikodym 导数为
>
> $$
> \frac{\mathrm{d} \mu^d}{\mathrm{d} \mu_0}(m) = \frac{1}{Z}\,\exp\bigl(-\Phi(m; d)\bigr). \tag{9.16}
> $$
> 2. **预条件 Crank–Nicolson（pCN）算法与网格无关性质**：给定步长参数 $\beta\in(0,1]$，从当前状态 $m$ 出发生成自回归提案
>
> $$
> m' = \sqrt{1 - \beta^2}\,m + \beta\,\xi,
>     \qquad \xi \sim \mathcal{N}(0, \mathcal{C}_0), \tag{9.17}
> $$
>
>   并以 Metropolis–Hastings 概率
>
> $$
> \alpha(m, m') = \min\!\Bigl(1,\ \exp\bigl(\Phi(m; d) - \Phi(m'; d)\bigr)\Bigr) \tag{9.18}
> $$
>
>   接受 $m'$（否则保留 $m$）。则该 Markov 链直接在无穷维空间 $\mathcal{H}$ 上良定义并严格满足关于后验测度 $\mu^d$ 的细致平衡条件；对任意满足 $\Phi_h\ge 0$ 且 $\mu_0$-几乎处处收敛于 $\Phi$ 的相容有限维离散逼近，固定 $\beta$ 的平稳平均接受率均收敛至无穷维严格正极限，从而保持与网格维数 $N_h$ 无关的严格正下界。至于 $L^2(\mu^d)$ 谱隙，单靠细致平衡不足以保证正谱隙；当势能 $\Phi$ 进一步满足适当的正则与增长控制及相容离散条件时，例如 $\Phi$ 一致有上界，或满足 Hairer–Stuart–Vollmer 的 Lyapunov 漂移与局部正则条件，可保证 pCN 链具备与网格维数 $N_h$ 无关的严格正谱隙下界。特别地，$\beta=1$ 时仅由 $\Phi\ge0$ 和 $Z_h\to Z>0$ 就能得到这一结论。

**证明.** 由 $F$ 连续知 $\Phi(\cdot; d)\ge 0$ 连续且处处有限，因此 $0 < \exp(-\Phi(m;d)) \le 1$，立即得 $Z\in(0,1]$ 与 (1)。对 (2)，记提案转移核为 $q(m, \mathrm{d} m')$。首先验证联合测度 $\nu(\mathrm{d} m, \mathrm{d} m') \coloneqq \mu_0(\mathrm{d} m)\,q(m, \mathrm{d} m')$ 关于坐标交换 $(m, m')\mapsto (m', m)$ 对称（即 $q$ 关于高斯先验 $\mu_0$ 严格满足细致平衡）。因 $m\sim\mathcal{N}(0,\mathcal{C}_0)$ 与 $\xi\sim\mathcal{N}(0,\mathcal{C}_0)$ 相互独立，由式 (9.17)，$(m, m')$ 联合服从零均值高斯测度，其边缘协方差分别为 $\operatorname{Cov}(m) = \mathcal{C}_0$、$\operatorname{Cov}(m') = (1-\beta^2)\mathcal{C}_0 + \beta^2\mathcal{C}_0 = \mathcal{C}_0$，互协方差为 $\operatorname{Cov}(m, m') = \sqrt{1-\beta^2}\mathcal{C}_0 = \operatorname{Cov}(m', m)$。高斯测度由均值与协方差唯一决定，故 $\nu(\mathrm{d} m, \mathrm{d} m') = \nu(\mathrm{d} m', \mathrm{d} m)$ 精确成立。

结合式 (9.16)，后验联合测度 $\eta(\mathrm{d} m, \mathrm{d} m') \coloneqq \mu^d(\mathrm{d} m)\,q(m,\mathrm{d} m')$ 与其转置 $\eta^\top(\mathrm{d} m, \mathrm{d} m') \coloneqq \mu^d(\mathrm{d} m')\,q(m',\mathrm{d} m)$ 相互绝对连续，且 Radon–Nikodym 比值为

$$
\frac{\mathrm{d}\eta^\top}{\mathrm{d}\eta}(m, m')
  = \frac{\exp(-\Phi(m'; d))\,\nu(\mathrm{d} m', \mathrm{d} m)}{\exp(-\Phi(m; d))\,\nu(\mathrm{d} m, \mathrm{d} m')}
  = \exp\bigl(\Phi(m; d) - \Phi(m'; d)\bigr),
$$

其中无穷维先验项精确抵消。依据广义状态空间上的 Metropolis–Hastings 准则（第 15 章），接受率 (9.18) 精确保证关于 $\mu^d$ 的细致平衡。由于 $\Phi$ 处处有限，被积函数 $\min\bigl(e^{-\Phi(m;d)}, e^{-\Phi(m';d)}\bigr)\in(0,1]$ 处处严格为正，故无穷维平稳平均接受率 $\bar{\alpha}_\infty(\beta) = Z^{-1}\iint \min\bigl(e^{-\Phi(m;d)}, e^{-\Phi(m';d)}\bigr)\,\nu(\mathrm{d} m,\mathrm{d} m') > 0$。对满足 $\Phi_h\ge 0$ 且 $\Phi_h\to\Phi$（$\mu_0$-几乎处处）的离散势能序列，因 $0\le e^{-\Phi_h}\le 1$，控制收敛定理直接给出 $Z_h\to Z > 0$ 及 $\bar{\alpha}_h(\beta)\to\bar{\alpha}_\infty(\beta) > 0$，证得平均接受率具有网格无关的正下界。反之，传统随机游走提案 $m' = m + \beta\xi$ 破坏了 $\operatorname{Cov}(m')=\mathcal{C}_0$，对无穷秩先验，在无穷维极限下 $\eta^\top \perp \eta$ 相互奇异，在通常的先验谱截断中，为保持非退化接受率须将步长按 $\beta = O(N_h^{-1/2})\to 0$ 收缩。当 $\beta=1$ 时，提案独立采自先验，接受概率至少为 $e^{-\Phi(m';d)}$，故转移核支配 $Z\mu^d$，离散时同理。当 $0<\beta<1$ 时，若对 $\Phi$ 不加增长与正则约束，即便在一维空间中也可构造含愈发窄深势阱的光滑势能使 pCN 谱隙为零；在一致有界或 Hairer–Stuart–Vollmer 正则增长条件下，通过小集次化与 Lyapunov 漂移估计可建立与 $N_h$ 无关的正谱隙下界。 $\blacksquare$

## 9.3 伴随状态法与离散/连续伴随路径

当未知参数 $m\in{\mathbb{R}}^p$ 的维数达到数万乃至数百万（如每个有限元网格节点上的空间扩散系数或初始场），且前向 PDE 非线性或含时演化时，显式构造整个灵敏度矩阵 $F = \frac{\mathrm{d} u}{\mathrm{d} m}\in{\mathbb{R}}^{n\times p}$ 需要求解 $p$ 次 PDE，计算与存储均不可行。类似于第 1 章的反向模式自动微分与隐式层求导，**伴随状态法**将求整个 $p$ 维梯度归结为仅需**一次**附加的线性伴随方程求解。

> [!IMPORTANT] 定理 9.19（稳态 PDE 约束优化的伴随状态法（$O(1)$ 梯度））
> 考虑离散（或抽象 Banach 空间）PDE 约束优化 (9.10)，设状态方程 $R(U, m) = 0$（$U\in{\mathbb{R}}^n, m\in{\mathbb{R}}^p$）在解处连续可微且状态 Jacobian $\partial_U R(U,m)\in{\mathbb{R}}^{n\times n}$ 非奇异。记约化目标函数 $\widehat{J}(m) \coloneqq J(U(m), m)$。引入**伴随变量**（Lagrange 乘子）$\lambda \in {\mathbb{R}}^n$ 构造 Lagrange 泛函
>
> $$
> \mathcal{L}(U, m, \lambda) \coloneqq J(U, m) - \lambda^T R(U, m).
> $$
>
> 则计算完整梯度 $\nabla \widehat{J}(m) \in {\mathbb{R}}^p$ 仅需三步（总 PDE 求解次数恒为 $O(1)$，与参数维数 $p$ 无关）：
>
> 1. **前向状态求解**：解 $R(U, m) = 0$ 得状态 $U = U(m)$；
> 2. **线性伴随方程求解**：求解关于 $\lambda$ 的转置线性系统（令 $\partial_U \mathcal{L} = 0$）
>
> $$
> \bigl(\partial_U R(U, m)\bigr)^T \lambda = \nabla_U J(U, m); \tag{9.19}
> $$
> 3. **梯度合成**：代入 $\lambda$ 直接计算
>
> $$
> \nabla \widehat{J}(m) = \nabla_m \mathcal{L}(U, m, \lambda)
>     = \nabla_m J(U, m) - \bigl(\partial_m R(U, m)\bigr)^T \lambda. \tag{9.20}
> $$

**证明.** 对恒等式 $\widehat{J}(m) = \mathcal{L}(U(m), m, \lambda)$（由于 $R(U(m),m)\equiv 0$，该式对*任意*向量 $\lambda\in{\mathbb{R}}^n$ 恒成立）沿任意参数方向 $v\in{\mathbb{R}}^p$ 求方向导数，并记切线灵敏度 $\dot{U} \coloneqq (\partial_m U)v$：

$$
\begin{aligned}
\langle \nabla \widehat{J}(m), v\rangle
  &= \langle \nabla_U J, \dot{U}\rangle + \langle \nabla_m J, v\rangle
     - \lambda^T \bigl(\partial_U R\,\dot{U} + \partial_m R\,v\bigr) \\
  &= \bigl\langle \nabla_U J - (\partial_U R)^T \lambda,\ \dot{U}\bigr\rangle
     + \bigl\langle \nabla_m J - (\partial_m R)^T \lambda,\ v\bigr\rangle.
\end{aligned}
$$

选取 $\lambda$ 满足伴随方程 (9.19)，即可消去包含矩阵 $\partial_m U$ 的第一项，余下第二项对一切 $v\in{\mathbb{R}}^p$ 成立，故精确给出梯度公式 (9.20)。无论 $R$ 本身如何非线性，伴随方程 (9.19) 始终是关于 $\lambda$ 的**线性方程**，且对所有 $p$ 个参数分量只需解这一次。 $\blacksquare$

将其推广至含时演化的抛物或双曲偏微分方程时，伴随方程自然呈现为**逆时演化**系统——这正是第 1 章反向模式自动微分在时间步链上的具体体现。

> [!IMPORTANT] 命题 9.20（含时 PDE 的离散伴随回扫与质量矩阵内积）
> 考虑空间半离散（刚度矩阵 $K$、质量矩阵 $M$）经后向 Euler 隐式离散的含时线性 PDE（步长 $\Delta t$，共 $N_t$ 步，记 $A \coloneqq M + \Delta t K$）：
>
> $$
> U^0 = m, \qquad
>   A U^{k+1} = M U^k \quad (k=0,1,\dots,N_t-1), \tag{9.21}
> $$
>
> 优化目标为 $J(m) = \frac{1}{2}(U^{N_t}-d)^T M (U^{N_t}-d) + \frac{\alpha}{2} m^T M m$（以连续 $L^2(\Omega)$ 内积诱导的 $M$-加权范数度量误差）。则：
>
> 1. 在欧氏内积下，引入各步乘子 $\lambda^k$，终端条件为 $A^T \lambda^{N_t} = M(U^{N_t} - d)$，随后逆时回扫（$k = N_t-1, \dots, 1$）求解
>
> $$
> A^T \lambda^k = M^T \lambda^{k+1}, \tag{9.22}
> $$
>
>   最终关于初值 $m$ 的欧氏梯度为 $\nabla_m^{\mathrm{Euc}} J = M^T \lambda^1 + \alpha M m$；
> 2. 若在离散有限元函数空间 $V_h$ 的 $L^2(\Omega)$ 内积 $\langle v, w\rangle_M \coloneqq v^T M w$ 下定义 Riesz 代表梯度 $\nabla_m^{L^2} J$（满足 $\langle \nabla_m^{L^2} J, \delta m\rangle_M = (\nabla_m^{\mathrm{Euc}} J)^T \delta m$），则 $\nabla_m^{L^2} J = M^{-1}\nabla_m^{\mathrm{Euc}} J = \lambda^1 + \alpha m$（当 $M$ 对称），与连续伴随方程在 $t=0$ 处的取值在网格加密下保持一致尺度。

**证明.** 构造离散 Lagrange 泛函（将 $U^0=m$ 直接代入第一步 $A U^1 - M m = 0$）：

$$
\mathcal{L}(U^{1:N_t}, m, \lambda^{1:N_t})
  \coloneqq J(U^{N_t}, m) - \sum_{k=0}^{N_t-1} (\lambda^{k+1})^T \bigl(A U^{k+1} - M U^k\bigr).
$$

分别令 $\mathcal{L}$ 关于 $U^{N_t}$ 与各中间状态 $U^k$（$k=1,\dots,N_t-1$）的偏导数为零：

$$
\begin{aligned}
\partial_{U^{N_t}} \mathcal{L} &= M(U^{N_t} - d) - A^T \lambda^{N_t} = 0, \\
  \partial_{U^k} \mathcal{L} &= -A^T \lambda^k + M^T \lambda^{k+1} = 0
  \qquad (k = N_t-1,\dots,1),
\end{aligned}
$$

即得终端条件与逆时回扫式 (9.22)。再对 $m = U^0$ 求偏导即得 $\nabla_m^{\mathrm{Euc}} J = \partial_m \mathcal{L} = \alpha M m + M^T \lambda^1$。对 (2)，由 $v^T M \nabla_m^{L^2} J = v^T \nabla_m^{\mathrm{Euc}} J$ 对任意 $v$ 成立及 $M$ 对称正定，两边左乘 $M^{-1}$ 立证。注意若非对称网格上直接用欧氏梯度做梯度下降，会因单元面积不均导致粗细网格更新步长失衡，使用 $M$-内积梯度（即离散 $L^2$ Riesz 代表）才具备网格无关性。 $\blacksquare$

在 PDE 优化实践中，存在两条经典路径：**先离散后伴随**（Discretize-then-Optimize, DTO）与**先伴随后离散**（Optimize-then-Discretize, OTD）。

#### 例 9.21（先离散后伴随（DTO）vs 先伴随后离散（OTD）的本质对比）

对热方程初值反演 $\min_m \frac{1}{2}\int_\Omega |u(T)-d|^2\,\mathrm{d} x + \frac{\alpha}{2}\int_\Omega m^2\,\mathrm{d} x$（约束 $u_t - \kappa\Delta u = 0$）：

- **OTD（先伴随后离散）**：先在连续层对 Lagrange 泛函作时空分部积分，导出连续伴随 PDE（逆时热方程）$-p_t - \kappa\Delta p = 0$（终端 $p(T)=u(T)-d$，边界 $p|_{\partial\Omega}=0$），梯度为 $p(0) + \alpha m$；再分别离散正问题与伴随 PDE。其优势是边界条件与物理意义清晰，且易于对伴随问题独立使用自适应网格；但若离散格式（如高阶非对称迎风或显隐式混合时间步）不与前向离散精确对偶，算出的梯度与离散目标函数 $\widehat{J}_h(m)$ 的精确导数会存在 $O(h^q + \Delta t^r)$ 失配，常导致 L-BFGS 线搜索在高精度处停滞。
- **DTO（先离散后伴随）**：先离散状态方程得 (9.21)，再按命题 9.20 精确转置离散算子。它保证得到的梯度在机器精度内是离散目标 $\widehat{J}_h(m)$ 的**精确梯度**，可用于线搜索与拟 Newton 法；但必须小心处理存储前向轨迹的内存开销（非线性 PDE 的 Jacobian 依赖前向轨迹 $U^k$，大步数时须采用第 1 章的检查点重算技术）。当时空离散、目标求积及端点处理都对偶相容时，DTO 与 OTD 在 $M$-内积下才可直接对应。

> [!WARNING] 伴随实现的两大隐蔽陷阱：转置错误与共享参数漏加
> 1. **对称矩阵掩盖转置漏洞**：纯扩散刚度矩阵 $K$ 对称，若程序误将伴随方程 $A^T\lambda = g$ 写成 $A\lambda = g$，在纯扩散算例上完全看不出异常；一旦加入对流项或非对称边界条件，梯度立即指向错误方向。校验伴随代码的标准准则是**点积检验**与**方向有限差分 Taylor 检验**：沿随机方向 $v$ 令步长 $\epsilon$ 逐次减半，检查一阶余项 $|J(m+\epsilon v) - J(m) - \epsilon \nabla J(m)^T v|$ 在舍入主导前严格以 $O(\epsilon^2)$（每减半缩小 $4$ 倍）衰减。
> 2. **跨时间步共享参数漏加贡献**：若未知参数 $m$（如随时间不变的扩散系数 $\kappa$ 或定常热源）出现在每一个时间步 $k=0,\dots,N_t-1$ 的状态方程中，总梯度必须对*所有时间步*的局部偏导乘以伴随状态求累加 $-\sum_{k=0}^{N_t-1} (\partial_m R_k)^T\lambda^{k+1}$；若只对最后一步求导，梯度会丢失绝大部分物理灵敏度。

表 9.1 对比了本章讨论的四类核心 PDE 离散与伴随优化工具的适用场景与代数特征。




**表 9.1：有限元（FEM）、间断 Galerkin（DG）、谱方法与伴随梯度路径核心对比**


| 方法类别 | 收敛率 / 代价 | 核心优势与主要适用边界 |
| --- | --- | --- |
| 连续 P1 FEM | $H^1:O(h)$，$L^2:O(h^2)$ | 复杂几何、系数间断、AMR 成熟；对流主导须稳定化 |
| 间断 DG | $O(h^{p+1})$，块稀疏 | 局部守恒、天然耦合双曲通量与 $hp$-自适应；自由度偏多 |
| 全局谱方法 | 解析解 $O(e^{-\rho N})$ | 光滑简单几何极高精度；遇奇性或间断收敛退化 |
| DTO 伴随法 | $O(1)$ PDE 求解 | 离散目标精确梯度，可用于拟 Newton 法；非线性需存轨/检查点 |

## 9.4 数值实验：2D P1 有限元收敛阶与热方程初值反演伴随法

本节用纯 Python（NumPy / SciPy，零外部重依赖）构造两项端到端数值验证（在大型工程仿真中，高阶有限元自动代码生成与自动伴随常由 `FEniCS`、`Firedrake` 等平台完成）：

1. **2D 三角网格自包含 P1 有限元求解器**：在单位正方形 $\Omega=(0,1)^2$ 上求解 $-\Delta u = 2\pi^2\sin(\pi x)\sin(\pi y)$（齐次 Dirichlet 边界，解析解 $u=\sin(\pi x)\sin(\pi y)$），逐单元按重心坐标梯度装配稀疏刚度矩阵并以 $3$-点边中点高斯积分计算载荷与误差，在加密网格 $n=8,16,32,64$ 上实测 $H^1$ 半范数（$O(h)$）与 Aubin–Nitsche $L^2$ 范数（$O(h^2)$）收敛阶；
2. **1D 热方程初值反演离散伴随法与 Tikhonov 正则化**：对后向 Euler 离散热方程（$N=40$ 内部节点、$M=20$ 步、终态加噪 $\sigma=0.01$），实现 $O(1)$ 离散伴随梯度回扫，先做方向中心差分校准与二阶 Taylor 余项检验，再对比无正则化（$\alpha=0$）的高频放大失真与结合伴随梯度和 L-BFGS-B 的 Tikhonov 正则化（$\alpha=10^{-3}$）重构精度。

### 2D P1 有限元 $H^1/L^2$ 收敛阶验证与热方程初值反演伴随法

```python
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from scipy.optimize import minimize

# 1. 2D 单位正方形自包含 P1 有限元求解器 (-Delta u = f)
def u_ex(x, y):
    return np.sin(np.pi * x) * np.sin(np.pi * y)

def grad_ex(x, y):
    gx = np.pi * np.cos(np.pi * x) * np.sin(np.pi * y)
    gy = np.pi * np.sin(np.pi * x) * np.cos(np.pi * y)
    return gx, gy

def solve_p1_2d(n):
    h = 1.0 / n
    g1 = np.linspace(0.0, 1.0, n + 1)
    X, Y = np.meshgrid(g1, g1, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel()])
    tris = []
    for i in range(n):
        for j in range(n):
            v00 = i * (n + 1) + j
            v10 = (i + 1) * (n + 1) + j
            v01 = i * (n + 1) + (j + 1)
            v11 = (i + 1) * (n + 1) + (j + 1)
            tris.append((v00, v10, v11))
            tris.append((v00, v11, v01))
    tris = np.array(tris, dtype=int)
    nv = len(pts)
    K = lil_matrix((nv, nv))
    F = np.zeros(nv)
    for tri in tris:
        P = pts[tri]
        V = np.column_stack([np.ones(3), P])
        area = 0.5 * abs(np.linalg.det(V))
        G = np.linalg.inv(V)[1:, :]  # 重心坐标常梯度 (2x3)
        Ke = area * (G.T @ G)
        for a in range(3):
            for b in range(3):
                K[tri[a], tri[b]] += Ke[a, b]
        # 3点边中点高斯求积 (对二次多项式精确)
        mids = 0.5 * (P + np.roll(P, -1, axis=0))
        fvals = 2.0 * np.pi**2 * u_ex(mids[:, 0], mids[:, 1])
        # 各中点重心坐标为两相邻顶点各 0.5
        for k_e in range(3):
            a, b = k_e, (k_e + 1) % 3
            w = (area / 3.0) * fvals[k_e] * 0.5
            F[tri[a]] += w
            F[tri[b]] += w
    bnd = ((pts[:, 0] == 0.0) | (pts[:, 0] == 1.0) |
           (pts[:, 1] == 0.0) | (pts[:, 1] == 1.0))
    free = np.where(~bnd)[0]
    u = np.zeros(nv)
    u[free] = spsolve(K.tocsc()[free][:, free], F[free])
    # 逐单元用 3 点边中点积分核算 L2 与 H1 误差
    l2_sq, h1_sq = 0.0, 0.0
    for tri in tris:
        P = pts[tri]
        V = np.column_stack([np.ones(3), P])
        area = 0.5 * abs(np.linalg.det(V))
        G = np.linalg.inv(V)[1:, :]
        gu = G @ u[tri]
        mids = 0.5 * (P + np.roll(P, -1, axis=0))
        uh_m = 0.5 * (u[tri] + np.roll(u[tri], -1))
        ue_m = u_ex(mids[:, 0], mids[:, 1])
        l2_sq += (area / 3.0) * np.sum((ue_m - uh_m) ** 2)
        gx, gy = grad_ex(mids[:, 0], mids[:, 1])
        h1_sq += (area / 3.0) * np.sum(
            (gx - gu[0]) ** 2 + (gy - gu[1]) ** 2)
    return h, np.sqrt(l2_sq), np.sqrt(h1_sq)

print("2D P1 FEM convergence (h, L2, H1):")
hs, l2s, h1s = [], [], []
for n in (8, 16, 32, 64):
    h, e2, e1 = solve_p1_2d(n)
    hs.append(h); l2s.append(e2); h1s.append(e1)
    print(f"n={n:2d} h={h:.4f} L2={e2:.3e} H1={e1:.3e}")
p_l2 = np.log2(l2s[-2] / l2s[-1])
p_h1 = np.log2(h1s[-2] / h1s[-1])
print(f"Rates: L2={p_l2:.3f}, H1={p_h1:.3f}")
assert abs(p_l2 - 2.0) < 0.03 and abs(p_h1 - 1.0) < 0.03

# 2. 1D 热方程初值反演: 离散伴随梯度校准 + Tikhonov 正则化
rng = np.random.default_rng(42)
Nx, Nt = 40, 20
dx = 1.0 / (Nx + 1)
x = np.linspace(dx, 1.0 - dx, Nx)
kappa, T_end = 0.05, 0.2
dt = T_end / Nt
K1 = (2.0 * np.eye(Nx) - np.eye(Nx, k=1) - np.eye(Nx, k=-1))
K1 /= dx * dx
A = np.eye(Nx) + dt * kappa * K1

def forward(m):
    u = m.copy()
    for _ in range(Nt):
        u = np.linalg.solve(A, u)
    return u

m_true = np.sin(np.pi * x) + 0.5 * np.sin(2.0 * np.pi * x)
d_obs = forward(m_true) + 0.01 * rng.standard_normal(Nx)

def obj_and_grad(m, alpha):
    u = forward(m)
    res = u - d_obs
    val = 0.5 * dx * (res @ res + alpha * (m @ m))
    lam = dx * res  # 伴随终端条件
    for _ in range(Nt):
        lam = np.linalg.solve(A.T, lam)
    grad = lam + alpha * dx * m
    return float(val), grad

# 方向差分校准与二阶 Taylor 余项检验
m0 = np.zeros(Nx)
v_dir = rng.standard_normal(Nx)
j0, g0 = obj_and_grad(m0, 1e-3)
fd_err = abs((obj_and_grad(m0 + 1e-6 * v_dir, 1e-3)[0] -
              obj_and_grad(m0 - 1e-6 * v_dir, 1e-3)[0]) / 2e-6
             - float(g0 @ v_dir))
assert fd_err < 1e-9
r1 = abs(obj_and_grad(m0 + 1e-2 * v_dir, 1e-3)[0]
         - j0 - 1e-2 * float(g0 @ v_dir))
r2 = abs(obj_and_grad(m0 + 5e-3 * v_dir, 1e-3)[0]
         - j0 - 5e-3 * float(g0 @ v_dir))
print(f"Adj FD_err={fd_err:.2e} Taylor_ratio={r1/r2:.3f}")
assert abs(r1 / r2 - 4.0) < 0.05

# 无正则化直接逆时反演 vs Tikhonov L-BFGS-B 反演
norm = np.linalg.norm
F_mat = np.linalg.matrix_power(np.linalg.inv(A), Nt)
m_unreg = np.linalg.solve(F_mat, d_obs)
err_unreg = norm(m_unreg - m_true) / norm(m_true)
opt = minimize(obj_and_grad, np.zeros(Nx), args=(1e-3,),
               jac=True, method="L-BFGS-B",
               options={"ftol": 1e-15, "gtol": 1e-11})
m_ref = np.linalg.solve(F_mat.T @ F_mat + 1e-3 * np.eye(Nx),
                        F_mat.T @ d_obs)
assert opt.success and norm(opt.x - m_ref) / norm(m_ref) < 1e-4
err_tik = norm(opt.x - m_true) / norm(m_true)
print(f"Inv err: unreg={err_unreg:.2e} Tikh={err_tik:.4f}")
assert err_unreg > 1e3 and err_tik < 0.12
```

**实际运行输出与解读**：

```text
2D P1 FEM convergence (h, L2, H1):
n= 8 h=0.1250 L2=2.256e-02 H1=4.319e-01
n=16 h=0.0625 L2=5.727e-03 H1=2.175e-01
n=32 h=0.0312 L2=1.437e-03 H1=1.090e-01
n=64 h=0.0156 L2=3.597e-04 H1=5.451e-02
Rates: L2=1.999, H1=0.999
Adj FD_err=3.03e-12 Taylor_ratio=4.000
Inv err: unreg=1.97e+10 Tikh=0.0275
```

实验结果高度契合本章的先验分析与伴随优化理论：(1) 在二维单位正方形三角剖分上，随着网格步长 $h$ 逐次减半，P1 有限元的 $H^1$ 半范数误差以严格一阶（实测阶数 $0.999$）衰减，而 $L^2$ 范数误差按 Aubin–Nitsche 定理 9.4 以精确二阶（实测阶数 $1.999$）衰减，每次加密缩至原来的四分之一；(2) 在一维热方程初值反演中，单次逆时伴随回扫算出的 $40$ 维梯度沿测试方向的导数与中心有限差分之差仅 $3.03\times 10^{-12}$，方向二阶 Taylor 余项在步长减半后缩为原来的四分之一；(3) 面对仅 $0.01$ 幅度的终态高斯噪声，无正则化直接逆时反演因高频奇异值指数衰减导致相对重构误差增至 $1.97\times 10^{10}$，而加入 $\alpha=10^{-3}$ 的 Tikhonov 正则化并由伴随梯度驱动 L-BFGS-B 优化后，仅凭含噪终态即把初值相对重构误差压至 $2.75\%$。这里收紧了优化器的停止容差，并用小规模正规方程直接解交叉核对，以免把早停的效果一并归给正则项。

> [!NOTE] 多维视角与跨卷贯通：变分投影、Lagrange 对偶与广义伴随
> 本章以变分原理为枢纽，将偏微分方程计算与全书多卷脉络融为一体：
>
> 1. **分析与几何接口**：弱形式与 Lax–Milgram/Céa 框架扎根于卷三第 12、15、16 章的 Riesz 表示定理、分布导数与 Sobolev 椭圆弱解理论；重心坐标上的局部刚度装配（著名的余切公式）与卷五第 20 章离散外微分及黎曼流形上的能量离散一脉相承。
> 2. **第 1–3 章与第 8 章接口**：有限元装配出的大规模对称正定稀疏系统依赖第 3 章的共轭梯度法与多重网格求解；DG 通过界面数值通量把第 8 章的双曲守恒律与高阶有限元统一；而伴随状态法则是第 1 章反向模式 AD 与隐式层求导在无穷维 PDE 约束上的直接推广。
> 3. **后续随机与优化接口**：定理 9.16 揭示的 Tikhonov 正则化与高斯后验众数等价性，将在第 10 章的高斯过程代理与数据同化中进一步从点估计推广至完整后验不确定性量化。

## 本章习题

1. **9.1** **[基础]**  计算一维长度 $h$ 线性元（$\kappa=1$）上的 $2\times 2$ 单元刚度矩阵 $K^e$ 与单元质量矩阵 $M^e$；再证明对任意维数与任意三角剖分，未施加本质边界条件前的纯扩散全局刚度矩阵 $K$ 必满足每行元素之和为零，从而 $K$ 奇异。
2. **9.2** **[基础]**  在单位区间 $(0,1)$ 上取两个等长 P1 有限元求解 $-u''=1$（$u(0)=u(1)=0$）。求离散中点解 $u_h(1/2)$、两单元斜率跳跃 $[u_h']_{1/2}$ 与精确能量误差 $\|u'-u_h'\|_{L^2}$；若将载荷换为中点单位集中力 $\ell(v)=v(1/2)$，验证此时有限元解已精确，并说明集中源如何影响后验误差指示子 (9.5)。
3. **9.3** **[进阶]**  对一维对流扩散问题 $-\varepsilon u'' + b u' = f$（$\varepsilon, b > 0$，$u(0)=u(1)=0$），在 $H_0^1(0,1)$ 范数 $|v|_{H^1}=\|v'\|_{L^2}$ 下求双线性形式 $a(u,v) = \int_0^1(\varepsilon u'v' + b u'v)\,\mathrm{d} x$ 的连续性常数 $M$ 与强制性常数 $\alpha$（利用 Poincaré 常数 $C_P = 1/\pi$），并指出 Céa 引理放大因子 $M/\alpha$ 随全局 Péclet 数 $b/\varepsilon$ 增长的规律。
4. **9.4** **[进阶]**  设稳态 PDE 约束优化的状态方程为 $K U = B m$（$K\in{\mathbb{R}}^{n\times n}$ 非奇异但非对称），目标泛函为 $J(U,m) = \frac{1}{2}\|C U - d\|_2^2 + \frac{\alpha}{2}\|m\|_2^2$。用定理 9.19 写出精确梯度公式；再取 $K=\begin{pmatrix}2 & 1\\ 0 & 1\end{pmatrix}$、$B=(0,1)^T$、$C=(1,0)$、$d=1$、$\alpha=0$，在 $m=2$ 处分别用直接消元与伴随方程求梯度，并展示若误用 $K$ 而非 $K^T$ 解伴随方程产生的错误结果。
5. **9.5** **[挑战]**  考虑一维 Poisson 问题 $-u'' = f$（$u(0)=u(1)=0$）在非均匀网格 $0=x_0<x_1<\dots<x_N=1$（步长 $h_i=x_i-x_{i-1}$）上的 P1 有限元解 $u_h$。利用对偶问题 $-z'' = u - u_h$（$z(0)=z(1)=0$）、Galerkin 正交性与一维插值 Wirtinger 界 $\|z - I_h z\|_{L^2(x_{i-1},x_i)} \le (h_i/\pi)^2 \|z''\|_{L^2(x_{i-1},x_i)}$，严格证明无未知常数的后验 $L^2$ 误差界

$$
\|u - u_h\|_{L^2(0,1)} \le \frac{1}{\pi^2}\left(\sum_{i=1}^{N} h_i^4 \|f\|_{L^2(x_{i-1},x_i)}^2\right)^{1/2},
$$

  并解释为何该一维常系数界中不含内部节点斜率跳跃，而在二维三角网格上不可省略内边法向通量跳跃。
6. **9.6** **[编程]**  编写自包含 Python（NumPy / SciPy）程序完成两项数值对比：（a）对一维对流扩散问题 $-\varepsilon u'' + u' = 0$（$u(0)=0, u(1)=1, \varepsilon=0.01$），在等距 P1 网格 $N=10, 40, 100$ 上对比标准 Galerkin 与人工扩散稳定化（$\varepsilon_{\mathrm{eff}}=\varepsilon+h/2$）的网格 Péclet 数、极值越界及最大节点误差；（b）对端点导数奇性解 $u(x)=x^{3/4}-x$ 的一维 Poisson 问题，精确计算等距网格 $x_j=j/n$ 与先验分级网格 $x_j=(j/n)^6$ 在 $n=32,64,128,256$ 下的能量范数误差及收敛阶，验证分级网格将收敛阶从 $0.25$ 恢复至 $1.00$。
