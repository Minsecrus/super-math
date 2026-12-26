# 第 5 章 连续介质力学与弹性理论：应力张量、本构律与守恒律

> [!TIP] 形变梯度几何、材质客观性与非凸变分微结构
> 连续介质力学将宏观物体抽象为欧氏空间 ${\mathbb{R}}^3$ 中可微的物质流形，把力学平衡改写为几何嵌入映射上的偏微分方程与变分问题。本章沿着“运动学—线性化—非线性变分—数值离散”四条主轴展开：
>
> - **有限形变与应力变换**：形变梯度 $F = \nabla\varphi$ 将参考构型切空间映至现时构型，极分解分离纯拉伸与刚体旋转；Cauchy 四面体定理确立对称应力张量 $\sigma$，Piola 变换将其拉回为名义应力 $P$，材质客观性迫使超弹性势能仅依赖于右 Cauchy–Green 张量 $C = F^\top F$。
> - **线性弹性与 Korn 刚性**：在小位移极限下，对称梯度 $e(u)$ 仅控制完整梯度 $\nabla u$ 的对称部；第一、第二 Korn 不等式借助 Lions 负范数引理补足反对称旋转控制，经 Lax–Milgram 定理确立混合边值弱解适定性，Helmholtz 分解则分离出 P/S 体波与 Rayleigh 表面波。
> - **多凸性、微结构与降维**：材质客观性与体积保正禁则 $\det F \to 0^+ \implies W \to +\infty$ 排除了经典凸性。Ball 以多凸性与零拉格朗日量弱连续性确立大形变极小元存在性；多势井诱导的振荡极小化序列由 Young 测度刻画为层状微结构；几何刚性定理经 $\Gamma$-收敛连接三维非线性弹性与二维板壳理论。

## 5.1 形变几何、应力张量与材质客观性

设三维连续体在参考时刻占据有界连通开区域 $\Omega \subset {\mathbb{R}}^3$，具有 Lipschitz 边界 $\partial\Omega$，称为**参考构型**（reference configuration），其中点记为**物质坐标**（material / Lagrangian coordinate）$X \in \Omega$。

> [!NOTE] 定义 5.1（形变梯度与 Cauchy–Green 应变张量）
> 称保定向光滑嵌入 $\varphi : \overline{\Omega} \to {\mathbb{R}}^3$ 为一个**形变**（deformation），其像 $\Omega_t \coloneqq \varphi(\Omega)$ 为**现时构型**（current configuration），空间点记为**空间坐标**（spatial / Eulerian coordinate）$x = \varphi(X)$。定义：
>
> 1. **形变梯度**（deformation gradient）$F(X) \coloneqq \nabla_X \varphi(X) \in {\mathbb{R}}^{3\times 3}$，分量 $F_{i\alpha} \coloneqq \partial\varphi_i/\partial X_\alpha$，要求局部非穿透条件 $J(X) \coloneqq \det F(X) > 0$，即 $F(X) \in \mathrm{GL}^+(3)$。
> 2. **右 Cauchy–Green 应变张量**（right Cauchy–Green strain tensor）$C \coloneqq F^\top F$、**左 Cauchy–Green 张量**（left Cauchy–Green tensor）$B \coloneqq F F^\top$ 与 **Green–St.\ Venant 应变张量** $E \coloneqq \frac{1}{2}(C - I)$。

在几何上，$C = \varphi^* g_{{\mathbb{R}}^3}$ 是欧氏度量经 $\varphi$ 拉回至参考构型上的诱导度量：切向量 $\mathrm{d} X$ 映为 $\mathrm{d} x = F\,\mathrm{d} X$，平方长度 $|\mathrm{d} x|^2 = \mathrm{d} X^\top C\,\mathrm{d} X$，体积元按 $\mathrm{d} v = J\,\mathrm{d} V$ 变换。为刻画面积元变换与形变分解，定义矩阵**余因子矩阵**（cofactor matrix）$\operatorname{cof} F \coloneqq (\det F) F^{-\top}$。

> [!IMPORTANT] 命题 5.2（极分解、Nanson 面积变换与 Piola 恒等式）
> 设 $\varphi \in C^2(\Omega; {\mathbb{R}}^3)$ 且 $F = \nabla_X\varphi \in \mathrm{GL}^+(3)$。
>
> 1. **极分解**：存在唯一旋转 $R \in \mathrm{SO}(3)$ 与唯一对称正定矩阵 $U, V \in \operatorname{Sym}^+(3)$，使 $F = R U = V R$，其中 $U = C^{1/2}$、$V = B^{1/2} = R U R^\top$。
> 2. **Nanson 公式**：参考构型中单位外法向 $N$、面积元 $\mathrm{d} A$ 的有向曲面元，在现时构型中对应单位外法向 $n$ 与面积元 $\mathrm{d} a$，满足 $n\,\mathrm{d} a = (\operatorname{cof} F) N\,\mathrm{d} A = J F^{-\top} N\,\mathrm{d} A$。
> 3. **Piola 恒等式**：余因子矩阵的物质散度恒为零，即对 $i = 1, 2, 3$ 有
>
> $$
> \bigl(\operatorname{Div}_X(\operatorname{cof} F)\bigr)_i
>       \coloneqq \sum_{\alpha=1}^3 \frac{\partial (\operatorname{cof} F)_{i\alpha}}{\partial X_\alpha} = 0.
> $$

**证明.** **(1)** 因 $C = F^\top F \in \operatorname{Sym}^+(3)$，由谱定理存在唯一对称正定平方根 $U \coloneqq C^{1/2}$。令 $R \coloneqq F U^{-1}$，则 $R^\top R = U^{-1} C U^{-1} = I$ 且 $\det R = (\det F)(\det U)^{-1} > 0$，故 $R \in \mathrm{SO}(3)$。若另有 $F = \tilde{R}\tilde{U}$，则 $\tilde{U}^2 = F^\top F = U^2$，由正定平方根唯一性得 $\tilde{U} = U$ 与 $\tilde{R} = R$。取 $V \coloneqq R U R^\top \in \operatorname{Sym}^+(3)$ 即得 $F = V R$。

  **(2)** 取参考曲面上线性无关切向量 $\mathrm{d} X_1, \mathrm{d} X_2$ 使 $N\,\mathrm{d} A = \mathrm{d} X_1 \times \mathrm{d} X_2$，则现时面积元为 $n\,\mathrm{d} a = (F\,\mathrm{d} X_1) \times (F\,\mathrm{d} X_2)$。对任意 $w \in {\mathbb{R}}^3$，由混合积与行列式乘法性质有

$$
w\cdot\bigl(F^\top n\,\mathrm{d} a\bigr) = (F w)\cdot(n\,\mathrm{d} a)
    = \det\bigl[F\,\mathrm{d} X_1,\, F\,\mathrm{d} X_2,\, F w\bigr] = J\,w\cdot(N\,\mathrm{d} A).
$$

  由 $w$ 任意性得 $F^\top n\,\mathrm{d} a = J N\,\mathrm{d} A$，左乘 $F^{-\top}$ 即证。

  **(3)** 用 Levi-Civita 符号将余因子矩阵写为 $(\operatorname{cof} F)_{i\alpha} = \frac{1}{2}\sum_{j,k,\beta,\gamma}\varepsilon_{ijk}\varepsilon_{\alpha\beta\gamma}\,\partial_\beta \varphi_j\,\partial_\gamma \varphi_k$。对其取物质散度 $\partial_\alpha$，按乘积法则展开的两项分别含 $(\partial_\alpha\partial_\beta \varphi_j)\varepsilon_{\alpha\beta\gamma}$ 与 $(\partial_\alpha\partial_\gamma \varphi_k)\varepsilon_{\alpha\beta\gamma}$，均因混合二阶偏导对称而 Levi-Civita 符号反对称而归零，故 $\operatorname{Div}_X(\operatorname{cof} F) = 0$。 $\blacksquare$

若连续体含时演化 $x = \varphi(X, t)$，记现时与参考质量密度为 $\rho(x, t)$ 与 $\rho_0(X)$，空间速度为 $v(x, t) \coloneqq \partial_t \varphi(X, t)|_{X=\varphi^{-1}(x,t)}$。质量守恒 $\int_{U_t}\rho\,\mathrm{d} v = \int_U \rho_0\,\mathrm{d} V$ 给出局部关系 $\rho(\varphi(X, t), t) J(X, t) = \rho_0(X)$ 及连续性方程 $\partial_t\rho + \operatorname{div}_x(\rho v) = 0$。记单位质量**体力密度**（body force）为 $b(x, t)$，跨有向曲面的**面力向量**（Cauchy traction）为 $t(x, n, t)$。对任意光滑物质子体 $V \subset \Omega_t$，线动量与角动量平衡律表述为

$$
\begin{align*}
\frac{\mathrm{d}}{\mathrm{d} t}\int_V \rho v\,\mathrm{d} v
  &= \int_V \rho b\,\mathrm{d} v + \int_{\partial V} t(x, n)\,\mathrm{d} a, \tag{5.1} \\
  \frac{\mathrm{d}}{\mathrm{d} t}\int_V x \times \rho v\,\mathrm{d} v
  &= \int_V x \times \rho b\,\mathrm{d} v + \int_{\partial V} x \times t(x, n)\,\mathrm{d} a. \tag{5.2}
\end{align*}
$$

> [!IMPORTANT] 定理 5.3（Cauchy 四面体定理、应力对称性与 Piola 变换）
> 设 $\rho, v$ 连续可微、$b$ 连续，面力 $t(x, n)$ 关于 $x$ 连续可微且关于 $n \in \mathbb{S}^2$ 连续，并满足 (5.1)–(5.2)。则：
>
> 1. **Cauchy 应力张量**：存在唯一张量场 $\sigma : \Omega_t \to {\mathbb{R}}^{3\times 3}$，称为**Cauchy 应力张量**（Cauchy stress tensor），使 $t(x, n) = \sigma(x) n$（$\forall (x, n) \in \Omega_t \times \mathbb{S}^2$）；局部动量方程为 $\rho \dot{v} = \operatorname{div}_x \sigma + \rho b$（其中 $(\operatorname{div}_x \sigma)_i \coloneqq \sum_j \partial_{x_j}\sigma_{ij}$，$\dot{v} = \partial_t v + (v\cdot\nabla_x)v$）。
> 2. **对称性**：角动量守恒 (5.2) 等价于 $\sigma(x)^\top = \sigma(x)$。
> 3. **Piola–Kirchhoff 应力**：定义**第一 Piola–Kirchhoff 应力张量**（first Piola–Kirchhoff stress tensor）$P \coloneqq J\sigma F^{-\top} = \sigma\operatorname{cof} F$ 与**第二 Piola–Kirchhoff 应力张量** $S \coloneqq F^{-1} P = J F^{-1}\sigma F^{-\top}$。则 $S^\top = S$，$P F^\top = F P^\top$，且参考构型中的局部动量方程为 $\rho_0 \partial_t^2\varphi = \operatorname{Div}_X P + \rho_0 b_0$（$b_0(X, t) \coloneqq b(\varphi(X, t), t)$）。

**证明.** **(1)** 由 Reynolds 输运定理，(5.1) 左端化为 $\int_V \rho \dot{v}\,\mathrm{d} v$。取半径 $h$、厚度 $\varepsilon \ll h$ 且顶底法向为 $\pm n$ 的扁圆柱体 $V_\varepsilon$，体积项与侧面积分为 $O(\varepsilon)$，令 $\varepsilon \to 0^+$ 得 $t(x, -n) = -t(x, n)$。

  固定 $x_0 \in \Omega_t$ 及单位法向 $n = (n_1, n_2, n_3)^\top$，先设 $n_1, n_2, n_3 > 0$。构造顶点在 $x_0$、直角面法向为 $-e_1, -e_2, -e_3$、斜面法向为 $n$ 且斜面面积为 $A_h = c_0 h^2$ 的缩放 Cauchy 四面体 $T_h$。其直角面面积为 $A_{h,k} = n_k A_h$（$k=1,2,3$），体积 $|T_h| = O(h^3)$。将 (5.1) 用于 $T_h$ 并同除以 $A_h$，得

$$
\frac{1}{A_h}\int_{\partial T_h} t(x, \nu)\,\mathrm{d} a
    = \frac{1}{A_h}\int_{T_h} \rho(\dot{v} - b)\,\mathrm{d} v = O(h).
$$

  由 $t$ 连续性及 $t(x_0, -e_k) = -t(x_0, e_k)$，令 $h \to 0^+$ 得 $t(x_0, n) = \sum_{k=1}^3 n_k t(x_0, e_k)$。令 $\sigma_{ik}(x_0) \coloneqq t_i(x_0, e_k)$，则 $t(x_0, n) = \sigma(x_0) n$；对 $n_k < 0$ 翻转相应坐标轴，对 $n_k = 0$ 由连续性逼近即延拓至全体 $\mathbb{S}^2$。将 $t = \sigma n$ 代入 (5.1) 并用 Gauss 散度定理即得局部动量方程。

  **(2)** 对 (5.2) 施用 Reynolds 输运定理（因 $\dot{x} \times v = 0$），得 $\int_V x \times \rho(\dot{v} - b)\,\mathrm{d} v = \int_{\partial V} x \times (\sigma n)\,\mathrm{d} a$。对右端第 $i$ 分量施用散度定理并代入 $\partial_{x_l}\sigma_{kl} = \rho(\dot{v}_k - b_k)$：

$$
\int_{\partial V} \varepsilon_{ijk} x_j \sigma_{kl} n_l\,\mathrm{d} a
    = \int_V \varepsilon_{ijk}\bigl(\delta_{jl}\sigma_{kl} + x_j \partial_{x_l}\sigma_{kl}\bigr)\,\mathrm{d} v
    = \int_V \varepsilon_{ijk}\sigma_{kj}\,\mathrm{d} v + \int_V \bigl[x \times \rho(\dot{v} - b)\bigr]_i\,\mathrm{d} v.
$$

  消去两端体积分并由 $V$ 任意性得 $\varepsilon_{ijk}\sigma_{kj} = 0$，即 $\sigma^\top = \sigma$。

  **(3)** 对任意物质子体 $U \subset \Omega$，由 Nanson 公式得 $\int_{\partial U_t} \sigma n\,\mathrm{d} a = \int_{\partial U} (\sigma \operatorname{cof} F) N\,\mathrm{d} A = \int_U \operatorname{Div}_X P\,\mathrm{d} V$；结合 $\rho\,\mathrm{d} v = \rho_0\,\mathrm{d} V$ 代入 (5.1) 即得参考构型动量方程。由 $\sigma = \sigma^\top$ 直接验证 $P F^\top = J\sigma = F P^\top$ 及 $S^\top = J F^{-1}\sigma^\top F^{-\top} = S$。 $\blacksquare$

若弹性体的力学响应由定义在 $\mathrm{GL}^+(3)$ 上的**储存能密度函数**（stored energy density）$W : \mathrm{GL}^+(3) \to {\mathbb{R}}$ 给出，使第一 Piola–Kirchhoff 应力满足 $P(F) = D W(F)$（分量 $P_{i\alpha} = \partial W/\partial F_{i\alpha}$），则称其为**超弹性材料**（hyperelastic material）。物理响应独立于空间观测者刚体运动的公理深刻限制了 $W$ 的函数形式。

> [!IMPORTANT] 定理 5.4（材质客观性与各向同性表示定理）
> 设超弹性势能 $W : \mathrm{GL}^+(3) \to {\mathbb{R}}$。
>
> 1. **材质客观性公理**（material frame-indifference）：在任意刚体观测变换 $\varphi \mapsto Q\varphi + c$（$Q \in \mathrm{SO}(3),\, c \in {\mathbb{R}}^3$）下能量不变，即 $W(Q F) = W(F)$（$\forall Q \in \mathrm{SO}(3),\, F \in \mathrm{GL}^+(3)$），当且仅当存在 $\widehat{W} : \operatorname{Sym}^+(3) \to {\mathbb{R}}$ 使 $W(F) = \widehat{W}(C) = \widehat{W}(F^\top F)$。
> 2. **各向同性表示**（Rivlin–Ericksen 定理）：若客观势能 $W$ 进一步满足**各向同性**（isotropy），即 $W(F Q) = W(F)$（$\forall Q \in \mathrm{SO}(3)$），则存在 $\widetilde{W} : (0, \infty)^3 \to {\mathbb{R}}$ 使 $W(F) = \widetilde{W}(I_1(C), I_2(C), I_3(C))$，其中三个**主不变量**（principal invariants）为
>
> $$
> I_1(C) \coloneqq \operatorname{tr} C = |F|^2, \qquad
>       I_2(C) \coloneqq \operatorname{tr}(\operatorname{cof} C) = |\operatorname{cof} F|^2, \qquad
>       I_3(C) \coloneqq \det C = (\det F)^2
> $$
>
>     （此处 $|A| \coloneqq \sqrt{\operatorname{tr}(A^\top A)}$ 为 Frobenius 范数）。

**证明.** **(1)** 充分性由 $(Q F)^\top(Q F) = F^\top F$ 显然。必要性：由极分解 $F = R U$（$R \in \mathrm{SO}(3),\, U = C^{1/2}$），取 $Q = R^\top$ 得 $W(F) = W(R^\top F) = W(C^{1/2}) \eqqcolon \widehat{W}(C)$。

  **(2)** 结合客观性与各向同性，对一切 $Q \in \mathrm{SO}(3)$ 有 $\widehat{W}(Q^\top C Q) = W(F Q) = W(F) = \widehat{W}(C)$。因 $C \in \operatorname{Sym}^+(3)$，存在 $Q_0 \in \mathrm{SO}(3)$ 使 $Q_0^\top C Q_0 = \operatorname{diag}(\lambda_1^2, \lambda_2^2, \lambda_3^2)$（$\lambda_k > 0$ 为 $F$ 的奇异值）。由于对角阵特征值的任意置换均可由某个 $\mathrm{SO}(3)$ 矩阵共轭实现（偶置换直接属 $\mathrm{SO}(3)$，单对换配合翻转某轴符号亦属 $\mathrm{SO}(3)$ 而不改对角元 $\lambda_k^2$），$\widehat{W}(C)$ 仅依赖于无序多重集 $\{\lambda_1^2, \lambda_2^2, \lambda_3^2\}$。而特征多项式 $\det(\mu I - C) = \mu^3 - I_1(C)\mu^2 + I_2(C)\mu - I_3(C)$ 的系数 $(I_1, I_2, I_3)$ 与该无序多重集一一对应，故 $W(F) = \widetilde{W}(I_1, I_2, I_3)$。 $\blacksquare$

#### 例 5.5（经典各向同性超弹性本构模型）

  记 $I_1 = |F|^2$、$I_2 = |\operatorname{cof} F|^2$、$J = \det F = \sqrt{I_3}$：

1. **Saint-Venant–Kirchhoff 模型**：$W_{\mathrm{SVK}}(F) \coloneqq \mu |E|^2 + \frac{\lambda}{2}(\operatorname{tr} E)^2$（$E = \frac{1}{2}(C - I)$）。它满足客观性与各向同性且在 $F = I$ 处还原线性 Hooke 律，但在 $J \to 0^+$ 时能量有限且丧失拟凸性，仅适用于小应变大转动情形。
2. **可压缩与不可压缩 Neo-Hookean 模型**：对 $\mu > 0, \lambda > 0$，可压缩势能

$$
W_{\mathrm{NH}}(F) \coloneqq \frac{\mu}{2}\bigl(|F|^2 - 3 - 2\ln J\bigr) + \frac{\lambda}{2}(\ln J)^2
$$

    满足 $P(I) = 0$ 与 $\lim_{J\to 0^+} W_{\mathrm{NH}}(F) = +\infty$，名义应力为 $P(F) = \mu(F - F^{-\top}) + \lambda(\ln J) F^{-\top}$。不可压缩约束 $J \equiv 1$ 下退化为 $W(F) = \frac{\mu}{2}(I_1 - 3)$，引入压力 Lagrange 乘子 $p$ 后得 $P = \mu F - p F^{-\top}$。
3. **Mooney–Rivlin 与 Ogden 模型**：$W_{\mathrm{MR}}(F) = c_1(I_1 - 3) + c_2(I_2 - 3) + \Gamma(J)$（$c_1, c_2 > 0$，$\Gamma$ 凸且 $\Gamma(0^+) = +\infty$）；更一般的 **Ogden 模型** 取 $W_{\mathrm{Og}}(F) = \sum_{k=1}^M a_k (\lambda_1^{\alpha_k} + \lambda_2^{\alpha_k} + \lambda_3^{\alpha_k}) + \sum_{l=1}^N b_l ((\lambda_1\lambda_2)^{\beta_l} + (\lambda_2\lambda_3)^{\beta_l} + (\lambda_3\lambda_1)^{\beta_l}) + \Gamma(J)$（$a_k, b_l > 0,\, \alpha_k, \beta_l \ge 1$），二者均为第 5.3 节多凸势能的典范。

## 5.2 线性弹性、Korn 不等式与弹性波

引入**位移场**（displacement field）$u(X) \coloneqq \varphi(X) - X$，则 $F = I + \nabla u$。在小位移梯度 $|\nabla u| \ll 1$ 下，Green–St.\ Venant 应变 $E = \frac{1}{2}(\nabla u + \nabla u^\top + \nabla u^\top \nabla u)$ 线性化为对称梯度，以下统一以 $x \in \Omega$ 记坐标。

> [!NOTE] 定义 5.6（无穷小应变、广义 Hooke 定律与 Navier–Lamé 算子）
> 对位移场 $u : \Omega \to {\mathbb{R}}^3$，定义**无穷小应变张量**（infinitesimal strain tensor）$e(u) \coloneqq \frac{1}{2}(\nabla u + \nabla u^\top)$ 与**无穷小旋转张量** $\omega(u) \coloneqq \frac{1}{2}(\nabla u - \nabla u^\top)$。
>
> 1. **广义 Hooke 定律**：本构关系为 $\sigma = \mathbb{C} : e(u)$（$\sigma_{ij} = \sum_{k,l}\mathbb{C}_{ijkl} e_{kl}(u)$），四阶**弹性张量** $\mathbb{C}$ 满足次对称性 $\mathbb{C}_{ijkl} = \mathbb{C}_{jikl} = \mathbb{C}_{ijlk}$、主对称性 $\mathbb{C}_{ijkl} = \mathbb{C}_{klij}$ 及一致正定性：存在 $\alpha_0 > 0$ 使 $\xi : \mathbb{C} : \xi \ge \alpha_0 |\xi|^2$（$\forall \xi \in \operatorname{Sym}(3)$）。
> 2. **各向同性与 Navier–Lamé 算子**：各向同性弹性张量由两个**Lamé 常数**（Lamé constants）$\lambda, \mu$ 确定，给出 $\sigma(u) = 2\mu\,e(u) + \lambda(\operatorname{div} u)\,I$。一致正定等价于 $\mu > 0$ 与体模量 $K \coloneqq \lambda + \frac{2}{3}\mu > 0$（亦等价于 Young 模量 $E \coloneqq \frac{\mu(3\lambda + 2\mu)}{\lambda + \mu} > 0$ 与 Poisson 比 $\nu \coloneqq \frac{\lambda}{2(\lambda + \mu)} \in (-1, \frac{1}{2})$）。静力平衡 $-\operatorname{div}\sigma(u) = f$ 展开为 **Navier–Lamé 方程**：
>
> $$
> -\mu\Delta u - (\lambda + \mu)\nabla(\operatorname{div} u) = f.
> $$

由于对称张量场 $e : \Omega \to \operatorname{Sym}(3)$ 具 $6$ 个独立分量而位移 $u : \Omega \to {\mathbb{R}}^3$ 仅 $3$ 个分量，给定 $e$ 须满足相容性条件方可积分还原位移场。

> [!IMPORTANT] 定理 5.7（Saint-Venant 相容性定理）
> 设 $\Omega \subset {\mathbb{R}}^3$ 为单连通开区域，$e \in C^2(\Omega; \operatorname{Sym}(3))$。则存在 $u \in C^3(\Omega; {\mathbb{R}}^3)$ 使 $e = e(u)$，当且仅当 $e$ 满足 **Saint-Venant 相容性条件**（Saint-Venant compatibility condition）
>
> $$
> \operatorname{inc}(e)_{mn} \coloneqq \sum_{i,j,k,l=1}^3 \varepsilon_{mik}\varepsilon_{njl}\,\partial_i\partial_j e_{kl} = 0
>     \qquad (m, n = 1, 2, 3),
> $$
>
>   等价于对一切 $i, j, k, l \in \{1, 2, 3\}$ 成立
>
> $$
> \partial_k\partial_l e_{ij} + \partial_i\partial_j e_{kl} - \partial_k\partial_j e_{il} - \partial_i\partial_l e_{kj} = 0. \tag{5.3}
> $$
>
>   此外，满足 $e(u) = 0$ 的位移场全体为六维**无穷小刚体位移空间** $\mathcal{R} \coloneqq \{a + b \times x : a, b \in {\mathbb{R}}^3\}$。

**证明.** 由 Levi-Civita 缩并恒等式 $\sum_m \varepsilon_{ikm}\varepsilon_{mpq} = \delta_{ip}\delta_{kq} - \delta_{iq}\delta_{kp}$，得

$$
\sum_{m,n=1}^3 \varepsilon_{ikm}\varepsilon_{jln}\operatorname{inc}(e)_{mn}
    = \partial_i\partial_j e_{kl} - \partial_i\partial_l e_{kj} - \partial_k\partial_j e_{il} + \partial_k\partial_l e_{ij},
$$

  反向缩并亦然，故 $\operatorname{inc}(e) = 0$ 与 (5.3) 等价。

  **必要性**：若 $e = e(u)$，由 $\partial_j u_i = e_{ij} + \omega_{ij}$ 直接计算混合导数得基本恒等式

$$
\partial_k \omega_{ij} = \partial_j e_{ik} - \partial_i e_{jk}, \qquad
    \partial_k\partial_j u_i = \partial_k e_{ij} + \partial_j e_{ik} - \partial_i e_{jk}. \tag{5.4}
$$

  由 $\partial_l\partial_k \omega_{ij} = \partial_k\partial_l \omega_{ij}$ 并调换 $j \leftrightarrow k$ 立得 (5.3)。若 $e \equiv 0$，则 (5.4) 推出 $\nabla\omega \equiv 0$，故 $\omega$ 为常反对称矩阵，对应 $b \in {\mathbb{R}}^3$ 使 $\omega x = b \times x$，积分 $\nabla u = \omega$ 即得 $u(x) = a + b \times x \in \mathcal{R}$。

  **充分性**：设 $e \in C^2(\Omega; \operatorname{Sym}(3))$ 满足 (5.3)。定义 $1$-形式 $\alpha_{ij} \coloneqq \sum_k (\partial_j e_{ik} - \partial_i e_{jk})\,\mathrm{d} x_k$，则 (5.3) 等价于 $\mathrm{d}\alpha_{ij} = 0$。因 $\Omega$ 单连通，存在 $\omega_{ij} \in C^2(\Omega)$ 使 $\mathrm{d}\omega_{ij} = \alpha_{ij}$ 且在基点 $x_0$ 处 $\omega_{ij}(x_0) = 0$，由 $\alpha_{ij} = -\alpha_{ji}$ 得 $\omega_{ij} = -\omega_{ji}$。再令 $\beta_i \coloneqq \sum_j (e_{ij} + \omega_{ij})\,\mathrm{d} x_j$，算得 $\partial_k(e_{ij} + \omega_{ij}) - \partial_j(e_{ik} + \omega_{ik}) = -\partial_i e_{jk} + \partial_i e_{kj} = 0$，即 $\mathrm{d}\beta_i = 0$。再次利用单连通性存在 $u_i \in C^3(\Omega)$ 使 $\partial_j u_i = e_{ij} + \omega_{ij}$，取对称部即得 $e(u) = e$。 $\blacksquare$

线性弹性弱形式中应变能仅控制对称梯度 $\|e(u)\|_{L^2}$，要将其提升至完整梯度 $\|\nabla u\|_{L^2}$ 需依赖负范数刻画（衔接卷三第 15 章 Sobolev 空间与对偶分布理论）。

> [!IMPORTANT] 引理 5.8（Lions 负范数刻画引理）
> 设 $\Omega \subset {\mathbb{R}}^3$ 为有界连通 Lipschitz 开区域。若分布 $v \in H^{-1}(\Omega)$ 满足 $\nabla v \in H^{-1}(\Omega; {\mathbb{R}}^3)$，则 $v \in L^2(\Omega)$，且存在仅依赖于 $\Omega$ 的常数 $C_L > 0$ 使 $\|v\|_{L^2(\Omega)} \le C_L(\|v\|_{H^{-1}(\Omega)} + \|\nabla v\|_{H^{-1}(\Omega; {\mathbb{R}}^3)})$。

> **注 5.9（Lions 引理的 Nečas 对偶背景）**：
  对 $v \in L^2(\Omega)$，上述估计即卷三第 15 章中基于 Bogovskii 散度右逆算子的 Nečas 负范数不等式；对一般 $v \in H^{-1}(\Omega)$，经局部边界平直化与磨光逼近可将先验估计提升为 $L^2$ 正则性断言。

> [!IMPORTANT] 定理 5.10（第一与第二 Korn 不等式及混合边值适定性）
> 设 $\Omega \subset {\mathbb{R}}^3$ 为有界连通 Lipschitz 开区域。
>
> 1. **第一 Korn 不等式**：对一切 $u \in H_0^1(\Omega; {\mathbb{R}}^3)$，有精确恒等式
>
> $$
> \|e(u)\|_{L^2(\Omega)}^2 = \frac{1}{2}\|\nabla u\|_{L^2(\Omega)}^2 + \frac{1}{2}\|\operatorname{div} u\|_{L^2(\Omega)}^2 \ge \frac{1}{2}\|\nabla u\|_{L^2(\Omega)}^2.
> $$
> 2. **第二 Korn 不等式**：存在常数 $C_K(\Omega) > 0$，使对一切 $u \in H^1(\Omega; {\mathbb{R}}^3)$ 成立
>
> $$
> \|u\|_{H^1(\Omega; {\mathbb{R}}^3)} \le C_K\bigl(\|u\|_{L^2(\Omega; {\mathbb{R}}^3)} + \|e(u)\|_{L^2(\Omega; {\mathbb{R}}^{3\times 3})}\bigr).
> $$
> 3. **混合边值强制性与弱解适定性**：若 $\Gamma_D \subset \partial\Omega$ 满足 $\mathcal{H}^2(\Gamma_D) > 0$，记 $V \coloneqq \{v \in H^1(\Omega; {\mathbb{R}}^3) : v|_{\Gamma_D} = 0\}$，则存在 $c_K > 0$ 使 $\|e(v)\|_{L^2(\Omega)} \ge c_K \|v\|_{H^1(\Omega)}$（$\forall v \in V$）。对一致正定 $\mathbb{C}$、体力 $f \in L^2(\Omega; {\mathbb{R}}^3)$ 与 $\Gamma_N \coloneqq \partial\Omega\setminus\Gamma_D$ 上面力 $g \in L^2(\Gamma_N; {\mathbb{R}}^3)$，弱问题
>
> $$
> \int_\Omega \bigl(\mathbb{C}:e(u)\bigr) : e(v)\,\mathrm{d} x
>       = \int_\Omega f\cdot v\,\mathrm{d} x + \int_{\Gamma_N} g\cdot v\,\mathrm{d} a \qquad (\forall v \in V)
> $$
>
>     存在唯一弱解 $u \in V$。

**证明.** **(1)** 先取 $u \in C_c^\infty(\Omega; {\mathbb{R}}^3)$，展开内积并作两次分部积分（边界项为零）：

$$
\int_\Omega |e(u)|^2\,\mathrm{d} x
    = \frac{1}{2}\|\nabla u\|_{L^2}^2 + \frac{1}{2}\int_\Omega \sum_{i,j}(\partial_j u_i)(\partial_i u_j)\,\mathrm{d} x
    = \frac{1}{2}\|\nabla u\|_{L^2}^2 + \frac{1}{2}\int_\Omega (\operatorname{div} u)^2\,\mathrm{d} x.
$$

  由 $C_c^\infty(\Omega; {\mathbb{R}}^3)$ 在 $H_0^1(\Omega; {\mathbb{R}}^3)$ 中稠密即证 (1)。

  **(2)** 记 Banach 空间 $E(\Omega) \coloneqq \{u \in L^2(\Omega; {\mathbb{R}}^3) : e(u) \in L^2(\Omega; {\mathbb{R}}^{3\times 3})\}$，配图范数 $\|u\|_E \coloneqq (\|u\|_{L^2}^2 + \|e(u)\|_{L^2}^2)^{1/2}$。对任意 $u \in E(\Omega)$，显然 $\partial_j u_i \in H^{-1}(\Omega)$；由分布形式的 (5.4)：

$$
\partial_k(\partial_j u_i) = \partial_k e_{ij}(u) + \partial_j e_{ik}(u) - \partial_i e_{jk}(u) \in H^{-1}(\Omega),
$$

  故 $\nabla(\partial_j u_i) \in H^{-1}(\Omega; {\mathbb{R}}^3)$。将引理 5.8 应用于 $v = \partial_j u_i$ 得 $\partial_j u_i \in L^2(\Omega)$，从而 $E(\Omega) = H^1(\Omega; {\mathbb{R}}^3)$。连续双射 $\iota : H^1(\Omega; {\mathbb{R}}^3) \to E(\Omega)$ 由 Banach 逆算子定理具连续逆，即得第二 Korn 不等式。

  **(3)** 用反证法证 $V$ 上存在 $c_K > 0$ 使 $\|v\|_{H^1} \le c_K^{-1}\|e(v)\|_{L^2}$。若不然，存在 $v_n \in V$ 满足 $\|v_n\|_{H^1} = 1$ 而 $\|e(v_n)\|_{L^2} \to 0$。由 Rellich–Kondrachov 紧嵌入（卷三第 15 章）抽子列使 $v_n \rightharpoonup v$ 于 $V$ 且 $v_n \to v$ 强收敛于 $L^2(\Omega; {\mathbb{R}}^3)$。由 (2) 得 $\|v_n - v_m\|_{H^1} \le C_K(\|v_n - v_m\|_{L^2} + \|e(v_n) - e(v_m)\|_{L^2}) \to 0$，故 $v_n \to v$ 强收敛于 $H^1$，从而 $\|v\|_{H^1} = 1$ 且 $e(v) = 0$。由分布形式的 (5.4) 知 $\nabla^2 v = 0$，因 $\Omega$ 连通故 $v(x) = a + b \times x \in \mathcal{R}$。又 $v|_{\Gamma_D} = 0$ 且 $\mathcal{H}^2(\Gamma_D) > 0$，$\Gamma_D$ 不含于任一直线，迫使 $a = b = 0$，与 $\|v\|_{H^1} = 1$ 矛盾。于是双线性形式 $a(u, v) \coloneqq \int_\Omega (\mathbb{C}:e(u)):e(v)\,\mathrm{d} x$ 在 $V$ 上连续且强制（$a(v, v) \ge \alpha_0 c_K^2 \|v\|_{H^1}^2$），右端泛函由迹定理连续，由 Lax–Milgram 定理即得弱解存在唯一。 $\blacksquare$

在动力学中，无外体力下均匀各向同性弹性体的运动方程可写为

$$
\rho \partial_t^2 u = \mu\Delta u + (\lambda + \mu)\nabla(\operatorname{div} u)
  = (\lambda + 2\mu)\nabla(\operatorname{div} u) - \mu\operatorname{curl}(\operatorname{curl} u). \tag{5.5}
$$

> [!IMPORTANT] 命题 5.11（P/S 弹性体波分解与 Rayleigh 表面波）
> 设均匀各向同性弹性体满足 $\rho > 0$、$\mu > 0$、$3\lambda + 2\mu > 0$。
>
> 1. **体波分解**：在全空间取适当衰减的 Helmholtz 分解 $u = \nabla\phi + \operatorname{curl}\psi$（$\operatorname{div}\psi = 0$），则 (5.5) 解耦为 $\partial_t^2\phi = c_P^2\Delta\phi$ 与 $\partial_t^2\psi = c_S^2\Delta\psi$，对应无旋纵波（**P 波**）与等容横波（**S 波**），波速与速比为
>
> $$
> c_P \coloneqq \sqrt{\frac{\lambda + 2\mu}{\rho}} > c_S \coloneqq \sqrt{\frac{\mu}{\rho}}, \qquad
>       \kappa \coloneqq \frac{c_S}{c_P} = \sqrt{\frac{1 - 2\nu}{2(1 - \nu)}} \in \Bigl(0, \frac{\sqrt{3}}{2}\Bigr).
> $$
> 2. **Rayleigh 表面波**：考虑半空间 $\{z \ge 0\}$，自由表面 $z = 0$ 上 $\sigma_{xz} = \sigma_{yz} = \sigma_{zz} = 0$。沿 $x$ 向以相速 $c \in (0, c_S)$ 传播且随 $z \to +\infty$ 指数衰减的平面极化表面波存在的充要条件是 $\xi \coloneqq c / c_S \in (0, 1)$ 满足 **Rayleigh 色散方程**
>
> $$
> \bigl(2 - \xi^2\bigr)^2 = 4\sqrt{1 - \xi^2}\sqrt{1 - \kappa^2 \xi^2}. \tag{5.6}
> $$
>
>     对一切物理允许的 $\kappa \in (0, \sqrt{3}/2)$，(5.6) 在 $(0, 1)$ 上存在唯一实根 $\xi_R(\kappa)$，故表面波无色散且 $0 < c_R < c_S < c_P$。

**证明.** **(1)** 将 $u = \nabla\phi + \operatorname{curl}\psi$ 代入 (5.5)，利用 $\operatorname{div}(\operatorname{curl}\psi) = 0$、$\operatorname{curl}(\nabla\phi) = 0$ 及 $-\operatorname{curl}(\operatorname{curl}(\operatorname{curl}\psi)) = \operatorname{curl}(\Delta\psi)$，得 $\nabla(\rho\partial_t^2\phi - (\lambda + 2\mu)\Delta\phi) + \operatorname{curl}(\rho\partial_t^2\psi - \mu\Delta\psi) = 0$，由全空间衰减条件下 Helmholtz 分解的唯一性，梯度项与旋度项分别为零。再用 $\operatorname{div}\psi=0$ 和衰减条件即得两波动方程。由 $3\lambda + 2\mu > 0$ 得 $\lambda + 2\mu > \frac{4}{3}\mu$，故 $\kappa^2 < \frac{3}{4}$。

  **(2)** 设波数 $k > 0$，取势函数 $\phi = A e^{-q_P z} e^{ik(x - ct)}$ 与 $\psi = (0, B e^{-q_S z} e^{ik(x - ct)}, 0)$，其中 $q_P \coloneqq k\sqrt{1 - c^2/c_P^2} > 0$、$q_S \coloneqq k\sqrt{1 - c^2/c_S^2} > 0$。于是 $u_x = \partial_x\phi - \partial_z\psi_y$、$u_z = \partial_z\phi + \partial_x\psi_y$，在 $z = 0$ 处算得

$$
\begin{aligned}
\sigma_{xz}\big|_{z=0} &= \mu\bigl[-2 i k q_P A - (k^2 + q_S^2) B\bigr] e^{ik(x-ct)}, \\
    \sigma_{zz}\big|_{z=0} &= \mu\bigl[(k^2 + q_S^2) A - 2 i k q_S B\bigr] e^{ik(x-ct)},
\end{aligned}
$$

  其中用到了 $(\lambda + 2\mu)(q_P^2 - k^2) + 2\mu k^2 = -\rho c^2 k^2 + 2\mu k^2 = \mu(k^2 + q_S^2)$。非零解存在的充要条件为行列式 $(k^2 + q_S^2)^2 - 4 k^2 q_P q_S = 0$，同除以 $k^4$ 即得无色散方程 (5.6)。令 $s \coloneqq \xi^2 \in (0, 1)$，两端为正，平方并消去因子 $s > 0$ 后等价于三次方程 $P(s) \coloneqq s^3 - 8 s^2 + (24 - 16\kappa^2) s - 16(1 - \kappa^2) = 0$。由 $P(0) = -16(1 - \kappa^2) < 0$、$P(1) = 1 > 0$ 知 $(0, 1)$ 内至少有一根 $s_1$；又 $P''(s) = 6s - 16 < 0$ 在 $[0, 1]$ 上恒成立，故 $P$ 在 $[0, 1]$ 上严格凹。对任意 $s = (1-\theta)s_1 + \theta\cdot 1 \in (s_1, 1)$，严格凹性给出 $P(s) > (1-\theta)P(s_1) + \theta P(1) = \theta > 0$，故根 $s_R \in (0, 1)$ 唯一。 $\blacksquare$

#### 例 5.12（二维平面弯曲悬臂梁与 Airy 应力函数）

  对二维矩形梁 $\Omega = (0, L) \times (-H/2, H/2)$（截面惯性矩 $I = H^3/12$），无体力平衡 $\operatorname{div}\sigma = 0$ 可由 **Airy 应力函数** $\Phi$ 参数化为 $\sigma_{xx} = \partial_y^2\Phi$、$\sigma_{yy} = \partial_x^2\Phi$、$\sigma_{xy} = -\partial_x\partial_y\Phi$，相容性条件化为 $\Delta^2\Phi = 0$。

1. **纯弯曲精确解**：取 $\Phi(x, y) = -\frac{M_0}{6I} y^3$ 得 $\sigma_{xx} = -\frac{M_0}{I} y$、$\sigma_{yy} = \sigma_{xy} = 0$。平面应力下配约束 $u_x(0, y) = 0, u_y(0, 0) = 0$，精确位移为 $u_x = -\frac{M_0}{EI} x y$、$u_y = \frac{M_0}{2EI}(x^2 + \nu y^2)$，自由端挠度 $v_{\mathrm{exact}} = \frac{M_0 L^2}{2EI}$。
2. **端部剪力悬臂梁**：右端施加总竖向剪力 $P_{\mathrm{tot}}$、左端固支时，平面应变 Euler–Bernoulli 挠度为 $w_{\mathrm{EB}} = \frac{P_{\mathrm{tot}} L^3}{3 E_{\mathrm{eff}} I}$（$E_{\mathrm{eff}} = \frac{E}{1-\nu^2}$）；计入剪切修正（$\kappa_s = 5/6$）的 Timoshenko 挠度为 $w_{\mathrm{Timo}} = w_{\mathrm{EB}} + \frac{P_{\mathrm{tot}} L}{\kappa_s \mu H}$，供第 5.4 节数值对照。

## 5.3 非线性弹性：拟凸性、Ball 多凸性与微结构

回到三维有限形变超弹性问题：在容许形变类 $\mathcal{A}$ 中极小化总势能泛函

$$
I(\varphi) \coloneqq \int_\Omega W\bigl(\nabla\varphi(X)\bigr)\,\mathrm{d} X - \int_\Omega f_0(X)\cdot\varphi(X)\,\mathrm{d} X, \tag{5.7}
$$

其中 $W : {\mathbb{R}}^{3\times 3} \to {\mathbb{R}} \cup \{+\infty\}$ 在 $\det F \le 0$ 时取 $+\infty$，且满足自穿透禁则

$$
\lim_{\det F \to 0^+} W(F) = +\infty. \tag{5.8}
$$

与卷三第 16 章的经典标量凸变分不同，三维非线性弹性的物理公理排斥经典凸性，必须转向广义凸性谱系。

> [!NOTE] 定义 5.13（多凸性、拟凸性与秩一凸性）
> 设 $W : {\mathbb{R}}^{m\times n} \to {\mathbb{R}} \cup \{+\infty\}$ 为 Borel 可测函数（三维弹性取 $m = n = 3$）。
>
> 1. **多凸性**（polyconvexity，$m = n = 3$）：存在凸函数 $g : {\mathbb{R}}^{3\times 3} \times {\mathbb{R}}^{3\times 3} \times {\mathbb{R}} \to {\mathbb{R}} \cup \{+\infty\}$，使 $W(F) = g(F,\, \operatorname{cof} F,\, \det F)$（$\forall F \in {\mathbb{R}}^{3\times 3}$）。
> 2. **拟凸性**（quasiconvexity）：若 $W$ 局部有界（或下半连续），且对任意 $F_0 \in {\mathbb{R}}^{m\times n}$、有界开集 $D \subset {\mathbb{R}}^n$ 及 $\psi \in C_c^\infty(D; {\mathbb{R}}^m)$，成立 Morrey 积分不等式
>
> $$
> \frac{1}{|D|}\int_D W\bigl(F_0 + \nabla\psi(X)\bigr)\,\mathrm{d} X \ge W(F_0).
> $$
> 3. **秩一凸性**（rank-one convexity）：对任意 $F \in {\mathbb{R}}^{m\times n}$ 与秩一矩阵 $a \otimes b$（$a \in {\mathbb{R}}^m, b \in {\mathbb{R}}^n$），$t \mapsto W(F + t\,a\otimes b)$ 为凸函数。当 $W \in C^2$ 时等价于 **Legendre–Hadamard 椭圆性条件**：$\sum_{i,j,\alpha,\beta}\frac{\partial^2 W(F)}{\partial F_{i\alpha}\partial F_{j\beta}} a_i b_\alpha a_j b_\beta \ge 0$。

> [!IMPORTANT] 定理 5.14（广义凸性蕴含链与经典凸性的失效）
> 1. **严格蕴含链**：对有限值连续函数 $W : {\mathbb{R}}^{3\times 3} \to {\mathbb{R}}$，恒有
>
> $$
> \text{凸性} \implies \text{多凸性} \implies \text{拟凸性} \implies \text{秩一凸性},
> $$
>
>     且当 $m \ge 3, n \ge 2$ 时三个逆命题均严格不成立。
> 2. **经典凸性的失效**：不存在同时满足材质客观性 $W(Q F) = W(F)$（$\forall Q \in \mathrm{SO}(3)$）与体积坍缩禁则 (5.8) 的凸函数 $W : {\mathbb{R}}^{3\times 3} \to {\mathbb{R}} \cup \{+\infty\}$（除非 $W \equiv +\infty$）；此外，在凸的容许类上，凸总势能的极小元若不唯一，则其间整条线段也由极小元组成。

**证明.** **(1)** “凸 $\implies$ 多凸”取 $g(F, H, \delta) \coloneqq W(F)$ 即得。“多凸 $\implies$ 拟凸”：对有限值凸函数 $g$，在 $M_0 \coloneqq (F_0, \operatorname{cof} F_0, \det F_0)$ 处取支撑仿射泛函 $L$ 使 $g(M) \ge g(M_0) + \langle L, M - M_0\rangle$。记 $M(X) \coloneqq (F_0 + \nabla\psi, \operatorname{cof}(F_0 + \nabla\psi), \det(F_0 + \nabla\psi))$（$\psi \in C_c^\infty(D; {\mathbb{R}}^3)$），由引理 5.15(1) 的零拉格朗日量性质知 $\frac{1}{|D|}\int_D M\,\mathrm{d} X = M_0$，积分即得 $\frac{1}{|D|}\int_D W(F_0 + \nabla\psi)\,\mathrm{d} X \ge W(F_0)$。

  “拟凸 $\implies$ 秩一凸”：固定 $F$、$a, b$（$|b| = 1$）与 $\theta \in (0, 1)$，记 $F_1 \coloneqq F + (1-\theta)a\otimes b$、$F_2 \coloneqq F - \theta a\otimes b$，故 $F = \theta F_1 + (1-\theta)F_2$。在单位立方体 $D$ 上取沿 $b$ 方向周期 $\varepsilon$ 的一维锯齿函数 $s_\varepsilon(X\cdot b)$（导数在体积比 $\theta$ 与 $1-\theta$ 的层内分别取 $1-\theta$ 与 $-\theta$，$|s_\varepsilon| \le \varepsilon$），乘以边界截断 $\eta_\delta \in C_c^\infty(D; [0, 1])$（距 $\partial D$ 大于 $\delta$ 处恒为 $1$），令 $\psi_{\varepsilon,\delta} \coloneqq \eta_\delta s_\varepsilon(X\cdot b) a$。先令 $\varepsilon \to 0^+$ 再令 $\delta \to 0^+$，误差梯度 $s_\varepsilon a\otimes\nabla\eta_\delta = O(\varepsilon/\delta) \to 0$，对锯齿函数先磨光再取极限以应用拟凸性。由内层的周期平均与边界层的 $O(\delta)$ 积分界得 $W(F) \le \theta W(F_1) + (1-\theta) W(F_2)$。

  逆命题不成立：$\det F$ 多凸而非凸；Alibert–Dacorogna–Marcellini 型多项式给出拟凸而非多凸之例；当 $m \ge 3, n \ge 2$ 时，Šverák 在三维子空间 $L \coloneqq \{\bigl(\begin{smallmatrix} r & 0 \\ 0 & s \\ t & t \end{smallmatrix}\bigr) : r, s, t \in {\mathbb{R}}\} \subset {\mathbb{R}}^{3\times 2}$ 上取三次型 $g_0(r, s, t) \coloneqq -r s t$（因 $L$ 中任意秩一矩阵至少有两个参数为零，故 $g_0$ 沿 $L$ 中秩一方向仿射），构造四次多项式 $W(F) = g_0(P_L F) + \varepsilon(|F|^2 + |F|^4) + k|F - P_L F|^2$，对适当 $\varepsilon \ll 1 \ll k$ 证明其全局秩一凸，但在周期映射 $\psi(x_1, x_2) = \frac{1}{2\pi}(\sin 2\pi x_1, \sin 2\pi x_2, \sin 2\pi(x_1 + x_2))$ 上 $\int_{[0,1]^2} g_0(\nabla\psi)\,\mathrm{d} x = -\frac{1}{4} < 0$，破坏拟凸性。

  **(2)** 若 $W$ 凸且客观并在某 $F_0 \in \mathrm{GL}^+(3)$ 处有限，取 $Q_\pi \coloneqq \operatorname{diag}(-1, -1, 1) \in \mathrm{SO}(3)$。沿线段 $F_t \coloneqq (1-t)F_0 + t Q_\pi F_0 = \operatorname{diag}(1-2t, 1-2t, 1) F_0$（$t \in [0, \frac{1}{2})$），当 $t \to \frac{1}{2}^-$ 时 $\det F_t = (1-2t)^2 \det F_0 \to 0^+$，由 (5.8) 得 $W(F_t) \to +\infty$，与凸性和客观性给出的 $W(F_t) \le (1-t)W(F_0) + t W(Q_\pi F_0) = W(F_0) < +\infty$ 矛盾。 $\blacksquare$

由于直接检验拟凸性极其困难，Ball 用可验证的多凸性建立三维有限弹性存在性理论，其关键在于余因子与行列式的**零拉格朗日量**（null Lagrangian）弱连续性。

> [!IMPORTANT] 引理 5.15（零拉格朗日量与余因子、行列式的弱连续性）
> 设 $\Omega \subset {\mathbb{R}}^3$ 为有界开区域。
>
> 1. **散度表示**：对 $\varphi \in C^2(\Omega; {\mathbb{R}}^3)$ 与 $F = \nabla\varphi$，有物质散度表示
>
> $$
> \begin{aligned}
> (\operatorname{cof} F)_{i\alpha}
>       &= \frac{1}{2}\sum_{j,k,\beta,\gamma}\partial_\beta\bigl(\varepsilon_{ijk}\varepsilon_{\alpha\beta\gamma}\,\varphi_j\,\partial_\gamma\varphi_k\bigr), \\
>       \det F &= \frac{1}{3}\operatorname{Div}_X\bigl((\operatorname{cof} F)^\top \varphi\bigr)
>       = \operatorname{Div}_X\bigl(\varphi_1 (\operatorname{cof} F)_{1\cdot}\bigr).
> \end{aligned}
> $$
>
>     故在形变光滑至边界时，$\int_\Omega \operatorname{cof}(\nabla\varphi)\,\mathrm{d} X$ 与 $\int_\Omega \det(\nabla\varphi)\,\mathrm{d} X$ 仅依赖于 $\varphi|_{\partial\Omega}$。
> 2. **弱连续性**：设 $p \ge 2$，序列 $\varphi_m \rightharpoonup \varphi$ 于 $W^{1,p}(\Omega; {\mathbb{R}}^3)$。若 $\operatorname{cof}\nabla\varphi_m \rightharpoonup H$ 于 $L^q(\Omega; {\mathbb{R}}^{3\times 3})$（$q \ge \frac{p}{p-1}$ 且 $q \ge \frac{3}{2}$），且 $\det\nabla\varphi_m \rightharpoonup \delta$ 于 $L^r(\Omega)$（$r > 1$），则 $H = \operatorname{cof}\nabla\varphi$ 且 $\delta = \det\nabla\varphi$ a.e. 于 $\Omega$。

**证明.** **(1)** 展开散度后，二阶导数项因对称性与反对称性缩并为零，余下即 $(\operatorname{cof} F)_{i\alpha}$；结合 Piola 恒等式（命题 5.2(3)）即得 $\det F$ 的散度表示。

  **(2)** 回调卷三第 20 章的 div–curl 补偿紧性引理：每个 $2\times 2$ 余因子子式均可表为无旋场与无散场的内积，如 $\partial_2\varphi_{m,2}\partial_3\varphi_{m,3} - \partial_3\varphi_{m,2}\partial_2\varphi_{m,3} = u_m \cdot w_m$，其中 $u_m \coloneqq \nabla\varphi_{m,2}$ 满足 $\operatorname{curl}_X u_m = 0$、$w_m \coloneqq (0, \partial_3\varphi_{m,3}, -\partial_2\varphi_{m,3})$ 满足 $\operatorname{div}_X w_m = 0$。当 $p > 2$ 时由 div–curl 引理即得 $u_m\cdot w_m \to u\cdot w$ 于 $\mathcal{D}'(\Omega)$（当 $p = 2$ 时，由 Rellich–Kondrachov 紧嵌入 $\varphi_m \to \varphi$ 强收敛于 $L^2_{\mathrm{loc}}(\Omega)$，结合 (1) 的散度分部积分同样得 $\operatorname{cof}\nabla\varphi_m \to \operatorname{cof}\nabla\varphi$ 于 $\mathcal{D}'(\Omega)$），由分布极限唯一性知 $H = \operatorname{cof}\nabla\varphi$。

  对行列式，取无旋场 $U_m \coloneqq \nabla\varphi_{m,1}$ 与无散场 $W_m \coloneqq (\operatorname{cof}\nabla\varphi_m)_{1\cdot}$（由 Piola 恒等式分布无散）。因 $q\ge p/(p-1)$，有 $q'\le p$，故局部紧嵌入给出 $\varphi_{m,1} \to \varphi_1$ 强收敛于 $L^{q'}_{\mathrm{loc}}(\Omega)$。对任意 $\eta \in C_c^\infty(\Omega)$，以 $\eta\varphi_{m,1}\in W^{1,q'}_0(\Omega)$ 测试 $W_m$ 的无散条件并分部积分：

$$
\int_\Omega (\det\nabla\varphi_m)\,\eta\,\mathrm{d} X
    = -\int_\Omega \varphi_{m,1}\,(\operatorname{cof}\nabla\varphi_m)_{1\cdot}\cdot\nabla\eta\,\mathrm{d} X
    \longrightarrow \int_\Omega (\det\nabla\varphi)\,\eta\,\mathrm{d} X.
$$

  由分布极限唯一性即得 $\delta = \det\nabla\varphi$ a.e.。 $\blacksquare$

> [!IMPORTANT] 定理 5.16（Ball 非线性弹性极小元存在性定理）
> 设 $\Omega \subset {\mathbb{R}}^3$ 为有界连通 Lipschitz 区域，$\Gamma_D \subset \partial\Omega$ 满足 $\mathcal{H}^2(\Gamma_D) > 0$，$\varphi_0 \in W^{1,p}(\Omega; {\mathbb{R}}^3)$，$f_0 \in L^{p'}(\Omega; {\mathbb{R}}^3)$。设 $W : {\mathbb{R}}^{3\times 3} \to [0, +\infty]$ 满足：
>
> 1. **多凸与奇异禁则**：$W(F) = g(F, \operatorname{cof} F, \det F)$，其中 $g : {\mathbb{R}}^{3\times 3}\times{\mathbb{R}}^{3\times 3}\times(0, \infty) \to [0, \infty)$ 连续凸，$\det F \le 0$ 时 $W(F) = +\infty$，且 $\lim_{\delta \to 0^+} g(F, H, \delta) = +\infty$；
> 2. **强制增长**：存在 $c_1 > 0, c_2 \in {\mathbb{R}}$ 与 $p \ge 2$、$q \ge \max(\frac{p}{p-1}, \frac{3}{2})$、$r > 1$，使 $W(F) \ge c_1(|F|^p + |\operatorname{cof} F|^q + (\det F)^r) - c_2$（$\forall F \in \mathrm{GL}^+(3)$）。
>
>   记 $\mathcal{A} \coloneqq \{\varphi \in W^{1,p}(\Omega; {\mathbb{R}}^3) : \operatorname{cof}\nabla\varphi \in L^q,\, \det\nabla\varphi \in L^r,\, \det\nabla\varphi > 0\text{ a.e.},\, \varphi|_{\Gamma_D} = \varphi_0|_{\Gamma_D}\}$。若 $\inf_{\mathcal{A}} I < +\infty$，则总势能 (5.7) 在 $\mathcal{A}$ 上至少存在一个全局极小元 $\varphi^* \in \mathcal{A}$。

**证明.** 记 $m_0 \coloneqq \inf_{\mathcal{A}} I < +\infty$，取极小化序列 $\{\varphi_m\} \subset \mathcal{A}$ 使 $I(\varphi_m) \to m_0$。因 $\mathcal{H}^2(\Gamma_D) > 0$，由 Poincaré–Friedrichs 不等式与 Young 不等式控制外力项 $|\int_\Omega f_0\cdot\varphi_m\,\mathrm{d} X| \le \varepsilon\|\nabla\varphi_m\|_{L^p}^p + C_\varepsilon$，结合强制增长 (2) 得 $\sup_m(\|\varphi_m\|_{W^{1,p}} + \|\operatorname{cof}\nabla\varphi_m\|_{L^q} + \|\det\nabla\varphi_m\|_{L^r}) < +\infty$，故 $m_0 > -\infty$。由自反空间弱紧性抽子列使 $\varphi_m \rightharpoonup \varphi^*$ 于 $W^{1,p}$、$\operatorname{cof}\nabla\varphi_m \rightharpoonup H$ 于 $L^q$、$\det\nabla\varphi_m \rightharpoonup \delta$ 于 $L^r$。迹算子弱连续性保证 $\varphi^*|_{\Gamma_D} = \varphi_0|_{\Gamma_D}$，引理 5.15(2) 保证 $H = \operatorname{cof}\nabla\varphi^*$ 与 $\delta = \det\nabla\varphi^*$ a.e.。

  将 $g$ 在 $\delta \le 0$ 时延拓为 $+\infty$，得 ${\mathbb{R}}^{19}$ 上非负下半连续凸函数。对弱收敛序列 $(\nabla\varphi_m, \operatorname{cof}\nabla\varphi_m, \det\nabla\varphi_m)$ 施用 Mazur 引理转化为凸组合强收敛，再由 Fatou 引理及 $g$ 的凸性与下半连续性得 $\int_\Omega g(\nabla\varphi^*, \operatorname{cof}\nabla\varphi^*, \det\nabla\varphi^*)\,\mathrm{d} X \le \liminf_{m\to\infty}\int_\Omega W(\nabla\varphi_m)\,\mathrm{d} X$。结合外力项弱连续性得 $I(\varphi^*) \le m_0 < +\infty$，由此 $g < +\infty$ a.e. 推出 $\det\nabla\varphi^* > 0$ a.e.，故 $\varphi^* \in \mathcal{A}$ 为极小元。 $\blacksquare$

当晶体发生固态相变（如形状记忆合金的奥氏体—马氏体转变）时，势能具多个旋转不变势井，可能丧失拟凸性，极小化序列可能失去强收敛性并形成精细空间振荡微结构。

#### 例 5.17（马氏体相变双井势与 Young 测度层状微结构）

  设两马氏体变体 $U_1, U_2 \in \operatorname{Sym}^+(3)$，设 $f_0=0$，客观双井势能 $W \ge 0$ 在 $\mathrm{GL}^+(3)$ 上连续且满足 $W(F) = 0 \iff F \in K \coloneqq \mathrm{SO}(3) U_1 \cup \mathrm{SO}(3) U_2$。

1. **Hadamard 秩一相容条件**：两块常梯度 $A \in \mathrm{SO}(3) U_1$ 与 $B \in \mathrm{SO}(3) U_2$ 的晶体沿法向 $n \in \mathbb{S}^2$ 的平坦孪晶面连续拼接，当且仅当存在 $a \in {\mathbb{R}}^3\setminus\{0\}$ 使 $B - A = a \otimes n$（即 $Q U_2 - U_1 = a \otimes n$，$Q \in \mathrm{SO}(3)$）。
2. **层片微结构与 Young 测度**：取宏观仿射边界 $F_\theta \coloneqq \theta A + (1-\theta) B \notin K$（$\theta \in (0, 1)$）。若 $C^1$ 形变能量为零，则连续梯度只能落在一个势井，由几何刚性（对参考坐标作线性变换后用定理 5.18）必为常矩阵，与边界条件矛盾。另一方面，取周期为 $1$ 的锯齿函数 $s$，其导数以比例 $\theta,1-\theta$ 分别取 $\theta-1,\theta$。层片序列 $\varphi_k(X) = F_\theta X + \frac{1}{k} s(k X\cdot n) a$（在厚 $k^{-1/2}$ 的边界层截断振荡项，另将折角在每周期内占比趋零的区间上磨光）满足 $\varphi_k \rightharpoonup F_\theta X$ 且 $I(\varphi_k) \to 0$，故下确界 $0$ 在 $C^1$ 形变中不可达。振荡梯度分布由参数化概率测度——**Young 测度**（Young measure）$\nu_X = \theta\delta_A + (1-\theta)\delta_B$ 刻画：对一切连续函数 $\Psi$ 有 $\Psi(\nabla\varphi_k) \stackrel{*}{\rightharpoonup} \theta\Psi(A) + (1-\theta)\Psi(B)$，而宏观梯度正是其重心 $\bar{\nu}_X = F_\theta$。

三维非线性弹性在薄板 $\Omega_h \coloneqq S \times (-h/2, h/2)$（$S \subset {\mathbb{R}}^2$ 为有界光滑中面，$h \ll 1$）厚度趋零极限下的二维板壳降维，可借助定量几何刚性定理与 $\Gamma$-收敛（衔接卷三第 20 章）加以严格刻画。

> [!IMPORTANT] 定理 5.18（Friesecke–James–Müller 几何刚性定理与薄板 $\Gamma$-收敛降维）
> 1. **定量几何刚性**：设 $\Omega \subset {\mathbb{R}}^n$（$n \ge 2$）为有界连通 Lipschitz 区域。则存在常数 $C(\Omega) > 0$，使对任意 $\varphi \in H^1(\Omega; {\mathbb{R}}^n)$，存在常旋转 $R \in \mathrm{SO}(n)$ 满足
>
> $$
> \|\nabla\varphi - R\|_{L^2(\Omega)} \le C(\Omega)\,\bigl\|\dist\bigl(\nabla\varphi,\, \mathrm{SO}(n)\bigr)\bigr\|_{L^2(\Omega)}. \tag{5.9}
> $$
> 2. **薄板弹性标度层级**：设 $W$ 客观，在 $\mathrm{SO}(3)$ 的邻域内为 $C^2$，在 $\mathrm{SO}(3)$ 上为零，且对所有 $F$ 满足 $W(F) \ge c\,\dist^2(F, \mathrm{SO}(3))$（$c>0$），令 $Q_3(G) \coloneqq D^2 W(I)[G, G]$，并沿厚度放松法向应力定义二维约化二次型 $Q_2(G') \coloneqq \min_{a \in {\mathbb{R}}^3} Q_3(G' + a \otimes e_3 + e_3 \otimes a)$（将 $G' \in \operatorname{Sym}(2)$ 嵌入 ${\mathbb{R}}^{3\times 3}$ 左上角）。考察单位面积势能 $E^h(\varphi) \coloneqq \frac{1}{h}\int_{\Omega_h} W(\nabla\varphi)\,\mathrm{d} X \sim h^\beta$（$h \to 0^+$）：
>
> - **膜理论（$\beta = 0$）**：此处采用无行列式禁则的情形，假设 $W$ 在全空间连续且 $W(F)\le C(1+|F|^2)$。则 $E^h$ $\Gamma$-收敛至 $\int_S Q_{\mathrm{qc}} W_0(\nabla' y)\,\mathrm{d} x'$，其中 $W_0(F') \coloneqq \min_{b\in{\mathbb{R}}^3} W(F' \mid b)$，$Q_{\mathrm{qc}}$ 为拟凸包（反映薄膜受压起皱）。
> - **Kirchhoff 弯曲板（$\beta = 2$）**：$h^{-2} E^h$ $\Gamma$-收敛至 $W^{2,2}$ 等距浸入（$(\nabla' y)^\top \nabla' y = I_2$）上的纯弯曲能量 $\frac{1}{24}\int_S Q_2(\mathrm{II}_y)\,\mathrm{d} x'$（$\mathrm{II}_y$ 为第二基本形式）。
> - **Föppl–von Kármán 板（$\beta = 4$）**：记面内位移 $u^h \sim h^2$、横向挠度 $v^h \sim h$，则 $h^{-4} E^h$ $\Gamma$-收敛至 **Föppl–von Kármán 泛函**：
>
> $$
> I_{\mathrm{FvK}}(u, v) = \frac{1}{2}\int_S Q_2\Bigl(e'(u) + \frac{1}{2}\nabla' v \otimes \nabla' v\Bigr)\,\mathrm{d} x'
>         + \frac{1}{24}\int_S Q_2\bigl(\nabla'^2 v\bigr)\,\mathrm{d} x'.
> $$

> **注 5.19（几何刚性与 Korn 不等式及降维机制的对应）**：
  在 (5.9) 中取 $\varphi_\varepsilon(X) = X + \varepsilon u(X)$ 并令 $\varepsilon \to 0^+$，由 $\dist(I + \varepsilon\nabla u, \mathrm{SO}(n)) = \varepsilon |e(u)| + O(\varepsilon^2)$ （先取光滑 $u$）与 $\|R_\varepsilon-I\|=O(\varepsilon)$（故沿子列 $(R_\varepsilon-I)/\varepsilon\to A\in{\mathfrak{so}}(n)$），(5.9) 恰好线性化为 Korn 不等式 $\inf_{A \in {\mathfrak{so}}(n)} \|\nabla u - A\|_{L^2} \le C(\Omega)\|e(u)\|_{L^2}$。在薄板 $\Omega_h$ 降维中，于边长 $h$ 的局部分块上施用与尺度无关的刚性估计 (5.9)，可将 $\nabla\varphi^h$ 逼近为光滑旋转场 $R^h(x') \in \mathrm{SO}(3)$ 且满足 $\|\nabla' R^h\|_{L^2(S)} \le C h^{-1} (E^h)^{1/2}$：$\beta = 2$ 时 $R^h$ 有界于 $H^1(S)$ 导出非线性弯曲理论；$\beta = 4$ 时 $R^h$ 距常旋转偏差为 $O(h)$，其一阶反对称部对应 $\nabla' v$，二阶对称项 $-\frac{1}{2}\nabla' v\otimes\nabla' v$ 精确生成 Föppl–von Kármán 耦合膜应变。

## 5.4 数值实验与计算弹性力学

在有限元离散中，二维平面应变（$u_3 \equiv 0$）线性弹性用 Voigt 记号排为 $\mathbf{e}(u) \coloneqq (\partial_x u_x, \partial_y u_y, \partial_y u_x + \partial_x u_y)^\top$ 与 $\mathbf{s}(u) \coloneqq (\sigma_{xx}, \sigma_{yy}, \sigma_{xy})^\top = D \mathbf{e}(u)$，其中

$$
D = \begin{pmatrix} \lambda + 2\mu & \lambda & 0 \\ \lambda & \lambda + 2\mu & 0 \\ 0 & 0 & \mu \end{pmatrix}.
$$

在分片线性 P1 有限元空间 $V_h \subset V$ 上，单元刚度矩阵 $K_e = |T_e|\, B_e^\top D B_e$ 经组装与 Dirichlet 约束后由 Korn 不等式保证对称正定。对二维可压缩 Neo-Hookean 超弹性势能 $W(F) = \frac{\mu}{2}(|F|^2 - 2 - 2\ln J) + \frac{\lambda}{2}(\ln J)^2$，全拉格朗日变分残量 $\int_\Omega P(I + \nabla u):\nabla v\,\mathrm{d} X = \ell(v)$ 用荷载增量 Newton–Raphson 求解；利用 $\frac{\partial (F^{-\top})_{ij}}{\partial F_{kl}} = -(F^{-\top})_{il}(F^{-\top})_{kj}$，解析四阶切线模量为

$$
\mathbb{A}_{ijkl}(F) \coloneqq \frac{\partial P_{ij}}{\partial F_{kl}}
  = \mu\delta_{ik}\delta_{jl} + \lambda (F^{-\top})_{ij}(F^{-\top})_{kl}
  + (\mu - \lambda\ln J)(F^{-\top})_{il}(F^{-\top})_{kj},
$$

迭代全程须监测局部非穿透条件 $\det F > 0$。

### 平面应变 P1 有限元悬臂梁与 Neo-Hookean 大形变求解器

下面的独立 Python 脚本完成两项数值验证：(1) 组装二维平面应变 P1 有限元求解悬臂梁挠度，核对例 5.12 的 Timoshenko 梁解析解与支反力平衡；(2) 用解析四阶切线模量（经中心差分校核）构建可压缩 Neo-Hookean 超弹性 Newton–Raphson 大形变求解器，全程监测 $\min\det F > 0$ 并验证残量低于 $10^{-11}$。

```python
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

def rect_tri_mesh(L, H, nx, ny):
    xs = np.linspace(0.0, L, nx + 1)
    ys = np.linspace(0.0, H, ny + 1)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel()])
    tris = []
    for i in range(nx):
        for j in range(ny):
            a, b = i * (ny + 1) + j, (i + 1) * (ny + 1) + j
            pair = ([[a, b, b + 1], [a, b + 1, a + 1]] if (i + j) % 2 == 0
                    else [[a, b, a + 1], [b, b + 1, a + 1]])
            tris.extend(pair)
    return pts, np.asarray(tris, dtype=int)

def tri_grad_area(xy):
    x1, y1, x2, y2, x3, y3 = xy.ravel()
    a2 = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    g = np.array([[y2 - y3, x3 - x2], [y3 - y1, x1 - x3],
                  [y1 - y2, x2 - x1]]) / a2
    return g, 0.5 * a2

def assemble(n_dof, blocks):
    rs = np.concatenate([np.repeat(d, len(d)) for d, _ in blocks])
    cs = np.concatenate([np.tile(d, len(d)) for d, _ in blocks])
    vs = np.concatenate([Ke.ravel() for _, Ke in blocks])
    return coo_matrix((vs, (rs, cs)), shape=(n_dof, n_dof)).tocsc()

def solve_cantilever_p1(L=4.0, H=1.0, nx=32, ny=8, E=1e3, nu=0.3):
    pts, tris = rect_tri_mesh(L, H, nx, ny)
    n_dof, P_tot = 2 * len(pts), -1.0
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    D = np.array([[lam + 2 * mu, lam, 0.0],
                  [lam, lam + 2 * mu, 0.0], [0.0, 0.0, mu]])
    blocks = []
    for tri in tris:
        g, area = tri_grad_area(pts[tri])
        B = np.zeros((3, 6))
        B[0, 0::2], B[1, 1::2] = g[:, 0], g[:, 1]
        B[2, 0::2], B[2, 1::2] = g[:, 1], g[:, 0]
        d = np.array([2 * n + k for n in tri for k in (0, 1)])
        blocks.append((d, area * (B.T @ D @ B)))
    K = assemble(n_dof, blocks)
    # 右端均匀分布切向面力，左端固支
    f = np.zeros(n_dof)
    for j in range(ny):
        n0 = nx * (ny + 1) + j
        f[2 * n0 + 1] += 0.5 * P_tot / ny
        f[2 * (n0 + 1) + 1] += 0.5 * P_tot / ny
    fixed = [2 * j + k for j in range(ny + 1) for k in (0, 1)]
    free = np.setdiff1d(np.arange(n_dof), fixed)
    u = np.zeros(n_dof)
    u[free] = spsolve(K[free][:, free], f[free])
    E_eff = E / (1.0 - nu * nu)
    w_timo = (P_tot * L**3 / (3.0 * E_eff * (H**3 / 12.0))
              + P_tot * L / ((5.0 / 6.0) * mu * H))
    w_fem = u[2 * (nx * (ny + 1) + ny // 2) + 1]
    return w_fem, w_timo, (K @ u - f)[fixed[1::2]].sum()

def nh_pk1_tangent(F, lam=12.0, mu=8.0):
    J = F[0, 0] * F[1, 1] - F[0, 1] * F[1, 0]
    assert J > 0.0
    G = np.array([[F[1, 1], -F[1, 0]], [-F[0, 1], F[0, 0]]]) / J
    lnJ, I2 = np.log(J), np.eye(2)
    P = mu * (F - G) + lam * lnJ * G
    A = (mu * np.einsum("ik,jl->ijkl", I2, I2)
         + lam * np.einsum("ij,kl->ijkl", G, G)
         + (mu - lam * lnJ) * np.einsum("il,kj->ijkl", G, G))
    return P, A, J

def solve_neohookean(nx=6, ny=4, stretch=1.35, shear=0.25):
    pts, tris = rect_tri_mesh(1.0, 1.0, nx, ny)
    n_dof, ga = 2 * len(pts), [tri_grad_area(pts[t]) for t in tris]
    left = list(range(ny + 1))
    right = [nx * (ny + 1) + j for j in range(ny + 1)]
    fixed = [2 * n + k for n in left + right for k in (0, 1)]
    free = np.setdiff1d(np.arange(n_dof), fixed)
    u, min_J_all = np.zeros(n_dof), np.inf
    for step in range(1, 5):
        alp = step / 4.0
        for n in right:
            u[2 * n], u[2 * n + 1] = alp * (stretch - 1.0), alp * shear
        for _ in range(12):
            R, blocks, min_J = np.zeros(n_dof), [], np.inf
            for (g, area), tri in zip(ga, tris):
                ue = u.reshape(-1, 2)[tri]
                P, A, J = nh_pk1_tangent(np.eye(2) + ue.T @ g)
                min_J = min(min_J, J)
                fe = area * (g @ P.T)
                for a, n in enumerate(tri):
                    R[2 * n:2 * n + 2] += fe[a]
                Ke = area * np.einsum("aj,ijkl,bl->aibk", g, A, g).reshape(6, 6)
                d = np.array([2 * n + k for n in tri for k in (0, 1)])
                blocks.append((d, Ke))
            res = float(np.linalg.norm(R[free]))
            if res < 1e-11:
                min_J_all = min(min_J_all, min_J)
                break
            K = assemble(n_dof, blocks)
            u[free] += spsolve(K[free][:, free], -R[free])
    return res, min_J_all

if __name__ == "__main__":
    w_fem, w_timo, fy_r = solve_cantilever_p1()
    rel = abs(w_fem - w_timo) / abs(w_timo)
    assert abs(fy_r - 1.0) < 1e-10 and rel < 0.06
    # 中心差分校核 Neo-Hookean 解析切线模量
    F0 = np.array([[1.2, 0.15], [-0.05, 0.9]])
    _, A0, _ = nh_pk1_tangent(F0)
    eps = 1e-6
    for k in range(2):
        for l in range(2):
            dF = np.zeros((2, 2))
            dF[k, l] = eps
            fd = (nh_pk1_tangent(F0 + dF)[0] - nh_pk1_tangent(F0 - dF)[0]) / (2 * eps)
            assert np.max(np.abs(fd - A0[:, :, k, l])) < 1e-8
    res, min_J = solve_neohookean()
    assert res < 1e-11 and min_J > 0.5
    print(f"P1 err={rel:.2%}, NR res={res:.2e}, minJ={min_J:.4f}")
```

> [!WARNING] 连续介质力学与弹性计算的四类典型误区
> 1. **混淆名义应力与 Cauchy 应力的对称性**：角动量守恒保证 Cauchy 应力 $\sigma$ 与第二 Piola–Kirchhoff 应力 $S$ 对称，但第一 Piola–Kirchhoff 应力 $P = J\sigma F^{-\top}$ 是两点张量，一般并不对称（仅满足 $P F^\top = F P^\top$）。
> 2. **将经典凸性套用于有限形变或忽略单元翻转**：定理 5.14(2) 说明任何客观防穿透势能皆非凸；Newton 迭代中切线刚度可能因屈曲失正定或大步长引发 $\det F \le 0$，须配合荷载增量与 $\det F > 0$ 监测。
> 3. **纯 Neumann 边值下漏检刚体模态与平衡相容条件**：当 $\Gamma_D = \emptyset$ 时，对称梯度零空间为六维刚体空间 $\mathcal{R}$，须在商空间 $H^1(\Omega; {\mathbb{R}}^3)/\mathcal{R}$ 求解并验证外载合力与合力矩为零。
> 4. **低阶有限元中的剪切锁死与体积锁死**：P1 单元常应变空间在细长梁纯弯曲中诱发虚假剪应变能，导致刚度严重高估（**剪切锁死**，见习题 5.6）；当 $\nu \to \frac{1}{2}^-$ 时低阶位移单元还会产生**体积锁死**，须借助高阶单元、混合位移—压力格式或缩减积分克服。

> [!NOTE] 从对称性、补偿紧性到多尺度降维的统一脉络
> 本章表面上涵盖连续介质力学、椭圆偏微分方程、非凸变分法与计算有限元四个分支，其底层却由三条结构线索贯通：其一，**李群对称性与刚性**——材质客观性由 $\mathrm{SO}(3)$ 左作用刻画，其定量几何刚性估计（定理 5.18(1)）在线性化极限下退化为 Korn 不等式（定理 5.10），各向同性则由 $\mathrm{SO}(3)$ 右作用化归为主不变量；其二，**微分复形与补偿紧性**——Saint-Venant 相容性 $\operatorname{inc}(e) = 0$ 刻画三维弹性复形的正合性，而 $\operatorname{cof} F$ 与 $\det F$ 的散度结构经卷三第 20 章 div–curl 引理赋予多凸泛函弱下半连续性；其三，**多尺度极限的测度与变分语言**——高频相变微结构借 Young 测度捕获统计分布，薄板薄壳降维则由 $\Gamma$-收敛按能量标度 $h^\beta$ 严密分层。

## 本章习题

1. **5.1** **[基础]**  由现时构型的角动量守恒律 (5.2) 与局部线动量方程出发，严格证明 Cauchy 应力张量对称（$\sigma = \sigma^\top$），并进一步推导参考构型中第一 Piola–Kirchhoff 应力满足 $P F^\top = F P^\top$ 以及第二 Piola–Kirchhoff 应力 $S = F^{-1} P$ 对称。
2. **5.2** **[基础]**  考虑各向同性不可压缩 Neo-Hookean 弹性棒，储能密度 $W(F) = \frac{\mu}{2}(\operatorname{tr}(F^\top F) - 3)$（$\mu > 0$），约束 $\det F = 1$。在均匀单轴拉伸 $\varphi(X) = (\lambda X_1,\, \lambda^{-1/2} X_2,\, \lambda^{-1/2} X_3)$（$\lambda > 0$）且侧面自由（$\sigma_{22} = \sigma_{33} = 0$）条件下，求静水压力 Lagrange 乘子 $p$、轴向 Cauchy 应力 $\sigma_{11}(\lambda)$ 与轴向名义应力 $P_{11}(\lambda)$，并验证在 $\lambda = 1 + \varepsilon$（$|\varepsilon| \ll 1$）下还原 Young 模量 $E = 3\mu$。
3. **5.3** **[进阶]**  设 $\Omega \subset {\mathbb{R}}^3$ 为有界开区域，$\varphi \in C^2(\Omega; {\mathbb{R}}^3)$，$F = \nabla\varphi$。验证余因子矩阵 $\operatorname{cof} F$（结合 Piola 恒等式）与行列式 $\det F$ 均可写成物质散度形式（零拉格朗日量）；进而设 $p > 3$ 且 $\varphi_m \rightharpoonup \varphi$ 弱收敛于 $W^{1,p}(\Omega; {\mathbb{R}}^3)$，严格证明 $\operatorname{cof}\nabla\varphi_m \rightharpoonup \operatorname{cof}\nabla\varphi$ 于 $L^{p/2}(\Omega; {\mathbb{R}}^{3\times 3})$ 且 $\det\nabla\varphi_m \rightharpoonup \det\nabla\varphi$ 于 $L^{p/3}(\Omega)$。
4. **5.4** **[进阶]**  设 $\Omega \subset {\mathbb{R}}^3$ 为有界连通 Lipschitz 区域，$\Gamma_D \subset \partial\Omega$ 满足 $\mathcal{H}^2(\Gamma_D) > 0$，$\Gamma_N \coloneqq \partial\Omega\setminus\Gamma_D$。考虑各向同性混合边值线性弹性问题（$\Gamma_D$ 上 $u = 0$，$\Gamma_N$ 上 $\sigma(u)n = g \in L^2(\Gamma_N; {\mathbb{R}}^3)$，体力 $f \in L^2(\Omega; {\mathbb{R}}^3)$），弹性常数满足 $\mu > 0$ 且 $3\lambda + 2\mu > 0$（允许 $\lambda < 0$）。利用偏应变分解、第二 Korn 不等式与 Lax–Milgram 定理，严格证明弱解的存在唯一性并给出显式先验估计。
5. **5.5** **[挑战]**  证明刚体旋转群 $\mathrm{SO}(3)$ 的材质客观性排斥经典凸性：
  (1) 若 $W : {\mathbb{R}}^{3\times 3} \to {\mathbb{R}} \cup \{+\infty\}$ 客观且在 $\mathrm{GL}^+(3)$ 上有限，同时满足 $\lim_{\det F \to 0^+} W(F) = +\infty$，证明 $W$ 不可能是凸函数；
  (2) 若 $W : {\mathbb{R}}^{3\times 3} \to {\mathbb{R}}$ 处处有限、客观且为全局凸函数，利用四元旋转子群 $G_4 \subset \mathrm{SO}(3)$ 证明对一切 $F \in {\mathbb{R}}^{3\times 3}$ 有 $W(0) \le W(F)$，且 $t \mapsto W(t F)$ 在 $[0, \infty)$ 上单调不减，从而任何满足 $W(F) > W(I)$（$\forall F \notin \mathrm{SO}(3)$）的超弹性势能绝非全局凸函数。
6. **5.6** **[编程]**  编写 Python（NumPy/SciPy）程序，在平面应力纯弯曲悬臂梁（$\Omega = (0, L)\times(-H/2, H/2)$，右端施以 $\sigma_{xx} = -\frac{M_0}{I} y$，左端施以 $u_x(0, y) = 0$ 与 $u_y(0, 0) = 0$）上验证二维 P1 三角形弹性单元的**剪切锁死**（shear locking）现象：
  (1) 固定粗网格 $8 \times 2$，对 $L/H \in \{4, 10, 20\}$ 比较 P1 数值端部挠度与精确解 $v_{\mathrm{exact}} = \frac{M_0 L^2}{2EI}$ 的比值，并与二次 P2 单元对比；
  (2) 固定 $L/H = 10$，逐级加密网格（$8\times 2 \to 16\times 4 \to 32\times 8 \to 64\times 16$），测算 P1 挠度相对误差的渐近收敛阶并解释锁死成因。
