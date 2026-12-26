# 第 15 章 主丛联络、曲率与 Yang–Mills 规范理论

> [!TIP] 光纤上的水平方向与环路缺口
> 在底流形 $M$ 上赋予主 $G$-丛 $\pi\colon P\to M$ 后，沿着纤维的铅直方向由群 $G$ 的右作用内蕴决定，但底流形切向量如何在总空间 $P$ 中“无扭转地平行推移”并无典范选择。四个核心试水标本清楚地揭示了这一几何机制：在圆周 $S^1$ 与平坦环面 $T^2$ 的平凡 $\mathrm{U}(1)$-丛上，虽然曲率可以处处为零，绕不可缩闭路平行移动一周仍会产生非平凡相位（完整群非平凡）；在球面 $S^2$ 上，定向标准正交标架丛 $F_{\mathrm{SO}}(S^2)\cong \mathrm{SO}(3)\cong {\mathbb{RP}}^3$ 与 Hopf 丛 $S^1\hookrightarrow S^3\to S^2$ 均为非平凡主 $\mathrm{U}(1)$-丛，沿闭合曲线平行移动后出现的角度偏转正比于围成区域的 Gauss 曲率或磁通量积分。
>
> 在主丛上指定一个 $G$-等变的水平分布，即得 *Ehresmann 联络*；水平分布的 Frobenius 不可积程度便是 *曲率 2-形式*。将底流形上的联络空间视为无限维仿射空间，以曲率 $L^2$ 能量定义 *Yang–Mills 泛函*，则其 Euler–Lagrange 方程将电磁学 Maxwell 方程推广为非阿贝尔规范场方程；而在定向四维流形上，利用 Hodge 星算子的自对偶分解，曲率能量受拓扑示性数（第二 Chern 荷）从下方严格控制，等号恰好由瞬子方程取到。

## 15.1 Ehresmann 联络、水平分布与 ${\mathfrak{g}}$-值联络 1-形式

设 $G$ 为实李群，${\mathfrak{g}} = T_e G$ 为其李代数，$\pi\colon P\to M$ 为光滑流形 $M$ 上的光滑主 $G$-丛，其右作用记为 $R_g(p) = p\cdot g$（$p\in P, g\in G$）。

> [!NOTE] 定义 15.1（铅直子丛与基本向量场）
> 在每一点 $p\in P$，称 $V_p P \coloneqq \ker(\mathrm{d}\pi_p\colon T_p P \to T_{\pi(p)}M)$ 为**铅直切空间**，其并 $VP = \bigsqcup_{p\in P} V_p P \subset TP$ 为**铅直子丛**。对任意 $X\in{\mathfrak{g}}$，定义 $P$ 上的**基本向量场** $X^\#\in{\mathfrak{X}}(P)$ 为
>
> $$
> X^\#_p \coloneqq \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} \bigl(p\cdot \exp(tX)\bigr), \qquad p\in P. \tag{15.1}
> $$

由于 $\pi(p\cdot\exp(tX)) = \pi(p)$，故 $X^\#_p\in V_p P$。固定 $p\in P$，轨道映射 $g\mapsto p\cdot g$ 是从 $G$ 到纤维 $P_{\pi(p)}$ 的微分同胚，从而线性映射 $\sigma_p\colon {\mathfrak{g}}\to V_p P$（$X\mapsto X^\#_p$）是向量空间同构。

> [!IMPORTANT] 引理 15.2（基本向量场的等变性与李括号）
> 对任意 $X,Y\in{\mathfrak{g}}$、$g\in G$ 与 $p\in P$，成立
>
> 1. $(R_g)_*(X^\#_p) = (\operatorname{Ad}_{g^{-1}}X)^\#_{p\cdot g}$；
> 2. $[X^\#, Y^\#] = [X, Y]^\#$，即 $X\mapsto X^\#$ 是李代数同态 ${\mathfrak{g}}\to{\mathfrak{X}}(P)$。

**证明.** (1) 由右作用结合律直接计算：

$$
\begin{aligned}
(R_g)_*(X^\#_p)
  &= \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} \bigl(p\cdot\exp(tX)\cdot g\bigr) \\
  &= \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} \bigl((p\cdot g)\cdot g^{-1}\exp(tX)g\bigr) \\
  &= \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} \bigl((p\cdot g)\cdot \exp(t\operatorname{Ad}_{g^{-1}}X)\bigr)
  = (\operatorname{Ad}_{g^{-1}}X)^\#_{p\cdot g}.
\end{aligned}
$$

(2) 记 $\Phi_t = R_{\exp(tX)}$ 为 $X^\#$ 生成的流。由 Lie 导数定义与 (1) 式，

$$
\begin{aligned}
[X^\#, Y^\#]_p
  &= \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} (\Phi_{-t})_* Y^\#_{\Phi_t(p)}
   = \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} (R_{\exp(-tX)})_* Y^\#_{p\cdot\exp(tX)} \\
  &= \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} \bigl(\operatorname{Ad}_{\exp(tX)}Y\bigr)^\#_p
   = (\operatorname{ad}_X Y)^\#_p = [X,Y]^\#_p,
\end{aligned}
$$

其中最后一步用到 $\sigma_p\colon {\mathfrak{g}}\to V_p P$ 为线性映射。 $\blacksquare$

由 $\pi\circ R_g = \pi$ 知 $(R_g)_* V_p P = V_{p\cdot g}P$，故 $VP$ 是 $G$-不变的可积分布，其极大连通积分叶正是各条纤维的连通分支。联络的核心任务是为 $VP$ 选取一个 $G$-不变的光滑补子丛。

> [!NOTE] 定义 15.3（Ehresmann 联络与联络 1-形式）
> 主 $G$-丛 $\pi\colon P\to M$ 上的一个**Ehresmann 联络**是 $TP$ 的一个光滑子丛（分布）$HP\subset TP$，满足：
>
> 1. $T_p P = V_p P \oplus H_p P$（$\forall p\in P$）；
> 2. $(R_g)_* H_p P = H_{p\cdot g}P$（$\forall p\in P,\, g\in G$）。
>
> 称 $H_p P$ 为 $p$ 处的**水平子空间**。另一方面，称 ${\mathfrak{g}}$-值 1-形式 $\omega\in\Omega^1(P;{\mathfrak{g}})$ 为主丛上的**联络 1-形式**，若它满足两条公理：
>
> $$
> \begin{align*}
> \omega(X^\#) &= X, \qquad \forall X\in{\mathfrak{g}}, \tag{15.2}\\
>   R_g^*\omega &= \operatorname{Ad}_{g^{-1}}\circ\,\omega, \qquad \forall g\in G. \tag{15.3}
> \end{align*}
> $$

> [!IMPORTANT] 定理 15.4（Ehresmann 联络与联络 1-形式的等价性）
> 主 $G$-丛 $P\to M$ 上的 Ehresmann 联络 $HP$ 与联络 1-形式 $\omega\in\Omega^1(P;{\mathfrak{g}})$ 之间存在典范一一对应，由 $H_p P = \ker\omega_p$ 给出。

**证明.** （$\Rightarrow$）给定 Ehresmann 联络 $HP$，任取 $v\in T_p P$，按直和分解 $T_p P = V_p P\oplus H_p P$ 唯一写成 $v = v^V + v^H$。定义 $\omega_p(v) \coloneqq \sigma_p^{-1}(v^V)\in{\mathfrak{g}}$。由于 $HP$ 与 $VP$ 均光滑，投影 $v\mapsto v^V$ 光滑，故 $\omega\in\Omega^1(P;{\mathfrak{g}})$。按定义 $\omega(X^\#) = \sigma_p^{-1}(X^\#_p) = X$，验证了 (15.2)，且 $\ker\omega_p = H_p P$。对公理 (15.3)，分铅直与水平两类切向量验证：若 $v\in H_p P$，由 $H$ 的 $G$-不变性得 $(R_g)_*v\in H_{p\cdot g}P$，故 $(R_g^*\omega)_p(v) = \omega_{p\cdot g}((R_g)_*v) = 0 = \operatorname{Ad}_{g^{-1}}\omega_p(v)$；若 $v = X^\#_p\in V_p P$，由引理 15.2(1)得

$$
(R_g^*\omega)_p(X^\#_p) = \omega_{p\cdot g}\bigl((\operatorname{Ad}_{g^{-1}}X)^\#_{p\cdot g}\bigr) = \operatorname{Ad}_{g^{-1}}X = \operatorname{Ad}_{g^{-1}}\omega_p(X^\#_p).
$$

由线性性，(15.3) 对一切 $v\in T_p P$ 成立。

（$\Leftarrow$）给定满足 (15.2)–(15.3) 的 $\omega\in\Omega^1(P;{\mathfrak{g}})$，令 $H_p P \coloneqq \ker\omega_p$。因 $\omega_p\circ\sigma_p = \mathrm{id}_{\mathfrak{g}}$，故 $\omega_p\colon T_p P\to{\mathfrak{g}}$ 处处满射，从而 $HP = \ker\omega$ 是光滑分布，且 $V_p P\cap H_p P = \{0\}$。对任意 $v\in T_p P$，令 $v^V = (\omega_p(v))^\#_p\in V_p P$，则 $\omega_p(v - v^V) = \omega_p(v) - \omega_p(v) = 0$，即 $v - v^V\in H_p P$，于是 $T_p P = V_p P\oplus H_p P$。最后，若 $v\in H_p P$，则由 (15.3) 有 $\omega_{p\cdot g}((R_g)_*v) = \operatorname{Ad}_{g^{-1}}\omega_p(v) = 0$，故 $(R_g)_*H_p P = H_{p\cdot g}P$。显然两方向互逆。 $\blacksquare$

在实际计算与物理规范场论中，联络常借由局部截面拉回至底流形 $M$。

> [!IMPORTANT] 命题 15.5（局部规范势与非齐次变换律）
> 设 $\{U_\alpha\}$ 为 $M$ 的开覆盖，$s_\alpha\colon U_\alpha\to P$ 为局部光滑截面，在交叠 $U_{\alpha\beta} = U_\alpha\cap U_\beta$ 上由迁移函数 $g_{\alpha\beta}\colon U_{\alpha\beta}\to G$ 联系为 $s_\beta = s_\alpha\cdot g_{\alpha\beta}$。给定联络 1-形式 $\omega$，定义**局部规范势** $A_\alpha \coloneqq s_\alpha^*\omega \in \Omega^1(U_\alpha;{\mathfrak{g}})$。则在 $U_{\alpha\beta}$ 上成立
>
> $$
> A_\beta = \operatorname{Ad}_{g_{\alpha\beta}^{-1}} A_\alpha + g_{\alpha\beta}^*\theta_L, \tag{15.4}
> $$
>
> 其中 $\theta_L\in\Omega^1(G;{\mathfrak{g}})$ 为 $G$ 上的左不变 Maurer–Cartan 1-形式。当 $G\subset \mathrm{GL}(N,{\mathbb{C}})$ 为矩阵李群时，(15.4) 写为
>
> $$
> A_\beta = g_{\alpha\beta}^{-1} A_\alpha g_{\alpha\beta} + g_{\alpha\beta}^{-1}\mathrm{d} g_{\alpha\beta}. \tag{15.5}
> $$
>
> 反之，任意满足 (15.4) 的局部 1-形式族 $\{A_\alpha\}$ 唯一胶合出 $P$ 上的整体联络 1-形式 $\omega$。

**证明.** 取 $x\in U_{\alpha\beta}$、$v\in T_x M$ 与光滑曲线 $\gamma(t)$ 满足 $\gamma(0)=x$、$\dot\gamma(0)=v$。将右作用记为 $\Phi(p,g)=p\cdot g$，记 $p_0 = s_\alpha(x)$、$g_0 = g_{\alpha\beta}(x)$。对 $s_\beta(\gamma(t)) = \Phi(s_\alpha(\gamma(t)),\, g_{\alpha\beta}(\gamma(t)))$ 求导，由乘积流形的 Leibniz 法则得

$$
\begin{aligned}
\mathrm{d}(s_\beta)_x(v)
  &= (R_{g_0})_*\bigl(\mathrm{d}(s_\alpha)_x(v)\bigr)
     + \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} \bigl(p_0 g_0\cdot g_0^{-1} g_{\alpha\beta}(\gamma(t))\bigr) \\
  &= (R_{g_0})_*\bigl(\mathrm{d}(s_\alpha)_x(v)\bigr)
     + \bigl((g_{\alpha\beta}^*\theta_L)_x(v)\bigr)^\#_{s_\beta(x)}.
\end{aligned}
$$

两端作用 $\omega_{s_\beta(x)}$，并运用公理 (15.2) 与 (15.3)，立得

$$
(A_\beta)_x(v) = \operatorname{Ad}_{g_0^{-1}}\bigl((A_\alpha)_x(v)\bigr) + (g_{\alpha\beta}^*\theta_L)_x(v).
$$

反之，在局部平凡化 $\psi_\alpha\colon \pi^{-1}(U_\alpha)\xrightarrow{\sim} U_\alpha\times G$（满足 $\psi_\alpha(s_\alpha(x)\cdot g)=(x,g)$）下，将 $p\in\pi^{-1}(U_\alpha)$ 的群分量记为 $g_\alpha(p)\in G$，定义

$$
\omega_\alpha \coloneqq \operatorname{Ad}_{g_\alpha^{-1}}\circ\pi^*A_\alpha + g_\alpha^*\theta_L \in \Omega^1(\pi^{-1}(U_\alpha);{\mathfrak{g}}).
$$

直接验证 $\omega_\alpha$ 满足 (15.2)–(15.3) 且 $s_\alpha^*\omega_\alpha = A_\alpha$。在 $\pi^{-1}(U_{\alpha\beta})$ 上 $g_\alpha = g_{\alpha\beta}\, g_\beta$，由 $g_\alpha^*\theta_L = \operatorname{Ad}_{g_\beta^{-1}}(g_{\alpha\beta}^*\theta_L) + g_\beta^*\theta_L$ 及 (15.4) 即得 $\omega_\alpha = \omega_\beta$，从而拼成整体联络 $\omega$。 $\blacksquare$

记**伴随向量丛** $\operatorname{Ad} P \coloneqq P\times_{\operatorname{Ad}}{\mathfrak{g}}$，其迁移函数为 $\operatorname{Ad}_{g_{\alpha\beta}}$。

> [!IMPORTANT] 推论 15.6（联络空间的仿射结构）
> 主 $G$-丛 $P\to M$ 上的全体联络构成的空间 $\mathcal{A}(P)$ 非空，且是以向量空间 $\Omega^1(M;\operatorname{Ad} P)$ 为模型空间的仿射空间：对任意 $\omega_0, \omega_1\in\mathcal{A}(P)$，差 $\eta = \omega_1 - \omega_0$ 满足 $\eta(X^\#)=0$ 且 $R_g^*\eta = \operatorname{Ad}_{g^{-1}}\eta$，从而唯一对应一个 $\Omega^1(M;\operatorname{Ad} P)$ 中的整体 1-形式。

**证明.** 对局部平凡化开覆盖 $\{U_\alpha\}$ 取从属单位分解 $\{\chi_\alpha\}$，在每个 $U_\alpha$ 上取平凡联络 $\omega_\alpha = g_\alpha^*\theta_L$。因凸组合保持公理 (15.2) 与 (15.3)，$\omega \coloneqq \sum_\alpha (\pi^*\chi_\alpha)\omega_\alpha$ 是 $P$ 上的整体联络，故 $\mathcal{A}(P)\neq\varnothing$。若 $\omega_0,\omega_1\in\mathcal{A}(P)$，则 $(\omega_1-\omega_0)(X^\#)=X-X=0$ 且 $R_g^*(\omega_1-\omega_0) = \operatorname{Ad}_{g^{-1}}(\omega_1-\omega_0)$；由下述基本形式同构，这恰对应 $\Omega^1(M;\operatorname{Ad} P)$ 中的元素，且在局部上 $(A_1)_\beta - (A_0)_\beta = \operatorname{Ad}_{g_{\alpha\beta}^{-1}}((A_1)_\alpha - (A_0)_\alpha)$。 $\blacksquare$

主丛联络自动诱导一切伴随向量丛上的 Koszul 协变导数。设 $\rho\colon G\to \mathrm{GL}(V)$ 为有限维线性表示，$E = P\times_\rho V$ 为伴随向量丛。称 $V$-值 $k$-形式 $\bar\alpha\in\Omega^k(P;V)$ 为**基本 $k$-形式**，若它既*水平*（对任意铅直向量 $v\in VP$ 有 $\iota_v\bar\alpha = 0$）又*等变*（$R_g^*\bar\alpha = \rho(g^{-1})\bar\alpha$），全体记为 $\Omega^k_{\mathrm{bas}}(P;V)^\rho$。

> [!IMPORTANT] 命题 15.7（伴随向量丛上的诱导协变导数）
> 1. 存在典范 $C^\infty(M)$-模同构 $\Omega^k_{\mathrm{bas}}(P;V)^\rho \cong \Omega^k(M;E)$，由局部截面拉回 $\bar\alpha \mapsto \{\alpha_\alpha = s_\alpha^*\bar\alpha\}$ 给出，且 $\alpha_\beta = \rho(g_{\alpha\beta}^{-1})\alpha_\alpha$。
> 2. 设 $\omega$ 为 $P$ 上联络，记 $h\colon TP\to HP$ 为沿 $VP$ 到 $HP$ 的水平投影，$h^*\beta(v_1,\dots,v_r) \coloneqq \beta(hv_1,\dots,hv_r)$。则**外协变微分** $D\bar\alpha \coloneqq h^*\mathrm{d}\bar\alpha$ 将 $\Omega^k_{\mathrm{bas}}(P;V)^\rho$ 映入 $\Omega^{k+1}_{\mathrm{bas}}(P;V)^\rho$，且满足显式公式
>
> $$
> D\bar\alpha = \mathrm{d}\bar\alpha + \rho_*(\omega)\wedge\bar\alpha, \tag{15.6}
> $$
>
>   其中 $\rho_*\colon{\mathfrak{g}}\to\operatorname{End}(V)$ 为导出李代数表示。在 $k=0$ 时，这在 $E$ 上诱导出 Koszul 协变导数 $\mathrm{d}_A\colon \Gamma(M,E)\to\Omega^1(M;E)$，局部写为
>
> $$
> \mathrm{d}_A s_\alpha = \mathrm{d} s_\alpha + \rho_*(A_\alpha) s_\alpha. \tag{15.7}
> $$

**证明.** (1) 当 $s_\beta = s_\alpha\cdot g_{\alpha\beta}$ 且 $\bar\alpha$ 水平时，$\bar\alpha$ 消没铅直分量，故 $s_\beta^*\bar\alpha = (R_{g_{\alpha\beta}}\circ s_\alpha)^*\bar\alpha = \rho(g_{\alpha\beta}^{-1})s_\alpha^*\bar\alpha$，正好符合 $E=P\times_\rho V$ 的胶合条件；反之亦然。

(2) 先证 $D\bar\alpha$ 仍为基本形式：水平性由 $h^*$ 定义立得；由 $(R_g)_*\circ h = h\circ (R_g)_*$ 及 $\mathrm{d}$ 与拉回交换，有

$$
R_g^*(h^*\mathrm{d}\bar\alpha) = h^*\mathrm{d}(R_g^*\bar\alpha) = h^*\mathrm{d}(\rho(g^{-1})\bar\alpha) = \rho(g^{-1})h^*\mathrm{d}\bar\alpha.
$$

现验证 (15.6)：两端均水平——左侧由定义水平，右侧对任意 $X\in{\mathfrak{g}}$ 用 Cartan 公式 $\mathcal{L}_{X^\#} = \mathrm{d}\iota_{X^\#} + \iota_{X^\#}\mathrm{d}$ 及 $\iota_{X^\#}\bar\alpha = 0$ 得

$$
\begin{aligned}
\iota_{X^\#}\bigl(\mathrm{d}\bar\alpha + \rho_*(\omega)\wedge\bar\alpha\bigr)
  &= \mathcal{L}_{X^\#}\bar\alpha + \rho_*(\omega(X^\#))\bar\alpha \\
  &= \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} R_{\exp(tX)}^*\bar\alpha + \rho_*(X)\bar\alpha \\
  &= -\rho_*(X)\bar\alpha + \rho_*(X)\bar\alpha = 0.
\end{aligned}
$$

又对全水平切向量 $u_0,\dots,u_k\in HP$，$\omega(u_j)=0$，两端皆等于 $\mathrm{d}\bar\alpha(u_0,\dots,u_k)$，故 (15.6) 恒成立。用 $s_\alpha^*$ 拉回即得 (15.7)，其 Leibniz 律 $\mathrm{d}_A(fs)=\mathrm{d} f\otimes s + f\mathrm{d}_A s$ 由 $\mathrm{d}$ 的 Leibniz 律立即成立。 $\blacksquare$

#### 例 15.8（Levi-Civita 联络作为主 $\mathrm{SO}(n)$-标架丛联络）

设 $(M,g)$ 为定向 $n$ 维黎曼流形，$P = F_{\mathrm{SO}}(M)\to M$ 为其定向标准正交标架丛（主 $\mathrm{SO}(n)$-丛）。切丛正是伴随向量丛 $TM \cong F_{\mathrm{SO}}(M)\times_{\mathrm{SO}(n)}{\mathbb{R}}^n$。任取局部定向标准正交标架 $e = (e_1,\dots,e_n)\colon U\to F_{\mathrm{SO}}(M)$，Levi-Civita 联络（见第 4.2 节）满足 $\nabla e_j = \sum_{i=1}^n \omega^i{}_j e_i$，其中矩阵 $A_e = (\omega^i{}_j)$ 由度量相容性满足 $\omega^i{}_j + \omega^j{}_i = 0$，即 $A_e\in\Omega^1(U;{\mathfrak{so}}(n))$。标架变换 $e' = e\cdot h$（$h\colon U\to\mathrm{SO}(n)$）下满足 $A_{e'} = h^{-1}A_e h + h^{-1}\mathrm{d} h$，故由命题 15.5 确定了 $F_{\mathrm{SO}}(M)$ 上的典范主联络 $\omega_{\mathrm{LC}}$，其诱导到 $TM$ 及一切张量丛上的协变导数恰为第 4 章的 Levi-Civita 联络。

> **注 15.9（$G$-结构、内蕴挠率与 Cartan 联络）**：
若将流形 $M^n$ 的线性标架丛 $\mathrm{Fr}(TM)$ 约化为闭子群 $G\le\mathrm{GL}_n({\mathbb{R}})$ 的主子丛 $P_G\subset\mathrm{Fr}(TM)$（参见第 14.2 节表 14.1），称 $P_G$ 为 $M$ 上的一个 **$G$-结构**（$G$-structure）。每个 $G$-结构自带典范**焊接 $1$-形式**（soldering $1$-form）$\theta\in\Omega^1_{\mathrm{bas}}(P_G;{\mathbb{R}}^n)$（定义为 $\theta_p(v)\coloneqq p^{-1}(\mathrm{d}\pi_p(v))$）；对 $P_G$ 上任一主联络 $\omega$，其**挠率 $2$-形式** $\Theta \coloneqq \mathrm{d}\theta + \omega\wedge\theta$ 模去改变联络 $\omega$ 所能消去的分量后所得的商类称为**内蕴挠率**（intrinsic torsion），它恰好度量 $P_G$ 能否容许无挠 $G$-联络（例如 $G=\mathrm{O}(n)$ 时内蕴挠率恒为零，对应 Levi-Civita 联络；$G=\mathrm{U}(m)$ 时内蕴挠率为零当且仅当殆 Hermite 流形为第 18 章的 Kähler 流形）。

进一步，若将 Ehresmann 联络与焊接形式合二为一，以一般 Klein 齐性空间 $G/H$（$\dim(G/H)=\dim M$）为局部模型，便得到 **Cartan 联络**（Cartan connection）：它是主 $H$-丛 $P\to M$ 上的 ${\mathfrak{g}}$-值 $1$-形式 $\varpi\in\Omega^1(P;{\mathfrak{g}})$，满足 $\varpi(X^\#)=X$（$\forall X\in{\mathfrak{h}}$）、$R_h^*\varpi = \operatorname{Ad}_{h^{-1}}\varpi$（$\forall h\in H$），以及**绝对平行化条件**——在每点 $p\in P$，映射 $\varpi_p\colon T_p P\xrightarrow{\sim}{\mathfrak{g}}$ 为线性同构。其 **Cartan 曲率** $\Omega \coloneqq \mathrm{d}\varpi + \frac{1}{2}[\varpi\wedge\varpi]$ 恒为零当且仅当 $(P,\varpi)$ 局部同构于平坦齐性模型 $(G\to G/H, \theta_L)$，由此将黎曼几何（$E(n)/\mathrm{O}(n)$）、共形几何（$\mathrm{SO}^+(n+1,1)/P$）与射影几何（$\mathrm{PGL}_{n+1}({\mathbb{R}})/P$）纳入统一的主丛微分几何框架。

## 15.2 曲率 2-形式、结构方程与 Bianchi 恒等式

对 ${\mathfrak{g}}$-值形式 $\alpha\in\Omega^p(P;{\mathfrak{g}})$ 与 $\beta\in\Omega^q(P;{\mathfrak{g}})$，定义分次李括号 $[\alpha\wedge\beta]\in\Omega^{p+q}(P;{\mathfrak{g}})$，在可分解元素上由

$$
[\eta\otimes X \wedge \zeta\otimes Y] \coloneqq (\eta\wedge\zeta)\otimes [X,Y]
$$

线性扩张确定。它满足分次反对称律 $[\alpha\wedge\beta] = -(-1)^{pq}[\beta\wedge\alpha]$、分次 Jacobi 恒等式以及 Leibniz 律 $\mathrm{d}[\alpha\wedge\beta] = [\mathrm{d}\alpha\wedge\beta] + (-1)^p[\alpha\wedge\mathrm{d}\beta]$。特别地，对 ${\mathfrak{g}}$-值 1-形式 $\omega = \sum_a \omega^a\otimes e_a$ 及切向量 $u,v$，因外积不含 $\frac{1}{2}$ 因子，有

$$
[\omega\wedge\omega](u,v) = \sum_{a,b}\bigl(\omega^a(u)\omega^b(v) - \omega^a(v)\omega^b(u)\bigr)[e_a,e_b] = 2[\omega(u),\omega(v)],
$$

从而 $\frac{1}{2}[\omega\wedge\omega](u,v) = [\omega(u),\omega(v)]$；对矩阵李代数 ${\mathfrak{g}}\subset{\mathfrak{gl}}(N,{\mathbb{C}})$，记矩阵外积 $(\omega\wedge\omega)(u,v) = \omega(u)\omega(v) - \omega(v)\omega(u)$，则 $\frac{1}{2}[\omega\wedge\omega] = \omega\wedge\omega$。

> [!NOTE] 定义 15.10（曲率 2-形式）
> 主 $G$-丛 $P\to M$ 上联络 $\omega$ 的**曲率 2-形式**定义为
>
> $$
> \Omega \coloneqq D\omega = h^*\mathrm{d}\omega \in \Omega^2_{\mathrm{bas}}(P;{\mathfrak{g}})^{\operatorname{Ad}}. \tag{15.8}
> $$

因 $h^*\omega = 0$，对任意向量场 $u,v\in{\mathfrak{X}}(P)$ 有

$$
\begin{aligned}
\Omega(u,v) &= \mathrm{d}\omega(hu, hv) \\
  &= (hu)\omega(hv) - (hv)\omega(hu) - \omega([hu, hv]) = -\omega([hu, hv]).
\end{aligned}
$$

因此，$\Omega = 0$ 当且仅当任意两水平向量场的李括号仍是水平的——由第 2.3 节 Frobenius 定理，*曲率精确刻画了水平分布 $HP$ 偏离局部可积性的障碍*。

> [!IMPORTANT] 定理 15.11（Cartan 第二结构方程）
> 对任意主联络 $\omega\in\Omega^1(P;{\mathfrak{g}})$，其曲率 2-形式满足
>
> $$
> \Omega = \mathrm{d}\omega + \frac{1}{2}[\omega\wedge\omega]. \tag{15.9}
> $$
>
> 在局部截面 $s_\alpha\colon U_\alpha\to P$ 下，局部曲率 $F_\alpha \coloneqq s_\alpha^*\Omega\in\Omega^2(U_\alpha;{\mathfrak{g}})$ 满足
>
> $$
> F_\alpha = \mathrm{d} A_\alpha + \frac{1}{2}[A_\alpha\wedge A_\alpha]
>   \quad\bigl(\text{矩阵群下 } F_\alpha = \mathrm{d} A_\alpha + A_\alpha\wedge A_\alpha\bigr), \tag{15.10}
> $$
>
> 且在交叠 $U_{\alpha\beta}$ 上服从齐次伴随变换律
>
> $$
> F_\beta = \operatorname{Ad}_{g_{\alpha\beta}^{-1}} F_\alpha = g_{\alpha\beta}^{-1} F_\alpha g_{\alpha\beta}, \tag{15.11}
> $$
>
> 从而拼成整体 2-形式 $F_A\in\Omega^2(M;\operatorname{Ad} P)$。

**证明.** 欲证 (15.9)，只需对任意 $u,v\in{\mathfrak{X}}(P)$ 验证

$$
\mathrm{d}\omega(hu, hv) = \mathrm{d}\omega(u,v) + [\omega(u),\omega(v)].
$$

按 $TP = VP\oplus HP$ 线性分解，只需检验三种纯粹情形：

1. $u,v\in HP$：此时 $hu=u,\, hv=v$ 且 $\omega(u)=\omega(v)=0$，等式显然成立。
2. $u,v\in VP$：在每点只需取 $u=X^\#$、$v=Y^\#$（$X,Y\in{\mathfrak{g}}$）。左侧为 $0$；右侧由 $\omega(X^\#)=X$ 为常值函数及引理 15.2(2)得
  
$$
\begin{aligned}
\mathrm{d}\omega(X^\#, Y^\#) + [X,Y]
    &= X^\#(Y) - Y^\#(X) - \omega([X^\#, Y^\#]) + [X,Y] \\
    &= -\omega([X,Y]^\#) + [X,Y] = 0.
\end{aligned}
$$
3. $u\in HP$，$v=X^\#\in VP$：左侧为 $0$，右侧因 $\omega(u)=0$ 且 $\omega(X^\#)=X$ 为常数，化为 $-\omega([u, X^\#]) = \omega([X^\#, u])$。由于流 $\Phi_t = R_{\exp(tX)}$ 保持水平分布 $HP$，向量场 $(\Phi_{-t})_* u_{\Phi_t(p)}$ 恒落于 $H_p P$；对其在 $t=0$ 处求导即得 $[X^\#, u]_p = (\mathcal{L}_{X^\#}u)_p \in H_p P = \ker\omega_p$，故 $\omega([X^\#, u]) = 0$。

这就证明了 (15.9)。用 $s_\alpha^*$ 拉回立得 (15.10)；又因 $\Omega$ 为基本形式，由命题 15.7(1)立即推出 (15.11)。亦可对矩阵群直接计算验证 (15.11)：设 $g = g_{\alpha\beta}$、$\eta = g^{-1}\mathrm{d} g$，由 Maurer–Cartan 方程（第 3.1 节）有 $\mathrm{d}\eta + \eta\wedge\eta = 0$，又由 $\mathrm{d}(g^{-1}) = -g^{-1}(\mathrm{d} g)g^{-1}$ 与 1-形式求导符号得

$$
\mathrm{d}(g^{-1}A_\alpha g) = -\eta\wedge(g^{-1}A_\alpha g) + g^{-1}(\mathrm{d} A_\alpha)g - (g^{-1}A_\alpha g)\wedge\eta.
$$

代入 $A_\beta = g^{-1}A_\alpha g + \eta$ 展开 $\mathrm{d} A_\beta + A_\beta\wedge A_\beta$，交叉项 $\pm\eta\wedge(g^{-1}A_\alpha g)$ 与 $\pm(g^{-1}A_\alpha g)\wedge\eta$ 及 $\mathrm{d}\eta+\eta\wedge\eta$ 全部抵消，余下 $F_\beta = g^{-1}(\mathrm{d} A_\alpha + A_\alpha\wedge A_\alpha)g = g^{-1}F_\alpha g$。 $\blacksquare$

> [!IMPORTANT] 定理 15.12（第二 Bianchi 恒等式）
> 主联络 $\omega$ 的曲率 $\Omega$ 满足
>
> $$
> D\Omega = \mathrm{d}\Omega + [\omega\wedge\Omega] = 0. \tag{15.12}
> $$
>
> 在底流形上，这等价于 $\mathrm{d}_A F_A = 0$，局部写为 $\mathrm{d} F_\alpha + [A_\alpha\wedge F_\alpha] = 0$。

**证明.** 对结构方程 (15.9) 两端取外微分并利用 $\mathrm{d}^2 = 0$ 与分次反对称性 $[\mathrm{d}\omega\wedge\omega] = -[\omega\wedge\mathrm{d}\omega]$：

$$
\mathrm{d}\Omega = \frac{1}{2}\bigl([\mathrm{d}\omega\wedge\omega] - [\omega\wedge\mathrm{d}\omega]\bigr) = [\mathrm{d}\omega\wedge\omega].
$$

两端施加水平投影 $h^*$，由于 $h^*$ 与外积及 ${\mathfrak{g}}$-括号相容且 $h^*\omega = 0$，立刻得到

$$
D\Omega = h^*\mathrm{d}\Omega = [h^*\mathrm{d}\omega \wedge h^*\omega] = [\Omega\wedge 0] = 0.
$$

再由命题 15.7 的公式 (15.6)（取伴随表示 $\rho=\operatorname{Ad}$，故 $\rho_*=\operatorname{ad}$）即得 $\mathrm{d}\Omega + [\omega\wedge\Omega] = D\Omega = 0$，拉回到 $U_\alpha$ 便是 $\mathrm{d} F_\alpha + [A_\alpha\wedge F_\alpha] = 0$。 $\blacksquare$

> [!WARNING] 规范势不是张量，曲率才是张量；平坦不等于平凡
> 变换律 (15.5) 中的非齐次项 $g_{\alpha\beta}^{-1}\mathrm{d} g_{\alpha\beta}$ 表明规范势 $A_\alpha$ *不是*底流形上的张量场（$\operatorname{Ad} P$-值 1-形式），因此在单点令 $A_\alpha(x)=0$ 没有任何几何不变意义（总可通过局部规范变换做到）；相反，曲率 $F_\alpha$ 服从齐次变换 (15.11)，是真正的整体张量 $F_A\in\Omega^2(M;\operatorname{Ad} P)$。
>
> 另一常见误区是把“曲率为零（平坦联络）”等同于“联络平凡”。在圆周 $S^1 = {\mathbb{R}}/2\pi{\mathbb{Z}}$ 的平凡 $\mathrm{U}(1)$-丛上，常值势 $A = i\lambda\,\mathrm{d}\theta$（$\lambda\in{\mathbb{R}}$）处处满足 $F = \mathrm{d} A = 0$，但绕 $S^1$ 一周的平行移动给出相位 $e^{-2\pi i\lambda}$：仅当 $\lambda\in{\mathbb{Z}}$ 时它才规范等价于零联络 $A=0$（这正是电磁学 Aharonov–Bohm 效应的几何本质）。

现在讨论平行移动与完整群。给定底流形上的分段光滑曲线 $\gamma\colon [0,1]\to M$ 及初始点 $p_0\in P_{\gamma(0)}$，称曲线 $\tilde\gamma\colon [0,1]\to P$ 为 $\gamma$ 的**水平提升**，若 $\pi\circ\tilde\gamma = \gamma$、$\tilde\gamma(0)=p_0$ 且 $\omega(\dot{\tilde\gamma}(t)) = 0$。若 $\gamma([0,1])\subset U_\alpha$，在局部平凡化下写 $\tilde\gamma(t) = s_\alpha(\gamma(t))\cdot g(t)$，则水平条件 $\omega(\dot{\tilde\gamma})=0$ 化为 $G$ 上的一阶常微分方程

$$
g(t)^{-1}\dot g(t) + \operatorname{Ad}_{g(t)^{-1}}A_\alpha(\dot\gamma(t)) = 0,
$$

矩阵群情形即 $\dot g(t) + A_\alpha(\dot\gamma(t)) g(t) = 0$。因 $G$ 是李群，该线性的右平移不变方程在任意有限区间 $[0,1]$ 上存在唯一整体解；对一般曲线覆以有限个平凡化开集拼接，即得水平提升的存在唯一性，从而定义 $G$-等变的**平行移动** $\Pi_\gamma\colon P_{\gamma(0)}\to P_{\gamma(1)}$（$\Pi_\gamma(p_0) = \tilde\gamma(1)$）。

> [!NOTE] 定义 15.13（完整群与受限完整群）
> 固定 $p_0\in P$，令 $x_0=\pi(p_0)$。主联络 $\omega$ 在 $p_0$ 处的**完整群**定义为
>
> $$
> \operatorname{Hol}_{p_0}(\omega) \coloneqq \bigl\{g\in G \mid \exists\text{ 闭路 }\gamma\text{ 基于 }x_0,\; \Pi_\gamma(p_0) = p_0\cdot g\bigr\},
> $$
>
> 仅取底流形中可缩闭路所成的正规子群称为**受限完整群** $\operatorname{Hol}^0_{p_0}(\omega)$（当主丛取为黎曼流形的定向标准正交标架丛时，本定义即退化为第 4 章定义 4.17 的黎曼完整群）。

不难验证 $\operatorname{Hol}_{p_0}(\omega)$ 是 $G$ 的子群（由曲线拼接与逆行），且改换基点 $p_0\mapsto p_0\cdot h$ 使完整群共轭为 $h^{-1}\operatorname{Hol}_{p_0}(\omega)h$。对连通底流形 $M$，记 $P(p_0)\subset P$ 为所有能用水平分段光滑曲线与 $p_0$ 相连的点之集合（称为**完整约化子丛**）。

> [!IMPORTANT] 定理 15.14（Ambrose–Singer 完整群定理）
> 设 $M$ 连通且 $p_0\in P$。则 $\operatorname{Hol}_{p_0}(\omega)$ 是 $G$ 的浸入李子群，其单位连通分支恰为 $\operatorname{Hol}^0_{p_0}(\omega)$；并且其李代数 ${\mathfrak{h}} \coloneqq \operatorname{Lie}(\operatorname{Hol}_{p_0}(\omega))\subset{\mathfrak{g}}$ 恰好由曲率在完整子丛上的全体取值张成：
>
> $$
> {\mathfrak{h}} = \operatorname{span}_{{\mathbb{R}}}\bigl\{\Omega_q(u,v) \;\big|\; q\in P(p_0),\; u,v\in H_q P\bigr\}. \tag{15.13}
> $$

**证明.** （概要与核心构造）记 ${\mathfrak{h}}'$ 为 (15.13) 右端所张成的子空间。先证 ${\mathfrak{h}}'\subset{\mathfrak{h}}$：由约化定理，$P(p_0)$ 是以 $H = \operatorname{Hol}_{p_0}(\omega)$ 为结构群的主子丛，且对任意 $q\in P(p_0)$ 有 $H_q P \subset T_q P(p_0)$。因此联络 $\omega$ 限制到 $P(p_0)$ 上只取 ${\mathfrak{h}}$ 值，从而其曲率 $\Omega|_{P(p_0)} = \mathrm{d}(\omega|_{P(p_0)}) + \frac{1}{2}[\omega|_{P(p_0)}\wedge\omega|_{P(p_0)}]$ 必取 ${\mathfrak{h}}$ 值，即 ${\mathfrak{h}}'\subset{\mathfrak{h}}$。

为证反向包含 ${\mathfrak{h}}\subset{\mathfrak{h}}'$，首先注意到 ${\mathfrak{h}}'$ 是 $\operatorname{Ad}_H$-不变的（因 $R_h^*\Omega = \operatorname{Ad}_{h^{-1}}\Omega$ 且 $P(p_0)$ 在 $H$ 下不变），故 ${\mathfrak{h}}'$ 是 ${\mathfrak{h}}$ 的理想。在 $P(p_0)$ 上构造分布 $\mathcal{D}_q \coloneqq H_q P \oplus \{X^\#_q \mid X\in{\mathfrak{h}}'\}\subset T_q P(p_0)$。需验证 $\mathcal{D}$ 对合（可积）：

- 若 $X,Y\in{\mathfrak{h}}'$，则 $[X^\#, Y^\#]=[X,Y]^\#\in\mathcal{D}$；
- 若 $u\in HP$、$X\in{\mathfrak{h}}'$，已证 $[X^\#,u]\in HP\subset\mathcal{D}$；
- 若 $u,v\in HP$，由 $\omega([u,v]) = -\Omega(u,v)\in{\mathfrak{h}}'$ 知 $[u,v]$ 的铅直分量恰为 $(-\Omega(u,v))^\#\in\mathcal{D}$，而水平分量自然在 $HP\subset\mathcal{D}$ 中，故 $[u,v]\in\mathcal{D}$。

由 Frobenius 定理，过 $p_0$ 存在 $\mathcal{D}$ 的唯一极大积分流形 $N\subset P(p_0)$。因 $H_q P\subset\mathcal{D}_q$，任意从 $p_0$ 出发的水平曲线必完全落在 $N$ 内，从而 $P(p_0)\subset N$，故 $N = P(p_0)$ 且 $\mathcal{D}_q = T_q P(p_0)$。比较铅直子空间维数得 $\dim{\mathfrak{h}}' = \dim{\mathfrak{h}}$，因此 ${\mathfrak{h}}' = {\mathfrak{h}}$。 $\blacksquare$

## 15.3 规范变换群、Yang–Mills 作用量与瞬子

在物理场论与四维拓扑中，联络并非独立观测量，通过改变局部标架而彼此等价的联络构成同一几何状态。

> [!NOTE] 定义 15.15（规范变换群）
> 主 $G$-丛 $\pi\colon P\to M$ 的**规范变换群** ${\mathcal{G}}(P)$ 是覆盖 $\mathrm{id}_M$ 的 $G$-等变丛自同构群：
>
> $$
> {\mathcal{G}}(P) \coloneqq \bigl\{\Phi\in\operatorname{Diff}(P) \mid \pi\circ\Phi = \pi,\; \Phi(p\cdot g) = \Phi(p)\cdot g\bigr\}.
> $$

对任意 $\Phi\in{\mathcal{G}}(P)$，必存在唯一光滑映射 $\varphi\colon P\to G$ 使 $\Phi(p) = p\cdot\varphi(p)$，且等变性等价于 $\varphi(p\cdot g) = g^{-1}\varphi(p)g$。记伴随群丛 $\mathrm{Ad}_G P \coloneqq P\times_{\mathrm{Conj}} G$，则 ${\mathcal{G}}(P)\cong \Gamma(M,\mathrm{Ad}_G P)$，其形式李代数为 $\Omega^0(M;\operatorname{Ad} P)$。规范变换 $\Phi\in{\mathcal{G}}(P)$ 通过拉回右作用在 $\mathcal{A}(P)$ 上：$\omega \mapsto \Phi^*\omega$。在局部截面 $s_\alpha$ 下记 $u_\alpha = \varphi\circ s_\alpha\colon U_\alpha\to G$，由命题 15.5 同样推导得

$$
u^* A_\alpha = u_\alpha^{-1} A_\alpha u_\alpha + u_\alpha^{-1}\mathrm{d} u_\alpha, \qquad
  F_{u^*A} = u^{-1} F_A u. \tag{15.14}
$$

若改用左作用记号 $g = u^{-1}$，则写作 $g\cdot A_\alpha = g_\alpha A_\alpha g_\alpha^{-1} - (\mathrm{d} g_\alpha)g_\alpha^{-1}$ 与 $F_{g\cdot A} = g F_A g^{-1}$。

下设 $(M,g)$ 为闭定向四维黎曼流形，$G$ 为紧李群（具体取 $G=\mathrm{SU}(n)$，${\mathfrak{g}}={\mathfrak{su}}(n)$ 为无迹反 Hermite 矩阵空间），在 ${\mathfrak{g}}$ 上取 $\operatorname{Ad}$-不变正定内积 $\langle X,Y\rangle_{{\mathfrak{g}}} \coloneqq -\operatorname{tr}(XY) = \operatorname{tr}(X^\dagger Y)$。结合黎曼度量 $g$ 及 Hodge 星算子 $*$（在定向正交余标架 $\{e^1,e^2,e^3,e^4\}$ 下 $*(e^1\wedge e^2)=e^3\wedge e^4$），对任意 $\alpha,\beta\in\Omega^k(M;\operatorname{Ad} P)$ 定义逐点内积与 $L^2$ 内积：

$$
\langle\alpha,\beta\rangle\,\mathrm{d}\operatorname{Vol} \coloneqq -\operatorname{tr}(\alpha\wedge *\beta), \qquad
  (\alpha,\beta)_{L^2} \coloneqq \int_M \langle\alpha,\beta\rangle\,\mathrm{d}\operatorname{Vol}.
$$

容易核对，对 2-形式 $\alpha = \sum_{1\le i<j\le 4}\alpha_{ij}\,e^i\wedge e^j$，有 $-\operatorname{tr}(\alpha\wedge *\alpha) = \sum_{i<j}|\alpha_{ij}|_{{\mathfrak{g}}}^2\,\mathrm{d}\operatorname{Vol} = |\alpha|^2\,\mathrm{d}\operatorname{Vol}$。

> [!NOTE] 定义 15.16（Yang–Mills 泛函）
> 定义 $\mathcal{A}(P)$ 上的**Yang–Mills 作用量（泛函）**为
>
> $$
> \mathcal{YM}(A) \coloneqq \frac{1}{2}\int_M |F_A|^2\,\mathrm{d}\operatorname{Vol} = -\frac{1}{2}\int_M \operatorname{tr}(F_A\wedge *F_A). \tag{15.15}
> $$

由于内积 $\operatorname{Ad}$-不变且 $F_{u^*A} = u^{-1}F_A u$，$\mathcal{YM}(A)$ 在整个规范变换群 ${\mathcal{G}}(P)$ 下严格不变。

> [!IMPORTANT] 定理 15.17（Yang–Mills 方程的变分推导）
> 设 $M$ 为闭定向黎曼流形，联络 $A\in\mathcal{A}(P)$ 是 $\mathcal{YM}$ 的临界点，当且仅当它满足二阶非线性偏微分方程（**Yang–Mills 方程**）
>
> $$
> \mathrm{d}_A *F_A = 0 \qquad (\text{等价地 } \mathrm{d}_A^* F_A = 0). \tag{15.16}
> $$

**证明.** 由推论 15.6，$\mathcal{A}(P)$ 是仿射空间，求一阶变分只需考察直线 $A_t = A + t a$，其中 $a\in\Omega^1(M;\operatorname{Ad} P)$。局部展开曲率得

$$
F_{A+ta} = \mathrm{d}(A+ta) + \frac{1}{2}[A+ta\wedge A+ta]
  = F_A + t\,\mathrm{d}_A a + \frac{t^2}{2}[a\wedge a],
$$

其中 $\mathrm{d}_A a = \mathrm{d} a + [A\wedge a]$。对 $\mathcal{YM}(A_t)$ 在 $t=0$ 处求导，并利用 $\operatorname{tr}(\alpha\wedge *\beta) = \operatorname{tr}(\beta\wedge *\alpha)$，得

$$
\left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0}\mathcal{YM}(A+ta)
  = -\int_M \operatorname{tr}(\mathrm{d}_A a \wedge *F_A).
$$

在任意平凡化开集上，对 1-形式 $a$ 与 $(n-2)$-形式 $*F_A$ 运用迹的循环对称性及分次 Leibniz 律：因 $\operatorname{tr}([A\wedge a]\wedge *F_A) = \operatorname{tr}(a\wedge [A\wedge *F_A])$（检验：记 $A=\eta_1 X,\, a=\eta_2 Y,\, *F_A = \eta_3 Z$，其中 $\eta_1,\eta_2$ 为 1-形式，则 $(\eta_1\wedge\eta_2\wedge\eta_3)\operatorname{tr}([X,Y]Z) = (-\eta_2\wedge\eta_1\wedge\eta_3)\operatorname{tr}(Y[Z,X]) = (\eta_2\wedge\eta_1\wedge\eta_3)\operatorname{tr}(Y[X,Z])$），从而

$$
\mathrm{d}\operatorname{tr}(a\wedge *F_A) = \operatorname{tr}(\mathrm{d}_A a\wedge *F_A) - \operatorname{tr}(a\wedge \mathrm{d}_A *F_A).
$$

由于 $\operatorname{tr}(a\wedge *F_A)$ 是整体 $(n-1)$-形式且 $\partial M = \varnothing$，由 Stokes 定理（第 3.2 节）得 $\int_M \mathrm{d}\operatorname{tr}(a\wedge *F_A) = 0$，于是

$$
\left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0}\mathcal{YM}(A+ta)
  = -\int_M \operatorname{tr}(a\wedge \mathrm{d}_A *F_A) = (a, \mathrm{d}_A^* F_A)_{L^2},
$$

其中形式伴随 $\mathrm{d}_A^* = -*\mathrm{d}_A*$（偶维上对 2-形式）。因 $a\in\Omega^1(M;\operatorname{Ad} P)$ 任意且内积非退化，变分恒为零当且仅当 $\mathrm{d}_A *F_A = 0$。 $\blacksquare$

当 $G = \mathrm{U}(1)$ 时李括号恒零，此时 Bianchi 恒等式 $\mathrm{d} F = 0$ 与 Yang–Mills 方程 $\mathrm{d} *F = 0$ 合在一起正是四维时空上的无源 Maxwell 方程组。对非阿贝尔群 $G = \mathrm{SU}(n)$，四维流形上 Hodge 星算子的特殊性质使 Yang–Mills 方程具有一类一阶解。

在定向四维流形 $(M^4, g)$ 上，Hodge 星算子在 2-形式上满足 $*^2 = (-1)^{2(4-2)} = +1$，由此诱导正交特征分解

$$
\Omega^2(M;\operatorname{Ad} P) = \Omega^2_+(M;\operatorname{Ad} P) \oplus \Omega^2_-(M;\operatorname{Ad} P), \qquad
  *\alpha^\pm = \pm\alpha^\pm,
$$

分别称为**自对偶**（SD）与**反自对偶**（ASD）2-形式。任意曲率分解为 $F_A = F_A^+ + F_A^-$，其中 $F_A^\pm = \frac{1}{2}(F_A \pm *F_A)$。因 2-形式外积可交换且 $\operatorname{tr}(XY)=\operatorname{tr}(YX)$，交叉项满足 $-\operatorname{tr}(F_A^+\wedge *F_A^-) = \operatorname{tr}(F_A^+\wedge F_A^-) = \operatorname{tr}(F_A^-\wedge F_A^+) = \operatorname{tr}(F_A^-\wedge *F_A^+)$，即 $\operatorname{tr}(F_A^+\wedge F_A^-) = 0$。

> [!IMPORTANT] 定理 15.18（拓扑能量下界（BPS 界）与瞬子方程）
> 设 $(M^4, g)$ 为闭定向四维黎曼流形，$P\to M$ 为主 $\mathrm{SU}(n)$-丛。定义拓扑荷（第 16 章将证明它是第二 Chern 数的相反数，恒为整数且与联络无关）
>
> $$
> k \coloneqq -\frac{1}{8\pi^2}\int_M \operatorname{tr}(F_A\wedge F_A) \in {\mathbb{Z}}. \tag{15.17}
> $$
>
> 则对任意联络 $A\in\mathcal{A}(P)$ 成立**BPS 能量下界**
>
> $$
> \mathcal{YM}(A) = \frac{1}{2}\int_M \bigl(|F_A^+|^2 + |F_A^-|^2\bigr)\,\mathrm{d}\operatorname{Vol} \ge 4\pi^2 |k|. \tag{15.18}
> $$
>
> 等号成立当且仅当 $A$ 满足一阶**瞬子方程**：当 $k\ge 0$ 时为自对偶方程 $F_A = *F_A$（$F_A^-=0$）；当 $k\le 0$ 时为反自对偶方程 $F_A = -*F_A$（$F_A^+=0$）。凡满足 $F_A = \pm *F_A$ 的联络必自动满足二阶 Yang–Mills 方程 $\mathrm{d}_A *F_A = 0$。

**证明.** 利用正交分解 $F_A = F_A^+ + F_A^-$ 与 $\operatorname{tr}(F_A^+\wedge F_A^-)=0$，分别计算能量与拓扑荷：

$$
\begin{aligned}
\mathcal{YM}(A)
  &= -\frac{1}{2}\int_M \operatorname{tr}\bigl(F_A^+\wedge *F_A^+ + F_A^-\wedge *F_A^-\bigr) \\
  &= \frac{1}{2}\int_M \bigl(|F_A^+|^2 + |F_A^-|^2\bigr)\,\mathrm{d}\operatorname{Vol}, \\
  8\pi^2 k
  &= -\int_M \operatorname{tr}\bigl(F_A^+\wedge F_A^+ + F_A^-\wedge F_A^-\bigr) \\
  &= -\int_M \operatorname{tr}\bigl(F_A^+\wedge *F_A^+ - F_A^-\wedge *F_A^-\bigr) \\
  &= \int_M \bigl(|F_A^+|^2 - |F_A^-|^2\bigr)\,\mathrm{d}\operatorname{Vol}.
\end{aligned}
$$

因此，无论符号如何均有

$$
\mathcal{YM}(A) \mp 4\pi^2 k = \int_M |F_A^\mp|^2\,\mathrm{d}\operatorname{Vol} \ge 0,
$$

合并即得 (15.18)。等号当且仅当 $F_A^- \equiv 0$（此时 $k\ge 0$，$*F_A = F_A$）或 $F_A^+ \equiv 0$（此时 $k\le 0$，$*F_A = -F_A$）时取到。最后，若 $F_A = \pm *F_A$，由第二 Bianchi 恒等式（定理 15.12）立刻有 $\mathrm{d}_A *F_A = \pm \mathrm{d}_A F_A = 0$。 $\blacksquare$

#### 例 15.19（$S^4 = {\mathbb{R}}^4\cup\{\infty\}$ 上的 BPST 1-瞬子）

将 ${\mathbb{R}}^4$ 与四元数体 ${\mathbb{H}}$ 等同：$x = x_0 + x_1\mathbf{i} + x_2\mathbf{j} + x_3\mathbf{k}$，共轭 $\bar x = x_0 - x_1\mathbf{i} - x_2\mathbf{j} - x_3\mathbf{k}$，模方 $r^2 = |x|^2 = x\bar x$。把纯虚四元数 $\Im{\mathbb{H}}$ 通过 $\mathbf{i}\mapsto -i\sigma_1,\; \mathbf{j}\mapsto -i\sigma_2,\; \mathbf{k}\mapsto -i\sigma_3$ 等同于 ${\mathfrak{su}}(2)$（其中 $\sigma_1,\sigma_2,\sigma_3$ 为 Pauli 矩阵，且 $-\operatorname{tr}((-i\sigma_a)^2) = 2$）。给定尺度参数 $\lambda > 0$，定义 ${\mathbb{R}}^4$ 上的 ${\mathfrak{su}}(2)$-值规范势（**BPST 1-瞬子**）

$$
A(x) \coloneqq \Im\left(\frac{x\,\mathrm{d}\bar x}{|x|^2 + \lambda^2}\right). \tag{15.19}
$$

记 $f(r) = (r^2+\lambda^2)^{-1}$ 与 $u = x\,\mathrm{d}\bar x$。因 $\Re(u) = \frac{1}{2}(x\,\mathrm{d}\bar x + (\mathrm{d} x)\bar x) = r\,\mathrm{d} r$，故 $A = f(u - r\,\mathrm{d} r)$。注意到 $f(r)r\,\mathrm{d} r$ 是恰当 1-形式且标量 1-形式 $r\,\mathrm{d} r$ 与 $u$ 外积反交换，故 $(u - r\,\mathrm{d} r)\wedge(u - r\,\mathrm{d} r) = u\wedge u$。又由 $x\,\mathrm{d}\bar x = 2r\,\mathrm{d} r - (\mathrm{d} x)\bar x$ 得 $u\wedge u = 2r\,\mathrm{d} r\wedge x\,\mathrm{d}\bar x - r^2\,\mathrm{d} x\wedge\mathrm{d}\bar x$。利用 $\mathrm{d} f = -2rf^2\,\mathrm{d} r$ 计算曲率：

$$
\begin{aligned}
F &= \mathrm{d} A + A\wedge A \\
    &= \bigl(-2rf^2\,\mathrm{d} r\wedge u + f\,\mathrm{d} x\wedge\mathrm{d}\bar x\bigr)
     + \bigl(2rf^2\,\mathrm{d} r\wedge u - r^2 f^2\,\mathrm{d} x\wedge\mathrm{d}\bar x\bigr) \\
    &= (f - r^2 f^2)\,\mathrm{d} x\wedge\mathrm{d}\bar x
     = \frac{\lambda^2}{(|x|^2 + \lambda^2)^2}\,\mathrm{d} x\wedge\mathrm{d}\bar x.
\end{aligned}
$$

直接展开 $\mathrm{d} x\wedge\mathrm{d}\bar x$ 可见其三虚部分别为 $-2(\mathrm{d} x_0\wedge\mathrm{d} x_1 + \mathrm{d} x_2\wedge\mathrm{d} x_3)$、$-2(\mathrm{d} x_0\wedge\mathrm{d} x_2 - \mathrm{d} x_1\wedge\mathrm{d} x_3)$ 与 $-2(\mathrm{d} x_0\wedge\mathrm{d} x_3 + \mathrm{d} x_1\wedge\mathrm{d} x_2)$，全为自对偶 2-形式，故 $*F = +F$。逐点曲率模方为 $|F(x)|^2 = 6\cdot 4\cdot 2\,\lambda^4/(r^2+\lambda^2)^4 = 48\lambda^4/(r^2+\lambda^2)^4$，于是在 ${\mathbb{R}}^4$ 上积分（$\operatorname{Vol}(S^3)=2\pi^2$）得

$$
\mathcal{YM}(A) = \frac{1}{2}\cdot 48\lambda^4\cdot 2\pi^2 \int_0^\infty \frac{r^3\,\mathrm{d} r}{(r^2+\lambda^2)^4} = 48\pi^2\cdot\frac{1}{12} = 4\pi^2,
$$

故拓扑荷 $k = +1$。当 $|x|\to\infty$ 时，$A(x) \sim \frac{x}{|x|}\mathrm{d}\bigl(\frac{\bar x}{|x|}\bigr) = g^{-1}\mathrm{d} g$，其中 $g(x) = \bar x/|x|\colon S^3\to \mathrm{SU}(2)$ 为度数为 $-1$ 的映射；因此借由粘合函数 $g$，该联络光滑延拓到 $S^4 = {\mathbb{R}}^4\cup\{\infty\}$ 上的非平凡四元数 Hopf $\mathrm{SU}(2)$-丛。若以 $\bar x\,\mathrm{d} x$ 取代 $x\,\mathrm{d}\bar x$，则得反自对偶瞬子 $*F = -F$，其 $k=-1$（$c_2 = +1$），改变瞬子中心 $x_0\in{\mathbb{R}}^4$ 与尺度 $\lambda>0$ 构成 5 维开球模空间——这正是第 13.3 节 Donaldson 四维光滑不变量理论的原型。

在复几何与代数几何中，四维反自对偶瞬子方程具有深刻的高维推广与二维约化，分别通向 **Hermite–Einstein 联络**与 **Higgs 丛**理论。设 $(M^{2m},\omega)$ 为复 $m$ 维紧致 Kähler 流形（详见第 18 章），$E\to M$ 为秩 $r$ 全纯向量丛。定义 $E$ 的 **$\omega$-度数**与**斜率**（slope）为

$$
\deg_\omega(E) \coloneqq \int_M c_1(E)\wedge\omega^{m-1},
  \qquad
  \mu(E) \coloneqq \frac{\deg_\omega(E)}{\operatorname{rank} E}.
$$

称 $E$ 为**$\omega$-斜率稳定**（slope-stable），若对 $E$ 的任意非零真凝聚子层 $\mathcal{F}\subset E$（$0<\operatorname{rank}\mathcal{F}<\operatorname{rank} E$）皆满足 $\mu(\mathcal{F}) < \mu(E)$；称 $E$ 为**多稳定**（polystable），若它是若干具有相同斜率的稳定全纯向量丛之直和。另一方面，对 $E$ 上任意 Hermite 纤维度规 $h$，存在唯一与全纯结构（$\mathrm{d}_A^{0,1}=\bar{\partial}_E$）及度规 $h$ 同时相容的 **Chern 联络** $A_h$，其曲率 $F_{A_h}\in\Omega^{1,1}(M;\operatorname{End} E)$。若 $h$ 满足下列关于度规的二阶非线性椭圆方程（**Hermite–Einstein** 或 **Hermite Yang–Mills 方程**）

$$
i\Lambda_\omega F_{A_h} = \lambda\,\mathrm{id}_E,
  \qquad \lambda = \frac{2\pi}{(m-1)!\,\operatorname{Vol}(M)}\,\mu(E), \tag{15.20}
$$

其中 $\Lambda_\omega$ 为第 18.2 节的 Kähler 对偶 Lefschetz 缩并算子，则称 $h$ 为 $E$ 上的**Hermite–Einstein 度规**。特别地，在 Kähler 曲面（$m=2$）上，当 $c_1(E)=0$ 时 $\lambda=0$，方程 $F_A^{0,2}=0$ 与 $\Lambda_\omega F_A=0$ 合并起来恰好等价于 $F_A$ 为本原 $(1,1)$-形式——由第 18.2 节 Hodge 星算子作用可知这正是反自对偶瞬子方程 $F_A^+ = 0$。

> [!IMPORTANT] 定理 15.20（Donaldson–Uhlenbeck–Yau（Hitchin–Kobayashi）对应）
> 设 $(M^{2m},\omega)$ 为紧致 Kähler 流形，$E\to M$ 为全纯向量丛。则 $E$ 容许 Hermite–Einstein 度规，当且仅当 $E$ 是 $\omega$-斜率多稳定的；进一步，当 $E$ 稳定时该度规在正实常数倍意义下唯一。

当 $m=1$（紧 Riemann 曲面 $\Sigma_g$）且 $\deg(E)=0$ 时，$\lambda=0$ 迫使 $F_{A_h}=0$，定理 15.20 退化为经典的**Narasimhan–Seshadri 定理**：秩 $r$ 的零度稳定全纯向量丛的同构类与基本群不可约酉表示 $\pi_1(\Sigma_g)\to\mathrm{U}(r)$ 的共轭类一一对应。若把四维反自对偶方程沿两个平移不变方向作维数约化至二维 Riemann 曲面 $\Sigma_g$（$g\ge 2$），余下两个规范势分量合并为全纯辅助场，便得 Hitchin 的自对偶方程与 Higgs 丛理论：

> [!NOTE] 定义 15.21（Higgs 丛与 Hitchin 自对偶方程）
> 设 $\Sigma_g$ 为亏格 $g\ge 2$ 的紧 Riemann 曲面，$K_{\Sigma_g} = \Lambda^{1,0}T^*\Sigma_g$ 为其典范全纯线丛。
>
> 1. 一个**Higgs 丛**（Higgs bundle）是二元组 $(E,\Phi)$，其中 $E\to\Sigma_g$ 为全纯向量丛，$\Phi\in H^0(\Sigma_g,\operatorname{End}(E)\otimes K_{\Sigma_g})$ 为全纯 $\operatorname{End}(E)$-值 $(1,0)$-形式（称为 **Higgs 场**；在一般复 $m$ 维 Kähler 流形上还须满足可积条件 $\Phi\wedge\Phi=0$）。若对一切保持 $\Phi$ 不变（$\Phi(F)\subseteq F\otimes K_{\Sigma_g}$）的非零真全纯子丛 $F\subset E$ 皆有 $\mu(F)<\mu(E)$，则称 $(E,\Phi)$ 稳定。
> 2. 在 $E$ 上配备 Hermite 度规 $h$（记 Chern 联络为 $A$，$\Phi$ 的 Hermite 共轭为 $\Phi^{*_h}\in\Omega^{0,1}(\Sigma_g;\operatorname{End} E)$），如下耦合非线性方程组称为 **Hitchin 自对偶方程**：
>
> $$
> F_A + \bigl[\Phi, \Phi^{*_h}\bigr] = 0, \qquad \bar{\partial}_A \Phi = 0. \tag{15.21}
> $$

> [!IMPORTANT] 定理 15.22（Hitchin–Simpson 非阿贝尔 Hodge 对应）
> 设 $\Sigma_g$ 为亏格 $g\ge 2$ 的紧 Riemann 曲面，在秩 $r$ 复向量丛 $E\to\Sigma_g$ 上，以下三类对象的等价类之间存在典范一一对应，它在全模空间上诱导同胚，并在稳定 Higgs 丛与不可约平坦联络构成的光滑开轨迹上升级为实解析微分同胚；该对应亦推广至一般紧致 Kähler 流形上满足 $c_1(E)=c_2(E)=0$ 的情形：
>
> 1. 零度多稳定 Higgs 丛 $(E,\Phi)$；
> 2. Hitchin 方程 (15.21) 的解 $(A,\Phi)$ 模去酉规范变换；
> 3. $E$ 上的完全可约平坦 $\mathrm{GL}_r({\mathbb{C}})$-联络 $\nabla \coloneqq \mathrm{d}_A + \Phi + \Phi^{*_h}$（等价于基本群的半单复表示 $\rho\colon\pi_1(\Sigma_g)\to\mathrm{GL}_r({\mathbb{C}})$）。

在 $\Sigma_g$ 上直接展开得 $\nabla^2 = (F_A + [\Phi,\Phi^{*_h}]) + (\mathrm{d}'_A\Phi^{*_h} + \bar{\partial}_A\Phi)$；结合调和度规条件 $\mathrm{d}_A^*(\Phi+\Phi^{*_h})=0$（等价于 $\mathrm{d}'_A\Phi^{*_h}-\bar{\partial}_A\Phi=0$），即见 Hitchin 方程等价于 $\nabla$ 平坦且度规 $h$ 调和（特别地，由 $\bar{\partial}_A\Phi=0$ 取共轭立得 $\mathrm{d}'_A\Phi^{*_h}=0$，故 Hitchin 解必给出平坦联络）。进一步，取 Higgs 场特征多项式系数诱导出**Hitchin 纤维化** $\mathcal{M}_{\mathrm{Higgs}} \to \bigoplus_{j=1}^r H^0(\Sigma_g, K_{\Sigma_g}^{\otimes j})$。由于零度高秩模空间在严格多稳定对象处存在奇点，光滑超 Kähler 度规与代数完全可积系统结构定义于稳定 Higgs 丛构成的光滑开轨迹之上；若转而考察秩 $r$ 与度数 $d$ 互素的扭曲模空间，则一切半稳定对象皆稳定，整个模空间皆为光滑超 Kähler 流形。这一结构将规范场论、辛几何与表示簇深层融为一体。

> [!NOTE] 无坐标整体观、局部规范势与跨章贯通
> 主丛联络展现了一个贯通全卷的双重框架：
>
> - **无坐标 vs.\ 坐标**：在总空间 $P$ 上，联络 $\omega$ 与曲率 $\Omega = \mathrm{d}\omega + \frac{1}{2}[\omega\wedge\omega]$ 均为整体对象，Bianchi 恒等式 $D\Omega=0$ 仅是三行代数推论；在底流形 $M$ 上，局部势 $A_\alpha$ 便于直接计算，但需在交叠上附带非齐次项 $g_{\alpha\beta}^{-1}\mathrm{d} g_{\alpha\beta}$。
> - **跨章桥梁**：当 $G=\mathrm{SO}(n)$ 且 $P=F_{\mathrm{SO}}(M)$ 时，一般主丛联络对应第 4 章的度规相容联络，而唯一满足无挠条件 $\Theta = \mathrm{d}\theta + \omega\wedge\theta = 0$ 的主丛联络正回归为 Levi-Civita 联络；当曲率代入不变多项式，第 16 章的 Chern–Weil 理论便从曲率提取出与联络无关的拓扑示性类（如式 (15.17) 中的整数荷 $k$）；而瞬子方程 $F_A^+ = 0$ 的线性化椭圆复形（习题 15.5）的指标可借助第 19 章的 Atiyah–Singer 指标定理算出，给出 Donaldson 模空间的期望维数（$G = \mathrm{SU}(2)$ 时为 $8c_2(P) - 3(1 - b_1 + b_2^+)$）。

## 15.4 数值实验：二维非阿贝尔 $\mathrm{SU}(2)$ 格点规范场与 Wilson 作用量

将连续规范理论离散化到格点上时，若直接用差分代替导数离散化势 $A_\mu(x)$，局部规范不变性将被破坏。Wilson 的关键几何洞察是用*沿有向格点边的平行移动*（链变量 $U_\mu(x)\in G$）取代联络 1-形式本身。

——

#### 格点链变量、Wilson 圈不变性与非阿贝尔曲率极限

在间距为 $a = 2\pi/N$ 的二维周期正方格点 $({\mathbb{Z}}/N{\mathbb{Z}})^2$ 上，每条有向边 $(x, x+\hat\mu)$（$\mu\in\{1,2\}$）承载一个群元 $U_\mu(x)\in\mathrm{SU}(2)$。依照上文水平提升方程，取 $U_\mu(x)$ 表示从 $x+\hat\mu$ 回到 $x$ 的平行移动。按逆时针次序列出单位小方格（plaquette）的四条边，得到相应完整群元的逆

$$
W_\square(x) \coloneqq U_1(x)\, U_2(x+\hat 1)\, U_1(x+\hat 2)^\dagger\, U_2(x)^\dagger \in \mathrm{SU}(2),
$$

其**Wilson 作用量**定义为 $S_W(U) \coloneqq \sum_x \bigl(1 - \frac{1}{2}\Re\operatorname{tr} W_\square(x)\bigr)$。在任意局部规范变换 $g\colon ({\mathbb{Z}}/N{\mathbb{Z}})^2\to\mathrm{SU}(2)$ 作用 $U_\mu(x)\mapsto g(x)U_\mu(x)g(x+\hat\mu)^\dagger$ 下，相邻端点群元两两抵消，$W_\square(x)\mapsto g(x)W_\square(x)g(x)^\dagger$，故任意闭合 Wilson 圈的迹 $\operatorname{tr} W_C$ 与 $S_W$ 在有限格距下仍*严格规范不变*。

给定光滑周期 ${\mathfrak{su}}(2)$-势 $A_\mu(x)$，取中点指数 $U_\mu(x) = \exp\bigl(a A_\mu(x+\frac{a}{2}\hat\mu)\bigr)$。由 Baker–Campbell–Hausdorff 公式，在方格中心 $x_c = x + \frac{a}{2}(\hat 1+\hat 2)$ 处展开得

$$
W_\square(x) = \exp\bigl(a^2 F_{12}(x_c) + O(a^3)\bigr), \quad
  F_{12} = \partial_1 A_2 - \partial_2 A_1 + [A_1, A_2],
$$

于是 $\frac{1}{a^2}\log W_\square(x)$ 以 $O(a)$ 阶逼近完整非阿贝尔曲率 $F_{12}(x_c)$（若漏掉交换子 $[A_1,A_2]$ 则产生 $O(1)$ 恒定误差）；而取迹消去基点平移的 $O(a^3)$ 换位项后，规范不变密度 $\frac{1}{a^4}(1 - \frac{1}{2}\Re\operatorname{tr} W_\square)$ 与重标作用量 $\frac{1}{a^2}S_W$ 分别以 $O(a^2)$ 阶收敛至 $-\frac{1}{4}\operatorname{tr}(F_{12}(x_c)^2)$ 与 $-\frac{1}{4}\int_{T^2}\operatorname{tr}(F_{12}^2)\,\mathrm{d} x\,\mathrm{d} y = \frac{1}{2}\mathcal{YM}(A)$（二维时 $|F_A|^2 = -\operatorname{tr}(F_{12}^2)$，故按定义式 (15.15) 有 $\mathcal{YM}(A) = -\frac{1}{2}\int_{T^2}\operatorname{tr}(F_{12}^2)\,\mathrm{d} x\,\mathrm{d} y$；Wilson 作用量的标准归一化恰差因子 $\frac{1}{2}$）。

——

以下纯 `numpy`/`scipy` 代码首先在 $8\times 8$ 随机 $\mathrm{SU}(2)$ 格点上验证局部规范变换不变性，随后在非阿贝尔势 $A_1 = -i(0.6\cos y\,\sigma_1 + 0.4\sin x\,\sigma_3)$、$A_2 = -i(0.5\cos x\,\sigma_2 + 0.3\sin y\,\sigma_3)$ 上验证连续曲率极限与二阶作用量收敛（解析精确值 $\frac{1}{2}\mathcal{YM}(A) = -\frac{1}{4}\int_{T^2}\operatorname{tr}(F_{12}^2) = 0.8624\,\pi^2 \approx 8.51154684$，即代码中的 `ym_ex`）：

```python
import numpy as np
from scipy.linalg import expm, logm

rng = np.random.default_rng(42)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)

def rand_su2(shape):
    # 生成 Haar 均匀随机 SU(2) 矩阵数组
    q = rng.normal(size=shape + (4,))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    return (q[..., 0:1, None]*I2 - 1j*(q[..., 1:2, None]*s1
            + q[..., 2:3, None]*s2 + q[..., 3:4, None]*s3))

def plaquettes(U):
    # 计算所有格点小方格完整环路 W
    U0, U1 = U[0], U[1]
    U1x = np.roll(U1, -1, axis=0)
    U0y = np.roll(U0, -1, axis=1)
    dag = lambda M: M.conj().swapaxes(-1, -2)
    return U0 @ U1x @ dag(U0y) @ dag(U1)

def wilson_action(U):
    trW = np.trace(plaquettes(U), axis1=-2, axis2=-1).real
    return float(np.sum(1.0 - 0.5 * trW))

# 1. 验证局部随机 SU(2) 规范变换下的精确不变性
L = 8
U = rand_su2((2, L, L))
g = rand_su2((L, L))
dag = lambda M: M.conj().swapaxes(-1, -2)
Up = np.empty_like(U)
Up[0] = g @ U[0] @ dag(np.roll(g, -1, axis=0))
Up[1] = g @ U[1] @ dag(np.roll(g, -1, axis=1))
d_tr = np.max(np.abs(np.trace(plaquettes(Up), axis1=-2,
       axis2=-1) - np.trace(plaquettes(U), axis1=-2, axis2=-1)))
d_sw = abs(wilson_action(Up) - wilson_action(U))
print(f"Gauge inv: max|dtrW|={d_tr:.3e}, |dS_W|={d_sw:.3e}")

# 2. 验证光滑非阿贝尔势的连续极限与交换子项
def A1(x, y):
    return -1j*(0.6*np.cos(y)*s1 + 0.4*np.sin(x)*s3)

def A2(x, y):
    return -1j*(0.5*np.cos(x)*s2 + 0.3*np.sin(y)*s3)

def F12_exact(x, y):
    ab = -1j*(-0.5*np.sin(x)*s2 + 0.6*np.sin(y)*s1)
    a1, a2 = A1(x, y), A2(x, y)
    return ab + (a1 @ a2 - a2 @ a1), ab

ym_ex = 0.8624 * np.pi**2
for N in [8, 16, 32, 64]:
    a = 2.0 * np.pi / N
    Ul = np.zeros((2, N, N, 2, 2), dtype=complex)
    for i in range(N):
        for j in range(N):
            x, y = i*a, j*a
            Ul[0, i, j] = expm(a * A1(x + 0.5*a, y))
            Ul[1, i, j] = expm(a * A2(x, y + 0.5*a))
    W = plaquettes(Ul)
    e_na = e_ab = e_den = 0.0
    for i in range(N):
        for j in range(N):
            F, Fab = F12_exact((i+0.5)*a, (j+0.5)*a)
            Fl = logm(W[i, j]) / (a*a)
            e_na = max(e_na, np.linalg.norm(Fl - F))
            e_ab = max(e_ab, np.linalg.norm(Fl - Fab))
            dl = (1.0 - 0.5*np.trace(W[i, j]).real) / (a**4)
            de = -0.25 * np.trace(F @ F).real
            e_den = max(e_den, abs(dl - de))
    ym_err = abs(wilson_action(Ul)/(a*a) - ym_ex)
    print(f"N={N:2d} e_na={e_na:.3e} e_ab={e_ab:.3e} "
          f"e_den={e_den:.3e} ym_err={ym_err:.3e}")
```

实测输出显示：在随机规范变换下，全部 $64$ 个小方格 Wilson 圈迹的最大偏差为 $8.899\times 10^{-16}$，Wilson 作用量的偏差为 $0.000\times 10^{0}$，在机器精度内完全不变。光滑非阿贝尔势的网格收敛结果汇总如下表：

| $N$ | $\max\\|\frac{\log W}{a^2}-F\\|$ | $\max\\|\frac{\log W}{a^2}-F_{\mathrm{ab}}\\|$ | 密度误差 $e_{\mathrm{den}}$ | $\|\frac{S_W}{a^2}-\frac{1}{2}\mathcal{YM}\|$ |
| --- | --- | --- | --- | --- |
| $8$ | $6.416\times 10^{-1}$ | $8.380\times 10^{-1}$ | $7.289\times 10^{-2}$ | $1.912\times 10^{0}$ |
| $16$ | $3.395\times 10^{-1}$ | $8.473\times 10^{-1}$ | $2.160\times 10^{-2}$ | $5.269\times 10^{-1}$ |
| $32$ | $1.708\times 10^{-1}$ | $8.484\times 10^{-1}$ | $5.647\times 10^{-3}$ | $1.351\times 10^{-1}$ |
| $64$ | $8.552\times 10^{-2}$ | $8.485\times 10^{-1}$ | $1.422\times 10^{-3}$ | $3.400\times 10^{-2}$ |

数据清晰印证了理论预言：完整非阿贝尔曲率误差随 $N$ 加倍精确减半（$O(a)$），而删去 $[A_1,A_2]$ 的阿贝尔截断误差停滞在 $0.8485$ 永不收敛；规范不变曲率密度与总 Wilson 作用量误差随 $N$ 加倍均以 $3.97\to 4$ 倍衰减，证实了严格的 $O(a^2)$ 收敛阶。

## 本章习题

1. **15.1** **[基础]**  设 $P = M\times G$ 为平凡主 $G$-丛，给定底流形上的 1-形式 $A\in\Omega^1(M;{\mathfrak{g}})$，在 $P$ 上定义 $\omega_{(x,g)} \coloneqq \operatorname{Ad}_{g^{-1}}(\pi^*A) + \theta_L$（矩阵群下写为 $g^{-1}Ag + g^{-1}\mathrm{d} g$）。直接验证 $\omega$ 满足联络 1-形式的两条公理 (15.2)–(15.3)，并计算其曲率 $\Omega$。
2. **15.2** **[基础]**  考察 Hopf 纤维化 $\pi\colon S^3\to {\mathbb{CP}}^1 = S^2$（$S^3 = \{(z_1,z_2)\in{\mathbb{C}}^2 \mid |z_1|^2+|z_2|^2=1\}$，$\mathrm{U}(1)$ 经右乘 $(z_1,z_2)\cdot e^{i\theta} = (z_1e^{i\theta}, z_2e^{i\theta})$ 作用）。验证 $\omega \coloneqq \bar z_1\mathrm{d} z_1 + \bar z_2\mathrm{d} z_2$ 是 $S^3$ 上的 ${\mathfrak{u}}(1)$-值（纯虚）联络 1-形式；在两个标准仿射开集 $U_0=\{z_1\neq 0\}$ 与 $U_1=\{z_2\neq 0\}$ 上用归一化截面求局部规范势 $A_0, A_1$，验证变换律，并计算曲率 $F$ 及通量积分 $\frac{i}{2\pi}\int_{S^2} F$。
3. **15.3** **[进阶]**  设 $\omega$ 是主 $G$-丛 $P\to M$ 上的联络，$\mathrm{d}_A\colon \Omega^k(M;\operatorname{Ad} P)\to \Omega^{k+1}(M;\operatorname{Ad} P)$ 为伴随丛上的外协变微分。证明对任意 $\eta\in\Omega^k(M;\operatorname{Ad} P)$ 成立 Ricci 型恒等式 $\mathrm{d}_A^2\eta = [F_A\wedge \eta]$；由此说明当联络平坦（$F_A=0$）时 $(\Omega^\bullet(M;\operatorname{Ad} P), \mathrm{d}_A)$ 构成上链复形，且当 ${\mathfrak{g}}$ 的中心平凡（如半单李群）时该条件亦必要。
4. **15.4** **[进阶]**  证明在定向四维黎曼流形 $(M^4, g)$ 上，对任意正光滑函数 $e^{2f}$，共形度量 $\tilde g = e^{2f}g$ 诱导的 Hodge 星算子在 2-形式上满足 $\tilde * = *$；由此推出 Yang–Mills 泛函 $\mathcal{YM}(A)$ 及瞬子方程 $F_A = \pm *F_A$ 在四维共形变换下严格不变，并利用球极投影说明例 15.19 中的 BPST 1-瞬子在标准圆球面 $S^4$ 上亦为光滑自对偶瞬子。
5. **15.5** **[挑战]**  设 $(M^4, g)$ 为闭定向四维黎曼流形，$P\to M$ 为主 $\mathrm{SU}(n)$-丛，$A\in\mathcal{A}(P)$ 为反自对偶瞬子（$F_A^+ = 0$）。定义线性化算子 $\mathrm{d}_A^+\colon \Omega^1(M;\operatorname{Ad} P)\to \Omega^2_+(M;\operatorname{Ad} P)$ 为 $\mathrm{d}_A^+ a \coloneqq (\mathrm{d}_A a)^+ = \frac{1}{2}(1+*)\mathrm{d}_A a$。证明：
  (a) $\mathrm{d}_A^+ a = 0$ 恰是 $F_{A+ta}^+ = 0$ 在 $t=0$ 处的一阶线性化方程；
  (b) $\Omega^0(M;\operatorname{Ad} P) \xrightarrow{\mathrm{d}_A} \Omega^1(M;\operatorname{Ad} P) \xrightarrow{\mathrm{d}_A^+} \Omega^2_+(M;\operatorname{Ad} P)$ 构成椭圆上链复形，即 $\mathrm{d}_A^+\circ \mathrm{d}_A = 0$ 且对每个非零余切向量，主符号序列正合；并说明当 $A$ 不可约且无障碍——即 $H^0_A \coloneqq \ker\mathrm{d}_A = 0$ 且 $H^2_A \coloneqq \operatorname{coker}\mathrm{d}_A^+ = 0$——时，商空间 $H^1_A \coloneqq \ker\mathrm{d}_A^+ / \operatorname{im}\mathrm{d}_A$ 恰为瞬子模空间 $\mathcal{M}_{\mathrm{ASD}}$ 在光滑正则点 $[A]$ 处的切空间。
6. **15.6** **[编程]**  编写纯 `numpy`/`scipy` 程序数值验证例 15.19 中 ${\mathbb{R}}^4$ 上 BPST 1-瞬子（$\lambda = 1$）的性质：(a) 用中心有限差分计算非阿贝尔曲率 $F_{\mu\nu} = \partial_\mu A_\nu - \partial_\nu A_\mu + [A_\mu, A_\nu]$，在采样点验证自对偶误差 $\|F - *F\|_\infty < 10^{-8}$ 及与解析模方 $48/(r^2+1)^4$ 的吻合度，同时对比删去 $[A_\mu, A_\nu]$ 后自对偶性的破坏；(b) 利用 $\mathrm{SO}(4)$ 径向对称性与 `scipy.integrate.quad` 数值积分计算 $\mathcal{YM}(A)$ 与拓扑荷 $k = -\frac{1}{8\pi^2}\int_{{\mathbb{R}}^4}\operatorname{tr}(F\wedge F)$，验证 $\mathcal{YM}(A) = 4\pi^2$ 与 $k = 1$（误差 $< 10^{-8}$）。
