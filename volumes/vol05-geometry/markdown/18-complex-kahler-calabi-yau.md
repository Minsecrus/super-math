# 第 18 章 复流形、Kähler 几何与 Calabi–Yau 流形

> [!TIP] Riemann、辛与复结构的三重交汇
> 在流形上同时赋予 Riemann 度规 $g$、辛形式 $\omega$ 与复结构 $J$ 且要求三者相容（$\omega(X,Y)=g(JX,Y)$），便得到几何学中刚性极强的 **Kähler 流形**。先看四个试水标本：球面 $S^2\cong{\mathbb{CP}}^1$ 与二维环面 $T^2\cong{\mathbb{C}}/\Lambda$ 作为一维复流形，其上任何 Hermite 度规均自动 Kähler；高维复射影空间 ${\mathbb{CP}}^n$ 装备 Fubini–Study 度规后不仅是 Kähler 流形，且其所有光滑射影子流形均自然继承 Kähler 结构。反之，偶维实射影空间 ${\mathbb{RP}}^{2m}$ 连可定向性都不具备，根本无法赋予复结构；即便在可定向的紧致复流形中，Hopf 曲面 $S^1\times S^3$ 虽然处处全纯光滑，却因 $b_1=1$ 为奇数而不存在任何 Kähler 度规。一旦流形是 Kähler 的，三大 Laplacian 合一（$\Delta_{\mathrm{d}}=2\Delta_\partial=2\Delta_{\bar{\partial}}$），由此导出 Hodge 菱形对称性、Lefschetz 硬定理、Kodaira 射影嵌入定理以及 Yau 证明的 Calabi 猜想——在 $c_1=0$ 时于每个 Kähler 类中给出唯一 Ricci 平坦度规，奠定了 Calabi–Yau 几何的基础。

## 18.1 复流形、殆复结构、$\bar{\partial}$ 算子与 Dolbeault 上同调

记 ${\mathbb{C}}^n$ 与 ${\mathbb{R}}^{2n}$ 的标准实对应为 $(z^1,\dots,z^n) = (x^1+iy^1,\dots,x^n+iy^n) \mapsto (x^1,\dots,x^n,y^1,\dots,y^n)$。乘以虚数单位 $i$ 对应 ${\mathbb{R}}^{2n}$ 上的线性变换 $J_0 = \begin{pmatrix}0 & -I_n\\ I_n & 0\end{pmatrix}$。由 Cauchy–Riemann 方程，光滑映射 $F\colon U\subset{\mathbb{C}}^n\to{\mathbb{C}}^m$ 全纯当且仅当其实微分满足 $F_*\circ J_0 = J_0\circ F_*$。

> [!NOTE] 定义 18.1（复流形与全纯映射）
> **复 $n$ 维复流形**（complex manifold）是实 $2n$ 维拓扑流形 $M$ 配上一族坐标图卡 $\{(U_\alpha,\varphi_\alpha)\}$，$\varphi_\alpha\colon U_\alpha\to{\mathbb{C}}^n$，使任意重叠转移映射 $\varphi_\beta\circ\varphi_\alpha^{-1}\colon \varphi_\alpha(U_\alpha\cap U_\beta)\to\varphi_\beta(U_\alpha\cap U_\beta)$ 均为全纯映射。复流形间映射 $f\colon M\to N$ 称为**全纯的**，若其在局部全纯图卡下为全纯映射。

每个复流形自动具有典范定向：若 $A+iB\in\mathrm{GL}_n({\mathbb{C}})$ 是全纯转移映射的复 Jacobi 矩阵，则对应实 $2n\times 2n$ Jacobi 矩阵 $M_{{\mathbb{R}}} = \begin{pmatrix}A & -B\\ B & A\end{pmatrix}$ 经复相似变换对角块化为 $\operatorname{diag}(A+iB, A-iB)$（见习题 18.1），故 $\det M_{{\mathbb{R}}} = |\det(A+iB)|^2 > 0$。

基本复流形族包括：(1) ${\mathbb{C}}^n$ 及其开子集；(2) **复环面** ${\mathbb{C}}^n/\Lambda$（$\Lambda\cong{\mathbb{Z}}^{2n}$ 为满秩格，当 $n=1$ 时即椭圆曲线 $T^2$）；(3) **复射影空间** ${\mathbb{CP}}^n = ({\mathbb{C}}^{n+1}\setminus\{0\})/{\mathbb{C}}^*$，由仿射图卡 $U_k=\{[z_0:\cdots:z_n]\mid z_k\neq 0\}$ 与 $\varphi_k([z])=(z_0/z_k,\dots,\widehat{z_k/z_k},\dots,z_n/z_k)$ 覆盖，转移映射为有理全纯函数；(4) ${\mathbb{CP}}^n$ 中由齐次多项式 $P(z_0,\dots,z_n)=0$（$\mathrm{d} P\neq 0$ 在零点集上）定义的光滑射影超曲面。

> [!NOTE] 定义 18.2（殆复结构、复化切丛与 Nijenhuis 张量）
> 设 $M$ 为光滑流形。
>
> 1. $M$ 上的**殆复结构**（almost complex structure）是光滑 $(1,1)$-张量场 $J\in\Gamma(\operatorname{End}(TM))$，满足 $J^2=-\mathrm{id}_{TM}$。复流形通过将局部图卡中的 $J_0$ 拉回至 $TM$ 典范地诱导一个殆复结构 $J$（由转移映射全纯性保证与图卡无关）。
> 2. 将 $J$ 按 ${\mathbb{C}}$-线性延拓至复化切丛 $T_{\mathbb{C}} M \coloneqq TM\otimes_{\mathbb{R}}{\mathbb{C}}$，其对应特征值 $+i$ 与 $-i$ 的特征子丛分别记为**全纯切丛** $T^{1,0}M$ 与**反全纯切丛** $T^{0,1}M$，满足直和分解
>
> $$
> T_{\mathbb{C}} M = T^{1,0}M \oplus T^{0,1}M, \qquad
>     T^{1,0}M = \{X-iJX\}, \quad T^{0,1}M = \{X+iJX\}.
> $$
> 3. 殆复结构 $J$ 的 **Nijenhuis 张量** $N_J\colon {\mathfrak{X}}(M)\times{\mathfrak{X}}(M)\to{\mathfrak{X}}(M)$ 定义为
>
> $$
> N_J(X,Y) \coloneqq [JX,JY] - J[JX,Y] - J[X,JY] - [X,Y]. \tag{18.1}
> $$

对偶地，复化余切丛分解为 $T_{\mathbb{C}}^*M = \Lambda^{1,0}T^*M \oplus \Lambda^{0,1}T^*M$，其中 $\Lambda^{1,0}T^*M$（相应 $\Lambda^{0,1}T^*M$）是在 $T^{0,1}M$（相应 $T^{1,0}M$）上为零的复 $1$-形式子丛。取外幂即得复值 $k$-形式的**$(p,q)$-型分解**：

$$
\Lambda^k T_{\mathbb{C}}^*M = \bigoplus_{p+q=k} \Lambda^{p,q}T^*M,
  \qquad
  \Omega^k_{\mathbb{C}}(M) = \bigoplus_{p+q=k} \Omega^{p,q}(M).
$$

在复流形的局部全纯坐标 $(z^1,\dots,z^n)$ 下，$T^{1,0}M$ 由 $\partial_{z^\alpha}\coloneqq\frac{1}{2}(\partial_{x^\alpha}-i\partial_{y^\alpha})$ 张成，$T^{0,1}M$ 由 $\partial_{\bar z^\alpha}\coloneqq\frac{1}{2}(\partial_{x^\alpha}+i\partial_{y^\alpha})$ 张成；$\Omega^{p,q}(M)$ 由 $\mathrm{d} z^{i_1}\wedge\cdots\wedge\mathrm{d} z^{i_p}\wedge\mathrm{d}\bar z^{j_1}\wedge\cdots\wedge\mathrm{d}\bar z^{j_q}$ 局部张成。

何时一个殆复结构 $J$ 真正来自某个全纯坐标图册（称 $J$ **可积**）？答案是复几何的基石定理：

> [!IMPORTANT] 定理 18.3（Newlander–Nirenberg 可积性定理）
> 设 $(M^{2n},J)$ 为殆复流形。以下四个条件等价：
>
> 1. $J$ 由 $M$ 上的唯一复流形结构诱导（即 $J$ 可积）；
> 2. $[T^{1,0}M, T^{1,0}M]\subseteq T^{1,0}M$（等价地，$[T^{0,1}M, T^{0,1}M]\subseteq T^{0,1}M$）；
> 3. Nijenhuis 张量恒为零：$N_J \equiv 0$；
> 4. 对一切 $p,q$，$\mathrm{d}\Omega^{p,q}(M)\subseteq \Omega^{p+1,q}(M)\oplus\Omega^{p,q+1}(M)$。

**证明.** *(1)$\Rightarrow$(2)*：在局部全纯坐标系下，$T^{1,0}M$ 由 $\{\partial_{z^\alpha}\}$ 局部张成；任意两局部截面 $Z=\sum Z^\alpha\partial_{z^\alpha}$ 与 $W=\sum W^\beta\partial_{z^\beta}$ 的 Lie 括号 $[Z,W] = \sum(Z^\alpha\partial_{z^\alpha}W^\beta - W^\alpha\partial_{z^\alpha}Z^\beta)\partial_{z^\beta}$ 仍属于 $T^{1,0}M$。取复共轭即见 $T^{0,1}M$ 亦对合。

*(2)$\Leftrightarrow$(3)*：对任意实向量场 $X,Y\in{\mathfrak{X}}(M)$，计算 $Z \coloneqq [X-iJX, Y-iJY]$：

$$
Z = \bigl([X,Y]-[JX,JY]\bigr) - i\bigl([X,JY]+[JX,Y]\bigr) \eqqcolon A + iB.
$$

由于 $Z\in T^{1,0}M \iff JZ=iZ \iff B+JA=0$，直接展开

$$
B + JA = -[X,JY] - [JX,Y] + J[X,Y] - J[JX,JY] = -J\,N_J(X,Y).
$$

因 $J$ 可逆，故 $[X-iJX, Y-iJY]\in T^{1,0}M \iff N_J(X,Y)=0$。

*(2)$\Leftrightarrow$(4)*：先看 $(1,0)$-形式 $\alpha\in\Omega^{1,0}(M)$。$\mathrm{d}\alpha$ 无 $(0,2)$-分量等价于对所有 $Z,W\in\Gamma(T^{0,1}M)$ 有 $\mathrm{d}\alpha(Z,W)=0$。由 Cartan 外微分公式与 $\alpha|_{T^{0,1}}=0$，

$$
\mathrm{d}\alpha(Z,W) = Z(\alpha(W)) - W(\alpha(Z)) - \alpha([Z,W]) = -\alpha([Z,W]).
$$

因此 $\mathrm{d}\alpha(Z,W)=0$ 对一切 $\alpha\in\Omega^{1,0}(M)$ 成立当且仅当 $[Z,W]\in\Gamma(T^{0,1}M)$。一旦 $\mathrm{d}\Omega^{1,0}\subseteq\Omega^{2,0}\oplus\Omega^{1,1}$，取复共轭得 $\mathrm{d}\Omega^{0,1}\subseteq\Omega^{1,1}\oplus\Omega^{0,2}$，再对可分解 $(p,q)$-形式应用外微分 Leibniz 律即得 (4)；反之 (4) 显然蕴含 $(1,0)$-情形。

*(2)$\Rightarrow$(1)*：这是 Newlander–Nirenberg 定理的深刻分析核心。当 $J$ 实解析时，可在复化域上直接调用复 Frobenius 定理构造局部全纯坐标；在一般 $C^\infty$ 情形下，需借助拟线性椭圆方程组与 $\bar{\partial}$-Neumann 估计（或 Nash–Moser 隐函数迭代）求解局部复函数 $z^1,\dots,z^n$ 使 $\bar{\partial} z^\alpha=0$ 且 $\mathrm{d} z^1\wedge\cdots\wedge\mathrm{d} z^n\neq 0$。一旦获得满足 $J\partial_{x^\alpha}=\partial_{y^\alpha}$ 的局部实坐标 $(x^\alpha,y^\alpha)$，不同图卡间的转移映射自动满足 Cauchy–Riemann 方程，从而定义唯一的复流形结构。 $\blacksquare$

在复流形 $M$ 上，由定理 18.3(4) 可将外微分 $\mathrm{d}\colon\Omega^{p,q}(M)\to\Omega^{p+1,q}(M)\oplus\Omega^{p,q+1}(M)$ 唯一分解为

$$
\mathrm{d} = \partial + \bar{\partial},
  \qquad
  \partial\colon\Omega^{p,q}\to\Omega^{p+1,q},
  \quad
  \bar{\partial}\colon\Omega^{p,q}\to\Omega^{p,q+1}.
$$

比较 $0 = \mathrm{d}^2 = \partial^2 + (\partial\bar{\partial}+\bar{\partial}\partial) + \bar{\partial}^2$ 的三个不同双次数分量，立得

$$
\partial^2 = 0, \qquad \bar{\partial}^2 = 0, \qquad \partial\bar{\partial} + \bar{\partial}\partial = 0. \tag{18.2}
$$

> [!NOTE] 定义 18.4（Dolbeault 上同调与全纯形式）
> 在复流形 $M$ 上，对每个固定 $p\ge 0$，链复形 $\bigl(\Omega^{p,\bullet}(M),\bar{\partial}\bigr)$ 的上同调称为**$(p,q)$-型 Dolbeault 上同调**：
>
> $$
> H^{p,q}_{\bar{\partial}}(M) \coloneqq \frac{\ker\bigl(\bar{\partial}\colon\Omega^{p,q}(M)\to\Omega^{p,q+1}(M)\bigr)}{\operatorname{im}\bigl(\bar{\partial}\colon\Omega^{p,q-1}(M)\to\Omega^{p,q}(M)\bigr)}.
> $$
>
> 特别地，当 $q=0$ 时，满足 $\bar{\partial}\alpha=0$ 的 $(p,0)$-形式称为**全纯 $p$-形式**，其层记为 $\Omega^p_M$，故 $H^{p,0}_{\bar{\partial}}(M) = H^0(M,\Omega^p_M)$。

以卷三第 8 章求解非齐次 $\bar{\partial}$-方程所用的一维 Cauchy–Pompeiu 积分为基本工具（该处只处理紧支 $(0,1)$-形式），在多圆盘 $\Delta^n\subset{\mathbb{C}}^n$ 上对出现的 $\mathrm{d}\bar z^k$ 指标作归纳、逐变量消去 $\mathrm{d}\bar z^k$，即得如下标准结果（$\bar{\partial}$-Poincaré 引理本身的归纳证明从略）：

> [!IMPORTANT] 定理 18.5（$\bar{\partial}$-Poincaré 引理与 Dolbeault–Grothendieck 同构）
> 设 $\Delta^n\subset{\mathbb{C}}^n$ 为开多圆盘。对任意 $q\ge 1$ 及 $\bar{\partial}$-闭形式 $\alpha\in\Omega^{p,q}(\Delta^n)$，在任意相对紧子多圆盘 $U$（$\overline{U}\subset\Delta^n$）上均存在 $\beta\in\Omega^{p,q-1}(U)$ 使 $\bar{\partial}\beta = \alpha|_U$。由此推出：
>
> 1. **局部 $i\partial\bar{\partial}$-引理**：实 $(1,1)$-形式 $\omega$ 闭（$\mathrm{d}\omega=0$）当且仅当每点附近局部存在实光滑函数 $\Phi$ 使 $\omega = i\partial\bar{\partial}\Phi$。
> 2. **Dolbeault–Grothendieck 同构**：复流形 $M$ 上有细层分解 $0\to\Omega^p_M\to\mathcal{A}^{p,0}\xrightarrow{\bar{\partial}}\mathcal{A}^{p,1}\to\cdots$，从而诱导自然同构
>
> $$
> H^{p,q}_{\bar{\partial}}(M) \cong H^q(M,\Omega^p_M).
> $$

**局部 $i\partial\bar{\partial}$-引理的证明.** 充分性由 (18.2) 直接得 $\mathrm{d}(i\partial\bar{\partial}\Phi) = i(\partial^2\bar{\partial}-\partial\bar{\partial}^2)\Phi=0$。必要性：若实 $(1,1)$-形式 $\omega$ 闭，在收缩球上由实 Poincaré 引理存在实 $1$-形式 $\tau=\tau^{1,0}+\tau^{0,1}$（$\tau^{1,0}=\overline{\tau^{0,1}}$）使 $\mathrm{d}\tau=\omega$。比较 $\omega = \partial\tau^{1,0}+(\partial\tau^{0,1}+\bar{\partial}\tau^{1,0})+\bar{\partial}\tau^{0,1}$ 的双次数，得 $\bar{\partial}\tau^{0,1}=0$ 且 $\omega=\partial\tau^{0,1}+\bar{\partial}\tau^{1,0}$。由 $\bar{\partial}$-Poincaré 引理，局部存在复光滑函数 $f$ 使 $\tau^{0,1}=\bar{\partial} f$，取共轭得 $\tau^{1,0}=\partial\bar f$。代入得

$$
\omega = \partial\bar{\partial} f + \bar{\partial}\partial\bar f
  = \partial\bar{\partial}(f-\bar f) = i\partial\bar{\partial}\bigl(2\operatorname{Im} f\bigr),
$$

取实函数 $\Phi \coloneqq 2\operatorname{Im} f$ 即证。 $\blacksquare$

## 18.2 Kähler 几何、Kähler 恒等式、Hodge 菱形与 Lefschetz 硬定理

> [!NOTE] 定义 18.6（Hermite 度规与 Kähler 流形）
> 设 $(M^{2n},J)$ 为殆复流形。
>
> 1. $M$ 上的 **Hermite 度规**是指满足 $J$-不变性 $g(JX,JY)=g(X,Y)$ 的 Riemann 度规 $g$。其**基本 $(1,1)$-形式**定义为
>
> $$
> \omega(X,Y) \coloneqq g(JX,Y), \qquad \forall\,X,Y\in TM,
> $$
>
>   从而 $h \coloneqq g - i\omega$ 是复向量丛 $(TM,J)$ 上的 Hermite 内积（第一变元 ${\mathbb{C}}$-线性、第二变元共轭线性）。在复流形局部全纯坐标下，记 $g_{\alpha\bar\beta}\coloneqq g(\partial_{z^\alpha},\partial_{\bar z^\beta})$（按 ${\mathbb{C}}$-双线性延拓），则 $(g_{\alpha\bar\beta})$ 为正定 Hermite 矩阵且
>
> $$
> \omega = i\sum_{\alpha,\beta=1}^n g_{\alpha\bar\beta}\,\mathrm{d} z^\alpha\wedge\mathrm{d}\bar z^\beta.
> $$
>
>   （对标准 ${\mathbb{C}}^n$，$g_{\alpha\bar\beta}=\frac{1}{2}\delta_{\alpha\beta}$，$\omega_0=\frac{i}{2}\sum\mathrm{d} z^\alpha\wedge\mathrm{d}\bar z^\alpha = \sum\mathrm{d} x^\alpha\wedge\mathrm{d} y^\alpha$。）
> 2. 若 $J$ 可积且基本形式闭（$\mathrm{d}\omega=0$），则称 $(M,J,g)$ 为 **Kähler 流形**（Kähler manifold），$\omega$ 称为 **Kähler 形式**；由定理 18.5(1)，局部满足 $\omega=i\partial\bar{\partial}\Phi$ 的实函数 $\Phi$ 称为局部 **Kähler 势**。

注意任何殆复流形都存在 Hermite 度规（任取 Riemann 度规 $\tilde g$，令 $g(X,Y)=\tilde g(X,Y)+\tilde g(JX,JY)$），但 Kähler 条件 $\mathrm{d}\omega=0$ 是一个很强的微分约束，它在微分几何中拥有如下等价刻画：

> [!IMPORTANT] 定理 18.7（Kähler 度规的等价刻画）
> 设 $(M^{2n},J,g)$ 为复流形上的 Hermite 流形，$\nabla$ 为 $g$ 的 Levi–Civita 联络。以下条件等价：
>
> 1. $(M,J,g)$ 是 Kähler 流形（即 $\mathrm{d}\omega=0$）；
> 2. 复结构平行：$\nabla J = 0$（等价地，$\nabla\omega=0$，或 Levi–Civita 平行移动保持 $J$ 的酉标架）；
> 3. 任意点 $p\in M$ 附近存在**Kähler 法坐标**——局部全纯坐标 $(w^1,\dots,w^n)$（$w(p)=0$），使度规与标准 Euclid 度规相差二阶小量：
>
> $$
> g_{\alpha\bar\beta}(w) = \frac{1}{2}\delta_{\alpha\beta} + O(|w|^2).
> $$

**证明.** *(2)$\Rightarrow$(1)*：若 $\nabla J=0$，则由 $\nabla g=0$ 立得 $\nabla\omega=0$。因 Levi–Civita 联络无挠，$\mathrm{d}\omega$ 是 $\nabla\omega$ 的交错化：

$$
\mathrm{d}\omega(X,Y,Z) = (\nabla_X\omega)(Y,Z) + (\nabla_Y\omega)(Z,X) + (\nabla_Z\omega)(X,Y), \tag{18.3}
$$

故 $\nabla\omega=0\implies\mathrm{d}\omega=0$。

*(1)$\Rightarrow$(2)*：先证复结构可积性（$N_J=0$）蕴含 $(\nabla_{JX}J)Y = J(\nabla_X J)Y$。固定点 $p$，将 $X,Y\in T_pM$ 延拓为在 $p$ 点满足 $\nabla X=\nabla Y=0$ 的向量场。在 $p$ 处由无挠性计算各项括号：$[X,Y]=0$，$[JX,Y]=-(\nabla_Y J)X$，$[X,JY]=(\nabla_X J)Y$，$[JX,JY]=(\nabla_{JX}J)Y-(\nabla_{JY}J)X$。代入 (18.1) 得

$$
0 = N_J(X,Y) = \bigl((\nabla_{JX}J)Y - J(\nabla_X J)Y\bigr) - \bigl((\nabla_{JY}J)X - J(\nabla_Y J)X\bigr).
$$

记 $A(X,Y,Z) \coloneqq g\bigl((\nabla_{JX}J)Y - J(\nabla_X J)Y, Z\bigr)$，则上式说明 $A(X,Y,Z)=A(Y,X,Z)$。另一方面，对 $J^2=-\mathrm{id}$ 求协变导数得 $(\nabla_U J)J + J(\nabla_U J)=0$，结合 $J$ 关于 $g$ 反对称易验 $\nabla_U J$ 与 $J(\nabla_U J)$ 均关于 $g$ 反对称，故 $A(X,Y,Z)=-A(X,Z,Y)$。轮换对称与反对称得 $A(X,Y,Z)=A(Y,X,Z)=-A(Y,Z,X)=-A(Z,Y,X)=A(Z,X,Y)=A(X,Z,Y)=-A(X,Y,Z)$，故 $A\equiv 0$，即 $(\nabla_{JX}J)Y=J(\nabla_X J)Y$。

现记 $B(X,Y,Z)\coloneqq g((\nabla_X J)Y,Z)=(\nabla_X\omega)(Y,Z)$，它对 $Y,Z$ 反对称，且由 $(\nabla_X J)J=-J(\nabla_X J)$ 及上段结论满足两条恒等式：

$$
B(X,Y,JZ) = B(X,JY,Z), \qquad
  B(JX,Y,Z) = -B(X,Y,JZ).
$$

利用 (18.3) 将 $\mathrm{d}\omega=0$ 分别作用于 $(X,Y,JZ)$ 与 $(X,JY,Z)$：

$$
\begin{aligned}
B(X,Y,JZ) + B(Y,JZ,X) + B(JZ,X,Y) &= 0, \\
  B(X,JY,Z) + B(JY,Z,X) + B(Z,X,JY) &= 0.
\end{aligned}
$$

检查两式相加的配对抵消：$B(Y,JZ,X)+B(JY,Z,X)=-B(Y,JX,Z)+B(Y,JX,Z)=0$，$B(JZ,X,Y)+B(Z,X,JY)=-B(Z,X,JY)+B(Z,X,JY)=0$，故两式之和恰化为 $2B(X,Y,JZ)=0$。因此 $B\equiv 0$，即 $\nabla J=0$。

*(3)$\Rightarrow$(1)*：在上述坐标下，点 $p$ 处 $\partial g_{\alpha\bar\beta}/\partial w^\gamma = \partial g_{\alpha\bar\beta}/\partial\bar w^\gamma = 0$，故 $\mathrm{d}\omega|_p=0$；因 $p$ 任意，得 $\mathrm{d}\omega\equiv 0$。

*(1)$\Rightarrow$(3)*：在 $p$ 处先通过线性变换选全纯坐标 $(z^1,\dots,z^n)$ 使 $z(p)=0$ 且 $g_{\alpha\bar\beta}(0)=\frac{1}{2}\delta_{\alpha\beta}$，作一阶 Taylor 展开：

$$
g_{\alpha\bar\beta}(z) = \frac{1}{2}\delta_{\alpha\beta}
    + \sum_\gamma a_{\alpha\bar\beta\gamma} z^\gamma
    + \sum_\gamma a_{\alpha\bar\beta\bar\gamma} \bar z^\gamma + O(|z|^2).
$$

Hermite 对称性 $g_{\alpha\bar\beta}=\overline{g_{\beta\bar\alpha}}$ 给出 $a_{\alpha\bar\beta\bar\gamma}=\overline{a_{\beta\bar\alpha\gamma}}$；Kähler 闭条件 $\partial\omega=0$ 给出 $\partial_\gamma g_{\alpha\bar\beta}(0)=\partial_\alpha g_{\gamma\bar\beta}(0)$，即 $a_{\alpha\bar\beta\gamma}=a_{\gamma\bar\beta\alpha}$ 关于 $(\alpha,\gamma)$ 对称。据此定义二次全纯坐标变换

$$
z^\alpha = w^\alpha + \frac{1}{2}\sum_{\mu,\nu=1}^n b^\alpha_{\mu\nu} w^\mu w^\nu,
  \qquad b^\beta_{\alpha\gamma} \coloneqq -2 a_{\alpha\bar\beta\gamma}.
$$

由对称性 $b^\beta_{\alpha\gamma}=b^\beta_{\gamma\alpha}$ 及全纯反函数定理，这是 $p$ 附近的局部全纯微分同胚。将 $\mathrm{d} z^\alpha = \mathrm{d} w^\alpha + \sum_{\mu,\gamma} b^\alpha_{\mu\gamma} w^\gamma \mathrm{d} w^\mu$ 代入 $\omega = i\sum g_{\alpha\bar\beta}\,\mathrm{d} z^\alpha\wedge\mathrm{d}\bar z^\beta$ 并展开至一阶：

$$
\begin{aligned}
\omega &= i\sum_{\alpha,\beta}\biggl[\frac{1}{2}\delta_{\alpha\beta}
    + \sum_\gamma\Bigl(a_{\alpha\bar\beta\gamma} + \frac{1}{2}b^\beta_{\alpha\gamma}\Bigr)w^\gamma \\
  &\qquad\quad + \sum_\gamma\Bigl(a_{\alpha\bar\beta\bar\gamma} + \frac{1}{2}\overline{b^\alpha_{\beta\gamma}}\Bigr)\bar w^\gamma
    + O(|w|^2)\biggr]\mathrm{d} w^\alpha\wedge\mathrm{d}\bar w^\beta.
\end{aligned}
$$

代入 $b^\beta_{\alpha\gamma}=-2a_{\alpha\bar\beta\gamma}$ 与 $\overline{b^\alpha_{\beta\gamma}}=-2\overline{a_{\beta\bar\alpha\gamma}}=-2a_{\alpha\bar\beta\bar\gamma}$，全部一阶项精确抵消，证毕 (3)。 $\blacksquare$

#### 例 18.8（Fubini–Study 度规与射影子流形）

在 ${\mathbb{CP}}^n$ 的仿射图卡 $U_k=\{z_k\neq 0\}$ 上，定义实函数 $\Phi_k \coloneqq \ln\bigl(\sum_{j=0}^n |z_j/z_k|^2\bigr)$。在重叠域 $U_k\cap U_\ell$ 上，$\Phi_k - \Phi_\ell = \ln|z_\ell/z_k|^2 = \ln(z_\ell/z_k) + \ln(\overline{z_\ell/z_k})$ 局部是全纯函数与反全纯函数之和，被算子 $\partial\bar{\partial}$ 严格湮没。故

$$
\Omega_{\mathrm{FS}} \coloneqq i\partial\bar{\partial}\Phi_k = i\partial\bar{\partial}\ln|Z|^2,
  \qquad
  \omega_{\mathrm{FS}} \coloneqq \frac{1}{2\pi}\Omega_{\mathrm{FS}} = \frac{i}{2\pi}\partial\bar{\partial}\ln|Z|^2
$$

均定义 ${\mathbb{CP}}^n$ 上全局光滑的闭实 $(1,1)$-形式（后者称为**整上同调正规化的 Fubini–Study 形式**，满足 $\int_{{\mathbb{CP}}^n}\omega_{\mathrm{FS}}^n=1$）。由 $\mathrm{U}(n+1)$ 在 ${\mathbb{CP}}^n$ 上传递作用且保持 $\ln|Z|^2$，只需在 $p=[1:0:\cdots:0]$ 检验正定性：在 $U_0$ 坐标 $z=(z^1,\dots,z^n)$ 下展开得

$$
\Omega_{\mathrm{FS}} = \frac{i}{1+|z|^2}\sum_{\alpha=1}^n \mathrm{d} z^\alpha\wedge\mathrm{d}\bar z^\alpha
    - \frac{i}{(1+|z|^2)^2}\biggl(\sum_\alpha \bar z^\alpha\mathrm{d} z^\alpha\biggr)\wedge\biggl(\sum_\beta z^\beta\mathrm{d}\bar z^\beta\biggr), \tag{18.4}
$$

在 $z=0$ 处恰为 $i\sum\mathrm{d} z^\alpha\wedge\mathrm{d}\bar z^\alpha > 0$，故 $\Omega_{\mathrm{FS}}$（及 $\omega_{\mathrm{FS}}$）处处严格正定，给出 ${\mathbb{CP}}^n$ 上的 Kähler 度规 $g_{\mathrm{FS}}(X,Y)\coloneqq\Omega_{\mathrm{FS}}(X,JY)$。

进一步，若 $\iota\colon X\hookrightarrow M$ 是 Kähler 流形 $(M,\omega)$ 的任意复子流形，则拉回形式 $\iota^*\omega$ 闭（$\mathrm{d}(\iota^*\omega)=\iota^*\mathrm{d}\omega=0$）且因 $TX\subset TM$ 在 $J$ 下不变，故 $\iota^*g$ 仍正定——**每个光滑射影代数流形（${\mathbb{CP}}^N$ 的复子流形）都是 Kähler 流形**。

借助定理 18.7(3) 的 Kähler 法坐标，我们可将平坦 ${\mathbb{C}}^n$ 上的代数交换律无缝提升至任意 Kähler 流形。在复化形式空间 $\Omega^*_{\mathbb{C}}(M)$ 上装备点态 Hermite 内积 $\langle\alpha,\beta\rangle_H \coloneqq \langle\alpha,\bar\beta\rangle$，延拓 Hodge 星算子为 ${\mathbb{C}}$-线性，并记 $\partial^* = -*\bar{\partial}*$、$\bar{\partial}^* = -*\partial*$ 为 $\partial,\bar{\partial}$ 关于 $L^2$ Hermite 内积的形式伴随，定义两个复 Laplacian：

$$
\Delta_{\partial} \coloneqq \partial\partial^* + \partial^*\partial,
  \qquad
  \Delta_{\bar{\partial}} \coloneqq \bar{\partial}\bar{\partial}^* + \bar{\partial}^*\bar{\partial}.
$$

又定义 **Lefschetz 算子** $L\colon \Omega^k_{\mathbb{C}}(M)\to\Omega^{k+2}_{\mathbb{C}}(M)$ 为 $L(\alpha) \coloneqq \omega\wedge\alpha$，其形式伴随记为 $\Lambda \coloneqq L^*\colon \Omega^k_{\mathbb{C}}(M)\to\Omega^{k-2}_{\mathbb{C}}(M)$。

> [!IMPORTANT] 定理 18.9（Kähler 恒等式与三大 Laplacian 等价定理）
> 在任意 Kähler 流形 $(M^{2n},J,g)$ 上，成立四条 **Kähler 恒等式**：
>
> $$
> [\Lambda,\partial] = i\bar{\partial}^*, \quad
>   [\Lambda,\bar{\partial}] = -i\partial^*, \quad
>   [L,\partial^*] = i\bar{\partial}, \quad
>   [L,\bar{\partial}^*] = -i\partial. \tag{18.5}
> $$
>
> 由此推出跨项反交换 $\partial\bar{\partial}^*+\bar{\partial}^*\partial = 0 = \bar{\partial}\partial^*+\partial^*\bar{\partial}$，以及核心恒等式：
>
> $$
> \Delta_{\mathrm{d}} = 2\Delta_{\partial} = 2\Delta_{\bar{\partial}}. \tag{18.6}
> $$

**证明.** *第一步（先在平坦 ${\mathbb{C}}^n$ 上证明 $[\bar{\partial}^*,L]=i\partial$）。*在标准 ${\mathbb{C}}^n$ 上，$\omega_0 = \frac{i}{2}\sum_{k=1}^n \mathrm{d} z^k\wedge\mathrm{d}\bar z^k$，且 $\{\frac{1}{\sqrt{2}}\mathrm{d} z^k, \frac{1}{\sqrt{2}}\mathrm{d}\bar z^k\}$ 为点态标准正交基（因 $|\mathrm{d} z^k|_H^2=|\mathrm{d} x^k|^2+|\mathrm{d} y^k|^2=2$）。通过分部积分直接算得

$$
\bar{\partial}^* u = -2\sum_{k=1}^n \iota_{\partial_{\bar z^k}}\frac{\partial u}{\partial z^k}
$$

（检验：$n=1$ 时对 $u=f\,\mathrm{d}\bar z$ 与紧支 $\varphi$，$\langle\bar{\partial}\varphi,f\mathrm{d}\bar z\rangle_{L^2} = 2\int (\partial_{\bar z}\varphi)\bar f\,\mathrm{d} x\mathrm{d} y = \int\varphi\,\overline{(-2\partial_z f)}\,\mathrm{d} x\mathrm{d} y$，恰符）。因 $\omega_0$ 常系数，$\partial_{z^k}(\omega_0\wedge u) = \omega_0\wedge\partial_{z^k}u$；又内乘 $\iota_{\partial_{\bar z^k}}$ 是反导子，故

$$
\begin{aligned}
[\bar{\partial}^*,L]u
  &= -2\sum_{k=1}^n \Bigl[\iota_{\partial_{\bar z^k}}\bigl(\omega_0\wedge\partial_{z^k}u\bigr)
     - \omega_0\wedge\iota_{\partial_{\bar z^k}}(\partial_{z^k}u)\Bigr] \\
  &= -2\sum_{k=1}^n \bigl(\iota_{\partial_{\bar z^k}}\omega_0\bigr)\wedge \frac{\partial u}{\partial z^k}.
\end{aligned}
$$

直接计算 $\iota_{\partial_{\bar z^k}}\omega_0 = \frac{i}{2}\iota_{\partial_{\bar z^k}}(\mathrm{d} z^k\wedge\mathrm{d}\bar z^k) = -\frac{i}{2}\mathrm{d} z^k$，代入上式立得

$$
[\bar{\partial}^*,L]u = -2\sum_{k=1}^n\Bigl(-\frac{i}{2}\mathrm{d} z^k\Bigr)\wedge\frac{\partial u}{\partial z^k}
  = i\sum_{k=1}^n \mathrm{d} z^k\wedge\frac{\partial u}{\partial z^k} = i\partial u,
$$

即 $[L,\bar{\partial}^*] = -i\partial$。取复共轭得 $[L,\partial^*] = i\bar{\partial}$；再对二者取形式伴随即得 $[\Lambda,\bar{\partial}]=-i\partial^*$ 与 $[\Lambda,\partial]=i\bar{\partial}^*$。

*第二步（借 Kähler 法坐标推广至一般 Kähler 流形）。*固定任一点 $p\in M$，取定理 18.7(3) 给出的 Kähler 法坐标 $(w^1,\dots,w^n)$。由于式 (18.5) 两边至多涉及形式系数的一阶导数及度规张量至多一阶导数，而在 $p$ 点处 $g_{\alpha\bar\beta}(p)=\frac{1}{2}\delta_{\alpha\beta}$ 且一阶偏导全为零，故在点 $p$ 处所有涉及的算子（$L,\Lambda,\partial,\bar{\partial},\partial^*,\bar{\partial}^*$）与平坦 ${\mathbb{C}}^n$ 中的公式完全一致。由此 (18.5) 在 $M$ 上逐点成立。

*第三步（推导三大 Laplacian 等价）。*由 $\bar{\partial}^2=0$ 与 $[\Lambda,\bar{\partial}]=-i\partial^*$，直接展开

$$
-i(\bar{\partial}\partial^*+\partial^*\bar{\partial})
  = \bar{\partial}[\Lambda,\bar{\partial}] + [\Lambda,\bar{\partial}]\bar{\partial}
  = \bar{\partial}\Lambda\bar{\partial} - \bar{\partial}^2\Lambda + \Lambda\bar{\partial}^2 - \bar{\partial}\Lambda\bar{\partial} = 0,
$$

取共轭即得 $\partial\bar{\partial}^*+\bar{\partial}^*\partial=0$。因此展开 $\Delta_{\mathrm{d}} = (\partial+\bar{\partial})(\partial^*+\bar{\partial}^*) + (\partial^*+\bar{\partial}^*)(\partial+\bar{\partial})$ 时全部交叉项抵消，给出 $\Delta_{\mathrm{d}} = \Delta_\partial + \Delta_{\bar{\partial}}$。最后利用 $\partial\bar{\partial}=-\bar{\partial}\partial$ 与 (18.5) 验证 $\Delta_\partial = \Delta_{\bar{\partial}}$：

$$
\begin{aligned}
-i\Delta_\partial
  &= -i(\partial\partial^*+\partial^*\partial)
   = \partial[\Lambda,\bar{\partial}] + [\Lambda,\bar{\partial}]\partial \\
  &= \partial\Lambda\bar{\partial} - \partial\bar{\partial}\Lambda + \Lambda\bar{\partial}\partial - \bar{\partial}\Lambda\partial \\
  &= \partial\Lambda\bar{\partial} + \bar{\partial}\partial\Lambda - \Lambda\partial\bar{\partial} - \bar{\partial}\Lambda\partial \\
  &= [\partial,\Lambda]\bar{\partial} + \bar{\partial}[\partial,\Lambda]
   = -i\bar{\partial}^*\bar{\partial} - i\bar{\partial}\bar{\partial}^* = -i\Delta_{\bar{\partial}}.
\end{aligned}
$$

故 $\Delta_\partial = \Delta_{\bar{\partial}}$ 且 $\Delta_{\mathrm{d}} = 2\Delta_\partial = 2\Delta_{\bar{\partial}}$。 $\blacksquare$

由 $\Delta_{\bar{\partial}}$ 的椭圆性，在任意紧 Hermite 流形上同样有 Dolbeault–Hodge 分解 $\Omega^{p,q}(M)=\mathcal{H}^{p,q}_{\bar{\partial}}(M)\oplus\bar{\partial}\Omega^{p,q-1}(M)\oplus\bar{\partial}^*\Omega^{p,q+1}(M)$ 与有限维同构 $\mathcal{H}^{p,q}_{\bar{\partial}}(M)\cong H^{p,q}_{\bar{\partial}}(M)$，记**Hodge 数** $h^{p,q}(M)\coloneqq\dim_{\mathbb{C}} H^{p,q}_{\bar{\partial}}(M)$；且共轭星算子 $\bar *\alpha \coloneqq *\bar\alpha$ 与 $\Delta_{\bar{\partial}}$ 交换，给出 **Serre 对偶** $h^{p,q}=h^{n-p,n-q}$。一旦流形为 Kähler，式 (18.6) 便导出一系列全局拓扑约束：

> [!IMPORTANT] 定理 18.10（紧 Kähler 流形的 Hodge 分解、Hodge 菱形与 $\partial\bar{\partial}$-引理）
> 设 $(M^{2n},J,g)$ 为紧致 Kähler 流形。则：
>
> 1. **Hodge 分解**：$\Delta_{\mathrm{d}}=2\Delta_{\bar{\partial}}$ 保持双次数 $(p,q)$，从而
>
> $$
> H^k(M;{\mathbb{C}}) \cong \bigoplus_{p+q=k} H^{p,q}_{\bar{\partial}}(M),
>     \qquad
>     b_k(M) = \sum_{p+q=k} h^{p,q}(M).
> $$
> 2. **Hodge 菱形对称性与拓扑障碍**：除 Serre 对偶 $h^{p,q}=h^{n-p,n-q}$ 外，因 $\Delta_{\bar{\partial}}=\frac{1}{2}\Delta_{\mathrm{d}}$ 为实算子并与复共轭交换，恒有**Hodge 共轭对称** $h^{p,q} = h^{q,p}$；且对所有 $0\le p\le n$ 有 $h^{p,p}\ge 1$（因平行非零形式 $\omega^p$ 调和）。特别地，**所有奇数维 Betti 数 $b_{2k+1}(M)$ 必为偶数，且 $b_{2k}(M)\ge 1$（$0\le k\le n$）**。
> 3. **全局 $\partial\bar{\partial}$-引理**：若 $\alpha\in\Omega^{p,q}(M)$ 既 $\mathrm{d}$-闭又 $\mathrm{d}$-恰当（或 $\partial$-恰当，或 $\bar{\partial}$-恰当），则存在 $\gamma\in\Omega^{p-1,q-1}(M)$ 使 $\alpha = \partial\bar{\partial}\gamma$。

**证明.** (1) 与 (2) 直接源于 $\Delta_{\mathrm{d}}=2\Delta_{\bar{\partial}}$：若 $\alpha=\sum_{p+q=k}\alpha^{p,q}$ 满足 $\Delta_{\mathrm{d}}\alpha=0$，则 $2\sum\Delta_{\bar{\partial}}\alpha^{p,q}=0$；因 $\Delta_{\bar{\partial}}$ 保持每个 $\Omega^{p,q}(M)$，立得每一分量 $\Delta_{\bar{\partial}}\alpha^{p,q}=0$，故 $\mathcal{H}^k_{\mathbb{C}}(M)=\bigoplus_{p+q=k}\mathcal{H}^{p,q}_{\bar{\partial}}(M)$。复共轭将 $\mathcal{H}^{p,q}_{\bar{\partial}}$ 同构映至 $\mathcal{H}^{q,p}_{\bar{\partial}}$，得 $h^{p,q}=h^{q,p}$，于是 $b_{2k+1} = 2\sum_{p<q,\,p+q=2k+1} h^{p,q}$ 必为偶数。由于 $\nabla\omega=0$，所有外幂 $\omega^p\in\Omega^{p,p}(M)$ 平行从而既闭又余闭（调和），且 $\omega^n = n!\,\mathrm{d}\operatorname{Vol}\neq 0$ 保证 $\omega^p\neq 0$，故 $h^{p,p}\ge 1$。

(3) 设 $\alpha\in\Omega^{p,q}(M)$ 满足 $\mathrm{d}\alpha=0$ 且为 $\mathrm{d}$、$\partial$ 或 $\bar{\partial}$ 中任一算子的像。按 $\Delta_{\bar{\partial}}$-Hodge 分解写 $\alpha = H\alpha + \bar{\partial}\eta + \bar{\partial}^*\zeta$。因 $\mathcal{H}_{\bar{\partial}}=\mathcal{H}_{\partial}=\mathcal{H}_{\mathrm{d}}$，三种情形下 $\alpha$ 均与调和空间正交，故 $H\alpha=0$；又 $\bar{\partial}\alpha=0$ 推出 $\bar{\partial}^*\zeta=0$，于是 $\alpha=\bar{\partial}\eta$。再对 $\eta$ 作 $\Delta_\partial$-Hodge 分解 $\eta = H\eta + \partial\gamma + \partial^*\xi$，取 $\bar{\partial}$ 得 $\alpha = \bar{\partial}\partial\gamma + \bar{\partial}\partial^*\xi$（因 $\bar{\partial} H\eta=0$）。由反交换性 $\bar{\partial}\partial^*=-\partial^*\bar{\partial}$ 及 $\partial\alpha=0$，有 $\partial\partial^*(\bar{\partial}\xi)=-\partial(\bar{\partial}\partial^*\xi)=-\partial(\alpha-\bar{\partial}\partial\gamma)=0$，与 $\bar{\partial}\xi$ 作内积得 $\|\partial^*(\bar{\partial}\xi)\|_{L^2}^2=0$，故 $\bar{\partial}\partial^*\xi=0$，从而 $\alpha=\bar{\partial}\partial\gamma=\partial\bar{\partial}(-\gamma)$。 $\blacksquare$

> [!WARNING] 非 Kähler 紧复流形经典反例：Hopf 曲面 $S^1\times S^3$
> 令自由离散群 $\Gamma \coloneqq \{2^k I_2 \mid k\in{\mathbb{Z}}\}$ 通过伸缩作用在 ${\mathbb{C}}^2\setminus\{0\}$ 上，商空间 $M \coloneqq ({\mathbb{C}}^2\setminus\{0\})/\Gamma$ 称为**Hopf 曲面**。因为 $\Gamma$ 由全纯自同构生成，故 $M$ 是复 $2$ 维紧致复流形；极坐标分解 ${\mathbb{C}}^2\setminus\{0\}\cong {\mathbb{R}}_{>0}\times S^3$ 下 $\Gamma$ 仅作用于径向因子 ${\mathbb{R}}_{>0}/\langle 2^{\mathbb{Z}}\rangle\cong S^1$，故微分同胚于 $S^1\times S^3$。由 Künneth 公式计算 Betti 数：
>
> $$
> b_0(M)=1, \qquad b_1(M)=1, \qquad b_2(M)=0, \qquad b_3(M)=1, \qquad b_4(M)=1.
> $$
>
> 这里 $b_1(M)=1$ 为奇数且 $b_2(M)=0$，同时违背定理 18.10(2) 的两条必要条件。因此 Hopf 曲面 $S^1\times S^3$ 是紧致复流形，却**不可能装备任何 Kähler 度规**（亦不存在任何辛形式）。类似地，利用八元数叉积可在 $S^6$ 上构造殆复结构，但因 $b_2(S^6)=0$，$S^6$ 不可能是 Kähler 流形。

Kähler 恒等式的另一项重要推论是将代数上的 ${\mathfrak{sl}}_2({\mathbb{C}})$ 表示论（卷四第 13 章）直接嵌入上同调空间：

> [!IMPORTANT] 定理 18.11（Lefschetz 硬定理与本原分解）
> 在紧致 Kähler 流形 $(M^{2n},\omega)$ 上，定义次数计数算子 $H|_{\Omega^k} \coloneqq (k-n)\,\mathrm{id}$。则：
>
> 1. 三元组 $(L,\Lambda,H)$ 满足 ${\mathfrak{sl}}_2({\mathbb{C}})$ 对易关系：$[H,L]=2L$，$[H,\Lambda]=-2\Lambda$，$[L,\Lambda]=H$，且三者均与 $\Delta_{\mathrm{d}}$ 交换，故在有限维调和空间 $\mathcal{H}^*(M;{\mathbb{C}}) = \bigoplus_{k=0}^{2n}\mathcal{H}^k(M;{\mathbb{C}})$ 上诱导有限维 ${\mathfrak{sl}}_2({\mathbb{C}})$-表示。
> 2. **本原分解**：记本原调和空间 $P^k(M)\coloneqq\ker\Lambda\cap\mathcal{H}^k(M;{\mathbb{C}})$（当 $k>n$ 时 $P^k=0$）。则对任意 $0\le k\le 2n$ 有直和分解
>
> $$
> \mathcal{H}^k(M;{\mathbb{C}}) = \bigoplus_{r\ge (k-n)_+} L^r P^{k-2r}(M).
> $$
> 3. **Lefschetz 硬定理**：对任意 $0\le k\le n$，杯积映射
>
> $$
> L^k\colon H^{n-k}(M;{\mathbb{C}}) \xrightarrow{\;\sim\;} H^{n+k}(M;{\mathbb{C}}),
>     \qquad [\alpha] \longmapsto [\omega^k\wedge\alpha]
> $$
>
>   是线性同构。特别地，Betti 数具有单峰递增性：$b_0\le b_2\le\cdots\le b_{2\lfloor n/2\rfloor}$ 且 $b_1\le b_3\le\cdots\le b_{2\lfloor(n-1)/2\rfloor+1}$。

**证明.** (1) 因 $L$ 提升次数 $+2$、$\Lambda$ 降低次数 $-2$，$[H,L]=2L$ 与 $[H,\Lambda]=-2\Lambda$ 显然成立。验证 $[L,\Lambda]=H$ 只需在任意点正交基 $\{e^1,Je^1,\dots,e^n,Je^n\}$（$\omega=\sum e^j\wedge Je^j$）下逐一检验：$L=\sum_{j=1}^n \epsilon_j$ 与 $\Lambda=\sum_{j=1}^n \iota_j$ 分解为 $n$ 个彼此对易的二维复平面上的单模算子之和；在每个单平面上直接算得 $[\epsilon_j,\iota_j]$ 在 $0,1,2$-形式上分别等于 $-1,0,+1$（即 $\deg_j - 1$），求和即得 $[L,\Lambda] = (\sum_j\deg_j - n)\mathrm{id} = (k-n)\mathrm{id} = H$。再由定理 18.9，因 $[L,\mathrm{d}]=0$ 且 $[L,\partial^*]=i\bar{\partial}$、$[L,\bar{\partial}^*]=-i\partial$，算得 $[L,\Delta_{\mathrm{d}}] = [L,\mathrm{d}\mathrm{d}^*+\mathrm{d}^*\mathrm{d}] = \mathrm{d}[L,\mathrm{d}^*]+[L,\mathrm{d}^*]\mathrm{d} = i(\mathrm{d}(\bar{\partial}-\partial)+(\bar{\partial}-\partial)\mathrm{d}) = 0$（由 (18.2)）；取伴随即得 $[\Lambda,\Delta_{\mathrm{d}}]=0$。故 $L,\Lambda,H$ 保持有限维空间 $\mathcal{H}^*(M;{\mathbb{C}})$。

(2)–(3) 回顾卷四第 13 章有限维 ${\mathfrak{sl}}_2({\mathbb{C}})$-表示的完全可约性与权空间结构：每个不可约表示 $V_m$ 具有对称权链 $-m,-m+2,\dots,m-2,m$，最低权向量满足 $\Lambda v=0$（即本原元，对应次数 $k=n-m\le n$），其上逐次作用 $L$ 给出整个不可约子空间 $V_m=\bigoplus_{r=0}^m {\mathbb{C}} L^r v$，且 $L^m\colon V_m^{(-m)}\xrightarrow{\sim} V_m^{(+m)}$ 是同构。将 $\mathcal{H}^*(M;{\mathbb{C}})$ 分解为不可约 ${\mathfrak{sl}}_2({\mathbb{C}})$-模直和，按权值 $H=k-n$ 归并立即得到本原分解 (2)，并在权值 $-k$（次数 $n-k$）与 $+k$（次数 $n+k$）之间给出同构 $L^k\colon \mathcal{H}^{n-k}\xrightarrow{\sim}\mathcal{H}^{n+k}$。由于 $L\colon\mathcal{H}^{m-2}\to\mathcal{H}^m$ 在 $m\le n$ 时单射（对应不可约表示左半段上升算子单射），立得 $b_{m-2}\le b_m$（$m\le n$）。 $\blacksquare$

本原分解与 Hodge 星算子结合，进一步给出控制相交形式符号差的两大经典定理：

> [!IMPORTANT] 定理 18.12（Hodge–Riemann 双线性关系与 Hodge 指标定理）
> 设 $(M^{2n},\omega)$ 为复 $n$ 维紧致连通 Kähler 流形，记 $k\le n$ 时的本原 $(p,q)$-上同调空间为 $P^{p,q}(M)\coloneqq P^k(M)\cap H^{p,q}_{\bar{\partial}}(M)$（$p+q=k$）。在 $H^k(M;{\mathbb{C}})$ 上定义双线性型
>
> $$
> Q(\alpha,\beta) \coloneqq (-1)^{k(k-1)/2}\int_M \alpha\wedge\beta\wedge\omega^{n-k}.
> $$
>
>
> 1. **Hodge–Riemann 双线性关系**：当 $(p',q')\neq(q,p)$ 时 $P^{p,q}(M)$ 与 $P^{p',q'}(M)$ 关于 $Q$ 正交；且在每个 $P^{p,q}(M)$ 上，Hermite 型
>
> $$
> h(\alpha,\beta) \coloneqq i^{p-q}\,Q(\alpha,\bar\beta)
>     = i^{p-q}(-1)^{k(k-1)/2}\int_M \alpha\wedge\bar\beta\wedge\omega^{n-k} \tag{18.7}
> $$
>
>   严格正定。
> 2. **Hodge 指标定理（复曲面情形）**：当 $n=2$（紧致 Kähler 曲面）时，实 $(1,1)$-上同调空间 $H^{1,1}(M;{\mathbb{R}})\coloneqq H^{1,1}(M)\cap H^2(M;{\mathbb{R}})$ 上的交截双线性型 $I(\alpha,\beta)\coloneqq\int_M \alpha\wedge\beta$ 具有精确符号差 $(1,\, h^{1,1}-1)$：它在直线 ${\mathbb{R}}\cdot[\omega]$ 上正定，而在正交补本原子空间 $P^{1,1}(M;{\mathbb{R}})=[\omega]^\perp$ 上严格负定。
> 3. **Hodge 符号差公式**：当复维数 $n=2m$ 为偶数时，流形的中维拓扑符号差由 Hodge 数精确给出：
>
> $$
> \sigma(M) = \sum_{p,q=0}^{2m} (-1)^q\,h^{p,q}(M). \tag{18.8}
> $$

**证明要点.** (1) 在平坦 ${\mathbb{C}}^n$（进而由 Kähler 法坐标在任意 Kähler 流形上逐点）对本原 $(p,q)$-形式 $\alpha\in P^{p,q}(M)$（$p+q=k\le n$）利用 ${\mathfrak{sl}}_2$ 表示论计算 Hodge 星算子，可得恒等式

$$
*\alpha = \frac{(-1)^{k(k+1)/2}}{(n-k)!}\,i^{p-q}\,L^{n-k}\alpha.
$$

对调和本原元 $\alpha\in P^{p,q}(M)$ 取共轭得 $*\bar\alpha = \frac{(-1)^{k(k+1)/2}}{(n-k)!} i^{q-p}\bar\alpha\wedge\omega^{n-k}$。注意到 $p-q\equiv k\pmod 2$，有 $i^{q-p}=(-1)^{p-q}i^{p-q}=(-1)^k i^{p-q}$ 且 $(-1)^{k(k+1)/2+k}=(-1)^{k(k-1)/2}$，故

$$
\|\alpha\|_{L^2}^2 = \int_M \alpha\wedge *\bar\alpha
  = \frac{1}{(n-k)!}\,i^{p-q}(-1)^{k(k-1)/2}\int_M \alpha\wedge\bar\alpha\wedge\omega^{n-k}
  = \frac{h(\alpha,\alpha)}{(n-k)!}.
$$

因此当 $\alpha\neq 0$ 时 $h(\alpha,\alpha) = (n-k)!\|\alpha\|_{L^2}^2 > 0$，证毕正定性（双次数匹配直接给出不同 $(p,q)$ 间的正交性）。

(2) 当 $n=2$ 时，由本原分解 $H^{1,1}(M;{\mathbb{R}}) = {\mathbb{R}}\cdot[\omega]\oplus P^{1,1}(M;{\mathbb{R}})$ 且两子空间关于 $I$ 正交。一方面 $I(\omega,\omega)=\int_M\omega^2=2\operatorname{Vol}(M)>0$；另一方面对任意非零实类 $\alpha\in P^{1,1}(M;{\mathbb{R}})$（$p=q=1,k=2$），(1) 给出 $h(\alpha,\alpha) = i^0(-1)^1\int_M \alpha\wedge\alpha = -I(\alpha,\alpha) > 0$，故 $I$ 在 $P^{1,1}(M;{\mathbb{R}})$ 上严格负定，符号差为 $(1, h^{1,1}-1)$。

(3) 对 $n=2m$，按定理 18.11(2) 将中维上同调分解为 $H^{2m}(M;{\mathbb{C}})=\bigoplus_{r=0}^m\bigoplus_{p+q=2m-2r} L^r P^{p,q}(M)$。由 (1)，每个 $L^r P^{p,q}$ 上的 Hermite 型 $I(\alpha,\bar\beta)$ 具有符号 $(-1)^q$。另一方面，$P^{p,q}$ 生成的整条 Lefschetz 链在右端的贡献为 $\sum_{j=0}^{2r}(-1)^{q+j}\dim P^{p,q}=(-1)^q\dim P^{p,q}$。逐链求和，即得 (18.8)（例如在 $K3$ 曲面上立即验证 $b_2^+=2h^{2,0}+1=3$、$b_2^-=h^{1,1}-1=19$、$\sigma(K3)=1+1+1+1-20=-16$）。 $\blacksquare$

与控制内部同调对称性的 Lefschetz 硬定理相伴，**Lefschetz 超平面定理**（Lefschetz hyperplane theorem）揭示了光滑射影超曲面与环境空间在低维同伦与同调上的高度刚性。

> [!IMPORTANT] 定理 18.13（Lefschetz 超平面定理）
> 设 $M\subset{\mathbb{CP}}^N$ 为复 $n$ 维光滑射影代数流形，$H\subset{\mathbb{CP}}^N$ 为与 $M$ 横截相交的超平面，记光滑超平面截面为 $Y \coloneqq M\cap H$。则包含映射 $\iota\colon Y\hookrightarrow M$ 诱导的同伦群与整系数同调群同态
>
> $$
> \iota_*\colon \pi_k(Y)\longrightarrow \pi_k(M),
>   \qquad
>   \iota_*\colon H_k(Y;{\mathbb{Z}})\longrightarrow H_k(M;{\mathbb{Z}})
> $$
>
> 对一切 $k < n-1$ 皆为同构，对 $k = n-1$ 皆为满射（对偶地，$\iota^*\colon H^k(M;{\mathbb{Z}})\to H^k(Y;{\mathbb{Z}})$ 在 $k<n-1$ 时同构、$k=n-1$ 时单射）。

**Andreotti–Frankel Morse 理论证明.** 开补集 $U \coloneqq M\setminus Y$ 是仿射空间 ${\mathbb{C}}^N = {\mathbb{CP}}^N\setminus H$ 中的闭复 $n$ 维子流形。由第 17 章命题 17.15，对几乎所有基点 $p_0\in{\mathbb{C}}^N$，欧氏距离平方函数 $f(z)\coloneqq\|z-p_0\|^2|_U$ 是 $U$ 上的真穷竭 Morse 函数（所有子水平集 $U^R = \{z\in U\mid f(z)\le R\}$ 皆紧致）。

断言 $f$ 的每个临界点 $p\in\operatorname{Crit}(f)$ 的 Morse 指标必满足 $\lambda(p)\le n$。事实上，在 $p$ 附近取 $U$ 的局部全纯坐标 $(z^1,\dots,z^n)$，将嵌入写为 $Z=(Z^1(z),\dots,Z^N(z))\in{\mathbb{C}}^N$。直接计算 $f = \sum_{\alpha=1}^N |Z^\alpha - p_0^\alpha|^2$ 的复 Levi 型得

$$
\frac{\partial^2 f}{\partial z^j\partial\bar z^k}(p)
  = \sum_{\alpha=1}^N \frac{\partial Z^\alpha}{\partial z^j}(p)\overline{\frac{\partial Z^\alpha}{\partial z^k}(p)},
$$

因 $U\hookrightarrow{\mathbb{C}}^N$ 是全纯浸入，此 Hermite 矩阵严格正定。在实切空间 $T_p U$ 上，对任意非零实切向量 $v$（对应复坐标分量 $v^j$），直接展开二阶导数得实 Hessian 恒等式

$$
\operatorname{Hess}_{{\mathbb{R}}}(f)_p(v,v) + \operatorname{Hess}_{{\mathbb{R}}}(f)_p(Jv, Jv)
  = 4\sum_{j,k=1}^n \frac{\partial^2 f}{\partial z^j\partial\bar z^k}(p)\,v^j\bar v^k > 0.
$$

设 $V_-\subset T_p U$ 为 $\operatorname{Hess}_{{\mathbb{R}}}(f)_p$ 的极大严格负定子空间（$\dim_{{\mathbb{R}}} V_- = \lambda(p)$）。上式表明 $V_-\cap J(V_-)=\{0\}$（若非零向量 $v\in V_-\cap J(V_-)$，则 $v$ 与 $-Jv$ 同属 $V_-$，导致左端严格为负，矛盾）。因此 $2\lambda(p) = \dim_{{\mathbb{R}}} V_- + \dim_{{\mathbb{R}}} J(V_-) \le \dim_{{\mathbb{R}}} T_p U = 2n$，即 $\lambda(p)\le n$。

由横截性，$Y$ 附近可取局部法坐标 $w$ 使 $Y=\{w=0\}$，而 $1/f$ 形如 $a|w|^2$（$a$ 光滑且严格正）。故 $1/f$ 在法向上有非退化极小值，可取充分大的正则值 $R$，使 $M\setminus\operatorname{int}(U^R)$ 恰同胚于 $Y$ 在 $M$ 中的闭管状邻域 $N(Y)\simeq Y$。在 $U^R$ 上考察反号 Morse 函数 $g \coloneqq -f$：其每个临界点的 Morse 指标变为 $2n - \lambda(p) \ge n$。由第 17 章第二 Morse 基本定理，$M = N(Y)\cup U^R$ 同伦等价于在 $Y$ 上依次附着若干维数 $\ge n$ 的胞腔所得的 CW 复形。由此立即得相对同伦群与相对同调群在低维全部消失：$\pi_k(M,Y)=0$ 与 $H_k(M,Y;{\mathbb{Z}})=0$（$\forall\,k\le n-1$）。代入空间对 $(M,Y)$ 的同伦与同调长正合列即证定理结论。 $\blacksquare$

特别地，任意 $d$ 次光滑射影超曲面 $X_d\subset{\mathbb{CP}}^N$ 经 $d$ 次 Veronese 嵌入 ${\mathbb{CP}}^N\hookrightarrow{\mathbb{CP}}^{\binom{N+d}{d}-1}$ 可实现为线性超平面截面；当 $N\ge 3$（即 $\dim_{\mathbb{C}} X_d = N-1\ge 2$）时，定理 18.13 给出 $\pi_1(X_d)\cong\pi_1({\mathbb{CP}}^N)=0$，严格保证了下节中 $K3$ 曲面与五次 Calabi–Yau 三折的单连通性。这一结论同样推广至下节定义 18.14 中的一般正全纯线丛 $L>0$：若 $Y = s^{-1}(0)$ 为全纯截面 $s\in H^0(M,L)$ 的光滑横截零点集，可直接在 $U=M\setminus Y$ 上取正曲率度规 $h$ 构造内蕴穷竭函数 $f \coloneqq -\ln|s|_h^2$。由 $s$ 在 $U$ 上无零点且全纯立得其复 Levi 型满足 $i\partial\bar{\partial} f = i\Theta_h > 0$；对 $f$ 在紧子水平集上作充分小的 $C^2$ 扰动即可在保持复 Levi 型严格正定的前提下化为 Morse 函数，上述指标界 $\lambda(p)\le n$ 与胞腔附着论证遂原样成立。这里直接使用 $s$ 的横截性至关重要：当 $k>1$ 时，$s^{\otimes k}$ 虽与 $s$ 有相同的零点集，却在 $Y$ 上有重零点。

## 18.3 Kodaira 消没、射影嵌入与 Calabi–Yau 流形

本节将 Kähler 恒等式推广至带曲率的全纯线丛，并揭示曲率符号如何控制射影嵌入与 Ricci 平坦几何。

> [!NOTE] 定义 18.14（全纯线丛的 Chern 联络与正线丛）
> 设 $L\to M$ 是复流形 $M$ 上的全纯线丛，配有光滑 Hermite 纤维度规 $h$。
>
> 1. $L$ 上存在唯一与全纯结构及度规相容的联络——**Chern 联络** $D = D' + D''$（要求 $D''=\bar{\partial}$ 且 $\mathrm{d} h(s_1,s_2)=h(Ds_1,s_2)+h(s_1,Ds_2)$）。在局部无零点全纯标架 $s$ 下，记实函数 $h(z)\coloneqq|s(z)|_h^2>0$，则局部联络 $1$-形式为 $A = \partial\ln h$，曲率 $(1,1)$-形式为
>
> $$
> \Theta_h \coloneqq D^2 = \bar{\partial} A = \bar{\partial}\partial\ln h = -\partial\bar{\partial}\ln h. \tag{18.9}
> $$
>
>   按第 16 章 Chern–Weil 约定，$\frac{i}{2\pi}\Theta_h$ 是代表第一 Chern 类 $c_1(L)\in H^2(M;{\mathbb{Z}})$ 的闭实 $(1,1)$-形式。
> 2. 若 $L$ 上存在 Hermite 度规 $h$ 使 $\frac{i}{2\pi}\Theta_h$ 处处为严格正定 $(1,1)$-形式（从而定义 $M$ 上的 Kähler 度规），则称 $L$ 为**正线丛**（positive line bundle），记作 $L>0$。

例如在 ${\mathbb{CP}}^n$ 上，超平面线丛 ${\mathcal{O}}(1)$ 的自然纤维度规在仿射图卡 $U_0$ 上满足 $h(z)=(1+|z|^2)^{-1}$，代入 (18.9) 得 $\frac{i}{2\pi}\Theta_h = \frac{i}{2\pi}\partial\bar{\partial}\ln(1+|z|^2) = \omega_{\mathrm{FS}} > 0$，故 ${\mathcal{O}}(1)>0$ 且 $c_1({\mathcal{O}}(1))=[\omega_{\mathrm{FS}}]$。

> [!IMPORTANT] 定理 18.15（Bochner–Kodaira–Nakano 恒等式与 Kodaira 消没定理）
> 设 $(M^{2n},\omega)$ 为紧致 Kähler 流形，$(L,h)$ 为 Hermite 全纯线丛，记 $D=D'+D''$ 为其 Chern 联络及对应的两个 Laplacian $\Delta_{\partial}\coloneqq D'(D')^*+(D')^*D'$、$\Delta_{\bar{\partial}}\coloneqq D''(D'')^*+(D'')^*D''$。则：
>
> 1. **Bochner–Kodaira–Nakano 恒等式**：在 $\Omega^{p,q}(M,L)$ 上成立
>
> $$
> \Delta_{\bar{\partial}} - \Delta_{\partial} = [i\Theta_h, \Lambda]. \tag{18.10}
> $$
> 2. **Kodaira–Akizuki–Nakano 消没定理**：若 $L>0$，则对一切满足 $p+q>n$ 的指标均有 $H^{p,q}_{\bar{\partial}}(M,L)=0$。特别地，取 $p=n$（此时 $\Omega^{n,q}(M,L)=\Omega^{0,q}(M,K_M\otimes L)$，其中 $K_M\coloneqq\Lambda^{n,0}T^*M$ 为**典范线丛**），立得 **Kodaira 消没定理**：
>
> $$
> H^q(M, K_M\otimes L) = 0, \qquad \forall\,q > 0.
> $$

**证明.** (1) 仿照定理 18.9，在任意点 $p$ 同时取 $M$ 的 Kähler 法坐标与 $L$ 的法全纯标架（$h(p)=1, \mathrm{d} h(p)=0$），因 Kähler 恒等式仅涉及一阶导数，丛值情形仍成立 $[\Lambda,D']=i(D'')^*$ 与 $[\Lambda,D'']=-i(D')^*$。记反交换子 $\{A,B\}\coloneqq AB+BA$。直接展开两项（不依赖任何额外记号约定）：

$$
\begin{aligned}
\{D'', [\Lambda, D']\}
  &= D''\Lambda D' - D''D'\Lambda + \Lambda D'D'' - D'\Lambda D'', \\
  \{D', [D'', \Lambda]\}
  &= D'D''\Lambda - D'\Lambda D'' + D''\Lambda D' - \Lambda D''D'.
\end{aligned}
$$

两式相减，利用 $D^2 = D'D'' + D''D' = \Theta_h$（纯 $(1,1)$-型故 $(D')^2=(D'')^2=0$），得

$$
\{D'', [\Lambda, D']\} - \{D', [D'', \Lambda]\}
  = -(D'D''+D''D')\Lambda + \Lambda(D'D''+D''D')
  = -[\Theta_h, \Lambda].
$$

两边同乘 $-i$，并代入 $-i[\Lambda,D']=(D'')^*$ 与 $-i[D'',\Lambda]=i[\Lambda,D'']=(D')^*$，立即化为

$$
\{D'',(D'')^*\} - \{D',(D')^*\} = [i\Theta_h,\Lambda],
$$

即 $\Delta_{\bar{\partial}} - \Delta_{\partial} = [i\Theta_h,\Lambda]$。

(2) 若 $L>0$，因 Dolbeault 上同调 $H^{p,q}_{\bar{\partial}}(M,L)$ 不依赖 Kähler 度规与纤维度规的选取（Dolbeault 同构），且 (1) 对任意 Kähler 形式成立，可改取 Kähler 形式恰为正 $(1,1)$-形式 $\omega \coloneqq i\Theta_h$，则曲率楔积算子 $i\Theta_h\wedge\cdot$ 正是 Lefschetz 算子 $L_\omega$。于是在 $\Omega^{p,q}(M,L)$ 上，由定理 18.11(1) 得 $[i\Theta_h,\Lambda_\omega] = [L_\omega,\Lambda_\omega] = (p+q-n)\,\mathrm{id}$。对任意 $\Delta_{\bar{\partial}}$-调和形式 $u\in\mathcal{H}^{p,q}_{\bar{\partial}}(M,L)$，与 $u$ 作 $L^2$ 内积：

$$
0 = \langle\Delta_{\bar{\partial}} u, u\rangle_{L^2}
    = \langle\Delta_\partial u, u\rangle_{L^2} + (p+q-n)\|u\|_{L^2}^2
    \ge (p+q-n)\|u\|_{L^2}^2.
$$

当 $p+q>n$ 时系数 $p+q-n>0$，必有 $u=0$，由 Dolbeault–Hodge 同构即得 $H^{p,q}_{\bar{\partial}}(M,L)=0$。 $\blacksquare$

Kodaira 消没定理建立了复微分几何与代数几何之间的直接联系：

> [!IMPORTANT] 定理 18.16（Kodaira 嵌入定理）
> 紧致复流形 $M$ 可全纯嵌入某个复射影空间 ${\mathbb{CP}}^N$（从而由 Chow 定理成为光滑射影代数簇），当且仅当 $M$ 上存在正全纯线丛 $L>0$（等价地，存在 Kähler 形式 $\omega$ 使 $[\omega]\in H^2(M;{\mathbb{Z}})$，此类流形称为**Hodge 流形**）。

其必要性已由例 18.8 给出（限制 ${\mathcal{O}}_{{\mathbb{CP}}^N}(1)|_M$ 即得正线丛）；充分性的证明思路如下：对任意两点 $p\neq q$ 作两点吹胀、对任意一点 $p$ 作单点吹胀 $\pi\colon\widetilde{M}\to M$（例外除子记为 $E$），利用 Kodaira 消没定理证得当 $k\gg 1$ 时 $H^1(\widetilde{M},\pi^*L^{\otimes k}\otimes {\mathcal{O}}(-E))=0$（两点情形）与 $H^1(\widetilde{M},\pi^*L^{\otimes k}\otimes {\mathcal{O}}(-2E))=0$（单点情形），由长正合列分别得到分离两点和分离一阶喷射的截面。先用单点情形与紧性取有限覆盖，把各次幂升到公倍数，得到无基点的全纯浸入，它已能分离对角线邻域内的不同点。再对 $M\times M$ 中该邻域的紧补集用两点情形取有限覆盖，再次取公倍数，就得到同时分离点和切向量的截面系。取此时 $H^0(M,L^{\otimes k})$ 的基 $\{\sigma_0,\dots,\sigma_N\}$，故映射 $x\mapsto[\sigma_0(x):\cdots:\sigma_N(x)]\in{\mathbb{CP}}^N$ 是全纯嵌入。

现在转向 Kähler 流形的 Ricci 曲率。由 $\nabla J=0$，Riemann 曲率张量满足 $R(X,Y)JZ = JR(X,Y)Z$，从而 Ricci 张量满足 $\operatorname{Ric}(JX,JY)=\operatorname{Ric}(X,Y)$。定义 **Ricci 形式**为 $\rho(X,Y)\coloneqq\operatorname{Ric}(JX,Y)$。

> [!IMPORTANT] 命题 18.17（Kähler Ricci 形式公式与第一 Chern 类）
> 在 Kähler 流形 $(M^{2n},J,g)$ 的局部全纯坐标下，记 $g_{\alpha\bar\beta}=g(\partial_{z^\alpha},\partial_{\bar z^\beta})$，则 Ricci 形式为闭实 $(1,1)$-形式且精确满足
>
> $$
> \rho = -i\partial\bar{\partial}\ln\det(g_{\alpha\bar\beta}). \tag{18.11}
> $$
>
> 进一步，典范线丛 $K_M=\Lambda^{n,0}T^*M$ 的 Chern 曲率为 $\Theta_{K_M} = i\rho$，从而 $\frac{1}{2\pi}\rho$ 代表流形的第一 Chern 类 $c_1(M) \coloneqq c_1(T^{1,0}M) = -c_1(K_M)$。

**证明.** 因 $(M,J,g)$ 为 Kähler 流形，Levi–Civita 联络 $\nabla$ 与全纯切丛 $T^{1,0}M$ 上的 Chern 联络重合（因 $\nabla J=0$ 且无挠性推出 $\nabla^{0,1}=\bar{\partial}$）。在局部全纯标架 $\{\partial_{z^\alpha}\}$ 下，诱导至反典范线丛 $K_M^{-1}=\det(T^{1,0}M)$ 的标架 $\partial_{z^1}\wedge\cdots\wedge\partial_{z^n}$ 的 Hermite 模方恰为 $h_{\det} = \det(g_{\alpha\bar\beta})$（差正常数倍，被 $\partial\bar{\partial}\ln$ 消去）。按 (18.9)，$K_M^{-1}$ 的曲率为 $\Theta_{K_M^{-1}} = -\partial\bar{\partial}\ln\det(g_{\alpha\bar\beta})$，而第一 Bianchi 恒等式给出 $\operatorname{Ric}(X,Y) = \frac{1}{2}\operatorname{tr}_{{\mathbb{R}}}(R(X,JY)\circ J) = i\operatorname{tr}_{{\mathbb{C}}}(R(X,JY))$，故 $\rho(X,Y) = \operatorname{Ric}(JX,Y) = i\Theta_{K_M^{-1}}(X,Y) = -i\partial\bar{\partial}\ln\det(g_{\alpha\bar\beta})(X,Y)$。由此 $\Theta_{K_M} = -\Theta_{K_M^{-1}} = i\rho$，且 $\frac{1}{2\pi}\rho = \frac{i}{2\pi}\Theta_{K_M^{-1}}$ 代表 $c_1(K_M^{-1}) = c_1(T^{1,0}M)$。 $\blacksquare$

以 ${\mathbb{CP}}^n$ 上的几何 Fubini–Study 形式 $\Omega_{\mathrm{FS}}=i\partial\bar{\partial}\ln(1+|z|^2)$ 为例：由 (18.4) 在 $z=(r,0,\dots,0)$ 处算得 $\det(g_{\alpha\bar\beta}) = (1+|z|^2)^{-(n+1)}$，代入 (18.11) 立得

$$
\rho = (n+1)\,i\partial\bar{\partial}\ln(1+|z|^2) = (n+1)\Omega_{\mathrm{FS}} = 2\pi(n+1)\omega_{\mathrm{FS}},
$$

故 $g_{\mathrm{FS}}$ 是 **Kähler–Einstein 度规**：$\operatorname{Ric}(g_{\mathrm{FS}}) = (n+1)g_{\mathrm{FS}}$（在 ${\mathbb{CP}}^1$ 上为 $\operatorname{Ric}(g_{\mathrm{FS}})=2g_{\mathrm{FS}}$ 且 $\int_{{\mathbb{CP}}^1}\frac{\rho}{2\pi}=2=c_1(T{\mathbb{CP}}^1)$）。注意 Ricci 张量对度规伸缩不变（$\operatorname{Ric}(\lambda g)=\operatorname{Ric}(g)$），因此若改用整正规化度规 $\tilde g_{\mathrm{FS}}=\frac{1}{2\pi}g_{\mathrm{FS}}$，其 Einstein 常数为 $2\pi(n+1)$，但 Ricci 形式 $\rho$ 保持不变。

既然任意 Kähler 度规的 Ricci 形式 $\rho$ 均落在拓扑类 $2\pi c_1(M)$ 中，一个自然的逆问题是：给定 $2\pi c_1(M)$ 中的任意目标闭 $(1,1)$-形式 $\rho_1$，能否在同一 Kähler 类 $[\omega]$ 内找到唯一度规实现它？这正是著名的 Calabi 猜想，由丘成桐（S.-T. Yau）证明：

> [!IMPORTANT] 定理 18.18（Calabi 猜想与 Yau 定理）
> 设 $(M^{2n},\omega)$ 为紧致 Kähler 流形，$\rho$ 为其 Ricci 形式。则对任意代表 $2\pi c_1(M)$ 的闭实 $(1,1)$-形式 $\rho_1$，在同调类 $[\omega]$ 中存在**唯一** Kähler 度规，其 Kähler 形式 $\omega_1\in[\omega]$ 的 Ricci 形式恰好等于 $\rho_1$。

**化归为复 Monge–Ampère 方程、唯一性与连续法骨架.** *第一步（化归为复 Monge–Ampère 方程）。*逐个连通分支论证，可设 $M$ 连通。因 $[\rho_1]=[\rho]=2\pi c_1(M)$，由定理 18.10(3) 的全局 $\partial\bar{\partial}$-引理，存在实光滑函数 $F\in C^\infty(M,{\mathbb{R}})$ 使 $\rho_1 = \rho - i\partial\bar{\partial} F$，且通过加常数唯一规范化使 $\int_M e^F\omega^n = \int_M \omega^n$。同调类 $[\omega]$ 中任意 Kähler 形式皆可唯一写为 $\omega_1 = \omega + i\partial\bar{\partial}\varphi > 0$（$\int_M \varphi\,\omega^n = 0$）。由 (18.11)，两度规 Ricci 形式之差为

$$
\rho_1 - \rho = -i\partial\bar{\partial}\ln\frac{\det(g_{j\bar k}+\partial_j\partial_{\bar k}\varphi)}{\det(g_{j\bar k})}
  = -i\partial\bar{\partial}\ln\frac{(\omega+i\partial\bar{\partial}\varphi)^n}{\omega^n}.
$$

因此 $\rho_1$ 成为 $\omega_1$ 的 Ricci 形式（结合 $\int_M \omega_1^n=\int_M\omega^n=\int_M e^F\omega^n$）完全等价于二阶完全非线性椭圆方程——**复 Monge–Ampère 方程**：

$$
\frac{(\omega + i\partial\bar{\partial}\varphi)^n}{\omega^n} = e^F
  \iff \det\bigl(g_{j\bar k}+\partial_j\partial_{\bar k}\varphi\bigr) = e^F\det(g_{j\bar k}),
  \quad \int_M \varphi\,\omega^n = 0. \tag{18.12}
$$

*第二步（Calabi 唯一性证明）。*设 $\omega_1=\omega+i\partial\bar{\partial}\varphi$ 与 $\omega$ 满足同一方程，即 $\omega_1^n=\omega^n$。因 $2$-形式楔积可交换，因式分解得

$$
0 = \omega_1^n - \omega^n = i\partial\bar{\partial}\varphi\wedge \sum_{k=0}^{n-1}\omega_1^k\wedge\omega^{n-1-k}.
$$

引入 $\mathrm{d}^c \coloneqq i(\bar{\partial}-\partial)$（使 $\mathrm{d}\mathrm{d}^c = 2i\partial\bar{\partial}$），两边同乘 $2\varphi$ 并记闭形式 $\Psi \coloneqq \sum_{k=0}^{n-1}\omega_1^k\wedge\omega^{n-1-k}$，由 Leibniz 律得

$$
0 = \varphi\,\mathrm{d}\mathrm{d}^c\varphi\wedge\Psi = \mathrm{d}(\varphi\,\mathrm{d}^c\varphi\wedge\Psi) - \mathrm{d}\varphi\wedge\mathrm{d}^c\varphi\wedge\Psi.
$$

在闭流形 $M$ 上积分并用 Stokes 定理消去全微分项，得

$$
\sum_{k=0}^{n-1} \int_M \mathrm{d}\varphi\wedge\mathrm{d}^c\varphi\wedge\omega_1^k\wedge\omega^{n-1-k} = 0.
$$

在任意点处同时对角化正定 Hermite 形式 $\omega$ 与 $\omega_1$，可见 $\mathrm{d}\varphi\wedge\mathrm{d}^c\varphi\wedge\omega_1^k\wedge\omega^{n-1-k}$ 是 $|\mathrm{d}\varphi|^2$ 的正加权体积形式。因此每点必有 $\mathrm{d}\varphi=0$，结合 $\int_M\varphi\,\omega^n=0$ 即得 $\varphi\equiv 0$，证毕唯一性。

*第三步（连续法：开性与先验估计）。*考虑单参数族方程 $\operatorname{Cal}(\varphi_t) \coloneqq \ln\frac{(\omega+i\partial\bar{\partial}\varphi_t)^n}{\omega^n} = tF + c_t$（$t\in[0,1]$，其中 $c_t$ 保证右边积分归一化）。$t=0$ 有平凡解 $\varphi_0=0$。计算算子 $\operatorname{Cal}$ 在解 $\varphi_t$（对应度规 $\omega_t$）处的线性化微分：

$$
\operatorname{Cal}_{*}(v) = \frac{n\,i\partial\bar{\partial} v\wedge\omega_t^{n-1}}{\omega_t^n}
  = \Lambda_{\omega_t}(i\partial\bar{\partial} v) = -\Delta_{\bar{\partial},\omega_t} v.
$$

将方程右端的常数一并作为未知量。由椭圆理论，$-\Delta_{\bar{\partial},\omega_t}$ 从对 $\omega^n$ 零均值的 $C^{2,\alpha}$ 空间同构到对 $\omega_t^n$ 零均值的 $C^{0,\alpha}$ 空间，常数参数恰补足余下一维。故由 Banach 隐函数定理及积分归一化即得可解参数集 $I\subset[0,1]$ 是开集。最困难的闭性证明由 Yau 完成：他建立了方程 (18.12) 解的一致 $C^0$ 估计（Moser 迭代）、$C^2$ 估计（构造极大值原理辅助函数）与 $C^{2,\alpha}$ 估计（Calabi 三阶导数估计或 Evans–Krylov 定理），由此用 Arzelà–Ascoli 紧性证明 $I$ 亦闭，从而 $I=[0,1]$，$t=1$ 存在唯一光滑解。 $\blacksquare$

> [!NOTE] 定义 18.19（Calabi–Yau 流形与 $\mathrm{SU}(n)$ 完整群）
> 满足第一 Chern 类为零（$c_1(M)=0$，通常要求典范丛平凡 $K_M\cong{\mathcal{O}}_M$ 且基本群有限）的紧致 Kähler 流形称为 **Calabi–Yau 流形**。由定理 18.18（取 $\rho_1=0$），其每个 Kähler 类中存在唯一 **Ricci 平坦 Kähler 度规**（$\operatorname{Ric}=0$）。当 $M$ 单连通时，Ricci 平坦等价于 $K_M$ 的 Chern 联络平坦，等价于存在全局平行的非零全纯体积形式 $\Omega\in\Omega^{n,0}(M)$，等价于 Riemann 完整群归约至特殊酉群 $\operatorname{Hol}(M)\subseteq\mathrm{SU}(n)$。

#### 例 18.20（经典 Calabi–Yau 实例：$K3$ 曲面与五次三折）

设 $X\subset{\mathbb{CP}}^N$ （$N\ge2$）是由 $d$ 次齐次多项式定义的复 $(N-1)$ 维光滑射影超曲面。由 ${\mathbb{CP}}^N$ 上的 Euler 正合列知 $K_{{\mathbb{CP}}^N}\cong{\mathcal{O}}_{{\mathbb{CP}}^N}(-(N+1))$，而超曲面法丛为 $N_{X/{\mathbb{CP}}^N}\cong{\mathcal{O}}_{{\mathbb{CP}}^N}(d)|_X$。对切丛短正合列 $0\to TX\to T{\mathbb{CP}}^N|_X\to N_{X/{\mathbb{CP}}^N}\to 0$ 取最高次外幂，即得**伴随公式**（adjunction formula）：

$$
K_X \cong K_{{\mathbb{CP}}^N}|_X \otimes N_{X/{\mathbb{CP}}^N} \cong {\mathcal{O}}_X(d - N - 1),
  \qquad c_1(TX) = (N+1-d)\,H|_X,
$$

其中 $H=c_1({\mathcal{O}}(1))$。因此 $c_1(TX)=0 \iff K_X\cong{\mathcal{O}}_X \iff d=N+1$。这立即给出无限族紧致 Calabi–Yau 流形（由定理 18.13 的 Lefschetz 超平面定理，当 $N\ge 3$ 时均单连通）：

- $N=2, d=3$：${\mathbb{CP}}^2$ 中的三次光滑曲线（如 $Z_0^3+Z_1^3+Z_2^3=0$），即复一维椭圆曲线 $T^2$，其 Ricci 平坦度规即平坦度规；
- $N=3, d=4$：${\mathbb{CP}}^3$ 中的四次光滑曲面（如 Fermat 四次曲面 $Z_0^4+Z_1^4+Z_2^4+Z_3^4=0$），即著名的 **$K3$ 曲面**（$\dim_{\mathbb{C}}=2$，$\pi_1=0$，$h^{2,0}=h^{0,2}=1, h^{1,0}=0, h^{1,1}=20, \chi=24$，完整群 $\mathrm{SU}(2)=\mathrm{Sp}(1)$，因而是紧致超 Kähler 流形）；
- $N=4, d=5$：${\mathbb{CP}}^4$ 中的五次光滑超曲面（如 Fermat 五次三折 $\sum_{j=0}^4 Z_j^5=0$），即 **五次 Calabi–Yau 三折**（Quintic Threefold，$\dim_{\mathbb{C}}=3$，$\pi_1=0$，$h^{1,1}=1, h^{2,1}=101, \chi=-200$，完整群 $\mathrm{SU}(3)$）。

### 18.3.1 Kähler–Einstein 度规、校准几何与复结构形变理论

Yau 定理在 $c_1(M)=0$ 时给出了 Ricci 平坦度规的完备答案；更一般地，询问紧致 Kähler 流形何时容许**Kähler–Einstein 度规**（Kähler–Einstein metric，即 $\operatorname{Ric}(\omega) = \lambda\omega$，$\lambda\in\{-1,0,+1\}$）首先要求第一 Chern 类为负、零或正；在这三种情形下，存在性问题分别如下：

1. **负情形 $c_1(M)<0$（$K_M>0$，$\lambda=-1$）**：经 **Aubin–Yau 定理**，方程化归为 $\frac{(\omega+i\partial\bar{\partial}\varphi)^n}{\omega^n} = e^{\varphi+F}$，其中附加的 $+\varphi$ 项直接提供了极大值原理下的 $C^0$ 先验界，故唯一 Kähler–Einstein 度规*恒存在*；
2. **零情形 $c_1(M)=0$（$\lambda=0$）**：即 Calabi–Yau 流形，由定理 18.18 每个 Kähler 类中存在唯一 Ricci 平坦度规；
3. **正情形 $c_1(M)>0$（反典范丛 $K_M^{-1}>0$，称 **Fano 流形**，$\lambda=+1$）**：此时存在非平凡几何障碍——Matsushima 定理要求全纯自同构群 $\operatorname{Aut}(M)$ 必须为约化群（直接排除了 ${\mathbb{CP}}^2$ 吹胀 $1$ 点或 $2$ 点后的曲面），而 Futaki 不变量给出全纯向量场上的进一步积分障碍。历经数十年发展，**Yau–Tian–Donaldson 定理**（由 Chen–Donaldson–Sun 与 Tian 独立完成证明）最终确立了微分几何与代数几何之间的精确等价：Fano 流形 $M$ 容许 Kähler–Einstein 度规，当且仅当 $(M, K_M^{-1})$ 在代数几何意义下是 **K-多稳定**（K-polystable）的（即对一切非乘积的正规测试构型，广义 Donaldson–Futaki 不变量严格为正，对乘积构型为零）。

在 Calabi–Yau 与特殊完整群流形内部，平行微分形式通过**校准几何**（calibrated geometry）系统地识别出全局体积极小的子流形。

> [!NOTE] 定义 18.21（校准形式与校准子流形）
> 设 $(M,g)$ 为 Riemann 流形。一个闭 $k$-形式 $\phi\in\Omega^k(M)$（$\mathrm{d}\phi=0$）称为**校准形式**（calibration），若对任意点 $x\in M$ 及任意定向 $k$ 维切子空间 $V\subset T_x M$，均有 $\phi|_V \le \mathrm{d}\operatorname{Vol}_V$（即对 $V$ 的任意正定向标准正交基 $e_1,\dots,e_k$ 满足 $\phi(e_1,\dots,e_k)\le 1$）。定向 $k$ 维子流形 $N\subset M$ 称为 **$\phi$-校准子流形**，若在每点切空间上等号成立：$\phi|_{T_x N} = \mathrm{d}\operatorname{Vol}_{T_x N}$。

> [!IMPORTANT] 定理 18.22（Harvey–Lawson 体积极小化定理）
> 设 $\phi\in\Omega^k(M)$ 是 Riemann 流形 $(M,g)$ 上的校准形式，$N\subset M$ 是紧致 $\phi$-校准子流形。则 $N$ 在其同调类 $[N]\in H_k(M;{\mathbb{Z}})$ 中达到全局最小体积（特别地，$N$ 必为极小子流形）。

**证明.** 设 $N'\subset M$ 是任意与 $N$ 同调的紧定向 $k$ 维子流形，故存在 $(k+1)$-链 $B$ 使 $\partial B = N - N'$。由校准条件、$\mathrm{d}\phi=0$ 与 Stokes 定理直接得到

$$
\operatorname{Vol}(N) = \int_N \phi
  = \int_{N'} \phi + \int_B \mathrm{d}\phi
  = \int_{N'} \phi \le \int_{N'} \mathrm{d}\operatorname{Vol}_{N'} = \operatorname{Vol}(N'). 
$$ $\blacksquare$

校准几何立即覆盖了复几何与特殊完整群中的三类核心对象：

- **Kähler 校准**：在任意 Kähler 流形上，由 Wirtinger 不等式知 $\phi_k \coloneqq \frac{1}{k!}\omega^k$ 是 $2k$-校准形式，其校准子流形恰为复 $k$ 维全纯子流形——故紧 Kähler 流形中的每个紧复子流形在自身同调类中均全局体积极小；
- **特殊拉格朗日子流形**（special Lagrangian submanifold）：在配以平行全纯体积形式 $\Omega\in\Omega^{n,0}(M)$（正规化使 $\frac{\omega^n}{n!} = (-1)^{n(n-1)/2}(\frac{i}{2})^n\Omega\wedge\bar\Omega$）的 Calabi–Yau $n$-折上，对任意相位 $\theta\in{\mathbb{R}}$，$\operatorname{Re}(e^{i\theta}\Omega)$ 是 $n$-校准形式；其校准子流形 $L^n\subset M$ 恰好等价于同时满足拉格朗日条件 $\omega|_L=0$ 与相位条件 $\operatorname{Im}(e^{i\theta}\Omega)|_L=0$，并取使 $\operatorname{Re}(e^{i\theta}\Omega)|_L$ 为正的定向。在 Strominger–Yau–Zaslow（SYZ）几何纲领中，一对镜像 Calabi–Yau 流形正表现为互相对偶的特殊拉格朗日环面纤维化；
- **超 Kähler 几何**（hyperkähler geometry）：实 $4m$ 维 Riemann 流形若装备三个与度规相容的平行复结构 $I,J,K$ 满足四元数关系 $I^2=J^2=K^2=IJK=-\mathrm{id}$（等价于完整群归约至紧辛群 $\operatorname{Hol}(M)\subseteq\mathrm{Sp}(m)$），则对应三条 Kähler 形式 $(\omega_I,\omega_J,\omega_K)$ 与关于 $I$ 的全纯辛形式 $\Omega_I = \omega_J + i\omega_K$，且流形自动 Ricci 平坦（当 $m=1$ 时 $\mathrm{Sp}(1)=\mathrm{SU}(2)$，故 $K3$ 曲面是紧超 Kähler 四维流形；高维紧致例子包括 $K3$ 上点群的 Hilbert 概形，非紧致典范例子则包括余切丛 $T^*{\mathbb{CP}}^m$ 与${\mathbb{R}}^4$ 上带标架的瞬子模空间）。

最后，固定光滑紧流形 $X$ 后，其上全体复结构构成怎样的模空间？这一问题由 **Kodaira–Spencer 形变理论**（Kodaira–Spencer deformation theory）系统刻画。设 $\pi\colon\mathcal{X}\to B$ 是以 $(B,0)$ 为底空间的紧致复流形光滑全纯族，中心纤维 $X = \pi^{-1}(0)$。局部上可将邻近纤维 $X_t$ 视为固定光滑流形 $X$ 上由向量值 $(0,1)$-形式（**Beltrami 微分**）$\phi(t)\in\Omega^{0,1}(X, T^{1,0}X)$（$\phi(0)=0$）扭转后的反全纯切丛 $T^{0,1}_{X_t} = \{v + \phi(t)v \mid v\in T^{0,1}X\}$。由 Newlander–Nirenberg 定理 18.3，该殆复结构可积当且仅当 $\phi(t)$ 满足 **Maurer–Cartan 可积方程**：

$$
\bar{\partial}\phi(t) + \frac{1}{2}\bigl[\phi(t), \phi(t)\bigr] = 0. \tag{18.13}
$$

将幂级数 $\phi(t) = \phi_1 t + \phi_2 t^2 + \cdots$ 代入式 (18.13) 逐阶比较系数：一阶项要求 $\bar{\partial}\phi_1 = 0$，从而定义**Kodaira–Spencer 映射** $\rho\colon T_0 B \to H^{0,1}_{\bar{\partial}}(X, T^{1,0}X)\cong H^1(X, T_X)$，度量一阶无穷小复结构形变；二阶项要求 $\bar{\partial}\phi_2 = -\frac{1}{2}[\phi_1, \phi_1]$，故二阶延拓存在的充要条件是障碍类 $[[\phi_1,\phi_1]] \in H^2(X, T_X)$ 为零。

> [!IMPORTANT] 定理 18.23（Kodaira–Nirenberg–Spencer 与 Bogomolov–Tian–Todorov 无障碍定理）
> 设 $X$ 为紧致复流形，$T_X$ 为其全纯切丛。
>
> 1. **Kodaira–Nirenberg–Spencer 定理**：若障碍空间 $H^2(X, T_X) = 0$，则 $X$ 的复结构形变无障碍，存在以 $0\in H^1(X,T_X)$ 某开邻域为底空间的光滑完备形变族（例如亏格 $g\ge 2$ 的紧 Riemann 曲面 $\Sigma_g$ 自动有 $H^2=0$，其复形变维数 $h^1(\Sigma_g,T_{\Sigma_g}) = 3g-3$ 与第 13 章实 Teichmüller 维数 $6g-6$ 精确一致）。
> 2. **Bogomolov–Tian–Todorov 定理**：若 $X$ 是紧致 Calabi–Yau 流形（$K_X\cong{\mathcal{O}}_X$），即使 $H^2(X,T_X)\neq 0$，其 Maurer–Cartan 方程的高阶障碍仍借 $\partial\bar{\partial}$-引理全部消去，从而复结构形变恒无障碍，半普适形变的基空间光滑且复维数等于 $h^1(X, T_X) = h^{n-1,1}(X)$（例如 $K3$ 曲面为 $h^{1,1}=20$，五次 Calabi–Yau 三折为 $h^{2,1}=101$）。

> [!NOTE] Kähler 几何的跨领域枢纽：从表示论到弦论紧致化
> Kähler 几何构成现代数学五大分支的天然枢纽：
> (1) **Riemann 与完整群几何**：$\nabla J=0$ 将完整群从 $\mathrm{SO}(2n)$ 压入 $\mathrm{U}(n)$，而 Calabi–Yau 的 Ricci 平坦条件进一步将限制完整群压入 $\mathrm{SU}(n)$（与第 15–16 章规范场结构群归约呼应）；
> (2) **辛几何**：闭非退化 $(1,1)$-形式 $\omega$ 同时给出第 8 章意义下的辛结构，而 ${\mathfrak{sl}}_2$ 硬 Lefschetz 性质在一般非 Kähler 辛流形上可能失效；
> (3) **偏微分方程**：Kodaira 消没基于线性椭圆 Bochner 恒等式，而 Calabi–Yau 度规的存在性归结为完全非线性复 Monge–Ampère 方程（无闭式初等表达式，却能由 Yau 理论严格保证存在唯一）；
> (4) **代数几何与镜像对称**：Kodaira 嵌入定理刻画了何时紧 Kähler 流形为射影代数簇；而五次三折的 Hodge 数 $(h^{1,1},h^{2,1})=(1,101)$ 与其镜像族的 $(101,1)$ 互换（$\chi\mapsto -\chi$），成为超弦理论紧致化与镜像对称猜想的原点。

## 18.4 数值实验：${\mathbb{CP}}^1, {\mathbb{CP}}^2$ 上 Fubini–Study 度规与曲率数值验证

——

#### Fubini–Study 势、Kähler 闭性、Ricci 常数与第一 Chern 类数值验证

在 ${\mathbb{CP}}^1\cong S^2$ 的仿射图卡 $z=x+iy$ 上，从 Fubini–Study 势 $\Phi(z)=\ln(1+|z|^2)$ 出发，利用四阶中心差分计算 $\Omega_{\mathrm{FS}}=i\partial\bar{\partial}\Phi = \frac{1}{2}(\Phi_{xx}+\Phi_{yy})\,\mathrm{d} x\wedge\mathrm{d} y$ 与整正规化 Kähler 形式 $\omega_{\mathrm{FS}}=\frac{1}{2\pi}\Omega_{\mathrm{FS}}$，同时由 $\rho = -i\partial\bar{\partial}\ln g_{z\bar z} = -\frac{1}{2}\Delta_{\mathrm{Euc}}(\ln g_{z\bar z})\,\mathrm{d} x\wedge\mathrm{d} y$ 逐点验证 Kähler–Einstein 常数 $\operatorname{Ric}(g_{\mathrm{FS}})=2 g_{\mathrm{FS}}$，并通过自适应数值积分（`scipy.integrate.quad`）检验 $\int_{{\mathbb{CP}}^1}\omega_{\mathrm{FS}}=1$（即 $c_1({\mathcal{O}}(1))=1$）与 $\int_{{\mathbb{CP}}^1}\frac{\rho}{2\pi}=2$（即 $c_1(T{\mathbb{CP}}^1)=2$）。随后在 ${\mathbb{CP}}^2$ 的实四维仿射图卡 $u=(x_1,y_1,x_2,y_2)$ 上，构造 $\omega_{\mathrm{FS}}$ 的 $4\times 4$ 反对称系数阵 $W(u)$，用四阶中心差分检验外微分 $\mathrm{d}\omega_{\mathrm{FS}}=0$ 至 $10^{-12}$ 精度，并通过 Pfaffian $\omega_{\mathrm{FS}}^2 = 2\operatorname{Pf}(W)\,\mathrm{d}^4 u$ 数值积分验证 $\int_{{\mathbb{CP}}^2}\omega_{\mathrm{FS}}^2 = 1$。

——

```python
import numpy as np
from scipy.integrate import quad

def lap4(fn, x, y, h=1e-3):
    fxx = (-fn(x+2*h,y) + 16*fn(x+h,y) - 30*fn(x,y)
           + 16*fn(x-h,y) - fn(x-2*h,y)) / (12*h*h)
    fyy = (-fn(x,y+2*h) + 16*fn(x,y+h) - 30*fn(x,y)
           + 16*fn(x,y-h) - fn(x,y-2*h)) / (12*h*h)
    return fxx + fyy

# 检验 CP1 上 Fubini-Study 度规与 Ricci 常数
phi1 = lambda x, y: np.log(1.0 + x*x + y*y)
g1 = lambda x, y: 1.0 / (1.0 + x*x + y*y)**2
for pt in [(0.0, 0.0), (0.6, -0.8), (1.5, 2.0)]:
    om_num = 0.5 * lap4(phi1, pt[0], pt[1])
    om_ex = 2.0 * g1(pt[0], pt[1])
    rho_num = -0.5 * lap4(lambda u, v: np.log(g1(u, v)),
                          pt[0], pt[1])
    print(f'pt={pt}: |om_err|={abs(om_num-om_ex):.2e}, '
          f'Ric/g={rho_num/om_ex:.12f}')

# 积分验证 CP1 上 c1(O(1))=1 与 c1(TCP1)=2
i_om, _ = quad(lambda r: 2*np.pi*r/(np.pi*(1+r*r)**2),
               0.0, np.inf)
i_c1, _ = quad(lambda r: 2*np.pi*r*(2.0/(np.pi*(1+r*r)**2)),
               0.0, np.inf)
print(f'int_CP1 omega_FS={i_om:.12f}, c1(TCP1)={i_c1:.12f}')

# 构造 CP2 上实四维仿射图卡的 Kahler 2-形式矩阵
def W_cp2(u):
    z = np.array([u[0] + 1j*u[1], u[2] + 1j*u[3]])
    s = 1.0 + np.vdot(z, z).real
    H = (s*np.eye(2) - np.outer(z.conj(), z)) / (s*s)
    W = np.zeros((4, 4))
    E = [np.array([1,0]), np.array([1j,0]),
         np.array([0,1]), np.array([0,1j])]
    for p in range(4):
        for q in range(p+1, 4):
            val = (1j/(2*np.pi))*(E[p]@H@E[q].conj()
                                  - E[q]@H@E[p].conj())
            W[p, q], W[q, p] = val.real, -val.real
    return W

# 四阶中心差分检验 CP2 上 d(omega) 为零及体积积分
u0, h = np.array([0.4, -0.7, 0.9, 0.3]), 1e-3
dW = np.zeros((4, 4, 4))
for k in range(4):
    ek = np.zeros(4); ek[k] = h
    dW[k] = (-W_cp2(u0+2*ek) + 8*W_cp2(u0+ek)
             - 8*W_cp2(u0-ek) + W_cp2(u0-2*ek)) / (12*h)
max_d = max(abs(dW[a,b,c] + dW[b,c,a] + dW[c,a,b])
            for a in range(4) for b in range(a+1,4)
            for c in range(b+1,4))
def om2_dens(r):
    W = W_cp2(np.array([r, 0.0, 0.0, 0.0]))
    return 2.0*(W[0,1]*W[2,3]-W[0,2]*W[1,3]+W[0,3]*W[1,2])
i_cp2, _ = quad(lambda r: 2*np.pi**2 * r**3 * om2_dens(r),
                0.0, np.inf)
print(f'CP2 max|d omega_FS|={max_d:.3e}')
print(f'int_CP2 omega_FS^2={i_cp2:.12f}')
```

实测运行结果如下：

- **${\mathbb{CP}}^1$ 的度规、Ricci 常数与第一 Chern 数**：在测试点 $(0,0)$、$(0.6,-0.8)$、$(1.5,2.0)$ 上，有限差分计算的 $\Omega_{\mathrm{FS}}$ 误差在 $4.21\times 10^{-11}$ 至 $2.25\times 10^{-10}$ 之间，比值 $\rho/\Omega_{\mathrm{FS}}$ 分别测得 $1.999999999867$、$2.000000000187$、$2.000000011841$，精确验证 $\operatorname{Ric}(g_{\mathrm{FS}})=2 g_{\mathrm{FS}}$；全局积分测得 $\int_{{\mathbb{CP}}^1}\omega_{\mathrm{FS}} = 1.000000000000$ 与 $\int_{{\mathbb{CP}}^1}\frac{\rho}{2\pi} = 2.000000000000$，与 $c_1({\mathcal{O}}(1))=1$、$c_1(T{\mathbb{CP}}^1)=2$ 完全一致。
- **${\mathbb{CP}}^2$ 的 Kähler 闭性与体积积分**：在一般内点 $u_0=(0.4,-0.7,0.9,0.3)$ 处，外微分 $4$ 个独立分量的最大绝对值 $\max|\mathrm{d}\omega_{\mathrm{FS}}| = 1.057\times 10^{-13} < 10^{-12}$；借助 $S^3$ 体积 $2\pi^2$ 与 Pfaffian 径向积分测得 $\int_{{\mathbb{CP}}^2}\omega_{\mathrm{FS}}^2 = 1.000000000000$。

## 本章习题

1. **18.1** **[基础]**  (1) 对任意 $A+iB\in\mathrm{GL}_n({\mathbb{C}})$，利用分块矩阵相似变换计算实 $2n\times 2n$ 矩阵 $\begin{pmatrix}A&-B\\B&A\end{pmatrix}$ 的行列式，从而证明每个殆复流形都典范可定向。
  (2) 证明复 $1$ 维复流形（Riemann 曲面）上的任意 Hermite 度规均自动为 Kähler 度规。
2. **18.2** **[基础]**  写出以下三个紧致 Kähler 流形的完整 Hodge 菱形 $\{h^{p,q}\}$：(a) 复射影空间 ${\mathbb{CP}}^n$；(b) 复 $n$ 维环面 ${\mathbb{C}}^n/\Lambda$；(c) 乘积曲面 ${\mathbb{CP}}^1\times{\mathbb{CP}}^1$。对每个例子逐项检验 Hodge 对称性 $h^{p,q}=h^{q,p}$、Serre 对偶 $h^{p,q}=h^{n-p,n-q}$ 以及 Betti 数分解 $b_k = \sum_{p+q=k} h^{p,q}$。
3. **18.3** **[进阶]**  （紧 Kähler 流形上的 Killing 场必全纯）设 $X\in{\mathfrak{X}}(M)$ 是紧致 Kähler 流形 $(M,J,g)$ 上的 Killing 向量场（即 $\mathcal{L}_X g=0$）。利用 Cartan 魔术公式、Hodge 理论与 $\omega$ 平行性，证明 $\mathcal{L}_X\omega$ 既恰当又调和，从而 $\mathcal{L}_X\omega=0$ 且 $\mathcal{L}_X J=0$（即 $X$ 的流由全纯等距组成）。
4. **18.4** **[进阶]**  （实全局 $i\partial\bar{\partial}$-引理与全局势的不存在性）设 $(M^{2n},\omega)$ 为正维连通紧致 Kähler 流形。
  (1) 利用定理 18.10(3) 证明：若 $\phi\in\Omega^{1,1}(M)$ 为实 $\mathrm{d}$-恰当 $(1,1)$-形式，则存在在差常数意义下唯一的实光滑函数 $u\in C^\infty(M,{\mathbb{R}})$ 使 $\phi = i\partial\bar{\partial} u$。
  (2) 由此证明紧致 Kähler 流形上（$n\ge 1$）不存在全局 Kähler 势 $\Phi\in C^\infty(M,{\mathbb{R}})$ 使 $\omega=i\partial\bar{\partial}\Phi$。
5. **18.5** **[挑战]**  （$K3$ 曲面与五次三折的示性类及射影性）
  (1) 利用全 Chern 类 $c(T{\mathbb{CP}}^N)=(1+H)^{N+1}$ 与超曲面法丛 $c(N_{X/{\mathbb{CP}}^N})=1+dH$，对 $X_4\subset{\mathbb{CP}}^3$（$K3$ 曲面，$d=4$）与 $X_5\subset{\mathbb{CP}}^4$（五次 Calabi–Yau 三折，$d=5$），分别计算全部 Chern 类 $c_k(TX)$ 及拓扑 Euler 示性数 $\chi(X)=\int_X c_{\dim_{\mathbb{C}} X}(TX)$（提示：$\int_{X_d} H^{N-1}=d$）。
  (2) 证明任何复维数 $n\ge 3$ 的严格 Calabi–Yau 流形（完整群等于 $\mathrm{SU}(n)$）均满足 $h^{2,0}(M)=0$，从而由 Kodaira 嵌入定理必为射影代数流形（提示：考察 $\mathrm{SU}(n)$ 在 $\Lambda^{2,0}{\mathbb{C}}^n$ 上有无非零不动点，并在 $H^2(M;{\mathbb{R}})=H^{1,1}(M,{\mathbb{R}})$ 中用有理类逼近 $[\omega]$）。
6. **18.6** **[编程]**  （二维复 Monge–Ampère 方程的谱 Newton 求解）考虑复二维环面 ${\mathbb{C}}^2/({\mathbb{Z}}+i{\mathbb{Z}})^2$ 上仅依赖于实坐标 $(x_1,x_2)\in({\mathbb{R}}/{\mathbb{Z}})^2$ 的 $T^2$-不变 Kähler 势函数（相对于标准平坦度规的势差） $\varphi(x_1,x_2)$。此时复 Monge–Ampère 方程 (18.12) 约化为二维周期区域上的完全非线性方程
  
$$
\det\!\Bigl(I_2 + \frac{1}{2}\operatorname{Hess}_x(\varphi)\Bigr) = e^{F(x_1,x_2)},
    \qquad \int_{T^2}\varphi\,\mathrm{d} x_1\mathrm{d} x_2 = 0,
$$

  其中 $F$ 满足归一化条件 $\int_{T^2}e^F\,\mathrm{d} x_1\mathrm{d} x_2=1$。取光滑周期源函数 $F_{\mathrm{raw}} = 0.25\cos(2\pi x_1)+0.20\sin(2\pi x_2)+0.10\cos(2\pi(x_1+x_2))$ 并归一化，在 $16\times 16$ 均匀周期网格上编写纯 `numpy`/`scipy` 代码，利用二维 FFT 谱导数与 Newton 法（`scipy.optimize.root`）求得离散数值解 $\varphi$，在全部采样节点上检验方程最大点态残差 $<10^{-12}$、离散零均值条件以及离散度规矩阵 $I_2+\frac{1}{2}\operatorname{Hess}_x(\varphi)$ 的正定性。
