# 第 16 章 规范场论几何：Yang–Mills 量子化、BRST 上同调与手征反常

> [!TIP] 无限维规范冗余的代数消解、拓扑孤子与量子对称性障碍
> 经典 Yang–Mills 理论以底流形 $M$ 上紧李群 $G$ 主丛 $P\to M$ 为几何舞台（卷五第 15–16 章）：规范势是主丛联络 $A\in{\mathcal{A}}$，场强是曲率 $F_A = \mathrm{d} A - i A\wedge A$。进入量子理论后，路径积分须在模去无限维规范变换群 $\mathcal{G}$ 的轨道空间 ${\mathcal{A}}/\mathcal{G}$ 上定义，由此展开四重结构：(1) 正则形式中的 Gauss 定律约束与轨道空间主丛的 Gribov–Singer 全局截面阻碍，催生 Faddeev–Popov 鬼场与 BRST/BV 上同调量子化；(2) 由同伦群 $\pi_3(G)\cong{\mathbb{Z}}$、$\pi_2(G/H)\cong{\mathbb{Z}}$ 与 $\pi_1(\mathrm{U}(1))\cong{\mathbb{Z}}$ 分类的瞬子、磁单极子与涡旋饱和 Bogomolny 界，瞬子隧穿形成 $\theta$-真空；(3) 费米子测度非不变性通过 Fujikawa 热核超迹直通 Atiyah–Singer 指标定理（卷五第 19 章），并由 Stora–Zumino 下降方程锁定标准模型反常抵消与 't Hooft 反常匹配；(4) 离散主丛平行移动构造格点 Wilson 作用量，在无需固定规范的前提下严格确立 Elitzur 定理、强耦合面积律、Osterwalder–Seiler 反射正性，并引出四维 Yang–Mills 质量间隙问题。

## 16.1 经典 Yang–Mills 约束与 Faddeev–Popov 固定规范

设 $G$ 为紧单李群（如 $\mathrm{SU}(N)$），${\mathfrak{g}} \coloneqq \operatorname{Lie}(G)$。本章统一取厄米生成元 $T^a = (T^a)^\dagger$，满足 $[T^a, T^b] = i f^{abc} T^c$ 与 $\operatorname{tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$（实结构常数 $f^{abc}$ 完全反对称，迹取基本表示）。在四维时空（Minkowski 度规 $\eta = \operatorname{diag}(+1,-1,-1,-1)$，欧氏度规 $\delta_{\mu\nu}$）的局部平凡化下，联络 $A_\mu = A_\mu^a T^a$ 诱导协变微分 $D_\mu\psi \coloneqq (\partial_\mu - i A_\mu)\psi$、$D_\mu X \coloneqq \partial_\mu X - i[A_\mu, X]$（分量 $(D_\mu X)^a = \partial_\mu X^a + f^{abc} A_\mu^b X^c$）与曲率 $[D_\mu, D_\nu] = -i F_{\mu\nu}$：

$$
F_{\mu\nu} \coloneqq \partial_\mu A_\nu - \partial_\nu A_\mu - i[A_\mu, A_\nu],
  \quad
  F_{\mu\nu}^a = \partial_\mu A_\nu^a - \partial_\nu A_\mu^a + f^{abc} A_\mu^b A_\nu^c. \tag{16.1}
$$

在规范变换 $U: M\to G$ 下，$A_\mu^U = U A_\mu U^{-1} + i U\partial_\mu U^{-1}$、$F_{\mu\nu}^U = U F_{\mu\nu} U^{-1}$；无穷小变换 $U = \mathbf{1} + i\alpha$ 给出 $\delta_\alpha A_\mu = D_\mu\alpha$、$\delta_\alpha F_{\mu\nu} = i[\alpha, F_{\mu\nu}]$。

Minkowski 纯 Yang–Mills 作用量写作

$$
S_{\mathrm{YM}}[A] \coloneqq -\frac{1}{2g^2}\int_{{\mathbb{R}}^{1,3}} \operatorname{tr}(F_{\mu\nu} F^{\mu\nu})\,\mathrm{d}^4 x
  = \frac{1}{g^2}\int_{{\mathbb{R}}^{1,3}} \operatorname{tr}(E_i^2 - B_i^2)\,\mathrm{d}^4 x, \tag{16.2}
$$

其中色电场 $E_i \coloneqq F_{0i}$、色磁场 $B_i \coloneqq -\frac{1}{2}\varepsilon_{ijk} F_{jk}$。作 Legendre 变换得初级第一类约束 $\Pi^{0,a} \coloneqq \frac{\partial{\mathcal{L}}_{\mathrm{YM}}}{\partial(\partial_0 A_0^a)} = 0$ 与正则动量 $\Pi^{i,a} = \frac{1}{g^2} E_i^a$，正则哈密顿量为 $H = \int_{{\mathbb{R}}^3}\bigl[\frac{g^2}{2}(\Pi^{i,a})^2 + \frac{1}{2g^2}(B_i^a)^2 - A_0^a(D_i\Pi^i)^a\bigr]\mathrm{d}^3 x$。时间保持条件 $\dot{\Pi}^{0,a} = \{\Pi^{0,a}, H\}_{\mathrm{PB}} = 0$ 导出次级第一类约束——非阿贝尔**Gauss 定律**（Gauss law）：

$$
G^a(x) \coloneqq (D_i \Pi^i)^a(x) = \frac{1}{g^2}(D_i E_i)^a(x) = 0. \tag{16.3}
$$

由 $\{G^a(x), G^b(y)\}_{\mathrm{PB}} = f^{abc} G^c(x)\delta^{(3)}(x-y)$，$G[\alpha] \coloneqq \int_{{\mathbb{R}}^3}\alpha^a G^a\,\mathrm{d}^3 x$ 生成空间规范变换；正则量子化中物理态满足 $\widehat{G}^a(x)\ket{\Psi_{\mathrm{phys}}} = 0$，即波泛函 $\Psi[A]$ 在零伦（小）规范变换下不变。路径积分中沿规范群 $\mathcal{G} = \mathrm{Map}(M,G)$ 轨道的冗余积分引发全局拓扑阻碍。

> [!IMPORTANT] 定理 16.1（轨道空间拓扑与 Gribov–Singer 阻碍）
> 设 $G$ 为紧单非阿贝尔李群，考虑四维球面 $S^4$ 上平凡主 $G$-丛的联络空间 ${\mathcal{A}}$ 及带基点规范群 $\mathcal{G}_* \coloneqq \{U\in\mathcal{G} : U(x_0) = \mathbf{1}\}$。则：(1) $\mathcal{G}_*$ 自由作用在 ${\mathcal{A}}$ 上，投影 $\pi:{\mathcal{A}}\to{\mathcal{A}}/\mathcal{G}_*$ 为无限维主 $\mathcal{G}_*$-丛；(2) $\pi_k({\mathcal{A}}/\mathcal{G}_*) \cong \pi_{k-1}(\mathcal{G}_*) \cong \pi_{k+3}(G)$（$k\ge 1$），主丛 $\pi$ 不存在任何全局连续截面 $\sigma:{\mathcal{A}}/\mathcal{G}_*\to{\mathcal{A}}$；(3) 在 Landau 规范 $\partial^\mu A_\mu = 0$ 下，Faddeev–Popov 算子 $M_{\mathrm{FP}}(A) \coloneqq -\partial^\mu D_\mu$ 在**Gribov 视界**（Gribov horizon）上出现额外零特征值，故线性化的规范固定失效。这与同一规范轨道可能有多个满足规范条件的代表有关，称这些代表为**Gribov 副本**（Gribov copies）。

**证明.** (1) 若 $U\in\mathcal{G}_*$ 固定联络 $A$，则 $D_\mu U = 0$ 沿任意以 $x_0$ 为起点的光滑曲线为线性一阶常微分方程，由初值 $U(x_0)=\mathbf{1}$ 唯一解得 $U\equiv\mathbf{1}$，故作用自由；在适当的 Sobolev 完备化下，由带基点规范群的局部切片定理得局部平凡主丛结构。

(2) 仿射空间 ${\mathcal{A}}$ 可缩（$\pi_k({\mathcal{A}})=0$），由纤维化 $\mathcal{G}_*\hookrightarrow{\mathcal{A}}\to{\mathcal{A}}/\mathcal{G}_*$ 的同伦长正合列及 $\mathcal{G}_* = \mathrm{Map}_*(S^4,G) = \Omega^4 G$，得 $\pi_k({\mathcal{A}}/\mathcal{G}_*) \cong \pi_{k-1}(\Omega^4 G) \cong \pi_{k+3}(G)$。若存在全局连续截面，则主丛平凡，${\mathcal{A}}\simeq({\mathcal{A}}/\mathcal{G}_*)\times\mathcal{G}_*$ 迫使 $\pi_m(\mathcal{G}_*)=\pi_{m+4}(G)=0$ 对一切 $m\ge 0$ 成立。然对任意紧单非阿贝尔群 $G$ 必有非平凡高阶同伦群（如 $\mathrm{SU}(2)\cong S^3$ 有 $\pi_4(S^3)={\mathbb{Z}}_2\neq 0$，一般单群由 Bott 周期性与有理同伦论亦然），矛盾。

(3) 在球面上用背景度规取散度，并去除剩余整体规范变换对应的常数模。此时 $M_{\mathrm{FP}}(0)=-\Box_E>0$，而扰动项 $+i\partial^\mu[A_\mu,\cdot]$ 可以使最低特征值过零。在视界上若 $M_{\mathrm{FP}}(A_0)\alpha=0$ 且 $D_{A_0}\alpha\ne0$，则轨道切向量 $D_{A_0}\alpha$ 也满足线性规范条件。实际规范变换为 $A_0^{\exp(i t\alpha)}=A_0+t D_{A_0}\alpha+O(t^2)$，故零模只能直接给出一阶相切，判定有限变换下的副本还需考察非线性项。 $\blacksquare$

在零场附近的第一 Gribov 区域（$M_{\mathrm{FP}}(A)>0$）内局部切片良定义，支撑任意阶微扰量子化。

> [!NOTE] 定义 16.2（Faddeev–Popov 量子化与鬼场有效作用量）
> 取局部规范固定泛函 $F^a[A] = \partial^\mu A_\mu^a$，定义**Faddeev–Popov 行列式**（Faddeev–Popov determinant）$\Delta_{\mathrm{FP}}[A]$ 使 $\Delta_{\mathrm{FP}}[A]\int\mathcal{D}U\,\delta(F[A^U]-\omega)=1$，线性化得 $\Delta_{\mathrm{FP}}[A] = \det(-\partial^\mu D_\mu)$。将该恒等式插入路径积分、分离轨道体积 $\int\mathcal{D}U$，并以高斯权 $\exp\!\bigl(-\frac{i}{2\xi g^2}\int(\omega^a)^2\,\mathrm{d}^4 x\bigr)$（$\xi>0$）对 $\omega^a$ 平均，引入伴随表示 Grassmann 奇标量**Faddeev–Popov 鬼场**（Faddeev–Popov ghosts）$c = c^a T^a$、反鬼场 $\bar c = \bar c^a T^a$ 及偶辅助**Nakanishi–Lautrup 场** $B = B^a T^a$，由 Berezin 积分即得 $R_\xi$ 规范有效作用量：
>
> $$
> S_{\mathrm{eff}}[A,c,\bar c,B] \coloneqq S_{\mathrm{YM}}[A] + \frac{1}{g^2}\int_{{\mathbb{R}}^{1,3}}
>   \left[B^a\partial^\mu A_\mu^a + \frac{\xi}{2}(B^a)^2 - \bar c^a \partial^\mu (D_\mu c)^a\right]\mathrm{d}^4 x. \tag{16.4}
> $$
>
> 消去辅助场 $B^a = -\frac{1}{\xi}\partial^\mu A_\mu^a$ 后，前两项合并为协变规范固定项 $-\frac{1}{2\xi g^2}\int(\partial^\mu A_\mu^a)^2\,\mathrm{d}^4 x$。

> [!IMPORTANT] 命题 16.3（Slavnov–Taylor 恒等式与真空极化横截性）
> 将线性外源 $J^{\mu,a},\bar\eta^a,\eta^a,j_B^a$ 与复合 BRST 变分外源 $K^{\mu,a},L^a$ 耦合至 (16.4)，定义 $Z[J,\eta,\bar\eta,j_B;K,L] \coloneqq \int\mathcal{D}\Phi\exp\bigl[i(S_{\mathrm{eff}} + \langle J,A\rangle + \langle\bar\eta,c\rangle + \langle\bar c,\eta\rangle + \langle j_B,B\rangle + \langle K,sA\rangle + \langle L,sc\rangle)\bigr]$。对 $W \coloneqq -i\ln Z$ 作关于线性外源的 Legendre 变换得 1PI 有效作用量 $\Gamma[A,c,\bar c,B;K,L]$，则满足**Slavnov–Taylor（Zinn-Justin）恒等式**：
>
> $$
> \int_{{\mathbb{R}}^{1,3}}\left[
>     \frac{\delta\Gamma}{\delta A_\mu^a}\frac{\delta\Gamma}{\delta K^{\mu,a}}
>     + \frac{\delta\Gamma}{\delta c^a}\frac{\delta\Gamma}{\delta L^a}
>     + B^a\frac{\delta\Gamma}{\delta\bar c^a}
>   \right]\mathrm{d}^4 x = 0. \tag{16.5}
> $$
>
> 特别地，胶子真空极化张量在任意微扰阶严格满足横截性 $q^\mu\Pi_{\mu\nu}^{ab}(q) = 0$。

**证明.** 在路径积分中作无穷小 BRST 换元 $\Phi\mapsto\Phi+\varepsilon\,s\Phi$（$\varepsilon$ 为常奇参数）。下节定理 16.4 证明 $s S_{\mathrm{eff}}=0$、$s^2=0$，且由 $f^{aab}=0$ 测度 Berezin 雅可比恒为 $1$，故仅线性源贡献变分 $\int\bigl(J^{\mu,a}\frac{\delta Z}{\delta K^{\mu,a}} - \bar\eta^a\frac{\delta Z}{\delta L^a} + \eta^a\frac{\delta Z}{\delta j_B^a}\bigr)\mathrm{d}^4 x = 0$。代入 $W=-i\ln Z$ 与 Legendre 关系 $J^{\mu,a}=-\frac{\delta\Gamma}{\delta A_\mu^a}$、$\bar\eta^a=\frac{\delta\Gamma}{\delta c^a}$、$\eta^a=-\frac{\delta\Gamma}{\delta\bar c^a}$、$B^a=\frac{\delta W}{\delta j_B^a}$ 及 $\frac{\delta W}{\delta K}=\frac{\delta\Gamma}{\delta K}$、$\frac{\delta W}{\delta L}=\frac{\delta\Gamma}{\delta L}$ 即证 (16.5)。令 $\widetilde{\Gamma} \coloneqq \Gamma - \frac{1}{g^2}\int(B^a\partial^\mu A_\mu^a + \frac{\xi}{2}(B^a)^2)\,\mathrm{d}^4 x$，由鬼场运动方程 $\frac{\delta\widetilde{\Gamma}}{\delta\bar c^a} = -\frac{1}{g^2}\partial^\mu\frac{\delta\widetilde{\Gamma}}{\delta K^{\mu,a}}$ 代入 (16.5) 并对 $c^b(y),A_\nu^c(z)$ 求二阶泛函导数，在动量空间得 $\widetilde{\Gamma}_{AA}^{\mu\nu,ac}(q)\,\Gamma_{cK,\mu}^{cb}(q) = 0$；由 Lorentz 协变性 $\Gamma_{cK}^{\mu,ab}(q) = i q^\mu\delta^{ab} G(q^2)$（$G\neq 0$），立得 $q^\mu\Pi_{\mu\nu}^{ab}(q)=0$。 $\blacksquare$

## 16.2 BRST 算子、Chevalley–Eilenberg 上同调与 BV 形式

Faddeev–Popov 作用量虽打破局域规范对称，却保有精确全局费米型**BRST 对称性**（BRST symmetry），将商空间 ${\mathcal{A}}/\mathcal{G}$ 上的量子化化归为上同调代数。

> [!IMPORTANT] 定理 16.4（BRST 幂零性、Chevalley–Eilenberg 诠释与规范无关性）
> 赋予各场整**鬼数**（ghost number）：$\operatorname{gh}(A_\mu)=\operatorname{gh}(\psi)=\operatorname{gh}(B)=0$、$\operatorname{gh}(c)=+1$、$\operatorname{gh}(\bar c)=-1$，总奇偶性 $|X|\equiv\operatorname{gh}(X)+|X|_{\mathrm{ferm}}\pmod 2$。定义鬼数 $+1$ 的分次左导子 $s$（$s(XY)=(sX)Y+(-1)^{|X|}X(sY)$）：
>
> $$
> s A_\mu = D_\mu c,\quad s c = i c^2,\quad s\psi = i c\psi,\quad s\bar c = B,\quad s B = 0, \tag{16.6}
> $$
>
> 分量形式为 $s A_\mu^a = \partial_\mu c^a + f^{abc} A_\mu^b c^c$、$s c^a = -\frac{1}{2} f^{abc} c^b c^c$。则：
>
> 1. $s$ 在离壳场空间上严格幂零：$s^2 = 0$；
> 2. 在无限维规范李代数 ${\mathfrak{h}} = \operatorname{Lie}(\mathcal{G}) = \Omega^0(M,{\mathfrak{g}})$（括号 $[\xi,\eta] = -i[\xi,\eta]_{\mathrm{mat}}$）作用在 $\mathcal{R} = C^\infty({\mathcal{A}})$ 的**Chevalley–Eilenberg 上链复形**（卷四第 6、13 章）$C^p({\mathfrak{h}};\mathcal{R}) = \operatorname{Hom}(\Lambda^p{\mathfrak{h}},\mathcal{R})$ 上，将鬼场 $c\in\operatorname{Hom}({\mathfrak{h}},{\mathfrak{h}})$ 认同为恒等 $1$-上链 $c(\xi)=\xi$，则微分 $\mathrm{d}_{\mathrm{CE}}$ 与 $s$ 在 $(A,c)$ 上完全重合，且 $H^0_{\mathrm{CE}}({\mathfrak{h}};\mathcal{R}) = C^\infty({\mathcal{A}})^{{\mathfrak{h}}}$；
> 3. 取**规范固定费米子** $\Psi \coloneqq \frac{1}{g^2}\int\bar c^a(\partial^\mu A_\mu^a + \frac{\xi}{2}B^a)\,\mathrm{d}^4 x$，则 $S_{\mathrm{eff}} = S_{\mathrm{YM}} + s\Psi$ 满足 $s S_{\mathrm{eff}} = 0$，且在测度无 BRST 反常、分部积分无边界项时，任意 BRST 闭的偶观测量（$s\mathcal{O}=0$）的期望值 $\langle\mathcal{O}\rangle_\Psi$ 在 $\Psi\mapsto\Psi+\delta\Psi$ 下严格不变。

**证明.** (1) 显然 $s^2\bar c = s B = 0$、$s^2 B = 0$。对奇场 $c$，由分次左导子得 $s^2 c = i(sc)c - i c(sc) = -c^3 + c^3 = 0$；对物质场 $\psi$，$s^2\psi = i(sc)\psi - i c(s\psi) = -c^2\psi + c^2\psi = 0$。对偶场 $A_\mu$，展开矩阵计算：

$$
\begin{aligned}
s^2 A_\mu &= \partial_\mu(i c^2) - i(s A_\mu)c - i A_\mu(s c) + i(s c)A_\mu - i c(s A_\mu) \\
  &= i\bigl((\partial_\mu c)c + c\partial_\mu c\bigr) - i(\partial_\mu c - i[A_\mu,c])c \\
  &\quad + [A_\mu, c^2] - i c(\partial_\mu c - i[A_\mu,c]) = 0,
\end{aligned}
$$

各导数项与三次矩阵项逐项抵消。故 $s^2 = 0$ 在全体场泛函上成立。

(2) 回忆 Chevalley–Eilenberg 微分 $(\mathrm{d}_{\mathrm{CE}}\omega)(\xi_0,\dots,\xi_p) = \sum_i (-1)^i\xi_i\cdot\omega(\dots,\widehat{\xi_i},\dots) + \sum_{i<j}(-1)^{i+j}\omega([\xi_i,\xi_j],\dots)$。对 $0$-上链 $A_\mu$，$(\mathrm{d}_{\mathrm{CE}}A_\mu)(\xi) = \delta_\xi A_\mu = D_\mu\xi = (D_\mu c)(\xi)$；对 $1$-上链 $c$，$(\mathrm{d}_{\mathrm{CE}}c)(\xi,\eta) = -c([\xi,\eta]) = i[\xi,\eta]_{\mathrm{mat}} = (i c^2)(\xi,\eta)$。因同为分次左导子，故 $\mathrm{d}_{\mathrm{CE}} = s$ 且 $H^0 = \operatorname{ker}(\mathrm{d}_{\mathrm{CE}}|_{C^0}) = \mathcal{R}^{\mathfrak{h}}$。

(3) $s S_{\mathrm{YM}} = 0$ 源于规范不变性，而左导子作用于奇场 $\bar c^a$ 得 $s\Psi = \frac{1}{g^2}\int[B^a(\partial^\mu A_\mu^a+\frac{\xi}{2}B^a) - \bar c^a\partial^\mu(D_\mu c)^a]\,\mathrm{d}^4 x$，恰还原 (16.4) 且 $s S_{\mathrm{eff}} = s^2\Psi = 0$。对 $s\mathcal{O}=0$，形变 $\Psi\mapsto\Psi+\delta\Psi$ 给出 $\delta_\Psi\langle\mathcal{O}\rangle_\Psi = i\langle\mathcal{O}\,s(\delta\Psi)\rangle_\Psi = i\langle s(\mathcal{O}\,\delta\Psi)\rangle_\Psi = 0$。 $\blacksquare$

在正则量子化中，BRST 对称性诱导厄米、鬼数 $+1$ 的幂零 Noether 荷 $Q_B$（$Q_B^\dagger=Q_B$、$Q_B^2=0$），在配备不定度规的总态空间 ${\mathcal{H}}_{\mathrm{tot}}$ 上通过上同调筛出正定物理态空间。

> [!IMPORTANT] 命题 16.5（物理态空间 $H^0(Q_B)$ 与 Kugo–Ojima 四重态消去机制）
> 定义物理态空间为零阶 BRST 上同调：
>
> $$
> {\mathcal{H}}_{\mathrm{phys}} \coloneqq \frac{\operatorname{ker}(Q_B:{\mathcal{H}}^0\to{\mathcal{H}}^1)}{\operatorname{im}(Q_B:{\mathcal{H}}^{-1}\to{\mathcal{H}}^0)} = H^0(Q_B). \tag{16.7}
> $$
>
> 这里 ${\mathcal{H}}^j$ 为鬼数 $j$ 的子空间。在渐近自由场空间中，除横向胶子外，所有非物理模式配对为**Kugo–Ojima 四重态**（Kugo–Ojima quartet）$(a_L, b; c, \bar c)$，其激发数算符表为 $N_Q = \{Q_B, K\}$。由此，含 $n\ge 1$ 个四重态激发的投影算符 $P^{(n)}$ 为 BRST 恰当算符 $P^{(n)} = \{Q_B, \frac{1}{n}K P^{(n)}\}$，故对一切 $\ket{\alpha},\ket{\beta}\in\operatorname{ker} Q_B$ 恒有 $\bra{\alpha}P^{(n)}\ket{\beta} = 0$，保证 ${\mathcal{H}}_{\mathrm{phys}}$ 内积正定与 $S$-矩阵酉性。

**证明.** 对单动量渐近模，横向极化 $a_\perp^\dagger$ 满足 $[Q_B,a_\perp^\dagger]=0$，而四重态满足 $[Q_B,a_L^\dagger]=c^\dagger$、$\{Q_B,\bar c^\dagger\}=b^\dagger$、$\{Q_B,c^\dagger\}=[Q_B,b^\dagger]=0$ 及不定度规对易关系 $[a_L,b^\dagger]=[b,a_L^\dagger]=1$、$\{c,\bar c^\dagger\}=\{\bar c,c^\dagger\}=1$。取奇算符 $K \coloneqq \bar c^\dagger a_L + a_L^\dagger\bar c$（逐动量色指标求和），直接算得 $\{Q_B, K\} = b^\dagger a_L + a_L^\dagger b + c^\dagger\bar c + \bar c^\dagger c \eqqcolon N_Q$，其恰统计四重态总粒子数。由 $Q_B^2=0$ 立得 $[Q_B, N_Q] = Q_B K Q_B - Q_B K Q_B = 0$，故 $[Q_B, P^{(n)}] = 0$。当 $n\ge 1$ 时 $P^{(n)} = \frac{1}{n}N_Q P^{(n)} = \{Q_B, \frac{1}{n}K P^{(n)}\}$，由 $Q_B^\dagger=Q_B$ 立即推出 $\bra{\alpha}P^{(n)}\ket{\beta}=0$。 $\blacksquare$

针对开规范代数与可约规范理论，**Batalin–Vilkovisky（BV）形式**（Batalin–Vilkovisky formalism）在场–反场奇辛超流形上将运动方程的 Koszul–Tate 消解与轨道方向 Chevalley–Eilenberg 微分统一为单一同调算子。

> [!IMPORTANT] 定理 16.6（Batalin–Vilkovisky 反括号与量子主方程）
> 下列运算在有限维正则化下进行，取与 BV 恒等式相容的测度，假定分部积分无边界项。对每个场 $\Phi^I$ 引入相反奇偶性的**反场**（antifield）$\Phi_I^*$（$\operatorname{gh}(\Phi_I^*) = -\operatorname{gh}(\Phi^I) - 1$），定义奇度**BV 反括号**（BV antibracket）与二阶**BV 拉普拉斯算子**：
>
> $$
> (F, G) \coloneqq \int\left(\frac{\delta_R F}{\delta\Phi^I}\frac{\delta_L G}{\delta\Phi_I^*}
>     - \frac{\delta_R F}{\delta\Phi_I^*}\frac{\delta_L G}{\delta\Phi^I}\right)\mathrm{d}^4 x,
>   \quad
>   \Delta F \coloneqq \int (-1)^{|\Phi^I|}\frac{\delta_L}{\delta\Phi^I}\frac{\delta_L F}{\delta\Phi_I^*}\,\mathrm{d}^4 x. \tag{16.8}
> $$
>
> 则：(1) $(F,G)$ 满足分次反对称 $(F,G)=-(-1)^{(|F|+1)(|G|+1)}(G,F)$、分次 Leibniz 律与分次 Jacobi 恒等式，$\Delta^2 = 0$ 且 $\Delta(FG) = (\Delta F)G + (-1)^{|F|}F(\Delta G) + (-1)^{|F|}(F,G)$；(2) 若鬼数零作用量 $S_{\mathrm{BV}}[\Phi,\Phi^*]$（$S_{\mathrm{BV}}|_{\Phi^*=0}=S_0$）满足**经典主方程**（CME）$(S_{\mathrm{BV}}, S_{\mathrm{BV}}) = 0$，则 $s_{\mathrm{BV}} \coloneqq (S_{\mathrm{BV}}, \cdot)$ 满足 $s_{\mathrm{BV}}^2 = 0$；(3) 若量子作用量 $W_{\mathrm{BV}}$ 满足**量子主方程**（QME）
>
> $$
> \frac{1}{2}(W_{\mathrm{BV}}, W_{\mathrm{BV}}) - i\hbar\,\Delta W_{\mathrm{BV}} = 0
>   \iff \Delta\bigl(e^{i W_{\mathrm{BV}}/\hbar}\bigr) = 0, \tag{16.9}
> $$
>
> 则沿拉格朗日子流形 $\mathcal{L}_\Psi \coloneqq \{\Phi_I^* = \frac{\delta\Psi}{\delta\Phi^I}\}$ 的积分 $Z_{\mathcal{L}_\Psi} = \int_{\mathcal{L}_\Psi}\mathcal{D}\Phi\,e^{i W_{\mathrm{BV}}/\hbar}$ 在 $\Psi$ 的连续形变下严格不变。

**证明.** (1) 反括号的分次 Gerstenhaber 性质与 $\Delta^2 = 0$（每项含相反奇偶导数对）直接源于左右泛函微商交换符号；两次应用分次 Leibniz 律即得 $\Delta(FG)$ 偏差公式。(2) 由 $|S_{\mathrm{BV}}|=0$ 与分次 Jacobi 恒等式，$2(S_{\mathrm{BV}},(S_{\mathrm{BV}},H)) = ((S_{\mathrm{BV}},S_{\mathrm{BV}}),H) = 0$。按反场阶展开得 $s_{\mathrm{BV}} = \delta_{\mathrm{KT}} + \gamma_{\mathrm{CE}} + \cdots$，其中 $\delta_{\mathrm{KT}}\Phi_I^* = \frac{\delta S_0}{\delta\Phi^I}$。(3) 展开 $\Delta(e^{iW/\hbar}) = e^{iW/\hbar}(\frac{i}{\hbar}\Delta W - \frac{1}{2\hbar^2}(W,W))$ 见两式等价；当 $\Psi\mapsto\Psi+\delta\Psi$ 时，在 $\mathcal{L}_\Psi$ 上对 $\Phi^I$ 分部积分得 $\delta Z_{\mathcal{L}_\Psi} = -\int_{\mathcal{L}_\Psi}\mathcal{D}\Phi\,\delta\Psi\cdot(\Delta e^{iW_{\mathrm{BV}}/\hbar})|_{\mathcal{L}_\Psi} = 0$。 $\blacksquare$

BV 双复形将临界集 Koszul–Tate 消解与轨道 Chevalley–Eilenberg 微分织合如下，其中 $\pi$ 为壳上限制：

![矢量示意图](./figures/tikz-b8e2e63699.svg)

#### 例 16.7（Yang–Mills 理论的显式 BV 作用量与规范固定）

取 $\Phi = (A_\mu^a, c^a, \bar c^a, B^a)$ 与反场 $\Phi^* = (A^{*\mu,a}, c^{*a}, \bar c^{*a}, B^{*a})$，构建

$$
S_{\mathrm{BV}} = S_{\mathrm{YM}}[A] + \int_{{\mathbb{R}}^{1,3}}\left((D_\mu c)^a A^{*\mu,a} - \frac{1}{2} f^{abc} c^b c^c\,c^{*a} + B^a\bar c^{*a}\right)\mathrm{d}^4 x.
$$

计算 $(S_{\mathrm{BV}}, S_{\mathrm{BV}})$ 得三类项：$-2\int\frac{\delta S_{\mathrm{YM}}}{\delta A_\mu^a}(D_\mu c)^a\,\mathrm{d}^4 x = 0$（Noether 恒等式 $D_\mu D_\nu F^{\nu\mu}=0$），以及 $-2\int A^{*\mu,a} s^2 A_\mu^a\,\mathrm{d}^4 x = 0$、$-2\int c^{*a} s^2 c^a\,\mathrm{d}^4 x = 0$，故 CME 严格成立且 $\Delta S_{\mathrm{BV}} = 0$。取 $\Psi = \frac{1}{g^2}\int\bar c^a(\partial^\mu A_\mu^a + \frac{\xi}{2}B^a)\,\mathrm{d}^4 x$，限制到 $A^{*\mu,a}=-\frac{1}{g^2}\partial^\mu\bar c^a$、$\bar c^{*a}=\frac{1}{g^2}(\partial^\mu A_\mu^a + \frac{\xi}{2}B^a)$、$c^*=0$、$B^{*a}=\frac{\xi}{2g^2}\bar c^a$，分部积分即重构 (16.4)。

## 16.3 瞬子、$\theta$-真空与单极子/涡旋拓扑孤子

在四维欧氏空间 ${\mathbb{R}}^4$ 上，考虑有限作用量 $S_{\mathrm{YM}}[A] = \frac{1}{2g^2}\int_{{\mathbb{R}}^4}\operatorname{tr}(F_{\mu\nu}F_{\mu\nu})\,\mathrm{d}^4 x < \infty$ 的场，施加无穷远 $S^3_\infty$ 上渐近纯规范 $A_\mu \to i U\partial_\mu U^{-1}$。映射 $U: S^3_\infty\to G$ 由 $\pi_3(G)\cong{\mathbb{Z}}$ 分类，其卷绕数等于**Pontryagin 指标**（卷五第 16 章）：

$$
k \coloneqq \frac{1}{16\pi^2}\int_{{\mathbb{R}}^4}\operatorname{tr}(F_{\mu\nu}\widetilde{F}_{\mu\nu})\,\mathrm{d}^4 x
    = \frac{1}{8\pi^2}\int_{{\mathbb{R}}^4}\operatorname{tr}(F\wedge F) \in {\mathbb{Z}}, \tag{16.10}
$$

其中 $\widetilde{F}_{\mu\nu} \coloneqq (*F)_{\mu\nu} = \frac{1}{2}\varepsilon_{\mu\nu\rho\sigma}F_{\rho\sigma}$（$\varepsilon_{1234}=+1$）。利用**Chern–Simons $3$-形式** $\omega_{\mathrm{CS}}(A) \coloneqq \operatorname{tr}(A\wedge\mathrm{d} A - \frac{2i}{3}A^3)$ 满足 $\mathrm{d}\omega_{\mathrm{CS}} = \operatorname{tr}(F\wedge F)$，由 Stokes 定理化为边界卷绕数 $k = \frac{1}{24\pi^2}\int_{S^3_\infty}\operatorname{tr}\bigl((U\mathrm{d} U^{-1})^3\bigr)\in{\mathbb{Z}}$。

> [!IMPORTANT] 定理 16.8（Bogomolny 界、BPST 瞬子与 ADHM 构造）
> 1. **Bogomolny 界与自对偶方程**：在指标 $k\in{\mathbb{Z}}$ 扇区中恒成立
>
> $$
> S_{\mathrm{YM}}[A] \ge \frac{8\pi^2}{g^2}|k|, \tag{16.11}
> $$
>
>   等号当且仅当 $F_{\mu\nu} = \pm\widetilde{F}_{\mu\nu}$（回调卷五第 15 章）时成立，且一切（反）自对偶解自动满足 $D_\mu F_{\mu\nu} = 0$。
> 2. **$\mathrm{SU}(2)$ BPST 单瞬子**：记自对偶 't Hooft 符号 $\eta^a_{ij}=\varepsilon_{aij}$、$\eta^a_{i4}=-\eta^a_{4i}=\delta_{ai}$，则 $k=1$ **BPST 瞬子**（BPST instanton）的显式正则解为
>
> $$
> A_\mu(x) = \frac{2\eta^a_{\mu\nu}(x-x_0)_\nu}{(x-x_0)^2 + \rho^2}\,T^a,
>     \quad
>     F_{\mu\nu}(x) = -\frac{4\rho^2}{\bigl((x-x_0)^2 + \rho^2\bigr)^2}\,\eta^a_{\mu\nu}\,T^a, \tag{16.12}
> $$
>
>   位置 $x_0\in{\mathbb{R}}^4$、尺度 $\rho>0$ 与 $3$ 个 $\mathrm{SU}(2)/{\mathbb{Z}}_2$ 取向构成 $8$ 维带标架模空间（固定无穷远标架，一般 $\mathrm{SU}(N)$ $k$-瞬子模空间维数为 $4kN$）。
> 3. **ADHM 线性代数构造**：取 $\sigma_\mu \coloneqq (+i\vec\sigma, \mathbf{1}_2)$、$\bar\sigma_\mu \coloneqq (-i\vec\sigma,\mathbf{1}_2)$ 与 $x_{\mathrm{q}} \coloneqq x_\mu\sigma_\mu$。给定常数矩阵 $a,b\in{\mathbb{C}}^{(N+2k)\times 2k}$ ，取标准形 $b=\binom{0_{N\times 2k}}{\mathbf{1}_{2k}}$。设 $\Delta(x) \coloneqq a + b(x_{\mathrm{q}}\otimes\mathbf{1}_k)$ 满足**ADHM 方程** $\Delta^\dagger(x)\Delta(x) = \mathbf{1}_2\otimes f(x)^{-1}$（$f(x)^{-1}$ 为正定厄米 $k\times k$ 矩阵），并取零空间正交归一标架 $U(x)\in{\mathbb{C}}^{(N+2k)\times N}$（$\Delta^\dagger U=0$、$U^\dagger U=\mathbf{1}_N$），在行列式规范下，联络 $A_\mu \coloneqq i U^\dagger\partial_\mu U$ 为自对偶 $k$-瞬子，且由 ADHM 分类定理，每个带标架自对偶瞬子皆由此唯一重构（模 $\mathrm{U}(k)$ 等价）。

**证明.** (1) 由欧氏 Hodge 星满足 $*^2=+1$，配方得

$$
S_{\mathrm{YM}}[A] = \frac{1}{4g^2}\int_{{\mathbb{R}}^4}\operatorname{tr}\bigl((F_{\mu\nu}\mp\widetilde{F}_{\mu\nu})^2\bigr)\,\mathrm{d}^4 x \pm \frac{1}{2g^2}\int_{{\mathbb{R}}^4}\operatorname{tr}(F_{\mu\nu}\widetilde{F}_{\mu\nu})\,\mathrm{d}^4 x \ge \frac{8\pi^2}{g^2}|k|,
$$

饱和时结合 Bianchi 恒等式 $D_\mu\widetilde{F}_{\mu\nu}=0$ 立得 $D_\mu F_{\mu\nu}=0$。

(2) 令 $x_0=0$、$f=(r^2+\rho^2)^{-1}$，用 't Hooft 收缩恒等式计算曲率，$r^2 f^2$ 项在导数与交换子间相消，得 $F_{\mu\nu}=-4\rho^2 f^2\eta^a_{\mu\nu} T^a = \widetilde{F}_{\mu\nu}$；由 $\sum_{a,\mu,\nu}(\eta^a_{\mu\nu})^2=12$ 得 $\operatorname{tr}(F\widetilde{F}) = \frac{96\rho^4}{(r^2+\rho^2)^4}$，在 ${\mathbb{R}}^4$ 球坐标积分即得 $k = \frac{2\pi^2}{16\pi^2}\int_0^\infty\frac{96\rho^4 r^3}{(r^2+\rho^2)^4}\,\mathrm{d} r = 1$。

(3) 由正交完备性 $\mathbf{1}_{N+2k} - U U^\dagger = \Delta(\mathbf{1}_2\otimes f)\Delta^\dagger$ 与 $\Delta^\dagger\partial_\nu U = -(\bar\sigma_\nu\otimes\mathbf{1}_k)b^\dagger U$，直接计算 $A_\mu = i U^\dagger\partial_\mu U$ 的曲率：

$$
\begin{aligned}
F_{\mu\nu} &= i\partial_\mu U^\dagger(\mathbf{1}_{N+2k} - U U^\dagger)\partial_\nu U - (\mu\leftrightarrow\nu) \\
  &= i\partial_\mu U^\dagger\Delta(\mathbf{1}_2\otimes f)\Delta^\dagger\partial_\nu U - (\mu\leftrightarrow\nu) \\
  &= i U^\dagger b\bigl[(\sigma_\mu\bar\sigma_\nu - \sigma_\nu\bar\sigma_\mu)\otimes f(x)\bigr] b^\dagger U.
\end{aligned}
$$

因 $\sigma_{\mu\nu}\coloneqq\frac{1}{2}(\sigma_\mu\bar\sigma_\nu-\sigma_\nu\bar\sigma_\mu)=i\eta^a_{\mu\nu}\sigma^a$ 自对偶，故 $F_{\mu\nu}=\widetilde{F}_{\mu\nu}$。 $\blacksquare$

在时间规范 $A_0=0$ 下，经典零能真空 $A_i = i U\partial_i U^{-1}$ 依空间 Chern–Simons 缠绕数 $n = W[A] \coloneqq \frac{1}{8\pi^2}\int_{{\mathbb{R}}^3}\omega_{\mathrm{CS}}(A)\in{\mathbb{Z}}$ 标记为 $\{\ket{n}\}_{n\in{\mathbb{Z}}}$，大规范变换算符 $T_1\ket{n}=\ket{n+1}$ 与哈密顿量对易。欧氏 $k$-瞬子即连接 $\ket{n_-}$ 与 $\ket{n_- - k}$ 的隧穿轨道（振幅 $\propto e^{-8\pi^2|k|/g^2}$）。由 Bloch 定理，量子真真空构成超选择**$\theta$-真空**（$\theta$-vacuum）$\ket{\theta} \coloneqq \sum_{n\in{\mathbb{Z}}} e^{i n\theta}\ket{n}$（$T_1\ket{\theta}=e^{-i\theta}\ket{\theta}$，$\theta\in{\mathbb{R}}/2\pi{\mathbb{Z}}$），在欧氏路径积分中表现为拓扑**$\theta$-项** $S_E = S_{\mathrm{YM}} - i\theta k = S_{\mathrm{YM}} - \frac{i\theta}{16\pi^2}\int\operatorname{tr}(F\widetilde{F})\,\mathrm{d}^4 x$，当 $\theta\notin\{0,\pi\}$ 时破缺 $CP$ 对称性。降维至静态孤子，类似配方给出涡旋与磁单极子。

> [!IMPORTANT] 命题 16.9（ANO 涡旋、't Hooft–Polyakov 磁单极子与电磁对偶）
> 1. **Abrikosov–Nielsen–Olesen（ANO）涡旋**：在二维取 $B=F_{12}$。阿贝尔 Higgs 能量 $E = \int_{{\mathbb{R}}^2}\bigl[\frac{1}{2e^2} B^2 + |D_i\phi|^2 + \frac{\lambda}{4}(|\phi|^2 - v^2)^2\bigr]\mathrm{d}^2 x$ 在临界耦合 $\lambda = 2e^2$ 处满足 Bogomolny 界 $E \ge 2\pi v^2|n|$（$n = \frac{1}{2\pi}\int_{{\mathbb{R}}^2} B\,\mathrm{d}^2 x\in\pi_1(\mathrm{U}(1))\cong{\mathbb{Z}}$），饱和于 $(D_1\pm i D_2)\phi = 0$ 与 $B = \pm e^2(v^2-|\phi|^2)$。
> 2. **'t Hooft–Polyakov 磁单极子**：三维 $\mathrm{SU}(2)$ Yang–Mills 耦合伴随实标量 $\Phi=\Phi^a T^a$，静态能量 $E = \frac{1}{g^2}\int_{{\mathbb{R}}^3}\operatorname{tr}(B_i^2 + (D_i\Phi)^2)\,\mathrm{d}^3 x + \int_{{\mathbb{R}}^3}\frac{\lambda}{4}(\operatorname{tr}\Phi^2-\frac{v^2}{2})^2\mathrm{d}^3 x$ 将规范群破缺至 $\mathrm{U}(1)$。无穷远映射 $\hat\Phi: S^2_\infty\to\mathrm{SU}(2)/\mathrm{U}(1)\cong S^2$ 的 Brouwer 度 $m\in\pi_2(S^2)\cong{\mathbb{Z}}$ 给出磁荷 $q_m = \frac{4\pi m}{g}$ 与 Bogomolny 界
>
> $$
> E \ge \frac{4\pi v}{g^2}|m|, \tag{16.13}
> $$
>
>   在 Prasad–Sommerfield 极限 $\lambda\to 0^+$ 中饱和于 BPS 方程 $B_i = \pm D_i\Phi$。
> 3. **Seiberg–Witten 电磁对偶掠影**：在 $\mathcal{N}=2$ 超对称 $\mathrm{SU}(2)$ 理论的弱耦合半经典区，重 $W$ 玻色子（$M_W=v, q_e=g$）与磁单极子（$M_{\mathrm{mon}}=\frac{4\pi v}{g^2}, q_m=\frac{4\pi}{g}$）均为受中心荷保护的 BPS 态，量子质量由中心荷给出，复耦合 $\tau \coloneqq \frac{\theta}{2\pi}+\frac{4\pi i}{g^2}$ 与库仑支低能有效理论由全纯预势 $\mathcal{F}(a)$ 与对偶坐标 $a_D \coloneqq \frac{\partial\mathcal{F}}{\partial a}$ 编码；强耦合奇点处无质量单极子经 $\mathrm{SL}(2,{\mathbb{Z}})$ 对偶接管红外自由度，软破缺至 $\mathcal{N}=1$ 时单极子凝聚引发对偶 Meissner 效应与夸克禁闭。

**证明.** 对 (1)，利用 $|D_1\phi\pm i D_2\phi|^2 = |D_i\phi|^2 \mp B|\phi|^2 \pm \partial_i J_i$（边界流在无穷远衰减），于 $\lambda=2e^2$ 配方得 $E = \int_{{\mathbb{R}}^2}\bigl[|(D_1\pm i D_2)\phi|^2 + \frac{1}{2e^2}(B\mp e^2(v^2-|\phi|^2))^2\bigr]\mathrm{d}^2 x \pm v^2\int_{{\mathbb{R}}^2} B\,\mathrm{d}^2 x \ge 2\pi v^2|n|$。对 (2)，由 $V\ge 0$、Bianchi 恒等式 $D_i B_i = 0$ 与散度定理：

$$
E \ge \frac{1}{g^2}\int_{{\mathbb{R}}^3}\operatorname{tr}\bigl((B_i\mp D_i\Phi)^2\bigr)\,\mathrm{d}^3 x \pm \frac{2}{g^2}\int_{S^2_\infty}\operatorname{tr}(\Phi B_i)\,\mathrm{d} S_i.
$$

无穷远处 $D_i\Phi=0$ 使阿贝尔磁场 $B_i^{\mathrm{em}} \coloneqq \frac{2}{v}\operatorname{tr}(\Phi B_i)$ 与 $\frac{1}{2}\varepsilon_{ijk}\varepsilon^{abc}\hat\Phi^a\partial_j\hat\Phi^b\partial_k\hat\Phi^c$ 仅相差 $-\nabla\times(\hat\Phi^a\mathbf A^a)$ 的第 $i$ 分量。旋度在闭球面上的通量为零，故总通量为 $4\pi m$，故 $\int_{S^2_\infty}\operatorname{tr}(\Phi B_i)\,\mathrm{d} S_i = 2\pi v m$，即证 (16.13)。 $\blacksquare$

#### 例 16.10（Prasad–Sommerfield 单极子的闭式解）

对 $m=1$ 单极子取球对称刺猬拟设 $\Phi^a(\mathbf{r}) = \frac{r^a}{r^2} H(r)$、$A_i^a(\mathbf{r}) = \varepsilon_{aij}\frac{r^j}{r^2}(1-K(r))$，BPS 方程 $B_i = D_i\Phi$ 化为 $r K' = -K H$ 与 $r H' = H + 1 - K^2$。在光滑边界 $K(0)=1, H(0)=0$ 与渐近 $K(\infty)=0, H(r)\sim v r$ 下有唯一闭式解 $K(r) = \frac{vr}{\sinh(vr)}$、$H(r) = vr\coth(vr)-1$，处处无 Dirac 弦奇性且总质量严格饱和 $M = \frac{4\pi v}{g^2}$。

## 16.4 手征反常、Fujikawa 雅可比与反常抵消

在四维欧氏空间中，取厄米矩阵 $\{\gamma_\mu,\gamma_\nu\}=2\delta_{\mu\nu}$ 与手征矩阵 $\gamma_5 \coloneqq -\gamma_1\gamma_2\gamma_3\gamma_4$（与 Minkowski 空间 Wick 旋转相容，满足 $\gamma_5^\dagger=\gamma_5$、$\gamma_5^2=\mathbf{1}_4$、$\operatorname{tr}_{\mathrm{spin}}(\gamma_5\gamma_\mu\gamma_\nu\gamma_\rho\gamma_\sigma) = -4\varepsilon_{\mu\nu\rho\sigma}$）。无质量 Dirac 费米子作用量 $S_F = \int\bar\psi(i\cancel{D})\psi\,\mathrm{d}^4 x$ 在经典轴矢旋转 $\psi\mapsto e^{i\alpha\gamma_5}\psi$、$\bar\psi\mapsto\bar\psi e^{i\alpha\gamma_5}$ 下不变，对应轴矢流 $j_5^\mu \coloneqq i\bar\psi\gamma^\mu\gamma_5\psi$；然量子路径积分测度破坏该对称性，引发**手征反常**（chiral anomaly）。

> [!IMPORTANT] 定理 16.11（ABJ 手征反常、Fujikawa 雅可比与指标定理）
> 在局域无穷小轴矢变换 $\delta\psi = i\alpha(x)\gamma_5\psi$、$\delta\bar\psi = i\alpha(x)\bar\psi\gamma_5$ 下，费米子 Berezin 测度产生**Fujikawa 雅可比** $\mathcal{D}\psi'\mathcal{D}\bar\psi' = \mathcal{D}\psi\mathcal{D}\bar\psi\exp\bigl(-2i\int\alpha(x)\mathcal{A}_4(x)\,\mathrm{d}^4 x\bigr)$。采用规范不变热核调节子 $e^{-t(i\cancel{D})^2}$（$t\to 0^+$）得
>
> $$
> \mathcal{A}_4(x) = \frac{1}{16\pi^2}\operatorname{tr}(F_{\mu\nu}\widetilde{F}_{\mu\nu}),
>   \qquad
>   \partial_\mu\langle j_5^\mu(x)\rangle = \frac{1}{8\pi^2}\operatorname{tr}(F_{\mu\nu}\widetilde{F}_{\mu\nu}), \tag{16.14}
> $$
>
> 在平坦四维环面上积分并结合 McKean–Singer 超迹（卷五第 19 章）即得 Atiyah–Singer 指标定理 $n_+ - n_- = \operatorname{Ind}(i\cancel{D}_+) = \frac{1}{16\pi^2}\int_M\operatorname{tr}(F_{\mu\nu}\widetilde{F}_{\mu\nu})\,\mathrm{d}^4 x = k$。一般紧致无边四维自旋流形上须取 $\int_M[\widehat A(TM)\operatorname{ch}(E)]_4$，包含引力贡献，其中 $E$ 为扭丛。微扰论中式 (16.14) 与单圈**Adler–Bell–Jackiw（ABJ）三角图** $\langle j_5^\mu j^\nu j^\rho\rangle$ 完全吻合，且由 Adler–Bardeen 定理免受高圈修正。

**证明.** 取厄米算子 $i\cancel{D}$ 的完备正交归一特征旋量 $i\cancel{D}\phi_n = \lambda_n\phi_n$，展开 $\psi = \sum_n a_n\phi_n$、$\bar\psi = \sum_n \bar b_n\phi_n^\dagger$。因 $a_n' = \sum_m(\delta_{nm}+X_{nm})a_m$（$X_{nm} = i\int\alpha\phi_n^\dagger\gamma_5\phi_m\,\mathrm{d}^4 x$）且 $\bar b_n$ 获相同因子，Grassmann 逆行列式变换律给出总雅可比 $J[\alpha] = \det(\mathbf{1}+X)^{-2} = \exp\bigl(-2i\int\alpha\sum_n\phi_n^\dagger\gamma_5\phi_n\,\mathrm{d}^4 x + O(\alpha^2)\bigr)$。引入热核调节子 $\mathcal{A}_4(x) \coloneqq \lim_{t\to 0^+}\operatorname{tr}_{\mathrm{spin,color}}(\gamma_5\bra{x}e^{-t(i\cancel{D})^2}\ket{x})$：一方面非零特征模 $(\phi_n,\gamma_5\phi_n)$ 成对正交消去，积分即得 McKean–Singer 超迹 $n_+-n_-$；另一方面由 Lichnerowicz 公式 $(i\cancel{D})^2 = -D^2 + \frac{i}{2}\gamma^\mu\gamma^\nu F_{\mu\nu}$，在平面波基中将 $D_\mu\mapsto D_\mu+ik_\mu$ 并标度 $k_\mu\mapsto k_\mu/\sqrt{t}$：

$$
\mathcal{A}_4(x) = \lim_{t\to 0^+}\frac{1}{t^2}\int\frac{\mathrm{d}^4 k}{(2\pi)^4} e^{-k^2}
  \operatorname{tr}_{\mathrm{spin,color}}\!\left[\gamma_5\exp\!\left(t D^2 + 2i\sqrt{t}\,k\cdot D - \frac{i t}{2}\gamma^\mu\gamma^\nu F_{\mu\nu}\right)\right].
$$

因 $\operatorname{tr}(\gamma_5) = \operatorname{tr}(\gamma_5\gamma_\mu\gamma_\nu) = 0$，首个非零项来自曲率二阶项 $\frac{1}{2!}(-\frac{it}{2})^2 = -\frac{t^2}{8}$；代入 $\int\frac{\mathrm{d}^4 k}{(2\pi)^4}e^{-k^2}=\frac{1}{16\pi^2}$ 与 $\operatorname{tr}(\gamma_5\gamma_\mu\gamma_\nu\gamma_\rho\gamma_\sigma)=-4\varepsilon_{\mu\nu\rho\sigma}$，立得 $\mathcal{A}_4(x) = \frac{1}{16\pi^2}\operatorname{tr}(F_{\mu\nu}\widetilde{F}_{\mu\nu})$。又 $\delta S_F = -i\int\alpha\,\partial_\mu j_5^\mu\,\mathrm{d}^4 x$，路径积分不变性 $-2i\mathcal{A}_4 + i\partial_\mu\langle j_5^\mu\rangle = 0$ 证毕 (16.14)。 $\blacksquare$

当规范场与手征 Weyl 费米子耦合时，有效作用量 $\Gamma[A]$ 的规范变分受 BRST 同调相容性支配。

> [!IMPORTANT] 定理 16.12（Wess–Zumino 相容性条件与 Stora–Zumino 下降方程）
> 记 $2n$ 维手征规范反常泛函为 $\mathcal{G}[c;A] \coloneqq s\Gamma[A]$。由 $s^2=0$ 立得**Wess–Zumino 相容性条件**：
>
> $$
> s\,\mathcal{G}[c;A] = 0
>   \iff \delta_{\alpha_1}\mathcal{G}[\alpha_2;A] - \delta_{\alpha_2}\mathcal{G}[\alpha_1;A] = \mathcal{G}[-i[\alpha_1,\alpha_2];A], \tag{16.15}
> $$
>
> 即非平凡规范反常属于 $H^1(s)$（模局域反项变分）。按微分形式次数与鬼数之和取分次，令 $s$ 与 $\mathrm{d}$ 反对易，即 $A=\mathrm{d} x^\mu A_\mu$ 时 $sA=-\mathrm{d} x^\mu sA_\mu$。引入混合联络 $\widehat{A} \coloneqq A + c$ 与总微分 $\widehat{\mathrm{d}} \coloneqq \mathrm{d} + s$，则满足**Russian 公式** $\widehat{F} \coloneqq \widehat{\mathrm{d}}\widehat{A} - i\widehat{A}^2 = F$。对 Chern 多项式 $P_{2n+2}(F) \coloneqq \operatorname{tr}(F^{n+1}) = \mathrm{d}\omega_{2n+1}^0(A)$ 按鬼数展开 $(\mathrm{d}+s)\omega_{2n+1}(A+c) = P_{2n+2}(F)$，导出**Stora–Zumino 下降方程**：
>
> $$
> \mathrm{d}\omega_{2n+1}^0 = P_{2n+2}(F),\quad s\omega_{2n+1}^0 + \mathrm{d}\omega_{2n}^1 = 0,\quad s\omega_{2n}^1 + \mathrm{d}\omega_{2n-1}^2 = 0,\quad \cdots \tag{16.16}
> $$
>
> 从而 $\mathcal{G}[c;A]\propto\int_{M^{2n}}\omega_{2n}^1(c,A)$ 自动满足 (16.15)。在四维（$2n=4$）中，一致非阿贝尔反常表为 $\mathcal{G}_4[c;A] = \frac{1}{24\pi^2}\int_{M^4}\operatorname{tr}\bigl[c\,\mathrm{d}(A\wedge\mathrm{d} A - \frac{i}{2}A^3)\bigr]$，其严格抵消的充要条件是全体左手 Weyl 表示对称迹为零：
>
> $$
> \mathcal{A}^{abc} \coloneqq \sum_{R_L} \operatorname{tr}_{R_L}\bigl(T^a\{T^b, T^c\}\bigr) = 0. \tag{16.17}
> $$

**证明.** 将 $\widehat{F} = (\mathrm{d}+s)(A+c) - i(A+c)^2$ 按鬼数 $0,1,2$ 分解：零阶为 $\mathrm{d} A - i A^2 = F$；一阶为 $s A + \mathrm{d} c - i(Ac+cA) = \mathrm{d} x^\mu(-sA_\mu+D_\mu c) = 0$；二阶为 $s c - i c^2 = 0$，证毕 $\widehat{F} = F$。由 Chern–Weil 理论（卷五第 16 章），$(\mathrm{d}+s)\omega_{2n+1}(A+c) = P_{2n+2}(\widehat{F}) = \mathrm{d}\omega_{2n+1}^0(A)$，逐阶对比鬼数即得 (16.16)。对无边流形 $M^{2n}$，由 $s\int_{M^{2n}}\omega_{2n}^1 = -\int_{M^{2n}}\mathrm{d}\omega_{2n-1}^2 = 0$ 验证相容性条件。在 $2n=4$ 情形展开 $\omega_5^0(A) = \operatorname{tr}(A(\mathrm{d} A)^2 - \frac{3i}{2}A^3\mathrm{d} A - \frac{3}{5}A^5)$ 的一阶 BRST 变分即得 $\omega_4^1 = \operatorname{tr}\bigl(c\,\mathrm{d}(A\mathrm{d} A - \frac{i}{2}A^3)\bigr)$（模 $\mathrm{d}$-恰当项），其领头三次项系数正比于 (16.17)。 $\blacksquare$

四维下降方程构成如下 $(\mathrm{d}, s)$ 阶梯双复形：

![矢量示意图](./figures/tikz-9d71d84cc9.svg)

> [!IMPORTANT] 命题 16.13（标准模型反常精准抵消与 't Hooft 反常匹配）
> 1. **标准模型规范反常抵消**：单代全部左手 Weyl 费米子在 $G_{\mathrm{SM}} = \mathrm{SU}(3)_C\times\mathrm{SU}(2)_L\times\mathrm{U}(1)_Y$ 下的表示为
>
> $$
> \begin{gathered}
> Q_L\sim(\mathbf{3},\mathbf{2},+\tfrac{1}{6}),\quad
>     u_R^c\sim(\bar{\mathbf{3}},\mathbf{1},-\tfrac{2}{3}),\quad
>     d_R^c\sim(\bar{\mathbf{3}},\mathbf{1},+\tfrac{1}{3}), \\
>     L_L\sim(\mathbf{1},\mathbf{2},-\tfrac{1}{2}),\quad
>     e_R^c\sim(\mathbf{1},\mathbf{1},+1).
> \end{gathered}
> $$
>
>   则全部微扰反常 $[\mathrm{SU}(3)]^3$、$[\mathrm{SU}(3)]^2\mathrm{U}(1)_Y$、$[\mathrm{SU}(2)]^2\mathrm{U}(1)_Y$、$[\mathrm{U}(1)_Y]^3$、混合引力反常 $[\mathrm{grav}]^2\mathrm{U}(1)_Y$ 以及 Witten 非微扰 $\mathrm{SU}(2)$ 全局反常（源于 $\pi_4(\mathrm{SU}(2))={\mathbb{Z}}_2$，要求左手双重态数为偶数）全部严格为零。
> 2. **'t Hooft 反常匹配**：若紫外理论的整体对称群 $G_{\mathrm{glob}}$ 存在非零**'t Hooft 反常**（规范化 $G_{\mathrm{glob}}$ 的阻碍），对于可由自由费米子抵消的反常，可引入与之解耦且反常相反的旁观者自由 Weyl 费米子并弱规范化 $G_{\mathrm{glob}}$，由标度无关的规范一致性必有 $\mathcal{A}_{\mathrm{IR}} = \mathcal{A}_{\mathrm{UV}}$。故此类禁闭理论的红外相绝非平凡有隙真空，可出现无质量自由度或整体对称性自发破缺（由 Goldstone 玻色子 Wess–Zumino–Witten 项匹配反常），某些反常还可由非平凡拓扑场论匹配。

**证明.** 对 (1)，$[\mathrm{SU}(3)]^3$ 含 $2$ 个 $\mathbf{3}$ 与 $2$ 个 $\bar{\mathbf{3}}$，因 $d^{abc}(\bar{\mathbf{3}})=-d^{abc}(\mathbf{3})$ 之和为零；$\mathrm{SU}(2)$ 表示赝实故 $[\mathrm{SU}(2)]^3=0$，左手双重态总数 $3+1=4$ 为偶数消去 Witten 全局反常；四类含 $\mathrm{U}(1)_Y$ 迹见下例验算。对 (2)，在弱背景耦合 $g_{\mathrm{bg}}\to 0$ 极限下旁观者不参与强动力学重正化群流，红外总规范反常为零即迫使 $\mathcal{A}_{\mathrm{IR}} = -\mathcal{A}_{\mathrm{spec}} = \mathcal{A}_{\mathrm{UV}}$；若红外为保持该对称性且无拓扑序的平凡有隙真空，则低能有效作用量仅含局域规范不变多项式，反常类必为零，矛盾。 $\blacksquare$

#### 例 16.14（标准模型单代超荷的反常验算）

逐项计算命题 16.13 单代费米子的四类 $\mathrm{U}(1)_Y$ 迹（$T(\mathbf{3})=T(\mathbf{2})=\frac{1}{2}$）：

$$
\begin{aligned}
[\mathrm{SU}(3)]^2\mathrm{U}(1)_Y &: \quad 2\cdot\tfrac{1}{2}(\tfrac{1}{6}) + \tfrac{1}{2}(-\tfrac{2}{3}) + \tfrac{1}{2}(\tfrac{1}{3}) = 0, \\
  [\mathrm{SU}(2)]^2\mathrm{U}(1)_Y &: \quad 3\cdot\tfrac{1}{2}(\tfrac{1}{6}) + 1\cdot\tfrac{1}{2}(-\tfrac{1}{2}) = 0, \\
  [\mathrm{grav}]^2\mathrm{U}(1)_Y &: \quad 6(\tfrac{1}{6}) + 3(-\tfrac{2}{3}) + 3(\tfrac{1}{3}) + 2(-\tfrac{1}{2}) + 1(1) = 0, \\
  [\mathrm{U}(1)_Y]^3 &: \quad 6(\tfrac{1}{6})^3 + 3(-\tfrac{2}{3})^3 + 3(\tfrac{1}{3})^3 + 2(-\tfrac{1}{2})^3 + 1(1)^3 = 0.
\end{aligned}
$$

在 $[\mathrm{SU}(2)]^2\mathrm{U}(1)_Y$ 及 $[\mathrm{U}(1)_Y]^3$ 两项中，夸克（$N_c=3$）与轻子的贡献各自非零，唯有按电荷公式 $Q_{\mathrm{em}} = T^3 + Y$ 协同配比方可严格抵消。

## 16.5 格点规范场、Wilson 面积律与质量间隙问题

在晶格间距 $a>0$ 的 $d$ 维超立方格点 $\Lambda\subset a{\mathbb{Z}}^d$ 上，以紧群平行移动变量取代李代数势，可在无需固定规范的前提下建立非微扰量子规范场论。

> [!NOTE] 定义 16.15（格点规范场与 Wilson 作用量）
> 对每条有向连线 $\ell = (x, x+a\hat\mu)$ 赋予群元 $U_\mu(x)\in G$（$U_{-\mu}(x+a\hat\mu)=U_\mu(x)^\dagger$），局域规范变换 $g:\Lambda\to G$ 作用为 $U_\mu(x)\mapsto g(x)U_\mu(x)g(x+a\hat\mu)^{-1}$。记基本格方和乐 $U_P \coloneqq U_\mu(x)U_\nu(x+a\hat\mu)U_\mu(x+a\hat\nu)^\dagger U_\nu(x)^\dagger$，定义**Wilson 作用量**（Wilson action）：
>
> $$
> S_W[U] \coloneqq \beta\sum_P\left(1 - \frac{1}{N}\operatorname{Re}\operatorname{tr} U_P\right),
>   \qquad \beta \coloneqq \frac{2N}{g_0^2} \tag{16.18}
> $$
>
> （对 $\mathrm{SU}(N)$；对 $\mathrm{U}(1)$ 取 $\beta=1/g_0^2$，$S_W = \beta\sum_P(1-\cos\theta_P)$）。欧氏配分函数由紧群归一双不变 Haar 测度 $\mathrm{d}\mu_H$ 定义：$Z_\Lambda(\beta) \coloneqq \int_{G^{|E(\Lambda)|}}\bigl(\prod_\ell\mathrm{d}\mu_H(U_\ell)\bigr)e^{-S_W[U]}$。取 $U_\mu(x)=\exp(-i a A_\mu(x))$，Baker–Campbell–Hausdorff 展开得 $U_P=\exp(-i a^2 F_{\mu\nu}+O(a^3))$，$a\to 0$ 经典极限精确还原四维欧氏 Yang–Mills 作用量。

> [!IMPORTANT] 定理 16.16（Elitzur 定理）
> 设有限周期格点 $\Lambda$ 上紧群 $G$ 规范理论（可含物质场）的作用量为规范不变部分 $S_0$ 与微小局域破缺外场 $S_h = h\sum_{x\in\Lambda}\mathcal{B}_x$（$|\mathcal{B}_x|\le M$）之和。设有界局域算符 $\mathcal{O}$ 的支集 $S$ 有限，且 $\mathcal{O}$ 在局域规范变换下无平凡表示分量。则对包含 $S$ 的各有限体积，一致地有
>
> $$
> \lim_{h\to 0}\sup_\Lambda \bigl|\langle\mathcal{O}\rangle_{\Lambda,h}\bigr| = 0, \tag{16.19}
> $$
>
> 即使先取热力学极限的任一聚点，撤去外场后局域序参量仍为零。

**证明.** 记 $\widetilde{S}$ 为包含 $S = \operatorname{supp}(\mathcal{O})$ 及其直接邻接格点的有限邻域（与 $|\Lambda|$ 无关）。任取仅支于 $\widetilde{S}$ 的局域规范变换 $g\in G^{|\widetilde{S}|}$（外部取 $\mathbf{1}$），则 $S_0$、Haar 测度及外部外场 $S_h^{\mathrm{ext}}$ 均严格不变，仅有限个外场项 $S_h^{\mathrm{loc}} = h\sum_{x\in\widetilde{S}'}\mathcal{B}_x$（项数 $K$ 独立于 $|\Lambda|$）改变，满足 $|S_h^{\mathrm{loc}}(\Phi^g) - S_h^{\mathrm{loc}}(\Phi)| \le 2 K M |h|$。在期望值中换元 $\Phi\mapsto\Phi^g$ 得一致估计 $|\langle\mathcal{O}\rangle_{\Lambda,h} - \langle\mathcal{O}^g\rangle_{\Lambda,h}| \le C_S|h|$（$C_S$ 仅依赖 $K,M,\|\mathcal{O}\|_\infty$）。对 $g\in G^{|\widetilde{S}|}$ 取归一 Haar 积分，所得平均是向不变子空间的投影。由假设 $\int\mathcal{O}(\Phi^g)\,\mathrm{d}\mu_H(g) = 0$，得 $|\langle\mathcal{O}\rangle_{\Lambda,h}| \le C_S|h|$ 对一切 $\Lambda$ 成立。取上确界后令 $h\to 0$ 即得 (16.19)。 $\blacksquare$

局域序参量失效后，非局域**Wilson 圈**（Wilson loop）$W(C) \coloneqq \operatorname{tr}\bigl(\prod_{\ell\in C} U_\ell\bigr)$ 成为判别禁闭相与屏蔽相的规范不变探针，而反射正性架通格点模型与连续公理化场论（第 12–13 章）。

> [!IMPORTANT] 定理 16.17（强耦合 Wilson 面积律与 Osterwalder–Seiler 反射正性）
> 1. **强耦合面积律与 Creutz 比率**：用格点为单位，对固定的 $R\times T$ 矩形 Wilson 圈 $C_{R,T}$，强耦合区 $\beta\ll 1$ 下领头非零展开由平铺极小曲面的 $RT$ 个基本格方给出**Wilson 面积律**：
>
> $$
> \langle W(C_{R,T})\rangle \sim N\,c_G(\beta)^{RT} = N e^{-\sigma(\beta)RT}, \tag{16.20}
> $$
>
>   其中 $\mathrm{U}(1)$ 取 $c(\beta)=\frac{I_1(\beta)}{I_0(\beta)}\sim\frac{\beta}{2}$，$\mathrm{SU}(2)$ 取 $c(\beta)=\frac{I_2(\beta)}{I_1(\beta)}\sim\frac{\beta}{4}$，$\mathrm{SU}(N)$（$N\ge 3$）领头为 $\frac{\beta}{2N^2}$，对静态势 $V(R)=-\lim_{T\to\infty}T^{-1}\ln\langle W(C_{R,T})\rangle$ 给出领头估计 $V(R)\approx\sigma(\beta)R$。在高于二维时，固定圈的领头展开尚不足以控制大圈极限（对比库仑/Higgs 屏蔽相的周长律 $e^{-2\mu(R+T)}$）。定义消去周长发散的**Creutz 比率**
>
> $$
> \chi(I,J) \coloneqq -\ln\frac{\langle W(I,J)\rangle\langle W(I-1,J-1)\rangle}{\langle W(I,J-1)\rangle\langle W(I-1,J)\rangle}, \tag{16.21}
> $$
>
>   其在面积律相对大圈趋于格点单位下的弦张力 $\sigma=\sigma_{\mathrm{phys}}a^2$，在周长律相趋于 $0$。
> 2. **Osterwalder–Seiler 反射正性**：记过连线中点超平面 $\Pi=\{x_0=\frac{1}{2}\}$ 的时间反射为 $\theta(x_0,\mathbf{x})=(1-x_0,\mathbf{x})$ 及反线性作用 $\Theta F[U]\coloneqq\overline{F[\theta U]}$（$(\theta U)_\ell=U_{\theta\ell}$，$\theta\ell$ 以两端点的像定向）。则对一切支于 $\{x_0\ge 1\}$ 的规范不变泛函 $F$，Wilson 测度满足 $\langle(\Theta F) F\rangle \ge 0$，从而构造物理 Hilbert 空间 ${\mathcal{H}}_{\mathrm{lat}}$ 与正自伴转移矩阵 $T = e^{-a H_{\mathrm{lat}}} \ge 0$。

> **注 16.18（四维 Yang–Mills 存在性与质量间隙问题）**：这是连续极限中的公开问题。对任意紧单非阿贝尔李群 $G$，证明 ${\mathbb{R}}^4$ 上存在满足 Osterwalder–Schrader 公理（进而重构出 Wightman 相对论量子场论，见第 13 章）且短距吻合渐近自由的非平凡量子 Yang–Mills 理论，其哈密顿量 $H\ge 0$ 存在严格正**质量间隙**（mass gap）$\Delta > 0$：$\operatorname{Spec}(H) \subset \{0\}\cup[\Delta,+\infty)$（$0$ 为唯一真空态 $\ket{\Omega}$ 的非简并特征值）。

**格点定理的证明.** (1) 由 Haar 正交性 $\int_G U_{ij}\,\mathrm{d}\mu_H = 0$ 与 $\int_G U_{ij} U^\dagger_{kl}\,\mathrm{d}\mu_H = \frac{1}{N}\delta_{il}\delta_{jk}$，展开 $\prod_P e^{\frac{\beta}{2N}(\operatorname{tr} U_P + \operatorname{tr} U_P^\dagger)}$ 时，圈边界及内部每条仅出现两次的连线在 $N\ge3$ 时均须与反向格方边配对，极小非零平铺恰好覆盖 $RT$ 个格方，每个格方（$N\ge 3$）贡献因子 $\frac{\beta}{2N}\cdot\frac{1}{N}$；对赝实群 $\mathrm{SU}(2)$ 与阿贝尔群 $\mathrm{U}(1)$，二维特征标展开给出精确单格方因子 $\frac{I_2(\beta)}{I_1(\beta)}$ 与 $\frac{I_1(\beta)}{I_0(\beta)}$。将 $\langle W(I,J)\rangle = c_0 e^{-\sigma IJ - 2\mu(I+J)}$ 代入 (16.21)，周长项与常数因子全消，余下 $\sigma$。

(2) 拆写 $S_W = S_+ + S_- + S_0$（$S_- = \Theta S_+$，$S_0$ 仅含跨过 $\Pi$ 的时空格方 $P_\perp$）。对所有跨越 $\Pi$ 的时间连线固定无回路冗余的时间规范 $U_0(0,\mathbf{x}) = \mathbf{1}$，使 $U_{P_\perp} = U_+(\theta U_+)^\dagger$，进而展开 $e^{-S_0} = \prod_{P_\perp}\exp[\frac{\beta}{N}\operatorname{Re}\operatorname{tr}(U_+(\theta U_+)^\dagger)] = \sum_\alpha c_\alpha (\Theta g_\alpha) g_\alpha$（$c_\alpha > 0$，$g_\alpha$ 支于 $\{x_0\ge 1\}$），立得 $Z_\Lambda\langle(\Theta F) F\rangle = \sum_\alpha c_\alpha\bigl|\int\mathrm{d}\mu_+\,F g_\alpha e^{-S_+}\bigr|^2 \ge 0$。 $\blacksquare$

### 二维格点规范场 Creutz 比率与标准模型反常符号验算

以棋盘格向量化 Metropolis 采样计算二维紧 $\mathrm{U}(1)$ 与 $\mathrm{SU}(2)$ 强耦合 Creutz 比率 $\chi(2,2)$，与精确解析面积律弦张力对比；再引入 Higgs 屏蔽耦合验证周长律下 $\chi(2,2)\ll\chi(1,1)\coloneqq -\ln W(1,1)$；最后用 SymPy 符号核验标准模型单代费米子的四类微扰规范与引力反常严格为零。

```python
import numpy as np
from scipy.special import iv
import sympy as sp

rng = np.random.default_rng(2026)

def sim_u1(L, beta, kappa, n_th, n_m, n_sk):
    th = np.zeros((2, L, L))
    cb = (np.arange(L)[:, None] + np.arange(L)[None, :]) % 2
    def sweep():
        for mu in (0, 1):
            nu = 1 - mu
            for par in (0, 1):
                m = (cb == par)
                fwd = np.roll(th[nu], -1, mu) - np.roll(th[mu], -1, nu) - th[nu]
                bwd = (np.roll(th[mu], 1, nu)
                       + np.roll(np.roll(th[nu], -1, mu), 1, nu)
                       - np.roll(th[nu], 1, nu))
                old = th[mu]
                pr = old + rng.uniform(-1.2, 1.2, (L, L))
                dS = (-beta * (np.cos(pr + fwd) - np.cos(old + fwd)
                               + np.cos(bwd - pr) - np.cos(bwd - old))
                      - kappa * (np.cos(pr) - np.cos(old)))
                acc = m & ((dS <= 0.0) | (rng.random((L, L)) < np.exp(-dS)))
                th[mu] = np.where(acc, pr, old)
    for _ in range(n_th):
        sweep()
    W = {(1, 1): 0.0, (1, 2): 0.0, (2, 1): 0.0, (2, 2): 0.0}
    for _ in range(n_m):
        for _ in range(n_sk):
            sweep()
        p = th[0] + np.roll(th[1], -1, 0) - np.roll(th[0], -1, 1) - th[1]
        W[(1, 1)] += float(np.mean(np.cos(p)))
        W[(1, 2)] += float(np.mean(np.cos(p + np.roll(p, -1, 1))))
        W[(2, 1)] += float(np.mean(np.cos(p + np.roll(p, -1, 0))))
        p22 = (p + np.roll(p, -1, 0) + np.roll(p, -1, 1)
               + np.roll(np.roll(p, -1, 0), -1, 1))
        W[(2, 2)] += float(np.mean(np.cos(p22)))
    for k in W:
        W[k] /= n_m
    return -np.log(W[(1, 1)]), -np.log((W[(2, 2)] * W[(1, 1)]) / (W[(2, 1)] * W[(1, 2)]))

# 1. 强耦合面积律 vs Higgs 屏蔽周长律
c11_u1, c22_u1 = sim_u1(10, 1.5, 0.0, 150, 500, 3)
sig_u1 = -np.log(iv(1, 1.5) / iv(0, 1.5))
assert abs(c11_u1 - sig_u1) / sig_u1 < 0.03 and abs(c22_u1 - sig_u1) / sig_u1 < 0.08
c11_hg, c22_hg = sim_u1(10, 0.5, 3.0, 150, 500, 3)
assert c22_hg < 0.2 * c11_hg

# 2. 二维 SU(2) 强耦合面积律 (四元数参数化)
def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qdag(a):
    r = a.copy(); r[..., 1:] *= -1.0; return r

L, beta_s = 8, 2.0
U = np.zeros((2, L, L, 4)); U[..., 0] = 1.0
cb = (np.arange(L)[:, None] + np.arange(L)[None, :]) % 2
def sweep_su2():
    for mu in (0, 1):
        nu = 1 - mu
        for par in (0, 1):
            m = (cb == par)
            sf = qmul(np.roll(U[nu], -1, mu), qmul(qdag(np.roll(U[mu], -1, nu)), qdag(U[nu])))
            sb = qmul(qdag(np.roll(np.roll(U[nu], -1, mu), 1, nu)),
                      qmul(qdag(np.roll(U[mu], 1, nu)), np.roll(U[nu], 1, nu)))
            dU = np.concatenate([np.ones((L, L, 1)), rng.normal(0.0, 0.5, (L, L, 3))], -1)
            dU /= np.linalg.norm(dU, axis=-1, keepdims=True)
            old, pr = U[mu], qmul(dU, U[mu])
            dS = -beta_s * (qmul(pr, sf + sb)[..., 0] - qmul(old, sf + sb)[..., 0])
            acc = m & ((dS <= 0.0) | (rng.random((L, L)) < np.exp(-dS)))
            U[mu] = np.where(acc[..., None], pr, old)

for _ in range(150):
    sweep_su2()
Ws = {(1, 1): 0.0, (1, 2): 0.0, (2, 1): 0.0, (2, 2): 0.0}
for _ in range(450):
    for _ in range(3):
        sweep_su2()
    for I, J in Ws:
        P = np.zeros((L, L, 4)); P[..., 0] = 1.0
        for i in range(I): P = qmul(P, np.roll(U[0], -i, 0))
        for j in range(J): P = qmul(P, np.roll(np.roll(U[1], -I, 0), -j, 1))
        for i in range(I - 1, -1, -1): P = qmul(P, qdag(np.roll(np.roll(U[0], -i, 0), -J, 1)))
        for j in range(J - 1, -1, -1): P = qmul(P, qdag(np.roll(U[1], -j, 1)))
        Ws[(I, J)] += float(np.mean(P[..., 0]))
for k in Ws: Ws[k] /= 450.0
c22_su2 = -np.log((Ws[(2, 2)] * Ws[(1, 1)]) / (Ws[(2, 1)] * Ws[(1, 2)]))
sig_su2 = -np.log(iv(2, beta_s) / iv(1, beta_s))
assert abs(c22_su2 - sig_su2) / sig_su2 < 0.08

# 3. 标准模型一代费米子规范与引力反常符号核验
R = sp.Rational
sm = [(3, 2, R(1, 2), R(1, 2), R(1, 6)), (3, 1, R(1, 2), R(0), R(-2, 3)),
      (3, 1, R(1, 2), R(0), R(1, 3)), (1, 2, R(0), R(1, 2), R(-1, 2)),
      (1, 1, R(0), R(0), R(1, 1))]
assert sum(d2 * t3 * y for d3, d2, t3, t2, y in sm) == 0
assert sum(d3 * t2 * y for d3, d2, t3, t2, y in sm) == 0
assert sum(d3 * d2 * y ** 3 for d3, d2, t3, t2, y in sm) == 0
assert sum(d3 * d2 * y for d3, d2, t3, t2, y in sm) == 0
```

> [!WARNING] 规范场论量子化与反常中的三类典型概念误区
> 1. **混淆整体反常与规范反常**：整体对称性的手征反常（如 QCD 的 $\mathrm{U}(1)_A$ 轴矢反常）不破坏理论自洽性与酉性，反而解释可观测现象（如 $\pi^0\to\gamma\gamma$ 衰变与 $\eta'$ 质量）；规范对称性则是描述冗余，一旦出现规范反常就会破坏 Slavnov–Taylor 恒等式与 BRST 幂零性，使非物理纵向态无法解耦、破坏酉性，故必须严格为零。
> 2. **误将局部 Faddeev–Popov 切片当作全局规范固定**：由定理 16.1，非阿贝尔主丛 ${\mathcal{A}}\to{\mathcal{A}}/\mathcal{G}_*$ 无全局连续规范截面；Faddeev–Popov 路径积分仅在第一 Gribov 区域内支撑微扰展开，非微扰强耦合须计入 Gribov 副本或转向格点 Wilson 测度。
> 3. **将 Higgs 机制字面理解为“局域规范对称性自发破缺”**：Elitzur 定理排除一切局域规范对称的自发破缺；基本表示物质场情形下 Higgs 相与禁闭相在 Fradkin–Shenker 相图中解析连通，所谓“破缺”仅是规范固定后的微扰表述，真实物理刻画在于规范不变算符能谱与非局域圈算符行为。

> [!NOTE] 几何、代数与分析在量子规范场论中的交汇
> 本章各节将主丛几何、同调代数、指标理论与构造性统计物理联结为如下结构网络：
>
> ![矢量示意图](./figures/tikz-736908576f.svg)
>
> 跨卷坐标：(1) 第 16.2 节 Chevalley–Eilenberg 复形衔接卷四第 6、13 章李代数上同调；(2) 第 16.3–16.4 节自对偶曲率、Pontryagin 指标与热核超迹延续卷五第 15–16、19 章主丛、Chern–Weil 与 Atiyah–Singer 指标定理；(3) 第 16.5 节反射正性与公理化重构呼应第 12–13 章，而超对称定域化与 Chern–Simons 拓扑场论将在第 17–18 章深入展开。

## 本章习题

1. **16.1** **[基础]**  考虑标准模型规范群 $\mathrm{SU}(3)_C\times\mathrm{SU}(2)_L\times\mathrm{U}(1)_Y$ 下一代左手 Weyl 费米子 $Q_L(\mathbf{3},\mathbf{2},Y_Q)$、$u_R^c(\bar{\mathbf{3}},\mathbf{1},Y_{u^c})$、$d_R^c(\bar{\mathbf{3}},\mathbf{1},Y_{d^c})$、$L_L(\mathbf{1},\mathbf{2},Y_L)$、$e_R^c(\mathbf{1},\mathbf{1},Y_{e^c})$（无右手中微子）。写出全部微扰混合/立方反常（$[\mathrm{SU}(3)]^2\mathrm{U}(1)_Y$、$[\mathrm{SU}(2)]^2\mathrm{U}(1)_Y$、$[\mathrm{U}(1)_Y]^3$、$[\mathrm{grav}]^2\mathrm{U}(1)_Y$）以及 $[\mathrm{SU}(3)]^3$ 与 Witten $\mathrm{SU}(2)$ 全局反常抵消方程；假定 $Y_Q\neq 0$，直接求解证明所有超荷在整体归一化与 $u_R^c\leftrightarrow d_R^c$ 置换下唯一确定为标准超荷分配。
2. **16.2** **[基础]**  从正则规范 $\mathrm{SU}(2)$ BPST 拟设 $A_\mu(x) = \frac{2\eta^a_{\mu\nu} x_\nu}{x^2+\rho^2} T^a$ 出发，利用 't Hooft 符号反对称性与收缩恒等式 $\varepsilon^{abc}\eta^b_{\mu\lambda}\eta^c_{\nu\sigma} = \delta_{\mu\nu}\eta^a_{\lambda\sigma} - \delta_{\mu\sigma}\eta^a_{\lambda\nu} - \delta_{\lambda\nu}\eta^a_{\mu\sigma} + \delta_{\lambda\sigma}\eta^a_{\mu\nu}$ 计算曲率 $F_{\mu\nu}(x)$，验证自对偶 $F_{\mu\nu}=\widetilde{F}_{\mu\nu}$，并显式积分核验拓扑荷 $k=1$ 与欧氏作用量 $S_{\mathrm{YM}}=\frac{8\pi^2}{g^2}$。
3. **16.3** **[进阶]**  对非阿贝尔 Yang–Mills 耦合 Dirac 费米子的 BRST 变换 (16.6)，用分量形式（含结构常数 $f^{abc}$ 与鬼场反交换关系 $\{c^a,c^b\}=0$）逐项严格证明 $s^2 A_\mu^a=0$、$s^2 c^a=0$、$s^2\psi=0$ 与 $s^2\bar c^a=s^2 B^a=0$；进而证明对任意鬼数 $-1$ 规范固定费米子 $\Psi$，有效作用量 $S_{\mathrm{eff}} = S_{\mathrm{YM}}+S_{\mathrm{matter}}+s\Psi$ 满足 $s S_{\mathrm{eff}}=0$，并在无反常且 BRST 荷作用于不可约场表示时导出量子荷算符 $Q_B^2=0$。
4. **16.4** **[进阶]**  考虑二维欧氏空间上无质量 Dirac 费米子与电荷 $e$ 的 $\mathrm{U}(1)$ 规范场耦合的 Schwinger 模型，取 $\gamma_1=\sigma_1$、$\gamma_2=\sigma_2$、$\gamma_5\coloneqq -i\gamma_1\gamma_2=\sigma_3$ 及 $j_5^\mu\coloneqq i\bar\psi\gamma^\mu\gamma_5\psi$。用 Fujikawa 测度变换与热核调节子 $e^{-t(i\cancel{D})^2}$ 结合二维 Lichnerowicz 公式显式计算手征雅可比，导出二维手征反常 $\partial_\mu\langle j_5^\mu\rangle = \frac{e}{2\pi}\varepsilon_{\mu\nu}F_{\mu\nu} = \frac{e}{\pi}F_{12}$，并在紧致环面 ${\mathbb{T}}^2$ 上积分验证 $n_+-n_- = \frac{e}{2\pi}\int_{{\mathbb{T}}^2} F_{12}\,\mathrm{d}^2 x\in{\mathbb{Z}}$。
5. **16.5** **[挑战]**  考虑 $d$ 维有限周期格点 $\Lambda$ 上的紧群 $G$ 格点规范–Higgs 理论，含连线变量 $U_\ell\in G$ 与单位长物质场 $\phi_x\in{\mathbb{C}}^N$。设 $G$ 在 ${\mathbb{C}}^N$ 上的酉表示 $\phi_x\mapsto g_x\phi_x$ 没有非零不变向量。在规范不变作用量 $S_0[U,\phi]$ 上加局域对称破缺外场 $S_h = -h\sum_{x\in\Lambda}\operatorname{Re}(\mathbf{v}^\dagger\phi_x)$。构造仅支于单格点 $x_0$ 的局域规范变换，给出与 $|\Lambda|$ 无关的显式上界 $|\langle\phi_{x_0}\rangle_{\Lambda,h}|\le C|h|$，由此证明在热力学极限存在时 $\lim_{h\to 0}\lim_{|\Lambda|\to\infty}\langle\phi_{x_0}\rangle_{\Lambda,h}=0$（Elitzur 定理），并阐明为何该证明对全局自旋 Ising 模型失效。
6. **16.6** **[编程]**  编写自包含 Python（NumPy/SciPy）程序，在 $L\times L = 12\times 12$ 二维周期格点上用棋盘格 Metropolis 算法对紧 $\mathrm{U}(1)$ Wilson 规范场采样，计算 Berg–Lüscher 几何拓扑荷 $Q \coloneqq \frac{1}{2\pi}\sum_P \bar\theta_P$（$\bar\theta_P = \operatorname{atan2}(\sin\theta_P,\cos\theta_P)\in(-\pi,\pi]$）。对 $\beta\in\{1.0,2.0,3.0\}$ 采样并以断言验证：(1) 全部样本的 $Q$ 与最近整数之差 $<10^{-11}$；(2) $|\langle Q\rangle|<0.25$；(3) 拓扑磁化率 $\chi_t = \langle Q^2\rangle/L^2$ 与二维无限体积精确值 $\chi_t^{\mathrm{ex}}(\beta)=\frac{1}{4\pi^2 I_0(\beta)}\int_{-\pi}^\pi\frac{\mathrm{d}\varphi}{2\pi}\varphi^2 e^{\beta\cos\varphi}$ 的相对误差均 $<12\%$，且随 $\beta$ 增大单调趋近高斯渐近值 $\frac{1}{4\pi^2\beta}$。
