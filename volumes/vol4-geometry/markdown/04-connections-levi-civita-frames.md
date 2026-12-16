# 第 4 章 仿射联络、Levi-Civita 联络与 Cartan 活动标架

> [!TIP] 弯曲空间中如何求导与平移向量
> 在欧氏空间 ${\mathbb{R}}^n$ 或平坦圆周 $S^1$、平坦环面 $T^2 = {\mathbb{R}}^2/{\mathbb{Z}}^2$ 上，不同点处的切空间可自然等同，因而可直接对向量场取方向导数，并用二阶方程 $\ddot\gamma = 0$ 定义“直线”。但在一般光滑流形——例如三维空间中的单位球面 $S^2$——上，不同点 $p, q \in S^2$ 处的切平面 $T_p S^2$ 与 $T_q S^2$ 属于不同的线性子空间，没有天然的认同方式，因此仅靠光滑结构无法对向量场作逐点协变求导，必须额外赋予一个**仿射联络** $\nabla$。
>
> 一旦流形配备了**黎曼度规** $g$（如 $S^2$ 的诱导圆度规、由对径覆盖传给实射影空间 ${\mathbb{RP}}^n$ 的标准度规，或嵌入环面 $T^2 \subset {\mathbb{R}}^3$ 的诱导度规），结构即呈现出显著刚性：存在唯一一个无挠且与度规相容的仿射联络，即 **Levi-Civita 联络**。借助它，既可沿曲线作保内积的平行移动并定义测地线，又可通过 Cartan 活动标架将联络与曲率压缩为矩阵值微分形式。更进一步，将切向量沿球面测地三角形平行移动一周后，向量旋转的角度恰好等于三角形面积——曲率正是绕闭环平行移动（完整群）的无穷小偏移。

## 4.1 黎曼度规、仿射联络、协变导数与挠率张量

> [!NOTE] 定义 4.1（黎曼度规与等距）
> $n$ 维光滑流形 $M$ 上的**黎曼度规**是一个光滑、对称且逐点正定的 $(0,2)$ 型张量场 $g \in \Gamma(\operatorname{Sym}^2 T^*M)$，即对每一点 $p \in M$，双线性型 $g_p : T_p M \times T_p M \to {\mathbb{R}}$ 是内积。二元组 $(M, g)$ 称为**黎曼流形**。
>
> 在局部坐标 $(U; x^1,\dots,x^n)$ 下记 $g_{ij} \coloneqq g(\partial_{x^i}, \partial_{x^j})$，则 $g = g_{ij}\,\mathrm{d} x^i \otimes \mathrm{d} x^j$（常简写为 $g_{ij}\,\mathrm{d} x^i \mathrm{d} x^j$），对称矩阵 $(g_{ij})$ 处处正定，其逆矩阵记为 $(g^{ij})$。切向量长度记为 $|v|_g \coloneqq g_p(v,v)^{1/2}$，分段光滑曲线 $\gamma : [a,b] \to M$ 的弧长为 $\operatorname{Length}(\gamma) \coloneqq \int_a^b |\dot\gamma(t)|_g\,\mathrm{d} t$。若微分同胚 $\varphi : (M_1, g_1) \to (M_2, g_2)$ 满足 $\varphi^* g_2 = g_1$，称 $\varphi$ 为**等距同构**。

光滑子流形 $S \subset (M, g)$ 自动通过包含映射 $i : S \hookrightarrow M$ 继承**诱导度规** $g_S \coloneqq i^* g$（例如圆球面 $S^n \subset {\mathbb{R}}^{n+1}$ 与嵌入环面 $T^2 \subset {\mathbb{R}}^3$）。更一般地，任何光滑流形均允许黎曼度规。

> [!IMPORTANT] 命题 4.2（黎曼度规的普遍存在性）
> 任意光滑流形 $M$ 上全体黎曼度规构成对称 $(0,2)$ 张量空间中的一个非空凸锥；特别地，$M$ 必存在黎曼度规。

**证明.** 取图卡覆盖 $\{(U_\alpha, \varphi_\alpha)\}$ 及从属于它的光滑单位分解 $\{\rho_\alpha\}$。在每张图卡 $U_\alpha$ 上用坐标 $x_\alpha = (x_\alpha^1,\dots,x_\alpha^n)$ 定义局部欧氏度规 $g_\alpha \coloneqq \sum_{i=1}^n \mathrm{d} x_\alpha^i \otimes \mathrm{d} x_\alpha^i$，再作全局拼合 $g \coloneqq \sum_\alpha \rho_\alpha g_\alpha$。由于和式局部有限，$g$ 光滑对称；对任意 $p \in M$ 与非零 $v \in T_p M$，存在 $\alpha$ 使 $\rho_\alpha(p) > 0$ 且其余 $\rho_\beta(p) \ge 0$，故 $g_p(v,v) = \sum_\beta \rho_\beta(p) g_{\beta,p}(v,v) > 0$。正线性组合保持对称正定性，故全体度规组成凸锥。 $\blacksquare$

> [!NOTE] 定义 4.3（音乐同构与梯度）
> 黎曼度规 $g$ 诱导互逆的向量丛同构——**降指标**（flat）$\flat : TM \xrightarrow{\sim} T^*M$ 与**升指标**（sharp）$\sharp : T^*M \xrightarrow{\sim} TM$：
>
> $$
> X^\flat(Y) \coloneqq g(X, Y), \qquad g(\alpha^\sharp, Y) \coloneqq \alpha(Y).
> $$
>
> 局部坐标下，$(X^\flat)_i = g_{ij} X^j$，$(\alpha^\sharp)^i = g^{ij}\alpha_j$。光滑函数 $f \in C^\infty(M)$ 的**梯度向量场**定义为 $\operatorname{grad} f \coloneqq (\mathrm{d} f)^\sharp$，即 $g(\operatorname{grad} f, Y) = Y(f)$。

为在任意光滑流形上对切向量场作方向微分，引入如下公理化结构。

> [!NOTE] 定义 4.4（仿射联络与张量协变导数）
> 流形 $M$ 切丛上的**仿射联络**（或协变导数）是一个 ${\mathbb{R}}$-双线性映射 $\nabla : {\mathfrak{X}}(M) \times {\mathfrak{X}}(M) \to {\mathfrak{X}}(M)$，$(X, Y) \mapsto \nabla_X Y$，满足对一切 $f \in C^\infty(M)$ 与 $X, Y \in {\mathfrak{X}}(M)$：
>
> 1. 关于求导方向 $C^\infty(M)$-线性：$\nabla_{f X} Y = f\,\nabla_X Y$；
> 2. 关于被微向量场满足 Leibniz 律：$\nabla_X(f Y) = X(f)\,Y + f\,\nabla_X Y$。

更一般地，对任意光滑向量丛 $E \to M$，线性联络是满足 $\nabla_X(fs) = X(f)s + f\nabla_X s$ 与 $\nabla_{fX} s = f\nabla_X s$ 的算子 $\nabla : \Gamma(E) \to \Omega^1(M; E)$。仿射联络 $\nabla$ 按 Leibniz 律与缩并相容性唯一延拓到所有 $(r,s)$-张量场：对函数置 $\nabla_X f = X(f)$；对 $1$-形式 $\alpha$ 置 $(\nabla_X \alpha)(Y) = X(\alpha(Y)) - \alpha(\nabla_X Y)$；对 $(0,2)$-张量 $S$ 有

$$
(\nabla_X S)(Y, Z) = X\bigl(S(Y, Z)\bigr) - S(\nabla_X Y, Z) - S(Y, \nabla_X Z). \tag{4.1}
$$

由公理 (1) 与鼓包函数论证可知，$(\nabla_X Y)_p$ 仅依赖 $X_p$ 的点值与 $Y$ 在 $p$ 任意小邻域内的取值。因此联络在图卡中完全由一组系数函数确定。

> [!IMPORTANT] 命题 4.5（Christoffel 符号与非张量变换律）
> 在局部图卡 $(U; x^1,\dots,x^n)$ 中，记 $\partial_i \coloneqq \partial_{x^i}$，定义**Christoffel 符号** $\Gamma^k_{ij} \in C^\infty(U)$ 为
>
> $$
> \nabla_{\partial_i} \partial_j = \Gamma^k_{ij}\,\partial_k \quad (\text{采用 Einstein 求和约定}).
> $$
>
> 对 $X = X^i\partial_i$ 与 $Y = Y^j\partial_j$，有 $(\nabla_X Y)^k = X^i\bigl(\partial_i Y^k + \Gamma^k_{ij} Y^j\bigr)$。在坐标变换 $x \mapsto \tilde x$ 下，Christoffel 符号按如下**非张量**法则变换：
>
> $$
> \tilde\Gamma^c_{ab}
>   = \frac{\partial \tilde x^c}{\partial x^k}
>     \frac{\partial x^i}{\partial \tilde x^a}
>     \frac{\partial x^j}{\partial \tilde x^b}\,\Gamma^k_{ij}
>   + \frac{\partial \tilde x^c}{\partial x^k}
>     \frac{\partial^2 x^k}{\partial \tilde x^a \partial \tilde x^b}. \tag{4.2}
> $$

**证明.** 记 $\tilde\partial_a \coloneqq \partial_{\tilde x^a} = \frac{\partial x^i}{\partial \tilde x^a}\partial_i$。利用定义 4.4 的两条公理展开 $\nabla_{\tilde\partial_a}\tilde\partial_b$：

$$
\begin{aligned}
\nabla_{\tilde\partial_a}\tilde\partial_b
  &= \frac{\partial x^i}{\partial \tilde x^a}\,
     \nabla_{\partial_i}\!\Bigl(\frac{\partial x^j}{\partial \tilde x^b}\partial_j\Bigr) \\
  &= \frac{\partial x^i}{\partial \tilde x^a}\frac{\partial x^j}{\partial \tilde x^b}\,\Gamma^k_{ij}\partial_k
     + \frac{\partial}{\partial \tilde x^a}\!\Bigl(\frac{\partial x^k}{\partial \tilde x^b}\Bigr)\partial_k.
\end{aligned}
$$

再将 $\partial_k = \frac{\partial \tilde x^c}{\partial x^k}\tilde\partial_c$ 代入，比较 $\tilde\partial_c$ 系数即得式 (4.2)。 $\blacksquare$

> [!WARNING] 联络不是张量，但两个联络之差是张量
> 式 (4.2) 右端多出含二阶偏导数的非齐次项 $\frac{\partial \tilde x^c}{\partial x^k}\frac{\partial^2 x^k}{\partial \tilde x^a\partial \tilde x^b}$，因此 Christoffel 符号本身**不是** $(1,2)$-张量。不可仅凭某套坐标中 $\Gamma^k_{ij} \neq 0$ 断定空间弯曲（例如平坦欧氏平面 ${\mathbb{R}}^2$ 的极坐标 $(r,\theta)$ 有 $\Gamma^r_{\theta\theta} = -r \neq 0$），也不可凭一点处 $\Gamma^k_{ij}(p) = 0$ 断定空间平坦（第 4.3 节法坐标将在任意弯曲流形的单点处令全部 $\Gamma^k_{ij}(p) = 0$）。
>
> 然而，若 $\nabla^0, \nabla^1$ 为同一流形上的两个仿射联络，它们的差 $A(X,Y) \coloneqq \nabla^1_X Y - \nabla^0_X Y$ 中非齐次项完全相消，且直接验算得 $A(fX,Y) = fA(X,Y)$ 与 $A(X,fY) = fA(X,Y)$，故 $A \in \Omega^1(M; \operatorname{End}(TM))$ 是合法的 $(1,2)$-张量场。于是全体仿射联络空间 $\mathcal{A}(TM)$ 构成以 $\Omega^1(M; \operatorname{End}(TM))$ 为模型线性空间的**仿射空间**（用单位分解粘合局部平凡联络即证其非空）。

在全部仿射联络中，由两个天然几何条件可唯一筛选出黎曼流形的典范联络。

> [!NOTE] 定义 4.6（挠率张量与度规相容性）
> 仿射联络 $\nabla$ 的**挠率**定义为映射 $T : {\mathfrak{X}}(M) \times {\mathfrak{X}}(M) \to {\mathfrak{X}}(M)$，
>
> $$
> T(X, Y) \coloneqq \nabla_X Y - \nabla_Y X - [X, Y].
> $$
>
> 易验 $T(fX, Y) = f(\nabla_X Y) - \bigl(Y(f)X + f\nabla_Y X\bigr) - \bigl(f[X,Y] - Y(f)X\bigr) = fT(X,Y)$，结合反对称性知 $T$ 为 $(1,2)$-张量场，称为**挠率张量**。若 $T \equiv 0$，称 $\nabla$ 为**无挠（对称）联络**，在局部坐标中等价于 $\Gamma^k_{ij} = \Gamma^k_{ji}$。
>
> 若 $(M, g)$ 为黎曼流形，称 $\nabla$ 与度规 $g$**相容**，是指 $\nabla g \equiv 0$；由式 (4.1) 等价于对一切 $X, Y, Z \in {\mathfrak{X}}(M)$ 成立
>
> $$
> X\bigl(g(Y, Z)\bigr) = g(\nabla_X Y, Z) + g(Y, \nabla_X Z). \tag{4.3}
> $$

## 4.2 黎曼几何基本定理与 Cartan 活动标架

> [!IMPORTANT] 定理 4.7（黎曼几何基本定理）
> 任意黎曼流形 $(M, g)$ 上存在唯一的无挠且与度规 $g$ 相容的仿射联络 $\nabla$，称为**Levi-Civita 联络**。它由如下 **Koszul 公式**唯一刻画：对一切 $X, Y, Z \in {\mathfrak{X}}(M)$，
>
> $$
> \begin{gathered}
> 2g(\nabla_X Y, Z)
>   = X g(Y, Z) + Y g(Z, X) - Z g(X, Y) \\
>     + g([X, Y], Z) - g([Y, Z], X) + g([Z, X], Y).
> \end{gathered} \tag{4.4}
> $$
>
> 在局部图卡 $(U; x^1,\dots,x^n)$ 中，其 Christoffel 符号为
>
> $$
> \Gamma^k_{ij} = \frac{1}{2} g^{k\ell}
>   \bigl(\partial_i g_{j\ell} + \partial_j g_{i\ell} - \partial_\ell g_{ij}\bigr). \tag{4.5}
> $$

**证明.** **唯一性**：设 $\nabla$ 无挠且与 $g$ 相容。将度规相容式 (4.3) 轮换三次，取前两式之和减去第三式：

$$
\begin{aligned}
&X g(Y, Z) + Y g(Z, X) - Z g(X, Y) \\
  &\quad= g(\nabla_X Y + \nabla_Y X, Z)
        + g(\nabla_X Z - \nabla_Z X, Y)
        + g(\nabla_Y Z - \nabla_Z Y, X).
\end{aligned}
$$

代入无挠条件 $\nabla_Y X = \nabla_X Y - [X,Y]$、$\nabla_X Z - \nabla_Z X = [X,Z]$ 与 $\nabla_Y Z - \nabla_Z Y = [Y,Z]$，得

$$
\text{右端} = 2g(\nabla_X Y, Z) - g([X, Y], Z) + g([X, Z], Y) + g([Y, Z], X).
$$

移项并利用 $-[X, Z] = [Z, X]$，立得 Koszul 公式 (4.4)。因 $g$ 非退化，式 (4.4) 唯一确定 $\nabla_X Y$。

**存在性**：记式 (4.4) 右端为 $K(X, Y, Z)$。先证对固定 $X, Y$，$Z \mapsto K(X, Y, Z)$ 为 $C^\infty(M)$-线性：将 $Z$ 换为 $h Z$（$h \in C^\infty(M)$），各导数项与 Lie 括号项展开后多出的 $h$ 导数部分为

$$
(Xh)g(Y,Z) + (Yh)g(Z,X) - (Yh)g(Z,X) - (Xh)g(Y,Z) = 0,
$$

故 $K(X, Y, hZ) = h\,K(X, Y, Z)$。由度规非退化（音乐同构 $\sharp$），存在唯一向量场 $\nabla_X Y \in {\mathfrak{X}}(M)$ 满足 $2g(\nabla_X Y, Z) = K(X, Y, Z)$。再逐条检验仿射联络公理及无挠、保度规条件：

- $X \mapsto fX$ 时，多出项为 $(Yf)g(Z,X) - (Zf)g(X,Y) - (Yf)g(X,Z) + (Zf)g(X,Y) = 0$，故 $\nabla_{fX}Y = f\nabla_X Y$。
- $Y \mapsto fY$ 时，多出项为 $(Xf)g(Y,Z) - (Zf)g(X,Y) + (Xf)g(Y,Z) + (Zf)g(Y,X) = 2(Xf)g(Y,Z)$，故 $\nabla_X(fY) = (Xf)Y + f\nabla_X Y$。
- 无挠性：交换 $X, Y$ 相减，$K(X,Y,Z) - K(Y,X,Z)$ 中度规导数项两两消去，仅余 $2g([X,Y], Z)$，故 $\nabla_X Y - \nabla_Y X = [X, Y]$。
- 度规相容性：计算 $K(X,Y,Z) + K(X,Z,Y)$，全部 Lie 括号项成对抵消，度规导数项仅余 $2X g(Y,Z)$，故 $X g(Y,Z) = g(\nabla_X Y, Z) + g(Y, \nabla_X Z)$。

最后在图卡中取 $X = \partial_i, Y = \partial_j, Z = \partial_\ell$，因坐标基 Lie 括号全为零，式 (4.4) 给出 $2 g_{m\ell}\Gamma^m_{ij} = \partial_i g_{j\ell} + \partial_j g_{i\ell} - \partial_\ell g_{ij}$，左乘 $g^{k\ell}$ 即得式 (4.5)。 $\blacksquare$

利用局部坐标计算高维流形的 Christoffel 符号和曲率往往较为繁琐。若改用局部标准正交基并将联络写成矩阵值 $1$-形式，即可将第 3 章的外微积分方法引入黎曼几何。

设 $\{e_1,\dots,e_n\}$ 是 $(M, g)$ 在开集 $U$ 上的局部**标准正交活动标架**（即 $g(e_i, e_j) = \delta_{ij}$），$\{\theta^1,\dots,\theta^n\} \subset \Omega^1(U)$ 为其对偶**余标架**（即 $\theta^i(e_j) = \delta^i_j$），此时度规在 $U$ 上简洁地写成 $g = \sum_{i=1}^n \theta^i \otimes \theta^i$。定义联络 $1$-形式矩阵 $\omega = (\omega^i{}_j) \in \Omega^1(U; {\mathfrak{gl}}(n,{\mathbb{R}}))$ 为

$$
\nabla_X e_j = \sum_{i=1}^n \omega^i{}_j(X)\,e_i \qquad (X \in {\mathfrak{X}}(U)). \tag{4.6}
$$

由此对任意截面 $Y = \sum_j Y^j e_j$，协变导数写作矩阵形式 $\nabla Y = (\mathrm{d} Y^i + \omega^i{}_j Y^j) \otimes e_i$。再回忆仿射联络 $\nabla$ 的**曲率算子**（采用统一正曲率约定）：

$$
R(X, Y)Z \coloneqq \nabla_X \nabla_Y Z - \nabla_Y \nabla_X Z - \nabla_{[X, Y]} Z. \tag{4.7}
$$

> [!IMPORTANT] 定理 4.8（Cartan 活动标架结构方程）
> 设 $\{e_i\}$ 为 $(M, g)$ 上的局部标准正交活动标架，$\{\theta^i\}$ 为对偶余标架，$\omega = (\omega^i{}_j)$ 为 Levi-Civita 联络的联络 $1$-形式矩阵。则：
>
> 1. **反对称性（度规相容）**：$\omega^i{}_j + \omega^j{}_i = 0$，即 $\omega \in \Omega^1(U; {\mathfrak{so}}(n))$；
> 2. **Cartan 第一结构方程（无挠性）**：
>
> $$
> \mathrm{d}\theta^i + \sum_{j=1}^n \omega^i{}_j \wedge \theta^j = 0 \qquad (1 \le i \le n). \tag{4.8}
> $$
>
>   而且满足 (1) 与 (2) 的 $1$-形式矩阵 $(\omega^i{}_j)$ 唯一存在；
> 3. **Cartan 第二结构方程（曲率 $2$-形式）**：定义曲率 $2$-形式矩阵 $\Omega = (\Omega^i{}_j) \in \Omega^2(U; {\mathfrak{so}}(n))$ 使得 $R(X, Y)e_j = \sum_{i=1}^n \Omega^i{}_j(X, Y)\,e_i$，则
>
> $$
> \Omega^i{}_j = \mathrm{d}\omega^i{}_j + \sum_{k=1}^n \omega^i{}_k \wedge \omega^k{}_j,
>     \quad \text{即 } \Omega = \mathrm{d}\omega + \omega \wedge \omega. \tag{4.9}
> $$
>
>   在标架规范变换 $e'_j = \sum_i e_i h^i{}_j$（$h : U \to \mathrm{O}(n)$）下，联络与曲率按 $\tilde\omega = h^{-1}\omega h + h^{-1}\mathrm{d} h$ 与 $\tilde\Omega = h^{-1}\Omega h$ 变换。

**证明.** (1) 由度规相容与 $g(e_j, e_k) = \delta_{jk}$ 为常数，对任意 $X$ 有 $0 = X g(e_j, e_k) = g(\nabla_X e_j, e_k) + g(e_j, \nabla_X e_k) = \omega^k{}_j(X) + \omega^j{}_k(X)$。

(2) 对任意向量场 $X, Y \in {\mathfrak{X}}(U)$，展开 $Y = \sum_j \theta^j(Y) e_j$ 得 $\theta^i(\nabla_X Y) = X(\theta^i(Y)) + \sum_j \omega^i{}_j(X)\theta^j(Y)$。结合第 3.1 节中 $1$-形式外微分公式与外积无 $\frac{1}{2}$ 约定，有

$$
\begin{aligned}
\Bigl(\mathrm{d}\theta^i + \sum_j \omega^i{}_j \wedge \theta^j\Bigr)(X, Y)
  &= X(\theta^i(Y)) - Y(\theta^i(X)) - \theta^i([X, Y]) \\
  &\quad + \sum_j \bigl(\omega^i{}_j(X)\theta^j(Y) - \omega^i{}_j(Y)\theta^j(X)\bigr) \\
  &= \theta^i\bigl(\nabla_X Y - \nabla_Y X - [X, Y]\bigr) = \theta^i(T(X, Y)).
\end{aligned}
$$

故无挠条件 $T = 0$ 逐点等价于第一结构方程 (4.8)。唯一性既可由定理 4.7 直接得出，也可代数证明：若两反对称阵 $\omega, \hat\omega$ 均满足 (4.8)，记差 $\eta^i{}_j = \hat\omega^i{}_j - \omega^i{}_j = A^i_{jk}\theta^k$，则 $A^i_{jk} = -A^j_{ik}$（反对称）且 $A^i_{jk} = A^i_{kj}$（因 $\eta^i{}_j \wedge \theta^j = 0$），从而 $A^i_{jk} = A^i_{kj} = -A^k_{ij} = -A^k_{ji} = A^j_{ki} = A^j_{ik} = -A^i_{jk} \implies A^i_{jk} = 0$。

(3) 由定义直接计算 $R(X, Y)e_j$：

$$
\begin{aligned}
\nabla_X(\nabla_Y e_j) &= \nabla_X\Bigl(\sum_k \omega^k{}_j(Y)e_k\Bigr) \\
  &= \sum_i X\bigl(\omega^i{}_j(Y)\bigr)e_i + \sum_{i,k} \omega^i{}_k(X)\omega^k{}_j(Y)e_i.
\end{aligned}
$$

减去 $(X \leftrightarrow Y)$ 及 $\nabla_{[X,Y]} e_j = \sum_i \omega^i{}_j([X,Y])e_i$，对照第 3.1 节的 $1$-形式外微分与外积公式，即得

$$
R(X, Y)e_j = \sum_i \Bigl(\mathrm{d}\omega^i{}_j + \sum_k \omega^i{}_k \wedge \omega^k{}_j\Bigr)(X, Y)\,e_i,
$$

证得 (4.9)。最后对新标架 $e' = e h$，按列矩阵形式 $\nabla(e h) = (\nabla e)h + e\,\mathrm{d} h = e(\omega h + \mathrm{d} h) = e'(h^{-1}\omega h + h^{-1}\mathrm{d} h)$ 得 $\tilde\omega = h^{-1}\omega h + h^{-1}\mathrm{d} h$；再代入第二结构方程并利用 $\mathrm{d}(h^{-1}) = -h^{-1}(\mathrm{d} h)h^{-1}$ 展开即得 $\tilde\Omega = h^{-1}\Omega h$。 $\blacksquare$

对于二维定向曲面（$n=2$），反对称曲率矩阵只有一个独立分量 $\Omega^1{}_2 = K\,\theta^1 \wedge \theta^2$，其中 $K = \Omega^1{}_2(e_1, e_2) = g(R(e_1, e_2)e_2, e_1)$ 正是曲面的**Gauss 曲率**（截面曲率）。

#### 例 4.9（单位球面 $S^2$ 与双曲半平面 ${\mathbb{H}}^2$ 的活动标架计算）

**(1) 单位球面 $S^2$**：在球坐标（余纬 $\varphi \in (0,\pi)$、经度 $\psi \in (0,2\pi)$）下，圆度规为 $g = \mathrm{d}\varphi^2 + \sin^2\varphi\,\mathrm{d}\psi^2$。取标准正交余标架

$$
\theta^1 = \mathrm{d}\varphi, \qquad \theta^2 = \sin\varphi\,\mathrm{d}\psi.
$$

外微分得 $\mathrm{d}\theta^1 = 0$ 与 $\mathrm{d}\theta^2 = \cos\varphi\,\mathrm{d}\varphi \wedge \mathrm{d}\psi$。由反对称性与第一结构方程 $\mathrm{d}\theta^1 + \omega^1{}_2 \wedge \theta^2 = 0$、$\mathrm{d}\theta^2 - \omega^1{}_2 \wedge \theta^1 = 0$，立刻唯一解出

$$
\omega^1{}_2 = -\cos\varphi\,\mathrm{d}\psi, \qquad \omega^2{}_1 = \cos\varphi\,\mathrm{d}\psi.
$$

（检验：$(-\cos\varphi\,\mathrm{d}\psi)\wedge(\sin\varphi\,\mathrm{d}\psi)=0$，且 $\cos\varphi\,\mathrm{d}\varphi\wedge\mathrm{d}\psi - (-\cos\varphi\,\mathrm{d}\psi)\wedge\mathrm{d}\varphi = 0$。）再由第二结构方程（二维中 $\omega\wedge\omega$ 对角元相消）：

$$
\Omega^1{}_2 = \mathrm{d}\omega^1{}_2 = \sin\varphi\,\mathrm{d}\varphi \wedge \mathrm{d}\psi = +\theta^1 \wedge \theta^2,
$$

故 $S^2$ 具有常 Gauss 曲率 $K \equiv +1$。

**(2) 双曲上半平面 ${\mathbb{H}}^2$**：在 ${\mathbb{H}}^2 = \{(x,y) \in {\mathbb{R}}^2 : y > 0\}$ 上配备 Poincaré 度规 $g = \frac{\mathrm{d} x^2 + \mathrm{d} y^2}{y^2}$，取正交余标架 $\theta^1 = \frac{\mathrm{d} x}{y}$、$\theta^2 = \frac{\mathrm{d} y}{y}$。算得 $\mathrm{d}\theta^1 = -\frac{\mathrm{d} y\wedge\mathrm{d} x}{y^2} = \theta^1 \wedge \theta^2$ 与 $\mathrm{d}\theta^2 = 0$。第一结构方程唯一解出 $\omega^1{}_2 = -\theta^1 = -\frac{\mathrm{d} x}{y}$。于是

$$
\Omega^1{}_2 = \mathrm{d}\omega^1{}_2 = -\mathrm{d}\theta^1 = -\theta^1 \wedge \theta^2,
$$

立得 ${\mathbb{H}}^2$ 具有常 Gauss 曲率 $K \equiv -1$。

在一般 $n$ 维黎曼流形 $(M, g)$ 上，对任意标准正交切向量 $X, Y \in T_p M$，其张成二维平面的**截面曲率**为 $K(X, Y) \coloneqq g(R(X, Y)Y, X)$（更系统的代数对称性、Ricci 曲率 $\operatorname{Ric}(X, Y) = \sum_{i=1}^n g(R(e_i, X)Y, e_i)$ 与标量曲率 $\operatorname{Scal} = \operatorname{tr}_g \operatorname{Ric}$ 将在第 5 章展开）。作为 Koszul 公式的直接应用，下面建立在商空间与纤维丛几何中关键的黎曼淹没曲率公式与曲率的共形分解。

> [!NOTE] 定义 4.10（黎曼淹没与 O'Neill 积分张量）
> 设 $\pi : (M, g_M) \to (B, g_B)$ 为黎曼流形之间的光滑满淹没。对每点 $p \in M$，令**垂直空间** $\mathcal{V}_p \coloneqq \ker(\mathrm{d}\pi_p)$（切于纤维 $\pi^{-1}(\pi(p))$）及**水平空间** $\mathcal{H}_p \coloneqq \mathcal{V}_p^\perp$，并记切向量的垂直、水平投影为 $(\cdot)^v$ 与 $(\cdot)^h$。若对每点 $p \in M$，限制映射 $\mathrm{d}\pi_p|_{\mathcal{H}_p} : (\mathcal{H}_p, g_M) \to (T_{\pi(p)} B, g_B)$ 均为线性等距同构，称 $\pi$ 为**黎曼淹没**（Riemannian submersion）。底流形上每个向量场 $X \in {\mathfrak{X}}(B)$ 存在唯一的**基本水平提升** $\tilde X \in \Gamma(\mathcal{H})$ 使 $\mathrm{d}\pi(\tilde X) = X$。定义 **O'Neill 积分张量** $A$ 与纤维形状张量 $T$：
>
> $$
> A_E F \coloneqq (\nabla^M_{E^h} F^h)^v + (\nabla^M_{E^h} F^v)^h,
>   \qquad
>   T_E F \coloneqq (\nabla^M_{E^v} F^v)^h + (\nabla^M_{E^v} F^h)^v.
> $$

注意 $T \equiv 0$ 等价于每根纤维均为全测地子流形，而 $A \equiv 0$ 等价于水平分布 $\mathcal{H}$ 对合；当且仅当 $A \equiv 0$ 且 $T \equiv 0$ 同时成立时，$(M, g_M)$ 局部等距于黎曼乘积。

> [!IMPORTANT] 定理 4.11（O'Neill 黎曼淹没曲率公式）
> 设 $\pi : (M, g_M) \to (B, g_B)$ 为黎曼淹没，$X, Y \in {\mathfrak{X}}(B)$ 为局部标准正交向量场，$\tilde X, \tilde Y$ 为其基本水平提升。则：
>
> 1. 联络分解：$(\nabla^M_{\tilde X}\tilde Y)^h = \widetilde{\nabla^B_X Y}$，且 $A_{\tilde X}\tilde Y = (\nabla^M_{\tilde X}\tilde Y)^v = \frac{1}{2}[\tilde X, \tilde Y]^v$；
> 2. **水平截面曲率公式**（淹没不降曲率）：
>
> $$
> K_B(X, Y)
>     = K_M(\tilde X, \tilde Y) + \frac{3}{4}\bigl|[\tilde X, \tilde Y]^v\bigr|^2_{g_M}
>     = K_M(\tilde X, \tilde Y) + 3|A_{\tilde X}\tilde Y|^2_{g_M}; \tag{4.10}
> $$
> 3. 若纤维全测地（$T \equiv 0$），则对任意单位水平向量 $\tilde X$ 与单位垂直向量 $V$，混合截面曲率为
>
> $$
> K_M(\tilde X, V) = |A_{\tilde X} V|^2_{g_M} \ge 0. \tag{4.11}
> $$

**证明.** (1) 设 $V \in \Gamma(\mathcal{V})$ 为垂直向量场。因 $\tilde X, \tilde Y$ 与 $X, Y$ 是 $\pi$-相关的，而 $V$ 与 $0$ 是 $\pi$-相关的，由第 2.1 节关于相关向量场括号的自然性知 $[\tilde X, V]$ 与 $[\tilde Y, V]$ 均垂直，且 $[\tilde X, \tilde Y]^h = \widetilde{[X, Y]}$。又 $g_M(\tilde X, \tilde Y) = g_B(X, Y)\circ\pi$ 沿纤维常值，故 $V g_M(\tilde X, \tilde Y) = 0$。代入 Koszul 公式 (4.4) 计算 $2g_M(\nabla^M_{\tilde X}\tilde Y, V)$，所有度规导数项与含 $V$ 的括号内积皆消去，仅余 $g_M([\tilde X, \tilde Y], V)$，故 $(\nabla^M_{\tilde X}\tilde Y)^v = \frac{1}{2}[\tilde X, \tilde Y]^v$。类似地，取任意基本水平提升 $\tilde Z$ 代入 Koszul 公式，每项均与底流形 $B$ 上的 Koszul 项逐点重合，立得 $(\nabla^M_{\tilde X}\tilde Y)^h = \widetilde{\nabla^B_X Y}$。

(2) 由 (1)，$\nabla^M_{\tilde Y}\tilde Y = \widetilde{\nabla^B_Y Y}$ 纯水平，且 $\nabla^M_{\tilde X}\tilde Y = \widetilde{\nabla^B_X Y} + A_{\tilde X}\tilde Y$。直接展开 $K_M(\tilde X, \tilde Y) = g_M(R^M(\tilde X, \tilde Y)\tilde Y, \tilde X)$ 的三项：

- $g_M(\nabla^M_{\tilde X}\nabla^M_{\tilde Y}\tilde Y, \tilde X) = g_B(\nabla^B_X\nabla^B_Y Y, X)$；
- 由 $g_M(A_{\tilde X}\tilde Y, \tilde X) = 0$ 及 $A_{\tilde Y}\tilde X = -A_{\tilde X}\tilde Y$，有
  
$$
\begin{aligned}
-g_M(\nabla^M_{\tilde Y}\nabla^M_{\tilde X}\tilde Y, \tilde X)
    &= -g_B(\nabla^B_Y\nabla^B_X Y, X) + g_M(A_{\tilde X}\tilde Y, \nabla^M_{\tilde Y}\tilde X) \\
    &= -g_B(\nabla^B_Y\nabla^B_X Y, X) - |A_{\tilde X}\tilde Y|^2_{g_M};
\end{aligned}
$$
- 记 $W \coloneqq [\tilde X, \tilde Y]^v = 2 A_{\tilde X}\tilde Y$。因 $[W, \tilde Y] \in \mathcal{V}$ 与 $\tilde X$ 正交，无挠性给出 $g_M(\nabla^M_W \tilde Y, \tilde X) = g_M(\nabla^M_{\tilde Y} W, \tilde X) = -g_M(W, \nabla^M_{\tilde Y}\tilde X) = +2|A_{\tilde X}\tilde Y|^2_{g_M}$，从而
  
$$
-g_M(\nabla^M_{[\tilde X,\tilde Y]}\tilde Y, \tilde X)
    = -g_B(\nabla^B_{[X,Y]} Y, X) - 2|A_{\tilde X}\tilde Y|^2_{g_M}.
$$

三项相加得 $K_M(\tilde X, \tilde Y) = K_B(X, Y) - 3|A_{\tilde X}\tilde Y|^2_{g_M}$，即式 (4.10)。

(3) 当 $T \equiv 0$ 时，$\nabla^M_V V$ 垂直，且由 $[\tilde X, V]\in\mathcal{V}$ 有 $\nabla^M_V \tilde X = (\nabla^M_{\tilde X} V)^h = A_{\tilde X} V$（纯水平），同时 $g_M(A_{\tilde X} V, \tilde X) = -g_M(V, A_{\tilde X}\tilde X) = 0$。在 $K_M(\tilde X, V) = g_M(R^M(\tilde X, V)V, \tilde X)$ 中，首项 $g_M(\nabla^M_{\tilde X}\nabla^M_V V, \tilde X) = -g_M(\nabla^M_V V, A_{\tilde X}\tilde X) = 0$，末项因 $[\tilde X, V]\in\mathcal{V}$ 及 $T=0$ 亦为零，仅余中项

$$
-g_M\bigl(\nabla^M_V(A_{\tilde X} V + (\nabla^M_{\tilde X} V)^v), \tilde X\bigr)
  = g_M(A_{\tilde X} V, \nabla^M_V \tilde X) = |A_{\tilde X} V|^2_{g_M},
$$

即得式 (4.11)。 $\blacksquare$

#### 例 4.12（Berger 球面的截面曲率计算）

考虑 Hopf 纤维化 $\pi : S^3 \to S^2(\frac{1}{2})$（单位圆球 $S^3$ 到半径 $\frac{1}{2}$、常曲率 $4$ 的二维球面的黎曼淹没），将标准圆度规分解为 $g_1 = g_{\mathrm{vert}} + g_{\mathrm{horiz}}$，定义单参数 **Berger 球面度规** $g_\varepsilon \coloneqq \varepsilon^2 g_{\mathrm{vert}} + g_{\mathrm{horiz}}$（$\varepsilon > 0$）。对每个 $\varepsilon > 0$，$\pi : (S^3, g_\varepsilon) \to S^2(\frac{1}{2})$ 仍是具有全测地 $S^1$-纤维的黎曼淹没。取 $\varepsilon = 1$ 代入式 (4.10)（$K_B = 4, K_{g_1} = 1$）得 $|[\tilde X, \tilde Y]^v|_{g_1}^2 = 4$。垂直度规缩放 $\varepsilon^2$ 倍后，$|[\tilde X, \tilde Y]^v|_{g_\varepsilon}^2 = 4\varepsilon^2$，代入式 (4.10) 立得水平截面曲率

$$
K_{g_\varepsilon}(\tilde X, \tilde Y) = 4 - \frac{3}{4}(4\varepsilon^2) = 4 - 3\varepsilon^2.
$$

对单位垂直向量 $V_\varepsilon = \varepsilon^{-1} V_1$，由 $g_\varepsilon(A_{\tilde X} V_\varepsilon, \tilde Y) = -g_\varepsilon(V_\varepsilon, \frac{1}{2}[\tilde X, \tilde Y]^v) = -\varepsilon\, g_1(V_1, \frac{1}{2}[\tilde X, \tilde Y]^v)$ 知 $|A_{\tilde X} V_\varepsilon|_{g_\varepsilon} = \varepsilon$，故式 (4.11) 给出混合截面曲率 $K_{g_\varepsilon}(\tilde X, V_\varepsilon) = \varepsilon^2$。当 $\varepsilon \to 0^+$ 时，截面曲率一致落于 $[0, 4]$，这将在第 7 章构成有界曲率下流形塌缩的核心典范。

进一步，在共形变换 $\tilde g = e^{2u} g$ 下，曲率张量如何拆解为纯共形不变量与迹部分？引入对称 $(0,2)$-张量 $h, k$ 的**Kulkarni–Nomizu 积**：

$$
\begin{gathered}
(h \odot k)(X,Y,Z,W) \coloneqq h(X,Z)k(Y,W) + h(Y,W)k(X,Z) \\
  - h(X,W)k(Y,Z) - h(Y,Z)k(X,W).
\end{gathered}
$$

记 $(0,4)$-曲率张量为 $R(X,Y,Z,W) \coloneqq g(R(X,Y)W, Z)$（从而 $K(e_1,e_2) = R(e_1,e_2,e_1,e_2)$），以及无迹 Ricci 张量 $\operatorname{Ric}_0 \coloneqq \operatorname{Ric} - \frac{\operatorname{Scal}}{n}g$。

> [!IMPORTANT] 定理 4.13（曲率张量的共形分解与 Weyl 曲率张量）
> 设 $(M^n, g)$ 为 $n \ge 3$ 维黎曼流形。则 $(0,4)$-曲率张量具有关于 $\mathrm{O}(n)$-作用正交不可约的**共形分解**（记作 $R = W \oplus \operatorname{Ric}_0 \oplus \operatorname{Scal}$）：
>
> $$
> R = W + \frac{1}{n - 2}\,\operatorname{Ric}_0 \odot g
>       + \frac{\operatorname{Scal}}{2n(n - 1)}\, g \odot g, \tag{4.12}
> $$
>
> 等价地写作 $R = W + P \odot g$，其中 $P \coloneqq \frac{1}{n-2}\bigl(\operatorname{Ric} - \frac{\operatorname{Scal}}{2(n-1)}g\bigr)$ 称为**Schouten 张量**，余项 $W$ 称为**Weyl 曲率张量**（Weyl curvature tensor）。该分解满足：
>
> 1. $W$ 具有与 $R$ 相同的代数对称性且一切缩并迹全为零；
> 2. **共形不变性**：在共形变换 $\tilde g = e^{2u} g$ 下，$(1,3)$-型 Weyl 张量严格不变（$\tilde W^\ell{}_{kij} = W^\ell{}_{kij}$，相应 $(0,4)$-型满足 $\tilde W = e^{2u} W$）；
> 3. **Weyl–Schouten 局部共形平坦定理**：当 $n = 3$ 时恒有 $W \equiv 0$，$(M^3, g)$ 局部共形平坦当且仅当 **Cotton 张量** $C_{ijk} \coloneqq \nabla_k P_{ij} - \nabla_j P_{ik} \equiv 0$；当 $n \ge 4$ 时，$(M^n, g)$ 局部共形平坦（每点邻域存在光滑函数 $u$ 使 $e^{2u} g$ 平坦）当且仅当 $W \equiv 0$。

利用直接缩并 $\sum_{i=1}^n (h\odot g)(e_i, X, e_i, Z) = (n-2)h(X,Z) + (\operatorname{tr}_g h)g(X,Z)$ 立可验证式 (4.12) 右端后两项之迹恰好还原 $\operatorname{Ric}_0 + \frac{\operatorname{Scal}}{n}g = \operatorname{Ric}$，从而 $W$ 无迹。特别当 $n=4$ 且流形定向时，Hodge 星算子将 $W$ 进一步分裂为自对偶与反自对偶分量 $W = W^+ \oplus W^-$，构成四维几何与广义相对论中自由引力潮汐场的纯共形核心。

> [!NOTE] 联络的三重视角：Christoffel、Koszul 与规范场前奏
> 同一几何对象 Levi-Civita 联络在本节呈现三重互补面貌：(1) **局部坐标层**用 $\Gamma^k_{ij}$ 显式编码二阶测地 ODE，便于数值积分；(2) **无坐标公理层**用 Koszul 公式脱离任何坐标与标架选择，使全局证明简洁透明；(3) **活动标架层**将联络写成 ${\mathfrak{so}}(n)$-值 $1$-形式 $\omega$，将曲率写成 $\Omega = \mathrm{d}\omega + \omega\wedge\omega$（即 $\mathrm{d}\omega + \frac{1}{2}[\omega,\omega]$），并揭示其非齐次规范变换律 $\tilde\omega = h^{-1}\omega h + h^{-1}\mathrm{d} h$ 与曲率的齐次协变变换律 $\tilde\Omega = h^{-1}\Omega h$。这正是第 15 章主丛 Ehresmann 联络与 Yang–Mills 场强 $F = \mathrm{d} A + \frac{1}{2}[A,A]$ 的黎曼原型。

## 4.3 测地线方程、沿曲线平行移动与完整群

给定光滑曲线 $\gamma : I \to M$（$I \subset {\mathbb{R}}$ 为区间），沿 $\gamma$ 的切向量场 $V$ 是指满足 $V(t) \in T_{\gamma(t)}M$ 的光滑映射 $V : I \to TM$（即拉回丛 $\gamma^*TM$ 的截面）。

> [!IMPORTANT] 命题 4.14（沿曲线协变导数与平行移动）
> Levi-Civita 联络 $\nabla$ 唯一诱导出沿曲线 $\gamma : I \to M$ 的**协变导数算子** $D_t = \nabla_{\dot\gamma(t)}$，在局部坐标中对 $V(t) = V^k(t)\partial_k|_{\gamma(t)}$ 表现为
>
> $$
> (D_t V)^k = \frac{\mathrm{d} V^k}{\mathrm{d} t} + \Gamma^k_{ij}(\gamma(t))\,\dot\gamma^i(t)\,V^j(t), \tag{4.13}
> $$
>
> 且满足度规相容律 $\frac{\mathrm{d}}{\mathrm{d} t} g(V(t), W(t)) = g(D_t V, W) + g(V, D_t W)$。
>
> 若 $D_t V \equiv 0$，称 $V$ 沿 $\gamma$**平行**。对任意光滑曲线 $\gamma : [a, b] \to M$ 与初值 $v_0 \in T_{\gamma(a)}M$，存在唯一的沿 $\gamma$ 平行的向量场 $V$ 满足 $V(a) = v_0$。由此定义的映射
>
> $$
> P_\gamma : T_{\gamma(a)} M \longrightarrow T_{\gamma(b)} M, \qquad v_0 \longmapsto V(b)
> $$
>
> 称为沿 $\gamma$ 的**平行移动**，它是线性等距同构。

**证明.** 将紧区间 $[a, b]$ 细分为有限段 $[t_m, t_{m+1}]$ 使每段 $\gamma([t_m, t_{m+1}])$ 落入单张图卡。在每段上，方程 $D_t V = 0$ 等价于线性齐次一阶常微分方程组 $\dot V^k + \Gamma^k_{ij}(\gamma(t))\dot\gamma^i(t) V^j = 0$。由线性 ODE 理论（卷二·第 14 章），解在整段 $[t_m, t_{m+1}]$ 上唯一存在且线性依赖于初值，逐段衔接即得 $[a, b]$ 上全局唯一的平行场 $V$。最后对任意两平行场 $V, W$，有 $\frac{\mathrm{d}}{\mathrm{d} t}g(V,W) = g(D_t V, W) + g(V, D_t W) = 0$，故 $g(P_\gamma v_0, P_\gamma w_0) = g(v_0, w_0)$，即 $P_\gamma$ 为线性等距同构。 $\blacksquare$

反之，协变导数亦可由平行移动作为无穷小极限恢复：对任意沿 $\gamma$ 的向量场 $V$，有 $(D_t V)(t_0) = \lim_{h \to 0}\frac{1}{h}\bigl(P_{\gamma|_{[t_0, t_0+h]}}^{-1}V(t_0+h) - V(t_0)\bigr)$。对分段光滑曲线，依次复合各光滑段的平行移动即得其平行移动。

> [!NOTE] 定义 4.15（测地线、指数映射与法坐标）
> 光滑曲线 $\gamma : I \to M$ 称为**测地线**，若其切向量场沿自身平行，即 $D_t \dot\gamma = 0$。在局部坐标下等价于二阶非线性 ODE 组：
>
> $$
> \ddot\gamma^k + \Gamma^k_{ij}(\gamma)\,\dot\gamma^i\,\dot\gamma^j = 0 \qquad (k = 1,\dots,n). \tag{4.14}
> $$

由 Picard–Lindelöf 定理，对任意 $(p, v) \in TM$ 存在唯一的极大测地线 $\gamma_{p,v}$ 满足 $\gamma_{p,v}(0) = p, \dot\gamma_{p,v}(0) = v$。因 $\frac{\mathrm{d}}{\mathrm{d} t}|\dot\gamma|_g^2 = 2g(D_t\dot\gamma, \dot\gamma) = 0$，测地线自动以**恒定速率**运行。利用齐次伸缩 $\gamma_{p, sv}(t) = \gamma_{p, v}(st)$，可在 $0 \in T_p M$ 的小邻域 $W$ 上定义**指数映射** $\exp_p : W \to M$，$\exp_p(v) \coloneqq \gamma_{p,v}(1)$。因 $\mathrm{d}(\exp_p)_0 = \mathrm{id}_{T_p M}$，由反函数定理，$\exp_p$ 将小球 $B_\varepsilon(0) \subset T_p M$ 微分同胚地映到 $p$ 的开邻域上。取 $T_p M$ 的标准正交基 $\{e_i\}$，定义**黎曼法坐标** $(x^1,\dots,x^n)$ 为 $q = \exp_p(x^i e_i)$。

> [!IMPORTANT] 命题 4.16（法坐标的一阶欧氏接触）
> 在点 $p \in M$ 的法坐标 $(x^1,\dots,x^n)$ 下，有 $g_{ij}(p) = \delta_{ij}$、$\Gamma^k_{ij}(p) = 0$ 以及 $\partial_\ell g_{ij}(p) = 0$（对一切 $i, j, k, \ell$）。

**证明.** 由 $\mathrm{d}(\exp_p)_0 = \mathrm{id}_{T_p M}$，在 $p$ 点处 $\partial_{x^i}|_p = e_i$ 标准正交，故 $g_{ij}(p) = \delta_{ij}$。对任意常向量 $(v^1,\dots,v^n) \in {\mathbb{R}}^n$，射线 $x^k(t) = t v^k$ 是测地线，代入式 (4.14) 在 $t=0$ 处得 $\Gamma^k_{ij}(p) v^i v^j = 0$。因 $\Gamma^k_{ij}(p)$ 关于 $(i,j)$ 对称，极化即得 $\Gamma^k_{ij}(p) = 0$。最后由度规相容 $\partial_\ell g_{ij} = g(\nabla_{\partial_\ell}\partial_i, \partial_j) + g(\partial_i, \nabla_{\partial_\ell}\partial_j) = g_{mj}\Gamma^m_{\ell i} + g_{im}\Gamma^m_{\ell j}$，在 $p$ 点处立得 $\partial_\ell g_{ij}(p) = 0$。 $\blacksquare$

注意法坐标虽能将度规一阶导数与全部 Christoffel 符号在单点消去，却无法一般地消去二阶导数——其不可消除的障碍恰是第 5 章将系统研究的黎曼曲率张量。

当曲线回到起点构成闭环时，平行移动不再必然是恒等映射，而记录了沿途累积的弯曲信息。

> [!NOTE] 定义 4.17（完整群与受限完整群）
> 设 $(M, g)$ 为连通黎曼流形，$p \in M$。定义在点 $p$ 处的**完整群**（holonomy group）为所有以 $p$ 为基点的分段光滑闭环 $\gamma : [0,1] \to M$（$\gamma(0) = \gamma(1) = p$）诱导的平行移动之集合：
>
> $$
> \operatorname{Hol}_p(M, g) \coloneqq \{P_\gamma \in \mathrm{O}(T_p M) : \gamma \text{ 为基点在 } p \text{ 的分段光滑闭环}\}.
> $$
>
> 仅限零伦闭环（可在 $M$ 中连续缩为常值点 $p$）所得子群记为 $\operatorname{Hol}^0_p(M, g)$，称为**受限完整群**。

> [!IMPORTANT] 命题 4.18（完整群的基本性质与完整原理）
> 设 $(M, g)$ 连通，$p, q \in M$。则：
>
> 1. $\operatorname{Hol}_p(M, g)$ 是正交群 $\mathrm{O}(T_p M)$ 的子群，$\operatorname{Hol}^0_p(M, g) \subset \mathrm{SO}(T_p M)$ 是其正规子群；
> 2. 沿连接 $p$ 到 $q$ 的曲线 $\delta$，有共轭同构 $\operatorname{Hol}_q(M, g) = P_\delta \circ \operatorname{Hol}_p(M, g) \circ P_\delta^{-1}$；
> 3. 沿用第 9 章基本群的道路拼接约定（$[\gamma_1][\gamma_2] = [\gamma_1 \cdot \gamma_2]$ 表示先沿 $\gamma_1$ 再沿 $\gamma_2$），将闭环同伦类 $[\gamma] \in \pi_1(M, p)$ 映到陪集 $P_\gamma^{-1} \operatorname{Hol}^0_p(M, g)$，诱导出满群同态 $\pi_1(M, p) \twoheadrightarrow \operatorname{Hol}_p(M, g) / \operatorname{Hol}^0_p(M, g)$；
> 4. （完整原理）$M$ 上整体平行的张量场（$\nabla S = 0$）与 $T_p M$ 上在 $\operatorname{Hol}_p(M, g)$ 作用下不变的代数张量一一对应。

**证明.** (1) 按道路拼接约定（$\gamma_1 \cdot \gamma_2$ 先沿 $\gamma_1$ 再沿 $\gamma_2$），平行移动满足 $P_{\gamma_1 \cdot \gamma_2} = P_{\gamma_2} \circ P_{\gamma_1}$，逆行闭环 $\gamma^{-1}(t) = \gamma(1-t)$ 对应 $P_\gamma^{-1}$，故 $\operatorname{Hol}_p$ 成群；对零伦闭环 $\gamma$，沿同伦缩点族 $\gamma_s$ 的平行移动 $P_{\gamma_s} \in \mathrm{O}(T_p M)$ 连续连接 $P_\gamma$ 与 $\mathrm{id}$，故 $\det P_\gamma = +1$ 且 $\operatorname{Hol}^0_p \subset \mathrm{SO}(T_p M)$；又对任意闭环 $\beta$ 与零伦闭环 $\gamma$，共轭闭环 $\beta^{-1} \cdot \gamma \cdot \beta$ 仍零伦且对应 $P_\beta \circ P_\gamma \circ P_\beta^{-1} \in \operatorname{Hol}^0_p$，故 $\operatorname{Hol}^0_p \trianglelefteq \operatorname{Hol}_p$。
(2) 若 $\gamma'$ 为 $q$ 处闭环，则 $\delta \cdot \gamma' \cdot \delta^{-1}$ 为 $p$ 处闭环，且 $P_{\delta \cdot \gamma' \cdot \delta^{-1}} = P_\delta^{-1} \circ P_{\gamma'} \circ P_\delta$（反之对 $p$ 处闭环 $\gamma$ 取 $\delta^{-1} \cdot \gamma \cdot \delta$ 即得双向包含）。
(3) 若 $\gamma_1 \simeq \gamma_2$（保基点同伦），则 $\gamma_1^{-1} \cdot \gamma_2$ 零伦，故 $P_{\gamma_2} P_{\gamma_1}^{-1} = P_{\gamma_1^{-1} \cdot \gamma_2} \in \operatorname{Hol}^0_p$，从而 $P_{\gamma_1}^{-1} \operatorname{Hol}^0_p = P_{\gamma_2}^{-1} \operatorname{Hol}^0_p$；又由 $P_{\gamma_1 \cdot \gamma_2}^{-1} = (P_{\gamma_2} \circ P_{\gamma_1})^{-1} = P_{\gamma_1}^{-1} \circ P_{\gamma_2}^{-1}$ 及 $\operatorname{Hol}^0_p \trianglelefteq \operatorname{Hol}_p$ 知该映射为满群同态。
(4) 若 $\nabla S = 0$，则 $S$ 沿一切曲线平行，从而 $S_p$ 为 $\operatorname{Hol}_p$-不变；反之给定 $\operatorname{Hol}_p$-不变张量 $S_p$，对任一点 $q$ 沿路径 $\delta$ 定义 $S_q \coloneqq P_\delta(S_p)$，由不变性它与路径选取无关且满足 $\nabla S = 0$。 $\blacksquare$

#### 例 4.19（单位球面 $S^2$ 上的平行移动与球面三角形角亏）

**(1) 沿纬圈平行移动**：在例 4.9 的球坐标正交标架 $(e_1, e_2) = (\partial_\varphi, \frac{1}{\sin\varphi}\partial_\psi)$ 中，考虑定余纬圈 $\gamma(t) = (\varphi_0, t)$（$t \in [0, 2\pi]$）。设单位切向量 $V(t) = \cos\alpha(t)\,e_1 + \sin\alpha(t)\,e_2$。由 $\omega^1{}_2(\dot\gamma) = -\cos\varphi_0$ 与 $\omega^2{}_1(\dot\gamma) = +\cos\varphi_0$，算得

$$
\begin{aligned}
D_t V &= \bigl(-\dot\alpha\sin\alpha + \omega^1{}_2(\dot\gamma)\sin\alpha\bigr)e_1
           + \bigl(\dot\alpha\cos\alpha + \omega^2{}_1(\dot\gamma)\cos\alpha\bigr)e_2 \\
        &= (\dot\alpha + \cos\varphi_0)\bigl(-\sin\alpha\,e_1 + \cos\alpha\,e_2\bigr).
\end{aligned}
$$

因此 $D_t V = 0 \iff \dot\alpha = -\cos\varphi_0$。绕北极逆时针行进一周 $t \in [0, 2\pi]$ 后，角度变化为

$$
\alpha(2\pi) - \alpha(0) = -2\pi\cos\varphi_0 \equiv 2\pi(1 - \cos\varphi_0) \pmod{2\pi}.
$$

注意到 $2\pi(1 - \cos\varphi_0) = \int_0^{2\pi}\int_0^{\varphi_0} \sin\varphi\,\mathrm{d}\varphi\,\mathrm{d}\psi$ 恰好是该纬圈所围北极球冠的面积。当 $\varphi_0 = \pi/2$（赤道，一条测地线）时，旋转角为 $2\pi \equiv 0$；随着 $\varphi_0 \in (0, \pi)$ 变化，旋转角遍及 $[0, 2\pi)$，故 $\operatorname{Hol}_p(S^2) = \operatorname{Hol}^0_p(S^2) = \mathrm{SO}(2)$。

**(2) 球面测地三角形角亏**：设 $\triangle \subset S^2$ 是由三条大圆弧（测地线）围成的球面三角形，内角为 $\alpha_1, \alpha_2, \alpha_3$（外转角为 $\pi - \alpha_i$）。将切向量 $V$ 沿 $\partial\triangle$ 逆时针平行移动一周：在每条测地边上，切向量 $\dot\gamma$ 自身平行且平行移动保内积，故 $V$ 与 $\dot\gamma$ 的夹角在边上保持恒定；而在每个顶点处，切方向逆时针偏转了外角 $\pi - \alpha_i$，因而 $V$ 相对于新切方向顺时针落后的累计转角在回到起点后表现为 $V$ 相对自身初态**逆时针净旋转**

$$
\Delta\theta = 2\pi - \sum_{i=1}^3 (\pi - \alpha_i)
  = (\alpha_1 + \alpha_2 + \alpha_3) - \pi = \operatorname{Area}(\triangle).
$$

（最后等号即 Girard 球面面积公式，也是局部 Gauss–Bonnet 公式 $\Delta\theta = \iint_{\triangle} K\,\mathrm{d} A$ 的特例。）若将闭环缩为由两正交切向量 $X, Y$ 张成的边长为 $\varepsilon$ 的无穷小平行四边形，其面积为 $\varepsilon^2$，旋转角偏移为 $\varepsilon^2 K + O(\varepsilon^3)$，一般地 $P_{\partial\square_{\varepsilon}} = I - \varepsilon^2 R(X, Y) + O(\varepsilon^3)$——这从几何上阐明了**曲率正是无穷小完整**。对比之下，平坦环面 $T^2$ 完整群平凡 $\operatorname{Hol}_p(T^2) = \{I\}$，而不可定向流形 ${\mathbb{RP}}^2$（配备球面诱导圆度规）绕非零伦闭环翻转定向，故 $\operatorname{Hol}^0_p({\mathbb{RP}}^2) = \mathrm{SO}(2)$ 而 $\operatorname{Hol}_p({\mathbb{RP}}^2) = \mathrm{O}(2)$。

完整群不仅度量局部弯曲，还能在整体上对所有黎曼流形的几何结构作出纲领性分类。首先，当连通、单连通且测地完备的黎曼流形在切空间上的完整群表示可约时，该流形便整体分裂为黎曼乘积。

> [!IMPORTANT] 定理 4.20（de Rham 完整群分解定理）
> 设 $(M^n, g)$ 为连通、单连通且测地完备的黎曼流形。将 $T_p M$ 在 $\operatorname{Hol}_p(M, g)$ 作用下正交分解为
>
> $$
> T_p M = V_0 \oplus V_1 \oplus \cdots \oplus V_k,
> $$
>
> 其中 $V_0$ 为 $\operatorname{Hol}_p(M, g)$ 平凡作用的极大子空间，每个 $V_i$（$1 \le i \le k$）均为 $\operatorname{Hol}_p(M, g)$-不可约非平凡子空间。则 $(M, g)$ 整体等距于黎曼乘积
>
> $$
> (M, g) \cong ({\mathbb{R}}^{n_0}, g_{\mathrm{Euc}}) \times (M_1, g_1) \times \cdots \times (M_k, g_k),
> $$
>
> 其中 $n_0 = \dim V_0$，每个 $(M_i, g_i)$ 均为单连通、完备且完整群作用不可约的黎曼流形，且 $\operatorname{Hol}_p(M, g) \cong \{\mathrm{id}\} \times \operatorname{Hol}(M_1) \times \cdots \times \operatorname{Hol}(M_k)$。

其几何机制直指第 2 章与命题 4.18(4) 的汇合：将不变子空间 $V_i$ 平行移动至全流形，得到两两正交的平行分布 $\mathcal{D}_i \subset TM$；平行性自动推出对合性，故由 Frobenius 定理局部积分为正交乘积图卡，再借完备性与单连通性延拓为全局等距分解。

由此，完整群分类只需聚焦于**单连通、不可约**的黎曼流形。这类流形分为两支：具有高度对称性的黎曼对称空间，以及一般非对称流形。

> [!NOTE] 定义 4.21（黎曼对称空间与 Cartan 对偶）
> 1. 若黎曼流形 $(M, g)$ 的曲率张量整体平行，即 $\nabla R \equiv 0$，称 $(M, g)$ 为**局部对称空间**（locally symmetric space，等价于每点 $p$ 处的测地反射 $s_p(\exp_p v) = \exp_p(-v)$ 为局部等距）。
> 2. 若**连通**黎曼流形 $(M, g)$ 对每点 $p \in M$ 均存在整体等距对合 $s_p \in \operatorname{Isom}(M, g)$ 满足 $s_p(p) = p$ 且 $\mathrm{d}(s_p)_p = -\mathrm{id}_{T_p M}$，称 $(M, g)$ 为**黎曼对称空间**（Riemannian symmetric space）。

任意连通黎曼对称空间必测地完备，沿测地反射即可无限延拓测地线；对任意两点 $p, q \in M$，沿连接它们的测地线作中点反射复合可得等距群单位分支 $G = \operatorname{Isom}^0(M, g)$ 中的元素将 $p$ 映至 $q$，故 $G$ 在 $M$ 上传递作用，使 $M \cong G/K$，其中 $K$ 为紧稳定子群。对合共轭 $\sigma(g) = s_o g s_o$ 在李代数上诱导出**对称分解** ${\mathfrak{g}} = \mathfrak{k} \oplus \mathfrak{p}$（$\mathfrak{k}, \mathfrak{p}$ 分别为 $\mathrm{d}\sigma$ 的 $+1, -1$ 特征空间），满足

$$
[\mathfrak{k}, \mathfrak{k}] \subseteq \mathfrak{k}, \qquad
  [\mathfrak{k}, \mathfrak{p}] \subseteq \mathfrak{p}, \qquad
  [\mathfrak{p}, \mathfrak{p}] \subseteq \mathfrak{k},
$$

且在 $T_o(G/K) \cong \mathfrak{p}$ 处曲率张量退化为纯代数双括号 $R(X, Y)Z = -[[X, Y], Z]$。进一步，对任意非平坦不可约对称分解 ${\mathfrak{g}} = \mathfrak{k} \oplus \mathfrak{p}$，在复化李代数 ${\mathfrak{g}}_{\mathbb{C}}$ 中取**Cartan 对偶** ${\mathfrak{g}}^* \coloneqq \mathfrak{k} \oplus i\mathfrak{p}$，则 $[\mathfrak{p}^*, \mathfrak{p}^*]$ 变号。这一对偶在正交对称李代数与**单连通**黎曼对称空间层面上，将**紧型**对称空间（$K \ge 0$）与**非紧型**对称空间（$K \le 0$）一一配对：例如球面 $S^n = \mathrm{SO}(n+1)/\mathrm{SO}(n)$ 对偶于双曲空间 ${\mathbb{H}}^n = \mathrm{SO}^+(n,1)/\mathrm{SO}(n)$，复射影空间 ${\mathbb{CP}}^m = \mathrm{SU}(m+1)/\mathrm{S}(\mathrm{U}(m)\times\mathrm{U}(1))$ 对偶于复双曲空间 ${\mathbb{C}}{\mathbb{H}}^m = \mathrm{SU}(m,1)/\mathrm{S}(\mathrm{U}(m)\times\mathrm{U}(1))$。在整体非单连通情形下，多个紧型对称空间可共享同一非紧型对偶，例如当 $n \ge 2$ 时 $S^n$ 与 ${\mathbb{RP}}^n$ 的对偶均为 ${\mathbb{H}}^n$。

排除了局部对称空间之后，不可约完整群的可能候选严格收束为一张仅有七族的完备清单。

> [!IMPORTANT] 定理 4.22（Berger 完整群分类定理）
> 设 $(M^n, g)$ 为单连通、不可约且**非局部对称**（$\nabla R \not\equiv 0$）的黎曼流形。则其完整群 $\operatorname{Hol}(M, g) \subseteq \mathrm{SO}(n)$ 必同构于下列七族之一：
>
> 1. $\mathrm{SO}(n)$（任意 $n \ge 2$）：一般定向黎曼流形；
> 2. $\mathrm{U}(m)$（$n = 2m \ge 4$）：Kähler 流形（存在平行复结构 $J$，第 18 章）；
> 3. $\mathrm{SU}(m)$（$n = 2m \ge 4$）：Calabi–Yau 流形（Ricci 平坦 Kähler 流形）；
> 4. $\mathrm{Sp}(m)$（$n = 4m \ge 8$）：超 Kähler（hyperkähler）流形（Ricci 平坦，具三个满足四元数关系的平行复结构）；
> 5. $\mathrm{Sp}(m)\cdot\mathrm{Sp}(1)$（$n = 4m \ge 8$）：四元数 Kähler 流形（自动为 Einstein 流形）；
> 6. $G_2$（$n = 7$）：七维例外完整群流形（Ricci 平坦，保持典范平行 $3$-形式）；
> 7. $\mathrm{Spin}(7)$（$n = 8$）：八维例外完整群流形（Ricci 平坦，保持典范平行 $4$-形式）。

除一般情形 $\mathrm{SO}(n)$ 外，其余六族称为**特殊完整群**（special holonomy）；其中 $\mathrm{SU}(m)$、$\mathrm{Sp}(m)$、$G_2$ 与 $\mathrm{Spin}(7)$ 均自动 Ricci 平坦且允许整体平行旋量，成为第 16 章旋量几何与第 18 章复 Kähler / Calabi–Yau 理论的核心舞台。

## 4.4 几何镜像：球面与环面测地线 ODE 及球面三角形完整角亏验证

——

#### 数值与代码镜像：测地线数值求解与球面八分体三角形完整角亏实验

本节用纯 `numpy`/`scipy`（`solve_ivp`）完成三项黎曼几何核心数值验证（在开源几何计算生态中，诸如 `Geomstats` 等库亦提供了同款指数映射与平行移动接口，这里从第一性原理直接数值积分测地与平行移动 ODE）：

1. **球面 $S^2$ 测地线**：由 $g = \mathrm{d}\varphi^2 + \sin^2\varphi\,\mathrm{d}\psi^2$ 与式 (4.5) 算得仅有两个非零 Christoffel 符号 $\Gamma^\varphi_{\psi\psi} = -\sin\varphi\cos\varphi$ 与 $\Gamma^\psi_{\varphi\psi} = \cot\varphi$。以单位初速积分 $t \in [0, 2\pi]$，检验大圆在 $t = 2\pi$ 闭合及速率守恒 $|\dot\gamma|_g \equiv 1$；
2. **嵌入环面 $T^2 \subset {\mathbb{R}}^3$ 测地线**：参数 $(u,v)$（大半径 $R=2$、小半径 $r=1$）的诱导度规为 $g = (R+r\cos v)^2\mathrm{d} u^2 + r^2\mathrm{d} v^2$，非零 Christoffel 符号为 $\Gamma^u_{uv} = -\frac{r\sin v}{R+r\cos v}$ 与 $\Gamma^v_{uu} = \frac{(R+r\cos v)\sin v}{r}$。积分测地线并检验速率守恒与 Clairaut 守恒量 $(R+r\cos v)^2\dot u$；
3. **球面八分体三角形完整角亏**：选取完全避开球坐标极点奇异性的正交八分体顶点 $P_1 = (\frac{1}{\sqrt{2}}, 0, \frac{1}{\sqrt{2}})$、$P_2 = (\frac{1}{\sqrt{2}}, 0, -\frac{1}{\sqrt{2}})$、$P_3 = (0, 1, 0)$（三边均为长 $\frac{\pi}{2}$ 的大圆弧，三个内角皆为 $\frac{\pi}{2}$，精确面积 $\operatorname{Area}(\triangle) = \frac{\pi}{2}$）。沿三条测地边联立求解测地 ODE 与平行移动方程 $\dot v^k + \Gamma^k_{ij}\dot\gamma^i v^j = 0$，检验回到 $P_1$ 后向量范数保持为 $1$ 且旋转角亏精确等于 $\frac{\pi}{2}$。

```python
import numpy as np
from scipy.integrate import solve_ivp

# 1. 单位球面测地线 ODE（检验闭合性与速率守恒）
def geo_s2(t, y):
    ph, ps, dph, dps = y
    sp, cp = np.sin(ph), np.cos(ph)
    return [dph, dps, sp*cp*dps*dps, -2.0*(cp/sp)*dph*dps]

s2 = solve_ivp(
    geo_s2, [0.0, 2.0 * np.pi],
    [np.pi/3, 0.0, 0.6, 0.8/np.sin(np.pi/3)],
    rtol=1e-12, atol=1e-13
)
def sph_r3(ph, ps):
    return np.array([np.sin(ph)*np.cos(ps),
                     np.sin(ph)*np.sin(ps), np.cos(ph)])
p0 = sph_r3(s2.y[0, 0], s2.y[1, 0])
p1 = sph_r3(s2.y[0, -1], s2.y[1, -1])
spd_s2 = np.hypot(s2.y[2], np.sin(s2.y[0]) * s2.y[3])
ds2 = np.max(np.abs(spd_s2 - spd_s2[0]))
print(f'S2 geo: close={np.linalg.norm(p1-p0):.2e}, '
      f'spd_drift={ds2:.2e}')

# 2. 嵌入环面测地线 ODE（检验速率与 Clairaut 守恒量）
R, r = 2.0, 1.0
def geo_t2(t, y):
    u, v, du, dv = y
    rad = R + r * np.cos(v)
    return [du, dv, 2.0*r*np.sin(v)/rad*du*dv,
            -(rad*np.sin(v)/r)*du*du]

t2 = solve_ivp(geo_t2, [0.0, 10.0], [0.0, 0.4, 0.3, 0.5],
               rtol=1e-12, atol=1e-13)
rad = R + r * np.cos(t2.y[1])
spd_t2 = np.hypot(rad * t2.y[2], r * t2.y[3])
cl = (rad ** 2) * t2.y[2]
dt2 = np.max(np.abs(spd_t2 - spd_t2[0]))
dcl = np.max(np.abs(cl - cl[0]))
print(f'T2 geo: spd_drift={dt2:.2e}, cl_drift={dcl:.2e}')

# 3. 球面八分体三角形测地与平行移动联立 ODE
def geo_pt_s2(t, y):
    ph, ps, dph, dps, vph, vps = y
    sp, cp = np.sin(ph), np.cos(ph)
    cot = cp / sp
    return [dph, dps, sp*cp*dps*dps, -2.0*cot*dph*dps,
            sp*cp*dps*vps, -cot*(dph*vps + dps*vph)]

def r3_to_sph(p, dp):
    x, y, z = p
    dx, dy, dz = dp
    ph = np.arccos(np.clip(z, -1.0, 1.0))
    ps = np.arctan2(y, x)
    return np.array([ph, ps, -dz/np.sin(ph),
                     (x*dy - y*dx)/(x*x + y*y)])

P1 = np.array([1.0/np.sqrt(2), 0.0, 1.0/np.sqrt(2)])
P2 = np.array([1.0/np.sqrt(2), 0.0, -1.0/np.sqrt(2)])
P3 = np.array([0.0, 1.0, 0.0])
verts = [P1, P2, P3, P1]
v = np.array([1.0, 0.0])
for k in range(3):
    A, B = verts[k], verts[k + 1]
    L = np.arccos(np.clip(np.dot(A, B), -1.0, 1.0))
    T0 = B - np.dot(A, B) * A
    T0 = T0 / np.linalg.norm(T0)
    y0 = np.concatenate([r3_to_sph(A, T0), v])
    sol = solve_ivp(geo_pt_s2, [0.0, L], y0,
                    rtol=1e-12, atol=1e-13)
    v = sol.y[4:, -1]

c1, c2 = v[0], np.sin(np.pi / 4.0) * v[1]
ang = np.arctan2(c2, c1)
print(f'Holonomy: norm={np.hypot(c1,c2):.12f}, '
      f'ang={ang:.10f}, err={abs(ang - np.pi/2):.2e}')
```

**实测数值输出与解读**：运行上述代码所得真实数值如下：

| 检验项目 | 真实数值输出与守恒精度 |
| --- | --- |
| 球面 $S^2$ 测地线 | 大圆闭合误差 $2.46\times 10^{-12}$，速率漂移 $4.00\times 10^{-13}$ |
| 环面 $T^2$ 测地线 | 速率漂移 $1.72\times 10^{-13}$，Clairaut 量漂移 $7.99\times 10^{-13}$ |
| 八分体完整角亏 | 终态范数 $0.999999999999$，转角 $1.5707963268$，与 $\frac{\pi}{2}$ 误差 $1.67\times 10^{-13}$ |

球面大圆经 $2\pi$ 弧长后精确闭合，环面测地线的速率与旋转对称 Clairaut 守恒量漂移均控制在 $10^{-13}$ 量级；初态取正交基向量 $e_1$ 沿球面八分体逆时针平行移动一周后，终点范数保持为单位长，旋转角 $\Delta\theta = 1.5707963268\text{ rad}$ 与精确面积 $\frac{\pi}{2}$ 仅差 $1.67 \times 10^{-13}$，从数值上印证了平行移动的等距性与球面完整角亏定理。

——

## 本章习题

1. **4.1** **[基础]**  对平坦欧氏平面 ${\mathbb{R}}^2$ 的极坐标 $(r, \theta)$（$r > 0$），其度规为 $g = \mathrm{d} r^2 + r^2\mathrm{d}\theta^2$。用式 (4.5) 算出全部 Christoffel 符号 $\Gamma^k_{ij}$，写出对应的测地线方程组，并直接验证任意欧氏直线 $r\cos(\theta - \theta_0) = d$ 在弧长参数化下满足该测地方程组。
2. **4.2** **[基础]**  考虑嵌入环面 $T^2 \subset {\mathbb{R}}^3$ 的诱导度规 $g = (R + r\cos v)^2\mathrm{d} u^2 + r^2\mathrm{d} v^2$（$R > r > 0$）。
(a) 计算全部 Levi-Civita Christoffel 符号并写出测地线 ODE；
(b) 证明所有经线（$u = u_0$）以及外赤道（$v = 0$）、内赤道（$v = \pi$）均为测地线，而其余纬圈 $v = v_0 \notin \{0, \pi\}$ 都不是测地线；
(c) 证明任意测地线均满足 Clairaut 第一积分 $(R + r\cos v)^2 \dot u = \text{const}$。
3. **4.3** **[进阶]**  对二维旋转面或扭曲乘积度规 $g = \mathrm{d} r^2 + f(r)^2\mathrm{d}\theta^2$（$f(r) > 0$ 光滑），取标准正交余标架 $\theta^1 = \mathrm{d} r$、$\theta^2 = f(r)\mathrm{d}\theta$，用 Cartan 活动标架结构方程（定理 4.8）完整计算联络 $1$-形式 $\omega^1{}_2$、曲率 $2$-形式 $\Omega^1{}_2$ 及 Gauss 曲率公式 $K = -f''(r)/f(r)$，并分别代入 $f(r) = r, \sin r, \sinh r$ 回收 ${\mathbb{R}}^2, S^2, {\mathbb{H}}^2$ 的常曲率值。
4. **4.4** **[进阶]**  设连通李群 $G$ 配备双不变黎曼度规 $g$（即左、右平移均为等距；对连通 $G$ 这等价于对任意左不变向量场 $X, Y, Z \in {\mathfrak{g}}$ 有反对称性 $g([X, Y], Z) + g(Y, [X, Z]) = 0$）。利用 Koszul 公式 (4.4) 证明：
(a) 对一切 $X, Y \in {\mathfrak{g}}$，Levi-Civita 联络满足 $\nabla_X Y = \frac{1}{2}[X, Y]$；
(b) 过单位元 $e \in G$ 的测地线恰好是单参数子群 $\gamma(t) = \exp(tX)$；
(c) 曲率算子满足 $R(X, Y)Z = -\frac{1}{4}[[X, Y], Z]$，对任意 $X, Y \in {\mathfrak{g}}$ 成立 $g(R(X, Y)Y, X) = \frac{1}{4}|[X, Y]|_g^2 \ge 0$；特别对标准正交向量对 $(X, Y)$，所张二维切平面的截面曲率为 $K(X, Y) = \frac{1}{4}|[X, Y]|_g^2 \ge 0$。
5. **4.5** **[挑战]**  设 $(M, g)$ 为黎曼流形，$u \in C^\infty(M)$，考虑共形变换后的度规 $\tilde g = e^{2u} g$。
(a) 利用 Koszul 公式证明新旧 Levi-Civita 联络满足

$$
\tilde\nabla_X Y = \nabla_X Y + X(u)\,Y + Y(u)\,X - g(X, Y)\,\operatorname{grad}_g u;
$$

(b) 当 $\dim M = 2$ 时，取正交余标架 $\tilde\theta^i = e^u\theta^i$（$i=1,2$），利用 Cartan 结构方程推出共形 Gauss 曲率公式 $\tilde K = e^{-2u}\bigl(K - \operatorname{div}_g(\operatorname{grad}_g u)\bigr)$（以非负 Hodge–Laplacian $\Delta_g u \coloneqq -\operatorname{div}_g(\operatorname{grad}_g u)$ 记之，即 $\tilde K = e^{-2u}(K + \Delta_g u)$）。
6. **4.6** **[编程]**  编写自包含 `numpy`/`scipy`（`solve_ivp`）程序完成两项数值实验：
(a) 对单位球面 $S^2$ 的四条纬圈 $\varphi_0 \in \{\frac{\pi}{6}, \frac{\pi}{4}, \frac{\pi}{3}, \frac{\pi}{2}\}$ 直接数值积分平行移动 ODE $\dot v^k + \Gamma^k_{ij}\dot\gamma^i v^j = 0$（$t \in [0, 2\pi]$），验证旋转角亏 $\Delta\theta(\varphi_0)$ 精确等于球冠面积 $2\pi(1 - \cos\varphi_0)$；
(b) 推导并数值求解双曲上半平面 ${\mathbb{H}}^2$（$g = (\mathrm{d} x^2 + \mathrm{d} y^2)/y^2$）的测地线 ODE，取初值 $(x, y, \dot x, \dot y)|_{t=0} = (0, 1, 0.6, 0.8)$，验证数值轨道精确落在以 $(\frac{4}{3}, 0)$ 为圆心、半径 $\frac{5}{3}$ 且正交于 $x$ 轴的半圆上，且双曲速率 $|\dot\gamma|_g$ 守恒。
