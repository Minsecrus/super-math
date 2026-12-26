# 第 14 章 常微分方程定性理论、Sturm–Liouville 与光滑动力系统

> [!TIP] 从显式求积到几何相流、谱分解与双曲混沌
> 第 3 章通过 Banach 压缩映射与 Bielecki 范数确立了初值问题 $x' = f(t, x)$ 的局部适定性。然而绝大多数非线性方程并无初等解析解；真正刻画演化长期渐近行为的，是三大相互交织的现代视角：
>
> - **线性结构与谱分解**：Liouville 行列式公式把相体积演化压缩为矩阵的迹；Floquet 定理把周期系数系统约化为常系数指数增长；Sturm–Liouville 边值问题借由 Green 函数将无界微分算子转化为第 12 章的紧自伴积分算子，给出完备正交谱基。
> - **非线性定性几何**：双曲平衡点附近的流在拓扑上完全等价于其线性化（Hartman–Grobman）；不变流形定理把相空间分解为稳定、不稳定与承载分岔慢动力学的中心流形；Lyapunov 能量函数与平面 Poincaré–Bendixson 拓扑障碍无须显式求解即可确定全局渐近行为。
> - **双曲混沌与准周期刚性**：在三维流或二维微分同胚中，拉伸与折叠导致 Smale 马蹄、Anosov 映射、正 Lyapunov 指数与拓扑熵；而在保守哈密顿系统中，Diophantine 频率条件借由 KAM 理论保持了正测度的不变环面。

## 14.1 线性 ODE 系统、Floquet 理论与 Sturm–Liouville 谱

### 14.1.1 线性系统、基本解矩阵与 Liouville 行列式公式

设区间 $I \subseteq \mathbb{R}$，$A \in C(I, M_n(\mathbb{C}))$，$g \in C(I, \mathbb{C}^n)$。线性非齐次系统

$$
x'(t) = A(t)x(t) + g(t), \qquad x(t_0) = x_0 \in \mathbb{C}^n
$$

在任意紧子区间上满足一致 Lipschitz 条件，故由第 3 章 Picard–Lindelöf 定理在**整个区间 $I$** 上存在唯一全局解。齐次方程 $x'(t) = A(t)x(t)$ 的解空间是 $n$ 维复向量空间。若矩阵函数 $\Phi \in C^1(I, M_n(\mathbb{C}))$ 满足 $\Phi'(t) = A(t)\Phi(t)$ 且对某 $t_0 \in I$ 可逆，称 $\Phi$ 为**基本解矩阵**；特别地，满足 $\Phi(t_0, t_0) = I_n$ 的唯一解 $\Phi(t, t_0) \coloneqq \Phi(t)\Phi(t_0)^{-1}$ 称为**状态转移矩阵**。由常数变易法（Duhamel 公式），非齐次方程的唯一解为

$$
x(t) = \Phi(t, t_0)x_0 + \int_{t_0}^{t} \Phi(t, s)g(s)\,\mathrm{d} s.
$$

> [!IMPORTANT] 定理 14.1（Liouville 行列式公式）
> 设 $A \in C(I, M_n(\mathbb{C}))$，$\Phi \in C^1(I, M_n(\mathbb{C}))$ 为矩阵微分方程 $\Phi'(t) = A(t)\Phi(t)$ 的任意解。则 Wronski 行列式 $W(t) \coloneqq \det\Phi(t)$ 满足一阶标量方程 $W'(t) = \operatorname{tr}(A(t))\,W(t)$，从而对一切 $t, t_0 \in I$ 有
>
> $$
> \det\Phi(t) = \det\Phi(t_0)\,\exp\!\left(\int_{t_0}^{t} \operatorname{tr} A(s)\,\mathrm{d} s\right).
> $$

**证明.** 记 $\Phi(t)$ 的第 $j$ 行为行向量 $r_j(t) = (\phi_{j1}(t), \dots, \phi_{jn}(t))$。由 $\Phi' = A\Phi$ 得 $r_j'(t) = \sum_{k=1}^n a_{jk}(t)\,r_k(t)$。因为行列式关于 $n$ 个行向量是多重线性的，按 Leibniz 求导法则，
  
$$
W'(t) = \frac{\mathrm{d}}{\mathrm{d} t}\det\begin{pmatrix} r_1(t) \\ \vdots \\ r_n(t) \end{pmatrix}
    = \sum_{j=1}^{n} \det\begin{pmatrix} r_1(t) \\ \vdots \\ r_j'(t) \\ \vdots \\ r_n(t) \end{pmatrix}.
$$

  将 $r_j'(t) = \sum_{k=1}^n a_{jk}(t)\,r_k(t)$ 代入第 $j$ 项并再次展开第 $j$ 行的线性组合：当 $k \neq j$ 时，行列式中第 $j$ 行与第 $k$ 行重合，其行列式恒为零。因此仅剩 $k = j$ 一项贡献 $a_{jj}(t)\,W(t)$。对 $j = 1, \dots, n$ 求和立得
  
$$
W'(t) = \left(\sum_{j=1}^{n} a_{jj}(t)\right) W(t) = \operatorname{tr}\bigl(A(t)\bigr)\,W(t).
$$

  两边乘以积分因子 $\exp\!\bigl(-\int_{t_0}^t \operatorname{tr} A(s)\,\mathrm{d} s\bigr)$ 后在 $[t_0, t]$ 上积分，即得所证公式。 $\blacksquare$

由定理 14.1 立知：$\det\Phi(t)$ 要么恒不为零，要么恒为零；特别地，对一般自治流 $x' = f(x)$，沿轨道的切空间变分方程为 $V'(t) = Df(x(t)) V(t)$，故相流体积元变化率由散度 $\operatorname{div} f = \operatorname{tr} Df$ 主导——无散哈密顿流必然保持相空间体积（直连卷五第 8 章辛力学）。

当 $A \in M_n(\mathbb{C})$ 为常矩阵时，矩阵指数级数 $e^{tA} \coloneqq \sum_{k=0}^\infty \frac{t^k}{k!} A^k$ 在任意紧时间区间上绝对一致收敛，是 $x' = Ax$ 的主基本解矩阵。借助 Jordan 标准型（见卷四第 1 章），若 $A = S J S^{-1}$，则对每个 $m$ 阶 Jordan 块 $J_m(\lambda) = \lambda I_m + N$（$N^m = 0$）有显式有限和

$$
e^{t J_m(\lambda)} = e^{\lambda t} \sum_{k=0}^{m-1} \frac{t^k}{k!} N^k.
$$

由此立得常系数系统的完整稳定性判准：零解指数稳定当且仅当谱横坐标 $\max_{\lambda \in \sigma(A)} \operatorname{Re}\lambda < 0$；零解稳定当且仅当一切 $\lambda \in \sigma(A)$ 满足 $\operatorname{Re}\lambda \le 0$ 且所有 $\operatorname{Re}\lambda = 0$ 的特征值其代数重数等于几何重数（无高阶 Jordan 块）。

在常微分方程与偏微分方程的先验估计中，用于将微分或积分型线性增长不等式化为显式指数上界的核心工具是 **Grönwall 不等式**（Grönwall's inequality）。

> [!IMPORTANT] 引理 14.2（Grönwall 不等式（微分形式与积分形式））
> 设 $[t_0, T] \subset \mathbb{R}$ 为紧区间。
>
> 1. **微分形式**：若 $u \in C^1([t_0, T], \mathbb{R})$ 且 $a, b \in C([t_0, T], \mathbb{R})$ 满足微分不等式 $u'(t) \le a(t)u(t) + b(t)$（$\forall t \in [t_0, T]$），则对一切 $t \in [t_0, T]$ 均有
>
> $$
> \begin{aligned}
> u(t) &\le u(t_0)\exp\!\left(\int_{t_0}^{t} a(s)\,\mathrm{d} s\right) \\
>       &\quad + \int_{t_0}^{t} b(s)\exp\!\left(\int_{s}^{t} a(\tau)\,\mathrm{d}\tau\right)\mathrm{d} s.
> \end{aligned}
> $$
> 2. **积分形式**：若 $u, \alpha \in C([t_0, T], \mathbb{R})$ 与 $\beta \in C([t_0, T], [0, \infty))$ 满足积分不等式
>
> $$
> u(t) \le \alpha(t) + \int_{t_0}^{t} \beta(s)u(s)\,\mathrm{d} s \qquad (\forall t \in [t_0, T]),
> $$
>
>     则对一切 $t \in [t_0, T]$ 均有
>
> $$
> \begin{aligned}
> u(t) &\le \alpha(t) \\
>       &\quad + \int_{t_0}^{t} \alpha(s)\beta(s)\exp\!\left(\int_{s}^{t} \beta(\tau)\,\mathrm{d}\tau\right)\mathrm{d} s.
> \end{aligned}
> $$
>
>     特别地，当 $\alpha$ 在 $[t_0, T]$ 上单调不减时，上式化简为
>
> $$
> u(t) \le \alpha(t)\exp\!\left(\int_{t_0}^{t} \beta(s)\,\mathrm{d} s\right).
> $$

**证明.** **(1)** 引入积分因子 $E(t) \coloneqq \exp\!\bigl(-\int_{t_0}^t a(s)\,\mathrm{d} s\bigr) > 0$。直接求导并利用假设得
  
$$
\frac{\mathrm{d}}{\mathrm{d} t}\bigl(E(t)u(t)\bigr) = E(t)\bigl(u'(t) - a(t)u(t)\bigr) \le E(t)b(t).
$$

  将上式在 $[t_0, t]$ 上积分得 $E(t)u(t) - u(t_0) \le \int_{t_0}^t E(s)b(s)\,\mathrm{d} s$，两边同乘 $E(t)^{-1} = \exp\!\bigl(\int_{t_0}^t a(\tau)\,\mathrm{d}\tau\bigr)$ 即证 (1)。

  **(2)** 置 $v(t) \coloneqq \int_{t_0}^t \beta(s)u(s)\,\mathrm{d} s \in C^1([t_0, T], \mathbb{R})$，则 $v(t_0) = 0$ 且原积分不等式写作 $u(t) \le \alpha(t) + v(t)$。因为 $\beta(t) \ge 0$，两边同乘 $\beta(t)$ 得微分不等式
  
$$
v'(t) = \beta(t)u(t) \le \beta(t)v(t) + \beta(t)\alpha(t).
$$

  对 $v$ 应用已证的微分形式 (1)（此处 $a = \beta,\; b = \beta\alpha,\; v(t_0) = 0$），即得
  
$$
v(t) \le \int_{t_0}^{t} \alpha(s)\beta(s)\exp\!\left(\int_{s}^{t} \beta(\tau)\,\mathrm{d}\tau\right)\mathrm{d} s,
$$

  代回 $u(t) \le \alpha(t) + v(t)$ 便证得一般积分形式。若 $\alpha$ 单调不减，因 $\beta(s) \ge 0$ 与指数因子为正，在积分中用 $\alpha(s) \le \alpha(t)$ 放缩并利用原函数 $-\frac{\mathrm{d}}{\mathrm{d} s}\exp\!\bigl(\int_s^t \beta(\tau)\,\mathrm{d}\tau\bigr) = \beta(s)\exp\!\bigl(\int_s^t \beta(\tau)\,\mathrm{d}\tau\bigr)$ 直接积出：
  
$$
\begin{aligned}
u(t) &\le \alpha(t)\left(1 + \int_{t_0}^t \beta(s)\exp\!\left(\int_s^t \beta(\tau)\,\mathrm{d}\tau\right)\mathrm{d} s\right) \\
    &= \alpha(t)\exp\!\left(\int_{t_0}^t \beta(s)\,\mathrm{d} s\right). \qedhere
\end{aligned}
$$ $\blacksquare$

由引理 14.2(2) 立得非线性方程 $x' = f(t, x)$（关于 $x$ 满足 $L$-Lipschitz 条件）解对初值的连续依赖性与唯一性：当 $t\ge t_0$ 时，任意两解 $x, y$ 满足 $|x(t) - y(t)| \le |x(t_0) - y(t_0)| + L\int_{t_0}^t |x(s) - y(s)|\,\mathrm{d} s$，再对反向时间应用同一估计，得 $|x(t) - y(t)| \le |x(t_0) - y(t_0)|e^{L|t - t_0|}$；若进一步满足线性增长 $|f(t, x)| \le C(1 + |x|)$，则 $|x(t)|$ 在任意有限区间上一致有界，保证解可全局延拓。

### 14.1.2 周期线性系统与 Floquet 定理

考虑 $T$-周期连续系数系统 $x'(t) = A(t)x(t)$，其中 $A(t + T) = A(t)$（$T > 0$）。对初始时刻 $t_0$，称 $M(t_0) \coloneqq \Phi(t_0 + T, t_0) = \Phi(t_0 + T)\Phi(t_0)^{-1}$（取主基本解矩阵 $\Phi(0) = I_n$ 时即 $M(0) = \Phi(T)$）为**单值矩阵**（monodromy matrix）。若改换初始时刻 $t_1$，由状态转移群性质与周期性 $\Phi(t_1+T, t_0+T) = \Phi(t_1, t_0)$ 得 $M(t_1) = \Phi(t_1, t_0) M(t_0) \Phi(t_1, t_0)^{-1}$，故单值矩阵的相似类、特征值（称为 **Floquet 乘子** $\mu_j \in \sigma(M)$）及 Jordan 结构均与 $t_0$ 无关。称满足 $e^{T\rho_j} = \mu_j$ 的复数 $\rho_j$（在模 $\frac{2\pi i}{T}\mathbb{Z}$ 意义下）为 **Floquet 指数**。

> [!IMPORTANT] 定理 14.3（Floquet 定理）
> 设 $A \in C(\mathbb{R}, M_n(\mathbb{C}))$ 满足 $A(t + T) = A(t)$（$T > 0$）。则系统 $x' = A(t)x$ 的任意基本解矩阵 $\Phi(t)$ 均可分解为
>
> $$
> \Phi(t) = P(t)\, e^{tB},
> $$
>
>   其中 $B \in M_n(\mathbb{C})$ 为常矩阵，$P \in C^1(\mathbb{R}, \mathrm{GL}_n(\mathbb{C}))$ 为 $T$-周期可逆矩阵函数（$P(t+T)=P(t)$）。进一步，周期线性坐标变换 $y(t) \coloneqq P(t)^{-1}x(t)$ 将原周期系统精确约化为常系数系统 $y'(t) = B y(t)$。

**证明.** **第一步：构造周期单值矩阵。** 置 $\Psi(t) \coloneqq \Phi(t + T)$。利用 $A$ 的周期性，有 $\Psi'(t) = \Phi'(t+T) = A(t+T)\Phi(t+T) = A(t)\Psi(t)$，故 $\Psi$ 亦为齐次系统的基本解矩阵。因为 $\Phi(t)$ 处处可逆，存在与 $t$ 无关的常矩阵 $C \coloneqq \Phi(0)^{-1}\Phi(T) \in \mathrm{GL}_n(\mathbb{C})$ 使得 $\Phi(t+T) = \Phi(t)C$ 对一切 $t \in \mathbb{R}$ 成立（实际上 $\frac{\mathrm{d}}{\mathrm{d} t}(\Phi(t)^{-1}\Psi(t)) = 0$）。

  **第二步：可逆复矩阵的对数存在性。** 为找到常矩阵 $B \in M_n(\mathbb{C})$ 使 $e^{TB} = C$，将 $C$ 化为复 Jordan 标准型 $C = S \operatorname{diag}(J_1, \dots, J_r) S^{-1}$。因 $\det C \neq 0$（由定理 14.1 保证），每个 $m_j$ 阶 Jordan 块 $J_j = \mu_j(I + N_j)$ 均满足 $\mu_j \neq 0$ 且 $N_j$ 严格上三角（$N_j^{m_j} = 0$）。任取对数分支 $\ln\mu_j \in \mathbb{C}$，由有限级数定义
  
$$
L_j \coloneqq (\ln \mu_j)\,I + \sum_{k=1}^{m_j - 1} \frac{(-1)^{k-1}}{k} N_j^k.
$$

  因标量阵与 $N_j$ 可交换，按形式幂级数恒等式 $\exp(\ln(1+z)) = 1+z$ 截断至 $m_j - 1$ 阶即得 $\exp(L_j) = \mu_j(I + N_j) = J_j$。取 $B \coloneqq \frac{1}{T} S \operatorname{diag}(L_1, \dots, L_r) S^{-1}$，便有 $e^{TB} = C$。

  **第三步：周期因子分解与常系数约化。** 定义 $P(t) \coloneqq \Phi(t) e^{-tB} \in C^1(\mathbb{R}, \mathrm{GL}_n(\mathbb{C}))$。直接验算周期性：
  
$$
P(t + T) = \Phi(t + T) e^{-TB} e^{-tB} = \Phi(t) C C^{-1} e^{-tB} = P(t).
$$

  对 $\Phi(t) = P(t)e^{tB}$ 求导得 $A(t)P(t)e^{tB} = \Phi'(t) = (P'(t) + P(t)B)e^{tB}$，消去可逆阵 $e^{tB}$ 得 $P' + PB = AP$。于是对 $x(t) = P(t)y(t)$ 求导有 $P'y + Py' = APy = (P' + PB)y$，左乘 $P(t)^{-1}$ 立得 $y'(t) = B y(t)$。 $\blacksquare$

> **注 14.4（实系数系统的双倍周期实分解）**：
  设 $A(t)$ 与 $\Phi(t)$ 为实矩阵。$T$-周期分解中的 $B$ 可取为实矩阵，当且仅当 $C$ 有实对数，即对每个负实特征值，各阶 Jordan 块的个数均为偶数。改取周期 $2T$ 时，$C^2$ 的负实特征值只能来自 $C$ 的共轭纯虚特征值，故相应的同阶 Jordan 块总是成对出现。于是可取实矩阵 $\widetilde B$ 使 $e^{2T\widetilde B}=C^2$，此时 $\widetilde P(t)\coloneqq\Phi(t)e^{-t\widetilde B}$ 为实 $2T$-周期矩阵。

  由定理 14.3，周期系统渐近稳定当且仅当所有 Floquet 乘子满足 $|\mu_j| < 1$（即 $\operatorname{Re}\rho_j < 0$）。

> [!WARNING] 冻结时刻特征值全负不保证周期系统稳定
> 直觉常误以为“若对每个固定时刻 $t$，瞬时矩阵 $A(t)$ 的特征值实部均为严格负数，则 $x' = A(t)x$ 必然衰减”。这一直觉并不成立。考察 $\pi$-周期实矩阵族
>
> $$
> \begin{aligned}
> A(t) &\coloneqq \begin{pmatrix} -\frac{1}{4} + \frac{3}{4}\cos 2t & -1 + \frac{3}{4}\sin 2t \\ 1 + \frac{3}{4}\sin 2t & -\frac{1}{4} - \frac{3}{4}\cos 2t \end{pmatrix} \\
>     &= Q(t)\, A_0\, Q(t)^{-1},
> \end{aligned}
> $$
>
>   其中 $Q(t) = \begin{psmallmatrix}\cos t & -\sin t \\ \sin t & \cos t\end{psmallmatrix}$ 为旋转阵，$A_0 = \begin{psmallmatrix}1/2 & -1 \\ 1 & -1\end{psmallmatrix}$。对**任意** $t \in \mathbb{R}$，$A(t)$ 与 $A_0$ 相似，特征值恒为 $\lambda_\pm = \frac{-1 \pm i\sqrt{7}}{4}$，实部恒等于 $-\frac{1}{4} < 0$。然而令 $y(t) = Q(t)^{-1}x(t)$，因 $(Q^{-1})' = -\begin{psmallmatrix}0&-1\\1&0\end{psmallmatrix}Q^{-1}$，化简得
>
> $$
> y'(t) = \left(A_0 - \begin{pmatrix}0 & -1 \\ 1 & 0\end{pmatrix}\right)y(t) = \begin{pmatrix} 1/2 & 0 \\ 0 & -1 \end{pmatrix} y(t).
> $$
>
>   因而 $x(t) = Q(t)\operatorname{diag}(e^{t/2}, e^{-t})x(0)$。由 $Q(\pi)=-I$，两个 Floquet 乘子为 $-e^{\pi/2}$ 与 $-e^{-\pi}$。前者对应的 Floquet 指数实部为 $1/2$，故只要 $x_1(0)\neq 0$，解的范数就按 $e^{t/2}$ 增长。

### 14.1.3 正则 Sturm–Liouville 边值问题与紧自伴谱展开

考察紧区间 $[a, b]$ 上的二阶自伴型微分算子

$$
(\mathcal{L}u)(x) \coloneqq \frac{1}{w(x)}\Bigl(-\bigl(p(x)u'(x)\bigr)' + q(x)u(x)\Bigr),
$$

其中 $p \in C^1([a, b], \mathbb{R})$、$q, w \in C([a, b], \mathbb{R})$，且满足正则条件 $p(x) > 0,\; w(x) > 0$（$\forall x \in [a, b]$）。配套分离实边值条件

$$
\alpha_1 u(a) + \alpha_2 u'(a) = 0, \qquad \beta_1 u(b) + \beta_2 u'(b) = 0, \tag{14.1}
$$

其中 $|\alpha_1| + |\alpha_2| > 0$、$|\beta_1| + |\beta_2| > 0$（含 Dirichlet $u=0$、Neumann $u'=0$ 与 Robin 边值）。沿用第 12 章复内积约定（第一变元共轭线性、第二变元线性），在加权 Hilbert 空间 $L^2_w([a, b])$（配内积 $\langle u, v \rangle_w \coloneqq \int_a^b \overline{u(x)}\,v(x)\,w(x)\,\mathrm{d} x$）上，取经典定义域 $\mathcal{D}(\mathcal{L}) \coloneqq \{u \in C^2([a, b]) \mid u \text{ 满足 } (14.1)\}$。

> [!IMPORTANT] 引理 14.5（Lagrange 恒等式与对称性）
> 记修正 Wronskian $W_x(u, v) \coloneqq p(x)\bigl(u(x)v'(x) - u'(x)v(x)\bigr)$。对任意 $u, v \in C^2([a, b])$，成立 **Lagrange–Green 恒等式**：
>
> $$
> \langle \mathcal{L}u, v \rangle_w - \langle u, \mathcal{L}v \rangle_w
>     = W_b(\overline{u}, v) - W_a(\overline{u}, v).
> $$
>
>   特别地，当 $u, v \in \mathcal{D}(\mathcal{L})$ 时两端 Wronskian 均为零，故 $\mathcal{L}$ 是对称算子，其所有特征值均为**实数**且为**几何单重**，对应不同特征值的特征函数在 $L^2_w([a, b])$ 中两两正交。

**证明.** 分部积分两次直接给出
  
$$
\int_a^b \bigl(-(p\overline{u}')'v + \overline{u}(pv')'\bigr)\,\mathrm{d} x
    = \bigl[p(\overline{u}v' - \overline{u}'v)\bigr]_a^b = W_b(\overline{u}, v) - W_a(\overline{u}, v).
$$

  若 $u, v \in \mathcal{D}(\mathcal{L})$，因 $\alpha_1, \alpha_2 \in \mathbb{R}$ 不全为零，齐次线性方程组 $\alpha_1 \overline{u}(a) + \alpha_2 \overline{u}'(a) = 0$ 与 $\alpha_1 v(a) + \alpha_2 v'(a) = 0$ 有非零解 $(\alpha_1, \alpha_2)$，迫使系数行列式 $\overline{u}(a)v'(a) - \overline{u}'(a)v(a) = 0$，即 $W_a(\overline{u}, v) = 0$；同理 $W_b(\overline{u}, v) = 0$。故 $\langle \mathcal{L}u, v \rangle_w = \langle u, \mathcal{L}v \rangle_w$。若 $\mathcal{L}u = \lambda u$（$u \neq 0$），由 $\overline{\lambda}\|u\|_w^2 = \langle \mathcal{L}u, u \rangle_w = \langle u, \mathcal{L}u \rangle_w = \lambda\|u\|_w^2$ 知 $\lambda \in \mathbb{R}$；不同特征值对应特征函数正交同理立得。最后，若 $u, \tilde{u} \in \mathcal{D}(\mathcal{L})$ 对应同一特征值 $\lambda$，因两者同满足端点 $a$ 处边值条件故 $W_a(u, \tilde{u}) = 0$，由二阶 ODE 的 Abel/Liouville 恒等式（定理 14.1）知 $W_x(u, \tilde{u}) \equiv 0$，从而 $u, \tilde{u}$ 线性相关，特征值必单重。 $\blacksquare$

微分算子 $\mathcal{L}$ 本身无界，经适当实平移后，它在连续函数上的逆可延拓为 $L^2_w$ 上的**紧自伴积分算子**，从而可直接应用第 12 章 Hilbert 空间紧自伴算子谱定理。

> [!IMPORTANT] 定理 14.6（正则 Sturm–Liouville 谱展开定理）
> 正则 Sturm–Liouville 边值问题 $\mathcal{L}u = \lambda u$ 配分离边值 (14.1) 拥有可数无穷个严格递增的单实特征值
>
> $$
> \lambda_1 < \lambda_2 < \lambda_3 < \cdots \longrightarrow +\infty,
> $$
>
>   且相应的实规范正交特征函数列 $\{e_k\}_{k=1}^\infty \subset \mathcal{D}(\mathcal{L})$ 构成 $L^2_w([a, b])$ 的**完备正交基**：对任意 $f \in L^2_w([a, b])$，广义 Fourier 级数 $f = \sum_{k=1}^\infty \langle e_k, f \rangle_w\,e_k$ 在 $L^2_w$ 中收敛。

**证明.** **第一步：平移避开零特征值并构造 Green 函数。** 先证可取实常数 $\mu \in \mathbb{R}$ 使 $0$ 不是 $\mathcal{L}_\mu \coloneqq \mathcal{L} + \mu I$ 的特征值（事实上若选 $\mu > -\min_{[a,b]}(q/w)$，对 Dirichlet/Neumann 边值可直接积分证 $\langle \mathcal{L}_\mu u, u \rangle_w > 0$；对一般 Robin 边值，若 $\mathcal{L}$ 全体实数皆为特征值将与 $L^2_w([a,b])$ 可分而特征函数正交矛盾，故必存在非特征实数 $-\mu$）。

  取齐次方程 $\mathcal{L}_\mu u = 0$ 的两个实解 $u_a, u_b \in C^2([a, b])$，分别满足左端边值条件 (14.1)（且非平凡）与右端边值条件 (14.1)（且非平凡）。因 $0$ 不是 $\mathcal{L}_\mu$ 的特征值，$u_a$ 与 $u_b$ 必线性无关。由 Lagrange 恒等式（$\mathcal{L}_\mu u_a = \mathcal{L}_\mu u_b = 0$）知修正 Wronskian $c \coloneqq W_x(u_a, u_b) = p(x)(u_a u_b' - u_a' u_b)$ 为非零实常数。构造对称连续 **Green 核函数**：
  
$$
G(x, s) \coloneqq -\frac{1}{c}
    \begin{cases}
      u_a(x)\, u_b(s), & a \le x \le s \le b, \\
      u_b(x)\, u_a(s), & a \le s \le x \le b.
    \end{cases}
$$

  定义积分算子 $(Tf)(x) \coloneqq \int_a^b G(x, s) f(s) w(s)\,\mathrm{d} s$。对任意 $f \in C([a, b])$，分拆 $\int_a^x + \int_x^b$ 直接求导并利用 $u_a(x)u_b'(x) - u_a'(x)u_b(x) = c/p(x)$，立得 $Tf \in \mathcal{D}(\mathcal{L})$ 且 $\mathcal{L}_\mu(Tf) = f$；反之对 $u \in \mathcal{D}(\mathcal{L})$ 亦有 $T(\mathcal{L}_\mu u) = u$（因 $\ker \mathcal{L}_\mu = \{0\}$）。

  **第二步：调用第 12 章紧自伴谱定理。** 因 $G(x, s)$ 在紧正方形 $[a, b]^2$ 上连续实值且对称 $G(x, s) = G(s, x)$，有 $\iint_{[a,b]^2} |G(x, s)|^2 w(x)w(s)\,\mathrm{d} x\,\mathrm{d} s < \infty$，故 $T$ 是 $L^2_w([a, b])$ 上的**自伴 Hilbert–Schmidt 算子**，从而是**紧自伴算子**。进一步验证 $\ker T = \{0\}$：若 $Tf = 0$，则对一切 $h \in C([a, b])$ 有 $\langle f, Th \rangle_w = \langle Tf, h \rangle_w = 0$，而 $T(C([a,b])) = \mathcal{D}(\mathcal{L}) \supseteq C_c^2((a,b))$ 在 $L^2_w([a,b])$ 中稠密，迫使 $f = 0$。

  由第 12 章紧自伴算子谱定理，$L^2_w([a, b])$ 存在由 $T$ 的特征函数构成的完备规范正交基 $\{e_k\}_{k=1}^\infty$，对应非零实特征值 $\nu_k \to 0$。由核的连续性知 $e_k = \nu_k^{-1}T e_k$ 连续，再用第一步可知 $e_k = \nu_k^{-1} T e_k \in \mathcal{D}(\mathcal{L})$ 且 $\mathcal{L} e_k = (\nu_k^{-1} - \mu) e_k \eqqcolon \lambda_k e_k$。结合引理 14.5 知各 $\lambda_k$ 均为单重且 $|\lambda_k| \to \infty$；又因分部积分的边界项由 $C(|u(a)|^2+|u(b)|^2)$ 控制，利用 $|u(a)|^2+|u(b)|^2\le\varepsilon\|u'\|_2^2+C_\varepsilon\|u\|_2^2$ 并取充分小的 $\varepsilon$，即知 Rayleigh 商下方有界，故必可重排为 $\lambda_1 < \lambda_2 < \cdots \to +\infty$。 $\blacksquare$

## 14.2 非线性定性理论：不变流形、Lyapunov 方法与分岔

考察自治非线性微分方程 $x' = f(x)$（$f \in C^r(U, \mathbb{R}^n)$，$r \ge 1$，$U \subseteq \mathbb{R}^n$ 开），记其局部相流为 $\varphi_t(x)$。若 $f(x^*) = 0$，称 $x^*$ 为**平衡点（不动点）**。若 Jacobian 矩阵 $A \coloneqq Df(x^*)$ 在虚轴上无特征值（$\sigma(A) \cap i\mathbb{R} = \emptyset$），称 $x^*$ 为**双曲平衡点**。

### 14.2.1 Hartman–Grobman 线性化与不变流形定理

> [!IMPORTANT] 定理 14.7（Hartman–Grobman 拓扑共轭线性化定理）
> 设 $x^*$ 为 $x' = f(x)$（$f \in C^1$）的双曲平衡点，$A = Df(x^*)$。则存在 $x^*$ 的开邻域 $V$、$0 \in \mathbb{R}^n$ 的开邻域 $W$ 与同胚映射 $h : V \to W$（$h(x^*) = 0$），在有定义的时刻范围内将非线性流拓扑共轭于线性化流：
>
> $$
> h\bigl(\varphi_t(x)\bigr) = e^{tA} h(x).
> $$

**核心证明骨架（离散时间-1 映射的压缩构造）**：平移令 $x^* = 0$ 并截断非线性项，考虑时间-$1$ 映射 $F(x) = B x + g(x)$（$B = e^A$ 在单位圆上无特征值，$g$ 有界且 Lipschitz 常数 $\varepsilon$ 充分小）。欲求同胚 $\psi = I + u$ 使 $\psi \circ B = F \circ \psi$，等价于在有界连续映射空间 $C_b(\mathbb{R}^n, \mathbb{R}^n)$ 中求解 $L u \coloneqq u \circ B - B u = g \circ (I + u)$。将 $\mathbb{R}^n$ 按 $B$ 的谱直和分解为收缩与扩张子空间 $E^s \oplus E^u$，选适配范数使 $\alpha = \max(\|B|_{E^s}\|, \|(B|_{E^u})^{-1}\|) < 1$。在两个分支上分别以第 3 章 **Neumann 级数**显式求逆 $L_s^{-1}$ 与 $L_u^{-1}$（得 $\|L^{-1}\| \le \frac{2}{1-\alpha}$），于是方程 $u = L^{-1}(g \circ (I + u))$ 在 $\frac{2\varepsilon}{1-\alpha} < 1$ 时由 **Banach 压缩映射原理**存在唯一解。同样以 $F$ 代替 $L$ 中自变量上的 $B$，方程 $v\circ F-Bv=-g$ 也有唯一的有界连续解，故 $h=I+v$ 满足 $h\circ F=B\circ h$。于是 $L(h\circ\psi-I)=0$，而 $w=\psi\circ h-I$ 满足 $w\circ F-Bw=g\circ(I+w)-g$。由同一压缩估计，两式的有界解均为零，故 $h=\psi^{-1}$。对固定的 $t$，截断流的 $\varphi_{-t}\circ\psi\circ e^{tA}$ 也满足 $\psi$ 的共轭方程，且由变常数公式知它与恒等映射之差有界，故仍等于 $\psi$。限制到截断前后的向量场一致的邻域即得结论。须注意：受特征值共振（如 $\lambda_i = \sum m_j \lambda_j$）制约，共轭映射 $h$ 一般仅为 Hölder 连续而非 $C^1$。

若要追寻光滑几何结构，则需将目光聚焦于切于各谱子空间的**不变流形**。将 $\mathbb{R}^n$ 按 $A = Df(x^*)$ 的广义特征空间分解为 $\mathbb{R}^n = E^s \oplus E^u \oplus E^c$，分别对应 $\operatorname{Re}\lambda < 0$、$\operatorname{Re}\lambda > 0$ 与 $\operatorname{Re}\lambda = 0$。

> [!IMPORTANT] 定理 14.8（稳定、不稳定与中心流形定理）
> 设 $f \in C^r(U, \mathbb{R}^n)$（$r \ge 1$），$f(x^*) = 0$，记 $A = Df(x^*)$。则在 $x^*$ 某小邻域 $V$ 内：
>
> 1. 存在唯一的局部 $C^r$ **强稳定流形** $W_{\mathrm{loc}}^s(x^*)$ 与唯一的局部 $C^r$ **强不稳定流形** $W_{\mathrm{loc}}^u(x^*)$，在 $x^*$ 处分别相切于 $E^s$ 与 $E^u$，且流在其上分别呈指数收缩与指数扩张。具体地，当 $E^s \neq \{0\}$ 时，任取小于 $\min\{-\operatorname{Re}\lambda \mid \lambda \in \sigma(A),\; \operatorname{Re}\lambda < 0\}$ 的正指数率 $\alpha$，均有
>
> $$
> W_{\mathrm{loc}}^s(x^*) = \bigl\{x \in V \;\big|\; \forall t \ge 0,\; \varphi_t(x) \in V \text{ 且 } \sup_{t \ge 0} e^{\alpha t}\|\varphi_t(x) - x^*\| < \infty\bigr\},
> $$
>
>     而 $W_{\mathrm{loc}}^u(x^*)$ 由时间反演 $t \mapsto -t$ 对称刻画；当 $E^s = \{0\}$ 或 $E^u = \{0\}$ 时，对应流形退化为单点 $\{x^*\}$。在双曲平衡点情形 $E^c = \{0\}$ 下，该指数衰减条件自动等价于普通的渐近收敛条件 $\varphi_t(x) \to x^*$，此时 $W_{\mathrm{loc}}^s(x^*)$ 与 $W_{\mathrm{loc}}^u(x^*)$ 亦简称局部稳定流形与局部不稳定流形；而在非双曲情形下，流形之外的轨道仍可能沿中心方向按次指数速率趋于 $x^*$；
> 2. 当 $r < \infty$ 时，存在局部 $C^r$ 不变**中心流形** $W_{\mathrm{loc}}^c(x^*)$ 在 $x^*$ 处相切于 $E^c$（$W_{\mathrm{loc}}^c$ 一般**不唯一**；若 $f \in C^\infty$，则对每个有限 $k \ge 1$ 存在依赖 $k$ 的邻域 $V_k$ 上的 $C^k$ 中心流形，但未必存在局部 $C^\infty$ 中心流形）。当 $E^u = \{0\}$ 时，$x^*$ 在原系统中的稳定性完全等价于流限制在低维中心流形 $W_{\mathrm{loc}}^c$ 上的稳定性（中心流形约化原理）。

#### 例 14.9（中心流形的非唯一性）

  考察平面系统 $x' = -x^2,\; y' = -y$。原点处线性化为 $\operatorname{diag}(0, -1)$，故 $E^c$ 为 $x$ 轴、$E^s$ 为 $y$ 轴。直接积分轨线得 $y = C e^{-1/x}$（$x > 0$）。对任意实常数 $C \in \mathbb{R}$，分段光滑曲线
  
$$
y_C(x) \coloneqq \begin{cases} 0, & x \le 0, \\ C e^{-1/x}, & x > 0 \end{cases}
$$

  皆为 $C^\infty$ 局部不变中心流形且在原点处所有阶 Taylor 展开皆恒为零。这说明中心流形虽不唯一，但在所有有限阶多项式展开上彼此重合，足以用于判定高阶非线性稳定性与局部分岔。

### 14.2.2 Lyapunov 直接稳定性方法与 LaSalle 原理

称平衡点 $x^*$ **Lyapunov 稳定**，若对任意 $\varepsilon > 0$ 存在 $\delta > 0$，使 $\|x - x^*\| < \delta \implies \|\varphi_t(x) - x^*\| < \varepsilon$（$\forall t \ge 0$）；若此外存在 $\delta_0 > 0$ 使 $\|x - x^*\| < \delta_0 \implies \lim_{t\to+\infty}\varphi_t(x) = x^*$，称 $x^*$ **渐近稳定**。（注意：仅具吸引性 $\varphi_t(x) \to x^*$ 并不足以保证 Lyapunov 稳定，轨线可能先远离平衡点再收敛回来。）

> [!IMPORTANT] 定理 14.10（Lyapunov 直接稳定性判准）
> 设 $x^* \in U$ 为 $x' = f(x)$ 的平衡点，$V \in C^1(U, \mathbb{R})$ 满足正定性 $V(x^*) = 0$ 且 $V(x) > 0$（$\forall x \in U \setminus \{x^*\}$）。记 $V$ 沿向量场的轨道导数为 $\dot{V}(x) \coloneqq \nabla V(x)\cdot f(x)$。
>
> 1. 若 $\dot{V}(x) \le 0$（$\forall x \in U$），则 $x^*$ 是 Lyapunov 稳定的；
> 2. 若 $\dot{V}(x) < 0$（$\forall x \in U \setminus \{x^*\}$），则 $x^*$ 是渐近稳定的。

**证明.** **(1) 稳定性。** 任给 $\varepsilon > 0$，缩小 $\varepsilon$ 使闭球 $\overline{B}_\varepsilon(x^*) \subset U$。因球面 $S_\varepsilon \coloneqq \{x \mid \|x - x^*\| = \varepsilon\}$ 紧致且 $V > 0$ 连续，最小值 $m \coloneqq \min_{x \in S_\varepsilon} V(x) > 0$。由 $V(x^*) = 0$ 及连续性，存在 $\delta \in (0, \varepsilon)$ 使对一切 $x \in B_\delta(x^*)$ 均有 $V(x) < m$。对任意 $x_0 \in B_\delta(x^*)$，只要轨线留在 $\overline{B}_\varepsilon(x^*)$ 内即有
  
$$
\frac{\mathrm{d}}{\mathrm{d} t} V\bigl(\varphi_t(x_0)\bigr) = \dot{V}\bigl(\varphi_t(x_0)\bigr) \le 0,
$$

  故 $V(\varphi_t(x_0)) \le V(x_0) < m$，轨线永远无法触及球面 $S_\varepsilon$（由最大存在区间延拓原理，$\varphi_t(x_0)$ 对一切 $t \ge 0$ 均定义且留于 $B_\varepsilon(x^*)$ 内）。

  **(2) 渐近稳定性。** 固定使 $\overline{B}_{\varepsilon_0}(x^*) \subset U$ 的 $\varepsilon_0 > 0$，取 (1) 所得的 $\delta_0 > 0$，使对任意 $x_0 \in B_{\delta_0}(x^*)$ 均有 $\varphi_t(x_0) \in B_{\varepsilon_0}(x^*)$（$\forall t \ge 0$）。函数 $t \mapsto V(\varphi_t(x_0))$ 非负且单调不增，故必存在极限 $L \coloneqq \lim_{t\to+\infty} V(\varphi_t(x_0)) \ge 0$。

  断言 $L = 0$。反证：若 $L > 0$，由 $V$ 连续且 $V(x^*)=0$，存在 $r \in (0, \varepsilon_0)$ 使 $B_r(x^*)$ 上恒有 $V(y) < L$。因为 $V(\varphi_t(x_0)) \ge L$ 对一切 $t \ge 0$ 成立，整条正半轨必滞留于紧环形域 $K \coloneqq \{y \mid r \le \|y - x^*\| \le \varepsilon_0\}$ 内。在紧集 $K$ 上连续函数 $\dot{V}$ 严格负值，故 $-\gamma \coloneqq \max_{y \in K} \dot{V}(y) < 0$。积分即得
  
$$
\begin{aligned}
V\bigl(\varphi_t(x_0)\bigr) &= V(x_0) + \int_0^t \dot{V}\bigl(\varphi_s(x_0)\bigr)\,\mathrm{d} s \\
    &\le V(x_0) - \gamma t \xrightarrow{t\to+\infty} -\infty,
\end{aligned}
$$

  与 $V \ge 0$ 矛盾。故 $L = 0$。最后验证 $\varphi_t(x_0) \to x^*$：对任意 $\eta \in (0, \varepsilon_0)$，记 $m_\eta \coloneqq \min_{\eta \le \|y - x^*\| \le \varepsilon_0} V(y) > 0$。由 $V(\varphi_t(x_0)) \to 0$，存在 $T > 0$ 使 $t \ge T$ 时 $V(\varphi_t(x_0)) < m_\eta$，迫使 $\|\varphi_t(x_0) - x^*\| < \eta$。 $\blacksquare$

> **注 14.11（LaSalle 不变性原理）**：
  实际阻尼力学系统（如 $x'' + c x' + U'(x) = 0$ 配能量 $V = \frac{1}{2}(x')^2 + U(x)$）中，常仅得半负定 $\dot{V} = -c(x')^2 \le 0$（沿 $x' = 0$ 轴为零）。**LaSalle 不变性原理**指出：若正半轨落入紧致正不变集 $\Omega$ 且 $\dot{V} \le 0$，则该轨线的 $\omega$-极限集必包含于 $E \coloneqq \{y \in \Omega \mid \dot{V}(y) = 0\}$ 内的**最大不变子集** $M$ 中。若 $M=\{0\}$，则 $\Omega$ 内的轨线均趋于原点。若 $\Omega$ 还包含原点的邻域且 $V$ 正定，则原点渐近稳定。

### 14.2.3 平面 Poincaré–Bendixson 定理与局部分岔

点 $x_0$ 的 **$\omega$-极限集**定义为 $\omega(x_0) \coloneqq \{y \in U \mid \exists t_k \to +\infty,\; \varphi_{t_k}(x_0) \to y\}$；若正半轨包含于 $U$ 内某紧集中，则 $\omega(x_0)$ 非空、紧致、连通且流不变。在二维平面中，Jordan 曲线定理（任何简单闭曲线将平面分割为内外两个不连通区域）对光滑自治流施加了很强的拓扑限制：

> [!IMPORTANT] 定理 14.12（Poincaré–Bendixson 定理）
> 设 $f \in C^1(U, \mathbb{R}^2)$（$U \subseteq \mathbb{R}^2$ 开）。若轨线的正半轨 $\gamma^+(x_0)$ 滞留于 $U$ 内某紧集 $K$ 中，且其 $\omega$-极限集 $\omega(x_0)$ 不含任何平衡点，则 $\omega(x_0)$ 必为一条**周期轨道**（若 $\gamma^+(x_0)$ 本身非周期，则称为**极限环**）。

**几何机制**：在任一非平衡点 $p \in \omega(x_0)$ 处作横截弧段 $\Sigma$。由流盒定理，轨线 $\gamma^+(x_0)$ 必沿单调序列 $p_1, p_2, \dots \in \Sigma$ 依次单向穿越 $\Sigma$（一段轨线与 $\Sigma$ 围成的 Jordan 闭环构成不可逆“陷阱区域”）。故若点 $q \in \omega(x_0)$ 所在轨线再次切过 $\Sigma$，只能重合于同一点，从而封闭为周期轨道；进一步由连通性知整条 $\omega(x_0)$ 即该周期轨道。由此可见，**二维光滑自治常微分方程不会出现混沌行为**；混沌吸引子（如 Lorenz 吸引子）所需的最低自治连续维数为 $n = 3$。

当参数 $\mu \in \mathbb{R}$ 穿过临界值 $\mu_0$ 导致平衡点失去双曲性（特征值穿越虚轴），相图拓扑结构发生质变，称为**局部分岔**：

- **单实特征值过零**：标准一维中心流形范式包括**鞍结分岔** $x' = \mu - x^2$（$\mu < 0$ 无平衡点，$\mu > 0$ 出现一稳一不稳平衡点对）与**叉式分岔** $x' = \mu x - x^3$（$\mu > 0$ 时出现双稳态）。
- **共轭纯虚特征值横截穿越虚轴**：产生周期振荡。

> [!IMPORTANT] 定理 14.13（Poincaré–Andronov–Hopf 极限环分岔定理）
> 设平面参数系统 $x' = f(x, \mu)$（$f \in C^5$）满足 $f(0, \mu) \equiv 0$，线性化 $D_x f(0, \mu)$ 在 $\mu = 0$ 附近有共轭复特征值 $\lambda(\mu) = \alpha(\mu) \pm i\omega(\mu)$，满足：
>
> 1. **纯虚与横截条件**：$\alpha(0) = 0$，$\omega(0) = \omega_0 > 0$，$\alpha'(0) \neq 0$；
> 2. **非退化性**：极坐标范式 $r' = \alpha(\mu) r + \ell_1(\mu) r^3 + O(r^5)$ 的第一 Lyapunov 系数 $\ell_1(0) \neq 0$。
>
>   则在 $\mu = 0$ 邻域内满足 $\alpha'(0)\ell_1(0)\mu < 0$ 的一侧分岔出唯一一族周期轨道，振幅为 $r(\mu) = \sqrt{-\alpha'(0)\mu / \ell_1(0)} + O(|\mu|)$，周期为 $T(\mu) = 2\pi/\omega_0 + O(|\mu|)$。特别地，当 $\alpha'(0) > 0$ 且 $\ell_1(0) < 0$ 时（**超临界 Hopf 分岔**），原点在 $\mu > 0$ 失稳并生出稳定极限环。

### 14.2.4 奇异摄动、WKB 渐近与 Poincaré–Dulac 正规形

实际分析与物理模型常含小参数 $0 < \varepsilon \ll 1$ 或高阶非线性微扰，三类基本渐近约化方法将复杂微分方程转化为可显式把握的标准模型。

**一、奇异摄动与边界层匹配渐近**。当小参数 $\varepsilon$ 乘在方程最高阶导数上时，令 $\varepsilon = 0$ 会降低方程阶数并丢失边值条件，构成**奇异摄动**（singular perturbation）。以二阶边值问题

$$
\varepsilon u''(x) + a(x)u'(x) + b(x)u(x) = 0, \qquad u(0) = \alpha,\quad u(1) = \beta
$$

为例（设 $a(x) \ge a_0 > 0$ 于 $[0, 1]$）。在远离 $x = 0$ 的**外区域**，作正则展开 $u_{\mathrm{out}}(x) \sim u_0(x) + \varepsilon u_1(x) + \cdots$，首阶满足退化一阶方程 $a(x)u_0' + b(x)u_0 = 0$ 并只能满足右端条件 $u_0(1) = \beta$。因左端条件 $u_0(0) \neq \alpha$ 失配，解在 $x = 0$ 附近形成厚度 $O(\varepsilon)$ 的急剧过渡区，称为**边界层**（boundary layer）。引入拉伸内变量 $X \coloneqq x / \varepsilon$，原方程改写为 $U''(X) + a(\varepsilon X)U'(X) + \varepsilon b(\varepsilon X)U(X) = 0$，首阶**内解**满足 $U_0'' + a(0)U_0' = 0$ 与 $U_0(0) = \alpha$，即 $U_0(X) = C + (\alpha - C)e^{-a(0)X}$。按**匹配渐近展开**（matched asymptotic expansions）原则，令内解外极限与外解内极限相合：

$$
\lim_{X \to +\infty} U_0(X) = \lim_{x \to 0^+} u_0(x) \implies C = u_0(0).
$$

叠加内外解并减去公共匹配值 $u_0(0)$，即得在 $[0, 1]$ 上一致有效的首阶合成近似 $u_{\mathrm{comp}}(x) = u_0(x) + (\alpha - u_0(0))e^{-a(0)x/\varepsilon} + O(\varepsilon)$。在非线性快慢动力系统 $\dot{x} = f(x, y),\; \varepsilon\dot{y} = g(x, y)$ 中，退化极限 $g(x, y) = 0$ 定义临界流形；当法向 Jacobian $D_y g$ 双曲时，Fenichel 几何奇异摄动理论保证对充分小 $\varepsilon > 0$ 存在附近保持不变的慢流形，将边界层直觉推广至高维相空间。

**二、WKB 渐近展开与半经典桥接**。考虑高频振荡或半经典 Schrödinger 型方程

$$
\varepsilon^2 u''(x) + Q(x)u(x) = 0 \qquad (0 < \varepsilon \ll 1,\; Q \in C^2).
$$

代入 **WKB 渐近形式**（Wentzel–Kramers–Brillouin ansatz）$u(x) \sim \exp\!\bigl(\frac{1}{\varepsilon}\sum_{k=0}^\infty \varepsilon^k S_k(x)\bigr)$，求导消去指数因子后按 $\varepsilon$ 的幂次逐阶收集系数：

- $O(\varepsilon^0)$ 阶给出**程函方程**（eikonal equation）$(S_0')^2 + Q(x) = 0$，在振荡区 $Q(x) > 0$ 解得 $S_0(x) = \pm i\int_{x_0}^x \sqrt{Q(s)}\,\mathrm{d} s$；
- $O(\varepsilon^1)$ 阶给出**输运方程**（transport equation）$2 S_0' S_1' + S_0'' = 0$，积分得 $S_1(x) = -\frac{1}{2}\ln|S_0'(x)| = -\frac{1}{4}\ln|Q(x)|$。

由此在不含零点的区域（$Q(x) > 0$）获得首阶 WKB 近似：

$$
u_{\mathrm{WKB}}(x) \sim Q(x)^{-1/4}\exp\!\left(\pm\frac{i}{\varepsilon}\int_{x_0}^{x} \sqrt{Q(s)}\,\mathrm{d} s\right),
$$

而在禁区 $Q(x) < 0$ 中则呈现指数衰减/增长 $|Q(x)|^{-1/4}\exp(\pm\frac{1}{\varepsilon}\int |Q|^{1/2}\,\mathrm{d} s)$。在**简单转折点** $Q(x_*) = 0$、$Q'(x_*)\ne0$ 处，振幅 $|Q|^{-1/4}$ 发散，需在 $x_*$ 邻域作线性近似 $Q(x) \approx Q'(x_*)(x - x_*)$ 并借 Airy 方程 $Y'' - zY = 0$ 的渐近公式连接两侧 WKB 解（由此在双转折点势阱中导出 Bohr–Sommerfeld 半经典量子化条件）。此处小参数 $\varepsilon$ 正对应第 18 章的半经典参数 $h$，而程函方程与输运方程将在第 18 章推广为高维相空间上的半经典拟微分算子主符号与双特征线奇性传播方程。

**三、Poincaré–Dulac 正规形理论**。在非双曲或共振平衡点附近，Hartman–Grobman 拓扑线性化失效或无法保持光滑性；**正规形理论**通过近恒等光滑坐标变换尽可能消除非线性项，仅保留由特征值代数共振锁定的核心项（例如定理 14.13 中的 Hopf 极坐标范式）。

> [!IMPORTANT] 定理 14.14（Poincaré–Dulac 共振正规形定理）
> 考察原点邻域内的自治系统 $x' = Ax + f(x)$，其中 $f(x) = O(|x|^2)$ 要么是 $\mathbb{C}^n$ 上的局部全纯映射，要么是由 $\mathbb{R}^n$ 上实 $C^\infty$ 系统的 Taylor 展开经特征基复化至 $\mathbb{C}^n$ 所得的映射。设 $A$ 在 $\mathbb{C}^n$ 上可对角化且特征值为 $\lambda = (\lambda_1, \dots, \lambda_n)$，取特征基使 $A = \operatorname{diag}(\lambda_1, \dots, \lambda_n)$。对多重指标 $m = (m_1, \dots, m_n) \in \mathbb{N}_0^n$（$|m| \ge 2$）与分量 $j \in \{1, \dots, n\}$，若满足**共振关系**
>
> $$
> \lambda_j = m \cdot \lambda \coloneqq \sum_{k=1}^{n} m_k \lambda_k,
> $$
>
>   则称向量单项式 $x^m e_j$ 为**共振单项式**（resonant monomial）。对任意正整数 $N \ge 2$，存在近恒等多项式坐标变换 $x = y + P(y)$（$P(y) = O(|y|^2)$），将原系统化为
>
> $$
> y' = Ay + w(y) + O(|y|^{N+1}),
> $$
>
>   其中 $w(y)$ 仅由次数介于 $2$ 与 $N$ 之间的共振单项式线性组合而成。

**逐阶同调方程约化.** 按齐次次数 $k = 2, 3, \dots, N$ 归纳。设已将低于 $k$ 阶的非共振项消除，当前方程为 $x' = Ax + w_{<k}(x) + f_k(x) + O(|x|^{k+1})$，其中 $f_k$ 为 $k$ 次齐次向量多项式。作变换 $x = y + h_k(y)$（$h_k$ 待定 $k$ 次齐次多项式），代入并保留至 $k$ 阶，比较齐次项系数即得**同调方程**（homological equation）：
  
$$
L_A(h_k)(y) \coloneqq Dh_k(y)\,Ay - A\,h_k(y) = f_k(y) - w_k(y).
$$

  直接对单项式基元 $y^m e_j$（$|m| = k$）作用线性算子 $L_A$：
  
$$
L_A(y^m e_j) = (m \cdot \lambda - \lambda_j)\,y^m e_j.
$$

  因此 $L_A$ 在 $k$ 次齐次向量多项式空间上自动对角化，特征值恰为 $m \cdot \lambda - \lambda_j$。对一切非共振项（$m\cdot\lambda - \lambda_j \neq 0$），取 $h_k$ 的对应系数为 $(m\cdot\lambda - \lambda_j)^{-1}$ 倍的 $f_k$ 系数即可将其精确消去；仅在共振核 $\ker L_A$（$m\cdot\lambda = \lambda_j$）中保留余项 $w_k$。重复至 $k = N$ 即证。 $\blacksquare$

正规形定理直接揭示了局部分岔与 KAM 小分母的统一根源：(1) 在定理 14.13 的 Hopf 临界点处，$\lambda_{1,2} = \pm i\omega_0$ 满足恒定共振 $i\omega_0 = (p+1)(i\omega_0) + p(-i\omega_0)$（$p \ge 1$），因此在复坐标 $z = x_1 + i x_2$ 下，全部偶数次项均可消去，仅存奇数次共振项 $z' = i\omega_0 z + c_1 z|z|^2 + c_2 z|z|^4 + \cdots$，化为极坐标即得 $r' = \operatorname{Re}(c_1)r^3 + O(r^5)$；(2) 若原系统全纯解析，且 $\lambda$ 无共振并位于 $\{\lambda_j\}$ 凸包不含原点的 **Poincaré 域**，则 $|m\cdot\lambda - \lambda_j|$ 一致远离零，由 Poincaré 线性化定理可知形式级数收敛为局部解析线性化；而对处于原点落入凸包内的 **Siegel 域**的解析系统，例如保守哈密顿系统，即便无精确共振，分母 $|m\cdot\lambda - \lambda_j|$ 仍可任意趋近于零，须借助 Diophantine 条件与快速迭代控制小分母——这正是下文定理 14.19（KAM 理论）的核心主题。

## 14.3 光滑动力系统、符号动力学与混沌

借助 Poincaré 截面映射，连续流的高维复杂行为常化归为离散微分同胚 $f : M \to M$ 的迭代。混沌的本质在于**局部指数拉伸与全局折叠回注**的结合。

### 14.3.1 Smale 马蹄与符号动力学共轭

> [!NOTE] 定义 14.15（Smale 马蹄与双向移位空间）
> 考察单位正方形 $Q = [0, 1]^2$ 上的光滑映射 $f$：先将 $Q$ 沿水平方向一致压缩（因子 $\lambda < \frac{1}{2}$）、沿竖直方向一致拉伸（因子 $\mu > 2$），再弯曲成马蹄形叠回 $Q$ 上，使 $f(Q) \cap Q$ 由两条不相交的竖直带 $V_0, V_1$ 组成，而其原像 $Q \cap f^{-1}(Q) = H_0 \cup H_1$ 为两条不相交的水平带。定义最大不变集 $\Lambda \coloneqq \bigcap_{n \in \mathbb{Z}} f^n(Q)$。另一方面，定义**双向符号空间** $\Sigma_2 \coloneqq \{0, 1\}^\mathbb{Z}$，配乘积度量
>
> $$
> d(s, t) \coloneqq \sum_{k \in \mathbb{Z}} \frac{|s_k - t_k|}{2^{|k|}},
> $$
>
>   以及**左移位同胚** $\sigma : \Sigma_2 \to \Sigma_2$，$(\sigma s)_k \coloneqq s_{k+1}$。

在几何上，$\Lambda$ 同胚于两个 Cantor 集的直积（故紧致、完全不连通且不可数）。定义行程编码映射 $h : \Lambda \to \Sigma_2$：$(h(x))_k = j \iff f^k(x) \in H_j$（$j \in \{0, 1\},\; k \in \mathbb{Z}$）。由于水平向一致压缩而竖直向一致拉伸，每个符号序列对应嵌套收缩闭矩形的唯一交点，故 $h$ 为**同胚**，且满足**拓扑共轭** $h \circ f|_\Lambda = \sigma \circ h$。由此，马蹄上的动力学性质可直接归结为移位映射 $\sigma$ 的性质：

> [!IMPORTANT] 命题 14.16（移位映射 $\sigma$ 的严格混沌性）
> 动力系统 $(\Sigma_2, \sigma)$ 同时具备 Devaney 混沌的三项特征：
>
> 1. **周期轨道稠密**：周期点集在 $\Sigma_2$ 中稠密（且对任意 $m \ge 1$ 恰有 $2^m$ 个满足 $\sigma^m s = s$ 的点）；
> 2. **拓扑传递性**：存在点 $s^* \in \Sigma_2$ 使其轨道 $\{\sigma^n s^* \mid n \in \mathbb{Z}\}$ 在 $\Sigma_2$ 中稠密；
> 3. **初值敏感依赖性**：对任意 $s \in \Sigma_2$ 与任意 $\delta > 0$，存在 $t \in \Sigma_2$ 满足 $d(s, t) < \delta$，却存在 $N \ge 0$ 使 $d(\sigma^N s, \sigma^N t) \ge 1$。

**证明.** (1) 任取 $s \in \Sigma_2$ 与 $\varepsilon > 0$，选 $N$ 使 $\sum_{|k|>N} 2^{-|k|} < \varepsilon$。将中心字 $(s_{-N}, \dots, s_N)$ 周期延拓为周期 $2N+1$ 的序列 $\tilde{s}$，则 $\sigma^{2N+1}\tilde{s} = \tilde{s}$ 且 $d(s, \tilde{s}) < \varepsilon$。
  (2) 将全体有限长度的二进制字（共可数个：先长 $1$，再长 $2$，依此类推）依次拼接成一个单向无限序列并对称补足负指标得 $s^* \in \Sigma_2$。任意开球均包含某个由有限中心字 $w = (w_{-N}, \dots, w_N)$ 决定的柱集；因 $w$ 必出现在 $s^*$ 某位置 $m$ 处，移位 $\sigma^{m+N} s^*$ 便落入该柱集。
  (3) 取 $N$ 使 $2^{-N} < \delta$。构造 $t$ 与 $s$ 仅在第 $N$ 位相反（$t_N = 1 - s_N$），则 $d(s, t) = 2^{-N} < \delta$；然而 $N$ 步移位后 $(\sigma^N s)_0 = s_N \neq t_N = (\sigma^N t)_0$，故 $d(\sigma^N s, \sigma^N t) \ge 1$。 $\blacksquare$

### 14.3.2 一致双曲、Anosov 映射、Lyapunov 指数与拓扑熵

> [!NOTE] 定义 14.17（Anosov 微分同胚）
> 紧致光滑流形 $M$（配黎曼度量）上的微分同胚 $f : M \to M$ 称为 **Anosov 微分同胚**（全流形一致双曲），若存在连续且 $Df$-不变的切丛直和分解 $TM = E^s \oplus E^u$ 及常数 $C \ge 1,\; \lambda \in (0, 1)$，使对一切 $x \in M$ 与 $n \ge 0$ 有
>
> $$
> \|Df^n_x v\| \le C\lambda^n \|v\| \; (v \in E^s_x), \quad
>     \|Df^{-n}_x w\| \le C\lambda^n \|w\| \; (w \in E^u_x).
> $$

#### 例 14.18（Arnold 猫映射与精确 Lyapunov 指数）

  二维环面 $\mathbb{T}^2 = \mathbb{R}^2 / \mathbb{Z}^2$ 上由幺模整数矩阵
  
$$
A = \begin{pmatrix} 2 & 1 \\ 1 & 1 \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})
$$

  诱导的自同构 $f_A([x]) = [Ax]$ 是最经典的保面积 Anosov 微分同胚。因 $A$ 对称且 $\det A = 1$、$\operatorname{tr} A = 3$，其特征值与特征方向全局恒定：
  
$$
\lambda_\pm = \frac{3 \pm \sqrt{5}}{2}, \qquad \lambda_+ > 1 > \lambda_- = \lambda_+^{-1} > 0,
$$

  对应正交的稳定与不稳定特征线（斜率分别为 $-\frac{1+\sqrt{5}}{2}$ 与 $\frac{\sqrt{5}-1}{2}$）。由于斜率为无理数，两条特征叶层在 $\mathbb{T}^2$ 上每一片叶都**稠密缠绕**；而所有有理点 $\mathbb{Q}^2/\mathbb{Z}^2$ 均为周期点，构成稠密周期轨道集。沿不稳定与稳定方向的精确 **Lyapunov 指数**恰为
  
$$
\chi_\pm = \lim_{n \to \infty} \frac{1}{n} \ln \|A^n v_\pm\| = \pm \ln\frac{3 + \sqrt{5}}{2} \approx \pm 0.96242365.
$$

对一般流 $\varphi_t$（或微分同胚 $f$），轨道沿切向量 $v \in T_x M \setminus \{0\}$ 的指数分离率由 **Lyapunov 指数** $\chi(x, v) \coloneqq \limsup_{t\to+\infty} \frac{1}{t} \ln \|D\varphi_t(x)v\|$ 衡量（在保测遍历情形下，Oseledets 乘性遍历定理保证该极限几乎处处存在，与卷七第 1 章遍历理论直接贯通）。衡量系统轨道总复杂度的拓扑不变量则是 **Bowen–Dinaburg 拓扑熵**：对紧致度量空间 $(X, d)$ 上的连续自映射 $f$，定义 $n$-步动态度量 $d_n(x, y) \coloneqq \max_{0 \le k < n} d(f^k x, f^k y)$，记 $s(n, \varepsilon)$ 为 $(X, d_n)$ 中 $\varepsilon$-分离子集（任意两点 $d_n$-距离 $> \varepsilon$）的最大基数，定义

$$
h_{\mathrm{top}}(f) \coloneqq \lim_{\varepsilon \to 0^+} \limsup_{n \to \infty} \frac{1}{n} \ln s(n, \varepsilon).
$$

直观而言，拓扑熵量化了随时间流逝能分辨出的不同轨道数目的指数增长率：对移位映射有 $h_{\mathrm{top}}(\sigma|_{\Sigma_2}) = \ln 2$；对 Arnold 猫映射有 $h_{\mathrm{top}}(f_A) = \ln\lambda_+ = \chi_+ = \ln\frac{3+\sqrt{5}}{2}$——这也是 Pesin 熵公式（对紧流形上 $C^2$ 微分同胚与关于黎曼体积绝对连续的不变概率测度 $\mu$，有 $h_\mu(f) = \int \sum_{\chi_i(x) > 0} \chi_i(x) m_i(x)\,\mathrm{d}\mu(x)$；测度熵与变分原理详见卷七第 1 章卷七第 1 章 KS 熵定义 与卷七第 1 章 SMB/变分原理）的典型例子。

### 14.3.3 保守哈密顿系统的 KAM 环面保持理论掠影

与耗散奇异吸引子和 Anosov 全局混沌形成鲜明对比的，是保守哈密顿力学的准周期世界（详参卷五第 8 章辛流形与 Liouville–Arnold 完全可积定理）。在作用-角坐标 $(I, \theta) \in D \times \mathbb{T}^n$ 中，完全可积哈密顿系统 $H_0(I)$ 满足 $I' = 0,\; \theta' = \omega(I) \coloneqq \nabla H_0(I)$，相空间被叶状分解为不变 $n$-维环面 $\mathbb{T}^n_I$，其上做线性准周期流。当施加微小解析微扰

$$
H(I, \theta) = H_0(I) + \varepsilon H_1(I, \theta)
$$

时，经典摄动级数展开中不可避免地出现形如 $\frac{1}{i k \cdot \omega(I)}$（$k \in \mathbb{Z}^n \setminus \{0\}$）的**小分母**（small divisors）。当 $n\ge 2$ 时，各共振超平面 $k\cdot\omega=0$ 的并在频率空间中稠密。

> [!IMPORTANT] 定理 14.19（KAM 环面保持定理（Kolmogorov–Arnold–Moser））
> 设 $H_0(I)$ 与微扰 $H_1(I, \theta)$ 在有界开域 $D \subset \mathbb{R}^n$ 闭包 $\overline{D} \times \mathbb{T}^n$ 的某邻域上实解析，且 $H_0$ 在 $\overline{D}$ 上满足非退化扭转条件 $\det\!\bigl(\frac{\partial^2 H_0}{\partial I^2}\bigr) \neq 0$。固定 $\tau > n - 1$，对 $\gamma > 0$ 记满足 **Diophantine 无理条件**与边界距条件
>
> $$
> |k \cdot \omega(I)| \ge \frac{\gamma}{|k|^\tau} \quad (\forall k \in \mathbb{Z}^n \setminus \{0\}), \qquad \operatorname{dist}(I, \partial D) \ge \gamma
> $$
>
>   的强非共振作用集为 $D_\gamma \subseteq D$。则存在 $\varepsilon_0(\gamma) > 0$，使得对一切 $|\varepsilon| < \varepsilon_0(\gamma)$，所有对应 $I \in D_\gamma$ 的未微扰环面仅发生微小光滑形变而保持为微扰系统的不变准周期环面；且随着 $\gamma \to 0^+$（相应 $\varepsilon \to 0$），被共振破坏或邻近边界的环面集合测度趋于零。

KAM 理论通过二次收敛的 Newton–Nash 迭代控制小分母发散，揭示了保守相空间的混合结构：共振区域附近可能出现 Smale 马蹄与 Arnold 扩散等混沌现象，而正 Lebesgue 测度的 Cantor 环面家族则保持稳定。

## 14.4 数值实验：Van der Pol 极限环、倍周期分岔与 Lorenz 指数

本节以可执行数值实验打通本章三大板块：观察 Van der Pol 振子的非零轨道趋于稳定极限环、扫描 Logistic 映射的倍周期分岔与正 Lyapunov 指数，并用 **Benettin 切空间 QR 重正交化算法**精确计算 Lorenz 奇异吸引子的全部三个 Lyapunov 指数并校核 Liouville 迹和恒等式。

——

#### Python / NumPy / SciPy：极限环、分岔与 Lorenz Lyapunov 谱

```python
import numpy as np
from scipy.integrate import solve_ivp

def demo_vdp_limit_cycle() -> None:
    mu = 1.0
    def vdp(t, z):
        return [z[1], mu * (1.0 - z[0] ** 2) * z[1] - z[0]]
    amps = []
    # 从极限环内外两个初值出发, 验证收敛至同一稳定振幅
    for z0 in ([0.1, 0.0], [3.5, 0.0]):
        sol = solve_ivp(vdp, [0.0, 60.0], z0,
                        rtol=1e-9, atol=1e-11, max_step=0.02)
        amps.append(float(np.max(np.abs(sol.y[0, sol.t > 40.0]))))
    sol_ev = solve_ivp(vdp, [0.0, 60.0], [2.0, 0.0],
                       rtol=1e-9, atol=1e-11,
                       events=lambda t, z: z[1])
    tp = sol_ev.t_events[0]
    period = float(tp[-1] - tp[-3])
    print(f"VdP amps: {amps[0]:.5f}, {amps[1]:.5f}; T={period:.5f}")

def demo_logistic_lyapunov() -> None:
    # 扫描 Logistic 映射倍周期分岔与正 Lyapunov 混沌阈值
    for r in [2.8, 3.2, 3.5, 4.0]:
        x = 0.2
        for _ in range(1000):
            x = r * x * (1.0 - x)
        orbit, acc = [], 0.0
        for _ in range(4000):
            x = r * x * (1.0 - x)
            orbit.append(x)
            acc += np.log(abs(r * (1.0 - 2.0 * x)) + 1e-15)
        per = len(np.unique(np.round(orbit[-200:], 5)))
        print(f"Logistic r={r:.1f}: per={per:3d}, chi={acc/4000:+.5f}")

def demo_lorenz_lyapunov() -> None:
    sigma, rho, beta = 10.0, 28.0, 8.0 / 3.0
    def lorenz_tan(t, state):
        x, y, z = state[:3]
        V = state[3:].reshape((3, 3))
        dx = np.array([sigma * (y - x),
                       x * (rho - z) - y,
                       x * y - beta * z])
        J = np.array([[-sigma, sigma, 0.0],
                      [rho - z, -1.0, -x],
                      [y, x, -beta]])
        return np.concatenate([dx, (J @ V).ravel()])

    # 先沿轨线预热至奇异吸引子
    s0 = solve_ivp(
        lambda t, s: [sigma * (s[1] - s[0]),
                      s[0] * (rho - s[2]) - s[1],
                      s[0] * s[1] - beta * s[2]],
        [0.0, 20.0], [1.0, 1.0, 1.0], rtol=1e-8, atol=1e-10
    )
    x, Q = s0.y[:, -1], np.eye(3)
    dt, steps = 0.05, 1600
    log_sum = np.zeros(3)
    # Benettin 切空间定期 QR 重正交化累加伸缩对数
    for _ in range(steps):
        y0 = np.concatenate([x, Q.ravel()])
        sol = solve_ivp(lorenz_tan, [0.0, dt], y0,
                        rtol=1e-7, atol=1e-9)
        ye = sol.y[:, -1]
        x = ye[:3]
        Q, R = np.linalg.qr(ye[3:].reshape((3, 3)))
        log_sum += np.log(np.abs(np.diag(R)))
    exps = log_sum / (steps * dt)
    tr_ex = -(sigma + 1.0 + beta)
    print(f"Lorenz chi=({exps[0]:+.4f}, {exps[1]:+.4f}, "
          f"{exps[2]:+.4f}), sum={exps.sum():.4f} (exact {tr_ex:.4f})")

if __name__ == "__main__":
    demo_vdp_limit_cycle()
    demo_logistic_lyapunov()
    demo_lorenz_lyapunov()
```

  **现象解读**：
  (1) Van der Pol 振子（$\mu = 1$）无论从环内 $(0.1, 0)$ 还是环外 $(3.5, 0)$ 出发，均精确趋向同一极限环，振幅 $A \approx 2.00862$、周期 $T \approx 6.66329$，印证 Poincaré–Bendixson 机制。
  (2) Logistic 映射在 $r = 2.8, 3.2, 3.5$ 依次展现周期 $1, 2, 4$（$\chi < 0$），在 $r = 4.0$ 进入满混沌状态，实测 $\chi \approx +0.69301$ 与拓扑熵精确值 $\ln 2 \approx 0.69315$ 高度吻合。
  (3) Lorenz 系统切空间 QR 重正交化给出全部三个 Lyapunov 指数 $(+0.9026,\, -0.0112,\, -14.5581)$——一正（混沌拉伸）、一近零（沿流切向中性）、一强负（法向耗散收缩），且三者之和 $-13.6667$ 与 Liouville 迹公式 $-(\sigma + 1 + \beta) = -41/3 \approx -13.6667$ 精确一致。

——

> [!NOTE] 多维视角贯通：动力系统与全卷分析链条的枢纽
> - **算子谱与 PDE 桥梁**：Sturm–Liouville 借由 Green 函数把二阶 ODE 边值谱转化为第 12 章紧自伴算子，直接预示第 16 章高维椭圆特征值展开与分离变量法。
> - **拓扑与遍历双重视角**：本章从拓扑动力学（Smale 马蹄、Anosov 叶层、拓扑熵）出发；卷七第 1 章将引入不变测度、Birkhoff 遍历定理与测度熵，完成从拓扑混沌到统计遍历的跃迁。
> - **辛几何与数值积分接口**：Liouville 保体积与 KAM 环面直接对接卷五第 8 章辛力学；而维持长时间环面结构而不出现人工能量漂移，则驱动卷十第 7 章辛几何积分器的设计。

## 本章习题

1. **14.1** **[基础]**
    对常矩阵 $A = \begin{pmatrix} -1 & 1 \\ 0 & -1 \end{pmatrix}$ 与 $B = \begin{pmatrix} -\alpha & -\omega \\ \omega & -\alpha \end{pmatrix}$（$\alpha, \omega \in \mathbb{R}$），显式计算矩阵指数 $e^{tA}$ 与 $e^{tB}$，并直接验证 Liouville 公式 $\det(e^{tA}) = e^{t\operatorname{tr} A}$ 与 $\det(e^{tB}) = e^{t\operatorname{tr} B}$。
2. **14.2** **[基础]**
    考察 $[0, 1]$ 上的正则 Sturm–Liouville 边值问题 $-u'' = \lambda u$，配 Robin 边值条件 $u(0) = 0$ 与 $u'(1) + u(1) = 0$。
    
   (a) 通过分部积分证明所有特征值均严格大于零（$\lambda > 0$）；
   (b) 推导特征值满足的超越方程 $\tan\sqrt{\lambda} = -\sqrt{\lambda}$，并证明第 $n$ 个特征值满足渐近估计 $\lambda_n = \bigl(n - \frac{1}{2}\bigr)^2\pi^2 + O(1)$（$n \to \infty$）。
3. **14.3** **[进阶]**
    考察非线性阻尼振子（Liénard 型方程）$x'' + g(x') + h(x) = 0$，其中 $g, h \in C^1(\mathbb{R})$ 满足 $v g(v) > 0$（$\forall v \neq 0$）、$x h(x) > 0$（$\forall x \neq 0$），且势能 $H(x) \coloneqq \int_0^x h(s)\,\mathrm{d} s \to +\infty$（$|x| \to \infty$）。取能量函数 $V(x, v) = \frac{1}{2}v^2 + H(x)$，利用定理 14.10 与 LaSalle 不变性原理证明原点 $(0, 0)$ 是全局渐近稳定的。
4. **14.4** **[进阶]**
    
   (a) （**Bendixson 判准**）设 $U \subseteq \mathbb{R}^2$ 单连通，$f \in C^1(U, \mathbb{R}^2)$ 且散度 $\operatorname{div} f$ 在 $U$ 上严格保号（恒正或恒负）。利用 Green 公式证明 $x' = f(x)$ 在 $U$ 内不存在任何非常值周期轨道，并据此断定 $x' = y,\; y' = -x - (1 + x^2)y$ 无极限环。
   (b) 将参数平面系统 $x' = \mu x - y - x(x^2+y^2),\; y' = x + \mu y - y(x^2+y^2)$ 化为极坐标 $(r, \theta)$，精确求解 $\mu > 0$ 时的超临界 Hopf 极限环并验证其指数轨道稳定性。
5. **14.5** **[挑战]**
    （**二维无迹周期系统的 Hill 判别式**）设 $A \in C(\mathbb{R}, M_2(\mathbb{R}))$ 为 $T$-周期矩阵且满足 $\operatorname{tr} A(t) \equiv 0$（例如 Hill / Mathieu 方程 $u'' + p(t)u = 0$ 的一阶化）。记主基本解矩阵在周期末端的值为单值矩阵 $M = \Phi(T)$，定义 **Hill 判别式** $\Delta \coloneqq \operatorname{tr} M$。
    
   (a) 利用定理 14.1 证明 $\det M = 1$，并写出 $M$ 的特征多项式 $\mu^2 - \Delta \mu + 1 = 0$；
   (b) 证明：若 $|\Delta| > 2$，系统必存在指数增长的无界解（参量共振失稳）；若 $|\Delta| < 2$，则 $M$ 有共轭单位圆特征值 $e^{\pm i\theta}$（$\theta \in (0, \pi)$），所有解对一切 $t \in \mathbb{R}$ 均一致有界。
6. **14.6** **[编程]**
    编写 Python 脚本：(a) 用 `scipy.integrate.solve_ivp` 数值积分 Mathieu 方程 $u'' + (\delta + \varepsilon \cos 2t)u = 0$ 在周期 $[0, \pi]$ 上的单值矩阵 $M$，检验 $\det M = 1$ 并计算 Hill 判别式 $\Delta = \operatorname{tr} M$，对照 $(\delta, \varepsilon) = (1.0, 0.5)$（共振失稳）与 $(2.0, 0.5)$（稳定）；(b) 沿 Arnold 猫映射矩阵 $A = \begin{psmallmatrix}2 & 1 \\ 1 & 1\end{psmallmatrix}$ 对非特征初向量迭代重归一化，数值验证其最大 Lyapunov 指数精确逼近 $\ln\frac{3+\sqrt{5}}{2}$。
