# 第 8 章 二次型约化、Hasse–Minkowski 局部整体原理与 Siegel 质量公式

> [!TIP] 从 Gauss 二元型约化到全部完备化上的局部–整体合流
> 二次型把代数结构（双线性型与 Witt 环，回调卷四第 1 章）、局部域（第 1 章 ${\mathbb{Q}}_p$ 与 Hensel 引理）与几何数论（第 7 章逐次极小与 Minkowski 约化）编织为一体：
>
> 1. 在二维正定整二次型中，$\mathrm{SL}_2({\mathbb{Z}})$ 约化域给出类数 $h(D)$ 有限性与窄理想类群同构，而 Gauss 复合律经 Bhargava $2\times 2\times 2$ 立方体展现惊人的对称美；
> 2. 在高维中，Jacobi $\theta$-函数的模变换直接强制正定偶幺模格仅在 $8 \mid n$ 时存在（$E_8$、$E_8^2/D_{16}^+$、$24$ 个 Niemeier 格及唯一无根格 Leech $\Lambda_{24}$）；
> 3. 通过局部 Hilbert 符号（含 $p=2$ 特殊分支）与 Hilbert 互反律，完整证明 **Hasse–Minkowski 局部–整体定理**并导出 Legendre 三平方和与 Lagrange 四平方和定理；
> 4. 最后引入属（genus）与 **Smith–Minkowski–Siegel 质量公式**，精确计算偶幺模格自同构加权质量并桥接 Adèle Tamagawa 数 $\tau(\mathrm{SO}(Q)) = 2$。

## 8.1 二元整二次型 Gauss 约化与复合律

考虑二元整系数二次型 $Q(x, y) = a x^2 + b xy + c y^2$（$a, b, c \in {\mathbb{Z}}$），其**判别式**定义为 $D \coloneqq b^2 - 4ac$。若 $\gcd(a, b, c) = 1$ 则称 $Q$ **本原**（primitive）；若 $D < 0$ 且 $a > 0$，则 $Q$ 正定。群 $\mathrm{SL}_2({\mathbb{Z}})$ 通过线性代换 $(x, y)^\top \mapsto g(x, y)^\top$ 作用于同判别式二次型集合，称为**真等价**（proper equivalence）；真等价保持本原性、正定性与判别式 $D$。

> [!NOTE] 定义 8.1（正定二元二次型的 Gauss 约化）
> 称正定整二元二次型 $Q(x, y) = ax^2 + bxy + cy^2$（$D = b^2 - 4ac < 0,\ a > 0$）为**约化型**（reduced），若满足
>
> $$
> |b| \le a \le c,
>   \qquad\text{且当 } |b| = a \text{ 或 } a = c \text{ 时要求 } b \ge 0.
> $$

> [!IMPORTANT] 定理 8.2（Gauss 约化的存在唯一性与类数有限性）
> 设 $D < 0$ 且 $D \equiv 0, 1 \pmod 4$。则：
>
> 1. 每个判别式为 $D$ 的正定整二元二次型恰与**唯一**一个约化型 $\mathrm{SL}_2({\mathbb{Z}})$-真等价；
> 2. 任意约化型满足 $a \le \sqrt{|D|/3}$，从而本原正定真等价类的个数——即**类数** $h(D)$——必为有限正整数；
> 3. 当 $D = d_K$ 为虚二次域 $K = {\mathbb{Q}}(\sqrt{D})$ 的基本判别式时，判别式 $D$ 的本原正定二元型真等价类集与 $K$ 的理想类群 $\operatorname{Cl}({\mathcal{O}}_K)$ 存在自然双射（对应 $(a, b, c) \mapsto \bigl[a{\mathbb{Z}} + \frac{-b+\sqrt{D}}{2}{\mathbb{Z}}\bigr]$）。

**证明.** 将正定型 $Q(x, y) = a(x - \tau y)(x - \bar\tau y)$ 与上半平面 $\mathbb{H} = \{z\in{\mathbb{C}} : \operatorname{Im} z > 0\}$ 中的唯一根 $\tau_Q \coloneqq \frac{-b + \sqrt{D}}{2a}$ 对应起来。验证 $\mathrm{SL}_2({\mathbb{Z}})$ 作用：$g = \left(\begin{smallmatrix} p & q \\ r & s \end{smallmatrix}\right) \in \mathrm{SL}_2({\mathbb{Z}})$ 将 $Q$ 变为 $Q'(u,v) = Q(pu+qv, ru+sv)$ 时，其根按分式线性变换 $\tau_{Q'} = g^{-1}\cdot \tau_Q = \frac{s\tau_Q - q}{-r\tau_Q + p}$ 变换。同时计算约化条件在 $\tau_Q = \frac{-b}{2a} + i\frac{\sqrt{|D|}}{2a}$ 上的几何含义：

- $|b| \le a \iff |\operatorname{Re}\tau_Q| \le \frac{1}{2}$；
- $a \le c \iff |\tau_Q|^2 = \frac{b^2 + |D|}{4a^2} = \frac{4ac}{4a^2} = \frac{c}{a} \ge 1 \iff |\tau_Q| \ge 1$；
- 边界条件 “$|b|=a$ 或 $a=c$ 时 $b \ge 0$” 恰等价于在左边界 $\operatorname{Re}\tau_Q = -1/2$ 与左半圆弧 $\{|\tau_Q|=1, \operatorname{Re}\tau_Q \le 0\}$ 上选定唯一代表（即排除 $\operatorname{Re}\tau_Q = +1/2$ 以及 $|\tau_Q|=1, \operatorname{Re}\tau_Q > 0$）。

因此 $Q$ 约化当且仅当 $\tau_Q$ 落入模群 $\mathrm{SL}_2({\mathbb{Z}})$ 的标准基本区域 $\mathcal{F}$（卷六第 3 章）。由于 $\mathcal{F}$ 是 $\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H}$ 的严格基本域（每个轨道恰有一个点落入 $\mathcal{F}$），立得 (1) 的存在性与唯一性。（具体归约算法只需交替执行平移 $b \mapsto b + 2ka$ 使 $|b| \le a$ 与反转 $S:(a,b,c)\mapsto(c,-b,a)$ 直至 $a \le c$，因 $a \in {\mathbb{Z}}_{>0}$ 严格递减故有限步终止。）

对于 (2)，由 $|b| \le a \le c$ 得 $|D| = 4ac - b^2 \ge 4a^2 - a^2 = 3a^2$，故 $1 \le a \le \sqrt{|D|/3}$；随后 $|b| \le a$ 有限，且 $c = (b^2 - D)/(4a)$ 唯一确定，故 $h(D) < \infty$。对于 (3)，给定 $(a, b, c)$，验证格 ${\mathfrak{a}} \coloneqq a{\mathbb{Z}} + \frac{-b+\sqrt{D}}{2}{\mathbb{Z}}$ 为 ${\mathcal{O}}_K$-理想（因 $a \mid \frac{b^2 - D}{4} = ac$），且 $\mathrm{SL}_2({\mathbb{Z}})$-等价恰好对应乘以 $K^\times$ 中的主元素 $\lambda$；因 $K$ 无实嵌入，所有非零主理想范数均正，故 $\operatorname{Cl}({\mathcal{O}}_K)$ 与真等价类集精确双射（第 1 章 Minkowski 界亦由此重获）。 $\blacksquare$

**Gauss 复合律与 Bhargava 立方体。**在判别式 $D$ 的本原正定二元型类集 $\mathrm{Cl}(D)$ 上存在天然阿贝尔群结构（与 (3) 中理想类群乘法一致）。最优雅的构造源于 **Bhargava $2\times 2\times 2$ 整立方体**：向立方体 $8$ 个顶点填整数 $(a,b,c,d,e,f,g,h)\in{\mathbb{Z}}^8$，沿三组相对方向切出三对 $2\times 2$ 整数矩阵 $(M_1, N_1), (M_2, N_2), (M_3, N_3)$，定义三个二元整二次型

$$
Q_i(x, y) \coloneqq -\det(M_i x - N_i y) \qquad (i = 1, 2, 3).
$$

直接展开可见三者恒具有**同一判别式** $D$。群 $\mathrm{SL}_2({\mathbb{Z}})^3$ 沿三个方向自然作用保持判别式，规定若同一立方体产生的三个型均为本原正定型，则它们在群中满足关系

$$
[Q_1] \cdot [Q_2] \cdot [Q_3] = [Q_0],
$$

其中单位元 $Q_0$ 为主型（$D\equiv 0\pmod 4$ 时为 $x^2 - (D/4)y^2$；$D\equiv 1\pmod 4$ 时为 $x^2 + xy + \frac{1-D}{4}y^2$）。经典 Gauss 复合公式恰为立方体切面的特例。

（对于不定二次型 $D > 0$ 且非完全平方，约化条件改为 $0 < \sqrt{D} - b < 2a < \sqrt{D} + b$；每个真等价类含有限个循环排列的约化型，与 $\sqrt{D}$ 的周期连分数及 Pell 方程 $x^2 - Dy^2 = 1$ 直接相连，详见第 9 章。）

## 8.2 高维 Minkowski 约化与偶幺模格分类

将正定 $n$ 元整二次型 $Q(x) = x^\top G x$（$G \in {\mathbb{R}}^{n\times n}$ 对称正定，整系数即 $G_{ii}\in{\mathbb{Z}}$ 且 $2G_{ij}\in{\mathbb{Z}}$，若对所有 $i$ 有 $G_{ii}\in 2{\mathbb{Z}}$ 且 $G_{ij}\in{\mathbb{Z}}$ 称为**偶型**）视作格 $\Lambda = \mathcal{L}(B)$（$G = B^\top B$）的 Gram 矩阵，则 $\mathrm{GL}_n({\mathbb{Z}})$-等价恰对应更换格基 $B \mapsto BU$。

> [!NOTE] 定义 8.3（Minkowski 约化基）
> 称满秩格 $\Lambda$ 的有序基 $(b_1, \dots, b_n)$（等价地正定二次型 $Q(x) = \|\sum x_i b_i\|_2^2$）为 **Minkowski 约化**的，若对每个 $k = 1, \dots, n$，在所有满足 $(b_1, \dots, b_{k-1}, v)$ 可扩充为 $\Lambda$ 的一组 ${\mathbb{Z}}$-基的向量 $v \in \Lambda$ 中，$b_k$ 均达到最小欧氏长度 $\|b_k\|_2$（并约定 $\langle b_k, b_{k+1}\rangle \ge 0$ 以固定符号）。

> [!IMPORTANT] 定理 8.4（固定行列式正定整二次型类数有限性）
> 对任意维数 $n \ge 1$ 与任意正整数 $d \ge 1$，满足 $\det(G) = d$ 的正定整格（$G \in {\mathbb{Z}}^{n\times n}$）以及满足 $\det(2G) = d$ 的一般正定整二次型在 $\mathrm{GL}_n({\mathbb{Z}})$ 下的等价类总数必为有限。

**证明要点.** 取任意整格 $\Lambda$ 的 Minkowski 约化基 $(b_1, \dots, b_n)$。虽然高维下未必有 $\|b_k\|_2 = \lambda_k(\Lambda)$（见第 7 章 $5$ 维反例），但由 Hermite–Minkowski 约化界知存在仅依赖维数 $n$ 的常数 $C_n > 0$，使对每个 $k$ 都有 $\|b_k\|_2 \le C_n \lambda_k(\Lambda)$（例如在 $n \le 4$ 时甚至有 $C_n = 1$；一般地从 LLL 基出发再局部调整可获显式指数常数）。联立第 7 章定理 7.3（Minkowski 第二定理）：

$$
\prod_{k=1}^n \|b_k\|_2
  \le C_n^n \prod_{k=1}^n \lambda_k(\Lambda)
  \le C_n^n \frac{2^n}{\operatorname{Vol}(B_2(0,1))}\,\sqrt{\det(G)}
  = C'_n \sqrt{d}.
$$

由于每个 $b_k$ 为非零整向量（或整内积满足 $G_{kk} = \|b_k\|_2^2 \in {\mathbb{Z}}_{>0}$），故 $1 \le G_{11} \le G_{22} \le \cdots \le G_{nn}$ 且其乘积 $\prod_{k=1}^n G_{kk} \le (C'_n)^2 d$。于是对角元仅有有限种整取法；再由 Cauchy–Schwarz 不等式 $|G_{ij}| \le \sqrt{G_{ii} G_{jj}}$，所有非对角元亦仅有有限种半整数（或整数）取法。故固定 $n, d$ 的等价类必为有限。 $\blacksquare$

在全部整格中，最对称的基准对象是**偶幺模格**（even unimodular lattice）：$\Lambda = \Lambda^*$（即 $\det(\Lambda) = 1$ 且 $\langle x, y\rangle \in {\mathbb{Z}}$）且对一切 $x \in \Lambda$ 有 $\langle x, x\rangle \in 2{\mathbb{Z}}$。

> [!IMPORTANT] 定理 8.5（偶正定幺模格存在必满足 $8 \mid n$）
> 若 ${\mathbb{R}}^n$ 中存在正定偶幺模格 $\Lambda$，则维数 $n$ 必为 $8$ 的倍数（$8 \mid n$）。

**证明.** 考察 $\Lambda$ 的 Jacobi **$\theta$-级数**（在复上半平面 $\tau \in \mathbb{H}$ 上绝对收敛且在每个紧子集上一致收敛的全纯函数）：

$$
\Theta_\Lambda(\tau) \coloneqq \sum_{x\in\Lambda} e^{\pi i \tau \|x\|_2^2}.
$$

核验模群 $\mathrm{SL}_2({\mathbb{Z}})$ 的两个生成元 $T:\tau\mapsto\tau+1$ 与 $S:\tau\mapsto -1/\tau$ 下的变换律：

1. **（$T$-不变性）** 因 $\Lambda$ 为偶格，对一切 $x\in\Lambda$ 有 $\|x\|_2^2 \in 2{\mathbb{Z}}$，故 $e^{\pi i(\tau+1)\|x\|_2^2} = e^{\pi i\tau\|x\|_2^2}$，即 $\Theta_\Lambda(\tau + 1) = \Theta_\Lambda(\tau)$。
2. **（$S$-变换律）** 固定 $\tau = iy$（$y > 0$），函数 $f(x) = e^{-\pi y \|x\|_2^2}$ 的 Fourier 变换为 $\widehat{f}(\xi) = y^{-n/2} e^{-\pi \|\xi\|_2^2 / y}$。因 $\Lambda^* = \Lambda$ 且 $\det(\Lambda) = 1$，Poisson 求和给出 $\Theta_\Lambda(iy) = y^{-n/2} \Theta_\Lambda(i/y)$。解析延拓至整个上半平面 $\mathbb{H}$（取主值支使 $\tau/i$ 在正虚轴取正实值）：

$$
\Theta_\Lambda(-1/\tau) = \left(\frac{\tau}{i}\right)^{n/2} \Theta_\Lambda(\tau).
$$

现利用模群关系 $(ST)^3 = I$（即复合变换 $g(\tau) = -1/(\tau+1)$ 满足 $g^3(\tau) = \tau$）。计算 $\Theta_\Lambda(g(\tau)) = \Theta_\Lambda(-1/(\tau+1)) = \bigl(\frac{\tau+1}{i}\bigr)^{n/2}\Theta_\Lambda(\tau)$。记 $u(\tau) \coloneqq \frac{\tau+1}{i}$，则 $g(\tau) = -\frac{1}{\tau+1}$，$g^2(\tau) = -\frac{\tau+1}{\tau}$，连续迭代三次得自守因子之积

$$
u(g^2(\tau))\,u(g(\tau))\,u(\tau)
  = \frac{-1}{i\tau}\cdot\frac{\tau}{i(\tau+1)}\cdot\frac{\tau+1}{i}
  = \frac{-1}{i^3} = -i = e^{-\pi i/2}.
$$

在不动点 $\rho \coloneqq e^{2\pi i/3}$ 处三个主值因子均等于 $\frac{\rho+1}{i} = e^{-\pi i/6}$，故由主值连续性知对一切 $\tau \in \mathbb{H}$ 均成立 $\Theta_\Lambda(\tau) = \Theta_\Lambda(g^3(\tau)) = e^{-\pi i n / 4}\Theta_\Lambda(\tau)$。由于 $\lim_{y\to+\infty}\Theta_\Lambda(iy) = 1 \neq 0$，约去非零全纯函数 $\Theta_\Lambda(\tau)$ 立即得到 $e^{-\pi i n / 4} = 1$，故 $8 \mid n$。 $\blacksquare$

**低维偶正定幺模格分类全景。**满足 $8 \mid n$ 的前三档精确分类为：

- $n = 8$：唯一类为根格 $E_8$（自同构群即 Weyl 群 $W(E_8)$，阶 $696\,729\,600$）；
- $n = 16$：恰有 $2$ 类——可分格 $E_8 \oplus E_8$ 与不可分格 $D_{16}^+ \coloneqq D_{16} \cup (D_{16} + \frac{1}{2}\mathbf{1}_{16})$（二者具有完全相同的 $\theta$-级数 $E_4(\tau)^2$，是“听不出鼓形”的经典等谱非同构格对）；
- $n = 24$：恰有 $24$ 个 Niemeier 格（按 $24$ 维根系唯一分类），其中唯一不含任何范数平方为 $2$ 向量的格即第 7 章的 Leech 格 $\Lambda_{24}$（自同构群 $\mathrm{Co}_0$ 阶为 $8\,315\,553\,613\,086\,720\,000$）。

## 8.3 Hilbert 符号与 Hasse–Minkowski 局部整体定理

设 $v$ 遍历 ${\mathbb{Q}}$ 的全部赋值（无穷位 $v = \infty$ 对应 ${\mathbb{Q}}_\infty = {\mathbb{R}}$，有限位 $v = p$ 对应 $p$-进域 ${\mathbb{Q}}_p$，第 1 章）。

> [!NOTE] 定义 8.6（Hilbert 符号与显式公式）
> 对 $a, b \in {\mathbb{Q}}_v^\times$，定义 **Hilbert 符号** $(a, b)_v \in \{+1, -1\}$ 为：$(a, b)_v = 1$ 当且仅当方程 $a x^2 + b y^2 = z^2$ 在 ${\mathbb{Q}}_v$ 上存在非零解 $(x, y, z) \neq (0, 0, 0)$（等价于 $a$ 是二次扩域 ${\mathbb{Q}}_v(\sqrt{b})/{\mathbb{Q}}_v$ 的范数）。
>
> 写出 $a = p^\alpha u,\ b = p^\beta v$（$\alpha, \beta \in {\mathbb{Z}}$，$u, v \in {\mathbb{Z}}_p^\times$），则 Hilbert 符号由以下显式公式完全决定：
>
> 1. **无穷位 $v = \infty$**：$(a, b)_\infty = -1$ 当且仅当 $a < 0$ 且 $b < 0$；
> 2. **奇素数 $p \ge 3$**：$(a, b)_p = (-1)^{\alpha\beta\varepsilon(p)} \left(\frac{u}{p}\right)^\beta \left(\frac{v}{p}\right)^\alpha$，其中 $\varepsilon(n) \coloneqq \frac{n-1}{2}\bmod 2$；
> 3. **素数 $p = 2$**：$(a, b)_2 = (-1)^{\varepsilon(u)\varepsilon(v) + \alpha\omega(v) + \beta\omega(u)}$，其中对奇数 $w$ 定义 $\omega(w) \coloneqq \frac{w^2 - 1}{8}\bmod 2$。

> [!IMPORTANT] 定理 8.7（Hilbert 符号的双线性性与互反律）
> 对任意 $v$ 及 $a, a', b, c \in {\mathbb{Q}}_v^\times$，Hilbert 符号满足对称性 $(a, b)_v = (b, a)_v$、$(a, c^2)_v = 1$、双线性性 $(aa', b)_v = (a, b)_v (a', b)_v$ 及非退化性（若对一切 $b$ 有 $(a,b)_v=1$ 则 $a\in({\mathbb{Q}}_v^\times)^2$）。对任意 $a, b \in {\mathbb{Q}}^\times$，仅有限个位上 $(a, b)_v = -1$ 且成立 **Hilbert 互反律**：
>
> $$
> \prod_{v} (a, b)_v = 1. \tag{8.1}
> $$

**证明.** 双线性性可直接由定义 8.6 的显式指数验证（在 $p=2$ 处利用 $\varepsilon(uu')\equiv\varepsilon(u)+\varepsilon(u')\pmod 2$ 与 $\omega(uu')\equiv\omega(u)+\omega(u')\pmod 2$）。为证互反律 (8.1)，由双线性性与对称性只需对生成元对 $(-1, -1)$、$(-1, 2)$、$(2, 2)$、$(-1, p)$、$(2, p)$ 与互异奇素数对 $(p, q)$ 验证：

- $(-1,-1)$：$(-1,-1)_\infty = -1$，$(-1,-1)_2 = (-1)^{1\cdot 1} = -1$，其余全 $+1$，乘积 $+1$。
- $(-1, p)$（奇 $p$）：$(-1,p)_p = \left(\frac{-1}{p}\right) = (-1)^{\varepsilon(p)}$，$(-1,p)_2 = (-1)^{\varepsilon(-1)\varepsilon(p)} = (-1)^{\varepsilon(p)}$，其余全 $+1$，乘积 $+1$。
- $(2, p)$（奇 $p$）：$(2,p)_p = \left(\frac{2}{p}\right) = (-1)^{\omega(p)}$，$(2,p)_2 = (-1)^{1\cdot\omega(p)} = (-1)^{\omega(p)}$，其余全 $+1$，乘积 $+1$。
- $(p, q)$（互异奇素数）：$(p,q)_p = \left(\frac{q}{p}\right)$，$(p,q)_q = \left(\frac{p}{q}\right)$，$(p,q)_2 = (-1)^{\varepsilon(p)\varepsilon(q)}$，其余全 $+1$；三项之积恰好等于二次互反律 $\left(\frac{p}{q}\right)\left(\frac{q}{p}\right)(-1)^{\frac{p-1}{2}\frac{q-1}{2}} = 1$。

（其余 $(-1,2)$ 与 $(2,2)$ 所有位皆 $+1$。）这表明 Hilbert 互反律与 Gauss 二次互反律及两补充律完全等价。 $\blacksquare$

> [!IMPORTANT] 定理 8.8（Hasse–Minkowski 局部–整体定理）
> 设 $Q(x_1, \dots, x_n) = \sum_{i=1}^n a_i x_i^2$（$a_i \in {\mathbb{Q}}^\times$）为 ${\mathbb{Q}}$ 上非退化对角二次型（任意非退化二次型均可经配方法对角化）。则 $Q$ 在 ${\mathbb{Q}}$ 上表示 $0$（即存在 $x \in {\mathbb{Q}}^n\setminus\{0\}$ 使 $Q(x) = 0$），当且仅当 $Q$ 在 ${\mathbb{R}}$ 上以及在一切 $p$-进域 ${\mathbb{Q}}_p$ 上均表示 $0$。

**证明.** 必要性平凡（因 ${\mathbb{Q}} \hookrightarrow {\mathbb{Q}}_v$）。下证充分性，按变量个数 $n$ 逐级推进（对各变量分别作有理数倍伸缩可设 $a_i \in {\mathbb{Z}}\setminus\{0\}$ 且无平方因子）：

1. **$n = 2$（$a_1 x^2 + a_2 y^2 = 0$）**：局部有解即 $-a_1/a_2 \in ({\mathbb{Q}}_v^\times)^2$ 对所有 $v$ 成立；特别地 $-a_1/a_2 > 0$ 且对每个素数 $p$ 其 $p$-进赋值 $v_p(-a_1/a_2)$ 为偶数，故 $-a_1/a_2 \in ({\mathbb{Q}}^\times)^2$，从而有整体非零解。
2. **$n = 3$（Legendre 定理：$a x^2 + b y^2 + c z^2 = 0$）**：乘以 $-c$ 并重命名变量，等价于 $x^2 - a y^2 - b z^2 = 0$（$a, b$ 无平方因子整数）。对 $m \coloneqq |a| + |b| \ge 2$ 作强归纳（不失一般性 $|a| \le |b|$）。若 $|b| = 1$（即 $a, b \in \{\pm 1\}$），由 ${\mathbb{R}}$ 有解排除 $a=b=-1$，其余三情形 $(1,1), (1,-1), (-1,1)$ 均显含解 $(1,1,0)$ 或 $(1,0,1)$。现设 $|b| \ge 2$。因 $(a, b)_p = 1$ 对每个奇素数 $p \mid b$ 成立，由定义 8.6(2) 知当 $p\nmid a$ 时 $\left(\frac{a}{p}\right) = 1$（而 $p\mid a$ 时取 $t\equiv 0\pmod p$）；若 $2\mid b$，模 $2$ 同余 $t^2 \equiv a\pmod 2$ 对任意整数 $a$ 皆可解。由中国剩余定理，存在 $|t| \le |b|/2$ 使 $t^2 \equiv a \pmod{|b|}$，写 $t^2 - a = b b'$（$b' \in {\mathbb{Z}}$）。若 $b' = 0$ 则 $a = t^2$ 已得解 $(t, 1, 0)$；否则估算大小：

$$
|b'| = \frac{|t^2 - a|}{|b|} \le \frac{|b|^2/4 + |b|}{|b|} = \frac{|b|}{4} + 1 < |b|
$$

  （对所有 $|b| \ge 2$ 成立）。将 $b'$ 抽出平方因子得无平方因子整数 $b''$（$|b''| \le |b'| < |b|$）。因为在域 ${\mathbb{Q}}$ 中有 $b b'' = (t^2 - a)\cdot s^2$（$s\in{\mathbb{Q}}^\times$），故对一切位 $v$ 都有 $(a, b'')_v = (a, b)_v (a, t^2 - a)_v = 1 \cdot 1 = 1$（因 $t^2 - a = \operatorname{N}_{{\mathbb{Q}}(\sqrt{a})/{\mathbb{Q}}}(t + \sqrt{a})$ 是范数）。由归纳假设，$x^2 - a y^2 - b'' z^2 = 0$ 在 ${\mathbb{Q}}$ 上有非零解，即 $b''$ 是 ${\mathbb{Q}}(\sqrt{a})/{\mathbb{Q}}$ 的范数；乘回范数 $t^2 - a$ 立得 $b$ 亦是 ${\mathbb{Q}}(\sqrt{a})/{\mathbb{Q}}$ 的范数，故 $x^2 - ay^2 - bz^2 = 0$ 有非零整体解。
3. **$n = 4$（$a_1 x_1^2 + a_2 x_2^2 = -(a_3 x_3^2 + a_4 x_4^2)$）**：记 $f(x_1,x_2) = a_1 x_1^2 + a_2 x_2^2$、$g(x_3,x_4) = -(a_3 x_3^2 + a_4 x_4^2)$。置有限坏位集 $S$ 包含 $\infty, 2$ 及全部整除 $a_i$ 的奇素数。在每个位 $v \in S$ 上，由于 $f - g$ 局部表示 $0$，存在非零公共表示值 $c_v \in {\mathbb{Q}}_v^\times$ 使 $f$ 与 $g$ 在 ${\mathbb{Q}}_v$ 均表示 $c_v$（等价于 $(c_v, -a_1a_2)_v = (a_1, a_2)_v$ 与 $(c_v, -a_3a_4)_v = (-a_3, -a_4)_v$）。利用弱逼近与 Dirichlet 素数定理选取有理数 $c$ 落入上述诸局部开集并在 $S$ 外至多引入一个新素因子 $q$；在 $q$ 处由 Hilbert 互反律 (8.1) 迫使 $(c, -a_1a_2)_q = 1$ 与 $(c, -a_3a_4)_q = 1$ 自动成立。对两个三元型 $f - cz^2$ 与 $g - cz^2$ 各应用一次 $n=3$ 归纳，即得整体非零公共值 $c$，拼合即为四元零解。
4. **$n \ge 5$（归纳至 $n - 1$）**：写 $Q = f(x_1, x_2) + g(x_3, \dots, x_n)$。置有限坏位集 $S$ 包含 $\infty, 2$ 及全部整除 $a_i$ 的奇素数。对每个 $v\in S$ 选取非零局部值 $c_v \in {\mathbb{Q}}_v^\times$ 使 $f$ 表示 $-c_v$ 且 $g$ 表示 $c_v$。因 $n - 2 \ge 3$，在 $S$ 外任何素数 $p\notin S$ 上 $g$ 含至少 $3$ 个单位系数，由 Chevalley–Warning 与 Hensel 引理自动表示一切整数。借助弱逼近与 Dirichlet 素数定理（使 $c = u\cdot q$ 仅在 $S$ 外引入一个新素数 $q$ 且满足 $-a_1 a_2$ 在 ${\mathbb{F}}_q$ 为平方），三元型 $f(x_1,x_2) + c z^2$ 在一切位上均表示 $0$；由 $n = 3$ 情形获得整体表示 $-c = f(x_1, x_2)$，再由 $n - 1$ 归纳假设解出 $g(x_3, \dots, x_n) = c$，合并即获整体零解。 $\blacksquare$

> [!IMPORTANT] 推论 8.9（Legendre 三平方和与 Lagrange 四平方和定理）
> 1. 正整数 $n$ 可表为三个整数平方之和 $n = x^2 + y^2 + z^2$，当且仅当 $n$ 不形如 $4^a(8b + 7)$（$a, b \in {\mathbb{Z}}_{\ge 0}$）。
> 2. 任意非负整数 $n$ 皆可表为四个整数平方之和 $n = x^2 + y^2 + z^2 + w^2$。

**证明.** (1) 考察四元型 $Q(x, y, z, t) = x^2 + y^2 + z^2 - n t^2$。明显地 $Q$ 在 ${\mathbb{R}}$ 上不定（总有解），且对任意奇素数 $p$，因三元型 $x^2 + y^2 + z^2$ 含至少 $3$ 个单位系数，由 Chevalley–Warning 与 Hensel 引理在 ${\mathbb{Q}}_p$ 上恒表示一切非零元 $n$（故 $Q$ 在一切奇 ${\mathbb{Q}}_p$ 上有解）。仅需检验 $p = 2$：因三个平方之和模 $8$ 仅取 $\{0, 1, 2, 3, 4, 5, 6\}$（绝不取 $7$），且若 $n = 4m$ 则 $x, y, z$ 必全为偶数可同除 $4$ 归约，故结合 Hensel 引理知 $Q$ 在 ${\mathbb{Q}}_2$ 上有非零解 $\iff n \neq 4^a(8b+7)$（细节见习题 8.4）。由 Hasse–Minkowski 定理 8.8，当 $n \neq 4^a(8b+7)$ 时存在有理点满足 $x^2 + y^2 + z^2 = n$；再由 Davenport–Cassels 整点化简引理立得整解。

(2) 若 $n$ 不形如 $4^a(8b+7)$（含 $n = 0$），直接由 (1) 补 $0^2$；若 $n = 4^a(8b+7)$，则 $n - 4^a = 4^a(8b+6)$ 不再形如 $4^c(8d+7)$，由 (1) 可表为三平方之和，加上 $(2^a)^2$ 即证 Lagrange 四平方和定理。 $\blacksquare$

> [!WARNING] 二次型与三次曲线：局部–整体原理的边界
> 1. **误将 Hasse–Minkowski 推广至三次及以上齐次方程**：虽然二次齐次方程满足局部–整体原理，但 Selmer 三次曲线 $3x^3 + 4y^3 + 5z^3 = 0$ 在 ${\mathbb{R}}$ 与一切 ${\mathbb{Q}}_p$ 上均有非零解，却在 ${\mathbb{Q}}$ 上无任何非零有理点（该失效由 Tate–Shafarevich 群 $\mathrm{III}$ 精确度量，见第 14 章）。
> 2. **混淆 ${\mathbb{Q}}$-有理表示与 ${\mathbb{Z}}$-整数表示**：即使整二次型在 ${\mathbb{R}}$ 与全部 ${\mathbb{Z}}_p$ 上均整表示整数 $m$，也仅保证它在**同一属（genus）中的某一个整格**上表示 $m$，未必是当前指定的那个格（除非该属类数为 $1$，如 $E_8$）。
> 3. **遗漏 $p=2$ 分支**：在 Hilbert 符号中，奇素数公式在 $p=2$ 处完全失效（例如 $(-1, -1)_2 = -1$ 而 $(-1, -1)_p = +1$ 对一切奇 $p$ 成立）。

## 8.4 属（Genus）、Siegel 质量公式与代码

称两个正定整格 $L_1, L_2$ 属于同一**属**（genus），若它们在 ${\mathbb{R}}$ 上以及在每个 $p$-进整数环 ${\mathbb{Z}}_p$ 上均局部等距（$L_1 \otimes {\mathbb{Z}}_p \cong L_2 \otimes {\mathbb{Z}}_p$）。特别地，全部 $n$ 维正定偶幺模格（$8 \mid n$）构成单个属 $\mathcal{E}_n$。每个属内虽含多个非同构整格，但其自同构群倒数加权和——即**属质量**（mass）——恰好等于全部局部表示密度的 Euler 乘积倒数。

> [!IMPORTANT] 定理 8.10（Smith–Minkowski–Siegel 偶幺模格质量公式）
> 设 $8 \mid n$（$n \ge 8$），$\mathcal{E}_n$ 遍历全部 $n$ 维正定偶幺模格的等距类。则属质量精确等于由 Bernoulli 数 $B_k$ 给出的有理数：
>
> $$
> m_n \;\coloneqq\; \sum_{[L]\in\mathcal{E}_n} \frac{1}{|\operatorname{Aut}(L)|}
>   \;=\; \frac{|B_{n/2}|}{n}\prod_{j=1}^{n/2 - 1} \frac{|B_{2j}|}{4j}. \tag{8.2}
> $$

（注意该公式亦等价于 Tamagawa 数恒等式 $\tau(\mathrm{SO}(Q)) = 2$ 在 ${\mathbb{A}}_{\mathbb{Q}}$ 上的体积计算：在有限位取开紧子群 $K_f^+=\prod_p \bigl(\operatorname{Aut}(L\otimes{\mathbb{Z}}_p)\cap\mathrm{SO}(Q)({\mathbb{Q}}_p)\bigr)$，按真等距类分解体积。若 $L$ 有行列式为 $-1$ 的自同构，则一个真等距类的权为 $1/|\operatorname{Aut}^+(L)|=2/|\operatorname{Aut}(L)|$，其中 $\operatorname{Aut}^+(L)$ 为行列式为 $1$ 的自同构群。否则同一等距类分成两个真等距类，合计权仍为 $2/|\operatorname{Aut}(L)|$。结合无穷位与各有限位的体积因子即可导出 (8.2)；这正是 Siegel–Weil 公式与第 10 章 Adèle 测度理论的巅峰交汇。）

在低维上，质量公式展现惊人的精确验证力：

- $n = 8$：$m_8 = \frac{|B_4|}{8}\cdot\frac{|B_2|}{4}\frac{|B_4|}{8}\frac{|B_6|}{12} = \frac{1}{696\,729\,600} = \frac{1}{|W(E_8)|}$，单独一条公式便证明 $E_8$ 是 $8$ 维**唯一**偶幺模格（因为若还存在其他格，质量将严格大于 $1/|W(E_8)|$）。
- $n = 16$：$m_{16} = \frac{691}{277\,667\,181\,515\,243\,520\,000} = \frac{1}{2|W(E_8)|^2} + \frac{1}{2^{15}\cdot 16!} = \frac{1}{|\operatorname{Aut}(E_8\oplus E_8)|} + \frac{1}{|\operatorname{Aut}(D_{16}^+)|}$，完整封闭 $16$ 维分类（分子中出现了 Ramanujan $\tau$-函数对应的著名素数 $691$）。
- $n = 24$：$m_{24} \approx 7.93678 \times 10^{-15}$ 远大于 $1/|\mathrm{Co}_0| \approx 1.20257\times 10^{-19}$，揭示 $24$ 维必然存在大量带根 Niemeier 格（精确计得 $24$ 个），且 Leech 格本身只占属质量的十万分之一点五。

### Python / SymPy：约化二元型、Hilbert 符号与 Siegel 质量公式

```python
import math
from fractions import Fraction
import sympy as sp

# (1) Enumerate reduced primitive positive-definite binary quadratic forms
def reduced_forms(D):
    out = []
    bmax = int(math.isqrt(abs(D) // 3))
    for b in range(-bmax, bmax + 1):
        if (b * b - D) % 4 != 0:
            continue
        ac = (b * b - D) // 4
        for a in range(max(1, abs(b)), int(math.isqrt(ac)) + 1):
            if ac % a != 0:
                continue
            c = ac // a
            if math.gcd(a, math.gcd(abs(b), c)) != 1:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            out.append((a, b, c))
    return sorted(out)

f23 = reduced_forms(-23)
f163 = reduced_forms(-163)
print(f"D=-23 (h={len(f23)}): {f23}")
print(f"D=-163 (h={len(f163)}): {f163}")
assert len(f23) == 3 and f163 == [(1, 1, 41)]

# (2) Exact local Hilbert symbol at v and global reciprocity test
def padic_split(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v, n

def hilbert_symbol(a, b, p):
    if p == 0:  # infinity
        return -1 if (a < 0 and b < 0) else 1
    va, u = padic_split(a, p)
    vb, v = padic_split(b, p)
    if p == 2:
        eps_u = ((u % 4) - 1) // 2
        eps_v = ((v % 4) - 1) // 2
        om_u = ((u * u % 16) - 1) // 8
        om_v = ((v * v % 16) - 1) // 8
        return -1 if ((eps_u * eps_v + va * om_v + vb * om_u) % 2) else 1
    s = (va * vb * ((p - 1) // 2)) % 2
    lu = sp.legendre_symbol(u % p, p) ** vb
    lv = sp.legendre_symbol(v % p, p) ** va
    return ((-1) ** s) * int(lu) * int(lv)

for a, b in [(-1, -1), (2, 3), (-3, 7), (14, -35)]:
    primes = sorted(set(sp.primefactors(abs(a)) + sp.primefactors(abs(b)) + [2]))
    prod = hilbert_symbol(a, b, 0)
    for p in primes:
        prod *= hilbert_symbol(a, b, p)
    assert prod == 1
print("Hilbert reciprocity verified on all test pairs.")

# (3) Smith-Minkowski-Siegel mass formula for n = 8, 16, 24
def siegel_mass(n):
    k = n // 2
    res = abs(Fraction(sp.bernoulli(k).p, sp.bernoulli(k).q)) / n
    for j in range(1, k):
        bj = sp.bernoulli(2 * j)
        res *= abs(Fraction(bj.p, bj.q)) / (4 * j)
    return res

w_e8 = 696729600
assert siegel_mass(8) == Fraction(1, w_e8)
m16 = siegel_mass(16)
assert m16 == Fraction(1, 2 * w_e8 * w_e8) + Fraction(1, (1 << 15) * math.factorial(16))
print(f"M_8={siegel_mass(8)}, M_16={m16}, M_24~{float(siegel_mass(24)):.5e}")
```

> [!NOTE] 多维视角与跨卷贯通：二次型、模形式与 Adèle 测度
> 1. **与卷四代数与卷六前后章的串联**：本章把卷四第 1 章对称双线性型推进到算术整分类，衔接第 1 章 ${\mathbb{Q}}_p$/Hensel 引理与第 7 章 $E_8/\Lambda_{24}$；二元型约化直接通向第 3 章模群 $\mathrm{SL}_2({\mathbb{Z}})$ 基本区域与第 9 章连分数/Pell 方程。
> 2. **向深水区与前沿的辐射**：Selmer 三次反例将在第 14 章由 Tate–Shafarevich 群 $\mathrm{III}$ 统一解释；质量公式的 Adèle 体积推导将在第 10 章 Adèle/Idèle 与第 13 章自守 $\theta$-级数及 Siegel–Weil 公式中严格汇流。

## 本章习题

1. **8.1** **[基础]**  枚举判别式 $D = -23$ 的全部本原正定约化二元整二次型（验证 $h(-23) = 3$），给出它们在 $\operatorname{Cl}({\mathbb{Q}}(\sqrt{-23}))$ 中对应的三个理想代表，并验证群结构同构于 ${\mathbb{Z}}/3{\mathbb{Z}}$（指出互为逆元的一对约化型）。
2. **8.2** **[基础]**  使用定义 8.6 的显式公式计算方程 $x^2 + y^2 - 3z^2 = 0$ 对应的 Hilbert 符号 $(-1, 3)_v$（改写为 $x^2 + y^2 = 3z^2$，等价于判定 $3$ 是否为 ${\mathbb{Q}}_v(i)$ 的范数）在 $v = \infty, 2, 3$ 及其他奇素数上的值，判定该方程在 ${\mathbb{Q}}$ 上是否有非零有理点。
3. **8.3** **[进阶]**  针对 $p = 2$ 的 Hilbert 符号公式 $(a, b)_2 = (-1)^{\varepsilon(u)\varepsilon(v) + \alpha\omega(v) + \beta\omega(u)}$（$a = 2^\alpha u, b = 2^\beta v$），严格证明双线性性 $(aa', b)_2 = (a, b)_2 (a', b)_2$，并在全部 $4$ 类奇单位平方类代表 $u \in \{1, 3, 5, 7\}$ 中验证 $(2, u)_2 = 1 \iff u \equiv \pm 1 \pmod 8$。
4. **8.4** **[进阶]**  按推论 8.9(1) 的提示补全 Legendre 三平方和定理中 $p = 2$ 的局部可解性分析：证明 $x^2 + y^2 + z^2 - n t^2 = 0$ 在 ${\mathbb{Q}}_2$ 上有非零解，当且仅当 $n \neq 4^a(8b + 7)$；并简要证明有理点化整的 Davenport–Cassels 论证（取最近整点使误差平方和 $\le 3/4 < 1$）。
5. **8.5** **[挑战]**  在定理 8.5 的证明基础上，验证在 $n = 8$ 时 $E_8$ 的 Jacobi $\theta$-级数 $\Theta_{E_8}(\tau)$ 是权 $4$、水平 $1$ 的全纯模形式（卷六第 3 章），并因 $\dim M_4(\mathrm{SL}_2({\mathbb{Z}})) = 1$ 直接导出恒等式 $\Theta_{E_8}(\tau) = E_4(\tau) = 1 + 240\sum_{m=1}^\infty \sigma_3(m) q^m$，据此算出 $E_8$ 中范数平方为 $2, 4, 6$ 的格向量精确个数。
6. **8.6** **[编程]**  编写自包含 Python（`fractions` 与 SymPy）程序：(a) 验证 $16$ 维两个偶幺模格 $E_8 \oplus E_8$ 与 $D_{16}^+$ 的自同构群阶分别为 $2|W(E_8)|^2$ 与 $2^{15}\cdot 16!$，核验其倒数和精确等于质量公式 $m_{16} = \frac{691}{277\,667\,181\,515\,243\,520\,000}$；(b) 利用 $\Theta_{E_8}^2 = E_4^2 = E_8^{\mathrm{Eis}}$ 计算 $E_8^2$ 与 $D_{16}^+$ 在范数平方 $2, 4, 6$ 处的表示数（证明 $r_{D_{16}^+}(2) = r_{E_8^2}(2) = 480$）。
