# 第 3 章 椭圆曲线、模形式与 Langlands 纲领鸟瞰

> [!TIP] 从三次曲线上的有理点到 Galois 表示与自守形式
> 本章研究三类对象以及它们之间的对应。椭圆曲线是带一个指定有理点的亏格 $1$ 光滑射影曲线，它的点构成阿贝尔群；有理数域上这个群有限生成（Mordell–Weil 定理），但至今没有已证明总能算出其秩的算法。模形式是上半平面上对 $\mathrm{SL}_2({\mathbb{Z}})$ 的同余子群满足变换规律的全纯函数；对 Hecke 特征形式，Fourier 系数就是 Hecke 算子的特征值，并满足乘法关系。联系两者的是 $L$-函数：在椭圆曲线一侧，素数 $p$ 处的数据是 $a_p = p + 1 - \#E({\mathbb{F}}_p)$，即 Frobenius 在 $\ell$-进 Tate 模上的迹；在模形式一侧是 Hecke 特征值。模性定理断言每条有理椭圆曲线的 $a_p$ 都是某个权 $2$ 新形式的 Fourier 系数。Langlands 纲领把这一现象推广为 $n$ 维 Galois 表示与 $\mathrm{GL}_n$ 自守表示之间的猜想对应，其 $n = 1$ 情形就是类域论。
>
>   三大试水宇宙中的对照如下。算术一侧：$y^2 = x^3 - 2$ 上的有理点 $(3, 5)$ 生成无限循环子群，而 $y^2 + y = x^3 - x^2$ 只有 $5$ 个有理点；二次域 ${\mathbb{Q}}(\sqrt d)$ 给出二次扭曲 $dy^2 = x^3 + ax + b$，对 $p \nmid 2d\Delta$，它的 $a_p$ 是原曲线的 $a_p$ 乘以 Legendre 符号 $\bigl(\frac dp\bigr)$。几何一侧：$E$ 的仿射坐标环是 $k[x, y]/(y^2 - x^3 - ax - b)$，判别式 $\Delta \ne 0$ 就是光滑性条件，群律来自 $E(k) \cong \operatorname{Pic}^0(E)$（卷四第 12.2 节）。非交换线性一侧：$\mathrm{SL}_2({\mathbb{Z}})$ 以分式线性变换作用于上半平面，模曲线是商空间；Hecke 算子来自行列式为 $n$ 的整矩阵；$\ell$-进 Galois 表示取值于 $\mathrm{GL}_2({\mathbb{Z}}_\ell)$，Frobenius 的特征多项式 $X^2 - a_pX + p$ 把三种视角联系在一起。
>
>   本章路线：第 3.1 节建立 Weierstrass 方程、群律、挠点与 Mordell–Weil 定理；第 3.2 节研究 $\mathrm{SL}_2({\mathbb{Z}})$ 的基本区域、Eisenstein 级数、价公式与 Hecke 算子；第 3.3 节引入 $L$-函数与 $\ell$-进表示，陈述模性定理与 BSD 猜想，并概述 Langlands 纲领；第 3.4 节对导子 $11$ 的曲线数值检验模性。

## 3.1 椭圆曲线的算术

本节 $k$ 为域。曲线、除子、$L(D)$ 与 Riemann–Roch 定理见卷四第 12.2 节；群上同调 $H^1$ 见卷四第 6.1 节；Kummer 理论见卷四第 8.2 节。

### 3.1.1 Weierstrass 方程、判别式与 $j$-不变量

> [!NOTE] 定义 3.1（椭圆曲线与 Weierstrass 方程）
> 域 $k$ 上的**椭圆曲线**（elliptic curve）是二元组 $(E, O)$，其中 $E$ 是 $k$ 上亏格 $1$ 的光滑射影（几何整）曲线，$O \in E(k)$。由卷四第 12.2 节 Riemann–Roch 定理的推论，$L(3O)$ 的适当的基 $1, x, y$（$x$ 与 $y$ 在 $O$ 处分别恰有二阶与三阶极点）把 $E$ 同构地映为 **Weierstrass 方程**（Weierstrass equation）
>
> $$
> y^2 + a_1xy + a_3y = x^3 + a_2x^2 + a_4x + a_6 \tag{3.1}
> $$
>
>   在 ${\mathbb{P}}^2_k$ 中的射影闭包，$O$ 对应唯一的无穷远点 $(0:1:0)$。令
>
> $$
> \begin{aligned}
>       b_2 &= a_1^2 + 4a_2,\quad b_4 = 2a_4 + a_1a_3,\quad b_6 = a_3^2 + 4a_6,\\
>       b_8 &= a_1^2a_6 + 4a_2a_6 - a_1a_3a_4 + a_2a_3^2 - a_4^2,\\
>       c_4 &= b_2^2 - 24b_4,\\
>       \Delta &= -b_2^2b_8 - 8b_4^3 - 27b_6^2 + 9b_2b_4b_6 .
>     \end{aligned}
> $$
>
>   方程 (3.1) 定义的射影三次曲线光滑当且仅当**判别式**（discriminant）$\Delta \ne 0$；此时定义 **$j$-不变量**（$j$-invariant）$j(E) = c_4^3/\Delta$。

当 $\operatorname{char} k \ne 2$ 时，令 $y' = y + (a_1x + a_3)/2$，方程化为 $y'^2 = x^3 + \frac{b_2}4x^2 + \frac{b_4}2x + \frac{b_6}4$；当 $\operatorname{char} k \ne 2, 3$ 时再令 $x' = x + b_2/12$ 消去 $x^2$ 项，得到短型 $y^2 = x^3 - \frac{c_4}{48}x - \frac{c_6}{864}$，其中 $c_6 = -b_2^3 + 36b_2b_4 - 216b_6$。对 $E_{a,b}\colon y^2 = x^3 + ax + b$，公式给出 $c_4 = -48a$，$\Delta = -16(4a^3 + 27b^2)$。

> [!IMPORTANT] 定理 3.2（短 Weierstrass 型与 $j$-不变量）
> 设 $\operatorname{char} k \ne 2, 3$。
>
> 1. $E_{a,b}$ 光滑当且仅当 $4a^3 + 27b^2 \ne 0$；此时 $j(E_{a,b}) = 1728 \cdot \dfrac{4a^3}{4a^3 + 27b^2}$。
> 2. 保持 $O$ 的同构 $E_{a',b'} \to E_{a,b}$ 恰为 $(x, y) \mapsto (u^2x, u^3y)$，其中 $u \in k^\times$ 满足 $a' = u^{-4}a$，$b' = u^{-6}b$。
> 3. 两条椭圆曲线在 $\bar k$ 上同构当且仅当它们的 $j$-不变量相等。对每个 $j_0 \in k$ 存在 $k$ 上的椭圆曲线 $E$ 使 $j(E) = j_0$。

**证明.** (1) 记 $F = Y^2Z - X^3 - aXZ^2 - bZ^3$。在 $(0:1:0)$ 处 $\partial F/\partial Z = 1$，故无穷远点总是光滑点。仿射点 $(x_0, y_0)$ 奇异当且仅当 $2y_0 = 0$、$3x_0^2 + a = 0$ 且 $y_0^2 = x_0^3 + ax_0 + b$，即 $x_0$ 是 $x^3 + ax + b$ 的重根；该三次多项式的判别式为 $-(4a^3 + 27b^2)$。$j$ 的公式由 $c_4 = -48a$ 直接代入。

  (2) 同构 $\varphi$ 把 $O$ 映到 $O$，故把 $L(nO)$ 映到 $L(nO)$。$x$ 与 $y$ 在 $O$ 处分别恰有二阶与三阶极点，于是 $\varphi^*x = \alpha x' + r$，$\varphi^*y = \beta y' + sx' + t$，$\alpha\beta \ne 0$。代入 $y^2 = x^3 + ax + b$，并与 $y'^2 = x'^3 + a'x' + b'$ 比较：$x'y'$ 与 $y'$ 的系数给出 $s = t = 0$，$x'^2$ 的系数给出 $r = 0$，$y'^2$ 与 $x'^3$ 的系数给出 $\beta^2 = \alpha^3$。令 $u = \beta/\alpha$，则 $\alpha = u^2$，$\beta = u^3$，其余系数给出 $a' = u^{-4}a$，$b' = u^{-6}b$。反之这样的映射是同构，其逆为 $(x, y) \mapsto (u^{-2}x, u^{-3}y)$。

  (3) 由 (2)，同构的曲线有相同的 $j$。反之设 $j(E_{a,b}) = j(E_{a',b'})$，展开即 $a^3b'^2 = a'^3b^2$。若 $a = 0$，则 $j = 0$，于是 $a' = 0$，$bb' \ne 0$，取 $u \in \bar k$ 使 $u^6 = b/b'$。若 $b = 0$，则 $j = 1728$，$b' = 0$，取 $u^4 = a/a'$。若 $ab \ne 0$，取 $u \in \bar k$ 使 $u^2 = a'b/(ab')$，由 $b'^2 = a'^3b^2/a^3$ 算得 $u^4 = a/a'$，$u^6 = b/b'$。三种情形都由 (2) 给出 $\bar k$ 上的同构。存在性：$y^2 = x^3 + 1$ 与 $y^2 = x^3 + x$ 分别给出 $j = 0$ 与 $1728$；对 $j_0 \ne 0, 1728$，曲线 $y^2 = x^3 + 3j_0(1728 - j_0)x + 2j_0(1728 - j_0)^2$ 满足 $4a^3 + 27b^2 = 108 \cdot 1728\, j_0^2(1728 - j_0)^3 \ne 0$，且其 $j$ 等于 $j_0$。 $\blacksquare$

#### 例 3.3（导子 $11$ 的曲线）

  对 $E\colon y^2 + y = x^3 - x^2$，$(a_1, a_2, a_3, a_4, a_6) = (0, -1, 1, 0, 0)$，算得 $b_2 = -4$，$b_4 = 0$，$b_6 = 1$，$b_8 = -1$，$c_4 = 16$，$\Delta = 16 - 27 = -11$，$j = -4096/11$。于是 $E$ 在 $p \ne 11$ 处模 $p$ 仍光滑。模 $11$ 时奇点为 $(8, 5)$（满足 $2y + 1 \equiv 0$、$3x^2 - 2x \equiv 0$），是一个结点。这条曲线贯穿本章，第 3.4 节用它检验模性。

> [!WARNING] $j$ 相同不等于同构；判别式依赖于模型
> 定理 3.2(3) 只在 $\bar k$ 上成立。取 $d \in k^\times \setminus k^{\times 2}$，**二次扭曲**（quadratic twist）$E^d\colon y^2 = x^3 + d^2ax + d^3b$ 与 $E_{a,b}$ 有相同的 $j$，二者在 $k(\sqrt d)$ 上经 $(x, y) \mapsto (dx, d^{3/2}y)$ 同构，但一般不在 $k$ 上同构。例如在 ${\mathbb{F}}_5$ 上，$y^2 = x^3 + x + 1$ 有 $9$ 个点，而它按非平方数 $2$ 的扭曲 $y^2 = x^3 + 4x + 8$ 只有 $3$ 个点。当 $j \ne 0, 1728$ 时 $\operatorname{Aut}_{\bar k}(E) = \{\pm 1\}$，$j$ 相同的 $k$-形式由 $H^1(G_k, \mu_2) \cong k^\times/k^{\times 2}$ 分类（卷四第 8.2 节），扭曲类就是度量“$j$ 相同而不同构”的不变量。
>
>   另一个误区是把某个模型的判别式当作曲线的不变量。$y^2 = x^3 + 5^4x + 5^6$ 经 $u = 5$ 与 $y^2 = x^3 + x + 1$ 在 ${\mathbb{Q}}$ 上同构，但前者模 $5$ 约化为尖点三次曲线 $y^2 = x^3$。由定理 3.2(2)，$\Delta$ 在换模型时乘以 $u^{-12}$，因此只有在 $p$ 进赋值 $v_p(\Delta)$ 达到最小的**极小模型**（minimal model）上，“模 $p$ 是否光滑”才是曲线本身的性质。

### 3.1.2 弦切法群律与 $E(k) \cong \operatorname{Pic}^0(E)$

${\mathbb{P}}^2$ 中的直线与 $E$ 恰交于三个点（计重数）：对直线 $y = \lambda x + \nu$，这是代入 (3.1) 后三次多项式的三个根；无穷远直线 $Z = 0$ 只与 $E$ 交于 $O$，重数为 $3$，即 $O$ 是拐点。

> [!NOTE] 定义 3.4（弦切法）
> 对 $P, Q \in E(k)$，令 $R$ 为直线 $PQ$（$P = Q$ 时取 $P$ 处切线）与 $E$ 的第三个交点，再令 $P \oplus Q$ 为直线 $RO$ 与 $E$ 的第三个交点。对 (3.1)，过 $R = (x_R, y_R)$ 与 $O$ 的是竖直线 $x = x_R$，故 $P \oplus Q = (x_R, -y_R - a_1x_R - a_3)$。因为 $P$、$Q$ 与直线的系数都在 $k$ 中，$R$ 与 $P \oplus Q$ 也是 $k$-有理点。

> [!IMPORTANT] 定理 3.5（群律）
> 映射 $\kappa\colon E(k) \to \operatorname{Pic}^0(E)$，$P \mapsto [P - O]$ 满足 $\kappa(P \oplus Q) = \kappa(P) + \kappa(Q)$。因此 $(E(k), \oplus)$ 是以 $O$ 为零元的阿贝尔群，$\kappa$ 是群同构，$P = (x, y)$ 的逆元为 $(x, -y - a_1x - a_3)$。

**证明.** 设 $\ell = 0$ 是直线 $PQ$ 的线性型，$\ell' = 0$ 是直线 $RO$ 的线性型。有理函数 $\ell/Z$ 的除子是直线 $\ell=0$ 与 $Z=0$ 在 $E$ 上截出的交除子之差（公共点按重数相消），故 $\operatorname{div}(\ell/Z) = P + Q + R - 3O$。同理 $\operatorname{div}(\ell'/Z) = R + (P \oplus Q) + O - 3O$。相减得

$$
\operatorname{div}(\ell/\ell') = (P - O) + (Q - O) - \bigl((P \oplus Q) - O\bigr),
$$

  故 $\kappa(P) + \kappa(Q) = \kappa(P \oplus Q)$。由卷四第 12.2 节 Riemann–Roch 定理的推论，$\kappa$ 是双射，于是 $\oplus$ 正是阿贝尔群 $\operatorname{Pic}^0(E)$ 的运算经 $\kappa$ 搬运所得，交换律、结合律、零元与逆元都由此得到。$\kappa(O) = 0$ 说明 $O$ 是零元。过 $P$ 与 $O$ 的竖直线交 $E$ 于 $P$、$O$ 与 $P' = (x, -y - a_1x - a_3)$，取 $Q = P'$ 时 $R = O$，再取直线 $OO$（切线 $Z = 0$）得 $P \oplus P' = O$。 $\blacksquare$

此后把 $\oplus$ 写作 $+$，$nP$ 表示 $P$ 的 $n$ 倍。结合律若从坐标公式直接验证是冗长的计算，这里由除子类群的结合律自动得出。对短型 $y^2 = x^3 + ax + b$，把 $y = \lambda x + \nu$ 代入得 $x^3 - \lambda^2x^2 + \cdots = 0$，三根之和为 $\lambda^2$，于是得到显式公式：若 $x_1 \ne x_2$，令 $\lambda = (y_2 - y_1)/(x_2 - x_1)$；若 $P_1 = P_2$ 且 $y_1 \ne 0$，令 $\lambda = (3x_1^2 + a)/(2y_1)$。则

$$
x_3 = \lambda^2 - x_1 - x_2, \qquad y_3 = \lambda(x_1 - x_3) - y_1 . \tag{3.2}
$$

$x_1 = x_2$、$y_1 = -y_2$ 时和为 $O$。

#### 例 3.6（一个无限阶点）

  在 $E\colon y^2 = x^3 - 2$ 上取 $P = (3, 5)$。$\lambda = 27/10$，由 (3.2)，$2P = \bigl(\frac{129}{100}, -\frac{383}{1000}\bigr)$；可直接验证 $\bigl(\frac{129}{100}\bigr)^3 - 2 = \bigl(\frac{383}{1000}\bigr)^2$。$2P$ 的坐标不是整数，由下面的 Nagell–Lutz 定理，$2P$ 从而 $P$ 是无限阶点。

### 3.1.3 复椭圆曲线、Weierstrass $\wp$ 函数与挠点

设 $\Lambda = {\mathbb{Z}}\omega_1 + {\mathbb{Z}}\omega_2 \subseteq {\mathbb{C}}$ 为格。卷三第 8 章定义了 Weierstrass 函数 $\wp_\Lambda(z) = z^{-2} + \sum_{\omega \ne 0}\bigl((z - \omega)^{-2} - \omega^{-2}\bigr)$，并证明了微分方程 $\wp'^2 = 4\wp^3 - g_2\wp - g_3$，其中 $g_2 = 60G_4(\Lambda)$，$g_3 = 140G_6(\Lambda)$，$G_{2k}(\Lambda) = \sum_{\omega \ne 0}\omega^{-2k}$。

> [!IMPORTANT] 定理 3.7（复椭圆曲线的一致化）
> (1) 对每个格 $\Lambda$，$g_2^3 - 27g_3^2 \ne 0$，且 $z \mapsto (\wp(z) : \wp'(z) : 1)$（$z \in \Lambda$ 时取 $O$）是从复环面 ${\mathbb{C}}/\Lambda$ 到 $E_\Lambda\colon y^2 = 4x^3 - g_2x - g_3$ 的复解析同构，同时是群同构。
>   (2) 每条复椭圆曲线都同构于某个 $E_\Lambda$；$E_\Lambda \cong E_{\Lambda'}$ 当且仅当 $\Lambda' = c\Lambda$，$c \in {\mathbb{C}}^\times$。

**证明要点.** (1) $\wp'$ 是奇函数且双周期，故在三个半周期 $\omega_1/2$、$\omega_2/2$、$(\omega_1 + \omega_2)/2$ 处为零。$\wp - e_i$（$e_i$ 为 $\wp$ 在第 $i$ 个半周期的值）在基本平行四边形内只有一个二阶极点，因而只有两个零点（计重数），而半周期处是二重零点，故 $e_1, e_2, e_3$ 两两不同，$4x^3 - g_2x - g_3 = 4\prod(x - e_i)$ 无重根。$\wp(z) = c$ 恰有解 $\pm z$（计重数），配合 $\wp'$ 的符号得到双射。群同构：若 $z_1 + z_2 + z_3 \equiv 0 \pmod\Lambda$，取直线 $y = \lambda x + \nu$ 过前两个像点，椭圆函数 $\wp' - \lambda\wp - \nu$ 只在 $0$ 处有三阶极点，其三个零点之和对 $\Lambda$ 同余于极点之和 $0$（对 $z f'/f$ 用留数定理），故第三个零点为 $z_3$，三个像点共线，与弦切法一致。(2) 由第 3.2 节，$j(\tau) = E_4(\tau)^3/\Delta(\tau)$ 给出双射 $\mathrm{SL}_2({\mathbb{Z}})\backslash\mathfrak{H} \to {\mathbb{C}}$（习题 3.4），而 $E_\Lambda$ 的 $j$-不变量为 $1728g_2^3/(g_2^3 - 27g_3^2)$。对给定 $E$ 取 $\tau$ 使 $j({\mathbb{Z}}\tau + {\mathbb{Z}}) = j(E)$，由定理 3.2(3) 得 $E \cong E_{{\mathbb{Z}}\tau + {\mathbb{Z}}}$。若 $\Lambda' = c\Lambda$，则 $g_2(\Lambda') = c^{-4}g_2(\Lambda)$，$g_3(\Lambda') = c^{-6}g_3(\Lambda)$，令 $y = 2y'$ 化为短型后由定理 3.2(2) 知 $E_\Lambda \cong E_{\Lambda'}$。反之，保持 $O$ 的同构经 (1) 给出保持 $0$ 的全纯映射 ${\mathbb{C}}/\Lambda \to {\mathbb{C}}/\Lambda'$；它提升为整函数 $F$，$F(z + \omega) - F(z) \in \Lambda'$ 连续地依赖于 $z$ 因而是常数，故 $F'$ 是 $\Lambda$-周期的有界整函数，为常数 $c$。于是 $F(z) = cz$，$c\Lambda \subseteq \Lambda'$，对逆映射同样论证得 $c\Lambda = \Lambda'$。 $\blacksquare$

> [!IMPORTANT] 定理 3.8（挠点的结构）
> 设 $E$ 为 $k$ 上的椭圆曲线，$n \ge 1$ 且 $\operatorname{char} k \nmid n$。则 $E[n] = \{P \in E(\bar k) : nP = O\} \cong ({\mathbb{Z}}/n)^2$。

**证明.** $k = {\mathbb{C}}$ 时由定理 3.7，$E[n] = \frac1n\Lambda/\Lambda \cong ({\mathbb{Z}}/n)^2$。一般情形分两步。**第一步（要点）**：乘 $n$ 映射 $[n]\colon E \to E$ 的次数为 $n^2$（可用除法多项式计算：$x(nP) = \phi_n(x)/\psi_n^2(x)$，其中 $\phi_n$ 与 $\psi_n^2$ 互素，首项分别为 $x^{n^2}$ 与 $n^2x^{n^2 - 1}$，故 $x \circ [n]$ 作为 $x$ 的有理函数次数为 $n^2$；在特征零时也可从 ${\mathbb{C}}$ 的情形得到）；当 $\operatorname{char} k \nmid n$ 时 $[n]$ 把不变微分 $\omega$ 拉回为 $n\omega \ne 0$，故 $[n]$ 可分，其核的点数等于次数。于是对一切与 $\operatorname{char} k$ 互素的 $d$，$\#E[d] = d^2$。**第二步**：设 $n = \prod_\ell \ell^{e_\ell}$。有限阿贝尔群 $E[n]$ 是其各 $\ell$-准素部分 $E[\ell^{e_\ell}]$ 的直和。由卷四第 5.1 节的结构定理，$\ell$-群 $E[\ell^{e}]$ 是若干循环群 ${\mathbb{Z}}/\ell^{c_i}$ 之和，循环因子的个数等于 $\dim_{{\mathbb{F}}_\ell}E[\ell^e][\ell] = \dim_{{\mathbb{F}}_\ell}E[\ell] = 2$。故 $E[\ell^e] \cong {\mathbb{Z}}/\ell^{c_1} \times {\mathbb{Z}}/\ell^{c_2}$，$c_i \le e$，而 $c_1 + c_2 = 2e$（阶为 $\ell^{2e}$），得 $c_1 = c_2 = e$。由中国剩余定理，$E[n] \cong \bigoplus_\ell({\mathbb{Z}}/\ell^{e_\ell})^2 \cong ({\mathbb{Z}}/n)^2$。 $\blacksquare$

当 $\operatorname{char} k = p > 0$ 时，$E[p^r]$ 或者为 $0$（**超奇异**，supersingular），或者同构于 ${\mathbb{Z}}/p^r$（**寻常**，ordinary）。两个简单例子：对 $\operatorname{char} k \ne 2$ 与 $y^2 = (x - e_1)(x - e_2)(x - e_3)$，$E[2] = \{O, (e_1, 0), (e_2, 0), (e_3, 0)\}$，因为 $2P = O$ 当且仅当 $P$ 处切线竖直；$3P = O$ 当且仅当 $P$ 处切线与 $E$ 的第三个交点是 $P$ 本身，即 $P$ 是拐点，故当 $\operatorname{char} k \ne 3$ 时 $E[3]$ 由 $E$ 的 $9$ 个拐点组成（$\operatorname{char} k = 3$ 时拐点只有 $1$ 个或 $3$ 个，与上面的 $E[p^r]$ 结构一致）。

### 3.1.4 有理点：Nagell–Lutz、Mordell–Weil 与模 $p$ 约化

> [!IMPORTANT] 定理 3.9（Nagell–Lutz）
> 设 $E\colon y^2 = f(x) = x^3 + ax + b$，$a, b \in {\mathbb{Z}}$，$D = 4a^3 + 27b^2 \ne 0$，$P = (x, y) \in E({\mathbb{Q}})$。
>
> 1. 若 $P$ 是挠点，则 $x, y \in {\mathbb{Z}}$。
> 2. 若 $P$ 与 $2P$ 的坐标都是整数（或 $2P = O$），则 $y = 0$ 或 $y^2 \mid D$。
>
>   特别地，有限阶的 $P \ne O$ 满足 $x, y \in {\mathbb{Z}}$，且 $y = 0$ 或 $y^2 \mid D$。

**证明.** 先证 (2)。若 $2P = O$ 则 $y = 0$。否则 $y \ne 0$，由 (3.2)，$x(2P) = \lambda^2 - 2x$，$\lambda = f'(x)/(2y)$。$x(2P), x \in {\mathbb{Z}}$ 给出 $\lambda^2 \in {\mathbb{Z}}$，而 $\lambda \in {\mathbb{Q}}$，故 $\lambda \in {\mathbb{Z}}$，从而 $y \mid f'(x)$。直接展开可验证恒等式

$$
D = -27(x^3 + ax - b)f(x) + (3x^2 + 4a)f'(x)^2 .
$$

  其中 $f(x) = y^2$，且 $y^2 \mid f'(x)^2$，故 $y^2 \mid D$。最后一句由 (1) 与 (2) 得到：挠点的倍数仍是挠点，故 $P$ 与 $2P$ 都有整数坐标（或 $2P = O$）。 $\blacksquare$

**(1) 的证明要点.** 只需对每个素数 $p$ 证明 $x, y \in {\mathbb{Z}}_p$。若 $v_p(x) < 0$，由 $y^2 = x^3 + ax + b$ 得 $2v_p(y) = 3v_p(x)$，故 $v_p(x) = -2n$、$v_p(y) = -3n$，$n \ge 1$。令 $E_n({\mathbb{Q}}_p) = \{O\} \cup \{P : v_p(x(P)) \le -2n\}$。在无穷远点附近用参数 $t = -x/y$（$P \in E_n \setminus E_{n+1}$ 时 $v_p(t) = n$），对三点共线的情形比较 $t$-坐标之和，可证 $P \mapsto t(P) \bmod p^{5n}$ 是同态 $E_n({\mathbb{Q}}_p) \to p^n{\mathbb{Z}}_p/p^{5n}{\mathbb{Z}}_p$，且 $E_n$ 是子群。若 $E_1({\mathbb{Q}}_p)$ 中有挠点 $P \ne O$，取其倍数使阶为素数 $\ell$，设它属于 $E_n \setminus E_{n+1}$；则 $\ell\,t(P) \equiv t(\ell P) = 0 \pmod{p^{5n}}$，但 $v_p(\ell\,t(P)) \le n + 1 < 5n$，矛盾。故 $E_1({\mathbb{Q}}_p)$ 无挠，挠点满足 $v_p(x) \ge 0$，从而 $x, y \in {\mathbb{Z}}_p$。 $\blacksquare$

#### 例 3.10（$y^2 = x^3 + 1$ 的挠子群）

  $D = 27$，候选为 $y = 0$ 或 $y^2 \in \{1, 9\}$。$y = 0$ 给出 $(-1, 0)$；$y = \pm 1$ 给出 $(0, \pm 1)$；$y = \pm 3$ 给出 $(2, \pm 3)$。由 (3.2)，$2(2, 3) = (0, 1)$，$2(0, 1) = (0, -1)$，故 $(0, 1)$ 的阶为 $3$，$(2, 3)$ 的阶为 $6$。五个候选点都是挠点，于是 $E({\mathbb{Q}})_{\mathrm{tors}} \cong {\mathbb{Z}}/6$。

> [!IMPORTANT] 定理 3.11（Mazur）
> 对 ${\mathbb{Q}}$ 上的椭圆曲线，$E({\mathbb{Q}})_{\mathrm{tors}}$ 同构于以下 $15$ 个群之一：${\mathbb{Z}}/m$（$1 \le m \le 10$ 或 $m = 12$），${\mathbb{Z}}/2 \times {\mathbb{Z}}/2m$（$1 \le m \le 4$）。

证明从略，它需要研究模曲线 $X_1(N)$ 的有理点。与之对照，$E({\overline{\mathbb{Q}}})_{\mathrm{tors}} \cong ({\mathbb{Q}}/{\mathbb{Z}})^2$；$E({\mathbb{Q}})_{\mathrm{tors}}$ 远小于此，说明 Galois 群在挠点上的作用的像很大（第 3.3 节）。

> [!IMPORTANT] 定理 3.12（Mordell–Weil）
> 对数域 $K$ 上的椭圆曲线 $E$，$E(K)$ 是有限生成阿贝尔群，从而 $E(K) \cong E(K)_{\mathrm{tors}} \oplus {\mathbb{Z}}^r$。整数 $r$ 称为 $E(K)$ 的**秩**（rank）。

证明分为三部分：弱 Mordell–Weil 定理（$E(K)/mE(K)$ 有限）、高度函数的三条性质，以及把二者结合起来的下降引理。下降引理是纯群论的，我们完整证明。

> [!IMPORTANT] 引理 3.13（下降引理）
> 设 $A$ 为阿贝尔群，$m \ge 2$，$A/mA$ 有限。设 $h\colon A \to {\mathbb{R}}_{\ge 0}$ 满足：(i) 对每个 $B$，$\{P : h(P) \le B\}$ 有限；(ii) 对每个 $Q \in A$ 存在 $C_Q$ 使 $h(P + Q) \le 2h(P) + C_Q$ 对一切 $P$ 成立；(iii) 存在 $C$ 使 $h(mP) \ge m^2h(P) - C$。则 $A$ 有限生成。

**证明.** 取 $A/mA$ 的代表元 $Q_1, \dots, Q_s$，令 $C' = \max_i C_{-Q_i}$。任取 $P \in A$，写 $P = mP_1 + Q_{i_1}$。由 (iii)、(ii) 与 $m \ge 2$，

$$
h(P_1) \le \frac{h(P - Q_{i_1}) + C}{m^2} \le \frac{2h(P) + C' + C}{4} .
$$

  对 $P_1$ 重复，得 $P_j = mP_{j+1} + Q_{i_{j+1}}$，且 $h(P_{j+1}) \le \frac12 h(P_j) + c_0$，$c_0 = \frac{C + C'}{4}$。归纳得 $h(P_n) \le 2^{-n}h(P) + c_0(1 + \frac12 + \cdots) \le 2^{-n}h(P) + 2c_0$。取 $n$ 使 $2^{-n}h(P) \le 1$，则 $h(P_n) \le 1 + 2c_0$。此时 $P = m^nP_n + \sum_{j=1}^{n} m^{j-1}Q_{i_j}$，所以 $A$ 由 $Q_1, \dots, Q_s$ 与有限集 $\{P : h(P) \le 1 + 2c_0\}$ 生成。 $\blacksquare$

> [!IMPORTANT] 命题 3.14（朴素高度）
> 设 $E\colon y^2 = x^3 + ax + b$，$a, b \in {\mathbb{Z}}$。对 $P \in E({\mathbb{Q}}) \setminus \{O\}$，写 $x(P) = u/w$（既约，$w > 0$），令 $H(P) = \max(|u|, w)$，$h(P) = \log H(P)$，$h(O) = 0$。则 $h$ 在 $A = E({\mathbb{Q}})$、$m = 2$ 时满足引理 3.13 的 (i)(ii)(iii)。极限 $\hat h(P) = \lim_{n \to \infty} 4^{-n}h(2^nP)$ 存在，与 $h$ 相差有界量，且是 $E({\mathbb{Q}})$ 上的二次型，称为**典范高度**（canonical height）。

**证明要点.** (i) 高度不超过 $B$ 的有理数 $x$ 只有有限个，每个 $x$ 至多对应两个点。(iii) 由 (3.2)，$x(2P) = F(x)/G(x)$，$F = x^4 - 2ax^2 - 8bx + a^2$，$G = 4(x^3 + ax + b)$。$F$ 与 $G$ 的齐次化无公共根，由结式恒等式，$R u^7$、$R w^7$ 都属于 $(F(u,w),G(u,w))$，其中 $R\ne0$ 为齐次结式。因 $\gcd(u,w)=1$，两值的最大公因子整除 $R$。再由紧集 $\max(|u|,|w|)=1$ 上 $\max(|F|,|G|)$ 有正下界及有限上界，得 $|h(2P) - 4h(P)| \le c$。(ii) 由加法公式，$x(P + Q)$ 是 $x(P)$、$y(P)$ 的分式，利用 $y^2 = x^3 + ax + b$ 给出的 $|y| \ll H(P)^{3/2}$ 估计分子分母。最后，$|h(2P) - 4h(P)| \le c$ 使 $4^{-n}h(2^nP)$ 为 Cauchy 列。 $\blacksquare$

> [!IMPORTANT] 命题 3.15（弱 Mordell–Weil 定理）
> 对数域 $K$ 上的 $E$ 与 $m \ge 2$，$E(K)/mE(K)$ 有限。

**证明要点.** **第一步（Kummer 序列）。**乘 $m$ 在 $E(\bar K)$ 上满射（其像是 $E$ 的不可约闭子集且非单点），由短正合列 $0 \to E[m] \to E(\bar K) \xrightarrow{m} E(\bar K) \to 0$ 的上同调长正合列（卷四第 6.1 节）得单射 $\delta\colon E(K)/mE(K) \hookrightarrow H^1(G_K, E[m])$，$\delta(P)(\sigma) = \sigma Q - Q$，$mQ = P$。**第二步（化归）。**取有限 Galois 扩张 $L/K$ 使 $E[m] \subseteq E(L)$、$\mu_m \subseteq L$；$E(K)/mE(K) \to E(L)/mE(L)$ 的核含于有限群 $H^1(\operatorname{Gal}(L/K), E[m])$，故可设 $K = L$。此时 $H^1(G_K, E[m]) = \operatorname{Hom}(G_K, ({\mathbb{Z}}/m)^2) \cong (K^\times/K^{\times m})^2$（卷四第 8.2 节 Kummer 理论）。**第三步（非分歧性）。**令 $S$ 由坏约化素理想、整除 $m$ 的素理想与无穷素位组成。对 $v \notin S$，约化在 $E[m]$ 上单射，惯性群作用在约化曲线上平凡，故 $\sigma Q - Q = O$ 对惯性群中的 $\sigma$ 成立，$\delta(P)$ 在 $v$ 处非分歧。对应的 Kummer 类 $a \in K^\times/K^{\times m}$ 满足 $v(a) \equiv 0 \pmod m$（$v \notin S$）。**第四步（有限性）。**这样的类构成的群夹在 ${\mathcal{O}}_{K,S}^\times/{\mathcal{O}}_{K,S}^{\times m}$ 与 $\operatorname{Cl}({\mathcal{O}}_{K,S})[m]$ 之间，由 $S$-单位定理与类数有限（第 1.2 节）知其有限。 $\blacksquare$

由引理 3.13、命题 3.14（对一般数域用相应的高度）与命题 3.15，$E(K)$ 有限生成；再由卷四第 5.1 节的结构定理得到定理 3.12 中的分解。下降过程给出 $E(K)/mE(K)$ 的上界，即 $m$-**Selmer 群**（Selmer group）$\mathrm{Sel}^{(m)}(E/K) \subseteq H^1(G_K, E[m])$：由在每个完备化 $K_v$ 上都来自 $E(K_v)$ 的类组成。它与 $E(K)/mE(K)$ 的差距由 **Tate–Shafarevich 群**（Tate–Shafarevich group）

$$
\text{Ш}(E/K) = \operatorname{ker}\Bigl(H^1(G_K, E) \to \prod_v H^1(G_{K_v}, E)\Bigr)
$$

度量：$0 \to E(K)/mE(K) \to \mathrm{Sel}^{(m)}(E/K) \to \text{Ш}(E/K)[m] \to 0$ 正合。$\text{Ш}$ 的非零元对应于处处局部有点而整体无点的 $E$ 的挠子（主齐性空间），它们是亏格 $1$ 曲线；第 1.3 节的 $3x^3 + 4y^3 + 5z^3 = 0$ 就给出 $x^3 + y^3 + 60z^3 = 0$ 的 $\text{Ш}$ 中的非零元。

**模 $p$ 约化。**设 $E/{\mathbb{Q}}$ 由极小模型给出，$p$ 为素数。把 $P \in E({\mathbb{Q}})$ 写成本原整数坐标 $(x : y : z)$ 后模 $p$，得约化映射 $E({\mathbb{Q}}) \to \tilde E({\mathbb{F}}_p)$；限制在约化为光滑点的子群 $E_0({\mathbb{Q}})$ 上，它是到 $\tilde E$ 的光滑点群 $\tilde E_{\mathrm{ns}}({\mathbb{F}}_p)$ 的群同态（好约化时 $E_0({\mathbb{Q}}) = E({\mathbb{Q}})$）。若 $p \nmid \Delta$，称 $E$ 在 $p$ 处有**好约化**（good reduction）。若 $\tilde E$ 有结点，称为**乘性约化**（multiplicative reduction），此时 $\tilde E_{\mathrm{ns}}({\mathbb{F}}_p) \cong {\mathbb{F}}_p^\times$（结点两切线在 ${\mathbb{F}}_p$ 上定义，**分裂**）或同构于 ${\mathbb{F}}_{p^2}^\times$ 中范数为 $1$ 的子群（**非分裂**）；若有尖点，称为**加性约化**（additive reduction），$\tilde E_{\mathrm{ns}}({\mathbb{F}}_p) \cong {\mathbb{F}}_p$。约化映射的核是 $E_1({\mathbb{Q}}_p) \cap E({\mathbb{Q}})$。把定理 3.9(1) 证明中的论证推广到一般的极小 Weierstrass 模型（这时要用形式群代替 $t$-坐标的同余），可以证明：在好约化素数 $p$ 处，约化映射在阶与 $p$ 互素的挠点上单射；当 $p \ge 3$ 时它在整个 $E({\mathbb{Q}})_{\mathrm{tors}}$ 上单射。

> [!IMPORTANT] 定理 3.16（Hasse）
> 对有限域 ${\mathbb{F}}_q$ 上的椭圆曲线 $E$，记 $a = q + 1 - \#E({\mathbb{F}}_q)$，则 $|a| \le 2\sqrt q$。

**证明要点.** 这是卷四第 12.3 节曲线 Riemann 假设在 $g = 1$ 时的情形：$Z(E, T) = (1 - aT + qT^2)/((1 - T)(1 - qT))$。直接的证明如下。$q$ 次幂 Frobenius $\varphi(x, y) = (x^q, y^q)$ 是 $E$ 的自同态，$E({\mathbb{F}}_q) = \operatorname{ker}(1 - \varphi)$；$1 - \varphi$ 可分（$\varphi$ 拉回不变微分为零），故 $\#E({\mathbb{F}}_q) = \deg(1 - \varphi)$。次数 $\deg$ 是 $\operatorname{End}(E)$ 上的正定二次型：$\deg\alpha \ge 0$，等号仅当 $\alpha = 0$，且 $\langle\alpha, \beta\rangle = \deg(\alpha + \beta) - \deg\alpha - \deg\beta$ 是双线性的。由 $\deg\varphi = q$ 与 $\deg(1 - \varphi) = q + 1 - a$ 得 $\langle 1, \varphi\rangle = a$，于是对一切整数 $m, n$，$0 \le \deg(m - n\varphi) = m^2 - amn + qn^2$，判别式 $a^2 - 4q \le 0$。 $\blacksquare$

#### 例 3.17（导子 $11$ 的曲线的有理点）

  对例 3.3 的 $E$，点 $(0, 0)$、$(1, -1)$、$(1, 0)$、$(0, -1)$ 都在 $E$ 上，计算得 $2(0, 0) = (1, -1)$，$3(0, 0) = (1, 0)$，$4(0,0) = (0, -1)$，$5(0, 0) = O$。在 $p = 3$ 处 $E$ 有好约化且 $\#\tilde E({\mathbb{F}}_3) = 5$（第 3.4 节），约化单射给出 $\#E({\mathbb{Q}})_{\mathrm{tors}} \mid 5$，故 $E({\mathbb{Q}})_{\mathrm{tors}} \cong {\mathbb{Z}}/5$。进一步可以证明 $E({\mathbb{Q}})$ 的秩为 $0$，故 $E({\mathbb{Q}}) \cong {\mathbb{Z}}/5$。由约化单射，$5 \mid \#\tilde E({\mathbb{F}}_p)$ 对一切 $p \ne 11$ 成立，即 $a_p \equiv 1 + p \pmod 5$。

### 3.1.5 阿贝尔簇、复乘与 Faltings 定理

椭圆曲线是维数为 $1$ 的阿贝尔簇；其高维推广与高亏格曲线的有理点共同构成算术几何的核心景观。

> [!NOTE] 定义 3.18（阿贝尔簇与复乘）
> 1. 域 $k$ 上真、连通、光滑的群概形 $A$ 称为**阿贝尔簇**（abelian variety）；由真性刚性引理，其群律自动交换。当 $k = {\mathbb{C}}$ 时，$g$ 维阿贝尔簇形如紧复环面 ${\mathbb{C}}^g/\Lambda$ 且配备正定 Riemann 形式（即**极化**，polarization，保证其可射影嵌入）。亏格 $g$ 光滑射影曲线 $C$ 的零次 Picard 概形 $\operatorname{Jac}(C) = \mathbf{Pic}^0_{C/k}$（卷四第 12.3 节）是带典范主极化的 $g$ 维阿贝尔簇，称为**Jacobi 簇**（Jacobian variety）。
> 2. 对特征 $0$ 域上的椭圆曲线 $E$，自同态环 $\operatorname{End}_{\bar k}(E)$ 或者为 ${\mathbb{Z}}$，或者是某虚二次域 $K = {\mathbb{Q}}(\sqrt{-d})$ 的序 ${\mathcal{O}}$；后者称 $E$ 具有**复乘**（complex multiplication，简称 CM）。例如 $y^2 = x^3 - x$ 具有 ${\mathbb{Z}}[i]$ 复乘（$(x, y) \mapsto (-x, iy)$），$y^2 = x^3 + 1$ 具有 ${\mathbb{Z}}[\zeta_3]$ 复乘。更一般地，$g$ 维单阿贝尔簇 $A$ 具有复乘，指 $\operatorname{End}(A) \otimes_{\mathbb{Z}} {\mathbb{Q}}$ 包含一个次数为 $2g$ 的 CM 域（全实域的全虚二次扩张）。

定理 3.12 推广到一般阿贝尔簇：对数域 $K$ 上任意阿贝尔簇 $A$，$A(K)$ 仍是有限生成阿贝尔群（Mordell–Weil 定理）；对素数 $\ell \neq \operatorname{char} k$，其 Tate 模 $T_\ell(A) = \varprojlim_n A[\ell^n] \cong {\mathbb{Z}}_\ell^{2g}$。

复乘理论把第 1.3 节的抽象类域论具体化为显式生成元（**Kronecker 青春之梦**）：对有理数域 ${\mathbb{Q}}$，最大阿贝尔扩张 ${\mathbb{Q}}^{\mathrm{ab}}$ 由指数函数 $e^{2\pi i z}$ 的挠值 $\zeta_n$ 生成；对虚二次域 $K$，**复乘主定理**（陈述）断言：若复椭圆曲线 $E$ 的自同态环为极大整数环 ${\mathcal{O}}_K$，则 $j(E)$ 是代数整数，且 $K(j(E))$ 恰为 $K$ 的 Hilbert 类域 $H_K$（第 1.3 节）；进一步添加 $E$ 的挠点经 Weber 函数的坐标，即可生成 $K$ 的全部射线类域，从而构造出 $K^{\mathrm{ab}}$。例如 $h_K = 1$ 的九个虚二次域（第 1.4 节）对应九个有理整数 $j$-不变量（如 $K = {\mathbb{Q}}(\sqrt{-163})$ 对应 $j\bigl(\frac{1 + \sqrt{-163}}{2}\bigr) = -640320^3$）。

另一方面，当数域 $K$ 上光滑射影曲线 $C$ 的亏格 $g \ge 2$ 时，其有理点行为与低亏格情形截然不同：亏格 $g = 0$ 时 $C(K)$ 或为空集，或令 $C \cong {\mathbb{P}}^1_K$ 而含无穷多有理点；亏格 $g = 1$ 时 $C(K)$ 同样可能为空，正如前文的 Selmer 曲线 $3x^3 + 4y^3 + 5z^3 = 0$，仅在 $C(K)$ 非空并选定基点使其成为椭圆曲线后，$C(K)$ 才构成秩可为正的有限生成阿贝尔群。对于 $g \ge 2$，情形则由以下定理刻画：

> [!IMPORTANT] 定理 3.19（Faltings 定理 / Mordell 猜想，陈述）
> 设 $C$ 为数域 $K$ 上亏格 $g \ge 2$ 的光滑射影曲线。则 $K$-有理点集 $C(K)$ 是有限集。

例如当 $n \ge 4$ 时，Fermat 曲线 $x^n + y^n = z^n$ 的亏格为 $(n - 1)(n - 2)/2 \ge 3$（卷四第 12.2 节平面曲线亏格公式），Faltings 定理立即说明其仅有有限组互素整数解（而完全无非平凡解则需要下文定理 3.38 的模性方法）。Faltings 的证明将问题经 Parshin 构造（以 $C(K)$ 中的点为分支点构造在固定有限素位集 $S$ 外好约化的高亏格覆盖曲线族并取其 Jacobi 簇）归约为 **Shafarevich 猜想**（固定维数 $g$ 与坏约化集 $S$ 的主极化阿贝尔簇在 $K$ 上仅有有限个同构类），再借 Faltings 高度、阿贝尔簇 Galois 表示 $V_\ell(A)$ 的半单性以及 **Tate 同源猜想** $\operatorname{Hom}_K(A, B) \otimes_{\mathbb{Z}} {\mathbb{Q}}_\ell \xrightarrow{\sim} \operatorname{Hom}_{G_K}(V_\ell(A), V_\ell(B))$ 完成。对于 $A = \operatorname{Jac}(C)$，当 $r = \operatorname{rank} \operatorname{Jac}(C)(K) < g$ 时，Chabauty–Coleman 的 $p$-进积分方法还能有效界定甚至精确算出 $C(K)$。

## 3.2 模形式与 Hecke 算子

记 $\mathfrak{H} = \{z \in {\mathbb{C}} : \operatorname{Im} z > 0\}$，$q = e^{2\pi i z}$。$\gamma = \bigl(\begin{smallmatrix} a & b\\ c & d\end{smallmatrix}\bigr) \in \mathrm{SL}_2({\mathbb{R}})$ 作用为 $\gamma z = (az + b)/(cz + d)$，且

$$
\operatorname{Im}(\gamma z) = \frac{\operatorname{Im} z}{|cz + d|^2} . \tag{3.3}
$$

$-I$ 平凡作用。令 $S = \bigl(\begin{smallmatrix} 0 & -1\\ 1 & 0\end{smallmatrix}\bigr)$，$T = \bigl(\begin{smallmatrix} 1 & 1\\ 0 & 1\end{smallmatrix}\bigr)$，即 $Sz = -1/z$，$Tz = z + 1$；$\rho = e^{2\pi i/3}$。

### 3.2.1 模群、基本区域与生成元

> [!IMPORTANT] 定理 3.20（基本区域）
> 令 $\mathcal{D} = \{z \in \mathfrak{H} : |z| \ge 1,\ |\operatorname{Re} z| \le \frac12\}$。
>
> 1. 每个 $z \in \mathfrak{H}$ 都与 $\mathcal{D}$ 中某点 $\mathrm{SL}_2({\mathbb{Z}})$-等价。
> 2. 若 $\mathcal{D}$ 中两个不同的点等价，则它们位于边界上，且或者 $\operatorname{Re} z = \pm\frac12$、$z' = z \mp 1$，或者 $|z| = 1$、$z' = -1/z$。
> 3. $\mathcal{D}$ 中点在 $\mathrm{SL}_2({\mathbb{Z}})/\{\pm I\}$ 中的稳定子除以下情形外都平凡：$z = i$（由 $S$ 生成，阶 $2$），$z = \rho$（由 $ST$ 生成，阶 $3$），$z = -\bar\rho$（由 $TS$ 生成，阶 $3$）。
> 4. $\mathrm{SL}_2({\mathbb{Z}})$ 由 $S$ 与 $T$ 生成。

**证明.** (1) 令 $G'$ 为 $S, T$ 生成的子群。固定 $z$。满足 $|cz + d| \le 1$ 的整数对 $(c, d)$ 只有有限个（$|c|\operatorname{Im} z \le 1$，且对每个 $c$ 只有有限个 $d$），由 (3.3)，$\{\operatorname{Im}(\gamma z) : \gamma \in G'\}$ 中大于 $\operatorname{Im} z$ 的值只有有限个，故存在 $\gamma \in G'$ 使 $\operatorname{Im}(\gamma z)$ 最大。适当取 $n$ 使 $z' = T^n\gamma z$ 满足 $|\operatorname{Re} z'| \le \frac12$。若 $|z'| < 1$，则 $\operatorname{Im}(Sz') = \operatorname{Im} z'/|z'|^2 > \operatorname{Im} z'$，与最大性矛盾，故 $z' \in \mathcal{D}$。

  (2)(3) 设 $z, \gamma z \in \mathcal{D}$，不妨 $\operatorname{Im}(\gamma z) \ge \operatorname{Im} z$，即 $|cz + d| \le 1$。$z \in \mathcal{D}$ 蕴含 $\operatorname{Im} z \ge \sqrt3/2$，故 $|c| \le 2/\sqrt3$，$c \in \{0, \pm1\}$。若 $c = 0$，则 $\gamma = \pm T^b$，$|b| \le 1$，$b \ne 0$ 仅当 $\operatorname{Re} z = \pm\frac12$。若 $c = \pm1$，以 $-\gamma$ 代替可设 $c = 1$，$|z + d| \le 1$ 在 $\mathcal{D}$ 中迫使 $d = 0$，除非 $z = \rho$（$d \in \{0, 1\}$）或 $z = -\bar\rho$（$d \in \{0, -1\}$）。$d = 0$ 时 $|z| \le 1$，故 $|z| = 1$，$\gamma = \bigl(\begin{smallmatrix} a & -1\\ 1 & 0\end{smallmatrix}\bigr)$，$\gamma z = a - 1/z$，它在 $\mathcal{D}$ 中迫使 $a = 0$，除非 $z \in \{\rho, -\bar\rho\}$ 且 $a \in \{0, \pm 1\}$。逐一检查这些有限情形即得 (2) 与 (3)。

  (4) 取 $\mathcal{D}$ 的内点 $z_0 = 2i$。对 $\gamma \in \mathrm{SL}_2({\mathbb{Z}})$，由 (1) 的证明存在 $g \in G'$ 使 $g\gamma z_0 \in \mathcal{D}$。$z_0$ 与 $g\gamma z_0$ 等价且 $z_0$ 是内点，由 (2) 二者相等，由 (3) $g\gamma = \pm I$。而 $-I = S^2 \in G'$，故 $\gamma \in G'$。 $\blacksquare$

> [!NOTE] 定义 3.21（同余子群）
> 对 $N \ge 1$，令 $\Gamma(N) = \operatorname{ker}(\mathrm{SL}_2({\mathbb{Z}}) \to \mathrm{SL}_2({\mathbb{Z}}/N))$，
>
> $$
> \Gamma_0(N) = \Bigl\{\begin{pmatrix} a & b\\ c & d\end{pmatrix} \in \mathrm{SL}_2({\mathbb{Z}}) : c \equiv 0 \pmod N\Bigr\}.
> $$
>
>   包含某个 $\Gamma(N)$ 的子群称为**同余子群**（congruence subgroup）。$\Gamma_0(N)$ 在 $\mathrm{SL}_2({\mathbb{Z}})$ 中的指数为 $N\prod_{p \mid N}(1 + 1/p)$：陪集 $\Gamma_0(N)\gamma$ 由 $\gamma$ 的第二行在 ${\mathbb{P}}^1({\mathbb{Z}}/N)$ 中的类决定，而 $\#{\mathbb{P}}^1({\mathbb{Z}}/p^e) = p^e + p^{e-1}$（$N = p$ 的情形见习题 3.3）。$\Gamma$ 作用在 ${\mathbb{P}}^1({\mathbb{Q}}) = {\mathbb{Q}} \cup \{\infty\}$ 上的轨道称为 $\Gamma$ 的**尖点**（cusp），只有有限个；$\mathrm{SL}_2({\mathbb{Z}})$ 只有一个尖点 $\infty$。

### 3.2.2 模形式、Eisenstein 级数与判别式 $\Delta$

对 $\gamma \in \mathrm{SL}_2({\mathbb{Z}})$ 与 $\mathfrak{H}$ 上的函数 $f$，令 $(f|_k\gamma)(z) = (cz + d)^{-k}f(\gamma z)$。记自守因子 $J(\gamma, z) = cz + d$（不要与 $j$-不变量混淆），直接做矩阵乘法可验证 $J(\gamma\gamma', z) = J(\gamma, \gamma'z)\,J(\gamma', z)$，由此得 $f|_k(\gamma\gamma') = (f|_k\gamma)|_k\gamma'$。另由 $ad - bc = 1$ 有 $\frac{d}{dz}(\gamma z) = (cz + d)^{-2}$。

> [!NOTE] 定义 3.22（模形式与尖点形式）
> 设 $\Gamma \subseteq \mathrm{SL}_2({\mathbb{Z}})$ 为同余子群，$k \in {\mathbb{Z}}$。权 $k$ 的**模形式**（modular form）是全纯函数 $f\colon \mathfrak{H} \to {\mathbb{C}}$，满足：(i) $f|_k\gamma = f$ 对一切 $\gamma \in \Gamma$ 成立；(ii) 对每个 $\alpha \in \mathrm{SL}_2({\mathbb{Z}})$，$f|_k\alpha$ 有展开 $\sum_{n \ge 0} a_n e^{2\pi inz/h}$（$h \ge 1$），即 $f$ 在每个尖点处全纯。若在每个尖点处 $a_0 = 0$，称 $f$ 为**尖点形式**（cusp form）。它们构成有限维空间 $S_k(\Gamma) \subseteq M_k(\Gamma)$。对 $\Gamma = \mathrm{SL}_2({\mathbb{Z}})$，由 $T \in \Gamma$，条件 (ii) 只需对 $\alpha = I$ 检验，$f = \sum_{n \ge 0} a_nq^n$ 称为 **$q$-展开**；由 $-I \in \Gamma$，$k$ 为奇数时 $M_k = 0$。

权 $2$ 的条件 $f(\gamma z)\,d(\gamma z) = f(z)\,dz$ 说明 $f(z)\,dz$ 是 $\Gamma$-不变微分，$S_2(\Gamma_0(N))$ 与紧化模曲线 $X_0(N) = \Gamma_0(N)\backslash(\mathfrak{H} \cup {\mathbb{P}}^1({\mathbb{Q}}))$ 上的全纯微分一一对应，故 $\dim S_2(\Gamma_0(N))$ 等于 $X_0(N)$ 的亏格。

> [!IMPORTANT] 定理 3.23（Eisenstein 级数）
> 设 $k \ge 4$ 为偶数。级数 $G_k(z) = \sum_{(c,d) \ne (0,0)}(cz + d)^{-k}$ 在 $\mathfrak{H}$ 的紧子集上绝对一致收敛，$G_k \in M_k(\mathrm{SL}_2({\mathbb{Z}}))$，且
>
> $$
> G_k = 2\zeta(k)E_k, \qquad E_k = 1 - \frac{2k}{B_k}\sum_{n \ge 1}\sigma_{k-1}(n)q^n,
> $$
>
>   其中 $\sigma_{k-1}(n) = \sum_{d \mid n}d^{k-1}$，$B_k$ 为 Bernoulli 数。特别地 $E_4 = 1 + 240\sum\sigma_3(n)q^n$，$E_6 = 1 - 504\sum\sigma_5(n)q^n$。

**证明.** 收敛：在紧集上 $|cz + d| \ge \epsilon\max(|c|, |d|)$，而满足 $\max(|c|, |d|) = r$ 的整数对有 $8r$ 个，$\sum_r 8r \cdot r^{-k} < \infty$（$k \ge 3$）。模性：$(c, d) \mapsto (c, c + d)$ 与 $(c, d) \mapsto (d, -c)$ 是 ${\mathbb{Z}}^2 \setminus 0$ 的双射，给出 $G_k(z + 1) = G_k(z)$ 与 $G_k(-1/z) = z^kG_k(z)$，由定理 3.20(4) 即得 $G_k|_k\gamma = G_k$。$q$-展开：对 $\pi\cot\pi z = \frac1z + \sum_{m \ge 1}\bigl(\frac1{z + m} + \frac1{z - m}\bigr) = \pi i - 2\pi i\sum_{n \ge 0}q^n$ 求 $k - 1$ 阶导数，得 Lipschitz 公式 $\sum_{m \in {\mathbb{Z}}}(z + m)^{-k} = \frac{(-2\pi i)^k}{(k-1)!}\sum_{n \ge 1}n^{k-1}q^n$。把 $G_k$ 中 $c = 0$ 的项（贡献 $2\zeta(k)$）与 $\pm c$ 的项合并，以 $cz$ 代 $z$ 应用 Lipschitz 公式，得 $G_k = 2\zeta(k) + \frac{2(2\pi i)^k}{(k-1)!}\sum_{n \ge 1}\sigma_{k-1}(n)q^n$。代入 $\zeta(k) = -\frac{(2\pi i)^k B_k}{2\cdot k!}$ 即得结论。由 $B_4 = -\frac1{30}$、$B_6 = \frac1{42}$ 得 $E_4$、$E_6$。 $\blacksquare$

令 $\Delta = (E_4^3 - E_6^2)/1728 \in M_{12}$。其 $q$-展开的常数项为 $0$，$q$ 的系数为 $(3\cdot 240 + 2 \cdot 504)/1728 = 1$，故 $\Delta$ 是非零尖点形式，写作 $\Delta = \sum_{n \ge 1}\tau(n)q^n$，$\tau$ 称为 **Ramanujan $\tau$ 函数**（Ramanujan tau function）。对格 $\Lambda_z = {\mathbb{Z}} z + {\mathbb{Z}}$，$g_2 = 60G_4 = \frac43\pi^4E_4$，$g_3 = 140G_6 = \frac8{27}\pi^6E_6$，于是 $g_2^3 - 27g_3^2 = (2\pi)^{12}\Delta$，而

$$
j(z) = \frac{1728\, g_2^3}{g_2^3 - 27g_3^2} = \frac{E_4^3}{\Delta} = q^{-1} + 744 + 196884q + \cdots
$$

是复椭圆曲线 ${\mathbb{C}}/\Lambda_z$ 的 $j$-不变量（定理 3.7）。$\Delta$ 还有乘积公式：

> [!IMPORTANT] 定理 3.24（Jacobi 乘积公式）
> $\Delta(z) = q\prod_{n \ge 1}(1 - q^n)^{24}$。

**证明要点.** 令 $\eta(z) = q^{1/24}\prod_{n \ge 1}(1 - q^n)$。对数导数给出 $\frac{d}{dz}\log\eta = \frac{2\pi i}{24}E_2$，$E_2 = 1 - 24\sum\sigma_1(n)q^n$。由 $E_2$ 的变换律（见下面的误区）积分得 $\eta(-1/z) = \sqrt{z/i}\,\eta(z)$，故 $\eta^{24} \in S_{12}$。由下文推论 3.26，$\dim S_{12} = 1$，比较 $q$ 的系数得 $\eta^{24} = \Delta$。 $\blacksquare$

> [!WARNING] 权 $2$ 的 Eisenstein 级数不是模形式
> $k = 2$ 时 $\sum(cz + d)^{-2}$ 不绝对收敛。按先对 $d$ 后对 $c$ 的顺序求和，仍可得到 $G_2 = 2\zeta(2)E_2$，$E_2 = 1 - 24\sum\sigma_1(n)q^n$，它满足 $E_2(z + 1) = E_2(z)$，但
>
> $$
> E_2(-1/z) = z^2E_2(z) + \frac{12z}{2\pi i} .
> $$
>
>   多出的一项正是两种求和顺序之差。这与价公式一致：$M_2(\mathrm{SL}_2({\mathbb{Z}})) = 0$（推论 3.26）。失效的程度由非全纯修正项度量：$E_2^*(z) = E_2(z) - \frac{3}{\pi\operatorname{Im}z}$ 满足权 $2$ 的变换律，但不是全纯函数。对 $N \ge 2$，$E_2(z) - NE_2(Nz) \in M_2(\Gamma_0(N))$ 是真正的模形式，因为两项的非全纯修正相消。

### 3.2.3 价公式与维数公式

对 $\mathrm{SL}_2({\mathbb{Z}})$ 的非零亚纯模形式 $f$ 与 $p \in \mathfrak{H}$，$v_p(f)$ 为其在 $p$ 处的阶；$v_\infty(f)$ 为 $q$-展开中第一个非零项的次数。$v_p(f)$ 只依赖于 $p$ 的 $\mathrm{SL}_2({\mathbb{Z}})$-轨道。

> [!IMPORTANT] 定理 3.25（价公式）
> 设 $f$ 为权 $k$ 的非零模形式（对 $\mathrm{SL}_2({\mathbb{Z}})$）。则
>
> $$
> v_\infty(f) + \tfrac12 v_i(f) + \tfrac13 v_\rho(f) + \sideset{}{^*}\sum_{p} v_p(f) = \frac{k}{12},
> $$
>
>   其中 $\sum^*$ 取遍 $\mathrm{SL}_2({\mathbb{Z}})\backslash\mathfrak{H}$ 中 $i$ 与 $\rho$ 以外的轨道。

**证明要点.** 沿截断的基本区域 $\mathcal{D}$ 的边界（顶边取 $\operatorname{Im} z = Y$，并在 $i$、$\rho$、$-\bar\rho$ 和其余边界零点处挖去小圆弧）对 $\frac{1}{2\pi i}\frac{f'}{f}dz$ 积分，普通边界零点成对出现，两个半圆各按半重数计，合起来与内部零点一同给出 $\sum^*$。两条竖直边由 $T$ 配对，积分相消；顶边在变量 $q$ 下是绕 $0$ 的小圆周，贡献 $-v_\infty(f)$；在 $i$ 与 $\rho$、$-\bar\rho$ 处的小圆弧分别是整圆的 $\frac12$ 与 $\frac16$、$\frac16$，贡献 $-\frac12v_i(f)$ 与 $-\frac13v_\rho(f)$。单位圆上的两段弧由 $S$ 配对，由 $f(Sz) = z^kf(z)$ 有 $\frac{f'}{f}(Sz)\,d(Sz) = k\frac{dz}{z} + \frac{f'}{f}(z)\,dz$，两段积分之和化为 $-k\frac{dz}{z}$ 沿单位圆上从 $\rho$ 到 $i$ 的一段（圆心角 $\pi/6$）的积分，按边界定向贡献 $\frac{k}{12}$。整理即得。 $\blacksquare$

> [!IMPORTANT] 推论 3.26（$M_k(\mathrm{SL}_2({\mathbb{Z}}))$ 的结构）
> 1. $k < 0$、$k$ 为奇数或 $k = 2$ 时 $M_k = 0$；$M_0 = {\mathbb{C}}$。
> 2. $\Delta$ 在 $\mathfrak{H}$ 上处处不为零，在 $\infty$ 处有单零点；乘以 $\Delta$ 给出同构 $M_{k-12} \xrightarrow{\sim} S_k$。
> 3. $k \ge 4$ 为偶数时 $M_k = {\mathbb{C}} E_k \oplus S_k$，且对偶数 $k \ge 0$，
>
> $$
> \dim M_k = \begin{cases} \lfloor k/12\rfloor, & k \equiv 2 \pmod{12},\\ \lfloor k/12\rfloor + 1, & \text{否则}. \end{cases}
> $$
> 4. 分次代数 $\bigoplus_k M_k = {\mathbb{C}}[E_4, E_6]$，且 $E_4, E_6$ 代数无关。

**证明.** (1) 价公式左边非负，故 $k < 0$ 时 $M_k = 0$；$k$ 为奇数的情形已在定义中说明。$k = 2$ 时右边为 $\frac16$，但 $n + \frac{n'}2 + \frac{n''}3$（$n, n', n'' \ge 0$ 为整数）不能等于 $\frac16$。$k = 0$ 时对 $f - f(\infty)$ 用价公式：若它非零，则 $v_\infty \ge 1 > 0 = \frac{0}{12}$，矛盾。(2) 对 $\Delta$ 有 $v_\infty(\Delta) \ge 1$ 且右边为 $1$，故 $v_\infty(\Delta) = 1$ 且其余各项为零。对 $f \in S_k$，$f/\Delta$ 在 $\mathfrak{H}$ 上全纯，在 $\infty$ 处 $v_\infty \ge 0$，权为 $k - 12$。(3) $E_k(\infty) = 1$，故 $f \mapsto f(\infty)$ 在 $M_k$ 上满射，核为 $S_k$。于是 $\dim M_k = 1 + \dim M_{k-12}$（$k \ge 4$ 偶），结合 (1) 中 $\dim M_0 = 1$、$\dim M_2 = 0$ 与 $M_{k} = 0$（$k < 0$）归纳即得。(4) 对偶数 $k \ge 4$ 取 $4a + 6b = k$，$E_4^aE_6^b$ 在 $\infty$ 处取值 $1$，故 $M_k = {\mathbb{C}} E_4^aE_6^b \oplus \Delta M_{k-12}$，而 $\Delta = (E_4^3 - E_6^2)/1728$，归纳得生成性。若有非平凡关系，可设其为齐次的，且（乘以 $E_4$、$E_6$ 的幂后）权 $k \equiv 0 \pmod{12}$；除以 $E_6^{k/6}$ 得 $E_4^3/E_6^2$ 满足非零多项式，从而为常数。但 $E_4(\rho) = 0 \ne E_6(\rho)$（价公式对 $k = 4$ 给出 $v_\rho(E_4) = 1$，对 $k = 6$ 给出 $v_i(E_6) = 1$ 而 $E_6$ 无其他零点），矛盾。 $\blacksquare$

### 3.2.4 Hecke 算子与同余子群 $\Gamma_0(N)$

对 $\alpha = \bigl(\begin{smallmatrix} a & b\\ c & d\end{smallmatrix}\bigr) \in \mathrm{GL}_2({\mathbb{Q}})$，$\det\alpha > 0$，令 $(f|_k\alpha)(z) = (\det\alpha)^{k-1}(cz + d)^{-k}f(\alpha z)$，仍有 $f|_k(\alpha\beta) = (f|_k\alpha)|_k\beta$。记 $M^{(n)}$ 为行列式为 $n$ 的整数矩阵全体，

$$
X_n = \Bigl\{\begin{pmatrix} a & b\\ 0 & d\end{pmatrix} : ad = n,\ a \ge 1,\ 0 \le b < d\Bigr\}.
$$

> [!NOTE] 定义 3.27（Hecke 算子）
> 对 $f \in M_k(\mathrm{SL}_2({\mathbb{Z}}))$ 与 $n \ge 1$，**Hecke 算子**（Hecke operator）定义为
>
> $$
> T_nf = \sum_{\alpha \in X_n} f|_k\alpha = n^{k-1}\!\!\sum_{\substack{ad = n\\ 0 \le b < d}}\! d^{-k}f\Bigl(\frac{az + b}{d}\Bigr).
> $$

> [!IMPORTANT] 命题 3.28（Hecke 算子的 $q$-展开）
> 若 $f = \sum_{m \ge 0}c(m)q^m \in M_k$，则 $T_nf \in M_k$，且
>
> $$
> T_nf = \sum_{m \ge 0}\Bigl(\sum_{d \mid (m, n)} d^{k-1}c\bigl(mn/d^2\bigr)\Bigr)q^m . \tag{3.4}
> $$
>
>   特别地 $T_p$ 把 $c(m)$ 变为 $c(mp) + p^{k-1}c(m/p)$（$p \nmid m$ 时后一项为零），$T_n$ 保持 $S_k$，且 $T_nf$ 的 $q$ 系数为 $c(n)$。

**证明.** **第一步（$X_n$ 是 $\mathrm{SL}_2({\mathbb{Z}})\backslash M^{(n)}$ 的代表系）。**左乘 $\mathrm{SL}_2({\mathbb{Z}})$ 的元素相当于整数行变换。对第一列做 Euclid 算法可把 $\alpha \in M^{(n)}$ 化为上三角形，再乘 $-I$ 使对角元为正，最后左乘 $T^j$ 把 $b$ 改为 $b + jd$，约化到 $0 \le b < d$。若 $\gamma\alpha = \alpha'$ 且 $\alpha, \alpha' \in X_n$，则 $\gamma = \alpha'\alpha^{-1}$ 是对角元为正的上三角整数矩阵，行列式为 $1$，故 $\gamma = T^j$，再由 $0 \le b, b' < d$ 得 $j = 0$。

  **第二步（模性）。**对 $\gamma \in \mathrm{SL}_2({\mathbb{Z}})$，$\alpha \mapsto \alpha\gamma$ 是 $M^{(n)}$ 的双射且与左乘交换，故 $\{\alpha\gamma : \alpha \in X_n\}$ 也是代表系：$\alpha\gamma = \gamma_\alpha\alpha'$，$\gamma_\alpha \in \mathrm{SL}_2({\mathbb{Z}})$，$\alpha \mapsto \alpha'$ 是 $X_n$ 的置换。于是 $(T_nf)|_k\gamma = \sum f|_k(\gamma_\alpha\alpha') = \sum (f|_k\gamma_\alpha)|_k\alpha' = \sum f|_k\alpha' = T_nf$。

  **第三步（系数）。**$\sum_{0 \le b < d}e^{2\pi imb/d}$ 在 $d \mid m$ 时为 $d$，否则为 $0$，故 $\sum_b f\bigl(\frac{az + b}d\bigr) = d\sum_{m'}c(dm')q^{am'}$。于是 $T_nf = \sum_{ad = n}a^{k-1}\sum_{m'}c(dm')q^{am'}$。取 $q^m$ 的系数，$a$ 跑遍 $(m, n)$ 的因子，$m' = m/a$，$d = n/a$，即得 (3.4)（把求和变量 $a$ 改记为 $d$）。只出现 $m \ge 0$ 的项，故 $T_nf$ 在 $\infty$ 处全纯；$m = 0$ 时系数为 $\sigma_{k-1}(n)c(0)$，故 $T_n$ 保持 $S_k$；$m = 1$ 时系数为 $c(n)$。 $\blacksquare$

> [!IMPORTANT] 定理 3.29（Hecke 关系）
> 在 $M_k(\mathrm{SL}_2({\mathbb{Z}}))$ 上，$T_mT_n = T_{mn}$（$\gcd(m, n) = 1$），$T_pT_{p^r} = T_{p^{r+1}} + p^{k-1}T_{p^{r-1}}$（$p$ 素数，$r \ge 1$），且一切 $T_n$ 两两交换。

**证明.** $q$-展开映射是单射，故只需比较 (3.4) 给出的系数。设 $\gcd(m, n) = 1$。$T_mT_nf$ 的第 $l$ 个系数为

$$
\sum_{e \mid (l, m)} e^{k-1}\!\!\sum_{d \mid (lm/e^2, n)}\!\! d^{k-1}c\Bigl(\frac{lmn}{(de)^2}\Bigr).
$$

  因 $d \mid n$ 与 $m$、$e$ 互素，$d \mid lm/e^2$ 等价于 $d \mid l$。而 $(d, e) \mapsto de$ 是 $\{d \mid (l, n)\} \times \{e \mid (l, m)\}$ 到 $\{\delta \mid (l, mn)\}$ 的双射，故上式等于 $T_{mn}f$ 的第 $l$ 个系数。对素数幂，记 $v = v_p(l)$，三项的第 $l$ 个系数依次为

$$
\begin{aligned}
      T_pT_{p^r}&: \textstyle\sum_{i=0}^{\min(v+1, r)} p^{i(k-1)}c_i + \sum_{i=1}^{\min(v, r+1)} p^{i(k-1)}c_i, \\
      T_{p^{r+1}}&: \textstyle\sum_{i=0}^{\min(v, r+1)} p^{i(k-1)}c_i, \qquad c_i \coloneqq c(lp^{r+1-2i}),\\
      p^{k-1}T_{p^{r-1}}&: \textstyle\sum_{i=1}^{\min(v, r-1)+1} p^{i(k-1)}c_i ,
    \end{aligned}
$$

  其中第一行前一和来自 $T_p$ 的 $c(lp)$ 项，后一和来自 $p^{k-1}c(l/p)$ 项（$v = 0$ 时为空）。第一行减第二行等于 $\sum_{i=1}^{\min(v+1, r)}p^{i(k-1)}c_i$，与第三行相同。交换性：由递推，$T_{p^r}$ 是 $T_p$ 的整系数多项式，再结合互素情形即得。 $\blacksquare$

> [!IMPORTANT] 推论 3.30（特征形式与 Euler 积）
> 设 $0 \ne f \in M_k$，$k > 0$，且 $T_nf = \lambda_nf$ 对一切 $n$ 成立。则 $c(1) \ne 0$；规范化使 $c(1) = 1$ 后，$c(n) = \lambda_n$，从而 $c(mn) = c(m)c(n)$（$\gcd(m, n) = 1$），$c(p^{r+1}) = c(p)c(p^r) - p^{k-1}c(p^{r-1})$，并且在 $\operatorname{Re}s$ 充分大时
>
> $$
> L(f, s) \coloneqq \sum_{n \ge 1}c(n)n^{-s} = \prod_p\bigl(1 - c(p)p^{-s} + p^{k-1-2s}\bigr)^{-1}. \tag{3.5}
> $$
>
>   特别地 $\tau(mn) = \tau(m)\tau(n)$（$\gcd(m, n) = 1$），$\tau(p^{r+1}) = \tau(p)\tau(p^r) - p^{11}\tau(p^{r-1})$。

**证明.** 由命题 3.28，$T_nf$ 的 $q$ 系数 $c(n)$ 等于 $\lambda_nc(1)$。若 $c(1) = 0$，则 $c(n) = 0$（$n \ge 1$），$f$ 为常数，与 $k > 0$ 矛盾。乘法关系由定理 3.29 得到。乘法性给出 $L(f, s) = \prod_p\sum_r c(p^r)p^{-rs}$，递推给出 $(1 - c(p)X + p^{k-1}X^2)\sum_r c(p^r)X^r = 1$，代入 $X = p^{-s}$ 即得 (3.5)。由推论 3.26，$\dim S_{12} = 1$，$T_n$ 保持 $S_{12} = {\mathbb{C}}\Delta$，故 $\Delta$ 是规范化特征形式。 $\blacksquare$

例如 $\tau(2) = -24$，$\tau(3) = 252$，$\tau(6) = -6048 = \tau(2)\tau(3)$，$\tau(4) = \tau(2)^2 - 2^{11} = -1472$。Deligne 由 Weil 猜想（卷四第 12.3 节）证明了 $|\tau(p)| \le 2p^{11/2}$，这是 Ramanujan 的猜想。

**水平 $N$ 的情形。**对 $p \nmid N$，在 $M_k(\Gamma_0(N))$ 上仍可定义 $T_p$，其在 $q$-展开上的作用与命题 3.28 相同；对 $p \mid N$ 定义 $U_p\colon c(m) \mapsto c(mp)$。这些算子两两交换，并且对 Petersson 内积 $\langle f, g\rangle = \int_{\Gamma_0(N)\backslash\mathfrak{H}}f\bar g\,y^k\frac{dx\,dy}{y^2}$，$T_n$（$\gcd(n, N) = 1$）是自伴的，故 $S_k(\Gamma_0(N))$ 有由它们的公共特征向量构成的基。

> [!IMPORTANT] 定理 3.31（新形式）
> $S_k(\Gamma_0(N)) = S_k^{\mathrm{old}} \oplus S_k^{\mathrm{new}}$，其中旧形式空间由 $f(dz)$（$f \in S_k(\Gamma_0(M))$，$M \mid N$，$M \ne N$，$dM \mid N$）张成，新形式空间是它在 Petersson 内积下的正交补。$S_k^{\mathrm{new}}$ 有唯一一组由规范化（$c(1) = 1$）的、对一切 $T_p$（$p \nmid N$）与 $U_p$（$p \mid N$）都是特征向量的形式构成的基，称为**新形式**（newform）。新形式 $f$ 满足 $c(mn) = c(m)c(n)$（$\gcd(m, n) = 1$），且
>
> $$
> L(f, s) = \prod_{p \nmid N}\bigl(1 - c(p)p^{-s} + p^{k-1-2s}\bigr)^{-1}\prod_{p \mid N}\bigl(1 - c(p)p^{-s}\bigr)^{-1}.
> $$
>
>   若两个新形式的 $c(p)$ 对几乎所有 $p$ 相同，则二者相等（重数一）。

证明从略（Atkin–Lehner 理论）；Euler 积的推导与推论 3.30 相同，只是 $p \mid N$ 时递推变为 $c(p^{r+1}) = c(p)c(p^r)$。

#### 例 3.32（水平 $11$ 的新形式）

  $X_0(11)$ 的亏格为 $1$，故 $\dim S_2(\Gamma_0(11)) = 1$。可以证明（利用 $\eta$ 的变换律）

$$
f_{11} = \eta(z)^2\eta(11z)^2 = q\prod_{n \ge 1}(1 - q^n)^2(1 - q^{11n})^2
$$

  属于 $S_2(\Gamma_0(11))$。水平 $1$ 没有权 $2$ 尖点形式，故 $f_{11}$ 是新形式，对一切 $T_p$（$p \ne 11$）与 $U_{11}$ 均为特征向量。按定理 3.31，其系数 $c(n)$ 满足互素乘法性 $c(mn) = c(m)c(n)$，对好素数 $p \ne 11$ 满足 $c(p^{r+1}) = c(p)c(p^r) - p\,c(p^{r-1})$，而在坏素数 $p = 11$ 处满足 $c(11^{r+1}) = c(11)c(11^r)$，这些关系将在第 3.4 节作数值验证。展开为 $f_{11} = q - 2q^2 - q^3 + 2q^4 + q^5 + 2q^6 - 2q^7 - 2q^9 - 2q^{10} + q^{11} + \cdots$，其中 $q^8$ 的系数为 $0$。

## 3.3 $L$-函数、Galois 表示与 Langlands 纲领

### 3.3.1 $L$-函数与 Euler 积

> [!NOTE] 定义 3.33（椭圆曲线的 $L$-函数）
> 设 $E/{\mathbb{Q}}$ 由极小模型给出。对每个素数 $p$，令 $a_p = p + 1 - \#\tilde E({\mathbb{F}}_p)$，这里 $\#\tilde E({\mathbb{F}}_p)$ 计入约化曲线的全部射影点（包括奇点）。于是好约化时 $a_p$ 即 Hasse 定理中的量；分裂乘性、非分裂乘性、加性约化时分别有 $a_p = 1, -1, 0$。定义
>
> $$
> L(E, s) = \prod_{p \nmid N}\bigl(1 - a_pp^{-s} + p^{1-2s}\bigr)^{-1}\prod_{p \mid N}\bigl(1 - a_pp^{-s}\bigr)^{-1}.
> $$
>
>   其中 $N = N_E$ 为**导子**（conductor）：$N = \prod p^{f_p}$，好约化时 $f_p = 0$，乘性约化时 $f_p = 1$，加性约化时 $f_p \ge 2$（$p \ge 5$ 时 $f_p = 2$）。

例如例 3.3 的曲线 $\Delta = -11$，在 $11$ 处为分裂乘性约化（结点 $(8, 5)$ 处的两条切线斜率是 ${\mathbb{F}}_{11}$ 中的元素），$N = 11$，$a_{11} = 1$。

> [!IMPORTANT] 命题 3.34（收敛域）
> $L(E, s)$ 的 Euler 积在 $\operatorname{Re}s > \frac32$ 时绝对收敛，展开为 Dirichlet 级数 $\sum a_nn^{-s}$，$a_n \in {\mathbb{Z}}$，$|a_n| \le d(n)\sqrt n$（$d(n)$ 为因子个数）。

**证明.** 对 $p \nmid N$，写 $1 - a_pX + pX^2 = (1 - \alpha_pX)(1 - \beta_pX)$。由定理 3.16，判别式 $a_p^2 - 4p \le 0$，故 $\beta_p = \bar\alpha_p$，$|\alpha_p| = |\beta_p| = \sqrt p$。于是 $a_{p^r} = \sum_{i + j = r}\alpha_p^i\beta_p^j$，$|a_{p^r}| \le (r + 1)p^{r/2}$；坏素数处 $|a_{p^r}| \le 1$。乘法性给出 $|a_n| \le d(n)\sqrt n$。当 $\sigma = \operatorname{Re}s > \frac32$ 时 $\sum_n d(n)n^{1/2 - \sigma} < \infty$，故级数与乘积绝对收敛。 $\blacksquare$

对水平 $1$ 的尖点形式可以完整证明解析延拓与函数方程，这给出了模形式 $L$-函数的原型。

> [!IMPORTANT] 定理 3.35（Hecke）
> 设 $k$ 为偶数，$f = \sum_{n \ge 1}c(n)q^n \in S_k(\mathrm{SL}_2({\mathbb{Z}}))$。则 $|c(n)| \le Cn^{k/2}$；$L(f, s)$ 在 $\operatorname{Re}s > \frac k2 + 1$ 时绝对收敛；$\Lambda(f, s) = (2\pi)^{-s}\Gamma(s)L(f, s)$ 延拓为整函数，且 $\Lambda(f, k - s) = (-1)^{k/2}\Lambda(f, s)$。

**证明.** **系数估计。**$\phi(z) = y^{k/2}|f(z)|$（$y = \operatorname{Im}z$）由 (3.3) 与 $|f(\gamma z)| = |cz + d|^k|f(z)|$ 知为 $\mathrm{SL}_2({\mathbb{Z}})$-不变的。在 $\mathcal{D}$ 中 $y \to \infty$ 时 $f = O(e^{-2\pi y})$，故 $\phi$ 在 $\mathcal{D}$ 上有界，从而在 $\mathfrak{H}$ 上以某个 $M$ 为界。由 $c(n) = \int_0^1 f(x + iy)e^{-2\pi in(x + iy)}dx$ 得 $|c(n)| \le My^{-k/2}e^{2\pi ny}$，取 $y = 1/n$ 得 $|c(n)| \le Me^{2\pi}n^{k/2}$。由此 $L(f, s)$ 在 $\operatorname{Re}s > \frac k2 + 1$ 时绝对收敛。

  **Mellin 变换。**对 $\operatorname{Re}s > \frac k2 + 1$，由 $\int_0^\infty e^{-2\pi ny}y^{s-1}dy = (2\pi n)^{-s}\Gamma(s)$ 与绝对收敛性逐项积分，得 $\Lambda(f, s) = \int_0^\infty f(iy)y^{s-1}dy$。由 $f(-1/z) = z^kf(z)$ 取 $z = iy$ 得 $f(i/y) = (-1)^{k/2}y^kf(iy)$。把积分在 $y = 1$ 处拆开，并在 $\int_0^1$ 中代换 $y \mapsto 1/y$，

$$
\Lambda(f, s) = \int_1^\infty f(iy)\bigl(y^{s-1} + (-1)^{k/2}y^{k-1-s}\bigr)dy .
$$

  因 $f(iy)$ 在 $y \to \infty$ 时指数衰减，右边对一切 $s$ 收敛并定义整函数；以 $k - s$ 代 $s$ 即见 $\Lambda(f, k - s) = (-1)^{k/2}\Lambda(f, s)$。 $\blacksquare$

对水平 $N$ 的新形式，Atkin–Lehner 对合 $f \mapsto N^{-k/2}z^{-k}f(-1/(Nz))$ 以 $f$ 为特征向量，同样的论证给出 $\Lambda_N(f, s) = N^{s/2}(2\pi)^{-s}\Gamma(s)L(f, s)$ 的解析延拓与函数方程 $\Lambda_N(f, k - s) = \pm\Lambda_N(f, s)$。

### 3.3.2 Tate 模与 $\ell$-进 Galois 表示

> [!NOTE] 定义 3.36（Tate 模）
> 设 $E$ 为 $k$ 上的椭圆曲线，$\ell \ne \operatorname{char} k$ 为素数。**Tate 模**（Tate module）是逆极限 $T_\ell(E) = \varprojlim_n E[\ell^n]$，转移映射为乘 $\ell$。由定理 3.8，$T_\ell(E) \cong {\mathbb{Z}}_\ell^2$。$G_k = \operatorname{Gal}(\bar k/k)$ 作用在每个 $E[\ell^n]$ 上并与转移映射相容，给出连续表示 $\rho_{E,\ell}\colon G_k \to \operatorname{Aut}_{{\mathbb{Z}}_\ell}(T_\ell(E)) \cong \mathrm{GL}_2({\mathbb{Z}}_\ell)$。记 $V_\ell(E) = T_\ell(E) \otimes_{{\mathbb{Z}}_\ell}{\mathbb{Q}}_\ell$。

对 $k = {\mathbb{C}}$，$E({\mathbb{C}}) = {\mathbb{C}}/\Lambda$，$E[\ell^n] = \ell^{-n}\Lambda/\Lambda \cong \Lambda/\ell^n\Lambda$，故 $T_\ell(E) = \Lambda \otimes {\mathbb{Z}}_\ell$，而 $\Lambda = H_1(E({\mathbb{C}}), {\mathbb{Z}})$；对偶地，$H^1_{\text{ét}}(E_{\bar k}, {\mathbb{Q}}_\ell) \cong \operatorname{Hom}(V_\ell(E), {\mathbb{Q}}_\ell)$（卷四第 12.3 节）。对一切满足 $\operatorname{char} k \nmid n$ 的正整数 $n$，**Weil 配对**（Weil pairing）$e_n\colon E[n] \times E[n] \to \mu_n$ 是双线性、交错、非退化且 Galois 等变的，且对任意自同态 $\alpha$ 满足 $e_n(\alpha P, \alpha Q) = e_n(P, Q)^{\deg\alpha}$。将此配对应用于 $n = \ell^r$ 并取逆极限，便得 $\det\rho_{E,\ell} = \chi_\ell$ 为 $\ell$-进分圆特征标（$\sigma\zeta = \zeta^{\chi_\ell(\sigma)}$，$\zeta \in \mu_{\ell^\infty}$），并且 $\deg\alpha = \det(\alpha \mid T_\ell(E))$。

> [!IMPORTANT] 定理 3.37（Frobenius 的迹）
> 设 $E/{\mathbb{Q}}$ 的导子为 $N$，$\ell$ 为素数，$p \nmid N\ell$。则 $\rho_{E,\ell}$ 在 $p$ 处非分歧，且
>
> $$
> \det\bigl(1 - \rho_{E,\ell}(\operatorname{Frob}_p)X\bigr) = 1 - a_pX + pX^2 .
> $$
>
>   特别地 $\operatorname{Tr}\rho_{E,\ell}(\operatorname{Frob}_p) = a_p$ 与 $\ell$ 无关，$L(E, s)$ 在好素数处的 Euler 因子为 $\det(1 - \rho_{E,\ell}(\operatorname{Frob}_p)p^{-s})^{-1}$。

**证明要点.** $p$ 处好约化，且约化映射在阶与 $p$ 互素的挠点上单射（第 3.1.4 小节；同样的论证对 ${\mathbb{Q}}$ 的有限扩张适用），两边点数都是 $\ell^{2n}$，故 $E[\ell^n] \to \tilde E[\ell^n]$ 是双射。约化与 Galois 作用相容，而 $p$ 处的惯性群在剩余域上作用平凡，故它在 $E[\ell^n]$ 上平凡，即非分歧；$\operatorname{Frob}_p$ 的作用对应于 $\tilde E$ 的 Frobenius 自同态 $\varphi$。于是 $\det\rho(\operatorname{Frob}_p) = \det(\varphi \mid T_\ell) = \deg\varphi = p$，$\det(1 - \varphi \mid T_\ell) = \deg(1 - \varphi) = \#\tilde E({\mathbb{F}}_p)$（定理 3.16 的证明）。对 $2 \times 2$ 矩阵，$\det(1 - A) = 1 - \operatorname{Tr} A + \det A$，故 $\operatorname{Tr}\varphi = p + 1 - \#\tilde E({\mathbb{F}}_p) = a_p$。 $\blacksquare$

反过来，Néron–Ogg–Shafarevich 判别法断言：$E$ 在 $p$ 处有好约化当且仅当 $\rho_{E,\ell}$（$\ell \ne p$）在 $p$ 处非分歧。在坏素数处（$p \ne \ell$），对偶到 $H^1_\ell(E) \coloneqq H^1_{\text{ét}}(E_{\bar{\mathbb{Q}}}, {\mathbb{Q}}_\ell) \cong V_\ell(E)^*$，取惯性不变量 $H^1_\ell(E)^{I_p}$ 与几何 Frobenius $\operatorname{Frob}_p^{-1}$（等价地，在 $V_\ell(E)$ 上取惯性余不变量 $V_\ell(E)_{I_p}$ 与算术 Frobenius $\operatorname{Frob}_p$），$\det(1 - \operatorname{Frob}_p^{-1}\, p^{-s} \mid H^1_\ell(E)^{I_p})^{-1}$ 恰好给出定义 3.33 中的坏 Euler 因子（好素数处其亦等于 $\det(1 - \operatorname{Frob}_p\, p^{-s} \mid V_\ell(E))^{-1}$），所以 $L(E, s)$ 是 Galois 表示 $H^1_\ell(E)$ 的 $L$-函数。对无复乘的 $E/{\mathbb{Q}}$，Serre 证明了 $\rho_{E,\ell}$ 对几乎所有 $\ell$ 是满射；把 $a_p = 2\sqrt p\cos\theta_p$ 中的角 $\theta_p \in [0, \pi]$ 看作随 $p$ 变化的量，Sato–Tate 定理断言其分布密度为 $\frac2\pi\sin^2\theta$。

### 3.3.3 模性定理与 Birch–Swinnerton-Dyer 猜想

> [!IMPORTANT] 定理 3.38（模性定理）
> 设 $E/{\mathbb{Q}}$ 的导子为 $N$。则存在权 $2$、水平 $N$ 的新形式 $f = \sum c(n)q^n \in S_2(\Gamma_0(N))$，使 $c(p) = a_p(E)$ 对一切素数 $p$ 成立；等价地，$L(E, s) = L(f, s)$，又等价地，存在 ${\mathbb{Q}}$ 上的非常值态射 $X_0(N) \to E$。因此 $\Lambda(E, s) = N^{s/2}(2\pi)^{-s}\Gamma(s)L(E, s)$ 延拓为整函数，且 $\Lambda(E, 2 - s) = w_E\Lambda(E, s)$，$w_E \in \{\pm 1\}$。

证明从略。半稳定情形由 Wiles 与 Taylor–Wiles 完成，一般情形由其后的工作完成。证明的关键是比较 $\rho_{E,\ell}$ 模 $\ell$ 的剩余表示的形变环与 Hecke 代数，证明二者同构（$R = \mathbb{T}$）。反方向由 Eichler–Shimura 构造给出：$\Gamma_0(N)$ 上每个有理系数的权 $2$ 新形式 $f \in S_2(\Gamma_0(N))$ 通过 $X_0(N)$ 的 Jacobi 簇的商给出 ${\mathbb{Q}}$ 上的椭圆曲线 $E_f$，满足 $L(E_f, s) = L(f, s)$；其关键是同余关系 $T_p = \varphi_p + \varphi_p^{\mathrm{tr}}$（$X_0(N)$ 模 $p$ 约化上的 Hecke 对应等于 Frobenius 与其转置之和）。对例 3.3 的 $E$，与之对应的就是例 3.32 的 $f_{11}$，第 3.4 节对 $p \le 50$ 逐一核对 $a_p = c(p)$。模性定理还给出 Fermat 大定理：若 $a^\ell + b^\ell = c^\ell$ 有非平凡解（$\ell \ge 5$ 为素数），适当规范化 $a, b$ 后，Frey 曲线 $y^2 = x(x - a^\ell)(x + b^\ell)$ 半稳定，由 Ribet 的水平下降定理，它对应的新形式水平可降到 $2$，但 $S_2(\Gamma_0(2)) = 0$。

> **注 3.39（Birch–Swinnerton-Dyer 猜想）**：
  设 $E/{\mathbb{Q}}$ 的秩为 $r$。BSD 猜想断言：(1) $\operatorname{ord}_{s=1}L(E, s) = r$；(2) $\text{Ш}(E/{\mathbb{Q}})$ 有限，且

$$
\lim_{s \to 1}\frac{L(E, s)}{(s - 1)^r} = \frac{\Omega_E\cdot\mathrm{Reg}(E)\cdot\#\text{Ш}(E/{\mathbb{Q}})\cdot\prod_p c_p}{(\#E({\mathbb{Q}})_{\mathrm{tors}})^2},
$$

  其中 $\Omega_E = \int_{E({\mathbb{R}})}|\omega|$ 为极小模型不变微分的实周期，$\mathrm{Reg}(E)$ 是 $E({\mathbb{Q}})/E({\mathbb{Q}})_{\mathrm{tors}}$ 的一组基关于典范高度配对 $\langle P, Q\rangle = \frac12\bigl(\hat h(P + Q) - \hat h(P) - \hat h(Q)\bigr)$ 的 Gram 行列式（$\hat h$ 按命题 3.14 由 $x$-坐标的高度定义，于是 $\langle P, P\rangle = \hat h(P)$；另一种常见规范化把 $\hat h$ 取为它的一半，此时配对不带因子 $\frac12$），$c_p = [E({\mathbb{Q}}_p) : E_0({\mathbb{Q}}_p)]$ 为 Tamagawa 数（$E_0$ 为约化为光滑点的子群）。已知结果：若解析秩 $\operatorname{ord}_{s=1}L(E, s) \le 1$，则 (1) 成立且 $\text{Ш}$ 有限（Gross–Zagier 与 Kolyvagin）。启发来自好素数处的形式乘积 $\prod_{p\nmid N}(1 - a_pp^{-1} + p^{-1})^{-1} = \prod_{p\nmid N} p/\#\tilde E({\mathbb{F}}_p)$。它在 $s=1$ 处并不绝对收敛，不能直接代替解析延拓后的函数值。

> [!WARNING] 局部处处有解不保证整体有点；Selmer 群只给上界
> 对亏格 $0$ 曲线 Hasse 原理成立（第 1.3 节），对亏格 $1$ 则不然：$3x^3 + 4y^3 + 5z^3 = 0$ 在 ${\mathbb{R}}$ 与每个 ${\mathbb{Q}}_p$ 中有非零解，在 ${\mathbb{Q}}$ 中却没有。它是椭圆曲线 $x^3 + y^3 + 60z^3 = 0$ 的挠子，其类是 $\text{Ш}$ 的非零元；度量 Hasse 原理失效的正是 $\text{Ш}$。同一现象使得 $m$-下降只能算出 $\mathrm{Sel}^{(m)}$，它与 $E({\mathbb{Q}})/mE({\mathbb{Q}})$ 相差 $\text{Ш}[m]$；目前没有已证明总能终止的算法判断一个 Selmer 元来自有理点还是来自 $\text{Ш}$（若 $\text{Ш}$ 有限，搜索有理点与更高次下降交替进行终将给出答案）。另一个误区是认为 $E({\mathbb{Q}})/mE({\mathbb{Q}})$ 有限就足以推出 $E({\mathbb{Q}})$ 有限生成：${\mathbb{Q}}$ 满足 ${\mathbb{Q}} = m{\mathbb{Q}}$，但不是有限生成的。下降引理 3.13 中高度的二次增长 (iii) 是不可缺少的。

### 3.3.4 Langlands 纲领鸟瞰

**自守表示。**记 ${\mathbb{A}}_{\mathbb{Q}} = {\mathbb{R}} \times \prod'_p{\mathbb{Q}}_p$ 为 Adèle 环（限制积：几乎所有分量在 ${\mathbb{Z}}_p$ 中），${\mathbb{Q}}$ 对角嵌入其中，记 $Z$ 为 $\mathrm{GL}_n$ 的中心。固定酉中心特征标 $\omega \colon Z({\mathbb{Q}})\backslash Z({\mathbb{A}}_{\mathbb{Q}}) \to S^1$，考虑所有在 $z \in Z({\mathbb{A}}_{\mathbb{Q}})$ 下按 $f(zg) = \omega(z)f(g)$ 变换、且 $|f|$ 在有限体积商空间 $Z({\mathbb{A}}_{\mathbb{Q}})\mathrm{GL}_n({\mathbb{Q}})\backslash\mathrm{GL}_n({\mathbb{A}}_{\mathbb{Q}})$ 上平方可积的函数构成的 Hilbert 空间 $L^2(\mathrm{GL}_n({\mathbb{Q}})\backslash\mathrm{GL}_n({\mathbb{A}}_{\mathbb{Q}}), \omega)$；$\mathrm{GL}_n({\mathbb{A}}_{\mathbb{Q}})$ 以右平移作用于其上，其离散谱中的不可约成分以及以适当方式定义的连续谱与非酉扭曲成分统称为**自守表示**（automorphic representation）。它分解为局部表示的限制张量积 $\pi = \bigotimes'_v\pi_v$；对几乎所有 $p$，$\pi_p$ 非分歧，由 Satake 同构，它由 $\mathrm{GL}_n({\mathbb{C}})$ 中的一个半单共轭类 $A_p(\pi)$（**Satake 参数**，Satake parameter）决定，Hecke 算子在 $\pi_p$ 的球向量上的特征值是 $A_p(\pi)$ 的对称函数。标准 $L$-函数为 $L(s, \pi) = \prod_p\det(1 - A_p(\pi)p^{-s})^{-1}$（几乎所有 $p$）。

#### 例 3.40（$\mathrm{GL}_2$ 与新形式）

  权 $k$ 的新形式 $f$ 给出 $\mathrm{GL}_2({\mathbb{A}}_{\mathbb{Q}})$ 的酉归一化尖自守表示 $\pi_f$，$p \nmid N$ 处 Satake 参数的特征值 $\alpha, \beta$ 满足 $\alpha + \beta = c(p)p^{-(k-1)/2}$，$\alpha\beta = 1$，从而其标准 $L$-函数与经典 $L$-函数相差平移 $L(s, \pi_f) = L\bigl(f, s + \tfrac{k-1}{2}\bigr)$，亦即 $L(f, s) = L\bigl(s - \tfrac{k-1}{2}, \pi_f\bigr)$。Ramanujan 猜想 $|\alpha| = |\beta| = 1$ 即 $|c(p)| \le 2p^{(k-1)/2}$，对 $k = 2$ 与 $f_E$ 就是 Hasse 界，对 $\Delta$ 就是 Deligne 的结果。

> **注 3.41（互反猜想）**：
  Langlands 互反猜想断言：在 ${\overline{\mathbb{Q}}}_\ell$ 上几乎处处非分歧、在 $\ell$ 处满足 de Rham 条件的不可约 $n$ 维 Galois 表示 $\rho\colon G_{\mathbb{Q}} \to \mathrm{GL}_n({\overline{\mathbb{Q}}}_\ell)$，与 $\mathrm{GL}_n({\mathbb{A}}_{\mathbb{Q}})$ 的代数尖自守表示 $\pi$ 一一对应。在算术归一化的 Galois 侧与酉归一化的自守侧之间相差权平移 $p^{w/2}$：对几乎所有 $p$，$\rho(\operatorname{Frob}_p)$ 与 $p^{w/2}A_p(\pi)$ 具有相同的特征多项式，从而 $L(s, \rho) = L\bigl(s - \tfrac{w}{2}, \pi\bigr)$；若改用代数归一化将 $p^{w/2}$ 吸收进 $\pi$，则直接写作 $L(s, \rho) = L(s, \pi)$。例如在 $n = 2$ 情形，权 $k \ge 2$ 的新形式 $f$ 经 Eichler–Shimura 与 Deligne 构造出 Galois 表示 $\rho_f$，对应 $w = k - 1$，满足 $L(s, \rho_f) = L(f, s) = L\bigl(s - \tfrac{k-1}{2}, \pi_f\bigr)$；模性定理恰为 $k = 2$、$\rho = V_\ell(E)$ 的情形，此时 $L(E, s) = L\bigl(s - \tfrac12, \pi_{f_E}\bigr)$。

**$\mathrm{GL}_1$ 情形即类域论。**$\mathrm{GL}_1({\mathbb{A}}_{\mathbb{Q}})$ 的自守表示是 Hecke 特征标 $\chi\colon {\mathbb{Q}}^\times\backslash{\mathbb{A}}_{\mathbb{Q}}^\times \to {\mathbb{C}}^\times$。有限阶 Hecke 特征标对应于 Dirichlet 特征标，而 ${\mathbb{Q}}^\times\backslash{\mathbb{A}}_{\mathbb{Q}}^\times/{\mathbb{R}}_{>0} \cong \widehat{\mathbb{Z}}^\times \cong \operatorname{Gal}({\mathbb{Q}}^{\mathrm{ab}}/{\mathbb{Q}})$（Kronecker–Weber 定理），在算术规范化下，$p$ 分量为 $p$、其余分量为 $1$ 的 idèle 在每个于 $p$ 不分歧的有限 Abel 商中对应于 $\operatorname{Frob}_p$。于是一维 Galois 表示与 $\mathrm{GL}_1$ 的自守表示之间的对应，就是 Artin 互反律（第 1.3 节）：在不分歧处有 $\chi(p) = \chi(\operatorname{Frob}_p)$。对一般数域 $K$，整体类域论给出 $\operatorname{Gal}(K^{\mathrm{ab}}/K) \cong \pi_0(K^\times\backslash{\mathbb{A}}_K^\times)$。互反猜想把这个 Abel 理论推广到非 Abel 的 $G_{\mathbb{Q}}$。

**函子性。**对一般约化群 $G$，Langlands 对偶群 ${}^LG$ 的连通部分由交换 $G$ 的根数据中的特征标与余特征标、根与余根得到（根与余根见卷四第 13.3 节）：例如 $\mathrm{GL}_n$ 的对偶群为 $\mathrm{GL}_n({\mathbb{C}})$，$\mathrm{SL}_n$ 的为 $\mathrm{PGL}_n({\mathbb{C}})$，$\mathrm{SO}_{2n+1}$ 的为 $\mathrm{Sp}_{2n}({\mathbb{C}})$。**函子性原理**（functoriality）断言：每个 L-同态 ${}^LH \to {}^LG$ 应诱导从 $H$ 的自守表示到 $G$ 的自守表示的转移，且在几乎所有 $p$ 处 Satake 参数沿该同态对应。典型例子是对称幂 $\operatorname{Sym}^m\colon \mathrm{GL}_2({\mathbb{C}}) \to \mathrm{GL}_{m+1}({\mathbb{C}})$：$m = 2, 3, 4$ 的转移较早建立，一切 $m$ 的潜在自守性导出了 Sato–Tate 定理，近年对全纯新形式又证明了一切 $m$ 的转移。基变换、自守诱导与 Jacquet–Langlands 对应也是函子性的实例。

**函数域与几何 Langlands。**把 ${\mathbb{Q}}$ 换成有限域上曲线 $X$ 的函数域 ${\mathbb{F}}_q(X)$，$\mathrm{GL}_n$ 的 Langlands 对应已被证明（$n = 2$ 由 Drinfeld，一般 $n$ 由 L. Lafforgue），它是双射，并使 Satake 参数与 Frobenius 特征值相匹配。几何化之后，$X$ 取为复曲线：Galois 表示换成 ${}^LG$-平坦丛（即 $\pi_1(X) \to {}^LG$），自守函数换成 $G$-主丛模叠 $\mathrm{Bun}_G$ 上的层，Hecke 算子换成 Hecke 函子 $H_V$（$V \in {\mathbf{Rep}}({}^LG)$，由几何 Satake 等价给出）。几何 Langlands 对应把平坦丛 $\mathcal{E}$ 对应到 Hecke 特征层 $\mathcal{F}_{\mathcal{E}}$，满足 $H_V(\mathcal{F}_{\mathcal{E}}) \cong V_{\mathcal{E}} \boxtimes \mathcal{F}_{\mathcal{E}}$。$\mathrm{GL}_1$ 情形中 $\mathrm{Bun}_{\mathrm{GL}_1}(X)$ 是线丛的 Picard 叠：它因每条线丛均带有标量自同构群 ${\mathbb{G}_m}$ 而是 Artin 叠，刚性化消去 $B{\mathbb{G}_m}$ 后方得到按次数分枝的 Picard 概形 $\mathbf{Pic}_X = \bigsqcup_{d \in {\mathbb{Z}}} \mathbf{Pic}^d_X$，其零次分支才是通常的 Picard 簇 $\mathbf{Pic}^0_X$。在这一情形下，$X$ 上的秩 $1$ 局部系统经 Abel–Jacobi 映射对应于 $\mathrm{Bun}_{\mathrm{GL}_1}(X)$ 上的特征层，这就是几何类域论。其范畴形式（导出范畴之间的等价）在 de Rham 设定下的非分歧情形已于 2024 年宣布完整证明。

### 3.3.5 Iwasawa 理论、$p$-进 Hodge 理论与 Shimura 簇鸟瞰

在 Langlands 纲领之外，现代算术代数几何的另外三条主干——Iwasawa 理论、$p$-进 Hodge 理论（含类完美空间）与 Shimura 簇——把椭圆曲线、模形式与 $p$-进分析紧密编织在一起。

**Iwasawa 理论。**固定素数 $p$。数域 $K$ 的 **${\mathbb{Z}}_p$-扩张**（${\mathbb{Z}}_p$-extension）是 Galois 群 $\Gamma = \operatorname{Gal}(K_\infty/K) \cong {\mathbb{Z}}_p$ 的无限扩张 $K_\infty = \bigcup_{n \ge 0} K_n$（其中 $\operatorname{Gal}(K_n/K) \cong {\mathbb{Z}}/p^n{\mathbb{Z}}$），标准例子是取自 ${\mathbb{Q}}(\zeta_{p^\infty})$ 的分圆 ${\mathbb{Z}}_p$-扩张（卷四第 8.3 节）。将射有限群环组织为 **Iwasawa 代数**（Iwasawa algebra）$\Lambda \coloneqq {\mathbb{Z}}_p[\![\Gamma]\!] \coloneqq \varprojlim_n {\mathbb{Z}}_p[\Gamma/\Gamma^{p^n}]$；选定拓扑生成元 $\gamma \in \Gamma$ 并令 $T \coloneqq \gamma - 1$，给出拓扑环同构 $\Lambda \cong {\mathbb{Z}}_p[\![T]\!]$（二维完备正则局部环，见卷四第 9.3 节 Cohen 结构定理）。

记 $p^{e_n}$ 为 $K_n$ 类数的 $p$-部分。Iwasawa 将理想类群的 $p$-Sylow 子群取逆极限 $X_\infty \coloneqq \varprojlim_n \operatorname{Cl}(K_n)[p^\infty]$，证明它是有限生成挠 $\Lambda$-模。二维正则局部环 $\Lambda$ 上的结构定理断言 $X_\infty$ 在相差有限核与余核（拟同构）意义下同构于 $\bigoplus_i \Lambda/(p^{\mu_i}) \oplus \bigoplus_j \Lambda/(f_j(T))$（$f_j$ 为特异多项式），由此定义其**特征理想**（characteristic ideal）$\operatorname{char}_\Lambda(X_\infty) \coloneqq \bigl(p^\mu \prod_j f_j(T)\bigr)$，其中 $\mu = \sum \mu_i$、$\lambda = \sum \deg f_j$，并推出 **Iwasawa 类数渐近公式**：对充分大的 $n$ 有

$$
e_n = \mu p^n + \lambda n + \nu \qquad (\nu \in {\mathbb{Z}}).
$$

**Iwasawa 主猜想**（对 ${\mathbb{Q}}$ 由 Mazur–Wiles 证明，对全实域由 Wiles 证明，椭圆曲线情形由 Skinner–Urban 取得突破）断言：算术侧模块 $X_\infty$（或其椭圆曲线对应物：Selmer 群的 Pontryagin 对偶）的特征理想，恰由解析侧的 **$p$-进 $L$-函数**（插值复 $L$-函数在负整数或中心点处的特殊值，如 Kubota–Leopoldt $p$-进 $L$-函数）作为 $\Lambda$ 中主理想生成。这可视为解析类数公式与 BSD 猜想在 $p$-进无限塔中的代数等价物。

**$p$-进 Hodge 理论与类完美空间。**对局部域 $K/{\mathbb{Q}}_p$ 上的光滑射影簇 $X$，其 $p$-进平展上同调 $H^i_{\text{ét}}(X_{\bar K}, {\mathbb{Q}}_p)$ 承载 $G_K = \operatorname{Gal}(\bar K/K)$ 的连续作用，与代数 de Rham 上同调 $H^i_{\mathrm{dR}}(X/K)$ 的比较构成复 Hodge 理论（卷五第 18 章）的 $p$-进类比。Fontaine 构造了一列带有额外结构（滤过、Frobenius 与单值化算子）的**周期环**（period rings）$B_{\mathrm{cris}} \subset B_{\mathrm{st}} \subset B_{\mathrm{dR}}$，对 $G_K$ 的 $p$-进表示划出层级：晶体（好约化时成立）$\subset$ 半稳定 $\subset$ de Rham（这正是注 3.41 中几何 Galois 表示在 $p$ 处应满足的条件），并由比较同构 $H^i_{\text{ét}}(X_{\bar K}, {\mathbb{Q}}_p) \otimes_{{\mathbb{Q}}_p} B_{\mathrm{dR}} \cong H^i_{\mathrm{dR}}(X/K) \otimes_K B_{\mathrm{dR}}$ 联系两套上同调。进一步，Scholze 引入的**类完美空间**（perfectoid space）在诸如 ${\mathbb{C}}_p$ 的混合特征类完美域 $K$ 与等特征 $p$ 完备域 $K^\flat$ 之间建立了保持平展景等价 $X_{\text{ét}} \simeq X^\flat_{\text{ét}}$ 的**倾斜等价**（tilting equivalence）：其倾斜先由整数环经逆极限 ${\mathcal{O}}_K^\flat = \varprojlim_{x \mapsto x^p} {\mathcal{O}}_K/p{\mathcal{O}}_K$ 构造，再倒置伪一致化子 $\varpi^\flat \in {\mathcal{O}}_K^\flat$ 得到 $K^\flat = {\mathcal{O}}_K^\flat[1/\varpi^\flat]$；对一般类完美 $K$-代数 $A$ 则先对其幂有界子环 $A^\circ$ 取 $A^{\circ\flat} = \varprojlim_{x \mapsto x^p} A^\circ/pA^\circ$，再局部化得 $A^\flat = A^{\circ\flat}[1/\varpi^\flat]$。这一工具统一了 $p$-进局部 Langlands、高维权重–单值化问题与棱柱上同调的现代研究。

**Shimura 簇。**上半平面商 $Y_0(N) = \Gamma_0(N)\backslash\mathfrak{H}$ 是 $\mathrm{GL}_2$ 对应的最低维特例。对 ${\mathbb{Q}}$ 上连通约化群 $G$ 与 Hermitian 对称空间 $X$ 组成的 **Shimura 数据** $(G, X)$（满足 Deligne 公理），以及开紧子群 $K \subset G({\mathbb{A}}_{{\mathbb{Q}}, f})$（${\mathbb{A}}_{{\mathbb{Q}}, f} = \prod'_p {\mathbb{Q}}_p$ 为有限 Adèle 环），复流形双陪集空间

$$
\mathrm{Sh}_K(G, X)({\mathbb{C}}) = G({\mathbb{Q}})\backslash\bigl(X \times G({\mathbb{A}}_{{\mathbb{Q}}, f})/K\bigr)
$$

具有定义在反射域 $E(G, X)$ 上的典范准射影代数簇模型，称为 **Shimura 簇**（Shimura variety；例如 $G = \mathrm{GSp}_{2g}$ 给出参数化主极化 $g$ 维阿贝尔簇的 Siegel 模簇）。Shimura 簇的 $\ell$-进交上同调同时承载 Hecke 算子（自守侧）与 $\operatorname{Gal}({\overline{\mathbb{Q}}}/E)$（Galois 侧）的交换作用，是将高维自守表示与 Galois 表示几何地粘合起来的 Langlands 纲领核心几何实现。

## 3.4 符号计算：导子 11 的模性数值检验

### 3.4.1 $a_p$ 与 $\eta$-乘积的系数

### Python / SymPy：$y^2 + y = x^3 - x^2$ 的点数、Hasse 界与模性

脚本做四件事：(1) 由 Weierstrass 系数计算 $c_4$、$\Delta$、$j$，复核例 3.3；(2) 用整数数组展开 $q\prod_{n \ge 1}(1 - q^n)^2(1 - q^{11n})^2$ 至 $q^{121}$；(3) 对 $p \le 50$ 用平方表数出约化曲线的全部射影点（$p = 11$ 时包括结点），得到 $a_p = p + 1 - \#\tilde E({\mathbb{F}}_p)$，与乘积的系数逐一比较，检验 Hasse 界，并用弦切法求 $(0, 0)$ 在 $\tilde E({\mathbb{F}}_p)$ 中的阶；(4) 检验系数的互素乘法性、好素数与坏素数 $p = 11$ 处的 Hecke 递推，并求 $\tilde E({\mathbb{F}}_{47})$ 中出现的全部点阶。输出中 `N` 表示 $\#\tilde E({\mathbb{F}}_p)$，`coeff` 为乘积展开的第 $p$ 个系数。

```python
from sympy import Rational, primerange, factorint
from math import gcd

a1, a2, a3, a4, a6 = 0, -1, 1, 0, 0     # 曲线 $E: y^2 + y = x^3 - x^2$
b2, b4, b6 = a1**2 + 4*a2, 2*a4 + a1*a3, a3**2 + 4*a6
b8 = a1**2*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3**2 - a4**2
c4 = b2**2 - 24*b4
Delta = -b2**2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6
print("c4 =", c4, " Delta =", Delta, " j =", Rational(c4**3, Delta))

N, M = 50, 121                          # 展开至 $q^{121}$
f = [0] * (M + 1); f[1] = 1
for n in range(1, M + 1):
    for m in (n, 11 * n):
        for _ in range(2):
            if m <= M:
                for i in range(M, m - 1, -1):
                    f[i] -= f[i - m]

def count(p):                           # 模 p 约化曲线的射影点数
    sq = {}
    for y in range(p):
        sq[(y * y + y) % p] = sq.get((y * y + y) % p, 0) + 1
    return 1 + sum(sq.get((x**3 - x**2) % p, 0) for x in range(p))

def add(P, Q, p):                       # 弦切法群律，None 表示零元 O
    if P is None: return Q
    if Q is None: return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and (y1 + y2 + a1*x2 + a3) % p == 0: return None
    if x1 != x2: lam = (y2 - y1) * pow(x2 - x1, -1, p)
    else: lam = (3*x1*x1 + 2*a2*x1 + a4 - a1*y1) * pow(2*y1 + a1*x1 + a3, -1, p)
    x3 = (lam*lam + a1*lam - a2 - x1 - x2) % p
    return (x3, (-(lam + a1)*x3 - (y1 - lam*x1) - a3) % p)

def order(P, p):
    k, Q = 1, P
    while Q is not None: Q, k = add(Q, P, p), k + 1
    return k

ok = True
for p in primerange(2, N + 1):
    Np = count(p); ap = p + 1 - Np
    ok &= (ap == f[p]) and ap * ap <= 4 * p
    print(f"p={p:2d} N={Np:2d} a_p={ap:3d} coeff={f[p]:3d} "
          f"|a_p|/2sqrt(p)={abs(ap) / (2 * p**0.5):.3f} ord(0,0)={order((0, 0), p)}")
print("a_p = coefficient and Hasse bound for all p <= 50:", ok)
hecke = all(f[m*n] == f[m]*f[n] for m in range(1, M + 1)
            for n in range(1, M // m + 1) if gcd(m, n) == 1)
hecke &= all(f[p*p] == f[p]**2 - p for p in (2, 3, 5, 7))
u11 = (f[121] == f[11]**2)
print("gcd=1 mult & c(p^2)=c(p)^2-p (p!=11):", hecke)
print(f"bad p=11: c(11)={f[11]}, c(121)={f[121]}, "
      f"c(121)=c(11)^2: {u11}")

p = 47
pts = [(x, y) for x in range(p) for y in range(p) if (y*y + y - x**3 + x*x) % p == 0]
ords = sorted({order(P, p) for P in pts} | {1})
print(f"p={p}: N={len(pts) + 1} = {factorint(len(pts) + 1)}, point orders {ords}")
```

  **运行结果**（SymPy 1.14，用时不足一秒）：

```python
c4 = 16  Delta = -11  j = -4096/11
p= 2 N= 5 a_p= -2 coeff= -2 |a_p|/2sqrt(p)=0.707 ord(0,0)=5
p= 3 N= 5 a_p= -1 coeff= -1 |a_p|/2sqrt(p)=0.289 ord(0,0)=5
p= 5 N= 5 a_p=  1 coeff=  1 |a_p|/2sqrt(p)=0.224 ord(0,0)=5
p= 7 N=10 a_p= -2 coeff= -2 |a_p|/2sqrt(p)=0.378 ord(0,0)=5
p=11 N=11 a_p=  1 coeff=  1 |a_p|/2sqrt(p)=0.151 ord(0,0)=5
p=13 N=10 a_p=  4 coeff=  4 |a_p|/2sqrt(p)=0.555 ord(0,0)=5
p=17 N=20 a_p= -2 coeff= -2 |a_p|/2sqrt(p)=0.243 ord(0,0)=5
p=19 N=20 a_p=  0 coeff=  0 |a_p|/2sqrt(p)=0.000 ord(0,0)=5
p=23 N=25 a_p= -1 coeff= -1 |a_p|/2sqrt(p)=0.104 ord(0,0)=5
p=29 N=30 a_p=  0 coeff=  0 |a_p|/2sqrt(p)=0.000 ord(0,0)=5
p=31 N=25 a_p=  7 coeff=  7 |a_p|/2sqrt(p)=0.629 ord(0,0)=5
p=37 N=35 a_p=  3 coeff=  3 |a_p|/2sqrt(p)=0.247 ord(0,0)=5
p=41 N=50 a_p= -8 coeff= -8 |a_p|/2sqrt(p)=0.625 ord(0,0)=5
p=43 N=50 a_p= -6 coeff= -6 |a_p|/2sqrt(p)=0.457 ord(0,0)=5
p=47 N=40 a_p=  8 coeff=  8 |a_p|/2sqrt(p)=0.583 ord(0,0)=5
a_p = coefficient and Hasse bound for all p <= 50: True
gcd=1 mult & c(p^2)=c(p)^2-p (p!=11): True
bad p=11: c(11)=1, c(121)=1, c(121)=c(11)^2: True
p=47: N=40 = {2: 3, 5: 1}, point orders [1, 2, 4, 5, 10, 20]
```

  **结果解读**：(1) $c_4 = 16$、$\Delta = -11$、$j = -4096/11$ 与例 3.3 一致。(2) 对全部 $15$ 个素数 $p \le 47$，由点数得到的 $a_p$ 与 $q\prod(1 - q^n)^2(1 - q^{11n})^2$ 的第 $p$ 个系数相同，包括坏素数 $p = 11$：约化曲线有 $11$ 个射影点（$10$ 个光滑点构成 ${\mathbb{F}}_{11}^\times$，另加结点），$a_{11} = 1$ 对应分裂乘性约化。这是定理 3.38 对 $E$ 与 $f_{11}$ 的数值体现。(3) 比值 $|a_p|/(2\sqrt p)$ 的最大值为 $p = 2$ 时的 $0.707$，均不超过 $1$，即 Hasse 界；$a_{19} = a_{29} = 0$。(4) $(0, 0)$ 在每个 $\tilde E({\mathbb{F}}_p)$ 中的阶都是 $5$，好素数处各 $\#\tilde E({\mathbb{F}}_p)$ 都被 $5$ 整除（$p = 11$ 时 $5$ 整除光滑点的个数 $10$），与例 3.17 的同余 $a_p \equiv 1 + p \pmod 5$ 相符。(5) 系数满足 $mn \le 121$ 时的互素乘法性 $c(mn) = c(m)c(n)$，在好素数 $p \in \{2, 3, 5, 7\}$ 处满足 $c(p^2) = c(p)^2 - p$，而在坏素数 $p = 11$ 处满足 $U_{11}$ 递推 $c(121) = c(11)^2 = 1$，而非水平 $1$ 公式给出的 $c(11)^2 - 11 = -10$，这与定理 3.31 关于水平 $11$ 新形式的描述完全相符。(6) $\#\tilde E({\mathbb{F}}_{47}) = 40 = 2^3 \cdot 5$，点阶的最大值为 $20$，故该群不是循环群；阶 $40$、指数 $20$ 的阿贝尔群只能是 ${\mathbb{Z}}/2 \times {\mathbb{Z}}/20$。这与 $E({\mathbb{F}}_q) \cong {\mathbb{Z}}/n_1 \times {\mathbb{Z}}/n_2$（$n_1 \mid n_2$，$n_1 \mid q - 1$）的一般结构相符，$n_1 = 2 \mid 46$。

### 3.4.2 本章不变量账本

> [!NOTE] 分类不变量账本与跨章贯通：$j$、秩、$a_p$ 与 Satake 参数
> - **完全不变量**：代数闭域上的椭圆曲线由 $j$-不变量完全分类（定理 3.2）；$k$ 上 $j$ 相同的曲线由扭曲类 $H^1(G_k, \operatorname{Aut}_{\bar k}E)$ 区分，$j \ne 0, 1728$ 时即 $k^\times/k^{\times 2}$。复椭圆曲线即格的位似类，由 $\mathrm{SL}_2({\mathbb{Z}})\backslash\mathfrak{H} \xrightarrow{j} {\mathbb{C}}$ 参数化。$E({\mathbb{Q}}) \cong {\mathbb{Z}}^r \oplus T$，$T$ 在 Mazur 的 $15$ 个群之中。${\mathbb{Q}}$ 上椭圆曲线的同源类由 $L(E, s)$ 决定（Faltings），由模性定理又与有理系数的权 $2$ 新形式一一对应，后者由几乎所有 Hecke 特征值决定（重数一）。$\bigoplus M_k(\mathrm{SL}_2({\mathbb{Z}})) = {\mathbb{C}}[E_4, E_6]$。
> - **障碍与度量**：Hasse 原理对亏格 $1$ 的失效与 Selmer 上界的误差由 $\text{Ш}$ 度量；$j$ 相同而不同构由 $H^1$ 中的扭曲类度量；$E_2$ 的非模性由非全纯修正项 $3/(\pi\operatorname{Im}z)$ 度量；BSD 猜想把秩、$\text{Ш}$、周期、调节子、Tamagawa 数与 $L(E, s)$ 在 $s = 1$ 处的 Taylor 展开联系起来。
> - **跨章接口**：$E(k) \cong \operatorname{Pic}^0(E)$ 与 Weierstrass 方程来自卷四第 12.2 节的 Riemann–Roch 定理；Hasse 界是卷四第 12.3 节曲线 Riemann 假设的 $g = 1$ 情形，$1 - a_pT + pT^2$ 是 Frobenius 在 $H^1_{\text{ét}}$ 上的特征多项式；下降用到卷四第 6.1 节的 $H^1$、卷四第 8.2 节的 Kummer 理论与第 1.2 节的类数有限与单位定理；复乘主定理将第 1.3 节虚二次域的类域论显式化，Faltings 定理刻画 $g \ge 2$ 曲线有理点的有限性；Iwasawa 代数 ${\mathbb{Z}}_p[\![T]\!]$ 衔接卷四第 9.3 节完备正则局部环与卷四第 8.3 节 ${\mathbb{Z}}_p$-扩张；$\mathrm{GL}_1$ 的 Langlands 对应即第 1.3 节的 Artin 互反律，Shimura 簇与 $p$-进 Hodge 理论/类完美空间支撑高维互反猜想；对偶群交换卷四第 13.3 节的根与余根。$\wp$ 函数与 $\zeta(s)$ 见卷三第 8 章；有限域上椭圆曲线的离散对数问题是卷九第 18 章椭圆曲线密码的基础，Hasse 界保证 $\#E({\mathbb{F}}_q)$ 接近 $q$；Hecke 算子的自伴性与谱分解对应卷三第 12 章的 Hilbert 空间谱理论。

## 本章习题

1. **3.1** **[基础]**
    设 $E\colon y^2 = x^3 + 4x$。(a) 求 $\Delta$ 与 $j(E)$，并指出 $E$ 的坏约化素数。(b) 用 Nagell–Lutz 定理列出 $E({\mathbb{Q}})$ 中全部挠点，并求每个挠点的阶，确定 $E({\mathbb{Q}})_{\mathrm{tors}}$。(c) 计算 $\#\tilde E({\mathbb{F}}_3)$ 与 $\#\tilde E({\mathbb{F}}_5)$，利用好约化素数 $p \ge 3$ 处约化映射在挠子群上的单射性复核 (b) 的结论。
2. **3.2** **[基础]**
    （维数公式的算术推论）(a) 利用 $\dim M_8(\mathrm{SL}_2({\mathbb{Z}})) = 1$ 证明 $E_4^2 = E_8$，并由此推出对一切 $n \ge 1$，

$$
\sigma_7(n) = \sigma_3(n) + 120\sum_{m=1}^{n-1}\sigma_3(m)\sigma_3(n - m).
$$

    (b) 已知 $E_{12} = 1 + \frac{65520}{691}\sum_{n \ge 1}\sigma_{11}(n)q^n$。利用 $E_{12} - E_6^2 \in S_{12} = {\mathbb{C}}\Delta$ 证明 Ramanujan 同余式 $\tau(n) \equiv \sigma_{11}(n) \pmod{691}$。
3. **3.3** **[进阶]**
    设 $p$ 为素数。(a) 证明 $\Gamma_0(p)$ 在 $\mathrm{SL}_2({\mathbb{Z}})$ 中的陪集 $\Gamma_0(p)\gamma$ 由 $\gamma$ 第二行 $(c, d)$ 在 ${\mathbb{P}}^1({\mathbb{F}}_p)$ 中的类决定，并由此证明 $[\mathrm{SL}_2({\mathbb{Z}}) : \Gamma_0(p)] = p + 1$，$I$ 与 $ST^j$（$0 \le j < p$）是一组右陪集代表元。(b) 证明 $\Gamma_0(p)$ 恰有两个尖点 $\infty$ 与 $0$，且它们的宽度（使 $\pm\bigl(\begin{smallmatrix} 1 & h\\ 0 & 1\end{smallmatrix}\bigr)$ 属于 $\alpha^{-1}\Gamma_0(p)\alpha$ 的最小 $h \ge 1$，其中 $\alpha \in \mathrm{SL}_2({\mathbb{Z}})$ 把 $\infty$ 映到该尖点）分别为 $1$ 与 $p$；验证宽度之和等于指数 $p + 1$。
4. **3.4** **[进阶]**
    （$j$ 是双射与复一致化）(a) 对 $\lambda \in {\mathbb{C}}$，对权 $12$ 的模形式 $E_4^3 - \lambda\Delta$ 应用价公式，证明它在 $\mathrm{SL}_2({\mathbb{Z}})\backslash\mathfrak{H}$ 中恰有一个零点（计入 $\frac12$、$\frac13$ 的权重），从而 $j\colon \mathrm{SL}_2({\mathbb{Z}})\backslash\mathfrak{H} \to {\mathbb{C}}$ 是双射。(b) 求 $j(i)$ 与 $j(\rho)$。(c) 结合 $j({\mathbb{Z}} z + {\mathbb{Z}}) = j(z)$ 与定理 3.2(3)，证明每条复椭圆曲线同构于某个 ${\mathbb{C}}/\Lambda$。
5. **3.5** **[挑战]**
    （$2$-下降：$y^2 = x^3 - x$ 的秩为零）设 $E\colon y^2 = (x - e_1)(x - e_2)(x - e_3)$，$e_i \in {\mathbb{Z}}$ 互异。定义 $\phi_1\colon E({\mathbb{Q}}) \to {\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$：$\phi_1(O) = 1$，$\phi_1(e_1, 0) = (e_1 - e_2)(e_1 - e_3)$，其余点 $\phi_1(x, y) = x - e_1$；类似定义 $\phi_2$。(a) 设 $P_1 + P_2 + P_3 = O$，三点都不是 $O$ 或 $(e_1, 0)$（含 $O$ 的情形是平凡的）。利用三点共线于 $y = \lambda x + \nu$ 时的恒等式 $\prod_i(x - e_i) - (\lambda x + \nu)^2 = \prod_i(x - x(P_i))$ 证明 $\prod_i\phi_1(P_i) = 1$，并说明在此情形下 $\phi_1(P_1 + P_2) = \phi_1(P_1)\phi_1(P_2)$。(b) 写 $x(P) = u/w^2$（既约）。证明若素数 $\ell$ 在 $u - e_1w^2$ 中的幂次为奇数，则 $\ell \mid (e_1 - e_2)(e_1 - e_3)$；由此 $\phi_1$ 的像含于由 $-1$ 与 $(e_1 - e_2)(e_1 - e_3)$ 的素因子生成的有限子群。(c) 已知 $\phi = (\phi_1, \phi_2)$ 是同态且 $\operatorname{ker}\phi = 2E({\mathbb{Q}})$。对 $y^2 = x^3 - x$（$e_1 = 0$，$e_2 = 1$，$e_3 = -1$），由 (b) 证明 $\phi_1$ 的像含于 $\{\pm 1\}$、$\phi_2$ 的像含于 $\{\pm 1, \pm 2\}$；再利用 $E({\mathbb{R}})$ 中 $x \in [-1, 0] \cup [1, \infty)$ 比较两个分量的符号，证明 $\phi$ 的像恰为 $\phi(E[2])$。由 $\#E({\mathbb{Q}})/2E({\mathbb{Q}}) = 2^{r+2}$ 推出秩 $r = 0$，并用 Nagell–Lutz 定理证明 $E({\mathbb{Q}}) = \{O, (0, 0), (\pm1, 0)\}$。
6. **3.6** **[编程]**
    改写第 3.4 节的脚本，研究导子 $32$ 的曲线 $E\colon y^2 = x^3 - x$。(a) 对奇素数 $p \le 100$ 计算 $a_p = p + 1 - \#\tilde E({\mathbb{F}}_p)$，并与 $q\prod_{n \ge 1}(1 - q^{4n})^2(1 - q^{8n})^2$ 的第 $p$ 个系数比较。(b) 验证 $p \equiv 3 \pmod 4$ 时 $a_p = 0$，并对 $p \equiv 1 \pmod 4$ 验证 $|a_p| = 2|a|$，其中 $p = a^2 + b^2$、$a$ 为奇数；从理论上解释前者（提示：$x \mapsto -x$ 与 $\bigl(\frac{-1}p\bigr) = -1$）。(c) 对 $p = 13, 17, 29$ 求 $\tilde E({\mathbb{F}}_p)$ 中全部点的阶，判断群是否循环，并与 $E[2] \subseteq \tilde E({\mathbb{F}}_p)$ 对照。
