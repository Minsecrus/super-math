# 第 15 章 二维共形场论（CFT）、Virasoro 表示与顶点算子代数（VOA）

> [!TIP] 无限维局部共形对称性与顶点算子代数
> 在空间维数 $d \ge 3$ 中，欧氏空间 ${\mathbb{R}}^d$ 的共形群是有限维李群 $\mathrm{SO}^+(d+1, 1)$；但在二维平面上，保角变换等价于全纯与反全纯映射，其局部无穷小生成元构成无限维 Witt 代数。量子化后，能动量张量的短距奇性迫使 Witt 代数产生唯一的非平凡中心扩张——Virasoro 代数，中心荷 $c$ 通过 Schwarzian 导数反常直接编码体系的自由度与有限尺度 Casimir 能量。
>
>   围绕这一核心机制，本章建立五条贯通线索：(1) 从二维局部共形几何、算符乘积展开（OPE）与 Ward 恒等式严格推导 Virasoro 代数与中心扩张唯一性；(2) 通过 Verma 模、Kac 行列式与奇异向量导出 Friedan–Qiu–Shenker 幺正最小模型分类及 Belavin–Polyakov–Zamolodchikov（BPZ）微分方程，解析求解二维临界 Ising 四点函数；(3) 借助环面配分函数的 $\mathrm{SL}_2({\mathbb{Z}})$ 模不变性阐明 Verlinde 融合公式、ADE 分类与边界 Cardy 条件；(4) 通过仿射 Kac–Moody 代数与 Sugawara 构造引入 Wess–Zumino–Witten（WZW）模型及平坦 Knizhnik–Zamolodchikov（KZ）联络；(5) 以形式分布微积分、Dong 引理、Borcherds 恒等式与 Zhu 代数严格公理化顶点算子代数（VOA），经模张量范畴衔卷一·第 12 章与卷四·第 14–15 章。

## 15.1 共形群、能动量张量与 Virasoro 代数

在二维欧氏平面 ${\mathbb{R}}^2$ 上引入复坐标 $z \coloneqq x^1 + i x^2$、$\bar z \coloneqq x^1 - i x^2$ 及导数 $\partial \coloneqq \frac{1}{2}(\partial_1 - i\partial_2)$、$\bar\partial \coloneqq \frac{1}{2}(\partial_1 + i\partial_2)$，度规化为 $\mathrm{d} s^2 = \mathrm{d} z\,\mathrm{d}\bar z$。光滑变换 $(z, \bar z) \mapsto (w(z, \bar z), \bar w(z, \bar z))$ 保角当且仅当拉回度规正比于 $\mathrm{d} z\,\mathrm{d}\bar z$，即满足 Cauchy–Riemann 条件 $\bar\partial w = 0$（全纯）或 $\partial w = 0$（反全纯）。因此局部无穷小共形变换 $z \mapsto z + \varepsilon(z)$、$\bar z \mapsto \bar z + \bar\varepsilon(\bar z)$ 分裂为相互独立的全纯（手征）与反全纯（反手征）两支。

将复平面紧化为 Riemann 球面 $\widehat{{\mathbb{C}}} = {\mathbb{C}} \cup \{\infty\}$。要求全纯映射 $w(z)$ 在 $\widehat{{\mathbb{C}}}$ 上全局双射，只能取分式线性变换

$$
w(z) = \frac{az + b}{cz + d}, \qquad
  \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{SL}_2({\mathbb{C}}),
$$

其构成全局**Möbius 共形群**（Möbius conformal group）$\mathrm{PSL}_2({\mathbb{C}}) \cong \mathrm{SO}^+(3,1)$。相对地，在穿孔平面 ${\mathbb{C}}^\times$ 上容许 Laurent 展开 $\varepsilon(z) = -\sum_{n \in {\mathbb{Z}}} \varepsilon_n z^{n+1}$，其无穷小生成元 $\ell_n \coloneqq -z^{n+1}\partial_z$（$n \in {\mathbb{Z}}$）张成无限维**Witt 代数**（Witt algebra）$\mathrm{Witt} \coloneqq \operatorname{Der}({\mathbb{C}}[z, z^{-1}])$，满足

$$
[\ell_m, \ell_n] = (m - n)\ell_{m+n}, \qquad m, n \in {\mathbb{Z}}. \tag{15.1}
$$

其中子代数 $\operatorname{span}\{\ell_{-1}, \ell_0, \ell_1\} \cong {\mathfrak{sl}}_2({\mathbb{C}})$ 生成全局平移、伸缩旋转与特殊共形变换（对应在 $z = 0, \infty$ 皆正则的向量场）。

### 15.1.1 Witt 代数的中心扩张唯一性与 Virasoro 代数

量子理论中对称群作用在射影希尔伯特空间上，故经典李代数对称性在量子化后自然提升为其中心扩张（衔卷四·第 6 章李代数上同调）。

> [!IMPORTANT] 定理 15.1（Witt 代数二阶上同调与 Virasoro 代数）
> Witt 代数的二阶平凡系数李代数上同调满足 $H^2(\mathrm{Witt}, {\mathbb{C}}) \cong {\mathbb{C}}$，由反对称 $2$-上循环
>
> $$
> \omega_0(\ell_m, \ell_n) \coloneqq \frac{m^3 - m}{12}\,\delta_{m+n, 0}
> $$
>
>   唯一生成（至多差标量倍与 $2$-上边缘）。相应的万有中心扩张称为**Virasoro 代数**（Virasoro algebra）$\mathrm{Vir} = \bigoplus_{n \in {\mathbb{Z}}} {\mathbb{C}} L_n \oplus {\mathbb{C}} C$，对易关系为
>
> $$
> [L_m, L_n] = (m - n)L_{m+n} + \frac{C}{12}(m^3 - m)\delta_{m+n, 0},
>     \qquad [L_m, C] = 0. \tag{15.2}
> $$
>
>   在不可约表示上中心元 $C$ 取标量值 $c \in {\mathbb{C}}$，称为**中心荷**（central charge）。

**证明.** 设 $\omega : \mathrm{Witt} \times \mathrm{Witt} \to {\mathbb{C}}$ 为任意反对称 $2$-上循环，满足 Jacobi 闭链条件

$$
\omega(\ell_m, [\ell_n, \ell_k]) + \omega(\ell_n, [\ell_k, \ell_m]) + \omega(\ell_k, [\ell_m, \ell_n]) = 0. \tag{15.3}
$$

  定义线性泛函 $f : \mathrm{Witt} \to {\mathbb{C}}$ 为 $f(\ell_n) \coloneqq -\frac{1}{n}\omega(\ell_0, \ell_n)$（$n \neq 0$）与 $f(\ell_0) \coloneqq \frac{1}{2}\omega(\ell_1, \ell_{-1})$，并构造同调等价的 $2$-上循环 $\tilde\omega(x, y) \coloneqq \omega(x, y) - f([x, y])$。由于 $[\ell_0, \ell_n] = -n\ell_n$ 与 $[\ell_1, \ell_{-1}] = 2\ell_0$，立即验证对所有 $n \in {\mathbb{Z}}$ 有 $\tilde\omega(\ell_0, \ell_n) = 0$，且 $\tilde\omega(\ell_1, \ell_{-1}) = 0$。

  以下略去波浪号记 $\tilde\omega$ 为 $\omega$。在式 (15.3) 中令 $k = 0$，结合 $\omega(\ell_0, \cdot) = 0$ 与反对称性得

$$
n\,\omega(\ell_m, \ell_n) + m\,\omega(\ell_m, \ell_n) = (m + n)\omega(\ell_m, \ell_n) = 0.
$$

  因此 $\omega(\ell_m, \ell_n) = a(m)\delta_{m+n, 0}$，其中数列 $a : {\mathbb{Z}} \to {\mathbb{C}}$ 满足奇性 $a(-m) = -a(m)$ 与初值 $a(0) = a(1) = a(-1) = 0$。

  再在式 (15.3) 中取 $n = 1$、$k = -m - 1$，依次代入 $[\ell_1, \ell_{-m-1}] = (m+2)\ell_{-m}$、$[\ell_{-m-1}, \ell_m] = -(2m+1)\ell_{-1}$ 与 $[\ell_m, \ell_1] = (m-1)\ell_{m+1}$，由 $\omega(\ell_1, \ell_{-1}) = 0$ 及 $\omega(\ell_{-m-1}, \ell_{m+1}) = -a(m+1)$ 得到递推关系

$$
(m - 1)\,a(m + 1) = (m + 2)\,a(m).
$$

  对 $m \ge 2$ 归纳即得 $a(m) = \frac{(m+1)m(m-1)}{6}\,a(2) = \frac{m^3 - m}{6}\,a(2)$；由奇性与 $a(0) = a(\pm 1) = 0$，该式对一切 $m \in {\mathbb{Z}}$ 成立，故 $\omega = 2a(2)\,\omega_0$。最后检验 $\omega_0$ 非上边缘：若存在 $g \in \mathrm{Witt}^*$ 使 $\omega_0(x, y) = g([x, y])$，则 $0 = \omega_0(\ell_0, \ell_n) = -n g(\ell_n)$ 迫使 $g(\ell_n) = 0$（$n \neq 0$），再由 $0 = \omega_0(\ell_1, \ell_{-1}) = 2g(\ell_0)$ 得 $g \equiv 0$，与 $\omega_0(\ell_2, \ell_{-2}) = \frac{1}{2} \neq 0$ 矛盾。因此 $H^2(\mathrm{Witt}, {\mathbb{C}}) = {\mathbb{C}}[\omega_0] \cong {\mathbb{C}}$。 $\blacksquare$

### 15.1.2 径向量子化、算符乘积展开与 Schwarzian 反常

考虑柱面 ${\mathbb{R}}_\tau \times S^1_\sigma$（欧氏时间 $\tau \in {\mathbb{R}}$、周长 $2\pi$ 的空间圆 $\sigma \sim \sigma + 2\pi$），通过指数共形映射 $z = e^{\tau + i\sigma}$ 将其映至穿孔复平面 ${\mathbb{C}}^\times$：等时圆周变为以原点为心的同心圆，无穷远过去 $\tau \to -\infty$ 映至原点 $z = 0$，时间平移 $\tau \mapsto \tau + a$ 变为伸缩 $z \mapsto e^a z$，故径向序 $\mathcal{R}$ 取代时间序（**径向量子化**，radial quantization）。

由经典平移与共形对称性，守恒且无迹的对称能动量张量在复坐标下满足 $T_{z\bar z} = 0$ 与 $\bar\partial T_{zz} = 0$、$\partial T_{\bar z\bar z} = 0$，从而分解为全纯分量 $T(z) \coloneqq -2\pi T_{zz}(z)$ 与反全纯分量 $\bar T(\bar z) \coloneqq -2\pi T_{\bar z\bar z}(\bar z)$。在量子场论的关联函数内，两个局域算符短距逼近时按奇异项与正则项展开，构成二维共形场论的核心代数语言。

> [!NOTE] 定义 15.2（算符乘积展开、主场与共形 Ward 恒等式）
> 1. 设 $\phi_i(z)$ 为局域场族。若在任意关联函数中当 $z \to w$ 时成立渐近（全纯情形下为收敛 Laurent）展开
>
> $$
> \mathcal{R}\bigl(\phi_i(z)\phi_j(w)\bigr) = \sum_k C_{ij}{}^k(z - w)\,\phi_k(w),
> $$
>
>     称其为**算符乘积展开**（operator product expansion，简称 OPE）；保留全部负幂奇异项写为 $\phi_i(z)\phi_j(w) \sim \cdots$，其正则部分记为**正规序乘积**（normal-ordered product）$:\phi_i(z)\phi_j(w):$。
> 2. 称局域场 $\phi(z, \bar z)$ 为共形权 $(h, \bar h)$ 的**主场**（primary field），若在任意局部全纯变换 $z \mapsto w(z)$ 下满足协变律
>
> $$
> \phi'(w, \bar w) = \left(\frac{\mathrm{d} w}{\mathrm{d} z}\right)^{-h} \left(\frac{\mathrm{d} \bar w}{\mathrm{d} \bar z}\right)^{-\bar h} \phi(z, \bar z); \tag{15.4}
> $$
>
>     若仅在全局 Möbius 变换下满足式 (15.4)，则称其为**准主场**（quasi-primary field）。其中 $\Delta \coloneqq h + \bar h$ 为标度维数，$s \coloneqq h - \bar h$ 为共形自旋。
> 3. 全纯能动量张量 $T(z)$ 对主场 $\phi$ 的 OPE 及其自身 OPE 为
>
> $$
> \begin{align*}
> T(z)\phi(w, \bar w) &\sim \frac{h\,\phi(w, \bar w)}{(z - w)^2} + \frac{\partial_w\phi(w, \bar w)}{z - w}, \tag{15.5} \\
>       T(z)T(w) &\sim \frac{c/2}{(z - w)^4} + \frac{2T(w)}{(z - w)^2} + \frac{\partial_w T(w)}{z - w}. \tag{15.6}
> \end{align*}
> $$

对无穷小共形变换 $\delta_\varepsilon z = \varepsilon(z)$，Noether 荷写作围道积分 $Q_\varepsilon \coloneqq \oint_0 \frac{\mathrm{d} z}{2\pi i}\,\varepsilon(z)T(z)$。将 $T(z)$ 作模展开 $T(z) = \sum_{n \in {\mathbb{Z}}} L_n z^{-n-2}$，即 $L_n = \oint_0 \frac{\mathrm{d} z}{2\pi i}\,z^{n+1}T(z)$。利用径向序围道变形公式

$$
[L_m, L_n] = \oint_0 \frac{\mathrm{d} w}{2\pi i}\, w^{n+1} \oint_w \frac{\mathrm{d} z}{2\pi i}\, z^{m+1} \mathcal{R}\bigl(T(z)T(w)\bigr),
$$

代入式 (15.6) 并在 $z = w$ 处展开 $z^{m+1} = \sum_{k \ge 0}\binom{m+1}{k} w^{m+1-k}(z-w)^k$ 提取留数：四阶极点贡献 $\frac{c}{2}\binom{m+1}{3}w^{m-2}$，二阶极点贡献 $2(m+1)w^m T(w)$，一阶极点贡献 $w^{m+1}\partial_w T(w)$。再对 $w$ 分部积分 $\oint w^{m+n+2}\partial_w T(w) = -(m+n+2)\oint w^{m+n+1}T(w)$，合并后恰好恢复 Virasoro 对易关系 (15.2)。同理，在关联函数中变形包围各插入点 $w_i$ 的大围道，即得**共形 Ward 恒等式**（conformal Ward identity）：

$$
\bigl\langle T(z)\phi_1(w_1)\cdots \phi_n(w_n)\bigr\rangle
  = \sum_{i=1}^n \left(\frac{h_i}{(z - w_i)^2} + \frac{\partial_{w_i}}{z - w_i}\right)
  \bigl\langle \phi_1(w_1)\cdots \phi_n(w_n)\bigr\rangle. \tag{15.7}
$$

> [!IMPORTANT] 命题 15.3（能动量张量的有限变换律与 Schwarzian 反常）
> 在局部全纯共形变换 $z \mapsto w(z)$ 下，中心荷为 $c$ 的全纯能动量张量按非齐次律变换：
>
> $$
> T'(w) = \left(\frac{\mathrm{d} z}{\mathrm{d} w}\right)^2 T(z) + \frac{c}{12}\,\{z, w\}, \tag{15.8}
> $$
>
>   其中 $\{z, w\}$ 为**Schwarzian 导数**（Schwarzian derivative），定义为
>
> $$
> \{z, w\} \coloneqq \frac{z'''}{z'} - \frac{3}{2}\left(\frac{z''}{z'}\right)^2,
>     \qquad z' \coloneqq \frac{\mathrm{d} z}{\mathrm{d} w}. \tag{15.9}
> $$
>
>   特别地，$\{z, w\} \equiv 0$ 当且仅当 $z(w) \in \mathrm{PSL}_2({\mathbb{C}})$ 为 Möbius 变换。

**证明.** 首先由式 (15.6) 导出无穷小变换：对 $w = z + \varepsilon(z)$，取 $Q_\varepsilon = \oint_w \frac{\mathrm{d} z}{2\pi i}\,\varepsilon(z)T(z)$ 作用于 $T(w)$，利用留数即得

$$
\delta_\varepsilon T(w) = \varepsilon(w)\partial_w T(w) + 2\varepsilon'(w)T(w) + \frac{c}{12}\,\varepsilon'''(w). \tag{15.10}
$$

  对有限变换，记 $T'(w) = (z')^2 T(z) + \frac{c}{12}\,S(z, w)$。由复合变换 $u \mapsto w \mapsto z$ 的结合律，异常项必须满足 $1$-上循环链式律 $S(z, u) = \bigl(\frac{\mathrm{d} w}{\mathrm{d} u}\bigr)^2 S(z, w) + S(w, u)$。直接微分验证 Schwarzian 导数满足该 Cayley 链式律：令 $f = z(w)$、$g = w(u)$、$h = f \circ g$，记 $A_f \coloneqq f''/f'$，则 $h' = (f'\circ g)g'$ 给出 $A_h = (A_f \circ g)g' + A_g$；对其再求导并减去 $\frac{1}{2}A_h^2$，交叉项 $(A_f\circ g)g''$ 精确抵消，余下

$$
\{f \circ g, u\} = (g')^2 \{f, g(u)\} + \{g, u\}.
$$

  取无穷小变换 $z(w) = w - \varepsilon(w)$，则 $z' = 1 - \varepsilon'$、$z'' = -\varepsilon''$、$z''' = -\varepsilon'''$，展开至 $\varepsilon$ 一阶有 $\{z, w\} = -\varepsilon''' + O(\varepsilon^2)$，同时

$$
T'(w) - T(w) = \bigl[(1 - 2\varepsilon')T(w - \varepsilon) - T(w)\bigr] - \frac{c}{12}\varepsilon''' + O(\varepsilon^2)
    = -\delta_\varepsilon T(w) + O(\varepsilon^2)
$$

  （此处主动与被动变换差一负号）。由单参数群生成的唯一性，有限变换律 (15.8) 成立。最后令 $y \coloneqq (z')^{-1/2}$，则 $\{z, w\} = -2 y''/y$，故 $\{z, w\} = 0 \iff y(w) = cw + d$，积分即得 $z(w) = \frac{aw+b}{cw+d} \in \mathrm{PSL}_2({\mathbb{C}})$。 $\blacksquare$

#### 例 15.4（柱面 Casimir 能量与有限尺度标度）

  考虑周长为 $L$ 的欧氏柱面坐标 $w = \tau + i\sigma$（$\sigma \sim \sigma + L$），通过指数映射 $z(w) = \exp\!\bigl(\frac{2\pi}{L}w\bigr)$ 映至复平面。直接计算 $z' = \frac{2\pi}{L}z$、$z''/z' = \frac{2\pi}{L}$、$z'''/z' = \bigl(\frac{2\pi}{L}\bigr)^2$，故 Schwarzian 导数为常数

$$
\{z, w\} = \left(\frac{2\pi}{L}\right)^2 - \frac{3}{2}\left(\frac{2\pi}{L}\right)^2 = -\frac{2\pi^2}{L^2}.
$$

  由式 (15.8) 得 $T_{\mathrm{cyl}}(w) = \bigl(\frac{2\pi}{L}\bigr)^2 \bigl(z^2 T_{\mathrm{pl}}(z) - \frac{c}{24}\bigr)$。由于平面真空满足 $\bra{0}T_{\mathrm{pl}}(z)\ket{0} = 0$，柱面真空期望值为 $\bra{0}T_{\mathrm{cyl}}\ket{0} = -\frac{\pi^2 c}{6L^2}$。积分空间切片得柱面哈密顿量

$$
H_{\mathrm{cyl}} = \frac{2\pi}{L}\left(L_0 + \bar L_0 - \frac{c + \bar c}{24}\right),
$$

  在手征对称情形（$c = \bar c$）下给出真空 Casimir 能量 $E_0(L) = -\frac{\pi c}{6 L}$，这正是第 3 章一维临界量子自旋链有限尺度修正公式的普适共形来源。

> [!WARNING] 常见误区：主场与准主场、局部与全局共形对称性
> (1) 能动量张量 $T(z)$ 自身具有共形权 $(2, 0)$，由于 $\{z, w\} = 0$ 在 $\mathrm{PSL}_2({\mathbb{C}})$ 上成立，它是**准主场**；但当 $c \neq 0$ 时，式 (15.6) 的四阶极点表明 $L_2\ket{T} = \frac{c}{2}\ket{0} \neq 0$，故 $T(z)$ **不是**主场。仅凭全局 Möbius 变换无法探测中心荷 $c$。
>   (2) 全局 $\mathrm{PSL}_2({\mathbb{C}})$ 不变性唯一锁定准主场的二点与三点函数形式（见习题 15.1），却无法决定四点函数对 Möbius 交比 $\eta = \frac{z_{12}z_{34}}{z_{13}z_{24}}$ 的依赖；真正锁死四点函数的是下文无限维 Virasoro 奇异向量退耦方程。
>   (3) 算符乘积展开 $A(z)B(w)$ 隐含径向序 $|z| > |w|$；在对易子计算中交换 $A(z)$ 与 $B(w)$ 必须伴随围道方向翻转（即形式分布中的 $i_{z,w}$ 与 $i_{w,z}$ 区分），切忌把单域 Laurent 展开直接相减。

## 15.2 Verma 模、Kac 行列式与最小模型分类

借助径向量子化的**态–场对应**（state–field correspondence），每个权为 $h$ 的手征主场 $\phi_h(z)$ 在原点生成最高权态 $\ket{h} \coloneqq \phi_h(0)\ket{0}$；由式 (15.5) 展开系数知 $L_0\ket{h} = h\ket{h}$ 且 $L_n\ket{h} = 0$（$n > 0$）。Virasoro 代数自然具有三角分解 $\mathrm{Vir} = \mathrm{Vir}_- \oplus \mathrm{Vir}_0 \oplus \mathrm{Vir}_+$，其中 $\mathrm{Vir}_\pm \coloneqq \bigoplus_{\pm n > 0} {\mathbb{C}} L_n$，$\mathrm{Vir}_0 \coloneqq {\mathbb{C}} L_0 \oplus {\mathbb{C}} C$。

> [!NOTE] 定义 15.5（Verma 模、Shapovalov 型与奇异向量）
> 对任意 $(c, h) \in {\mathbb{C}}^2$，令一维 $\mathrm{Vir}_0 \oplus \mathrm{Vir}_+$-模 ${\mathbb{C}}\ket{h}$ 满足 $C\ket{h} = c\ket{h}$、$L_0\ket{h} = h\ket{h}$、$\mathrm{Vir}_+\ket{h} = 0$。诱导表示
>
> $$
> M(c, h) \coloneqq U(\mathrm{Vir}) \otimes_{U(\mathrm{Vir}_0 \oplus \mathrm{Vir}_+)} {\mathbb{C}}\ket{h}
> $$
>
>   称为**Verma 模**（Verma module）。由 Poincaré–Birkhoff–Witt（PBW）定理，$M(c, h)$ 按 $L_0$-特征值分次为 $M(c, h) = \bigoplus_{N=0}^\infty M(c, h)_N$，其中第 $N$ 级子空间 $M(c, h)_N$（$L_0$ 特征值为 $h + N$）以
>
> $$
> L_{-n_1} L_{-n_2}\cdots L_{-n_k}\ket{h}, \qquad n_1 \ge n_2 \ge \cdots \ge n_k \ge 1,\quad \sum_{j=1}^k n_j = N
> $$
>
>   为基，维数等于整数分拆数 $p(N)$。赋予 $M(c, h)$ 唯一的逆变双线性型（**Shapovalov 型**，满足 $\langle h \vert h\rangle = 1$ 与 $L_n^\dagger = L_{-n}$），它在各层 $M(c, h)_N$ 上诱导 $p(N) \times p(N)$ **Gram 矩阵** $G^{(N)}(c, h)$。若非零后代向量 $\ket{\chi} \in M(c, h)_N$（$N \ge 1$）满足 $L_n\ket{\chi} = 0$（$\forall n > 0$），则称 $\ket{\chi}$ 为 $N$ 级**奇异向量**（singular vector，又称零向量）；它生成的真子模与整个 $M(c, h)$ 正交。商去全部真子模之和（即 Shapovalov 型的根基 $J(c, h)$）即得唯一不可约最高权表示 $L(c, h) \coloneqq M(c, h)/J(c, h)$。

何时 $M(c, h)$ 可约以及何时 $L(c, h)$ 容许正定厄米内积（幺正性），完全由 Gram 矩阵行列式的零点结构控制。

> [!IMPORTANT] 定理 15.6（Kac 行列式公式与 Friedan–Qiu–Shenker 幺正分类）
> 1. **Kac 行列式公式**：将中心荷参数化为 $c(t) = 13 - 6(t + t^{-1})$（$t \in {\mathbb{C}}^\times$），对正整数 $r, s \ge 1$ 定义 Kac 权
>
> $$
> h_{r,s}(t) \coloneqq \frac{(r t - s)^2 - (t - 1)^2}{4t}. \tag{15.11}
> $$
>
>     则第 $N$ 级 Gram 矩阵行列式为
>
> $$
> \det G^{(N)}(c, h) = K_N \prod_{\substack{r, s \ge 1 \\ rs \le N}} \bigl(h - h_{r,s}(t)\bigr)^{p(N - rs)}, \tag{15.12}
> $$
>
>     其中常数 $K_N = \prod_{rs \le N}\bigl((2r)^s s!\bigr)^{p(N-rs) - p(N-r(s+1))} > 0$ 仅依赖于 $N$。
> 2. **Friedan–Qiu–Shenker 幺正性定理**：不可约表示 $L(c, h)$ 是幺正的（Shapovalov 型在 $L(c, h)$ 上正定），仅当 $c \ge 1, h \ge 0$，或者 $c$ 属于离散**幺正最小模型系列**（unitary minimal series）
>
> $$
> c_m = 1 - \frac{6}{m(m + 1)}, \qquad m = 3, 4, 5, \dots, \tag{15.13}
> $$
>
>     且 $h$ 取自对应 $t = \frac{m}{m+1}$ 的有限 **Kac 表**：
>
> $$
> h_{r,s}^{(m)} = \frac{\bigl((m + 1)r - m s\bigr)^2 - 1}{4m(m + 1)},
>       \qquad 1 \le r \le m - 1,\quad 1 \le s \le m. \tag{15.14}
> $$

**证明.** 我们先对低级情形给出完全显式验证，再勾勒一般级数的分解机理。当 $N = 1$ 时，$G^{(1)} = (\bra{h}L_1 L_{-1}\ket{h}) = (2h)$，匹配 $K_1 = 2$ 与 $h_{1,1} = 0$。当 $N = 2$ 时，取基 $\{L_{-2}\ket{h}, L_{-1}^2\ket{h}\}$，由式 (15.2) 直接算得

$$
\begin{aligned}
\bra{h}L_2 L_{-2}\ket{h} &= 4h + \tfrac{c}{2}, \qquad
    \bra{h}L_2 L_{-1}^2\ket{h} = 3\bra{h}L_1 L_{-1}\ket{h} = 6h, \\
    \bra{h}L_1^2 L_{-1}^2\ket{h} &= 2(2h+1)\bra{h}L_1 L_{-1}\ket{h} = 4h(2h + 1).
\end{aligned}
$$

  于是

$$
\det G^{(2)}(c, h) = 2h\bigl(16h^2 + 2(c - 5)h + c\bigr)
    = 32 h\bigl(h - h_{1,2}(t)\bigr)\bigl(h - h_{2,1}(t)\bigr),
$$

  其中 $h_{1,2}(t) + h_{2,1}(t) = \frac{5 - c}{8}$、$h_{1,2}(t)h_{2,1}(t) = \frac{c}{16}$，精确验证 $K_2 = 32$ 与式 (15.12)。

  一般地，考察 $\det G^{(N)}(c, h)$ 作为 $h$ 的多项式。每对角元 $\bra{h}L_{n_k}\cdots L_{n_1}L_{-n_1}\cdots L_{-n_k}\ket{h}$ 的最高次项来自逐对缩并 $L_{n_j} L_{-n_j} \mapsto 2n_j h$（含同指标重数阶乘），故 $\deg_h \det G^{(N)} = \sum_{rs \le N} p(N - rs)$ 且首项系数恰为 $K_N > 0$。另一方面，当 $h = h_{r,s}(t)$ 时，利用自由玻色 Fock 空间上的 Feigin–Fuchs 屏蔽算符可构造出位于第 $rs$ 级的非零奇异向量 $\ket{\chi_{r,s}}$；其后代在 $M(c, h)_N$ 中张成维数为 $p(N - rs)$ 的零空间，从而对一般 $t$ 迫使 $(h - h_{r,s}(t))^{p(N - rs)}$ 整除 $\det G^{(N)}(c, h)$（一阶退化由 $\partial_h G^{(N)}$ 在该零空间上的非退化性保证）。对比两端的次数与首项系数即得恒等式 (15.12)。

  对于幺正性 (2)，$c < 0$ 时 $\bra{h}L_n L_{-n}\ket{h} = 2nh + \frac{c}{12}(n^3 - n)$ 对充分大 $n$ 为负，必非幺正；$0 < c < 1$ 时令 $t \in (0, 1)$ 连续变化，考察曲线族 $h = h_{r,s}(t)$ 在 $(c, h)$ 半平面中的相交格局：凡不落在离散交点 (15.13)–(15.14) 上的点，均存在某一层 $N$ 使 $\det G^{(N)}$ 改变符号而出现负范数态。反之，离散系列 (15.13) 的幺正性可由 Goddard–Kent–Olive（GKO）陪集构造（见习题 15.2）从仿射 $\widehat{{\mathfrak{su}}}(2)$ 幺正表示中直接实现。 $\blacksquare$

更一般地，对任意互素整数 $p > p' \ge 2$，令 $t = p'/p$ 得中心荷 $c(p, p') = 1 - \frac{6(p - p')^2}{p p'}$，其对应的 Kac 权 $h_{r,s} = \frac{(p r - p' s)^2 - (p - p')^2}{4 p p'}$（$1 \le r \le p' - 1,\; 1 \le s \le p - 1$，且满足反射对称 $h_{r,s} = h_{p'-r, p-s}$）在 OPE 下封闭，构成有限个主场的**最小模型**（minimal model）$\mathcal{M}(p, p')$（共 $\frac{(p-1)(p'-1)}{2}$ 个独立主场）。幺正情形即 $p = m + 1, p' = m$；非幺正经典例子如描述 Yang–Lee 边缘奇性的 $\mathcal{M}(5, 2)$（$c = -\frac{22}{5}$，$h \in \{0, -\frac{1}{5}\}$）。

### 15.2.1 BPZ 微分方程与二维临界 Ising 四点函数

在最小模型中，每个主场 $\phi_{r,s}$ 在第 $rs$ 级存在奇异向量；在商模 $L(c, h_{r,s})$ 中奇异向量恒为零，与共形 Ward 恒等式结合即导出关联函数满足的线性偏微分方程。

> [!IMPORTANT] 命题 15.7（二级退化场的 BPZ 微分方程）
> 设 $\phi$ 为中心荷 $c$ 的二级退化主场（即 $h \in \{h_{1,2}, h_{2,1}\}$），其二级奇异向量为 $\ket{\chi_2} = \bigl(L_{-2} - \frac{3}{2(2h+1)}L_{-1}^2\bigr)\ket{\phi}$。则四个全同主场 $\phi$ 的手征四点共形块写为 $G(z_1, z_2, z_3, z_4) = (z_{13}z_{24})^{-2h} g(\eta)$（交比 $\eta \coloneqq \frac{z_{12}z_{34}}{z_{13}z_{24}}$）后，函数 $g(\eta)$ 满足二阶 Fuchs 型常微分方程
>
> $$
> \left[\frac{3}{2(2h + 1)}\,\partial_\eta^2 + \left(\frac{1}{\eta} + \frac{1}{\eta - 1}\right)\partial_\eta - \frac{h}{\eta^2(\eta - 1)^2}\right] g(\eta) = 0. \tag{15.15}
> $$

**证明.** 直接检验 $L_1\ket{\chi_2} = \bigl(3 - \frac{3}{2(2h+1)}\cdot 2(2h+1)\bigr)L_{-1}\ket{\phi} = 0$，且 $L_2\ket{\chi_2} = \bigl(4h + \frac{c}{2} - \frac{9h}{2h+1}\bigr)\ket{\phi} = 0$（恰对应 $\det G^{(2)} = 0$ 的非零根条件）。因此 $\ket{\chi_2}$ 为奇异向量，在不可约理论中有 $\langle (\mathcal{L}_{-2} - \frac{3}{2(2h+1)}\partial_{z_1}^2)\phi(z_1)\phi(z_2)\phi(z_3)\phi(z_4)\rangle = 0$。由式 (15.7) 对围道 $\oint_{z_1}\frac{\mathrm{d} z}{2\pi i}(z - z_1)^{-1}T(z)$ 变形包围 $z_2, z_3, z_4$，算得

$$
\bigl\langle (L_{-2}\phi)(z_1)\phi(z_2)\phi(z_3)\phi(z_4)\bigr\rangle
    = \sum_{j=2}^4 \left(\frac{h}{(z_j - z_1)^2} - \frac{\partial_{z_j}}{z_j - z_1}\right) G.
$$

  利用全局 Möbius Ward 恒等式 $\sum_{j=1}^4 z_j^k \partial_{z_j} G + h\sum_{j=1}^4 k z_j^{k-1} G = 0$（$k = 0, 1, 2$）消去 $\partial_{z_2}, \partial_{z_3}, \partial_{z_4}$，并由对称性取 $(z_1, z_2, z_3, z_4) = (\eta, 0, \infty, 1)$（此时 $\eta$ 即交比，且因四个场全同，互换 $z_3 \leftrightarrow z_4$ 不改变方程），取极限即化为式 (15.15)。 $\blacksquare$

#### 例 15.8（二维临界 Ising、三临界 Ising 与三态 Potts 模型）

  (1) **二维临界 Ising 模型**（$m = 3$，$\mathcal{M}(4, 3)$，$c = \frac{1}{2}$）：Kac 表去重后仅含三个主场——单位场 $\mathbf{1}$（$h_{1,1} = 0$）、能量密度场 $\varepsilon$（$h_{2,1} = \frac{1}{2}$）与自旋磁化场 $\sigma$（$h_{1,2} = \frac{1}{16}$）。其标度维数 $\Delta_\sigma = \frac{1}{8}, \Delta_\varepsilon = 1$ 直接给出二维 Ising 临界指数 $\eta_{\mathrm{crit}} = 2\Delta_\sigma = \frac{1}{4}$、$\nu = (2 - \Delta_\varepsilon)^{-1} = 1$（衔接第 12 章）。

  将 $h = \frac{1}{16}$ 代入式 (15.15)（此时 $\frac{3}{2(2h+1)} = \frac{4}{3}$）并作置换 $g(\eta) = [\eta(1 - \eta)]^{-1/8} f(\eta)$，立即化简为超几何方程

$$
\left[\eta(1 - \eta)\,\partial_\eta^2 + \Bigl(\frac{1}{2} - \eta\Bigr)\partial_\eta + \frac{1}{16}\right] f(\eta) = 0,
$$

  对应参数 $(a, b; c_{\mathrm{HG}}) = \bigl(-\frac{1}{4}, \frac{1}{4}; \frac{1}{2}\bigr)$。该方程具有两个初等线性无关解（手征共形块）：

$$
f_+(\eta) = \sqrt{1 + \sqrt{1 - \eta}}, \qquad f_-(\eta) = \sqrt{1 - \sqrt{1 - \eta}}.
$$

  当 $\eta \to 0$ 时，$[\eta(1-\eta)]^{-1/8}f_+(\eta) \sim \sqrt{2}\,\eta^{-1/8}$ 对应单位场通道 $\mathbf{1}$，$[\eta(1-\eta)]^{-1/8}f_-(\eta) \sim \frac{1}{\sqrt{2}}\,\eta^{3/8}$ 对应能量通道 $\varepsilon$（$h_\varepsilon - 2h_\sigma = \frac{3}{8}$）。在复平面上绕分支点 $\eta = 1$ 解析延拓一周时 $\sqrt{1-\eta}$ 反号，导致 $f_+ \leftrightarrow f_-$ 互换；要求全关联函数 $G(\eta, \bar\eta) = |\eta(1-\eta)|^{-1/4}(A|f_+|^2 + B|f_-|^2)$ 单值，必有 $A = B$。再由短距归一化 $\langle\sigma(z_1)\sigma(z_2)\rangle = |z_{12}|^{-1/4}$ 定出 $A = B = \frac{1}{2}$，结合 Plücker 恒等式 $1 - \eta = \frac{z_{14}z_{23}}{z_{13}z_{24}}$ 得到精确四点关联函数：

$$
\bigl\langle\sigma(z_1)\sigma(z_2)\sigma(z_3)\sigma(z_4)\bigr\rangle
    = \left|\frac{z_{13}z_{24}}{z_{12}z_{23}z_{34}z_{14}}\right|^{1/4}
      \frac{\abs{1 + \sqrt{1 - \eta}} + \abs{1 - \sqrt{1 - \eta}}}{2}. \tag{15.16}
$$

  同时读出算符乘积系数 $C_{\sigma\sigma\varepsilon}^2 = \frac{1}{4}$，即 $C_{\sigma\sigma\varepsilon} = \frac{1}{2}$。

  (2) **三临界 Ising 模型**（$m = 4$，$\mathcal{M}(5, 4)$，$c = \frac{7}{10}$）：含 $6$ 个独立主场，共形权为 $0, \frac{3}{80}, \frac{1}{10}, \frac{7}{16}, \frac{3}{5}, \frac{3}{2}$，其中权重 $\frac{3}{2}$ 的场充当超流生成元，使该模型兼为最低中心荷的 $\mathcal{N} = 1$ 超共形最小模型。

  (3) **三态临界 Potts 模型**（$m = 5$，$\mathcal{M}(6, 5)$，$c = \frac{4}{5}$）：完整 Kac 表有 $10$ 个权，而三态 Potts 模型仅选取其具有 ${\mathbb{Z}}_3$ 对称性的非对角模不变子谱 $\{0, \frac{2}{5}, \frac{7}{5}, 3, \frac{1}{15}, \frac{2}{3}\}$（权 $3$ 场扩充对称代数为 $W_3$ 代数）。

## 15.3 模不变性、环面配分函数与 Cardy / Verlinde 公式

二维共形场论在平坦环面 ${\mathbb{T}}^2_\tau \coloneqq {\mathbb{C}} / ({\mathbb{Z}} + \tau{\mathbb{Z}})$（复模参数 $\tau \in \mathbb{H} \coloneqq \{\tau \in {\mathbb{C}} : \operatorname{Im}\tau > 0\}$）上的配分函数，是约束希尔伯特空间完整算符谱的核心工具。令 $q \coloneqq e^{2\pi i \tau}$，依据例 15.4 的柱面哈密顿量，对每个不可约 Virasoro 模 $L(c, h_i)$ 定义**特征标**（character）：

$$
\chi_i(\tau) \coloneqq \operatorname{Tr}_{L(c, h_i)}\!\left(q^{L_0 - c/24}\right)
  = q^{h_i - c/24}\sum_{N=0}^\infty \dim L(c, h_i)_N\,q^N. \tag{15.17}
$$

对最小模型 $\mathcal{M}(p, p')$，通过消去嵌套奇异向量构成的 Felder 消解，得到闭合的**Rocha–Caridi 特征标公式**：

$$
\chi_{r,s}^{(p, p')}(\tau) = \frac{1}{\eta(\tau)} \sum_{n \in {\mathbb{Z}}}
  \left(q^{\frac{(2pp' n + pr - p's)^2}{4pp'}} - q^{\frac{(2pp' n + pr + p's)^2}{4pp'}}\right), \tag{15.18}
$$

其中 $\eta(\tau) \coloneqq q^{1/24}\prod_{n=1}^\infty (1 - q^n)$ 为 Dedekind $\eta$-函数。

同一复环面 ${\mathbb{T}}^2_\tau$ 在不同格点基选择下等价于模群 $\mathrm{PSL}_2({\mathbb{Z}}) = \langle S, T \mid S^2 = (ST)^3 = 1\rangle$ 的作用，其中 $T : \tau \mapsto \tau + 1$、$S : \tau \mapsto -1/\tau$。有理共形场论（RCFT，指手征代数仅具备有限个不可约表示 $i \in \mathcal{I}$）的特征标向量在 $\mathrm{SL}_2({\mathbb{Z}})$ 下闭合变换：

$$
\chi_i(\tau + 1) = \sum_{j \in \mathcal{I}} T_{ij}\,\chi_j(\tau), \qquad
  \chi_i(-1/\tau) = \sum_{j \in \mathcal{I}} S_{ij}\,\chi_j(\tau),
$$

其中 $T_{ij} = \delta_{ij}\,e^{2\pi i(h_i - c/24)}$，$S$ 为对称幺正矩阵（$S^T = S$，$S^\dagger S = I$），满足 $S^2 = C$（电荷共轭矩阵，$C^2 = I$）与 $(ST)^3 = C$。特别地，对最小模型 $\mathcal{M}(p, p')$，由 Poisson 求和从式 (15.18) 算出精确的实对称正交 $S$-矩阵（$1 \le r, r' \le p' - 1$，$1 \le s, s' \le p - 1$，经 $(r, s) \sim (p'-r, p-s)$ 去重）：

$$
S_{(r,s),(r',s')} = 2\sqrt{\frac{2}{p p'}}\,(-1)^{1 + rs' + r's}
  \sin\!\left(\frac{\pi p r r'}{p'}\right)\sin\!\left(\frac{\pi p' s s'}{p}\right). \tag{15.19}
$$

将手征与反手征部分拼合为环面配分函数 $Z(\tau, \bar\tau) = \sum_{i, j \in \mathcal{I}} M_{ij}\,\chi_i(\tau)\overline{\chi_j(\tau)}$（$M_{ij} \in {\mathbb{Z}}_{\ge 0}$，真空唯一性要求 $M_{00} = 1$）。物理上的模不变性 $Z(\tau+1, \bar\tau+1) = Z(-1/\tau, -1/\bar\tau) = Z(\tau, \bar\tau)$ 等价于矩阵对易条件

$$
[M, T] = 0, \qquad [M, S] = 0. \tag{15.20}
$$

显然 $M = I$（对角不变量）与 $M = C$（电荷共轭不变量）恒满足式 (15.20)。对仿射 $\widehat{{\mathfrak{su}}}(2)_k$（Coxeter 数 $h^\vee_{\mathrm{ADE}} = k + 2$），**Cappelli–Itzykson–Zuber（CIZ）定理**给出了全部非负整数模不变量的完备 **ADE 分类**（呼应卷四·第 4、13 章单链 Dynkin 图）：对角型 $A_{k+1}$（任意 $k \ge 1$）、轨形型 $D_{\frac{k}{2}+2}$（偶数 $k \ge 4$）以及三个例外不变量 $E_6$（$k = 10$）、$E_7$（$k = 16$）、$E_8$（$k = 28$）；最小模型 $\mathcal{M}(p, p')$ 的模不变量则由一对 ADE 图 $(G_{p'}, G_p)$ 分类，例如例 15.8 中的三态 Potts 模型（$p = 6, p' = 5$）对应非对角对 $(A_4, D_4)$。

### 15.3.1 融合环、Verlinde 公式与边界 Cardy 条件

记两个主场的**融合规则**（fusion rules）为 $[\phi_i] \times [\phi_j] = \sum_{k \in \mathcal{I}} N_{ij}^k [\phi_k]$，其中**融合系数** $N_{ij}^k \in {\mathbb{Z}}_{\ge 0}$ 计量三点穿孔球面上独立共形块（交织算符）空间的维数。定义矩阵 $(N_i)_j{}^k \coloneqq N_{ij}^k$，由 OPE 的交换律、结合律与单位场 $\mathbf{1}$（记为 $0 \in \mathcal{I}$），$\{N_i\}$ 生成一个交换结合 ${\mathbb{Z}}$-代数（**融合环**，fusion ring），满足 $N_0 = I$、$N_i N_j = \sum_k N_{ij}^k N_k$ 与 $(N_i)^T = N_{\bar i}$。

> [!IMPORTANT] 定理 15.9（Verlinde 公式与边界 Cardy 条件）
> 设某 RCFT 的模 $S$-矩阵满足对称性 $S^T = S$、幺正性 $S^\dagger S = I$ 与 $S_{0\ell} > 0$（对所有 $\ell \in \mathcal{I}$）。
>
> 1. **Verlinde 公式**：模 $S$-矩阵同时对角化全部融合矩阵 $N_i$，其第 $\ell$ 个特征值为 $\lambda_i^{(\ell)} = S_{i\ell}/S_{0\ell}$，从而融合系数由 $S$-矩阵完全确定：
>
> $$
> N_{ij}^k = \sum_{\ell \in \mathcal{I}} \frac{S_{i\ell}\,S_{j\ell}\,S_{k\ell}^*}{S_{0\ell}} \in {\mathbb{Z}}_{\ge 0}. \tag{15.21}
> $$
> 2. **边界 Cardy 条件**：在周长 $L$、长度 $\beta$ 的有限柱面上施加共形边界条件 $\alpha, \beta$，开弦通道配分函数 $Z_{\alpha\beta}(q) = \sum_{i \in \mathcal{I}} n_{\alpha\beta}^i \chi_i(q)$（$n_{\alpha\beta}^i \in {\mathbb{Z}}_{\ge 0}$）与闭弦通道 $\tilde Z_{\alpha\beta}(\tilde q) = \bra{\alpha}\tilde q^{L_0 - c/24}\ket{\beta}$ 通过 $S$ 变换联系。将边界态按 Ishibashi 态 $\ket{j}\!\rangle$ 展开为 $\ket{\alpha} = \sum_j \psi_{\alpha j}\ket{j}\!\rangle$，则必满足 **Cardy 条件**
>
> $$
> n_{\alpha\beta}^i = \sum_{j \in \mathcal{I}} S_{ij}\,\psi_{\alpha j}^*\,\psi_{\beta j} \in {\mathbb{Z}}_{\ge 0}. \tag{15.22}
> $$
>
>     对对角 RCFT（$M = I$），取 $\psi_{\tilde a, j} \coloneqq S_{aj}/\sqrt{S_{0j}}$ 定义 **Cardy 边界态** $\ket{\tilde a} \coloneqq \sum_j \frac{S_{aj}}{\sqrt{S_{0j}}}\ket{j}\!\rangle$，即满足 $n_{\tilde a \tilde b}^i = N_{a \bar b}^i$（实 $S$ 时为 $N_{ab}^i$）。

**证明.** (1) 由于 $N_i$ 为两两对易的正规矩阵（$N_i^\dagger = N_{\bar i}$），存在共同幺正矩阵 $U$ 将所有 $N_i$ 对角化：$(U^\dagger N_i U)_{\ell m} = \lambda_i^{(\ell)}\delta_{\ell m}$。在环面共形块空间上，绕 $A$-周期与 $B$-周期插入 Wilson 圈算符（单值操作）$\Phi_i^{(A)}, \Phi_i^{(B)}$ 分别由特征标融合与模 $S$-共轭联系：$\Phi_i^{(A)} = S\,\Phi_i^{(B)} S^{-1}$。已知 $\Phi_i^{(A)}$ 在特征标基 $\{\chi_\ell\}$ 上为对角矩阵，而 $\Phi_i^{(B)}$ 即融合矩阵 $N_i$（因 $B$-周期插入对应环面单点块的融合），故 $U = S$ 同时对角化一切 $N_i$，即 $\sum_k N_{ij}^k S_{k\ell} = \lambda_i^{(\ell)} S_{j\ell}$。取 $j = 0$，由 $N_{i0}^k = \delta_i^k$ 得 $S_{i\ell} = \lambda_i^{(\ell)} S_{0\ell}$，即 $\lambda_i^{(\ell)} = S_{i\ell}/S_{0\ell}$。右乘 $S^\dagger$（利用 $\sum_\ell S_{k\ell} S_{m\ell}^* = \delta_{km}$）即得式 (15.21)。

  (2) 共形边界条件要求边界上 $T = \bar T$，在闭弦通道化为黏合条件 $(L_n - \bar L_{-n})\ket{\alpha} = 0$（$\forall n \in {\mathbb{Z}}$）。每个对角扇区 $L(c, h_j) \otimes \overline{L(c, h_j)}$ 内存在唯一的规范正交解——**Ishibashi 态** $\ket{j}\!\rangle \coloneqq \sum_m \ket{j; m}\otimes \overline{\ket{j; m}}$，满足 $\langle\!\bra{j}\tilde q^{L_0 - c/24}\ket{k}\!\rangle = \delta_{jk}\,\chi_j(\tilde q)$（其中 $\tilde q = e^{-2\pi i/\tau}$）。将 $\ket{\alpha} = \sum_j \psi_{\alpha j}\ket{j}\!\rangle$ 代入闭弦振幅得 $\tilde Z_{\alpha\beta}(\tilde q) = \sum_j \psi_{\alpha j}^*\psi_{\beta j}\,\chi_j(\tilde q)$。施以模 $S$ 变换 $\chi_j(\tilde q) = \sum_i S_{ji}\chi_i(q)$（$S^T = S$）并与开弦谱 $Z_{\alpha\beta}(q) = \sum_i n_{\alpha\beta}^i \chi_i(q)$ 逐项比较线性无关特征标系数，即得 Cardy 条件 (15.22)。将 Cardy 态系数 $\psi_{\tilde a, j} = S_{aj}/\sqrt{S_{0j}}$ 代入式 (15.22)，借助 $S_{aj}^* = S_{\bar a j}$ 及式 (15.21) 立即验证

$$
n_{\tilde a \tilde b}^i = \sum_j \frac{S_{ij} S_{aj}^* S_{bj}}{S_{0j}} = N_{i b}^a = N_{\bar a b}^{\bar i} = N_{a \bar b}^i \in {\mathbb{Z}}_{\ge 0}.
$$ $\blacksquare$

作为检验，对临界 Ising 模型（$p = 4, p' = 3$）代入式 (15.19)，按 $(\mathbf{1}, \varepsilon, \sigma)$ 顺序得到

$$
S_{\mathrm{Ising}} = \frac{1}{2}\begin{pmatrix}
    1 & 1 & \sqrt{2} \\
    1 & 1 & -\sqrt{2} \\
    \sqrt{2} & -\sqrt{2} & 0
  \end{pmatrix}.
$$

由式 (15.21) 直接读出 Ising 融合环：$\varepsilon \times \varepsilon = \mathbf{1}$、$\sigma \times \varepsilon = \sigma$、$\sigma \times \sigma = \mathbf{1} + \varepsilon$，并且三个 Cardy 边界态恰好对应二维 Ising 格点模型的固定自旋朝上（$+$）、朝下（$-$）与自由（$f$）边界条件。

## 15.4 仿射 Kac–Moody 代数与 WZW 模型

若二维共形场论在 Virasoro 对称性之外还享有紧李群 $G$ 的局部手征规范流对称性，便得到**Wess–Zumino–Witten（WZW）模型**。其对称代数是有限维单李代数 ${\mathfrak{g}} = \operatorname{Lie}(G)_{\mathbb{C}}$ 的仿射中心扩张（衔卷四·第 14 章）。

> [!NOTE] 定义 15.10（仿射 Kac–Moody 代数与手征流 OPE）
> 设 ${\mathfrak{g}}$ 为有限维复单李代数，配归一化不变对称双线性型 $(\cdot \mid \cdot)$（长根满足 $(\theta\mid\theta) = 2$），记对偶 Coxeter 数为 $h^\vee$。选定基 $\{t^a\}$ 与对偶基 $\{t_a\}$（满足 $(t^a\mid t_b) = \delta^a_b$，度规 $\kappa^{ab} \coloneqq (t^a\mid t^b)$，结构常数 $[t^a, t^b] = f^{ab}{}_c t^c$），使伴随 Casimir 算子满足 $\sum_a \operatorname{ad}(t^a)\operatorname{ad}(t_a) = 2h^\vee\,\mathrm{id}_{\mathfrak{g}}$。非扭**仿射 Kac–Moody 代数**（affine Kac–Moody algebra）$\widehat{{\mathfrak{g}}} \coloneqq {\mathfrak{g}} \otimes {\mathbb{C}}[t, t^{-1}] \oplus {\mathbb{C}} K$（记 $J_m^a \coloneqq t^a \otimes t^m$）由以下对易关系定义：
>
> $$
> [J_m^a, J_n^b] = f^{ab}{}_c J_{m+n}^c + m\,\kappa^{ab}\,\delta_{m+n, 0}\,K,
>     \qquad [J_m^a, K] = 0. \tag{15.23}
> $$
>
>   在固定**水平**（level）$K = k \in {\mathbb{C}}$ 的表示（记为 $\widehat{{\mathfrak{g}}}_k$）上，手征流 $J^a(z) \coloneqq \sum_{n \in {\mathbb{Z}}} J_n^a z^{-n-1}$ 的 OPE 等价于
>
> $$
> J^a(z)J^b(w) \sim \frac{k\,\kappa^{ab}}{(z - w)^2} + \frac{f^{ab}{}_c J^c(w)}{z - w}. \tag{15.24}
> $$

WZW 模型的能动量张量并非独立引入，而是由手征流的正规序二次型自然构造，从而将 $\mathrm{Vir}$ 嵌入 $\widehat{{\mathfrak{g}}}_k$ 的完备泛包络代数中。

> [!IMPORTANT] 定理 15.11（Sugawara 构造）
> 设水平 $k \neq -h^\vee$（非临界水平）。在任意最高权 $\widehat{{\mathfrak{g}}}_k$-模（每一向量被 $J_n^a$（$n \gg 0$）湮灭）上，定义**Sugawara 能动量张量**（Sugawara stress tensor）
>
> $$
> T^{\mathrm{Sug}}(z) \coloneqq \frac{1}{2(k + h^\vee)} \sum_{a} :J^a(z)J_a(z):
>     = \sum_{m \in {\mathbb{Z}}} L_m^{\mathrm{Sug}} z^{-m-2}, \tag{15.25}
> $$
>
>   其中模算子取创湮正规序 $L_m^{\mathrm{Sug}} \coloneqq \frac{1}{2(k+h^\vee)} S_m$，而 $S_m \coloneqq \sum_{n \le -1} \sum_a J_n^a J_{a, m-n} + \sum_{n \ge 0}\sum_a J_{a, m-n} J_n^a$。则：
>
> 1. 手征流为共形权 $1$ 的 Virasoro 主场：$[L_m^{\mathrm{Sug}}, J_r^b] = -r J_{m+r}^b$。
> 2. 算子族 $\{L_m^{\mathrm{Sug}}\}$ 生成中心荷为
>
> $$
> c({\mathfrak{g}}, k) = \frac{k\,\dim{\mathfrak{g}}}{k + h^\vee} \tag{15.26}
> $$
>
>     的 Virasoro 代数。
> 3. 若 $\ket{R_\lambda}$ 为最高权 $\lambda$ 的仿射主场态（$J_n^a\ket{R_\lambda} = 0$，$n > 0$），则其共形权为 $h_\lambda = \frac{C_2(\lambda)}{2(k + h^\vee)}$，其中 $C_2(\lambda) = (\lambda \mid \lambda + 2\rho)$ 为 ${\mathfrak{g}}$ 的二次 Casimir 特征值。

**证明.** (1) 先设 $r > 0$ 并计算 $[S_m, J_r^b]$。对 $S_m$ 逐项应用 Leibniz 律与式 (15.23)，中心项的贡献为

$$
\sum_{n \in {\mathbb{Z}}} k n\delta_{n,-r}\sum_a (t^a\mid t^b) J_{a, m-n}
    + \sum_{n \in {\mathbb{Z}}} k(m - n)\delta_{m-n,-r}\sum_a (t_a\mid t^b) J_n^a
    = -2k r J_{m+r}^b.
$$

  剩余非中心李括号项拆为四项之和 $A + B + C + D$：

$$
\begin{aligned}
A &= \sum_{n \le -1} J_n^a [t_a, t^b]_{m-n+r}, &
    B &= \sum_{n \le -1} [t^a, t^b]_{n+r} J_{a, m-n}, \\
    C &= \sum_{n \ge 0} J_{a, m-n}[t^a, t^b]_{n+r}, &
    D &= \sum_{n \ge 0} [t_a, t^b]_{m-n+r} J_n^a
\end{aligned}
$$

  （隐含对 $a$ 求和）。由 $(\cdot\mid\cdot)$ 的不变性，对任意 $x, y \in {\mathfrak{g}}$ 有 $([x, t^b]\mid y) = -(x\mid [y, t^b])$，故 $\sum_a [t^a, t^b]\otimes t_a = -\sum_a t^a \otimes [t_a, t^b]$。在 $B$ 与 $C$ 中令 $n' = n + r$ 并应用该反对称恒等式，立即产生伸缩抵消：

$$
\begin{aligned}
A + B &= -\sum_{n=0}^{r-1} J_n^a [t_a, t^b]_{m+r-n}, \qquad
    C + D = \sum_{n=0}^{r-1} [t_a, t^b]_{m+r-n} J_n^a, \\
    A + B + C + D &= \sum_{n=0}^{r-1} \bigl[[t_a, t^b]_{m+r-n},\, J_n^a\bigr].
\end{aligned}
$$

  在括号内，中心项因子 $\sum_a ([t_a, t^b]\mid t^a) = -\operatorname{Tr}(\operatorname{ad} t^b) = 0$（${\mathfrak{g}}$ 单）；李括号项恰为 $\sum_a [[t_a, t^b], t^a]_{m+r} = -\sum_a \operatorname{ad}(t^a)\operatorname{ad}(t_a)(t^b)_{m+r} = -2h^\vee J_{m+r}^b$。共 $r$ 项相加得 $-2h^\vee r J_{m+r}^b$。合并中心项即得 $[S_m, J_r^b] = -2(k+h^\vee)r J_{m+r}^b$。当 $r \le 0$ 时同理伸缩（求和区间改为 $r \le n \le -1$）得同一公式，除以 $2(k+h^\vee)$ 即证 $[L_m^{\mathrm{Sug}}, J_r^b] = -r J_{m+r}^b$。

  (2) 重复利用 (1) 计算 $[L_m^{\mathrm{Sug}}, S_n]$，通过与上面相同的有限区间重排立得 $[L_m^{\mathrm{Sug}}, L_n^{\mathrm{Sug}}] = (m - n)L_{m+n}^{\mathrm{Sug}} + \alpha(m)\delta_{m+n,0}$；由定理 15.1，$[L_m^{\mathrm{Sug}}, L_n^{\mathrm{Sug}}]$ 的中心项必形如 $\frac{c}{12}(m^3 - m)\delta_{m+n,0}$。取真空态 $\ket{0}$（$J_r^a\ket{0} = 0,\; r \ge 0$），则 $L_2^{\mathrm{Sug}}\ket{0} = 0$ 且 $L_{-2}^{\mathrm{Sug}}\ket{0} = \frac{1}{2(k+h^\vee)}\sum_a J_{-1}^a J_{a,-1}\ket{0}$。因而

$$
\begin{aligned}
\frac{c}{2}\ket{0} &= L_2^{\mathrm{Sug}} L_{-2}^{\mathrm{Sug}}\ket{0}
    = \frac{1}{2(k + h^\vee)} \sum_a \bigl([L_2^{\mathrm{Sug}}, J_{-1}^a] J_{a,-1} + J_{-1}^a[L_2^{\mathrm{Sug}}, J_{a,-1}]\bigr)\ket{0} \\
    &= \frac{1}{2(k + h^\vee)} \sum_a J_1^a J_{a,-1}\ket{0}
    = \frac{1}{2(k + h^\vee)} \sum_a k\,(t^a\mid t_a)\ket{0}
    = \frac{k\,\dim{\mathfrak{g}}}{2(k + h^\vee)}\ket{0},
\end{aligned}
$$

  于是 $c({\mathfrak{g}}, k) = \frac{k\,\dim{\mathfrak{g}}}{k+h^\vee}$。

  (3) 在仿射主场态 $\ket{R_\lambda}$ 上，所有 $n > 0$ 的项均湮灭 $\ket{R_\lambda}$，仅剩零模 $n = 0$ 贡献：$L_0^{\mathrm{Sug}}\ket{R_\lambda} = \frac{1}{2(k+h^\vee)}\sum_a J_0^a J_{a,0}\ket{R_\lambda} = \frac{C_2(\lambda)}{2(k+h^\vee)}\ket{R_\lambda}$。 $\blacksquare$

### 15.4.1 Knizhnik–Zamolodchikov（KZ）方程与辫群单值表示

在 WZW 模型中，由于 $L_{-1}^{\mathrm{Sug}} = \frac{1}{k+h^\vee}\sum_a J_{-1}^a J_{a,0}$ 作用于仿射主场 $\Phi_i$ 时（其余正模项湮灭），每个仿射主场均自动满足一级奇异向量关系 $\bigl(L_{-1}^{\mathrm{Sug}} - \frac{1}{k+h^\vee}\sum_a J_{-1}^a t_a^{(i)}\bigr)\ket{\Phi_i} = 0$。将其代入仿射 Ward 恒等式即导出著名的 KZ 平坦联络系统。

> [!IMPORTANT] 定理 15.12（Knizhnik–Zamolodchikov 方程与平坦性）
> 设 $\Phi_1(z_1), \dots, \Phi_n(z_n)$ 为水平 $k \neq -h^\vee$ 的 WZW 仿射主场，分别按 ${\mathfrak{g}}$-表示 $R_1, \dots, R_n$ 变换。记分裂 Casimir 算子 $\Omega_{ij} \coloneqq \sum_a t^{a,(i)} \otimes t_a^{(j)} \in \operatorname{End}(R_1 \otimes \cdots \otimes R_n)$（作用于第 $i, j$ 因子）。则 $n$ 点手征共形块 $\Psi(z_1, \dots, z_n) \in (R_1 \otimes \cdots \otimes R_n)^{\mathfrak{g}}$ 满足 **Knizhnik–Zamolodchikov（KZ）方程**：
>
> $$
> \left(\frac{\partial}{\partial z_i} - \frac{1}{k + h^\vee}\sum_{j \neq i}\frac{\Omega_{ij}}{z_i - z_j}\right)\Psi(z_1, \dots, z_n) = 0,
>     \qquad i = 1, \dots, n. \tag{15.27}
> $$
>
>   在构型空间 $\operatorname{Conf}_n({\mathbb{C}}) \coloneqq \{(z_1, \dots, z_n) \in {\mathbb{C}}^n : z_i \neq z_j\}$ 上，KZ 联络 $1$-形式 $\mathcal{A} \coloneqq \kappa^{-1}\sum_{1 \le i < j \le n} \Omega_{ij}\,\mathrm{d}\ln(z_i - z_j)$（$\kappa \coloneqq k + h^\vee$）严格平坦：$\mathrm{d}\mathcal{A} - \mathcal{A}\wedge\mathcal{A} = 0$。

**证明.** 由一级退耦条件与流 Ward 恒等式 $\langle J^a(z)\Phi_1(z_1)\cdots \Phi_n(z_n)\rangle = \sum_{j=1}^n \frac{t^{a,(j)}}{z - z_j}\Psi$，对 $z$ 绕 $z_i$ 提取 $(z - z_i)^{-1}$ 留数即得 $J_{-1}^{a,(i)}\Psi = -\sum_{j \neq i}\frac{t^{a,(j)}}{z_j - z_i}\Psi = \sum_{j \neq i}\frac{t^{a,(j)}}{z_i - z_j}\Psi$，结合 $L_{-1}\Phi_i = \partial_{z_i}\Phi_i$ 即得式 (15.27)。

  检验联络平坦性：显然 $\mathrm{d}\mathcal{A} = 0$。记 $\omega_{ij} \coloneqq \mathrm{d}\ln(z_i - z_j)$，展开

$$
\kappa^2\,\mathcal{A}\wedge\mathcal{A}
    = \sum_{i < j,\; p < q} [\Omega_{ij}, \Omega_{pq}]\,\omega_{ij}\wedge\omega_{pq}.
$$

  若 $\{i, j\} \cap \{p, q\} = \emptyset$，则 $[\Omega_{ij}, \Omega_{pq}] = 0$；对任意互异三指标 $\{i, j, k\}$，因 $\Omega$ 为 ${\mathfrak{g}}$-不变张量，它在对角作用 $t^{(i)} + t^{(j)} + t^{(k)}$ 下对易，从而满足**无穷小辫关系** $[\Omega_{ij}, \Omega_{ik} + \Omega_{jk}] = 0$。由此该三元组对 $\kappa^2\,\mathcal{A}\wedge\mathcal{A}$ 的总贡献可化简为

$$
[\Omega_{ij}, \Omega_{jk}]\bigl(\omega_{ij}\wedge\omega_{jk} + \omega_{jk}\wedge\omega_{ki} + \omega_{ki}\wedge\omega_{ij}\bigr) = 0,
$$

  其中圆括号恒为零来自 Arnold 恒等式 $\frac{1}{z_{ij}z_{jk}} + \frac{1}{z_{jk}z_{ki}} + \frac{1}{z_{ki}z_{ij}} = 0$。故 $\mathcal{A}\wedge\mathcal{A} = 0$，KZ 联络严格平坦。 $\blacksquare$

由于平坦联络的平行移动仅依赖路径同伦类，KZ 方程的解空间天然承载基本群 $\pi_1(\operatorname{Conf}_n({\mathbb{C}}) / S_n) = B_n$（Artin 辫群）的**单值表示**（monodromy representation）。**Drinfeld–Kohno 定理**断言：该单值表示等价于卷四·第 15 章量子群 $U_q({\mathfrak{g}})$ 在参数 $q = \exp\!\bigl(\frac{i\pi}{k + h^\vee}\bigr)$ 处的普适 $R$-矩阵辫表示；当 $k \in {\mathbb{Z}}_{\ge 0}$ 为正整数水平时，它进一步与第 18 章三维 Chern–Simons 拓扑场论在带孔曲面上的共形块丛严格吻合（并退化为第 3 章 Gaudin 可积模型）。

## 15.5 顶点算子代数（VOA）公理化与模张量范畴

上述手征场论、OPE 与模变换的严格代数公理化，正是**顶点算子代数**（vertex operator algebra，简称 VOA）。这一框架通过形式分布微积分彻底摒弃复分析收敛域的含混之处。

### 15.5.1 形式分布微积分、VOA 公理与 Dong 引理

设 $U$ 为复向量空间。称双边形式级数 $a(z) = \sum_{n \in {\mathbb{Z}}} a_{(n)} z^{-n-1} \in U[[z, z^{-1}]]$ 为 $U$-值**形式分布**（formal distribution），记留数 $\operatorname{Res}_z a(z)\,\mathrm{d} z \coloneqq a_{(0)}$（即 $z^{-1}$ 系数）。对 $U = \operatorname{End} V$，若对每个 $v \in V$ 存在 $N(v)$ 使 $a_{(n)} v = 0$（$\forall n \ge N(v)$），即 $a(z)v \in V((z))$，称 $a(z)$ 为**量子场**（quantum field）。

定义二元**形式 $\delta$-函数**

$$
\delta(z, w) \coloneqq \sum_{n \in {\mathbb{Z}}} z^{-n-1} w^n = i_{z,w}\frac{1}{z - w} - i_{w,z}\frac{1}{z - w},
$$

其中 $i_{z,w}\frac{1}{z-w} = \sum_{n \ge 0} z^{-n-1}w^n$（$|z| > |w|$ 域展开）、$i_{w,z}\frac{1}{z-w} = -\sum_{n < 0} z^{-n-1}w^n$（$|w| > |z|$ 域展开）。易验证 $(z - w)\delta(z, w) = 0$、$\frac{1}{k!}\partial_w^k\delta(z, w) = i_{z,w}(z-w)^{-k-1} - i_{w,z}(z-w)^{-k-1}$、$\operatorname{Res}_z a(z)\delta(z, w)\,\mathrm{d} z = a(w)$，且对任意满足 $(z - w)^N a(z, w) = 0$ 的**局域形式分布**（local formal distribution），成立唯一**分解定理**：

$$
a(z, w) = \sum_{j=0}^{N-1} c_j(w)\,\frac{\partial_w^j\delta(z, w)}{j!}, \qquad
  c_j(w) = \operatorname{Res}_z (z - w)^j a(z, w)\,\mathrm{d} z. \tag{15.28}
$$

对任意量子场 $a(z), b(z)$，按创建部 $a(z)_+ \coloneqq \sum_{n < 0} a_{(n)} z^{-n-1}$ 与湮灭部 $a(z)_- \coloneqq \sum_{n \ge 0} a_{(n)} z^{-n-1}$ 定义**正规序乘积** $:a(z)b(z): \coloneqq a(z)_+ b(z) + b(z) a(z)_-$（由 $a(z)_- v$ 为有限 Laurent 多项式知 $:a(z)b(z):$ 仍是量子场），并利用形式 Cauchy 公式对一切 $n \in {\mathbb{Z}}$ 统一定义量子场的**$n$ 次乘积**：

$$
a(w)_{(n)} b(w) \coloneqq \operatorname{Res}_z\Bigl(a(z)b(w)\,i_{z,w}(z - w)^n - b(w)a(z)\,i_{w,z}(z - w)^n\Bigr)\mathrm{d} z. \tag{15.29}
$$

当 $n = -1$ 时即回归 $a(w)_{(-1)}b(w) = :a(w)b(w):$；当 $n = -k - 1$（$k \ge 0$）时给出 $\frac{1}{k!}:(\partial_w^k a(w))b(w):$。

> [!NOTE] 定义 15.13（顶点代数与顶点算子代数（VOA））
> 一个**顶点代数**（vertex algebra）是由四元组 $(V, \ket{0}, T, Y)$ 构成的代数结构：向量空间 $V$（态空间）、非零**真空向量** $\ket{0} \in V$、平移算子 $T \in \operatorname{End} V$，以及线性**态–场对应** $Y : V \to (\operatorname{End} V)[[z, z^{-1}]]$，$a \mapsto Y(a, z) = \sum_{n \in {\mathbb{Z}}} a_{(n)} z^{-n-1}$（量子场），满足：
>
> 1. **真空公理**：$Y(\ket{0}, z) = \mathrm{id}_V$，$T\ket{0} = 0$，且对任意 $a \in V$ 有 $Y(a, z)\ket{0} \in V[[z]]$ 及 $Y(a, 0)\ket{0} = a$（即 $a_{(-1)}\ket{0} = a$、$a_{(n)}\ket{0} = 0$，$\forall n \ge 0$）；
> 2. **平移协变性**：$[T, Y(a, z)] = \partial_z Y(a, z)$（等价于 $[T, a_{(n)}] = -n a_{(n-1)}$）；
> 3. **局域性**：对任意 $a, b \in V$ 存在非负整数 $N_{ab}$ 使
>
> $$
> (z - w)^{N_{ab}} \bigl[Y(a, z),\, Y(b, w)\bigr] = 0. \tag{15.30}
> $$
>
>   若 $V$ 还装备一个**共形向量**（conformal vector）$\omega \in V$，使 $Y(\omega, z) = \sum_{n \in {\mathbb{Z}}} L_n z^{-n-2}$ 生成中心荷为 $c$ 的 Virasoro 代数，满足 $L_{-1} = T$，且 $L_0$ 在 $V$ 上对角化给出 ${\mathbb{Z}}$-分次 $V = \bigoplus_{n \in {\mathbb{Z}}} V_n$（$\dim V_n < \infty$ 且 $V_n = 0$ 对 $n \ll 0$），则称 $(V, \ket{0}, T, Y, \omega)$ 为**顶点算子代数**（VOA）。

构造非交换顶点代数的关键障碍在于：局域场族经 $n$ 次乘积（特别地，正规序乘积）生成的复合场是否仍保持互相局域。Dong 引理彻底解决了这一封闭性问题。

> [!IMPORTANT] 引理 15.14（Bakalov 公式与 Dong 引理）
> 1. 若量子场 $a(z), b(z)$ 满足 $(z - w)^N a(z)b(w) = (z - w)^N b(w)a(z) \eqqcolon F(z, w)$，则对任意整数 $k \ge 0$ 成立 **Bakalov 公式**：
>
> $$
> a(w)_{(N - k - 1)} b(w) = \frac{1}{k!}\,\bigl(\partial_z^k F(z, w)\bigr)\big|_{z = w}. \tag{15.31}
> $$
> 2. **Dong 引理**：若量子场 $a(z), b(z), c(z)$ 两两互相局域，则对一切 $n \in {\mathbb{Z}}$，$a(z)_{(n)}b(z)$ 与 $c(z)$ 亦互相局域。

**证明.** (1) 利用 $\frac{1}{k!}\partial_w^k\delta(z, w) = i_{z,w}(z-w)^{-k-1} - i_{w,z}(z-w)^{-k-1}$，将 $F(z, w)$ 代入式 (15.29)（取指标 $N - k - 1$）得

$$
\begin{aligned}
a(w)_{(N-k-1)}b(w)
    &= \operatorname{Res}_z F(z, w)\,\frac{\partial_w^k\delta(z, w)}{k!}\,\mathrm{d} z \\
    &= \operatorname{Res}_z F(z, w)\,\frac{(-\partial_z)^k\delta(z, w)}{k!}\,\mathrm{d} z
    = \frac{1}{k!}\bigl(\partial_z^k F(z, w)\bigr)\big|_{z = w}
\end{aligned}
$$

  （因 $F(z, w)v \in V[[z, w]][z^{-1}, w^{-1}]$，在 $z = w$ 处求导赋值合法）。

  (2) 取足够大的正整数 $N$ 使三对场 $(a, b), (a, c), (b, c)$ 均以指数 $N$ 满足局域性，且 $k \coloneqq N - 1 - n \ge 0$。令 $M \coloneqq 2N + k$。由式 (15.31) 与 Leibniz 律展开：

$$
\begin{aligned}
&(z_2 - z_3)^{2N+k}\bigl(a(z_2)_{(N-k-1)}b(z_2)\bigr)c(z_3) \\
    &\quad= (z_2 - z_3)^{2N+k} \sum_{i=0}^k \binom{N}{i}
      \left.(z_1 - z_2)^{N-i}\frac{\partial_{z_1}^{k-i}a(z_1)}{(k-i)!}\,b(z_2)c(z_3)\right|_{z_1 = z_2} \\
    &\quad= \sum_{i=0}^k \binom{N}{i}
      \left.(z_2 - z_3)^N (z_1 - z_3)^{N+k}(z_1 - z_2)^{N-i}\frac{\partial_{z_1}^{k-i}a(z_1)}{(k-i)!}\,b(z_2)c(z_3)\right|_{z_1 = z_2}.
\end{aligned}
$$

  在最后一行中，$(z_2 - z_3)^N$ 允许先将 $c(z_3)$ 越过 $b(z_2)$ 移至其左侧；再对 $(z_1 - z_3)^N a(z_1)c(z_3) = (z_1 - z_3)^N c(z_3)a(z_1)$ 求导 $(k-i)$ 次并乘以 $(z_1 - z_3)^{k-i}$ 易知 $\partial_{z_1}^{k-i}a(z_1)$ 与 $c(z_3)$ 以指数 $N + k - i \le N + k$ 局域，故 $(z_1 - z_3)^{N+k}$ 允许继续把 $c(z_3)$ 越过 $\partial_{z_1}^{k-i}a(z_1)$ 移至最左侧。回代 $z_1 = z_2$ 即得 $(z_2 - z_3)^{2N+k} c(z_3)\bigl(a(z_2)_{(N-k-1)}b(z_2)\bigr)$，证毕。 $\blacksquare$

### 15.5.2 Borcherds 恒等式、典型 VOA 与模张量范畴

由 Dong 引理与态–场对应唯一性可证**$n$ 次乘积恒等式** $Y(a_{(n)}b, w) = Y(a, w)_{(n)}Y(b, w)$，由此立即导出等价于 VOA 全部公理的 Borcherds（又称 Jacobi）主恒等式。

> [!IMPORTANT] 定理 15.15（Borcherds / Jacobi 恒等式）
> 在任意顶点代数 $V$ 中，对所有 $a, b \in V$ 与 $n \in {\mathbb{Z}}$，成立形式分布型 **Borcherds 恒等式**：
>
> $$
> Y(a, z)Y(b, w)\,i_{z,w}(z - w)^n - Y(b, w)Y(a, z)\,i_{w,z}(z - w)^n
>     = \sum_{j \ge 0} Y(a_{(n+j)}b, w)\,\frac{\partial_w^j\delta(z, w)}{j!}. \tag{15.32}
> $$
>
>   提取两端 $z^{-m-1}w^{-k-1}$ 系数，等价于任意 $m, n, k \in {\mathbb{Z}}$ 的模算子 **Jacobi 恒等式**：
>
> $$
> \sum_{j \ge 0}\binom{m}{j}(a_{(n+j)}b)_{(m+k-j)}
>     = \sum_{j \ge 0}(-1)^j\binom{n}{j}\bigl(a_{(m+n-j)}b_{(k+j)} - (-1)^n b_{(n+k-j)}a_{(m+j)}\bigr). \tag{15.33}
> $$

**证明.** 令 $D(z, w)$ 表示式 (15.32) 左端。因 $(z - w)^N Y(a, z)Y(b, w) = (z - w)^N Y(b, w)Y(a, z)$，对充分大的 $M \ge N - n$ 有 $(z - w)^M D(z, w) = 0$，即 $D(z, w)$ 是局域形式分布。由分解定理 (15.28)，$D(z, w) = \sum_{j \ge 0} c_j(w)\frac{\partial_w^j\delta(z, w)}{j!}$，其系数为

$$
\begin{aligned}
c_j(w) &= \operatorname{Res}_z (z - w)^j D(z, w)\,\mathrm{d} z \\
    &= \operatorname{Res}_z\Bigl(Y(a, z)Y(b, w)\,i_{z,w}(z - w)^{n+j} - Y(b, w)Y(a, z)\,i_{w,z}(z - w)^{n+j}\Bigr)\mathrm{d} z \\
    &= Y(a, w)_{(n+j)}Y(b, w) = Y(a_{(n+j)}b, w),
\end{aligned}
$$

  即证式 (15.32)。两端同乘 $z^m w^k$ 对 $z, w$ 取留数，利用二项展开即得式 (15.33)。 $\blacksquare$

特别地，在式 (15.33) 中取 $n = 0$ 给出**对易公式** $[a_{(m)}, b_{(k)}] = \sum_{j \ge 0}\binom{m}{j}(a_{(j)}b)_{(m+k-j)}$；取 $m = 0$ 给出**迭代公式** $(a_{(n)}b)_{(k)} = \sum_{j \ge 0}(-1)^j\binom{n}{j}\bigl(a_{(n-j)}b_{(k+j)} - (-1)^n b_{(n+k-j)}a_{(j)}\bigr)$。

#### 例 15.16（自由玻色、格点 VOA 与 Moonshine 模 $V^\natural$）

  (1) **Heisenberg（自由玻色）VOA** $M(1)$：设海森堡代数 $[a_{(m)}, a_{(n)}] = m\delta_{m,-n}$ 作用在多项式 Fock 空间 $M(1) = {\mathbb{C}}[x_1, x_2, \dots]$ 上（$a_{(-n)} = n x_n$，$a_{(n)} = \partial_{x_n}$，$n > 0$，$a_{(0)} = 0$）。生成场 $a(z) = \sum a_{(n)} z^{-n-1}$ 满足 $[a(z), a(w)] = \partial_w\delta(z, w)$，故 $(z - w)^2[a(z), a(w)] = 0$；取共形向量 $\omega = \frac{1}{2}a_{(-1)}^2\ket{0}$ 即得 $c = 1$ 的 VOA。

  (2) **偶格点 VOA** $V_L$：设 $L \subset {\mathfrak{h}} \cong {\mathbb{R}}^r$ 为秩 $r$ 正定偶格（$(\alpha\mid\alpha) \in 2{\mathbb{Z}}$）。在 Fock 空间 $M_{\mathfrak{h}}(1)$ 与扭曲群代数 ${\mathbb{C}}_\varepsilon[L]$（由 $2$-上循环 $\varepsilon : L \times L \to \{\pm 1\}$ 满足 $\varepsilon(\alpha, \beta)\varepsilon(\beta, \alpha)^{-1} = (-1)^{(\alpha\mid\beta)}$ 修正）的张量积 $V_L \coloneqq M_{\mathfrak{h}}(1)\otimes {\mathbb{C}}_\varepsilon[L]$ 上，顶点算符 $\Gamma_\alpha(z) = :e^{\int \alpha(z)}: \otimes e^\alpha z^{\alpha_{(0)}}$ 构成中心荷 $c = r$ 的 VOA。当 $L = E_8$ 根格时（偶幺模格，$r = 8$），$V_{E_8}$ 仅具唯一的不可约模（自身），其分级特征标 $\operatorname{Tr}_{V_{E_8}} q^{L_0 - 8/24} = \Theta_{E_8}(\tau)/\eta(\tau)^8 = j(\tau)^{1/3}$。

  (3) **Moonshine 模 VOA** $V^\natural$：取 $24$ 维 Leech 偶幺模格 $\Lambda$（无长度平方为 $2$ 的向量），对 $V_\Lambda$ 施以格点反演 $\theta : \alpha \mapsto -\alpha$ 的 ${\mathbb{Z}}_2$-轨形构造，得中心荷 $c = 24$、权一空间 $\dim V^\natural_1 = 0$ 的自对偶全纯 VOA $V^\natural$。其自同构群恰为最大散在有限单群——魔群 $\operatorname{Aut}(V^\natural) = \mathbb{M}$，且特征标严格等于模不变量 $J(\tau) = j(\tau) - 744 = q^{-1} + 196884 q + 21493760 q^2 + \cdots$，将 $196884 = 1 + 196883$ 提升为魔群分次表示的严格结构定理。

研究 VOA 正能表示 $M = \bigoplus_{j \ge 0} M_{h+j}$ 的核心代数不变量是捕捉顶层空间 $M_h$ 上零模作用的 Zhu 代数，它进一步与模张量范畴结构贯通。

> [!IMPORTANT] 定理 15.17（Zhu 代数对应与 Huang–Lepowsky–Zhang 模张量范畴定理）
> 设 $V = \bigoplus_{n \ge 0} V_n$ 为 CFT 型（$V_0 = {\mathbb{C}}\ket{0}$）顶点算子代数，对权为 $\Delta_a$ 的齐次向量 $a \in V$ 与任意 $b \in V$ 定义双线性乘积与理想
>
> $$
> a * b \coloneqq \sum_{j \ge 0}\binom{\Delta_a}{j} a_{(j-1)} b, \qquad
>     J(V) \coloneqq \bigl((T + L_0)V\bigr) * V.
> $$
>
>
> 1. **Zhu 定理**：$J(V)$ 是 $(V, *)$ 的双边理想，商空间 $A(V) \coloneqq V / J(V)$ 构成以 $[\ket{0}]$ 为单位元的结合代数，称为 **Zhu 代数**（Zhu algebra）；对应 $M \mapsto M_{\mathrm{top}}$ 诱导不可约正能 $V$-模等价类与不可约 $A(V)$-模等价类之间的双射。
> 2. **模张量范畴定理（Huang–Lepowsky–Zhang / Huang）**：若单 VOA $V$ 是有理的（所有可容许模完全可约）、$C_2$-余有限的（$\dim V / \operatorname{span}\{a_{(-2)}b\} < \infty$）且自反步（$V \cong V'$），则 $V$-模范畴 $\operatorname{Rep}(V)$ 构成一个**模张量范畴**（modular tensor category，简称 MTC）：张量积由对数交织算符定义，辫同构来自关联函数沿 $\operatorname{Conf}_2({\mathbb{C}})$ 的解析延拓单值，扭转自同构为 $\theta_M = e^{2\pi i L_0}$，且范畴 $S$-矩阵与字符模 $S$-矩阵严格一致。

上述二维共形场论、VOA 表示论、量子群与三维拓扑场论之间的结构映射可汇总为如下交换图示：

```mermaid
flowchart LR
    n0_0["有理  C_2-余有限 VOA  V"]
    n0_1["有限维半单代数  A(V)"]
    n1_0["Rep(V) （MTC）"]
    n1_1["融合环  (N_ij^k,  S,  T)"]
    n2_0["Rep_q(\mathfrakg) 与三维 CS TQFT"]
    n0_0 -->|"Zhu 函子"| n0_1
    n0_0 -->|"模范畴"| n1_0
    n0_1 -->|"顶层双射"| n1_1
    n1_0 -->|"特征标/Verlinde"| n1_1
    n1_0 -->|"WZW: Drinfeld--Kohno"| n2_0
    n2_0 -.->|"Reshetikhin--Turaev"| n1_1
```

### Virasoro Kac 行列式、奇异向量与 Ising 融合规则符号核验

以下 Python（SymPy/NumPy）代码实现三项严格验算：(1) 由 Virasoro 对易关系 (15.2) 精确构造 $N = 1, 2, 3$ 级 Gram 矩阵，符号核验 Kac 行列式因式分解 (15.12)；(2) 定位临界 Ising 自旋场 $(c = 1/2, h = 1/16)$ 的二级奇异向量并检验 $L_1\ket{\chi_2} = L_2\ket{\chi_2} = 0$；(3) 验证 Ising $3 \times 3$ 模 $S, T$ 矩阵的 $\mathrm{SL}_2({\mathbb{Z}})$ 关系与 Verlinde 融合系数。

```python
import numpy as np
import sympy as sp

c, h, t = sp.symbols("c h t")

def apply_L(m, state):
    """Apply Virasoro mode L_m to a linear combination of PBW states."""
    out = {}
    def add(k, v):
        if v != 0:
            out[k] = sp.expand(out.get(k, 0) + v)
            if out[k] == 0:
                del out[k]
    for mon, coeff in state.items():
        if not mon:
            if m == 0:
                add((), coeff * h)
            elif m < 0:
                add((-m,), coeff)
            continue
        first, rest = mon[0], mon[1:]
        if m <= -first:
            add((-m,) + mon, coeff)
        else:
            for k, v in apply_L(m, {rest: coeff}).items():
                for kk, vv in apply_L(-first, {k: v}).items():
                    add(kk, vv)
            if m + first != 0:
                for k, v in apply_L(m - first, {rest: coeff * (m + first)}).items():
                    add(k, v)
            if m == first:
                add(rest, coeff * c * (m ** 3 - m) / 12)
    return out

def inner(b1, b2):
    st = {b2: sp.Integer(1)}
    for idx in b1:
        st = apply_L(idx, st)
    return sp.expand(st.get((), sp.Integer(0)))

def partitions(n, max_v=None):
    max_v = n if max_v is None else max_v
    if n == 0:
        return [()]
    return [(k,) + p for k in range(min(n, max_v), 0, -1)
            for p in partitions(n - k, k)]

# 1. Verify Kac determinant factorization at levels N = 1, 2, 3
c_t = 13 - 6 * (t + 1 / t)
h_rs = lambda r, s: ((r * t - s) ** 2 - (t - 1) ** 2) / (4 * t)
expected_K = {1: 2, 2: 32, 3: 2304}
for N in (1, 2, 3):
    basis = partitions(N)
    G = sp.Matrix([[inner(b1, b2) for b2 in basis] for b1 in basis])
    detG = sp.factor(G.det())
    p_cnt = {k: len(partitions(k)) for k in range(N + 1)}
    prod = sp.Integer(1)
    for r in range(1, N + 1):
        for s in range(1, N // r + 1):
            prod *= (h - h_rs(r, s)) ** p_cnt[N - r * s]
    ratio = sp.simplify(detG.subs(c, c_t) / prod)
    assert ratio == expected_K[N]
    print(f"Level N={N}: K_N={ratio}, det G = {detG}")

# 2. Level-2 singular vector for Ising spin (c=1/2, h=1/16)
G2 = sp.Matrix([[inner(b1, b2) for b2 in partitions(2)]
                for b1 in partitions(2)])
G2_ising = G2.subs({c: sp.Rational(1, 2), h: sp.Rational(1, 16)})
null_vecs = G2_ising.nullspace()
assert len(null_vecs) == 1
nv = null_vecs[0] / null_vecs[0][0]
assert nv == sp.Matrix([1, sp.Rational(-4, 3)])
chi2 = {(2,): sp.Integer(1), (1, 1): sp.Rational(-4, 3)}
for m in (1, 2):
    res = {k: v.subs({c: sp.Rational(1, 2), h: sp.Rational(1, 16)})
           for k, v in apply_L(m, chi2).items()}
    assert all(v == 0 for v in res.values())
print("Ising level-2 singular vector: (L_{-2} - 4/3 L_{-1}^2)|1/16> verified")

# 3. Ising modular S, T matrices and Verlinde fusion rules
S = 0.5 * np.array([
    [1.0, 1.0, np.sqrt(2.0)],
    [1.0, 1.0, -np.sqrt(2.0)],
    [np.sqrt(2.0), -np.sqrt(2.0), 0.0],
])
hs = np.array([0.0, 0.5, 1.0 / 16.0])
T = np.diag(np.exp(2j * np.pi * (hs - 0.5 / 24.0)))
assert np.allclose(S @ S, np.eye(3), atol=1e-14)
assert np.allclose(np.linalg.matrix_power(S @ T, 3), np.eye(3), atol=1e-14)
N_fus = np.rint(np.einsum("il,jl,kl,l->ijk", S, S, S, 1.0 / S[0])).astype(int)
assert np.array_equal(N_fus[2, 2], [1, 1, 0])  # sigma x sigma = 1 + eps
assert np.array_equal(N_fus[1, 1], [1, 0, 0])  # eps x eps = 1
assert np.array_equal(N_fus[2, 1], [0, 0, 1])  # sigma x eps = sigma
print("Ising S^2=I, (ST)^3=I and Verlinde fusion ring verified")
```

> [!NOTE] 多维视角贯通：临界现象、量子可积性、辫范畴与拓扑场论
> 将二维 CFT 与 VOA 置于数学物理全图谱中，可见四重深层交汇：
>   (1) **统计力学重整化群固定点**（衔接第 12 章与第 3 章）：二维临界格点模型（Ising、Potts、六顶点与 Heisenberg 自旋链）在连续极限下流向共形固定点，其普适临界指数与有限尺度 Casimir 振幅 $-\frac{\pi c}{6L}$ 分别锁定于 Kac 表权值与 Virasoro 中心荷；
>   (2) **无限维李代数与量子群**（衔接卷四·第 14–15 章）：仿射 Kac–Moody 代数经 Sugawara 嵌入与 GKO 陪集构造给出幺正最小模型与 WZW 理论，而 KZ 平坦联络的单值表示经 Drinfeld–Kohno 定理严格等价于量子群 $U_q({\mathfrak{g}})$ 的 $R$-矩阵表示；
>   (3) **模张量范畴与三维拓扑场论**（衔接卷一·第 12 章与第 18 章）：有理 $C_2$-余有限 VOA 的模范畴构成模张量范畴，使得二维手征 WZW 共形块与三维 Chern–Simons 规范理论的体–边对应成为同一 MTC 数据的两个投影；
>   (4) **数论与模形式**（衔接卷六）：环面特征标的 $\mathrm{SL}_2({\mathbb{Z}})$ 模不变性、偶幺模格 VOA 与魔群 Moonshine 模 $V^\natural$ 将有限单群、模函数 $j(\tau)$ 与量子场论配分函数编织在同一代数结构之中。

## 本章习题

1. **15.1** **[基础]**  设 $\phi_i(z)$ 为共形权 $h_i$ 的全纯准主场。利用全局 Möbius 生成元 $L_{-1}, L_0, L_1$ 对应的共形 Ward 恒等式（平移、伸缩与特殊共形不变性），严格证明二点函数与三点函数的坐标依赖被唯一锁定为

$$
\langle\phi_1(z_1)\phi_2(z_2)\rangle = \frac{\delta_{h_1, h_2}\,d_{12}}{z_{12}^{2h_1}}, \qquad
    \langle\phi_1(z_1)\phi_2(z_2)\phi_3(z_3)\rangle = \frac{C_{123}}{z_{12}^{h_1+h_2-h_3} z_{23}^{h_2+h_3-h_1} z_{13}^{h_1+h_3-h_2}},
$$

  其中 $z_{ij} \coloneqq z_i - z_j$，并说明四点函数为何仅能约化为 Möbius 不变量交比 $\eta = \frac{z_{12}z_{34}}{z_{13}z_{24}}$ 的待定函数。
2. **15.2** **[基础]**  对仿射代数 $\widehat{{\mathfrak{su}}}(2)_k$（$\dim{\mathfrak{su}}(2) = 3$，$h^\vee = 2$，自旋 $j \in \{0, \frac{1}{2}, \dots, \frac{k}{2}\}$ 表示的归一化 Casimir 特征值 $C_2(j) = 2j(j+1)$），显式核验 Sugawara 中心荷 $c(k) = \frac{3k}{k+2}$ 与主场共形权 $h_j = \frac{j(j+1)}{k+2}$；验证 $k = 1$ 时 $c = 1$、$h_{1/2} = \frac{1}{4}$；进一步计算 GKO 对角陪集 $\widehat{{\mathfrak{su}}}(2)_k \oplus \widehat{{\mathfrak{su}}}(2)_1 / \widehat{{\mathfrak{su}}}(2)_{k+1}$ 的中心荷 $c_{\mathrm{coset}}(k) \coloneqq c(k) + c(1) - c(k+1)$，证明它恰给出幺正最小模型中心荷 $c_m = 1 - \frac{6}{m(m+1)}$（$m = k + 2$）。
3. **15.3** **[进阶]**  对任意 $(c, h)$，完整计算 $2$ 级 Virasoro Gram 矩阵 $G^{(2)}(c, h)$ 与行列式 $\det G^{(2)}(c, h)$；取 $c = \frac{1}{2}$，求出存在 $1$ 级或 $2$ 级奇异向量的全部 $h$ 值 $h \in \{0, \frac{1}{2}, \frac{1}{16}\}$，显式写出 $h = \frac{1}{2}$ 与 $h = \frac{1}{16}$ 的 $2$ 级奇异向量并逐一核验其被 $L_1, L_2$ 湮灭；再由命题 15.7 验证 $f_\pm(\eta) = \sqrt{1 \pm \sqrt{1 - \eta}}$ 精确满足临界 Ising 四点超几何方程。
4. **15.4** **[进阶]**  设量子场 $a(z), b(z), c(z)$ 两两满足同阶局域性 $(z - w)^N[u(z), v(w)] = 0$（$N \in {\mathbb{Z}}_{\ge 1}$）。运用形式分布的正则序乘积公式 (15.29)（$n = -1$）、Bakalov 公式与 Dong 引理证明：正规序乘积 $:a(z)b(z):$ 与 $c(z)$ 亦满足局域性，且显式导出一般情形的指数上界 $M = 3N$；进一步证明，若 $[a(z), b(w)]$ 为标量中心分布（例如自由玻色或自由费米子流），该局域指数上界可严格压缩至 $M = 2N$。
5. **15.5** **[挑战]**  对二维临界 Ising 模型（$c = \frac{1}{2}$），利用 Dedekind $\eta$-函数与 Jacobi $\theta$-函数 $\theta_2(\tau) = \sum_{n \in {\mathbb{Z}}} e^{i\pi\tau(n+1/2)^2}$、$\theta_3(\tau) = \sum_{n \in {\mathbb{Z}}} e^{i\pi\tau n^2}$、$\theta_4(\tau) = \sum_{n \in {\mathbb{Z}}} (-1)^n e^{i\pi\tau n^2}$，结合无穷乘积恒等式写出三个特征标 $\chi_0(\tau) = \frac{1}{2}\bigl(\sqrt{\theta_3/\eta} + \sqrt{\theta_4/\eta}\bigr)$、$\chi_{1/2}(\tau) = \frac{1}{2}\bigl(\sqrt{\theta_3/\eta} - \sqrt{\theta_4/\eta}\bigr)$、$\chi_{1/16}(\tau) = \sqrt{\theta_2/(2\eta)}$；显式推导三者在 $T : \tau \mapsto \tau + 1$ 与 $S : \tau \mapsto -1/\tau$ 下的线性变换矩阵 $T_{\mathrm{Ising}}, S_{\mathrm{Ising}}$，进而严格证明对角环面配分函数 $Z_{\mathrm{Ising}}(\tau, \bar\tau) = |\chi_0|^2 + |\chi_{1/2}|^2 + |\chi_{1/16}|^2$ 严格 $\mathrm{SL}_2({\mathbb{Z}})$-不变。
6. **15.6** **[编程]**  编写自包含 Python（NumPy）程序，对任意整数 $m \ge 3$ 的幺正最小模型 $\mathcal{M}(m+1, m)$ 自动生成去重 Kac 表主场的共形权 $h_{r,s}^{(m)}$、精确模 $S$-矩阵（式 (15.19)）与对角 $T$-矩阵；对 $m = 3, 4, 5, 6$ 全面检验 $S = S^T$、$S^2 = I$、$(ST)^3 = I$，验证通过 Verlinde 公式 (15.21) 生成的全部融合系数 $N_{ij}^k$ 皆为非负整数且满足结合律 $N_i N_j = \sum_k N_{ij}^k N_k$，并输出三临界 Ising（$m = 4$）与 $m = 5$ 最小模型的关键融合规则。
