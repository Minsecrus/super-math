# 第 13 章 低维拓扑：双曲几何、纽结不变量与三/四维流形

> [!TIP] 低维世界的刚性跃迁与奇异分裂
> 二维、三维与四维流形呈现出截然不同的拓扑结构。通过本卷的四件基本试水标本即可观察这一分化：在二维，$S^2$（$\chi=2$）、$T^2$（$\chi=0$）与 ${\mathbb{RP}}^2$（$\chi=1$）的拓扑完全由可定向性与 Euler 示性数决定，且曲率符号随之三分，而高亏格曲面 $\Sigma_g$（$g\ge 2$）的双曲度量具有 $6g-6$ 维的连续形变空间。升至三维，将 $S^1$ 嵌入 $S^3$ 产生无穷多非等价纽结，而 $S^3$、$S^1\times S^2$ 与 ${\mathbb{RP}}^3 = L(2,1)$ 均可表示为两个实心环面的粘合；与二维相反，三维闭双曲流形不容许连续度量形变（Mostow 刚性），其双曲几何由拓扑唯一决定。进入四维，单连通闭流形 $S^2\times S^2$ 与 ${\mathbb{CP}}^2$ 的拓扑类型由二次交截形式决定，但光滑结构与拓扑结构显著分化：规范场瞬子排除了 $E_8$ 格的光滑化，且在 ${\mathbb{R}}^4$ 上存在不可数个互不微分同胚的怪异光滑结构。

## 13.1 闭曲面分类、双曲几何模型、Fuchsian 群与 Teichmüller 空间

### 13.1.1 闭曲面的拓扑分类与几何三分

记 $\Sigma_g = \#^g T^2$ 为 $g$ 个环面的连通和（约定 $\Sigma_0 = S^2$），称为亏格 $g$ 闭可定向曲面；记 $N_k = \#^k {\mathbb{RP}}^2$（$k \ge 1$）为 $k$ 个实射影平面的连通和，称为非定向亏格 $k$ 闭不可定向曲面。由于连通和挖去两个开圆盘再沿 $S^1$ 粘合，有 $\chi(S \# S') = \chi(S) + \chi(S') - 2$，归纳得

$$
\chi(\Sigma_g) = 2 - 2g, \qquad \chi(N_k) = 2 - k.
$$

注意连通和关系 $T^2 \# {\mathbb{RP}}^2 \cong {\mathbb{RP}}^2 \# {\mathbb{RP}}^2 \# {\mathbb{RP}}^2 = N_3$（因沿 ${\mathbb{RP}}^2$ 中单侧圈拖动圆柄可翻转其定向）。

> [!IMPORTANT] 定理 13.1（闭曲面分类定理）
> 任意连通闭光滑曲面 $S$ 在微分同胚意义下由其可定向性与 Euler 示性数 $\chi(S)$ 唯一确定：若 $S$ 可定向，则 $S \cong \Sigma_g$（$g = 1 - \chi(S)/2 \ge 0$）；若 $S$ 不可定向，则 $S \cong N_k$（$k = 2 - \chi(S) \ge 1$）。

**证明.** 我们给出可定向情形的柄分解归纳证明（不可定向情形同理，仅多出带半扭的 $1$-柄并利用 $T^2\#{\mathbb{RP}}^2\cong N_3$ 化简）。闭连通曲面 $S$ 存在 Morse 函数，经抵消多余临界点后可得恰含 $1$ 个 $0$-柄、$k$ 个 $1$-柄与 $1$ 个 $2$-柄的柄分解，故 $\chi(S) = 2 - k$。对 $k$ 归纳证明 $k = 2g$ 为偶数且 $S \cong \Sigma_g$。

当 $k=0$ 时，$S$ 由两个闭圆盘 $D^2$ 沿 $S^1$ 经反定向微分同胚粘合而成。由于任意两个同向 $S^1$ 自微分同胚同痕（提升到 ${\mathbb{R}}$ 后做线性凸组合 $(1-t)\tilde f_0 + t\tilde f_1$ 仍严格单调且周期兼容），所有反定向粘合映射彼此同痕，故粘合结果微分同胚于 $S^2 = \Sigma_0$。

设 $k > 0$。将 $0$-柄（圆盘 $D^2$）与 $k$ 个 $1$-柄（矩形带）拼成紧曲面 $S' \subset S$。因 $S$ 可定向，所有 $1$-柄均无半扭（否则含 Möbius 带）；因余下仅贴一个 $2$-柄，边界 $\partial S'$ 必连通。若某个 $1$-柄的脚端将 $\partial D^2$ 分成两段且无其他 $1$-柄跨越这两段，则 $\partial S'$ 至少有两个分支，矛盾。因此必存在一对互相套连的 $1$-柄。经柄滑动（把其余 $1$-柄的脚沿这两柄滑过，不改变 $S$ 的微分同胚型）可设其余 $1$-柄的脚全部落在 $\partial D^2$ 上避开这对柄四个脚的一段弧内；于是这对柄与 $0$-柄构成的带边子曲面 $S'' \subset S'$ 恰有一个边界圈 $\partial S''$（沿边界绕行依次经过两柄四端形成单圈），且其余 $1$-柄都贴在 $\partial S''$ 之外。在 $S$ 中沿 $\partial S''$ 切开并用两个圆盘封口，即实现连通和的逆操作 $S \cong S_1 \# S_2$：其中 $S_1$ 为 $S''$ 补圆盘所得，恰好是 $1$ 个 $0$-柄、$2$ 个套连 $1$-柄与 $1$ 个 $2$-柄拼成的环面 $T^2$；而 $S_2$ 恰含 $1$ 个 $0$-柄、$k-2$ 个 $1$-柄与 $1$ 个 $2$-柄。由归纳假设 $S_2 \cong \Sigma_{g-1}$，从而 $S \cong T^2 \# \Sigma_{g-1} = \Sigma_g$。 $\blacksquare$

闭曲面的拓扑分类与常曲率几何严格对应：由 Gauss–Bonnet 定理（局部形式见第 4 章，整体形式见第 16 章与第 19 章），若闭曲面 $S$ 容许常 Gauss 曲率 $K \in \{+1, 0, -1\}$ 的完备黎曼度量，则

$$
K \cdot \operatorname{Area}(S) = 2\pi \chi(S).
$$

由此曲率符号被 $\chi(S)$ 的符号锁定；反之，用球面商、平坦平行四边形粘合与内角和为 $2\pi$ 的双曲正多边形粘合（如 $\Sigma_g$ 用正 $4g$ 边形、$N_k$ 用正 $2k$ 边形）（或由单值化定理）可实际构造相应度量。于是得到曲面的几何三分：$\chi > 0$（$S^2, {\mathbb{RP}}^2$）容许球面度量 $K=+1$；$\chi = 0$（$T^2, N_2$）容许平坦欧氏度量 $K=0$；$\chi < 0$（$\Sigma_g$，$g\ge 2$；$N_k$，$k\ge 3$）容许双曲度量 $K=-1$，且 $\Sigma_g$ 上任意双曲度量的总面积均被拓扑锁定为 $\operatorname{Area}(\Sigma_g) = 4\pi(g-1)$。

### 13.1.2 双曲空间的三类模型与等距群

> [!NOTE] 定义 13.2（双曲空间的三个模型）
> 在 ${\mathbb{R}}^{n+1}$ 上赋予指标为 $(n,1)$ 的 Lorentz 双线性型 $\langle x,y\rangle_L = \sum_{i=1}^n x_i y_i - x_{n+1}y_{n+1}$。常曲率 $-1$ 的 $n$ 维单连通完备黎曼流形称为**双曲空间** ${\mathbb{H}}^n$，其三个等距模型如下：
>
> 1. **双曲面模型** $\mathcal{I}^n = \{x\in{\mathbb{R}}^{n+1} \mid \langle x,x\rangle_L = -1,\; x_{n+1}>0\}$，赋予 $\langle\cdot,\cdot\rangle_L$ 限制在切空间 $T_x\mathcal{I}^n = x^\perp$ 上的正定诱导度量；
> 2. **Poincaré 圆盘/球模型** $\mathbb{D}^n = \{y\in{\mathbb{R}}^n \mid \|y\|<1\}$，赋予共形度量 $g_{\mathbb{D}} = \frac{4}{(1-\|y\|^2)^2}\sum_{i=1}^n \mathrm{d} y_i^2$；
> 3. **上半空间模型** $\mathcal{U}^n = \{(u_1,\dots,u_{n-1},t)\in{\mathbb{R}}^n \mid t>0\}$，赋予共形度量 $g_{\mathcal{U}} = \frac{\mathrm{d} u_1^2 + \dots + \mathrm{d} u_{n-1}^2 + \mathrm{d} t^2}{t^2}$。

> [!IMPORTANT] 命题 13.3（模型等距、测地线与等距群）
> 1. 球极投影 $p:\mathcal{I}^n \to \mathbb{D}^n$，$p(x_1,\dots,x_{n+1}) = \frac{(x_1,\dots,x_n)}{x_{n+1}+1}$，是等距微分同胚；当 $n=2$ 时，Cayley 变换 $C:\mathbb{D}^2 \to \mathcal{U}^2$，$C(z) = i\frac{1+z}{1-z}$，是等距微分同胚。
> 2. $\mathcal{I}^n$ 中过点 $p$ 且初速为单位切向量 $v \in p^\perp$ 的单位速测地线为 $\gamma(t) = \cosh(t)\,p + \sinh(t)\,v$，两点距离满足 $\cosh d_{\mathcal{I}}(p,q) = -\langle p,q\rangle_L$；在 $\mathbb{D}^2$ 中，测地线为与边界 $\partial\mathbb{D}^2$ 正交的圆弧或直径，距离公式为
>
> $$
> d_{\mathbb{D}^2}(z_1, z_2) = 2\operatorname{artanh}\!\left|\frac{z_1 - z_2}{1 - \bar z_1 z_2}\right|. \tag{13.1}
> $$
> 3. $\operatorname{Isom}(\mathcal{I}^n) = \mathrm{O}^+(n,1)$（保上叶的 Lorentz 正交群）；特别地，保定向等距群满足
>
> $$
> \operatorname{Isom}^+({\mathbb{H}}^2) \cong \mathrm{PSL}_2({\mathbb{R}}), \qquad \operatorname{Isom}^+({\mathbb{H}}^3) \cong \mathrm{PSL}_2({\mathbb{C}}).
> $$

**证明.** (1) $p$ 的逆映射为 $q(y) = \bigl(\frac{2y}{1-\|y\|^2}, \frac{1+\|y\|^2}{1-\|y\|^2}\bigr)$。绕 $x_{n+1}$ 轴的 $\mathrm{O}(n)$ 旋转同时为 $\mathcal{I}^n$ 与 $\mathbb{D}^n$ 的等距并与 $p$ 交换，故只需在 $y = (r,0,\dots,0)$ 处验算 $\mathrm{d} q_y$：对 $r$ 求导得 $\partial_1 q = \frac{2}{(1-r^2)^2}(1+r^2,0,\dots,0,2r)$，其 Lorentz 范数平方为 $\frac{4}{(1-r^2)^4}((1+r^2)^2 - 4r^2) = \frac{4}{(1-r^2)^2}$；其余各列 $\partial_j q = \frac{2}{1-r^2}e_j$（$j=2,\dots,n$）互正交且范数平方均为 $\frac{4}{(1-r^2)^2}$，故 $q^*g_{\mathcal{I}} = g_{\mathbb{D}}$。对 $n=2$，令 $w = C(z) = i\frac{1+z}{1-z}$，有 $\operatorname{Im} w = \frac{1-|z|^2}{|1-z|^2}$ 且 $|\mathrm{d} w| = \frac{2|\mathrm{d} z|}{|1-z|^2}$，故 $\frac{|\mathrm{d} w|}{\operatorname{Im} w} = \frac{2|\mathrm{d} z|}{1-|z|^2}$，即 $C$ 为等距。

(2) 设 $W = \operatorname{span}\{p,v\} \subset {\mathbb{R}}^{n+1}$。关于 $W$ 的 Lorentz 反射 $r_W$（在 $W$ 上为恒等，在 $W^\perp$ 上为 $-\mathrm{id}$）属于 $\mathrm{O}^+(n,1)$，固定 $p$ 与 $v$，因此固定测地线 $\gamma$，迫使 $\gamma$ 落在 $W \cap \mathcal{I}^n$ 中。直接验算 $\alpha(t) = \cosh(t)p + \sinh(t)v$ 满足 $\langle\alpha,\alpha\rangle_L = -\cosh^2 t + \sinh^2 t = -1$ 与 $\langle\alpha',\alpha'\rangle_L = -\sinh^2 t + \cosh^2 t = 1$，故 $\gamma = \alpha$。设 $\gamma(t)=q$（$t=d(p,q)$），与 $p$ 做 Lorentz 内积即得 $\langle p,q\rangle_L = -\cosh t$。在 $\mathbb{D}^2$ 中，将 $z_1$ 用保圆盘 Möbius 变换 $w(z) = \frac{z-z_1}{1-\bar z_1 z}$ 映至 $0$，则 $z_2$ 映至 $r = \left|\frac{z_1-z_2}{1-\bar z_1 z_2}\right|$，沿实轴积分 $\int_0^r \frac{2\,\mathrm{d} s}{1-s^2} = 2\operatorname{artanh} r$ 即得 (13.1)。

(3) 显然 $\mathrm{O}^+(n,1) \subseteq \operatorname{Isom}(\mathcal{I}^n)$。反之，任何等距由某点 $x$ 处的值及切空间线性等距唯一决定；由于 $\mathrm{O}^+(n,1)$ 传递作用于 $\mathcal{I}^n$（用双曲旋转将 $x$ 映至 $e_{n+1}$）且 $e_{n+1}$ 的稳定子恰为 $\mathrm{O}(n)\times\{1\}$，故 $\operatorname{Isom}(\mathcal{I}^n) = \mathrm{O}^+(n,1)$。在 $\mathcal{U}^2$ 上，任取 $A = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{SL}_2({\mathbb{R}})$，分式线性变换 $w \mapsto \frac{aw+b}{cw+d}$ 满足 $\operatorname{Im}\bigl(\frac{aw+b}{cw+d}\bigr) = \frac{\operatorname{Im} w}{|cw+d|^2}$ 与 $|\mathrm{d}(\frac{aw+b}{cw+d})| = \frac{|\mathrm{d} w|}{|cw+d|^2}$，故保 $\frac{|\mathrm{d} w|}{\operatorname{Im} w}$ 与定向，核为 $\{\pm I\}$；由 $\mathrm{PSL}_2({\mathbb{R}})$ 在单位切丛 $T^1\mathcal{U}^2$ 上自由传递作用知其穷尽 $\operatorname{Isom}^+({\mathbb{H}}^2)$。对 ${\mathbb{H}}^3$，把 $\mathcal{U}^3$ 视作四元数子集 $\{z + t\mathbf{j} \mid z\in{\mathbb{C}},\; t>0\}$，$\mathrm{SL}_2({\mathbb{C}})$ 通过 $q \mapsto (aq+b)(cq+d)^{-1}$ 保定向等距作用（在无穷远球面 $\partial{\mathbb{H}}^3 = \widehat{{\mathbb{C}}}$ 上化为标准 Möbius 变换），核亦为 $\{\pm I\}$，从而 $\operatorname{Isom}^+({\mathbb{H}}^3) \cong \mathrm{PSL}_2({\mathbb{C}})$。 $\blacksquare$

非平凡保定向等距 $g = \pm\begin{pmatrix} a&b\\c&d\end{pmatrix} \in \mathrm{PSL}_2({\mathbb{R}})$ 依迹绝对值 $|\operatorname{tr} g| = |a+d|$ 分为三类：

- **椭圆型**（$|\operatorname{tr} g| < 2$）：在 ${\mathbb{H}}^2$ 内恰有一个不动点，绕该点作双曲旋转；
- **抛物型**（$|\operatorname{tr} g| = 2$）：在 $\partial{\mathbb{H}}^2$ 上恰有一个不动点，共轭于平移 $w \mapsto w + 1$；
- **双曲型**（$|\operatorname{tr} g| > 2$）：在 $\partial{\mathbb{H}}^2$ 上恰有两个相异不动点，连接它们的测地线为不变轴，沿轴平移距离 $\ell > 0$ 满足 $|\operatorname{tr} g| = 2\cosh(\ell/2)$。

### 13.1.3 Fuchsian 群、裤子分解与 Teichmüller 空间

> [!NOTE] 定义 13.4（Fuchsian 群与 Teichmüller 空间）
> $\mathrm{PSL}_2({\mathbb{R}})$ 的离散子群 $\Gamma$ 称为**Fuchsian 群**。若 $\Gamma$ 无挠且紧商 ${\mathbb{H}}^2/\Gamma$ 紧致，则 $\Gamma \cong \pi_1(\Sigma_g)$（$g \ge 2$）仅含双曲元与单位元，${\mathbb{H}}^2/\Gamma$ 为闭双曲曲面。固定闭可定向曲面 $\Sigma_g$（$g \ge 1$），定义：
>
> - **Teichmüller 空间** $\mathcal{T}(\Sigma_g)$ 为 $\Sigma_g$ 上所有平坦（$g=1$，模去缩放）或双曲（$g\ge 2$）度量模去同痕于恒等的保定向等距所得之商空间；
> - **映射类群** $\mathrm{MCG}(\Sigma_g) = \pi_0(\operatorname{Diff}^+(\Sigma_g))$ 通过推前度量 $[m]\mapsto [\phi_* m]$ 作用在 $\mathcal{T}(\Sigma_g)$ 上，其商空间 $\mathcal{M}(\Sigma_g) = \mathcal{T}(\Sigma_g)/\mathrm{MCG}(\Sigma_g)$ 称为**模空间**。

#### 例 13.5（环面的 Teichmüller 空间与模轨形）

对 $T^2$ 固定 $\pi_1(T^2)$ 的正定向基 $(m,l)$。任意平坦环面在相似变换下可唯一写成 ${\mathbb{C}}/({\mathbb{Z}}\cdot 1 + {\mathbb{Z}}\cdot\tau)$（$\tau \in \mathcal{U}^2$），将 $(m,l)$ 映至 $(1,\tau)$。因此 $\mathcal{T}(T^2) \cong \mathcal{U}^2 \cong {\mathbb{H}}^2$。映射类群 $\mathrm{MCG}(T^2) \cong \mathrm{SL}_2({\mathbb{Z}})$ 由经圈与纬圈的 Dehn 扭转 $T_m = \begin{pmatrix}1&-1\\0&1\end{pmatrix}$ 与 $T_l = \begin{pmatrix}1&0\\1&1\end{pmatrix}$ 生成，通过 Möbius 变换作用在 $\mathcal{U}^2$ 上，故模空间为双曲轨形 $\mathcal{M}(T^2) \cong {\mathbb{H}}^2/\mathrm{PSL}_2({\mathbb{Z}})$（含 $2$ 阶方格环面与 $3$ 阶正六角环面两个锥点）。

对高亏格闭曲面 $\Sigma_g$（$g\ge 2$），可沿 $3g-3$ 条互不相交、非平行且本质的简单闭曲线 $\gamma_1,\dots,\gamma_{3g-3}$ 剪开，将其分解为 $2g-2$ 条**裤子**（三洞球面 $\Sigma_{0,3}$，Euler 示性数 $\chi(\Sigma_{0,3})=-1$，故 $2g-2 = -\chi(\Sigma_g)$）。任给三条正长度 $(a,b,c) \in {\mathbb{R}}_{>0}^3$，存在等距意义下唯一的紧双曲直角六边形使三条交替边长分别为 $a/2, b/2, c/2$；将两份全等直角六边形沿另三条边粘贴，便得到边界测地线长为 $(a,b,c)$ 的唯一双曲裤子。将 $2g-2$ 条双曲裤子沿对应的 $3g-3$ 条测地边界圈重新粘合时，每条缝合圈 $\gamma_i$ 除自由选取周长 $\ell_i \in {\mathbb{R}}_{>0}$ 外，还可沿该圈施加任意实数的左旋扭转（地震变换）$\tau_i \in {\mathbb{R}}$（其中 $\tau_i \mapsto \tau_i + \ell_i$ 对应沿 $\gamma_i$ 施作一次 Dehn 扭转）。这一构造给出了**Fenchel–Nielsen 坐标**：

$$
\mathcal{T}(\Sigma_g) \xrightarrow{\;\sim\;} ({\mathbb{R}}_{>0})^{3g-3} \times {\mathbb{R}}^{3g-3} \cong {\mathbb{R}}^{6g-6}.
$$

沿一般非分离简单闭曲线的 Dehn 扭转全体生成 $\mathrm{MCG}(\Sigma_g)$；进一步，Nielsen–Thurston 分类定理表明，$\mathrm{MCG}(\Sigma_g)$ 中任一元素必属三类之一：有限阶（等距实现）、可约（保持某个本质多曲线）或伪 Anosov（同时拉伸与压缩一对横向测度层叠）。

## 13.2 纽结与链环理论：Reidemeister 移动、纽结群、Alexander 与 Jones 多项式

### 13.2.1 平面投影图、Reidemeister 定理与 Wirtinger 展示

三维球面 $S^3$ 中的光滑嵌入 $K: S^1 \hookrightarrow S^3$ 称为**纽结**，有限个互不相交圆周的嵌入 $L = K_1\sqcup\dots\sqcup K_c \hookrightarrow S^3$ 称为**链环**。两个链环 $L_1, L_2$ 等价是指存在保定向环境同痕 $H_t \in \operatorname{Diff}^+(S^3)$（$H_0 = \mathrm{id}$）使 $H_1(L_1) = L_2$。将 $L \subset {\mathbb{R}}^3 \subset S^3$ 作一般位置正交投影至平面 ${\mathbb{R}}^2$，使所有自交点均为横向二重交叉并标注上下股，即得**链环图** $D$。

> [!IMPORTANT] 定理 13.6（Reidemeister 定理）
> 两个链环图 $D_1, D_2$ 表示环境同痕的链环，当且仅当 $D_1$ 可经有限次平面同痕与三类局部 **Reidemeister 移动**变为 $D_2$：
>
> - **R-I**：增删单个扭结环（引入或消去一个自交叉）；
> - **R-II**：将一股整体滑过另一股上方（增删一对符号相反的交叉）；
> - **R-III**：将一股滑过另两股的交叉点（交叉数不变）。

区分不同纽结的首要代数不变量是补空间的基本群 $\pi_1(S^3\setminus K)$，称为**纽结群**。对定向纽结图 $D$，每条从下交叉延展至下交叉的连续弧段称为上跨弧，记为 $a_1,\dots,a_n$。以每条上跨弧配一按右手螺旋法则绕弧一周的经圈生成元 $x_i$，并在每个交叉点处读出上下弧经圈的共轭关系（过弧为 $x_k$，入下弧为 $x_i$，出下弧为 $x_j$：正交叉记 $x_k x_i = x_j x_k$，负交叉记 $x_i x_k = x_k x_j$），用 Seifert–van Kampen 定理（见第 9 章）即得**Wirtinger 展示**：

$$
\pi_1(S^3\setminus K) \cong \langle x_1,\dots,x_n \mid r_1,\dots,r_n \rangle,
$$

其中任一关系均可由其余 $n-1$ 个关系推出。由于每个关系在交换化后均化为 $x_i = x_j$，对单分支纽结恒有 $H_1(S^3\setminus K;{\mathbb{Z}}) \cong {\mathbb{Z}}$，故一维同调无法区分任何两个纽结，必须依赖基本群的非交换性。

#### 例 13.7（三叶结群与非平凡性）

右手三叶结 $3_1$ 的标准 3-交叉图有三条上跨弧 $x,y,z$，三个正交叉依次给出 Wirtinger 关系

$$
xy = yz, \qquad yz = zx, \qquad zx = xy.
$$

由首式解出 $z = y^{-1}xy$ 代入第二式得 $xy = y^{-1}xyx$，整理即得双生成元单关系展示

$$
\pi_1(S^3\setminus 3_1) \cong \langle x, y \mid xyx = yxy \rangle.
$$

定义满同态 $\varphi: \pi_1(S^3\setminus 3_1) \twoheadrightarrow S_3$ 使 $\varphi(x) = (12)$、$\varphi(y) = (23)$，直接验证 $(12)(23)(12) = (13) = (23)(12)(23)$。因 $S_3$ 非交换而平凡结群 $\pi_1(S^3\setminus 0_1) \cong {\mathbb{Z}}$ 交换，故 $3_1$ 确非平凡结。

### 13.2.2 Alexander 多项式、Kauffman 括号与 Jones 多项式

借助**绞纱三元组** $(L_+, L_-, L_0)$（三图仅在一个小球内不同，分别含一个正交叉、负交叉及保持定向的平滑拆解，约定正交叉 $L_+$ 的上股 $\nearrow$ 逆时针旋转 $90^\circ$ 对齐下股 $\nwarrow$），Conway 规范化的 **Alexander 多项式** $\Delta_L(t) \in {\mathbb{Z}}[t^{1/2}, t^{-1/2}]$ 由下列公理唯一确定：

$$
\Delta_{0_1}(t) = 1, \qquad
  \Delta_{L_+}(t) - \Delta_{L_-}(t) = (t^{1/2} - t^{-1/2})\Delta_{L_0}(t).
$$

由此易得 $\Delta_{3_1}(t) = t - 1 + t^{-1}$ 与 $\Delta_{4_1}(t) = -t + 3 - t^{-1}$。然而 Alexander 多项式恒满足对称性 $\Delta_K(t) = \Delta_K(t^{-1})$，无法分辨纽结与其镜像。这一僵局在 1984 年被 Jones 多项式打破，其最简组合入口是 Kauffman 括号。

> [!NOTE] 定义 13.8（Kauffman 括号与状态和）
> 对无定向链环图 $D$，在每个交叉处将上股逆时针旋转扫过的两个对顶角区域记为 $A$-区，顺时针扫过的记为 $B$-区；连通两 $A$-区的拆解称为 $A$-平滑（$D_0$），连通两 $B$-区的拆解称为 $B$-平滑（$D_\infty$）。**Kauffman 括号** $\langle D \rangle \in {\mathbb{Z}}[A, A^{-1}]$ 由三条公理定义：
>
> 1. $\langle \bigcirc \rangle = 1$（无交叉单圆周）；
> 2. $\langle D \sqcup \bigcirc \rangle = d \langle D \rangle$，其中 $d = -A^2 - A^{-2}$；
> 3. 局部展开：$\langle \text{交叉} \rangle = A\langle D_0 \rangle + A^{-1}\langle D_\infty \rangle$。
>
> 若 $D$ 有 $n$ 个交叉，令所有 $2^n$ 种平滑选择 $s \in \{A,B\}^n$ 为**Kauffman 状态**，记 $\alpha(s),\beta(s)$ 为 $s$ 中 $A,B$ 平滑的个数，$|s|$ 为拆解后互不相交闭圈的条数，则递归展开立即化为显式**状态和**：
>
> $$
> \langle D \rangle = \sum_{s \in \{A,B\}^n} A^{\alpha(s) - \beta(s)} (-A^2 - A^{-2})^{|s|-1}. \tag{13.2}
> $$

> [!IMPORTANT] 定理 13.9（Kauffman 括号的正则同痕不变性与 Jones 多项式）
> 1. Kauffman 括号 $\langle D \rangle$ 在 Reidemeister 移动 R-II 与 R-III 下严格不变；在正/负 R-I 扭结环下满足
>
> $$
> \langle D_+ \rangle = (-A^3)\langle D \rangle, \qquad \langle D_- \rangle = (-A^{-3})\langle D \rangle.
> $$
> 2. 对定向链环图 $D$，定义其**扭数** $\operatorname{wr}(D) = \sum_{c} \varepsilon(c)$（所有交叉符号 $\pm 1$ 之和）。令
>
> $$
> f_D(A) = (-A^3)^{-\operatorname{wr}(D)}\langle D \rangle, \qquad V_L(t) = f_D(t^{-1/4}).
> $$
>
>   则 $V_L(t) \in {\mathbb{Z}}[t^{1/2}, t^{-1/2}]$（对单分支纽结落在 ${\mathbb{Z}}[t,t^{-1}]$）是定向链环的环境同痕不变量，称为 **Jones 多项式**，满足绞纱关系
>
> $$
> t^{-1}V_{L_+}(t) - t V_{L_-}(t) = (t^{1/2} - t^{-1/2})V_{L_0}(t), \qquad V_{0_1}(t) = 1. \tag{13.3}
> $$

**证明.** **R-I 变换**：对含一个正扭结环的图 $D_+$（如上股 $\nearrow$ 绕右折回作下股 $\nwarrow$），其 $A$-平滑分离出一个独立小圆圈与原股（$D \sqcup \bigcirc$），其 $B$-平滑直接拉直为原股 $D$。因此

$$
\langle D_+ \rangle = A\langle D \sqcup \bigcirc \rangle + A^{-1}\langle D \rangle = (Ad + A^{-1})\langle D \rangle.
$$

代入 $d = -A^2 - A^{-2}$ 得 $Ad + A^{-1} = -A^3 - A^{-1} + A^{-1} = -A^3$。对负扭结环 $D_-$，$A$-平滑与 $B$-平滑角色互换，故得 $(A^{-1}d + A)\langle D \rangle = -A^{-3}\langle D \rangle$。

**R-II 不变性**：设局部图 $D_{\mathrm{II}}$ 为一股跨在另一股上方所成的两个相邻反号交叉。对两个交叉同时套用展开公理，产生四项状态：

- $(A,A)$ 与 $(B,B)$ 两种平滑均得到同一条不交的平行双股（设记为 $D_\asymp$），分别带权 $A^2$ 与 $A^{-2}$；
- 一种混合平滑（$(A,B)$ 或 $(B,A)$，视上下股方向）在中央围出一个闭圆圈，其余部分与 $(A,A)$ 态相同，即 $D_\asymp\sqcup\bigcirc$，带权 $A\cdot A^{-1} \cdot d = d$（作用于 $\langle D_\asymp\rangle$）；
- 另一种混合平滑直接化为两条竖直不交股 $D_{\parallel}$，带权 $A\cdot A^{-1} = 1$。

合并同类项得

$$
\langle D_{\mathrm{II}} \rangle = (A^2 + A^{-2} + d)\langle D_\asymp \rangle + \langle D_\parallel \rangle.
$$

恰好由 $d = -A^2 - A^{-2}$ 使第一项系数精确归零，故 $\langle D_{\mathrm{II}} \rangle = \langle D_\parallel \rangle$。这也解释了常数 $d$ 为何唯一锁定为 $-A^2 - A^{-2}$。

**R-III 不变性**：设 $D_{\mathrm{III}}$ 与 $D'_{\mathrm{III}}$ 为第三类移动两侧的局部图（顶股横跨下方两股之交叉）。对下方两股的交叉点应用展开公理：

$$
\langle D_{\mathrm{III}} \rangle = A\langle E_0 \rangle + A^{-1}\langle E_\infty \rangle, \qquad
  \langle D'_{\mathrm{III}} \rangle = A\langle E'_0 \rangle + A^{-1}\langle E'_\infty \rangle.
$$

观察所得四个拆解图：其中一对（设 $E_\infty$ 与 $E'_\infty$）在拓扑上已平面同痕；另一对 $E_0$ 与 $E'_0$ 均表现为顶股跨越一条折弯弧所形成的 R-II 构型，分别应用一次已证的 R-II 不变性即均化为同一无交叉弧段构型，故 $\langle E_0 \rangle = \langle E'_0 \rangle$ 且 $\langle E_\infty \rangle = \langle E'_\infty \rangle$，由此 $\langle D_{\mathrm{III}} \rangle = \langle D'_{\mathrm{III}} \rangle$。

**Jones 不变量与绞纱关系**：扭数 $\operatorname{wr}(D)$ 在 R-II（一正一负交叉抵消）与 R-III 下不变，在正/负 R-I 下分别变 $\pm 1$，恰好被因子 $(-A^3)^{-\operatorname{wr}(D)}$ 精确抵消。由 Reidemeister 定理，$f_D(A)$ 与 $V_L(t) = f_D(t^{-1/4})$ 为环境同痕不变量。最后，对正交叉 $L_+$，$A$-平滑即定向平滑 $L_0$、$B$-平滑为 $L_\infty$；对负交叉 $L_-$ 恰相反。故

$$
\langle L_+ \rangle = A\langle L_0 \rangle + A^{-1}\langle L_\infty \rangle, \quad
  \langle L_- \rangle = A\langle L_\infty \rangle + A^{-1}\langle L_0 \rangle.
$$

消去 $\langle L_\infty \rangle$ 得 $A\langle L_+ \rangle - A^{-1}\langle L_- \rangle = (A^2 - A^{-2})\langle L_0 \rangle$。设 $w_0 = \operatorname{wr}(L_0)$，则 $\operatorname{wr}(L_\pm) = w_0 \pm 1$。两边同乘 $-(-A^3)^{-w_0}$，注意到 $-A(-A^3) = A^4$ 与 $+A^{-1}(-A^{-3}) = -A^{-4}$，即得

$$
A^4 f_{L_+}(A) - A^{-4} f_{L_-}(A) = (A^{-2} - A^2) f_{L_0}(A).
$$

代入 $t = A^{-4}$（即 $A^4 = t^{-1}$、$A^{-2} = t^{1/2}$）立得 (13.3)。 $\blacksquare$

#### 例 13.10（右手三叶结的完整手算与手性证明）

右手三叶结 $3_1$ 是 $2$-股辫 $\sigma_1^3$ 的闭链，有 $3$ 个正交叉，故 $\operatorname{wr}(3_1) = +3$。在每一正交叉处，$A$-平滑为竖直平行双股，$B$-平滑为水平杯帽。统计 $2^3 = 8$ 个 Kauffman 状态的闭圈数 $|s|$：

- $0$ 个 $B$（$1$ 态 $AAA$）：$|s|=2$，贡献 $A^3 d$；
- $1$ 个 $B$（$3$ 态）：$|s|=1$，贡献 $3A$；
- $2$ 个 $B$（$3$ 态）：$|s|=2$，贡献 $3A^{-1} d$；
- $3$ 个 $B$（$1$ 态 $BBB$）：$|s|=3$，贡献 $A^{-3} d^2$。

代入 $d = -A^2 - A^{-2}$ 与 $d^2 = A^4 + 2 + A^{-4}$，相加整理：

$$
\begin{aligned}
\langle 3_1 \rangle &= (-A^5 - A) + 3A + (-3A - 3A^{-3}) + (A + 2A^{-3} + A^{-7}) \\
  &= -A^5 - A^{-3} + A^{-7}.
\end{aligned}
$$

乘以扭数修正因子 $(-A^3)^{-3} = -A^{-9}$ 得 $f_{3_1}(A) = A^{-4} + A^{-12} - A^{-16}$，令 $t = A^{-4}$ 即得

$$
V_{3_1}(t) = t + t^3 - t^4.
$$

对任意链环 $L$ 的镜像 $\overline{L}$，将投影图所有交叉上下颠倒使 $A$-区与 $B$-区互换且扭数反号，因此 $\langle \overline{D}\rangle(A) = \langle D\rangle(A^{-1})$ 且 $V_{\overline{L}}(t) = V_L(t^{-1})$。于是左手三叶结的 Jones 多项式为

$$
V_{\overline{3_1}}(t) = t^{-1} + t^{-3} - t^{-4} \neq t + t^3 - t^4 = V_{3_1}(t),
$$

严格证明三叶结具有**手性**（不能经由 $S^3$ 的保定向环境同痕变为自身镜像）。

## 13.3 三维流形拓扑与四维流形光滑结构

### 13.3.1 Heegaard 分裂、Dehn 手术与 JSJ 分解

三维中亏格 $g$ 的**柄体** $H_g$ 是 ${\mathbb{R}}^3$ 中 $g$ 个圆周之楔和的闭正则邻域，其边界 $\partial H_g \cong \Sigma_g$。

> [!NOTE] 定义 13.11（Heegaard 分裂与 Heegaard 图）
> 闭定向三维流形 $Y$ 的亏格 $g$ **Heegaard 分裂**是指分解 $Y = H_1 \cup_f H_2$，其中 $H_1, H_2$ 为亏格 $g$ 柄体，$f:\partial H_1 \to \partial H_2$ 为反定向微分同胚。在 $\Sigma = \partial H_1$ 上取两组各 $g$ 条互不相交的简单闭曲线 $\alpha = \{\alpha_1,\dots,\alpha_g\}$ 与 $\beta = \{\beta_1,\dots,\beta_g\}$，使 $\Sigma\setminus\alpha$ 与 $\Sigma\setminus\beta$ 均连通且每条 $\alpha_i$（resp.\ $\beta_j$）在 $H_1$（resp.\ $H_2$）中界定圆盘，则三元组 $(\Sigma,\alpha,\beta)$ 称为 $Y$ 的 **Heegaard 图**。

任意闭定向三维流形 $Y$ 均容许 Heegaard 分裂：取 $Y$ 的光滑三角剖分，令 $H_1$ 为 $1$-骨架的闭正则邻域，其补集 $H_2 = \overline{Y\setminus H_1}$ 恰为对偶 $1$-骨架的闭正则邻域，二者皆为柄体。在柄体 $H_2$ 中沿一条无结真嵌入弧挖细管并归入 $H_1$ 称为**稳定化**（亏格增 $1$，对应在图上做连通和 $\Sigma \# T^2$ 并添一对单点横截圈 $\alpha_{g+1},\beta_{g+1}$）；Reidemeister–Singer 定理保证同一 $Y$ 的任意两个 Heegaard 分裂经有限次稳定化后同痕。从 Heegaard 图可直接读出一维同调：在 $\Sigma\times[0,1]$ 两侧沿 $\alpha_i\times\{0\}$、$\beta_j\times\{1\}$ 粘贴 $2$-柄再封两枚 $3$-球即重构 $Y$，以代数交截矩阵 $M_{ij} = \alpha_i \cdot \beta_j$ 为展示矩阵立得 $H_1(Y;{\mathbb{Z}}) \cong {\mathbb{Z}}^g / M{\mathbb{Z}}^g$。

#### 例 13.12（亏格 1 的三维流形标本）

当 $g=1$ 时 $\Sigma = T^2$，设 $\mu, \lambda$ 为 $H_1$ 的经圈与纬圈（$\mu\cdot\lambda = +1$），$\alpha = \mu$。若 $\beta = \lambda$（$M=(1)$），得 $S^3$；若 $\beta = \mu$（$M=(0)$），得 $S^1\times S^2$；若 $\beta = p\lambda + q\mu$（$\gcd(p,q)=1, p\ge 1$），得**透镜空间** $L(p,q)$，其 $H_1(L(p,q);{\mathbb{Z}}) \cong {\mathbb{Z}}/p{\mathbb{Z}}$（特别地 ${\mathbb{RP}}^3 = L(2,1)$）。

构造三维流形的另一普适工具是**Dehn 手术**：对 $S^3$ 中纽结 $K$，挖去开管状邻域 $N(K)\cong S^1\times \operatorname{int}(D^2)$，再按有理斜率 $p/q \in {\mathbb{Q}}\cup\{\infty\}$ 将实心环面 $D^2\times S^1$ 的经圈 $\partial D^2\times\{\mathrm{pt}\}$ 粘贴到边界环面 $\partial N(K)$ 上的曲线 $p\mu + q\lambda$（其中 $\mu$ 为经圈，$\lambda$ 为规范 Seifert 零标架纬圈）。当 $q=1$ 时称为整手术。Lickorish–Wallace 定理断言：*每一个闭连通定向三维流形均可通过对 $S^3$ 中某个链环施行整 Dehn 手术得到*。

从结构分解视角看，闭定向三维流形遵循两步典范剖分：

1. **Kneser–Milnor 素分解**：沿嵌入 $2$-球面切开并封以 $3$-球，任何闭定向 $3$-流形唯一（不计次序）分解为素 $3$-流形的连通和 $M \cong P_1 \# \dots \# P_m$（每个 $P_i$ 或为 $S^1\times S^2$，或为不可约流形，即其中每个嵌入 $S^2$ 均界定 $3$-球）。
2. **JSJ 典范环面分解**：对不可约闭定向 $3$-流形 $P$，存在同痕意义下唯一的极小不相交不可压缩环面族 $T_1\sqcup\dots\sqcup T_k \subset P$，将其切分为若干块，每块或是 Seifert 纤维化流形，或是无环面的简单流形。

### 13.3.2 Thurston 八大几何与几何化定理

完备单连通齐性三维黎曼流形若容许紧致（或有限体积）商流形，则在极大等距群意义下共有且仅有**Thurston 八大几何**（见表 13.1）：三个各向同性的常曲率空间 $S^3, {\mathbb{R}}^3, {\mathbb{H}}^3$，两个乘积空间 $S^2\times{\mathbb{R}}, {\mathbb{H}}^2\times{\mathbb{R}}$，以及三个扭转李群/纤维化几何 $\widetilde{\mathrm{SL}_2({\mathbb{R}})}, \mathrm{Nil}, \mathrm{Sol}$。

**表 13.1：Thurston 八大三维几何与闭流形对应**

| 几何模型 $X$ | 类型与不变量 | 典型闭商流形示例 |
| --- | --- | --- |
| $S^3$ | 各向同性，$K=+1$ | $S^3, L(p,q), {\mathbb{RP}}^3$，Poincaré 同调球 |
| ${\mathbb{R}}^3$ | 各向同性，$K=0$ | $T^3$ 及另外 $5$ 个闭平坦定向 $3$-流形 |
| ${\mathbb{H}}^3$ | 各向同性，$K=-1$ | 绝大多数纽结补（如 $4_1$）的 Dehn 填充 |
| $S^2\times{\mathbb{R}}$ | Seifert（$\chi>0,e=0$） | $S^1\times S^2$，${\mathbb{RP}}^3\#{\mathbb{RP}}^3$ |
| ${\mathbb{H}}^2\times{\mathbb{R}}$ | Seifert（$\chi<0,e=0$） | $\Sigma_g \times S^1$（$g\ge 2$） |
| $\widetilde{\mathrm{SL}_2({\mathbb{R}})}$ | Seifert（$\chi<0,e\neq 0$） | 单位切丛 $T^1\Sigma_g$（$g\ge 2$） |
| $\mathrm{Nil}$ | Seifert（$\chi=0,e\neq 0$） | Heisenberg 群商，$T^2$ 抛物单值丛 |
| $\mathrm{Sol}$ | 非 Seifert（Anosov 丛） | $\|\operatorname{tr} A\|>2$ 的 $T^2$ 映射环面 $M_A$ |

> [!IMPORTANT] 定理 13.13（Thurston–Perelman 几何化定理）
> 任意闭定向三维流形经 Kneser–Milnor 素分解与 JSJ 环面分解后，所得每一内部块均容许有限体积的完备局部齐性度量，其模型恰为上述八大三维几何之一。特别地，若 $M$ 单连通闭，则其只能容许 $S^3$ 几何，从而 $M \cong S^3$（Poincaré 猜想）。

如第 6 章所述，几何化定理的完备证明由带手术的 Ricci 流 $\partial_t g = -2\operatorname{Ric}$ 与 Perelman 熵泛函实现。在八大几何中，双曲几何 ${\mathbb{H}}^3$ 占据主体地位，并呈现出二维所不具备的刚性：

> [!IMPORTANT] 定理 13.14（Mostow 刚性定理）
> 设 $M_1, M_2$ 为维数 $n \ge 3$ 的闭连通双曲流形。若存在同伦等价 $f: M_1 \to M_2$，则 $f$ 同伦于一个唯一的等距微分同胚 $\tilde f: M_1 \xrightarrow{\sim} M_2$。

Mostow 刚性意味着当 $n\ge 3$ 时，闭双曲流形的几何量（如双曲体积 $\operatorname{Vol}(M)$、最短闭测地线长）都是纯粹的拓扑不变量，其度量模空间退化为孤立点，与二维 $\mathcal{T}(\Sigma_g) \cong {\mathbb{R}}^{6g-6}$ 形成鲜明反差。

### 13.3.3 四维流形：交截形式、Donaldson 定理与怪异 ${\mathbb{R}}^4$

转向四维，流形分类的格局剧变：任何有限展示群均可实现为某闭光滑 $4$-流形的基本群，故一般 $4$-流形的同胚判定不可计算。聚焦于**单连通闭定向 $4$-流形** $M$，其全部同调集中于 $H_0=H_4={\mathbb{Z}}$ 与无挠自由阿贝尔群 $H_2(M;{\mathbb{Z}}) \cong H^2(M;{\mathbb{Z}}) \cong {\mathbb{Z}}^{b_2}$，核心不变量为杯积定义的对称双线性型：

> [!NOTE] 定义 13.15（四维流形交截形式）
> 设 $M$ 为闭定向 $4$-流形，定义其**交截形式** $Q_M: H^2(M;{\mathbb{Z}})\times H^2(M;{\mathbb{Z}}) \to {\mathbb{Z}}$ 为
>
> $$
> Q_M(\alpha, \beta) = \langle \alpha \smile \beta, [M] \rangle.
> $$
>
> 由 Poincaré 对偶（第 10 章），$Q_M$ 在 $H^2(M;{\mathbb{Z}})/\text{挠}$ 上是**幺模的**（矩阵行列式 $\det Q_M = \pm 1$）。若对所有 $\alpha$ 均有 $Q_M(\alpha,\alpha) \equiv 0 \pmod 2$，称 $Q_M$ 为**偶型**，否则称**奇型**。

基本标本的交截形式一目了然：$Q_{S^4} = \emptyset$，$Q_{{\mathbb{CP}}^2} = (1) $，$Q_{\overline{{\mathbb{CP}}^2}} = (-1)$，$Q_{S^2\times S^2} = H = \begin{pmatrix}0&1\\1&0\end{pmatrix}$（偶不定型），而 $K3$ 曲面的交截形式为 $-2E_8 \oplus 3H$，其中 $E_8$ 是 8 阶正定偶幺模 Cartan 矩阵（对角元全为 $2$，按 $E_8$ Dynkin 图相连处为 $-1$，行列式为 $1$，且在 ${\mathbb{Z}}$ 上不可对角化）。

> [!IMPORTANT] 定理 13.16（Freedman 拓扑分类与 Donaldson 光滑对角化定理）
> 1. **（Freedman）** 任意对称幺模双线性型 $Q$ 均可实现为某单连通闭拓扑 $4$-流形 $M$ 的交截形式；若 $Q$ 为偶型，则 $M$ 在同胚意义下唯一（若为奇型，至多有两种以 Kirby–Siebenmann 不变量区分的同胚类）。特别地，存在单连通闭拓扑 $4$-流形 $M_{E_8}$ 满足 $Q_{M_{E_8}} = E_8$；它不可光滑化（Rokhlin 定理：交截形式为偶型的光滑单连通闭 $4$-流形符号差被 $16$ 整除，而 $E_8$ 的符号差为 $8$）。
> 2. **（Donaldson）** 若单连通闭**光滑** $4$-流形 $M$ 的交截形式 $Q_M$ 正定（或负定），则 $Q_M$ 在 ${\mathbb{Z}}$ 上必可对角化为 $+I$（或 $-I$）。

Donaldson 的证明开创了规范场拓扑：不妨设 $Q_M$ 负定（正定情形反转定向即可），在 $M$ 上 $c_2 = 1$ 的主 $\mathrm{SU}(2)$-丛上考察反自对偶（ASD）Yang–Mills 方程 $F_A^+ = 0$（见第 15 章）的模空间 $\mathcal{M}_{\mathrm{ASD}}$。$b_2^+ = 0$ 保证除可约联络外模空间是光滑 $5$ 维流形，其一端为 $M$ 本身，可约联络（与满足 $e^2 = -1$ 的类对 $\pm e$ 一一对应）处的锥点截面为反定向的 $\overline{{\mathbb{CP}}^2}$；于是 $M$ 与若干 $\overline{{\mathbb{CP}}^2}$ 拷贝配边，比较符号差即知这样的类对恰有 $\operatorname{rank} Q_M$ 个，从而 $Q_M$ 必可对角化为 $-I$。由此立即得到两条重要推论：其一，Freedman 构造的 $E_8$ 拓扑 $4$-流形**不存在任何光滑结构**；其二，结合 $K3$ 曲面与 Freedman 的拓扑 $h$-配边定理，可构造出与标准 ${\mathbb{R}}^4$ 同胚但**互不微分同胚**的**怪异 ${\mathbb{R}}^4$**（且有不可数多个），而对所有 $n \neq 4$，${\mathbb{R}}^n$ 的光滑结构唯一。

20 世纪 90 年代，Seiberg–Witten 方程用阿贝尔 $\mathrm{U}(1)$ 规范场与 $\mathrm{Spin}^c$ 旋量场（见第 16 章）大幅简化了四维光滑不变量理论：给定定向闭黎曼 $4$-流形 $(M,g)$ 上的 $\mathrm{Spin}^c$ 结构（附带行列式复线丛 $L$ 与正手性旋量丛 $W^+$），对 $L$ 上的 $\mathrm{U}(1)$-联络 $A$ 与正旋量截面 $\Phi \in \Gamma(W^+)$，**Seiberg–Witten 方程**写为

$$
D_A \Phi = 0, \qquad F_A^+ = q(\Phi),
$$

其中 $D_A$ 为 $\mathrm{Spin}^c$ Dirac 算子，$q(\Phi)$ 为旋量的二次无迹自对偶 $2$-形式。其解模空间自动紧致（无需瞬子冒泡紧化），计数带符号解给出光滑不变量 $\mathrm{SW}_M(\mathfrak{s}) \in {\mathbb{Z}}$，不仅数页之内重证 Donaldson 对角化定理，更证明了 Thom 猜想（${\mathbb{CP}}^2$ 中光滑代数曲线在同调类中使亏格极小）。

> [!WARNING] 低维拓扑中的三类常见误区
> 1. **Alexander 多项式盲区**：$\Delta_K(t) = \Delta_K(t^{-1})$ 恒对称，且存在非平凡纽结（如 Kinoshita–Terasaka 11 交叉结）满足 $\Delta_K(t) = 1$；Jones 多项式虽能识别三叶结手性，但仍未知 $V_K(t)=1$ 是否等价于 $K$ 为平凡结。
> 2. **二维与三维刚性鸿沟**：$\Sigma_g$（$g\ge 2$）拥有连续 $6g-6$ 维双曲度量空间，切不可类推至三维——由 Mostow 刚性，闭双曲 $3$-流形根本不存在非平凡的连续双曲度量形变。
> 3. **同胚不蕴含微分同胚**：在 $1,2,3$ 维中，拓扑流形与光滑流形分类等价；自 $4$ 维起二者分裂，单连通 $4$-流形甚至出现 $M_{E_8}$（无光滑结构）与不可数个怪异 ${\mathbb{R}}^4$。

> [!NOTE] 跨卷贯通：辫幺半范畴、量子群与低维几何的统一视野
> Kauffman 括号的展开公理 $\langle \text{交叉} \rangle = A\langle D_0 \rangle + A^{-1}\langle D_\infty \rangle$ 并非孤立的组合技巧：将平面链环沿垂直高度切片，交叉点对应卷一·第 12 章中**辫幺半范畴**的编织同构 $\sigma_{V,W}: V\otimes W \to W\otimes V$，极值杯帽对应刚性对偶的求值与余求值态射，而 R-III 移动正是 Yang–Baxter 方程 $(\sigma\otimes\mathrm{id})(\mathrm{id}\otimes\sigma)(\sigma\otimes\mathrm{id}) = (\mathrm{id}\otimes\sigma)(\sigma\otimes\mathrm{id})(\mathrm{id}\otimes\sigma)$。在代数侧，卷三·第 16 章的量子群 $U_q({\mathfrak{sl}}_2)$ 在基本二维表示上的泛 $R$-矩阵恰好经 Temperley–Lieb 代数实现 Kauffman 括号（取 $q = -A^2$，则 $t = A^{-4} = q^{-2}$、$q^{-1} = -t^{1/2}$，与该章约定一致）。另一方面，三维流形的几何化调用第 6 章的 Ricci 流，而四维光滑不变量则直接架起通往第 15–16 章主丛联络、Yang–Mills 瞬子与 $\mathrm{Spin}^c$ Dirac 算子的桥梁。

## 13.4 拓扑镜像：Jones 多项式状态和与双曲圆盘测地线

——

#### 数值与代码镜像：PD 编码状态和算法与 $\mathbb{D}^2$ 测地等距验证

本节用纯 `numpy` 与 Python 标准库实现两项核心计算：(1) 采用标准平面图编码（PD code）：每个交叉按从入下股出发的逆时针顺序记录四条关联弧 $(a,b,c,d)$，在此约定下无论交叉正负，$A$-平滑恒配对 $(a,b)$ 与 $(c,d)$，$B$-平滑恒配对 $(a,d)$ 与 $(b,c)$。遍历 $2^n$ 个状态并用图连通分支数计算 $|s|$，精确输出扭环平凡结（检验 R-I 不变性）、右手三叶结 $3_1$、左手三叶结 $\overline{3_1}$ 与 $8$ 字结 $4_1$ 的 Laurent 多项式 $V_L(t)$；(2) 对 $\mathbb{D}^2$ 上任意不共直径两点 $z_1, z_2$，解正交圆方程 $2\operatorname{Re}(\bar c z_j) = |z_j|^2 + 1$ 得唯一测地圆弧的圆心 $c$ 与半径 $R = \sqrt{|c|^2 - 1}$，并通过 Cayley 变换验证 $\mathrm{PSL}_2({\mathbb{R}})$ 元素 $M = \begin{pmatrix}2&1\\1&1\end{pmatrix}$ 严格保持双曲距离 (13.1)。

——

```python
import numpy as np
from collections import defaultdict

def pmul(p, q):
    r = defaultdict(int)
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            r[e1 + e2] += c1 * c2
    return {e: c for e, c in r.items() if c}

def padd(p, q):
    r = defaultdict(int, p)
    for e, c in q.items():
        r[e] += c
    return {e: c for e, c in r.items() if c}

def nloops(pairs):
    adj = defaultdict(list)
    for u, v in pairs:
        adj[u].append(v); adj[v].append(u)
    seen, k = set(), 0
    for node in adj:
        if node not in seen:
            k += 1; st = [node]
            while st:
                x = st.pop()
                if x not in seen:
                    seen.add(x); st.extend(adj[x])
    return k

def jones(pd, signs):
    n = len(pd)
    if n == 0:
        return {0: 1}
    d, br = {2: -1, -2: -1}, {}
    for m in range(1 << n):
        pairs, ae = [], 0
        for i, (a, b, c, dd) in enumerate(pd):
            if (m >> i) & 1:
                pairs += [(a, dd), (b, c)]; ae -= 1
            else:
                pairs += [(a, b), (c, dd)]; ae += 1
        t = {ae: 1}
        for _ in range(nloops(pairs) - 1):
            t = pmul(t, d)
        br = padd(br, t)
    w = sum(signs)
    f = pmul(br, {-3 * w: -1 if w % 2 else 1})
    items = sorted(f.items(), reverse=True)
    return {-e // 4: c for e, c in items}

# 扭环平凡结、右手/左手三叶结与 8 字结的 PD 编码
pd_tw = [(0, 0, 1, 1)]
pd_3R = [(0, 4, 1, 3), (4, 2, 5, 1), (2, 0, 3, 5)]
pd_3L = [(0, 3, 1, 4), (4, 1, 5, 2), (2, 5, 3, 0)]
pd_41 = [(3, 1, 4, 0), (7, 5, 0, 4),
         (5, 2, 6, 3), (1, 6, 2, 7)]

V0 = jones(pd_tw, [1])
V3R = jones(pd_3R, [1, 1, 1])
V3L = jones(pd_3L, [-1, -1, -1])
V41 = jones(pd_41, [1, 1, -1, -1])
print("V(0_1,R1) =", V0)
print("V(3_1)    =", V3R)
print("V(3_1*)   =", V3L, "chiral:", V3R != V3L)
print("V(4_1)    =", V41, "sym:",
      V41 == {-k: v for k, v in V41.items()})

def hdist(z1, z2):
    w = abs((z1 - z2) / (1.0 - z1.conjugate() * z2))
    return 2.0 * np.arctanh(w)

def geo_arc(z1, z2):
    A = np.array([[2 * z1.real, 2 * z1.imag],
                  [2 * z2.real, 2 * z2.imag]])
    b = np.array([abs(z1) ** 2 + 1.0, abs(z2) ** 2 + 1.0])
    cx, cy = np.linalg.solve(A, b)
    c = complex(cx, cy)
    return c, np.sqrt(abs(c) ** 2 - 1.0)

def mobius_disk(M, z):
    w = 1j * (1.0 + z) / (1.0 - z)
    w2 = (M[0, 0] * w + M[0, 1]) / (M[1, 0] * w + M[1, 1])
    return (w2 - 1j) / (w2 + 1j)

z1, z2 = 0.2 + 0.3j, -0.5 + 0.4j
c, R = geo_arc(z1, z2)
M = np.array([[2.0, 1.0], [1.0, 1.0]])
d0 = hdist(z1, z2)
d1 = hdist(mobius_disk(M, z1), mobius_disk(M, z2))
orth = abs(c) ** 2 - R ** 2
print(f"arc c={c:.4f}, R={R:.4f}, |c|^2-R^2={orth:.6f}")
print(f"d={d0:.6f}, d_img={d1:.6f}, diff={abs(d0-d1):.2e}")
```

实测运行输出如下（字典键表示 $t$ 的幂次，值为整数系数）：

```text
V(0_1,R1) = {0: 1}
V(3_1)    = {1: 1, 3: 1, 4: -1}
V(3_1*)   = {-4: -1, -3: 1, -1: 1} chiral: True
V(4_1)    = {-2: 1, -1: -1, 0: 1, 1: -1, 2: 1} sym: True
arc c=0.0630+1.8413j, R=1.5474, |c|^2-R^2=1.000000
d=1.744245, d_img=1.744245, diff=8.88e-16
```

输出完全印证理论推导：扭环平凡结经扭数修正后精确化为 $V_{0_1}(t)=1$；右手三叶结 $V_{3_1}(t) = t + t^3 - t^4$ 与左手三叶结 $V_{\overline{3_1}}(t) = t^{-1} + t^{-3} - t^{-4}$ 不等，程序自动判定其具手性；$8$ 字结给出对称多项式 $V_{4_1}(t) = t^{-2} - t^{-1} + 1 - t + t^2$，与其两手性一致。在几何侧，过 $z_1, z_2$ 的测地圆弧满足正交条件 $|c|^2 - R^2 = 1.000000$，经 $\mathrm{PSL}_2({\mathbb{R}})$ 双曲元素 $M$ 映射后，双曲距离 $d_{\mathbb{D}^2} = 1.744245$ 在双精度浮点误差 $8.88\times 10^{-16}$ 内严格不变。

## 本章习题

1. **13.1** **[基础]**  设 $g = \pm\begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{PSL}_2({\mathbb{R}})$ 为 $\mathcal{U}^2$ 的非平凡保定向等距。证明：(a) $|\operatorname{tr} g| > 2$ 当且仅当 $g$ 在边界 $\partial\mathcal{U}^2 = {\mathbb{R}}\cup\{\infty\}$ 上恰有两个相异不动点；(b) 在此情形下，连接两不动点的测地线为 $g$ 的不变轴，且 $g$ 沿该轴的平移长度 $\ell(g) > 0$ 满足 $|\operatorname{tr} g| = 2\cosh(\ell(g)/2)$。
2. **13.2** **[基础]**  设 $G = \langle x, y \mid xyx = yxy \rangle$ 为例 13.7 中的三叶结群。令 $a = xyx$ 与 $b = xy$，证明 $G \cong \langle a, b \mid a^2 = b^3 \rangle$，并由该展示验证 $G$ 的中心非平凡（含 $a^2 = b^3$），再计算其交换化 $G/[G,G]$。
3. **13.3** **[进阶]**  将 $8$ 字结 $4_1$ 表示为 $3$-股辫 $\sigma_1 \sigma_2^{-1} \sigma_1 \sigma_2^{-1}$ 的闭链。通过对首项正交叉 $\sigma_1$ 施加绞纱变换，确定三元组 $(L_+, L_-, L_0)$ 中 $L_-$ 与 $L_0$ 的拓扑类型；先利用绞纱关系求出负 Hopf 链环 $\mathrm{Hopf}_-$ 的 Alexander 与 Jones 多项式，再完整手算 $\Delta_{4_1}(t) = -t + 3 - t^{-1}$ 与 $V_{4_1}(t) = t^{-2} - t^{-1} + 1 - t + t^2$。
4. **13.4** **[进阶]**  对互素整数 $p \ge 1$ 与 $q$，利用例 13.12 中透镜空间 $L(p,q)$ 的亏格 $1$ Heegaard 图 $(T^2, \alpha, \beta)$（$\alpha = \mu$，$\beta = p\lambda + q\mu$）证明 $H_1(L(p,q);{\mathbb{Z}}) \cong {\mathbb{Z}}/p{\mathbb{Z}}$，并验证对 $S^3$ 中平凡结 $0_1$ 施行有理斜率为 $p/q$ 的 Dehn 手术恰好得到 $L(p,q)$。
5. **13.5** **[挑战]**  证明双曲直角六边形存在唯一性命题：任给正实数 $(a,b,c) \in {\mathbb{R}}_{>0}^3$，在 ${\mathbb{H}}^2$ 中存在等距意义下唯一的紧双曲直角六边形，其三条互不相邻边长依次为 $a/2, b/2, c/2$（提示：取测地线 $l$ 上两点 $A,B$，沿垂线分别走距离 $a/2, b/2$ 后再作垂线 $r,s$，分析 $r,s$ 超平行时其唯一公垂线长度 $f(x)$ 关于参数 $x$ 的严格单调连续性及极限值）。由此推算闭曲面 $\Sigma_g$（$g\ge 2$）的裤子数与缝合圈数，解释 $\dim\mathcal{T}(\Sigma_g) = 6g - 6$。
6. **13.6** **[编程]**  编写自包含 Python 程序：(a) 对 $2$-股辫闭链 $\widehat{\sigma_1^m}$ 构造通用 PD 编码并结合 Kauffman 状态和（允许半整数幂）精确计算 $(2,5)$-环面结 $5_1$ 与正 Hopf 链环 $\mathrm{Hopf}_+$ 的 Jones 多项式，验证 $5_1$ 的手性；(b) 对内角为 $(\frac{\pi}{2}, \frac{\pi}{3}, \frac{\pi}{7})$ 的 Hurwitz 双曲三角形，由双曲余弦定理算出三边长并在 $\mathbb{D}^2$ 中放置三顶点，数值验证对边双曲距离及 Gauss–Bonnet 面积 $\frac{\pi}{42}$。
