# 第 16 章 示性类、Spin 旋量丛与 Dirac 算子

> [!TIP] 从曲面 Gauss–Bonnet 到旋量几何：曲率积分的拓扑刚性
> 在二维定向闭曲面 $S^2$ 与 $T^2$ 上，不论如何连续形变黎曼度量，Gauss 曲率密度 $\frac{K}{2\pi}\mathrm{d} A$ 的积分恒锁定于 Euler 示性数 $2$ 与 $0$；而在实射影空间 ${\mathbb{RP}}^n$ 上，单纯看实值曲率甚至无法察觉 $n$ 为偶数时的不可定向障碍（需靠 ${\mathbb{Z}}/2$-系数的第一 Stiefel–Whitney 类 $w_1(T{\mathbb{RP}}^n)=(n+1)\alpha$ 识别）。在可定向流形上，将 $\mathrm{SO}(n)$ 标架丛提升至二重覆叠群 $\mathrm{Spin}(n)$ 的障碍是 $w_2(TM)$。圆周 $S^1$ 上这一障碍自动消失，却仍有两种不同的提升。
>
> 本章沿着两条相互交织的主线推进：前半部分借助 *Chern–Weil 同态*把主丛曲率代入 $\operatorname{Ad}$-不变多项式，给出 Chern、Pontryagin 与 Euler 类的实系数表示，再从拓扑方面引入 Stiefel–Whitney 类与分裂原理，证明它们完全不依赖联络选择；后半部分从 Clifford 代数出发构造 $\mathrm{Spin}(n)$ 双覆叠、旋量丛与 *Atiyah–Singer Dirac 算子* $D$，严格证明核心的 *Lichnerowicz–Weitzenböck 公式* $D^2 = (\nabla^{\mathbb{S}})^*\nabla^{\mathbb{S}} + \frac{1}{4}\operatorname{Scal}$，从而把纯微分几何的正标量曲率条件直接转化为拓扑示性数 $\widehat{A}(M)=0$ 的消失障碍。

## 16.1 Chern–Weil 同态：从曲率不变多项式导出示性类

设 $G$ 为李群（如矩阵李群 $\mathrm{U}(r),\mathrm{SU}(r),\mathrm{O}(r),\mathrm{SO}(r)$），${\mathfrak{g}} = \operatorname{Lie}(G)$ 为其李代数，$\pi\colon P\to M$ 为光滑主 $G$-丛。

> [!NOTE] 定义 16.1（$\operatorname{Ad}$-不变对称多项式）
> 称对称 $k$-重线性映射 $\varphi\colon {\mathfrak{g}}\times\cdots\times{\mathfrak{g}} \to {\mathbb{R}}$（或 ${\mathbb{C}}$）为**$\operatorname{Ad}$-不变对称 $k$-线性形式**，若对一切 $g\in G$ 与 $X_1,\dots,X_k\in{\mathfrak{g}}$ 成立
>
> $$
> \varphi(\operatorname{Ad}_g X_1,\dots,\operatorname{Ad}_g X_k) = \varphi(X_1,\dots,X_k).
> $$
>
> 全体此类映射记为 $I^k({\mathfrak{g}}) \coloneqq \operatorname{Sym}^k({\mathfrak{g}}^*)^G$，其直和 $I^\bullet({\mathfrak{g}}) = \bigoplus_{k\ge 0} I^k({\mathfrak{g}})$ 构成交换分次代数（乘法为对称化张量积）。由极化公式，$\varphi\in I^k({\mathfrak{g}})$ 与其对角齐次 $k$ 次多项式 $P(X) \coloneqq \varphi(X,\dots,X)$ 一一对应。

对任意分次交换代数 $\mathcal{A}$（此处取 $\Omega^\bullet(U)$ 或其交换子代数 $\Omega^{\mathrm{even}}(U)$），任何 $\varphi\in I^k({\mathfrak{g}})$ 唯一扩张为 $\mathcal{A}$-多重线性映射 $\varphi\colon (\Omega^\bullet(U)\otimes{\mathfrak{g}})^k \to \Omega^\bullet(U)$，在可分解元素上定义为

$$
\varphi(\eta_1\otimes X_1,\dots,\eta_k\otimes X_k)
  \coloneqq (\eta_1\wedge\cdots\wedge\eta_k)\,\varphi(X_1,\dots,X_k).
$$

当全部变元均为偶次形式（例如曲率 2-形式）时，偶次外积可交换，故 $\varphi(\alpha_1,\dots,\alpha_k)$ 关于变元置换完全对称。

> [!IMPORTANT] 引理 16.2（无穷小 $\operatorname{Ad}$-不变性）
> 设 $\varphi\in I^k({\mathfrak{g}})$。则对任意 $Y, X_1,\dots,X_k\in{\mathfrak{g}}$，成立
>
> $$
> \sum_{j=1}^k \varphi(X_1,\dots,[Y, X_j],\dots,X_k) = 0. \tag{16.1}
> $$
>
> 进一步，若 $F_1,\dots,F_{k-1}\in\Omega^{\mathrm{even}}(U;{\mathfrak{g}})$ 为偶次形式，$F_k, A\in\Omega^\bullet(U;{\mathfrak{g}})$ 任意，则
>
> $$
> \sum_{j=1}^k \varphi(F_1,\dots,[A\wedge F_j],\dots,F_k) = 0. \tag{16.2}
> $$

**证明.** 对恒等式 $\varphi(\operatorname{Ad}_{\exp(tY)}X_1,\dots,\operatorname{Ad}_{\exp(tY)}X_k) = \varphi(X_1,\dots,X_k)$ 关于 $t$ 在 $t=0$ 处求导即得 (16.1)。对 (16.2)，取可分解元 $A = \alpha\otimes Y$、$F_j = \eta_j\otimes X_j$，其中 $\eta_1,\dots,\eta_{k-1}$ 皆为偶次形式，故 $\alpha$ 跨过 $\eta_1,\dots,\eta_{j-1}$ 时不产生符号因子，每一项均提出共同的外积因子 $\alpha\wedge\eta_1\wedge\cdots\wedge\eta_k$，乘以 (16.1) 左端即得零。 $\blacksquare$

> [!IMPORTANT] 定理 16.3（Chern–Weil 定理）
> 设 $P\to M$ 为主 $G$-丛，$A\in\mathcal{A}(P)$ 为其任意联络（曲率 $F_A\in\Omega^2(M;\operatorname{Ad} P)$），$\varphi\in I^k({\mathfrak{g}})$ 对应多项式 $P(X) = \varphi(X,\dots,X)$。则：
>
> 1. 局部 $2k$-形式 $P(F_\alpha) \coloneqq \varphi(F_\alpha,\dots,F_\alpha)\in\Omega^{2k}(U_\alpha)$ 胶合为底流形 $M$ 上的整体 $2k$-形式 $P(F_A)\in\Omega^{2k}(M)$；
> 2. $P(F_A)$ 是闭形式，即 $\mathrm{d} P(F_A) = 0$；
> 3. 若 $A_0, A_1\in\mathcal{A}(P)$ 为 $P$ 上任意两个联络，令 $C \coloneqq A_1 - A_0 \in \Omega^1(M;\operatorname{Ad} P)$ 及仿射同伦联络 $A_t \coloneqq A_0 + tC$（$t\in[0,1]$），曲率为 $F_t \coloneqq F_{A_t}$，则整体 $(2k-1)$-形式（**Chern–Simons 超越形式**）
>
> $$
> T_\varphi(A_1, A_0) \coloneqq k\int_0^1 \varphi\bigl(C, F_t,\dots,F_t\bigr)\,\mathrm{d} t \in \Omega^{2k-1}(M) \tag{16.3}
> $$
>
>   满足**超越公式**
>
> $$
> P(F_{A_1}) - P(F_{A_0}) = \mathrm{d}\, T_\varphi(A_1, A_0). \tag{16.4}
> $$
>
>   从而 de Rham 上同调类 $[P(F_A)]\in H^{2k}_{\mathrm{dR}}(M)$ 完全不依赖联络 $A$ 的选取。

**证明.** (1) 在交叠 $U_{\alpha\beta}$ 上，由第 15.2 节曲率变换律 $F_\beta = \operatorname{Ad}_{g_{\alpha\beta}^{-1}}F_\alpha$ 与 $\varphi$ 的 $\operatorname{Ad}$-不变性立得

$$
P(F_\beta) = \varphi(\operatorname{Ad}_{g_{\alpha\beta}^{-1}}F_\alpha,\dots,\operatorname{Ad}_{g_{\alpha\beta}^{-1}}F_\alpha) = P(F_\alpha),
$$

故它们拼成整体形式 $P(F_A)\in\Omega^{2k}(M)$。

(2) 在每个 $U_\alpha$ 上，因 $F_\alpha$ 为 2-形式，外微分按 Leibniz 律逐槽作用且不引入负号；代入第二 Bianchi 恒等式 $\mathrm{d} F_\alpha = -[A_\alpha\wedge F_\alpha]$（第 15.2 节），再利用引理 16.2 的 (16.2) 得

$$
\begin{aligned}
\mathrm{d} P(F_\alpha)
  &= \sum_{j=1}^k \varphi(F_\alpha,\dots,\mathrm{d} F_\alpha,\dots,F_\alpha) \\
  &= -\sum_{j=1}^k \varphi(F_\alpha,\dots,[A_\alpha\wedge F_\alpha],\dots,F_\alpha) = 0.
\end{aligned}
$$

(3) 由第 15.1 节，联络空间为仿射空间，故 $A_t = A_0 + tC$ 对所有 $t\in[0,1]$ 均为 $P$ 上联络，且 $C = A_1 - A_0\in\Omega^1(M;\operatorname{Ad} P)$。局部展开 $F_t$ 并对 $t$ 求导：

$$
F_t = F_0 + t\,\mathrm{d}_{A_0}C + \frac{t^2}{2}[C\wedge C]
  \implies \dot F_t = \mathrm{d} C + [A_t\wedge C] = \mathrm{d}_{A_t} C.
$$

由于 $F_t$ 与 $\dot F_t$ 皆为 2-形式，在 $\varphi$ 中完全对称，由微积分基本定理得

$$
P(F_{A_1}) - P(F_{A_0})
  = \int_0^1 \frac{\mathrm{d}}{\mathrm{d} t}\varphi(F_t,\dots,F_t)\,\mathrm{d} t
  = k\int_0^1 \varphi(\dot F_t, F_t,\dots,F_t)\,\mathrm{d} t.
$$

另一方面，对整体 $(2k-1)$-形式 $\varphi(C, F_t,\dots,F_t)$（因 $C, F_t$ 皆按 $\operatorname{Ad}_{g_{\alpha\beta}^{-1}}$ 齐次变换，故整体良定义）求外微分。注意第一槽 $C$ 是 1-形式，外微分跨过 $C$ 到其余 $k-1$ 个槽时带出负号；代入 Bianchi 恒等式 $\mathrm{d} F_t = -[A_t\wedge F_t]$ 得

$$
\begin{aligned}
\mathrm{d}\varphi(C, F_t,\dots,F_t)
  &= \varphi(\mathrm{d} C, F_t,\dots,F_t)
   - \sum_{j=2}^k \varphi(C, F_t,\dots,\mathrm{d} F_t,\dots,F_t) \\
  &= \varphi(\mathrm{d} C, F_t,\dots,F_t)
   + \sum_{j=2}^k \varphi(C, F_t,\dots,[A_t\wedge F_t],\dots,F_t).
\end{aligned}
$$

在引理 16.2 的 (16.2) 中取偶次形式 $F_t,\dots,F_t$ 置于前 $k-1$ 槽、1-形式 $C$ 置于第 $k$ 槽，再将各项的变元重排使 $C$ 或 $[A_t\wedge C]$ 位于首槽（1-形式 $C$ 跨过偶次形式不改符号、跨过 3-形式 $[A_t\wedge F_t]$ 产生一个负号；2-形式 $[A_t\wedge C]$ 移至首槽不改符号）：检验可分解元即得

$$
\varphi([A_t\wedge C], F_t,\dots,F_t)
  - \sum_{j=2}^k \varphi(C, F_t,\dots,[A_t\wedge F_t],\dots,F_t) = 0.
$$

将上式代入外微分展开，立得 $\mathrm{d}\varphi(C, F_t,\dots,F_t) = \varphi(\mathrm{d} C + [A_t\wedge C], F_t,\dots,F_t) = \varphi(\dot F_t, F_t,\dots,F_t)$。关于 $t\in[0,1]$ 积分并乘 $k$ 即证 (16.4)。 $\blacksquare$

> [!IMPORTANT] 推论 16.4（Chern–Weil 环同态与自然性）
> 主 $G$-丛 $P\to M$ 诱导出典范分次代数同态（**Chern–Weil 同态**）
>
> $$
> \mathrm{CW}_P\colon I^\bullet({\mathfrak{g}})\longrightarrow H^{2\bullet}_{\mathrm{dR}}(M),\qquad P\longmapsto [P(F_A)].
> $$
>
> 它满足自然性：对任意光滑映射 $f\colon N\to M$ 有 $\mathrm{CW}_{f^*P} = f^*\circ\mathrm{CW}_P$；特别地，若 $P$ 平凡或允许平坦联络，则由 $G$ 的不变多项式给出的一切正次数示性类在 $H^{>0}_{\mathrm{dR}}(M)$ 中为零。

## 16.2 四大示性类谱系与分裂原理

对复或实向量丛，选取 Hermite 或欧氏度量即将其结构群约化为紧李群 $\mathrm{U}(r)$ 或 $\mathrm{O}(r)$，定向实丛还可进一步约化至 $\mathrm{SO}(r)$；不变多项式环 $I^\bullet({\mathfrak{g}})$ 由极大环面与 Weyl 群不变量完全刻画。下表总览现代几何的四大示性类谱系：

| 示性类 | 丛类型 | 系数环 | 次数 | Chern–Weil 公式与稳定性 |
| --- | --- | --- | --- | --- |
| Chern 类 $c_k$ | 复秩 $r$ | ${\mathbb{Z}}$ | $2k$ | $\det\bigl(I+\frac{i}{2\pi}F\bigr)$；稳定 |
| Pontryagin 类 $p_k$ | 实秩 $r$ | ${\mathbb{Z}}$ | $4k$ | $\det\bigl(I-\frac{1}{2\pi}F\bigr)$；稳定 |
| Euler 类 $e$ | 定向实秩 $2m$ | ${\mathbb{Z}}$ | $2m$ | $\operatorname{Pf}\bigl(\frac{1}{2\pi}F\bigr)$；**不稳定** |
| SW 类 $w_k$ | 实秩 $r$ | ${\mathbb{Z}}/2$ | $k$ | 无曲率表示；稳定 |

> [!NOTE] 定义 16.5（Chern 类）
> 设 $E\to M$ 为秩 $r$ 复向量丛。其**全 Chern 类** $c(E) = 1 + c_1(E) + \cdots + c_r(E) \in H^{2\bullet}(M;{\mathbb{Z}})$ 由四条拓扑公理唯一刻画：
>
> 1. （自然性）$c(f^*E) = f^*c(E)$；
> 2. （Whitney 和公式）$c(E_1\oplus E_2) = c(E_1)\smile c(E_2)$；
> 3. （归一化）对 ${\mathbb{CP}}^n$ 上的超平面线丛 ${\mathcal{O}}(1) = \gamma^{1*}$，有 $c_1({\mathcal{O}}(1)) = h$（其中 $h\in H^2({\mathbb{CP}}^n;{\mathbb{Z}})$ 满足 $\langle h,[{\mathbb{CP}}^1]\rangle = +1$）；
> 4. （次数界）$c_0(E)=1$，且 $k > \operatorname{rank}_{{\mathbb{C}}}E$ 时 $c_k(E)=0$。
>
> 在实系数上同调 $H^{2\bullet}_{\mathrm{dR}}(M)$ 中，任取 Hermite 联络（曲率 $F\in\Omega^2(M;{\mathfrak{u}}(r))$），Chern–Weil 表示为
>
> $$
> c(E) = \left[\det\left(I + \frac{i}{2\pi}F\right)\right] = 1 + \left[\frac{i}{2\pi}\operatorname{tr} F\right] + \cdots. \tag{16.5}
> $$

在秩 $r$ 复向量丛上，特别有 $c_1(E) = \frac{i}{2\pi}\operatorname{tr} F$ 与 $c_2(E) = \frac{1}{8\pi^2}\bigl(\operatorname{tr}(F\wedge F) - (\operatorname{tr} F)^2\bigr)$；对于 $\mathrm{SU}(r)$-丛（$\operatorname{tr} F=0$），$c_2(E) = \frac{1}{8\pi^2}\operatorname{tr}(F\wedge F)$，恰与第 15.3 节的拓扑荷 $k = -\int_M c_2(E)\in{\mathbb{Z}}$ 吻合。

> [!IMPORTANT] 命题 16.6（${\mathbb{CP}}^n$ 的全 Chern 类）
> 在 $H^\bullet({\mathbb{CP}}^n;{\mathbb{Z}}) \cong {\mathbb{Z}}[h]/(h^{n+1})$ 中，复射影空间切丛的全 Chern 类为
>
> $$
> c(T{\mathbb{CP}}^n) = (1 + h)^{n+1}. \tag{16.6}
> $$
>
> 特别地，$c_1(T{\mathbb{CP}}^1) = 2h$，故 $\int_{{\mathbb{CP}}^1} c_1(T{\mathbb{CP}}^1) = +2 = \chi(S^2)$。

**证明.** 考虑 ${\mathbb{CP}}^n$ 上的重言正合列 $0\to S \to \underline{{\mathbb{C}}}^{n+1} \to Q\to 0$，其中 $S = {\mathcal{O}}(-1)$。已知典范同构 $T{\mathbb{CP}}^n \cong \operatorname{Hom}(S, Q) \cong S^*\otimes Q$。将上述正合列与 $S^* = {\mathcal{O}}(1)$ 作张量积，注意到 $S^*\otimes S \cong \underline{{\mathbb{C}}}$ 平凡，得到 Euler 正合列

$$
0 \longrightarrow \underline{{\mathbb{C}}} \longrightarrow {\mathcal{O}}(1)^{\oplus(n+1)} \longrightarrow T{\mathbb{CP}}^n \longrightarrow 0.
$$

由于光滑复向量丛短正合列皆分裂（借 Hermite 正交补），故 $T{\mathbb{CP}}^n \oplus \underline{{\mathbb{C}}} \cong {\mathcal{O}}(1)^{\oplus(n+1)}$。应用 Whitney 和公式及 $c(\underline{{\mathbb{C}}})=1$、$c({\mathcal{O}}(1))=1+h$，立即得 $c(T{\mathbb{CP}}^n) = (1+h)^{n+1}$。 $\blacksquare$

> [!NOTE] 定义 16.7（Pontryagin 类与 Euler 类）
> 1. 设 $E\to M$ 为秩 $r$ 实向量丛。定义其第 $k$ **Pontryagin 类**为
>
> $$
> p_k(E) \coloneqq (-1)^k c_{2k}(E\otimes_{{\mathbb{R}}}{\mathbb{C}}) \in H^{4k}(M;{\mathbb{Z}}). \tag{16.7}
> $$
>
>   因复化丛自共轭 $E\otimes{\mathbb{C}} \cong \overline{E\otimes{\mathbb{C}}}$，而 $c_j(\bar F) = (-1)^j c_j(F)$，故奇 Chern 类 $c_{2k+1}(E\otimes{\mathbb{C}})$ 皆为 2-挠元。在 de Rham 上同调中，取欧氏度量联络（曲率 $F\in\Omega^2(M;{\mathfrak{so}}(r))$），由特征值成对 $\pm i\lambda_j$ 即得
>
> $$
> p(E) = 1 + p_1(E) + \cdots = \left[\det\left(I - \frac{1}{2\pi}F\right)\right], \quad
>     p_1(E) = \left[-\frac{1}{8\pi^2}\operatorname{tr}(F\wedge F)\right].
> $$
> 2. 设 $E\to M$ 为定向偶数秩（$r = 2m$）实向量丛。对 ${\mathfrak{so}}(2m)$ 中反对称矩阵 $A=(a_{ij})$，Pfaffian 定义为 $\operatorname{Pf}(A) \coloneqq \frac{1}{2^m m!}\sum_{\sigma\in S_{2m}}\operatorname{sgn}(\sigma)\,a_{\sigma(1)\sigma(2)}\cdots a_{\sigma(2m-1)\sigma(2m)}$，它是 $\mathrm{SO}(2m)$-不变的 $m$ 次多项式且满足 $\operatorname{Pf}(A)^2 = \det(A)$。定义 $E$ 的**Euler 类**在 $H^{2m}_{\mathrm{dR}}(M)$ 中为
>
> $$
> e(E) \coloneqq \left[\operatorname{Pf}\left(\frac{1}{2\pi}F\right)\right] \in H^{2m}_{\mathrm{dR}}(M). \tag{16.8}
> $$

在整系数上同调中，$e(E)\in H^{2m}(M;{\mathbb{Z}})$ 与第 10.3 节 Thom 类沿零截面的拉回严格一致，满足 $e(E)^2 = p_m(E)$；若将秩 $m$ 复丛 $E$ 视作定向实 $2m$ 丛 $E_{{\mathbb{R}}}$，则 $e(E_{{\mathbb{R}}}) = c_m(E)$。与 Chern/Pontryagin 类不同，Euler 类是*不稳定*的：若 $E$ 存在处处非零截面（即 $E \cong E'\oplus\underline{{\mathbb{R}}}$），则 $e(E)=0$。在二维定向黎曼曲面 $(M^2,g)$ 上，定向标架下曲率矩阵为 $F = \begin{pmatrix} 0 & K\,\mathrm{d} A \\ -K\,\mathrm{d} A & 0 \end{pmatrix}$，于是

$$
e(TM) = \operatorname{Pf}\left(\frac{1}{2\pi}F\right) = \frac{K}{2\pi}\,\mathrm{d} A,
$$

当 $M$ 为闭曲面时，积分即还原经典的 Gauss–Bonnet 定理 $\int_M \frac{K}{2\pi}\mathrm{d} A = \chi(M)$。

> [!NOTE] 定义 16.8（Stiefel–Whitney 类）
> 对任意实向量丛 $E\to M$，其**全 Stiefel–Whitney 类** $w(E) = 1 + w_1(E) + \cdots + w_r(E)\in H^\bullet(M;{\mathbb{Z}}/2)$ 由与定义 16.5 平行的四条公理（系数改为 ${\mathbb{Z}}/2$，次数为 $k$，归一化为 ${\mathbb{RP}}^n$ 上重言实线丛满足 $w_1(\gamma^1) = \alpha\in H^1({\mathbb{RP}}^n;{\mathbb{Z}}/2)$）唯一确定。

前两阶 Stiefel–Whitney 类具有根本的几何障碍意义：

- $w_1(E) = 0 \iff E$ 可定向（$w_1(E)\in H^1(M;{\mathbb{Z}}/2)$ 正是定向二重覆叠的同构类）；
- 在可定向（$w_1(E)=0$）条件下，$w_2(E) = 0 \iff E$ 允许 $\mathrm{Spin}$ 结构（见第 16.3 节）。

#### 例 16.9（${\mathbb{RP}}^n$ 的定向性、$\mathrm{Spin}$ 障碍与非浸入障碍）

与复情形平行，$T{\mathbb{RP}}^n \oplus \underline{{\mathbb{R}}} \cong (\gamma^1)^{\oplus(n+1)}$，故在 $H^\bullet({\mathbb{RP}}^n;{\mathbb{Z}}/2) = ({\mathbb{Z}}/2)[\alpha]/(\alpha^{n+1})$ 中有

$$
w(T{\mathbb{RP}}^n) = (1+\alpha)^{n+1} = \sum_{k=0}^n \binom{n+1}{k}\alpha^k \pmod 2.
$$

由此立得两项经典判据：

1. $w_1(T{\mathbb{RP}}^n) = (n+1)\alpha \pmod 2$，故 ${\mathbb{RP}}^n$ 可定向 $\iff n$ 为奇数；
2. 当 $n$ 为奇数且 $n\ge 3$ 时，$w_2(T{\mathbb{RP}}^n) = \binom{n+1}{2}\alpha^2 \pmod 2$，故 ${\mathbb{RP}}^n$ 允许 $\mathrm{Spin}$ 结构 $\iff \frac{(n+1)n}{2}$ 为偶数 $\iff n \equiv 3 \pmod 4$（例如 ${\mathbb{RP}}^3\cong\mathrm{SO}(3)$ 是 $\mathrm{Spin}$ 的，而 ${\mathbb{RP}}^5$ 虽可定向却非 $\mathrm{Spin}$）。

再看浸入障碍：若 ${\mathbb{RP}}^4$ 可浸入 ${\mathbb{R}}^{4+k}$，则法丛 $\nu$（秩 $k$）满足 $T{\mathbb{RP}}^4\oplus\nu \cong \underline{{\mathbb{R}}}^{4+k}$，从而

$$
w(\nu) = w(T{\mathbb{RP}}^4)^{-1} = (1+\alpha)^{-5} = (1+\alpha)^{-1}\cdot (1+\alpha^4)^{-1} = 1 + \alpha + \alpha^2 + \alpha^3
$$

（因 $\alpha^5=0$ 且 $(1+\alpha)^4 = 1+\alpha^4$）。因 $w_3(\nu) = \alpha^3 \neq 0$，必有 $\operatorname{rank}\nu \ge 3$，故 ${\mathbb{RP}}^4$ *不可能浸入* ${\mathbb{R}}^6$。

> [!WARNING] Chern–Weil 理论看不见挠类与 ${\mathbb{Z}}/2$ 类
> Chern–Weil 同态落于实系数的 de Rham 上同调 $H^{2\bullet}_{\mathrm{dR}}(M)\cong H^{2\bullet}(M;{\mathbb{R}})$，因此一切挠元皆在映射 $H^\bullet(M;{\mathbb{Z}})\to H^\bullet(M;{\mathbb{R}})$ 中被抹去：
>
> - Stiefel–Whitney 类取值于 ${\mathbb{Z}}/2$，完全没有曲率微分形式表示；
> - 存在携带平坦联络（$F=0$）却拓扑非平凡的复线丛（例如 $H^2({\mathbb{RP}}^2;{\mathbb{Z}})\cong{\mathbb{Z}}/2$ 的非零元），其 Chern–Weil 第一 Chern 类为零，但整系数拓扑第一 Chern 类非零；
> - 除 Euler 类外，其余示性类皆为稳定不变量（加平凡丛不变）。例如奇数维球面切丛 $TS^5$ 满足 $TS^5\oplus\underline{{\mathbb{R}}}\cong\underline{{\mathbb{R}}}^6$ 且有处处非零切向量场，故其全部示性类（含 $e(TS^5)=0$）皆为零，但由 Adams 定理 $TS^5$ 仍非平凡。

为系统计算直和、张量积与示性级数，拓扑学提供了一个基本工具：

> [!IMPORTANT] 定理 16.10（分裂原理）
> 对任意秩 $r$ 复向量丛 $E\to M$，存在光滑纤维丛（完全旗丛）$\pi\colon F(E)\to M$，使得：
>
> 1. 上同调拉回映射 $\pi^*\colon H^\bullet(M;{\mathbb{Z}})\hookrightarrow H^\bullet(F(E);{\mathbb{Z}})$ 单射；
> 2. 拉回丛分裂为复线丛直和 $\pi^*E \cong L_1\oplus\cdots\oplus L_r$。
>
> （对实向量丛与 ${\mathbb{Z}}/2$-上同调有完全平行的实旗丛结论。）

**证明.** 先构造射影丛 $\pi_1\colon {\mathbb{P}}(E)\to M$（纤维为 ${\mathbb{CP}}^{r-1}$），其上带重言线丛 $S\subset \pi_1^*E$。取 Hermite 正交补得分裂 $\pi_1^*E \cong S\oplus Q$（$\operatorname{rank} Q = r-1$）。令 $y = c_1(S^*)\in H^2({\mathbb{P}}(E);{\mathbb{Z}})$，则在每条纤维 ${\mathbb{CP}}^{r-1}$ 上 $\{1,y,\dots,y^{r-1}\}$ 构成纤维整上同调的自由 ${\mathbb{Z}}$-基。由 Leray–Hirsch 定理，$H^\bullet({\mathbb{P}}(E);{\mathbb{Z}})$ 是以 $\{1,y,\dots,y^{r-1}\}$ 为基的自由 $H^\bullet(M;{\mathbb{Z}})$-模，特别地 $1$ 为基元保证了 $\pi_1^*\colon H^\bullet(M;{\mathbb{Z}})\hookrightarrow H^\bullet({\mathbb{P}}(E);{\mathbb{Z}})$ 单射。对秩 $r-1$ 的商丛 $Q\to{\mathbb{P}}(E)$ 重复此步骤共 $r-1$ 次，所得总空间即旗丛 $\pi\colon F(E)\to M$，单射复合仍为单射且 $\pi^*E$ 完全分裂为 $r$ 个线丛之和。 $\blacksquare$

记形式 Chern 根 $x_j = c_1(L_j)$（满足 $\prod_{j=1}^r (1+x_j) = c(E)$，即 $c_k(E)$ 为 $x_1,\dots,x_r$ 的第 $k$ 初等对称多项式）。由于 $\pi^*$ 单射，任何用对称幂级数在 $x_1,\dots,x_r$ 中定义的类都唯一写成 $c_k(E)$ 的多项式并下降回 $H^\bullet(M;{\mathbb{Q}})$。由此可直接写出第 19 章 Atiyah–Singer 指标定理所需的四大示性级数：

- **Chern 示性标**（对直和可加、对张量积可乘）：
  
$$
\operatorname{ch}(E) \coloneqq \sum_{j=1}^r e^{x_j} = r + c_1 + \frac{1}{2}(c_1^2 - 2c_2) + \frac{1}{6}(c_1^3 - 3c_1 c_2 + 3c_3) + \cdots;
$$
- **Todd 类**（复向量丛）：
  
$$
\operatorname{td}(E) \coloneqq \prod_{j=1}^r \frac{x_j}{1 - e^{-x_j}} = 1 + \frac{1}{2}c_1 + \frac{1}{12}(c_1^2 + c_2) + \frac{1}{24}c_1 c_2 + \cdots;
$$
- **$\widehat{A}$-类**（实向量丛，形式 Pontryagin 根满足 $p(E)=\prod_j (1+y_j^2)$）：
  
$$
\widehat{A}(E) \coloneqq \prod_{j=1}^m \frac{y_j/2}{\sinh(y_j/2)} = 1 - \frac{1}{24}p_1 + \frac{7p_1^2 - 4p_2}{5760} - \cdots;
$$
- **Hirzebruch $\mathrm{L}$-多项式**（实向量丛）：
  
$$
\mathrm{L}(E) \coloneqq \prod_{j=1}^m \frac{y_j}{\tanh y_j} = 1 + \frac{1}{3}p_1 + \frac{7p_2 - p_1^2}{45} + \cdots.
$$

当空间 $X$ 携带连续李群 $G$-对称作用但该作用存在不动点（非自由作用）时，普通商空间 $X/G$ 往往带有奇点且丢失稳定子信息；借用第 14 章的万有主丛 $EG\to BG$，可构造保持全部对称拓扑信息的等变上同调与局部化积分公式。

> [!NOTE] 定义 16.11（Borel 等变上同调）
> 设拓扑群（或紧李群）$G$ 连续作用于空间 $X$，$EG\to BG$ 为万有主 $G$-丛。定义 $X$ 的**同伦商**（Borel 构造）为伴随纤维丛 $X_G \coloneqq EG\times_G X \coloneqq (EG\times X)/G$（典型纤维为 $X$，底空间为 $BG$），定义 $X$ 的 **Borel 等变上同调**（Borel equivariant cohomology）为
>
> $$
> H^*_G(X; R) \coloneqq H^*\bigl(EG\times_G X;\, R\bigr). \tag{16.9}
> $$

自然投影 $X_G\to BG$ 使 $H^*_G(X;R)$ 成为 $H^*_G(\mathrm{pt};R) = H^*(BG;R)$ 上的分次代数（对环面 $T=(S^1)^r$，有 $H^*_T(\mathrm{pt};{\mathbb{R}})\cong{\mathbb{R}}[u_1,\dots,u_r]$，$|u_j|=2$）；当 $X\to X/G$ 为主 $G$-丛时（例如紧李群在流形上的自由光滑作用），$X_G\to X/G$ 的纤维 $EG$ 可缩，故退化为普通商上同调 $H^*_G(X;R)\cong H^*(X/G;R)$。对紧李群 $G$ 光滑作用于流形 $M$ 的情形，**Cartan 模型**用微分形式显式实现实等变上同调 $H^*_G(M;{\mathbb{R}})$：取 $G$-不变多项式值形式 $\Omega^\bullet_G(M)\coloneqq(\Omega^\bullet(M)\otimes\operatorname{Sym}({\mathfrak{g}}^*))^G$，配等变外微分 $(\mathrm{d}_G\alpha)(X)\coloneqq \mathrm{d}(\alpha(X)) - \iota_{X^\#}(\alpha(X))$（$X\in{\mathfrak{g}}$，满足 $\mathrm{d}_G^2 = -\mathcal{L}_{X^\#}=0$ 于不变形式上）。在此框架下，环面作用上的整体积分可完全局域化到不动点集：

> [!IMPORTANT] 定理 16.12（Atiyah–Bott–Berline–Vergne 局部化定理）
> 设环面 $T=(S^1)^r$ 光滑作用于闭定向流形 $M$，其不动点集分解为连通闭定向子流形之无交并 $M^T = \bigsqcup_F F$（每个分支 $F$ 具有偶数余维及等变法丛 $\nu_F$）。则：
>
> 1. 限制同态 $\iota^*\colon H^*_T(M;{\mathbb{R}})\to H^*_T(M^T;{\mathbb{R}})$ 在将 $H^*_T(\mathrm{pt};{\mathbb{R}})$ 中非零权反演（局部化）后成为同构；
> 2. 对任意等变闭形式（等变上同调类）$\alpha\in H^*_T(M;{\mathbb{R}})$，其在 $M$ 上的积分精确局部化为不动点分支之和：
>
> $$
> \int_M \alpha = \sum_{F\subset M^T} \int_F \frac{\iota_F^*\alpha}{e_T(\nu_F)}, \tag{16.10}
> $$
>
>   其中 $e_T(\nu_F)\in H^{\operatorname{codim} F}_T(F;{\mathbb{R}})$ 为法丛 $\nu_F$ 的等变 Euler 类。

例如，考虑 $S^1={\mathbb{R}}/{\mathbb{Z}}$ 绕 $z$-轴以角速度 $2\pi$ 旋转单位球面 $S^2$（不动点为南北两极 $N,S$，切空间权分别为 $+u,-u$）。记正规化面积形式 $\tilde\omega = \frac{1}{2\pi}\mathrm{d}\theta\wedge\mathrm{d} z$，则 $\mathrm{d}_{S^1}(\tilde\omega + u z) = 0$（此处 $\mathrm{d}_{S^1}=\mathrm{d}-u\,\iota_{2\pi\partial_\theta}$），故对形式级数 $\alpha = e^{\tilde\omega + uz}$ 逐次应用式 (16.10)，得到经典的 Duistermaat–Heckman 精确积分公式：

$$
\int_{S^2} e^{\tilde\omega + uz}
  = \int_{-1}^1 e^{uz}\,\mathrm{d} z
  = \frac{e^u}{+u} + \frac{e^{-u}}{-u}
  = \frac{e^u - e^{-u}}{u}.
$$

## 16.3 Clifford 代数、$\mathrm{Spin}(n)$ 双覆叠、旋量丛与 Dirac 算子

调用卷四第 1 章构造，设 $(V,g)$ 为 $n$ 维实欧氏向量空间。其**Clifford 代数** $\operatorname{C\ell}(V,g)$（简记 $\operatorname{C\ell}_n$）是由 $V$ 生成、受关系

$$
v\cdot w + w\cdot v = -2g(v,w)\cdot 1, \qquad \forall v,w\in V \tag{16.11}
$$

约束的泛结合实代数——即取卷四第 1 章（定义 1.45）中的二次型 $q=-g$，几何记号 $\operatorname{C\ell}(V,g)$ 对应代数记号 $\operatorname{C\ell}(V,-g)$。由泛性质，$v\mapsto -v$ 延拓为对合自同构 $\alpha\colon \operatorname{C\ell}_n\to\operatorname{C\ell}_n$，给出 ${\mathbb{Z}}/2$-分次 $\operatorname{C\ell}_n = \operatorname{C\ell}_n^0 \oplus \operatorname{C\ell}_n^1$；反序映射 $(u_1\cdots u_k)^\flat \coloneqq u_k\cdots u_1$ 为反对合自同构（对应卷四第 1 章的反自同构 $t$）；复合得伴随 $x^\dagger \coloneqq \alpha(x^\flat)$。

> [!NOTE] 定义 16.13（$\mathrm{Pin}(n)$ 群与 $\mathrm{Spin}(n)$ 群）
> $\operatorname{C\ell}_n$ 中由全体单位向量 $u\in S^{n-1}\subset V$（满足 $u^2 = -1$）生成的乘法子群称为 $\mathrm{Pin}(n)$，其偶子群称为**旋量群**：
>
> $$
> \mathrm{Pin}(n) \coloneqq \bigl\{u_1\cdots u_k \mid |u_j|=1\bigr\},\qquad
>   \mathrm{Spin}(n) \coloneqq \mathrm{Pin}(n)\cap\operatorname{C\ell}_n^0.
> $$

> [!IMPORTANT] 命题 16.14（二重覆叠短正合列）
> 扭曲伴随作用 $\lambda(a)(v) \coloneqq \alpha(a)\,v\,a^{-1}$（$a\in\mathrm{Pin}(n),\, v\in V$）保 $V$ 且为正交变换，并给出两条短正合列：
>
> $$
> \begin{aligned}
> 1 &\longrightarrow \{\pm 1\} \longrightarrow \mathrm{Pin}(n) \xrightarrow{\;\lambda\;} \mathrm{O}(n) \longrightarrow 1, \\
>   1 &\longrightarrow \{\pm 1\} \longrightarrow \mathrm{Spin}(n) \xrightarrow{\;\lambda\;} \mathrm{SO}(n) \longrightarrow 1.
> \end{aligned}
> $$

**证明.** 本节采用扭转伴随 $\lambda(a)(v)=\alpha(a)va^{-1}$ 与伴随 $\dagger$（对应卷四第 1 章的未扭转共轭 $ava^{-1}$ 与反自同构 $t$），以便将卷四第 1 章（引理 1.48 与定理 1.49）的构造统一延拓至含奇反射的 $\mathrm{Pin}(n)$。对单位向量 $u\in S^{n-1}$，因 $\alpha(u) = -u = u^{-1}$，由卷四第 1 章（引理 1.48）立得 $\lambda(u)(v) = (-u)v(-u) = -u v u^{-1} = R_u(v)$，正是关于超平面 $u^\perp$ 的正交反射 $R_u\in\mathrm{O}(n)$（且对任意 $a=u_1\cdots u_k\in\mathrm{Pin}(n)$ 均有 $a^\dagger a = (-u_k)\cdots(-u_1)u_1\cdots u_k = 1$）。由 Cartan–Dieudonné 定理（任意正交变换为有限个反射之积），$\lambda\colon\mathrm{Pin}(n)\to\mathrm{O}(n)$ 满射；又因 $\det R_u = -1$，偶数个反射恰构成 $\mathrm{SO}(n)$，故 $\lambda(\mathrm{Spin}(n)) = \mathrm{SO}(n)$。

对于核 $\ker\lambda$：任取 $a = u_1\cdots u_k\in\ker\lambda\subset\mathrm{Pin}(n)$，由 $\det\lambda(a) = (-1)^k = 1$ 迫使 $k$ 为偶数，从而 $a\in\mathrm{Spin}(n)\subset\operatorname{C\ell}_n^0$。在偶部 $\mathrm{Spin}(n)$ 上，$\alpha(a)=a$ 且 $a^\dagger = a^\flat = t(a)$，故 $\lambda|_{\mathrm{Spin}(n)}$ 与卷四第 1 章（定理 1.49）中的未扭转共轭完全重合，直接得出 $\ker\lambda = \{\pm 1\}\subset\mathrm{Spin}(n)$。 $\blacksquare$

> [!IMPORTANT] 定理 16.15（$\mathrm{Spin}(n)$ 的连通性、单连通性与低维同构）
> 当 $n\ge 2$ 时 $\mathrm{Spin}(n)$ 连通；当 $n\ge 3$ 时 $\mathrm{Spin}(n)$ 单连通，从而 $\lambda\colon\mathrm{Spin}(n)\to\mathrm{SO}(n)$ 是万有覆叠。低维有典范李群同构：
>
> $$
> \mathrm{Spin}(2)\cong \mathrm{U}(1),\quad \mathrm{Spin}(3)\cong \mathrm{SU}(2)\cong S^3,\quad \mathrm{Spin}(4)\cong \mathrm{SU}(2)\times\mathrm{SU}(2).
> $$

**证明.** 取标准正交基向量 $e_1,e_2$，考虑 $\mathrm{Spin}(n)$ 中的光滑曲线

$$
\gamma(t) \coloneqq (\cos t\,e_1 + \sin t\,e_2)(-e_1) = \cos t + \sin t\,e_1 e_2,\qquad t\in[0,\pi].
$$

显然 $\gamma(0)=1$ 而 $\gamma(\pi)=-1$，故纤维 $\{\pm 1\}$ 位于同一连通分支；因底空间 $\mathrm{SO}(n)$ 连通（$n\ge 2$），故二重覆叠总空间 $\mathrm{Spin}(n)$ 连通。

再证 $n\ge 3$ 时 $\pi_1(\mathrm{SO}(n))\cong{\mathbb{Z}}/2$：当 $n=3$ 时，在四元数体中取 $\operatorname{C\ell}_3^0\cong{\mathbb{H}}$（$e_2 e_3\mapsto\mathbf{i}$ 等），$\mathrm{Spin}(3) = S^3\cong\mathrm{SU}(2)$ 单连通，故 $\mathrm{SO}(3)\cong S^3/\{\pm 1\} = {\mathbb{RP}}^3$ 满足 $\pi_1(\mathrm{SO}(3))\cong{\mathbb{Z}}/2$。对 $n\ge 4$，利用主纤维丛 $\mathrm{SO}(n-1)\hookrightarrow\mathrm{SO}(n)\to S^{n-1}$ 的同伦长正合列：

$$
\pi_2(S^{n-1}) \longrightarrow \pi_1(\mathrm{SO}(n-1)) \longrightarrow \pi_1(\mathrm{SO}(n)) \longrightarrow \pi_1(S^{n-1}).
$$

因 $n-1\ge 3$，有 $\pi_2(S^{n-1}) = \pi_1(S^{n-1}) = 0$，由归纳法即得 $\pi_1(\mathrm{SO}(n))\cong\pi_1(\mathrm{SO}(3))\cong{\mathbb{Z}}/2$。既然 $\mathrm{Spin}(n)$ 是 $\mathrm{SO}(n)$ 的连通二重覆叠，覆盖空间理论推出 $\pi_1(\mathrm{Spin}(n)) = 0$。

对低维同构：$n=2$ 与 $n=3$ 时的 $\mathrm{Spin}(2)\cong\mathrm{U}(1)$（$\gamma(t)\mapsto e^{it}$，$\lambda$ 为 $z\mapsto z^2$）及 $\mathrm{Spin}(3)\cong S^3\cong\mathrm{SU}(2)$ 衔接卷四第 1 章（定理 1.49）的构造；$n=4$ 时，体积元 $\omega = e_1 e_2 e_3 e_4$ 满足 $\omega^2 = 1$ 且在 $\operatorname{C\ell}_4^0$ 中中心，从而投影算子 $p_\pm = \frac{1}{2}(1\pm\omega)$ 把 $\operatorname{C\ell}_4^0$ 分裂为 ${\mathbb{H}}\oplus{\mathbb{H}}$，进而给出 $\mathrm{Spin}(4)\cong\mathrm{Sp}(1)\times\mathrm{Sp}(1)\cong\mathrm{SU}(2)\times\mathrm{SU}(2)$。 $\blacksquare$

> [!NOTE] 定义 16.16（$\mathrm{Spin}$ 结构与 $\mathrm{Spin}^c$ 结构）
> 设 $(M,g)$ 为定向 $n$ 维黎曼流形，$F_{\mathrm{SO}}(M)\to M$ 为其定向标准正交标架丛。
>
> 1. $M$ 上的一个**$\mathrm{Spin}$ 结构**是一个主 $\mathrm{Spin}(n)$-丛 $P_{\mathrm{Spin}}\to M$ 连同覆盖 $\mathrm{id}_M$ 的二重覆叠映射 $\Lambda\colon P_{\mathrm{Spin}}\to F_{\mathrm{SO}}(M)$，使其与群同态 $\lambda\colon\mathrm{Spin}(n)\to\mathrm{SO}(n)$ 等变：$\Lambda(p\cdot a) = \Lambda(p)\cdot\lambda(a)$。
> 2. 定义复旋量群 $\mathrm{Spin}^c(n) \coloneqq (\mathrm{Spin}(n)\times\mathrm{U}(1))/\{\pm(1,1)\}$，其自然同态 $\lambda^c\colon\mathrm{Spin}^c(n)\to\mathrm{SO}(n)\times\mathrm{U}(1)$ 由 $[a,z]\mapsto(\lambda(a), z^2)$ 给出。$M$ 上的一个**$\mathrm{Spin}^c$ 结构**是 $F_{\mathrm{SO}}(M)$ 向 $\mathrm{Spin}^c(n)$ 的结构群提升 $P_{\mathrm{Spin}^c}\to F_{\mathrm{SO}}(M)$。

从短正合列 $1\to{\mathbb{Z}}/2\to\mathrm{Spin}(n)\to\mathrm{SO}(n)\to 1$ 诱导的 Čech 上同调长正合列可知：定向流形 $M$ 存在 $\mathrm{Spin}$ 结构当且仅当 $w_2(TM) = 0 \in H^2(M;{\mathbb{Z}}/2)$；一旦存在，全体不同构的 $\mathrm{Spin}$ 结构构成 $H^1(M;{\mathbb{Z}}/2)$-主齐性空间（torsor）。例如：$S^1$ 有 $|H^1(S^1;{\mathbb{Z}}/2)|=2$ 种 $\mathrm{Spin}$ 结构，$T^2$ 有 $4$ 种，$S^n$（$n\ge 2$）有唯一一种，而 ${\mathbb{CP}}^2$ 因 $w_2(T{\mathbb{CP}}^2)\equiv c_1(T{\mathbb{CP}}^2)=3h\not\equiv 0\pmod 2$ 不存在 $\mathrm{Spin}$ 结构。相比之下，$\mathrm{Spin}^c$ 结构的存在条件放宽为“$w_2(TM)$ 是某个整上同调类 $c\in H^2(M;{\mathbb{Z}})$ 的模 2 约化”——特别地，一切殆复流形（取 $c=c_1(TM)$）以及一切定向四维流形皆拥有 $\mathrm{Spin}^c$ 结构，这正是第 13.3 节 Seiberg–Witten 规范理论适用于定向四维流形的拓扑基础。

下设 $(M,g)$ 具有给定的 $\mathrm{Spin}$ 结构 $P_{\mathrm{Spin}}\to M$。复化 Clifford 代数满足 $\operatorname{C\ell}_{2m}\otimes{\mathbb{C}} \cong \operatorname{End}_{{\mathbb{C}}}(\Delta_{2m})$（$\dim_{{\mathbb{C}}}\Delta_{2m} = 2^m$）及 $\operatorname{C\ell}_{2m+1}\otimes{\mathbb{C}} \cong \operatorname{End}_{{\mathbb{C}}}(\Delta_{2m+1})\oplus\operatorname{End}_{{\mathbb{C}}}(\Delta_{2m+1})$（$\dim_{{\mathbb{C}}}\Delta_{2m+1} = 2^m$）。限制到 $\mathrm{Spin}(n)$ 即得复**旋量表示** $\Delta_n$（带 $\mathrm{Spin}(n)$-不变 Hermite 内积使 Clifford 乘法反自伴：$\langle v\cdot\psi,\phi\rangle = -\langle\psi,v\cdot\phi\rangle$）。当 $n=2m$ 为偶数时，复手征算子 $\Gamma \coloneqq i^m e_1\cdots e_{2m}$ 满足 $\Gamma^2 = 1$、与 $\mathrm{Spin}(2m)$ 交换且与任意向量 $v\in{\mathbb{R}}^{2m}$ 反交换，由此将 $\Delta_{2m}$ 分解为正负手征旋量 $\Delta_{2m} = \Delta_{2m}^+ \oplus \Delta_{2m}^-$。

> [!NOTE] 定义 16.17（旋量丛、Spin 联络与 Dirac 算子）
> 伴随复向量丛 $\mathbb{S} \coloneqq P_{\mathrm{Spin}}\times_\Delta \Delta_n \to M$ 称为**复旋量丛**（偶维时分裂为 $\mathbb{S} = \mathbb{S}^+\oplus\mathbb{S}^-$）。由第 15.1 节，将 $F_{\mathrm{SO}}(M)$ 上的 Levi-Civita 联络 1-形式 $\omega_{\mathrm{LC}}$ 经二重覆叠拉回至 $P_{\mathrm{Spin}}$ 得主 Spin 联络 $\Lambda^*\omega_{\mathrm{LC}}$，经李代数同构 $\rho\colon{\mathfrak{so}}(n)\xrightarrow{\sim}{\mathfrak{spin}}(n)\subset\operatorname{C\ell}_n^0$（$\rho(A) = \frac{1}{4}\sum_{k,\ell}\langle Ae_k,e_\ell\rangle e_k e_\ell$）在 $\mathbb{S}$ 上诱导出**Spin 联络** $\nabla^{\mathbb{S}}$：在局部正交标架 $\{e_i\}$ 下，
>
> $$
> \nabla^{\mathbb{S}}_X \psi = X(\psi) + \frac{1}{4}\sum_{k,\ell=1}^n \langle \nabla^{\mathrm{LC}}_X e_k, e_\ell\rangle\, e_k\cdot e_\ell\cdot\psi. \tag{16.12}
> $$
>
> 定义一阶线性微分算子（**Atiyah–Singer Dirac 算子**）$D\colon \Gamma(M,\mathbb{S})\to\Gamma(M,\mathbb{S})$ 为
>
> $$
> D\psi \coloneqq \sum_{i=1}^n e_i\cdot \nabla^{\mathbb{S}}_{e_i}\psi. \tag{16.13}
> $$

容易验证 $D$ 的定义与正交标架 $\{e_i\}$ 无关，当 $n$ 偶时 $D$ 互换手征分量（$D^\pm\colon\Gamma(\mathbb{S}^\pm)\to\Gamma(\mathbb{S}^\mp)$），且 $\nabla^{\mathbb{S}}$ 与 Hermite 度量及 Clifford 乘法均相容：$\nabla^{\mathbb{S}}_X(Y\cdot\psi) = (\nabla^{\mathrm{LC}}_X Y)\cdot\psi + Y\cdot\nabla^{\mathbb{S}}_X\psi$。此外，在闭流形 $M$ 上 $D$ 是形式自伴的：固定 $x_0\in M$ 并取在 $x_0$ 处同步的标准正交标架（$(\nabla^{\mathrm{LC}}_{e_i}e_j)(x_0)=0$），定义向量场 $V$ 使 $\langle V, X\rangle = \langle X\cdot\psi,\phi\rangle$，则 $\operatorname{div} V = \langle D\psi,\phi\rangle - \langle\psi,D\phi\rangle$，由散度定理即得 $(D\psi,\phi)_{L^2} = (\psi,D\phi)_{L^2}$。

> [!IMPORTANT] 定理 16.18（Lichnerowicz–Weitzenböck 公式）
> 在任意 $\mathrm{Spin}$ 黎曼流形 $(M,g)$ 上，Dirac 算子 $D$ 的平方与旋量联络 Laplacian $(\nabla^{\mathbb{S}})^*\nabla^{\mathbb{S}}$ 之差恰好等于标量曲率的四分之一：
>
> $$
> D^2 = (\nabla^{\mathbb{S}})^*\nabla^{\mathbb{S}} + \frac{1}{4}\operatorname{Scal}. \tag{16.14}
> $$

**证明.** 固定任意点 $x_0\in M$，取 $x_0$ 邻域内的标准正交标架 $\{e_1,\dots,e_n\}$ 使其在 $x_0$ 同步：$(\nabla^{\mathrm{LC}}_{e_i}e_j)(x_0) = 0$（从而 $[e_i,e_j](x_0)=0$）。下述计算均在 $x_0$ 点进行，记 $\nabla = \nabla^{\mathbb{S}}$。由 Clifford 相容性与 $(\nabla^{\mathrm{LC}}_{e_i}e_j)(x_0)=0$ 得

$$
D^2\psi = \sum_{i,j=1}^n e_i\cdot\nabla_{e_i}(e_j\cdot\nabla_{e_j}\psi)
          = \sum_{i,j=1}^n e_i e_j\cdot\nabla_{e_i}\nabla_{e_j}\psi.
$$

拆分为对角项 $i=j$ 与非对角项 $i\neq j$：

- $i=j$ 时，$e_i^2 = -1$，故给出 $-\sum_{i=1}^n \nabla_{e_i}\nabla_{e_i}\psi = (\nabla^*\nabla\psi)(x_0)$（验证：对任意 $\phi\in\Gamma_c(\mathbb{S})$，在同步标架下 $\sum_i e_i\langle\nabla_{e_i}\psi,\phi\rangle = \sum_i\langle\nabla_{e_i}\nabla_{e_i}\psi,\phi\rangle + \langle\nabla\psi,\nabla\phi\rangle$）；
- $i\neq j$ 时，$e_i e_j = -e_j e_i$ 且 $[e_i,e_j](x_0)=0$，故
  
$$
\sum_{i\neq j} e_i e_j\cdot\nabla_{e_i}\nabla_{e_j}\psi
    = \frac{1}{2}\sum_{i,j=1}^n e_i e_j\cdot R^{\mathbb{S}}(e_i,e_j)\psi.
$$

下面计算曲率项 $\mathcal{R}\psi \coloneqq \frac{1}{2}\sum_{i,j} e_i e_j\cdot R^{\mathbb{S}}(e_i,e_j)\psi$。因为主 Spin 联络由 Levi-Civita 联络经 $\rho\colon{\mathfrak{so}}(n)\xrightarrow{\sim}{\mathfrak{spin}}(n)$ 提升，其曲率必为 $R^{\mathbb{S}}(X,Y) = \rho(R(X,Y)) = \frac{1}{4}\sum_{k,\ell} \langle R(X,Y)e_k,e_\ell\rangle\,e_k e_\ell$（直接验证 $[\rho(A), e_m] = A e_m$）。记 $R_{ijk\ell} \coloneqq \langle R(e_i,e_j)e_k,e_\ell\rangle$（按本卷约定，单位 $S^n$ 上 $R_{ijji}=+1$，$\operatorname{Ric}(e_i,e_\ell) = \sum_j R_{ji\ell j} = \sum_j R_{ijj\ell}$，$\operatorname{Scal} = \sum_i \operatorname{Ric}(e_i,e_i)$），代入得

$$
\mathcal{R} = \frac{1}{8}\sum_{i,j,k,\ell=1}^n R_{ijk\ell}\, e_i e_j e_k e_\ell.
$$

对每个固定的 $\ell$，将三重和 $\sum_{i,j,k} R_{ijk\ell}\,e_i e_j e_k$ 分四种指标情形计算：

1. $i,j,k$ 两两相异：因 $e_j e_k e_i = e_i e_j e_k$ 在轮换下不变，由第一 Bianchi 恒等式 $R_{ijk\ell}+R_{jki\ell}+R_{kij\ell}=0$，此部分求和严格为零；
2. $i=j$：因 $R_{iik\ell}=0$，贡献为零；
3. $j=k$（$i\neq j$）：$e_i e_j^2 = -e_i$，贡献 $-\sum_{i,j} R_{ijj\ell}\,e_i$；
4. $i=k$（$i\neq j$）：$e_i e_j e_i = -e_i^2 e_j = +e_j$，由 $R_{iji\ell}=-R_{jii\ell}$ 并互换哑指标 $i\leftrightarrow j$，亦贡献 $-\sum_{i,j} R_{ijj\ell}\,e_i$。

合并四项并认出 $\sum_j R_{ijj\ell} = \operatorname{Ric}(e_i,e_\ell)$，得到 $\sum_{i,j,k} R_{ijk\ell}\,e_i e_j e_k = -2\sum_i \operatorname{Ric}(e_i,e_\ell)\,e_i$。右乘 $e_\ell$ 对 $\ell$ 求和，再利用 $\operatorname{Ric}(e_i,e_\ell)$ 的对称性与 Clifford 关系 $e_i e_\ell + e_\ell e_i = -2\delta_{i\ell}$：

$$
\begin{aligned}
\mathcal{R}
  &= -\frac{1}{4}\sum_{i,\ell=1}^n \operatorname{Ric}(e_i,e_\ell)\,e_i e_\ell \\
  &= -\frac{1}{8}\sum_{i,\ell=1}^n \operatorname{Ric}(e_i,e_\ell)(e_i e_\ell + e_\ell e_i)
   = \frac{1}{4}\sum_{i=1}^n \operatorname{Ric}(e_i,e_i) = \frac{1}{4}\operatorname{Scal}.
\end{aligned}
$$

这就完整证明了 $D^2\psi = \nabla^*\nabla\psi + \frac{1}{4}\operatorname{Scal}\cdot\psi$。 $\blacksquare$

> [!IMPORTANT] 推论 16.19（Lichnerowicz 消失定理）
> 设 $(M,g)$ 为闭连通 $\mathrm{Spin}$ 流形。若其标量曲率满足 $\operatorname{Scal} \ge 0$ 且不恒为零，则不存在非零调和旋量（$\ker D = \{0\}$）。特别地，当 $\dim M = 4k$ 时手征 Dirac 算子指标为零：$\operatorname{ind}(D^+) = 0$，从而由第 19 章 Atiyah–Singer 指标定理必有拓扑不变量 $\widehat{A}(M) = 0$。

**证明.** 设 $\psi\in\ker D$，则 $D^2\psi = 0$。由定理 16.18 及形式自伴性对 $\langle D^2\psi,\psi\rangle = 0$ 在闭流形 $M$ 上积分：

$$
0 = \int_M \|D\psi\|^2\,\mathrm{d}\operatorname{Vol}
    = \int_M \left(\|\nabla^{\mathbb{S}}\psi\|^2 + \frac{1}{4}\operatorname{Scal}\,\|\psi\|^2\right)\mathrm{d}\operatorname{Vol}.
$$

被积两项均非负，故处处有 $\nabla^{\mathbb{S}}\psi \equiv 0$ 且 $\operatorname{Scal}\cdot\|\psi\|^2 \equiv 0$。由 $\nabla^{\mathbb{S}}\psi \equiv 0$ 及度量相容性，$\mathrm{d}(\|\psi\|^2) = 2\Re\langle\nabla^{\mathbb{S}}\psi,\psi\rangle = 0$，即 $\|\psi\|$ 在连通流形 $M$ 上为常数。又存在点 $x_0\in M$ 使 $\operatorname{Scal}(x_0)>0$，从而 $\|\psi(x_0)\|=0$，故 $\psi \equiv 0$。 $\blacksquare$

这一推论给出了明确的非存在性障碍：例如 K3 曲面是紧单连通 $\mathrm{Spin}$ 四维流形，其 $\widehat{A}(\mathrm{K3}) = -\frac{1}{24}p_1(\mathrm{K3}) = 2 \neq 0$，因此 K3 曲面上*不可能赋予任何正标量曲率黎曼度量*。

Lichnerowicz–Weitzenböck 公式 (16.14) 不仅统治着紧致流形上的正标量曲率障碍，也在非紧渐近平坦流形上给出了广义相对论核心定理——**正质量定理**（positive mass theorem）的简短旋量证明。衔接第 6 章的广义相对论背景，称完备 $n$ 维（$n\ge 3$）黎曼流形 $(M^n, g)$ 是**渐近平坦的**（asymptotically flat），若除去紧集 $K\subset M$ 后存在微分同胚 $M\setminus K \cong {\mathbb{R}}^n\setminus B_{R_0}(0)$，在该渐近欧氏坐标系下度规满足 $g_{ij}(x) = \delta_{ij} + O(r^{-\tau})$、$\partial g_{ij} = O(r^{-\tau-1})$、$\partial^2 g_{ij} = O(r^{-\tau-2})$（衰减阶 $\tau > \frac{n-2}{2}$）且 $\operatorname{Scal}_g\in L^1(M)$。记单位球面面积 $\omega_{n-1}=\operatorname{Area}(S^{n-1})$，定义孤立引力系统的 **ADM 质量**（Arnowitt–Deser–Misner mass）为无穷远球面通量极限：

$$
m_{\mathrm{ADM}}(M,g) \coloneqq \frac{1}{2(n-1)\omega_{n-1}}
  \lim_{R\to\infty}\int_{S_R} \sum_{i,j=1}^n \bigl(\partial_j g_{ij} - \partial_i g_{jj}\bigr)\,\nu^i\,\mathrm{d} A \tag{16.15}
$$

（三维物理情形 $n=3$ 时常数分母为 $16\pi$，对空间 Schwarzschild 度规 $g_{ij}=(1+\frac{M}{2r})^4\delta_{ij}$ 直接算出 $m_{\mathrm{ADM}} = M$）。

> [!IMPORTANT] 定理 16.20（正质量定理与 Witten 旋量证明）
> 设 $(M^n, g)$（$n\ge 3$）为完备渐近平坦的 $\mathrm{Spin}$ 黎曼流形（特别地，一切可定向三维流形均自动为 $\mathrm{Spin}$ 流形）。若其标量曲率处处非负 $\operatorname{Scal}_g \ge 0$，则必有
>
> $$
> m_{\mathrm{ADM}}(M, g) \ge 0.
> $$
>
> 进一步，等号 $m_{\mathrm{ADM}}(M, g) = 0$ 成立当且仅当 $(M, g)$ 全局等距于平坦欧氏空间 $({\mathbb{R}}^n, \delta)$。

**Witten 旋量证明骨架.** 在渐近欧氏端上任选一个模长为 $1$ 的常值旋量 $\psi_0$，并用截断函数将其光滑延拓为 $M$ 上的全局旋量 $\tilde\psi_0$。由渐近平坦衰减条件 $\partial g_{ij} = O(r^{-\tau-1})$ 与 $\tau > \frac{n-2}{2}$ 可知 $D\tilde\psi_0 \in L^2(\mathbb{S})$；令紧支光滑旋量在 Dirichlet 范数 $\|\phi\|_{\mathcal{H}} \coloneqq \|\nabla^{\mathbb{S}}\phi\|_{L^2}$ 下完备化为 Hilbert 空间 $\mathcal{H}$。因 $\operatorname{Scal}_g \ge 0$ 且 $\operatorname{Scal}_g = O(r^{-\tau-2})$，结合定理 16.18 的 Lichnerowicz 恒等式与渐近平坦端上的 Hardy 不等式，可得强制下界 $\|D\phi\|_{L^2}^2 \ge \|\nabla^{\mathbb{S}}\phi\|_{L^2}^2$ 及连续上界，从而双线性型 $B(\phi,\eta) \coloneqq \langle D\phi, D\eta\rangle_{L^2}$ 在 $\mathcal{H}$ 上既连续又强制。由 Lax–Milgram 定理，存在唯一 $\phi \in \mathcal{H}$ 使 $\langle D\phi + D\tilde\psi_0, D\eta\rangle_{L^2} = 0$ 对一切 $\eta \in \mathcal{H}$ 成立。记 $u \coloneqq D(\tilde\psi_0 + \phi) \in L^2(\mathbb{S})$，则 $u$ 弱满足 $Du = 0$，由椭圆正则性知 $u$ 光滑。取在 $B_R$ 上恒为 $1$、在 $B_{2R}$ 外为零且 $|\mathrm{d}\chi_R|\le C/R$ 的截断函数。对 $\chi_Ru$ 应用 Lichnerowicz 恒等式，有 $\|\nabla^{\mathbb{S}}(\chi_Ru)\|_{L^2}\le\|D(\chi_Ru)\|_{L^2}\le C\|u\|_{L^2}/R$。令 $R\to\infty$ 得 $\nabla^{\mathbb{S}}u \equiv 0$，结合流形无限体积与 $u \in L^2$ 迫使 $u \equiv 0$；同样的论证表明 $D\colon\mathcal H\to L^2$ 的闭像具有零正交补，故 $D$ 为同构。由此得到唯一调和旋量 $\psi \coloneqq \tilde\psi_0 + \phi \in \Gamma(\mathbb{S})$ 满足 $D\psi = 0$。必要时降低衰减阶使 $\frac{n-2}{2}<\tau<n-1$，由渐近端上的加权椭圆估计可得 $\phi=O(r^{-\tau})$、$\partial\phi=O(r^{-\tau-1})$。

定义实向量场 $W\in{\mathfrak{X}}(M)$ 使对任意切向量 $X$ 有 $\langle W, X\rangle \coloneqq \operatorname{Re}\langle \nabla^{\mathbb{S}}_X \psi + X\cdot D\psi,\,\psi\rangle$。在每点取同步标准正交标架 $\{e_i\}$，利用 Clifford 乘法的反自伴性直接求散度：

$$
\operatorname{div} W = \operatorname{Re}\bigl\langle \bigl(D^2 - (\nabla^{\mathbb{S}})^*\nabla^{\mathbb{S}}\bigr)\psi,\,\psi\bigr\rangle
  + |\nabla^{\mathbb{S}}\psi|^2 - |D\psi|^2.
$$

代入 Lichnerowicz 公式 (16.14)（$D^2 - (\nabla^{\mathbb{S}})^*\nabla^{\mathbb{S}} = \frac{1}{4}\operatorname{Scal}$）及 $D\psi=0$，在半径为 $R$ 的大球域 $B_R$ 上积分并应用散度定理：

$$
\int_{S_R} \langle W, \nu\rangle\,\mathrm{d} A
  = \int_{B_R} \left(|\nabla^{\mathbb{S}}\psi|^2 + \frac{1}{4}\operatorname{Scal}\,|\psi|^2\right)\mathrm{d}\operatorname{Vol}_g.
$$

在渐近端记 $h_{ij}=g_{ij}-\delta_{ij}$，取由 $g^{-1/2}$ 给出的标准正交标架。在相应的旋量平凡化下，以 $c_i$ 表示第 $i$ 个标架向量的 Clifford 乘法。将式 (16.12) 展开至一阶，得

$$
\begin{aligned}
W_i&=\frac{|\psi_0|^2}{4}\sum_j(\partial_j h_{ij}-\partial_i h_{jj})
       +\sum_j\partial_j B_{ij}+O(r^{-2\tau-1}),
  \\
  B_{ij}&=\Re\langle(\delta_{ij}+c_ic_j)\phi,\psi_0\rangle .
\end{aligned}
$$

由 Clifford 关系 $B_{ij}=-B_{ji}$，将 $B$ 截断延拓至欧氏球内，即知第二项穿过球面的欧氏通量为零。把度规法向与面积元换为欧氏量引入的误差连同余项均为 $O(R^{n-2-2\tau})$，趋于零。故令 $R\to\infty$ 即得 **Witten 质量恒等式**：

$$
\frac{n-1}{2}\omega_{n-1}\,m_{\mathrm{ADM}}\,|\psi_0|^2
  = \int_M \left(|\nabla^{\mathbb{S}}\psi|^2 + \frac{1}{4}\operatorname{Scal}\,|\psi|^2\right)\mathrm{d}\operatorname{Vol}_g \ge 0 \tag{16.16}
$$

（$n=3$ 时左端为 $4\pi m_{\mathrm{ADM}}|\psi_0|^2$）。因右端非负，立得 $m_{\mathrm{ADM}}\ge 0$。若 $m_{\mathrm{ADM}}=0$，则由式 (16.16) 迫使 $\nabla^{\mathbb{S}}\psi\equiv 0$；令 $\psi_0$ 遍历无穷远旋量空间的一组基，便得到满秩的全局平行旋量标架，从而流形完整群平凡、曲率张量恒零，结合完备性与渐近平坦性即得 $(M,g)\cong({\mathbb{R}}^n,\delta)$。 $\blacksquare$

> [!NOTE] 从曲率多项式到指标定理：示性类与旋量分析的汇流
> 本章完成了第五卷中微分几何与代数拓扑的深度交汇：
>
> - **两条示性类路径**：Chern–Weil 理论以局部曲率积分计算实系数示性类（$c, p, e$），直通物理规范场与量子反常；分类空间与分裂原理则覆盖整系数与 ${\mathbb{Z}}/2$ 挠类（$w_1, w_2$），精准控制定向性与 $\mathrm{Spin}/\mathrm{Spin}^c$ 提升障碍。
> - **通向第 19 章指标定理**：定理 16.18 与推论 16.19 已展示 Dirac 算子零空间受局部曲率控制；第 19 章将陈述 $\operatorname{ind}(D^+) = \int_M \widehat{A}(TM)$（以及扭曲版 $\int_M \widehat{A}(TM)\operatorname{ch}(E)$）并给出热核证明的框架，把分析指标、示性类与几何曲率最终统合在同一等式中。

## 16.4 数值实验：二维环面布里渊区的格点 Berry 曲率与第一 Chern 数

凝聚态拓扑绝缘体为 Chern–Weil 理论提供了最直观的数值试验场：二维周期晶格动量空间（布里渊区）即环面 $T^2 = [0,2\pi)^2$，有能隙的两带 Bloch Hamilton 量在每点 $\mathbf{k}\in T^2$ 挑出基态本征一维子空间，在 $T^2$ 上拼成一个 Hermite 复线丛 $L_-\to T^2$，其第一 Chern 数 $C_1(L_-)\in{\mathbb{Z}}$ 正是量子化 Hall 电导。

——

#### Qi–Wu–Zhang 模型与 Fukui–Hatsugai–Suzuki 离散示性类

在环面 $T^2 = [0,2\pi)^2$ 上考虑两带 Qi–Wu–Zhang Dirac 格点模型 Hamilton 量

$$
H(\mathbf{k}) = d_1(\mathbf{k})\sigma_1 + d_2(\mathbf{k})\sigma_2 + d_3(\mathbf{k})\sigma_3,
$$

其中 $\mathbf{d}(k_x,k_y) = (\sin k_x,\, \sin k_y,\, \cos k_x + \cos k_y - m)$（$m\in{\mathbb{R}}$ 为质量参数）。只要 $m\notin\{0,\pm 2\}$，能隙 $2|\mathbf{d}(\mathbf{k})|>0$ 处处打开，占据带（低能级 $E_- = -|\mathbf{d}|$）本征态 $|u_-(\mathbf{k})\rangle$ 构成复线丛 $L_-\to T^2$，在局部选取单位本征态，得到 Berry 联络的局部势 $A = \langle u_-|\mathrm{d} u_-\rangle$ 与整体曲率 $F = \mathrm{d} A$。由 Chern–Weil 公式 (16.5)，第一 Chern 数为

$$
C_1 = \frac{i}{2\pi}\int_{T^2} F = \frac{1}{4\pi}\int_{T^2} \hat{\mathbf{d}}\cdot(\partial_{k_x}\hat{\mathbf{d}}\times\partial_{k_y}\hat{\mathbf{d}})\,\mathrm{d} k_x\,\mathrm{d} k_y = \deg(\hat{\mathbf{d}}),
$$

其中 $\hat{\mathbf{d}} = \mathbf{d}/|\mathbf{d}|\colon T^2\to S^2$。理论预言拓扑相变：$|m|>2$ 时 $C_1=0$，$-2<m<0$ 时 $C_1=-1$，$0<m<2$ 时 $C_1=+1$。

数值对角化 $H(\mathbf{k}_{i,j})$ 得到的特征向量 $|u_{i,j}\rangle$ 在每个格点带有任意不可控的 $\mathrm{U}(1)$ 规范相位，直接数值求导会失效。Fukui–Hatsugai–Suzuki（FHS）方法借用第 15.4 节格点规范思想：定义单位化链变量 $U_\mu(\mathbf{k}) \coloneqq \langle u(\mathbf{k})|u(\mathbf{k}+\Delta k_\mu)\rangle / |\langle u(\mathbf{k})|u(\mathbf{k}+\Delta k_\mu)\rangle| \in \mathrm{U}(1)$ 及小方格通量

$$
\tilde F_{i,j} \coloneqq \arg\bigl(U_x(i,j) U_y(i+1,j) U_x(i,j+1)^* U_y(i,j)^*\bigr)\in(-\pi,\pi],
$$

令 $C_1^{\mathrm{FHS}} \coloneqq -\frac{1}{2\pi}\sum_{i,j}\tilde F_{i,j}$。只要相邻本征态的内积非零，各链变量便有定义，回路乘积在逐点相位变换下保持不变。把环面上所有小方格的回路乘积相乘，每条边的贡献与反向边相消，故总通量为 $2\pi$ 的整数倍。这个整数在不跨越辐角分支割线的连续形变下不变；要使离散结果与连续 Chern 数相符，网格还需足够细。

——

以下代码先在 $12\times 12$ 粗网格上对每个本征态施加随机 $\mathrm{U}(1)$ 相位，用 FHS 方法扫描四个质量相区验证拓扑相变，再于 $m=1.0$ 对比基于二阶中心差分的连续曲率数值积分的网格收敛阶：

```python
import numpy as np

rng = np.random.default_rng(42)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)

def qwz_d(kx, ky, m):
    return np.array([np.sin(kx), np.sin(ky),
                     np.cos(kx) + np.cos(ky) - m])

def fhs_chern(m, N, rand_phase=True):
    # Fukui-Hatsugai-Suzuki 规范不变格点第一 Chern 数
    ks = np.linspace(0.0, 2.0*np.pi, N, endpoint=False)
    vecs = np.zeros((N, N, 2), dtype=complex)
    for i, kx in enumerate(ks):
        for j, ky in enumerate(ks):
            dx, dy, dz = qwz_d(kx, ky, m)
            _, V = np.linalg.eigh(dx*s1 + dy*s2 + dz*s3)
            v = V[:, 0]
            if rand_phase:
                v = v * np.exp(1j * rng.uniform(0, 2*np.pi))
            vecs[i, j] = v
    def link(a, b):
        ov = np.sum(a.conj() * b, axis=-1)
        return ov / np.abs(ov)
    Ux = link(vecs, np.roll(vecs, -1, axis=0))
    Uy = link(vecs, np.roll(vecs, -1, axis=1))
    W = (Ux * np.roll(Uy, -1, axis=0)
         * np.roll(Ux, -1, axis=1).conj() * Uy.conj())
    return float(-np.sum(np.angle(W)) / (2.0 * np.pi))

def cont_chern(m, N):
    # 连续 Berry 曲率的二阶中心差分积分
    h = 2.0 * np.pi / N
    ks = np.linspace(0.0, 2.0*np.pi, N, endpoint=False)
    D = np.zeros((N, N, 3))
    for i, kx in enumerate(ks):
        for j, ky in enumerate(ks):
            d = qwz_d(kx, ky, m)
            D[i, j] = d / np.linalg.norm(d)
    dDx = (np.roll(D, -1, axis=0) - np.roll(D, 1, axis=0))/(2*h)
    dDy = (np.roll(D, -1, axis=1) - np.roll(D, 1, axis=1))/(2*h)
    curv = np.sum(D * np.cross(dDx, dDy), axis=-1)
    return float(np.sum(curv) * h * h / (4.0 * np.pi))

print("Phase diagram on 12x12 mesh (random U(1) gauge):")
for m in [-3.0, -1.0, 1.0, 3.0]:
    c = fhs_chern(m, 12, rand_phase=True)
    print(f"m={m:+.1f}: C1={c:+.15f} "
          f"err={abs(c - round(c)):.2e}")

print("Mesh convergence at m=1.0 (exact C1 = +1):")
for N in [12, 24, 48, 96]:
    cf = fhs_chern(1.0, N, rand_phase=False)
    cn = cont_chern(1.0, N)
    print(f"N={N:2d}: FHS_err={abs(cf-1):.2e} "
          f"FD_val={cn:.6f} FD_err={abs(cn-1):.3e}")
```

实测输出验证了拓扑离散化的数值稳定性：在逐点施加随机 $\mathrm{U}(1)$ 规范相位的 $12\times 12$ 粗网格上，四个质量参数分别给出 $C_1(-3.0) = 0$（误差 $2.25\times 10^{-16}$）、$C_1(-1.0) = -1$（误差 $0.00$）、$C_1(+1.0) = +1$（误差 $2.22\times 10^{-16}$）与 $C_1(+3.0) = 0$（误差 $6.85\times 10^{-17}$），准确复现了理论相图。下表对比了 $m=1.0$ 时 FHS 法与连续差分积分法的收敛行为：

| 网格 $N$ | $\|C_1^{\mathrm{FHS}} - 1\|$ | 连续差分 $C_1^{\mathrm{FD}}$ | $\|C_1^{\mathrm{FD}} - 1\|$ | 误差缩减比 |
| --- | --- | --- | --- | --- |
| $12$ | $0.00\times 10^{0}$ | $0.887472$ | $1.125\times 10^{-1}$ | —— |
| $24$ | $0.00\times 10^{0}$ | $0.970281$ | $2.972\times 10^{-2}$ | $3.79$ |
| $48$ | $0.00\times 10^{0}$ | $0.992467$ | $7.533\times 10^{-3}$ | $3.95$ |
| $96$ | $0.00\times 10^{0}$ | $0.998110$ | $1.890\times 10^{-3}$ | $3.99$ |

连续中心差分法虽按预期的二阶 $O(h^2)$（网格加倍误差缩减至约 $1/4$）渐近逼近整数 $1$，在 $N=12$ 时仍有高达 $11.25\%$ 的截断误差；而保持离散规范不变性与总通量整数化的 FHS 方法，在 $N=12$ 即直接锁定拓扑不变量至机器精度。

## 本章习题

1. **16.1** **[基础]**  利用分裂原理验证秩 $r$ 复向量丛的 Chern 示性标满足展开式 $\operatorname{ch}(E) = r + c_1(E) + \frac{1}{2}(c_1(E)^2 - 2c_2(E)) + \cdots$，并证明 $\operatorname{ch}$ 是从向量丛半环到偶次有理上同调环的同态：
  
$$
\operatorname{ch}(E_1\oplus E_2) = \operatorname{ch}(E_1) + \operatorname{ch}(E_2),\qquad \operatorname{ch}(E_1\otimes E_2) = \operatorname{ch}(E_1)\smile\operatorname{ch}(E_2).
$$
2. **16.2** **[基础]**  利用命题 16.6 计算复射影平面 ${\mathbb{CP}}^2$ 的 $c(T{\mathbb{CP}}^2)$、$p_1(T{\mathbb{CP}}^2)$、Hirzebruch 类 $\mathrm{L}(T{\mathbb{CP}}^2)$ 与 Todd 类 $\operatorname{td}(T{\mathbb{CP}}^2)$，并验证 $\langle \mathrm{L}(T{\mathbb{CP}}^2), [{\mathbb{CP}}^2]\rangle = 1$ 及 $\langle \operatorname{td}(T{\mathbb{CP}}^2), [{\mathbb{CP}}^2]\rangle = 1$。
3. **16.3** **[进阶]**  对平凡化的主 $\mathrm{SU}(n)$-丛，取不变二次多项式 $\varphi(X,Y) = -\frac{1}{8\pi^2}\operatorname{tr}(XY)$、平凡联络 $A_0 = 0$ 与任意联络 $A_1 = A\in\Omega^1(M;{\mathfrak{su}}(n))$。代入 Chern–Weil 超越公式 (16.3) 显式算出**Chern–Simons 3-形式**
  
$$
\mathrm{CS}(A) = -\frac{1}{8\pi^2}\operatorname{tr}\left(A\wedge\mathrm{d} A + \frac{2}{3}A\wedge A\wedge A\right),
$$

  并直接微分验证 $\mathrm{d}\,\mathrm{CS}(A) = -\frac{1}{8\pi^2}\operatorname{tr}(F_A\wedge F_A) = -c_2(A)$。
4. **16.4** **[进阶]**  (a) 证明复射影空间 ${\mathbb{CP}}^n$ 允许 $\mathrm{Spin}$ 结构当且仅当 $n$ 为奇数，但对一切 $n\ge 1$ 皆允许 $\mathrm{Spin}^c$ 结构；(b) 计算实射影空间 ${\mathbb{RP}}^2,{\mathbb{RP}}^3,{\mathbb{RP}}^4,{\mathbb{RP}}^5$ 的全 Stiefel–Whitney 类，据此判定其中哪些可定向、哪些允许 $\mathrm{Spin}$ 结构。
5. **16.5** **[挑战]**  （Friedrich 特征值下界）设 $(M^n, g)$ 为闭连通 $n$ 维 $\mathrm{Spin}$ 流形，其标量曲率处处满足 $\operatorname{Scal} \ge \kappa_0 > 0$。证明 Dirac 算子 $D$ 的任意特征值 $\lambda\in{\mathbb{R}}$ 满足下界
  
$$
\lambda^2 \ge \frac{n}{4(n-1)}\kappa_0,
$$

  并检验单位圆球面 $S^n$ 上该下界给出 $|\lambda|\ge \frac{n}{2}$（提示：引入修正联络 $\tilde\nabla_X\psi \coloneqq \nabla^{\mathbb{S}}_X\psi + \frac{\lambda}{n}X\cdot\psi$ 并结合定理 16.18）。
6. **16.6** **[编程]**  编写纯 `numpy` 程序：(a) 显式构造四维欧氏 Clifford 代数 $\operatorname{C\ell}_4$ 的 $4\times 4$ 复手征（Weyl）矩阵表示 $\gamma_1,\gamma_2,\gamma_3,\gamma_4$ 与手征算子 $\Gamma = -\gamma_1\gamma_2\gamma_3\gamma_4$，验证反对易关系 $\gamma_i\gamma_j+\gamma_j\gamma_i = -2\delta_{ij}I_4$ 与 $\Gamma^2 = I_4$；(b) 构造 $\mathrm{Spin}(4)\to\mathrm{SO}(4)$ 二重覆叠映射 $\lambda(s)(v)=svs^{-1}$，对 $(e_1,e_2)$ 平面旋转 $s(\theta)=\cos\frac{\theta}{2}+\sin\frac{\theta}{2}\gamma_1\gamma_2$ 验证 $s(2\pi)=-I_4$ 而 $\lambda(s(2\pi))=I_4$；(c) 在二维平坦环面 $T^2 = ({\mathbb{R}}/2\pi{\mathbb{Z}})^2$ 上取两种 $\mathrm{Spin}$ 结构——周期 $(0,0)$ 与反周期 $(\frac{1}{2},\frac{1}{2})$，通过 Fourier 谱分解计算 Dirac 算子 $D = \gamma_1\partial_x + \gamma_2\partial_y$（二维 $\operatorname{C\ell}_2$ 表示 $\gamma_1=i\sigma_1,\, \gamma_2=i\sigma_2$）按 $(|\lambda|,\lambda)$ 升序排列的前 6 个绝对值最小特征值，验证两者零模维数分别为 $2$ 与 $0$ 且 $D^2 = -\Delta$。
