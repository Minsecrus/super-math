# 第 1 章 Dedekind 整环、局部域与代数数论

> [!TIP] 从唯一分解的失效到局部–整体原理
> 在 ${\mathbb{Z}}$ 中每个非零整数都唯一地分解为素数之积；在 ${\mathbb{Z}}[\sqrt{-5}]$ 中却有
>
> $$
> 6 = 2\cdot 3 = (1+\sqrt{-5})(1-\sqrt{-5}),
> $$
>
>   四个因子都不可约且两两不相伴。补救的办法是把注意力从元素转到理想：本章将证明 $(6) = {\mathfrak{p}}_2^2{\mathfrak{p}}_3{\mathfrak{p}}_3'$，两种元素分解只是同一组素理想的两种组合方式。使这一补救成立的环恰是 Dedekind 整环：Noether、整闭、非零素理想都极大。理想与元素之间的差距由理想类群 $\operatorname{Cl}({\mathcal{O}}_K)$ 度量，对数域它总是有限群（Minkowski）；元素层面的另一个不变量是单位群，其秩由 Dirichlet 单位定理给出。第 1.3 节转入局部视角：对每个素数 $p$ 把 ${\mathbb{Q}}$ 完备化为 ${\mathbb{Q}}_p$，用 Hensel 引理把模 $p$ 的解提升为 $p$ 进解；Ostrowski 定理说明 ${\mathbb{R}}$ 与诸 ${\mathbb{Q}}_p$ 穷尽了 ${\mathbb{Q}}$ 的完备化，Hasse–Minkowski 定理说明二次型的有理可解性由这些局部条件决定，类域论则用广义理想类群（射线类群）描述数域的全部 Abel 扩张。
>
>   三大试水宇宙中的对照如下。*算术*：${\mathbb{Z}}$、${\mathbb{Z}}[i]$ 是主理想整环，${\mathbb{Z}}[\sqrt{-5}]$ 的类群是 ${\mathbb{Z}}/2$；奇素数 $p \nmid d$ 在 ${\mathbb{Q}}(\sqrt d)$ 中分裂还是惯性由 Legendre 符号 $\bigl(\frac dp\bigr)$ 决定。*几何*：$k[x]$ 是 Dedekind 整环，局部环 $k[x]_{(x-a)}$ 是离散赋值环，赋值就是在 $a$ 处的零点阶；$\operatorname{char} k \neq 2$ 时光滑仿射曲线 $y^2 = x^3 - x$ 的坐标环也是 Dedekind 整环，其类群与椭圆曲线的点群同构；$k[[t]] \subset k((t))$ 是 ${\mathbb{Z}}_p \subset {\mathbb{Q}}_p$ 的几何类比。*非交换线性*：${\mathcal{O}}_K \cong {\mathbb{Z}}^n$，乘以 $\alpha$ 是矩阵 $m_\alpha \in M_n({\mathbb{Z}})$，范数与迹分别是 $\det m_\alpha$ 与 $\operatorname{tr} m_\alpha$，判别式是迹形式 Gram 矩阵的行列式；虚二次域的理想类对应于 $\mathrm{SL}_2({\mathbb{Z}})$ 在二元二次型（即 $2\times 2$ 对称矩阵）上合同作用的轨道，第 1.4 节据此计算类数。

## 1.1 整闭整环与 Dedekind 整环

本章中“环”均指含幺交换环。**数域**（number field）指 ${\mathbb{Q}}$ 的有限扩张 $K$，记 $n = [K:{\mathbb{Q}}]$。整元、整闭包是子环、整性的传递性以及行列式技巧见第 9.1–9.2 节，下面直接使用。

### 1.1.1 代数整数环、整基与判别式

> [!NOTE] 定义 1.1（整闭整环与整数环）
> 设 $A \subseteq B$ 为环。$b \in B$ 称为在 $A$ 上**整**（integral），若它是某个首一多项式 $x^m + a_1x^{m-1} + \cdots + a_m \in A[x]$ 的根；$B$ 中在 $A$ 上整的元素构成子环，称为 $A$ 在 $B$ 中的整闭包。整环 $A$ 称为**整闭的**（integrally closed），若 $A$ 在其分式域中的整闭包就是 $A$。数域 $K$ 中在 ${\mathbb{Z}}$ 上整的元素称为代数整数，它们构成的环 ${\mathcal{O}}_K$ 称为 $K$ 的**整数环**（ring of integers）。

> [!IMPORTANT] 命题 1.2（唯一分解整环整闭；极小多项式判据）
> (1) 唯一分解整环是整闭的；特别地 ${\mathbb{Z}}$ 与 $k[x]$ 整闭。(2) 设 $A$ 是整闭整环，$K = \operatorname{Frac} A$，$L/K$ 为有限扩张。则 $\alpha \in L$ 在 $A$ 上整当且仅当 $\alpha$ 在 $K$ 上的极小多项式的系数属于 $A$。特别地，数域中的 $\alpha$ 是代数整数当且仅当其极小多项式属于 ${\mathbb{Z}}[x]$。

**证明.** (1) 设 $a/b$（$a, b \in A$ 无公共素因子）满足 $(a/b)^m + c_1(a/b)^{m-1} + \cdots + c_m = 0$，$c_i \in A$。乘以 $b^m$ 得 $a^m = -b(c_1a^{m-1} + \cdots + c_mb^{m-1})$。若 $b$ 不是单位，取其素因子 $\pi$，则 $\pi \mid a^m$，从而 $\pi \mid a$，矛盾。故 $b$ 是单位，$a/b \in A$。(2) 充分性由定义即得。必要性：设 $g(\alpha) = 0$，$g \in A[x]$ 首一，$f$ 为 $\alpha$ 的极小多项式。对 $f$ 在分裂域中的任一根 $\alpha'$，存在 $K$-同构 $K(\alpha) \to K(\alpha')$ 把 $\alpha$ 送到 $\alpha'$，故 $g(\alpha') = 0$，$\alpha'$ 也在 $A$ 上整。$f$ 的系数是这些根的初等对称多项式，因而在 $A$ 上整，又属于 $K$，由 $A$ 整闭知属于 $A$。 $\blacksquare$

#### 例 1.3（二次域的整数环）

  设 $d \neq 0, 1$ 为无平方因子整数，$K = {\mathbb{Q}}(\sqrt d)$。$\alpha = x + y\sqrt d$（$x, y \in {\mathbb{Q}}$，$y \neq 0$）的极小多项式为 $T^2 - 2xT + (x^2 - dy^2)$，故 $\alpha \in {\mathcal{O}}_K$ 当且仅当 $a \coloneqq 2x \in {\mathbb{Z}}$ 且 $x^2 - dy^2 \in {\mathbb{Z}}$。此时 $d(2y)^2 = a^2 - 4(x^2 - dy^2) \in {\mathbb{Z}}$，由 $d$ 无平方因子得 $b \coloneqq 2y \in {\mathbb{Z}}$，条件化为 $a^2 \equiv db^2 \pmod 4$。若 $d \equiv 2, 3 \pmod 4$，由于平方数模 $4$ 只取 $0, 1$，这迫使 $a, b$ 皆偶；若 $d \equiv 1 \pmod 4$，条件为 $a \equiv b \pmod 2$。于是 $d \equiv 2, 3 \pmod 4$ 时 ${\mathcal{O}}_K = {\mathbb{Z}}[\sqrt d]$，$d \equiv 1 \pmod 4$ 时 ${\mathcal{O}}_K = {\mathbb{Z}}\bigl[\frac{1+\sqrt d}{2}\bigr]$。例如 ${\mathbb{Z}}[\sqrt{-3}] \subsetneq {\mathcal{O}}_{{\mathbb{Q}}(\sqrt{-3})} = {\mathbb{Z}}[\omega]$，$\omega = \frac{1+\sqrt{-3}}{2}$。

> [!NOTE] 定义 1.4（范数、迹与判别式）
> 设 $L/K$ 是 $n$ 次可分扩张。对 $\alpha \in L$，乘法 $m_\alpha : L \to L$ 是 $K$-线性映射，在任一基下是矩阵 $m_\alpha \in M_n(K)$；定义 $\operatorname{Tr}_{L/K}(\alpha) = \operatorname{tr} m_\alpha$，$\operatorname{N}_{L/K}(\alpha) = \det m_\alpha$。由于 $m_\alpha$ 的特征多项式是 $\alpha$ 的极小多项式的 $[L:K(\alpha)]$ 次幂，若 $\sigma_1, \dots, \sigma_n$ 是 $L$ 到 $\bar K$ 的全部 $K$-嵌入，则 $\operatorname{Tr}_{L/K}(\alpha) = \sum_i\sigma_i(\alpha)$，$\operatorname{N}_{L/K}(\alpha) = \prod_i\sigma_i(\alpha)$。对 $\beta_1, \dots, \beta_n \in L$ 定义其**判别式**（discriminant）$D(\beta_1, \dots, \beta_n) = \det\bigl(\operatorname{Tr}_{L/K}(\beta_i\beta_j)\bigr)_{i,j}$。

> [!IMPORTANT] 引理 1.5（判别式的变换与非退化性）
> 沿用上述记号。(1) 若 $\gamma_j = \sum_i a_{ij}\beta_i$，$P = (a_{ij}) \in M_n(K)$，则 $D(\gamma_1, \dots, \gamma_n) = \det(P)^2\,D(\beta_1, \dots, \beta_n)$。(2) $D(\beta_1, \dots, \beta_n) = \det\bigl(\sigma_i(\beta_j)\bigr)^2$；当 $\beta_j$ 构成 $L/K$ 的基时它不为零，即迹形式 $(x, y) \mapsto \operatorname{Tr}_{L/K}(xy)$ 非退化。(3) 若 $A$ 整闭，$K = \operatorname{Frac} A$，$\alpha \in L$ 在 $A$ 上整，则 $\operatorname{Tr}_{L/K}(\alpha), \operatorname{N}_{L/K}(\alpha) \in A$。

**证明.** (1) 记 $G = (\operatorname{Tr}(\beta_i\beta_j))$，则 $(\operatorname{Tr}(\gamma_i\gamma_j)) = P^{\top}GP$。(2) 令 $S = (\sigma_k(\beta_j))_{k,j}$，则 $\operatorname{Tr}(\beta_i\beta_j) = \sum_k\sigma_k(\beta_i)\sigma_k(\beta_j)$，即 $G = S^{\top}S$。若 $\det S = 0$，则存在不全为零的 $c_k \in \bar K$ 使 $\sum_kc_k\sigma_k(\beta_j) = 0$ 对一切 $j$ 成立，由线性得 $\sum_kc_k\sigma_k = 0$ 于整个 $L$，与 Dedekind 特征标线性无关定理（卷四第 8.2 节）矛盾。(3) 每个 $\sigma_i(\alpha)$ 满足 $\alpha$ 所满足的首一方程，故在 $A$ 上整；其和与积在 $A$ 上整且属于 $K$，故属于 $A$。 $\blacksquare$

> [!IMPORTANT] 定理 1.6（整基的存在）
> 设 $K$ 为 $n$ 次数域。则 ${\mathcal{O}}_K$ 是秩 $n$ 的自由 ${\mathbb{Z}}$-模；${\mathcal{O}}_K$ 的每个非零理想 ${\mathfrak{a}}$ 也是秩 $n$ 的自由 ${\mathbb{Z}}$-模，${\mathfrak{a}} \cap {\mathbb{Z}} \neq 0$，且 ${\mathcal{O}}_K/{\mathfrak{a}}$ 有限。

**证明.** 对 $\beta \in K$，若 $m$ 是其极小多项式系数的公分母，则 $m\beta$ 满足首一整系数方程，$m\beta \in {\mathcal{O}}_K$。于是可取 $K/{\mathbb{Q}}$ 的一组基 $\beta_1, \dots, \beta_n \in {\mathcal{O}}_K$。由引理 1.5(2) 迹形式非退化，存在对偶基 $\beta_1^\vee, \dots, \beta_n^\vee$ 使 $\operatorname{Tr}(\beta_i\beta_j^\vee) = \delta_{ij}$。对 $\alpha \in {\mathcal{O}}_K$ 写 $\alpha = \sum_jc_j\beta_j^\vee$，则 $c_j = \operatorname{Tr}(\alpha\beta_j) \in {\mathbb{Z}}$（引理 1.5(3)）。故 $\bigoplus_i{\mathbb{Z}}\beta_i \subseteq {\mathcal{O}}_K \subseteq \bigoplus_j{\mathbb{Z}}\beta_j^\vee$；有限生成自由阿贝尔群的子群自由，秩夹在两端之间，故 ${\mathcal{O}}_K \cong {\mathbb{Z}}^n$。若 $0 \neq \alpha \in {\mathfrak{a}}$，则 $\operatorname{N}(\alpha)/\alpha = \prod_{\sigma \neq \mathrm{id}}\sigma(\alpha)$ 属于 $K$ 且在 ${\mathbb{Z}}$ 上整，故属于 ${\mathcal{O}}_K$，于是 $m \coloneqq |\operatorname{N}(\alpha)|$ 是 ${\mathfrak{a}} \cap {\mathbb{Z}}$ 的非零元，$m{\mathcal{O}}_K \subseteq {\mathfrak{a}} \subseteq {\mathcal{O}}_K$。所以 ${\mathfrak{a}}$ 是秩 $n$ 的自由模，${\mathcal{O}}_K/{\mathfrak{a}}$ 是 ${\mathcal{O}}_K/m{\mathcal{O}}_K \cong ({\mathbb{Z}}/m)^n$ 的商，从而有限。 $\blacksquare$

${\mathcal{O}}_K$ 的一组 ${\mathbb{Z}}$-基 $\omega_1, \dots, \omega_n$ 称为 $K$ 的**整基**（integral basis）。两组整基之间的过渡矩阵属于 $\mathrm{GL}_n({\mathbb{Z}})$，行列式为 $\pm 1$，故 $d_K \coloneqq D(\omega_1, \dots, \omega_n) \in {\mathbb{Z}}\setminus\{0\}$ 与整基的选取无关，称为 $K$ 的判别式。由 Smith 标准型（卷四第 5.1 节），${\mathbb{Z}}^n$ 中满秩子格的指数等于过渡矩阵行列式的绝对值，于是对生成 $K$ 的 $\alpha \in {\mathcal{O}}_K$（极小多项式为 $f$）有 $\operatorname{disc}(f) = D(1, \alpha, \dots, \alpha^{n-1}) = [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]^2\,d_K$。对二次域，$D(1, \sqrt d) = \det\left(\begin{smallmatrix} 2 & 0\\ 0 & 2d\end{smallmatrix}\right) = 4d$，$D\bigl(1, \frac{1+\sqrt d}{2}\bigr) = \det\left(\begin{smallmatrix} 2 & 1\\ 1 & \frac{1+d}{2}\end{smallmatrix}\right) = d$，故 $d \equiv 2, 3 \pmod 4$ 时 $d_K = 4d$，$d \equiv 1 \pmod 4$ 时 $d_K = d$。

> [!WARNING] 不可约不等于素；两种不同的“分解失效”
> 在 ${\mathbb{Z}}[\sqrt{-5}]$ 中范数 $\operatorname{N}(a + b\sqrt{-5}) = a^2 + 5b^2$ 不取值 $2, 3$，故范数为 $4, 9, 6$ 的元素 $2, 3, 1\pm\sqrt{-5}$ 都不可约；但 $2 \mid (1+\sqrt{-5})(1-\sqrt{-5})$ 而 $2$ 不整除任一因子，所以 $2$ 不是素元。在 ${\mathbb{Z}}[\sqrt{-3}]$ 中也有 $4 = 2\cdot 2 = (1+\sqrt{-3})(1-\sqrt{-3})$，但原因不同：${\mathbb{Z}}[\sqrt{-3}]$ 不整闭，在其整闭包 ${\mathbb{Z}}[\omega]$ 中 $1+\sqrt{-3} = 2\omega$、$1-\sqrt{-3} = 2\bar\omega$，$\omega$ 是单位，分解恢复唯一。前一类失效由理想类群 $\operatorname{Cl}({\mathcal{O}}_K) \cong {\mathbb{Z}}/2$（第 1.2 节）度量，${\mathbb{Z}}[\sqrt{-5}]$ 已经整闭，取整闭包不能消除它；后一类由指数 $[{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$ 度量，取整闭包即消失。几何上，尖点曲线的坐标环 $k[x,y]/(y^2 - x^3) \cong k[t^2, t^3]$ 不整闭（$t = y/x$ 满足 $t^2 = x$），其整闭包 $k[t]$ 是曲线的正规化。

### 1.1.2 离散赋值环的等价刻画

> [!NOTE] 定义 1.7（离散赋值环）
> 域 $K$ 上的**离散赋值**（discrete valuation）是满射 $v : K^\times \to {\mathbb{Z}}$，满足 $v(xy) = v(x) + v(y)$ 与 $v(x+y) \geq \min\{v(x), v(y)\}$（约定 $v(0) = +\infty$）。${\mathcal{O}}_v = \{x \in K : v(x) \geq 0\}$ 是局部整环，极大理想为 $\{v > 0\}$，单位群为 $\{v = 0\}$；满足 $v(\pi) = 1$ 的 $\pi$ 称为**一致化元**（uniformizer）。形如 ${\mathcal{O}}_v$ 的整环称为**离散赋值环**（discrete valuation ring，DVR）。

例如：${\mathbb{Z}}_{(p)}$ 配 $p$ 进赋值 $v_p$；$k[x]_{(x-a)}$ 配在 $a$ 处的零点阶 $\operatorname{ord}_a$；形式幂级数环 $k[[t]]$ 配最低次数。

> [!IMPORTANT] 定理 1.8（离散赋值环的等价刻画）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 是 Krull 维数为 $1$ 的 Noether 局部整环（即 $A$ 的素理想只有 $0$ 与 ${\mathfrak{m}} \neq 0$）。下列条件等价：(a) $A$ 是 DVR；(b) $A$ 是主理想整环；(c) $A$ 整闭；(d) ${\mathfrak{m}}$ 是主理想；(e) $\dim_\kappa{\mathfrak{m}}/{\mathfrak{m}}^2 = 1$；(f) $A$ 的每个非零理想都是 ${\mathfrak{m}}$ 的幂。

**证明.** (a)$\Rightarrow$(b)：对非零理想 $I$ 取 $x \in I$ 使 $v(x)$ 最小，则对任意 $y \in I$ 有 $v(y/x) \geq 0$，$y \in xA$，故 $I = xA$。(b)$\Rightarrow$(c)：主理想整环是唯一分解整环，由命题 1.2(1) 整闭。

  (c)$\Rightarrow$(d)：取 $0 \neq a \in {\mathfrak{m}}$。$A/(a)$ 是 Noether 环，其素理想只有 ${\mathfrak{m}}/(a)$，故其诣零根 ${\mathfrak{m}}/(a)$ 有限生成而幂零：存在最小的 $N$ 使 ${\mathfrak{m}}^N \subseteq (a)$，且 $N \geq 1$（否则 $a$ 为单位）。取 $b \in {\mathfrak{m}}^{N-1}\setminus(a)$，令 $t = a/b \in \operatorname{Frac} A$。由 $b{\mathfrak{m}} \subseteq {\mathfrak{m}}^N \subseteq (a)$ 知 $t^{-1}{\mathfrak{m}} \subseteq A$ 是 $A$ 的理想。若 $t^{-1}{\mathfrak{m}} \subseteq {\mathfrak{m}}$，则有限生成忠实 $A$-模 ${\mathfrak{m}}$ 在乘 $t^{-1}$ 下稳定，由行列式技巧 $t^{-1}$ 在 $A$ 上整，从而 $t^{-1} \in A$，$b = t^{-1}a \in (a)$，矛盾。故 $t^{-1}{\mathfrak{m}} = A$，即 ${\mathfrak{m}} = tA$，且 $t \in {\mathfrak{m}}$。

  (d)$\Rightarrow$(a) 与 (f)：设 ${\mathfrak{m}} = (\pi)$。先证 $\bigcap_k(\pi^k) = 0$：若 $a = \pi^ka_k$ 对一切 $k$ 成立，则 $a_k = \pi a_{k+1}$，升链 $(a_1) \subseteq (a_2) \subseteq \cdots$ 稳定，$a_{k+1} = ca_k$，于是 $(1 - \pi c)a_k = 0$；$1 - \pi c$ 是单位，故 $a_k = 0$，$a = 0$。于是每个 $0 \neq x \in A$ 有最大的 $k$ 使 $x \in (\pi^k)$，写 $x = \pi^ku$ 则 $u \notin {\mathfrak{m}}$ 是单位。$\operatorname{Frac}(A)^\times$ 中每个元素唯一地写成 $\pi^ku$（$k \in {\mathbb{Z}}$，$u \in A^\times$），令 $v(\pi^ku) = k$ 即得离散赋值，且 ${\mathcal{O}}_v = A$。非零理想 $I$ 由其中 $v$ 最小的元素生成，$I = (\pi^k) = {\mathfrak{m}}^k$。(f)$\Rightarrow$(d)：由 Nakayama 引理 ${\mathfrak{m}} \neq {\mathfrak{m}}^2$；取 $x \in {\mathfrak{m}}\setminus{\mathfrak{m}}^2$，则 $(x) = {\mathfrak{m}}^k$ 只能 $k = 1$。(d)$\Leftrightarrow$(e)：若 ${\mathfrak{m}} = (\pi)$，则 ${\mathfrak{m}}/{\mathfrak{m}}^2$ 由 $\bar\pi$ 张成且非零；反之若 $\dim_\kappa{\mathfrak{m}}/{\mathfrak{m}}^2 = 1$，由 Nakayama 引理，基向量的任一提升生成 ${\mathfrak{m}}$。 $\blacksquare$

#### 例 1.9（光滑点与尖点）

  令 $A = \bigl(k[x,y]/(y^2 - x^3 + x)\bigr)_{(x,y)}$。由 $x = y^2(x^2 - 1)^{-1}$ 且 $x^2 - 1$ 在 $A$ 中可逆，${\mathfrak{m}} = (x, y) = (y)$，故 $A$ 是 DVR，$v(y) = 1$，$v(x) = 2$：曲线在原点光滑，$y$ 是局部坐标。对尖点 $y^2 = x^3$，原点处 ${\mathfrak{m}}/{\mathfrak{m}}^2$ 由 $\bar x, \bar y$ 张成且是二维的，局部环不是 DVR，与其不整闭相符。维数为 $1$ 的条件不可去掉：$k[x,y]_{(x,y)}$ 是唯一分解整环因而整闭，但 ${\mathfrak{m}}$ 不是主理想。

### 1.1.3 Dedekind 整环与分式理想的可逆性

> [!NOTE] 定义 1.10（Dedekind 整环）
> 不是域的整环 $A$ 称为 **Dedekind 整环**（Dedekind domain），若 $A$ 是 Noether 的、整闭的，且每个非零素理想都是极大理想。

> [!IMPORTANT] 定理 1.11（整数环是 Dedekind 整环）
> 数域 $K$ 的整数环 ${\mathcal{O}}_K$ 是 Dedekind 整环；对 ${\mathcal{O}}_K$ 的每个非零素理想 ${\mathfrak{p}}$，剩余域 ${\mathcal{O}}_K/{\mathfrak{p}}$ 是有限域。

**证明.** 由定理 1.6，${\mathcal{O}}_K$ 的理想都是有限生成 ${\mathbb{Z}}$-模，故 ${\mathcal{O}}_K$ 是 Noether 的。若 $x \in K$ 在 ${\mathcal{O}}_K$ 上整，由整性的传递性它在 ${\mathbb{Z}}$ 上整，故 $x \in {\mathcal{O}}_K$。对非零素理想 ${\mathfrak{p}}$，${\mathcal{O}}_K/{\mathfrak{p}}$ 是有限整环，因而是域，${\mathfrak{p}}$ 极大。最后 $\frac12 \notin {\mathcal{O}}_K$，${\mathcal{O}}_K$ 不是域。 $\blacksquare$

> [!IMPORTANT] 命题 1.12（局部刻画）
> 设 $A$ 是不为域的 Noether 整环。$A$ 是 Dedekind 整环当且仅当对每个非零素理想 ${\mathfrak{p}}$，$A_{\mathfrak{p}}$ 是 DVR。

**证明.** 必要性：$A_{\mathfrak{p}}$ 是 Noether 局部整环，其素理想对应于 $A$ 中含于 ${\mathfrak{p}}$ 的素理想，即 $0$ 与 ${\mathfrak{p}}$；整闭性在局部化下保持（卷四第 9 章）；由定理 1.8，$A_{\mathfrak{p}}$ 是 DVR。充分性：若 $0 \subsetneq {\mathfrak{p}} \subsetneq {\mathfrak{q}}$ 为素理想链，则 $A_{\mathfrak{q}}$ 有长为 $2$ 的素理想链，与 DVR 的维数为 $1$ 矛盾。若 $x \in \operatorname{Frac} A$ 在 $A$ 上整，则它在每个 $A_{\mathfrak{m}}$ 上整，从而 $x \in A_{\mathfrak{m}}$；于是理想 $\{a \in A : ax \in A\}$ 不含于任何极大理想，故含 $1$，$x \in A$。 $\blacksquare$

#### 例 1.13（算术与几何中的 Dedekind 整环）

  不是域的主理想整环（${\mathbb{Z}}$、$k[x]$、${\mathbb{Z}}[i]$）都是 Dedekind 整环。设 $k$ 代数闭且 $\operatorname{char} k \neq 2$，$A = k[x,y]/(y^2 - x^3 + x)$ 是一维 Noether 整环；由 Jacobi 判据曲线处处光滑，每个 $A_{\mathfrak{m}}$ 满足定理 1.8(e)，由命题 1.12，$A$ 是 Dedekind 整环。反例：$k[x,y]$（维数为 $2$）、${\mathbb{Z}}[\sqrt{-3}]$ 与 $k[t^2, t^3]$（不整闭）。

> [!NOTE] 定义 1.14（分式理想）
> 设 $A$ 为整环，$K = \operatorname{Frac} A$。$K$ 的非零 $A$-子模 $I$ 称为**分式理想**（fractional ideal），若存在 $0 \neq d \in A$ 使 $dI \subseteq A$。两个分式理想的乘积 $IJ$ 是由一切 $xy$（$x \in I$，$y \in J$）生成的 $A$-子模；令 $(A : I) = \{x \in K : xI \subseteq A\}$。若存在 $J$ 使 $IJ = A$，称 $I$ **可逆**（invertible）。

若 $IJ = A$，则 $J \subseteq (A:I)$ 且 $A = IJ \subseteq I(A:I) \subseteq A$，于是 $J = J\cdot I(A:I) = (A:I)$：逆若存在必为 $(A:I)$，记作 $I^{-1}$。非零主分式理想 $xA$ 总可逆，逆为 $x^{-1}A$。

> [!IMPORTANT] 定理 1.15（Dedekind 整环中分式理想可逆）
> 设 $A$ 是 Dedekind 整环。则 $A$ 的每个分式理想 $I$ 都可逆，$I^{-1} = (A:I)$；分式理想全体在乘法下构成阿贝尔群 $\mathcal{I}_A$，单位元为 $A$。

**证明.** $I(A:I) \subseteq A$ 是理想。设它不等于 $A$，则它含于某极大理想 ${\mathfrak{m}}$。$A$ 是 Noether 的，故 $dI$ 有限生成，$I = (a_1, \dots, a_r)$。由命题 1.12，$A_{\mathfrak{m}}$ 是 DVR，其分式理想 $IA_{\mathfrak{m}}$ 是主的；$IA_{\mathfrak{m}}$ 的元素形如 $y/s$（$y \in I$，$s \notin {\mathfrak{m}}$），故可取生成元 $y \in I$，$IA_{\mathfrak{m}} = yA_{\mathfrak{m}}$。于是 $a_i/y \in A_{\mathfrak{m}}$，写 $a_i/y = c_i/s_i$，$c_i \in A$，$s_i \notin {\mathfrak{m}}$。令 $s = s_1\cdots s_r \notin {\mathfrak{m}}$，则 $(s/y)a_i \in A$ 对一切 $i$ 成立，即 $s/y \in (A:I)$，从而 $s = y\cdot(s/y) \in I(A:I) \subseteq {\mathfrak{m}}$，矛盾。 $\blacksquare$

### 1.1.4 理想的唯一分解

> [!IMPORTANT] 定理 1.16（理想唯一分解）
> 设 $A$ 是 Dedekind 整环。$A$ 的每个非零真理想都可写成 ${\mathfrak{a}} = {\mathfrak{p}}_1^{e_1}\cdots{\mathfrak{p}}_g^{e_g}$（${\mathfrak{p}}_i$ 为互异非零素理想，$e_i \geq 1$），且这种写法在不计次序的意义下唯一。因此 $\mathcal{I}_A$ 是以非零素理想为基的自由阿贝尔群：每个分式理想唯一地写成 $I = \prod_{\mathfrak{p}}{\mathfrak{p}}^{v_{\mathfrak{p}}(I)}$，$v_{\mathfrak{p}}(I) \in {\mathbb{Z}}$ 只对有限个 ${\mathfrak{p}}$ 非零。

**证明.** **第一步**：若 $0 \neq {\mathfrak{a}} \subseteq {\mathfrak{p}}$，${\mathfrak{p}}$ 极大，则 ${\mathfrak{a}} \subsetneq {\mathfrak{p}}^{-1}{\mathfrak{a}} \subseteq A$。后一包含由 ${\mathfrak{p}}^{-1}{\mathfrak{a}} \subseteq {\mathfrak{p}}^{-1}{\mathfrak{p}} = A$ 得到。若 ${\mathfrak{p}}^{-1}{\mathfrak{a}} = {\mathfrak{a}}$：因 ${\mathfrak{p}}^{-1} \neq A$（否则 $A = {\mathfrak{p}}{\mathfrak{p}}^{-1} = {\mathfrak{p}}$），取 $x \in {\mathfrak{p}}^{-1}\setminus A$，则 $x{\mathfrak{a}} \subseteq {\mathfrak{a}}$，而 ${\mathfrak{a}}$ 是有限生成忠实 $A$-模，由行列式技巧 $x$ 在 $A$ 上整，于是 $x \in A$，矛盾。

  **第二步（存在性）**：若存在不能写成素理想之积的非零真理想，由 Noether 性取其中极大者 ${\mathfrak{a}}$，再取极大理想 ${\mathfrak{p}} \supseteq {\mathfrak{a}}$。${\mathfrak{a}} \neq {\mathfrak{p}}$，由第一步 ${\mathfrak{b}} = {\mathfrak{p}}^{-1}{\mathfrak{a}}$ 是严格包含 ${\mathfrak{a}}$ 的理想；若 ${\mathfrak{b}} = A$ 则 ${\mathfrak{a}} = {\mathfrak{p}}$，矛盾；故 ${\mathfrak{b}}$ 是非零真理想，由 ${\mathfrak{a}}$ 的极大性 ${\mathfrak{b}}$ 是素理想之积，从而 ${\mathfrak{a}} = {\mathfrak{p}}{\mathfrak{b}}$ 也是，矛盾。

  **第三步（唯一性）**：设 ${\mathfrak{p}}_1\cdots{\mathfrak{p}}_r = {\mathfrak{q}}_1\cdots{\mathfrak{q}}_s$。素理想 ${\mathfrak{p}}_1$ 包含右端，故包含某个 ${\mathfrak{q}}_j$；${\mathfrak{q}}_j$ 极大，故 ${\mathfrak{p}}_1 = {\mathfrak{q}}_j$。两边乘以 ${\mathfrak{p}}_1^{-1}$ 后对 $r$ 归纳。对分式理想 $I$，取 $d$ 使 $dI \subseteq A$，则 $I = (dA)^{-1}(dI)$，分解 $dA$ 与 $dI$ 即得存在性；唯一性在两边乘以足够高的素理想幂后化为整理想的情形。 $\blacksquare$

> [!IMPORTANT] 推论 1.17（包含即整除）
> 对 Dedekind 整环中的非零理想 ${\mathfrak{a}}, {\mathfrak{b}}$：${\mathfrak{a}} \supseteq {\mathfrak{b}}$ 当且仅当存在理想 $\mathfrak{c}$ 使 ${\mathfrak{b}} = {\mathfrak{a}}\mathfrak{c}$，当且仅当 $v_{\mathfrak{p}}({\mathfrak{a}}) \leq v_{\mathfrak{p}}({\mathfrak{b}})$ 对一切 ${\mathfrak{p}}$ 成立。于是 $v_{\mathfrak{p}}({\mathfrak{a}} + {\mathfrak{b}}) = \min\{v_{\mathfrak{p}}({\mathfrak{a}}), v_{\mathfrak{p}}({\mathfrak{b}})\}$，$v_{\mathfrak{p}}({\mathfrak{a}}\cap{\mathfrak{b}}) = \max\{v_{\mathfrak{p}}({\mathfrak{a}}), v_{\mathfrak{p}}({\mathfrak{b}})\}$。对 $0 \neq x \in K$，$v_{\mathfrak{p}}(xA)$ 等于 $x$ 在 DVR $A_{\mathfrak{p}}$ 中的赋值。

**证明.** 若 ${\mathfrak{a}} \supseteq {\mathfrak{b}}$，令 $\mathfrak{c} = {\mathfrak{a}}^{-1}{\mathfrak{b}} \subseteq {\mathfrak{a}}^{-1}{\mathfrak{a}} = A$，则 ${\mathfrak{b}} = {\mathfrak{a}}\mathfrak{c}$；反向蕴含由定义即得。第二个等价由唯一分解得到。${\mathfrak{a}} + {\mathfrak{b}}$ 是包含两者的最小理想，${\mathfrak{a}}\cap{\mathfrak{b}}$ 是含于两者的最大理想，由前一等价即得 $\min$、$\max$ 公式。最后，把 $xA = \prod_{\mathfrak{q}}{\mathfrak{q}}^{n_{\mathfrak{q}}}$ 局部化到 $A_{\mathfrak{p}}$ 时 ${\mathfrak{q}} \neq {\mathfrak{p}}$ 的因子变为单位理想，故 $xA_{\mathfrak{p}} = ({\mathfrak{p}} A_{\mathfrak{p}})^{v_{\mathfrak{p}}(xA)}$。 $\blacksquare$

#### 例 1.18（${\mathbb{Z}}\lbrack\sqrt{-5}\rbrack$ 中 $6$ 的理想分解）

  $A = {\mathbb{Z}}[\sqrt{-5}] = {\mathcal{O}}_{{\mathbb{Q}}(\sqrt{-5})} \cong {\mathbb{Z}}[x]/(x^2 + 5)$。令 ${\mathfrak{p}}_2 = (2, 1+\sqrt{-5})$，${\mathfrak{p}}_3 = (3, 1+\sqrt{-5})$，${\mathfrak{p}}_3' = (3, 1-\sqrt{-5})$。当 $c^2 \equiv -5 \pmod p$ 时 $A/(p, \sqrt{-5} - c) \cong {\mathbb{Z}}[x]/(x^2 + 5, p, x - c) \cong {\mathbb{F}}_p$，取 $(p, c) = (2, -1), (3, -1), (3, 1)$ 得 $A/{\mathfrak{p}}_2 \cong {\mathbb{F}}_2$，$A/{\mathfrak{p}}_3 \cong A/{\mathfrak{p}}_3' \cong {\mathbb{F}}_3$，三者都是极大理想。直接计算生成元：

$$
\begin{aligned}
{\mathfrak{p}}_2^2 &= (4,\ 2+2\sqrt{-5},\ -4+2\sqrt{-5}) = (2),\\
    {\mathfrak{p}}_3{\mathfrak{p}}_3' &= (9,\ 3-3\sqrt{-5},\ 3+3\sqrt{-5},\ 6) = (3),\\
    {\mathfrak{p}}_2{\mathfrak{p}}_3 &= (6,\ 2+2\sqrt{-5},\ 3+3\sqrt{-5},\ -4+2\sqrt{-5})\\
    &= (1+\sqrt{-5}).
\end{aligned}
$$

  第一式：$(2+2\sqrt{-5}) - (-4+2\sqrt{-5}) = 6$，与 $4$ 合得 $2$，而三个生成元都是 $2$ 的倍数。第二式：$9 - 6 = 3$ 在其中，四个生成元都是 $3$ 的倍数。第三式：$(3+3\sqrt{-5}) - (2+2\sqrt{-5}) = 1+\sqrt{-5}$ 在其中，而 $6 = (1+\sqrt{-5})(1-\sqrt{-5})$，$-4+2\sqrt{-5} = (1+\sqrt{-5})^2$。同理（注意 ${\mathfrak{p}}_2 = (2, 1-\sqrt{-5})$）${\mathfrak{p}}_2{\mathfrak{p}}_3' = (1-\sqrt{-5})$。于是

$$
(6) = {\mathfrak{p}}_2^2\,{\mathfrak{p}}_3\,{\mathfrak{p}}_3' = ({\mathfrak{p}}_2{\mathfrak{p}}_3)({\mathfrak{p}}_2{\mathfrak{p}}_3'),
$$

  $6 = 2\cdot 3$ 与 $6 = (1+\sqrt{-5})(1-\sqrt{-5})$ 只是同一组素理想的两种组合。${\mathfrak{p}}_2$ 不是主理想：若 ${\mathfrak{p}}_2 = (\alpha)$，则 $(\alpha^2) = (2) $，而 $A^\times = \{\pm 1\}$，故 $\alpha^2 = \pm 2$，$\operatorname{N}(\alpha) = 2$，即 $a^2 + 5b^2 = 2$，无解。同理若 ${\mathfrak{p}}_3 = (\alpha)$，则 ${\mathfrak{p}}_3' = (\bar\alpha)$，$(3) = (\alpha\bar\alpha)$，$a^2 + 5b^2 = 3$，无解。

## 1.2 类群、单位与素理想分解

### 1.2.1 理想类群、理想范数与类数有限

> [!NOTE] 定义 1.19（理想类群）
> Dedekind 整环 $A$ 的非零主分式理想构成 $\mathcal{I}_A$ 的子群 $\mathcal{P}_A$，商群 $\operatorname{Cl}(A) = \mathcal{I}_A/\mathcal{P}_A$ 称为 $A$ 的**理想类群**（ideal class group）。对数域记 $\operatorname{Cl}(K) = \operatorname{Cl}({\mathcal{O}}_K)$，其阶 $h_K$ 称为**类数**（class number）。有正合列
>
> $$
> 1 \to A^\times \to K^\times \xrightarrow{\ x \mapsto xA\ } \mathcal{I}_A \to \operatorname{Cl}(A) \to 1.
> $$

> [!IMPORTANT] 命题 1.20
> 对 Dedekind 整环 $A$，下列条件等价：$A$ 是主理想整环；$A$ 是唯一分解整环；$\operatorname{Cl}(A) = 1$。

**证明.** 主理想整环是唯一分解整环（卷四第 4.1 节）。设 $A$ 是唯一分解整环，${\mathfrak{p}}$ 是非零素理想：取 $0 \neq a \in {\mathfrak{p}}$ 并分解为素元之积，素理想 ${\mathfrak{p}}$ 必含其中某个素元 $\pi$；$(\pi)$ 是非零素理想，因而极大，故 ${\mathfrak{p}} = (\pi)$。由定理 1.16，所有非零理想都是主理想，$\operatorname{Cl}(A) = 1$。最后，$\operatorname{Cl}(A) = 1$ 恰说明每个非零理想都是主理想。 $\blacksquare$

在几何宇宙中，光滑仿射曲线坐标环的类群就是曲线的 Picard 群（卷四第 11.3 节）：$\operatorname{Cl}(k[x]) = 0$；而对 $A = {\mathbb{C}}[x,y]/(y^2 - x^3 + x)$，映射 $P \mapsto [{\mathfrak{m}}_P]$（无穷远点映到单位元）是椭圆曲线 $E : y^2 = x^3 - x$ 的点群 $E({\mathbb{C}})$ 到 $\operatorname{Cl}(A)$ 的群同构（第 3.1 节），特别地 $\operatorname{Cl}(A)$ 是不可数群。数域的情形则不同：$\operatorname{Cl}({\mathcal{O}}_K)$ 总是有限群。

> [!IMPORTANT] 命题 1.21（理想的范数）
> 对 ${\mathcal{O}}_K$ 的非零理想 ${\mathfrak{a}}$ 定义 $\operatorname{N}({\mathfrak{a}}) = |{\mathcal{O}}_K/{\mathfrak{a}}|$。则 (1) $\operatorname{N}(\alpha{\mathcal{O}}_K) = |\operatorname{N}_{K/{\mathbb{Q}}}(\alpha)|$（$0 \neq \alpha \in {\mathcal{O}}_K$）；(2) $\operatorname{N}({\mathfrak{a}}{\mathfrak{b}}) = \operatorname{N}({\mathfrak{a}})\operatorname{N}({\mathfrak{b}})$，从而 $\operatorname{N}$ 延拓为同态 $\mathcal{I}_{{\mathcal{O}}_K} \to {\mathbb{Q}}_{>0}^\times$；(3) 若 ${\mathfrak{p}} \cap {\mathbb{Z}} = p{\mathbb{Z}}$，则 $\operatorname{N}({\mathfrak{p}}) = p^f$，$f = [{\mathcal{O}}_K/{\mathfrak{p}} : {\mathbb{F}}_p]$。

**证明.** (1) 在整基下乘 $\alpha$ 的矩阵 $m_\alpha \in M_n({\mathbb{Z}})$ 满足 $\det m_\alpha = \operatorname{N}_{K/{\mathbb{Q}}}(\alpha) \neq 0$。由 Smith 标准型 $m_\alpha = U\operatorname{diag}(d_1, \dots, d_n)V$（$U, V \in \mathrm{GL}_n({\mathbb{Z}})$），$|{\mathbb{Z}}^n/m_\alpha{\mathbb{Z}}^n| = |d_1\cdots d_n| = |\det m_\alpha|$。(2) 由唯一分解与中国剩余定理 ${\mathcal{O}}_K/\prod_i{\mathfrak{p}}_i^{e_i} \cong \prod_i{\mathcal{O}}_K/{\mathfrak{p}}_i^{e_i}$，只需证 $\operatorname{N}({\mathfrak{p}}^e) = \operatorname{N}({\mathfrak{p}})^e$。在链 ${\mathcal{O}}_K \supsetneq {\mathfrak{p}} \supsetneq \cdots \supsetneq {\mathfrak{p}}^e$ 中，${\mathfrak{p}}^k/{\mathfrak{p}}^{k+1}$ 是 ${\mathcal{O}}_K/{\mathfrak{p}}$-线性空间，其子空间对应于介于 ${\mathfrak{p}}^{k+1}$ 与 ${\mathfrak{p}}^k$ 之间的理想；由推论 1.17，这样的理想只有两端，故维数为 $1$，$|{\mathfrak{p}}^k/{\mathfrak{p}}^{k+1}| = \operatorname{N}({\mathfrak{p}})$。(3) ${\mathcal{O}}_K/{\mathfrak{p}}$ 是含 ${\mathbb{F}}_p$ 的有限域。 $\blacksquare$

${\mathbb{R}}^n$ 中的**格**（lattice）指由一组 ${\mathbb{R}}$-基生成的子群 $\Lambda = {\mathbb{Z}} v_1\oplus\cdots\oplus{\mathbb{Z}} v_n$，其**协体积**（covolume）$\operatorname{covol}(\Lambda) = |\det(v_1, \dots, v_n)|$ 是基本平行体 $F = \{\sum_it_iv_i : 0 \leq t_i < 1\}$ 的体积。

> [!IMPORTANT] 定理 1.22（Minkowski 凸体定理）
> 设 $\Lambda \subset {\mathbb{R}}^n$ 为格，$X \subseteq {\mathbb{R}}^n$ 是关于原点对称的可测凸集。若 $\operatorname{vol}(X) > 2^n\operatorname{covol}(\Lambda)$，或 $X$ 紧且 $\operatorname{vol}(X) \geq 2^n\operatorname{covol}(\Lambda)$，则 $X$ 含 $\Lambda$ 的非零点。

**证明.** 设 $\operatorname{vol}(X) > 2^n\operatorname{covol}(\Lambda)$，令 $S = \frac12X$，则 $\operatorname{vol}(S) > \operatorname{vol}(F)$。由 ${\mathbb{R}}^n = \bigsqcup_{\lambda\in\Lambda}(\lambda + F)$ 得

$$
\sum_{\lambda\in\Lambda}\operatorname{vol}\bigl((S - \lambda)\cap F\bigr) = \operatorname{vol}(S) > \operatorname{vol}(F),
$$

  故存在 $\lambda \neq \mu$ 使 $(S - \lambda)\cap(S - \mu) \neq \emptyset$，即 $x - \lambda = y - \mu$，$x, y \in S$。于是 $0 \neq \lambda - \mu = x - y = \frac12(2x) + \frac12(-2y) \in X$，因为 $2x, -2y \in X$ 且 $X$ 凸。若 $X$ 紧且只有 $\geq$，对每个 $0 < \varepsilon \leq 1$，$(1+\varepsilon)X$ 含非零格点；因 $0 \in X$ 且 $X$ 凸，这些格点都落在紧集 $2X$ 中，只有有限个，故某个非零格点属于一切 $(1+\varepsilon)X$（$0 < \varepsilon \leq 1$），从而属于闭集 $X$。 $\blacksquare$

Minkowski 凸体定理给出格中最短非零向量长度的上界，其在格密码中的应用见卷九第 19 章。

设 $K$ 有 $r$ 个实嵌入 $\sigma_1, \dots, \sigma_r$ 与 $s$ 对共轭复嵌入，每对取一个 $\sigma_{r+1}, \dots, \sigma_{r+s}$，$n = r + 2s$。典范嵌入 $j : K \to {\mathbb{R}}^r\times{\mathbb{C}}^s \cong {\mathbb{R}}^n$ 定义为 $j(\alpha) = (\sigma_1\alpha, \dots, \sigma_{r+s}\alpha)$，其中 ${\mathbb{C}}$ 经 $(\operatorname{Re}, \operatorname{Im})$ 等同于 ${\mathbb{R}}^2$。

> [!IMPORTANT] 引理 1.23（理想格的协体积）
> 对 ${\mathcal{O}}_K$ 的非零理想 ${\mathfrak{a}}$，$j({\mathfrak{a}})$ 是 ${\mathbb{R}}^n$ 中的格，且 $\operatorname{covol}(j({\mathfrak{a}})) = 2^{-s}\,\operatorname{N}({\mathfrak{a}})\,|d_K|^{1/2}$。

**证明.** 取 ${\mathfrak{a}}$ 的 ${\mathbb{Z}}$-基 $\alpha_1, \dots, \alpha_n$。令 $B$ 为第 $i$ 行是 $\bigl(\sigma_k(\alpha_i)\bigr)_{k\leq r+s}$ 后接 $\bigl(\bar\sigma_k(\alpha_i)\bigr)_{k>r}$ 的复矩阵，$M$ 为第 $i$ 行是 $j(\alpha_i)$ 的实矩阵。由 $\det(\operatorname{Re}z + i\operatorname{Im}z,\ \operatorname{Re}z - i\operatorname{Im}z) = -2i\det(\operatorname{Re}z, \operatorname{Im}z)$（按列），$|\det B| = 2^s|\det M|$。$B$ 的各列恰是全部 $n$ 个嵌入（顺序不计），由引理 1.5 与指数公式，$(\det B)^2 = D(\alpha_1, \dots, \alpha_n) = [{\mathcal{O}}_K : {\mathfrak{a}}]^2d_K$。故 $|\det M| = 2^{-s}\operatorname{N}({\mathfrak{a}})|d_K|^{1/2} \neq 0$。 $\blacksquare$

> [!IMPORTANT] 定理 1.24（类数有限）
> 数域 $K$ 的每个理想类都含一个整理想 ${\mathfrak{a}}$，满足
>
> $$
> \operatorname{N}({\mathfrak{a}}) \leq \Bigl(\frac2\pi\Bigr)^s|d_K|^{1/2}.
> $$
>
>   范数有界的整理想只有有限个，故 $h_K < \infty$。

**证明.** **第一步**：对非零理想 ${\mathfrak{b}}$，存在 $0 \neq \alpha \in {\mathfrak{b}}$ 使 $|\operatorname{N}_{K/{\mathbb{Q}}}(\alpha)| \leq C \coloneqq (2/\pi)^s\operatorname{N}({\mathfrak{b}})|d_K|^{1/2}$。取正数 $c_1, \dots, c_{r+s}$ 使 $\prod_{i\leq r}c_i\prod_{k>r}c_k^2 = C$，令 $X = \{|x_i| \leq c_i\ (i \leq r),\ |z_k| \leq c_k\ (k > r)\}$。它紧、凸、对称，体积为 $\prod_{i\leq r}(2c_i)\prod_{k>r}(\pi c_k^2) = 2^r\pi^sC = 2^{r+s}\operatorname{N}({\mathfrak{b}})|d_K|^{1/2}$，恰为 $2^n\operatorname{covol}(j({\mathfrak{b}}))$（引理 1.23）。由定理 1.22，存在 $0 \neq \alpha \in {\mathfrak{b}}$ 使 $j(\alpha) \in X$，于是 $|\operatorname{N}(\alpha)| = \prod_{i\leq r}|\sigma_i\alpha|\prod_{k>r}|\sigma_k\alpha|^2 \leq C$。

  **第二步**：任给理想类 $[\mathfrak{c}]$，取 $0 \neq d \in {\mathcal{O}}_K$ 使 ${\mathfrak{b}} \coloneqq d\mathfrak{c}^{-1} \subseteq {\mathcal{O}}_K$。按第一步取 $\alpha \in {\mathfrak{b}}$；由推论 1.17，$\alpha{\mathcal{O}}_K = {\mathfrak{b}}{\mathfrak{a}}$，${\mathfrak{a}}$ 为整理想，且 $[{\mathfrak{a}}] = [{\mathfrak{b}}]^{-1} = [\mathfrak{c}]$。由命题 1.21，$\operatorname{N}({\mathfrak{a}}) = |\operatorname{N}(\alpha)|/\operatorname{N}({\mathfrak{b}}) \leq (2/\pi)^s|d_K|^{1/2}$。

  **第三步**：若 $\operatorname{N}({\mathfrak{a}}) = m$，则 $m$ 零化 ${\mathcal{O}}_K/{\mathfrak{a}}$，故 $m \in {\mathfrak{a}}$，${\mathfrak{a}}$ 对应于有限环 ${\mathcal{O}}_K/m{\mathcal{O}}_K$ 的一个理想。因此范数不超过给定界的整理想只有有限个。 $\blacksquare$

> **注 1.25（Minkowski 界）**：
  用凸体 $X(t) = \{\sum_{i\leq r}|x_i| + 2\sum_{k>r}|z_k| \leq t\}$ 代替上面的长方体，其体积为 $2^r(\pi/2)^st^n/n!$，再配合算术–几何平均不等式 $|\operatorname{N}(\alpha)| \leq (t/n)^n$，可把界改进为 **Minkowski 界** $M_K = \frac{n!}{n^n}\bigl(\frac4\pi\bigr)^s|d_K|^{1/2}$；对虚二次域两者都等于 $\frac2\pi|d_K|^{1/2}$。由 $\operatorname{N}({\mathfrak{a}}) \geq 1$ 得 $|d_K|^{1/2} \geq \frac{n^n}{n!}\bigl(\frac\pi4\bigr)^{n/2} > 1$（$n \geq 2$），结合定理 1.37，${\mathbb{Q}}$ 的每个真扩张都有分歧素数。

#### 例 1.26（几个虚二次域的类群）

  (1) 对 $K = {\mathbb{Q}}(i), {\mathbb{Q}}(\sqrt{-2}), {\mathbb{Q}}(\sqrt{-3}), {\mathbb{Q}}(\sqrt{-7})$，$|d_K| = 4, 8, 3, 7$，界 $\frac2\pi|d_K|^{1/2}$ 依次约为 $1.27, 1.80, 1.10, 1.68$，均小于 $2$，每个类都含 ${\mathcal{O}}_K$，故 $h_K = 1$。(2) $K = {\mathbb{Q}}(\sqrt{-5})$，$d_K = -20$，界约为 $2.85$。每个类含范数 $\leq 2$ 的整理想，即 ${\mathcal{O}}_K$ 或范数为 $2$ 的素理想；后者含 $2$，整除 $(2) = {\mathfrak{p}}_2^2$，只能是 ${\mathfrak{p}}_2$。由例 1.18，${\mathfrak{p}}_2$ 非主而 ${\mathfrak{p}}_2^2 = (2) $，故 $\operatorname{Cl}({\mathbb{Q}}(\sqrt{-5})) \cong {\mathbb{Z}}/2$，由 $[{\mathfrak{p}}_2]$ 生成；又 ${\mathfrak{p}}_2{\mathfrak{p}}_3 = (1+\sqrt{-5})$ 给出 $[{\mathfrak{p}}_3] = [{\mathfrak{p}}_2]^{-1} = [{\mathfrak{p}}_2]$。

### 1.2.2 Dirichlet 单位定理与 Pell 方程

> [!IMPORTANT] 引理 1.27（单位与有界共轭）
> (1) $\alpha \in {\mathcal{O}}_K$ 是单位当且仅当 $\operatorname{N}_{K/{\mathbb{Q}}}(\alpha) = \pm 1$。(2) 对任意 $M > 0$，满足 $|\sigma(\alpha)| \leq M$（对一切嵌入 $\sigma$）的 $\alpha \in {\mathcal{O}}_K$ 只有有限个；特别地，所有共轭的绝对值都为 $1$ 的代数整数是单位根，$K$ 中的单位根群 $\mu_K$ 是有限循环群。

**证明.** (1) 若 $\alpha\beta = 1$，则 $\operatorname{N}(\alpha)\operatorname{N}(\beta) = 1$ 且二者为整数。反之 $\alpha\cdot\bigl(\operatorname{N}(\alpha)/\alpha\bigr) = \pm 1$，而 $\operatorname{N}(\alpha)/\alpha = \prod_{\sigma \neq \mathrm{id}}\sigma(\alpha) \in {\mathcal{O}}_K$。(2) $\alpha$ 的特征多项式 $\prod_\sigma(x - \sigma\alpha) \in {\mathbb{Z}}[x]$ 的系数被只依赖于 $n, M$ 的常数界住，这样的多项式只有有限个。若所有 $|\sigma\alpha| = 1$，则 $\{\alpha^k\}_{k\geq 1}$ 有限，$\alpha$ 是单位根。域的乘法群的有限子群是循环群。 $\blacksquare$

> [!IMPORTANT] 定理 1.28（Dirichlet 单位定理）
> ${\mathcal{O}}_K^\times \cong \mu_K\times{\mathbb{Z}}^{r+s-1}$。

**证明要点.** 考虑对数嵌入

$$
\ell : {\mathcal{O}}_K^\times \to {\mathbb{R}}^{r+s},\quad u \mapsto \bigl((\log|\sigma_iu|)_{i\leq r},\ (2\log|\sigma_ku|)_{k>r}\bigr).
$$

  它是群同态；由 $|\operatorname{N}(u)| = 1$，像落在超平面 $H = \{\sum x_i = 0\} \cong {\mathbb{R}}^{r+s-1}$ 中。由引理 1.27(2)，$\operatorname{ker}\ell = \mu_K$，且 $H$ 的有界集只含 $\ell({\mathcal{O}}_K^\times)$ 的有限个点，故 $\ell({\mathcal{O}}_K^\times)$ 是 $H$ 的离散子群，即秩不超过 $r+s-1$ 的格；于是 ${\mathcal{O}}_K^\times \cong \mu_K\times{\mathbb{Z}}^t$，$t \leq r+s-1$。关键是证明 $t = r+s-1$，即构造足够多的单位。对固定的 $m \leq r+s$，在定理 1.24 第一步中（取 ${\mathfrak{b}} = {\mathcal{O}}_K$）让 $c_m$ 很大而其余 $c_k$ 很小，并保持乘积为 $C$，得到 $|\operatorname{N}(\alpha)| \leq C$ 且 $\log|\sigma_k\alpha|$（$k \neq m$）很负的 $\alpha \in {\mathcal{O}}_K$。范数不超过 $C$ 的主理想只有有限个 $\beta_1{\mathcal{O}}_K, \dots, \beta_N{\mathcal{O}}_K$，故 $\alpha = \beta_iu$，$u$ 为单位，$\ell(u)$ 与 $\ell(\alpha)$ 相差一个有界向量。如此得到单位 $u_m$，$\ell(u_m)$ 的第 $k$ 个分量（$k \neq m$）都为负。以 $\ell(u_1), \dots, \ell(u_{r+s})$ 为行的方阵行和为零、非对角元皆负，删去最后一行一列后严格对角占优，因而可逆，故 $\ell({\mathcal{O}}_K^\times)$ 张成 $H$。 $\blacksquare$

设 $u_1, \dots, u_{r+s-1}$ 是一组**基本单位**（fundamental units），即 ${\mathcal{O}}_K^\times/\mu_K$ 的基。删去 $\ell(u_i)$ 的任一坐标后所得方阵行列式的绝对值与所删坐标无关，称为 $K$ 的**调节子**（regulator）$R_K$。

#### 例 1.29（实二次域与 Pell 方程）

  实二次域有 $r = 2$，$s = 0$，${\mathcal{O}}_K^\times = \{\pm\varepsilon^k : k \in {\mathbb{Z}}\}$，基本单位 $\varepsilon > 1$，$R_K = \log\varepsilon$。当 $d \equiv 2, 3 \pmod 4$ 时，单位就是 Pell 方程 $x^2 - dy^2 = \pm 1$ 的整数解 $x + y\sqrt d$。例如 ${\mathbb{Q}}(\sqrt2)$：$\varepsilon = 1 + \sqrt2$，$\operatorname{N}\varepsilon = -1$；${\mathbb{Q}}(\sqrt3)$：$\varepsilon = 2 + \sqrt3$；${\mathbb{Q}}(\sqrt5)$：$\varepsilon = \frac{1+\sqrt5}{2}$；${\mathbb{Q}}(\sqrt{94})$：$\varepsilon = 2143295 + 221064\sqrt{94}$。$x^2 - 61y^2 = 1$ 的最小正解为 $(1766319049, 226153980)$，它对应 $\varepsilon^6$，其中 $\varepsilon = \frac{39+5\sqrt{61}}{2}$，$\operatorname{N}\varepsilon = -1$。在几何宇宙中，$k[x]^\times = k^\times$ 只含常数单位；与 ${\mathcal{O}}_K^\times$ 对应的是允许在若干点有极点的函数，例如 $k[x, x^{-1}]^\times = k^\times\times x^{\mathbb{Z}}$。

### 1.2.3 连分数、Diophantine 逼近与超越数

Pell 方程的基本解与代数数的有理逼近由**简单连分数**（simple continued fraction）统一刻画。对实数 $\alpha$，递归取 $a_0 = \lfloor\alpha\rfloor$，$\alpha_0 = \alpha - a_0$；若 $\alpha_k \neq 0$，令 $a_{k+1} = \lfloor 1/\alpha_k\rfloor \in {\mathbb{Z}}_{\ge 1}$，$\alpha_{k+1} = 1/\alpha_k - a_{k+1}$，记作 $\alpha = [a_0; a_1, a_2, \dots]$。定义**渐近分数**（convergents）$p_k/q_k$：初值 $p_{-2} = 0, p_{-1} = 1, q_{-2} = 1, q_{-1} = 0$，递推

$$
p_k = a_k p_{k-1} + p_{k-2}, \qquad q_k = a_k q_{k-1} + q_{k-2} \quad (k \ge 0).
$$

由矩阵乘法 $\left(\begin{smallmatrix} p_k & p_{k-1}\\ q_k & q_{k-1}\end{smallmatrix}\right) = \prod_{j=0}^k \left(\begin{smallmatrix} a_j & 1\\ 1 & 0\end{smallmatrix}\right)$ 取行列式得 $p_k q_{k-1} - p_{k-1} q_k = (-1)^{k-1}$，故 $\gcd(p_k, q_k) = 1$；且对无理数 $\alpha$ 有 $|\alpha - p_k/q_k| < 1/(q_k q_{k+1}) \le 1/q_k^2$。经典 Lagrange 定理（证明从略）断言：实无理数 $\alpha$ 的连分数最终周期当且仅当 $\alpha$ 是二次无理数；特别地，对非平方正整数 $d$，$\sqrt d = [a_0; \overline{a_1, \dots, a_\ell}]$ 的渐近分数满足 $p_{\ell-1}^2 - d q_{\ell-1}^2 = (-1)^\ell$，直接给出例 1.29 中 Pell 方程的基本解。

对于一般实数，有理逼近的普遍上界由 Dirichlet 给出，而代数数难以被有理数过快逼近的性质则构成判别超越数的基础。

> [!IMPORTANT] 定理 1.30（Dirichlet 逼近定理）
> 对任意 $\alpha \in {\mathbb{R}}$ 与正整数 $Q$，存在整数 $p, q$ 满足 $1 \le q \le Q$ 且 $|q\alpha - p| < 1/Q$，从而 $|\alpha - p/q| < 1/(qQ) \le 1/q^2$。特别地，若 $\alpha$ 无理，则存在无穷多个既约分数 $p/q$（$q \ge 1$）满足 $|\alpha - p/q| < 1/q^2$。

**证明.** 将区间 $[0, 1)$ 均分为 $Q$ 个左闭右开子区间 $[j/Q, (j+1)/Q)$（$0 \le j < Q$）。考察 $Q + 1$ 个小数部分 $\{k\alpha\} = k\alpha - \lfloor k\alpha\rfloor \in [0, 1)$（$0 \le k \le Q$）。由抽屉原理，存在 $0 \le k_1 < k_2 \le Q$ 使 $\{k_1\alpha\}$ 与 $\{k_2\alpha\}$ 落入同一子区间。令 $q = k_2 - k_1 \in \{1, \dots, Q\}$ 与 $p = \lfloor k_2\alpha\rfloor - \lfloor k_1\alpha\rfloor \in {\mathbb{Z}}$，则 $|q\alpha - p| = |\{k_2\alpha\} - \{k_1\alpha\}| < 1/Q$。若 $\alpha$ 无理，则每次所得 $q\alpha - p \neq 0$，迭代取 $Q' > |q\alpha - p|^{-1}$ 即得无穷多个不同的既约逼近分数。 $\blacksquare$

在无理数情形，Hurwitz 定理进一步说明常数 $1$ 可改进为 $1/\sqrt5$，而对黄金比例 $\phi = \frac{1+\sqrt5}{2} = [1; \overline{1}]$ 该常数最优。反之，代数无理数的有理逼近误差有幂次下界。

> [!IMPORTANT] 定理 1.31（Liouville 逼近定理）
> 设 $\alpha \in {\mathbb{R}}$ 是次数为 $d \ge 2$ 的代数数。则存在常数 $c(\alpha) > 0$，使对一切有理数 $p/q$（$q \ge 1$）有
>
> $$
> \Bigl|\alpha - \frac pq\Bigr| \ge \frac{c(\alpha)}{q^d}.
> $$
>
>   由此，**Liouville 数** $\beta \coloneqq \sum_{k=1}^\infty 10^{-k!}$ 是超越数。

**证明.** 取 $\alpha$ 在 ${\mathbb{Z}}[x]$ 中的本原不可约多项式 $f$，$\deg f = d \ge 2$。因 $f$ 不可约且 $d \ge 2$，$f(p/q) \neq 0$，而 $q^d f(p/q) \in {\mathbb{Z}} \setminus \{0\}$，故 $|f(p/q)| \ge q^{-d}$。令 $M \coloneqq \max_{|t-\alpha| \le 1} |f'(t)| > 0$，$c(\alpha) \coloneqq \min\{1, M^{-1}\}$。若 $|\alpha - p/q| \ge 1$，不等式显然成立；若 $|\alpha - p/q| < 1$，由中值定理存在介于 $\alpha$ 与 $p/q$ 之间的 $\xi$ 使 $f(p/q) = f(p/q) - f(\alpha) = f'(\xi)(p/q - \alpha)$，从而

$$
\Bigl|\alpha - \frac pq\Bigr| = \frac{|f(p/q)|}{|f'(\xi)|} \ge \frac{1}{Mq^d} \ge \frac{c(\alpha)}{q^d}.
$$

  对 $\beta = \sum_{k=1}^\infty 10^{-k!}$，令 $q_N = 10^{N!}$、$p_N = q_N \sum_{k=1}^N 10^{-k!} \in {\mathbb{Z}}$，则 $0 < \beta - p_N/q_N = \sum_{k > N} 10^{-k!} < 2 \cdot 10^{-(N+1)!} = 2 q_N^{-(N+1)}$。若 $\beta$ 为 $d$ 次代数数（$d \ge 2$，因 $\beta$ 的十进制展开不循环故无理），取充分大的 $N$ 使 $2 q_N^{d - N - 1} < c(\beta)$ 即得矛盾。 $\blacksquare$

经由 Thue（指数 $d/2 + 1$）与 Siegel（指数 $2\sqrt d$）的推进，Roth 证明了代数无理数的最佳逼近指数恰为 $2$：

> [!IMPORTANT] 定理 1.32（Thue–Siegel–Roth 定理）
> 设 $\alpha \in {\mathbb{R}}$ 为代数无理数。对任意 $\varepsilon > 0$，满足 $|\alpha - p/q| < q^{-2-\varepsilon}$ 的既约分数 $p/q$（$q \ge 1$）只有有限个。

证明从略（核心是构造在 $(\alpha, \dots, \alpha)$ 处高阶消失的辅助多元整系数多项式，并控制其在逼近点列处的消失指标）。对比定理 1.30，指数 $2$ 不能再降低；然而 Roth 的证明是非构造性的，无法直接给出解的高度有效上界（有效界由 Baker 的对数线性型理论在部分情形补足）。定理 1.32 立即推出**Thue 方程**的有限性：若 $F(x, y) \in {\mathbb{Z}}[x, y]$ 是次数 $d \ge 3$ 的不可约齐次多项式，$m \in {\mathbb{Z}} \setminus \{0\}$，则方程 $F(x, y) = m$ 仅有有限组整数解。

另一条处理特定经典常数（如 $e$、$\pi$）超越性的路线由 Hermite 与 Lindemann 开创，并由 Weierstrass 概括为以下定理（证明从略：构造带阶乘因子的辅助整系数多项式与指数积分恒等式，利用对称多项式化为代数整数后比较整除性与模长估计导出矛盾）。

> [!IMPORTANT] 定理 1.33（Lindemann–Weierstrass 定理）
> 若 $\alpha_1, \dots, \alpha_n \in {\mathbb{C}}$ 为两两互异的代数数，则 $e^{\alpha_1}, \dots, e^{\alpha_n}$ 在代数数域 ${\overline{\mathbb{Q}}}$ 上线性无关。等价地，若 $\beta_1, \dots, \beta_m \in {\overline{\mathbb{Q}}}$ 在 ${\mathbb{Q}}$ 上线性无关，则 $e^{\beta_1}, \dots, e^{\beta_m}$ 在 ${\mathbb{Q}}$ 上代数无关。

直接推论包括：(1) 对任意非零代数数 $\alpha$，$e^\alpha$ 为超越数（取 $\alpha_1 = 0, \alpha_2 = \alpha$），特别地 $e$ 是超越数；(2) $\pi$ 是超越数：否则 $i\pi \neq 0$ 为代数数，与 $e^{i\pi} + 1 = 0$ 矛盾。由此与卷四第 8.1 节尺规作图的域扩张判据结合，得到化圆为方不可解的严格结论；(3) 对非零代数数 $\alpha$，$\sin\alpha, \cos\alpha$ 为超越数，对 $\alpha \in {\overline{\mathbb{Q}}} \setminus \{0, 1\}$，$\ln\alpha$ 为超越数。

### 1.2.4 素理想分解与 Dedekind–Kummer 定理

设 $L/K$ 是数域的 $n$ 次扩张，${\mathfrak{p}}$ 是 ${\mathcal{O}}_K$ 的非零素理想。由定理 1.16，${\mathfrak{p}}{\mathcal{O}}_L = {\mathfrak{P}}_1^{e_1}\cdots{\mathfrak{P}}_g^{e_g}$，其中 ${\mathfrak{P}}_i$ 恰是 ${\mathcal{O}}_L$ 中满足 ${\mathfrak{P}}\cap{\mathcal{O}}_K = {\mathfrak{p}}$ 的素理想（推论 1.17）。$e_i = e({\mathfrak{P}}_i/{\mathfrak{p}})$ 称为**分歧指数**（ramification index），$f_i = f({\mathfrak{P}}_i/{\mathfrak{p}}) = [{\mathcal{O}}_L/{\mathfrak{P}}_i : {\mathcal{O}}_K/{\mathfrak{p}}]$ 称为**剩余次数**（residue degree）。若某 $e_i > 1$，称 ${\mathfrak{p}}$ 在 $L$ 中**分歧**（ramified）；若 $g = n$，称 ${\mathfrak{p}}$ **完全分裂**（splits completely）；若 $g = 1$ 且 $e_1 = 1$，称 ${\mathfrak{p}}$ **惯性**（inert）。

> [!IMPORTANT] 定理 1.34（基本等式）
> $\sum_{i=1}^ge_if_i = n$。若 $L/K$ 是 Galois 扩张，则 $\operatorname{Gal}(L/K)$ 在 $\{{\mathfrak{P}}_1, \dots, {\mathfrak{P}}_g\}$ 上的作用传递，从而 $e_i = e$，$f_i = f$，$efg = n$。

**证明.** 对 $K = {\mathbb{Q}}$，${\mathfrak{p}} = (p)$ 给出证明；一般情形把 ${\mathcal{O}}_K$ 换成 DVR $({\mathcal{O}}_K)_{\mathfrak{p}}$：${\mathcal{O}}_L$ 是有限生成 ${\mathcal{O}}_K$-模，其局部化 $({\mathcal{O}}_L)_{\mathfrak{p}}$ 是 DVR 上的有限生成无挠模，因而是秩 $n$ 的自由模，而 $({\mathcal{O}}_L)_{\mathfrak{p}}/{\mathfrak{p}}({\mathcal{O}}_L)_{\mathfrak{p}} \cong {\mathcal{O}}_L/{\mathfrak{p}}{\mathcal{O}}_L$，下面的论证照搬。${\mathcal{O}}_L \cong {\mathbb{Z}}^n$，故 $\dim_{{\mathbb{F}}_p}{\mathcal{O}}_L/p{\mathcal{O}}_L = n$。由中国剩余定理 ${\mathcal{O}}_L/p{\mathcal{O}}_L \cong \prod_i{\mathcal{O}}_L/{\mathfrak{P}}_i^{e_i}$；如命题 1.21 的证明，${\mathcal{O}}_L/{\mathfrak{P}}_i^{e_i}$ 有一串 $e_i$ 个子商，每个都是一维 ${\mathcal{O}}_L/{\mathfrak{P}}_i$-空间，即 $f_i$ 维 ${\mathbb{F}}_p$-空间，故 $\dim_{{\mathbb{F}}_p}{\mathcal{O}}_L/{\mathfrak{P}}_i^{e_i} = e_if_i$。

  设 $L/K$ Galois，$G = \operatorname{Gal}(L/K)$。$\sigma \in G$ 保持 ${\mathcal{O}}_L$ 与 ${\mathfrak{p}}{\mathcal{O}}_L$，故置换 $\{{\mathfrak{P}}_i\}$。若某个 $\mathfrak{Q} \mid {\mathfrak{p}}$ 不在 ${\mathfrak{P}}$ 的轨道 $\{\sigma{\mathfrak{P}}\}$ 中，由中国剩余定理取 $\beta \in \mathfrak{Q}$ 使 $\beta \equiv 1 \pmod{\sigma{\mathfrak{P}}}$ 对一切 $\sigma$ 成立。则 $\operatorname{N}_{L/K}(\beta) = \prod_\sigma\sigma(\beta) \in \mathfrak{Q}\cap{\mathcal{O}}_K = {\mathfrak{p}} \subseteq {\mathfrak{P}}$，素理想 ${\mathfrak{P}}$ 含某个 $\sigma(\beta)$，即 $\beta \in \sigma^{-1}{\mathfrak{P}}$，矛盾。$\sigma$ 把 ${\mathfrak{p}}{\mathcal{O}}_L$ 的分解变为自身的分解，并诱导 ${\mathcal{O}}_L/{\mathfrak{P}} \cong {\mathcal{O}}_L/\sigma{\mathfrak{P}}$，故各 $e_i$、$f_i$ 分别相等。 $\blacksquare$

> [!IMPORTANT] 定理 1.35（Dedekind–Kummer）
> 设 $K = {\mathbb{Q}}(\alpha)$，$\alpha \in {\mathcal{O}}_K$ 的极小多项式为 $f \in {\mathbb{Z}}[x]$，素数 $p \nmid [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$。设 $\bar f = \prod_{i=1}^g\bar g_i^{e_i}$ 是 ${\mathbb{F}}_p[x]$ 中的分解（$\bar g_i$ 互异、首一、不可约），$g_i \in {\mathbb{Z}}[x]$ 为其首一提升。则 ${\mathfrak{P}}_i = (p, g_i(\alpha))$ 是互异的素理想，
>
> $$
> p{\mathcal{O}}_K = {\mathfrak{P}}_1^{e_1}\cdots{\mathfrak{P}}_g^{e_g},\qquad [{\mathcal{O}}_K/{\mathfrak{P}}_i : {\mathbb{F}}_p] = \deg g_i.
> $$

**证明.** 先证 ${\mathbb{Z}}[\alpha]/p{\mathbb{Z}}[\alpha] \to {\mathcal{O}}_K/p{\mathcal{O}}_K$ 是同构。两边都有 $p^n$ 个元素，只需证单射：设 $x \in {\mathbb{Z}}[\alpha]\cap p{\mathcal{O}}_K$，$x = py$，$y \in {\mathcal{O}}_K$；记 $m = [{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]]$，取 $u, v \in {\mathbb{Z}}$ 使 $um + vp = 1$，则 $y = u(my) + vx \in {\mathbb{Z}}[\alpha]$，故 $x \in p{\mathbb{Z}}[\alpha]$。于是 ${\mathcal{O}}_K/p{\mathcal{O}}_K \cong {\mathbb{Z}}[x]/(p, f) \cong {\mathbb{F}}_p[x]/(\bar f)$。后者的极大理想恰为 $(\bar g_i)$，剩余域 ${\mathbb{F}}_p[x]/(\bar g_i)$ 的次数为 $\deg g_i$；它们对应于 ${\mathcal{O}}_K$ 中包含 $p$ 的素理想 ${\mathfrak{P}}_i = (p, g_i(\alpha))$。又 $\prod_ig_i(\alpha)^{e_i} \equiv f(\alpha) = 0 \pmod{p{\mathcal{O}}_K}$，故

$$
\textstyle\prod_i{\mathfrak{P}}_i^{e_i} \subseteq p{\mathcal{O}}_K + \prod_ig_i(\alpha)^{e_i}{\mathcal{O}}_K = p{\mathcal{O}}_K.
$$

  由推论 1.17，$p{\mathcal{O}}_K = \prod_i{\mathfrak{P}}_i^{d_i}$，$1 \leq d_i \leq e_i$。由定理 1.34，$\sum_id_i\deg g_i = n = \deg f = \sum_ie_i\deg g_i$，故 $d_i = e_i$。 $\blacksquare$

> **注 1.36（指数条件不可去掉）**：
  设 $\alpha$ 是 $f = x^3 + x^2 - 2x + 8$ 的根（$f$ 没有有理根，故不可约），$K = {\mathbb{Q}}(\alpha)$，$\operatorname{disc}(f) = -2012 = -4\cdot 503$。$\beta = \frac{\alpha^2 + \alpha}{2}$ 的极小多项式为 $x^3 - 2x^2 + 3x - 10$，故 $\beta \in {\mathcal{O}}_K$；由 $\alpha^2 = 2\beta - \alpha$ 与引理 1.5(1)，$D(1, \alpha, \beta) = \operatorname{disc}(f)/4 = -503$ 无平方因子，所以 $1, \alpha, \beta$ 是整基，$d_K = -503$，$[{\mathcal{O}}_K : {\mathbb{Z}}[\alpha]] = 2$。直接计算得 $\alpha\beta = \alpha - 4$，$\beta^2 = \beta - 2\alpha - 2$，于是在 ${\mathcal{O}}_K/2{\mathcal{O}}_K$ 中 $\bar\alpha^2 = \bar\alpha$，$\bar\beta^2 = \bar\beta$；特征 $2$ 下 $(u + v)^2 = u^2 + v^2$，故这个 $8$ 元 ${\mathbb{F}}_2$-代数的每个元素都满足 $t^2 = t$，它约化且各剩余域都是 ${\mathbb{F}}_2$，从而同构于 ${\mathbb{F}}_2^3$：$2$ 在 $K$ 中完全分裂为三个剩余域为 ${\mathbb{F}}_2$ 的素理想。若 $\gamma \in {\mathcal{O}}_K$ 满足 $K = {\mathbb{Q}}(\gamma)$ 且 $2 \nmid [{\mathcal{O}}_K : {\mathbb{Z}}[\gamma]]$，由定理 1.35，$\gamma$ 的极小多项式模 $2$ 应是三个互异首一一次因子之积，而 ${\mathbb{F}}_2[x]$ 中只有 $x$ 与 $x + 1$ 两个。所以每个这样的 $\gamma$ 都满足 $2 \mid [{\mathcal{O}}_K : {\mathbb{Z}}[\gamma]]$；特别地 ${\mathcal{O}}_K$ 不等于任何 ${\mathbb{Z}}[\gamma]$，$2$ 的分解只能直接在 ${\mathcal{O}}_K/2{\mathcal{O}}_K$ 中计算。

> [!IMPORTANT] 定理 1.37（分歧与判别式）
> 素数 $p$ 在数域 $K$ 中分歧当且仅当 $p \mid d_K$。特别地，只有有限个素数分歧。

**证明要点.** 整基的约化是 ${\mathbb{F}}_p$-代数 $R = {\mathcal{O}}_K/p{\mathcal{O}}_K$ 的基，故 $R$ 的迹形式判别式等于 $d_K \bmod p$。$R \cong \prod_i{\mathcal{O}}_K/{\mathfrak{P}}_i^{e_i}$，而判别式在直积下相乘。若某 $e_i > 1$，$R$ 含非零幂零元 $\beta$；对任意 $x$，$m_{\beta x}$ 幂零故迹为零，取 $\beta$ 为基的首元可见 Gram 矩阵首行为零，判别式为 $0$。若所有 $e_i = 1$，$R$ 是有限域之积，有限域的有限扩张可分，由引理 1.5(2) 各因子的判别式非零。 $\blacksquare$

### 1.2.5 二次域与分圆域中的素数分解

对奇素数 $p$ 与 $a \in {\mathbb{Z}}$，Legendre 符号 $\bigl(\frac ap\bigr)$ 在 $p \mid a$ 时为 $0$，在 $a$ 是模 $p$ 的非零平方时为 $1$，否则为 $-1$。

> [!IMPORTANT] 命题 1.38（二次域中的分解律）
> 设 $d \neq 0, 1$ 为无平方因子整数，$K = {\mathbb{Q}}(\sqrt d)$。(1) 奇素数 $p$：若 $p \mid d$，则 $(p) = (p, \sqrt d)^2$ 分歧；若 $\bigl(\frac dp\bigr) = 1$，取 $a^2 \equiv d \pmod p$，则 $(p) = (p, a+\sqrt d)(p, a-\sqrt d)$ 分裂；若 $\bigl(\frac dp\bigr) = -1$，$(p)$ 惯性。(2) $p = 2$：$d \equiv 2, 3 \pmod 4$ 时分歧；$d \equiv 1 \pmod 8$ 时分裂；$d \equiv 5 \pmod 8$ 时惯性。特别地，$p$ 分歧当且仅当 $p \mid d_K$。

**证明.** (1) $[{\mathcal{O}}_K : {\mathbb{Z}}[\sqrt d]] \in \{1, 2\}$ 与 $p$ 互素，对 $x^2 - d \bmod p$ 应用定理 1.35：$p \mid d$ 时 $\bar f = x^2$；$\bigl(\frac dp\bigr) = 1$ 时 $\bar f = (x - a)(x + a)$ 且 $a \not\equiv -a$；否则 $\bar f$ 不可约。(2) 若 $d \equiv 2, 3 \pmod 4$，则 ${\mathcal{O}}_K = {\mathbb{Z}}[\sqrt d]$，$x^2 - d$ 模 $2$ 为 $x^2$ 或 $(x+1)^2$。若 $d \equiv 1 \pmod 4$，则 ${\mathcal{O}}_K = {\mathbb{Z}}[\theta]$，$\theta = \frac{1+\sqrt d}{2}$ 的极小多项式 $x^2 - x + \frac{1-d}{4}$ 模 $2$ 为 $x(x+1)$（当 $8 \mid 1-d$）或不可约的 $x^2 + x + 1$（其余情形）。 $\blacksquare$

#### 例 1.39（Gauss 整数与 ${\mathbb{Q}}(\sqrt{-5})$）

  (1) $K = {\mathbb{Q}}(i)$，$d_K = -4$：$(2) = (1+i)^2$；奇素数 $p$ 分裂当且仅当 $\bigl(\frac{-1}{p}\bigr) = 1$，即 $p \equiv 1 \pmod 4$。因 ${\mathbb{Z}}[i]$ 是主理想整环（例 1.26），此时 $(p) = (a+bi)(a-bi)$，$p = a^2 + b^2$：这就是 Fermat 二平方和定理。(2) $K = {\mathbb{Q}}(\sqrt{-5})$，$d_K = -20$：$2, 5$ 分歧；由二次互反律（定理 1.64），奇素数 $p \neq 5$ 分裂当且仅当 $p \equiv 1, 3, 7, 9 \pmod{20}$。分裂素数 $p = {\mathfrak{p}}\bar{\mathfrak{p}}$ 满足：$p = a^2 + 5b^2$ 可解当且仅当 ${\mathfrak{p}}$ 是主理想（若 ${\mathfrak{p}} = (\alpha)$ 则 $\operatorname{N}(\alpha) = p$；反之由 $p = (a+b\sqrt{-5})(a-b\sqrt{-5})$ 知 $(a+b\sqrt{-5})$ 是范数为 $p$ 的素理想）。第 1.4 节的计算显示 $29, 41$ 属于前一类，$3, 7, 23$ 属于后一类。

设 $m \geq 3$，$\zeta = \zeta_m$ 为本原 $m$ 次单位根，$K = {\mathbb{Q}}(\zeta)$。由卷四第 7.3 节，$\Phi_m$ 在 ${\mathbb{Q}}$ 上不可约，$[K:{\mathbb{Q}}] = \varphi(m)$，且 $a \mapsto \sigma_a$（$\sigma_a(\zeta) = \zeta^a$）给出同构 $({\mathbb{Z}}/m)^\times \cong \operatorname{Gal}(K/{\mathbb{Q}})$。

> [!IMPORTANT] 命题 1.40（分圆域中的分解）
> (1) 若 $p \nmid m$，则 $p$ 在 $K$ 中不分歧，$(p) = {\mathfrak{P}}_1\cdots{\mathfrak{P}}_g$，各 ${\mathfrak{P}}_i$ 的剩余次数都等于 $p$ 在 $({\mathbb{Z}}/m)^\times$ 中的阶 $f$，$g = \varphi(m)/f$；并且对一切 $x \in {\mathcal{O}}_K$ 有 $\sigma_p(x) \equiv x^p \pmod{p{\mathcal{O}}_K}$。(2) 若 $m = p^k$，则 $(p) = (1 - \zeta)^{\varphi(p^k)}$ 完全分歧，$(1 - \zeta)$ 是范数为 $p$ 的素理想。

**证明.** (1) $\Phi_m \mid x^m - 1$，而 $x^m - 1$ 的判别式为 $\pm m^m$（它在根 $\zeta^i$ 处的导数为 $m\zeta^{-i}$），故 $\operatorname{disc}\Phi_m$ 的素因子都整除 $m$，从而指数 $N = [{\mathcal{O}}_K : {\mathbb{Z}}[\zeta]]$ 与 $p$ 互素。$x^m - 1$ 模 $p$ 无重根，$\bar\Phi_m$ 的根是 $\bar{\mathbb{F}}_p$ 中的本原 $m$ 次单位根，它属于 ${\mathbb{F}}_{p^r}$ 当且仅当 $m \mid p^r - 1$，故 $\bar\Phi_m$ 的每个不可约因子的次数都是 $p \bmod m$ 的阶 $f$；由定理 1.35 得到分解。对 $x = \sum_ia_i\zeta^i \in {\mathbb{Z}}[\zeta]$，由 $\binom pj \equiv 0$（$0 < j < p$）与 Fermat 小定理，$x^p \equiv \sum_ia_i\zeta^{ip} = \sigma_p(x) \pmod p$。对一般 $x \in {\mathcal{O}}_K$，$Nx \in {\mathbb{Z}}[\zeta]$，故 $N\sigma_p(x) \equiv N^px^p \equiv Nx^p$，而 $N$ 在 ${\mathcal{O}}_K/p{\mathcal{O}}_K$ 中可逆。(2) 由 $\Phi_{p^k}(x) = \prod_a(x - \zeta^a)$（$a$ 取遍模 $p^k$ 的既约剩余），$\operatorname{N}(1 - \zeta) = \prod_a(1 - \zeta^a) = \Phi_{p^k}(1) = p$，故 $(1 - \zeta)$ 是素理想；对 $p \nmid a$，$(1 - \zeta^a)/(1 - \zeta) = 1 + \zeta + \cdots + \zeta^{a-1}$ 及其倒数（同理）都属于 ${\mathbb{Z}}[\zeta]$，故 $(1 - \zeta^a) = (1 - \zeta)$，$(p) = \prod_a(1 - \zeta^a) = (1-\zeta)^{\varphi(p^k)}$。 $\blacksquare$

进一步有 ${\mathcal{O}}_K = {\mathbb{Z}}[\zeta_m]$（证明从略：关键是由 $\Phi_{p^k}(x+1)$ 为 Eisenstein 多项式得 $p \nmid [{\mathcal{O}}_K : {\mathbb{Z}}[\zeta_{p^k}]]$，再利用 ${\mathbb{Q}}(\zeta_{p^k})$ 与 ${\mathbb{Q}}(\zeta_{m'})$（$p \nmid m'$）的判别式互素把各素数幂的情形拼合）。例如 $K = {\mathbb{Q}}(\zeta_5)$：$11 \equiv 1 \pmod 5$ 完全分裂为 $4$ 个素理想；$19 \equiv 4$ 的阶为 $2$，$f = g = 2$；$2$、$3$ 的阶为 $4$，惯性；$(5) = (1 - \zeta_5)^4$。命题中的 $\sigma_p$ 是下文 Frobenius 元的原型。

## 1.3 局部域与类域论概览

### 1.3.1 绝对值与 Ostrowski 定理

> [!NOTE] 定义 1.41（绝对值）
> 域 $K$ 上的**绝对值**（absolute value）是函数 $|\cdot| : K \to {\mathbb{R}}_{\geq 0}$，满足 $|x| = 0 \Leftrightarrow x = 0$，$|xy| = |x||y|$，$|x + y| \leq |x| + |y|$。若进一步 $|x + y| \leq \max\{|x|, |y|\}$，称为**非阿基米德**（non-archimedean）的。对一切 $x \neq 0$ 有 $|x| = 1$ 的称为平凡绝对值。两个绝对值称为等价，若存在 $t > 0$ 使 $|\cdot|_2 = |\cdot|_1^t$；等价的绝对值诱导相同的拓扑。

例子：通常绝对值 $|\cdot|_\infty$；$p$ 进绝对值 $|x|_p = p^{-v_p(x)}$；数域 $K$ 的非零素理想 ${\mathfrak{p}}$ 给出 $|x|_{\mathfrak{p}} = \operatorname{N}({\mathfrak{p}})^{-v_{\mathfrak{p}}(x)}$，嵌入 $\sigma : K \to {\mathbb{C}}$ 给出 $|\sigma(x)|$。一般地，离散赋值 $v$ 与 $c \in (0, 1)$ 给出非阿基米德绝对值 $c^{v(x)}$，其闭单位球就是 ${\mathcal{O}}_v$。

> [!IMPORTANT] 命题 1.42
> 绝对值 $|\cdot|$ 非阿基米德当且仅当 $|m\cdot 1| \leq 1$ 对一切 $m \in {\mathbb{Z}}$ 成立。特别地，正特征域上的绝对值都是非阿基米德的。

**证明.** 必要性由归纳得到。充分性：对 $N \geq 1$，

$$
|x+y|^N \leq \sum_{k=0}^N\Bigl|\binom Nk\Bigr||x|^k|y|^{N-k} \leq (N+1)\max\{|x|, |y|\}^N,
$$

  开 $N$ 次方并令 $N \to \infty$ 即得。正特征 $p$ 时，$m\cdot 1 \in {\mathbb{F}}_p$，非零者满足 $x^{p-1} = 1$，故 $|m\cdot 1| \leq 1$。 $\blacksquare$

> [!IMPORTANT] 定理 1.43（Ostrowski）
> ${\mathbb{Q}}$ 上的非平凡绝对值或等价于 $|\cdot|_\infty$，或等价于恰好一个 $|\cdot|_p$。

**证明.** 绝对值由其在正整数上的值决定。**情形一：存在 $n \geq 2$ 使 $|n| > 1$。** 先证此时 $|m| > 1$ 对一切 $m \geq 2$ 成立。设某 $n_0 \geq 2$ 满足 $|n_0| \leq 1$。任取 $n \geq 2$，写成 $n_0$ 进制 $n = \sum_{i=0}^da_in_0^i$，$0 \leq a_i < n_0$，$d \leq \log n/\log n_0$。由三角不等式 $|a_i| \leq a_i < n_0$，故 $|n| \leq n_0(d+1)$。以 $n^k$ 代 $n$ 得 $|n|^k \leq n_0(1 + k\log n/\log n_0)$，开 $k$ 次方并令 $k \to \infty$ 得 $|n| \leq 1$，与假设矛盾。现取 $m, n \geq 2$，把 $n$ 写成 $m$ 进制，同理（利用 $|m| > 1$）

$$
|n| \leq \sum_{i=0}^d|a_i||m|^i \leq m(d+1)|m|^d,\qquad d \leq \frac{\log n}{\log m}.
$$

  以 $n^k$ 代 $n$，开 $k$ 次方后令 $k \to \infty$，得 $|n| \leq |m|^{\log n/\log m}$，即 $|n|^{1/\log n} \leq |m|^{1/\log m}$。交换 $m, n$ 得等号，故 $|n|^{1/\log n}$ 是常数 $e^t$（$t > 0$），$|n| = n^t$，即 $|\cdot| = |\cdot|_\infty^t$。

  **情形二：$|n| \leq 1$ 对一切 $n$ 成立。** 由非平凡性，存在最小的正整数 $p$ 使 $|p| < 1$。若 $p = ab$，$1 < a, b < p$，则 $|p| = |a||b| = 1$，矛盾，故 $p$ 为素数。若 $p \nmid m$ 而 $|m| < 1$，取 $k$ 使 $|p|^k, |m|^k < \frac12$，由 $\gcd(p^k, m^k) = 1$ 写 $1 = xp^k + ym^k$（$x, y \in {\mathbb{Z}}$），则 $1 \leq |x||p|^k + |y||m|^k < 1$，矛盾。故 $p \nmid m$ 时 $|m| = 1$。写 $|p| = p^{-t}$，则对 $n = p^em$（$p \nmid m$）有 $|n| = p^{-et} = |n|_p^t$。不同的 $p$ 给出不等价的绝对值，因为 $|p|_q = 1 \neq |p|_p$。 $\blacksquare$

> [!IMPORTANT] 推论 1.44（乘积公式）
> 对 $x \in {\mathbb{Q}}^\times$，$\prod_v|x|_v = 1$，其中 $v$ 取遍 $\infty$ 与全部素数。

**证明.** 两边关于 $x$ 可乘，只需对 $x = -1$ 与素数 $x = q$ 验证：$|q|_\infty|q|_q = q\cdot q^{-1} = 1$，其余因子都为 $1$。 $\blacksquare$

### 1.3.2 $p$ 进数与 Hensel 引理

> [!NOTE] 定义 1.45（$p$ 进数）
> ${\mathbb{Q}}$ 关于 $|\cdot|_p$ 的完备化记为 ${\mathbb{Q}}_p$，称为 **$p$ 进数域**（field of $p$-adic numbers）；$|\cdot|_p$ 连续延拓到 ${\mathbb{Q}}_p$ 且仍非阿基米德。${\mathbb{Z}}_p = \{x \in {\mathbb{Q}}_p : |x|_p \leq 1\}$ 称为 **$p$ 进整数环**（ring of $p$-adic integers）。

> [!IMPORTANT] 命题 1.46（${\mathbb{Z}}_p$ 的结构）
> (1) $|{\mathbb{Q}}_p^\times|_p = p^{\mathbb{Z}}$；${\mathbb{Z}}_p$ 是 DVR，一致化元为 $p$，剩余域为 ${\mathbb{F}}_p$；每个 $x \in {\mathbb{Q}}_p^\times$ 唯一地写成 $p^ku$，$k \in {\mathbb{Z}}$，$u \in {\mathbb{Z}}_p^\times$。(2) ${\mathbb{Z}}/p^k \to {\mathbb{Z}}_p/p^k{\mathbb{Z}}_p$ 是同构，且 ${\mathbb{Z}}_p \cong \varprojlim_k{\mathbb{Z}}/p^k$；${\mathbb{Z}}_p$ 是紧的射有限环（卷四第 8.3 节）。(3) 每个 $x \in {\mathbb{Q}}_p$ 唯一地写成 $\sum_{i\geq -k}a_ip^i$，$a_i \in \{0, 1, \dots, p-1\}$。

**证明.** (1) 若 $x_j \to x \neq 0$，由非阿基米德性质 $|x_j| = |x|$ 对充分大的 $j$ 成立，故值集仍为 $p^{\mathbb{Z}}\cup\{0\}$，$v_p$ 延拓为 ${\mathbb{Q}}_p$ 上的离散赋值，${\mathbb{Z}}_p$ 是其赋值环。(2) ${\mathbb{Z}}$ 在 ${\mathbb{Z}}_p$ 中稠密：${\mathbb{Q}}$ 在 ${\mathbb{Q}}_p$ 中稠密，而 $a/b$（$p \nmid b$）与 $ab'$（$bb' \equiv 1 \bmod p^k$）之差属于 $p^k{\mathbb{Z}}_{(p)}$。$p^k{\mathbb{Z}}_p$ 是开球，故 ${\mathbb{Z}} \to {\mathbb{Z}}_p/p^k{\mathbb{Z}}_p$ 满，核为 ${\mathbb{Z}}\cap p^k{\mathbb{Z}}_p = p^k{\mathbb{Z}}$。映射 ${\mathbb{Z}}_p \to \varprojlim{\mathbb{Z}}/p^k$ 单（因 $\bigcap_kp^k{\mathbb{Z}}_p = 0$）且满（相容序列是 Cauchy 列）；$\varprojlim{\mathbb{Z}}/p^k$ 是紧空间 $\prod_k{\mathbb{Z}}/p^k$ 的闭子集，其拓扑与 $p$ 进拓扑一致。(3) 由 (2) 逐位读出 $x \bmod p^k$ 的 $p$ 进制数字。 $\blacksquare$

例如 $-1 = \sum_{i\geq 0}(p-1)p^i$，$\frac1{1-p} = \sum_{i\geq 0}p^i$；可以证明有理数恰是 $p$ 进展开最终周期的元素，例如在 ${\mathbb{Q}}_3$ 中 $\frac25 = 1 + 1\cdot 3 + 2\cdot 3^2 + 1\cdot 3^3 + 0\cdot 3^4 + \cdots$，此后数字以 $1, 2, 1, 0$ 为周期重复。

> [!IMPORTANT] 定理 1.47（Hensel 引理，Newton 形式）
> 设 $f \in {\mathbb{Z}}_p[x]$，$a \in {\mathbb{Z}}_p$ 满足 $|f(a)|_p < |f'(a)|_p^2$。则 Newton 迭代
>
> $$
> a_1 = a,\qquad a_{k+1} = a_k - \frac{f(a_k)}{f'(a_k)}
> $$
>
>   收敛到 $f$ 在 ${\mathbb{Z}}_p$ 中的根 $\alpha$；$\alpha$ 是满足 $|\alpha - a|_p < |f'(a)|_p$ 的唯一根，且 $|\alpha - a|_p = |f(a)/f'(a)|_p$，$|f'(\alpha)|_p = |f'(a)|_p$。

**证明.** 记 $|\cdot| = |\cdot|_p$，$t = |f(a)|/|f'(a)|^2 < 1$。对 $F \in {\mathbb{Z}}_p[x]$ 与 $x, y \in {\mathbb{Z}}_p$ 有两个基本事实：$F(x + y) = F(x) + F'(x)y + zy^2$（某 $z \in {\mathbb{Z}}_p$，由二项式展开）；$|F(x) - F(y)| \leq |x - y|$（因 $x - y$ 整除 $F(x) - F(y)$）。对 $k$ 归纳证明：(i) $a_k \in {\mathbb{Z}}_p$；(ii) $|f'(a_k)| = |f'(a)|$；(iii) $|f(a_k)| \leq |f'(a)|^2t^{2^{k-1}}$。$k = 1$ 时成立。设对 $k$ 成立，令 $h = -f(a_k)/f'(a_k)$，则 $|h| = |f(a_k)|/|f'(a)| \leq |f'(a)|t^{2^{k-1}} < 1$，故 $a_{k+1} = a_k + h \in {\mathbb{Z}}_p$；又 $|f'(a_{k+1}) - f'(a_k)| \leq |h| < |f'(a)|$，由非阿基米德性质得 (ii)；最后 $f(a_{k+1}) = f(a_k) + f'(a_k)h + zh^2 = zh^2$，故 $|f(a_{k+1})| \leq |h|^2 \leq |f'(a)|^2t^{2^k}$。

  由 $|a_{k+1} - a_k| = |h| \leq |f'(a)|t^{2^{k-1}} \to 0$，$(a_k)$ 是 Cauchy 列，极限 $\alpha \in {\mathbb{Z}}_p$ 满足 $f(\alpha) = 0$ 与 $|f'(\alpha)| = |f'(a)|$。若 $f(a) \neq 0$，对 $k \geq 2$ 有 $|a_{k+1} - a_k| \leq |f'(a)|t^2 < |f'(a)|t = |a_2 - a_1|$，由强三角不等式 $|a_k - a| = |a_2 - a| = |f(a)/f'(a)|$，取极限即得距离公式（$f(a) = 0$ 时 $\alpha = a$）。唯一性：若 $f(\beta) = 0$，$|\beta - a| < |f'(a)|$，则 $h = \beta - \alpha$ 满足 $|h| < |f'(a)|$ 且 $0 = f(\alpha + h) = f'(\alpha)h + zh^2$；若 $h \neq 0$，则 $|f'(\alpha)| = |zh| \leq |h| < |f'(a)|$，矛盾。 $\blacksquare$

> [!IMPORTANT] 推论 1.48（$p$ 进平方）
> (1) 设 $p$ 为奇素数，$u \in {\mathbb{Z}}_p^\times$。$u$ 是 ${\mathbb{Q}}_p$ 中的平方当且仅当 $u \bmod p$ 是 ${\mathbb{F}}_p$ 中的平方；${\mathbb{Q}}_p^\times/{\mathbb{Q}}_p^{\times 2}$ 的代表元为 $\{1, \epsilon, p, \epsilon p\}$，$\epsilon$ 是模 $p$ 非平方的单位。(2) $u \in {\mathbb{Z}}_2^\times$ 是平方当且仅当 $u \equiv 1 \pmod 8$；${\mathbb{Q}}_2^\times/{\mathbb{Q}}_2^{\times 2}$ 的代表元为 $\{\pm 1, \pm 5, \pm 2, \pm 10\}$。

**证明.** 若 $u = v^2$，$v \in {\mathbb{Q}}_p$，则 $|v| = 1$，$v \in {\mathbb{Z}}_p^\times$。(1) 对 $f = x^2 - u$ 取 $a$ 满足 $a^2 \equiv u \pmod p$，则 $|f(a)| < 1 = |2a|^2$。(2) 奇数的平方 $\equiv 1 \pmod 8$；反之取 $a = 1$，$|f(1)|_2 = |1 - u|_2 \leq \frac18 < \frac14 = |f'(1)|_2^2$。代表元由 ${\mathbb{Q}}_p^\times = p^{\mathbb{Z}}\times{\mathbb{Z}}_p^\times$ 与上述判别得到。 $\blacksquare$

#### 例 1.49（Hensel 提升的三个实例）

  (1) $2^2 \equiv -1 \pmod 5$，故 $\sqrt{-1} \in {\mathbb{Z}}_5$，满足 $\alpha \equiv 2$ 的根展开为 $2 + 1\cdot 5 + 2\cdot 5^2 + 1\cdot 5^3 + 3\cdot 5^4 + \cdots$；同理 $\sqrt2 \in {\mathbb{Z}}_7$ 有根 $3 + 1\cdot 7 + 2\cdot 7^2 + 6\cdot 7^3 + \cdots$（数字由第 1.4 节计算）。(2) $f = x^3 - 10$，$p = 3$：取 $a = 1$ 时 $|f(1)|_3 = |{-9}|_3 = \frac19$，而 $|f'(1)|_3^2 = \frac19$，条件不成立；改取 $a = 4$：$|f(4)|_3 = |54|_3 = \frac1{27} < \frac19 = |48|_3^2$，故 $10$ 在 ${\mathbb{Z}}_3$ 中有立方根 $\alpha$，且 $|\alpha - 4|_3 = |54/48|_3 = \frac19$，即 $\alpha \equiv 4 \pmod 9$ 而 $\alpha \not\equiv 4 \pmod{27}$。由于 $-3$ 的 $3$ 进赋值为奇数，$\sqrt{-3} \notin {\mathbb{Q}}_3$，${\mathbb{Q}}_3$ 不含非平凡三次单位根，所以 $\alpha$ 是 $10$ 在 ${\mathbb{Q}}_3$ 中唯一的立方根。(3) $\sqrt{17} \in {\mathbb{Z}}_2$：取 $a = 1$，尽管 $f'(1) = 2$ 不是单位，仍有 $|f(1)|_2 = |{-16}|_2 = \frac1{16} < \frac14$。

> [!WARNING] 模 $p$ 的根未必能提升；局部可解未必整体可解
> $x^3 - 5$ 模 $3$ 有根 $2$，但 $|f(2)|_3 = |3|_3 = \frac13$ 而 $|f'(2)|_3^2 = |12|_3^2 = \frac19$，条件不成立；事实上模 $9$ 的立方只有 $0, \pm 1$，$5$ 不是模 $9$ 的立方，故没有 $3$ 进根。$x^2 - 5$ 模 $4$ 有根 $1$，但 $5 \not\equiv 1 \pmod 8$，故 $5 \notin {\mathbb{Q}}_2^{\times 2}$。障碍由 $|f'(a)|_p$（与 $f$ 的判别式的 $p$ 进赋值相关）度量：模 $p$ 的单根总能提升，重根需要更高精度的近似。另一类误解是把“在 ${\mathbb{R}}$ 与一切 ${\mathbb{Q}}_p$ 中可解”当作整体可解。对整数解这确实不成立：$x^2 + 11y^2 = 3$ 在 ${\mathbb{R}}$ 与一切 ${\mathbb{Z}}_p$ 中可解却没有整数解，表示 $3$ 的是与 $x^2 + 11y^2$ 同一亏格的型 $3x^2 + 2xy + 4y^2$，局部数据无法区分同一亏格中的不同类；但它有有理解 $(\frac12, \frac12)$，与 Hasse–Minkowski 定理相符。对有理解，三次方程 $3x^3 + 4y^3 + 5z^3 = 0$ 在 ${\mathbb{R}}$ 与一切 ${\mathbb{Q}}_p$ 中有非零解而在 ${\mathbb{Q}}$ 中没有（第 1.3.5 小节），其障碍由相应椭圆曲线的 Tate–Shafarevich 群度量（第 3 章）。

### 1.3.3 局部域与绝对值的延拓

> [!NOTE] 定义 1.50（局部域）
> 配有非平凡绝对值、且关于其拓扑局部紧的域称为**局部域**（local field）。

局部域自动完备。对关于离散绝对值完备的域，赋值环紧当且仅当剩余域有限（由 $p$ 进展开，赋值环完全有界）。由此 ${\mathbb{Q}}_p$、${\mathbb{F}}_q((t))$ 及其有限扩张都是局部域；反之有分类定理（证明从略）：阿基米德局部域只有 ${\mathbb{R}}$ 与 ${\mathbb{C}}$；特征 $0$ 的非阿基米德局部域是 ${\mathbb{Q}}_p$ 的有限扩张；特征 $p$ 的是 ${\mathbb{F}}_q((t))$。${\mathbb{F}}_q[[t]] = \varprojlim{\mathbb{F}}_q[t]/(t^k)$ 与 ${\mathbb{Z}}_p = \varprojlim{\mathbb{Z}}/p^k$ 平行，体现了数域与有限域上曲线的函数域之间的类比。

> [!IMPORTANT] 定理 1.51（绝对值的唯一延拓）
> 设 $K$ 关于离散绝对值 $|\cdot|$ 完备，赋值环为 ${\mathcal{O}}$，剩余域为 $\kappa$，$L/K$ 为 $n$ 次可分扩张。则 $|\cdot|$ 唯一地延拓为 $L$ 上的绝对值，且 $|\beta|_L = |\operatorname{N}_{L/K}(\beta)|^{1/n}$；$L$ 完备，其赋值环是 ${\mathcal{O}}$ 在 $L$ 中的整闭包 ${\mathcal{O}}_L$，它是 DVR，并且 $n = ef$。

**证明要点.** ${\mathcal{O}}_L$ 是 Dedekind 整环（与定理 1.11 同理）。关键在于极大理想 ${\mathfrak{p}} \subset {\mathcal{O}}$ 在 ${\mathcal{O}}_L$ 中只有一个素因子：若 ${\mathfrak{P}}_1 \neq {\mathfrak{P}}_2$ 都在 ${\mathfrak{p}}$ 上方，取 $\beta \in {\mathfrak{P}}_1\setminus{\mathfrak{P}}_2$，其极小多项式 $g \in {\mathcal{O}}[x]$ 不可约；Hensel 引理的因式分解形式（模 ${\mathfrak{p}}$ 互素的分解可以提升）表明 $\bar g$ 是 $\kappa[x]$ 中某个不可约多项式的幂，于是 ${\mathcal{O}}[\beta]/{\mathfrak{p}}{\mathcal{O}}[\beta] \cong \kappa[x]/(\bar g)$ 是局部环，这与它有两个不同的极大理想 ${\mathfrak{P}}_i\cap{\mathcal{O}}[\beta]$ 矛盾。于是 ${\mathcal{O}}_L$ 是 DVR。若 $\varpi$ 是 ${\mathcal{O}}$ 的一致化元、$\pi$ 是 ${\mathcal{O}}_L$ 的一致化元，则 $\varpi=u\pi^e$，$u\in{\mathcal{O}}_L^\times$。任一延拓均为非阿基米德绝对值，故整元的绝对值不超过 $1$，单位的绝对值等于 $1$。因此 $|\pi|_L=|\varpi|^{1/e}$，这唯一确定了延拓，且按此给赋值定标即得其存在性。${\mathcal{O}}_L$ 是完备环 ${\mathcal{O}}$ 上的有限自由模，$\varpi$ 进拓扑与 $\pi$ 进拓扑一致，故 ${\mathcal{O}}_L$ 及 $L$ 完备。在 $L$ 的 Galois 闭包上，每个 $|\sigma(\cdot)|$ 也是延拓，由唯一性彼此相同，故 $|\operatorname{N}\beta| = \prod_\sigma|\sigma\beta| = |\beta|^n$。$n = ef$ 是定理 1.34 在 $g = 1$ 时的情形。 $\blacksquare$

对数域 $K$，非平凡绝对值的等价类称为**位**（place）。Ostrowski 定理推广为：$K$ 的位恰为每个非零素理想 ${\mathfrak{p}}$ 给出的有限位，以及 $r$ 个实位与 $s$ 个复位。完备化 $K_{\mathfrak{p}}$ 是 ${\mathbb{Q}}_p$ 的 $e({\mathfrak{p}}/p)f({\mathfrak{p}}/p)$ 次扩张，且 $K\otimes_{\mathbb{Q}}{\mathbb{Q}}_p \cong \prod_{{\mathfrak{p}}\mid p}K_{\mathfrak{p}}$，与 $K\otimes_{\mathbb{Q}}{\mathbb{R}} \cong {\mathbb{R}}^r\times{\mathbb{C}}^s$ 平行，这是 $\sum e_if_i = n$ 的局部解释。取规范化 $|x|_{\mathfrak{p}} = \operatorname{N}({\mathfrak{p}})^{-v_{\mathfrak{p}}(x)}$、实位 $|\sigma x|$、复位 $|\sigma x|^2$，乘积公式 $\prod_v|x|_v = 1$ 成立：有限位之积是 $\operatorname{N}(x{\mathcal{O}}_K)^{-1} = |\operatorname{N}_{K/{\mathbb{Q}}}(x)|^{-1}$（命题 1.21），无限位之积是 $|\operatorname{N}_{K/{\mathbb{Q}}}(x)|$。

为了将所有局部完备化 $K_v$ 同时装入一个局部紧拓扑对象，需采用限制直积构造 Adèle 环与 Idèle 群。记 $M_K = M_K^\infty \sqcup M_K^0$ 为数域 $K$ 的全体位之集，其中 $M_K^\infty$ 为阿基米德位，$M_K^0$ 为有限位；对 $v \in M_K^0$ 记 ${\mathcal{O}}_v$ 为 $K_v$ 的赋值环。

> [!NOTE] 定义 1.52（Adèle 环与 Idèle 群）
> 数域 $K$ 的 **Adèle 环**（ring of adeles）定义为限制直积
>
> $$
> \begin{aligned}
>       {\mathbb{A}}_K &\coloneqq \prod\nolimits'_{v \in M_K} (K_v, {\mathcal{O}}_v) \\
>       &= \Bigl\{(x_v)_v \in \prod_{v \in M_K} K_v : x_v \in {\mathcal{O}}_v \text{ 对几乎一切 } v \in M_K^0\Bigr\},
>     \end{aligned}
> $$
>
>   赋予限制直积拓扑：以形如 $\prod_{v \in S} U_v \times \prod_{v \notin S} {\mathcal{O}}_v$（$S \supseteq M_K^\infty$ 有限，$U_v \subseteq K_v$ 开）的集合构成开集基。$K$ 的 **Idèle 群**（idele group）是乘法群
>
> $$
> \begin{aligned}
>       {\mathbb{A}}_K^\times &\coloneqq \prod\nolimits'_{v \in M_K} (K_v^\times, {\mathcal{O}}_v^\times) \\
>       &= \Bigl\{(x_v)_v \in \prod_{v \in M_K} K_v^\times : x_v \in {\mathcal{O}}_v^\times \text{ 对几乎一切 } v \in M_K^0\Bigr\},
>     \end{aligned}
> $$
>
>   赋予使 $x \mapsto (x, x^{-1}) \in {\mathbb{A}}_K \times {\mathbb{A}}_K$ 为同胚到像上的拓扑（即以 $\prod_{v \in S} U_v \times \prod_{v \notin S} {\mathcal{O}}_v^\times$ 为基的限制直积拓扑；注意它严格细于作为 ${\mathbb{A}}_K$ 子空间的拓扑）。对 $x = (x_v)_v \in {\mathbb{A}}_K^\times$，其**Idèle 范数**定义为有限积 $|x|_{{\mathbb{A}}_K} \coloneqq \prod_v |x_v|_v$，核记作 ${\mathbb{A}}_K^1 \coloneqq \{x \in {\mathbb{A}}_K^\times : |x|_{{\mathbb{A}}_K} = 1\}$。

由于每个 ${\mathcal{O}}_v$（及 ${\mathcal{O}}_v^\times$）紧且开，${\mathbb{A}}_K$ 是局部紧拓扑环，${\mathbb{A}}_K^\times$ 是局部紧拓扑群。对角嵌入 $K \hookrightarrow {\mathbb{A}}_K$ 与 $K^\times \hookrightarrow {\mathbb{A}}_K^1$（由乘积公式）给出以下基本结构：

> [!IMPORTANT] 命题 1.53（Adèle 与 Idèle 的离散–紧性及与类群的关系）
> 1. $K$ 是 ${\mathbb{A}}_K$ 中的离散子群，且商群 ${\mathbb{A}}_K/K$ 紧。
> 2. $K^\times$ 是 ${\mathbb{A}}_K^\times$ 中的离散子群；称 $C_K \coloneqq {\mathbb{A}}_K^\times/K^\times$ 为 **Idèle 类群**（idele class group），则子群 $C_K^1 \coloneqq {\mathbb{A}}_K^1/K^\times$ 紧。
> 3. 令 $U_K \coloneqq \prod_{v \in M_K^\infty} K_v^\times \times \prod_{v \in M_K^0} {\mathcal{O}}_v^\times$，则映射 $(x_v)_v \mapsto \prod_{{\mathfrak{p}} \in M_K^0} {\mathfrak{p}}^{v_{\mathfrak{p}}(x_{\mathfrak{p}})}$ 诱导群同构 ${\mathbb{A}}_K^\times/(K^\times U_K) \cong \operatorname{Cl}(K)$。

**证明要点.** (1) 对 $K = {\mathbb{Q}}$，开邻域 $(-1, 1) \times \widehat{{\mathbb{Z}}}$ 与 ${\mathbb{Q}}$ 仅交于 $\{0\}$，故 ${\mathbb{Q}}$ 离散；利用部分分式分解（中国剩余定理）有 ${\mathbb{A}}_{\mathbb{Q}} = {\mathbb{Q}} + ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})$，且 ${\mathbb{Q}} \cap ({\mathbb{R}} \times \widehat{{\mathbb{Z}}}) = {\mathbb{Z}}$，于是 ${\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}} \cong ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})/{\mathbb{Z}}$ 是紧空间 $[0, 1] \times \widehat{{\mathbb{Z}}}$ 的连续满像，因而紧。一般数域由 ${\mathbb{A}}_K \cong {\mathbb{A}}_{\mathbb{Q}} \otimes_{\mathbb{Q}} K \cong {\mathbb{A}}_{\mathbb{Q}}^n$ 归结为 ${\mathbb{Q}}$。(3) 上述赋值映射给出满同态 ${\mathbb{A}}_K^\times \twoheadrightarrow \mathcal{I}_{{\mathcal{O}}_K}$，核恰为 $U_K$，且将 $K^\times$ 映为主分式理想群 $\mathcal{P}_{{\mathcal{O}}_K}$，故商群同构于 $\operatorname{Cl}(K)$。(2) 若 $x \in K^\times$ 落入 $\prod_{v \in M_K^\infty} \{|t - 1|_v < 1\} \times \prod_{v \in M_K^0} {\mathcal{O}}_v^\times$，则 $x \in {\mathcal{O}}_K^\times$ 且所有共轭接近 $1$，由乘积公式知 $K^\times$ 离散；$C_K^1$ 的紧性将类数有限性（${\mathbb{A}}_K^1/(K^\times (U_K \cap {\mathbb{A}}_K^1))$ 有限）与 Dirichlet 单位定理（$(U_K \cap {\mathbb{A}}_K^1)/{\mathcal{O}}_K^\times$ 紧）合为一体。 $\blacksquare$

### 1.3.4 Hilbert 分歧理论与 Frobenius 元

在 Galois 扩张中，素理想的分裂、惯性与分歧行为完全由 Galois 群中的一串子群链控制。

> [!NOTE] 定义 1.54（分解群、惯性群与高阶分歧群）
> 设 $L/K$ 为数域（或非阿基米德局部域）的有限 Galois 扩张，$G = \operatorname{Gal}(L/K)$，${\mathfrak{P}}$ 为 ${\mathcal{O}}_L$ 中位于 ${\mathfrak{p}} \subset {\mathcal{O}}_K$ 上方的非零素理想，记剩余域 $\kappa_{\mathfrak{P}} = {\mathcal{O}}_L/{\mathfrak{P}}$、$\kappa_{\mathfrak{p}} = {\mathcal{O}}_K/{\mathfrak{p}}$。定义：
>
> 1. **分解群**（decomposition group）$D_{\mathfrak{P}} \coloneqq \{\sigma \in G : \sigma({\mathfrak{P}}) = {\mathfrak{P}}\}$；
> 2. **惯性群**（inertia group）$I_{\mathfrak{P}} \coloneqq \{\sigma \in D_{\mathfrak{P}} : \sigma(x) \equiv x \pmod{\mathfrak{P}},\ \forall x \in {\mathcal{O}}_L\}$；
> 3. 对整数 $i \ge 0$，第 $i$ 阶**高阶分歧群**（higher ramification group）
>
> $$
> G_i({\mathfrak{P}}/{\mathfrak{p}}) \coloneqq \{\sigma \in D_{\mathfrak{P}} : \sigma(x) \equiv x \pmod{{\mathfrak{P}}^{i+1}}\}
> $$
>
>     （对一切 $x \in {\mathcal{O}}_L$ 成立）。
>
>   按约定 $G_{-1} = D_{\mathfrak{P}}$，$G_0 = I_{\mathfrak{P}}$；$G_1$ 称为**野分歧群**（wild inertia group）。

> [!IMPORTANT] 定理 1.55（Hilbert 分歧理论）
> 沿用定义 1.54 的记号，设 $p = \operatorname{char} \kappa_{\mathfrak{p}}$，$(e, f, g)$ 为 ${\mathfrak{p}}$ 在 $L/K$ 中的分歧指数、剩余次数与素因子个数。
>
> 1. $[G : D_{\mathfrak{P}}] = g$，$|D_{\mathfrak{P}}| = ef$；对任意 $\sigma \in G$ 有 $D_{\sigma{\mathfrak{P}}} = \sigma D_{\mathfrak{P}} \sigma^{-1}$ 与 $G_i(\sigma{\mathfrak{P}}/{\mathfrak{p}}) = \sigma G_i({\mathfrak{P}}/{\mathfrak{p}})\sigma^{-1}$。
> 2. 自然约化同态 $D_{\mathfrak{P}} \to \operatorname{Gal}(\kappa_{\mathfrak{P}}/\kappa_{\mathfrak{p}})$ 是满射，核为 $I_{\mathfrak{P}}$，故有短正合列
>
> $$
> 1 \to I_{\mathfrak{P}} \to D_{\mathfrak{P}} \to \operatorname{Gal}(\kappa_{\mathfrak{P}}/\kappa_{\mathfrak{p}}) \to 1,
> $$
>
>     且 $|I_{\mathfrak{P}}| = e$。特别地，${\mathfrak{p}}$ 在 $L$ 中不分歧当且仅当 $I_{\mathfrak{P}} = 1$；完备化给出同构 $D_{\mathfrak{P}} \cong \operatorname{Gal}(L_{\mathfrak{P}}/K_{\mathfrak{p}})$。
> 3. 设 $L^D$（**分解域**）与 $L^I$（**惯性域**）分别为 $D_{\mathfrak{P}}$ 与 $I_{\mathfrak{P}}$ 的固定域，${\mathfrak{P}}_D = {\mathfrak{P}} \cap L^D$，${\mathfrak{P}}_I = {\mathfrak{P}} \cap L^I$。则 ${\mathfrak{P}}_D/{\mathfrak{p}}$ 满足 $e = f = 1$（纯分裂阶段）；${\mathfrak{P}}_I/{\mathfrak{P}}_D$ 不分歧且剩余次数为 $f$（纯惯性阶段）；${\mathfrak{P}}/{\mathfrak{P}}_I$ 完全分歧，分歧指数为 $e$（纯分歧阶段）。
> 4. 诸 $G_i$ 构成 $D_{\mathfrak{P}}$ 的正规子群降链 $I_{\mathfrak{P}} = G_0 \trianglerighteq G_1 \trianglerighteq G_2 \trianglerighteq \cdots$，对充分大的 $i$ 有 $G_i = 1$。设 $\pi$ 为离散赋值环 $({\mathcal{O}}_L)_{\mathfrak{P}}$ 的一致化元，则 $\sigma \mapsto \sigma(\pi)/\pi \bmod {\mathfrak{P}}$ 诱导单同态 $G_0/G_1 \hookrightarrow \kappa_{\mathfrak{P}}^\times$，而对 $i \ge 1$，$\sigma \mapsto (\sigma(\pi)/\pi - 1)/\pi^i \bmod {\mathfrak{P}}$ 诱导单同态 $G_i/G_{i+1} \hookrightarrow \kappa_{\mathfrak{P}}^+$。因此 $G_0/G_1$ 为阶与 $p$ 互素的循环群，$G_1$ 为 $p$-群，且 $D_{\mathfrak{P}}$ 恒为可解群。

**证明.** (1) 由定理 1.34，$G$ 在 ${\mathfrak{p}}$ 上方的 $g$ 个素理想上传递作用，稳定子恰为 $D_{\mathfrak{P}}$，故 $[G : D_{\mathfrak{P}}] = g$，$|D_{\mathfrak{P}}| = n/g = ef$；共轭公式直接验证。

  (2) 约化同态的核按定义即 $I_{\mathfrak{P}}$。下证满射性：$\kappa_{\mathfrak{P}}/\kappa_{\mathfrak{p}}$ 是有限域的有限扩张，存在非零本原元 $\bar\alpha \in \kappa_{\mathfrak{P}}^\times$ 使 $\kappa_{\mathfrak{P}} = \kappa_{\mathfrak{p}}(\bar\alpha)$。由中国剩余定理，取 $\alpha \in {\mathcal{O}}_L$ 满足 $\alpha \bmod {\mathfrak{P}} = \bar\alpha$ 且对 ${\mathfrak{p}}$ 上方一切 ${\mathfrak{P}}' \neq {\mathfrak{P}}$ 有 $\alpha \in {\mathfrak{P}}'$。令 $P(x) = \prod_{\tau \in G}(x - \tau(\alpha)) \in {\mathcal{O}}_K[x]$。若 $\tau \notin D_{\mathfrak{P}}$，则 $\tau^{-1}({\mathfrak{P}}) \neq {\mathfrak{P}}$，故 $\alpha \in \tau^{-1}({\mathfrak{P}})$，即 $\tau(\alpha) \in {\mathfrak{P}}$。于是模 ${\mathfrak{P}}$ 后 $\bar P(x) = x^{n - |D_{\mathfrak{P}}|} \prod_{\tau \in D_{\mathfrak{P}}}(x - \overline{\tau(\alpha)})$。$\bar\alpha$ 在 $\kappa_{\mathfrak{p}}$ 上的极小多项式 $\bar m$ 整除 $\bar P$；因 $\bar\alpha \neq 0$，$\bar m$ 的每个根都是某个 $\overline{\tau(\alpha)}$（$\tau \in D_{\mathfrak{P}}$）。因此 $\operatorname{Gal}(\kappa_{\mathfrak{P}}/\kappa_{\mathfrak{p}})$ 的每个元都将 $\bar\alpha$ 映至某个 $\overline{\tau(\alpha)}$，即由 $\tau \in D_{\mathfrak{P}}$ 的约化诱导。由此 $|I_{\mathfrak{P}}| = |D_{\mathfrak{P}}|/[\kappa_{\mathfrak{P}} : \kappa_{\mathfrak{p}}] = ef/f = e$。完备化同构由定理 1.51 中 $[L_{\mathfrak{P}} : K_{\mathfrak{p}}] = ef = |D_{\mathfrak{P}}|$ 及 $D_{\mathfrak{P}}$ 连续作用于 $L_{\mathfrak{P}}$ 得出。

  (3) 在 $L/L^D$ 中，Galois 群为 $D_{\mathfrak{P}}$，${\mathfrak{P}}$ 在 ${\mathfrak{P}}_D$ 上方唯一，故 $[L : L^D] = ef = e({\mathfrak{P}}/{\mathfrak{P}}_D)f({\mathfrak{P}}/{\mathfrak{P}}_D)$，结合乘性得 $e({\mathfrak{P}}_D/{\mathfrak{p}}) = f({\mathfrak{P}}_D/{\mathfrak{p}}) = 1$。在 $L/L^I$ 中，Galois 群 $I_{\mathfrak{P}}$ 在 $\kappa_{\mathfrak{P}}$ 上平凡作用，由 (2) 应用于 $L/L^I$ 得 $\kappa_{\mathfrak{P}} = \kappa_{{\mathfrak{P}}_I}$，即 $f({\mathfrak{P}}/{\mathfrak{P}}_I) = 1$ 且 $e({\mathfrak{P}}/{\mathfrak{P}}_I) = |I_{\mathfrak{P}}| = e$，从而 $e({\mathfrak{P}}_I/{\mathfrak{P}}_D) = 1$、$f({\mathfrak{P}}_I/{\mathfrak{P}}_D) = f$。

  (4) 局部化到 $R = ({\mathcal{O}}_L)_{\mathfrak{P}}$ 后，$G_i = \{\sigma \in D_{\mathfrak{P}} : \sigma(x) - x \in {\mathfrak{P}}^{i+1}R,\ \forall x \in R\}$。因 $I_{\mathfrak{P}} = \operatorname{Gal}(L/L^I)$ 且 $\kappa_{\mathfrak{P}} = \kappa_{{\mathfrak{P}}_I}$，对每个 $x \in R$ 可在 $R_I = ({\mathcal{O}}_{L^I})_{{\mathfrak{P}}_I}$ 中选取 $a_0, \dots, a_i$ 使 $x \equiv \sum_{k=0}^i a_k \pi^k \pmod{{\mathfrak{P}}^{i+1}R}$；因 $\sigma \in I_{\mathfrak{P}}$ 固定每个 $a_k$，故 $\sigma \in G_i$ 当且仅当 $\sigma(\pi) \equiv \pi \pmod{{\mathfrak{P}}^{i+1}R}$。对 $\sigma \in I_{\mathfrak{P}}$ 写 $\sigma(\pi)/\pi = u_\sigma \in R^\times$，则 $(\sigma\tau)(\pi)/\pi = \sigma(u_\tau)u_\sigma \equiv u_\tau u_\sigma \pmod{{\mathfrak{P}} R}$（因 $\sigma$ 在 $\kappa_{\mathfrak{P}}$ 上平凡），故 $\sigma \mapsto \bar u_\sigma \in \kappa_{\mathfrak{P}}^\times$ 是群同态，核恰为 $\{\sigma : u_\sigma \equiv 1 \bmod {\mathfrak{P}} R\} = G_1$。对 $i \ge 1$ 及 $\sigma, \tau \in G_i$，写 $\sigma(\pi) = \pi(1 + c_\sigma \pi^i)$、$\tau(\pi) = \pi(1 + c_\tau \pi^i)$（$c_\sigma, c_\tau \in R$），则

$$
\begin{aligned}
      \sigma(\tau(\pi)) &= \pi(1 + c_\sigma \pi^i)\bigl(1 + \sigma(c_\tau)\pi^i(1 + c_\sigma\pi^i)^i\bigr) \\
      &\equiv \pi\bigl(1 + (c_\sigma + c_\tau)\pi^i\bigr) \pmod{{\mathfrak{P}}^{i+2}R},
    \end{aligned}
$$

  故 $\sigma \mapsto \bar c_\sigma \in \kappa_{\mathfrak{P}}^+$ 为群同态，核恰为 $G_{i+1}$。由 $\bigcap_i {\mathfrak{P}}^i R = 0$（Krull 交定理）及 $G$ 有限，充分大的 $i$ 有 $G_i = 1$。因有限域的乘法群是阶与 $p$ 互素的循环群，加法群是初等阿贝尔 $p$-群，$D_{\mathfrak{P}}$ 有一列逐次商均为阿贝尔群的正规子群链，故 $D_{\mathfrak{P}}$ 可解。 $\blacksquare$

当 $p \nmid e$ 时 $G_1 = 1$，称分歧为**驯分歧**（tame ramification）；当 $p \mid e$ 时 $G_1 \neq 1$，称为**野分歧**（wild ramification）。当 ${\mathfrak{p}}$ 不分歧时，$I_{\mathfrak{P}} = 1$，定理 1.55(2) 给出典范同构 $D_{\mathfrak{P}} \xrightarrow{\sim} \operatorname{Gal}(\kappa_{\mathfrak{P}}/\kappa_{\mathfrak{p}})$。有限域扩张的 Galois 群由 Frobenius 自同构 $x \mapsto x^{\operatorname{N}({\mathfrak{p}})}$ 生成，其唯一原像记作 $\operatorname{Frob}_{\mathfrak{P}} \in D_{\mathfrak{P}}$，称为 ${\mathfrak{P}}$ 处的 **Frobenius 元**（Frobenius element），它由条件 $\operatorname{Frob}_{\mathfrak{P}}({\mathfrak{P}}) = {\mathfrak{P}}$ 及 $\operatorname{Frob}_{\mathfrak{P}}(x) \equiv x^{\operatorname{N}({\mathfrak{p}})} \pmod{\mathfrak{P}}$（$\forall x \in {\mathcal{O}}_L$）唯一刻画，阶为 $f({\mathfrak{P}}/{\mathfrak{p}})$，且满足 $\operatorname{Frob}_{\sigma{\mathfrak{P}}} = \sigma \operatorname{Frob}_{\mathfrak{P}} \sigma^{-1}$。由此立即补全卷四第 8.1 节卷四第 8.1 节注记 中由模 $p$ 分解确定 Galois 群置换循环型的定理。

> [!IMPORTANT] 定理 1.56（Dedekind 的 Frobenius 循环型定理）
> 设 $f \in {\mathbb{Z}}[x]$ 为无重根的首一多项式，$L$ 为 $f$ 在 ${\mathbb{Q}}$ 上的分裂域，$G = \operatorname{Gal}(L/{\mathbb{Q}})$ 视为 $f$ 的根集 $R \subset {\mathcal{O}}_L$ 上的置换群。若素数 $p \nmid \operatorname{disc}(f)$，且 $f \bmod p = \bar g_1 \cdots \bar g_r$ 为 ${\mathbb{F}}_p[x]$ 中首一不可约因子之积（$\deg \bar g_j = m_j$），则对 $L$ 中任意位于 $p$ 上方的素理想 ${\mathfrak{P}}$，$p$ 在 $L$ 中不分歧，且 $\operatorname{Frob}_{\mathfrak{P}} \in G$ 在 $R$ 上的置换分解为长度分别为 $m_1, \dots, m_r$ 的不相交轮换。

**证明.** 因 $p \nmid \operatorname{disc}(f)$，$\bar f = f \bmod p \in {\mathbb{F}}_p[x]$ 无重根，故约化映射 $R \to \bar R \subset \kappa_{\mathfrak{P}} = {\mathcal{O}}_L/{\mathfrak{P}}$ 为双射。若 $\sigma \in I_{\mathfrak{P}}$，则对每个 $\alpha \in R$ 有 $\overline{\sigma(\alpha)} = \bar\alpha$；因约化在 $R$ 上单射，必有 $\sigma(\alpha) = \alpha$ 对一切 $\alpha \in R$ 成立，从而 $\sigma = \mathrm{id}$。故 $I_{\mathfrak{P}} = 1$，$p$ 在 $L$ 中不分歧，$\operatorname{Frob}_{\mathfrak{P}} \in D_{\mathfrak{P}}$ 有定义。在双射 $R \xrightarrow{\sim} \bar R$ 下，$\operatorname{Frob}_{\mathfrak{P}}$ 在 $R$ 上的作用对应于有限域 Frobenius 映射 $\bar\alpha \mapsto \bar\alpha^p$ 在 $\bar R$ 上的作用。而在 ${\mathbb{F}}_p$ 上，$x \mapsto x^p$ 在 $\bar f$ 的根集 $\bar R$ 上的轨道恰为各不可约因子 $\bar g_j$ 的根集，其基数为 $\deg \bar g_j = m_j$。因此 $\operatorname{Frob}_{\mathfrak{P}}$ 在 $R$ 上的轮换分解长度恰为 $m_1, \dots, m_r$。 $\blacksquare$

### 1.3.5 局部–整体原理、Dedekind $\zeta$ 函数与类域论

> [!IMPORTANT] 定理 1.57（Hasse–Minkowski）
> 设 $q$ 是 ${\mathbb{Q}}$ 上的非退化二次型。$q$ 有非零有理零点当且仅当它在 ${\mathbb{R}}$ 与每个 ${\mathbb{Q}}_p$ 上有非零零点。由此，两个非退化有理二次型在 ${\mathbb{Q}}$ 上等价当且仅当它们在 ${\mathbb{R}}$ 与每个 ${\mathbb{Q}}_p$ 上等价。

证明从略。它对变量个数分情形进行：三元情形化为 Legendre 定理（可用几何数论证明），四元情形需要 Dirichlet 等差数列素数定理，五元及以上由四元情形与局部论证归纳得到。对对角型 $\langle a_1, \dots, a_n\rangle$（$n \geq 3$），只需检查 ${\mathbb{R}}$、${\mathbb{Q}}_2$ 以及整除某个 $a_i$ 的分子或分母的奇素数，因为在其余 $p$ 处所有 $a_i$ 都是 $p$ 进单位，由 Chevalley–Warning 定理与 Hensel 引理自动有非零零点。局部条件可以用 **Hilbert 符号**（Hilbert symbol）表述：$(a, b)_v = 1$ 当且仅当 $ax^2 + by^2 = z^2$ 在 ${\mathbb{Q}}_v$ 中有非零解，等价地四元数代数 $(a, b)_{{\mathbb{Q}}_v}$ 分裂（卷四第 4.2 节）。${\mathbb{Q}}_p$ 上的非退化二次型由维数、判别式与 Hasse 不变量完全分类；Hilbert 互反律 $\prod_v(a, b)_v = 1$ 等价于二次互反律及其两个补充律。

#### 例 1.58（失效位置成对出现）

  $x^2 + y^2 - 3z^2$ 在 ${\mathbb{Q}}_3$ 中没有非零零点：可设 $x, y, z \in {\mathbb{Z}}_3$ 不全被 $3$ 整除；$-1$ 不是模 $3$ 的平方，故 $3 \mid x^2 + y^2$ 迫使 $3 \mid x, y$，于是 $9 \mid 3z^2$，$3 \mid z$，矛盾。在 ${\mathbb{Q}}_2$ 中同样没有：若 $z$ 为单位，则 $3z^2 \equiv 3 \pmod 8$，而 $x^2 + y^2 \bmod 8 \in \{0, 1, 2, 4, 5\}$；若 $2 \mid z$，则 $4 \mid x^2 + y^2$ 迫使 $x, y$ 皆偶。故该型在 ${\mathbb{Q}}$ 上没有非零零点。它在 ${\mathbb{R}}$ 与其余 ${\mathbb{Q}}_p$ 上都有零点，于是 $(-1, 3)_v = -1$ 恰在 $v = 2, 3$ 两处成立，与 Hilbert 互反律要求的偶数个位相符。

Hasse–Minkowski 定理对更高次的型不成立。Selmer 的例子 $3x^3 + 4y^3 + 5z^3 = 0$ 在 ${\mathbb{R}}$ 与每个 ${\mathbb{Q}}_p$ 中有非零解：在 ${\mathbb{Q}}_3$ 中取 $(0, y, -1)$，$y^3 = \frac54$，因为对 $f = y^3 - \frac54$ 有 $|f(2)|_3 = |\frac{27}4|_3 = \frac1{27} < \frac19 = |f'(2)|_3^2$；在 ${\mathbb{Q}}_5$ 中取 $(x, -1, -1)$，$x^3 = 3$，$2$ 是模 $5$ 的单根。对 $p \neq 3, 5$（含 $p = 2$），$3, 5$ 都是 $p$ 进单位，且模 $p$ 的非零立方由 Hensel 引理提升为 ${\mathbb{Z}}_p$ 中的立方（$f = x^3 - c$ 在 $p$ 进单位处的导数 $3x^2$ 是单位）。若 $3$ 是模 $p$ 的立方，取 $(x, -1, -1)$，$x^3 = 3$。否则 $p \equiv 1 \pmod 3$，非零立方是 ${\mathbb{F}}_p^\times$ 中指数为 $3$ 的子群，陪集代表可取 $1, 3, 9$；按 $5$ 模 $p$ 同余于 $b^3$、$3b^3$ 或 $9b^3$，分别取 $(-y, y, -1)$（$y^3 = 5$）、$(x, 0, -1)$（$x^3 = \frac53$）或 $(3t, 5, -7)$（$t^3 = 15$，此时 $3\cdot 27\cdot 15 + 4\cdot 125 - 5\cdot 343 = 0$）。但它在 ${\mathbb{Q}}$ 中只有零解（证明从略，需要对相应椭圆曲线作下降，第 3.1 节）。

> **注 1.59（Brauer–Manin 障碍）**：
  局部–整体原理对高次簇失效的系统解释由 **Brauer–Manin 障碍**（Brauer–Manin obstruction）给出。设 $X$ 为数域 $K$ 上的光滑射影簇，$X({\mathbb{A}}_K) = \prod_v X(K_v)$ 为其 Adèle 点集（利用射影簇的真性，见卷四第 11.3 节）。回忆卷四第 4.2 节的 Brauer 群及卷四第 12.3 节的平展上同调刻画 $\operatorname{Br}(X) \coloneqq H^2_{\text{ét}}(X, {\mathbb{G}_m})$（推广中心单代数的 Azumaya 代数类）。整体类域论给出 Albert–Brauer–Hasse–Noether 正合列

$$
0 \to \operatorname{Br}(K) \to \bigoplus_{v \in M_K} \operatorname{Br}(K_v) \xrightarrow{\ \sum \operatorname{inv}_v\ } {\mathbb{Q}}/{\mathbb{Z}} \to 0,
$$

  其中 $\operatorname{inv}_v \colon \operatorname{Br}(K_v) \hookrightarrow {\mathbb{Q}}/{\mathbb{Z}}$ 为局部 Hasse 不变量（非阿基米德位为同构，$\operatorname{Br}({\mathbb{R}}) \cong \frac12{\mathbb{Z}}/{\mathbb{Z}}$，$\operatorname{Br}({\mathbb{C}}) = 0$）。对每个 $\mathcal{A} \in \operatorname{Br}(X)$ 与 $(P_v)_v \in X({\mathbb{A}}_K)$，拉回求值得 $\mathcal{A}(P_v) \in \operatorname{Br}(K_v)$，且对几乎一切 $v$ 有 $\operatorname{inv}_v(\mathcal{A}(P_v)) = 0$。定义 **Brauer–Manin 集**

$$
\begin{aligned}
      X({\mathbb{A}}_K)^{\operatorname{Br}} \coloneqq \Bigl\{(P_v)_v &\in X({\mathbb{A}}_K) : \forall\,\mathcal{A} \in \operatorname{Br}(X), \\
      &\sum_{v \in M_K} \operatorname{inv}_v\bigl(\mathcal{A}(P_v)\bigr) = 0\Bigr\}.
    \end{aligned}
$$

  若 $P \in X(K)$ 是整体有理点，则 $\mathcal{A}(P) \in \operatorname{Br}(K)$，由上述正合列互反律得 $X(K) \subseteq X({\mathbb{A}}_K)^{\operatorname{Br}} \subseteq X({\mathbb{A}}_K)$。于是若 $X({\mathbb{A}}_K) \neq \emptyset$ 而 $X({\mathbb{A}}_K)^{\operatorname{Br}} = \emptyset$，则局部解无法拼合成整体有理点。对 Selmer 三次曲线 $3x^3 + 4y^3 + 5z^3 = 0$，此障碍恰由相应椭圆曲线上 Tate–Shafarevich 群 $\text{Ш}$ 的非平凡类（经 Cassels–Tate 配对，见第 3.1 节）精确解释；但对更一般的高维簇（如 Skorobogatov 的双椭圆曲面），仍存在 $X({\mathbb{A}}_K)^{\operatorname{Br}} \neq \emptyset$ 而 $X(K) = \emptyset$ 的情形。

> [!NOTE] 定义 1.60（Dedekind $\zeta$ 函数）
> 对 $\operatorname{Re}s > 1$，令 $\zeta_K(s) = \sum_{\mathfrak{a}}\operatorname{N}({\mathfrak{a}})^{-s} = \prod_{\mathfrak{p}}\bigl(1 - \operatorname{N}({\mathfrak{p}})^{-s}\bigr)^{-1}$，和取遍 ${\mathcal{O}}_K$ 的非零理想，积取遍非零素理想。每个素数上方至多 $n$ 个素理想且 $\operatorname{N}({\mathfrak{p}}) \geq p$，故乘积被 $\zeta(\operatorname{Re}s)^n$ 控制；和与积相等是理想唯一分解与范数可乘性的解析表述。

> [!IMPORTANT] 定理 1.61（解析类数公式）
> 记 $w_K = |\mu_K|$，并把实位与复位的个数记为 $r_1$、$r_2$（即前文的 $r$、$s$，以免与复变量 $s$ 混淆）。$\zeta_K(s)$ 延拓为 ${\mathbb{C}}$ 上的亚纯函数，仅在 $s = 1$ 处有单极点，且
>
> $$
> \operatorname*{Res}_{s=1}\zeta_K(s) = \frac{2^{r_1}(2\pi)^{r_2}\,h_K\,R_K}{w_K\,|d_K|^{1/2}}.
> $$

证明从略：关键在于对每个理想类计数范数不超过 $x$ 的整理想，借助对数嵌入的基本区域把它化为格点计数，主项系数为 $2^{r_1}(2\pi)^{r_2}R_K/(w_K|d_K|^{1/2})$，与类无关，乘以 $h_K$ 即得留数。$K = {\mathbb{Q}}$ 时得 $\zeta$ 的留数 $1$（卷三第 8 章）。对 $K = {\mathbb{Q}}(i)$，由例 1.39(1)，$p \equiv 1 \pmod 4$ 的 Euler 因子为 $(1 - p^{-s})^{-2}$，$p \equiv 3$ 的为 $(1 - p^{-2s})^{-1}$，$p = 2$ 的为 $(1 - 2^{-s})^{-1}$，故 $\zeta_{{\mathbb{Q}}(i)}(s) = \zeta(s)L(s, \chi_{-4})$，$\chi_{-4}$ 为模 $4$ 的非平凡特征标。留数为 $L(1, \chi_{-4}) = 1 - \frac13 + \frac15 - \cdots = \frac\pi4$，公式右端为 $\frac{2\pi\cdot 1\cdot 1}{4\cdot 2} = \frac\pi4$。一般虚二次域给出 Dirichlet 类数公式 $h_K = \frac{w_K|d_K|^{1/2}}{2\pi}L(1, \chi_{d_K})$。

> **注 1.62（Tate 论文与 Adèle 调和分析）**：
  借助 Adèle 环 ${\mathbb{A}}_K$ 与 Idèle 群 ${\mathbb{A}}_K^\times$（定义 1.52），**Tate 论文**（Tate's thesis）用局部紧阿贝尔群上的 Fourier 分析（卷三第 9 章）统一给出 $\zeta_K(s)$ 与一般 Hecke $L$-函数 $L(s, \chi)$ 的亚纯延拓、函数方程与留数。固定非平凡加法特征标 $\psi = \prod_v \psi_v \colon {\mathbb{A}}_K/K \to S^1$，则 ${\mathbb{A}}_K$ 自对偶且 $K^\perp = K$，故对 Bruhat–Schwartz 函数 $f = \prod_v f_v \in \mathcal{S}({\mathbb{A}}_K)$ 成立 Adèle Poisson 求和公式 $\sum_{x \in K} f(x) = \sum_{x \in K} \widehat f(x)$。对酉 Idèle 类特征标（酉 Hecke 特征标）$\chi \colon {\mathbb{A}}_K^\times/K^\times \to S^1$，在 $\operatorname{Re} s > 1$ 时定义整体 zeta 积分

$$
Z(f, \chi, s) \coloneqq \int_{{\mathbb{A}}_K^\times} f(x)\,\chi(x)\,|x|_{{\mathbb{A}}_K}^s\, d^\times x,
$$

  它分解为局部 zeta 积分的 Euler 积 $\prod_v Z_v(f_v, \chi_v, s)$：有限不分歧位取 $f_v = \mathbf{1}_{{\mathcal{O}}_v}$ 时给出局部因子 $(1 - \chi_v(\varpi_v)\operatorname{N}({\mathfrak{p}}_v)^{-s})^{-1}$，阿基米德位取高斯型测试函数给出 $\Gamma$-因子。在 $|x|_{{\mathbb{A}}_K} = 1$ 处分割积分并对 $|x|_{{\mathbb{A}}_K} < 1$ 部分施以 Poisson 求和，即得 $Z(f, \chi, s)$ 的全平面亚纯延拓与函数方程 $Z(f, \chi, s) = Z(\widehat f, \chi^{-1}, 1 - s)$，而在 $\chi = 1$ 时 $s = 1$ 处的极点留数正比于紧商 $C_K^1 = {\mathbb{A}}_K^1/K^\times$ 的体积，从而自然复现解析类数公式。这是第 3.3 节 $\mathrm{GL}_n$ 自守 $L$-函数理论的 $\mathrm{GL}_1$ 原型。

对于第 1.3.4 小节引入的 Frobenius 元 $\operatorname{Frob}_{\mathfrak{P}}$，当 $\operatorname{Gal}(L/K)$ 为阿贝尔群时，它在共轭下不变因而仅依赖于 ${\mathfrak{p}}$，记为 **Artin 符号**（Artin symbol）$({\mathfrak{p}}, L/K)$。由命题 1.40，$(p, {\mathbb{Q}}(\zeta_m)/{\mathbb{Q}}) = \sigma_p$。Chebotarev 密度定理（陈述）断言：对一般 Galois 扩张 $L/K$ 与 $\operatorname{Gal}(L/K)$ 的共轭类 $C$，Frobenius 落在 $C$ 中的素理想的密度为 $|C|/[L:K]$。

> [!IMPORTANT] 定理 1.63（Artin 互反律）
> 设 $L/K$ 是数域的有限 Abel 扩张，$S$ 为在 $L$ 中分歧的素理想集合，$\mathcal{I}_K^S$ 为与 $S$ 互素的分式理想群。则存在模 $\mathfrak{f}$（${\mathcal{O}}_K$ 的整理想与若干实位的形式积，其素因子恰为 $S$ 中的素理想），使 Artin 映射
>
> $$
> \mathcal{I}_K^S \to \operatorname{Gal}(L/K),\qquad {\mathfrak{p}} \mapsto ({\mathfrak{p}}, L/K)
> $$
>
>   满射，核为 $P_{\mathfrak{f}}\cdot\operatorname{N}_{L/K}(\mathcal{I}_L^S)$；这里 $P_{\mathfrak{f}}$ 由满足 $\alpha \equiv 1 \pmod{\mathfrak{f}}$（乘法同余，且在 $\mathfrak{f}$ 的实位处为正）的 $\alpha{\mathcal{O}}_K$ 生成。于是 $\operatorname{Gal}(L/K)$ 同构于射线类群 $\mathcal{I}_K^S/P_{\mathfrak{f}}$ 的一个商。

用定义 1.52 的 Idèle 群表述，局部类域论的局部互反映射 $\theta_v \colon K_v^\times \to \operatorname{Gal}(L_w/K_v)$ 拼合为整体 Artin 互反映射 $\theta_K \colon {\mathbb{A}}_K^\times \twoheadrightarrow \operatorname{Gal}(L/K)$，其核恰为 $K^\times \cdot \operatorname{N}_{L/K}({\mathbb{A}}_L^\times)$，从而给出典范同构

$$
\begin{aligned}
    C_K/\operatorname{N}_{L/K}(C_L) &\cong {\mathbb{A}}_K^\times/\bigl(K^\times \operatorname{N}_{L/K}({\mathbb{A}}_L^\times)\bigr) \\
    &\xrightarrow{\ \sim\ } \operatorname{Gal}(L/K),
  \end{aligned}
$$

并且有限 Abel 扩张与 $C_K$ 中有限指数开子群之间构成反序双射（存在性定理，证明从略，需要卷四第 6.1 节群上同调与 Idèle 类群的 Tate 上同调计算）。三个特例说明其内容。(a) 取 $\mathfrak{f} = 1$（对应开子群 $K^\times U_K$，结合命题 1.53(3)）：$K$ 的极大不分歧 Abel 扩张 $H$（**Hilbert 类域**，Hilbert class field）满足 $\operatorname{Gal}(H/K) \cong \operatorname{Cl}(K)$，且 ${\mathfrak{p}}$ 在 $H$ 中完全分裂当且仅当 ${\mathfrak{p}}$ 是主理想。对 $K = {\mathbb{Q}}(\sqrt{-5})$，$H = K(i)$，于是对奇素数 $p \neq 5$，$p = a^2 + 5b^2$ 当且仅当 $p$ 在 ${\mathbb{Q}}(\sqrt{-5}, i)$ 中完全分裂，即 $\bigl(\frac{-1}p\bigr) = \bigl(\frac{-5}p\bigr) = 1$，$p \equiv 1, 9 \pmod{20}$。(b) $K = {\mathbb{Q}}$：Kronecker–Weber 定理断言 ${\mathbb{Q}}$ 的每个有限 Abel 扩张都含于某个分圆域 ${\mathbb{Q}}(\zeta_m)$，从而 ${\mathbb{Q}}$ 的最大 Abel 扩张为 ${\mathbb{Q}}^{\mathrm{ab}} = \bigcup_m {\mathbb{Q}}(\zeta_m)$；在 ${\mathbb{Q}}(\zeta_m)/{\mathbb{Q}}$ 上，Artin 映射就是 $({\mathbb{Z}}/m)^\times \cong \operatorname{Gal}({\mathbb{Q}}(\zeta_m)/{\mathbb{Q}})$，$p \mapsto \sigma_p$。(c) 局部类域论：对局部域的有限 Abel 扩张 $L_w/K_v$，$K_v^\times/\operatorname{N}(L_w^\times) \cong \operatorname{Gal}(L_w/K_v)$。非 Abel 情形的推广是 Langlands 纲领（第 3.3 节）。二次互反律是 (b) 的最简单情形，下面用分圆域给出完整证明。

> [!IMPORTANT] 定理 1.64（二次互反律）
> 对互异的奇素数 $p, q$，$\bigl(\frac qp\bigr)\bigl(\frac pq\bigr) = (-1)^{\frac{p-1}2\cdot\frac{q-1}2}$。

**证明.** 令 $p^* = (-1)^{(p-1)/2}p \equiv 1 \pmod 4$，$E = {\mathbb{Q}}(\zeta_p)$。$\operatorname{Gal}(E/{\mathbb{Q}}) \cong ({\mathbb{Z}}/p)^\times$ 是 $p-1$ 阶循环群，有唯一的指数 $2$ 子群，即平方元子群 $H$，故 $E$ 有唯一的二次子域 $F = E^H$。由命题 1.40，只有 $p$ 在 $E$ 中分歧，分歧指数在域塔中相乘，故只有 $p$ 可能在 $F$ 中分歧。写 $F = {\mathbb{Q}}(\sqrt d)$，$d \neq 0, 1$ 无平方因子；由定理 1.37，$d_F$ 只含素因子 $p$。若 $d \not\equiv 1 \pmod 4$，则 $d_F = 4d$ 含素因子 $2 \neq p$，矛盾；故 $d \equiv 1 \pmod 4$，$d_F = d$ 无平方因子、不等于 $\pm 1$ 且只含素因子 $p$，于是 $d = \pm p$，再由 $d \equiv 1 \pmod 4$ 得 $d = p^*$，$F = {\mathbb{Q}}(\sqrt{p^*})$。

  取 $E$ 中在 $q$ 上方的素理想 ${\mathfrak{P}}$，令 $\mathfrak{Q} = {\mathfrak{P}}\cap{\mathcal{O}}_F$。由命题 1.40(1)，$\sigma_q(x) \equiv x^q \pmod{\mathfrak{P}}$ 对一切 $x \in {\mathcal{O}}_E$ 成立。若 $\sigma_q|_F = \mathrm{id}$，则对 $x \in {\mathcal{O}}_F$ 有 $x \equiv x^q \pmod{\mathfrak{Q}}$，剩余域 ${\mathcal{O}}_F/\mathfrak{Q}$ 的元素都是 $X^q = X$ 的根，故它是 ${\mathbb{F}}_q$，$f = 1$，又 $q$ 在 $F$ 中不分歧，故 $q$ 在 $F$ 中分裂。若 $\sigma_q|_F \neq \mathrm{id}$，则 $\sigma_q(\sqrt{p^*}) = -\sqrt{p^*}$，而 $\sqrt{p^*} \in {\mathcal{O}}_F$；假如剩余域为 ${\mathbb{F}}_q$，则 $-\sqrt{p^*} \equiv (\sqrt{p^*})^q \equiv \sqrt{p^*} \pmod{\mathfrak{Q}}$，于是 $2\sqrt{p^*} \in \mathfrak{Q}$，$4p^* \in \mathfrak{Q}\cap{\mathbb{Z}} = q{\mathbb{Z}}$，矛盾；故 $f = 2$，$q$ 惯性。综上，结合命题 1.38，

$$
\Bigl(\frac qp\Bigr) = 1 \iff \sigma_q \in H \iff q \text{ 在 } F \text{ 中分裂} \iff \Bigl(\frac{p^*}q\Bigr) = 1.
$$

  由 Euler 判别法 $\bigl(\frac{-1}q\bigr) = (-1)^{(q-1)/2}$ 得 $\bigl(\frac{p^*}q\bigr) = (-1)^{\frac{p-1}2\cdot\frac{q-1}2}\bigl(\frac pq\bigr)$，即得结论。 $\blacksquare$

## 1.4 符号与形式化计算

### 1.4.1 约化二元二次型、类数与 Hensel 提升

设 $K$ 是虚二次域，$d_K < 0$。对分式理想 ${\mathfrak{a}}$ 取定向的 ${\mathbb{Z}}$-基 $(\alpha, \beta)$（$\operatorname{Im}(\bar\alpha\beta) > 0$），令 $Q_{\mathfrak{a}}(x, y) = \operatorname{N}(\alpha x + \beta y)/\operatorname{N}({\mathfrak{a}})$，它是判别式为 $d_K$ 的本原正定整系数二元二次型。换基对应于 $\mathrm{SL}_2({\mathbb{Z}})$ 的作用：把 $Q = ax^2 + bxy + cy^2$ 看作对称矩阵 $M_Q = \left(\begin{smallmatrix} a & b/2\\ b/2 & c\end{smallmatrix}\right)$，$g \in \mathrm{SL}_2({\mathbb{Z}})$ 作用为 $M_Q \mapsto g^\top M_Qg$。经典的 Gauss–Dedekind 对应（陈述）断言：$[{\mathfrak{a}}] \mapsto [Q_{\mathfrak{a}}]$ 是 $\operatorname{Cl}(K)$ 到判别式 $d_K$ 的本原正定型的 $\mathrm{SL}_2({\mathbb{Z}})$-等价类集合的双射。称 $(a, b, c)$ 为**约化型**（reduced form），若 $|b| \leq a \leq c$，且当 $|b| = a$ 或 $a = c$ 时 $b \geq 0$。每个等价类恰含一个约化型（证明要点：交替使用 $S : (a, b, c) \mapsto (c, -b, a)$ 与平移 $T^k : (a, b, c) \mapsto (a, b + 2ka, ak^2 + bk + c)$，可使 $a$ 严格下降直至约化；唯一性由模群基本域的边界约定得到，见第 8 章）。由 $|d_K| = 4ac - b^2 \geq 3a^2$ 得 $a \leq \sqrt{|d_K|/3}$，于是 $h_K$ 等于有限个整数三元组的计数。

### SymPy：约化型计数类数、模 $p$ 分解与 Newton 提升

脚本完成三件事：(1) 按约化条件计数 $h(D)$，并列出 $-200 < D < 0$ 中类数为 $1$ 的基本判别式；(2) 对 ${\mathbb{Q}}(\sqrt{-5})$ 在 ${\mathbb{F}}_p$ 上分解 $x^2 + 5$，与 Legendre 符号对照（定理 1.35），并检验 $p$ 能否写成 $a^2 + 5b^2$；(3) 对 $f = x^2 - c$ 用有理数精确地做 $4$ 次 Newton 迭代（定理 1.47），约化到模 $p^{16}$ 后读出前 $8$ 位 $p$ 进数字，并与 SymPy 的模 $7^4$ 开方结果比对。

```python
from fractions import Fraction
from math import gcd, isqrt
from sympy import symbols, factor, legendre_symbol, factorint
from sympy.ntheory import sqrt_mod

def is_fundamental(D):
    sqfree = lambda n: all(e == 1 for e in factorint(abs(n)).values())
    return (D % 4 == 1 and sqfree(D)) or (D % 16 in (8, 12) and sqfree(D // 4))

def class_number(D):
    # 计数判别式 D 的约化本原正定型 (a, b, c)
    h, a = 0, 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a) == 0:
                c = (b * b - D) // (4 * a)
                if c >= a and gcd(gcd(a, b), c) == 1 and not (a == c and b < 0):
                    h += 1
        a += 1
    return h

print("h(D):", {D: class_number(D) for D in [-4, -20, -23, -56, -84, -47, -71]})
print("h=1:", [D for D in range(-3, -200, -1) if is_fundamental(D) and class_number(D) == 1])

x = symbols('x')
for p in [3, 7, 11, 23, 29, 41]:
    # 模 p 分解极小多项式, 并检验 p 能否写成 a 方加 5 b 方
    rep = any(isqrt(p - 5 * b * b) ** 2 == p - 5 * b * b for b in range(isqrt(p // 5) + 1))
    print(p, legendre_symbol(-5 % p, p), factor(x**2 + 5, modulus=p), "a^2+5b^2:", rep)

def newton_lift(c, a, p, steps):
    # 对 f = x 平方减 c 做 Newton 迭代, 有理数精确计算
    a = Fraction(a)
    for _ in range(steps):
        a = a - (a * a - c) / (2 * a)
    N = 2 ** steps
    r = a.numerator * pow(a.denominator, -1, p ** N) % p ** N
    digits, t = [], r
    for _ in range(8):
        digits.append(t % p); t //= p
    return N, r, digits, (r * r - c) % p ** N == 0

for (c, a, p) in [(2, 3, 7), (-1, 2, 5), (17, 1, 2)]:
    N, r, digits, ok = newton_lift(c, a, p, 4)
    print(f"sqrt({c}) in Z_{p}: mod {p}^{N} = {r}, digits {digits}, check {ok}")
print("sympy roots of x^2=2 mod 7^4:", sqrt_mod(2, 7**4, all_roots=True))
```

  **运行结果**（SymPy 1.14）：第一行给出 $h(-4) = 1$、$h(-20) = 2$、$h(-23) = 3$、$h(-56) = h(-84) = 4$、$h(-47) = 5$、$h(-71) = 7$，其中 $h(-20) = 2$ 与例 1.26 一致，$h(-23) = 3$ 见习题 1.3。第二行列出 $D = -3, -4, -7, -8, -11, -19, -43, -67, -163$，恰为九个类数为 $1$ 的虚二次域的判别式（Baker–Heegner–Stark 定理断言没有其他的）。分解部分：对 $p = 3, 7, 23, 29, 41$，Legendre 符号为 $1$，$x^2 + 5$ 依次分解为 $(x-1)(x+1)$、$(x-3)(x+3)$、$(x-8)(x+8)$、$(x-13)(x+13)$、$(x-6)(x+6)$；对 $p = 11$，符号为 $-1$，$x^2 + 5$ 不可约。能写成 $a^2 + 5b^2$ 的只有 $29$ 与 $41$（输出 `True`），其余为 `False`，与 Hilbert 类域 $K(i)$ 给出的判别 $p \equiv 1, 9 \pmod{20}$ 相符。提升部分：$\sqrt2 \in {\mathbb{Z}}_7$ 模 $7^{16}$ 的值为 $9611769806236$，前 $8$ 位 $7$ 进数字为 $3, 1, 2, 6, 1, 2, 1, 2$；$\sqrt{-1} \in {\mathbb{Z}}_5$ 模 $5^{16}$ 的值为 $102662389557$，数字为 $2, 1, 2, 1, 3, 4, 2, 3$；$\sqrt{17} \in {\mathbb{Z}}_2$ 模 $2^{16}$ 的值为 $9961$，数字为 $1, 0, 0, 1, 0, 1, 1, 1$；三者的平方校验都输出 `True`。最后一行 SymPy 给出模 $7^4$ 的两个根 $235$ 与 $2166$，其中 $2166 = 3 + 1\cdot 7 + 2\cdot 7^2 + 6\cdot 7^3$ 正是 Newton 根的前四位，$235 = 7^4 - 2166$ 对应另一根 $-\alpha$。四次迭代即达到 $p^{16}$ 精度，对应定理 1.47 证明中 $t^{2^{k-1}}$ 的平方收敛；$\sqrt{17}$ 一例中 $|f'(1)|_2 = \frac12$，只有 Newton 形式的条件适用。

### 1.4.2 Lean 4：有限环与同余中的可判定陈述

### Lean 4：Hensel 塔的前几层与模 $8$ 的平方

下面的代码陈述 Hensel 提升各层的同余事实，以及“奇数的平方模 $8$ 余 $1$”。所有命题都是有限可判定的，证明一律交给 `decide`，即由 Lean 内核执行相应的判定过程。`ZMod n` 是 Mathlib 中的 ${\mathbb{Z}}/n$；`IsSqrtMod` 是此处用 `abbrev` 自定义的谓词，展开后是自然数等式，因而自动可判定。

```lean
import Mathlib

-- sqrt(-1) 在 Z5 中的前三个截断: 2, 7, 57
example : (2 : ZMod 5) ^ 2 = -1 := by decide
example : (7 : ZMod 25) ^ 2 = -1 := by decide
example : (57 : ZMod 125) ^ 2 = -1 := by decide

-- 自定义谓词: x 是 c 模 m 的平方根
abbrev IsSqrtMod (c x m : Nat) : Prop := x * x % m = c % m

-- sqrt(2) 在 Z7 中的截断: 3, 10, 108, 2166
example : IsSqrtMod 2 3 7 := by decide
example : IsSqrtMod 2 10 49 := by decide
example : IsSqrtMod 2 108 343 := by decide
example : IsSqrtMod 2 2166 2401 := by decide

-- 奇数的平方模 8 余 1, 故 5 不是 2 进平方
example : forall x : Nat, x < 8 -> x % 2 = 1 -> x * x % 8 = 1 := by decide
```

  前三行说明 $2$、$7 = 2 + 1\cdot 5$、$57 = 2 + 1\cdot 5 + 2\cdot 5^2$ 分别是 $-1$ 在 ${\mathbb{Z}}/5$、${\mathbb{Z}}/25$、${\mathbb{Z}}/125$ 中的平方根，即 $\sqrt{-1} \in {\mathbb{Z}}_5$ 在 $\varprojlim{\mathbb{Z}}/5^k$ 中的前三个分量（命题 1.46）；中间四行对 $\sqrt2 \in {\mathbb{Z}}_7$ 的截断 $3, 10, 108, 2166$ 作同样的验证，与上一小节的数字 $3, 1, 2, 6$ 一致；最后一行枚举 $x < 8$ 的全部情形，给出推论 1.48(2) 中必要性的有限部分。这类 `decide` 证明只处理有限层；要表述 $p$ 进极限本身，需要 Mathlib 中的 `PadicInt p`，其 Hensel 引理采用与定理 1.47 相同的 Newton 形式假设 $\|F(a)\| < \|F'(a)\|^2$。

> [!NOTE] 分类不变量账本与跨章联系
> - **理想**：Dedekind 整环 $A$ 的分式理想由赋值向量 $(v_{\mathfrak{p}}(I))_{\mathfrak{p}} \in \bigoplus_{\mathfrak{p}}{\mathbb{Z}}$ 完全确定（定理 1.16）；理想离主理想有多远由 $\operatorname{Cl}(A)$ 度量，数域时为有限群，阶为类数 $h_K$。
> - **单位**：${\mathcal{O}}_K^\times \cong \mu_K\times{\mathbb{Z}}^{r+s-1}$，对数嵌入的像 $\ell({\mathcal{O}}_K^\times)$ 是超平面 $H$ 中的格，删去一个坐标后其协体积即调节子 $R_K$；$h_K$、$R_K$、$w_K$、$d_K$ 一同进入解析类数公式。
> - **素数的分解与分歧群**：$p{\mathcal{O}}_K$ 的分解型 $(e_i, f_i)$ 满足 $\sum e_if_i = n$；分歧素数恰为 $d_K$ 的素因子；Galois 扩张中分解群 $D_{\mathfrak{P}}$、惯性群 $I_{\mathfrak{P}}$ 与高阶分歧群 $G_i$ 将分裂、驯分歧与野分歧逐层拆解，不分歧处的 Frobenius 元 $\operatorname{Frob}_{\mathfrak{P}}$ 既经 Dedekind 定理联系多项式模 $p$ 分解的循环型，也在 Abel 扩张中给出 Artin 符号与 Idèle 类群互反同构。
> - **局部域、Adèle 与局部–整体**：${\mathbb{Q}}$ 的完备化只有 ${\mathbb{R}}$ 与诸 ${\mathbb{Q}}_p$（Ostrowski）；Adèle 环 ${\mathbb{A}}_K$ 与 Idèle 群 ${\mathbb{A}}_K^\times$ 统一封装所有位，支撑 Tate 论文调和分析与整体类域论；${\mathbb{Q}}$ 上二次型服从 Hasse–Minkowski 原理，而 Brauer–Manin 集 $X({\mathbb{A}}_K)^{\operatorname{Br}}$ 可检测高次簇的部分局部–整体障碍；实数与代数数的有理逼近由连分数、Dirichlet、Liouville、Thue–Siegel–Roth 与 Lindemann–Weierstrass 构成完整谱系。
> - **跨章**：整性、Nakayama 引理与维数取自卷四第 9 章，Smith 标准形取自卷四第 5.1 节；$\operatorname{Cl}({\mathcal{O}}_K) = \operatorname{Pic}(\operatorname{Spec}{\mathcal{O}}_K)$ 与曲线的除子类群同属卷四第 11.3 节的框架，有限域上曲线的 $\zeta$ 函数（卷四第 12.3 节）是 $\zeta_K$ 的函数域类比；${\mathbb{Z}}_p = \varprojlim{\mathbb{Z}}/p^k$ 与 $\operatorname{Gal}(\bar{\mathbb{F}}_p/{\mathbb{F}}_p) \cong \hat{\mathbb{Z}}$ 见卷四第 8.3 节；Hilbert 符号与四元数代数、Brauer 群的联系见卷四第 4.2 节；$\zeta_K$ 与 $L$ 函数衔接卷三第 8 章与本卷第 3 章，后者把类域论作为 Langlands 纲领的 $\mathrm{GL}_1$ 情形；数域整基、素理想分解与模 $p$ 多项式分解算法见卷四第 17.3 节。有限域上的数论变换与格基约化分别见卷九第 16、19 章。

## 本章习题

1. **1.1** **[基础]**  设 $p$ 为奇素数。利用 ${\mathbb{Z}}[i]$ 是主理想整环（例 1.26）与命题 1.38，证明 $p$ 可写成两个整数的平方和当且仅当 $p \equiv 1 \pmod 4$，并证明此时表示法在不计符号与次序的意义下唯一。
2. **1.2** **[基础]**  (a) 证明 $-7$ 是 ${\mathbb{Z}}_2$ 中的平方，并求 $\sqrt{-7}$ 中满足 $\alpha \equiv 1 \pmod 4$ 的那个根模 $2^5$ 的值。(b) 判断 $2, 3, 5$ 中哪些是 ${\mathbb{Q}}_7$ 中的平方，哪些是 ${\mathbb{Q}}_5$ 中的平方，并说明理由。
3. **1.3** **[进阶]**  设 $K = {\mathbb{Q}}(\sqrt{-23})$，$\theta = \frac{1+\sqrt{-23}}{2}$，${\mathcal{O}}_K = {\mathbb{Z}}[\theta]$，$\operatorname{N}(x + y\theta) = x^2 + xy + 6y^2$。(a) 用定理 1.24 说明 $\operatorname{Cl}(K)$ 由 $2$、$3$ 上方的素理想的类生成，并用 Dedekind–Kummer 定理分解 $(2)$ 与 $(3)$。(b) 利用 $\operatorname{N}(\theta) = 6$、$\operatorname{N}(1 + \theta) = 8$ 以及范数方程 $x^2 + xy + 6y^2 = m$（$m = 2, 3, 4$）的可解性，证明 $\operatorname{Cl}(K) \cong {\mathbb{Z}}/3$。
4. **1.4** **[进阶]**  设 $K = {\mathbb{Q}}(\sqrt[3]{2})$，已知 ${\mathcal{O}}_K = {\mathbb{Z}}[\sqrt[3]{2}]$，$d_K = -108$。用定理 1.35 求 $p = 2, 3, 5, 7, 31$ 在 ${\mathcal{O}}_K$ 中的分解，写出每种情形的 $(e_i, f_i)$ 并验证 $\sum e_if_i = 3$；说明如何从 $p = 5$ 的分解型看出 $K/{\mathbb{Q}}$ 不是 Galois 扩张，并与定理 1.37 对照分歧素数。
5. **1.5** **[挑战]**  （函数域上的 Ostrowski 定理与乘积公式）设 $k$ 为域，$|\cdot|$ 是 $k(t)$ 上的非平凡绝对值，且在 $k^\times$ 上平凡。(a) 证明 $|\cdot|$ 非阿基米德。(b) 若 $|t| > 1$，证明 $|\cdot|$ 等价于 $|f|_\infty = e^{\deg f}$（对 $f = g/h$ 规定 $\deg f = \deg g - \deg h$）。(c) 若 $|t| \leq 1$，证明存在唯一的首一不可约多项式 $\pi$ 使 $|\pi| < 1$，且 $|\cdot|$ 等价于 $|f|_\pi = e^{-\deg\pi\cdot v_\pi(f)}$。(d) 证明对一切 $f \in k(t)^\times$ 有 $|f|_\infty\prod_\pi|f|_\pi = 1$，并与推论 1.44 比较。
6. **1.6** **[编程]**  扩展第 1.4 节的脚本：(a) 列出 $-500 < D < 0$ 中类数为 $2$ 的全部基本判别式；(b) 对 $f = x^3 - 2$ 与 $5 \leq p < 2000$ 的全部素数，用 SymPy 在 ${\mathbb{F}}_p$ 上分解 $f$，统计分解型 $(1,1,1)$、$(1,2)$、$(3)$ 出现的比例，并与 $\operatorname{Gal}({\mathbb{Q}}(\sqrt[3]{2}, \zeta_3)/{\mathbb{Q}}) \cong S_3$ 中相应共轭类所占比例 $\frac16, \frac12, \frac13$（Chebotarev 密度定理）比较；(c) 从 $a = 4$ 出发用 Newton 迭代计算 $10$ 的 $3$ 进立方根模 $3^{12}$，并验证例 1.49(2) 中 $|\alpha - a|_3 = |f(a)/f'(a)|_3$。
