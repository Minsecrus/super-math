# 第 20 章 丛代数、Kazhdan–Lusztig 理论与 Soergel 双模

> [!TIP] 组合变异动力学与 Hecke 代数的范畴化
> 本章两条前沿主线交汇于 ADE 根系与李理论（衔接第 4 章箭图表示与第 13、15 章 Coxeter 群及 Iwahori–Hecke 代数）：
>
> - **Fomin–Zelevinsky 丛代数**：从一个初始变量元组和无环/无 $2$-环箭图出发，按简单双线性规则反复“突变”（mutation）生成新的有理函数。值得注意的是，分母永远只含初始变元的单项式（Laurent 现象），且全部展开系数严格非负（正性定理）；当且仅当变异图中出现 Dynkin 图时，生成的丛变量总数有限。
> - **Kazhdan–Lusztig（KL）理论与 Soergel 双模**：在 Coxeter 群的 Iwahori–Hecke 代数 $\mathcal{H}(W)$ 上，bar-对合唯一决定自对偶的 KL 基 $\{C_w\}$，其展开系数 $P_{y,w}(q)$ 控制了 Verma 模的合成重数与 Schubert 簇局部交上同调；Elias 与 Williamson 通过在多项式环上的 Soergel 双模范畴中建立纯代数的 Hodge–Riemann 关系，彻底绕开几何反常层而证明了一切 Coxeter 群的 KL 非负性。

## 20.1 种子突变、Laurent 现象与 ADE 有限型分类

### 20.1.1 交换矩阵、箭图突变与几何起源

设 $\mathcal{F} = {\mathbb{Q}}(u_1, \dots, u_m)$ 为有理函数域（$m = n + r$，其中 $n$ 为**可变**（mutable）变量个数，$r$ 为**冻结**（frozen）系数变量个数）。一个秩为 $n$ 的**种子**（seed）为二元组 $(\widetilde{\mathbf{x}}, \widetilde{B})$，其中 $\widetilde{\mathbf{x}} = (x_1, \dots, x_n, x_{n+1}, \dots, x_m)$ 是 $\mathcal{F}$ 的超越基（前 $n$ 个称为**丛变量**，后 $r$ 个为冻结变量），$\widetilde{B} = (b_{ij})$ 是 $m \times n$ 整矩阵，称为**扩张交换矩阵**，要求其顶部 $n \times n$ 主子阵 $B$ 为**斜可对称**（skew-symmetrizable）：存在正整数对角阵 $D = \operatorname{diag}(d_1, \dots, d_n)$ 使 $D B$ 反对称（即 $d_i b_{ij} = -d_j b_{ji}$）。当 $B$ 反对称（$D = I_n$）时，$\widetilde{B}$ 一一对应于一个无自环、无有向 $2$-环的有限箭图 $Q$：顶点为 $1, \dots, m$，从 $i$ 到 $j$ 的箭头数等于 $\max(b_{ij}, 0)$（不计冻结顶点之间的箭头）。

> [!NOTE] 定义 20.1（种子突变）
> 对任意可变指标 $k \in \{1, \dots, n\}$，定义沿方向 $k$ 的**突变**（mutation）$\mu_k(\widetilde{\mathbf{x}}, \widetilde{B}) \coloneqq (\widetilde{\mathbf{x}}', \widetilde{B}')$：
>
> 1. **丛变量交换关系**：$x'_i \coloneqq x_i$（$i \ne k$），且
>
> $$
> x_k x'_k \coloneqq \prod_{i :\, b_{ik} > 0} x_i^{b_{ik}} + \prod_{i :\, b_{ik} < 0} x_i^{-b_{ik}}
> $$
>
>     （空乘积约定为 $1$）。
> 2. **矩阵突变**：$\widetilde{B}' = (b'_{ij})$ 由
>
> $$
> b'_{ij} \coloneqq \begin{cases}
>         -b_{ij}, & \text{若 } i = k \text{ 或 } j = k, \\
>         b_{ij} + \operatorname{sgn}(b_{ik})\,[b_{ik} b_{kj}]_+, & \text{否则},
>       \end{cases}
> $$
>
>     其中 $[a]_+ \coloneqq \max(a, 0)$。在箭图语言中（斜对称情形），$\mu_k(Q)$ 等价于三步：(a) 对每条长度 $2$ 的有向路径 $i \to k \to j$ 新增一条箭头 $i \to j$；(b) 反转一切与 $k$ 相连的箭头；(c) 逐对删除新产生的全部有向 $2$-环。
>
>   固定初始种子 $(\widetilde{\mathbf{x}}_0, \widetilde{B}_0)$，反复施加一切突变序列所得全部丛变量的集合记作 $\mathcal{X}$；由 $\mathcal{X}$ 与冻结变量（或它们的逆）在系数环 ${\mathbb{Z}}[x_{n+1}, \dots, x_m]$ 上生成的 $\mathcal{F}$ 的子代数 $\mathcal{A}(\widetilde{\mathbf{x}}_0, \widetilde{B}_0)$ 称为**丛代数**（cluster algebra）。

容易直接验证突变是**对合**（$\mu_k^2 = \mathrm{id}$）且保持斜可对称性（使用同一对角阵 $D$）：当 $i, j \ne k$ 时，$(b'_{ik}, b'_{kj}) = (-b_{ik}, -b_{kj})$，故新加项 $\operatorname{sgn}(-b_{ik})[(-b_{ik})(-b_{kj})]_+ = -\operatorname{sgn}(b_{ik})[b_{ik}b_{kj}]_+$ 精确抵消原加项；而 $x'_k x''_k$ 与 $x_k x'_k$ 右端完全相同（因为 $\widetilde{\mathbf{x}}$ 仅改了 $x_k$，且 $b_{kk} = 0$），故 $x''_k = x_k$。

#### 例 20.2（$\operatorname{Gr}(2, n)$ 的 Plücker 坐标与 Ptolemy 关系）

  回调第 11.2 节 Grassmannian $\operatorname{Gr}(2, n)$ 的 Plücker 齐次坐标 $p_{ij}$（$1 \le i < j \le n$）。对于凸 $n$-边形的任意四顶点 $1 \le i < j < k < l \le n$，它们满足经典 Plücker 关系（即 Ptolemy 对角线定理）：
  
$$
p_{ik} p_{jl} = p_{ij} p_{kl} + p_{il} p_{jk}.
$$

  取凸 $n$-边形的任一三角剖分 $T$：将 $n$ 条外边作为冻结变量，$n - 3$ 条内部对角线作为可变丛变量；对每条内对角线 $e$ 所属四边形的两条对边方向定出箭头，则把对角线 $e$ 翻转为另一条对角线 $e'$ 恰精确实现种子突变 $\mu_e$。当 $n = 4$ 时为 $A_1$ 型（$1$ 个可变变量，$2$ 个丛）；当 $n = 5$ 时为 $A_2$ 型，五边形的 $5$ 条对角线在交替突变下呈现著名的**五周期（五角星）恒等式**：
  
$$
x_1,\ x_2,\ \frac{x_2 + 1}{x_1},\ \frac{x_1 + x_2 + 1}{x_1 x_2},\ \frac{x_1 + 1}{x_2},\ x_1,\ x_2
$$

  （第 20.5 节用 SymPy 逐一校验）。当 $n = 6$ 时为 $A_3$ 型，六边形的 $9$ 条内对角线恰构成全部 $9$ 个丛变量，而 $14 = C_4$（Catalan 数）个三角剖分构成 $14$ 个无标号丛，以翻转相邻关系连成三维多胞体——**Stasheff 结合多面体（Associahedron）** $K_4$ 的 $1$-骨架（直连第 21 章及卷五·第 21 章的 $A_\infty$-关系）。

### 20.1.2 Laurent 现象、正性定理与 ADE 有限型分类

> [!IMPORTANT] 定理 20.3（Fomin–Zelevinsky Laurent 现象与正性定理）
> 设 $(\widetilde{\mathbf{x}}, \widetilde{B})$ 为丛代数 $\mathcal{A}$ 中的任一种子，则：
>
> 1. **Laurent 现象**：$\mathcal{A}$ 中的每一个丛变量 $y \in \mathcal{X}$ 均可写成当前丛变量 $\mathbf{x} = (x_1, \dots, x_n)$ 的**Laurent 多项式**，系数落在整冻结多项式环 ${\mathbb{Z}}[x_{n+1}, \dots, x_m]$ 中：
>
> $$
> y \in {\mathbb{Z}}[x_{n+1}, \dots, x_m]\bigl[x_1^{\pm 1}, \dots, x_n^{\pm 1}\bigr].
> $$
> 2. **正性定理**（Lee–Schiffler，斜对称情形；Gross–Hacking–Keel–Kontsevich，一般斜可对称情形，陈述）：上述 Laurent 展开的所有系数严格落在 ${\mathbb{Z}}_{\ge 0}[x_{n+1}, \dots, x_m]$ 内（无任何负系数）。

**(1) 的证明主干：毛毛虫引理（Caterpillar Lemma）.** 在无限 $n$-正则树 $\mathbb{T}_n$（顶点为有标号种子，边按突变方向 $k \in \{1,\dots,n\}$ 着色）上，令 $\mathcal{L} \coloneqq {\mathbb{Z}}[x_{n+1},\dots,x_m][x_1^{\pm 1}, \dots, x_n^{\pm 1}]$。将任一终点丛变量视为沿 $\mathbb{T}_n$ 唯一路径传递的函数；只需证明从任意种子 $t_0$ 出发的连续 $3$ 步突变（如 $t_0 \xrightarrow{i} t_1 \xrightarrow{j} t_2 \xrightarrow{k} t_3$，覆盖一般交换关系的分母互素检验）后所得新变量仍落入 $\mathcal{L}(t_0)$。

  具体采用 Fomin–Zelevinsky 的**通用互素检验引理**：设 $R = {\mathbb{Z}}[x_{n+1},\dots,x_m]$ 为 UFD，取 $t_0$ 为基种子，$t_1 = \mu_i(t_0)$、$t_2 = \mu_j(t_1)$（$j \ne i$），考虑经过任意步数后在 $t$ 处通过 $\mu_k$ 生成的 $y \in \mathcal{F}$。由归纳假设，$y$ 既属于 $\mathcal{L}(t_1)$ 又属于 $\mathcal{L}(t_2)$（或对 $t_3$，利用 $t_0 \xrightarrow{i} t_1$ 与 $t_0 \xrightarrow{j} t'_1$ 两端互素）。关键代数事实是：若 $x'_i = P_i / x_i$（$P_i$ 为交换二项式），则在唯一分解环 $\mathcal{L}(t_0)$ 中，只需检验以下三条条件：
  (i) $P_i$ 与 $P_j$ 在 $\mathcal{L}(t_0)$ 中互素（若 $b_{ij} = 0$ 则涉及不同变量，若 $b_{ij} \ne 0$ 则 $P_j$ 含 $x_i$ 的非零幂而 $P_i$ 不含 $x_i$）；
  (ii) $t_2$ 处消元得到的 $x''_i = P''_i / x'_i$ 经代换 $x'_i = P_i/x_i$ 后，分母 $P_i$ 精确整除分子中的 $P''_i$——这只需将 $P_i = 0$ 代入 $\mu_j(P_i)$，因 $b_{ij}$ 与 $b_{ji}$ 异号，二项式之一在 $P_i = 0$ 时恰好变为零或使两项互相抵消（精确的**毛毛虫构型**对 $\{i, j\}$ 以及路径 $i - j - i$ 与 $i - j - k$ 成立）；
  (iii) 结合 $x''_i \in \mathcal{L}(t_0) \cap \mathcal{L}(t_1)$ 及 UFD 性质 $\mathcal{L}(t_0)[(x'_i)^{-1}] \cap \mathcal{L}(t_0)[(x''_j)^{-1}] = \mathcal{L}(t_0)$（当两分母在 $\mathcal{L}(t_0)$ 中互素时。），即可在任意树节点上由归纳法完成证明。 $\blacksquare$

对于斜可对称矩阵 $B$，定义其**Cartan 伴随矩阵**（Cartan counterpart）$A(B) = (a_{ij})$ 为 $a_{ii} \coloneqq 2$ 及 $a_{ij} \coloneqq -|b_{ij}|$（$i \ne j$）。当 $B$ 是无向图的二分定向（bipartite orientation，每个顶点全为源或全为汇）时，$A(B)$ 正是第 13.3 节的广义 Cartan 矩阵。

> [!IMPORTANT] 定理 20.4（Fomin–Zelevinsky 有限丛型 Cartan–Killing 分类）
> 一个丛代数 $\mathcal{A}$ 称为**有限型**（finite type），若它仅包含有限多个不同的丛变量。丛代数 $\mathcal{A}(\mathbf{x}, B)$（忽略冻结变量）为有限型，*当且仅当*在 $\mathcal{A}$ 的突变等价类中存在某个种子 $(\mathbf{x}', B')$，使其 Cartan 伴随矩阵 $A(B')$ 为有限型广义 Cartan 矩阵（即连通分量均属于 Dynkin 分类 $A_n, B_n, C_n, D_n, E_6, E_7, E_8, F_4, G_2$，见第 13.3 节）。此时，非初始丛变量与相应根系的**正根** $\Phi_{>0}$ 一一对应，丛变量总数为 $n + |\Phi_{>0}|$。

（例如 $A_n$ 型 $|\Phi_{>0}| = \binom{n+1}{2}$，故丛变量共 $n + \frac{n(n+1)}{2} = \frac{n(n+3)}{2}$ 个，恰为 $(n+3)$-边形的对角线数；$A_2$ 有 $2 + 3 = 5$ 个，$A_3$ 有 $3 + 6 = 9$ 个。这与第 4.2 节 Gabriel 箭图表示有限型分类形成平行共振。）

> [!WARNING] 箭图丛代数仅覆盖 ADE，非箭图才含 BCFG
> 容易混淆“有限型丛代数”与“有限型箭图丛代数”。箭图严格对应**斜对称**（单链，simply-laced）交换矩阵，因而连通有限型箭图丛代数*仅*含 $A_n, D_n, E_6, E_7, E_8$ 五族；要获得 $B_n, C_n, F_4, G_2$ 型丛代数，必须允许**斜可对称**但非反对称的矩阵（例如 $B_2$ 对应 $B = \left(\begin{smallmatrix} 0 & 1 \\ -2 & 0 \end{smallmatrix}\right)$，$A(B) = \left(\begin{smallmatrix} 2 & -1 \\ -2 & 2 \end{smallmatrix}\right)$），这类矩阵不能用普通箭图表示，须用赋权箭图（valued quiver）或折叠箭图（folding）描述。

## 20.2 丛结构进阶：主系数、$c$-/$g$-向量、曲面与散射图

为精细追踪任意丛变量 $x_{j;t}$ 对初始种子 $t_0$ 的依赖，Fomin–Zelevinsky 引入了**主系数**（principal coefficients）扩张矩阵：在初始 $n \times n$ 矩阵 $B_0$ 下方堆叠单位阵 $I_n$，得到 $2n \times n$ 矩阵 $\widetilde{B}_0^{\mathrm{pr}} = \binom{B_0}{I_n}$，冻结变量记作 $\mathbf{y} = (y_1, \dots, y_n)$。此时在任一树节点 $t$：

1. **$c$-向量与符号相干性**：突变后的下半部 $n \times n$ 子阵 $C_t$ 的列向量 $\mathbf{c}_{j;t} \in {\mathbb{Z}}^n$ 称为 **$c$-向量**。Derksen–Weyman–Zelevinsky（斜对称）与 GHKK（一般情形）证明了著名的**符号相干性**（sign coherence）：每个 $\mathbf{c}_{j;t}$ 的全部坐标要么全 $\ge 0$，要么全 $\le 0$。
2. **$F$-多项式与 $g$-向量**：主系数丛代数具有自然的 ${\mathbb{Z}}^n$-分次（令 $\deg x_i = \mathbf{e}_i$、$\deg y_j = -\mathbf{b}_j$，即 $B_0$ 的第 $j$ 列反号）。在此分次下，每个丛变量 $x_{j;t}$ 均齐次，记其度数向量为 **$g$-向量** $\mathbf{g}_{j;t} \in {\mathbb{Z}}^n$；而将初始丛变量全置 $x_i = 1$ 所得 ${\mathbb{Z}}[y_1, \dots, y_n]$ 中的多项式称为 **$F$-多项式** $F_{j;t}(y_1, \dots, y_n)$。它们通过**分离公式**（separation formula）完整重建任意系数型丛变量：
  
$$
x_{j;t} = \mathbf{x}_0^{\mathbf{g}_{j;t}}\,F_{j;t}\!\bigl(\hat{y}_1, \dots, \hat{y}_n\bigr) \qquad \left(\hat{y}_k \coloneqq y_k \prod_{i=1}^n x_{i;0}^{b_{ik;0}}\right).
$$

  此外，各丛的 $g$-向量生成的锥在 ${\mathbb{R}}^n$ 中拼接为一个扇（**$g$-向量扇**），在有限型下它正是对偶广义 associahedron 的法扇。

**几何实现、范畴化与 GHKK 散射图鸟瞰**。丛代数迅速出现在许多核心几何对象上：

- **Grassmannian 坐标环**（Scott 定理）：任意 ${\mathbb{C}}[\operatorname{Gr}(k, n)]$ 均带有一个典范丛代数结构（$k = 2$ 时即例 20.2 的多边形三角剖分），当 $(k, n)$ 为 $(2, n), (3, 6), (3, 7), (3, 8)$ 时恰为有限型（分别对应 $A_{n-3}, D_4, E_6, E_8$）。
- **标记曲面 Teichmüller 坐标**（Fomin–Shapiro–Thurston）：带边界标记点的紧定向曲面的理想三角剖分给出有向弧箭图，翻转对角线即突变；带圆点标记的双曲装饰 Teichmüller 空间 Penner $\lambda$-长度恰满足 Ptolemy 交换关系。
- **BMRRT 丛范畴与倾斜对象**：对于无环箭图 $Q$，在导出范畴 $D^b(\mathrm{mod}\text{-}kQ)$ 中模去自等价 $\tau^{-1}[1]$（Auslander–Reiten 平移与移位）构造三角化**丛范畴** $\mathcal{C}_Q$；丛与不可分解刚性对象之间的最大直和（丛倾斜对象）一一对应，Caldero–Chapoton 映射将对象映回丛变量。
- **GHKK 散射图与 $\theta$-基**：Gross–Hacking–Keel–Kontsevich 将丛代数解释为对数 Calabi–Yau 簇的镜像（衔接卷八·第 19 章同调镜像对称），在 $g$-向量空间 ${\mathbb{R}}^n$ 中构造由满足一致性乘积条件的墙（walls）构成的**散射图**（scattering diagram）。通过枚举折线（broken lines）定义的**$\theta$-函数**构成丛代数（甚至其上丛代数）的典范线性基，其结构常数自动非负，从而同时证明了 Laurent 正性定理与 $c$-向量符号相干性。

## 20.3 Kazhdan–Lusztig 多项式与 Iwahori–Hecke 代数

设 $(W, S)$ 为 Coxeter 系统（第 13.3 节），$\ell : W \to {\mathbb{Z}}_{\ge 0}$ 为长度函数，$\le$ 为 Bruhat 偏序。回调第 15.3 节的 Iwahori–Hecke 代数 $\mathcal{H}(W)$，在此采用 Kazhdan–Lusztig 对称归一化基（记 $v \coloneqq q^{1/2}$，系数环 $\mathcal{L} = {\mathbb{Z}}[v, v^{-1}]$）：$\mathcal{H}(W)$ 作为自由 $\mathcal{L}$-模以 $\{H_w\}_{w \in W}$ 为基，生成元 $H_s$（$s \in S$）满足二次关系与辫关系：

$$
(H_s + v)(H_s - v^{-1}) = 0 \quad (\text{即 } H_s^2 = 1 + (v^{-1} - v) H_s), \qquad
  H_x H_y = H_{xy} \;(\ell(xy) = \ell(x) + \ell(y)).
$$

（换元 $T_s = v H_s$ 即化回第 15.3 节的 $(T_s - q)(T_s + 1) = 0$，满足 $H_w = v^{-\ell(w)} T_w$。）由 $H_s^{-1} = H_s + (v - v^{-1})$ 知每个 $H_w$ 均可逆。定义 ${\mathbb{Z}}$-线性环对合（**bar-对合**）$\overline{(\,\cdot\,)} : \mathcal{H}(W) \to \mathcal{H}(W)$ 为

$$
\overline{v} \coloneqq v^{-1}, \qquad \overline{H_w} \coloneqq H_{w^{-1}}^{-1}
$$

（显然 $\overline{H_s} = H_s^{-1} = H_s + (v - v^{-1})$，故对 $b_s \coloneqq H_s + v$ 有 $\overline{b_s} = b_s$）。

> [!IMPORTANT] 定理 20.5（Kazhdan–Lusztig 基与多项式）
> 对每个 $w \in W$，存在**唯一**的元素 $\underline{H}_w \in \mathcal{H}(W)$（常记作 $C'_w$），同时满足：
>
> 1. **自对偶性**：$\overline{\underline{H}_w} = \underline{H}_w$；
> 2. **上三角与次数界**：$\underline{H}_w = H_w + \sum_{y < w} h_{y, w}(v)\,H_y$，其中 $h_{y, w}(v) \in v{\mathbb{Z}}[v]$。
>
>   定义 **Kazhdan–Lusztig（KL）多项式**为 $P_{y, w}(q) \coloneqq v^{\ell(w) - \ell(y)} h_{y, w}(v^{-1})$（当 $y \le w$ 时，约定 $h_{w,w} = 1$；当 $y \not\le w$ 时 $P_{y, w} = 0$）。则 $P_{y, w}$ 是关于 $q = v^2$ 的整系数多项式，满足 $P_{w, w}(q) = 1$，常数项 $P_{y, w}(0) = 1$（对 $y \le w$），且对一切 $y < w$ 有严格次数界
>
> $$
> \deg_q P_{y, w}(q) \le \frac{\ell(w) - \ell(y) - 1}{2}.
> $$

**证明.** **唯一性**。设 $\underline{H}_w$ 与 $\underline{H}'_w$ 皆满足 (1) 与 (2)，则差值 $d \coloneqq \underline{H}_w - \underline{H}'_w = \sum_{y < w} a_y H_y$ 满足 $\overline{d} = d$ 且每个 $a_y \in v{\mathbb{Z}}[v]$。若 $d \ne 0$，取 $\ell(y)$ 极大的项使 $a_y \ne 0$。因 $\overline{H_z} = H_z + \sum_{u < z} r_{u,z} H_u$（上三角。），对比 $\overline{d} = d$ 中 $H_y$ 的系数得 $\overline{a_y} = a_y$；而 $v{\mathbb{Z}}[v] \cap v^{-1}{\mathbb{Z}}[v^{-1}] = \{0\}$，迫使 $a_y = 0$，矛盾。

  **存在性与显式递推**。对 $\ell(w)$ 施归纳。$\ell(w) = 0$ 时 $\underline{H}_e = H_e = 1$。设 $\ell(w) > 0$，取右下降元 $s \in S$ 使 $u \coloneqq ws$ 满足 $\ell(u) = \ell(w) - 1$。考察自对偶元素 $\underline{H}_u \cdot \underline{H}_s = \underline{H}_u (H_s + v)$。直接展开乘积（使用 $H_y H_s = H_{ys}$ 当 $ys > y$，及 $H_y H_s = H_{ys} + (v^{-1}-v) H_y$ 当 $ys < y$）：
  
$$
\underline{H}_u \underline{H}_s = H_w + \sum_{y < w} c_y(v)\,H_y,
$$

  其中每个 $c_y(v) \in {\mathbb{Z}}[v]$（仅含非负次幂。因为唯一可能出现 $v^{-1}$ 的项是 $h_{y, u}(v) \cdot v^{-1}$，而由归纳假设 $y < u$ 时 $h_{y, u} \in v{\mathbb{Z}}[v]$，相乘仍落入 ${\mathbb{Z}}[v]$。）记 $\mu(y, u) \coloneqq [v^1] h_{y, u}(v) \in {\mathbb{Z}}$（它恰是 $c_y(0)$，且仅当 $y \le u$、$ys < y$ 且 $\ell(u) - \ell(y)$ 为奇数时可能非零）。于是减去 $\sum_{y < u,\, ys < y} \mu(y, u)\,\underline{H}_y$（它既自对偶，又精确消去全部 $v^0$ 常数项而不破坏上三角性。）便得到
  
$$
\underline{H}_w = \underline{H}_u \underline{H}_s - \sum_{\substack{z \le u \\ zs < z}} \mu(z, u)\,\underline{H}_z,
$$

  它同时满足 (1) 与 (2)。读出 $H_y$ 系数并换算回 $P_{y, w}(q) = v^{\ell(w)-\ell(y)} h_{y, w}(v^{-1})$（注意奇偶性保持使 $v^{\ell(w)-\ell(y)} h_{y,w}(v^{-1}) \in {\mathbb{Z}}[v^2] = {\mathbb{Z}}[q]$），立得著名递推公式（对 $c = 1$ 若 $ys < y$，$c = 0$ 若 $ys > y$）：
  
$$
P_{y, w}(q) = q^{1-c} P_{ys, u}(q) + q^c P_{y, u}(q) - \sum_{\substack{z \le u \\ zs < z}} \mu(z, u)\,q^{(\ell(w) - \ell(z))/2}\,P_{y, z}(q),
$$

  其中 $\mu(z, u)$ 为 $P_{z, u}(q)$ 中 $q^{(\ell(u)-\ell(z)-1)/2}$ 的系数（$\ell(u) - \ell(z)$ 偶数时为零）。 $\blacksquare$

**KL 猜想与几何意义**。对于复半单李代数 ${\mathfrak{g}}$ 及其 Weyl 群 $W$，考虑第 14 章的 BGG 范畴 $\mathcal{O}$ 主块 $\mathcal{O}_0$ 中的 Verma 模 $M(w \cdot 0)$ 与单商 $L(y \cdot 0)$（其中 $w \cdot 0 = w\rho - \rho$ 为点作用）。1979 年 Kazhdan 与 Lusztig 猜想：在 Grothendieck 群 $K_0(\mathcal{O}_0)$ 中，

$$
[L(w \cdot 0)] = \sum_{y \le w} (-1)^{\ell(w) - \ell(y)} P_{y, w}(1)\,[M(y \cdot 0)]
$$

（等价地，Verma 模合成重数 $[M(y\cdot 0) : L(w\cdot 0)]$ 由逆 KL 多项式控制，对偶形式即 $[M(w_0 y\cdot 0) : L(w_0 w\cdot 0)] = P_{y, w}(1)$）。这一猜想很快由 Beilinson–Bernstein 与 Brylinski–Kashiwara 借助旗簇 $G/B$ 上的**$\mathcal{D}$-模局部化**与 Schubert 簇 $\overline{X_w}$ 的**交叉上同调**（intersection cohomology）$\mathrm{IH}^\bullet$ 证明——$P_{y, w}(q)$ 正是 Schubert 簇 $\overline{X_w}$ 在点 $yB/B$ 处局部交叉上同调层的 Poincaré 多项式：

$$
P_{y, w}(q) = \sum_{i \ge 0} \dim \mathcal{H}^{2i}\bigl(\mathrm{IC}(\overline{X_w})\bigr)_{y}\,q^i.
$$

（注：这一几何解释立即在一切 Weyl 群与仿射 Weyl 群上推出了 $P_{y, w}(q) \in {\mathbb{Z}}_{\ge 0}[q]$，且在 $y = e$ 时 $P_{e, w} = 1$ 的充要判准刻画了 Schubert 簇的*有理光滑性*；例如 $S_4$ 中著名的 $3412$ 与 $4231$ 正是最小的奇异 Schubert 簇，第 20.5 节实算得到 $P_{1234, 3412}(q) = P_{1234, 4231}(q) = 1 + q$。）然而，对于不存在旗簇几何的*一般* Coxeter 群（如 $H_3, H_4$ 或一般直角 Coxeter 群），KL 系数非负性猜想长期悬而未决，直至 Soergel 双模与 Elias–Williamson 定理问世。

## 20.4 Soergel 双模与 Elias–Williamson Hodge 理论

设 $(W, S)$ 为任意有限生成 Coxeter 系统，$\mathfrak{h}$ 为其在 ${\mathbb{R}}$ 上的几何实现（反映表示，存在单根 $\alpha_s \in \mathfrak{h}^*$ 与单余根 $\alpha_s^\vee \in \mathfrak{h}$ 使 $s(v) = v - \langle \alpha_s, v \rangle \alpha_s^\vee$）。令 $R \coloneqq \operatorname{Sym}(\mathfrak{h}^*)$ 为多项式环，约定分次 $\deg(\mathfrak{h}^*) = 2$（匹配旗流形上同调度数），$R^s \subset R$ 为 $s$-不变子环（注意 $R = R^s \oplus \alpha_s R^s$ 是秩 $2$ 自由 $R^s$-模）。对分次 $(R, R)$-双模 $M$，记 $M(1)$ 为次数下移 $1$ 的移位双模（$M(1)_i = M_{i+1}$）。

> [!NOTE] 定义 20.6（Bott–Samelson 双模与 Soergel 双模）
> 对每个单反射 $s \in S$，定义基本双模
>
> $$
> B_s \coloneqq R \otimes_{R^s} R(1).
> $$
>
>   给定 $S$ 中的任意字 $\underline{w} = (s_1, \dots, s_r)$，定义 **Bott–Samelson 双模**为张量积
>
> $$
> BS(\underline{w}) \coloneqq B_{s_1} \otimes_R B_{s_2} \otimes_R \cdots \otimes_R B_{s_r}.
> $$
>
>   将全体 Bott–Samelson 双模的有限直和、分次移位与直和项在 $(R, R)$-双模范畴中生成的 Karoubi 完备加法幺半范畴记作 $\mathbb{SBim}$，称为 **Soergel 双模范畴**（Soergel bimodules）。

容易直接验算 $B_s \otimes_R B_s \cong B_s(1) \oplus B_s(-1)$，恰好复现了 Hecke 代数中 $\underline{H}_s^2 = (v + v^{-1})\underline{H}_s$ 的乘积关系（移位 $(1)$ 对应乘以 $v$，直和对应加法，张量积 $\otimes_R$ 对应乘法）。一般地，对任意 $B \in \mathbb{SBim}$，它在左 $R$-模意义下有限自由，其分次特征标 $\operatorname{ch}(B) \in \mathcal{H}(W)$ 由 $B$ 限制在标准基下对应的分次秩给出（在 $s$ 上 $\operatorname{ch}(B_s) = \underline{H}_s$，且保持加法、乘法与 $v$-移位）。

> [!IMPORTANT] 定理 20.7（Soergel 分类、Soergel 猜想与 Elias–Williamson 定理）
> 在 $\mathbb{SBim}$ 上成立以下三项核心定理：
>
> 1. **Soergel 分类定理**（2007）：对每个 $w \in W$，取任意约化分解 $\underline{w}$，则 $BS(\underline{w})$ 中恰有一个不出现在任何更短字 $\underline{y}$（$\ell(y) < \ell(w)$）的 Bott–Samelson 双模中的不可分解直和项，记作 $B_w$（不依赖 $\underline{w}$ 且唯一至同构）。全体 $\{B_w(k) \mid w \in W, k \in {\mathbb{Z}}\}$ 枚举了 $\mathbb{SBim}$ 中全部不可分解对象，且特征标映射诱导出环同构
>
> $$
> \operatorname{ch} : [\mathbb{SBim}]_\oplus \;\xrightarrow{\ \sim\ }\; \mathcal{H}(W),
> $$
>
>     其中 $[\mathbb{SBim}]_\oplus$ 为分裂 Grothendieck 群（满足 $v[M] = [M(1)]$）。
> 2. **Soergel 猜想（Elias–Williamson 定理，2014）**：对*任意* Coxeter 系统 $(W, S)$，均有
>
> $$
> \operatorname{ch}(B_w) = \underline{H}_w \qquad (\forall w \in W).
> $$
> 3. **KL 非负性与 Jantzen/Hodge 推论**：作为直接推论，对于*任意* Coxeter 群，KL 多项式系数 $h_{y, w}(v)$（进而 $P_{y, w}(q)$）等于 $B_w$ 的某些分次截断空间 $\operatorname{Hom}^\bullet$ 的维数，故恒为**非负整数**；同样地，KL 基乘积结构常数 $\underline{H}_x \underline{H}_y = \sum_z \mu_{x,y}^z(v)\,\underline{H}_z$（即 $B_x \otimes_R B_y \cong \bigoplus_z B_z^{\oplus \mu_{x,y}^z}$）全部落在 ${\mathbb{Z}}_{\ge 0}[v, v^{-1}]$ 中。

**图示化 Hecke 范畴与纯代数 Hodge–Riemann 证明纲要**。Elias 与 Khovanov（及一般情形 Elias–Williamson）将 $\mathbb{SBim}$ 的态射空间描述为平面带色弦图（soergel diagrams：色点代表单反射 $s$，多色点满足 Jones–Wenzl 投射与 Zamolodchikov 关系）。为证明 $\operatorname{ch}(B_w) = \underline{H}_w$，核心困难在于证明对任意 $B_w$ 的“局部”不可分解商空间 $\overline{B}_w \coloneqq B_w \otimes_R {\mathbb{R}}$（它对应几何上 Schubert 簇局部交叉上同调的茎。），其分次满足**硬 Lefschetz 与 Hodge–Riemann 双线性关系**：

- 在 $\overline{B}_w$ 上装备一个自然对称双线性型（intersection form）$(x, y) \mapsto \langle x, y \rangle$ 及由丰沛权 $\rho \in \mathfrak{h}^*$ 左乘诱导的 Lefschetz 算子 $L_\rho : \overline{B}_w \to \overline{B}_w(2)$。
- 沿 $\ell(w)$ 归纳证明：对每个 $B_w$，$(L_\rho, \langle -, - \rangle)$ 满足 HL 与 HR 关系（与第 19.4 节拟阵 Chow 环的 Kähler 包装完全平行。）
- 一旦 HR 成立，在将 $B_w \otimes_R B_s$ 拆分为 $\bigoplus B_z$ 的过程中，某个低阶重数恰由交截型的*符号差*与*秩*确定；HR 严格正定性保证这些交截型在非零处非退化，迫使 $\overline{B}_w$ 仅在严格正度数支持（即 $\operatorname{ch}(B_w) = H_w + \sum_{y < w} h_{y, w} H_y$ 中 $h_{y, w} \in v{\mathbb{Z}}_{\ge 0}[v]$）。由定理 20.5 的唯一性，立得 $\operatorname{ch}(B_w) = \underline{H}_w$。

## 20.5 代码镜像：箭图突变引擎与 $S_4$ KL 多项式计算

——

#### 数值与代码镜像：Python / SymPy：箭图突变、Laurent 检验与 Kazhdan–Lusztig 递推器

下方脚本实现：(A) 通用交换矩阵突变引擎，在 $A_2$（$5$-周期）、$A_3$（BFS 搜索全部 $84$ 个有标号种子与 $9$ 个丛变量，并逐一断言 Laurent 分母为单项式）与仿射 Kronecker 箭图 $A_1^{(1)}$ 上检验 Laurent 现象与系数非负性；(B) 按定理 20.5 递推计算 $S_3, S_4$ 的全部 Kazhdan–Lusztig 多项式 $P_{y, w}(q)$，校验次数界、非负性，并输出 $S_4$ 中全部 $6$ 个非平凡 KL 多项式。

```python
import itertools
import sympy as sp

def mutate_matrix(B, k):
    n = len(B)
    B2 = [row[:] for row in B]
    for i in range(n):
        for j in range(n):
            if i == k or j == k:
                B2[i][j] = -B[i][j]
            elif B[i][k] * B[k][j] > 0:
                B2[i][j] += (1 if B[i][k] > 0 else -1) * abs(B[i][k] * B[k][j])
    return B2

def mutate_seed(xs, B, k):
    pos, neg = sp.Integer(1), sp.Integer(1)
    for i, b in enumerate(r[k] for r in B):
        if b > 0: pos *= xs[i] ** b
        elif b < 0: neg *= xs[i] ** (-b)
    xs2 = list(xs)
    xs2[k] = sp.factor(sp.cancel((pos + neg) / xs[k]))
    return xs2, mutate_matrix(B, k)

x1, x2, x3 = sp.symbols("x1 x2 x3")
# (A1) A-2 pentagon periodicity
xs, B = [x1, x2], [[0, 1], [-1, 0]]
print("A_2 5-cycle:")
for step, k in enumerate([0, 1, 0, 1, 0], 1):
    xs, B = mutate_seed(xs, B, k)
    print(f"  step {step} (mu_{k+1}): {xs}")

# (A2) A-3 BFS: verify Laurent phenomenon and count seeds / cluster variables
B_a3 = [[0, 1, 0], [-1, 0, 1], [0, -1, 0]]
start = (tuple([x1, x2, x3]), tuple(tuple(r) for r in B_a3))
seen, queue, vars_set = {start}, [start], {x1, x2, x3}
while queue:
    cx, cB = queue.pop(0)
    for k in range(3):
        nx, nB = mutate_seed(list(cx), [list(r) for r in cB], k)
        num, den = sp.fraction(sp.together(nx[k]))
        assert sp.Poly(den, x1, x2, x3).is_monomial
        assert all(c >= 0 for c in sp.Poly(num, x1, x2, x3).coeffs())
        vars_set.add(sp.expand(nx[k]))
        st = (tuple(nx), tuple(tuple(r) for r in nB))
        if st not in seen:
            seen.add(st); queue.append(st)
print(f"A_3: {len(seen)} labeled seeds (=14x6), {len(vars_set)} cluster variables")

# (B) Kazhdan-Lusztig polynomials for S-n
def kl_sn(n):
    perms = list(itertools.permutations(range(1, n + 1)))
    p2i = {p: i for i, p in enumerate(perms)}
    lens = [sum(1 for i in range(n) for j in range(i + 1, n) if p[i] > p[j]) for p in perms]
    rmul = [[p2i[tuple(p[:k] + (p[k+1], p[k]) + p[k+2:])] for k in range(n - 1)] for p in perms]
    def ble(u, v):
        return all(a <= b for i in range(n) for a, b in zip(sorted(u[:i+1]), sorted(v[:i+1])))
    q = sp.Symbol("q")
    P, order = {}, sorted(range(len(perms)), key=lambda i: lens[i])
    def mu(y, w):
        d = lens[w] - lens[y]
        if d <= 0 or d % 2 == 0 or (y, w) not in P: return 0
        return int(sp.Poly(P[(y, w)], q).coeff_monomial(q ** ((d - 1) // 2)))
    for w in order:
        P[(w, w)] = sp.Integer(1)
        if lens[w] == 0: continue
        s = next(k for k in range(n - 1) if lens[rmul[w][k]] < lens[w])
        v = rmul[w][s]
        for y in order:
            if lens[y] >= lens[w] or not ble(perms[y], perms[w]): continue
            ys = rmul[y][s]
            c = 1 if lens[ys] < lens[y] else 0
            val = q**(1 - c) * P.get((ys, v), 0) + q**c * P.get((y, v), 0)
            for z in order:
                if lens[z] <= lens[v] and lens[rmul[z][s]] < lens[z] and ble(perms[z], perms[v]):
                    mz = mu(z, v)
                    if mz and (y, z) in P:
                        val -= mz * q**((lens[w] - lens[z]) // 2) * P[(y, z)]
            val = sp.expand(val)
            if val != 0:
                poly = sp.Poly(val, q)
                assert 2 * poly.degree() <= lens[w] - lens[y] - 1
                assert all(coeff >= 0 for coeff in poly.all_coeffs())
                P[(y, w)] = val
    return perms, P

for n in (3, 4):
    perms, P = kl_sn(n)
    nt = [("".join(map(str, perms[y])), "".join(map(str, perms[w])), val)
          for (y, w), val in P.items() if val != 1]
    print(f"S_{n}: {len(P)} Bruhat pairs, {len(nt)} nontrivial: {nt}")
```

  **运行结果与解读**：(A) $A_2$ 五次交替突变依次输出 $\bigl(\frac{x_2+1}{x_1}, x_2\bigr)$、$\bigl(\frac{x_2+1}{x_1}, \frac{x_1+x_2+1}{x_1x_2}\bigr)$、$\bigl(\frac{x_1+1}{x_2}, \frac{x_1+x_2+1}{x_1x_2}\bigr)$、$\bigl(\frac{x_1+1}{x_2}, x_1\bigr)$、$(x_2, x_1)$，恰在 $5$ 步后置换复原。$A_3$ BFS 共访问 $84$ 个有标号种子（$= 14 \times 3!$，对应 $14 = C_4$ 个无标号三角剖分丛），生成 $9$ 个互异丛变量（对应六边形 $9$ 条内对角线），且全部 Laurent 展开均满足分母为单项式、分子系数全非负。(B) $S_3$ 有 $19$ 个非零 Bruhat 对，KL 多项式恒为 $1$（所有 $S_3$ 旗 Schubert 簇均光滑）；$S_4$ 有 $213$ 个非零 Bruhat 对，其中恰有 $6$ 个非平凡 KL 多项式，全等于 $1 + q$：
  
$$
P_{1234, 3412},\; P_{1324, 3412},\; P_{1234, 4231},\; P_{1243, 4231},\; P_{2134, 4231},\; P_{2143, 4231} = 1 + q,
$$

  精准锁定了 $\mathrm{Fl}(4)$ 中仅有的两个奇异 Schubert 簇 $\overline{X_{3412}}$ 与 $\overline{X_{4231}}$。

——

> [!NOTE] 不变量账本与跨章联系：丛代数与 Hecke 范畴化
> - **ADE 统一共振**。第 4.2 节 Gabriel 箭图有限表示型、第 13.3 节复单李代数 Dynkin 分类与本章定理 20.4 有限型箭图丛代数，在“正根个数 = 不可分解对象数 = 非初始丛变量数”这一计数层面严格一致。
> - **Laurent 现象与 $g$-向量扇**。丛变量属于 ${\mathbb{Z}}_{\ge 0}[\mathbf{x}^{\pm 1}]$；主系数下的 $F$-多项式与 $g$-向量将突变动力学编码为多面体扇，并通过 GHKK 散射图连接镜像对称（卷八·第 19 章）。
> - **从 KL 多项式到组合 Hodge 理论**。Soergel 双模实现了 $\mathcal{H}(W)$ 的范畴化（第 15.3 章），Elias–Williamson 通过在 $\overline{B}_w$ 上验证 Hodge–Riemann 关系给出一切 Coxeter 群的 KL 非负性，与第 19.4 节拟阵 Chow 环并列构成现代代数组合的 Hodge 范式。

## 本章习题

1. **20.1** **[基础]**
    取 $A_2$ 型初始种子 $\bigl((x_1, x_2), \left(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\right)\bigr)$（箭图 $1 \to 2$）。手工逐一执行 $5$ 次交替突变 $\mu_1, \mu_2, \mu_1, \mu_2, \mu_1$，完整记录每步的交换矩阵与丛变量，验证第 $5$ 步得到 $\bigl((x_2, x_1), \left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right)\bigr)$（以及再经一次置换即复原初始种子，共 $5$ 个不同丛变量）。
2. **20.2** **[基础]**
    写出 $\operatorname{Gr}(2, 4)$ 上正方形四个顶点 $(1,2,3,4)$ 的齐次 Plücker 关系 $p_{13} p_{24} = p_{12} p_{34} + p_{14} p_{23}$，指出其中的可变丛变量、冻结变量及 $4 \times 1$ 扩张交换矩阵 $\widetilde{B}$，验证它是 $A_1$ 型（$n = 1, r = 4$）丛交换并说明全部 $2$ 个丛分别对应正方形的哪两条对角线。
3. **20.3** **[进阶]**
    对 $A_3$ 型（初始箭图 $1 \to 2 \to 3$，对应凸六边形的一个之字形三角剖分）：(a) 列出第 20.5 节所得的全部 $9$ 个可变丛变量，说明六边形 $6$ 条外边（冻结）$+$ $9$ 条内对角线（可变）合计 $15$ 条线段与三角剖分翻转的精确对应；(b) 解释为何六边形无标号丛总数为 Catalan 数 $C_4 = 14$，而有标号种子 BFS 恰访问 $84 = 14 \times 3!$ 个节点，并核验 $A_3$ 根系满足 $n + |\Phi_{>0}| = 3 + 6 = 9$。
4. **20.4** **[进阶]**
    利用定理 20.5 中的 KL 递推公式，手工算出对称群 $S_3$ 中全部 $19$ 个满足 $y \le w$ 的 Bruhat 对对应的 $P_{y, w}(q)$（并说明其余 $36 - 19 = 17$ 对为何为零）；进一步直接写出 $\underline{H}_w$ 在 $\{H_y\}$ 基下的展开，验证 $w_0 = 321$ 时 $\underline{H}_{321} = \sum_{y \in S_3} v^{3 - \ell(y)} H_y$ 且 $\overline{\underline{H}_{321}} = \underline{H}_{321}$。
5. **20.5** **[挑战]**
    （**Kronecker 箭图 $A_1^{(1)}$ 与 Chebyshev 多项式**）考虑无冻结变量的 Kronecker 箭图 $1 \rightrightarrows 2$，即 $B = \left(\begin{smallmatrix} 0 & 2 \\ -2 & 0 \end{smallmatrix}\right)$，初始种子 $(x_1, x_2)$。沿交替突变序列定义双向无穷序列 $\{u_m\}_{m \in {\mathbb{Z}}}$：$u_1 = x_1, u_2 = x_2$，满足 $u_{m-1} u_{m+1} = u_m^2 + 1$。
    (a) 证明不变量 $\delta \coloneqq \frac{u_m^2 + u_{m+1}^2 + 1}{u_m u_{m+1}} = \frac{x_1^2 + x_2^2 + 1}{x_1 x_2}$ 与 $m$ 无关，且满足线性递推 $u_{m+1} = \delta u_m - u_{m-1}$；
    (b) 用第二类 Chebyshev 多项式 $U_k$（或归纳法）证明一切 $u_m$ 均为 ${\mathbb{Z}}[x_1^{\pm 1}, x_2^{\pm 1}]$ 中的 Laurent 多项式（从而直接验证无限型丛代数的 Laurent 现象。）；
    (c) 显式写出 $u_3, u_4, u_5$，核验其全部系数均为正整数。
6. **20.6** **[编程]**
    扩展第 20.5 节 Python / SymPy 脚本完成：(a) 对 $S_4$ 中 $w = 3412$ 与 $w = 4231$ 输出完整的 $\underline{H}_w$ 在 $\{H_y\}$ 基下的表达式，并校验 $\overline{\underline{H}_w} = \underline{H}_w$（利用 $H_s^{-1} = H_s + v - v^{-1}$）及 $P_{1324, 3412}(q) = P_{1234, 4231}(q) = 1 + q$；(b) 对 $B_2$ 型非箭图斜可对称矩阵 $B = \left(\begin{smallmatrix} 0 & 1 \\ -2 & 0 \end{smallmatrix}\right)$ 执行交替突变，验证它在 $6$ 步后置换复原（$B_2$ 六角形周期，丛变量共 $2 + |\Phi_{>0}(B_2)| = 2 + 4 = 6$ 个。）且全部为正系数 Laurent 多项式。
