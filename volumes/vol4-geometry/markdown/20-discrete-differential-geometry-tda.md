# 第 20 章 离散微分几何、计算几何与拓扑数据分析

> [!TIP] 把流形与同调搬进计算机：从光滑标本到离散点云
> 当几何对象从纸面解析方程走向计算机内存时，我们不再拥有无穷多个点的光滑坐标图册，而是面对有限顶点集、三角网格或带噪点云。继续以四类试水标本观察离散世界的几何与拓扑规律：
>
> - 若仅给出从圆周 $S^1$ 附近采样的 $32$ 个含噪散点，点集本身是零维离散空间，没有直观的“洞”；只有沿尺度参数不断膨胀度量球并记录同调类的诞生与消亡（持续同调），才能把真正的 $S^1$ 环特征与短暂的采样噪声清晰分离。
> - 将球面 $S^2$ 与环面 $T^2$ 剖分为有限单纯曲面后，无需任何光滑图卡，只需在每个顶点处统计相邻三角形内角之和，其角亏总和便精确等于 $2\pi\chi(S^2)=4\pi$ 与 $2\pi\chi(T^2)=0$；再借助外心对偶网格与余切权重，Laplace–Beltrami 谱与热方程测地距离均可保结构地离散化。
> - 将不可定向的实射影平面 ${\mathbb{RP}}^2$ 用最少 $6$ 个顶点（半二十面体）三角剖分后，在二元域 $\mathbb{F}_2$ 上通过稀疏边缘矩阵的标准列约简即可直接读出其 Betti 数与持续条形码。
>
> 本章作为全卷的收官之章，系统建立计算几何的 Voronoi–Delaunay 地基、保结构离散外微积分（DEC）与余切 Laplacian，以及拓扑数据分析（TDA）中的 Vietoris–Rips 滤过、持续同调算法与稳定性定理。

## 20.1 计算几何地基：凸包、Voronoi 图、Delaunay 剖分与 Alpha 复形

从有限点云 $P \subset {\mathbb{R}}^d$ 重建离散几何结构，最基础的几何骨架依次是凸包、Voronoi 区域剖分及其组合对偶 Delaunay 三角剖分。

### 20.1.1 凸包、Voronoi 图与 Delaunay 复形

给定有限点集 $P\subset{\mathbb{R}}^d$，其**凸包** $\mathrm{conv}(P)$ 是包含 $P$ 的最小凸集，即所有凸组合 $\sum_i \lambda_i p_i$（$\lambda_i\ge 0,\ \sum_i\lambda_i=1$）构成的凸多胞体。在平面 ${\mathbb{R}}^2$ 中，Andrew 单调链算法先按字典序 $(x,y)$ 排序全部 $n$ 个点（耗时 $O(n\log n)$），再自左向右与自右向左各扫描一次，利用二维叉积 $(p_j-p_i)\times(p_k-p_i) \le 0$ 逐个弹出非左转点，线性时间内合并上下凸链，从而以最优时间复杂度 $O(n\log n)$ 精确构造平面凸包。

以下假设点集 $P\subset{\mathbb{R}}^d$ 处于**一般位置**：任意 $d+1$ 个点不共超平面，且任意 $d+2$ 个点不共同一 $(d-1)$-维球面。

> [!NOTE] 定义 20.1（Voronoi 图与 Delaunay 复形）
> 设 $P\subset{\mathbb{R}}^d$ 为处于一般位置的有限点集。
>
> 1. 对每个点 $p\in P$，定义其**Voronoi 单元**为闭凸多面体
>
> $$
> V_p \coloneqq \bigl\{x\in{\mathbb{R}}^d \;\big|\; \|x-p\| \le \|x-q\|,\ \forall q\in P\bigr\}.
> $$
>
>   所有单元及其各维面构成的 ${\mathbb{R}}^d$ 胞腔剖分称为 $P$ 的**Voronoi 图** $\mathrm{Vor}(P)$。
> 2. 顶点集 $\sigma \subseteq P$（$|\sigma|=k+1$）张成的几何 $k$-单纯形称为**Delaunay 单纯形**，如果存在一个开 $d$-维球 $B^\circ(c,r)\subset{\mathbb{R}}^d$，其边界球面 $\partial B(c,r)$ 经过 $\sigma$ 的全部顶点，且开球内部不含 $P$ 中任何点（**空外接球准则**）：
>
> $$
> \|c-p\| = r\ (\forall p\in\sigma), \qquad
>     \|c-q\| \ge r\ (\forall q\in P).
> $$
>
>   所有 Delaunay 单纯形的全体构成 $P$ 的**Delaunay 复形** $\mathrm{Del}(P)$（在一般位置下，$\mathrm{Del}(P)$ 是 $\mathrm{conv}(P)$ 的唯一几何三角剖分）。

回忆对一族集合 $\mathcal{U} = \{U_\alpha\}_{\alpha\in A}$，其**神经**（nerve）$\mathcal{N}(\mathcal{U})$ 是顶点集为 $A$ 的抽象单纯复形，其中非空有限子集 $\{\alpha_0,\dots,\alpha_k\}$ 张成 $k$-单纯形当且仅当交集 $\bigcap_{i=0}^k U_{\alpha_i} \neq \emptyset$。

> [!IMPORTANT] 定理 20.2（Voronoi–Delaunay 组合对偶定理）
> 设 $P\subset{\mathbb{R}}^d$ 处于一般位置，则 Delaunay 复形 $\mathrm{Del}(P)$ 作为抽象单纯复形恰好等于 Voronoi 闭覆盖 $\{V_p\}_{p\in P}$ 的神经 $\mathcal{N}(\{V_p\}_{p\in P})$。进一步，每个 $k$-维 Delaunay 单纯形 $\sigma = \{p_0,\dots,p_k\}\in\mathrm{Del}(P)$ 与 $(d-k)$-维 Voronoi 面 $V_\sigma \coloneqq \bigcap_{i=0}^k V_{p_i}$ 严格一一对偶，且二者所在的仿射子空间相互正交。

**证明.** 设 $\sigma = \{p_0,\dots,p_k\}\subseteq P$。首先证明：$\sigma\in\mathrm{Del}(P) \iff V_\sigma \neq \emptyset$。

- ($\Leftarrow$) 若存在点 $c \in V_\sigma = \bigcap_{i=0}^k V_{p_i}$，由 Voronoi 单元定义，对一切 $0\le i,j\le k$ 有 $\|c-p_i\|\le\|c-p_j\|$ 且反向亦然，故 $\|c-p_0\|=\cdots=\|c-p_k\| \eqqcolon r$；同时对任意 $q\in P$ 皆有 $\|c-q\|\ge r$。因此开球 $B^\circ(c,r)$ 满足空外接球准则且球面含 $\sigma$，故 $\sigma\in\mathrm{Del}(P)$。
- ($\Rightarrow$) 反之，若 $\sigma\in\mathrm{Del}(P)$，存在球心 $c\in{\mathbb{R}}^d$ 与半径 $r>0$ 满足 $\|c-p_i\|=r$（$i=0,\dots,k$）及 $\|c-q\|\ge r$（$\forall q\in P$），则由定义直接有 $c\in V_{p_i}$ 对一切 $i$ 成立，从而 $c\in V_\sigma \neq \emptyset$。

关于维数与正交性：任意点 $x\in V_\sigma$ 满足等距方程 $\|x-p_i\|^2 = \|x-p_0\|^2$（$i=1,\dots,k$），展开即得 $k$ 个线性方程

$$
2\langle x, p_i - p_0\rangle = \|p_i\|^2 - \|p_0\|^2,
  \quad i = 1,\dots,k.
$$

因 $P$ 处于一般位置，向量 $p_1-p_0,\dots,p_k-p_0$ 线性无关，故该仿射解空间维数为 $d-k$，且其切方向与 $\mathrm{span}\{p_1-p_0,\dots,p_k-p_0\}$（即 $\sigma$ 的仿射支撑方向）严格正交。由一般位置知 $V_\sigma$ 在该 $(d-k)$-维仿射空间 $A_\sigma$ 内含内点：取 $c\in V_\sigma$，令 $\sigma'\supseteq\sigma$ 为 $P$ 中与 $c$ 距离恰为 $\|c-p_0\|$ 的全部点，则 $\sigma'$ 中各点共球，故 $|\sigma'|\le d+1$ 且 $\sigma'$ 仿射无关；在 $c$ 附近，$V_\sigma$ 恰由 $A_\sigma$ 中关于 $q\in\sigma'\setminus\sigma$ 的半空间约束 $\langle x, q-p_0\rangle \le \frac{1}{2}(\|q\|^2-\|p_0\|^2)$（即 $\|x-p_0\|\le\|x-q\|$）切出（其余点的约束在 $c$ 附近严格成立），而由 $\sigma'$ 仿射无关，这些约束的线性部分限制在 $A_\sigma$ 的方向空间上线性无关，所定义的局部锥有非空内部。从而 $V_\sigma$ 确为 $(d-k)$-维凸多面体面。 $\blacksquare$

### 20.1.2 二维 Delaunay 剖分的最大最小角性质

在有限元分析与网格几何处理中，过于狭长的三角形会恶化刚度矩阵条件数。二维 Delaunay 三角剖分之所以成为标准选择，源于下述全局角度最优性。

> [!IMPORTANT] 定理 20.3（二维 Delaunay 剖分最大化最小角）
> 设 $P\subset{\mathbb{R}}^2$ 为一般位置有限点集。在 $\mathrm{conv}(P)$ 的所有以 $P$ 为顶点集的三角剖分中，Delaunay 三角剖分 $\mathrm{Del}(P)$ 按所有三角形内角从小到大排列的角向量在字典序下达到唯一最大；特别地，它使全部三角形中的最小内角达到全局最大。

**证明.** 对任意三角剖分 $T$ 的内部边 $e = ab$，设其邻接两个三角形为 $\triangle abc$ 与 $\triangle abd$，令 $\alpha = \angle acb$、$\beta = \angle adb$。若四边形 $acbd$ 严格凸且 $\alpha + \beta > \pi$，称 $e$ 为**非法边**（由圆内接四边形对角互补知，此条件等价于 $d$ 严格落入 $\triangle abc$ 的外接圆内部）。将对角线 $ab$ 替换为 $cd$ 称为一次**边翻转**（edge flip）。

**第一步（局部增大最小角）**：在凸四边形 $acbd$ 中作 $\triangle abc$ 的外接圆 $C$。因 $\alpha+\beta > \pi$，点 $d$ 位于圆 $C$ 严格内部。延长射线 $ad$ 交圆 $C$ 于 $d'$。在圆内接四边形 $acbd'$ 中，同弧所对圆周角相等，于是

$$
\angle d'cb = \angle d'ab = \angle dab, \quad
  \angle cd'b = \angle cab, \quad
  \angle bd'a = \angle bca = \alpha.
$$

由于 $d$ 在线段 $ad'$ 内部，三角形外角大于不相邻内角，给出严格不等式：

$$
\angle dcb > \angle d'cb = \angle dab, \quad
  \angle cdb > \angle cd'b = \angle cab,
$$

同理延长 $bd$ 交圆 $C$ 得 $\angle dca > \angle dba$ 与 $\angle cda > \angle cba$；另外原角 $\angle cad = \angle cab + \angle dab$ 严格大于其两分量，原角 $\angle cbd = \angle cba + \angle dba$ 亦然。汇总可见：翻转后新三角形 $\triangle acd$ 与 $\triangle bcd$ 的六个内角中，每一个都严格大于翻转前 $\triangle abc$ 与 $\triangle abd$ 六个内角中的某一个。因此六元组中的最小角在翻转后严格增大，整个剖分 $T$ 的排序角向量按字典序严格上升。

**第二步（全局最优性与终止性）**：将平面点 $p=(x,y)\in{\mathbb{R}}^2$ 提升至三维标准抛物面 $\tilde{p} = (x,y,x^2+y^2)\in{\mathbb{R}}^3$。简单代数展开表明，平面圆方程 $(x-x_0)^2+(y-y_0)^2=r^2$ 恰对应于三维平面 $z = 2x_0 x + 2y_0 y + (r^2-x_0^2-y_0^2)$ 与抛物面的截线，且点 $d$ 在 $\triangle abc$ 外接圆内部当且仅当提升点 $\tilde{d}$ 严格位于空间三角形 $\triangle \tilde{a}\tilde{b}\tilde{c}$ 所在平面的下方。于是对非法边 $ab$ 执行边翻转后，空间多面体曲面在四边形 $acbd$ 上方的区域严格向下凹降，其与固定参考底面间围成的三维体积严格减少。由于有限点集的三角剖分总数有限，持续翻转非法边不会循环，必在有限步内终止于无任何非法边的局部 Delaunay 剖分。最后，由抛物面下凸包（lower convex hull）的唯一性知：局部无非法边等价于全局空外接圆准则，亦即唯一的 Delaunay 剖分 $\mathrm{Del}(P)$。故任意剖分经若干次严格增大字典序角向量的翻转必到达 $\mathrm{Del}(P)$，证毕。 $\blacksquare$

### 20.1.3 Alpha 复形与神经定理

在点云拓扑重建中，我们常需要按尺度半径 $r \ge 0$ 研究并球空间 $U_r(P) \coloneqq \bigcup_{p\in P} B_r(p)$（其中 $B_r(p)=\{x\in{\mathbb{R}}^d:\|x-p\|\le r\}$）。直接取球的神经（Čech 复形）在半径较大时单纯形数目可达指数量级（最坏为全单形的 $2^n-1$ 个面），且维数可远超 $d$；利用 Voronoi 单元截断闭球，可得到规模与 $\mathrm{Del}(P)$ 同阶（二维仅 $O(n)$）的稀疏几何子复形。

> [!NOTE] 定义 20.4（Alpha 复形）
> 设 $P\subset{\mathbb{R}}^d$ 为一般位置有限点集，$r \ge 0$。对每个 $p\in P$ 定义受限闭球 $D_p^r \coloneqq V_p \cap B_r(p)$。**Alpha 复形** $\mathrm{Alpha}_r(P)$ 定义为闭覆盖 $\{D_p^r\}_{p\in P}$ 的神经：
>
> $$
> \mathrm{Alpha}_r(P) \coloneqq \mathcal{N}\bigl(\{D_p^r\}_{p\in P}\bigr).
> $$

由于 $D_p^r \subseteq V_p$，立即有 $\mathrm{Alpha}_r(P) \subseteq \mathcal{N}(\{V_p\}) = \mathrm{Del}(P)$，因此 $\mathrm{Alpha}_r(P)$ 天然嵌入于 ${\mathbb{R}}^d$ 中。为确立其拓扑保真性，需要代数拓扑中连接覆盖与单纯复形的经典工具。

> [!IMPORTANT] 定理 20.5（神经定理与 Alpha 复形同伦等价性）
> 1. **神经定理**（Nerve Theorem）：设 $\mathcal{U}=\{U_\alpha\}_{\alpha\in A}$ 是仿紧空间 $X$ 的开覆盖，或是 $X\subseteq{\mathbb{R}}^d$ 的有限闭凸集覆盖（更一般地，可三角剖分空间的有限子复形覆盖），并且是**好覆盖**：任意非空有限交 $\bigcap_{i=0}^k U_{\alpha_i}$ 皆可缩（同伦等价于一点）。则神经的几何实现 $|\mathcal{N}(\mathcal{U})|$ 与 $X$ 同伦等价：$|\mathcal{N}(\mathcal{U})| \simeq X$。（对一般闭覆盖，仅假设各交可缩并不足以保证结论。）
> 2. 对任意一般位置有限点集 $P\subset{\mathbb{R}}^d$ 与 $r\ge 0$，有同伦等价
>
> $$
> \bigl|\mathrm{Alpha}_r(P)\bigr| \simeq \bigcup_{p\in P} B_r(p).
> $$

**证明.** (2) 首先验证闭集族 $\{D_p^r\}_{p\in P}$ 精确覆盖并球 $U_r(P) = \bigcup_{p\in P} B_r(p)$：显然 $\bigcup_p D_p^r \subseteq U_r(P)$；反之对任意 $x\in U_r(P)$，取 $p_0 \in \arg\min_{p\in P}\|x-p\|$，则由 Voronoi 定义有 $x\in V_{p_0}$，且因 $x$ 落入某闭球 $B_r(q)$ 故 $\|x-p_0\|\le \|x-q\|\le r$，即 $x\in B_r(p_0)$，从而 $x\in D_{p_0}^r$。

其次，每个 $V_p$ 与 $B_r(p)$ 均为 ${\mathbb{R}}^d$ 中的闭凸集，故每个 $D_p^r = V_p\cap B_r(p)$ 及任意非空有限交 $\bigcap_{i=0}^k D_{p_i}^r$ 仍是欧氏空间中的非空闭凸集。任意非空凸集关于其中任一点作直线段形变收缩，皆可缩。直接应用神经定理(1)，立得 $|\mathrm{Alpha}_r(P)| = |\mathcal{N}(\{D_p^r\})| \simeq \bigcup_p D_p^r = \bigcup_p B_r(p)$。 $\blacksquare$

## 20.2 离散外微积分（DEC）、余切 Laplacian 与测地线热方法

光滑流形上的微积分建立在切向量、微分形式、外微分 $\mathrm{d}$ 与 Hodge 星 $*$ 四大支柱之上。离散外微积分（Discrete Exterior Calculus, DEC）的核心原则是**保结构离散化**：不直接用有限差分近似偏导数，而是把 $k$-形式离散化为在 $k$-单纯形上的积分（上链），从而使 $\mathrm{d}^2=0$、Stokes 定理与 Gauss–Bonnet 定理在任意粗糙网格上都精确成立。

### 20.2.1 单纯曲面、离散外微分与离散 Hodge 星

回忆**抽象单纯复形** $K$ 是有限顶点集 $V$ 上对取非空子集封闭的集合族，元素 $\sigma$（$|\sigma|=k+1$）称为 $k$-单纯形。对子集 $S\subseteq K$，定义其**星** $\mathrm{St}(S)\coloneqq\{\sigma\in K:\exists\tau\in S,\,\tau\subseteq\sigma\}$、**闭包** $\mathrm{Cl}(S)$（包含 $S$ 的最小子复形）及**链环** $\mathrm{Lk}(S)\coloneqq\mathrm{Cl}(\mathrm{St}(S))\setminus\mathrm{St}(\mathrm{Cl}(S))$。一个纯 $2$-维单纯复形 $K$ 称为（闭）**单纯曲面**，如果每个顶点的链环 $\mathrm{Lk}(v)$ 皆为一个单纯闭圈 $S^1$（若允许简单路径则为带边单纯曲面）。

为每个 $k$-单纯形 $\sigma$ 固定一个顶点置换等价类作为定向，记定向 $k$-单纯形集合为 $K_k$，以自由阿贝尔群 $C_k(K;{\mathbb{R}}) = {\mathbb{R}}^{|K_k|}$ 为 $k$-链空间。边缘算子 $\partial_k: C_k(K;{\mathbb{R}})\to C_{k-1}(K;{\mathbb{R}})$ 由

$$
\partial_k [v_0,\dots,v_k] = \sum_{j=0}^k (-1)^j [v_0,\dots,\widehat{v_j},\dots,v_k]
$$

给出，满足 $\partial_{k-1}\partial_k = 0$，其矩阵元素为相对定向关联数 $\pm 1, 0$。

> [!NOTE] 定义 20.6（离散 $k$-形式、离散外微分与离散 Hodge 星）
> 设 $K$ 为嵌入（或带内蕴分段欧氏度规）的定向 $n$-维单纯网格，$K^\star$ 为其正交外心对偶网格（每个原始 $k$-单纯形 $\sigma\in K_k$ 对应一个与之正交的对偶 $(n-k)$-胞腔 $\sigma^\star$）。
>
> 1. **离散 $k$-形式**空间定义为实上链空间 $\Omega^k_d(K) \coloneqq C^k(K;{\mathbb{R}}) = \operatorname{Hom}(C_k(K;{\mathbb{R}}),{\mathbb{R}})$。光滑 $k$-形式 $\omega$ 通过单纯形积分映射为离散 $k$-形式 $\hat{\omega}(\sigma) \coloneqq \int_\sigma \omega$（$0$-形式即顶点采样值 $\hat{f}(v)=f(v)$）。
> 2. **离散外微分** $\mathrm{d}_k: \Omega^k_d(K) \to \Omega^{k+1}_d(K)$ 定义为边缘算子的转置：$\mathrm{d}_k \coloneqq \partial_{k+1}^{\mathsf T}$，即对任意 $\hat{\omega}\in\Omega^k_d(K)$ 与 $\sigma\in K_{k+1}$，满足精确的**离散 Stokes 定理**
>
> $$
> \langle \mathrm{d}_k\hat{\omega},\, \sigma\rangle
>     \coloneqq \langle \hat{\omega},\, \partial_{k+1}\sigma\rangle. \tag{20.1}
> $$
>
>   特别地，由 $\partial_k\partial_{k+1}=0$ 立得精确恒等式 $\mathrm{d}_{k+1}\circ\mathrm{d}_k = 0$。
> 3. **对角离散 Hodge 星** $*_k: \Omega^k_d(K) \to \Omega^{n-k}_d(K^\star)$ 将原始 $k$-形式映为对偶 $(n-k)$-形式，定义为按对偶与原始胞腔体积比缩放的对角矩阵：
>
> $$
> (*_k \hat{\omega})(\sigma^\star) \coloneqq \frac{|\sigma^\star|}{|\sigma|}\,\hat{\omega}(\sigma),
>     \quad (*_k)_{ii} = \frac{|\sigma_i^\star|}{|\sigma_i|} \tag{20.2}
> $$
>
>   （约定 $0$-单纯形体积 $|v|\coloneqq1$）。

按 (20.1) 与 (20.2)，在二维定向三角网格（$n=2$）上，$0$-形式的离散余微分可写为 $\delta_1 = *_0^{-1} \mathrm{d}_0^{\mathsf T} *_1$，从而正定离散 Hodge–Laplacian 为

$$
\Delta_0 = \delta_1 \mathrm{d}_0 = *_0^{-1} \mathrm{d}_0^{\mathsf T} *_1 \mathrm{d}_0 = M^{-1} L,
$$

其中 $M \coloneqq *_0$ 为对角顶点对偶面积质量矩阵，$L \coloneqq \mathrm{d}_0^{\mathsf T} *_1 \mathrm{d}_0$ 为对称半正定刚度矩阵。

### 20.2.2 余切 Laplacian 的 DEC 与 FEM 双重推导

> [!IMPORTANT] 定理 20.7（二维余切 Laplacian 公式及 FEM 等价性）
> 设 $K$ 为二维定向三角网格（每条内部边 $e_{ij}$ 由两个三角形共享，其相对的两个内角记为 $\alpha_{ij}$ 与 $\beta_{ij}$）。则：
>
> 1. 在外心对偶网格下，每条对偶边 $e_{ij}^\star$ 垂直平分原始边 $e_{ij}$，且其有向长度比精确等于余切权重：
>
> $$
> \frac{|e_{ij}^\star|}{|e_{ij}|}
>     = \frac{1}{2}\bigl(\cot\alpha_{ij} + \cot\beta_{ij}\bigr). \tag{20.3}
> $$
>
>   由此，对称化离散 Laplacian $L = \mathrm{d}_0^{\mathsf T} *_1 \mathrm{d}_0$ 作用在顶点函数 $u\in\Omega^0_d(K)$ 上为
>
> $$
> (Lu)_i = \frac{1}{2}\sum_{j\sim i}\bigl(\cot\alpha_{ij} + \cot\beta_{ij}\bigr)(u_i - u_j). \tag{20.4}
> $$
> 2. $L$ 与分段线性有限元（Galerkin FEM）刚度矩阵 $S_{ij} = \int_{|K|}\langle\nabla\varphi_i,\nabla\varphi_j\rangle\,\mathrm{d} A$ 完全相等（其中 $\varphi_i$ 为顶点 $i$ 处的分段线性帽函数）。
> 3. 若 $K$ 为平面（或内蕴）Delaunay 三角剖分，则对一切内部边 $e_{ij}$ 有 $\cot\alpha_{ij}+\cot\beta_{ij}\ge 0$，从而离散调和函数 $Lu=0$ 严格满足离散极值原理。

**证明.** (1) 考虑以 $e_{ij}$ 为底边、顶角为 $\alpha_{ij}$ 的单个三角形 $T_1 = (v_i, v_j, v_k)$，设其外接圆心为 $c_1$、半径为 $R$，边 $e_{ij}$ 中点为 $m$。因 $c_1$ 到 $v_i, v_j$ 等距，故 $c_1 m \perp e_{ij}$。由圆周角定理，圆心角 $\angle v_i c_1 v_j = 2\alpha_{ij}$（若 $\alpha_{ij}<\frac{\pi}{2}$），于是直角三角形 $\triangle c_1 m v_i$ 中 $\angle v_i c_1 m = \alpha_{ij}$，进而

$$
\frac{|c_1 m|}{\frac{1}{2}|e_{ij}|} = \cot\alpha_{ij}
  \implies \frac{|c_1 m|}{|e_{ij}|} = \frac{1}{2}\cot\alpha_{ij}.
$$

当 $\alpha_{ij} > \frac{\pi}{2}$ 时，外心 $c_1$ 位于边 $e_{ij}$ 外侧，按外心连线定向取负有向距离 $-|c_1 m|$，而 $\angle v_i c_1 m = \pi-\alpha_{ij}$ 给出 $-\frac{|c_1 m|}{|e_{ij}|} = -\frac{1}{2}\cot(\pi-\alpha_{ij}) = \frac{1}{2}\cot\alpha_{ij}$，公式依然严格成立。对邻接的另一三角形 $T_2$（对角 $\beta_{ij}$）同理得 $\frac{|m c_2|}{|e_{ij}|} = \frac{1}{2}\cot\beta_{ij}$。相加即证 (20.3)。将 $(\mathrm{d}_0 u)_{ij} = u_j - u_i$ 代入 $L = \mathrm{d}_0^{\mathsf T} *_1 \mathrm{d}_0$，由于 $(\mathrm{d}_0^{\mathsf T}\eta)_i = \sum_{j\sim i}(-\eta_{ij})$（当边由 $i$ 指向 $j$），立得

$$
(Lu)_i = -\sum_{j\sim i} \frac{|e_{ij}^\star|}{|e_{ij}|}(u_j - u_i)
  = \frac{1}{2}\sum_{j\sim i}(\cot\alpha_{ij}+\cot\beta_{ij})(u_i-u_j).
$$

(2) 在单个三角形 $T = (p_i, p_j, p_k)$（面积为 $A$）上，帽函数 $\varphi_i$ 在 $p_i$ 取 $1$、在 $p_j, p_k$ 取 $0$，其常梯度垂直于对边 $e_{jk} = p_k - p_j$ 且大小等于高 $h_i$ 的倒数，即 $\nabla\varphi_i = \frac{1}{2A} e_{jk}^\perp$（其中 $v^\perp$ 为平面内逆时针旋转 $\frac{\pi}{2}$）。同理 $\nabla\varphi_j = \frac{1}{2A} e_{ki}^\perp$。由于旋转保持内积，

$$
\int_T \langle\nabla\varphi_i, \nabla\varphi_j\rangle\,\mathrm{d} A
  = \frac{A}{4A^2}\langle e_{jk}, e_{ki}\rangle
  = -\frac{|e_{jk}|\,|e_{ki}|\cos\theta_k}{4A},
$$

其中负号来自 $e_{jk} = p_k-p_j$ 指向 $p_k$ 而 $e_{ki} = p_i-p_k$ 离开 $p_k$。代入面积公式 $2A = |e_{jk}|\,|e_{ki}|\sin\theta_k$，精确约得

$$
\int_T \langle\nabla\varphi_i, \nabla\varphi_j\rangle\,\mathrm{d} A
  = -\frac{1}{2}\cot\theta_k.
$$

对共享边 $e_{ij}$ 的两三角形求和，非对角元 $S_{ij} = -\frac{1}{2}(\cot\alpha_{ij}+\cot\beta_{ij}) = L_{ij}$；又因 $\sum_j \varphi_j \equiv 1 \implies \sum_j S_{ij}=0$，对角元 $S_{ii} = -\sum_{j\neq i} S_{ij} = L_{ii}$，故 $S = L$。

(3) 利用三角恒等式

$$
\cot\alpha_{ij} + \cot\beta_{ij}
  = \frac{\sin(\alpha_{ij} + \beta_{ij})}{\sin\alpha_{ij}\sin\beta_{ij}}.
$$

在 Delaunay 剖分中，任意内部边均满足空外接圆准则 $\alpha_{ij}+\beta_{ij}\le\pi$，而 $\alpha_{ij},\beta_{ij}\in(0,\pi)$，故上式分子与分母均非负，权重 $w_{ij} \coloneqq \frac{1}{2}(\cot\alpha_{ij}+\cot\beta_{ij}) \ge 0$。若 $Lu = 0$，则对任意内部顶点 $i$ 有 $u_i = (\sum_{j\sim i} w_{ij} u_j)/(\sum_{j\sim i} w_{ij})$ 为邻点的凸组合，从而极值只能在边界上取到（或在连通闭网格上必为常数）。 $\blacksquare$

> [!WARNING] 钝角网格的负余切权与极值原理失效
> 若三角网格不是 Delaunay 剖分，某条内部边邻接的钝角满足 $\alpha_{ij} + \beta_{ij} > \pi$，则 $\sin(\alpha_{ij}+\beta_{ij}) < 0$，导致余切权重 $w_{ij} = \frac{1}{2}(\cot\alpha_{ij}+\cot\beta_{ij}) < 0$。此时虽然刚度矩阵 $L$ 仍然对称半正定（由有限元能量 $\int |\nabla u|^2\mathrm{d} A \ge 0$ 保证），但 $L$ 的非对角元不再全非正，失去了 $M$-矩阵结构：离散调和函数可能在内部出现超过边界最大值的虚假尖峰，隐式热方程 $(M+tL)u=u_0$ 甚至可能产生负温度。第 20.1 节的 Delaunay 边翻转正是消除负余切权、恢复离散极值原理的几何手段。

### 20.2.3 离散 Gauss–Bonnet 定理与测地线热方法

在闭定向单纯曲面 $K = (V,E,F)$ 上，沿顶点 $i$ 周围所有三角形的平展角之和衡量了该点偏离欧氏平面的程度，由此定义**离散 Gauss 曲率**（角亏）为

$$
K_i \coloneqq 2\pi - \sum_{f\in F:\, i\in f} \theta_{i,f},
$$

其中 $\theta_{i,f}$ 为三角形 $f$ 在顶点 $i$ 处的内角。

> [!IMPORTANT] 命题 20.8（离散 Gauss–Bonnet 定理）
> 对任意有限闭单纯曲面 $K = (V,E,F)$，全部顶点角亏之和精确等于 $2\pi$ 倍 Euler 示性数：
>
> $$
> \sum_{i\in V} K_i = 2\pi\bigl(|V| - |E| + |F|\bigr) = 2\pi\chi(K). \tag{20.5}
> $$

**证明.** 将所有顶点角亏求和并交换顶点与三角形的求和次序，利用每个平面三角形内角和为 $\pi$：

$$
\sum_{i\in V} K_i
  = \sum_{i\in V}\!\left(2\pi - \sum_{f\ni i}\theta_{i,f}\right)
  = 2\pi|V| - \sum_{f\in F}\sum_{i\in f}\theta_{i,f}
  = 2\pi|V| - \pi|F|.
$$

另一方面，因 $K$ 是闭单纯曲面，每条边恰好属于 $2$ 个三角形，每个三角形恰好有 $3$ 条边，按边–面关联双计数得 $3|F| = 2|E|$，即 $|F| = 2|E| - 2|F|$。代入上式立得

$$
\sum_{i\in V} K_i = 2\pi|V| - \pi(2|E| - 2|F|) = 2\pi(|V| - |E| + |F|) = 2\pi\chi(K),
$$

证毕。 $\blacksquare$

利用余切 Laplacian 还可将第 19.3 节的热核理论转化为计算任意弯曲三角网格全表面测地距离的高效算法——**测地线热方法**（Heat Method）。回忆黎曼流形上热核 $k_t(x,y)$ 满足 Varadhan 短时渐近公式：

$$
\operatorname{dist}_g(x,y) = \lim_{t\to 0^+}\sqrt{-4t\ln k_t(x,y)}.
$$

对固定源点 $p$，设 $u_t(x) = k_t(x,p)$ 为短时热分布，则当 $t\to 0^+$ 时（在 $p$ 的割迹之外）$\nabla u_t$ 的方向渐近地与真实测地距离函数 $\phi(x) = \operatorname{dist}_g(x,p)$ 的梯度方向反平行，而真实测地距离满足程函方程 $|\nabla\phi| = 1$。测地线热方法将非线性程函方程转化为两步线性稀疏方程求解：

1. **一步短时热扩散**：取时间步长 $t = h^2$（$h$ 为网格平均边长），求解隐式 Euler 热方程 $(M + t L) u = \delta_p$；
2. **归一化梯度场**：在每个三角形面片 $f$ 上计算分段线性函数 $u$ 的常梯度 $\nabla u|_f$，归一化得单位切向量场 $X|_f = -\nabla u / |\nabla u|$；
3. **Poisson 距离重建**：计算离散散度 $(\operatorname{div} X)_i = \frac{1}{2}\sum_{T\ni i}\bigl(\cot\theta_{k}\langle e_{ij},X_T\rangle + \cot\theta_{j}\langle e_{ik},X_T\rangle\bigr)$，求解稀疏对称线性方程 $L\phi = -\operatorname{div} X$（符号源于正定 $L=-\operatorname{div}\operatorname{grad}$），平移使 $\phi(p)=0$ 即得全网格测地距离。

预分解矩阵 $(M+tL)$ 与 $L$ 后，切换任意新源点只需线性时间回代，兼具速度与稳健性（习题 20.6 将在 $S^2$ 网格上直接编程验证）。

## 20.3 Vietoris–Rips 滤过、持续同调与稳定性定理

当数据仅以高维空间中的有限距离矩阵 $(P,d)$ 形式给出时，Delaunay 剖分面临维数灾难（规模达 $O(n^{\lceil d/2\rceil})$），此时拓扑数据分析（TDA）通过纯距离诱导的滤过复形与持续同调提取跨尺度稳健拓扑特征。

### 20.3.1 Čech 复形与 Vietoris–Rips 复形的夹逼关系

> [!NOTE] 定义 20.9（Čech 复形与 Vietoris–Rips 复形）
> 设 $P$ 为度量空间 $(M,d)$ 中的有限子集。
>
> 1. 对 $\varepsilon \ge 0$，**Čech 复形** $\check{C}_\varepsilon(P)$ 是闭度量球族 $\{B_\varepsilon(p)\}_{p\in P}$ 的神经：$\sigma=\{p_0,\dots,p_k\}\in \check{C}_\varepsilon(P) \iff \bigcap_{i=0}^k B_\varepsilon(p_i) \neq \emptyset$。
> 2. 对 $\delta \ge 0$，**Vietoris–Rips 复形** $\operatorname{VR}_\delta(P)$ 是以两两距离不超过 $\delta$ 的邻接图为 1-骨架所生成的团复形（flag complex）：
>
> $$
> \sigma \in \operatorname{VR}_\delta(P) \iff \forall p,q\in\sigma,\ d(p,q) \le \delta.
> $$

在欧氏空间中，由神经定理知 $|\check{C}_\varepsilon(P)| \simeq \bigcup_{p\in P} B_\varepsilon(p)$；然而判定高维多球公共交计算代价高昂。相比之下，$\operatorname{VR}_\delta(P)$ 仅依赖两两距离矩阵，且与 Čech 复形构成紧致的交织夹逼：

> [!IMPORTANT] 命题 20.10（Čech–Vietoris–Rips 夹逼定理）
> 对任意度量空间 $(M,d)$ 中的有限子集 $P$ 及任意 $\varepsilon \ge 0$，均有单纯复形包含关系
>
> $$
> \check{C}_\varepsilon(P) \subseteq \operatorname{VR}_{2\varepsilon}(P) \subseteq \check{C}_{2\varepsilon}(P). \tag{20.6}
> $$

**证明.** （左包含）设 $\sigma = \{p_0,\dots,p_k\}\in\check{C}_\varepsilon(P)$，则存在公共点 $x\in\bigcap_{i=0}^k B_\varepsilon(p_i)$。由三角不等式，对任意 $0\le i,j\le k$ 有

$$
d(p_i, p_j) \le d(p_i, x) + d(x, p_j) \le \varepsilon + \varepsilon = 2\varepsilon,
$$

故 $\sigma \in \operatorname{VR}_{2\varepsilon}(P)$。

（右包含）设 $\sigma = \{p_0,\dots,p_k\}\in\operatorname{VR}_{2\varepsilon}(P)$，则任意两点间距离至多为 $2\varepsilon$。特别地，取顶点 $p_0\in\sigma$，对一切 $i=0,\dots,k$ 皆有 $d(p_0, p_i) \le 2\varepsilon$，即 $p_0 \in \bigcap_{i=0}^k B_{2\varepsilon}(p_i) \neq \emptyset$，故 $\sigma \in \check{C}_{2\varepsilon}(P)$。 $\blacksquare$

### 20.3.2 持续同调、箭图分解与 $\mathbb{F}_2$ 列约简算法

固定系数域 $\mathbb{F}$（计算中常取 $\mathbb{F}_2$ 以免去定向符号）。给定有限单纯复形 $K$ 上的单调滤过函数 $f: K \to {\mathbb{R}}$（即 $\tau\subseteq\sigma \implies f(\tau)\le f(\sigma)$，如 Vietoris–Rips 直径函数 $f(\sigma)=\max_{u,v\in\sigma}d(u,v)$），按其取值 $a_1 < a_2 < \cdots < a_m$ 取出子水平复形 $K_i \coloneqq f^{-1}(-\infty, a_i]$，得到嵌套**滤过单纯复形**

$$
\emptyset = K_0 \subseteq K_1 \subseteq K_2 \subseteq \cdots \subseteq K_m = K.
$$

> [!NOTE] 定义 20.11（持续同调群、条形码与持续图）
> 对每个同调阶数 $k\ge 0$ 及 $0\le i \le j \le m$，记包含映射 $\iota^{i,j}: K_i \hookrightarrow K_j$ 诱导的线性映射为 $\iota_*^{i,j}: H_k(K_i;\mathbb{F}) \to H_k(K_j;\mathbb{F})$。
>
> 1. 第 $k$ 阶**持续同调群**定义为像空间 $H_k^{i,j} \coloneqq \operatorname{im}(\iota_*^{i,j})$，其维数 $\beta_k^{i,j} \coloneqq \dim_{\mathbb{F}} H_k^{i,j}$ 称为**持续 Betti 数**。
> 2. 令 $\beta_k^{i,m+1} \coloneqq 0$（代表最终存活类在 $a_{m+1}\coloneqq\infty$ 处结束），对 $1\le i < j \le m+1$ 定义在 $K_i$ 诞生并于进入 $K_j$ 时消亡的独立同调类重数为
>
> $$
> \mu_k^{i,j} \coloneqq \bigl(\beta_k^{i,j-1} - \beta_k^{i,j}\bigr)
>                  - \bigl(\beta_k^{i-1,j-1} - \beta_k^{i-1,j}\bigr).
> $$
> 3. 向量空间序列 $\mathbb{V} = \bigl(H_k(K_1)\xrightarrow{\iota_*^{1,2}} H_k(K_2)\to\cdots\to H_k(K_m)\bigr)$ 恰是 $A_m$ 型箭图的有限维 $\mathbb{F}$-表示（**持续模**）。由 Gabriel 箭图表示定理（参见卷三·第 4 章），$\mathbb{V}$ 存在唯一（不计顺序）的区间模直和分解：
>
> $$
> \mathbb{V} \cong \bigoplus_{1\le i < j \le m+1} \mathbb{I}[a_i, a_j)^{\oplus \mu_k^{i,j}},
> $$
>
>   其中区间模 $\mathbb{I}[a_i, a_j)$ 在 $[a_i, a_j)$ 上为 $\mathbb{F}$、其余位置为 $0$ 且内部转移为恒等。全部非零重数区间 $[a_i, a_j)$ 构成的多重集称为**持续条形码**（barcode）；将每个区间绘制为扩展平面 $({\mathbb{R}}\cup\{\infty\})^2$ 上的点 $(a_i, a_j)$，并附加上具有无穷重数的对角线 $\Delta = \{(x,x):x\in{\mathbb{R}}\}$，所得多重集称为**持续图** $\mathrm{Dgm}_k(f)$。

一个同调特征的**寿命**（persistence）定义为 $d - b$：远离对角线的长条（高寿命点）对应空间的真实大尺度拓扑特征，紧贴对角线的短条则通常源于采样噪声。

**标准 $\mathbb{F}_2$ 矩阵列约简算法**：将 $K$ 的所有单纯形按 $(f(\sigma), \dim\sigma)$ 升序排列为 $\sigma_1,\dots,\sigma_N$（保证任意面均排在共面之前），在 $\mathbb{F}_2$ 上构造 $N\times N$ 总边缘矩阵 $\partial$，其第 $j$ 列 $\partial_j$ 记录 $\partial\sigma_j$ 所含余维 $1$ 面的行指标。对任意非零列 $R_j$，记 $\mathrm{low}(j) \coloneqq \max\{i : R_{i,j} = 1\}$ 为该列最下方非零元行号（零列记 $\mathrm{low}(j) = \emptyset$）。令 $R \leftarrow \partial$，按 $j=1,2,\dots,N$ 从左到右扫描：

> 当列 $R_j$ 非零且存在 $j' < j$ 满足 $\mathrm{low}(j') = \mathrm{low}(j)$ 时，执行列加法 $R_j \leftarrow R_j + R_{j'} \pmod 2$（即行索引集合对称差），直至 $R_j$ 为零或 $\mathrm{low}(j)$ 与之前全部非零列互异。

算法终止后，$R = \partial V$（$V$ 为可逆上三角列变换阵，保持每个前 $j$ 列张成的边界子空间不变），且所有非零列的最低非零行号两两互异。由左向右的配对规则唯一确定全部持续图：

- 若 $\mathrm{low}(j) = i$，则单形 $\sigma_i$（记 $k=\dim\sigma_i$）为正单纯形（创造新 $k$-圈），$\sigma_j$（$\dim\sigma_j=k+1$）为负单纯形（恰将包含 $\sigma_i$ 且最晚诞生的 $k$-圈边界化），故产生有限持续对 $(f(\sigma_i), f(\sigma_j)) \in \mathrm{Dgm}_k(f)$（当 $f(\sigma_i)<f(\sigma_j)$ 时为非对角点）；
- 若第 $i$ 列化为零且 $i$ 未作为任何列的 $\mathrm{low}(j)$ 出现，则 $\sigma_i$ 产生永不消亡的本质持续对 $(f(\sigma_i), \infty) \in \mathrm{Dgm}_{\dim\sigma_i}(f)$。

### 20.3.3 瓶颈距离与持续同调稳定性定理

要让持续同调成为有噪数据上的可靠工具，必须量化数据微扰对持续图的影响。

> [!NOTE] 定义 20.12（瓶颈距离）
> 设 $D_1, D_2$ 为两个持续图（均包含无穷重数对角线 $\Delta$）。对任意两点 $p=(b_1,d_1),\, q=(b_2,d_2)$，定义其 $\ell_\infty$ 距离 $\|p-q\|_\infty \coloneqq \max(|b_1-b_2|, |d_1-d_2|)$（约定 $\infty-\infty=0$）。$D_1$ 与 $D_2$ 之间的**瓶颈距离**（bottleneck distance）定义为所有双射 $\gamma: D_1 \xrightarrow{\sim} D_2$ 上的极小极大匹配代价：
>
> $$
> d_{\mathrm{B}}(D_1, D_2) \coloneqq \inf_{\gamma:\, D_1\xrightarrow{\sim} D_2}
>   \sup_{p\in D_1} \|p - \gamma(p)\|_\infty. \tag{20.7}
> $$

注意每个有限点 $p=(b,d)$ 到对角线 $\Delta$ 的最近 $\ell_\infty$ 距离恰为其半寿命 $\frac{1}{2}(d-b)$（投影点为 $(\frac{b+d}{2}, \frac{b+d}{2})$）。因此若微扰引入一条极短的噪声条，双射 $\gamma$ 可将其以极小代价 $\frac{1}{2}(d-b)$ 直接配对到对角线上，而不会破坏全局距离。

> [!IMPORTANT] 定理 20.13（持续同调稳定性定理）
> 设 $f, g: K \to {\mathbb{R}}$ 是有限单纯复形 $K$ 上的两个单调滤过函数（或可三角化紧空间上的两个驯服函数），记 $\|f-g\|_\infty \coloneqq \max_{\sigma\in K}|f(\sigma)-g(\sigma)|$。则对一切阶数 $k\ge 0$，恒有
>
> $$
> d_{\mathrm{B}}\bigl(\mathrm{Dgm}_k(f),\, \mathrm{Dgm}_k(g)\bigr) \le \|f - g\|_\infty. \tag{20.8}
> $$
>
> 特别地，对同一指标集上具有不同距离矩阵 $d_X, d_Y$ 的有限度量点云 $X, Y$，其 Vietoris–Rips 持续图满足 $d_{\mathrm{B}}\bigl(\mathrm{Dgm}_k(\operatorname{VR}(X)), \mathrm{Dgm}_k(\operatorname{VR}(Y))\bigr) \le \max_{i,j}|d_X(i,j)-d_Y(i,j)|$。

**证明.** 给出通过**代数 $\delta$-交织**（$\delta$-interleaving）**与线性插值**的证明核心。记 $\delta \coloneqq \|f-g\|_\infty$。对任意实数 $t\in{\mathbb{R}}$，记子水平复形 $K_t^f = f^{-1}(-\infty, t]$、$K_t^g = g^{-1}(-\infty, t]$，并记 $\mathbb{U} = \{H_k(K_t^f;\mathbb{F})\}_{t\in{\mathbb{R}}}$ 与 $\mathbb{V} = \{H_k(K_t^g;\mathbb{F})\}_{t\in{\mathbb{R}}}$ 为对应的实参数持续模（内部转移映射记为 $u_s^t, v_s^t$）。

**第一步（诱导 $\delta$-交织）**：因对一切 $\sigma\in K$ 有 $|f(\sigma)-g(\sigma)|\le\delta$，故对所有 $t\in{\mathbb{R}}$ 均有包含关系 $K_t^f \subseteq K_{t+\delta}^g$ 与 $K_t^g \subseteq K_{t+\delta}^f$。包含映射在 $k$ 阶同调上诱导一族线性映射 $\Phi_t: \mathbb{U}_t \to \mathbb{V}_{t+\delta}$ 与 $\Psi_t: \mathbb{V}_t \to \mathbb{U}_{t+\delta}$，它们与内部转移交换，且由复合包含 $K_t^f \hookrightarrow K_{t+\delta}^g \hookrightarrow K_{t+2\delta}^f$ 及对称式自动满足

$$
\Psi_{t+\delta}\circ\Phi_t = u_t^{t+2\delta},
  \qquad
  \Phi_{t+\delta}\circ\Psi_t = v_t^{t+2\delta}
  \quad (\forall t\in{\mathbb{R}}).
$$

这正是持续模 $\mathbb{U}$ 与 $\mathbb{V}$ 之间的**$\delta$-交织**（代数交织距离 $d_I(\mathbb{U},\mathbb{V}) \le \delta$）。

**第二步（盒引理与单步匹配）**：对任意矩形区域 $R = [a,b]\times[c,d]$（$a<b<c<d$），记 $\mathrm{Dgm}(f)$ 中落入 $R$ 的点总数（计重数）为 $\#_R(f)$，令其 $\delta$-膨胀矩形为 $R^\delta \coloneqq [a-\delta, b+\delta]\times[c-\delta, d+\delta]$。利用交织映射的复合分解

$$
H_k(K_b^f) \xrightarrow{\Phi_b} H_k(K_{b+\delta}^g)
  \to H_k(K_{c-\delta}^g) \xrightarrow{\Psi_{c-\delta}} H_k(K_c^f),
$$

在商空间像维数上可得 $\#_R(f) \le \#_{R^\delta}(g)$（当 $b+\delta < c-\delta$ 时）；对区间分解中每个区间模而言，交织在有限条形码间诱导如下局部移动界：考虑线性插值族 $h_s \coloneqq (1-s)f + s g$（$s\in[0,1]$），则 $\|h_{s_1} - h_{s_2}\|_\infty = |s_1 - s_2|\,\delta$。由于 $K$ 有限，当 $s$ 在 $[0,1]$ 变动时，只有有限个临界时刻 $0 = s_0 < s_1 < \cdots < s_L = 1$ 会发生某两个单纯形的滤过值次序交换；在任意开区间 $(s_{r-1}, s_r)$ 内，单纯形排列顺序保持恒定，故 $\mathbb{F}_2$ 列约简产生的生灭配对索引 $(\sigma_i, \sigma_j)$ 恒定不变，每个持续点 $(h_s(\sigma_i), h_s(\sigma_j))$ 随 $s$ 线性连续移动，其 $\ell_\infty$ 位移严格受控于

$$
\max\bigl(|h_{s_r}(\sigma_i)-h_{s_{r-1}}(\sigma_i)|,\,
            |h_{s_r}(\sigma_j)-h_{s_{r-1}}(\sigma_j)|\bigr)
  \le \|h_{s_r}-h_{s_{r-1}}\|_\infty = (s_r - s_{r-1})\delta.
$$

而在相邻单纯形恰好发生值相等（次序交换）的临界点 $s_r$ 处，任何交换前后的两套配对仅对应重数相同、坐标重合的点集（至多将零寿命点与对角线互换），故瓶颈距离在该点连续。按三角不等式沿分段路径求和：

$$
d_{\mathrm{B}}\bigl(\mathrm{Dgm}_k(f),\mathrm{Dgm}_k(g)\bigr)
  \le \sum_{r=1}^L d_{\mathrm{B}}\bigl(\mathrm{Dgm}_k(h_{s_{r-1}}),\mathrm{Dgm}_k(h_{s_r})\bigr)
  \le \sum_{r=1}^L (s_r - s_{r-1})\delta = \delta.
$$

对于 Vietoris–Rips 滤过，滤过函数 $f_X(\sigma) = \max_{i,j\in\sigma} d_X(i,j)$ 与 $f_Y(\sigma) = \max_{i,j\in\sigma} d_Y(i,j)$ 在完全单纯复形 $2^V\setminus\{\emptyset\}$ 上满足 $\|f_X - f_Y\|_\infty = \max_{i,j}|d_X(i,j)-d_Y(i,j)|$，直接代入即得推论。 $\blacksquare$

> [!NOTE] 从连续流形到离散网格与点云数据的统一语法
> 回顾全卷二十章的理论演进，光滑几何、代数拓扑与本章的离散计算理论并非割裂的三套语言，而是同一套结构在不同尺度与载体上的投影：
>
> - **外微积分 $\leftrightarrow$ DEC**：第 3 章的光滑外微分 $\mathrm{d}$ 与 Stokes 公式在离散单纯复形中严格对应边缘转置 $\mathrm{d}_k=\partial_{k+1}^{\mathsf T}$ 与上链配对，无需网格趋近于零便自动保持 $\mathrm{d}^2=0$ 与同调结构。
> - **Hodge–Laplacian 与热核 $\leftrightarrow$ 余切矩阵与测地热方法**：第 17 章的 Hodge 理论与第 19 章的热核渐近，通过外心对偶 Hodge 星落脚为二维三角网格上的余切刚度矩阵 $L$；而 Delaunay 剖分的空外接圆准则恰是保证离散极值原理成立的几何桥梁。
> - **单纯同调与 Morse 滤过 $\leftrightarrow$ 持续同调与稳定条形码**：第 10 章的同调群、第 17 章的 Morse 子水平集滤过与卷三·第 4 章的 $A_n$ 箭图 Gabriel 区间分解定理在持续同调中汇合，再由瓶颈距离稳定性定理赋予拓扑不变量抵抗噪声的定量保障。

## 20.4 几何拓扑镜像：圆盘余切谱、VR 持续同调与稳定性验证

本节给出两段自包含的 `numpy`/`scipy` 代码实验：(1) 在单位圆盘采样点上构造 Delaunay 三角剖分，组装稀疏余切 Laplacian 刚度矩阵 $L$ 与质量矩阵 $M$，求解齐次 Dirichlet 广义特征值问题 $L\phi = \lambda M\phi$，与精确第一类 Bessel 函数零点平方 $j_{m,n}^2$ 对比；(2) 对带高斯噪声的圆环点云及其微扰副本，从零实现 Vietoris–Rips 滤过与 $\mathbb{F}_2$ 标准列约简持续同调算法，并用二分图最大匹配求精确瓶颈距离，验证稳定性上界 $d_{\mathrm{B}} \le \max|d_X - d_Y|$。（注：在百万级单纯形的大规模工程计算中，亦可借助 `PyDEC`、`Ripser` 或 `Gudhi` 等专用库加速同款流水线。）

——

#### 数值与代码镜像：Delaunay 余切特征值谱与自包含 F2 持续同调

```python
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import lil_matrix, diags, csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.special import jn_zeros
from scipy.sparse.csgraph import maximum_bipartite_matching

# 实验 1: 单位圆盘 Delaunay 剖分与余切 Laplacian 谱验证
def cross2(u, v):
    return u[0] * v[1] - u[1] * v[0]

def disk_points(nr=18):
    pts = [[0.0, 0.0]]
    for k in range(1, nr + 1):
        r = k / nr
        th = np.linspace(0, 2 * np.pi, 6 * k, endpoint=False)
        for a in th:
            pts.append([r * np.cos(a), r * np.sin(a)])
    return np.array(pts)

def cotan_laplacian(pts, tris):
    n = len(pts)
    L = lil_matrix((n, n), dtype=float)
    M = np.zeros(n, dtype=float)
    for i, j, k in tris:
        pi, pj, pk = pts[i], pts[j], pts[k]
        area = 0.5 * abs(cross2(pj - pi, pk - pi))
        M[[i, j, k]] += area / 3.0
        for a, b, c in [(i, j, k), (j, k, i), (k, i, j)]:
            u, v = pts[a] - pts[c], pts[b] - pts[c]
            cot = np.dot(u, v) / abs(cross2(u, v))
            w = 0.5 * cot
            L[a, b] -= w; L[b, a] -= w
            L[a, a] += w; L[b, b] += w
    return L.tocsc(), diags(M, format='csc')

pts = disk_points(nr=18)
tri = Delaunay(pts)
L, M = cotan_laplacian(pts, tri.simplices)
inner = np.where(np.linalg.norm(pts, axis=1) < 1.0 - 1e-9)[0]
L_in = L[inner][:, inner]
M_in = M[inner][:, inner]
evals, _ = eigsh(L_in, k=6, M=M_in, sigma=0.0, which='LM')
evals = np.sort(evals)

j0 = jn_zeros(0, 2)**2
j1 = jn_zeros(1, 1)**2
j2 = jn_zeros(2, 1)**2
exact = np.sort([j0[0], j1[0], j1[0], j2[0], j2[0], j0[1]])
print(f'Disk mesh: |V|={len(pts)}, |F|={len(tri.simplices)}')
for idx, (num, ex) in enumerate(zip(evals, exact), 1):
    rel = abs(num - ex) / ex
    print(f'  lam{idx}: num={num:8.4f}, exact={ex:8.4f}, '
          f'rel={rel:.3%}')

# 实验 2: Vietoris-Rips 滤过与 F2 持续同调及稳定性验证
def vr_persistence(X, eps_max=1.75):
    n = len(X)
    D = np.linalg.norm(X[:, None] - X[None, :], axis=-1)
    simplices = [(0.0, 0, (i,)) for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if D[i, j] <= eps_max:
                simplices.append((float(D[i, j]), 1, (i, j)))
    for i in range(n):
        for j in range(i + 1, n):
            if D[i, j] > eps_max:
                continue
            for k in range(j + 1, n):
                val = float(max(D[i, j], D[j, k], D[i, k]))
                if val <= eps_max:
                    simplices.append((val, 2, (i, j, k)))
    simplices.sort()
    idx_map = {s[2]: i for i, s in enumerate(simplices)}
    low_col, paired = {}, set()
    dgm = {0: [], 1: []}
    for j, (val, dim, s) in enumerate(simplices):
        col = set() if dim == 0 else {
            idx_map[s[:m] + s[m+1:]] for m in range(dim + 1)
        }
        while col:
            lo = max(col)
            if lo in low_col:
                col ^= low_col[lo]
            else:
                low_col[lo] = col
                bv, bd, _ = simplices[lo]
                paired.add(lo); paired.add(j)
                if bd in dgm and val > bv:
                    dgm[bd].append((bv, val))
                break
    for i, (val, dim, _) in enumerate(simplices):
        if i not in paired and dim in dgm:
            dgm[dim].append((val, np.inf))
    return dgm, D

def bottleneck_dist(d1, d2):
    A = [p for p in d1 if np.isfinite(p[1])]
    B = [p for p in d2 if np.isfinite(p[1])]
    nA, nB = len(A), len(B)
    if nA == 0 and nB == 0:
        return 0.0
    N = nA + nB
    cost = np.zeros((N, N))
    for i, (b1, e1) in enumerate(A):
        for j, (b2, e2) in enumerate(B):
            cost[i, j] = max(abs(b1 - b2), abs(e1 - e2))
        cost[i, nB:] = 0.5 * (e1 - b1)
    for j, (b2, e2) in enumerate(B):
        cost[nA:, j] = 0.5 * (e2 - b2)
    cands = np.unique(cost)
    lo, hi = 0, len(cands) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        adj = csr_matrix(cost <= cands[mid])
        m = maximum_bipartite_matching(adj, perm_type='column')
        if np.all(m >= 0):
            hi = mid
        else:
            lo = mid + 1
    return float(cands[lo])

rng = np.random.default_rng(7)
th = np.linspace(0, 2 * np.pi, 32, endpoint=False)
X = np.column_stack([np.cos(th), np.sin(th)])
X += rng.normal(0.0, 0.10, size=X.shape)
Y = X + rng.uniform(-0.04, 0.04, size=X.shape)

dgmX, DX = vr_persistence(X, eps_max=1.75)
dgmY, DY = vr_persistence(Y, eps_max=1.75)
h1X = sorted(dgmX[1], key=lambda p: p[1]-p[0], reverse=True)
h1Y = sorted(dgmY[1], key=lambda p: p[1]-p[0], reverse=True)
d_inf = float(np.max(np.abs(DX - DY)))
d_b0 = bottleneck_dist(dgmX[0], dgmY[0])
d_b1 = bottleneck_dist(dgmX[1], dgmY[1])
print('H1 X:', [(round(b, 4), round(d, 4)) for b, d in h1X])
print('H1 Y:', [(round(b, 4), round(d, 4)) for b, d in h1Y])
print(f'dB0={d_b0:.4f}, dB1={d_b1:.4f} <= d_inf={d_inf:.4f}')
```

——

代码实际运行结果如表 20.1 及下述分析所示：

**表 20.1：单位圆盘 Delaunay 网格（$|V|=1027,\,|F|=1944$）余切特征值与 Bessel 零点平方对比**

| 模态序号 | Bessel 指标 | 离散特征值 $\lambda_k^{\mathrm{num}}$ | 解析精确值 $j_{m,n}^2$ | 相对误差 | 重数结构 |
| --- | --- | --- | --- | --- | --- |
| 1 | $j_{0,1}^2$ | $5.7737$ | $5.7832$ | $0.164\%$ | 单重基频 |
| 2,\,3 | $j_{1,1}^2$ | $14.6341$ | $14.6820$ | $0.326\%$ | 二重简并 |
| 4,\,5 | $j_{2,1}^2$ | $26.2243$ | $26.3746$ | $0.570\%$ | 二重简并 |
| 6 | $j_{0,2}^2$ | $30.2205$ | $30.4713$ | $0.823\%$ | 单重径向 |

- **圆盘余切谱精度**：仅使用 $1027$ 个顶点的 Delaunay 剖分，余切 Laplacian 即以低于 $0.83\%$ 的相对误差还原了前 $6$ 个 Dirichlet 特征值，并精确保持了 $j_{1,1}^2$ 与 $j_{2,1}^2$ 的二重对称简并。
- **噪声圆环的持续同调与稳定性**：对含高斯噪声（$\sigma=0.10$）的 $32$ 点圆环采样 $X$，算法自动提取出 $31$ 条有限 $H_0$ 连通分支合并条（最长寿命 $0.4081$）与 $1$ 条本质 $H_0$ 无穷条，而在 $H_1$ 中清晰分离出唯一的真环特征 $(0.5009,\, 1.6154)$（寿命高达 $1.1145$）。对施加均匀微扰后的点云 $Y$（$\max|d_X-d_Y| = 0.0966$），其 $H_1$ 持续图为 $\{(0.4734,\, 1.6149),\ (0.3920,\, 0.3986)\}$——微扰虽引入一条寿命仅 $0.0066$ 的噪声伪环，但瓶颈距离自动将其配对至对角线（代价 $0.0033$），最终实测 $d_{\mathrm{B}}(H_0)=0.0393$、$d_{\mathrm{B}}(H_1)=0.0275$，二者皆严格小于稳定性上界 $0.0966$。

## 本章习题

1. **20.1** **[基础]**  考虑平面上的四个点 $p_1=(0,0),\ p_2=(2,0),\ p_3=(2,1),\ p_4=(0,1+\varepsilon)$。当 $\varepsilon=0$ 时，四点共圆，指出此时两种三角剖分的最小角与 Voronoi 图；当 $\varepsilon = 0.2$ 时，检验哪条对角线满足空外接圆准则（构成唯一 Delaunay 三角剖分），并计算边翻转前后六个内角中的最小角变化。
2. **20.2** **[基础]**  设 $T = (p_1, p_2, p_3)$ 为平面上的逆时针定向三角形，面积为 $A$，令 $\varphi_1,\varphi_2,\varphi_3$ 为三个顶点处的分段线性帽函数。直接用重心坐标证明 $\nabla\varphi_1 = \frac{1}{2A}(p_3-p_2)^\perp$（顺时针/逆时针方向须指明），并验证 $\int_T \langle\nabla\varphi_1,\nabla\varphi_2\rangle\,\mathrm{d} A = -\frac{1}{2}\cot\theta_3$ 与 $\int_T |\nabla\varphi_1|^2\,\mathrm{d} A = \frac{1}{2}(\cot\theta_2 + \cot\theta_3)$。
3. **20.3** **[进阶]**  设 $K = (V,E,F)$ 为带边界的有限定向单纯曲面（边界 $\partial K$ 由若干条闭折线环组成，内部顶点的链环为闭圈，边界顶点的链环为简单路径）。对内部顶点 $v\in\mathrm{int}(K)$ 仍定义角亏 $K_v = 2\pi - \sum_{f\ni v}\theta_{v,f}$，对边界顶点 $v\in\partial K$ 定义离散测地曲率 $k_g(v) \coloneqq \pi - \sum_{f\ni v}\theta_{v,f}$。通过边–面双计数证明带边离散 Gauss–Bonnet 定理：

$$
\sum_{v\in\mathrm{int}(K)} K_v + \sum_{v\in\partial K} k_g(v) = 2\pi\chi(K).
$$
4. **20.4** **[进阶]**  设 $P=\{p_1,p_2,p_3\}\subset{\mathbb{R}}^2$ 为边长为 $1$ 的正三角形的三个顶点。显式写出所有 $\varepsilon\ge 0$ 下的 Čech 复形 $\check{C}_\varepsilon(P)$ 与 Vietoris–Rips 复形 $\operatorname{VR}_\varepsilon(P)$，指出 $2$-单纯形 $\{p_1,p_2,p_3\}$ 分别在何临界阈值出现，从而检验命题 20.10 的夹逼关系 $\check{C}_\varepsilon(P) \subseteq \operatorname{VR}_{2\varepsilon}(P) \subseteq \check{C}_{2\varepsilon}(P)$（并说明为何在欧氏平面上右端因子 $2$ 可由 Jung 定理改进为 $\frac{2}{\sqrt{3}}$，但对一般抽象度量空间不可改进）。
5. **20.5** **[挑战]**  考虑由 $4$ 个顶点 $\{0,1,2,3\}$（滤过值皆为 $0$）、$5$ 条边及 $2$ 个三角形构成的滤过单纯复形 $K$，滤过值依次为 $e_{01}:1,\ e_{12}:1,\ e_{23}:2,\ e_{30}:2,\ e_{02}:3,\ t_{012}:4,\ t_{023}:5$。(a) 写出该滤过在 $\mathbb{F}_2$ 上的边缘矩阵 $\partial_1$ 与 $\partial_2$，手动逐步执行标准列约简算法，标出每个非零列的 $\mathrm{low}(j)$ 及全部生灭配对，写出完整的 $H_0$ 与 $H_1$ 持续图；(b) 若将对角边 $e_{02}$ 的滤过值由 $3$ 微扰至 $3.4$（其余单形值不变），重新求出新的 $H_1$ 持续图，计算新旧 $H_1$ 持续图之间的精确瓶颈距离 $d_{\mathrm{B}}$，并与定理 20.13 的上界 $\|f-g\|_\infty = 0.4$ 对比。
6. **20.6** **[编程]**  利用自包含的 `numpy`/`scipy` 代码，在单位球面 $S^2$ 的 $2, 3, 4$ 级正八面体细分网格上实现第 20.2 节的测地线热方法（Heat Method）：以北极点 $p_0=(0,0,1)$ 为源点，组装余切 Laplacian $L$ 与质量矩阵 $M$，取 $t=h^2$（$h$ 为平均边长）依次求解隐式热方程 $(M+tL)u=\delta_{p_0}$、归一化面梯度 $X=-\nabla u/|\nabla u|$ 与稀疏 Poisson 方程 $L\phi = -\operatorname{div} X$，将所得测地距离 $\phi$ 与解析大圆距离 $\arccos(z)$ 对比，报告各层级网格的平均误差、最大误差与南极点逼近值。
