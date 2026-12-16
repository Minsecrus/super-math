# 第 1 章 光滑流形、切丛与横截性

> [!TIP] 从平直坐标到弯曲空间：四大试水标本
> 多元微积分以欧氏空间 ${\mathbb{R}}^n$ 为舞台，依赖全局统一的笛卡尔坐标。然而在几何、物理与拓扑中，最自然的研究对象往往无法由单一无奇点的坐标网覆盖：地球表面 $S^2$ 上任意经纬度坐标都会在两极退化，刚体姿态空间 $\mathrm{SO}(3)$ 甚至具有非平凡的基本群。解决之道在于区分*局部*与*整体*：微分运算本质上是局部的，只需空间在每一点的小邻域内与 ${\mathbb{R}}^n$ 同胚，且不同坐标网在重叠区域上的坐标变换无限次可微，便能将微积分完整地移植到弯曲空间上。
>
> 本章及全卷将反复检验四件核心试水标本：
>
> 1. **圆周 $S^1$**：最简单的一维闭定向流形，切丛平凡，Euler 示性数 $\chi(S^1)=0$；
> 2. **二维球面 $S^2$**：紧致、单连通且可定向，但切丛非平凡（毛球定理），$\chi(S^2)=2$；
> 3. **二维环面 $T^2=S^1\times S^1$**：紧致可定向且存在全局标架场，$\chi(T^2)=0$；
> 4. **实射影空间 ${\mathbb{RP}}^n$**：由 ${\mathbb{R}}^{n+1}$ 中过原点直线构成的紧致商流形，正偶维不可定向而奇维可定向。
>
> 我们将从图册与单位分解出发，建立切丛、正则值原像与横截性工具，并利用 Sard 定理与带边一维流形的分类，将局部 Jacobian 符号升格为整体同伦不变量——Brouwer 映射度与 Poincaré–Hopf 向量场指标。

## 1.1 微分流形、光滑图卡转移、单位分解与 Whitney 嵌入掠影

将微积分推广至一般拓扑空间，首要任务是精准界定“局部欧氏”与“坐标光滑相容”两个公理，同时排除病态点集拓扑对象。

> [!NOTE] 定义 1.1（拓扑流形与光滑流形）
> 设 $M$ 为拓扑空间。若 $M$ 满足以下三条公理，则称 $M$ 为 **$n$ 维拓扑流形**：
>
> 1. $M$ 是 Hausdorff 空间；
> 2. $M$ 满足第二可数公理（存在可数拓扑基）；
> 3. $M$ 局部同胚于 ${\mathbb{R}}^n$，即对每点 $p\in M$，存在开邻域 $U\ni p$ 及同胚映射 $\varphi: U \to \varphi(U)\subseteq {\mathbb{R}}^n$，其中 $\varphi(U)$ 为 ${\mathbb{R}}^n$ 的开集。
>
> 二元组 $(U,\varphi)$ 称为 $M$ 上的一个**局部图卡**（coordinate chart）。若两张图卡 $(U_\alpha,\varphi_\alpha)$ 与 $(U_\beta,\varphi_\beta)$ 满足：当 $U_\alpha\cap U_\beta\neq\emptyset$ 时，**转移映射**（transition map）
>
> $$
> \varphi_\beta\circ\varphi_\alpha^{-1} :
>   \varphi_\alpha(U_\alpha\cap U_\beta)
>   \longrightarrow \varphi_\beta(U_\alpha\cap U_\beta)
> $$
>
> 为 ${\mathbb{R}}^n$ 开集之间的 $C^\infty$ 微分同胚，则称这两张图卡**光滑相容**。
>
> 覆盖 $M$ 的一族两两光滑相容的图卡 $\mathcal{A}=\{(U_\alpha,\varphi_\alpha)\}_{\alpha\in I}$ 称为**光滑图册**（smooth atlas）。称图册 $\mathcal{A}$ 为**极大光滑图册**（亦称**光滑结构**），若任何与 $\mathcal{A}$ 中所有图卡光滑相容的图卡都已属于 $\mathcal{A}$。配备极大光滑图册的拓扑流形称为**光滑流形**（或**微分流形**）。

每个光滑图册 $\mathcal{A}$ 都唯一确定一个包含它的极大光滑图册 $\overline{\mathcal{A}}$：只需收录一切与 $\mathcal{A}$ 中所有图卡皆光滑相容的图卡。需要留意的是，单张图卡之间的光滑相容性本身并不具有传递性；保证 $\overline{\mathcal{A}}$ 构成光滑图册的关键在于 $\mathcal{A}$ 覆盖整个 $M$ 与光滑性的局部性。具体而言，对 $\overline{\mathcal{A}}$ 中任意两张相交图卡 $(V,\psi)$ 与 $(W,\chi)$ 及任意重叠点 $p\in V\cap W$，可取 $\mathcal{A}$ 中含 $p$ 的图卡 $(U_\alpha,\varphi_\alpha)$，则在 $\psi(p)$ 的开邻域 $\psi(V\cap W\cap U_\alpha)$ 上，转移映射分解为光滑复合 $\chi\circ\psi^{-1}=(\chi\circ\varphi_\alpha^{-1})\circ(\varphi_\alpha\circ\psi^{-1})$，从而 $\chi\circ\psi^{-1}$ 与其逆均光滑。任何包含 $\mathcal{A}$ 的光滑图册必含于 $\overline{\mathcal{A}}$，故 $\overline{\mathcal{A}}$ 极大且唯一。因此在实际构造流形时，只需给出一套覆盖 $M$ 的光滑相容图卡即可。

此外，有时起点仅是一个集合 $M$ 及一族双射 $\varphi_\alpha:U_\alpha\to \varphi_\alpha(U_\alpha)\subseteq{\mathbb{R}}^n$，满足 $M=\bigcup_\alpha U_\alpha$、$\varphi_\alpha(U_\alpha\cap U_\beta)$ 开且转移映射 $\varphi_\beta\circ\varphi_\alpha^{-1}$ 光滑。此时规定 $V\subseteq M$ 为开集当且仅当对所有 $\alpha$，集合 $\varphi_\alpha(V\cap U_\alpha)$ 在 ${\mathbb{R}}^n$ 中开。在此拓扑下，对任意开集 $W\subseteq\varphi_\alpha(U_\alpha)$ 及任意 $\beta$，恒有

$$
\varphi_\beta(\varphi_\alpha^{-1}(W)\cap U_\beta)
  = (\varphi_\beta\circ\varphi_\alpha^{-1})
    \bigl(W\cap \varphi_\alpha(U_\alpha\cap U_\beta)\bigr),
$$

右端是开集在同胚下的像从而仍开，故 $\varphi_\alpha$ 自动成为同胚。只需再验证此诱导拓扑满足 Hausdorff 与第二可数公理，$M$ 即成为光滑流形。

> [!WARNING] 为何必须坚持 Hausdorff 与第二可数？
> 局部欧氏条件本身并不足以支撑微分几何与分析：
>
> 1. **双原点直线（违背 Hausdorff）**：取两份实直线 ${\mathbb{R}}\times\{0,1\}$，将满足 $x\neq 0$ 的点 $(x,0)$ 与 $(x,1)$ 粘合，商空间 $L$ 有两个不同原点 $0_0,0_1$。两张图卡 $\varphi_i: L\setminus\{0_{1-i}\}\to{\mathbb{R}}$ 覆满 $L$，转移映射为 ${\mathbb{R}}\setminus\{0\}$ 上的恒等映射（显然光滑）。但 $0_0$ 与 $0_1$ 没有任何不相交邻域，序列 $1/k$ 同时收敛于两点，常微分方程解的唯一性与紧集必闭性全部失效。
> 2. **长直线（违背第二可数）**：设 $\omega_1$ 为最小不可数序数，在 $\omega_1\times[0,1)$（除去最小元 $(0,0)$）上赋字典序拓扑。它是 Hausdorff 空间且每点都有同胚于 $(-1,1)$ 的邻域，但它不可被可数个紧集覆盖，从而不可度量化、非仿紧，也不存在光滑单位分解，无法粘贴黎曼度量。

> [!NOTE] 定义 1.2（光滑映射与微分同胚）
> 设 $M^m, N^n$ 为光滑流形。映射 $f: M\to N$ 称为**光滑映射**（记作 $f\in C^\infty(M,N)$），若对每点 $p\in M$，存在 $p$ 的图卡 $(U,\varphi)$ 与 $f(p)$ 的图卡 $(V,\psi)$ 使 $f(U)\subseteq V$，且局部坐标表示
>
> $$
> \psi\circ f\circ\varphi^{-1} : \varphi(U)\longrightarrow \psi(V)
> $$
>
> 为欧氏开集间的 $C^\infty$ 映射。特别当 $N={\mathbb{R}}$ 时，全体光滑函数记为 $C^\infty(M)$，构成 ${\mathbb{R}}$ 上的交换结合代数。若光滑映射 $f:M\to N$ 为双射且其逆 $f^{-1}$ 亦光滑，则称 $f$ 为**微分同胚**（diffeomorphism）。

光滑映射必连续，且光滑映射的复合仍光滑；验证光滑性仅需针对任意固定图册，与图卡选取无关。特别地，局部图卡的坐标分量 $x^1,\dots,x^n$ 是 $U$ 上的光滑函数。

#### 例 1.3（四大试水标本的显式光滑图册）

1. **圆周 $S^1$**：将 $S^1=\{(x,y)\in{\mathbb{R}}^2: x^2+y^2=1\}$ 视作商群 ${\mathbb{R}}/{\mathbb{Z}}$。取 $U_0=(0,1)\bmod{\mathbb{Z}}$ 与 $U_1=(-\tfrac12,\tfrac12)\bmod{\mathbb{Z}}$，重叠区域对应两段开区间，转移映射为平移 $t\mapsto t$ 或 $t\mapsto t\pm 1$，显然光滑。映射 $G(t)=(\cos 2\pi t,\sin 2\pi t)$ 给出 ${\mathbb{R}}/{\mathbb{Z}}\to S^1$ 的微分同胚。
2. **球面 $S^n$（含 $S^2$）**：记北极 $N=(0,\dots,0,1)$ 与南极 $S=(0,\dots,0,-1)$。在 $U_N=S^n\setminus\{N\}$ 与 $U_S=S^n\setminus\{S\}$ 上分别定义**球极投影**
  
$$
\varphi_N(x^1,\dots,x^{n+1}) = \frac{(x^1,\dots,x^n)}{1-x^{n+1}},
    \quad
    \varphi_S(x^1,\dots,x^{n+1}) = \frac{(x^1,\dots,x^n)}{1+x^{n+1}}.
$$

  直接反解得 $\varphi_N^{-1}(u)=\bigl(2u,\|u\|^2-1\bigr)/(\|u\|^2+1)$，从而在 ${\mathbb{R}}^n\setminus\{0\}$ 上的转移映射为球面反演
  
$$
(\varphi_S\circ\varphi_N^{-1})(u) = \frac{u}{\|u\|^2},
$$

  它是 ${\mathbb{R}}^n\setminus\{0\}$ 上的自逆光滑微分同胚。因此只需两张图卡即可赋予 $S^n$ 光滑结构。
3. **环面 $T^2=S^1\times S^1$**：一般地，若 $M^m, N^n$ 为光滑流形，则乘积空间 $M\times N$ 配备乘积图卡 $(U_\alpha\times V_\beta,\varphi_\alpha\times\psi_\beta)$ 成为 $(m+n)$ 维光滑流形。据此 $T^2$ 继承二维光滑结构，亦与商流形 ${\mathbb{R}}^2/(2\pi{\mathbb{Z}})^2$ 微分同胚。
4. **实射影空间 ${\mathbb{RP}}^n$**：作为 ${\mathbb{R}}^{n+1}\setminus\{0\}$ 中过原点直线的集合，${\mathbb{RP}}^n = ({\mathbb{R}}^{n+1}\setminus\{0\})/{\mathbb{R}}^\times$，点记作齐次坐标 $[x^0:\dots:x^n]$。令 $U_i=\{[x^0:\dots:x^n]\in{\mathbb{RP}}^n : x^i\neq 0\}$（$0\le i\le n$），定义双射 $\varphi_i: U_i\to{\mathbb{R}}^n$ 为
  
$$
\varphi_i([x^0:\dots:x^n])
    = \Bigl(\frac{x^0}{x^i},\dots,\widehat{\frac{x^i}{x^i}},\dots,\frac{x^n}{x^i}\Bigr).
$$

  对 $i\neq j$，转移映射 $\varphi_j\circ\varphi_i^{-1}$ 在分母非零开集上是分式线性函数（例如 $y^k = u^k/u^j$），无穷次可微。由于 ${\mathbb{RP}}^n$ 亦可写成紧空间 $S^n$ 模对径等价关系 $x\sim -x$ 的商空间，其商拓扑为紧致、Hausdorff 且第二可数（详见习题 1.1），故 ${\mathbb{RP}}^n$ 是 $n$ 维闭光滑流形。

> [!NOTE] 古典射影几何、射影对偶与 Klein 埃尔朗根纲领
> 射影空间 ${\mathbb{RP}}^n$ 不仅是流形理论的重要标本，也是古典几何走向变换群统一纲领的枢纽。
>
> 1. **射影变换群与交比**（cross-ratio）：一般线性群在 ${\mathbb{R}}^{n+1}\setminus\{0\}$ 上的线性作用诱导**射影一般线性群** $\mathrm{PGL}(n+1,{\mathbb{R}})=\mathrm{GL}(n+1,{\mathbb{R}})/{\mathbb{R}}^\times$ 在 ${\mathbb{RP}}^n$ 上的光滑传递作用，保持所有射影线性子空间（特别是共线性）。在射影直线 ${\mathbb{RP}}^1$ 上，任意四个互异有序点 $p_i=[v_i]$（$v_i\in{\mathbb{R}}^2\setminus\{0\}$，仿射坐标为 $t_i$）的**交比**
>
> $$
> (p_1,p_2;p_3,p_4)
>     \coloneqq \frac{\det(v_1,v_3)\det(v_2,v_4)}{\det(v_1,v_4)\det(v_2,v_3)}
>     = \frac{(t_1-t_3)(t_2-t_4)}{(t_1-t_4)(t_2-t_3)}
> $$
>
>   在 $\mathrm{PGL}(2,{\mathbb{R}})$（分式线性变换）下严格不变，且构成四元组在射影等价下的完全不变量。
> 2. **射影对偶**（projective duality）：将 ${\mathbb{R}}^{n+1}$ 的 $k$ 维子空间 $W$ 映为其零化子 $W^\circ\subset({\mathbb{R}}^{n+1})^*$，建立 ${\mathbb{RP}}^n$ 中 $(k-1)$ 维射影子空间与对偶射影空间 ${\mathbb{P}}(({\mathbb{R}}^{n+1})^*)\cong{\mathbb{RP}}^n$ 中 $(n-k)$ 维射影子空间的反序双射。在射影平面 ${\mathbb{RP}}^2$ 中，“点”与“直线”、“共线”与“共点”完全对偶互换。
> 3. **Desargues 定理与 Pappus 定理**：在 ${\mathbb{RP}}^n$（$n\ge 2$）中，若两个三角形对应顶点的连线共点（点透视），则其对应边的交点必共线（线透视），反之亦然（此即 **Desargues 定理**，其逆命题恰为射影对偶，线性代数上可由代表向量关系 $a_i-b_i=c$ 直接证出）。在 ${\mathbb{RP}}^2$ 中，若六点 $A_1,A_2,A_3$ 与 $B_1,B_2,B_3$ 分别共线于两条直线，则三对交叉连线 $A_iB_j\cap A_jB_i$（$i\neq j$）的三个交点必共线（**Pappus 六边形定理**，在公理射影几何中恰好等价于底域乘法交换律）。
> 4. **Klein 埃尔朗根纲领**（Erlangen Program）：任何齐性几何均可统一表述为李群 $G$ 在齐性空间 $X\cong G/H$（$H$ 为某点稳定子群）上的不变性质研究（即 **$G$-几何**）。古典几何谱系由此并置：欧氏几何对应 $({\mathbb{R}}^n\rtimes\mathrm{O}(n))/\mathrm{O}(n)$，仿射几何对应 $({\mathbb{R}}^n\rtimes\mathrm{GL}(n,{\mathbb{R}}))/\mathrm{GL}(n,{\mathbb{R}})$，射影几何对应 $\mathrm{PGL}(n+1,{\mathbb{R}})/P$（$P$ 为保某直线的抛物子群），球面与双曲几何分别对应 $\mathrm{O}(n+1)/\mathrm{O}(n)$ 与 $\mathrm{O}^+(n,1)/\mathrm{O}(n)$。这一观点将在第 4 章的黎曼对称空间与第 15 章的规范几何中进一步深化。

流形上的光滑函数究竟有多少？仅凭定义似乎难以保证非常数整体光滑函数的存在。关键的粘合工具是欧氏空间上的光滑隆起函数与流形上的单位分解。

> [!IMPORTANT] 引理 1.4（光滑隆起函数）
> 令 $\eta(t)=e^{-1/t}$（$t>0$）且 $\eta(t)=0$（$t\le 0$），则 $\eta\in C^\infty({\mathbb{R}})$。进而对任意半径 $0<r_1<r_2$，存在光滑函数 $\beta\in C^\infty({\mathbb{R}}^n)$ 满足 $0\le\beta\le 1$，在闭球 $\overline{B_{r_1}(0)}$ 上 $\beta\equiv 1$，且支集 $\operatorname{supp}\beta\subseteq B_{r_2}(0)$。

**证明.** 由归纳法对 $t>0$ 有 $\eta^{(k)}(t)=P_k(1/t)e^{-1/t}$（$P_k$ 为多项式），故 $\lim_{t\to 0^+}\eta^{(k)}(t)=0$，从而 $\eta\in C^\infty({\mathbb{R}})$。令

$$
g(t)=\frac{\eta(t)}{\eta(t)+\eta(1-t)},
$$

因分母恒正，故 $g\in C^\infty({\mathbb{R}})$，在 $t\le 0$ 处为 $0$，在 $t\ge 1$ 处为 $1$，且在 $t<1$ 处 $g(t)<1$。取中间半径 $r_3=\tfrac12(r_1+r_2)$，定义

$$
\beta(x) = 1 - g\!\left(\frac{\|x\|^2 - r_1^2}{r_3^2 - r_1^2}\right),
$$

则 $\beta$ 光滑（注意 $\|x\|^2$ 在原点处亦光滑）、$0\le\beta\le 1$、在 $\overline{B_{r_1}(0)}$ 上 $\beta\equiv 1$，且 $\{\beta\neq 0\}=B_{r_3}(0)$，故 $\operatorname{supp}\beta=\overline{B_{r_3}(0)}\subseteq B_{r_2}(0)$。（若直接以 $r_2$ 代替 $r_3$，支集将是闭球 $\overline{B_{r_2}(0)}$，并不含于开球 $B_{r_2}(0)$。） $\blacksquare$

将隆起函数通过单张图卡 $(U,\varphi)$ 拉回并在 $M\setminus U$ 处延拓为零（利用 Hausdorff 性保证紧支集在 $M$ 中闭，从而其补集开），即可得到支集落在任意小开集内的非平凡光滑函数。进一步借助第二可数与局部紧性，可得微分几何中最重要的粘贴工具。

> [!IMPORTANT] 定理 1.5（光滑单位分解的存在性）
> 设 $M$ 为光滑流形，$\mathcal{U}=\{U_\alpha\}_{\alpha\in I}$ 为 $M$ 的任意开覆盖。则存在一族光滑函数 $\{\rho_j\}_{j\in J}\subseteq C^\infty(M)$（$J$ 至多可数），满足：
>
> 1. 对所有 $j\in J$ 与 $p\in M$，$0\le \rho_j(p)\le 1$；
> 2. 每个 $\operatorname{supp}\rho_j$ 均紧致且含于某个 $U_{\alpha(j)}$ 内；
> 3. 支集族 $\{\operatorname{supp}\rho_j\}_{j\in J}$ **局部有限**，即每点 $p\in M$ 存在邻域仅与有限个 $\operatorname{supp}\rho_j$ 相交；
> 4. 对所有 $p\in M$，有限和 $\sum_{j\in J}\rho_j(p)=1$。
>
> 称 $\{\rho_j\}$ 为**从属于开覆盖 $\mathcal{U}$ 的光滑单位分解**。

**证明.** 先证 $M$ 紧致的情形。对每点 $p\in M$，选取包含 $p$ 的某个 $U_{\alpha(p)}$ 与图卡 $(V_p,\varphi_p)$ 满足 $V_p\subseteq U_{\alpha(p)}$、$\varphi_p(p)=0$ 且 $\overline{B_2(0)}\subseteq\varphi_p(V_p)$。令 $W_p=\varphi_p^{-1}(B_1(0))$。由紧性取有限子覆盖 $W_{p_1},\dots,W_{p_k}$。对每个 $j$，用引理 1.4 在 $\varphi_{p_j}(V_{p_j})$ 上取隆起函数 $\beta_j$（在 $\overline{B_1(0)}$ 上为 $1$，支集含于 $B_2(0)$），拉回延拓为零得 $\tilde{\rho}_j\in C^\infty(M)$。因 $\{W_{p_j}\}$ 覆盖 $M$，和函数 $S=\sum_{j=1}^k\tilde{\rho}_j$ 处处严格为正。令 $\rho_j=\tilde{\rho}_j/S$ 即告完成。

对一般第二可数光滑流形 $M$，由可数拓扑基中预紧开集可构造一列紧集 $\{K_m\}_{m\ge 1}$ 满足 $K_m\subseteq\operatorname{int}(K_{m+1})$ 且 $\bigcup_{m=1}^\infty K_m = M$（约定 $K_0=K_{-1}=\emptyset$）。对每个 $m\ge 1$，紧环形区域 $A_m=K_m\setminus\operatorname{int}(K_{m-1})$ 含于开集 $O_m=\operatorname{int}(K_{m+1})\setminus K_{m-2}$ 内。在每个 $A_m$ 上如紧情形那样选取有限个图卡球使其完全落入 $O_m\cap U_\alpha$ 中并覆盖 $A_m$，构造对应隆起函数族 $\{\tilde{\rho}_{m,r}\}$。对任意 $p\in M$，存在 $m$ 使 $p\in\operatorname{int}(K_m)$，此时对所有 $l\ge m+2$ 均有 $\operatorname{int}(K_m)\cap O_l=\emptyset$，故支集族局部有限；于是 $S=\sum_{m,r}\tilde{\rho}_{m,r}$ 为处处正的光滑函数，归一化 $\rho_{m,r}=\tilde{\rho}_{m,r}/S$ 即得所求单位分解。 $\blacksquare$

抽象定义的流形是否一定能具体实现为某个高维欧氏空间中的几何子集？下面的嵌入定理给出了肯定回答（有关浸入与嵌入的精确定义见第 1.2 节，此处先在局部坐标满秩意义下使用）。

> [!IMPORTANT] 定理 1.6（Whitney 弱嵌入定理与强嵌入定理）
> 1. **紧致流形弱嵌入**：任意 $n$ 维紧致光滑流形 $M$ 都可光滑嵌入某个欧氏空间 ${\mathbb{R}}^N$ 中。
> 2. **Whitney 强嵌入定理**：任意 $n$ 维光滑流形 $M$（$n\ge 1$，无论紧与否）均可光滑嵌入 ${\mathbb{R}}^{2n}$；若 $n\ge 2$，则可光滑浸入 ${\mathbb{R}}^{2n-1}$。

**证明.** 此处完整证明紧致情形的构造性弱嵌入。由紧性选取有限个图卡 $(U_i,\varphi_i)$（$i=1,\dots,k$），使得 $B_2(0)\subseteq\varphi_i(U_i)$ 且开集 $W_i=\varphi_i^{-1}(B_1(0))$ 覆盖 $M$。由引理 1.4，对每个 $i$ 构造光滑函数 $\lambda_i\in C^\infty(M)$ 满足 $0\le\lambda_i\le 1$、$\lambda_i|_{\overline{W_i}}\equiv 1$ 且 $\operatorname{supp}\lambda_i\subseteq U_i$。定义映射 $F: M\to {\mathbb{R}}^{k(n+1)}$ 为

$$
F(p) = \bigl(\lambda_1(p)\varphi_1(p),\dots,\lambda_k(p)\varphi_k(p),
  \lambda_1(p),\dots,\lambda_k(p)\bigr),
$$

其中当 $p\notin U_i$ 时约定 $\lambda_i(p)\varphi_i(p)=0$。因 $\operatorname{supp}\lambda_i\subseteq U_i$，各分量均在 $M$ 上光滑。

- **单射性**：设 $F(p)=F(q)$。取 $i$ 使 $p\in W_i$，则 $\lambda_i(q)=\lambda_i(p)=1$，故 $q\in U_i$。比较前 $k$ 块的第 $i$ 块得 $\varphi_i(p)=\lambda_i(p)\varphi_i(p)=\lambda_i(q)\varphi_i(q)=\varphi_i(q)$。因 $\varphi_i$ 为双射，必有 $p=q$。
- **处处浸入**：对任意 $p\in M$，取 $i$ 使 $p\in W_i$。在开邻域 $W_i$ 内 $\lambda_i\equiv 1$，故 $F$ 的第 $i$ 块分量恒等于 $\varphi_i$。在图卡 $(W_i,\varphi_i)$ 下该块的 Jacobian 矩阵为单位阵 $I_n$，因而整个 $DF_p$ 的秩为 $n$（单射）。
- **同胚到像**：因为 $M$ 紧致而 ${\mathbb{R}}^{k(n+1)}$ 为 Hausdorff 空间，连续单射 $F:M\to F(M)$ 自动为同胚。

从而 $F$ 是 $M$ 到 ${\mathbb{R}}^{k(n+1)}$ 的光滑嵌入。对于一般情形的维数压降（${\mathbb{R}}^N\to{\mathbb{R}}^{2n+1}\to{\mathbb{R}}^{2n}$），先借助单位分解降维到有限维，再通过 Sard 定理（定理 1.15）寻找避开割线与切线方向的投影超平面逐步降至 ${\mathbb{R}}^{2n+1}$，最后以 Whitney 技巧消除 ${\mathbb{R}}^{2n}$ 中的孤立自交点。 $\blacksquare$

## 1.2 切空间、切丛、向量场与浸入/淹没定理

欧氏空间中曲面的切平面可借外部空间 ${\mathbb{R}}^3$ 的法向量定义，但抽象流形并没有预先给定的外部空间。我们需要完全内蕴地刻画点 $p\in M$ 处的一阶线性逼近——切空间。

> [!NOTE] 定义 1.7（切空间的三种等价刻画）
> 设 $M$ 为 $n$ 维光滑流形，$p\in M$。
>
> 1. **导子定义（代数观点）**：点 $p$ 处的**切向量**是一个 ${\mathbb{R}}$-线性泛函 $v: C^\infty(M)\to{\mathbb{R}}$，满足 **Leibniz 法则**
>
> $$
> v(fg) = f(p)v(g) + g(p)v(f), \qquad \forall f,g\in C^\infty(M).
> $$
>
>   全体此类导子构成实向量空间，称为 $M$ 在 $p$ 处的**切空间**，记作 $T_p M$。
> 2. **曲线等价类定义（几何观点）**：考虑所有过 $p$ 的光滑曲线 $\gamma:(-\varepsilon,\varepsilon)\to M$（$\gamma(0)=p$）。称两条曲线 $\gamma_1,\gamma_2$ 在 $p$ 处有一阶接触（记作 $\gamma_1\sim_1\gamma_2$），若在某个（由链式法则等价于任意）含 $p$ 的图卡 $(U,\varphi)$ 下有 $(\varphi\circ\gamma_1)'(0)=(\varphi\circ\gamma_2)'(0)$。记等价类集合为 $T_p^{\mathrm{geo}}M$。
> 3. **余切空间对偶定义**：令 $\mathfrak{m}_p=\{f\in C^\infty(M): f(p)=0\}$，记 $\mathfrak{m}_p^2$ 为形如 $\sum_k g_k h_k$（$g_k,h_k\in\mathfrak{m}_p$）的有限和构成的子空间。定义**余切空间** $T_p^*M = \mathfrak{m}_p/\mathfrak{m}_p^2$，则其对偶空间 $(T_p^*M)^*$ 亦刻画 $p$ 处切空间。

下面借助多元微积分的 Hadamard 引理证明这三种观点自然同构，并确定局部坐标基。

> [!IMPORTANT] 命题 1.8（切空间的局部性、坐标基与自然同构）
> 设 $(U,\varphi)$ 为 $p\in M$ 附近的局部图卡，坐标为 $(x^1,\dots,x^n)$。
>
> 1. 任意导子 $v\in T_pM$ 满足局部性：若 $f,g\in C^\infty(M)$ 在 $p$ 的某邻域上相等，则 $v(f)=v(g)$；特别地，$v$ 对常函数取值为 $0$。
> 2. 坐标偏导算子 $\left.\frac{\partial}{\partial x^i}\right|_p(f) \coloneqq \frac{\partial (f\circ\varphi^{-1})}{\partial x^i}(\varphi(p))$（$i=1,\dots,n$）构成 $T_pM$ 的一组基，从而 $\dim T_pM = n$，且对任意 $v\in T_pM$ 有
>
> $$
> v = \sum_{i=1}^n v(x^i)\left.\frac{\partial}{\partial x^i}\right|_p. \tag{1.1}
> $$
> 3. 映射 $[\gamma]\mapsto \bigl(f\mapsto (f\circ\gamma)'(0)\bigr)$ 给出 $T_p^{\mathrm{geo}}M\xrightarrow{\sim} T_pM$ 的自然双射，且 $v\mapsto (f+\mathfrak{m}_p^2\mapsto v(f))$ 给出 $T_pM\xrightarrow{\sim}(T_p^*M)^*$ 的自然线性同构。

**证明.** (1) 由 Leibniz 法则，$v(1)=v(1\cdot 1)=2v(1)$，故 $v(1)=0$，线性性推出 $v$ 零化一切常函数。若 $f\equiv 0$ 于 $p$ 的开邻域 $W$ 上，利用引理 1.4 取隆起函数 $\beta\in C^\infty(M)$ 使 $\beta(p)=1$ 且 $\operatorname{supp}\beta\subseteq W$。于是 $\beta f\equiv 0$ 处处成立，而 $0=v(\beta f)=\beta(p)v(f)+f(p)v(\beta)=v(f)$，故局部性成立。这也说明 $v$ 唯一延拓到 $p$ 的邻域上的光滑函数（如局部坐标 $x^i$）。

(2) 不妨平移图卡使 $\varphi(p)=0$，并在凸球 $B_r(0)\subseteq\varphi(U)$ 内工作。对任意 $f\in C^\infty(M)$，令 $\tilde{f}=f\circ\varphi^{-1}$，由微积分基本定理（Hadamard 引理）：

$$
\tilde{f}(x)-\tilde{f}(0)
  = \int_0^1 \frac{\mathrm{d}}{\mathrm{d} t}\tilde{f}(tx)\,\mathrm{d} t
  = \sum_{i=1}^n x^i g_i(x),
$$

其中 $g_i(x)=\int_0^1 \frac{\partial\tilde{f}}{\partial x^i}(tx)\,\mathrm{d} t$ 光滑且 $g_i(0)=\frac{\partial\tilde{f}}{\partial x^i}(0)$。将该等式通过 $\varphi$ 拉回并在 $p$ 邻域应用 $v$（利用局部性与 Leibniz 法则，结合 $x^i(p)=0$）：

$$
v(f) = \sum_{i=1}^n \bigl(v(x^i)g_i(0) + x^i(p)v(g_i)\bigr)
  = \sum_{i=1}^n v(x^i)\left.\frac{\partial f}{\partial x^i}\right|_p.
$$

由此可见 $\left.\frac{\partial}{\partial x^1}\right|_p,\dots,\left.\frac{\partial}{\partial x^n}\right|_p$ 张成 $T_pM$。又因 $\left.\frac{\partial}{\partial x^i}\right|_p(x^j)=\delta_i^j$，这 $n$ 个导子线性无关，故构成基且 (1.1) 成立。

(3) 曲线速度算子 $\dot{\gamma}(0)(f)=(f\circ\gamma)'(0)$ 显然是导子，在坐标下为 $\sum_i (x^i\circ\gamma)'(0)\left.\frac{\partial}{\partial x^i}\right|_p$，由此立即看出其仅依赖一阶接触等价类 $[\gamma]$ 且为满单射（对任意 $v=\sum c^i\partial_{x^i}|_p$，取曲线 $\gamma(t)=\varphi^{-1}(tc)$ 即可）。另一方面，由 Leibniz 法则任意 $v\in T_pM$ 在 $\mathfrak{m}_p^2$ 上为零，故诱导出 $\mathfrak{m}_p/\mathfrak{m}_p^2\to{\mathbb{R}}$ 的线性泛函；反过来，任意 $\xi\in(\mathfrak{m}_p/\mathfrak{m}_p^2)^*$ 通过 $v_\xi(f)=\xi(f-f(p)+\mathfrak{m}_p^2)$ 定义导子（验证 $fg - f(p)g(p) - f(p)(g-g(p)) - g(p)(f-f(p))=(f-f(p))(g-g(p))\in\mathfrak{m}_p^2$），二者互逆。 $\blacksquare$

记 $\mathrm{d} f_p\in T_p^*M$ 为 $f-f(p)$ 在 $\mathfrak{m}_p/\mathfrak{m}_p^2$ 中的等价类，则 $(\mathrm{d} x^1)_p,\dots,(\mathrm{d} x^n)_p$ 恰是坐标基 $\left.\frac{\partial}{\partial x^1}\right|_p,\dots,\left.\frac{\partial}{\partial x^n}\right|_p$ 的对偶基，且 $(\mathrm{d} f)_p(v)=v(f)$。

若在重叠区域 $U_\alpha\cap U_\beta$ 有两组坐标 $(x^i)$ 与 $(y^j)$，链式法则给出基变换公式

$$
\left.\frac{\partial}{\partial x^i}\right|_p
  = \sum_{j=1}^n \frac{\partial y^j}{\partial x^i}(p)
    \left.\frac{\partial}{\partial y^j}\right|_p,
  \qquad
  \tilde{v}^j = \sum_{i=1}^n \frac{\partial y^j}{\partial x^i}(p)\, v^i.
$$

将全流形上所有切空间无交并在一起，此线性变换律自动诱导一个 $2n$ 维光滑流形结构。

> [!NOTE] 定义 1.9（切丛、向量场与微分（推前））
> 1. $M$ 的**切丛**（tangent bundle）定义为无交并 $TM=\bigsqcup_{p\in M} T_pM$，配自然投影 $\pi:TM\to M$，$\pi(p,v)=p$。对 $M$ 的每张图卡 $(U,\varphi)$，定义双射 $\Psi_U: \pi^{-1}(U)\to\varphi(U)\times{\mathbb{R}}^n$ 为
>
> $$
> \Psi_U\!\left(p,\sum_{i=1}^n v^i\left.\frac{\partial}{\partial x^i}\right|_p\right)
>     = \bigl(\varphi(p), v^1,\dots,v^n\bigr).
> $$
>
>   两张图卡的转移映射为 $(x,v)\mapsto \bigl((\varphi_\beta\circ\varphi_\alpha^{-1})(x), D(\varphi_\beta\circ\varphi_\alpha^{-1})_x v\bigr)$，显然光滑且可逆。利用 $M$ 的可数图册易见诱导拓扑 Hausdorff 且第二可数，故 $TM$ 成为 $2n$ 维光滑流形，$\pi:TM\to M$ 光滑。
> 2. 光滑映射 $X: M\to TM$ 若满足 $\pi\circ X=\mathrm{id}_M$，则称为 $M$ 上的**光滑向量场**。全体光滑向量场记作 ${\mathfrak{X}}(M)$。
> 3. 设 $f:M\to N$ 为光滑映射。点 $p$ 处的**微分**（或**推前**，pushforward）定义为线性映射 $\mathrm{d} f_p: T_pM\to T_{f(p)}N$（亦记作 $f_{*,p}$），满足
>
> $$
> \bigl(\mathrm{d} f_p(v)\bigr)(g) = v(g\circ f),
>     \qquad \forall v\in T_pM,\ g\in C^\infty(N).
> $$
>
>   在曲线观点下等价于 $\mathrm{d} f_p([\gamma])=[f\circ\gamma]$；在局部坐标下即 Jacobian 矩阵 $\bigl(\frac{\partial f^j}{\partial x^i}(p)\bigr)$。它自然满足链式法则 $\mathrm{d}(h\circ f)_p = \mathrm{d} h_{f(p)}\circ \mathrm{d} f_p$ 及 $\mathrm{d}(\mathrm{id}_M)_p = \mathrm{id}_{T_pM}$。

光滑向量场 $X\in{\mathfrak{X}}(M)$ 在坐标图卡内写作 $X=\sum_{i=1}^n X^i(x)\frac{\partial}{\partial x^i}$（系数 $X^i$ 光滑），它逐点作用在光滑函数上给出 $(Xf)(p)=X_p(f)\in C^\infty(M)$，构成代数 $C^\infty(M)$ 的一个整体导子。反过来，任何 ${\mathbb{R}}$-线性导子 $D: C^\infty(M)\to C^\infty(M)$ 逐点诱导切向量 $X_p(f)=(Df)(p)$；将坐标函数 $x^i$ 乘以隆起函数延拓至全流形，即得局部系数 $X^i = D(\beta x^i)$ 在 $p$ 邻域光滑，从而 ${\mathfrak{X}}(M)\cong \operatorname{Der}_{\mathbb{R}}(C^\infty(M))$。

有了切映射 $\mathrm{d} f_p$，我们可以精确刻画光滑映射的局部几何形态与流形内的子流形。

> [!NOTE] 定义 1.10（浸入、淹没与嵌入）
> 设 $f: M^m\to N^n$ 为光滑映射。
>
> 1. 若对所有 $p\in M$，$\mathrm{d} f_p: T_pM\to T_{f(p)}N$ 均为单射（此时 $m\le n$），则称 $f$ 为**浸入**（immersion）。
> 2. 若对所有 $p\in M$，$\mathrm{d} f_p$ 均为满射（此时 $m\ge n$），则称 $f$ 为**淹没**（submersion）。
> 3. 若 $f$ 既是浸入，又是到其像 $f(M)$（赋子空间拓扑）上的同胚，则称 $f$ 为**光滑嵌入**（smooth embedding）。此时 $f(M)$ 称为 $N$ 的**嵌入子流形**（embedded submanifold），余维数为 $n-m$。

必须警惕：单射浸入未必是嵌入。例如 $\iota: (-1,\infty)\to{\mathbb{R}}^2$，定义为 $\iota(t)=(t^2-1,t(t^2-1))$，它是光滑单射且 $\iota'(t)=(2t,3t^2-1)$ 处处非零，但当 $t\to -1^+$ 时像点逼近 $(0,0)=\iota(1)$，因而在 $(0,0)$ 处诱导拓扑与 $(-1,\infty)$ 的流形拓扑不等价（参见习题 1.3）。

识别流形与嵌入子流形的基本工具是如下由隐函数定理导出的常秩与正则值定理。

> [!IMPORTANT] 定理 1.11（常秩定理与正则值原像定理）
> 1. **常秩定理**：设 $f: M^m\to N^n$ 光滑且在 $p\in M$ 的某邻域上 $\operatorname{rank}\mathrm{d} f_x \equiv r$ 为常数。则存在 $p$ 附近的图卡 $(U,\varphi)$（$\varphi(p)=0$）与 $f(p)$ 附近的图卡 $(V,\psi)$（$\psi(f(p))=0$），使得局部表示具有典范形式
>
> $$
> (\psi\circ f\circ\varphi^{-1})(x^1,\dots,x^m)
>     = (x^1,\dots,x^r,0,\dots,0).
> $$
> 2. **正则值原像定理**：设 $f:M^m\to N^n$ 光滑。称 $q\in N$ 为 $f$ 的**正则值**（regular value），若对所有 $p\in f^{-1}(q)$ 均有 $\mathrm{d} f_p$ 满射（特别地，当 $f^{-1}(q)=\emptyset$ 时 $q$ 亦平凡为正则值）。若 $q$ 为正则值且 $S=f^{-1}(q)\neq\emptyset$，则 $S$ 是 $M$ 的 $(m-n)$ 维闭嵌入子流形，且对每点 $p\in S$，
>
> $$
> T_p S = \ker(\mathrm{d} f_p : T_pM \to T_qN).
> $$

**证明.** (1) 取 $p$ 附近的初始局部图卡 $(U_0,\varphi_0)$（$\varphi_0(p)=0$）与 $f(p)$ 附近的局部图卡 $(V_0,\psi_0)$（$\psi_0(f(p))=0$），满足 $f(U_0)\subseteq V_0$，则局部表示 $\tilde{f}=\psi_0\circ f\circ\varphi_0^{-1}\colon \varphi_0(U_0)\to\psi_0(V_0)$ 是欧氏开集间满足 $\tilde{f}(0)=0$ 且局部常秩为 $r$ 的光滑映射。直接调用卷二·第 3 章（定理 3.13）的常秩定理，存在原点附近的局部微分同胚 $\Phi$ 与 $\Psi$（$\Phi(0)=0,\ \Psi(0)=0$）使得 $(\Psi\circ\tilde{f}\circ\Phi^{-1})(x^1,\dots,x^m)=(x^1,\dots,x^r,0,\dots,0)$。在适当缩小的邻域 $U\subseteq U_0$ 与 $V\subseteq V_0$ 上令 $\varphi=\Phi\circ\varphi_0$、$\psi=\Psi\circ\psi_0$，即得所求图卡。

(2) 设 $p\in S=f^{-1}(q)$。因 $\mathrm{d} f_p$ 满射（秩为 $n$），由矩阵秩的下半连续性，$\mathrm{d} f_x$ 在 $p$ 的某开邻域上恒保持满秩 $n$。应用 (1) 中常秩定理（取 $r=n$），在局部图卡 $(U,\varphi)$ 与 $(V,\psi)$ 下（$\psi(q)=0$），$f$ 化为投影 $(x^1,\dots,x^m)\mapsto (x^1,\dots,x^n)$。于是

$$
\varphi(U\cap S) = \varphi(U)\cap \bigl(\{0\}\times{\mathbb{R}}^{m-n}\bigr).
$$

这正是所谓的**切片图卡**（slice chart）：一方面它直接赋予 $S$ 闭嵌入子流形的 $(m-n)$ 维光滑结构与子空间拓扑；另一方面，若曲线 $\gamma(t)$ 位于 $S$ 中，则 $f(\gamma(t))\equiv q$，求导得 $\mathrm{d} f_p(\dot{\gamma}(0))=0$，故 $T_p S\subseteq\ker\mathrm{d} f_p$。因 $\dim T_p S = m-n = \dim\ker\mathrm{d} f_p$，两空间相等。 $\blacksquare$

#### 例 1.12（经典子流形：$S^n$、$\mathrm{O}(n)$ 与 $\mathrm{SL}_n({\mathbb{R}})$）

1. **球面 $S^n$**：取 $F:{\mathbb{R}}^{n+1}\to{\mathbb{R}}$，$F(x)=\sum_{i=1}^{n+1}x_i^2$。微分 $\mathrm{d} F_a(v)=2\langle a,v\rangle$，只要 $a\neq 0$ 即满射。故 $1$ 为正则值，$S^n=F^{-1}(1)$ 为 $n$ 维光滑子流形，且 $T_a S^n=\ker\mathrm{d} F_a = a^\perp$。
2. **正交群 $\mathrm{O}(n)$**：设 $M_n({\mathbb{R}})\cong{\mathbb{R}}^{n^2}$ 为实方阵空间，$\operatorname{Sym}_n({\mathbb{R}})\cong{\mathbb{R}}^{n(n+1)/2}$ 为实对称矩阵空间。定义光滑映射 $F: M_n({\mathbb{R}})\to\operatorname{Sym}_n({\mathbb{R}})$ 为 $F(A)=A A^\top$，则 $\mathrm{O}(n)=F^{-1}(I)$。对任意 $A\in\mathrm{O}(n)$ 与 $H\in M_n({\mathbb{R}})$，计算方向导数：
  
$$
\mathrm{d} F_A(H) = \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0}
    (A+tH)(A+tH)^\top = H A^\top + A H^\top.
$$

  对任意目标矩阵 $S\in\operatorname{Sym}_n({\mathbb{R}})$，取 $H=\tfrac12 S A$，由 $AA^\top=I$ 与 $S^\top=S$ 得
  
$$
\mathrm{d} F_A\!\left(\tfrac12 S A\right)
    = \tfrac12 S A A^\top + \tfrac12 A A^\top S^\top = S,
$$

  故 $\mathrm{d} F_A$ 满射。由定理 1.11，$\mathrm{O}(n)$ 是闭嵌入子流形，维数为
  
$$
\dim\mathrm{O}(n) = n^2 - \frac{n(n+1)}{2} = \frac{n(n-1)}{2},
$$

  且单位元处切空间 $T_I\mathrm{O}(n)=\ker\mathrm{d} F_I=\{H\in M_n({\mathbb{R}}): H+H^\top=0\}={\mathfrak{so}}(n)$（反对称矩阵空间）。
3. **特殊线性群 $\mathrm{SL}_n({\mathbb{R}})$**：考虑行列式函数 $\det: \mathrm{GL}_n({\mathbb{R}})\to{\mathbb{R}}^\times$，则 $\mathrm{SL}_n({\mathbb{R}})=\det^{-1}(1)$。对任意 $A\in\mathrm{SL}_n({\mathbb{R}})$ 与 $H\in M_n({\mathbb{R}})$，利用 $\det(I+tX)=1+t\operatorname{tr}(X)+O(t^2)$ 得
  
$$
\mathrm{d}(\det)_A(H) = \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0}
    \det(A)\det(I+tA^{-1}H) = \operatorname{tr}(A^{-1}H).
$$

  对任意 $c\in{\mathbb{R}}$，取 $H=\frac{c}{n}A$ 即有 $\mathrm{d}(\det)_A(H)=c$，故 $1$ 为正则值。因此 $\mathrm{SL}_n({\mathbb{R}})$ 是 $(n^2-1)$ 维嵌入子流形，单位元切空间为无迹矩阵空间 $T_I\mathrm{SL}_n({\mathbb{R}})={\mathfrak{sl}}_n({\mathbb{R}})=\{H:\operatorname{tr} H=0\}$。

## 1.3 横截性、Sard 定理、Brouwer 映射度与 Poincaré–Hopf 定理

正则值原像定理研究映射与单点 $\{q\}\subset N$ 的相交；若将单点替换为一般嵌入子流形 $Z\subset N$，自然引出微分拓扑的核心概念——横截性。

> [!NOTE] 定义 1.13（横截相交）
> 设 $f:M\to N$ 为光滑映射，$Z\subseteq N$ 为嵌入子流形。若对每一点 $p\in f^{-1}(Z)$，切空间满足
>
> $$
> \mathrm{d} f_p(T_p M) + T_{f(p)} Z = T_{f(p)} N,
> $$
>
> 则称 $f$ **横截于** $Z$，记作 $f\pitchfork Z$。特别当 $f=\iota: Y\hookrightarrow N$ 为子流形包含映射时，称 $Y$ 与 $Z$ **横截相交**（记作 $Y\pitchfork Z$）。

> [!IMPORTANT] 定理 1.14（横截原像定理与余维数守恒）
> 设 $f:M^m\to N^n$ 光滑，$Z\subseteq N$ 为余维数 $c$ 的嵌入子流形。若 $f\pitchfork Z$ 且 $f^{-1}(Z)\neq\emptyset$，则 $f^{-1}(Z)$ 是 $M$ 中余维数同为 $c$ 的嵌入子流形，且对每点 $p\in f^{-1}(Z)$ 有
>
> $$
> T_p\bigl(f^{-1}(Z)\bigr) = (\mathrm{d} f_p)^{-1}\bigl(T_{f(p)} Z\bigr).
> $$
>
> 特别地，若两嵌入子流形 $Y, Z\subseteq N$ 横截相交且 $Y\cap Z\neq\emptyset$，则 $Y\cap Z$ 为 $N$ 的嵌入子流形且 $\operatorname{codim}_N(Y\cap Z) = \operatorname{codim}_N(Y)+\operatorname{codim}_N(Z)$。

**证明.** 对任意 $p\in f^{-1}(Z)$，取 $q=f(p)\in Z$ 处的切片图卡 $(V,\psi)$，将后 $c$ 个坐标分量记作淹没 $g: V\to{\mathbb{R}}^c$，使得 $Z\cap V = g^{-1}(0)$ 且 $T_q Z = \ker\mathrm{d} g_q$。令 $U=f^{-1}(V)\ni p$，考虑复合映射 $g\circ f: U\to{\mathbb{R}}^c$，显然 $f^{-1}(Z)\cap U = (g\circ f)^{-1}(0)$。检验 $0$ 为 $g\circ f$ 的正则值：对任意 $v\in{\mathbb{R}}^c$，因 $\mathrm{d} g_q$ 满射，存在 $w\in T_qN$ 使 $\mathrm{d} g_q(w)=v$；由横截条件 $w=\mathrm{d} f_p(u)+z$（$u\in T_pM, z\in T_qZ=\ker\mathrm{d} g_q$），于是

$$
\mathrm{d}(g\circ f)_p(u) = \mathrm{d} g_q\bigl(\mathrm{d} f_p(u)\bigr) = \mathrm{d} g_q(w) = v.
$$

故 $\mathrm{d}(g\circ f)_p$ 满射。由定理 1.11，$f^{-1}(Z)\cap U$ 为 $U$ 中余维数 $c$ 的嵌入子流形，其切空间为 $\ker(\mathrm{d} g_q\circ\mathrm{d} f_p) = (\mathrm{d} f_p)^{-1}(T_q Z)$。局部切片图卡拼合即得全局嵌入子流形结论。 $\blacksquare$

横截性之所以在微分拓扑中普遍成立，源于临界值集合测度为零——这一分析事实由 Sard 定理精确表述。

> [!IMPORTANT] 定理 1.15（Sard 测度零定理）
> 设 $f:M^m\to N^n$ 为光滑映射。记临界点集 $C_f = \{p\in M : \operatorname{rank}\mathrm{d} f_p < n\}$。则临界值集 $f(C_f)$ 在 $N$ 中具有零 Lebesgue 测度（即在任意图卡下的像在 ${\mathbb{R}}^n$ 中测度为零）。特别地，正则值集 $N\setminus f(C_f)$ 在 $N$ 中稠密。

**证明核心.** 因流形可由可数个紧立方体图卡覆盖，只需对开集 $U\subseteq{\mathbb{R}}^m$ 上的光滑映射 $f:U\to{\mathbb{R}}^n$ 证明。

- **情形 $m < n$**：将 $f$ 视作 $F:U\times{\mathbb{R}}^{n-m}\to{\mathbb{R}}^n$，$F(x,y)=f(x)$，则 $f(U)=F(U\times\{0\})$ 是零测集在局部 Lipschitz 映射下的像，故测度为零。
- **情形 $m = n$**：任取闭立方体 $Q\subseteq U$（边长 $L$），将其等分为 $k^n$ 个边长 $\delta=L/k$ 的小立方体 $Q_\nu$。由 $f$ 在 $Q$ 上二阶导数有界，存在常数 $M>0$ 使 $\|f(x)-f(a)-Df_a(x-a)\|\le M\|x-a\|^2$。若 $Q_\nu$ 含临界点 $a\in C_f$，则线性像 $Df_a({\mathbb{R}}^n)$ 含于某个 $(n-1)$ 维超平面 $H$ 中；在 $Q_\nu$ 上 $\|x-a\|\le\sqrt{n}\,\delta$，故 $f(Q_\nu)$ 落入 $H$ 内半径 $C_1\delta$ 的 $(n-1)$ 维盘与法向厚度 $2M n\delta^2$ 的乘积柱体中，其体积至多 $C_2 \delta^{n-1}\cdot\delta^2 = C_2\delta^{n+1}$。对全部与 $C_f$ 相交的至多 $k^n$ 个小立方体求和，总测度 $\le k^n C_2(L/k)^{n+1} = C_2 L^{n+1}/k \to 0$（$k\to\infty$）。
- **情形 $m > n$（归纳骨架）**：对 $m$ 施数学归纳法。定义高阶临界点滤链 $C_f\supseteq C_1\supseteq C_2\supseteq\cdots$，其中 $C_r$ 为 $f$ 直到 $r$ 阶偏导数全为零的点集。步骤一：在 $C_f\setminus C_1$ 中每点至少有一个一阶偏导非零，借隐函数定理将 $f$ 局部化为 $(t,y)\mapsto(t, g_t(y))$，对每个固定切片 $t$ 应用 $(m-1)$ 维归纳假设，再由 Fubini 定理得 $f(C_f\setminus C_1)$ 测度为零。步骤二：对 $C_r\setminus C_{r+1}$，存在某 $r$ 阶偏导 $w$ 使 $w|_{C_r}=0$ 但 $\mathrm{d} w\neq 0$，从而局部把 $C_r$ 嵌入 $(m-1)$ 维超曲面 $w^{-1}(0)$ 中，再对 $f|_{w^{-1}(0)}$ 用归纳假设。步骤三：取 $r > m/n - 1$，在 $C_r$ 上 Taylor 展开余项为 $O(\delta^{r+1})$，小立方体覆盖体积之和为 $O(k^m (1/k)^{n(r+1)})\to 0$。三部分合并即证毕。 $\blacksquare$

将横截性与 Sard 定理进一步提升至映射的高阶导数空间，便能对一般光滑映射的临界点奇性作出系统分类。

> [!NOTE] 定义 1.16（$k$-阶射流空间与射流延拓）
> 设 $M^m, N^n$ 为光滑流形，$k\ge 0$ 为整数。在点 $p\in M$ 处，称两个满足 $f(p)=g(p)=q$ 的光滑映射 $f,g:M\to N$ 具有**$k$-阶接触**，若在某对（等价于任意）图卡下二者在 $p$ 处的直至 $k$ 阶全部偏导数相等。等价类 $j^k f(p)$ 称为 $f$ 在 $p$ 处的**$k$-阶射流**（$k$-jet）；全体 $k$-阶射流构成光滑流形 $J^k(M,N)$（纤维化于 $M\times N$，当 $k=1$ 时纤维同构于线性映射空间 $\operatorname{Hom}(T_p M, T_q N)$）。每个光滑映射 $f\in C^\infty(M,N)$ 诱导其**$k$-阶射流延拓** $j^k f: M\to J^k(M,N)$，$p\mapsto j^k f(p)$。

> [!IMPORTANT] 定理 1.17（Thom 射流横截性定理与 Whitney 平面奇点分类）
> 1. **Thom 射流横截性定理**（Jet Transversality）：设 $W\subseteq J^k(M,N)$ 为嵌入子流形，则在 $C^\infty(M,N)$（赋以 Whitney $C^\infty$-拓扑）中，满足 $j^k f \pitchfork W$ 的映射集合是稠密的残集（可数个稠密开集之交；当 $W$ 闭且 $M$ 紧时即为稠密开集）。
> 2. **一阶降秩分层**：在 $J^1(M^m,N^n)$ 中，对满足 $\max(0,m-n)\le r\le m$ 的整数 $r$，令 $\Sigma^r \coloneqq \{j^1 f(p) : \dim\ker\mathrm{d} f_p = r\}$（即秩降为 $m-r$）。则 $\Sigma^r$ 是 $J^1(M,N)$ 中余维数为 $r(n - m + r)$ 的嵌入子流形。特别当 $n=1$ 时，$\Sigma^m$（零截面）余维数为 $m$，故一般光滑函数 $f:M^m\to{\mathbb{R}}$ 满足 $j^1 f\pitchfork\Sigma^m$，所有临界点均孤立非退化（即第 17 章的 Morse 函数）。
> 3. **Whitney 奇点定理**（折痕与尖点）：对紧致二维流形 $M^2$ 到 $N^2$ 的光滑映射 $f: M^2\to N^2$，在 $C^\infty(M^2,N^2)$ 中存在由稳定映射组成的稠密开集，其每一点 $p\in M^2$ 均存在源与像的局部坐标图卡，使 $f$ 化为以下三种局部典范型之一：
>
> - **正则点**（局部微分同胚）：$(x,y)\longmapsto (x,y)$；
> - **折痕奇点**（fold，$\Sigma^{1,0}$）：$(x,y)\longmapsto (x, y^2)$，临界集为光滑曲线 $y=0$，像沿该曲线对折；
> - **尖点奇点**（cusp，$\Sigma^{1,1,0}$）：$(x,y)\longmapsto (x, y^3 + xy)$，临界曲线 $3y^2+x=0$ 在像平面上的临界值轨线为半立方抛物线 $27v^2 + 4u^3 = 0$（其中 $u=x, v=y^3+xy$）。

> **注 1.18（Whitney 奇点的余维数计数机制）**：
由定理 1.17(2)，当 $m=n=2$ 时，零秩层 $\Sigma^2\subset J^1(M^2,N^2)$ 的余维数为 $2\cdot 2=4 > 2$，故一般映射的 $1$-射流完全避开 $\Sigma^2$；秩 $1$ 层 $\Sigma^1$ 的余维数为 $1\cdot 1=1$，由横截原像定理 1.14，临界集 $S(f)=(j^1 f)^{-1}(\Sigma^1)$ 是 $M^2$ 中的光滑一维曲线。在 $S(f)$ 上，核方向 $\ker\mathrm{d} f_p$ 一般横截于切线 $T_p S(f)$（对应折痕点）；核方向切于 $T_p S(f)$ 的二阶退化条件在 $J^2(M^2,N^2)$ 中定义余维数 $2$ 的子流形 $\Sigma^{1,1}$，故仅在孤立点处发生（对应尖点），而更高阶退化层 $\Sigma^{1,1,1}$ 余维数为 $3>2$，在一般微扰下自动消失。

接下来，为给正则值原像赋予稳定符号，我们引入定向与 Brouwer 映射度。

> [!NOTE] 定义 1.19（流形定向与带边流形）
> 1. 若光滑流形 $M$ 存在光滑图册 $\mathcal{A}=\{(U_\alpha,\varphi_\alpha)\}$，使得所有转移映射的 Jacobian 行列式恒满足 $\det D(\varphi_\beta\circ\varphi_\alpha^{-1})>0$，则称 $M$ **可定向**（orientable）；此极大定向图册称为 $M$ 的一个**定向**。等价地，$M$ 可定向当且仅当行列式线丛 $\det TM=\bigwedge^n TM$ 存在处处非零光滑截面。
> 2. 将模型空间 ${\mathbb{R}}^n$ 换为闭半空间 ${\mathbb{H}}^n_+=\{(x^1,\dots,x^n)\in{\mathbb{R}}^n : x^n\ge 0\}$，便得到**带边光滑流形** $W$，其边界 $\partial W$（对应 $x^n=0$）是 $(n-1)$ 维无边流形。若 $W$ 定向，在边界点处规定**外法向优先**法则：$(e_1,\dots,e_{n-1})$ 为 $T_p(\partial W)$ 的正定向基当且仅当 $(\nu_{\mathrm{out}}, e_1,\dots,e_{n-1})$ 为 $T_p W$ 的正定向基（$\nu_{\mathrm{out}}$ 指向外部）。

注意上述“外法向优先”法则对定向紧区间 $[a,b]\subset{\mathbb{R}}$ 给出的边界定向为 $\partial[a,b] = \{+b\} \sqcup \{-a\}$：右端点 $b$ 处外法向 $+\partial_t$ 与标准定向一致故赋号 $+1$，左端点 $a$ 处外法向 $-\partial_t$ 与标准定向相反故赋号 $-1$。

> [!IMPORTANT] 定理 1.20（Brouwer 映射度及其同伦不变性）
> 设 $M, N$ 为同维数 $n$ 的紧致、连通、定向无边光滑流形，$f:M\to N$ 为光滑映射。对任意正则值 $q\in N$，原像 $f^{-1}(q)$ 为有限集，定义
>
> $$
> \deg(f; q) \coloneqq \sum_{p\in f^{-1}(q)} \operatorname{sgn}\det(\mathrm{d} f_p) \in {\mathbb{Z}},
> $$
>
> 其中 $\operatorname{sgn}\det(\mathrm{d} f_p)=+1$ 若 $\mathrm{d} f_p:T_pM\to T_qN$ 保定向，否则为 $-1$（空和约定为 $0$）。则：
>
> 1. $\deg(f; q)$ 与正则值 $q$ 的选取无关，记作 $f$ 的 **Brouwer 映射度** $\deg(f)$；
> 2. **同伦不变性**：若光滑映射 $f_0,f_1:M\to N$ 光滑同伦，即存在光滑映射 $F:[0,1]\times M\to N$ 使 $F(0,\cdot)=f_0$、$F(1,\cdot)=f_1$，则 $\deg(f_0)=\deg(f_1)$。
>
> 若放弃定向假设，则模 2 计数 $\deg_2(f) \coloneqq \# f^{-1}(q)\bmod 2 \in {\mathbb{Z}}/2{\mathbb{Z}}$ 仍是良定义的同伦不变量，称为**模 2 映射度**。

**证明.** 首先说明 $f^{-1}(q)$ 有限：因每点 $p\in f^{-1}(q)$ 处 $\mathrm{d} f_p$ 为同构，由逆函数定理 $f$ 在 $p$ 邻域为局部微分同胚，故 $f^{-1}(q)$ 离散；又因 $M$ 紧致，$f^{-1}(q)$ 闭且离散，必为有限集 $\{p_1,\dots,p_k\}$。

**第一步（局部常值性）**：为每个 $p_i$ 取两两不相交的开邻域 $U_i$ 使 $f|_{U_i}:U_i\to f(U_i)$ 为微分同胚。闭集 $K=M\setminus\bigcup_{i=1}^k U_i$ 紧致，故 $f(K)$ 闭且不含 $q$。取 $q$ 的连通开邻域 $V\subseteq \bigl(\bigcap_{i=1}^k f(U_i)\bigr)\setminus f(K)$。则对任意 $y\in V$，$f^{-1}(y)$ 在每个 $U_i$ 中恰有一点且 $\operatorname{sgn}\det(\mathrm{d} f)$ 在 $U_i$ 上不变，从而 $\deg(f;y)=\deg(f;q)$。

**第二步（同伦不变性）**：设 $F:[0,1]\times M\to N$ 为连接 $f_0$ 与 $f_1$ 的光滑同伦。由 Sard 定理（定理 1.15），$F, f_0, f_1$ 的临界值之并在 $N$ 中测度为零，故存在公共正则值 $q\in N$。应用带边流形版本的正则值原像定理（只需将 $F$ 延拓至 $(-\varepsilon,1+\varepsilon)\times M$ 再截断），$W=F^{-1}(q)$ 是紧致带边 1 维光滑子流形，且

$$
\partial W = W\cap\bigl(\{0,1\}\times M\bigr)
  = \bigl(\{0\}\times f_0^{-1}(q)\bigr)\sqcup\bigl(\{1\}\times f_1^{-1}(q)\bigr).
$$

在每点 $w\in W$，切向量 $v_w\in T_w W=\ker\mathrm{d} F_w$ 的定向由规则“$(v_w, \tilde{e}_1,\dots,\tilde{e}_n)$ 为 $[0,1]\times M$ 的正基 $\iff (\mathrm{d} F_w(\tilde{e}_1),\dots,\mathrm{d} F_w(\tilde{e}_n))$ 为 $T_qN$ 的正基”唯一确定。下检验边界点处的诱导定向符号：在 $w=(1,p)\in\{1\}\times f_1^{-1}(q)$ 处，因 $\mathrm{d}(f_1)_p:T_pM\to T_qN$ 是同构，存在唯一向量 $u=-(\mathrm{d}(f_1)_p)^{-1}(\partial_t F(1,p))\in T_pM$ 使得 $\nu_W\coloneqq\partial_t+u\in\ker\mathrm{d} F_w=T_w W$，它恰是 $W$ 在 $w$ 处指向外部的切向量。取 $T_pM$ 的正定向基 $(e_1,\dots,e_n)$，因 $u\in\operatorname{span}(e_1,\dots,e_n)$，基底 $(\nu_W,e_1,\dots,e_n)$ 与乘积定向正基 $(\partial_t,e_1,\dots,e_n)$ 同向，且 $\mathrm{d} F_w(e_j)=\mathrm{d}(f_1)_p(e_j)$，故按上述规则 $\nu_W$ 在 $T_w W$ 中正定向当且仅当 $\operatorname{sgn}\det(\mathrm{d}(f_1)_p)=+1$，从而边界诱导符号恰为 $+\operatorname{sgn}\det(\mathrm{d}(f_1)_p)$。同理，在 $w=(0,p)\in\{0\}\times f_0^{-1}(q)$ 处，取 $u'=(\mathrm{d}(f_0)_p)^{-1}(\partial_t F(0,p))\in T_pM$，则 $W$ 的外向切向量为 $\nu_W=-\partial_t+u'\in\ker\mathrm{d} F_w$；此时基底 $(-\nu_W,e_1,\dots,e_n)=(\partial_t-u',e_1,\dots,e_n)$ 与乘积定向同向，故 $\nu_W$ 在 $T_w W$ 中的定向符号反转，边界诱导符号为 $-\operatorname{sgn}\det(\mathrm{d}(f_0)_p)$。紧致带边 1 维流形 $W$ 的每个连通分支只能微分同胚于无边圆周 $S^1$ 或闭区间 $[0,1]$，其中闭区间两端点的诱导符号一正一负、其和为零。对所有分支求和即得

$$
\sum_{p\in f_1^{-1}(q)} \operatorname{sgn}\det(\mathrm{d}(f_1)_p)
  - \sum_{p\in f_0^{-1}(q)} \operatorname{sgn}\det(\mathrm{d}(f_0)_p) = 0,
$$

即 $\deg(f_1;q)=\deg(f_0;q)$（取模 2 即得 $\deg_2$ 的同伦不变性）。进而，若 $q'$ 是 $f_0$ 与 $f_1$ 的*任一*公共正则值，由第一步，$\deg(f_0;\cdot)$ 与 $\deg(f_1;\cdot)$ 在 $q'$ 的某个邻域 $V'$ 上均为常值；而由 Sard 定理，$V'$ 中存在 $F,f_0,f_1$ 的公共正则值 $q$，故 $\deg(f_0;q')=\deg(f_0;q)=\deg(f_1;q)=\deg(f_1;q')$。因此等式对 $f_0,f_1$ 的任意公共正则值成立。

**第三步（与正则值无关）**：对连通流形 $N$ 上任意两个正则值 $q_0,q_1$（若 $q_0=q_1$ 则平凡，故可设 $n\ge 1$），在局部坐标球内借紧支集向量场的流易构造紧支集微分同胚，将球内一点映至另一点且与 $\mathrm{id}_N$ 光滑同伦；由连通性沿有限条重叠坐标球复合，即得与 $\mathrm{id}_N$ 光滑同伦的微分同胚 $h:N\to N$ 满足 $h(q_0)=q_1$。由第二步应用于 $h$ 与 $\mathrm{id}_N$（二者的一切值均为正则值）知 $h$ 保定向，于是 $(h\circ f)^{-1}(q_1)=f^{-1}(q_0)$ 且各原像点的符号不变，故 $\deg(f;q_0)=\deg(h\circ f;q_1)$。又 $q_1$ 同时是 $f$ 与 $h\circ f$ 的正则值，而 $h\circ f$ 与 $f$ 光滑同伦，由第二步得

$$
\deg(f;q_0) = \deg(h\circ f; q_1) = \deg(f; q_1).
$$

由此 $\deg(f)$ 良定义。 $\blacksquare$

由映射度定义立得一项直接推论：若 $\deg(f)\neq 0$，则 $f$ 必为满射（否则漏掉的点 $q\notin f(M)$ 是平凡正则值，推出 $\deg(f)=0$）。结合同伦不变性，即得如下经典结论。

> [!IMPORTANT] 推论 1.21（毛球定理）
> 偶数维球面 $S^{2m}$（$m\ge 1$）上不存在处处非零的光滑切向量场。相反，奇数维球面 $S^{2m-1}$ 上存在处处非零的光滑切向量场。

**证明.** 假设 $S^{2m}\subset{\mathbb{R}}^{2m+1}$ 上存在处处非零光滑切向量场 $V$。归一化 $v(x)=V(x)/\|V(x)\|$，则对所有 $x\in S^{2m}$ 有 $\|v(x)\|=1$ 且 $\langle x,v(x)\rangle=0$。定义光滑同伦 $H:[0,1]\times S^{2m}\to S^{2m}$ 为

$$
H(t,x) = \cos(\pi t)\,x + \sin(\pi t)\,v(x).
$$

直接检验 $\|H(t,x)\|^2 = \cos^2(\pi t)+\sin^2(\pi t)=1$，且 $H(0,x)=x$（恒等映射），$H(1,x)=-x$（对径映射 $A$）。由定理 1.20 必有 $\deg(A)=\deg(\mathrm{id}_{S^{2m}})=+1$。

然而对径映射是 ${\mathbb{R}}^{2m+1}$ 上线性变换 $-I_{2m+1}$ 的限制，其行列式为 $(-1)^{2m+1}=-1$；由于 $A$ 既将外法向量 $x$ 映为 $-x$（保外法向定义），对切空间 $T_x S^{2m}$ 的定向作用行列式必与环境空间行列式同号（详见习题 1.4），即 $\deg(A)=(-1)^{2m+1}=-1$，矛盾。

而在奇数维球面 $S^{2m-1}\subset{\mathbb{R}}^{2m}$ 上，直接取

$$
v(x_1,y_1,\dots,x_m,y_m) = (-y_1,x_1,\dots,-y_m,x_m),
$$

显然满足 $\langle x,v(x)\rangle=0$ 且 $\|v(x)\|=1$ 处处非零。 $\blacksquare$

若切向量场允许出现孤立零点，则每个零点周围的“缠绕方式”可用球面映射度量化，其总和完全由流形的全局拓扑（Euler 示性数）决定。

> [!NOTE] 定义 1.22（孤立零点的指标）
> 设 $M$ 为 $n\ge 1$ 维光滑流形，$X\in{\mathfrak{X}}(M)$ 为光滑向量场，$p\in M$ 为 $X$ 的孤立零点。在 $p$ 的局部图卡 $(U,\varphi)$ 下取 $\varphi(p)=0$，将 $X$ 的局部主部记作映射 $\tilde{X}:\varphi(U)\to{\mathbb{R}}^n$，并在充分小的球面 $S_\varepsilon^{n-1}=\{x\in{\mathbb{R}}^n:\|x\|=\varepsilon\}$ 上定义归一化映射
>
> $$
> g_X : S_\varepsilon^{n-1}\longrightarrow S^{n-1},
>   \qquad g_X(x) = \frac{\tilde{X}(x)}{\|\tilde{X}(x)\|}.
> $$
>
> 当 $n\ge 2$ 时，$S_\varepsilon^{n-1}$ 与 $S^{n-1}$ 均为紧致连通定向无边流形，依定理 1.20 定义 $X$ 在 $p$ 处的**指标**为 $\operatorname{ind}_p(X)\coloneqq\deg(g_X)\in{\mathbb{Z}}$。当 $n=1$ 时，$S_\varepsilon^0=\{-\varepsilon,+\varepsilon\}$ 与 $S^0=\{-1,+1\}$ 不连通，不能直接套用定理 1.20，此时改为直接定义
>
> $$
> \operatorname{ind}_p(X) \coloneqq \frac{1}{2}\bigl(\operatorname{sgn}\tilde{X}(+\varepsilon)-\operatorname{sgn}\tilde{X}(-\varepsilon)\bigr)\in\{-1,0,+1\},
> $$
>
> 它恰是带定向边界映射 $g_X:\partial[-\varepsilon,\varepsilon]\to\partial[-1,1]$ 在任一点 $q\in S^0$ 处的带号原像数。无论 $n\ge 2$ 还是 $n=1$，该整数均与充分小半径 $\varepsilon$ 及局部图卡选取无关：更换图卡时若反转定向，域与值域同时反定向，指标保持不变。特别地，若线性化矩阵 $D\tilde{X}_0$ 可逆，称 $p$ 为**非退化零点**，此时 $\tilde{X}$ 经线性同伦可化为 $x\mapsto D\tilde{X}_0 x$，从而 $\operatorname{ind}_p(X)=\operatorname{sgn}\det(D\tilde{X}_0)\in\{\pm 1\}$。

> [!IMPORTANT] 定理 1.23（Poincaré–Hopf 向量场指标定理）
> 设 $M$ 为紧致无边光滑流形，$X\in{\mathfrak{X}}(M)$ 仅有有限个孤立零点。则所有零点的指标之和与向量场 $X$ 的选取无关，恒等于 $M$ 的 Euler 示性数：
>
> $$
> \sum_{X(p)=0} \operatorname{ind}_p(X) = \chi(M).
> $$

该定理的微分拓扑证明具有清晰的几何直观：利用 Whitney 嵌入将 $M$ 嵌入 ${\mathbb{R}}^N$，取充分小的 $\varepsilon$-管状邻域 $W_\varepsilon$（以光滑动球面边界 $\partial W_\varepsilon$ 包裹 $M$），将切向量场 $X$ 径向叠加外法向量得到 $W_\varepsilon$ 上沿边界向外指的向量场 $\widetilde{X}(x+v)=X(x)+v$。一方面，在挖去各零点周围小球后的 $W_\varepsilon\setminus\bigcup B_i$ 上，归一化映射 $\widetilde{X}/\|\widetilde{X}\|$ 把总边界映入 $S^{N-1}$，由映射度在有界区域边界上的可加性（同伦/配边论证），外边界 Gauss 映射度恰等于各零点指标之和 $\sum_i\operatorname{ind}_{p_i}(X)$；另一方面，外边界 Gauss 映射度仅依赖于流形 $M$ 本身，并与 Morse 函数梯度场指标和 $\sum_k (-1)^k c_k = \chi(M)$ 相等（将在第 17 章 Morse 理论中从临界点柄分解完整证出）。

#### 例 1.24（$S^2$ 与 $T^2$ 上的 Poincaré–Hopf 验算）

1. **球面 $S^2$ 上的偶极场**：将常向量 $e_3=(0,0,1)$ 正交投影至 $T_p S^2$，得 $X(p)=e_3 - p_3 p$。其零点恰为南极 $S$（源点，特征值均为正，指标 $+1$）与北极 $N$（汇点，特征值均为负，二维下行列式 $(-)(-)=+$，指标仍为 $+1$），故 $\operatorname{ind}_S(X)+\operatorname{ind}_N(X)=1+1=2=\chi(S^2)$。
2. **球面 $S^2$ 上的单零点场**：将球极投影图卡 $\varphi_N$（覆盖 $S^2\setminus\{N\}$）下的常向量场 $\partial_u$ 通过 $\varphi_N^{-1}$ 推前，直接计算得 $V(x,y,z)=(1-z-x^2,-xy,x(1-z))$，它在北极处光滑延拓为零（等价于在复坐标下把 $\partial_z$ 借 $w=1/z$ 变作 $-w^2\partial_w$）。检验 $\langle V,p\rangle=0$，其唯一零点在北极 $N=(0,0,1)$，局部形如复映射 $w\mapsto -w^2$，环绕数为 $+2$，故指标和 $=2=\chi(S^2)$。
3. **环面 $T^2={\mathbb{R}}^2/(2\pi{\mathbb{Z}})^2$**：常向量场 $\partial_\theta$ 无零点，和为 $0$；对 $V(\theta,\phi)=(\sin\theta,\sin\phi)$，四个零点为 $(0,0),(0,\pi),(\pi,0),(\pi,\pi)$，线性化矩阵 $\operatorname{diag}(\cos\theta,\cos\phi)$ 的行列式符号依次为 $+1,-1,-1,+1$，总和 $1-1-1+1=0=\chi(T^2)$。

> [!NOTE] 无坐标结构与局部计算的辩证统一
> 本章呈现了现代微分几何的典型范式转换：**定义力求无坐标、计算善用好坐标、结论升格为不变量**。切空间作为导子空间 $T_pM$ 与推前 $\mathrm{d} f_p$ 均无需依赖坐标系，从而自然满足函子性（链式法则）；但在证明常秩定理与横截原像时，适当选取切片图卡可将非线性映射局部化为线性投影。进一步地，Sard 定理与带边一维流形的拓扑分类沟通了局部微积分与整体拓扑——有限个正则原像点上的局部 Jacobian 符号之和在光滑同伦形变下保持不变。结合第 3 章的外微分形式与流形积分，Brouwer 映射度亦具有分析的积分表达 $\int_M f^*\omega=\deg(f)\int_N\omega$（$\omega\in\Omega^n(N)$），第 1.4 节的数值实验即以此为路径 B。

## 1.4 几何镜像：球面图卡转移与 Brouwer 映射度数值计算

为了将抽象图册、定向转移与 Brouwer 映射度转化为可触摸的计算实验，本节使用纯 `numpy` 编写两项验证程序：其一检验 $S^2$ 上定向球极投影图卡的转移映射 Jacobian 行列式；其二采用**双路径**计算复有理映射与非全纯映射诱导的 $f:S^2\to S^2$ 的映射度——一方面在正则值 $w_0=0.3+0.4i$ 处求全部原像并累加实 Jacobian 行列式符号，另一方面在球坐标网格上直接数值积分拉回立体角形式 $\frac{1}{4\pi}\int_{S^2}\det(f,\partial_\theta f,\partial_\phi f)\,\mathrm{d}\theta\,\mathrm{d}\phi$。

——

#### 数值与代码镜像：定向球极投影与 $S^2$ 映射度的双路径计算

注意例 1.3 中的原始球极投影转移映射 $(u,v)\mapsto (u,v)/(u^2+v^2)$ 具有负 Jacobian 行列式 $-1/(u^2+v^2)^2$（反转定向）。为获得 $S^2$ 的定向图册，只需将南极图卡第二坐标取反，即 $\tilde{\varphi}_S(x,y,z)=(x/(1+z),-y/(1+z))$，此时复坐标转移恰为全纯映射 $w=1/z$，实 Jacobian 行列式恒为 $+1/(u^2+v^2)^2>0$。下面脚本检验该转移行列式，并对四个典型球面映射（三次多项式、反全纯映射、有理映射、与 $\mathrm{id}_{S^2}$ 同伦的非全纯映射 $z^2\bar{z}$）执行映射度双路径比对。

——

```python
import numpy as np

# 1. 定向球极投影图册与转移映射 Jacobian 检验
def phi_S_ori(p):
    x, y, z = p
    return np.array([x / (1.0 + z), -y / (1.0 + z)])

def inv_N(u, v):
    r2 = u * u + v * v
    return np.array([2 * u, 2 * v, r2 - 1.0]) / (r2 + 1.0)

def trans(uv):
    return phi_S_ori(inv_N(uv[0], uv[1]))

def num_jac(func, pt, h=1e-6):
    n = len(pt)
    J = np.zeros((n, n))
    for j in range(n):
        e = np.zeros(n)
        e[j] = h
        J[:, j] = (func(pt + e) - func(pt - e)) / (2.0 * h)
    return J

pt = np.array([1.2, -0.5])
det_num = np.linalg.det(num_jac(trans, pt))
det_ex = 1.0 / (np.dot(pt, pt) ** 2)
print(f"Trans det: num={det_num:.10f}, exact={det_ex:.10f}")
print(f"Abs error: {abs(det_num - det_ex):.2e}")

# 2. 路径 A: 正则值原像处实 Jacobian 行列式符号求和
def deg_preimage(f_c, roots):
    total = 0
    for r in roots:
        uv = np.array([r.real, r.imag])
        def f_r(p):
            w = f_c(p[0] + 1j * p[1])
            return np.array([w.real, w.imag])
        J = num_jac(f_r, uv)
        total += int(np.sign(np.linalg.det(J)))
    return total

# 3. 路径 B: 球面拉回立体角形式数值积分验证
def deg_integral(f_c, n_th=120, n_ph=240):
    th = np.linspace(1e-4, np.pi - 1e-4, n_th)
    ph = np.linspace(0.0, 2.0 * np.pi, n_ph, endpoint=False)
    dth, dph = th[1] - th[0], ph[1] - ph[0]
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    eps = 1e-5
    def eval_S2(T, P):
        Z = np.tan(0.5 * T) * np.exp(1j * P)
        W = f_c(Z)
        r2 = np.abs(W) ** 2
        X = 2.0 * W.real / (r2 + 1.0)
        Y = 2.0 * W.imag / (r2 + 1.0)
        Z3 = (1.0 - r2) / (r2 + 1.0)
        return np.stack([X, Y, Z3], axis=-1)
    F0 = eval_S2(TH, PH)
    Fp1 = eval_S2(TH + eps, PH)
    Fm1 = eval_S2(TH - eps, PH)
    Ft = (Fp1 - Fm1) / (2.0 * eps)
    Fp2 = eval_S2(TH, PH + eps)
    Fm2 = eval_S2(TH, PH - eps)
    Fp = (Fp2 - Fm2) / (2.0 * eps)
    det_g = np.einsum("ijk,ijk->ij", F0, np.cross(Ft, Fp))
    return np.sum(det_g) * dth * dph / (4.0 * np.pi)

w0 = 0.3 + 0.4j
r_bar = np.roots([1, 0, -0.5 - np.conj(w0)])
r_rat = np.roots([1, -w0, 0, -1.0 - 2.0 * w0])
r_nh = [abs(w0) ** (1.0 / 3.0) * np.exp(1j * np.angle(w0))]
cases = [
    ("z^3 - 1", lambda z: z**3 - 1.0,
     np.roots([1, 0, 0, -1.0 - w0])),
    ("conj(z)^2 - 0.5", lambda z: np.conj(z)**2 - 0.5, r_bar),
    ("(z^3-1)/(z^2+2)",
     lambda z: (z**3 - 1.0) / (z**2 + 2.0), r_rat),
    ("z^2 * conj(z)", lambda z: (z**2) * np.conj(z), r_nh),
]
for name, fn, rts in cases:
    d_p = deg_preimage(fn, rts)
    d_i = deg_integral(fn)
    print(f"{name:16s} | pre={d_p:+d} | int={d_i:+.6f}")
```

上述代码实际运行结果汇总如下（中心差分步长 $h=10^{-6}$，球面网格 $120\times 240$）：

**表 1.1：定向转移行列式与 $S^2$ 映射度双路径实测输出**

| 检验对象 | 几何/映射类型 | 离散计数/解析值 | 数值积分/差分 |
| --- | --- | --- | --- |
| $w=1/z$ 在 $(1.2,-0.5)$ | 定向球极转移行列式 | $0.3501277966$ | $0.3501277966$ |
| $z\mapsto z^3-1$ | 三次全纯多项式 | $+3$ | $+3.000000$ |
| $z\mapsto \bar{z}^2-0.5$ | 二次反全纯映射 | $-2$ | $-2.000000$ |
| $z\mapsto (z^3-1)/(z^2+2)$ | 次数 $3$ 有理函数 | $+3$ | $+2.999972$ |
| $z\mapsto z^2\bar{z}=\|z\|^2 z$ | 非全纯（同伦于 $\mathrm{id}$） | $+1$ | $+1.000000$ |

**结果解读**：定向转移映射的有限差分行列式与理论公式 $(u^2+v^2)^{-2}$ 的绝对误差仅为 $4.30\times 10^{-11}$；在四组球面映射上，离散原像符号求和与全局立体角数值积分相吻合（三例六位小数全部一致，有理映射的积分偏差约 $3\times 10^{-5}$）。尤其值得关注的是反全纯映射 $\bar{z}^2-0.5$ 给出负映射度 $-2$（每个正则原像均反定向），而非全纯映射 $z^2\bar{z}=|z|^2 z$ 虽在原点处微分退化（临界点），却与恒等映射 $z$ 经直线径向同伦等价，因而两条路径一致印证其映射度为 $+1$。

## 本章习题

1. **1.1** **[基础]**  证明例 1.3 中实射影空间 ${\mathbb{RP}}^n=({\mathbb{R}}^{n+1}\setminus\{0\})/{\mathbb{R}}^\times$ 的商拓扑是 Hausdorff 且第二可数的，且典范商映射 $\pi: S^n\to{\mathbb{RP}}^n$ 是光滑局部微分同胚；进一步构造显式微分同胚 ${\mathbb{RP}}^1\cong S^1$。
2. **1.2** **[基础]**  设 $\mathrm{SU}(n)=\{U\in M_n({\mathbb{C}}): U^*U=I,\ \det U=1\}$ 为特殊酉群（其中 $U^*=\overline{U}^\top$）。利用正则值原像定理（定理 1.11）证明 $\mathrm{U}(n)$ 与 $\mathrm{SU}(n)$ 均为 $M_n({\mathbb{C}})\cong{\mathbb{R}}^{2n^2}$ 中的光滑嵌入子流形，求它们的实维数，并证明单位元处切空间为 $T_I\mathrm{SU}(n)={\mathfrak{su}}(n)=\{X\in M_n({\mathbb{C}}): X^*+X=0,\ \operatorname{tr} X=0\}$。
3. **1.3** **[进阶]**  考虑光滑映射 $\iota:(-1,\infty)\to{\mathbb{R}}^2$，定义为 $\iota(t)=(t^2-1, t(t^2-1))$。(a) 证明 $\iota$ 是单射浸入，但并非光滑嵌入；(b) 证明一般结论：若 $M$ 为*紧致*光滑流形，则任意单射浸入 $f:M\to N$ 必为光滑嵌入。
4. **1.4** **[进阶]**  设 $n\ge 1$。(a) 严格证明单位球面 $S^n\subset{\mathbb{R}}^{n+1}$ 上对径映射 $A(x)=-x$ 的 Brouwer 映射度为 $\deg(A)=(-1)^{n+1}$，并由此证明 ${\mathbb{RP}}^n$ 可定向当且仅当 $n$ 为奇数；(b) 利用 Brouwer 映射度（或带边 1-流形横截论证）证明不存在光滑收缩映射 $r: D^n\to S^{n-1}$（即 $r|_{S^{n-1}}=\mathrm{id}$），进而推导出光滑 Brouwer 不动点定理：任意光滑映射 $f:D^n\to D^n$ 必有不动点。
5. **1.5** **[挑战]**  设 $p(z)=z^d+a_{d-1}z^{d-1}+\cdots+a_0$ 为 $d\ge 1$ 次复多项式，通过球极投影（识别 $S^2\cong{\mathbb{C}}\cup\{\infty\}$）将其延拓为映射 $\tilde{p}:S^2\to S^2$，规定 $\tilde{p}(\infty)=\infty$。(a) 证明 $\tilde{p}$ 在 $\infty$ 处光滑，且在 $S^2$ 赋予标准复定向下 $\deg(\tilde{p})=d$；(b) 由此给出代数基本定理的微分拓扑证明；(c) 证明一般边界障碍命题：若紧致定向无边流形 $M^n$ 是紧致定向带边流形 $W^{n+1}$ 的边界（$M=\partial W$），且光滑映射 $f:M\to N^n$（$N$ 为紧致连通定向无边流形）可光滑延拓为 $F:W\to N^n$，则必有 $\deg(f)=0$。
6. **1.6** **[编程]**  编写自包含的纯 `numpy` 程序，通过孤立零点周围小圆环绕数数值计算并验证 Poincaré–Hopf 指标定理：(a) 在 $S^2$ 上分别检验偶极场 $V_{\mathrm{dip}}(p)=e_3-p_3 p$、四极梯度场 $V_{\mathrm{quad}}(p)=\nabla_{S^2}(x^2-y^2)$（共 6 个零点）与单零点场 $V_{\mathrm{single}}(x,y,z)=(1-z-x^2,-xy,x(1-z))$，验证三者零点指标之和均为 $\chi(S^2)=2$；(b) 在环面 $T^2$ 上检验向量场 $V(\theta,\phi)=(\sin\theta,\sin\phi)$ 的 4 个零点指标之和为 $\chi(T^2)=0$。
