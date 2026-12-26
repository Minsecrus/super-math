# 第 6 章 谱图论与扩图构造

> [!TIP] 用单个特征值刻画全局瓶颈与随机混合
> 在 $n$ 顶点环 $C_n$ 上作随机游走，即使走上数千步仍滞留在起点附近；而若保持每个顶点的度数仅为常数 $d$，将边重新织成一张高度连通的稀疏网络，随机游走只需 $O(\log n)$ 步便几乎均匀覆盖全图。谱图论揭示了图的线性代数特征值与组合几何瓶颈之间的精确对应：
>
> 1. **二次型与代数连通度**：图 Laplacian 的二次型 $x^\top L x=\sum_{uv\in E}(x_u-x_v)^2$ 度量顶点势函数的离散 Dirichlet 能量。Courant–Fischer 极小极大原理将第二小特征值 $\lambda_2$ 刻画为一切非平凡势函数的最小能量商；$\lambda_2>0$ 当且仅当图连通，且 $\lambda_2$ 越大，图越难被低代价切开。
> 2. **Cheeger 等周界与游走混合**：离散 Cheeger 双边不等式 $\frac{h^2}{2}\le \lambda_2\le 2h$ 将难以直接计算的组合电导 $h(G)$ 与多项式时间可求的谱隙 $\lambda_2$ 建立定量联系，其证明本身更直接给出基于 Fiedler 向量排序的扫面割算法；该谱隙还控制懒惰游走的总变差收敛速率。在正则图上，同时控制两端的非平凡邻接特征值可由 Expander Mixing Lemma 得到边分布的伪随机性。
> 3. **谱隙极限与组合构造**：有限正则图的谱隙不能无限增大——普遍覆盖树上的 Catalan 闭走计数迫使非平凡特征值渐近不小于 $2\sqrt{d-1}$（Alon–Boppana 界）。达到此极限的 Ramanujan 图具有最优扩张，而 Zig-Zag 乘积仅用初等组合迭代即可显式构造常数度扩图族。

## 6.1 邻接矩阵、图 Laplacian、Courant–Fischer 与代数连通度

设 $G=(V,E)$ 为含 $n=|V|$ 个顶点的有限无向简单图（允许边带正权，本节默认单位边权且无孤立点）。矩阵与特征值理论将图的邻接关系转化为欧氏空间 ${\mathbb{R}}^V\cong{\mathbb{R}}^n$ 上的对称线性算子。

> [!NOTE] 定义 6.1（邻接矩阵、组合与归一化 Laplacian）
> 设 $G=(V,E)$ 的顶点度向量为 $d=(d_u)_{u\in V}$（$d_u>0$），度对角阵 $D\coloneqq\operatorname{diag}(d_1,\dots,d_n)$。
>
> 1. **邻接矩阵** $A\in{\mathbb{R}}^{n\times n}$ 满足 $A_{uv}=\mathbf{1}_{uv\in E}$；若 $G$ 为 $d$-正则图，记其按降序排列的实特征值为 $d=\alpha_1\ge\alpha_2\ge\dots\ge\alpha_n\ge -d$，并定义非平凡谱半径 $\alpha(G)\coloneqq\max(|\alpha_2|,|\alpha_n|)$ 与归一化扩张参数 $\gamma(G)\coloneqq\alpha(G)/d$。
> 2. **组合 Laplacian** 定义为 $L\coloneqq D-A$，其按升序排列的特征值记作 $0=\mu_1\le\mu_2\le\dots\le\mu_n$。
> 3. **归一化 Laplacian** 定义为 $\mathcal{L}\coloneqq D^{-1/2}LD^{-1/2}=I-D^{-1/2}AD^{-1/2}$，其按升序排列的特征值记作 $0=\lambda_1\le\lambda_2\le\dots\le\lambda_n\le 2$。对 $d$-正则图，有 $\mathcal{L}=I-\frac{1}{d}A$ 及 $\lambda_k=1-\alpha_k/d$。

为每条无向边 $e=uv\in E$ 任选一个定向，构造 $|E|\times n$ 关联矩阵 $B$（$B_{e,u}=1, B_{e,v}=-1$，其余为 $0$）。直接乘积表明 $L=B^\top B$ 与边定向无关，故对任意 $x\in{\mathbb{R}}^n$ 成立离散能量恒等式：

$$
x^\top L x = \|Bx\|_2^2 = \sum_{uv\in E} (x_u - x_v)^2 \ge 0. \tag{6.1}
$$

作变量代换 $y=D^{-1/2}x$，即得归一化 Laplacian 的广义 Rayleigh 商：

$$
\frac{x^\top \mathcal{L} x}{x^\top x}
  = \frac{y^\top L y}{y^\top D y}
  = \frac{\sum_{uv\in E}(y_u-y_v)^2}{\sum_{u\in V} d_u y_u^2}. \tag{6.2}
$$

利用不等式 $(y_u-y_v)^2\le 2(y_u^2+y_v^2)$ 对所有边求和，得 $y^\top L y\le 2\sum_{u\in V} d_u y_u^2 = 2 y^\top D y$，这立即可证 $\mathcal{L}$ 的全部特征值均落在区间 $[0,2]$ 内。

> [!IMPORTANT] 定理 6.2（Courant–Fischer 极小极大变分原理）
> 设 $M\in{\mathbb{R}}^{n\times n}$ 为实对称矩阵，按升序记其特征值为 $\theta_1\le\theta_2\le\dots\le\theta_n$。则对每个 $1\le k\le n$ 成立
>
> $$
> \theta_k
>   = \min_{\dim U = k}\;\max_{0\neq x\in U} \frac{x^\top M x}{x^\top x}
>   = \max_{\dim W = n-k+1}\;\min_{0\neq x\in W} \frac{x^\top M x}{x^\top x}. \tag{6.3}
> $$

**证明.** 由实对称矩阵谱定理，存在标准正交特征基 $v_1,\dots,v_n$ 满足 $M v_j=\theta_j v_j$。取 $U_0\coloneqq\operatorname{span}\{v_1,\dots,v_k\}$（维数为 $k$），对任意非零 $x=\sum_{j=1}^k c_j v_j\in U_0$，有

$$
\frac{x^\top M x}{x^\top x}
  = \frac{\sum_{j=1}^k \theta_j c_j^2}{\sum_{j=1}^k c_j^2} \le \theta_k,
$$

故极小极大值不超过 $\theta_k$。另一方面，对任意 $k$ 维子空间 $U$，令 $W_0\coloneqq\operatorname{span}\{v_k,\dots,v_n\}$（维数为 $n-k+1$）。因 $\dim U + \dim W_0 = n+1 > n$，交空间 $U\cap W_0$ 必含非零向量 $x=\sum_{j=k}^n c_j v_j$，其 Rayleigh 商满足

$$
\frac{x^\top M x}{x^\top x}
  = \frac{\sum_{j=k}^n \theta_j c_j^2}{\sum_{j=k}^n c_j^2} \ge \theta_k,
$$

从而 $\max_{0\neq x\in U}\frac{x^\top Mx}{x^\top x}\ge \theta_k$。两方向合并即得第一等式；将 $M$ 换为 $-M$ 即得对偶的极大极小公式。 $\blacksquare$

> [!IMPORTANT] 命题 6.3（连通分量数、代数连通度与加边交错性质）
> 设无向图 $G=(V,E)$ 无孤立点。
>
> 1. $L$（以及 $\mathcal{L}$）的零特征值重数恰等于 $G$ 的**连通分量**个数；特别地，$G$ 连通当且仅当**代数连通度**（Fiedler 值）$\mu_2>0$（等价于 $\lambda_2>0$）。此外，$\lambda_n=2$ 当且仅当 $G$ 含有至少一个非平凡二部连通分量。
> 2. 若 $G$ 连通，则 $\lambda_2 = \min\bigl\{\frac{y^\top L y}{y^\top D y} : y\neq 0,\ y^\top D\mathbf{1}=0\bigr\}$，达到最小值的向量 $y$（对应 $\mathcal{L}$ 的特征向量 $D^{1/2}y$）称为 **Fiedler 向量**。
> 3. **加边单调与交错性**：在 $G$ 中增添一条新边 $e=uv$ 得 $G'$，其组合 Laplacian $L'=L+(e_u-e_v)(e_u-e_v)^\top$ 的特征值满足 $\mu_k\le\mu'_k\le\mu_{k+1}$（$1\le k<n$）。

**证明.** (1) 由 (6.1)，$Lx=0\iff x^\top Lx=0\iff$ 每条边两端 $x_u=x_v\iff x$ 在每个连通分量上取常值。因此 $\ker L$ 以各连通分量的指示向量为基，维数等于连通分量数；$\ker\mathcal{L}=D^{1/2}\ker L$ 同理。若 $\lambda_n=2$，则存在非零 $y$ 使 $\sum_{uv\in E}(y_u+y_v)^2 = 2y^\top Dy - y^\top Ly = 0$，即相邻顶点必满足 $y_u=-y_v$；在 $y$ 非零的连通分量上，按 $y_u$ 的正负号可将顶点分为两个独立集，故该分量是二部图（反之在二部分量左右两侧赋 $\pm 1$ 即得 $\lambda_n=2$）。

(2) 对连通图，$\mathcal{L}$ 的零特征空间由单位向量 $v_1=\operatorname{vol}(V)^{-1/2}D^{1/2}\mathbf{1}$ 张成。由定理 6.2，$\lambda_2=\min_{x\perp v_1}\frac{x^\top\mathcal{L}x}{x^\top x}$，代换 $x=D^{1/2}y$ 即得约束 $y^\top D\mathbf{1}=0$。

(3) 对任意 $x\in{\mathbb{R}}^n$ 有 $x^\top L' x = x^\top L x + (x_u-x_v)^2 \ge x^\top L x$，由定理 6.2 立得 $\mu'_k\ge\mu_k$。另取 $L$ 的前 $k+1$ 个特征向量张成子空间 $U_{k+1}$，施加单条线性约束 $x_u=x_v$ 得到维数至少 $k$ 的子空间 $U'\subseteq U_{k+1}$；在 $U'$ 上 $x^\top L'x = x^\top Lx \le \mu_{k+1}\|x\|_2^2$，故由定理 6.2 得 $\mu'_k\le \mu_{k+1}$。 $\blacksquare$

> [!IMPORTANT] 命题 6.4（Kirchhoff 矩阵树定理与有效电阻公式）
> 设 $G=(V,E)$ 为连通无向简单图，组合 Laplacian $L$ 的非零特征值为 $\mu_2\le\dots\le\mu_n$。将每条边视作 $1\,\Omega$ 电阻，记 $L^+$ 为 $L$ 在 $\mathbf{1}^\perp$ 上的 Moore–Penrose 伪逆（在 $\mathbf{1}^\perp$ 上将 $\mu_k$ 映为 $\mu_k^{-1}$）。则：
>
> 1. $G$ 的生成树总数 $\tau(G)$ 等于删去任意一顶点对应行列后主子式 $\det L_{-v}$ 的公共值，且满足
>
> $$
> \tau(G) = \det L_{-v} = \frac{1}{n}\prod_{k=2}^{n}\mu_k. \tag{6.4}
> $$
> 2. 从顶点 $u$ 输入 $1\,\mathrm{A}$ 电流、从 $v$ 导出 $1\,\mathrm{A}$ 电流时的**有效电阻**为 $R_{\mathrm{eff}}(u,v)=(e_u-e_v)^\top L^+(e_u-e_v)$；在 $u,v$ 间新增一条单位权边后，生成树数乘以因子 $1+R_{\mathrm{eff}}(u,v)$。

**证明.** (1) 取 $|E|\times n$ 定向关联矩阵 $B$ 使 $L=B^\top B$，删去第 $v$ 列得 $B_{-v}$ 使 $L_{-v}=B_{-v}^\top B_{-v}$。由 Cauchy–Binet 公式，$\det L_{-v}=\sum_{|F|=n-1}(\det B_{-v,F})^2$。对任意 $n-1$ 条边组成的子图 $F$：若 $F$ 含圈，沿圈各行带符号相加为零故 $\det B_{-v,F}=0$；若 $F$ 为生成树，按叶节点向根 $v$ 逐次剥离可将 $B_{-v,F}$ 排成对角元全为 $\pm 1$ 的三角阵，故 $(\det B_{-v,F})^2=1$，从而 $\det L_{-v}=\tau(G)$。另一方面，特征多项式 $\det(tI-L)=t\prod_{k=2}^n(t-\mu_k)$ 的一次项系数为 $(-1)^{n-1}\prod_{k=2}^n\mu_k$，亦等于 $(-1)^{n-1}\sum_{v\in V}\det L_{-v}=(-1)^{n-1}n\tau(G)$，立得 (6.4)。

(2) 令 $v$ 接地（电势置零），电势方程化为 $L_{-v}\phi=e_u$（删去 $v$ 分量），故有效电阻 $R_{\mathrm{eff}}(u,v)=\phi_u = e_u^\top L_{-v}^{-1} e_u = (e_u-e_v)^\top L^+(e_u-e_v)$。补加边 $uv$ 使接地矩阵变为 $L_{-v}+e_u e_u^\top$，由矩阵行列式引理 $\det(L_{-v}+e_u e_u^\top)=\det(L_{-v})\bigl(1+e_u^\top L_{-v}^{-1}e_u\bigr)=\tau(G)\bigl(1+R_{\mathrm{eff}}(u,v)\bigr)$。 $\blacksquare$

有效电阻不仅是随机生成树边缘概率（在无权连通图中，由矩阵树定理知边 $e$ 落入均匀随机生成树的概率恰为 $R_{\mathrm{eff}}(e)$），更是稠密图**谱稀疏化**（spectral sparsification）的核心重要性权重。对一般正权连通图 $G=(V,E,w)$，其组合 Laplacian 为 $L_G\coloneqq\sum_{e\in E} w_e b_e b_e^\top$（$b_e=e_u-e_v$），边 $e$ 的无量纲**电学杠杆分数**定义为 $\tau_e\coloneqq w_e R_{\mathrm{eff}}(e)=w_e b_e^\top L_G^+ b_e$。对全图求和立得 **Foster 恒等式**：

$$
\sum_{e\in E} w_e R_{\mathrm{eff}}(e)
  = \operatorname{Tr}\!\Bigl(L_G^+\sum_{e\in E} w_e b_e b_e^\top\Bigr)
  = \operatorname{Tr}(L_G^+ L_G) = n - 1. \tag{6.5}
$$

> [!NOTE] 定义 6.5（$(1\pm\varepsilon)$-谱稀疏化图）
> 设 $G=(V,E,w)$ 为正权无向图，$\varepsilon\in(0,1)$。若带正权子图 $H=(V,E_H,w_H)$（$E_H\subseteq E$）在半正定 Loewner 序下满足
>
> $$
> \begin{aligned}
>   &(1-\varepsilon)\,L_G \preceq L_H \preceq (1+\varepsilon)\,L_G \\
>   &\Longleftrightarrow\ \forall x\in{\mathbb{R}}^n,\ (1-\varepsilon)\,x^\top L_G x \le x^\top L_H x \le (1+\varepsilon)\,x^\top L_G x,
> \end{aligned} \tag{6.6}
> $$
>
> 则称 $H$ 为 $G$ 的 **$(1\pm\varepsilon)$-谱稀疏化图**（spectral sparsifier）。

谱稀疏化在 $1\pm\varepsilon$ 因子内保持每个向量 $x$ 的能量 $x^\top L_G x$。取 $x$ 为顶点子集的指示向量，便得到相应割容量的近似界。割稀疏化仅对这类向量要求近似，因而严格弱于谱稀疏化。由 Courant–Fischer 变分原理，全部 Laplacian 特征值也满足 $1\pm\varepsilon$ 的近似界。若 $G$ 连通，则在 $\mathbf{1}^\perp$ 上对 (6.6) 中的矩阵取逆使 Loewner 序反向，故任意两点 $u,v$ 间的有效电阻满足

$$
\frac{R_{\mathrm{eff}}^G(u,v)}{1+\varepsilon}
  \le R_{\mathrm{eff}}^H(u,v)
  \le \frac{R_{\mathrm{eff}}^G(u,v)}{1-\varepsilon}.
$$

下面的定理表明，即使 $G$ 有 $\Theta(n^2)$ 条边，也能将其谱稀疏化到近线性乃至线性规模。

> [!IMPORTANT] 定理 6.6（有效电阻采样与 BSS 线性规模谱稀疏化定理）
> 设 $G=(V,E,w)$ 为 $n$ 顶点正权连通无向图，$\varepsilon\in(0,1)$。
>
> 1. **有效电阻采样（$O(n\log n/\varepsilon^2)$ 条边）**：取失效概率 $\delta\in(0,1)$，按概率分布 $p_e\coloneqq \frac{w_e R_{\mathrm{eff}}(e)}{n-1}$（由 (6.5) 归一化）独立有放回抽取 $q\ge \lceil 6\varepsilon^{-2}(n-1)\ln(2n/\delta)\rceil$ 条边 $e_1,\dots,e_q$，每次将所抽边以重加权系数 $\frac{w_{e_t}}{q p_{e_t}}$ 累加入图 $H$（即 $L_H=\frac{1}{q}\sum_{t=1}^q \frac{w_{e_t}}{p_{e_t}} b_{e_t} b_{e_t}^\top$）。则以至少 $1-\delta$ 的概率，$H$ 是 $G$ 的 $(1\pm\varepsilon)$-谱稀疏化图。取满足条件的最小 $q$ 时，合并重边后至多含 $O(\varepsilon^{-2}n\log(n/\delta))$ 条边，固定 $\delta$ 即得上述规模。
> 2. **Batson–Spielman–Srivastava（BSS）线性规模谱稀疏化（$O(n/\varepsilon^2)$ 条边）**：对任意参数 $d>1$，存在可在多项式时间内确定性构造的重加权子图 $H$，其边数至多为 $\lceil d(n-1)\rceil$，且满足谱近似界
>
> $$
> \left(1 - \frac{1}{\sqrt{d}}\right)^2 L_G
>     \preceq L_H \preceq
>     \left(1 + \frac{1}{\sqrt{d}}\right)^2 L_G \tag{6.7}
> $$
>
>   （适当缩放权重并取 $d=\Theta(\varepsilon^{-2})$ 即得边数为 $O(n/\varepsilon^2)$ 的 $(1\pm\varepsilon)$-谱稀疏化图）。

**证明.** **(1) 各向同性归约与矩阵 Chernoff 界**：令投影阵 $\Pi\coloneqq L_G^+ L_G = I - \frac{1}{n}\mathbf{1}\mathbf{1}^\top$（即 $\mathbf{1}^\perp$ 上的正交投影），并对每条边定义归一化向量 $v_e\coloneqq \sqrt{w_e}\,(L_G^+)^{1/2} b_e\in\mathbf{1}^\perp$。直接检验：

$$
\sum_{e\in E} v_e v_e^\top = (L_G^+)^{1/2} L_G (L_G^+)^{1/2} = \Pi,
  \qquad
  \|v_e\|_2^2 = w_e b_e^\top L_G^+ b_e = w_e R_{\mathrm{eff}}(e) = (n-1)p_e.
$$

由于 $\ker L_H\supseteq \operatorname{span}\{\mathbf{1}\}=\ker L_G$，不等式 (6.6) 等价于在子空间 $\mathbf{1}^\perp$ 上成立 $(1-\varepsilon)\Pi \preceq (L_G^+)^{1/2} L_H (L_G^+)^{1/2} \preceq (1+\varepsilon)\Pi$。将左端写成独立同分布随机半正定矩阵之和 $\sum_{t=1}^q Y_t$，其中 $Y_t\coloneqq \frac{1}{q p_{e_t}} v_{e_t} v_{e_t}^\top$。计算期望与一致谱范数上界：

$$
\mathbb{E}\Bigl[\sum_{t=1}^q Y_t\Bigr] = \sum_{e\in E} p_e\cdot\frac{v_e v_e^\top}{p_e} = \Pi,
  \qquad
  \|Y_t\|_2 = \frac{\|v_{e_t}\|_2^2}{q p_{e_t}} = \frac{n-1}{q} \eqqcolon R.
$$

按有效电阻采样恰使每个随机秩一矩阵 $Y_t$ 的算子范数都精准对齐为同一极小常数 $R=(n-1)/q$（参见卷十第 4 章杠杆分数采样）。调用矩阵 Chernoff 不等式（卷七第 4 章）：对独立半正定矩阵之和 $\sum_{t=1}^q Y_t$（满足 $0\preceq Y_t\preceq R\Pi$ 与 $\mathbb{E}[\sum Y_t]=\Pi$），其在 $\mathbf{1}^\perp$ 上至少一个特征值偏离 $1$ 超过 $\varepsilon$ 的概率满足

$$
\mathbb{P}\!\bigl[\|\textstyle\sum_{t=1}^q Y_t - \Pi\|_2 > \varepsilon\bigr]
  \le 2(n-1)\exp\!\left(-\frac{\varepsilon^2}{3R}\right)
  = 2(n-1)\exp\!\left(-\frac{\varepsilon^2 q}{3(n-1)}\right).
$$

代入 $q\ge 6\varepsilon^{-2}(n-1)\ln(2n/\delta)$（实际 $3\varepsilon^{-2}(n-1)\ln(2n/\delta)$ 已足），失效概率不超过 $\delta$。

**(2) BSS 双障碍势函数论证骨架**：在各向同性化后（$\sum_{e\in E} v_e v_e^\top=\Pi$，工作于 $n-1$ 维空间 $\mathbf{1}^\perp$），从 $A_0=0$ 出发逐次选取一条边 $e_t$ 与正权 $s_t>0$ 更新 $A_{t+1}=A_t + s_t v_{e_t} v_{e_t}^\top$，共行 $T=\lceil d(n-1)\rceil$ 步。引入控制最大与最小特征值的上下**障碍势函数**（barrier potentials）：

$$
\Phi^u(A) \coloneqq \operatorname{Tr}\bigl((u\Pi - A)^{-1}\bigr),
  \qquad
  \Phi_\ell(A) \coloneqq \operatorname{Tr}\bigl((A - \ell\Pi)^{-1}\bigr),
$$

要求全程保持 $\ell_t\Pi \prec A_t \prec u_t\Pi$ 且 $\Phi^{u_t}(A_t)\le \varepsilon_u$、$\Phi_{\ell_t}(A_t)\le \varepsilon_\ell$。每步将上界右移 $\delta_u$、下界右移 $\delta_\ell$（满足 $0<\delta_\ell<\delta_u$），由 Sherman–Morrison 秩一求逆公式，加入 $s v_e v_e^\top$ 保持双障碍不增的充要条件可化为两个关于 $v_e$ 的二次型不等式 $L(v_e)\ge s^{-1} \ge U(v_e)$。对所有边 $e\in E$ 求和并利用 $\sum_{e\in E} v_e v_e^\top = \Pi$ 与迹恒等式，可证当 $\delta_u,\delta_\ell,\varepsilon_u,\varepsilon_\ell$ 满足临界配平条件时必有 $\sum_e L(v_e) \ge \sum_e U(v_e)$，从而由平均原理必存在至少一条边 $e$ 与权 $s>0$ 同时满足 $L(v_e)\ge s^{-1}\ge U(v_e)$。迭代 $T=\lceil d(n-1)\rceil$ 步后，上界特征值与下界特征值之比不超过 $\bigl(\frac{\sqrt{d}+1}{\sqrt{d}-1}\bigr)^2$，适当常数重标即得 (6.7)。 $\blacksquare$

当取 $G=K_n$ 时，定理 6.6(2) 给出的稀疏化图仅有 $O(n/\varepsilon^2)$ 条边却在 $1\pm\varepsilon$ 内逼近完全图的所有非零特征值，其谱性质与第 6.3 节的 Ramanujan 扩图遥相呼应。

> **注 6.7（近线性时间 Laplacian 线性方程组求解器）**：
对称对角占优（SDD）线性系统与图 Laplacian 方程 $L_G x = b$（$b\perp\mathbf{1}$）的求解是图算法、电网络分析与离散偏微分方程的核心子程序。将谱稀疏化与数值线性代数相结合，可将求解精度 $\varepsilon$ 的时间复杂度从稠密消元的 $O(n^3)$ 降至近线性 $\widetilde{O}(m\log(1/\varepsilon))$（Spielman–Teng 框架及其简化版本），其三大技术支柱环环相扣：

1. **谱预处理与低伸展生成树**：借助低伸展生成树（low-stretch spanning tree）加少量非树边构造超稀疏谱预处理器 $L_H$，使广义条件数 $\kappa(L_H^+ L_G)$ 降至常数或 $\operatorname{polylog} n$，从而配合预条件共轭梯度法（卷十第 3 章）在 $O(\sqrt{\kappa}\log(1/\varepsilon))$ 次稀疏矩阵-向量乘内收敛；
2. **稀疏 Cholesky / Schur 补递归消除**：在消去低度顶点（或树状分支）时，利用定理 6.6 对消元产生的稠密 Schur 补团边作局部谱稀疏化，防止边数膨胀，从而以对数层递归保持每层 $O(n\,\operatorname{polylog} n)$ 边规模；
3. **Johnson–Lindenstrauss 近似有效电阻**：注意到 $R_{\mathrm{eff}}(u,v)=\|(L_G^+)^{1/2}(e_u-e_v)\|_2^2 = \|W^{1/2} B L_G^+ (e_u-e_v)\|_2^2$，借助卷七第 4 章的 Johnson–Lindenstrauss 随机投影矩阵 $Q\in{\mathbb{R}}^{k\times m}$（$k=O(\varepsilon^{-2}\log n)$），仅需求解 $k$ 个形如 $L_G z_j = (Q W^{1/2} B)^\top e_j$ 的 Laplacian 方程，即可在 $\widetilde{O}(m/\varepsilon^2)$ 时间内同时近似全图所有边的有效电阻，从而与采样稀疏化形成自举闭环。

近线性 Laplacian 求解器进而成为第 7 章现代近线性时间最大流、最小费用流与内点法（卷十第 11 章）的底层数值引擎。

#### 例 6.8（$n$-圈 $C_n$ 的完整谱与 $3$-维立方体 $Q_3$ 的谱分解）

1. 在 $2$-正则 $n$-圈 $C_n$（顶点标号 ${\mathbb{Z}}/n{\mathbb{Z}}$）上，由第 5 章循环群特征标 $u_k(j)=e^{2\pi i kj/n}$ 立得 $A u_k = 2\cos(\frac{2\pi k}{n})u_k$（$0\le k<n$）。于是归一化 Laplacian 特征值为 $\lambda=1-\cos(\frac{2\pi k}{n})$，第二小特征值为

$$
\lambda_2(C_n) = 1 - \cos\!\left(\frac{2\pi}{n}\right) = 2\sin^2\!\left(\frac{\pi}{n}\right) \sim \frac{2\pi^2}{n^2}.
$$

  当 $n=6$ 时，$\mathcal{L}$ 的谱为 $0,\tfrac{1}{2},\tfrac{1}{2},\tfrac{3}{2},\tfrac{3}{2},2$（因 $C_6$ 是偶圈二部图故含特征值 $2$）。
2. 在 $3$-正则立方体 $Q_3$（顶点集 $\mathbb{F}_2^3$）上，Walsh–Hadamard 基 $\chi_S(x)=(-1)^{S\cdot x}$ 恰为 $L$ 的特征基：翻转一条棱仅当所翻坐标属于 $S$ 时改变 $\chi_S$ 符号，故 $L\chi_S = 2|S|\chi_S$。于是 $L$ 的特征值为 $0$（重数 $1$）、$2$（重数 $3$）、$4$（重数 $3$）、$6$（重数 $1$）。由 Kirchhoff 矩阵树定理，删去任一顶点后的主子式（即生成树总数）为 $\frac{1}{8}\cdot 2^3\cdot 4^3\cdot 6 = 384$。

## 6.2 Cheeger 离散等周不等式、扫面割与随机游走谱隙

图 $G$ 是否有“稀疏瓶颈”由其电导（离散等周常数）衡量。寻找精确最小电导割是 $\mathsf{NP}$-难问题，但归一化 Laplacian 的第二特征值 $\lambda_2$ 既从上下两面夹逼电导，又能直接在多项式时间内导出近似最优割。

> [!NOTE] 定义 6.9（体积与图的电导（Cheeger 常数））
> 对子集 $S\subseteq V$，定义其**体积** $\operatorname{vol}(S)\coloneqq\sum_{u\in S} d_u$，边边界 $\partial S\coloneqq\{\{u,v\}\in E : u\in S,\ v\notin S\}$。当 $0<\operatorname{vol}(S)<\operatorname{vol}(V)$ 时，定义割 $(S, V\setminus S)$ 的**电导**（conductance）与整张图的 **Cheeger 常数**为
>
> $$
> \phi(S) \coloneqq \frac{|\partial S|}{\min\bigl(\operatorname{vol}(S),\,\operatorname{vol}(V\setminus S)\bigr)},
>   \qquad
>   h(G) \coloneqq \min_{\emptyset\neq S\subsetneq V} \phi(S). \tag{6.8}
> $$
>
> 在 $d$-正则图中，$\operatorname{vol}(S)=d|S|$，故 $\phi(S)=\frac{|\partial S|}{d\min(|S|,n-|S|)}$。

> [!IMPORTANT] 定理 6.10（离散 Cheeger 双边不等式与扫面割算法保证）
> 设 $G=(V,E)$ 为无孤立点的连通无向图，记归一化 Laplacian $\mathcal{L}$ 的第二小特征值为 $\lambda_2$。则成立
>
> $$
> \frac{h(G)^2}{2} \le \lambda_2 \le 2\,h(G)
>   \qquad\Bigl(\text{等价地 }\frac{\lambda_2}{2}\le h(G)\le \sqrt{2\lambda_2}\Bigr). \tag{6.9}
> $$
>
> 进一步，设 $y\in{\mathbb{R}}^n$ 为满足 $y^\top D\mathbf{1}=0$ 的任意非零向量且 $\rho\coloneqq\frac{y^\top L y}{y^\top D y}$。将顶点按 $y_{v_1}\le y_{v_2}\le\dots\le y_{v_n}$ 排序，则 $n-1$ 个前缀**扫面割**（sweep cut）$S_k\coloneqq\{v_1,\dots,v_k\}$（$1\le k<n$）中必存在至少一个满足 $\phi(S_k)\le \sqrt{2\rho}$。取 $y$ 为 Fiedler 向量即得 $\phi(S_k)\le \sqrt{2\lambda_2}$。

**证明.** **上界 $\lambda_2\le 2h(G)$**：取达到 $h(G)$ 的子集 $S$，不妨设 $\operatorname{vol}(S)\le\operatorname{vol}(V)/2$（否则改取 $V\setminus S$）。记 $c\coloneqq\operatorname{vol}(S)/\operatorname{vol}(V)\le 1/2$，令 $y\coloneqq\mathbf{1}_S - c\mathbf{1}$。直接检验 $y^\top D\mathbf{1}=\operatorname{vol}(S)-c\operatorname{vol}(V)=0$，且

$$
y^\top L y = |\partial S|,
  \qquad
  y^\top D y = \operatorname{vol}(S)(1-c)^2 + \operatorname{vol}(V\setminus S)c^2
             = \operatorname{vol}(S)(1-c) \ge \frac{1}{2}\operatorname{vol}(S).
$$

代入命题 6.3(2) 的变分公式，立得 $\lambda_2\le \frac{y^\top L y}{y^\top D y}\le \frac{2|\partial S|}{\operatorname{vol}(S)} = 2h(G)$。

**下界 $h(G)\le\sqrt{2\lambda_2}$ 与扫面割**：重标顶点使 $y_1\le y_2\le\dots\le y_n$。取最小指标 $j\in[n]$ 使 $\sum_{a=1}^j d_a \ge \operatorname{vol}(V)/2$，并作平移 $z\coloneqq y - y_j\mathbf{1}$，则 $z_1\le\dots\le z_j=0\le\dots\le z_n$。因 $L\mathbf{1}=0$ 且 $y^\top D\mathbf{1}=0$，有

$$
z^\top L z = y^\top L y,
  \qquad
  z^\top D z = y^\top D y + y_j^2\operatorname{vol}(V) \ge y^\top D y,
$$

故新商 $\rho'\coloneqq\frac{z^\top L z}{z^\top D z}\le \rho$。注意 $z$ 必非零（否则 $y$ 为常向量，与 $y\neq 0$ 及 $y^\top D\mathbf{1}=0$ 矛盾）；伸缩 $z$ 使其满足 $z_1^2+z_n^2=1$（不改变 $\rho'$ 与排序）。

在区间 $[z_1,z_n]$ 上按概率密度 $p(t)\coloneqq2|t|$ 抽取随机阈值 $\tau$（验证总概率 $\int_{z_1}^0(-2t)\mathrm{d} t+\int_0^{z_n}2t\,\mathrm{d} t = z_1^2+z_n^2=1$），并定义随机前缀割 $S_\tau\coloneqq\{a\in V : z_a\le\tau\}$。

1. **期望分母**：由中位点 $j$ 的选取，当 $\tau<0$ 时 $S_\tau\subseteq\{1,\dots,j-1\}$，故 $\operatorname{vol}(S_\tau)<\operatorname{vol}(V)/2$；当 $\tau\ge 0$ 时 $V\setminus S_\tau\subseteq\{j+1,\dots,n\}$，故 $\operatorname{vol}(V\setminus S_\tau)\le\operatorname{vol}(V)/2$。于是

$$
\min\bigl(\operatorname{vol}(S_\tau),\operatorname{vol}(V\setminus S_\tau)\bigr)
    = \sum_{a<j} d_a\mathbf{1}_{z_a\le\tau<0} + \sum_{a>j} d_a\mathbf{1}_{0\le\tau<z_a}.
$$

  两边取期望（注意 $z_j=0$ 贡献为零）：

$$
\mathbb{E}_\tau\bigl[\min(\operatorname{vol}(S_\tau),\operatorname{vol}(V\setminus S_\tau))\bigr]
    = \sum_{a<j} d_a\int_{z_a}^0 2|t|\mathrm{d} t + \sum_{a>j} d_a\int_0^{z_a} 2|t|\mathrm{d} t
    = \sum_{a=1}^n d_a z_a^2 = z^\top D z.
$$
2. **期望分子**：对任意边 $e=ab\in E$（设 $z_a\le z_b$），$e\in\partial S_\tau\iff z_a\le\tau<z_b$，故

$$
\mathbb{P}_\tau[e\in\partial S_\tau] = \int_{z_a}^{z_b} 2|t|\mathrm{d} t
    = \operatorname{sgn}(z_b)z_b^2 - \operatorname{sgn}(z_a)z_a^2.
$$

  若 $z_a,z_b$ 同号或之一为零，右端恰等于 $\bigl|z_b^2-z_a^2\bigr|=|z_a-z_b|(|z_a|+|z_b|)$；若 $z_a<0<z_b$，右端为 $z_a^2+z_b^2\le(|z_a|+|z_b|)^2=|z_a-z_b|(|z_a|+|z_b|)$。对所有边求和并施以 Cauchy–Schwarz 不等式，结合 $(|z_a|+|z_b|)^2\le 2(z_a^2+z_b^2)$ 得

$$
\begin{aligned}
\mathbb{E}_\tau\bigl[|\partial S_\tau|\bigr]
    &\le \sum_{ab\in E} |z_a-z_b|(|z_a|+|z_b|) \\
    &\le \sqrt{\sum_{ab\in E}(z_a-z_b)^2}\,\sqrt{\sum_{ab\in E} 2(z_a^2+z_b^2)} \\
    &= \sqrt{z^\top L z}\cdot\sqrt{2\,z^\top D z}
     = \sqrt{2\rho'}\,(z^\top D z).
\end{aligned}
$$

综合两项得 $\mathbb{E}_\tau\bigl[\sqrt{2\rho'}\min(\operatorname{vol}(S_\tau),\operatorname{vol}(V\setminus S_\tau)) - |\partial S_\tau|\bigr]\ge 0$。由于在概率为 $1$ 的开区间 $(z_1,z_n)$ 内 $S_\tau$ 必非空且为真子集，必存在某个阈值 $\tau\in(z_1,z_n)$ 满足 $|\partial S_\tau|\le \sqrt{2\rho'}\min(\operatorname{vol}(S_\tau),\operatorname{vol}(V\setminus S_\tau))$，即 $\phi(S_\tau)\le \sqrt{2\rho'}\le \sqrt{2\rho}$。每个这样的 $S_\tau$ 都是按 $y$ 排序的某个前缀割，故扫面割必能找到满足 $\phi(S_k)\le\sqrt{2\rho}$ 的割。 $\blacksquare$

由例 6.8(1) 可见，在 $n$-圈 $C_n$ 上电导为 $h(C_n)=\frac{2}{2\lfloor n/2\rfloor}=\Theta(n^{-1})$，而 $\lambda_2(C_n)=\Theta(n^{-2})$，表明 Cheeger 下界 $\lambda_2\ge h^2/2$ 的平方阶对一般图不可改进。除了控制最坏割，正则图若具有一致较小的非平凡谱半径 $\alpha(G)=\max(|\alpha_2|,|\alpha_n|)$，其任意两个子集间的边数都会紧密贴合随机图期望。

> [!IMPORTANT] 定理 6.11（Expander Mixing Lemma）
> 设 $G=(V,E)$ 为 $n$ 顶点 $d$-正则无向图，非平凡邻接谱半径为 $\alpha\coloneqq\max(|\alpha_2|,|\alpha_n|)$。对任意子集 $S,T\subseteq V$，记 $e(S,T)\coloneqq\sum_{u\in S, v\in T} A_{uv}=\mathbf{1}_S^\top A\mathbf{1}_T$（$S\cap T$ 内部每条边双向各计一次）。则
>
> $$
> \left|e(S,T) - \frac{d|S||T|}{n}\right|
>   \le \alpha\sqrt{|S||T|\!\left(1-\frac{|S|}{n}\right)\!\left(1-\frac{|T|}{n}\right)}
>   \le \alpha\sqrt{|S||T|}. \tag{6.10}
> $$

**证明.** 将指示向量正交分解于 $\operatorname{span}\{\mathbf{1}\}$ 与 $\mathbf{1}^\perp$：

$$
\mathbf{1}_S = \frac{|S|}{n}\mathbf{1} + u,
  \qquad
  \mathbf{1}_T = \frac{|T|}{n}\mathbf{1} + w,
  \qquad
  u,w\perp\mathbf{1}.
$$

因 $A\mathbf{1}=d\mathbf{1}$ 且 $A$ 对称，交叉项 $u^\top A\mathbf{1}=\mathbf{1}^\top Aw=0$，故

$$
e(S,T) = \mathbf{1}_S^\top A\mathbf{1}_T
  = \frac{d|S||T|}{n} + u^\top A w.
$$

由于 $w\perp\mathbf{1}$，对称阵 $A$ 限制在 $\mathbf{1}^\perp$ 上的谱范数恰为 $\alpha$，故由 Cauchy–Schwarz 不等式得 $|u^\top Aw|\le \|u\|_2\|Aw\|_2\le \alpha\|u\|_2\|w\|_2$。最后由勾股定理算得 $\|u\|_2^2=\|\mathbf{1}_S\|_2^2 - \frac{|S|^2}{n} = |S|(1-|S|/n)$，对 $w$ 同理，代入即得 (6.10)。 $\blacksquare$

谱隙同样直接决定随机游走趋近均匀平稳分布的速度。为消除二部图的周期-$2$ 震荡，标准做法是在每步以概率 $1/2$ 留在原地。

> [!IMPORTANT] 定理 6.12（懒惰随机游走的总变差混合时间界）
> 设 $G$ 为连通 $n$ 顶点 $d$-正则图，定义**懒惰随机游走**转移矩阵 $P\coloneqq\frac{1}{2}\bigl(I+\frac{1}{d}A\bigr)=I-\frac{1}{2}\mathcal{L}$，均匀分布记作 $\pi\coloneqq\frac{1}{n}\mathbf{1}$。对任意初始概率分布 $p_0\in{\mathbb{R}}^n$（$p_0\ge 0, \mathbf{1}^\top p_0=1$），记 $t$ 步分布 $p_t\coloneqq P^t p_0$，其与 $\pi$ 的**总变差距离**（total variation distance）满足
>
> $$
> \|p_t - \pi\|_{\mathrm{TV}} \coloneqq \frac{1}{2}\|p_t - \pi\|_1
>   \le \frac{\sqrt{n}}{2}\left(1 - \frac{\lambda_2}{2}\right)^t
>   \le \frac{\sqrt{n}}{2}\,e^{-\lambda_2 t/2}. \tag{6.11}
> $$
>
> 特别地，只要步数 $t\ge \frac{2}{\lambda_2}\ln\!\left(\frac{\sqrt{n}}{2\varepsilon}\right)$，即保证 $\|p_t-\pi\|_{\mathrm{TV}}\le\varepsilon$。

**证明.** 因 $\mathcal{L}$ 的特征值落在 $[0,2]$，对称矩阵 $P=I-\frac{1}{2}\mathcal{L}$ 的特征值为 $1=1-\frac{\lambda_1}{2} > 1-\frac{\lambda_2}{2}\ge\dots\ge 1-\frac{\lambda_n}{2}\ge 0$，所有非平凡特征值均非负且不超过 $1-\lambda_2/2$。注意到 $P\pi=\pi$ 且 $p_0-\pi\perp\mathbf{1}$，于是 $p_t-\pi=P^t(p_0-\pi)$ 满足

$$
\|p_t-\pi\|_2 \le \left(1-\frac{\lambda_2}{2}\right)^t\|p_0-\pi\|_2.
$$

因 $p_0$ 为概率向量，$\|p_0\|_2^2=\sum_u p_0(u)^2\le \bigl(\sum_u p_0(u)\bigr)^2=1$，故 $\|p_0-\pi\|_2^2=\|p_0\|_2^2 - \frac{1}{n} < 1$。再由 Cauchy–Schwarz 不等式 $\|v\|_1\le \sqrt{n}\|v\|_2$ 及 $1-u\le e^{-u}$ 立得 (6.11)。 $\blacksquare$

> [!IMPORTANT] 推论 6.13（谱扩图的对数直径上界）
> 设 $G$ 为连通 $n$ 顶点 $d$-正则图，归一化非平凡谱半径 $\gamma=\alpha(G)/d<1$。则 $G$ 的图直径 $\Delta(G)$ 满足
>
> $$
> \Delta(G) \le \left\lfloor \frac{\ln(n-1)}{\ln(1/\gamma)} \right\rfloor + 1. \tag{6.12}
> $$
>
> 特别地，固定度扩图族必具有对数级直径 $\Delta(G_n)=O(\log n)$。

**证明.** 记 $\widehat{A}\coloneqq\frac{1}{d}A$，$\pi\coloneqq\frac{1}{n}\mathbf{1}$。对任意两顶点 $u,v\in V$ 与步数 $t\ge 1$，将 $e_u=\pi+(e_u-\pi)$、$e_v=\pi+(e_v-\pi)$ 代入，利用 $\widehat{A}\pi=\pi$ 及 $\|e_u-\pi\|_2^2=1-\frac{1}{n}$：

$$
(\widehat{A}^t)_{uv}
  = \frac{1}{n} + (e_u-\pi)^\top \widehat{A}^t (e_v-\pi)
  \ge \frac{1}{n} - \gamma^t\|e_u-\pi\|_2\|e_v-\pi\|_2
  = \frac{1}{n} - \gamma^t\frac{n-1}{n}.
$$

当 $t > \frac{\ln(n-1)}{\ln(1/\gamma)}$ 时，右端严格为正，故存在从 $u$ 到 $v$ 的长为 $t$ 的步行，从而 $\operatorname{dist}_G(u,v)\le t$。取最小整数 $t=\lfloor\frac{\ln(n-1)}{\ln(1/\gamma)}\rfloor+1$ 即得 (6.12)。 $\blacksquare$

#### 例 6.14（反例：正则哑铃图的极小谱隙与慢混合）

取两份 $m$ 阶完全图 $K_m$（$m\ge 4$），从左右两团各删去一条内部边 $u_1u_2$ 与 $v_1v_2$，再添入两条跨团桥边 $u_1v_1, u_2v_2$，构成 $n=2m$ 个顶点的 $(m-1)$-正则**哑铃图** $D_m$。尽管 $D_m$ 的直径仅为 $3$ 且局部高度稠密，但左右两团 $V_1, V_2$ 之间仅有 $2$ 条桥边：

$$
h(D_m) \le \phi(V_1) = \frac{2}{m(m-1)} = \Theta(m^{-2}).
$$

取测试向量 $y=\mathbf{1}_{V_1}-\mathbf{1}_{V_2}$（满足 $y^\top D\mathbf{1}=0$），直接算得 $\lambda_2(D_m)\le \frac{y^\top L y}{y^\top D y}=\frac{2\cdot 4}{2m(m-1)}=\frac{4}{m(m-1)}$，精确匹配 Cheeger 上界 $2\phi(V_1)$。考察懒惰随机游走：从桥边端点 $u_1$ 或 $u_2$ 出发时，单步走桥边跨团的概率为 $\frac{1}{2(m-1)}=\Theta(m^{-1})$，但仍以 $1-O(m^{-1})$ 概率留在左团；而从左团非桥点出发单步跨团概率为 $0$，一旦在左团内近似均匀分布，落在桥边端点并跨团的均摊单步概率仅为 $\frac{2}{m}\cdot\frac{1}{2(m-1)}=\frac{1}{m(m-1)}=\Theta(m^{-2})$。事实上，从左团均匀分布 $\mu_{V_1}$ 出发，由于稳态 $\pi=\frac{1}{2}\mu_{V_1}+\frac{1}{2}\mu_{V_2}$ 满足每步分布逐点不超过 $2\pi$，单步跨至右团的概率始终不超过 $\frac{1}{m(m-1)}$，故 $t$ 步后落入右团的总概率至多为 $\frac{t}{m(m-1)}$，跨团达到混合必然需要 $\Omega(m^2)$ 步，呈现与极小直径形成鲜明反差的慢混合现象。

> [!WARNING] 谱图论中的两类经典误用
> 1. **用普通随机游走忽略负特征值 $-1$**：在连通正则二部图上，普通随机游走矩阵 $M=\frac{1}{d}A$ 虽有第二大特征值 $1-\lambda_2<1$，但最小特征值为 $-1$（周期为 $2$），从单个顶点出发时，分布在两侧交替，无法收敛至 $\pi$。必须改用懒惰游走 $P=\frac{1}{2}(I+M)$（或同时控制 $\max(|\alpha_2|,|\alpha_n|)$）才能确保总变差指数衰减。
> 2. **将组合 Laplacian 的加边单调性误搬到归一化谱**：命题 6.3(3) 依赖 $L'=L+(e_u-e_v)(e_u-e_v)^\top$ 仅增大分子而不改动分母 $\|x\|_2^2$；在归一化商 $\frac{y^\top Ly}{y^\top Dy}$ 中，新增边同时增大了端点度数（即增大分母），因此添边反而可能*降低* $\lambda_2$。

## 6.3 Alon–Boppana 谱界、Ramanujan 图与 Zig-Zag 组合构造

既然非平凡谱半径 $\alpha(G)$ 越小，图的扩张性与混合速度就越优，我们自然追问：对固定度数 $d\ge 3$ 且顶点数 $n\to\infty$ 的图族，$\alpha(G)$ 究竟能压到多低？答案由无穷 $d$-正则覆盖树的谱半径给出精确极限。

> [!IMPORTANT] 定理 6.15（Alon–Boppana 渐近谱下界）
> 固定整数 $d\ge 3$。设 $G$ 为任意 $n$ 顶点 $d$-正则连通图，直径为 $\Delta\ge 3$，记 $k\coloneqq\lfloor(\Delta-1)/2\rfloor\ge 1$。则其非平凡邻接谱半径满足
>
> $$
> \alpha(G) = \max(|\alpha_2|, |\alpha_n|)
>   \ge 2\sqrt{d-1}\cdot\bigl((k+1)(2k+1)\bigr)^{-1/(2k)}. \tag{6.13}
> $$
>
> 特别地，对任意固定度数 $d\ge 3$ 的 $d$-正则图序列 $\{G_n\}$（$|V(G_n)|\to\infty$），成立渐近下界
>
> $$
> \liminf_{n\to\infty} \alpha(G_n) \ge 2\sqrt{d-1}. \tag{6.14}
> $$

**证明.** 任取 $G$ 中距离恰为直径 $\Delta$ 的两顶点 $s,t\in V$，构造测试向量 $f\coloneqq e_s-e_t$。显然 $f\perp\mathbf{1}$ 且 $\|f\|_2^2=2$。因对称矩阵 $A^{2k}$ 限制在 $\mathbf{1}^\perp$ 上的最大特征值为 $\alpha(G)^{2k}$，由 Rayleigh 商不等式得

$$
\alpha(G)^{2k} \ge \frac{f^\top A^{2k} f}{\|f\|_2^2}
  = \frac{(A^{2k})_{ss} + (A^{2k})_{tt} - 2(A^{2k})_{st}}{2}.
$$

由选取 $2k\le\Delta-1<\Delta=\operatorname{dist}_G(s,t)$，从 $s$ 到 $t$ 不存在长为 $2k$ 的步行，故交叉项 $(A^{2k})_{st}=0$。

现估计从任意顶点 $v\in V$ 出发并返回 $v$ 的长为 $2k$ 的闭走条数 $(A^{2k})_{vv}$。将 $G$ 提升至其**普遍覆盖树**（universal covering tree）——即每个顶点度数恒为 $d$ 的无穷树 $T_d$，并固定根 $r\in T_d$ 投影到 $v$：由于覆盖投影在每个顶点的 $d$-邻域上都是双射，从 $r$ 出发在 $T_d$ 中任意长为 $2k$ 的闭走均唯一投影为 $G$ 中从 $v$ 出发的长为 $2k$ 的闭走，且不同闭走的投影互异，故 $(A^{2k})_{vv}\ge t_{2k}$（$t_{2k}$ 为 $T_d$ 中从根 $r$ 出发的长 $2k$ 闭走总数）。

对 $T_d$ 中的每条根闭走，按每步到根距离增 $1$ 或减 $1$ 记为 $+1$ 或 $-1$，所得长为 $2k$ 的符号序列满足总和为 $0$ 且一切前缀和非负——恰为第 1 章的 Dyck 路径，总数为 Catalan 数 $C_k=\frac{1}{k+1}\binom{2k}{k}$。给定一条 Dyck 路径，每处向远离根方向走的 $+1$ 步（共 $k$ 步）至少有 $d-1$ 种分支可选（在根处有 $d\ge d-1$ 种），而每处返回父节点的 $-1$ 步唯一确定，因此

$$
t_{2k} \ge C_k (d-1)^k = \frac{1}{k+1}\binom{2k}{k}(d-1)^k.
$$

注意到二项展开 $4^k=\sum_{j=0}^{2k}\binom{2k}{j}\le (2k+1)\binom{2k}{k}$，即 $\binom{2k}{k}\ge \frac{4^k}{2k+1}$，于是

$$
\alpha(G)^{2k} \ge t_{2k} \ge \frac{\bigl(2\sqrt{d-1}\bigr)^{2k}}{(k+1)(2k+1)}.
$$

两边开 $2k$ 次方即得 (6.13)。最后，在 $d$-正则图中距固定点距离不超过 $\Delta$ 的顶点数至多为 $1+d\sum_{j=0}^{\Delta-1}(d-1)^j\le d(d-1)^\Delta$，故当 $n\to\infty$ 时（若不连通则 $\alpha(G_n)=d>2\sqrt{d-1}$ 平凡成立），必有 $\Delta\ge \log_{d-1}(n/d)\to\infty$，进而 $k\to\infty$ 且 $((k+1)(2k+1))^{-1/(2k)}\to 1$，(6.14) 获证。 $\blacksquare$

> [!NOTE] 定义 6.16（扩图族与 Ramanujan 图）
> 1. 称一张 $n$ 顶点 $d$-正则图为 $(n,d,\gamma)$-**谱扩图**，若其归一化非平凡谱半径满足 $\gamma(G)=\alpha(G)/d\le\gamma$。称固定度数 $d$、顶点数 $n_m\to\infty$ 的图序列 $\{G_m\}$ 为**扩图族**（expander family），若存在一致常数 $\gamma<1$ 使得所有 $G_m$ 均为 $(n_m,d,\gamma)$-扩图。
> 2. 称连通 $d$-正则图 $G$ 为 **Ramanujan 图**，若其非平凡谱半径达到 Alon–Boppana 极限：$\alpha(G)\le 2\sqrt{d-1}$。

#### 例 6.17（Paley 图的 Ramanujan 性质）

设素数 $q\equiv 1\pmod{4}$。以有限域 $\mathbb{F}_q$ 为顶点集，两顶点 $x,y$ 连边当且仅当 $x-y$ 为 $\mathbb{F}_q^\times$ 中的非零二次剩余（因 $-1$ 是二次剩余故为无向图），即得 $d=\frac{q-1}{2}$-正则 **Paley 图** $P_q$。作为阿贝尔群 $(\mathbb{F}_q,+)$ 上的 Cayley 图，其特征向量为加性特征标 $\chi_a(x)=e^{2\pi i ax/q}$；由二次 Gauss 和模长 $|\sum_{t\in\mathbb{F}_q^\times}\bigl(\frac{t}{q}\bigr)e^{2\pi i at/q}|=\sqrt{q}$，全部非平凡特征值恰为 $\frac{-1\pm\sqrt{q}}{2}$。于是 $\alpha(P_q)=\frac{\sqrt{q}+1}{2}$，直接验算可知对一切 $q\ge 5$ 皆满足 $\frac{\sqrt{q}+1}{2}\le 2\sqrt{\frac{q-1}{2}-1}=\sqrt{2q-6}$，故每张 Paley 图都是 Ramanujan 图（不过其度数随 $q$ 线性增长，并非固定度扩图族）。

利用数论与自守形式（如 $\mathrm{PSL}_2(\mathbb{F}_q)$ 上的 Lubotzky–Phillips–Sarnak 构造）可得到固定度 Ramanujan 扩图族；而如果只需显式构造常数度扩图族（无需深入数论工具），**Zig-Zag 乘积**提供了初等的纯组合迭代构造方法。

> [!NOTE] 定义 6.18（旋转映射与 Zig-Zag 乘积）
> 设 $G$ 为 $N$ 顶点 $D$-正则图，为每条边两端分配 $[D]$ 中的端口编号，定义对合**旋转映射** $\mathrm{Rot}_G:V(G)\times[D]\to V(G)\times[D]$：若顶点 $v$ 的第 $i$ 条边连向顶点 $w$ 的第 $j$ 号端口，则 $\mathrm{Rot}_G(v,i)=(w,j)$（记其对应的 $ND\times ND$ 对称置换阵为 $P$，满足 $P^2=I$）。设 $H$ 为顶点集 $[D]$ 上的 $d$-正则图，归一化邻接阵为 $\widehat{B}_H=\frac{1}{d}A_H$。定义 **Zig-Zag 乘积** $G\mathbin{\textcircled{z}} H$ 为顶点集 $V(G)\times[D]$ 上度为 $d^2$ 的正则图：从 $(v,i)$ 出发，先在云 $v$ 内部沿 $H$ 走一步至 $(v,i')$（zig），再沿旋转映射跨云至 $(w,j')=\mathrm{Rot}_G(v,i')$，最后在云 $w$ 内部沿 $H$ 走一步至 $(w,j)$（zag）。其归一化随机游走算子为
>
> $$
> Z \coloneqq \widetilde{B}\, P\, \widetilde{B},
>   \qquad
>   \widetilde{B} \coloneqq I_N \otimes \widehat{B}_H. \tag{6.15}
> $$

Zig-Zag 单步转移可由如下算子复合图直观呈现：两次云内小图游走（$\widetilde{B}$）夹住一次跨云确定性对合交换（$P$），使新图度数恒保持为 $d^2$ 而不随大图度 $D$ 增长：

![矢量示意图](./figures/tikz-dcc0d9fff2.svg)

> [!IMPORTANT] 定理 6.19（Zig-Zag 谱扩张界与显式常数度扩图族）
> 设 $G$ 为 $(N,D,\alpha)$-扩图，$H$ 为 $(D,d,\beta)$-扩图。则 $G\mathbin{\textcircled{z}} H$ 为 $(ND,d^2,\gamma)$-扩图，其中
>
> $$
> \gamma \le \varphi(\alpha,\beta)
>   \coloneqq \frac{\alpha+\beta^2 + \sqrt{(\alpha-\beta^2)^2 + 4\beta^2}}{2}
>   \le \max(\alpha,\beta^2) + \beta \le \alpha + \beta + \beta^2. \tag{6.16}
> $$
>
> 进而，只要固定一张 $(D^4, D, 1/5)$-基础扩图 $H$，令 $G_1\coloneqq H^2$ 并按 $G_{k+1}\coloneqq G_k^2\mathbin{\textcircled{z}} H$ 迭代（$G^2$ 按二步游走计边，保留重边和自环，每条有向游走占一个出发端口，故邻接阵为 $A_G^2$，度数和归一化谱半径均平方），则 $\{G_k\}_{k\ge 1}$ 构成显式 $(D^{4k}, D^2, 1/2)$-常数度扩图族。

**证明.** 任取与全 $1$ 向量正交的 $f\in{\mathbb{R}}^{ND}$（$f\perp\mathbf{1}_{ND}$）。将 $f$ 按每个云 $v\in V(G)$ 的局部均值作正交分解 $f = f^\parallel + f^\perp$，其中 $f^\parallel(v,i)\coloneqq\frac{1}{D}\sum_{j=1}^D f(v,j)$ 在每朵云上取常值，$f^\perp\coloneqq f-f^\parallel$ 在每朵云上和为零。显然 $f^\parallel\perp f^\perp$，$\|f\|_2^2=\|f^\parallel\|_2^2+\|f^\perp\|_2^2$，且 $f^\parallel\perp\mathbf{1}_{ND}$。考察 $\widetilde{B}$ 与 $P$ 对两分量的作用：

- 由 $\widehat{B}_H\mathbf{1}_D=\mathbf{1}_D$ 得 $\widetilde{B}f^\parallel=f^\parallel$；由 $H$ 的谱界 $\beta$ 及每朵云上 $f^\perp\perp\mathbf{1}_D$ 得 $\|\widetilde{B}f^\perp\|_2\le\beta\|f^\perp\|_2$。
- 定义缩并向量 $g\in{\mathbb{R}}^N$ 为 $g(v)\coloneqq\sqrt{D}\,f^\parallel(v,1)$，则 $\|g\|_2=\|f^\parallel\|_2$、$g\perp\mathbf{1}_N$，且旋转映射定义给出

$$
(f^\parallel)^\top P f^\parallel
    = \sum_{v\in V(G)}\sum_{i=1}^D f^\parallel(v,i)f^\parallel(\mathrm{Rot}_G(v,i))
    = g^\top \widehat{A}_G g,
$$

  从而 $|(f^\parallel)^\top P f^\parallel|\le \alpha\|g\|_2^2=\alpha\|f^\parallel\|_2^2$。
- 因 $P$ 为正交置换阵（$\|P\|_2=1$），Cauchy–Schwarz 给出 $|(f^\parallel)^\top P\widetilde{B}f^\perp|\le \beta\|f^\parallel\|_2\|f^\perp\|_2$ 与 $|(\widetilde{B}f^\perp)^\top P\widetilde{B}f^\perp|\le \beta^2\|f^\perp\|_2^2$。

将 $f=f^\parallel+f^\perp$ 代入二次型 $f^\top Z f = (\widetilde{B}f)^\top P(\widetilde{B}f)$ 并记 $x\coloneqq\|f^\parallel\|_2, y\coloneqq\|f^\perp\|_2$，得

$$
|f^\top Z f| \le \alpha x^2 + 2\beta xy + \beta^2 y^2
  = \begin{pmatrix} x & y \end{pmatrix}
    \begin{pmatrix} \alpha & \beta \\ \beta & \beta^2 \end{pmatrix}
    \begin{pmatrix} x \\ y \end{pmatrix}.
$$

对称 $2\times 2$ 矩阵 $\begin{pmatrix}\alpha & \beta\\ \beta & \beta^2\end{pmatrix}$ 的最大特征值恰为 $\varphi(\alpha,\beta)$，故 $|f^\top Z f|\le \varphi(\alpha,\beta)(x^2+y^2)=\varphi(\alpha,\beta)\|f\|_2^2$。再由初等不等式 $\sqrt{(\alpha-\beta^2)^2+4\beta^2}\le |\alpha-\beta^2|+2\beta$ 与 $\frac{\alpha+\beta^2+|\alpha-\beta^2|}{2}=\max(\alpha,\beta^2)$，立得 (6.16)。

对迭代族 $G_{k+1}=G_k^2\mathbin{\textcircled{z}} H$ 作归纳：$G_1=H^2$ 具有顶点数 $D^4$、度 $D^2$ 与谱界 $\alpha_1\le (1/5)^2=1/25 < 1/2$。若 $G_k$ 为 $(D^{4k}, D^2, 1/2)$-扩图，则 $G_k^2$ 具有度 $D^4=|V(H)|$ 与谱界 $\alpha_k^2\le 1/4$；于是 $G_{k+1}$ 具有顶点数 $D^{4(k+1)}$、固定度 $D^2$，且其谱扩张满足

$$
\alpha_{k+1} \le \max\!\left(\frac{1}{4},\frac{1}{25}\right) + \frac{1}{5} = \frac{9}{20} < \frac{1}{2}.
$$

归纳完成。（注：通过更精细的夹角分析还可证明对任意 $\alpha,\beta<1$ 均有 $\gamma\le 1-\frac{1}{2}(1-\alpha)(1-\beta^2)<1$，无须要求 $\beta$ 很小。） $\blacksquare$

> **注 6.20（随机正则图与定常度 Ramanujan 构造的对比）**：
定理 6.15 给出的是非平凡绝对谱半径下界；借助截断树球面函数可进一步将渐近下界收紧为单侧第二大特征值 $\alpha_2(G)\ge 2\sqrt{d-1}\bigl(1-O(\Delta^{-2})\bigr)$。在随机图侧，几乎所有大 $n$ 随机 $d$-正则图皆满足 $\alpha(G)\le 2\sqrt{d-1}+o(1)$（即“渐近 Ramanujan”）；在确定性构造侧，基于四元数代数与 $\mathrm{PSL}_2(\mathbb{F}_q)$ 的 Cayley 图（Lubotzky–Phillips–Sarnak 构造）对形如 $d=p+1$ 的度数精确达到 Ramanujan 界，而 Zig-Zag 乘积则以完全初等的组合方式提供对数空间可计算的常数度扩图族。

## 6.4 代码：Python 谱界对比、扫面割与懒惰游走混合实验

本节用 Python（NumPy 与 SciPy，固定随机种子）完成三项核心谱图实验：

1. 在同一框架下比较 随机置换生成的 $4$-正则多图（$n=40$）、Paley 图 $P_{17}$（$n=17,d=8$）以及 Zig-Zag 乘积 $P_{13}\mathbin{\textcircled{z}} K_6$（$N=13\times 6=78, d^2=25$，小图 $K_6$ 满足 $\beta=1/5$）的非平凡谱半径 $\alpha(G)$ 与 Alon–Boppana 界 $2\sqrt{d-1}$，并校验定理 6.19 的理论谱界 $\varphi(\alpha,\beta)$；
2. 在 $7$-正则哑铃图 $D_8$（$n=16$）上运行基于 Fiedler 向量的扫面割算法，验证 Cheeger 双边不等式 $\frac{\phi^2}{2}\le \lambda_2\le 2\phi$；
3. 追踪懒惰随机游走总变差距离 $\|p_t-\pi\|_{\mathrm{TV}}$ 随步数 $t$ 的衰减曲线，直观对照正则扩图与哑铃图的混合速率差异。

### Python 谱界对比、Zig-Zag 乘积、扫面割与游走混合

```python
import numpy as np
from scipy.linalg import eigh

rng = np.random.default_rng(202506)

def rand_reg(n, m):
    # 由 m 个随机置换的并生成 2m-正则多图
    A = np.zeros((n, n), dtype=float)
    for _ in range(m):
        p = rng.permutation(n)
        for i in range(n):
            u, v = i, int(p[i])
            # 置换边及其反向各计一次，保留自环和重边
            A[u, v] += 1.0
            A[v, u] += 1.0
    assert np.all(A.sum(axis=1) == 2 * m)
    return A, 2 * m

def paley_graph(q):
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=float)
    for i in range(q):
        for j in range(q):
            if (i - j) % q in qr:
                A[i, j] = 1.0
    return A, (q - 1) // 2

def zigzag_product(Ag, D, Ah, dh):
    N = Ag.shape[0]
    nbrs = [np.flatnonzero(Ag[v] > 0) for v in range(N)]
    pos = [{int(u): idx for idx, u in enumerate(nbrs[v])}
           for v in range(N)]
    P = np.zeros((N * D, N * D), dtype=float)
    for v in range(N):
        for i, w in enumerate(nbrs[v]):
            j = pos[int(w)][v]
            P[v * D + i, int(w) * D + j] = 1.0
    B = np.kron(np.eye(N), Ah / dh)
    Z = B @ P @ B
    return Z * (dh * dh), dh * dh

def dumbbell(m):
    n = 2 * m
    A = np.zeros((n, n), dtype=float)
    for off in (0, m):
        for i in range(off, off + m):
            for j in range(off, off + m):
                if i != j:
                    A[i, j] = 1.0
    # 每团删一条边并连两条跨团桥边, 保持 (m-1)-正则
    A[0, 1] = A[1, 0] = 0.0
    A[m, m + 1] = A[m + 1, m] = 0.0
    A[0, m] = A[m, 0] = 1.0
    A[1, m + 1] = A[m + 1, 1] = 1.0
    return A, m - 1

def spec_alpha(A):
    w = eigh(A, eigvals_only=True)
    return max(abs(float(w[0])), abs(float(w[-2])))

# 1. 比较随机正则图、Paley 图与 Zig-Zag 乘积的谱半径
A_rnd, d_rnd = rand_reg(40, 2)
A_p17, d_p17 = paley_graph(17)
A_p13, d_p13 = paley_graph(13)
# 小图 H = K6 (6 顶点 5-正则, 归一化谱扩张 beta = 1/5)
H = np.ones((6, 6), dtype=float) - np.eye(6)
A_zz, d_zz = zigzag_product(A_p13, 6, H, 5)

a_g = spec_alpha(A_p13) / d_p13
a_h = spec_alpha(H) / 5.0
phi_th = 0.5 * (a_g + a_h**2 +
                np.sqrt((a_g - a_h**2)**2 + 4 * a_h**2))
g_zz = spec_alpha(A_zz) / d_zz
assert g_zz <= phi_th + 1e-12 < 1.0

print("Graph       n  d  alpha  2sqrt(d-1) gamma")
for name, A, d in [("RandReg ", 40, d_rnd),
                   ("Paley17 ", 17, d_p17),
                   ("ZigZag  ", 78, d_zz)]:
    mat = A_rnd if "Rand" in name else (
        A_p17 if "Paley" in name else A_zz)
    al = spec_alpha(mat)
    ab = 2.0 * np.sqrt(d - 1)
    print(f"{name} {A:2d} {d:2d} {al:6.3f}   {ab:6.3f}"
          f"   {al/d:.3f}")
print(f"ZZ gamma={g_zz:.4f} <= phi({a_g:.3f},{a_h:.3f})"
      f"={phi_th:.4f}")

# 2. 哑铃图 D8 (n=16, d=7) 扫面割与 Cheeger 校验
A_db, d_db = dumbbell(8)
L_db = np.eye(16) - A_db / d_db
vals, vecs = eigh(L_db)
lam2, fied = float(vals[1]), vecs[:, 1]
order = np.argsort(fied)
best_phi = 1.0
for k in range(1, 16):
    S = order[:k]
    mask = np.zeros(16)
    mask[S] = 1.0
    cut = float(mask @ (d_db * np.eye(16) - A_db) @ mask)
    vol = d_db * min(k, 16 - k)
    best_phi = min(best_phi, cut / vol)
assert lam2 / 2 - 1e-12 <= best_phi <= np.sqrt(2 * lam2)
print(f"D8 lam2={lam2:.4f}, sweep phi={best_phi:.4f},"
      f" sqrt(2lam2)={np.sqrt(2*lam2):.4f}")

# 3. 懒惰随机游走 TV 距离衰减对比 (Paley17 vs D8)
def tv_curve(A, d, steps):
    n = A.shape[0]
    P = 0.5 * (np.eye(n) + A / d)
    p = np.zeros(n); p[0] = 1.0
    pi = np.full(n, 1.0 / n)
    out = []
    cur = 0
    for t in steps:
        while cur < t:
            p = P @ p
            cur += 1
        out.append(0.5 * float(np.sum(np.abs(p - pi))))
    return out

ts = [5, 15, 30, 60]
print("TV(t) t=5,15,30,60:")
for tag, A, d in [("Paley17", A_p17, d_p17),
                  ("D8     ", A_db, d_db)]:
    tv = tv_curve(A, d, ts)
    s = " ".join(f"{x:.4f}" for x in tv)
    print(f"  {tag}: {s}")
```

**实际运行输出与解读**：

```text
Graph       n  d  alpha  2sqrt(d-1) gamma
RandReg  40  4  3.507    3.464   0.877
Paley17  17  8  2.562    5.292   0.320
ZigZag   78 25 11.403    9.798   0.456
ZZ gamma=0.4561 <= phi(0.384,0.200)=0.4756
D8 lam2=0.0596, sweep phi=0.0357, sqrt(2lam2)=0.3453
TV(t) t=5,15,30,60:
  Paley17: 0.0885 0.0005 0.0000 0.0000
  D8     : 0.3558 0.2627 0.1668 0.0673
```

输出精确印证了本章全部定量理论：Paley 图 $P_{17}$ 的非平凡谱半径 $\alpha=\frac{\sqrt{17}+1}{2}\approx 2.562$ 远低于 Alon–Boppana 极限 $2\sqrt{7}\approx 5.292$，是严格 Ramanujan 图；随机置换生成的 $4$-正则多图的 $\alpha=3.507$ 紧贴 $2\sqrt{3}\approx 3.464$；Zig-Zag 乘积 $P_{13}\mathbin{\textcircled{z}} K_6$ 实测归一化扩张 $\gamma=0.4561$ 紧密满足定理 6.19 上界 $\varphi(0.384,0.200)=0.4756<1$；在哑铃图 $D_8$ 上，扫面割准确切开左右两团，达到精确最优电导 $\phi=\frac{2}{56}=0.0357$，满足 Cheeger 双边不等式 $\frac{\phi^2}{2}\approx 0.00064\le \lambda_2=0.0596\le 2\phi=0.0714$ 且 $\phi\le\sqrt{2\lambda_2}=0.3453$；而在懒惰随机游走中，$P_{17}$ 仅用 $15$ 步总变差即降至 $0.0005$，哑铃图 $D_8$ 在 $60$ 步后仍有 $0.0673$ 的显著偏差，体现了谱隙对混合速度的影响。

> [!NOTE] 多维视角与跨卷贯通：从离散微积分到伪随机性与对数空间
> 谱图论位于连续几何、代数组合与计算复杂度的枢纽位置：
>
> 1. **几何与微分接口**：组合 Laplacian $L=B^\top B$ 是卷五第 20 章离散外微分的 $0$-形式 Hodge Laplacian $\mathrm{d}_0^*\mathrm{d}_0$，Cheeger 不等式 (6.9) 则是黎曼流形上 Cheeger 等周不等式 $\lambda_1(M)\ge h(M)^2/4$ 的离散镜像。
> 2. **Fourier 与近似算法接口**：在有限阿贝尔群的 Cayley 图上，第 5 章的群特征标构成邻接算子的特征基；扫面割（定理 6.10）与第 8 章半定规划（SDP）共同构成图划分近似算法的核心谱松弛方法。
> 3. **复杂度与去随机化接口**：扩图上长 $t$ 的随机游走仅需 $\log n + O(t)$ 比特随机性却能达到独立采样的 Chernoff 级集中度；而定理 6.19 的 Zig-Zag 乘积正是证明无向图连通性属于对数空间（$\mathsf{SL}=\mathsf{L}$，其中对数空间类 $\mathsf{L}$ 见第 11 章）的决定性组合工具。

## 本章习题

1. **6.1** **[基础]**  求 $n$ 阶完全图 $K_n$（$n\ge 2$）的组合 Laplacian 谱、归一化 Laplacian 谱隙 $\lambda_2(K_n)$ 以及精确电导 $h(K_n)$，并检验 Cheeger 不等式两端。
2. **6.2** **[基础]**  求偶圈 $C_{2m}$（$m\ge 2$）的精确电导 $h(C_{2m})$ 与归一化谱隙 $\lambda_2(C_{2m})$，验证当 $m\to\infty$ 时比值 $\lambda_2(C_{2m})/h(C_{2m})^2$ 趋于有限正常数。
3. **6.3** **[进阶]**  设 $G$ 为连通无向简单图（$|V|\ge 2$）。证明 $\lambda_n(\mathcal{L})\le 2$，且 $\lambda_n(\mathcal{L})=2$ 当且仅当 $G$ 为二部图；并写出达到 $\lambda_n=2$ 的精确特征向量。
4. **6.4** **[进阶]**  利用 Expander Mixing Lemma（定理 6.11）证明 **Hoffman 独立数界**：对任意 $n$ 顶点 $d$-正则图 $G$，其最大独立集大小 $\alpha_{\mathrm{ind}}(G)$ 满足 $\alpha_{\mathrm{ind}}(G)\le \frac{-\alpha_n}{d-\alpha_n}n$（更弱但无需符号区分的形式为 $\alpha_{\mathrm{ind}}(G)\le \frac{\alpha(G)}{d+\alpha(G)}n$）。
5. **6.5** **[挑战]**  设 $G$ 为 $n$ 顶点连通 $d$-正则图，给定总变差阈值 $\varepsilon\in(0,1/2)$。证明懒惰随机游走在步数 $t\ge \frac{4}{h(G)^2}\ln\!\left(\frac{\sqrt{n}}{2\varepsilon}\right)$ 后必满足 $\|p_t-\pi\|_{\mathrm{TV}}\le\varepsilon$；并以哑铃图 $D_m$ 为例说明该 $h^{-2}$ 依赖在 $D_m$ 上是否紧致（对比 $D_m$ 的精确混合步数阶与 $h(D_m)^{-2}$；一般可逆 Markov 链的电导与混合时间推广见卷十第 15 章）。
6. **6.6** **[编程]**  编写自包含 Python（NumPy）程序完成两项验证：(a) 在 $8$-圈 $C_8$ 上计算归一化 Laplacian 全谱、枚举全部大小不超过 $4$ 的割并核对扫面割达到精确电导 $h(C_8)=1/4$；(b) 在 $3$-维立方体 $Q_3$ 上用接地 Laplacian 矩阵求解顶点 $000$ 到 $111$ 的有效电阻 $R=5/6$，并验证在体对角线添边后生成树数由 $384$ 精确增至 $384(1+R)=704$。
