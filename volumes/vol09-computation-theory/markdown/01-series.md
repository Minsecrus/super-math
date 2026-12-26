# 第 1 章 生成函数、反演与对称计数

> [!TIP] 从递推到代数不变量：组合计数的三条主线
> 计数问题表面上只需数清有限集合的基数，但直接穷举很快会遭遇指数爆炸与重复计数两类障碍。解决这两类障碍的核心思路，是将组合构造译为代数结构中的运算，使结构规律自动承担簿记工作：
>
> 1. **形式幂级数（拆解与拼接）**：把一族按规模分级的组合对象装入级数 $A(z)=\sum_{n\ge 0} a_n z^n$，不相交并对应加法，有序配对对应卷积乘法，标号分量的无序装配对应形式指数 $\exp$。由此，复杂的递推关系转化为代数或微分方程。
> 2. **关联代数与反演（精确消去约束）**：当合法对象难以直接枚举，而“至少违背某子集约束”的对象容易计数时，将条件按偏序排列并放入关联代数，通过上三角可逆矩阵的逆元——Möbius 函数——把容斥、数论反演与偏序链分解纳入同一框架。
> 3. **群作用商计数（对称等价消重）**：将 $4$ 颗黑白珠串成环并允许旋转，全部 $2^4=16$ 个二元字并非等权代表：全黑和全白两种字在全部 $4$ 次旋转下保持不变，黑白相间字在 $2$ 次旋转下不变，其余字仅在恒等旋转下不变。要让每条等价轨道恰计一次，必须按群元的固定点数加权平均。
>
> 本章以这三条主线展开，在无须讨论级数解析收敛的前提下建立严格的代数计数框架；第 2 章将把形式变元 $z$ 视为复变量，从奇点位置读出渐近增长阶。

## 1.1 形式幂级数环、普通与指数生成函数及指数公式

在组合学中，无穷级数首先是一个代数对象，其系数序列的乘法与复合仅依赖有限次环运算，无须任何拓扑极限或收敛半径假设。

> [!NOTE] 定义 1.1（形式幂级数环与局部有限性）
> 设 $R$ 为含幺交换环（本章主要取 $R={\mathbb{Z}}, {\mathbb{Q}}$ 或有限域 $\mathbb{F}_p$）。$R$ 上的**形式幂级数环** $R[[z]]$ 由全部无穷系数序列 $(a_0, a_1, a_2, \dots)$（$a_n\in R$）构成，形式写作 $A(z)=\sum_{n\ge 0} a_n z^n$，记 $[z^n]A(z)\coloneqq a_n$。环上的加法与**Cauchy 卷积乘法**定义为
>
> $$
> [z^n](A+B) = a_n + b_n,
>   \qquad
>   [z^n](AB) = \sum_{k=0}^{n} a_k b_{n-k}.
> $$
>
> 对非零级数 $A\in R[[z]]$，定义其**阶**（order）为 $\mathrm{ord}(A)\coloneqq\min\{n\ge 0 : a_n\neq 0\}$，约定 $\mathrm{ord}(0)=+\infty$。称一族级数 $\{A_k(z)\}_{k\ge 0}$ **局部有限**（locally finite），若对每个 $n\ge 0$，仅有有限个指标 $k$ 满足 $[z^n]A_k\neq 0$；此时无限和 $\sum_{k\ge 0} A_k(z)$ 在 $R[[z]]$ 中良定义，其 $z^n$ 系数为对应有限和。

局部有限性是形式级数运算的唯一准入门槛。特别地，若 $B(0)=0$（即 $\mathrm{ord}(B)\ge 1$），则对任意 $k>n$ 均有 $[z^n]B(z)^k = 0$，于是对任意 $A(z)=\sum_{k\ge 0} a_k z^k\in R[[z]]$，**形式复合**

$$
(A\circ B)(z) \coloneqq \sum_{k=0}^{\infty} a_k B(z)^k
$$

严格良定义，且仅需 $B$ 的前 $n$ 项即可确定 $[z^n](A\circ B)$。形式导数 $D\!\left(\sum_{n\ge 0} a_n z^n\right)\coloneqq\sum_{n\ge 1} n a_n z^{n-1}$ 满足线性性、Leibniz 乘积法则与链式法则 $D(A\circ B)=(DA\circ B)\cdot DB$（可通过逐项比较有限多项式截断系数直接验证）。当 ${\mathbb{Q}}\subseteq R$ 且 $B(0)=0$ 时，形式指数与对数定义为

$$
\exp(B) \coloneqq \sum_{k=0}^{\infty}\frac{B^k}{k!},
  \qquad
  \log(1+B) \coloneqq \sum_{k=1}^{\infty}\frac{(-1)^{k-1}B^k}{k},
$$

对 $A\in 1+zR[[z]]$ 简记 $\log A\coloneqq\log(1+(A-1))$，则 $\exp:zR[[z]]\to 1+zR[[z]]$ 与 $\log:1+zR[[z]]\to zR[[z]]$ 互为逆映射（亦即 $\exp(z)-1$ 与 $\log(1+z)$ 在 $zR[[z]]$ 中互为形式复合逆），且满足 $\exp(B_1+B_2)=\exp(B_1)\exp(B_2)$ 与 $D\log(1+B) = \frac{DB}{1+B}$。

> [!IMPORTANT] 命题 1.2（形式幂级数可逆性与 Newton 倍增求逆）
> 设 $A(z)=\sum_{n\ge 0} a_n z^n\in R[[z]]$。
>
> 1. $A$ 在 $R[[z]]$ 中存在乘法逆元当且仅当常数项 $a_0\in R^\times$；此时逆元 $B=A^{-1}$ 唯一，其系数由 $b_0=a_0^{-1}$ 与递推 $b_n = -a_0^{-1}\sum_{k=1}^{n} a_k b_{n-k}$（$n\ge 1$）唯一确定。
> 2. 设 $B_0=a_0^{-1}$，按 Newton 迭代递推定义多项式序列
>
> $$
> B_{k+1}(z) \equiv B_k(z)\bigl(2 - A(z)B_k(z)\bigr) \pmod{z^{2^{k+1}}}, \qquad k\ge 0. \tag{1.1}
> $$
>
>   则对一切 $k\ge 0$ 均有 $A(z)B_k(z)\equiv 1\pmod{z^{2^k}}$，即每步迭代将精确系数长度加倍。

**证明.** (1) 若 $AB=1$，比较常数项得 $a_0 b_0 = 1$，故 $a_0\in R^\times$。反之，若 $a_0\in R^\times$，则 $A = a_0(1 - U)$，其中 $U = 1 - a_0^{-1}A$ 满足 $U(0)=0$。于是 $\{U^k\}_{k\ge 0}$ 局部有限，令 $B = a_0^{-1}\sum_{k\ge 0} U^k\in R[[z]]$，直接展开即得 $AB = (1-U)\sum_{k\ge 0} U^k = 1$。展开 $[z^n](AB)=0$（$n\ge 1$）立得 $b_n$ 的唯一递推式。

(2) 对 $k$ 归纳。当 $k=0$ 时，$AB_0 = a_0 a_0^{-1} + O(z)\equiv 1\pmod{z}$。设 $AB_k \equiv 1\pmod{z^{2^k}}$，记 $E_k \coloneqq 1 - AB_k$，则 $z^{2^k}\mid E_k$，从而 $z^{2^{k+1}}\mid E_k^2$。由 (1.1) 有

$$
1 - A B_{k+1} \equiv 1 - AB_k(2 - AB_k) = (1 - AB_k)^2 = E_k^2 \equiv 0 \pmod{z^{2^{k+1}}},
$$

归纳完成。若长度为 $n$ 的多项式乘法代价 $M(n)$ 满足 $M(n/2)\le \tfrac12 M(n)$（例如第 16 章的数论变换给出 $M(n)=O(n\log n)$），则倍增至 $n$ 项的总代价为 $\sum_{j\ge 0} O(M(n/2^j)) = O(M(n))$，与单次乘法同阶。 $\blacksquare$

在组合计数中，无标号对象与带标号对象分别对应普通生成函数与指数生成函数。回想卷一第 2 章中有限集上的余积（不相交并）与积（笛卡尔积）构成类型半环：若无标号组合类 $\mathcal{A}$ 中规模为 $n$ 的对象个数为 $a_n$，则其**普通生成函数**（OGF）为 $A(z)=\sum_{n\ge 0} a_n z^n$；两组合类的无交并 $\mathcal{A}+\mathcal{B}$ 对应 $A(z)+B(z)$，有序笛卡尔积 $\mathcal{A}\times\mathcal{B}$（规模相加）对应乘积 $A(z)B(z)$，有限序列类 $\mathrm{SEQ}(\mathcal{A})=\{\varepsilon\}+\mathcal{A}+\mathcal{A}^2+\cdots$（当 $a_0=0$）对应 $(1-A(z))^{-1}$。

#### 例 1.3（二叉树、Catalan 数与广义二项式展开）

设 $C_n$ 为含 $n$ 个内节点的平面满二叉树个数（约定 $C_0=1$ 对应单个叶节点），令 $C(z)=\sum_{n\ge 0} C_n z^n$。任何非空满二叉树唯一地由一个根节点、一棵左子树和一棵右子树构成，对应卷一第 2 章中的递归类型方程 $T \cong 1 + X\times T\times T$，译为形式幂级数方程即

$$
C(z) = 1 + z C(z)^2.
$$

在 ${\mathbb{Q}}[[z]]$ 中求解该二次方程并由 $C(0)=1$ 选定负号分支，得

$$
C(z) = \frac{1 - \sqrt{1 - 4z}}{2z},
$$

其中 $(1-4z)^{1/2} \coloneqq \sum_{k\ge 0} \binom{1/2}{k}(-4z)^k$。注意到对 $k\ge 1$ 有

$$
\binom{1/2}{k}(-4)^k
  = \frac{\tfrac12(-\tfrac12)\cdots(\tfrac12-k+1)}{k!}(-4)^k
  = -\frac{2}{k}\binom{2k-2}{k-1},
$$

代入并提取 $[z^n]C(z) = -\tfrac12 [z^{n+1}](1-4z)^{1/2}$，立得闭式公式

$$
C_n = \frac{1}{n+1}\binom{2n}{n}, \qquad n\ge 0,
$$

前几项依次为 $1, 1, 2, 5, 14, 42, 132$。另一方面，由于 $[z^n]C(z)$ 亦满足 $C(z) = (1 - zC(z))^{-1}$，利用命题 1.2 可对递推构造快速检验。

当组合对象的 $n$ 个原子带有互异标号 $\{1,2,\dots,n\}$ 时，合并规模为 $k$ 与 $n-k$ 的两个带标号结构还须从 $[n]$ 中选取 $k$ 个标号分给前者（共 $\binom{n}{k}$ 种分配，且保持各子集内的相对次序），于是乘积计数满足二项卷积 $c_n = \sum_{k=0}^{n} \binom{n}{k} a_k b_{n-k}$。除以 $n!$ 后恰化为普通 Cauchy 乘积：

$$
\frac{c_n}{n!} = \sum_{k=0}^{n} \frac{a_k}{k!}\cdot\frac{b_{n-k}}{(n-k)!}.
$$

由此定义带标号类 $\mathcal{A}$ 的**指数生成函数**（EGF）为 $\widehat{A}(z) \coloneqq \sum_{n\ge 0} a_n \frac{z^n}{n!}$，标号乘积（relabelled product）精确对应 EGF 的乘法 $\widehat{A}(z)\widehat{B}(z)$。进一步，若整体带标号对象由若干互不相交的“连通分量”无序组装而成，便得到计数组合中最有力的工具之一。

> [!IMPORTANT] 定理 1.4（指数公式（Exponential Formula））
> 设 $\mathcal{D}$ 为一类非空带标号连通构件，规模为 $m\ge 1$ 的构件数为 $d_m$，其 EGF 为 $\widehat{D}(z)=\sum_{m\ge 1} d_m \frac{z^m}{m!}$。令 $h(n, k)$ 表示将标号集 $[n]=\{1,\dots,n\}$ 划分为 $k$ 个无序非空子集 $S_1,\dots,S_k$，并在每个子集 $S_j$ 上独立赋予一个 $\mathcal{D}$-结构的方案总数（约定 $h(0,0)=1$，$h(n,0)=0$ 对 $n\ge 1$），记 $h_n \coloneqq \sum_{k\ge 0} h(n,k)$。则在 ${\mathbb{Q}}[u][[z]]$ 中成立双变量恒等式
>
> $$
> \sum_{n\ge 0}\sum_{k\ge 0} h(n,k) u^k \frac{z^n}{n!}
>   = \exp\!\bigl(u\,\widehat{D}(z)\bigr), \tag{1.2}
> $$
>
> 特别取 $u=1$ 得 $\widehat{H}(z) = \exp\!\bigl(\widehat{D}(z)\bigr)$ 与 $\widehat{D}(z) = \log \widehat{H}(z)$。

**证明.** 固定 $k\ge 1$。考虑 $k$ 个*有序*非空带标号构件的标号乘积：其总数为 $\sum_{n_1+\dots+n_k=n} \frac{n!}{n_1!\cdots n_k!}\prod_{j=1}^k d_{n_j}$，恰好等于 $n![z^n]\widehat{D}(z)^k$。由于各构件所占据的标号子集 $S_1,\dots,S_k$ 两两不相交且非空，这 $k$ 个子集必互不相同（即便其底图同构，顶点标号集也不同），因此将有序 $k$-元组忘却顺序变为无序集合时，每个含 $k$ 个分量的整体结构恰好被重复计数 $k!$ 次。除以 $k!$ 得

$$
h(n, k) = n!\,[z^n]\frac{\widehat{D}(z)^k}{k!}.
$$

对 $k=0$ 约定 $\widehat{D}(z)^0/0!=1$ 与 $h(0,0)=1$ 吻合。因 $\widehat{D}(0)=0$，级数族 $\{u^k \widehat{D}(z)^k / k!\}_{k\ge 0}$ 在 ${\mathbb{Q}}[u][[z]]$ 中局部有限，对 $k\ge 0$ 求和即得 (1.2)。 $\blacksquare$

#### 例 1.5（指数公式的三个典型应用：轮换、Bell 数与连通标号图）

1. **排列轮换分解与无符号 Stirling 第一类数**：每个置换唯一分解为无序不相交轮换。长 $m\ge 1$ 的轮换有 $d_m=(m-1)!$ 个，故 $\widehat{D}(z)=\sum_{m\ge 1}\frac{z^m}{m}=\log\frac{1}{1-z}$。由 (1.2) 得含 $k$ 个轮换的 $n$-排列数 $c(n,k)$ 满足

$$
\sum_{n,k\ge 0} c(n,k) u^k \frac{z^n}{n!}
    = \exp\!\left(u\log\frac{1}{1-z}\right)
    = (1-z)^{-u}
    = \sum_{n\ge 0} u(u+1)\cdots(u+n-1)\frac{z^n}{n!}.
$$

  特别地，禁止 $1$-轮换（即**错排**，derangement）对应从 $\widehat{D}(z)$ 中减去 $z$，立得错排数 $D_n$ 的 EGF 为

$$
\widehat{D}_{\mathrm{der}}(z) = \exp\!\left(\log\frac{1}{1-z} - z\right) = \frac{e^{-z}}{1-z}
    \implies
    D_n = n!\sum_{j=0}^{n}\frac{(-1)^j}{j!}.
$$
2. **集合分拆与 Bell 数**：每块仅有一种结构（$d_m=1$），故 $\widehat{D}(z)=e^z-1$。于是将 $[n]$ 分为 $k$ 个非空无序块的 Stirling 第二类数 $S(n,k)$ 满足 $\sum_{n\ge 0} S(n,k)\frac{z^n}{n!}=\frac{(e^z-1)^k}{k!}$，Bell 数 $B_n=\sum_{k=0}^n S(n,k)$ 的 EGF 为 $\widehat{B}(z)=\exp(e^z-1)$。
3. **标号连通图计数**：顶点集 $[n]$ 上全部简单无向图数为 $a_n = 2^{\binom{n}{2}}$（$a_0=1$），设连通图数为 $c_n$（$c_0=0$）。每张图唯一分解为无序连通分量，故 $\widehat{A}(z)=\exp\widehat{C}(z)$ 即 $\widehat{C}(z)=\log\widehat{A}(z)$。对 $\widehat{A}=\exp\widehat{C}$ 求形式导数得 $\widehat{A}'=\widehat{C}'\widehat{A}$，提取 $[z^{n-1}]$ 并乘以 $(n-1)!$ 得无须有理分数运算的递推公式

$$
c_n = a_n - \sum_{j=1}^{n-1}\binom{n-1}{j-1} c_j a_{n-j}, \qquad n\ge 1.
$$

  该递推也有清晰的组合解释：在任意不连通图里，标号 $1$ 所在连通分量含 $j\in\{1,\dots,n-1\}$ 个顶点，从其余 $n-1$ 个标号选出 $j-1$ 个构成连通图（$c_j$ 种），剩余 $n-j$ 个顶点任选简单图（$a_{n-j}$ 种）。由此依次算得 $c_1=1, c_2=1, c_3=4, c_4=38, c_5=728, c_6=26704$。

> [!WARNING] 形式级数的两类经典失效陷阱
> 1. **把发散形式级数当作解析函数代入求值**：例 1.5(3) 中的 $\widehat{A}(z)=\sum_{n\ge 0} 2^{\binom{n}{2}}\frac{z^n}{n!}$ 相邻项系数之比为 $\frac{2^n}{n+1}\to\infty$，其复平面收敛半径为 $0$。尽管 $\widehat{C}(z)=\log\widehat{A}(z)$ 在 ${\mathbb{Q}}[[z]]$ 中完全合法并精确给出所有 $c_n$，却不能向 $\widehat{A}(z)$ 代入任何非零实数或复数作数值求值。
> 2. **忽略局部有限性强行作无限和或复合**：若组合类 $\mathcal{A}$ 允许规模为 $0$ 的空对象（$a_0\ge 1$），则无限序列类 $\sum_{k\ge 0} A(z)^k$ 的常数项为 $\sum_{k\ge 0} a_0^k = \infty$，在 $R[[z]]$ 中无定义；即使将代数式写成 $(1-A(z))^{-1}$，当 $a_0=1$ 时 $1-A(z)$ 常数项为 $0$ 而不可逆，当 $a_0=2$ 时虽在环内可逆，其逆元的常数项却为 $-1$，不再解释原序列计数。

> **注 1.6（Joyal 组合种与函子化计数的统一视角）**：
普通与指数生成函数中的运算并非巧合，它们在范畴论框架下统一为**组合种**（combinatorial species）。记 $\mathbf{Bij}$ 为有限集及其间双射构成的群胚（参见卷一第 2 章与第 4 章）；一个组合种即函子 $F:\mathbf{Bij}\to{\mathbf{FinSet}}$，它将每个有限标号集 $U$ 映为 $U$ 上全部 $F$-结构之有限集 $F[U]$，并将双射 $\sigma:U\xrightarrow{\sim}V$ 映为结构重标号（传输）双射 $F[\sigma]:F[U]\xrightarrow{\sim}F[V]$。令 $F[n]\coloneqq F[\{1,\dots,n\}]$，则 $F$ 同时绑定三类生成函数：

1. **指数生成函数**：$F(z)\coloneqq\sum_{n\ge 0}|F[n]|\frac{z^n}{n!}$，统计带标号结构；
2. **无标号普通生成函数**：$\widetilde{F}(z)\coloneqq\sum_{n\ge 0}|F[n]/S_n|\,z^n$，对 $S_n$ 的重标号作用取商；
3. **轮换指标级数**：$Z_F(s_1,s_2,\dots)\coloneqq\sum_{n\ge 0}\frac{1}{n!}\sum_{\sigma\in S_n}|\mathrm{Fix}(F[\sigma])|\prod_{j\ge 1}s_j^{c_j(\sigma)}$，满足 $F(z)=Z_F(z,0,0,\dots)$ 与 $\widetilde{F}(z)=Z_F(z,z^2,z^3,\dots)$（衔接第 1.3 节的 Pólya 理论）。

种层面的自然构造——不相交并 $(F+G)[U]\coloneqq F[U]\sqcup G[U]$、标号积 $(F\cdot G)[U]\coloneqq\bigsqcup_{U=S\sqcup T}F[S]\times G[T]$、部分分拆复合 $(F\circ G)[U]\coloneqq\bigsqcup_{\pi\in\Pi(U)} F[\pi]\times\prod_{B\in\pi} G[B]$（要求 $G[\emptyset]=\emptyset$）与指点求导 $F'[U]\coloneqq F[U\sqcup\{*\}]$——在取基数时精确降维为形式幂级数的 $+,\cdot,\circ,D$。特别地，取 $F=E$（常值集合种，$E[U]=\{U\}$，$E(z)=e^z$）与连通种 $D$，同构 $H\cong E\circ D$ 直接把定理 1.4 的指数公式提升为结构性的自然同构。

## 1.2 容斥原理、偏序集 Möbius 反演与 Dilworth/Sperner 极值定理

从普通集合上的容斥原理到数论中的 Möbius 反演，其共同代数根源是局部有限偏序集上的关联代数。

> [!NOTE] 定义 1.7（局部有限偏序集与关联代数）
> 设 $(P,\le)$ 为偏序集。若对任意 $x\le y$，闭区间 $[x,y]\coloneqq\{t\in P : x\le t\le y\}$ 均为有限集，则称 $P$ 为**局部有限偏序集**，记全部非空闭区间之集为 $\mathrm{Int}(P)$。固定域 $K$，定义 $P$ 上的**关联代数**（incidence algebra）$I(P,K)$ 为全体函数 $f:\mathrm{Int}(P)\to K$（简记 $f(x,y)\coloneqq f([x,y])$）组成的 $K$-向量空间，配备**卷积乘法**
>
> $$
> (fg)(x,y) \coloneqq \sum_{x\le t\le y} f(x,t)\,g(t,y), \qquad x\le y.
> $$

局部有限性保证上述求和为有限和，直接验证可知卷积满足结合律，且 Kronecker 单位函数 $\delta(x,y)\coloneqq\mathbf{1}_{x=y}$ 为双边单位元。当 $P$ 有限时，任取 $P$ 的一个线性扩张 $p_1,\dots,p_m$（即 $p_i < p_j \Rightarrow i < j$），则映射 $f\mapsto (f(p_i,p_j))_{1\le i,j\le m}$（对 $p_i\not\le p_j$ 置 $0$）给出 $I(P,K)$ 到 $m\times m$ 上三角矩阵子代数的同构。由此可直接得出可逆性判准。

> [!IMPORTANT] 命题 1.8（关联代数的可逆元与 Möbius 函数）
> 设 $(P,\le)$ 为局部有限偏序集，$f\in I(P,K)$。则 $f$ 在 $I(P,K)$ 中可逆（左逆、右逆等价且唯一）当且仅当对所有 $x\in P$ 均有 $f(x,x)\neq 0$。特别地，**Zeta 函数** $\zeta(x,y)\equiv 1$（$x\le y$）存在唯一双边逆元，称为 $P$ 的**Möbius 函数** $\mu=\mu_P\coloneqq\zeta^{-1}$，其等价于递归定义
>
> $$
> \mu(x,x)=1, \qquad
>   \mu(x,y) = -\sum_{x\le t < y} \mu(x,t) \quad (x < y). \tag{1.3}
> $$

**证明.** 若 $fg=\delta$，则对所有 $x\in P$ 有 $1=\delta(x,x)=f(x,x)g(x,x)$，故 $f(x,x)\neq 0$。反之，若对一切 $x$ 均有 $f(x,x)\neq 0$，则对每个闭区间 $[x,y]$ 按其有限基数 $|[x,y]|$ 归纳构造右逆 $g$：$g(x,x)=f(x,x)^{-1}$；当 $x<y$ 时，由 $\sum_{x\le t\le y} f(x,t)g(t,y)=0$ 唯一解出

$$
g(x,y) = -f(x,x)^{-1}\sum_{x < t\le y} f(x,t)g(t,y),
$$

右端仅涉及真子区间 $[t,y]\subsetneq [x,y]$，良定义且满足 $fg=\delta$。同理可按区间基数构造左逆 $h$ 使 $hf=\delta$；结合律推出 $h = h(fg) = (hf)g = g$，故 $g$ 为唯一双边逆元。将 $f=\zeta$ 代入左逆方程 $(\mu\zeta)(x,y)=\delta(x,y)$ 即得 (1.3)。 $\blacksquare$

> [!IMPORTANT] 定理 1.9（偏序集 Möbius 反演定理与乘积法则）
> 1. **Möbius 反演公式**：设局部有限偏序集 $P$ 中每个主序理想 $\{y\in P : y\le x\}$ 均为有限集，$f,g:P\to K$ 为任意函数。则
>
> $$
> g(x) = \sum_{y\le x} f(y) \quad (\forall x\in P)
>     \iff
>     f(x) = \sum_{y\le x} g(y)\,\mu(y,x) \quad (\forall x\in P).
> $$
>
>   当 $P=({\mathbb{N}}_+,\mid)$ 时，上式即为卷四第 7 章的经典数论 Möbius 反演。对偶地，若主序滤子 $\{y\in P : y\ge x\}$ 有限，则 $g(x)=\sum_{y\ge x} f(y) \iff f(x)=\sum_{y\ge x}\mu(x,y)\,g(y)$。
> 2. **乘积偏序集的 Möbius 函数**：设 $P, Q$ 为局部有限偏序集，直积 $P\times Q$ 赋逐分量序 $(x,u)\le (y,v)\iff x\le y \text{ 且 } u\le v$。则
>
> $$
> \mu_{P\times Q}\bigl((x,u),(y,v)\bigr) = \mu_P(x,y)\,\mu_Q(u,v).
> $$

**证明.** (1) 将函数 $f:P\to K$ 视作行向量，关联代数元 $h\in I(P,K)$ 通过 $(fh)(x)\coloneqq\sum_{y\le x} f(y)h(y,x)$ 从右侧线性作用于该空间（主序理想有限保证和有限），直接验证满足右模结合律 $(f h_1)h_2 = f(h_1 h_2)$ 与 $f\delta = f$。于是 $g = f\zeta \iff g\mu = (f\zeta)\mu = f(\zeta\mu) = f$。对偶情形由左作用 $(hf)(x)\coloneqq\sum_{y\ge x} h(x,y)f(y)$ 即得。

(2) 令 $m\bigl((x,u),(y,v)\bigr)\coloneqq\mu_P(x,y)\mu_Q(u,v)\in I(P\times Q,K)$。直接计算它与 $\zeta_{P\times Q}$ 的卷积：

$$
\begin{aligned}
(m\,\zeta_{P\times Q})\bigl((x,u),(y,v)\bigr)
  &= \sum_{x\le s\le y}\sum_{u\le t\le v} \mu_P(x,s)\mu_Q(u,t) \\
  &= \Bigl(\sum_{x\le s\le y}\mu_P(x,s)\Bigr)\Bigl(\sum_{u\le t\le v}\mu_Q(u,t)\Bigr)
   = \delta_P(x,y)\,\delta_Q(u,v) = \delta_{P\times Q}.
\end{aligned}
$$

由逆元唯一性，必有 $\mu_{P\times Q} = m$。 $\blacksquare$

乘积法则可直接导出离散数学中最常用的三个 Möbius 函数：

#### 例 1.10（布尔格容斥、车多项式禁位与经典数论 Möbius 反演）

1. **布尔子集格 $B_n$ 与容斥原理**：$B_n \cong C_2^n$ 为 $n$ 份两元链 $C_2=\{0<1\}$ 的直积。在 $C_2$ 上显然 $\mu(0,0)=\mu(1,1)=1$、$\mu(0,1)=-1$。由乘积法则，对任意 $S\subseteq T\subseteq [n]$ 有 $\mu_{B_n}(S,T) = (-1)^{|T\setminus S|}$。对有限集 $U$ 及性质族 $A_1,\dots,A_n\subseteq U$，令 $f(S)$ 表示*恰好*满足 $S$ 中性质的对象数，$g(S)=\sum_{T\supseteq S} f(T) = \bigl|\bigcap_{i\in S} A_i\bigr|$ 表示*至少*满足 $S$ 中性质的对象数。由对偶反演公式即得**容斥原理**：

$$
\Bigl|U \setminus \bigcup_{i=1}^n A_i\Bigr|
    = f(\emptyset) = \sum_{T\subseteq [n]} (-1)^{|T|} \Bigl|\bigcap_{i\in T} A_i\Bigr|.
$$
2. **禁位排列与车多项式**：在 $n\times n$ 棋盘上给定禁位集 $B\subseteq [n]\times [n]$，求不落入 $B$ 的排列（即满足 $(i,\pi(i))\notin B$ 的 $\pi\in S_n$）个数。取 $A_e=\{\pi\in S_n : \pi(i)=j\}$（$e=(i,j)\in B$）。若选定的 $k$ 个禁位含同行或同列两格，则交集为空；若 $k$ 个禁位两两不同行不同列（称为**互不攻击的 $k$ 个车**），余下 $n-k$ 行列可任意配对，共 $(n-k)!$ 个排列。记 $r_k(B)$ 为在 $B$ 中放置 $k$ 个互不攻击车的方案数（构成车多项式 $R_B(z)=\sum_{k=0}^n r_k(B)z^k$），由容斥得合法排列数为 $\sum_{k=0}^n (-1)^k r_k(B)(n-k)!$。例如 $n=4$ 且禁位为循环邻接对 $B=\{(i,i),(i,i+1\bmod 4)\}$，其二部图是 $8$-圈 $C_8$，独立边集数为 $r_0=1, r_1=8, r_2=20, r_3=16, r_4=2$，于是合法排列数为 $24 - 8\cdot 6 + 20\cdot 2 - 16\cdot 1 + 2\cdot 1 = 2$。
3. **整除偏序集 $({\mathbb{N}}_+,\mid)$**：由算术基本定理，区间 $[1,n]\cong \prod_{p^e\| n} C_{e+1}$。在链 $C_{e+1}$ 上 $\mu(0,0)=1, \mu(0,1)=-1$ 而 $\mu(0,j)=0$（$j\ge 2$），故由乘积法则，经典数论 Möbius 函数满足：当 $n$ 无平方因子且为 $r$ 个互异素数之积时 $\mu(n)=(-1)^r$，否则 $\mu(n)=0$。应用于 $\sum_{d\mid n}\varphi(d)=n$ 立得 Euler 函数公式 $\varphi(n)=\sum_{d\mid n}\mu(d)\frac{n}{d}$。

在偏序集理论中，另一类核心极值问题关心链（全序子集）与**反链**（antichain，任意两元素不可比的子集）之间的对偶界限。

> [!IMPORTANT] 定理 1.11（LYM 不等式与 Sperner 定理）
> 设 $\mathcal{F}\subseteq 2^{[n]}$ 是布尔子集格 $B_n$ 中的一个反链（即 $\mathcal{F}$ 中无两集合满足真包含 $A\subsetneq B$）。记 $f_k \coloneqq |\{A\in\mathcal{F} : |A|=k\}|$。则成立 **LYM（Lubell–Yamamoto–Meshalkin）不等式**
>
> $$
> \sum_{k=0}^{n} \frac{f_k}{\binom{n}{k}} \le 1, \tag{1.4}
> $$
>
> 进而必有 $|\mathcal{F}|\le \binom{n}{\lfloor n/2\rfloor}$，且等号在中层全集 $\binom{[n]}{\lfloor n/2\rfloor}$ 或 $\binom{[n]}{\lceil n/2\rceil}$ 处达到。

**证明.** 在对称群 $S_n$ 上均匀随机选取一个排列 $\pi=(\pi_1,\dots,\pi_n)$，由此生成一条极大链

$$
\mathcal{C}_\pi \coloneqq \bigl\{\emptyset,\ \{\pi_1\},\ \{\pi_1,\pi_2\},\ \dots,\ \{\pi_1,\dots,\pi_n\}\bigr\}.
$$

对任意固定集合 $A\subseteq [n]$（设 $|A|=k$），事件 $E_A \coloneqq \{A\in\mathcal{C}_\pi\}$ 发生当且仅当 $A$ 的 $k$ 个元素恰占排列的前 $k$ 位，共有 $k!(n-k)!$ 个排列，故 $\mathbb{P}(E_A)=\frac{k!(n-k)!}{n!}=\binom{n}{k}^{-1}$。由于 $\mathcal{F}$ 是反链，任意极大链 $\mathcal{C}_\pi$ 至多包含 $\mathcal{F}$ 中的一个集合，即事件族 $\{E_A\}_{A\in\mathcal{F}}$ 两两互斥。由概率有限可加性得

$$
1 \ge \mathbb{P}\!\Bigl(\bigsqcup_{A\in\mathcal{F}} E_A\Bigr)
  = \sum_{A\in\mathcal{F}} \mathbb{P}(E_A)
  = \sum_{k=0}^{n} \frac{f_k}{\binom{n}{k}},
$$

此即 (1.4)。由于二项式系数在 $k=\lfloor n/2\rfloor$ 处取最大值，将 (1.4) 两端乘以 $\binom{n}{\lfloor n/2\rfloor}$ 立即得到 $|\mathcal{F}|=\sum_{k=0}^n f_k \le \binom{n}{\lfloor n/2\rfloor}$。 $\blacksquare$

布尔格的最大反链大小恰等于将 $B_n$ 分解为对称链所需的最小链数。对一般有限偏序集，这一极小极大对偶普遍成立。

> [!IMPORTANT] 定理 1.12（Dilworth 链覆盖定理）
> 在任意有限偏序集 $(P,\le)$ 中，将 $P$ 划分为若干条不相交链所需的最小链数，等于 $P$ 中最大反链的基数（即 $P$ 的宽度 $w(P)$）。

**证明.** 显然每条链至多包含任意反链中的一个元素，故任意链覆盖的链数必 $\ge w(P)$。下对 $|P|$ 作归纳证明存在规模为 $w(P)$ 的链覆盖（当 $|P|=0$ 时平凡成立）。

设 $|P|\ge 1$ 且 $w=w(P)$。考虑 $P$ 中所有大小为 $w$ 的最大反链，分两种情形讨论：

- **情形一（存在“中间”最大反链）**：存在大小为 $w$ 的反链 $A\subseteq P$，既不全由 $P$ 的极大元构成，也不全由 $P$ 的极小元构成。定义上集 $U(A)\coloneqq\{x\in P : \exists a\in A,\ a\le x\}$ 与下集 $L(A)\coloneqq\{x\in P : \exists a\in A,\ x\le a\}$。因 $A$ 是最大反链，$P$ 中每个元素必与 $A$ 中至少一个元素可比，故 $P=U(A)\cup L(A)$ 且 $U(A)\cap L(A)=A$。因为 $A$ 既不含全部极小元之外无下方元素、也不含全部极大元之外无上方元素（即存在 $x\in P\setminus A$ 在 $A$ 之上与 $y\in P\setminus A$ 在 $A$ 之下），故 $U(A)$ 与 $L(A)$ 均为 $P$ 的真子集且宽度皆为 $w$。由归纳假设，$U(A)$ 与 $L(A)$ 各自可划分为 $w$ 条不相交链；由于 $A$ 恰为 $U(A)$ 的极小元集与 $L(A)$ 的极大元集，每个 $a\in A$ 恰是 $U(A)$ 中某条链的起点与 $L(A)$ 中某条链的终点。在每个 $a\in A$ 处将这两条链首尾粘接，即得 $P$ 的 $w$ 条不相交链覆盖。
- **情形二（所有最大反链皆位于顶层或底层）**：若 $P$ 中所有大小为 $w$ 的反链都完全由极大元构成或完全由极小元构成，任取一个极小元 $b$ 并向上延伸至某个极大元 $a\ge b$，构成链 $C_0=\{b,a\}$（若 $a=b$ 则为单点链 $\{a\}$）。此时 $P\setminus C_0$ 中不存在任何大小为 $w$ 的反链：因为任意大小为 $w$ 的反链若全由 $P$ 的极大元构成，则必包含 $a$（否则添入 $a$ 可得大小为 $w+1$ 的反链，矛盾）；若全由 $P$ 的极小元构成，则必包含 $b$。因此 $w(P\setminus C_0)\le w-1$。由归纳假设将 $P\setminus C_0$ 覆盖为至多 $w-1$ 条链，再并入 $C_0$ 即得 $P$ 的 $w$-链覆盖。 $\blacksquare$

> **注 1.13（Dilworth 定理的算法化归约）**：
构造证明之外，Dilworth 定理还可通过二分图匹配在多项式时间内显式求解：把 $P$ 复制为左右两部分 $P^-, P^+$，对所有严格可比对 $x<y$ 连边 $(x^-, y^+)$。大小为 $m$ 的匹配将 $P$ 接成 $n-m$ 条不相交路径（即链，因严格偏序无环），故最小链覆盖数等于 $n-\nu$（$\nu$ 为最大匹配数）。由第 7 章的 König 定理，最小点覆盖大小亦为 $\nu$；左右副本均未被该点覆盖选中的元素至少有 $n-\nu$ 个且两两不可比，直接读出最大反链。

除了偏序集上的 Möbius 反演，容斥思想在枚举组合中的另一大推广是**符号反转对合**（sign-reversing involution）：通过把带正负号的交错和中的“坏对象”两两配对抵消，仅留下纯粹无交叠的“好对象”。其在格路径计数与行列式恒等式中的经典结晶如下。

> [!IMPORTANT] 定理 1.14（Lindström–Gessel–Viennot（LGV）不相交格路径引理）
> 设 $G=(V,E)$ 为有限有向无环图（DAG），边权 $w:E\to R$ 取值于交换环 $R$。定义一条有向路径 $P$ 的权为 $w(P)\coloneqq\prod_{e\in P}w(e)$。给定 $k$ 个起点 $A=(a_1,\dots,a_k)$ 与 $k$ 个终点 $B=(b_1,\dots,b_k)$，构造 $k\times k$ 路径权矩阵 $M=(m_{ij})_{1\le i,j\le k}$，其中
>
> $$
> m_{ij} \coloneqq \sum_{P:\,a_i\to b_j} w(P).
> $$
>
> 对任意置换 $\pi\in S_k$，记 $\mathcal{N}(A,B_\pi)$ 为全体由 $k$ 条顶点两两不相交的有向路径 $P_i:a_i\to b_{\pi(i)}$（$1\le i\le k$）组成的 $k$-元组 $\mathbf{P}=(P_1,\dots,P_k)$ 之集，其权为 $w(\mathbf{P})\coloneqq\prod_{i=1}^k w(P_i)$。则
>
> $$
> \det M = \sum_{\pi\in S_k} \operatorname{sgn}(\pi)
>            \sum_{\mathbf{P}\in\mathcal{N}(A,B_\pi)} w(\mathbf{P}). \tag{1.5}
> $$
>
> 特别地，若 $(A,B)$ 满足平面无交错条件（即仅当 $\pi=\mathrm{id}$ 时 $\mathcal{N}(A,B_\pi)$ 非空），则 $\det M = \sum_{\mathbf{P}\in\mathcal{N}(A,B_{\mathrm{id}})} w(\mathbf{P})$ 精确给出不相交路径族的带权计数。

**证明.** 按 Leibniz 行列式展开式将 $\det M$ 写成全部路径元组（允许相交）的带符号和：

$$
\det M = \sum_{(\pi,\mathbf{P})\in\mathcal{P}} \operatorname{sgn}(\pi)\,w(\mathbf{P}),
$$

其中 $\mathcal{P}$ 由全部满足 $P_i:a_i\to b_{\pi(i)}$（$1\le i\le k$）的对 $(\pi,\mathbf{P})$ 构成。将 $\mathcal{P}$ 分为无交子集 $\mathcal{N}\coloneqq\bigsqcup_{\pi\in S_k}\{\pi\}\times\mathcal{N}(A,B_\pi)$ 与有交子集 $\mathcal{I}\coloneqq\mathcal{P}\setminus\mathcal{N}$。固定顶点集 $V$ 上的任意一个全序 $\prec$，在 $\mathcal{I}$ 上构造映射 $\Phi:\mathcal{I}\to\mathcal{I}$ 如下：

对任意 $(\pi,\mathbf{P})\in\mathcal{I}$，由于至少存在两条路径共享顶点，集合 $S(\mathbf{P})\coloneqq\{v\in V : |\{i\in[k] : v\in P_i\}|\ge 2\}$ 非空。取 $S(\mathbf{P})$ 中关于 $\prec$ 的最小顶点 $v^*$，再在包含 $v^*$ 的路径指标集中取最小的两个指标 $i < j$。因 $G$ 无环，$v^*$ 在 $P_i$ 与 $P_j$ 中均恰出现一次。将 $P_i$ 拆分为 $a_i\to v^*$ 的前缀 $P_i^-$ 与 $v^*\to b_{\pi(i)}$ 的后缀 $P_i^+$，同样将 $P_j$ 拆分为 $P_j^-$ 与 $P_j^+$，互换两者的后缀并令

$$
P_i' \coloneqq P_i^- \circ P_j^+,\qquad
  P_j' \coloneqq P_j^- \circ P_i^+,\qquad
  \pi' \coloneqq \pi\circ (i\,j),
$$

其余路径保持不变，定义 $\Phi(\pi,\mathbf{P})\coloneqq(\pi',\mathbf{P}')$。

直接检验 $\Phi$ 的三项性质：(1) **权不变性**：$\mathbf{P}'$ 与 $\mathbf{P}$ 的边多重集完全相同，故 $w(\mathbf{P}')=w(\mathbf{P})$；(2) **符号反转性**：$\pi'$ 与 $\pi$ 差一个对换，故 $\operatorname{sgn}(\pi')=-\operatorname{sgn}(\pi)$；(3) **无不动点对合性**：后缀互换不改变任何顶点在路径元组中的总出现次数（特别地，$v^*$ 仍属 $P_i', P_j'$ 且不含其他变更），因此 $S(\mathbf{P}')=S(\mathbf{P})$，最小交点仍为 $v^*$，包含 $v^*$ 的最小两指标仍为 $i<j$，故再施一次 $\Phi$ 恰好复原 $(\pi,\mathbf{P})$。由此 $\mathcal{I}$ 上所有项两两配对精确相消，仅余 $\mathcal{N}$ 给出 (1.5)。 $\blacksquare$

作为直接推论，在二维整数格 ${\mathbb{Z}}^2$（允许向右 $(1,0)$ 与向上 $(0,1)$ 步）上，令起点 $a_i=(-i,0)$、终点 $b_j=(0,j)$（$0\le i,j<k$），则 $m_{ij}=\binom{i+j}{i}$，且平面拓扑保证仅恒等置换 $\pi=\mathrm{id}$ 存在唯一的不相交路径族，立即导出二项式 Hankel 行列式 $\det\bigl(\binom{i+j}{i}\bigr)_{0\le i,j<k}=1$；类似地，在半平面 $y\le x$ 上取 $a_i=(-i,-i)$、$b_j=(j,j)$ 即得 Catalan 数 Hankel 行列式 $\det(C_{i+j})_{0\le i,j<k}=1$，配合网格边权更可导出半标准 Young 表计数的 Jacobi–Trudi 行列式公式。

## 1.3 群作用、Burnside 引理与 Pólya 计数定理

当组合构型在某种对称群（如旋转、反射、顶点置换）下被视为等价时，直接计数会因不同构型的对称程度各异而无法简单除以群阶。设有限群 $G$ 左作用于有限集 $X$（参见卷四第 2 章），记点 $x\in X$ 的轨道为 $Gx \coloneqq \{gx : g\in G\}$，**稳定子**（stabilizer）为 $G_x \coloneqq \{g\in G : gx=x\}$，群元 $g\in G$ 的不动点集为 $\mathrm{Fix}(g) \coloneqq \{x\in X : gx=x\}$，全体左作用轨道之集 $G\backslash X$ 按组合惯例仍记作 $X/G$。

> [!IMPORTANT] 定理 1.15（Cauchy–Frobenius / Burnside 轨道计数引理）
> 设有限群 $G$ 左作用于有限集 $X$，则轨道总数等于各群元不动点数的算术平均（无权情形亦见卷四第 2 章引理 2.3）：
>
> $$
> |X/G| = \frac{1}{|G|} \sum_{g\in G} |\mathrm{Fix}(g)|. \tag{1.6}
> $$
>
> 更一般地，若权函数 $w:X\to R$（取值于含 ${\mathbb{Q}}$ 的交换环 $R$）在每条轨道上取常值（即 $w(gx)=w(x)$），记轨道 $\mathcal{O}\in X/G$ 的公共权为 $w(\mathcal{O})$，则带权轨道和满足
>
> $$
> \sum_{\mathcal{O}\in X/G} w(\mathcal{O})
>   = \frac{1}{|G|} \sum_{g\in G} \sum_{x\in\mathrm{Fix}(g)} w(x). \tag{1.7}
> $$

**证明.** 对集合 $S \coloneqq \{(g,x)\in G\times X : gx=x\}$ 按权 $w(x)$ 作双计数。先固定 $g\in G$ 求和得 $\sum_{g\in G}\sum_{x\in\mathrm{Fix}(g)} w(x)$。再先固定 $x\in X$ 求和，注意到映射 $g\mapsto gx$ 的每根纤维都是左**陪集**（coset）$g G_x$，由轨道-稳定子定理（卷四第 2 章）有 $|G_x| = |G|/|Gx|$。于是

$$
\begin{aligned}
\sum_{g\in G}\sum_{x\in\mathrm{Fix}(g)} w(x)
  &= \sum_{x\in X} |G_x|\, w(x)
   = \sum_{\mathcal{O}\in X/G}\sum_{x\in\mathcal{O}} \frac{|G|}{|\mathcal{O}|}\, w(\mathcal{O}) \\
  &= |G|\sum_{\mathcal{O}\in X/G} w(\mathcal{O}).
\end{aligned}
$$

两端除以 $|G|$ 即得 (1.7)；取 $w\equiv 1$ 即退化为 (1.6)。 $\blacksquare$

在实际计数中，有限集 $X$ 往往是某个标号位置集 $D$（$|D|=n$）到颜色集 $C$（$|C|=q$）的全部着色映射集合 $C^D$，而群 $G\le S_D$ 通过置换定义域作用于着色：$(g\cdot f)(d) \coloneqq f(g^{-1}d)$。此时不动着色易于用置换的轮换结构完全刻画。

> [!NOTE] 定义 1.16（轮换指标多项式）
> 设有限群 $G$ 作用于 $n$ 元集 $D$。对每个 $g\in G$，将其诱导的 $D$ 上置换分解为不相交轮换，记长为 $j$ 的轮换个数为 $c_j(g)$（满足 $\sum_{j=1}^n j\,c_j(g)=n$）。定义 $G$ 在 $D$ 上的**轮换指标多项式**（cycle index polynomial）为 ${\mathbb{Q}}[s_1,\dots,s_n]$ 中的多项式
>
> $$
> Z_G(s_1, s_2, \dots, s_n)
>   \coloneqq \frac{1}{|G|} \sum_{g\in G} \prod_{j=1}^{n} s_j^{c_j(g)}.
> $$

> [!IMPORTANT] 定理 1.17（Pólya 计数定理）
> 设有限群 $G$ 作用于 $n$ 元位置集 $D$，颜色集 $C$ 上赋予形式权 $w:C\to R$（如给第 $i$ 种颜色赋独立变量 $x_i$），定义着色 $f\in C^D$ 的总权为 $W(f)\coloneqq\prod_{d\in D} w(f(d))$。记 $p_j \coloneqq \sum_{c\in C} w(c)^j$ 为颜色权的 $j$ 次幂和。则 $G$-等价着色轨道的带权生成函数等于将 $s_j\mapsto p_j$ 代入轮换指标多项式：
>
> $$
> \sum_{\mathcal{O}\in C^D / G} W(\mathcal{O})
>   = Z_G\!\left(\sum_{c\in C} w(c),\ \sum_{c\in C} w(c)^2,\ \dots,\ \sum_{c\in C} w(c)^n\right). \tag{1.8}
> $$
>
> 特别取 $w\equiv 1$（所有颜色等权），得 $q$ 色等价着色总数为 $Z_G(q, q, \dots, q)$。

**证明.** 显然 $W(g\cdot f)=\prod_{d\in D} w(f(g^{-1}d)) = \prod_{d'\in D} w(f(d')) = W(f)$，故总权 $W$ 在每条轨道上为常数。固定群元 $g\in G$，将其在 $D$ 上的作用分解为不相交轮换 $O_1,\dots,O_r$（各轮换长度分别为 $\ell_1,\dots,\ell_r$）。着色 $f\in C^D$ 满足 $g\cdot f = f$ 当且仅当 $f$ 在每个轮换 $O_m$ 上均取常值颜色 $c_m\in C$。此时该着色的总权为 $\prod_{m=1}^r w(c_m)^{\ell_m}$。由于各轮换上的常值颜色可相互独立任选，由乘法分配律得

$$
\sum_{f\in\mathrm{Fix}(g)} W(f)
  = \sum_{(c_1,\dots,c_r)\in C^r} \prod_{m=1}^{r} w(c_m)^{\ell_m}
  = \prod_{m=1}^{r} \Bigl(\sum_{c\in C} w(c)^{\ell_m}\Bigr)
  = \prod_{j=1}^{n} p_j^{c_j(g)}.
$$

代入带权 Burnside 公式 (1.7) 即得 (1.8)。 $\blacksquare$

从结构视角看，Pólya 定理可概括为权函数空间上的交换图：由颜色权 $w\in R^C$ 先诱导轨道权 $\overline{W}\in R^{C^D/G}$（$\overline{W}(\mathcal{O})\coloneqq W(f)$，$f\in\mathcal{O}$）再对全部轨道求和，与先计算幂和元组 $(p_1,\dots,p_n)\in R^n$ 再代入轮换指标多项式 $Z_G$ 在 $R$ 中严格相等：

![矢量示意图](./figures/tikz-cee7f209ca.svg)

#### 例 1.18（颈链、手链与正方体着色的精确计数）

1. **循环群 $C_n$（颈链）与**二面体群** $D_n$（手链）**：在 $C_n$ 中，旋转 $k$ 格把 $n$ 个顶点分为 $\gcd(k,n)$ 个长为 $n/\gcd(k,n)$ 的轮换；按阶 $d\mid n$ 分组（恰有 $\varphi(d)$ 个阶为 $d$ 的旋转），立得

$$
Z_{C_n}(s_1,\dots,s_n) = \frac{1}{n}\sum_{d\mid n} \varphi(d)\, s_d^{n/d}.
$$

  当允许翻转时，二面体群 $D_n$（阶 $2n$）额外包含 $n$ 个反射：若 $n$ 为奇数，所有 $n$ 条反射轴均过 $1$ 个顶点与对边中点，型为 $s_1 s_2^{(n-1)/2}$；若 $n$ 为偶数，$n/2$ 条轴过对径顶点（型 $s_1^2 s_2^{(n-2)/2}$），$n/2$ 条轴过对边中点（型 $s_2^{n/2}$）。因此

$$
Z_{D_n} = \begin{cases}
      \tfrac{1}{2} Z_{C_n} + \tfrac{1}{2} s_1 s_2^{(n-1)/2}, & n\text{ 奇},\\[3pt]
      \tfrac{1}{2} Z_{C_n} + \tfrac{1}{4}\bigl(s_1^2 s_2^{(n-2)/2} + s_2^{n/2}\bigr), & n\text{ 偶}.
    \end{cases}
$$

  取二色权 $(1, t)$（标记黑珠数）：当 $n=4$ 时，$Z_{C_4}(1+t,1+t^2,1+t^3,1+t^4) = 1+t+2t^2+t^3+t^4$（共 $6$ 类），$Z_{D_4}$ 亦给出 $6$ 类（因为 $4$-颈链均自带反射对称轴）；然而当 $n=6$ 时，$Z_{C_6}(2,\dots,2) = \frac{1}{6}(2^6+2\cdot 2^1+2\cdot 2^2+2^3) = 14$，而 $Z_{D_6}(2,\dots,2) = \frac{1}{2}\cdot 14 + \frac{1}{4}(2^4+2^3) = 13$，恰有一对互为手性镜像的 $6$-珠颈链（如 $001011$ 与 $001101$）在翻转下合二为一。
2. **正方体六面旋转着色**：正方体保定向旋转群 $G\cong S_4$（阶 $24$）作用于 $6$ 个面：恒等元 $1$ 个（$s_1^6$）；过对面中心轴的 $\pm 90^\circ$ 旋转 $6$ 个（$s_1^2 s_4$）、$180^\circ$ 旋转 $3$ 个（$s_1^2 s_2^2$）；过对顶体对角线轴的 $\pm 120^\circ$ 旋转 $8$ 个（$s_3^2$）；过对棱中点轴的 $180^\circ$ 旋转 $6$ 个（$s_2^3$）。于是

$$
Z_{\mathrm{cube}}(s_1,\dots,s_6)
    = \frac{1}{24}\bigl(s_1^6 + 6 s_1^2 s_4 + 3 s_1^2 s_2^2 + 8 s_3^2 + 6 s_2^3\bigr).
$$

  代入 $s_j=2$ 得 $2$-色方案数 $240/24=10$；代入 $s_j=3$ 得 $3$-色方案数 $1368/24=57$。

在对称群 $S_n$ 与对称函数的表示论接口上，除了轮换指标多项式外，最具结构深度的双射计数工具是连接排列、非负整数矩阵与 Young 表（参见卷四第 3 章）的 Robinson–Schensted–Knuth 对应。

> [!NOTE] 定义 1.19（Young 图、标准与半标准 Young 表及行插入）
> 设 $\lambda=(\lambda_1\ge\lambda_2\ge\dots\ge\lambda_\ell>0)$ 为 $n$ 的一个整数分拆（记作 $\lambda\vdash n$），其 **Young 图**（Young diagram）由左对齐的 $\ell$ 行方格构成，第 $r$ 行含 $\lambda_r$ 格。
>
> 1. 在 $\lambda$ 的方格中填入正整数，若每行从左到右*弱递增*、每列从上到下*严格递增*，称为形为 $\lambda$ 的**半标准 Young 表**（semistandard Young tableau，SSYT）；若恰好将 $1,2,\dots,n$ 各填一次（从而行、列皆严格递增），则称为**标准 Young 表**（standard Young tableau，SYT），记全体形为 $\lambda$ 的标准 Young 表集合为 $\mathrm{SYT}(\lambda)$，$f^\lambda\coloneqq|\mathrm{SYT}(\lambda)|$。
> 2. **Schensted 行插入**（row insertion）$P\leftarrow x$：向半标准 Young 表 $P$ 插入正整数 $x$ 时，在第 $1$ 行寻找最左端严格大于 $x$ 的元素 $y$；若存在，则用 $x$ 替换 $y$（称为**挤出** $y$），并递归将 $y$ 插入第 $2$ 行；若不存在（即 $x$ 不小于该行所有元素），则将 $x$ 追加到第 $1$ 行末尾并终止，新表比原表恰多出一个外角方格。

> [!IMPORTANT] 定理 1.20（Robinson–Schensted–Knuth（RSK）对应与 Cauchy 恒等式）
> 1. **排列的 RS 双射**：对任意置换 $\pi=(\pi_1,\dots,\pi_n)\in S_n$，从空表 $P_0=Q_0=\emptyset$ 出发，第 $t$ 步令 $P_t\coloneqq P_{t-1}\leftarrow\pi_t$，并在 $Q_{t-1}$ 的同一新增外角位置填入 $t$ 得 $Q_t$（分别称为**插入表**与**记录表**）。映射 $\pi\mapsto(P_n,Q_n)$ 给出双射
>
> $$
> \mathrm{RS}:\, S_n \xrightarrow{\;\sim\;} \bigsqcup_{\lambda\vdash n} \mathrm{SYT}(\lambda)\times\mathrm{SYT}(\lambda), \tag{1.9}
> $$
>
>   立即推出维数平方和恒等式 $\sum_{\lambda\vdash n}(f^\lambda)^2 = n!$（与卷四第 3 章中 $S_n$ 群代数 ${\mathbb{C}}[S_n]\cong\bigoplus_{\lambda\vdash n}\operatorname{End}(S^\lambda)$ 的 Artin–Wedderburn 分解精确对应）。此外，若 $\mathrm{RS}(\pi)=(P,Q)$，则 $\mathrm{RS}(\pi^{-1})=(Q,P)$，且形状 $\lambda$ 的第一行长度 $\lambda_1$ 恰等于 $\pi$ 的最长递增子序列长度，第一列高度 $\ell(\lambda)$ 恰等于 $\pi$ 的最长递减子序列长度。
> 2. **矩阵 RSK 与 Schur 函数 Cauchy 恒等式**：将有限支撑非负整数矩阵 $A=(a_{ij})_{1\le i\le m,\,1\le j\le n}\in{\mathbb{N}}^{m\times n}$ 编码为按第一行升序（第一行相同时第二行升序）排列的双行字，其中数对 $(i,j)$ 重复出现 $a_{ij}$ 次；依次将底行字母行插入 $P$ 并在对应新增格的 $Q$ 中填入顶行字母，便得到 ${\mathbb{N}}^{m\times n}$ 到同形半标准 Young 表对 $(P,Q)$（$P$ 填自 $[n]$，$Q$ 填自 $[m]$）的双射。定义 **Schur 多项式** $s_\lambda(x_1,\dots,x_m)\coloneqq\sum_{T\in\mathrm{SSYT}_m(\lambda)}\prod_{i=1}^m x_i^{\#\{i\in T\}}$，比较双射两侧的多元生成函数立得 **Cauchy 恒等式**：
>
> $$
> \prod_{i=1}^{m}\prod_{j=1}^{n}\frac{1}{1 - x_i y_j}
>     = \sum_{\lambda} s_\lambda(x_1,\dots,x_m)\,s_\lambda(y_1,\dots,y_n). \tag{1.10}
> $$

**证明.** (1) **良定义与可逆性**：每次行插入均保持每行弱递增（对排列因元素互异故严格递增）；若第 $r$ 行第 $c$ 格的元素 $y$ 被 $x<y$ 挤出，因原表第 $r+1$ 行第 $c$ 格（若存在）必严格大于 $y$，故 $y$ 在第 $r+1$ 行的落位必在第 $c$ 列或更左侧，这保证了第 $r+1$ 行与第 $r$ 行之间的列严格递增性不被破坏。逆映射由**逆向挤出**唯一确定：在 $Q_n$ 中定位最大标号 $n$ 所在的唯一外角格 $(r,c)$，取出 $P_n$ 中该格元素 $z$；若 $r>1$，在第 $r-1$ 行中寻找最右端严格小于 $z$ 的元素 $w$（由于列严格递增，$P_n(r-1,c)<z$ 必存在）并用 $z$ 替换 $w$，逐行向上挤出直至从第 $1$ 行弹出 $\pi_n$，得到 $(P_{n-1},Q_{n-1})$。该过程与正向行插入逐行互逆，故 $\mathrm{RS}$ 为双射。

**最长递增子序列刻画**：用归纳法验证第 $t$ 步时 $P_t$ 第 $1$ 行第 $k$ 格的数值，恰等于前缀 $(\pi_1,\dots,\pi_t)$ 中全部长为 $k$ 的递增子序列之最小末项。事实上，插入新数 $\pi_t$ 时，它能接在长为 $k-1$ 的递增子序列之后当且仅当 $\pi_t$ 严格大于第 $1$ 行第 $k-1$ 格；若它又小于第 $1$ 行第 $k$ 格，便将其替换为更小的长为 $k$ 递增子序列末项；若大于整行，则末尾新增一格使最长递增子序列长度加 $1$。由此 $\lambda_1$ 必等于 $\pi$ 的最长递增子序列长度。

**最长递减子序列刻画**：对 $a<b<c$，变换 $acb\leftrightarrow cab$ 与 $bac\leftrightarrow bca$ 不改变最长递减子序列长度。事实上，交换后多出的递减对 $ca$ 可分别改用 $cb$ 或 $ba$，仍能接上前后各项。将表从下往上逐行自左向右读出。若一行 $U y V$ 插入 $x$ 时挤出 $y$，则 $U<x<y<V$（按各字母比较）。在字 $U y V x$ 中反复用第二种变换使 $x$ 左移到 $y$ 之后，再用第一种变换使 $y$ 左移到行首，得到 $y U x V$。逐行处理可知，排列与插入表的读字有相同的最长递减子序列长度。每行至多贡献一项，而从下往上读第一列恰得 $\ell(\lambda)$ 项。由 $\lambda_1\cdot\ell(\lambda)\ge n$ 立即推得 Erdős–Szekeres 定理：任意长为 $ab+1$ 的互异实数列必含长 $a+1$ 的递增子序列或长 $b+1$ 的递减子序列。

**取逆的对称性**：记 $\lambda_{ij}$ 为前 $i$ 项中只保留不超过 $j$ 的项所得的插入形状。行插入时大于 $j$ 的数只会挤出更大的数，故删去这些数与先插入再截取小表等价。于是边界 $(\lambda_{in})_i$ 与 $(\lambda_{nj})_j$ 分别记录 $Q$ 与 $P$ 的增长。令 $\alpha=\lambda_{i-1,j-1}$、$\beta=\lambda_{i-1,j}$、$\gamma=\lambda_{i,j-1}$。若 $\beta\ne\gamma$，则 $\lambda_{ij}=\beta\cup\gamma$。若 $\beta=\gamma=\alpha$，则仅在 $\pi_i=j$ 时给 $\alpha$ 的首行添一格。若 $\beta=\gamma$ 比 $\alpha$ 在第 $r$ 行多一格，则新插入的数恰会挤出该格的 $j$，使其落在下一行末尾，故在 $\beta$ 的第 $r+1$ 行添一格。这一规则关于 $\beta,\gamma$ 对称，故将排列矩阵转置只会交换两条边界，即 $\mathrm{RS}(\pi^{-1})=(Q,P)$。

(2) 当双行字中同一顶行标号 $i$ 连续出现时，对应的底行标号按弱递增次序依次行插入，每次挤出路径严格向右移动，故记录表 $Q$ 中填入相同数字 $i$ 的方格形成水平条（每列至多一格），从而 $Q$ 为合法半标准 Young 表；逆向挤出时只需总是选取 $Q$ 中最大标号所占方格的最右端者，即可唯一还原整个矩阵 $A$。最后对矩阵 $A$ 赋权 $\prod_{i,j}(x_i y_j)^{a_{ij}}$，左端按项求和为 $\prod_{i,j}\sum_{a_{ij}\ge 0}(x_i y_j)^{a_{ij}}=\prod_{i,j}(1-x_i y_j)^{-1}$，右端按同形 SSYT 对 $(P,Q)$ 分组求和即得 (1.10)。 $\blacksquare$

> **注 1.21（LGV 引理与 Schur 多项式的交汇）**：
将定理 1.14 的 LGV 引理应用于带水平边权 $x_1,\dots,x_m$ 的网格图，每个半标准 Young 表 $T\in\mathrm{SSYT}_m(\lambda)$ 均唯一对应一族从起点 $a_i=(1-i,1)$ 到终点 $b_i=(\lambda_i+1-i,m)$ 的不相交格路径，从而立得 Schur 多项式的 **Jacobi–Trudi 行列式恒等式** $s_\lambda(x)=\det\bigl(h_{\lambda_i-i+j}(x)\bigr)_{1\le i,j\le \ell}$（其中 $h_k$ 为完全齐次对称多项式）。这把生成函数、不相交格路径、RSK 双射与卷四第 3 章对称群不可约表示紧密焊为一体。

## 1.4 算法实现：Rust 形式幂级数 Newton 求逆与 Pólya 颈链计数

本节用零外部依赖的 Rust 2021 实现本章两类核心算法并在同一程序中完成双向核验：

1. 在模素数 $P=998\,244\,353$ 的形式幂级数环 $\mathbb{F}_P[[z]]$ 上实现朴素乘法、命题 1.2 的 Newton 倍增求逆 `fps_inv` 以及基于 $\log A = \int (A'/A)\,\mathrm{d} z$ 的形式对数 `fps_log`，并分别验证错排数 $D_0,\dots,D_7$ 与标号连通图数 $c_1,\dots,c_7$（Bell 数的形式指数 Newton 迭代留作习题 1.6）。
2. 用精确 `u128` 算术实现循环群 $C_n$、二面体群 $D_n$ 与正方体旋转群的 Pólya 轮换指标公式，并与全量暴力规范形（最小旋转 / 最小旋转翻转代表）枚举作逐项交叉检验。

### Rust 形式幂级数 Newton 求逆、对数连通图与 Pólya 对称计数

```rust
const MOD: u64 = 998_244_353;

fn mod_pow(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 { r = r * a % MOD; }
        a = a * a % MOD;
        e >>= 1;
    }
    r
}

fn fps_mul(a: &[u64], b: &[u64], lim: usize) -> Vec<u64> {
    let mut c = vec![0u64; lim];
    for i in 0..a.len().min(lim) {
        for j in 0..b.len().min(lim - i) {
            c[i + j] = (c[i + j] + a[i] * b[j]) % MOD;
        }
    }
    c
}

// 命题 1.2 Newton 倍增求逆: B <- B * (2 - A * B) mod (z 的 m 次幂)
fn fps_inv(a: &[u64], n: usize) -> Vec<u64> {
    assert!(a[0] != 0);
    let mut b = vec![mod_pow(a[0], MOD - 2)];
    let mut m = 1usize;
    while m < n {
        m *= 2;
        let lim = m.min(n);
        let ab = fps_mul(a, &b, lim);
        let mut two_minus = vec![0u64; lim];
        two_minus[0] = (2 + MOD - ab[0]) % MOD;
        for i in 1..lim {
            two_minus[i] = (MOD - ab[i]) % MOD;
        }
        b = fps_mul(&b, &two_minus, lim);
    }
    b
}

// 形式对数: log(A) = integral(A' / A) dz, 要求 A(0)=1
fn fps_log(a: &[u64], n: usize) -> Vec<u64> {
    assert_eq!(a[0], 1);
    let mut deriv = vec![0u64; n.saturating_sub(1)];
    for i in 1..a.len().min(n) {
        deriv[i - 1] = a[i] * (i as u64) % MOD;
    }
    let inv_a = fps_inv(a, n);
    let prod = fps_mul(&deriv, &inv_a, n.saturating_sub(1));
    let mut out = vec![0u64; n];
    for i in 1..n {
        out[i] = prod[i - 1] * mod_pow(i as u64, MOD - 2) % MOD;
    }
    out
}

fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 { let t = a % b; a = b; b = t; }
    a
}

fn polya_necklace(n: usize, q: u128, dihedral: bool) -> u128 {
    let mut sum: u128 = (0..n).map(|k| q.pow(gcd(k, n) as u32)).sum();
    if !dihedral { return sum / (n as u128); }
    if n % 2 == 1 {
        sum += (n as u128) * q.pow(((n + 1) / 2) as u32);
    } else {
        let half = (n / 2) as u128;
        sum += half * (q.pow((n / 2 + 1) as u32) + q.pow((n / 2) as u32));
    }
    sum / ((2 * n) as u128)
}

fn brute_orbits(n: usize, q: usize, dihedral: bool) -> usize {
    use std::collections::HashSet;
    let total = q.pow(n as u32);
    let mut reps: HashSet<Vec<usize>> = HashSet::new();
    for mut mask in 0..total {
        let mut w = vec![0usize; n];
        for i in 0..n { w[i] = mask % q; mask /= q; }
        let mut best = w.clone();
        for dir in 0..(if dihedral { 2 } else { 1 }) {
            let cur: Vec<usize> = if dir == 0 {
                w.clone()
            } else {
                w.iter().rev().copied().collect()
            };
            for s in 0..n {
                let mut rot = Vec::with_capacity(n);
                rot.extend_from_slice(&cur[s..]);
                rot.extend_from_slice(&cur[..s]);
                if rot < best { best = rot; }
            }
        }
        reps.insert(best);
    }
    reps.len()
}

fn main() {
    let n = 8usize;
    let mut fact = vec![1u64; n];
    let mut ifact = vec![1u64; n];
    for i in 1..n { fact[i] = fact[i - 1] * (i as u64) % MOD; }
    ifact[n - 1] = mod_pow(fact[n - 1], MOD - 2);
    for i in (1..n).rev() { ifact[i - 1] = ifact[i] * (i as u64) % MOD; }

    // 1. 错排 EGF: exp(-z) / (1 - z)
    let mut exp_neg = vec![0u64; n];
    for i in 0..n {
        exp_neg[i] = if i % 2 == 0 { ifact[i] } else { (MOD - ifact[i]) % MOD };
    }
    let one_minus_z = vec![1, MOD - 1];
    let der_egf = fps_mul(&exp_neg, &fps_inv(&one_minus_z, n), n);
    let der: Vec<u64> = (0..n).map(|i| der_egf[i] * fact[i] % MOD).collect();
    assert_eq!(der, vec![1, 0, 1, 2, 9, 44, 265, 1854]);

    // 2. 标号连通图: C(z) = log(A(z))
    let mut all_egf = vec![0u64; n];
    for i in 0..n {
        let edges = (i * i.saturating_sub(1) / 2) as u64;
        all_egf[i] = mod_pow(2, edges) * ifact[i] % MOD;
    }
    let conn_egf = fps_log(&all_egf, n);
    let conn: Vec<u64> = (1..n).map(|i| conn_egf[i] * fact[i] % MOD).collect();
    assert_eq!(conn, vec![1, 1, 4, 38, 728, 26704, 1866256]);
    println!("Derangements D_0..D_7: {:?}", der);
    println!("Connected graphs c_1..c_7: {:?}", conn);

    // 3. Polya 颈链/手链与暴力轨道数交叉核验
    for &(len, q) in &[(4usize, 2usize), (5, 2), (6, 2), (6, 3)] {
        let c_p = polya_necklace(len, q as u128, false);
        let d_p = polya_necklace(len, q as u128, true);
        let c_b = brute_orbits(len, q, false) as u128;
        let d_b = brute_orbits(len, q, true) as u128;
        assert_eq!((c_p, d_p), (c_b, d_b));
        println!("n={}, q={}: C_n={}, D_n={}", len, q, c_p, d_p);
    }

    // 4. 正方体六面旋转着色
    let cube = |q: u128| (q.pow(6) + 6 * q.pow(3) + 3 * q.pow(4)
        + 8 * q.pow(2) + 6 * q.pow(3)) / 24;
    assert_eq!((cube(2), cube(3)), (10, 57));
    println!("Cube face colorings: q=2 -> {}, q=3 -> {}", cube(2), cube(3));
}
```

**实际运行输出与解读**：

```text
Derangements D_0..D_7: [1, 0, 1, 2, 9, 44, 265, 1854]
Connected graphs c_1..c_7: [1, 1, 4, 38, 728, 26704, 1866256]
n=4, q=2: C_n=6, D_n=6
n=5, q=2: C_n=8, D_n=8
n=6, q=2: C_n=14, D_n=13
n=6, q=3: C_n=130, D_n=92
Cube face colorings: q=2 -> 10, q=3 -> 57
```

在模 $998\,244\,353$ 下，尽管 $\widehat{A}(z)$ 作为复级数在原点以外处处发散，Newton 倍增求逆与形式对数仍无误差地恢复了标号连通图数 $c_7=1\,866\,256$；第 16 章将把这里的 $O(n^2)$ 朴素乘法 `fps_mul` 替换为基于原根 $g=3$ 的 $O(n\log n)$ 数论变换（NTT），使 Newton 倍增在万阶规模下同样高效收敛。同时，Pólya 公式在 $n=6, q=2$ 与 $q=3$ 处精确捕捉到翻转合流（$14\to 13$ 与 $130\to 92$），且结果与全量规范形枚举逐项吻合。

> [!NOTE] 多维视角与跨卷贯通：从类型半环到对称商与解析奇点
> 本章的三条计数主线与前后各卷形成清晰接口：
>
> 1. **范畴论与代数接口**：无标号 OGF 的加、乘与序列对应卷一第 2 章中有限集上的余积、积与自由幺半群（列表代数数据类型）；关联代数 $I(P,K)$ 本质上是局部有限范畴（偏序集视作瘦范畴）上的卷积代数；Burnside 与 Pólya 定理则将卷四第 2 章的群作用商从“基数计算”推广为“带权生成函数”。
> 2. **优化与算法接口**：Dilworth 定理与第 7 章的二分图最大匹配—最小点覆盖（König 定理）互为等价表述；命题 1.2 的 Newton 倍增求逆与第 16 章的 NTT 乘法相结合，构成现代计算机代数多项式算术的核心方法。
> 3. **分析与渐近接口**：当 $a_n$ 的闭式不易获得时，第 2 章将令形式变元 $z\in{\mathbb{C}}$，借助卷三第 7 章的复分析主奇点与鞍点法，直接从 $A(z)$ 的解析奇性读出 $a_n$ 的渐近主项。

## 本章习题

1. **1.1** **[基础]**  设 $A(z)=(1-z)^{-3}\in{\mathbb{Q}}[[z]]$，求 $[z^n]A(z)$ 的通项公式与 $[z^5]A(z)$；并利用形式导数与卷积验证 $A(z)=\tfrac12 D^2\!\bigl((1-z)^{-1}\bigr)$。
2. **1.2** **[基础]**  利用指数公式推导含 $n$ 个标号顶点的 $2$-正则简单无向图（即顶点度均为 $2$ 的标号图）之个数 $g_n$ 的指数生成函数 $\widehat{G}(z)$，并算出 $g_3, g_4, g_5$。
3. **1.3** **[进阶]**  设 $P$ 为有限偏序集，记 $\mathcal{A}_{\max}(P)$ 为 $P$ 的全体最大反链之族，其上赋予偏序 $A_1\preceq A_2$ 当且仅当对任意 $x\in A_1$ 均存在 $y\in A_2$ 满足 $x\le y$。对任意 $A_1, A_2\in\mathcal{A}_{\max}(P)$，定义 $A_1\vee A_2$ 为 $A_1\cup A_2$ 中的极大元集、$A_1\wedge A_2$ 为 $A_1\cup A_2$ 中的极小元集。证明：$A_1\vee A_2$ 与 $A_1\wedge A_2$ 均为最大反链，且 $(\mathcal{A}_{\max}(P),\preceq,\vee,\wedge)$ 构成一个分配格。
4. **1.4** **[进阶]**  证明在布尔子集格 $B_n$ 中，由任意两个相邻层 $\binom{[n]}{k}$ 与 $\binom{[n]}{k+1}$ 构成的诱导子偏序集内，任意反链的基数均不超过 $\max\!\left(\binom{n}{k},\binom{n}{k+1}\right)$；并由此构造 $B_n$ 中大小恰为 $\binom{n}{\lfloor n/2\rfloor}$ 的最大反链唯一性判准（区分 $n$ 奇偶）。
5. **1.5** **[挑战]**  设 $p$ 为素数，$q\ge 1$ 为颜色数。利用循环群 $C_p$ 作用于 $q$ 色 $p$-元字，计算轨道大小恰为 $p$ 的颈链个数并顺带给出 Fermat 小定理的组合证明；进而判断：当允许翻转（改用二面体群 $D_p$）且 $p$ 为奇素数时，这 $(q^p-q)/p$ 条非单色颈链是否会在翻转下两两合并为一半？对 $p=5, q=2$ 给出精确分类验证。
6. **1.6** **[编程]**  扩展本章 Rust 程序：利用 `fps_inv` 结合形式积分实现 $\exp(B)$ 的 Newton 迭代（满足 $F' = B' F$ 与 $F_{k+1}\equiv F_k(1 - \log F_k + B)\pmod{z^{2^{k+1}}}$），在模 $998\,244\,353$ 下从 $\widehat{D}(z)=e^z-1$ 恢复 Bell 数 $B_0,\dots,B_9$，并与递推 $B_{n+1}=\sum_{k=0}^n\binom{n}{k}B_k$ 交叉核验。
