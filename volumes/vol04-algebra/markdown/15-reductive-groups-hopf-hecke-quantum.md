# 第 15 章 约化代数群、Hopf 代数、Hecke 代数与量子群

> [!TIP] 从矩阵群的坐标环到量子群
> $\mathrm{GL}_n$ 不只是一个群：它对每个交换 $k$-代数 $R$ 给出群 $\mathrm{GL}_n(R)$，并且这一赋值由多项式环 $k[T_{ij},1/\det]$ 表示。群乘法在坐标环上对偶为余乘法 $\Delta(T_{ij})=\sum_l T_{il}\otimes T_{lj}$，单位元与逆元对偶为余单位与对极。由米田引理，仿射群概形与交换 Hopf 代数反等价；群的李代数则是对偶数代数 $k[\delta]$（$\delta^2=0$）上的点中位于单位元上方的部分。本章先在这一框架下引入 Borel 子群、抛物子群与约化群，并用 Gauss 消元证明 $\mathrm{GL}_n$ 的 Bruhat 分解 $\mathrm{GL}_n=\bigsqcup_{w\in S_n}BwB$；胞腔大小 $|B|q^{\ell(w)}$ 给出 $|\mathrm{GL}_n({\mathbb{F}}_q)|$。然后去掉交换性，研究一般 Hopf 代数及其表示范畴的幺半结构。$B$-双不变函数的卷积代数是群代数 ${\mathbb{C}}[S_n]$ 的形变，即 Iwahori–Hecke 代数，其二次关系 $(T_i-q)(T_i+1)=0$ 中的 $q$ 正是有限域的元素个数。既不交换也不余交换的 Hopf 代数的典型例子是量子群 $U_q({\mathfrak{sl}}_2)$；它的泛 $R$-矩阵满足 Yang–Baxter 方程，使表示范畴成为辫幺半范畴，辫群因而作用在张量幂上，其加权迹给出 Jones 多项式。
>
>   三大试水宇宙中的对照如下。**非交换线性**：$\mathrm{GL}_n(k)$ 的 Bruhat 分解就是“行化简到置换矩阵”；李代数由对偶数计算读出：$\operatorname{Lie}(\mathrm{GL}_n)=M_n(k)$，而 $\det(I+\delta X)=1+\delta\operatorname{tr} X$ 给出 $\operatorname{Lie}(\mathrm{SL}_n)={\mathfrak{sl}}_n(k)$；Yang–Baxter 方程是 $M_8(k)$ 中关于一个 $4\times4$ 矩阵 $R$ 的三次方程。**几何**：坐标环 ${\mathcal{O}}({\mathbb{G}_a}^n)=k[x_1,\dots,x_n]$，余乘法 $x_i\mapsto x_i\otimes1+1\otimes x_i$ 表达向量加法；${\mathbb{G}_m}$ 的表示就是 ${\mathbb{Z}}$-分次向量空间，例如 $k[x_1,\dots,x_n]$ 按次数的分次。**算术**：对非平方整数 $d$，方程 $x^2-dy^2=1$ 定义一个仿射代数群（范数一环面），其 ${\mathbb{Z}}$-点是 ${\mathbb{Z}}[\sqrt d]$ 中范数为 $1$ 的单位，$d>0$ 时由 $-1$ 与 Pell 方程的基本解生成；在 ${\mathbb{Q}}(\sqrt d)$ 上它同构于 ${\mathbb{G}_m}$，在 ${\mathbb{Q}}$ 上则不然。有限域上的点数 $|\mathrm{GL}_n({\mathbb{F}}_q)|$ 与旗的计数是关于 $q$ 的多项式，这些多项式的系数由 Weyl 群的长度函数决定。

## 15.1 仿射代数群与 Bruhat 分解

本节 $k$ 为域，${\mathbf{CAlg}}_k$ 为交换 $k$-代数范畴，$\otimes=\otimes_k$。对 $A\in{\mathbf{CAlg}}_k$ 记 $h^A=\operatorname{Hom}_{k\text{-alg}}(A,-)\colon{\mathbf{CAlg}}_k\to{\mathbf{Set}}$。米田引理（卷一第 4 章）给出 $\operatorname{Hom}(h^A,h^B)\cong\operatorname{Hom}_{k\text{-alg}}(B,A)$，即 $A\mapsto h^A$ 是 ${\mathbf{CAlg}}_k^{\mathrm{op}}$ 到函子范畴的全忠实嵌入，其像正是仿射 $k$-概形的点函子（第 11.1 节）。由于 $A\otimes B$ 是 ${\mathbf{CAlg}}_k$ 中的余积，$h^{A\otimes B}\cong h^A\times h^B$；$h^k$ 是终对象。

### 15.1.1 仿射群概形与坐标 Hopf 代数

> [!NOTE] 定义 15.1（仿射群概形与仿射代数群）
> $k$ 上的**仿射群概形**（affine group scheme）是函子 $G\colon{\mathbf{CAlg}}_k\to{\mathbf{Grp}}$，使得它与遗忘函子 ${\mathbf{Grp}}\to{\mathbf{Set}}$ 的复合可表：存在 ${\mathcal{O}}(G)\in{\mathbf{CAlg}}_k$ 与自然同构 $G\cong h^{{\mathcal{O}}(G)}$。${\mathcal{O}}(G)$ 称为 $G$ 的**坐标环**（coordinate ring）。若 ${\mathcal{O}}(G)$ 是有限生成 $k$-代数，则称 $G$ 为**仿射代数群**（affine algebraic group）。同态是取值于 ${\mathbf{Grp}}$ 的自然变换。

#### 例 15.2（基本例子）

  (1) 加法群 ${\mathbb{G}_a}(R)=(R,+)$：${\mathcal{O}}({\mathbb{G}_a})=k[T]$，余乘法 $\Delta T=T\otimes1+1\otimes T$，余单位 $\varepsilon(T)=0$，对极 $S(T)=-T$。(2) 乘法群 ${\mathbb{G}_m}(R)=R^\times$：${\mathcal{O}}({\mathbb{G}_m})=k[T,T^{-1}]$，$\Delta T=T\otimes T$，$\varepsilon(T)=1$，$S(T)=T^{-1}$。(3) 单位根群 $\mu_n(R)=\{r\in R\mid r^n=1\}$：${\mathcal{O}}(\mu_n)=k[T]/(T^n-1)$，结构由 ${\mathbb{G}_m}$ 诱导。(4) $\mathrm{GL}_n$：${\mathcal{O}}(\mathrm{GL}_n)=k[T_{ij}][1/\det]$，泛元素是矩阵 $(T_{ij})\in\mathrm{GL}_n({\mathcal{O}}(\mathrm{GL}_n))$——每个 $g\in\mathrm{GL}_n(R)$ 对应唯一的同态 $T_{ij}\mapsto g_{ij}$；矩阵乘法对偶为 $\Delta(T_{ij})=\sum_{l}T_{il}\otimes T_{lj}$，$\varepsilon(T_{ij})=\delta_{ij}$，$S(T_{ij})$ 是 $(T_{ij})^{-1}=\det^{-1}\operatorname{adj}(T_{ij})$ 的 $(i,j)$ 元。$\mathrm{SL}_n$ 的坐标环为 $k[T_{ij}]/(\det-1)$。(5) 对 $C\in\mathrm{GL}_n(k)$，$G(R)=\{A\in\mathrm{GL}_n(R)\mid A^{\mathsf T}CA=C\}$ 由多项式方程定义，是 $\mathrm{GL}_n$ 的闭子群；$C$ 为非退化交错矩阵时得到辛群，为非退化对称矩阵且 $\operatorname{char} k\neq2$ 时得到正交群。

  (6)（算术例子）设 $d$ 为非平方整数，$k={\mathbb{Q}}$。**范数一环面**（norm-one torus）$T_d(R)=\{(x,y)\in R^2\mid x^2-dy^2=1\}$ 以 $(x,y)(x',y')=(xx'+dyy',\ xy'+x'y)$ 为乘法，单位 $(1,0)$，逆 $(x,-y)$；${\mathcal{O}}(T_d)={\mathbb{Q}}[X,Y]/(X^2-dY^2-1)$，$\Delta X=X\otimes X+dY\otimes Y$，$\Delta Y=X\otimes Y+Y\otimes X$。对应 $(x,y)\leftrightarrow x+y\sqrt d$ 把 $T_d({\mathbb{Q}})$ 等同于 ${\mathbb{Q}}(\sqrt d)$ 中范数为 $1$ 的元素；同一方程在 ${\mathbb{Z}}$ 上定义群概形，其 ${\mathbb{Z}}$-点是 ${\mathbb{Z}}[\sqrt d]$ 中范数为 $1$ 的单位，$d>0$ 时它们恰为 $\pm\eta^m$（$m\in{\mathbb{Z}}$），$\eta$ 为 Pell 方程 $x^2-dy^2=1$ 的基本解（卷六第 1.2 节）。在包含 $\sqrt d$ 的域上，$(x,y)\mapsto x+y\sqrt d$ 给出同构 $T_d\cong{\mathbb{G}_m}$，逆为 $u\mapsto\bigl(\frac{u+u^{-1}}2,\frac{u-u^{-1}}{2\sqrt d}\bigr)$。但在 ${\mathbb{Q}}$ 上 $T_d\not\cong{\mathbb{G}_m}$：${\mathbb{Q}}$ 上的同态 $T_d\to{\mathbb{G}_m}$ 由 $T$ 的像决定，它是 ${\mathcal{O}}(T_d)$ 中满足 $\Delta a=a\otimes a$、$\varepsilon(a)=1$ 的类群元。基变换到 ${\mathbb{Q}}(\sqrt d)$ 后 ${\mathcal{O}}(T_d)\otimes{\mathbb{Q}}(\sqrt d)={\mathbb{Q}}(\sqrt d)[u,u^{-1}]$，$u=X+Y\sqrt d$，$\Delta u=u\otimes u$；比较 $\Delta(\sum_mc_mu^m)=\sum_mc_mu^m\otimes u^m$ 的系数知类群元恰为 $u^m$（$m\in{\mathbb{Z}}$）。共轭 $\sqrt d\mapsto-\sqrt d$ 把 $u$ 变为 $X-Y\sqrt d=u^{-1}$，故 $u^m$ 属于 ${\mathcal{O}}(T_d)$ 当且仅当 $m=0$。于是 $T_d$ 在 ${\mathbb{Q}}$ 上只有平凡特征标，而 ${\mathbb{G}_m}$ 有特征标 $t\mapsto t$。$d<0$ 时也可直接看出：$T_d({\mathbb{R}})$ 是紧圆周，而 ${\mathbb{G}_m}({\mathbb{R}})={\mathbb{R}}^\times$ 不紧。

> [!IMPORTANT] 命题 15.3（群结构与余乘法）
> 设 $A\in{\mathbf{CAlg}}_k$，$m\colon A\otimes A\to A$ 为乘法，$\eta\colon k\to A$ 为单位映射。在函子 $h^A$ 上给出（关于 $R$ 自然的）群结构，等价于给出 $k$-代数同态 $\Delta\colon A\to A\otimes A$、$\varepsilon\colon A\to k$、$S\colon A\to A$，满足
>
> $$
> \begin{aligned}
>       (\Delta\otimes\mathrm{id})\Delta&=(\mathrm{id}\otimes\Delta)\Delta,\\
>       (\varepsilon\otimes\mathrm{id})\Delta&=\mathrm{id}=(\mathrm{id}\otimes\varepsilon)\Delta,\\
>       m(S\otimes\mathrm{id})\Delta&=\eta\varepsilon=m(\mathrm{id}\otimes S)\Delta .
>     \end{aligned} \tag{15.1}
> $$
>
>   对应关系为：$x,y\in h^A(R)$ 的乘积是 $x\cdot y=m_R\circ(x\otimes y)\circ\Delta$，单位元是 $\eta_R\circ\varepsilon$，$x$ 的逆是 $x\circ S$。因此 $G\mapsto{\mathcal{O}}(G)$ 给出仿射群概形范畴与交换 Hopf 代数（第 15.2 节）范畴之间的反等价，其中有限生成的 Hopf 代数对应仿射代数群。

**证明.** 由 $h^{A\otimes A}\cong h^A\times h^A$ 与米田引理，自然变换 $h^A\times h^A\to h^A$、$h^k\to h^A$、$h^A\to h^A$ 分别一一对应于代数同态 $A\to A\otimes A$、$A\to k$、$A\to A$，且自然变换的复合对应于代数同态的反向复合。具体地，令 $\iota_1(a)=a\otimes1$、$\iota_2(a)=1\otimes a$，则 $(\iota_1,\iota_2)$ 是 $h^A\times h^A$ 在 $A\otimes A$ 处的泛元素；乘法 $\mu$ 对应 $\Delta=\mu_{A\otimes A}(\iota_1,\iota_2)$。对任意 $x,y\colon A\to R$，同态 $m_R\circ(x\otimes y)\colon A\otimes A\to R$ 把 $(\iota_1,\iota_2)$ 送到 $(x,y)$，由自然性 $\mu_R(x,y)=m_R\circ(x\otimes y)\circ\Delta$。结合律是 $h^A\times h^A\times h^A\to h^A$ 的两个自然变换相等，由米田引理等价于对应的两个同态 $A\to A\otimes A\otimes A$ 相等，即余结合律；单位律同理对应余单位律。逆元律 $x\cdot x^{-1}=e$ 对一切 $R$ 与 $x$ 成立，取泛元素 $x=\mathrm{id}_A$ 得 $m(\mathrm{id}\otimes S)\Delta=\eta\varepsilon$，反之由自然性对一切 $x$ 成立；另一侧相同。群同态 $h^A\to h^B$ 对应满足 $(f\otimes f)\Delta_B=\Delta_A f$ 的代数同态 $f\colon B\to A$；群同态自动保持单位元与逆元，相应地 $f$ 自动与 $\varepsilon$、$S$ 交换。 $\blacksquare$

### 15.1.2 对偶数与李代数

记 $k[\delta]=k[x]/(x^2)$ 为**对偶数**（dual numbers）代数，$\delta$ 为 $x$ 的像；$\delta\mapsto0$ 给出 $k[\delta]\to k$。为与余单位 $\varepsilon$ 区分，本章用 $\delta$ 表示对偶数的生成元。

> [!NOTE] 定义 15.4（代数群的李代数）
> 仿射群概形 $G$ 的**李代数**（Lie algebra）是 $\operatorname{Lie}(G)=\operatorname{ker}\bigl(G(k[\delta])\to G(k)\bigr)$。设 $I=\operatorname{ker}\varepsilon\subseteq{\mathcal{O}}(G)$ 为**增广理想**（augmentation ideal）。

> [!IMPORTANT] 命题 15.5（李代数的三种描述）
> (1) $\operatorname{Lie}(G)$ 与满足 $D(fg)=\varepsilon(f)D(g)+\varepsilon(g)D(f)$ 的线性映射 $D\colon{\mathcal{O}}(G)\to k$（在单位元处的导子）之集一一对应，也与 $\operatorname{Hom}_k(I/I^2,k)$ 一一对应，从而是 $k$-向量空间。(2) 若 $G\subseteq\mathrm{GL}_n$ 是由理想 $J\subseteq{\mathcal{O}}(\mathrm{GL}_n)$ 定义的闭子群，则 $\operatorname{Lie}(G)=\{X\in M_n(k)\mid I+\delta X\in G(k[\delta])\}$，且它在换位子 $[X,Y]=XY-YX$ 下封闭。

**证明.** (1) 代数同态 $\varphi\colon{\mathcal{O}}(G)\to k[\delta]$ 写成 $\varphi(f)=\varphi_0(f)+\delta D(f)$。$\varphi$ 保乘法当且仅当 $\varphi_0$ 保乘法且 $D(fg)=\varphi_0(f)D(g)+\varphi_0(g)D(f)$。$\varphi\in\operatorname{Lie}(G)$ 意为 $\varphi_0=\varepsilon$，故得第一个对应。这样的 $D$ 在 $k\cdot1$ 与 $I^2$ 上为零；而 ${\mathcal{O}}(G)=k\cdot1\oplus I$，所以 $D$ 由它在 $I/I^2$ 上诱导的线性映射决定，且 $I/I^2$ 上任一线性映射都这样产生。

  (2) 第一个等式是定义的改写：$\mathrm{GL}_n(k[\delta])$ 中位于 $I$ 上方的元素恰为 $I+\delta X$（其逆为 $I-\delta X$）。设 $X,Y\in\operatorname{Lie}(G)$。在 $R=k[\delta_1,\delta_2]$（$\delta_1^2=\delta_2^2=0$）中，经 $\delta\mapsto\delta_1$、$\delta\mapsto\delta_2$ 得 $g=I+\delta_1X$、$h=I+\delta_2Y\in G(R)$。直接展开（凡含 $\delta_1^2$ 或 $\delta_2^2$ 的项为零）：
  
$$
ghg^{-1}h^{-1}=(I+\delta_1X)(I+\delta_2Y)(I-\delta_1X)(I-\delta_2Y)=I+\delta_1\delta_2(XY-YX).
$$

  故对一切 $f\in J$ 有 $f(I+\delta_1\delta_2[X,Y])=0$。同态 $k[\delta]\to R$，$\delta\mapsto\delta_1\delta_2$ 是单射，而 $f(I+\delta[X,Y])\in k[\delta]$ 在其下的像正是 $f(I+\delta_1\delta_2[X,Y])=0$，所以 $f(I+\delta[X,Y])=0$，即 $[X,Y]\in\operatorname{Lie}(G)$。 $\blacksquare$

#### 例 15.6（李代数的计算）

  (1) $\operatorname{Lie}(\mathrm{GL}_n)=M_n(k)={\mathfrak{gl}}_n(k)$。(2) 由 Leibniz 展开，$\det(I+\delta X)$ 中恒等置换的项是 $\prod_i(1+\delta x_{ii})=1+\delta\operatorname{tr} X$，其余置换至少含两个非对角因子，每个都是 $\delta$ 的倍数，乘积为零；故 $\det(I+\delta X)=1+\delta\operatorname{tr} X$，$\operatorname{Lie}(\mathrm{SL}_n)={\mathfrak{sl}}_n(k)$。(3) $(I+\delta X)^{\mathsf T}C(I+\delta X)=C+\delta(X^{\mathsf T}C+CX)$，故例 15.2(5) 中群的李代数是 $\{X\mid X^{\mathsf T}C+CX=0\}$，与第 13.1 节的正交与辛李代数一致。(4) $\operatorname{Lie}({\mathbb{G}_a})=\operatorname{Lie}({\mathbb{G}_m})=k$。(5) $(1+\delta a)^n=1+n\delta a$，故 $\operatorname{Lie}(\mu_n)=\{a\in k\mid na=0\}$：$\operatorname{char} k\nmid n$ 时为零，$\operatorname{char} k=p\mid n$ 时为 $k$。

对仿射代数群 $G$，括号的内在定义不依赖于嵌入：$G(R)$ 在 $\operatorname{Lie}(G)\otimes R\subseteq G(R[\delta])$ 上的共轭作用给出伴随表示 $\operatorname{Ad}\colon G\to\mathrm{GL}_{\operatorname{Lie}(G)}$，其微分 $\operatorname{ad}=\operatorname{Lie}(\operatorname{Ad})$ 定义 $[X,Y]=\operatorname{ad}(X)(Y)$；由于每个仿射代数群都是某个 $\mathrm{GL}_n$ 的闭子群（第 15.2.3 小节），这与命题 15.5(2) 一致。一般地 $\dim\operatorname{Lie}(G)\ge\dim G$，等号成立当且仅当 $G$ 光滑；特征 $0$ 时每个仿射代数群都光滑（Cartier 定理，证明从略）。

> [!WARNING] 群概形不由域上的点决定；特征 $p$ 的两个障碍
> (1) 设 $\operatorname{char} k=p>0$。由于 $T^p-1=(T-1)^p$，对任意域 $K\supseteq k$ 都有 $\mu_p(K)=\{1\}$，但 ${\mathcal{O}}(\mu_p)=k[T]/(T-1)^p\neq k$，且 $\operatorname{Lie}(\mu_p)=k\neq0$。Frobenius 同态 $F\colon{\mathbb{G}_m}\to{\mathbb{G}_m}$，$t\mapsto t^p$，在完全域的点上是双射，却不是同构：它的核是 $\mu_p$，其微分 $(1+\delta a)\mapsto(1+\delta a)^p=1$ 为零。只看域值点会把 $F$ 误认为同构；区分二者的不变量是核的坐标环中的幂零元，等价地是李代数上的微分。(2) 特征 $0$ 时半单李代数的有限维表示完全可约（第 13.2 节），连通约化群亦然；特征 $p$ 时这一点失效。取 $G=\mathrm{SL}_2$ 作用于 $V=\operatorname{Sym}^p(k^2)$（$x,y$ 的 $p$ 次型）。由 $(ax+cy)^p=a^px^p+c^py^p$，$W=\langle x^p,y^p\rangle$ 是子表示。若 $W'$ 是 $G$-稳定补，它在对角环面下是权空间之和；$V$ 的各权空间 $\langle x^iy^{p-i}\rangle$ 是一维且两两不同，故 $W'=\langle x^iy^{p-i}\mid0<i<p\rangle$。但取 $u\in G$ 使 $x\mapsto x$、$y\mapsto x+y$，则 $u(xy^{p-1})=x(x+y)^{p-1}$ 中 $x^p$ 的系数为 $1$，不在 $W'$ 中，矛盾。这个不分裂扩张在 $\operatorname{Ext}^1_G(V/W,W)$ 中给出非零类，度量了完全可约性的失效。

### 15.1.3 Borel 子群、抛物子群与约化群

本小节设 $k$ 代数闭，$G$ 为连通的光滑仿射代数群（群簇），本小节的闭子群均取光滑闭子群。$G$ 的元素 $g$ 称为**幺幂的**（unipotent），若在某个（从而每个）忠实表示中 $g-1$ 幂零；所有元素幺幂的群称为幺幂群，它可共轭到对角元全为 $1$ 的上三角矩阵群 $U_n$ 中。**环面**（torus）是同构于 ${\mathbb{G}_m}^r$ 的群。

> [!NOTE] 定义 15.7（Borel 子群、抛物子群与约化群）
> $G$ 的**Borel 子群**（Borel subgroup）是极大的连通可解闭子群（光滑）。闭子群 $P$ 称为**抛物子群**（parabolic subgroup），若商簇 $G/P$ 完备（等价地，射影）。$G$ 的**根基**（radical）$R(G)$ 是极大的连通可解正规闭子群，**幺幂根基**（unipotent radical）$R_u(G)$ 是极大的连通幺幂正规闭子群。若 $R_u(G)=1$，称 $G$ 为**约化群**（reductive group）；若 $R(G)=1$，称 $G$ 为**半单群**（semisimple group）。

> [!IMPORTANT] 定理 15.8（结构定理）
> 设 $k$ 代数闭，$G$ 为连通光滑仿射代数群。
>
> 1. （Borel）任意两个 Borel 子群在 $G(k)$ 下共轭，$G/B$ 是射影簇；任意两个极大环面共轭。
> 2. 闭子群 $P$ 是抛物子群当且仅当 $P$ 包含某个 Borel 子群。
> 3. 若 $\operatorname{char} k=0$，则 $G$ 约化当且仅当其每个有限维表示都完全可约。
> 4. （Chevalley）若 $G$ 约化，$T\subseteq B$ 为极大环面与 Borel 子群，$W=N_G(T)/T$，则 $W$ 是根系 $\Phi(G,T)$ 的 Weyl 群，且 $G(k)=\bigsqcup_{w\in W}B\dot wB$（$\dot w\in N_G(T)$ 为 $w$ 的代表元）。连通约化群在同构下由其**根数据**（root datum）$(X^*(T),\Phi,X_*(T),\Phi^\vee)$ 完全分类。

**证明要点.** 证明从略。关键困难在 (1)：需要 Borel 不动点定理——连通可解群作用在非空完备簇上必有不动点。它对群的维数归纳证明：借助导出子群可证，对连通可解群 $H$ 及其任一闭子群 $H_0$，$H/H_0$ 不含正维数的完备子簇；而维数最小的轨道是闭的，从而完备，只能是一点。把它用于 $\mathrm{GL}_n$ 的完全旗簇，即得 Lie–Kolchin 定理（Lie 定理（第 13.1 节）的群版本：$\mathrm{GL}_n(k)$ 的连通可解闭子群可同时上三角化）。再取维数最大的连通可解闭子群 $B$，由 Chevalley 定理取忠实表示 $V$ 与直线 $L$ 使 $B$ 是 $L$ 的概形论稳定子群（必要时直和一个忠实表示）；由 Lie–Kolchin 定理，$B$ 稳定 $V$ 中以 $L$ 开头的某个完全旗 $f$，其稳定子群恰为 $B$。$G\cdot f$ 在旗簇中是闭轨道：其边界中的轨道维数更小，稳定子群可解（含于某个旗的稳定子群）且维数大于 $\dim B$，与 $B$ 的选取矛盾。于是 $G\cdot f$ 完备，由齐性空间同构 $G/B\simeq G\cdot f$ 得到 $G/B$ 的完备性。(4) 的分类需要把问题约化到秩 $1$ 的群 $\mathrm{SL}_2$、$\mathrm{PGL}_2$，并验证根数据决定群的乘法规则。 $\blacksquare$

> [!IMPORTANT] 命题 15.9（$\mathrm{GL}_n$ 的 Borel 子群与约化性）
> 设 $n\ge2$，$B\subseteq\mathrm{GL}_n$ 为上三角矩阵群，$T$ 为对角矩阵群，$U=U_n$。(1) $\mathrm{GL}_n$ 的 Borel 子群恰为完全旗的稳定子群，即 $B$ 的共轭；包含 $B$ 的抛物子群是分块上三角群（部分旗的稳定子群）。(2) $R_u(\mathrm{GL}_n)=1$，$R(\mathrm{GL}_n)$ 为纯量矩阵群 ${\mathbb{G}_m}$，故 $\mathrm{GL}_n$ 约化而不半单；$\mathrm{SL}_n$ 半单。(3) $B$ 可解但不约化：$R_u(B)=U$。

**证明.** (1) $B$ 连通可解。设 $H\supseteq B$ 连通可解；由 Lie–Kolchin 定理 $H$ 稳定某个完全旗 $\mathcal F$，从而 $B$ 也稳定 $\mathcal F$。$k$ 无限，$B$ 含对角元两两不同的对角矩阵，故 $B$-稳定子空间是坐标直线之和；再由 $I+E_{ij}\in B$（$i<j$）把 $e_j$ 变为 $e_j+e_i$，$B$-稳定子空间只能是 $\langle e_1,\dots,e_i\rangle$，于是 $\mathcal F$ 是标准旗，$H\subseteq B$。故 $B$ 是 Borel 子群，由定理 15.8(1) 其余 Borel 子群都是它的共轭。分块上三角群含 $B$，由定理 15.8(2) 是抛物子群。反过来，包含 $B$ 的闭子群是若干 $B\dot wB$ 之并，可以证明它恰为某个 $P_I=\bigsqcup_{w\in W_I}B\dot wB$，其中 $W_I$ 是由 $I\subseteq\{s_1,\dots,s_{n-1}\}$ 生成的子群，$P_I$ 是相应的分块上三角群（证明从略；习题 15.3 验证 $n=3$ 时两个极大的 $P_I$ 满足 $P_i=B\sqcup B\dot s_iB$）。

  (2) $R_u(\mathrm{GL}_n)$ 连通可解，含于某个 Borel 子群；它正规，而 Borel 子群两两共轭，故它含于每个 Borel 子群，特别地含于 $B\cap B^-=T$（$B^-$ 为下三角群，是 $B$ 被反序置换矩阵共轭所得）。$T$ 中幺幂元只有 $I$，故 $R_u(\mathrm{GL}_n)=1$。同理 $R(\mathrm{GL}_n)\subseteq T$；若 $t=\operatorname{diag}(t_1,\dots,t_n)\in R(\mathrm{GL}_n)$，由正规性 $(I+E_{ij})t(I-E_{ij})=t+(t_j-t_i)E_{ij}\in T$，得 $t_i=t_j$，故 $R(\mathrm{GL}_n)$ 含于纯量矩阵群；后者连通可解正规，故二者相等。对 $\mathrm{SL}_n$ 同样得 $R(\mathrm{SL}_n)\subseteq\mu_n\cdot I$，它是有限的，连通性迫使 $R(\mathrm{SL}_n)=1$。(3) $U$ 是 $B$ 的连通幺幂正规子群，$B/U\cong T$ 中无非平凡幺幂元。 $\blacksquare$

$\mathrm{GL}_n$ 的根数据是 $({\mathbb{Z}}^n,\{e_i-e_j\}_{i\neq j},{\mathbb{Z}}^n,\{e_i-e_j\}_{i\neq j})$，Weyl 群为 $S_n$；$\mathrm{SL}_n$ 与 $\mathrm{PGL}_n$ 有同一根系 $A_{n-1}$ 而根数据不同，前者的特征标格是权格（余根格的对偶），后者是根格本身，这正是同一 Dynkin 图（第 13.3 节）可对应多个群的原因。$\mathrm{Sp}_{2n}$ 与 $\mathrm{SO}_n$（$n\ge3$，$\operatorname{char} k\neq2$）都是半单群（$\mathrm{SO}_2\cong{\mathbb{G}_m}$ 是环面）。范数一环面 $T_d$ 在 ${\mathbb{Q}}$ 上是非分裂环面（基变换到 ${\overline{\mathbb{Q}}}$ 后同构于 ${\mathbb{G}_m}$），从而约化；而 ${\mathbb{G}_a}$ 与 $B$ 不约化。

### 15.1.4 $\mathrm{GL}_n$ 的 Bruhat 分解与胞腔计数

本小节 $k$ 为任意域，$G=\mathrm{GL}_n(k)$，$B$、$U$、$T$ 如上。对 $w\in S_n$，令置换矩阵 $\dot w$ 满足 $\dot we_j=e_{w(j)}$，则 $\dot w\dot v=\dot u$，其中 $u=wv$。记 $\ell(w)=\#\{i<j\mid w(i)>w(j)\}$ 为逆序数，它等于 $w$ 关于 $s_i=(i\ i{+}1)$ 的 Coxeter 长度（第 13.3 节）。

> [!IMPORTANT] 定理 15.10（Bruhat 分解）
> $\mathrm{GL}_n(k)=\bigsqcup_{w\in S_n}B\dot wB$（不交并）。

**证明.** **存在性**。左乘 $B$ 中元素实现“把第 $j$ 行的倍数加到第 $i$ 行（$i<j$）”与行的非零倍乘；右乘 $B$ 中元素实现“把第 $i$ 列的倍数加到第 $j$ 列（$i<j$）”与列的非零倍乘。对 $j=1,\dots,n$ 依次处理第 $j$ 列，归纳假设前 $j-1$ 列已化为 $e_{w(1)},\dots,e_{w(j-1)}$，且第 $w(1),\dots,w(j-1)$ 行在第 $j$ 列及其右侧全为零。由可逆性，第 $j$ 列在其余各行中有非零元；取其中最下方者，记其所在行为 $w(j)$。第 $w(j)$ 行在前 $j-1$ 列中为零，因此把它的倍数加到上方各行不改变前 $j-1$ 列；用这样的行变换消去第 $j$ 列中第 $w(j)$ 行以上的元素，再把该元化为 $1$（第 $w(j)$ 行以下的元素已为零）。然后把第 $j$ 列的倍数加到右侧各列，消去第 $w(j)$ 行在第 $j$ 列右侧的元素。$n$ 步后得到 $\dot w$，即 $g\in B\dot wB$。

  **唯一性**。对矩阵 $g$，令 $r_{ij}(g)$ 为由第 $i,\dots,n$ 行与第 $1,\dots,j$ 列组成的子矩阵的秩。对 $b\in B$，$bg$ 的第 $i,\dots,n$ 行是 $g$ 的这些行经 $b$ 右下角可逆块作用所得，$gb$ 的前 $j$ 列是 $g$ 的前 $j$ 列经 $b$ 左上角可逆块作用所得，故 $r_{ij}$ 在 $B\times B$ 作用下不变。对置换矩阵，$r_{ij}(\dot w)=\#\{l\le j\mid w(l)\ge i\}$，于是 $r_{ij}(\dot w)-r_{i,j-1}(\dot w)=1$ 当且仅当 $w(j)\ge i$，从而 $w(j)=\max\{i\mid r_{ij}-r_{i,j-1}=1\}$ 由这些秩决定。故 $w\neq w'$ 时 $B\dot wB\neq B\dot w'B$。 $\blacksquare$

> [!IMPORTANT] 命题 15.11（胞腔的大小）
> (1) $B\cap\dot wB\dot w^{-1}$ 由 $B$ 中满足“当 $a<b$ 且 $w^{-1}(a)>w^{-1}(b)$ 时第 $(a,b)$ 元为零”的矩阵组成。(2) 若 $k={\mathbb{F}}_q$，则 $|B|=(q-1)^nq^{n(n-1)/2}$，且 $|B\dot wB|=|B|\,q^{\ell(w)}$。

**证明.** (1) $(\dot w^{-1}M\dot w)_{ij}=M_{w(i)w(j)}$。$M\in\dot wB\dot w^{-1}$ 当且仅当 $M_{w(i)w(j)}=0$ 对一切 $i>j$ 成立，即 $M_{ab}=0$ 每当 $w^{-1}(a)>w^{-1}(b)$；与上三角条件合并即得。(2) $B\times B$ 经 $(b_1,b_2)\cdot g=b_1gb_2^{-1}$ 可迁地作用于 $B\dot wB$，$\dot w$ 的稳定子群同构于 $B\cap\dot wB\dot w^{-1}$。由 (1)，后者的对角元任取于 ${\mathbb{F}}_q^\times$，允许非零的严格上三角位置的个数为 $\#\{a<b\mid w^{-1}(a)<w^{-1}(b)\}=\binom n2-\ell(w^{-1})=\binom n2-\ell(w)$。由轨道–稳定子定理，$|B\dot wB|=|B|^2/\bigl((q-1)^nq^{\binom n2-\ell(w)}\bigr)=|B|q^{\ell(w)}$。 $\blacksquare$

> [!IMPORTANT] 推论 15.12（$\mathrm{GL}_n({\mathbb{F}}_q)$ 的阶与旗的计数）
> $|\mathrm{GL}_n({\mathbb{F}}_q)|=|B|\sum_{w\in S_n}q^{\ell(w)}$，且 ${\mathbb{F}}_q^n$ 中完全旗的个数为
>
> $$
> |G/B|=\sum_{w\in S_n}q^{\ell(w)}=\prod_{i=1}^n\frac{q^i-1}{q-1}.
> $$

**证明.** 第一式由定理 15.10 与命题 15.11 得到。另一方面，逐列选取线性无关向量得 $|\mathrm{GL}_n({\mathbb{F}}_q)|=\prod_{i=0}^{n-1}(q^n-q^i)=q^{n(n-1)/2}\prod_{i=1}^n(q^i-1)$，除以 $|B|$ 即得第二式。两边都是 $q$ 的多项式，且在无穷多个素数幂处相等，故作为多项式相等，这重新证明了第 13 章习题中的长度生成函数公式。 $\blacksquare$

#### 例 15.13（$\mathrm{GL}_2$ 与 $\mathrm{GL}_3({\mathbb{F}}_2)$）

  $n=2$：$\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\in B$ 当且仅当 $c=0$，否则落在 $B\dot sB$ 中，$|\mathrm{GL}_2({\mathbb{F}}_q)|=(q-1)^2q(1+q)=(q^2-1)(q^2-q)$。几何上，$G/B={\mathbb{P}}^1(k)$，$B$ 固定点 $\infty=[1:0]$ 并在其余 $q$ 个点上可迁，两个胞腔正是 $\{\infty\}$ 与仿射直线 ${\mathbb{A}}^1$。$n=3$、$q=2$：$|B|=8$，$S_3$ 的长度分布为 $0,1,1,2,2,3$，于是
  
$$
|\mathrm{GL}_3({\mathbb{F}}_2)|=8\cdot(1+2+2+4+4+8)=168,
$$

  与 $(8-1)(8-2)(8-4)=168$ 一致。第 15.4 节以枚举核对每个胞腔的大小。

> **注 15.14（Schubert 胞腔与 Tits 系）**：
  对任意域 $k$，令 $U_w=\{u\in U\mid u_{ab}=0\text{ 若 }a<b\text{ 且 }w^{-1}(a)<w^{-1}(b)\}\cong k^{\ell(w)}$，则 $u\mapsto u\dot wB$ 给出双射 $U_w\to B\dot wB/B$，旗簇 $G/B$ 分解为仿射空间 ${\mathbb{A}}^{\ell(w)}$ 之并（Schubert 胞腔）。抽象地，四元组 $(G,B,N,S)$（$N$ 为单项矩阵群，$S=\{s_i\}$）满足 **Tits 系**（Tits system，又称 BN 对）公理：$B,N$ 生成 $G$，$B\cap N=T\trianglelefteq N$，$W=N/T$ 由对合 $S$ 生成，$sBw\subseteq BwB\cup BswB$，$sBs\not\subseteq B$；由这些公理即可推出 $G=\bigsqcup_wBwB$。定理 15.8(4) 的 Bruhat 分解就是这样得到的。

### 15.1.5 经典不变量理论与几何不变量理论（GIT）

设 $k$ 为特征 $0$ 的代数闭域，$G$ 为线性约化群（例如有限群或连通约化代数群，定理 15.8(3)）。当 $G$ 有理作用于有限维空间 $V$（从而经 $(g \cdot f)(v) = f(g^{-1}v)$ 作用于多项式环 $S = k[V] = \operatorname{Sym}(V^*)$）或有限生成交换 $k$-代数 $A$ 上时，**不变量环**（invariant ring）$A^G \coloneqq \{a \in A : g \cdot a = a,\ \forall g \in G\}$ 刻画群作用下的对称函数。由完全可约性，$A$ 分解为 $A^G$ 与其唯一 $G$-不变补 $A_G$（由所有非平凡不可约子表示张成）之直和；投影 $R \colon A \to A^G$ 称为 **Reynolds 算子**（Reynolds operator；对有限群即群平均 $R(a) = \frac1{|G|}\sum_{g \in G} g \cdot a$），它满足 $A^G$-模同态性质 $R(ha) = hR(a)$（$\forall h \in A^G,\ a \in A$）。

> [!IMPORTANT] 定理 15.15（Hilbert 有限生成定理）
> 设 $\operatorname{char} k = 0$，$G$ 为线性约化群，有理作用于有限生成交换 $k$-代数 $A$ 上。则不变量环 $A^G$ 是有限生成 $k$-代数。

**证明.** 先设 $A = S = k[V] = \bigoplus_{d \ge 0} S_d$ 为标准分次多项式环（$G$ 保持每次分量），令 $S^G_+ \coloneqq \bigoplus_{d \ge 1} S^G_d$，并令 $I \coloneqq S \cdot S^G_+$ 为其在 $S$ 中生成的理想。由 Hilbert 基定理（定理 9.12），$I$ 有限生成，故存在有限个齐次不变量 $f_1, \dots, f_m \in S^G_+$ 使 $I = (f_1, \dots, f_m)S$。下对次数 $d \ge 0$ 归纳证明 $S^G = k[f_1, \dots, f_m]$：$d = 0$ 显然；若 $f \in S^G_d$（$d \ge 1$），则 $f \in I$，写 $f = \sum_{i=1}^m h_i f_i$，其中 $h_i \in S$ 齐次且 $\deg h_i = d - \deg f_i < d$。两边作用 Reynolds 算子 $R$ 得
  
$$
f = R(f) = \sum_{i=1}^m R(h_i)\,f_i.
$$

  每个 $R(h_i) \in S^G$ 的次数严格小于 $d$，由归纳假设属于 $k[f_1, \dots, f_m]$，故 $f \in k[f_1, \dots, f_m]$。对一般有限生成代数 $A$，由作用的有理性可取包含一组有限生成元的有限维 $G$-不变子空间 $W$，得 $G$-等变满同态 $\pi \colon \operatorname{Sym}(W) \twoheadrightarrow A$。因取 $G$-不变量是正合函子（线性约化性），$\pi(\operatorname{Sym}(W)^G) = A^G$，故 $A^G$ 是有限生成代数 $\operatorname{Sym}(W)^G$ 的商，亦有限生成。 $\blacksquare$

若 $G$ 不约化，结论可能失效：Nagata 构造了幺幂群 ${\mathbb{G}_a}^r$ 在多项式环上的线性作用使其不变量环不是有限生成的（Hilbert 第 14 问题的反例）。在有限群情形，不变量环的 Hilbert 级数与多项式结构由以下两条经典结果刻画。

> [!IMPORTANT] 命题 15.16（Molien 公式与 Chevalley–Shephard–Todd 定理）
> 设 $\operatorname{char} k = 0$，$G \le \mathrm{GL}(V)$ 为有限群（$\dim V = n$）。
>
> 1. （**Molien 公式**，Molien's formula）$k[V]^G$ 的 Hilbert 级数为
>
> $$
> \begin{aligned}
>         H_{k[V]^G}(t) &= \sum_{d \ge 0} \dim_k(k[V]^G_d)\,t^d \\
>         &= \frac{1}{|G|} \sum_{g \in G} \frac{1}{\det(I - t\,g)}.
>       \end{aligned}
> $$
> 2. （**Chevalley–Shephard–Todd 定理**，陈述）$k[V]^G$ 同构于多项式环当且仅当 $G$ 由**伪反射**（pseudoreflections，即 $\operatorname{rank}(g - I) = 1$ 的有限阶变换）生成。

**(1) 的证明.** 对每个 $d \ge 0$，$R|_{S_d} = \frac1{|G|}\sum_{g \in G} g|_{S_d}$ 是到 $S_d^G$ 的幂等投影，故 $\dim S_d^G = \operatorname{tr}(R|_{S_d}) = \frac1{|G|}\sum_{g \in G} \operatorname{tr}(g|_{\operatorname{Sym}^d V^*})$。设 $g$ 在 $V^*$ 上的特征值为 $\lambda_1, \dots, \lambda_n$（与 $g^{-1}$ 在 $V$ 上的特征值相同），则 $\sum_{d \ge 0} \operatorname{tr}(g|_{\operatorname{Sym}^d V^*})t^d = \prod_{i=1}^n (1 - \lambda_i t)^{-1} = \det(I - tg^{-1})^{-1}$。对 $g \in G$ 求平均，因 $g$ 与 $g^{-1}$ 同跑遍 $G$，以 $g$ 代 $g^{-1}$ 即得。 $\blacksquare$

例如对称群 $S_n$ 由对换生成，$k[x_1, \dots, x_n]^{S_n} = k[e_1, \dots, e_n]$；一般有限 Coxeter 群与 Weyl 群（第 13.3 节）皆由反射生成，故其不变量环是多项式环，基本不变量的次数 $d_1, \dots, d_r$ 满足 $\prod d_i = |W|$ 与 $\sum(d_i - 1) = |\Phi^+|$。

从几何角度看，若约化群 $G$ 作用于仿射簇 $X = \operatorname{Spec} A$，定理 15.15 给出有限型仿射簇 $X/\!\!/G \coloneqq \operatorname{Spec} A^G$，称为**仿射 GIT 商**（affine GIT quotient）。Reynolds 算子分离互不相交的闭 $G$-不变子集，故 $X/\!\!/G$ 的闭点恰好一一对应于 $X$ 中的**闭 $G$-轨道**（而非全体轨道：若一条轨道的闭包含另一条轨道，则在 $X/\!\!/G$ 中合并为同一点）。为构造射影簇的商（如第 12.3 节中的模空间），Mumford 发展了**几何不变量理论**（Geometric Invariant Theory，GIT）。

> [!NOTE] 定义 15.17（半稳定点、稳定点与射影 GIT 商）
> 设约化群 $G$ 作用于射影簇 $X$，并配有**$G$-线性化丰沛线丛**（$G$-linearized ample line bundle）$L$，使得分次截面环 $R(X, L) \coloneqq \bigoplus_{d \ge 0} H^0(X, L^{\otimes d})$ 带有有理 $G$-作用。
>
> 1. 点 $x \in X$ 称为**半稳定**（semistable，记作 $x \in X^{\mathrm{ss}}$），若存在 $d \ge 1$ 与 $G$-不变截面 $s \in H^0(X, L^{\otimes d})^G$ 使 $s(x) \neq 0$；
> 2. 点 $x \in X$ 称为**稳定**（stable，记作 $x \in X^{\mathrm{s}}$），若 $x \in X^{\mathrm{ss}}$，稳定子群 $G_x$ 有限，且轨道 $G \cdot x$ 在 $X^{\mathrm{ss}}$ 中闭；
> 3. 射影 **GIT 商**（GIT quotient）定义为 $X/\!\!/_{\!L}\,G \coloneqq \operatorname{Proj} R(X, L)^G$（由定理 15.15 为射影簇），连同好范畴商态射 $\pi \colon X^{\mathrm{ss}} \to X/\!\!/_{\!L}\,G$，其在稳定开集 $X^{\mathrm{s}}$ 上的限制是几何商（每条纤维恰为单条 $G$-轨道）。

实际判定稳定性的核心工具是将 $G$-作用限制到一切单参数子群 $\lambda \colon {\mathbb{G}_m} \to G$（余特征标）。

> [!IMPORTANT] 定理 15.18（Hilbert–Mumford 数值判据，陈述）
> 设 $X \subseteq {\mathbb{P}}(V)$ 为闭 $G$-不变子簇，$L = {\mathcal{O}}_X(1)$ 带有来自线性表示 $G \to \mathrm{GL}(V)$ 的线性化。对 $x \in X$ 任取仿射锥代表元 $\tilde x \in V \setminus \{0\}$；对单参数子群 $\lambda \colon {\mathbb{G}_m} \to G$，将 $\tilde x$ 按 $\lambda({\mathbb{G}_m})$-权分解为 $\tilde x = \sum_{m \in {\mathbb{Z}}} \tilde x_m$（$\lambda(t)\tilde x_m = t^m \tilde x_m$），令 $\mu^L(x, \lambda) \coloneqq -\min\{m \in {\mathbb{Z}} : \tilde x_m \neq 0\}$（等价于 ${\mathbb{G}_m}$ 在极限点 $x_0 = \lim_{t \to 0}\lambda(t)\cdot x$ 处纤维 $L_{x_0}$ 上的权）。则
>
> $$
> \begin{aligned}
>       x \in X^{\mathrm{ss}} &\iff \mu^L(x, \lambda) \ge 0 \quad (\forall \lambda), \\
>       x \in X^{\mathrm{s}} &\iff \mu^L(x, \lambda) > 0 \quad (\forall \lambda \neq 1).
>     \end{aligned}
> $$

例如，令 $G = \mathrm{SL}_2$ 对角作用于 $X = ({\mathbb{P}}^1)^n$ 并取对称线性化 $L = {\mathcal{O}}(1, \dots, 1)$，由定理 15.18 立即可算出：$n$ 个点 $(p_1, \dots, p_n)$ 半稳定（分别地，稳定）当且仅当重合于同一点的个数不超过 $n/2$（分别地，严格小于 $n/2$）。当 $n = 4$ 时，GIT 商 $({\mathbb{P}}^1)^4/\!\!/\mathrm{SL}_2 \cong {\mathbb{P}}^1$ 由交比参数化，三个半稳定但不稳定的边界点恰对应两两重合的构形。GIT 商因此为第 12.3 节中的商叠 $[X/G]$ 提供了射影概形逼近。

## 15.2 Hopf 代数

本节 $k$ 为域，$\otimes=\otimes_k$，$\tau(a\otimes b)=b\otimes a$ 为对换。第 15.1 节的坐标环是交换的 Hopf 代数；这里去掉交换性，使群代数、包络代数与量子群纳入同一框架。

### 15.2.1 余代数、双代数与对极

> [!NOTE] 定义 15.19（余代数、双代数与 Hopf 代数）
> $k$-**余代数**（coalgebra）是向量空间 $C$ 连同线性映射 $\Delta\colon C\to C\otimes C$（余乘法）与 $\varepsilon\colon C\to k$（余单位），满足 (15.1) 前两行的余结合律与余单位律。采用 Sweedler 记号 $\Delta(c)=\sum c_{(1)}\otimes c_{(2)}$，由余结合律可无歧义地写 $\sum c_{(1)}\otimes c_{(2)}\otimes c_{(3)}$。若 $\tau\Delta=\Delta$，称 $C$ **余交换**（cocommutative）。**双代数**（bialgebra）是同时为结合代数 $(H,m,\eta)$ 与余代数 $(H,\Delta,\varepsilon)$ 的空间，且 $\Delta,\varepsilon$ 是代数同态。对余代数 $C$ 与代数 $A$，$\operatorname{Hom}_k(C,A)$ 在**卷积**（convolution）$f*g=m_A(f\otimes g)\Delta_C$ 下是以 $\eta_A\varepsilon_C$ 为单位的结合代数（结合律来自余结合律，单位律来自余单位律）。双代数 $H$ 称为 **Hopf 代数**（Hopf algebra），若 $\mathrm{id}_H$ 在卷积代数 $\operatorname{End}_k(H)$ 中可逆；其逆 $S$ 称为**对极**（antipode），即
>
> $$
> \textstyle\sum S(x_{(1)})x_{(2)}=\varepsilon(x)1=\sum x_{(1)}S(x_{(2)}).
> $$
>
>   记作 $(H,m,\eta,\Delta,\varepsilon,S)$。满足 $\Delta g=g\otimes g$、$\varepsilon(g)=1$ 的 $g$ 称为**类群元**（grouplike element），满足 $\Delta x=x\otimes1+1\otimes x$ 的 $x$ 称为**本原元**（primitive element）。

由于逆元在幺半群中唯一，对极由双代数结构唯一决定。$\Delta$ 与 $\varepsilon$ 是代数同态，等价于 $m$ 与 $\eta$ 是余代数同态，故定义关于代数与余代数是对称的。

> [!IMPORTANT] 定理 15.20（对极的性质）
> 设 $H$ 为 Hopf 代数。(1) $S$ 是代数反同态：$S(xy)=S(y)S(x)$，$S(1)=1$。(2) $S$ 是余代数反同态：$\Delta\circ S=(S\otimes S)\circ\tau\circ\Delta$，$\varepsilon\circ S=\varepsilon$。(3) 若 $H$ 交换或余交换，则 $S^2=\mathrm{id}$。

**证明.** (1) $H\otimes H$ 以 $\Delta(x\otimes y)=\sum(x_{(1)}\otimes y_{(1)})\otimes(x_{(2)}\otimes y_{(2)})$ 为余代数。在卷积代数 $\operatorname{Hom}_k(H\otimes H,H)$ 中考虑 $\mu(x\otimes y)=xy$、$\nu(x\otimes y)=S(xy)$、$\rho(x\otimes y)=S(y)S(x)$。由 $\Delta$ 保乘法，$(\nu*\mu)(x\otimes y)=\sum S((xy)_{(1)})(xy)_{(2)}=\varepsilon(xy)1$；又
  
$$
(\mu*\rho)(x\otimes y)=\textstyle\sum x_{(1)}y_{(1)}S(y_{(2)})S(x_{(2)})=\sum x_{(1)}\varepsilon(y)S(x_{(2)})=\varepsilon(x)\varepsilon(y)1 .
$$

  于是 $\nu$ 是 $\mu$ 的左逆，$\rho$ 是 $\mu$ 的右逆，由结合律 $\nu=\nu*(\mu*\rho)=(\nu*\mu)*\rho=\rho$。由 $\sum S(1_{(1)})1_{(2)}=S(1)=\varepsilon(1)=1$ 得 $S(1)=1$。

  (2) 在 $\operatorname{Hom}_k(H,H\otimes H)$ 中，$\bigl(\Delta*(\Delta\circ S)\bigr)(x)=\sum\Delta(x_{(1)})\Delta(S(x_{(2)}))=\Delta(\varepsilon(x)1)=\varepsilon(x)1\otimes1$；令 $\rho'=(S\otimes S)\tau\Delta$，用四重 Sweedler 记号
  
$$
(\rho'*\Delta)(x)=\textstyle\sum S(x_{(2)})x_{(3)}\otimes S(x_{(1)})x_{(4)}=\sum1\otimes S(x_{(1)})x_{(2)}=\varepsilon(x)1\otimes1 .
$$

  故 $\Delta\circ S$ 与 $\rho'$ 分别是 $\Delta$ 的右逆与左逆，二者相等。对 $\sum x_{(1)}S(x_{(2)})=\varepsilon(x)1$ 两边作用 $\varepsilon$ 得 $\varepsilon(S(x))=\varepsilon(x)$。

  (3) 由 (1)，$\sum S(x_{(1)})S^2(x_{(2)})=S\bigl(\sum S(x_{(2)})x_{(1)}\bigr)$。若 $H$ 交换，括号内等于 $\sum x_{(1)}S(x_{(2)})=\varepsilon(x)1$；若 $H$ 余交换，可把 $x_{(1)},x_{(2)}$ 对调，括号内等于 $\sum S(x_{(1)})x_{(2)}=\varepsilon(x)1$。两种情形都有 $S*S^2=\eta\varepsilon$，即 $S^2$ 是 $S$ 的右逆；而 $\mathrm{id}$ 是 $S$ 的逆，故 $S^2=\mathrm{id}$。 $\blacksquare$

### 15.2.2 群代数、函数代数、包络代数与 Sweedler 代数

#### 例 15.21（基本的 Hopf 代数）

  (1) 群 $G$ 的群代数 $k[G]$：每个 $g\in G$ 是类群元，$S(g)=g^{-1}$；它余交换，且交换当且仅当 $G$ 交换。若 $G$ 只是幺半群，$k[G]$ 仍是双代数。(2) 有限群 $G$ 上的函数代数 $k^G$：$\Delta(f)(x,y)=f(xy)$，即 $\Delta(\delta_g)=\sum_{xy=g}\delta_x\otimes\delta_y$，$\varepsilon(f)=f(e)$，$S(f)(x)=f(x^{-1})$；它是常值群概形的坐标环，交换，且余交换当且仅当 $G$ 交换。(3) 李代数 ${\mathfrak{g}}$ 的泛包络代数 $U({\mathfrak{g}})$：${\mathfrak{g}}$ 中元素是本原元，$S(x)=-x$，由泛性质延拓（第 14.2 节）；它余交换，交换当且仅当 ${\mathfrak{g}}$ 交换。(4) 仿射群概形的坐标环 ${\mathcal{O}}(G)$（命题 15.3）：交换，余交换当且仅当 $G$ 交换。

#### 例 15.22（Sweedler 四维 Hopf 代数）

  设 $\operatorname{char} k\neq2$。**Sweedler 代数** $H_4$ 由 $g,x$ 生成，关系为 $g^2=1$、$x^2=0$、$xg=-gx$，以 $1,g,x,gx$ 为基；余乘法与余单位为
  
$$
\Delta g=g\otimes g,\quad \Delta x=x\otimes1+g\otimes x,\quad \varepsilon(g)=1,\quad\varepsilon(x)=0 .
$$

  $\Delta$ 保持定义关系：$\Delta(x)^2=x^2\otimes1+(xg+gx)\otimes x+g^2\otimes x^2=0$，$\Delta(x)\Delta(g)+\Delta(g)\Delta(x)=(xg+gx)\otimes g+g^2\otimes(xg+gx)=0$，$\Delta(g)^2=1\otimes1$。对极为 $S(g)=g$、$S(x)=-gx$，作为反同态它保持定义关系：$S(g)^2=1$，$S(x)^2=gxgx=-g^2x^2=0$，$S(g)S(x)+S(x)S(g)=-x-gxg=0$。对极恒等式在 $x$ 上成立：$\sum S(x_{(1)})x_{(2)}=S(x)+S(g)x=-gx+gx=0=\varepsilon(x)$，$\sum x_{(1)}S(x_{(2)})=x+gS(x)=x-x=0$；由于两侧对极恒等式的成立元素之集在乘法下封闭（用 $S$ 反同态、$\Delta$ 同态），在生成元上验证即可。再由反同态性，$S^2(x)=S(-gx)=-S(x)S(g)=gxg=-x$。故 $S^2\neq\mathrm{id}$，$S$ 的阶为 $4$；$H_4$ 既不交换也不余交换，与定理 15.20(3) 一致。

### 15.2.3 有限维对偶、余模与表示

> [!IMPORTANT] 命题 15.23（有限维 Hopf 代数的对偶）
> 若 $H$ 是有限维 Hopf 代数，则 $H^*=\operatorname{Hom}_k(H,k)$ 以 $\Delta^*$ 为乘法、$\varepsilon$ 为单位、$m^*$ 为余乘法、$\eta^*\colon f\mapsto f(1)$ 为余单位、$S^*$ 为对极，成为 Hopf 代数；$H^{**}\cong H$。

**证明.** 有限维时 $(H\otimes H)^*\cong H^*\otimes H^*$，故 $m^*\colon H^*\to H^*\otimes H^*$ 有意义。定义 Hopf 代数的每个交换图在取转置后变为对偶结构的相应交换图：余结合律变为结合律，$\Delta$ 保乘法变为 $m^*$ 保乘法（这一条件关于 $m$ 与 $\Delta$ 对称），对极恒等式 $m(S\otimes\mathrm{id})\Delta=\eta\varepsilon$ 的转置是 $\Delta^*(S^*\otimes\mathrm{id})m^*=\varepsilon^*\eta^*$。 $\blacksquare$

例如 $k[G]^*\cong k^G$（$g$ 的对偶基为 $\delta_g$），这把群代数与函数代数的对偶关系精确化；Sweedler 代数 $H_4$ 同构于其对偶。

> [!NOTE] 定义 15.24（余模）
> 余代数 $C$ 上的（右）**余模**（comodule）是向量空间 $V$ 连同线性映射 $\rho\colon V\to V\otimes C$，满足 $(\rho\otimes\mathrm{id})\rho=(\mathrm{id}\otimes\Delta)\rho$ 与 $(\mathrm{id}\otimes\varepsilon)\rho=\mathrm{id}$。

> [!IMPORTANT] 定理 15.25（表示即余模）
> 设 $G$ 为仿射群概形，$A={\mathcal{O}}(G)$，$V$ 为有限维 $k$-向量空间，基为 $e_1,\dots,e_d$。$G$ 在 $V$ 上的表示（即同态 $r\colon G\to\mathrm{GL}_V$，对每个 $R$ 给出 $G(R)$ 在 $V\otimes R$ 上的 $R$-线性作用，且关于 $R$ 自然）与 $A$-余模结构 $\rho\colon V\to V\otimes A$ 一一对应：$\rho(e_j)=\sum_ie_i\otimes a_{ij}$，$r(g)=(a_{ij}(g))$，其中 $a_{ij}(g)=g(a_{ij})$。

**证明.** 由米田引理，自然变换 $G\to\mathrm{GL}_V\subseteq M_d$ 由泛元素 $\mathrm{id}_A\in G(A)$ 的像 $(a_{ij})\in\mathrm{GL}_d(A)$ 决定，且 $r(g)=(g(a_{ij}))$。$r$ 保乘法即 $a_{ij}(g_1g_2)=\sum_la_{il}(g_1)a_{lj}(g_2)$ 对一切 $R$ 与 $g_1,g_2\in G(R)$ 成立；由命题 15.3，$a_{ij}(g_1g_2)=(\Delta a_{ij})(g_1,g_2)$，再取泛元素 $(\iota_1,\iota_2)$，此条件等价于 $\Delta(a_{ij})=\sum_la_{il}\otimes a_{lj}$，即余结合律对 $\rho$ 成立。$r(e)=I$ 等价于 $\varepsilon(a_{ij})=\delta_{ij}$，即余单位律。可逆性自动成立：$(S(a_{ij}))$ 是 $(a_{ij})$ 的逆。 $\blacksquare$

由此，${\mathcal{O}}(G)$ 的任一有限维子余模（它们穷尽 ${\mathcal{O}}(G)$）给出表示；若 ${\mathcal{O}}(G)$ 由某个有限维子余模 $V$ 生成，则对应的 $G\to\mathrm{GL}_V$ 是闭嵌入，故每个仿射代数群是某个 $\mathrm{GL}_n$ 的闭子群。对有限维 Hopf 代数 $H$，右 $H$-余模与左 $H^*$-模是一回事：$f\cdot v=\sum v_i\,f(h_i)$，其中 $\rho(v)=\sum v_i\otimes h_i$。

#### 例 15.26（${\mathbb{G}_m}$ 的表示是分次向量空间）

  设 $\rho\colon V\to V\otimes k[T,T^{-1}]$ 为余模，写 $\rho(v)=\sum_nv_n\otimes T^n$。余结合律 $\sum_n\rho(v_n)\otimes T^n=\sum_nv_n\otimes T^n\otimes T^n$ 给出 $\rho(v_n)=v_n\otimes T^n$，余单位律给出 $v=\sum_nv_n$。于是 $V=\bigoplus_{n\in{\mathbb{Z}}}V_n$，$V_n=\{v\mid\rho(v)=v\otimes T^n\}$，$t\in{\mathbb{G}_m}(R)$ 在 $V_n\otimes R$ 上作用为乘以 $t^n$；反之每个 ${\mathbb{Z}}$-分次给出余模。例如 ${\mathbb{G}_m}$ 以 $t\cdot f(x)=f(tx)$ 作用于 $k[x_1,\dots,x_n]$，对应按次数的分次。对 ${\mathbb{G}_m}^r$，表示就是 ${\mathbb{Z}}^r$-分次，即“权空间分解”。

### 15.2.4 模范畴的幺半结构与 Tannaka 重构

> [!IMPORTANT] 命题 15.27（表示范畴的幺半结构）
> 设 $H$ 为双代数。对左 $H$-模 $V,W$，令 $x\cdot(v\otimes w)=\sum x_{(1)}v\otimes x_{(2)}w$，单位对象为以 $\varepsilon$ 作用的 $k$，结合同构取向量空间的通常同构；则 $H$-模范畴成为幺半范畴（卷一第 12 章），遗忘函子是严格幺半函子。若 $H$ 是 Hopf 代数，则有限维 $V$ 的对偶空间以 $(x\cdot f)(v)=f(S(x)v)$ 成为 $H$-模，且求值 $V^*\otimes V\to k$ 与余求值 $k\to V\otimes V^*$ 是模同态，从而每个有限维模都有对偶；若 $S$ 可逆（例如 $H$ 有限维，或下文的 $U_q({\mathfrak{sl}}_2)$），另一侧的对偶用 $S^{-1}$ 同样定义，有限维模范畴是刚性的。若 $H$ 余交换，对换 $\tau\colon V\otimes W\to W\otimes V$ 是模同构，范畴是对称幺半的。

**证明.** $\Delta$ 是代数同态保证 $V\otimes W$ 是模；余结合律保证 $(u\otimes v)\otimes w\mapsto u\otimes(v\otimes w)$ 是模同态；余单位律保证 $k\otimes V\cong V$ 是模同态。求值映射：$\sum(x_{(1)}f)(x_{(2)}v)=\sum f(S(x_{(1)})x_{(2)}v)=\varepsilon(x)f(v)$，余求值同理用另一侧的对极恒等式。余交换时 $\tau(x\cdot(v\otimes w))=\sum x_{(2)}w\otimes x_{(1)}v=x\cdot\tau(v\otimes w)$。 $\blacksquare$

对 $k[G]$ 这给出群表示的对角张量积；对 $U({\mathfrak{g}})$ 给出 $x(v\otimes w)=xv\otimes w+v\otimes xw$（第 14.2 节）；对 $k^G$，模就是 $G$-分次向量空间，张量积的次数相乘。

> [!IMPORTANT] 定理 15.28（Tannaka 重构）
> (1) 设 $A$ 为 $k$-代数，$F\colon A\text{-}{\mathbf{Mod}}\to{\mathbf{Vect}}_k$ 为遗忘函子。则 $a\mapsto(v\mapsto av)_V$ 是代数同构 $A\cong\operatorname{End}(F)$。(2) 若 $H$ 是双代数，则 $\Delta(a)\in H\otimes H$ 等于 $a$ 在张量积模 $H\otimes H$ 上作用于 $1\otimes1$ 所得，$\varepsilon(a)\in k$ 等于 $a$ 在单位对象 $\mathbf{1}=k$ 上作用于 $1$ 所得，因而余乘法与余单位均由模范畴的幺半结构连同幺半遗忘函子唯一决定；若 $H$ 进一步是 Hopf 代数，其对极 $S$ 作为 $\mathrm{id}_H$ 的卷积逆已由双代数结构唯一确定，且当 $H$ 有限维时，对极亦可直接由对偶模 $H^*$ 上的作用读取。(3) 设 $G$ 为域 $k$ 上的仿射群概形，$\omega\colon{\mathbf{Rep}}(G)\to{\mathbf{Vect}}_k$ 为有限维表示范畴上的遗忘函子。则对每个 $R$，$G(R)$ 同构于满足 $\lambda_{V\otimes W}=\lambda_V\otimes\lambda_W$、$\lambda_{\mathbf1}=\mathrm{id}$ 的自然自同构族 $(\lambda_V\in\operatorname{Aut}_R(V\otimes R))_V$ 之群。

**证明要点.** (1) 给定自然变换 $\theta\colon F\to F$，令 $a=\theta_A(1)$。对模 $V$ 与 $v\in V$，$f_v\colon A\to V$，$b\mapsto bv$ 是模同态，自然性给出 $\theta_V(v)=\theta_V(f_v(1))=f_v(\theta_A(1))=av$；故 $\theta$ 由 $a$ 决定，$a\mapsto\theta$ 是同构（取 $V=A$、$v=1$ 知其为单射）。(2) 在以 $\Delta$ 赋予模结构的 $H\otimes H$ 中，$a\cdot(1\otimes1)=\sum a_{(1)}\otimes a_{(2)}=\Delta(a)$；在单位对象 $\mathbf{1}=k$ 上，$a\cdot 1=\varepsilon(a)$。当 $H$ 为 Hopf 代数时，对极的唯一性已由第 15.2 节前文的卷积逆给出；若 $H$ 有限维，则 $H$ 本身有对偶模 $H^*$，对一切 $f\in H^*$ 满足 $(a\cdot f)(1)=f(S(a))$，由此亦直接确定 $S(a)$。(3) 证明从略：对 $R$-点，每个 $g\in G(R)$ 给出这样的族；反之，把族应用于 ${\mathcal{O}}(G)$ 的有限维子余模，张量相容性迫使它在 ${\mathcal{O}}(G)$ 上诱导代数同态 ${\mathcal{O}}(G)\to R$。在特征 $0$ 的代数闭域上，Deligne 进一步给出了内在刻画：满足 $\operatorname{End}(\mathbf1)=k$ 的 $k$-线性刚性对称幺半阿贝尔范畴，若每个对象的维数都是非负整数，则它等价于某个 ${\mathbf{Rep}}(G)$（中性 Tannaka 范畴）；关键困难是在没有给定纤维函子时构造它。 $\blacksquare$

> [!WARNING] 只看表示环不能重构群；$S^2\neq\mathrm{id}$ 的后果
> (1) 二面体群 $D_4$ 与四元数群 $Q_8$ 都有四个一维表示与一个二维不可约表示 $\rho$，且 $\rho\otimes\rho$ 都分解为四个一维表示之和、$\chi\otimes\rho\cong\rho$：二者的特征标表与 Grothendieck 环同构，但 $D_4\not\cong Q_8$。由定理 15.28(3)，二者的表示范畴连同遗忘函子不可能作为幺半范畴等价。重构所需的数据是整个张量结构（包括结合约束与纤维函子），而不只是张量积的分解规则。(2) 对 $S^2\neq\mathrm{id}$ 的 Hopf 代数，向量空间的典范同构 $V\to V^{**}$ 一般不是模同态：在 $V^{**}$ 上 $x$ 的作用对应 $S^2(x)$ 的作用。对 Sweedler 代数与第 15.3.3 小节的 $U_q({\mathfrak{sl}}_2)$，$S^2$ 分别是 $g$ 与 $K$ 的共轭，用 $v\mapsto gv$ 或 $v\mapsto Kv$ 修正后才得到模同构；在群代数与包络代数中 $S^2=\mathrm{id}$，这一修正不出现。

## 15.3 辫群、Hecke 代数与量子群

### 15.3.1 辫群与 Iwahori–Hecke 代数

> [!NOTE] 定义 15.29（辫群）
> $n$ 股**辫群**（braid group）$B_n$ 是 ${\mathbb{C}}$ 中 $n$ 元无序子集构成的构形空间的基本群；等价地，它是 ${\mathbb{C}}\times[0,1]$ 中连接 $\{1,\dots,n\}\times\{0\}$ 与 $\{1,\dots,n\}\times\{1\}$、关于高度单调的 $n$ 条不交道路在同痕下的类，乘法为上下拼接。$\sigma_i$ 表示第 $i$ 股与第 $i+1$ 股交叉一次（约定为正交叉）、其余各股不动的辫。

> [!IMPORTANT] 定理 15.30（Artin 展示）
> $B_n$ 有群展示（第 2.3 节）
>
> $$
> B_n=\Bigl\langle\sigma_1,\dots,\sigma_{n-1}\Bigm|
>     \begin{aligned}
>       &\sigma_i\sigma_{i+1}\sigma_i=\sigma_{i+1}\sigma_i\sigma_{i+1},\\
>       &\sigma_i\sigma_j=\sigma_j\sigma_i\ (|i-j|\ge2)
>     \end{aligned}\Bigr\rangle .
> $$

**证明要点.** 证明从略。关系在几何辫中成立是直接的；困难在于证明它们足以推出一切关系。标准路线是考虑纯辫群 $P_n$（有序构形空间的基本群）：忘掉最后一点得到纤维化，纤维是去掉 $n-1$ 个点的平面，从而 $P_n\cong F_{n-1}\rtimes P_{n-1}$，归纳得到 $P_n$ 的展示，再经 $1\to P_n\to B_n\to S_n\to1$ 得到 $B_n$ 的展示。 $\blacksquare$

> [!IMPORTANT] 命题 15.31（辫群与对称群）
> 设 $n\ge2$。(1) $\sigma_i\mapsto s_i$ 给出满同态 $B_n\to S_n$，且 $S_n\cong B_n/\langle\!\langle\sigma_1^2\rangle\!\rangle$。(2) 所有 $\sigma_i$ 互相共轭，$e(\sigma_i)=1$ 定义同态 $e\colon B_n\to{\mathbb{Z}}$（指数和），且 $B_n^{\mathrm{ab}}\cong{\mathbb{Z}}$。特别地 $\sigma_i$ 的阶无限，$B_n\to S_n$ 不是同构。

**证明.** (2) $\sigma_i\sigma_{i+1}\sigma_i=\sigma_{i+1}\sigma_i\sigma_{i+1}$ 改写为 $(\sigma_i\sigma_{i+1})\sigma_i(\sigma_i\sigma_{i+1})^{-1}=\sigma_{i+1}$，故诸 $\sigma_i$ 共轭，$B_n^{\mathrm{ab}}$ 由 $\sigma_1$ 的像生成。两类关系两边的指数和相同，故 $e$ 良定义且 $e(\sigma_1)=1$，$B_n^{\mathrm{ab}}$ 是无限循环群。(1) $S_n$ 的 Coxeter 展示（第 13.3 节）恰是 $B_n$ 的展示添加 $s_i^2=1$；由 (2) 中的共轭性，$\sigma_1^2$ 的正规闭包含所有 $\sigma_i^2$。 $\blacksquare$

$B_n$ 是 $A_{n-1}$ 型的 **Artin 群**：对任意 Coxeter 系（第 13.3 节），只保留辫关系、去掉 $s^2=1$ 就得到相应的 Artin 群。Matsumoto 定理（第 13.3 节中由交换条件推出的结论）断言同一元素 $w\in W$ 的任意两个既约表达式可以只用辫关系互相转化，这是下述构造良定义的依据。

> [!NOTE] 定义 15.32（Iwahori–Hecke 代数）
> 设 $A$ 为交换环，$q\in A$。**Iwahori–Hecke 代数** $H_q(S_n)$ 是由 $T_1,\dots,T_{n-1}$ 生成的 $A$-代数，定义关系为辫关系 $T_iT_{i+1}T_i=T_{i+1}T_iT_{i+1}$、$T_iT_j=T_jT_i$（$|i-j|\ge2$）与二次关系
>
> $$
> (T_i-q)(T_i+1)=0,\quad\text{即}\quad T_i^2=(q-1)T_i+q .
> $$
>
>   通用情形取 $A={\mathbb{Z}}[q]$。

$q=1$ 时二次关系变为 $T_i^2=1$，$H_1(S_n)=A[S_n]$。若 $q\in A^\times$，则 $T_i^{-1}=q^{-1}T_i-(1-q^{-1})$，于是 $\sigma_i\mapsto T_i$ 给出 $B_n\to H_q(S_n)^\times$，$H_q(S_n)$ 是 $A[B_n]$ 模去二次关系所得的商。

> [!IMPORTANT] 定理 15.33（标准基）
> (1) 若 $s_{i_1}\cdots s_{i_r}$ 是 $w\in S_n$ 的既约表达式，则 $T_w\coloneqq T_{i_1}\cdots T_{i_r}$ 与表达式的选取无关。(2) 对 $s=s_i$：若 $\ell(sw)>\ell(w)$，则 $T_sT_w=T_{sw}$；若 $\ell(sw)<\ell(w)$，则 $T_sT_w=(q-1)T_w+qT_{sw}$。(3) $\{T_w\}_{w\in S_n}$ 张成 $H_q(S_n)$；事实上它是自由 $A$-基（推论 15.36）。

**证明.** (1) 由 Matsumoto 定理，两个既约表达式可经辫关系互相转化，而辫关系在诸 $T_i$ 之间成立。(2) 若 $\ell(sw)=\ell(w)+1$，则 $s$ 接上 $w$ 的既约表达式是 $sw$ 的既约表达式，由 (1) 得 $T_sT_w=T_{sw}$。若 $\ell(sw)=\ell(w)-1$，令 $w'=sw$，则 $\ell(sw')=\ell(w')+1$，由前一情形 $T_w=T_sT_{w'}$，于是 $T_sT_w=T_s^2T_{w'}=((q-1)T_s+q)T_{w'}=(q-1)T_w+qT_{sw}$。(3) 由 (2)，$\sum_wA\,T_w$ 对左乘诸 $T_i$ 封闭且含 $T_e=1$，故等于 $H_q(S_n)$。 $\blacksquare$

### 15.3.2 Hecke 代数作为 $B$-双不变算子代数

设 $G=\mathrm{GL}_n({\mathbb{F}}_q)$，$B$ 为上三角子群，$X=G/B$ 为 ${\mathbb{F}}_q^n$ 中完全旗的集合。由第 3.2 节，$\operatorname{Ind}_B^G\mathbf1\cong{\mathbb{C}}[X]$ 是置换表示。对有限 $G$-集 $X$，线性映射 ${\mathbb{C}}[X]\to{\mathbb{C}}[X]$ 与矩阵 $K(x,y)$（$[y]\mapsto\sum_xK(x,y)[x]$）一一对应，它 $G$-等变当且仅当 $K(gx,gy)=K(x,y)$，复合对应矩阵乘法。因此 $\operatorname{End}_G({\mathbb{C}}[X])$ 以 $X\times X$ 上 $G$-轨道的示性函数为基。对 $X=G/B$，$(xB,yB)\mapsto Bx^{-1}yB$ 把轨道与 $B\backslash G/B$ 等同，由定理 15.10 它们以 $S_n$ 为指标。称 $\mathrm{pos}(xB,yB)=w$（两旗的**相对位置**，relative position）若 $x^{-1}y\in B\dot wB$，并令 $\mathcal T_w\in\operatorname{End}_G({\mathbb{C}}[X])$ 为以 $\mathrm{pos}=w$ 的示性函数为矩阵的算子。

> [!IMPORTANT] 引理 15.34（两条乘法规则）
> 设 $s=s_i$。(1) $\#\{F'\mid\mathrm{pos}(F,F')=w\}=q^{\ell(w)}$。(2) 若 $\ell(ws)=\ell(w)+1$，则 $B\dot wB\cdot B\dot sB=B\dot w\dot sB$，且 $\mathcal T_w\mathcal T_s=\mathcal T_{ws}$。(3) $\mathcal T_s^2=q\,\mathcal T_e+(q-1)\mathcal T_s$。

**证明.** (1) 若 $F=xB$，则所求旗为 $yB$，$y\in xB\dot wB$，个数为 $|B\dot wB|/|B|=q^{\ell(w)}$（命题 15.11）。

  (2) 令 $U_\alpha=\{I+cE_{i,i+1}\}$，$B'=\{b\in B\mid b_{i,i+1}=0\}$。$B'$ 是子群，$B=U_\alpha B'$（取 $c=b_{i,i+1}/b_{i+1,i+1}$ 使 $(I-cE_{i,i+1})b\in B'$），且 $\dot s^{-1}B'\dot s\subseteq B$（共轭只把第 $(i,i+1)$ 元移到 $(i+1,i)$ 处）。故 $B\dot sB=U_\alpha B'\dot sB=U_\alpha\dot sB$，从而
  
$$
B\dot wB\cdot B\dot sB=B(\dot wU_\alpha\dot w^{-1})\dot w\dot sB .
$$

  $\dot wU_\alpha\dot w^{-1}=\{I+cE_{w(i),w(i+1)}\}$；$\ell(ws_i)=\ell(w)+1$ 当且仅当 $w(i)<w(i+1)$，此时它含于 $B$，得 $B\dot wB\cdot B\dot sB=B\dot w\dot sB$。于是 $(\mathcal T_w\mathcal T_s)(F,F'')=\#\{F'\mid\mathrm{pos}(F,F')=w,\ \mathrm{pos}(F',F'')=s\}$ 只在 $\mathrm{pos}(F,F'')=ws$ 时非零，并由 $G$-不变性在该轨道上取常值 $c$。固定 $F$ 对 $F''$ 求和：左边为 $q^{\ell(w)}\cdot q$（由 (1)），右边为 $c\cdot q^{\ell(w)+1}$，故 $c=1$。

  (3) 令 $P_s$ 为在第 $i,i+1$ 行列处有一个 $2\times2$ 对角块的分块上三角群。它含 $B$ 与 $\dot s$，$|P_s|=|\mathrm{GL}_2({\mathbb{F}}_q)|(q-1)^{n-2}q^{\binom n2-1}=(q+1)|B|=|B|+|B\dot sB|$，故 $P_s=B\sqcup B\dot sB$，$|P_s/B|=q+1$。设 $F=xB$。$\mathrm{pos}(F,F')=s$ 当且仅当 $F'\in xP_s/B$ 且 $F'\neq F$；此时 $\mathrm{pos}(F',F'')=s$ 当且仅当 $F''\in xP_s/B$ 且 $F''\neq F'$。所以 $(\mathcal T_s^2)(F,F'')$ 在 $F''\notin xP_s/B$ 时为 $0$，在 $F''=F$ 时为 $q$，在 $\mathrm{pos}(F,F'')=s$ 时为 $q+1-2=q-1$。 $\blacksquare$

> [!IMPORTANT] 定理 15.35（Iwahori）
> 设 $q$ 为素数幂，$H_{{\mathbb{C}}}=H_q(S_n)\otimes_{{\mathbb{Z}}[q]}{\mathbb{C}}$（$q$ 取该数值）。则 $T_i\mapsto\mathcal T_{s_i}$ 给出代数同构 $H_{{\mathbb{C}}}\cong\operatorname{End}_G(\operatorname{Ind}_B^G\mathbf1)$，且 $T_w\mapsto\mathcal T_w$。

**证明.** 由引理 15.34(3)，$\mathcal T_{s}$ 满足二次关系。由引理 15.34(2)，对 $\ell(s_is_{i+1}s_i)=3$ 有 $\mathcal T_{s_i}\mathcal T_{s_{i+1}}\mathcal T_{s_i}=\mathcal T_{s_is_{i+1}}\mathcal T_{s_i}=\mathcal T_{s_is_{i+1}s_i}$，对另一侧同理得 $\mathcal T_{s_{i+1}s_is_{i+1}}$，二者相等；$|i-j|\ge2$ 时 $\mathcal T_{s_i}\mathcal T_{s_j}=\mathcal T_{s_is_j}=\mathcal T_{s_j}\mathcal T_{s_i}$。故得代数同态 $H_{{\mathbb{C}}}\to\operatorname{End}_G({\mathbb{C}}[X])$，且对既约表达式 $T_{i_1}\cdots T_{i_r}\mapsto\mathcal T_w$（逐次应用规则 (2)）。诸 $\mathcal T_w$ 的支集两两不交，构成 $\operatorname{End}_G({\mathbb{C}}[X])$ 的基，故同态是满射；由定理 15.33(3)，$\dim H_{{\mathbb{C}}}\le n!=\dim\operatorname{End}_G({\mathbb{C}}[X])$，故为同构。 $\blacksquare$

> [!IMPORTANT] 推论 15.36（通用 Hecke 代数是自由的）
> $\{T_w\}$ 是 $H_q(S_n)$ 在 ${\mathbb{Z}}[q]$ 上的自由基；对任意交换环 $A$ 与 $q\in A$，它也是 $H_q(S_n)_A$ 的自由 $A$-基。

**证明.** 若 $\sum_wc_w(q)T_w=0$（$c_w\in{\mathbb{Z}}[q]$），则对每个素数幂 $q_0$，在 $H_{{\mathbb{C}}}$ 中 $\sum_wc_w(q_0)T_w=0$；由定理 15.35，诸 $T_w$ 在 $H_{{\mathbb{C}}}$ 中线性无关，故 $c_w(q_0)=0$ 对无穷多个 $q_0$ 成立，$c_w=0$。由展示知 $H_q(S_n)_A\cong H_q(S_n)_{{\mathbb{Z}}[q]}\otimes_{{\mathbb{Z}}[q]}A$，自由模的基变换仍是自由的。 $\blacksquare$

于是 $H_q(S_n)$ 是 ${\mathbb{Z}}[S_n]$ 的一个“平坦形变”：$q=1$ 时回到群代数，$q$ 为素数幂时是 $\mathrm{GL}_n({\mathbb{F}}_q)$ 的 $B$-双不变算子代数。可以证明，对 $q\in{\mathbb{C}}^\times$，$H_q(S_n)\otimes{\mathbb{C}}$ 半单当且仅当 $\sum_{w}q^{\ell(w)}=\prod_{i=1}^n(1+q+\dots+q^{i-1})\neq0$，此时它作为代数同构于 ${\mathbb{C}}[S_n]$（证明从略），其不可约表示仍以 $n$ 的分拆为指标（第 3.3 节）。

> [!WARNING] 单位根处的退化与辫结构的非对称性
> (1) 由上述判据，$q$ 为阶在 $2$ 到 $n$ 之间的单位根时，半单性失效。最小的例子是 $n=2$、$q=-1$：$H_{-1}(S_2)={\mathbb{C}}[T]/(T+1)^2$ 含非零幂零元 $T+1$，不半单；障碍正是 $\sum_wq^{\ell(w)}=1+q$ 在 $q=-1$ 处为零。这与第 3.3 节中 $\operatorname{char} k$ 整除 $|G|$ 时 Maschke 定理失效的现象平行。(2) 辫群不是对称群：$\sigma_i^2\neq1$。在下文的辫幺半范畴中，双重辫 $c_{W,V}c_{V,W}$（单值化，monodromy）一般不是恒等映射，它偏离恒等的程度正是链环不变量能够区分 Hopf 链环与平凡链环的来源；若 $c_{W,V}c_{V,W}=\mathrm{id}$ 恒成立，则范畴是对称的，辫群作用经 $S_n$ 分解，所得“链环不变量”只依赖于分支数。

Iwahori–Hecke 代数在一般 Coxeter 群 $(W, S)$ 上同样存在，且除标准基 $\{T_w\}$ 外，还有一组编码 Schubert 簇奇点与 BGG 范畴 $\mathcal{O}$ 重数的典范基。在 $\mathcal{H} \coloneqq H_q(W) \otimes_{{\mathbb{Z}}[q]} {\mathbb{Z}}[q^{1/2}, q^{-1/2}]$ 上存在唯一的环对合 $h \mapsto \overline{h}$（**杆对合**，bar involution），满足 $\overline{q^{1/2}} = q^{-1/2}$ 与 $\overline{T_w} = (T_{w^{-1}})^{-1}$（对单反射即 $\overline{T_s} = T_s^{-1} = q^{-1}T_s - (1 - q^{-1})$）。记 $y \le w$ 为 $W$ 上的 **Bruhat 偏序**（$y$ 可由 $w$ 的某既约表达式删去若干因子得到）。

> [!IMPORTANT] 定理 15.37（Kazhdan–Lusztig 基与多项式）
> 对每个 $w \in W$，存在唯一的元素 $C'_w \in \mathcal{H}$ 满足：
>
> 1. （自对偶性）$\overline{C'_w} = C'_w$；
> 2. （三角与次数条件）
>
> $$
> C'_w = q^{-\ell(w)/2} \sum_{y \le w} P_{y, w}(q)\, T_y,
> $$
>
>     其中 $P_{w, w}(q) = 1$，且对一切 $y < w$，$P_{y, w}(q) \in {\mathbb{Z}}[q]$ 是次数不超过 $\frac12(\ell(w) - \ell(y) - 1)$ 的多项式。
>
>   元素族 $\{C'_w\}_{w \in W}$ 构成 $\mathcal{H}$ 的自由 ${\mathbb{Z}}[q^{1/2}, q^{-1/2}]$-基，称为 **Kazhdan–Lusztig 基**（Kazhdan–Lusztig basis）；多项式 $P_{y, w}(q)$ 称为 **Kazhdan–Lusztig 多项式**（Kazhdan–Lusztig polynomials）。

证明从略（由归纳地以 $C'_s = q^{-1/2}(T_s + 1)$ 左乘并扣除高次误差项构造存在性，唯一性来自次数界与自对偶性）。例如在 $S_3$ 中一切 $P_{y, w}(q) = 1$（反映 $\mathrm{GL}_3/B$ 的所有 Schubert 簇光滑），而在 $S_4$ 中首次出现非常数多项式 $P_{s_2, s_2 s_1 s_3 s_2}(q) = 1 + q$（对应 $\mathrm{GL}_4/B$ 中第一个奇异 Schubert 簇）。几何上，$P_{y, w}(q)$ 的系数是 Schubert 簇 $\overline{B\dot wB/B}$ 在点 $\dot y B$ 处交上同调的维数，故系数皆非负（对一般 Coxeter 群的非负性由 Elias–Williamson 经 Soergel 双模证明）；表示论上，Kazhdan–Lusztig 猜想断言第 14.2 节 BGG 范畴 $\mathcal{O}_0$ 中 Verma 模与单模的转换重数恰由 $P_{y, w}(1)$ 给出。

> **注 15.38（$D$-模、特征簇与 Riemann–Hilbert 对应）**：
  连接第 14.2 节 BGG 范畴 $\mathcal{O}$ 与上述 Schubert 簇几何的桥梁是 **$D$-模理论**（theory of $D$-modules）。设 $X$ 为 ${\mathbb{C}}$ 上 $n$ 维光滑代数簇，$\mathcal{D}_X$ 为 $X$ 上代数线性微分算子层（在 $X = {\mathbb{A}}^n$ 上，整体截面即第 14.2 节 Weyl 代数的 $n$ 元版本 $A_n = {\mathbb{C}}\langle x_1, \dots, x_n, \partial_1, \dots, \partial_n\rangle/([x_i, x_j] = 0,\ [\partial_i, \partial_j] = 0,\ [\partial_i, x_j] = \delta_{ij})$）。按微分阶数的滤过 $F_\bullet \mathcal{D}_X$ 的相伴分次层同构于余切丛上的函数层 $\operatorname{gr}^F \mathcal{D}_X \cong \pi_*{\mathcal{O}}_{T^*X}$。对凝聚 $\mathcal{D}_X$-模 $\mathcal{M}$ 取好滤过 $F_\bullet \mathcal{M}$，则 $\operatorname{gr}^F \mathcal{M}$ 在 $T^*X$ 中的支集与好滤过选取无关，称为 $\mathcal{M}$ 的**特征簇**（characteristic variety）$\operatorname{Ch}(\mathcal{M}) \subseteq T^*X$。由 Gabber 对合性定理，$\operatorname{Ch}(\mathcal{M})$ 在辛流形 $T^*X$ 中余迷向，特别地对非零 $\mathcal{M}$ 成立 **Bernstein 不等式** $\dim \operatorname{Ch}(\mathcal{M}) \ge \dim X = n$；达到极小维数 $\dim \operatorname{Ch}(\mathcal{M}) = n$ 者称为**完整 $D$-模**（holonomic $D$-module，对应解空间局部有限维的最大过定线性偏微分方程组）。Kashiwara–Mebkhout 的 **Riemann–Hilbert 对应**断言，de Rham 函子 $\mathrm{DR}$ 给出 $X$ 上正则完整 $\mathcal{D}_X$-模范畴到 $X^{\mathrm{an}}$ 上代数可构造的 ${\mathbb{C}}$-系数反常层范畴 $\mathrm{Perv}(X^{\mathrm{an}}, {\mathbb{C}})$（第 12.3 节）的等价（对偶地，解复形函子给出反等价）。在旗簇 $X = G/B$ 上，Beilinson–Bernstein 局部化将具有固定平凡中心特征标 $\chi_0$ 的 $U({\mathfrak{g}})$-模范畴等价于准凝聚 $\mathcal{D}_{G/B}$-模范畴；对一般的支配正则中心特征标 $\chi_\lambda$，相应的等价需采用 $G/B$ 上的扭曲微分算子层 $\mathcal{D}_\lambda$。注意第 14.2 节主块 $\mathcal{O}_0$ 是按广义中心特征标定义的，整体并不落入固定中心特征标子范畴，但其中全部 Verma 模 $M(w \cdot 0)$ 与单模 $L(w \cdot 0)$ 均具有严格的中心特征标 $\chi_0$，它们在局部化与 Riemann–Hilbert 对应下恰化为沿 Bruhat 胞腔构造的反常层与交上同调，由此证明了 Kazhdan–Lusztig 猜想。

### 15.3.3 量子包络代数 $U_q({\mathfrak{sl}}_2)$

本小节 $k$ 为特征 $0$ 的域，$q\in k^\times$ 且 $q^2\neq1$。量子数 $[n]_q=(q^n-q^{-n})/(q-q^{-1})$，$[n]_q!=[1]_q\cdots[n]_q$；在不致混淆时省略下标 $q$。

> [!NOTE] 定义 15.39（量子群 $U_q({\mathfrak{sl}}_2)$）
> $U_q({\mathfrak{sl}}_2)$ 是由 $E,F,K,K^{-1}$ 生成的 $k$-代数，定义关系为
>
> $$
> \begin{aligned}
>       &KK^{-1}=K^{-1}K=1,\quad KEK^{-1}=q^2E,\quad KFK^{-1}=q^{-2}F,\\
>       &EF-FE=\frac{K-K^{-1}}{q-q^{-1}} .
>     \end{aligned}
> $$

> [!IMPORTANT] 命题 15.40（Hopf 结构）
> 下列公式在 $U_q({\mathfrak{sl}}_2)$ 上定义 Hopf 代数结构：
>
> $$
> \begin{aligned}
> \Delta E&=E\otimes K+1\otimes E, & \Delta F&=F\otimes1+K^{-1}\otimes F, & \Delta K&=K\otimes K,\\
>     S(E)&=-EK^{-1}, & S(F)&=-KF, & S(K)&=K^{-1},
> \end{aligned}
> $$
>
>   $\varepsilon(E)=\varepsilon(F)=0$，$\varepsilon(K)=1$。并且 $S^2(u)=KuK^{-1}$，故 $S^2\neq\mathrm{id}$；$U_q({\mathfrak{sl}}_2)$ 既不交换也不余交换。

**证明.** 须验证 $\Delta$（作为代数同态）与 $S$（作为反同态）保持定义关系。$\Delta(K)\Delta(E)\Delta(K)^{-1}=KEK^{-1}\otimes K+1\otimes KEK^{-1}=q^2\Delta(E)$，$F$ 同理。由 $EK^{-1}=q^2K^{-1}E$ 与 $KF=q^{-2}FK$，
  
$$
[\Delta E,\Delta F]=[E,F]\otimes K+K^{-1}\otimes[E,F]+\bigl(EK^{-1}\otimes KF-K^{-1}E\otimes FK\bigr),
$$

  括号内为零，其余两项之和为 $\frac{(K-K^{-1})\otimes K+K^{-1}\otimes(K-K^{-1})}{q-q^{-1}}=\frac{K\otimes K-K^{-1}\otimes K^{-1}}{q-q^{-1}}=\Delta\frac{K-K^{-1}}{q-q^{-1}}$。对 $S$：$S(K)^{-1}S(E)S(K)=K(-EK^{-1})K^{-1}=-q^2EK^{-1}=q^2S(E)$，$F$ 的关系同理；$S(F)S(E)-S(E)S(F)=KFEK^{-1}-EF=FE-EF=S\bigl(\frac{K-K^{-1}}{q-q^{-1}}\bigr)$。对极恒等式在生成元上成立：$S(E)K+E=0$，$E\,S(K)+S(E)=0$，$S(F)+S(K^{-1})F=0$，$F+K^{-1}S(F)=0$；与例 15.22 相同的论证把它推广到全体元素。最后 $S^2(E)=S(-EK^{-1})=-KS(E)=KEK^{-1}$，$S^2(F)=-S(F)S(K)=KFK^{-1}$，$S^2(K)=K$；$S^2$ 与 $\operatorname{Ad}K$ 都是代数同态且在生成元上一致。 $\blacksquare$

形式地令 $q=e^{h/2}$、$K=e^{hH/2}$ 并令 $h\to0$，则 $\frac{K-K^{-1}}{q-q^{-1}}\to H$，定义关系退化为 ${\mathfrak{sl}}_2$ 的关系 $[H,E]=2E$、$[H,F]=-2F$、$[E,F]=H$，余乘法退化为本原余乘法：$U_q({\mathfrak{sl}}_2)$ 是 $U({\mathfrak{sl}}_2)$（第 14.2 节）的形变。

> [!IMPORTANT] 命题 15.41（有限维表示）
> 对 $n\ge0$，在以 $v_0,\dots,v_n$ 为基的空间 $V_n$ 上令（$v_{-1}=v_{n+1}=0$）
>
> $$
> Kv_j=q^{n-2j}v_j,\quad Fv_j=[j+1]v_{j+1},\quad Ev_j=[n-j+1]v_{j-1} .
> $$
>
>   这是 $U_q({\mathfrak{sl}}_2)$-模。若 $q$ 不是单位根，则 $V_n$ 不可约；若还设 $k$ 代数闭，则每个有限维不可约模同构于某个 $V_n\otimes\chi_\pm$（$\chi_\pm(K)=\pm1$，$\chi_\pm(E)=\chi_\pm(F)=0$），且有限维模完全可约。

**证明要点.** $K$ 的两条关系由权的移动 $q^{\pm2}$ 立得。$[E,F]v_j=([j+1][n-j]-[j][n-j+1])v_j$，而展开分子可得恒等式 $[j+1][n-j]-[j][n-j+1]=[n-2j]=\frac{q^{n-2j}-q^{2j-n}}{q-q^{-1}}$，正是 $\frac{K-K^{-1}}{q-q^{-1}}$ 在 $v_j$ 上的值。$q$ 非单位根时 $[m]\neq0$（$m\ge1$）且诸 $q^{n-2j}$ 两两不同，任一非零子模含某个 $v_j$，再用 $E,F$ 得到全部基向量。分类与第 14.2 节 ${\mathfrak{sl}}_2$ 的情形平行：$K$ 的特征向量经 $E$ 提升权 $q^2$ 倍，有限维迫使存在 $Ev=0$ 的最高权向量；由 $EF^jv=[j](\lambda q^{1-j}-\lambda^{-1}q^{j-1})/(q-q^{-1})\,F^{j-1}v$（$Kv=\lambda v$）与 $F^{n+1}v=0$ 得 $\lambda=\pm q^n$。完全可约性用量子 Casimir 元（习题 15.5）。 $\blacksquare$

对一般的复单李代数 ${\mathfrak{g}}$（Cartan 矩阵 $a_{ij}=\langle\alpha_i,\alpha_j^\vee\rangle$，第 13.3 节），取 $q$ 为不定元，归一化使最短根的长度平方为 $2$。Drinfeld–Jimbo 量子群 $U_q({\mathfrak{g}})$ 由 $E_i,F_i,K_i^{\pm1}$ 生成，记 $q_i=q^{(\alpha_i,\alpha_i)/2}$，诸 $K_i$ 两两交换，其余关系为 $K_iE_jK_i^{-1}=q^{(\alpha_i,\alpha_j)}E_j$、$K_iF_jK_i^{-1}=q^{-(\alpha_i,\alpha_j)}F_j$、$[E_i,F_j]=\delta_{ij}\frac{K_i-K_i^{-1}}{q_i-q_i^{-1}}$，以及量子 Serre 关系（$i\neq j$，$m=1-a_{ji}$）

$$
\sum_{r=0}^{m}(-1)^r\begin{bmatrix}m\\ r\end{bmatrix}_{q_i}E_i^{m-r}E_jE_i^r=0,\qquad \begin{bmatrix}m\\ r\end{bmatrix}_{q}=\frac{[m]_q!}{[r]_q![m-r]_q!},
$$

$F$ 的关系类似，余乘法在每个 $\langle E_i,F_i,K_i^{\pm1}\rangle$ 上取 ${\mathfrak{sl}}_2$ 的公式。$q\to1$ 时量子 Serre 关系退化为 Serre 关系 $(\operatorname{ad} e_i)^{1-a_{ji}}e_j=0$（第 13.3 节）。

### 15.3.4 准三角结构、Yang–Baxter 方程与 Jones 多项式

对 $\mathcal R=\sum_ia_i\otimes b_i\in H\otimes H$，记 $\mathcal R_{12}=\sum a_i\otimes b_i\otimes1$、$\mathcal R_{13}=\sum a_i\otimes1\otimes b_i$、$\mathcal R_{23}=\sum1\otimes a_i\otimes b_i$，$\mathcal R_{21}=\tau(\mathcal R)$，$\Delta^{\mathrm{op}}=\tau\Delta$。

> [!NOTE] 定义 15.42（准三角 Hopf 代数）
> Hopf 代数 $H$ 连同可逆元 $\mathcal R\in H\otimes H$ 称为**准三角的**（quasitriangular），$\mathcal R$ 称为**泛 $R$-矩阵**（universal $R$-matrix），若
>
> $$
> \mathcal R\Delta(x)\mathcal R^{-1}=\Delta^{\mathrm{op}}(x),\quad(\Delta\otimes\mathrm{id})\mathcal R=\mathcal R_{13}\mathcal R_{23},\quad(\mathrm{id}\otimes\Delta)\mathcal R=\mathcal R_{13}\mathcal R_{12}.
> $$
>
>   若还有 $\mathcal R_{21}\mathcal R=1\otimes1$，称为**三角的**（triangular）。余交换 Hopf 代数以 $\mathcal R=1\otimes1$ 为三角结构。

> [!IMPORTANT] 定理 15.43（量子 Yang–Baxter 方程）
> 准三角 Hopf 代数的泛 $R$-矩阵满足 $\mathcal R_{12}\mathcal R_{13}\mathcal R_{23}=\mathcal R_{23}\mathcal R_{13}\mathcal R_{12}$。

**证明.** 对 $\mathcal R=\sum_ia_i\otimes b_i$，在第一、二张量位置应用 $\mathcal R\Delta(a_i)=\Delta^{\mathrm{op}}(a_i)\mathcal R$：
  
$$
\mathcal R_{12}\,(\Delta\otimes\mathrm{id})(\mathcal R)=\textstyle\sum_i\mathcal R\Delta(a_i)\otimes b_i=\sum_i\Delta^{\mathrm{op}}(a_i)\mathcal R\otimes b_i=(\Delta^{\mathrm{op}}\otimes\mathrm{id})(\mathcal R)\,\mathcal R_{12}.
$$

  左边等于 $\mathcal R_{12}\mathcal R_{13}\mathcal R_{23}$。而 $(\Delta^{\mathrm{op}}\otimes\mathrm{id})(\mathcal R)=\tau_{12}\bigl(\mathcal R_{13}\mathcal R_{23}\bigr)=\mathcal R_{23}\mathcal R_{13}$，其中 $\tau_{12}$ 交换前两个张量因子。故右边等于 $\mathcal R_{23}\mathcal R_{13}\mathcal R_{12}$。 $\blacksquare$

> [!IMPORTANT] 定理 15.44（辫幺半范畴）
> 设 $(H,\mathcal R)$ 准三角。对 $H$-模 $V,W$，$c_{V,W}=\tau\circ\mathcal R\colon V\otimes W\to W\otimes V$ 是关于 $V,W$ 自然的模同构，满足六边形公理
>
> $$
> c_{U,V\otimes W}=(\mathrm{id}_V\otimes c_{U,W})(c_{U,V}\otimes\mathrm{id}_W),\qquad c_{U\otimes V,W}=(c_{U,W}\otimes\mathrm{id}_V)(\mathrm{id}_U\otimes c_{V,W}),
> $$
>
>   故 $H$-模范畴是辫幺半范畴（卷一第 12 章），且三角时为对称的。对模 $V$，$\sigma_i\mapsto\check R_{i,i+1}$（在第 $i,i+1$ 因子上作用 $\check R=c_{V,V}$）给出 $B_n\to\operatorname{Aut}_H(V^{\otimes n})$。

**证明.** 模同态：$c(x\cdot(v\otimes w))=\tau\mathcal R\Delta(x)(v\otimes w)=\tau\Delta^{\mathrm{op}}(x)\mathcal R(v\otimes w)=\Delta(x)\tau\mathcal R(v\otimes w)$。第一个六边形：$c_{U,V\otimes W}=\tau_{23}\tau_{12}\,(\mathrm{id}\otimes\Delta)(\mathcal R)=\tau_{23}\tau_{12}\mathcal R_{13}\mathcal R_{12}$；右边为 $\tau_{23}\mathcal R_{23}\tau_{12}\mathcal R_{12}=\tau_{23}\tau_{12}\mathcal R_{13}\mathcal R_{12}$（因 $\tau_{12}^{-1}\mathcal R_{23}\tau_{12}=\mathcal R_{13}$）。第二个同理用 $(\Delta\otimes\mathrm{id})\mathcal R=\mathcal R_{13}\mathcal R_{23}$。对辫关系，记 $P_{ij}$ 为对换，类似地把对换移到左边得
  
$$
\check R_{12}\check R_{23}\check R_{12}=P_{13}\mathcal R_{23}\mathcal R_{13}\mathcal R_{12},\qquad\check R_{23}\check R_{12}\check R_{23}=P_{13}\mathcal R_{12}\mathcal R_{13}\mathcal R_{23},
$$

  由定理 15.43 二者相等；$|i-j|\ge2$ 时作用在不交因子上的算子交换。 $\blacksquare$

> [!IMPORTANT] 定理 15.45（Drinfeld 泛 $R$-矩阵）
> 设 $q$ 不是单位根，$q^{1/2}\in k$。对有限维 $U_q({\mathfrak{sl}}_2)$-模 $V,W$（$K$ 的特征值为 $q$ 的整数次幂），算子
>
> $$
> \mathcal R=q^{H\otimes H/2}\sum_{r\ge0}\frac{q^{r(r-1)/2}(q-q^{-1})^r}{[r]_q!}E^r\otimes F^r
> $$
>
>   在 $V\otimes W$ 上是有限和，其中 $q^{H\otimes H/2}$ 在权为 $(\lambda,\mu)$（$Kv=q^\lambda v$，$Kw=q^\mu w$）的向量 $v\otimes w$ 上作用为 $q^{\lambda\mu/2}$。它满足定义 15.42 的三个条件，从而这些模构成辫幺半范畴。

**证明要点.** $\mathcal R$ 不在 $U_q\otimes U_q$ 中而在其完备化中，故 $U_q({\mathfrak{sl}}_2)$ 只在这一意义下准三角。结构性证明取 Borel 部分 $U_q({\mathfrak{b}}_+)=\langle K,E\rangle$ 与 $U_q({\mathfrak{b}}_-)=\langle K,F\rangle$ 之间的非退化 Hopf 配对，作量子偶 $D(U_q({\mathfrak{b}}_+))$，它以对偶基的典范元 $\sum_ia_i\otimes a^i$ 为泛 $R$-矩阵；商去中心类群元后得到 $U_q({\mathfrak{sl}}_2)$，典范元的像就是上式，其中系数来自配对值 $(E^r,F^r)$。也可以在有限维模上用 $E,F,K$ 的交换关系直接验证三个条件。 $\blacksquare$

#### 例 15.46（二维表示上的 $R$-矩阵与 Hecke 关系）

  取 $V=V_1$，基 $v_+=v_0$、$v_-=v_1$，$Kv_\pm=q^{\pm1}v_\pm$，$Ev_-=v_+$，$Fv_+=v_-$。在 $V\otimes V$ 的基 $v_+v_+,v_+v_-,v_-v_+,v_-v_-$ 下，只有 $r\le1$ 的项非零，$\mathcal R_V=q^{-1/2}R_0$，其中
  
$$
R_0=\begin{pmatrix}q&0&0&0\\0&1&q-q^{-1}&0\\0&0&1&0\\0&0&0&q\end{pmatrix},\qquad
    \check R_0=PR_0=\begin{pmatrix}q&0&0&0\\0&0&1&0\\0&1&q-q^{-1}&0\\0&0&0&q\end{pmatrix}.
$$

  纯量因子不影响缠绕性与 Yang–Baxter 方程，故可直接用 $R_0$（无需 $q^{1/2}$）。$\check R_0$ 在 $V_2\cong\langle v_+v_+,\ v_+v_-+q\,v_-v_+,\ v_-v_-\rangle$ 上作用为 $q$，在 $V_0\cong\langle v_+v_--q^{-1}v_-v_+\rangle$ 上作用为 $-q^{-1}$，所以
  
$$
(\check R_0-q)(\check R_0+q^{-1})=0,\qquad\check R_0-\check R_0^{-1}=(q-q^{-1})\mathrm{id} .
$$

  令 $T_i=q\,(\check R_0)_{i,i+1}$，则 $(T_i-q^2)(T_i+1)=0$，于是 $B_n\to\operatorname{Aut}(V^{\otimes n})$ 经 $H_{q^2}(S_n)$ 分解。$q\to1$ 时 $\check R_0\to P$，回到第 3.3 节 Schur–Weyl 对偶中 $S_n$ 置换张量因子的作用。量子 Schur–Weyl 对偶（Jimbo）断言：$q$ 非单位根时，$U_q({\mathfrak{gl}}_N)$ 与 $H_{q^2}(S_n)$ 在 $(k^N)^{\otimes n}$ 上的像互为中心化子（证明从略）。

> [!IMPORTANT] 定理 15.47（Jones 多项式的 $R$-矩阵构造）
> 对 $\beta\in B_n$，令 $\rho_n(\beta)\in\operatorname{End}(V^{\otimes n})$ 由 $\sigma_i^{\pm1}\mapsto(\check R_0^{\pm1})_{i,i+1}$ 给出，$e(\beta)$ 为指数和，并令
>
> $$
> J(\beta)=\frac{q^{-2e(\beta)}\operatorname{tr}\bigl(\rho_n(\beta)\circ K^{\otimes n}\bigr)}{q+q^{-1}} .
> $$
>
>   则 $J(\beta)$ 只依赖于闭包 $\hat\beta$ 的定向链环型；代入 $q^{-1}=-t^{1/2}$（从而 $t=q^{-2}$）后，$J(\beta)$ 等于 Jones 多项式 $V_{\hat\beta}(t)$，后者由 $V_{\text{平凡纽结}}=1$ 与拆接关系 $t^{-1}V_{L_+}-tV_{L_-}=(t^{1/2}-t^{-1/2})V_{L_0}$ 唯一确定。

**证明要点.** 由 Alexander 定理，每个定向链环是某个辫的闭包；由 Markov 定理（证明从略），两个辫的闭包同痕当且仅当它们可经共轭与稳定化 $\beta\leftrightarrow\beta\sigma_n^{\pm1}\in B_{n+1}$ 互相转化。共轭不变性：迹的循环性，且 $\check R_0$ 与 $K\otimes K=\Delta(K)$ 交换。稳定化不变性：直接计算第二因子上的偏迹 $\operatorname{tr}_2\bigl(\check R_0^{\pm1}(1\otimes K)\bigr)=q^{\pm2}\mathrm{id}_V$，它恰被 $e$ 增加 $\pm1$ 时的因子 $q^{\mp2}$ 抵消。拆接关系：$L_\pm,L_0$ 分别为 $\alpha\sigma_i^{\pm1}\gamma$ 与 $\alpha\gamma$ 的闭包，由 $\check R_0-\check R_0^{-1}=(q-q^{-1})\mathrm{id}$ 得 $q^2J_+-q^{-2}J_-=(q-q^{-1})J_0$；代入 $t=q^{-2}$、$q-q^{-1}=t^{1/2}-t^{-1/2}$ 即为 Jones 拆接关系。平凡纽结取 $\beta=1\in B_1$，$J=\operatorname{tr} K/(q+q^{-1})=1$。在闭辫图内反复切换交叉可化为平凡链环，故拆接关系与归一化决定 $J$，从而 $J=V$。 $\blacksquare$

例如 $\sigma_1^2\in B_2$ 的闭包是正 Hopf 链环，$J=q^{-1}+q^{-5}$，代入得 $-t^{1/2}-t^{5/2}$；$\sigma_1^3$ 的闭包是右手三叶结，$J=q^{-2}+q^{-6}-q^{-8}$，代入得 $t+t^3-t^4$。镜像对应 $t\mapsto t^{-1}$，而三叶结的多项式不在此变换下不变，故三叶结不与其镜像同痕（卷五第 13 章从 Kauffman 括号出发得到同一多项式）。

## 15.4 符号计算：$R$-矩阵与 Bruhat 胞腔

### 15.4.1 SymPy：Yang–Baxter 方程、Hecke 关系与 $\mathrm{GL}_3({\mathbb{F}}_2)$ 的胞腔

——

#### Python / SymPy：$U_q({\mathfrak{sl}}_2)$ 基本表示的 $R$-矩阵与 $\mathrm{GL}_3({\mathbb{F}}_2)$ 的 Bruhat 分解

脚本分两部分。第一部分在 $V_1$ 上写出 $E,F,K$ 与例 15.46 的 $R_0$，用 `TensorProduct` 构造 $V^{\otimes2}$ 与 $V^{\otimes3}$ 上的算子，验证定义关系、缠绕性 $R_0\Delta(x)=\Delta^{\mathrm{op}}(x)R_0$、Yang–Baxter 方程（$R_{13}$ 由 $R_{12}$ 经对换 $P_{23}$ 共轭得到）、$\check R_0$ 的二次关系与辫关系，并按定理 15.47 计算 $\sigma_1^3$ 闭包的不变量。第二部分枚举 ${\mathbb{F}}_2$ 上全部 $512$ 个 $3\times3$ 矩阵，取出可逆者与上三角者，计算每个 $B\times B$ 轨道，记录其中置换矩阵的个数、对应置换的逆序数与轨道大小。

```python
import itertools
import sympy as sp
from sympy.combinatorics import Permutation
from sympy.physics.quantum import TensorProduct as TP

q, t = sp.symbols('q t', positive=True)
I2, I4 = sp.eye(2), sp.eye(4)
K = sp.diag(q, 1/q)
E = sp.Matrix([[0, 1], [0, 0]])
F = sp.Matrix([[0, 0], [1, 0]])
P = sp.Matrix(4, 4, lambda r, c: int((r, c) in [(0, 0), (1, 2), (2, 1), (3, 3)]))
R = sp.Matrix([[q, 0, 0, 0], [0, 1, q - 1/q, 0], [0, 0, 1, 0], [0, 0, 0, q]])

def is_zero(M):
    return sp.simplify(M) == sp.zeros(*M.shape)

# 基本表示的定义关系, 以及 R 与余乘法的缠绕性
rels = [K*E*K.inv() - q**2*E, K*F*K.inv() - F/q**2,
        E*F - F*E - (K - K.inv())/(q - 1/q)]
print("relations:", all(is_zero(X) for X in rels))
cop = [TP(E, K) + TP(I2, E), TP(F, I2) + TP(K.inv(), F), TP(K, K)]
print("R*Delta = Delta^op*R:", all(is_zero(R*D - P*D*P*R) for D in cop))
# 三重张量积上的 R12, R13, R23 与 Yang-Baxter 方程
P23 = TP(I2, P)
R12, R23 = TP(R, I2), TP(I2, R)
R13 = P23*R12*P23
print("Yang-Baxter:", is_zero(R12*R13*R23 - R23*R13*R12))
Rc = P*R
print("Hecke quadratic:", is_zero((Rc - q*I4)*(Rc + I4/q)), Rc.eigenvals())
print("braid relation:", is_zero(TP(Rc, I2)*TP(I2, Rc)*TP(Rc, I2) - TP(I2, Rc)*TP(Rc, I2)*TP(I2, Rc)))
# 两股辫 s1 的三次方的闭包: 右手三叶结
J = q**(-6)*((Rc**3)*TP(K, K)).trace()/(q + 1/q)
print("trefoil:", sp.expand(sp.simplify(J).subs(q, 1/sp.sqrt(t))))

# 枚举 GL3(F2), 按 B x B 轨道分解
n, p = 3, 2
def mul(A, B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(n)) % p
                       for j in range(n)) for i in range(n))
mats = [tuple(v[n*i:n*i + n] for i in range(n))
        for v in itertools.product(range(p), repeat=n*n)]
G = [g for g in mats if sp.Matrix(g).det() % p != 0]
Bor = [g for g in G if all(g[i][j] == 0 for i in range(n) for j in range(i))]
print("|G| =", len(G), " |B| =", len(Bor))
seen, cells = set(), []
for g in G:
    if g in seen:
        continue
    cell = {mul(mul(b1, g), b2) for b1 in Bor for b2 in Bor}
    seen |= cell
    perms = [w for w in cell if all(sum(r) == 1 for r in w)
             and all(sum(c) == 1 for c in zip(*w))]
    w = Permutation([[r[j] for r in perms[0]].index(1) for j in range(n)])
    cells.append((w.inversions(), [x + 1 for x in w.array_form],
                  len(cell), len(perms)))
for ell, w, size, npm in sorted(cells):
    print("w =", w, " l(w) =", ell, " |BwB| =", size,
          " |B|*2^l =", len(Bor)*p**ell, " perm matrices:", npm)
print("sum:", sum(c[2] for c in cells), "=", len(Bor), "*",
      sum(p**c[0] for c in cells))
```

  **运行结果**：前六行依次输出 `relations: True`、`R*Delta = Delta\^{}op*R: True`、`Yang-Baxter: True`、`Hecke quadratic: True {q: 3, -1/q: 1}`、`braid relation: True` 与 `trefoil: -t**4 + t**3 + t`。这说明 $E,F,K$ 的矩阵满足定义 15.39 的三条关系，$R_0$ 对 $\Delta(E),\Delta(F),\Delta(K)$ 都满足缠绕性，满足 Yang–Baxter 方程；$\check R_0$ 的特征值为 $q$（三重，对应 $V_2$）与 $-q^{-1}$（一重，对应 $V_0$），满足二次关系与辫关系；三叶结的不变量为 $t+t^3-t^4$（纽结只含 $q$ 的偶次幂，代入 $q=t^{-1/2}$ 与定理 15.47 的代入一致）。第二部分输出 `|G| = 168  |B| = 8`，然后按长度列出六个胞腔：$w=[1,2,3]$、$[1,3,2]$、$[2,1,3]$、$[2,3,1]$、$[3,1,2]$、$[3,2,1]$（一行记号 $w(1)w(2)w(3)$），长度 $0,1,1,2,2,3$，胞腔大小 $8,16,16,32,32,64$，每行都与 $|B|\cdot2^{\ell(w)}$ 相等，且每个胞腔恰含 $1$ 个置换矩阵（Bruhat 分解的唯一性）；最后一行 `sum: 168 = 8 * 21`，即 $168=8\cdot(1+2+2+4+4+8)$。

——

### 15.4.2 Lean 4：胞腔计数恒等式

——

#### Lean 4：由逆序数验证 $|\mathrm{GL}_3({\mathbb{F}}_q)|=|B|\sum_wq^{\ell(w)}$（$q=2,3$）

下面在 Lean 4 核心语言中用列表定义逆序数，列出 $S_3$ 的六个元素，定义 $\sum_wq^{\ell(w)}$，并陈述推论 15.12 在 $q=2$ 与 $q=3$ 时的数值形式：$|B|=(q-1)^3q^3$ 分别为 $8$ 与 $216$，右边是逐列计数 $(q^3-1)(q^3-q)(q^3-q^2)$。两边都是闭项，证明方式是用 `decide` 对自然数等式求值。

```lean
-- 逆序数: 对每个元素, 数其后比它小的元素个数并求和
def invCount : List Nat -> Nat
  | [] => 0
  | x :: xs => (xs.filter (fun y => decide (y < x))).length + invCount xs

-- S3 的六个元素, 以一行记号 w(1) w(2) w(3) 给出
def perms3 : List (List Nat) :=
  [[1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]]

-- 长度生成函数在 q 处的值
def poin (q : Nat) : Nat :=
  (perms3.map (fun w => q ^ invCount w)).foldl (fun a b => a + b) 0

theorem poin_two : poin 2 = 21 := by decide
theorem bruhat_F2 : 8 * poin 2 = (8 - 1) * (8 - 2) * (8 - 4) := by decide
theorem bruhat_F3 : 216 * poin 3 = (27 - 1) * (27 - 3) * (27 - 9) := by decide
```

  三条定理分别陈述 $\sum_{w\in S_3}2^{\ell(w)}=21$、$8\cdot21=168=7\cdot6\cdot4$ 与 $216\cdot52=11232=26\cdot24\cdot18$。它们是推论 15.12 对具体 $q$ 的检验，而非对一般 $q$ 的证明；一般情形需要把 $S_n$ 表示为有限类型、把逆序数与 Bruhat 胞腔联系起来，并在多项式环中处理等式。

——

> [!NOTE] 分类不变量账本与跨章贯通
> - **群与 Hopf 代数**：仿射群概形与交换 Hopf 代数反等价（米田引理，卷一第 4 章；仿射概形与交换环的反等价，第 11.1 节）。群的表示等同于坐标环的余模，${\mathbb{G}_m}^r$ 的表示等同于 ${\mathbb{Z}}^r$-分次。李代数由对偶数点给出，但在特征 $p$ 下域值点与李代数都不足以决定群（$\mu_p$）。
> - **约化群的完全不变量**：代数闭域上连通约化群在同构下由根数据 $(X^*,\Phi,X_*,\Phi^\vee)$ 完全分类；半单部分的根系回到第 13.3 节的 Dynkin 图，而根数据还记录了中心与基本群（$\mathrm{SL}_n$ 与 $\mathrm{PGL}_n$ 的区别）。旗对的 $G$-轨道由 Weyl 群完全分类（Bruhat 分解），在分裂约化群的情形，双陪集大小 $|B|q^{\ell(w)}$ 使 $|G({\mathbb{F}}_q)|$ 与旗簇点数成为 $q$ 的多项式；旗簇的点数 $\sum_wq^{\ell(w)}$ 与第 12.3 节 Weil 猜想的框架一致：它的 $\ell$-进上同调集中在偶数次，第 $2i$ 个 Betti 数为长度等于 $i$ 的 $w$ 的个数。
> - **表示范畴与不变量**：双代数给出幺半范畴，对极可逆的 Hopf 代数使有限维模范畴具有刚性，准三角结构给出辫结构，三角结构给出对称结构（卷一第 12 章）；Tannaka 重构从带纤维函子的张量范畴恢复 Hopf 代数，但 Grothendieck 环不够（$D_4$ 与 $Q_8$）。在几何作用一侧，线性约化群的不变量环有限生成（Hilbert），伪反射群给出多项式不变量环（Chevalley–Shephard–Todd），GIT 商 $X/\!\!/_{\!L}\,G$ 借助 Hilbert–Mumford 数值判据为第 12.3 节商叠 $[X/G]$ 提供射影概形模型。
> - **形变与 $D$-模**：Hecke 代数 $H_q(S_n)$ 是 ${\mathbb{Z}}[S_n]$ 的平坦形变，$q$ 为素数幂时等于 $\operatorname{End}_G(\operatorname{Ind}_B^G\mathbf1)$，其 Kazhdan–Lusztig 基与多项式 $P_{y,w}(q)$ 经完整 $D$-模、Beilinson–Bernstein 局部化与 Riemann–Hilbert 对应连通 Schubert 簇交上同调与 BGG 范畴 $\mathcal{O}$；$q=1$ 回到第 3.3 节的对称群表示，某些单位根处的不半单性与模表示中 Maschke 定理的失效平行。$U_q({\mathfrak{g}})$ 是 $U({\mathfrak{g}})$（第 14.2 节）的形变，$q$ 非单位根时 $U_q({\mathfrak{sl}}_2)$ 的有限维不可约表示由 $(n,\pm)$ 完全分类，与 ${\mathfrak{sl}}_2$ 平行。
> - **辫与纽结**：泛 $R$-矩阵满足 Yang–Baxter 方程，给出辫群表示；二维表示上它经 $H_{q^2}(S_n)$ 分解，量子化 Schur–Weyl 对偶，并以加权迹给出 Jones 多项式（卷五第 13 章）。

## 本章习题

1. **15.1** **[基础]**
    设 $n\ge1$。(a) 写出 ${\mathcal{O}}(\mu_n)=k[T]/(T^n-1)$ 上的 $\Delta,\varepsilon,S$，并验证理想 $(T^n-1)\subseteq k[T,T^{-1}]$ 满足 $\Delta(T^n-1)\in(T^n-1)\otimes{\mathcal{O}}({\mathbb{G}_m})+{\mathcal{O}}({\mathbb{G}_m})\otimes(T^n-1)$、$\varepsilon(T^n-1)=0$、$S(T^n-1)\in(T^n-1)$。(b) 用对偶数证明 $\operatorname{Lie}(\mu_n)=\{a\in k\mid na=0\}$。(c) 设 $\operatorname{char} k=p$，证明对每个域 $K\supseteq k$ 都有 $\mu_p(K)=\{1\}$，而 $\operatorname{Lie}(\mu_p)=k$，并说明 Frobenius 同态 ${\mathbb{G}_m}\to{\mathbb{G}_m}$，$t\mapsto t^p$ 的核是 $\mu_p$。
2. **15.2** **[基础]**
    考虑例 15.22 的 Sweedler 代数 $H_4$。(a) 计算 $S$ 在基 $1,g,x,gx$ 上的值，验证 $S^2\neq\mathrm{id}$ 而 $S^4=\mathrm{id}$。(b) 求 $H_4$ 的全部类群元。(c) 求满足 $\Delta(y)=y\otimes1+g\otimes y$ 的全部 $y\in H_4$，证明它们构成以 $x$ 与 $1-g$ 为基的二维空间。
3. **15.3** **[进阶]**
    设 $G=\mathrm{GL}_3(k)$，$B$ 为上三角子群，$s_1=(1\ 2)$，$s_2=(2\ 3)$。(a) 令 $P_1$（$P_2$）为在第 $1,2$ 行列（第 $2,3$ 行列）处有一个 $2\times2$ 对角块的分块上三角群。证明 $P_1$ 是平面 $\langle e_1,e_2\rangle$ 的稳定子群，$P_2$ 是直线 $\langle e_1\rangle$ 的稳定子群，并证明 $P_i=B\sqcup B\dot s_iB$。(b) 取 $k={\mathbb{F}}_q$，计算 $|P_1|,|P_2|$，并由 $G/P_i$ 的元素个数求出 ${\mathbb{F}}_q^3$ 中直线与平面的个数。(c) 利用纤维为 $P_i/B\cong{\mathbb{P}}^1({\mathbb{F}}_q)$ 的映射 $G/B\to G/P_i$，再次验证 $|G/B|=(q^2+q+1)(q+1)=\sum_{w\in S_3}q^{\ell(w)}$。
4. **15.4** **[进阶]**
    设 $A$ 为交换环，$q\in A^\times$。(a) 证明在 $H_q(S_n)$ 中 $T_i^{-1}=q^{-1}T_i-(1-q^{-1})$。(b) 证明 $T_i\mapsto q$（对一切 $i$）与 $T_i\mapsto-1$（对一切 $i$）定义 $H_q(S_n)$ 的一维表示；当 $n\ge2$ 且 $A$ 为域、$q\neq-1$ 时，证明这是仅有的两个一维表示。(c) 验证矩阵 $T_1=\left(\begin{smallmatrix}-1&0\\1&q\end{smallmatrix}\right)$、$T_2=\left(\begin{smallmatrix}q&q\\0&-1\end{smallmatrix}\right)$ 定义 $H_q(S_3)$ 的二维表示，并说明 $q=1$ 时它是 $S_3$ 的二维反射表示。
5. **15.5** **[挑战]**
    设 $q\in k^\times$ 不是单位根，$\operatorname{char} k=0$。(a) 证明量子 Casimir 元 $C=FE+\frac{qK+q^{-1}K^{-1}}{(q-q^{-1})^2}$ 属于 $U_q({\mathfrak{sl}}_2)$ 的中心。(b) 证明 $C$ 在 $V_n$ 上作用为纯量 $c_n=\frac{q^{n+1}+q^{-n-1}}{(q-q^{-1})^2}$，且 $n\neq m$ 时 $c_n\neq c_m$。(c) 证明 $V_1\otimes V_1\cong V_2\oplus V_0$，分别求出两个直和项的最高权向量，并验证例 15.46 中 $\check R_0$ 在 $V_2$ 上作用为 $q$、在 $V_0$ 上作用为 $-q^{-1}$。
6. **15.6** **[编程]**
    推广第 15.4 节的脚本。(a) 枚举 $\mathrm{GL}_3({\mathbb{F}}_3)$ 与 $\mathrm{GL}_4({\mathbb{F}}_2)$，计算全部 $B\times B$ 轨道，验证轨道个数为 $|S_n|$、每个轨道恰含一个置换矩阵、大小为 $|B|q^{\ell(w)}$，并核对 $|\mathrm{GL}_3({\mathbb{F}}_3)|=11232$、$|\mathrm{GL}_4({\mathbb{F}}_2)|=20160$。(b) 按定理 15.47 计算 $(\sigma_1\sigma_2^{-1})^2\in B_3$ 的闭包（8 字结）的 Jones 多项式，验证它在 $t\mapsto t^{-1}$ 下不变。(c) 在 $V_1^{\otimes3}$ 上验证 $T_i=q(\check R_0)_{i,i+1}$（$i=1,2$）满足 $H_{q^2}(S_3)$ 的全部定义关系。
