# 第 14 章 李群、泛包络代数与最高权表示

> [!TIP] 从连续对称到最高权
> 第 13 章把复半单李代数归结为根系。本章回答两个后续问题。第一，李代数从何而来，又能还原出多少：李群在单位元处的切空间带有括号，指数映射与 Baker–Campbell–Hausdorff 公式说明群乘法在单位元附近完全由括号决定；李对应断言单连通李群与有限维李代数一一对应，连通李群与其单连通覆叠之差是一个离散中心子群，由基本群度量，$\mathrm{SU}(2)\to\mathrm{SO}(3)$ 是最小的例子。第二，表示如何分类：李代数的表示就是泛包络代数 $U({\mathfrak{g}})$ 上的模，PBW 定理给出 $U({\mathfrak{g}})$ 的基；从 Verma 模出发，复半单李代数的有限维不可约表示与支配整权一一对应，Weyl 特征标公式给出全部权重数。对紧李群，Peter–Weyl 定理把 $L^2(K)$ 分解为全体不可约表示的矩阵系数，是 Fourier 级数的非交换推广。
>
>   三大试水宇宙中的对照如下。**非交换线性**：在 $\mathrm{GL}_n({\mathbb{C}})$ 中 $e^Xe^Y=e^{X+Y+\frac12(XY-YX)+\cdots}$，换位子正是乘法的二阶修正；${\mathfrak{gl}}_N$ 在 $\bigwedge^r{\mathbb{C}}^N$ 上的作用是最高权为 $\varepsilon_1+\cdots+\varepsilon_r$ 的不可约表示（限制到 ${\mathfrak{sl}}_N$ 即基本权 $\omega_r$），$V={\mathbb{C}}^N$ 时 $V^{\otimes d}$ 的 Schur–Weyl 分解（第 3.3 节）是 ${\mathfrak{gl}}_N$ 最高权理论的组合形式。**几何**：$U({\mathfrak{g}})$ 的相伴分次代数是多项式环 $\operatorname{Sym}({\mathfrak{g}})$；Heisenberg 李代数的包络代数在中心元取值 $1$ 后就是 ${\mathbb{C}}[x]$ 上的多项式系数微分算子代数；$\mathrm{SL}_2({\mathbb{C}})$ 作用于 ${\mathbb{P}}^1$，${\mathcal{O}}(n)$ 的整体截面 ${\mathbb{C}}[x_0,x_1]_n$ 恰是 ${\mathfrak{sl}}_2$ 的 $n+1$ 维不可约表示。**算术**：权格 $P$ 包含根格 $Q$，$[P:Q]$ 等于 Cartan 矩阵的行列式。第 13 章已把 $A_2$ 的根格实现为 Eisenstein 整数环 ${\mathbb{Z}}[\omega]$（内积 $(z,w)=\operatorname{Re}(z\bar w)$，六个根是六个单位）。此时 $\alpha^\vee=2\alpha$，$\langle\lambda,\alpha^\vee\rangle=\operatorname{Tr}(\lambda\bar\alpha)$（$\operatorname{Tr}$ 为 ${\mathbb{Q}}(\sqrt{-3})/{\mathbb{Q}}$ 的迹），于是 $P$ 是 ${\mathbb{Z}}[\omega]$ 在迹型下的对偶格，即 ${\mathbb{Q}}(\sqrt{-3})$ 的逆差积 $\frac{1}{\sqrt{-3}}{\mathbb{Z}}[\omega]$，$P/Q\cong{\mathbb{Z}}[\omega]/(\sqrt{-3})\cong{\mathbb{F}}_3$，与 $\mathrm{SL}_3({\mathbb{C}})$ 的中心 $\{\zeta I\mid\zeta^3=1\}$ 相对应。

## 14.1 李群与李对应

本节李群取实或复两种情形；流形、向量场与 Frobenius 定理见卷五第 1–2 章，覆叠空间与基本群见卷五第 9 章。

### 14.1.1 李群、左不变向量场与指数映射

> [!NOTE] 定义 14.1（李群）
> **实李群**（real Lie group）是带有群结构的光滑流形 $G$，使乘法 $G\times G\to G$ 与求逆 $G\to G$ 都光滑；把光滑换成复解析得到**复李群**。李群同态是光滑（复解析）的群同态。对 $g\in G$，记左平移 $L_g(x)=gx$。向量场 $X$ 称为**左不变**的（left-invariant），若 $d(L_g)_x X(x)=X(gx)$ 对一切 $g,x$ 成立。

例子：$({\mathbb{R}}^n,+)$、$S^1$、环面 $T^n=(S^1)^n$；$\mathrm{GL}_n({\mathbb{R}})$ 与 $\mathrm{GL}_n({\mathbb{C}})$ 是矩阵空间中的开集；其闭子群 $\mathrm{SL}_n$、$\mathrm{O}(n)$、$\mathrm{SO}(n)$、$\mathrm{U}(n)$、$\mathrm{SU}(n)$ 都是李群（闭子群定理：实李群的闭子群是嵌入子流形，证明从略）。写 $g=\left(\begin{smallmatrix}a&-\bar b\\ b&\bar a\end{smallmatrix}\right)$，$|a|^2+|b|^2=1$，得 $\mathrm{SU}(2)\cong S^3$。

左不变向量场由其在 $1$ 处的值决定：$\xi\in T_1G$ 给出 $X_\xi(g)=d(L_g)_1\xi$，故 $\xi\mapsto X_\xi$ 是 $T_1G$ 到左不变向量场空间的线性同构。向量场作为函数上的导子，其换位子 $[X,Y]f=X(Yf)-Y(Xf)$ 仍是向量场；微分同胚 $L_g$ 把 $X,Y$ 分别推前为 $(L_g)_*X,(L_g)_*Y$ 时也把 $[X,Y]$ 推前为 $[(L_g)_*X,(L_g)_*Y]$，而 $X$ 左不变即 $(L_g)_*X=X$ 对一切 $g$ 成立，所以左不变向量场对换位子封闭。于是 $T_1G$ 上有唯一的括号使 $X_{[\xi,\eta]}=[X_\xi,X_\eta]$，它满足 Jacobi 恒等式；称 ${\mathfrak{g}}=\operatorname{Lie} G=T_1G$ 为 $G$ 的**李代数**（Lie algebra）。

> [!IMPORTANT] 命题 14.2（矩阵群的李代数）
> 对 $G=\mathrm{GL}_n({\mathbb{R}})$ 或 $\mathrm{GL}_n({\mathbb{C}})$，$T_1G=M_n$，$X_A(g)=gA$，且 $[X_A,X_B]=X_{AB-BA}$。因此 $\operatorname{Lie}\mathrm{GL}_n={\mathfrak{gl}}_n$，括号为矩阵换位子。

**证明.** $\mathrm{GL}_n$ 是 $M_n$ 的开集，$L_g$ 是线性映射 $Y\mapsto gY$，故 $X_A(g)=gA$。作为导子，$(X_Af)(g)=\frac{d}{dt}f(g+tgA)|_{t=0}$。对 $M_n$ 上的线性函数 $\ell$，$X_B\ell$ 是线性函数 $g\mapsto\ell(gB)$，再作用 $X_A$ 得 $g\mapsto\ell(gAB)$。于是 $[X_A,X_B]\ell=\ell(\,\cdot\,(AB-BA))=X_{AB-BA}\ell$。开集上的向量场由它在线性坐标函数上的作用决定，故 $[X_A,X_B]=X_{AB-BA}$。 $\blacksquare$

> [!IMPORTANT] 命题 14.3（单参数子群）
> 对每个 $\xi\in{\mathfrak{g}}$，存在唯一的李群同态 $\gamma_\xi\colon{\mathbb{R}}\to G$ 使 $\gamma_\xi'(0)=\xi$，它是 $X_\xi$ 过 $1$ 的积分曲线。定义**指数映射**（exponential map）$\exp\xi=\gamma_\xi(1)$，则 $\gamma_\xi(t)=\exp(t\xi)$。

**证明.** 若 $\gamma$ 是同态且 $\gamma'(0)=\xi$，对 $\gamma(t+s)=\gamma(t)\gamma(s)$ 关于 $s$ 在 $0$ 处求导得 $\gamma'(t)=d(L_{\gamma(t)})_1\xi=X_\xi(\gamma(t))$，由常微分方程解的唯一性得唯一性。存在性：由左不变性，$X_\xi$ 过任意点 $g$ 的积分曲线是过 $1$ 的积分曲线的左平移，因而都定义在同一区间 $(-\varepsilon,\varepsilon)$ 上；于是过 $1$ 的极大积分曲线 $\gamma$ 定义在整个 ${\mathbb{R}}$ 上（否则在端点附近用平移后的积分曲线延拓）。对固定的 $s$，$t\mapsto\gamma(s)\gamma(t)$ 与 $t\mapsto\gamma(s+t)$ 都是过 $\gamma(s)$ 的积分曲线，故相等，$\gamma$ 是同态。 $\blacksquare$

> [!IMPORTANT] 定理 14.4（指数映射的基本性质）
> 设 $G$ 为李群，${\mathfrak{g}}=\operatorname{Lie} G$。
>
> 1. $\exp\colon{\mathfrak{g}}\to G$ 光滑，$d\exp_0=\mathrm{id}_{\mathfrak{g}}$，故 $\exp$ 把 $0$ 的某邻域微分同胚地映到 $1$ 的某邻域。
> 2. 对李群同态 $\varphi\colon G\to H$，$\varphi(\exp\xi)=\exp(d\varphi_1\xi)$，且 $d\varphi_1$ 是李代数同态。
> 3. 记 $\operatorname{Ad}_g=d(c_g)_1$（$c_g(x)=gxg^{-1}$），则 $g\exp(\xi)g^{-1}=\exp(\operatorname{Ad}_g\xi)$；$\operatorname{Ad}\colon G\to\mathrm{GL}({\mathfrak{g}})$ 的微分是 $\operatorname{ad}$，且 $\operatorname{Ad}_{\exp\xi}=e^{\operatorname{ad}\xi}$。
> 4. 若 $G$ 连通，则 $\exp({\mathfrak{g}})$ 生成 $G$；从而连通李群出发的同态由其微分决定。
> 5. 若 $G\subseteq\mathrm{GL}_n$ 为闭子群，则 $\exp$ 是矩阵指数，$\operatorname{Lie} G=\{X\in{\mathfrak{gl}}_n\mid e^{tX}\in G,\ \forall t\}$，括号为换位子。

**证明.** (1) 积分曲线光滑依赖于参数 $\xi$；$\frac{d}{dt}\exp(t\xi)|_0=\xi$，再用反函数定理。(2) $t\mapsto\varphi(\exp t\xi)$ 是导数为 $d\varphi_1\xi$ 的单参数子群，由唯一性得第一式。$X_\xi$ 与 $X_{d\varphi\xi}$ 是 $\varphi$-相关的向量场，相关向量场的换位子仍相关，故 $d\varphi_1$ 保括号。(3) 对 $c_g$ 用 (2)。$\operatorname{Ad}$ 是李群同态 $G\to\mathrm{GL}({\mathfrak{g}})$，对 $\operatorname{Ad}_{\exp t\xi}\eta$ 在 $t=0$ 求导得 $[\xi,\eta]$：$X_\xi$ 的流是右平移 $R_{\exp t\xi}$（由命题 14.3，过 $g$ 的积分曲线是 $g\exp t\xi$），由李导数公式 $[X_\xi,X_\eta]=\frac{d}{dt}\big|_0(R_{\exp(-t\xi)})_*X_\eta$，而 $(R_{\exp(-t\xi)})_*X_\eta$ 是在 $1$ 处取值 $d(R_{\exp(-t\xi)})\,d(L_{\exp t\xi})\eta=\operatorname{Ad}_{\exp t\xi}\eta$ 的左不变向量场（矩阵群上即 $\frac{d}{dt}e^{tX}Ye^{-tX}|_0=XY-YX$）。再对 $\operatorname{Ad}$ 用 (2) 得 $\operatorname{Ad}_{\exp\xi}=e^{\operatorname{ad}\xi}$。(4) 由 (1)，$\exp({\mathfrak{g}})$ 含 $1$ 的邻域 $U$。$U$ 生成的子群 $H=\bigcup_{h\in H}hU$ 是开子群，其补集是陪集之并，也是开集；$G$ 连通，故 $H=G$。(5) $t\mapsto e^{tX}$ 是 $\mathrm{GL}_n$ 中导数为 $X$ 的单参数子群；由 (2) 对包含映射得 $\operatorname{Lie} G$ 中元素满足右端条件，反向包含需要闭子群定理，从略。括号由命题 14.2 与 (2) 得到。 $\blacksquare$

于是 $\operatorname{Lie}\mathrm{SL}_n={\mathfrak{sl}}_n$（由 $\det e^{tX}=e^{t\operatorname{tr} X}$），$\operatorname{Lie}\mathrm{SO}(n)=\{X\mid X^{\mathsf T}=-X\}$，$\operatorname{Lie}\mathrm{SU}(n)=\mathfrak{su}(n)=\{X\mid X^*=-X,\ \operatorname{tr} X=0\}$。在 $\mathrm{GL}_n$ 中直接展开

$$
e^Xe^Y=I+X+Y+\tfrac12X^2+XY+\tfrac12Y^2+\cdots=\exp\bigl(X+Y+\tfrac12(XY-YX)+\cdots\bigr),
$$

括号是群乘法在对数坐标中的二阶项；下一小节说明高阶项也由括号决定。

### 14.1.2 Baker–Campbell–Hausdorff 公式

在非交换形式幂级数环 ${\mathbb{Q}}\langle\!\langle x,y\rangle\!\rangle$ 中，无常数项的元素构成理想 $\mathfrak{m}$，$\exp\colon\mathfrak{m}\to1+\mathfrak{m}$ 与 $\log(1+u)=\sum_{k\ge1}(-1)^{k-1}u^k/k$ 互逆。令

$$
H(x,y)=\log(e^xe^y)=\sum_{n\ge1}H_n(x,y),
$$

$H_n$ 为 $n$ 次齐次部分。记 $u=e^xe^y-1=\sum_{(p,q)\neq(0,0)}x^py^q/(p!\,q!)$。一次部分是 $x+y$。二次部分来自 $u$ 的 $\frac12x^2+xy+\frac12y^2$ 与 $-\frac12u^2$ 的 $-\frac12(x+y)^2$，相加得 $H_2=\frac12(xy-yx)=\frac12[x,y]$。继续展开可得（三次部分见习题 14.1）

$$
H_3=\tfrac1{12}\bigl([x,[x,y]]+[y,[y,x]]\bigr),\qquad H_4=-\tfrac1{24}[y,[x,[x,y]]].
$$

记 $L(x,y)\subseteq{\mathbb{Q}}\langle x,y\rangle$ 为由 $x,y$ 在换位子下生成的李子代数（**自由李代数**，free Lie algebra），其元素称为 **Lie 多项式**（Lie polynomial）。

> [!IMPORTANT] 定理 14.5（Baker–Campbell–Hausdorff）
> 每个 $H_n$ 都是 Lie 多项式。因此对任意李群 $G$，存在 $0\in{\mathfrak{g}}$ 的邻域 $U$，使 $\xi,\eta\in U$ 时级数 $\sum_nH_n(\xi,\eta)$ 收敛且 $\exp\xi\exp\eta=\exp\bigl(\sum_nH_n(\xi,\eta)\bigr)$；特别地，$1$ 附近的群乘法由 ${\mathfrak{g}}$ 的括号决定。

Lie 多项式性的证明需要 $U({\mathfrak{g}})$ 的余乘法，放在第 14.2.2 小节。收敛性的估计以及从形式幂级数恒等式过渡到一般李群的论证从略：对 $\mathrm{GL}_n$ 的李子群，$\xi,\eta$ 充分小时两边都是绝对收敛的矩阵级数，形式恒等式直接给出矩阵恒等式；一般李群可借助 Ado 定理与李对应（定理 14.7）在单位元附近化归到这一情形。下面说明由 Lie 多项式性可以得到显式的 Dynkin 形式。对 $a_1,\dots,a_n\in\{x,y\}$ 令 $\beta(a_1a_2\cdots a_n)=[a_1,[a_2,\dots,[a_{n-1},a_n]\cdots]]$，线性延拓到正次数部分。

> [!IMPORTANT] 引理 14.6（Dynkin–Specht–Wever）
> 若 $P\in L(x,y)$ 是 $n$ 次齐次的，则 $\beta(P)=nP$。

**证明.** 设 $\theta\colon{\mathbb{Q}}\langle x,y\rangle\to\operatorname{End}({\mathbb{Q}}\langle x,y\rangle)$ 为把 $a\in\{x,y\}$ 送到 $\operatorname{ad}_a=[a,-]$ 的代数同态。对单项式 $u$ 与正次数单项式 $w$ 有 $\beta(uw)=\theta(u)\beta(w)$。$\theta$ 限制在 $L(x,y)$ 上是李代数同态，$P\mapsto\operatorname{ad}_P$ 也是（Jacobi 恒等式），二者在生成元上一致，故 $\theta(P)=\operatorname{ad}_P$ 对 $P\in L(x,y)$ 成立。对次数归纳：$\beta(a)=a$；若 $P,Q$ 分别是 $p,q$ 次 Lie 多项式且 $\beta(P)=pP$、$\beta(Q)=qQ$，则
  
$$
\beta([P,Q])=\theta(P)\beta(Q)-\theta(Q)\beta(P)=q[P,Q]-p[Q,P]=(p+q)[P,Q].
$$

  $n$ 次 Lie 多项式由这样的 $[P,Q]$ 张成。 $\blacksquare$

把 $\log(1+u)$ 的展开代入，对 $H_n$ 用 $H_n=\frac1n\beta(H_n)$，得 **Dynkin 公式**：记 $[x^{p_1}y^{q_1}\cdots x^{p_k}y^{q_k}]=\beta(x^{p_1}y^{q_1}\cdots x^{p_k}y^{q_k})$，$n=\sum_i(p_i+q_i)$，则

$$
\begin{gathered}
\log(e^xe^y)=\sum_{k\ge1}\frac{(-1)^{k-1}}{k}\\
  \times\sum_{(p_i,q_i)\neq(0,0)}\frac{[x^{p_1}y^{q_1}\cdots x^{p_k}y^{q_k}]}{n\,p_1!\,q_1!\cdots p_k!\,q_k!}.
\end{gathered}
$$

### 14.1.3 李对应

> [!IMPORTANT] 定理 14.7（李对应）
> 设 $G,H$ 为实（或复）李群。
>
> 1. $G$ 的连通李子群（单射浸入同态的像，不必闭）与 ${\mathfrak{g}}$ 的李子代数之间有双射 $H'\mapsto\operatorname{Lie} H'$。
> 2. 若 $G$ 连通且单连通，则 $\operatorname{Hom}(G,H)\to\operatorname{Hom}_{\mathrm{Lie}}({\mathfrak{g}},{\mathfrak{h}})$，$\varphi\mapsto d\varphi_1$ 是双射。
> 3. （Lie 第三定理）每个有限维实（复）李代数都是某个单连通实（复）李群的李代数，该群在同构意义下唯一。
>
>   因此 $G\mapsto\operatorname{Lie} G$ 是单连通李群范畴到有限维李代数范畴的等价；以 ${\mathfrak{g}}$ 为李代数的连通李群都形如 $\tilde G/\Gamma$，其中 $\tilde G$ 单连通，$\Gamma\cong\pi_1(\tilde G/\Gamma)$ 是 $\tilde G$ 的离散中心子群。

**证明.** (1)（证明要点）对李子代数 ${\mathfrak{h}}'$，左平移 ${\mathfrak{h}}'$ 得到分布 $D_g=d(L_g)_1{\mathfrak{h}}'$，它由左不变向量场 $X_\xi$（$\xi\in{\mathfrak{h}}'$）张成，后者对括号封闭，故 $D$ 对合；由 Frobenius 定理，过 $1$ 的极大积分流形 $H'$ 存在，它就是 $\exp({\mathfrak{h}}')$ 生成的子群。唯一性由定理 14.4(4)。

  (2) 单射性即定理 14.4(4)。给定李代数同态 $\psi\colon{\mathfrak{g}}\to{\mathfrak{h}}$，其图 $\{(\xi,\psi\xi)\}$ 是 ${\mathfrak{g}}\oplus{\mathfrak{h}}$ 的子代数，由 (1) 对应连通子群 $K\subseteq G\times H$。投影 $p\colon K\to G$ 的微分是同构，故 $p$ 是局部微分同胚的同态，像是开子群，等于 $G$；$\operatorname{ker} p$ 离散，$p$ 是覆叠映射。$G$ 单连通，故 $p$ 是同构，$\varphi=\mathrm{pr}_2\circ p^{-1}$ 满足 $d\varphi_1=\psi$。

  (3) 由 Ado 定理（特征 $0$ 域上的有限维李代数都有有限维忠实表示，证明从略，关键困难在于把幂零根基的表示延拓到整个李代数），${\mathfrak{g}}\subseteq{\mathfrak{gl}}_n$；由 (1) 得到 $\mathrm{GL}_n$ 的连通子群，取其万有覆叠。唯一性由 (2)。最后一句：万有覆叠 $\tilde G\to G$ 是同态，核 $\Gamma$ 离散且正规；对 $\gamma\in\Gamma$，$g\mapsto g\gamma g^{-1}$ 是连通空间到离散集的连续映射，为常值，故 $\Gamma$ 是中心子群。 $\blacksquare$

对表示论的直接推论是：若 $G$ 单连通，取 $H=\mathrm{GL}(V)$，则 $G$ 的有限维表示与 ${\mathfrak{g}}$ 的有限维表示一一对应。$\mathrm{SU}(n)$ 单连通（由纤维化 $\mathrm{SU}(n)/\mathrm{SU}(n-1)\cong S^{2n-1}$ 归纳），$\mathrm{SL}_n({\mathbb{C}})$ 经极分解形变收缩到 $\mathrm{SU}(n)$，也单连通，所以 ${\mathfrak{sl}}_n({\mathbb{C}})$ 的有限维表示就是 $\mathrm{SL}_n({\mathbb{C}})$ 的全纯表示，也是 $\mathrm{SU}(n)$ 的连续表示。

### 14.1.4 $\mathrm{SU}(2)\to\mathrm{SO}(3)$ 的二重覆叠

取 $\mathfrak{su}(2)$ 的基 $e_k=-\frac i2\sigma_k$，其中 $\sigma_1,\sigma_2,\sigma_3$ 为 Pauli 矩阵。由 $\sigma_j\sigma_k=\delta_{jk}I+i\sum_l\epsilon_{jkl}\sigma_l$ 得 $[e_1,e_2]=e_3$ 及其轮换，且 $\langle X,Y\rangle=-2\operatorname{tr}(XY)$ 使 $\{e_k\}$ 标准正交。这与 ${\mathbb{R}}^3$ 上叉积 $e_1\times e_2=e_3$ 的结构常数相同，即 $\mathfrak{su}(2)\cong({\mathbb{R}}^3,\times)\cong{\mathfrak{so}}(3)$；复化后 $\mathfrak{su}(2)\otimes{\mathbb{C}}\cong{\mathfrak{sl}}_2({\mathbb{C}})$。

> [!IMPORTANT] 命题 14.8（二重覆叠）
> $\operatorname{Ad}\colon\mathrm{SU}(2)\to\mathrm{GL}(\mathfrak{su}(2))$ 保持 $\langle\,,\rangle$，给出满同态 $\mathrm{SU}(2)\to\mathrm{SO}(3)$，核为 $\{\pm I\}$。因 $\mathrm{SU}(2)\cong S^3$ 单连通，它是 $\mathrm{SO}(3)$ 的万有覆叠，$\pi_1(\mathrm{SO}(3))\cong{\mathbb{Z}}/2$，$\mathrm{SO}(3)\cong{\mathbb{R}}{\mathbb{P}}^3$。对单位向量 $u\in{\mathbb{R}}^3$ 与 $X_u=\sum_ku_ke_k$，$\exp(\theta X_u)=\cos\frac\theta2\,I-i\sin\frac\theta2\,(u\cdot\sigma)$，其像是绕轴 $u$ 转角 $\theta$ 的旋转。

**证明.** $\operatorname{tr}(gXg^{-1}gYg^{-1})=\operatorname{tr}(XY)$，故 $\operatorname{Ad}_g\in\mathrm{O}(3)$；$\mathrm{SU}(2)$ 连通，像落在 $\mathrm{SO}(3)$。$g\in\operatorname{ker}\operatorname{Ad}$ 当且仅当 $g$ 与 $\mathfrak{su}(2)$ 交换，从而与其复张成 ${\mathfrak{sl}}_2({\mathbb{C}})$ 以及 $I$ 交换，即与 $M_2({\mathbb{C}})$ 交换，$g$ 为纯量，$\det g=1$ 给出 $g=\pm I$。$d\operatorname{Ad}=\operatorname{ad}$ 在 $\mathfrak{su}(2)$ 上单射（中心为零），两边都是 $3$ 维，故为同构；由定理 14.4(1)(2)，$\operatorname{Ad}(\exp\xi)=\exp(\operatorname{ad}\xi)$ 取遍 $\mathrm{SO}(3)$ 中 $1$ 的某邻域，于是像是连通群 $\mathrm{SO}(3)$ 的开子群，等于 $\mathrm{SO}(3)$。$(u\cdot\sigma)^2=I$ 给出 $\exp(\theta X_u)$ 的公式。$\operatorname{ad} X_u$ 作用为 $v\mapsto u\times v$，故 $\operatorname{Ad}_{\exp\theta X_u}=e^{\theta\operatorname{ad} X_u}$ 是绕 $u$ 转角 $\theta$ 的旋转。 $\blacksquare$

取 $\theta$ 从 $0$ 到 $2\pi$：$\mathrm{SO}(3)$ 中绕固定轴转一周是闭路径，其提升从 $I$ 走到 $\exp(2\pi X_u)=-I$，不闭合，所以这条闭路径代表 $\pi_1(\mathrm{SO}(3))$ 的非零元，转两周才可收缩。表示论上，${\mathfrak{sl}}_2({\mathbb{C}})$ 的不可约表示 $V(n)$（第 14.2.3 小节）积分为 $\mathrm{SU}(2)$ 的表示（$\mathrm{SU}(2)\subseteq\mathrm{SL}_2({\mathbb{C}})$ 作用于 $n$ 次二元齐次多项式），$-I$ 在其上作用为 $(-1)^n$。所以 $V(n)$ 下降为 $\mathrm{SO}(3)$ 的表示当且仅当 $n$ 为偶数：$\mathrm{SO}(3)$ 的不可约表示维数为 $2l+1$（$l=n/2$），而 $n$ 为奇数的 $V(n)$ 是只属于 $\mathrm{SU}(2)=\mathrm{Spin}(3)$ 的旋量表示。

> [!WARNING] 同一个李代数，不同的群
> (1) 李代数同构不蕴含李群同构：${\mathbb{R}}$ 与 $S^1$、$\mathrm{SU}(2)$ 与 $\mathrm{SO}(3)$ 都有同构的李代数。差别是离散中心子群 $\Gamma\cong\pi_1$，表示能否从李代数积分到群，其障碍就是 $\Gamma$ 在表示上的作用：${\mathbb{R}}$ 的表示 $t\mapsto e^{2\pi ict}$ 下降到 $S^1={\mathbb{R}}/{\mathbb{Z}}$ 当且仅当 $c\in{\mathbb{Z}}$；$V(1)$ 不是 $\mathrm{SO}(3)$ 的表示。
>
>   (2) 连通李群的指数映射不必满射。在 $\mathrm{SL}_2({\mathbb{R}})$ 中取 $A=\left(\begin{smallmatrix}-1&1\\0&-1\end{smallmatrix}\right)$。若 $A=e^X$，$X\in{\mathfrak{sl}}_2({\mathbb{R}})$，则 $X$ 的特征值为 $\pm a$（$a>0$ 实数）、$\pm ib$（$b>0$）或 $0,0$。第一种情形 $\operatorname{tr} e^X=2\cosh a>2$；第三种情形 $X^2=0$，$\operatorname{tr} e^X=\operatorname{tr}(I+X)=2$；第二种情形 $X$ 可对角化，$\operatorname{tr} e^X=2\cos b=-2$ 迫使 $e^X$ 的两个特征值都是 $-1$ 且 $e^X$ 可对角化，即 $e^X=-I\neq A$。所以 $A\notin\exp({\mathfrak{sl}}_2({\mathbb{R}}))$。对比之下，$\exp\colon\mathfrak{su}(2)\to\mathrm{SU}(2)$ 满射（酉矩阵可酉对角化），紧连通李群的指数映射都满射（定理 14.29）。
>
>   (3) 李子群不必闭：$t\mapsto(e^{it},e^{i\sqrt2t})$ 是 $T^2$ 中对应李子代数 ${\mathbb{R}}(1,\sqrt2)$ 的连通李子群，在 $T^2$ 中稠密。也不是每个李群都同构于矩阵群：$\mathrm{SL}_2({\mathbb{R}})$ 的万有覆叠没有忠实的有限维表示（证明从略），Lie 第三定理中的群一般只是线性群的覆叠。

## 14.2 泛包络代数、PBW 定理与 Verma 模

本节前两小节 $k$ 为任意域（个别结论要求特征 $0$，逐一标出），后两小节 $k={\mathbb{C}}$。

### 14.2.1 泛包络代数与 PBW 定理

> [!NOTE] 定义 14.9（泛包络代数）
> 李代数 ${\mathfrak{g}}$ 的**泛包络代数**（universal enveloping algebra）是 $U({\mathfrak{g}})=T({\mathfrak{g}})/I$，其中 $I$ 是由 $x\otimes y-y\otimes x-[x,y]$（$x,y\in{\mathfrak{g}}$）生成的双边理想；记 $\iota\colon{\mathfrak{g}}\to U({\mathfrak{g}})$ 为典范映射。

对任意结合 $k$-代数 $A$，记 $A_{\mathrm{Lie}}$ 为以换位子为括号的李代数。$T({\mathfrak{g}})$ 的泛性质给出自然双射

$$
\operatorname{Hom}_{{\mathbf{Alg}}}(U({\mathfrak{g}}),A)\xrightarrow{\ \sim\ }\operatorname{Hom}_{\mathrm{Lie}}({\mathfrak{g}},A_{\mathrm{Lie}}),\qquad\varphi\mapsto\varphi\circ\iota,
$$

即 $U$ 是遗忘函子 $A\mapsto A_{\mathrm{Lie}}$ 的左伴随（卷一第 6 章）。取 $A=\operatorname{End}(V)$ 知：${\mathfrak{g}}$ 的表示与 $U({\mathfrak{g}})$-模是同一回事，二者的范畴同构。${\mathfrak{g}}$ 以 $\operatorname{ad}_x(u)=xu-ux$ 作用于 $U({\mathfrak{g}})$，由于 $U({\mathfrak{g}})$ 由 ${\mathfrak{g}}$ 生成，中心 $Z(U({\mathfrak{g}}))$ 等于不变量 $U({\mathfrak{g}})^{{\mathfrak{g}}}$。对特征 $0$ 域上的有限维半单李代数 ${\mathfrak{g}}$，取 ${\mathfrak{g}}$ 的基 $\{x_i\}$ 与其关于 Killing 型的对偶基 $\{y_i\}$，第 13.2 节 Casimir 算子交换性的计算逐字适用于 $U({\mathfrak{g}})$，故 $\Omega=\sum_ix_iy_i\in Z(U({\mathfrak{g}}))$，称为 **Casimir 元**（Casimir element）。用迹型代替 Killing 型，${\mathfrak{sl}}_2$ 的相应元素为 $C=ef+fe+\frac12h^2$。

令 $U_n$ 为 $\bigoplus_{i\le n}{\mathfrak{g}}^{\otimes i}$ 的像，得到滤过 $U_0\subseteq U_1\subseteq\cdots$，$U_mU_n\subseteq U_{m+n}$。由 $xy-yx=[x,y]\in U_1$ 知 $[U_m,U_n]\subseteq U_{m+n-1}$，所以 $\operatorname{gr} U({\mathfrak{g}})=\bigoplus_nU_n/U_{n-1}$ 交换，且由 ${\mathfrak{g}}$ 的像生成，得到满的分次代数同态 $\operatorname{Sym}({\mathfrak{g}})\to\operatorname{gr} U({\mathfrak{g}})$。

> [!IMPORTANT] 定理 14.10（Poincaré–Birkhoff–Witt）
> 设 $k$ 为任意域，${\mathfrak{g}}$ 为 $k$ 上任意李代数，$\{x_i\}_{i\in I}$ 为全序基。则有序单项式 $x_{i_1}x_{i_2}\cdots x_{i_n}$（$i_1\le\cdots\le i_n$，$n\ge0$）构成 $U({\mathfrak{g}})$ 的基；等价地，$\operatorname{Sym}({\mathfrak{g}})\to\operatorname{gr} U({\mathfrak{g}})$ 是分次代数同构。

**证明要点.** **张成**：任一单项式可借 $x_ix_j=x_jx_i+[x_i,x_j]$ 交换相邻字母排成有序，代价是次数更低的项，对次数与逆序数归纳即得。**线性无关**：只需构造线性映射 $\phi\colon T({\mathfrak{g}})\to\operatorname{Sym}({\mathfrak{g}})$，使 (i) $\phi$ 在有序单项式上取对应的单项式；(ii) $\phi(a(xy-yx-[x,y])b)=0$ 对一切单项式 $a,b$ 与基向量 $x,y$ 成立。于是有序单项式在 $\operatorname{Sym}({\mathfrak{g}})$ 中的像线性无关，它们在 $U({\mathfrak{g}})$ 中也线性无关。对次数 $n$ 归纳定义 $\phi$：$n$ 次单项式写成 $s(X)$，$X$ 有序，$s\in S_n$ 写为相邻对换之积 $s_{j_r}\cdots s_{j_1}$，令 $\phi(s(X))=X-\sum_{m<r}\phi\bigl([\,,]_{j_{m+1}}(s_{j_m}\cdots s_{j_1}X)\bigr)$，其中 $[\,,]_j$ 把第 $j,j+1$ 位的两个字母换成它们的括号，所得为 $n-1$ 次，$\phi$ 已有定义。需验证结果与对换分解的选取无关：由 $S_n$ 的 Coxeter 展示（第 13.3 节），只需检查三类关系。$s_j^2=1$ 对应反对称性 $[a,b]=-[b,a]$；$|j-k|\ge2$ 时 $s_js_k=s_ks_j$ 对应 $n-1$ 次的性质 (ii)；辫关系 $s_js_{j+1}s_j=s_{j+1}s_js_{j+1}$ 对应 Jacobi 恒等式。$X$ 有重复字母时 $s$ 的选取不唯一，由 $[x,x]=0$ 处理。构造本身即保证 (ii) 在 $n$ 次成立。 $\blacksquare$

> [!IMPORTANT] 推论 14.11
> (1) $\iota$ 单射；$U({\mathfrak{g}})$ 没有零因子；$\dim{\mathfrak{g}}<\infty$ 时 $U({\mathfrak{g}})$ 左、右 Noether。(2) 若 ${\mathfrak{g}}={\mathfrak{a}}\oplus{\mathfrak{b}}$ 为两个子代数的线性直和，则乘法 $U({\mathfrak{a}})\otimes U({\mathfrak{b}})\to U({\mathfrak{g}})$ 是线性同构，$U({\mathfrak{g}})$ 是自由右 $U({\mathfrak{b}})$-模。(3) 设 $\operatorname{char} k=0$。对称化映射 $\sigma\colon\operatorname{Sym}({\mathfrak{g}})\to U({\mathfrak{g}})$，$y_1\cdots y_n\mapsto\frac1{n!}\sum_{s\in S_n}y_{s(1)}\cdots y_{s(n)}$ 是 ${\mathfrak{g}}$-等变的线性同构，从而 $Z(U({\mathfrak{g}}))\cong\operatorname{Sym}({\mathfrak{g}})^{{\mathfrak{g}}}$（作为滤过向量空间；$\sigma$ 一般不保持乘法）。

**证明.** (1) 若 $a,b\neq0$ 的首项分别在 $\operatorname{gr}_m,\operatorname{gr}_n$ 中，其乘积是多项式环中两个非零元之积，不为零，故 $ab\notin U_{m+n-1}$。$\operatorname{gr} U({\mathfrak{g}})$ 是有限多个变元的多项式环，由 Hilbert 基定理是 Noether 的，滤过环的标准论证把这一性质传给 $U({\mathfrak{g}})$。(2) 取 ${\mathfrak{a}}$ 的基排在 ${\mathfrak{b}}$ 的基之前。(3) $\operatorname{ad}_x$ 在 $\operatorname{Sym}({\mathfrak{g}})$ 与 $U({\mathfrak{g}})$ 上都作用为导子，$\sigma$ 与之交换；$y_1\cdots y_n$ 的各种排序在 $U_n/U_{n-1}$ 中相同，故 $\operatorname{gr}\sigma$ 就是 PBW 同构，$\sigma$ 是同构。 $\blacksquare$

#### 例 14.12（Weyl 代数与 ${\mathfrak{sl}}_2$）

  Heisenberg 李代数 ${\mathfrak{h}}_3=\mathrm{span}(p,q,c)$，$[p,q]=c$，$c$ 为中心。按展示，$U({\mathfrak{h}}_3)/(c-1)=k\langle p,q\rangle/(pq-qp-1)$ 就是 **Weyl 代数**（Weyl algebra）$A_1$。由 PBW，$U({\mathfrak{h}}_3)$ 是以 $q^bp^a$ 为基的自由 $k[c]$-模，故 $A_1$ 以 $q^bp^a$ 为基。特征 $0$ 时 $p\mapsto\frac{d}{dx}$、$q\mapsto x$ 使 $A_1$ 忠实地作用于 $k[x]$，$A_1$ 即多项式系数微分算子代数。对 ${\mathfrak{sl}}_2$，PBW 基为 $f^ah^be^c$；特征 $0$ 时可以证明 $Z(U({\mathfrak{sl}}_2))=k[C]$。

### 14.2.2 Hopf 结构、本原元与 BCH 公式的证明

$x\mapsto x\otimes1+1\otimes x$ 是李代数同态 ${\mathfrak{g}}\to(U({\mathfrak{g}})\otimes U({\mathfrak{g}}))_{\mathrm{Lie}}$（交叉项交换），$x\mapsto0$ 是到 $k$ 的同态，$x\mapsto-x$ 是到 $(U({\mathfrak{g}})^{\mathrm{op}})_{\mathrm{Lie}}$ 的同态。由泛性质得代数同态 $\Delta\colon U({\mathfrak{g}})\to U({\mathfrak{g}})\otimes U({\mathfrak{g}})$、$\varepsilon\colon U({\mathfrak{g}})\to k$ 与反同态 $S\colon U({\mathfrak{g}})\to U({\mathfrak{g}})$，满足

$$
\Delta(x)=x\otimes1+1\otimes x,\qquad\varepsilon(x)=0,\qquad S(x)=-x\qquad(x\in{\mathfrak{g}}).
$$

余结合律、余单位律在生成元上成立，故处处成立；对极公理 $m(S\otimes\mathrm{id})\Delta=\eta\varepsilon$ 在生成元上成立，且满足它的元素对乘法封闭（若 $\Delta u=\sum u'\otimes u''$，则 $\sum S(v')S(u')u''v''=\varepsilon(u)\varepsilon(v)$），另一侧 $m(\mathrm{id}\otimes S)\Delta=\eta\varepsilon$ 同理。所以 $U({\mathfrak{g}})$ 是余交换 Hopf 代数（公理见第 15.2 节）。$\Delta$ 给出张量积表示 $x(v\otimes w)=xv\otimes w+v\otimes xw$，$\varepsilon$ 给出平凡表示，$S$ 给出对偶表示 $(xf)(v)=-f(xv)$；${\mathfrak{g}}$ 的有限维表示范畴由此成为带对偶的对称幺半范畴（卷一第 12 章）。满足 $\Delta u=u\otimes1+1\otimes u$ 的元素称为**本原元**（primitive element），记其全体为 $\operatorname{Prim}U({\mathfrak{g}})$。

> [!IMPORTANT] 引理 14.13（本原元）
> 设 $\operatorname{char} k=0$，则 $\operatorname{Prim}U({\mathfrak{g}})={\mathfrak{g}}$。

**证明.** 先看 $\operatorname{Sym}({\mathfrak{g}})$，其余乘法同样由 $\Delta x=x\otimes1+1\otimes x$ 确定，并保持次数。本原元的各齐次分量仍是本原元。对 $f\in\operatorname{Sym}^n({\mathfrak{g}})$，复合 $m\circ\Delta$ 是把 $x\mapsto2x$ 的代数自同态，故 $m\Delta(f)=2^nf$；若 $f$ 本原，则 $m\Delta(f)=2f$，于是 $(2^n-2)f=0$；特征 $0$ 时 $n\neq1$ 蕴含 $2^n-2\neq0$，故 $f=0$。故 $\operatorname{Prim}\operatorname{Sym}({\mathfrak{g}})={\mathfrak{g}}$。

  再证对称化 $\sigma$ 是余代数同构，即 $\Delta\sigma=(\sigma\otimes\sigma)\Delta$。在 $U({\mathfrak{g}})$ 中 $\Delta(y_{s(1)}\cdots y_{s(n)})=\sum_{A\subseteq\{1,\dots,n\}}y^{(s)}_A\otimes y^{(s)}_{A^c}$，其中 $y^{(s)}_A$ 是 $y_a$（$a\in A$）按它们在该单项式中出现的顺序之积。$s$ 取遍 $S_n$ 时，$A$ 与 $A^c$ 上的诱导顺序取遍 $S_A\times S_{A^c}$，且每对出现的次数相同。对 $s$ 取平均得 $\Delta\sigma(y_1\cdots y_n)=\sum_A\sigma(y_A)\otimes\sigma(y_{A^c})$，右端正是 $(\sigma\otimes\sigma)\Delta(y_1\cdots y_n)$。由推论 14.11(3)，$\sigma$ 与 $\sigma\otimes\sigma$ 都是双射，于是 $u$ 本原当且仅当 $\sigma^{-1}(u)$ 本原，当且仅当 $u\in\sigma({\mathfrak{g}})={\mathfrak{g}}$。 $\blacksquare$

特征 $p>0$ 时结论不成立：对 $0\neq x\in{\mathfrak{g}}$，$\Delta(x^p)=(x\otimes1+1\otimes x)^p=x^p\otimes1+1\otimes x^p$（二项式系数 $\binom pi$，$0<i<p$，在 $k$ 中为零），而由 PBW，$x^p\notin{\mathfrak{g}}$。

**定理 14.5 的证明.** 令 $V={\mathbb{Q}} x\oplus{\mathbb{Q}} y$，$L=L(x,y)$。包含 $L\subseteq T(V)$ 诱导代数同态 $U(L)\to T(V)$；$V\subseteq L$ 诱导 $T(V)\to U(L)$。两个复合都是在生成元 $V$ 上为恒等的代数同态，故 $U(L)\cong T(V)={\mathbb{Q}}\langle x,y\rangle$，且 $U(L)$ 的余乘法对应于使 $x,y$ 本原的代数同态 $\Delta$。$\Delta$ 保持总次数，延拓到完备化。因 $x\otimes1$ 与 $1\otimes x$ 交换，$\Delta(e^x)=e^{x\otimes1}e^{1\otimes x}=e^x\otimes e^x$，同理 $\Delta(e^y)=e^y\otimes e^y$，于是 $Z=e^xe^y$ 满足 $\Delta Z=Z\otimes Z$。$Z\otimes1$ 与 $1\otimes Z$ 交换，故
  
$$
\Delta(\log Z)=\log\bigl((Z\otimes1)(1\otimes Z)\bigr)=\log Z\otimes1+1\otimes\log Z .
$$

  所以 $H=\log Z$ 的每个齐次分量 $H_n$ 都是 $U(L)$ 中的本原元，由引理 14.13，$H_n\in L$。 $\blacksquare$

### 14.2.3 ${\mathfrak{sl}}_2$ 有限维表示的完整分类

记 ${\mathfrak{sl}}_2={\mathfrak{sl}}_2({\mathbb{C}})$ 的基为 $e,h,f$（$[h,e]=2e$，$[h,f]=-2f$，$[e,f]=h$）。对 ${\mathfrak{sl}}_2$-模 $V$，$V_m$ 为 $h$ 的 $m$-特征空间，$V^{(m)}$ 为广义特征空间。由 $he=e(h+2)$，$e$ 把 $V^{(m)}$ 映入 $V^{(m+2)}$，$f$ 把 $V^{(m)}$ 映入 $V^{(m-2)}$。

> [!IMPORTANT] 引理 14.14
> 若 $ev=0$，则对 $k\ge1$ 有 $ef^kv=kf^{k-1}(h-k+1)v$，从而 $e^kf^kv=k!\,h(h-1)\cdots(h-k+1)v$。

**证明.** $k=1$ 时 $efv=fev+hv=hv$。设 $k-1$ 时成立，则 $ef^kv=f\,ef^{k-1}v+hf^{k-1}v=f^{k-1}\bigl((k-1)(h-k+2)+h-2(k-1)\bigr)v=kf^{k-1}(h-k+1)v$。又 $e(hv)=(h-2)ev=0$，$h$ 保持 $\operatorname{ker} e$，对 $k$ 归纳得第二式。 $\blacksquare$

> [!IMPORTANT] 定理 14.15（${\mathfrak{sl}}_2$ 有限维表示的分类）
> 1. 对每个 $n\ge0$，存在唯一的 $n+1$ 维不可约表示 $V(n)$，它有基 $v_0,\dots,v_n$ 使 $hv_j=(n-2j)v_j$，$fv_j=(j+1)v_{j+1}$，$ev_j=(n-j+1)v_{j-1}$；有限维不可约表示都同构于某个 $V(n)$。
> 2. 每个有限维表示 $V$ 都同构于 $\bigoplus_nV(n)^{\oplus m_n}$，$h$ 在 $V$ 上可对角化且特征值为整数，$m_n=\dim V_n-\dim V_{n+2}$。
> 3. 特征标 $\chi_V(q)=\sum_m\dim V_m\,q^m\in{\mathbb{Z}}[q,q^{-1}]$ 决定 $V$，且 $\chi_{V(n)}=q^n+q^{n-2}+\cdots+q^{-n}=[n+1]_q$。
> 4. （Clebsch–Gordan）$V(m)\otimes V(n)\cong\bigoplus_{i=0}^{\min(m,n)}V(m+n-2i)$。

**证明.** (1) 有限维不可约表示的分类、唯一性与基 $v_0,\dots,v_n$ 的作用公式直接调用第 13 章引理 13.27。存在性由 ${\mathbb{C}}[x,y]_n$ 实现：$e=x\partial_y$、$f=y\partial_x$、$h=x\partial_x-y\partial_y$ 给出 ${\mathfrak{sl}}_2$-作用（第 13.1 节），$v_j=\binom nj x^{n-j}y^j$ 满足上述公式。按这些公式作用的 $n+1$ 维模不可约：非零子模是 $h$-稳定的，含某个 $v_j$（诸 $n-2j$ 互异），反复作用 $e$（系数 $n-j+1\neq0$）得 $v_0$，再作用 $f$ 得全部 $v_j$。

  (2) $C=ef+fe+\frac12h^2$ 在 $U({\mathfrak{sl}}_2)$ 中居中心（如 $[e,ef]=eh$、$[e,fe]=he$、$[e,\frac12h^2]=-eh-he$），在 $V(n)$ 上作用为 $\frac12n(n+2)$（在 $v_0$ 上计算），不同的 $n$ 给出不同的值。$V$ 是 $C$ 的广义特征空间之直和，各项为子模；任取其一 $W\neq0$，其合成因子都是 $V(n)$，$n$ 固定。设合成因子个数为 $r$，则 $h$ 在 $W$ 上的广义特征值为 $n,n-2,\dots,-n$，各广义特征空间维数为 $r$，$\dim W=r(n+1)$。令 $U=W^{(n)}$，则 $eU=0$，$f^{n+1}U=0$，引理 14.14 给出 $h(h-1)\cdots(h-n)$ 在 $U$ 上为零；此多项式无重根，$h|_U$ 可对角化，而唯一的广义特征值是 $n$，故 $h|_U=n$。对 $0\le j\le n$，$e^jf^ju=j!\,n(n-1)\cdots(n-j+1)u$，故 $f^j$ 在 $U$ 上单射。取 $U$ 的基 $u_1,\dots,u_r$，$W_i=\mathrm{span}\{f^ju_i\mid0\le j\le n\}$ 是子模且同构于 $V(n)$；在权 $n-2j$ 处 $f^ju_1,\dots,f^ju_r$ 线性无关，故和 $\sum W_i$ 是直和，维数 $r(n+1)=\dim W$，$W=\bigoplus_iW_i$。$m_n$ 的公式由各 $V(m)$ 的权逐一计数得到。

  (3) $\chi$ 对直和可加，$\chi_{V(n)}$ 的首项是 $q^n$，它们线性无关。(4) $h$ 在 $v\otimes w$ 上作用为权之和，故 $\chi_{V\otimes W}=\chi_V\chi_W$；设 $m\ge n$，$[m+1]_q(q^n+q^{n-2}+\cdots+q^{-n})$ 按 $(q-q^{-1})^{-1}(q^{a}-q^{-a})$ 逐项展开并重排，即得 $\sum_{i=0}^{n}[m+n-2i+1]_q$。 $\blacksquare$

在非交换线性宇宙中，$e$ 在 $V(n)$ 上是一个 $n+1$ 阶幂零 Jordan 块。于是对有限维空间上的幂零算子 $N$，存在使 $e\mapsto N$ 的 ${\mathfrak{sl}}_2$-作用，且在同构意义下唯一：$N$ 的 Jordan 块大小（第 1.1 节）恰好是诸不可约直和项的维数（**Jacobson–Morozov 引理**的 $\mathrm{GL}(V)$ 情形）。

### 14.2.4 Verma 模与不可约商

以下 ${\mathfrak{g}}$ 为复半单李代数，沿用第 13.3 节的记号：Cartan 子代数 ${\mathfrak{h}}$，根系 $\Phi\subseteq{\mathfrak{h}}^*$，正根 $\Phi^+$，单根 $\Delta=\{\alpha_1,\dots,\alpha_r\}$。令 ${\mathfrak{n}}^\pm=\bigoplus_{\alpha\in\Phi^+}{\mathfrak{g}}_{\pm\alpha}$，${\mathfrak{b}}={\mathfrak{h}}\oplus{\mathfrak{n}}^+$（**Borel 子代数**，Borel subalgebra）。取 $e_i\in{\mathfrak{g}}_{\alpha_i}$、$f_i\in{\mathfrak{g}}_{-\alpha_i}$ 使 $(e_i,h_i,f_i)$ 为 ${\mathfrak{sl}}_2$-三元组，$h_i=\alpha_i^\vee$，记其张成的子代数为 $\mathfrak{s}_i\cong{\mathfrak{sl}}_2$。由第 13.3 节，${\mathfrak{n}}^+$ 由 $e_1,\dots,e_r$ 生成。记 $Q^+=\bigoplus_i{\mathbb{Z}}_{\ge0}\alpha_i$，$\mu\le\lambda$ 指 $\lambda-\mu\in Q^+$。${\mathfrak{g}}$-模 $V$ 称为**权模**（weight module），若 $V=\bigoplus_{\mu\in{\mathfrak{h}}^*}V_\mu$，$V_\mu=\{v\mid tv=\mu(t)v,\ \forall t\in{\mathfrak{h}}\}$；此时 ${\mathfrak{g}}_\alpha V_\mu\subseteq V_{\mu+\alpha}$。$0\neq v\in V_\lambda$ 若满足 ${\mathfrak{n}}^+v=0$，称为权 $\lambda$ 的**最高权向量**（highest weight vector）；由最高权向量生成的模称为**最高权模**（highest weight module）。

权模的 ${\mathfrak{h}}$-稳定子空间 $W$ 仍是权模：若 $w=\sum_{j=1}^mw_j\in W$，$w_j\in V_{\mu_j}$，权互异，取 $t\in{\mathfrak{h}}$ 使诸 $\mu_j(t)$ 互异，则 $\prod_{j\ge2}(t-\mu_j(t))w=\prod_{j\ge2}(\mu_1(t)-\mu_j(t))w_1\in W$，故各 $w_j\in W$。

> [!NOTE] 定义 14.16（Verma 模）
> 对 $\lambda\in{\mathfrak{h}}^*$，令 ${\mathbb{C}}_\lambda$ 为一维 ${\mathfrak{b}}$-模（${\mathfrak{n}}^+$ 作用为零，$t\in{\mathfrak{h}}$ 作用为 $\lambda(t)$）。**Verma 模**（Verma module）是 $M(\lambda)=U({\mathfrak{g}})\otimes_{U({\mathfrak{b}})}{\mathbb{C}}_\lambda$，记 $v_\lambda=1\otimes1$。

> [!IMPORTANT] 命题 14.17（Verma 模的结构）
> 1. $\operatorname{Hom}_{\mathfrak{g}}(M(\lambda),V)\cong\{v\in V_\lambda\mid{\mathfrak{n}}^+v=0\}$，$\varphi\mapsto\varphi(v_\lambda)$；每个最高权为 $\lambda$ 的最高权模都是 $M(\lambda)$ 的商。
> 2. $U({\mathfrak{n}}^-)\to M(\lambda)$，$u\mapsto uv_\lambda$ 是线性同构。$M(\lambda)$ 是权模，权集为 $\lambda-Q^+$，$\dim M(\lambda)_{\lambda-\beta}=p(\beta)$，其中 **Kostant 分拆函数**（Kostant partition function）$p(\beta)$ 是把 $\beta$ 写成正根的非负整系数组合 $\sum_{\alpha\in\Phi^+}k_\alpha\alpha$ 的方式数，特别地 $\dim M(\lambda)_\lambda=1$。
> 3. $M(\lambda)$ 有唯一的极大真子模 $N(\lambda)$，从而有唯一的不可约商 $L(\lambda)=M(\lambda)/N(\lambda)$；每个最高权为 $\lambda$ 的最高权模都以 $L(\lambda)$ 为商；$L(\lambda)\cong L(\mu)$ 当且仅当 $\lambda=\mu$。

**证明.** (1) 是张量–同态伴随 $\operatorname{Hom}_{U({\mathfrak{g}})}(U({\mathfrak{g}})\otimes_{U({\mathfrak{b}})}{\mathbb{C}}_\lambda,V)\cong\operatorname{Hom}_{U({\mathfrak{b}})}({\mathbb{C}}_\lambda,V)$，即诱导是限制的左伴随（卷一第 6 章，对照第 3.2 节 Frobenius 互反律）。(2) 由推论 14.11(2)，$U({\mathfrak{g}})\cong U({\mathfrak{n}}^-)\otimes U({\mathfrak{b}})$ 作为 $(U({\mathfrak{n}}^-),U({\mathfrak{b}}))$-双模，故 $M(\lambda)\cong U({\mathfrak{n}}^-)\otimes{\mathbb{C}}_\lambda$。$U({\mathfrak{n}}^-)$ 的 PBW 基 $\prod_{\alpha\in\Phi^+}f_\alpha^{k_\alpha}$（$f_\alpha\in{\mathfrak{g}}_{-\alpha}$）的权为 $-\sum k_\alpha\alpha$，计数即得。(3) 真子模 $Y$ 是权模且 $Y_\lambda=0$（否则含 $v_\lambda$ 而等于 $M(\lambda)$）。全体真子模之和的 $\lambda$-权空间仍为零，故仍是真子模，即唯一的极大真子模。若 $V=M(\lambda)/K$ 为最高权模，$K\subseteq N(\lambda)$，故 $V\twoheadrightarrow L(\lambda)$。$L(\lambda)$ 的权都 $\le\lambda$，由 $L(\lambda)\cong L(\mu)$ 得 $\mu\le\lambda\le\mu$。 $\blacksquare$

#### 例 14.18（${\mathfrak{sl}}_2$ 的 Verma 模）

  ${\mathfrak{g}}={\mathfrak{sl}}_2$，${\mathfrak{h}}^*\cong{\mathbb{C}}$（$\lambda\leftrightarrow\lambda(h)$）。$M(\lambda)$ 有基 $v_j=f^jv_\lambda$（$j\ge0$），$hv_j=(\lambda-2j)v_j$，$fv_j=v_{j+1}$，由引理 14.14，$ev_j=j(\lambda-j+1)v_{j-1}$。若 $\lambda\notin{\mathbb{Z}}_{\ge0}$，则 $j\ge1$ 时 $ev_j\neq0$；非零子模是权模，含某个 $v_j$，反复作用 $e$ 得到 $v_0$，所以 $M(\lambda)=L(\lambda)$ 不可约。若 $\lambda=n\in{\mathbb{Z}}_{\ge0}$，则 $ev_{n+1}=0$，$v_{n+1}$ 是权 $-n-2$ 的最高权向量，由命题 14.17(1) 得 $M(-n-2)\to M(n)$，其像为 $\mathrm{span}\{v_j\mid j>n\}$。相应的商有基 $v_0,\dots,v_n$，同构于不可约的 $V(n)$，故这个像是极大真子模，即 $N(n)\cong M(-n-2)$，$L(n)\cong V(n)$。子模 $M(-n-2)$ 在 $M(n)$ 中没有补：补必含权 $n$ 的非零向量，即 $v_0$ 的倍数，而 $v_0$ 生成整个 $M(n)$。这说明 Weyl 完全可约定理（第 13.2 节）中有限维的条件不能去掉。

### 14.2.5 BGG 范畴 $\mathcal{O}$ 与 BGG 互反律

为了系统研究 Verma 模、有限维模及其之间的非分裂扩张，Bernstein–Gelfand–Gelfand 引入了如下满子范畴。

> [!NOTE] 定义 14.19（BGG 范畴 $\mathcal{O}$）
> 设 ${\mathfrak{g}} = {\mathfrak{n}}^- \oplus {\mathfrak{h}} \oplus {\mathfrak{n}}^+$ 为复半单李代数的三角分解。**BGG 范畴 $\mathcal{O}$**（BGG category $\mathcal{O}$）由满足以下三条的 $U({\mathfrak{g}})$-模 $M$ 组成：
>
> 1. $M$ 是有限生成 $U({\mathfrak{g}})$-模；
> 2. $M$ 作为 ${\mathfrak{h}}$-模半单，即 $M = \bigoplus_{\mu \in {\mathfrak{h}}^*} M_\mu$；
> 3. $M$ 局部 $U({\mathfrak{n}}^+)$-有限，即对每个 $v \in M$ 有 $\dim_{\mathbb{C}} U({\mathfrak{n}}^+)v < \infty$。

所有有限维模、Verma 模 $M(\lambda)$ 与不可约最高权模 $L(\lambda)$ 均属于 $\mathcal{O}$。$\mathcal{O}$ 对子模、商模、有限直和以及与有限维模作张量积封闭，并且每个 $M \in \mathcal{O}$ 的权空间皆有限维、长度有限（既是 Noether 又是 Artin 阿贝尔范畴）。由 **Harish-Chandra 同态** $Z(U({\mathfrak{g}})) \xrightarrow{\sim} \operatorname{Sym}({\mathfrak{h}})^W$（关于移位 Weyl 作用 $w \cdot \lambda \coloneqq w(\lambda + \rho) - \rho$，使得 $Z(U({\mathfrak{g}}))$ 在 $M(\lambda)$ 与 $M(\mu)$ 上有相同中心特征标 $\chi_\lambda = \chi_\mu$ 当且仅当 $\mu \in W \cdot \lambda$），范畴 $\mathcal{O}$ 按广义中心特征标直和分解为 $\mathcal{O} = \bigoplus_\chi \mathcal{O}_\chi$，每个直和项 $\mathcal{O}_{\chi_\lambda}$ 仅有有限个单对象 $\{L(w \cdot \lambda) : w \in W\}$；当 $\lambda$ 为整权时 $\mathcal{O}_{\chi_\lambda}$ 本身即构成不可分解的**块**（block），一般情形还需按根格 ${\mathbb{Z}}\Phi$ 的陪集进一步拆分为块。此外，每个 $L(\lambda)$ 在 $\mathcal{O}$ 中存在唯一的不可分解投射覆盖 $P(\lambda) \twoheadrightarrow L(\lambda)$，故 $\mathcal{O}$ 具有足够多投射对象。

> [!IMPORTANT] 定理 14.20（BGG 互反律）
> 对每个 $\lambda \in {\mathfrak{h}}^*$，不可分解投射模 $P(\lambda) \in \mathcal{O}$ 拥有有限长的 **Verma 旗**（标准滤链）$0 = F_0 \subset F_1 \subset \cdots \subset F_k = P(\lambda)$，使各逐次商 $F_i/F_{i-1} \cong M(\mu_i)$。记 $M(\mu)$ 在 $P(\lambda)$ 的 Verma 旗中出现的重数为 $(P(\lambda) : M(\mu))$，记 $L(\lambda)$ 在 $M(\mu)$ 的合成列中出现的重数为 $[M(\mu) : L(\lambda)]$。则二者与旗或合成列的选取无关，且满足 **BGG 互反律**（BGG reciprocity）：
>
> $$
> (P(\lambda) : M(\mu)) = [M(\mu) : L(\lambda)].
> $$

证明从略（关键是利用 $\mathcal{O}$ 上的反变正合对偶函子 $M \mapsto M^\vee$ 保持单对象 $L(\lambda)^\vee \cong L(\lambda)$，结合 $\operatorname{Ext}^1_{\mathcal{O}}(M(\mu), M(\nu)^\vee) = 0$，由同调维数计算 $\dim \operatorname{Hom}_{\mathcal{O}}(P(\lambda), M(\mu)^\vee)$ 得到左右两边的相等）。

#### 例 14.21（${\mathfrak{sl}}_2$ 主块 $\mathcal{O}_0$）

  对 ${\mathfrak{g}} = {\mathfrak{sl}}_2$，与平凡表示 $L(0)$ 具有相同广义中心特征标 $\chi_0$ 的主块 $\mathcal{O}_0$ 含两个单对象 $L(0)$ 与 $L(-2) = M(-2)$，以及非分裂短正合列 $0 \to M(-2) \to M(0) \to L(0) \to 0$。由于 $0$ 在 $W \cdot 0 = \{0, -2\}$ 中极大，$M(0)$ 在 $\mathcal{O}_0$ 中投射，即 $P(0) = M(0)$，对应 $(P(0):M(0)) = 1 = [M(0):L(0)]$ 与 $(P(0):M(-2)) = 0 = [M(-2):L(0)]$；而 $L(-2)$ 的投射覆盖 $P(-2)$ 位于非分裂正合列 $0 \to M(0) \to P(-2) \to M(-2) \to 0$ 中，其 Verma 旗重数 $(P(-2):M(-2)) = (P(-2):M(0)) = 1$ 恰与合成重数 $[M(-2):L(-2)] = [M(0):L(-2)] = 1$ 一致，且 Casimir 元 $C = ef + fe + \frac12 h^2$ 在 $P(-2)$ 上满足 $C \ne 0$ 而 $C^2 = 0$，可见 $P(-2)$ 仅具有广义中心特征标 $\chi_0$。对一般半单李代数，合成重数 $[M(w \cdot 0) : L(y \cdot 0)]$ 由第 15.3 节 Kazhdan–Lusztig 多项式在 $q = 1$ 处的值给出（Kazhdan–Lusztig 猜想，由 Beilinson–Bernstein 局部化与 $D$-模理论证明）。

## 14.3 最高权理论与紧李群

本节 ${\mathfrak{g}}$ 仍为复半单李代数，$(\cdot,\cdot)$ 为 Killing 型诱导的 ${\mathfrak{h}}^*$ 上的型，它在根的实张成 $E$ 上正定（第 13.3 节）；$W$ 为 Weyl 群，$\ell$ 为长度函数。

### 14.3.1 权格与最高权分类定理

> [!NOTE] 定义 14.22（权格与支配整权）
> **整权格**（weight lattice）$P=\{\lambda\in{\mathfrak{h}}^*\mid\langle\lambda,\alpha^\vee\rangle\in{\mathbb{Z}},\ \forall\alpha\in\Phi\}$，**根格**（root lattice）$Q={\mathbb{Z}}\Phi\subseteq P$。**基本权**（fundamental weight）$\omega_1,\dots,\omega_r$ 由 $\langle\omega_i,\alpha_j^\vee\rangle=\delta_{ij}$ 定义，$P=\bigoplus_i{\mathbb{Z}}\omega_i$。**支配整权**（dominant integral weight）的集合为 $P^+=\bigoplus_i{\mathbb{Z}}_{\ge0}\omega_i=\{\lambda\in P\mid\langle\lambda,\alpha_i^\vee\rangle\ge0,\ \forall i\}$。$\lambda=\sum_ic_i\omega_i$ 的坐标 $(c_1,\dots,c_r)$ 称为 Dynkin 标号。

由于诸 $\alpha^\vee$ 是 $\alpha_i^\vee$ 的整系数组合（余根构成以 $\alpha_i^\vee$ 为单根的根系），$P$ 只需对单根检验。$\alpha_i=\sum_ja_{ij}\omega_j$（$a_{ij}$ 为 Cartan 矩阵），故 $[P:Q]=|\det(a_{ij})|$。$s_i$ 置换 $\Phi^+\setminus\{\alpha_i\}$ 而 $s_i\alpha_i=-\alpha_i$，故 $\rho=\frac12\sum_{\alpha\in\Phi^+}\alpha$ 满足 $s_i\rho=\rho-\alpha_i$，即 $\langle\rho,\alpha_i^\vee\rangle=1$，$\rho=\sum_i\omega_i$。对 ${\mathfrak{sl}}_{n+1}$，${\mathfrak{h}}$ 为迹零对角矩阵，$\alpha_i=\varepsilon_i-\varepsilon_{i+1}$，$\omega_i=\varepsilon_1+\cdots+\varepsilon_i$（模 $\varepsilon_1+\cdots+\varepsilon_{n+1}=0$），$P/Q\cong{\mathbb{Z}}/(n+1)$。

> [!IMPORTANT] 命题 14.23（有限维模的权）
> 有限维 ${\mathfrak{g}}$-模 $V$ 是权模，其权都属于 $P$，且对 $w\in W$ 有 $\dim V_\mu=\dim V_{w\mu}$。

**证明.** 对每个 $i$，$V$ 是有限维 $\mathfrak{s}_i$-模，由定理 14.15(2)，$h_i$ 可对角化且特征值为整数。$h_1,\dots,h_r$ 是 ${\mathfrak{h}}$ 的基且两两交换，可同时对角化，且 $\mu(h_i)=\langle\mu,\alpha_i^\vee\rangle\in{\mathbb{Z}}$。只需对 $s_i$ 证明 $W$-不变性。不妨 $m=\langle\mu,\alpha_i^\vee\rangle\ge0$。$N=\bigoplus_{k\in{\mathbb{Z}}}V_{\mu+k\alpha_i}$ 是 $\mathfrak{s}_i$-子模，$h_i$ 在 $V_{\mu+k\alpha_i}$ 上作用为 $m+2k$，故 $V_\mu$ 与 $V_{s_i\mu}=V_{\mu-m\alpha_i}$ 分别是 $N$ 中 $h_i$ 的 $m$ 与 $-m$ 特征空间。在每个 $V(n)$ 中 $f^m\colon V(n)_m\to V(n)_{-m}$ 是双射，故 $\dim V_\mu=\dim V_{s_i\mu}$。 $\blacksquare$

> [!IMPORTANT] 定理 14.24（最高权定理）
> 1. 有限维不可约 ${\mathfrak{g}}$-模 $V$ 有在相差纯量意义下唯一的最高权向量，其权 $\lambda\in P^+$，$V$ 的权都 $\le\lambda$，$\dim V_\lambda=1$，且 $V\cong L(\lambda)$。
> 2. 对 $\lambda\in P^+$，$L(\lambda)$ 是有限维的。
>
>   因此 $\lambda\mapsto L(\lambda)$ 是 $P^+$ 到有限维不可约模同构类的双射；结合 Weyl 完全可约定理，每个有限维模同构于 $\bigoplus_{\lambda\in P^+}L(\lambda)^{\oplus m_\lambda}$，重数 $m_\lambda$ 唯一。

**证明.** (1) 取 $t_0\in{\mathfrak{h}}$ 使 $\alpha_i(t_0)=1$（$i=1,\dots,r$），则 $P$ 中元素在 $t_0$ 处取有理值。在 $V$ 的有限个权中取 $\lambda$ 使 $\lambda(t_0)$ 最大，则 $\lambda+\alpha_i$ 不是权，$e_iV_\lambda=0$，$V_\lambda$ 中非零向量都是最高权向量。$V$ 不可约，由任一非零向量生成，故是 $M(\lambda)$ 的不可约商，$V\cong L(\lambda)$，权 $\le\lambda$ 与 $\dim V_\lambda=1$ 由命题 14.17 得到。最高权向量 $v$ 生成的 $\mathfrak{s}_i$-模有限维，$v$ 在其中的 $h_i$-特征值 $\langle\lambda,\alpha_i^\vee\rangle$ 是其中某个不可约成分的最高权，由定理 14.15，它是非负整数，故 $\lambda\in P^+$。若 $v'$ 是权 $\lambda'$ 的最高权向量，$V=U({\mathfrak{n}}^-)v'$ 的权都 $\le\lambda'$，于是 $\lambda\le\lambda'\le\lambda$。

  (2) 记 $v=v_\lambda\in L(\lambda)$，$m_i=\langle\lambda,\alpha_i^\vee\rangle\in{\mathbb{Z}}_{\ge0}$。**第一步**：$w=f_i^{m_i+1}v=0$。对 $j\neq i$，$\alpha_j-\alpha_i$ 既非根也非零，$[e_j,f_i]=0$，$e_jw=f_i^{m_i+1}e_jv=0$；由引理 14.14，$e_iw=(m_i+1)f_i^{m_i}(h_i-m_i)v=0$。若 $w\neq0$，它是权 $\lambda-(m_i+1)\alpha_i$ 的最高权向量，生成的子模的权都 $\le\lambda-(m_i+1)\alpha_i$，是真子模，与不可约矛盾。**第二步**：固定 $i$，令 $L'$ 为 $L(\lambda)$ 中落在某个有限维 $\mathfrak{s}_i$-子模中的向量之集。它是子空间；若 $F$ 是有限维 $\mathfrak{s}_i$-稳定子空间，则由 $y(xu)=[y,x]u+x(yu)$，${\mathfrak{g}} F$ 也是，故 $L'$ 是 ${\mathfrak{g}}$-子模。由第一步与引理 14.14，$\mathrm{span}\{f_i^kv\mid k\le m_i\}$ 是 $\mathfrak{s}_i$-稳定的，故 $v\in L'$，$L'=L(\lambda)$。**第三步**：命题 14.23 的证明只用到 $V$ 是权模、且每个向量落在有限维 $\mathfrak{s}_i$-子模中（此时 $N$ 是有限维不可约 $\mathfrak{s}_i$-模之和），故 $L(\lambda)$ 的权重数 $W$-不变。**第四步**：$W\mu$ 中使 $t_0$ 值最大的元素是支配的（否则作 $s_i$ 使值增大），故每个权与某个支配权共轭。若 $\mu\in P^+$ 且 $\mu=\lambda-\beta$，$\beta\in Q^+$，则 $(\lambda,\lambda)-(\mu,\mu)=(\lambda+\mu,\beta)\ge0$，这样的 $\mu$ 落在格 $P$ 的有界区域中，只有有限个。所以 $L(\lambda)$ 只有有限个权，每个权空间的维数不超过 $p(\lambda-\mu)$，$\dim L(\lambda)<\infty$。 $\blacksquare$

#### 例 14.25（${\mathfrak{sl}}_{n+1}$ 的基本表示与对称幂）

  $V={\mathbb{C}}^{n+1}$。$\bigwedge^rV$ 的权 $\varepsilon_{i_1}+\cdots+\varepsilon_{i_r}$ 重数均为 $1$，构成一个 $W=S_{n+1}$-轨道，最高者为 $\omega_r$。$\bigwedge^rV$ 含 $L(\omega_r)$ 为直和项，由 $W$-不变性 $L(\omega_r)$ 已含全部权，故 $\bigwedge^rV=L(\omega_r)$。在几何宇宙中，$\operatorname{Sym}^kV={\mathbb{C}}[x_1,\dots,x_{n+1}]_k$，$E_{i,i+1}$ 作用为 $x_i\partial_{x_{i+1}}$，权向量是单项式，被所有 $x_i\partial_{x_{i+1}}$ 零化的单项式只有 $x_1^k$；每个不可约直和项含最高权向量，故 $\operatorname{Sym}^kV=L(k\omega_1)$ 不可约。伴随表示是 $L(\theta)$，$\theta=\alpha_1+\cdots+\alpha_n=\omega_1+\omega_n$ 为最高根。对 ${\mathfrak{sl}}_3$：${\mathbb{C}}^3=L(1,0)$，$\bigwedge^2{\mathbb{C}}^3\cong({\mathbb{C}}^3)^*=L(0,1)$，${\mathfrak{sl}}_3=L(1,1)$，$\operatorname{Sym}^2{\mathbb{C}}^3=L(2,0)$。按第 3.3 节，${\mathfrak{gl}}_N$ 在 $({\mathbb{C}}^N)^{\otimes d}$ 中的成分 $S_\lambda{\mathbb{C}}^N$ 恰是最高权为 $\lambda=(\lambda_1\ge\cdots\ge\lambda_N\ge0)$（即 $\sum_i\lambda_i\varepsilon_i$）的不可约表示。

### 14.3.2 Weyl 特征标公式与维数公式

记 ${\mathbb{Z}}[P]$ 为群环，基为 $e^\mu$（$\mu\in P$），$e^\mu e^\nu=e^{\mu+\nu}$，$W$ 自然作用于其上。有限维模的**特征标** $\operatorname{ch}V=\sum_\mu\dim V_\mu\,e^\mu$ 是 $W$-不变的，对直和可加、对张量积可乘。由完全可约性与 $\operatorname{ch}L(\lambda)=e^\lambda+(\text{较低项})$，特征标决定有限维模。${\mathfrak{sl}}_2$ 情形令 $e^{\omega_1}=q$ 即得定理 14.15 的 $\chi_V$。由命题 14.17(2)，

$$
\operatorname{ch}M(\lambda)=e^\lambda\prod_{\alpha\in\Phi^+}(1-e^{-\alpha})^{-1}
$$

（在允许 $\lambda-Q^+$ 方向无穷求和的完备化中）。

> [!IMPORTANT] 定理 14.26（Weyl 特征标公式）
> 对 $\lambda\in P^+$，
>
> $$
> \operatorname{ch}L(\lambda)=\frac{\sum_{w\in W}(-1)^{\ell(w)}e^{w(\lambda+\rho)}}{\sum_{w\in W}(-1)^{\ell(w)}e^{w\rho}},
> $$
>
>   且分母满足 **Weyl 分母公式** $\sum_{w\in W}(-1)^{\ell(w)}e^{w\rho}=e^\rho\prod_{\alpha\in\Phi^+}(1-e^{-\alpha})$。

**证明要点.** 记 $D=e^\rho\prod_{\alpha>0}(1-e^{-\alpha})$。(i) $s_i$ 置换 $\Phi^+\setminus\{\alpha_i\}$ 且 $s_i\rho=\rho-\alpha_i$，故 $s_iD=-D$，$D$ 是 $W$-反不变的，从而 $A=D\cdot\operatorname{ch}L(\lambda)=\sum_\nu c_\nu e^\nu$ 也是：$c_{w\nu}=(-1)^{\ell(w)}c_\nu$；若 $\nu$ 被某个反射固定则 $c_\nu=0$。每个 $W$-轨道恰含一个支配元，故 $A$ 是交错和 $\sum_w(-1)^{\ell(w)}e^{w\nu}$（$\nu$ 严格支配）的组合，且 $c_{\lambda+\rho}=1$。(ii) Casimir 元在最高权为 $\mu$ 的最高权模上作用为 $|\mu+\rho|^2-|\rho|^2$（命题 14.34）。对 $L(\lambda)$ 反复取权最高的向量、用 Verma 模覆盖并取核与余核，可把 $\operatorname{ch}L(\lambda)$ 写成有限和 $\sum_\mu b_\mu\operatorname{ch}M(\mu)$，其中 $b_\lambda=1$，$b_\mu\neq0$ 仅当 $\mu\le\lambda$ 且 $|\mu+\rho|=|\lambda+\rho|$。由 $D\operatorname{ch}M(\mu)=e^{\mu+\rho}$ 得 $A=\sum_\mu b_\mu e^{\mu+\rho}$。(iii) 若 $\nu=\lambda+\rho-\beta$ 严格支配且 $0\neq\beta\in Q^+$，则 $|\lambda+\rho|^2-|\nu|^2=(\lambda+\rho+\nu,\beta)>0$，故 $c_\nu=0$。于是 $A=\sum_w(-1)^{\ell(w)}e^{w(\lambda+\rho)}$。取 $\lambda=0$ 得分母公式。 $\blacksquare$

> [!IMPORTANT] 推论 14.27（Weyl 维数公式）
> 对 $\lambda\in P^+$，$\dim L(\lambda)=\prod_{\alpha\in\Phi^+}\dfrac{\langle\lambda+\rho,\alpha^\vee\rangle}{\langle\rho,\alpha^\vee\rangle}$。

**证明.** 令 $\rho^\vee=\frac12\sum_{\alpha>0}\alpha^\vee$，对实参数 $s$ 用同态 $e^\nu\mapsto e^{s(\nu,\rho^\vee)}$ 求值。分子变为 $\sum_w(-1)^{\ell(w)}e^{s(\lambda+\rho,\,w^{-1}\rho^\vee)}$，对余根系 $\Phi^\vee$（Weyl 群相同）用分母公式，并以 $e^\gamma\mapsto e^{s(\lambda+\rho,\gamma)}$ 求值，得 $\prod_{\alpha>0}2\sinh\frac s2\langle\lambda+\rho,\alpha^\vee\rangle$；分母是 $\lambda=0$ 的情形。二者之比在 $s\to0$ 时趋于所述乘积，而左边趋于 $\dim L(\lambda)$。 $\blacksquare$

对 ${\mathfrak{sl}}_3$，$\Phi^+=\{\alpha_1,\alpha_2,\alpha_1+\alpha_2\}$，$(\alpha_1+\alpha_2)^\vee=\alpha_1^\vee+\alpha_2^\vee$，$\lambda=a\omega_1+b\omega_2$ 时

$$
\dim L(a,b)=\tfrac12(a+1)(b+1)(a+b+2),
$$

依次得 $\dim L(1,0)=3$、$L(1,1)=8$、$L(2,0)=6$、$L(2,1)=15$、$L(3,0)=10$、$L(2,2)=27$。展开 $\prod_{\alpha>0}(1-e^{-\alpha})^{-1}=\sum_\beta p(\beta)e^{-\beta}$，特征标公式等价于 **Kostant 重数公式** $\dim L(\lambda)_\mu=\sum_{w\in W}(-1)^{\ell(w)}p\bigl(w(\lambda+\rho)-(\mu+\rho)\bigr)$（约定 $\beta\notin Q^+$ 时 $p(\beta)=0$）。

#### 例 14.28（${\mathfrak{sl}}_3$ 中的 Kostant 计数）

  对 ${\mathfrak{sl}}_3$，$\rho=\alpha_1+\alpha_2$。把 $m\alpha_1+n\alpha_2$（$m,n\ge0$）写成 $\alpha_1,\alpha_2,\alpha_1+\alpha_2$ 的非负整系数组合时，$\alpha_1+\alpha_2$ 的个数 $k$ 可取 $0,\dots,\min(m,n)$，其余系数由 $k$ 决定，故 $p(m\alpha_1+n\alpha_2)=\min(m,n)+1$。$\rho$ 的 $W$-轨道为 $\rho$、$s_1\rho=\alpha_2$、$s_2\rho=\alpha_1$、$s_1s_2\rho=-\alpha_1$、$s_2s_1\rho=-\alpha_2$、$w_0\rho=-\rho$。取伴随表示 $\lambda=\theta=\rho$ 与 $\mu=0$：$w(\lambda+\rho)-\rho=2w\rho-\rho$ 依次为 $\alpha_1+\alpha_2$、$\alpha_2-\alpha_1$、$\alpha_1-\alpha_2$、$-3\alpha_1-\alpha_2$、$-\alpha_1-3\alpha_2$、$-3\rho$，只有第一项属于 $Q^+$，故 $\dim L(1,1)_0=p(\alpha_1+\alpha_2)=2$，与 $\dim{\mathfrak{h}}=2$ 一致。取 $\mu=\alpha_1$，只有 $w=1$ 的项 $p(\alpha_2)=1$ 非零，所以根 $\alpha_1$ 的权空间是一维的。$\lambda$ 增大时 Kostant 公式中的非零项迅速增多且符号交错，第 14.4 节改用 Freudenthal 递推计算重数。

> [!WARNING] 最高权理论中的几个误区
> (1) 特征标只在有限维（半单）范围内决定模。${\mathfrak{sl}}_2$ 中 $\operatorname{ch}M(n)=\operatorname{ch}L(n)+\operatorname{ch}M(-n-2)$，但 $M(n)\not\cong L(n)\oplus M(-n-2)$（例 14.18）；二者之差由非分裂短正合列 $0\to M(-n-2)\to M(n)\to L(n)\to0$ 在 $\operatorname{Ext}^1_{U({\mathfrak{g}})}(L(n),M(-n-2))$ 中的非零类记录。(2) 权重数不必为 $1$：伴随表示零权空间是 ${\mathfrak{h}}$，重数为秩 $r$。(3) Weyl 公式分子中的 $w(\lambda+\rho)$ 一般不是 $L(\lambda)$ 的权，分子与分母相除时有大量相消。(4) 非单连通群只实现部分支配权：$\mathrm{SO}(3)$ 只有 $V(2l)$；连通复半单群 $\tilde G/\Gamma$ 的不可约表示是 $\Gamma$ 作用平凡的 $L(\lambda)$，对伴随群恰为 $\lambda\in P^+\cap Q$。(5) 最高权依赖于正根系的选取；换一组正根，同一个模的最高权变为原最高权的某个 $W$-像。

### 14.3.3 紧李群：极大环面、Weyl 群与 Peter–Weyl 定理

紧李群 $K$ 上有唯一的双不变 Haar 概率测度 $dk$（由左不变的最高次微分形式得到）。对有限维连续表示 $V$ 与任一 Hermite 内积 $B$，$\int_KB(kv,kw)\,dk$ 是 $K$-不变内积，不变子空间的正交补仍不变，所以 $V$ 完全可约（与有限群的 Maschke 定理同理，第 3.1 节）。$\mathrm{SU}(n)$ 紧且单连通，其表示就是 ${\mathfrak{sl}}_n({\mathbb{C}})$ 的表示，这给出 ${\mathfrak{sl}}_n$ 完全可约性的分析证明（**Weyl 酉技巧**）。一般地，每个复半单李代数都有紧实形式，如 $\mathfrak{su}(n)\subseteq{\mathfrak{sl}}_n({\mathbb{C}})$，证明从略。

紧连通交换李群都是环面 $(S^1)^r$（$\exp$ 是满同态，核为格）。紧连通李群 $K$ 中极大的环面称为**极大环面**（maximal torus）$T$，$W(K,T)=N_K(T)/T$ 称为 $K$ 的 Weyl 群。

> [!IMPORTANT] 定理 14.29（极大环面定理）
> 设 $K$ 为紧连通李群，$T$ 为极大环面。(1) $K$ 的每个元素都与 $T$ 中某元素共轭；(2) 任意两个极大环面共轭；(3) $\exp\colon\mathfrak k\to K$ 满射；(4) $W(K,T)$ 有限，忠实地作用于 $\mathfrak t=\operatorname{Lie} T$，并同构于 $(\mathfrak k\otimes{\mathbb{C}},\mathfrak t\otimes{\mathbb{C}})$ 的根系的 Weyl 群；$K$ 上的类函数与 $T$ 上的 $W$-不变函数一一对应。

证明从略。关键困难是 (1)：需证明 $K/T\times T\to K$，$(kT,t)\mapsto ktk^{-1}$ 满射，可用 Lefschetz 不动点定理（$K/T$ 的 Euler 示性数为 $|W|\neq0$）或复化群的极分解与 Cartan 子代数的共轭定理。$K=\mathrm{U}(n)$ 时，$T$ 为对角酉矩阵，(1) 即酉矩阵的谱定理（卷三第 12 章）；正规化 $T$ 的矩阵必置换 $T$ 的公共特征线（坐标轴），故 $N(T)$ 由单项酉矩阵组成，$W=S_n$，$\mathrm{U}(n)$ 上的类函数就是特征值的对称函数。$K=\mathrm{SU}(2)$ 时 $T=\{\mathrm{diag}(z,z^{-1})\}$，$W={\mathbb{Z}}/2$ 由 $\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$ 生成，作用为 $z\mapsto z^{-1}$。$K$ 的不可约表示由特征标格 $X^*(T)=\operatorname{Hom}(T,S^1)$ 中的支配权分类；$K$ 半单单连通时 $X^*(T)=P$。

> [!IMPORTANT] 定理 14.30（Peter–Weyl）
> 设 $K$ 为紧李群，$\widehat K$ 为不可约连续表示的同构类集合，每个 $V\in\widehat K$ 取不变内积与标准正交基 $\{v_i\}$，矩阵系数 $\psi^V_{ij}(k)=\langle v_i,kv_j\rangle$。
>
> 1. （Schur 正交关系）$V\not\cong V'$ 时 $\int_K\psi^V_{ij}\overline{\psi^{V'}_{kl}}\,dk=0$，且 $\int_K\psi^V_{ij}\overline{\psi^V_{kl}}\,dk=\delta_{ik}\delta_{jl}/\dim V$。
> 2. $\{\sqrt{\dim V}\,\psi^V_{ij}\}$ 是 $L^2(K)$ 的标准正交基。等价地，$v\otimes f\mapsto\sqrt{\dim V}\,f(\,\cdot\,v)$ 给出 $K\times K$-等变的等距同构
>
> $$
> \widehat{\bigoplus_{V\in\widehat K}}\ V\otimes V^*\xrightarrow{\ \sim\ }L^2(K),
> $$
>
>     其中 $V$ 承载右平移，$V^*$ 承载左平移。
> 3. 不可约特征标 $\chi_V$ 构成类函数空间 $L^2(K)^K$ 的标准正交基。

**证明要点.** (1) $P=\int_K\rho_{V\otimes V'^*}(k)\,dk$ 是到不变量 $(V\otimes V'^*)^K\cong\operatorname{Hom}_K(V',V)$ 的投影，由 Schur 引理，$V\not\cong V'$ 时为零，$V=V'$ 时是到一维空间 ${\mathbb{C}}\sum_iv_i\otimes v_i^*$ 的正交投影，系数 $1/\dim V$ 由迹得到。(2) 取 $1$ 附近对称的逼近恒等 $h_N$，卷积算子 $B_N\varphi(y)=\int_Kh_N(yz^{-1})\varphi(z)\,dz$ 的核连续，是紧自伴算子，且与右平移交换。由紧自伴算子的谱定理（卷三第 12 章），其非零特征值的特征空间有限维且在右平移下稳定，因而由矩阵系数张成；对连续函数 $\varphi$，$B_N\varphi\to\varphi$ 一致收敛，而连续函数在 $L^2$ 中稠密。(3) 对 $L^2$ 中的类函数，用 (2) 逼近后再对共轭作用取平均。 $\blacksquare$

$K=S^1$ 时 $\widehat K=\{z\mapsto z^n\}$，定理就是 Fourier 级数的完备性（卷三第 9 章）。$K=\mathrm{SU}(2)$ 时 $L^2(\mathrm{SU}(2))\cong\widehat\bigoplus_nV(n)\otimes V(n)^*$，第 $n$ 项贡献 $(n+1)^2$ 个函数，恰是 $S^3$ 上 $n$ 次球谐函数空间的维数。由定理 14.15(3) 取 $q=e^{i\theta}$，$\chi_n(\mathrm{diag}(e^{i\theta},e^{-i\theta}))=\sin((n+1)\theta)/\sin\theta$；Weyl 积分公式对类函数给出 $\int_{\mathrm{SU}(2)}f\,dk=\frac2\pi\int_0^\pi f(\theta)\sin^2\theta\,d\theta$（$f(\theta)$ 指 $f$ 在 $\mathrm{diag}(e^{i\theta},e^{-i\theta})$ 处的值），于是特征标的正交性化为 $\frac2\pi\int_0^\pi\sin((m+1)\theta)\sin((n+1)\theta)\,d\theta=\delta_{mn}$。一般地，紧连通李群上连续类函数 $f$ 的 Weyl 积分公式为 $\int_Kf\,dk=\frac1{|W|}\int_Tf(t)|D(t)|^2\,dt$，其中 $|D(t)|^2=\prod_{\alpha>0}|1-e^{-\alpha}(t)|^2$。结合特征标公式，它把不可约特征标的正交性化为环面上交错和 $\sum_w(-1)^{\ell(w)}e^{w(\lambda+\rho)}$ 的正交性（若 $\rho\notin X^*(T)$，可在使 $\rho$ 成为特征标的二重覆叠环面上计算）。

### 14.3.4 Borel–Weil–Bott 掠影

最高权表示可以实现为齐性空间上线丛的截面。$\mathrm{SL}_2({\mathbb{C}})$ 作用于 ${\mathbb{P}}^1={\mathbb{P}}({\mathbb{C}}^2)$，记 $x_0,x_1$ 为 ${\mathbb{C}}^2$ 上的坐标函数。由第 12.1 节，$n\ge0$ 时 $H^0({\mathbb{P}}^1,{\mathcal{O}}(n))={\mathbb{C}}[x_0,x_1]_n$，$h^1({\mathbb{P}}^1,{\mathcal{O}}(n))=\max(-n-1,0)$。$\mathrm{SL}_2({\mathbb{C}})$ 以 $(g\cdot F)(v)=F(g^{-1}v)$ 作用于 ${\mathbb{C}}[x_0,x_1]_n=\operatorname{Sym}^n(({\mathbb{C}}^2)^*)$。$({\mathbb{C}}^2)^*\cong V(1)$（权为 $\pm1$），$\operatorname{Sym}^nV(1)$ 的权 $n,n-2,\dots,-n$ 各出现一次，故它就是 $V(n)$：

$$
H^0({\mathbb{P}}^1,{\mathcal{O}}(n))\cong V(n)\qquad(n\ge0).
$$

由 Serre 对偶（第 12.1 节），$H^1({\mathbb{P}}^1,{\mathcal{O}}(-n-2))\cong H^0({\mathbb{P}}^1,{\mathcal{O}}(n))^*\cong V(n)$，而 ${\mathcal{O}}(-1)$ 的上同调全为零。

> [!IMPORTANT] 定理 14.31（Borel–Weil–Bott）
> 设 $G$ 为单连通复半单李群，$B\subseteq G$ 为以 ${\mathfrak{b}}$ 为李代数的 Borel 子群，$G/B$ 为射影簇（旗簇）。对 $\lambda\in P$，取 $G$-等变线丛 $\mathcal L_\lambda$，符号约定使 $\lambda$ 支配时有非零整体截面。则：
>
> 1. （Borel–Weil）$\lambda\in P^+$ 时 $H^0(G/B,\mathcal L_\lambda)\cong L(\lambda)^*$，否则为零。
> 2. （Bott）若 $\lambda+\rho$ 被某个反射固定，则全部 $H^i(G/B,\mathcal L_\lambda)=0$；否则有唯一的 $w\in W$ 使 $w(\lambda+\rho)$ 严格支配，此时 $H^i=0$（$i\neq\ell(w)$），且 $H^{\ell(w)}(G/B,\mathcal L_\lambda)\cong L(w(\lambda+\rho)-\rho)^*$。

证明从略；关键是把截面空间等同为诱导模 $\{\varphi\in{\mathbb{C}}[G]\mid\varphi(gb)=\lambda(b)\varphi(g)\}$（$\lambda$ 经 $B\to T$ 视为 $B$ 的特征标，$G$ 以左平移作用），再由 Frobenius 互反律与最高权理论确定这个 $G$-模；Bott 部分则用 ${\mathbb{P}}^1$-纤维化逐个单反射地移动权。$\mathrm{SL}_2$ 时这些 $\varphi$ 恰是 $g$ 的第一列分量的 $n$ 次齐次多项式。在 $\mathrm{SL}_2$ 情形 $G/B={\mathbb{P}}^1$，$\mathcal L_n={\mathcal{O}}(n)$，$\rho=1$：$\lambda=-1$ 时 $\lambda+\rho=0$ 被反射固定，上同调全为零；$\lambda=-n-2$ 时 $s(\lambda+\rho)=n+1$，$\ell(s)=1$，$H^1\cong V(n)^*$，与上面的直接计算一致。

### 14.3.5 非紧实李群表示与 Harish-Chandra $({\mathfrak{g}}, K)$-模

与紧李群（定理 14.30）截然不同，非紧单李群不存在非平凡的有限维酉表示：例如对连续同态 $\rho \colon \mathrm{SL}_2({\mathbb{R}}) \to \mathrm{U}(n)$，共轭关系 $\mathrm{diag}(a, a^{-1})\left(\begin{smallmatrix}1 & t \\ 0 & 1\end{smallmatrix}\right)\mathrm{diag}(a^{-1}, a) = \left(\begin{smallmatrix}1 & a^2 t \\ 0 & 1\end{smallmatrix}\right)$ 在 $a \to 0$ 时结合 $\mathrm{U}(n)$ 的紧性迫使幺幂元落入 $\operatorname{ker}\rho$，从而 $\rho$ 平凡。因此，非紧半单李群的酉表示论本质上是无穷维的。Harish-Chandra 发现，借助极大紧子群 $K$ 的有限向量，可把无穷维分析表示精确转化为纯代数对象。

> [!NOTE] 定义 14.32（Harish-Chandra $({\mathfrak{g}}, K)$-模）
> 设 $G$ 为中心有限的连通实半单李群，$K \subset G$ 为极大紧子群（来自第 13.3 节 Cartan 与 Iwasawa 分解 $G = KAN$），${\mathfrak{g}} = (\operatorname{Lie} G) \otimes_{\mathbb{R}} {\mathbb{C}}$，$\mathfrak{k} = (\operatorname{Lie} K) \otimes_{\mathbb{R}} {\mathbb{C}}$。一个 ${\mathfrak{g}}$-模 $V$ 若同时配有局部有限的连续 $K$-表示结构（即 $V$ 是有限维 $K$-表示的代数直和），满足：(1) $K$-作用的微分与 $\mathfrak{k} \subset {\mathfrak{g}}$ 的作用一致；(2) 对一切 $k \in K$、$X \in {\mathfrak{g}}$、$v \in V$ 有 $k \cdot (X \cdot v) = (\operatorname{Ad}_k X) \cdot (k \cdot v)$，则称为 **$({\mathfrak{g}}, K)$-模**（$({\mathfrak{g}}, K)$-module）。若 $V$ 作为 $U({\mathfrak{g}})$-模有限生成且每个不可约 $K$-表示在 $V$ 中至多出现有限次（**容许性**，admissibility），则称 $V$ 为 **Harish-Chandra 模**（Harish-Chandra module）。

> [!IMPORTANT] 定理 14.33（Harish-Chandra 容许性与代数化定理，陈述）
> 设 $(\pi, \mathcal{H})$ 为 $G$ 在 Hilbert 空间上的不可约酉表示。令 $\mathcal{H}_{K\text{-fin}}$ 为其 $K$-有限向量（生成有限维 $K$-不变子空间的向量）全体。则 $\mathcal{H}_{K\text{-fin}}$ 含于光滑向量空间中，构成不可约的 Harish-Chandra $({\mathfrak{g}}, K)$-模；并且两个不可约酉表示酉等价当且仅当它们的 Harish-Chandra $({\mathfrak{g}}, K)$-模同构。

最小而最具代表性的非紧实单李群是 $G = \mathrm{SL}_2({\mathbb{R}})$，其极大紧子群 $K = \mathrm{SO}(2)$（由 $k_\theta = \left(\begin{smallmatrix}\cos\theta & -\sin\theta \\ \sin\theta & \cos\theta\end{smallmatrix}\right)$ 组成）。在 ${\mathfrak{g}} = {\mathfrak{sl}}_2({\mathbb{C}})$ 中取 Cayley 变换基

$$
\begin{aligned}
    H &= \begin{pmatrix}0 & i \\ -i & 0\end{pmatrix} \in \mathfrak{k}, \\
    E &= \frac12\begin{pmatrix}1 & -i \\ -i & -1\end{pmatrix}, \qquad
    F = \frac12\begin{pmatrix}1 & i \\ i & -1\end{pmatrix},
  \end{aligned}
$$

则 $[H, E] = 2E$、$[H, F] = -2F$、$[E, F] = H$，且 $k_\theta = \exp(i\theta H)$ 在 $H$ 的特征值 $m \in {\mathbb{Z}}$ 空间 $V_m$ 上作用为 $e^{im\theta}$。按 $K$-权集 $\{m : V_m \neq 0\}$（每重数至多为 $1$）与 Casimir 算子特征值，Bargmann 完整分类了 $\mathrm{SL}_2({\mathbb{R}})$ 的全部不可约酉表示：

1. **主系列表示**（principal series）$\mathcal{P}_{\varepsilon, i\tau}$（$\varepsilon \in \{0, 1\}$，$\tau \in {\mathbb{R}}$；经 Iwasawa 分解的抛物诱导 $\operatorname{Ind}_{MAN}^G(\operatorname{sgn}^\varepsilon \otimes |\cdot|^{i\tau} \otimes 1)$ 得到）：$K$-权取遍全部满足 $m \equiv \varepsilon \pmod 2$ 的整数（$\varepsilon = 1, \tau = 0$ 时裂为两个极限离散系列）；
2. **补系列表示**（complementary series）$\mathcal{C}_\nu$（$0 < \nu < 1$）：$K$-权为全部偶数 $2{\mathbb{Z}}$；
3. **离散系列表示**（discrete series）$\mathcal{D}_n^+$ 与 $\mathcal{D}_n^-$（整数 $n \ge 2$，实现为 $L^2(\mathrm{SL}_2({\mathbb{R}}))$ 的不可约闭子表示）：$\mathcal{D}_n^+$ 的 $K$-权为 $n, n+2, n+4, \dots$（最低权向量被 $F$ 零化），$\mathcal{D}_n^-$ 的 $K$-权为 $-n, -n-2, -n-4, \dots$（最高权向量被 $E$ 零化）；另有极限离散系列 $\mathcal{D}_1^\pm$；
4. 平凡表示 ${\mathbb{C}}$（唯一有限维酉表示）。

在紧情形的 Peter–Weyl 定理（定理 14.30）处，$L^2(K)$ 是纯离散直和；对非紧群 $\mathrm{SL}_2({\mathbb{R}})$，Plancherel 分解将 $L^2(\mathrm{SL}_2({\mathbb{R}}))$ 拆为离散系列 $\mathcal{D}_n^\pm$ 的直和加上主系列 $\mathcal{P}_{\varepsilon, i\tau}$ 的连续直积分。将卷六第 3.2 节权 $n\ge2$ 的全纯尖点形式 $f$ 提升为 $F(g)=(ci+d)^{-n}f(g\cdot i)$，其中 $(c,d)$ 是 $g$ 的第二行。按本节的旋转约定，$F(gk_\theta)=e^{-in\theta}F(g)$，故这些提升对应于 $L^2(\Gamma\backslash\mathrm{SL}_2({\mathbb{R}}))$ 尖点离散谱中 $\mathcal D_n^-$ 的最高权向量。同权的非尖点全纯模形式在某个尖点有非零常数项，提升后不平方可积。

## 14.4 符号计算：Freudenthal 重数公式

### 14.4.1 Casimir 元与 Freudenthal 公式

取 ${\mathfrak{h}}$ 关于 Killing 型 $K$ 的标准正交基 $\{x_j\}$，对 $\alpha\in\Phi^+$ 取 $e_\alpha\in{\mathfrak{g}}_\alpha$、$f_\alpha\in{\mathfrak{g}}_{-\alpha}$ 使 $K(e_\alpha,f_\alpha)=1$，则 $[e_\alpha,f_\alpha]=t_\alpha$（第 13.3 节）。基 $\{x_j,e_\alpha,f_\alpha\}$ 的对偶基为 $\{x_j,f_\alpha,e_\alpha\}$，故 Casimir 元为 $\Omega=\sum_jx_j^2+\sum_{\alpha>0}(e_\alpha f_\alpha+f_\alpha e_\alpha)$。

> [!IMPORTANT] 命题 14.34
> $\Omega$ 在最高权为 $\lambda$ 的最高权模上作用为纯量 $(\lambda,\lambda+2\rho)=|\lambda+\rho|^2-|\rho|^2$。

**证明.** 在最高权向量 $v$ 上，$f_\alpha e_\alpha v=0$，$e_\alpha f_\alpha v=t_\alpha v=(\lambda,\alpha)v$；又 $t_\lambda=\sum_j\lambda(x_j)x_j$，故 $\sum_jx_j^2v=\sum_j\lambda(x_j)^2v=(\lambda,\lambda)v$。于是 $\Omega v=(\lambda,\lambda+2\rho)v$；$\Omega$ 居中心而 $v$ 生成该模。 $\blacksquare$

> [!IMPORTANT] 定理 14.35（Freudenthal 重数公式）
> 设 $\lambda\in P^+$，$m(\mu)=\dim L(\lambda)_\mu$。对一切 $\mu\in P$，
>
> $$
> \begin{gathered}
> \bigl(|\lambda+\rho|^2-|\mu+\rho|^2\bigr)\,m(\mu)\\
>     =2\sum_{\alpha\in\Phi^+}\sum_{k\ge1}(\mu+k\alpha,\alpha)\,m(\mu+k\alpha).
> \end{gathered}
> $$
>
>   若 $\mu\neq\lambda$ 是权，则左边系数为正，故可由较高的权递推出 $m(\mu)$。两边关于 $(\cdot,\cdot)$ 都是一次齐次的；${\mathfrak{g}}$ 为单李代数时 $W$-不变内积彼此只差正的常数倍，故可换用任何 $W$-不变内积（如令长根长度平方为 $2$）。

**证明.** 计算 $\Omega$ 在 $V_\mu$（$V=L(\lambda)$）上的迹。左边为 $(\lambda,\lambda+2\rho)m(\mu)$，$\sum_jx_j^2$ 贡献 $(\mu,\mu)m(\mu)$。固定 $\alpha>0$，$e=e_\alpha$、$h=2t_\alpha/(\alpha,\alpha)$、$f=\frac2{(\alpha,\alpha)}f_\alpha$ 构成 ${\mathfrak{sl}}_2$-三元组，$N=\bigoplus_kV_{\mu+k\alpha}$ 是有限维模。断言 $\operatorname{tr}(e_\alpha f_\alpha|_{V_\mu})=\sum_{k\ge0}(\mu+k\alpha,\alpha)m(\mu+k\alpha)$。把 $N$ 分解为不可约成分 $Y\cong V(n)$。若 $Y_\mu\neq0$，它由 $v_j$ 张成，$n-2j=\langle\mu,\alpha^\vee\rangle\eqqcolon c$，于是 $e_\alpha f_\alpha v_j=\frac{(\alpha,\alpha)}2(j+1)(n-j)v_j$，而 $Y$ 中位于 $\mu$ 及其上方的权贡献 $\frac{(\alpha,\alpha)}2\sum_{k=0}^j(c+2k)=\frac{(\alpha,\alpha)}2(j+1)(n-j)$，二者相等。若 $Y_\mu=0$ 而 $Y$ 有权 $\mu+k\alpha$（$k\ge1$），则 $Y$ 的全部权都在 $\mu$ 上方，其 $h$-特征值关于 $0$ 对称，贡献之和为零。对 $Y$ 求和即得断言。由 $\operatorname{tr}(f_\alpha e_\alpha|_{V_\mu})=\operatorname{tr}(e_\alpha f_\alpha|_{V_{\mu+\alpha}})$，
  
$$
\operatorname{tr}\bigl((e_\alpha f_\alpha+f_\alpha e_\alpha)|_{V_\mu}\bigr)=(\mu,\alpha)m(\mu)+2\sum_{k\ge1}(\mu+k\alpha,\alpha)m(\mu+k\alpha).
$$

  对 $\alpha$ 求和并与左边比较，整理即得公式。若 $\mu\neq\lambda$ 是权，则 $|\lambda+\rho|^2-|\mu+\rho|^2=(|\lambda|^2-|\mu|^2)+2(\lambda-\mu,\rho)$；第一项非负（$\mu$ 的支配共轭 $\mu'$ 满足 $|\mu'|^2\le|\lambda|^2$，见定理 14.24 第四步），第二项为正，因为 $\rho$ 与 $Q^+\setminus\{0\}$ 中元素的内积为正。 $\blacksquare$

实际计算只需对支配权递推：$m$ 是 $W$-不变的，$m(\mu+k\alpha)$ 取其支配共轭处的值；并且 $\mu$ 是 $L(\lambda)$ 的权当且仅当其支配共轭 $\le\lambda$（证明从略），由此判断 $\alpha$-串在何处终止。

### 14.4.2 SymPy 实现与 ${\mathfrak{sl}}_3$ 的权图

——

#### Python / SymPy：Freudenthal 递推、Weyl 维数公式与 ${\mathfrak{sl}}_3$ 权图

权用 Dynkin 标号 $(a,b)=a\omega_1+b\omega_2$ 表示；单根 $\alpha_i$ 的标号是 Cartan 矩阵 $A$ 的第 $i$ 行，故单根坐标 $k$ 对应标号 $A^{\mathsf T}k$。取单根长度平方为 $2$，基本权的 Gram 矩阵为 $A^{-1}$。函数 `dominant` 反复作单反射 $c\mapsto c-c_i\cdot(a_{i1},a_{i2})$ 求支配共轭，`below` 检验 $\lambda-\mu\in Q^+$；支配权按 $(\mu,\rho)$ 自高向低处理，保证递推所需的较高权已经算出。脚本对五个最高权输出支配权重数、各 $W$-轨道长加权之和以及 Weyl 维数公式的值，再以横坐标 $a-b$、纵坐标 $a+b$ 打印两个权图。

```python
from sympy import Matrix, prod

A = Matrix([[2, -1], [-1, 2]])        # sl3 的 Cartan 矩阵, 两单根等长
G = A.inv()                           # 基本权的 Gram 矩阵
POS = [Matrix(k) for k in [(1, 0), (0, 1), (1, 1)]]  # 正根
RHO = Matrix([1, 1])
ip = lambda u, v: (u.T * G * v)[0]
lab = lambda k: A.T * k               # 单根坐标转 Dynkin 标号

def dominant(mu):                     # 反复作单反射直至支配
    while any(c < 0 for c in mu):
        i = [c < 0 for c in mu].index(True)
        mu = mu - mu[i] * A[i, :].T
    return mu

def below(lam, mu):                   # 判断 lam - mu 是否属于 Q+
    return all(c.is_integer and c >= 0 for c in A.T.inv() * (lam - mu))

def freudenthal(lam):
    lam, m, n = Matrix(lam), {}, sum(lam)
    doms = [Matrix([a, b]) for a in range(n + 1) for b in range(n + 1)]
    doms = [mu for mu in doms if below(lam, mu)]
    doms.sort(key=lambda mu: -ip(mu, RHO))      # 自高向低处理
    for mu in doms:
        s, c = 0, ip(lam + RHO, lam + RHO) - ip(mu + RHO, mu + RHO)
        for k in POS:
            j = 1
            while below(lam, dominant(mu + j * lab(k))):
                nu = mu + j * lab(k)
                s += ip(nu, lab(k)) * m[tuple(dominant(nu))]; j += 1
        m[tuple(mu)] = 1 if mu == lam else 2 * s / c
    return m

def orbit(mu):
    seen, todo = {tuple(mu)}, [mu]
    while todo:
        c = todo.pop()
        for i in range(2):
            d = c - c[i] * A[i, :].T
            if tuple(d) not in seen:
                seen.add(tuple(d)); todo.append(d)
    return seen

def weyl_dim(lam):                    # Weyl 维数公式
    lr = Matrix(lam) + RHO
    return prod(ip(lr, lab(k)) / ip(RHO, lab(k)) for k in POS)

for lam in [(1, 0), (1, 1), (2, 1), (3, 0), (2, 2)]:
    m = freudenthal(lam)
    total = sum(v * len(orbit(Matrix(mu))) for mu, v in m.items())
    print(lam, m, "sum", total, "Weyl", weyl_dim(lam))

for lam in [(1, 1), (2, 1)]:          # 权图: 横坐标 a-b, 纵坐标 a+b
    pts = {(w[0] - w[1], w[0] + w[1]): v
           for mu, v in freudenthal(lam).items() for w in orbit(Matrix(mu))}
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    print("diagram", lam)
    for y in range(max(ys), min(ys) - 1, -1):
        row = [str(pts.get((x, y), " ")) for x in range(min(xs), max(xs) + 1)]
        print("".join(row).rstrip())
```

  **运行结果**：前五行打印的支配权重数字典、加权和 `sum` 与 `Weyl` 的值整理如下（$(a,b){:}m$ 表示支配权 $(a,b)$ 的重数为 $m$）：
  
  {
| $\lambda$ | 支配权重数 | sum | Weyl |
| --- | --- | --- | --- |
| $(1,0)$ | $(1,0){:}1$ | $3$ | $3$ |
| $(1,1)$ | $(1,1){:}1$，$(0,0){:}2$ | $8$ | $8$ |
| $(2,1)$ | $(2,1){:}1$，$(0,2){:}1$，$(1,0){:}2$ | $15$ | $15$ |
| $(3,0)$ | $(3,0){:}1$，$(1,1){:}1$，$(0,0){:}1$ | $10$ | $10$ |
| $(2,2)$ | $(2,2){:}1$，$(0,3){:}1$，$(3,0){:}1$，$(1,1){:}2$，$(0,0){:}3$ | $27$ | $27$ |
}
  
  Freudenthal 递推得到的总维数 $3,8,15,10,27$ 与 Weyl 维数公式逐一相符。随后打印的两个权图（数字为重数）如下，左为 $L(1,1)$，右为 $L(2,1)$：
  
$$
\begin{array}{*{7}{@{}w{c}{6pt}@{}}} &&&1&&&\\ 1&&&&&&1\\ &&&2&&&\\ 1&&&&&&1\\ &&&1&&& \end{array}
    \qquad\qquad
    \begin{array}{*{10}{@{}w{c}{6pt}@{}}} &&&&&&1&&&\\ &&&1&&&&&&1\\ 1&&&&&&2&&&\\ &&&2&&&&&&1\\ 1&&&&&&2&&&\\ &&&1&&&&&&1\\ &&&&&&1&&& \end{array}
$$

  解读：伴随表示 $L(1,1)$ 的零权重数为 $2$，等于秩，即 ${\mathfrak{h}}$ 的维数。$L(3,0)=\operatorname{Sym}^3{\mathbb{C}}^3$ 的重数全为 $1$，与单项式基一致。$L(2,1)$ 的外层六边形（边长 $2$ 与 $1$ 交替，共 $9$ 个点）重数为 $1$，内层三角形（$3$ 个点）重数为 $2$；$L(2,2)$ 由外向内的三层（$12$、$6$、$1$ 个点）重数依次为 $1,2,3$。这符合 ${\mathfrak{sl}}_3$ 的一般规律：由外向内每进一层重数加一，层退化为三角形后重数不再增加。坐标 $(a-b,a+b)$ 只是一个线性坐标变换，图形相对真实的六边形有所变形。

——

### 14.4.3 Lean 4：${\mathfrak{sl}}_2$ Verma 模的结构常数

——

#### Lean 4：Verma 模的括号关系、Casimir 常数与奇异向量

按例 14.18，$M(\lambda)$ 的基 $v_j=f^jv_\lambda$ 上 $h$ 作用为 $\lambda-2j$，$f$ 把 $v_j$ 送到 $v_{j+1}$，$e$ 把 $v_j$ 送到 $j(\lambda-j+1)v_{j-1}$。于是 $efv_j=c_{j+1}v_j$，$fev_j=c_jv_j$，$c_j=j(\lambda-j+1)$。下面的代码把这些系数写成整数函数，并陈述三件事：$[e,f]=h$ 在每个 $v_j$ 上成立；$2C$ 在每个 $v_j$ 上的值 $\lambda(\lambda+2)$ 与 $j$ 无关（与命题 14.34 一致）；$\lambda=n$ 时 $ev_{n+1}=0$。三者都是关于 $\lambda,j$ 的多项式恒等式，先展开定义，再用 Mathlib 的 `ring` 证明。

```lean
import Mathlib.Tactic.Ring

namespace Sl2Verma

-- h 在 v j 上的特征值, 以及 e 把 v j 送到 v (j-1) 时的系数
def hw (lam j : Int) : Int := lam - 2 * j
def ec (lam j : Int) : Int := j * (lam - j + 1)

-- [e, f] = h : e f v j - f e v j = h v j
theorem verma_bracket (lam j : Int) :
    ec lam (j + 1) - ec lam j = hw lam j := by
  unfold ec hw; ring

-- 2C = 2ef + 2fe + h h 在每个 v j 上都等于 lam (lam + 2)
theorem verma_casimir (lam j : Int) :
    2 * ec lam (j + 1) + 2 * ec lam j + hw lam j * hw lam j
      = lam * (lam + 2) := by
  unfold ec hw; ring

-- lam = n 时 e v (n+1) = 0, 即 v (n+1) 是奇异向量
theorem verma_singular (n : Int) : ec n (n + 1) = 0 := by
  unfold ec; ring

end Sl2Verma
```

  `verma_bracket` 的两边展开后都是 $\lambda-2j$；`verma_casimir` 左边为 $2(2j\lambda-2j^2+\lambda)+(\lambda-2j)^2$，$j$ 的项相消；`verma_singular` 中因子 $n-(n+1)+1$ 为零。前两条对一切 $\lambda,j$ 成立；第三条说明 $\lambda=n$ 时 $e$ 把 $v_{n+1}$ 送到零，当 $n\in{\mathbb{Z}}_{\ge0}$ 时 $v_{n+1}$ 确是 $M(n)$ 的基向量，这正是例 14.18 中“$\lambda\in{\mathbb{Z}}_{\ge0}$ 时出现奇异向量”这一判别所依据的代数事实。

——

> [!NOTE] 分类不变量账本与跨章贯通
> - **李群的完全不变量**：单连通李群 $\leftrightarrow$ 有限维李代数（范畴等价）；以 ${\mathfrak{g}}$ 为李代数的连通李群的同构类 $\leftrightarrow$ 单连通群 $\tilde G$ 的离散中心子群 $\Gamma\cong\pi_1$ 在 $\operatorname{Aut}(\tilde G)$ 作用下的轨道。复半单情形 $Z(\tilde G)$ 与 $P/Q$ 对偶（$\mathrm{SL}_{n+1}$ 的中心为 $\mu_{n+1}$，$[P:Q]=n+1$），$L(\lambda)$ 下降到 $\tilde G/\Gamma$ 当且仅当 $\Gamma$ 在其上平凡。
> - **表示的完全不变量**：复半单 ${\mathfrak{g}}$ 的有限维不可约表示 $\leftrightarrow$ 支配整权 $P^+$；一般有限维表示由重数函数 $P^+\to{\mathbb{Z}}_{\ge0}$ 或特征标 $\operatorname{ch}V\in{\mathbb{Z}}[P]^W$ 完全决定，特征标由 Weyl 公式、Kostant 公式或 Freudenthal 递推计算。${\mathfrak{sl}}_2$ 的表示由 $\chi_V(q)$ 决定，等价于 $e$ 的 Jordan 型。在无穷维方面，BGG 范畴 $\mathcal{O}$ 经 BGG 互反律将投射覆盖的 Verma 旗重数与 Verma 模合成重数对偶起来；紧连通李群 $K$ 的不可约表示 $\leftrightarrow$ $X^*(T)$ 中的支配权，$L^2(K)$ 按 $\widehat K$ 离散分解，而非紧半单李群的酉表示经 Harish-Chandra $({\mathfrak{g}}, K)$-模代数化（$\mathrm{SL}_2({\mathbb{R}})$ 含主系列、补系列与离散系列）。
> - **障碍**：群表示积分的障碍是 $\Gamma$ 的作用（$\mathrm{SO}(3)$ 上只有偶数最高权）；无限维完全可约性的失效由 $M(n)\supset M(-n-2)$ 的非分裂扩张体现；特征 $p$ 中 $x^p$ 是本原元，BCH 公式的分母 $1/n$ 无法使用。
> - **跨章接口**：根系、Weyl 群与 Cartan 矩阵来自第 13 章；$U({\mathfrak{g}})$ 是余交换 Hopf 代数的基本例子，其 $q$-形变 $U_q({\mathfrak{sl}}_2)$ 的 $n+1$ 维不可约表示把定理 14.15(1) 中的整数系数换成量子数，$K$ 在其上的迹 $q^n+q^{n-2}+\cdots+q^{-n}=[n+1]_q$ 正是 $\chi_{V(n)}(q)$（第 16.2–16.3 节），Borel 子群与 Bruhat 分解见第 15.1 节；${\mathfrak{gl}}_N$ 的最高权与 Schur–Weyl 对偶中的分拆相对应，Weyl 特征标公式对 ${\mathfrak{sl}}_N$ 化为 Schur 多项式的双交错式（第 3.3 节，习题 14.5）；${\mathbb{P}}^1$ 的上同调计算见第 12.1 节。$U\dashv$ 遗忘与诱导 $\dashv$ 限制见卷一第 6 章；Peter–Weyl 定理依赖紧自伴算子的谱定理（卷三第 12 章），$S^1$ 情形即 Fourier 级数（卷三第 9 章）；紧李群作为主丛的结构群与规范群、$\mathrm{Spin}(3)=\mathrm{SU}(2)$ 与旋量出现在卷五第 14–16 章。

## 本章习题

1. **14.1** **[基础]**
    (a) 在 ${\mathbb{Q}}\langle\!\langle x,y\rangle\!\rangle$ 中把 $\log(e^xe^y)$ 展开到三次，验证 $H_3=\frac1{12}([x,[x,y]]+[y,[y,x]])$。(b) 设 $x,y\in M_n({\mathbb{C}})$，$z=[x,y]$ 与 $x,y$ 都交换（例如 $x,y$ 是 $3\times3$ 严格上三角矩阵），用定理 14.5 证明 $e^xe^y=e^{x+y+\frac12[x,y]}$。(c) 对 Heisenberg 群 $\left\{\left(\begin{smallmatrix}1&a&c\\0&1&b\\0&0&1\end{smallmatrix}\right)\right\}$，求 $\exp$ 在严格上三角矩阵上的显式公式，并验证 (b)。
2. **14.2** **[基础]**
    (a) 对单位向量 $u\in{\mathbb{R}}^3$ 验证 $\exp(\theta X_u)=\cos\frac\theta2\,I-i\sin\frac\theta2\,(u\cdot\sigma)$，并直接验证 $\operatorname{Ad}_{\exp\theta X_u}$ 是绕 $u$ 转角 $\theta$ 的旋转。(b) 证明 $V(n)$ 是 $\mathrm{SO}(3)$ 的表示当且仅当 $n$ 为偶数，并说明 $\mathrm{SO}(3)$ 的不可约表示恰为 $V(2l)$（$l\ge0$）。(c) 证明 $Z(\mathrm{SU}(2))=\{\pm I\}$，$\exp\colon\mathfrak{su}(2)\to\mathrm{SU}(2)$ 满射，而 $\exp\colon{\mathfrak{sl}}_2({\mathbb{R}})\to\mathrm{SL}_2({\mathbb{R}})$ 的像不含 $-I$ 以外的迹为 $-2$ 的元素。
3. **14.3** **[进阶]**
    设 ${\mathfrak{g}}={\mathfrak{sl}}_2$，沿用例 14.18 的记号。(a) 证明 $\operatorname{Hom}_{\mathfrak{g}}(M(\mu),M(\lambda))\neq0$ 当且仅当 $\mu=\lambda$，或 $\lambda\in{\mathbb{Z}}_{\ge0}$ 且 $\mu=-\lambda-2$，且此时维数为 $1$。(b) 当 $\lambda=n\in{\mathbb{Z}}_{\ge0}$ 时，证明 $M(n)$ 的子模恰为 $0$、$M(-n-2)$ 与 $M(n)$。(c) 验证 $C=ef+fe+\frac12h^2$ 在 $M(n)$ 与 $M(-n-2)$ 上作用为同一纯量，并说明这与 (a) 的关系。(d) 证明对任意 $\lambda\in{\mathbb{C}}$，$M(\lambda)$ 不可分解。
4. **14.4** **[进阶]**
    设 ${\mathfrak{g}}={\mathfrak{sl}}_3$。(a) 对 $\lambda\in P^+$，证明 $L(\lambda)^*\cong L(-w_0\lambda)$，其中 $w_0$ 为 $W$ 的最长元，并由此得 $L(a,b)^*\cong L(b,a)$。(b) 利用特征标证明 ${\mathbb{C}}^3\otimes{\mathbb{C}}^3\cong L(2,0)\oplus L(0,1)$ 与 ${\mathbb{C}}^3\otimes({\mathbb{C}}^3)^*\cong L(1,1)\oplus L(0,0)$。(c) 利用第 14.4 节脚本输出的重数，证明 $L(1,1)\otimes L(1,1)\cong L(2,2)\oplus L(3,0)\oplus L(0,3)\oplus L(1,1)^{\oplus2}\oplus L(0,0)$，并核对维数 $64=27+10+10+8+8+1$。
5. **14.5** **[挑战]**
    （Weyl 特征标公式与 Schur 多项式）设 ${\mathfrak{g}}={\mathfrak{sl}}_N$，${\mathfrak{h}}$ 为迹零对角矩阵，$\varepsilon_i$ 为第 $i$ 个对角元，记 $x_i=e^{\varepsilon_i}$，于是 ${\mathbb{Z}}[P]={\mathbb{Z}}[x_1^{\pm1},\dots,x_N^{\pm1}]/(x_1\cdots x_N-1)$。整数列 $\lambda_1\ge\cdots\ge\lambda_N$ 给出支配整权 $\sum_i\lambda_i\varepsilon_i$，各 $\lambda_i$ 加同一常数不改变这个权，故可设 $\lambda_N\ge0$，即 $\lambda$ 是至多 $N$ 行的分拆。(a) 证明 $\rho=\sum_i(N-i)\varepsilon_i$。(b) 证明 $e^\rho\prod_{i<j}(1-e^{-(\varepsilon_i-\varepsilon_j)})=\prod_{i<j}(x_i-x_j)=\det(x_i^{N-j})$，从而直接验证 Weyl 分母公式。(c) 由定理 14.26 推出 $\operatorname{ch}L(\lambda)=\det(x_i^{\lambda_j+N-j})/\det(x_i^{N-j})=s_\lambda(x_1,\dots,x_N)$。(d) 由推论 14.27 推出 $\dim L(\lambda)=\prod_{i<j}\frac{\lambda_i-\lambda_j+j-i}{j-i}$，并与第 3.3 节 Schur–Weyl 对偶中 $\dim S_\lambda V$ 的公式比较。
6. **14.6** **[编程]**
    推广第 14.4 节的脚本到 $B_2$：采用第 13 章的约定 $A=\left(\begin{smallmatrix}2&-2\\-1&2\end{smallmatrix}\right)$（$\alpha_1$ 为长根），取 $(\alpha_1,\alpha_1)=2$、$(\alpha_2,\alpha_2)=1$，令基本权的 Gram 矩阵为 $DA^{-\mathsf T}$，$D=\mathrm{diag}(1,\frac12)$，用第 13.4 节的根串算法生成正根。(a) 计算 $L(\omega_1)$、$L(\omega_2)$、$L(\omega_1+\omega_2)$ 的支配权重数，验证维数为 $5$、$4$、$16$，并与 Weyl 维数公式比较。(b) 在 $\varepsilon$-坐标中打印三者的权图，说明 $L(\omega_1)$ 是 ${\mathfrak{so}}_5$ 的向量表示、$L(\omega_2)$ 是旋量表示。(c) 实现 Kostant 分拆函数 $p(\beta)$，用 Kostant 重数公式独立核对 (a) 的结果。
