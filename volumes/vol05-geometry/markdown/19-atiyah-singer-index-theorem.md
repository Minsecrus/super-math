# 第 19 章 整体几何的统一：Atiyah–Singer 指标定理

> [!TIP] 从试水标本看局部曲率与整体维数差
> 回顾全卷反复检验的四类试水标本，可以清晰地看到局部解析方程的解空间维数与整体拓扑不变量之间存在着紧密的对应：
>
> - 在圆周 $S^1$ 上，任何椭圆线性微分算子作用在周期函数空间上，其核维数与余核维数之差恒为零；但若引入 Hardy 投影构造非局部的 Toeplitz 算子，则其维数差等于符号函数缠绕数的相反数。
> - 在二维球面 $S^2$ 上，一方面 Gauss 曲率积分 $\frac{1}{2\pi}\int_{S^2}K\,\mathrm{d} A = 2$ 精确等于 Euler 示性数 $\chi(S^2)$；另一方面，$S^2$ 允许正标量曲率度规，而正标量曲率会通过 Lichnerowicz 公式排除非零调和旋量。
> - 在平坦环面 $T^2$ 上，曲率恒为零，所有示性积分同时为零，恰与 $\chi(T^2)=0$ 以及旋量 Dirac 指标 $\widehat{A}(T^2)=0$ 吻合。
> - 在实射影空间 ${\mathbb{RP}}^n$ 上，偶数维 ${\mathbb{RP}}^{2k}$ 不可定向，需提升至定向二重覆盖 $S^{2k}$ 计算特征积分；奇数维 ${\mathbb{RP}}^{2k+1}$ 虽可定向，但与 $S^1$ 一样，其上所有局部椭圆微分算子的解析指标皆为零。
>
> 本章建立的 Atiyah–Singer 指标定理将微分算子的分析量（解析指标）与流形和向量丛的示性类积分（拓扑指标）严格画上等号，使 Chern–Gauss–Bonnet 定理、Hirzebruch 符号差定理、Hirzebruch–Riemann–Roch 定理与 Spin 旋量消失障碍统一为同一框架下的特例。

## 19.1 椭圆微分算子、主符号与 Fredholm 解析指标

在光滑流形上研究偏微分方程时，首先需要一种不依赖局部坐标选取的微分算子定义，并从中抽取出决定方程正则性与可解性的最高阶代数不变量——主符号。

### 19.1.1 微分算子的无坐标定义与主符号

设 $M$ 为 $n$ 维光滑流形，$E, F \to M$ 为 $M$ 上光滑复（或实）向量丛，记 $\Gamma(E) = C^\infty(M,E)$ 为光滑截面空间。对任意光滑函数 $f \in C^\infty(M)$，令 $\operatorname{ad}(f)$ 作用在线性映射 $P: \Gamma(E) \to \Gamma(F)$ 上为换位子

$$
\operatorname{ad}(f)P \coloneqq [P, f] = P \circ m_f - m_f \circ P,
$$

其中 $m_f$ 表示以 $f$ 做逐点数乘。

> [!NOTE] 定义 19.1（$m$ 阶线性微分算子）
> 递归定义 $E$ 到 $F$ 的至多 $m$ 阶线性偏微分算子空间 $\mathrm{PDO}^{(m)}(E,F)$：
>
> 1. 零阶算子即丛同态：$\mathrm{PDO}^{(0)}(E,F) \coloneqq \Gamma(\operatorname{Hom}(E,F))$，即满足对一切 $f\in C^\infty(M)$ 皆有 $\operatorname{ad}(f)P = 0$ 的线性算子；
> 2. 对 $m \ge 1$，规定 $\mathrm{PDO}^{(m)}(E,F)$ 为所有满足如下条件的线性映射 $P: \Gamma(E)\to\Gamma(F)$ 之集合：
>
> $$
> \operatorname{ad}(f)P \in \mathrm{PDO}^{(m-1)}(E,F),
>     \qquad \forall\, f\in C^\infty(M).
> $$
>
> 等价地，$P \in \mathrm{PDO}^{(m)}(E,F)$ 当且仅当对任意 $f_0, f_1, \dots, f_m \in C^\infty(M)$ 都有 $\operatorname{ad}(f_0)\operatorname{ad}(f_1)\cdots\operatorname{ad}(f_m)P = 0$。

由归纳法容易验证两项基础性质：首先，每个 $P\in\mathrm{PDO}^{(m)}(E,F)$ 都是局部算子，即 $\operatorname{supp}(Pu)\subseteq\operatorname{supp}(u)$；其次，若 $P\in\mathrm{PDO}^{(m)}(F,G)$、$Q\in\mathrm{PDO}^{(k)}(E,F)$，由推导法则 $[P\circ Q, f] = [P,f]\circ Q + P\circ[Q,f]$ 可归纳得出 $P\circ Q \in \mathrm{PDO}^{(m+k)}(E,G)$。在局部坐标 $(x^1,\dots,x^n)$ 及局部标架下，$P\in\mathrm{PDO}^{(m)}(E,F)$ 唯一地表示为多重指标偏导数组合

$$
(Pu)(x) = \sum_{|\alpha|\le m} A_\alpha(x)\,\partial_x^\alpha u(x),
  \quad A_\alpha(x) \in \operatorname{Hom}(E_x, F_x).
$$

> [!IMPORTANT] 命题 19.2（主符号的坐标无关性与乘法律）
> 设 $P\in\mathrm{PDO}^{(m)}(E,F)$。
>
> 1. 对任意 $x_0\in M$ 及 $f_1,\dots,f_m\in C^\infty(M)$，纤维线性映射
>
> $$
> \frac{1}{m!}\bigl(\operatorname{ad}(f_1)\cdots\operatorname{ad}(f_m)P\bigr)\big|_{x_0}: E_{x_0} \to F_{x_0}
> $$
>
>   在 $f_1,\dots,f_m$ 中完全对称，且仅依赖于余切向量 $\xi_j = \mathrm{d} f_j(x_0) \in T_{x_0}^*M$。
> 2. 取 $f_1=\cdots=f_m=f$（满足 $\mathrm{d} f(x_0)=\xi$），定义 $P$ 的**$m$ 阶主符号**
>
> $$
> \sigma_m(P)(x_0,\xi)
>     \coloneqq \frac{1}{m!}\bigl(\operatorname{ad}(f)^m P\bigr)\big|_{x_0} \in \operatorname{Hom}(E_{x_0}, F_{x_0}).
> $$
>
>   在局部坐标表示 $P = \sum_{|\alpha|\le m} A_\alpha(x)\partial^\alpha$ 中，有 $\sigma_m(P)(x,\xi) = \sum_{|\alpha|=m} A_\alpha(x)\,\xi^\alpha$。
> 3. 若 $Q\in\mathrm{PDO}^{(k)}(E,F)$ 且 $P\in\mathrm{PDO}^{(m)}(F,G)$，则
>
> $$
> \sigma_{m+k}(P\circ Q)(x,\xi) = \sigma_m(P)(x,\xi)\circ\sigma_k(Q)(x,\xi). \tag{19.1}
> $$

**证明.** 由 Jacobi 恒等式及函数乘法的交换性 $[f,g]=0$，有

$$
\operatorname{ad}(f)\operatorname{ad}(g)P = [[P,g],f] = [[P,f],g] - [P,[f,g]] = \operatorname{ad}(g)\operatorname{ad}(f)P,
$$

故 $\operatorname{ad}(f_1)\cdots\operatorname{ad}(f_m)P$ 关于 $f_1,\dots,f_m$ 完全对称。为证其仅依赖 $\mathrm{d} f_j(x_0)$，因 $\operatorname{ad}(\text{常数})=0$，可先各减去常数使 $f_j(x_0)=g_j(x_0)=0$。逐个替换变量，仅需证明当 $Q \coloneqq \operatorname{ad}(f_2)\cdots\operatorname{ad}(f_m)P \in \mathrm{PDO}^{(1)}$ 且 $\varphi = f_1-g_1$ 满足 $\varphi(x_0)=0,\ \mathrm{d}\varphi(x_0)=0$ 时，有 $(\operatorname{ad}(\varphi)Q)|_{x_0}=0$。在 $x_0$ 的局部坐标中应用 Hadamard 引理两次，可知凡在 $x_0$ 处函数值与一阶微分同为零的光滑函数皆可写成有限和 $\varphi = \sum_r \alpha_r\beta_r$，其中 $\alpha_r(x_0)=\beta_r(x_0)=0$。于是

$$
(\operatorname{ad}(\varphi)Q)\big|_{x_0}
  = \sum_r \bigl(([Q,\alpha_r]\beta_r)|_{x_0} + (\alpha_r[Q,\beta_r])|_{x_0}\bigr) = 0,
$$

因为 $[Q,\alpha_r], [Q,\beta_r]\in\mathrm{PDO}^{(0)}$ 为零阶乘法算子而 $\alpha_r(x_0)=\beta_r(x_0)=0$。这就证明了主符号的坐标无关良定性。

对于乘法律 (19.1)，因 $\operatorname{ad}(f)$ 对算子复合满足 Leibniz 法则，展开 $\operatorname{ad}(f)^{m+k}(P\circ Q)$ 得到

$$
\operatorname{ad}(f)^{m+k}(P\circ Q)
  = \sum_{j=0}^{m+k} \binom{m+k}{j}
  \bigl(\operatorname{ad}(f)^j P\bigr)\circ\bigl(\operatorname{ad}(f)^{m+k-j} Q\bigr).
$$

当 $j>m$ 时 $\operatorname{ad}(f)^j P=0$，当 $m+k-j > k$（即 $j<m$）时 $\operatorname{ad}(f)^{m+k-j}Q=0$，故求和仅剩 $j=m$ 一项。两边除以 $(m+k)!$ 即得 $\sigma_{m+k}(P\circ Q) = \sigma_m(P)\circ\sigma_k(Q)$。局部坐标公式由 $\sigma_1(\partial_j)(\xi)=\xi_j$ 与乘法律归纳立得。 $\blacksquare$

若 $\sigma_m(P)\not\equiv 0$，则称 $P$ 确为 $m$ 阶微分算子。令 $\pi: T^*M \to M$ 为余切丛投影，则 $\sigma_m(P)$ 自然给出拉回丛间的同态 $\sigma_m(P)\in\Gamma(\operatorname{Hom}(\pi^*E,\pi^*F))$，沿每条纤维为 $m$ 次齐次多项式。

> [!NOTE] 定义 19.3（椭圆微分算子与椭圆复形）
> 1. $m$ 阶线性微分算子 $P\in\mathrm{PDO}^{(m)}(E,F)$ 称为**椭圆的**，如果对一切 $x\in M$ 与任意非零余切向量 $\xi\in T_x^*M\setminus\{0\}$，线性映射 $\sigma_m(P)(x,\xi): E_x \to F_x$ 是线性同构（特别地，必有 $\operatorname{rank} E = \operatorname{rank} F$）。
> 2. 一列由一阶微分算子构成的微分复形
>
> $$
> 0 \to \Gamma(E_0) \xrightarrow{d_0} \Gamma(E_1)
>     \xrightarrow{d_1} \cdots \xrightarrow{d_{N-1}} \Gamma(E_N) \to 0,
>     \quad d_{k+1}\circ d_k = 0,
> $$
>
>   称为**椭圆复形**，如果对一切 $x\in M$ 与 $\xi\in T_x^*M\setminus\{0\}$，对应的主符号序列
>
> $$
> 0 \to (E_0)_x \xrightarrow{\sigma_1(d_0)(\xi)} (E_1)_x
>     \xrightarrow{\sigma_1(d_1)(\xi)} \cdots
>     \xrightarrow{\sigma_1(d_{N-1})(\xi)} (E_N)_x \to 0
> $$
>
>   是正合序列。

在赋予 $M$ 黎曼度规及各 $E_k$ 以 Hermite 内积后，对任意椭圆复形 $(E_\bullet, d_\bullet)$，可定义其卷叠算子（rolled-up operator）

$$
D = d + d^*: \Gamma(E^{\mathrm{even}}) \to \Gamma(E^{\mathrm{odd}}),
$$

其中 $E^{\mathrm{even}} = \bigoplus_k E_{2k}$、$E^{\mathrm{odd}} = \bigoplus_k E_{2k+1}$。有限维正合线性代数立即表明：$(E_\bullet, d_\bullet)$ 是椭圆复形当且仅当卷叠算子 $D = d + d^*$ 是椭圆一阶微分算子，且对应的二阶 Laplacian $\Delta_k = d_{k-1}d_{k-1}^* + d_k^* d_k$ 皆为椭圆算子。

#### 例 19.4（四大经典几何算子的主符号）

设 $(M,g)$ 为定向黎曼流形，以 $\xi^\sharp \in T_xM$ 记 $\xi\in T_x^*M$ 的度规对偶向量。

1. **几何 Laplacian**：在 ${\mathbb{R}}^n$ 中 $\Delta = -\sum_{j=1}^n \partial_j^2$。由 $\sigma_1(\partial_j)(\xi)=\xi_j$ 及乘法律得 $\sigma_2(\Delta)(\xi) = -|\xi|^2\,\mathrm{id}$，对 $\xi\neq 0$ 可逆，故 $\Delta$ 椭圆。
2. **Hodge–de Rham 算子**：外微分 $\mathrm{d}:\Omega^k(M)\to\Omega^{k+1}(M)$ 满足 $[\mathrm{d}, f]\omega = \mathrm{d}(f\omega)-f\mathrm{d}\omega = \mathrm{d} f\wedge\omega$，故 $\sigma_1(\mathrm{d})(\xi)\omega = \xi\wedge\omega$。因形式伴随 $\mathrm{d}^*$ 的主符号满足 $\sigma_1(\mathrm{d}^*)(\xi) = -\sigma_1(\mathrm{d})(\xi)^* = -\iota_{\xi^\sharp}$（负号来自一阶分部积分产生的变号），故 $\mathrm{d}+\mathrm{d}^*$ 的主符号为 Clifford 乘法
  
$$
\sigma_1(\mathrm{d}+\mathrm{d}^*)(\xi) = \xi\wedge - \iota_{\xi^\sharp} = c(\xi).
$$

  由内积与外积的反交换关系 $\xi\wedge\iota_{\xi^\sharp} + \iota_{\xi^\sharp}(\xi\wedge) = |\xi|^2\,\mathrm{id}$，立得
  
$$
\sigma_1(\mathrm{d}+\mathrm{d}^*)(\xi)^2 = -|\xi|^2\,\mathrm{id},
$$

  因此 $\mathrm{d}+\mathrm{d}^*$ 及 Hodge–Laplacian $\Delta = (\mathrm{d}+\mathrm{d}^*)^2$ 均为椭圆算子。
3. **Dolbeault 算子**：设 $M$ 为带复结构 $J$ 与 Hermite 度规 $h$（实部为黎曼度规 $g$）的复流形，记 $\eta=J^*\xi$（即 $\eta(v)=\xi(Jv)$），则 $\xi\perp\eta$ 且 $|\xi|=|\eta|$。将 $\xi$ 分解出 $(0,1)$-分量 $\xi^{0,1} = \frac{1}{2}(\xi + i\eta)$，则 $\sigma_1(\bar{\partial})(\xi) = \xi^{0,1}\wedge$，而 $\sigma_1(\bar{\partial}^*)(\xi) = -\frac{1}{2}(\iota_{\xi^\sharp}-i\iota_{\eta^\sharp})$。于是
  
$$
\sigma_1\bigl(\sqrt{2}(\bar{\partial}+\bar{\partial}^*)\bigr)(\xi)
    = \frac{1}{\sqrt{2}}\bigl((\xi\wedge-\iota_{\xi^\sharp}) + i(\eta\wedge+\iota_{\eta^\sharp})\bigr).
$$

  记 $c(\xi) = \xi\wedge-\iota_{\xi^\sharp}$、$\tilde{c}(\eta) = \eta\wedge+\iota_{\eta^\sharp}$，因 $c(\xi)^2=-|\xi|^2$、$\tilde{c}(\eta)^2=+|\eta|^2$ 且由 $\xi\perp\eta$ 知 $c(\xi)\tilde{c}(\eta)+\tilde{c}(\eta)c(\xi)=0$，遂得
  
$$
\sigma_1\bigl(\sqrt{2}(\bar{\partial}+\bar{\partial}^*)\bigr)(\xi)^2
    = \frac{1}{2}\bigl(c(\xi)^2 - \tilde{c}(\eta)^2\bigr) = -|\xi|^2\,\mathrm{id},
$$

  故 $\sqrt{2}(\bar{\partial}+\bar{\partial}^*)$ 为 Dirac 型椭圆算子。
4. **Spin Dirac 算子**：在局部正交标架 $\{e_j\}$ 下，$D = \sum_{j=1}^n c(e^j)\nabla_{e_j}$ 满足 $[D,f]s = \sum_j c(e^j)(e_j f)s = c(\mathrm{d} f)s$，故 $\sigma_1(D)(\xi) = c(\xi)$，且 $c(\xi)^2 = -|\xi|^2\,\mathrm{id}$，显然椭圆。

### 19.1.2 Fredholm 性、解析指标与同伦不变性

在紧无边流形 $M$ 上赋予黎曼度规及丛上 Hermite 内积后，可以定义 Sobolev 空间 $H^s(M,E)$（参见卷三第 15–16 章），而每个 $m$ 阶微分算子 $D\in\mathrm{PDO}^{(m)}(E,F)$ 均延拓为连续线性算子 $D: H^{s+m}(E) \to H^s(F)$。

> [!IMPORTANT] 定理 19.5（紧流形上椭圆算子的 Fredholm 性与指标不变性）
> 设 $M$ 为紧无边光滑流形，$D\in\mathrm{PDO}^{(m)}(E,F)$ 为椭圆微分算子，$D^*\in\mathrm{PDO}^{(m)}(F,E)$ 为其 $L^2$ 形式伴随。则：
>
> 1. **有限维性与正则性**：$\ker D \subset \Gamma(E)$ 与 $\ker D^* \subset \Gamma(F)$ 皆由光滑截面构成且维数有限，并有 $L^2$ 正交分解 $L^2(F) = \operatorname{im} D \oplus \ker D^*$（其中 $\operatorname{im} D$ 指 $D: H^m(E)\to L^2(F)$ 的闭值域）。于是 $D: H^{s+m}(E)\to H^s(F)$ 是 Fredholm 算子，其**解析指标**
>
> $$
> \operatorname{ind}(D) \coloneqq \dim\ker D - \dim\operatorname{coker} D = \dim\ker D - \dim\ker D^* \in {\mathbb{Z}}
> $$
>
>   良定且不依赖 $s$ 及度规选取。
> 2. **紧扰动与低阶不变性**：若 $B \in \mathrm{PDO}^{(m-1)}(E,F)$ 为任意低阶微分算子，则 $D+B$ 仍椭圆且 $\operatorname{ind}(D+B) = \operatorname{ind}(D)$。
> 3. **同伦不变性**：若 $\{D_t\}_{t\in[0,1]} \subset \mathrm{PDO}^{(m)}(E,F)$ 是一族系数连续依赖于 $t$ 的椭圆微分算子，则 $\operatorname{ind}(D_0) = \operatorname{ind}(D_1)$。特别地，$\operatorname{ind}(D)$ 仅取决于主符号 $\sigma_m(D)$ 在椭圆符号中的同伦类；允许伪微分算子后，它进一步仅取决于紧支 $K$-理论类 $[\sigma_m(D)] \in K(T^*M)$。

**证明.** (1) 零阶椭圆算子是丛同构，此时结论显然。以下设 $m\ge1$。由紧流形上的椭圆正则性与 Gå{}rding 先验估计（参见卷三第 16 章），对任意 $s\in{\mathbb{R}}$ 存在常数 $C_s>0$ 使得

$$
\|u\|_{H^{s+m}} \le C_s\bigl(\|Du\|_{H^s} + \|u\|_{H^s}\bigr),
  \quad \forall u\in H^{s+m}(E). \tag{19.2}
$$

在 $\ker D$ 上有 $\|u\|_{H^{s+m}} \le C_s \|u\|_{H^s}$。由 Rellich–Kondrachov 紧嵌入定理（$M$ 紧致），嵌入 $H^{s+m}(E) \hookrightarrow H^s(E)$ 是紧算子，故 $\ker D$ 中的闭单位球在 $H^{s+m}$ 中紧致，从而 $\dim\ker D < \infty$；递推使用正则性可得 $\ker D \subset \bigcap_s H^s(E) = \Gamma(E)$。因 $\sigma_m(D^*)(\xi) = (-1)^m\sigma_m(D)(\xi)^*$ 对 $\xi\neq 0$ 亦为同构，故 $D^*$ 同样椭圆，$\dim\ker D^* < \infty$ 且 $\ker D^* \subset \Gamma(F)$。

其次证明 $\operatorname{im} D$ 在 $L^2(F)$ 中闭。取正交补 $V = (\ker D)^\perp \subset H^m(E)$，断言存在 $c>0$ 使 $\|u\|_{H^m} \le c\|Du\|_{L^2}$ 对一切 $u\in V$ 成立。如若不然，存在单位列 $\{u_k\}\subset V$（$\|u_k\|_{H^m}=1$）满足 $Du_k \to 0$ 于 $L^2$。由 Rellich 紧性，提取子列使 $u_{k_j}$ 在 $L^2$ 中收敛；再据 (19.2) 知 $\{u_{k_j}\}$ 在 $H^m$ 中 Cauchy 收敛至某 $u\in V$，满足 $\|u\|_{H^m}=1$ 且 $Du=0$，与 $u\in (\ker D)^\perp$ 矛盾。该估计立即推出 $\operatorname{im} D$ 闭，从而 $\operatorname{coker} D \cong (\operatorname{im} D)^\perp = \ker D^*$，对任意 $s$，同样的反证法给出 $H^s$ 中的闭值域；其在 $H^{-s}$ 中的零化子由椭圆正则性仍是光滑的 $\ker D^*$。故 $D$ 为 Fredholm 算子且 $\operatorname{ind}(D) = \dim\ker D - \dim\ker D^*$。

(2) 任一 $B\in\mathrm{PDO}^{(m-1)}(E,F)$ 作为映射 $H^m(E)\to H^1(F) \hookrightarrow L^2(F)$ 是有界算子与紧嵌入的复合，因而是紧算子。调用卷三第 12 章中 Fredholm 指标的紧扰动不变性（与连续扰动局部常值性），立即得出 $\operatorname{ind}(D+B) = \operatorname{ind}(D)$。

(3) 当 $D_t$ 系数关于 $t\in[0,1]$ 连续变化时，$t \mapsto D_t \in \mathcal{B}(H^m(E), L^2(F))$ 在算子范数下连续。由于 Fredholm 算子集 $\mathrm{Fred}(H^m(E), L^2(F))$ 是开集且指标映射 $\operatorname{ind}: \mathrm{Fred} \to {\mathbb{Z}}$ 局部常值（卷三第 12 章），连通区间 $[0,1]$ 上的连续函数 $t\mapsto \operatorname{ind}(D_t)$ 必为常数，故 $\operatorname{ind}(D_0)=\operatorname{ind}(D_1)$。若两个同阶椭圆算子具有同伦的主符号，可经单位分解构造连接二者的主符号同伦对应的椭圆算子族，结合 (2) 的低阶不变性即知指标仅依赖主符号的同伦类。 $\blacksquare$

> [!WARNING] 自伴算子与奇数维闭流形上的零指标情形
> 在首次计算椭圆算子指标时，有两类容易混淆的“恒为零”情形需要注意：
>
> 1. **形式自伴算子指标恒为零**：若 $E=F$ 且 $D = D^*$，则 $\ker D = \ker D^*$，故 $\operatorname{ind}(D) = 0$。例如未分次的 Hodge 算子 $\mathrm{d}+\mathrm{d}^*: \Omega^\bullet(M)\to\Omega^\bullet(M)$ 以及完整的 Spin Dirac 算子 $D: \Gamma(\mathbb{S})\to\Gamma(\mathbb{S})$ 都是形式自伴的，指标皆为零。唯有利用 ${\mathbb{Z}}/2$-分次 $E = E^+ \oplus E^-$（要求 $D$ 为奇算子，把正部映到负部），限制出非自伴的手征分量 $D^+: \Gamma(E^+)\to\Gamma(E^-)$（其伴随为 $D^-: \Gamma(E^-)\to\Gamma(E^+)$），才可能得到非零的指标 $\operatorname{ind}(D^+)$。
> 2. **奇数维闭流形上所有局部微分算子指标恒为零**：设 $\dim M = 2k+1$ 为奇数，$D\in\mathrm{PDO}^{(m)}(E,F)$ 为任意椭圆线性微分算子，则必有 $\operatorname{ind}(D)=0$。其根源在于主符号的齐次宇称：$\sigma_m(D)(x,-\xi) = (-1)^m\sigma_m(D)(x,\xi)$。在余切球丛 $S(T^*M)$ 中，纤维是偶数维球面 $S^{2k}$，纤维上的对跖映射 $\xi\mapsto -\xi$ 反转定向（映射度 $(-1)^{2k+1}=-1$），因此 $S(T^*M)$ 上对跖自同胚反转总空间定向，却只将符号类 $[\sigma_m(D)]$ 乘以可同伦于恒等的常数标量变换，从而在指标积分中迫使 $\operatorname{ind}(D) = -\operatorname{ind}(D) \implies \operatorname{ind}(D)=0$。
>
> 值得对照的是：对圆周 $S^1$ 上的光滑非零值函数 $a$，把 Hardy 空间上的 Toeplitz 算子 $T_a=P_+m_a|_{\operatorname{im} P_+}$ 在负频率空间上按恒等延拓，得到指标不变的零阶**伪微分算子** $P_+m_aP_++(1-P_+)$。其主符号在零维余切球面 $S^0 = \{+1, -1\}$ 上分别取 $a(\theta)$ 与 $1$，打破了正负频率间的多项式对称性，因此可以产生非零指标 $-\mathrm{wind}(a)$（第 19.4 节代码将直接演示这一现象）。

## 19.2 四大经典几何特例的统一

在明确解析指标仅依赖于主符号的拓扑类后，Atiyah–Singer 指标定理给出了用特征类上同调积分计算该整数的普遍公式。

> [!IMPORTANT] 定理 19.6（Atiyah–Singer 指标定理）
> 设 $M$ 为 $n$ 维紧无边定向光滑流形。
>
> 1. **一般上同调形式**：对任意椭圆（伪）微分算子 $D: \Gamma(E)\to\Gamma(F)$，其解析指标等于拓扑指标：
>
> $$
> \operatorname{ind}(D) = (-1)^n \int_{T^*M} \operatorname{ch}\bigl([\sigma(D)]\bigr)\,\pi^*\operatorname{td}(T_{\mathbb{C}} M), \tag{19.3}
> $$
>
>   其中 $[\sigma(D)]\in K(T^*M)$ 为主符号决定的紧支 $K$-理论差类，$\operatorname{ch}: K(T^*M)\to H^{\mathrm{even}}_c(T^*M;{\mathbb{Q}})$ 为 Chern 特征，$\operatorname{td}(T_{\mathbb{C}} M)$ 为复化切丛的 Todd 类；$T^*M$ 取如下定向：在局部坐标 $(x^1,\dots,x^n,\xi_1,\dots,\xi_n)$ 下以 $\mathrm{d} x^1\wedge\mathrm{d}\xi_1\wedge\cdots\wedge\mathrm{d} x^n\wedge\mathrm{d}\xi_n$ 为正（即把 $T_{(x,\xi)}(T^*M)\cong T_xM\otimes{\mathbb{C}}$ 中底流形方向视为实部、纤维方向视为虚部所得的殆复定向，它与坐标选取及 $M$ 的定向无关）。符号因子 $(-1)^n$ 依赖于这一定向约定：例如 $n=1$ 时，$S^1$ 上 Toeplitz 算子 $T_{e^{ik\theta}}$ 的符号类满足 $\int_{T^*S^1}\operatorname{ch}([\sigma]) = k$，与 $\operatorname{ind} = -k$ 相符。
> 2. **扭转 Dirac 算子主公式**：若 $n=2m$ 为偶数，$M$ 为 Spin 流形，$\mathbb{S} = \mathbb{S}^+\oplus\mathbb{S}^-$ 为旋量丛，$E\to M$ 为带联络的复向量丛，则扭转手征 Dirac 算子 $D_E^+: \Gamma(\mathbb{S}^+\otimes E)\to\Gamma(\mathbb{S}^-\otimes E)$ 满足
>
> $$
> \operatorname{ind}(D_E^+) = \int_M \widehat{A}(TM)\,\operatorname{ch}(E), \tag{19.4}
> $$
>
>   其中 $\widehat{A}(TM) \in H^{4\bullet}(M;{\mathbb{Q}})$ 为 Hirzebruch $\widehat{A}$-类（取最高 $2m$ 次分量积分）。

在偶数维定向流形上，即便没有整体 Spin 结构，几何 Dirac 丛仍可局部写成 $\mathbb{S}\otimes E_{\mathrm{loc}}$。更换局部旋量提升时出现的符号不影响扭转曲率的迹，因而 $\operatorname{ch}(E_{\mathrm{loc}})$ 仍有全局意义（分次扭转时取超迹）。一般指标公式 (19.3) 的 Clifford 模版本仍以 $\widehat{A}(TM)\,\operatorname{ch}(E_{\mathrm{loc}})$ 为被积式。设 $TM\otimes{\mathbb{C}}$ 在分裂原理（参见第 16.2 节）下分解为形式 Chern 根 $\pm x_1, \dots, \pm x_m$（其中 $x_j$ 为 2 次上同调类，Pontrjagin 类由 $\prod_{j=1}^m (1+x_j^2) = 1 + p_1 + p_2 + \cdots$ 确定，Euler 类 $e(TM) = \prod_{j=1}^m x_j$）。回顾 Hirzebruch 乘性特征类的生成幂级数：

$$
\begin{aligned}
\widehat{A}(TM) &= \prod_{j=1}^m \frac{x_j/2}{\sinh(x_j/2)}
  = 1 - \frac{1}{24}p_1 + \frac{7p_1^2 - 4p_2}{5760} + \cdots, \\
  \mathrm{L}(TM) &= \prod_{j=1}^m \frac{x_j}{\tanh x_j}
  = 1 + \frac{1}{3}p_1 + \frac{7p_2 - p_1^2}{45} + \cdots, \\
  \operatorname{td}(T^{1,0}M) &= \prod_{j=1}^m \frac{x_j}{1 - e^{-x_j}}
  = 1 + \frac{1}{2}c_1 + \frac{c_1^2 + c_2}{12} + \frac{c_1 c_2}{24} + \cdots.
\end{aligned}
$$

### 19.2.1 特例一：Chern–Gauss–Bonnet 定理

> [!IMPORTANT] 推论 19.7（Chern–Gauss–Bonnet 定理）
> 设 $(M^{2m},g)$ 为紧定向偶数维黎曼流形，$\Omega$ 为 Levi-Civita 联络的曲率 2-形式矩阵。考虑分次 Hodge–de Rham 算子 $D_{\mathrm{dR}}^+ = \mathrm{d}+\mathrm{d}^*: \Omega^{\mathrm{even}}(M) \to \Omega^{\mathrm{odd}}(M)$，则
>
> $$
> \chi(M) = \operatorname{ind}(D_{\mathrm{dR}}^+) = \int_M e(TM)
>   = \int_M \operatorname{Pf}\!\left(\frac{1}{2\pi}\Omega\right). \tag{19.5}
> $$
>
> 特别地，当 $m=1$（紧定向曲面 $\Sigma_g$）时，还原经典 Gauss–Bonnet 公式 $\frac{1}{2\pi}\int_{\Sigma_g} K\,\mathrm{d} A = 2-2g$。

**证明.** 由 Hodge 定理（参见第 17.1 节），$D_{\mathrm{dR}}^+ u = 0 \iff \Delta u = 0$，因此 $\ker D_{\mathrm{dR}}^+ = \bigoplus_{p} \mathcal{H}^{2p}(M)$，$\ker (D_{\mathrm{dR}}^+)^* = \ker D_{\mathrm{dR}}^- = \bigoplus_{p} \mathcal{H}^{2p+1}(M)$。由 $\dim\mathcal{H}^k(M) = b_k(M)$ 立刻得到解析指标

$$
\operatorname{ind}(D_{\mathrm{dR}}^+) = \sum_{k=0}^{2m} (-1)^k b_k(M) = \chi(M).
$$

在拓扑侧，复化外代数丛作为 Clifford 模同构于旋量丛的张量积 $\Lambda^\bullet T_{\mathbb{C}}^*M \cong \mathbb{S}\otimes\mathbb{S}^*$，其中偶数/奇数形式分解 $\Lambda^{\mathrm{even}} = \bigl(\mathbb{S}^+\otimes(\mathbb{S}^+)^*\bigr) \oplus \bigl(\mathbb{S}^-\otimes(\mathbb{S}^-)^*\bigr)$ 与 $\Lambda^{\mathrm{odd}} = \bigl(\mathbb{S}^+\otimes(\mathbb{S}^-)^*\bigr) \oplus \bigl(\mathbb{S}^-\otimes(\mathbb{S}^+)^*\bigr)$ 对应于以对偶虚拟丛 $E_{\mathrm{dR}} = (\mathbb{S}^+)^* - (\mathbb{S}^-)^*$ 扭转 $\mathbb{S}$。由 Spin 群权分解知 $\mathbb{S}^\pm$ 的权为 $\frac{1}{2}(\pm x_1 \pm \cdots \pm x_m)$（正号个数为偶/奇，与下文 $\Lambda^{0,\bullet}T^*M\cong\mathbb{S}\otimes K_M^{-1/2}$ 一致），从而对偶丛 $(\mathbb{S}^\pm)^*$ 的权恰为负号个数偶/奇，故其 Chern 特征之差为

$$
\operatorname{ch}\bigl((\mathbb{S}^+)^* - (\mathbb{S}^-)^*\bigr)
  = \prod_{j=1}^m \bigl(e^{x_j/2} - e^{-x_j/2}\bigr)
  = \prod_{j=1}^m 2\sinh(x_j/2).
$$

代入扭转 Dirac 指标公式 (19.4)，各项双曲正弦严格约去：

$$
\begin{aligned}
\widehat{A}(TM)\,\operatorname{ch}\bigl((\mathbb{S}^+)^* - (\mathbb{S}^-)^*\bigr)
  &= \prod_{j=1}^m \frac{x_j/2}{\sinh(x_j/2)} \cdot 2\sinh(x_j/2) \\
  &= \prod_{j=1}^m x_j = e(TM).
\end{aligned}
$$

结合 Chern–Weil 理论中 Euler 类的 Pfaffian 表示 $e(TM) = [\operatorname{Pf}(\frac{1}{2\pi}\Omega)]$（参见第 16.2 节），即证 (19.5)。当 $m=1$ 时，按第 4.2 节与第 16.2 节的约定 $\Omega^1{}_2 = K\,\mathrm{d} A$，即 $\Omega = \begin{pmatrix}0 & K\,\mathrm{d} A\\ -K\,\mathrm{d} A & 0\end{pmatrix}$，$\operatorname{Pf}(\frac{1}{2\pi}\Omega) = \frac{1}{2\pi}K\,\mathrm{d} A$，而 $\chi(\Sigma_g)=2-2g$，公式精准还原。 $\blacksquare$

### 19.2.2 特例二：Hirzebruch 符号差定理

设 $M^{4k}$ 为 $4k$ 维紧定向黎曼流形。中维上同调 $H^{2k}(M;{\mathbb{R}})$ 上装备非退化对称双线性**交截形式**

$$
I_M(\alpha, \beta) \coloneqq \int_M \alpha \wedge \beta.
$$

记 $b_{2k}^+$ 与 $b_{2k}^-$ 分别为 $I_M$ 的正、负惯性指数，定义 $M$ 的**符号差**（signature）为 $\sigma(M) \coloneqq b_{2k}^+ - b_{2k}^- \in {\mathbb{Z}}$。由 Poincaré–Lefschetz 对偶及偶对 $(N, M)$ 的上同调长正合序列可知，$\sigma(M)$ 是定向配边不变量：若 $M^{4k} = \partial N^{4k+1}$ 为紧定向流形边界，则 $i^*H^{2k}(N;{\mathbb{R}})\subset H^{2k}(M;{\mathbb{R}})$ 是半维迷向子空间，从而 $\sigma(M)=0$。

为用椭圆算子刻画 $\sigma(M)$，在复微分形式丛 $\Omega_{\mathbb{C}}^\bullet(M)$ 上引入线性对合算子 $\tau$: 对 $p$-形式 $\alpha\in\Omega_{\mathbb{C}}^p(M)$ 规定

$$
\tau(\alpha) \coloneqq i^{p(p-1)+2k} * \alpha. \tag{19.6}
$$

容易直接检验：在 $4k$ 维定向流形上 $*^2 = (-1)^{p(4k-p)} = (-1)^p$，而 $i^{2p(p-1)+4k} = (-1)^{p(p-1)} = 1$ 且 $* \alpha$ 次数为 $4k-p$，核验指数 $(4k-p)(4k-p-1) + p(p-1) + 4k \equiv 2p^2 \equiv 2p \pmod 4$，故 $\tau^2(\alpha) = i^{2p}(-1)^p\alpha = \alpha$。类似地，利用 $\mathrm{d}^* = -*\mathrm{d}*$ 可直接验证 $\tau\mathrm{d} = -\mathrm{d}^*\tau$ 且 $\tau\mathrm{d}^* = -\mathrm{d}\tau$，从而 $\tau$ 与 $D = \mathrm{d}+\mathrm{d}^*$ 严格反交换：$\tau D = -D\tau$。

按 $\tau$ 的 $\pm 1$ 特征空间将复形式分解为 $\Omega_{\mathbb{C}}^\bullet(M) = \Omega^+(M)\oplus\Omega^-(M)$，并将 $D$ 限制为**符号差算子** $D_{\mathrm{sig}}^+ \coloneqq \mathrm{d}+\mathrm{d}^*: \Omega^+(M) \to \Omega^-(M)$。

> [!IMPORTANT] 推论 19.8（Hirzebruch 符号差定理）
> 对任意 $4k$ 维紧定向黎曼流形 $M$，符号差算子 $D_{\mathrm{sig}}^+$ 的解析指标等于流形符号差 $\sigma(M)$，并满足
>
> $$
> \sigma(M) = \operatorname{ind}(D_{\mathrm{sig}}^+) = \int_M \mathrm{L}(TM). \tag{19.7}
> $$
>
> 特别地，在 4 维与 8 维有显式公式：
>
> $$
> \sigma(M^4) = \frac{1}{3}\int_{M^4} p_1(TM), \quad
>   \sigma(M^8) = \frac{1}{45}\int_{M^8}\bigl(7p_2(TM) - p_1(TM)^2\bigr).
> $$

**证明.** 首先计算解析指标。因 $\tau$ 与 $\Delta = D^2$ 交换，调和空间分解为 $\mathcal{H}^\bullet_{\mathbb{C}}(M) = \mathcal{H}^+ \oplus \mathcal{H}^-$，于是 $\operatorname{ind}(D_{\mathrm{sig}}^+) = \dim\mathcal{H}^+ - \dim\mathcal{H}^-$。对任意 $p\neq 2k$，对合 $\tau$ 将 $\mathcal{H}^p$ 同构地映到 $\mathcal{H}^{4k-p}$，于是对任意 $\alpha\in\mathcal{H}^p$，向量 $\alpha+\tau\alpha \in \mathcal{H}^+$ 与 $\alpha-\tau\alpha \in \mathcal{H}^-$ 构成一一配对，所有非中维调和形式在维数差中完全抵消。仅剩中维 $p=2k$，此时 $i^{2k(2k-1)+2k} = i^{4k^2} = 1$，即 $\tau|_{\mathcal{H}^{2k}} = *$。对实调和 $2k$-形式 $\alpha\in\mathcal{H}^{2k}(M;{\mathbb{R}})$，若 $*\alpha = \pm\alpha$，则

$$
I_M(\alpha,\alpha) = \int_M \alpha\wedge\alpha = \pm\int_M \alpha\wedge*\alpha = \pm\|\alpha\|_{L^2}^2,
$$

从而 $\mathcal{H}^{2k,\pm}$ 恰好是交截形式 $I_M$ 的极大正定与负定子空间，于是 $\operatorname{ind}(D_{\mathrm{sig}}^+) = \dim\mathcal{H}^{2k,+} - \dim\mathcal{H}^{2k,-} = b_{2k}^+ - b_{2k}^- = \sigma(M)$。

在拓扑侧，符号差算子的 ${\mathbb{Z}}/2$-分次对应于以整个旋量丛 $E_{\mathrm{sig}} = \mathbb{S}^+ \oplus \mathbb{S}^-$ 扭转 $\mathbb{S}$（记 $m=2k$），其 Chern 特征为

$$
\operatorname{ch}(\mathbb{S}^+ \oplus \mathbb{S}^-)
  = \prod_{j=1}^{2k} \bigl(e^{x_j/2} + e^{-x_j/2}\bigr)
  = \prod_{j=1}^{2k} 2\cosh(x_j/2).
$$

代入 (19.4)，注意到只需取最高 $4k$ 次分量，因 $\frac{x_j/2}{\sinh(x_j/2)}\cdot 2\cosh(x_j/2) = \frac{x_j}{\tanh(x_j/2)} = 2\,\frac{x_j/2}{\tanh(x_j/2)}$，将每个 $x_j$ 的系数作齐次 2 次伸缩后，最高 $2k$ 个因子 $2$ 恰好与 $(x_j/2)^{2k}$ 中的 $2^{-2k}$ 精确相消：

$$
\left[\prod_{j=1}^{2k} \frac{x_j}{\tanh(x_j/2)}\right]_{4k}
  = \left[\prod_{j=1}^{2k} \frac{x_j}{\tanh x_j}\right]_{4k}
  = \bigl[\mathrm{L}(TM)\bigr]_{4k}.
$$

由此即得 $\sigma(M) = \int_M \mathrm{L}(TM)$。 $\blacksquare$

#### 例 19.9（${\mathbb{CP}}^2$ 符号差验算与整性推论）

在复射影平面 ${\mathbb{CP}}^2$ 上，令 $h = c_1({\mathcal{O}}(1)) \in H^2({\mathbb{CP}}^2;{\mathbb{Z}})$ 为标准生成元（满足 $\int_{{\mathbb{CP}}^2} h^2 = 1$）。由 Euler 短正合列得全 Chern 类 $c(T{\mathbb{CP}}^2) = (1+h)^3 = 1 + 3h + 3h^2$，进而 $p_1(T{\mathbb{CP}}^2) = c_1^2 - 2c_2 = (3h)^2 - 2(3h^2) = 3h^2$。代入 Hirzebruch 公式得

$$
\sigma({\mathbb{CP}}^2) = \int_{{\mathbb{CP}}^2} \frac{1}{3}p_1(T{\mathbb{CP}}^2) = \int_{{\mathbb{CP}}^2} h^2 = 1,
$$

与 ${\mathbb{CP}}^1\subset{\mathbb{CP}}^2$ 自交数为 $+1$ 完全一致。更一般地，因 $\sigma(M^4)\in{\mathbb{Z}}$，定理立即蕴含非平凡的**整性定理**：对任意闭定向 4-流形 $M^4$，其第一 Pontrjagin 数 $\int_{M^4} p_1(TM)$ 必为 $3$ 的倍数（而任意一般实向量丛 $V\to M^4$ 的 $p_1(V)$ 并不具备此整除性）。

### 19.2.3 特例三：Hirzebruch–Riemann–Roch 定理

> [!IMPORTANT] 推论 19.10（Hirzebruch–Riemann–Roch 定理）
> 设 $M$ 为复 $m$ 维紧复流形，$E\to M$ 为全纯向量丛。考虑扭转 Dolbeault 算子 $D_E^+ = \sqrt{2}(\bar{\partial}_E + \bar{\partial}_E^*): \Omega^{0,\mathrm{even}}(M,E) \to \Omega^{0,\mathrm{odd}}(M,E)$，则全纯 Euler 示性数满足
>
> $$
> \chi(M,E) \coloneqq \sum_{q=0}^m (-1)^q \dim_{\mathbb{C}} H^{0,q}_{\bar{\partial}}(M,E)
>   = \operatorname{ind}(D_E^+) = \int_M \operatorname{ch}(E)\,\operatorname{td}(T^{1,0}M). \tag{19.8}
> $$
>
> 当 $m=1$（亏格 $g$ 的紧 Riemann 曲面 $C$）且 $L\to C$ 为全纯线丛时，还原经典 Riemann–Roch 公式：
>
> $$
> h^0(C,L) - h^1(C,L) = \deg(L) + 1 - g.
> $$

**证明.** 由复流形上的 Dolbeault–Hodge 定理（参见第 17.1 节与第 18.2 节），$\ker D_E^+ \cong \bigoplus_{q\text{ 偶}} H^{0,q}_{\bar{\partial}}(M,E)$ 且 $\ker D_E^- \cong \bigoplus_{q\text{ 奇}} H^{0,q}_{\bar{\partial}}(M,E)$，故 $\operatorname{ind}(D_E^+) = \chi(M,E)$。在拓扑侧，反全纯外代数丛 $\Lambda^{0,\bullet}T^*M$ 构成一个典范的 $\mathrm{Spin}^c$ 旋量丛：若记 $T^{1,0}M$ 的形式 Chern 根为 $x_1,\dots,x_m$，则 $K_M = \det(T^{*1,0}M)$ 的第一 Chern 类为 $-\sum_j x_j$，局部上有同构 $\Lambda^{0,\bullet}T^*M \cong \mathbb{S}\otimes K_M^{-1/2}$。于是以 $E$ 扭转对应于向 $\mathbb{S}$ 乘上局部扭转丛 $K_M^{-1/2}\otimes E$，其 Chern 特征含因子 $\operatorname{ch}(K_M^{-1/2}) = \prod_{j=1}^m e^{x_j/2}$。代入 (19.4) 计算乘积：

$$
\widehat{A}(TM)\,\operatorname{ch}(K_M^{-1/2})
  = \prod_{j=1}^m \frac{x_j/2}{\sinh(x_j/2)}\,e^{x_j/2}
  = \prod_{j=1}^m \frac{x_j}{1 - e^{-x_j}} = \operatorname{td}(T^{1,0}M),
$$

立得 $\chi(M,E) = \int_M \operatorname{ch}(E)\,\operatorname{td}(T^{1,0}M)$。当 $m=1$ 时，$\operatorname{ch}(L)=1+c_1(L)$，$\operatorname{td}(TC)=1+\frac{1}{2}c_1(TC)$，而 $\int_C c_1(TC) = \chi(C) = 2-2g$、$\int_C c_1(L) = \deg(L)$，取 2 次分量积分即得 $\chi(C,L) = \deg(L) + 1 - g$（衔接卷四第 12 章代数曲线上的 Riemann–Roch 定理）。 $\blacksquare$

### 19.2.4 特例四：Spin Dirac 指标与正标量曲率障碍

对偶数维紧 Spin 流形 $M^{2m}$ 上的非扭转手征 Dirac 算子 $D^+: \Gamma(\mathbb{S}^+)\to\Gamma(\mathbb{S}^-)$，取 $E = \underline{{\mathbb{C}}}$ 立即得到

$$
\operatorname{ind}(D^+) = \int_M \widehat{A}(TM) \eqqcolon \widehat{A}(M) \in {\mathbb{Z}}. \tag{19.9}
$$

由于 $\widehat{A}(TM)$ 仅含 $4k$ 次 Pontrjagin 多项式，当 $\dim M \equiv 2 \pmod 4$ 时 $\widehat{A}(M) = 0$；当 $\dim M = 4k$ 时，$\widehat{A}(M)$ 是 Spin 流形的整值示性数（且当 $k$ 为奇数如 $4$ 维时，因旋量丛具四元数结构，$\dim_{\mathbb{C}}\ker D^\pm$ 必为偶数，故 $\widehat{A}(M^4) \in 2{\mathbb{Z}}$——这正是 Rokhlin 定理“闭 Spin $4$-流形符号差被 $16$ 整除”的指标论证明：$\sigma = \frac{1}{3}p_1 = -8(-\frac{1}{24}p_1) = -8\widehat{A}(M^4) \in 16{\mathbb{Z}}$）。

> [!IMPORTANT] 推论 19.11（Lichnerowicz 正标量曲率障碍定理）
> 设 $M^{4k}$ 为紧连通 Spin 流形。若 $\widehat{A}(M) \neq 0$，则 $M$ 上不存在任何标量曲率处处非负且不恒为零（特别地，处处严格为正 $\operatorname{Scal}_g > 0$）的黎曼度规 $g$。特别地，$K3$ 曲面不允许正标量曲率度规。

**证明.** 反设 $M$ 上存在黎曼度规 $g$ 满足 $\operatorname{Scal}_g \ge 0$ 且不恒为零。直接调用第 16 章的 Lichnerowicz 消失定理（推论 16.19），立得 $\ker D^+ = \ker D^- = 0$。结合指标公式 (19.9)，推出 $\widehat{A}(M) = \operatorname{ind}(D^+) = 0$，与假设矛盾。

所有 $K3$ 曲面彼此微分同胚，故可取 ${\mathbb{CP}}^3$ 中光滑 4 次超曲面 $X_4$ 作计算。由法丛正合列的光滑分裂 $T{\mathbb{CP}}^3|_{X_4} \cong TX_4 \oplus {\mathcal{O}}(4)|_{X_4}$ 得全 Chern 类

$$
c(TX_4) = \frac{(1+h)^4}{1+4h}\Big|_{X_4} = 1 + 6h^2\big|_{X_4}.
$$

因 $c_1(TX_4)=0$，故第二 Stiefel–Whitney 类 $w_2(X_4) \equiv c_1 \equiv 0 \pmod 2$，即 $K3$ 是 Spin 流形。又 $\int_{X_4} h^2 = 4$，故 $c_2(K3)=24$，$p_1(K3) = c_1^2 - 2c_2 = -48$，由此算出

$$
\widehat{A}(K3) = -\frac{1}{24}\int_{K3} p_1(K3) = -\frac{-48}{24} = 2 \neq 0,
$$

故 $K3$ 曲面不允许任何正标量曲率度规。 $\blacksquare$

表 19.1 系统汇总了上述四大经典几何定理在 Atiyah–Singer 指标框架下的统一对应。

**表 19.1：四大经典几何定理的 Atiyah–Singer 指标统一对照**

| 经典定理 | 算子 $D^+$ | 解析指标 | 拓扑指标积分 |
| --- | --- | --- | --- |
| Chern–Gauss–Bonnet | $\mathrm{d}+\mathrm{d}^*:\Omega^{\mathrm{ev}}\to\Omega^{\mathrm{od}}$ | Euler 示性数 $\chi(M)$ | $\int_M e(TM)=\int_M\operatorname{Pf}(\frac{\Omega}{2\pi})$ |
| Hirzebruch 符号差 | $\mathrm{d}+\mathrm{d}^*:\Omega^+\to\Omega^-$ | 符号差 $\sigma(M^{4k})$ | $\int_M \mathrm{L}(TM)$ |
| Hirzebruch–Riemann–Roch | $\sqrt{2}(\bar{\partial}_E+\bar{\partial}_E^*)$ | 全纯示性数 $\chi(M,E)$ | $\int_M \operatorname{ch}(E)\,\operatorname{td}(T^{1,0}M)$ |
| Spin Dirac 指标 | $D^+:\Gamma(\mathbb{S}^+)\to\Gamma(\mathbb{S}^-)$ | 手征旋量差 $\operatorname{ind}(D^+)$ | $\int_M \widehat{A}(TM)$（正 $\operatorname{Scal}$ 障碍） |

## 19.3 热核渐近展开、McKean–Singer 公式与证明鸟瞰

指标定理最直接揭示“局部几何曲率何以聚合成整体拓扑整数”的桥梁，是热方程半群在 ${\mathbb{Z}}/2$-分次空间上的超迹公式。

### 19.3.1 超迹与 McKean–Singer 公式的完整证明

设 $H = H^+ \oplus H^-$ 为 ${\mathbb{Z}}/2$-分次 Hilbert 空间，分次对合 $\varepsilon|_{H^\pm} = \pm\mathrm{id}$。称算子 $A\in\mathcal{B}(H)$ 为偶算子若 $A\varepsilon=\varepsilon A$（块对角），称其为奇算子若 $A\varepsilon=-\varepsilon A$（块反对角）。

> [!NOTE] 定义 19.12（超迹）
> 对 ${\mathbb{Z}}/2$-分次 Hilbert 空间 $H=H^+\oplus H^-$ 上的任意迹类算子 $A = \begin{pmatrix}A_{++} & A_{+-}\\ A_{-+} & A_{--}\end{pmatrix}$，定义其**超迹**（supertrace）为
>
> $$
> \operatorname{str}(A) \coloneqq \operatorname{tr}(\varepsilon A) = \operatorname{tr}(A_{++}) - \operatorname{tr}(A_{--}).
> $$

仿照超范畴中的 Koszul 符号律（参见卷一第 13 章），对两个齐次算子定义超换位子 $[A,B]_s \coloneqq AB - (-1)^{|A||B|}BA$；若 $A,B$ 中之一为迹类、另一有界，则直接分块展开可证 $\operatorname{str}([A,B]_s) = 0$。

现在设 $E = E^+\oplus E^-$ 为紧黎曼流形 $(M^n,g)$ 上的 ${\mathbb{Z}}/2$-分次 Hermite 向量丛，$D: \Gamma(E)\to\Gamma(E)$ 为一阶奇形式自伴椭圆微分算子（如前述全部几何 Dirac 算子），分块写为

$$
D = \begin{pmatrix} 0 & D^- \\ D^+ & 0 \end{pmatrix},
  \quad D^- = (D^+)^*,
  \quad D^2 = \begin{pmatrix} D^- D^+ & 0 \\ 0 & D^+ D^- \end{pmatrix}.
$$

记 $\Delta^+ \coloneqq D^- D^+$、$\Delta^- \coloneqq D^+ D^-$，二者皆为二阶非负自伴椭圆算子。由紧流形上椭圆算子谱定理（参见第 17.1 节与卷三第 12、16 章），$L^2(E^\pm)$ 有由光滑特征截面构成的标准正交基，对应离散特征值 $0 \le \lambda_0^\pm \le \lambda_1^\pm \le \cdots \to +\infty$，且由椭圆算子的 Weyl 律有 $N(\Lambda) \coloneqq \#\{\lambda_j \le \Lambda\}=O(\Lambda^{n/2})$。当 $D$ 为 Dirac 型时，$D^2$ 具有与标量 Laplacian 相同的主符号乘以恒等，故同定理 17.9 有 $N(\Lambda)\sim \frac{\omega_n}{(2\pi)^n}\operatorname{rank}(E^\pm)\operatorname{Vol}(M)\,\Lambda^{n/2}$。因此对任意 $t>0$，热半群 $e^{-t D^2}$ 皆为迹类算子（级数 $\sum_j e^{-t\lambda_j}$ 绝对收敛），且具有光滑积分核（热核）$k_t(x,y) \in \operatorname{Hom}(E_y, E_x)$，满足

$$
\bigl(e^{-t D^2} u\bigr)(x) = \int_M k_t(x,y)\,u(y)\,\mathrm{d}\operatorname{Vol}_g(y),
  \quad \operatorname{str}\bigl(e^{-t D^2}\bigr) = \int_M \operatorname{str}\bigl(k_t(x,x)\bigr)\,\mathrm{d}\operatorname{Vol}_g(x).
$$

> [!IMPORTANT] 定理 19.13（McKean–Singer 超迹公式）
> 对任意 $t > 0$，热算子 $e^{-t D^2}$ 的超迹与时间 $t$ 无关，且恒等于 $D^+$ 的解析指标：
>
> $$
> \operatorname{ind}(D^+) = \operatorname{str}\bigl(e^{-t D^2}\bigr)
>   = \operatorname{tr}\bigl(e^{-t D^- D^+}\bigr) - \operatorname{tr}\bigl(e^{-t D^+ D^-}\bigr). \tag{19.10}
> $$

**证明.** 对每个非负实数 $\lambda \ge 0$，记 $E_\lambda^\pm \coloneqq \ker(\Delta^\pm - \lambda\,\mathrm{id}) \subset \Gamma(E^\pm)$ 为对应的有限维特征空间。首先注意到

$$
D^+(D^- D^+) = (D^+ D^-)D^+, \quad D^-(D^+ D^-) = (D^- D^+)D^-,
$$

故 $D^+$ 将 $E_\lambda^+$ 映入 $E_\lambda^-$，$D^-$ 将 $E_\lambda^-$ 映入 $E_\lambda^+$。当 $\lambda > 0$ 时，定义线性映射

$$
T_\lambda \coloneqq \lambda^{-1/2} D^+: E_\lambda^+ \to E_\lambda^-,
  \quad S_\lambda \coloneqq \lambda^{-1/2} D^-: E_\lambda^- \to E_\lambda^+.
$$

对任意 $u \in E_\lambda^+$ 有 $(S_\lambda \circ T_\lambda)u = \lambda^{-1} D^- D^+ u = \lambda^{-1}(\lambda u) = u$，对任意 $v\in E_\lambda^-$ 同样有 $(T_\lambda \circ S_\lambda)v = \lambda^{-1} D^+ D^- v = v$。因此 $T_\lambda: E_\lambda^+ \xrightarrow{\sim} E_\lambda^-$ 为线性（实际上是酉）同构，从而对一切 $\lambda > 0$ 严格成立

$$
\dim E_\lambda^+ = \dim E_\lambda^-. \tag{19.11}
$$

又由 $\Delta^\pm$ 的特征空间分解及热迹级数的绝对收敛性（由上述计数函数估计保证），对任意 $t > 0$ 可将两项绝对收敛级数按特征值 $\lambda$ 合并：

$$
\begin{aligned}
\operatorname{str}\bigl(e^{-t D^2}\bigr)
  &= \sum_{\lambda \ge 0} e^{-t\lambda}\dim E_\lambda^+
   - \sum_{\lambda \ge 0} e^{-t\lambda}\dim E_\lambda^- \\
  &= \bigl(\dim E_0^+ - \dim E_0^-\bigr)
   + \sum_{\lambda > 0} e^{-t\lambda}\bigl(\dim E_\lambda^+ - \dim E_\lambda^-\bigr).
\end{aligned}
$$

由 (19.11) 知所有 $\lambda > 0$ 项逐项抵消。最后，因 $\langle D^- D^+ u, u\rangle_{L^2} = \|D^+ u\|_{L^2}^2$，故 $E_0^+ = \ker(D^- D^+) = \ker D^+$，同理 $E_0^- = \ker D^-$，遂得

$$
\operatorname{str}\bigl(e^{-t D^2}\bigr) = \dim\ker D^+ - \dim\ker D^- = \operatorname{ind}(D^+),
$$

证毕。 $\blacksquare$

亦可从微分观点直观理解 $t$ 无关性：对 $t>0$ 求导得

$$
\frac{\mathrm{d}}{\mathrm{d} t}\operatorname{str}\bigl(e^{-t D^2}\bigr)
  = -\operatorname{str}\bigl(D^2 e^{-t D^2}\bigr)
  = -\frac{1}{2}\operatorname{str}\Bigl(\bigl[D e^{-t D^2/2},\, D e^{-t D^2/2}\bigr]_s\Bigr) = 0,
$$

因为 $D e^{-t D^2/2}$ 是迹类奇算子，它与自身的超换位子恰为 $2D^2 e^{-t D^2}$。令 $t\to +\infty$ 时所有正特征值指数衰减，直接回归 $\dim\ker D^+ - \dim\ker D^-$；而令 $t\to 0^+$ 时热核高度局部化于对角线附近，把整体解析指标转化为纯局部几何积分。

### 19.3.2 热核渐近展开、超迹抵消与两条证明路线

以下设 $D$ 为 Dirac 型算子。由紧流形上二阶广义 Laplacian $D^2$ 的热核渐近理论（Minakshisundaram–Pleijel 参数核展开，其欧氏原型为卷三第 16.3 节的 Gauss 热核），当 $t\to 0^+$ 时，对角热核 $k_t(x,x)\in\operatorname{End}(E_x)$ 具有一致渐近展开

$$
k_t(x,x) \sim (4\pi t)^{-n/2} \sum_{j=0}^{\infty} a_j(x)\,t^j, \tag{19.12}
$$

其中系数 $a_j(x) \in \operatorname{End}(E_x)$ 完全由 $x$ 点处度规、联络、零阶势及曲率张量的有限阶协变导数通过普适代数多项式决定（例如标量 Laplacian 有 $a_0=1$、$a_1=\frac{1}{6}\operatorname{Scal}$）。对 (19.12) 取超迹并在 $M$ 上积分，结合 McKean–Singer 公式 (19.10) 得到

$$
\operatorname{ind}(D^+) \sim (4\pi)^{-n/2} \sum_{j=0}^\infty t^{j - n/2}
  \int_M \operatorname{str}\bigl(a_j(x)\bigr)\,\mathrm{d}\operatorname{Vol}_g(x)
  \quad (t \to 0^+).
$$

由于左端为常数整数，右端一切含负幂 $t^{j-n/2}$（$j < n/2$）的奇异项积分必定全部消失，仅当 $n=2m$ 为偶数且 $j=m$ 时余下常数项 $\operatorname{ind}(D^+) = (4\pi)^{-m}\int_M \operatorname{str}(a_m(x))\,\mathrm{d}\operatorname{Vol}_g(x)$。顺便指出，对标量 Laplacian，若对式 (19.12) 不取超迹而取普通迹 $\operatorname{tr}(e^{-t\Delta}) \sim (4\pi t)^{-n/2}\sum_{j=0}^\infty t^j \int_M \operatorname{tr}(a_j(x))\,\mathrm{d}\operatorname{Vol}_g(x)$，其首项 $\int_M a_0 = \operatorname{Vol}(M)$ 经第 17.1 节 Karamata Tauber 定理即直接给出 Weyl 特征值渐近律，次项 $\int_M a_1 = \frac{1}{6}\int_M \operatorname{Scal}\,\mathrm{d}\operatorname{Vol}_g$ 则给出总标量曲率的谱不变量刻画——局部热核展开由此同时统领了谱几何与指标理论。

从表面上看，系数 $a_m(x)$ 涉及高阶曲率导数，其复杂度随维数急剧增长；然而对由相容联络构造的几何 Dirac 算子而言（下式以旋量丛扭转 $E$ 为例），实际上连**逐点超迹** $\operatorname{str}(a_j(x))$ 对一切 $j < m$ 皆恒等于零，且 $j=m$ 时曲率导数项全部相消，仅留存 Chern–Weil 曲率多项式。这一现象在文献中常称为热核展开的**超迹抵消**（fantastic cancellations），构成了**局部指标定理**的核心：

$$
\lim_{t\to 0^+} \operatorname{str}\bigl(k_t(x,x)\bigr)\,\mathrm{d}\operatorname{Vol}_g(x)
  = \bigl[\widehat{A}(\Omega^{TM})\,\operatorname{ch}(F^E)\bigr]_{2m}.
$$

该逐点极限的现代标准证明采用**Getzler 重标度**：在固定点 $x_0$ 的法坐标中，将空间坐标按 $x \mapsto \sqrt{t}\,x$ 缩放，同时赋予 Clifford 乘法中最高次外积元素以与微分阶同权的缩放度（将 $\operatorname{C\ell}(T^*M)$ 过滤为外代数 $\Lambda^\bullet T^*M$）。在 $t\to 0^+$ 极限下，扭转 Dirac 平方 $D_E^2 = \nabla^*\nabla + \frac{1}{4}\operatorname{Scal} + c(F^E)$ 退化为欧氏空间 ${\mathbb{R}}^{2m}$ 上带常反对称矩阵 $\Omega_{x_0}$ 的**量子谐振子算子**

$$
H_0 = -\sum_{j=1}^{2m}\!\left(\partial_j - \frac{1}{4}\sum_k (\Omega_{x_0})_{jk} x^k\right)^2
  + F^E_{x_0}.
$$

借助经典 Mehler 谐振子热核公式，求出 $H_0$ 在原点处 $t=1$ 的热核值为

$$
(4\pi)^{-m}\det^{1/2}\!\left(\frac{\Omega_{x_0}/2}{\sinh(\Omega_{x_0}/2)}\right)e^{-F^E_{x_0}}.
$$

结合旋量超迹在最高次项上的 Berezin 因子 $\operatorname{str}(e_1\cdots e_{2m}) = (-2i)^m$，总前因子 $(4\pi)^{-m}(-2i)^m = \bigl(\frac{-i}{2\pi}\bigr)^m$ 恰将 $2m$ 次分量中每个 $2$-形式乘以 $\frac{-i}{2\pi}$，从而把行列式因子与外部曲率迹分别化为 $\det^{1/2}\!\left(\frac{i\Omega_{x_0}/(4\pi)}{\sinh(i\Omega_{x_0}/(4\pi))}\right) = \widehat{A}(\Omega_{x_0})$ 与 $\operatorname{tr}\bigl(e^{\frac{i}{2\pi}F^E_{x_0}}\bigr) = \operatorname{ch}(F^E_{x_0})$，直接证出局部指标定理。

### 19.3.3 带边流形的 Atiyah–Patodi–Singer 指标定理与族指标定理

标准 Atiyah–Singer 指标定理要求流形无边且针对单个固定算子；当流形带有非空边界，或算子沿参数空间连续变动时，指标理论分别延伸出边界谱不对称修正项与 $K$-理论族指标两项核心推广。

**带边流形与 APS 边界条件**：设 $(W^{2m}, g)$ 为紧定向偶数维带边 Spin 黎曼流形，边界 $\partial W = Y^{2m-1}$，并设度规与扭转丛联络在边界领口邻域 $Y\times[0,1)$（$u\in[0,1)$ 为内法向坐标）上呈乘积形式。在此领口上，手征扭转 Dirac 算子分解为

$$
D^+ = \sigma\Bigl(\frac{\partial}{\partial u} + A\Bigr),
$$

其中 $\sigma\colon S^+|_{Y}\xrightarrow{\sim} S^-|_{Y}$ 为酉丛同构（沿内法向的 Clifford 乘法），而 $A\colon \Gamma(Y, S^+|_Y)\to\Gamma(Y, S^+|_Y)$ 是边界 $Y$ 上的一阶自伴椭圆 Dirac 型算子。与 Laplace 算子的 Dirichlet/Neumann 条件不同，对一般手征 Dirac 算子 $D^+$ 存在纯拓扑障碍（主符号绕数障碍）阻止任何局部椭圆边值条件的存在。Atiyah、Patodi 与 Singer 引入了**全局谱边界条件**（APS boundary condition）：按 $A$ 的离散实谱将 $L^2(Y, S^+|_Y)$ 分解为特征子空间之和，令 $P_{\ge 0}$ 为向 $A$ 的全部非负特征值（$\lambda\ge 0$）特征空间之正交投影，规定解空间满足

$$
P_{\ge 0}\bigl(\psi|_Y\bigr) = 0.
$$

在此非局部边值条件下，$D^+_{\mathrm{APS}}$ 成为 Fredholm 算子，且其指标除体内的局部示性积分外，精确出现一项度量边界算子 $A$ 谱不对称性的全局谱不变量。

> [!NOTE] 定义 19.14（$\eta$-函数与 $\eta$-不变量）
> 设 $A$ 为闭奇维黎曼流形 $Y$ 上的一阶自伴椭圆微分算子，其非零实特征值（计重数）记为 $\{\lambda_j\neq 0\}$。定义 $A$ 的 **$\eta$-函数**（eta function）为 Dirichlet 级数
>
> $$
> \eta_A(s) \coloneqq \sum_{\lambda_j \neq 0} \operatorname{sgn}(\lambda_j)\,|\lambda_j|^{-s},
>   \qquad \operatorname{Re}(s) > \dim Y. \tag{19.13}
> $$
>
> 可证 $\eta_A(s)$ 亚纯延拓至全复平面且在原点 $s=0$ 处正则（无极点）；称实数 $\eta(A) \coloneqq \eta_A(0) \in {\mathbb{R}}$ 为 $A$ 的**$\eta$-不变量**（eta invariant），并记零模维数 $h(A) \coloneqq \dim\ker A$。

> [!IMPORTANT] 定理 19.15（Atiyah–Patodi–Singer 带边指标定理）
> 在上述乘积领口条件下，装备 APS 全局谱边界条件的手征 Dirac 算子 $D^+_{\mathrm{APS}}$ 的解析指标满足
>
> $$
> \operatorname{ind}\bigl(D^+_{\mathrm{APS}}\bigr)
>   = \int_W \widehat{A}(\Omega^{TW})\,\operatorname{ch}(F^E) - \frac{h(A) + \eta(A)}{2}. \tag{19.14}
> $$
>
> 在一般 Clifford 模版本中，应用于 $4k$ 维紧定向带边流形 $W^{4k}$ 上的符号差算子时，零模项自动与上同调边界贡献抵消，给出带边 **Hirzebruch 符号差亏格公式**：
>
> $$
> \sigma(W^{4k}) = \int_W \mathrm{L}(\Omega^{TW}) - \eta(A_{\mathrm{sig}}),
> $$
>
> 其中 $A_{\mathrm{sig}}$ 是边界 $Y^{4k-1}$ 上的奇符号差算子（在 $2p$ 次形式上取 $(-1)^{k+p+1}(*\mathrm{d} - \mathrm{d}*)$）。

式 (19.14) 中局部积分减去整数指标恰锁定了约化 $\eta$-不变量 $\frac{h(A)+\eta(A)}{2}\bmod{\mathbb{Z}}$ 的几何意义：当边界度规连续形变而引起特征值穿越零点时，若计重数共有 $m_+$ 个特征值自负向正穿越零点、$m_-$ 个自正向负穿越零点，则 $\eta(A)$ 的净跳跃量等于两倍**谱流**（spectral flow），即 $2(m_+ - m_-) \in 2{\mathbb{Z}}$；特别在单个单重特征值穿越零点时跳跃恰为 $\pm 2$，而双向重数相抵时跳跃可为零。无论何种情形，$\frac{h(A)+\eta(A)}{2}\bmod{\mathbb{Z}}$ 始终随度规光滑变化，从而与 Chern–Simons 二次示性类直接相连。

**参数族上的族指标定理**：现在设 $\pi\colon X\to B$ 是光滑纤维丛，底空间 $B$ 紧致，典型纤维 $Z$ 为偶数维闭流形，记铅直切丛为 $T^{\mathrm{vert}}X \coloneqq \ker(\mathrm{d}\pi)\subset TX$。设铅直切丛带有 Spin 结构，给定 $X$ 上的扭转旋量丛 $S^\pm\otimes E$ 与一族沿每条纤维 $Z_b = \pi^{-1}(b)$ 作用的连续变分椭圆 Dirac 算子 $D = \{D_b^+\}_{b\in B}$。尽管单个维数 $\dim\ker D_b^+$ 与 $\dim\operatorname{coker} D_b^+$ 随 $b\in B$ 变化时可能发生跳跃（因此 $\ker D_b^+$ 未必直接拼成向量丛），但因两者的差局部稳定，借由在紧底空间 $B$ 上添加足够高秩的平凡丛对 $D_b^+$ 作稳定满射化后，形式差 $[\ker D] - [\operatorname{coker} D]$ 唯一确定了底空间复 $K$-群中的一个元素，称为**解析族指标** $\operatorname{ind}(D) \in K^0(B)$（当 $B=\mathrm{pt}$ 时 $K^0(\mathrm{pt})\cong{\mathbb{Z}}$ 即退化为单个整数指标）。

> [!IMPORTANT] 定理 19.16（Atiyah–Singer 族指标定理）
> 设 $\pi\colon X\to B$ 如上，记 $\pi_!\colon H^\bullet(X;{\mathbb{Q}})\to H^{\bullet-\dim Z}(B;{\mathbb{Q}})$ 为沿纤维 $Z$ 的积分映射（上同调推前）。则解析族指标的 Chern 示性标满足
>
> $$
> \operatorname{ch}\bigl(\operatorname{ind}(D)\bigr)
>   = \pi_!\bigl(\widehat{A}(T^{\mathrm{vert}}X)\,\operatorname{ch}(E)\bigr) \in H^{\mathrm{even}}(B;{\mathbb{Q}}). \tag{19.15}
> $$

在 $0$ 次分量上，式 (19.15) 还原单条纤维的指标公式 (19.4)；在 $2$ 次分量上，它精确给出**指标行列式线丛** $\det(\operatorname{ind} D) \coloneqq \det(\ker D)\otimes\det(\operatorname{coker} D)^* \to B$ 的第一 Chern 类 $c_1(\det\operatorname{ind} D) = \bigl[\pi_!(\widehat{A}(T^{\mathrm{vert}}X)\operatorname{ch}(E))\bigr]_2$（其对偶 $\det(\ker D)^*\otimes\det(\operatorname{coker} D)$ 即 Quillen 行列式线丛，第一 Chern 类差一负号；研究手征费米子的整体规范反常还需考察线丛联络的沿路平行移动），而 Bismut 进一步借超联络（superconnection）曲率给出了式 (19.15) 在微分形式层的局部几何证明。

> [!NOTE] 热核分析证明与 $K$-理论拓扑证明的双重视角
> Atiyah–Singer 指标定理之所以成为现代几何的枢纽，在于它拥有两条相得益彰的证明路线，打通了全卷几乎所有核心分支：
>
> 1. **热核与 Getzler 局部路线（分析/几何视角）**：由 McKean–Singer 公式与热核小时间极限出发，直接得到逐点微分形式恒等式。此路线自然衔接黎曼几何、Clifford 旋量（第 16 章）、联络曲率与 Chern–Weil 示性形式（第 15–16 章）与 Hodge 谱理论（第 17 章），并能直接推广至带边流形（导出带 $\eta$-不变量的 Atiyah–Patodi–Singer 定理）以及族指标的曲率计算。
> 2. **$K$-理论嵌入-推前路线（代数拓扑视角）**：将闭流形嵌入欧氏空间 $i: M \hookrightarrow {\mathbb{R}}^N$，利用法丛的 $K$-理论 Thom 同构（拓扑 $K$-理论见第 12.2 节，上同调版本的 Thom 同构见第 10.3 节）将主符号类 $[\sigma(D)]\in K(T^*M)$ 推前至 $K(T^*{\mathbb{R}}^N)$，再由 Bott 周期性（$K(T^*{\mathbb{R}}^N)\cong {\mathbb{Z}}$）直接定义不依赖度规的拓扑指标 $\operatorname{ind}_t$，然后验证解析指标 $\operatorname{ind}_a$ 与 $\operatorname{ind}_t$ 满足相同的四条公理（切除性、乘性、正规化与同伦不变性）。此路线不局限于 Dirac 型微分算子，对一般椭圆伪微分算子乃至实 $\mathrm{KO}$-理论中的 ${\mathbb{Z}}/2$-指标（如 $8k+1, 8k+2$ 维 Spin 流形的 Atiyah–Singer 模 $2$ 指标）同样成立。

## 19.4 数值实验：Gauss–Bonnet 刚性与超迹不变性

本节用自包含的 `numpy`/`scipy` 数值实验验证本章两大核心机制：(1) 在单位球面 $S^2$、三轴椭球与环面 $T^2$ 上，计算连续积分，并在球面和环面上比较多层级离散三角网格的 Gauss–Bonnet 积分，检验局部曲率密度的 $O(h^2)$ 收敛阶及全局拓扑和在任意粗糙网格下的精确刚性；(2) 在圆周 $S^1$ 的 Hardy 空间上构造带非平凡耦合势的 Toeplitz–Dirac 分次算子，经与频移相配的 Fourier 截断演示 McKean–Singer 超迹 $\operatorname{str}(e^{-t D^2})$ 在跨越 500 倍的时间尺度上恒等于解析指标 $\operatorname{ind}(D^+)$。

——

#### 连续/离散 Gauss–Bonnet 与圆周分次热核超迹

```python
import numpy as np
from scipy.linalg import eigvalsh

# 实验 1: 连续与离散 Gauss-Bonnet 及其局部收敛阶
def quad_2d(func, u0, u1, v0, v1, n=64):
    xi, wi = np.polynomial.legendre.leggauss(n)
    u = 0.5 * (u1 - u0) * xi + 0.5 * (u1 + u0)
    wu = 0.5 * (u1 - u0) * wi
    v = 0.5 * (v1 - v0) * xi + 0.5 * (v1 + v0)
    wv = 0.5 * (v1 - v0) * wi
    U, V = np.meshgrid(u, v, indexing='ij')
    return float(np.sum(np.outer(wu, wv) * func(U, V)))

def ell_KdA(th, ph, a, b, c):
    st, ct = np.sin(th), np.cos(th)
    sp, cp = np.sin(ph), np.cos(ph)
    x, y, z = a * st * cp, b * st * sp, c * ct
    den = (x / a**2)**2 + (y / b**2)**2 + (z / c**2)**2
    K = 1.0 / ((a * b * c)**2 * den**2)
    rt = np.stack([a * ct * cp, b * ct * sp, -c * st], -1)
    rp = np.stack([-a * st * sp, b * st * cp, 0 * st], -1)
    return K * np.linalg.norm(np.cross(rt, rp), axis=-1)

c_s2 = quad_2d(lambda t, p: ell_KdA(t, p, 1, 1, 1),
               0, np.pi, 0, 2 * np.pi) / (2 * np.pi)
c_el = quad_2d(lambda t, p: ell_KdA(t, p, 1.5, 1.0, 0.7),
               0, np.pi, 0, 2 * np.pi) / (2 * np.pi)
c_t2 = quad_2d(lambda u, v: np.cos(v) + 0 * u,
               0, 2 * np.pi, 0, 2 * np.pi) / (2 * np.pi)
print(f'Cont chi: S2={c_s2:.14f}, Ell={c_el:.14f}')
print(f'Cont chi: T2={c_t2:.14f}')

def subdivide_oct(levels):
    V = np.array([[1,0,0], [-1,0,0], [0,1,0],
                  [0,-1,0], [0,0,1], [0,0,-1]], float)
    F = np.array([[0,2,4], [2,1,4], [1,3,4], [3,0,4],
                  [2,0,5], [1,2,5], [3,1,5], [0,3,5]], int)
    for _ in range(levels):
        em, verts, nF = {}, V.tolist(), []
        def mid(i, j):
            key = (i, j) if i < j else (j, i)
            if key not in em:
                p = 0.5 * (V[i] + V[j])
                p /= np.linalg.norm(p)
                em[key] = len(verts)
                verts.append(p.tolist())
            return em[key]
        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            nF.extend([[a, ab, ca], [b, bc, ab],
                       [c, ca, bc], [ab, bc, ca]])
        V, F = np.array(verts), np.array(nF, int)
    return V, F

def torus_mesh(N, R=2.0, r=0.8):
    us = np.linspace(0, 2 * np.pi, N, endpoint=False)
    vs = np.linspace(0, 2 * np.pi, N, endpoint=False)
    V = np.zeros((N * N, 3))
    for i, u in enumerate(us):
        for j, v in enumerate(vs):
            rr = R + r * np.cos(v)
            V[i * N + j] = [rr * np.cos(u), rr * np.sin(u),
                            r * np.sin(v)]
    F = []
    for i in range(N):
        ni = (i + 1) % N
        for j in range(N):
            nj = (j + 1) % N
            a, b = i * N + j, ni * N + j
            c, d = ni * N + nj, i * N + nj
            F.extend([[a, b, c], [a, c, d]])
    return V, np.array(F, int), vs

def discrete_gb(V, F, voronoi=False):
    nV = len(V)
    ang, Av = np.zeros(nV), np.zeros(nV)
    for tri in F:
        p = V[tri]
        e = [p[1] - p[0], p[2] - p[1], p[0] - p[2]]
        area = 0.5 * np.linalg.norm(np.cross(e[0], -e[2]))
        pairs = [(e[0], -e[2]), (e[1], -e[0]), (e[2], -e[1])]
        th = []
        for u, w in pairs:
            cs = np.dot(u, w) / (
                np.linalg.norm(u) * np.linalg.norm(w))
            th.append(np.arccos(np.clip(cs, -1.0, 1.0)))
        for k in range(3):
            ang[tri[k]] += th[k]
        if voronoi and max(th) < 0.5 * np.pi:
            l2 = [np.dot(v, v) for v in e]
            ct = [1.0 / np.tan(t) for t in th]
            Av[tri[0]] += 0.125 * (l2[0]*ct[2] + l2[2]*ct[1])
            Av[tri[1]] += 0.125 * (l2[1]*ct[0] + l2[0]*ct[2])
            Av[tri[2]] += 0.125 * (l2[2]*ct[1] + l2[1]*ct[0])
        else:
            Av[tri] += area / 3.0
    defect = 2 * np.pi - ang
    return float(np.sum(defect) / (2 * np.pi)), defect / Av, Av

for lv in [1, 2, 3, 4]:
    Vs, Fs = subdivide_oct(lv)
    cs, Ks, As = discrete_gb(Vs, Fs, voronoi=True)
    e_s = float(np.sqrt(np.sum(As * (Ks - 1.0)**2)))
    print(f'S2 lv={lv} |F|={len(Fs):4d} chi={cs:.13f} '
          f'L2={e_s:.3e}')

prev = None
for N in [16, 32, 64]:
    Vt, Ft, vs = torus_mesh(N, 2.0, 0.8)
    ct, Kt, _ = discrete_gb(Vt, Ft, voronoi=False)
    vg = np.tile(vs, N)
    Kex = np.cos(vg) / (0.8 * (2.0 + 0.8 * np.cos(vg)))
    err = float(np.max(np.abs(Kt - Kex)))
    ord2 = np.log2(prev / err) if prev else 0.0
    prev = err
    print(f'T2 N={N:2d} chi={ct:+.2e} maxE={err:.4e} p={ord2:.2f}')

# 实验 2: S1 上分次算子的 McKean-Singer 超迹不变性
def toeplitz_dirac(k, N=180, eps=0.3):
    A = np.zeros((N, N), dtype=float)
    for n in range(N):
        lam = n + 1.0
        for sh, cf in [(-k, 1.0), (-k+1, 0.5*eps),
                       (-k-1, 0.5*eps)]:
            m = n + sh
            if 0 <= m < N:
                A[m, n] += cf * lam
    return A

for k in [0, 2]:
    N = 180
    A = toeplitz_dirac(k, N=N, eps=0.3)
    Dp = A[:N - k, :] if k > 0 else A
    ev_p = eigvalsh(Dp.T @ Dp)
    ev_m = eigvalsh(Dp @ Dp.T)
    print(f'McKean-Singer S1 (k={k}, ind={k}):')
    for t in [0.01, 0.1, 1.0, 5.0]:
        tp = float(np.sum(np.exp(-t * ev_p)))
        tm = float(np.sum(np.exp(-t * ev_m)))
        print(f'  t={t:4.2f}: tr+={tp:7.4f}, tr-={tm:7.4f}, '
              f'str={tp - tm:.10f}')
```

——

上述脚本的实际运行输出如下：

- **连续高精度 Gauss–Bonnet 积分**：单位球面 $S^2$ 得 $2.00000000000000$，三轴椭球 $(a,b,c)=(1.5,1.0,0.7)$ 得 $1.99999999999999$，环面 $T^2$ 得 $-0.00000000000001$，全部精确到 $10^{-14}$ 级别，直观展示拓扑积分对度规形变的绝对刚性。
- **离散角亏与局部曲率收敛**：在球面细分网格（$32, 128, 512, 2048$ 个三角形）上，离散角亏总和 $\frac{1}{2\pi}\sum_v d(v)$ 在每一层级皆为 $2.0000000000000$（即便仅 32 个面亦无离散化误差），同时基于 Voronoi 对偶面积的局部曲率 $L^2$ 误差依次为 $6.716\times 10^{-1}, 1.790\times 10^{-1}, 4.578\times 10^{-2}, 1.154\times 10^{-2}$，每加密一倍误差缩小近 $4$ 倍（呈现二阶收敛趋势）。在环面 $T^2$ 的 $N\times N$ 均匀网格（$N=16,32,64$）上，$\chi$ 依次为 $-1.10\times 10^{-14}, -3.80\times 10^{-14}, -1.61\times 10^{-13}$（纯舍入误差），最大局部曲率误差依次为 $1.6337\times 10^{-2}, 4.3651\times 10^{-3}, 1.1094\times 10^{-3}$，实测收敛阶由 $1.90$ 趋近 $1.98$（接近二阶）。
- **圆周 $S^1$ 上的 McKean–Singer 超迹**：当 $k=0$（无频移）时，对 $t\in\{0.01,0.10,1.00,5.00\}$ 正负热迹同步从 $8.7894$ 衰减至 $0.0109$，超迹恒为 $0.0000000000$；当 $k=2$（缠绕数为 $-2$ 的 Toeplitz–Dirac 算子，带耦合势 $\varepsilon=0.3$）时，在 $t=0.01, 0.10, 1.00, 5.00$ 处 $(\operatorname{tr} e^{-tD^-D^+},\ \operatorname{tr} e^{-tD^+D^-})$ 依次为 $(8.8412, 6.8412)$、$(2.8609, 0.8609)$、$(2.0005, 0.0005)$、$(2.0000, 0.0000)$，尽管两项热迹随 $t$ 剧烈变化，但它们的差值 $\operatorname{str}(e^{-tD^2})$ 始终精确锁定于解析指标 $2.0000000000$。这里无限维指标由符号 $e^{-ik\theta}(1+\varepsilon\cos\theta)$ 的缠绕数 $-k$ 给出，权重 $n+1$ 在相应 Sobolev 空间间是同构。代码按频移保留 $N$ 列、$N-k$ 行，有限矩阵的正奇异值自动配对，故超迹就是列数与行数之差 $k$。实验演示的是这种配对消去；若截成方阵，超迹就恒为零。

## 本章习题

1. **19.1** **[基础]**  设 $P\in\mathrm{PDO}^{(m)}(F,G)$、$Q\in\mathrm{PDO}^{(k)}(E,F)$。利用 $\operatorname{ad}(f)(P\circ Q) = (\operatorname{ad}(f)P)\circ Q + P\circ(\operatorname{ad}(f)Q)$ 直接验证局部坐标下 $S^1 = {\mathbb{R}}/2\pi{\mathbb{Z}}$ 上二阶算子 $L = -\partial_\theta^2 + a(\theta)\partial_\theta + b(\theta)$（$a,b\in C^\infty(S^1,{\mathbb{C}})$）的主符号 $\sigma_2(L)(\xi)$ 及其 $L^2$ 形式伴随 $L^*$，并说明为何 $\operatorname{ind}(L)=0$。
2. **19.2** **[基础]**  在 $4$ 维紧定向黎曼流形 $M^4$ 上直接检验公式 (19.6) 定义的对合 $\tau = i^{p(p-1)+2}*$ 满足 $\tau^2 = \mathrm{id}$ 且 $\tau(\mathrm{d}+\mathrm{d}^*) = -(\mathrm{d}+\mathrm{d}^*)\tau$。进而利用 Hirzebruch 符号差定理求 $\sigma(S^2\times S^2)$、$\sigma(\overline{{\mathbb{CP}}^2})$（定向反转的 ${\mathbb{CP}}^2$）以及连通和 $\sigma({\mathbb{CP}}^2 \# \overline{{\mathbb{CP}}^2})$。
3. **19.3** **[进阶]**  由 Euler 短正合列导出 ${\mathbb{CP}}^n$ 的总 Pontrjagin 类 $p(T{\mathbb{CP}}^n) = (1+h^2)^{n+1}$。利用 $L_2 = \frac{1}{45}(7p_2 - p_1^2)$ 显式计算 $\sigma({\mathbb{CP}}^4)$ 与 $\sigma({\mathbb{CP}}^2\times{\mathbb{CP}}^2)$，并验证符号差的乘性 $\sigma({\mathbb{CP}}^2\times{\mathbb{CP}}^2) = \sigma({\mathbb{CP}}^2)^2$。
4. **19.4** **[进阶]**  在复射影平面 ${\mathbb{CP}}^2$ 上，由 $c(T{\mathbb{CP}}^2)=(1+h)^3$ 计算 Todd 类 $\operatorname{td}(T{\mathbb{CP}}^2)$，再应用 Hirzebruch–Riemann–Roch 定理计算全纯线丛 ${\mathcal{O}}(d)$（$d\in{\mathbb{Z}}$）的全纯 Euler 示性数 $\chi({\mathbb{CP}}^2,{\mathcal{O}}(d))$，并与 $d\ge 0$ 时三元 $d$ 次齐次多项式空间维数以及 $d\le -3$ 时的 Serre 对偶 $H^2({\mathbb{CP}}^2,{\mathcal{O}}(d)) \cong H^0({\mathbb{CP}}^2,{\mathcal{O}}(-3-d))^*$ 进行核对。
5. **19.5** **[挑战]**  考虑 ${\mathbb{CP}}^3$ 中由齐次 $d$ 次多项式定义的光滑复曲面 $X_d \subset {\mathbb{CP}}^3$（其法丛为 ${\mathcal{O}}(d)|_{X_d}$，且 $\int_{X_d} h^2 = d$）。(a) 求 $X_d$ 的第一、第二 Chern 类 $c_1(TX_d)$、$c_2(TX_d)$ 以及第一 Pontrjagin 数 $\int_{X_d} p_1(TX_d)$；(b) 判定哪些正整数 $d$ 使 $X_d$ 为 Spin 流形，并对这些 $d$ 计算 $\widehat{A}(X_d)$ 与 $\sigma(X_d)$；(c) 利用推论 19.11 证明：对一切偶数 $d \ge 4$，光滑超曲面 $X_d$ 均不允许正标量曲率黎曼度规。
6. **19.6** **[编程]**  编写自包含的 `numpy` 脚本（不依赖符号计算库），利用截断幂级数乘法与求逆算法自动计算 Todd 类生成函数 $\frac{x}{1-e^{-x}}$、Hirzebruch $L$-类生成函数 $\frac{x}{\tanh x}$ 与 $\widehat{A}$-类生成函数 $\frac{x/2}{\sinh(x/2)}$ 至 $x^8$ 阶的 Taylor 系数；进而数值验算：(a) ${\mathbb{CP}}^2,{\mathbb{CP}}^4,{\mathbb{CP}}^6$ 的符号差（取 $[h^{2n}] L(h)^{2n+1}$）；(b) ${\mathbb{CP}}^2$ 上 ${\mathcal{O}}(d)$（$d=-2,\dots,3$）的 Hirzebruch–Riemann–Roch 公式；(c) $K3$ 曲面的 $\sigma(K3)$、$\widehat{A}(K3)$ 与 $\chi(K3,{\mathcal{O}})$ 的整性。
