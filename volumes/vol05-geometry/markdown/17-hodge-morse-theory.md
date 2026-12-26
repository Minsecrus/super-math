# 第 17 章 Hodge 理论与 Morse 理论

> [!TIP] 从谐振子与等高线读出流形拓扑
> 一个闭流形的 Betti 数 $b_k(M)$ 是纯粹的拓扑不变量，却能通过两种截然不同的微分结构精准读出。第一条道路来自**椭圆分析**（Hodge 理论）：给流形赋予 Riemann 度规 $g$ 后，每个 de Rham 上同调类中存在唯一使 $L^2$ 能量最小的代表元——调和形式（$\Delta\omega=0$）。在标准圆 $S^1$ 上，调和 $1$-形式恰为 $\mathrm{d}\theta$ 的常数倍；在平坦环面 $T^2$ 上 $\mathrm{d}\theta_1,\mathrm{d}\theta_2$ 张成二维调和 $1$-形式空间；在 $S^2$ 上不存在非零调和 $1$-形式（$b_1(S^2)=0$）。第二条道路来自**变分与动力系统**（Morse 理论）：在流形上任取一个临界点均非退化的光滑高度函数 $f\colon M\to{\mathbb{R}}$，沿高度从下往上扫描子水平集 $M^a=\{f\le a\}$。每越过一个负特征值个数为 $\lambda$ 的临界点，流形就附着一个指标为 $\lambda$ 的句柄（同伦意义下附着一个 $\lambda$-胞腔）。直立的 $S^2$ 仅有南北两极（指标 $0,2$），给出 $b_0=b_2=1,b_1=0$；倾斜的 $T^2$ 恰有 $1$ 个极小、$2$ 个鞍点、$1$ 个极大（指标 $0,1,1,2$），直接读出 $b_0=1,b_1=2,b_2=1$；实射影空间 ${\mathbb{RP}}^n$ 的标准二次型高度函数恰有指标 $0,1,\dots,n$ 的各一个临界点，揭示了 $\mathbb{F}_2$ 系数与 ${\mathbb{Q}}$ 系数上同调的精细差异。本章系统建立这两大理论，并展示它们在椭圆正则性、句柄手术与计算几何中的统一。

## 17.1 Hodge 星算子、余微分与 Hodge 分解定理

设 $(M,g)$ 为 $n$ 维定向 Riemann 流形，$\mathrm{d}\operatorname{Vol} \in \Omega^n(M)$ 为由度规与定向唯一确定的体积形式。点态内积 $g_p$ 诱导余切空间 $T_p^*M$ 上的内积，并进一步诱导外幂空间 $\Lambda^k T_p^*M$ 上的内积：若 $\{e^1,\dots,e^n\}$ 是 $T_p^*M$ 的正定向标准正交余标架，则集合

$$
\{\,e^I = e^{i_1}\wedge\cdots\wedge e^{i_k} \mid 1\le i_1<\cdots<i_k\le n\,\}
$$

构成 $\Lambda^k T_p^*M$ 的标准正交基。相应地，对可分解 $k$-形式有 $\langle \alpha_1\wedge\cdots\wedge\alpha_k, \beta_1\wedge\cdots\wedge\beta_k\rangle = \det(\langle\alpha_i,\beta_j\rangle)$。

> [!NOTE] 定义 17.1（Hodge 星算子与 $L^2$ 内积）
> 在定向 $n$ 维 Riemann 流形 $(M,g)$ 上，**Hodge 星算子**（Hodge star operator）是唯一满足如下恒等式的 $C^\infty(M)$-线性丛同构 $*\colon \Omega^k(M)\to\Omega^{n-k}(M)$：
>
> $$
> \alpha\wedge *\beta = \langle \alpha,\beta\rangle\,\mathrm{d}\operatorname{Vol},
>   \qquad \forall\,\alpha,\beta\in\Omega^k(M). \tag{17.1}
> $$
>
> 在紧支光滑 $k$-形式空间 $\Omega_c^k(M)$（当 $M$ 闭时即 $\Omega^k(M)$）上，定义全局 **$L^2$ 内积**与范数：
>
> $$
> \langle \alpha,\beta\rangle_{L^2}
>   \coloneqq \int_M \langle\alpha,\beta\rangle\,\mathrm{d}\operatorname{Vol}
>   = \int_M \alpha\wedge *\beta,
>   \qquad
>   \|\alpha\|_{L^2} \coloneqq \langle\alpha,\alpha\rangle_{L^2}^{1/2}.
> $$

> [!IMPORTANT] 命题 17.2（Hodge 星算子的代数性质）
> 设 $\{e^1,\dots,e^n\}$ 为局部正定向标准正交余标架，使 $\mathrm{d}\operatorname{Vol}=e^1\wedge\cdots\wedge e^n$。则对任意 $0\le k\le n$ 及 $\alpha,\beta\in\Omega^k(M)$：
>
> 1. 若 $(i_1,\dots,i_k,j_1,\dots,j_{n-k})$ 是 $(1,\dots,n)$ 的置换且符号为 $\varepsilon$，则 $*(e^{i_1}\wedge\cdots\wedge e^{i_k}) = \varepsilon\,e^{j_1}\wedge\cdots\wedge e^{j_{n-k}}$；特别地，$*1=\mathrm{d}\operatorname{Vol}$，$*\mathrm{d}\operatorname{Vol}=1$。
> 2. 对合律：$*^2\alpha = (-1)^{k(n-k)}\alpha$。
> 3. 点态保距性：$\langle *\alpha,*\beta\rangle = \langle\alpha,\beta\rangle$，且 $\alpha\wedge *\beta = \beta\wedge *\alpha$。

**证明.** 对任意递增指标组 $I=(i_1<\cdots<i_k)$，取补指标组 $J=(j_1<\cdots<j_{n-k})$ 及置换符号 $\varepsilon$，使 $e^I\wedge e^J = \varepsilon\,\mathrm{d}\operatorname{Vol}$。对任意递增指标组 $I'$，$e^{I'}\wedge(\varepsilon e^J)$ 当 $I'=I$ 时等于 $\varepsilon^2\mathrm{d}\operatorname{Vol}=\mathrm{d}\operatorname{Vol}=\langle e^{I'},e^I\rangle\mathrm{d}\operatorname{Vol}$，当 $I'\neq I$ 时因存在重复余向量而为 $0=\langle e^{I'},e^I\rangle\mathrm{d}\operatorname{Vol}$。由双线性配对的非退化性即得 $*e^I=\varepsilon e^J$，从而 (1) 成立。

由此进一步计算 $*^2 e^I = \varepsilon *e^J$。由于将 $e^J\wedge e^I$ 换序为 $e^I\wedge e^J$ 需经过 $k(n-k)$ 次相邻对换，故 $e^J\wedge e^I = (-1)^{k(n-k)}\varepsilon\,\mathrm{d}\operatorname{Vol}$，从而 $*e^J = (-1)^{k(n-k)}\varepsilon e^I$，于是 $*^2 e^I = (-1)^{k(n-k)}\varepsilon^2 e^I = (-1)^{k(n-k)}e^I$，证毕 (2)。最后，$*$ 将标准正交基 $\{e^I\}$ 映射至（带 $\pm 1$ 符号的）标准正交基 $\{e^J\}$，故点态保内积；对称性 $\alpha\wedge *\beta=\beta\wedge *\alpha$ 直接来自 $\langle\alpha,\beta\rangle=\langle\beta,\alpha\rangle$。 $\blacksquare$

在无边界定向流形上，利用 Stokes 定理可构造外微分 $\mathrm{d}\colon \Omega^{k-1}(M)\to\Omega^k(M)$ 的形式伴随算子。

> [!IMPORTANT] 命题 17.3（余微分算子与形式伴随）
> 定义**余微分**（codifferential）$\mathrm{d}^*\colon \Omega^k(M)\to\Omega^{k-1}(M)$ 为（约定 $\mathrm{d}^*|_{\Omega^0}=0$）：
>
> $$
> \mathrm{d}^*\beta \coloneqq (-1)^{n(k+1)+1}*\mathrm{d} *\beta,
>   \qquad \beta\in\Omega^k(M). \tag{17.2}
> $$
>
> 则对任意 $\alpha\in\Omega^{k-1}_c(M)$ 与 $\beta\in\Omega^k_c(M)$（当 $M$ 闭时对任意光滑形式），均有形式伴随恒等式
>
> $$
> \langle\mathrm{d}\alpha,\beta\rangle_{L^2} = \langle\alpha,\mathrm{d}^*\beta\rangle_{L^2},
> $$
>
> 并且 $(\mathrm{d}^*)^2 = 0$。若 $\mathrm{d}\alpha=0$ 则称 $\alpha$ 闭，若 $\mathrm{d}^*\alpha=0$ 则称 $\alpha$ **余闭**（coclosed）。

**证明.** 对 $\alpha\in\Omega^{k-1}_c(M)$ 与 $\beta\in\Omega^k_c(M)$，由外微分的分次 Leibniz 律：

$$
\mathrm{d}(\alpha\wedge *\beta)
  = \mathrm{d}\alpha\wedge *\beta + (-1)^{k-1}\alpha\wedge \mathrm{d}(*\beta).
$$

由于 $\mathrm{d}(*\beta)\in\Omega^{n-k+1}(M)$，由命题 17.2(2) 知 $*^2(\mathrm{d} *\beta) = (-1)^{(n-k+1)(k-1)}\mathrm{d}(*\beta)$，从而

$$
\mathrm{d}(*\beta) = (-1)^{(n-k+1)(k-1)} *(*\mathrm{d} *\beta).
$$

将其代入上式并整理符号：

$$
\begin{aligned}
-(-1)^{k-1}(-1)^{(n-k+1)(k-1)}
  &= -(-1)^{(k-1)(n-k+2)} \\
  &= -(-1)^{n(k-1)-(k-1)(k-2)}
   = (-1)^{n(k+1)+1},
\end{aligned}
$$

此处用到了 $(k-1)(k-2)$ 恒为偶数以及 $k-1\equiv k+1\pmod 2$。因此

$$
\mathrm{d}\alpha\wedge *\beta
  = \mathrm{d}(\alpha\wedge *\beta) + \alpha\wedge *\bigl((-1)^{n(k+1)+1}*\mathrm{d} *\beta\bigr)
  = \mathrm{d}(\alpha\wedge *\beta) + \alpha\wedge *(\mathrm{d}^*\beta).
$$

由于 $\alpha\wedge *\beta\in\Omega^{n-1}_c(M)$ 紧支且 $\partial M=\emptyset$，由 Stokes 定理（第 3 章）得 $\int_M \mathrm{d}(\alpha\wedge *\beta)=0$，两边积分即得 $\langle\mathrm{d}\alpha,\beta\rangle_{L^2}=\langle\alpha,\mathrm{d}^*\beta\rangle_{L^2}$。最后，由 $\mathrm{d}^2=0$ 与 $*^2=\pm\mathrm{id}$ 立得 $(\mathrm{d}^*)^2 = \pm *\mathrm{d}(*^2)\mathrm{d}* = \pm *\mathrm{d}^2* = 0$。 $\blacksquare$

> [!NOTE] 定义 17.4（Hodge–Laplacian 与调和形式）
> 定向 Riemann 流形 $(M,g)$ 上的 **Hodge–Laplacian 算子**定义为二阶线性微分算子
>
> $$
> \Delta \coloneqq \mathrm{d}\mathrm{d}^* + \mathrm{d}^*\mathrm{d} \colon \Omega^k(M) \longrightarrow \Omega^k(M).
> $$
>
> 满足 $\Delta\omega=0$ 的 $k$-形式称为**调和 $k$-形式**（harmonic $k$-form），其全体构成的实向量空间记为 $\mathcal{H}^k(M) \coloneqq \ker\bigl(\Delta|_{\Omega^k(M)}\bigr)$。

在 $0$-形式 $f\in C^\infty(M)$ 上，$\Delta f = \mathrm{d}^*\mathrm{d} f = -\operatorname{div}(\operatorname{grad} f)$，是正半定算子（与 Euclid 空间中 $-\sum\partial_i^2$ 一致，从而特征值非负）。

> [!IMPORTANT] 引理 17.5（闭流形上调和形式的刻画与对偶交换性）
> 设 $(M,g)$ 为闭定向 $n$ 维 Riemann 流形。则：
>
> 1. $\Delta$ 是形式自伴非负算子：对任意 $\alpha,\beta\in\Omega^k(M)$，$\langle\Delta\alpha,\beta\rangle_{L^2}=\langle\alpha,\Delta\beta\rangle_{L^2}$，且
>
> $$
> \langle\Delta\alpha,\alpha\rangle_{L^2}
>     = \|\mathrm{d}\alpha\|_{L^2}^2 + \|\mathrm{d}^*\alpha\|_{L^2}^2 \ge 0.
> $$
>
>   特别地，$\alpha\in\mathcal{H}^k(M) \iff \mathrm{d}\alpha=0$ 且 $\mathrm{d}^*\alpha=0$。
> 2. $\Delta$ 与 Hodge 星算子交换：$\Delta(*\alpha) = *(\Delta\alpha)$。

**证明.** (1) 由命题 17.3，

$$
\langle\Delta\alpha,\beta\rangle_{L^2}
  = \langle\mathrm{d}^*\alpha,\mathrm{d}^*\beta\rangle_{L^2}
    + \langle\mathrm{d}\alpha,\mathrm{d}\beta\rangle_{L^2}
  = \langle\alpha,\Delta\beta\rangle_{L^2}.
$$

取 $\beta=\alpha$ 即得能量恒等式，从而 $\Delta\alpha=0\iff \|\mathrm{d}\alpha\|_{L^2}^2+\|\mathrm{d}^*\alpha\|_{L^2}^2=0\iff \mathrm{d}\alpha=0$ 且 $\mathrm{d}^*\alpha=0$。

(2) 对 $\alpha\in\Omega^k(M)$，分别计算 $*\mathrm{d}^*\alpha$ 与 $\mathrm{d}^**\alpha$：

$$
*\mathrm{d}^*\alpha
  = (-1)^{n(k+1)+1}*^2\mathrm{d} *\alpha
  = (-1)^{n(k+1)+1+(n-k+1)(k-1)}\mathrm{d} *\alpha
  = (-1)^k \mathrm{d} *\alpha,
$$

其中指数化简为 $2nk - k^2 + 2k \equiv k \pmod 2$；又因 $*\alpha\in\Omega^{n-k}(M)$，有

$$
\mathrm{d}^*(*\alpha)
  = (-1)^{n(n-k+1)+1}*\mathrm{d}(*^2\alpha)
  = (-1)^{n(n+1)+1-k^2}*\mathrm{d}\alpha
  = (-1)^{k+1}*\mathrm{d}\alpha.
$$

于是应用这两条恒等式（注意 $\mathrm{d}\alpha$ 次数为 $k+1$、$\mathrm{d}^*\alpha$ 次数为 $k-1$）：

$$
\begin{aligned}
\Delta(*\alpha)
  &= \mathrm{d}(\mathrm{d}^* *\alpha) + \mathrm{d}^*(\mathrm{d} *\alpha)
   = (-1)^{k+1}\mathrm{d}(*\mathrm{d}\alpha) + (-1)^k \mathrm{d}^*(*\mathrm{d}^*\alpha) \\
  &= *(\mathrm{d}^*\mathrm{d}\alpha) + (-1)^k(-1)^{(k-1)+1}*(\mathrm{d}\mathrm{d}^*\alpha)
   = *(\Delta\alpha). 
\end{aligned}
$$ $\blacksquare$

要从有限维线性代数的正交直和过渡到无穷维微分形式空间，核心分析工具是 $\Delta$ 的椭圆性。在任意点 $p\in M$ 的 Riemann 法坐标中，直接展开 $\mathrm{d}\mathrm{d}^*+\mathrm{d}^*\mathrm{d}$ 的二阶主部可得主象征 $\sigma_2(\Delta)(p,\xi) = |\xi|_g^2\,\mathrm{id}_{\Lambda^k T_p^*M}$（当 $\xi\neq 0$ 时为正定数乘），故 $\Delta$ 是二阶自伴椭圆微分算子。调用卷三第 16 章的椭圆正则性定理与卷三第 15 章的 Sobolev 紧嵌入定理，便得微分几何与全局分析的基本定理：

> [!IMPORTANT] 定理 17.6（Hodge 分解定理）
> 设 $(M,g)$ 为闭定向 $n$ 维 Riemann 流形。对每个 $0\le k\le n$：
>
> 1. 调和 $k$-形式空间 $\mathcal{H}^k(M)$ 有限维。
> 2. 光滑 $k$-形式空间具有 $L^2$-正交直和分解
>
> $$
> \Omega^k(M)
>     = \mathcal{H}^k(M) \oplus \mathrm{d}\Omega^{k-1}(M) \oplus \mathrm{d}^*\Omega^{k+1}(M)
>     = \mathcal{H}^k(M) \oplus \Delta\Omega^k(M). \tag{17.3}
> $$
> 3. 存在唯一连续线性算子（称为 **Green 算子**）$G\colon \Omega^k(M)\to \mathcal{H}^k(M)^\perp\cap\Omega^k(M)$，使对任意 $\alpha\in\Omega^k(M)$ 有
>
> $$
> \alpha = H\alpha + \Delta G\alpha
>     = H\alpha + \mathrm{d}(\mathrm{d}^* G\alpha) + \mathrm{d}^*(\mathrm{d} G\alpha),
> $$
>
>   其中 $H\colon \Omega^k(M)\to\mathcal{H}^k(M)$ 是 $L^2$-正交投影；且 $G$ 与 $\mathrm{d},\mathrm{d}^*,\Delta,*$ 均交换。

**证明骨架.** 记 $L^2\Omega^k$ 为 $\Omega^k(M)$ 的 $L^2$ 完备化，$W^{s,2}\Omega^k$ 为 $s$ 阶 Sobolev 空间（见卷三第 15 章）。分五步完成论证：

*第一步（先验估计与有限维性）。*因 $\Delta$ 是二阶椭圆算子且 $M$ 紧致，由椭圆先验估计存在常数 $C>0$ 使

$$
\|\alpha\|_{W^{2,2}} \le C\bigl(\|\Delta\alpha\|_{L^2} + \|\alpha\|_{L^2}\bigr),
  \qquad \forall\,\alpha\in W^{2,2}\Omega^k. \tag{17.4}
$$

此式首先表明 $\Delta\colon W^{2,2}\Omega^k\subset L^2\Omega^k\to L^2\Omega^k$ 是闭稠定对称算子。若 $\beta$ 属于其伴随算子的定义域，则分布意义下 $\Delta\beta\in L^2$，由椭圆正则性 $\beta\in W^{2,2}$，故该算子自伴。设 $(\alpha_m)\subset\ker\Delta$ 在 $L^2$ 中有界，则由 (17.4) 知 $(\alpha_m)$ 在 $W^{2,2}$ 中有界；由 Rellich–Kondrachov 紧嵌入 $W^{2,2}\Omega^k\hookrightarrow L^2\Omega^k$，存在 $L^2$-收敛子列。故闭子空间 $\ker\Delta$ 的单位球紧致，由 Riesz 引理得 $\dim\ker\Delta < \infty$。再由 Weyl 椭圆正则性（$\Delta\alpha=0$ 的弱解必光滑），$\ker\Delta = \mathcal{H}^k(M)\subset\Omega^k(M)$。

*第二步（Poincaré 不等式与闭值域）。*断言存在 $C_1>0$，对所有 $\alpha\in W^{2,2}\Omega^k\cap \mathcal{H}^k(M)^\perp$ 成立

$$
\|\alpha\|_{L^2} \le C_1 \|\Delta\alpha\|_{L^2}. \tag{17.5}
$$

反设不然，则存在 $(\alpha_m)\subset W^{2,2}\Omega^k\cap \mathcal{H}^k(M)^\perp$ 满足 $\|\alpha_m\|_{L^2}=1$ 且 $\|\Delta\alpha_m\|_{L^2}\to 0$。由 (17.4) 知 $(\alpha_m)$ 在 $W^{2,2}$ 中有界，按紧嵌入抽子列使其在 $L^2$ 中强收敛于 $\alpha_\infty$，且 $\|\alpha_\infty\|_{L^2}=1$、$\alpha_\infty\in\mathcal{H}^k(M)^\perp$。因 $\Delta$ 为闭算子且 $(\alpha_m,\Delta\alpha_m)\to(\alpha_\infty,0)$，必有 $\alpha_\infty\in\ker\Delta=\mathcal{H}^k(M)$，与 $\alpha_\infty\perp\mathcal{H}^k(M)$ 且 $\|\alpha_\infty\|_{L^2}=1$ 矛盾。由 (17.5) 与 (17.4) 合并得 $\|\alpha\|_{W^{2,2}}\le C'\|\Delta\alpha\|_{L^2}$，立推值域 $\operatorname{im}(\Delta|_{W^{2,2}})$ 在 $L^2\Omega^k$ 中闭。

*第三步（$L^2$ 分解与光滑正则性）。*因 $\Delta$ 自伴且值域闭，泛函分析的闭值域定理给出 $L^2$-正交分解

$$
L^2\Omega^k = \ker\Delta \oplus \operatorname{im}(\Delta|_{W^{2,2}})
  = \mathcal{H}^k(M) \oplus \Delta(W^{2,2}\Omega^k).
$$

若 $\omega\in\Omega^k(M)$ 光滑，记其正交分解为 $\omega = H\omega + \Delta\eta$（其中 $\eta\in W^{2,2}\Omega^k\cap\mathcal{H}^k(M)^\perp$ 唯一）。由于 $\Delta\eta = \omega - H\omega \in C^\infty$，由高阶椭圆正则性（逐阶提升 Sobolev 指标并应用 Sobolev 嵌入）即得 $\eta\in\Omega^k(M)$。定义 $G\omega \coloneqq \eta$，则 $\Omega^k(M) = \mathcal{H}^k(M)\oplus\Delta\Omega^k(M)$ 且 $\omega = H\omega + \Delta G\omega$。

*第四步（三项正交分解）。*由 $\Delta\Omega^k = (\mathrm{d}\mathrm{d}^*+\mathrm{d}^*\mathrm{d})\Omega^k \subseteq \mathrm{d}\Omega^{k-1}+\mathrm{d}^*\Omega^{k+1}$ 及如下两两正交性：对任意 $h\in\mathcal{H}^k$, $\mu\in\Omega^{k-1}$, $\nu\in\Omega^{k+1}$，

$$
\begin{aligned}
\langle h, \mathrm{d}\mu\rangle_{L^2} &= \langle\mathrm{d}^* h,\mu\rangle_{L^2} = 0, \\
  \langle h, \mathrm{d}^*\nu\rangle_{L^2} &= \langle\mathrm{d} h,\nu\rangle_{L^2} = 0, \\
  \langle \mathrm{d}\mu, \mathrm{d}^*\nu\rangle_{L^2} &= \langle \mathrm{d}^2\mu,\nu\rangle_{L^2} = 0,
\end{aligned}
$$

即知 $\mathcal{H}^k(M)$、$\mathrm{d}\Omega^{k-1}(M)$、$\mathrm{d}^*\Omega^{k+1}(M)$ 两两 $L^2$-正交且三者之和覆盖 $\Omega^k(M)$，故 (17.3) 成立。

*第五步（Green 算子的交换性）。*因 $\mathrm{d}\Delta = \mathrm{d}\mathrm{d}^*\mathrm{d} = \Delta\mathrm{d}$ 且 $\mathrm{d}(\mathcal{H}^k)=0$，对任意 $\alpha\in\Omega^k(M)$ 有 $\mathrm{d}\alpha = \mathrm{d}\Delta G\alpha = \Delta(\mathrm{d} G\alpha)$，又 $\mathrm{d} G\alpha \in \mathrm{d}\Omega^k \perp \mathcal{H}^{k+1}$ 与 $G\mathrm{d}\alpha\perp\mathcal{H}^{k+1}$ 同满足 $\Delta(\cdot)=\mathrm{d}\alpha$，由 $\Delta$ 在 $(\mathcal{H}^{k+1})^\perp$ 上的单射性即得 $\mathrm{d} G = G\mathrm{d}$。同理可证 $G$ 与 $\mathrm{d}^*,\Delta,*$ 均交换。 $\blacksquare$

> [!IMPORTANT] 推论 17.7（Hodge 同构、Betti 数有限性与分析版 Poincaré 对偶）
> 设 $(M,g)$ 为闭定向 $n$ 维 Riemann 流形。
>
> 1. **Hodge 同构**：自然映射 $\Phi\colon \mathcal{H}^k(M)\to H^k_{\mathrm{dR}}(M),\; h\mapsto [h]$ 是实向量空间同构。特别地，闭定向流形的所有 Betti 数 $b_k(M) = \dim_{\mathbb{R}} H^k_{\mathrm{dR}}(M) = \dim_{\mathbb{R}} \mathcal{H}^k(M) < \infty$。
> 2. **分析版 Poincaré 对偶**：Hodge 星算子限制为线性同构 $*\colon \mathcal{H}^k(M)\xrightarrow{\sim}\mathcal{H}^{n-k}(M)$，从而 $b_k(M)=b_{n-k}(M)$；进一步，杯积配对
>
> $$
> H^k_{\mathrm{dR}}(M)\times H^{n-k}_{\mathrm{dR}}(M) \longrightarrow {\mathbb{R}},
>     \qquad ([\alpha],[\beta]) \longmapsto \int_M \alpha\wedge\beta
> $$
>
>   非退化。

**证明.** (1) 由引理 17.5(1)，每个 $h\in\mathcal{H}^k(M)$ 均闭，故 $\Phi$ 良定义。若 $\Phi(h)=0$，则 $h\in\mathcal{H}^k(M)\cap \mathrm{d}\Omega^{k-1}(M)=\{0\}$（正交直和），故 $\Phi$ 单射。对任意闭形式 $\alpha\in\Omega^k(M)$，按 (17.3) 写 $\alpha = h + \mathrm{d}\mu + \mathrm{d}^*\nu$；因 $\mathrm{d}\alpha=0$ 且 $\mathrm{d} h=\mathrm{d}^2\mu=0$，有 $\mathrm{d}\mathrm{d}^*\nu=0$，从而 $\|\mathrm{d}^*\nu\|_{L^2}^2 = \langle\mathrm{d}\mathrm{d}^*\nu,\nu\rangle_{L^2}=0 \implies \mathrm{d}^*\nu=0$，故 $\alpha = h+\mathrm{d}\mu$ 即 $[\alpha]=[h]=\Phi(h)$，证得 $\Phi$ 满射。

(2) 由引理 17.5(2)，$*$ 保持调和形式且 $*^2=\pm\mathrm{id}$ 可逆，故 $*\colon \mathcal{H}^k(M)\xrightarrow{\sim}\mathcal{H}^{n-k}(M)$，立得 $b_k(M)=b_{n-k}(M)$。对任意非零类 $[\alpha]\in H^k_{\mathrm{dR}}(M)$，取其唯一调和代表 $h\neq 0$，则 $*h\in\mathcal{H}^{n-k}(M)$ 闭且 $\int_M h\wedge(*h) = \|h\|_{L^2}^2 > 0$，故配对非退化。 $\blacksquare$

#### 例 17.8（$n$ 维环面 $T^n={\mathbb{R}}^n/{\mathbb{Z}}^n$ 上的 Fourier 调和分析）

给平坦环面 $T^n = {\mathbb{R}}^n/{\mathbb{Z}}^n$ 赋予标准度规 $g = \sum_{j=1}^n (\mathrm{d} x^j)^2$。任意复值光滑 $k$-形式 $\omega\in\Omega^k_{\mathbb{C}}(T^n)$ 可按 $k$-指标组 $I=(i_1<\cdots<i_k)$ 展开为绝对一致收敛的 Fourier 级数：

$$
\omega(x) = \sum_{|I|=k}\sum_{m\in{\mathbb{Z}}^n} c_{I,m} e^{2\pi i m\cdot x}\,\mathrm{d} x^I.
$$

由于常系数平坦度规下 $\Delta$ 逐分量作用于系数函数，即 $\Delta(f\,\mathrm{d} x^I) = (-\sum_{j=1}^n \partial_j^2 f)\,\mathrm{d} x^I$，直接求导得

$$
\Delta\omega(x) = \sum_{|I|=k}\sum_{m\in{\mathbb{Z}}^n} 4\pi^2|m|^2\,c_{I,m} e^{2\pi i m\cdot x}\,\mathrm{d} x^I.
$$

因此 $\Delta\omega = 0 \iff 4\pi^2|m|^2 c_{I,m} = 0$（$\forall\,m\in{\mathbb{Z}}^n$）$\iff c_{I,m}=0$ 对所有 $m\neq 0$ 成立。这立即给出 $\mathcal{H}^k(T^n) = \operatorname{span}_{\mathbb{R}}\{\mathrm{d} x^I \mid |I|=k\}$（全体常系数 $k$-形式），从而 $b_k(T^n) = \binom{n}{k}$。不仅如此，正交投影 $H$ 与 Green 算子 $G$ 在 Fourier 基底下完全对角化：

$$
H\omega = \sum_{|I|=k} c_{I,0}\,\mathrm{d} x^I,
  \qquad
  G\omega = \sum_{|I|=k}\sum_{m\in{\mathbb{Z}}^n\setminus\{0\}} \frac{c_{I,m}}{4\pi^2|m|^2}e^{2\pi i m\cdot x}\,\mathrm{d} x^I.
$$

对 $n=1$（圆周 $S^1$），$\mathcal{H}^0(S^1)={\mathbb{R}}\cdot 1$，$\mathcal{H}^1(S^1)={\mathbb{R}}\cdot\mathrm{d} x$；对 $n=2$（环面 $T^2$），$(b_0,b_1,b_2)=(1,2,1)$，恰由 $\{1\}$、$\{\mathrm{d} x^1,\mathrm{d} x^2\}$、$\{\mathrm{d} x^1\wedge\mathrm{d} x^2\}$ 显式实现。

### 17.1.1 黎曼流形的谱几何：Weyl 渐近律、Cheeger–Buser 不等式与等谱流形

定理 17.6 不仅刻画了 $\Delta$ 的零特征空间（调和形式），由椭圆先验估计 (17.4) 与 Rellich–Kondrachov 紧嵌入可知，预解算子 $(\Delta + \mathrm{id})^{-1}\colon L^2\Omega^k(M)\to L^2\Omega^k(M)$ 是紧自伴算子。调用卷三第 12 章紧自伴算子谱定理，立得闭连通定向 Riemann 流形 $(M^n,g)$ 上标量 Laplace–Beltrami 算子 $\Delta = \mathrm{d}^*\mathrm{d} = -\operatorname{div}\operatorname{grad}$ 的特征值构成离散非负递增列（计重数）

$$
0 = \lambda_0 < \lambda_1 \le \lambda_2 \le \cdots \le \lambda_j \to +\infty
$$

（当 $M$ 连通时 $\lambda_0=0$ 单重，对应常数函数），相应光滑特征函数 $\{\varphi_j\}_{j\ge 0}$ 构成 $L^2(M)$ 的标准正交基；首个正特征值（谱隙）由 Rayleigh 商变分刻画：

$$
\lambda_1(M) = \inf\left\{\frac{\int_M |\nabla u|^2\,\mathrm{d}\operatorname{Vol}}{\int_M u^2\,\mathrm{d}\operatorname{Vol}}
  \;\middle|\; u\in C^\infty(M)\setminus\{0\},\; \int_M u\,\mathrm{d}\operatorname{Vol} = 0\right\}. \tag{17.6}
$$

**谱几何**（spectral geometry）的核心问题是：Laplacian 的特征值谱 $\operatorname{Spec}(\Delta_M)$ 能在多大程度上反推出流形的几何与拓扑？首先，高频特征值的增长率精确锁定流形的维数与体积。

> [!IMPORTANT] 定理 17.9（Weyl 特征值渐近律）
> 设 $(M^n,g)$ 为闭连通 $n$ 维 Riemann 流形，记标量 Laplace–Beltrami 算子 $\Delta$ 的**特征值计数函数**为 $N(\Lambda) \coloneqq \#\{j\ge 0 \mid \lambda_j \le \Lambda\}$，并记 ${\mathbb{R}}^n$ 单位球体积为 $\omega_n \coloneqq \frac{\pi^{n/2}}{\Gamma(n/2+1)}$。则当 $\Lambda\to+\infty$ 时成立
>
> $$
> N(\Lambda) \sim \frac{\omega_n}{(2\pi)^n}\operatorname{Vol}(M)\,\Lambda^{n/2}. \tag{17.7}
> $$
>
> （对秩 $r$ 向量丛上的广义 Laplacian，右端相应乘以纤维秩 $r$。）

**热核与 Tauber 定理证明要点.** 考虑热半群算子 $e^{-t\Delta}$（$t>0$），其光滑积分核（热核）$k_t(x,y) = \sum_{j=0}^\infty e^{-t\lambda_j}\varphi_j(x)\varphi_j(y)$ 满足**热迹恒等式**：

$$
Z(t) \coloneqq \operatorname{tr}\bigl(e^{-t\Delta}\bigr)
  = \sum_{j=0}^\infty e^{-t\lambda_j}
  = \int_0^\infty e^{-t\lambda}\,\mathrm{d} N(\lambda)
  = \int_M k_t(x,x)\,\mathrm{d}\operatorname{Vol}_g(x).
$$

利用 Riemann 法坐标中度规与 Euclid 度规二阶吻合的性质，通过 Minakshisundaram–Pleijel 参数核展开（详见第 19.3 节式 (19.12)），当 $t\to 0^+$ 时对角热核有一致渐近展开

$$
k_t(x,x) \sim (4\pi t)^{-n/2}\Bigl(1 + \frac{1}{6}\operatorname{Scal}(x)\,t + a_2(x)\,t^2 + \cdots\Bigr),
$$

在 $M$ 上积分即得热迹短时渐近式 $Z(t) \sim (4\pi t)^{-n/2}\operatorname{Vol}(M)$（并附带二阶项 $\frac{1}{6}(4\pi t)^{-n/2}t\int_M \operatorname{Scal}\,\mathrm{d}\operatorname{Vol}_g$，故谱不仅决定 $\dim M$ 与 $\operatorname{Vol}(M)$，亦决定总标量曲率）。调用实分析中的 **Karamata Tauber 定理**：若 $[0,\infty)$ 上非降右连续函数 $N(\lambda)$ 的 Laplace–Stieltjes 变换满足 $\int_0^\infty e^{-t\lambda}\,\mathrm{d} N(\lambda) \sim C\,t^{-\alpha}$（$t\to 0^+$，$\alpha>0$），则 $N(\Lambda) \sim \frac{C}{\Gamma(\alpha+1)}\Lambda^\alpha$（$\Lambda\to+\infty$）。取 $\alpha = n/2$ 与 $C = (4\pi)^{-n/2}\operatorname{Vol}(M)$，注意 $(4\pi)^{-n/2} = \pi^{n/2}/(2\pi)^n$，立得

$$
N(\Lambda) \sim \frac{\pi^{n/2}}{(2\pi)^n\Gamma(n/2+1)}\operatorname{Vol}(M)\,\Lambda^{n/2}
  = \frac{\omega_n}{(2\pi)^n}\operatorname{Vol}(M)\,\Lambda^{n/2}. 
$$ $\blacksquare$

对照例 17.8 的标准平坦环面 $T^n={\mathbb{R}}^n/{\mathbb{Z}}^n$（$\operatorname{Vol}(T^n)=1$），特征值 $4\pi^2|m|^2\le\Lambda$ 恰等价于整格点落入半径 $\frac{\sqrt{\Lambda}}{2\pi}$ 的球内，格点数渐近为 $\omega_n(\frac{\sqrt{\Lambda}}{2\pi})^n = \frac{\omega_n}{(2\pi)^n}\Lambda^{n/2}$，与式 (17.7) 精确吻合。

低频端，第一非零特征值 $\lambda_1(M)$ 与流形最窄“瓶颈”截面的等周几何定量等价。对闭连通 Riemann 流形 $(M^n,g)$，定义 **Cheeger 等周常数**（Cheeger isoperimetric constant）为

$$
h(M) \coloneqq \inf_{S}\frac{\operatorname{Area}_{n-1}(S)}{\min\bigl(\operatorname{Vol}(A),\,\operatorname{Vol}(B)\bigr)}, \tag{17.8}
$$

下确界遍历一切将 $M$ 分割为两个非空开区域 $A,B$（且 $\partial A = \partial B = S$）的光滑闭超曲面 $S\subset M$。

> [!IMPORTANT] 定理 17.10（Cheeger–Buser 不等式）
> 设 $(M^n,g)$ 为闭连通 $n$ 维 Riemann 流形。
>
> 1. **Cheeger 下界**：第一非零特征值满足普适下界（不依赖任何曲率假设）
>
> $$
> \lambda_1(M) \ge \frac{1}{4}\,h(M)^2. \tag{17.9}
> $$
> 2. **Buser 上界**：若 Ricci 曲率满足下界 $\operatorname{Ric}_g \ge -(n-1)\kappa^2 g$（$\kappa\ge 0$），则存在仅依赖维数 $n$ 的常数（如 $2(n-1)\kappa\,h(M)+10\,h(M)^2$），使
>
> $$
> \lambda_1(M) \le 2(n-1)\kappa\,h(M) + 10\,h(M)^2. \tag{17.10}
> $$

**Cheeger 下界 (1) 的完整证明.** 设 $u\in C^\infty(M)$ 是对应 $\lambda_1(M)$ 的非零特征函数，满足 $\Delta u = \lambda_1 u$ 且 $\int_M u\,\mathrm{d}\operatorname{Vol} = 0$，故 $u$ 必在 $M$ 上变号。必要时以 $-u$ 取代 $u$，可设 $\Omega_+ \coloneqq \{u>0\}$ 满足 $\operatorname{Vol}(\Omega_+)\le \frac{1}{2}\operatorname{Vol}(M)$。令截断函数 $f \coloneqq \max(u,0)$，其支集为 $\overline{\Omega_+}$ 且 $f|_{\partial\Omega_+}=0$。将 $\Delta u = \lambda_1 u$ 乘以 $f$ 在 $\Omega_+$ 上分部积分（对正则逼近或借助 Green 公式在光滑等值域 $\{u>\varepsilon\}$ 上取极限 $\varepsilon\to 0^+$），得

$$
\int_M |\nabla f|^2\,\mathrm{d}\operatorname{Vol} = \lambda_1 \int_M f^2\,\mathrm{d}\operatorname{Vol}.
$$

对 $f^2$ 运用链式法则 $|\nabla(f^2)| = 2f|\nabla f|$ 与 Cauchy–Schwarz 不等式：

$$
\int_M |\nabla(f^2)|\,\mathrm{d}\operatorname{Vol}
  \le 2\biggl(\int_M f^2\,\mathrm{d}\operatorname{Vol}\biggr)^{1/2}\biggl(\int_M |\nabla f|^2\,\mathrm{d}\operatorname{Vol}\biggr)^{1/2}
  = 2\sqrt{\lambda_1}\int_M f^2\,\mathrm{d}\operatorname{Vol}.
$$

另一方面，对非负函数 $f^2$ 应用几何测度论中的**余面积公式**（coarea formula，在 Sard 几乎所有正则值 $t>0$ 处水平集 $S_t \coloneqq \{f^2=t\}$ 为光滑超曲面）：

$$
\int_M |\nabla(f^2)|\,\mathrm{d}\operatorname{Vol}
  = \int_0^\infty \operatorname{Area}_{n-1}\bigl(\{f^2 = t\}\bigr)\,\mathrm{d} t.
$$

对每个正则值 $t>0$，开集 $\{f^2>t\}\subseteq\Omega_+$ 的体积不超过 $\frac{1}{2}\operatorname{Vol}(M)$，故由定义 (17.8) 有 $\operatorname{Area}_{n-1}(\{f^2=t\}) \ge h(M)\,\operatorname{Vol}(\{f^2>t\})$。代入上式并结合层饼表示 $\int_0^\infty \operatorname{Vol}(\{f^2>t\})\,\mathrm{d} t = \int_M f^2\,\mathrm{d}\operatorname{Vol}$，立即得到

$$
h(M)\int_M f^2\,\mathrm{d}\operatorname{Vol}
  \le \int_M |\nabla(f^2)|\,\mathrm{d}\operatorname{Vol}
  \le 2\sqrt{\lambda_1}\int_M f^2\,\mathrm{d}\operatorname{Vol}.
$$

约去正数 $\int_M f^2\,\mathrm{d}\operatorname{Vol}$ 并平方即证 $\lambda_1(M) \ge \frac{1}{4}h(M)^2$。（Buser 上界 (2) 需在双侧法测地管状邻域上结合第 5 章 Bishop–Gromov 体积比较构造测试函数代入式 (17.6)，证明从略。） $\blacksquare$

既然谱决定了维数、体积与总标量曲率并双向控制等周瓶颈，人们自然追问：两个具有完全相同特征值谱（计重数）的闭 Riemann 流形（称为**等谱流形**，isospectral manifolds）是否必彼此等距？答案是否定的。Milnor 首先借 $16$ 维偶幺模格 $\Gamma_{E_8\oplus E_8}$ 与 $\Gamma_{D_{16}^+}$（两者 $\theta$-级数相同却不同构）构造了一对等谱而不等距的 $16$ 维平坦环面；Sunada 随后借助有限群表示论给出了普适构造机制：

> [!IMPORTANT] 定理 17.11（Sunada 等谱流形构造定理）
> 设 $\pi\colon M\to M_0$ 是闭 Riemann 流形间的有限正规 Riemann 覆叠，覆叠变换群为 $G$（以等距作用于 $M$）。设 $H_1, H_2 \le G$ 是两个满足**Gassmann 等价**（几乎共轭）条件的子群，即对 $G$ 的每个共轭类 $[g]$ 成立
>
> $$
> \bigl|[g] \cap H_1\bigr| = \bigl|[g] \cap H_2\bigr|. \tag{17.11}
> $$
>
> 则中间商流形 $M_1 \coloneqq M/H_1$ 与 $M_2 \coloneqq M/H_2$ 赋予诱导度规后严格等谱：$\operatorname{Spec}(\Delta_{M_1}) = \operatorname{Spec}(\Delta_{M_2})$（含重数）。若 $H_1, H_2$ 在 $G$ 中不共轭，则对一般底度规 $M_1$ 与 $M_2$ 不等距。

**证明.** 对任意特征值 $\lambda\ge 0$，记 $V_\lambda \coloneqq \ker(\Delta_M - \lambda\,\mathrm{id})\subset C^\infty(M)$。因 $G$ 以等距作用于 $M$，$G$ 与 $\Delta_M$ 交换，使 $V_\lambda$ 成为有限维复 $G$-表示（记其特征标为 $\chi_\lambda$）。又拉回映射将 $M/H_i$ 上的 $\lambda$-特征函数精确等同于 $M$ 上 $H_i$-不变的 $\lambda$-特征函数，即 $\ker(\Delta_{M_i}-\lambda\,\mathrm{id}) \cong V_\lambda^{H_i}$。由有限群表示论中不变子空间维数的特征标平均公式（卷四第 3 章），

$$
\dim V_\lambda^{H_i}
  = \frac{1}{|H_i|}\sum_{h\in H_i} \chi_\lambda(h)
  = \frac{1}{|H_i|}\sum_{[g]} \bigl|[g]\cap H_i\bigr|\,\chi_\lambda(g).
$$

在 (17.11) 中对所有共轭类求和立即得 $|H_1|=|H_2|$，从而右端对 $i=1,2$ 完全相等。因此 $\dim\ker(\Delta_{M_1}-\lambda\,\mathrm{id}) = \dim\ker(\Delta_{M_2}-\lambda\,\mathrm{id})$ 对一切 $\lambda\ge 0$ 成立，证毕。 $\blacksquare$

例如，取 $G = \mathrm{SL}_3(\mathbb{F}_2)$（$168$ 阶单群）及其两个互不共轭但 Gassmann 等价的 $24$ 阶子群（均同构于 $S_4$、指数为 $7$，分别对应 Fano 射影平面的点稳定子与线稳定子），便可系统构造出等谱不等距的闭双曲曲面，进一步结合折纸对称反射甚至可构造出平面上等谱不同形的欧氏多边形区域，从几何上否定了“特征值谱唯一决定黎曼度规”的直觉猜想。

> [!WARNING] 非紧流形与不可定向流形上的 Hodge 理论
> 定理 17.6 中的紧致无边条件与定向条件作用不同：
>
> 1. **非紧致性破坏分部积分与紧嵌入**：在 Euclid 空间 ${\mathbb{R}}^n$（$n\ge 1$）上，线性函数 $f(x)=x^1$ 满足 $\Delta f = 0$，但 $\mathrm{d} f = \mathrm{d} x^1 \neq 0$，引理 17.5(1) 失效。即使限定 $L^2$ 调和形式，对 ${\mathbb{R}}^n$ 上的 $L^2$ 调和函数，由球平均值公式有 $|f(x)|\le\operatorname{Vol}(B_R)^{-1/2}\|f\|_2\to0$（$R\to\infty$），故 $\mathcal{H}^0_{L^2}({\mathbb{R}}^n)=\{0\}$，与 $H^0_{\mathrm{dR}}({\mathbb{R}}^n)\cong{\mathbb{R}}$ 不再同构。
> 2. **不可定向性阻断全局星算子**：在偶维实射影空间 ${\mathbb{RP}}^{2m}$ 上不存在全局非零体积形式，无法定义全局 $*:\Omega^k\to\Omega^{n-k}$。但利用 Riemann 体积密度定义 $L^2$ 内积及 $\mathrm{d}$ 的伴随，闭不可定向流形上的 Hodge 分解仍然成立。也可把度规拉回至定向二重覆盖 $\pi\colon S^{2m}\to{\mathbb{RP}}^{2m}$，此时 $H^k_{\mathrm{dR}}({\mathbb{RP}}^{2m})$ 同构于 $S^{2m}$ 上在对径映射 $\tau$ 下不变的调和 $k$-形式空间（例如当 $k=2m$ 时 $\tau^*(\mathrm{d}\operatorname{Vol})=-\mathrm{d}\operatorname{Vol}$，故 $b_{2m}({\mathbb{RP}}^{2m})=0$）。

## 17.2 Morse 函数、Hessian 指标与 Morse 引理

转向第二条刻画流形拓扑的途径：通过光滑实值函数 $f\colon M\to{\mathbb{R}}$ 的临界点局部二次型来剖析流形整体结构。回顾第 1 章：点 $p\in M$ 称为 $f$ 的**临界点**，若微分 $\mathrm{d} f_p = 0 \in T_p^*M$；全体临界点记为 $\operatorname{Crit}(f)$，其像 $f(\operatorname{Crit}(f))\subset{\mathbb{R}}$ 称为临界值集。

> [!NOTE] 定义 17.12（临界点 Hessian、Morse 指标与 Morse 函数）
> 设 $p\in\operatorname{Crit}(f)$ 为光滑函数 $f\colon M\to{\mathbb{R}}$ 的临界点。定义 $f$ 在 $p$ 处的**Hessian 双线性型** $\operatorname{Hess}_p(f)\colon T_pM\times T_pM\to{\mathbb{R}}$ 为
>
> $$
> \operatorname{Hess}_p(f)(v,w) \coloneqq (XYf)(p),
> $$
>
> 其中 $X,Y\in{\mathfrak{X}}(M)$ 是任意满足 $X_p=v, Y_p=w$ 的光滑向量场。
>
> 1. 若 $\operatorname{Hess}_p(f)$ 非退化（即对所有 $w\in T_pM$ 有 $\operatorname{Hess}_p(f)(v,w)=0 \implies v=0$），则称 $p$ 为**非退化临界点**。
> 2. 非退化临界点 $p$ 的 **Morse 指标** $\lambda(p)$ 定义为 $T_pM$ 上使 $\operatorname{Hess}_p(f)$ 严格负定的最大子空间维数（等价地，在任意局部坐标下 Hessian 矩阵 $\bigl(\frac{\partial^2 f}{\partial x^i\partial x^j}(p)\bigr)$ 的负特征值个数）。
> 3. 若 $f$ 的所有临界点均非退化，则称 $f$ 为 **Morse 函数**（Morse function）。

先验证 $\operatorname{Hess}_p(f)$ 的坐标无关性与对称性：由于 $\mathrm{d} f_p=0$，对任意向量场 $X,Y$ 有

$$
(XYf)(p) - (YXf)(p) = ([X,Y]f)(p) = \mathrm{d} f_p([X,Y]_p) = 0,
$$

故 $(XYf)(p)=(YXf)(p)$；又若 $X'_p=X_p$，则 $(X-X')_p=0$，立得 $((X-X')(Yf))(p)=0$，结合对称性知 $(XYf)(p)=(X'Y'f)(p)$ 仅依赖于 $v=X_p,w=Y_p$ 而与延拓及坐标选择无关。在局部坐标 $(x^1,\dots,x^n)$ 中，$\operatorname{Hess}_p(f)(\partial_i|_p,\partial_j|_p) = \frac{\partial^2 f}{\partial x^i\partial x^j}(p)$；坐标变换仅对矩阵作合同变换 $H\mapsto J^\top H J$，由 Sylvester 惯性定理，非退化性与负特征值个数 $\lambda(p)$ 均为内蕴不变量。

> [!IMPORTANT] 定理 17.13（Morse 引理）
> 设 $p\in M$ 是光滑函数 $f\colon M^n\to{\mathbb{R}}$ 的指标为 $\lambda$ 的非退化临界点。则存在 $p$ 的开邻域 $U$ 及以 $p$ 为原点的局部坐标系 $y=(y^1,\dots,y^n)\colon U\to{\mathbb{R}}^n$（$y(p)=0$），使得在 $U$ 上精确成立标准二次型：
>
> $$
> f(y) = f(p) - (y^1)^2 - \cdots - (y^\lambda)^2 + (y^{\lambda+1})^2 + \cdots + (y^n)^2. \tag{17.12}
> $$

**证明.** 取 $p$ 附近任意局部坐标系 $x=(x^1,\dots,x^n)$ 使 $x(p)=0$，且不妨设坐标域是凸球 $B_\delta(0)\subset{\mathbb{R}}^n$。不失一般性令 $f(p)=0$。

*第一步（Hadamard 引理二次展开）。*对任意 $x\in B_\delta(0)$，由微积分基本定理

$$
f(x) = \int_0^1 \frac{\mathrm{d}}{\mathrm{d} t}f(tx)\,\mathrm{d} t
       = \sum_{i=1}^n x^i g_i(x),
  \qquad g_i(x) \coloneqq \int_0^1 \frac{\partial f}{\partial x^i}(tx)\,\mathrm{d} t.
$$

每个 $g_i$ 在 $B_\delta(0)$ 上光滑，且因 $p$ 是临界点有 $g_i(0) = \partial_i f(0) = 0$。对每个 $g_i$ 再次应用 Hadamard 引理得 $g_i(x) = \sum_{j=1}^n x^j \tilde{h}_{ij}(x)$，其中 $\tilde{h}_{ij}$ 光滑。令对称化函数 $h_{ij}(x) \coloneqq \frac{1}{2}(\tilde{h}_{ij}(x)+\tilde{h}_{ji}(x))$，则

$$
f(x) = \sum_{i,j=1}^n h_{ij}(x)x^i x^j,
  \qquad h_{ij}(x) = h_{ji}(x).
$$

两边对 $x^i,x^j$ 求二阶偏导并在 $x=0$ 取值，立即得 $h_{ij}(0) = \frac{1}{2}\frac{\partial^2 f}{\partial x^i\partial x^j}(0)$，故对称矩阵 $H(0)=(h_{ij}(0))$ 非退化。

*第二步（光滑变体 Gram–Schmidt 合同对角化）。*对 $r=0,1,\dots,n$ 归纳构造 $0$ 附近的光滑局部坐标系 $u=(u^1,\dots,u^n)$，使

$$
f(u) = \sum_{a=1}^r \varepsilon_a (u^a)^2 + \sum_{i,j=r+1}^n h_{ij}^{(r)}(u)\,u^i u^j, \tag{17.13}
$$

其中 $\varepsilon_a\in\{+1,-1\}$，且对称矩阵 $\bigl(h_{ij}^{(r)}(0)\bigr)_{i,j>r}$ 非退化。$r=0$ 已由第一步成立。假设 (17.13) 对 $r-1$ 成立（为简洁略去上标 $(r-1)$）。因对称矩阵 $(h_{ij}(0))_{i,j\ge r}$ 非退化，对坐标 $(u^r,\dots,u^n)$ 作一次常系数线性变换即可使 $h_{rr}(0)\neq 0$。取 $\varepsilon_r \coloneqq \operatorname{sgn}(h_{rr}(0))\in\{\pm 1\}$，在充分小的邻域内 $|h_{rr}(u)|>0$ 光滑。对二次型作配方：

$$
\begin{aligned}
\sum_{i,j\ge r} h_{ij}(u)u^i u^j
  &= \varepsilon_r |h_{rr}(u)|\biggl(u^r + \sum_{j>r}\frac{h_{rj}(u)}{h_{rr}(u)}u^j\biggr)^2 \\
  &\quad + \sum_{i,j>r} \biggl(h_{ij}(u) - \frac{h_{ri}(u)h_{rj}(u)}{h_{rr}(u)}\biggr) u^i u^j.
\end{aligned}
$$

据此定义新坐标映射 $\tilde{u}=\Phi(u)$：

$$
\tilde{u}^r \coloneqq \sqrt{|h_{rr}(u)|}\biggl(u^r + \sum_{j>r}\frac{h_{rj}(u)}{h_{rr}(u)}u^j\biggr),
  \qquad \tilde{u}^k \coloneqq u^k\;(k\neq r).
$$

在原点 $u=0$ 处，Jacobi 矩阵 $D\Phi(0)$ 是上三角阵，其对角元除第 $r$ 项为 $\sqrt{|h_{rr}(0)|}>0$ 外其余全为 $1$，故 $\det D\Phi(0)=\sqrt{|h_{rr}(0)|}\neq 0$。由反函数定理，$\Phi$ 在 $0$ 的某个开邻域上是光滑微分同胚；令 $h_{ij}^{(r)}(\tilde{u}) \coloneqq \bigl(h_{ij}-\frac{h_{ri}h_{rj}}{h_{rr}}\bigr)\circ\Phi^{-1}(\tilde{u})$；由 Schur 补公式 $\det\bigl(h_{ij}(0)\bigr)_{i,j\ge r} = h_{rr}(0)\det\bigl(h^{(r)}_{ij}(0)\bigr)_{i,j>r}$ 知后者仍非退化，即完成第 $r$ 步归纳。

当 $r=n$ 时重排坐标使全部 $\varepsilon_a=-1$ 排在前 $\tilde\lambda$ 位，得形如 (17.12) 的表达式。在 $y$-坐标下 $\operatorname{Hess}_p(f) = \mathrm{diag}(-2,\dots,-2,+2,\dots,+2)$，其负特征值个数为 $\tilde\lambda$；由指标的坐标无关性知 $\tilde\lambda=\lambda$。 $\blacksquare$

> [!IMPORTANT] 推论 17.14（临界点孤立性与有限性）
> 光滑函数的非退化临界点必为孤立临界点。特别地，紧流形上任意 Morse 函数的临界点集 $\operatorname{Crit}(f)$ 必为有限集。

**证明.** 在 Morse 坐标 (17.12) 中，$\mathrm{d} f = 2\bigl(-\sum_{i=1}^\lambda y^i\mathrm{d} y^i + \sum_{j=\lambda+1}^n y^j\mathrm{d} y^j\bigr)$ 仅在 $y=0$ 处为零，故 $p$ 在邻域 $U$ 内无其他临界点。当 $M$ 紧致时，临界点集是 $\mathrm{d} f$ 的零集，因而闭且紧致，再由离散性即知 $\operatorname{Crit}(f)$ 有限。 $\blacksquare$

Morse 函数不仅存在，而且在函数空间中是稠密的：

> [!IMPORTANT] 命题 17.15（Morse 函数的稠密性）
> 设 $M\subset{\mathbb{R}}^N$ 为嵌入 Euclid 空间的光滑子流形（总可由第 1 章 Whitney 嵌入定理实现），$f\in C^\infty(M)$。对每个 $a\in{\mathbb{R}}^N$ 令线性扰动函数 $f_a(x) \coloneqq f(x) - \langle a,x\rangle$。则对几乎所有 $a\in{\mathbb{R}}^N$（除去一个 Lebesgue 零测集），$f_a$ 都是 Morse 函数。特别地，当 $M$ 紧致时，Morse 函数在 $C^\infty(M)$ 中按 $C^2$ 拓扑稠密（事实上开且稠密）。

**证明.** 用可数个局部坐标图卡 $\{U_\alpha\}$ 覆盖 $M$，使每块图卡中坐标投影 $\pi_\alpha\colon{\mathbb{R}}^N\to{\mathbb{R}}^n$（取某 $n$ 个标准坐标分量，不妨设为 $(x^1,\dots,x^n)$）限制在 $U_\alpha$ 上为光滑嵌入。将其余坐标写为 $(x^{n+1},\dots,x^N) = \psi(x^1,\dots,x^n)$，并将 $a=(a',a'')\in{\mathbb{R}}^n\times{\mathbb{R}}^{N-n}$ 拆分。固定 $a''\in{\mathbb{R}}^{N-n}$，记 $g_{a''}(x^1,\dots,x^n) \coloneqq f(x',\psi(x')) - \langle a'',\psi(x')\rangle$，则

$$
f_a(x',\psi(x')) = g_{a''}(x') - \sum_{i=1}^n a_i x^i.
$$

于是点 $x'\in\pi_\alpha(U_\alpha)$ 是 $f_a$ 的临界点当且仅当 $\nabla g_{a''}(x') = a'$，且该临界点退化当且仅当 $\det D(\nabla g_{a''})(x') = 0$，即 $a'$ 是光滑映射 $\nabla g_{a''}\colon \pi_\alpha(U_\alpha)\to{\mathbb{R}}^n$ 的临界值。由 Sard 定理（第 1 章），对每个固定的 $a''$，使 $f_a|_{U_\alpha}$ 含退化临界点的 $a'\in{\mathbb{R}}^n$ 构成零测集；再由 Fubini 定理，对应的 $a\in{\mathbb{R}}^N$ 在 ${\mathbb{R}}^N$ 中零测。对可数个图卡 $U_\alpha$ 取并仍为零测集，故几乎所有 $a\in{\mathbb{R}}^N$ 均给出 Morse 函数 $f_a$。当 $M$ 紧致时 $\|\langle a,x\rangle|_M\|_{C^2}=O(|a|)$，取 $a\to 0$ 即得 $C^2$ 稠密性。 $\blacksquare$

## 17.3 句柄附着、CW 重构与 Morse 不等式

设 $f\colon M^n\to{\mathbb{R}}$ 为光滑函数，记其子水平集为 $M^a \coloneqq f^{-1}((-\infty,a])$。当 $M$ 紧致时，所有 $M^a$ 自动紧致。下面两条基本定理完整刻画 $M^a$ 随水平值 $a$ 递增时的光滑与同伦演变。

> [!IMPORTANT] 定理 17.16（第一 Morse 基本定理：无临界值的微分同胚）
> 设 $a<b$ 使闭带状区域 $f^{-1}([a,b])$ 紧致且不含 $f$ 的临界点。则 $M^b$ 微分同胚于 $M^a$，且 $M^a$ 是 $M^b$ 的强形变收缩核。

**证明.** 在 $M$ 上任取一个 Riemann 度规 $g$。因 $f^{-1}([a,b])$ 紧致且与闭集 $\operatorname{Crit}(f)$ 不交，存在包含 $f^{-1}([a,b])$ 的相对紧开集 $W$ 使 $\overline{W}\cap\operatorname{Crit}(f)=\emptyset$，故在 $\overline{W}$ 上 $|\operatorname{grad} f|_g^2 \ge \delta > 0$。取光滑隆起函数 $\rho\colon M\to[0,1]$，使 $\rho|_{f^{-1}([a,b])}\equiv 1$ 且 $\operatorname{supp}(\rho)\subset W$，定义紧支光滑向量场

$$
V \coloneqq -\rho\,\frac{\operatorname{grad} f}{|\operatorname{grad} f|_g^2} \in {\mathfrak{X}}_c(M).
$$

由于 $V$ 紧支，它生成定义在全时间 ${\mathbb{R}}$ 上的单参数微分同胚群 $\Phi_t\colon M\to M$。对任意 $x\in M$，沿轨线有

$$
\frac{\mathrm{d}}{\mathrm{d} t} f(\Phi_t(x)) = \langle\operatorname{grad} f, V\rangle_g = -\rho(\Phi_t(x)) \le 0,
$$

且只要 $\Phi_t(x)\in f^{-1}([a,b])$，该导数恒等于 $-1$。于是若 $x\in M^b$：当 $f(x)\le a$ 时 $f(\Phi_{b-a}(x))\le f(x)\le a$；当 $a<f(x)\le b$ 时，轨线在 $[0,f(x)-a]$ 时间内匀速下降至 $M^a$，故在 $t=b-a\ge f(x)-a$ 处必落入 $M^a$。反之，若 $y\in M^a$，则 $\Phi_{-(b-a)}(y)\in M^b$（因 $\frac{\mathrm{d}}{\mathrm{d} t}f(\Phi_{-t}(y))\le 1$ 离开 $[a,b]$ 前最多上升 $b-a$）。因此 $\Phi_{b-a}\colon M^b\to M^a$ 是微分同胚（逆为 $\Phi_{a-b}$）。

进一步，定义连续映射 $R\colon M^b\times[0,1]\to M^b$ 为

$$
R(x,s) \coloneqq \begin{cases}
    x, & f(x)\le a, \\
    \Phi_{s(f(x)-a)}(x), & a\le f(x)\le b.
  \end{cases}
$$

直接检验 $R(\cdot,0)=\mathrm{id}_{M^b}$，$R(M^b,1)\subset M^a$，且对所有 $x\in M^a$ 有 $R(x,s)=x$，故 $M^a$ 是 $M^b$ 的强形变收缩核。 $\blacksquare$

当 $a$ 越过一个临界值时，子水平集的拓扑发生精确的手术跃迁。称 $H^{\lambda,n} \coloneqq D^\lambda\times D^{n-\lambda}$ 为**$n$ 维 $\lambda$-句柄**，其边界分为附着部 $\partial_- H^{\lambda,n} = \partial D^\lambda\times D^{n-\lambda}$ 与自由部 $\partial_+ H^{\lambda,n} = D^\lambda\times \partial D^{n-\lambda}$，其中 $D^\lambda\times\{0\}$ 称为句柄的**核**（core）。

> [!IMPORTANT] 定理 17.17（第二 Morse 基本定理：胞腔与句柄附着）
> 设 $p\in M^n$ 是 $f$ 的指标为 $\lambda$ 的非退化临界点，$f(p)=c$。若存在 $\varepsilon>0$ 使 $f^{-1}([c-\varepsilon,c+\varepsilon])$ 紧致且除 $p$ 外不含其他临界点，则对充分小的 $\varepsilon>0$：
>
> 1. **同伦版本**：$M^{c+\varepsilon}$ 同伦等价于在 $M^{c-\varepsilon}$ 上沿边界 $\partial D^\lambda$ 附着一个 $\lambda$-维胞腔 $D^\lambda$ 所得空间 $M^{c-\varepsilon}\cup_{\partial D^\lambda} D^\lambda$。
> 2. **光滑句柄版本**：在光滑化棱角后，$M^{c+\varepsilon}$ 微分同胚于在带边流形 $M^{c-\varepsilon}$ 上沿 $\partial M^{c-\varepsilon}$ 附着一个 $\lambda$-句柄 $D^\lambda\times D^{n-\lambda}$ 所得带边流形。

**证明.** 由 Morse 引理（定理 17.13），在 $p$ 的开邻域 $U$ 上取坐标 $y=(y_-,y_+)\in{\mathbb{R}}^\lambda\times{\mathbb{R}}^{n-\lambda}$，使

$$
f(y) = c - |y_-|^2 + |y_+|^2,
$$

并缩小 $\varepsilon>0$ 使闭球 $\{|y_-|^2+|y_+|^2 \le 2\varepsilon\}\subset U$。选取光滑递减函数 $\mu\colon[0,\infty)\to[0,\infty)$，满足：

$$
\mu(0) > \varepsilon, \qquad
  \mu(s) = 0 \;(\forall\,s\ge 2\varepsilon), \qquad
  -1 < \mu'(s) \le 0 \;(\forall\,s\ge 0).
$$

（只要取 $\mu(0)\in(\varepsilon,2\varepsilon)$，例如 $\mu(0)=\frac{3}{2}\varepsilon$，曲线从 $(0,\mu(0))$ 降至 $(2\varepsilon,0)$ 的平均斜率 $-\frac{\mu(0)}{2\varepsilon}\in(-1,-\frac{1}{2})$ 严格大于 $-1$，故可平滑构造满足 $-1<\mu'\le 0$ 的函数。）定义修正光滑函数 $F\colon M\to{\mathbb{R}}$：在 $U$ 内令

$$
F(y) \coloneqq f(y) - \mu\bigl(|y_-|^2 + 2|y_+|^2\bigr)
  = c - |y_-|^2 + |y_+|^2 - \mu\bigl(|y_-|^2 + 2|y_+|^2\bigr),
$$

在 $M\setminus U$ 上令 $F\coloneqq f$。记 $\xi \coloneqq |y_-|^2 + 2|y_+|^2$，则 $F$ 具有四条关键性质：

1. **不产生新临界点**：在 $U$ 内直接求微分，
  
$$
\mathrm{d} F = -2\bigl(1+\mu'(\xi)\bigr)\sum_{i=1}^\lambda y^i\mathrm{d} y^i
            + 2\bigl(1-2\mu'(\xi)\bigr)\sum_{j=\lambda+1}^n y^j\mathrm{d} y^j.
$$

  因 $-1<\mu'(\xi)\le 0$，故 $1+\mu'(\xi)>0$ 且 $1-2\mu'(\xi)\ge 1>0$，于是 $\mathrm{d} F=0$ 在 $U$ 内仅在 $y=0$（即 $p$）成立，故 $\operatorname{Crit}(F)=\operatorname{Crit}(f)$。
2. **高层子水平集重合**：因 $F\le f$，总有 $M^{c+\varepsilon}\subseteq F^{-1}((-\infty,c+\varepsilon])$；反之，若 $F(y)\le c+\varepsilon$ 且 $\xi<2\varepsilon$，则 $f(y)=c-|y_-|^2+|y_+|^2 \le c+\frac{1}{2}\xi < c+\varepsilon$，故精确有 $\{F\le c+\varepsilon\} = M^{c+\varepsilon}$。
3. **越过临界值**：因 $F(p)=c-\mu(0)<c-\varepsilon$，区域 $F^{-1}([c-\varepsilon,c+\varepsilon])$ 紧致且不含 $F$ 的任何临界点。应用定理 17.16 于 $F$，立即得到微分同胚与强形变收缩
  
$$
M^{c+\varepsilon} = \{F\le c+\varepsilon\} \cong \{F\le c-\varepsilon\}.
$$
4. **强形变收缩至胞腔附着与句柄识别**：记核心 $\lambda$-胞腔 $e^\lambda \coloneqq \{(y_-,0)\in U \mid |y_-|^2\le \varepsilon\}$，其边界 $\partial e^\lambda = \{|y_-|^2=\varepsilon,y_+=0\}\subset \{f=c-\varepsilon\}=\partial M^{c-\varepsilon}$。检验 $e^\lambda\subset \{F\le c-\varepsilon\}$：因 $F(y_-,0)=c-|y_-|^2-\mu(|y_-|^2)$，其对 $|y_-|^2$ 的导数为 $-(1+\mu')<0$，而在 $|y_-|^2=0$ 处 $F(0)=c-\mu(0)<c-\varepsilon$，故沿 $e^\lambda$ 恒有 $F\le c-\varepsilon$。最后，记 $H \coloneqq \overline{\{F\le c-\varepsilon\}\setminus M^{c-\varepsilon}}$；因在 $\xi\ge 2\varepsilon$ 处 $F=f$，故 $H\subset\{\xi\le 2\varepsilon\}\subset U$，且 $H\subset\{f\ge c-\varepsilon\}$。注意 $\partial F/\partial(|y_+|^2) = 1-2\mu'(\xi)>0$，故缩小 $|y_+|$ 时 $F$ 与 $f$ 均不增。对 $t\in[0,1]$ 定义 $r_t$：在 $M^{c-\varepsilon}$ 上恒等；在 $H\cap\{|y_-|^2\le\varepsilon\}$ 上令 $r_t(y_-,y_+) \coloneqq (y_-,ty_+)$，此时 $f(y_-,ty_+)\ge c-|y_-|^2\ge c-\varepsilon$，$t=0$ 时落在 $e^\lambda$ 上；在 $H\cap\{|y_-|^2\ge\varepsilon\}$ 上（此处 $f\ge c-\varepsilon$ 给出 $|y_+|^2\ge|y_-|^2-\varepsilon$）令 $r_t(y_-,y_+) \coloneqq (y_-,s_t y_+)$，其中 $s_t \coloneqq t+(1-t)\bigl((|y_-|^2-\varepsilon)/|y_+|^2\bigr)^{1/2}\in[0,1]$，在 $y_+=0$ 时约定 $s_t=1$（因 $|s_t y_+|\le |y_+|$，乘积在此连续）。这就把 $|y_+|$ 线性缩至 $(|y_-|^2-\varepsilon)^{1/2}$，$t=0$ 时恰落在 $\{f=c-\varepsilon\}=\partial M^{c-\varepsilon}$ 上。两种情形在 $|y_-|^2=\varepsilon$ 处吻合，且在 $H\cap\partial M^{c-\varepsilon}$ 上 $s_t\equiv 1$，故 $r_t$ 连续、$r_1=\mathrm{id}$、$r_t$ 在 $M^{c-\varepsilon}\cup e^\lambda$ 上恒等、$r_0$ 的像为 $M^{c-\varepsilon}\cup e^\lambda$。这就构造了 $\{F\le c-\varepsilon\}$ 到 $M^{c-\varepsilon}\cup e^\lambda$ 的强形变收缩，证毕 (1)。

  为证 (2)，取充分小的 $\delta>0$ 使 $|y_+|^2\le\delta$ 时 $F(0,y_+)<c-\varepsilon$。因 $F$ 随 $|y_-|^2$ 严格递减，故

$$
H_\delta=\{ |y_+|^2\le\delta,\ |y_-|^2\le\varepsilon+|y_+|^2\}\subset\{F<c-\varepsilon\}.
$$

  把 $y_-$ 除以 $\sqrt{\varepsilon+|y_+|^2}$、$y_+$ 除以 $\sqrt\delta$，即把 $H_\delta$ 连同它与 $M^{c-\varepsilon}$ 的交化为 $(D^\lambda\times D^{n-\lambda},\partial D^\lambda\times D^{n-\lambda})$。在新旧边界之间，向量场 $(y_-,-y_+)$ 使 $F,f$ 均严格下降，并在 $|y_+|^2=\delta$ 处指向句柄内部。故将 $M^{c-\varepsilon}\cup H_\delta$ 的棱角沿此流光滑化后，两条边界在流线坐标中只差一段可伸缩的领邻域，在 $F=f$ 处保持不动，遂得所需微分同胚。 $\blacksquare$

若同一临界值 $c$ 处有多个非退化临界点 $p_1,\dots,p_r$，因它们彼此孤立，可在互不相交的 Morse 坐标球上同步实施上述构造，结果等价于同时附着 $r$ 个对应指标的胞腔（或句柄）。由此立得两项重要推论：

> [!IMPORTANT] 推论 17.18（CW 胞腔重构与 Reeb 球面定理）
> 设 $M^n$ 是紧致无边光滑流形，$f\colon M\to{\mathbb{R}}$ 是 Morse 函数。
>
> 1. $M$ 同伦等价于一个有限 CW 复形，其 $\lambda$-维胞腔个数恰等于 $f$ 的指标为 $\lambda$ 的临界点个数 $c_\lambda(f)$。
> 2. **Reeb 球面定理**：若闭流形 $M^n$ 上存在恰有 $2$ 个临界点的 Morse 函数，则 $M^n$ 同胚于标准球面 $S^n$。

**证明.** (1) 按临界值递增顺序 $c_1<\cdots<c_\nu$ 逐一应用定理 17.16 与定理 17.17，并对 $M^{c_i-\varepsilon}$ 已同伦等价的 CW 复形 $K_{i-1}$ 用以下两条同伦论事实归纳：沿同伦的附着映射粘合胞腔所得空间同伦等价；附着映射 $\partial D^\lambda\to K_{i-1}$ 由胞腔逼近定理可同伦到 $(\lambda-1)$-骨架内。于是每步得到多一个 $\lambda$-胞腔的 CW 复形 $K_i\simeq M^{c_i+\varepsilon}$。

(2) $f$ 在紧流形 $M$ 上必取到全局极小值 $a$ 与全局极大值 $b$，此二点恰为全部临界点，指标必分别为 $0$ 与 $n$。取充分小 $\varepsilon>0$，由 Morse 引理知 $M^{a+\varepsilon}\cong D^n$ 且 $M\setminus\operatorname{int}(M^{b-\varepsilon}) = \{f\ge b-\varepsilon\}\cong D^n$。又区间 $[a+\varepsilon,b-\varepsilon]$ 不含临界值，由定理 17.16 知 $M^{b-\varepsilon}\cong M^{a+\varepsilon}\cong D^n$。于是 $M$ 由两个闭 $n$-球盘 $D_-^n,D_+^n$ 沿边界球面经某个微分同胚 $\varphi\colon\partial D_+^n\to\partial D_-^n$ 粘合而成。将 $\varphi$ 径向锥延拓为同胚 $\tilde\varphi\colon D_+^n\to D_+^n$（令 $\tilde\varphi(r\theta)=r\varphi(\theta)$），即构造出 $M = D_-^n\cup_\varphi D_+^n \approx D_-^n\cup_{\mathrm{id}} D_+^n \approx S^n$ 的同胚。 $\blacksquare$

注意 Reeb 定理中的锥延拓 $\tilde\varphi$ 在原点处仅保证连续而未必光滑：在高维（如 $n=7$）时，存在由非平凡 $\varphi\in\operatorname{Diff}(S^6)$ 粘合而成的**怪球**（exotic sphere，见第 12 章），它们同胚于 $S^7$ 且允许仅含 $2$ 个临界点的 Morse 函数，却不微分同胚于标准 $S^7$。

接下来将句柄分解翻译为同调的定量界限。对任意域 $\mathbb{F}$ 与有限维分次向量空间 $A_\bullet=\bigoplus_{k\ge 0} A_k$，记其 Poincaré 多项式为 $P_{A_\bullet}(t) \coloneqq \sum_{k\ge 0} (\dim_{\mathbb{F}} A_k)t^k$。

> [!IMPORTANT] 引理 17.19（长正合列的次可加性）
> 设 $\cdots\to A_k \xrightarrow{i_k} B_k \xrightarrow{j_k} C_k \xrightarrow{\partial_k} A_{k-1}\to\cdots$ 是有限维分次 $\mathbb{F}$-向量空间的长正合列（当 $k<0$ 或 $k>n$ 时各项为零）。则存在非负整系数多项式 $Q(t)$ 使得
>
> $$
> P_{A_\bullet}(t) + P_{C_\bullet}(t) - P_{B_\bullet}(t) = (1+t)Q(t).
> $$

**证明.** 记 $a_k=\dim A_k, b_k=\dim B_k, c_k=\dim C_k$ 及 $\alpha_k=\dim\ker i_k$, $\beta_k=\dim\ker j_k$, $\gamma_k=\dim\ker\partial_k$。由正合性与秩-零度定理，$\operatorname{im}(\partial_{k+1})=\ker i_k$ 等给出

$$
a_k = \alpha_k + \beta_k, \qquad
  b_k = \beta_k + \gamma_k, \qquad
  c_k = \gamma_k + \alpha_{k-1}.
$$

于是 $a_k - b_k + c_k = \alpha_k + \alpha_{k-1}$。乘以 $t^k$ 并对 $k\ge 0$ 求和（注意 $\alpha_{-1}=0$），即得

$$
P_{A_\bullet}(t) - P_{B_\bullet}(t) + P_{C_\bullet}(t)
  = \sum_{k\ge 0} (\alpha_k + \alpha_{k-1})t^k
  = (1+t)\sum_{k\ge 0}\alpha_k t^k,
$$

其中 $Q(t) \coloneqq \sum_{k\ge 0}\alpha_k t^k$ 具有非负整数系数。 $\blacksquare$

> [!IMPORTANT] 定理 17.20（强、弱 Morse 不等式与 Euler 示性数）
> 设 $f\colon M^n\to{\mathbb{R}}$ 为闭流形上的 Morse 函数，$c_k(f)$ 为指标为 $k$ 的临界点个数，$b_k(M;\mathbb{F})=\dim_{\mathbb{F}} H_k(M;\mathbb{F})$ 为任一系数域 $\mathbb{F}$ 下的 Betti 数。记 Morse 多项式 $P_f(t)\coloneqq\sum_{k=0}^n c_k(f)t^k$ 与 Poincaré 多项式 $P_M(t)\coloneqq\sum_{k=0}^n b_k(M;\mathbb{F})t^k$。则存在非负整系数多项式 $Q(t)=\sum_{k=0}^{n-1} q_k t^k$ 满足
>
> $$
> P_f(t) - P_M(t) = (1+t)Q(t). \tag{17.14}
> $$
>
> 等价地，对所有 $0\le k\le n$ 成立：
>
> 1. **强 Morse 不等式**：$\displaystyle\sum_{j=0}^k (-1)^{k-j} c_j(f) \ge \sum_{j=0}^k (-1)^{k-j} b_j(M;\mathbb{F})$；
> 2. **弱 Morse 不等式**：$c_k(f) \ge b_k(M;\mathbb{F})$；
> 3. **Euler–Poincaré 等式**：$\displaystyle\sum_{k=0}^n (-1)^k c_k(f) = \chi(M)$。

**证明.** 设 $f$ 的全部不同临界值为 $v_1 < v_2 < \cdots < v_\nu$。取正则值 $t_0 < v_1 < t_1 < v_2 < \cdots < v_\nu < t_\nu$，并记过滤子流形 $M_i \coloneqq M^{t_i}$（故 $M_0=\emptyset$，$M_\nu=M$）。对每个 $1\le i\le \nu$，偶 $(M_i,M_{i-1})$ 诱导同调长正合列

$$
\cdots \to H_k(M_{i-1}) \to H_k(M_i) \to H_k(M_i,M_{i-1}) \to H_{k-1}(M_{i-1})\to\cdots
$$

（省略系数域 $\mathbb{F}$）。应用引理 17.19，存在非负整系数多项式 $Q_i(t)$ 使

$$
P_{M_{i-1}}(t) + P_{M_i,M_{i-1}}(t) - P_{M_i}(t) = (1+t)Q_i(t).
$$

对 $i=1,\dots,\nu$ 作望远镜求和，结合 $P_{M_0}=0$ 与 $P_{M_\nu}=P_M$，令 $Q(t)\coloneqq\sum_{i=1}^\nu Q_i(t)$ 得

$$
\sum_{i=1}^\nu P_{M_i,M_{i-1}}(t) - P_M(t) = (1+t)Q(t).
$$

另一方面，记 $\operatorname{Crit}_i \coloneqq \operatorname{Crit}(f)\cap f^{-1}(v_i)$。由定理 17.17 及奇异同调的切除定理（第 10 章），相对同调分解为句柄核心胞腔之直和：

$$
H_*(M_i,M_{i-1};\mathbb{F})
  \cong \bigoplus_{p\in\operatorname{Crit}_i} H_*(D^{\lambda(p)},\partial D^{\lambda(p)};\mathbb{F}).
$$

因 $H_k(D^\lambda,\partial D^\lambda;\mathbb{F})$ 仅在 $k=\lambda$ 时为一维 $\mathbb{F}$、其余维数为零，故 $P_{M_i,M_{i-1}}(t) = \sum_{p\in\operatorname{Crit}_i} t^{\lambda(p)}$，求和即得 $\sum_{i=1}^\nu P_{M_i,M_{i-1}}(t) = P_f(t)$，证毕 (17.14)。

将 (17.14) 两边同乘 $(1+t)^{-1} = \sum_{m\ge 0}(-1)^m t^m$，比较 $t^k$ 系数即得 $\sum_{j=0}^k (-1)^{k-j}(c_j-b_j) = q_k \ge 0$，此即强 Morse 不等式 (1)。将 (1) 对 $k$ 与 $k-1$ 相加（或直接对比 $c_k-b_k = q_k+q_{k-1}\ge 0$）得弱不等式 (2)。最后在 (17.14) 中令 $t=-1$，右边归零，立得 (3)。 $\blacksquare$

若某 Morse 函数使所有弱不等式均取等号（即 $P_f(t)=P_M(t)$），则称其为**$\mathbb{F}$-完美 Morse 函数**。

#### 例 17.21（$S^n, T^2, {\mathbb{CP}}^n$ 上的完美 Morse 函数）

1. **球面 $S^n$**：高度函数 $h(x_0,\dots,x_n)=x_0$ 恰有指标 $0,n$ 的两个临界点，$P_h(t)=1+t^n=P_{S^n}(t)$，故为完美 Morse 函数。
2. **环面 $T^2$**：倾斜放置于 ${\mathbb{R}}^3$ 中的高度函数恰有 $1$ 个极小、$2$ 个鞍点、$1$ 个极大（见第 17.4 节数值检验），$P_h(t)=1+2t+t^2=P_{T^2}(t)$，亦完美。
3. **复射影空间 ${\mathbb{CP}}^n$**：在齐次坐标 $[z_0:\cdots:z_n]$ 下定义
  
$$
f([z_0:\cdots:z_n]) \coloneqq \frac{\sum_{j=0}^n j\,|z_j|^2}{\sum_{j=0}^n |z_j|^2}.
$$

  在仿射图卡 $V_k=\{z_k\neq 0\}$ 上取坐标 $v_j = z_j/z_k$（$j\neq k$），展开得
  
$$
f|_{V_k}(v) = \frac{k + \sum_{j\neq k} j|v_j|^2}{1 + \sum_{j\neq k}|v_j|^2}
    = k + \sum_{j\neq k}(j-k)|v_j|^2 + O(|v|^4).
$$

  求微分易见 $f$ 在 $V_k$ 中仅有唯一临界点 $p_k=(0,\dots,0)$（即 $[0:\cdots:1:\cdots:0]$）；写 $v_j=x_j+iy_j$，Hessian 为 $2\sum_{j\neq k}(j-k)(x_j^2+y_j^2)$，对每个 $j<k$ 贡献 $2$ 个负特征值，故 $\lambda(p_k)=2k$（$k=0,1,\dots,n$）。因此 $P_f(t) = 1 + t^2 + t^4 + \cdots + t^{2n}$。由于所有奇数次项系数 $c_{2m+1}=0$，在 $P_f(t)-P_{{\mathbb{CP}}^n}(t)=(1+t)Q(t)$ 中若 $Q\neq 0$ 则必在某奇数次出现正项导致矛盾，故 $Q\equiv 0$。无需任何繁琐胞腔粘合计算，立得 ${\mathbb{CP}}^n$ 在任意域 $\mathbb{F}$ 上的全部 Betti 数：
  
$$
P_{{\mathbb{CP}}^n,\mathbb{F}}(t) = 1 + t^2 + t^4 + \cdots + t^{2n}.
$$

### 17.3.1 Morse–Smale 链复形、Witten 超对称形变与奇异空间相交同调

定理 17.20 仅依赖临界点个数 $c_k(f)$ 给出同调维数上界；若要从 Morse 函数直接完整重构整系数同调群 $H_*(M;{\mathbb{Z}})$，必须计入相邻指标临界点之间的梯度流线，从而搭建起联结动力系统、椭圆分析与代数拓扑的桥梁。

设 $f\colon M\to{\mathbb{R}}$ 为闭流形上的 Morse 函数，$g$ 为 Riemann 度规，记负梯度流 $\varphi_t$ 为常微分方程 $\dot\gamma(t) = -\operatorname{grad}_g f(\gamma(t))$ 生成的单参数微分同胚群。对每个临界点 $p\in\operatorname{Crit}(f)$，定义其**不稳定流形**（descending manifold）与**稳定流形**（ascending manifold）为

$$
W^u(p) \coloneqq \bigl\{x\in M \mid \lim_{t\to-\infty}\varphi_t(x)=p\bigr\}, \quad
  W^s(p) \coloneqq \bigl\{x\in M \mid \lim_{t\to+\infty}\varphi_t(x)=p\bigr\}.
$$

由稳定流形定理，$W^u(p)\cong{\mathbb{R}}^{\lambda(p)}$ 与 $W^s(p)\cong{\mathbb{R}}^{n-\lambda(p)}$ 为单射浸入子流形。若对任意一对临界点 $p,q\in\operatorname{Crit}(f)$ 均成立横截相交条件 $W^u(p)\pitchfork W^s(q)$，则称 $(f,g)$ 满足 **Morse–Smale 条件**（对固定 Morse 函数 $f$，满足此条件的度规在 $C^\infty$ 空间中稠密）。此时对任意 $p\neq q$，连接 $p$ 到 $q$ 的非平凡负梯度流线模去时间平移构成的光滑流形

$$
\widehat{\mathcal{M}}(p,q) \coloneqq \bigl(W^u(p)\cap W^s(q)\bigr)/{\mathbb{R}}
$$

具有维数 $\dim\widehat{\mathcal{M}}(p,q) = \lambda(p) - \lambda(q) - 1$。

> [!IMPORTANT] 定理 17.22（Morse–Smale 链复形与同调同构）
> 设 $(f,g)$ 满足 Morse–Smale 条件。为每个临界点 $p$ 的不稳定流形 $W^u(p)$ 选定定向，定义 $k$ 阶 **Morse 链群**为自由阿贝尔群 $C_k^{\mathrm{Morse}}(f,g) \coloneqq \bigoplus_{\lambda(p)=k}{\mathbb{Z}}\cdot p$，并定义边界算子 $\partial_k\colon C_k^{\mathrm{Morse}}(f,g)\to C_{k-1}^{\mathrm{Morse}}(f,g)$ 为
>
> $$
> \partial_k p \coloneqq \sum_{\lambda(q)=k-1} n(p,q)\,q,
>   \qquad n(p,q) \coloneqq \sum_{\gamma\in\widehat{\mathcal{M}}(p,q)} \varepsilon(\gamma) \in {\mathbb{Z}}, \tag{17.15}
> $$
>
> 其中 $\lambda(p)-\lambda(q)=1$ 时 $\widehat{\mathcal{M}}(p,q)$ 为有限点集，$\varepsilon(\gamma)\in\{\pm 1\}$ 比较沿流线 $\gamma$ 的自然定向与 $W^u(p), W^u(q)$ 的选定定向。则：
>
> 1. $\partial_{k-1}\circ\partial_k = 0$，即 $(C_\bullet^{\mathrm{Morse}}(f,g),\partial)$ 构成链复形；
> 2. 其同调与流形的奇异同调自然同构：$H_k\bigl(C_\bullet^{\mathrm{Morse}}(f,g),\partial\bigr) \cong H_k(M;{\mathbb{Z}})$。

**核心几何机制（$\partial^2=0$ 的断裂流线紧化）.** 展开 $(\partial_{k-1}\circ\partial_k)(p) = \sum_{\lambda(r)=k-2}\bigl(\sum_{\lambda(q)=k-1} n(p,q)n(q,r)\bigr)r$。固定 $\lambda(p)=k$ 与 $\lambda(r)=k-2$，此时模空间 $\widehat{\mathcal{M}}(p,r)$ 是光滑定向 $1$ 维流形。由梯度流能量单调性及 Morse–Smale 横截胶合定理，$\widehat{\mathcal{M}}(p,r)$ 容许自然紧化为带边紧致定向 $1$ 维流形 $\overline{\mathcal{M}}(p,r)$，其边界恰好由在中间指标 $k-1$ 临界点 $q$ 处断裂的**一次断裂流线**（broken trajectories）组成：

$$
\partial\overline{\mathcal{M}}(p,r)
  \cong \bigsqcup_{\lambda(q)=k-1} \widehat{\mathcal{M}}(p,q)\times\widehat{\mathcal{M}}(q,r),
$$

且诱导边界定向恰赋予每对 $(\gamma_1,\gamma_2)$ 符号 $\varepsilon(\gamma_1)\varepsilon(\gamma_2)$。由于任意紧致定向 $1$ 维流形是有限个闭圆周与闭区间之并，其带符号边界点数之和恒为零，故 $\sum_{\lambda(q)=k-1} n(p,q)n(q,r) = 0$，从而 $\partial^2=0$。对 (2)，沿递增临界值比较不稳定流形所构成的胞腔分解与第 10 章胞腔链复形，即见 $\partial_k$ 与胞腔边界映射一致（此机制也是第 8 章辛 Floer 同调与第 13 章 Heegaard Floer 同调的有限维原型）。 $\blacksquare$

Witten 给出了另一条纯分析路线，用 Hodge 理论的单参数形变直接导出 Morse 不等式与 Morse–Smale 边界算子：

> [!IMPORTANT] 定理 17.23（Witten 形变、半经典局部化与瞬子隧穿）
> 设 $f\colon M^n\to{\mathbb{R}}$ 为闭定向 Riemann 流形 $(M,g)$ 上的 Morse 函数。对任意实参数 $t\ge 0$，定义**Witten 形变外微分**、其 $L^2$ 形式伴随与**Witten Laplacian** 为
>
> $$
> \mathrm{d}_t \coloneqq e^{-tf}\mathrm{d} e^{tf} = \mathrm{d} + t\,\mathrm{d} f\wedge,\quad
>   \mathrm{d}_t^* = e^{tf}\mathrm{d}^* e^{-tf} = \mathrm{d}^* + t\,\iota_{\operatorname{grad} f}, \tag{17.16}
> $$
>
> 以及 $\Delta_t \coloneqq \mathrm{d}_t\mathrm{d}_t^* + \mathrm{d}_t^*\mathrm{d}_t$。则：
>
> 1. 在局部标准正交标架 $\{e_i\}$ 及对偶余标架 $\{e^i\}$ 下，成立 Bochner–Witten 恒等式
>
> $$
> \Delta_t = \Delta + t^2|\mathrm{d} f|^2
>       + t\sum_{i,j=1}^n \operatorname{Hess}(f)(e_i,e_j)\bigl[e^i\wedge,\,\iota_{e_j}\bigr], \tag{17.17}
> $$
>
>   且对一切 $t\ge 0$ 有 $\dim\ker(\Delta_t|_{\Omega^k}) = b_k(M)$。
> 2. 当 $t\to+\infty$ 时，势能项 $t^2|\mathrm{d} f|^2$ 将低能特征形式局部化至临界点集 $\operatorname{Crit}(f)$ 附近：存在常数 $c_0,C_0>0$ 与 $t_0>0$，使对 $t>t_0$，特征值落入 $[0, e^{-c_0 t}]$ 的小特征空间 $\Omega^k_{\mathrm{small}}(t)$ 维数精确等于 $c_k(f)$（其余特征值均 $\ge C_0 t$），从而 $(\Omega^\bullet_{\mathrm{small}}(t),\mathrm{d}_t)$ 构成有限维上链复形，直接重证全部强、弱 Morse 不等式；进一步，在 Morse–Smale 条件下，$\mathrm{d}_t$ 在小特征基底上的指数衰减矩阵元由沿负梯度流线的半经典瞬子隧穿（权重 $e^{-t(f(p)-f(q))}$）主导，渐近还原对偶的 Morse–Smale 上链复形。

**(1) 与半经典谐振子谱的计算要点.** 因乘以光滑正函数 $e^{-tf}$ 给出链复形同构 $(\Omega^\bullet(M),\mathrm{d})\xrightarrow{\sim}(\Omega^\bullet(M),\mathrm{d}_t)$，由椭圆 Hodge 理论 $\ker(\Delta_t|_{\Omega^k})\cong H^k(\Omega^\bullet,\mathrm{d}_t)\cong H^k_{\mathrm{dR}}(M)$，故 $\dim\ker\Delta_t|_{\Omega^k}=b_k(M)$ 与 $t$ 无关。直接展开 $\Delta_t = (\mathrm{d}+t\,\mathrm{d} f\wedge)(\mathrm{d}^*+t\,\iota_{\operatorname{grad} f}) + (\mathrm{d}^*+t\,\iota_{\operatorname{grad} f})(\mathrm{d}+t\,\mathrm{d} f\wedge)$，利用反交换关系 $(\mathrm{d} f\wedge)\iota_{\operatorname{grad} f}+\iota_{\operatorname{grad} f}(\mathrm{d} f\wedge)=|\mathrm{d} f|^2$ 与 Cartan 公式计算一阶交叉项即得 (17.17)。

当 $t\to+\infty$ 时，远离 $\operatorname{Crit}(f)$ 处 $|\mathrm{d} f|^2\ge\delta>0$ 使算子能量以 $O(t^2)$ 增长。在指标为 $\lambda$ 的临界点 $p$ 附近取 Morse 坐标（并设度规在 $p$ 附近欧氏化）使 $f(y)=f(p)+\sum_{i=1}^n \varepsilon_i (y^i)^2$（前 $\lambda$ 个 $\varepsilon_i=-1$，后 $n-\lambda$ 个 $\varepsilon_i=+1$），此时 $\operatorname{Hess}(f)=\mathrm{diag}(2\varepsilon_1,\dots,2\varepsilon_n)$，注意到在 $e^I$ 上 $[e^i\wedge,\iota_{e_i}] = e^i\wedge\iota_{e_i}-\iota_{e_i}e^i\wedge$ 取值 $+1$（若 $i\in I$）或 $-1$（若 $i\notin I$），故 (17.17) 在局部退化为 $n$ 维超对称谐振子算子

$$
H_t = \sum_{i=1}^n \Bigl(-\partial_i^2 + 4t^2(y^i)^2 + 2t\,\varepsilon_i\bigl[e^i\wedge,\iota_{e_i}\bigr]\Bigr).
$$

一维谐振子 $-\partial_i^2 + 4t^2(y^i)^2$ 的特征值为 $2t(2m_i+1)$（$m_i\in{\mathbb{Z}}_{\ge 0}$），叠加自旋项 $\pm 2t$ 后总特征值为 $2t\sum_{i=1}^n(2m_i + 1 \pm 1)\ge 0$。零特征值当且仅当所有 $m_i=0$ 且每个 $i$ 均取负号（即 $i\in I \iff \varepsilon_i=-1$）时唯一取到——恰对应唯一的 $\lambda$-形式高斯基态 $\psi_p = e^{-t|y|^2}\mathrm{d} y^1\wedge\cdots\wedge\mathrm{d} y^\lambda$。这一模型中所有激发态能量均 $\ge 4t$。把各高斯基态截断在互不相交的坐标球中，Rayleigh 商指数小；在其正交补上，用单位分解局部化，谐振子谱隙与球外的势能下界控制住有界的截断误差，得到 $C_0t$ 的下界。一般度规下可用极小极大原理比较：$\Delta_t$ 的正谱由相邻两级 $\mathrm{d}_t$ 的非零奇异值平方组成，而商空间模去 $\ker\mathrm{d}_t$ 前后的两套 $L^2$ 范数都一致等价，谱界只差与 $t$ 无关的常数因子。由此得到 $\dim\Omega^k_{\mathrm{small}}(t)=c_k(f)$；又 $\mathrm{d}_t$ 与 $\Delta_t$ 交换，故小特征空间组成有限维复形。 $\blacksquare$

> **注 17.24（奇异分层空间上的相交同调与反常层桥梁）**：
Poincaré 对偶也适用于拓扑流形，但在带奇点的代数簇或 $n$ 维分层伪流形 $X$（如奇异射影超曲面、圆锥空间）上，普通奇异同调与上同调一般不再满足 Poincaré 对偶与硬 Lefschetz 定理。Goresky 与 MacPherson 引入**反常度**（perversity）函数 $\bar p\colon{\mathbb{Z}}_{\ge 2}\to{\mathbb{Z}}_{\ge 0}$ 满足 $\bar p(2)=0$ 与 $\bar p(c)\le \bar p(c+1)\le \bar p(c)+1$，在与分层相容的三角剖分下，将分片线性链复形限制为**容许链**构成的子复形：一条 $k$-链 $\xi$ 称为 $\bar p$-容许的，当且仅当 $\xi$ 本身及其边界 $\partial\xi$ 对每个余维 $c\ge 2$ 的奇异层 $S_{n-c}$ 同时满足维数截断

$$
\dim\bigl(|\xi|\cap S_{n-c}\bigr) \le k - c + \bar p(c),
  \qquad
  \dim\bigl(|\partial\xi|\cap S_{n-c}\bigr) \le (k-1) - c + \bar p(c),
$$

由此保证边缘算子 $\partial$ 保持容许性并定义**相交同调**（intersection homology）$IH^{\bar p}_k(X;{\mathbb{Q}})$。对紧致定向无边分层伪流形，满足 $\bar p+\bar q=\bar t$（$\bar t(c)=c-2$）的互补反常度给出广义 Poincaré 对偶 $IH^{\bar p}_k(X;{\mathbb{Q}})\cong IH^{\bar q}_{n-k}(X;{\mathbb{Q}})^\vee$。对复代数簇 $X$，在可构层导出范畴 $D^b_c(X)$（参见卷一第 17 章与卷四第 12 章）中，由中反常 $t$-结构切出的阿贝尔子范畴构成**反常层范畴**（perverse sheaves）$\mathrm{Perv}(X)$。$\mathrm{Perv}(X)$ 的全部单对象正是由 $X$ 中任意光滑不可约局部闭子簇 $Z\subseteq X$ 及其上任意不可约局部系统 $\mathcal{L}$ 决定的相交上同调复形 $\mathrm{IC}(\overline{Z},\mathcal{L})$；特别地，当 $X$ 不可约时，常系数中反常度相交上同调对应的 $\mathrm{IC}_X = \mathrm{IC}(X,{\mathbb{Q}})$ 是支撑于全空间的典型单对象。借助 Beilinson–Bernstein–Deligne–Gabber 分解定理与纯 Hodge 模理论，奇异复射影簇的常系数相交上同调同样具有纯 Hodge 结构并满足硬 Lefschetz 定理。

> [!NOTE] 从 Hodge 与 Morse 到 Morse–Smale 复形、Floer 同调与 Witten 形变
> Hodge 理论与 Morse 理论看似分别来自分析与拓扑两个方向，但在以下两方面密切贯通：
>
> 1. **Morse–Smale 链复形与无穷维推广**：选取度规 $g$ 使任意临界点 $p,q$ 的不稳定流形 $W^u(p)$（$-\operatorname{grad} f$ 离开 $p$ 的流线簇）与稳定流形 $W^s(q)$（流入 $q$ 的流线簇）横截相交（$W^u(p)\pitchfork W^s(q)$，称为 Morse–Smale 条件）。记 $C_k^{\mathrm{Morse}}(f)\coloneqq\bigoplus_{\lambda(p)=k}{\mathbb{Z}}\cdot p$，当 $\lambda(p)-\lambda(q)=1$ 时统计带定向符号的负梯度流线数 $n(p,q)$，定义边缘算子 $\partial p \coloneqq \sum_{\lambda(q)=k-1} n(p,q)\,q$。可证 $\partial^2=0$（来自模去时间平移后的一维流线模空间的紧化边界），且其同调 $H_*(C_\bullet^{\mathrm{Morse}}(f),\partial)\cong H_*(M;{\mathbb{Z}})$。第 12 章的 $h$-配边定理正是通过抵消相邻指标临界点间的唯一梯度流线得以实现；而第 8 章的辛 Floer 同调，则将此框架推广至自由环路空间上的辛作用量泛函。
> 2. **Witten 超对称形变**：对参数 $t>0$ 构造共轭外微分 $\mathrm{d}_t \coloneqq e^{-tf}\mathrm{d} e^{tf} = \mathrm{d} + t\,\mathrm{d} f\wedge$ 及其形变 Hodge–Laplacian $\Delta_t = \mathrm{d}_t\mathrm{d}_t^* + \mathrm{d}_t^*\mathrm{d}_t = \Delta + t^2|\mathrm{d} f|^2 + t(\mathcal{L}_{\operatorname{grad} f} + \mathcal{L}_{\operatorname{grad} f}^*)$。其核维数 $\dim\ker\Delta_t|_{\Omega^k} = b_k(M)$ 恒定不变；当 $t\to+\infty$ 时，势能项 $t^2|\mathrm{d} f|^2$ 将低能本征态局部化到 $\operatorname{Crit}(f)$ 附近，每个指标为 $k$ 的临界点恰好给出一个近似零模（量子谐振子基态），高阶量子隧穿（瞬子）矩阵元恰好重现 Morse–Smale 边界算子 $\partial$——Hodge 理论的椭圆分析与 Morse 理论的临界点拓扑由此贯通。

## 17.4 数值实验：环面与球面 Morse 指标及离散 Hodge 分解

——

#### Morse 临界点搜寻、子水平集拓扑变迁与 $S^1$ 离散 Hodge 分解

为直立（$\alpha=\pi/2$）与倾斜（$\alpha=\pi/3$）嵌入 ${\mathbb{R}}^3$ 的环面 $T^2$（主半径 $R=2.0$，管半径 $r=0.8$）构造高度函数

$$
h_\alpha(\theta,\phi)
  = (R + r\cos\phi)\sin\theta\sin\alpha + r\sin\phi\cos\alpha,
$$

用多初值 Newton 法（`scipy.optimize.root`）搜寻全部临界点，并由 Hessian 矩阵的特征值符号读出 Morse 指标分布 $(c_0,c_1,c_2)$，同时在 $40\times 40$ 周期网格上计算子水平集 $M^a=\{h_\alpha\le a\}$ 的连通分支数 $b_0(M^a)$ 与网格 Euler 示性数 $\chi(M^a)=V-E+F$；类似地在球极投影图卡中检验 $S^2$ 的高度函数。随后在 $M=64$ 离散周期网格 $S^1$ 上用最小二乘求解离散 Hodge 正交分解 $\omega = h + \mathrm{d} f$（$1$-形式）。

——

```python
import numpy as np
from scipy.optimize import root
from scipy.sparse import lil_matrix
from scipy.sparse.csgraph import connected_components

R, r = 2.0, 0.8
def torus_ops(alpha):
    sa, ca = np.sin(alpha), np.cos(alpha)
    def h(u):
        t, p = u
        return (R + r*np.cos(p))*np.sin(t)*sa + r*np.sin(p)*ca
    def g(u):
        t, p = u
        g1 = (R + r*np.cos(p))*np.cos(t)*sa
        g2 = -r*np.sin(p)*np.sin(t)*sa + r*np.cos(p)*ca
        return np.array([g1, g2])
    def H(u):
        t, p = u
        h11 = -(R + r*np.cos(p))*np.sin(t)*sa
        h12 = -r*np.sin(p)*np.cos(t)*sa
        h22 = -r*np.cos(p)*np.sin(t)*sa - r*np.sin(p)*ca
        return np.array([[h11, h12], [h12, h22]])
    return h, g, H

# 搜寻直立与倾斜环面上的全部 Morse 临界点
for name, alpha in [('upright', np.pi/2), ('tilted', np.pi/3)]:
    h, g, H = torus_ops(alpha)
    crits = []
    for t0 in np.linspace(0.2, 6.0, 8):
        for p0 in np.linspace(0.2, 6.0, 8):
            sol = root(g, [t0, p0], jac=H)
            if sol.success and np.linalg.norm(g(sol.x)) < 1e-12:
                q = np.mod(sol.x, 2*np.pi)
                d = [np.linalg.norm(np.minimum(
                    np.abs(q-c), 2*np.pi-np.abs(q-c)))
                    for c in crits]
                if all(v > 1e-5 for v in d):
                    crits.append(q)
    crits.sort(key=h)
    cnt = [0, 0, 0]
    for q in crits:
        ev = np.linalg.eigvalsh(H(q))
        idx = int(np.sum(ev < 0))
        cnt[idx] += 1
        print(f'T2({name}) h={h(q):+.4f} idx={idx}')
    chi = cnt[0] - cnt[1] + cnt[2]
    print(f'T2({name}) c={tuple(cnt)} chi={chi}')

# 追踪倾斜环面子水平集连通分支数与 Euler 示性数
h, g, H = torus_ops(np.pi/3)
N = 40
gs = np.linspace(0, 2*np.pi, N, endpoint=False)
Hg = np.array([[h((t, p)) for p in gs] for t in gs])
for a in [-3.0, -1.73, 0.0, 1.73, 3.0]:
    mk = Hg <= a
    nV, nE, nF = int(mk.sum()), 0, 0
    adj = lil_matrix((N*N, N*N), dtype=int)
    for i in range(N):
        for j in range(N):
            if not mk[i, j]: continue
            u, i1, j1 = i*N+j, (i+1)%N, (j+1)%N
            if mk[i1, j]:
                adj[u, i1*N+j] = adj[i1*N+j, u] = 1; nE += 1
            if mk[i, j1]:
                adj[u, i*N+j1] = adj[i*N+j1, u] = 1; nE += 1
            if mk[i1, j] and mk[i, j1] and mk[i1, j1]:
                nF += 1
    nc, _ = connected_components(adj.tocsr(), directed=False)
    b0 = 0 if nV == 0 else nc - (N*N - nV)
    print(f'a={a:+.2f}: b0={b0}, chi(Ma)={nV-nE+nF:+d}')

# 球面在南北极球极投影图卡下的高度函数临界点
cnt_s2 = [0, 0, 0]
for sgn in (+1.0, -1.0):
    def gs2(u):
        d = 1.0 + u[0]**2 + u[1]**2
        return -4.0*sgn*u / (d*d)
    u = root(gs2, [0.3, -0.2]).x
    d = 1.0 + u[0]**2 + u[1]**2
    Hs2 = -4.0*sgn*(np.eye(2)*d - 4*np.outer(u, u)) / d**3
    cnt_s2[int(np.sum(np.linalg.eigvalsh(Hs2) < 0))] += 1
c0, c1, c2 = cnt_s2
print(f'S2 c={(c0, c1, c2)} chi={c0-c1+c2}')

# 圆周周期网格上的离散 Hodge 正交分解
M = 64
x = np.linspace(0, 2*np.pi, M, endpoint=False)
D = np.zeros((M, M))
for i in range(M):
    D[i, (i+1)%M], D[i, i] = 1.0, -1.0
w = 1.5 + np.sin(x) + 0.7*np.cos(3*x)
f, _, _, _ = np.linalg.lstsq(D, w, rcond=None)
df = D @ f
h1 = w - df
print(f'S1 1-form: h={h1.mean():.4f}, std={h1.std():.2e}')
print(f'S1 <h,df>={np.dot(h1,df):.2e}, '
      f'err={np.linalg.norm(w-h1-df):.2e}')
```

实测运行结果如下：

- **环面与球面 Morse 指标**：直立环面（$\alpha=\pi/2$）的 $4$ 个临界值精确为 $-2.8000, -1.2000, +1.2000, +2.8000$，倾斜环面（$\alpha=\pi/3$）为 $-2.5321, -0.9321, +0.9321, +2.5321$，指标分布均为 $(c_0,c_1,c_2)=(1,2,1)$，满足 $\chi(T^2)=1-2+1=0$ 以及全部强 Morse 不等式（$1\ge 1, 2-1\ge 2-1, 1-2+1=0$）；球面 $S^2$ 测得 $(c_0,c_1,c_2)=(1,0,1)$，$\chi(S^2)=1-0+1=2$。
- **子水平集句柄跃迁**：对倾斜环面，当 $a$ 依次取 $-3.00, -1.73, 0.00, +1.73, +3.00$ 跨越四个临界值时，测得 $(b_0,\chi(M^a))$ 依次为 $(0,0)\to(1,+1)\to(1,0)\to(1,-1)\to(1,0)$：跨越指标 $0$ 临界点产生 $0$-句柄使 $b_0$ 与 $\chi$ 同时增 $1$；跨越两个指标 $1$ 鞍点依次附着 $1$-句柄使 $\chi$ 每次减 $1$（由圆盘变圆柱再变穿孔环面）；最后跨越指标 $2$ 极大点封上 $2$-句柄使 $\chi$ 增 $1$ 回归 $0$。
- **$S^1$ 离散 Hodge 分解**：周期 $1$-形式 $w = 1.5 + \sin x + 0.7\cos(3x)$ 的调和分量精确恢复为常向量 $h_1\equiv 1.5000$（标准差 $5.17\times 10^{-15}$），且正交内积 $\langle h_1,\mathrm{d} f\rangle = 4.46\times 10^{-14}$、重构残差 $\|w-h_1-\mathrm{d} f\| = 2.22\times 10^{-16}$。注意到 $S^1$ 上 $\Omega^2=0$ 故 $1$-形式分解中 $\mathrm{d}^*\beta\equiv 0$；而在习题 17.6 的二维环面 $T^2$ 网格上，三项 $\omega = h + \mathrm{d} f + \mathrm{d}^*\beta$ 将同时非零。

## 本章习题

1. **17.1** **[基础]**  设 $(M,g)$ 为定向 $n$ 维 Riemann 流形。
  (1) 在 $n=3$ 的标准正交余标架 $\{e^1,e^2,e^3\}$ 下，写出 $*\colon\Omega^k\to\Omega^{3-k}$ 的全部作用，并验证对 $1$-形式 $\alpha$（对应向量场 $X=\alpha^\sharp$）有 $\mathrm{d}^*\alpha = -\operatorname{div}(X)$，对光滑函数 $f$ 有 $\Delta f = -\operatorname{div}(\operatorname{grad} f)$。
  (2) 证明在连通闭定向 Riemann 流形上，调和 $0$-形式恰为常数函数，从而 $b_0(M)=b_n(M)=1$。
2. **17.2** **[基础]**  考虑环面 $T^2 = ({\mathbb{R}}/2\pi{\mathbb{Z}})\times({\mathbb{R}}/2\pi{\mathbb{Z}})$ 上的光滑函数 $f(\theta,\phi)=\cos\theta + \cos\phi$。求出 $f$ 的全部临界点、Hessian 矩阵与 Morse 指标，判断 $f$ 是否为 Morse 函数，并逐项验证强、弱 Morse 不等式及 Euler 示性数等式。
3. **17.3** **[进阶]**  （最小能量调和代表元）设 $(M,g)$ 为闭定向 Riemann 流形。证明：
  (1) 若 $\alpha\in\Omega^k(M)$ 闭，则其 Hodge 分解退化为 $\alpha = H\alpha + \mathrm{d}\mu$；若 $\alpha$ 余闭，则退化为 $\alpha = H\alpha + \mathrm{d}^*\nu$。
  (2) 在固定 de Rham 上同调类 $[\alpha]\in H^k_{\mathrm{dR}}(M)$ 内，唯一调和代表元 $H\alpha$ 是 $L^2$-能量泛函 $E(\omega)\coloneqq\int_M |\omega|^2\,\mathrm{d}\operatorname{Vol}$ 的严格唯一全局极小值点。
4. **17.4** **[进阶]**  （空隙条件与完美 Morse 函数）设 $f\colon M\to{\mathbb{R}}$ 是闭流形上的 Morse 函数，且满足**空隙条件**（lacunary condition）：对任意临界点 $p,q\in\operatorname{Crit}(f)$，均有 $|\lambda(p)-\lambda(q)|\neq 1$。利用过滤子流形偶 $(M_i,M_{i-1})$ 的同调长正合列，通过归纳法证明：对任意系数域 $\mathbb{F}$，每个连接同态 $\partial\colon H_k(M_i,M_{i-1};\mathbb{F})\to H_{k-1}(M_{i-1};\mathbb{F})$ 均为零，从而 $f$ 是 $\mathbb{F}$-完美 Morse 函数。
5. **17.5** **[挑战]**  （${\mathbb{RP}}^n$ 上的 Morse 函数与系数域依赖性）取实数 $\lambda_0 < \lambda_1 < \cdots < \lambda_n$，在实射影空间 ${\mathbb{RP}}^n$ 上定义光滑函数
  
$$
f([x_0:\cdots:x_n]) \coloneqq \frac{\sum_{j=0}^n \lambda_j x_j^2}{\sum_{j=0}^n x_j^2}.
$$

  (1) 求出 $f$ 的全部临界点及其 Morse 指标，证明 $f$ 是 Morse 函数且 $P_f(t)=1+t+t^2+\cdots+t^n$。
  (2) 对比 $\mathbb{F}_2$ 与 ${\mathbb{Q}}$ 系数下 ${\mathbb{RP}}^n$ 的 Poincaré 多项式，验证 $f$ 在 $\mathbb{F}_2$ 上完美、在 ${\mathbb{Q}}$ 上（当 $n\ge 2$ 时）不完美，并显式写出满足 $P_f(t)-P_{{\mathbb{RP}}^n,{\mathbb{Q}}}(t)=(1+t)Q(t)$ 的多项式 $Q(t)$。
6. **17.6** **[编程]**  （$T^2$ 上完整三项离散 Hodge 分解）在 $K\times K$（取 $K=12$）周期方格剖分的二维环面 $T^2$ 上，编写纯 `numpy` 程序构造胞腔上边缘矩阵 $D_0\colon C^0\to C^1$ 与 $D_1\colon C^1\to C^2$。验证 $D_1 D_0=0$；计算离散 $1$-形式 Hodge–Laplacian $L_1 = D_0 D_0^\top + D_1^\top D_1$ 的特征值以确认 $\dim\ker L_1 = 2 = b_1(T^2)$；对随机 $1$-形式 $\omega\in{\mathbb{R}}^{2K^2}$ 求解完整三项正交分解 $\omega = h + D_0 f + D_1^\top\beta$，并数值检验 $\|L_1 h\|$、三项两两内积及勾股能量恒等式 $\|\omega\|^2 = \|h\|^2 + \|D_0 f\|^2 + \|D_1^\top\beta\|^2$。
