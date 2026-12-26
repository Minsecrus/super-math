# 第 12 章 广义上同调、Steenrod 运算、$K$-理论与配边理论

> [!TIP] 超越杯积与维数公理：稳定不变量、丛的周期律与流形配边
> 第 10–11 章建立的奇异上同调与杯积在一般空间上功能完备，但在悬置操作下会退化——任何悬置空间 $\Sigma X$ 上正维杯积恒为零。以实射影空间 ${\mathbb{RP}}^n$ 为例，虽然其上同调环 $H^*({\mathbb{RP}}^n;{\mathbb{Z}}/2)\cong\mathbb{F}_2[\alpha]/(\alpha^{n+1})$ 具有非平凡乘法，悬置后杯积全部消失，但一族与悬置交换的**Steenrod 平方** $\operatorname{Sq}^i$ 仍保持各次幂 $\alpha^m$ 之间的联系。更进一步，放弃 Eilenberg–Steenrod 维数公理后，便得到两类几何背景丰富的**广义上同调与同调理论**：在球面 $S^2\cong{\mathbb{CP}}^1$ 上，重言复线丛 $H$ 在复向量丛 Grothendieck 群 $K(S^2)$ 中满足 $(H-1)^2=0$，它的约化类 $H-1$ 给出 Bott 周期同构。借助这一同构和 Adams 运算，可证明有限维实除法代数的维数只能是 $1,2,4,8$；而在流形几何侧，以闭流形为闭链、以带边流形为边缘关系的配边理论中，$S^n=\partial D^{n+1}$ 与 $T^2=\partial(D^2\times S^1)$ 皆为零配边，唯有 ${\mathbb{RP}}^2$ 因奇数 Euler 示性数无法成为任何紧 $3$-流形边界而生成 $\Omega_2^{\mathrm{O}}\cong{\mathbb{Z}}/2$。本章系统贯通 Steenrod 运算、稳定同伦与谱、拓扑 $K$-理论及 Thom 配边与高维手术理论。

## 12.1 上同调运算：Steenrod 平方、Steenrod 代数与 Adams 谱序列掠影

> [!NOTE] 定义 12.1（上同调运算与可表刻画）
> 固定整数 $m,n\ge 0$ 与阿贝尔群 $G,H$。一个类型为 $(m,n;G,H)$ 的**上同调运算**是指一族映射 $\Theta_X:H^m(X;G)\to H^n(X;H)$（不要求为群同态），对一切连续映射 $f:X\to Y$ 满足自然性 $\Theta_X\circ f^*=f^*\circ\Theta_Y$。

> [!IMPORTANT] 命题 12.2（上同调运算的 Yoneda 分类）
> 类型为 $(m,n;G,H)$ 的全体上同调运算集合与群 $H^n(K(G,m);H)\cong[K(G,m),K(H,n)]$ 之间存在自然双射：
>
> $$
> \Theta\longmapsto\Theta(\iota_m)\in H^n(K(G,m);H),
> $$
>
> 其中 $\iota_m\in H^m(K(G,m);G)$ 为第 11.2 节可表性定理中的基本类（本质即卷一第 4 章米田引理在同伦范畴中的特化）。

**证明.** 通过 CW 逼近只需在 CW 复形上检验。由可表性，$x\in H^m(X;G)$ 对应唯一同伦类 $\varphi:X\to K(G,m)$ 使 $\varphi^*(\iota_m)=x$。自然性迫使 $\Theta_X(x)=\Theta_X(\varphi^*\iota_m)=\varphi^*\bigl(\Theta_{K(G,m)}(\iota_m)\bigr)$，故 $\Theta\mapsto\Theta(\iota_m)$ 单射。反之，任取 $\alpha\in H^n(K(G,m);H)$，其对应同伦类 $\theta:K(G,m)\to K(H,n)$；令 $\Theta_X([\varphi])=[\theta\circ\varphi]$，映射复合结合律自动保证自然性，且 $\Theta(\iota_m)=\theta^*(\iota_n)=\alpha$，证得满射。 $\blacksquare$

若一族上同调运算 $\Theta_n:H^n(-;G)\to H^{n+i}(-;H)$ 对一切 $n$ 与约化悬置同构 $\sigma:\tilde H^n(X;G)\xrightarrow{\sim}\tilde H^{n+1}(\Sigma X;G)$ 交换，则称其为**稳定上同调运算**（此时必自动为群同态）。在模 $2$ 系数下，这类运算的核心是 Steenrod 平方。

> [!IMPORTANT] 定理 12.3（Steenrod 平方公理与 Adem 关系）
> 存在唯一一族群同态 $\operatorname{Sq}^i:H^n(X;{\mathbb{Z}}/2)\to H^{n+i}(X;{\mathbb{Z}}/2)$（$i\ge 0$），满足下列六条公理（记 $|x|=n$）：
>
> 1. **自然性**：对任意连续映射 $f:X\to Y$，$\operatorname{Sq}^i(f^*x)=f^*(\operatorname{Sq}^i x)$。
> 2. **单位与 Bockstein 律**：$\operatorname{Sq}^0=\mathrm{id}$；$\operatorname{Sq}^1$ 恰为短正合系数列 $0\to{\mathbb{Z}}/2\to{\mathbb{Z}}/4\to{\mathbb{Z}}/2\to 0$ 诱导的 Bockstein 同态 $\beta$。
> 3. **平方与维数律**：$\operatorname{Sq}^n(x)=x^2$（若 $|x|=n$），且当 $i>n$ 时 $\operatorname{Sq}^i(x)=0$。
> 4. **稳定悬置交换性**：$\operatorname{Sq}^i(\sigma x)=\sigma(\operatorname{Sq}^i x)$。
> 5. **Cartan 公式**：$\operatorname{Sq}^k(x\smile y)=\sum_{i+j=k}\operatorname{Sq}^i(x)\smile\operatorname{Sq}^j(y)$。由此**总 Steenrod 平方** $\operatorname{Sq}=\sum_{i\ge 0}\operatorname{Sq}^i$ 是环自同态：$\operatorname{Sq}(x\smile y)=\operatorname{Sq}(x)\smile\operatorname{Sq}(y)$。
> 6. **Adem 关系**：对一切整数 $0<a<2b$，有
>
> $$
> \operatorname{Sq}^a\operatorname{Sq}^b=\sum_{j=0}^{\lfloor a/2\rfloor}\binom{b-j-1}{a-2j}_{\!2}\operatorname{Sq}^{a+b-j}\operatorname{Sq}^j, \tag{12.1}
> $$
>
>   其中 $\binom{m}{k}_2\in\mathbb{F}_2$ 为二项式系数模 $2$（约定 $\binom{m}{0}_2=1$；若 $k<0$ 或 $0\le m<k$ 则为 $0$）。

特别地，式 (12.1) 给出几条最常用的低阶恒等式：

$$
\begin{aligned}
\operatorname{Sq}^1\operatorname{Sq}^1 &= 0, & \operatorname{Sq}^1\operatorname{Sq}^{2k} &= \operatorname{Sq}^{2k+1},\\
  \operatorname{Sq}^2\operatorname{Sq}^2 &= \operatorname{Sq}^3\operatorname{Sq}^1, & \operatorname{Sq}^2\operatorname{Sq}^3 &= \operatorname{Sq}^5+\operatorname{Sq}^4\operatorname{Sq}^1.
\end{aligned}
$$

> [!IMPORTANT] 命题 12.4（$\operatorname{Sq}^i$ 在 $H^*({\mathbb{RP}}^\infty;{\mathbb{Z}}/2)$ 上的作用）
> 设 $\alpha\in H^1({\mathbb{RP}}^\infty;{\mathbb{Z}}/2)$ 为生成元（故 $H^*({\mathbb{RP}}^\infty;{\mathbb{Z}}/2)\cong\mathbb{F}_2[\alpha]$）。则对一切 $m\ge 0$ 与 $i\ge 0$，
>
> $$
> \operatorname{Sq}^i(\alpha^m)=\binom{m}{i}_{\!2}\alpha^{m+i}. \tag{12.2}
> $$

**证明.** 因 $|\alpha|=1$，公理 (2)–(3) 给出 $\operatorname{Sq}^0(\alpha)=\alpha$、$\operatorname{Sq}^1(\alpha)=\alpha^2$ 且 $\operatorname{Sq}^i(\alpha)=0$（$i\ge 2$），即 $\operatorname{Sq}(\alpha)=\alpha+\alpha^2=\alpha(1+\alpha)$。由 Cartan 公式 (5)，总平方 $\operatorname{Sq}$ 为环同态，故

$$
\operatorname{Sq}(\alpha^m)=\operatorname{Sq}(\alpha)^m=\alpha^m(1+\alpha)^m=\sum_{i=0}^m\binom{m}{i}_{\!2}\alpha^{m+i}.
$$

比较 $m+i$ 次齐次分量立得式 (12.2)。 $\blacksquare$

由 **Lucas 定理**，将 $m=\sum m_r 2^r,i=\sum i_r 2^r$ 写成二进制，则 $\binom{m}{i}_2=\prod_r\binom{m_r}{i_r}_2$，非零当且仅当 $i$ 的二进制位全包含于 $m$ 中。由此 $\operatorname{Sq}(\alpha^{2^r})=\alpha^{2^r}+\alpha^{2^{r+1}}$，而 $\operatorname{Sq}(\alpha^{2^r-1})=\sum_{j=0}^{2^r-1}\alpha^{2^r-1+j}$。这两族运算把 $\alpha$ 的全体幂次连成一个不可约连通块：即便对 ${\mathbb{RP}}^\infty$ 任意次悬置 $\Sigma^k{\mathbb{RP}}^\infty$（杯积全为零），由于 $\operatorname{Sq}^i$ 与悬置交换，仍立得 $\Sigma^k{\mathbb{RP}}^\infty$ 不可非平凡分解为楔和 $X\vee Y$。

对连续映射 $f:S^{2n-1}\to S^n$（$n\ge 2$），形成映射锥 $C_f=S^n\cup_f e^{2n}$。其约化模 $2$ 上同调仅在 $n$ 与 $2n$ 维非零，记生成元为 $x\in H^n(C_f;{\mathbb{Z}}/2)$ 与 $y\in H^{2n}(C_f;{\mathbb{Z}}/2)$。定义 $f$ 的**模 $2$ Hopf 不变量** $H_2(f)\in{\mathbb{Z}}/2$ 满足 $x^2=H_2(f)y$（等价于 $\operatorname{Sq}^n(x)=H_2(f)y$）。

> [!IMPORTANT] 定理 12.5（Hopf 不变量 $1$ 映射的 $2$-幂障碍）
> 设 $f:S^{2n-1}\to S^n$ 满足 $H_2(f)=1$。则：
>
> 1. 对一切 $k\ge 0$，迭代悬置 $\Sigma^k f:S^{2n+k-1}\to S^{n+k}$ 皆不可零伦；
> 2. 维数 $n$ 必为 $2$ 的幂，即存在整数 $r\ge 0$ 使 $n=2^r$。

**证明.** (1) 注意 $C_{\Sigma^k f}\simeq\Sigma^k C_f$。由公理 (4)，$\operatorname{Sq}^n(\sigma^k x)=\sigma^k(\operatorname{Sq}^n x)=\sigma^k y\ne 0$。若 $\Sigma^k f$ 零伦，则 $\Sigma^k C_f\simeq S^{n+k}\vee S^{2n+k}$ 存在收缩映射 $r:\Sigma^k C_f\to S^{n+k}$ 使 $r^*(\tilde x)=\sigma^k x$；由自然性 $\sigma^k y=\operatorname{Sq}^n(r^*\tilde x)=r^*(\operatorname{Sq}^n\tilde x)=0$（因 $H^{2n+k}(S^{n+k};{\mathbb{Z}}/2)=0$），矛盾。

(2) 反设 $n$ 不是 $2$ 的幂。取严格小于 $n$ 的最大 $2$ 的幂 $b=2^r$，令 $a=n-2^r$，则 $1\le a<2^r<2b$。考察 Adem 关系 (12.1) 中的首项（$j=0$）系数 $\binom{b-1}{a}_2=\binom{2^r-1}{a}_2$：因为 $2^r-1$ 的二进制表示前 $r$ 位全为 $1$，而 $a<2^r$，由 Lucas 定理必有 $\binom{2^r-1}{a}_2=1$。于是式 (12.1) 化为

$$
\operatorname{Sq}^a\operatorname{Sq}^{2^r}=\operatorname{Sq}^n+\sum_{j=1}^{\lfloor a/2\rfloor}\binom{2^r-j-1}{a-2j}_{\!2}\operatorname{Sq}^{n-j}\operatorname{Sq}^j.
$$

在 $\mathbb{F}_2$ 上移项得

$$
\operatorname{Sq}^n=\operatorname{Sq}^a\operatorname{Sq}^{2^r}+\sum_{j=1}^{\lfloor a/2\rfloor}\binom{2^r-j-1}{a-2j}_{\!2}\operatorname{Sq}^{n-j}\operatorname{Sq}^j. \tag{12.3}
$$

右端每一项都是形如 $\operatorname{Sq}^p\operatorname{Sq}^q$ 的复合且满足 $0<q<n$。将式 (12.3) 作用在 $x\in H^n(C_f;{\mathbb{Z}}/2)$ 上：由于 $C_f$ 的约化上同调仅在 $n$ 与 $2n$ 维非零，每个中间类 $\operatorname{Sq}^q(x)\in H^{n+q}(C_f;{\mathbb{Z}}/2)$ 因 $n<n+q<2n$ 必为零。从而 $\operatorname{Sq}^n(x)=0$，与 $H_2(f)=1$ 矛盾。特别地，尽管 $\operatorname{Sq}^2\operatorname{Sq}^2=\operatorname{Sq}^3\operatorname{Sq}^1$ 不能把 $\operatorname{Sq}^4$ 分解（因 $\binom{1}{2}_2=0$），但所有非 $2$ 幂的 $n$ 都被 Adem 关系直接排除。 $\blacksquare$

全体稳定模 $2$ 上同调运算在复合下构成的非交换分次结合 $\mathbb{F}_2$-代数称为**模 $2$ Steenrod 代数** $\mathcal{A}_2$。式 (12.3) 表明 $\mathcal{A}_2$ 由 $\{\operatorname{Sq}^{2^r}\}_{r\ge 0}$ 生成，且所有允许单项式 $\operatorname{Sq}^I=\operatorname{Sq}^{i_1}\cdots\operatorname{Sq}^{i_k}$（满足 $i_m\ge 2i_{m+1}$ 且 $i_k\ge 1$，空序列对应 $\operatorname{Sq}^0=1$）构成 $\mathcal{A}_2$ 的线性基。对任意空间 $X$，$H^*(X;{\mathbb{Z}}/2)$ 是 $\mathcal{A}_2$-模。利用 $\mathcal{A}_2$ 上的自由分解可构造**Adams 谱序列**：

$$
E_2^{s,t}=\operatorname{Ext}_{\mathcal{A}_2}^{s,t}({\mathbb{Z}}/2,{\mathbb{Z}}/2)\Longrightarrow {}_2\pi_{t-s}^S,
$$

其中 ${}_2\pi_m^S$ 为球面第 $m$ 稳定同伦群的 $2$-进完备化。在 $s=1$ 滤过线上，$\operatorname{Ext}_{\mathcal{A}_2}^{1,2^r}({\mathbb{Z}}/2,{\mathbb{Z}}/2)={\mathbb{Z}}/2\cdot h_r$ 恰好对应不可分解元 $\operatorname{Sq}^{2^r}$；而 $d_2(h_r)=h_0 h_{r-1}^2\ne 0$（$r\ge 4$）正是二次上同调运算排除 $n=2^r\ge 16$ 的代数机制。下节将用复 $K$-理论中的 Adams 运算给出这条定理的简短完整证明。

## 12.2 稳定同伦论、谱与拓扑 $K$-理论及 Bott 周期性

> [!IMPORTANT] 定理 12.6（Freudenthal 悬置定理与稳定同伦群）
> 设 $X$ 为 $(n-1)$-连通 CW 复形（$n\ge 1$）。则约化悬置同态 $\Sigma:\pi_k(X)\to\pi_{k+1}(\Sigma X)$ 在 $k<2n-1$ 时为同构，在 $k=2n-1$ 时为满射。

证明核心是将 $\Sigma X$ 拆为上下两个可缩锥 $C_+X,C_-X$ 沿 $X$ 粘合：由于 $(C_\pm X,X)$ 是 $n$-连通对，由同伦切除定理，自然复合

$$
\pi_k(X)\xleftarrow[\;\sim\;]{\partial}\pi_{k+1}(C_+X,X)\longrightarrow\pi_{k+1}(\Sigma X,C_-X)\xleftarrow[\;\sim\;]{}\pi_{k+1}(\Sigma X)
$$

中箭头在 $k+1<2n$ 时同构、$k+1=2n$ 时满射。特取 $X=S^n$，对任意固定整数 $m\in{\mathbb{Z}}$，在 $n>\max(m+1,-m)$ 之后悬置序列

$$
\cdots\xrightarrow{\Sigma}\pi_{m+n}(S^n)\xrightarrow{\Sigma}\pi_{m+n+1}(S^{n+1})\xrightarrow{\Sigma}\cdots
$$

全部成为同构，由此定义第 $m$ **球面稳定同伦群**（stable stem）为直极限

$$
\pi_m^S=\varinjlim_{n\to\infty}\pi_{n+m}(S^n).
$$

当 $m<0$ 时，对充分大的 $n$ 有 $0\le n+m<n$ 而 $\pi_{n+m}(S^n)=0$，故全部负维稳定同伦群皆为零。非负低维稳定同伦群为 $\pi_0^S\cong{\mathbb{Z}}$、$\pi_1^S\cong{\mathbb{Z}}/2$（由复 Hopf 映射 $\eta$ 生成）、$\pi_2^S\cong{\mathbb{Z}}/2$（$\eta^2$）、$\pi_3^S\cong{\mathbb{Z}}/24$（由四元数 Hopf 映射 $\nu$ 生成）、$\pi_4^S=\pi_5^S=0$、$\pi_6^S\cong{\mathbb{Z}}/2$、$\pi_7^S\cong{\mathbb{Z}}/240$（由八元数 Hopf 映射 $\sigma$ 生成）。

稳定同伦现象与广义上同调理论共享同一核心载体——**谱**（参见卷一第 18 章稳定 $\infty$-范畴）。

> [!NOTE] 定义 12.7（谱、$\Omega$-谱与 Brown 可表性）
> 1. 一个**预谱** $E=\{E_n,s_n\}_{n\in{\mathbb{Z}}}$ 是一列带基点空间 $E_n$ 及结构映射 $s_n:\Sigma E_n\to E_{n+1}$（伴随为 $\tilde s_n:E_n\to\Omega E_{n+1}$）。若每个 $\tilde s_n$ 都是弱同伦等价，称 $E$ 为**$\Omega$-谱**。谱 $E$ 的第 $k$ 同伦群定义为 $\pi_k(E)=\varinjlim_{n\to\infty}\pi_{k+n}(E_n)$。
> 2. 典型例子：**球面谱** $\mathbb{S}$ 对 $n\ge 0$ 取 $\mathbb{S}_n = S^n$、对 $n<0$ 取单点 $\mathrm{pt}$，其结构映射在 $n\ge 0$ 时为典范同胚 $\Sigma S^n\xrightarrow{\sim} S^{n+1}$、在 $n<0$ 时为常值映射，满足 $\pi_k(\mathbb{S})=\pi_k^S$；对任意阿贝尔群 $G$，**Eilenberg–MacLane 谱** $HG$ 对 $n\ge 1$ 取 $K(G,n)$、对 $n=0$ 取离散群 $G$、对 $n<0$ 取单点 $\mathrm{pt}$，其伴随结构映射皆为弱同伦等价，构成 $\Omega$-谱且满足 $\pi_0(HG)=G$、其余各维同伦群全为零。
> 3. **广义上同调与 Brown 可表性定理**：若序列 $\{\tilde h^n\}_{n\in{\mathbb{Z}}}$ 是带基点 CW 复形范畴上的逆变函子，满足同伦不变性、空间对长正合列、悬置同构 $\tilde h^n(X)\cong\tilde h^{n+1}(\Sigma X)$ 与楔和公理（*放弃*普通上同调的维数公理 $\tilde h^n(S^0)=0,n\ne 0$），则称其为**约化广义上同调理论**。Brown 可表性定理断言：每个约化广义上同调理论都由某个 $\Omega$-谱 $E$ 表出（$E$ 在弱同伦等价意义下唯一，但表示同构一般不是典范唯一的）：
>
> $$
> \tilde h^n(X)\cong [X,E_n]_*\qquad (\forall n\in{\mathbb{Z}}).
> $$

拓扑 $K$-理论是第一个（也是最核心的）非普通广义上同调理论。

> [!NOTE] 定义 12.8（复拓扑 $K$-理论）
> 设 $X$ 为紧 Hausdorff 空间。记 $\operatorname{Vect}_{\mathbb{C}}(X)$ 为 $X$ 上全体复向量丛的同构类在 Whitney 直和 $\oplus$ 下构成的交换幺半群。定义**复 $K$-群** $K(X)=K^0(X)$ 为 $\operatorname{Vect}_{\mathbb{C}}(X)$ 的 Grothendieck 群（形式差 $[E]-[F]$ 模去稳定等价 $E\oplus G\cong F\oplus G$）。因紧空间上每个向量丛 $F$ 存在补丛 $F'$ 使 $F\oplus F'\cong\underline{{\mathbb{C}}}^N$，任意元素皆可写为 $[E]-[\underline{{\mathbb{C}}}^N]$。向量丛张量积 $\otimes$ 赋予 $K(X)$ 交换幺环结构（单位元 $1=[\underline{{\mathbb{C}}}]$）。选定基点 $x_0\in X$，定义**约化 $K$-群**为核
>
> $$
> \widetilde{K}(X)=\operatorname{ker}\bigl(K(X)\to K(\{x_0\})\cong{\mathbb{Z}}\bigr),
> $$
>
> 故 $K(X)\cong\widetilde{K}(X)\oplus{\mathbb{Z}}$。进一步定义负次群 $\widetilde{K}^{-n}(X)=\widetilde{K}(\Sigma^n X)$（$n\ge 0$），且非约化群 $K^{-n}(X)=\widetilde{K}^{-n}(X_+)$（$X_+=X\sqcup\{\mathrm{pt}\}$）。对闭子空间 $A\subseteq X$，Puppe 序列诱导出长正合列 $\cdots\to\widetilde{K}(\Sigma X)\to\widetilde{K}(\Sigma A)\to\widetilde{K}(X/A)\to\widetilde{K}(X)\to\widetilde{K}(A)$。

复 $K$-理论的核心性质在于它不随维数无限延伸，而是以周期 $2$ 精确重复。

> [!IMPORTANT] 定理 12.9（复 Bott 周期性与实 $\mathrm{KO}$-理论 $8$-周期性）
> 设 $H\to S^2={\mathbb{CP}}^1$ 为典范复线丛（其在 $K(S^2)$ 中满足关系 $(H-1)^2=0$）。
>
> 1. **基本乘积定理**：对任意紧 Hausdorff 空间 $X$，外积同态
>
> $$
> \mu:K(X)\otimes_{\mathbb{Z}}{\mathbb{Z}}[H]/((H-1)^2)\xrightarrow{\;\sim\;} K(X\times S^2) \tag{12.4}
> $$
>
>   是环同构。特别地取 $X=\mathrm{pt}$ 得 $K(S^2)\cong{\mathbb{Z}}[H]/((H-1)^2)$，且 $\widetilde{K}(S^2)\cong{\mathbb{Z}}\cdot(H-1)$。
> 2. **复 Bott 周期性**：约化外积 $\beta:\widetilde{K}(X)\xrightarrow{\sim}\widetilde{K}(\Sigma^2 X)=\widetilde{K}^{-2}(X)$，$\beta(a)=(H-1)*a$ 是群同构。由此 $\widetilde{K}(S^{2k})\cong{\mathbb{Z}}$、$\widetilde{K}(S^{2k+1})=0$；将长正合列卷成六项循环正合列，且复 $K$-理论由 $2$-周期 $\Omega$-谱 $\mathrm{KU}$ 表出，满足分类空间弱同伦等价
>
> $$
> \Omega^2\mathrm{BU}\simeq\mathrm{BU}\times{\mathbb{Z}},\qquad \Omega\mathrm{U}\simeq\mathrm{BU}\times{\mathbb{Z}}.
> $$
> 3. **实 $\mathrm{KO}$-理论 $8$-周期性**：用实向量丛构造的实 $K$-理论由 $8$-周期 $\Omega$-谱 $\mathrm{KO}$ 表出，满足 $\Omega^8\mathrm{BO}\simeq\mathrm{BO}\times{\mathbb{Z}}$，其球面系数群 $\widetilde{\mathrm{KO}}(S^k)\cong\pi_k(\mathrm{BO}\times{\mathbb{Z}})$ 仅依赖 $k\bmod 8$：
>
>
>
>
> | $k\bmod 8$ | $0$ | $1$ | $2$ | $3$ | $4$ | $5$ | $6$ | $7$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $\widetilde{\mathrm{KO}}(S^k)$ | ${\mathbb{Z}}$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/2$ | $0$ | ${\mathbb{Z}}$ | $0$ | $0$ | $0$ |

**定理 12.9(1)–(2) 证明主干.** 先证在 $S^2={\mathbb{CP}}^1$ 上 $(H\otimes H)\oplus 1\cong H\oplus H$：用赤道 $S^1\subset S^2$ 上的粘合函数表示，$H=[1,z]$，故 $H^2\oplus 1$ 对应矩阵 $\operatorname{diag}(z^2,1)$，而矩阵乘积

$$
\begin{pmatrix}z & 0\\ 0 & z\end{pmatrix}
  \text{ 与 }
  \begin{pmatrix}z^2 & 0\\ 0 & 1\end{pmatrix}
$$

经 $\mathrm{GL}_2({\mathbb{C}})$ 中道路 $\begin{pmatrix}z & 0\\ 0 & 1\end{pmatrix}\begin{pmatrix}\cos t & -\sin t\\ \sin t & \cos t\end{pmatrix}\begin{pmatrix}1 & 0\\ 0 & z\end{pmatrix}\begin{pmatrix}\cos t & \sin t\\ -\sin t & \cos t\end{pmatrix}$（$t\in[0,\pi/2]$）同伦相连，故 $H^2+1=2H$，即 $(H-1)^2=0$。

对一般 $X$，任取 $X\times S^2$ 上复向量丛，可写为带粘合函数 $f\in\operatorname{Aut}(E\times S^1)$ 的丛 $[E,f]$。通过四步归约证明 $\mu$ 满射与单射：
(i) **Laurent 逼近**：借 Poisson 核一致逼近 $f(x,e^{i\theta})$，沿线性同伦将 $f$ 变为 Laurent 多项式 $\ell(x,z)=z^{-m}q(x,z)$，此时 $[E,\ell]\cong[E,q]\otimes\widehat H^{-m}$；
(ii) **线性化**：对 $n$ 次多项式 $q(x,z)=\sum_{i=0}^n a_i(x)z^i$，构造 $(n+1)\times(n+1)$ 友矩阵形式的线性粘合函数 $L_n q$ 使 $[E,q]\oplus[nE,1]\cong[(n+1)E,L_n q]$；
(iii) **谱投影分裂**：对线性粘合函数 $az+b$，因在 $|z|=1$ 上可逆，沿单位圆围道积分定义投影算子 $P=\frac{1}{2\pi i}\oint_{|z|=1}(az+b)^{-1}a\,\mathrm{d} z$，将 $E$ 直和分解为特征值位于单位圆内外的子丛 $E_+\oplus E_-$，且 $[E,az+b]\cong[E_+,z]\oplus[E_-,1]=E_+*H+E_-*1$，证得 $\mu$ 满射；
(iv) **单射性**：利用分裂与同伦不变性构造左逆同态，证明 $\operatorname{ker}\mu=0$。

对 (2)，由空间对 $(X\times S^2,X\vee S^2)$ 的长正合列分裂 $\widetilde{K}(X\times S^2)\cong\widetilde{K}(X\wedge S^2)\oplus\widetilde{K}(X)\oplus\widetilde{K}(S^2)$，立即从式 (12.4) 读出 $\beta:\widetilde{K}(X)\xrightarrow{\sim}\widetilde{K}(X\wedge S^2)=\widetilde{K}(\Sigma^2 X)$ 为同构。 $\blacksquare$

为完整解决 Hopf 不变量 $1$ 问题与实除法代数的维数问题，需要复 $K$-理论上的环自同态——Adams 运算。

> [!IMPORTANT] 定理 12.10（Adams 运算与 Hopf 不变量 $1$ 定理）
> 1. 对每个整数 $k\ge 0$，存在自然环同态 $\psi^k:K(X)\to K(X)$（$\psi^0$ 取逐点秩，$k\ge1$ 时对向量丛 $E$ 定义为外幂的 Newton 多项式 $\psi^k(E)=s_k(\lambda^1 E,\dots,\lambda^k E)$），满足：
>   (i) 若 $L$ 为复线丛则 $\psi^k(L)=L^k$；
>   (ii) $\psi^k\circ\psi^\ell=\psi^{k\ell}$；
>   (iii) 对任意素数 $p$ 与 $\alpha\in K(X)$，有 $\psi^p(\alpha)\equiv\alpha^p\pmod p$；
>   (iv) 在 $\widetilde{K}(S^{2n})\cong{\mathbb{Z}}$ 上，$\psi^k$ 恰为乘以 $k^n$。
> 2. **Adams 定理**：存在 Hopf 不变量为奇数（特别地 $\pm 1$）的映射 $f:S^{4n-1}\to S^{2n}$ 当且仅当 $n\in\{1,2,4\}$。
> 3. **推论（实除法代数的维数与可平行化球面）**：${\mathbb{R}}^m$ 存在双线性无零因子乘法（实除法代数），以及球面 $S^{m-1}$ 可平行化（$TS^{m-1}$ 平凡）或为 $H$-空间，均*仅在* $m\in\{1,2,4,8\}$ 时成立（对应 ${\mathbb{R}},{\mathbb{C}},{\mathbb{H}},\mathbb{O}$）。

**证明.** (1) 由**分裂原理**（拉回至旗丛 $p:F(E)\to X$ 使 $p^*:K(X)\hookrightarrow K(F(E))$ 单射且 $p^*E\cong L_1\oplus\cdots\oplus L_r$），Newton 多项式恒等式直接给出 $\psi^k(L_1+\cdots+L_r)=L_1^k+\cdots+L_r^k$，由此环同态性、(i)、(ii) 与 (iii)（二项式展开中 $p$ 整除所有交叉项）立得。对 (iv)，当 $n=1$ 时，因 $(H-1)^2=0$，有

$$
\psi^k(H-1)=H^k-1=(1+(H-1))^k-1=k(H-1);
$$

一般 $n$ 由外积自然性 $\psi^k(a*b)=\psi^k(a)*\psi^k(b)$ 与 Bott 周期性归纳即得 $\psi^k=k^n$。

(2) 对 $f:S^{4n-1}\to S^{2n}$，映射锥 $C_f=S^{2n}\cup_f e^{4n}$ 给出短正合列

$$
0\to\widetilde{K}(S^{4n})\longrightarrow\widetilde{K}(C_f)\longrightarrow\widetilde{K}(S^{2n})\to 0.
$$

取 $\alpha\in\widetilde{K}(C_f)$ 为 $\widetilde{K}(S^{4n})\cong{\mathbb{Z}}$ 生成元之像，$\beta\in\widetilde{K}(C_f)$ 映至 $\widetilde{K}(S^{2n})\cong{\mathbb{Z}}$ 生成元。因 $\widetilde{K}(S^{2n})$ 乘法为零，$\beta^2$ 必落入 $\operatorname{im}\widetilde{K}(S^{4n})$，故 $\beta^2=h\alpha$，整数 $h$ 即 $K$-理论 Hopf 不变量。由 Bott 生成元的外积构造，其 Chern 特征是球面顶维整上同调的生成元。选定相容的生成元后，$\operatorname{ch}(\beta)=x+cy$、$\operatorname{ch}(\alpha)=y$，其中 $x,y$ 分别是 $2n,4n$ 维整上同调生成元，$c\in{\mathbb{Q}}$。故 $x^2=\operatorname{ch}(\beta^2)=hy$，即 $h$ 也是通常的 Hopf 不变量。由 (1)(iv) 与自然性，$\psi^k(\alpha)=k^{2n}\alpha$ 且 $\psi^k(\beta)=k^n\beta+\mu_k\alpha$（$\mu_k\in{\mathbb{Z}}$）。计算复合：

$$
\psi^k\psi^\ell(\beta)=\psi^k(\ell^n\beta+\mu_\ell\alpha)=k^n\ell^n\beta+(k^{2n}\mu_\ell+\ell^n\mu_k)\alpha.
$$

由 $\psi^k\psi^\ell=\psi^\ell\psi^k$ 比较 $\alpha$ 系数得

$$
(k^{2n}-k^n)\mu_\ell=(\ell^{2n}-\ell^n)\mu_k. \tag{12.5}
$$

由 (1)(iii)，$\psi^2(\beta)\equiv\beta^2=h\alpha\pmod 2$；结合 $\psi^2(\beta)=2^n\beta+\mu_2\alpha$ 知 $\mu_2\equiv h\pmod 2$，故当 $h$ 为奇数时 $\mu_2$ 必为奇数。在式 (12.5) 中取 $k=2,\ell=3$ 得

$$
2^n(2^n-1)\mu_3=3^n(3^n-1)\mu_2.
$$

因 $3^n$ 与 $\mu_2$ 皆为奇数，迫使 $2^n\mid(3^n-1)$。

下证数论引理：写 $n=2^\ell m$（$m$ 奇），则 $v_2(3^n-1)=1$（$\ell=0$）或 $\ell+2$（$\ell\ge 1$）。对 $\ell$ 归纳：$\ell=0$ 时 $3^m-1\equiv (-1)^m-1\equiv 2\pmod 4$，故 $v_2=1$；$\ell=1$ 时 $3^{2m}-1=(3^m-1)(3^m+1)$，前项 $v_2=1$，后项因 $3^m+1\equiv 4\pmod 8$ 故 $v_2=2$，总 $v_2=3$；若对 $\ell\ge 1$ 成立，则 $3^{2n}-1=(3^n-1)(3^n+1)$ 中 $3^n+1\equiv 2\pmod 4$（因 $n$ 偶），故 $v_2$ 恰增 $1$，归纳完成。由此 $2^n\mid(3^n-1)$ 迫使 $n\le\ell+2$，从而 $2^\ell\le 2^\ell m=n\le\ell+2$，只可能有 $\ell\le 2$ 且 $n\le 4$。逐一检验 $n=1,2,3,4$（$3^3-1=26$ 不被 $8$ 整除），仅剩 $n=1,2,4$。反之，复、四元数、八元数 Hopf 映射 $S^3\to S^2$、$S^7\to S^4$、$S^{15}\to S^8$ 的 Hopf 不变量均为 $\pm 1$，给出充分性。

(3) 若 ${\mathbb{R}}^m$ 是除法代数或 $S^{m-1}$ 可平行化，则 $S^{m-1}$ 为 $H$-空间；当 $m=2k+1\ge 3$ 为奇数时，$S^{2k}$ 不是 $H$-空间（因 $K(S^{2k}\times S^{2k})\cong{\mathbb{Z}}[\alpha,\beta]/(\alpha^2,\beta^2)$，任何具单位元乘法必有 $\mu^*(\gamma)=\alpha+\beta+c\alpha\beta$，平方得 $0=\mu^*(\gamma^2)=2\alpha\beta\ne 0$，矛盾）；当 $m=2n$ 为偶数时，对 $H$-空间乘法 $g:S^{2n-1}\times S^{2n-1}\to S^{2n-1}$ 作 Hopf 构造得映射 $\hat g:S^{4n-1}\to S^{2n}$ 具有 Hopf 不变量 $\pm 1$，由 (2) 立得 $n\in\{1,2,4\}$，即 $m\in\{2,4,8\}$（连同平凡情形 $m=1$）。 $\blacksquare$

为从已知的普通上同调系统地计算任意 CW 复形的广义上同调（特别是 $K(X)$ 与配边群），以及按不同素数与色层拆解稳定同伦范畴，需要以下两项核心工具。

> [!IMPORTANT] 定理 12.11（Atiyah–Hirzebruch 谱序列（AHSS））
> 设 $E^*$ 为由谱 $E$ 表出的广义上同调理论，$X$ 为有限（或有限维）CW 复形。以骨架滤过 $\emptyset=X^{(-1)}\subseteq X^{(0)}\subseteq\cdots\subseteq X^{(d)}=X$ 诱导出长正合列正合偶，便得收敛至 $E^*(X)$ 的 **Atiyah–Hirzebruch 谱序列** $\{E_r^{p,q},\mathrm{d}_r\}_{r\ge 2}$，微分 $\mathrm{d}_r\colon E_r^{p,q}\to E_r^{p+r,q-r+1}$，其 $E_2$ 页由普通上同调给出：
>
> $$
> E_2^{p,q} \cong H^p\bigl(X;\,E^q(\mathrm{pt})\bigr) \Longrightarrow E^{p+q}(X) \tag{12.6}
> $$
>
> （对广义同调理论 $E_*$，相应地有 $E^2_{p,q}\cong H_p(X;E_q(\mathrm{pt}))\Longrightarrow E_{p+q}(X)$）。

当取复 $K$-理论 $E=\mathrm{KU}$ 时，由 Bott 周期性有 $\mathrm{KU}^{2k}(\mathrm{pt})\cong{\mathbb{Z}}$ 与 $\mathrm{KU}^{2k+1}(\mathrm{pt})=0$，故 $E_2$ 页仅在偶数行 $q=2k$ 非零，一切偶次微分 $\mathrm{d}_{2r}$ 自动为零；首个可能非零微分是整系数 Steenrod 运算 $\mathrm{d}_3 = \operatorname{Sq}^3_{{\mathbb{Z}}}\colon H^p(X;{\mathbb{Z}})\to H^{p+3}(X;{\mathbb{Z}})$（它在有理化下消失）。事实上，对任意有限 CW 复形，$E_r\otimes{\mathbb{Q}}$ 上全部高阶微分恒为零，从而 AHSS 立即导出有理 Chern 示性标同构 $\mathrm{KU}^*(X)\otimes{\mathbb{Q}}\xrightarrow{\sim} H^*(X;{\mathbb{Q}})[u,u^{-1}]$（$|u|=-2$）；而当 $H^*(X;{\mathbb{Z}})$ 集中于偶数维且无挠时（如 ${\mathbb{CP}}^n$、复 Grassmannian 与 $S^{2m}$），谱序列直接坍塌于 $E_2$ 页且滤过短正合列逐层分裂，即 $K^0(X)$ 与 $H^{\mathrm{even}}(X;{\mathbb{Z}})$ 加法同构。

> [!NOTE] 定义 12.12（Bousfield 局部化）
> 在稳定同伦范畴 $\mathrm{Ho}(\mathbf{Sp})$（卷一第 18 章）中固定一个谱 $E$（表出广义同调 $E_*$）。称谱映射 $f\colon X\to Y$ 为 **$E$-等价**，若 $E_*(f)$ 为同构；称谱 $Z$ 为 **$E$-局部谱**（$E$-local spectrum），若对一切满足 $E_*(W)=0$ 的谱 $W$ 皆有 $[W,Z]=0$。**Bousfield 局部化定理**断言：对任意谱 $E$，存在幂等局部化函子 $L_E\colon\mathrm{Ho}(\mathbf{Sp})\to\mathrm{Ho}(\mathbf{Sp})$ 及自然变换 $\eta_X\colon X\to L_E X$，使 $\eta_X$ 是 $E$-等价且 $L_E X$ 为 $E$-局部谱（即 $\eta_X$ 在所有映入 $E$-局部谱的映射中具始对象泛性质）。

特取 $E=H{\mathbb{Q}}$ 时，$L_{H{\mathbb{Q}}}$ 恰为有理化（滤去全部有限挠，对应第 11.3 节的有理同伦世界）；特取 $p$-局部球面谱 $E=\mathbb{S}_{(p)}$ 时，给出素数 $p$ 处的局部化（在下有界谱上与 $L_{H{\mathbb{Z}}_{(p)}}$ 一致）；而在下节的复配边与色同伦理论中，对 Morava $K$-理论 $K(n)$ 与 Johnson–Wilson 谱 $E(n)$ 施行 Bousfield 局部化，便将球面稳定同伦群按“色高”逐层剖解。

## 12.3 Thom 配边理论与高维流形手术

若将奇异同调中的单纯形闭链替换为光滑闭流形，便步入配边理论——另一类与稳定同伦群直接同构的广义同调理论。

> [!NOTE] 定义 12.13（无定向与定向配边群及配边环）
> 设 $Y_0,Y_1$ 为闭光滑 $n$-流形（紧致无边）。
>
> 1. 称 $Y_0$ 与 $Y_1$ **无定向配边**，若存在紧光滑 $(n+1)$-流形 $W$（带边界领口邻域以保证光滑粘合）满足 $\partial W\cong Y_0\sqcup Y_1$。利用圆柱 $[0,1]\times Y$、反转配边与沿领口双侧粘合，配边构成等价关系。等价类集合在无交并 $\sqcup$ 下成阿贝尔群，记作**无定向配边群** $\Omega_n^{\mathrm{O}}$；其中零元为空流形 $\emptyset$，且因 $\partial([0,1]\times Y)=Y\sqcup Y$，每个非零元阶皆为 $2$。
> 2. 若流形皆装备定向（边界按“外法向优先”诱导定向），要求 $\partial W\cong(-Y_0)\sqcup Y_1$，则得**定向配边群** $\Omega_n^{\mathrm{SO}}$（$[Y]$ 的逆元为 $[-Y]$）。
> 3. 笛卡尔乘积 $\times$ 与配边相容，赋予 $\Omega_*^{\mathrm{O}}=\bigoplus_{n\ge 0}\Omega_n^{\mathrm{O}}$ 与 $\Omega_*^{\mathrm{SO}}=\bigoplus_{n\ge 0}\Omega_n^{\mathrm{SO}}$ 分次交换环结构，分别称为无定向与定向**配边环**。

> [!IMPORTANT] 命题 12.14（低维配边群与试水标本）
> 1. 对一切 $n\ge 1$，球面 $S^n=\partial D^{n+1}$ 与环面 $T^2=\partial(D^2\times S^1)$ 在 $\Omega_*^{\mathrm{SO}}$ 与 $\Omega_*^{\mathrm{O}}$ 中均为零配边。
> 2. $\Omega_0^{\mathrm{O}}\cong{\mathbb{Z}}/2$（由单点生成），$\Omega_0^{\mathrm{SO}}\cong{\mathbb{Z}}$；$\Omega_1^{\mathrm{O}}=\Omega_1^{\mathrm{SO}}=0$。
> 3. $\Omega_2^{\mathrm{O}}\cong{\mathbb{Z}}/2$，唯一非零元为 $[{\mathbb{RP}}^2]$；$\Omega_2^{\mathrm{SO}}=0$。

**证明.** (1) 显然。(2) 紧致 $1$-流形分类定理表明任何紧 $1$-流形为有限个圆周与闭区间之无交并，故边界点数恒为偶数（定向计数和为零），从而单点不构成边界，证得 $\Omega_0^{\mathrm{O}}\cong{\mathbb{Z}}/2,\Omega_0^{\mathrm{SO}}\cong{\mathbb{Z}}$；所有闭 $1$-流形皆圆周并，各以 $D^2$ 为界，故 $\Omega_1^{\mathrm{O}}=\Omega_1^{\mathrm{SO}}=0$。

(3) 由闭曲面分类定理，任意闭可定向曲面皆为三维柄体边界，故 $\Omega_2^{\mathrm{SO}}=0$。任意闭不可定向曲面为若干 ${\mathbb{RP}}^2$ 的连通和；而两份 ${\mathbb{RP}}^2$ 之连通和即 Klein 瓶 $K$，它作为 $S^1$ 上反射圆周丛，是相应 $D^2$-丛的边界，故 $[K]=0$。余下只需证 $[{\mathbb{RP}}^2]\ne 0\in\Omega_2^{\mathrm{O}}$：反设存在紧 $3$-流形 $W$ 使 $\partial W={\mathbb{RP}}^2$，则将两份 $W$ 沿边界粘合得闭 $3$-流形 $D=W\cup_{{\mathbb{RP}}^2} W$。一方面，由第 10 章 Poincaré 对偶推论，闭奇数维流形必有 $\chi(D)=0$；另一方面，容斥公式给出 $\chi(D)=2\chi(W)-\chi({\mathbb{RP}}^2)=2\chi(W)-1$ 为奇数，矛盾。 $\blacksquare$

若在子流形 $Y^n\subset M^m$ 上附加法丛平凡化（**法框架** $\nu_Y\cong Y\times{\mathbb{R}}^q$，$q=m-n$），则带框架配边等价类集合 $\Omega_{n;M}^{\mathrm{fr}}$ 与球面映射同伦类存在自然双射。

> [!IMPORTANT] 定理 12.15（Pontryagin–Thom 定理）
> 设 $M$ 为闭光滑 $m$-流形，$q\ge 1$，$n=m-q\ge 0$。则取正则值原像与 Pontryagin–Thom 塌缩给出自然双射：
>
> $$
> \varphi:[M,S^q]\xrightarrow{\;\sim\;}\Omega_{n;M}^{\mathrm{fr}}. \tag{12.7}
> $$
>
> 特别地，取 $M=S^{n+q}$ 并令 $q\to\infty$，稳定框架配边群精确同构于球面稳定同伦群：
>
> $$
> \Omega_n^{\mathrm{fr}}\xrightarrow{\;\sim\;}\varinjlim_{q\to\infty}\pi_{n+q}(S^q)=\pi_n^S.
> $$

**证明.** 将 $S^q$ 视为 ${\mathbb{R}}^q\cup\{\infty\}$ 并固定正则值 $0\in{\mathbb{R}}^q$（带标准切标架）。

**正向映射 $\varphi$**：任取 $[f]\in[M,S^q]$，由第 1 章横截性定理将 $f$ 光滑同伦扰动至 $f_0$ 使 $0$ 为正则值。则 $Y=f_0^{-1}(0)$ 为闭 $n$-子流形，且切映射 $\mathrm{d} f_0:\nu_Y\xrightarrow{\sim} Y\times T_0{\mathbb{R}}^q$ 赋予 $Y$ 自然法框架。若 $F:I\times M\to S^q$ 为两个此类映射间的光滑同伦，再作保持两端点不变的横截扰动 $F'$，则 $X=(F')^{-1}(0)\subset I\times M$ 是整洁子流形（neat submanifold），提供 $(f_0)^{-1}(0)$ 到 $(f_1)^{-1}(0)$ 的框架配边，故 $\varphi$ 良定义。

**逆向映射 $\psi$（Pontryagin–Thom 塌缩）**：对法框架子流形 $Y\subset M$，取管状邻域 $U\cong Y\times{\mathbb{R}}^q$（由法框架等同），定义映射 $\psi(Y):M\to S^q={\mathbb{R}}^q\cup\{\infty\}$ 在 $U$ 上为投影 $(y,\xi)\mapsto\xi\in{\mathbb{R}}^q$，在 $M\setminus U$ 上恒映至 $\infty$（可经光滑径向截断函数平滑过渡）。若 $X\subset I\times M$ 为框架配边，由整洁子流形管状邻域定理将两端管状邻域延拓至 $X$，作塌缩即得两塌缩映射间的光滑同伦，故 $\psi$ 良定义。

**互逆性**：显然 $\varphi\circ\psi=\mathrm{id}$（因 $\psi(Y)$ 以 $0$ 为正则值，原像恰为 $Y$ 且法框架还原）。反之，设 $f_0$ 以 $0$ 为正则值，$Y=f_0^{-1}(0)$，$f_2=\psi(Y)$，则二者在 $Y$ 上同以 $0$ 为原像且切映射 $\mathrm{d} f_0|_Y=\mathrm{d} f_2|_Y$。在管状邻域 $U\cong Y\times{\mathbb{R}}^q$ 内（均不取 $\infty$），利用快速衰减截断函数 $\rho(|\xi|)$ 作局部线性同伦 $g_t(y,\xi)=g_0(y,\xi)+t\rho(|\xi|)(g_2(y,\xi)-g_0(y,\xi))$，因在 $Y$ 处一阶导数相等，只要 $\rho$ 衰减足够快，$g_1$ 在 $U\setminus V$ 上永不取 $0$，且在更小邻域 $V$ 上 $f_1=f_2$；随后在 $M\setminus V$ 上二者均落入仿射空间 $S^q\setminus\{0\}\cong{\mathbb{R}}^q$，直接作仿射直线同伦即连接 $f_1$ 与 $f_2$。故 $\psi\circ\varphi=\mathrm{id}$。 $\blacksquare$

将平凡法丛（框架）替换为具有任意稳定结构群 $G(q)\to\mathrm{O}(q)$ 的法丛，便得 Thom 谱与一般配边定理。对实向量丛 $V\to Y$（配备度规），定义其**Thom 空间**为圆盘丛商去球面丛 $Y^V=D(V)/S(V)$；容易验证添加平凡线丛对应悬置：$Y^{{\mathbb{R}}\oplus V}\cong\Sigma(Y^V)$。沿分类空间包含 $i:BG(q)\to BG(q+1)$，典范丛满足 $i^*\gamma_{q+1}\cong{\mathbb{R}}\oplus\gamma_q$，从而诱导结构映射

$$
s_q:\Sigma\bigl(BG(q)^{\gamma_q}\bigr)\longrightarrow BG(q+1)^{\gamma_{q+1}},
$$

其谱化称为**Thom 谱** $MG$（当 $G=\{1\}$ 为平凡群时 $BG(q)=\mathrm{pt}$，故 $M\{1\}=\mathbb{S}$ 正是球面谱；$G=\mathrm{O},\mathrm{SO},\mathrm{U}$ 分别给出 $M\mathrm{O},M\mathrm{SO},M\mathrm{U}$）。把定理 12.15 中的塌缩映射目标 $S^q$ 替换为万有 Thom 空间 $BG(q)^{\gamma_q}$，横截拉回零截面 $BG(q)$ 即得一般**Thom 配边定理**：

$$
\Omega_n^G\xrightarrow{\;\sim\;}\pi_n(MG).
$$

由此把几何流形分类问题化为代数拓扑的谱同伦群计算。Thom 据此完整算出了无定向配边环与有理定向配边环：

$$
\begin{aligned}
\Omega_*^{\mathrm{O}}&\cong\mathbb{F}_2[x_2,x_4,x_5,x_6,x_8,\dots]\quad(\text{每维 }k\ne 2^r-1\text{ 一个生成元}),\\
  \Omega_*^{\mathrm{SO}}\otimes{\mathbb{Q}}&\cong{\mathbb{Q}}\bigl[[{\mathbb{CP}}^2],[{\mathbb{CP}}^4],[{\mathbb{CP}}^6],\dots\bigr].
\end{aligned}
$$

其中偶数维生成元可取 $x_{2m}=[{\mathbb{RP}}^{2m}]$；定向配边类在有理意义下完全由 Pontryagin 数决定（见第 16 章），而无定向配边类完全由 Stiefel–Whitney 数决定。

若将结构群取为酉群 $\mathrm{U}$（即考察稳定切丛赋予复结构的闭光滑流形配边环 $\Omega_*^{\mathrm{U}}\cong\pi_*(M\mathrm{U})$），便步入现代稳定同伦论的枢纽——**复配边理论**与**色同伦论**（chromatic homotopy theory）。

> [!IMPORTANT] 定理 12.16（复配边环、Quillen 形式群律定理与色同伦展望）
> 1. **Milnor–Novikov 定理**：复配边环 $\Omega_*^{\mathrm{U}}\cong\pi_*(M\mathrm{U})$ 是整系数多项式环，在每个正偶数维 $2i$ 恰有一个生成元：
>
> $$
> \Omega_*^{\mathrm{U}} \cong \pi_*(M\mathrm{U}) \cong {\mathbb{Z}}[x_1, x_2, x_3, \dots],
>     \qquad |x_i| = 2i.
> $$
> 2. **复定向理论与形式群律**：若乘法广义上同调理论 $E^*$ 具有第一 Chern 类 $c_1^E(\gamma^1)\in\widetilde{E}^2({\mathbb{CP}}^\infty)$（限制在 ${\mathbb{CP}}^1\cong S^2$ 上给出生成元），称 $E^*$ 为**复定向的**。此时 $E^*({\mathbb{CP}}^\infty)\cong E^*(\mathrm{pt})[[x]]$，而复线丛张量积分类映射 $\mu\colon{\mathbb{CP}}^\infty\times{\mathbb{CP}}^\infty\to{\mathbb{CP}}^\infty$ 拉回 $x$ 给出一个交换一维**形式群律**（formal group law）$F_E(x,y) \coloneqq c_1^E(\gamma_1\otimes\gamma_2) \in E^*(\mathrm{pt})[[x,y]]$，满足单位律 $F(x,0)=x$、交换律 $F(x,y)=F(y,x)$ 与结合律 $F(F(x,y),z)=F(x,F(y,z))$。例如，普通上同调 $H{\mathbb{Z}}$ 对应**加法形式群律** $F_{H{\mathbb{Z}}}(x,y)=x+y$，复 $K$-理论 $\mathrm{KU}$ 对应**乘法形式群律** $F_{\mathrm{KU}}(x,y)=x+y-\beta xy$（$|\beta|=-2$）。
> 3. **Quillen 定理**：承载万有交换一维形式群律的交换环（**Lazard 环** $L$）与复配边环典范同构：
>
> $$
> L \xrightarrow{\;\sim\;} \pi_*(M\mathrm{U}).
> $$

Quillen 定理将稳定同伦论直接映射到一维形式群的模叠（moduli stack）几何上：固定素数 $p$ 后，代数闭域 $\overline{\mathbb{F}}_p$ 上的形式群律按其 $p$-倍幂级数 $[p]_F(x) = u x^{p^n}+\cdots$（$u\neq 0$；当 $[p]_F=0$ 时记 $n=\infty$）的首项指数由单一不变量——**高度**（height）$n\in\{1,2,\dots,\infty\}$ 完全分类（特征零情形则对应高度 $0$）。对应于高度 $n$ 的几何-代数层次构成**色同伦论**的阶梯：高度 $0$ 是有理同伦论（$H{\mathbb{Q}}$）；高度 $1$ 是 $p$-进拓扑 $K$-理论 $\mathrm{KU}_p$（控制球面稳定同伦群中的 $J$-同态周期族）；高度 $2$ 对应椭圆上同调与拓扑模形式（$\mathrm{tmf}$）；一般高度 $n$ 由 Morava $K$-理论 $K(n)$ 与 Lubin–Tate 谱 $E_n$ 探测，借助定义 12.12 的 Bousfield 局部化 $L_{E(n)}$ 与 Devinatz–Hopkins–Smith 幂零周期定理，将复杂的球面稳定同伦群 $\pi_*^S$ 系统地组织为周期性色层。

配边思想在高维流形分类中的核心应用是**手术理论**与 $h$-配边定理。在 $n$-流形 $M$ 上作一次 $k$-手术，即挖去嵌入 $S^k\times D^{n-k}$ 并沿共同边界 $S^k\times S^{n-k-1}$ 粘回 $D^{k+1}\times S^{n-k-1}$；其轨迹是在 $M\times[0,1]$ 顶面粘附一个 $(k+1)$-柄 $D^{k+1}\times D^{n-k}$ 所得的配边 $W$。

> [!IMPORTANT] 定理 12.17（Smale $h$-配边定理与高维广义 Poincaré 猜想）
> 设 $(W;M_0,M_1)$ 是紧致光滑**$h$-配边**，即 $\partial W=M_0\sqcup M_1$ 且包含 $M_0\hookrightarrow W$、$M_1\hookrightarrow W$ 皆为同伦等价。若 $W,M_0,M_1$ 均单连通且 $\dim W\ge 6$（故 $\dim M_i\ge 5$），则存在微分同胚 $W\cong M_0\times[0,1]$（特别地 $M_0\cong M_1$）。
>
> - **高维广义 Poincaré 猜想**：对任意 $n\ge 5$，若闭光滑 $n$-流形 $\Sigma^n$ 与 $S^n$ 同伦等价，则 $\Sigma^n$ 必与 $S^n$ 同胚。证明：从 $\Sigma^n$ 挖去两个不相交开 $n$-圆盘得 $W=\Sigma^n\setminus(\mathring D^n_0\sqcup\mathring D^n_1)$；由 van Kampen 与同调 Whitehead 定理，$(W;S^{n-1},S^{n-1})$ 是单连通 $h$-配边。当 $n\ge 6$ 时 $\dim W=n\ge 6$，由定理得 $W\cong S^{n-1}\times[0,1]$，故 $\Sigma^n\cong D^n\cup_\varphi D^n$ 为两个圆盘沿某微分同胚 $\varphi\in\operatorname{Diff}^+(S^{n-1})$ 粘合而成，再由 Alexander 锥延拓技巧将 $\varphi$ 径向延拓至圆盘内部即得同胚 $\Sigma^n\approx S^n$。当 $n=5$ 时 $\dim W=5$，定理不能直接套用（且 $\Omega_5^{\mathrm{SO}}\cong{\mathbb{Z}}/2\neq 0$，仅凭定向配边也不够）。证明要点：由 Kervaire–Milnor，同伦球面 $\Sigma^5$ 稳定可平行化，经框架手术可使其界一个可缩光滑 $6$-流形 $V$；挖去 $V$ 内部一个小开球即得单连通 $6$ 维 $h$-配边 $(V\setminus\mathring D^6;S^5,\Sigma^5)$，由定理得 $\Sigma^5\cong S^5$（甚至微分同胚）。
> - **Milnor $7$ 维怪球**：同胚未必蕴含微分同胚。考察 $S^4$ 上以 $S^3$ 为纤维的向量丛球面丛 $M_k$（Euler 类为 $1$、由 $S^3$ 上双侧四元数乘法 $(q,v)\mapsto(q^h v q^j)$ 粘合，$h+j=1$）。经 Morse 函数仅有两临界点知 $M_k$ 同胚于 $S^7$；然而借助 $M_k$ 所界紧 $8$-流形 $W^8$ 的 Hirzebruch 符号差定理，可定义微分不变量 $\lambda(M_k)\equiv(h-j)^2-1\pmod 7$（当 $M_k\cong S^7$ 时必为零）。取 $h=2,j=-1$ 得 $\lambda\equiv 8\equiv 1\not\equiv 0\pmod 7$，故 $M_k$ 与标准 $S^7$ 不微分同胚。Kervaire–Milnor 进一步证明全体定向 $7$ 维同伦球面在连通和下构成循环群 $\Theta_7\cong{\mathbb{Z}}/28$。

Smale 定理的证明以 Morse 理论（第 17 章）将 $W$ 分解为柄体，再利用代数组合把冗余的低维柄挪至中维后成对消去；关键几何步是在 $(\dim W-1)$ 维水平面中沿嵌入 $2$-圆盘用**Whitney 技巧**消去附着球面与带球面之间多余的符号相反交点，这恰需 $\dim W\ge 6$：水平面维数 $\ge 5$ 时，$2$-圆盘在一般位置下是嵌入（$2+2<5$），且其内部可避开两球面。

为了将 $h$-配边定理推广为任意给定同伦型上高维光滑流形的系统分类工具，Browder、Novikov、Sullivan 与 Wall 建立了现代**高维手术理论**（high-dimensional surgery theory）。给定闭连通定向 $n$ 维光滑流形 $X$（$n\ge 5$，基本群 $\pi\coloneqq\pi_1(X)$），定义其光滑**结构集**（structure set）$\mathcal{S}(X)$ 为全体从闭光滑 $n$-流形出发的简单同伦等价 $f\colon M^n\to X$ 模去 $s$-配边（或定向微分同胚）的等价类集合。第一步将流形构造问题化为同伦论（**法不变量**，由空间 $[X, G/\mathrm{O}]$ 分类，其中 $G/\mathrm{O}$ 为球面纤维化与稳定实向量丛分类空间的同伦纤维，对应 $1$ 度法映射 $f\colon M^n\to X$）；第二步则逐维施行手术消去 $f$ 在中维以下的一切同伦核，最终遇到的唯一中维障碍落入仅依赖群环 ${\mathbb{Z}}[\pi]$ 的 $4$-周期二次代数 $K$-群——**Wall 手术障碍群**（Wall $L$-groups）$L_n({\mathbb{Z}}[\pi])$：

> [!IMPORTANT] 定理 12.18（Browder–Novikov–Sullivan–Wall 手术正合列）
> 设 $X$ 为闭连通定向 $n$ 维光滑流形（$n\ge 5$），记 $\pi=\pi_1(X)$。则存在自然正合列（**手术正合列**）
>
> $$
> \cdots \longrightarrow L_{n+1}({\mathbb{Z}}[\pi]) \longrightarrow \mathcal{S}(X)
>   \xrightarrow{\;\eta\;} [X, G/\mathrm{O}] \xrightarrow{\;\theta\;} L_n({\mathbb{Z}}[\pi]), \tag{12.8}
> $$
>
> 其中 $L_{n+1}({\mathbb{Z}}[\pi])$ 通过沿配边作手术作用于 $\mathcal{S}(X)$，法不变量 $x\in[X, G/\mathrm{O}]$ 可经手术改造为简单同伦等价当且仅当其 Wall 障碍 $\theta(x)=0$。在单连通情形（$\pi=1$），$L$-群由纯几何不变量完全确定：
>
> $$
> L_n({\mathbb{Z}}) \cong
>   \begin{cases}
>     {\mathbb{Z}}, & n\equiv 0\pmod 4\;\text{（由符号差差值 }\frac{1}{8}(\sigma(M)-\sigma(X))\text{ 探测）},\\
>     {\mathbb{Z}}/2, & n\equiv 2\pmod 4\;\text{（由 Kervaire--Arf 不变量探测）},\\
>     0, & n\text{ 为奇数}.
>   \end{cases}
> $$

将式 (12.8) 应用于 $X=S^n$（$n\ge 5$），即可将怪球群 $\Theta_n = \mathcal{S}(S^n)$ 的计算精确化归为球面稳定同伦群 $\pi_n^S$、$J$-同态像与 $L_n({\mathbb{Z}})$ 之间的代数正合列（从而导出 $\Theta_7\cong{\mathbb{Z}}/28$ 等 Kervaire–Milnor 分类）。

与手术理论将流形分类化归为同伦论相呼应，微分拓扑中另一条将偏微分几何问题完全同伦化的纲领是 **Smale–Hirsch 浸入理论**及其普适推广——**Gromov $h$-原理**（homotopy principle）。设 $M, N$ 为光滑流形，记 $\mathrm{Imm}(M,N)$ 为全体光滑浸入构成的空间（赋 $C^1$ 拓扑），记 $\mathrm{Mono}(TM,TN)$ 为全体**形式浸入**（即覆盖连续映射 $f\colon M\to N$ 且在每条纤维上单射的向量丛同态 $F\colon TM\to TN$）构成的空间。

> [!IMPORTANT] 定理 12.19（Smale–Hirsch 浸入定理与球面外翻）
> 设 $\dim M < \dim N$（或 $\dim M = \dim N$ 且 $M$ 不含紧致无边连通分支）。则切微分映射
>
> $$
> \mathrm{d}\colon \mathrm{Imm}(M,N) \longrightarrow \mathrm{Mono}(TM,TN),
>   \qquad f \longmapsto (f, \mathrm{d} f)
> $$
>
> 是弱同伦等价。特别地，两个浸入之间存在正则同伦（在浸入空间中的道路），当且仅当它们的切映射在单射丛态射空间中同伦。

作为直接推论，考察二维球面在三维空间中的浸入 $\mathrm{Imm}(S^2,{\mathbb{R}}^3)$：由于 $T{\mathbb{R}}^3$ 平凡且 $TS^2\oplus\underline{{\mathbb{R}}}\cong\underline{{\mathbb{R}}}^3$，每个单射丛映射 $F\colon TS^2\to S^2\times{\mathbb{R}}^3$ 通过取两正交切像的叉积作为法方向唯一扩充为保定向丛同构 $\underline{{\mathbb{R}}}^3\to\underline{{\mathbb{R}}}^3$，故 $\mathrm{Mono}(TS^2,T{\mathbb{R}}^3)\simeq\operatorname{Map}(S^2,\mathrm{SO}(3))$。因 $\pi_2(\mathrm{SO}(3)) = \pi_2(S^3) = 0$，映射空间 $\operatorname{Map}(S^2,\mathrm{SO}(3))$ 道路连通，从而 $\pi_0(\mathrm{Imm}(S^2,{\mathbb{R}}^3)) = 0$——这立即证明了著名的**Smale 球面外翻定理**：标准嵌入 $S^2\hookrightarrow{\mathbb{R}}^3$ 与其反转内外侧的对径嵌入之间存在光滑正则同伦（允许自相交但全程无折痕或尖点）。更一般地，Gromov 将上述“形式解空间与真正（完整）解空间弱同伦等价”的现象提炼为**$h$-原理**：对射流空间 $J^r(M,N)$ 中的一大类开微分关系或凸包覆盖关系（借助**凸积分**等构造），微分方程的解空间完全由其底层拓扑障碍决定（典型例子还包括 Nash–Kuiper $C^1$ 等距嵌入定理与开流形上的辛/接触结构存在性）。

> [!WARNING] 配边、怪球与低维障碍的三重边界
> 1. **有理定向配边不捕获 $2$-挠**：虽 $\Omega_*^{\mathrm{SO}}\otimes{\mathbb{Q}}$ 为 ${\mathbb{CP}}^{2k}$ 生成的多项式环，但整系数配边环 $\Omega_*^{\mathrm{SO}}$ 含大量 $2$-挠，例如 $\Omega_5^{\mathrm{SO}}\cong{\mathbb{Z}}/2$（由 Wu 流形 $\mathrm{SU}(3)/\mathrm{SO}(3)$ 生成），其所有 Pontryagin 数皆为零却不构成任何定向 $6$-流形的边界。
> 2. **同胚球面未必微分同胚**：高维 Poincaré 猜想在光滑范畴中并不成立（$n=7$ 有 $28$ 种、$n=11$ 有 $992$ 种定向光滑结构）；只有引入 PL 或拓扑范畴时，扭曲球面 $D^n\cup_\varphi D^n$ 才由 Alexander 技巧退化为标准球面。
> 3. **$4$-流形中 Whitney 技巧失效**：当 $\dim W=5$（检测 $4$-流形的 $h$-配边）时，中维柄在 $4$-维水平面上相交，Whitney 圆盘在 $4$-流形中自交无法用一般位置移开——光滑 $h$-配边定理在 $5$ 维确实失效（详见第 13.3 节 Donaldson 理论与 Freedman 拓扑 $4$-流形分类的深刻裂痕）。

> [!NOTE] 统一视角：谱、广义上同调与后续章节的联系
> 至此，代数拓扑的三类核心理论——普通上同调 $H^*(-;G)$、复/实拓扑 $K$-理论 $\mathrm{KU}/\mathrm{KO}$、以及配边理论 $M\mathrm{O}/M\mathrm{SO}$——全部在“$\Omega$-谱表出广义上同调”（卷一第 18 章稳定 $\infty$-范畴）的框架下融为一体：
>
> - 从**代数侧**看，Steenrod 代数 $\mathcal{A}_2$、Adams 运算 $\psi^k$ 分别探测模 $2$ 上同调与复 $K$-理论的刚性对称，将 $H$-空间、除法代数、球面向量场等古典几何难题化为纯算术整除条件；
> - 从**几何侧**看，Pontryagin–Thom 塌缩把流形配边直接翻译成谱的同伦群，而第 16 章的示性类（Chern、Pontryagin、Stiefel–Whitney 类）将成为计算这些谱同伦群的坐标尺，最终在第 19 章 Atiyah–Singer 指标定理中实现 $K$-理论、配边不变量与椭圆微分算子解析指标的统一。

## 12.4 数值实验：Steenrod 平方代数与 Adams 运算的符号计算

本节以纯标准库与 NumPy 实现两段轻量级代数拓扑符号计算程序：第一部分在双变量模 $2$ 多项式环 $\mathbb{F}_2[x,y]\cong H^*({\mathbb{RP}}^\infty\times{\mathbb{RP}}^\infty;{\mathbb{Z}}/2)$ 上结合 Lucas 定理与 Cartan 公式实现 $\operatorname{Sq}^i$，在全部低次单项式上自动验证核心 Adem 关系零误差成立；第二部分在复射影空间 $K$-环 $K({\mathbb{CP}}^n)\cong{\mathbb{Z}}[u]/(u^{n+1})$（$u=H-1$）上实现 Adams 运算 $\psi^k(u)=(1+u)^k-1\bmod u^{n+1}$，校验复合交换律 $\psi^2\psi^3=\psi^6$ 与素数同余 $\psi^3(a)\equiv a^3\pmod 3$，并附带计算切丛 $T{\mathbb{RP}}^n$ 的总 Stiefel–Whitney 多项式 $w(T{\mathbb{RP}}^n)=(1+x)^{n+1}\bmod x^{n+1}$（源于稳定同构 $T{\mathbb{RP}}^n\oplus\underline{{\mathbb{R}}}\cong(n+1)\gamma_1$，对照球面 $TS^n\oplus\underline{{\mathbb{R}}}\cong\underline{{\mathbb{R}}}^{n+1}$ 必平凡），直接检出仅 $n=2^r-1$ 时 $w(T{\mathbb{RP}}^n)=1$。

——

#### Steenrod 平方 Adem 关系检验与 K-理论 Adams 运算实现

```python
import numpy as np

def binom2(n, k):
    # Lucas 定理计算二项式系数模 2
    if k < 0 or n < 0 or k > n:
        return 0
    return 1 if (k & n) == k else 0

def sq_2d(i, poly):
    # 在 F2[x, y] 上按 Cartan 公式作用 Steenrod 平方
    out = {}
    for (a, b), c in poly.items():
        if c & 1:
            for j in range(i + 1):
                if binom2(a, j) and binom2(b, i - j):
                    key = (a + j, b + i - j)
                    out[key] = out.get(key, 0) ^ 1
    return {k: v for k, v in out.items() if v}

def comp_sq(ops, poly):
    res = dict(poly)
    for i in reversed(ops):
        res = sq_2d(i, res)
    return res

def xor_polys(plist):
    out = {}
    for p in plist:
        for k, v in p.items():
            if v & 1:
                out[k] = out.get(k, 0) ^ 1
    return {k: v for k, v in out.items() if v}

# 验证若干经典 Adem 关系在全次数单项式上零误差
tests = [((2, 2), [(3, 1)]), ((1, 2), [(3,)]),
         ((2, 3), [(5,), (4, 1)]), ((3, 3), [(5, 1)])]
for lhs_op, rhs_ops in tests:
    errs = 0
    for d in range(13):
        for a in range(d + 1):
            m = {(a, d - a): 1}
            lval = comp_sq(lhs_op, m)
            rval = xor_polys([comp_sq(op, m) for op in rhs_ops])
            errs += int(lval != rval)
    print(f"Adem {lhs_op} == {rhs_ops}: errs={errs}")

def pmul(p, q, n):
    # 截断多项式环 Z[u] 模 u 的 n+1 次幂乘法
    res = np.zeros(n + 1, dtype=np.int64)
    for i in range(n + 1):
        for j in range(n + 1 - i):
            res[i + j] += p[i] * q[j]
    return res

def ppow(p, k, n):
    res = np.zeros(n + 1, dtype=np.int64)
    res[0], base = 1, p.copy()
    while k > 0:
        if k & 1:
            res = pmul(res, base, n)
        base = pmul(base, base, n)
        k >>= 1
    return res

def adams_psi(k, coeffs, n):
    # K(CPn) 中 Adams 运算: 将 u=H-1 映为 (1+u) 的 k 次幂减 1
    h = np.zeros(n + 1, dtype=np.int64)
    h[0], h[1] = 1, 1
    pu = ppow(h, k, n)
    pu[0] -= 1
    out = np.zeros(n + 1, dtype=np.int64)
    cur = np.zeros(n + 1, dtype=np.int64)
    cur[0] = 1
    for j in range(n + 1):
        out += coeffs[j] * cur
        cur = pmul(cur, pu, n)
    return out

n = 4
a = np.array([1, 2, -1, 3, 0], dtype=np.int64)
p23 = adams_psi(2, adams_psi(3, a, n), n)
p6 = adams_psi(6, a, n)
diff3 = adams_psi(3, a, n) - ppow(a, 3, n)
mod3 = bool(np.all(diff3 % 3 == 0))
eq236 = bool(np.array_equal(p23, p6))
print(f"K(CP4): psi2*psi3==psi6: {eq236}, mod3: {mod3}")
sw1 = [m for m in range(1, 17)
       if [binom2(m+1, k) for k in range(m+1)] == [1]+[0]*m]
print(f"w(T RPn)==1 (1..16): {sw1}")
```

**实测数值输出**：

```text
Adem (2, 2) == [(3, 1)]: errs=0
Adem (1, 2) == [(3,)]: errs=0
Adem (2, 3) == [(5,), (4, 1)]: errs=0
Adem (3, 3) == [(5, 1)]: errs=0
K(CP4): psi2*psi3==psi6: True, mod3: True
w(T RPn)==1 (1..16): [1, 3, 7, 15]
```

**结果解读**：四条经典 Adem 关系在 $\mathbb{F}_2[x,y]$ 的全部 $91$ 个总次 $\le 12$ 的单项式上零误差通过检验；在 $K({\mathbb{CP}}^4)$ 中 Adams 运算严格满足 $\psi^2\psi^3=\psi^6$ 与素数同余 $\psi^3(a)\equiv a^3\pmod 3$；而 $w(T{\mathbb{RP}}^n)=1$ 筛出 $n\in\{1,3,7,15\}$（即 $n+1=2^r$），直观映照了模 $2$ 障碍（定理 12.5）仅筛至 $2$ 的幂，最终须由 Adams 的 $K$-理论定理（定理 12.10）将 $n=15$ 淘汰，锁定可平行化球面与射影空间仅余 $n=1,3,7$。

——

## 本章习题

1. **12.1** **[基础]**  设 $\alpha\in H^1({\mathbb{RP}}^\infty;{\mathbb{Z}}/2)$ 为生成元。利用式 (12.2) 与 Lucas 定理：(a) 显式计算 $\operatorname{Sq}^k(\alpha^5)$（$0\le k\le 5$）及总平方 $\operatorname{Sq}(\alpha^7)$；(b) 直接在 $\alpha^3$ 与 $\alpha^5$ 上计算并验证 Adem 关系 $\operatorname{Sq}^1\operatorname{Sq}^1=0$ 与 $\operatorname{Sq}^2\operatorname{Sq}^2=\operatorname{Sq}^3\operatorname{Sq}^1$ 两侧完全相等。
2. **12.2** **[基础]**  利用复 Bott 周期性定理 12.9，(a) 计算环 $K(S^2\times S^4)$ 与约化环 $\widetilde{K}(S^2\vee S^4)$；(b) 详细证明对一切 $k\ge 1$，偶维球面 $S^{2k}$ 不是 $H$-空间（不存在带双侧单位元的连续乘法 $\mu:S^{2k}\times S^{2k}\to S^{2k}$）。
3. **12.3** **[进阶]**  已知 $K({\mathbb{CP}}^n)\cong{\mathbb{Z}}[H]/((H-1)^{n+1})$（$H$ 为典范复线丛），记 $u=H-1$。利用 Adams 运算 $\psi^k$ 的性质证明：(a) 对一切正整数 $k$，$\psi^k(u)=\sum_{j=1}^n\binom{k}{j}u^j$；(b) 对任意连续自映射 $f:{\mathbb{CP}}^2\to{\mathbb{CP}}^2$，若 $f^*(u)=du+cu^2$（$d,c\in{\mathbb{Z}}$），通过比较 $\psi^2(f^*(u))$ 与 $f^*(\psi^2(u))$ 证明必有 $c=\frac{d(d-1)}{2}$；由此说明虽然映射 $u\mapsto u+u^2$ 是 ${\mathbb{Z}}[u]/(u^3)$ 的环自同构，却不能由任何连续自映射 ${\mathbb{CP}}^2\to{\mathbb{CP}}^2$ 诱导。
4. **12.4** **[进阶]**  利用闭流形双倍与第 10 章 Poincaré 对偶证明：(a) 若闭偶维流形 $M^{2m}$ 在无定向配边群 $\Omega_{2m}^{\mathrm{O}}$ 中为零（即 $M^{2m}=\partial W^{2m+1}$），则 Euler 示性数 $\chi(M^{2m})$ 必为偶数；(b) 由此立即推出对一切 $m\ge 1$，实射影空间 $[{\mathbb{RP}}^{2m}]\ne 0\in\Omega_{2m}^{\mathrm{O}}$。
5. **12.5** **[挑战]**  设 $f:S^{2n-1}\to S^n$ 的模 $2$ Hopf 不变量非零（即映射锥 $C_f=S^n\cup_f e^{2n}$ 中 $x^2\ne 0\in H^{2n}(C_f;{\mathbb{Z}}/2)$）。(a) 利用 Steenrod 平方公理与映射锥结构，完整写出 $\operatorname{Sq}^n$ 在 $\Sigma^k C_f$ 上非平凡进而 $\Sigma^k f$ 不可零伦的细节证明；(b) 结合二进制展开与 Lucas 定理，显式给出 $n=6$ 与 $n=10$ 时 $\operatorname{Sq}^n$ 通过 Adem 关系分解为低阶平方复合的公式，并据此验证 $H_2(f)=0$。
6. **12.6** **[编程]**  编写自包含 Python 程序完成两项批量验证：(a) 按一般 Adem 公式 (12.1) 自动枚举 $1\le a<2b\le 12$ 的全部 $36$ 条关系，并在 $\mathbb{F}_2[x,y]$（总次 $\le 10$）上通过 Cartan 公式验证两侧作为算子零误差相等；(b) 对 $n=1,2,\dots,16$ 计算 $2$-进赋值 $v_2(3^n-1)$，验证公式 $v_2(3^n-1)=1$（$n$ 奇）或 $v_2(n)+2$（$n$ 偶），并确认仅 $n\in\{1,2,4\}$ 满足整除条件 $2^n\mid(3^n-1)$。
