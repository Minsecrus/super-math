# 第 16 章 经典线性 PDE 三大范式：椭圆、双曲与抛物

> [!TIP] 三类基本方程的不同分析性质
> 二阶线性偏微分方程按主部符号的特征值签名划分为三大原型，它们不仅代数形式迥异，也分别对应着不同的正则性、传播速度与时间可逆性特征：
>
> - **椭圆型（平衡态，$-\Delta u = f$）**：主部正定，解的能量受梯度完全控制；边界数据瞬时决定全域状态，且内部解具有**椭圆正则性提升**——对齐次散度型方程，即便一致椭圆的扩散系数仅有界可测，弱解仍局部 Hölder 连续。
> - **双曲型（波传播，$u_{tt} - c^2\Delta u = f$）**：自由波时间可逆、能量严格守恒、**不抹平奇性**；扰动被限制在特征光锥内以**有限速度 $c$** 传播，三维与二维波尾呈现不同的 Huygens 几何特征。
> - **抛物型（热扩散，$u_t - \Delta u = 0$）**：时间不可逆、高频模式按 $e^{-4\pi^2|\xi|^2 t}$ 指数衰减；粗糙初值在任意 $t > 0$ 即变为**无穷次光滑**且扰动以**无限速度**传播，逆时间问题则呈严重病态。

## 16.1 二阶椭圆方程：Lax–Milgram、正则性提升与 De Giorgi–Nash–Moser

### 16.1.1 一致椭圆弱形式、Lax–Milgram 与 Fredholm 择一性

设 $\Omega \subset \mathbb{R}^n$ 为有界开集，考察散度型二阶线性偏微分算子

$$
Lu \coloneqq -\sum_{i,j=1}^{n} \partial_i\bigl(a_{ij}(x)\,\partial_j u\bigr)
  + \sum_{i=1}^{n} b_i(x)\,\partial_i u + c(x)\,u,
$$

其中系数 $a_{ij}, b_i, c \in L^\infty(\Omega)$（$a_{ij} = a_{ji}$），且主部满足**一致椭圆条件**：存在常数 $\theta > 0$ 与 $\Lambda \ge \theta$ 使几乎处处有

$$
\theta |\xi|^2 \le \sum_{i,j=1}^{n} a_{ij}(x)\,\xi_i\xi_j \le \Lambda |\xi|^2, \qquad \forall \xi \in \mathbb{R}^n.
$$

对 $f \in L^2(\Omega)$（或更一般 $f \in H^{-1}(\Omega) = (H_0^1(\Omega))^*$），将 $Lu = f$ 与检验函数 $v \in H_0^1(\Omega)$ 形式分部积分，定义关联双线性型

$$
B[u, v] \coloneqq \int_\Omega \left(\sum_{i,j=1}^{n} a_{ij}\,\partial_j u\,\partial_i v
  + \sum_{i=1}^{n} b_i\,(\partial_i u)\,v + c u v\right)\mathrm{d} x. \tag{16.1}
$$

称 $u \in H_0^1(\Omega)$ 为齐次 Dirichlet 问题 $Lu = f,\; u|_{\partial\Omega} = 0$ 的**弱解**，若对一切 $v \in H_0^1(\Omega)$ 均有 $B[u, v] = \langle f, v \rangle$。因为一阶漂移项 $b \cdot \nabla u$ 破坏了 $B$ 的对称性，第 15 章凸能量极小化与第 12 章对称 Riesz 表示不再直接适用，此时需要借助 **Lax–Milgram 定理**。

> [!IMPORTANT] 定理 16.1（Lax–Milgram 定理）
> 设 $H$ 为实 Hilbert 空间，$B : H \times H \to \mathbb{R}$ 为双线性型，存在常数 $M, \alpha > 0$ 满足：
>
> 1. **有界性**：$|B[u, v]| \le M\,\|u\|\,\|v\|$（$\forall u, v \in H$）；
> 2. **强制性**（coercivity）：$B[u, u] \ge \alpha\,\|u\|^2$（$\forall u \in H$）。
>
>   则对任意有界线性泛函 $F \in H^*$，存在**唯一**的 $u \in H$ 使 $B[u, v] = \langle F, v \rangle$（$\forall v \in H$），且满足稳定性先验界 $\|u\| \le \alpha^{-1}\|F\|_{H^*}$。

**证明.** 固定 $u \in H$，线性泛函 $v \mapsto B[u, v]$ 满足 $|B[u, v]| \le (M\|u\|)\|v\|$。由第 12 章 Riesz 表示定理，存在唯一元素 $Au \in H$ 使
  
$$
B[u, v] = \langle Au, v \rangle_H \qquad (\forall v \in H).
$$

  显然 $A : H \to H$ 为线性算子且 $\|Au\| \le M\|u\|$，即 $A \in \mathcal{B}(H)$。同理存在唯一 $w \in H$ 使 $\langle F, v \rangle = \langle w, v \rangle_H$（$\|w\| = \|F\|_{H^*}$），原问题化归为算子方程 $Au = w$。

  **第一步：单射性与闭值域。** 对一切 $u \in H$，强制性与 Cauchy–Schwarz 给出 $\alpha\|u\|^2 \le B[u, u] = \langle Au, u \rangle_H \le \|Au\|\,\|u\|$，从而
  
$$
\|Au\| \ge \alpha \|u\| \qquad (\forall u \in H).
$$

  由此立知 $\ker A = \{0\}$（单射）。进一步，若序列 $Au_k \to z$ 于 $H$，则 $\|u_k - u_j\| \le \alpha^{-1}\|Au_k - Au_j\| \to 0$，故 $(u_k)$ 是 Cauchy 序列；由 $H$ 完备存在 $u_k \to u$，再由 $A$ 连续得 $Au = z \in \operatorname{im}(A)$，因此值域 $\operatorname{im}(A)$ 是 $H$ 的**闭子空间**。

  **第二步：满射性与范数界。** 任取 $v \in (\operatorname{im} A)^\perp$，则 $\alpha\|v\|^2 \le B[v, v] = \langle Av, v \rangle_H = 0$，迫使 $v = 0$。因 $\operatorname{im}(A)$ 闭，正交分解给出 $\operatorname{im}(A) = \bigl((\operatorname{im} A)^\perp\bigr)^\perp = H$。故 $A$ 是双射，唯一解 $u = A^{-1}w$ 满足 $\|u\| \le \alpha^{-1}\|Au\| = \alpha^{-1}\|F\|_{H^*}$。 $\blacksquare$

> [!IMPORTANT] 推论 16.2（一致椭圆弱解存在唯一性与 Fredholm 择一性）
> 对式 (16.1) 所示一致椭圆双线性型 $B$ 于 $H_0^1(\Omega)$：
>
> 1. **Gå rding 能量不等式**：取平移常数 $\gamma_0 \coloneqq \frac{1}{2\theta}\|b\|_{L^\infty}^2 + \max\bigl(0, -\operatorname*{ess\,inf}_\Omega c\bigr)$，则对一切 $u \in H_0^1(\Omega)$ 均有
>
> $$
> B[u, u] + \gamma_0\|u\|_{L^2(\Omega)}^2 \ge \frac{\theta}{2}\|\nabla u\|_{L^2(\Omega)}^2.
> $$
>
>     特别地，当 $\gamma_0 = 0$（例如 $b \equiv 0$ 且 $c \ge 0$）时，结合第 15 章 Poincaré 不等式（定理 15.8），$B$ 直接强制，由定理 16.1 对任意 $f \in H^{-1}(\Omega)$ 存在**唯一**弱解 $u \in H_0^1(\Omega)$。
> 2. **Fredholm 择一性**：对一般有界可测系数 $b_i, c$，取 $\gamma > \gamma_0$ 使 $L_\gamma \coloneqq L + \gamma I$ 按 (1) 具有连续逆 $L_\gamma^{-1} : L^2(\Omega) \to H_0^1(\Omega)$。将方程 $Lu = f$ 改写为 $u - \gamma K u = L_\gamma^{-1}f$，其中 $K \coloneqq \iota \circ L_\gamma^{-1} : L^2(\Omega) \to H_0^1(\Omega) \subset\subset L^2(\Omega)$ 由 **Rellich–Kondrachov 紧嵌入**（定理 15.9）为**紧算子**。调用第 12 章 Fredholm 择一性即得：要么对一切 $f \in L^2(\Omega)$ 存在唯一弱解，要么齐次方程 $Lu = 0$ 有有限维非零解空间 $\ker L$，此时 $Lu = f$ 有解当且仅当 $f \perp \ker L^*$。

**证明补充**（Gå rding 估计）：由一致椭圆性与 Cauchy–Schwarz / Young $\varepsilon$-不等式，

$$
\theta\|\nabla u\|_2^2 \le B[u, u] + \|b\|_\infty\|\nabla u\|_2\|u\|_2 - (\operatorname*{ess\,inf} c)\|u\|_2^2
  \le B[u, u] + \frac{\theta}{2}\|\nabla u\|_2^2 + \gamma_0\|u\|_2^2,
$$

移项即得 (1)。顺带一提，当 $L = -\Delta$ 且 $\partial\Omega$ 光滑时，逆算子 $(-\Delta)^{-1}$ 可由第 9 章基本解 $\Phi(x-y)$ 减去调和边界校正项 $\phi^x(y)$ 合成的 **Green 函数** $G(x, y) = \Phi(x - y) - \phi^x(y)$ 显式表示为 $u(x) = \int_\Omega G(x, y)f(y)\,\mathrm{d} y$。

### 16.1.2 内部 $H^2$ 差分商正则性、Schauder 估计与 De Giorgi–Nash–Moser

Lax–Milgram 交付的弱解起初仅属 $H^1(\Omega)$——二阶弱导数是否存在尚属未知。若系数与右端光滑，弱解是否自动具有更高的正则性？在全空间上，对 $-\Delta u = f$ 形式分部积分两次立得 $\|D^2 u\|_{L^2}^2 = \|\Delta u\|_{L^2}^2 = \|f\|_{L^2}^2$；对仅具一阶弱导数的弱解，不能直接对 $u$ 求二阶导，而须借助 **Nirenberg 差分商方法**加以推导。

对方向 $e_k$ 与步长 $h \neq 0$，定义**差分商** $D_k^h u(x) \coloneqq \frac{u(x + h e_k) - u(x)}{h}$。标准基础引理断言：(a) 离散分部积分 $\int u\,(D_k^{-h} v)\,\mathrm{d} x = -\int (D_k^h u)\,v\,\mathrm{d} x$（若至少其一紧支于 $\Omega$）；(b) 若 $u \in L^2(\Omega)$ 且在 $V \subset\subset \Omega$ 上满足一致界 $\|D_k^h u\|_{L^2(V)} \le C$（$|h| < \frac{1}{2}\operatorname{dist}(V, \partial\Omega)$），则弱导数 $\partial_k u \in L^2(V)$ 存在且 $\|\partial_k u\|_{L^2(V)} \le C$（反之若 $u \in H^1(\Omega)$ 则 $\|D_k^h u\|_{L^2(V)} \le \|\partial_k u\|_{L^2(\Omega)}$）。

> [!IMPORTANT] 定理 16.3（椭圆内部 $H^2$ 正则性提升）
> 设 $a_{ij} \in C^1(\Omega)$、$b_i, c \in L^\infty(\Omega)$、$f \in L^2(\Omega)$，且 $u \in H^1(\Omega)$ 为一致椭圆方程 $Lu = f$ 的弱解。则 $u \in H^2_{\mathrm{loc}}(\Omega)$；进一步，对任意紧包含子域 $V \subset\subset \Omega$ 及任一中间开子域 $V \subset\subset W \subset\subset \Omega$，存在仅依赖维数 $n$、区域 $V, W, \Omega$、椭圆常数 $\theta, \Lambda$、主部梯度界 $\|\nabla a_{ij}\|_{L^\infty(W)}$ 与低阶系数界 $\|b_i\|_{L^\infty(\Omega)}, \|c\|_{L^\infty(\Omega)}$ 的常数 $C$ 使
>
> $$
> \|u\|_{H^2(V)} \le C\bigl(\|f\|_{L^2(\Omega)} + \|u\|_{L^2(\Omega)}\bigr).
> $$

**证明.** 先将低阶项移到右端，记 $\tilde{f} \coloneqq f - b\cdot\nabla u - c u \in L^2(\Omega)$，则弱方程化为
  
$$
\sum_{i,j=1}^{n} \int_\Omega a_{ij}\,\partial_j u\,\partial_i v\,\mathrm{d} x = \int_\Omega \tilde{f}\,v\,\mathrm{d} x, \qquad \forall v \in H_0^1(\Omega). \tag{16.2}
$$

  在 $V$ 与 $W$ 之间取中间开集 $V \subset\subset W_1 \subset\subset W$ 及光滑截断函数 $\zeta \in C_c^\infty(W_1)$ 满足 $0 \le \zeta \le 1$ 且 $\zeta \equiv 1$ 于 $V$。对充分小 $|h| < \frac{1}{2}\operatorname{dist}(W_1, \partial W)$，构造合法检验函数（截断后的小平移仍紧支于 $W$）：
  
$$
v \coloneqq -D_k^{-h}\bigl(\zeta^2 D_k^h u\bigr) \in H_0^1(W) \subset H_0^1(\Omega).
$$

  将其代入 (16.2)，对左端施以离散分部积分（将 $-D_k^{-h}$ 移至 $a_{ij}\partial_j u$ 上变为 $D_k^h$）并展开离散乘积法则 $D_k^h(a_{ij}\partial_j u) = a_{ij}^h\,\partial_j(D_k^h u) + (D_k^h a_{ij})\,\partial_j u$（其中 $a_{ij}^h(x) \coloneqq a_{ij}(x + h e_k)$）：
  
$$
\begin{aligned}
\text{左端} &= \sum_{i,j=1}^{n} \int_\Omega D_k^h(a_{ij}\partial_j u)\,\partial_i(\zeta^2 D_k^h u)\,\mathrm{d} x \\
    &= \underbrace{\sum_{i,j} \int_\Omega \zeta^2 a_{ij}^h\,\partial_j(D_k^h u)\,\partial_i(D_k^h u)\,\mathrm{d} x}_{I_1} + I_2,
\end{aligned}
$$

  其中低阶交叉项为
  
$$
\begin{aligned}
I_2 \coloneqq \sum_{i,j} \int_\Omega \Bigl[&\zeta^2 (D_k^h a_{ij})\partial_j u\,\partial_i(D_k^h u) \\
    &+ 2\zeta(\partial_i\zeta)\,D_k^h(a_{ij}\partial_j u)\,D_k^h u\Bigr]\mathrm{d} x.
\end{aligned}
$$

  由一致椭圆性，主项下界立得 $I_1 \ge \theta \int_\Omega \zeta^2 |\nabla D_k^h u|^2\,\mathrm{d} x$。由于 $a_{ij} \in C^1(\overline{W})$，系数受 $\Lambda$ 控制且一阶差分商满足一致界 $|D_k^h a_{ij}| \le \|\nabla a_{ij}\|_{L^\infty(W)}$；对 $I_2$ 中每一项施以带参数 $\varepsilon > 0$ 的 Cauchy–Schwarz 与 Young 不等式（$|ab| \le \varepsilon a^2 + \frac{1}{4\varepsilon}b^2$），可将二阶差分商项 $\zeta|\nabla D_k^h u|$ 的权重压至任意小：
  
$$
|I_2| \le \varepsilon \int_\Omega \zeta^2 |\nabla D_k^h u|^2\,\mathrm{d} x + C_\varepsilon \int_W |\nabla u|^2\,\mathrm{d} x.
$$

  类似估算右端：因 $\operatorname{supp} v \subset W$ 且 $\|v\|_{L^2(W)} \le \|\partial_k(\zeta^2 D_k^h u)\|_{L^2(W_1)} \le C\bigl(\|\zeta\nabla D_k^h u\|_{L^2} + \|\nabla u\|_{L^2(W)}\bigr)$，同样用 Young 不等式得
  
$$
\begin{aligned}
\left|\int_\Omega \tilde{f}\,v\,\mathrm{d} x\right|
    &\le \varepsilon \int_\Omega \zeta^2 |\nabla D_k^h u|^2\,\mathrm{d} x \\
    &\quad + C_\varepsilon \bigl(\|\tilde{f}\|_{L^2(W)}^2 + \|\nabla u\|_{L^2(W)}^2\bigr).
\end{aligned}
$$

  注意到 $\|\tilde{f}\|_{L^2(W)} \le \|f\|_{L^2(\Omega)} + C\|u\|_{H^1(W)}$，选取 $\varepsilon = \theta / 4$ 将两项 $\varepsilon$ 误差吸收到左端 $I_1$ 中，即获关于 $h$ 一致的先验估计：
  
$$
\frac{\theta}{2} \int_V |\nabla D_k^h u|^2\,\mathrm{d} x \le C\bigl(\|f\|_{L^2(\Omega)}^2 + \|u\|_{H^1(W)}^2\bigr).
$$

  由差分商的 $H^1$ 刻画，令 $h \to 0$ 立知 $\partial_k(\nabla u) \in L^2(V)$（$\forall k = 1, \dots, n$），即 $u \in H^2(V)$。最后再以一次 Caccioppoli 估计（在 (16.2) 中取 $v = \tilde{\zeta}^2 u$）将右端 $\|u\|_{H^1(W)}$ 进一步压低为 $\|f\|_{L^2(\Omega)} + \|u\|_{L^2(\Omega)}$ 即完证。 $\blacksquare$

> **注 16.4（边界 $H^2$ 正则性与边界局部拉直）**：
  若进一步假定 $\partial\Omega \in C^2$、$a_{ij} \in C^1(\overline{\Omega})$、$b_i, c \in L^\infty(\Omega)$、$f \in L^2(\Omega)$，则齐次 Dirichlet 弱解 $u \in H_0^1(\Omega)$ 具备全局正则性 $u \in H^2(\Omega)$，且满足 $\|u\|_{H^2(\Omega)} \le C\bigl(\|f\|_{L^2(\Omega)} + \|u\|_{L^2(\Omega)}\bigr)$。其核心技巧是**边界局部拉直**（flattening the boundary）：在边界点附近通过 $C^2$ 微分同胚 $\Phi$ 将 $\Omega$ 局部映至上半空间 $\mathbb{R}^n_+ = \{y_n > 0\}$（保持一致椭圆性与零边值条件 $u|_{y_n = 0} = 0$）。对切向方向 $k = 1, \dots, n-1$，切向差分商 $D_k^h u$ 仍保持零边值，故可照搬定理 16.3 证明所有切向与混合二阶导数 $\partial_{y_k}\nabla u \in L^2$；最后将变换后的低阶项并入右端 $\tilde{f} \in L^2$（同式 (16.2)），借原散度型方程 $-\sum_{i,j}\partial_{y_i}(\tilde{a}_{ij}\partial_{y_j} u) = \tilde{f}$ 将纯法向二阶导数代数解出：
  
$$
\begin{aligned}
\partial_{y_n}^2 u &= \frac{1}{\tilde{a}_{nn}}\Biggl(-\tilde{f} - \sum_{(i,j)\neq(n,n)} \tilde{a}_{ij}\partial_{y_i y_j} u \\
    &\quad - \sum_{i,j} (\partial_{y_i}\tilde{a}_{ij})\partial_{y_j} u\Biggr),
\end{aligned}
$$

  因一致椭圆性保证 $\tilde{a}_{nn} \ge \tilde{\theta} > 0$，右端已全部受 $L^2$ 控制，从而立刻导出 $\partial_{y_n}^2 u \in L^2$。再由紧边界有限覆盖与单位分解拼合即得全局 $H^2(\Omega)$ 估计。

反复对微分后的方程迭代定理 16.3（正则性自举，bootstrapping），配以第 15 章 Morrey 嵌入，立得：**若 $a_{ij}, b_i, c, f \in C^\infty(\Omega)$，则一切弱解均属 $C^\infty(\Omega)$。** 若要在古典 $C^k$ 范畴中获精确阶跃，则须进入 Hölder 空间（注意 $f \in C^0$ 并**不能**保证 $-\Delta u = f$ 的解属 $C^2$）：

> [!IMPORTANT] 定理 16.5（Schauder $C^{2,\alpha}$ 估计与 De Giorgi–Nash–Moser 定理）
> 设 $L$ 为 $\Omega \subset \mathbb{R}^n$ 上的一致椭圆算子（常数 $\theta, \Lambda$），$V \subset\subset \Omega$。
>
> 1. **Schauder 内部估计**：若 $\alpha \in (0, 1)$ 且 $a_{ij} \in C^{1,\alpha}(\Omega)$、$b_i, c, f \in C^{0,\alpha}(\Omega)$，则散度型方程的弱解满足 $u \in C^{2,\alpha}_{\mathrm{loc}}(\Omega)$ 且 $\|u\|_{C^{2,\alpha}(V)} \le C\bigl(\|f\|_{C^{0,\alpha}(\Omega)} + \|u\|_{C^0(\Omega)}\bigr)$（对非散度型方程 $-\sum a_{ij}\partial_i\partial_j u + \sum b_i\partial_i u + c u = f$ 的 $C^2(\Omega)$ 古典解，仅需 $a_{ij}, b_i, c, f \in C^{0,\alpha}(\Omega)$ 即可得同样的 $C^{2,\alpha}_{\mathrm{loc}}$ 正则性与内部估计）。
> 2. **De Giorgi–Nash–Moser 正则性与 Harnack 不等式**：即使系数 $a_{ij} \in L^\infty(\Omega)$ **仅有界可测而无任何连续性**，齐次散度型方程 $-\nabla\cdot(A\nabla u) = 0$ 的任意弱解 $u \in H^1(\Omega)$ 仍必属局部 Hölder 空间 $C^{0,\alpha}_{\mathrm{loc}}(\Omega)$（某 $\alpha = \alpha(n, \Lambda/\theta) \in (0, 1)$）；且一切**非负弱解**在连通紧子域 $V \subset\subset \Omega$ 上满足 **Harnack 不等式**
>
> $$
> \sup_{V} u \le C(n, \Lambda/\theta, V, \Omega)\,\inf_{V} u.
> $$

> **注 16.6（Hilbert 第 19 问题的解决与跨卷输出）**：
  De Giorgi 与 Nash 的正则性理论是解决**Hilbert 第 19 问题**的关键。以标量泛函 $\int_\Omega F(\nabla u)\,\mathrm{d} x$ 为例，设 $F$ 光滑且 $\theta I\preceq D^2F\preceq\Lambda I$。用差分商法可得极小元 $u\in H^2_{\mathrm{loc}}$，对 Euler–Lagrange 方程 $\nabla\cdot(\nabla F(\nabla u)) = 0$ 作方向求导，可知 $w = \partial_k u$ 满足散度型线性方程 $-\nabla\cdot\bigl(D^2 F(\nabla u)\nabla w\bigr) = 0$。此时系数 $A_{ij} = \partial_{p_i p_j}F(\nabla u)$ 起初仅属 $L^\infty$；De Giorgi–Nash–Moser 定理将 $w = \partial_k u$ 提升至 $C^{0,\alpha}$，从而使 $A_{ij} \in C^{0,\alpha}$，随后由散度型 Schauder 估计得 $w \in C^{1,\alpha}$（即 $u \in C^{2,\alpha}$），进而经由 Schauder 自举提升至 $C^\infty$。此外，本章椭圆正则性与 Fredholm 理论直接输出至**卷五第 17 章 Hodge 调和分解**以及**卷十第 9 章有限元方法**。

### 16.1.3 椭圆极值原理、Hopf 边界点引理与 Harnack 不等式

除了 $L^2$ 能量与 Sobolev 估计外，二阶椭圆方程还遵循另一套纯逐点几何定性理论——**极值原理**与 **Harnack 不等式**，它们直接给出古典解的唯一性、比较原理与非负解的定量刚性。本小节考察一般非散度型二阶一致椭圆算子

$$
Lu \coloneqq -\sum_{i,j=1}^{n} a_{ij}(x)\,\partial_{ij} u + \sum_{i=1}^{n} b_i(x)\,\partial_i u + c(x)\,u,
$$

其中 $a_{ij} = a_{ji}, b_i, c$ 在有界开集 $\Omega \subset \mathbb{R}^n$ 上有界，且一致椭圆：$\sum_{i,j=1}^n a_{ij}(x)\xi_i\xi_j \ge \theta|\xi|^2$（$\theta > 0$）。

> [!IMPORTANT] 定理 16.7（椭圆弱极值原理）
> 设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$u \in C^2(\Omega) \cap C(\overline{\Omega})$ 在 $\Omega$ 内满足 $Lu \le 0$（称 $u$ 为 $L$-次解）。
>
> 1. 若 $c \equiv 0$，则 $\max_{\overline{\Omega}} u = \max_{\partial\Omega} u$；
> 2. 若 $c \ge 0$，则 $\max_{\overline{\Omega}} u \le \max_{\partial\Omega} u^+$（其中 $u^+ \coloneqq \max(u, 0)$）。
>
>   对称地，若 $Lu \ge 0$ 且 $c \equiv 0$（或 $c \ge 0$），则 $\min_{\overline{\Omega}} u = \min_{\partial\Omega} u$（或 $\min_{\overline{\Omega}} u \ge -\max_{\partial\Omega} u^-$）。特别地，当 $c \ge 0$ 时，Dirichlet 边值问题 $Lu = f,\; u|_{\partial\Omega} = g$ 至多存在一个古典解。

**证明.** **(1)** 先考虑严格不等式 $Lu < 0$ 的情形。若 $u$ 在内点 $x_0 \in \Omega$ 达到最大值，则 $\nabla u(x_0) = 0$ 且 Hessian 矩阵 $D^2 u(x_0) \preceq 0$。由于实对称矩阵 $A(x_0) = (a_{ij}(x_0)) \succeq \theta I \succ 0$，取正交阵 $O$ 将 $A(x_0)$ 对角化为 $\operatorname{diag}(\mu_1, \dots, \mu_n)$（$\mu_k \ge \theta > 0$），令 $H = O^\top D^2 u(x_0) O \preceq 0$（对角元 $h_{kk} \le 0$），则
  
$$
Lu(x_0) = -\operatorname{tr}\bigl(A(x_0) D^2 u(x_0)\bigr) = -\sum_{k=1}^{n} \mu_k h_{kk} \ge 0,
$$

  与 $Lu(x_0) < 0$ 矛盾，故最大值必在 $\partial\Omega$ 上取达。对一般情形 $Lu \le 0$（$c \equiv 0$），取常数 $\lambda > \|b_1\|_\infty / \theta$ 并对任意 $\varepsilon > 0$ 构造辅助函数 $v_\varepsilon(x) \coloneqq u(x) + \varepsilon e^{\lambda x_1}$。直接计算得
  
$$
\begin{aligned}
Lv_\varepsilon(x) &= Lu(x) + \varepsilon e^{\lambda x_1}\bigl(-\lambda^2 a_{11}(x) + \lambda b_1(x)\bigr) \\
    &\le \varepsilon e^{\lambda x_1}\bigl(-\theta\lambda^2 + \|b_1\|_\infty \lambda\bigr) < 0.
\end{aligned}
$$

  由严格情形得 $\max_{\overline{\Omega}} v_\varepsilon = \max_{\partial\Omega} v_\varepsilon$。令 $\varepsilon \to 0^+$，由 $\overline{\Omega}$ 有界立得 $\max_{\overline{\Omega}} u = \max_{\partial\Omega} u$。

  **(2)** 记正集 $\Omega^+ \coloneqq \{x \in \Omega \mid u(x) > 0\}$。若 $\Omega^+ = \emptyset$ 则 $u \le 0$，结论平凡；否则在开集 $\Omega^+$ 上因 $c \ge 0$ 与 $u > 0$，记主部加一阶项 $L_0 u \coloneqq Lu - cu$，有 $L_0 u = Lu - cu \le 0$。对 $L_0$ 在 $\Omega^+$ 上应用 (1) 得 $\max_{\overline{\Omega^+}} u = \max_{\partial\Omega^+} u$。由于 $\partial\Omega^+ \subseteq \partial\Omega \cup \{x \in \Omega \mid u(x) = 0\}$，故 $\max_{\partial\Omega^+} u \le \max_{\partial\Omega} u^+$，证毕。 $\blacksquare$

弱极值原理只排除了“严格高于边界”的内点极大值，尚未排除非常值次解在内部达到与边界相同的最大值。跨越弱极值到强极值的桥梁是精细的障碍函数估计——**Hopf 边界点引理**：

> [!IMPORTANT] 引理 16.8（Hopf 边界点引理（Hopf's Lemma））
> 设 $B = B_R(y) \subset \mathbb{R}^n$ 为开球，$u \in C^2(B) \cap C^1(\overline{B})$ 满足 $Lu \le 0$ 于 $B$（其中 $c \ge 0$）。假设在边界点 $x_0 \in \partial B$ 处有 $u(x_0) > u(x)$（$\forall x \in B$），且满足以下二者之一：$c \equiv 0$，或 $u(x_0) \ge 0$。则 $u$ 在 $x_0$ 处沿单位外法向 $\nu = (x_0 - y)/R$ 的法向导数严格为正：
>
> $$
> \frac{\partial u}{\partial\nu}(x_0) > 0.
> $$

**证明.** 在球壳环形域 $A \coloneqq B_R(y) \setminus \overline{B}_{R/2}(y)$ 上构造径向障碍函数
  
$$
v(x) \coloneqq e^{-\alpha |x - y|^2} - e^{-\alpha R^2} \qquad (\alpha > 0 \text{ 待定}).
$$

  记 $r = |x - y| \in (R/2, R)$。直接计算偏导 $\partial_i v = -2\alpha(x_i - y_i)e^{-\alpha r^2}$ 与 $\partial_{ij} v = \bigl(4\alpha^2(x_i-y_i)(x_j-y_j) - 2\alpha\delta_{ij}\bigr)e^{-\alpha r^2}$，代入 $L$ 并利用一致椭圆性与 $c e^{-\alpha R^2} \ge 0$：
  
$$
\begin{aligned}
Lv(x) &= e^{-\alpha r^2}\Biggl(-4\alpha^2\sum_{i,j} a_{ij}(x_i-y_i)(x_j-y_j) \\
          &\quad + 2\alpha\sum_{i} a_{ii} - 2\alpha\sum_{i} b_i(x_i-y_i) + c\Biggr) - c e^{-\alpha R^2} \\
          &\le e^{-\alpha r^2}\Bigl(-\alpha^2 \theta R^2 \\
          &\quad + 2\alpha\bigl(\|\operatorname{tr} A\|_\infty + R\|b\|_\infty\bigr) + \|c\|_\infty\Bigr).
\end{aligned}
$$

  选取充分大的 $\alpha > 0$ 使右端括号恒为负，即在 $A$ 上处处 $Lv < 0$。

  现在对参数 $\varepsilon > 0$ 考虑辅助函数 $w(x) \coloneqq u(x) - u(x_0) + \varepsilon v(x)$ 于 $A$ 上。由条件（$c \equiv 0$ 或 $c \ge 0$ 且 $u(x_0) \ge 0$）得 $L(u - u(x_0)) = Lu - c u(x_0) \le 0$，从而 $Lw = L(u - u(x_0)) + \varepsilon Lv < 0$ 于 $A$。检查环形域 $\partial A = \partial B_R(y) \cup \partial B_{R/2}(y)$ 上的边值：
  
- 在外球面 $\partial B_R(y)$ 上，$v = 0$ 且 $u \le u(x_0)$，故 $w \le 0$；
- 在紧内球面 $\partial B_{R/2}(y) \subset B$ 上，因连续函数 $u(x) - u(x_0) < 0$，其最大值 $-m < 0$，取充分小 $\varepsilon > 0$ 使 $\varepsilon \max_{\partial B_{R/2}} v \le m$，即保证 $w \le 0$ 于 $\partial B_{R/2}(y)$。

  由弱极值原理（定理 16.7(2)）知 $w \le 0$ 遍及整个 $A$。又因 $w(x_0) = 0$，沿外法向必有 $\frac{\partial w}{\partial\nu}(x_0) \ge 0$，移项即得
  
$$
\begin{aligned}
\frac{\partial u}{\partial\nu}(x_0)
    &\ge -\varepsilon\frac{\partial v}{\partial\nu}(x_0) \\
    &= 2\varepsilon\alpha R\, e^{-\alpha R^2} > 0. \qedhere
\end{aligned}
$$ $\blacksquare$

> [!IMPORTANT] 定理 16.9（椭圆强极值原理）
> 设 $\Omega \subset \mathbb{R}^n$ 为**连通**开集，$u \in C^2(\Omega)$ 满足 $Lu \le 0$（$c \ge 0$）。若 $u$ 在某内点 $x_0 \in \Omega$ 达到全局最大值 $M \coloneqq \sup_\Omega u$，且 $c \equiv 0$ 或 $M \ge 0$，则 $u \equiv M$ 在整个 $\Omega$ 上恒为常数。

**证明.** 令最大值点集 $E \coloneqq \{x \in \Omega \mid u(x) = M\}$，显然 $E$ 非空且在 $\Omega$ 中相对闭。反证假设 $E \subsetneq \Omega$。因 $\Omega$ 连通，必存在点 $z \in \Omega \setminus E$ 满足 $r \coloneqq \operatorname{dist}(z, E) < \operatorname{dist}(z, \partial\Omega)$（取 $\Omega \setminus E$ 中充分靠近 $\partial E \cap \Omega$ 的点即可）。由此构造完全含于 $\Omega$ 内的开球 $B \coloneqq B_r(z) \subset\subset \Omega$：球内处处满足 $u(x) < M$，而球面 $\partial B$ 上至少存在一点 $p \in \partial B \cap E$ 使得 $u(p) = M$。在球 $B$ 与边界点 $p$ 上调用 Hopf 引理（引理 16.8），得 $\frac{\partial u}{\partial\nu}(p) > 0$。然而 $p \in \Omega$ 是 $u$ 的内点最大值，必然满足 $\nabla u(p) = 0$，矛盾。故 $E = \Omega$，即 $u \equiv M$。 $\blacksquare$

强极值原理定性断言：连通域上的非负调和（或椭圆）解只要在某内点为零，就必处处为零。下面的 **Harnack 不等式**将这一定性结论精确量化，给出非负解在紧子域上极值的常数比例控制：

> [!IMPORTANT] 定理 16.10（椭圆与抛物 Harnack 不等式）
> 1. **调和与椭圆 Harnack 不等式**：设 $u \in C^2(\Omega)$ 为连通开集 $\Omega \subset \mathbb{R}^n$ 上的非负调和函数（$-\Delta u = 0,\; u \ge 0$）。对任意连通紧子域 $V \subset\subset \Omega$，存在仅依赖 $n, V, \Omega$ 的常数 $C > 0$ 使
>
> $$
> \sup_{V} u \le C\,\inf_{V} u.
> $$
>
>     （对一般一致椭圆方程，散度型有界系数情形即定理 16.5(2) 的 Moser Harnack 不等式，非散度型有界系数情形则为第 17 章的 Krylov–Safonov Harnack 不等式。）
> 2. **抛物 Harnack 不等式（时间滞后结构）**：设 $u(x, t) = (K_t * g)(x)$ 为全空间热方程 $u_t - \Delta u = 0$ 对应非负初值 $g \ge 0$ 的解（见第 16.3 节式 (16.7)）。则对任意空间点 $x, y \in \mathbb{R}^n$ 与严格递增时刻 $0 < t_1 < t_2$，成立精确全局抛物 Harnack 不等式：
>
> $$
> u(x, t_1) \le \left(\frac{t_2}{t_1}\right)^{n/2} \exp\!\left(\frac{|x - y|^2}{4(t_2 - t_1)}\right) u(y, t_2).
> $$
>
>     一般地，Moser 抛物 Harnack 定理断言：对有界连通域 $\Omega$ 上一致抛物方程 $u_t - \nabla\cdot(A\nabla u) = 0$ 的任意非负弱解及 $V \subset\subset \Omega$、$0 < t_1 < t_2 \le T$，均有 $\sup_{V} u(\cdot, t_1) \le C(n, \theta, \Lambda, V, \Omega, t_1, t_2)\inf_{V} u(\cdot, t_2)$，其中常数分别依赖扩散上下界 $\theta$ 与 $\Lambda$ 而非仅依赖椭圆比 $\Lambda/\theta$。

**证明.** **(1)** 先对球 $B_R(x_0) \subset\subset \Omega$ 证明局部尖锐界。任取 $x, y \in B_{R/4}(x_0)$，由三角不等式有包含关系 $B_{R/4}(x) \subset B_{3R/4}(y) \subset B_R(x_0)$。对调和函数调用球平均值性质并利用非负性 $u \ge 0$：
  
$$
u(x) = \overline{\int}_{B_{R/4}(x)} u\,\mathrm{d} z
    \le \frac{|B_{3R/4}(y)|}{|B_{R/4}(x)|} \overline{\int}_{B_{3R/4}(y)} u\,\mathrm{d} z
    = 3^n u(y).
$$

  对一般连通紧子域 $V \subset\subset \Omega$，取 $r < \frac{1}{4}\operatorname{dist}(V, \partial\Omega)$，用有限个半径为 $r$ 的开球 $\{B_r(x_k)\}_{k=1}^N$ 覆盖 $V$（满足 $B_{4r}(x_k) \subset\subset \Omega$）。因 $V$ 连通，任意两点 $p, q \in V$ 可由至多 $N$ 个相邻两球相交的球链连接，沿链逐球叠乘因子 $3^n$ 即得 $u(p) \le 3^{nN} u(q)$。

  **(2)** 设 $0 < t_1 < t_2$，记 $\delta \coloneqq (t_2 - t_1)/t_1 > 0$，则 $1 + \delta = t_2 / t_1$ 且 $1 + \delta^{-1} = t_2 / (t_2 - t_1)$。对任意 $x, y, z \in \mathbb{R}^n$，将 $y - z = (x - z) + (y - x)$ 展开并应用 Cauchy–Schwarz 与 Young 不等式 $2a\cdot b \le \delta|a|^2 + \delta^{-1}|b|^2$：
  
$$
|y - z|^2 \le (1 + \delta)|x - z|^2 + (1 + \delta^{-1})|x - y|^2
    = \frac{t_2}{t_1}|x - z|^2 + \frac{t_2}{t_2 - t_1}|x - y|^2.
$$

  两边同除以 $4t_2$ 后取负指数，并乘以 $(4\pi t_1)^{-n/2} = (t_2/t_1)^{n/2}(4\pi t_2)^{-n/2}$，得到热核的逐点比较界：
  
$$
K_{t_1}(x - z) \le \left(\frac{t_2}{t_1}\right)^{n/2} \exp\!\left(\frac{|x - y|^2}{4(t_2 - t_1)}\right) K_{t_2}(y - z).
$$

  因 $g(z) \ge 0$，两边关于 $z \in \mathbb{R}^n$ 与 $g(z)\,\mathrm{d} z$ 积分即证结论。 $\blacksquare$

> **注 16.11（抛物时间滞后的必然性与 Li–Yau 微分 Harnack 估计）**：
  定理 16.10(2) 中时间严格滞后 $t_1 < t_2$ 不可省略：同一时刻 $t_1 = t_2 = t$ 下，热核自身即给出 $\sup_{|x|\le 1} K_t(x) / \inf_{|x|\le 1} K_t(x) = e^{1/(4t)} \to +\infty$（$t \to 0^+$），不存在与 $t$ 无关的同刻 Harnack 常数。进一步地，对正热解沿路径积分 **Li–Yau 微分 Harnack 不等式** $\frac{|\nabla u|^2}{u^2} - \frac{u_t}{u} \le \frac{n}{2t}$ 即可直接导出上述精确抛物 Harnack 常数，这一思想也是卷五 Ricci 流与几何分析中热核估计的核心引擎。

## 16.2 二阶双曲波动方程：能量守恒、有限传播速度与 Huygens 原理

考察 $\mathbb{R}^n \times (0, \infty)$ 上波速为 $c > 0$ 的线性波动方程初值问题

$$
u_{tt} - c^2 \Delta u = f, \qquad u(x, 0) = g(x),\quad u_t(x, 0) = h(x). \tag{16.3}
$$

### 16.2.1 双曲能量守恒与有限传播速度

定义时刻 $t$ 的总机械能（动能 $+$ 弹性势能）：

$$
E(t) \coloneqq \frac{1}{2}\int_{\mathbb{R}^n} \bigl(u_t(x, t)^2 + c^2 |\nabla u(x, t)|^2\bigr)\,\mathrm{d} x.
$$

对充分衰减（如紧支）的 $C^2$ 解求时间导数并分部积分，立刻获得精确能量恒等式：

$$
E'(t) = \int_{\mathbb{R}^n} u_t\bigl(u_{tt} - c^2\Delta u\bigr)\,\mathrm{d} x = \int_{\mathbb{R}^n} f\,u_t\,\mathrm{d} x.
$$

特别地，自由波（$f \equiv 0$）满足严格的**能量守恒** $E(t) \equiv E(0)$；对非齐次波，由 Cauchy–Schwarz 得 $E'(t) \le \sqrt{2}\|f(\cdot, t)\|_{L^2}\sqrt{E(t)}$，积分即得双曲能量估计 $\sqrt{E(t)} \le \sqrt{E(0)} + \frac{1}{\sqrt{2}}\int_0^t \|f(\cdot, s)\|_{L^2}\,\mathrm{d} s$。进一步将积分域限制在特征光锥截面上，上述能量方法即可导出有限传播速度：

> [!IMPORTANT] 定理 16.12（波动方程的有限传播速度）
> 固定观测时空点 $(x_0, t_0) \in \mathbb{R}^n \times (0, \infty)$，定义向后**特征依赖光锥**
>
> $$
> C(x_0, t_0) \coloneqq \bigl\{(x, t) \in \mathbb{R}^n \times [0, t_0] \;\big|\; |x - x_0| \le c(t_0 - t)\bigr\}.
> $$
>
>   设 $u \in C^2(\mathbb{R}^n \times [0, \infty))$ 满足齐次波动方程 $u_{tt} - c^2\Delta u = 0$。若初值在底面球内恒为零：$g = h \equiv 0$ 于 $B_{c t_0}(x_0)$，则 $u \equiv 0$ 在整个特征光锥 $C(x_0, t_0)$ 上恒成立。

**证明.** 对 $t \in [0, t_0)$，记缩小球 $B_t \coloneqq B(x_0, c(t_0 - t))$（半径 $R(t) = c(t_0 - t)$ 以速率 $-c$ 收缩），定义截面局部能量
  
$$
e(t) \coloneqq \frac{1}{2}\int_{B_t} \bigl(u_t(x, t)^2 + c^2|\nabla u(x, t)|^2\bigr)\,\mathrm{d} x \ge 0.
$$

  按移动边界球面积分求导法则（$R'(t) = -c$）并利用散度定理，记 $\nu$ 为 $\partial B_t$ 单位外法向量：
  
$$
\begin{aligned}
e'(t) &= \int_{B_t} \bigl(u_t u_{tt} + c^2 \nabla u \cdot \nabla u_t\bigr)\,\mathrm{d} x
           - \frac{c}{2}\int_{\partial B_t} \bigl(u_t^2 + c^2|\nabla u|^2\bigr)\,\mathrm{d} S \\
          &= \int_{B_t} u_t\underbrace{(u_{tt} - c^2\Delta u)}_{=\,0}\,\mathrm{d} x
           + \int_{\partial B_t} \left[c^2 u_t \frac{\partial u}{\partial\nu}
           - \frac{c}{2}\bigl(u_t^2 + c^2|\nabla u|^2\bigr)\right]\mathrm{d} S.
\end{aligned}
$$

  在球面 $\partial B_t$ 的每一点，由 Cauchy–Schwarz 与算术–几何均值不等式（注意到 $c^2|u_t|\,|\nabla u| = c \cdot |u_t| \cdot (c|\nabla u|)$）：
  
$$
c^2 u_t \frac{\partial u}{\partial\nu} \le c^2 |u_t|\,|\nabla u| \le \frac{c}{2}\bigl(u_t^2 + c^2|\nabla u|^2\bigr).
$$

  于是球面积分被积函数处处非正，迫使 $e'(t) \le 0$ 对一切 $t \in [0, t_0)$ 成立。结合初值条件 $e(0) = 0$ 与非负性 $e(t) \ge 0$，必有 $e(t) \equiv 0$，即光锥内处处 $u_t \equiv 0$ 且 $\nabla u \equiv 0$；再由底面 $u(\cdot, 0) \equiv 0$ 即证 $u \equiv 0$ 遍及整个 $C(x_0, t_0)$。 $\blacksquare$

由此立知：紧支初值的扰动在时刻 $t$ 不可能传播到距初始支集超过 $ct$ 的区域外，且解在 $(x_0, t_0)$ 处的值仅取决于球 $B_{ct_0}(x_0)$ 内的初值数据；同时无须无穷远衰减假设即可由线性叠加导出解的唯一性。

### 16.2.2 d'Alembert、Kirchhoff 公式与奇偶维 Huygens 原理

在 $n = 1$ 维中，算子直接沿两条特征线 $x \pm ct = \text{const}$ 因子分解为 $(\partial_t - c\partial_x)(\partial_t + c\partial_x)u = 0$，逐次积分立得 **d'Alembert 公式**：

$$
u(x, t) = \frac{1}{2}\bigl(g(x + ct) + g(x - ct)\bigr) + \frac{1}{2c}\int_{x - ct}^{x + ct} h(y)\,\mathrm{d} y. \tag{16.4}
$$

在 $n = 3$ 维中，对任意固定中心 $x \in \mathbb{R}^3$ 引入球面平均值 $M_u(x, r, t) \coloneqq \overline{\int}_{\partial B_r(x)} u(y, t)\,\mathrm{d} S(y)$。由球坐标径向 Laplacian $\Delta_r = \partial_r^2 + \frac{2}{r}\partial_r$，直接计算得 **Euler–Poisson–Darboux 方程** $\partial_t^2(r M_u) = c^2 \partial_r^2(r M_u)$。把 $r M_u$ 奇延拓至 $r < 0$ 并调用一维 d'Alembert 公式 (16.4)，令 $r \to 0^+$ 立刻导出三维 **Kirchhoff 球面平均公式**：

$$
u(x, t) = \partial_t\!\left(t \overline{\int}_{\partial B_{ct}(x)} g(y)\,\mathrm{d} S(y)\right)
  + t \overline{\int}_{\partial B_{ct}(x)} h(y)\,\mathrm{d} S(y). \tag{16.5}
$$

对比三维公式 (16.5) 与二维（由三维通过 Hadamard 降维法导出，见习题 16.3），可观察到奇偶维数之间的显著差异——**强 Huygens 原理**：

- **三维（及一切奇数维 $n \ge 3$）**：式 (16.5) 仅在**空心球面** $\partial B_{ct}(x)$ 上积分，因此声波与光脉冲既有清晰的前沿又有清晰的后沿，波前掠过后即恢复静止。
- **二维（及一切偶数维）**：将 $x_3$ 方向无关的二维初值代入三维球面平均并投影到圆盘，得到在**实心圆盘** $B_{ct}(x)$ 上带奇异权 $(c^2 t^2 - |y - x|^2)^{-1/2}$ 的 Poisson 积分，因此扰动前锋掠过处仍持续存在衰减余波。

## 16.3 抛物热传导方程、极值原理与 Hille–Yosida 半群

### 16.3.1 Fourier 变换导出热核、瞬时平滑与逆时间病态性

考察 $\mathbb{R}^n \times (0, \infty)$ 上的热传导方程初值问题

$$
u_t - \Delta u = 0, \qquad u(x, 0) = g(x). \tag{16.6}
$$

按全卷统一的 Fourier 变换约定 $\widehat{f}(\xi) = \int_{\mathbb{R}^n} f(x) e^{-2\pi i x\cdot\xi}\,\mathrm{d} x$（见第 9 章），空间求导化为乘法 $\widehat{\Delta u}(\xi) = -4\pi^2|\xi|^2 \widehat{u}(\xi)$，从而热方程在频率空间蜕变为可逐点求解的常微分方程 $\partial_t\widehat{u}(t, \xi) = -4\pi^2|\xi|^2 \widehat{u}(t, \xi)$：

$$
\widehat{u}(t, \xi) = e^{-4\pi^2 t |\xi|^2}\,\widehat{g}(\xi) \qquad (t > 0).
$$

调用高斯函数的精确 Fourier 逆变换 $\int_{\mathbb{R}^n} e^{-\pi a|\xi|^2} e^{2\pi i x\cdot\xi}\,\mathrm{d}\xi = a^{-n/2} e^{-\pi|x|^2/a}$（取 $a = 4\pi t$），卷积定理立即交付热方程基本解——**热核**（heat kernel）：

$$
u(x, t) = (K_t * g)(x) = \int_{\mathbb{R}^n} K_t(x - y)\,g(y)\,\mathrm{d} y, \qquad
  K_t(x) \coloneqq \frac{1}{(4\pi t)^{n/2}}\,e^{-\frac{|x|^2}{4t}}. \tag{16.7}
$$

热核 $K_t$ 同时满足总质量守恒 $\int_{\mathbb{R}^n} K_t(x)\,\mathrm{d} x = 1$、严格正性 $K_t > 0$ 与卷积半群律 $K_s * K_t = K_{s+t}$（对应卷七第 1、3 章独立高斯增量方差可加性），由此直接看出热扩散的两项基本特征：

1. **瞬时无穷次光滑效应**：因为对任何固定 $t > 0$ 都有 $K_t \in \mathcal{S}(\mathbb{R}^n)$，纵使初值 $g \in L^1(\mathbb{R}^n)$ 处处不连续，卷积 $u(\cdot, t) = K_t * g$ 在任意微小正时刻 $t > 0$ 即属于 $C^\infty(\mathbb{R}^n)$（且为实解析函数）。
2. **无限传播速度**：若 $g \ge 0$ 紧支且非恒零，因 $K_t(x - y) > 0$ 遍及全空间，对任意 $t > 0$ 无论多远均有 $u(x, t) > 0$，即扰动以无限速度传播至全空间。

> [!WARNING] 热传导方程的逆时间 Hadamard 病态性
> 瞬时平滑是不可逆的。在环面 $\mathbb{T} = \mathbb{R}/\mathbb{Z}$ 上考察频率为 $k \in \mathbb{N}$ 的终值扰动 $u_k(x, T) = k^{-(m+1)}\sin(2\pi k x)$（其 $C^m$ 范数随 $k \to \infty$ 趋于零）。若试图由终值 $u(x, T)$ 反推初值 $u(x, 0)$（即求解逆热方程），则模态 $k$ 的振幅将被指数级放大
>
> $$
> \|u_k(\cdot, 0)\|_\infty = e^{4\pi^2 k^2 T}\,\|u_k(\cdot, T)\|_\infty.
> $$
>
>   即使 $T = 10^{-3}$、$k = 20$，截断误差也会被放大 $e^{1.6\pi^2} \approx 7.2 \times 10^6$ 倍；当 $k \to \infty$ 时连续依赖性完全丧失——这也是逆问题与图像去模糊需要 Tikhonov 正则化（卷十第 9 章）的根本原因。

### 16.3.2 抛物极值原理

设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$T > 0$，记时空柱体 $U_T \coloneqq \Omega \times (0, T]$ 及其**抛物边界**（底面与侧面，不含顶盖）：

$$
\Gamma_T \coloneqq \overline{U}_T \setminus U_T = \bigl(\Omega \times \{0\}\bigr) \cup \bigl(\partial\Omega \times [0, T]\bigr).
$$

> [!IMPORTANT] 定理 16.13（抛物弱极值原理）
> 设 $u \in C^{2,1}(U_T) \cap C(\overline{U}_T)$ 满足热传导不等式 $u_t - \Delta u \le 0$ 于 $U_T$（即次热函数）。则 $u$ 在闭柱体上的最大值必在抛物边界上取达：
>
> $$
> \max_{\overline{U}_T} u = \max_{\Gamma_T} u.
> $$
>
>   特别地，有界域上的热传导初边值问题古典解唯一，且对初边值扰动满足 $L^\infty$ 压缩稳定性 $\|u_1 - u_2\|_{L^\infty(U_T)} \le \|u_1 - u_2\|_{L^\infty(\Gamma_T)}$。

**证明.** 任取 $\varepsilon > 0$，构造严格扰动函数 $v_\varepsilon(x, t) \coloneqq u(x, t) - \varepsilon t \in C^{2,1}(U_T) \cap C(\overline{U}_T)$。直接计算得
  
$$
\partial_t v_\varepsilon - \Delta v_\varepsilon = (u_t - \Delta u) - \varepsilon \le -\varepsilon < 0 \qquad (\forall (x, t) \in U_T).
$$

  因 $\overline{U}_T$ 紧致，$v_\varepsilon$ 必在某点 $(x_0, t_0) \in \overline{U}_T$ 取达最大值。断言 $(x_0, t_0) \in \Gamma_T$。反证假设 $(x_0, t_0) \in U_T = \Omega \times (0, T]$：
  
- 因为 $x_0 \in \Omega$ 是空间开集内点，函数 $x \mapsto v_\varepsilon(x, t_0)$ 在 $x_0$ 取极大值，故 Hessian 矩阵 $D_x^2 v_\varepsilon(x_0, t_0) \preceq 0$，从而迹 $\Delta v_\varepsilon(x_0, t_0) \le 0$；
- 若 $t_0 \in (0, T)$，则 $\partial_t v_\varepsilon(x_0, t_0) = 0$；若 $t_0 = T$（顶盖），由左差商非负可知 $\partial_t v_\varepsilon(x_0, T) \ge 0$。

  无论哪种情形均有 $\partial_t v_\varepsilon(x_0, t_0) - \Delta v_\varepsilon(x_0, t_0) \ge 0$，与先前严格小于 $0$ 矛盾。因此 $\max_{\overline{U}_T} v_\varepsilon = \max_{\Gamma_T} v_\varepsilon \le \max_{\Gamma_T} u$。于是对一切 $(x, t) \in \overline{U}_T$ 有 $u(x, t) \le \max_{\Gamma_T} u + \varepsilon T$，令 $\varepsilon \to 0^+$ 即得证。将结论同时应用于 $w = u_1 - u_2$ 与 $-w$ 立得唯一性与 $L^\infty$ 压缩稳定界。 $\blacksquare$

### 16.3.3 Banach 空间 $C_0$-半群与 Hille–Yosida 生成元定理

如何将第 14 章有限维矩阵指数 $e^{tA}$ 统一推广至热方程、波方程乃至随机 Markov 过程等无穷维线性演化方程 $u'(t) = A u(t)$？由于微分算子 $A = \Delta$ 无界，算子指数无法按算子范数级数收敛（$t \mapsto e^{t\Delta}$ 并不*一致连续*），正确框架是**强连续单参数半群**：

> [!NOTE] 定义 16.14（$C_0$-半群与无穷小生成元）
> 设 $X$ 为 Banach 空间。有界线性算子族 $\{T(t)\}_{t \ge 0} \subset \mathcal{B}(X)$ 称为**强连续（$C_0$-）半群**，若满足：
>
> 1. $T(0) = I$，且满足半群律 $T(t + s) = T(t)T(s)$（$\forall t, s \ge 0$）；
> 2. **强连续性**：对每个固定向量 $x \in X$，$\lim_{t \to 0^+} \|T(t)x - x\|_X = 0$。
>
>   若还对一切 $t \ge 0$ 满足 $\|T(t)\|_{\mathcal{B}(X)} \le 1$，称其为**压缩 $C_0$-半群**。定义其**无穷小生成元** $A : D(A) \subseteq X \to X$ 为
>
> $$
> D(A) \coloneqq \left\{x \in X \;\middle|\; \lim_{t \to 0^+} \frac{T(t)x - x}{t} \text{ 在 } X \text{ 中存在}\right\}, \quad
>     Ax \coloneqq \lim_{t \to 0^+} \frac{T(t)x - x}{t}.
> $$

对每个 $x \in D(A)$，轨道 $u(t) = T(t)x$ 满足 $u \in C^1([0, \infty), X)$ 且 $u'(t) = Au(t) = T(t)Ax$；而对 $x \notin D(A)$，$T(t)x$ 仅为连续广义解（对非齐次方程 $u' = Au + g$，Duhamel 积分 $u(t) = T(t)x_0 + \int_0^t T(t-s)g(s)\,\mathrm{d} s$ 给出**温和解**（mild solution））。究竟哪些无界算子 $A$ 能生成良定义压缩 $C_0$-半群？Hille–Yosida 定理给出了完整刻画：

> [!IMPORTANT] 定理 16.15（Hille–Yosida 生成元定理）
> 设 $X$ 为 Banach 空间。线性算子 $A : D(A) \subseteq X \to X$ 是某个**压缩 $C_0$-半群** $\{T(t)\}_{t \ge 0}$ 的无穷小生成元，当且仅当：
>
> 1. $A$ 是**闭算子**且定义域 $D(A)$ 在 $X$ 中**稠密**；
> 2. 全体正实数 $\lambda > 0$ 均落入预解集 $\rho(A)$，且预解算子 $R(\lambda, A) \coloneqq (\lambda I - A)^{-1} \in \mathcal{B}(X)$ 满足
>
> $$
> \bigl\|(\lambda I - A)^{-1}\bigr\|_{\mathcal{B}(X)} \le \frac{1}{\lambda}, \qquad \forall \lambda > 0.
> $$
>
>   （对一般满足 $\|T(t)\| \le M e^{\omega t}$ 的 $C_0$-半群，条件 (2) 推广为对一切 $\lambda > \omega$ 与 $m \in \mathbb{N}$ 有 $\|R(\lambda, A)^m\| \le M(\lambda - \omega)^{-m}$。）

**核心证明骨架（Laplace 预解与 Yosida 逼近）.** **必要性（由半群推预解）**：设 $A$ 生成压缩 $C_0$-半群 $\{T(t)\}$。对任意 $\lambda > 0$ 与 $x \in X$，因 $\|e^{-\lambda t}T(t)x\| \le e^{-\lambda t}\|x\|$，Bochner 积分（Laplace 变换）
  
$$
R_\lambda x \coloneqq \int_0^\infty e^{-\lambda t}\,T(t)x\,\mathrm{d} t
$$

  绝对收敛，且立得关键界 $\|R_\lambda x\| \le \int_0^\infty e^{-\lambda t}\|x\|\,\mathrm{d} t = \lambda^{-1}\|x\|$。利用半群律直接计算差商：
  
$$
\begin{aligned}
\frac{T(h) - I}{h} R_\lambda x
    &= \frac{e^{\lambda h} - 1}{h} \int_h^\infty e^{-\lambda s}T(s)x\,\mathrm{d} s \\
    &\quad - \frac{1}{h}\int_0^h e^{-\lambda s}T(s)x\,\mathrm{d} s
    \xrightarrow{h \to 0^+} \lambda R_\lambda x - x.
\end{aligned}
$$

  由此立知 $R_\lambda x \in D(A)$ 且 $(\lambda I - A)R_\lambda x = x$；对 $x \in D(A)$ 同理得 $R_\lambda(\lambda I - A)x = x$，即 $R_\lambda = (\lambda I - A)^{-1}$ 且 $\|(\lambda I - A)^{-1}\| \le \lambda^{-1}$。此外由 $x_h = \frac{1}{h}\int_0^h T(s)x\,\mathrm{d} s \in D(A)$ 与 $x_h \to x$ 证得 $D(A)$ 稠密，而预解有界蕴含 $A$ 闭。

  **充分性**（Yosida 逼近构造半群）：设 (1)–(2) 成立。对大参数 $\lambda > 0$，引入有界 **Yosida 逼近算子**
  
$$
A_\lambda \coloneqq \lambda A R(\lambda, A) = \lambda^2 R(\lambda, A) - \lambda I \in \mathcal{B}(X).
$$

  因 $A_\lambda$ 有界，指数半群 $T_\lambda(t) \coloneqq e^{t A_\lambda}$ 良定义且自动满足压缩界：
  
$$
\bigl\|e^{t A_\lambda}\bigr\| = e^{-\lambda t}\bigl\|e^{t\lambda^2 R(\lambda, A)}\bigr\|
    \le e^{-\lambda t} \exp\!\bigl(t\lambda^2 \|R(\lambda, A)\|\bigr) \le e^{-\lambda t} e^{\lambda t} = 1.
$$

  由 $\lambda R(\lambda, A)x - x = R(\lambda, A)Ax \to 0$（对 $x \in D(A)$）与一致有界性，得强收敛 $\lambda R(\lambda, A) \to I$，进而对一切 $x \in D(A)$ 有 $A_\lambda x = \lambda R(\lambda, A)Ax \to Ax$。因为 $A_\lambda, A_\mu$ 彼此可交换，中值不等式给出 $\|T_\lambda(t)x - T_\mu(t)x\| \le t\|A_\lambda x - A_\mu x\| \to 0$，从而对稠密子集 $D(A)$（并由一致压缩性延拓至全空间 $X$），极限 $T(t)x \coloneqq \lim_{\lambda\to+\infty} T_\lambda(t)x$ 在紧时间区间上一致存在，构成压缩 $C_0$-半群。记其生成元为 $G$。对 $x\in D(A)$，在 $T_\lambda(t)x-x=\int_0^t T_\lambda(s)A_\lambda x\,\mathrm{d} s$ 中取极限得 $T(t)x-x=\int_0^t T(s)Ax\,\mathrm{d} s$，故 $G$ 延拓 $A$。因 $I-A$ 满射而 $I-G$ 单射，必有 $G=A$。 $\blacksquare$

在实操中，**Lumer–Phillips 定理**把 Hille–Yosida 化为更易用能量估计检验的**极大耗散（$m$-dissipative）判准**：闭稠定算子 $A$ 生成压缩 $C_0$-半群，当且仅当 $\lambda\|x\| \le \|(\lambda I - A)x\|$（$\forall \lambda > 0, x \in D(A)$）且对某一个 $\lambda_0 > 0$ 有 $\operatorname{im}(\lambda_0 I - A) = X$（例如 $L^2(\mathbb{R}^n)$ 上 $A = \Delta,\; D(A) = H^2(\mathbb{R}^n)$ 分部积分立得 $\|(\lambda I - \Delta)u\|_2^2 = \lambda^2\|u\|_2^2 + 2\lambda\|\nabla u\|_2^2 + \|\Delta u\|_2^2 \ge \lambda^2\|u\|_2^2$）。注意对比：热方程只生成不可逆的压缩半群 $e^{t\Delta}$，而波方程与 Schrödinger 方程通过第 12 章 Stone 定理生成时间双向可逆的 $C_0$-酉群。Hille–Yosida 理论将在**卷七第 1 章**直接应用于 Feller–Markov 概率转移半群的构造（借极值原理自动保证 $C_0(E)$ 上的压缩性），并在**卷五第 19 章**经由热核超迹 $\operatorname{str}(e^{-t D^2})$ 通往 Atiyah–Singer 指标定理。

## 16.4 数值实验：热核平滑、波动依赖域与间断系数椭圆解

下面脚本以纯 NumPy/SciPy（在实际高维 PDE 求解或逆问题自动微分中，可平滑迁移至 JAX/GPU 加速）并行复现三大线性范式的核心特征：(1) 周期热方程 FFT 精确演化抹平方波奇性，量化对比高频模式 $e^{-4\pi^2 k^2 t}$ 衰减与逆时间指数放大；(2) 一维波动方程检验精确特征光锥（CFL $\nu = 1.0$ vs $\nu = 0.5$）有限传播速度；(3) 间断扩散系数 $a(x) \in \{1, 4\}$ 椭圆方程 $-(a u')' = 1$ 的弱解在界面处连续，用 $P_1$ 有限元节点值重构的两侧导数之比为 $4$。

——

#### Python / NumPy / SciPy：三大线性 PDE 范式核心数值对照

```python
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

def demo_heat_smoothing_and_illposed() -> None:
    N = 256
    x = np.linspace(0.0, 1.0, N, endpoint=False)
    # 间断方波初值
    g = ((x >= 0.25) & (x <= 0.75)).astype(float)
    g_hat = np.fft.rfft(g)
    k = np.fft.rfftfreq(N, d=1.0 / N)
    for t in [1e-4, 1e-3, 1e-2]:
        u_hat = g_hat * np.exp(-4.0 * (np.pi ** 2) * (k ** 2) * t)
        r1 = abs(u_hat[1]) / abs(g_hat[1])
        r9 = abs(u_hat[9]) / abs(g_hat[9])
        u = np.fft.irfft(u_hat, n=N)
        slope = float(np.max(np.abs(np.diff(u))) * N)
        print(f"Heat t={t:.0e}: k1={r1:.4f}, k9={r9:.3e}, "
              f"max|ux|={slope:.2f}")
    amp = np.exp(4.0 * (np.pi ** 2) * (20 ** 2) * 1e-3)
    print(f"Backward heat gain (k=20, t=1e-3): {amp:.3e}")

def demo_wave_finite_speed() -> None:
    c, L, nx = 1.0, 2.0, 401
    x = np.linspace(-L, L, nx)
    dx = x[1] - x[0]
    def g_init(s):
        m = np.abs(s) < 0.2
        out = np.zeros_like(s)
        out[m] = (1.0 - (s[m] / 0.2) ** 2) ** 4
        return out
    # 对比 CFL 数 nu = 0.5 与精确光锥匹配 nu = 1.0
    for nu in [0.5, 1.0]:
        dt, r2 = nu * dx / c, nu ** 2
        u0 = g_init(x)
        u1 = u0.copy()
        u1[1:-1] = u0[1:-1] + 0.5 * r2 * (u0[2:] - 2 * u0[1:-1] + u0[:-2])
        steps = int(round(0.6 / dt))
        for _ in range(1, steps):
            u2 = np.zeros_like(u1)
            u2[1:-1] = (2 * u1[1:-1] - u0[1:-1]
                        + r2 * (u1[2:] - 2 * u1[1:-1] + u1[:-2]))
            u0, u1 = u1, u2
        T = steps * dt
        u_ex = 0.5 * (g_init(x - c * T) + g_init(x + c * T))
        out_mask = np.abs(x) > 0.2 + c * T + 1e-9
        out_max = float(np.max(np.abs(u1[out_mask])))
        err = float(np.max(np.abs(u1 - u_ex)))
        print(f"Wave nu={nu:.1f} T={T:.2f}: "
              f"err={err:.3e}, out={out_max:.3e}")

def demo_discontinuous_elliptic() -> None:
    # -(a(x) u')' = 1, a=1 于 (0, 0.5), a=4 于 (0.5, 1), u(0)=u(1)=0
    N = 200
    x = np.linspace(0.0, 1.0, N + 1)
    h = 1.0 / N
    a_mid = np.where(0.5 * (x[:-1] + x[1:]) < 0.5, 1.0, 4.0)
    main = (a_mid[:-1] + a_mid[1:]) / h
    off = -a_mid[1:-1] / h
    K = diags([off, main, off], [-1, 0, 1], format="csc")
    u = np.zeros(N + 1)
    u[1:-1] = spsolve(K, np.full(N - 1, h))
    c0 = 0.35
    u_ex = np.where(
        x <= 0.5,
        c0 * x - 0.5 * (x ** 2),
        (0.5 * c0 - 0.125)
        + (c0 * (x - 0.5) - 0.5 * (x ** 2 - 0.25)) / 4.0,
    )
    mid = N // 2
    # 二阶单侧差分精确提取界面两侧导数
    du_l = (3 * u[mid] - 4 * u[mid - 1] + u[mid - 2]) / (2 * h)
    du_r = (-3 * u[mid] + 4 * u[mid + 1] - u[mid + 2]) / (2 * h)
    err_e = float(np.max(np.abs(u - u_ex)))
    print(f"Elliptic err={err_e:.2e}, u(0.5)={u[mid]:.4f}")
    print(f"Slopes: L={du_l:.4f}, R={du_r:.4f}, ratio={du_l/du_r:.4f}")

if __name__ == "__main__":
    demo_heat_smoothing_and_illposed()
    demo_wave_finite_speed()
    demo_discontinuous_elliptic()
```

  **现象解读**：
  (1) 热方程将不连续方波瞬时平滑：在 $t = 10^{-4} \to 10^{-3} \to 10^{-2}$ 期间，低频 $k=1$ 仅温和衰减（$0.9961 \to 0.6738$），而高频 $k=9$ 迅速衰减至 $1.30 \times 10^{-14}$，最大斜率从 $28.21$ 降至 $2.81$；反之，逆时间仅回溯 $t = 10^{-3}$ 便将 $k=20$ 扰动放大 $7.21 \times 10^6$ 倍。
  (2) 一维波动方程在精确光锥步长 $\nu = 1.0$ 下与 d'Alembert 解析解误差仅 $3.61 \times 10^{-15}$，且光锥 $|x| > 0.2 + cT = 0.8$ 外严格恒为 $0.000$；在 $\nu = 0.5$ 时误差为 $3.72 \times 10^{-3}$（微小数值色散泄出 $1.76 \times 10^{-4}$）。
  (3) 间断系数椭圆弱解的 $P_1$ 有限元节点误差达机器精度 $2.23 \times 10^{-15}$；在界面 $x = 0.5$ 处解连续（$u(0.5) = 0.0500$）而通量 $a u'$ 连续，导致导数发生精确跳跃 $u'(0.5^-) = -0.1500,\; u'(0.5^+) = -0.0375$（比值恰为 $4.0000$），直观印证非光滑系数下弱解不属 $C^1$ 但仍保持 $H^1 \cap C^\alpha$ 正则性。

——

> [!NOTE] 多维视角贯通：经典线性 PDE 三大范式结构对照
> | 结构维度 | 椭圆型（$-\Delta u = f$） | 双曲型（$u_{tt} - c^2\Delta u = f$） | 抛物型（$u_t - \Delta u = 0$） |
| --- | --- | --- | --- |
| 存在性核心方法 | Lax–Milgram + Fredholm | 能量守恒 + $C_0$-酉群 | 热核 + Hille–Yosida 半群 |
| 内部正则性 | 提升（$H^2$ / $C^{2,\alpha}$ / $C^\alpha$） | 不提升（奇性沿光锥传播） | 瞬时 $C^\infty$ 强平滑 |
| 传播与可逆性 | 全局即时响应（稳态） | 有限速度 $c$、时间可逆 | 无限速度、逆时间病态 |
| 跨卷接口 | 卷五第 17 章 / 卷十第 9 章 | 第 17–18、20–21 章 / 卷十第 8 章 | 卷七第 1、3 章 / 卷五第 19 章 |

## 本章习题

1. **16.1** **[基础]**
    设 $\Omega \subset \mathbb{R}^n$ 为有界 $C^1$ 开域，$a_{ij} \in L^\infty(\Omega)$ 满足一致椭圆条件（常数 $\theta > 0$），$c \in L^\infty(\Omega)$ 满足 $c(x) \ge c_0 > 0$，$\beta \in L^\infty(\partial\Omega)$ 满足 $\beta \ge 0$。写出 Robin 边值问题
    
$$
-\nabla\cdot(A\nabla u) + c u = f \text{ 于 } \Omega, \qquad (A\nabla u)\cdot\nu + \beta u = 0 \text{ 于 } \partial\Omega
$$

    在 $H^1(\Omega)$ 上的弱形式，并结合第 15 章迹定理与定理 16.1 证明对任意 $f \in L^2(\Omega)$ 存在唯一弱解 $u \in H^1(\Omega)$。
2. **16.2** **[基础]**
    （**一维波动方程的能量均分定理**）设 $u(x, t)$ 为一维自由波动方程 $u_{tt} - c^2 u_{xx} = 0$ 对应紧支初值 $g \in C_c^2(\mathbb{R}),\; h \in C_c^1(\mathbb{R})$（支集含于 $[-R, R]$）的 d'Alembert 解。证明：当 $t > R/c$ 时，动能与势能精确相等且恒为总能量的一半：
    
$$
\frac{1}{2}\int_{\mathbb{R}} u_t(x, t)^2\,\mathrm{d} x = \frac{c^2}{2}\int_{\mathbb{R}} u_x(x, t)^2\,\mathrm{d} x = \frac{1}{2}E(0).
$$
3. **16.3** **[进阶]**
    （**Hadamard 降维法导出二维 Poisson 波动公式与余波尾迹**）把二维初值 $g(x_1, x_2), h(x_1, x_2)$ 视作与 $x_3$ 无关的三维函数代入 Kirchhoff 公式 (16.5)，将球面 $\partial B_{ct}(x_1, x_2, 0)$ 上下两半球投影至圆盘 $B_{ct}(x_1, x_2) \subset \mathbb{R}^2$，推导二维波动公式：
    
$$
\begin{aligned}
u(x, t) &= \partial_t\!\left(\frac{1}{2\pi c}\int_{B_{ct}(x)} \frac{g(y)\,\mathrm{d} y}{\sqrt{c^2 t^2 - |y - x|^2}}\right) \\
      &\quad + \frac{1}{2\pi c}\int_{B_{ct}(x)} \frac{h(y)\,\mathrm{d} y}{\sqrt{c^2 t^2 - |y - x|^2}}.
\end{aligned}
$$

    并说明为何当 $g \equiv 0$、$h \ge 0$ 紧支非零时，对一切充分大 $t$ 恒有 $u(x, t) > 0$（强 Huygens 原理失效）。
4. **16.4** **[进阶]**
    （**热半群的 $L^p$–$L^q$ 扩散衰减与梯度平滑估计**）利用热核显式公式 (16.7) 与第 6 章 Young 卷积不等式，证明对一切 $1 \le p \le q \le \infty$ 与 $t > 0$，均有
    
$$
\begin{aligned}
\|e^{t\Delta} g\|_{L^q(\mathbb{R}^n)} &\le (4\pi t)^{-\frac{n}{2}(\frac{1}{p} - \frac{1}{q})}\, \|g\|_{L^p(\mathbb{R}^n)}, \\
      \|\nabla e^{t\Delta} g\|_{L^p(\mathbb{R}^n)} &\le C_n t^{-1/2}\, \|g\|_{L^p(\mathbb{R}^n)}.
\end{aligned}
$$
5. **16.5** **[挑战]**
    （**Hille–Yosida 定理的精确检验：左移半群**）在 Banach 空间 $X = C_0([0, \infty))$（无穷远处趋于零的连续函数，配一致范数 $\|\cdot\|_\infty$）上，定义左移算子族 $(T(t)f)(x) \coloneqq f(x + t)$（$t \ge 0$）。
    
   (a) 证明 $\{T(t)\}_{t \ge 0}$ 是 $X$ 上的压缩 $C_0$-半群；
   (b) 证明其无穷小生成元为 $Af = f'$，精确定义域为 $D(A) = \{f \in C^1([0, \infty)) \cap C_0([0, \infty)) \mid f' \in C_0([0, \infty))\}$；
   (c) 对任意 $\lambda > 0$，显式求解预解方程 $(\lambda I - A)f = g$ 得 $(R(\lambda, A)g)(x) = \int_x^\infty e^{-\lambda(s-x)} g(s)\,\mathrm{d} s$，并直接验证 Hille–Yosida 压缩预解界 $\|R(\lambda, A)\| \le \lambda^{-1}$。
6. **16.6** **[编程]**
    编写 Python 脚本：(a) 在 $[-2, 2]$ 上对一维波动跳蛙格式测试 CFL 比 $\nu = c\Delta t/\Delta x \in \{0.8, 1.0, 1.05\}$，验证 $\nu \le 1$ 保持数值稳定而 $\nu = 1.05$（数值依赖域窄于真实光锥）在 120 步内指数发散；(b) 在大周期区间 $[-10, 10]$ 上用 FFT 求解一维热方程，在周期折返误差可忽略的短中时窗 $t = 0.05, 0.20, 0.80 \ll L^2$ 内逼近全直线热解，对照检验习题 16.4 的 $L^1 \to L^\infty$ 衰减上界 $\|u(\cdot, t)\|_\infty \le (4\pi t)^{-1/2}\|g\|_{L^1}$ 的紧致度，并在大时间 $t = 50$ 处验证固定周期盒的均值下限如何偏离全直线衰减界。
