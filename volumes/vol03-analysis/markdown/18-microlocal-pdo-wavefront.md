# 第 18 章 微局部分析：拟微分算子、半经典与奇性传播

> [!TIP] 相空间视角：位置局部化与频率方向的联合分析
> 第 9 章的 Fourier 变换给出了光滑性与频域衰减的对应关系：对紧支函数，光滑性等价于其频谱在无穷远处快速衰减；但 Fourier 变换是*全局*积分，无法区分空间中不同位置的奇性。反之，光滑截断后的奇异支集 $\operatorname{sing\,supp}(u)$ 虽能定位奇点发生的*位置* $x_0$，却丢弃了奇点沿哪个*频率方向* $\xi_0$ 振荡的几何信息——例如两条相交激波在交点处具有相同奇异支集，却各自沿不同法方向传播。
>
>   **微局部分析**（Microlocal Analysis）的核心思想是将分析对象提升至余切丛**相空间** $T^*\mathbb{R}^n = \mathbb{R}^n_x \times \mathbb{R}^n_\xi$：
>
> - **算子代数层面**：常系数微分算子的逆（如 $(1 - \Delta)^{-1}$）不再是微分算子，而是频率乘子 $(1 + 4\pi^2|\xi|^2)^{-1}$。将乘子推广为同时依赖位置与动量的符号 $a(x, \xi)$，便构造出按阶数分次且对复合封闭的**拟微分算子滤子代数 $\Psi^\infty = \bigcup_{m \in \mathbb{R}}\Psi^m$**：复合主符号为符号乘积，交换子主符号对应古典力学的 **Poisson 括号**，而椭圆算子均可递归求得近似逆（**参量 Parametrix**）。
> - **奇性几何层面**：用方向锥中的局部 Fourier 快降定义**波前集 $\operatorname{WF}(u) \subset T^*\mathbb{R}^n \setminus 0$**，它给出了分布乘积存在的充分条件，并通过 **Hörmander 奇性传播定理**刻画了线性 PDE 解的奇性沿主符号哈密顿流（**双特征线**）的传播规律。

本章全程延续全卷统一的 Fourier 归一化约定 $\widehat{f}(\xi) = \int_{\mathbb{R}^n} f(x) e^{-2\pi i x\cdot\xi}\,\mathrm{d} x$ 与逆变换 $f(x) = \int_{\mathbb{R}^n} \widehat{f}(\xi) e^{2\pi i x\cdot\xi}\,\mathrm{d}\xi$，并记**归一化微分算子**与**日本括号**为

$$
D_{x_j} \coloneqq \frac{1}{2\pi i}\frac{\partial}{\partial x_j}, \qquad
  D_x^\alpha \coloneqq D_{x_1}^{\alpha_1}\cdots D_{x_n}^{\alpha_n}, \qquad
  \langle\xi\rangle \coloneqq (1 + |\xi|^2)^{1/2}.
$$

在此约定下，平面波特征关系具有简洁形式：$D_x^\alpha e^{2\pi i x\cdot\xi} = \xi^\alpha e^{2\pi i x\cdot\xi}$，且 $\widehat{D_x^\alpha u}(\xi) = \xi^\alpha \widehat{u}(\xi)$（例如 $-\Delta = 4\pi^2\sum_{j=1}^n D_{x_j}^2$ 对应的符号为 $4\pi^2|\xi|^2$）。

## 18.1 符号类、拟微分算子、Weyl 量子化与复合演算

### 18.1.1 Hörmander 符号类 $S^m_{\rho,\delta}$ 与 Borel 渐近求和

> [!NOTE] 定义 18.1（Hörmander 符号类）
> 设 $m \in \mathbb{R}$，$0 \le \delta \le \rho \le 1$。称光滑函数 $a \in C^\infty(\mathbb{R}^n_x \times \mathbb{R}^n_\xi)$ 属于 **Hörmander 符号类** $S^m_{\rho,\delta}(\mathbb{R}^n \times \mathbb{R}^n)$，若对一切多重指标 $\alpha, \beta \in \mathbb{N}^n$ 均存在常数 $C_{\alpha\beta} > 0$ 使
>
> $$
> \bigl|\partial_x^\beta \partial_\xi^\alpha a(x, \xi)\bigr| \le C_{\alpha\beta}\,\langle \xi \rangle^{m - \rho|\alpha| + \delta|\beta|}, \qquad \forall (x, \xi) \in \mathbb{R}^n \times \mathbb{R}^n. \tag{18.1}
> $$
>
>   最经典的情形 $(\rho, \delta) = (1, 0)$ 称为 **Kohn–Nirenberg 符号类**，简记为 $S^m \coloneqq S^m_{1,0}$；阶数为任意负数的交集 $S^{-\infty} \coloneqq \bigcap_{m\in\mathbb{R}} S^m$ 称为**光滑化（残余）符号类**。配备半范数族 $\|a\|_{m, k} \coloneqq \sup_{|\alpha|+|\beta|\le k}\sup_{x,\xi} \langle\xi\rangle^{-(m-\rho|\alpha|+\delta|\beta|)} |\partial_x^\beta\partial_\xi^\alpha a(x,\xi)|$，$S^m_{\rho,\delta}$ 是 Fréchet 空间（见第 11 章）。

直观地，在 $S^m = S^m_{1,0}$ 中每对动量 $\xi$ 求一次导，增长阶严格降 $1$（如同有理函数或多项式 $\sum_{|\alpha|\le m} c_\alpha(x)\xi^\alpha$，其中 $c_\alpha \in C^\infty_b(\mathbb{R}^n)$），而对位置 $x$ 求导不改变 $\xi$ 的增长阶；Bessel 权 $\langle\xi\rangle^s \in S^s$ 对任意实数 $s \in \mathbb{R}$ 均成立。符号类最关键的代数支撑是可对阶数趋于 $-\infty$ 的无穷级数作“重整化求和”。

> [!IMPORTANT] 引理 18.2（Borel 渐近求和引理）
> 设 $a_j \in S^{m_j}_{\rho,\delta}$（$j = 0, 1, 2, \dots$）满足严格递减阶数 $m_0 > m_1 > m_2 > \cdots \to -\infty$。则存在符号 $a \in S^{m_0}_{\rho,\delta}$ 使得 $a$ 与形式级数 $\sum_{j=0}^\infty a_j$ 渐近相等（记作 $a \sim \sum_{j=0}^\infty a_j$），即对一切 $N \ge 1$ 均有
>
> $$
> a - \sum_{j=0}^{N-1} a_j \in S^{m_N}_{\rho,\delta}.
> $$
>
>   而且此类渐近和在模去 $S^{-\infty}$ 意义下唯一。

**证明.** 选取截断函数 $\chi \in C^\infty(\mathbb{R}^n)$ 使 $|\eta| \le 1$ 时 $\chi(\eta) = 0$，$|\eta| \ge 2$ 时 $\chi(\eta) = 1$。对每个 $j \ge 1$ 与缩放参数 $\lambda_j \ge 1$，考察高频截断符号 $\tilde{a}_j(x, \xi) \coloneqq \chi(\xi/\lambda_j) a_j(x, \xi)$。注意在 $\operatorname{supp}(\chi(\cdot/\lambda_j))$ 上有 $|\xi| \ge \lambda_j$，且对任意非零导数 $\partial_\xi^\gamma [\chi(\xi/\lambda_j)] = \lambda_j^{-|\gamma|}(\partial^\gamma\chi)(\xi/\lambda_j)$ 仅支于 $\lambda_j \le |\xi| \le 2\lambda_j$，故 $\lambda_j^{-|\gamma|} \le 3^{|\gamma|}\langle\xi\rangle^{-|\gamma|} \le 3^{|\gamma|}\langle\xi\rangle^{-\rho|\gamma|}$。由 Leibniz 法则，存在与 $\lambda_j$ 无关的常数 $M_j$ 使对一切 $|\alpha| + |\beta| \le j$：
  
$$
\bigl|\partial_x^\beta \partial_\xi^\alpha \tilde{a}_j(x, \xi)\bigr|
    \le M_j\,\langle\xi\rangle^{m_j - \rho|\alpha| + \delta|\beta|}
    \le M_j\,\lambda_j^{m_j - m_{j-1}}\,\langle\xi\rangle^{m_{j-1} - \rho|\alpha| + \delta|\beta|}.
$$

  因 $m_j - m_{j-1} < 0$，可递增选取 $\lambda_j \uparrow +\infty$ 使 $M_j \lambda_j^{m_j - m_{j-1}} \le 2^{-j}$。令 $a(x, \xi) \coloneqq a_0(x, \xi) + \sum_{j=1}^\infty \chi(\xi/\lambda_j) a_j(x, \xi)$。在任意有界 $\xi$-球上仅有有限项非零，故 $a \in C^\infty$。对给定 $N \ge 1$ 与任意 $(\alpha, \beta)$，取 $K = \max(N, |\alpha| + |\beta|)$，拆分为
  
$$
a - \sum_{j=0}^{N-1} a_j = \sum_{j=1}^{N-1}\bigl(\chi(\xi/\lambda_j) - 1\bigr) a_j + \sum_{j=N}^{K} \tilde{a}_j + \sum_{j=K+1}^\infty \tilde{a}_j.
$$

  第一项关于 $\xi$ 紧支，属 $S^{-\infty}$；第二项为有限和，属 $S^{m_N}_{\rho,\delta}$；第三项对所有 $j \ge K+1$ 满足 $|\alpha|+|\beta| \le j$，逐项被 $2^{-j}\langle\xi\rangle^{m_{j-1}-\rho|\alpha|+\delta|\beta|} \le 2^{-j}\langle\xi\rangle^{m_N-\rho|\alpha|+\delta|\beta|}$ 控制，级数绝对一致收敛于 $S^{m_N}_{\rho,\delta}$。若另有 $\tilde{a} \sim \sum a_j$，则 $a - \tilde{a} \in \bigcap_N S^{m_N}_{\rho,\delta} = S^{-\infty}$。 $\blacksquare$

### 18.1.2 标准左量子化、Weyl 对称量子化与半经典缩放

> [!NOTE] 定义 18.3（拟微分算子、Weyl 量子化与半经典量子化）
> 设 $a \in S^m_{\rho,\delta}(\mathbb{R}^n \times \mathbb{R}^n)$，对任意速降函数 $u \in \mathcal{S}(\mathbb{R}^n)$ 定义：
>
> 1. **标准（Kohn–Nirenberg）左量子化**：
>
> $$
> \operatorname{Op}(a) u(x) \coloneqq \int_{\mathbb{R}^n} e^{2\pi i x\cdot\xi} a(x, \xi)\,\widehat{u}(\xi)\,\mathrm{d}\xi
>       = \iint_{\mathbb{R}^n\times\mathbb{R}^n} e^{2\pi i(x-y)\cdot\xi} a(x, \xi)\,u(y)\,\mathrm{d} y\,\mathrm{d}\xi. \tag{18.2}
> $$
>
>     记 $\Psi^m_{\rho,\delta} \coloneqq \{\operatorname{Op}(a) \mid a \in S^m_{\rho,\delta}\}$、$\Psi^m \coloneqq \Psi^m_{1,0}$、$\Psi^{-\infty} \coloneqq \bigcap_m \Psi^m$ 以及全体有限阶算子组成的滤子代数 $\Psi^\infty \coloneqq \bigcup_{m \in \mathbb{R}} \Psi^m$。
> 2. **Weyl 对称量子化**（振荡积分意义下）：
>
> $$
> \operatorname{Op}^w(a) u(x) \coloneqq \iint_{\mathbb{R}^n\times\mathbb{R}^n} e^{2\pi i(x-y)\cdot\xi} a\!\left(\frac{x+y}{2}, \xi\right) u(y)\,\mathrm{d} y\,\mathrm{d}\xi. \tag{18.3}
> $$
> 3. **半经典量子化**（引入小参数 $h \in (0, 1]$，对应约化普朗克常数 $\hbar = h/(2\pi)$）：
>
> $$
> \begin{aligned}
>         \operatorname{Op}_h(a) u(x)
>         &\coloneqq \int_{\mathbb{R}^n} e^{2\pi i x\cdot\xi} a(x, h\xi)\,\widehat{u}(\xi)\,\mathrm{d}\xi \\
>         &= h^{-n}\iint_{\mathbb{R}^n\times\mathbb{R}^n} e^{\frac{2\pi i}{h}(x-y)\cdot\eta} a(x, \eta)\,u(y)\,\mathrm{d} y\,\mathrm{d}\eta,
>       \end{aligned} \tag{18.4}
> $$
>
>     半经典 Weyl 量子化 $\operatorname{Op}_h^w(a)$ 只需将上式 $a(x, \eta)$ 替换为 $a(\frac{x+y}{2}, \eta)$。

对每个 $a \in S^m_{\rho,\delta}$，借分部积分易证 $\operatorname{Op}(a)$ 连续映射 $\mathcal{S}(\mathbb{R}^n) \to \mathcal{S}(\mathbb{R}^n)$；当 $\delta < 1$ 时，还可通过形式伴随连续延拓为 $\mathcal{S}'(\mathbb{R}^n) \to \mathcal{S}'(\mathbb{R}^n)$。**Weyl 量子化的重要性质**在于它对实符号精确保持形式自伴性：在 (18.3) 中直接计算 $L^2$ 内积 $\langle \operatorname{Op}^w(a) u, v \rangle$ 并交换积分变量 $(x, y)$，立得精确恒等式（无低阶误差）

$$
\bigl(\operatorname{Op}^w(a)\bigr)^* = \operatorname{Op}^w(\bar{a}), \qquad
  \text{故 } a \text{ 为实值符号} \iff \operatorname{Op}^w(a) \text{ 形式自伴}.
$$

值得指出，尽管定义 18.1 为确保全局一致估计要求符号关于 $x$ 一致有界，但积分表达式 (18.2)–(18.3) 以及上述实符号形式自伴性同样直接适用于关于 $(x, \xi)$ 的多项式符号，在 $\mathcal{S}(\mathbb{R}^n)$ 上良定义并满足相同的有限项形式伴随与复合代数展开。例如多项式符号 $a(x, \xi) = x_j \xi_j$ 虽不属全域一致符号类 $S^1$，但在 $\mathcal{S}(\mathbb{R}^n)$ 上其左量子化给出非对称算子 $x_j D_{x_j}$，而 Weyl 量子化给出对称化算子 $\frac{1}{2}(x_j D_{x_j} + D_{x_j} x_j)$，详见习题 18.1。

### 18.1.3 Kohn–Nirenberg 复合演算与 Calderón–Vaillancourt $L^2$ 有界性

> [!IMPORTANT] 定理 18.4（Kohn–Nirenberg 复合演算与 Poisson 括号）
> 设 $a \in S^{m_1}_{\rho,\delta}$、$b \in S^{m_2}_{\rho,\delta}$，其中 $0 \le \delta < \rho \le 1$。则：
>
> 1. **形式伴随**：$\operatorname{Op}(a)^* = \operatorname{Op}(a^*) \in \Psi^{m_1}_{\rho,\delta}$，且 $a^*(x, \xi) \sim \sum_{\alpha\in\mathbb{N}^n} \frac{1}{\alpha!}\partial_\xi^\alpha D_x^\alpha \overline{a(x, \xi)}$。
> 2. **复合公式**：$\operatorname{Op}(a)\operatorname{Op}(b) = \operatorname{Op}(a \# b) \in \Psi^{m_1+m_2}_{\rho,\delta}$，其中符号 $c = a \# b$ 满足渐近展开
>
> $$
> (a \# b)(x, \xi) \sim \sum_{\alpha \in \mathbb{N}^n} \frac{1}{\alpha!}\, \bigl(\partial_\xi^\alpha a\bigr)(x, \xi)\,\bigl(D_x^\alpha b\bigr)(x, \xi), \qquad D_x = \frac{1}{2\pi i}\partial_x. \tag{18.5}
> $$
>
>     每项阶数逐级下降 $(\rho - \delta)|\alpha|$。特别地，主符号满足乘法同态，且交换子 $[\operatorname{Op}(a), \operatorname{Op}(b)] \in \Psi^{m_1+m_2-(\rho-\delta)}_{\rho,\delta}$ 的主符号恰为古典 **Poisson 括号**：
>
> $$
> \begin{aligned}
>         a \# b - b \# a &= \frac{1}{2\pi i}\{a, b\} \pmod{S^{m_1+m_2-2(\rho-\delta)}_{\rho,\delta}}, \\
>         \{a, b\} &\coloneqq \sum_{j=1}^n \bigl(\partial_{\xi_j} a\,\partial_{x_j} b - \partial_{x_j} a\,\partial_{\xi_j} b\bigr).
>       \end{aligned} \tag{18.6}
> $$
> 3. **半经典对应**：对 $a \in S^{m_1},\; b \in S^{m_2}$，复合给出 $(a \#_h b)(x, \eta) \sim \sum_\alpha \frac{h^{|\alpha|}}{\alpha!}(\partial_\eta^\alpha a)(D_x^\alpha b)$，从而
>
> $$
> \bigl[\operatorname{Op}_h(a),\, \operatorname{Op}_h(b)\bigr] = \frac{h}{2\pi i}\operatorname{Op}_h\bigl(\{a, b\}\bigr) + O(h^2) \qquad \bigl(\tfrac{h}{2\pi i} = -i\hbar\bigr).
> $$

**核心推导.** 对 $u \in \mathcal{S}(\mathbb{R}^n)$ 直接复合两次积分表示，并将 $\widehat{\operatorname{Op}(b)u}(\eta) = \iint e^{2\pi i y\cdot(\xi-\eta)} b(y, \xi)\widehat{u}(\xi)\,\mathrm{d} y\,\mathrm{d}\xi$ 代入 $\operatorname{Op}(a)$，整理得 $\operatorname{Op}(a)\operatorname{Op}(b)u(x) = \int e^{2\pi i x\cdot\xi} c(x, \xi)\widehat{u}(\xi)\,\mathrm{d}\xi$，其中精确复合符号为振荡积分（令 $z = y - x,\; \zeta = \eta - \xi$）：
  
$$
c(x, \xi) = \iint_{\mathbb{R}^n\times\mathbb{R}^n} e^{-2\pi i z\cdot\zeta} a(x, \xi + \zeta)\, b(x + z, \xi)\,\mathrm{d} z\,\mathrm{d}\zeta.
$$

  在 $\zeta = 0$ 处对 $a(x, \xi + \zeta)$ 作 $N$ 阶带积分余项的 Taylor 展开：
  
$$
a(x, \xi + \zeta) = \sum_{|\alpha| < N} \frac{1}{\alpha!}\bigl(\partial_\xi^\alpha a\bigr)(x, \xi)\,\zeta^\alpha + R_N(x, \xi, \zeta).
$$

  对每一多项式项，利用恒等式 $\zeta^\alpha e^{-2\pi i z\cdot\zeta} = (-D_z)^\alpha e^{-2\pi i z\cdot\zeta}$ 关于 $z$ 分部积分 $|\alpha|$ 次，把 $D_z^\alpha$ 移到 $b(x + z, \xi)$ 上；再由 Fourier 逆转 $\iint e^{-2\pi i z\cdot\zeta} f(z)\,\mathrm{d} z\,\mathrm{d}\zeta = f(0)$，立得精确展开项 $\frac{1}{\alpha!}(\partial_\xi^\alpha a)(x, \xi)(D_x^\alpha b)(x, \xi)$。
  余项 $r_N(x, \xi) = \iint e^{-2\pi i z\cdot\zeta} R_N(x, \xi, \zeta) b(x+z, \xi)\,\mathrm{d} z\,\mathrm{d}\zeta$ 借助振荡积分截断：在 $|\zeta| \le \frac{1}{2}\langle\xi\rangle$ 区域内 $\langle\xi + \theta\zeta\rangle \asymp \langle\xi\rangle$，以 $(1 + |z|^2)^{-M}(1 - \frac{1}{4\pi^2}\Delta_\zeta)^M$ 与 $(1 + |\zeta|^2)^{-M}(1 - \frac{1}{4\pi^2}\Delta_z)^M$ 分部积分，在 $|\zeta| \ge \frac{1}{2}\langle\xi\rangle$ 区域吸收足够高次 $|\zeta|^{-2M}$ 后证明 $r_N \in S^{m_1 + m_2 - (\rho-\delta)N}_{\rho,\delta}$。保留 $|\alpha| = 0, 1$ 两项相减，对称项 $ab$ 抵消，立即导出 (18.6)。半经典公式仅需以 $a(x, h\xi)$ 代入并提取 $\partial_\xi^\alpha = h^{|\alpha|}\partial_\eta^\alpha$ 即可。 $\blacksquare$

由此对标准类 $\Psi^m$，主符号映射构成代数短正合列（注意 $S^{m-1}$ 在 $S^m$ 的 Fréchet 拓扑中*不闭*，故商空间仅取纯代数商）：

$$
0 \longrightarrow \Psi^{m-1} \longrightarrow \Psi^m \xrightarrow{\;\sigma_m\;} S^m / S^{m-1} \longrightarrow 0.
$$

接下来回答最根本的泛函分析问题：哪些符号生成的拟微分算子在 $L^2(\mathbb{R}^n)$ 上有界？

> [!IMPORTANT] 定理 18.5（零阶算子与 Calderón–Vaillancourt $L^2$ 有界性）
> 1. **Calderón–Vaillancourt 定理**：若 $a \in S^0_{0,0}(\mathbb{R}^n \times \mathbb{R}^n)$（即一切偏导 $\partial_x^\beta\partial_\xi^\alpha a$ 均有界），则 $\operatorname{Op}(a)$ 唯一延拓为有界算子 $L^2(\mathbb{R}^n) \to L^2(\mathbb{R}^n)$，且存在仅依赖维数 $n$ 的整数 $k(n)$ 与常数 $C_n$ 使 $\|\operatorname{Op}(a)\|_{\mathcal{B}(L^2)}+\|\operatorname{Op}^w(a)\|_{\mathcal{B}(L^2)} \le C_n \sup_{|\alpha|+|\beta|\le k(n)} \|\partial_x^\beta\partial_\xi^\alpha a\|_\infty$（对半经典算子 $\operatorname{Op}_h(a)$ 与 $\operatorname{Op}_h^w(a)$ 亦关于 $h \in (0, 1]$ 一致成立）。
> 2. **Sobolev 空间映射性**：对任意 $A \in \Psi^m$（$m \in \mathbb{R}$）与一切 $s \in \mathbb{R}$，$A$ 延拓为有界线性算子 $H^s(\mathbb{R}^n) \to H^{s-m}(\mathbb{R}^n)$。

**$\Psi^0$ 情形的 Hörmander 平方根完整证明与推论.** 先证残余算子 $R \in \Psi^{-\infty}$ 在 $L^2$ 上有界：其 Schwartz 核 $K_R(x, y) = \int e^{2\pi i(x-y)\cdot\xi} r(x, \xi)\,\mathrm{d}\xi$ 通过反复对 $\xi$ 分部积分满足 $|K_R(x, y)| \le C_N \langle x - y \rangle^{-N}$；取 $N > n$，核的行、列 $L^1$ 积分一致有界，由第 6 章习题 6.3 的 Schur 检验即得 $R \in \mathcal{B}(L^2)$。

  现设 $A = \operatorname{Op}(a) \in \Psi^0$，选取常数 $M > 2\sup_{x,\xi} |a(x, \xi)|^2$，则 $M - |a|^2 \ge M/2 > 0$，从而正平方根 $b_0 \coloneqq (M - |a|^2)^{1/2} \in S^0$ 严格有下界。令 $B_0 = \operatorname{Op}(b_0)$，由定理 18.4 得 $M I - A^* A - B_0^* B_0 = R_1 \in \Psi^{-1}$。递归校正：若已造出 $B_0, \dots, B_{k-1}$ 使 $R_k \coloneqq M I - A^* A - (\sum_{j=0}^{k-1} B_j)^*(\sum_{j=0}^{k-1} B_j) \in \Psi^{-k}$，因 $R_k$ 形式自伴，其主符号 $r_k \in S^{-k}$ 为实值，令 $b_k \coloneqq \frac{r_k}{2 b_0} \in S^{-k}$ 与 $B_k = \operatorname{Op}(b_k)$，立得 $R_k - B_k^* B_0 - B_0^* B_k \in \Psi^{-k-1}$。用 Borel 引理 18.2 渐近求和 $B \sim \sum_{j=0}^\infty B_j \in \Psi^0$，便得恒等式
  
$$
M I - A^* A - B^* B = R \in \Psi^{-\infty}.
$$

  于是对一切 $u \in \mathcal{S}(\mathbb{R}^n)$ 均有
  
$$
\|Au\|_{L^2}^2 = M\|u\|_{L^2}^2 - \|Bu\|_{L^2}^2 - \langle Ru, u\rangle_{L^2} \le \bigl(M + \|R\|_{\mathcal{B}(L^2)}\bigr)\|u\|_{L^2}^2,
$$

  立证 $A \in \mathcal{B}(L^2)$（对一般 $S^0_{0,0}$ 无法利用符号降阶，需将相空间切分为单位立方体分解 $a = \sum_\nu a_\nu$ 并借分部积分验证 $\|A_\mu^* A_\nu\|+\|A_\mu A_\nu^*\| \le C\langle\mu-\nu\rangle^{-N}$，由 Cotlar–Stein 几乎正交引理证明 Calderón–Vaillancourt 定理）。

  最后证 (2)：记 Bessel 势算子 $\langle D \rangle^s \coloneqq \operatorname{Op}(\langle\xi\rangle^s) \in \Psi^s$，它是 $H^s(\mathbb{R}^n) \to L^2(\mathbb{R}^n)$ 的等距同构。对 $A \in \Psi^m$，由复合定理 18.4 知共轭算子 $\langle D \rangle^{s-m} A \langle D \rangle^{-s} \in \Psi^0 \subset \mathcal{B}(L^2)$，故 $\|Au\|_{H^{s-m}} = \|\langle D \rangle^{s-m} A \langle D \rangle^{-s} (\langle D \rangle^s u)\|_{L^2} \le C \|u\|_{H^s}$。 $\blacksquare$

> [!WARNING] 临界符号类 $S^0_{1,1}$ 的 $L^2$ 有界性失效
> Calderón–Vaillancourt 定理的一般形式覆盖所有 $0 \le \delta \le \rho \le 1$ 且 $\delta < 1$ 的零阶符号，但在临界情形 $\rho = \delta = 1$（即 $S^0_{1,1}$）中 $L^2$ 有界性失效。构造 Ching 反例：$a(x, \xi) = \sum_{j=1}^\infty e^{-2\pi i \, 2^j x_1}\,\psi(2^{-j}\xi)$（其中 $\psi \in C_c^\infty$ 支于环带 $\frac{3}{4} \le |\xi| \le \frac{5}{4}$，且对第一坐标单位向量 $e_1$ 满足 $\psi(e_1) = 1$），每次求 $x$ 导数乘出 $2^j \asymp \langle\xi\rangle$，每次求 $\xi$ 导数乘出 $2^{-j} \asymp \langle\xi\rangle^{-1}$，故 $a \in S^0_{1,1}$；然而它把不同二进频带（集中在 $2^j e_1$ 附近）的 $\widehat{u}_j$ 高频能量全部搬移到零频附近发生相干叠加，$\|\operatorname{Op}(a) u\|_{L^2}$ 相对 $\|u\|_{L^2}$ 无界。

## 18.2 拟局部性、椭圆参量构造与椭圆正则性

微分算子完全局部（$\operatorname{supp}(Pu) \subseteq \operatorname{supp}(u)$）。拟微分算子因为带有积分卷积通常不再保持支集，但不会在原奇异支集外产生新奇点。

> [!IMPORTANT] 定理 18.6（拟局部性（Pseudolocality））
> 设 $A = \operatorname{Op}(a) \in \Psi^m_{\rho,\delta}$ 且 $\rho > 0$、$\delta < 1$。则对任意缓增分布 $u \in \mathcal{S}'(\mathbb{R}^n)$，
>
> $$
> \operatorname{sing\,supp}(Au) \subseteq \operatorname{sing\,supp}(u).
> $$

**证明.** 先对分布核作分部积分。算子 $A$ 的核为

$$
K_A(x, y) = \int_{\mathbb{R}^n} e^{2\pi i(x-y)\cdot\xi} a(x, \xi)\,\mathrm{d}\xi.
$$

当 $x \neq y$，定义频率方向一阶微分算子 $L_\xi \coloneqq \frac{(x - y)\cdot\nabla_\xi}{2\pi i |x - y|^2}$，其满足 $L_\xi e^{2\pi i(x-y)\cdot\xi} = e^{2\pi i(x-y)\cdot\xi}$。利用形式转置 $L_\xi^t = -L_\xi$，反复分部积分 $N$ 次得
  
$$
K_A(x, y) = \int_{\mathbb{R}^n} e^{2\pi i(x-y)\cdot\xi} \left(-\frac{(x - y)\cdot\nabla_\xi}{2\pi i |x - y|^2}\right)^N a(x, \xi)\,\mathrm{d}\xi.
$$

  因 $a \in S^m_{\rho,\delta}$ 且 $\rho > 0$，被积函数受控于 $C_N |x - y|^{-N} \langle\xi\rangle^{m - \rho N}$。取 $N$ 充分大至 $m - \rho N < -n - k$，即可在积分号下任意求 $k$ 阶 $(x, y)$ 导数，证得 $K_A \in C^\infty(\{(x, y) \mid x \neq y\})$。

  现任取 $x_0 \notin \operatorname{sing\,supp}(u)$，选取 $\chi, \tilde{\chi} \in C_c^\infty(\mathbb{R}^n)$ 使 $\chi(x_0) \neq 0$、$\tilde{\chi} \equiv 1$ 于 $\operatorname{supp}\chi$ 的某邻域，且 $\tilde{\chi} u \in C_c^\infty(\mathbb{R}^n)$。拆分 $\chi Au = \chi A(\tilde{\chi} u) + \chi A(1 - \tilde{\chi}) u$：第一项因 $\tilde{\chi} u \in \mathcal{S}$ 且 $A : \mathcal{S} \to \mathcal{S}$ 而光滑；第二项在标准类 $A \in \Psi^m$ 下由复合公式 (18.5) 知 $\sigma(\chi A (1-\tilde{\chi})) \sim \sum_\alpha \frac{1}{\alpha!}\chi(\partial_\xi^\alpha a) D_x^\alpha(1 - \tilde{\chi}) \equiv 0$（因 $\operatorname{supp}\chi \cap \operatorname{supp}(1-\tilde{\chi}) = \emptyset$），故 $\chi A(1 - \tilde{\chi}) \in \Psi^{-\infty}$ 将一切缓增分布映为 $C^\infty$ 函数（对一般 $\rho > 0, \delta < 1$ 亦可直接由离对角核光滑且关于 $x - y$ 快降得到）。因此 $Au$ 在 $x_0$ 附近光滑，即 $x_0 \notin \operatorname{sing\,supp}(Au)$。 $\blacksquare$

有了复合演算与渐近求和，可将第 9 章常系数基本解与第 16 章椭圆 PDE 正则性推广至任意阶变系数椭圆算子。

> [!NOTE] 定义 18.7（一致椭圆符号）
> 称 $a \in S^m$（以及 $A = \operatorname{Op}(a) \in \Psi^m$）为 $m$ 阶**一致椭圆**（uniformly elliptic）的，若存在常数 $c > 0$ 与 $R > 0$ 使得
>
> $$
> \bigl|a(x, \xi)\bigr| \ge c\,\langle \xi \rangle^m, \qquad \forall x \in \mathbb{R}^n,\; |\xi| \ge R.
> $$

> [!IMPORTANT] 定理 18.8（椭圆参量构造（Parametrix））
> 设 $A = \operatorname{Op}(a) \in \Psi^m$ 是一致椭圆拟微分算子。则存在算子 $B \in \Psi^{-m}$（在模去 $\Psi^{-\infty}$ 下唯一），称为 $A$ 的**参量**（parametrix），使得
>
> $$
> B A = I + R_L, \qquad A B = I + R_R, \qquad R_L, R_R \in \Psi^{-\infty}.
> $$

**证明.** **第一步（构造零阶近似逆）**：取光滑高频截断 $\psi(\xi) \in C^\infty(\mathbb{R}^n)$ 使 $|\xi| \le R$ 时 $\psi = 0$，$|\xi| \ge 2R$ 时 $\psi = 1$。定义主逆符号
  
$$
b_0(x, \xi) \coloneqq \frac{\psi(\xi)}{a(x, \xi)}.
$$

  在 $|\xi| \ge R$ 上 $|a(x,\xi)| \ge c\langle\xi\rangle^m$，由商的求导法则归纳立证 $b_0 \in S^{-m}$。令 $B_0 \coloneqq \operatorname{Op}(b_0) \in \Psi^{-m}$。由复合定理 18.4 与 $1 - \psi \in S^{-\infty}$ 得
  
$$
B_0 A = I - E, \qquad E \in \Psi^{-1}.
$$

  **第二步（递归消去全部低阶误差）**：因为 $E \in \Psi^{-1}$，其幂次满足 $E^j \in \Psi^{-j}$。借助 Borel 引理 18.2 对算子级数作渐近 Neumann 求和，取 $S \in \Psi^{-1}$ 使 $S \sim \sum_{j=1}^\infty E^j$。对任意 $N \ge 1$ 有
  
$$
(I + S)(I - E) - I = -E^{N+1} + \Bigl(S - \sum_{j=1}^N E^j\Bigr)(I - E) \in \Psi^{-N-1},
$$

  故 $(I + S)(I - E) = I + R_L$（$R_L \in \Psi^{-\infty}$）。令左参量 $B_L \coloneqq (I + S) B_0 \in \Psi^{-m}$，则 $B_L A = I + R_L$。（等价地，也可直接在符号层面递归定义 $b_j \in S^{-m-j}$ 逐阶抵消：
  
$$
b_j(x, \xi) \coloneqq -b_0(x, \xi)\sum_{k=0}^{j-1}\sum_{|\alpha|=j-k}\frac{1}{\alpha!}\bigl(\partial_\xi^\alpha b_k\bigr)(x, \xi)\bigl(D_x^\alpha a\bigr)(x, \xi) \qquad (j \ge 1),
$$

  再令 $b \sim \sum_{j=0}^\infty b_j$。）

  **第三步（双侧一致与唯一性）**：完全对称地构造右参量 $B_R \in \Psi^{-m}$ 使 $A B_R = I + R_R$（$R_R \in \Psi^{-\infty}$）。于是
  
$$
B_L - B_R = B_L(A B_R - R_R) - (B_L A - R_L) B_R = R_L B_R - B_L R_R \in \Psi^{-\infty}.
$$

  因此 $B \coloneqq B_L$ 同时是左右双侧参量，且任意两个参量之差均落入 $\Psi^{-\infty}$。 $\blacksquare$

> [!IMPORTANT] 推论 18.9（任意阶椭圆 PDE 的 $C^\infty$ 与 Sobolev 正则性）
> 设 $A \in \Psi^m$ 一致椭圆，$u \in \mathcal{S}'(\mathbb{R}^n)$。则：
>
> 1. $\operatorname{sing\,supp}(u) = \operatorname{sing\,supp}(Au)$；特别地，$Au \in C^\infty(\mathbb{R}^n) \implies u \in C^\infty(\mathbb{R}^n)$（亚椭圆性）。
> 2. 若 $u \in H^{s_0}(\mathbb{R}^n)$（某 $s_0 \in \mathbb{R}$）且 $Au \in H^s(\mathbb{R}^n)$，则 $u \in H^{s+m}(\mathbb{R}^n)$，且存在常数 $C$ 使 $\|u\|_{H^{s+m}} \le C(\|Au\|_{H^s} + \|u\|_{H^{s_0}})$。

**证明.** 取参量 $B \in \Psi^{-m}$ 使 $BA = I + R_L$（$R_L \in \Psi^{-\infty}$），写出恒等式 $u = B(Au) - R_L u$。由于 $R_L u \in C^\infty$ 且 $B$ 拟局部（定理 18.6），立刻有 $\operatorname{sing\,supp}(u) = \operatorname{sing\,supp}(B(Au)) \subseteq \operatorname{sing\,supp}(Au) \subseteq \operatorname{sing\,supp}(u)$；而由定理 18.5(2)，$B : H^s \to H^{s+m}$ 与 $R_L : H^{s_0} \to H^{s+m}$ 皆有界，由此得证。 $\blacksquare$

注：在**半经典椭圆**情形（$|a(x,\xi)| \ge c\langle\xi\rangle^m$ 对*全部* $(x, \xi)$ 包括有界频率均成立），参量误差 $R_L, R_R \in h^\infty \Psi^{-\infty}$ 不仅光滑化，而且当 $h \to 0^+$ 时算子范数以 $O(h^\infty)$ 趋于零。从而在充分小的 $h < h_1$ 下 $(I + R_L)^{-1}$ 可由收敛的 Neumann 级数求逆，直接给出**精确逆算子** $A_h^{-1} = B_h + O(h^\infty)$（与固定 $h=1$ 只能做到模去光滑化误差形成对比）。

## 18.3 波前集 $\operatorname{WF}(u)$ 与 Hörmander 奇性传播定理

当算子不再椭圆（例如双曲波动算子 $\Box = \partial_t^2 - c^2\Delta_x$ 或色散算子），其主符号在特征集上出现零点，全局参量不复存在。此时必须精确追踪奇点在余切丛 $T^*\mathbb{R}^n \setminus 0 \coloneqq \mathbb{R}^n \times (\mathbb{R}^n \setminus \{0\})$ 上的方向分布。

> [!NOTE] 定义 18.10（分布的波前集（Wavefront Set））
> 设 $u \in \mathcal{D}'(\mathbb{R}^n)$，点 $(x_0, \xi_0) \in T^*\mathbb{R}^n \setminus 0$。称 $u$ 在 $(x_0, \xi_0)$ 处**微局部光滑**（记作 $(x_0, \xi_0) \notin \operatorname{WF}(u)$），若存在光滑截断 $\varphi \in C_c^\infty(\mathbb{R}^n)$ 满足 $\varphi(x_0) \neq 0$，以及包含 $\xi_0$ 的开锥 $\Gamma \subset \mathbb{R}^n \setminus \{0\}$（即 $\forall \xi \in \Gamma,\, t > 0 \implies t\xi \in \Gamma$），使得 $\widehat{\varphi u}$ 在锥 $\Gamma$ 内快降：
>
> $$
> \forall N \in \mathbb{N},\; \exists C_N > 0 : \quad \bigl|\widehat{\varphi u}(\xi)\bigr| \le C_N\,\langle\xi\rangle^{-N}, \qquad \forall \xi \in \Gamma.
> $$
>
>   所有不满足该条件的点 $(x_0, \xi_0) \in T^*\mathbb{R}^n \setminus 0$ 构成闭锥子集，称为 $u$ 的**波前集**，记作 $\operatorname{WF}(u)$。

等价地，对 $u \in \mathcal{S}'(\mathbb{R}^n)$（或恰当支零阶拟微分算子作用于 $u \in \mathcal{D}'(\mathbb{R}^n)$），可给出坐标不变的刻画：$(x_0, \xi_0) \notin \operatorname{WF}(u)$ 当且仅当存在在 $(x_0, \xi_0)$ 处微局部椭圆的 $A \in \Psi^0$ 使 $Au \in C^\infty$，即 $\operatorname{WF}(u) = \bigcap_{A\in\Psi^0,\, Au \in C^\infty} \operatorname{Char}(A)$（其中 $\operatorname{Char}(A)$ 为 $A$ 失去椭圆性的特征集）。

> [!IMPORTANT] 命题 18.11（波前集的投影性质与微局部椭圆正则性）
> 记自然投影 $\pi : T^*\mathbb{R}^n \setminus 0 \to \mathbb{R}^n,\; (x, \xi) \mapsto x$。对任意 $u \in \mathcal{S}'(\mathbb{R}^n)$（若 $A$ 为恰当支拟微分算子或微分算子，则对任意 $u \in \mathcal{D}'(\mathbb{R}^n)$ 成立）与 $A \in \Psi^m$：
>
> 1. $\pi\bigl(\operatorname{WF}(u)\bigr) = \operatorname{sing\,supp}(u)$；特别地，$\operatorname{WF}(u) = \emptyset \iff u \in C^\infty(\mathbb{R}^n)$。
> 2. **微局部拟局部性与椭圆正则性**：$\operatorname{WF}(Au) \subseteq \operatorname{WF}(u) \subseteq \operatorname{WF}(Au) \cup \operatorname{Char}(A)$。

**证明.** 仅证 (1) 的核心方向 $\operatorname{sing\,supp}(u) \subseteq \pi(\operatorname{WF}(u))$（反向显然：若 $x_0 \notin \operatorname{sing\,supp}(u)$，取 $\varphi u \in C_c^\infty$ 则 $\widehat{\varphi u} \in \mathcal{S}$ 在所有方向快降）。设 $x_0 \notin \pi(\operatorname{WF}(u))$，则对单位球面 $S^{n-1}$ 上的每个方向 $\omega$，均有 $(x_0, \omega) \notin \operatorname{WF}(u)$，故存在截断 $\varphi_\omega$（$\varphi_\omega(x_0) \neq 0$）与开锥 $\Gamma_\omega \ni \omega$ 使 $\widehat{\varphi_\omega u}$ 在 $\Gamma_\omega$ 中快降。先将各锥缩小为包含 $\omega$ 的开锥 $\Gamma'_\omega$，使其在单位球面上的闭包仍落在 $\Gamma_\omega$ 内，再由紧致性取有限子覆盖 $\{\Gamma'_{\omega_j}\}_{j=1}^M$；缩取更小的公共截断 $\chi \in C_c^\infty$（$\chi(x_0) \neq 0$ 且 $\operatorname{supp}\chi \subset \bigcap_j \{\varphi_{\omega_j} \neq 0\}$），借局部化引理知 $\widehat{\chi u}$ 在每个 $\Gamma'_{\omega_j}$ 上皆快降，从而在整个 $\mathbb{R}^n$ 上快降。由 Fourier 逆转 $\chi u \in C_c^\infty$，即 $x_0 \notin \operatorname{sing\,supp}(u)$。 $\blacksquare$

#### 例 18.12（四类典型分布的波前集计算）

  
1. **Dirac 脉冲 $\delta_0$**：任取 $\varphi(0) \neq 0$，$\widehat{\varphi\delta_0}(\xi) = \varphi(0)$ 为非零常数，沿一切方向皆不衰减，故 $\operatorname{WF}(\delta_0) = \{(0, \xi) \mid \xi \neq 0\}$。
2. **复平面边值分布 $(x - i0)^{-1} \in \mathcal{D}'(\mathbb{R})$**：由 $\mathcal{F}(e^{-\varepsilon x} H(x))(\xi) = (\varepsilon + 2\pi i\xi)^{-1}$ 与 $\mathcal{F}^2 H(\xi) = H(-\xi)$，得 $\widehat{(x-i0)^{-1}}(\xi) = 2\pi i H(-\xi)$。于是 $\widehat{\varphi(x-i0)^{-1}}(\xi) = (\widehat{\varphi} * \widehat{u})(\xi) = 2\pi i \int_\xi^\infty \widehat{\varphi}(\zeta)\,\mathrm{d}\zeta$：当 $\xi \to +\infty$ 时快降，而 $\xi \to -\infty$ 时趋于 $2\pi i\varphi(0) \neq 0$。故 $\operatorname{WF}((x - i0)^{-1}) = \{(0, \xi) \mid \xi < 0\}$，这一**单侧波前集**区分了 $(x-i0)^{-1}$ 与 $(x+i0)^{-1}$。
3. **超平面阶跃函数 $H(x_1)$（$x = (x_1, x') \in \mathbb{R} \times \mathbb{R}^{n-1}$）**：对 $\varphi \in C_c^\infty(\mathbb{R}^n)$ 在 $x_1 > 0$ 分部积分得（$|\xi_1|\ge1$）
    
$$
\widehat{\varphi H}(\xi_1, \xi') = \frac{\mathcal{F}_{x'}\bigl(\varphi(0, \cdot)\bigr)(\xi')}{2\pi i \xi_1} + O\!\left(\langle\xi_1\rangle^{-2}\langle\xi'\rangle^{-N}\right).
$$

    在 $|\xi'|\ge c|\xi|$（$c>0$）的锥中，对 $x'$ 反复分部积分即得快降。若 $\varphi(0,x'_0)\ne0$，可固定某个 $\xi'$ 使上式首项系数非零，此时 $\xi_1\to\pm\infty$ 均仅有 $|\xi_1|^{-1}$ 阶衰减。故 $\operatorname{WF}(H(x_1)) = \{(0, x'; \xi_1, 0) \mid x' \in \mathbb{R}^{n-1},\; \xi_1 \neq 0\}$。
4. **光滑超曲面测度 $\delta_\Sigma$**：将超曲面 $\Sigma \subset \mathbb{R}^n$ 局部拉直为 $\{x_1 = 0\}$，由 $\delta(x_1) = \partial_{x_1} H(x_1)$ 及坐标变换的余切拉回不变性，波前集恰为超曲面的非零**余法丛**（conormal bundle）：
    
$$
\operatorname{WF}(\delta_\Sigma) = N^*\Sigma \setminus 0 \coloneqq \bigl\{(x, \xi) \in T^*\mathbb{R}^n \setminus 0 \;\big|\; x \in \Sigma,\; \xi \perp T_x \Sigma\bigr\}.
$$

波前集给出了分布乘积存在的一个充分条件（回应第 9 章中的问题）：

> [!IMPORTANT] 定理 18.13（Hörmander 分布乘法准则）
> 设 $u, v \in \mathcal{D}'(\mathbb{R}^n)$ 满足**无反向奇性对消条件**：不存在 $(x, \xi) \in \operatorname{WF}(u)$ 使 $(x, -\xi) \in \operatorname{WF}(v)$，等价地写成
>
> $$
> \operatorname{WF}(u) + \operatorname{WF}(v) \coloneqq \bigl\{(x, \xi + \eta) \;\big|\; (x, \xi) \in \operatorname{WF}(u),\; (x, \eta) \in \operatorname{WF}(v)\bigr\} \not\ni (x, 0).
> $$
>
>   则存在唯一典范定义的分布乘积 $u \cdot v \in \mathcal{D}'(\mathbb{R}^n)$（当 $u, v$ 光滑时退化为逐点乘积），且满足波前集估计
>
> $$
> \operatorname{WF}(u \cdot v) \subseteq \operatorname{WF}(u) \cup \operatorname{WF}(v) \cup \bigl(\operatorname{WF}(u) + \operatorname{WF}(v)\bigr).
> $$

 **机制直觉**：对光滑函数，$\widehat{\varphi^2 uv}(\xi) = \int \widehat{\varphi u}(\xi - \eta)\,\widehat{\varphi v}(\eta)\,\mathrm{d}\eta$。当不存在大频率 $\eta \to \infty$ 同时落入 $\operatorname{WF}(v)$ 的奇异锥且 $-\eta$ 落入 $\operatorname{WF}(u)$ 的奇异锥时，积分中至少有一项快速衰减以控制另一项的多项式增长。例如 $\delta_0 \cdot \delta_0$ 因 $\xi + (-\xi) = 0$ 而无定义；$(x-i0)^{-1} \cdot (x-i0)^{-1} = (x-i0)^{-2}$ 因两支波前集均在负半轴（$\xi_1 + \xi_2 < 0$ 不为零）而良定义；在 $\mathbb{R}^2$ 中 $\delta(x_1) \cdot \delta(x_2) = \delta_{(0,0)}$ 亦因法向量 $(\xi_1, 0)$ 与 $(0, \xi_2)$ 线性无关而良定义。

下面讨论线性 PDE 解的奇性在相空间中的传播规律。对任意实值光滑主符号 $p_m(x, \xi)$，定义余切丛 $T^*\mathbb{R}^n$ 上的**哈密顿向量场**（呼应卷五第 8 章辛几何）：

$$
H_{p_m} \coloneqq \sum_{j=1}^n \left(\frac{\partial p_m}{\partial \xi_j}\frac{\partial}{\partial x_j} - \frac{\partial p_m}{\partial x_j}\frac{\partial}{\partial \xi_j}\right).
$$

其积分曲线 $\gamma(s) = (x(s), \xi(s))$ 满足哈密顿正则方程 $\dot{x} = \nabla_\xi p_m(x, \xi),\; \dot{\xi} = -\nabla_x p_m(x, \xi)$；因 $\frac{\mathrm{d}}{\mathrm{d} s} p_m(\gamma(s)) = \{p_m, p_m\} = 0$，落于特征集 $\operatorname{Char}(P) = \{p_m = 0\}$ 内的积分曲线称为**零双特征线**（null bicharacteristics）。

> [!IMPORTANT] 定理 18.14（Hörmander 奇性沿双特征线传播定理）
> 设 $P \in \Psi^m$ 为**实主型**（real principal type）算子，即其主符号 $p_m(x, \xi)$ 关于 $\xi$ 齐次 $m$ 次、取实值且在特征集 $\operatorname{Char}(P) = \{p_m = 0\}$ 上满足 $\nabla_\xi p_m \neq 0$。若分布 $u \in \mathcal{S}'(\mathbb{R}^n)$（当 $P$ 为恰当支拟微分算子或微分算子时，可取任意 $u \in \mathcal{D}'(\mathbb{R}^n)$），则：
>
> 1. $\operatorname{WF}(u) \setminus \operatorname{WF}(Pu) \subseteq \operatorname{Char}(P)$；
> 2. $\operatorname{WF}(u) \setminus \operatorname{WF}(Pu)$ 在哈密顿向量场 $H_{p_m}$ 的双特征流下**保持不变**：若某条零双特征线片断 $\gamma([0, T])$ 与 $\operatorname{WF}(Pu)$ 不交，则只要 $\gamma(0) \in \operatorname{WF}(u)$，整条曲线 $\gamma([0, T])$ 必全落入 $\operatorname{WF}(u)$（反之亦然，只要一点光滑则整条双特征线皆光滑）。

**正交换子逃逸函数证明骨架.** 先借椭圆权重 $\langle D \rangle^{1-m}$ 把阶数约化至 $m = 1$。主符号 $p\in S^1$ 实值，故 $P^*-P\in\Psi^0$。第 (1) 条即命题 18.11(2)。为证第 (2) 条，设在双特征线起点 $\rho_0 = \gamma(0)$ 处 $u$ 微局部光滑（受微局部椭圆算子 $B \in \Psi^0$ 控制），且整段 $\gamma([0, T])$ 远离 $\operatorname{WF}(Pu)$。沿流管构造非负光滑**逃逸函数**（escape function） $g \in S^0$（$g \ge 0$）满足：在终点 $\rho_1 = \gamma(T)$ 附近 $g > 0$，且在 $\operatorname{Ell}(B)$ 外部沿哈密顿流严格递减：$H_p g \le -\beta g$（$\beta > 0$ 充分大）。

  取 $G = \operatorname{Op}(g) \in \Psi^0$。先对光滑函数，按第 12 章内积约定（第一变元共轭线性、第二变元线性）写出**正交换子能量恒等式**：
  
$$
2\operatorname{Im}\langle G Pu,\, G u\rangle_{L^2} = \left\langle \frac{1}{i}\bigl(P^*G^*G-G^*GP\bigr)u,\, u\right\rangle_{L^2}.
$$

  套用 Kohn–Nirenberg 交换子公式 (18.6)，算出右侧交换子部分的主符号：
  
$$
\sigma_0\!\left(\frac{1}{i}[P, G^* G]\right) = \frac{1}{i}\cdot\frac{1}{2\pi i}\{p, g^2\} = -\frac{1}{\pi}\, g\, (H_p g).
$$

  在 $\operatorname{Ell}(B)$ 之外有 $-\frac{1}{\pi} g H_p g \ge \frac{\beta}{\pi} g^2$，取 $\beta$ 足够大即可吸收 $\frac1i(P^*-P)G^*G$ 的主符号。取零阶截断 $\chi$ 在流管上微局部等于 $1$，套用**锐 Gå rding 不等式**（若 $q \in S^0$ 非负则 $\operatorname{Re}\langle \operatorname{Op}(q)u, u\rangle \ge -C\|u\|_{H^{-1/2}}^2$，见习题 18.5 的半经典证明）与 Cauchy–Schwarz 不等式，立得先验传播估计
  
$$
\|Gu\|_{L^2} \le C\bigl(\|Bu\|_{L^2} + \|G Pu\|_{L^2} + \|\chi u\|_{H^{-1/2}} +\|u\|_{H^{-N}}\bigr).
$$

  这里先将 $u$ 在流管附近作空间截断，末项以充分大的 $N$ 控制光滑化余项。以 $\langle D\rangle^s$ 共轭只引入零阶及更低阶项，配合正则化和略微缩小流管，即可将微局部正则性每次提升半阶（$H^{s-1/2} \to H^s$），递归递增至任意高阶 Sobolev 空间，即证 $\rho_1 \notin \operatorname{WF}(u)$。对 $-P$ 反向应用即得双向不变性。 $\blacksquare$

 **波动方程示例**：对波动算子 $P = D_t^2 - c^2 \sum_{j=1}^n D_{x_j}^2$，主符号为 $p(t, x; \tau, \xi) = \tau^2 - c^2|\xi|^2$，特征集为光锥 $\tau = \pm c|\xi|$。沿 $H_p$ 解得 $\dot{t} = 2\tau$、$\dot{x} = -2c^2\xi$、$\dot{\xi} = 0$，于是空间轨迹速度 $\frac{\mathrm{d} x}{\mathrm{d} t} = -\frac{c^2\xi}{\tau} = \mp c\frac{\xi}{|\xi|}$，即**波动方程的奇点沿法向光射线以速度 $c$ 传播**。

## 18.4 数值实验：STFT 与 Wigner 分布追踪相空间双特征线

为在数值上可视化波前集 $\operatorname{WF}(u)$ 与双特征线流，常用两类时频分析工具：

1. **Gabor 短时 Fourier 变换（STFT）频谱图**：$|S_u(x, \xi)|^2 \coloneqq \bigl|\int e^{-2\pi i y\cdot\xi} g(y - x) u(y)\,\mathrm{d} y\bigr|^2 \ge 0$（高斯窗 $g$），非负，窗内重叠的信号仍可产生干涉；
2. **Wigner 准概率分布**：$W_u(x, \xi) \coloneqq \int_\mathbb{R} e^{-2\pi i v\xi} u(x + \frac{v}{2})\overline{u(x - \frac{v}{2})}\,\mathrm{d} v$，与 Weyl 量子化精确对偶 $\langle u, \operatorname{Op}^w(a) u \rangle = \iint a(x, \xi) W_u(x, \xi)\,\mathrm{d} x\,\mathrm{d}\xi$，其边缘积分严格还原 $|u(x)|^2$ 与 $|\widehat{u}(\xi)|^2$。

——

#### Python / NumPy：波包按频率分裂与谐振子弯曲双特征线追踪

下方脚本演示两项相空间微局部实验：(A) 将两个处于**同一初始位置** $x_0 = 0$ 但波数不同（$\xi_1 = +1.2,\; \xi_2 = -0.8$）的高斯波包叠加，在自由色散方程 $i u_t + u_{xx} = 0$ 下演化至 $T = 0.4$，用 Gabor STFT 追踪两支波包按群速度 $v_g(\xi) = 4\pi\xi$ 分离后的相空间峰值，并同时观测 Wigner 分布的双波包量子干涉负值与精确边缘守恒；(B) 对谐振势 Schrödinger 方程 $i u_t = -\frac{1}{2}u_{xx} + \frac{1}{2}x^2 u$ 追踪波包 Wigner 质心沿弯曲哈密顿圆轨道 $(x_0\cos t + k_0\sin t,\, -x_0\sin t + k_0\cos t)$（$k = 2\pi\xi$）的运动。

```python
import numpy as np

def discrete_wigner(u: np.ndarray, dx: float):
    N = len(u)
    half = N // 2
    idx = np.arange(N)
    R = np.zeros((N, N), dtype=complex)
    for m in range(-half, half):
        # 区间外补零，避免周期折返产生额外的干涉条纹
        j = idx[abs(m):N - abs(m)]
        R[j, m % N] = u[j + m] * np.conj(u[j - m])
    # 步长 v = 2*m*dx => 频率轴缩放 0.5, 保证边缘积分精确等于 |u(x)| 平方
    W = (2.0 * dx) * np.real(np.fft.fft(R, axis=1))
    xi_w = 0.5 * np.fft.fftfreq(N, d=dx)
    dxi = 1.0 / (2.0 * N * dx)
    return W, xi_w, dxi

def gabor_stft(u: np.ndarray, x: np.ndarray, dx: float, win_sig=0.8):
    L = len(x) * dx
    diff = (x[None, :] - x[:, None] + 0.5 * L) % L - 0.5 * L
    G = np.exp(-0.5 * (diff / win_sig) ** 2)
    S = np.fft.fft(u[None, :] * G, axis=1) * dx
    return np.abs(S) ** 2, np.fft.fftfreq(len(x), d=dx)

def demo_dispersive_splitting() -> None:
    N, L = 256, 32.0
    dx = L / N
    x = np.linspace(-L / 2.0, L / 2.0, N, endpoint=False)
    xi = np.fft.fftfreq(N, d=dx)
    xi1, xi2, sig = 1.2, -0.8, 0.7
    u0 = (np.exp(-0.5 * (x / sig) ** 2) * np.exp(2j * np.pi * xi1 * x)
          + np.exp(-0.5 * (x / sig) ** 2) * np.exp(2j * np.pi * xi2 * x))
    u0 /= np.sqrt(np.sum(np.abs(u0) ** 2) * dx)
    T = 0.4
    phase = np.exp(-1j * (2.0 * np.pi * xi) ** 2 * T)
    uT = np.fft.ifft(np.fft.fft(u0) * phase)
    spec, xi_s = gabor_stft(uT, x, dx)
    pos_s = np.where(x[:, None] > 0, spec, -1.0)
    neg_s = np.where(x[:, None] < 0, spec, -1.0)
    ip, kp = np.unravel_index(np.argmax(pos_s), spec.shape)
    in_, kn = np.unravel_index(np.argmax(neg_s), spec.shape)
    W, _, dxi = discrete_wigner(uT, dx)
    marg = np.sum(W, axis=1) * dxi
    err_mx = float(np.max(np.abs(marg - np.abs(uT) ** 2)))
    x1_t, x2_t = 4.0 * np.pi * xi1 * T, 4.0 * np.pi * xi2 * T
    a1, b1 = x[ip], xi_s[kp]
    a2, b2 = x[in_], xi_s[kn]
    print(f"STFT b1: ({a1:+.3f},{b1:+.3f}) vs ({x1_t:+.3f},{xi1:+.3f})")
    print(f"STFT b2: ({a2:+.3f},{b2:+.3f}) vs ({x2_t:+.3f},{xi2:+.3f})")
    print(f"Wigner min={W.min():.3f}, marginal err={err_mx:.2e}")

def demo_harmonic_bicharacteristic() -> None:
    N, L = 256, 20.0
    dx = L / N
    x = np.linspace(-L / 2.0, L / 2.0, N, endpoint=False)
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    x0, k0, sig = 2.5, 1.0, 0.7
    u = np.exp(-0.5 * ((x - x0) / sig) ** 2) * np.exp(1j * k0 * x)
    u /= np.sqrt(np.sum(np.abs(u) ** 2) * dx)
    T, steps = np.pi / 3.0, 200
    dt = T / steps
    lin_k = np.exp(-0.5j * (k ** 2) * dt)
    pot_half = np.exp(-0.25j * (x ** 2) * dt)
    for _ in range(steps):
        u *= pot_half
        u = np.fft.ifft(np.fft.fft(u) * lin_k)
        u *= pot_half
    W, xi_w, dxi = discrete_wigner(u, dx)
    k_w = 2.0 * np.pi * xi_w
    norm_W = float(np.sum(W) * dx * dxi)
    x_bar = float(np.sum(W * x[:, None]) * dx * dxi / norm_W)
    k_bar = float(np.sum(W * k_w[None, :]) * dx * dxi / norm_W)
    x_th = x0 * np.cos(T) + k0 * np.sin(T)
    k_th = -x0 * np.sin(T) + k0 * np.cos(T)
    print(f"Harmonic Wigner=({x_bar:.4f}, {k_bar:.4f})")
    print(f"  theory orbit =({x_th:.4f}, {k_th:.4f})")

if __name__ == "__main__":
    demo_dispersive_splitting()
    demo_harmonic_bicharacteristic()
```

  **现象解读**：在实验 (A) 中，尽管两支波包初始共享相同的空间位置 $x_0 = 0$，但因为它们在相空间 $T^*\mathbb{R}$ 中占据不同的频率纤维 $\xi_1 = +1.2$ 与 $\xi_2 = -0.8$，在 $T = 0.4$ 时 Gabor STFT 捕捉到它们沿各自双特征线分裂至 $(+6.000, +1.188)$ 与 $(-4.000, -0.812)$（与理论群速度位置 $(+6.032, +1.200)$、$(-4.021, -0.800)$ 在网格分辨率内一致）；同时离散 Wigner 分布空间边缘误差为 $8.33 \times 10^{-17}$，并在两波包之间呈现 $\min W = -1.736 < 0$ 的量子相干负条纹。在实验 (B) 中，二次势场的量子修正严格为零，波包的 Wigner 质心 $(2.1160, -1.6651)$ 与经典哈密顿圆轨道理论值 $(2.1160, -1.6651)$ 吻合至四位小数。

——

> [!NOTE] 多维视角贯通：微局部分析连接调和分析、量子力学与整体几何
> - **泛函与 PDE 统一（第 9–16 章合流）**：拟微分算子将第 9 章常系数 Fourier 乘子、第 10 章 Calderón–Zygmund 奇异积分与第 16 章变系数椭圆正则性统一在同一框架内——参量构造可直接推出高阶椭圆正则性。
> - **量子–经典对应（第 12 章与卷五第 8 章辛几何）**：Weyl 量子化把 $T^*\mathbb{R}^n$ 上的实值可观测量映射为形式自伴算子，交换子主符号 $\frac{h}{2\pi i}\{a, b\}$ 表明 Poisson 几何是量子算子代数的 $O(h)$ 一阶近似，而 Hörmander 奇性传播定理正是几何光学与量子半经典对应（Egorov 定理）的严格分析表述。
> - **迈向指标定理（卷五第 19 章）**：在紧流形上，椭圆拟微分算子的参量误差属于 $\Psi^{-\infty}$（从而为紧算子），直接证明任意椭圆算子皆为 Fredholm 算子，为 Atiyah–Singer 指标定理提供了核心分析工具。

## 本章习题

1. **18.1** **[基础]**
    固定指标 $j \in \{1, \dots, n\}$，考察多项式符号 $a(x, \xi) = x_j \xi_j$。该符号随 $x_j$ 线性无界增长而不属全域一致符号类 $S^1$，但在 $\mathcal{S}(\mathbb{R}^n)$ 上仍可通过式 (18.2) 与 (18.3) 良定义左量子化与 Weyl 量子化。在全卷归一化 $D_{x_j} = \frac{1}{2\pi i}\partial_{x_j}$ 下：
    (a) 计算左量子化 $\operatorname{Op}(a) u = x_j D_{x_j} u$ 的形式 $L^2$ 伴随 $\operatorname{Op}(a)^*$，验证其不等于 $\operatorname{Op}(a)$；
    (b) 直接依据 (18.3) 算出 Weyl 量子化 $\operatorname{Op}^w(a) u = \frac{1}{2}(x_j D_{x_j} + D_{x_j} x_j) u$，并验证其严格形式自伴。
2. **18.2** **[基础]**
    利用例 18.12 与 Hörmander 分布乘法准则（定理 18.13），在 $\mathbb{R}^2$ 中精确计算以下三个分布的波前集：
    (a) $u_1(x_1, x_2) = \delta(x_1)$；
    (b) 乘积 $u_2(x_1, x_2) = \delta(x_1) \cdot \delta(x_2) = \delta_{(0,0)}$（验证乘法准则满足并给出结果）；
    (c) 单位圆盘特征函数 $u_3 = \mathbf{1}_{B_1(0)}$（提示：边界单位圆 $S^1$ 为光滑超曲面）。
3. **18.3** **[进阶]**
    设 $V \in C^\infty_b(\mathbb{R}^n)$ 为有界光滑势函数，考察二阶椭圆算子 $A = -\Delta + V(x) = \operatorname{Op}(a) \in \Psi^2$，其符号在全卷约定下为 $a(x, \xi) = 4\pi^2|\xi|^2 + V(x)$。利用定理 18.4 与定理 18.8，在高频区 $|\xi| \ge 1$ 上显式写出左参量 $B \sim \operatorname{Op}(b_0 + b_1 + b_2 + \cdots)$ 的前三项符号 $b_0 \in S^{-2},\; b_1 \in S^{-3},\; b_2 \in S^{-4}$，使得 $(b_0 + b_1 + b_2) \# a - 1 \in S^{-3}$。
4. **18.4** **[进阶]**
    设 $u \in \mathcal{S}(\mathbb{R})$，考察一维 Wigner 分布 $W_u(x, \xi) = \int_\mathbb{R} e^{-2\pi i v\xi} u(x + \frac{v}{2})\overline{u(x - \frac{v}{2})}\,\mathrm{d} v$。
    (a) 严格证明两条边缘分布恒等式：$\int_\mathbb{R} W_u(x, \xi)\,\mathrm{d}\xi = |u(x)|^2$ 与 $\int_\mathbb{R} W_u(x, \xi)\,\mathrm{d} x = |\widehat{u}(\xi)|^2$；
    (b) 若 $u(x, t)$ 求解谐振子 Schrödinger 方程 $i u_t = -\frac{1}{2}u_{xx} + \frac{1}{2}x^2 u$，直接对 $W_u(x, \xi, t)$ 求时间导数证明它精确满足经典 Liouville 输运方程（无高阶量子修正项）：
    
$$
\partial_t W_u + 2\pi\xi\,\partial_x W_u - \frac{x}{2\pi}\,\partial_\xi W_u = 0.
$$
5. **18.5** **[挑战]**
    （**相干态与半经典锐 Gå rding 不等式**）设 $a \in S^0(\mathbb{R}^n \times \mathbb{R}^n)$ 为实值非负符号（$a(x, \xi) \ge 0$）。对每个 $h \in (0, 1]$ 与 $(q, p) \in \mathbb{R}^{2n}$，引入 $L^2$-单位归一化高斯相干态
    
$$
\phi_{q, p}^h(y) \coloneqq \left(\frac{2}{h}\right)^{n/4} \exp\!\left(-\frac{\pi}{h}|y - q|^2 + \frac{2\pi i}{h}(y - q)\cdot p\right),
$$

    并定义 **anti-Wick（Husimi–Toeplitz）量子化** $\operatorname{Op}_h^{\mathrm{AW}}(a)$ 为
    
$$
\bigl\langle \operatorname{Op}_h^{\mathrm{AW}}(a) u,\, v\bigr\rangle_{L^2} \coloneqq h^{-n}\iint_{\mathbb{R}^{2n}} a(q, p)\,\langle u, \phi_{q,p}^h\rangle_{L^2}\,\overline{\langle v, \phi_{q,p}^h\rangle_{L^2}}\,\mathrm{d} q\,\mathrm{d} p.
$$

    (a) 证明 $\langle \operatorname{Op}_h^{\mathrm{AW}}(a) u, u \rangle_{L^2} \ge 0$ 对一切 $u \in \mathcal{S}(\mathbb{R}^n)$ 恒成立；
    (b) 证明 $\operatorname{Op}_h^{\mathrm{AW}}(a) = \operatorname{Op}_h^w(a * G_h)$，其中光滑高斯核为 $G_h(z) = (2/h)^n e^{-2\pi|z|^2/h}$（$z \in \mathbb{R}^{2n}$）；
    (c) 展开并证明 $h^{-1}(a * G_h - a)$ 在 $S^0_{0,0}$ 中关于 $h \in (0, 1]$ 一致有界，结合 Calderón–Vaillancourt 定理（定理 18.5），导出**半经典锐 Gå rding 不等式**：存在常数 $C > 0$ 使 $\langle \operatorname{Op}_h^w(a) u, u\rangle_{L^2} \ge -C h\|u\|_{L^2}^2$。
6. **18.6** **[编程]**
    编写自包含 Python（NumPy）脚本完成两项数值验证：(a) 在周期区间 $[0, 1)$ 的 $N = 128$ 均匀网格上矩阵化构造左量子化 $\operatorname{Op}_h(a)$ 与 Weyl 量子化 $\operatorname{Op}_h^w(a)$（取实符号 $a(x,\eta) = (1 + 0.5\cos 4\pi x)\langle\eta\rangle^{-1}$ 与 $b(x,\eta) = \sin(4\pi x)\,\eta\langle\eta\rangle^{-2}$），检验 $\operatorname{Op}_h^w(a)$ 在机器精度下严格 Hermite 而 $\operatorname{Op}_h(a)$ 非自伴，并取 $h = 0.1, 0.05, 0.025$ 在光滑振荡态上验证 $\frac{2\pi i}{h}[\operatorname{Op}_h(a), \operatorname{Op}_h(b)] - \operatorname{Op}_h(\{a, b\}) = O(h)$ 的一阶收敛率；(b) 求解一维波动方程 $u_{tt} = c^2 u_{xx}$（$c = 2$，$u_0(x) = e^{-x^2/(2\cdot 0.6^2)}\cos(2\pi \cdot 1.5 x)$，$u_t(x, 0) = 0$）至 $T = 2.0$，用 Gabor STFT 频谱图验证相空间能量分裂至四条双特征支路 $(\pm cT, \pm \xi_0) = (\pm 4.0, \pm 1.5)$。
