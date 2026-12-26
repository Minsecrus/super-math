# 第 15 章 Sobolev 空间、紧嵌入与现代变分法

> [!TIP] 为什么经典 $C^1$ 空间装不下变分极小元？
> Dirichlet 原理试图通过极小化静电/膜能量泛函 $J(u) = \int_\Omega \frac{1}{2}|\nabla u|^2\,\mathrm{d} x$ 来求解 Laplace 方程。然而正如实数系需要补全有理数 Cauchy 列，古典光滑空间 $C^1(\overline{\Omega})$ 在能量范数下**并不完备**：一列能量单调逼近下确界的 $C^1$ 函数可能发展出尖角、折痕乃至奇点，其极限不再属于 $C^1$。
>
>   现代分析学的处理思路是：先将偏导数放宽至第 9 章分布意义下的**弱导数**，在 $L^p$ 完备空间中构造 **Sobolev 空间** $W^{k,p}(\Omega)$；再借由**标度临界指数**与**紧嵌入定理**在无穷维空间中抽取强收敛子列，从而将偏微分方程解的存在性转化为变分极小元与山路鞍点问题。

## 15.1 弱导数、Sobolev 空间、迹定理与标度临界指数

### 15.1.1 弱导数与 Sobolev 空间的完备性、自反性

设 $\Omega \subseteq \mathbb{R}^n$ 为非空开集。对多重指标 $\alpha = (\alpha_1, \dots, \alpha_n) \in \mathbb{N}_0^n$，记 $|\alpha| = \alpha_1 + \cdots + \alpha_n$ 与 $D^\alpha = \partial_{x_1}^{\alpha_1}\cdots\partial_{x_n}^{\alpha_n}$。

> [!NOTE] 定义 15.1（弱导数与 Sobolev 空间）
> 设 $u \in L^1_{\mathrm{loc}}(\Omega)$。若存在 $v \in L^1_{\mathrm{loc}}(\Omega)$ 使得对一切光滑紧支检验函数 $\varphi \in C_c^\infty(\Omega)$ 均有分布分部积分恒等式
>
> $$
> \int_\Omega u(x)\, D^\alpha \varphi(x)\,\mathrm{d} x = (-1)^{|\alpha|} \int_\Omega v(x)\,\varphi(x)\,\mathrm{d} x,
> $$
>
>   则称 $v$ 为 $u$ 的 $\alpha$ 阶**弱导数**（weak derivative），仍记作 $D^\alpha u \coloneqq v$（由变分基本引理，$v$ 在几乎处处意义下唯一）。
>
>   对整数 $k \ge 0$ 与指数 $1 \le p \le \infty$，定义 **Sobolev 空间**
>
> $$
> W^{k,p}(\Omega) \coloneqq \bigl\{u \in L^p(\Omega) \;\big|\; \forall |\alpha| \le k,\; D^\alpha u \text{ 存在且属 } L^p(\Omega)\bigr\},
> $$
>
>   赋范数（$1 \le p < \infty$ 与 $p = \infty$ 分别取）：
>
> $$
> \|u\|_{W^{k,p}(\Omega)} \coloneqq
>     \begin{cases}
>       \Bigl(\sum_{|\alpha| \le k} \|D^\alpha u\|_{L^p(\Omega)}^p\Bigr)^{1/p}, & 1 \le p < \infty, \\
>       \max_{|\alpha| \le k} \|D^\alpha u\|_{L^\infty(\Omega)}, & p = \infty.
>     \end{cases}
> $$
>
>   特别地，当 $p = 2$ 时记 $H^k(\Omega) \coloneqq W^{k,2}(\Omega)$，它配内积 $\langle u, v \rangle_{H^k} \coloneqq \sum_{|\alpha|\le k} \int_\Omega \overline{D^\alpha u}\,D^\alpha v\,\mathrm{d} x$ 构成 Hilbert 空间。

#### 例 15.2（有尖角者可弱微，有跳跃者不可弱微）

  在 $\Omega = (-1, 1)$ 上，折线函数 $u(x) = |x|$ 虽在 $x = 0$ 经典不可微，但对任意 $\varphi \in C_c^\infty((-1,1))$ 分段分部积分得 $\int_{-1}^1 |x|\varphi'(x)\,\mathrm{d} x = -\int_{-1}^1 \operatorname{sgn}(x)\varphi(x)\,\mathrm{d} x$，故其弱导数 $u' = \operatorname{sgn} \in L^\infty$，从而 $|x| \in W^{1,\infty}(-1,1)$。相反，阶跃函数 $H(x) = \mathbf{1}_{(0,1)}(x)$ 满足 $\int_{-1}^1 H\varphi'\,\mathrm{d} x = -\varphi(0)$；其第 9 章分布导数为 Dirac 测度 $\delta_0$，无法由任何 $L^1_{\mathrm{loc}}$ 函数表示，故 $H \notin W^{1,1}(-1,1)$。

> [!IMPORTANT] 定理 15.3（$W^{k,p}(\Omega)$ 的完备性、可分性与自反性）
> 对任意开集 $\Omega \subseteq \mathbb{R}^n$、$k \ge 0$ 与 $1 \le p \le \infty$，$W^{k,p}(\Omega)$ 是 **Banach 空间**；当 $1 \le p < \infty$ 时它**可分**；当 $1 < p < \infty$ 时它**自反**（特别地 $H^k(\Omega)$ 为可分 Hilbert 空间）。

**证明.** **完备性**：设 $(u_m)$ 为 $W^{k,p}(\Omega)$ 中的 Cauchy 序列。由范数定义，对每个满足 $|\alpha| \le k$ 的多重指标，$(D^\alpha u_m)$ 均是 $L^p(\Omega)$ 中的 Cauchy 序列。由第 6 章 $L^p$ 空间的完备性，存在极限函数 $u \in L^p(\Omega)$ 与 $v_\alpha \in L^p(\Omega)$ 使 $u_m \to u$ 且 $D^\alpha u_m \to v_\alpha$ 于 $L^p(\Omega)$。任取 $\varphi \in C_c^\infty(\Omega)$，因 $\varphi, D^\alpha\varphi \in L^{p'}(\Omega)$，由 Hölder 不等式可在弱导数定义式中安全取极限：
  
$$
\begin{aligned}
\int_\Omega u\, D^\alpha\varphi\,\mathrm{d} x
    &= \lim_{m\to\infty} \int_\Omega u_m\, D^\alpha\varphi\,\mathrm{d} x \\
    &= \lim_{m\to\infty} (-1)^{|\alpha|} \int_\Omega (D^\alpha u_m)\,\varphi\,\mathrm{d} x
    = (-1)^{|\alpha|} \int_\Omega v_\alpha\,\varphi\,\mathrm{d} x.
\end{aligned}
$$

  故 $D^\alpha u = v_\alpha \in L^p(\Omega)$，且 $\|u_m - u\|_{W^{k,p}} \to 0$。

  **可分性与自反性**：记 $N = \#\{\alpha \in \mathbb{N}_0^n \mid |\alpha| \le k\}$，构造线性等距嵌入 $J : W^{k,p}(\Omega) \to (L^p(\Omega))^N$，$J(u) = (D^\alpha u)_{|\alpha| \le k}$（乘积空间配 $\ell^p$ 范数）。由完备性知 $\operatorname{im}(J)$ 是 $(L^p(\Omega))^N$ 的闭线性子空间。因有限乘积保持第 6、11 章中 $L^p$ 的可分性（$1 \le p < \infty$）与自反性（$1 < p < \infty$），且闭子空间继承这两项性质，命题证毕。 $\blacksquare$

### 15.1.2 Meyers–Serrin 逼近、零边值空间与 Sobolev 迹定理

在全空间 $\mathbb{R}^n$ 上，标准磨光卷积 $\eta_\varepsilon * u$ 加截断函数 $\chi(x/R)$ 立证 $C_c^\infty(\mathbb{R}^n)$ 在 $W^{k,p}(\mathbb{R}^n)$（$1 \le p < \infty$）中稠密。而在一般开域 $\Omega$ 上，光滑函数直到内部仍可逼近一切 Sobolev 函数：

> [!IMPORTANT] 定理 15.4（Meyers–Serrin 定理，$H = W$）
> 对任意开集 $\Omega \subseteq \mathbb{R}^n$、$k \ge 0$ 与 $1 \le p < \infty$，$C^\infty(\Omega) \cap W^{k,p}(\Omega)$ 在 $W^{k,p}(\Omega)$ 中稠密。

**证明思路**：将 $\Omega$ 用递增紧子域耗尽 $\Omega = \bigcup_{j=1}^\infty \Omega_j$（$\Omega_j \subset\subset \Omega_{j+1}$），令环壳 $V_j = \Omega_{j+1} \setminus \overline{\Omega}_{j-1}$ 并取从属于 $\{V_j\}$ 的光滑单位分解 $\{\psi_j\}$。对每块 $\psi_j u$ 选充分小半径 $\varepsilon_j > 0$ 作磨光使 $\operatorname{supp}(\eta_{\varepsilon_j} * (\psi_j u)) \subset V_j$ 且 $\|\eta_{\varepsilon_j} * (\psi_j u) - \psi_j u\|_{W^{k,p}} < \varepsilon 2^{-j}$；求和 $v \coloneqq \sum_{j=1}^\infty \eta_{\varepsilon_j} * (\psi_j u)$ 局部有限故属 $C^\infty(\Omega)$，且 $\|v - u\|_{W^{k,p}(\Omega)} < \varepsilon$。

当 $\Omega \subsetneq \mathbb{R}^n$ 时，$C_c^\infty(\Omega)$ 通常不再稠密，其闭包定义为**零边值 Sobolev 空间**

$$
W_0^{k,p}(\Omega) \coloneqq \overline{C_c^\infty(\Omega)}^{\|\cdot\|_{W^{k,p}}}, \qquad H_0^k(\Omega) \coloneqq W_0^{k,2}(\Omega).
$$

（对有界 Lipschitz 域和 $1\le p<\infty$，$u \in W_0^{2,p}(\Omega)$ 意味着 $u$ 与 $\nabla u$ 在边界上*同时*为零；仅要求 Dirichlet 零边值 $u|_{\partial\Omega} = 0$ 的二阶光滑解应取 $W^{2,p}(\Omega) \cap W_0^{1,p}(\Omega)$。）

单凭 $L^p(\Omega)$ 范数无法控制函数在边界上的取值——例如在 $(0, 1)$ 上 $\varphi_\varepsilon(x) = e^{-x^2/\varepsilon}$ 满足 $\|\varphi_\varepsilon\|_{L^1} \to 0$，却恒有 $\varphi_\varepsilon(0) = 1$，故逐点限制算子在 $L^1$ 中无界。然而一阶弱导数的存在赋予了 Sobolev 函数清晰的边界意义：

> [!IMPORTANT] 定理 15.5（Sobolev 迹定理）
> 设 $\Omega \subset \mathbb{R}^n$ 为边界 $\partial\Omega$ 属 $C^1$（或 Lipschitz）类的有界开域（或半空间 $\mathbb{R}^n_+$），$1 \le p < \infty$。则存在唯一的有界线性**迹算子**（trace operator）
>
> $$
> T : W^{1,p}(\Omega) \longrightarrow L^p(\partial\Omega), \qquad \|Tu\|_{L^p(\partial\Omega)} \le C\|u\|_{W^{1,p}(\Omega)},
> $$
>
>   满足：对一切 $u \in C(\overline{\Omega}) \cap W^{1,p}(\Omega)$ 有 $Tu = u|_{\partial\Omega}$，且其核恰为零边值空间 $\ker T = W_0^{1,p}(\Omega)$。当 $p = 2$ 时，像空间恰为分数阶 Sobolev 空间 $H^{1/2}(\partial\Omega)$（向边界限制损失半阶导数，精确定义见第 15.2 节定义 15.10）。

**证明.** 通过边界局部拉直与单位分解，核心可化归至半空间 $\mathbb{R}^n_+ = \{(x', x_n) \mid x' \in \mathbb{R}^{n-1},\, x_n > 0\}$。因 $C_c^\infty(\overline{\mathbb{R}^n_+})$ 在 $W^{1,p}(\mathbb{R}^n_+)$ 中稠密（借延拓与磨光），先对 $u \in C_c^\infty(\overline{\mathbb{R}^n_+})$ 沿法向由微积分基本定理估算：
  
$$
|u(x', 0)|^p = -\int_0^\infty \partial_{x_n}\bigl(|u(x', t)|^p\bigr)\,\mathrm{d} t
    \le p \int_0^\infty |u(x', t)|^{p-1}\,|\partial_n u(x', t)|\,\mathrm{d} t.
$$

  关于 $x' \in \mathbb{R}^{n-1}$ 积分，并对右端应用 Hölder 不等式（$p=1$ 时直接得证；$p > 1$ 时利用 $p'(p-1) = p$）与 Young 不等式：
  
$$
\begin{aligned}
\int_{\mathbb{R}^{n-1}} |u(x', 0)|^p\,\mathrm{d} x'
    &\le p \left(\int_{\mathbb{R}^n_+} |u|^p\,\mathrm{d} x\right)^{1 - 1/p} \left(\int_{\mathbb{R}^n_+} |\partial_n u|^p\,\mathrm{d} x\right)^{1/p} \\
    &\le p\,\|u\|_{W^{1,p}(\mathbb{R}^n_+)}^p.
\end{aligned}
$$

  故 $u \mapsto u(\cdot, 0)$ 在稠密子空间上有界，唯一连续延拓至 $T : W^{1,p}(\mathbb{R}^n_+) \to L^p(\mathbb{R}^{n-1})$。显然 $W_0^{1,p} \subseteq \ker T$；反之若 $Tu = 0$，则分部积分中的边界项消失，$u$ 的零延拓仍属 $W^{1,p}(\mathbb{R}^n)$。将它截断、沿 $+e_n$ 微小平移再磨光，即得 $C_c^\infty(\mathbb{R}^n_+)$ 逼近列，故 $\ker T = W_0^{1,p}$。

  当 $p=2$ 时，记 $U(\xi,t)$ 为 $u(x',t)$ 关于 $x'$ 的 Fourier 变换。对 $|U|^2$ 沿 $t$ 积分得

$$
\langle\xi\rangle |U(\xi,0)|^2
    \le \int_0^\infty \bigl(\langle\xi\rangle^2 |U|^2+|\partial_tU|^2\bigr)\,\mathrm{d} t.
$$

  再对 $\xi$ 积分即得 $H^{1/2}$ 迹估计。反之，对任意 $g\in H^{1/2}(\mathbb{R}^{n-1})$，取 $U(\xi,t)=e^{-t\langle\xi\rangle}\widehat g(\xi)$，上式取等号。由 Plancherel 定理，逆变换所得 $u$ 属于 $H^1$ 且 $Tu=g$。 $\blacksquare$

### 15.1.3 标度分析与临界指数

在尝试证明任何全空间嵌入估计 $\|u\|_{L^q(\mathbb{R}^n)} \le C\|\nabla u\|_{L^p(\mathbb{R}^n)}$ 之前，可先作一步**伸缩标度分析**来确定唯一可能的指数。对任意 $\lambda > 0$，定义伸缩函数 $u_\lambda(x) \coloneqq u(\lambda x)$。作变量代换 $y = \lambda x$（$\mathrm{d} y = \lambda^n \mathrm{d} x$，且 $\nabla u_\lambda(x) = \lambda (\nabla u)(\lambda x)$），立刻算得

$$
\|u_\lambda\|_{L^q(\mathbb{R}^n)} = \lambda^{-n/q} \|u\|_{L^q(\mathbb{R}^n)}, \qquad
  \|\nabla u_\lambda\|_{L^p(\mathbb{R}^n)} = \lambda^{1 - n/p} \|\nabla u\|_{L^p(\mathbb{R}^n)}.
$$

若不等式对一切 $\lambda > 0$ 一致成立，两端的 $\lambda$-幂次必须严格相等，否则令 $\lambda \to 0^+$ 或 $\lambda \to +\infty$ 将与常数 $C$ 的存在性矛盾。于是立得

$$
-\frac{n}{q} = 1 - \frac{n}{p} \iff \frac{1}{q} = \frac{1}{p} - \frac{1}{n}
  \quad\Longrightarrow\quad q = p^* \coloneqq \frac{np}{n - p}\quad (p<n). \tag{15.1}
$$

称 $p^*$ 为 $p$ 的 **Sobolev 共轭临界指数**。标度幂次 $1 - \frac{n}{p}$ 的符号将 Sobolev 嵌入划分为三种情形：

- **次临界维数 $1 \le p < n$**：$1 - \frac{n}{p} < 0$，梯度控制将可积性从 $L^p$ 提高至 $L^{p^*}$（但函数仍未必连续、甚至可无界，见习题 15.1）。
- **超临界维数 $p > n$**：$1 - \frac{n}{p} > 0$，恰与 Hölder 半范数 $[u_\lambda]_{C^{0,\gamma}} = \lambda^\gamma [u]_{C^{0,\gamma}}$（$\gamma = 1 - \frac{n}{p}$）的标度吻合，函数自动 Hölder 连续。
- **临界维数 $p = n$（$n \ge 2$）**：$1 - \frac{n}{p} = 0$，标度不变，但临界嵌入 $W^{1,n} \hookrightarrow L^\infty$ **不成立**（反例 $u(x) = \ln\ln(1 + 1/|x|)$ 在 $B_{1/2}(0) \subset \mathbb{R}^n$ 上属 $W^{1,n}$ 却在原点发散，见习题 15.3；它仅嵌入 $\mathrm{BMO}$ 与一切 $L^q$，$q<\infty$；唯独一维 $p=n=1$ 时 $W^{1,1} \hookrightarrow L^\infty$ 成立）。

## 15.2 Sobolev 嵌入、Poincaré 不等式与紧嵌入

### 15.2.1 Gagliardo–Nirenberg–Sobolev 与 Morrey 不等式

> [!IMPORTANT] 定理 15.6（Gagliardo–Nirenberg–Sobolev 不等式）
> 设 $n \ge 2$ 且 $1 \le p < n$，$p^* = \frac{np}{n-p}$。则存在仅依赖 $n, p$ 的常数 $C = C(n, p)$，使得对一切 $u \in C_c^1(\mathbb{R}^n)$（从而对一切 $u \in W^{1,p}(\mathbb{R}^n)$）均有
>
> $$
> \|u\|_{L^{p^*}(\mathbb{R}^n)} \le C\,\|\nabla u\|_{L^p(\mathbb{R}^n)}.
> $$

**证明.** **第一步：先证核心临界情形 $p = 1$（$1^* = \frac{n}{n-1}$，Loomis–Whitney 技巧）。**
  任取 $u \in C_c^1(\mathbb{R}^n)$。对每个坐标方向 $i \in \{1, \dots, n\}$，记 $\hat{x}_i \in \mathbb{R}^{n-1}$ 为去掉 $x_i$ 后的其余 $n-1$ 个变量。由微积分基本定理，
  
$$
|u(x)| = \left|\int_{-\infty}^{x_i} \partial_i u(x_1, \dots, t, \dots, x_n)\,\mathrm{d} t\right|
    \le \int_{-\infty}^{\infty} |\partial_i u|\,\mathrm{d} x_i \eqqcolon g_i(\hat{x}_i).
$$

  注意 $g_i$ 不依赖变量 $x_i$。将 $i = 1, \dots, n$ 的不等式相乘再取 $\frac{1}{n-1}$ 次幂，得
  
$$
|u(x)|^{\frac{n}{n-1}} \le \prod_{i=1}^{n} g_i(\hat{x}_i)^{\frac{1}{n-1}}.
$$

  现在沿 $x_1, x_2, \dots, x_n$ 逐次积分。首先固定 $x_2, \dots, x_n$ 对 $x_1$ 积分：因 $g_1(\hat{x}_1)$ 不含 $x_1$ 可提出积分号外，对其余 $n-1$ 个因子应用第 6 章广义 Hölder 不等式（每个因子的指数均为 $n-1$，满足 $\sum_{i=2}^n \frac{1}{n-1} = 1$）：
  
$$
\int_{\mathbb{R}} |u|^{\frac{n}{n-1}}\,\mathrm{d} x_1
    \le g_1(\hat{x}_1)^{\frac{1}{n-1}} \prod_{i=2}^{n} \left(\int_{\mathbb{R}} g_i(\hat{x}_i)\,\mathrm{d} x_1\right)^{\frac{1}{n-1}}.
$$

  再对 $x_2$ 积分：此时右端中 $\int_{\mathbb{R}} g_2\,\mathrm{d} x_1$ 不含 $x_2$，提出积分号外，其余 $n-1$ 个因子再作指数全为 $n-1$ 的广义 Hölder 估计。依此归纳推进至 $x_n$，每一步恰好把每个 $g_i(\hat{x}_i)$ 在其余 $n-1$ 个变量上积完一遍，最终得到精确的 Loomis–Whitney 型估计：
  
$$
\int_{\mathbb{R}^n} |u|^{\frac{n}{n-1}}\,\mathrm{d} x
    \le \prod_{i=1}^{n} \left(\int_{\mathbb{R}^{n-1}} g_i(\hat{x}_i)\,\mathrm{d} \hat{x}_i\right)^{\frac{1}{n-1}}
    = \prod_{i=1}^{n} \|\partial_i u\|_{L^1(\mathbb{R}^n)}^{\frac{1}{n-1}}.
$$

  两边取 $\frac{n-1}{n}$ 次幂并由算术–几何均值不等式即得 $p = 1$ 情形（常数 $C = 1$）：
  
$$
\|u\|_{L^{\frac{n}{n-1}}(\mathbb{R}^n)} \le \prod_{i=1}^{n} \|\partial_i u\|_{L^1(\mathbb{R}^n)}^{1/n} \le \|\nabla u\|_{L^1(\mathbb{R}^n)}.
$$

  **第二步：提升至一般 $1 < p < n$。** 置 $\gamma \coloneqq \frac{p(n-1)}{n-p} > 1$，将第一步结论应用于 $v \coloneqq |u|^\gamma$（严格做法是对 $v_\delta = (|u|^2+\delta^2)^{\gamma/2} - \delta^\gamma$ 应用第一步结论后再令 $\delta \to 0^+$）。注意到 $\gamma \frac{n}{n-1} = \frac{np}{n-p} = p^*$ 且 $(\gamma - 1)p' = \frac{n(p-1)}{n-p}\cdot\frac{p}{p-1} = p^*$。由链式法则 $|\nabla(|u|^\gamma)| \le \gamma |u|^{\gamma-1}|\nabla u|$ 与 Hölder 不等式：
  
$$
\begin{aligned}
\left(\int_{\mathbb{R}^n} |u|^{p^*}\,\mathrm{d} x\right)^{\frac{n-1}{n}}
    &\le \gamma \int_{\mathbb{R}^n} |u|^{\gamma - 1} |\nabla u|\,\mathrm{d} x \\
    &\le \gamma \left(\int_{\mathbb{R}^n} |u|^{(\gamma - 1)p'}\,\mathrm{d} x\right)^{1/p'} \|\nabla u\|_{L^p(\mathbb{R}^n)} \\
    &= \gamma \left(\int_{\mathbb{R}^n} |u|^{p^*}\,\mathrm{d} x\right)^{1 - 1/p} \|\nabla u\|_{L^p(\mathbb{R}^n)}.
\end{aligned}
$$

  由于 $\frac{n-1}{n} - \bigl(1 - \frac{1}{p}\bigr) = \frac{1}{p} - \frac{1}{n} = \frac{1}{p^*}$，两边同除右侧 $L^{p^*}$ 因子即得
  
$$
\|u\|_{L^{p^*}(\mathbb{R}^n)} \le \frac{p(n-1)}{n-p}\,\|\nabla u\|_{L^p(\mathbb{R}^n)}. \qedhere
$$ $\blacksquare$

> [!IMPORTANT] 定理 15.7（Morrey 不等式）
> 设 $n < p \le \infty$，令 $\gamma \coloneqq 1 - \frac{n}{p} \in (0, 1]$。则存在常数 $C = C(n, p)$ 使对一切 $u \in W^{1,p}(\mathbb{R}^n)$，经零测集修正后的代表元 $\tilde{u} \in C^{0,\gamma}(\mathbb{R}^n)$ 满足
>
> $$
> \|\tilde{u}\|_{C^{0,\gamma}(\mathbb{R}^n)} \le C\,\|u\|_{W^{1,p}(\mathbb{R}^n)}, \qquad
>     [\tilde{u}]_{C^{0,\gamma}(\mathbb{R}^n)} \le C\,\|\nabla u\|_{L^p(\mathbb{R}^n)}.
> $$

**核心机制**：对 $u \in C_c^1(\mathbb{R}^n)$ 与球 $B_r(x)$，沿射线 $x + t\omega$（$\omega \in S^{n-1}$）积分并用球坐标化为 Riesz 位势型控制 $\overline{\int}_{B_r(x)} |u(x) - u(y)|\,\mathrm{d} y \le C \int_{B_r(x)} \frac{|\nabla u(y)|}{|x - y|^{n-1}}\,\mathrm{d} y$；再由 Hölder 不等式（因 $(n-1)p' < n \iff p > n$，核 $|x-y|^{-(n-1)}$ 属 $L^{p'}(B_r)$）得 $\overline{\int}_{B_r(x)} |u(x)-u(y)|\,\mathrm{d} y \le C r^{1-n/p}\|\nabla u\|_{L^p}$。对两点 $x, y$ 取 $r = |x-y|$ 与交集球平均作三角不等式即证 $|u(x)-u(y)| \le C |x-y|^{1-n/p}\|\nabla u\|_{L^p}$。特别地，$p = \infty$ 时 $W^{1,\infty}(\mathbb{R}^n)$ 与有界 Lipschitz 函数空间完全等同。

### 15.2.2 Poincaré 不等式与 Rellich–Kondrachov 紧嵌入

在有界域上，零边值或零均值条件排除了非零常函数，从而可用梯度范数控制函数本身：

> [!IMPORTANT] 定理 15.8（Poincaré 不等式）
> 设 $1 \le p < \infty$。
>
> 1. **零边值版本**：若开集 $\Omega \subseteq \mathbb{R}^n$ 沿某一方向（不妨设 $x_1$ 方向）有界，含于带状域 $\{a < x_1 < b\}$（宽 $L = b - a$），则对一切 $u \in W_0^{1,p}(\Omega)$ 有
>
> $$
> \|u\|_{L^p(\Omega)} \le L\,\|\nabla u\|_{L^p(\Omega)}.
> $$
>
>     从而 $\|\nabla u\|_{L^p}$ 是 $W_0^{1,p}(\Omega)$ 上的等价范数。
> 2. **均值版本**：若 $\Omega \subset \mathbb{R}^n$ 为有界连通 Lipschitz 开域，记均值 $u_\Omega \coloneqq \overline{\int}_\Omega u\,\mathrm{d} x$，则存在 $C = C(\Omega, p)$ 使对一切 $u \in W^{1,p}(\Omega)$ 有
>
> $$
> \|u - u_\Omega\|_{L^p(\Omega)} \le C\,\|\nabla u\|_{L^p(\Omega)}.
> $$

**证明.** **(1)** 只需对稠密子集 $u \in C_c^\infty(\Omega)$ 证明（外延为零至 $\mathbb{R}^n$）。对任意 $x = (x_1, x') \in \Omega$，由 $u(a, x') = 0$ 及 Hölder 不等式，
  
$$
|u(x_1, x')|^p = \left|\int_a^{x_1} \partial_1 u(t, x')\,\mathrm{d} t\right|^p
    \le (x_1 - a)^{p-1} \int_a^b |\partial_1 u(t, x')|^p\,\mathrm{d} t.
$$

  先对 $x_1 \in (a, b)$ 积分（注意 $\int_a^b (x_1 - a)^{p-1}\,\mathrm{d} x_1 = L^p/p \le L^p$），再对 $x' \in \mathbb{R}^{n-1}$ 积分，立得 $\|u\|_{L^p(\Omega)}^p \le L^p \|\partial_1 u\|_{L^p(\Omega)}^p \le L^p \|\nabla u\|_{L^p(\Omega)}^p$。

  **(2)** 借助下方紧嵌入定理 15.9 用反证法：若不存在此类常数，则存在列 $(u_k) \subset W^{1,p}(\Omega)$ 满足 $\|u_k - (u_k)_\Omega\|_{L^p} = 1$ 而 $\|\nabla u_k\|_{L^p} \to 0$。令 $v_k \coloneqq u_k - (u_k)_\Omega$，则 $(v_k)_\Omega = 0$、$\|v_k\|_{L^p} = 1$ 且 $\|\nabla v_k\|_{L^p} \to 0$，故 $(v_k)$ 在 $W^{1,p}(\Omega)$ 中有界。由 Rellich–Kondrachov 紧嵌入 $W^{1,p}(\Omega) \subset\subset L^p(\Omega)$，抽子列使 $v_{k_j} \to v$ 强收敛于 $L^p(\Omega)$；又 $\nabla v_{k_j} \to 0$ 于 $L^p$，故 $v \in W^{1,p}(\Omega)$ 且 $\nabla v = 0$。因 $\Omega$ 连通，$v$ 必为常数；由 $(v)_\Omega = \lim (v_{k_j})_\Omega = 0$ 迫使 $v \equiv 0$，与 $\|v\|_{L^p} = \lim \|v_{k_j}\|_{L^p} = 1$ 矛盾。 $\blacksquare$

> [!IMPORTANT] 定理 15.9（Rellich–Kondrachov 紧嵌入定理）
> 设 $\Omega \subset \mathbb{R}^n$ 为有界 Lipschitz 开域（若针对 $W_0^{1,p}(\Omega)$，则仅需 $\Omega$ 有界开即可）。
>
> 1. 若 $1 \le p < n$，则对一切**严格次临界**指数 $1 \le q < p^* = \frac{np}{n-p}$，自然嵌入 $W^{1,p}(\Omega) \subset\subset L^q(\Omega)$ 是**紧算子**（即 $W^{1,p}$ 中任意有界序列均含 $L^q$-强收敛子列）；
> 2. 若 $p = n$，则对一切 $1 \le q < \infty$ 均有紧嵌入 $W^{1,n}(\Omega) \subset\subset L^q(\Omega)$；
> 3. 若 $p > n$，则由 Morrey 不等式与第 2 章 Arzelà–Ascoli 定理，嵌入 $W^{1,p}(\Omega) \subset\subset C(\overline{\Omega})$ 紧致。

**核心证明链条（以 $W_0^{1,p}(\Omega)$ 为例）**：设 $(u_k)$ 在 $W_0^{1,p}(\Omega)$ 中一致有界，零延拓至 $\mathbb{R}^n$。对固定磨光核 $\eta_\varepsilon$，磨光列 $u_{k,\varepsilon} \coloneqq \eta_\varepsilon * u_k$ 在紧集 $\overline{\Omega}$ 上一致有界且梯度一致有界，故由 **Arzelà–Ascoli 定理**在 $C(\overline{\Omega})$（从而 $L^1(\Omega)$）中相对紧。又由微积分基本定理与 Fubini 换序，平移差满足 $\|u_k(\cdot + h) - u_k\|_{L^1} \le |h|\,\|\nabla u_k\|_{L^1}$，进而 $\|u_{k,\varepsilon} - u_k\|_{L^1} \le \varepsilon C \sup_k \|\nabla u_k\|_{L^p}$ 对 $k$ **一致**趋于 $0$。对角线法立证 $(u_k)$ 在 $L^1(\Omega)$ 中相对紧。最后对任意 $1 < q < p^*$，取 $\theta \in (0, 1)$ 使 $\frac{1}{q} = \frac{\theta}{1} + \frac{1-\theta}{p^*}$，由 Hölder 插值不等式与 GNS 一致界（定理 15.6）：

$$
\|u_j - u_k\|_{L^q} \le \|u_j - u_k\|_{L^1}^{\theta}\, \|u_j - u_k\|_{L^{p^*}}^{1 - \theta} \longrightarrow 0,
$$

从而将 $L^1$ 紧性提升至全部次临界 $L^q$。

> [!WARNING] 临界指数 $q = p^*$ 处的集中现象与紧性失效
> 紧嵌入 $W_0^{1,p}(\Omega) \subset\subset L^q(\Omega)$ 不能延拓至临界指数 $q = p^*$。设 $0 \in \Omega$，取非零光滑截断函数 $\varphi \in C_c^\infty(B_1(0))$（$\|\varphi\|_{L^{p^*}} > 0$），构造标度集中**泡序列**（bubble sequence）：
>
> $$
> u_k(x) \coloneqq k^{\frac{n-p}{p}}\,\varphi(kx) \in C_c^\infty(\Omega) \qquad (k \text{ 充分大}).
> $$
>
>   直接标度换元验证以下三点：
>
> 1. $\|\nabla u_k\|_{L^p} = \|\nabla\varphi\|_{L^p}$ 恒定不变，故 $(u_k)$ 在 $W_0^{1,p}(\Omega)$ 中一致有界；
> 2. 因支集 $\operatorname{supp} u_k \subset B_{1/k}(0)$ 收缩至原点，对一切 $q < p^*$ 有 $\|u_k\|_{L^q} = k^{\frac{n-p}{p} - \frac{n}{q}} \|\varphi\|_{L^q} \to 0$（当 $1 < p < n$ 时亦有 $u_k \rightharpoonup 0$ 弱收敛于 $W_0^{1,p}$）；
> 3. 然而在临界范数下，$\|u_k\|_{L^{p^*}} = \|\varphi\|_{L^{p^*}} > 0$ 保持不变。
>
>   因此 $(u_k)$ 不可能含 $L^{p^*}$-强收敛子列（若强收敛于某 $u \in L^{p^*}$，由 $u_k \to 0$ 于 $L^1$ 知 $u = 0$，与范数恒正矛盾）。正是这种由伸缩不变性诱发的能量集中缺陷，引出了 Yamabe 问题与集中紧性理论。

### 15.2.3 分数阶 Sobolev 空间 $H^s, W^{s,p}$ 与 Besov 空间 $B^s_{p,q}$

整数阶 Sobolev 空间 $W^{k,p}$ 不足以精细刻画迹空间 $H^{1/2}(\partial\Omega)$、拟微分算子映射 $H^s \to H^{s-m}$（第 18 章）以及临界尺度非线性 PDE 与奇异 SPDE（第 17、21 章）所需的非整数正则性。结合第 9 章 Fourier 变换与第 10 章 Littlewood–Paley 频率分解，可将正则阶数 $s$ 延拓至全体实数。

> [!NOTE] 定义 15.10（分数阶 Sobolev 空间、Sobolev–Slobodeckij 空间与 Besov 空间）
> 沿用全卷统一的 Fourier 归一化约定 $\widehat{u}(\xi) = \int_{\mathbb{R}^n} u(x)e^{-2\pi i x\cdot\xi}\,\mathrm{d} x$ 与日本括号 $\langle\xi\rangle \coloneqq (1 + |\xi|^2)^{1/2}$。
>
> 1. **Bessel 势分数阶 Sobolev 空间**（$s \in \mathbb{R}$）：定义 Hilbert 空间
>
> $$
> \begin{aligned}
> H^s(\mathbb{R}^n) &\coloneqq \Bigl\{u \in \mathcal{S}'(\mathbb{R}^n) \;\Big|\; \|u\|_{H^s(\mathbb{R}^n)} < \infty\Bigr\}, \\
>       \|u\|_{H^s(\mathbb{R}^n)} &\coloneqq \left(\int_{\mathbb{R}^n} \langle\xi\rangle^{2s} |\widehat{u}(\xi)|^2\,\mathrm{d}\xi\right)^{1/2}.
> \end{aligned}
> $$
>
>     借助 Bessel 势算子 $\langle D \rangle^s u \coloneqq \mathcal{F}^{-1}(\langle\xi\rangle^s \widehat{u})$，有 $\|u\|_{H^s} = \|\langle D \rangle^s u\|_{L^2}$，且对偶关系满足 $(H^s(\mathbb{R}^n))^* \cong H^{-s}(\mathbb{R}^n)$。当 $s = k \in \mathbb{N}_0$ 时，由 Plancherel 定理及 $\langle\xi\rangle^{2k} \asymp \sum_{|\alpha|\le k} (2\pi\xi)^{2\alpha}$ 知其与经典 $W^{k,2}(\mathbb{R}^n)$ 范数等价；当 $s \in (0, 1)$ 时等价于下方 $p = 2$ 的 Gagliardo 范数。
> 2. **Sobolev–Slobodeckij 空间**（Sobolev–Slobodeckij space）：设 $\Omega \subseteq \mathbb{R}^n$ 为开集，$s = m + \sigma$（$m \in \mathbb{N}_0,\; \sigma \in (0, 1)$），$1 \le p < \infty$。定义 $\sigma$ 阶 **Gagliardo 半范数**（Gagliardo seminorm）
>
> $$
> [v]_{W^{\sigma, p}(\Omega)} \coloneqq \left(\iint_{\Omega \times \Omega} \frac{|v(x) - v(y)|^p}{|x - y|^{n + \sigma p}}\,\mathrm{d} x\,\mathrm{d} y\right)^{1/p},
> $$
>
>     并定义 $W^{s,p}(\Omega) \coloneqq \bigl\{u \in W^{m,p}(\Omega) \;\big|\; \forall |\alpha| = m,\; [D^\alpha u]_{W^{\sigma,p}(\Omega)} < \infty\bigr\}$，配范数
>
> $$
> \|u\|_{W^{s,p}(\Omega)}^p \coloneqq \|u\|_{W^{m,p}(\Omega)}^p + \sum_{|\alpha| = m} [D^\alpha u]_{W^{\sigma,p}(\Omega)}^p.
> $$
>
>     在有界 Lipschitz（或 $C^1$）边界 $\partial\Omega$ 上，借局部图卡拉直与光滑单位分解即可将 $W^{\sigma,p}(\mathbb{R}^{n-1})$ 移植为 $W^{\sigma,p}(\partial\Omega)$；特别地，对 $1 < p < \infty$，定理 15.5 的迹算子是满射有界线性算子 $T : W^{1,p}(\Omega) \twoheadrightarrow W^{1 - 1/p, p}(\partial\Omega)$（向余维 $1$ 边界限制恰好损失 $1/p$ 阶正则性，$p = 2$ 时即 $H^{1/2}(\partial\Omega)$）。
> 3. **非齐次 Besov 空间**（Besov space）：直接沿用第 10 章定义 10.11 的非齐次 Littlewood–Paley 频率块算子 $\{\Delta_j\}_{j=0}^\infty$（$\Delta_0$ 为低频球截断，$\Delta_j = P_j$ 为 $j \ge 1$ 的二进圆环截断，满足 $f = \sum_{j=0}^\infty \Delta_j f$ 于 $\mathcal{S}'(\mathbb{R}^n)$）。对 $s \in \mathbb{R}$ 与 $1 \le p, q \le \infty$，其范数可紧致地写为
>
> $$
> B^s_{p,q}(\mathbb{R}^n) \coloneqq \Bigl\{f \in \mathcal{S}'(\mathbb{R}^n) \;\Big|\; \|f\|_{B^s_{p,q}} \coloneqq \bigl\|(2^{js}\|\Delta_j f\|_{L^p(\mathbb{R}^n)})_{j=0}^\infty\bigr\|_{\ell^q(\mathbb{N}_0)} < \infty\Bigr\}.
> $$

结合第 10 章命题 10.12 与本节新引入的分数阶 Sobolev–Slobodeckij 空间，$B^s_{p,q}(\mathbb{R}^n)$ 将经典正则空间统一于同一尺度谱系：除 $B^s_{2,2}(\mathbb{R}^n) = H^s(\mathbb{R}^n)$（$\forall s \in \mathbb{R}$）与 $B^s_{\infty,\infty}(\mathbb{R}^n) = C^{\lfloor s\rfloor, s - \lfloor s\rfloor}(\mathbb{R}^n)$（非整数 $s > 0$；整数阶为 Zygmund 空间 $\mathcal{C}^s_*$）外，对非整数 $s \in (0, \infty) \setminus \mathbb{N}$ 与 $1 \le p < \infty$ 亦精确有**对角等同** $B^s_{p,p}(\mathbb{R}^n) = W^{s,p}(\mathbb{R}^n)$；而当 $s < 0$ 时，$B^s_{\infty,\infty}(\mathbb{R}^n)$ 给出负阶 Hölder–Besov 分布空间 $\mathcal{C}^s$，直接用于卷七第 3 章奇异 SPDE 的白噪声正则性度量。

> [!IMPORTANT] 定理 15.11（分数阶 Sobolev 与 Besov 嵌入定理）
> 1. **Besov 标度嵌入**：设 $1 \le p_1 \le p_2 \le \infty$、$1 \le q_1 \le q_2 \le \infty$、$s_1, s_2 \in \mathbb{R}$ 满足标度等式 $s_1 - \frac{n}{p_1} = s_2 - \frac{n}{p_2}$。则存在连续嵌入 $B^{s_1}_{p_1, q_1}(\mathbb{R}^n) \hookrightarrow B^{s_2}_{p_2, q_2}(\mathbb{R}^n)$。特别地，若 $s > \frac{n}{p}$（或临界情形 $s = \frac{n}{p}$ 且 $q = 1$），则 $B^s_{p,q}(\mathbb{R}^n) \hookrightarrow C_b(\mathbb{R}^n) \subset L^\infty(\mathbb{R}^n)$；若 $s - \frac{n}{p} = \gamma \in (0, 1)$，则 $B^s_{p,q}(\mathbb{R}^n) \hookrightarrow C^{0,\gamma}(\mathbb{R}^n)$。
> 2. **分数阶 Sobolev 嵌入**：对 $H^s(\mathbb{R}^n)$，若 $0 < s < \frac{n}{2}$，则 $H^s(\mathbb{R}^n) \hookrightarrow L^{p_s}(\mathbb{R}^n)$（其中 $\frac{1}{p_s} = \frac{1}{2} - \frac{s}{n}$）；若 $s > \frac{n}{2} + k$（$k \in \mathbb{N}_0$），则 $H^s(\mathbb{R}^n) \hookrightarrow C_0^k(\mathbb{R}^n)$。对 $W^{s,p}(\mathbb{R}^n)$（$s \in (0, 1),\; 1 \le p < \infty$），当 $sp < n$ 时有 $W^{s,p}(\mathbb{R}^n) \hookrightarrow L^{\frac{np}{n-sp}}(\mathbb{R}^n)$，当 $sp > n$ 时有 $W^{s,p}(\mathbb{R}^n) \hookrightarrow C^{0, s - n/p}(\mathbb{R}^n)$。在有界 Lipschitz 域 $\Omega$ 上，对一切 $s_1 > s_2$ 均有紧嵌入 $H^{s_1}(\Omega) \subset\subset H^{s_2}(\Omega)$。

**核心证明（Bernstein 频率缩放与 Fourier 绝对可积）.** **(1)** 沿用第 10 章的 **Bernstein 不等式**：因 $\widehat{\Delta_j f}$ 支集在 $|\xi| \lesssim 2^j$，对每个 $j \ge 0$ 与 $p_1 \le p_2$ 均有 $\|\Delta_j f\|_{L^{p_2}} \lesssim 2^{jn(\frac{1}{p_1} - \frac{1}{p_2})}\|\Delta_j f\|_{L^{p_1}}$。两边同乘 $2^{j s_2}$ 并利用 $s_2 + n(\frac{1}{p_1} - \frac{1}{p_2}) = s_1$，即得 $2^{j s_2}\|\Delta_j f\|_{L^{p_2}} \lesssim 2^{j s_1}\|\Delta_j f\|_{L^{p_1}}$。再由序列空间单调嵌入 $\ell^{q_1}(\mathbb{N}_0) \hookrightarrow \ell^{q_2}(\mathbb{N}_0)$（$q_1 \le q_2$），立刻得到 $\|f\|_{B^{s_2}_{p_2, q_2}} \lesssim \|f\|_{B^{s_1}_{p_1, q_1}}$。当 $s > \frac{n}{p}$ 时取 $p_2 = \infty,\; s_2 = s - \frac{n}{p} > 0$，由 Hölder 不等式知 $\sum_{j=0}^\infty \|\Delta_j f\|_{L^\infty} \lesssim \|f\|_{B^{s_2}_{\infty, q}} \lesssim \|f\|_{B^s_{p,q}}$；因每个 $\Delta_j f \in C^\infty \cap C_b$，级数 $\sum_j \Delta_j f$ 一致收敛于有界连续函数（临界 $s = n/p,\; q = 1$ 直接给 $\sum_j \|\Delta_j f\|_{L^\infty} \lesssim \|f\|_{B^{n/p}_{p,1}}$）。当 $s - \frac{n}{p} = \gamma \in (0, 1)$ 时，上述嵌入直接给出 $B^s_{p,q} \hookrightarrow B^\gamma_{\infty,\infty} = C^{0,\gamma}$。

  **(2)** 证 $H^s(\mathbb{R}^n) \hookrightarrow C_0^k(\mathbb{R}^n)$（$s > \frac{n}{2} + k$）：对任意 $|\alpha| \le k$，由 Cauchy–Schwarz 不等式，
  
$$
\int_{\mathbb{R}^n} |\xi^\alpha \widehat{u}(\xi)|\,\mathrm{d}\xi
    \le \left(\int_{\mathbb{R}^n} \langle\xi\rangle^{2(k-s)}\,\mathrm{d}\xi\right)^{1/2} \|u\|_{H^s(\mathbb{R}^n)} < \infty
$$

  （因 $2(s - k) > n$ 保证极坐标积分收敛）。于是 $\xi^\alpha \widehat{u} \in L^1(\mathbb{R}^n)$，由第 9 章 Fourier 逆转与 Riemann–Lebesgue 引理，立得 $D^\alpha u \in C_0(\mathbb{R}^n)$ 且 $\|u\|_{C^k} \le C_{n,s}\|u\|_{H^s}$。对于次临界情形 $0 < s < \frac{n}{2}$，将 $u = \mathcal{F}^{-1}(\langle\xi\rangle^{-s}\,\langle\xi\rangle^s\widehat{u})$ 写为 Bessel 核 $G_s$（满足 $0 < G_s(x) \lesssim |x|^{-(n-s)}$ 近原点且指数衰减于无穷远）与 $L^2$ 函数的卷积，套用第 6 章 Hardy–Littlewood–Sobolev 分数阶积分不等式（定理 6.17，亦用于第 17 章 Strichartz 估计；或直接由 $H^s = B^s_{2,2} \hookrightarrow B^0_{p_s, 2} \hookrightarrow L^{p_s}$，因 $p_s > 2$ 时 Littlewood–Paley 定理给出 $B^0_{p_s,2} \hookrightarrow L^{p_s}$）即证 $H^s \hookrightarrow L^{p_s}$。 $\blacksquare$

## 15.3 现代变分法：直接法、Euler–Lagrange 与山路引理

### 15.3.1 变分直接法与凸积分泛函

在无穷维空间中，闭有界集不再强紧，但第 11 章自反 Banach 空间的**弱紧性**提供了变分极小化的基本工具：

> [!IMPORTANT] 定理 15.12（变分直接法存在性定理）
> 设 $X$ 为自反 Banach 空间，$M \subseteq X$ 为非空弱序列闭子集（例如任意闭凸子集，由第 11 章 Mazur 引理保证）。设泛函 $J : M \to (-\infty, +\infty]$ 真（不恒为 $+\infty$）且满足：
>
> 1. **强制性**（coercivity）：当 $u \in M$ 且 $\|u\|_X \to \infty$ 时，$J(u) \to +\infty$；
> 2. **弱序列下半连续性**（wlsc）：若 $u_k \in M$ 满足 $u_k \rightharpoonup u$（弱收敛），则
>
> $$
> J(u) \le \liminf_{k \to \infty} J(u_k).
> $$
>
>   则 $J$ 在 $M$ 上有下界且至少在某一点 $u^* \in M$ 处取达全局最小值 $J(u^*) = \inf_{u \in M} J(u)$。

**证明.** 令 $m \coloneqq \inf_{u \in M} J(u) < +\infty$，取极小化序列 $(u_k) \subset M$ 使 $J(u_k) \to m$。因为 $J(u_k)$ 上方有界，由强制性 (1) 知 $(u_k)$ 在 $X$ 中必有界。因 $X$ 自反，由第 11 章 Eberlein–Šmulian 定理（定理 11.15）与 Kakutani 自反弱紧定理（定理 11.14），可抽出弱收敛子列 $u_{k_j} \rightharpoonup u^*$。由 $M$ 弱序列闭知 $u^* \in M$。最后应用弱序列下半连续性 (2)：
  
$$
m \le J(u^*) \le \liminf_{j \to \infty} J(u_{k_j}) = m,
$$

  从而 $m > -\infty$ 且 $J(u^*) = m$，极小元存在。 $\blacksquare$

如何检验泛函 $J$ 弱序列下半连续？最根本的判准是**凸性**：若 $J : X \to \mathbb{R}$ 凸且强下半连续（特别地连续），则其任意下水平集 $\{J \le c\}$ 均闭凸，由 Mazur 引理必弱闭，从而 $J$ 自动弱序列下半连续。对积分泛函 $J(u) = \int_\Omega L(x, u, \nabla u)\,\mathrm{d} x$，若 $L$ 可测、关于 $(z,p)$ 连续且有可积下界，则由 Tonelli 定理，关于梯度变量 $p$ 的**凸性**即可保证弱序列下半连续；若对 $p$ 非凸，则可能因高频锯齿震荡导致极小元不存在。

> [!WARNING] 非凸梯度的 Bolza 锯齿反例：下确界不可达
> 考察 $W_0^{1,4}(0, 1)$ 上的双井梯度泛函
>
> $$
> J(u) = \int_0^1 \left[\frac{1}{2}\bigl((u'(x))^2 - 1\bigr)^2 + \frac{1}{2}u(x)^2\right]\mathrm{d} x \ge 0.
> $$
>
>   构造周期 $1/k$、斜率恒为 $\pm 1$、振幅 $\frac{1}{2k}$ 的三角锯齿列 $u_k \in W_0^{1,4}(0,1)$。因几乎处处 $|u_k'| = 1$，首项恒为零，故 $J(u_k) = \frac{1}{2}\int_0^1 u_k^2\,\mathrm{d} x = \frac{1}{24 k^2} \to 0$。尽管 $u_k \to 0$ 一致收敛（且在 $W_0^{1,4}$ 弱收敛于 $0$），却有 $J(0) = \frac{1}{2} > 0 = \lim J(u_k)$。并且 $J(u) = 0$ 要求同时 $u \equiv 0$ 与 $|u'| \equiv 1$ 几乎处处成立，这是不可能的。失败根源在于 $p \mapsto (p^2-1)^2$ 非凸，破坏了弱下半连续性。

#### 例 15.13（Dirichlet 能量泛函与弱 Euler–Lagrange 方程）

  设 $\Omega \subset \mathbb{R}^n$ 有界开，$f \in L^2(\Omega)$。在 Hilbert 空间 $H_0^1(\Omega)$（赋等价梯度范数 $\|\nabla u\|_{L^2}$）上考察 Dirichlet 能量
  
$$
J(u) \coloneqq \frac{1}{2}\int_\Omega |\nabla u|^2\,\mathrm{d} x - \int_\Omega f u\,\mathrm{d} x.
$$

  由 Poincaré 不等式与 Young 不等式，$J(u) \ge \frac{1}{2}\|\nabla u\|_2^2 - C_P\|f\|_2\|\nabla u\|_2 \ge \frac{1}{4}\|\nabla u\|_2^2 - C_P^2\|f\|_2^2$，强制成立；且 $J$ 严格凸、连续，故由定理 15.12 存在**唯一**极小元 $u^* \in H_0^1(\Omega)$。对任意 $v \in H_0^1(\Omega)$ 考察标量函数 $g(\varepsilon) = J(u^* + \varepsilon v)$ 在 $\varepsilon = 0$ 的驻点条件 $g'(0) = 0$，即得弱 **Euler–Lagrange 方程**（Poisson 方程 $-\Delta u = f$ 的弱形式）：
  
$$
\int_\Omega \nabla u^* \cdot \nabla v\,\mathrm{d} x = \int_\Omega f v\,\mathrm{d} x, \qquad \forall v \in H_0^1(\Omega).
$$

### 15.3.2 非凸临界点理论：Palais–Smale 条件与山路引理

许多非线性 PDE（如超线性半线性椭圆方程 $-\Delta u = |u|^{q-2}u$，$2 < q < 2^*$）对应的能量泛函

$$
J(u) = \frac{1}{2}\int_\Omega |\nabla u|^2\,\mathrm{d} x - \frac{1}{q}\int_\Omega |u|^q\,\mathrm{d} x
$$

沿射线 $t u$（$u \neq 0$）满足 $J(t u) = \frac{t^2}{2}\|\nabla u\|_2^2 - \frac{t^q}{q}\|u\|_q^q \to -\infty$（$t \to +\infty$），**下方无界**，变分直接法不再适用。此时非平凡解不再是极小元，而是连接局部极小点 $u=0$ 与负值区域 $J(e) \le 0$ 之间极小极大路径上的**鞍点（山路临界点）**。

> [!NOTE] 定义 15.14（Palais–Smale 紧性条件）
> 设 $X$ 为 Banach 空间，$J \in C^1(X, \mathbb{R})$，$c \in \mathbb{R}$。称 $J$ 在水平 $c$ 处满足 **Palais–Smale 条件**（简记 $(\mathrm{PS})_c$），若任意满足 $J(u_k) \to c$ 且 $\|J'(u_k)\|_{X^*} \to 0$ 的序列 $(u_k) \subset X$（称为 $(\mathrm{PS})_c$ 序列）均存在**强收敛**子列。

> [!IMPORTANT] 定理 15.15（Ambrosetti–Rabinowitz 山路引理（Mountain Pass Theorem））
> 设 $X$ 为 Banach 空间，$J \in C^1(X, \mathbb{R})$ 满足 $J(0) = 0$，且具有如下**山路几何**：
>
> 1. 存在半径 $r > 0$ 与高度 $\alpha > 0$，使球面上恒有 $J(u) \ge \alpha$（$\forall \|u\|_X = r$）；
> 2. 存在球外一点 $e \in X$（$\|e\|_X > r$）满足 $J(e) \le 0$。
>
>   定义连接 $0$ 与 $e$ 的连续路径族 $\Gamma \coloneqq \{\gamma \in C([0, 1], X) \mid \gamma(0) = 0,\; \gamma(1) = e\}$ 以及**极小极大值**
>
> $$
> c \coloneqq \inf_{\gamma \in \Gamma} \max_{t \in [0, 1]} J\bigl(\gamma(t)\bigr).
> $$
>
>   若 $J$ 满足 $(\mathrm{PS})_c$ 条件，则 $c \ge \alpha > 0$ 必为 $J$ 的**临界值**，即存在非零临界点 $u^* \in X$ 满足 $J(u^*) = c$ 与 $J'(u^*) = 0$。

**形变引理证明机理**：因每条路径 $\gamma \in \Gamma$ 必穿越球面 $\{\|u\| = r\}$，显然 $c \ge \alpha > 0$。反证假设 $c$ 不是临界值。由 $(\mathrm{PS})_c$ 紧性立知存在 $\varepsilon \in (0, c/4)$ 与 $\delta > 0$，使得在水平带 $\{u \mid |J(u) - c| \le 2\varepsilon\}$ 上一致有 $\|J'(u)\|_{X^*} \ge \delta$（否则可抽出 $(\mathrm{PS})_c$ 序列收敛于高度 $c$ 的临界点）。在带内各点附近选取单位方向 $v$ 使 $J'(u)[v]<-\delta/2$，用局部 Lipschitz 单位分解拼合，再以能量截断函数使向量场在 $|J-c|\le\varepsilon$ 时保持不变、在 $|J-c|\ge 2\varepsilon$ 时为零。将流动时间 $4\varepsilon/\delta$ 重标为 $1$，即得满足 $\eta_0 = \mathrm{id}$ 的单参数同胚**下降形变流** $\eta_s : X \to X$（$s \in [0, 1]$），具有两条关键性质：(i) 在 $\{J \le c - 2\varepsilon\}$（特别包含端点 $0$ 与 $e$）上 $\eta_s$ 保持不动；(ii) 将全部处于 $\{J \le c + \varepsilon\}$ 的点沿下坡推入 $\{J \le c - \varepsilon\}$。于是按 $c$ 的下确界定义任取近最优路径 $\gamma \in \Gamma$ 使 $\max_{t\in[0,1]} J(\gamma(t)) \le c + \varepsilon$，令新路径 $\widetilde{\gamma}(t) \coloneqq \eta_1(\gamma(t))$。因端点不动，仍有 $\widetilde{\gamma} \in \Gamma$，却出现

$$
\max_{t \in [0, 1]} J\bigl(\widetilde{\gamma}(t)\bigr) \le c - \varepsilon < c,
$$

与 $c = \inf_{\gamma \in \Gamma}\max J(\gamma)$ 矛盾。故 $c$ 必为临界值。

#### 例 15.16（超线性次临界椭圆方程的非平凡弱解）

  设 $\Omega \subset \mathbb{R}^n$（$n \ge 3$）有界开，$2 < q < 2^* = \frac{2n}{n-2}$。考察 $H_0^1(\Omega)$ 上的 $C^1$ 泛函 $J(u) = \frac{1}{2}\int_\Omega |\nabla u|^2\,\mathrm{d} x - \frac{1}{q}\int_\Omega |u|^q\,\mathrm{d} x$。
  
1. **山路几何**：由 Sobolev 嵌入 $\|u\|_{L^q} \le C\|\nabla u\|_{L^2}$ 得 $J(u) \ge \frac{1}{2}\|u\|^2 - \frac{C^q}{q}\|u\|^q$，因 $q > 2$，取充分小 $r > 0$ 即得 $\|u\| = r$ 时 $J(u) \ge \alpha > 0$；再任取非零 $v_0$ 令 $e = t v_0$（$t \gg 1$）即得 $\|e\| > r$ 且 $J(e) < 0$。
2. **检验 $(\mathrm{PS})_c$**：设 $J(u_k) \to c$ 且 $J'(u_k) \to 0$。由 Ambrosetti–Rabinowitz 恒等式
    
$$
\left(\frac{1}{2} - \frac{1}{q}\right)\|u_k\|^2
      = J(u_k) - \frac{1}{q}\langle J'(u_k), u_k \rangle
      \le C_1 + o(1)\|u_k\|,
$$

    因 $q > 2$，立证 $(u_k)$ 在 $H_0^1(\Omega)$ 中有界。抽弱收敛子列 $u_{k_j} \rightharpoonup u^*$；因为 $q < 2^*$ 严格次临界，**Rellich–Kondrachov 紧嵌入**（定理 15.9）立即给出强收敛 $u_{k_j} \to u^*$ 于 $L^q(\Omega)$。从而 $\langle |u_{k_j}|^{q-2}u_{k_j}, u_{k_j} - u^* \rangle \to 0$，代回 $J'(u_{k_j})[u_{k_j} - u^*] \to 0$ 迫使 $\|\nabla u_{k_j}\|_2^2 \to \|\nabla u^*\|_2^2$，即 $u_{k_j} \to u^*$ 强收敛于 $H_0^1(\Omega)$。

  由定理 15.15，方程 $-\Delta u = |u|^{q-2}u$ 必存在非零弱解 $u^* \in H_0^1(\Omega)$。（若取临界指数 $q = 2^*$，集中现象破坏 $(\mathrm{PS})_c$ 条件；在星形区域上由 Pohozaev 恒等式甚至不存在正弱解。）

### 15.3.3 现代变分收敛：$\Gamma$-收敛、周期均匀化与补偿紧性

当能量泛函族 $\{F_\varepsilon\}_{\varepsilon > 0}$ 随微观尺度参数 $\varepsilon \to 0^+$ 演化（例如相变界面厚度趋零、复合材料微结构加密），逐点极限往往无法正确预测极小元的渐近极限。De Giorgi 提出的 **$\Gamma$-收敛**与 Murat–Tartar 的**补偿紧性**为此提供了精确的现代变分分析框架。

> [!NOTE] 定义 15.17（$\Gamma$-收敛（$\Gamma$-Convergence））
> 设 $(X, d)$ 为度量空间，$F_\varepsilon, F : X \to [-\infty, +\infty]$ 为泛函族。称 $F_\varepsilon$ 当 $\varepsilon \to 0^+$ 时**$\Gamma$-收敛**于 $F$（记作 $F_\varepsilon \xrightarrow{\Gamma} F$），若对每个 $u \in X$ 同时满足：
>
> 1. **$\liminf$ 不等式**：对任意收敛序列 $u_\varepsilon \to u$ 于 $(X, d)$，均有 $F(u) \le \liminf_{\varepsilon \to 0^+} F_\varepsilon(u_\varepsilon)$；
> 2. **恢复序列**（recovery sequence）：存在序列 $\bar{u}_\varepsilon \to u$ 于 $(X, d)$，使得 $\limsup_{\varepsilon \to 0^+} F_\varepsilon(\bar{u}_\varepsilon) \le F(u)$。
>
>   进一步，称族 $\{F_\varepsilon\}$ 是**等强制的**（equi-coercive），若对任意 $t \in \mathbb{R}$ 均存在阈值 $\varepsilon_t > 0$ 与紧子集 $K_t \subseteq X$，使得对一切 $\varepsilon \in (0, \varepsilon_t]$ 均有 $\{u \in X \mid F_\varepsilon(u) \le t\} \subseteq K_t$。

> [!IMPORTANT] 定理 15.18（$\Gamma$-收敛基本定理）
> 设 $(X, d)$ 非空，$F_\varepsilon \xrightarrow{\Gamma} F$ 于 $(X, d)$ 且 $\{F_\varepsilon\}$ 等强制。则：
>
> 1. 极限泛函 $F$ 在 $X$ 上必取达最小值（允许为 $+\infty$ 或 $-\infty$），且极小值收敛：
>
> $$
> \min_{u \in X} F(u) = \lim_{\varepsilon \to 0^+} \inf_{u \in X} F_\varepsilon(u);
> $$
> 2. 若进一步有 $\min_X F < +\infty$，且族 $(u_\varepsilon)$ 满足 $\lim_{\varepsilon\to 0^+} F_\varepsilon(u_\varepsilon) = \lim_{\varepsilon\to 0^+} \inf_X F_\varepsilon$，则对任意 $\varepsilon_k \to 0^+$，序列 $(u_{\varepsilon_k})$ 相对紧且其任意聚点 $u^*$ 必为 $F$ 的全局极小元。特别当极限极小值有限，即 $-\infty < \min_X F < +\infty$ 时，这一渐近极小化条件恰好等价于 $\lim_{\varepsilon\to 0^+}\bigl(F_\varepsilon(u_\varepsilon) - \inf_X F_\varepsilon\bigr) = 0$。

**证明.** 先对任意 $v \in X$ 取恢复序列 $\bar{v}_\varepsilon \to v$，则 $\limsup_{\varepsilon\to 0^+} \inf_X F_\varepsilon \le \limsup_{\varepsilon\to 0^+} F_\varepsilon(\bar{v}_\varepsilon) \le F(v)$；对 $v \in X$ 取下确界得 $\limsup_{\varepsilon\to 0^+} \inf_X F_\varepsilon \le \inf_X F$。若 $\liminf_{\varepsilon\to 0^+} \inf_X F_\varepsilon = +\infty$，则立得 $\lim_{\varepsilon\to 0^+} \inf_X F_\varepsilon = +\infty = \inf_X F$，故 $F \equiv +\infty$ 在非空空间 $X$ 上处处取达最小值 $+\infty$，(1) 成立而 (2) 前提不触发。否则，记 $\alpha \coloneqq \liminf_{\varepsilon\to 0^+} \inf_X F_\varepsilon < +\infty$，取子列 $\varepsilon_k \to 0^+$ 与 $u_k \in X$ 使 $F_{\varepsilon_k}(u_k) \to \alpha$。选实数 $t > \alpha$，由等强制性知充分大 $k$ 的 $u_k$ 均落入紧集 $K_t$，抽子列（仍记为 $u_k$）收敛于某 $u^* \in X$。结合 $\liminf$ 不等式得
  
$$
\begin{aligned}
\inf_{X} F &\le F(u^*) \le \liminf_{k \to \infty} F_{\varepsilon_k}(u_k) \\
    &= \liminf_{\varepsilon \to 0^+} \inf_{X} F_\varepsilon \le \limsup_{\varepsilon\to 0^+} \inf_X F_\varepsilon \le \inf_X F,
\end{aligned}
$$

  故 $\lim_{\varepsilon\to 0^+} \inf_X F_\varepsilon = \min_X F = F(u^*)$，证毕 (1)。在 (2) 的前提下，$\lim_{\varepsilon\to 0^+} F_\varepsilon(u_\varepsilon) = \min_X F < +\infty$，故存在 $t \in \mathbb{R}$ 使充分小 $\varepsilon$ 的 $u_\varepsilon$ 均落入紧集 $K_t$，从而 $(u_\varepsilon)$ 相对紧；对其任意聚点 $u^*$（$u_{\varepsilon_j} \to u^*$），由 $\liminf$ 不等式即得 $F(u^*) \le \liminf_j F_{\varepsilon_j}(u_{\varepsilon_j}) = \min_X F$。 $\blacksquare$

#### 例 15.19（Modica–Mortola 相变泛函与界面周长极限）

  设 $\Omega \subset \mathbb{R}^n$ 为有界 Lipschitz 开域，双井势 $W(s) \coloneqq (1 - s^2)^2$。在 $X = L^1(\Omega)$ 上定义 Cahn–Hilliard 型扩散界面能量
  
$$
F_\varepsilon(u) \coloneqq
    \begin{cases}
      \displaystyle\int_\Omega \left(\varepsilon |\nabla u|^2 + \frac{1}{\varepsilon}W(u)\right)\mathrm{d} x, & u \in H^1(\Omega), \\
      +\infty, & u \in L^1(\Omega) \setminus H^1(\Omega).
    \end{cases}
$$

  对能量一致有界的构型列 $(u_\varepsilon)$，当 $\varepsilon \to 0^+$ 时势能惩罚项迫使 $\int_\Omega W(u_\varepsilon)\,\mathrm{d} x = O(\varepsilon) \to 0$，从而 $u_\varepsilon$ 依测度集中于两相极小值 $\{-1, 1\}$，其任意 $L^1$ 聚点几乎处处仅取 $\pm 1$；而梯度项 $\varepsilon|\nabla u|^2$ 则在厚度 $O(\varepsilon)$ 的过渡层中与之平衡。由算术–几何均值不等式，令原函数 $\Phi(t) \coloneqq 2\int_0^t \sqrt{W(s)}\,\mathrm{d} s$，恒有
  
$$
\varepsilon|\nabla u|^2 + \frac{1}{\varepsilon}W(u) \ge 2\sqrt{W(u)}\,|\nabla u| = \bigl|\nabla(\Phi \circ u)\bigr|,
$$

  等号沿一维最优过渡剖面 $\varepsilon u' = \sqrt{W(u)}$（即 $u_\varepsilon(s) = \tanh(s/\varepsilon)$）取达。借由第 5 章 $\mathrm{BV}$ 空间与 Caccioppoli 有限周长集理论以及 $\mathrm{BV}(\Omega) \subset\subset L^1(\Omega)$ 紧性，**Modica–Mortola 定理**证明族 $\{F_\varepsilon\}_{0 < \varepsilon \le 1}$ 在 $L^1(\Omega)$ 中等强制，且当 $\varepsilon \to 0^+$ 时 $\Gamma$-收敛于锐界面周长泛函：
  
$$
F(u) =
    \begin{cases}
      c_W\, P\bigl(\{u = 1\}; \Omega\bigr), & u \in \mathrm{BV}(\Omega; \{-1, 1\}), \\
      +\infty, & \text{其他},
    \end{cases}
$$

  其中表面张力常数 $c_W \coloneqq \Phi(1) - \Phi(-1) = 2\int_{-1}^{1} \sqrt{W(s)}\,\mathrm{d} s = \frac{8}{3}$。从而体积约束下的相变极小元在极限下自动演化为等周极小曲面。

**周期均匀化与有效张量**（Periodic Homogenization）。考察含微观周期振荡系数的能量泛函 $F_\varepsilon(u) \coloneqq \int_\Omega A(x/\varepsilon)\nabla u \cdot \nabla u\,\mathrm{d} x$（$u \in H_0^1(\Omega)$）及对应散度型方程 $-\nabla\cdot(A(x/\varepsilon)\nabla u_\varepsilon) = f$，其中 $A \in L^\infty(\mathbb{R}^n; M_n^{\mathrm{sym}})$ 关于单位晶胞 $Y = [0, 1)^n$ 周期且一致椭圆（$\theta I \preceq A(y) \preceq \Lambda I$）。因 $A(x/\varepsilon)$ 仅弱$^*$ 收敛于均值 $\overline{\int}_Y A(y)\,\mathrm{d} y$，乘积 $A(x/\varepsilon)\nabla u_\varepsilon$ 的极限一般不等于均值乘以 $\nabla u_0$。正确极限由如下**单胞问题**（cell problem）决定：对每个宏观梯度 $\xi \in \mathbb{R}^n$，在周期 Sobolev 空间 $H^1_{\mathrm{per}}(Y)$ 中存在唯一零均值校正函数 $w_\xi$ 求解

$$
-\nabla_y \cdot \Bigl(A(y)\bigl(\xi + \nabla_y w_\xi(y)\bigr)\Bigr) = 0 \qquad \text{于 } Y.
$$

由此定义对称正定**有效（均匀化）张量**（effective tensor）$A_{\mathrm{hom}}$：

$$
\begin{aligned}
A_{\mathrm{hom}}\xi \cdot \xi
  &\coloneqq \inf_{w \in H^1_{\mathrm{per}}(Y)} \int_Y A(y)\bigl(\xi + \nabla_y w\bigr)\cdot\bigl(\xi + \nabla_y w\bigr)\,\mathrm{d} y \\
  &= \int_Y A(y)\bigl(\xi + \nabla_y w_\xi(y)\bigr)\cdot \xi\,\mathrm{d} y.
\end{aligned}
$$

当 $\varepsilon \to 0^+$ 时，$F_\varepsilon$ 在 $L^2(\Omega)$ 中 $\Gamma$-收敛于均匀化泛函 $F_{\mathrm{hom}}(u) = \int_\Omega A_{\mathrm{hom}}\nabla u \cdot \nabla u\,\mathrm{d} x$，且解列满足弱收敛 $u_\varepsilon \rightharpoonup u_0$ 于 $H_0^1(\Omega)$，其中 $u_0$ 满足均匀化方程 $-\nabla\cdot(A_{\mathrm{hom}}\nabla u_0) = f$。特别地，在一维情形可直接积分单胞问题得 $A_{\mathrm{hom}} = \bigl(\int_0^1 a(y)^{-1}\,\mathrm{d} y\bigr)^{-1}$，恰为系数的**调和平均**；只要 $a$ 不几乎处处为常数，该有效系数便严格小于算术平均 $\int_0^1 a(y)\,\mathrm{d} y$，直观反映了层状复合介质串联导热的物理规律。

周期均匀化与一般非线性 PDE 中“弱收敛序列乘积何时保持极限”的根本判准，由 Murat 与 Tartar 的**补偿紧性**（compensated compactness）给出：

> [!IMPORTANT] 定理 15.20（Murat–Tartar $\operatorname{div}$–$\operatorname{curl}$ 补偿紧性引理）
> 设 $\Omega \subseteq \mathbb{R}^n$ 为开集，向量场列 $u_k \rightharpoonup u$ 与 $v_k \rightharpoonup v$ 均在 $L^2(\Omega; \mathbb{R}^n)$ 中弱收敛。记反对称旋度张量 $(\operatorname{curl} v_k)_{ij} \coloneqq \partial_i v_k^j - \partial_j v_k^i$。若散度列 $\{\operatorname{div} u_k\}$ 在 $H^{-1}_{\mathrm{loc}}(\Omega)$ 中相对紧，且旋度列 $\{\operatorname{curl} v_k\}$ 在 $H^{-1}_{\mathrm{loc}}(\Omega; \mathbb{R}^{n\times n})$ 中相对紧（例如二者在 $L^2_{\mathrm{loc}}$ 中有界，由 Rellich–Kondrachov 紧嵌入即自动满足），则标量内积在分布意义下收敛：
>
> $$
> u_k \cdot v_k \longrightarrow u \cdot v \qquad \text{于 } \mathcal{D}'(\Omega),
> $$
>
>   即对一切 $\varphi \in C_c^\infty(\Omega)$ 均有 $\int_\Omega (u_k \cdot v_k)\varphi\,\mathrm{d} x \to \int_\Omega (u \cdot v)\varphi\,\mathrm{d} x$。

**频域正交抵消核心证明.** 先取差值令 $u = v = 0$。任取 $\varphi \in C_c^\infty(\Omega)$ 及截断 $\chi \in C_c^\infty(\Omega)$ 使 $\chi \equiv 1$ 于 $\operatorname{supp}\varphi$，置 $\tilde{u}_k \coloneqq \chi u_k$、$\tilde{v}_k \coloneqq \varphi v_k$（零延拓至 $\mathbb{R}^n$），则 $\tilde{u}_k \rightharpoonup 0$、$\tilde{v}_k \rightharpoonup 0$ 于 $L^2(\mathbb{R}^n; \mathbb{R}^n)$，且由乘积法则知 $\operatorname{div}\tilde{u}_k \to 0$、$\operatorname{curl}\tilde{v}_k \to 0$ 强收敛于 $H^{-1}(\mathbb{R}^n)$（因弱收敛零在紧集下必强收敛于零）。由 Plancherel 定理，$\int_\Omega (u_k \cdot v_k)\varphi\,\mathrm{d} x = \int_{\mathbb{R}^n} \widehat{\tilde{u}}_k(\xi)\cdot\overline{\widehat{\tilde{v}}_k(\xi)}\,\mathrm{d}\xi$。对每个 $\xi \neq 0$，记单位方向 $\omega = \xi / |\xi|$，将 $\widehat{\tilde{u}}_k(\xi)$ 分解为沿 $\omega$ 的纵波与垂直于 $\omega$ 的横波：
  
$$
\widehat{\tilde{u}}_k(\xi) = (\widehat{\tilde{u}}_k\cdot\omega)\,\omega + \bigl(\widehat{\tilde{u}}_k - (\widehat{\tilde{u}}_k\cdot\omega)\,\omega\bigr),
$$

  于是内积分解为
  
$$
\begin{aligned}
\widehat{\tilde{u}}_k\cdot\overline{\widehat{\tilde{v}}_k}
    &= (\widehat{\tilde{u}}_k\cdot\omega)\,(\omega\cdot\overline{\widehat{\tilde{v}}_k}) \\
    &\quad + \sum_{i,j=1}^n \widehat{\tilde{u}}_k^i \bigl(\delta_{ij} - \omega_i\omega_j\bigr)\overline{\widehat{\tilde{v}}_k^j}.
\end{aligned}
$$

  在高频区 $|\xi| \ge 1$ 上，纵波分量 $|\widehat{\tilde{u}}_k\cdot\omega| = (2\pi|\xi|)^{-1}|\widehat{\operatorname{div}\tilde{u}}_k(\xi)| \lesssim \langle\xi\rangle^{-1}|\widehat{\operatorname{div}\tilde{u}}_k(\xi)|$ 受 $H^{-1}$ 强收敛控制；而横波内积利用恒等式 $\sum_j (\delta_{ij} - \omega_i\omega_j)\widehat{\tilde{v}}_k^j = \sum_j \omega_j(\omega_j \widehat{\tilde{v}}_k^i - \omega_i \widehat{\tilde{v}}_k^j) = (2\pi i|\xi|)^{-1}\sum_j \omega_j (\widehat{\operatorname{curl}\tilde{v}}_k)_{ji}$ 受 $\operatorname{curl}\tilde{v}_k \to 0$ 于 $H^{-1}$ 控制；低频球 $|\xi| \le 1$ 上因 $\tilde{u}_k, \tilde{v}_k$ 紧支且弱收敛于 $0$，其 Fourier 变换逐点趋零且一致有界，由控制收敛定理积分趋于 $0$。综合高、低频即证 $\int_\Omega (u_k \cdot v_k)\varphi\,\mathrm{d} x \to 0$。 $\blacksquare$

在向量值变分问题 $J(u) = \int_\Omega L(\nabla u)\,\mathrm{d} x$（$u : \Omega \subset \mathbb{R}^n \to \mathbb{R}^m$，如非线性超弹性力学）中，对梯度矩阵 $A \in M_{m \times n}(\mathbb{R})$ 要求普通凸性过于严苛。设 $\Omega$ 有界，$1<p<\infty$ 且 $L$ 连续并满足 $0\le L(A)\le C(1+|A|^p)$。此时**Morrey 拟凸性**（quasiconvexity）给出了 $W^{1,p}$ 弱序列下半连续性的精确充要条件：对任意矩阵 $A \in M_{m \times n}$ 与任意 $\varphi \in C_c^\infty(Q; \mathbb{R}^m)$（$Q = (0, 1)^n$），均满足 $\int_Q L(A + \nabla\varphi(x))\,\mathrm{d} x \ge L(A)$。实操中更有力的充分条件是 Ball 提出的**多凸性**（polyconvexity），即 $L(A)$ 可表为 $A$ 的全部各阶子式（方阵时包括 $\det A$）的凸函数。对 $k\le p$，$k$ 阶 Jacobian 子式在 $W^{1,p}$ 弱收敛下依分布收敛，这体现了 $\operatorname{div}$–$\operatorname{curl}$ 补偿紧性结构（定理 15.20）。

## 15.4 数值实验：变分极小元与双井势山路鞍点搜索

下面的可执行 Python 脚本分别实现两类变分求解：(1) 在单位正方形 $[0, 1]^2$ 上离散化 Dirichlet 能量泛函 $J(u) = \int_{[0,1]^2}(\frac{1}{2}|\nabla u|^2 - f u)\,\mathrm{d} x\,\mathrm{d} y$，验证极小元与极小能量向解析解 $u^*(x, y) = \sin(\pi x)\sin(\pi y)$ 的二阶收敛；(2) 在二维双井势 $V(x, y) = (x^2 - 1)^2 + y^2$ 上用爬坡微调弹性带（Climbing-Image NEB）松弛极小极大路径，自动捕获山路鞍点 $(0, 0)$。

——

#### Python / NumPy / SciPy：2D 变分极小元与双井势山路搜索

```python
import numpy as np
from scipy.sparse import diags, kron
from scipy.sparse.linalg import spsolve

def demo_2d_dirichlet_variational() -> None:
    # 解析解 u*(x,y) = sin(pi x) sin(pi y), 精确能量 -pi*pi/4
    exact_energy = -0.25 * (np.pi ** 2)
    for N in [16, 32, 64]:
        h, m = 1.0 / N, N - 1
        main = 2.0 * np.ones(m)
        off = -1.0 * np.ones(m - 1)
        T1 = diags([off, main, off], [-1, 0, 1], format="csc")
        I1 = diags([np.ones(m)], [0], format="csc")
        # 2D 刚度矩阵 (P1 有限元与五点差分在正方形网格等价)
        K = kron(I1, T1, format="csc") + kron(T1, I1, format="csc")
        xs = np.linspace(h, 1.0 - h, m)
        X, Y = np.meshgrid(xs, xs, indexing="ij")
        f = 2.0 * (np.pi ** 2) * np.sin(np.pi * X) * np.sin(np.pi * Y)
        rhs = (h ** 2) * f.ravel()
        u = spsolve(K, rhs)
        u_ex = (np.sin(np.pi * X) * np.sin(np.pi * Y)).ravel()
        err = float(np.max(np.abs(u - u_ex)))
        energy = 0.5 * float(u @ (K @ u)) - float(rhs @ u)
        print(f"N={N:2d}: err={err:.3e}, J={energy:.6f}, "
              f"dJ={abs(energy - exact_energy):.3e}")

def demo_mountain_pass_neb() -> None:
    # 双井势 V(x,y) = (x*x - 1)**2 + y*y, 极小点 (-1,0) 与 (1,0)
    def V(p):
        return (p[..., 0] ** 2 - 1.0) ** 2 + p[..., 1] ** 2
    def gradV(p):
        return np.stack([4.0 * p[..., 0] * (p[..., 0] ** 2 - 1.0),
                         2.0 * p[..., 1]], axis=-1)

    t = np.linspace(0.0, 1.0, 25)
    # 初始弯曲试验路径大幅绕开原点鞍点
    path = np.column_stack([2.0 * t - 1.0, 1.5 * np.sin(np.pi * t)])
    k_sp, lr = 8.0, 0.015
    for _ in range(400):
        tau = path[2:] - path[:-2]
        tau /= np.linalg.norm(tau, axis=1, keepdims=True)
        g = gradV(path[1:-1])
        # 法向梯度下降 + 切向弹性均匀化
        g_perp = g - np.sum(g * tau, axis=1, keepdims=True) * tau
        dp = np.linalg.norm(path[2:] - path[1:-1], axis=1, keepdims=True)
        dm = np.linalg.norm(path[1:-1] - path[:-2], axis=1, keepdims=True)
        force = -g_perp + k_sp * (dp - dm) * tau
        # 最高能量像沿切向反爬坡直抵山路鞍点
        im = int(np.argmax(V(path[1:-1])))
        force[im] = -g[im] + 2.0 * np.sum(g[im] * tau[im]) * tau[im]
        path[1:-1] += lr * force
    vals = V(path)
    idx = int(np.argmax(vals))
    s = path[idx]
    gn = float(np.linalg.norm(gradV(s)))
    print(f"NEB saddle=({s[0]:+.5f}, {s[1]:+.5f}), "
          f"V={vals[idx]:.6f}, |gradV|={gn:.2e}")

if __name__ == "__main__":
    demo_2d_dirichlet_variational()
    demo_mountain_pass_neb()
```

  **现象解读**：
  (1) 在二维 Dirichlet 能量极小化中，网格加密一倍（$N = 16 \to 32 \to 64$），极小元最大误差约降至原来的 $1/4$（$3.22\times 10^{-3} \to 8.04\times 10^{-4} \to 2.01\times 10^{-4}$），离散极小能量以同样 $O(h^2)$ 速率收敛至精确下确界 $-\pi^2/4 \approx -2.467401$。
  (2) 在双井势 $V(x,y) = (x^2-1)^2 + y^2$ 上，虽然初始路径弯向 $y = 1.5$ 的高处，但在 NEB 极小极大形变松弛 400 步后，路径收敛至山路鞍点 $(0.00000, +0.00001)$，鞍高 $V = 1.000000$、梯度残差 $1.53 \times 10^{-5}$（Hessian 特征值为 $(-4, +2)$，Morse 指标恰为 $1$），直观再现了山路引理的形变几何。

——

> [!NOTE] 多维视角贯通：Sobolev 几何、拓扑临界点与科学计算
> - **标度与紧性双轴**：标度变换 $u_\lambda(x)=u(\lambda x)$ 直接确定 $p^*=\frac{np}{n-p}$ 与 $1-\frac{n}{p}$；紧嵌入只在严格次临界 $q<p^*$ 成立，而临界泡集中则是现代几何分析的核心主题。
> - **通往流形拓扑（卷五第 17 章）**：山路引理是无穷维 Morse 理论的初阶化身——极小极大临界点的 Morse 指标控制与形变引理直接延展为流形上的 Morse 不等式与辛 Floer 同调。
> - **通往有限元与优化（卷十第 9、13 章）**：弱变分形式与 Poincaré 强制性是有限元 Galerkin 误差 Céa 引理的直接基石；NEB/字符串法则是计算化学与高维非凸优化搜索过渡态鞍点的标准算法。

## 本章习题

1. **15.1** **[基础]**
    设 $B_1(0) \subset \mathbb{R}^n$ 为单位开球，$1 \le p < n$。考察径向奇异函数 $u(x) = |x|^{-\alpha}$（$\alpha > 0$）。通过极坐标积分证明：$u \in W^{1,p}(B_1(0))$ 当且仅当 $\alpha < \frac{n-p}{p}$，由此验证当 $p < n$ 时 $W^{1,p}(B_1(0))$ 包含无界函数。
2. **15.2** **[基础]**
    在一维区间 $(0, 1)$ 上：
    
   (a) 证明精确 Hölder 嵌入 $H^1(0, 1) \hookrightarrow C^{0, 1/2}([0, 1])$：$|u(x) - u(y)| \le \|u'\|_{L^2(0,1)} |x - y|^{1/2}$；
   (b) 借助正弦 Fourier 展开（或第 14 章 Sturm–Liouville 谱），证明 $H_0^1(0, 1)$ 上的**最佳 Poincaré 不等式** $\|u\|_{L^2(0,1)} \le \frac{1}{\pi}\|u'\|_{L^2(0,1)}$，并指出取达等号的函数。
3. **15.3** **[进阶]**
    设 $n \ge 2$，$\Omega = B_{1/2}(0) \subset \mathbb{R}^n$。验证径向函数 $u(x) \coloneqq \ln\ln\!\bigl(1 + |x|^{-1}\bigr)$ 满足 $u \in W^{1,n}(\Omega)$ 却 $u \notin L^\infty(\Omega)$，严格证实临界维数嵌入 $W^{1,n}(\Omega) \hookrightarrow L^\infty(\Omega)$ 失效。
4. **15.4** **[进阶]**
    （**非线性 $p$-Laplace 方程的变分直接解**）设 $\Omega \subset \mathbb{R}^n$ 有界开，$1 < p < \infty$，$f \in L^{p'}(\Omega)$。考察泛函
    
$$
J(u) \coloneqq \frac{1}{p}\int_\Omega |\nabla u|^p\,\mathrm{d} x - \int_\Omega f u\,\mathrm{d} x, \qquad u \in W_0^{1,p}(\Omega).
$$

    利用定理 15.12 与 Poincaré 不等式证明 $J$ 在 $W_0^{1,p}(\Omega)$ 上存在唯一极小元 $u^*$，并推导其弱 Euler–Lagrange 方程（即 $p$-Laplace 方程 $-\nabla\cdot(|\nabla u|^{p-2}\nabla u) = f$ 的弱形式）。
5. **15.5** **[挑战]**
    （**一维最佳 Gagliardo–Nirenberg 乘性插值不等式**）证明对一切 $u \in H^1(\mathbb{R})$ 均有精确估计
    
$$
\|u\|_{L^\infty(\mathbb{R})}^2 \le \|u\|_{L^2(\mathbb{R})}\,\|u'\|_{L^2(\mathbb{R})},
$$

    且等号被 $u(x) = e^{-\alpha|x|}$（$\alpha > 0$）精确取达。进一步通过伸缩变换 $u_\lambda(x) = u(\lambda x)$ 解释为何不等式右端 $\|u\|_{L^2}^\theta \|u'\|_{L^2}^{1-\theta}$ 的指数必为 $\theta = \frac{1}{2}$。
6. **15.6** **[编程]**
    编写 Python 脚本：(a) 用 $P_1$ 有限元在 $(0, 1)$ 上组装一维刚度阵 $K$ 与一致质量阵 $M$，调用 `scipy.sparse.linalg.eigsh` 求解最小广义特征值 $\lambda_1$，验证最佳 Poincaré 常数 $\lambda_1^{-1/2}$ 随 $N = 20, 40, 80, 160$ 按 $O(h^2)$ 收敛于 $1/\pi$；(b) 在三维球 $B_1(0) \subset \mathbb{R}^3$（$p=2, p^*=6$）上数值构造径向临界泡序列 $u_k(r) = k^{1/2}(1 - (kr)^2)^2 \mathbf{1}_{kr < 1}$，对比 $k = 1, 4, 16, 64$ 时的 $\|\nabla u_k\|_{L^2}$、$\|u_k\|_{L^6}$ 与次临界范数 $\|u_k\|_{L^4}, \|u_k\|_{L^2}$，直观复现临界紧性失效。
