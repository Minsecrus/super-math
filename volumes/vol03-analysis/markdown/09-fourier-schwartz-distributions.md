# 第 9 章 Fourier 变换、Schwartz 空间与缓增分布

> [!TIP] 频率对角化与奇性测试：从三角级数到缓增分布
> 平移不变微分算子在物理空间中较为复杂，但在**频率空间**中结构清晰：Fourier 变换将微分 $\partial^\alpha$ 转化为多项式乘法 $(2\pi i\xi)^\alpha$，将卷积 $f * g$ 转化为逐点乘积 $\widehat{f}\widehat{g}$。这一对偶视角集中体现为以下两条基本原则：
>
> - **光滑性与衰减性的对偶**：函数越光滑，其 Fourier 变换在高频处衰减越快；反之，函数具有紧支集时，其变换延拓为整函数（**Paley–Wiener 定理**），而函数与其 Fourier 变换不能同时在局部高度集中（**Heisenberg 不确定性原理**）。
> - **奇性测试与广义求导**：面对阶跃函数、点电荷 $\delta$ 或奇异核 $\operatorname{p.v.}(1/x)$，经典导数不再适用。通过分部积分将运算转移到光滑速降的 **Schwartz 测试函数空间** $\mathcal{S}(\mathbb{R}^n)$ 上，便可在对偶空间 $\mathcal{S}'(\mathbb{R}^n)$ 中对缓增分布进行任意阶求导和 Fourier 变换，进而求出 $-\Delta G = \delta$ 等常系数偏微分方程的基本解。

## 9.1 环面上的 Fourier 级数、Dirichlet 核与发散现象

### 9.1.1 Fourier 系数、Dirichlet 核与 Fejér 一致逼近

记 $n$ 维环面 $\mathbb{T}^n \coloneqq (\mathbb{R}/\mathbb{Z})^n$，典范等同于配备归一化 Lebesgue 测度（总测度为 $1$）的立方体 $[-\frac{1}{2}, \frac{1}{2}]^n$（对边粘合）。对 $f \in L^1(\mathbb{T}^n)$ 与整数频矢 $k \in \mathbb{Z}^n$，定义第 $k$ 个 **Fourier 系数**为

$$
\widehat{f}(k) \coloneqq \int_{\mathbb{T}^n} f(x)\,e^{-2\pi i k \cdot x}\,\mathrm{d} x.
$$

显然 $|\widehat{f}(k)| \le \|f\|_{L^1(\mathbb{T}^n)}$；由平移变换 $x \mapsto x - \frac{k}{2|k|^2}$（$k \neq 0$）使 $e^{-2\pi i k \cdot x}$ 反号，可得 $2|\widehat{f}(k)| \le \|f - f(\cdot - \frac{k}{2|k|^2})\|_{L^1(\mathbb{T}^n)} \to 0$（$|k| \to \infty$），即 **Riemann–Lebesgue 引理**：$\widehat{f} \in c_0(\mathbb{Z}^n)$。

在一维环面 $\mathbb{T} = \mathbb{R}/\mathbb{Z}$ 上，考察对称部分和

$$
\begin{aligned}
S_N f(x) &\coloneqq \sum_{k=-N}^{N} \widehat{f}(k)\,e^{2\pi i k x} \\
  &= (f * D_N)(x) = \int_{-1/2}^{1/2} f(x - y)\,D_N(y)\,\mathrm{d} y,
\end{aligned}
$$

其中卷积核 $D_N$ 是如下振荡核：

> [!NOTE] 定义 9.1（Dirichlet 核与 Fejér 核）
> 对整数 $N \ge 0$，定义 $\mathbb{T}$ 上的 **Dirichlet 核**为
>
> $$
> \begin{aligned}
> D_N(x) &\coloneqq \sum_{k=-N}^{N} e^{2\pi i k x} = \frac{\sin\bigl((2N+1)\pi x\bigr)}{\sin(\pi x)} \quad (x \notin \mathbb{Z}),
> \end{aligned}
> $$
>
>   且 $D_N(0) = 2N + 1$。对正整数 $N \ge 1$，定义前 $N$ 阶 Dirichlet 核的 Cesàro 算术平均为 **Fejér 核**：
>
> $$
> \begin{aligned}
> F_N(x) &\coloneqq \frac{1}{N}\sum_{n=0}^{N-1} D_n(x) = \sum_{|k|<N}\left(1 - \frac{|k|}{N}\right) e^{2\pi i k x} \\
>     &= \frac{1}{N}\left(\frac{\sin(N\pi x)}{\sin(\pi x)}\right)^2 \quad (x \notin \mathbb{Z}),
> \end{aligned}
> $$
>
>   其中 $F_N(0) = N$。对应的 **Cesàro 平均**记为 $\sigma_N f \coloneqq \frac{1}{N}\sum_{n=0}^{N-1} S_n f = f * F_N$。

 校验 Fejér 核闭式仅需两行三角积化和差：

$$
\begin{aligned}
\sum_{n=0}^{N-1} \sin\bigl((2n+1)\pi x\bigr)\sin(\pi x)
  &= \frac{1}{2}\sum_{n=0}^{N-1} \bigl(\cos(2n\pi x) - \cos(2(n+1)\pi x)\bigr) \\
  &= \frac{1 - \cos(2N\pi x)}{2} = \sin^2(N\pi x),
\end{aligned}
$$

两端同除 $N\sin^2(\pi x)$ 即得 $F_N(x)$。两者仅差一次算术平均，但在 $L^1(\mathbb{T})$ 范数性质上差别显著：

> [!IMPORTANT] 命题 9.2（Dirichlet 核的对数增长与 Fejér 核的正性）
> 1. $D_N$ 频繁变号，其 $L^1(\mathbb{T})$ 范数（Lebesgue 常数）满足双侧精确渐近：
>
> $$
> \frac{4}{\pi^2}\ln(N+1) \le \|D_N\|_{L^1(\mathbb{T})} = \frac{4}{\pi^2}\ln N + O(1) \xrightarrow{N \to \infty} +\infty.
> $$
> 2. $F_N$ 是典型的**良核（近似恒等元）**：满足非负性 $F_N(x) \ge 0$、归一化 $\int_{-1/2}^{1/2} F_N(x)\,\mathrm{d} x = 1$，且对任意 $\delta \in (0, 1/2)$ 均有尾部集中性
>
> $$
> \int_{\delta \le |x| \le 1/2} F_N(x)\,\mathrm{d} x \le \frac{1}{N\sin^2(\pi\delta)} \xrightarrow{N \to \infty} 0.
> $$

**证明.** (1) 由偶对称性，$\|D_N\|_{L^1(\mathbb{T})} = 2\int_0^{1/2} \frac{|\sin((2N+1)\pi x)|}{\sin(\pi x)}\,\mathrm{d} x$。在 $(0, 1/2]$ 上恒有 $0 < \sin(\pi x) \le \pi x$，且差值 $\frac{1}{\sin(\pi x)} - \frac{1}{\pi x} \in [0, 1 - \frac{2}{\pi}]$ 一致有界。作换元 $u = (2N+1)\pi x$，得
  
$$
\|D_N\|_{L^1(\mathbb{T})} = \frac{2}{\pi}\int_0^{(N+1/2)\pi} \frac{|\sin u|}{u}\,\mathrm{d} u + O(1),
$$

  且精确下界略去非负余项亦成立。将 $[0, N\pi]$ 拆分为 $N$ 段 $[(m-1)\pi, m\pi]$（$1 \le m \le N$）；利用 $\int_{(m-1)\pi}^{m\pi} |\sin u|\,\mathrm{d} u = 2$，对每段有
  
$$
\frac{2}{m\pi} \le \int_{(m-1)\pi}^{m\pi} \frac{|\sin u|}{u}\,\mathrm{d} u \le \frac{2}{(m-1)\pi} \quad (m \ge 2),
$$

  而 $m=1$ 段与末端 $[N\pi, (N+\frac{1}{2})\pi]$ 之和为 $O(1)$。累加调和级数 $H_N = \sum_{m=1}^N \frac{1}{m} = \ln N + O(1) \ge \ln(N+1)$ 并乘 $\frac{2}{\pi}$，立得双侧估计。

  (2) $F_N \ge 0$ 显然；因 $\int_{-1/2}^{1/2} D_n = 1$，平均仍为 $1$；当 $\delta \le |x| \le 1/2$ 时 $\sin^2(\pi x) \ge \sin^2(\pi\delta)$ 且 $\sin^2(N\pi x) \le 1$，直接给出尾部上界。 $\blacksquare$

> [!IMPORTANT] 定理 9.3（Fejér Cesàro 一致逼近定理）
> 1. 若 $f \in C(\mathbb{T})$，则 $\sigma_N f \to f$ 在 $\mathbb{T}$ 上**一致收敛**；
> 2. 若 $f \in L^p(\mathbb{T})$（$1 \le p < \infty$），则 $\|\sigma_N f - f\|_{L^p(\mathbb{T})} \to 0$。
>
>   特别地，三角多项式在 $C(\mathbb{T})$ 与 $L^p(\mathbb{T})$（$1 \le p < \infty$）中稠密，且 Fourier 系数唯一决定 $L^1(\mathbb{T})$ 函数（$\widehat{f}(k)=0\ \forall k \implies f=0$ a.e.）。

**证明.** (1) 任取 $\varepsilon > 0$。由紧致性，$f \in C(\mathbb{T})$ 一致连续，存在 $\delta \in (0, 1/2)$ 使 $|y| < \delta \implies |f(x-y) - f(x)| < \varepsilon/2$ 对一切 $x \in \mathbb{T}$ 成立。利用 $\int_{-1/2}^{1/2} F_N = 1$ 与 $F_N \ge 0$：
  
$$
\begin{aligned}
|\sigma_N f(x) - f(x)|
    &= \left|\int_{-1/2}^{1/2} \bigl(f(x-y) - f(x)\bigr) F_N(y)\,\mathrm{d} y\right| \\
    &\le \frac{\varepsilon}{2}\int_{|y|<\delta} F_N(y)\,\mathrm{d} y \\
    &\quad + 2\|f\|_\infty \int_{\delta \le |y| \le 1/2} F_N(y)\,\mathrm{d} y \\
    &\le \frac{\varepsilon}{2} + \frac{2\|f\|_\infty}{N\sin^2(\pi\delta)}.
\end{aligned}
$$

  取 $N > 4\|f\|_\infty / (\varepsilon \sin^2(\pi\delta))$ 即得 $\|\sigma_N f - f\|_\infty < \varepsilon$。

  (2) 对 $f \in L^p(\mathbb{T})$，由第 6 章 Minkowski 积分不等式，
  
$$
\|\sigma_N f - f\|_{L^p} \le \int_{-1/2}^{1/2} \|f(\cdot - y) - f\|_{L^p}\,F_N(y)\,\mathrm{d} y.
$$

  因平移在 $L^p(\mathbb{T})$（$1\le p<\infty$）中连续（$\lim_{y\to 0}\|f(\cdot-y)-f\|_{L^p}=0$），沿完全相同的 $\delta$-分割即证 $\|\sigma_N f - f\|_{L^p} \to 0$。若 $f \in L^1(\mathbb{T})$ 满足 $\widehat{f} \equiv 0$，则 $\sigma_N f \equiv 0$，故 $\|f\|_{L^1} = \lim_{N\to\infty}\|\sigma_N f - f\|_{L^1} = 0$。 $\blacksquare$

推广到 $n$ 维环面 $\mathbb{T}^n$ 时，只需取张量积 Fejér 核 $F_N^{(n)}(x) \coloneqq \prod_{j=1}^n F_N(x_j)$，立得三角多项式在 $C(\mathbb{T}^n)$ 与 $L^p(\mathbb{T}^n)$ 中稠密。特别在 Hilbert 空间 $L^2(\mathbb{T}^n)$ 中，特征标族 $\{e_k(x) = e^{2\pi i k\cdot x}\}_{k\in\mathbb{Z}^n}$ 满足正交归一化 $\langle e_k, e_m\rangle = \delta_{km}$，再由稠密性立刻成为完备标准正交基，给出 **Parseval 恒等式**：

> [!IMPORTANT] 定理 9.4（环面 $L^2(\mathbb{T}^n)$ Parseval 恒等式）
> 映射 $f \mapsto (\widehat{f}(k))_{k\in\mathbb{Z}^n}$ 是 $L^2(\mathbb{T}^n) \xrightarrow{\sim} \ell^2(\mathbb{Z}^n)$ 的等距同构。对任意 $f, g \in L^2(\mathbb{T}^n)$，有
>
> $$
> \begin{aligned}
> \|f\|_{L^2(\mathbb{T}^n)}^2 &= \sum_{k\in\mathbb{Z}^n} |\widehat{f}(k)|^2, \\
>     \langle f, g\rangle_{L^2(\mathbb{T}^n)} &= \sum_{k\in\mathbb{Z}^n} \widehat{f}(k)\overline{\widehat{g}(k)},
> \end{aligned}
> $$
>
>   且方形部分和 $S_N f = \sum_{|k|_\infty \le N} \widehat{f}(k) e_k$ 在 $L^2(\mathbb{T}^n)$ 中强收敛于 $f$。

### 9.1.2 连续函数 Fourier 级数的发散与 $L^1$ 病态

与 Fejér 平均的一致收敛不同，直接截断部分和 $S_N f$ 即便对连续函数也可能发散，其根源在于命题 9.2(1) 中 $\|D_N\|_{L^1(\mathbb{T})} \to \infty$ 的对数增长。

> [!IMPORTANT] 定理 9.5（$C(\mathbb{T})$ 中存在某点 Fourier 级数发散的残差稠密集）
> 集合 $G \coloneqq \{f \in C(\mathbb{T}) \mid \sup_{N \ge 0} |S_N f(0)| = +\infty\}$ 在完备 Banach 空间 $(C(\mathbb{T}), \|\cdot\|_\infty)$ 中是稠密 $G_\delta$ 集；特别地，存在连续函数 $f \in C(\mathbb{T})$ 使其 Fourier 级数在 $x = 0$ 处发散。

**证明.** 考察连续线性泛函 $\Lambda_N : C(\mathbb{T}) \to \mathbb{C}$，定义为 $\Lambda_N(f) \coloneqq S_N f(0) = \int_{-1/2}^{1/2} f(y) D_N(y)\,\mathrm{d} y$（因 $D_N$ 为偶函数）。显然 $\|\Lambda_N\| \le \|D_N\|_{L^1(\mathbb{T})}$。反过来，因 $D_N$ 在 $[-1/2, 1/2]$ 上仅有有限个零点，在每个零点的微小邻域内将阶梯函数 $\operatorname{sgn}(D_N)$ 线性磨光为连续函数 $f_\varepsilon \in C(\mathbb{T})$（满足 $\|f_\varepsilon\|_\infty \le 1$），可得 $\Lambda_N(f_\varepsilon) \to \|D_N\|_{L^1(\mathbb{T})}$，故精确算子范数为
  
$$
\|\Lambda_N\|_{C(\mathbb{T})^*} = \|D_N\|_{L^1(\mathbb{T})} \ge \frac{4}{\pi^2}\ln(N+1) \xrightarrow{N \to \infty} +\infty.
$$

  对每个 $M \in \mathbb{N}$，令 $U_M \coloneqq \{f \in C(\mathbb{T}) \mid \sup_N |\Lambda_N(f)| > M\} = \bigcup_{N=0}^\infty \{f \mid |\Lambda_N(f)| > M\}$，显然 $U_M$ 是开集。断言 $U_M$ 在 $C(\mathbb{T})$ 中稠密：若不然，存在闭球 $\overline{B}_r(f_0)$ 与 $U_M$ 不交，则对一切 $\|h\|_\infty \le r$ 与 $N \ge 0$ 均有
  
$$
|\Lambda_N(h)| = |\Lambda_N(f_0 + h) - \Lambda_N(f_0)| \le 2M \implies \|\Lambda_N\| \le \frac{2M}{r},
$$

  与 $\|\Lambda_N\| \to \infty$ 矛盾。由第 2 章 Baire 纲定理（定理 2.17；第 11 章将提炼为一致有界性原理），$G = \bigcap_{M=1}^\infty U_M$ 必为 $C(\mathbb{T})$ 中的稠密 $G_\delta$ 集。 $\blacksquare$

> [!WARNING] Fourier 级数的逐点收敛范围与 Gibbs 现象
> 1. **Kolmogorov 的 $L^1(\mathbb{T})$ 处处发散反例**：定理 9.5 仅给出某一点发散的连续函数；而在 $L^1(\mathbb{T})$ 边界上，存在可积函数 $f \in L^1(\mathbb{T})$，其 Fourier 部分和 $S_N f(x)$ 在环面 $\mathbb{T}$ 的**每一点**均无界发散。与之相对，**Carleson–Hunt 定理**证明：只要进入 $L^p(\mathbb{T})$（$1 < p \le \infty$），$S_N f(x) \to f(x)$ 便几乎处处成立（且当 $1 < p < \infty$ 时在 $L^p$ 范数下亦收敛，见第 10 章 Hilbert 变换）。
> 2. **Gibbs 现象**：对具有跳跃间断点的分段光滑函数（如方波 $f(x) = \operatorname{sgn}(\sin(2\pi x))$，跃变高度 $J = 2$），尽管 $S_N f$ 在连续点逐点收敛，但在间断点两侧始终残留一个不可消除的过冲峰，其相对跃变高度的极限比值为
>
> $$
> \begin{aligned}
> \lim_{N\to\infty} \frac{\max S_N f - 1}{2}
>       &= \frac{1}{\pi}\int_0^\pi \frac{\sin t}{t}\,\mathrm{d} t - \frac{1}{2} \\
>       &\approx 0.08949 \quad (8.95\%).
> \end{aligned}
> $$
>
>     根源在于 Dirichlet 核 $D_N$ 存在负旁瓣；换用非负的 Fejér 核 $F_N$ 后，由极大值原理 $\sigma_N f$ 严格落在 $[-1, 1]$ 之内，过冲彻底消失。

## 9.2 Schwartz 空间、Fourier 逆转、Plancherel 与 Poisson 求和

从紧环面 $\mathbb{T}^n$ 过渡到非紧欧氏空间 $\mathbb{R}^n$，离散频谱 $\mathbb{Z}^n$ 化为连续频谱 $\mathbb{R}^n$。为了避免反复检验积分收敛与微分换序条件，我们先引入在微分、多项式乘法与 Fourier 变换下保持封闭的 Schwartz 速降函数空间。

> [!NOTE] 定义 9.6（Schwartz 速降函数空间）
> 记 $\mathbb{N}_0 \coloneqq \{0, 1, 2, \dots\}$。对多重指标 $\alpha, \beta \in \mathbb{N}_0^n$，令 $x^\alpha = x_1^{\alpha_1}\cdots x_n^{\alpha_n}$、$\partial^\beta = \partial_{x_1}^{\beta_1}\cdots \partial_{x_n}^{\beta_n}$。定义 **Schwartz 空间**为
>
> $$
> \begin{aligned}
> \mathcal{S}(\mathbb{R}^n) \coloneqq \Bigl\{f \in C^\infty(\mathbb{R}^n, \mathbb{C}) \;\Big|\;
>     \|f\|_{\alpha,\beta} &\coloneqq \sup_{x\in\mathbb{R}^n} |x^\alpha \partial^\beta f(x)| < \infty, \\
>     &\qquad \forall \alpha,\beta\in\mathbb{N}_0^n\Bigr\}.
> \end{aligned}
> $$
>
>   称序列 $f_k \to f$ 于 $\mathcal{S}(\mathbb{R}^n)$，若对一切 $\alpha, \beta \in \mathbb{N}_0^n$ 均有 $\|f_k - f\|_{\alpha,\beta} \to 0$。

可数族半范数 $\{\|\cdot\|_{\alpha,\beta}\}$ 在 $\mathcal{S}(\mathbb{R}^n)$ 上诱导完备可度量化局部凸拓扑（Fréchet 空间，见第 11 章），其等价刻画为对一切 $N \in \mathbb{N}_0, \beta \in \mathbb{N}_0^n$ 均有 $\sup_x (1+|x|)^N |\partial^\beta f(x)| < \infty$。显然 $C_c^\infty(\mathbb{R}^n) \subsetneq \mathcal{S}(\mathbb{R}^n) \subsetneq L^p(\mathbb{R}^n)$（$1 \le p \le \infty$），高斯函数 $e^{-\pi|x|^2} \in \mathcal{S}(\mathbb{R}^n) \setminus C_c^\infty(\mathbb{R}^n)$，且 $C_c^\infty(\mathbb{R}^n)$ 在 $\mathcal{S}(\mathbb{R}^n)$ 与 $L^p(\mathbb{R}^n)$（$1\le p<\infty$）中均稠密（借截断函数 $\chi(x/R)f(x)$）。须留意：仅函数自身速降远不足以落入 $\mathcal{S}(\mathbb{R}^n)$——例如 $f(x) = e^{-x^2}\sin(e^{x^2})$ 虽然超指数衰减，但导数 $f'(x) = 2x\cos(e^{x^2}) - 2x e^{-x^2}\sin(e^{x^2})$ 在无穷远处无界振荡，故 $f \notin \mathcal{S}(\mathbb{R})$。

> [!NOTE] 定义 9.7（$\mathbb{R}^n$ 上的 Fourier 变换）
> 对 $f \in L^1(\mathbb{R}^n)$，采用全卷统一的酉归一化约定，定义其 **Fourier 变换**与**逆变换候选项**为
>
> $$
> \begin{aligned}
> \mathcal{F}f(\xi) = \widehat{f}(\xi) &\coloneqq \int_{\mathbb{R}^n} f(x)\,e^{-2\pi i x \cdot \xi}\,\mathrm{d} x, \\
>     \mathcal{F}^\vee g(x) &\coloneqq \int_{\mathbb{R}^n} g(\xi)\,e^{2\pi i x \cdot \xi}\,\mathrm{d}\xi.
> \end{aligned}
> $$

> [!IMPORTANT] 命题 9.8（Fourier 运算律与 Schwartz 自同态）
> 设 $f, g \in \mathcal{S}(\mathbb{R}^n)$，$h, a \in \mathbb{R}^n$，$\lambda > 0$。记平移 $(\tau_h f)(x) = f(x-h)$、伸缩 $f_\lambda(x) = f(\lambda x)$。则：
>
> 1. **平移–调制与伸缩**：$\widehat{\tau_h f}(\xi) = e^{-2\pi i h\cdot\xi}\widehat{f}(\xi)$，$\widehat{e^{2\pi i a\cdot x} f}(\xi) = \widehat{f}(\xi - a)$，$\widehat{f_\lambda}(\xi) = \lambda^{-n}\widehat{f}(\xi/\lambda)$；
> 2. **卷积定理**：$\widehat{f * g}(\xi) = \widehat{f}(\xi)\widehat{g}(\xi)$；
> 3. **微分–乘法对偶**：对任意多重指标 $\alpha \in \mathbb{N}_0^n$，
>
> $$
> \begin{aligned}
> \widehat{\partial^\alpha f}(\xi) &= (2\pi i \xi)^\alpha \widehat{f}(\xi), \\
>       \partial^\alpha \widehat{f}(\xi) &= \widehat{(-2\pi i x)^\alpha f}(\xi);
> \end{aligned}
> $$
> 4. **乘法对偶恒等式**：$\int_{\mathbb{R}^n} \widehat{f}(x) g(x)\,\mathrm{d} x = \int_{\mathbb{R}^n} f(y)\widehat{g}(y)\,\mathrm{d} y$；
> 5. **连续自映射**：$\mathcal{F} : \mathcal{S}(\mathbb{R}^n) \to \mathcal{S}(\mathbb{R}^n)$ 是连续线性映射。

**证明.** (1) 与 (2)、(4) 均由平移不变性与 Fubini 定理（第 4 章）直接验证。(3) 第一式通过逐坐标分部积分获得（由于 $f \in \mathcal{S}(\mathbb{R}^n)$，无穷远边界项为零）：
  
$$
\begin{aligned}
\int_{\mathbb{R}^n} (\partial_{x_j} f)(x)\,e^{-2\pi i x\cdot\xi}\,\mathrm{d} x
    &= -\int_{\mathbb{R}^n} f(x)(-2\pi i \xi_j) e^{-2\pi i x\cdot\xi}\,\mathrm{d} x \\
    &= 2\pi i \xi_j \widehat{f}(\xi),
\end{aligned}
$$

  归纳即得任意 $\alpha$；第二式因 $|x^\alpha f(x)| \in L^1(\mathbb{R}^n)$，由控制收敛定理允许积分号下对 $\xi$ 逐阶求导。

  (5) 综合 (3) 两式，对任意 $\alpha, \beta \in \mathbb{N}_0^n$ 有
  
$$
(2\pi i\xi)^\alpha \partial^\beta \widehat{f}(\xi) = \mathcal{F}\!\left[\partial^\alpha\bigl((-2\pi i x)^\beta f\bigr)\right](\xi).
$$

  用 Leibniz 展开右端函数 $h_{\alpha,\beta} \coloneqq \partial^\alpha((-2\pi i x)^\beta f) \in \mathcal{S}(\mathbb{R}^n)$，并借 $(1+|x|)^{-n-1} \in L^1(\mathbb{R}^n)$ 估计 $|\widehat{h}_{\alpha,\beta}(\xi)| \le \|(1+|x|)^{n+1} h_{\alpha,\beta}\|_\infty \int_{\mathbb{R}^n} (1+|x|)^{-n-1}\,\mathrm{d} x$，即见 $\|\widehat{f}\|_{\alpha,\beta}$ 被有限个 $\|f\|_{\delta,\gamma}$ 线性控制，故 $\mathcal{F}$ 连续映 $\mathcal{S}(\mathbb{R}^n)$ 入自身。 $\blacksquare$

> [!IMPORTANT] 引理 9.9（高斯核自对偶）
> 设 $g(x) \coloneqq e^{-\pi|x|^2}$（$x \in \mathbb{R}^n$）。则 $\widehat{g}(\xi) = e^{-\pi|\xi|^2}$。

**证明.** 由 Fubini 分离变量归约至 $n = 1$：$g_1(x) = e^{-\pi x^2} \in \mathcal{S}(\mathbb{R})$ 满足一阶常微分方程 $g_1'(x) + 2\pi x g_1(x) = 0$。两边取 Fourier 变换，调用命题 9.8(3)（注意 $\widehat{2\pi x g_1} = i\frac{\mathrm{d}}{\mathrm{d}\xi}\widehat{g_1}$）：
  
$$
2\pi i \xi \widehat{g_1}(\xi) + i\,\widehat{g_1}'(\xi) = 0 \implies \widehat{g_1}'(\xi) + 2\pi\xi\widehat{g_1}(\xi) = 0.
$$

  于是 $\frac{\mathrm{d}}{\mathrm{d}\xi}\bigl(e^{\pi\xi^2}\widehat{g_1}(\xi)\bigr) = 0$，即 $\widehat{g_1}(\xi) = \widehat{g_1}(0)\,e^{-\pi\xi^2}$。极坐标计算知 $\widehat{g_1}(0) = \int_\mathbb{R} e^{-\pi x^2}\,\mathrm{d} x = 1$，故 $\widehat{g_1}(\xi) = e^{-\pi\xi^2}$，各坐标相乘得证。 $\blacksquare$

> [!IMPORTANT] 定理 9.10（Fourier 逆转定理）
> 对任意 $f \in \mathcal{S}(\mathbb{R}^n)$ 与 $x \in \mathbb{R}^n$，恒有
>
> $$
> f(x) = \int_{\mathbb{R}^n} \widehat{f}(\xi)\,e^{2\pi i x\cdot\xi}\,\mathrm{d}\xi = (\mathcal{F}^\vee \mathcal{F} f)(x).
> $$
>
>   因此 $\mathcal{F} : \mathcal{S}(\mathbb{R}^n) \xrightarrow{\sim} \mathcal{S}(\mathbb{R}^n)$ 是拓扑线性同构，逆映射为 $(\mathcal{F}^{-1}g)(x) = \widehat{g}(-x)$，且满足四阶周期 $\mathcal{F}^4 = \mathrm{id}$。

**证明.** 固定 $x \in \mathbb{R}^n$ 与 $\varepsilon > 0$，构造调制高斯函数 $h_\varepsilon(\xi) \coloneqq e^{-\pi\varepsilon^2|\xi|^2} e^{2\pi i x\cdot\xi} \in \mathcal{S}(\mathbb{R}^n)$。由引理 9.9 与命题 9.8(1)，
  
$$
\begin{aligned}
\widehat{h_\varepsilon}(y)
    &= \int_{\mathbb{R}^n} e^{-\pi\varepsilon^2|\xi|^2} e^{-2\pi i (y-x)\cdot\xi}\,\mathrm{d}\xi \\
    &= \varepsilon^{-n} e^{-\pi|y-x|^2/\varepsilon^2}.
\end{aligned}
$$

  将 $f$ 与 $h_\varepsilon$ 代入乘法对偶恒等式（命题 9.8(4)）并作变量替换 $y = x + \varepsilon z$：
  
$$
\int_{\mathbb{R}^n} \widehat{f}(\xi)\,e^{-\pi\varepsilon^2|\xi|^2} e^{2\pi i x\cdot\xi}\,\mathrm{d}\xi
    = \int_{\mathbb{R}^n} f(x + \varepsilon z)\,e^{-\pi|z|^2}\,\mathrm{d} z.
$$

  令 $\varepsilon \to 0^+$：左端被积函数模受控于 $|\widehat{f}(\xi)| \in L^1(\mathbb{R}^n)$，右端受控于 $\|f\|_\infty e^{-\pi|z|^2} \in L^1(\mathbb{R}^n)$ 且逐点趋于 $f(x) e^{-\pi|z|^2}$。两端同用控制收敛定理即得
  
$$
\int_{\mathbb{R}^n} \widehat{f}(\xi)\,e^{2\pi i x\cdot\xi}\,\mathrm{d}\xi = f(x)\int_{\mathbb{R}^n} e^{-\pi|z|^2}\,\mathrm{d} z = f(x).
$$

  注意到 $(\mathcal{F}^\vee g)(x) = \widehat{g}(-x)$，故 $\mathcal{F}^\vee : \mathcal{S}(\mathbb{R}^n) \to \mathcal{S}(\mathbb{R}^n)$ 亦连续；同理 $\mathcal{F}\mathcal{F}^\vee = \mathrm{id}$，因此 $\mathcal{F}$ 为同构且 $(\mathcal{F}^2 f)(x) = f(-x)$，从而 $\mathcal{F}^4 = \mathrm{id}$。 $\blacksquare$

 若 $f,\widehat f\in L^1(\mathbb{R}^n)$，上述逆转公式在 $f$ 的每个连续点 $x$ 仍成立。事实上，高斯平均在 $|y-x|<\delta$ 上的误差由连续性控制，远处的积分至多为 $\varepsilon^{-n}e^{-\pi\delta^2/\varepsilon^2}\|f\|_1\to0$。

> [!IMPORTANT] 定理 9.11（Plancherel 酉等距定理）
> 对任意 $f, g \in \mathcal{S}(\mathbb{R}^n)$，有
>
> $$
> \begin{aligned}
> \langle \widehat{f}, \widehat{g}\rangle_{L^2(\mathbb{R}^n)} &= \langle f, g\rangle_{L^2(\mathbb{R}^n)}, \\
>     \|\widehat{f}\|_{L^2(\mathbb{R}^n)} &= \|f\|_{L^2(\mathbb{R}^n)}.
> \end{aligned}
> $$
>
>   因而 $\mathcal{F}$ 唯一连续延拓为 $L^2(\mathbb{R}^n)$ 上的**酉算子** $\mathcal{F} : L^2(\mathbb{R}^n) \xrightarrow{\sim} L^2(\mathbb{R}^n)$，满足 $\mathcal{F}^* = \mathcal{F}^{-1}$。

**证明.** 对 $f, g \in \mathcal{S}(\mathbb{R}^n)$，置 $h(x) \coloneqq \overline{\widehat{g}(x)} \in \mathcal{S}(\mathbb{R}^n)$。由定理 9.10，
  
$$
\begin{aligned}
\widehat{h}(y)
    &= \int_{\mathbb{R}^n} \overline{\widehat{g}(x)}\,e^{-2\pi i x\cdot y}\,\mathrm{d} x \\
    &= \overline{\int_{\mathbb{R}^n} \widehat{g}(x)\,e^{2\pi i x\cdot y}\,\mathrm{d} x} = \overline{g(y)}.
\end{aligned}
$$

  调用命题 9.8(4)：
  
$$
\begin{aligned}
\int_{\mathbb{R}^n} \widehat{f}(x)\overline{\widehat{g}(x)}\,\mathrm{d} x
    &= \int_{\mathbb{R}^n} \widehat{f}(x) h(x)\,\mathrm{d} x \\
    &= \int_{\mathbb{R}^n} f(y)\widehat{h}(y)\,\mathrm{d} y = \int_{\mathbb{R}^n} f(y)\overline{g(y)}\,\mathrm{d} y.
\end{aligned}
$$

  令 $g = f$ 得 $\|\widehat{f}\|_{L^2} = \|f\|_{L^2}$。因 $\mathcal{S}(\mathbb{R}^n)$ 在完备空间 $L^2(\mathbb{R}^n)$ 中稠密，$\mathcal{F}$ 与 $\mathcal{F}^{-1}$ 均唯一延拓为 $L^2(\mathbb{R}^n)$ 上的有界线性等距，且在稠密子空间上 $\mathcal{F}\mathcal{F}^{-1} = \mathcal{F}^{-1}\mathcal{F} = I$，故延拓至全空间仍互逆，即 $\mathcal{F}$ 为酉同构。 $\blacksquare$

 将 $\|\widehat{f}\|_{L^\infty} \le \|f\|_{L^1}$ 与 Plancherel 等距 $\|\widehat{f}\|_{L^2} = \|f\|_{L^2}$ 结合第 6 章 Riesz–Thorin 复插值定理，即得 **Hausdorff–Young 不等式**：对一切 $1 \le p \le 2$ 与共轭指数 $p' = \frac{p}{p-1}$，恒有 $\|\widehat{f}\|_{L^{p'}(\mathbb{R}^n)} \le \|f\|_{L^p(\mathbb{R}^n)}$。

> [!IMPORTANT] 定理 9.12（Poisson 求和公式）
> 对任意 $f \in \mathcal{S}(\mathbb{R}^n)$ 与 $x \in \mathbb{R}^n$，恒有
>
> $$
> \sum_{k\in\mathbb{Z}^n} f(x + k) = \sum_{m\in\mathbb{Z}^n} \widehat{f}(m)\,e^{2\pi i m\cdot x};
> $$
>
>   特别在 $x = 0$ 处有 $\displaystyle\sum_{k\in\mathbb{Z}^n} f(k) = \sum_{m\in\mathbb{Z}^n} \widehat{f}(m)$。

**证明.** 定义周期化函数 $F(x) \coloneqq \sum_{k\in\mathbb{Z}^n} f(x + k)$。因 $f \in \mathcal{S}(\mathbb{R}^n)$，对 $x \in [0, 1]^n$ 有一致控制 $|f(x+k)| \le C(1+|k|)^{-n-1}$（一切偏导数亦然），故该级数绝对一致收敛于光滑周期函数 $F \in C^\infty(\mathbb{T}^n)$。计算 $F$ 在 $\mathbb{T}^n$ 上的第 $m$ 个 Fourier 系数（由 $\sum_k \int_{[0,1]^n} |f(x+k)|\,\mathrm{d} x = \|f\|_{L^1(\mathbb{R}^n)} < \infty$ 合法交换求和与积分）：
  
$$
\begin{aligned}
\widehat{F}(m)
    &= \int_{[0,1]^n} \left(\sum_{k\in\mathbb{Z}^n} f(x+k)\right) e^{-2\pi i m\cdot x}\,\mathrm{d} x \\
    &= \sum_{k\in\mathbb{Z}^n} \int_{[0,1]^n} f(x+k)\,e^{-2\pi i m\cdot(x+k)}\,\mathrm{d} x \\
    &= \int_{\mathbb{R}^n} f(y)\,e^{-2\pi i m\cdot y}\,\mathrm{d} y = \widehat{f}(m).
\end{aligned}
$$

  由于 $\widehat{f} \in \mathcal{S}(\mathbb{R}^n)$，级数 $G(x) \coloneqq \sum_{m\in\mathbb{Z}^n} \widehat{f}(m) e^{2\pi i m\cdot x}$ 亦绝对一致收敛于连续周期函数 $G \in C(\mathbb{T}^n)$，且显然满足 $\widehat{G}(m) = \widehat{f}(m) = \widehat{F}(m)$。由定理 9.3 的 Fourier 系数唯一性，$F \equiv G$，证毕。（由同一论证立即看到，只需满足衰减条件 $|f(x)| + |\widehat{f}(x)| \le C(1+|x|)^{-n-\delta}$（$\delta > 0$）且 $f$ 连续，Poisson 求和公式即严格成立。） $\blacksquare$

> **注 9.13（从 Poisson 求和到数论、调和位势与采样）**：
  对一维高斯核 $f(x) = e^{-\pi t x^2}$（$t > 0$）施用定理 9.12，即得 Jacobi $\theta$ 模变换 $\sum_{k\in\mathbb{Z}} e^{-\pi t k^2} = t^{-1/2}\sum_{m\in\mathbb{Z}} e^{-\pi m^2/t}$，这正是第 8 章证明 Riemann $\zeta(s)$ 函数方程的关键工具；此外，$\mathbb{R}$ 上的 Poisson 核 $P_y(x) = \frac{1}{\pi}\frac{y}{x^2+y^2}$ 满足 $\widehat{P_y}(\xi) = e^{-2\pi y|\xi|}$（习题 9.2），其周期化 $\sum_{k\in\mathbb{Z}} P_y(x+k)$ 恰好得到第 7 章单位圆盘上的调和 Poisson 核。

### 9.2.1 局部紧阿贝尔群上的抽象调和分析、Bochner 定理与经典积分变换

回顾前两节的环面 Fourier 级数（$\mathbb{T}^n \leftrightarrow \mathbb{Z}^n$）、欧氏 Fourier 变换（$\mathbb{R}^n \leftrightarrow \mathbb{R}^n$）以及数值计算中的离散 Fourier 变换（$\mathbb{Z}/N\mathbb{Z} \leftrightarrow \mathbb{Z}/N\mathbb{Z}$），它们实为同一套结构定理——**局部紧阿贝尔群**（LCA 群）上的抽象调和分析——在不同群上的具体实例化。

> [!IMPORTANT] 定理 9.14（Haar 测度的存在唯一性）
> 设 $G$ 为局部紧 Hausdorff 拓扑群（群乘法与求逆均连续）。则 $G$ 上存在非零左平移不变的局部有限正则正 Borel 测度 $\mu_G$（称为**左 Haar 测度**，满足 $\mu_G(g E) = \mu_G(E)$ 对一切 $g \in G$ 与 Borel 集 $E$ 成立），且在相差正常数倍的意义下**唯一**。记右平移诱导的模函数 $\Delta_G : G \to (\mathbb{R}_{>0}, \times)$（$\mu_G(E g) = \Delta_G(g)\mu_G(E)$）；当 $\Delta_G \equiv 1$ 时称 $G$ 为**幺模群**（特别地，一切紧群、离散群与阿贝尔群均幺模；若 $G$ 紧则常归一化为 $\mu_G(G) = 1$）。

当 $G$ 为局部紧 Hausdorff 阿贝尔群（记作 LCA 群，乘法常写作加法）时，其**Pontryagin 对偶群**（Pontryagin dual）定义为全部连续群特征标（到单位圆周群 $S^1 = \{z \in \mathbb{C} \mid |z| = 1\}$ 的连续同态）构成之阿贝尔群

$$
\widehat{G} \coloneqq \operatorname{Hom}_{\mathrm{cont}}(G, S^1),
$$

赋予紧致开拓扑（在 $G$ 的紧子集上一致收敛）。此时 $\widehat{G}$ 仍是 LCA 群，且 $G$ 紧当且仅当 $\widehat{G}$ 离散；对 $f \in L^1(G, \mu_G)$，抽象 Fourier 变换定义为

$$
\widehat{f}(\chi) \coloneqq \int_G f(x)\,\overline{\chi(x)}\,\mathrm{d}\mu_G(x), \qquad \chi \in \widehat{G}.
$$

> [!IMPORTANT] 定理 9.15（Pontryagin 对偶、抽象 Plancherel 与 Poisson 求和）
> 设 $G$ 为局部紧阿贝尔群，配备 Haar 测度 $\mu_G$。
>
> 1. **（Pontryagin 对偶定理）** 典范求值同态 $\Phi : G \to \widehat{\widehat{G}}$（$\Phi(x)(\chi) \coloneqq \chi(x)$）是拓扑群同构：$\widehat{\widehat{G}} \cong G$。
> 2. **（抽象 Plancherel 与逆转定理）** 在 $\widehat{G}$ 上存在唯一与之配对的**对偶 Haar 测度** $\mu_{\widehat{G}}$，使得对一切 $f \in L^1(G) \cap L^2(G)$ 有 $\|\widehat{f}\|_{L^2(\widehat{G})} = \|f\|_{L^2(G)}$，且 $\mathcal{F}$ 唯一延拓为酉同构 $L^2(G, \mu_G) \xrightarrow{\sim} L^2(\widehat{G}, \mu_{\widehat{G}})$；对满足 $f \in L^1(G),\, \widehat{f} \in L^1(\widehat{G})$ 的连续函数成立逆转公式 $f(x) = \int_{\widehat{G}} \widehat{f}(\chi)\chi(x)\,\mathrm{d}\mu_{\widehat{G}}(\chi)$。
> 3. **（一般 Poisson 求和）** 若 $H \le G$ 为闭子群，定义其**零化子** $H^\perp \coloneqq \{\chi \in \widehat{G} \mid \chi|_H \equiv 1\} \cong \widehat{G/H}$。在适当归一化 Haar 测度及正则衰减条件下，有 $\int_H f(h)\,\mathrm{d}\mu_H(h) = \int_{H^\perp} \widehat{f}(\chi)\,\mathrm{d}\mu_{H^\perp}(\chi)$（取 $G = \mathbb{R}^n,\; H = \mathbb{Z}^n$ 即得定理 9.12）。

  
  
  
**表 9.1：四类基本 LCA 群的 Pontryagin 对偶与 Fourier 分析统一对照**

  
  
| **原群 $G$** | **对偶群 $\widehat{G}$** | **配对特征标 $\chi(x)$** | **Plancherel / 逆转实例化** |
| --- | --- | --- | --- |
| $\mathbb{R}^n$ | $\mathbb{R}^n$ | $e^{2\pi i x\cdot\xi}$ | 欧氏 Fourier 变换（定理 9.11） |
| $\mathbb{T}^n = (\mathbb{R}/\mathbb{Z})^n$ | $\mathbb{Z}^n$ | $e^{2\pi i k\cdot x}$ | 环面 Fourier 级数（定理 9.4） |
| $\mathbb{Z}^n$ | $\mathbb{T}^n$ | $e^{2\pi i k\cdot\theta}$ | 离散时间 Fourier 变换（DTFT） |
| $\mathbb{Z}/N\mathbb{Z}$ | $\mathbb{Z}/N\mathbb{Z}$ | $e^{2\pi i jk/N}$ | 离散 Fourier 变换（DFT / FFT） |

  

哪些连续函数恰好是某正有限 Borel 测度的 Fourier 变换？Bochner 定理用纯粹的矩阵正定性给出了完整刻画（卷七第 1 章概率特征函数判准的源头）：

> [!IMPORTANT] 定理 9.16（Bochner 正定函数表示定理）
> 设 $G$ 为 LCA 群。连续函数 $f : G \to \mathbb{C}$ 称为**正定函数**（positive-definite function），若对任意有限点集 $x_1, \dots, x_m \in G$ 与复数 $c_1, \dots, c_m \in \mathbb{C}$ 均有
>
> $$
> \sum_{j, k = 1}^{m} c_j \bar{c}_k\, f(x_j - x_k) \ge 0.
> $$
>
>   则 $f$ 是连续正定函数，当且仅当存在对偶群 $\widehat{G}$ 上唯一的有限正正则 Borel 测度 $\mu \in \mathcal{M}_+(\widehat{G})$ 使得
>
> $$
> f(x) = \int_{\widehat{G}} \chi(x)\,\mathrm{d}\mu(\chi) \qquad (\forall x \in G)
> $$
>
>   （特别地，$\mu(\widehat{G}) = f(0)$，当 $f(0) = 1$ 时 $\mu$ 为概率测度；在 $G = \mathbb{R}^n$ 上即 $f(x) = \int_{\mathbb{R}^n} e^{2\pi i x\cdot\xi}\,\mathrm{d}\mu(\xi)$）。

**证明核心路径.** **充分性**直接检验：$\sum_{j,k} c_j \bar{c}_k f(x_j - x_k) = \int_{\widehat{G}} \bigl|\sum_j c_j \chi(x_j)\bigr|^2\,\mathrm{d}\mu(\chi) \ge 0$，且由 $\mu$ 的紧集内正则性及特征标在对偶群的紧集上随 $x$ 一致变化，知 $f$ 连续。
  **必要性**将群卷积代数接入第 13 章交换 Banach 代数与 GNS 框架：定义 $\Lambda_f(\varphi) \coloneqq \int_G f(x)\varphi(-x)\,\mathrm{d} x$ 与对合 $\varphi^*(x) \coloneqq \overline{\varphi(-x)}$；对任意 $\varphi \in L^1(G)$，作变量替换并由正定性（用 Riemann 和逼近）得 $\Lambda_f(\varphi^* * \varphi) = \iint_{G \times G} f(x - y)\overline{\varphi(x)}\varphi(y)\,\mathrm{d} x\,\mathrm{d} y \ge 0$。因此 $\Lambda_f$ 定义了交换 Banach $*$-代数 $L^1(G)$（其极大理想空间恰为 $\widehat{G}$）上的连续正线性泛函，满足 $|\Lambda_f(\varphi)| \le f(0)\|\widehat{\varphi}\|_\infty$（借 $C^*(G) \cong C_0(\widehat{G})$ 的 Gelfand 表示或 Krein–Milman 极点分解）。由第 5 章 Riesz–Markov–Kakutani 表示定理 5.18，存在唯一有限正 Borel 测度 $\mu$ 于 $\widehat{G}$ 上使 $\int_G f(x)\varphi(-x)\,\mathrm{d} x = \int_{\widehat{G}} \widehat{\varphi}(\chi)\,\mathrm{d}\mu(\chi)$；利用 Fubini 换序与 $f$ 的连续性即证 $f(x) = \int_{\widehat{G}} \chi(x)\,\mathrm{d}\mu(\chi)$。 $\blacksquare$

> **注 9.17（Laplace/Mellin 变换与径向 Fourier 变换下的 Bessel 函数与球谐函数）**：
  
1. **Laplace 与 Mellin 变换**：对半轴函数 $f$，**Laplace 变换** $(\mathcal{L}f)(s) \coloneqq \int_0^\infty f(t) e^{-st}\,\mathrm{d} t$ 实质上是给 $e^{-\sigma t} f(t)\mathbf{1}_{t\ge 0}$ 做 $\mathbb{R}$ 上 Fourier 变换并作复解析延拓（已用于第 8 章 Newman 陶伯定理，亦用于第 16 章半群预解式）；而**Mellin 变换** $(\mathcal{M}f)(s) \coloneqq \int_0^\infty f(t)\,t^s\,\frac{\mathrm{d} t}{t}$ 通过同构 $t = e^u$ 恰为乘法 LCA 群 $(\mathbb{R}_{>0}, \times)$（Haar 测度 $\frac{\mathrm{d} t}{t}$）上的 Fourier–Laplace 变换（例如第 8 章的 $\Gamma(s) = \mathcal{M}(e^{-t})(s)$ 与完备函数 $\xi(s) = \mathcal{M}(\psi)(s/2)$）。
2. **旋转对称、Bessel 函数与球谐函数**：$\mathbb{R}^n$ 上的 Fourier 变换与正交群 $O(n)$ 交换，故将径向函数 $f(x) = f_0(|x|)$（$n \ge 2$）仍映为径向函数，球面角积分给出精确的**Hankel–Bessel 变换公式**：
    
$$
\widehat{f}(\xi) = 2\pi\,|\xi|^{1 - \frac{n}{2}} \int_{0}^{\infty} f_0(r)\,J_{\frac{n}{2} - 1}\bigl(2\pi r|\xi|\bigr)\,r^{\frac{n}{2}}\,\mathrm{d} r,
$$

    其中 $J_\nu(z) = \sum_{m=0}^\infty \frac{(-1)^m}{m!\,\Gamma(m+\nu+1)}(z/2)^{2m+\nu}$ 为 $\nu$ 阶第一类 Bessel 函数（$n = 2$ 时为 $J_0$，$n = 3$ 时退化为初等函数 $J_{1/2}(z) = \sqrt{\frac{2}{\pi z}}\sin z$）。更一般地，将 $L^2(S^{n-1})$ 按球面 Laplace–Beltrami 算子 $-\Delta_{S^{n-1}}$ 的特征子空间正交分解为各次**球谐函数**（$k$ 次齐次调和多项式 $P_k(x)$ 在 $S^{n-1}$ 上的限制，特征值 $k(k+n-2)$），则有 **Bochner–Hecke 恒等式**：$\mathcal{F}\bigl(P_k(x) e^{-\pi|x|^2}\bigr)(\xi) = (-i)^k P_k(\xi) e^{-\pi|\xi|^2}$，且 $f_0(|x|)P_k(x)$ 的变换等于 $(-i)^k P_k(\xi)$ 乘以上述径向变换公式中将维数 $n$ 换为 $n+2k$ 所得的值。这一径向–球谐分解是求解高维波动、热与 Schrödinger 方程显式核及原子角动量谱的核心工具。

## 9.3 缓增分布、基本解、Paley–Wiener 与不确定性原理

### 9.3.1 缓增分布 $\mathcal{S}'(\mathbb{R}^n)$、广义导数与分布 Fourier 变换

记 $\mathcal{D}(\mathbb{R}^n)$ 为赋予严格诱导极限拓扑（其序列收敛要求支集含于某公共紧集且函数及各阶偏导数一致收敛）的 $C_c^\infty(\mathbb{R}^n)$，其连续对偶 $\mathcal{D}'(\mathbb{R}^n)$ 为一般**分布空间**。为了在其上自然地定义 Fourier 变换，我们把测试空间放宽为 $\mathcal{S}(\mathbb{R}^n)$，从而对偶空间相应收紧为“无穷远处多项式缓增”的分布：

> [!NOTE] 定义 9.18（缓增分布、广义导数与分布 Fourier 变换）
> 连续线性泛函 $u : \mathcal{S}(\mathbb{R}^n) \to \mathbb{C}$ 称为 **缓增分布**（tempered distribution），全体记为 $\mathcal{S}'(\mathbb{R}^n)$（记号 $\langle u, \varphi\rangle \coloneqq u(\varphi)$）。连续性等价于：存在 $C > 0$ 与 $N \in \mathbb{N}_0$ 使
>
> $$
> |\langle u, \varphi\rangle| \le C \sum_{|\alpha|\le N,\; |\beta|\le N} \|\varphi\|_{\alpha,\beta}, \qquad \forall \varphi \in \mathcal{S}(\mathbb{R}^n).
> $$
>
>   对 $u \in \mathcal{S}'(\mathbb{R}^n)$，通过伴随对偶定义其**广义偏导数**与**分布 Fourier 变换**：
>
> $$
> \begin{aligned}
> \langle \partial^\alpha u, \varphi\rangle &\coloneqq (-1)^{|\alpha|}\langle u, \partial^\alpha \varphi\rangle, \\
>     \langle \widehat{u}, \varphi\rangle &\coloneqq \langle u, \widehat{\varphi}\rangle \qquad (\forall \varphi \in \mathcal{S}(\mathbb{R}^n)).
> \end{aligned}
> $$

由于 $\mathcal{F}$ 与 $\partial^\alpha$ 均为 $\mathcal{S}(\mathbb{R}^n)$ 上的连续线性算子，上述对偶运算良定义，且 $\mathcal{F} : \mathcal{S}'(\mathbb{R}^n) \xrightarrow{\sim} \mathcal{S}'(\mathbb{R}^n)$ 仍是同构，满足 $\widehat{\partial^\alpha u} = (2\pi i \xi)^\alpha \widehat{u}$ 与 $\mathcal{F}^{-1}\mathcal{F} u = u$。每一局部可积且在无穷远处至多多项式增长的函数 $f$，以及每个 $f\in L^p(\mathbb{R}^n)$（$1\le p\le\infty$）均典范嵌入为正则分布 $\langle u_f, \varphi\rangle = \int_{\mathbb{R}^n} f\varphi\,\mathrm{d} x$；更一般地，任何缓增 Radon 测度 $\mu$ 也定义 $\langle u_\mu, \varphi\rangle = \int \varphi\,\mathrm{d}\mu$（正则当且仅当 $\mu \ll \mathrm{d} x$，见第 5 章 Radon–Nikodym 定理）。

#### 例 9.19（三类典型缓增分布）

  
1. **Dirac $\delta$ 分布**：$\langle \delta_a, \varphi\rangle \coloneqq \varphi(a)$（记 $\delta = \delta_0$）。一维 Heaviside 阶跃函数 $H = \mathbf{1}_{(0,\infty)}$ 满足 $\langle H', \varphi\rangle = -\int_0^\infty \varphi' = \varphi(0)$，即 $H' = \delta$。Fourier 变换立得
    
$$
\begin{aligned}
\langle \widehat{\delta}, \varphi\rangle &= \widehat{\varphi}(0) = \int_{\mathbb{R}^n} \varphi = \langle 1, \varphi\rangle \\
      &\implies \widehat{\delta} = 1, \quad \widehat{1} = \delta.
\end{aligned}
$$
2. **Cauchy 主值分布 $\operatorname{p.v.}(1/x)$**：在 $\mathbb{R}$ 上 $1/x \notin L^1_{\mathrm{loc}}(\mathbb{R})$，但对称抵消极限
    
$$
\left\langle \operatorname{p.v.}\frac{1}{x},\, \varphi\right\rangle \coloneqq \lim_{\varepsilon \to 0^+} \int_{|x| > \varepsilon} \frac{\varphi(x)}{x}\,\mathrm{d} x
$$

    良定义于 $\mathcal{S}'(\mathbb{R})$：拆成 $\int_{\varepsilon<|x|<1}\frac{\varphi(x)-\varphi(0)}{x}\,\mathrm{d} x + \int_{|x|\ge 1}\frac{\varphi(x)}{x}\,\mathrm{d} x$，极限模受控于 $2\|\varphi'\|_\infty + C\|(1+|x|)\varphi\|_\infty$。进一步计算其 Fourier 变换：对 $\varphi \in \mathcal{S}(\mathbb{R})$，利用对称截断与 Fubini 得
    
$$
\begin{aligned}
\left\langle \widehat{\operatorname{p.v.}\frac{1}{x}},\, \varphi\right\rangle
      &= \lim_{\varepsilon \to 0^+} \int_\mathbb{R} \varphi(\xi) \\
      &\quad \cdot \left(-2i\int_\varepsilon^{1/\varepsilon} \frac{\sin(2\pi x\xi)}{x}\,\mathrm{d} x\right)\mathrm{d}\xi.
\end{aligned}
$$

    因 Dirichlet 积分 $\int_\varepsilon^{1/\varepsilon} \frac{\sin(2\pi x\xi)}{x}\,\mathrm{d} x$ 一致有界且逐点趋于 $\frac{\pi}{2}\operatorname{sgn}(\xi)$（$\xi \neq 0$），控制收敛立得
    
$$
\widehat{\operatorname{p.v.}\frac{1}{x}}(\xi) = -i\pi\,\operatorname{sgn}(\xi).
$$

    这一恒等式将在第 10 章直接导出 Hilbert 变换的 $L^2$ 等距性。
3. **快振荡的指数增长函数仍是缓增分布**：函数 $e^{|x|^2} \in \mathcal{D}'(\mathbb{R}) \setminus \mathcal{S}'(\mathbb{R})$ 因超多项式增长而无法作用于所有测试函数（例如 $\varphi(x) = e^{-x^2/2} \in \mathcal{S}(\mathbb{R})$）；而 $f(x) = e^x \cos(e^x)$ 尽管逐点呈指数增长，却是有界函数 $g(x) = \sin(e^x) \in L^\infty(\mathbb{R})$ 的导数，因此作为 $g'$ 定义的 $\langle f, \varphi\rangle = -\int_\mathbb{R} \sin(e^x)\varphi'(x)\,\mathrm{d} x$ 属于 $\mathcal{S}'(\mathbb{R})$。弱意义下的振荡抵消可使逐点快速增长的函数仍定义缓增分布。

### 9.3.2 常系数线性 PDE 基本解与 $-\Delta G = \delta$ 的 Green 函数

对常系数线性微分算子 $P(\partial) = \sum_{|\alpha|\le m} c_\alpha \partial^\alpha$，若分布 $G \in \mathcal{D}'(\mathbb{R}^n)$ 满足

$$
P(\partial) G = \delta,
$$

称 $G$ 为 $P(\partial)$ 的**基本解**（fundamental solution / 自由空间 Green 函数）。于是对任意紧支源项 $f \in C_c^\infty(\mathbb{R}^n)$，卷积 $u \coloneqq G * f$ 满足 $P(\partial) u = (P(\partial)G) * f = \delta * f = f$。若 $G\in\mathcal{S}'(\mathbb{R}^n)$，Fourier 变换将方程化为代数方程 $P(2\pi i \xi)\widehat{G}(\xi) = 1$；对椭圆算子 $-\Delta$，特征多项式 $4\pi^2|\xi|^2$ 仅在原点为零，我们用 Green 恒等式直接严格导出全维数 Newton 位势与对数位势：

> [!IMPORTANT] 定理 9.20（Laplace 算子 $-\Delta$ 在 $\mathbb{R}^n$ 中的基本解）
> 记单位球面 $S^{n-1} \subset \mathbb{R}^n$ 的表面积为 $|S^{n-1}| = n\omega_n = \frac{2\pi^{n/2}}{\Gamma(n/2)}$，其中 $\omega_n = \frac{\pi^{n/2}}{\Gamma(n/2+1)}$ 为第 5 章定义的单位 $n$ 维欧氏球体积。定义局部可积缓增分布 $G \in L^1_{\mathrm{loc}}(\mathbb{R}^n) \cap \mathcal{S}'(\mathbb{R}^n)$ 为
>
> $$
> G(x) \coloneqq
>     \begin{cases}
>       -\dfrac{1}{2}|x|, & n = 1, \\[6pt]
>       -\dfrac{1}{2\pi}\ln|x|, & n = 2, \\[8pt]
>       \dfrac{1}{(n-2)|S^{n-1}|}\,|x|^{2-n}, & n \ge 3.
>     \end{cases}
> $$
>
>   则在 $\mathcal{S}'(\mathbb{R}^n)$ 意义下恒有 $-\Delta G = \delta$。

**证明.** $n = 1$ 时 $(-G)'' = (\frac{1}{2}\operatorname{sgn})' = \delta$ 显然。下设 $n \ge 2$。极坐标检验立知 $G \in L^1_{\mathrm{loc}}(\mathbb{R}^n)$ 且至多对数增长，故 $G \in \mathcal{S}'(\mathbb{R}^n)$。在 $\mathbb{R}^n \setminus \{0\}$ 上直接径向求导：
  
$$
\begin{aligned}
\nabla G(x) &= -\frac{1}{|S^{n-1}|}\frac{x}{|x|^n}, \\
    \Delta G(x) &= -\frac{1}{|S^{n-1}|}\left(\frac{n}{|x|^n} - \frac{n|x|^2}{|x|^{n+2}}\right) = 0,
\end{aligned}
$$

  （$n = 2$ 时 $|S^1| = 2\pi$，两式同样成立）。任取 $\varphi \in \mathcal{S}(\mathbb{R}^n)$。由于 $G\Delta\varphi \in L^1(\mathbb{R}^n)$，由控制收敛定理，
  
$$
\begin{aligned}
\langle -\Delta G, \varphi\rangle
    &= -\int_{\mathbb{R}^n} G(x)\Delta\varphi(x)\,\mathrm{d} x \\
    &= -\lim_{\varepsilon \to 0^+}\lim_{R\to\infty}\int_{\varepsilon < |x| < R} G\Delta\varphi\,\mathrm{d} x.
\end{aligned}
$$

  在球壳 $A_{\varepsilon, R} = \{\varepsilon < |x| < R\}$ 上，因 $\Delta G = 0$，Green 第二恒等式给出
  
$$
-\int_{A_{\varepsilon, R}} G\Delta\varphi\,\mathrm{d} x
    = \int_{\partial A_{\varepsilon, R}} \left(\varphi\frac{\partial G}{\partial\nu} - G\frac{\partial\varphi}{\partial\nu}\right)\mathrm{d} S,
$$

  其中 $\nu$ 为 $A_{\varepsilon, R}$ 的外单位法向量。当 $R \to \infty$ 时，因 $\varphi, \nabla\varphi \in \mathcal{S}(\mathbb{R}^n)$ 速降而 $G, \nabla G$ 至多对数增长，外球面 $|x| = R$ 上的积分趋于 $0$。在内球面 $|x| = \varepsilon$ 上，外法向指向原点：$\nu = -\frac{x}{\varepsilon}$，故法向导数恰为
  
$$
\left.\frac{\partial G}{\partial\nu}\right|_{|x|=\varepsilon} = -\nabla G(x)\cdot\frac{x}{\varepsilon} = +\frac{1}{|S^{n-1}|\,\varepsilon^{n-1}}.
$$

  于是剩余两项中，第二项满足
  
$$
\begin{aligned}
\left|\int_{|x|=\varepsilon} G\frac{\partial\varphi}{\partial\nu}\,\mathrm{d} S\right|
    &\le \|\nabla\varphi\|_\infty\,|S^{n-1}|\,\varepsilon^{n-1}|G(\varepsilon)| \\
    &\xrightarrow{\varepsilon\to 0^+} 0
\end{aligned}
$$

  （$n=2$ 为 $O(\varepsilon|\ln\varepsilon|)$，$n\ge 3$ 为 $O(\varepsilon)$）；第一项恰为 $\varphi$ 在半径 $\varepsilon$ 球面上的均值：
  
$$
\begin{aligned}
\int_{|x|=\varepsilon} \varphi(x)\,\frac{1}{|S^{n-1}|\,\varepsilon^{n-1}}\,\mathrm{d} S(x)
    &\xrightarrow{\varepsilon\to 0^+} \varphi(0) = \langle \delta, \varphi\rangle.
\end{aligned}
$$

  汇总得 $\langle -\Delta G, \varphi\rangle = \langle \delta, \varphi\rangle$，即 $-\Delta G = \delta$。 $\blacksquare$

 在频率空间中，当 $n \ge 3$ 时 $\frac{1}{4\pi^2|\xi|^2} \in L^1_{\mathrm{loc}}(\mathbb{R}^n) \cap \mathcal{S}'(\mathbb{R}^n)$ 正是 $\widehat{G}(\xi)$；而 $n=2$ 时 $|\xi|^{-2}$ 在原点不可积，需经有限部正则化，这与空间域中对数位势在无穷远处的增长相对应。该基本解既是第 16 章椭圆 PDE 表示公式的基石，也是第 18 章微局部参量构造（Parametrix）的零阶模型。

### 9.3.3 Paley–Wiener 紧支集定理与 Heisenberg 不确定性原理

> [!IMPORTANT] 定理 9.21（Paley–Wiener–Schwartz 紧支集定理）
> 设 $R > 0$。整函数 $F : \mathbb{C}^n \to \mathbb{C}$ 是某个支集含于闭球 $\overline{B}_R(0)$ 的光滑函数 $f \in C_c^\infty(\mathbb{R}^n)$ 的 Fourier–Laplace 变换 $F(\zeta) = \int_{\mathbb{R}^n} f(x) e^{-2\pi i x\cdot\zeta}\,\mathrm{d} x$，当且仅当对任意 $N \in \mathbb{N}_0$ 均存在 $C_N > 0$ 使得
>
> $$
> |F(\zeta)| \le C_N (1 + |\zeta|)^{-N} e^{2\pi R |\operatorname{Im}\zeta|}, \qquad \forall \zeta \in \mathbb{C}^n.
> $$
>
>   （若将 $(1+|\zeta|)^{-N}$ 放宽为某个多项式增长 $(1+|\zeta|)^M$，则恰刻画支集含于 $\overline{B}_R(0)$ 的紧支分布 $u \in \mathcal{E}'(\mathbb{R}^n)$。）

**证明.** **必要性**：设 $f \in C_c^\infty(\overline{B}_R(0))$。由紧区间积分号下求复导，知 $F$ 为 $\mathbb{C}^n$ 上整函数。对任意多重指标 $\alpha$，分部积分给出 $(2\pi i \zeta)^\alpha F(\zeta) = \int_{\overline{B}_R(0)} (\partial^\alpha f)(x) e^{-2\pi i x\cdot\zeta}\,\mathrm{d} x$。由于 $|x| \le R$ 时 $|e^{-2\pi i x\cdot\zeta}| = e^{2\pi x\cdot\operatorname{Im}\zeta} \le e^{2\pi R|\operatorname{Im}\zeta|}$，取模即得所需速降指数界。

  **充分性**：在以 $\xi\in\mathbb{R}^n$ 为心、各半径均为 $1$ 的多圆盘上，题设给出 $|F|\le C_N'(1+|\xi|)^{-N}$。由 Cauchy 估计，各阶导数亦速降，故 $F|_{\mathbb{R}^n}\in\mathcal{S}(\mathbb{R}^n)$。定义 $f(x) \coloneqq \int_{\mathbb{R}^n} F(\xi) e^{2\pi i x\cdot\xi}\,\mathrm{d}\xi \in C^\infty(\mathbb{R}^n)$，由逆转定理知 $\widehat{f} = F|_{\mathbb{R}^n}$。任取 $|x| > R$ 与任意参数 $t > 0$，令方向向量 $\eta = t \frac{x}{|x|} \in \mathbb{R}^n$。因 $F$ 整且沿水平实方向超多项式衰减，调用第 7 章 Cauchy 围道平移定理将积分路径从 $\mathbb{R}^n$ 平移至 $\mathbb{R}^n + i\eta$：
  
$$
\begin{aligned}
f(x) &= \int_{\mathbb{R}^n} F(\xi + i\eta)\,e^{2\pi i x\cdot(\xi + i\eta)}\,\mathrm{d}\xi \\
    &= e^{-2\pi t |x|} \int_{\mathbb{R}^n} F(\xi + i\eta)\,e^{2\pi i x\cdot\xi}\,\mathrm{d}\xi.
\end{aligned}
$$

  取 $N = n + 1$ 代入题设上界（注意 $|\operatorname{Im}(\xi+i\eta)| = t$ 且 $1 + |\xi + i\eta| \ge 1 + |\xi|$）：
  
$$
|f(x)| \le C_{n+1}\,e^{-2\pi t(|x| - R)} \int_{\mathbb{R}^n} (1 + |\xi|)^{-n-1}\,\mathrm{d}\xi \xrightarrow{t \to +\infty} 0.
$$

  因此 $|x| > R$ 时 $f(x) = 0$，即 $\operatorname{supp} f \subseteq \overline{B}_R(0)$。 $\blacksquare$

由此直接得到一个重要推论：非零函数 $f$ 与 $\widehat{f}$ 不能同时具有紧支集（若 $f$ 紧支，则 $\widehat{f}$ 为整函数，不可能在非空开集上恒为零）。以下定理将这一限制定量表述为二阶矩下界：

> [!IMPORTANT] 定理 9.22（Heisenberg 不确定性原理）
> 对任意 $f \in \mathcal{S}(\mathbb{R})$（及更一般地一切满足 $f, x f, \xi\widehat{f} \in L^2(\mathbb{R})$ 的函数）与任意中心点 $x_0, \xi_0 \in \mathbb{R}$，恒有
>
> $$
> \|(x - x_0) f\|_{L^2(\mathbb{R})}\,\|(\xi - \xi_0)\widehat{f}\|_{L^2(\mathbb{R})} \ge \frac{1}{4\pi}\|f\|_{L^2(\mathbb{R})}^2.
> $$
>
>   对非零函数，等号成立当且仅当 $f$ 为调制平移高斯波包 $f(x) = c\,e^{2\pi i \xi_0 x} e^{-\alpha(x-x_0)^2}$（$\alpha > 0,\, c \in \mathbb{C}\setminus\{0\}$）。在高维 $\mathbb{R}^n$ 中，相应下界为 $\||x - x_0| f\|_{L^2}\||\xi - \xi_0|\widehat{f}\|_{L^2} \ge \frac{n}{4\pi}\|f\|_{L^2}^2$。

**证明.** 以 $e^{-2\pi i \xi_0 x}f(x+x_0)$ 代替 $f$（不改变 $L^2$ 范数），不妨设 $x_0 = \xi_0 = 0$。对 $f \in \mathcal{S}(\mathbb{R})$ 分部积分（无穷远边界项为零）：
  
$$
\begin{aligned}
\|f\|_{L^2}^2 &= \int_\mathbb{R} |f(x)|^2\cdot 1\,\mathrm{d} x = -\int_\mathbb{R} x\,\frac{\mathrm{d}}{\mathrm{d} x}\bigl(|f(x)|^2\bigr)\,\mathrm{d} x \\
    &= -2\operatorname{Re}\int_\mathbb{R} x f(x)\,\overline{f'(x)}\,\mathrm{d} x.
\end{aligned}
$$

  由 Cauchy–Schwarz 不等式与 Plancherel 等距（定理 9.11）及微分对偶 $\widehat{f'}(\xi) = 2\pi i \xi\widehat{f}(\xi)$：
  
$$
\begin{aligned}
\|f\|_{L^2}^2 &\le 2\,\|x f\|_{L^2}\,\|f'\|_{L^2} \\
    &= 2\,\|x f\|_{L^2}\,\|\widehat{f'}\|_{L^2} = 4\pi\,\|x f\|_{L^2}\,\|\xi\widehat{f}\|_{L^2},
\end{aligned}
$$

  即得 $\|x f\|_{L^2}\|\xi\widehat{f}\|_{L^2} \ge \frac{1}{4\pi}\|f\|_{L^2}^2$。等号成立当且仅当 $f'$ 与 $-x f$ 同向共线，即存在 $\alpha > 0$ 使 $f'(x) = -2\alpha x f(x)$，解此常微分方程唯一得 $f(x) = c\,e^{-\alpha x^2}$。高维情形将 $1$ 替换为 $\frac{1}{n}\operatorname{div}(x)$ 重复完全相同的散度分部积分即得系数 $\frac{n}{4\pi}$。 $\blacksquare$

## 9.4 数值实验：FFT 频谱泄漏、Gibbs 过冲与不确定性下界

在离散计算中，快速 Fourier 变换（FFT）是连续变换在周期网格上的精确代数镜像；但在有限窗口截断非整周期信号时，矩形窗的隐式卷积正对应 Dirichlet 核的旁瓣，引发显著的**频谱泄漏**，而施加平滑窗（如 Hann 窗）则相当于频率平滑衰减旁瓣。

——

#### Python / NumPy / SciPy：FFT 频谱泄漏、Gibbs 常数与 Heisenberg 下界

下方脚本依次验证：(1) 非整周期正弦波 $\sin(2\pi\cdot 12.37\,t)$ 的离散 Parseval 能量守恒，以及矩形窗与 Hann 窗的远端旁瓣抑制比；(2) 方波 Fourier 部分和 $S_N f$ 逼近 Wilbraham–Gibbs 过冲常数 $\frac{1}{\pi}\mathrm{Si}(\pi)-\frac{1}{2} \approx 0.08949$，对照 Fejér 平均 $\sigma_N f$ 的零过冲逼近；(3) 高斯波包、双指数波包与平滑矩形波包的时频不确定性乘积 $\Delta x\cdot\Delta\xi$ 与理论下界 $\frac{1}{4\pi} \approx 0.07958$ 之比。

```python
import numpy as np
from scipy.special import sici

def demo_fft_leakage() -> None:
    N = 256
    t = np.arange(N) / N
    f = np.sin(2.0 * np.pi * 12.37 * t)
    win = np.hanning(N)
    # 离散 Parseval 能量验证与加窗旁瓣对比
    e_time = np.mean(f ** 2)
    e_freq = np.sum(np.abs(np.fft.fft(f) / N) ** 2)
    F_rect = np.fft.rfft(f) / N
    F_hann = np.fft.rfft(f * win) / (np.sum(win) / 2.0)
    mask = np.abs(np.arange(len(F_rect)) - 12) >= 10
    sl_rect = np.max(np.abs(F_rect[mask])) / np.max(np.abs(F_rect))
    sl_hann = np.max(np.abs(F_hann[mask])) / np.max(np.abs(F_hann))
    print(f"Parseval diff: {abs(e_time - e_freq):.2e}")
    print(f"Sidelobe rect: {sl_rect:.4e} ({20*np.log10(sl_rect):.1f} dB)")
    print(f"Sidelobe Hann: {sl_hann:.4e} ({20*np.log10(sl_hann):.1f} dB)")

def demo_gibbs_vs_fejer() -> None:
    # 方波 f(x) = sgn(sin(2 pi x)), 跃变高度 J = 2
    x = np.linspace(0.0, 0.5, 40001)
    si_pi, _ = sici(np.pi)
    wilbraham = si_pi / np.pi - 0.5
    print(f"Theory Gibbs overshoot/J: {wilbraham:.6f}")
    for N in [20, 80, 320]:
        ks = np.arange(1, N + 1, 2)
        sines = np.sin(2.0 * np.pi * np.outer(ks, x))
        S_N = (4.0 / np.pi) * np.sum(sines / ks[:, None], axis=0)
        w = 1.0 - ks / N
        sig_N = (4.0 / np.pi) * np.sum((w / ks)[:, None] * sines, axis=0)
        ov_dir = (np.max(S_N) - 1.0) / 2.0
        fmax = np.max(sig_N)
        print(f"N={N:3d}: Dir ov/J={ov_dir:.6f}, Fejer max={fmax:.6f}")

def demo_heisenberg() -> None:
    M, L = 16384, 40.0
    dx = 2.0 * L / M
    x = -L + np.arange(M) * dx
    xi = np.fft.fftfreq(M, d=dx)
    dxi = 1.0 / (2.0 * L)
    waves = [
        ("Gaussian", np.exp(-np.pi * x ** 2)),
        ("Laplace", np.exp(-2.0 * np.abs(x))),
        ("SmoothBox", 0.5 * (np.tanh((0.5 - np.abs(x)) / 0.05) + 1.0)),
    ]
    bound = 1.0 / (4.0 * np.pi)
    print(f"Heisenberg bound 1/(4 pi) = {bound:.6f}")
    for name, f in waves:
        f_hat = np.fft.fft(np.fft.ifftshift(f)) * dx
        n2 = np.sum(np.abs(f) ** 2) * dx
        sx = np.sqrt(np.sum((x ** 2) * np.abs(f) ** 2) * dx / n2)
        sxi = np.sqrt(np.sum((xi ** 2) * np.abs(f_hat) ** 2) * dxi / n2)
        prod = sx * sxi
        print(f"{name:10s}: dx*dxi={prod:.6f} (ratio={prod / bound:.4f})")

if __name__ == "__main__":
    demo_fft_leakage()
    demo_gibbs_vs_fejer()
    demo_heisenberg()
```

  **现象解读**：离散 Parseval 误差为 $1.11 \times 10^{-16}$（接近双精度浮点精度）；非整周期采样下矩形窗远端旁瓣为 $-25.7\,\mathrm{dB}$，施加 Hann 窗后降至 $-68.4\,\mathrm{dB}$（光滑度提高 2 阶换取高频 $O(|\xi|^{-3})$ 衰减）。方波在 $N=20, 80, 320$ 阶的 Dirichlet 相对过冲分别为 $0.089907,\, 0.089516,\, 0.089491$，趋近理论极限 $0.089490$（占总跃变高度 $2$ 的 $8.95\%$）；而 Fejér 平均最大值依次为 $0.9682,\, 0.9920,\, 0.9980$，无过冲现象。在时频不确定性实验中，高斯波包取到下界 $0.079577$（比值 $1.0000$），尖顶的 Laplace 波包增至 $1.4182$ 倍，陡边平滑矩形波包为 $2.0740$ 倍。

——

> [!NOTE] 多维视角：Fourier 分析的对偶结构与跨章联系
> - **群对偶视角（直连卷一与第 13 章）**：环面 $\mathbb{T}^n$ 与整格 $\mathbb{Z}^n$、欧氏空间 $\mathbb{R}^n$ 与自身均为局部紧阿贝尔群的 Pontryagin 对偶；Parseval 与 Plancherel 定理分别是紧群与非紧群上的酉特征标展开。
> - **PDE 与微局部接口（直供第 15–18 章）**：Schwartz 空间与缓增分布把微分算子化为符号乘法；$-\Delta G = \delta$ 的基本解是椭圆正则性与 Green 表示公式的原型，而 Paley–Wiener 指数型增长界与不确定性原理正是第 18 章波前集和相空间微局部化的前奏。
> - **复分析与数论桥梁（衔接第 7–8 章）**：Paley–Wiener 充分性借助复平面围道平移，Poisson 求和导出 Jacobi $\theta$ 函数模变换与 $\zeta(s)$ 对称方程，主值分布的变换则直接导向第 10 章的 Hilbert 变换。

## 本章习题

1. **9.1** **[基础]**
    （**Riemann–Lebesgue 引理的平移证法**）设 $f \in L^1(\mathbb{R}^n)$。利用平移不变性证明：对任意 $\xi \in \mathbb{R}^n \setminus \{0\}$，有
    
$$
\begin{aligned}
\widehat{f}(\xi) = \frac{1}{2}\int_{\mathbb{R}^n}
      &\left(f(x) - f\!\left(x - \frac{\xi}{2|\xi|^2}\right)\right) \\
      &\cdot e^{-2\pi i x\cdot\xi}\,\mathrm{d} x,
\end{aligned}
$$

    并由此结合 $L^1(\mathbb{R}^n)$ 中平移的连续性证明 $\lim_{|\xi|\to\infty} \widehat{f}(\xi) = 0$。
2. **9.2** **[基础]**
    计算 $\mathbb{R}$ 上双指数函数 $f_a(x) = e^{-a|x|}$（$a > 0$）的 Fourier 变换 $\widehat{f_a}(\xi)$。由此利用 Fourier 逆转定理求出 Poisson 核 $P_y(x) = \frac{1}{\pi}\frac{y}{x^2 + y^2}$（$y > 0$）的 Fourier 变换 $\widehat{P_y}(\xi) = e^{-2\pi y|\xi|}$，并立即验证卷积半群律 $P_s * P_t = P_{s+t}$（$s, t > 0$）。
3. **9.3** **[进阶]**
    对高斯函数 $f(x) = e^{-\pi t x^2}$（$t > 0$）与双指数函数 $g(x) = e^{-2\pi a|x|}$（$a > 0$）分别应用 Poisson 求和公式（定理 9.12），严格推导：
    
   (a) Jacobi $\theta$ 变换：$\displaystyle\sum_{k\in\mathbb{Z}} e^{-\pi t k^2} = t^{-1/2}\sum_{m\in\mathbb{Z}} e^{-\pi m^2 / t}$；
   (b) 精确无穷级数求和：$\displaystyle\sum_{k\in\mathbb{Z}} \frac{1}{k^2 + a^2} = \frac{\pi}{a}\coth(\pi a)$。
4. **9.4** **[进阶]**
    设 $u \in \mathcal{S}'(\mathbb{R})$ 满足缓增分布方程 $x u = 0$（即对一切 $\varphi \in \mathcal{S}(\mathbb{R})$ 有 $\langle u, x\varphi\rangle = 0$）。取固定截断函数 $\chi \in C_c^\infty(\mathbb{R})$ 满足 $\chi(0) = 1$，令 $g(x) \coloneqq \varphi(x) - \varphi(0)\chi(x)$，将任意 $\varphi \in \mathcal{S}(\mathbb{R})$ 写成 $\varphi(x) = \varphi(0)\chi(x) + x\psi(x)$（其中 $\psi(x) = \int_0^1 g'(tx)\,\mathrm{d} t$），先验证 $\psi \in \mathcal{S}(\mathbb{R})$，再证明必存在常数 $c \in \mathbb{C}$ 使 $u = c\,\delta$。进一步归纳证明：$x^m u = 0$（$m \in \mathbb{N}$）在 $\mathcal{S}'(\mathbb{R})$ 中的通解为 $u = \sum_{j=0}^{m-1} c_j \delta^{(j)}$。
5. **9.5** **[挑战]**
    （**Shannon–Whittaker 带限采样定理**）设 $f \in L^2(\mathbb{R}) \cap C(\mathbb{R})$ 为带宽 $B > 0$ 的带限信号，即 $\operatorname{supp}\widehat{f} \subseteq [-B, B]$（从而 $\widehat{f} \in L^1(\mathbb{R})$）。将 $\widehat{f}$ 在区间 $[-B, B]$ 上展开为 $L^2([-B, B])$ Fourier 级数，再代回 Fourier 逆转公式，证明精确采样重构恒等式
    
$$
f(x) = \sum_{k\in\mathbb{Z}} f\!\left(\frac{k}{2B}\right) \frac{\sin\bigl(\pi(2Bx - k)\bigr)}{\pi(2Bx - k)},
$$

    且该级数同时在 $L^2(\mathbb{R})$ 范数意义下及 $\mathbb{R}$ 上**一致**收敛于 $f$。
6. **9.6** **[编程]**
    编写 Python 脚本：(a) 对 $t \in \{0.01, 0.1, 1.0, 10.0\}$ 数值验证习题 9.3(a) 中的高斯 Poisson 求和恒等式，并比较仅取 $|k| \le 3$ 与 $|m| \le 3$ 截断项时空间域求和与频率域求和的指数加速差异；(b) 构造带限测试信号 $f(x) = \operatorname{sinc}(2x)^2 + \frac{1}{2}\operatorname{sinc}\bigl(3(x - 0.3)\bigr)$（带宽 $B = 2$，其中 $\operatorname{sinc}(u) = \frac{\sin(\pi u)}{\pi u}$），对比 Nyquist 临界采样 $f_s = 2B = 4$、过采样 $f_s = 5$ 与欠采样 $f_s = 2.5$ 的重构最大误差，观察混叠（aliasing）失真现象。
