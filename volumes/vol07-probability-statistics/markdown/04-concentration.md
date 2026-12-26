# 第 4 章 集中不等式、高维几何与随机矩阵

> [!TIP] 高维空间的反直觉几何：从单方向极限定理到非渐近一致控制
> 从 $d=200$ 维标准正态总体 $\mathcal{N}(0,I_d)$ 中独立抽取 $n=800$ 个样本并构造样本协方差矩阵 $\widehat{\Sigma}_n = \frac{1}{n}\sum_{i=1}^n X_i X_i^T$。沿任意预先指定的固定单位方向 $u$，标量方差估计 $u^T\widehat{\Sigma}_n u$ 的标准差仅为 $\sqrt{2/n}=0.05$；然而若考察全部方向上的最坏偏差 $\|\widehat{\Sigma}_n - I_d\|_{\mathrm{op}}$，由纵横比 $d/n=1/4$ 预测的极限谱区间为 $[0.25,\, 2.25]$，其右端点比真值高 $125\%$。
>
> 经典中心极限定理只刻画固定维数 $d$ 下 $n\to\infty$ 的逐点渐近分布，而现代数据科学、随机数值线性代数与高维统计要求同时控制成千上万个随机量（乃至无穷多个方向）在有限样本下的联合涨落。本章循着“标量—矩阵—谱极限”三条递进轴线展开：
>
> 1. **标量与高维测度集中**：用指数矩法证明亚高斯/次指数尾界（Hoeffding、Bernstein 与 McDiarmid 不等式），并经由高斯等周不等式与 Talagrand 凸距离揭示高维乘积空间上的 Lipschitz 集中现象；
> 2. **矩阵集中与随机降维**：借助 Lieb 凹性将标量指数矩法推广为矩阵 Bernstein 不等式，证明 Johnson–Lindenstrauss 随机投影保距引理与流式 Count-Sketch 的方差界；
> 3. **随机矩阵谱理论**：通过 Catalan 非交叉配对的矩法证明 Wigner 半圆律，用 Stieltjes 变换推导样本协方差的 Marchenko–Pastur 谱极限，建立尖峰协方差的 BBP 相变、Tracy–Widom 边缘普适性与 Voiculescu 自由概率论，并以 $\varepsilon$-网论证给出非渐近奇异值双侧界。

## 4.1 亚高斯与次指数尾界、高斯等周与 Talagrand 凸距离

控制独立随机变量之和偏离均值的概率，核心技巧是 Chernoff 指数矩法：对任意 $\lambda > 0$ 应用 Markov 不等式，将尾概率转化为**矩母函数**（MGF）$M_X(\lambda) \coloneqq \mathbb{E}[e^{\lambda X}]$ 的优化问题

$$
{\mathbb{P}}(X \ge t) = {\mathbb{P}}\bigl(e^{\lambda X} \ge e^{\lambda t}\bigr)
  \le \inf_{\lambda > 0} \exp\!\bigl(-\lambda t + \ln \mathbb{E}[e^{\lambda X}]\bigr).
$$

对数矩母函数的二次上界若在全实轴成立，就得到亚高斯条件；若只要求在原点邻域成立，就得到更宽的次指数条件。

> [!NOTE] 定义 4.1（亚高斯与次指数随机变量）
> 设 $X$ 为零均值实随机变量（$\mathbb{E}[X]=0$）。
>
> 1. 若存在常数 $\sigma > 0$（称 $\sigma^2$ 为**方差代理**，variance proxy），使对一切 $\lambda\in{\mathbb{R}}$ 均有
>
> $$
> \mathbb{E}[e^{\lambda X}] \le \exp\!\left(\frac{\lambda^2 \sigma^2}{2}\right),
> $$
>
>   称 $X$ 为 $\sigma$-**亚高斯变量**，记作 $X\in\mathrm{SG}(\sigma^2)$。
> 2. 若存在参数 $(\nu, \alpha)$（$\nu,\alpha>0$），使对一切满足 $|\lambda| < 1/\alpha$ 的实数均有
>
> $$
> \mathbb{E}[e^{\lambda X}] \le \exp\!\left(\frac{\lambda^2 \nu^2}{2}\right),
> $$
>
>   称 $X$ 为 $(\nu,\alpha)$-**次指数变量**，记作 $X\in\mathrm{SE}(\nu^2,\alpha)$。

独立亚高斯变量之和的方差代理直接相加：若 $X_i\in\mathrm{SG}(\sigma_i^2)$ 相互独立，则 $\sum_{i=1}^n X_i \in \mathrm{SG}\bigl(\sum_{i=1}^n \sigma_i^2\bigr)$，优化 $\lambda = t/\sum \sigma_i^2$ 即得标准**亚高斯尾界** ${\mathbb{P}}(\sum X_i \ge t) \le \exp\!\bigl(-\frac{t^2}{2\sum \sigma_i^2}\bigr)$。对次指数和，当最优 $\lambda$ 撞上阈值 $1/\alpha$ 时，尾概率由近端的高斯衰减 $e^{-t^2/(2\nu^2)}$ 过渡至远端的纯指数衰减 $e^{-t/(2\alpha)}$。下面的核心定理统一建立有界随机变量的 Hoeffding 与 Bernstein 界。

> [!IMPORTANT] 定理 4.2（Hoeffding 与 Bernstein 集中不等式）
> 设 $X_1,\dots,X_n$ 为相互独立的零均值实随机变量，记 $S_n \coloneqq \sum_{i=1}^n X_i$。
>
> 1. **Hoeffding 不等式**：若 $X_i\in[a_i,b_i]$ 几乎必然成立，则每个 $X_i\in\mathrm{SG}\bigl((b_i-a_i)^2/4\bigr)$，且对任意 $t\ge 0$ 有
>
> $$
> {\mathbb{P}}(S_n \ge t) \le \exp\!\left(-\frac{2t^2}{\sum_{i=1}^n (b_i - a_i)^2}\right). \tag{4.1}
> $$
> 2. **Bernstein 不等式**：若几乎必然满足 $|X_i|\le M$，且总方差 $v \coloneqq \sum_{i=1}^n \mathbb{E}[X_i^2]$，则对任意 $t\ge 0$ 有
>
> $$
> {\mathbb{P}}(S_n \ge t) \le \exp\!\left(-\frac{t^2 / 2}{v + M t / 3}\right). \tag{4.2}
> $$
>
> 两式对 $-S_n$ 同样成立，从而双侧偏差 ${\mathbb{P}}(|S_n|\ge t)$ 至多为右端两倍（其中有界独立和的 Hoeffding 集中界与习题 2.5 直接呼应）。

**证明.** (1) 先证 **Hoeffding 引理**：设 $X\in[a,b]$ 且 $\mathbb{E}[X]=0$，定义累积量生成函数 $\psi(\lambda) \coloneqq \ln \mathbb{E}[e^{\lambda X}]$。显然 $\psi(0)=0$，$\psi'(0)=\mathbb{E}[X]=0$，二阶导数为

$$
\psi''(\lambda)
  = \frac{\mathbb{E}[X^2 e^{\lambda X}]}{\mathbb{E}[e^{\lambda X}]}
    - \left(\frac{\mathbb{E}[X e^{\lambda X}]}{\mathbb{E}[e^{\lambda X}]}\right)^2
  = \operatorname{Var}_{Q_\lambda}(X),
$$

其中 $Q_\lambda$ 是由 $\frac{\mathrm{d} Q_\lambda}{\mathrm{d}{\mathbb{P}}} = \frac{e^{\lambda X}}{\mathbb{E}[e^{\lambda X}]}$ 定义的倾斜概率测度，其支集仍在 $[a,b]$ 内。对支集落于 $[a,b]$ 的任意随机变量 $Y$，记区间中点 $m = \frac{a+b}{2}$，必有 $|Y-m|\le \frac{b-a}{2}$，从而

$$
\operatorname{Var}(Y) \le \mathbb{E}[(Y-m)^2] \le \frac{(b-a)^2}{4}.
$$

因此对一切 $\lambda\in{\mathbb{R}}$ 均有 $\psi''(\lambda)\le \frac{(b-a)^2}{4}$。由 Taylor 展开，存在 $\xi$ 介于 $0$ 与 $\lambda$ 之间使 $\psi(\lambda) = \frac{1}{2}\psi''(\xi)\lambda^2 \le \frac{(b-a)^2}{8}\lambda^2$，即 $X\in\mathrm{SG}\bigl((b-a)^2/4\bigr)$。由独立性得 $\mathbb{E}[e^{\lambda S_n}] \le \exp\!\bigl(\frac{\lambda^2}{8}\sum_{i=1}^n(b_i-a_i)^2\bigr)$，代入 Markov 界并取最优 $\lambda = \frac{4t}{\sum(b_i-a_i)^2}$ 即得 (4.1)。

(2) 对任意 $0 < \lambda < 3/M$，将 $e^{\lambda X_i}$ 幂级数展开并利用 $\mathbb{E}[X_i]=0$、$|X_i|^k \le M^{k-2} X_i^2$（$k\ge 2$）以及初等不等式 $k! \ge 2\cdot 3^{k-2}$（对 $k=2$ 取等，对 $k\ge 3$ 显然成立）：

$$
\begin{aligned}
\mathbb{E}[e^{\lambda X_i}]
  &= 1 + \sum_{k=2}^\infty \frac{\lambda^k \mathbb{E}[X_i^k]}{k!}
   \le 1 + \frac{\lambda^2 \mathbb{E}[X_i^2]}{2}\sum_{k=2}^\infty \left(\frac{\lambda M}{3}\right)^{k-2} \\
  &= 1 + \frac{\lambda^2 \mathbb{E}[X_i^2]}{2(1 - \lambda M/3)}
   \le \exp\!\left(\frac{\lambda^2 \mathbb{E}[X_i^2]}{2(1 - \lambda M/3)}\right),
\end{aligned}
$$

最后一步用到 $1+u\le e^u$。由独立性相乘并应用 Markov 不等式：

$$
{\mathbb{P}}(S_n \ge t)
  \le \exp\!\left(-\lambda t + \frac{v\lambda^2}{2(1 - \lambda M/3)}\right).
$$

取 $\lambda = \frac{t}{v + Mt/3} \in (0, 3/M)$，注意到 $1 - \frac{\lambda M}{3} = \frac{v}{v + Mt/3}$，代入指数精确化简为

$$
-\frac{t^2}{v + Mt/3} + \frac{v t^2}{2(v+Mt/3)^2}\cdot\frac{v+Mt/3}{v}
  = -\frac{t^2 / 2}{v + Mt/3},
$$

即证 (4.2)。 $\blacksquare$

当关注量不再是线性求和、而是独立随机变量的一般非线性函数 $f(X_1,\dots,X_n)$（如经验风险、随机图色数或子模函数）时，Doob 鞅分解将 Hoeffding 引理直接升级为有界差分集中。

> [!IMPORTANT] 命题 4.3（McDiarmid 有界差分不等式）
> 设 $X_1,\dots,X_n$ 相互独立，$f:\mathcal{X}_1\times\cdots\times\mathcal{X}_n\to{\mathbb{R}}$ 满足有界差分条件：改变第 $i$ 个坐标至多使函数值变动 $c_i$，即对一切 $x_1,\dots,x_n, x'_i$ 有
>
> $$
> \bigl|f(x_1,\dots,x_i,\dots,x_n) - f(x_1,\dots,x'_i,\dots,x_n)\bigr| \le c_i.
> $$
>
> 则对任意 $t\ge 0$ 有 ${\mathbb{P}}\bigl(f(X)-\mathbb{E} f(X)\ge t\bigr) \le \exp\!\bigl(-\frac{2t^2}{\sum_{i=1}^n c_i^2}\bigr)$。

**证明.** 令 $\mathcal{F}_i = \sigma(X_1,\dots,X_i)$（$\mathcal{F}_0$ 为平凡代数），构造 Doob 鞅差 $D_i \coloneqq \mathbb{E}[f(X)\mid\mathcal{F}_i] - \mathbb{E}[f(X)\mid\mathcal{F}_{i-1}]$，则 $f(X) - \mathbb{E} f(X) = \sum_{i=1}^n D_i$ 且 $\mathbb{E}[D_i\mid\mathcal{F}_{i-1}]=0$。在给定 $(X_1,\dots,X_{i-1})$ 下，定义

$$
A_i \coloneqq \inf_{x\in\mathcal{X}_i}\mathbb{E}[f(X)\mid\mathcal{F}_{i-1}, X_i=x] - \mathbb{E}[f(X)\mid\mathcal{F}_{i-1}],
$$

相应将 $\inf$ 换为 $\sup$ 得 $B_i$。由独立性与有界差分条件，对任意 $x, x'\in\mathcal{X}_i$ 均有

$$
\mathbb{E}[f(X)\mid\mathcal{F}_{i-1}, X_i=x] - \mathbb{E}[f(X)\mid\mathcal{F}_{i-1}, X_i=x'] \le c_i,
$$

故 $A_i \le D_i \le B_i$ 且 $B_i - A_i \le c_i$。在 $\mathcal{F}_{i-1}$ 上应用条件 Hoeffding 引理得 $\mathbb{E}[e^{\lambda D_i}\mid\mathcal{F}_{i-1}] \le e^{\lambda^2 c_i^2 / 8}$。利用塔性质自 $i=n$ 逐层迭代至 $i=1$，即得 $\mathbb{E}[e^{\lambda(f(X)-\mathbb{E} f(X))}] \le \exp\!\bigl(\frac{\lambda^2}{8}\sum_{i=1}^n c_i^2\bigr)$，优化 $\lambda$ 即证。 $\blacksquare$

从几何视角看，测度集中本质上是等周不等式的等价表述：若集合占据一半概率质量，其微小的度量邻域便几乎覆盖整个空间的概率质量。

> [!IMPORTANT] 定理 4.4（高斯等周不等式与 Talagrand 凸距离不等式）
> 1. **高斯等周与 Lipschitz 集中**：设 $\gamma_n$ 为 ${\mathbb{R}}^n$ 上的标准高斯测度，$\Phi(a) \coloneqq \frac{1}{\sqrt{2\pi}}\int_{-\infty}^a e^{-s^2/2}\,\mathrm{d} s$。对任意 Borel 集 $A\subseteq{\mathbb{R}}^n$，若 $\gamma_n(A)=\Phi(a)$，则对任意 $t\ge 0$，其欧氏 $t$-邻域 $A_t \coloneqq \{x\in{\mathbb{R}}^n : \mathrm{dist}_2(x,A)\le t\}$ 满足
>
> $$
> \gamma_n(A_t) \ge \Phi(a + t),
> $$
>
>   当 $A$ 为**半空间** $\{x\in{\mathbb{R}}^n : \langle u,x\rangle \le a\}$（$\|u\|_2=1$）时取等（对 $t>0$ 且 $0<\gamma_n(A)<1$ 的闭集 $A$，取等当且仅当 $A$ 为此类半空间）。特别地，若 $f:{\mathbb{R}}^n\to{\mathbb{R}}$ 为 $L$-Lipschitz 函数（$|f(x)-f(y)|\le L\|x-y\|_2$），$Z\sim\mathcal{N}(0,I_n)$，记 $M_f$ 为 $f(Z)$ 的中位数，则对一切 $t\ge 0$ 有
>
> $$
> {\mathbb{P}}\bigl(f(Z) - M_f \ge t\bigr) \le \exp\!\left(-\frac{t^2}{2L^2}\right)
> $$
>
>   （将 $M_f$ 换为 $\mathbb{E}[f(Z)]$ 时亦具相同阶的高斯尾，且常数与维数 $n$ 完全无关）。
> 2. **Talagrand 凸距离不等式**：设 $\mu = \bigotimes_{i=1}^n \mu_i$ 为乘积概率测度，$E\subseteq\mathcal{X}^n$ 为可测集。对任意 $x\in\mathcal{X}^n$ 与 $y\in E$，定义失配指示向量 $u(x,y) \coloneqq (\mathbf{1}_{\{x_i\neq y_i\}})_{i=1}^n\in\{0,1\}^n$，定义**Talagrand 凸距离**为原点到失配向量集合凸包的欧氏距离：
>
> $$
> d_T(x, E) \coloneqq \mathrm{dist}_2\Bigl(0,\; \mathrm{conv}\bigl\{u(x,y): y\in E\bigr\}\Bigr)
>     = \sup_{\|\alpha\|_2\le 1}\inf_{y\in E}\sum_{i:x_i\neq y_i}\alpha_i.
> $$
>
>   则对任意 $t\ge 0$ 成立 $\int_{\mathcal{X}^n} \exp\!\bigl(d_T(x,E)^2 / 4\bigr)\,\mathrm{d}\mu(x) \le \frac{1}{\mu(E)}$，从而
>
> $$
> \mu(E)\,{\mathbb{P}}\bigl(d_T(X, E) \ge t\bigr) \le \exp\!\left(-\frac{t^2}{4}\right).
> $$
>
>   由此立得：任意凸的 $L$-Lipschitz 函数 $f:[0,1]^n\to{\mathbb{R}}$ 在独立随机向量 $X\in[0,1]^n$ 上满足无维数依赖的亚高斯集中 ${\mathbb{P}}(|f(X)-M_f|\ge t)\le 4 e^{-t^2/(4L^2)}$。

**高斯等周推导出 Lipschitz 集中的完整论证.** 设 $f:{\mathbb{R}}^n\to{\mathbb{R}}$ 为 $L$-Lipschitz 函数，$M_f$ 为中位数，令集合 $A \coloneqq \{x\in{\mathbb{R}}^n : f(x)\le M_f\}$，则 $\gamma_n(A)\ge \frac{1}{2} = \Phi(0)$。对任意 $t>0$，若 $x\in A_{t/L}$，即存在 $y\in A$ 使 $\|x-y\|_2 \le t/L$，则由 Lipschitz 性必有 $f(x) \le f(y) + L\|x-y\|_2 \le M_f + t$。于是 $\{f(Z) > M_f + t\} \subseteq (A_{t/L})^c$。应用高斯等周不等式并利用标准高斯尾界 $1-\Phi(u) \le e^{-u^2/2}$（$u\ge 0$）：

$$
{\mathbb{P}}\bigl(f(Z) - M_f > t\bigr)
  \le 1 - \gamma_n(A_{t/L})
  \le 1 - \Phi(t/L)
  \le \exp\!\left(-\frac{t^2}{2L^2}\right).
$$

对 $-f$ 重复同样论证即得下尾界。此论证揭示了高维测度集中的几何本质：只依赖空间的等周性质与函数的 Lipschitz 模，与维数 $n$ 完全无关。 $\blacksquare$

#### 例 4.5（反例一：重尾分布无亚指数尾）

设 Pareto 变量 $X\ge 1$ 满足尾概率 ${\mathbb{P}}(X > t) = t^{-\alpha}$（$\alpha > 2$），则均值 $\mu = \frac{\alpha}{\alpha-1}$ 与方差均有限；但对任意 $\lambda > 0$，由于 $e^{\lambda x} x^{-\alpha-1} \to +\infty$（$x\to\infty$），矩母函数 $\mathbb{E}[e^{\lambda(X-\mu)}] \equiv +\infty$。此时指数矩法完全失效，独立和 $\sum_{i=1}^n(X_i-\mu)$ 的远尾仅按多项式阶 $n t^{-\alpha}$ 衰减而非指数衰减，单个极端样本即可主导整批样本均值。

#### 例 4.6（反例二：高维立方体体积集中于边界薄壳而非内切球或顶点）

考察 $d$ 维立方体 $Q_d = [-1,1]^d$ 与其内切单位球 $B_2^d$。由体积比公式与 Stirling 近似，

$$
\frac{\mathrm{Vol}(B_2^d)}{\mathrm{Vol}(Q_d)}
  = \frac{\pi^{d/2}}{2^d\,\Gamma(d/2 + 1)}
  \sim \frac{1}{\sqrt{\pi d}}\left(\frac{\pi e}{2 d}\right)^{d/2} \xrightarrow{d\to\infty} 0
$$

呈超指数衰减，当 $d=10$ 时已不足 $0.25\%$。同时，若 $U\sim\mathrm{Unif}(Q_d)$，则 $\mathbb{E}[\|U\|_2^2] = d/3$，由 Hoeffding 界知 $\|U\|_2^2 = \sum_{i=1}^d U_i^2$ 高度集中于 $d/3 \pm O(\sqrt{d})$，故典型点的欧氏半径约为 $\sqrt{d/3}\gg 1$，远远落在内切单位球之外，且高概率满足 $\max_{1\le i\le d}|U_i| \ge 1 - \frac{\ln d}{d}$，即紧贴某个 $(d-1)$ 维边界超面。然而须纠正一个常见几何误区：高维立方体的体积并非集中于顶点附近。由于每个坐标满足 $1 - |U_i| \stackrel{d}{=} |U_i| \sim \mathrm{Unif}(0,1)$，随机点 $U$ 到最近顶点 $\{\pm 1\}^d$ 的欧氏距离 $\bigl(\sum_{i=1}^d(1-|U_i|)^2\bigr)^{1/2}$ 与 $\|U\|_2$ 精确同分布，同样集中在 $\sqrt{d/3}\to\infty$——典型点距所有顶点都与距原点同样遥远，全部体积实则高度集中于半径约 $\sqrt{d/3}$ 且紧邻边界超面的极薄表面壳层之中。

## 4.2 矩阵 Bernstein、Johnson–Lindenstrauss 引理与 Count-Sketch

当随机加项从标量升维为互不对易的 $d\times d$ 随机对称矩阵时，核心障碍在于非对易性破坏了指数分解：$e^{A+B} \neq e^A e^B$，标量指数矩法的独立乘积步骤直接中断。突破口来自矩阵分析中的 Lieb 凹性定理。

> [!IMPORTANT] 引理 4.7（Lieb 凹性定理与矩阵累积量次可加性）
> 对任意固定 $d\times d$ 实对称矩阵 $H$，映射 $A \mapsto \operatorname{Tr}\exp(H + \ln A)$ 在对称正定矩阵锥 $\mathbb{S}_{++}^d$ 上是凹函数。由此，对任意有限个相互独立且 $\mathbb{E}\operatorname{Tr} e^{X_k}<\infty$ 的 $d\times d$ 随机对称矩阵 $X_1,\dots,X_n$，成立矩阵累积量主界：
>
> $$
> \mathbb{E}\operatorname{Tr}\exp\!\left(\sum_{k=1}^n X_k\right)
>   \le \operatorname{Tr}\exp\!\left(\sum_{k=1}^n \ln \mathbb{E}\bigl[e^{X_k}\bigr]\right). \tag{4.3}
> $$

**证明.** 承认 Lieb 凹性，对 $n$ 逐次取条件期望与 Jensen 不等式即可推出 (4.3)。令 $H_{n-1} \coloneqq \sum_{k=1}^{n-1} X_k$，在给定 $(X_1,\dots,X_{n-1})$ 下，因 $X_n$ 独立于 $H_{n-1}$ 且 $A_n \coloneqq e^{X_n}\succ 0$，应用 Lieb 凹性与 Jensen 不等式得

$$
\mathbb{E}_{X_n}\!\left[\operatorname{Tr}\exp(H_{n-1} + X_n)\right]
  = \mathbb{E}_{X_n}\!\left[\operatorname{Tr}\exp(H_{n-1} + \ln A_n)\right]
  \le \operatorname{Tr}\exp\!\left(H_{n-1} + \ln \mathbb{E}[e^{X_n}]\right).
$$

现令确定性矩阵 $C_n \coloneqq \ln\mathbb{E}[e^{X_n}]$，将 $H_{n-1}+C_n$ 拆为 $H_{n-2}+C_n + X_{n-1}$ 并对 $X_{n-1}$ 重复上述步骤；自 $k=n$ 逆向归纳至 $k=1$，即得 (4.3)。 $\blacksquare$

有了主界 (4.3)，标量 Bernstein 的整套代数论证几乎可直接推广至矩阵算子范数空间（矩阵对数 $\ln$ 的算子单调性保证 $0\prec A\preceq B \implies \ln A\preceq \ln B$，而特征值的单调性保证 $\operatorname{Tr}\exp$ 保序）。

> [!IMPORTANT] 定理 4.8（矩阵 Bernstein 不等式）
> 设 $X_1,\dots,X_n\in{\mathbb{R}}^{d\times d}$ 为相互独立的零均值对称随机矩阵，满足一致**算子范数**界 $\|X_k\|_{\mathrm{op}}\le L$，定义矩阵方差统计量
>
> $$
> v \coloneqq \left\|\sum_{k=1}^n \mathbb{E}[X_k^2]\right\|_{\mathrm{op}}.
> $$
>
> 则对一切 $t\ge 0$ 成立
>
> $$
> {\mathbb{P}}\!\left(\left\|\sum_{k=1}^n X_k\right\|_{\mathrm{op}} \ge t\right)
>   \le 2d\,\exp\!\left(-\frac{t^2 / 2}{v + L t / 3}\right). \tag{4.4}
> $$
>
> （对 $d_1\times d_2$ 矩形矩阵，经 Hermitian 扩张 $\bigl(\begin{smallmatrix} 0 & X_k \\ X_k^T & 0 \end{smallmatrix}\bigr)$ 可得相同形式，前置因子换为 $d_1+d_2$，方差换为 $\max\bigl(\|\sum\mathbb{E}[X_k X_k^T]\|_{\mathrm{op}},\|\sum\mathbb{E}[X_k^T X_k]\|_{\mathrm{op}}\bigr)$。）

**证明.** 先控制最大特征值 $\lambda_{\max}(Z)$（$Z\coloneqq\sum_{k=1}^n X_k$）。对任意 $\theta > 0$，因 $e^{\theta Z}\succ 0$，有 $\mathbf{1}_{\{\lambda_{\max}(Z)\ge t\}} e^{\theta t} \le e^{\theta \lambda_{\max}(Z)} \le \operatorname{Tr}(e^{\theta Z})$。取期望并套用引理 4.7：

$$
{\mathbb{P}}\bigl(\lambda_{\max}(Z)\ge t\bigr)
  \le e^{-\theta t}\,\mathbb{E}\operatorname{Tr}\exp(\theta Z)
  \le e^{-\theta t}\,\operatorname{Tr}\exp\!\left(\sum_{k=1}^n \ln\mathbb{E}[e^{\theta X_k}]\right).
$$

在标量区间 $[-L, L]$ 上，对任意 $0 < \theta < 3/L$，由 $k!\ge 2\cdot 3^{k-2}$ 仍有确定性不等式 $e^{\theta x} \le 1 + \theta x + \frac{\theta^2 x^2}{2(1-\theta L/3)}$。由于 $X_k$ 对称且特征值全落于 $[-L,L]$，谱函数演算将该不等式提升为 Loewner 半正定序，取期望（利用 $\mathbb{E}[X_k]=0$ 与 $I + A \preceq e^A$）得

$$
\mathbb{E}[e^{\theta X_k}]
  \preceq I + \frac{\theta^2}{2(1 - \theta L/3)}\,\mathbb{E}[X_k^2]
  \preceq \exp\!\left(\frac{\theta^2}{2(1 - \theta L/3)}\,\mathbb{E}[X_k^2]\right).
$$

利用矩阵对数的算子单调性与 $\operatorname{Tr}\exp$ 的保序性，得

$$
\begin{aligned}
\operatorname{Tr}\exp\!\left(\sum_{k=1}^n \ln\mathbb{E}[e^{\theta X_k}]\right)
  &\le \operatorname{Tr}\exp\!\left(\frac{\theta^2}{2(1 - \theta L/3)}\sum_{k=1}^n \mathbb{E}[X_k^2]\right) \\
  &\le d\,\exp\!\left(\frac{\theta^2 v}{2(1 - \theta L/3)}\right).
\end{aligned}
$$

取 $\theta = \frac{t}{v + Lt/3} \in (0, 3/L)$ 即得 ${\mathbb{P}}(\lambda_{\max}(Z)\ge t) \le d\exp\!\bigl(-\frac{t^2/2}{v+Lt/3}\bigr)$。对 $-Z$ 重复同法并取并界即证 (4.4)。 $\blacksquare$

对比定理 4.2 与 (4.4) 可见，从标量到矩阵的全部代价仅浓缩为前置维数因子 $d$（固定置信度下的偏差尺度为 $\sqrt{v\ln(2d)}+L\ln(2d)$）以及将标量方差换为矩阵平方和的算子范数 $v$。表 4.1 汇总了本章五类核心集中不等式的适用前提与衰减标度。




**表 4.1：五类核心集中不等式的适用假设、关键参数与尾概率标度对比**


| 不等式 | 核心前提 | 上尾界标度（偏差 $t>0$） |
| --- | --- | --- |
| Hoeffding | 独立有界 $X_i\in[a_i,b_i]$ | $\exp\bigl(-2t^2/\sum(b_i-a_i)^2\bigr)$ |
| Bernstein | 独立 $\|X_i\|\le M$，方差和 $v$ | $\exp\bigl(-t^2/(2v+2Mt/3)\bigr)$ |
| McDiarmid | 独立坐标，有界差分 $c_i$ | $\exp\bigl(-2t^2/\sum c_i^2\bigr)$ |
| 高斯等周 | $Z\sim\mathcal{N}(0,I_n)$，$L$-Lipschitz | $\exp\bigl(-t^2/(2L^2)\bigr)$（无维数依赖） |
| 矩阵 Bernstein | 独立对称阵 $\\|X_k\\|_{\mathrm{op}}\le L$ | $2d\exp\bigl(-t^2/(2v+2Lt/3)\bigr)$ |

随机矩阵的另一重要性质是近似保距降维：将任意 $N$ 个高维点线性投影到 $O(\varepsilon^{-2}\ln N)$ 维的随机子空间，可以高概率同时保持所有 $\binom{N}{2}$ 对欧氏距离，且投影维数与原始环境维数 $d$ 无关。

> [!IMPORTANT] 定理 4.9（Johnson–Lindenstrauss 随机投影引理）
> 设 $x_1,\dots,x_N\in{\mathbb{R}}^d$ 为任意 $N\ge 2$ 个固定点，$0<\varepsilon,\delta<1$。令随机矩阵 $G\in{\mathbb{R}}^{k\times d}$ 的元素独立同分布于 $\mathcal{N}(0, 1/k)$。若目标维数满足
>
> $$
> k \ge \frac{8}{\varepsilon^2}\ln\frac{N^2}{\delta},
> $$
>
> 则以至少 $1-\delta$ 的概率，所有点对 $(x_i,x_j)$ 同时满足双侧保距条件：
>
> $$
> (1 - \varepsilon)\|x_i - x_j\|_2^2
>   \le \|G x_i - G x_j\|_2^2
>   \le (1 + \varepsilon)\|x_i - x_j\|_2^2. \tag{4.5}
> $$

**证明.** 对任意非零向量 $u\in{\mathbb{R}}^d$，记随机变量 $Y \coloneqq k\frac{\|Gu\|_2^2}{\|u\|_2^2}$。因为 $Gu$ 的第 $r$ 个分量 $\langle g_r, u\rangle$（$g_r\sim\mathcal{N}(0, \frac{1}{k}I_d)$）服从 $\mathcal{N}(0, \|u\|_2^2/k)$ 且各行独立，故 $Y = \sum_{r=1}^k Z_r^2 \sim \chi_k^2$（$Z_r\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,1)$）。对任意 $\lambda < \frac{1}{2}$，直接计算高斯积分得精确矩母函数

$$
\mathbb{E}[e^{\lambda Z_1^2}]
  = \frac{1}{\sqrt{2\pi}}\int_{-\infty}^{\infty} e^{-(1-2\lambda)z^2/2}\,\mathrm{d} z
  = (1 - 2\lambda)^{-1/2},
$$

从而 $\mathbb{E}[e^{\lambda Y}] = (1 - 2\lambda)^{-k/2}$。

对上尾 ${\mathbb{P}}(Y \ge (1+\varepsilon)k)$，应用 Chernoff 界并取最优 $\lambda = \frac{\varepsilon}{2(1+\varepsilon)}\in(0,\frac{1}{2})$：

$$
{\mathbb{P}}\bigl(Y \ge (1+\varepsilon)k\bigr)
  \le e^{-\lambda(1+\varepsilon)k}(1-2\lambda)^{-k/2}
  = \exp\!\left(-\frac{k}{2}\bigl(\varepsilon - \ln(1+\varepsilon)\bigr)\right).
$$

因 $\varepsilon\in(0,1)$，积分估计给出 $\varepsilon - \ln(1+\varepsilon) = \int_0^\varepsilon \frac{s}{1+s}\,\mathrm{d} s \ge \int_0^\varepsilon \frac{s}{2}\,\mathrm{d} s = \frac{\varepsilon^2}{4}$，故上尾至多为 $e^{-k\varepsilon^2/8}$。

对下尾 ${\mathbb{P}}(Y \le (1-\varepsilon)k)$，对 $Y$ 使用负参数 Chernoff 界，取 $\lambda = -\frac{\varepsilon}{2(1-\varepsilon)} < 0$：

$$
{\mathbb{P}}\bigl(Y \le (1-\varepsilon)k\bigr)
  \le \exp\!\left(-\frac{k}{2}\bigl(-\varepsilon - \ln(1-\varepsilon)\bigr)\right).
$$

同理 $-\varepsilon - \ln(1-\varepsilon) = \int_0^\varepsilon \frac{s}{1-s}\,\mathrm{d} s \ge \int_0^\varepsilon s\,\mathrm{d} s = \frac{\varepsilon^2}{2} > \frac{\varepsilon^2}{4}$，故下尾亦至多为 $e^{-k\varepsilon^2/8}$。合并双侧得单个向量的失真概率不超过 $2e^{-k\varepsilon^2/8}$。最后对全部 $\binom{N}{2} = \frac{N(N-1)}{2} < \frac{N^2}{2}$ 个差向量 $u = x_i - x_j$ 应用**并界**（union bound），总失败概率严格小于

$$
\frac{N^2}{2}\cdot 2 e^{-k\varepsilon^2/8} = N^2 e^{-k\varepsilon^2/8} \le \delta,
$$

当且仅当 $k \ge \frac{8}{\varepsilon^2}\ln(N^2/\delta)$ 时成立。 $\blacksquare$

稠密高斯投影 $Gx$ 需 $O(kd)$ 次乘法；在流式大数据与稀疏特征场景下，**Count-Sketch** 以每列仅一个非零元的超稀疏随机矩阵实现 $O(\mathrm{nnz}(x))$ 线性时间压缩。

> [!IMPORTANT] 命题 4.10（Count-Sketch 的无偏性与碰撞方差界）
> 设随机哈希 $h:\{1,\dots,d\}\to\{1,\dots,b\}$ 两两独立且均匀分布，随机符号 $s_1,\dots,s_d\in\{-1,+1\}$ 两两独立（且独立于 $h$）、满足 $\mathbb{E}[s_j]=0$。定义稀疏草图矩阵 $S\in{\mathbb{R}}^{b\times d}$ 为 $S_{h(j), j} = s_j$（其余元为 $0$），向量 $x\in{\mathbb{R}}^d$ 的草图为 $y = Sx\in{\mathbb{R}}^b$。则：
>
> 1. **单坐标查询**：估计量 $\widehat{x}_i \coloneqq s_i y_{h(i)}$ 严格无偏（$\mathbb{E}[\widehat{x}_i]=x_i$），且方差为
>
> $$
> \operatorname{Var}(\widehat{x}_i) = \frac{1}{b}\sum_{j\neq i} x_j^2.
> $$
> 2. **内积保真**：对任意 $x,z\in{\mathbb{R}}^d$，$\mathbb{E}[\langle Sx, Sz\rangle] = \langle x,z\rangle$，且当哈希与符号满足四重独立时，
>
> $$
> \operatorname{Var}\bigl(\langle Sx, Sz\rangle\bigr)
>     \le \frac{1}{b}\bigl(\|x\|_2^2\|z\|_2^2 + \langle x,z\rangle^2\bigr)
>     \le \frac{2}{b}\|x\|_2^2\|z\|_2^2.
> $$

**证明.** (1) 展开得 $\widehat{x}_i = s_i \sum_{j=1}^d \mathbf{1}_{\{h(j)=h(i)\}} s_j x_j = x_i + \sum_{j\neq i} \mathbf{1}_{\{h(j)=h(i)\}} s_i s_j x_j$。因为 $s_i,s_j$ 独立于 $h$ 且 $i\neq j$ 时 $\mathbb{E}[s_i s_j] = \mathbb{E}[s_i]\mathbb{E}[s_j]=0$，故无偏。求平方期望时，交叉项含 $s_j s_k$（$j\neq k$）期望全为零，仅余对角碰撞项：

$$
\operatorname{Var}(\widehat{x}_i)
  = \sum_{j\neq i} {\mathbb{P}}\bigl(h(j)=h(i)\bigr)\,x_j^2
  = \frac{1}{b}\sum_{j\neq i} x_j^2.
$$

(2) 同理 $\langle Sx, Sz\rangle - \langle x,z\rangle = \sum_{j\neq k} \mathbf{1}_{\{h(j)=h(k)\}} s_j s_k x_j z_k$。四重独立下，平方展开中唯有配对 $\{j',k'\}=\{j,k\}$ 非零，贡献 $\frac{1}{b}\sum_{j\neq k}(x_j^2 z_k^2 + x_j z_j x_k z_k) \le \frac{1}{b}(\|x\|_2^2\|z\|_2^2 + \langle x,z\rangle^2)$，由 Cauchy–Schwarz 不等式即证。 $\blacksquare$

## 4.3 随机矩阵谱极限、边缘相变与自由概率

当随机矩阵维数 $d\to\infty$ 时，其全体特征值作为一个整体呈现确定性的极限分布规律，称为随机矩阵谱的普适性。

### 4.3.1 Wigner 半圆律与 Marchenko–Pastur 律的 Stieltjes 证明

> [!NOTE] 定义 4.11（经验谱分布与 Wigner 随机矩阵）
> 设 $A\in{\mathbb{R}}^{d\times d}$ 为实对称矩阵，特征值为 $\lambda_1(A)\ge\cdots\ge\lambda_d(A)$。定义其**经验谱分布**（ESD）与第 $p$ 阶归一化谱矩为
>
> $$
> \mu_A \coloneqq \frac{1}{d}\sum_{j=1}^d \delta_{\lambda_j(A)},
>   \qquad
>   m_p(A) \coloneqq \int_{\mathbb{R}} x^p\,\mathrm{d}\mu_A(x) = \frac{1}{d}\operatorname{Tr}(A^p).
> $$
>
> 若实对称矩阵 $W_d = (W_{ij})$ 的上三角元素 $\{W_{ij}: 1\le i\le j\le d\}$ 相互独立、均值为 $0$、非对角方差为 $1$（对角方差一致有界），称 $H_d \coloneqq \frac{1}{\sqrt{d}} W_d$ 为归一化 **Wigner 随机矩阵**。

> [!IMPORTANT] 定理 4.12（Wigner 半圆律（矩法与 Catalan 非交叉配对证明））
> 设归一化 Wigner 矩阵 $H_d = W_d/\sqrt{d}$ 的各阶矩一致有界（$\sup_{i,j,d}\mathbb{E}[|W_{ij}|^p]\le M_p<\infty$）。则对任意非负整数 $p$，期望谱矩收敛至 Catalan 序列：
>
> $$
> \lim_{d\to\infty}\frac{1}{d}\mathbb{E}\operatorname{Tr}(H_d^p)
>   = \begin{cases}
>       0, & p \text{ 为奇数}, \\[3pt]
>       C_k \coloneqq \dfrac{1}{k+1}\dbinom{2k}{k}, & p = 2k \text{ 为偶数}.
>     \end{cases} \tag{4.6}
> $$
>
> 由此期望经验谱分布 $\mathbb{E}\mu_{H_d}$ 弱收敛至支集在 $[-2,2]$ 上的 **Wigner 半圆律**：
>
> $$
> \rho_{\mathrm{sc}}(x) = \frac{1}{2\pi}\sqrt{4 - x^2}\,\mathbf{1}_{[-2,2]}(x).
> $$

**证明.** 将归一化 $p$ 阶迹展开为允许自环的完全图上全部长度为 $p$ 的有向闭路 $\mathbf{i}=(i_1,i_2,\dots,i_p,i_{p+1}=i_1)$ 的和：

$$
\frac{1}{d}\mathbb{E}\operatorname{Tr}(H_d^p)
  = d^{-1 - p/2} \sum_{i_1,\dots,i_p=1}^d \mathbb{E}\bigl[W_{i_1 i_2} W_{i_2 i_3}\cdots W_{i_p i_1}\bigr].
$$

对每条闭路 $\mathbf{i}$，记其经过的不同顶点集合为 $V(\mathbf{i})$（基数 $v$），经过的不同无向边集合为 $E(\mathbf{i})$（基数 $e$），构成的连通子图为 $G(\mathbf{i})=(V(\mathbf{i}),E(\mathbf{i}))$。

1. **孤边消去与顶点上界**：若某条无向边在闭路中仅被遍历 $1$ 次，由上三角元素独立性与零均值，该项期望恒为 $0$。故所有非零贡献的闭路必使每条边至少经过 $2$ 次，从而 $e \le \lfloor p/2\rfloor$。又因为 $G(\mathbf{i})$ 是连通图，必满足 $v \le e + 1 \le \lfloor p/2\rfloor + 1$。
2. **奇数阶与退化偶数阶归零**：同构类相同的闭路总数随 $d$ 增长阶恰为 $d(d-1)\cdots(d-v+1) = d^v(1+O(d^{-1}))$，且每项期望一致有界于 $M_p$。当 $p$ 为奇数时，$v \le \frac{p+1}{2} < 1 + \frac{p}{2}$，故每类贡献均为 $O(d^{-1/2})\to 0$。当 $p=2k$ 为偶数时，若 $v\le k$ 则贡献为 $O(d^{-1})\to 0$。
3. **双遍历树与 Catalan 计数**：唯一在 $d\to\infty$ 下存活的主项满足 $v = k+1$ 且 $e = k$。含 $k+1$ 个顶点与 $k$ 条边的连通图必为**树**，且长度 $2k$ 的闭路必须恰将树的每条边正反各走一次（恰有 $k$ 次“离开树根的发现步”与 $k$ 次“回溯步”，且任一前缀中发现步不少于回溯步）。这与长度为 $2k$ 的 Dyck 路径（等价于 $2k$ 个点的非交叉配对，卷九第 1 章）一一对应，总数恰为第 $k$ 个 Catalan 数 $C_k = \frac{1}{k+1}\binom{2k}{k}$。每棵有根平面树对应 $d(d-1)\cdots(d-k)=d^{k+1}(1+o(1))$ 种顶点标号，且每条非对角树边恰出现两次贡献因子 $\mathbb{E}[W_{ab}^2]=1$，故主项极限精确为 $C_k$。
4. **半圆密度验证**：令 $x = 2\cos\theta$，直接积分即得半圆律的偶阶矩

$$
\frac{1}{2\pi}\int_{-2}^2 x^{2k}\sqrt{4-x^2}\,\mathrm{d} x
    = \frac{2^{2k+2}}{\pi}\int_0^{\pi/2} \cos^{2k}\theta\sin^2\theta\,\mathrm{d}\theta
    = C_k,
$$

  奇阶矩因奇偶性为 $0$。因 $\rho_{\mathrm{sc}}$ 支集紧致于 $[-2,2]$，其由全体矩唯一决定，故矩收敛推出弱收敛。 $\blacksquare$

#### 例 4.13（四步闭路核算半圆律第四矩与 Catalan 数 $C_2=2$）

对归一化 Wigner 阵 $H_d = W_d/\sqrt{d}$，展开 $m_4 = \frac{1}{d^3}\sum_{i,j,k,l}\mathbb{E}[W_{ij}W_{jk}W_{kl}W_{li}]$。孤边必消去，故闭路 $i\to j\to k\to l\to i$ 至多含 $2$ 条不同无向边与 $3$ 个不同顶点。仅访问 $1$ 或 $2$ 个顶点的项总数仅 $O(d^2)$，除以 $d^3$ 后归零；访问 $3$ 个不同顶点时，两条树边各走两趟，唯有两类非交叉回返方式：$i=k$（$i\to j\to i\to l\to i$）或 $j=l$（$i\to j\to k\to j\to i$），每类各有 $d(d-1)(d-2)$ 种标号且每项期望恰为 $1$，故 $m_4 \to 2 = C_2$。

相比展开高阶矩，分析随机矩阵特征值极限更具威力的解析工具是**Stieltjes 变换**（Stieltjes transform），它将概率测度的弱收敛转化为上半复平面全纯函数的逐点收敛。

> [!NOTE] 定义 4.14（Stieltjes 变换与反演公式）
> 设 $\mu$ 为 ${\mathbb{R}}$ 上的 Borel 概率测度，记上半复平面 ${\mathbb{C}}^+ \coloneqq \{z\in{\mathbb{C}} : \operatorname{Im} z > 0\}$。定义 $\mu$ 的**Stieltjes 变换**为全纯函数
>
> $$
> m_\mu(z) \coloneqq \int_{\mathbb{R}} \frac{1}{x - z}\,\mathrm{d}\mu(x), \qquad z\in{\mathbb{C}}^+. \tag{4.7}
> $$
>
> 对实对称阵 $A\in{\mathbb{R}}^{d\times d}$，记预解阵（resolvent）$R_A(z) \coloneqq (A - z I_d)^{-1}$，则经验谱分布 $\mu_A$ 的 Stieltjes 变换恰为归一化迹 $m_{\mu_A}(z) = \frac{1}{d}\operatorname{Tr} R_A(z)$。测度 $\mu$ 可由 **Stieltjes 反演公式**唯一恢复：对 $\mu$ 的任意连续点 $a < b$，
>
> $$
> \mu\bigl((a,b)\bigr) = \lim_{\eta\downarrow 0}\frac{1}{\pi}\int_a^b \operatorname{Im} m_\mu(x + \mathrm{i}\eta)\,\mathrm{d} x,
> $$
>
> 特别地，若极限 $\rho(x) \coloneqq \frac{1}{\pi}\lim_{\eta\downarrow 0}\operatorname{Im} m_\mu(x+\mathrm{i}\eta)$ 存在且连续，则 $\rho$ 即为 $\mu$ 的概率密度；而原子质量 $\mu(\{x_0\})=-\lim_{\eta\downarrow 0}\mathrm{i}\eta\,m_\mu(x_0+\mathrm{i}\eta)$，若 $x_0$ 为孤立简单极点，该质量即留数的相反数。

借助预解阵的留一法秩一更新与二次型集中，我们直接导出样本协方差矩阵的 Marchenko–Pastur 定律。

> [!IMPORTANT] 定理 4.15（样本协方差的 Marchenko–Pastur 律）
> 设 $X\in{\mathbb{R}}^{d\times n}$ 的元素独立同分布、均值 $0$、方差 $1$ 且四阶矩有限。当 $d,n\to\infty$ 且纵横比 $d/n \to c\in(0,\infty)$ 时，样本协方差 $S_n \coloneqq \frac{1}{n} X X^T$ 的经验谱分布几乎必然弱收敛至 **Marchenko–Pastur 分布**
>
> $$
> \mu_{\mathrm{MP},c}(\mathrm{d} x)
>   = \max\!\left(0,\, 1 - \frac{1}{c}\right)\delta_0(\mathrm{d} x)
>     + \frac{\sqrt{(\lambda_+ - x)(x - \lambda_-)}}{2\pi c x}\,
>       \mathbf{1}_{[\lambda_-,\lambda_+]}(x)\,\mathrm{d} x, \tag{4.8}
> $$
>
> 其中连续谱支集端点为 $\lambda_\pm \coloneqq (1 \pm \sqrt{c})^2$。其前两阶矩精确为 $m_1 = 1$ 与 $m_2 = 1 + c$。当 $c>1$（高维小样本 $d>n$）时，矩阵秩至多为 $n$，恰有比例 $1-1/c$ 的特征值堆积在零点。

**Stieltjes 变换证明概要.** 将 $X=[x_1,\dots,x_n]$ 按列分解，则 $S_n = \frac{1}{n}\sum_{k=1}^n x_k x_k^T$。对固定 $z\in{\mathbb{C}}^+$，记预解阵 $R(z) \coloneqq (S_n - z I_d)^{-1}$ 与经验 Stieltjes 变换 $m_n(z) \coloneqq \frac{1}{d}\operatorname{Tr} R(z)$。由预解恒等式 $S_n R(z) = I_d + z R(z)$ 两端取归一化迹，得

$$
1 + z m_n(z) = \frac{1}{d}\sum_{k=1}^n \frac{1}{n} x_k^T R(z) x_k. \tag{4.9}
$$

对每个 $k=1,\dots,n$，定义删去第 $k$ 列的留一样本协方差 $S_n^{(k)} \coloneqq S_n - \frac{1}{n}x_k x_k^T$ 及相应预解阵 $R^{(k)}(z) \coloneqq (S_n^{(k)} - z I_d)^{-1}$。应用 Sherman–Morrison 秩一求逆公式得精确恒等式

$$
\begin{aligned}
R(z) x_k &= \frac{R^{(k)}(z) x_k}{1 + \frac{1}{n} x_k^T R^{(k)}(z) x_k}, \\
  \frac{1}{n} x_k^T R(z) x_k &= \frac{\frac{1}{n} x_k^T R^{(k)}(z) x_k}{1 + \frac{1}{n} x_k^T R^{(k)}(z) x_k}.
\end{aligned}
$$

因为 $x_k$ 与 $R^{(k)}(z)$ 相互独立、$\mathbb{E}[x_k x_k^T]=I_d$ 且 $\|R^{(k)}(z)\|_{\mathrm{op}}\le (\operatorname{Im} z)^{-1}$，由独立二次型集中（四阶矩有限时经截断与方差估计）有

$$
\frac{1}{n} x_k^T R^{(k)}(z) x_k
  = \frac{1}{n}\operatorname{Tr} R^{(k)}(z) + o_{{\mathbb{P}}}(1).
$$

记 $c_n=d/n$、$q_k=x_k^TR^{(k)}(z)x_k/n$。由秩一交错界 $|\operatorname{Tr} R(z)-\operatorname{Tr} R^{(k)}(z)|\le\pi/\operatorname{Im}z$ 和上述二次型的条件方差界 $O_z(1/n)$，得 $\mathbb{E}|q_k-c_n m_n(z)|=O_z(n^{-1/2})$，对 $k$ 一致。更换一列至多改变 $m_n(z)$ 达 $2\pi/(d\operatorname{Im}z)$，故对实虚部分别应用 McDiarmid 不等式与 Borel–Cantelli 引理，得 $m_n(z)-\mathbb{E} m_n(z)\to0$ 几乎必然且在 $L^1$ 中成立。

先令 $z=\mathrm{i}y$，$y>0$，此时 $q_k$ 与 $m_n(z)$ 的实部均非负，映射 $q\mapsto q/(1+q)$ 在该半平面上为 $1$-Lipschitz。故对 (4.9) 取期望，可用 $c_n\mathbb{E} m_n(z)$ 替换各 $q_k$，总误差为 $o(1)$。期望谱测度的一阶矩为 $1$，因而紧。任取弱收敛子列，其极限的 Stieltjes 变换 $m(z)$ 满足下式，且由解析延拓对整个 ${\mathbb{C}}^+$ 成立：

$$
1 + z m(z) = \frac{m(z)}{1 + c\, m(z)}
  \iff
  c z\, m(z)^2 + (z + c - 1)m(z) + 1 = 0. \tag{4.10}
$$

在 ${\mathbb{C}}^+$ 上选取满足 $\operatorname{Im} m(z) > 0$ 且 $m(z)\sim -1/z$（$|z|\to\infty$）的唯一全纯分支，解二次方程 (4.10) 得

$$
m_{\mathrm{MP},c}(z)
  = \frac{1 - c - z + \sqrt{(z - \lambda_-)(z - \lambda_+)}}{2 c z}.
$$

当 $z = x + \mathrm{i}\eta$（$\eta\downarrow 0$）落于开区间 $(\lambda_-, \lambda_+)$ 内时，根号解析延拓为 $+\mathrm{i}\sqrt{(\lambda_+ - x)(x - \lambda_-)}$，由 Stieltjes 反演公式 $\frac{1}{\pi}\operatorname{Im} m_{\mathrm{MP},c}(x+\mathrm{i}0^+)$ 立刻得到 (4.8) 中的连续谱密度；而在原点 $z\to 0$ 处，当 $c>1$ 时分子趋于 $2(1-c)$ 产生极点 $-(1-1/c)/z$，对应零点原子质量 $1-1/c$，当 $c\le 1$ 时分子趋零无极点。分支唯一性保证全部期望谱测度弱收敛。结合前述集中估计，在上半平面可数稠密集上同时取极限，由 Stieltjes 连续性定理得经验谱测度几乎必然弱收敛。对 (4.10) 按 $z^{-1}$ 展开 $m(z) = -z^{-1} - m_1 z^{-2} - m_2 z^{-3} - \cdots$ 即得 $m_1=1$ 与 $m_2=1+c$。 $\blacksquare$

### 4.3.2 尖峰协方差 BBP 相变与 Tracy–Widom 边缘普适性

经验谱分布的弱收敛只刻画“主体特征值”的宏观分布。在实际高维主成分分析（PCA）中，真实协方差矩阵往往是各向同性噪声叠加低秩信号（称为**尖峰协方差模型**，spiked covariance model）。此时单个极大特征值与对应特征向量会在临界信噪比处发生尖锐相变。

> [!IMPORTANT] 定理 4.16（Baik–Ben Arous–Péché（BBP）尖峰协方差相变）
> 设 $X = \Sigma^{1/2} Z \in {\mathbb{R}}^{d\times n}$，其中 $Z$ 的元素独立同分布、均值 $0$、方差 $1$ 且四阶矩有限，真实协方差为带秩一尖峰的 $\Sigma = I_d + \theta v v^T$（$\|v\|_2 = 1$，$\theta > 0$，总体最大特征值为 $\ell_1 = 1 + \theta$）。记样本协方差 $S_n \coloneqq \frac{1}{n} X X^T$，其最大特征值与对应单位特征向量为 $(\lambda_1(S_n), \widehat{v}_1)$。当 $d,n\to\infty$ 且纵横比 $d/n \to c\in(0,\infty)$ 时，以临界值 $\theta_c \coloneqq \sqrt{c}$（对应 $\ell_1 = 1 + \sqrt{c}$）为界，呈现如下二相结构：
>
> 1. **亚临界相（$0 < \theta \le \sqrt{c}$）**：尖峰被高维噪声淹没，最大样本特征值紧贴 MP 谱右端，且样本主成分与真实信号渐近正交：
>
> $$
> \lambda_1(S_n) \xrightarrow{\text{a.s.}} \lambda_+ = (1 + \sqrt{c})^2,
>     \qquad
>     \bigl|\langle \widehat{v}_1, v\rangle\bigr|^2 \xrightarrow{\text{a.s.}} 0.
> $$
> 2. **超临界相（$\theta > \sqrt{c}$）**：最大样本特征值脱离连续谱主体并跃迁至严格大于 $\lambda_+$ 的离群位置，且样本主成分与真实尖峰方向保持非零对齐度：
>
> $$
> \begin{aligned}
>     \lambda_1(S_n) &\xrightarrow{\text{a.s.}} \lambda_{\mathrm{BBP}}(\theta)
>       \coloneqq (1 + \theta)\!\left(1 + \frac{c}{\theta}\right), \\
>     \bigl|\langle \widehat{v}_1, v\rangle\bigr|^2 &\xrightarrow{\text{a.s.}} \frac{1 - c/\theta^2}{1 + c/\theta}.
>   \end{aligned} \tag{4.11}
> $$

**预解主方程与留数推导.** 记无尖峰噪声协方差 $S_0 \coloneqq \frac{1}{n} Z Z^T$ 及其预解阵 $R_0(z) \coloneqq (S_0 - z I_d)^{-1}$。因为 $\Sigma^{-1} = I_d - \frac{\theta}{1+\theta} v v^T$，对任意落于 $S_0$ 谱外的实数 $\lambda > \lambda_+$，利用矩阵行列式引理 $\det(A + u w^T) = \det(A)(1 + w^T A^{-1} u)$ 分解特征多项式：

$$
\begin{aligned}
\det(S_n - \lambda I_d)
  &= \det(\Sigma)\det\!\left(S_0 - \lambda\Sigma^{-1}\right) \\
  &= \det(\Sigma)\det(S_0 - \lambda I_d)
     \left(1 + \frac{\lambda\theta}{1+\theta}\, v^T R_0(\lambda) v\right).
\end{aligned}
$$

于是离群特征值 $\lambda > \lambda_+$ 精确满足主方程 $1 + \frac{\lambda\theta}{1+\theta}\,v^T R_0(\lambda) v = 0$。由各向同性局部律，$v^T R_0(z) v \to m_{\mathrm{MP},c}(z)$（在 ${\mathbb{C}}^+$ 的紧子集上几乎必然一致收敛；结合无尖峰最大特征值几乎必然趋于 $\lambda_+$，这一收敛也适用于 $(\lambda_+,\infty)$ 中的紧区间）。因此极限离群值 $\lambda > \lambda_+$ 满足

$$
\lambda\, m_{\mathrm{MP},c}(\lambda) = -\frac{1 + \theta}{\theta} = -\!\left(1 + \frac{1}{\theta}\right). \tag{4.12}
$$

直接验证函数 $\lambda\mapsto \lambda m_{\mathrm{MP},c}(\lambda)$ 在 $(\lambda_+,\infty)$ 上严格单调递增，从右端点值 $\lambda_+ m_{\mathrm{MP},c}(\lambda_+) = -(1 + 1/\sqrt{c})$ 增至 $\lim_{\lambda\to\infty}\lambda m_{\mathrm{MP},c}(\lambda) = -1$。故方程 (4.12) 在 $(\lambda_+,\infty)$ 上存在唯一实解当且仅当 $-(1+1/\sqrt{c}) < -(1+1/\theta)$，即 $\theta > \sqrt{c}$。此时将 $m = -\frac{1+\theta}{\lambda\theta}$ 代入 MP 二次方程 (4.10)：

$$
c\lambda\frac{(1+\theta)^2}{\lambda^2\theta^2}
  - (\lambda + c - 1)\frac{1+\theta}{\lambda\theta} + 1 = 0,
$$

通分消去 $\lambda\theta^2$ 整理即得 $\lambda\theta = (1+\theta)(\theta + c)$，从而 $\lambda = (1+\theta)(1 + c/\theta)$。

为求特征向量对齐度 $|\langle \widehat{v}_1, v\rangle|^2$，对 $S_n - z I_d = \Sigma^{1/2}(S_0 - z\Sigma^{-1})\Sigma^{1/2}$ 应用 Sherman–Morrison 公式并利用 $\Sigma^{-1/2} v = (1+\theta)^{-1/2} v$，计算预解二次型：

$$
v^T (S_n - z I_d)^{-1} v
  = \frac{\frac{1}{1+\theta}\, v^T R_0(z) v}{1 + \frac{z\theta}{1+\theta}\, v^T R_0(z) v}.
$$

沿谱分解，左端在孤立简单特征值 $z = \lambda_1(S_n)$ 处的留数精确等于 $-|\langle\widehat{v}_1, v\rangle|^2$。在右端极限中令分母 $D(z) \coloneqq 1 + \frac{z\theta}{1+\theta} m_{\mathrm{MP},c}(z)$，其零点为 $\lambda = \lambda_{\mathrm{BBP}}(\theta)$ 且该处 $m(\lambda) = -\frac{1}{\theta+c}$。对 (4.10) 关于 $z$ 隐函数求导，代入 $\lambda$ 与 $m(\lambda)$ 算得 $m'(\lambda) = \frac{\theta^2}{(\theta+c)^2(\theta^2-c)}$，进而 $D'(\lambda) = \frac{\theta}{1+\theta}(m(\lambda) + \lambda m'(\lambda)) = \frac{\theta}{(1+\theta)(\theta^2-c)}$。计算右端在 $\lambda$ 处的留数立得

$$
\bigl|\langle \widehat{v}_1, v\rangle\bigr|^2
  \longrightarrow -\frac{\frac{1}{1+\theta}\, m(\lambda)}{D'(\lambda)}
  = \frac{\theta^2 - c}{\theta(\theta + c)}
  = \frac{1 - c/\theta^2}{1 + c/\theta},
$$

即证 (4.11)。当 $\theta \le \sqrt{c}$ 时，极限主方程在右端点以外无解。由 $\lambda_1(S_0)\le\lambda_1(S_n)\le(1+\theta)\lambda_1(S_0)$ 及上述紧区间收敛，得 $\lambda_1(S_n)\to\lambda_+$。沿 $v$ 的谱测度 $\sum_j|\langle\widehat v_j,v\rangle|^2\delta_{\lambda_j(S_n)}$ 的极限变换为 $m(z)/(1+\theta+z\theta m(z))$，在 $\lambda_+$ 处至多有平方根型奇性（临界时分母按平方根趋零），故该点无原子。令包含最大特征值的闭邻域收缩到 $\lambda_+$，可知对齐度趋于 $0$。 $\blacksquare$

当没有超临界尖峰时，最大特征值虽收敛至确定性边缘（Wigner 阵为 $2$，样本协方差阵为 $\lambda_+$），其涨落尺度和极限分布却迥异于经典中心极限定理的 $d^{-1/2}$ 高斯涨落。

> [!IMPORTANT] 定理 4.17（Tracy–Widom 边缘普适性）
> 设 $q:{\mathbb{R}}\to{\mathbb{R}}$ 为 Painlevé II 微分方程 $q''(x) = x q(x) + 2 q(x)^3$ 满足无穷远渐近 $q(x)\sim \mathrm{Ai}(x)$（$x\to+\infty$，$\mathrm{Ai}$ 为 Airy 函数）的唯一 Hastings–McLeod 解。定义 **Tracy–Widom 分布**（Tracy–Widom distribution）$\mathrm{TW}_2$ 与 $\mathrm{TW}_1$ 的累积分布函数为
>
> $$
> F_2(s) \coloneqq \exp\!\left(-\int_s^\infty (x - s)\, q(x)^2\,\mathrm{d} x\right),
>   \quad
>   F_1(s) \coloneqq \sqrt{F_2(s)}\exp\!\left(-\frac{1}{2}\int_s^\infty q(x)\,\mathrm{d} x\right).
> $$
>
>
> 1. **Wigner 矩阵边缘普适性**：设归一化 Wigner 阵 $H_d = W_d/\sqrt{d}$ 的独立矩阵元满足均值 $0$、非对角方差 $1$ 与亚指数尾条件（$\beta=1$ 为实对称阵，$\beta=2$ 为复 Hermitian 阵，其中非对角实虚部不相关且方差各为 $1/2$）。则最大特征值以异常标度 $d^{-2/3}$ 涨落并依分布收敛至 $\mathrm{TW}_\beta$：
>
> $$
> d^{2/3}\bigl(\lambda_{\max}(H_d) - 2\bigr) \xrightarrow{d} \mathrm{TW}_\beta. \tag{4.13}
> $$
> 2. **样本协方差边缘普适性**：在定理 4.15 的实随机矩阵设定下进一步假设元素满足亚指数尾条件，对应 $\beta=1$。设 $c_n\coloneqq d/n\to c\in(0,\infty)$，记有限样本谱右端 $\lambda_{+,n} \coloneqq (1+\sqrt{c_n})^2$ 与边缘涨落尺度 $\sigma_{n,d} \coloneqq \frac{(1+\sqrt{c_n})^{4/3}}{c_n^{1/6}}\, n^{-2/3}$。则
>
> $$
> \frac{\lambda_{\max}(S_n) - \lambda_{+,n}}{\sigma_{n,d}} \xrightarrow{d} \mathrm{TW}_1. \tag{4.14}
> $$

> **注 4.18（软边缘 $d^{-2/3}$ 标度与非对称尾部的几何直觉）**：
Wigner 半圆律与 MP 律在谱右端点处均呈平方根衰减 $\rho(x) \propto \sqrt{\lambda_+ - x}$（称为**软边缘**，soft edge）。为使边缘宽度 $\Delta\lambda$ 内恰容纳 $O(1)$ 个特征值，须满足 $\int_{\lambda_+-\Delta\lambda}^{\lambda_+}\sqrt{\lambda_+ - x}\,\mathrm{d} x \asymp (\Delta\lambda)^{3/2} \asymp d^{-1}$，故边缘间距与涨落尺度必为 $\Delta\lambda \asymp d^{-2/3}$。此外，特征值之间的对数排斥力赋予 $\mathrm{TW}_\beta$ 显著的非对称尾部：右尾（单个特征值向右逃逸）呈 $\exp(-\frac{2}{3}\beta s^{3/2})$ 衰减，而左尾（将全部 $d$ 个特征值共同压至 $\lambda_+$ 左侧）需付出集体能量代价，呈更快的 $\exp(-\frac{\beta}{24}|s|^3)$ 衰减。在高维假设检验中，(4.14) 直接构成检测是否存在真实信号尖峰（$H_0: \Sigma = I_d$）的临界阈值依据。

### 4.3.3 自由概率论：Voiculescu 自由独立性与 $R$-变换

当两个高维独立随机矩阵 $A_d, B_d$ 相加时，由于矩阵乘法不对易，其和 $A_d + B_d$ 的极限谱分布一般既非两者的经典卷积，也无法由单矩阵的标量特征函数相加得到。Voiculescu 创立的**自由概率论**（free probability）揭示：高维独立旋转不变随机矩阵满足一种与经典独立性平行的非交换独立法则——**自由独立性**，其角色恰如经典概率中的独立性，而对应的线性化工具则是 $R$-变换。

> [!NOTE] 定义 4.19（非交换概率空间与 Voiculescu 自由独立性）
> 1. **非交换概率空间**：一个二元组 $(\mathcal{A}, \varphi)$，其中 $\mathcal{A}$ 为含单位元 $1$ 的复代数，$\varphi:\mathcal{A}\to{\mathbb{C}}$ 为满足 $\varphi(1)=1$ 的线性泛函（若满足迹性 $\varphi(ab)=\varphi(ba)$ 称其为迹态）。典型实例是由 $d\times d$ 随机矩阵构成的代数，配归一化期望迹 $\varphi_d(A) \coloneqq \frac{1}{d}\mathbb{E}[\operatorname{Tr}(A)]$。
> 2. **Voiculescu 自由独立性**（free independence）：称含单位元的子代数族 $\{\mathcal{A}_i\}_{i\in I}\subseteq\mathcal{A}$ 是**自由独立**的，若对任意正整数 $r\ge 1$、任意相邻指标互异的序列 $i_1\neq i_2\neq\cdots\neq i_r$（允许非相邻指标相同）以及任意零均值元素 $a_k\in\mathcal{A}_{i_k}$（满足 $\varphi(a_k)=0$，$k=1,\dots,r$），恒有交替乘积期望为零：
>
> $$
> \varphi(a_1 a_2 \cdots a_r) = 0. \tag{4.15}
> $$
>
>   若多个变量生成的子代数自由独立，称这些变量自由独立；若一族 $d\times d$ 随机矩阵的全体混合矩在 $d\to\infty$ 时收敛至某自由独立变量的混合矩，称它们**渐近自由**（例如两个独立 Wigner 矩阵，或确定性对称阵 $A_d$ 与经 Haar 均匀正交阵随机旋转的 $Q_d B_d Q_d^T$）。

经典独立性允许将任意混合矩拆解为因子乘积（如 $\varphi(a_1 b_1 a_2 b_2) = \varphi(a_1 a_2)\varphi(b_1 b_2)$）；而在自由独立性 (4.15) 下，中心化交替项 $\varphi((a_1-\varphi(a_1))(b_1-\varphi(b_1))(a_2-\varphi(a_2))(b_2-\varphi(b_2))) = 0$ 展开后恰给出

$$
\begin{aligned}
\varphi(a_1 b_1 a_2 b_2)
  &= \varphi(a_1 a_2)\varphi(b_1)\varphi(b_2)
     + \varphi(a_1)\varphi(a_2)\varphi(b_1 b_2) \\
  &\quad - \varphi(a_1)\varphi(a_2)\varphi(b_1)\varphi(b_2),
\end{aligned}
$$

唯有非交叉配对存活，交叉项精确抵消。这直接引出自由加性卷积与 $R$-变换。

> [!IMPORTANT] 命题 4.20（$R$-变换、自由累积量与自由加性卷积）
> 设 $\mu$ 为紧支概率测度，定义其 **Cauchy 变换**（即负 Stieltjes 变换）$G_\mu(z) \coloneqq \int_{\mathbb{R}} \frac{1}{z - x}\,\mathrm{d}\mu(x) = -m_\mu(z)$（在 $|z|$ 充分大时展开为 $G_\mu(z) = \sum_{n=0}^\infty m_n(\mu) z^{-n-1}$）。记 $G_\mu^{-1}(w)$ 为 $G_\mu$ 在 $w=0$ 附近的复合逆函数，定义 $\mu$ 的 **$R$-变换**（$R$-transform）为
>
> $$
> R_\mu(w) \coloneqq G_\mu^{-1}(w) - \frac{1}{w}
>   = \sum_{n=1}^\infty \kappa_n(\mu)\, w^{n-1}, \tag{4.16}
> $$
>
> 其中系数 $\kappa_n(\mu)$ 称为 $\mu$ 的**自由累积量**（free cumulants），与矩通过非交叉划分格 $\mathrm{NC}(n)$ 满足组合恒等式 $m_n(\mu) = \sum_{\pi\in\mathrm{NC}(n)} \prod_{B\in\pi}\kappa_{|B|}(\mu)$。
>
> 1. **自由加性卷积线性化**：若自伴元 $a,b$ 自由独立且谱分布分别为 $\mu,\nu$，记 $a+b$ 的谱分布为**自由加性卷积** $\mu \boxplus \nu$，则其 $R$-变换与自由累积量严格相加：
>
> $$
> R_{\mu \boxplus \nu}(w) = R_\mu(w) + R_\nu(w),
>     \qquad
>     \kappa_n(\mu \boxplus \nu) = \kappa_n(\mu) + \kappa_n(\nu). \tag{4.17}
> $$
> 2. **半圆律与 MP 律的精确 $R$-变换**：Wigner 半圆律满足 $R_{\rho_{\mathrm{sc}}}(w) = w$（即仅 $\kappa_2 = 1$ 非零，构成自由中心极限定理的极限分布——“自由高斯律”）；Marchenko–Pastur 律满足 $R_{\mu_{\mathrm{MP},c}}(w) = \frac{1}{1 - c w} = \sum_{n=1}^\infty c^{n-1} w^{n-1}$（即 $\kappa_n = c^{n-1}$，构成“自由 Poisson 律”）。

**(2) 的精确验证与自由中心极限定理推论.** 对半圆律，利用 Catalan 数生成函数 $G_{\mathrm{sc}}(z) = \sum_{k=0}^\infty C_k z^{-2k-1} = \frac{z - \sqrt{z^2-4}}{2}$，解得 $G_{\mathrm{sc}}(z)^2 - z G_{\mathrm{sc}}(z) + 1 = 0$；令 $w = G_{\mathrm{sc}}(z)$ 即得 $z = G_{\mathrm{sc}}^{-1}(w) = w + \frac{1}{w}$，代入 (4.16) 立得 $R_{\mathrm{sc}}(w) = w$。对 MP 律，在自洽方程 (4.10) 中代入 $m(z) = -w$，化为 $c z w^2 - (z + c - 1)w + 1 = 0$，整理得 $z w(1 - c w) = 1 + (1-c)w = (1 - c w) + w$，两边同除 $w(1-cw)$ 即得

$$
G_{\mathrm{MP},c}^{-1}(w) = \frac{1}{w} + \frac{1}{1 - c w}
  \implies
  R_{\mathrm{MP},c}(w) = \frac{1}{1 - c w}.
$$

顺带可见，若 $a_1,\dots,a_N$ 自由独立同分布、均值为 $0$ 且方差为 $1$，则缩放和 $S_N = N^{-1/2}\sum_{k=1}^N a_k$ 的 $R$-变换为 $R_{S_N}(w) = N\cdot N^{-1/2} R_{a_1}(N^{-1/2} w) = w + O(N^{-1/2}) \to w = R_{\mathrm{sc}}(w)$，直接导出 Voiculescu 自由中心极限定理。 $\blacksquare$

### 4.3.4 非渐近奇异值界与离群值警示

经验谱分布的弱收敛与自由概率刻画“主体特征值”的宏观密度，却无法阻止少数几个离群特征值偏离支集。要获得有限样本下全部奇异值的非渐近高概率控制，标准工具是 $\varepsilon$-网覆盖与并界。

> [!IMPORTANT] 定理 4.21（$\varepsilon$-网方法与亚高斯随机矩阵的非渐近奇异值界）
> 1. **球面覆盖与算子范数离散化**：对任意 $\varepsilon\in(0,1)$，单位球面 $S^{n-1}$ 存在欧氏 $\varepsilon$-网 $\mathcal{N}_\varepsilon$，满足基数上界 $|\mathcal{N}_\varepsilon| \le (1 + 2/\varepsilon)^n$。且对任意对称矩阵 $M\in{\mathbb{R}}^{n\times n}$ 与 $\varepsilon\in(0,1/2)$，成立
>
> $$
> \|M\|_{\mathrm{op}}
>     \le \frac{1}{1 - 2\varepsilon}\max_{x\in\mathcal{N}_\varepsilon}|\langle M x, x\rangle|.
> $$
> 2. **非渐近双侧奇异值界**：设 $A\in{\mathbb{R}}^{m\times n}$（$m\ge n$）的各行独立、各向同性（$\mathbb{E}[a_i a_i^T]=I_n$）且一致亚高斯（$\max_i\|a_i\|_{\psi_2}\le K$）。则存在绝对常数 $C>0$，使对任意 $t\ge 0$，以至少 $1 - 2e^{-t^2}$ 的概率同时成立
>
> $$
> \sqrt{m} - C K^2(\sqrt{n} + t)
>     \le \sigma_{\min}(A)
>     \le \sigma_{\max}(A)
>     \le \sqrt{m} + C K^2(\sqrt{n} + t). \tag{4.18}
> $$

**证明.** 仅完整证明 (1) 并阐明其推导出 (2) 的核心链条。取 $S^{n-1}$ 的极大 $\varepsilon$-分离点集 $\mathcal{N}_\varepsilon$（任意两点距离 $>\varepsilon$），则极大性保证其必为 $\varepsilon$-网。另一方面，以 $\mathcal{N}_\varepsilon$ 各点为心、$\varepsilon/2$ 为半径的开球两两不相交，且全部落入闭球 $B_2^n(1+\varepsilon/2)$ 内。比较 $n$ 维体积立得

$$
|\mathcal{N}_\varepsilon|\cdot \left(\frac{\varepsilon}{2}\right)^n \mathrm{Vol}(B_2^n)
  \le \left(1 + \frac{\varepsilon}{2}\right)^n \mathrm{Vol}(B_2^n)
  \implies |\mathcal{N}_\varepsilon| \le \left(1 + \frac{2}{\varepsilon}\right)^n.
$$

对任意对称阵 $M$，取使 $|\langle Mu, u\rangle| = \|M\|_{\mathrm{op}}$ 的单位特征向量 $u\in S^{n-1}$，选 $x\in\mathcal{N}_\varepsilon$ 满足 $\|u-x\|_2\le\varepsilon$，则

$$
\begin{aligned}
\|M\|_{\mathrm{op}} - |\langle Mx,x\rangle|
  &\le |\langle Mu,u\rangle - \langle Mx,x\rangle|
   = |\langle M(u-x), u+x\rangle| \\
  &\le \|M\|_{\mathrm{op}}\,\|u-x\|_2\,\|u+x\|_2
   \le 2\varepsilon\,\|M\|_{\mathrm{op}},
\end{aligned}
$$

移项即得 $\|M\|_{\mathrm{op}} \le \frac{1}{1-2\varepsilon}\max_{x\in\mathcal{N}_\varepsilon}|\langle Mx,x\rangle|$。

令 $M = \frac{1}{m}A^T A - I_n$ 并取 $\varepsilon = 1/4$（此时 $|\mathcal{N}_{1/4}|\le 9^n$ 且因子 $\frac{1}{1-2\varepsilon}=2$）。对每个固定 $x\in\mathcal{N}_{1/4}$，$\langle Mx,x\rangle = \frac{1}{m}\sum_{i=1}^m (\langle a_i,x\rangle^2 - 1)$ 为独立零均值次指数变量之和，应用次指数 Bernstein 界并对至多 $9^n$ 个网点取并界，即得高概率界 $\|\frac{1}{m}A^T A - I_n\|_{\mathrm{op}} \le \max(\delta,\delta^2)$（$\delta = C K^2(\sqrt{n/m}+t/\sqrt{m})$）；由 $|z-1|\le\min(|z^2-1|, |z^2-1|^{1/2})$（$z\ge 0$）立即化为 (4.18)。 $\blacksquare$

> [!WARNING] 经验谱直方图的盲区：弱收敛无法屏蔽离群特征值
> 在定理 4.16 的尖峰协方差模型 $\Sigma = I_d + \theta e_1 e_1^T$（$\theta > 0$）中，单个特征值对经验谱测度 $\mu_{S_n}$ 仅贡献 $1/d\to 0$ 的权重，因此无论尖峰强度 $\theta$ 多大，直方图主体始终贴合 Marchenko–Pastur 密度 (4.8)。然而一旦 $\theta > \sqrt{c}$，最大样本特征值已跃迁至离群位置 $(1+\theta)(1+c/\theta)$，彻底改变算子范数与主子空间结构。因此工程分析中不能仅凭谱直方图吻合推断极值特征值受控，必须辅以定理 4.8、定理 4.21 的非渐近极值界，或按定理 4.17 的 Tracy–Widom 边缘分位数执行离群谱检验。

## 4.4 数值实验：Wigner/MP 谱拟合、JL 保距与矩阵 Bernstein 验证

本节以纯 Python（NumPy，固定随机种子）完成四合一高维概率与随机矩阵实验：

1. **Wigner 半圆律**：在 $d=600$ 对称 Rademacher Wigner 矩阵（非高斯普适验证）上核对 $2,4$ 阶谱矩（理论 $C_1=1, C_2=2$）及直方图与半圆密度的 $L^1$ 误差；
2. **Marchenko–Pastur 律**：分别检验良态纵横比 $c=1/4$（$d=200,n=800$）与秩亏高维情形 $c=4$（$d=400,n=100$，零特征值原子质量 $0.75$）的谱边缘与理论密度拟合；
3. **JL 随机降维保距**：将 $N=100$ 个 $800$ 维向量高斯投影至 $k=250$ 与 $k=500$ 维，验证最大相对平方距离畸变随 $k^{-1/2}$ 收缩；
4. **矩阵 Bernstein 尾界检验**：对 $n=600$ 个独立有界对称随机矩阵 $X_k = \frac{1}{n}(v_k v_k^T - I_d)$（$v_k\in\{\pm 1\}^d, d=20$）作 $400$ 次蒙特卡洛重复，检验经验尾概率严格受控于定理 4.8 的理论解析界。

### Wigner 半圆律、MP 谱拟合、JL 降维与矩阵 Bernstein 尾界验证

```python
import numpy as np

rng = np.random.default_rng(15)

# 1. Wigner 半圆律 (对称 Rademacher 矩阵, 验证普适性)
d_w = 600
U = rng.choice([-1.0, 1.0], size=(d_w, d_w))
W = np.triu(U, 1)
H = (W + W.T) / np.sqrt(d_w)
ev_w = np.linalg.eigvalsh(H)
m2_w, m4_w = np.mean(ev_w ** 2), np.mean(ev_w ** 4)
hist_w, ed_w = np.histogram(
    ev_w, bins=24, range=(-2.0, 2.0), density=True
)
xc_w = 0.5 * (ed_w[:-1] + ed_w[1:])
sc_rad = np.maximum(4.0 - xc_w ** 2, 0.0)
pdf_sc = np.sqrt(sc_rad) / (2.0 * np.pi)
l1_sc = float(np.sum(np.abs(hist_w - pdf_sc) * np.diff(ed_w)))
assert abs(m2_w - 1.0) < 0.05 and abs(m4_w - 2.0) < 0.12
assert l1_sc < 0.08
print(f"Wigner: m2={m2_w:.3f} m4={m4_w:.3f} L1={l1_sc:.3f}")

# 2. Marchenko-Pastur 律: c=0.25 (满秩) 与 c=4.0 (秩亏)
for d, n in ((200, 800), (400, 100)):
    c = d / n
    X = rng.normal(size=(d, n))
    ev = np.linalg.eigvalsh((X @ X.T) / n)
    lp, lm = (1.0 + c ** 0.5) ** 2, (1.0 - c ** 0.5) ** 2
    zero_frac = float(np.mean(np.abs(ev) < 1e-10))
    cnt, ed = np.histogram(ev, bins=20, range=(lm, lp))
    emp_dens = cnt / (d * np.diff(ed))
    xc = 0.5 * (ed[:-1] + ed[1:])
    rad = np.maximum((lp - xc) * (xc - lm), 0.0)
    mp_pdf = np.sqrt(rad) / (2.0 * np.pi * c * xc)
    l1_mp = float(np.sum(np.abs(emp_dens - mp_pdf)
                         * np.diff(ed)))
    assert abs(ev.mean() - 1.0) < 0.06 and l1_mp < 0.08
    if c > 1.0:
        assert abs(zero_frac - (1.0 - 1.0 / c)) < 1e-9
    lo = ev[ev > 1e-9].min()
    print(f"MP c={c:.2f}: [{lo:.2f},{ev.max():.2f}] "
          f"z={zero_frac:.2f} L1={l1_mp:.3f}")

# 3. Johnson-Lindenstrauss 随机投影双侧保距验证
N_pts, d_jl = 100, 800
P_pts = rng.normal(size=(N_pts, d_jl))
diff = P_pts[:, None, :] - P_pts[None, :, :]
iu, ju = np.triu_indices(N_pts, k=1)
orig_sq = np.sum(diff[iu, ju] ** 2, axis=1)
for k in (250, 500):
    G = rng.normal(0.0, 1.0 / np.sqrt(k), size=(k, d_jl))
    proj = P_pts @ G.T
    pd = proj[iu] - proj[ju]
    proj_sq = np.sum(pd ** 2, axis=1)
    max_dist = float(np.max(np.abs(proj_sq / orig_sq - 1.0)))
    assert max_dist < 0.45
    print(f"JL k={k:3d}: max_sq_distortion={max_dist:.4f}")

# 4. 矩阵 Bernstein 尾界验证: 独立有界秩-1 中心阵之和
d_b, n_b, trials = 20, 600, 400
L_b = (d_b - 1.0) / n_b
v_b = (d_b - 1.0) / n_b
norms = np.empty(trials)
for r in range(trials):
    V = rng.choice([-1.0, 1.0], size=(n_b, d_b))
    Z = (V.T @ V) / n_b - np.eye(d_b)
    norms[r] = np.linalg.norm(Z, ord=2)
t_val = 0.65
emp_p = float(np.mean(norms >= t_val))
thm_p = min(1.0, 2.0 * d_b * np.exp(
    -0.5 * t_val ** 2 / (v_b + L_b * t_val / 3.0)
))
assert emp_p <= thm_p and thm_p < 0.25
print(f"MatBern t={t_val:.2f}: emp={emp_p:.4f} "
      f"bd={thm_p:.4f} max={norms.max():.3f}")
```

**实际运行输出与解读**：

```text
Wigner: m2=0.998 m4=1.995 L1=0.035
MP c=0.25: [0.25,2.18] z=0.00 L1=0.063
MP c=4.00: [1.00,8.82] z=0.75 L1=0.027
JL k=250: max_sq_distortion=0.3647
JL k=500: max_sq_distortion=0.2208
MatBern t=0.65: emp=0.0000 bd=0.1663 max=0.471
```

实验结果从四个维度精确印证了本章理论：(1) 离散 Rademacher Wigner 阵（$d=600$）的二、四阶谱矩分别为 $0.998$ 与 $1.995$，高度逼近 Catalan 理论值 $C_1=1, C_2=2$，直方图与半圆密度的 $L^1$ 误差仅 $0.035$；(2) 样本协方差在 $c=0.25$ 时谱支集 $[0.25,2.18]$ 紧贴 $[0.25,2.25]$（$L^1$ 误差 $0.063$），而在 $c=4.00$ 时精确出现 $75\%$ 零特征值且连续谱 $[1.00,8.82]$ 紧贴 $[1,9]$（$L^1$ 误差 $0.027$）；(3)JL 高斯投影将 $800$ 维降至 $250/500$ 维，全部 $4950$ 个点对的最大平方距离相对畸变由 $0.3647$ 降至 $0.2208$；(4) 在 $400$ 次独立重复中，矩阵和算子范数最大值仅 $0.471$，在阈值 $t=0.65$ 处经验尾概率 $0.0000$ 严格受控于矩阵 Bernstein 理论界 $0.1663$。

> [!NOTE] 多维视角与跨卷贯通：集中现象、组合计数与高维学习理论
> 本章建立的高维概率工具箱连接着全书的组合、线代、优化与统计学习脉络：
>
> 1. **组合与数值线代接口**：Wigner 半圆律的矩法证明直接调用卷九第 1 章的 Catalan 非交叉计数；JL 引理与 Count-Sketch 构成本卷卷十第 4 章随机草图最小二乘与低秩逼近（Randomized SVD）的理论核心，而 $\varepsilon$-网将有限点保距无缝提升至整个子空间嵌入。
> 2. **采样与传输接口**：高斯等周不等式与 Talagrand 传输熵不等式（$W_2^2 \le 2\mathrm{KL}$）将在卷十第 15 章的对数 Sobolev 不等式与卷十第 16 章最优传输几何中深化为 Ricci 曲率下界（Bakry–Émery 判据）的统一框架。
> 3. **统计学习与深度学习接口**：Hoeffding、Bernstein 与 McDiarmid 不等式是第 18–19 章 Rademacher 复杂度泛化界与极小极大估计下界的基本模块；Marchenko–Pastur 律、BBP 相变与自由加性卷积则直接刻画高维主成分分析的信噪比阈值，以及卷十第 17 章宽神经网络经验神经正切核（NTK）与随机特征回归中的双下降奇点 $c=1$。

## 本章习题

1. **4.1** **[基础]**  设 $X_1,\dots,X_{1000}$ 独立同分布于 $\mathrm{Bernoulli}(0.01)$，总次数 $S=\sum_{i=1}^{1000} X_i$ 的均值为 $10$、方差为 $9.9$。分别用 Hoeffding 不等式 (4.1) 与 Bernstein 不等式 (4.2) 计算单侧偏差概率 ${\mathbb{P}}(S - 10 \ge 15)$ 的上界，并定量解释小方差情形下 Bernstein 界为何比 Hoeffding 界锐利数个数量级。
2. **4.2** **[基础]**  对 $d$ 维立方体 $Q_d=[-1,1]^d$ 与随机向量 $U\sim\mathrm{Unif}(Q_d)$：（a）利用精确体积公式与 Stirling 近似 $\Gamma(k+1)\sim\sqrt{2\pi k}(k/e)^k$ 验证当 $d=2m$ 为偶数时 $\mathrm{Vol}(B_2^d)/\mathrm{Vol}(Q_d) \sim (\pi d)^{-1/2}(\frac{\pi e}{2d})^{d/2}$；（b）证明对任意 $\varepsilon\in(0,1)$，${\mathbb{P}}\bigl(\bigl|\frac{1}{d}\|U\|_2^2 - \frac{1}{3}\bigr| \ge \varepsilon\bigr) \le 2 e^{-2 d\varepsilon^2}$ 且 ${\mathbb{P}}(\max_{1\le i\le d}|U_i| \le 1 - \frac{\ln d}{d}) \le d^{-1}$。
3. **4.3** **[进阶]**  （a）解释为何任意降维线性映射 $G:{\mathbb{R}}^d\to{\mathbb{R}}^k$（$k<d$）都不可能同时保持 ${\mathbb{R}}^d$ 中*所有*向量的长度；（b）利用定理 4.21 的 $\varepsilon$-网结论与定理 4.9 的单向量保距界，证明对任意固定的 $r$ 维线性子空间 $V\subseteq{\mathbb{R}}^d$，只要高斯投影维数 $k \ge C\varepsilon^{-2}(r + \ln(1/\delta))$（$C$ 为充分大的绝对常数），便以至少 $1-\delta$ 的概率同时对*所有* $v\in V$ 成立 $(1-\varepsilon)\|v\|_2^2 \le \|Gv\|_2^2 \le (1+\varepsilon)\|v\|_2^2$（子空间嵌入）。
4. **4.4** **[进阶]**  结合命题 4.10 的单桶 Count-Sketch 碰撞方差 $\operatorname{Var}(\widehat{x}_i)=R^2/b$，其中 $R^2 \coloneqq \sum_{j\neq i} x_j^2$：（a）对任意 $R\ge 0$，证明单张草图表满足 ${\mathbb{P}}(|\widehat{x}_i - x_i| > 2R/\sqrt{b}) \le \frac{1}{4}$，并说明当 $R>0$ 时由 Chebyshev 不等式同样成立非严格界 ${\mathbb{P}}(|\widehat{x}_i - x_i| \ge 2R/\sqrt{b}) \le \frac{1}{4}$；（b）独立构造 $m=5$ 张草图并取中位数 $\widetilde{x}_i = \mathrm{median}(\widehat{x}_i^{(1)},\dots,\widehat{x}_i^{(5)})$，严格证明事件包含关系并计算失败概率 ${\mathbb{P}}(|\widetilde{x}_i - x_i| > 2R/\sqrt{b})$ 的上界 $\frac{53}{512}$；（c）对一般正整数 $m$，用 Hoeffding 界证明取 $m = O(\ln(1/\delta))$ 即可将失败概率压至 $\delta$ 以下。
5. **4.5** **[挑战]**  设 $X\in{\mathbb{R}}^{d\times n}$ 的元素独立同分布于 $\mathcal{N}(0,1)$，样本协方差矩阵为 $S = \frac{1}{n} X X^T$。直接展开迹 $\operatorname{Tr}(S^2)$ 并精确计算有限样本期望归一化二阶谱矩

$$
\frac{1}{d}\mathbb{E}[\operatorname{Tr}(S^2)] = 1 + \frac{d + 1}{n},
$$

  指出其与定理 4.15 渐近极限 $1+c$（$c=d/n$）相差的精确 $O(1/n)$ 有限样本修正项。
6. **4.6** **[编程]**  编写自包含 Python 程序复现尖峰协方差矩阵 $\Sigma = I_d + \theta e_1 e_1^T$ 上的 BBP 相变（取 $d=200, n=800$，故 $c=0.25$，临界阈值 $\theta_c = \sqrt{c} = 0.5$，MP 连续谱右端点 $\lambda_+ = 2.25$）：对亚临界 $\theta=0.2$ 与超临界 $\theta=2.0$ 分别抽样计算样本协方差特征值，输出最大特征值 $\lambda_1$ 及第一主成分与真尖峰方向 $e_1$ 的余弦平方 $|\langle \widehat{v}_1, e_1\rangle|^2$，将二者与各自的理论极限比较（亚临界为 $\lambda_+$ 与 $0$，超临界见 (4.11)），并检验主体特征值（除去最大者）的直方图仍与 MP 密度吻合。
