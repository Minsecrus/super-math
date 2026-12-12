# 第 15 章 集中不等式、高维几何与随机矩阵

> [!TIP] 高维空间的反直觉几何：从单方向极限定理到非渐近一致控制
> 从 $d=200$ 维标准正态总体 $\mathcal{N}(0,I_d)$ 中独立抽取 $n=800$ 个样本并构造样本协方差矩阵 $\widehat{\Sigma}_n = \frac{1}{n}\sum_{i=1}^n X_i X_i^T$。沿任意预先指定的固定单位方向 $u$，标量方差估计 $u^T\widehat{\Sigma}_n u$ 的标准差仅为 $\sqrt{2/n}=0.05$；然而若考察全部方向上的最坏偏差 $\|\widehat{\Sigma}_n - I_d\|_{\mathrm{op}}$，样本协方差的特征值并非聚集在 $1$ 附近，而是被拉宽至整段区间 $[0.25,\, 2.25]$，最大特征值系统性地偏离真值超过 $125\%$。
>
> 经典中心极限定理只刻画固定维数 $d$ 下 $n\to\infty$ 的逐点渐近分布，而现代数据科学、随机数值线性代数与高维统计要求同时控制成千上万个随机量（乃至无穷多个方向）在有限样本下的联合涨落。本章循着“标量—矩阵—谱极限”三条递进轴线展开：
>
> 1. **标量与高维测度集中**：用指数矩法证明亚高斯/次指数尾界（Hoeffding、Bernstein 与 McDiarmid 不等式），并经由高斯等周不等式与 Talagrand 凸距离揭示高维乘积空间上的 Lipschitz 集中现象；
> 2. **矩阵集中与随机降维**：借助 Lieb 凹性将标量指数矩法推广为矩阵 Bernstein 不等式，证明 Johnson–Lindenstrauss 随机投影保距引理与流式 Count-Sketch 的方差界；
> 3. **随机矩阵谱理论**：通过 Catalan 非交叉配对的矩法完整证明 Wigner 半圆律，刻画样本协方差的 Marchenko–Pastur 谱极限，并用 $\varepsilon$-网论证建立非渐近奇异值双侧界。

## 15.1 亚高斯与次指数尾界、高斯等周与 Talagrand 凸距离

控制独立随机变量之和偏离均值的概率，核心技巧是 Chernoff 指数矩法：对任意 $\lambda > 0$ 应用 Markov 不等式，将尾概率转化为**矩母函数**（MGF）$M_X(\lambda) \coloneqq \mathbb{E}[e^{\lambda X}]$ 的优化问题

$$
\mathbb{P}(X \ge t) = \mathbb{P}\bigl(e^{\lambda X} \ge e^{\lambda t}\bigr)
  \le \inf_{\lambda > 0} \exp\!\bigl(-\lambda t + \ln \mathbb{E}[e^{\lambda X}]\bigr).
$$

按对数矩母函数在原点附近的增长阶，可将轻尾随机变量清晰划分为亚高斯与次指数两类。

> [!NOTE] 定义 15.1（亚高斯与次指数随机变量）
> 设 $X$ 为零均值实随机变量（$\mathbb{E}[X]=0$）。
>
> 1. 若存在常数 $\sigma > 0$（称为**方差代理**，variance proxy），使对一切 $\lambda\in{\mathbb{R}}$ 均有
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

独立亚高斯变量之和的方差代理直接相加：若 $X_i\in\mathrm{SG}(\sigma_i^2)$ 相互独立，则 $\sum_{i=1}^n X_i \in \mathrm{SG}\bigl(\sum_{i=1}^n \sigma_i^2\bigr)$，优化 $\lambda = t/\sum \sigma_i^2$ 即得标准**亚高斯尾界** $\mathbb{P}(\sum X_i \ge t) \le \exp\!\bigl(-\frac{t^2}{2\sum \sigma_i^2}\bigr)$。对次指数和，当最优 $\lambda$ 撞上阈值 $1/\alpha$ 时，尾概率由近端的高斯衰减 $e^{-t^2/(2\nu^2)}$ 过渡至远端的纯指数衰减 $e^{-t/(2\alpha)}$。下面的核心定理统一建立有界随机变量的 Hoeffding 与 Bernstein 界。

> [!IMPORTANT] 定理 15.2（Hoeffding 与 Bernstein 集中不等式）
> 设 $X_1,\dots,X_n$ 为相互独立的零均值实随机变量，记 $S_n \coloneqq \sum_{i=1}^n X_i$。
>
> 1. **Hoeffding 不等式**：若 $X_i\in[a_i,b_i]$ 几乎必然成立，则每个 $X_i\in\mathrm{SG}\bigl((b_i-a_i)^2/4\bigr)$，且对任意 $t\ge 0$ 有
>
> $$
> \mathbb{P}(S_n \ge t) \le \exp\!\left(-\frac{2t^2}{\sum_{i=1}^n (b_i - a_i)^2}\right). \tag{15.1}
> $$
> 2. **Bernstein 不等式**：若几乎必然满足 $|X_i|\le M$，且总方差 $v \coloneqq \sum_{i=1}^n \mathbb{E}[X_i^2]$，则对任意 $t\ge 0$ 有
>
> $$
> \mathbb{P}(S_n \ge t) \le \exp\!\left(-\frac{t^2 / 2}{v + M t / 3}\right). \tag{15.2}
> $$
>
> 两式对 $-S_n$ 同样成立，从而双侧偏差 $\mathbb{P}(|S_n|\ge t)$ 至多为右端两倍（其中有界独立和的 Hoeffding 集中界与卷二·第 20 章习题 20.5 直接呼应）。

**证明.** (1) 先证 **Hoeffding 引理**：设 $X\in[a,b]$ 且 $\mathbb{E}[X]=0$，定义累积量生成函数 $\psi(\lambda) \coloneqq \ln \mathbb{E}[e^{\lambda X}]$。显然 $\psi(0)=0$，$\psi'(0)=\mathbb{E}[X]=0$，二阶导数为

$$
\psi''(\lambda)
  = \frac{\mathbb{E}[X^2 e^{\lambda X}]}{\mathbb{E}[e^{\lambda X}]}
    - \left(\frac{\mathbb{E}[X e^{\lambda X}]}{\mathbb{E}[e^{\lambda X}]}\right)^2
  = \operatorname{Var}_{Q_\lambda}(X),
$$

其中 $Q_\lambda$ 是由 $\frac{\mathrm{d} Q_\lambda}{\mathrm{d}\mathbb{P}} = \frac{e^{\lambda X}}{\mathbb{E}[e^{\lambda X}]}$ 定义的倾斜概率测度，其支集仍在 $[a,b]$ 内。对支集落于 $[a,b]$ 的任意随机变量 $Y$，记区间中点 $m = \frac{a+b}{2}$，必有 $|Y-m|\le \frac{b-a}{2}$，从而

$$
\operatorname{Var}(Y) \le \mathbb{E}[(Y-m)^2] \le \frac{(b-a)^2}{4}.
$$

因此对一切 $\lambda\in{\mathbb{R}}$ 均有 $\psi''(\lambda)\le \frac{(b-a)^2}{4}$。由 Taylor 展开，存在 $\xi$ 介于 $0$ 与 $\lambda$ 之间使 $\psi(\lambda) = \frac{1}{2}\psi''(\xi)\lambda^2 \le \frac{(b-a)^2}{8}\lambda^2$，即 $X\in\mathrm{SG}\bigl((b-a)^2/4\bigr)$。由独立性得 $\mathbb{E}[e^{\lambda S_n}] \le \exp\!\bigl(\frac{\lambda^2}{8}\sum_{i=1}^n(b_i-a_i)^2\bigr)$，代入 Markov 界并取最优 $\lambda = \frac{4t}{\sum(b_i-a_i)^2}$ 即得 (15.1)。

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
\mathbb{P}(S_n \ge t)
  \le \exp\!\left(-\lambda t + \frac{v\lambda^2}{2(1 - \lambda M/3)}\right).
$$

取 $\lambda = \frac{t}{v + Mt/3} \in (0, 3/M)$，注意到 $1 - \frac{\lambda M}{3} = \frac{v}{v + Mt/3}$，代入指数精确化简为

$$
-\frac{t^2}{v + Mt/3} + \frac{v t^2}{2(v+Mt/3)^2}\cdot\frac{v+Mt/3}{v}
  = -\frac{t^2 / 2}{v + Mt/3},
$$

即证 (15.2)。 $\blacksquare$

当关注量不再是线性求和、而是独立随机变量的一般非线性函数 $f(X_1,\dots,X_n)$（如经验风险、随机图色数或子模函数）时，Doob 鞅分解将 Hoeffding 引理直接升级为有界差分集中。

> [!IMPORTANT] 命题 15.3（McDiarmid 有界差分不等式）
> 设 $X_1,\dots,X_n$ 相互独立，$f:\mathcal{X}_1\times\cdots\times\mathcal{X}_n\to{\mathbb{R}}$ 满足有界差分条件：改变第 $i$ 个坐标至多使函数值变动 $c_i$，即对一切 $x_1,\dots,x_n, x'_i$ 有
>
> $$
> \bigl|f(x_1,\dots,x_i,\dots,x_n) - f(x_1,\dots,x'_i,\dots,x_n)\bigr| \le c_i.
> $$
>
> 则对任意 $t\ge 0$ 有 $\mathbb{P}\bigl(f(X)-\mathbb{E} f(X)\ge t\bigr) \le \exp\!\bigl(-\frac{2t^2}{\sum_{i=1}^n c_i^2}\bigr)$。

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

> [!IMPORTANT] 定理 15.4（高斯等周不等式与 Talagrand 凸距离不等式）
> 1. **高斯等周与 Lipschitz 集中**：设 $\gamma_n$ 为 ${\mathbb{R}}^n$ 上的标准高斯测度，$\Phi(a) \coloneqq \frac{1}{\sqrt{2\pi}}\int_{-\infty}^a e^{-s^2/2}\,\mathrm{d} s$。对任意 Borel 集 $A\subseteq{\mathbb{R}}^n$，若 $\gamma_n(A)=\Phi(a)$，则其欧氏 $t$-邻域 $A_t \coloneqq \{x\in{\mathbb{R}}^n : \mathrm{dist}_2(x,A)\le t\}$ 满足
>
> $$
> \gamma_n(A_t) \ge \Phi(a + t),
> $$
>
>   当且仅当 $A$ 为**半空间** $\{x\in{\mathbb{R}}^n : \langle u,x\rangle \le a\}$（$\|u\|_2=1$）时取等。特别地，若 $f:{\mathbb{R}}^n\to{\mathbb{R}}$ 为 $L$-Lipschitz 函数（$|f(x)-f(y)|\le L\|x-y\|_2$），$Z\sim\mathcal{N}(0,I_n)$，记 $M_f$ 为 $f(Z)$ 的中位数，则对一切 $t\ge 0$ 有
>
> $$
> \mathbb{P}\bigl(f(Z) - M_f \ge t\bigr) \le \exp\!\left(-\frac{t^2}{2L^2}\right)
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
> \mu(E)\,\mathbb{P}\bigl(d_T(X, E) \ge t\bigr) \le \exp\!\left(-\frac{t^2}{4}\right).
> $$
>
>   由此立得：任意凸的 $L$-Lipschitz 函数 $f:[0,1]^n\to{\mathbb{R}}$ 在独立随机向量 $X\in[0,1]^n$ 上满足无维数依赖的亚高斯集中 $\mathbb{P}(|f(X)-M_f|\ge t)\le 4 e^{-t^2/(4L^2)}$。

**高斯等周推导出 Lipschitz 集中的完整论证.** 设 $f:{\mathbb{R}}^n\to{\mathbb{R}}$ 为 $L$-Lipschitz 函数，$M_f$ 为中位数，令集合 $A \coloneqq \{x\in{\mathbb{R}}^n : f(x)\le M_f\}$，则 $\gamma_n(A)\ge \frac{1}{2} = \Phi(0)$。对任意 $t>0$，若 $x\in A_{t/L}$，即存在 $y\in A$ 使 $\|x-y\|_2 \le t/L$，则由 Lipschitz 性必有 $f(x) \le f(y) + L\|x-y\|_2 \le M_f + t$。于是 $\{f(Z) > M_f + t\} \subseteq (A_{t/L})^c$。应用高斯等周不等式并利用标准高斯尾界 $1-\Phi(u) \le e^{-u^2/2}$（$u\ge 0$）：

$$
\mathbb{P}\bigl(f(Z) - M_f > t\bigr)
  \le 1 - \gamma_n(A_{t/L})
  \le 1 - \Phi(t/L)
  \le \exp\!\left(-\frac{t^2}{2L^2}\right).
$$

对 $-f$ 重复同样论证即得下尾界。此论证揭示了高维测度集中的几何本质：只依赖空间的等周性质与函数的 Lipschitz 模，与维数 $n$ 完全无关。 $\blacksquare$

#### 例 15.5（反例一：重尾分布无亚指数尾）

设 Pareto 变量 $X\ge 1$ 满足尾概率 $\mathbb{P}(X > t) = t^{-\alpha}$（$\alpha > 2$），则均值 $\mu = \frac{\alpha}{\alpha-1}$ 与方差均有限；但对任意 $\lambda > 0$，由于 $e^{\lambda x} x^{-\alpha-1} \to +\infty$（$x\to\infty$），矩母函数 $\mathbb{E}[e^{\lambda(X-\mu)}] \equiv +\infty$。此时指数矩法完全失效，独立和 $\sum_{i=1}^n(X_i-\mu)$ 的远尾仅按多项式阶 $n t^{-\alpha}$ 衰减而非指数衰减，单个极端样本即可主导整批样本均值。

#### 例 15.6（反例二：高维立方体体积集中于角点）

考察 $d$ 维立方体 $Q_d = [-1,1]^d$ 与其内切单位球 $B_2^d$。由体积比公式与 Stirling 近似，

$$
\frac{\mathrm{Vol}(B_2^d)}{\mathrm{Vol}(Q_d)}
  = \frac{\pi^{d/2}}{2^d\,\Gamma(d/2 + 1)}
  \sim \frac{1}{\sqrt{\pi d}}\left(\frac{\pi e}{2 d}\right)^{d/2} \xrightarrow{d\to\infty} 0
$$

呈超指数衰减（当 $d=10$ 时已不足 $0.25\%$）。同时，若 $U\sim\mathrm{Unif}(Q_d)$，则 $\mathbb{E}[\|U\|_2^2] = d/3$，而 $\|U\|_2^2 = \sum_{i=1}^d U_i^2$ 经 Hoeffding 界高度集中于 $d/3 \pm O(\sqrt{d})$，半径约为 $\sqrt{d/3}\gg 1$——高维立方体几乎全部体积都集中在远离内切球的细长角点区域。

## 15.2 矩阵 Bernstein、Johnson–Lindenstrauss 引理与 Count-Sketch

当随机加项从标量升维为互不对易的 $d\times d$ 随机对称矩阵时，核心障碍在于非对易性破坏了指数分解：$e^{A+B} \neq e^A e^B$，标量指数矩法的独立乘积步骤直接中断。突破口来自矩阵分析中的 Lieb 凹性定理。

> [!IMPORTANT] 引理 15.7（Lieb 凹性定理与矩阵累积量次可加性）
> 对任意固定 $d\times d$ 实对称矩阵 $H$，映射 $A \mapsto \operatorname{Tr}\exp(H + \ln A)$ 在对称正定矩阵锥 $\mathbb{S}_{++}^d$ 上是凹函数。由此，对任意有限个相互独立的 $d\times d$ 随机对称矩阵 $X_1,\dots,X_n$，成立矩阵累积量主界：
>
> $$
> \mathbb{E}\operatorname{Tr}\exp\!\left(\sum_{k=1}^n X_k\right)
>   \le \operatorname{Tr}\exp\!\left(\sum_{k=1}^n \ln \mathbb{E}\bigl[e^{X_k}\bigr]\right). \tag{15.3}
> $$

**证明.** 承认 Lieb 凹性，对 $n$ 逐次取条件期望与 Jensen 不等式即可推出 (15.3)。令 $H_{n-1} \coloneqq \sum_{k=1}^{n-1} X_k$，在给定 $(X_1,\dots,X_{n-1})$ 下，因 $X_n$ 独立于 $H_{n-1}$ 且 $A_n \coloneqq e^{X_n}\succ 0$，应用 Lieb 凹性与 Jensen 不等式得

$$
\mathbb{E}_{X_n}\!\left[\operatorname{Tr}\exp(H_{n-1} + X_n)\right]
  = \mathbb{E}_{X_n}\!\left[\operatorname{Tr}\exp(H_{n-1} + \ln A_n)\right]
  \le \operatorname{Tr}\exp\!\left(H_{n-1} + \ln \mathbb{E}[e^{X_n}]\right).
$$

现令确定性矩阵 $C_n \coloneqq \ln\mathbb{E}[e^{X_n}]$，将 $H_{n-1}+C_n$ 拆为 $H_{n-2}+C_n + X_{n-1}$ 并对 $X_{n-1}$ 重复上述步骤；自 $k=n$ 逆向归纳至 $k=1$，即得 (15.3)。 $\blacksquare$

有了主界 (15.3)，标量 Bernstein 的整套代数论证几乎可直接推广至矩阵算子范数空间（矩阵对数 $\ln$ 的算子单调性保证 $0\prec A\preceq B \implies \ln A\preceq \ln B$，进而 $\operatorname{Tr}\exp$ 保序）。

> [!IMPORTANT] 定理 15.8（矩阵 Bernstein 不等式）
> 设 $X_1,\dots,X_n\in{\mathbb{R}}^{d\times d}$ 为相互独立的零均值对称随机矩阵，满足一致**算子范数**界 $\|X_k\|_{\mathrm{op}}\le L$，定义矩阵方差统计量
>
> $$
> v \coloneqq \left\|\sum_{k=1}^n \mathbb{E}[X_k^2]\right\|_{\mathrm{op}}.
> $$
>
> 则对一切 $t\ge 0$ 成立
>
> $$
> \mathbb{P}\!\left(\left\|\sum_{k=1}^n X_k\right\|_{\mathrm{op}} \ge t\right)
>   \le 2d\,\exp\!\left(-\frac{t^2 / 2}{v + L t / 3}\right). \tag{15.4}
> $$
>
> （对 $d_1\times d_2$ 矩形矩阵，经 Hermitian 扩张 $\bigl(\begin{smallmatrix} 0 & X_k \\ X_k^T & 0 \end{smallmatrix}\bigr)$ 可得相同形式，前置因子换为 $d_1+d_2$，方差换为 $\max\bigl(\|\sum\mathbb{E}[X_k X_k^T]\|_{\mathrm{op}},\|\sum\mathbb{E}[X_k^T X_k]\|_{\mathrm{op}}\bigr)$。）

**证明.** 先控制最大特征值 $\lambda_{\max}(Z)$（$Z\coloneqq\sum_{k=1}^n X_k$）。对任意 $\theta > 0$，因 $e^{\theta Z}\succ 0$，有 $\mathbf{1}_{\{\lambda_{\max}(Z)\ge t\}} e^{\theta t} \le e^{\theta \lambda_{\max}(Z)} \le \operatorname{Tr}(e^{\theta Z})$。取期望并套用引理 15.7：

$$
\mathbb{P}\bigl(\lambda_{\max}(Z)\ge t\bigr)
  \le e^{-\theta t}\,\mathbb{E}\operatorname{Tr}\exp(\theta Z)
  \le e^{-\theta t}\,\operatorname{Tr}\exp\!\left(\sum_{k=1}^n \ln\mathbb{E}[e^{\theta X_k}]\right).
$$

在标量区间 $[-L, L]$ 上，对任意 $0 < \theta < 3/L$，由 $k!\ge 2\cdot 3^{k-2}$ 仍有确定性不等式 $e^{\theta x} \le 1 + \theta x + \frac{\theta^2 x^2}{2(1-\theta L/3)}$。由于 $X_k$ 对称且特征值全落于 $[-L,L]$，谱函数演算将该不等式提升为 Loewner 半正定序，取期望（利用 $\mathbb{E}[X_k]=0$ 与 $I + A \preceq e^A$）得

$$
\mathbb{E}[e^{\theta X_k}]
  \preceq I + \frac{\theta^2}{2(1 - \theta L/3)}\,\mathbb{E}[X_k^2]
  \preceq \exp\!\left(\frac{\theta^2}{2(1 - \theta L/3)}\,\mathbb{E}[X_k^2]\right).
$$

利用矩阵对数与 $\operatorname{Tr}\exp$ 的算子单调性，得

$$
\begin{aligned}
\operatorname{Tr}\exp\!\left(\sum_{k=1}^n \ln\mathbb{E}[e^{\theta X_k}]\right)
  &\le \operatorname{Tr}\exp\!\left(\frac{\theta^2}{2(1 - \theta L/3)}\sum_{k=1}^n \mathbb{E}[X_k^2]\right) \\
  &\le d\,\exp\!\left(\frac{\theta^2 v}{2(1 - \theta L/3)}\right).
\end{aligned}
$$

选取最优参数 $\theta = \frac{t}{v + Lt/3} \in (0, 3/L)$ 即得 $\mathbb{P}(\lambda_{\max}(Z)\ge t) \le d\exp\!\bigl(-\frac{t^2/2}{v+Lt/3}\bigr)$。对 $-Z$ 重复同法并取并界即证 (15.4)。 $\blacksquare$

对比定理 15.2 与 (15.4) 可见，从标量到矩阵的全部代价仅浓缩为前置维数因子 $d$（等价于在有效偏差中多出一个 $\sqrt{\ln d}$ 因子）以及将标量方差换为矩阵平方和的算子范数 $v$。表 15.1 汇总了本章五类核心集中不等式的适用前提与衰减标度。




**表 15.1：五类核心集中不等式的适用假设、关键参数与尾概率标度对比**


| 不等式 | 核心前提 | 上尾界标度（偏差 $t>0$） |
| --- | --- | --- |
| Hoeffding | 独立有界 $X_i\in[a_i,b_i]$ | $\exp\bigl(-2t^2/\sum(b_i-a_i)^2\bigr)$ |
| Bernstein | 独立 $\|X_i\|\le M$，方差和 $v$ | $\exp\bigl(-t^2/(2v+2Mt/3)\bigr)$ |
| McDiarmid | 独立坐标，有界差分 $c_i$ | $\exp\bigl(-2t^2/\sum c_i^2\bigr)$ |
| 高斯等周 | $Z\sim\mathcal{N}(0,I_n)$，$L$-Lipschitz | $\exp\bigl(-t^2/(2L^2)\bigr)$（无维数依赖） |
| 矩阵 Bernstein | 独立对称阵 $\\|X_k\\|_{\mathrm{op}}\le L$ | $2d\exp\bigl(-t^2/(2v+2Lt/3)\bigr)$ |

随机矩阵的另一重要性质是近似保距降维：将任意 $N$ 个高维点线性投影到 $O(\varepsilon^{-2}\ln N)$ 维的随机子空间，可以高概率同时保持所有 $\binom{N}{2}$ 对欧氏距离，且投影维数与原始环境维数 $d$ 无关。

> [!IMPORTANT] 定理 15.9（Johnson–Lindenstrauss 随机投影引理）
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
>   \le (1 + \varepsilon)\|x_i - x_j\|_2^2. \tag{15.5}
> $$

**证明.** 对任意非零向量 $u\in{\mathbb{R}}^d$，记随机变量 $Y \coloneqq k\frac{\|Gu\|_2^2}{\|u\|_2^2}$。因为 $Gu$ 的第 $r$ 个分量 $\langle g_r, u\rangle$（$g_r\sim\mathcal{N}(0, \frac{1}{k}I_d)$）服从 $\mathcal{N}(0, \|u\|_2^2/k)$ 且各行独立，故 $Y = \sum_{r=1}^k Z_r^2 \sim \chi_k^2$（$Z_r\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,1)$）。对任意 $\lambda < \frac{1}{2}$，直接计算高斯积分得精确矩母函数

$$
\mathbb{E}[e^{\lambda Z_1^2}]
  = \frac{1}{\sqrt{2\pi}}\int_{-\infty}^{\infty} e^{-(1-2\lambda)z^2/2}\,\mathrm{d} z
  = (1 - 2\lambda)^{-1/2},
$$

从而 $\mathbb{E}[e^{\lambda Y}] = (1 - 2\lambda)^{-k/2}$。

对上尾 $\mathbb{P}(Y \ge (1+\varepsilon)k)$，应用 Chernoff 界并取最优 $\lambda = \frac{\varepsilon}{2(1+\varepsilon)}\in(0,\frac{1}{2})$：

$$
\mathbb{P}\bigl(Y \ge (1+\varepsilon)k\bigr)
  \le e^{-\lambda(1+\varepsilon)k}(1-2\lambda)^{-k/2}
  = \exp\!\left(-\frac{k}{2}\bigl(\varepsilon - \ln(1+\varepsilon)\bigr)\right).
$$

因 $\varepsilon\in(0,1)$，积分估计给出 $\varepsilon - \ln(1+\varepsilon) = \int_0^\varepsilon \frac{s}{1+s}\,\mathrm{d} s \ge \int_0^\varepsilon \frac{s}{2}\,\mathrm{d} s = \frac{\varepsilon^2}{4}$，故上尾至多为 $e^{-k\varepsilon^2/8}$。

对下尾 $\mathbb{P}(Y \le (1-\varepsilon)k)$，对 $-Y$ 应用 Chernoff 界并取 $\lambda = -\frac{\varepsilon}{2(1-\varepsilon)} < 0$：

$$
\mathbb{P}\bigl(Y \le (1-\varepsilon)k\bigr)
  \le \exp\!\left(-\frac{k}{2}\bigl(-\varepsilon - \ln(1-\varepsilon)\bigr)\right).
$$

同理 $-\varepsilon - \ln(1-\varepsilon) = \int_0^\varepsilon \frac{s}{1-s}\,\mathrm{d} s \ge \int_0^\varepsilon s\,\mathrm{d} s = \frac{\varepsilon^2}{2} > \frac{\varepsilon^2}{4}$，故下尾亦至多为 $e^{-k\varepsilon^2/8}$。合并双侧得单个向量的失真概率不超过 $2e^{-k\varepsilon^2/8}$。最后对全部 $\binom{N}{2} = \frac{N(N-1)}{2} < \frac{N^2}{2}$ 个差向量 $u = x_i - x_j$ 应用**并界**（union bound），总失败概率严格小于

$$
\frac{N^2}{2}\cdot 2 e^{-k\varepsilon^2/8} = N^2 e^{-k\varepsilon^2/8} \le \delta,
$$

当且仅当 $k \ge \frac{8}{\varepsilon^2}\ln(N^2/\delta)$ 时成立。 $\blacksquare$

稠密高斯投影 $Gx$ 需 $O(kd)$ 次乘法；在流式大数据与稀疏特征场景下，**Count-Sketch** 以每列仅一个非零元的超稀疏随机矩阵实现 $O(\mathrm{nnz}(x))$ 线性时间压缩。

> [!IMPORTANT] 命题 15.10（Count-Sketch 的无偏性与碰撞方差界）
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
  = \sum_{j\neq i} \mathbb{P}\bigl(h(j)=h(i)\bigr)\,x_j^2
  = \frac{1}{b}\sum_{j\neq i} x_j^2.
$$

(2) 同理 $\langle Sx, Sz\rangle - \langle x,z\rangle = \sum_{j\neq k} \mathbf{1}_{\{h(j)=h(k)\}} s_j s_k x_j z_k$。四重独立下，平方展开中唯有配对 $\{j',k'\}=\{j,k\}$ 非零，贡献 $\frac{1}{b}\sum_{j\neq k}(x_j^2 z_k^2 + x_j z_j x_k z_k) \le \frac{1}{b}(\|x\|_2^2\|z\|_2^2 + \langle x,z\rangle^2)$，由 Cauchy–Schwarz 不等式即证。 $\blacksquare$

## 15.3 随机矩阵谱极限：Wigner 半圆律、MP 律与奇异值界

当随机矩阵维数 $d\to\infty$ 时，其全体特征值作为一个整体呈现确定性的极限分布规律，称为随机矩阵谱的普适性。

> [!NOTE] 定义 15.11（经验谱分布与 Wigner 随机矩阵）
> 设 $A\in{\mathbb{R}}^{d\times d}$ 为实对称矩阵，特征值为 $\lambda_1(A)\ge\cdots\ge\lambda_d(A)$。定义其**经验谱分布**（ESD）与第 $p$ 阶归一化谱矩为
>
> $$
> \mu_A \coloneqq \frac{1}{d}\sum_{j=1}^d \delta_{\lambda_j(A)},
>   \qquad
>   m_p(A) \coloneqq \int_{\mathbb{R}} x^p\,\mathrm{d}\mu_A(x) = \frac{1}{d}\operatorname{Tr}(A^p).
> $$
>
> 若实对称矩阵 $W_d = (W_{ij})$ 的上三角元素 $\{W_{ij}: 1\le i\le j\le d\}$ 相互独立、均值为 $0$、非对角方差为 $1$（对角方差一致有界），称 $H_d \coloneqq \frac{1}{\sqrt{d}} W_d$ 为归一化 **Wigner 随机矩阵**。

> [!IMPORTANT] 定理 15.12（Wigner 半圆律（矩法与 Catalan 非交叉配对证明））
> 设归一化 Wigner 矩阵 $H_d = W_d/\sqrt{d}$ 的各阶矩一致有界（$\sup_{i,j,d}\mathbb{E}[|W_{ij}|^p]\le M_p<\infty$）。则对任意非负整数 $p$，期望谱矩收敛至 Catalan 序列：
>
> $$
> \lim_{d\to\infty}\frac{1}{d}\mathbb{E}\operatorname{Tr}(H_d^p)
>   = \begin{cases}
>       0, & p \text{ 为奇数}, \\[3pt]
>       C_k \coloneqq \dfrac{1}{k+1}\dbinom{2k}{k}, & p = 2k \text{ 为偶数}.
>     \end{cases} \tag{15.6}
> $$
>
> 由此期望经验谱分布 $\mathbb{E}\mu_{H_d}$ 弱收敛至支集在 $[-2,2]$ 上的 **Wigner 半圆律**：
>
> $$
> \rho_{\mathrm{sc}}(x) = \frac{1}{2\pi}\sqrt{4 - x^2}\,\mathbf{1}_{[-2,2]}(x).
> $$

**证明.** 将归一化 $p$ 阶迹展开为完全图 $K_d$ 上全部长度为 $p$ 的有向闭路 $\mathbf{i}=(i_1,i_2,\dots,i_p,i_{p+1}=i_1)$ 的和：

$$
\frac{1}{d}\mathbb{E}\operatorname{Tr}(H_d^p)
  = d^{-1 - p/2} \sum_{i_1,\dots,i_p=1}^d \mathbb{E}\bigl[W_{i_1 i_2} W_{i_2 i_3}\cdots W_{i_p i_1}\bigr].
$$

对每条闭路 $\mathbf{i}$，记其经过的不同顶点集合为 $V(\mathbf{i})$（基数 $v$），经过的不同无向边集合为 $E(\mathbf{i})$（基数 $e$），构成的连通子图为 $G(\mathbf{i})=(V(\mathbf{i}),E(\mathbf{i}))$。

1. **孤边消去与顶点上界**：若某条无向边在闭路中仅被遍历 $1$ 次，由上三角元素独立性与零均值，该项期望恒为 $0$。故所有非零贡献的闭路必使每条边至少经过 $2$ 次，从而 $e \le \lfloor p/2\rfloor$。又因为 $G(\mathbf{i})$ 是连通图，必满足 $v \le e + 1 \le \lfloor p/2\rfloor + 1$。
2. **奇数阶与退化偶数阶归零**：同构类相同的闭路总数随 $d$ 增长阶恰为 $d(d-1)\cdots(d-v+1) = d^v(1+O(d^{-1}))$，且每项期望一致有界于 $M_p$。当 $p$ 为奇数时，$v \le \frac{p+1}{2} < 1 + \frac{p}{2}$，故每类贡献均为 $O(d^{-1/2})\to 0$。当 $p=2k$ 为偶数时，若 $v\le k$ 则贡献为 $O(d^{-1})\to 0$。
3. **双遍历树与 Catalan 计数**：唯一在 $d\to\infty$ 下存活的主项满足 $v = k+1$ 且 $e = k$。含 $k+1$ 个顶点与 $k$ 条边的连通图必为**树**，且长度 $2k$ 的闭路必须恰将树的每条边正反各走一次（恰有 $k$ 次“离开树根的发现步”与 $k$ 次“回溯步”，且任一前缀中发现步不少于回溯步）。这与长度为 $2k$ 的 Dyck 路径（等价于 $2k$ 个点的非交叉配对，卷五·第 1 章）一一对应，总数恰为第 $k$ 个 Catalan 数 $C_k = \frac{1}{k+1}\binom{2k}{k}$。每棵有根平面树对应 $d(d-1)\cdots(d-k)=d^{k+1}(1+o(1))$ 种顶点标号，且每条非对角树边恰出现两次贡献因子 $\mathbb{E}[W_{ab}^2]=1$，故主项极限精确为 $C_k$。
4. **半圆密度验证**：令 $x = 2\cos\theta$，直接积分即得半圆律的偶阶矩

$$
\frac{1}{2\pi}\int_{-2}^2 x^{2k}\sqrt{4-x^2}\,\mathrm{d} x
    = \frac{2^{2k+2}}{\pi}\int_0^{\pi/2} \cos^{2k}\theta\sin^2\theta\,\mathrm{d}\theta
    = C_k,
$$

  奇阶矩因奇偶性为 $0$。因 $\rho_{\mathrm{sc}}$ 支集紧致于 $[-2,2]$，其由全体矩唯一决定，故矩收敛推出弱收敛。 $\blacksquare$

将同样矩法与 Stieltjes 变换推广至 Wishart 型样本协方差矩阵，即得开篇直观所揭示的 Marchenko–Pastur 定律。

> [!IMPORTANT] 定理 15.13（样本协方差的 Marchenko–Pastur 律）
> 设 $X\in{\mathbb{R}}^{d\times n}$ 的元素独立同分布、均值 $0$、方差 $1$ 且四阶矩有限。当 $d,n\to\infty$ 且纵横比 $d/n \to c\in(0,\infty)$ 时，样本协方差 $S_n \coloneqq \frac{1}{n} X X^T$ 的经验谱分布几乎必然弱收敛至 **Marchenko–Pastur 分布**
>
> $$
> \mu_{\mathrm{MP},c}(\mathrm{d} x)
>   = \max\!\left(0,\, 1 - \frac{1}{c}\right)\delta_0(\mathrm{d} x)
>     + \frac{\sqrt{(\lambda_+ - x)(x - \lambda_-)}}{2\pi c x}\,
>       \mathbf{1}_{[\lambda_-,\lambda_+]}(x)\,\mathrm{d} x, \tag{15.7}
> $$
>
> 其中连续谱支集端点为 $\lambda_\pm \coloneqq (1 \pm \sqrt{c})^2$。其前两阶矩精确为 $m_1 = 1$ 与 $m_2 = 1 + c$。当 $c>1$（高维小样本 $d>n$）时，矩阵秩至多为 $n$，恰有比例 $1-1/c$ 的特征值堆积在零点。

经验谱分布的弱收敛刻画“主体特征值”的宏观密度，却无法阻止少数几个离群特征值偏离支集。要获得有限样本下全部奇异值的非渐近高概率控制，标准工具是 $\varepsilon$-网覆盖与并界。

> [!IMPORTANT] 定理 15.14（$\varepsilon$-网方法与亚高斯随机矩阵的非渐近奇异值界）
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
>     \le \sqrt{m} + C K^2(\sqrt{n} + t). \tag{15.8}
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

令 $M = \frac{1}{m}A^T A - I_n$ 并取 $\varepsilon = 1/4$（此时 $|\mathcal{N}_{1/4}|\le 9^n$ 且因子 $\frac{1}{1-2\varepsilon}=2$）。对每个固定 $x\in\mathcal{N}_{1/4}$，$\langle Mx,x\rangle = \frac{1}{m}\sum_{i=1}^m (\langle a_i,x\rangle^2 - 1)$ 为独立零均值次指数变量之和，应用次指数 Bernstein 界并对至多 $9^n$ 个网点取并界，即得高概率界 $\|\frac{1}{m}A^T A - I_n\|_{\mathrm{op}} \le \max(\delta,\delta^2)$（$\delta = C K^2(\sqrt{n/m}+t/\sqrt{m})$）；由 $|z-1|\le\max(|z^2-1|, |z^2-1|^{1/2})$（$z\ge 0$）立即化为 (15.8)。 $\blacksquare$

#### 例 15.15（四步闭路核算半圆律第四矩与 Catalan 数 $C_2=2$）

对归一化 Wigner 阵 $H_d = W_d/\sqrt{d}$，展开 $m_4 = \frac{1}{d^3}\sum_{i,j,k,l}\mathbb{E}[W_{ij}W_{jk}W_{kl}W_{li}]$。孤边必消去，故闭路 $i\to j\to k\to l\to i$ 至多含 $2$ 条不同无向边与 $3$ 个不同顶点。仅访问 $1$ 或 $2$ 个顶点的项总数仅 $O(d^2)$，除以 $d^3$ 后归零；访问 $3$ 个不同顶点时，两条树边各走两趟，唯有两类非交叉回返方式：$i=k$（$i\to j\to i\to l\to i$）或 $j=l$（$i\to j\to k\to j\to i$），每类各有 $d(d-1)(d-2)$ 种标号且每项期望恰为 $1$，故 $m_4 \to 2 = C_2$。

> [!WARNING] 经验谱直方图的盲区：弱收敛无法屏蔽离群特征值
> 设真实协方差为带秩-$1$ 尖峰的 $\Sigma = I_d + \theta e_1 e_1^T$（$\theta > 0$）。当 $d,n\to\infty$ 且 $d/n\to c$ 时，单个特征值对经验测度 $\mu_{\widehat{\Sigma}_n}$ 仅贡献 $1/d\to 0$ 的质量，因此无论 $\theta$ 多大，直方图主体始终贴合 Marchenko–Pastur 密度 (15.7)。然而著名的 Baik–Ben Arous–Péché（BBP）相变表明：一旦信噪比越过临界阈值 $\theta > \sqrt{c}$，最大样本特征值便脱离连续谱边缘 $\lambda_+=(1+\sqrt{c})^2$，跃迁至离群位置 $(1+\theta)(1+c/\theta)$。因此不能仅凭谱直方图吻合推断极值特征值受控，必须辅以矩阵 Bernstein 或 $\varepsilon$-网非渐近极值界。

## 15.4 数值镜像：Wigner/MP 谱拟合、JL 保距与矩阵 Bernstein 验证

本节以纯 Python（NumPy，固定随机种子）完成四合一高维概率与随机矩阵实验：

1. **Wigner 半圆律**：在 $d=600$ 对称 Rademacher Wigner 矩阵（非高斯普适验证）上核对 $2,4$ 阶谱矩（理论 $C_1=1, C_2=2$）及直方图与半圆密度的 $L^1$ 误差；
2. **Marchenko–Pastur 律**：分别检验良态纵横比 $c=1/4$（$d=200,n=800$）与秩亏高维情形 $c=4$（$d=400,n=100$，零特征值原子质量 $0.75$）的谱边缘与理论密度拟合；
3. **JL 随机降维保距**：将 $N=100$ 个 $800$ 维向量高斯投影至 $k=250$ 与 $k=500$ 维，验证最大相对平方距离畸变随 $k^{-1/2}$ 收缩；
4. **矩阵 Bernstein 尾界检验**：对 $n=400$ 个独立有界对称随机矩阵 $X_k = \frac{1}{n}(v_k v_k^T - I_d)$（$v_k\in\{\pm 1\}^d, d=20$）作 $400$ 次蒙特卡洛重复，检验经验尾概率严格受控于定理 15.8 的理论解析界。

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
> 1. **组合与数值线代接口**：Wigner 半圆律的矩法证明直接调用卷五·第 1 章的 Catalan 非交叉计数；JL 引理与 Count-Sketch 构成本卷第 4 章随机草图最小二乘与低秩逼近（Randomized SVD）的理论核心，而 $\varepsilon$-网将有限点保距无缝提升至整个子空间嵌入。
> 2. **采样与传输接口**：高斯等周不等式与 Talagrand 传输熵不等式（$W_2^2 \le 2\mathrm{KL}$）将在第 16 章的对数 Sobolev 不等式与第 17 章最优传输几何中深化为 Ricci 曲率下界（Bakry–Émery 判据）的统一框架。
> 3. **统计学习与深度学习接口**：Hoeffding、Bernstein 与 McDiarmid 不等式是第 18–19 章 Rademacher 复杂度泛化界与极小极大估计下界的基本模块；Marchenko–Pastur 律则直接刻画第 20 章宽神经网络经验神经正切核（NTK）与随机特征回归中的双下降（double descent）奇点 $c=1$。

## 本章习题

1. **15.1** **[基础]**  设 $X_1,\dots,X_{1000}$ 独立同分布于 $\mathrm{Bernoulli}(0.01)$，总次数 $S=\sum_{i=1}^{1000} X_i$ 的均值为 $10$、方差为 $9.9$。分别用 Hoeffding 不等式 (15.1) 与 Bernstein 不等式 (15.2) 计算单侧偏差概率 $\mathbb{P}(S - 10 \ge 15)$ 的上界，并定量解释小方差情形下 Bernstein 界为何比 Hoeffding 界锐利数个数量级。
2. **15.2** **[基础]**  对 $d$ 维立方体 $Q_d=[-1,1]^d$ 与随机向量 $U\sim\mathrm{Unif}(Q_d)$：（a）利用精确体积公式与 Stirling 近似 $\Gamma(k+1)\sim\sqrt{2\pi k}(k/e)^k$ 验证当 $d=2m$ 为偶数时 $\mathrm{Vol}(B_2^d)/\mathrm{Vol}(Q_d) \sim (\pi d)^{-1/2}(\frac{\pi e}{2d})^{d/2}$；（b）证明对任意 $\varepsilon\in(0,1)$，$\mathbb{P}\bigl(\bigl|\frac{1}{d}\|U\|_2^2 - \frac{1}{3}\bigr| \ge \varepsilon\bigr) \le 2 e^{-2 d\varepsilon^2}$ 且 $\mathbb{P}(\max_{1\le i\le d}|U_i| \le 1 - \frac{\ln d}{d}) \le d^{-1}$。
3. **15.3** **[进阶]**  （a）解释为何任意降维线性映射 $G:{\mathbb{R}}^d\to{\mathbb{R}}^k$（$k<d$）都不可能同时保持 ${\mathbb{R}}^d$ 中*所有*向量的长度；（b）利用定理 15.14 的 $\varepsilon$-网结论与定理 15.9 的单向量保距界，证明对任意固定的 $r$ 维线性子空间 $V\subseteq{\mathbb{R}}^d$，只要高斯投影维数 $k = O\bigl(\varepsilon^{-2}(r + \ln(1/\delta))\bigr)$，便以至少 $1-\delta$ 的概率同时对*所有* $v\in V$ 成立 $(1-\varepsilon)\|v\|_2^2 \le \|Gv\|_2^2 \le (1+\varepsilon)\|v\|_2^2$（子空间嵌入）。
4. **15.4** **[进阶]**  结合命题 15.10 的单桶 Count-Sketch 碰撞方差 $\operatorname{Var}(\widehat{x}_i)=R^2/b$（记 $R^2 \coloneqq \sum_{j\neq i} x_j^2$）：（a）用 Chebyshev 不等式证明单张草图表满足 $\mathbb{P}(|\widehat{x}_i - x_i| \ge 2R/\sqrt{b}) \le \frac{1}{4}$；（b）独立构造 $m=5$ 张草图并取中位数 $\widetilde{x}_i = \mathrm{median}(\widehat{x}_i^{(1)},\dots,\widehat{x}_i^{(5)})$，精确计算其失败概率上界 $\frac{53}{512}$；（c）对一般 $m$，用 Chernoff/Hoeffding 界证明取 $m = O(\ln(1/\delta))$ 即可将失败概率压至 $\delta$ 以下。
5. **15.5** **[挑战]**  设 $X\in{\mathbb{R}}^{d\times n}$ 的元素独立同分布于 $\mathcal{N}(0,1)$，样本协方差矩阵为 $S = \frac{1}{n} X X^T$。直接展开迹 $\operatorname{Tr}(S^2)$ 并精确计算有限样本期望归一化二阶谱矩

$$
\frac{1}{d}\mathbb{E}[\operatorname{Tr}(S^2)] = 1 + \frac{d + 1}{n},
$$

  指出其与定理 15.13 渐近极限 $1+c$（$c=d/n$）相差的精确 $O(1/n)$ 有限样本修正项。
6. **15.6** **[编程]**  编写自包含 Python 程序复现尖峰协方差矩阵 $\Sigma = I_d + \theta e_1 e_1^T$ 上的 BBP 相变（取 $d=200, n=800$，故 $c=0.25$，临界阈值 $\theta_c = \sqrt{c} = 0.5$，MP 连续谱右端点 $\lambda_+ = 2.25$）：对亚临界 $\theta=0.2$ 与超临界 $\theta=2.0$ 分别抽样计算样本协方差特征值，输出最大特征值 $\lambda_1$ 与理论 BBP 极限 $(1+\theta)(1+c/\theta)$、前 $1$ 阶主成分与真尖峰方向 $e_1$ 的余弦平方 $|\langle \widehat{v}_1, e_1\rangle|^2$（理论值 $\frac{1-c/\theta^2}{1+c/\theta}$），并检验主体特征值（除去最大者）的直方图仍与 MP 密度吻合。
