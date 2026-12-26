# 第 19 章 动力系统与遍历论进阶：复动力、热力学形式与齐性/Teichmüller 动力

> [!TIP] 从单条轨道走向统计平衡、全纯分形与模空间重整化
> 第 14 章围绕单个微分方程的平衡点、极限环、双曲不变流形与 Smale 马蹄展开；本章转向**全局统计行为、复解析迭代与模空间重整化**三条现代主线：
>
> - **遍历论与熵同构**：放弃逐点预测混沌轨道，转而研究保测变换 $T : (X, \mathcal{B}, \mu) \to (X, \mathcal{B}, \mu)$ 的时间平均与空间平均一致性（Birkhoff 定理）、混合谱、Kolmogorov–Sinai 熵、Ornstein 同构定理以及 Furstenberg 多重遍历在加性组合中的桥接。
> - **热力学形式与复动力**：在符号移位与双曲扩张映射上，引入统计物理的拓扑压 $P(\phi)$、平衡态与 Ruelle–Perron–Frobenius 转移算子，用主特征函数与对偶特征测度构造 Gibbs 测度；在 Riemann 球面 $\widehat{\mathbb{C}}$ 上，Montel 正规族定理将有理函数动力切分为稳定 Fatou 集与混沌 Julia 集，并由 Mandelbrot 集统一参数空间分岔。
> - **齐性空间与 Teichmüller 动力**：通过阿贝尔微分的平坦度量将高亏格曲面上的测地流转化为 $\mathrm{SL}(2, \mathbb{R})$ 在模空间层（stratum）上的重整化流，并经由区间交换变换（IET）与 Rauzy–Veech 诱导连接 Lyapunov 指数谱与 Masur–Veech 唯一遍历性。

## 19.1 保测遍历论、熵理论、Ornstein 同构与 Furstenberg 桥接

### 19.1.1 Birkhoff 逐点遍历定理与混合层级

> [!NOTE] 定义 19.1（保测系统、遍历性与混合谱）
> 设 $(X, \mathcal{B}, \mu)$ 为概率空间，$T : X \to X$ 为可测映射。若对一切 $A \in \mathcal{B}$ 皆有 $\mu(T^{-1}A) = \mu(A)$，称 $(X, \mathcal{B}, \mu, T)$ 为**保测动力系统**（MPS），并记 Koopman 算子 $U_T f \coloneqq f \circ T$（它是 $L^2(\mu)$ 上的等距算子）。定义以下递增的统计混合层级：
>
> 1. **遍历**（ergodic）：若 $T^{-1}A = A$（或 $\mu(T^{-1}A \triangle A) = 0$），则 $\mu(A) \in \{0, 1\}$；
> 2. **弱混合**（weakly mixing）：对一切 $A, B \in \mathcal{B}$，$\lim_{N\to\infty}\frac{1}{N}\sum_{n=0}^{N-1} |\mu(A \cap T^{-n}B) - \mu(A)\mu(B)| = 0$；
> 3. **强混合**（strongly mixing）：对一切 $A, B \in \mathcal{B}$，$\lim_{n\to\infty}\mu(A \cap T^{-n}B) = \mu(A)\mu(B)$。

在 Koopman 算子视角下（衔接第 12 章 Hilbert 空间谱论），$T$ 遍历等价于 $1$ 是 $U_T$ 在 $L^2(\mu)$ 上的单重特征值（不动子空间仅含常值函数）；弱混合等价于 $U_T$ 在正交补 $L^2_0(\mu) = \{f \in L^2(\mu) \mid \int f\,\mathrm{d}\mu = 0\}$ 上无特征值（可逆时即纯连续谱）。

> [!IMPORTANT] 定理 19.2（von Neumann 平均与 Birkhoff 逐点遍历定理）
> 设 $(X, \mathcal{B}, \mu, T)$ 为保测系统。
>
> 1. **von Neumann $L^2$ 平均遍历定理**：对任意 $f \in L^2(\mu)$，Birkhoff 平均 $S_N f / N \coloneqq \frac{1}{N}\sum_{n=0}^{N-1} f \circ T^n$ 在 $L^2(\mu)$ 中强收敛于 $f$ 在 $T$-不变子空间 $I = \{g \in L^2 \mid g \circ T = g\}$ 上的正交投影 $P_I f$。
> 2. **Birkhoff 逐点遍历定理**：对任意 $f \in L^1(\mu)$，极限
>
> $$
> \bar{f}(x) \coloneqq \lim_{N\to\infty} \frac{1}{N}\sum_{n=0}^{N-1} f(T^n x)
> $$
>
>     对 $\mu$-几乎处处 $x \in X$ 存在，且 $\bar{f} \in L^1(\mu)$ 满足 $\bar{f}\circ T = \bar{f}$ a.e.、$\int \bar{f}\,\mathrm{d}\mu = \int f\,\mathrm{d}\mu$ 及 $S_N f / N \to \bar{f}$ 于 $L^1(\mu)$（事实上 $\bar{f} = \mathbb{E}_\mu[f \mid \mathcal{I}]$，$\mathcal{I}$ 为不变事件 $\sigma$-代数；当 $T$ 遍历时 $\bar{f} = \int f\,\mathrm{d}\mu$ a.e.）。

**证明.** (1) 记 $M \coloneqq \{g - g \circ T \mid g \in L^2(\mu)\}$。若 $h \perp M$，则对一切 $g \in L^2$ 有 $\langle h - U_T^* h, g \rangle = 0$，即 $U_T^* h = h$。因 $U_T$ 等距，展开 $\|h - U_T h\|^2 = \|h\|^2 - 2\operatorname{Re}\langle U_T^* h, h\rangle + \|U_T h\|^2 = 2\|h\|^2 - 2\|h\|^2 = 0$，故 $U_T h = h$，即 $M^\perp = I$，从而 $L^2(\mu) = I \oplus \overline{M}$。对 $f \in I$ 平均恒为 $f$；对 $f = g - g\circ T \in M$，伸缩求和给出 $\|S_N f / N\|_2 = \frac{1}{N}\|g - g\circ T^N\|_2 \le \frac{2}{N}\|g\|_2 \to 0$。因 $\|S_N/N\| \le 1$ 一致有界，由稠密性即证 $S_N f / N \to P_I f$ 于 $L^2$。

  (2) **Garsia 极大遍历引理**：对实值 $g \in L^1(\mu)$，记 $S_k g = \sum_{j=0}^{k-1} g\circ T^j$（$S_0 g = 0$）、$M_n g = \max_{0 \le k \le n} S_k g$ 与 $E_n = \{M_n g > 0\}$。若 $x \in E_n$，因 $S_0 g = 0$ 而 $M_n g(x) > 0$，必有 $M_n g(x) = \max_{1 \le k \le n} S_k g(x) = g(x) + \max_{0 \le j \le n-1} S_j g(Tx) \le g(x) + M_n g(Tx)$。在 $E_n$ 上积分并利用 $M_n g \ge 0$ 及保测性得
  
$$
\int_{E_n} g\,\mathrm{d}\mu \ge \int_{E_n} M_n g\,\mathrm{d}\mu - \int_{E_n} (M_n g)\circ T\,\mathrm{d}\mu
    \ge \int_X M_n g\,\mathrm{d}\mu - \int_X (M_n g)\circ T\,\mathrm{d}\mu = 0.
$$

  令 $n \to \infty$ 得 $E = \{\sup_{k\ge 1} S_k g > 0\}$ 上 $\int_E g\,\mathrm{d}\mu \ge 0$。现对任意 $f \in L^1(\mu)$ 与有理数 $\alpha < \beta$，考察不变事件 $A_{\alpha,\beta} = \{\liminf S_N f/N < \alpha < \beta < \limsup S_N f/N\}$。在不变空间 $(A_{\alpha,\beta}, \mu|_{A_{\alpha,\beta}}, T)$ 上对 $g = f - \beta$ 应用极大引理（此时 $E = A_{\alpha,\beta}$）得 $\int_{A_{\alpha,\beta}} (f - \beta)\,\mathrm{d}\mu \ge 0$；对称地对 $\alpha - f$ 应用得 $\int_{A_{\alpha,\beta}} (\alpha - f)\,\mathrm{d}\mu \ge 0$。相加得 $(\alpha - \beta)\mu(A_{\alpha,\beta}) \ge 0$，迫使 $\mu(A_{\alpha,\beta}) = 0$。对所有有理对 $(\alpha, \beta)$ 取并集即得 $\bar{f} = \lim S_N f / N$ 几乎处处存在；由 Fatou 引理知 $\bar{f} \in L^1$；对有界 $f$ 由控制收敛得 $\int \bar{f} = \int f$ 与 $L^1$ 收敛，再借 $L^1$ 稠密性与 $\|S_N/N\|_{L^1\to L^1} \le 1$ 推至一般 $f \in L^1$。对任一 $A \in \mathcal{I}$ 取代 $f\mathbf{1}_A$ 得 $\int_A \bar{f}\,\mathrm{d}\mu = \int_A f\,\mathrm{d}\mu$，即 $\bar{f} = \mathbb{E}_\mu[f \mid \mathcal{I}]$。 $\blacksquare$

### 19.1.2 Kolmogorov–Sinai 熵、Ornstein 同构与 Furstenberg 多重遍历

> [!NOTE] 定义 19.3（测度熵与 Kolmogorov–Sinai 熵）
> 设 $\mathcal{P} = \{P_1, \dots, P_k\}$ 为 $(X, \mathcal{B}, \mu)$ 的有限可测划分，约定 $0\log 0 = 0$，定义**Shannon 熵**为 $H_\mu(\mathcal{P}) \coloneqq -\sum_{i=1}^k \mu(P_i)\log\mu(P_i)$。记迭代细化划分 $\mathcal{P}_0^{n-1} \coloneqq \bigvee_{j=0}^{n-1} T^{-j}\mathcal{P}$。因次可加性 $H_\mu(\mathcal{P}_0^{m+n-1}) \le H_\mu(\mathcal{P}_0^{m-1}) + H_\mu(\mathcal{P}_0^{n-1})$，由 Fekete 引理存在**划分熵率**
>
> $$
> h_\mu(T, \mathcal{P}) \coloneqq \lim_{n\to\infty} \frac{1}{n} H_\mu(\mathcal{P}_0^{n-1}) = \inf_{n\ge 1} \frac{1}{n} H_\mu(\mathcal{P}_0^{n-1}).
> $$
>
>   变换 $T$ 的 **Kolmogorov–Sinai（测度）熵**定义为 $h_\mu(T) \coloneqq \sup_{\mathcal{P}} h_\mu(T, \mathcal{P})$。

由 Kolmogorov–Sinai 生成元定理，若有限划分 $\mathcal{P}$ 的双边（可逆情形）或单边（非可逆情形）拉回 $\sigma$-代数在模零集意义下生成 $\mathcal{B}$，则 $h_\mu(T) = h_\mu(T, \mathcal{P})$。对于双边 Bernoulli 移位 $B(p_1, \dots, p_k)$，柱划分构成生成元且彼此独立，立得 $h_\mu(B) = -\sum_{i=1}^k p_i \log p_i$。测度熵显然是可测同构不变量；其逆问题由 Ornstein 彻底解决：

> [!IMPORTANT] 定理 19.4（Ornstein 同构定理与 Furstenberg 多重遍历定理（核心陈述））
> 1. **Ornstein 同构定理**断言，有限或可数字母表上的两个双边 Bernoulli 移位保测同构，当且仅当它们的 Kolmogorov–Sinai 熵相等。例如，由 $\frac{1}{2}\log 2+\frac{1}{2}\log 8=\log 4$ 可知
>
> $$
> B\Bigl(\frac{1}{2},\frac{1}{8},\frac{1}{8},\frac{1}{8},\frac{1}{8}\Bigr)
>       \cong B\Bigl(\frac{1}{4},\frac{1}{4},\frac{1}{4},\frac{1}{4}\Bigr).
> $$
> 2. **Furstenberg 多重复现定理**：设 $(X, \mathcal{B}, \mu, T)$ 为保测系统，$A \in \mathcal{B}$ 满足 $\mu(A) > 0$。则对任意整数 $k \ge 1$，存在正整数 $n \ge 1$ 使
>
> $$
> \mu\bigl(A \cap T^{-n}A \cap T^{-2n}A \cap \cdots \cap T^{-(k-1)n}A\bigr) > 0.
> $$
>
>     经由 **Furstenberg 对应原理**（将正上 Banach 密度子集 $E \subset \mathbb{Z}$ 嵌入移位空间轨道闭包并构造不变测度），该定理严格等价于 **Szemerédi 定理**：任何正上密度的整数子集均包含任意长度 $k$ 的等差数列。

> **注 19.5（结构–随机性二分与证明纲要）**：Furstenberg 证明多重复现的核心方法是将 $L^2(\mu)$ 分解为**紧（几乎周期）因子**与**相对弱混合扩张**的逐层塔（Furstenberg 结构定理）：在相对弱混合扩张中，多重平均可归约为基因子上相应条件期望的平均；在紧因子层上，轨道呈近似周期返回；通过超限归纳沿塔提升正下界。这一“结构 vs 伪随机”范式后来也成为 Green–Tao 素数等差数列定理与卷九第 5 章加性组合的核心思想。

## 19.2 热力学形式、拓扑压与 Ruelle–Perron–Frobenius 算子

> [!NOTE] 定义 19.6（拓扑压、平衡态与 Hölder 势函数）
> 设 $(X, d)$ 为紧度量空间，$T : X \to X$ 为连续映射，$\phi \in C(X, \mathbb{R})$ 称为**势函数**。对任意 $n \ge 1$ 与 $\varepsilon > 0$，称 $E \subset X$ 为 $(n, \varepsilon)$-分离集，若对任意不同 $x, y \in E$ 存在 $0 \le j < n$ 使 $d(T^j x, T^j y) \ge \varepsilon$。记 Birkhoff 和 $S_n\phi(x) \coloneqq \sum_{j=0}^{n-1}\phi(T^j x)$，定义**拓扑压**（Topological Pressure）为
>
> $$
> P(T, \phi) \coloneqq \lim_{\varepsilon\to 0^+}\limsup_{n\to\infty} \frac{1}{n}\log \sup\left\{\sum_{x\in E} e^{S_n\phi(x)} \;\middle|\; E \text{ 为 } (n,\varepsilon)\text{-分离集}\right\}.
> $$
>
>   当 $\phi \equiv 0$ 时，$P(T, 0) = h_{\mathrm{top}}(T)$ 退化为**拓扑熵**。记 $\mathcal{M}(X, T)$ 为全体 $T$-不变 Borel 概率测度构成的弱$^*$ 紧凸集；若 $\mu \in \mathcal{M}(X, T)$ 达到下文变分原理的上确界，则称 $\mu$ 为势 $\phi$ 的**平衡态**（equilibrium state）。

> [!IMPORTANT] 定理 19.7（Walters 变分原理与 Ruelle–Perron–Frobenius 定理）
> 1. **变分原理**：对紧度量空间上任意连续映射 $T$ 与连续势 $\phi \in C(X, \mathbb{R})$，恒有
>
> $$
> P(T, \phi) = \sup_{\mu \in \mathcal{M}(X, T)} \left\{h_\mu(T) + \int_X \phi\,\mathrm{d}\mu\right\}.
> $$
> 2. **Ruelle–Perron–Frobenius（RPF）转移算子定理**：设 $(\Sigma_A^+, \sigma)$ 为有限字母表 $\{1,\dots,d\}$ 上的拓扑混合单边有限型子移位，$\phi : \Sigma_A^+ \to \mathbb{R}$ 为 Hölder 连续势函数（即对某 $\theta \in (0,1)$ 有 $\operatorname{var}_n(\phi) \le C\theta^n$）。定义 Banach 空间 $C^\theta(\Sigma_A^+)$ 上的有界线性**转移算子**
>
> $$
> (\mathcal{L}_\phi f)(x) \coloneqq \sum_{\sigma(y) = x} e^{\phi(y)} f(y).
> $$
>
>     则 $\lambda \coloneqq e^{P(\sigma, \phi)} > 0$ 是 $\mathcal{L}_\phi$ 的孤立单重主特征值，满足：（a）存在严格正的特征函数 $h \in C^\theta(\Sigma_A^+)$ 使 $\mathcal{L}_\phi h = \lambda h$；（b）存在唯一的 Borel 概率特征测度 $\nu$ 使 $\mathcal{L}_\phi^* \nu = \lambda \nu$；（c）规范化使 $\int h\,\mathrm{d}\nu = 1$ 后，测度 $\mu \coloneqq h\,\mathrm{d}\nu$ 是唯一的 $\sigma$-不变**平衡态（Gibbs 测度）**，具有指数混合衰减并满足 Gibbs 估计
>
> $$
> C^{-1} \le \frac{\mu\bigl([x_0 \dots x_{n-1}]\bigr)}{\exp\bigl(S_n\phi(x) - n P(\sigma, \phi)\bigr)} \le C, \qquad \forall x \in [x_0\dots x_{n-1}].
> $$

**局域依赖势（Markov 情形）的完整推导与 Hölder 推广思路.** 对仅依赖前两个坐标 $\phi(x) = \phi(x_0, x_1)$ 的局部势（拓扑混合即转移矩阵 $T_{ab} = A_{ab} e^{\phi(a,b)}$ 为素阵，存在 $m$ 使 $T^m > 0$），$\mathcal{L}_\phi$ 在仅依赖首坐标的函数空间上由矩阵 $T^\top$ 表示。由 Perron–Frobenius 定理，谱半径 $\lambda = \rho(T) > 0$ 为单重特征值，存在严格正左、右特征向量 $\ell, r > 0$（归一化 $\ell^\top r = 1$）满足 $Tr = \lambda r$ 与 $\ell^\top T = \lambda \ell^\top$。构造随机矩阵 $P_{ab} \coloneqq \frac{T_{ab} r_b}{\lambda r_a}$ 与平稳分布 $\pi_a \coloneqq \ell_a r_a$，立得 $\sum_b P_{ab} = 1$、$\pi^\top P = \pi^\top$。

  此 Markov 测度 $\mu$ 的柱测度精确等于
  
$$
\mu([x_0\dots x_n]) = \ell_{x_0} r_{x_n} \lambda^{-n} \exp\bigl(S_n\phi(x)\bigr),
$$

  因 $\min_a \ell_a, \min_a r_a > 0$，立即验证 Gibbs 双侧界并推出 $P(\sigma, \phi) = \log\lambda$。再验证变分原理：对任意 $\sigma$-不变测度 $\eta$，用归一化势 $\tilde\phi(a,b) \coloneqq \phi(a,b) + \log r_b - \log r_a - \log\lambda = \log P_{ab}$（其上同调差项 $\int(\log r\circ\sigma - \log r)\,\mathrm{d}\eta = 0$），结合 Jensen 不等式立得
  
$$
h_\eta(\sigma) + \int \phi\,\mathrm{d}\eta - \log\lambda
    = \lim_{n\to\infty}\frac{1}{n}\sum_{|w|=n} \eta([w])\log\frac{\mu([w])}{\eta([w])} \le 0,
$$

  为判定等号，记 $p_a$ 为 $\eta$ 下给定首符号 $a$ 时下一符号的条件分布。熵率不超过一步条件熵，故上式左端至多为 $-\sum_a\eta([a])D(p_a\|P_{a\cdot})$，其中 $D$ 为相对熵。等号为零要求过程为一阶 Markov 链且转移矩阵几乎处处为 $P$，由平稳分布的唯一性知 $\eta=\mu$。对于一般 Hölder 势，由第 2 章 Schauder–Tychonoff 不动点定理作用在映射 $\nu \mapsto \mathcal{L}_\phi^*\nu / (\mathcal{L}_\phi^*\nu)(1)$ 上先得特征测度 $\nu$；再由同一 $n$ 阶柱上的有界畸变  $\bigl|S_n\phi(y) - S_n\phi(y')\bigr| \le \sum_{k=1}^n C\theta^k \le \frac{C\theta}{1-\theta}$ 及拓扑混合性，归一化迭代 $\lambda^{-n}\mathcal{L}_\phi^n 1$ 一致正且有界，并有共同的 Hölder 界。对其 Cesàro 平均应用 Arzelà–Ascoli 定理即可抽得一致收敛子列，由伸缩求和知极限 $h$ 是正特征函数，并通过 Lasota–Yorke 拟紧性不等式 $\|\mathcal{L}_{\tilde\phi}^n f\|_\theta \le C_1\theta^n \|f\|_\theta + C_2\|f\|_\infty$ 导出谱隙与指数相关性衰减。 $\blacksquare$

## 19.3 复动力系统：Fatou 集、Julia 集与 Mandelbrot 集

设 $f : \widehat{\mathbb{C}} \to \widehat{\mathbb{C}}$ 为次数 $d = \deg(f) \ge 2$ 的有理函数（全纯自映射，延续第 7–8 章单复变框架）。记 $f^n = f \circ \cdots \circ f$ 为 $n$ 次迭代。

> [!NOTE] 定义 19.8（Fatou 集、Julia 集与周期点分类）
> 在 Riemann 球面 $\widehat{\mathbb{C}}$ 上配备球面度量：
>
> 1. **Fatou 集** $F(f)$ 是全体使迭代族 $\{f^n\}_{n\ge 0}$ 在某开邻域上形成**正规族**（任意子列均有局部一致收敛子列）的点 $z \in \widehat{\mathbb{C}}$ 构成的开集；其补集 $J(f) \coloneqq \widehat{\mathbb{C}} \setminus F(f)$ 为闭集，称为 **Julia 集**。
> 2. 设 $z_0$ 为最小周期 $p$ 的周期点（$f^p(z_0) = z_0$），称乘子 $\lambda \coloneqq (f^p)'(z_0)$（若 $z_0 = \infty$ 则用局部坐标 $1/z$ 定义）将 $z_0$ 分为四类：**吸引**（$|\lambda| < 1$，含超吸引 $\lambda = 0$）、**排斥**（$|\lambda| > 1$）、**抛物（有理中性）**（$\lambda = e^{2\pi i q/r}$）与**无理中性**（$|\lambda| = 1$ 但非单位根，对应 Siegel 盘或 Cremer 点）。

> [!IMPORTANT] 定理 19.9（Montel 定理与 Julia 集核心几何性质）
> 设 $f : \widehat{\mathbb{C}} \to \widehat{\mathbb{C}}$ 为次数 $d \ge 2$ 的有理函数。
>
> 1. **Montel 正规族判准**：开域 $U \subset \widehat{\mathbb{C}}$ 上的全纯族 $\mathcal{F}$ 若共同避开 $\widehat{\mathbb{C}}$ 中的三个不同点，则 $\mathcal{F}$ 为正规族。
> 2. **完全不变与非空性**：$F(f)$ 与 $J(f)$ 均完全不变（$f^{-1}(J(f)) = J(f) = f(J(f))$），$J(f^k) = J(f)$（$k \ge 1$），且 $J(f)$ 是非空紧致完备集（无孤立点）。
> 3. **扩张爆破性质**：若 $z_0 \in J(f)$ 且 $U$ 为 $z_0$ 的任意开邻域，则 $\bigcup_{n=0}^\infty f^n(U)$ 最多避开 $\widehat{\mathbb{C}}$ 中的两个**例外点** $E(f)$（若 $|E(f)| \ge 1$ 则 $f$ Möbius 共轭于多项式或 $z^{\pm d}$）。因此对任意非例外点 $w \in J(f)$，逆轨道 $\bigcup_{n\ge 0} f^{-n}(w)$ 在 $J(f)$ 中稠密。
> 4. **排斥周期点稠密性**：所有排斥周期点均属 $J(f)$，且 $J(f) = \overline{\{z \in \widehat{\mathbb{C}} \mid z \text{ 为 } f \text{ 的排斥周期点}\}}$。

**(1)$\Rightarrow$(3) 与 (2) 核心步骤.** (1) 由椭圆模函数 $\lambda : \mathbb{H} \to \mathbb{C} \setminus \{0, 1\}$ 构成的万有覆叠映射（第 8 章单值化）结合 Arzelà–Ascoli 与双曲度量 Schwarz–Pick 收缩即得。

  (2) 若 $U \subset F(f)$，在 $f(U)$ 与 $f^{-1}(U)$ 上由复合连续性与球面度量一致连续性即知 $\{f^n\}$ 正规，故 $F(f)$ 与 $J(f)$ 完全不变。若 $J(f) = \emptyset$，则 $\{f^n\}$ 在紧致 $\widehat{\mathbb{C}}$ 上有局部一致收敛子列 $f^{n_k} \to g$（全纯映射）；由辐角原理（定理 7.12）拓扑度稳定，$\deg(g) = \lim \deg(f^{n_k}) = \lim d^{n_k} = \infty$，矛盾！

  (3) 若 $U$ 满足 $z_0 \in U \cap J(f)$ 且 $\bigcup_{n\ge 0} f^n(U)$ 避开三点，则由 Montel 定理 $\{f^n|_U\}$ 正规，与 $z_0 \in J(f)$ 矛盾！令 $E=\widehat{\mathbb{C}}\setminus\bigcup_n f^n(U)$，则 $|E|\le2$ 且 $f^{-1}(E)\subseteq E$。由满射性知 $f^{-1}(E)=E$，故 $E$ 包含于由逆轨道有限的点组成的例外集 $E(f)$：若 $|E| = 1$ 可共轭置 $\infty$ 使 $f$ 为多项式；若 $|E| = 2$ 可共轭置 $\{0, \infty\}$ 使 $f(z) = c z^{\pm d}$。

  此外，结合 Fatou 域分类定理（吸引域、抛物花瓣域、Siegel 盘、Herman 环）与 **Sullivan 非游荡域定理**（利用拟共形映射形变空间的有限维性证明任意 Fatou 连通分量 $U$ 终将周期化：存在 $m > n \ge 0$ 使 $f^m(U) = f^n(U)$），彻底完成有理函数 Fatou 集动力学分类。 $\blacksquare$

**二次多项式族与 Mandelbrot 集**：任意二次多项式仿射共轭于 $P_c(z) = z^2 + c$（$c \in \mathbb{C}$）。定义**填充 Julia 集** $K_c \coloneqq \{z \in \mathbb{C} \mid P_c^n(z) \not\to \infty\}$（边界 $\partial K_c = J(P_c)$）及**逃逸半径判准**：若 $|z| > R_c \coloneqq \max(|c|, 2)$，则 $|z^2 + c| \ge |z|(|z| - 1) \to \infty$。定义参数空间的 **Mandelbrot 集**

$$
\mathcal{M} \coloneqq \bigl\{c \in \mathbb{C} \;\big|\; P_c^n(0) \not\to \infty\bigr\} = \bigl\{c \in \mathbb{C} \;\big|\; J(P_c) \text{ 连通}\bigr\},
$$

其紧致性与连通性（Douady–Hubbard 定理）经由 Böttcher 坐标将 $\mathbb{C} \setminus \mathcal{M}$ 共形映到 $\mathbb{C} \setminus \overline{\mathbb{D}}$。主心形内部对应拥有唯一吸引不动点的参数（边界为 $\lambda = e^{2\pi i\theta}$，在 $c = \frac{1}{4}$ 出现尖点，在 $c = -\frac{3}{4}$ 发生倍周期分岔通向半径 $\frac{1}{4}$ 的周期-2 圆盘 $|c+1|<1/4$）。

## 19.4 齐性空间与 Teichmüller 动力系统：平坦曲面与 IET

齐性空间动力研究 Lie 群 $G$ 在商空间 $G/\Gamma$（如 $\mathrm{SL}(2, \mathbb{R})/\mathrm{SL}(2, \mathbb{Z})$）上的左乘流（测地流、极限圆流），其刚性巅峰是 Ratner 幂单流测度分类定理；而将这一观点推广至亏格 $g \ge 2$ 曲面的阿贝尔微分模空间，便进入 **Teichmüller 动力系统**。

> [!NOTE] 定义 19.10（平坦曲面（平移曲面）、层 $\mathcal{H}(\alpha)$ 与 $\mathrm{SL}(2,\mathbb{R})$ 作用）
> 设 $X$ 为亏格 $g \ge 1$ 的紧 Riemann 面，$\omega$ 为非零全纯 $1$-形式（Abelian 微分）。在 $\omega$ 的零点集 $\Sigma$ 之外，局部积分 $z(p) = \int_{p_0}^p \omega$ 给出图卡，其转移映射全为纯平移 $z \mapsto z + c$，因而赋予 $X$ 一个带锥奇点的**平坦度量（平移曲面）**；若 $\omega$ 的零点重数为 $\alpha = (k_1, \dots, k_n)$，则满足 Gauss–Bonnet 约束 $\sum_{i=1}^n k_i = 2g - 2$，相应锥角为 $2\pi(k_i + 1)$。亏格 $1$ 时约定标记一个正则点，取 $\alpha=(0)$。
>
> 1. 所有同型平移曲面的模空间构成复维数为 $2g + n - 1$ 的**层（stratum）** $\mathcal{H}(\alpha)$，由相对周期坐标 $\Phi : (X, \omega) \mapsto \bigl(\int_{\gamma_1}\omega, \dots, \int_{\gamma_{2g+n-1}}\omega\bigr) \in H^1(X, \Sigma; \mathbb{C})$ 赋予仿射结构与自然 **Masur–Veech 体积测度** $\mu_{\mathrm{MV}}$。
> 2. 群 $\mathrm{GL}^+(2, \mathbb{R})$ 通过把图卡坐标 $\mathbb{R}^2 \cong \mathbb{C}$ 作线性变换 $A \cdot (X, \omega)$ 自然作用在 $\mathcal{H}(\alpha)$ 上；其中对角子群 $g_t = \operatorname{diag}(e^t, e^{-t})$ 称为 **Teichmüller 测地流**，上三角幂单子群 $h_s = \begin{psmallmatrix}1 & s \\ 0 & 1\end{psmallmatrix}$ 为**极限圆流**。

沿平坦曲面 $(X, \omega)$ 的竖直方向流（线性台球流展开）取一横向水平线段 $I = [0, 1)$，第一返回映射恰为一个**区间交换变换（Interval Exchange Transformation, IET）**：把 $[0, 1)$ 划为 $d$ 个左闭右开子区间 $I_1, \dots, I_d$（长度 $\lambda = (\lambda_1, \dots, \lambda_d) \in \Delta_{d-1}$），按置换 $\pi \in S_d$ 刚性平移重排至新位置（显然严格保持一维 Lebesgue 测度）。

> [!IMPORTANT] 定理 19.11（Masur–Veech 唯一遍历性与 Kontsevich–Zorich 指数谱）
> 1. **Masur–Veech 定理**：在单位面积层 $\mathcal{H}_1(\alpha)$ 的每个连通分量上，Teichmüller 测地流 $g_t$ 保持有限测度 $\mu_{\mathrm{MV}}$ 且遍历；对任意不可约置换 $\pi$ 与几乎所有长度向量 $\lambda \in \Delta_{d-1}$，对应的 IET $T_{\lambda, \pi}$ 是**唯一遍历的**（唯一不变概率测度为 Lebesgue 测度，连续观测量沿非奇异轨道的 Birkhoff 平均一致收敛于空间平均）。
> 2. **Rauzy–Veech 诱导与 Kontsevich–Zorich（KZ）上循环**：重复截取较短末端区间诱导更小横截区间，即得 IET 的重整化映射 $\mathcal{R}(\lambda, \pi)$（加入悬挂数据后，可用其自然扩张的悬流描述 $g_t$）。该重整化驱动实辛空间 $H^1(X; \mathbb{R}) \cong \mathbb{R}^{2g}$ 上的保辛上循环 $G_t^{\mathrm{KZ}}$（Hodge 丛上的平行移动）。由 Oseledets 乘性遍历定理，其 Lyapunov 指数关于 $0$ 辛对称：
>
> $$
> 1 = \lambda_1 > \lambda_2 \ge \cdots \ge \lambda_g \ge 0 \ge -\lambda_g \ge \cdots \ge -\lambda_2 > -\lambda_1 = -1,
> $$
>
>     对亏格 $g\ge2$ 的典型 IET，若 $f$ 在各交换子区间上为常数且均值为零，则对任意 $\varepsilon>0$ 有 $\sum_{k=0}^{N-1} f(T^k x)=O(N^{\lambda_2+\varepsilon})$。更由 Avila–Viana 定理，整个 KZ 谱是**简单**的（所有指数两两相异，且 $\lambda_g > 0$ 由 Forni 证明）。

> [!WARNING] 唯一遍历性并非处处成立
> 虽然对几乎所有 $\lambda$ 的 IET 皆唯一遍历（类似无理旋转），Keane 与 Keynes–Newton 构造了**极小但非唯一遍历**的 $d \ge 4$ 区间交换变换（存在至少两个不同的遍历不变概率测度，对应平坦曲面上非唯一遍历的极小方向，其 Masur 判定准则要求 $g_t(X, \omega)$ 在模空间中发散至无穷远——即最短鞍连接长度趋零）。

## 19.5 数值实验：RPF 转移算子、区间交换遍历与 Julia 集

——

#### Python / NumPy：热力学变分原理、3-IET 遍历性与二次 Julia 集面积

下方脚本验证本章三大机制：(A) 双符号全移位上局部 Hölder 势 $\phi(a, b) = -\beta a - 0.3\beta ab$（$\beta = 1.2$）的 RPF 转移矩阵主特征值 $\lambda = e^{P(\phi)}$ 与平衡态 Gibbs 测度满足精确变分等式 $h(\mu) + \int\phi\,\mathrm{d}\mu = P(\phi)$；(B) 置换为 $(3, 2, 1)$ 的无理长度 $3$-IET 在 $N = 2 \times 10^5$ 步迭代下的 Birkhoff 占有率收敛至 Lebesgue 测度 $0.3$；(C) 二次族 $P_c(z) = z^2 + c$ 在逃逸半径 $|z| \le 2$ 网格下的填充 Julia 集 $K_c$ 面积比例对比（倍周期分岔点 $c=-0.75$、抛物尖点 $c = 0.25$、周期-2 中心 $c = -1$ 与逃逸参数 $c = 0.35$）。

```python
import numpy as np
from scipy import linalg

def demo_rpf(beta: float = 1.2):
    T = np.array([
        [np.exp(0.0), np.exp(0.0)],
        [np.exp(-beta), np.exp(-1.3 * beta)],
    ])
    vals, vecs = linalg.eig(T)
    i = int(np.argmax(vals.real))
    lam = float(vals[i].real)
    r = vecs[:, i].real
    r /= r.sum()
    valsl, vecsl = linalg.eig(T.T)
    il = int(np.argmax(valsl.real))
    ell = vecsl[:, il].real
    ell /= np.dot(ell, r)
    P = (T * r[None, :]) / (lam * r[:, None])
    pi = ell * r
    mu_edge = pi[:, None] * P
    h_mu = -np.sum(mu_edge * np.log(mu_edge)) + np.sum(pi * np.log(pi))
    int_phi = float(np.sum(mu_edge * np.log(T)))
    print(f"RPF lam={lam:.8f}, P(phi)={np.log(lam):.8f}, "
          f"var_err={abs(np.log(lam) - (h_mu + int_phi)):.2e}, pi={pi.round(6)}")

def demo_iet():
    a = 0.5 / np.sqrt(2.0)
    b = 0.6 / np.sqrt(5.0)
    c = 1.0 - a - b
    target, x, hits = 0.3, 0.1234567, 0
    for n in range(1, 200001):
        if x < target:
            hits += 1
        if x < a:
            x += b + c
        elif x < a + b:
            x += c - a
        else:
            x -= a + b
        if n in (1000, 10000, 50000, 200000):
            print(f"IET N={n:6d}: avg={hits / n:.6f}, err={abs(hits / n - target):.6f}")

def julia_area(c_val: float, N: int = 200, max_it: int = 120) -> float:
    xs = np.linspace(-1.6, 1.6, N)
    X, Y = np.meshgrid(xs, xs)
    Z = X + 1j * Y
    alive = np.ones_like(X, dtype=bool)
    for _ in range(max_it):
        Z[alive] = Z[alive] ** 2 + c_val
        alive &= (np.abs(Z) <= 2.0)
    return float(alive.mean())

if __name__ == "__main__":
    demo_rpf()
    demo_iet()
    for c_val in (-0.75, 0.25, -1.0, 0.35):
        print(f"c={c_val:+.2f}: filled Julia frac = {julia_area(c_val):.4f}")
```

  **现象解读**：在实验 (A) 中，RPF 转移算子主特征值 $\lambda = 1.28120816$，对应拓扑压 $P(\phi) = 0.24780351$，平稳分布 $\pi = (0.792049, 0.207951)$，变分等式误差仅为 $2.78 \times 10^{-17}$（机器精度）；在实验 (B) 中，长度 $(0.353553, 0.268328, 0.378118)$ 的 $3$-IET 在 $N = 10^4, 2\times 10^5$ 步下区间 $[0, 0.3)$ 的访问频率稳定收敛于 $0.300000$（$N = 5\times 10^4$ 处微幅振荡为 $0.300080$），印证其唯一遍历性与快速低偏差；在实验 (C) 中，两个抛物参数和周期-2 中心的网格未逃逸比例均为正（$c = -0.75 \to 0.2034$，$c = 0.25 \to 0.2832$，$c = -1.00 \to 0.1366$），而越过尖点进入 $\mathbb{C} \setminus \mathcal{M}$ 后（$c = 0.35$）填充 Julia 集完全崩解为无面积的 Cantor 尘埃（比例 $0.0000$）。

——

## 本章习题

1. **19.1** **[基础]**
    设 $(X, \mathcal{B}, \mu, T)$ 为保测系统，验证 Koopman 算子 $U_T f = f \circ T$ 满足：
    (a) $U_T$ 是 $L^2(\mu)$ 上的线性等距算子，且对任意可测集 $A, B$ 有 $\mu(A \cap T^{-n}B) = \langle \mathbf{1}_A, U_T^n \mathbf{1}_B \rangle$；
    (b) 若 $T$ 弱混合，则 $T$ 必遍历；若 $T$ 强混合，则 $T$ 必弱混合；证明无理旋转 $R_\alpha(x) = x + \alpha \pmod{1}$（$\alpha \notin \mathbb{Q}$）遍历但不弱混合（提示：构造 $e^{2\pi i x}$ 特征函数）。
2. **19.2** **[基础]**
    设 $f(z) = z^2 + c$（$c \in \mathbb{C}$）为二次多项式。
    (a) 证明逃逸判准：若存在 $n_0$ 使 $|f^{n_0}(z)| > \max(|c|, 2)$，则 $f^n(z) \to \infty$（故 $z \in F(f)$）；
    (b) 确定所有使 $f$ 拥有至少一个有限吸引或中性不动点的参数范围，说明主心形边界曲线 $c(\theta) = \frac{1}{2}e^{i\theta} - \frac{1}{4}e^{2i\theta}$（$\theta \in [0, 2\pi)$）的由来。
3. **19.3** **[进阶]**
    在全双边 Bernoulli 移位 $B(p_1, \dots, p_k)$ 上，设势函数仅依赖首字母 $\phi(\omega) = \log p_{\omega_0}$（其中 $p_i > 0, \sum p_i = 1$）。直接计算 RPF 转移矩阵与拓扑压 $P(\sigma, \phi)$，验证 $P(\sigma, \phi) = 0$ 且 Bernoulli 测度本身就是势 $\phi$ 的唯一平衡态；进一步计算常数倍数势 $\beta\phi$（$\beta \in \mathbb{R}$）对应的压函数 $P(\beta) = \log\sum_i p_i^\beta$ 与自由能导数 $P'(\beta)$。
4. **19.4** **[进阶]**
    考虑 $d = 3$ 的区间交换变换 $T_{\lambda, \pi}$：置换 $\pi = (3, 2, 1)$（即三个子区间首尾倒置），长度 $\lambda = (\lambda_1, \lambda_2, \lambda_3)$ 且 $\lambda_1 + \lambda_2 + \lambda_3 = 1$。
    (a) 证明 $T_{\lambda, \pi}$ 事实上共轭（同构）于某个圆周旋转 $R_\alpha$ 在扩充区间上的第一返回诱导映射，并显式求出当 $\lambda_1 = \lambda_3$ 时的简化旋转角；
    (b) 说明当 $\lambda_1 + \lambda_2 > \lambda_2 + \lambda_3$ 时，做一次 Rauzy–Veech 顶/底诱导后得到的新长度向量 $\lambda'$ 与置换 $\pi'$。
5. **19.5** **[挑战]**
    （**Ruelle 压的凸性与平衡态导数**）设 $T : X \to X$ 为紧度量空间上的连续映射，设其拓扑熵有限，且测度熵映射 $\mu \mapsto h_\mu(T)$ 上半连续。利用变分原理（定理 19.7(1)）证明：
    (a) 拓扑压泛函 $\phi \mapsto P(T, \phi)$ 是 $C(X, \mathbb{R})$ 上的凸函数且 $1$-Lipschitz 连续（$|P(T,\phi) - P(T,\psi)| \le \|\phi - \psi\|_\infty$）；
    (b) 若 $\phi, \psi \in C(X, \mathbb{R})$ 使得 $\phi$ 具有唯一平衡态 $\mu_\phi$，证明凸函数 $t \mapsto P(T, \phi + t\psi)$ 在 $t = 0$ 处可微，且精确满足线性响应（导数）公式
    
$$
\left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} P(T, \phi + t\psi) = \int_X \psi\,\mathrm{d}\mu_\phi.
$$
6. **19.6** **[编程]**
    编写自包含 Python 脚本完成：(a) 对黄金分割猫映射（Arnold Cat Map）$T(x, y) = (2x + y, x + y) \bmod 1$ 在 $200\times 200$ 网格上验证单步面积保持性，并计算指示函数 $f = \mathbf{1}_{[0,0.5)^2}$ 的自相关函数 $C(n) = \langle f, f\circ T^n\rangle - (\int f)^2$（用 Fourier 模态 $k \mapsto (A^\top)^n k$ 精确求和），检验强混合指数衰减；(b) 绘制二次族参数平面 $\operatorname{Re} c \in [-2, 0.7],\;\operatorname{Im} c \in [-1.2, 1.2]$ 的 Mandelbrot 集逃逸时间矩阵，验证 $c = 0, -0.5, -1, -1.75$（周期-3 窗附近）属 $\mathcal{M}$ 而 $c = 0.26, -2.02$ 逃逸。
