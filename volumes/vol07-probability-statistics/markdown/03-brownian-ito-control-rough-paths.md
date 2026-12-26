# 第 3 章 布朗运动、Itô 随机分析、随机控制/滤波与粗糙路径

> [!TIP] 路径粗糙度与现代随机分析框架
> 经典牛顿–莱布尼茨微积分建立在光滑曲线之上：一阶增量为 $O(\Delta t)$，二阶增量为 $O(\Delta t^2)$，沿加密分划求和后二阶项趋于零。然而在分子热运动、金融噪声与量子场论的随机模型中，**布朗运动**的典型涨落服从扩散标度 $\Delta B_t \sim \sqrt{\Delta t}$：其轨道几乎必然连续却处处不可微，全变差无穷而**二次变差严格等于时间** $[B]_t = t$。这一几何特征深刻改变了微积分的基本法则：
>
> - **Itô 随机微积分与 PDE 对偶**：$(\mathrm{d} B_t)^2 = \mathrm{d} t$ 导致含二阶导数修正的 **Itô 公式**，借 **Feynman–Kac 公式**与 **Kolmogorov/Fokker–Planck 方程**将随机微分方程与卷三第 16 章抛物 PDE 紧密联系起来；
> - **随机滤波与最优控制**：借 **Girsanov 测度变换**建立非线性贝叶斯滤波的 **Kallianpur–Striebel 公式**与线性高斯的 **Kalman–Bucy 滤波**，并通过动态规划将随机最优控制化归为基于卷三第 17 章粘性解框架的二阶非线性 **HJB 方程**；
> - **超越半鞅框架**：对不满足半鞅结构的粗糙信号与时空白噪声，**Lyons 粗糙路径与 Signature** 及 **Hairer 正则性结构**借迭代面积与重整化反项重建了确定性连续解映射。

## 3.1 布朗运动构造、正则性与二次变差

### 3.1.1 布朗运动构造、Kolmogorov 连续性与 Donsker 不变性原理

> [!NOTE] 定义 3.1（标准布朗运动 / Wiener 过程）
> 概率空间 $(\Omega, \mathcal{F}, {\mathbb{P}})$ 上的实值随机过程 $(B_t)_{t \ge 0}$ 称为**标准一维布朗运动**（Wiener 过程），若满足：
>
> 1. $B_0 = 0$ a.s.；
> 2. **独立平稳高斯增量**：对任意 $0 \le s < t$，$B_t - B_s$ 独立于 $\sigma(B_u : 0 \le u \le s)$ 且服从正态分布 $\mathcal{N}(0, t - s)$；
> 3. **轨道连续性**：对几乎所有 $\omega \in \Omega$，样本路径 $t \mapsto B_t(\omega)$ 连续。
>
>   $d$ 维标准布朗运动 $B_t = (B_t^1, \dots, B_t^d)$ 即由 $d$ 个相互独立的一维标准布朗运动组成。等价地，布朗运动是唯一满足均值 $\mathbb{E}[B_t] = 0$、协方差 $\operatorname{Cov}(B_s, B_t) = \min(s, t)$ 的连续中心高斯过程。

由于不可数个时刻上的连续性无法仅由有限维分布自动保证，构造满足条件 (3) 的布朗运动是概率分析史上的里程碑。最富几何洞察力的构法是将 $[0, 1]$ 逐层二进中点细分，化为 $L^2([0, 1])$ 小波展开：

> [!IMPORTANT] 定理 3.2（Lévy–Ciesielski 多尺度存在性构造）
> 存在概率空间承载标准一维布朗运动 $(B_t)_{t \ge 0}$。

**证明.** 只需在 $[0, 1]$ 上构造布朗运动（再将无穷多份独立副本首尾拼接即延拓至 $[0, \infty)$）。在 Hilbert 空间 $L^2([0, 1])$ 中引入标准正交 **Haar 小波基**：$h_0(t) \equiv 1$，对每个尺度 $n \ge 0$ 与位置 $k \in \{0, 1, \dots, 2^n - 1\}$，定义

$$
h_{n,k}(t) \coloneqq
    \begin{cases}
      2^{n/2}, & t \in \bigl[\frac{k}{2^n},\, \frac{k + 1/2}{2^n}\bigr), \\
      -2^{n/2}, & t \in \bigl[\frac{k + 1/2}{2^n},\, \frac{k + 1}{2^n}\bigr), \\
      0, & \text{其他}.
    \end{cases}
$$

  对其逐项积分得到连续分段线性的 **Schauder 帐篷函数**：$S_0(t) \coloneqq \int_0^t h_0(s)\,\mathrm{d} s = t$，以及

$$
S_{n,k}(t) \coloneqq \int_0^t h_{n,k}(s)\,\mathrm{d} s, \qquad t \in [0, 1].
$$

  关键几何特征在于：固定 $n$ 时，同层帐篷 $\{S_{n,k}\}_{k=0}^{2^n-1}$ 支集互不相交，且每个帐篷峰值高度均为 $\max_t S_{n,k}(t) = 2^{-n/2 - 1}$。取独立同分布标准正态序列 $\{Z_0\} \cup \{Z_{n,k}\}$（可由卷三第 4 章无穷乘积测度空间承载），定义第 $N$ 层部分和连续过程

$$
B^{(N)}(t) \coloneqq Z_0\,t + \sum_{n=0}^{N} \sum_{k=0}^{2^n - 1} Z_{n,k}\,S_{n,k}(t), \qquad t \in [0, 1].
$$

  **第一步：证明几乎必然一致收敛，交付连续轨道。** 记第 $n$ 层极大随机系数 $M_n \coloneqq \max_{0 \le k < 2^n} |Z_{n,k}|$。利用标准正态尾界 ${\mathbb{P}}(|Z| > x) \le \sqrt{2/\pi}\,x^{-1} e^{-x^2/2} \le e^{-x^2/2}$（$x \ge 1$），取阈值 $x_n = 2\sqrt{n\ln 2}$（$n \ge 2$），由并集界得

$$
{\mathbb{P}}\bigl(M_n > 2\sqrt{n\ln 2}\bigr) \le 2^n \exp(-2n\ln 2) = 2^{-n}.
$$

  因 $\sum_{n=2}^\infty 2^{-n} < \infty$，第一 Borel–Cantelli 引理（引理 1.1(1)）保证：存在几乎必然有限的随机下标 $N_0(\omega)$ 使对一切 $n \ge N_0(\omega)$ 均有 $M_n(\omega) \le 2\sqrt{n\ln 2}$。再借同层帐篷支集两两不交，第 $n$ 层函数的一致范数严格受控于

$$
\sup_{t \in [0, 1]} \left|\sum_{k=0}^{2^n-1} Z_{n,k} S_{n,k}(t)\right| \le 2^{-n/2 - 1} M_n \le \sqrt{n\ln 2}\, 2^{-n/2}.
$$

  因 $\sum_{n=1}^\infty \sqrt{n}\,2^{-n/2} < \infty$，级数在完备空间 $(C([0, 1]), \|\cdot\|_\infty)$ 中几乎必然一致收敛，故极限轨道 $B(t) \coloneqq \lim_{N\to\infty} B^{(N)}(t)$ 几乎必然连续且 $B(0) = 0$。

  **第二步：Parseval 恒等式确定高斯协方差。** 对任意固定 $s, t \in [0, 1]$，级数同时在 $L^2(\Omega)$ 中收敛（各项正交且 $\sum_{n,k} S_{n,k}(t)^2 \le \sum_n 2^{-n} < \infty$）。由于 $S_{n,k}(t) = \langle \mathbf{1}_{[0,t]}, h_{n,k} \rangle_{L^2([0,1])}$ 且 Haar 基在 $L^2([0, 1])$ 完备，由卷三第 12 章 Parseval 恒等式立得

$$
\begin{aligned}
\mathbb{E}\bigl[B(s) B(t)\bigr]
    &= \langle \mathbf{1}_{[0,s]}, h_0\rangle \langle \mathbf{1}_{[0,t]}, h_0\rangle \\
    &\quad + \sum_{n=0}^\infty \sum_{k=0}^{2^n - 1} \langle \mathbf{1}_{[0,s]}, h_{n,k}\rangle \langle \mathbf{1}_{[0,t]}, h_{n,k}\rangle \\
    &= \langle \mathbf{1}_{[0,s]}, \mathbf{1}_{[0,t]}\rangle_{L^2} = \min(s, t).
\end{aligned}
$$

  高斯变量的 $L^2$ 极限仍联合高斯，故 $B$ 为均值 $0$、协方差 $\min(s, t)$ 的连续高斯过程，从而自动具备独立平稳高斯增量。 $\blacksquare$

除了小波级数显式构造外，现代概率分析还有两条普适路线可以构造并刻画布朗运动与一般连续随机过程：一条依靠有限维增量的矩控制给出轨道连续修正（**Kolmogorov–Chentsov 连续性定理**），另一条将随机游走按扩散标度取泛函弱极限（**Donsker 不变性原理**，直接呼应卷三第 5 章 Prokhorov 紧性定理）。

> [!IMPORTANT] 定理 3.3（Kolmogorov–Chentsov 连续性定理）
> 设 $(X_t)_{t \in [0, T]}$ 为取值于完备度量空间 $(E, d)$（例如 ${\mathbb{R}}^d$）的随机过程。若存在常数 $\alpha, \beta, C > 0$ 使得对一切 $s, t \in [0, T]$ 均有增量矩界
>
> $$
> \mathbb{E}\bigl[d(X_t, X_s)^\alpha\bigr] \le C\,|t - s|^{1 + \beta},
> $$
>
>   则存在 $(X_t)$ 的连续修正 $(\widetilde{X}_t)_{t \in [0, T]}$（即对每个固定 $t$ 有 ${\mathbb{P}}(\widetilde{X}_t = X_t) = 1$），且对任意 $\gamma \in (0, \beta/\alpha)$，$\widetilde{X}$ 的样本轨道几乎必然在 $[0, T]$ 上满足 $\gamma$-Hölder 连续性，更有全局矩界 $\mathbb{E}\bigl[\sup_{s \neq t} \frac{d(\widetilde{X}_t, \widetilde{X}_s)^\alpha}{|t - s|^{\gamma\alpha}}\bigr] < \infty$。

**证明.** 借时间伸缩不妨设 $T = 1$。考虑第 $n$ 层二进网格 $D_n \coloneqq \{k 2^{-n} \mid 0 \le k \le 2^n\}$ 与二进有理集 $D \coloneqq \bigcup_{n=0}^\infty D_n$。对给定 $\gamma \in (0, \beta/\alpha)$，记第 $n$ 层相邻增量极大值 $M_n \coloneqq \max_{0 \le k < 2^n} d\bigl(X_{(k+1)2^{-n}}, X_{k 2^{-n}}\bigr)$。由并集界与 Markov 不等式：

$$
\begin{aligned}
{\mathbb{P}}\bigl(M_n \ge 2^{-\gamma n}\bigr)
    &\le \sum_{k=0}^{2^n - 1} 2^{\gamma\alpha n}\,\mathbb{E}\bigl[d(X_{(k+1)2^{-n}}, X_{k 2^{-n}})^\alpha\bigr] \\
    &\le C\,2^n \cdot 2^{\gamma\alpha n} \cdot 2^{-(1+\beta)n} = C\,2^{-(\beta - \gamma\alpha)n}.
\end{aligned}
$$

  因 $\beta - \gamma\alpha > 0$，级数 $\sum_n 2^{-(\beta-\gamma\alpha)n}$ 收敛。由第一 Borel–Cantelli 引理，存在几乎必然有限的随机指标 $N_0(\omega)$ 使一切 $n \ge N_0(\omega)$ 均有 $M_n(\omega) < 2^{-\gamma n}$。

  对任意 $s, t \in D$ 满足 $0 < t - s < 2^{-N_0(\omega)}$，选取唯一整数 $m \ge N_0(\omega)$ 使 $2^{-(m+1)} \le t - s < 2^{-m}$，再以标准二进链连接 $s$ 与 $t$：将区间 $[s, t]$ 拆分为至多各两段长度为 $2^{-n}$（$n \ge m$）的相邻二进子区间，由三角不等式立得

$$
d(X_t, X_s) \le 2\sum_{n=m}^{\infty} M_n \le \frac{2}{1 - 2^{-\gamma}}\,2^{-\gamma m}
    \le \frac{2^{1+\gamma}}{1 - 2^{-\gamma}}\,|t - s|^\gamma.
$$

  从而几乎必然地，$X|_D$ 在 $D$ 上一致 $\gamma$-Hölder 连续；利用 $(E, d)$ 完备性唯一连续延拓至 $[0, 1]$ 即得 $\gamma$-Hölder 连续过程 $\widetilde{X}$。对任意 $t \in [0, 1]$，选 $t_k \in D$ 使 $t_k \to t$；由条件矩界与 Markov 不等式知 $X_{t_k} \xrightarrow{{\mathbb{P}}} X_t$，同时 $\widetilde{X}_{t_k} = X_{t_k} \to \widetilde{X}_t$ a.s.，故 $\widetilde{X}_t = X_t$ a.s.。为得矩界，令 $K=\sup_{n\ge0}2^{\gamma n}M_n$。由 $\mathbb{E}[M_n^\alpha]\le C2^{-\beta n}$ 得 $\mathbb{E}[K^\alpha]\le C\sum_{n\ge0}2^{-(\beta-\gamma\alpha)n}<\infty$。将 $M_n\le K2^{-\gamma n}$ 代入上面的二进链估计并连续延拓，便知全局 Hölder 半范数至多为 $2^{1+\gamma}K/(1-2^{-\gamma})$。 $\blacksquare$

> [!IMPORTANT] 定理 3.4（Donsker 不变性原理（泛函中心极限定理））
> 设 $\xi_1, \xi_2, \dots$ 独立同分布，满足 $\mathbb{E}[\xi_1] = 0$ 与 $\operatorname{Var}(\xi_1) = 1$，记部分和 $S_0 \coloneqq 0,\; S_k \coloneqq \sum_{j=1}^k \xi_j$。在 Banach 空间 $(C([0, 1]), \|\cdot\|_\infty)$ 上定义分段线性插值随机游走
>
> $$
> \begin{aligned}
> W^{(n)}_t &\coloneqq \frac{1}{\sqrt{n}}\Bigl(S_{\lfloor nt \rfloor} + (nt - \lfloor nt \rfloor)\,\xi_{\lfloor nt \rfloor + 1}\Bigr)
> \end{aligned}
> $$
>
>   （$t \in [0, 1]$）。
>   则 $W^{(n)}$ 的分布列在 $C([0, 1])$ 上依概率测度弱收敛于标准布朗运动 $B$ 的分布（**Wiener 测度**）：$W^{(n)} \Rightarrow B$。特别地，对任意连续泛函 $F : C([0, 1]) \to {\mathbb{R}}$（例如路径极大值 $\sup_{t \in [0, 1]} w(t)$ 或积分 $\int_0^1 w(t)^2\,\mathrm{d} t$），均有 $F(W^{(n)}) \Rightarrow F(B)$。

  **证明主干（衔接卷三第 5 章 Prokhorov 紧性定理）**：证明分两步：(1) **有限维分布收敛**：对任意 $0 = t_0 < t_1 < \dots < t_k \le 1$，分段增量 $W^{(n)}_{t_j} - W^{(n)}_{t_{j-1}}$ 渐近独立（插值引入的端步误差为 $O_{{\mathbb{P}}}(n^{-1/2})$），由第 1 章中心极限定理与 Slutsky 引理知其联合依分布收敛于独立正态增量 $(B_{t_j} - B_{t_{j-1}})_{j=1}^k$；(2) **轨道空间胎紧性**：由卷三第 5 章 Prokhorov 定理与卷三第 2 章 Arzelà–Ascoli 定理（卷三第 2.3 节 Arzelà–Ascoli 定理），$\{W^{(n)}\}$ 在 $C([0, 1])$ 上弱相对紧当且仅当一致连续模满足 $\lim_{\delta\to 0^+}\limsup_{n\to\infty} {\mathbb{P}}\bigl(\sup_{|t-s|\le\delta}|W^{(n)}_t - W^{(n)}_s| > \varepsilon\bigr) = 0$（$\forall \varepsilon > 0$）。在存在四阶矩时直接验证 $\mathbb{E}[|W^{(n)}_t - W^{(n)}_s|^4] \lesssim |t - s|^2$ 并援引定理 3.3 的一致 Hölder 矩界即得胎紧性；一般二阶矩情形借 Etemadi 极大不等式与 CLT 截断同样证得胎紧。于是任意子列均含弱收敛子列，且其有限维分布必与 $B$ 一致，从而全列弱收敛于 Wiener 测度。

### 3.1.2 轨道粗糙度、强 Markov 性、反射原理与维数常返性

> [!IMPORTANT] 定理 3.5（布朗轨道的 Hölder 临界性、处处不可微性与二次变差）
> 设 $(B_t)_{t \ge 0}$ 为标准一维布朗运动。
>
> 1. **Hölder 边界**：对任意 $\alpha \in (0, 1/2)$，轨道几乎必然局部 $\alpha$-Hölder 连续；但对任何 $\alpha \ge 1/2$，轨道几乎必然在任意非退化区间上都不满足 $\alpha$-Hölder 连续（且对 $\alpha > 1/2$ 几乎必然处处不满足局部 $\alpha$-Hölder 连续）。
> 2. **处处不可微性**（Paley–Wiener–Zygmund 定理）：几乎必然不存在任何 $t \in [0, \infty)$ 使 $B_\cdot$ 在 $t$ 处有限可微。
> 3. **非零二次变差 $[B]_t = t$ 与无穷全变差**：对固定 $t > 0$ 及 $[0, t]$ 上任意分划 $\Pi = \{0 = t_0 < t_1 < \dots < t_m = t\}$，记网格直径 $|\Pi| \coloneqq \max_k (t_{k+1} - t_k)$ 与二次变差和 $Q_\Pi \coloneqq \sum_{k=0}^{m-1} (B_{t_{k+1}} - B_{t_k})^2$。则当 $|\Pi| \to 0$ 时，
>
> $$
> Q_\Pi \xrightarrow{\;L^2({\mathbb{P}})\;} t.
> $$
>
>     进而，沿任意满足 $\sum_n |\Pi_n| < \infty$ 的加密分划列，$Q_{\Pi_n} \to t$ a.s.，且全变差 $\sum_{k} |B_{t_{k+1}} - B_{t_k}| \to +\infty$ a.s.。

**(3) 完整证明与 (1)–(2) 核心思路.** **(3) 二次变差 $L^2$ 收敛**：记 $\Delta t_k = t_{k+1} - t_k$、$\Delta B_k = B_{t_{k+1}} - B_{t_k} \sim \mathcal{N}(0, \Delta t_k)$。则 $\mathbb{E}[(\Delta B_k)^2] = \Delta t_k$，故 $\mathbb{E}[Q_\Pi] = \sum_{k=0}^{m-1} \Delta t_k = t$。由于不同区间上的增量相互独立，且对 $Z \sim \mathcal{N}(0, 1)$ 有 $\operatorname{Var}(Z^2) = \mathbb{E}[Z^4] - (\mathbb{E}[Z^2])^2 = 3 - 1 = 2$，故 $\operatorname{Var}((\Delta B_k)^2) = 2(\Delta t_k)^2$，从而

$$
\mathbb{E}\bigl[(Q_\Pi - t)^2\bigr] = \operatorname{Var}(Q_\Pi) = \sum_{k=0}^{m-1} 2(\Delta t_k)^2 \le 2\,|\Pi|\sum_{k=0}^{m-1} \Delta t_k = 2 t\,|\Pi| \xrightarrow{|\Pi|\to 0} 0.
$$

  若 $\sum_{n=1}^\infty |\Pi_n| < \infty$，则由 Chebyshev 不等式 $\sum_n {\mathbb{P}}(|Q_{\Pi_n} - t| > \varepsilon) \le \frac{2t}{\varepsilon^2}\sum_n |\Pi_n| < \infty$，第一 Borel–Cantelli 引理立得 $Q_{\Pi_n} \to t$ a.s.。又因

$$
Q_{\Pi_n} \le \Bigl(\max_{0 \le k < m_n} |\Delta B_k|\Bigr) \sum_{k=0}^{m_n - 1} |\Delta B_k|,
$$

  而轨道在 $[0, t]$ 上一致连续蕴含 $\max_k |\Delta B_k| \to 0$，但左端趋于 $t > 0$，迫使全变差 $\sum_k |\Delta B_k| \to +\infty$ a.s.。

  **(1)–(2) 思路**：因 $\mathbb{E}[|B_t - B_s|^{2m}] = (2m-1)!!\,|t - s|^m$，Kolmogorov–Chentsov 连续性定理（定理 3.3）对任意 $\alpha < \frac{m-1}{2m}$ 给出局部 $\alpha$-Hölder 连续性，令 $m \to \infty$ 覆盖全部 $\alpha < 1/2$。为排除临界阶 $\alpha = 1/2$ 在任意非退化区间上的 Hölder 连续性，固定任意有理区间 $[p, q]$（$p < q$）及常数 $M > 0$，将 $[p, q]$ 等分为 $n$ 段步长 $h = (q - p)/n$ 的子区间；归一化增量 $Z_j \coloneqq \Delta B_j / \sqrt{h}$ 独立同分布于 $\mathcal{N}(0, 1)$，于是 ${\mathbb{P}}(\max_{1 \le j \le n} |Z_j| \le M) = {\mathbb{P}}(|Z_1| \le M)^n \to 0$（$n \to \infty$），对全体有理对 $(p, q)$ 与 $M \in {\mathbb{N}}$ 取可数并即知轨道几乎必然不在任何非退化区间上满足 $1/2$-Hölder 连续。对于任意 $\alpha \in (1/2, 1]$ 的处处不局部 $\alpha$-Hölder 连续性（特别当 $\alpha = 1$ 即 Paley–Wiener–Zygmund 处处不可微性），取正整数 $m > (\alpha - 1/2)^{-1}$：若某点 $t_0 \in [0, 1)$ 满足局部 $\alpha$-Hölder 条件 $|B_t - B_{t_0}| \le M|t - t_0|^\alpha$，则对充分大 $n$，紧邻 $t_0$ 右侧的连续 $m$ 段长度为 $1/n$ 的网格区间 $I_k, \dots, I_{k+m-1}$ 上的增量均受限于 $C_{m,\alpha} M n^{-\alpha}$；然而单段独立增量落入该区间的概率至多为 $O(n^{1/2 - \alpha})$，$m$ 段同时满足的概率为 $O(n^{-m(\alpha - 1/2)})$，对全部 $n$ 个起点 $k$ 求并集界仍有总概率 $\le C n^{1 - m(\alpha - 1/2)} \to 0$（如 $\alpha = 1$ 取 $m = 3$ 即得 $O(n^{-1/2}) \to 0$），故几乎必然处处不局部 $\alpha$-Hölder 连续且处处不可微。 $\blacksquare$

在独立平稳增量基础上，布朗运动具备精细的随机时不变性与强烈的空间维数依赖现象：

> [!IMPORTANT] 定理 3.6（布朗运动的强 Markov 性、Blumenthal 0–1 律、反射原理与维数常返性）
> 记布朗运动的右连续自然滤子为 $\mathcal{F}_{t+}^B \coloneqq \bigcap_{s > t}\sigma(B_u : 0 \le u \le s)$。
>
> 1. **强 Markov 性**：对任意几乎必然有限的 $(\mathcal{F}_{t+}^B)$-停时 $\tau$，平移过程 $\widetilde{B}_t \coloneqq B_{\tau + t} - B_\tau$（$t \ge 0$）是标准布朗运动，且**独立于** $\mathcal{F}_{\tau+}^B$。
> 2. **Blumenthal 0–1 律**：芽 $\sigma$-代数 $\mathcal{F}_{0+}^B$ 仅含概率 $0$ 或 $1$ 的事件。由此立得：一维标准布朗运动几乎必然在任意区间 $(0, \varepsilon)$ 内无穷多次穿越零点变号。
> 3. **反射原理**（Reflection Principle）：对一维标准布朗运动，记 $M_t \coloneqq \sup_{0 \le s \le t} B_s$ 与首次命中 $a > 0$ 的停时 $\tau_a \coloneqq \inf\{s \ge 0 \mid B_s = a\}$。则对一切 $x \le a$ 有 ${\mathbb{P}}(M_t \ge a,\; B_t \le x) = {\mathbb{P}}(B_t \ge 2a - x)$，特别地
>
> $$
> {\mathbb{P}}(M_t \ge a) = 2\,{\mathbb{P}}(B_t \ge a) = {\mathbb{P}}(|B_t| \ge a), \qquad \text{即 } M_t \stackrel{d}{=} |B_t|.
> $$
> 4. **维数常返与非常返临界（$d = 2$）**：设 $B_t$ 为 $d$ 维标准布朗运动：
>
> - $d = 1$：**点常返**，$\limsup_{t\to\infty} B_t = +\infty$ 且 $\liminf_{t\to\infty} B_t = -\infty$ a.s.，几乎必然无穷次命中任意单点；
> - $d = 2$：**邻域常返而单点极性**，几乎必然反复进入任意非空开球 $B_\varepsilon(x)$，但以概率 $1$ 永不命中任意给定异于起点的单点 $x \neq B_0$；
> - $d \ge 3$：**非常返**，几乎必然逃逸至无穷远：$\lim_{t\to\infty} |B_t| = +\infty$ a.s.。

**(2)–(4) 核心证明.** **(2)** 任取 $A \in \mathcal{F}_{0+}^B$ 与任意有界连续柱函数 $g(B_{t_1}, \dots, B_{t_k})$（$0 < t_1 < \dots < t_k$）。对充分小的 $\varepsilon \in (0, t_1)$，因为 $A \in \mathcal{F}_\varepsilon^B$ 独立于增量 $(B_{t_1}-B_\varepsilon, \dots, B_{t_k}-B_\varepsilon)$，有

$$
\mathbb{E}\bigl[\mathbf{1}_A\, g(B_{t_1}-B_\varepsilon, \dots, B_{t_k}-B_\varepsilon)\bigr]
    = {\mathbb{P}}(A)\,\mathbb{E}\bigl[g(B_{t_1}-B_\varepsilon, \dots, B_{t_k}-B_\varepsilon)\bigr].
$$

  令 $\varepsilon \downarrow 0$，由 $B_\varepsilon \to 0$ 与控制收敛得 $\mathbb{E}[\mathbf{1}_A g(B_{t_1},\dots,B_{t_k})] = {\mathbb{P}}(A)\mathbb{E}[g(B_{t_1},\dots,B_{t_k})]$，故 $A$ 独立于 $\sigma(B_t : t \ge 0) \supseteq \mathcal{F}_{0+}^B$，迫使 ${\mathbb{P}}(A) = {\mathbb{P}}(A)^2 \in \{0, 1\}$。记 $T_+ \coloneqq \inf\{t > 0 \mid B_t > 0\}$；因 $\{T_+ = 0\} \in \mathcal{F}_{0+}^B$ 且 ${\mathbb{P}}(T_+ = 0) \ge \lim_{t\downarrow 0}{\mathbb{P}}(B_t > 0) = \frac{1}{2} > 0$，故 ${\mathbb{P}}(T_+ = 0) = 1$；同理 ${\mathbb{P}}(\inf\{t>0\mid B_t < 0\} = 0) = 1$，从而在 $(0, \varepsilon)$ 内必无穷次变号。

  **(3)** 由 (1) 的强 Markov 性，在事件 $\{\tau_a \le t\} = \{M_t \ge a\}$ 上，停时之后过程 $\widetilde{B}_s = B_{\tau_a + s} - a$ 独立于 $\mathcal{F}_{\tau_a+}^B$ 且对称分布（$-\widetilde{B} \stackrel{d}{=} \widetilde{B}$）。故反射后的轨道在时刻 $t$ 满足 $\widetilde{B}_{t-\tau_a} \le x - a$（即 $B_t \le x$）与 $\widetilde{B}_{t-\tau_a} \ge a - x$（即 $B_t \ge 2a - x$，此事件自动蕴含 $M_t \ge a$）具有相同概率，即得 ${\mathbb{P}}(M_t \ge a,\, B_t \le x) = {\mathbb{P}}(B_t \ge 2a - x)$；取 $x = a$ 并相加得 ${\mathbb{P}}(M_t \ge a) = {\mathbb{P}}(M_t \ge a, B_t \le a) + {\mathbb{P}}(B_t > a) = 2{\mathbb{P}}(B_t \ge a)$。

  **(4)** 当 $d \ge 2$ 时，借卷三第 16 章 Laplace 算子径向调和基本解 $h(r)$（$d = 2$ 时 $h(r) = \ln r$；$d \ge 3$ 时 $h(r) = r^{2-d}$），由下方 Itô 公式（定理 3.8）与 $\Delta(h(|x|)) = 0$（$x \neq 0$）知 $h(|B_t|)$ 在球壳 $0 < r < |x| < R$ 内是局部鞅。记球面首中停时 $\tau_\rho \coloneqq \inf\{t \ge 0 \mid |B_t| = \rho\}$，对有界停止鞅 $h(|B_{t \wedge \tau_r \wedge \tau_R}|)$ 应用第 2 章可选停时定理，解得精确逃逸概率：

$$
{\mathbb{P}}_x(\tau_r < \tau_R) = \frac{h(R) - h(|x|)}{h(R) - h(r)}.
$$

  在 $d = 2$ 时：先固定 $r > 0$ 令 $R \to \infty$ 得 ${\mathbb{P}}_x(\tau_r < \infty) = \lim_{R\to\infty}\frac{\ln R - \ln|x|}{\ln R - \ln r} = 1$（邻域常返）；反之先固定 $R > |x|$ 令 $r \downarrow 0$ 得 ${\mathbb{P}}_x(\tau_0 < \tau_R) = 0$，再令 $R \to \infty$ 知 ${\mathbb{P}}_x(\tau_0 < \infty) = 0$（单点极性）。在 $d \ge 3$ 时，令 $R \to \infty$ 得 ${\mathbb{P}}_x(\tau_r < \infty) = (r/|x|)^{d-2} < 1$，表明轨道以正概率永不回访 $B_r(0)$；结合强 Markov 性沿指数递增球面迭代并用 Borel–Cantelli 立证 $|B_t| \to +\infty$ a.s.。 $\blacksquare$

## 3.2 Itô 随机微积分、SDE、Girsanov 与 PDE 对偶

### 3.2.1 Itô 随机积分、Itô 等距与 Itô 公式

因布朗路径全变差无穷，对一般连续被积过程 $H_s$，经典 Riemann–Stieltjes 积分 $\int_0^T H_s\,\mathrm{d} B_s$ 失效——例如当 $H=B$ 时，左端点、对称平均与右端点取样会给出不同极限。Itô 积分坚持**非预见性（左端点取样）**，在布朗滤子 $(\mathcal{F}_t)$ 上将积分构造为保内积的 Hilbert 等距算子：

> [!IMPORTANT] 定理 3.7（Itô 随机积分与 Itô 等距）
> 记 $L^2_{\mathrm{prog}}([0, T] \times \Omega)$ 为全体 $(\mathcal{F}_t)$-循序可测且满足 $\mathbb{E}\bigl[\int_0^T H_s^2\,\mathrm{d} s\bigr] < \infty$ 的过程空间。
>
> 1. 对初等适应阶梯过程 $H_t = \sum_{k=0}^{m-1} \xi_k \mathbf{1}_{(t_k, t_{k+1}]}(t)$（$0 = t_0 < \dots < t_m = T$，$\xi_k \in \mathcal{F}_{t_k}$ 有界），定义 $I(H) \coloneqq \sum_{k=0}^{m-1} \xi_k (B_{t_{k+1}} - B_{t_k})$。则满足**零均值**与 **Itô 等距**：
>
> $$
> \mathbb{E}[I(H)] = 0, \qquad \mathbb{E}\bigl[I(H)^2\bigr] = \mathbb{E}\!\left[\int_0^T H_s^2\,\mathrm{d} s\right].
> $$
> 2. 初等过程在 $L^2_{\mathrm{prog}}$ 中稠密，故 $I$ 唯一延拓为等距线性算子 $H \mapsto \int_0^T H_s\,\mathrm{d} B_s \in L^2(\Omega, \mathcal{F}_T, {\mathbb{P}})$。进一步，过程 $M_t \coloneqq \int_0^t H_s\,\mathrm{d} B_s$ 存在连续轨道修正，构成平方可积连续鞅，其二次变差为 $\langle M \rangle_t = \int_0^t H_s^2\,\mathrm{d} s$。

**证明.** 记 $\Delta B_k = B_{t_{k+1}} - B_{t_k}$。因 $\xi_k$ 仅依赖 $\mathcal{F}_{t_k}$ 而 $\Delta B_k \perp \mathcal{F}_{t_k}$，塔性质给出 $\mathbb{E}[\xi_k \Delta B_k] = \mathbb{E}[\xi_k\,\mathbb{E}[\Delta B_k \mid \mathcal{F}_{t_k}]] = 0$。展开平方：

$$
\mathbb{E}\bigl[I(H)^2\bigr] = \sum_{k=0}^{m-1} \mathbb{E}\bigl[\xi_k^2 (\Delta B_k)^2\bigr] + 2 \sum_{0 \le j < k < m} \mathbb{E}\bigl[\xi_j \xi_k \Delta B_j \Delta B_k\bigr].
$$

  对每一交叉项（$j < k$），$\xi_j \xi_k \Delta B_j$ 均 $\mathcal{F}_{t_k}$-可测，取条件期望 $\mathbb{E}[\cdot \mid \mathcal{F}_{t_k}]$ 得 $\mathbb{E}[\xi_j \xi_k \Delta B_j \mathbb{E}[\Delta B_k \mid \mathcal{F}_{t_k}]] = 0$。对每一对角项同样取 $\mathbb{E}[\cdot \mid \mathcal{F}_{t_k}]$ 得 $\mathbb{E}[\xi_k^2 \Delta t_k]$。求和即证 Itô 等距 $\mathbb{E}[I(H)^2] = \sum_k \mathbb{E}[\xi_k^2]\Delta t_k = \mathbb{E}[\int_0^T H_s^2\,\mathrm{d} s]$。

  通过截断、时间磨光卷积与阶梯逼近易证初等过程在 $L^2_{\mathrm{prog}}$ 中稠密（完备性使等距算子 $I$ 唯一延拓）。对逼近初等列 $H^{(n)} \to H$，记 $M_t^{(n)} = \int_0^t H_s^{(n)}\,\mathrm{d} B_s$ 为连续鞅；对差鞅应用第 2 章 Doob $L^2$ 极大不等式（定理 2.6）与 Itô 等距：

$$
\begin{aligned}
\mathbb{E}\!\left[\sup_{0 \le t \le T} \bigl|M_t^{(n)} - M_t^{(m)}\bigr|^2\right]
    &\le 4\,\mathbb{E}\!\left[\bigl|M_T^{(n)} - M_T^{(m)}\bigr|^2\right] \\
    &= 4\,\mathbb{E}\!\left[\int_0^T |H_s^{(n)} - H_s^{(m)}|^2\,\mathrm{d} s\right] \to 0.
\end{aligned}
$$

  抽取快速子列使右端 $\le 2^{-n}$，由 Borel–Cantelli 立得在 $[0, T]$ 上几乎必然一致收敛于连续鞅 $M_t$。最后通过停时局部化（$\tau_R = \inf\{t \mid \int_0^t H_s^2\,\mathrm{d} s \ge R\}$）可将积分延拓至一切满足 $\int_0^T H_s^2\,\mathrm{d} s < \infty$ a.s. 的循序可测过程，得到局部鞅。 $\blacksquare$

> [!WARNING] Itô 积分 vs Stratonovich 积分：鞅性与坐标不变性的抉择
> 比较布朗自积分 $\int_0^T B_s\,\mathrm{d} B_s$ 的两种离散化：左端点 Itô 和满足代数恒等式 $\sum B_{t_k}\Delta B_k = \frac{1}{2}B_T^2 - \frac{1}{2}\sum(\Delta B_k)^2 \xrightarrow{L^2} \frac{1}{2}(B_T^2 - T)$，是零均值鞅；而中点 **Stratonovich 积分** $\sum \frac{B_{t_k}+B_{t_{k+1}}}{2}\Delta B_k = \frac{1}{2}B_T^2 \eqqcolon \int_0^T B_s \circ \mathrm{d} B_s$ 严格保留经典 Newton 链式法则（从而在光滑流形坐标变换下保持不变，直连卷五微分几何与 Wong–Zakai 光滑噪声逼近极限），却**丧失了鞅性**（期望为 $\frac{1}{2}T \neq 0$）。一般地，对半鞅 $H$ 有换算律 $\int_0^t H_s \circ \mathrm{d} B_s = \int_0^t H_s\,\mathrm{d} B_s + \frac{1}{2}\langle H, B\rangle_t$。

> [!IMPORTANT] 定理 3.8（Itô 公式）
> 设 $X_t = X_0 + \int_0^t b_s\,\mathrm{d} s + \int_0^t \sigma_s\,\mathrm{d} B_s$ 为一维 Itô 过程（$b, \sigma$ 循序可测且 $\int_0^T (|b_s| + \sigma_s^2)\,\mathrm{d} s < \infty$ a.s.），$f \in C^{1,2}([0, T] \times {\mathbb{R}})$。则几乎必然对一切 $t \in [0, T]$ 成立
>
> $$
> \begin{aligned}
>     f(t, X_t) - f(0, X_0)
>     &= \int_0^t \Bigl(\partial_s f + b_s \partial_x f + \frac{1}{2}\sigma_s^2 \partial_{xx} f\Bigr)(s, X_s)\,\mathrm{d} s \\
>     &\quad + \int_0^t \sigma_s \partial_x f(s, X_s)\,\mathrm{d} B_s.
>   \end{aligned} \tag{3.1}
> $$
>
>   在 $d$ 维情形（$\mathrm{d} X_t = b_t\,\mathrm{d} t + \sigma_t\,\mathrm{d} B_t$，$B_t \in {\mathbb{R}}^m$），二阶项推广为 $\frac{1}{2}\sum_{i,j=1}^d (\sigma_t \sigma_t^\top)_{ij}\,\partial_{x_i x_j} f(t, X_t)\,\mathrm{d} t$（助记法则：$\mathrm{d} B_t^p\,\mathrm{d} B_t^q = \delta_{pq}\,\mathrm{d} t$，$\mathrm{d} t\,\mathrm{d} B_t = (\mathrm{d} t)^2 = 0$）。

**核心严格推导（$X_t = B_t$ 与 $f \in C_c^3({\mathbb{R}})$）.** 对 $[0, t]$ 取加密分划 $\Pi = \{0 = t_0 < \dots < t_m = t\}$（$|\Pi| \to 0$），记 $\Delta B_k = B_{t_{k+1}} - B_{t_k}$。逐段作二阶带余项 Taylor 展开：

$$
\begin{aligned}
f(B_t) - f(B_0)
    &= \underbrace{\sum_{k=0}^{m-1} f'(B_{t_k})\Delta B_k}_{I_1}
     + \underbrace{\frac{1}{2}\sum_{k=0}^{m-1} f''(B_{t_k})(\Delta B_k)^2}_{I_2} \\
    &\quad + \underbrace{\frac{1}{6}\sum_{k=0}^{m-1} f'''(\theta_k)(\Delta B_k)^3}_{I_3},
\end{aligned}
$$

  其中 $\theta_k$ 介于 $B_{t_k}$ 与 $B_{t_{k+1}}$ 之间。因 $f', f'', f'''$ 一致有界且连续：

1. 由 Itô 等距与控制收敛，$\mathbb{E}\bigl[\bigl(I_1 - \int_0^t f'(B_s)\,\mathrm{d} B_s\bigr)^2\bigr] = \mathbb{E}\bigl[\sum_k \int_{t_k}^{t_{k+1}} (f'(B_{t_k}) - f'(B_s))^2\,\mathrm{d} s\bigr] \to 0$，故 $I_1 \xrightarrow{L^2} \int_0^t f'(B_s)\,\mathrm{d} B_s$。
2. 将 $I_2$ 拆成 Riemann 和 $\frac{1}{2}\sum_k f''(B_{t_k})\Delta t_k \to \frac{1}{2}\int_0^t f''(B_s)\,\mathrm{d} s$（逐点连续函数积分）与零均值差项 $D_\Pi \coloneqq \frac{1}{2}\sum_k f''(B_{t_k})((\Delta B_k)^2 - \Delta t_k)$。利用条件期望易见 $D_\Pi$ 各项两两正交，故

$$
\begin{aligned}
\mathbb{E}[D_\Pi^2]
      &= \frac{1}{4}\sum_{k=0}^{m-1} \mathbb{E}\bigl[f''(B_{t_k})^2\bigr]\cdot 2(\Delta t_k)^2 \\
      &\le \frac{1}{2}\|f''\|_\infty^2\,t\,|\Pi| \xrightarrow{|\Pi|\to 0} 0.
\end{aligned}
$$
3. 三阶余项受限于 $|I_3| \le \frac{1}{6}\|f'''\|_\infty \bigl(\max_k |\Delta B_k|\bigr)\,Q_\Pi$。因 $\max_k |\Delta B_k| \to 0$ a.s. 且 $Q_\Pi \xrightarrow{L^2} t$，立得 $I_3 \xrightarrow{{\mathbb{P}}} 0$。

  合并三项并令 $|\Pi| \to 0$ 即证 $f(B_t) - f(B_0) = \int_0^t f'(B_s)\,\mathrm{d} B_s + \frac{1}{2}\int_0^t f''(B_s)\,\mathrm{d} s$。通过光滑磨光逼近 $C^{1,2}$、停时局部化 $\tau_R = \inf\{t \mid |X_t| \ge R\}$ 去除有界性限制，并对简单 Itô 过程取极限，即推广至一般公式 (3.1)。 $\blacksquare$

Itô 公式立刻交付两个极为基础的推论：其一仅凭鞅性与二次变差即可唯一识别布朗运动（下文 Girsanov 定理的证明枢纽）；其二将 Itô 公式从 $C^2$ 延拓至带尖角凸函数（如 $|x - a|$），引出刻画轨道停留密度的**布朗局部时**。

> [!IMPORTANT] 定理 3.9（Lévy 鞅特征定理）
> 设 $M_t = (M_t^1, \dots, M_t^d)$ 为初值 $M_0 = 0$ 的连续 $(\mathcal{F}_t)$-局部鞅。则 $M$ 是标准 $d$ 维 $(\mathcal{F}_t)$-布朗运动，当且仅当其二次协变差矩阵满足
>
> $$
> \langle M^i, M^j \rangle_t = \delta_{ij}\,t \qquad (\forall t \ge 0,\; 1 \le i, j \le d).
> $$

**证明.** 必要性由定理 3.5(3) 及分量独立性立得。证充分性：任固定 $\theta \in {\mathbb{R}}^d$，构造复值过程 $Z_t \coloneqq \exp\!\bigl(i\theta\cdot M_t + \frac{1}{2}|\theta|^2 t\bigr)$。对其实部与虚部应用多维 Itô 公式（定理 3.8）并代入 $\mathrm{d}\langle M^j, M^k\rangle_t = \delta_{jk}\,\mathrm{d} t$：

$$
\begin{aligned}
\mathrm{d} Z_t &= Z_t\biggl(i\theta\cdot\mathrm{d} M_t + \frac{1}{2}|\theta|^2\,\mathrm{d} t \\
    &\qquad\quad - \frac{1}{2}\sum_{j,k=1}^d \theta_j\theta_k\,\mathrm{d}\langle M^j, M^k\rangle_t\biggr) = i Z_t\,\theta\cdot\mathrm{d} M_t.
\end{aligned}
$$

  因 $|Z_t| = e^{\frac{1}{2}|\theta|^2 t}$ 在任意紧区间 $[0, T]$ 上一致有界，故连续局部鞅 $Z_t$ 是真鞅。对任意 $0 \le s < t$，由 $\mathbb{E}[Z_t \mid \mathcal{F}_s] = Z_s$ 移项立得

$$
\mathbb{E}\bigl[e^{i\theta\cdot(M_t - M_s)} \mid \mathcal{F}_s\bigr] = e^{-\frac{1}{2}|\theta|^2(t - s)}
$$

  对一切 $\theta \in {\mathbb{R}}^d$ 成立。
  右端不依赖 $\mathcal{F}_s$ 且恰为 $\mathcal{N}(0, (t-s)I_d)$ 的特征函数，故 $M_t - M_s$ 独立于 $\mathcal{F}_s$ 且服从 $\mathcal{N}(0, (t-s)I_d)$。结合轨道连续性与 $M_0 = 0$，即证 $M$ 为标准 $d$ 维布朗运动。 $\blacksquare$

> [!IMPORTANT] 定理 3.10（布朗局部时与 Tanaka 公式）
> 设 $(B_t)_{t \ge 0}$ 为一维标准布朗运动。对任意水平 $a \in {\mathbb{R}}$，存在连续、适应且单调不减的非负过程 $(L_t^a)_{t \ge 0}$（$L_0^a = 0$），称为 $B$ 在 $a$ 处的**布朗局部时**（local time），使得成立 **Tanaka 公式**（约定 $\operatorname{sgn}(0) \coloneqq -1$）：
>
> $$
> |B_t - a| = |B_0 - a| + \int_0^t \operatorname{sgn}(B_s - a)\,\mathrm{d} B_s + L_t^a.
> $$
>
>   过程 $L_t^a$ 仅在布朗零集 $\{s \mid B_s = a\}$ 上增长（即 $\int_0^t \mathbf{1}_{\{B_s \neq a\}}\,\mathrm{d} L_s^a = 0$），满足逼近刻画 $L_t^a = \lim_{\varepsilon \to 0^+} \frac{1}{2\varepsilon}\int_0^t \mathbf{1}_{\{|B_s - a| < \varepsilon\}}\,\mathrm{d} s$（依概率及 a.s.），并作为占有测度的密度满足**占有时间公式**：对一切非负 Borel 函数 $g$，
>
> $$
> \int_0^t g(B_s)\,\mathrm{d} s = \int_{\mathbb{R}} g(a)\,L_t^a\,\mathrm{d} a.
> $$

  **证明机制与凸函数推广**：函数 $f(x) = |x - a|$ 的分布二阶导数为 $2\delta_a$。选取对称光滑磨光核 $\rho_\varepsilon$ 构造光滑凸逼近 $f_\varepsilon(x)$ 使 $f_\varepsilon''(x) = 2\rho_\varepsilon(x - a)$ 且对 $x\ne a$ 有 $f_\varepsilon'(x) \to \operatorname{sgn}(x - a)$。在 $a$ 处导数为零，但 $\mathbb{E}\int_0^t\mathbf{1}_{\{B_s=a\}}\,\mathrm{d} s=0$，故不影响随机积分。对 $f_\varepsilon(B_t)$ 套用 Itô 公式得 $f_\varepsilon(B_t) - f_\varepsilon(B_0) = \int_0^t f_\varepsilon'(B_s)\,\mathrm{d} B_s + \int_0^t \rho_\varepsilon(B_s - a)\,\mathrm{d} s$；当 $\varepsilon \to 0^+$ 时，由 Itô 等距与控制收敛知随机积分项在 $L^2$ 中收敛于 $\int_0^t \operatorname{sgn}(B_s - a)\,\mathrm{d} B_s$，从而迫使漂移项 $\int_0^t \rho_\varepsilon(B_s - a)\,\mathrm{d} s$ 同样收敛于连续递增过程 $L_t^a$。更一般地，对任意凸函数 $f$（分布二阶导数为正 Radon 测度 $\mu_f = f''$，左导数为 $f'_-$），成立 **Itô–Tanaka–Meyer 公式**：

$$
f(B_t) - f(B_0) = \int_0^t f'_-(B_s)\,\mathrm{d} B_s + \frac{1}{2}\int_{\mathbb{R}} L_t^a\,\mu_f(\mathrm{d} a).
$$

### 3.2.2 SDE 适定性、Girsanov 定理与 Feynman–Kac/Fokker–Planck 对偶

考察 $d$ 维随机微分方程（SDE）

$$
\mathrm{d} X_t = b(t, X_t)\,\mathrm{d} t + \sigma(t, X_t)\,\mathrm{d} B_t, \qquad X_0 = \xi \in L^2(\mathcal{F}_0). \tag{3.2}
$$

> [!IMPORTANT] 定理 3.11（SDE 全局 Lipschitz 适定性）
> 设 Borel 可测系数 $b : [0, T] \times {\mathbb{R}}^d \to {\mathbb{R}}^d$ 与 $\sigma : [0, T] \times {\mathbb{R}}^d \to {\mathbb{R}}^{d \times m}$ 满足一致全局 Lipschitz 与线性增长条件：$|b(t, x) - b(t, y)| + \|\sigma(t, x) - \sigma(t, y)\|_{\mathrm{F}} \le L|x - y|$，且 $|b(t, x)| + \|\sigma(t, x)\|_{\mathrm{F}} \le L(1 + |x|)$。则 SDE (3.2) 存在路径唯一的连续适应强解，满足 $\mathbb{E}\bigl[\sup_{0 \le t \le T} |X_t|^2\bigr] < \infty$。

  **证明主干（卷三第 3 章 Banach 不动点 + 第 2 章 Doob 极大不等式）**：在完备空间 $\mathcal{H}_T \coloneqq \{X \text{ 适应连续} \mid \|X\|_{\mathcal{H}_T}^2 \coloneqq \mathbb{E}[\sup_{t\le T}|X_t|^2] < \infty\}$ 上定义 Picard 算子 $(\Phi X)_t \coloneqq \xi + \int_0^t b(s, X_s)\,\mathrm{d} s + \int_0^t \sigma(s, X_s)\,\mathrm{d} B_s$。结合 $(u+v)^2 \le 2u^2 + 2v^2$、Cauchy–Schwarz、Doob $L^2$ 极大不等式（常数 $4$）与 Itô 等距，得对任意 $t \in [0, T]$，

$$
\mathbb{E}\Bigl[\sup_{s \le t}|(\Phi X)_s - (\Phi Y)_s|^2\Bigr]
  \le 2(T + 4)L^2 \int_0^t \mathbb{E}\Bigl[\sup_{r \le s}|X_r - Y_r|^2\Bigr]\,\mathrm{d} s.
$$

模仿卷三第 3 章卷三第 3.1 节 Picard–Lindelöf 定理 引入 Bielecki 加权范数 $\|X\|_\lambda^2 \coloneqq \sup_{t \le T} e^{-\lambda t}\mathbb{E}[\sup_{s \le t}|X_s|^2]$（取 $\lambda = 4(T+4)L^2$），立得 $\|\Phi X - \Phi Y\|_\lambda \le \frac{1}{\sqrt{2}}\|X - Y\|_\lambda$，由 Banach 压缩映射原理即得存在唯一强解。

> [!IMPORTANT] 定理 3.12（Girsanov 测度变换定理）
> 设 $(\theta_t)_{0 \le t \le T}$ 为 ${\mathbb{R}}^m$ 值循序可测过程，满足 **Novikov 条件** $\mathbb{E}\bigl[\exp(\frac{1}{2}\int_0^T |\theta_s|^2\,\mathrm{d} s)\bigr] < \infty$。定义 Doléans–Dade 指数过程
>
> $$
> Z_t \coloneqq \exp\!\left(-\int_0^t \theta_s \cdot \mathrm{d} B_s - \frac{1}{2}\int_0^t |\theta_s|^2\,\mathrm{d} s\right), \qquad 0 \le t \le T.
> $$
>
>   则 $(Z_t)$ 为真鞅（$\mathbb{E}[Z_T] = 1$）；在等价概率测度 $\mathrm{d}\mathbb{Q} \coloneqq Z_T\,\mathrm{d}{\mathbb{P}}$ 下，漂移平移过程
>
> $$
> \widetilde{B}_t \coloneqq B_t + \int_0^t \theta_s\,\mathrm{d} s, \qquad 0 \le t \le T
> $$
>
>   是标准 $m$ 维布朗运动。

**核心验证（借 Itô 乘积法则与 Lévy 鞅特征）.** 由 Itô 公式立验 $\mathrm{d} Z_t = -Z_t \theta_t \cdot \mathrm{d} B_t$，故 $Z_t$ 为非负局部鞅；Novikov 条件保证其一致可积从而为真鞅（$\mathbb{Q}(\Omega) = \mathbb{E}[Z_T] = 1$）。为证 $\widetilde{B}_t$ 是 $\mathbb{Q}$-布朗运动，按 **Lévy 鞅特征定理**（定理 3.9），只需验证 $\widetilde{B}_t$ 是 $\mathbb{Q}$-局部鞅（二次变差因等价测度不变而恒为 $\langle \widetilde{B}\rangle_t = \langle B \rangle_t = t I_m$）。由 Bayes 条件期望法则（见下节定理 3.15 的证明），$\widetilde{B}_t$ 为 $\mathbb{Q}$-局部鞅等价于乘积 $Z_t \widetilde{B}_t$ 为 ${\mathbb{P}}$-局部鞅。直接套用 Itô 乘积法则（以 $m=1$ 为例）：

$$
\begin{aligned}
\mathrm{d}(Z_t \widetilde{B}_t)
    &= Z_t\,\mathrm{d}\widetilde{B}_t + \widetilde{B}_t\,\mathrm{d} Z_t + \mathrm{d}\langle Z, \widetilde{B}\rangle_t \\
    &= Z_t(\mathrm{d} B_t + \theta_t\,\mathrm{d} t) - \widetilde{B}_t Z_t \theta_t\,\mathrm{d} B_t - Z_t \theta_t\,\mathrm{d} t.
\end{aligned}
$$

  漂移项 $+Z_t \theta_t\,\mathrm{d} t$ 与二次协变差项 $-Z_t \theta_t\,\mathrm{d} t$ **精确抵消**。故 $Z_t \widetilde{B}_t$ 为 ${\mathbb{P}}$-局部鞅，证毕。 $\blacksquare$

Girsanov 定理是第 1 章 Cramér 指数倾移在连续时间路径空间上的无穷维推广：通过更换等价测度，可以添加或消除漂移项。将 Itô 扩散 (3.2) 的无穷小生成元 $\mathcal{L} u \coloneqq b \cdot \nabla u + \frac{1}{2}\operatorname{tr}(\sigma\sigma^\top \nabla^2 u)$ 与卷三第 16 章抛物 PDE 对接，便建立了概率论与偏微分方程之间的核心桥梁：

> [!IMPORTANT] 定理 3.13（Feynman–Kac 公式与 Kolmogorov/Fokker–Planck 前后向对偶）
> 1. **Feynman–Kac 表示**（Kolmogorov 后向方程）：设 SDE 系数满足定理 3.11 的条件，$u \in C^{1,2}([0, T] \times {\mathbb{R}}^d)$ 具有多项式增长，且解终值抛物 PDE（势函数 $V \ge -C$ 连续）：
>
> $$
> \partial_t u + \mathcal{L} u - V u = 0 \;\text{于 } [0, T) \times {\mathbb{R}}^d, \qquad u(T, x) = g(x).
> $$
>
>     则对任意 $(t, x) \in [0, T] \times {\mathbb{R}}^d$，$u$ 由从 $X_t = x$ 出发的 SDE 解 $X_s$ 显式表出：
>
> $$
> u(t, x) = \mathbb{E}^{t,x}\!\left[g(X_T)\exp\!\left(-\int_t^T V(X_r)\,\mathrm{d} r\right)\right].
> $$
> 2. **Fokker–Planck 方程**（Kolmogorov 前向方程）：若 $X_t$ 的概率密度 $p(t, x)$ 光滑衰减，则 $p$ 在分布意义下满足生成元形式伴随 $\mathcal{L}^*$ 驱动的前向守恒 PDE：
>
> $$
> \begin{aligned}
> \partial_t p(t, x) &= \mathcal{L}^* p(t, x) \\
>       &= -\nabla \cdot \bigl(b(t, x) p\bigr) + \frac{1}{2}\sum_{i,j=1}^d \partial_{x_i x_j}\Bigl(\bigl(\sigma\sigma^\top\bigr)_{ij}(t, x)\,p\Bigr).
> \end{aligned}
> $$

**证明.** (1) 令 $E_s \coloneqq \exp(-\int_t^s V(X_r)\,\mathrm{d} r)$ 并考察 $Y_s \coloneqq E_s u(s, X_s)$（$s \in [t, T]$）。由 Itô 公式，

$$
\begin{aligned}
\mathrm{d} Y_s &= E_s\bigl(\partial_s u + \mathcal{L} u - V u\bigr)(s, X_s)\,\mathrm{d} s \\
    &\quad + E_s \nabla u(s, X_s)\cdot \sigma(s, X_s)\,\mathrm{d} B_s.
\end{aligned}
$$

  因 $u$ 满足后向 PDE，漂移项恒为零。故 $Y_s$ 为局部鞅；利用多项式增长与停时局部化取期望即得 $u(t, x) = Y_t = \mathbb{E}^{t,x}[Y_T]$。
  (2) 对任意测试函数 $\varphi \in C_c^\infty({\mathbb{R}}^d)$，Itô 公式给出 $\frac{\mathrm{d}}{\mathrm{d} t}\mathbb{E}[\varphi(X_t)] = \mathbb{E}[\mathcal{L}\varphi(X_t)]$；写成密度积分并作第 9/16 章的分部积分即得 $\int \varphi\,(\partial_t p)\,\mathrm{d} x = \int (\mathcal{L}\varphi)\,p\,\mathrm{d} x = \int \varphi\,(\mathcal{L}^* p)\,\mathrm{d} x$，由 $\varphi$ 任意性立得 $\partial_t p = \mathcal{L}^* p$。 $\blacksquare$

### 3.2.3 Malliavin 随机变分演算与 Hörmander 次椭圆性概率证明

如何像经典微积分那样对 Wiener 空间上的随机泛函 $F(B)$ 求导与分部积分，并借此直接判定退化扩散过程是否具有光滑转移密度？**Malliavin 演算**（Malliavin calculus）将卷三第 15 章 Sobolev 理论移植到了无穷维高斯路径空间。

记 **Cameron–Martin 空间**为 Hilbert 空间 $H \coloneqq L^2([0, T]; {\mathbb{R}}^m)$，对 $h \in H$ 记 Wiener 随机积分 $W(h) \coloneqq \int_0^T h_s \cdot \mathrm{d} B_s$。对光滑柱泛函 $F = f\bigl(W(h_1), \dots, W(h_k)\bigr)$（$f \in C_b^\infty({\mathbb{R}}^k)$），定义其 **Malliavin 导数**（Malliavin derivative）$DF \in L^2(\Omega; H)$ 为

$$
D_t F \coloneqq \sum_{j=1}^{k} \partial_j f\bigl(W(h_1), \dots, W(h_k)\bigr)\,h_j(t), \qquad t \in [0, T].
$$

几何上，$\langle DF, h \rangle_H = \left.\frac{\mathrm{d}}{\mathrm{d}\varepsilon}\right|_{\varepsilon=0} F\bigl(B + \varepsilon\int_0^\cdot h_s\,\mathrm{d} s\bigr)$ 正是沿容许平移方向（即 Girsanov 定理 3.12 中保持测度等价的绝对连续平移）的方向导数。利用高斯分部积分可证算子 $D$ 从 $L^2(\Omega)$ 到 $L^2(\Omega; H)$ 是**可闭的**，记其闭包定义域为 **Watanabe–Sobolev 空间** $\mathbb{D}^{1,2}$（配范数 $\|F\|_{\mathbb{D}^{1,2}}^2 \coloneqq \mathbb{E}[F^2] + \mathbb{E}[\|DF\|_H^2]$，类似定义高阶光滑泛函空间 $\mathbb{D}^\infty = \bigcap_{k,p} \mathbb{D}^{k,p}$）。

定义 $D$ 的 $L^2$-伴随算子 $\delta : \operatorname{Dom}(\delta) \subseteq L^2(\Omega; H) \to L^2(\Omega)$ 为 **Skorokhod 散度算子**（Skorokhod integral / divergence）：

$$
\mathbb{E}\bigl[\langle DF, u \rangle_H\bigr] = \mathbb{E}\bigl[F\,\delta(u)\bigr] \tag{3.3}
$$

对一切 $F \in \mathbb{D}^{1,2}$ 与 $u \in \operatorname{Dom}(\delta)$ 成立。
散度算子 $\delta$ 将 Itô 随机积分推广至非适应过程：对任意适应过程 $u \in L^2_{\mathrm{prog}}([0, T]\times\Omega; {\mathbb{R}}^m)$，恰有 $u \in \operatorname{Dom}(\delta)$ 且 $\delta(u) = \int_0^T u_s \cdot \mathrm{d} B_s$。此外，由对偶公式立得 **Clark–Ocone 公式**：对任意 $F \in \mathbb{D}^{1,2}$，

$$
F = \mathbb{E}[F] + \int_0^T \mathbb{E}\bigl[D_t F \mid \mathcal{F}_t^B\bigr]\cdot\mathrm{d} B_t,
$$

为第 2 章 Itô 鞅表示定理（定理 2.15）给出了被积过程的显式解析表达式。

对向量值光滑泛函 $F = (F^1, \dots, F^d) \in (\mathbb{D}^\infty)^d$，定义对称半正定的 **Malliavin 协方差矩阵** $\gamma_F \coloneqq \bigl(\langle DF^i, DF^j \rangle_H\bigr)_{1 \le i,j \le d}$。利用链式法则 $D(\varphi(F)) = \sum_j (\partial_j\varphi)(F) DF^j$ 与对偶式 (3.3)，立即导出 Malliavin 分部积分及其在退化 PDE 正则性中的重要应用：

> [!IMPORTANT] 定理 3.14（Malliavin 分部积分与 Hörmander 次椭圆性概率定理）
> 1. **Malliavin 分部积分与光滑密度判准**：设 $F \in (\mathbb{D}^\infty)^d$ 的 Malliavin 矩阵满足非退化条件 $(\det\gamma_F)^{-1} \in \bigcap_{p \ge 1} L^p(\Omega)$。则对任意多重指标 $\alpha$ 与 $G \in \mathbb{D}^\infty$，存在权重 $H_\alpha(F, G) \in \bigcap_{p \ge 1} L^p(\Omega)$ 使对一切 $\varphi \in C_b^\infty({\mathbb{R}}^d)$ 有
>
> $$
> \mathbb{E}\bigl[(\partial^\alpha \varphi)(F)\,G\bigr] = \mathbb{E}\bigl[\varphi(F)\,H_\alpha(F, G)\bigr].
> $$
>
>     特别地，$|\mathbb{E}[(\partial^\alpha \varphi)(F)]| \le C_\alpha\|\varphi\|_\infty$ 对一切 $\alpha$ 成立，由 Fourier 变换与卷三第 15 章 Sobolev 嵌入立知 $F$ 的分布具有**无穷次光滑密度** $p_F \in C^\infty({\mathbb{R}}^d)$。
> 2. **Hörmander 平方和次椭圆性定理（概率路线）**：考虑 Stratonovich SDE $\mathrm{d} X_t = V_0(X_t)\,\mathrm{d} t + \sum_{k=1}^m V_k(X_t)\circ\mathrm{d} B_t^k$（$X_0 = x_0 \in {\mathbb{R}}^d$，$V_0, \dots, V_m \in C_b^\infty({\mathbb{R}}^d; {\mathbb{R}}^d)$），其生成元为 $\mathcal{L} = V_0 + \frac{1}{2}\sum_{k=1}^m V_k^2$（即便 $m < d$ 高度退化而不满足卷三第 16 章一致椭圆性）。若向量场族 $\{V_1, \dots, V_m\}$ 连同全体迭代 Lie 括号 $[V_i, V_j]$（含与漂移 $V_0$ 形成的括号）在 $x_0$ 处张成整个 ${\mathbb{R}}^d$（**Hörmander 括号条件**），则对任意 $t > 0$，解 $X_t$ 的分布均存在光滑转移密度 $p_t(x_0, y) \in C^\infty({\mathbb{R}}^d)$。

  **概率证明主干（贯通卷三第 18 章与第 3 章）**：(1) 对一阶偏导，由 $\langle D(\varphi(F)), DF^j\rangle_H = \sum_i (\partial_i\varphi)(F)\gamma_F^{ij}$ 乘以逆矩阵 $\sigma_F = \gamma_F^{-1}$ 再由 (3.3) 把 $D$ 转置为 $\delta$ 即得 $H_{(i)}(F, G) = \delta\bigl(\sum_j G\,\sigma_F^{ij} DF^j\bigr)$，递归即得任意阶 $\alpha$。(2) 令流 Jacobian $J_t \coloneqq \partial_{x_0} X_t$，直接对 SDE 求 Malliavin 导数得 $D_s^k X_t = J_t J_s^{-1} V_k(X_s)\mathbf{1}_{s \le t}$，从而 $\gamma_{X_t} = J_t C_t J_t^\top$，其中约化 Malliavin 矩阵为 $C_t \coloneqq \sum_{k=1}^m \int_0^t (J_s^{-1}V_k(X_s))(J_s^{-1}V_k(X_s))^\top\,\mathrm{d} s$。对固定单位向量 $v$，若 $v^\top C_t v\le\varepsilon$，则各 $v^\top J_s^{-1}V_k(X_s)$ 的时间 $L^2$ 范数至多为 $\sqrt\varepsilon$。利用轨道 Hölder 范数的矩界、 Stratonovich 微分法则 $\mathrm{d}(J_s^{-1}W(X_s)) = J_s^{-1}[V_0, W](X_s)\,\mathrm{d} s + \sum_j J_s^{-1}[V_j, W](X_s)\circ\mathrm{d} B_s^j$ 与 **Norris 引理**，对任意 $p>0$，除去概率为 $O(\varepsilon^p)$ 的例外事件，可逐层推出括号生成所需的有限多个投影 $v^\top J_s^{-1}[V_{i_1}, [\dots, V_{i_r}]](X_s)$ 在 $s=0$ 同步趋零，与括号张成条件矛盾。估计对固定方向一致，结合球面的有限网与 $\|C_t\|$ 的各阶矩界可得 ${\mathbb{P}}(\lambda_{\min}(C_t)\le\varepsilon)=O(\varepsilon^p)$ 对任意 $p>0$ 成立。故 $(\det C_t)^{-1} \in \bigcap_{p \ge 1} L^p$，由 (1) 立得光滑转移密度，从随机分析路径独立再现了卷三第 18 章微局部分析的次椭圆正则性定理。

## 3.3 随机滤波与随机最优控制（HJB 方程）

### 3.3.1 Kallianpur–Striebel 公式与 Kalman–Bucy 线性高斯滤波

现实系统往往无法直接观测真实状态 $X_t \in {\mathbb{R}}^d$，只能获取混入白噪声的连续观测流 $Y_t \in {\mathbb{R}}^p$：

$$
\mathrm{d} X_t = b(X_t)\,\mathrm{d} t + \sigma(X_t)\,\mathrm{d} W_t, \qquad \mathrm{d} Y_t = h(X_t)\,\mathrm{d} t + \mathrm{d} V_t, \quad Y_0 = 0,
$$

其中布朗运动 $W \perp V$。记观测滤子 $\mathcal{Y}_t \coloneqq \sigma(Y_s : 0 \le s \le t)$。按第 2 章定理 2.2，最小均方滤波估计正是条件分布 $\pi_t(f) \coloneqq \mathbb{E}^{\mathbb{P}}[f(X_t) \mid \mathcal{Y}_t]$。

> [!IMPORTANT] 定理 3.15（Kallianpur–Striebel 贝叶斯参考测度公式）
> 设 $\Lambda_t \coloneqq \exp\bigl(\int_0^t h(X_s)\cdot \mathrm{d} Y_s - \frac{1}{2}\int_0^t |h(X_s)|^2\,\mathrm{d} s\bigr)$ 满足 Girsanov 条件，定义参考测度 $\mathrm{d}\mathbb{Q} \coloneqq \Lambda_T^{-1}\,\mathrm{d}{\mathbb{P}}$，使得在 $\mathbb{Q}$ 下 $Y_t$ 是**独立于信号 $X$ 的标准布朗运动**。则对任意有界可测函数 $f$，
>
> $$
> \pi_t(f) = \mathbb{E}^{\mathbb{P}}\bigl[f(X_t) \mid \mathcal{Y}_t\bigr]
>     = \frac{\mathbb{E}^{\mathbb{Q}}\bigl[f(X_t)\Lambda_t \mid \mathcal{Y}_t\bigr]}{\mathbb{E}^{\mathbb{Q}}\bigl[\Lambda_t \mid \mathcal{Y}_t\bigr]} \qquad \text{a.s.}
> $$

**证明.** 记右端分子为 $\rho_t(f) \coloneqq \mathbb{E}^{\mathbb{Q}}[f(X_t)\Lambda_t \mid \mathcal{Y}_t]$，分母为 $\rho_t(1) > 0$，显然 $\rho_t(f)/\rho_t(1)$ 是 $\mathcal{Y}_t$-可测的。只需检验定义：任取 $A \in \mathcal{Y}_t$，利用 $\mathrm{d}{\mathbb{P}}|_{\mathcal{F}_t} = \Lambda_t\,\mathrm{d}\mathbb{Q}|_{\mathcal{F}_t}$ 及 $\mathcal{Y}_t$-可测因子可取出条件期望：

$$
\begin{aligned}
\mathbb{E}^{\mathbb{P}}\!\left[\mathbf{1}_A \frac{\rho_t(f)}{\rho_t(1)}\right]
    &= \mathbb{E}^{\mathbb{Q}}\!\left[\mathbf{1}_A \frac{\rho_t(f)}{\rho_t(1)}\Lambda_t\right]
     = \mathbb{E}^{\mathbb{Q}}\!\left[\mathbf{1}_A \frac{\rho_t(f)}{\rho_t(1)}\,\mathbb{E}^{\mathbb{Q}}[\Lambda_t \mid \mathcal{Y}_t]\right] \\
    &= \mathbb{E}^{\mathbb{Q}}\!\left[\mathbf{1}_A\,\rho_t(f)\right]
     = \mathbb{E}^{\mathbb{Q}}\!\left[\mathbf{1}_A f(X_t)\Lambda_t\right]
     = \mathbb{E}^{\mathbb{P}}\bigl[\mathbf{1}_A f(X_t)\bigr].
\end{aligned}
$$ $\blacksquare$

由于在参考测度 $\mathbb{Q}$ 下 $X$ 与 $Y$ 独立，对未归一化滤波测度 $\rho_t(f)$ 应用 Itô 公式立刻得到**线性 Zakai 方程** $\mathrm{d}\rho_t(f) = \rho_t(\mathcal{L} f)\,\mathrm{d} t + \rho_t(h^\top f)\,\mathrm{d} Y_t$（归一化即得非线性 Kushner–Stratonovich 方程）。在线性高斯情形，Zakai 密度方程保持精确的高斯封闭解，从而缩约成有限维闭式滤波：

> [!IMPORTANT] 定理 3.16（Kalman–Bucy 线性高斯滤波方程）
> 考察线性高斯系统 $\mathrm{d} X_t = A X_t\,\mathrm{d} t + G\,\mathrm{d} W_t$（$X_0 \sim \mathcal{N}(m_0, P_0)$ 且与 $W, V$ 独立）与线性观测 $\mathrm{d} Y_t = C X_t\,\mathrm{d} t + R^{1/2}\,\mathrm{d} V_t$（$R \succ 0$）。则条件分布 ${\mathbb{P}}(X_t \in \cdot \mid \mathcal{Y}_t)$ 恒为高斯分布 $\mathcal{N}(\hat{X}_t, P_t)$，其中最优滤波均值 $\hat{X}_t = \mathbb{E}[X_t \mid \mathcal{Y}_t]$（$\hat{X}_0 = m_0$）与确定性误差协方差矩阵 $P_t = \mathbb{E}[(X_t - \hat{X}_t)(X_t - \hat{X}_t)^\top]$ 满足耦合 SDE 与矩阵 **Riccati 微分方程**：
>
> $$
> \begin{aligned}
> \mathrm{d}\hat{X}_t &= A\hat{X}_t\,\mathrm{d} t + K_t\bigl(\mathrm{d} Y_t - C\hat{X}_t\,\mathrm{d} t\bigr), \qquad K_t \coloneqq P_t C^\top R^{-1}, \\
>     \dot{P}_t &= A P_t + P_t A^\top + G G^\top - P_t C^\top R^{-1} C P_t, \qquad P_0 = \operatorname{Cov}(X_0).
> \end{aligned}
> $$
>
>   其中 $\mathrm{d} I_t \coloneqq R^{-1/2}(\mathrm{d} Y_t - C\hat{X}_t\,\mathrm{d} t)$ 构成关于观测滤子 $\mathcal{Y}_t$ 的标准布朗运动（称为**创新过程**）。

### 3.3.2 动态规划原理与 HJB 验证定理

考虑受控扩散 $\mathrm{d} X_s^u = b(s, X_s^u, u_s)\,\mathrm{d} s + \sigma(s, X_s^u, u_s)\,\mathrm{d} B_s$（$s \in [t, T],\, X_t^u = x$），控制策略 $u_s$ 取值于动作集 $U$。记状态-动作成本与值函数：

$$
J(t, x; u) \coloneqq \mathbb{E}^{t,x}\!\left[\int_t^T \ell(s, X_s^u, u_s)\,\mathrm{d} s + g(X_T^u)\right], \qquad
  V(t, x) \coloneqq \inf_{u \in \mathcal{U}} J(t, x; u).
$$

记给定动作 $a \in U$ 时的受控生成元 $\mathcal{L}^a \varphi(t, x) \coloneqq b(t, x, a)\cdot\nabla\varphi + \frac{1}{2}\operatorname{tr}(\sigma\sigma^\top(t, x, a)\nabla^2\varphi)$。由 Bellman 动态规划原理（$V(t, x) = \inf_u \mathbb{E}[\int_t^{t+h} \ell\,\mathrm{d} s + V(t+h, X_{t+h}^u)]$）令 $h \to 0^+$，导出二阶完全非线性 **Hamilton–Jacobi–Bellman（HJB）方程**：

$$
\partial_t W(t, x) + \inf_{a \in U}\Bigl\{\mathcal{L}^a W(t, x) + \ell(t, x, a)\Bigr\} = 0, \qquad W(T, x) = g(x). \tag{3.4}
$$

> [!IMPORTANT] 定理 3.17（HJB 光滑验证定理）
> 设 $W \in C^{1,2}([0, T] \times {\mathbb{R}}^d)$ 满足 HJB 方程 (3.4)。记 $\mathcal{K}$ 为全体使随机积分 $\int_t^\cdot \nabla W(s, X_s^u)\cdot \sigma(s, X_s^u, u_s)\,\mathrm{d} B_s$ 成为**真鞅**（而不仅是局部鞅）的容许适应控制类。则：
>
> 1. 对一切 $u \in \mathcal{K}$ 均有 $W(t, x) \le J(t, x; u)$（取容许控制类 $\mathcal{U} = \mathcal{K}$ 时即有 $W \le V$）；
> 2. 取 $\mathcal{U}=\mathcal{K}$。若存在反馈映射 $a^*(s, x) \in \arg\min_{a \in U}\{\mathcal{L}^a W(s, x) + \ell(s, x, a)\}$ 使得闭环控制 $u_s^* \coloneqq a^*(s, X_s^{u^*})$ 诱导唯一强解且 $u^* \in \mathcal{K}$，则 $W(t, x) = J(t, x; u^*) = V(t, x)$，且 Markov 反馈策略 $u^*$ 在**全体适应控制类 $\mathcal{K}$ 中达到全局最优**。

**证明.** 任取 $u \in \mathcal{K}$。将 Itô 公式（定理 3.8）应用于 $W(s, X_s^u)$ 于 $[t, T]$ 上并取期望，利用真鞅条件使随机积分期望严格归零：

$$
\mathbb{E}^{t,x}\bigl[W(T, X_T^u)\bigr] - W(t, x)
    = \mathbb{E}^{t,x}\!\left[\int_t^T \bigl(\partial_s W + \mathcal{L}^{u_s} W\bigr)(s, X_s^u)\,\mathrm{d} s\right].
$$

  移项并代入终值条件 $W(T, x) = g(x)$ 与 HJB 不等式 $-(\partial_s W + \mathcal{L}^{u_s} W) \le \ell(s, x, u_s)$，立得

$$
\begin{aligned}
W(t, x)
    &= \mathbb{E}^{t,x}\!\left[g(X_T^u) - \int_t^T \bigl(\partial_s W + \mathcal{L}^{u_s} W\bigr)(s, X_s^u)\,\mathrm{d} s\right] \\
    &\le \mathbb{E}^{t,x}\!\left[g(X_T^u) + \int_t^T \ell(s, X_s^u, u_s)\,\mathrm{d} s\right] = J(t, x; u).
\end{aligned}
$$

  当取 $u = u^*$ 时，极小化选取使上述不等式在每一 $(s, x)$ 逐点取等号，从而 $W(t, x) = J(t, x; u^*) \ge V(t, x) \ge W(t, x)$，全部等号同时成立。 $\blacksquare$

> **注 3.18（与卷三第 17 章粘性解及卷十强化学习的衔接）**：
  当扩散矩阵 $\sigma$ 退化（甚至确定性 $\sigma = 0$）或动作集 $U$ 带约束时，值函数 $V$ 往往仅连续而出现“扭结”，不再属于 $C^{1,2}$。此时卷三第 17 章的 **Crandall–Lions 粘性解理论**在满足动态规划原理和比较原理等条件下，给出值函数 $V$ 的粘性解刻画与唯一性。连续时间最优控制与策略梯度可参见卷十第 14 章。

## 3.4 超越半鞅：Lyons 粗糙路径、Signature 与奇异 SPDE

### 3.4.1 Lyons 粗糙路径与路径 Signature 代数

当驱动噪声不再是半鞅时——例如 Hurst 指数 $H \in (1/3, 1/2)$ 的反持续性负相关分数布朗运动 $B^H$，其轨道比布朗运动更粗糙，也不同于 $H \in (1/2, 1)$ 时的长程正相关情形——鞅论与 Itô 等距便不再适用。古典 Young 积分定理指出：对 $X \in C^\alpha,\, Y \in C^\beta$，当 $\alpha + \beta > 1$ 时 Riemann–Stieltjes 积分 $(X, Y) \mapsto \int Y\,\mathrm{d} X$ 可连续定义，但当 $\alpha=\beta\le 1/2$（如布朗运动 $C^{1/2-\varepsilon}$）时，朴素路径积分一般不再能作为连续双线性映射延拓。Lyons 粗糙路径理论的核心思想在于：若希望受控微分方程 $\mathrm{d} Y_t = f(Y_t)\,\mathrm{d} X_t$ 的解映射 $X \mapsto Y$ 恢复**确定性连续性**，只需在 Hölder 指数 $\alpha \in (1/3, 1/2]$ 时为路径 $X$ **补充二阶迭代面积**。

> [!NOTE] 定义 3.19（$\alpha$-粗糙路径与路径 Signature）
> 1. 设 $\alpha \in (1/3, 1/2]$。称二元组 $\mathbf{X} = (X, \mathbb{X})$ 为 ${\mathbb{R}}^d$ 上的 **$\alpha$-粗糙路径**，若一阶增量 $X_{s,t} = X_t - X_s \in {\mathbb{R}}^d$ 与二阶张量场 $\mathbb{X}_{s,t} \in {\mathbb{R}}^d \otimes {\mathbb{R}}^d$（直观代表 $\int_s^t X_{s,u}\otimes\mathrm{d} X_u$）满足解析界 $|X_{s,t}| \lesssim |t-s|^\alpha$、$|\mathbb{X}_{s,t}| \lesssim |t-s|^{2\alpha}$，以及代数拼接律——**Chen 恒等式**：
>
> $$
> \mathbb{X}_{s,t} - \mathbb{X}_{s,u} - \mathbb{X}_{u,t} = X_{s,u} \otimes X_{u,t}, \qquad \forall s \le u \le t.
> $$
> 2. 对连续有界变差（或几何粗糙）路径 $X : [a, b] \to {\mathbb{R}}^d$，其**路径 Signature** $S(X)_{a,b}$ 是张量代数 $T(({\mathbb{R}}^d)) = \prod_{k=0}^\infty ({\mathbb{R}}^d)^{\otimes k}$ 中由全体 $k$ 重迭代积分组成的无穷序列（空字分量 $S(X)^\emptyset_{a,b} = 1$）：
>
> $$
> S(X)^{i_1, \dots, i_k}_{a,b} \coloneqq \int_{a < u_1 < \dots < u_k < b} \mathrm{d} X^{i_1}_{u_1} \cdots \mathrm{d} X^{i_k}_{u_k}.
> $$

在增强路径 $\mathbf{X} = (X, \mathbb{X})$ 上，对满足 Gubinelli 导数 $Y' \in C^\alpha$ 且具有局域展开 $Y_t = Y_s + Y'_s X_{s,t} + R^Y_{s,t}$ 及余项界 $|R^Y_{s,t}| = O(|t-s|^{2\alpha})$ 的**受控粗糙路径** $(Y, Y')$，结合 Chen 恒等式可得补偿局域近似 $\Xi_{s,t} \coloneqq Y_s X_{s,t} + Y'_s \mathbb{X}_{s,t}$ 的三点拼接误差为 $\Xi_{s,t} - \Xi_{s,u} - \Xi_{u,t} = -R^Y_{s,u} X_{u,t} - (Y'_u - Y'_s)\mathbb{X}_{u,t} = O(|t-s|^{3\alpha})$。因 $3\alpha > 1$，由缝合引理知补偿 Riemann 和 $\sum (Y_{t_k} X_{t_k, t_{k+1}} + Y'_{t_k} \mathbb{X}_{t_k, t_{k+1}})$ 必然收敛，这正是 **Lyons 万有极限定理**的核心机制：Itô 积分与 Stratonovich 积分的分野，在粗糙路径视角下不过是对同一条布朗轨道选取了两种相差 $\frac{1}{2}(t-s)I_d$ 的二阶提升 $\mathbb{B}^{\text{Strat}}_{s,t} = \mathbb{B}^{\text{Itô}}_{s,t} + \frac{1}{2}(t-s)I_d$（二者反对称 **Lévy 有向面积**完全相同）。

对于几何路径的 Signature，不仅满足张量乘法形式的 Chen 恒等式 $S(X)_{a,c} = S(X)_{a,b} \otimes S(X)_{b,c}$，还满足如下**洗牌积恒等式**（Shuffle Product）：对任意两个词 $I = (i_1,\dots,i_k)$ 与 $J = (j_1,\dots,j_m)$，

$$
S(X)^I_{a,b}\, S(X)^J_{a,b} = \sum_{K \in I \mathbin{\sqcup\mkern-3mu\sqcup} J} S(X)^K_{a,b},
$$

其中 $I \mathbin{\sqcup\mkern-3mu\sqcup} J$ 为保持各自内部顺序的全体 $(k, m)$-洗牌交错重排（计重数，如 $(1) \mathbin{\sqcup\mkern-3mu\sqcup} (2) = \{(1,2), (2,1)\}$）。因此 Signature 坐标的线性组合自动对乘法封闭，构成含常函数 $1$ 的子代数。需要警惕的是，Signature 存在三大天然核障碍导致不直接分点：(i) 平移不变性 $S(X + c) = S(X)$；(ii) 单调时间重参数化不变性；(iii) 沿原路折返的树状路径 $Y * \overleftarrow{Y}$ 具有平凡 Signature $1$。只需对路径作固定起点的时间增广 $\widehat{X}_t = (t, X_t)$（单调时间分量消除重参数化与折返退化），由卷三第 2 章 **Stone–Weierstrass 定理**即立得 Signature 线性泛函在变差范数下紧的连续有界变差路径集上的**万有逼近性质**——如今已依托 `Diffrax` 与 `iisignature` 广泛应用于时间序列学习与粗糙微分方程求解。

### 3.4.2 半线性 SPDE：Da Prato–Zabczyk 温和解与随机热方程

在探讨需要重整化的奇异随机偏微分方程之前，先在可分 Hilbert 空间 $H$（如 $L^2({\mathbb{T}}^d)$）上建立**经典半线性随机偏微分方程**（SPDE）的半群框架，它自然综合了卷三第 16 章的 Hille–Yosida $C_0$-半群与本章的 Itô 随机积分。

设 $U$ 为可分 Hilbert 空间，$Q \in \mathcal{B}(U)$ 为非负自伴算子（特征基 $\{e_k\}$ 对应特征值 $\lambda_k \ge 0$）。当 $\operatorname{tr}(Q) = \sum_k \lambda_k < \infty$ 时，级数 $W_t \coloneqq \sum_{k=1}^\infty \sqrt{\lambda_k}\,\beta_k(t)e_k$（$\{\beta_k\}$ 为独立一维标准布朗运动）在 $L^2(\Omega; U)$ 中收敛，称为 **$Q$-Wiener 过程**；若取 $Q = I$，则级数仅在更宽广的分布空间中收敛，称为**圆柱 Wiener 过程**（其时间形式导数即**时空白噪声** $\xi = \dot{W}$）。考虑无穷维抽象半线性 SPDE：

$$
\mathrm{d} X_t = \bigl(A X_t + F(X_t)\bigr)\,\mathrm{d} t + B(X_t)\,\mathrm{d} W_t, \qquad X_0 = x_0 \in H, \tag{3.5}
$$

其中 $A : D(A) \subseteq H \to H$ 生成 $C_0$-半群 $\{S(t)\}_{t \ge 0}$。由于随机轨道通常不落入无界算子 $A$ 的定义域 $D(A)$，标准解概念是 **Da Prato–Zabczyk 温和解**（mild solution），即满足随机 Duhamel 积分方程的适应 $H$-值过程：

$$
X_t = S(t)x_0 + \int_0^t S(t - s)F(X_s)\,\mathrm{d} s + \int_0^t S(t - s)B(X_s)\,\mathrm{d} W_s.
$$

当漂移项 $F$ 在 $H$ 上满足全局 Lipschitz 与线性增长条件，且合成噪声核 $S(s)B(x)Q^{1/2}$ 对某平方可积权函数 $\kappa \in L^2(0, T)$ 满足 Hilbert–Schmidt 界

$$
\begin{aligned}
\bigl\|S(s)\bigl(B(x) - B(y)\bigr)Q^{1/2}\bigr\|_{\mathrm{HS}} &\le \kappa(s)\|x - y\|_H, \\
  \bigl\|S(s)B(x)Q^{1/2}\bigr\|_{\mathrm{HS}} &\le \kappa(s)\bigl(1 + \|x\|_H\bigr)
\end{aligned}
$$

时，在 $C([0, T]; L^2(\Omega; H))$ 中采用与定理 3.11 平行的 Banach 不动点与 Bielecki 范数论证，即可证得 (3.5) 存在唯一均方连续的温和解；特别在加性噪声 $B \equiv I$ 情形，上述核条件简化为线性随机卷积 $W_A(t) \coloneqq \int_0^t S(t - s)\,\mathrm{d} W_s$ 的有限性条件 $\int_0^T \|S(s)Q^{1/2}\|_{\mathrm{HS}}^2\,\mathrm{d} s < \infty$。需注意随机卷积的被积核显含终点时间 $t$，过程本身一般并非鞅，不能直接套用定理 3.11 中的 Doob 极大不等式；若进一步存在 $\alpha \in (0, 1/2)$ 满足加权条件 $\int_0^T s^{-2\alpha}\kappa(s)^2\,\mathrm{d} s < \infty$，则可借助 Da Prato–Kwapień–Zabczyk 随机因子分解法将温和解提升为具有几乎必然连续轨道的 $H$-值过程。

#### 例 3.20（随机热方程（SHE）与函数值解的维数临界 $d = 1$）

  在 $d$ 维环面 ${\mathbb{T}}^d = ({\mathbb{R}}/{\mathbb{Z}})^d$ 上考察由时空白噪声 $\xi$（$Q = I$）驱动的**随机热方程**（stochastic heat equation）$\partial_t u = \Delta u + f(u) + \sigma(u)\xi$，此处 $A = \Delta$ 在 $L^2({\mathbb{T}}^d)$ 上的特征基为 $e_k(x) = e^{2\pi i k\cdot x}$（$k \in {\mathbb{Z}}^d$），对应特征值 $-\mu_k = -4\pi^2|k|^2$。直接由 Itô 等距计算线性随机卷积 $W_\Delta(t) = \int_0^t e^{(t-s)\Delta}\,\mathrm{d} W_s$ 的 $L^2({\mathbb{T}}^d)$ 均方范数：

$$
\mathbb{E}\bigl[\|W_\Delta(t)\|_{L^2({\mathbb{T}}^d)}^2\bigr]
    = \sum_{k \in {\mathbb{Z}}^d} \int_0^t e^{-8\pi^2|k|^2 s}\,\mathrm{d} s
    = t + \sum_{k \in {\mathbb{Z}}^d \setminus \{0\}} \frac{1 - e^{-8\pi^2|k|^2 t}}{8\pi^2 |k|^2}.
$$

  当且仅当空间维数 $d = 1$ 时级数 $\sum_{k \neq 0} |k|^{-2}$ 收敛：因此在一维空间中，$W_\Delta(t)$ 几乎必然是连续函数（空间 $C^{1/2 - \varepsilon}$、时间 $C^{1/4 - \varepsilon}$），经典 Da Prato–Zabczyk 理论完全适用；而在 $d \ge 2$ 维时该级数发散，线性解 $W_\Delta(t)$ 仅落入负阶 Besov 分布空间 $\mathcal{C}^{1 - d/2 -}({\mathbb{T}}^d)$，普通逐点非线性项 $f(u)$ 失去经典意义——这正是下一小节奇异 SPDE 与重整化理论的直接出发点。

### 3.4.3 奇异 SPDE 与 Hairer 正则性结构掠影

将粗糙路径的局域模型展开从一维时间推向高维时空，便通向现代分析的重要前沿——**奇异随机偏微分方程**（Singular SPDE）。以一维界面生长的 **KPZ 方程**（${\mathbb{R}} \times {\mathbb{T}}^1$）与三维欧氏量子场随机量子化的 **动态 $\Phi^4_3$ 方程**（${\mathbb{R}} \times {\mathbb{T}}^3$）为例：

$$
\begin{aligned}
\partial_t h_\varepsilon &= \partial_{xx} h_\varepsilon + (\partial_x h_\varepsilon)^2 - C_\varepsilon + \xi_\varepsilon, \\
  \partial_t \Phi_\varepsilon &= \Delta \Phi_\varepsilon + \widetilde{C}_\varepsilon \Phi_\varepsilon - \Phi_\varepsilon^3 + \xi_\varepsilon,
\end{aligned}
$$

其中 $\xi_\varepsilon = \delta_\varepsilon * \xi$ 为时空白噪声 $\xi$ 的抛物磨光（时间按 $\varepsilon^2$、空间按 $\varepsilon$ 标度，故三维空间加时间具有**有效抛物维数 $5$**）。在此标度下，KPZ 方程的噪声为 $C^{-3/2-}$，而三维 $\Phi^4_3$ 方程的噪声为 $C^{-5/2-}$；即使对线性热方程 $(\partial_t - \Delta)\Psi = \xi$，Schauder 估计提升 $2$ 阶正则性后仍仅得分布解 $\Psi \in C^{-\frac{1}{2}-}$。根据分布乘法障碍定理（$C^{-\alpha} \times C^\beta \to {\mathcal{S}}'$ 连续存在当且仅当 $\beta - \alpha > 0$），$(\partial_x h)^2$ 与 $\Phi^3$ 均属于病态的负正则分布乘积，不能直接将未重整化的乘积取极限。

Martin Hairer 创立的**正则性结构**（Regularity Structures）用三元组 $\mathcal{T} = (A, T, G)$ 推广了局域 Taylor 展开：不再仅用光滑多项式 $X^k$ 展开奇异解，而是以负齐次噪声符号 $\Xi$ 与热核卷积树生成分次模型空间 $T = \bigoplus_{\alpha \in A} T_\alpha$，配备结构群 $G$（满足基点重展开下三角律 $\Gamma\tau - \tau \in \bigoplus_{\beta < \alpha} T_\beta$）与具体**模型** $(\Pi, \Gamma)$（满足 $\Pi_x \Gamma_{xy} = \Pi_y$ 与局域缩放界 $|(\Pi_x \tau)(\phi_x^\lambda)| \lesssim \lambda^\alpha$）。在模型化分布空间 $\mathcal{D}^\gamma$ 上，核心的**重构定理**（Reconstruction Theorem）（当 $\gamma > 0$ 时）构造了唯一连续线性算子 $\mathcal{R} : \mathcal{D}^\gamma \to \mathcal{D}'({\mathbb{R}}^d)$ 满足 $|(\mathcal{R}f - \Pi_x f(x))(\phi_x^\lambda)| \lesssim \lambda^\gamma$，从而把原奇异方程的解映射分解为

$$
(\Phi_0, \xi_\varepsilon) \;\longmapsto\; (\Phi_0, M_\varepsilon \iota\xi_\varepsilon) \;\longmapsto\; \Phi_\varepsilon \in \mathcal{D}^\gamma \;\longmapsto\; \mathcal{R}\Phi_\varepsilon.
$$

关键性质在于后两步在模型拓扑下**完全连续**。全部发散被精准隔离至第一步的概率提升中，借有限维重整化群作用 $M_\varepsilon$ 引入发散反项（在 $\Phi^4_3$ 中形如 $\widetilde{C}_\varepsilon = c_1 \varepsilon^{-1} + \tilde{c}\ln\varepsilon + c_3$）来消除发散。固定重整化约定并相应选取反项后，解在其存在区间内依概率收敛，极限与磨光核无关。

> **注 3.21（自由概率掠影：从卷三第 13 章 $C^*$-代数通往卷七第 4 章随机矩阵）**：
  将经典概率空间 $(\Omega, \mathcal{F}, {\mathbb{P}})$ 替换为卷三第 13 章中的非交换幺 $C^*$-代数（或 von Neumann 代数）$\mathcal{A}$ 并配备迹态 $\varphi : \mathcal{A} \to {\mathbb{C}}$（满足 $\varphi(1) = 1,\; \varphi(a^* a) \ge 0,\; \varphi(ab) = \varphi(ba)$），便得到**非交换概率空间** $(\mathcal{A}, \varphi)$。与经典概率以张量积刻画的交换独立性并行，Voiculescu 引入了面向自由积算子代数的**自由独立性**（free independence）：称含单位子代数族 $\{\mathcal{A}_i\}_{i \in I}$ 自由独立，若对任意交替选取的中心化元素 $a_k \in \mathcal{A}_{i_k}$（$i_1 \neq i_2 \neq \cdots \neq i_m$ 且 $\varphi(a_k) = 0$）均有 $\varphi(a_1 a_2 \cdots a_m) = 0$。若自伴元列 $a_1, a_2, \dots \in \mathcal{A}$ 自由独立同分布且满足 $\varphi(a_k) = 0,\; \varphi(a_k^2) = 1$，则**自由中心极限定理**断言 $S_n / \sqrt{n} = \frac{1}{\sqrt{n}}\sum_{k=1}^n a_k$ 的矩列收敛于 **Wigner 半圆律**（semicircle law）

$$
\mu_{\mathrm{sc}}(\mathrm{d} x) \coloneqq \frac{1}{2\pi}\sqrt{4 - x^2}\,\mathbf{1}_{[-2, 2]}(x)\,\mathrm{d} x,
$$

  其 $2m$ 阶矩恰为计数**非交叉配对划分**的 Catalan 数 $C_m = \frac{1}{m+1}\binom{2m}{m}$（与经典高斯 CLT 计数全体配对划分的双阶乘 $(2m-1)!!$ 形成对照）。Voiculescu 渐近自由定理进一步证明：独立的 $N \times N$ 高斯随机矩阵（如 GUE / GOE）在归一化期望迹 $\frac{1}{N}\mathbb{E}[\operatorname{tr}(\cdot)]$ 下随 $N \to \infty$ 渐近自由独立，从而把卷三第 13 章的算子代数框架直接桥接至**卷七第 4 章**的随机矩阵谱理论（Wigner 半圆律与 Marchenko–Pastur 律）。

### 3.4.4 数值实验：二次变差、Milstein 阶、Kalman–Bucy 与 2D Signature

### Python / NumPy：随机分析全链路数值验证

下方自包含脚本同步检验本章四大数值支柱：(1) 布朗运动二次变差收敛于 $T = 1$ 而全变差按 $O(\sqrt{N})$ 发散；(2) 几何布朗运动上 Euler–Maruyama（强收敛阶 $1/2$）与引入 Itô–Taylor 二次项的 Milstein 格式（强收敛阶 $1$）实测对比；(3) 一维线性 Kalman–Bucy 滤波追踪 Ornstein–Uhlenbeck 隐信号并检验 Riccati 协方差收束至稳态根 $P_\infty$；(4) 二维布朗路径二阶截断 Stratonovich Signature 的 Chen 恒等式、洗牌对称部与有向 Lévy 面积计算。

```python
import numpy as np

def demo_qv_and_sde() -> None:
    rng = np.random.default_rng(2026)
    T = 1.0
    # 1. 验证二次变差收敛于 T=1 而全变差发散
    for N in [256, 2048, 16384]:
        dB = rng.normal(0.0, np.sqrt(T / N), size=N)
        qv, tv = float(np.sum(dB * dB)), float(np.sum(np.abs(dB)))
        print(f"N={N:5d}: QV={qv:.5f}, TV={tv:.2f}")

    # 2. 几何布朗运动强收敛阶: Euler-Maruyama vs Milstein
    mu, sig, X0, M_mc, N_f = 0.2, 0.5, 1.0, 4000, 4096
    dW_f = rng.normal(0.0, np.sqrt(T / N_f), size=(M_mc, N_f))
    W_T = dW_f.sum(axis=1)
    X_ex = X0 * np.exp((mu - 0.5 * sig * sig) * T + sig * W_T)
    for stride in [128, 32, 8]:
        n_st = N_f // stride
        dt = T / n_st
        dW = dW_f.reshape(M_mc, n_st, stride).sum(axis=2)
        Xem, Xmil = np.full(M_mc, X0), np.full(M_mc, X0)
        for k in range(n_st):
            dw = dW[:, k]
            Xem += mu * Xem * dt + sig * Xem * dw
            Xmil += (mu * Xmil * dt + sig * Xmil * dw
                     + 0.5 * sig * sig * Xmil * (dw * dw - dt))
        print(f"dt=1/{n_st:3d}: EM={np.mean(np.abs(Xem-X_ex)):.3e}, "
              f"Milstein={np.mean(np.abs(Xmil-X_ex)):.3e}")

def demo_kalman_and_signature() -> None:
    rng = np.random.default_rng(2026)
    # 3. 一维 Kalman-Bucy 滤波追踪 OU 隐信号
    a_ou, g_ou, c_obs, r_obs = 0.8, 1.2, 1.5, 0.6
    T_kb, N_kb = 8.0, 4000
    dt = T_kb / N_kb
    X, Xh, P = np.zeros(N_kb + 1), np.zeros(N_kb + 1), np.zeros(N_kb + 1)
    P[0] = 0.0  # 初态 X[0] = 0 已知
    for k in range(N_kb):
        dW = rng.normal(0.0, np.sqrt(dt))
        dV = rng.normal(0.0, np.sqrt(dt))
        X[k + 1] = X[k] - a_ou * X[k] * dt + g_ou * dW
        dY = c_obs * X[k] * dt + r_obs * dV
        K = P[k] * c_obs / (r_obs * r_obs)
        innov = dY - c_obs * Xh[k] * dt
        Xh[k + 1] = Xh[k] - a_ou * Xh[k] * dt + K * innov
        P[k + 1] = P[k] + (-2.0 * a_ou * P[k] + g_ou * g_ou
                           - (c_obs * P[k]) ** 2 / (r_obs * r_obs)) * dt
    al_r = (c_obs / r_obs) ** 2
    P_inf = (-a_ou + np.sqrt(a_ou * a_ou + al_r * g_ou * g_ou)) / al_r
    rmse = float(np.sqrt(np.mean((X[1000:] - Xh[1000:]) ** 2)))
    print(f"KB: P_end={P[-1]:.5f} (P_inf={P_inf:.5f}), "
          f"RMSE={rmse:.4f} (sqrt P_inf={np.sqrt(P_inf):.4f})")

    # 4. 二维布朗运动二阶 Signature (Stratonovich) 与 Chen/洗牌恒等式
    N_s = 2000
    dX = rng.normal(0.0, np.sqrt(1.0 / N_s), size=(N_s, 2))
    def sig2(inc: np.ndarray):
        s1, s2 = np.zeros(2), np.zeros((2, 2))
        for dx in inc:
            s2 = s2 + 0.5 * np.outer(dx, dx) + np.outer(s1, dx)
            s1 = s1 + dx
        return s1, s2
    m = N_s // 2
    s1, s2 = sig2(dX)
    s1L, s2L = sig2(dX[:m])
    s1R, s2R = sig2(dX[m:])
    e_chen = float(np.max(np.abs(s2 - (s2L + s2R + np.outer(s1L, s1R)))))
    e_shuf = float(np.max(np.abs((s2 + s2.T) - np.outer(s1, s1))))
    area = 0.5 * float(s2[0, 1] - s2[1, 0])
    print(f"Sig2: Chen={e_chen:.2e}, Shuf={e_shuf:.2e}, "
          f"LevyArea={area:.4f}")

if __name__ == "__main__":
    demo_qv_and_sde()
    demo_kalman_and_signature()
```

  **现象解读**：当网格由 $256$ 加密至 $16{,}384$，布朗二次变差稳健收敛于 $1.00$，而全变差增至 $102.85$（贴合 $\sqrt{2N/\pi}$ 发散律）。在几何布朗运动强误差测试中，步长每缩小 $4$ 倍（$1/32 \to 1/128 \to 1/512$），Euler–Maruyama 误差减半（$3.07 \times 10^{-2} \to 1.55 \times 10^{-2} \to 7.46 \times 10^{-3}$，严格 $O(\Delta t^{1/2})$），而补入二次变差修正项的 Milstein 格式误差缩为四分之一（$3.44 \times 10^{-3} \to 8.83 \times 10^{-4} \to 2.21 \times 10^{-4}$，严格 $O(\Delta t)$）。在 Kalman–Bucy 滤波中，Riccati 方差收敛至理论稳态 $P_\infty = 0.36877$（五位精确吻合），单条轨道上的追踪均方根误差为 $0.4820$，理论稳态均方根误差为 $\sqrt{P_\infty} = 0.6073$。最后，二维布朗路径的二阶 Signature 满足 Chen 恒等式（误差 $4.30 \times 10^{-16}$）与洗牌对称律（误差 $8.66 \times 10^{-16}$）至双精度机器零，并捕获了非零有向 Lévy 面积（$-0.1324$）。

> [!NOTE] 全卷脉络总结：从实数完备性到随机分析
> 回望整部《超级分析学》（第 1–21 章），六编内容相互衔接，构成了系统的现代分析框架：
>
> - **地基与工具链（第 1–6 章）**：实数完备性、紧致逼近（Stone–Weierstrass）、Banach 不动点与 Lebesgue/Radon–Nikodym 测度论，为概率空间、条件期望、SDE 适定性与 Signature 万有逼近提供了基础；
> - **对偶、频域与算子（第 7–13 章）**：特征函数、Hilbert 正交投影、Parseval 小波构造与谱理论，打通了 CLT、Lévy–Khintchine、von Neumann 遍历定理与条件滤波的代数与几何结构；
> - **方程、正则性与随机前沿（第 14–21 章）**：动力系统与遍历论互为呼应，Hille–Yosida 半群、抛物 PDE 与 Crandall–Lions 粘性解借 Feynman–Kac、Fokker–Planck 与 HJB 方程同随机分析合流，最终在粗糙路径与正则性结构中将“局部 Taylor 展开”推广至非光滑随机路径与奇异分布空间，并衔接卷五几何与卷十高维计算数学。

## 本章习题

1. **3.1** **[基础]**
    利用 Itô 公式（定理 3.8）显式求解下列两类核心 SDE：(a) 几何布朗运动 $\mathrm{d} X_t = \mu X_t\,\mathrm{d} t + \sigma X_t\,\mathrm{d} B_t$（$X_0 = x_0 > 0$，提示：对 $\ln X_t$ 求微分）；(b) Ornstein–Uhlenbeck 均值回归过程 $\mathrm{d} U_t = -\theta U_t\,\mathrm{d} t + \sigma\,\mathrm{d} B_t$（$U_0 = u_0,\, \theta > 0$，提示：对 $e^{\theta t} U_t$ 求微分），并计算 $U_t$ 当 $t \to \infty$ 时的平稳分布。
2. **3.2** **[基础]**
    设 $(B_t)_{t \ge 0}$ 为标准一维布朗运动。利用 Itô 公式验证 $M_t \coloneqq B_t^3 - 3t B_t$ 与指数过程 $N_t(\lambda) \coloneqq \exp(\lambda B_t - \frac{1}{2}\lambda^2 t)$（$\forall \lambda \in {\mathbb{R}}$）均为鞅；进一步将 $N_t(\lambda) = \sum_{n=0}^\infty \frac{\lambda^n}{n!} H_n(t, B_t)$ 按 $\lambda$ 幂级数展开，写出 $n = 1, 2, 3, 4$ 阶 Hermite 多项式鞅。
3. **3.3** **[进阶]**
    （**Girsanov 测度变换与带漂移布朗运动的越界概率**）设 $X_t \coloneqq \mu t + B_t$（$\mu \in {\mathbb{R}}$），令 $M_T \coloneqq \sup_{0 \le t \le T} X_t$。对任意阈值 $a > 0$，利用 Girsanov 定理构造测度 $\mathbb{Q}$ 使 $X_t$ 成为 $\mathbb{Q}$-标准布朗运动，再结合无漂移布朗运动的反射原理（$\mathbb{Q}(M_T \ge a,\, X_T \in \mathrm{d} x) = \mathbb{Q}(X_T \in 2a - \mathrm{d} x)$ 对 $x \le a$），推导联合密度表达式，并显式算得

$$
{\mathbb{P}}(M_T \ge a) = \Phi\!\left(\frac{-a + \mu T}{\sqrt{T}}\right) + e^{2\mu a}\,\Phi\!\left(\frac{-a - \mu T}{\sqrt{T}}\right),
$$

    其中 $\Phi$ 为标准正态累积分布函数。
4. **3.4** **[进阶]**
    （**一维 LQR 随机最优控制与 Riccati 方程**）考虑受控 SDE $\mathrm{d} X_s = u_s\,\mathrm{d} s + \sigma\,\mathrm{d} B_s$（$s \in [t, T],\, X_t = x$）与二次型成本

$$
J(t, x; u) = \mathbb{E}^{t,x}\!\left[\int_t^T \bigl(q X_s^2 + r u_s^2\bigr)\,\mathrm{d} s + c X_T^2\right], \qquad q, r > 0,\; c \ge 0.
$$

    写出对应的 HJB 方程，代入二次型猜测 $W(t, x) = \alpha(t) x^2 + \beta(t)$，导出 $\alpha(t)$ 满足的标量 Riccati 微分方程与噪声额外成本 $\beta(t) = \sigma^2 \int_t^T \alpha(s)\,\mathrm{d} s$，并依据验证定理 3.17 写出最优线性反馈策略 $u^*(t, x)$。
5. **3.5** **[挑战]**
    （**Chen 恒等式与二阶粗糙路径的洗牌积 / Lévy 面积**）设 $X : [0, T] \to {\mathbb{R}}^d$ 为分段光滑路径，定义 $X^1_{s,t} \coloneqq \int_s^t \mathrm{d} X_u = X_t - X_s$ 与二阶迭代积分矩阵 $X^2_{s,t} \coloneqq \int_s^t (X_u - X_s) \otimes \mathrm{d} X_u$。

   (a) 证明 Chen 恒等式：$X^2_{s,t} = X^2_{s,u} + X^2_{u,t} + X^1_{s,u} \otimes X^1_{u,t}$（$\forall 0 \le s \le u \le t \le T$）；
   (b) 借助分部积分证明对称部满足洗牌积恒等式 $X^{2; i,j}_{s,t} + X^{2; j,i}_{s,t} = X^{1; i}_{s,t} X^{1; j}_{s,t}$，而反对称部 $A^{i,j}_{s,t} \coloneqq \frac{1}{2}(X^{2; i,j}_{s,t} - X^{2; j,i}_{s,t})$ 在 $d = 2$ 时由 Green 公式恰等于曲线 $(X^1, X^2)$ 与首尾弦围成的有向面积（Lévy 面积）。
6. **3.6** **[编程]**
    编写 Python 脚本：(a) 用四阶 Runge–Kutta 法逆时求解习题 3.4 的 Riccati 方程（取 $q = 2.0,\, r = 0.5,\, c = 0.2,\, \sigma = 0.8,\, T = 1.5,\, x_0 = 1.2$），通过 Monte Carlo 验证最优反馈策略 $u^*(t, x) = -(\alpha(t)/r)x$ 的期望成本精确吻合解析值 $\alpha(0)x_0^2 + \beta(0)$ 且显著优于常数增益 $u = -0.5 x$；(b) 对 $400$ 条二维布朗运动路径同时计算 Itô 近似与 Stratonovich 近似的二阶面积矩阵，验证二者对称部之差均值收敛于 $\frac{1}{2} I_2$ 而反对称 Lévy 面积逐路径完全一致。
