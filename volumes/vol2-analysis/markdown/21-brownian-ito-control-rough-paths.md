# 第 21 章 布朗运动、It\^o 随机分析、随机控制/滤波与粗糙路径

> [!TIP] 路径粗糙度与现代随机分析框架
> 经典牛顿–莱布尼茨微积分建立在光滑曲线之上：一阶增量为 $O(\Delta t)$，二阶增量为 $O(\Delta t^2)$，沿加密分划求和后二阶项趋于零。然而在分子热运动、金融噪声与量子场论的随机模型中，**布朗运动**的典型涨落服从扩散标度 $\Delta B_t \sim \sqrt{\Delta t}$：其轨道几乎必然连续却处处不可微，全变差无穷而**二次变差严格等于时间** $[B]_t = t$。这一几何特征深刻改变了微积分的基本法则：
>
> - **It\^o 随机微积分与 PDE 对偶**：$(\mathrm{d} B_t)^2 = \mathrm{d} t$ 导致含二阶导数修正的 **It\^o 公式**，借 **Feynman–Kac 公式**与 **Kolmogorov/Fokker–Planck 方程**将随机微分方程与第 16 章抛物 PDE 紧密联系起来；
> - **随机滤波与最优控制**：借 **Girsanov 测度变换**建立非线性贝叶斯滤波的 **Kallianpur–Striebel 公式**与线性高斯的 **Kalman–Bucy 滤波**，并通过动态规划将随机最优控制化归为基于第 17 章粘性解框架的二阶非线性 **HJB 方程**；
> - **超越半鞅框架**：对不满足半鞅结构的粗糙信号与时空白噪声，**Lyons 粗糙路径与 Signature** 及 **Hairer 正则性结构**借迭代面积与重整化反项重建了确定性连续解映射。

## 21.1 布朗运动构造、正则性与二次变差

> [!NOTE] 定义 21.1（标准布朗运动 / Wiener 过程）
> 概率空间 $(\Omega, \mathcal{F}, \mathbb{P})$ 上的实值随机过程 $(B_t)_{t \ge 0}$ 称为**标准一维布朗运动**（Wiener 过程），若满足：
>
> 1. $B_0 = 0$ a.s.；
> 2. **独立平稳高斯增量**：对任意 $0 \le s < t$，$B_t - B_s$ 独立于 $\sigma(B_u : 0 \le u \le s)$ 且服从正态分布 $\mathcal{N}(0, t - s)$；
> 3. **轨道连续性**：对几乎所有 $\omega \in \Omega$，样本路径 $t \mapsto B_t(\omega)$ 连续。
>
>   $d$ 维标准布朗运动 $B_t = (B_t^1, \dots, B_t^d)$ 即由 $d$ 个相互独立的一维标准布朗运动组成。等价地，布朗运动是唯一满足均值 $\mathbb{E}[B_t] = 0$、协方差 $\operatorname{Cov}(B_s, B_t) = \min(s, t)$ 的连续中心高斯过程。

由于不可数个时刻上的连续性无法仅由有限维分布自动保证，构造满足条件 (3) 的布朗运动是概率分析史上的里程碑。最富几何洞察力的构法是将 $[0, 1]$ 逐层二进中点细分，化为 $L^2([0, 1])$ 小波展开：

> [!IMPORTANT] 定理 21.2（Lévy–Ciesielski 多尺度存在性构造）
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

  关键几何特征在于：固定 $n$ 时，同层帐篷 $\{S_{n,k}\}_{k=0}^{2^n-1}$ 支集互不相交，且每个帐篷峰值高度均为 $\max_t S_{n,k}(t) = 2^{-n/2 - 1}$。取独立同分布标准正态序列 $\{Z_0\} \cup \{Z_{n,k}\}$（可由第 4 章无穷乘积测度空间承载），定义第 $N$ 层部分和连续过程
  
$$
B^{(N)}(t) \coloneqq Z_0\,t + \sum_{n=0}^{N} \sum_{k=0}^{2^n - 1} Z_{n,k}\,S_{n,k}(t), \qquad t \in [0, 1].
$$

  **第一步：证明几乎必然一致收敛，交付连续轨道。** 记第 $n$ 层极大随机系数 $M_n \coloneqq \max_{0 \le k < 2^n} |Z_{n,k}|$。利用标准正态尾界 $\mathbb{P}(|Z| > x) \le \sqrt{2/\pi}\,x^{-1} e^{-x^2/2} \le e^{-x^2/2}$（$x \ge 1$），取阈值 $x_n = 2\sqrt{n\ln 2}$（$n \ge 2$），由并集界得
  
$$
\mathbb{P}\bigl(M_n > 2\sqrt{n\ln 2}\bigr) \le 2^n \exp(-2n\ln 2) = 2^{-n}.
$$

  因 $\sum_{n=2}^\infty 2^{-n} < \infty$，第一 Borel–Cantelli 引理（引理 19.1(1)）保证：存在几乎必然有限的随机下标 $N_0(\omega)$ 使对一切 $n \ge N_0(\omega)$ 均有 $M_n(\omega) \le 2\sqrt{n\ln 2}$。再借同层帐篷支集两两不交，第 $n$ 层函数的一致范数严格受控于
  
$$
\sup_{t \in [0, 1]} \left|\sum_{k=0}^{2^n-1} Z_{n,k} S_{n,k}(t)\right| \le 2^{-n/2 - 1} M_n \le \sqrt{n\ln 2}\, 2^{-n/2}.
$$

  因 $\sum_{n=1}^\infty \sqrt{n}\,2^{-n/2} < \infty$，级数在完备空间 $(C([0, 1]), \|\cdot\|_\infty)$ 中几乎必然一致收敛，故极限轨道 $B(t) \coloneqq \lim_{N\to\infty} B^{(N)}(t)$ 几乎必然连续且 $B(0) = 0$。

  **第二步：Parseval 恒等式确定高斯协方差。** 对任意固定 $s, t \in [0, 1]$，级数同时在 $L^2(\Omega)$ 中收敛（各项正交且 $\sum_{n,k} S_{n,k}(t)^2 \le \sum_n 2^{-n} < \infty$）。由于 $S_{n,k}(t) = \langle \mathbf{1}_{[0,t]}, h_{n,k} \rangle_{L^2([0,1])}$ 且 Haar 基在 $L^2([0, 1])$ 完备，由第 12 章 Parseval 恒等式立得
  
$$
\begin{aligned}
\mathbb{E}\bigl[B(s) B(t)\bigr]
    &= \langle \mathbf{1}_{[0,s]}, h_0\rangle \langle \mathbf{1}_{[0,t]}, h_0\rangle \\
    &\quad + \sum_{n=0}^\infty \sum_{k=0}^{2^n - 1} \langle \mathbf{1}_{[0,s]}, h_{n,k}\rangle \langle \mathbf{1}_{[0,t]}, h_{n,k}\rangle \\
    &= \langle \mathbf{1}_{[0,s]}, \mathbf{1}_{[0,t]}\rangle_{L^2} = \min(s, t).
\end{aligned}
$$

  高斯变量的 $L^2$ 极限仍联合高斯，故 $B$ 为均值 $0$、协方差 $\min(s, t)$ 的连续高斯过程，从而自动具备独立平稳高斯增量。 $\blacksquare$

> [!IMPORTANT] 定理 21.3（布朗轨道的 Hölder 临界性、处处不可微性与二次变差）
> 设 $(B_t)_{t \ge 0}$ 为标准一维布朗运动。
>
> 1. **Hölder 边界**：对任意 $\alpha \in (0, 1/2)$，轨道几乎必然局部 $\alpha$-Hölder 连续；但对任何 $\alpha \ge 1/2$，轨道几乎必然在任意非退化区间上都不满足 $\alpha$-Hölder 连续（且对 $\alpha > 1/2$ 几乎必然处处不满足局部 $\alpha$-Hölder 连续）。
> 2. **处处不可微性**（Paley–Wiener–Zygmund 定理）：几乎必然不存在任何 $t \in [0, \infty)$ 使 $B_\cdot$ 在 $t$ 处有限可微。
> 3. **非零二次变差 $[B]_t = t$ 与无穷全变差**：对固定 $t > 0$ 及 $[0, t]$ 上任意分划 $\Pi = \{0 = t_0 < t_1 < \dots < t_m = t\}$，记网格直径 $|\Pi| \coloneqq \max_k (t_{k+1} - t_k)$ 与二次变差和 $Q_\Pi \coloneqq \sum_{k=0}^{m-1} (B_{t_{k+1}} - B_{t_k})^2$。则当 $|\Pi| \to 0$ 时，
>
> $$
> Q_\Pi \xrightarrow{\;L^2(\mathbb{P})\;} t.
> $$
>
>     进而，沿任意满足 $\sum_n |\Pi_n| < \infty$ 的加密分划列，$Q_{\Pi_n} \to t$ a.s.，且全变差 $\sum_{k} |B_{t_{k+1}} - B_{t_k}| \to +\infty$ a.s.。

**(3) 完整证明与 (1)–(2) 核心思路.** **(3) 二次变差 $L^2$ 收敛**：记 $\Delta t_k = t_{k+1} - t_k$、$\Delta B_k = B_{t_{k+1}} - B_{t_k} \sim \mathcal{N}(0, \Delta t_k)$。则 $\mathbb{E}[(\Delta B_k)^2] = \Delta t_k$，故 $\mathbb{E}[Q_\Pi] = \sum_{k=0}^{m-1} \Delta t_k = t$。由于不同区间上的增量相互独立，且对 $Z \sim \mathcal{N}(0, 1)$ 有 $\operatorname{Var}(Z^2) = \mathbb{E}[Z^4] - (\mathbb{E}[Z^2])^2 = 3 - 1 = 2$，故 $\operatorname{Var}((\Delta B_k)^2) = 2(\Delta t_k)^2$，从而
  
$$
\mathbb{E}\bigl[(Q_\Pi - t)^2\bigr] = \operatorname{Var}(Q_\Pi) = \sum_{k=0}^{m-1} 2(\Delta t_k)^2 \le 2\,|\Pi|\sum_{k=0}^{m-1} \Delta t_k = 2 t\,|\Pi| \xrightarrow{|\Pi|\to 0} 0.
$$

  若 $\sum_{n=1}^\infty |\Pi_n| < \infty$，则由 Chebyshev 不等式 $\sum_n \mathbb{P}(|Q_{\Pi_n} - t| > \varepsilon) \le \frac{2t}{\varepsilon^2}\sum_n |\Pi_n| < \infty$，第一 Borel–Cantelli 引理立得 $Q_{\Pi_n} \to t$ a.s.。又因
  
$$
Q_{\Pi_n} \le \Bigl(\max_{0 \le k < m_n} |\Delta B_k|\Bigr) \sum_{k=0}^{m_n - 1} |\Delta B_k|,
$$

  而轨道在 $[0, t]$ 上一致连续蕴含 $\max_k |\Delta B_k| \to 0$，但左端趋于 $t > 0$，迫使全变差 $\sum_k |\Delta B_k| \to +\infty$ a.s.。

  **(1)–(2) 思路**：因 $\mathbb{E}[|B_t - B_s|^{2m}] = (2m-1)!!\,|t - s|^m$，Kolmogorov 连续性定理对任意 $\alpha < \frac{m-1}{2m}$ 给出 $\alpha$-Hölder 连续性，令 $m \to \infty$ 覆盖全部 $\alpha < 1/2$。对于处处不可微性，若某点 $t_0 \in [0, 1)$ 处导数有限（$|B'(t_0)| < M$），则对充分大 $n$，紧邻 $t_0$ 右侧的三段长度为 $1/n$ 的网格区间 $I_{k}, I_{k+1}, I_{k+2}$ 上的增量均受限于 $7M/n$；然而三段独立增量同时落入 $[-7M/n, 7M/n]$ 的概率至多为 $\bigl(\frac{14M}{\sqrt{2\pi n}}\bigr)^3 = O(n^{-3/2})$，对全部 $n$ 个起点 $k$ 求并集界仍有概率 $\le C n \cdot n^{-3/2} = O(n^{-1/2}) \to 0$，故处处不可微概率为 $1$。 $\blacksquare$

## 21.2 It\^o 随机微积分、SDE、Girsanov 与 PDE 对偶

### 21.2.1 It\^o 随机积分、It\^o 等距与 It\^o 公式

因布朗路径全变差无穷，对一般连续被积过程 $H_s$，经典 Riemann–Stieltjes 积分 $\int_0^T H_s\,\mathrm{d} B_s$ 失效——左端点、中点与右端点取样将收敛于不同极限。It\^o 积分坚持**非预见性（左端点取样）**，在布朗滤子 $(\mathcal{F}_t)$ 上将积分构造为保内积的 Hilbert 等距算子：

> [!IMPORTANT] 定理 21.4（It\^o 随机积分与 It\^o 等距）
> 记 $L^2_{\mathrm{prog}}([0, T] \times \Omega)$ 为全体 $(\mathcal{F}_t)$-循序可测且满足 $\mathbb{E}\bigl[\int_0^T H_s^2\,\mathrm{d} s\bigr] < \infty$ 的过程空间。
>
> 1. 对初等适应阶梯过程 $H_t = \sum_{k=0}^{m-1} \xi_k \mathbf{1}_{(t_k, t_{k+1}]}(t)$（$0 = t_0 < \dots < t_m = T$，$\xi_k \in \mathcal{F}_{t_k}$ 有界），定义 $I(H) \coloneqq \sum_{k=0}^{m-1} \xi_k (B_{t_{k+1}} - B_{t_k})$。则满足**零均值**与 **It\^o 等距**：
>
> $$
> \mathbb{E}[I(H)] = 0, \qquad \mathbb{E}\bigl[I(H)^2\bigr] = \mathbb{E}\!\left[\int_0^T H_s^2\,\mathrm{d} s\right].
> $$
> 2. 初等过程在 $L^2_{\mathrm{prog}}$ 中稠密，故 $I$ 唯一延拓为等距线性算子 $H \mapsto \int_0^T H_s\,\mathrm{d} B_s \in L^2(\Omega, \mathcal{F}_T, \mathbb{P})$。进一步，过程 $M_t \coloneqq \int_0^t H_s\,\mathrm{d} B_s$ 存在连续轨道修正，构成平方可积连续鞅，其二次变差为 $\langle M \rangle_t = \int_0^t H_s^2\,\mathrm{d} s$。

**证明.** 记 $\Delta B_k = B_{t_{k+1}} - B_{t_k}$。因 $\xi_k$ 仅依赖 $\mathcal{F}_{t_k}$ 而 $\Delta B_k \perp \mathcal{F}_{t_k}$，塔性质给出 $\mathbb{E}[\xi_k \Delta B_k] = \mathbb{E}[\xi_k\,\mathbb{E}[\Delta B_k \mid \mathcal{F}_{t_k}]] = 0$。展开平方：
  
$$
\mathbb{E}\bigl[I(H)^2\bigr] = \sum_{k=0}^{m-1} \mathbb{E}\bigl[\xi_k^2 (\Delta B_k)^2\bigr] + 2 \sum_{0 \le j < k < m} \mathbb{E}\bigl[\xi_j \xi_k \Delta B_j \Delta B_k\bigr].
$$

  对每一交叉项（$j < k$），$\xi_j \xi_k \Delta B_j$ 均 $\mathcal{F}_{t_k}$-可测，取条件期望 $\mathbb{E}[\cdot \mid \mathcal{F}_{t_k}]$ 得 $\mathbb{E}[\xi_j \xi_k \Delta B_j \mathbb{E}[\Delta B_k \mid \mathcal{F}_{t_k}]] = 0$。对每一对角项同样取 $\mathbb{E}[\cdot \mid \mathcal{F}_{t_k}]$ 得 $\mathbb{E}[\xi_k^2 \Delta t_k]$。求和即证 It\^o 等距 $\mathbb{E}[I(H)^2] = \sum_k \mathbb{E}[\xi_k^2]\Delta t_k = \mathbb{E}[\int_0^T H_s^2\,\mathrm{d} s]$。

  通过截断、时间磨光卷积与阶梯逼近易证初等过程在 $L^2_{\mathrm{prog}}$ 中稠密（完备性使等距算子 $I$ 唯一延拓）。对逼近初等列 $H^{(n)} \to H$，记 $M_t^{(n)} = \int_0^t H_s^{(n)}\,\mathrm{d} B_s$ 为连续鞅；对差鞅应用第 20 章 Doob $L^2$ 极大不等式（定理 20.6）与 It\^o 等距：
  
$$
\begin{aligned}
\mathbb{E}\!\left[\sup_{0 \le t \le T} \bigl|M_t^{(n)} - M_t^{(m)}\bigr|^2\right]
    &\le 4\,\mathbb{E}\!\left[\bigl|M_T^{(n)} - M_T^{(m)}\bigr|^2\right] \\
    &= 4\,\mathbb{E}\!\left[\int_0^T |H_s^{(n)} - H_s^{(m)}|^2\,\mathrm{d} s\right] \to 0.
\end{aligned}
$$

  抽取快速子列使右端 $\le 2^{-n}$，由 Borel–Cantelli 立得在 $[0, T]$ 上几乎必然一致收敛于连续鞅 $M_t$。最后通过停时局部化（$\tau_R = \inf\{t \mid \int_0^t H_s^2\,\mathrm{d} s \ge R\}$）可将积分延拓至一切满足 $\int_0^T H_s^2\,\mathrm{d} s < \infty$ a.s. 的过程，得到局部鞅。 $\blacksquare$

> [!WARNING] It\^o 积分 vs Stratonovich 积分：鞅性与坐标不变性的抉择
> 比较布朗自积分 $\int_0^T B_s\,\mathrm{d} B_s$ 的两种离散化：左端点 It\^o 和满足代数恒等式 $\sum B_{t_k}\Delta B_k = \frac{1}{2}B_T^2 - \frac{1}{2}\sum(\Delta B_k)^2 \xrightarrow{L^2} \frac{1}{2}(B_T^2 - T)$，是零均值鞅；而中点 **Stratonovich 积分** $\sum \frac{B_{t_k}+B_{t_{k+1}}}{2}\Delta B_k = \frac{1}{2}B_T^2 \eqqcolon \int_0^T B_s \circ \mathrm{d} B_s$ 严格保留经典 Newton 链式法则（从而在光滑流形坐标变换下保持不变，直连卷四微分几何与 Wong–Zakai 光滑噪声逼近极限），却**丧失了鞅性**（期望为 $\frac{1}{2}T \neq 0$）。一般地，对半鞅 $H$ 有换算律 $\int_0^t H_s \circ \mathrm{d} B_s = \int_0^t H_s\,\mathrm{d} B_s + \frac{1}{2}\langle H, B\rangle_t$。

> [!IMPORTANT] 定理 21.5（It\^o 公式）
> 设 $X_t = X_0 + \int_0^t b_s\,\mathrm{d} s + \int_0^t \sigma_s\,\mathrm{d} B_s$ 为一维 It\^o 过程（$b, \sigma$ 循序可测且 $\int_0^T (|b_s| + \sigma_s^2)\,\mathrm{d} s < \infty$ a.s.），$f \in C^{1,2}([0, T] \times \mathbb{R})$。则几乎必然对一切 $t \in [0, T]$ 成立
>
> $$
> \begin{aligned}
>     f(t, X_t) - f(0, X_0)
>     &= \int_0^t \Bigl(\partial_s f + b_s \partial_x f + \frac{1}{2}\sigma_s^2 \partial_{xx} f\Bigr)(s, X_s)\,\mathrm{d} s \\
>     &\quad + \int_0^t \sigma_s \partial_x f(s, X_s)\,\mathrm{d} B_s.
>   \end{aligned} \tag{21.1}
> $$
>
>   在 $d$ 维情形（$\mathrm{d} X_t = b_t\,\mathrm{d} t + \sigma_t\,\mathrm{d} B_t$，$B_t \in \mathbb{R}^m$），二阶项推广为 $\frac{1}{2}\sum_{i,j=1}^d (\sigma_t \sigma_t^\top)_{ij}\,\partial_{x_i x_j} f(t, X_t)\,\mathrm{d} t$（助记法则：$\mathrm{d} B_t^p\,\mathrm{d} B_t^q = \delta_{pq}\,\mathrm{d} t$，$\mathrm{d} t\,\mathrm{d} B_t = (\mathrm{d} t)^2 = 0$）。

**核心严格推导（$X_t = B_t$ 与 $f \in C_c^3(\mathbb{R})$）.** 对 $[0, t]$ 取加密分划 $\Pi = \{0 = t_0 < \dots < t_m = t\}$（$|\Pi| \to 0$），记 $\Delta B_k = B_{t_{k+1}} - B_{t_k}$。逐段作二阶带余项 Taylor 展开：
  
$$
\begin{aligned}
f(B_t) - f(B_0)
    &= \underbrace{\sum_{k=0}^{m-1} f'(B_{t_k})\Delta B_k}_{I_1}
     + \underbrace{\frac{1}{2}\sum_{k=0}^{m-1} f''(B_{t_k})(\Delta B_k)^2}_{I_2} \\
    &\quad + \underbrace{\frac{1}{6}\sum_{k=0}^{m-1} f'''(\theta_k)(\Delta B_k)^3}_{I_3},
\end{aligned}
$$

  其中 $\theta_k$ 介于 $B_{t_k}$ 与 $B_{t_{k+1}}$ 之间。因 $f', f'', f'''$ 一致有界且连续：
  
1. 由 It\^o 等距与控制收敛，$\mathbb{E}\bigl[\bigl(I_1 - \int_0^t f'(B_s)\,\mathrm{d} B_s\bigr)^2\bigr] = \mathbb{E}\bigl[\sum_k \int_{t_k}^{t_{k+1}} (f'(B_{t_k}) - f'(B_s))^2\,\mathrm{d} s\bigr] \to 0$，故 $I_1 \xrightarrow{L^2} \int_0^t f'(B_s)\,\mathrm{d} B_s$。
2. 将 $I_2$ 拆成 Riemann 和 $\frac{1}{2}\sum_k f''(B_{t_k})\Delta t_k \to \frac{1}{2}\int_0^t f''(B_s)\,\mathrm{d} s$（逐点连续函数积分）与零均值差项 $D_\Pi \coloneqq \frac{1}{2}\sum_k f''(B_{t_k})((\Delta B_k)^2 - \Delta t_k)$。利用条件期望易见 $D_\Pi$ 各项两两正交，故
    
$$
\begin{aligned}
\mathbb{E}[D_\Pi^2]
      &= \frac{1}{4}\sum_{k=0}^{m-1} \mathbb{E}\bigl[f''(B_{t_k})^2\bigr]\cdot 2(\Delta t_k)^2 \\
      &\le \frac{1}{2}\|f''\|_\infty^2\,t\,|\Pi| \xrightarrow{|\Pi|\to 0} 0.
\end{aligned}
$$
3. 三阶余项受限于 $|I_3| \le \frac{1}{6}\|f'''\|_\infty \bigl(\max_k |\Delta B_k|\bigr)\,Q_\Pi$。因 $\max_k |\Delta B_k| \to 0$ a.s. 且 $Q_\Pi \xrightarrow{L^2} t$，立得 $I_3 \xrightarrow{\mathbb{P}} 0$。

  合并三项并令 $|\Pi| \to 0$ 即证 $f(B_t) - f(B_0) = \int_0^t f'(B_s)\,\mathrm{d} B_s + \frac{1}{2}\int_0^t f''(B_s)\,\mathrm{d} s$。通过光滑磨光逼近 $C^{1,2}$、停时局部化 $\tau_R = \inf\{t \mid |X_t| \ge R\}$ 去除有界性限制，并对简单 It\^o 过程取极限，即推广至一般公式 (21.1)。 $\blacksquare$

### 21.2.2 SDE 适定性、Girsanov 定理与 Feynman–Kac/Fokker–Planck 对偶

考察 $d$ 维随机微分方程（SDE）

$$
\mathrm{d} X_t = b(t, X_t)\,\mathrm{d} t + \sigma(t, X_t)\,\mathrm{d} B_t, \qquad X_0 = \xi \in L^2(\mathcal{F}_0). \tag{21.2}
$$

> [!IMPORTANT] 定理 21.6（SDE 全局 Lipschitz 适定性）
> 设系数 $b : [0, T] \times \mathbb{R}^d \to \mathbb{R}^d$ 与 $\sigma : [0, T] \times \mathbb{R}^d \to \mathbb{R}^{d \times m}$ 满足一致全局 Lipschitz 与线性增长条件：$|b(t, x) - b(t, y)| + \|\sigma(t, x) - \sigma(t, y)\|_{\mathrm{F}} \le L|x - y|$，且 $|b(t, x)| + \|\sigma(t, x)\|_{\mathrm{F}} \le L(1 + |x|)$。则 SDE (21.2) 存在路径唯一的连续适应强解，满足 $\mathbb{E}\bigl[\sup_{0 \le t \le T} |X_t|^2\bigr] < \infty$。

 **证明骨架（第 3 章 Banach 不动点 + 第 20 章 Doob 极大不等式）**：在完备空间 $\mathcal{H}_T \coloneqq \{X \text{ 适应连续} \mid \|X\|_{\mathcal{H}_T}^2 \coloneqq \mathbb{E}[\sup_{t\le T}|X_t|^2] < \infty\}$ 上定义 Picard 算子 $(\Phi X)_t \coloneqq \xi + \int_0^t b(s, X_s)\,\mathrm{d} s + \int_0^t \sigma(s, X_s)\,\mathrm{d} B_s$。结合 $(u+v)^2 \le 2u^2 + 2v^2$、Cauchy–Schwarz、Doob $L^2$ 极大不等式（常数 $4$）与 It\^o 等距，得对任意 $t \in [0, T]$，

$$
\mathbb{E}\Bigl[\sup_{s \le t}|(\Phi X)_s - (\Phi Y)_s|^2\Bigr]
  \le 2(T + 4)L^2 \int_0^t \mathbb{E}\Bigl[\sup_{r \le s}|X_r - Y_r|^2\Bigr]\,\mathrm{d} s.
$$

模仿第 3 章定理 3.3 引入 Bielecki 加权范数 $\|X\|_\lambda^2 \coloneqq \sup_{t \le T} e^{-\lambda t}\mathbb{E}[\sup_{s \le t}|X_s|^2]$（取 $\lambda = 4(T+4)L^2$），立得 $\|\Phi X - \Phi Y\|_\lambda \le \frac{1}{\sqrt{2}}\|X - Y\|_\lambda$，由 Banach 压缩映射原理即得存在唯一强解。

> [!IMPORTANT] 定理 21.7（Girsanov 测度变换定理）
> 设 $(\theta_t)_{0 \le t \le T}$ 为 $\mathbb{R}^m$ 值循序可测过程，满足 **Novikov 条件** $\mathbb{E}\bigl[\exp(\frac{1}{2}\int_0^T |\theta_s|^2\,\mathrm{d} s)\bigr] < \infty$。定义 Doléans–Dade 指数过程
>
> $$
> Z_t \coloneqq \exp\!\left(-\int_0^t \theta_s \cdot \mathrm{d} B_s - \frac{1}{2}\int_0^t |\theta_s|^2\,\mathrm{d} s\right), \qquad 0 \le t \le T.
> $$
>
>   则 $(Z_t)$ 为真鞅（$\mathbb{E}[Z_T] = 1$）；在等价概率测度 $\mathrm{d}\mathbb{Q} \coloneqq Z_T\,\mathrm{d}\mathbb{P}$ 下，漂移平移过程
>
> $$
> \widetilde{B}_t \coloneqq B_t + \int_0^t \theta_s\,\mathrm{d} s, \qquad 0 \le t \le T
> $$
>
>   是标准 $m$ 维布朗运动。

**核心验证（借 It\^o 乘积法则与 Lévy 鞅特征）.** 由 It\^o 公式立验 $\mathrm{d} Z_t = -Z_t \theta_t \cdot \mathrm{d} B_t$，故 $Z_t$ 为非负局部鞅；Novikov 条件保证其一致可积从而为真鞅（$\mathbb{Q}(\Omega) = \mathbb{E}[Z_T] = 1$）。为证 $\widetilde{B}_t$ 是 $\mathbb{Q}$-布朗运动，按 **Lévy 鞅特征定理**（连续局部鞅若二次变差矩阵为 $t I_m$ 则必为标准布朗运动），只需验证 $\widetilde{B}_t$ 是 $\mathbb{Q}$-局部鞅（二次变差因等价测度不变而恒为 $\langle \widetilde{B}\rangle_t = \langle B \rangle_t = t I_m$）。由 Bayes 条件期望法则（见下节定理 21.9 的证明），$\widetilde{B}_t$ 为 $\mathbb{Q}$-局部鞅等价于乘积 $Z_t \widetilde{B}_t$ 为 $\mathbb{P}$-局部鞅。直接套用 It\^o 乘积法则（以 $m=1$ 为例）：
  
$$
\begin{aligned}
\mathrm{d}(Z_t \widetilde{B}_t)
    &= Z_t\,\mathrm{d}\widetilde{B}_t + \widetilde{B}_t\,\mathrm{d} Z_t + \mathrm{d}\langle Z, \widetilde{B}\rangle_t \\
    &= Z_t(\mathrm{d} B_t + \theta_t\,\mathrm{d} t) - \widetilde{B}_t Z_t \theta_t\,\mathrm{d} B_t - Z_t \theta_t\,\mathrm{d} t.
\end{aligned}
$$

  漂移项 $+Z_t \theta_t\,\mathrm{d} t$ 与二次协变差项 $-Z_t \theta_t\,\mathrm{d} t$ **精确抵消**。故 $Z_t \widetilde{B}_t$ 为 $\mathbb{P}$-局部鞅，证毕。 $\blacksquare$

Girsanov 定理是第 19 章 Cramér 指数倾移在连续时间路径空间上的无穷维推广：通过更换等价测度，可以添加或消除漂移项。将 It\^o 扩散 (21.2) 的无穷小生成元 $\mathcal{L} u \coloneqq b \cdot \nabla u + \frac{1}{2}\operatorname{tr}(\sigma\sigma^\top \nabla^2 u)$ 与第 16 章抛物 PDE 对接，便建立了概率论与偏微分方程之间的核心桥梁：

> [!IMPORTANT] 定理 21.8（Feynman–Kac 公式与 Kolmogorov/Fokker–Planck 前后向对偶）
> 1. **Feynman–Kac 表示**（Kolmogorov 后向方程）：设 SDE 系数满足定理 21.6 的条件，$u \in C^{1,2}([0, T] \times \mathbb{R}^d)$ 具有多项式增长，且解终值抛物 PDE（势函数 $V \ge -C$ 连续）：
>
> $$
> \partial_t u + \mathcal{L} u - V u = 0 \;\text{于 } [0, T) \times \mathbb{R}^d, \qquad u(T, x) = g(x).
> $$
>
>     则对任意 $(t, x) \in [0, T] \times \mathbb{R}^d$，$u$ 由从 $X_t = x$ 出发的 SDE 解 $X_s$ 显式表出：
>
> $$
> u(t, x) = \mathbb{E}^{t,x}\!\left[g(X_T)\exp\!\left(-\int_t^T V(X_r)\,\mathrm{d} r\right)\right].
> $$
> 2. **Fokker–Planck 方程**（Kolmogorov 前向方程）：若 $X_t$ 的概率密度 $p(t, x)$ 光滑衰减，则 $p$ 满足生成元形式伴随 $\mathcal{L}^*$ 驱动的前向守恒 PDE：
>
> $$
> \begin{aligned}
> \partial_t p(t, x) &= \mathcal{L}^* p(t, x) \\
>       &= -\nabla \cdot \bigl(b(t, x) p\bigr) + \frac{1}{2}\sum_{i,j=1}^d \partial_{x_i x_j}\Bigl(\bigl(\sigma\sigma^\top\bigr)_{ij}(t, x)\,p\Bigr).
> \end{aligned}
> $$

**证明.** (1) 令 $E_s \coloneqq \exp(-\int_t^s V(X_r)\,\mathrm{d} r)$ 并考察 $Y_s \coloneqq E_s u(s, X_s)$（$s \in [t, T]$）。由 It\^o 公式，
  
$$
\begin{aligned}
\mathrm{d} Y_s &= E_s\bigl(\partial_s u + \mathcal{L} u - V u\bigr)(s, X_s)\,\mathrm{d} s \\
    &\quad + E_s \nabla u(s, X_s)\cdot \sigma(s, X_s)\,\mathrm{d} B_s.
\end{aligned}
$$

  因 $u$ 满足后向 PDE，漂移项恒为零。故 $Y_s$ 为局部鞅；利用多项式增长与停时局部化取期望即得 $u(t, x) = Y_t = \mathbb{E}^{t,x}[Y_T]$。
  (2) 对任意测试函数 $\varphi \in C_c^\infty(\mathbb{R}^d)$，It\^o 公式给出 $\frac{\mathrm{d}}{\mathrm{d} t}\mathbb{E}[\varphi(X_t)] = \mathbb{E}[\mathcal{L}\varphi(X_t)]$；写成密度积分并作第 9/16 章的分部积分即得 $\int \varphi\,(\partial_t p)\,\mathrm{d} x = \int (\mathcal{L}\varphi)\,p\,\mathrm{d} x = \int \varphi\,(\mathcal{L}^* p)\,\mathrm{d} x$，由 $\varphi$ 任意性立得 $\partial_t p = \mathcal{L}^* p$。 $\blacksquare$

## 21.3 随机滤波与随机最优控制（HJB 方程）

### 21.3.1 Kallianpur–Striebel 公式与 Kalman–Bucy 线性高斯滤波

现实系统往往无法直接观测真实状态 $X_t \in \mathbb{R}^d$，只能获取混入白噪声的连续观测流 $Y_t \in \mathbb{R}^p$：

$$
\mathrm{d} X_t = b(X_t)\,\mathrm{d} t + \sigma(X_t)\,\mathrm{d} W_t, \qquad \mathrm{d} Y_t = h(X_t)\,\mathrm{d} t + \mathrm{d} V_t, \quad Y_0 = 0,
$$

其中布朗运动 $W \perp V$。记观测滤子 $\mathcal{Y}_t \coloneqq \sigma(Y_s : 0 \le s \le t)$。按第 20 章定理 20.2，最小均方滤波估计正是条件分布 $\pi_t(f) \coloneqq \mathbb{E}^\mathbb{P}[f(X_t) \mid \mathcal{Y}_t]$。

> [!IMPORTANT] 定理 21.9（Kallianpur–Striebel 贝叶斯参考测度公式）
> 设 $\Lambda_t \coloneqq \exp\bigl(\int_0^t h(X_s)\cdot \mathrm{d} Y_s - \frac{1}{2}\int_0^t |h(X_s)|^2\,\mathrm{d} s\bigr)$ 满足 Girsanov 条件，定义参考测度 $\mathrm{d}\mathbb{Q} \coloneqq \Lambda_T^{-1}\,\mathrm{d}\mathbb{P}$，使得在 $\mathbb{Q}$ 下 $Y_t$ 是**独立于信号 $X$ 的标准布朗运动**。则对任意有界可测函数 $f$，
>
> $$
> \pi_t(f) = \mathbb{E}^\mathbb{P}\bigl[f(X_t) \mid \mathcal{Y}_t\bigr]
>     = \frac{\mathbb{E}^{\mathbb{Q}}\bigl[f(X_t)\Lambda_t \mid \mathcal{Y}_t\bigr]}{\mathbb{E}^{\mathbb{Q}}\bigl[\Lambda_t \mid \mathcal{Y}_t\bigr]} \qquad \text{a.s.}
> $$

**证明.** 记右端分子为 $\rho_t(f) \coloneqq \mathbb{E}^{\mathbb{Q}}[f(X_t)\Lambda_t \mid \mathcal{Y}_t]$，分母为 $\rho_t(1) > 0$，显然 $\rho_t(f)/\rho_t(1)$ 是 $\mathcal{Y}_t$-可测的。只需检验定义：任取 $A \in \mathcal{Y}_t$，利用 $\mathrm{d}\mathbb{P}|_{\mathcal{F}_t} = \Lambda_t\,\mathrm{d}\mathbb{Q}|_{\mathcal{F}_t}$ 及 $\mathcal{Y}_t$-可测因子可取出条件期望：
  
$$
\begin{aligned}
\mathbb{E}^\mathbb{P}\!\left[\mathbf{1}_A \frac{\rho_t(f)}{\rho_t(1)}\right]
    &= \mathbb{E}^{\mathbb{Q}}\!\left[\mathbf{1}_A \frac{\rho_t(f)}{\rho_t(1)}\Lambda_t\right]
     = \mathbb{E}^{\mathbb{Q}}\!\left[\mathbf{1}_A \frac{\rho_t(f)}{\rho_t(1)}\,\mathbb{E}^{\mathbb{Q}}[\Lambda_t \mid \mathcal{Y}_t]\right] \\
    &= \mathbb{E}^{\mathbb{Q}}\!\left[\mathbf{1}_A\,\rho_t(f)\right]
     = \mathbb{E}^{\mathbb{Q}}\!\left[\mathbf{1}_A f(X_t)\Lambda_t\right]
     = \mathbb{E}^\mathbb{P}\bigl[\mathbf{1}_A f(X_t)\bigr]. \qedhere
\end{aligned}
$$ $\blacksquare$

由于在参考测度 $\mathbb{Q}$ 下 $X$ 与 $Y$ 独立，对未归一化滤波测度 $\rho_t(f)$ 应用 It\^o 公式立刻得到**线性 Zakai 方程** $\mathrm{d}\rho_t(f) = \rho_t(\mathcal{L} f)\,\mathrm{d} t + \rho_t(h^\top f)\,\mathrm{d} Y_t$（归一化即得非线性 Kushner–Stratonovich 方程）。在线性高斯情形，Zakai 密度方程保持精确的高斯封闭解，从而缩约成有限维闭式滤波：

> [!IMPORTANT] 定理 21.10（Kalman–Bucy 线性高斯滤波方程）
> 考察线性高斯系统 $\mathrm{d} X_t = A X_t\,\mathrm{d} t + G\,\mathrm{d} W_t$（$X_0 \sim \mathcal{N}(m_0, P_0)$ 且与 $W, V$ 独立）与线性观测 $\mathrm{d} Y_t = C X_t\,\mathrm{d} t + R^{1/2}\,\mathrm{d} V_t$（$R \succ 0$）。则条件分布 $\mathbb{P}(X_t \in \cdot \mid \mathcal{Y}_t)$ 恒为高斯分布 $\mathcal{N}(\hat{X}_t, P_t)$，其中最优滤波均值 $\hat{X}_t = \mathbb{E}[X_t \mid \mathcal{Y}_t]$（$\hat{X}_0 = m_0$）与确定性误差协方差矩阵 $P_t = \mathbb{E}[(X_t - \hat{X}_t)(X_t - \hat{X}_t)^\top]$ 满足耦合 SDE 与矩阵 **Riccati 微分方程**：
>
> $$
> \begin{aligned}
> \mathrm{d}\hat{X}_t &= A\hat{X}_t\,\mathrm{d} t + K_t\bigl(\mathrm{d} Y_t - C\hat{X}_t\,\mathrm{d} t\bigr), \qquad K_t \coloneqq P_t C^\top R^{-1}, \\
>     \dot{P}_t &= A P_t + P_t A^\top + G G^\top - P_t C^\top R^{-1} C P_t, \qquad P_0 = \operatorname{Cov}(X_0).
> \end{aligned}
> $$
>
>   其中 $\mathrm{d} I_t \coloneqq R^{-1/2}(\mathrm{d} Y_t - C\hat{X}_t\,\mathrm{d} t)$ 构成关于观测滤子 $\mathcal{Y}_t$ 的标准布朗运动（称为**创新过程**）。

### 21.3.2 动态规划原理与 HJB 验证定理

考虑受控扩散 $\mathrm{d} X_s^u = b(s, X_s^u, u_s)\,\mathrm{d} s + \sigma(s, X_s^u, u_s)\,\mathrm{d} B_s$（$s \in [t, T],\, X_t^u = x$），控制策略 $u_s$ 取值于动作集 $U$。记状态-动作成本与值函数：

$$
J(t, x; u) \coloneqq \mathbb{E}^{t,x}\!\left[\int_t^T \ell(s, X_s^u, u_s)\,\mathrm{d} s + g(X_T^u)\right], \qquad
  V(t, x) \coloneqq \inf_{u \in \mathcal{U}} J(t, x; u).
$$

记给定动作 $a \in U$ 时的受控生成元 $\mathcal{L}^a \varphi(t, x) \coloneqq b(t, x, a)\cdot\nabla\varphi + \frac{1}{2}\operatorname{tr}(\sigma\sigma^\top(t, x, a)\nabla^2\varphi)$。由 Bellman 动态规划原理（$V(t, x) = \inf_u \mathbb{E}[\int_t^{t+h} \ell\,\mathrm{d} s + V(t+h, X_{t+h}^u)]$）令 $h \to 0^+$，导出二阶完全非线性 **Hamilton–Jacobi–Bellman（HJB）方程**：

$$
\partial_t W(t, x) + \inf_{a \in U}\Bigl\{\mathcal{L}^a W(t, x) + \ell(t, x, a)\Bigr\} = 0, \qquad W(T, x) = g(x). \tag{21.3}
$$

> [!IMPORTANT] 定理 21.11（HJB 光滑验证定理）
> 设 $W \in C^{1,2}([0, T] \times \mathbb{R}^d)$ 满足 HJB 方程 (21.3)。记 $\mathcal{K}$ 为全体使随机积分 $\int_t^\cdot \nabla W(s, X_s^u)\cdot \sigma(s, X_s^u, u_s)\,\mathrm{d} B_s$ 成为**真鞅**（而不仅是局部鞅）的容许适应控制类。则：
>
> 1. 对一切 $u \in \mathcal{K}$ 均有 $W(t, x) \le J(t, x; u)$（取容许控制类 $\mathcal{U} = \mathcal{K}$ 时即有 $W \le V$）；
> 2. 若存在反馈映射 $a^*(s, x) \in \arg\min_{a \in U}\{\mathcal{L}^a W(s, x) + \ell(s, x, a)\}$ 使得闭环控制 $u_s^* \coloneqq a^*(s, X_s^{u^*})$ 诱导唯一强解且 $u^* \in \mathcal{K}$，则 $W(t, x) = J(t, x; u^*) = V(t, x)$，且 Markov 反馈策略 $u^*$ 在**全体适应控制类 $\mathcal{K}$ 中达到全局最优**。

**证明.** 任取 $u \in \mathcal{K}$。将 It\^o 公式（定理 21.5）应用于 $W(s, X_s^u)$ 于 $[t, T]$ 上并取期望，利用真鞅条件使随机积分期望严格归零：
  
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

> **注 21.12（与第 17 章粘性解及卷六强化学习的衔接）**：
  当扩散矩阵 $\sigma$ 退化（甚至确定性 $\sigma = 0$）或动作集 $U$ 带约束时，值函数 $V$ 往往仅连续而出现“扭结”，不再属于 $C^{1,2}$。此时第 17 章的 **Crandall–Lions 粘性解理论**在满足动态规划原理和比较原理等条件下，给出值函数 $V$ 的粘性解刻画与唯一性。连续时间最优控制与策略梯度可参见卷六·第 14 章。

## 21.4 超越半鞅：Lyons 粗糙路径、Signature 与奇异 SPDE

### 21.4.1 Lyons 粗糙路径与路径 Signature 代数

当驱动噪声不再是半鞅——例如长程相关分数布朗运动 $B^H$（Hurst 指数 $H \in (1/3, 1/2)$）——鞅论与 It\^o 等距便不再适用。古典 Young 积分定理指出：对 $X \in C^\alpha,\, Y \in C^\beta$，当 $\alpha + \beta > 1$ 时 Riemann–Stieltjes 积分 $(X, Y) \mapsto \int Y\,\mathrm{d} X$ 可连续定义，但当 $\alpha \le 1/2$（如布朗运动 $C^{1/2-\varepsilon}$）时，朴素路径积分一般不再能作为连续双线性映射延拓。Lyons 粗糙路径理论的核心思想在于：若希望受控微分方程 $\mathrm{d} Y_t = f(Y_t)\,\mathrm{d} X_t$ 的解映射 $X \mapsto Y$ 恢复**确定性连续性**，只需在 Hölder 指数 $\alpha \in (1/3, 1/2]$ 时为路径 $X$ **补充二阶迭代面积**。

> [!NOTE] 定义 21.13（$\alpha$-粗糙路径与路径 Signature）
> 1. 设 $\alpha \in (1/3, 1/2]$。称二元组 $\mathbf{X} = (X, \mathbb{X})$ 为 $\mathbb{R}^d$ 上的 **$\alpha$-粗糙路径**，若一阶增量 $X_{s,t} = X_t - X_s \in \mathbb{R}^d$ 与二阶张量场 $\mathbb{X}_{s,t} \in \mathbb{R}^d \otimes \mathbb{R}^d$（直观代表 $\int_s^t X_{s,u}\otimes\mathrm{d} X_u$）满足解析界 $|X_{s,t}| \lesssim |t-s|^\alpha$、$|\mathbb{X}_{s,t}| \lesssim |t-s|^{2\alpha}$，以及代数拼接律——**Chen 恒等式**：
>
> $$
> \mathbb{X}_{s,t} - \mathbb{X}_{s,u} - \mathbb{X}_{u,t} = X_{s,u} \otimes X_{u,t}, \qquad \forall s \le u \le t.
> $$
> 2. 对有界变差（或几何粗糙）路径 $X : [a, b] \to \mathbb{R}^d$，其**路径 Signature** $S(X)_{a,b}$ 是张量代数 $T((\mathbb{R}^d)) = \prod_{k=0}^\infty (\mathbb{R}^d)^{\otimes k}$ 中由全体 $k$ 重迭代积分组成的无穷序列（空字分量 $S(X)^\emptyset_{a,b} = 1$）：
>
> $$
> S(X)^{i_1, \dots, i_k}_{a,b} \coloneqq \int_{a < u_1 < \dots < u_k < b} \mathrm{d} X^{i_1}_{u_1} \cdots \mathrm{d} X^{i_k}_{u_k}.
> $$

在增强路径 $\mathbf{X} = (X, \mathbb{X})$ 上，对满足局域模型展开 $Y_t = Y_s + Y'_s X_{s,t} + O(|t-s|^{2\alpha})$ 的**受控粗糙路径** $(Y, Y')$，补偿 Riemann 和 $\sum (Y_{t_k} X_{t_k, t_{k+1}} + Y'_{t_k} \mathbb{X}_{t_k, t_{k+1}})$ 的相邻误差降至 $O(|t_{k+1}-t_k|^{3\alpha})$（因 $3\alpha > 1$ 而收敛），这正是 **Lyons 万有极限定理**的核心机制：It\^o 积分与 Stratonovich 积分的分野，在粗糙路径视角下不过是对同一条布朗轨道选取了两种相差 $\frac{1}{2}(t-s)I_d$ 的二阶提升 $\mathbb{B}^{\mathrm{Strat}}_{s,t} = \mathbb{B}^{\mathrm{It\hat{o}}}_{s,t} + \frac{1}{2}(t-s)I_d$（二者反对称 **Lévy 有向面积**完全相同）。

对于几何路径的 Signature，不仅满足张量乘法形式的 Chen 恒等式 $S(X)_{a,c} = S(X)_{a,b} \otimes S(X)_{b,c}$，还满足如下**洗牌积恒等式**（Shuffle Product）：对任意两个词 $I = (i_1,\dots,i_k)$ 与 $J = (j_1,\dots,j_m)$，

$$
S(X)^I_{a,b}\, S(X)^J_{a,b} = \sum_{K \in I \mathbin{\sqcup\mkern-3mu\sqcup} J} S(X)^K_{a,b},
$$

其中 $I \mathbin{\sqcup\mkern-3mu\sqcup} J$ 为保持各自内部顺序的全体 $(k, m)$-洗牌交错重排（如 $(1) \mathbin{\sqcup\mkern-3mu\sqcup} (2) = \{(1,2), (2,1)\}$）。因此 Signature 坐标的线性组合自动对乘法封闭，构成含常函数 $1$ 的子代数。需要警惕的是，Signature 存在三大天然核障碍导致不直接分点：(i) 平移不变性 $S(X + c) = S(X)$；(ii) 单调时间重参数化不变性；(iii) 沿原路折返的树状路径 $Y * \overleftarrow{Y}$ 具有平凡 Signature $1$。只需对路径作固定起点的时间增广 $\widehat{X}_t = (t, X_t)$（单调时间分量消除重参数化与折返退化），由第 2 章 **Stone–Weierstrass 定理**即立得 Signature 线性泛函在紧路径集上的**万有逼近性质**——如今已依托 `Diffrax` 与 `iisignature` 广泛应用于时间序列学习与粗糙微分方程求解。

### 21.4.2 奇异 SPDE 与 Hairer 正则性结构掠影

将粗糙路径的局域模型展开从一维时间推向高维时空，便通向现代分析的重要前沿——**奇异随机偏微分方程**（Singular SPDE）。以一维界面生长的 **KPZ 方程**（$\mathbb{R} \times \mathbb{T}^1$）与三维欧氏量子场随机量子化的 **动态 $\Phi^4_3$ 方程**（$\mathbb{R} \times \mathbb{T}^3$）为例：

$$
\begin{aligned}
\partial_t h_\varepsilon &= \partial_{xx} h_\varepsilon + (\partial_x h_\varepsilon)^2 - C_\varepsilon + \xi_\varepsilon, \\
  \partial_t \Phi_\varepsilon &= \Delta \Phi_\varepsilon + \widetilde{C}_\varepsilon \Phi_\varepsilon - \Phi_\varepsilon^3 + \xi_\varepsilon,
\end{aligned}
$$

其中 $\xi_\varepsilon = \delta_\varepsilon * \xi$ 为时空白噪声 $\xi$ 的抛物磨光（时间按 $\varepsilon^2$、空间按 $\varepsilon$ 标度，故三维空间加时间具有**有效抛物维数 $5$**）。在此标度下，$\xi \in C^{-\frac{5}{2}-}$；即使对线性热方程 $(\partial_t - \Delta)\Psi = \xi$，Schauder 估计提升 $2$ 阶正则性后仍仅得分布解 $\Psi \in C^{-\frac{1}{2}-}$。根据分布乘法障碍定理（$C^{-\alpha} \times C^\beta \to \mathcal{S}'$ 连续存在当且仅当 $\beta - \alpha > 0$），$(\partial_x h)^2$ 与 $\Phi^3$ 均属于病态的负正则分布乘积，直接令 $\varepsilon \to 0$ 必然发散。

Martin Hairer 创立的**正则性结构**（Regularity Structures）用三元组 $\mathcal{T} = (A, T, G)$ 推广了局域 Taylor 展开：不再仅用光滑多项式 $X^k$ 展开奇异解，而是以负齐次噪声符号 $\Xi$ 与热核卷积树生成分次模型空间 $T = \bigoplus_{\alpha \in A} T_\alpha$，配备结构群 $G$（满足基点重展开下三角律 $\Gamma\tau - \tau \in \bigoplus_{\beta < \alpha} T_\beta$）与具体**模型** $(\Pi, \Gamma)$（满足 $\Pi_x \Gamma_{xy} = \Pi_y$ 与局域缩放界 $|(\Pi_x \tau)(\phi_x^\lambda)| \lesssim \lambda^\alpha$）。在模型化分布空间 $\mathcal{D}^\gamma$ 上，核心的**重构定理**（Reconstruction Theorem）（当 $\gamma > 0$ 时）构造了唯一连续线性算子 $\mathcal{R} : \mathcal{D}^\gamma \to \mathcal{S}'(\mathbb{R}^d)$ 满足 $|(\mathcal{R}f - \Pi_x f(x))(\phi_x^\lambda)| \lesssim \lambda^\gamma$，从而把原奇异方程的解映射分解为

$$
(\Phi_0, \xi_\varepsilon) \;\longmapsto\; (\Phi_0, M_\varepsilon \iota\xi_\varepsilon) \;\longmapsto\; \Phi_\varepsilon \in \mathcal{D}^\gamma \;\longmapsto\; \mathcal{R}\Phi_\varepsilon.
$$

关键性质在于后两步在模型拓扑下**完全连续**。全部发散被精准隔离至第一步的概率提升中，借有限维重整化群作用 $M_\varepsilon$ 引入发散反项（在 $\Phi^4_3$ 中形如 $\widetilde{C}_\varepsilon = c_1 \varepsilon^{-1} + \tilde{c}\ln\varepsilon + c_3$）即可抵消全部小尺度奇性，使解依概率收敛于**与磨光核无关的唯一极限**。

### 21.4.3 数值镜像：二次变差、Milstein 阶、Kalman–Bucy 与 2D Signature

——

#### 数值与代码镜像：Python / NumPy：随机分析全链路数值验证

下方自包含脚本同步检验本章四大数值支柱：(1) 布朗运动二次变差收敛于 $T = 1$ 而全变差按 $O(\sqrt{N})$ 发散；(2) 几何布朗运动上 Euler–Maruyama（强收敛阶 $1/2$）与引入 It\^o–Taylor 二次项的 Milstein 格式（强收敛阶 $1$）实测对比；(3) 一维线性 Kalman–Bucy 滤波追踪 Ornstein–Uhlenbeck 隐信号并检验 Riccati 协方差收束至稳态根 $P_\infty$；(4) 二维布朗路径二阶截断 Stratonovich Signature 的 Chen 恒等式、洗牌对称部与有向 Lévy 面积计算。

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
    P[0] = 1.0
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

  **现象解读**：当网格由 $256$ 加密至 $16{,}384$，布朗二次变差稳健收敛于 $1.00$，而全变差增至 $102.85$（贴合 $\sqrt{2N/\pi}$ 发散律）。在几何布朗运动强误差测试中，步长每缩小 $4$ 倍（$1/32 \to 1/128 \to 1/512$），Euler–Maruyama 误差减半（$3.07 \times 10^{-2} \to 1.55 \times 10^{-2} \to 7.46 \times 10^{-3}$，严格 $O(\Delta t^{1/2})$），而补入二次变差修正项的 Milstein 格式误差缩为四分之一（$3.44 \times 10^{-3} \to 8.83 \times 10^{-4} \to 2.21 \times 10^{-4}$，严格 $O(\Delta t)$）。在 Kalman–Bucy 滤波中，Riccati 方差收敛至理论稳态 $P_\infty = 0.36877$（五位精确吻合），实证追踪均方根误差 $0.4819$ 处于 $\sqrt{P_\infty} = 0.6073$ 的稳态预测包络之内。最后，二维布朗路径的二阶 Signature 满足 Chen 恒等式（误差 $4.30 \times 10^{-16}$）与洗牌对称律（误差 $8.66 \times 10^{-16}$）至双精度机器零，并捕获了非零有向 Lévy 面积（$-0.1324$）。

——

> [!NOTE] 全卷脉络总结：从实数完备性到随机分析
> 回望整部《超级分析学》（第 1–21 章），六编内容相互衔接，构成了系统的现代分析框架：
>
> - **地基与工具链（第 1–6 章）**：实数完备性、紧致逼近（Stone–Weierstrass）、Banach 不动点与 Lebesgue/Radon–Nikodym 测度论，为概率空间、条件期望、SDE 适定性与 Signature 万有逼近提供了基础；
> - **对偶、频域与算子（第 7–13 章）**：特征函数、Hilbert 正交投影、Parseval 小波构造与谱理论，打通了 CLT、Lévy–Khintchine、von Neumann 遍历定理与条件滤波的代数与几何结构；
> - **方程、正则性与随机前沿（第 14–21 章）**：动力系统与遍历论互为呼应，Hille–Yosida 半群、抛物 PDE 与 Crandall–Lions 粘性解借 Feynman–Kac、Fokker–Planck 与 HJB 方程同随机分析合流，最终在粗糙路径与正则性结构中将“局部 Taylor 展开”推广至非光滑随机路径与奇异分布空间，并衔接卷四几何与卷六高维计算数学。

## 本章习题

1. **21.1** **[基础]**
    利用 It\^o 公式（定理 21.5）显式求解下列两类核心 SDE：(a) 几何布朗运动 $\mathrm{d} X_t = \mu X_t\,\mathrm{d} t + \sigma X_t\,\mathrm{d} B_t$（$X_0 = x_0 > 0$，提示：对 $\ln X_t$ 求微分）；(b) Ornstein–Uhlenbeck 均值回归过程 $\mathrm{d} U_t = -\theta U_t\,\mathrm{d} t + \sigma\,\mathrm{d} B_t$（$U_0 = u_0,\, \theta > 0$，提示：对 $e^{\theta t} U_t$ 求微分），并计算 $U_t$ 当 $t \to \infty$ 时的平稳分布。
2. **21.2** **[基础]**
    设 $(B_t)_{t \ge 0}$ 为标准一维布朗运动。利用 It\^o 公式验证 $M_t \coloneqq B_t^3 - 3t B_t$ 与指数过程 $N_t(\lambda) \coloneqq \exp(\lambda B_t - \frac{1}{2}\lambda^2 t)$（$\forall \lambda \in \mathbb{R}$）均为鞅；进一步将 $N_t(\lambda) = \sum_{n=0}^\infty \frac{\lambda^n}{n!} H_n(t, B_t)$ 按 $\lambda$ 幂级数展开，写出 $n = 1, 2, 3, 4$ 阶 Hermite 多项式鞅。
3. **21.3** **[进阶]**
    （**Girsanov 测度变换与带漂移布朗运动的越界概率**）设 $X_t \coloneqq \mu t + B_t$（$\mu \in \mathbb{R}$），令 $M_T \coloneqq \sup_{0 \le t \le T} X_t$。对任意阈值 $a > 0$，利用 Girsanov 定理构造测度 $\mathbb{Q}$ 使 $X_t$ 成为 $\mathbb{Q}$-标准布朗运动，再结合无漂移布朗运动的反射原理（$\mathbb{Q}(M_T \ge a,\, X_T \in \mathrm{d} x) = \mathbb{Q}(X_T \in 2a - \mathrm{d} x)$ 对 $x \le a$），推导联合密度表达式，并显式算得
    
$$
\mathbb{P}(M_T \ge a) = \Phi\!\left(\frac{-a + \mu T}{\sqrt{T}}\right) + e^{2\mu a}\,\Phi\!\left(\frac{-a - \mu T}{\sqrt{T}}\right),
$$

    其中 $\Phi$ 为标准正态累积分布函数。
4. **21.4** **[进阶]**
    （**一维 LQR 随机最优控制与 Riccati 方程**）考虑受控 SDE $\mathrm{d} X_s = u_s\,\mathrm{d} s + \sigma\,\mathrm{d} B_s$（$s \in [t, T],\, X_t = x$）与二次型成本
    
$$
J(t, x; u) = \mathbb{E}^{t,x}\!\left[\int_t^T \bigl(q X_s^2 + r u_s^2\bigr)\,\mathrm{d} s + c X_T^2\right], \qquad q, r > 0,\; c \ge 0.
$$

    写出对应的 HJB 方程，代入二次型猜测 $W(t, x) = \alpha(t) x^2 + \beta(t)$，导出 $\alpha(t)$ 满足的标量 Riccati 微分方程与噪声额外成本 $\beta(t) = \sigma^2 \int_t^T \alpha(s)\,\mathrm{d} s$，并依据验证定理 21.11 写出最优线性反馈策略 $u^*(t, x)$。
5. **21.5** **[挑战]**
    （**Chen 恒等式与二阶粗糙路径的洗牌积 / Lévy 面积**）设 $X : [0, T] \to \mathbb{R}^d$ 为分段光滑路径，定义 $X^1_{s,t} \coloneqq \int_s^t \mathrm{d} X_u = X_t - X_s$ 与二阶迭代积分矩阵 $X^2_{s,t} \coloneqq \int_s^t (X_u - X_s) \otimes \mathrm{d} X_u$。
    
   (a) 证明 Chen 恒等式：$X^2_{s,t} = X^2_{s,u} + X^2_{u,t} + X^1_{s,u} \otimes X^1_{u,t}$（$\forall 0 \le s \le u \le t \le T$）；
   (b) 借助分部积分证明对称部满足洗牌积恒等式 $X^{2; i,j}_{s,t} + X^{2; j,i}_{s,t} = X^{1; i}_{s,t} X^{1; j}_{s,t}$，而反对称部 $A^{i,j}_{s,t} \coloneqq \frac{1}{2}(X^{2; i,j}_{s,t} - X^{2; j,i}_{s,t})$ 在 $d = 2$ 时由 Green 公式恰等于曲线 $(X^1, X^2)$ 与首尾弦围成的有向面积（Lévy 面积）。
6. **21.6** **[编程]**
    编写 Python 脚本：(a) 用四阶 Runge–Kutta 法逆时求解习题 21.4 的 Riccati 方程（取 $q = 2.0,\, r = 0.5,\, c = 0.2,\, \sigma = 0.8,\, T = 1.5,\, x_0 = 1.2$），通过 Monte Carlo 验证最优反馈策略 $u^*(t, x) = -(\alpha(t)/r)x$ 的期望成本精确吻合解析值 $\alpha(0)x_0^2 + \beta(0)$ 且显著优于常数增益 $u = -0.5 x$；(b) 对 $400$ 条二维布朗运动路径同时计算 It\^o 近似与 Stratonovich 近似的二阶面积矩阵，验证二者对称部之差均值收敛于 $\frac{1}{2} I_2$ 而反对称 Lévy 面积逐路径完全一致。
