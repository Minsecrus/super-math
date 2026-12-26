# 第 17 章 时间序列分析：ARMA/GARCH、谱密度与状态空间滤波

> [!TIP] 融合平稳过程频域谱分解、鞅差波动率与贝叶斯滤波
> 经典数理统计大多假设观测样本独立同分布，然而金融价格、脑电信号、气象观测与控制系统轨迹沿时间轴呈现显著相关性、周期振荡、波动率聚集乃至非平稳漂移。如何将第 1 章的平稳遍历理论、第 2 章的鞅差结构、第 3 章的布朗运动与连续滤波，以及卷三第 9 章的 Fourier 调和分析熔冶为可计算的时间序列推断体系，正是本章的核心主线：
>
> 1. **时域–频域对偶与线性参数模型**：以自协方差的非负定性导出 Herglotz 谱表示，以 Hilbert 空间正交投影导出 Wold 分解，进而建立 $\mathrm{ARMA}(p,q)$ 的因果可逆判准、Levinson–Durbin 递推、Bartlett 样本自相关渐近协方差与高斯准极大似然理论；
> 2. **一致谱估计、预测极限与条件异方差**：揭示原始周期图“渐近无偏却不一致”的本质陷阱，构造滞后窗、Welch 与多窗一致谱估计与 Whittle 频域似然，用 Szegő–Kolmogorov 公式刻画预测误差极限，并通过 $\mathrm{GARCH}(p,q)$ 随机矩阵乘积的 Bougerol Lyapunov 指数与 Kesten 递推解释金融重尾波动聚集；
> 3. **状态空间滤波与非平稳长程相依**：建立离散线性高斯 Kalman 滤波、RTS 反向平滑与 EM 估计（衔接第 3 章 Kalman–Bucy 滤波与卷十第 14 章 Riccati 对偶），并刻画单位根 Dickey–Fuller 布朗运动泛函极限、Granger 协整防伪回归，以及分数布朗运动与 $\mathrm{ARFIMA}$ 长记忆过程。

## 17.1 平稳过程、Herglotz 谱表示与 ARMA 模型

离散时间随机过程 $\{X_t\}_{t\in{\mathbb{Z}}}$ 的统计正则性按分布不变性与二阶矩不变性分为两个层次。

> [!NOTE] 定义 17.1（严平稳、宽平稳与自协方差函数）
> 设 $\{X_t\}_{t\in{\mathbb{Z}}}$ 为实值（或复值）离散时间随机过程。
>
> 1. 若对任意 $m\ge 1$、任意时刻 $t_1,\dots,t_m\in{\mathbb{Z}}$ 及任意平移 $h\in{\mathbb{Z}}$，联合分布满足 $(X_{t_1+h},\dots,X_{t_m+h})\stackrel{d}{=}(X_{t_1},\dots,X_{t_m})$，称 $\{X_t\}$ 为**严平稳过程**（strictly stationary process）。
> 2. 若对一切 $t,h\in{\mathbb{Z}}$ 均有 $\mathbb{E}[|X_t|^2]<\infty$、均值 $\mathbb{E}[X_t]\equiv\mu$ 与 $t$ 无关，且**自协方差函数**（autocovariance function）
>
> $$
> \gamma(h) \coloneqq \operatorname{Cov}(X_{t+h}, X_t) = \mathbb{E}\bigl[(X_{t+h}-\mu)\overline{(X_t-\mu)}\bigr]
> $$
>
>   仅依赖滞后 $h$，称 $\{X_t\}$ 为**宽平稳（二阶平稳）过程**（weakly stationary process）。当 $\gamma(0)>0$ 时，定义**自相关函数**（ACF）$\rho(h)\coloneqq\gamma(h)/\gamma(0)$。若 $\mu=0$、$\gamma(0)=\sigma^2>0$ 且 $\gamma(h)=0$（$h\neq 0$），称其为**白噪声**（white noise），记作 $\{Z_t\}\sim\mathrm{WN}(0,\sigma^2)$。

具有有限二阶矩的严平稳过程必为宽平稳过程；反之一般不成立（例如均值为 $0$、方差为 $1$ 但奇偶时刻分别服从正态与 Rademacher 分布的独立列），对实值高斯过程，两者等价。对任意宽平稳过程，$\gamma$ 必为**非负定函数**（nonnegative definite）：对任意 $n\ge 1$、$a_1,\dots,a_n\in{\mathbb{C}}$ 与 $t_1,\dots,t_n\in{\mathbb{Z}}$，有

$$
\sum_{j=1}^{n}\sum_{k=1}^{n} a_j \bar{a}_k\,\gamma(t_j - t_k)
  = \operatorname{Var}\!\left(\sum_{j=1}^{n} a_j X_{t_j}\right) \ge 0. \tag{17.1}
$$

下述基础定理表明，非负定性在频域上恰好等价于正测度的 Fourier 系数，同时在 $L^2({\mathbb{P}})$ 几何中诱导唯一的正交预测分解。

> [!IMPORTANT] 定理 17.2（Herglotz 谱表示与 Wold 正交分解定理）
> 1. **Herglotz 定理（离散 Bochner 定理）**：复序列 $\{\gamma(h)\}_{h\in{\mathbb{Z}}}$ 为某宽平稳过程自协方差函数的充要条件是存在圆周 ${\mathbb{T}}\coloneqq(-\pi,\pi]$ 上唯一的有限正 Borel 测度 $F$（称为**谱测度**，spectral measure），使
>
> $$
> \gamma(h) = \int_{(-\pi,\pi]} e^{ih\omega}\,\mathrm{d} F(\omega)
>     \qquad (\forall\, h\in{\mathbb{Z}}). \tag{17.2}
> $$
>
>   对实值过程，$F$ 关于原点对称；若 $\sum_{h\in{\mathbb{Z}}}|\gamma(h)|<\infty$，则 $F$ 关于 Lebesgue 测度绝对连续，具有连续非负**谱密度**（spectral density，实值过程时为偶函数）
>
> $$
> f(\omega) \coloneqq \frac{1}{2\pi}\sum_{h=-\infty}^{\infty}\gamma(h)e^{-ih\omega},
>     \qquad
>     \gamma(h) = \int_{-\pi}^{\pi} e^{ih\omega} f(\omega)\,\mathrm{d}\omega.
> $$
>
>   进一步，记均值 $\mu\coloneqq\mathbb{E}[X_t]$，由平移酉算子 $U(X_t-\mu)\coloneqq X_{t+1}-\mu$ 在 $L^2({\mathbb{P}})$ 上的谱定理（卷三第 12 章）导出正交增量谱表示 $X_t = \mu + \int_{(-\pi,\pi]} e^{it\omega}\,\mathrm{d} Z(\omega)$，其中 $\mathbb{E}[\mathrm{d} Z(\omega)\overline{\mathrm{d} Z(\omega')}]=\delta_{\omega,\omega'}\,\mathrm{d} F(\omega)$。
> 2. **Wold 正交分解定理**：设 $\{X_t\}_{t\in{\mathbb{Z}}}$ 为零均值实宽平稳过程，记过去线性闭包 $\mathcal{H}_t\coloneqq\overline{\mathrm{span}}\{X_s:s\le t\}\subseteq L^2({\mathbb{P}})$、遥远过去 $\mathcal{H}_{-\infty}\coloneqq\bigcap_{t\in{\mathbb{Z}}}\mathcal{H}_t$，一步预测创新 $\varepsilon_t\coloneqq X_t - \operatorname{Proj}_{\mathcal{H}_{t-1}}(X_t)$ 及方差 $\sigma^2\coloneqq\mathbb{E}[\varepsilon_t^2]$。若 $\sigma^2>0$，则 $\{X_t\}$ 存在唯一正交分解
>
> $$
> X_t = \sum_{j=0}^{\infty}\psi_j \varepsilon_{t-j} + V_t, \tag{17.3}
> $$
>
>   其中 $\psi_0=1$、$\sum_{j=0}^\infty \psi_j^2 < \infty$、$\{\varepsilon_t\}\sim\mathrm{WN}(0,\sigma^2)$ 且 $\varepsilon_t\in\mathcal{H}_t$；而**确定性（奇异）部分** $V_t\in\mathcal{H}_{-\infty}$ 与一切 $\varepsilon_s$ 正交，且对任意 $k\ge 1$ 满足 $V_t=\operatorname{Proj}_{\mathcal{H}_{t-k}}(V_t)$。当 $V_t\equiv 0$ 时称 $\{X_t\}$ 为**纯非确定性**（purely nondeterministic）过程。

**证明.** (1) 充分性立见：由 (17.2)，对任意 $a_1,\dots,a_n\in{\mathbb{C}}$ 有 $\sum_{j,k}a_j\bar{a}_k\gamma(t_j-t_k)=\int_{{\mathbb{T}}}\bigl|\sum_j a_j e^{it_j\omega}\bigr|^2\,\mathrm{d} F(\omega)\ge 0$，由此可按 Kolmogorov 扩张定理构造以 $\gamma$ 为协方差的宽平稳高斯过程。

必要性：对每个 $N\ge 1$ 构造 Fejér–Cesàro 函数

$$
f_N(\omega) \coloneqq \frac{1}{2\pi N}\sum_{j=1}^{N}\sum_{k=1}^{N}\gamma(j-k)e^{-i(j-k)\omega}
  = \frac{1}{2\pi}\sum_{|h|<N}\left(1-\frac{|h|}{N}\right)\gamma(h)e^{-ih\omega}.
$$

取 $a_j=e^{-ij\omega}$ 代入非负定条件 (17.1) 知 $f_N(\omega)\ge 0$。定义圆周 ${\mathbb{T}}$ 上正 Borel 测度 $\mathrm{d} F_N(\omega)\coloneqq f_N(\omega)\,\mathrm{d}\omega$，逐项积分得

$$
\int_{(-\pi,\pi]} e^{im\omega}\,\mathrm{d} F_N(\omega)
  = \begin{cases}
    \bigl(1-|m|/N\bigr)\gamma(m), & |m|<N, \\
    0, & |m|\ge N.
  \end{cases}
$$

取 $m=0$ 知全质量 $F_N({\mathbb{T}})\equiv\gamma(0)$ 一致有界。因 ${\mathbb{T}}$ 紧致，由 Helly–Prokhorov 弱紧性（卷三第 5 章），存在子列 $F_{N_r}$ 弱收敛于有限正测度 $F$。对每个固定 $m\in{\mathbb{Z}}$，$e^{im\omega}\in C({\mathbb{T}})$，沿子列令 $r\to\infty$ 即得 (17.2)。若 $F_1,F_2$ 满足同式，则两者在全部三角多项式上积分相等，由 Weierstrass 稠密性知 $F_1=F_2$。

(2) 令 $\mathcal{M}_t\coloneqq\mathcal{H}_t\ominus\mathcal{H}_{t-1}$。对任意 $s<t$，因 $\mathcal{M}_s\subseteq\mathcal{H}_s\subseteq\mathcal{H}_{t-1}\perp\mathcal{M}_t$，子空间族 $\{\mathcal{M}_s\}_{s\le t}$ 两两正交，且全与 $\mathcal{H}_{-\infty}$ 正交。显然 $\varepsilon_t\in\mathcal{M}_t$ 且 $\mathcal{M}_t=\mathrm{span}\{\varepsilon_t\}$，故 $\{\varepsilon_s\}\sim\mathrm{WN}(0,\sigma^2)$。利用 Hilbert 空间正交直和（卷三第 12 章）$\mathcal{H}_t = \bigl(\bigoplus_{j=0}^\infty \mathcal{M}_{t-j}\bigr)\oplus\mathcal{H}_{-\infty}$，将 $X_t\in\mathcal{H}_t$ 唯一投影展开得 $X_t = \sum_{j=0}^\infty \psi_j\varepsilon_{t-j} + V_t$，其中 $\psi_j \coloneqq \langle X_t,\varepsilon_{t-j}\rangle/\sigma^2$（由宽平稳性独立于 $t$）、$\psi_0 = \langle X_t, X_t-\operatorname{Proj}_{\mathcal{H}_{t-1}}X_t\rangle/\sigma^2 = 1$、$V_t\coloneqq\operatorname{Proj}_{\mathcal{H}_{-\infty}}(X_t)\in\mathcal{H}_{-\infty}$。由 Bessel 不等式知 $\sigma^2\sum_{j=0}^\infty \psi_j^2 \le \gamma(0) < \infty$，唯一性源于正交投影的唯一性。 $\blacksquare$

Wold 分解将纯非确定性平稳过程表示为无限阶移动平均 $\mathrm{MA}(\infty)$，而有限参数化的有理滤波器族正是经典的 $\mathrm{ARMA}(p,q)$ 模型。引入**滞后算子**（backshift operator）$B X_t\coloneqq X_{t-1}$。

> [!NOTE] 定义 17.3（$\mathrm{ARMA}(p,q)$ 模型、因果可逆性与偏自相关）
> 设自回归多项式 $\phi(z)\coloneqq 1-\phi_1 z-\cdots-\phi_p z^p$ 与移动平均多项式 $\theta(z)\coloneqq 1+\theta_1 z+\cdots+\theta_q z^q$ 无公因子（$\phi_p,\theta_q\neq 0$），$\{Z_t\}\sim\mathrm{WN}(0,\sigma^2)$。
>
> 1. 满足线性差分方程 $\phi(B)X_t = \theta(B)Z_t$ 的宽平稳过程 $\{X_t\}$ 称为 **$\mathrm{ARMA}(p,q)$ 过程**（$q=0$ 为 $\mathrm{AR}(p)$，$p=0$ 为 $\mathrm{MA}(q)$；若 $d$ 阶差分 $(1-B)^d X_t$ 为 $\mathrm{ARMA}(p,q)$，称 $\{X_t\}$ 为 $\mathrm{ARIMA}(p,d,q)$）。
> 2. 若存在绝对可和系数 $\{\psi_j\}_{j\ge 0}$（$\sum_{j=0}^\infty|\psi_j|<\infty$）使 $X_t = \sum_{j=0}^\infty \psi_j Z_{t-j}$，称其为**因果的**（causal）；若存在 $\{\pi_j\}_{j\ge 0}$（$\sum_{j=0}^\infty|\pi_j|<\infty$）使 $Z_t = \sum_{j=0}^\infty \pi_j X_{t-j}$，称其为**可逆的**（invertible）。
> 3. 对零均值实宽平稳过程 $\{X_t\}$（$\Gamma_k\succ 0$），定义**偏自相关函数**（PACF）$\alpha(k)$：$\alpha(1)\coloneqq\rho(1)$；对 $k\ge 2$，记 $\mathcal{L}_{2:k}\coloneqq\mathrm{span}\{X_2,\dots,X_k\}$，定义
>
> $$
> \alpha(k) \coloneqq \operatorname{Corr}\!\bigl(X_{k+1}-\operatorname{Proj}_{\mathcal{L}_{2:k}}X_{k+1},\; X_1-\operatorname{Proj}_{\mathcal{L}_{2:k}}X_1\bigr),
> $$
>
>   其值恒等于 $k$ 阶最佳线性预测 $\widehat{X}_{t|t-1}^{(k)}=\sum_{j=1}^k \phi_{k,j} X_{t-j}$ 的末项系数 $\phi_{k,k}$。

> [!IMPORTANT] 命题 17.4（$\mathrm{ARMA}(p,q)$ 因果可逆判准、有理谱与 Levinson–Durbin 递推）
> 1. **根判准与有理谱**：设 $\phi(z)$ 与 $\theta(z)$ 无公根。$\mathrm{ARMA}(p,q)$ 过程因果当且仅当 $\phi(z)\neq 0$ 于闭单位圆盘 $\{z\in{\mathbb{C}}:|z|\le 1\}$（全部根严格位于单位圆外），此时 $\psi(z)=\sum_{j=0}^\infty\psi_j z^j = \theta(z)/\phi(z)$ 在 $|z|\le 1+\delta$ 上解析；可逆当且仅当 $\theta(z)\neq 0$ 于 $|z|\le 1$，此时 $\pi(z)=\phi(z)/\theta(z)$。其谱密度为有理函数
>
> $$
> f(\omega) = \frac{\sigma^2}{2\pi}\frac{|\theta(e^{-i\omega})|^2}{|\phi(e^{-i\omega})|^2}
>     \qquad (\omega\in[-\pi,\pi]). \tag{17.4}
> $$
> 2. **Yule–Walker 方程与 Levinson–Durbin $O(p^2)$ 递推**：对因果 $\mathrm{AR}(p)$ 过程，$\alpha(k)=0$（$\forall\,k>p$），且系数 $\phi=(\phi_1,\dots,\phi_p)^\top$ 满足 Toeplitz 线性系 $\Gamma_p\phi=\gamma_p$ 与 $\sigma^2=\gamma(0)-\phi^\top\gamma_p$，其中 $(\Gamma_p)_{jk}\coloneqq\gamma(j-k)$、$\gamma_p\coloneqq(\gamma(1),\dots,\gamma(p))^\top$。一般地，对任意满足 $\Gamma_m\succ 0$ 的零均值实宽平稳过程，$m$ 阶最佳线性预测系数 $\phi^{(m)}=(\phi_{m,1},\dots,\phi_{m,m})^\top$ 与均方误差 $v_m$ 由初值 $v_0=\gamma(0)$ 经 $O(m^2)$ **Levinson–Durbin 递推**精确求得：
>
> $$
> \begin{aligned}
>       \phi_{m,m} &= \frac{1}{v_{m-1}}\!\left(\gamma(m)-\sum_{j=1}^{m-1}\phi_{m-1,j}\gamma(m-j)\right), \\
>       \phi_{m,j} &= \phi_{m-1,j}-\phi_{m,m}\phi_{m-1,m-j} \quad (1\le j<m), \\
>       v_m &= v_{m-1}\bigl(1-\phi_{m,m}^2\bigr).
>     \end{aligned} \tag{17.5}
> $$

**证明.** (1) 若 $\phi(z)\neq 0$ 于 $|z|\le 1$，由多项式零点有限性，存在 $\varepsilon>0$ 使 $\phi(z)\neq 0$ 于 $|z|<1+\varepsilon$，故 $\phi(z)^{-1}=\sum_{j=0}^\infty \xi_j z^j$ 在该圆盘全纯，由 Cauchy 系数估计（卷三第 7 章）知 $|\xi_j|=O((1+\varepsilon/2)^{-j})$ 绝对可和。线性滤波算子 $\phi(B)^{-1}$ 在 $L^2({\mathbb{P}})$ 上有界，左乘 $\phi(B)X_t=\theta(B)Z_t$ 即得 $X_t=\psi(B)Z_t$，其中 $\psi(z)=\theta(z)/\phi(z)$ 系数绝对可和。反之若 $X_t=\psi(B)Z_t$ 因果，则 $\phi(B)\psi(B)Z_t=\theta(B)Z_t$，利用 $\{Z_t\}$ 正交性对比系数得 $\phi(z)\psi(z)=\theta(z)$ 于 $|z|\le 1$；因 $\phi,\theta$ 无公根且 $|\psi(z)|\le\sum|\psi_j|<\infty$ 于 $|z|\le 1$，故 $\phi(z)$ 在 $|z|\le 1$ 上必无零点。可逆性由对称论证得证。谱密度 (17.4) 直接由线性滤波谱传递关系 $\gamma_X(h)=\sum_{j,k}\psi_j\psi_k\gamma_Z(h-j+k)=\int_{-\pi}^\pi e^{ih\omega}|\psi(e^{-i\omega})|^2\frac{\sigma^2}{2\pi}\,\mathrm{d}\omega$ 导出。

(2) 由正交投影条件，预测系数满足 $\Gamma_m\phi^{(m)}=\gamma_m$ 与 $v_m=\gamma(0)-(\phi^{(m)})^\top\gamma_m$。记反序置换矩阵 $J\in{\mathbb{R}}^{(m-1)\times(m-1)}$（$J_{j,m-j}=1$），因对称 Toeplitz 阵满足 $J\Gamma_{m-1}J=\Gamma_{m-1}$，将方程分块写作

$$
\begin{pmatrix} \Gamma_{m-1} & J\gamma_{m-1} \\ \gamma_{m-1}^\top J & \gamma(0) \end{pmatrix}
  \begin{pmatrix} a \\ \phi_{m,m} \end{pmatrix}
  = \begin{pmatrix} \gamma_{m-1} \\ \gamma(m) \end{pmatrix},
$$

其中 $a=(\phi_{m,1},\dots,\phi_{m,m-1})^\top$。上块乘以 $\Gamma_{m-1}^{-1}$ 并利用 $\Gamma_{m-1}^{-1}J\gamma_{m-1}=J\Gamma_{m-1}^{-1}\gamma_{m-1}=J\phi^{(m-1)}$，立得 $a=\phi^{(m-1)}-\phi_{m,m}J\phi^{(m-1)}$。代入下块方程并注意到 $\gamma(0)-(\phi^{(m-1)})^\top\gamma_{m-1}=v_{m-1}$，即解出 (17.5) 的 $\phi_{m,m}$ 表达式；再代入 $v_m=\gamma(0)-a^\top\gamma_{m-1}-\phi_{m,m}\gamma(m)=v_{m-1}-\phi_{m,m}(\gamma(m)-\gamma_{m-1}^\top J\phi^{(m-1)})=v_{m-1}(1-\phi_{m,m}^2)$。总计算量仅 $\sum_{k=1}^m O(k)=O(m^2)$（相较一般 $O(m^3)$ 稠密消元，见卷十第 2 章）。 $\blacksquare$

#### 例 17.5（非可逆翻转与 Blaschke 全通因子的不可识别性）

考察两个 $\mathrm{MA}(1)$ 过程：$X_t = Z_t + \theta Z_{t-1}$（$Z_t\sim\mathrm{WN}(0,\sigma^2)$，$|\theta|>1$）与 $\widetilde{X}_t = \widetilde{Z}_t + \theta^{-1}\widetilde{Z}_{t-1}$（$\widetilde{Z}_t\sim\mathrm{WN}(0,\sigma^2\theta^2)$）。直接验证两者的谱密度完全重合：

$$
f_{\widetilde{X}}(\omega)
  = \frac{\sigma^2\theta^2}{2\pi}\bigl|1+\theta^{-1}e^{-i\omega}\bigr|^2
  = \frac{\sigma^2}{2\pi}\bigl|\theta+e^{-i\omega}\bigr|^2
  = \frac{\sigma^2}{2\pi}\bigl|1+\theta e^{-i\omega}\bigr|^2
  = f_X(\omega).
$$

一般地，将 $\theta(z)$ 的任意单位圆内零点 $r$（$|r|<1$，非实根成共轭对翻转以保持实系数）替换为归一化全通 Blaschke 因子乘积 $-r\,\theta(z)B_r(z)$（其中 $B_r(z)\coloneqq\frac{1-\bar{r}z}{z-r}$ 满足 $|B_r(e^{-i\omega})|\equiv 1$，常数项保持为 $1$），将零点映射至单位圆外 $1/\bar{r}$ 并按 $|r|^{-2}$ 缩放白噪声方差，可保持全部二阶自协方差不变。因此高斯过程仅由二阶矩刻画时，必须施加因果可逆（最小相）约束，参数才唯一可识别。

从有限样本 $X_1,\dots,X_n$ 推断自相关结构与 ARMA 参数时，样本自协方差 $\widehat{\gamma}(k)\coloneqq\frac{1}{n}\sum_{t=1}^{n-|k|}(X_t-\bar{X})(X_{t+|k|}-\bar{X})$ 与样本自相关 $\widehat{\rho}(k)\coloneqq\widehat{\gamma}(k)/\widehat{\gamma}(0)$ 的渐近分布受限于时间相依性。

> [!IMPORTANT] 定理 17.6（样本自相关 Bartlett 公式与 ARMA 高斯 QMLE 渐近正态性）
> 设 $X_t=\mu+\sum_{j=-\infty}^\infty\psi_j Z_{t-j}$，$Z_t\stackrel{\text{i.i.d.}}{\sim}(0,\sigma^2)$。
>
> 1. **Bartlett 公式**：若 $\mathbb{E}[Z_t^4]<\infty$、$\sum_j|\psi_j|<\infty$ 且 $\sum_j |j|\psi_j^2<\infty$，则对任意固定滞后 $h\ge 1$，样本自相关向量 $\widehat{\rho}_h=(\widehat{\rho}(1),\dots,\widehat{\rho}(h))^\top$ 满足 $\sqrt{n}(\widehat{\rho}_h-\rho_h)\xrightarrow{d}\mathcal{N}(0,W)$，其中协方差矩阵元素与创新峰度无关，由 **Bartlett 公式**给出：
>
> $$
> W_{ij} = \sum_{k=1}^{\infty}\bigl(\rho(k+i)+\rho(k-i)-2\rho(i)\rho(k)\bigr)
>       \bigl(\rho(k+j)+\rho(k-j)-2\rho(j)\rho(k)\bigr). \tag{17.6}
> $$
>
>   特别地，对 i.i.d. 白噪声有 $W=I_h$（$\sqrt{n}\widehat{\rho}(k)\xrightarrow{d}\mathcal{N}(0,1)$ 渐近独立）；对 $\mathrm{MA}(q)$ 在 $i>q$ 时有 $W_{ii}=1+2\sum_{k=1}^q\rho(k)^2$。
> 2. **高斯准极大似然（QMLE）渐近正态性**：对零均值因果可逆 $\mathrm{ARMA}(p,q)$（真参数 $\beta_0=(\phi_1,\dots,\phi_p,\theta_1,\dots,\theta_q)^\top$，仅需 $\mathbb{E}[Z_t^2]=\sigma^2<\infty$），在可识别的因果可逆紧参数集上最大化高斯对数似然（真参数在其内部）
>
> $$
> \ell_n(\beta,\sigma^2) = -\frac{n}{2}\ln(2\pi) - \frac{1}{2}\ln\det\Gamma_n(\beta,\sigma^2) - \frac{1}{2}X_{1:n}^\top\Gamma_n(\beta,\sigma^2)^{-1}X_{1:n}
> $$
>
>   所得 QMLE $\widehat{\beta}_n$ 满足 $\sqrt{n}(\widehat{\beta}_n-\beta_0)\xrightarrow{d}\mathcal{N}(0,V(\beta_0))$，其渐近协方差矩阵为
>
> $$
> \begin{aligned}
>       V(\beta_0)
>       &= \sigma^2\Bigl(\mathbb{E}\bigl[\nabla_\beta Z_t(\beta_0)\nabla_\beta Z_t(\beta_0)^\top\bigr]\Bigr)^{-1} \\
>       &= \left[\frac{1}{4\pi}\int_{-\pi}^{\pi}\nabla_\beta\ln f_\beta(\omega)\,\nabla_\beta\ln f_\beta(\omega)^\top\Big|_{\beta_0}\,\mathrm{d}\omega\right]^{-1}.
>     \end{aligned} \tag{17.7}
> $$

**证明要点.** (1) 先作有限截断 $X_t^{(m)}=\sum_{|j|\le m}\psi_j Z_{t-j}$，已知均值时，滞后不超过 $h$ 的乘积向量构成 $(2m+h)$-相依平稳列，用样本均值代替真均值只引入 $O_p(n^{-1})$ 的误差，由 $m$-相依中心极限定理导出 $\sqrt{n}(\widehat{\gamma}^{(m)}-\gamma^{(m)})$ 的渐近正态性（其中含有与创新四阶累积量成正比的项）。对商 $\widehat{\rho}(i)=\widehat{\gamma}(i)/\widehat{\gamma}(0)$ 应用 Delta 方法后，$\kappa_4$ 项在比值求导中精确抵消；再结合 $\sum|\psi_j|<\infty$ 在 $L^2$ 中令 $m\to\infty$，即得 (17.6)。

(2) 记因果可逆滤波反演残差 $Z_t(\beta)\coloneqq\theta_\beta(B)^{-1}\phi_\beta(B)X_t$。在 $\beta_0$ 邻域内，因滤波系数及其前两阶导数指数衰减，略去与 $\beta$ 无关的项后，$-\sigma^2\ell_n$ 与 $\frac{1}{2}\sum_{t=1}^n Z_t(\beta)^2$ 及其关于 $\beta$ 的前两阶导数均只相差 $O_p(1)$ 的边界项。由于 $\nabla_\beta Z_t(\beta_0)\in\mathcal{F}_{t-1}$ 与零均值独立创新 $Z_t=Z_t(\beta_0)$ 正交，得分向量 $\frac{1}{\sqrt{n}}\sum_{t=1}^n Z_t\nabla_\beta Z_t(\beta_0)$ 构成平方可积鞅差阵列（第 2 章），由鞅中心极限定理收敛于 $\mathcal{N}\bigl(0,\sigma^2 J(\beta_0)\bigr)$，其中 $J(\beta_0)\coloneqq\mathbb{E}[\nabla_\beta Z_t(\beta_0)\nabla_\beta Z_t(\beta_0)^\top]$。结合 Taylor 展开与遍历定理得上述缩放后目标的 Hessian 除以 $n$ 的极限为 $J(\beta_0)$，导出 (17.7) 首式；再由 Parseval 恒等式（卷三第 9 章）将时域内积转为频域积分 $\frac{1}{4\pi}\int_{-\pi}^\pi\nabla_\beta\ln f_\beta\nabla_\beta\ln f_\beta^\top\,\mathrm{d}\omega$（因子 $\frac{1}{4\pi}$ 源自实谱密度对数展开中正负频项各贡献 $\frac{1}{2}$）。 $\blacksquare$

## 17.2 频域谱分析、Szegő–Kolmogorov 公式与 GARCH 波动模型

给定零均值宽平稳样本 $X_1,\dots,X_n$（均值未知时先中心化），定义**离散 Fourier 变换**（DFT）$J_n(\omega)\coloneqq\frac{1}{\sqrt{2\pi n}}\sum_{t=1}^n X_t e^{-it\omega}$ 与**周期图**（periodogram）

$$
I_n(\omega) \coloneqq |J_n(\omega)|^2
  = \frac{1}{2\pi n}\left|\sum_{t=1}^{n} X_t e^{-it\omega}\right|^2
  = \frac{1}{2\pi}\sum_{|h|<n}\widehat{\gamma}_n(h)e^{-ih\omega}, \tag{17.8}
$$

通常在 Fourier 频率网格 $\omega_k\coloneqq 2\pi k/n$ 上借助 FFT 以 $O(n\ln n)$ 计算。为消除周期图的高方差，引入带窗宽 $M_n$ 的**滞后窗谱估计**（lag-window estimator）：

$$
\widehat{f}_n(\omega) \coloneqq \frac{1}{2\pi}\sum_{|h|\le M_n} w\!\left(\frac{h}{M_n}\right)\widehat{\gamma}_n(h)e^{-ih\omega}
  = \int_{-\pi}^{\pi} W_n(\omega-\lambda)I_n(\lambda)\,\mathrm{d}\lambda, \tag{17.9}
$$

其中 $w:[-1,1]\to{\mathbb{R}}$ 为连续偶窗函数且 $w(0)=1$（如 Bartlett 窗 $w(u)=(1-|u|)_+$ 对应非负 Fejér 核，Parzen 窗具更低旁瓣泄漏），频域核 $W_n(\lambda)\coloneqq\frac{1}{2\pi}\sum_{|h|\le M_n}w(h/M_n)e^{-ih\lambda}$。实践中还广泛采用**Welch 分段重叠平均法**（将样本切分为 $K$ 段长度为 $L$ 的加窗子段求周期图均值）与 **Thomson 多窗谱估计**（以一组正交离散扁长椭球序列 DPSS 加权求平均周期图，在给定带宽下最小化谱泄漏）。

> [!IMPORTANT] 定理 17.7（周期图不一致性、窗谱一致性与 Whittle 频域拟极大似然）
> 设线性过程 $X_t=\sum_{j=-\infty}^\infty\psi_j Z_{t-j}$ 满足 $\sum_{j=-\infty}^\infty |j|^{1/2}|\psi_j|<\infty$，$Z_t\stackrel{\text{i.i.d.}}{\sim}(0,\sigma^2)$（$\mathbb{E}[Z_t^4]<\infty$）且谱密度 $f(\omega)>0$。
>
> 1. **周期图渐近无偏但不一致**：对任意固定有限个不同频率 $0<\omega_1<\cdots<\omega_m<\pi$，有 $\mathbb{E}[I_n(\omega_r)]\to f(\omega_r)$，且向量 $\bigl(I_n(\omega_1),\dots,I_n(\omega_m)\bigr)$ 渐近相互独立，各分量满足
>
> $$
> I_n(\omega_r) \xrightarrow{\;d\;} f(\omega_r)\cdot\mathrm{Exp}(1),
>     \qquad
>     \lim_{n\to\infty}\operatorname{Var}\bigl(I_n(\omega_r)\bigr) = f(\omega_r)^2 > 0 \tag{17.10}
> $$
>
>   （用已知零均值时，在端点 $\omega\in\{0,\pi\}$ 处极限为 $f(\omega)\chi_1^2$，方差趋于 $2f(\omega)^2$。若先减去样本均值，则 $I_n(0)=0$）。故 $I_n(\omega)$ 并非 $f(\omega)$ 的一致估计量。
> 2. **滞后窗谱估计的均方一致性**：若 $f\in C^2({\mathbb{T}})$，且窗宽满足 $M_n\to\infty$、$M_n/n\to 0$，则对 $\omega\in(0,\pi)$ 成立 $\mathrm{Bias}(\widehat{f}_n(\omega))\to 0$ 与
>
> $$
> \operatorname{Var}\bigl(\widehat{f}_n(\omega)\bigr)
>     \sim \frac{M_n}{n}\, f(\omega)^2 \int_{-1}^{1} w(u)^2\,\mathrm{d} u
>     \xrightarrow{n\to\infty} 0, \tag{17.11}
> $$
>
>   因而 $\widehat{f}_n(\omega)\xrightarrow{L^2} f(\omega)$（对 Bartlett 窗 $\int_{-1}^1(1-|u|)^2\,\mathrm{d} u=\frac{2}{3}$，最优窗宽 $M_n\asymp n^{1/3}$ 达均方误差 $O(n^{-2/3})$；对二阶光滑窗如 Parzen 窗，$M_n\asymp n^{1/5}$ 达 $O(n^{-4/5})$）。
> 3. **Whittle 频域拟极大似然**：对参数谱族 $\{f_\theta(\omega)\}$，最小化 **Whittle 负对数拟似然**
>
> $$
> \mathcal{L}_W(\theta)
>     \coloneqq \frac{1}{2n}\sum_{k=1}^{n-1}\left[\ln f_\theta(\omega_k) + \frac{I_n(\omega_k)}{f_\theta(\omega_k)}\right] \tag{17.12}
> $$
>
>   所得估计 $\widehat{\theta}_W$ 在正则条件下与精确高斯 MLE 渐近等价（对因果可逆 ARMA 的动态参数，渐近协方差见 (17.7)），且每次求值仅需 $O(n\ln n)$ 浮点运算。

**证明.** (1) 将 $J_X(\omega)$ 沿线性滤波器展开为 $J_X(\omega)=\psi(e^{-i\omega})J_Z(\omega)+R_n(\omega)$，其中边界溢项 $R_n(\omega)=\frac{1}{\sqrt{2\pi n}}\sum_{j\in{\mathbb{Z}}}\psi_j e^{-ij\omega}\bigl(\sum_{t=1-j}^{n-j}Z_t e^{-it\omega}-\sum_{t=1}^n Z_t e^{-it\omega}\bigr)$。由 $Z_t$ 正交性，每项方差界以 $\frac{\sigma^2}{\pi n}\min(|j|,n)$，利用 Minkowski 不等式与 $\sum|j|^{1/2}|\psi_j|<\infty$ 得 $\mathbb{E}[|R_n(\omega)|^2]^{1/2}\le \frac{\sigma}{\sqrt{\pi}}\sum_j|\psi_j|\min(|j|/n,1)^{1/2}\to 0$。对白噪声，分解 $J_Z(\omega)=A_n(\omega)-iB_n(\omega)$（实部余弦和、虚部正弦和）。因 $\omega\in(0,\pi)$ 时 $\sum_{t=1}^n\cos^2(t\omega)=\frac{n}{2}+O(1)$、$\sum_{t=1}^n\sin^2(t\omega)=\frac{n}{2}+O(1)$、$\sum_{t=1}^n\cos(t\omega)\sin(t\omega)=O(1)$，由 Lindeberg 中心极限定理知 $(A_n(\omega),B_n(\omega))\xrightarrow{d}\mathcal{N}\bigl(0,\frac{\sigma^2}{4\pi}I_2\bigr)$，不同频率间内积亦为 $O(1)$ 故渐近正交独立。从而 $I_{n,Z}(\omega)=A_n^2+B_n^2\xrightarrow{d}\frac{\sigma^2}{2\pi}\mathrm{Exp}(1)$，由 Slutsky 定理即得 $I_n(\omega)=|\psi(e^{-i\omega})|^2 I_{n,Z}(\omega)+o_p(1)\xrightarrow{d}f(\omega)\mathrm{Exp}(1)$。

(2) 将 (17.9) 离散化为频域加权和 $\widehat{f}_n(\omega)\approx\frac{2\pi}{n}\sum_k W_n(\omega-\omega_k)I_n(\omega_k)$。利用相邻 Fourier 频率周期图的渐近独立性与 $\operatorname{Var}(I_n(\omega_k))\sim f(\omega_k)^2$，当 $W_n$ 集中于 $\omega$ 邻域 $O(M_n^{-1})$ 内时有

$$
\operatorname{Var}\bigl(\widehat{f}_n(\omega)\bigr)
  \sim \frac{2\pi}{n} f(\omega)^2 \int_{-\pi}^{\pi} W_n(\lambda)^2\,\mathrm{d}\lambda.
$$

由 Parseval 恒等式，$\int_{-\pi}^\pi W_n(\lambda)^2\,\mathrm{d}\lambda=\frac{1}{2\pi}\sum_{|h|\le M_n}w(h/M_n)^2\sim\frac{M_n}{2\pi}\int_{-1}^1 w(u)^2\,\mathrm{d} u$，代入即得 (17.11)。而期望 $\mathbb{E}[\widehat{f}_n(\omega)]\to\int W_n(\omega-\lambda)f(\lambda)\,\mathrm{d}\lambda\to f(\omega)$ 源于 $w(0)=1$ 与 $M_n\to\infty$。

(3) 由 Szegő Toeplitz 矩阵谱分布定理，Toeplitz 协方差矩阵 $\Gamma_n(\theta)$ 经酉 DFT 矩阵近似对角化为 $\operatorname{diag}(2\pi f_\theta(\omega_k))$，故 $\frac{1}{n}\ln\det\Gamma_n(\theta)\approx\frac{1}{n}\sum\ln(2\pi f_\theta(\omega_k))$ 且 $\frac{1}{n}X_{1:n}^\top\Gamma_n(\theta)^{-1}X_{1:n}\approx\frac{1}{n}\sum I_n(\omega_k)/f_\theta(\omega_k)$，忽略常数项即得 (17.12)，其得分与 Hessian 极限与精确高斯似然重合。 $\blacksquare$

> [!WARNING] 周期图不一致性陷阱：加长样本并不会抚平原始谱图
> 实践中极易误以为收集更长时间序列 $n$ 即可让原始周期图 $I_n(\omega)$ 变得平滑。由定理 17.7(1) 可知，增大 $n$ 仅仅加密了 Fourier 频率网格 $\omega_k=2\pi k/n$，却未使内点频率处的相对波动趋于零（标准差趋于真谱高度 $f(\omega)$），结果原始周期图随 $n$ 增大反而呈现更密集的锯齿状剧烈抖动，且易将纯白噪声的 $\mathrm{Exp}(1)$ 随机极值误判为显著周期峰值。唯有通过滞后窗平滑、Welch 分段平均或 Thomson 多窗平均以有限带宽偏差换取方差下降，才能获得一致的谱密度估计。

Wold 分解中的一步预测误差方差 $\sigma^2$ 可直接由谱密度的对数几何平均精确测定，它将时域预测误差与复分析 Hardy 空间结构联系起来。

> [!IMPORTANT] 定理 17.8（Szegő–Kolmogorov 一步预测误差公式）
> 设 $\{X_t\}_{t\in{\mathbb{Z}}}$ 为零均值实宽平稳过程，谱测度在 ${\mathbb{T}}$ 上作 Lebesgue 分解 $\mathrm{d} F(\omega)=f(\omega)\,\mathrm{d}\omega+\mathrm{d} F_s(\omega)$（$F_s$ 关于 Lebesgue 测度奇异）。则一步最优线性预测均方误差 $\sigma^2\coloneqq\mathbb{E}\bigl[(X_t-\operatorname{Proj}_{\mathcal{H}_{t-1}}X_t)^2\bigr]$ 精确满足
>
> $$
> \sigma^2 = 2\pi\exp\!\left(\frac{1}{2\pi}\int_{-\pi}^{\pi}\ln f(\omega)\,\mathrm{d}\omega\right)
>   = \exp\!\left(\frac{1}{2\pi}\int_{-\pi}^{\pi}\ln\bigl(2\pi f(\omega)\bigr)\,\mathrm{d}\omega\right) \tag{17.13}
> $$
>
> （当 $\int_{-\pi}^\pi\ln f(\omega)\,\mathrm{d}\omega=-\infty$ 时右端规定为 $0$）。因而 $\{X_t\}$ 非确定性（$\sigma^2>0$）当且仅当 **Szegő 条件** $\int_{-\pi}^\pi\ln f(\omega)\,\mathrm{d}\omega>-\infty$ 成立；谱测度奇异部分 $F_s$ 对一步预测方差贡献为零，对应 Wold 分解中的确定性部分 $V_t$。

**证明要点.** 由 Herglotz 谱等距 $X_t\mapsto e^{it\omega}$ 将 $\mathcal{H}_{t-1}$ 映为 $L^2({\mathbb{T}},F)$ 中由 $\{e^{is\omega}:s\le t-1\}$ 张成的闭子空间，故

$$
\sigma^2 = \inf_{Q}\int_{(-\pi,\pi]} \bigl|Q(e^{-i\omega})\bigr|^2\,\mathrm{d} F(\omega),
$$

下确界遍及所有满足 $Q(0)=1$ 的解析多项式 $Q(z)=1-\sum_{k=1}^m a_k z^k$。

**下界**：略去非负奇异项 $\mathrm{d} F_s$，对 $\frac{1}{2\pi}\int_{-\pi}^\pi\exp\bigl(\ln(|Q(e^{-i\omega})|^2 f(\omega))\bigr)\,\mathrm{d}\omega$ 应用 Jensen 不等式得

$$
\int_{-\pi}^{\pi}|Q(e^{-i\omega})|^2 f(\omega)\,\mathrm{d}\omega
  \ge 2\pi\exp\!\left(\frac{1}{2\pi}\int_{-\pi}^{\pi}\ln|Q(e^{-i\omega})|^2\,\mathrm{d}\omega
      + \frac{1}{2\pi}\int_{-\pi}^{\pi}\ln f(\omega)\,\mathrm{d}\omega\right).
$$

由复分析 Jensen 公式（卷三第 7 章），若 $Q$ 在单位圆盘内的零点为 $r_1,\dots,r_d$，则 $\frac{1}{2\pi}\int_{-\pi}^\pi\ln|Q(e^{-i\omega})|^2\,\mathrm{d}\omega = 2\ln|Q(0)| - 2\sum_{j=1}^d\ln|r_j| \ge 0$，立即导出 $\sigma^2\ge 2\pi\exp\bigl(\frac{1}{2\pi}\int_{-\pi}^\pi\ln f(\omega)\,\mathrm{d}\omega\bigr)$。

**上界与达等**：若 $\ln f\in L^1({\mathbb{T}})$，在单位圆盘 $\mathbb{D}$ 上构造外函数 $h(z)\coloneqq\exp\bigl(\frac{1}{4\pi}\int_{-\pi}^\pi\frac{e^{i\lambda}+z}{e^{i\lambda}-z}\ln f(\lambda)\,\mathrm{d}\lambda\bigr)\in H^2(\mathbb{D})$，其径向边值满足 $|h(e^{i\omega})|^2=f(\omega)$ a.e. 且 $|h(0)|^2=\exp\bigl(\frac{1}{2\pi}\int_{-\pi}^\pi\ln f(\lambda)\,\mathrm{d}\lambda\bigr)$。因 $h$ 为外函数，$h(0)/h(z)$ 可在加权 Hardy 空间中被归一化多项式 $Q_m(z)$（$Q_m(0)=1$）逼近，且同时可对任意 $\varepsilon>0$ 构造支集逼近奇异测度零集的外因子使 $\int|Q_m|^2\,\mathrm{d} F_s\to 0$，从而 $\int|Q_m|^2\,\mathrm{d} F\to 2\pi|h(0)|^2$，双侧夹逼证毕（若 $\int\ln f=-\infty$，对 $f_\delta\coloneqq f+\delta$ 应用上式再令 $\delta\downarrow 0$ 即得 $\sigma^2=0$）。 $\blacksquare$

以独立同分布创新驱动的因果可逆 ARMA 模型虽能精细刻画条件均值与谱密度，却默认条件方差恒定。金融收益序列常呈现“收益率自身几乎无自相关、而收益平方存在强烈持续性且无条件分布具重尾”的非线性特征，这由条件异方差模型刻画。

> [!NOTE] 定义 17.9（$\mathrm{ARCH}(q)$ 与 $\mathrm{GARCH}(p,q)$ 条件异方差过程）
> 设 $\{\eta_t\}_{t\in{\mathbb{Z}}}$ 为独立同分布零均值单位方差噪声（$\mathbb{E}[\eta_t]=0$、$\mathbb{E}[\eta_t^2]=1$），参数满足 $\omega>0$、$\alpha_i\ge 0$、$\beta_j\ge 0$。满足
>
> $$
> X_t = \sigma_t\eta_t, \qquad
>   \sigma_t^2 = \omega + \sum_{i=1}^{q}\alpha_i X_{t-i}^2 + \sum_{j=1}^{p}\beta_j \sigma_{t-j}^2 \tag{17.14}
> $$
>
> 的非预期过程 $\{X_t\}$ 称为 **$\mathrm{GARCH}(p,q)$ 过程**（当 $p=0$ 时为 $\mathrm{ARCH}(q)$）。关于滤子 $\mathcal{F}_{t-1}\coloneqq\sigma(\eta_s:s\le t-1)$，有 $\mathbb{E}[X_t\mid\mathcal{F}_{t-1}]=0$ 与 $\operatorname{Var}(X_t\mid\mathcal{F}_{t-1})=\sigma_t^2$。

在二阶矩有限时，由于 $\{X_t\}$ 是鞅差列，任何非零滞后均有 $\operatorname{Cov}(X_t,X_{t-h})=0$（白噪声二阶谱），但随机波动率 $\sigma_t^2$ 对过去极端冲击 $X_{t-i}^2$ 的正反馈可生成显著的**波动率聚集**（volatility clustering）与幂律重尾。其严平稳性与宽平稳性的精确分离是随机矩阵乘积遍历论的典范。

> [!IMPORTANT] 定理 17.10（$\mathrm{GARCH}(p,q)$ 平稳性（Bougerol 判准）与 Kesten 幂律重尾）
> 对 $p,q\ge 1$，将 (17.14) 写为 $d\coloneqq p+q-1$ 维非负随机仿射递推 $Y_t = A_t Y_{t-1} + B_t$（当 $p=0$ 即 $\mathrm{ARCH}(q)$ 时取 $d=q$ 维向量 $(X_t^2,\dots,X_{t-q+1}^2)^\top$，对应 $B_t=(\omega\eta_t^2,0,\dots,0)^\top$），其中 $p=q=1$ 时退化为标量递推 $\sigma_{t+1}^2 = a_t\sigma_t^2 + \omega$（$a_t\coloneqq\alpha_1\eta_t^2+\beta_1$），一般情形 $Y_t=(\sigma_{t+1}^2,\dots,\sigma_{t-p+2}^2, X_t^2,\dots,X_{t-q+2}^2)^\top$，$A_t$ 为仅含 $\eta_t^2$ 的 i.i.d. 非负随机矩阵，$B_t=(\omega,0,\dots,0)^\top$。定义**顶 Lyapunov 指数**（top Lyapunov exponent）：
>
> $$
> \gamma_L \coloneqq \inf_{n\ge 1}\frac{1}{n}\mathbb{E}\bigl[\ln\|A_n A_{n-1}\cdots A_1\|\bigr]
>   = \lim_{n\to\infty}\frac{1}{n}\ln\|A_n\cdots A_1\| \quad \text{a.s.}
> $$
>
>
> 1. **宽平稳充要条件**：存在有限二阶矩平稳解当且仅当 $\sum_{i=1}^q\alpha_i + \sum_{j=1}^p\beta_j < 1$，此时无条件方差为 $\mathbb{E}[X_t^2]=\mathbb{E}[\sigma_t^2]=\frac{\omega}{1-\sum\alpha_i-\sum\beta_j}$。
> 2. **Bougerol 严平稳充要条件**：存在唯一的非预期严平稳遍历解当且仅当 $\gamma_L < 0$，该解由几乎必然收敛级数 $Y_t = B_t + \sum_{k=1}^\infty A_t\cdots A_{t-k+1} B_{t-k}$ 给出。对 $\mathrm{GARCH}(1,1)$，条件简化为
>
> $$
> \gamma_L = \mathbb{E}\bigl[\ln(\alpha_1\eta_0^2 + \beta_1)\bigr] < 0, \tag{17.15}
> $$
>
>   一般弱于宽平稳条件 $\alpha_1+\beta_1 < 1$。
> 3. **Kesten 幂律重尾**：对 $\mathrm{GARCH}(1,1)$，若 $\gamma_L < 0$、$\eta_0^2$ 在 $(0,\infty)$ 具连续正密度，且存在唯一 $\kappa_0>0$ 满足 $\mathbb{E}[(\alpha_1\eta_0^2+\beta_1)^{\kappa_0}]=1$ 与 $\mathbb{E}[a_0^{\kappa_0}\ln^+ a_0]<\infty$，则存在 $c_0>0$ 使严平稳解呈 Pareto 幂律尾：
>
> $$
> {\mathbb{P}}(\sigma_t^2 > x) \sim c_0\,x^{-\kappa_0}, \qquad
>     {\mathbb{P}}(|X_t| > x) \sim c_0\,\mathbb{E}\bigl[|\eta_0|^{2\kappa_0}\bigr]\,x^{-2\kappa_0}
>     \quad (x\to\infty). \tag{17.16}
> $$

**证明（含一般情形要点）.** (1) 设存在有限二阶矩平稳解，由独立性与 $\mathbb{E}[\eta_t^2]=1$ 对 (17.14) 两边取期望得 $\mathbb{E}[\sigma_t^2]=\omega + \bigl(\sum\alpha_i+\sum\beta_j\bigr)\mathbb{E}[\sigma_t^2]$，由 $\omega>0$ 必有 $\sum\alpha_i+\sum\beta_j<1$ 及所述方差公式。反之若该和小于 $1$，因 $A_t$ 非负且 $\mathbb{E}[A_t]$ 的谱半径 $\rho(\mathbb{E}[A_t])<1$（其各行和至多为 $1$，首行和严格小于 $1$，由移位结构知足够高次幂的各行和均严格小于 $1$），$\sum_{k=1}^\infty \mathbb{E}[A_t\cdots A_{t-k+1}B_{t-k}] = \sum_{k=1}^\infty (\mathbb{E}[A_0])^k \mathbb{E}[B_0] < \infty$，级数在 $L^1$ 与 a.s. 收敛。

(2) 对 $\mathrm{GARCH}(1,1)$，递推展开为 $\sigma_t^2 = \omega\bigl(1 + \sum_{k=1}^\infty \prod_{j=1}^k a_{t-j}\bigr)$。若 $\gamma_L=\mathbb{E}[\ln a_0]<0$，由强大数律 $\frac{1}{k}\sum_{j=1}^k\ln a_{t-j}\to\gamma_L<0$ a.s.，按 Cauchy 根值审敛法该正项级数几乎必然绝对收敛，定义唯一的非预期严平稳遍历解。反之若 $\gamma_L\ge 0$，则随机游走 $S_k=\sum_{j=1}^k\ln a_{t-j}$ 满足 $\limsup_{k\to\infty}S_k\ge 0$ a.s.（当 $\gamma_L>0$ 由大数律推 $S_k\to+\infty$；当 $\gamma_L=0$ 且 $a_0$ 非常数时由 Chung–Fuchs 常返性推 $\limsup S_k=+\infty$），故通项 $\prod_{j=1}^k a_{t-j}=e^{S_k}$ 不趋于 $0$，不存在有限严平稳解。一般 $\mathrm{GARCH}(p,q)$ 中，Kingman 次可加遍历定理（第 1 章）保证 $\gamma_L$ 几乎必然存在，非负随机矩阵乘积的缩并性质将标量根值法推广为 Bougerol 充要判准。

(3) 对 Kesten 标量随机不动点方程 $R\stackrel{d}{=} a_0 R + \omega$，令 $g(t)\coloneqq e^{\kappa_0 t}{\mathbb{P}}(R>e^t)$，沿对数乘性随机游走 $\ln a_0$ 的倾斜测度 $\mathrm{d}\mathbb{Q}=a_0^{\kappa_0}\,\mathrm{d}{\mathbb{P}}$（此时漂移 $\mathbb{E}_{\mathbb{Q}}[\ln a_0]=\mathbb{E}[a_0^{\kappa_0}\ln a_0]>0$）改写为更新方程，由关键更新定理导出 $g(t)\to c_0>0$，即 ${\mathbb{P}}(\sigma_t^2>x)\sim c_0 x^{-\kappa_0}$；再结合独立性 ${\mathbb{P}}(|X_t|>x)=\mathbb{E}[{\mathbb{P}}(\sigma_t^2>x^2/\eta_0^2\mid\eta_0)]$ 与 Breiman 引理即得 (17.16)。 $\blacksquare$

#### 例 17.11（高斯 $\mathrm{GARCH}(1,1)$ 的显式无条件峰度与厚尾现象）

设 $\eta_t\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,1)$（故 $\mathbb{E}[\eta_t^4]=3$）。设 $\alpha_1>0$ 且满足严平稳条件。由定理 17.10(3)，四阶矩 $\mathbb{E}[X_t^4]<\infty$ 当且仅当 $\kappa_0>2$，即 $\mathbb{E}[(\alpha_1\eta_0^2+\beta_1)^2] = 3\alpha_1^2 + 2\alpha_1\beta_1 + \beta_1^2 < 1$。在此条件下对 $\sigma_t^4=(\omega+a_{t-1}\sigma_{t-1}^2)^2$ 取期望解出 $\mathbb{E}[\sigma_t^4]$，结合 $\mathbb{E}[X_t^4]=3\mathbb{E}[\sigma_t^4]$ 与 $\mathbb{E}[X_t^2]=\frac{\omega}{1-\alpha_1-\beta_1}$ 得精确无条件峰度：

$$
\kappa_X \coloneqq \frac{\mathbb{E}[X_t^4]}{(\mathbb{E}[X_t^2])^2}
  = 3 + \frac{6\alpha_1^2}{1 - 3\alpha_1^2 - 2\alpha_1\beta_1 - \beta_1^2} > 3 \quad (\alpha_1>0).
$$

例如取 $\alpha_1=0.18,\ \beta_1=0.72$，虽有 $\alpha_1+\beta_1=0.90<1$ 且 $3\alpha_1^2+2\alpha_1\beta_1+\beta_1^2=0.8748<1$，但即使驱动噪声为标准正态，无条件峰度仍高达 $\kappa_X\approx 4.553$，显著超越正态峰度 $3$。

## 17.3 状态空间滤波、单位根协整与长记忆过程

许多含隐变量、时变参数、多变量观测与缺测数据的序列可通过**线性高斯状态空间模型**（linear Gaussian state-space model）统一表示：

$$
x_t = F x_{t-1} + w_t, \qquad y_t = H x_t + v_t \qquad (t = 1,\dots,n), \tag{17.17}
$$

其中隐状态 $x_t\in{\mathbb{R}}^d$，观测 $y_t\in{\mathbb{R}}^m$，初始状态 $x_0\sim\mathcal{N}(\mu_0,\Sigma_0)$，过程噪声 $w_t\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,Q)$ 与观测噪声 $v_t\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,R)$（$R\succeq 0$ 且创新协方差 $S_t\succ 0$）彼此独立且独立于 $x_0$。记观测滤子 $\mathcal{Y}_s\coloneqq\sigma(y_1,\dots,y_s)$，条件均值与误差协方差记为 $\widehat{x}_{t|s}\coloneqq\mathbb{E}[x_t\mid\mathcal{Y}_s]$ 与 $P_{t|s}\coloneqq\operatorname{Cov}(x_t-\widehat{x}_{t|s}\mid\mathcal{Y}_s)$。

> [!IMPORTANT] 定理 17.12（离散 Kalman 滤波、RTS 平滑、创新分解与 EM 估计）
> 对线性高斯状态空间模型 (17.17)，初值 $\widehat{x}_{0|0}=\mu_0$、$P_{0|0}=\Sigma_0$。
>
> 1. **前向 Kalman 滤波**（$t=1,\dots,n$）：后验保持精确高斯 $x_t\mid\mathcal{Y}_t\sim\mathcal{N}(\widehat{x}_{t|t},P_{t|t})$，按预测–更新递推：
>
> $$
> \begin{aligned}
>       \widehat{x}_{t|t-1} &= F\widehat{x}_{t-1|t-1}, &
>       P_{t|t-1} &= F P_{t-1|t-1} F^\top + Q, \\
>       \nu_t &= y_t - H\widehat{x}_{t|t-1}, &
>       S_t &= H P_{t|t-1} H^\top + R, \\
>       K_t &= P_{t|t-1} H^\top S_t^{-1}, &
>       \widehat{x}_{t|t} &= \widehat{x}_{t|t-1} + K_t\nu_t, \\
>       P_{t|t} &= (I - K_t H) P_{t|t-1}(I - K_t H)^\top + K_t R K_t^\top.
>     \end{aligned} \tag{17.18}
> $$
>
>   若时刻 $t$ 的观测因预定采样安排而缺测，令 $K_t=0$（即 $\widehat{x}_{t|t}=\widehat{x}_{t|t-1}$、$P_{t|t}=P_{t|t-1}$）。在此后观测完整的情形下，当 $R\succ 0$、$(F,H)$ 可检测且 $(F,Q^{1/2})$ 可镇定时，$P_{t|t-1}$ 收敛于**离散代数 Riccati 方程（DARE）**的唯一半正定稳定解：
>
> $$
> P_\infty = F P_\infty F^\top + Q - F P_\infty H^\top(H P_\infty H^\top + R)^{-1} H P_\infty F^\top.
> $$
> 2. **后向 Rauch–Tung–Striebel（RTS）平滑**（$t=n-1,\dots,0$）：全观测后验 $x_t\mid\mathcal{Y}_n\sim\mathcal{N}(\widehat{x}_{t|n},P_{t|n})$ 与滞后一阶交叉协方差 $P_{t,t-1|n}\coloneqq\operatorname{Cov}(x_t,x_{t-1}\mid\mathcal{Y}_n)$ 由增益 $G_t\coloneqq P_{t|t} F^\top P_{t+1|t}^{-1}$ 逆向递推（若预测协方差奇异，则用 Moore–Penrose 伪逆）：
>
> $$
> \begin{aligned}
>       \widehat{x}_{t|n} &= \widehat{x}_{t|t} + G_t\bigl(\widehat{x}_{t+1|n} - \widehat{x}_{t+1|t}\bigr), \\
>       P_{t|n} &= P_{t|t} + G_t\bigl(P_{t+1|n} - P_{t+1|t}\bigr)G_t^\top, \\
>       P_{t,t-1|n} &= P_{t|n} G_{t-1}^\top \qquad (t = n,\dots,1).
>     \end{aligned} \tag{17.19}
> $$
> 3. **创新似然分解与 EM 估计**：预测残差（**创新**）$\nu_t$ 彼此独立且 $\nu_t\sim\mathcal{N}(0,S_t)$，使观测对数似然精确分解为
>
> $$
> \ell(\Theta) = -\frac{1}{2}\sum_{t=1}^{n}\bigl(m\ln(2\pi) + \ln\det S_t + \nu_t^\top S_t^{-1}\nu_t\bigr). \tag{17.20}
> $$
>
>   以下假设观测完整，$S_{00},S_{11}$ 可逆，$Q,R$ 在更新前后均正定。对未知参数 $\Theta=(F,H,Q,R)$，EM 算法在 E 步由 (17.18)–(17.19) 计算充分统计量 $S_{11}\coloneqq\sum_{t=1}^n(P_{t|n}+\widehat{x}_{t|n}\widehat{x}_{t|n}^\top)$、$S_{00}\coloneqq\sum_{t=1}^n(P_{t-1|n}+\widehat{x}_{t-1|n}\widehat{x}_{t-1|n}^\top)$ 与 $S_{10}\coloneqq\sum_{t=1}^n(P_{t,t-1|n}+\widehat{x}_{t|n}\widehat{x}_{t-1|n}^\top)$；M 步具闭式更新 $F^{\mathrm{new}}=S_{10}S_{00}^{-1}$、$Q^{\mathrm{new}}=\frac{1}{n}(S_{11}-F^{\mathrm{new}}S_{10}^\top)$、$H^{\mathrm{new}}=\bigl(\sum_{t=1}^n y_t\widehat{x}_{t|n}^\top\bigr)S_{11}^{-1}$、$R^{\mathrm{new}}=\frac{1}{n}\sum_{t=1}^n\bigl[(y_t-H^{\mathrm{new}}\widehat{x}_{t|n})(\cdot)^\top+H^{\mathrm{new}}P_{t|n}(H^{\mathrm{new}})^\top\bigr]$，每步单调不降 $\ell(\Theta)$。

**证明.** (1) 对 $t$ 归纳。给定 $\mathcal{Y}_{t-1}$，$(x_t,y_t)$ 联合高斯，均值 $(\widehat{x}_{t|t-1}, H\widehat{x}_{t|t-1})$，块协方差 $\bigl(\begin{smallmatrix}P_{t|t-1} & P_{t|t-1}H^\top \\ H P_{t|t-1} & S_t\end{smallmatrix}\bigr)$。应用多元正态条件分布公式（Schur 补）即得 $\widehat{x}_{t|t}=\widehat{x}_{t|t-1}+K_t\nu_t$ 与 $P_{t|t}=(I-K_t H)P_{t|t-1}$；代入 $K_t S_t = P_{t|t-1}H^\top$ 易验 Joseph 对称半正定形式 $(I-K_t H)P_{t|t-1}(I-K_t H)^\top + K_t R K_t^\top = P_{t|t-1}-K_t H P_{t|t-1}$。

(2) 由状态空间 Markov 性，$p(x_t\mid x_{t+1},\mathcal{Y}_n)=p(x_t\mid x_{t+1},\mathcal{Y}_t)$。在给定 $\mathcal{Y}_t$ 下 $(x_t,x_{t+1})$ 联合高斯，互协方差 $\operatorname{Cov}(x_t,x_{t+1}\mid\mathcal{Y}_t)=P_{t|t}F^\top$，故条件均值 $\mathbb{E}[x_t\mid x_{t+1},\mathcal{Y}_n]=\widehat{x}_{t|t}+G_t(x_{t+1}-\widehat{x}_{t+1|t})$ 且条件方差 $P_{t|t}-G_t P_{t+1|t}G_t^\top$ 与 $x_{t+1}$ 无关。对 $\mathcal{Y}_n$ 应用塔性质与全协方差公式即得 (17.19) 前两式；同理对 $(x_t,x_{t-1})\mid\mathcal{Y}_n$ 先条件于 $x_t$，有 $\operatorname{Cov}(x_t,x_{t-1}\mid\mathcal{Y}_n)=\operatorname{Cov}\bigl(x_t,\mathbb{E}[x_{t-1}\mid x_t,\mathcal{Y}_n]\mid\mathcal{Y}_n\bigr)=\operatorname{Cov}(x_t, G_{t-1}x_t\mid\mathcal{Y}_n)=P_{t|n}G_{t-1}^\top$。

(3) 对任意 $s<t$，$\nu_s\in\mathcal{Y}_{t-1}$，而 $\mathbb{E}[\nu_t\mid\mathcal{Y}_{t-1}]=0$，故 $\operatorname{Cov}(\nu_t,\nu_s)=0$；联合高斯性即推出创新序列相互独立，由链式法则 $p(y_{1:n})=\prod_{t=1}^n p(y_t\mid\mathcal{Y}_{t-1})=\prod_{t=1}^n\mathcal{N}(\nu_t;0,S_t)$ 得 (17.20)。对 EM 完全数据对数似然取条件期望 $\mathbb{E}[\cdot\mid\mathcal{Y}_n]$ 后，该目标关于 $(F,H)$ 为严格凹二次函数（且极值点不依赖 $Q,R$），代回后再关于正定矩阵 $(Q^{-1},R^{-1})$ 严格凹，令一阶偏导为零即得上述闭式 M 步。 $\blacksquare$

#### 例 17.13（$\mathrm{ARMA}(1,1)$ 的状态空间表示与缺测滤波）

因果 $\mathrm{ARMA}(1,1)$ 过程 $y_t - \phi y_{t-1} = Z_t + \theta Z_{t-1}$（$Z_t\sim\mathcal{N}(0,\sigma^2)$）可无损嵌入二维状态空间 (17.17)：令 $x_t\coloneqq(y_t,\ \theta Z_t)^\top$，取

$$
F = \begin{pmatrix} \phi & 1 \\ 0 & 0 \end{pmatrix}, \quad
  H = \begin{pmatrix} 1 & 0 \end{pmatrix}, \quad
  Q = \sigma^2\begin{pmatrix} 1 & \theta \\ \theta & \theta^2 \end{pmatrix}, \quad
  R = 0.
$$

此时 Kalman 滤波一步预测自然给出精确有限样本高斯似然 (17.20)，且遇到任意时间段的观测缺测时只需置 $K_t=0$，后向 RTS 平滑即给出最小均方误差的缺测段条件期望插补，克服了时域 ARMA 递归对等间隔完整序列的硬性依赖。

离散 Kalman 滤波在步长 $\Delta t\to 0$ 时精确收敛至第 3 章连续时间 Kalman–Bucy 滤波；而在代数结构上，DARE 方程与卷十第 14 章离散线性二次调节器（LQR）的 Riccati 方程经转置映射 $(F,H,Q,R)\leftrightarrow(A^\top,B^\top,Q_{\mathrm{LQR}},R_{\mathrm{LQR}})$ 构成严格对偶。

接下来转向破坏平稳假设的两类重要结构：单位根非平稳过程（$I(1)$）与长记忆过程。

> [!IMPORTANT] 定理 17.14（单位根过程的 Dickey–Fuller 非标准极限分布）
> 考虑无漂移随机游走 $X_t = X_{t-1} + Z_t$（$X_0=0$，$Z_t\stackrel{\text{i.i.d.}}{\sim}(0,\sigma^2)$）。记 OLS 估计 $\widehat{\rho}_n\coloneqq\frac{\sum_{t=1}^n X_{t-1}X_t}{\sum_{t=1}^n X_{t-1}^2}$、残差方差 $\widehat{\sigma}_n^2\coloneqq\frac{1}{n}\sum_{t=1}^n(X_t-\widehat{\rho}_n X_{t-1})^2$ 及 $t$-统计量 $t_n\coloneqq\frac{\widehat{\rho}_n-1}{\widehat{\sigma}_n(\sum_{t=1}^n X_{t-1}^2)^{-1/2}}$。则随 $n\to\infty$，设 $B$ 为 $[0,1]$ 上标准布朗运动，成立超一致速率 $O_p(n^{-1})$ 的非正态极限：
>
> $$
> \begin{aligned}
>     n(\widehat{\rho}_n - 1) &\xrightarrow{\;d\;}
>     \frac{\int_0^1 B(s)\,\mathrm{d} B(s)}{\int_0^1 B(s)^2\,\mathrm{d} s}
>     = \frac{\frac{1}{2}\bigl(B(1)^2 - 1\bigr)}{\int_0^1 B(s)^2\,\mathrm{d} s}, \\
>     t_n &\xrightarrow{\;d\;}
>     \frac{\int_0^1 B(s)\,\mathrm{d} B(s)}{\bigl(\int_0^1 B(s)^2\,\mathrm{d} s\bigr)^{1/2}}.
>   \end{aligned} \tag{17.21}
> $$
>
> 若回归加入截距项，则上式积分形式中的被积函数 $B(s)$ 替换为去均值布朗运动 $B_\mu(s)\coloneqq B(s)-\int_0^1 B(u)\,\mathrm{d} u$（此时分子按左端点和的极限理解，为 $\int_0^1 B(s)\,\mathrm{d} B(s)-B(1)\int_0^1 B(u)\,\mathrm{d} u=\frac{1}{2}\bigl(B_\mu(1)^2 - B_\mu(0)^2 - 1\bigr)$）。

**证明要点.** 构造阶梯过程 $B_n(s)\coloneqq\frac{1}{\sigma\sqrt{n}}X_{\lfloor ns\rfloor}$（$s\in[0,1]$）。由 Donsker 函数型中心极限定理（第 3 章），$B_n\Rightarrow B$ 于 Skorokhod 空间 $D[0,1]$。利用精确恒等式 $X_t^2 - X_{t-1}^2 = 2 X_{t-1} Z_t + Z_t^2$ 累加得 $\frac{1}{\sigma^2 n}\sum_{t=1}^n X_{t-1}Z_t = \frac{1}{2}B_n(1)^2 - \frac{1}{2n\sigma^2}\sum_{t=1}^n Z_t^2$，同时 $\frac{1}{\sigma^2 n^2}\sum_{t=1}^n X_{t-1}^2 = \int_0^1 B_n(s)^2\,\mathrm{d} s$。结合大数律 $\frac{1}{n\sigma^2}\sum Z_t^2\xrightarrow{{\mathbb{P}}} 1$、连续映射定理与 Itô 公式 $\int_0^1 B\,\mathrm{d} B=\frac{1}{2}(B(1)^2-1)$ 即得 (17.21)（残差方差一致性 $\widehat{\sigma}_n^2\xrightarrow{{\mathbb{P}}}\sigma^2$ 与含截距项的完整推导见习题 17.5）。 $\blacksquare$

单位根过程若直接参与常规回归，将触发经典的伪回归失效，而真正的长期均衡关系须借协整刻画。

> [!IMPORTANT] 命题 17.15（伪回归现象与 Granger 协整表示）
> 1. **独立随机游走的伪回归**：设 $X_t,Y_t$ 为两条相互独立的无漂移随机游走（$I(1)$，增量标准差分别为 $\sigma_X,\sigma_Y>0$），作含截距 OLS 回归 $Y_t=\widehat{\alpha}+\widehat{\beta}X_t+\widehat{e}_t$。令 $\widetilde{B}_j(s)\coloneqq B_j(s)-\int_0^1 B_j(u)\,\mathrm{d} u$（$j=1,2$ 为独立标准布朗运动），则由 Donsker 不变原理与连续映射定理，
>
> $$
> \widehat{\beta} \xrightarrow{\;d\;} \frac{\sigma_Y}{\sigma_X}\frac{\int_0^1\widetilde{B}_1\widetilde{B}_2\,\mathrm{d} s}{\int_0^1\widetilde{B}_1^2\,\mathrm{d} s},
>     \qquad
>     R^2 \xrightarrow{\;d\;} \frac{\bigl(\int_0^1\widetilde{B}_1\widetilde{B}_2\,\mathrm{d} s\bigr)^2}{\int_0^1\widetilde{B}_1^2\,\mathrm{d} s\int_0^1\widetilde{B}_2^2\,\mathrm{d} s},
> $$
>
>   且常规 $t$-统计量按 $n^{-1/2}t_{\widehat{\beta}}$ 收敛于非退化随机变量，即 $|t_{\widehat{\beta}}|=O_p(\sqrt{n})\to\infty$，导致显著性检验以趋近于 $1$ 的概率错误拒绝独立原假设。
> 2. **Granger 协整与误差修正模型（VECM）**：称 $k$ 维 $I(1)$ 过程 $Y_t$ 为**协整**（cointegrated）的，若存在秩为 $r\in\{1,\dots,k-1\}$ 的 $k\times r$ 矩阵 $\beta$ 使线性组合 $\beta^\top Y_t$ 为平稳 $I(0)$ 过程（$\beta$ 的列称**协整向量**）。**Granger 表示定理**指出：在创新协方差正定、除 $1$ 外的特征根均位于单位圆外的 $I(1)$ 向量自回归模型中，协整秩为 $r$ 等价于具有如下秩为 $r$ 的**向量误差修正模型（VECM）**
>
> $$
> \Delta Y_t = \alpha\beta^\top Y_{t-1} + \sum_{j=1}^{p-1}\Gamma_j\Delta Y_{t-j} + \varepsilon_t,
> $$
>
>   其中 $\Pi=\alpha\beta^\top$ 秩为 $r$，$\beta^\top Y_{t-1}$ 刻画偏离长期均衡的误差，$\alpha$ 为向均衡回调的调整矩阵。在单一协整关系已归一化、解释变量之间无协整且误差和解释变量增量满足通常的短记忆条件时，OLS 估计 $\widehat{\beta}$ 以超一致速率 $O_p(n^{-1})$ 收敛于真协整向量。

**证明要点.** (1) 记去均值过程 $\widetilde{X}_t=X_t-\bar{X}$、$\widetilde{Y}_t=Y_t-\bar{Y}$。因 $n^{-2}\sum\widetilde{X}_t^2\Rightarrow\sigma_X^2\int\widetilde{B}_1^2$、$n^{-2}\sum\widetilde{X}_t\widetilde{Y}_t\Rightarrow\sigma_X\sigma_Y\int\widetilde{B}_1\widetilde{B}_2$，斜率与 $R^2$ 的极限立得；由 $t_{\widehat{\beta}}^2=(n-2)R^2/(1-R^2)$，且 $R^2$ 的极限几乎必然在 $(0,1)$ 内（给定第一条路径，第二条独立高斯路径与它正交或共线的概率均为零），可知 $|t_{\widehat{\beta}}|/\sqrt n$ 有几乎必然为正的分布极限，故 $|t_{\widehat{\beta}}|$ 依概率趋于无穷。

(2) 将 $\mathrm{VAR}(p)$ 算子 $\Phi(B)=I-\sum_{j=1}^p\Phi_j B^j$ 在 $B=1$ 处展开为 $\Phi(B)=\Phi(1)B + \Phi^*(B)(1-B)$，其中 $\Pi\coloneqq-\Phi(1)$。若 $Y_t\sim I(1)$，则 $\Delta Y_t$ 平稳而 $\Pi Y_{t-1}=\Delta Y_t - \sum_{j=1}^{p-1}\Gamma_j\Delta Y_{t-j}-\varepsilon_t$ 必平稳；满秩将推 $Y_t$ 平稳、零秩对应纯差分无协整，唯有降秩 $\operatorname{rank}(\Pi)=r\in(0,k)$ 容许满列秩分解 $\Pi=\alpha\beta^\top$，使 $\beta^\top Y_{t-1}\sim I(0)$。协整回归中误差 $u_t\sim I(0)$ 使分子 $\sum\widetilde{X}_t u_t = O_p(n)$ 而分母 $n^{-2}\sum\widetilde{X}_t^2$ 依分布收敛于几乎必然为正的随机变量，故 $\widehat{\beta}-\beta=O_p(n^{-1})$。 $\blacksquare$

介于短记忆平稳过程（例如自相关指数衰减的情形，$\sum|\gamma(h)|<\infty$）与单位根 $I(1)$ 过程之间，还存在自相关按幂律缓慢衰减的**长记忆过程**（long-memory process）。

> [!IMPORTANT] 命题 17.16（分数布朗运动、$\mathrm{ARFIMA}(p,d,q)$ 与 Hurst 指数）
> 1. **分数布朗运动（fBm）**：对 **Hurst 指数**（Hurst exponent）$H\in(0,1)$，存在唯一零均值连续高斯过程 $\{B_H(t)\}_{t\ge 0}$，其协方差函数为
>
> $$
> \operatorname{Cov}\bigl(B_H(t), B_H(s)\bigr) = \frac{1}{2}\bigl(t^{2H} + s^{2H} - |t - s|^{2H}\bigr). \tag{17.22}
> $$
>
>   它具有平稳增量与 $H$-自相似性 $B_H(ct)\stackrel{d}{=} c^H B_H(t)$，路径在每个紧区间上几乎必然 $\alpha$-Hölder 连续（$\forall\,\alpha<H$）。当 $H=1/2$ 时退化为标准布朗运动；当 $H\ne 1/2$ 时，其离散增量（分数高斯噪声 $\xi_k\coloneqq B_H(k)-B_H(k-1)$）自协方差满足 $\gamma_\xi(h)\sim H(2H-1)h^{2H-2}$（$h\to\infty$），当 $H\in(1/2,1)$ 时 $\sum_{h=1}^\infty\gamma_\xi(h)=\infty$（正持久长记忆），当 $H\in(0,1/2)$ 时增量负相关（反持久性）。
> 2. 对**$\mathrm{ARFIMA}(p,d,q)$ 过程**，设 $|d|<1/2$，$\{Z_t\}\sim\mathrm{WN}(0,\sigma^2)$，$\phi,\theta$ 无公根且根均在单位圆外。按广义二项级数定义 $(1-B)^d\coloneqq\sum_{k=0}^\infty (-1)^k\binom{d}{k}B^k$。这里用均方收敛定义因果性与可逆性，即 $X_t$ 可由当前及过去的 $Z$ 线性逼近，$Z_t$ 亦可由当前及过去的 $X$ 线性逼近。方程 $\phi(B)(1-B)^d X_t=\theta(B)Z_t$ 有唯一的因果可逆宽平稳解，其谱密度满足
>
> $$
> f(\omega) = \frac{\sigma^2}{2\pi}\frac{|\theta(e^{-i\omega})|^2}{|\phi(e^{-i\omega})|^2}
>       \bigl|2\sin(\omega/2)\bigr|^{-2d}
>     \sim C_f|\omega|^{-2d} \quad (\omega\to 0), \tag{17.23}
> $$
>
>   当 $0<d<1/2$ 时，$\rho(h)\sim C_\rho\,h^{2d-1}$（$h\to\infty$），对应 Hurst 指数 $H=d+1/2$。若再设 $Z_t$ 独立同分布，则对某个 $c>0$，在 $D[0,1]$ 中有 $n^{-H}\sum_{t=1}^{\lfloor ns\rfloor}X_t\Rightarrow c\,B_H(s)$。

**证明要点.** (1) 协方差 (17.22) 的非负定性可由 Fourier 积分表示验证：令 $C_H>0$ 使 $C_H\int_{\mathbb{R}} |e^{i\xi}-1|^2|\xi|^{-2H-1}\,\mathrm{d}\xi=1$（因 $2H+1\in(1,3)$，原点附近 $|\xi|^{1-2H}$ 与无穷远处 $|\xi|^{-2H-1}$ 均可积），则直接展开恒等式验证 $\frac{1}{2}(t^{2H}+s^{2H}-|t-s|^{2H})=C_H\int_{\mathbb{R}}(e^{it\xi}-1)(e^{-is\xi}-1)|\xi|^{-2H-1}\,\mathrm{d}\xi$，对任意复权 $\{a_j\}$ 积分非负，由 Kolmogorov 扩张与连续性定理即得 $B_H$ 存在且满足 $\alpha$-Hölder 连续性（$\mathbb{E}[|B_H(t)-B_H(s)|^{2m}]=c_m|t-s|^{2mH}$）。对离散增量，二阶差分 Taylor 展开 $\gamma_\xi(h)=\frac{1}{2}\bigl(|h+1|^{2H}-2|h|^{2H}+|h-1|^{2H}\bigr)=H(2H-1)h^{2H-2}+O(h^{2H-4})$。

(2) 先设 $\phi=\theta=1$ 且 $d\neq 0$。由广义二项式与 Stirling 公式，$(1-B)^{-d}$ 的系数为 $\psi_k=\frac{\Gamma(k+d)}{\Gamma(d)\Gamma(k+1)}\sim\frac{k^{d-1}}{\Gamma(d)}$。当 $d<1/2$ 时系数平方可和，故 $X_t=\sum_{k\ge 0}\psi_k Z_{t-k}$ 依均方收敛。特别地，$d>0$ 时 $\sum_k|\psi_k|=\infty$。反向滤波器 $(1-B)^d$ 的系数在 $d>0$ 时绝对可和，在 $-1/2<d<0$ 时平方可和且此时 $X_t$ 的谱密度有界，故两种情形均可在均方意义下恢复 $Z_t$。一般情形只需复合互逆的有理滤波器 $\theta/\phi$ 与 $\phi/\theta$，其系数均指数衰减。传递函数 $\theta(z)(1-z)^{-d}/\phi(z)$ 唯一确定因果展开，取模平方并乘以 $\sigma^2/(2\pi)$ 即得 (17.23)。

当 $0<d<1/2$ 时，因果系数满足 $\psi_k\sim C k^{d-1}$。将 $\gamma(h)=\sigma^2\sum_{k\ge0}\psi_k\psi_{k+h}$ 按 $k/h$ 作 Riemann 和，得 $\gamma(h)\sim \sigma^2 C^2 h^{2d-1}\int_0^\infty x^{d-1}(1+x)^{d-1}\,\mathrm{d} x$。于是部分和 $S_m\coloneqq\sum_{t=1}^m X_t$ 满足 $\operatorname{Var}(S_m)\sim c^2 m^{2H}$，由增量平稳性即得归一化部分和的协方差极限 $c^2\operatorname{Cov}(B_H(s),B_H(t))$。当创新独立同分布时，$n^{-H}S_m$（$m\le n$）中单个创新的系数绝对值至多为 $O(n^{d-H})=O(n^{-1/2})$，故由 Lindeberg 定理和 Cramér–Wold 方法得有限维高斯极限。线性插值后，增量二阶矩为 $O(|t-s|^{2H})$，因 $2H>1$ 得紧性。最大跳幅也依概率趋于零，故阶梯过程具有相同极限。 $\blacksquare$

## 17.4 数值实验：谱估计一致性、Kalman–RTS 滤波与 GARCH 模拟

本节以自包含 Python（NumPy/SciPy，固定随机种子）同步检验本章三大核心数值机制：

1. **周期图不一致 vs 窗谱/Welch 一致收敛**：在因果 $\mathrm{AR}(2)$ 过程 $X_t=0.75 X_{t-1}-0.50 X_{t-2}+Z_t$（$\omega_0=\pi/4$ 处理论谱密度 $f(\omega_0)\approx 0.719$）上，随 $n=256,1024,4096$ 增长核验周期图标准差始终停留在 $f(\omega_0)$ 附近，而 Bartlett 滞后窗与 Welch 分段平均谱估计的均方根误差严格单调收敛至 $0$；
2. **Kalman 滤波与 RTS 反向平滑（含缺测插补）**：在二维状态空间中注入连续 $20$ 步观测缺测，验证滤波预测协方差以机器精度收敛于离散代数 Riccati 方程（DARE）稳态解，标准化创新方差近 $1$，且 RTS 平滑显著压低全局与缺测段 RMSE；
3. **$\mathrm{GARCH}(1,1)$ 重尾与波动聚集**：模拟 $\omega=0.10,\ \alpha_1=0.18,\ \beta_1=0.72$ 的高斯创新 $\mathrm{GARCH}(1,1)$ 序列，核验无条件方差贴合 $1.0$、峰度显著超越 $3$（贴合例 17.11 的 $4.553$），原序列滞后一阶自相关近零而平方序列自相关远超独立白噪声的 $95\%$ 参考阈值。

### AR(2) 一致谱估计、Kalman–RTS 缺测平滑与 GARCH(1,1) 验证

```python
import numpy as np
from scipy import linalg, signal

rng = np.random.default_rng(17)

# 1. AR(2) 周期图不一致性 vs Bartlett 窗与 Welch 谱估计
phi1, phi2, w0 = 0.75, -0.50, 0.25 * np.pi
f_true = 1.0 / (2.0 * np.pi * abs(
    1.0 - phi1 * np.exp(-1j * w0)
    - phi2 * np.exp(-2j * w0)) ** 2)
def sim_ar2(n, trials):
    z = rng.normal(size=(trials, n + 100))
    x = np.zeros_like(z)
    for t in range(2, n + 100):
        x[:, t] = phi1 * x[:, t-1] + phi2 * x[:, t-2] + z[:, t]
    return x[:, 100:]

sp_l, rb_l, rw_l = [], [], []
for n, nseg in ((256, 32), (1024, 64), (4096, 128)):
    X = sim_ar2(n, 400)
    dft = np.fft.rfft(X, axis=1)
    per = (np.abs(dft[:, n // 8]) ** 2) / (2.0 * np.pi * n)
    M = int(round(2.5 * (n ** (1.0 / 3.0))))
    pad = np.fft.rfft(X, n=2 * n, axis=1)
    acf = np.fft.irfft(np.abs(pad)**2, n=2*n, axis=1) / n
    h = np.arange(1, M + 1)
    wt = 1.0 - h / (M + 1.0)
    f_b = (acf[:, 0] + 2.0 * (acf[:, 1:M + 1]
           @ (wt * np.cos(h * w0)))) / (2.0 * np.pi)
    fr, pxx = signal.welch(
        X, fs=2.0 * np.pi, nperseg=nseg,
        return_onesided=False, detrend=False, axis=1)
    f_w = pxx[:, int(np.argmin(np.abs(fr - w0)))]
    sp = float(np.std(per, ddof=1))
    rb = float(np.sqrt(np.mean((f_b - f_true) ** 2)))
    rw = float(np.sqrt(np.mean((f_w - f_true) ** 2)))
    sp_l.append(sp); rb_l.append(rb); rw_l.append(rw)
    print(f"AR2 n={n:4d}: per_std={sp:.3f} (f={f_true:.3f})"
          f" bart={rb:.3f} welch={rw:.3f}")
assert all(abs(s - f_true) < 0.2 * f_true for s in sp_l)
assert rb_l[0] > rb_l[1] > rb_l[2] and rb_l[2] < 0.2 * f_true
assert rw_l[0] > rw_l[1] > rw_l[2]

# 2. 线性高斯 Kalman 滤波 + RTS 平滑 (缺测插补与 DARE)
F = np.array([[1.0, 0.2], [0.0, 0.92]])
H, Q, R = np.array([[1.0, 0.0]]), np.diag([0.02, 0.05]), np.array([[0.6]])
P_dare = linalg.solve_discrete_are(F.T, H.T, Q, R)
T_len = 150
x_true, y_obs = np.zeros((T_len, 2)), np.full(T_len, np.nan)
miss = np.zeros(T_len, dtype=bool); miss[50:70] = True
for t in range(T_len):
    w = rng.multivariate_normal(np.zeros(2), Q)
    x_true[t] = (F @ x_true[t-1] if t > 0 else 0.0) + w
    if not miss[t]:
        y_obs[t] = float((H @ x_true[t])[0]
                         + rng.normal(0.0, np.sqrt(0.6)))
xf, xp = np.zeros((T_len, 2)), np.zeros((T_len, 2))
Pf, Pp = np.zeros((T_len, 2, 2)), np.zeros((T_len, 2, 2))
inv_std, mc, Pc = [], np.zeros(2), np.eye(2)
for t in range(T_len):
    mp, Ppr = F @ mc, F @ Pc @ F.T + Q
    xp[t], Pp[t] = mp, Ppr
    if not miss[t]:
        S = H @ Ppr @ H.T + R
        K = Ppr @ H.T @ np.linalg.inv(S)
        nu = y_obs[t] - float((H @ mp)[0])
        inv_std.append(nu / np.sqrt(float(S[0, 0])))
        mc = mp + K[:, 0] * nu
        IKH = np.eye(2) - K @ H
        Pc = IKH @ Ppr @ IKH.T + K @ R @ K.T
    else:
        mc, Pc = mp, Ppr
    xf[t], Pf[t] = mc, Pc
xs, Ps = xf.copy(), Pf.copy()
for t in range(T_len - 2, -1, -1):
    G = Pf[t] @ F.T @ np.linalg.inv(Pp[t + 1])
    xs[t] = xf[t] + G @ (xs[t + 1] - xp[t + 1])
    Ps[t] = Pf[t] + G @ (Ps[t + 1] - Pp[t + 1]) @ G.T
dare_err = float(np.linalg.norm(Pp[-1] - P_dare))
rf = float(np.sqrt(np.mean((xf[:, 0] - x_true[:, 0])**2)))
rs = float(np.sqrt(np.mean((xs[:, 0] - x_true[:, 0])**2)))
gf = float(np.sqrt(np.mean((xf[miss, 0] - x_true[miss, 0])**2)))
gs = float(np.sqrt(np.mean((xs[miss, 0] - x_true[miss, 0])**2)))
iv = float(np.var(inv_std, ddof=1))
assert dare_err < 1e-6 and rs < rf and gs < gf and 0.7 < iv < 1.3
print(f"Kalman: DARE={dare_err:.2e} inv_var={iv:.3f}")
print(f"  RMSE f={rf:.3f} s={rs:.3f} gap_f={gf:.3f} gap_s={gs:.3f}")

# 3. GARCH(1,1) 峰度与平方残差自相关显著性检验
om, al, be, ng, bg = 0.10, 0.18, 0.72, 20000, 500
eta = rng.normal(size=ng + bg)
s2, xg = np.empty(ng + bg), np.empty(ng + bg)
s2[0] = om / (1.0 - al - be)
xg[0] = np.sqrt(s2[0]) * eta[0]
for t in range(1, ng + bg):
    s2[t] = om + al * xg[t - 1]**2 + be * s2[t - 1]
    xg[t] = np.sqrt(s2[t]) * eta[t]
xg = xg[bg:]
v_th = om / (1.0 - al - be)
k_th = 3.0 + 6.0 * al**2 / (1.0 - 3*al**2 - 2*al*be - be**2)
v_emp = float(np.var(xg))
k_emp = float(np.mean((xg - xg.mean())**4) / v_emp**2)
acf1 = lambda a: float(np.dot(a[:-1]-a.mean(), a[1:]-a.mean())
                       / np.sum((a - a.mean())**2))
r1, r1sq, thr = acf1(xg), acf1(xg**2), 1.96 / np.sqrt(ng)
assert abs(v_emp - v_th) < 0.15 and k_emp > 3.8
assert abs(r1) < 2.0 * thr and r1sq > 10.0 * thr
print(f"GARCH: var={v_emp:.3f} (th={v_th:.3f}) kurt={k_emp:.3f} (th={k_th:.3f})")
print(f"  acf1(X)={r1:.4f} acf1(X^2)={r1sq:.4f} (thr={thr:.4f})")
```

**实际运行输出与解读**：

```text
AR2 n= 256: per_std=0.610 (f=0.719) bart=0.162 welch=0.190
AR2 n=1024: per_std=0.743 (f=0.719) bart=0.105 welch=0.140
AR2 n=4096: per_std=0.729 (f=0.719) bart=0.059 welch=0.091
Kalman: DARE=1.11e-14 inv_var=1.100
  RMSE f=0.767 s=0.307 gap_f=1.721 gap_s=0.377
GARCH: var=1.016 (th=1.000) kurt=4.641 (th=4.553)
  acf1(X)=0.0018 acf1(X^2)=0.2552 (thr=0.0139)
```

三组数值实验从不同维度精确印证了本章理论：(1) $\mathrm{AR}(2)$ 样本量扩大 $16$ 倍后，周期图标准差仍停留在真谱密度 $0.719$ 附近（$0.610\to 0.743\to 0.729$），印证其不一致性；而 Bartlett 滞后窗与 Welch 估计 RMSE 分别由 $0.162\to 0.059$ 与 $0.190\to 0.091$ 稳健收敛；(2) Kalman 滤波预测协方差与 DARE 稳态解误差仅 $1.11\times 10^{-14}$，RTS 反向平滑在全局将 RMSE 由 $0.767$ 降至 $0.307$，在连续 $20$ 步观测缺测区更由 $1.721$ 锐减至 $0.377$；(3) $\mathrm{GARCH}(1,1)$ 的样本方差 $1.016$ 与峰度 $4.641$ 贴合理论值 $1.000$ 与 $4.553$，原序列滞后一阶自相关 $0.0018$ 落入独立白噪声的参考区间，而平方序列自相关 $0.2552$ 超过阈值 $0.0139$ 达 $18$ 倍以上，呈现条件波动率聚集。这里的参考阈值并非 GARCH 模型下校准的检验临界值。

> [!NOTE] 多维视角与跨卷贯通：调和分析、随机控制与现代序列推断
> 1. **调和分析与算子谱论接口**：Herglotz 谱表示、Szegő–Kolmogorov 外函数预测公式与 Toeplitz 谱渐近直接承接卷三第 7、9、12 章的复分析 Hardy 空间、Fourier 变换与 Hilbert 酉算子谱定理；Levinson–Durbin 递推则与卷十第 2 章结构化 Toeplitz 快速求解器相通。
> 2. **随机分析与最优控制对偶**：离散 Kalman–RTS 滤波是第 3 章连续时间 Kalman–Bucy 滤波的离散时间对应，其 DARE 稳态方程与卷十第 14 章离散 LQR 控制的 Riccati 方程精确对偶；单位根 Dickey–Fuller 分布与伪回归则直接依托第 3 章 Donsker 不变原理与 Itô 随机积分。
> 3. **非线性滤波与大偏差延伸**：当状态空间变为非线性或非高斯时，精确高斯封闭性失效，须转向卷十第 10、15 章的粒子滤波（序贯蒙特卡洛 SMC）与变分推断；而 $\mathrm{GARCH}$ 随机矩阵乘积 Lyapunov 指数与重尾大偏差则与第 1 章次可加遍历定理及第 7 章大偏差原理形成深层呼应。

## 本章习题

1. **17.1** **[基础]**  设零均值 $\mathrm{ARMA}(1,1)$ 过程满足 $X_t - \phi X_{t-1} = Z_t + \theta Z_{t-1}$（$Z_t\sim\mathrm{WN}(0,\sigma^2)$，$\phi+\theta\neq 0$）。求该过程的因果可逆参数域、$\mathrm{MA}(\infty)$ 展开系数 $\{\psi_j\}_{j\ge 0}$、全部滞后的自协方差函数 $\gamma(h)$，以及显式谱密度函数 $f(\omega)$。
2. **17.2** **[基础]**  考虑 $\mathrm{GARCH}(1,1)$ 过程 $X_t=\sigma_t\eta_t$、$\sigma_t^2=\omega+\alpha_1 X_{t-1}^2+\beta_1\sigma_{t-1}^2$（$\omega>0$，$\alpha_1,\beta_1\ge 0$，$\eta_t\stackrel{\text{i.i.d.}}{\sim}(0,1)$）。(a) 证明存在有限二阶矩宽平稳解的充要条件为 $\alpha_1+\beta_1<1$，并求无条件方差 $\mathbb{E}[X_t^2]$；(b) 设 $\eta_t\sim\mathcal{N}(0,1)$ 且 $\alpha_1>0$，证明在 $\mathrm{IGARCH}(1,1)$ 边界 $\alpha_1+\beta_1=1$ 处仍有顶 Lyapunov 指数 $\gamma_L=\mathbb{E}[\ln(\alpha_1\eta_0^2+\beta_1)]<0$，从而严平稳解依然存在但二阶矩发散。
3. **17.3** **[进阶]**  设 $Z_1,\dots,Z_n\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,\sigma^2)$，周期图为 $I_n(\omega)=\frac{1}{2\pi n}\bigl|\sum_{t=1}^n Z_t e^{-it\omega}\bigr|^2$。利用离散三角正交性，证明在全体严格内点 Fourier 频率 $\omega_k=2\pi k/n$（$1\le k\le\lfloor(n-1)/2\rfloor$）上，随机变量 $I_n(\omega_k)$ 精确相互独立且均服从分布 $\frac{\sigma^2}{2\pi}\mathrm{Exp}(1)$，由此严格说明周期图对任意样本量 $n$ 均不一致。
4. **17.4** **[进阶]**  对零均值 $\mathrm{MA}(1)$ 过程 $X_t = Z_t + \theta Z_{t-1}$（$Z_t\sim\mathrm{WN}(0,\sigma^2)$，$\theta\in{\mathbb{R}}$ 任意，未必可逆），应用 Szegő–Kolmogorov 公式（定理 17.8）与复分析均值性质/Jensen 公式，严格求最优线性一步预测均方误差极限 $\sigma_\infty^2=\sigma^2\max(1,\theta^2)$，并从最小相表示的角度解释 $|\theta|>1$ 时创新方差为何等于 $\sigma^2\theta^2$。
5. **17.5** **[挑战]**  设无漂移随机游走 $X_t=X_{t-1}+Z_t$（$X_0=0$，$Z_t\stackrel{\text{i.i.d.}}{\sim}(0,\sigma^2)$），$\widehat{\rho}_n=\frac{\sum_{t=1}^n X_{t-1}X_t}{\sum_{t=1}^n X_{t-1}^2}$，$\widehat{\sigma}_n^2=\frac{1}{n}\sum_{t=1}^n(X_t-\widehat{\rho}_n X_{t-1})^2$，$t_n=\frac{\widehat{\rho}_n-1}{\widehat{\sigma}_n(\sum_{t=1}^n X_{t-1}^2)^{-1/2}}$。利用 Donsker 不变原理与连续映射定理严格证明：(a) 残差方差满足 $\widehat{\sigma}_n^2\xrightarrow{{\mathbb{P}}}\sigma^2$；(b) Dickey–Fuller 统计量收敛至定理 17.14 的布朗运动泛函极限 (17.21)；(c) 说明在回归中加入截距项时，极限中的 $B(s)$ 为何替换为去均值布朗运动 $B_\mu(s)=B(s)-\int_0^1 B(u)\,\mathrm{d} u$。
6. **17.6** **[编程]**  编写自包含 Python 程序（NumPy），在 $n\in\{100,400,1600\}$ 下各作 $500$ 次 Monte Carlo 重复，复现两条独立标准随机游走 $X_t,Y_t$ 之间含截距 OLS 回归 $Y_t=\widehat{\alpha}+\widehat{\beta}X_t+\widehat{e}_t$ 的“伪回归”现象：输出决定系数 $R^2$ 的中位数、$|t_{\widehat{\beta}}|>1.96$ 的虚假拒绝率及 $|t_{\widehat{\beta}}|/\sqrt{n}$ 的样本均值，验证 $R^2$ 不趋零而 $|t_{\widehat{\beta}}|$ 按 $\sqrt{n}$ 发散；并同步对比一阶差分回归的显著性水平与协整回归 $Y_t=2X_t+\varepsilon_t$（$\varepsilon_t\sim\mathrm{AR}(1)$）的 $O(n^{-1})$ 超一致收敛速率。
