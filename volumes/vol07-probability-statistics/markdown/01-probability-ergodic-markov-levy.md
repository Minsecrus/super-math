# 第 1 章 现代概率极限定理、遍历论与 Markov/Lévy 过程

> [!TIP] 从测度论到随机演化：独立、平均与无穷可分
> 在第 4–5 章建立的 Lebesgue 测度框架下，**概率空间**看似只是总测度为 $1$ 的有限测度空间 $(\Omega, \mathcal{F}, {\mathbb{P}})$；然而刻画概率论核心特征的，是纯粹测度论中并不存在的**独立性**与**时间演化结构**。面对大量随机变量的叠加或动力系统的长时轨道，现代分析揭示了三个层层递进的宏观规律：
>
> - **三尺度极限定理谱**：独立同分布部分和 $S_n = \sum_{k=1}^n X_k$ 在 $O(n)$ 均值尺度服从**强大数定律**（SLLN），在 $O(\sqrt{n})$ 涨落尺度由**中心极限定理**（CLT）刻画为高斯分布，而在偏离均值 $O(n)$ 尺度的罕见事件上则由 **Cramér 大偏差原理**（LDP）通过凸对偶速率函数刻画指数衰减；
> - **超越独立性的长时平均**：在保测动力系统 $(X, \mathcal{B}, \mu, T)$ 中，**Poincaré 复现**、**von Neumann $L^2$ 遍历定理**与 **Birkhoff 逐点遍历定理**将独立平均推广为确定性轨道的时间平均，直接呼应卷三第 14 章的光滑动力系统；
> - **半群与跳跃生成元**：连续时间 **Markov 转移半群**借助卷三第 16 章的 Hille–Yosida 定理化归为无穷小生成元 $\mathcal{L}$，而 **Lévy–Khintchine 公式**则把一切独立平稳增量过程精确拆解为“漂移 + 高斯扩散 + 跳跃测度”三个基本成分。

## 1.1 现代概率极限定理与 Cramér 大偏差原理

### 1.1.1 概率空间、独立性、Borel–Cantelli 引理与 Kolmogorov 0–1 律

设 $(\Omega, \mathcal{F}, {\mathbb{P}})$ 为**概率空间**（即 ${\mathbb{P}}(\Omega) = 1$ 的测度空间）。可测函数 $X : (\Omega, \mathcal{F}) \to ({\mathbb{R}}, \mathcal{B}({\mathbb{R}}))$ 称为**随机变量**，其前推测度 $\mu_X(B) \coloneqq {\mathbb{P}}(X \in B)$ 称为分布，Lebesgue 积分 $\mathbb{E}[X] \coloneqq \int_\Omega X\,\mathrm{d}{\mathbb{P}}$ 称为期望。一族子 $\sigma$-代数 $\{\mathcal{G}_i\}_{i \in I}$ 称为**相互独立**，若对任意有限个互异指标 $i_1, \dots, i_m \in I$ 与任意事件 $A_k \in \mathcal{G}_{i_k}$，均有

$$
{\mathbb{P}}(A_1 \cap \dots \cap A_m) = \prod_{k=1}^m {\mathbb{P}}(A_k).
$$

随机变量族 $\{X_i\}$ 独立，即指其生成的 $\sigma$-代数族 $\{\sigma(X_i)\}$ 独立；事件列 $\{A_n\}$ 独立，即指 $\{\sigma(\mathbf{1}_{A_n})\}$ 独立。记 $\{A_n \text{ i.o.}\} \coloneqq \limsup_{n\to\infty} A_n = \bigcap_{m=1}^\infty \bigcup_{k=m}^\infty A_k$ 表示事件 $A_n$ **无穷多次发生**。

> [!IMPORTANT] 引理 1.1（第一与第二 Borel–Cantelli 引理）
> 设 $\{A_n\}_{n=1}^\infty \subseteq \mathcal{F}$ 为概率空间中的事件列。
>
> 1. **第一引理（无需独立性）**：若 $\sum_{n=1}^\infty {\mathbb{P}}(A_n) < \infty$，则 ${\mathbb{P}}(A_n \text{ i.o.}) = 0$。
> 2. **第二引理（需要独立性）**：若 $\{A_n\}_{n=1}^\infty$ 相互独立且 $\sum_{n=1}^\infty {\mathbb{P}}(A_n) = \infty$，则 ${\mathbb{P}}(A_n \text{ i.o.}) = 1$。

**证明.** (1) 记 $B_m \coloneqq \bigcup_{k=m}^\infty A_k$，则 $B_1 \supseteq B_2 \supseteq \dots$ 且 $\limsup A_n = \bigcap_{m=1}^\infty B_m$。由测度次可加性，

$$
{\mathbb{P}}(A_n \text{ i.o.}) \le {\mathbb{P}}(B_m) \le \sum_{k=m}^\infty {\mathbb{P}}(A_k) \xrightarrow{m \to \infty} 0.
$$

  (2) 取补集，只需证对每个 $m \ge 1$ 均有 ${\mathbb{P}}\bigl(\bigcap_{k=m}^\infty A_k^c\bigr) = 0$。利用独立性与基本不等式 $1 - x \le e^{-x}$（$x \ge 0$），对任意 $N \ge m$ 有

$$
{\mathbb{P}}\left(\bigcap_{k=m}^N A_k^c\right) = \prod_{k=m}^N \bigl(1 - {\mathbb{P}}(A_k)\bigr) \le \exp\left(-\sum_{k=m}^N {\mathbb{P}}(A_k)\right).
$$

  因 $\sum_{k=m}^\infty {\mathbb{P}}(A_k) = \infty$，令 $N \to \infty$ 由测度上连续性即得 ${\mathbb{P}}\bigl(\bigcap_{k=m}^\infty A_k^c\bigr) = 0$，再对 $m \ge 1$ 取可数并知 ${\mathbb{P}}\bigl(\bigcup_{m=1}^\infty \bigcap_{k=m}^\infty A_k^c\bigr) = 0$，故 ${\mathbb{P}}(A_n \text{ i.o.}) = 1$。 $\blacksquare$

对于独立随机变量列 $\{X_n\}_{n=1}^\infty$，定义第 $n$ 阶尾 $\sigma$-代数 $\mathcal{T}_n \coloneqq \sigma(X_{n+1}, X_{n+2}, \dots)$ 与**尾 $\sigma$-代数** $\mathcal{T} \coloneqq \bigcap_{n=1}^\infty \mathcal{T}_n$。诸如“级数 $\sum X_n$ 收敛”“$\limsup S_n / a_n \le c$（$a_n \to +\infty$）”等只依赖无穷远行为的事件全属于 $\mathcal{T}$。

> [!IMPORTANT] 定理 1.2（Kolmogorov 0–1 律）
> 若 $\{X_n\}_{n=1}^\infty$ 相互独立，则任意尾事件 $A \in \mathcal{T}$ 必满足 ${\mathbb{P}}(A) \in \{0, 1\}$。进而，任意 $\mathcal{T}$-可测随机变量几乎必然为常数。

**证明.** 令 $\mathcal{F}_n \coloneqq \sigma(X_1, \dots, X_n)$ 与 $\mathcal{F}_\infty \coloneqq \sigma(X_1, X_2, \dots)$。由独立性，对每个 $n \ge 1$，$\mathcal{F}_n$ 与 $\mathcal{T}_n$ 独立；由于 $\mathcal{T} \subseteq \mathcal{T}_n$，故 $\mathcal{F}_n$ 与 $\mathcal{T}$ 独立。考察并集 $\mathcal{P} \coloneqq \bigcup_{n=1}^\infty \mathcal{F}_n$：因 $\mathcal{F}_n$ 单调递增，$\mathcal{P}$ 对有限交封闭（是一个 $\pi$-系），且 $\mathcal{P}$ 中任一事件皆与 $\mathcal{T}$ 独立。固定 $A \in \mathcal{T}$，令

$$
\mathcal{L}_A \coloneqq \{B \in \mathcal{F}_\infty \mid {\mathbb{P}}(A \cap B) = {\mathbb{P}}(A){\mathbb{P}}(B)\}.
$$

  直接检验知 $\mathcal{L}_A$ 含 $\Omega$、对真差与不交可数并封闭（构成一个 $\lambda$-系）且包含 $\mathcal{P}$。由 Dynkin $\pi$-$\lambda$ 定理得 $\mathcal{F}_\infty = \sigma(\mathcal{P}) \subseteq \mathcal{L}_A$，即 $\mathcal{T}$ 与 $\mathcal{F}_\infty$ 独立。特别地，因 $A \in \mathcal{T} \subseteq \mathcal{F}_\infty$，事件 $A$ 与自身独立：

$$
{\mathbb{P}}(A) = {\mathbb{P}}(A \cap A) = {\mathbb{P}}(A)^2 \implies {\mathbb{P}}(A) \in \{0, 1\}.
$$

  若 $Y$ 为 $\mathcal{T}$-可测实随机变量，则分布函数 $F_Y(c) = {\mathbb{P}}(Y \le c) \in \{0, 1\}$，令 $c_0 \coloneqq \inf\{c \in {\mathbb{R}} \mid {\mathbb{P}}(Y \le c) = 1\}$ 即得 ${\mathbb{P}}(Y = c_0) = 1$。 $\blacksquare$

### 1.1.2 特征函数、Lévy 连续性、强大数定律与中心极限定理

对实随机变量 $X$（分布为 $\mu$），定义其**特征函数**为

$$
\varphi_X(t) \coloneqq \mathbb{E}\bigl[e^{itX}\bigr] = \int_{\mathbb{R}} e^{itx}\,\mu(\mathrm{d} x), \qquad t \in {\mathbb{R}}.
$$

（按卷三第 9 章 Fourier 归一化约定，有 $\varphi_X(t) = \widehat{\mu}(-t / (2\pi))$。）特征函数具有三个基本性质：恒有界（$|\varphi_X(t)| \le 1 = \varphi_X(0)$）且一致连续；独立和的卷积化为逐点乘积 $\varphi_{X+Y}(t) = \varphi_X(t)\varphi_Y(t)$；分布由特征函数唯一确定（Lévy 逆转公式：对连续点 $a < b$，$\mu((a, b]) = \lim_{T\to\infty}\frac{1}{2\pi}\int_{-T}^T \frac{e^{-ita}-e^{-itb}}{it}\varphi_X(t)\,\mathrm{d} t$）。更进一步，特征函数完全刻画卷三第 5 章引入的测度弱收敛 $\mu_n \Rightarrow \mu$：

> [!IMPORTANT] 定理 1.3（Lévy 连续性定理）
> 设 $\{\mu_n\}_{n=1}^\infty$ 为 ${\mathbb{R}}$ 上概率测度列，对应特征函数为 $\varphi_n(t)$。
>
> 1. 若 $\mu_n \Rightarrow \mu$，则对一切 $t \in {\mathbb{R}}$ 有 $\varphi_n(t) \to \varphi_\mu(t)$。
> 2. 反之，若对一切 $t \in {\mathbb{R}}$，极限 $\varphi(t) \coloneqq \lim_{n\to\infty}\varphi_n(t)$ 存在且 $\varphi$ 在 $t = 0$ 处连续，则存在唯一概率测度 $\mu$ 使 $\varphi = \varphi_\mu$ 且 $\mu_n \Rightarrow \mu$。

  **证明要点**：(1) 由 $x \mapsto e^{itx}$ 有界连续直接得证。(2) 关键在于借助卷三第 5 章 Prokhorov 紧性定理验证 $\{\mu_n\}$ **胎紧**（tight）。对任意 $u > 0$，用 Fubini 定理算得截断不等式

$$
\begin{aligned}
\frac{1}{u}\int_{-u}^u \bigl(1 - \varphi_n(t)\bigr)\,\mathrm{d} t
  &= 2\int_{\mathbb{R}} \left(1 - \frac{\sin(ux)}{ux}\right)\mu_n(\mathrm{d} x) \\
  &\ge 2\int_{|x| > 2/u} \left(1 - \frac{1}{|ux|}\right)\mu_n(\mathrm{d} x) \ge \mu_n\bigl(\{|x| > 2/u\}\bigr).
\end{aligned}
$$

因 $\varphi(0) = 1$ 且在 $0$ 处连续，给定 $\varepsilon > 0$ 可选 $u > 0$ 使 $\frac{1}{u}\int_{-u}^u (1 - \varphi(t))\,\mathrm{d} t < \varepsilon/2$；由控制收敛知充分大 $n$ 满足 $\mu_n(|x| > 2/u) < \varepsilon$，故 $\{\mu_n\}$ 胎紧。按 Prokhorov 定理，任意子列均含弱收敛子列 $\mu_{n_k} \Rightarrow \nu$，其必满足 $\varphi_\nu = \varphi$；由特征函数唯一性知所有子列极限均为同一测度 $\mu$，故整列 $\mu_n \Rightarrow \mu$。

> [!IMPORTANT] 定理 1.4（强大数定律（SLLN））
> 设 $X_1, X_2, \dots$ 独立同分布，记 $S_n = \sum_{k=1}^n X_k$。若 $\mathbb{E}[|X_1|] < \infty$ 且 $\mu = \mathbb{E}[X_1]$，则 $\frac{S_n}{n} \to \mu$ 几乎必然成立。

**完整四阶矩证明与 Kolmogorov 截断法要点.** **情形一（$\mathbb{E}[X_1^4] < \infty$ 完整初等证明）**：令 $Y_k \coloneqq X_k - \mu$，则 $\mathbb{E}[Y_k] = 0$，记 $\sigma^2 = \mathbb{E}[Y_1^2]$、$m_4 = \mathbb{E}[Y_1^4] < \infty$。展开 $\bigl(\sum_{k=1}^n Y_k\bigr)^4$，由独立性与零均值，凡含单次幂 $Y_j$ 的交叉项期望皆为零，仅存 $n$ 个 $Y_k^4$ 项与 $\binom{n}{2}\binom{4}{2} = 3n(n-1)$ 个 $Y_j^2 Y_k^2$（$j < k$）项，故

$$
\mathbb{E}\bigl[(S_n - n\mu)^4\bigr] = n m_4 + 3n(n-1)\sigma^4 \le (m_4 + 3\sigma^4) n^2 \eqqcolon C n^2.
$$

  对任意 $\varepsilon > 0$，Markov 不等式给出

$$
{\mathbb{P}}\left(\left|\frac{S_n}{n} - \mu\right| > \varepsilon\right) \le \frac{\mathbb{E}[(S_n - n\mu)^4]}{\varepsilon^4 n^4} \le \frac{C}{\varepsilon^4 n^2}.
$$

  因 $\sum_{n=1}^\infty n^{-2} < \infty$，第一 Borel–Cantelli 引理（引理 1.1(1)）表明 ${\mathbb{P}}\bigl(|S_n/n - \mu| > \varepsilon \text{ i.o.}\bigr) = 0$。沿 $\varepsilon = 1/m$（$m \in {\mathbb{N}}_{>0}$）取可数并，即得 $S_n/n \to \mu$ a.s.。

  **情形二（一般 $L^1$ 的 Kolmogorov 截断法要点）**：对一般 $\mathbb{E}|X_1| < \infty$，令 $Y_k \coloneqq X_k \mathbf{1}_{\{|X_k| \le k\}}$。因 $\sum_{k=1}^\infty {\mathbb{P}}(X_k \neq Y_k) = \sum_{k=1}^\infty {\mathbb{P}}(|X_1| > k) \le \mathbb{E}|X_1| < \infty$，由第一 Borel–Cantelli 引理只需证 $\frac{1}{n}\sum_{k=1}^n Y_k \to \mu$ a.s.。利用 Tonelli 定理交换求和与期望可验证截断方差满足 $\sum_{k=1}^\infty \frac{\operatorname{Var}(Y_k)}{k^2} \le 2\mathbb{E}|X_1| < \infty$，结合 Kolmogorov 级数收敛定理（详见第 2 章 $L^2$ 鞅收敛）知 $\sum_{k=1}^\infty \frac{Y_k - \mathbb{E}[Y_k]}{k}$ a.s. 收敛；最后由 **Kronecker 引理**（$\sum a_k/k$ 收敛 $\implies \frac{1}{n}\sum_{k=1}^n a_k \to 0$）与 $\mathbb{E}[Y_k] \to \mu$ 即证 $S_n/n \to \mu$ a.s.。（第 1.2 节的 Birkhoff 遍历定理亦将独立给出此一般 $L^1$ 结论。） $\blacksquare$

> [!IMPORTANT] 定理 1.5（中心极限定理（CLT））
> 设 $X_1, X_2, \dots$ 独立同分布，满足 $\mathbb{E}[X_1] = \mu$ 与 $\operatorname{Var}(X_1) = \sigma^2 \in (0, \infty)$。则标准化部分和依分布收敛于标准正态分布：
>
> $$
> Z_n \coloneqq \frac{S_n - n\mu}{\sigma\sqrt{n}} \Longrightarrow \mathcal{N}(0, 1).
> $$

**证明.** 令 $W_k \coloneqq (X_k - \mu)/\sigma$，则 $\{W_k\}$ 独立同分布且 $\mathbb{E}[W_1] = 0$、$\mathbb{E}[W_1^2] = 1$。回顾复指数二阶 Taylor 余项估计：对一切实数 $y \in {\mathbb{R}}$ 均有

$$
\left|e^{iy} - 1 - iy + \frac{y^2}{2}\right| \le \min\left(\frac{|y|^3}{6},\; y^2\right).
$$

  （由二重积分 $e^{iy} - 1 - iy + \frac{y^2}{2} = \int_0^y \int_0^s (1 - e^{iu})\,\mathrm{d} u\,\mathrm{d} s$ 与 $|1 - e^{iu}| \le \min(|u|, 2)$ 立得。）对任意 $s \in {\mathbb{R}} \setminus \{0\}$，令 $y = s W_1$ 取期望：

$$
\frac{\bigl|\varphi_{W_1}(s) - \bigl(1 - \frac{1}{2}s^2\bigr)\bigr|}{s^2}
    \le \mathbb{E}\left[\min\left(\frac{|s|\,|W_1|^3}{6},\; W_1^2\right)\right].
$$

  括号内被积函数受限于可积函数 $W_1^2 \in L^1$ 且当 $s \to 0$ 时逐点趋于 $0$；由卷三第 4 章控制收敛定理，右端趋于 $0$，即 $\varphi_{W_1}(s) = 1 - \frac{1}{2}s^2 + o(s^2)$。固定任意 $t \in {\mathbb{R}}$，利用独立性得

$$
\varphi_{Z_n}(t) = \left[\varphi_{W_1}\!\left(\frac{t}{\sqrt{n}}\right)\right]^n
    = \left(1 - \frac{t^2}{2n} + o\!\left(\frac{1}{n}\right)\right)^n \xrightarrow{n\to\infty} e^{-t^2/2}.
$$

  （此处用到了复数极限引理：若 $c_n \to c \in {\mathbb{C}}$，则 $(1 + c_n/n)^n \to e^c$。）而 $e^{-t^2/2}$ 恰是标准正态 $\mathcal{N}(0, 1)$ 的特征函数且在 $t = 0$ 连续，由 Lévy 连续性定理（定理 1.3）立得 $Z_n \Rightarrow \mathcal{N}(0, 1)$。 $\blacksquare$

标准同分布中心极限定理可从三个方向进一步深化：放宽至不同分布独立三角阵列、量化收敛误差速率，以及刻画几乎必然逐路径极大涨落包络。

> [!IMPORTANT] 定理 1.6（Lindeberg–Feller 中心极限定理、Berry–Esseen 速率与重对数律）
> 1. **Lindeberg–Feller 定理**：设三角阵列 $\{X_{n,k}\}_{1 \le k \le k_n}$ 每行相互独立，满足 $\mathbb{E}[X_{n,k}] = 0$、$\sigma_{n,k}^2 \coloneqq \mathbb{E}[X_{n,k}^2] < \infty$ 且归一化 $\sum_{k=1}^{k_n} \sigma_{n,k}^2 = 1$。若满足 **Lindeberg 条件**
>
> $$
> \forall \varepsilon > 0, \qquad \lim_{n\to\infty} \sum_{k=1}^{k_n} \mathbb{E}\bigl[X_{n,k}^2 \mathbf{1}_{\{|X_{n,k}| > \varepsilon\}}\bigr] = 0
> $$
>
>     （其充分判准为 **Lyapunov 条件**：存在 $\delta > 0$ 使 $\sum_{k=1}^{k_n}\mathbb{E}[|X_{n,k}|^{2+\delta}] \to 0$），则 $\sum_{k=1}^{k_n} X_{n,k} \Rightarrow \mathcal{N}(0, 1)$。反之，若一致渐近可忽略条件 $\max_{k \le k_n}\sigma_{n,k}^2 \to 0$ 与渐近正态性同时成立，则 Lindeberg 条件亦必然成立。
> 2. **Berry–Esseen 定量速率**：设 $X_1, \dots, X_n$ 独立同分布，满足 $\mathbb{E}[X_1] = 0$、$\mathbb{E}[X_1^2] = \sigma^2 > 0$ 且三阶绝对矩 $\rho \coloneqq \mathbb{E}[|X_1|^3] < \infty$。记 $F_{Z_n}(x) \coloneqq {\mathbb{P}}(S_n / (\sigma\sqrt{n}) \le x)$、$\Phi(x)$ 为标准正态分布函数，则存在绝对常数 $C_{\mathrm{BE}} > 0$（已知 $C_{\mathrm{BE}} < 0.4748$）使对一切 $n \ge 1$ 均有
>
> $$
> \sup_{x \in {\mathbb{R}}} \bigl|F_{Z_n}(x) - \Phi(x)\bigr| \le \frac{C_{\mathrm{BE}}\,\rho}{\sigma^3 \sqrt{n}}.
> $$
> 3. **Hartman–Wintner 重对数律（LIL）**：设 $X_1, X_2, \dots$ 独立同分布，$\mathbb{E}[X_1] = 0$、$\operatorname{Var}(X_1) = \sigma^2 \in (0, \infty)$。则几乎必然有精确上下包络极限
>
> $$
> \limsup_{n\to\infty} \frac{S_n}{\sqrt{2\sigma^2 n\ln\ln n}} = +1, \qquad
>       \liminf_{n\to\infty} \frac{S_n}{\sqrt{2\sigma^2 n\ln\ln n}} = -1 \quad \text{a.s.}
> $$

  **证明要点**：(1) 利用复指数余项界 $\bigl|e^{iy} - 1 - iy + \frac{1}{2}y^2\bigr| \le \min\bigl(\frac{|y|^3}{6}, y^2\bigr)$，按事件 $\{|X_{n,k}| \le \varepsilon\}$ 与 $\{|X_{n,k}| > \varepsilon\}$ 切分期望，得

$$
\Bigl|\varphi_{n,k}(t) - \Bigl(1 - \frac{t^2\sigma_{n,k}^2}{2}\Bigr)\Bigr|
  \le \frac{\varepsilon|t|^3}{6}\sigma_{n,k}^2 + t^2\,\mathbb{E}\bigl[X_{n,k}^2\mathbf{1}_{\{|X_{n,k}| > \varepsilon\}}\bigr].
$$

由 Lindeberg 条件先得 $\max_k \sigma_{n,k}^2 \le \varepsilon^2 + \sum_k \mathbb{E}[X_{n,k}^2\mathbf{1}_{\{|X_{n,k}|>\varepsilon\}}]$，取上极限后再令 $\varepsilon\downarrow0$ 即得 $\max_k \sigma_{n,k}^2\to0$。利用 $|\prod a_k - \prod b_k| \le \sum |a_k - b_k|$（$|a_k|,|b_k|\le 1$）对 $k$ 求和并先令 $n \to \infty$ 再令 $\varepsilon \to 0^+$，立证 $\prod_k \varphi_{n,k}(t) \to e^{-t^2/2}$。(2) Berry–Esseen 不等式借 Esseen 平滑引理将分布函数一致距离控制为截断特征函数差积分 $\int_{-T}^T |\varphi_{Z_n}(t) - e^{-t^2/2}|\,|t|^{-1}\,\mathrm{d} t + O(T^{-1})$，取 $T \asymp \sigma^3\sqrt{n}/\rho$ 即得最优阶 $O(n^{-1/2})$（对称 $\pm 1$ 格点分布中阶跃高度恰为 $\Theta(n^{-1/2})$）。(3) 重对数律精确架接于 SLLN（$O(n)$）与 CLT（$O(\sqrt{n})$）之间。以正态情形为例，上界通过沿几何块 $n_k = \lfloor c^k \rfloor$（$c > 1$）对块极大值施以指数尾界与第一 Borel–Cantelli 引理得出；下界通过对稀疏子列独立增量施以第二 Borel–Cantelli 引理导出（正态与一般 $L^2$ 情形亦可借第 3 章布朗嵌入实现）。

### 1.1.3 Cramér 大偏差原理与指数倾移

中心极限定理仅刻画 $S_n - n\mu = O(\sqrt{n})$ 的典型涨落。若询问经验均值 $\bar{X}_n = S_n / n$ 偏离均值 $\mu$ 达 $O(1)$ 常数距离的罕见尾概率 ${\mathbb{P}}(\bar{X}_n \ge a)$（$a > \mu$），其衰减速度由对数矩母函数

$$
\Lambda(\theta) \coloneqq \ln \mathbb{E}\bigl[e^{\theta X_1}\bigr] \in (-\infty, +\infty]
$$

及其 **Legendre–Fenchel 凸共轭速率函数**决定：

$$
I(a) \coloneqq \sup_{\theta \in {\mathbb{R}}} \bigl(\theta a - \Lambda(\theta)\bigr).
$$

由 Hölder 不等式，$\Lambda(\theta)$ 是凸函数；当 $\Lambda(\theta)$ 在区间 $(-\theta_-, \theta_+)$（含 $0$）内有限时，在开区间内无穷次可微，且 $\Lambda'(0) = \mu$、$\Lambda''(\theta) = \operatorname{Var}_{\widetilde{{\mathbb{P}}}_\theta}(X_1) \ge 0$。

> [!IMPORTANT] 定理 1.7（Cramér 大偏差原理（LDP））
> 设 $X_1, X_2, \dots$ 独立同分布，$\mathbb{E}[X_1] = \mu \in {\mathbb{R}}$，且存在 $\theta_+ > 0$ 使 $\Lambda(\theta) < \infty$ 对一切 $\theta \in [0, \theta_+)$ 成立。对任意 $a > \mu$：
>
> 1. **非渐近 Chernoff 上界**：对一切 $n \ge 1$ 有 ${\mathbb{P}}(\bar{X}_n \ge a) \le e^{-n I(a)}$，故 $\limsup_{n\to\infty} \frac{1}{n}\ln {\mathbb{P}}(\bar{X}_n \ge a) \le -I(a)$。
> 2. **指数倾移渐近下界**：若存在 $\theta_a \in (0, \theta_+)$ 使得 $\Lambda'(\theta_a) = a$（此时 $I(a) = \theta_a a - \Lambda(\theta_a)$），则
>
> $$
> \lim_{n\to\infty} \frac{1}{n}\ln {\mathbb{P}}(\bar{X}_n \ge a) = -I(a).
> $$

**证明.** **(1) Chernoff 上界**：对任意 $\theta > 0$，函数 $x \mapsto e^{\theta x}$ 单调递增，由 Markov 不等式与独立性得

$$
{\mathbb{P}}(S_n \ge na) = {\mathbb{P}}\bigl(e^{\theta S_n} \ge e^{n\theta a}\bigr) \le e^{-n\theta a}\mathbb{E}[e^{\theta S_n}] = e^{-n(\theta a - \Lambda(\theta))}.
$$

  当 $\theta=0$ 时上界为 $1$，也成立。当 $\theta < 0$ 时，由 Jensen 不等式 $\Lambda(\theta) \ge \theta \mathbb{E}[X_1] = \theta\mu$，故 $\theta a - \Lambda(\theta) \le \theta(a - \mu) < 0 = 0\cdot a - \Lambda(0)$。因此 $I(a) = \sup_{\theta \in {\mathbb{R}}}(\theta a - \Lambda(\theta)) = \sup_{\theta \ge 0}(\theta a - \Lambda(\theta))$。在上界中对 $\theta \ge 0$ 取下确界即得 ${\mathbb{P}}(\bar{X}_n \ge a) \le e^{-n I(a)}$。

  **(2) 指数倾移（Exponential Tilting）下界**：由于 $\Lambda'(\theta_a) = a > \mu$，$X_1$ 必非几乎必然常值，故在 $(0, \theta_+)$ 上 $\Lambda'' > 0$，$\Lambda'$ 严格递增。任取 $\lambda \in (\theta_a, \theta_+)$，记 $\mu_\lambda \coloneqq \Lambda'(\lambda) > \Lambda'(\theta_a) = a$，并任取 $\nu > \mu_\lambda$。对 $X_1$ 的分布 $F$ 引入**指数倾移测度** $\widetilde{{\mathbb{P}}}_\lambda$：令 $n$ 维联合分布的 Radon–Nikodym 密度为

$$
\frac{\mathrm{d} \widetilde{{\mathbb{P}}}_{\lambda, n}}{\mathrm{d} {\mathbb{P}}_n}(x_1, \dots, x_n)
    \coloneqq \exp\bigl(\lambda(x_1 + \dots + x_n) - n\Lambda(\lambda)\bigr).
$$

  直接验证知在 $\widetilde{{\mathbb{P}}}_{\lambda, n}$ 下，$X_1, \dots, X_n$ 依然独立同分布，且单变量期望恰为 $\widetilde{\mathbb{E}}_\lambda[X_1] = \frac{\mathbb{E}[X_1 e^{\lambda X_1}]}{\mathbb{E}[e^{\lambda X_1}]} = \Lambda'(\lambda) = \mu_\lambda \in (a, \nu)$。反写 Radon–Nikodym 导数 $\frac{\mathrm{d} {\mathbb{P}}_n}{\mathrm{d} \widetilde{{\mathbb{P}}}_{\lambda, n}} = e^{-\lambda S_n + n\Lambda(\lambda)}$，缩窄积分域至 $[na, n\nu]$ 得

$$
\begin{aligned}
{\mathbb{P}}(\bar{X}_n \ge a)
    &\ge {\mathbb{P}}(a \le \bar{X}_n \le \nu)
     = \widetilde{\mathbb{E}}_{\lambda, n}\!\left[e^{-\lambda S_n + n\Lambda(\lambda)} \mathbf{1}_{\{na \le S_n \le n\nu\}}\right] \\
    &\ge e^{-n(\lambda\nu - \Lambda(\lambda))}\,\widetilde{{\mathbb{P}}}_{\lambda, n}\bigl(a \le \bar{X}_n \le \nu\bigr).
\end{aligned}
$$

  由于在倾移测度 $\widetilde{{\mathbb{P}}}_{\lambda, n}$ 下经验均值 $\bar{X}_n$ 的期望是 $\mu_\lambda \in (a, \nu)$，由大数定律立得 $\widetilde{{\mathbb{P}}}_{\lambda, n}(a \le \bar{X}_n \le \nu) \to 1$。两边取 $\frac{1}{n}\ln$ 并令 $n \to \infty$，得

$$
\liminf_{n\to\infty} \frac{1}{n}\ln {\mathbb{P}}(\bar{X}_n \ge a) \ge -\bigl(\lambda\nu - \Lambda(\lambda)\bigr).
$$

  先后令 $\nu \downarrow \mu_\lambda = \Lambda'(\lambda)$ 与 $\lambda \downarrow \theta_a$（利用 $\Lambda, \Lambda'$ 连续性），右端收敛于 $-(\theta_a a - \Lambda(\theta_a)) = -I(a)$。结合上界 (1) 证毕。 $\blacksquare$

Cramér 定理处于大偏差理论的“第一层级”（样本均值）；将其提升至经验测度与连续时间随机路径空间，即得另外两类基本大偏差原理：

> [!IMPORTANT] 命题 1.8（Sanov 经验测度大偏差与 Freidlin–Wentzell 路径大偏差）
> 1. **Sanov 定理**：设 $X_1, X_2, \dots$ 为取值于 Polish 空间 $E$、同分布于 $\mu \in \mathcal{P}(E)$ 的独立随机变量列，定义经验测度 $L_n \coloneqq \frac{1}{n}\sum_{k=1}^n \delta_{X_k} \in \mathcal{P}(E)$。则在弱收敛拓扑下，$\{L_n\}$ 满足大偏差原理，其良速率函数恰为**相对熵**（Kullback–Leibler 散度）：
>
> $$
> I_{\mathrm{Sanov}}(\nu) \coloneqq D_{\mathrm{KL}}(\nu \,\|\, \mu) =
>       \begin{cases}
>         \displaystyle\int_E \ln\!\left(\frac{\mathrm{d}\nu}{\mathrm{d}\mu}\right)\mathrm{d}\nu, & \nu \ll \mu, \\
>         +\infty, & \text{其他}.
>       \end{cases}
> $$
>
>     即对任意闭集 $F \subseteq \mathcal{P}(E)$ 与开集 $G \subseteq \mathcal{P}(E)$ 均有 $\limsup_{n\to\infty} \frac{1}{n}\ln{\mathbb{P}}(L_n \in F) \le -\inf_F I_{\mathrm{Sanov}}$ 及 $\liminf_{n\to\infty} \frac{1}{n}\ln{\mathbb{P}}(L_n \in G) \ge -\inf_G I_{\mathrm{Sanov}}$。特别地，若实随机变量 $X_1$ 几乎必然取值于紧区间 $E = [-M, M]$，则坐标函数在 $E$ 上有界连续，从而均值映射 $\nu \mapsto \int_E x\,\mathrm{d}\nu$ 在 $\mathcal{P}([-M, M])$ 的弱拓扑下连续；借压缩原理将 $L_n$ 映为 $\bar{X}_n = \int_E x\,\mathrm{d} L_n$，立可还原定理 1.7 并得变分恒等式 $I(a) = \inf\bigl\{D_{\mathrm{KL}}(\nu\,\|\,\mu) \;\big|\; \nu \in \mathcal{P}([-M, M]),\; \int_E x\,\mathrm{d}\nu = a\bigr\}$。若 $X_1$ 无界但对每个 $\lambda>0$ 均有 $\mathbb{E} e^{\lambda|X_1|}<\infty$，则可通过截断的指数逼近导出相同结论。
> 2. **Freidlin–Wentzell 小噪声扩散大偏差**：考察第 3 章中的小噪声随机微分方程 $\mathrm{d} X^\varepsilon_t = b(X^\varepsilon_t)\,\mathrm{d} t + \sqrt{\varepsilon}\,\mathrm{d} B_t$（$X^\varepsilon_0 = x_0 \in {\mathbb{R}}^d$，$b$ 全局 Lipschitz）。当 $\varepsilon \to 0^+$ 时，路径 $X^\varepsilon$ 的分布在 $C([0, T]; {\mathbb{R}}^d)$（配一致范数）上以速率 $\varepsilon^{-1}$ 满足大偏差原理，作用量速率函数为
>
> $$
> I_{[0,T]}(\varphi) \coloneqq
>       \begin{cases}
>         \displaystyle\frac{1}{2}\int_0^T \bigl|\dot{\varphi}(t) - b(\varphi(t))\bigr|^2\,\mathrm{d} t, & \varphi \in H^1,\; \varphi(0) = x_0, \\
>         +\infty, & \text{其他}.
>       \end{cases}
> $$
>
>     特别地，对梯度势阱系统 $b(x) = -\nabla V(x)$，设 $D$ 为以严格局部极小点 $x_{\min}$ 为唯一平衡点且边界满足向内漂移 $-\nabla V \cdot \nu < 0$ 的有界光滑吸引子域，记势垒高度 $\Delta V \coloneqq \min_{y \in \partial D} V(y) - V(x_{\min})$，则从 $x_{\min}$ 出发的轨道首出 $D$ 的时间 $\tau^\varepsilon \coloneqq \inf\{t \ge 0 \mid X^\varepsilon_t \notin D\}$ 满足经典的 Arrhenius–Kramers 指数律：
>
> $$
> \lim_{\varepsilon\to 0^+} \varepsilon\ln\mathbb{E}[\tau^\varepsilon]
>       = \inf\bigl\{I_{[0,T]}(\varphi) \;\big|\; T > 0,\; \varphi(0) = x_{\min},\; \varphi(T) \in \partial D\bigr\}
>       = 2\Delta V.
> $$

> [!WARNING] 重尾分布下的大偏差失效与稳定极限
> 对 **Pareto 分布**（${\mathbb{P}}(X_1>x)=x^{-\alpha}$，$x\ge1$），一切 $\theta>0$ 均有 $\Lambda(\theta)=+\infty$。当 $\alpha>1$ 时均值 $\mu$ 有限，对每个固定的 $a>\mu$，$I(a)=0$，右尾大偏离由**单一极端大跳**主导：${\mathbb{P}}(\bar X_n\ge a)\sim n{\mathbb{P}}(X_1\ge n(a-\mu))=n^{1-\alpha}(a-\mu)^{-\alpha}$。当 $0<\alpha<2$ 时，部分和经适当中心化和归一化后收敛到第 1.3 节的 $\alpha$-稳定分布。标准 Cauchy 分布也没有正指数矩，但它没有均值，且 $\bar X_n$ 对每个 $n$ 都服从同一标准 Cauchy 分布。

## 1.2 保测动力系统与遍历定理

### 1.2.1 Poincaré 复现、遍历性与 Birkhoff 逐点遍历定理

当随机观察序列 $X_k = f(T^k x)$ 由确定性动力系统的轨道迭代产生时，一般不预设独立性，若 $T$ 保测且初始点按不变测度抽取，则序列具有**平稳性**。设 $(X, \mathcal{B}, \mu)$ 为概率空间。可测映射 $T : X \to X$ 称为**保测变换**（measure-preserving），若对一切 $A \in \mathcal{B}$ 有 $\mu(T^{-1}A) = \mu(A)$；称四元组 $(X, \mathcal{B}, \mu, T)$ 为**保测动力系统**。

> [!IMPORTANT] 定理 1.9（Poincaré 复现定理）
> 设 $(X, \mathcal{B}, \mu, T)$ 为有限保测系统（$\mu(X) < \infty$），$A \in \mathcal{B}$ 满足 $\mu(A) > 0$。则对 $\mu$-几乎所有点 $x \in A$，轨道 $\{T^n x\}_{n=1}^\infty$ 均会**无穷多次**返回集合 $A$。

**证明.** 考察在 $A$ 中永不再返的子集 $B \coloneqq A \setminus \bigcup_{k=1}^\infty T^{-k} A = \{x \in A \mid \forall k \ge 1,\; T^k x \notin A\}$。我们断言原像族 $\{T^{-n} B\}_{n=0}^\infty$ 两两不交：若存在 $0 \le m < n$ 与 $x \in T^{-m} B \cap T^{-n} B$，则 $y \coloneqq T^m x \in B \subseteq A$ 同时满足 $T^{n-m} y = T^n x \in B \subseteq A$，与 $y \in B$ 的永不再返定义矛盾。由保测性与可数可加性，

$$
\sum_{n=0}^\infty \mu(B) = \sum_{n=0}^\infty \mu(T^{-n}B) = \mu\!\left(\bigsqcup_{n=0}^\infty T^{-n} B\right) \le \mu(X) < \infty,
$$

  迫使 $\mu(B) = 0$。从而几乎所有 $x \in A$ 至少返回 $A$ 一次。将此结论应用于保测映射 $T^m$（$m = 1, 2, \dots$），记 $N_m = \{x \in A \mid \forall j \ge 1,\; T^{mj}x \notin A\}$，则 $\mu(N_m) = 0$；取可数并 $N = \bigcup_{m=1}^\infty N_m$ 仍有 $\mu(N) = 0$，且任意 $x \in A \setminus N$ 必无穷多次返回 $A$。 $\blacksquare$

> [!NOTE] 定义 1.10（不变 $\sigma$-代数与遍历性）
> 集合 $A \in \mathcal{B}$ 称为 **$T$-不变集**，若 $T^{-1}A = A$（全体不变集构成子 $\sigma$-代数 $\mathcal{I} \subseteq \mathcal{B}$）。称保测系统 $(X, \mathcal{B}, \mu, T)$ 是**遍历的**（ergodic），若任意不变集 $A \in \mathcal{I}$ 皆满足 $\mu(A) = 0$ 或 $\mu(A) = 1$（等价地，任何 $T$-不变可测函数 $f \circ T = f$ 几乎处处为常数）。

遍历性是动力系统的“不可约性”：系统无法拆成两块互不往来的正测度相空间。呼应卷三第 14 章的光滑动力系统，圆周 ${\mathbb{T}} = {\mathbb{R}}/{\mathbb{Z}}$ 上的**无理旋转** $T_\alpha(x) = (x + \alpha) \bmod 1$（$\alpha \notin {\mathbb{Q}}$）与二维环面 ${\mathbb{T}}^2$ 上的双曲 **Arnold 猫映射** $T(x,y) = (2x+y, x+y) \bmod 1$ 均为经典遍历系统；前者仅遍历而不混合，后者对 Hölder 连续观测量的相关性呈指数衰减（见习题 1.4 与 1.6）。

记第 $n$ 阶 Birkhoff 时间平均算子 $A_n f(x) \coloneqq \frac{1}{n}\sum_{k=0}^{n-1} f(T^k x)$。我们先在 Hilbert 空间中用卷三第 12 章的正交分解建立 $L^2$ 均方遍历定理，再借助极大遍历引理证明逐点收敛。

> [!IMPORTANT] 定理 1.11（von Neumann $L^2$ 平均遍历定理）
> 设 $(X, \mathcal{B}, \mu, T)$ 为保测概率系统，在 $\mathcal{H} \coloneqq L^2(X, \mu)$ 上定义 Koopman 算子 $(Uf)(x) \coloneqq f(Tx)$，记不变子空间 $\mathcal{H}_{\mathrm{inv}} \coloneqq \{f \in \mathcal{H} \mid Uf = f\}$，并记 $P_{\mathrm{inv}}$ 为 $\mathcal{H}$ 到闭子空间 $\mathcal{H}_{\mathrm{inv}}$ 的正交投影。则对任意 $f \in L^2(X, \mu)$，
>
> $$
> \lim_{n\to\infty} \left\|\frac{1}{n}\sum_{k=0}^{n-1} f \circ T^k - P_{\mathrm{inv}} f\right\|_{L^2(\mu)} = 0.
> $$

**证明.** 因 $T$ 保测，$U$ 是等距算子：$\|Uf\|_2 = \|f\|_2$，故 $\|U\| = 1$ 且 $U^* U = I$。先证关键恒等式 $\ker(I - U) = \ker(I - U^*)$：

- 若 $Uf = f$，则对任意 $g \in \mathcal{H}$ 有 $\langle g, U^* f \rangle = \langle Ug, f \rangle = \langle Ug, Uf \rangle = \langle g, f \rangle$，故 $U^* f = f$；
- 若 $U^* f = f$，则 $\|Uf - f\|_2^2 = \|Uf\|_2^2 - 2\operatorname{Re}\langle Uf, f\rangle + \|f\|_2^2 = 2\|f\|_2^2 - 2\operatorname{Re}\langle f, U^* f\rangle = 0$，故 $Uf = f$。

  由卷三第 12 章 Hilbert 空间正交补定理，有 $\operatorname{im}(I - U)^\perp = \ker(I - U^*) = \ker(I - U) = \mathcal{H}_{\mathrm{inv}}$，因此得正交直和分解

$$
\mathcal{H} = \mathcal{H}_{\mathrm{inv}} \oplus \overline{\operatorname{im}(I - U)}.
$$

  记 $A_n = \frac{1}{n}\sum_{k=0}^{n-1} U^k$，显然 $\|A_n\| \le 1$。对任意 $h \in \mathcal{H}_{\mathrm{inv}}$，有 $A_n h = h = P_{\mathrm{inv}} h$；对任意上边界元 $g - Ug \in \operatorname{im}(I - U)$，伸缩求和立得

$$
\|A_n(g - Ug)\|_2 = \frac{1}{n}\|g - U^n g\|_2 \le \frac{2}{n}\|g\|_2 \xrightarrow{n\to\infty} 0.
$$

  因为 $\|A_n\| \le 1$ 一致有界，线性子空间 $\{f \in \mathcal{H} \mid A_n f \to P_{\mathrm{inv}} f\}$ 在 $\mathcal{H}$ 中闭，且已包含稠密直和 $\mathcal{H}_{\mathrm{inv}} \oplus \operatorname{im}(I - U)$，故等于整个 $\mathcal{H}$。 $\blacksquare$

要将 $L^2$ 收敛加强为 $L^1$ 函数的**几乎处处逐点收敛**，关键工具是如下极大遍历引理：

> [!IMPORTANT] 引理 1.12（Garsia 极大遍历引理）
> 设 $f \in L^1(X, \mu)$ 为实值函数，定义部分和 $S_0 f \equiv 0$、$S_k f \coloneqq \sum_{j=0}^{k-1} f \circ T^j$（$k \ge 1$），以及非负极大函数 $M_n f \coloneqq \max_{0 \le k \le n} S_k f$。记事件 $E_n \coloneqq \{x \in X \mid \max_{1 \le k \le n} S_k f(x) > 0\}$。则
>
> $$
> \int_{E_n} f\,\mathrm{d}\mu \ge 0.
> $$

**证明.** 对每个 $0 \le j \le n-1$ 与任意 $x \in X$，因 $M_n f(Tx) \ge S_j f(Tx)$，两端加上 $f(x)$ 得

$$
f(x) + M_n f(Tx) \ge f(x) + S_j f(Tx) = S_{j+1} f(x).
$$

  对 $j = 0, \dots, n-1$ 取极大，即对一切 $x \in X$ 有 $\max_{1 \le k \le n} S_k f(x) \le f(x) + M_n f(Tx)$。注意到在 $E_n$ 上 $\max_{1 \le k \le n} S_k f = M_n f$，而在 $E_n^c$ 上 $M_n f = 0$，且处处 $M_n f \circ T \ge 0$。在 $E_n$ 上积分并利用 $T$ 的保测性：

$$
\begin{aligned}
\int_{E_n} f\,\mathrm{d}\mu
    &\ge \int_{E_n} M_n f\,\mathrm{d}\mu - \int_{E_n} (M_n f \circ T)\,\mathrm{d}\mu \\
    &\ge \int_X M_n f\,\mathrm{d}\mu - \int_X (M_n f \circ T)\,\mathrm{d}\mu = 0.
\end{aligned}
$$ $\blacksquare$

> [!IMPORTANT] 定理 1.13（Birkhoff 逐点遍历定理）
> 设 $(X, \mathcal{B}, \mu, T)$ 为保测概率系统，$f \in L^1(X, \mu)$。则时间平均 $A_n f(x) = \frac{1}{n}\sum_{k=0}^{n-1} f(T^k x)$ 当 $n \to \infty$ 时几乎处处（且在 $L^1(\mu)$ 中）收敛于某个 $T$-不变的可积函数 $\bar{f} \in L^1(X, \mu)$，满足对一切 $A \in \mathcal{I}$ 有 $\int_A \bar{f}\,\mathrm{d}\mu = \int_A f\,\mathrm{d}\mu$（即下章的条件期望 $\bar{f} = \mathbb{E}[f \mid \mathcal{I}]$）。特别地，若 $T$ 遍历，则
>
> $$
> \lim_{n\to\infty} \frac{1}{n}\sum_{k=0}^{n-1} f(T^k x) = \int_X f\,\mathrm{d}\mu \qquad \mu\text{-a.e.}
> $$

**证明.** 不妨设 $f$ 取实值（复值情形分实部与虚部处理）。令 $\underline{f}(x) \coloneqq \liminf_{n\to\infty} A_n f(x)$ 与 $\overline{f}(x) \coloneqq \limsup_{n\to\infty} A_n f(x)$。由关系式 $\frac{n+1}{n} A_{n+1} f(x) = \frac{1}{n}f(x) + A_n f(Tx)$ 立知 $\underline{f} \circ T = \underline{f}$ 且 $\overline{f} \circ T = \overline{f}$，故二者均 $\mathcal{I}$-可测。

  **第一步：证明几乎处处收敛（$\underline{f} = \overline{f}$ a.e.）。** 对任意有理数对 $\alpha < \beta$，考察 $T$-不变集 $D_{\alpha,\beta} \coloneqq \{x \in X \mid \underline{f}(x) < \alpha < \beta < \overline{f}(x)\} \in \mathcal{I}$。若 $\mu(D_{\alpha,\beta}) > 0$，将保测系统限制到不变子空间 $D_{\alpha,\beta}$ 上，对函数 $g \coloneqq f - \beta$ 应用极大遍历引理（引理 1.12）：记 $E_n = \{x \in D_{\alpha,\beta} \mid \max_{1\le k \le n} S_k(f - \beta)(x) > 0\}$，则 $\int_{E_n}(f - \beta)\,\mathrm{d}\mu \ge 0$。然而对任意 $x \in D_{\alpha,\beta}$，因 $\overline{f}(x) > \beta$，必存在 $k \ge 1$ 使 $A_k f(x) > \beta \iff S_k(f - \beta)(x) > 0$，故 $E_n \uparrow D_{\alpha,\beta}$。由控制收敛定理得

$$
\int_{D_{\alpha,\beta}} (f - \beta)\,\mathrm{d}\mu = \lim_{n\to\infty} \int_{E_n}(f - \beta)\,\mathrm{d}\mu \ge 0.
$$

  完全对称地，对 $\alpha - f$ 应用极大遍历引理得 $\int_{D_{\alpha,\beta}}(\alpha - f)\,\mathrm{d}\mu \ge 0$。两式相加立得 $(\alpha - \beta)\mu(D_{\alpha,\beta}) \ge 0$，与 $\alpha < \beta$ 及 $\mu(D_{\alpha,\beta}) > 0$ 矛盾。因此 $\mu(D_{\alpha,\beta}) = 0$。对全体有理对 $\alpha < \beta$ 取可数并，知 $\bar{f} \coloneqq \lim_{n\to\infty} A_n f$ 几乎处处存在。

  **第二步：可积性、$L^1$ 收敛与极限辨识。** 由 Fatou 引理与保测性，$\int_X |\bar{f}|\,\mathrm{d}\mu \le \liminf_{n\to\infty} \int_X |A_n f|\,\mathrm{d}\mu \le \int_X |f|\,\mathrm{d}\mu < \infty$，故 $\bar{f} \in L^1$ 且几乎处处有限。对任意有界函数 $h \in L^\infty \subset L^2$，由控制收敛得 $\|A_n h - \bar{h}\|_1 \to 0$；对一般 $f \in L^1$ 任取 $\varepsilon > 0$ 及 $h \in L^\infty$ 使 $\|f - h\|_1 < \varepsilon/3$，因 $\|A_n(f - h)\|_1 \le \|f - h\|_1$ 且 $\|\bar{f} - \bar{h}\|_1 \le \|f - h\|_1$，三角不等式立得 $\|A_n f - \bar{f}\|_1 \to 0$。于是对任意不变集 $A \in \mathcal{I}$，$\int_A \bar{f}\,\mathrm{d}\mu = \lim_{n\to\infty}\int_A A_n f\,\mathrm{d}\mu = \int_A f\,\mathrm{d}\mu$。当 $T$ 遍历时，不变函数 $\bar{f}$ 几乎处处为常数，取 $A = X$ 即得 $\bar{f} \equiv \int_X f\,\mathrm{d}\mu$ a.e.。 $\blacksquare$

### 1.2.2 Kolmogorov–Sinai 测度熵、Shannon–McMillan–Breiman 与变分原理

两个保测动力系统 $(X, \mathcal{B}, \mu, T)$ 与 $(Y, \mathcal{C}, \nu, S)$ 称为**测度同构**，若去掉零测集后存在双可测保测双射 $\Phi$ 使 $\Phi \circ T = S \circ \Phi$。早期遍历论中，Koopman 算子谱无法区分所有具有相同可数 Lebesgue 谱的 Bernoulli 移位（例如 $B(1/2, 1/2)$ 与 $B(1/3, 1/3, 1/3)$）。Kolmogorov 与 Sinai 将信息论的 Shannon 熵引入保测系统，构造出精细的测度同构不变量——**测度熵**，并与卷三第 14 章的拓扑熵构成精确对偶。

> [!NOTE] 定义 1.14（划分熵与 Kolmogorov–Sinai 测度熵）
> 设 $(X, \mathcal{B}, \mu, T)$ 为保测概率系统。对有限可测划分 $\alpha = \{A_1, \dots, A_r\}$（$A_i$ 两两不交且并集为 $X$），定义**信息函数**与 **Shannon 划分熵**（约定 $0\ln 0 \coloneqq 0$）：
>
> $$
> I_\mu(\alpha)(x) \coloneqq -\sum_{i=1}^{r} \mathbf{1}_{A_i}(x)\ln\mu(A_i), \qquad
>     H_\mu(\alpha) \coloneqq -\sum_{i=1}^{r} \mu(A_i)\ln\mu(A_i).
> $$
>
>   对两个有限划分 $\alpha, \beta$，记其公共细化 $\alpha \vee \beta \coloneqq \{A \cap B \mid A \in \alpha,\; B \in \beta\}$ 及条件熵 $H_\mu(\alpha \mid \beta) \coloneqq H_\mu(\alpha \vee \beta) - H_\mu(\beta) \ge 0$。令 $n$-步动态细化 $\alpha_0^{n-1} \coloneqq \bigvee_{k=0}^{n-1} T^{-k}\alpha$。由条件熵次可加性与保测性，数列 $a_n \coloneqq H_\mu(\alpha_0^{n-1})$ 满足次可加不等式
>
> $$
> \begin{aligned}
> a_{m+n} &= H_\mu(\alpha_0^{m-1} \vee T^{-m}\alpha_0^{n-1}) \\
>     &\le H_\mu(\alpha_0^{m-1}) + H_\mu(T^{-m}\alpha_0^{n-1}) = a_m + a_n.
> \end{aligned}
> $$
>
>   由 Fekete 次可加引理，划分 $\alpha$ 的**熵率**极限存在：
>
> $$
> \begin{aligned}
> h_\mu(T, \alpha) &\coloneqq \lim_{n \to \infty} \frac{1}{n} H_\mu\!\left(\bigvee_{k=0}^{n-1} T^{-k}\alpha\right) \\
>     &= \inf_{n \ge 1} \frac{1}{n} H_\mu(\alpha_0^{n-1}).
> \end{aligned}
> $$
>
>   定义保测系统 $(X, \mathcal{B}, \mu, T)$ 的 **Kolmogorov–Sinai 测度熵**（metric entropy）为对全体有限可测划分取上确界：
>
> $$
> h_\mu(T) \coloneqq \sup_{\alpha \text{ 有限可测划分}} h_\mu(T, \alpha) \in [0, +\infty].
> $$

显然 $h_\mu(T)$ 仅依赖系统的测度结构，因而是严格的**测度同构不变量**，且满足幂律 $h_\mu(T^k) = k\,h_\mu(T)$（$k \ge 1$，可逆时 $h_\mu(T^{-1}) = h_\mu(T)$）。以下三大核心定理分别解决了测度熵的计算、逐点概率意义以及与卷三第 14 章拓扑熵的精确衔接：

> [!IMPORTANT] 定理 1.15（Kolmogorov–Sinai 生成元定理、Shannon–McMillan–Breiman 与变分原理）
> 1. **Kolmogorov–Sinai 生成元定理**：若有限可测划分 $\alpha$ 为**单侧生成划分**，即 $\sigma\bigl(\bigcup_{k=0}^\infty T^{-k}\alpha\bigr) = \mathcal{B}$（在忽略零测集意义下；当 $T$ 可逆时允许双侧生成 $\sigma(\bigcup_{k \in {\mathbb{Z}}} T^{-k}\alpha) = \mathcal{B}$），则无需遍历全部划分即可直接算得
>
> $$
> h_\mu(T) = h_\mu(T, \alpha).
> $$
> 2. **Shannon–McMillan–Breiman 定理（渐近均分性 AEP）**：若 $(X, \mathcal{B}, \mu, T)$ 遍历且 $\alpha$ 为有限可测划分，记 $\alpha_0^{n-1}(x)$ 为 $\alpha_0^{n-1}$ 中包含 $x$ 的唯一原子块，则
>
> $$
> \lim_{n \to \infty} -\frac{1}{n}\ln \mu\bigl(\alpha_0^{n-1}(x)\bigr) = h_\mu(T, \alpha)
> $$
>
>     在 $\mu$-a.e. 及 $L^1(\mu)$ 意义下成立。
> 3. **变分原理（衔接卷三第 14 章拓扑熵）**：设 $(X, d)$ 为紧致度量空间，$T : X \to X$ 为连续映射，记 $\mathcal{M}_T(X)$ 为全体 $T$-不变 Borel 概率测度之集。则卷三第 14 章定义的 Bowen–Dinaburg 拓扑熵等于全体不变测度熵的上确界：
>
> $$
> h_{\mathrm{top}}(T) = \sup_{\mu \in \mathcal{M}_T(X)} h_\mu(T).
> $$

**(1) 完整证明与 (2)–(3) 机制说明.** **(1)** 只需对任意有限可测划分 $\beta$ 证明 $h_\mu(T, \beta) \le h_\mu(T, \alpha)$。先证单侧生成情形：对任意固定正整数 $m$ 与 $n \ge 1$，由细化单调性与条件熵链式法则（注意到 $T$ 保测）：

$$
\begin{aligned}
H_\mu(\beta_0^{n-1})
    &\le H_\mu(\beta_0^{n-1} \vee \alpha_0^{n+m-1}) \\
    &= H_\mu(\alpha_0^{n+m-1}) + H_\mu(\beta_0^{n-1} \mid \alpha_0^{n+m-1}) \\
    &\le H_\mu(\alpha_0^{n+m-1}) + \sum_{k=0}^{n-1} H_\mu(T^{-k}\beta \mid T^{-k}\alpha_0^{m-1}) \\
    &= H_\mu(\alpha_0^{n+m-1}) + n\, H_\mu(\beta \mid \alpha_0^{m-1}).
\end{aligned}
$$

  两边同除以 $n$ 并令 $n \to \infty$，得 $h_\mu(T, \beta) \le h_\mu(T, \alpha) + H_\mu(\beta \mid \alpha_0^{m-1})$。因单侧递增子 $\sigma$-代数满足 $\sigma(\alpha_0^{m-1}) \uparrow \mathcal{B}$，由第 2 章鞅收敛定理知 $\beta$ 中每个原子均可由 $\sigma(\alpha_0^{m-1})$ 中集合以任意小对称差逼近，从而 $\lim_{m\to\infty} H_\mu(\beta \mid \alpha_0^{m-1}) = 0$，即证 $h_\mu(T, \beta) \le h_\mu(T, \alpha)$。当 $T$ 可逆且 $\alpha$ 仅满足双侧生成 $\sigma(\bigcup_{k \in {\mathbb{Z}}} T^{-k}\alpha) = \mathcal{B}$ 时，将上述辅助细化替换为双侧划分 $\alpha_{-m}^{n+m-1} \coloneqq \bigvee_{k=-m}^{n+m-1} T^{-k}\alpha$：因为对每个 $0 \le k \le n - 1$ 均有 $T^{-k}\alpha_{-m}^{m} = \alpha_{k-m}^{k+m}$ 粗于 $\alpha_{-m}^{n+m-1}$，且由 $T^{-m}$ 保测平移得 $H_\mu(\alpha_{-m}^{n+m-1}) = H_\mu(\alpha_0^{n+2m-1})$，同样链式法则给出

$$
H_\mu(\beta_0^{n-1}) \le H_\mu(\alpha_0^{n+2m-1}) + n\,H_\mu(\beta \mid \alpha_{-m}^{m}).
$$

  两边同除以 $n$ 并先后令 $n \to \infty$ 与 $m \to \infty$，利用 $\sigma(\alpha_{-m}^{m}) \uparrow \mathcal{B}$ 与 $\lim_{m\to\infty} H_\mu(\beta \mid \alpha_{-m}^{m}) = 0$，亦得 $h_\mu(T, \beta) \le h_\mu(T, \alpha)$。

  **(2)–(3) 机制**：在 (2) 中，分解 $-\ln\mu(\alpha_0^{n-1}(x)) = \sum_{k=0}^{n-1} I_\mu(\alpha \mid \alpha_1^{n-1-k})(T^k x)$，记 $g_m=I_\mu(\alpha\mid\alpha_1^m)$（$m=0$ 时不加条件）。由鞅收敛，$g_m$ 几乎处处趋于 $g(x) \coloneqq I_\mu(\alpha \mid \bigvee_{j=1}^\infty T^{-j}\alpha)(x)$。对每个原子 $A$，按 $\mu(A\mid\alpha_1^m)$ 首次低于 $e^{-t}$ 的时刻分组，可得 $\mu(A\cap\{\sup_m g_m>t\})\le e^{-t}$，故 $\sup_m g_m$ 可积。将各项换成 $g(T^k x)$ 时，除末尾固定的 $M$ 项外，平均误差由 $\sup_{m\ge M}|g_m-g|$ 的遍历平均控制。先用 Birkhoff 遍历定理，再令 $M\to\infty$ 并用控制收敛，即得原平均收敛于 $\int g\,\mathrm{d}\mu = h_\mu(T, \alpha)$；它表明绝大多数概率质量均匀集中在约 $e^{n h_\mu(T, \alpha)}$ 个典型长度-$n$ 符号轨上（与卷九第 17 章无损信源编码定理同源）。在 (3) 中，上界 $h_\mu(T) \le h_{\mathrm{top}}(T)$ 须通过紧内逼近、开覆盖与迭代幂次消去常数误差获得：对任意有限可测划分 $\alpha$，用两两不交的紧子集从内部逼近各原子，得到与 $\alpha$ 条件熵差任意小的划分 $\beta = \{K_0, K_1, \dots, K_r\}$ 及相应开覆盖 $\mathcal{U} = \{K_0 \cup K_i\}_{i=1}^r$；因 $\mathcal{U}$ 的每个成员仅与 $\beta$ 中两个原子相交，取小于 $\mathcal{U}$ 之 Lebesgue 数一半的 $\delta > 0$，由极大 $(n, \delta)$-分离集覆盖全空间可知 $\beta_0^{n-1}$ 的非空原子数至多为 $2^n s(n, \delta)$，从而导出 $h_\mu(T) \le h_{\mathrm{top}}(T) + \ln 2$；再将此估计施于幂映射 $T^m$ 并利用 $h_\mu(T^m) = m h_\mu(T)$ 与 $h_{\mathrm{top}}(T^m) = m h_{\mathrm{top}}(T)$ 令 $m \to \infty$，即消去常数 $\ln 2$。反之，逼近上确界的不变测度则沿极大 $(n, \varepsilon)$-分离集构造经验平均测度的弱$^*$ 聚点（Krylov–Bogolyubov 构造）获得。 $\blacksquare$

直接应用定理 1.15 可检视三类典范系统：(i) 对概率向量 $(p_1, \dots, p_r)$ 驱动的 Bernoulli 移位 $\sigma$，第 $0$ 坐标划分 $\alpha$ 是生成划分且各步独立，故 $h_\mu(\sigma) = -\sum_{i=1}^r p_i\ln p_i$——由此严格证明 $B(1/2, 1/2)$（熵 $\ln 2$）与 $B(1/3, 1/3, 1/3)$（熵 $\ln 3$）绝不同构，且均匀测度唯一取达拓扑熵 $\ln r$；(ii) 圆周无理旋转 $T_\alpha$ 是等距映射，固定尺度下的最大分离集基数不随迭代长度变化，故 $h_\mu(T_\alpha) = h_{\mathrm{top}}(T_\alpha) = 0$；(iii) 卷三第 14 章卷三第 14.3 节 Arnold 猫映射例 中的二维环面 Arnold 猫映射 $f_A$ 在 Lebesgue 测度 $\lambda$ 下满足 Pesin 熵公式，其测度熵恰等于正 Lyapunov 指数 $h_\lambda(f_A) = \ln\frac{3+\sqrt{5}}{2} = h_{\mathrm{top}}(f_A)$。

## 1.3 Markov 转移半群、Feller 生成元与 Lévy–Khintchine 分解

### 1.3.1 离散与连续时间 Markov 链基础：常返性、平稳分布与遍历收敛

在进入一般状态空间的 Feller 算子半群之前，先在可数状态空间 $S$ 上建立**离散时间 Markov 链**（DTMC）与**连续时间 Markov 链**（CTMC）的完整结构理论。

设 $S$ 为有限或可数离散集，矩阵 $P = (p_{ij})_{i,j \in S}$ 满足 $p_{ij} \ge 0$ 与 $\sum_{j \in S} p_{ij} = 1$（称**随机矩阵**）。称离散过程 $(X_n)_{n \ge 0}$ 为转移矩阵为 $P$ 的时间齐次 Markov 链，若对一切 $n \ge 0$ 与状态 $i_0, \dots, i_{n+1} \in S$ 均有 ${\mathbb{P}}(X_{n+1} = i_{n+1} \mid X_0 = i_0, \dots, X_n = i_n) = p_{i_n, i_{n+1}}$。记 $n$-步转移概率 $p_{ij}^{(n)} \coloneqq {\mathbb{P}}(X_n = j \mid X_0 = i) = (P^n)_{ij}$，由全概率公式即得 **Chapman–Kolmogorov 方程**：

$$
p_{ij}^{(m+n)} = \sum_{k \in S} p_{ik}^{(m)}\,p_{kj}^{(n)} \qquad (\forall m, n \ge 0).
$$

若存在 $n \ge 0$ 使 $p_{ij}^{(n)} > 0$，称状态 $j$ 从 $i$ **可达**（记作 $i \to j$）；若 $i \to j$ 且 $j \to i$，称 $i, j$ **互通**（记作 $i \leftrightarrow j$）。互通关系将 $S$ 划分为等价类，称为**互通类**（communicating classes）；若整个 $S$ 仅含单一互通类，称该链**不可约**（irreducible）。定义状态 $i$ 的**周期**（period）为 $d(i) \coloneqq \gcd\{n \ge 1 \mid p_{ii}^{(n)} > 0\}$；同一互通类内所有状态共享相同周期，若 $d(i) = 1$ 则称其**非周期**（aperiodic）。

进一步引入首次返回时刻 $T_i^+ \coloneqq \inf\{n \ge 1 \mid X_n = i\}$ 与返回概率 $f_{ii} \coloneqq {\mathbb{P}}_i(T_i^+ < \infty)$（${\mathbb{P}}_i$ 表示从 $X_0 = i$ 出发的测度）。称状态 $i$ 为**常返的**（recurrent）若 $f_{ii} = 1$，为**非常返的**（transient）若 $f_{ii} < 1$。在常返状态中，若平均返回时间有限（$\mathbb{E}_i[T_i^+] < \infty$）则称为**正常返**（positive recurrent），若 $\mathbb{E}_i[T_i^+] = \infty$ 则称为**零常返**（null recurrent）。

> [!IMPORTANT] 定理 1.16（Markov 链常返判准、平稳分布与遍历收敛定理）
> 设 $(X_n)_{n \ge 0}$ 为可数状态空间 $S$ 上转移矩阵为 $P$ 的 Markov 链。
>
> 1. **Green 级数常返判准**：记总访问次数 $N_i \coloneqq \sum_{n=0}^\infty \mathbf{1}_{\{X_n = i\}}$。状态 $i$ 常返当且仅当 $\sum_{n=0}^\infty p_{ii}^{(n)} = \infty$（且非常返时 $\mathbb{E}_i[N_i] = \frac{1}{1 - f_{ii}} < \infty$）。常返性、非常返性与正常返性均为**类性质**（互通类内一致成立）。
> 2. **平稳分布的存在唯一性**：设链不可约。则存在**平稳概率分布**（stationary distribution）$\pi = (\pi_i)_{i \in S}$（即 $\pi_i \ge 0,\, \sum_{i\in S}\pi_i = 1$ 且 $\pi P = \pi$），当且仅当链中所有状态均**正常返**；此时 $\pi$ 唯一且满足
>
> $$
> \pi_i = \frac{1}{\mathbb{E}_i[T_i^+]} > 0 \qquad (\forall i \in S).
> $$
>
>     特别地，若概率向量 $\pi$ 满足**细致平衡条件**（detailed balance）$\pi_i p_{ij} = \pi_j p_{ji}$（$\forall i, j \in S$），则链关于 $\pi$ 时间可逆且 $\pi$ 自动为平稳分布。
> 3. **遍历收敛定理**：若链不可约、正常返且**非周期**，则对任意初始状态 $i \in S$，$n$-步分布按总变差距离收敛于唯一平稳分布 $\pi$：
>
> $$
> \lim_{n \to \infty} \bigl\|p_{i\cdot}^{(n)} - \pi\bigr\|_{\mathrm{TV}}
>       \coloneqq \lim_{n \to \infty} \frac{1}{2}\sum_{j \in S} \bigl|p_{ij}^{(n)} - \pi_j\bigr| = 0.
> $$

**(1) 完整证明与 (2)–(3) 耦合证明要点.** **(1)** 记第 $k$ 次返回 $i$ 的时刻为 $T_i^{(k)}$。在离散时间强 Markov 性下，每次抵达 $i$ 后未来独立且同分布地以概率 $f_{ii}$ 再次返回，故 ${\mathbb{P}}_i(N_i \ge k + 1) = {\mathbb{P}}_i(T_i^{(k)} < \infty) = f_{ii}^k$（$k \ge 0$）。由 Tonelli 定理交换求和与期望：

$$
\begin{aligned}
\sum_{n=0}^{\infty} p_{ii}^{(n)} &= \mathbb{E}_i[N_i] \\
    &= \sum_{k=0}^{\infty} {\mathbb{P}}_i(N_i \ge k + 1) = \sum_{k=0}^{\infty} f_{ii}^k.
\end{aligned}
$$

  右端级数发散当且仅当 $f_{ii} = 1$（即常返），收敛时和恰为 $(1 - f_{ii})^{-1}$。若 $i \leftrightarrow j$，取 $r, s \ge 0$ 使 $p_{ij}^{(r)} > 0,\; p_{ji}^{(s)} > 0$，则由 Chapman–Kolmogorov 不等式 $p_{jj}^{(n+r+s)} \ge p_{ji}^{(s)} p_{ii}^{(n)} p_{ij}^{(r)}$，故级数敛散性在互通类内一致。

  **(2)–(3) 要点**：在不可约常返链中，固定参考态 $i_0$，定义一轮游程中访问状态 $j$ 的期望次数 $\mu_j \coloneqq \mathbb{E}_{i_0}\bigl[\sum_{n=0}^{T_{i_0}^+ - 1} \mathbf{1}_{\{X_n = j\}}\bigr]$。直接按一步分解验证知 $\mu = (\mu_j)$ 恒满足 $\mu P = \mu$（唯一不变测度，差一常数倍），其总质量为 $\sum_{j \in S} \mu_j = \mathbb{E}_{i_0}[T_{i_0}^+]$。故可归一化为概率分布 $\pi_j = \mu_j / \mathbb{E}_{i_0}[T_{i_0}^+]$ 当且仅当 $\mathbb{E}_{i_0}[T_{i_0}^+] < \infty$（正常返），取 $j = i_0$（$\mu_{i_0} = 1$）立得 $\pi_{i_0} = 1/\mathbb{E}_{i_0}[T_{i_0}^+]$。对于 (3)，采用 Doeblin **耦合技巧**（coupling）：在乘积空间上独立运行两条同转移矩阵的链 $(X_n, Y_n)$，分别以 $X_0 = i$ 与 $Y_0 \sim \pi$ 出发，记首次相遇停时 $\tau \coloneqq \inf\{n \ge 0 \mid X_n = Y_n\}$。由不可约性与非周期性，乘积链亦不可约且正常返（以 $\pi \otimes \pi$ 为平稳分布），故 ${\mathbb{P}}(\tau < \infty) = 1$。自 $\tau$ 之后令两条链粘合同步，由于 $Y_n \sim \pi$ 恒成立，耦合不等式立得 $\|p_{i\cdot}^{(n)} - \pi\|_{\mathrm{TV}} \le {\mathbb{P}}(X_n \neq Y_n) \le {\mathbb{P}}(\tau > n) \to 0$。 $\blacksquare$

由定理 1.16(1) 立得经典的 **Pólya 随机游走维数定理**：${\mathbb{Z}}^d$ 上简单对称随机游走由 Stirling 公式有 $p_{00}^{(2n)} \asymp n^{-d/2}$，级数 $\sum n^{-d/2}$ 在 $d = 1, 2$ 发散而在 $d \ge 3$ 收敛，故简单对称随机游走在一、二维零常返，在三维及以上非常返（第 3 章布朗运动将呈现完全相同的临界维数 $d = 2$）；而细致平衡条件则是卷十第 15 章 Metropolis–Hastings 与 MCMC 采样的核心理论基石。

将离散步长替换为连续停留时间，即得可数状态**连续时间 Markov 链**（CTMC）$(X_t)_{t \ge 0}$：转移半群 $P(t) = (p_{ij}(t))$ 满足 $P(t+s) = P(t)P(s)$，其导数矩阵 $Q \coloneqq P'(0)$（称**转移速率矩阵**或 $Q$-矩阵）满足非对角元 $q_{ij} \ge 0$（$i \neq j$）与行和为零 $q_{ii} = -q_i \coloneqq -\sum_{j \neq i} q_{ij}$。轨道演化遵循两步微观律：在状态 $i$ 处停留独立指数时间 $\mathrm{Exp}(q_i)$，随后以跳转概率 $r_{ij} = q_{ij}/q_i$（$q_i > 0$）跃迁至 $j$。对非爆破（特别地有限状态）CTMC，$P(t)$ 满足 **Kolmogorov 后向与前向微分方程** $P'(t) = Q P(t) = P(t) Q$（有限状态即矩阵指数 $P(t) = e^{tQ}$），平稳分布方程化为线性代数平衡 $\pi Q = 0$（细致平衡 $\pi_i q_{ij} = \pi_j q_{ji}$）。下方 Feller 半群正是将 $Q$-矩阵与 $e^{tQ}$ 推广至一般局部紧连续状态空间的泛函分析框架。

### 1.3.2 Markov 过程与 Feller 半群生成元

设 $(E, \mathcal{E})$ 为局部紧可分度量状态空间（如 ${\mathbb{R}}^d$ 或离散可数集）。称过程 $(X_t)_{t \in I}$ 具有 **Markov 性**，若未来仅依赖当下而与过去路径无关：对一切 $s \le t$ 与有界可测函数 $f$，存在转移核 $P_{s,t}(x, \mathrm{d} y)$ 使 $\mathbb{E}[f(X_t) \mid \sigma(X_u : u \le s)] = \int_E f(y)\,P_{s,t}(X_s, \mathrm{d} y)$。在时间齐次情形，$P_t f(x) \coloneqq \mathbb{E}^x[f(X_t)]$ 定义了一族线性算子 $(P_t)_{t \ge 0}$，满足 **Chapman–Kolmogorov 半群方程**

$$
P_{t + s} = P_t P_s, \qquad P_0 = I.
$$

> [!NOTE] 定义 1.17（Feller 半群与无穷小生成元）
> 在 Banach 空间 $C_0(E)$（无穷远处趋零的连续函数，配 $\|\cdot\|_\infty$）上，称算子族 $(P_t)_{t \ge 0}$ 为 **Feller 半群**，若它满足：(1) 半群律 $P_{t+s} = P_t P_s,\, P_0 = I$；(2) **正性与压缩性**：$0 \le f \le 1 \implies 0 \le P_t f \le 1$；(3) **强连续性**：$\lim_{t\to 0^+}\|P_t f - f\|_\infty = 0$（$\forall f \in C_0(E)$）。其**无穷小生成元** $(\mathcal{L}, D(\mathcal{L}))$ 定义为
>
> $$
> \mathcal{L} f \coloneqq \lim_{t \to 0^+} \frac{P_t f - f}{t} \quad (\text{在 } C_0(E) \text{ 范数下存在}),
> $$
>
>   其对应 Kolmogorov 后向演化方程 $\frac{\mathrm{d}}{\mathrm{d} t} P_t f = \mathcal{L} P_t f = P_t \mathcal{L} f$。

直接调用卷三第 16 章的 **Hille–Yosida 算子半群定理**，我们立得 Feller 生成元的完整刻画（Hille–Yosida–Ray 定理）：稠定线性算子 $(\mathcal{L}, D(\mathcal{L}))$ 生成唯一 Feller 半群，当且仅当它满足**正极大值原理**（若 $f \in D(\mathcal{L})$ 在 $x_0$ 达到非负全局最大值，则 $\mathcal{L} f(x_0) \le 0$，这蕴含 $C_0(E)$ 中的耗散性）且对某 $\lambda > 0$ 有值域满射 $\operatorname{im}(\lambda I - \mathcal{L}) = C_0(E)$。表 1.1 汇总了贯穿后文的核心 Markov 生成元谱系：



**表 1.1：四类典型 Markov 过程与 Feller 无穷小生成元对照**



| 过程类型 | 无穷小生成元 $\mathcal{L} f(x)$ | 分析/PDE 对接 |
| --- | --- | --- |
| 有限状态连续链 | $\sum_{j} q_{ij} f(j)$（$q_{ij}\ge 0\,(j\neq i),\, \sum_j q_{ij}=0$） | 矩阵指数 $e^{tQ}$ |
| 复合 Poisson 过程 | $\lambda \int_{\mathbb{R}} \bigl(f(x+y) - f(x)\bigr)\,\mu_Y(\mathrm{d} y)$ | 有界积分算子 |
| Itô 扩散过程 | $b(x)\cdot\nabla f + \frac{1}{2}\operatorname{tr}(\sigma\sigma^\top \nabla^2 f)$ | 二阶抛物 PDE（第 16/21 章） |
| 对称 $\alpha$-稳定过程 | $c_\alpha\,\mathrm{p.v.}\!\int_{{\mathbb{R}}^d} \frac{f(x+y)-f(x)}{\|y\|^{d+\alpha}}\,\mathrm{d} y$ | 分数阶 Laplace 算子 $-(-\Delta)^{\alpha/2}$ |



### 1.3.3 Poisson 过程与 Lévy–Khintchine 结构分解

一类最具空间平移对称性的连续时间 Markov 过程是 **Lévy 过程**：随机过程 $(X_t)_{t \ge 0}$ 满足 $X_0 = 0$、**独立增量**（$X_t - X_s \perp \sigma(X_u : u \le s)$）、**平稳增量**（$X_t - X_s \stackrel{d}{=} X_{t-s}$）以及**随机连续性**（$\forall \varepsilon > 0,\, \lim_{h\to 0}{\mathbb{P}}(|X_{t+h}-X_t| > \varepsilon) = 0$），取右连左极（càdlàg）修正。最基础的纯跳跃原型是速率为 $\lambda > 0$ 的 **Poisson 过程** $N_t$（增量 $N_t - N_s \sim \mathrm{Pois}(\lambda(t-s))$，跳跃间隔 i.i.d. $\mathrm{Exp}(\lambda)$）与**复合 Poisson 过程** $X_t = \sum_{k=1}^{N_t} Y_k$（跳跃幅度 $Y_k \stackrel{\text{i.i.d.}}{\sim} \mu_Y$ 独立于 $N$）。按条件期望直接算出复合 Poisson 过程的特征函数：

$$
\mathbb{E}\bigl[e^{iu X_t}\bigr] = \sum_{n=0}^\infty e^{-\lambda t}\frac{(\lambda t)^n}{n!}\varphi_Y(u)^n = \exp\!\left(t \lambda \int_{\mathbb{R}} \bigl(e^{iuy} - 1\bigr)\,\mu_Y(\mathrm{d} y)\right).
$$

一般 Lévy 过程在任意时刻 $t$ 的分布 $\mu_t$ 皆满足**无穷可分性**（对一切 $n \ge 1$，$\mu_t = (\mu_{t/n})^{*n}$）。为了在轨道层面严格表示含无穷多小跳的纯跳跃成分，需先将一维 Poisson 计数过程推广为一般空间上的**点过程与 Poisson 随机测度**：

> [!NOTE] 定义 1.18（Poisson 随机测度与 Campbell 公式）
> 设 $(E, \mathcal{E}, m)$ 为 $\sigma$-有限测度空间。一族由 $A \in \mathcal{E}$ 指标化的 ${\mathbb{N}}_0 \cup \{\infty\}$-值随机变量 $N = \{N(A)\}_{A \in \mathcal{E}}$ 称为强度测度为 $m$ 的 **Poisson 随机测度**（Poisson random measure, PRM），若满足：
>
> 1. 对几乎所有 $\omega$，$A \mapsto N(\omega, A)$ 是 $(E, \mathcal{E})$ 上的 $\sigma$-有限计数测度；
> 2. 对每个满足 $m(A) < \infty$ 的 $A \in \mathcal{E}$，有 $N(A) \sim \mathrm{Pois}(m(A))$；
> 3. 对任意两两不交的 $A_1, \dots, A_k \in \mathcal{E}$，随机变量 $N(A_1), \dots, N(A_k)$ 相互独立。
>
>   对任意非负可测函数 $f : E \to [0, \infty)$，其随机积分 $N(f) \coloneqq \int_E f(x)\,N(\mathrm{d} x)$ 满足 **Campbell Laplace 泛函公式**：
>
> $$
> \begin{aligned}
> \mathbb{E}\!\left[\exp\!\left(-\int_E f(x)\,N(\mathrm{d} x)\right)\right]
>     &= \exp\!\left(-\int_E \bigl(1 - e^{-f(x)}\bigr)\,m(\mathrm{d} x)\right).
> \end{aligned}
> $$
>
>   进一步，定义**补偿 Poisson 随机测度** $\widetilde{N}(A) \coloneqq N(A) - m(A)$（$m(A) < \infty$）；对 $f \in L^2(E, m)$，随机积分 $\int_E f\,\mathrm{d}\widetilde{N}$ 满足零均值与 $L^2$ 等距 $\mathbb{E}\bigl[\bigl(\int_E f\,\mathrm{d}\widetilde{N}\bigr)^2\bigr] = \int_E f^2\,\mathrm{d} m$（通过简单函数稠密延拓，与第 3 章 Itô 等距完全平行）。

全部无穷可分分布与 Lévy 过程的生成结构，由 Lévy–Khintchine 表示定理给出：

> [!IMPORTANT] 定理 1.19（Lévy–Khintchine 表示定理）
> 若实值过程 $(X_t)_{t \ge 0}$ 为 Lévy 过程，则其特征函数具有形式 $\mathbb{E}[e^{iu X_t}] = e^{t \psi(u)}$（$t \ge 0,\, u \in {\mathbb{R}}$），其中**特征指数** $\psi(u)$ 由三元组 $(b, \sigma^2, \nu)$ 唯一确定：
>
> $$
> \psi(u) = i b u - \frac{1}{2}\sigma^2 u^2 + \int_{{\mathbb{R}} \setminus \{0\}} \Bigl(e^{iuy} - 1 - i u y\,\mathbf{1}_{|y| < 1}\Bigr)\,\nu(\mathrm{d} y). \tag{1.1}
> $$
>
>   此处 $b \in {\mathbb{R}}$ 为漂移系数，$\sigma^2 \ge 0$ 为高斯扩散方差，而 **Lévy 跳跃测度** $\nu$ 是 ${\mathbb{R}} \setminus \{0\}$ 上的 Borel 测度，满足可积性条件
>
> $$
> \int_{{\mathbb{R}} \setminus \{0\}} \min(1, y^2)\,\nu(\mathrm{d} y) < \infty.
> $$
>
>   反之，对任意满足上述条件的三元组 $(b, \sigma^2, \nu)$，存在（依分布）唯一的实值 Lévy 过程，使其特征函数满足 $\mathbb{E}[e^{iu X_t}] = e^{t\psi(u)}$。

  **结构解读**（Lévy–Itô 路径分解与拟微分生成元）：借助定义 1.18，在乘积时空空间 $[0, \infty) \times ({\mathbb{R}} \setminus \{0\})$ 上以跳跃点 $\{(t, \Delta X_t) \mid \Delta X_t \coloneqq X_t - X_{t-} \neq 0\}$ 构成强度为 $\mathrm{d} t \otimes \nu(\mathrm{d} y)$ 的 Poisson 随机测度 $N(\mathrm{d} t, \mathrm{d} y)$（补偿测度 $\widetilde{N}(\mathrm{d} t, \mathrm{d} y) = N(\mathrm{d} t, \mathrm{d} y) - \mathrm{d} t\,\nu(\mathrm{d} y)$），公式 (1.1) 在轨道层面精确对应 **Lévy–Itô 路径分解**：

$$
\begin{aligned}
X_t &= bt + \sigma B_t + \int_0^t \int_{|y| \ge 1} y\,N(\mathrm{d} s, \mathrm{d} y) \\
  &\quad + \int_0^t \int_{0 < |y| < 1} y\,\widetilde{N}(\mathrm{d} s, \mathrm{d} y),
\end{aligned}
$$

即将路径拆解为四块独立叠加：确定性漂移 $bt$、连续高斯布朗运动 $\sigma B_t$（见第 3 章）、大跳（$|y| \ge 1$，因 $\nu(|y|\ge 1) < \infty$ 构成有限活动复合 Poisson 过程），以及无穷多小跳（$|y| < 1$，经补偿 $\widetilde{N}$ 与 $\int_{|y|<1} y^2\,\nu(\mathrm{d} y) < \infty$ 借 $L^2$ 等距收敛为纯跳跃平方可积鞅）。在 Fourier 侧，该 Lévy 过程的 Feller 生成元在 Schwartz 函数 $f \in {\mathcal{S}}({\mathbb{R}})$ 上可表示为常系数 Fourier 乘子算子

$$
(\mathcal{L} f)(x) = \int_{\mathbb{R}} \psi(2\pi\xi)\,\widehat{f}(\xi)\,e^{2\pi i x \xi}\,\mathrm{d}\xi.
$$

这一形式与卷三第 18 章的常系数拟微分算子结构相通，但特征指数 $\psi(2\pi\xi)$ 一般仅连续且至多二次增长，在零频 $\xi = 0$ 处未必光滑，因此未必属于卷三第 18 章全域光滑的 Hörmander 符号类，而需在更宽的广义拟微分算子框架下理解。特别地，当 $b = \sigma = 0$ 且 $\nu(\mathrm{d} y) = c_\alpha |y|^{-1-\alpha}\,\mathrm{d} y$（$\alpha \in (0, 2)$）时，得到**对称 $\alpha$-稳定 Lévy 过程**，其特征指数 $\psi(u) = -c|u|^\alpha$ 在 $u = 0$ 处不光滑，过程具有严格自相似标度 $X_{at} \stackrel{d}{=} a^{1/\alpha} X_t$（$\alpha = 2$ 退化为布朗扩散，$\alpha = 1$ 为 Cauchy 过程）。

**更新理论与排队论基础（M/M/1 与 Little 定律）**。将 Poisson 过程的指数间隔放宽为一般独立同分布正随机变量列 $\{T_k\}_{k=1}^\infty$（均值 $\mu \coloneqq \mathbb{E}[T_1] \in (0, \infty)$），记到达时刻 $S_n \coloneqq \sum_{k=1}^n T_k$（$S_0 = 0$）、计数过程 $N(t) \coloneqq \sup\{n \ge 0 \mid S_n \le t\}$ 与**更新函数** $m(t) \coloneqq \mathbb{E}[N(t)]$，即得**更新过程**（renewal process），它是计算可靠性与排队网络的基本模型：

> [!IMPORTANT] 命题 1.20（更新定理、M/M/1 稳态分布与 Little 定律）
> 1. **初等更新定理与更新回报定理**：对任意均值 $\mu \in (0, \infty)$ 的更新过程，有 $\lim_{t\to\infty} \frac{N(t)}{t} = \frac{1}{\mu}$ a.s. 且 $\lim_{t\to\infty} \frac{m(t)}{t} = \frac{1}{\mu}$。若每周期附带回报 $R_k$ 使 $\{(T_k, R_k)\}$ 独立同分布且 $\mathbb{E}|R_1| < \infty$，则单位时间长期平均回报满足 $\lim_{t\to\infty}\frac{1}{t}\sum_{k=1}^{N(t)} R_k = \frac{\mathbb{E}[R_1]}{\mathbb{E}[T_1]}$ a.s.。进一步，当 $T_1$ 非格点分布时，**Blackwell 更新定理**断言对一切 $h > 0$ 有 $\lim_{t\to\infty}\bigl(m(t + h) - m(t)\bigr) = \frac{h}{\mu}$。
> 2. **M/M/1 排队模型**：顾客按速率 $\lambda > 0$ 的 Poisson 流到达单服务台，服务时间独立服从 $\mathrm{Exp}(\mu)$（$\mu > 0$），系统顾客数 $Q_t \in {\mathbb{N}}_0$ 构成生灭型 CTMC（$q_{n, n+1} = \lambda,\; q_{n, n-1} = \mu$ 对 $n \ge 1$）。记负载强度 $\rho \coloneqq \lambda / \mu$。由细致平衡 $\pi_n \lambda = \pi_{n+1}\mu$，该队列正常返当且仅当 $\rho < 1$，此时唯一平稳分布为几何分布 $\pi_n = (1 - \rho)\rho^n$（$n \ge 0$），稳态平均队长 $L = \sum_{n=0}^\infty n\pi_n = \frac{\rho}{1 - \rho}$，平均逗留时间 $W = \frac{1}{\mu - \lambda}$。
> 3. **Little 定律**（Little's Law）：对任意平稳遍历（不限于指数分布）的稳定排队系统，记长期平均到达率为 $\lambda = \lim_{T\to\infty} \frac{N(T)}{T}$、长期平均系统顾客数为 $L = \lim_{T\to\infty}\frac{1}{T}\int_0^T Q_t\,\mathrm{d} t$、顾客平均逗留时间为 $W = \lim_{n\to\infty}\frac{1}{n}\sum_{k=1}^n W_k$，则恒成立无分布恒等式
>
> $$
> L = \lambda W.
> $$

  **机制说明**：初等更新定理的逐路径极限直接源于挟逼不等式 $S_{N(t)} \le t < S_{N(t)+1}$ 两边除以 $N(t)$ 并调用 SLLN（定理 1.4），而期望极限 $\frac{m(t)}{t} \to \frac{1}{\mu}$ 则借 Wald 恒等式 $\mathbb{E}[S_{N(t)+1}] = \mu(m(t) + 1)$（由第 2 章可选停时定理导出）加上截断余项估计得到；Little 定律的逐路径机理在于对 $[0, T]$ 内总顾客–时间面积作二重计数：$\int_0^T Q_t\,\mathrm{d} t \approx \sum_{k=1}^{N(T)} W_k$（边界误差 $o(T)$），两端除以 $T$ 即得 $\frac{1}{T}\int_0^T Q_t\,\mathrm{d} t = \frac{N(T)}{T}\cdot\frac{1}{N(T)}\sum_{k=1}^{N(T)} W_k + o(1) \to \lambda W$（在 M/M/1 队列中立见 $\frac{\rho}{1-\rho} = \lambda\cdot\frac{1}{\mu-\lambda}$）。

## 1.4 数值实验：大偏差重要抽样、无理旋转与重尾 Lévy 跳跃

### Python / NumPy + SciPy：Cramér 倾移抽样、遍历收敛与 Lévy 重尾对比

下方脚本验证本章三大核心机制：(1) 对 $n = 40$ 个独立 $\mathrm{Exp}(1)$ 变量求罕见尾概率 ${\mathbb{P}}(\bar{X}_n \ge 2.0)$，对比朴素 Monte Carlo 与按定理 1.7 构造的指数倾移重要抽样（将分布倾移至均值 $a = 2.0$ 的 $\mathrm{Exp}(1/2)$ 并乘以 Radon–Nikodym 似然比），核对 Cramér 速率函数 $I(a) = a - 1 - \ln a$；(2) 检验无理旋转 $T(x) = (x + \sqrt{2}) \bmod 1$ 上 Birkhoff 时间平均收敛速率；(3) 用 Chambers–Mallows–Stuck 算法生成 $\alpha = 1.2$ 对称稳定 Lévy 增量，与高斯扩散、复合 Poisson 对比极大跳跃比。

```python
import numpy as np
from scipy import stats

def demo_cramer_tilted_is() -> None:
    rng = np.random.default_rng(2026)
    n, a, M = 40, 2.0, 50000
    rate_I = a - 1.0 - np.log(a)
    theta = 1.0 - 1.0 / a
    lam_th = -np.log(1.0 - theta)
    exact_p = float(stats.gamma.sf(n * a, a=n, scale=1.0))

    # 朴素 Monte Carlo 在极小尾概率下几乎零命中
    X_naive = rng.exponential(scale=1.0, size=(M, n))
    p_naive = float(np.mean(X_naive.mean(axis=1) >= a))

    # 指数倾移重要抽样: 倾移后单变量服从 Exp(1/a), 均值恰为 a
    X_tilt = rng.exponential(scale=a, size=(M, n))
    S_tilt = X_tilt.sum(axis=1)
    lr = np.exp(-theta * S_tilt + n * lam_th)
    est = lr * (S_tilt >= n * a)
    p_is = float(np.mean(est))
    se_is = float(np.std(est, ddof=1) / np.sqrt(M))
    print(f"Exact={exact_p:.4e}, Naive={p_naive:.4e}, "
          f"IS={p_is:.4e} +/- {se_is:.2e}")
    print(f"-log(P)/n={-np.log(exact_p)/n:.5f} vs I(a)={rate_I:.5f}")

def demo_ergodic_rotation() -> None:
    alpha, x0 = np.sqrt(2.0), 0.123456
    for N in [100, 1000, 10000, 100000]:
        k = np.arange(N, dtype=np.float64)
        orb = (x0 + k * alpha) % 1.0
        avg = float(np.mean(np.cos(np.pi * orb) ** 2))
        print(f"Rotation N={N:6d}: |avg - 0.5| = {abs(avg - 0.5):.3e}")

def demo_levy_regimes() -> None:
    rng = np.random.default_rng(2026)
    steps = 10000
    dt = 1.0 / steps
    # 1. 高斯布朗增量 (连续扩散)
    bm = rng.normal(0.0, np.sqrt(dt), size=steps)
    # 2. 复合 Poisson (有限活动跳跃)
    cnt = rng.poisson(50.0 * dt, size=steps)
    cp = np.array([rng.normal(0.0, 0.2, size=c).sum()
                   if c > 0 else 0.0 for c in cnt])
    # 3. 对称 1.2-稳定 Levy 增量 (无穷活动重尾跳跃, CMS 算法)
    al = 1.2
    U = rng.uniform(-0.5 * np.pi, 0.5 * np.pi, size=steps)
    W = rng.exponential(1.0, size=steps)
    st = (np.sin(al * U) / (np.cos(U) ** (1.0 / al))) * (
        (np.cos((1.0 - al) * U) / W) ** ((1.0 - al) / al)
    )
    levy = (dt ** (1.0 / al)) * st
    r_bm = float(np.max(np.abs(bm)) / np.median(np.abs(bm)))
    r_lv = float(np.max(np.abs(levy)) / np.median(np.abs(levy)))
    print(f"BM max/med={r_bm:.1f}, CP jumps={int(cnt.sum())}, "
          f"Stable(1.2) max/med={r_lv:.1f}")

if __name__ == "__main__":
    demo_cramer_tilted_is()
    demo_ergodic_rotation()
    demo_levy_regimes()
```

  **现象解读**：在 $n = 40,\, a = 2.0$ 处，精确尾概率为 $2.8087 \times 10^{-7}$，$5 \times 10^4$ 次朴素抽样完全零命中（$0.0000$），而指数倾移重要抽样在同样样本量下即给出 $2.7750 \times 10^{-7} \pm 3.43 \times 10^{-9}$ 的高精度无偏估计，与 Cramér 指数速率 $I(2) \approx 0.30685$（含次指数多项式修正使 $-\frac{1}{n}\ln{\mathbb{P}} \approx 0.37713$）相符。同时，Diophantine 无理数 $\sqrt{2}$ 驱动的圆周旋转在 $N = 10^5$ 时误差降至 $3.87 \times 10^{-6}$（呈近似 $O(N^{-1})$ 的遍历平均收敛，远快于随机采样的 $O(N^{-1/2})$）。最后，万步增量的“最大增量 / 中位增量”比值在高斯布朗运动中仅约 $5.8$，在 $\alpha = 1.2$ 稳定 Lévy 过程中达到 $1325.9$，而复合 Poisson 仅有 $43$ 次孤立大跳，三种微观路径特征对比清晰。

> [!NOTE] 多维视角贯通：概率、遍历与半群的统一
> - **Fourier 与凸对偶视角**：特征函数把独立和卷积变为乘积，支撑 Lévy 连续性与 CLT；而对数矩母函数的 Legendre–Fenchel 共轭则把指数倾移转化为 Cramér 速率函数（直连卷三第 6 章凸不等式与信息论相对熵）。
> - **算子谱与遍历视角**：von Neumann 定理揭示时间平均本质是 Koopman 算子向特征值 $1$ 空间的正交投影；Birkhoff 定理将其下放至 $L^1$ 逐点极限，连接卷三第 14 章混沌动力系统与统计力学。
> - **半群与拟微分视角**：Feller 生成元将 Markov 过程直连卷三第 16 章 Hille–Yosida 理论，而 Lévy–Khintchine 特征指数直接充当非局部 Fourier 乘子与广义拟微分算子的符号，与卷三第 18 章的符号演算遥相呼应。

## 本章习题

1. **1.1** **[基础]**
    设 $X_1, X_2, \dots$ 独立同分布且服从标准指数分布 $\mathrm{Exp}(1)$（即 ${\mathbb{P}}(X_1 > x) = e^{-x},\; x \ge 0$）。利用第一与第二 Borel–Cantelli 引理证明：

$$
\limsup_{n \to \infty} \frac{X_n}{\ln n} = 1 \qquad \text{a.s.}
$$
2. **1.2** **[基础]**
    设标准 Cauchy 随机变量 $X$ 具有密度 $f(x) = \frac{1}{\pi(1 + x^2)}$（$x \in {\mathbb{R}}$）。利用卷三第 7 章留数定理（或 Fourier 逆转）验证其特征函数为 $\varphi_X(t) = e^{-|t|}$，并由此证明：若 $X_1, \dots, X_n$ 为独立标准 Cauchy 变量，则样本均值 $\bar{X}_n = \frac{1}{n}\sum_{k=1}^n X_k$ 与 $X_1$ 同分布（故弱/强大数定律均失效）。
3. **1.3** **[进阶]**
    显式计算下列两个分布的 Cramér 速率函数 $I(a) = \sup_{\theta \in {\mathbb{R}}}(\theta a - \Lambda(\theta))$：(a) $\mathrm{Exp}(1)$（$a > 0$）；(b) $\mathrm{Bernoulli}(p)$（$p \in (0, 1),\, a \in (0, 1)$），并指出后者恰等于二元相对熵 $D_{\mathrm{KL}}(\mathrm{Ber}(a) \,\|\, \mathrm{Ber}(p))$（信息论中的 KL 散度与信息散度不等式分别见卷九第 17 章与卷七第 6 章）。最后证明对一般满足 $\Lambda$ 光滑且方差 $\sigma^2 > 0$ 的分布，在均值处必有 $I(\mu) = I'(\mu) = 0$ 与 $I''(\mu) = 1/\sigma^2$（阐释 LDP 速率函数在局部如何退化为 CLT 高斯二次指数）。
4. **1.4** **[进阶]**
    设 $\alpha \in {\mathbb{R}} \setminus {\mathbb{Q}}$，考察单位圆周 ${\mathbb{T}} = {\mathbb{R}}/{\mathbb{Z}}$ 配 Lebesgue 测度 $\mu$ 上的无理旋转 $T_\alpha(x) = (x + \alpha) \bmod 1$。(a) 利用 $L^2({\mathbb{T}})$ 的 Fourier 展开证明 $T_\alpha$ 遍历；(b) 证明 $T_\alpha$ **并非强混合**（即存在可测集 $A$ 使 $\mu(A \cap T_\alpha^{-n} A)$ 不收敛于 $\mu(A)^2$，提示：取一列满足 $n_k \alpha \bmod 1 \to 0$ 的子列）。
5. **1.5** **[挑战]**
    （**二倍映射的强混合性与 Borel 正规数定理**）在 $([0, 1), \mathcal{B}, \lambda)$ 上考察保测二倍映射 $T(x) = 2x \bmod 1$。(a) 先验证对一切三角基元 $e_k(x) = e^{2\pi i k x}$ 有 $\langle e_k \circ T^n, e_\ell \rangle \to \langle e_k, 1\rangle \langle 1, e_\ell\rangle$，再由稠密性证明 $T$ 强混合（从而遍历）；(b) 将任意 $x \in [0, 1)$ 的二进制展开 $x = \sum_{j=1}^\infty \omega_j(x) 2^{-j}$ 与轨道 $\{T^n x\}$ 联系起来，应用 Birkhoff 逐点遍历定理证明：对 Lebesgue 几乎所有 $x \in [0, 1)$，数字 $0$ 与 $1$ 出现的渐近频率均为 $1/2$。
6. **1.6** **[编程]**
    编写 Python 脚本：(a) 对 $\mathrm{Bernoulli}(0.2)$ 部分和在 $a = 0.5$ 处分别对偶数 $n \in \{20, 40, 80\}$ 与奇数 $n \in \{21, 41, 81\}$ 运行指数倾移重要抽样并与精确二项尾概率比较，验证格点分布的 Bahadur–Rao 修正因子 $\sqrt{n}\,{\mathbb{P}}(\bar{X}_n \ge a)\,e^{n I(a)}$ 按奇偶子列分裂并分别趋近 $C_{\mathrm{even}} = \frac{4}{3}\sqrt{2/\pi}$ 与 $C_{\mathrm{odd}} = \frac{1}{2}C_{\mathrm{even}}$；(b) 在 $200 \times 200$ 与加密后的 $800 \times 800$ 网格上对比计算 Arnold 猫映射对示性函数 $\mathbf{1}_{[0, 1/2)^2} - \frac{1}{4}$ 在有限时窗 $k = 1, \dots, 6$ 内的自相关衰减，与圆周无理旋转的不衰减振荡对照，并用精确模 $400$ 整数算术检验 $200 \times 200$ 中点有理网格在猫映射下的严格周期性。
