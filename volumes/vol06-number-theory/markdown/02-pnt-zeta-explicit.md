# 第 2 章 素数定理、无零点区域与显式公式

> [!TIP] 从复平面解析延拓到素数宏观分布
> 在卷三第 8 章建立了 Euler $\Gamma$ 函数与 Riemann $\zeta(s)$ 的 Euler 乘积、解析延拓及函数方程之后，本章将 $\zeta(s)$ 的零点分布转化为素数计数的精确渐近律：
>
> 1. 先建立 Chebyshev 计数函数 $\vartheta(x), \psi(x)$ 与 $\pi(x)$ 的渐近等价性及初等线性上下界；
> 2. 借助非负三角恒等式证明临界带右边界 $\operatorname{Re} s = 1$ 上无零点，再经 Newman 复解析陶伯定理直接抵达素数定理（PNT）；
> 3. 通过截断 Perron 公式、Hadamard 分解与围道平移建立 de la Vallée Poussin 无零点区域、带定量误差的 PNT、Mertens 估计及 von Mangoldt 显式公式；
> 4. 将框架推广至 Dirichlet $L$-函数，完整证明 $L(1,\chi)\neq 0$ 与等差数列素数定理，并用 Python 数值追踪临界线零点与素数计数波动。

## 2.1 Chebyshev 函数、边界线无零点与素数定理

直接研究阶梯函数 $\pi(x) \coloneqq \#\{p \le x : p \text{ 素数}\}$ 不如研究带对数权的 Chebyshev 函数，因为后者恰好对应 $-\zeta'(s)/\zeta(s)$ 的 Dirichlet 级数系数。

> [!NOTE] 定义 2.1（von Mangoldt 函数与 Chebyshev 计数函数）
> 对正整数 $n \ge 1$，定义**von Mangoldt 函数**为
>
> $$
> \Lambda(n) \coloneqq
>   \begin{cases}
>     \ln p, & \text{若 } n = p^k\ (p\text{ 为素数},\ k \ge 1), \\
>     0, & \text{其他情形}.
>   \end{cases}
> $$
>
> 它满足基本恒等式 $\sum_{d\mid n} \Lambda(d) = \ln n$，且在半平面 $\operatorname{Re} s > 1$ 上成立绝对收敛级数 $-\zeta'(s)/\zeta(s) = \sum_{n=1}^\infty \Lambda(n) n^{-s}$。对实数 $x \ge 1$，定义第一与第二 **Chebyshev 函数**为
>
> $$
> \vartheta(x) \coloneqq \sum_{p \le x} \ln p,
>   \qquad
>   \psi(x) \coloneqq \sum_{n \le x} \Lambda(n) = \sum_{k=1}^{\lfloor \log_2 x\rfloor} \vartheta(x^{1/k}).
> $$
>
> 在跳跃点处记均值 $\psi_0(x) \coloneqq \frac{1}{2}\bigl(\psi(x^+) + \psi(x^-)\bigr)$。

> [!IMPORTANT] 命题 2.2（$\pi(x)$、$\vartheta(x)$ 与 $\psi(x)$ 的渐近等价性）
> 对一切实数 $x \ge 2$，有 $0 \le \psi(x) - \vartheta(x) \le \sqrt{x}\ln x + x^{1/3}\ln^2 x = O(\sqrt{x}\ln x)$。进而以下三式两两等价（当 $x\to\infty$）：
>
> $$
> \psi(x) \sim x \iff \vartheta(x) \sim x \iff \pi(x) \sim \frac{x}{\ln x} \sim \operatorname{Li}(x),
> $$
>
> 其中对数积分定义为 $\operatorname{Li}(x) \coloneqq \int_2^x \frac{\mathrm{d} t}{\ln t}$。

**证明.** 由定义 $\psi(x) - \vartheta(x) = \vartheta(x^{1/2}) + \sum_{k=3}^{\lfloor \log_2 x\rfloor} \vartheta(x^{1/k})$。利用平凡界 $\vartheta(y) \le \sum_{n\le y}\ln y \le y\ln y$ 及 $\log_2 x = \ln x / \ln 2$，得

$$
0 \le \psi(x) - \vartheta(x) \le x^{1/2}\ln(x^{1/2}) + (\log_2 x)\cdot x^{1/3}\ln(x^{1/3}) = O(\sqrt{x}\ln x),
$$

故 $\psi(x)\sim x \iff \vartheta(x)\sim x$。对 $\vartheta$ 与 $\pi$：一方面 $\vartheta(x) = \sum_{p\le x}\ln p \le \pi(x)\ln x$；另一方面对任意 $\varepsilon \in (0, 1)$，

$$
\vartheta(x) \ge \sum_{x^{1-\varepsilon} < p \le x} \ln p
  \ge (1 - \varepsilon)(\ln x)\bigl(\pi(x) - x^{1-\varepsilon}\bigr).
$$

联立两界并除以 $x$ 得

$$
\frac{\vartheta(x)}{x} \le \frac{\pi(x)\ln x}{x}
  \le \frac{1}{1-\varepsilon}\frac{\vartheta(x)}{x} + \frac{\ln x}{x^\varepsilon}.
$$

若 $\vartheta(x)/x \to 1$，先令 $x\to\infty$ 再令 $\varepsilon\to 0^+$ 即得 $\pi(x)\ln x / x \to 1$。反之，若 $\pi(x)\ln x / x \to 1$，则同样先由左式与分部求和

$$
\vartheta(x) = \pi(x)\ln x - \int_2^x \frac{\pi(t)}{t}\,\mathrm{d} t
$$

及 $\int_2^x \frac{\pi(t)}{t}\,\mathrm{d} t = O\bigl(\int_2^x \frac{\mathrm{d} t}{\ln t}\bigr) = O(x/\ln x) = o(x)$ 立得 $\vartheta(x)\sim x$。最后由 L'Hôpital 法则，$\lim_{x\to\infty} \frac{\operatorname{Li}(x)}{x/\ln x} = \lim_{x\to\infty}\frac{1/\ln x}{1/\ln x - 1/\ln^2 x} = 1$。 $\blacksquare$

#### 例 2.3（Chebyshev 初等线性上下界）

在动用复分析前，单凭二项式系数即可得到素数密度的正确量级。对正整数 $n \ge 1$，所有满足 $n < p \le 2n$ 的素数均整除 $\binom{2n}{n} < 2^{2n}$，故 $\vartheta(2n) - \vartheta(n) \le (2\ln 2)n$。二进伸缩求和给出对一切 $x \ge 1$ 的上界 $\vartheta(x) \le (4\ln 2)x < 3x$（精确递归可压至 $(2\ln 2 + o(1))x$）。下界方面，考察 $N_n \coloneqq \binom{2n}{n} \ge \frac{4^n}{2n+1}$ 的素因子分解：由 Legendre 公式，素数 $p$ 在 $N_n$ 中的指数为 $v_p(N_n) = \sum_{k=1}^{\lfloor \log_p(2n)\rfloor}\bigl(\lfloor 2n/p^k\rfloor - 2\lfloor n/p^k\rfloor\bigr)$，其中每一项皆属 $\{0, 1\}$，故 $p^{v_p(N_n)} \le 2n$。取对数得

$$
n\ln 4 - \ln(2n+1) \le \ln\binom{2n}{n} = \sum_{p\le 2n} v_p(N_n)\ln p \le \pi(2n)\ln(2n),
$$

从而对所有 $x \ge 2$ 都有 $\pi(x) \ge \frac{\ln 2}{2}\frac{x}{\ln x} - O(1)$，同理 $\psi(x) \ge (\ln 2)x - O(\ln x)$。这证明了 $\pi(x) \asymp x/\ln x$，但初等二项式界仍留有常数间隙 $[\ln 2, 2\ln 2]$。

> [!IMPORTANT] 定理 2.4（临界带右边界无零点）
> 对任意实数 $t \in {\mathbb{R}}$，均有 $\zeta(1 + it) \neq 0$。

**证明.** $t = 0$ 时 $s=1$ 为极点显然非零。先在单连通右半平面 $\operatorname{Re} s > 1$ 取 $\ln\zeta(s)$ 的实分支（$\sigma > 1$ 时取实值）。由 Euler 乘积与 $-\ln(1 - w) = \sum_{k=1}^\infty w^k/k$ 得绝对收敛级数

$$
\begin{gathered}
\ln\zeta(s) = \sum_{p} \sum_{k=1}^{\infty} \frac{1}{k\, p^{ks}}
    = \sum_{n=1}^{\infty} \frac{c_n}{n^s}, \\
    c_n \coloneqq \begin{cases} 1/k, & n = p^k, \\ 0, & \text{其余}. \end{cases}
\end{gathered}
$$

  取实部得 $\ln|\zeta(\sigma + it)| = \sum_{n=1}^\infty \frac{c_n}{n^\sigma}\cos(t\ln n)$（$\sigma > 1$）。现利用非负三角恒等式

$$
3 + 4\cos\theta + \cos(2\theta) = 2(1 + \cos\theta)^2 \ge 0 \qquad (\forall \theta \in {\mathbb{R}}),
$$

  结合 $c_n \ge 0$ 立得对一切 $\sigma > 1$ 与 $t \in {\mathbb{R}}$ 皆有

$$
\begin{aligned}
&\ln\bigl|\zeta^3(\sigma)\,\zeta^4(\sigma + it)\,\zeta(\sigma + 2it)\bigr| \\
    &\quad = \sum_{n=1}^{\infty} \frac{c_n}{n^\sigma}\bigl[3 + 4\cos(t\ln n) + \cos(2t\ln n)\bigr] \ge 0,
\end{aligned}
$$

  即 $|\zeta^3(\sigma)\,\zeta^4(\sigma + it)\,\zeta(\sigma + 2it)| \ge 1$。反证：若存在 $t_0 \neq 0$ 使 $\zeta(1 + i t_0) = 0$，考察亚纯函数 $F(s) \coloneqq \zeta^3(s)\zeta^4(s + it_0)\zeta(s + 2it_0)$。在 $s = 1$ 处，$\zeta^3(s)$ 有 $3$ 阶极点，$\zeta^4(s + it_0)$ 至少有 $4$ 阶零点，而 $\zeta(s + 2it_0)$ 全纯（唯一极点不在 $1 + 2it_0$）。因此 $F(s)$ 在 $s = 1$ 处为可去奇点且 $F(1) = 0$，导致 $\lim_{\sigma \to 1^+} |F(\sigma)| = 0$，与 $|F(\sigma)| \ge 1$ 矛盾。 $\blacksquare$

> [!IMPORTANT] 定理 2.5（Newman 复解析陶伯定理与素数定理（PNT））
> 1. **Newman 陶伯定理**：设 $f : [0, \infty) \to {\mathbb{C}}$ 有界（$\|f\|_\infty < \infty$）且在任意有限区间分段连续。若其 Laplace 变换 $g(z) \coloneqq \int_0^\infty f(t) e^{-zt}\,\mathrm{d} t$（$\operatorname{Re} z > 0$）可全纯延拓至包含闭右半平面 $\{\operatorname{Re} z \ge 0\}$ 的某个开邻域 $\Omega$，则广义积分 $\int_0^\infty f(t)\,\mathrm{d} t$ 收敛且恰等于 $g(0)$。
> 2. **素数定理**（Prime Number Theorem）：当 $x \to \infty$ 时，
>
> $$
> \pi(x) \sim \operatorname{Li}(x) \sim \frac{x}{\ln x}
>       \qquad \left(\text{即 } \lim_{x \to \infty} \frac{\pi(x)}{x / \ln x} = 1\right).
> $$

**证明.** **(1) Newman 定理的围道证明**：对每个 $T > 0$，定义截断整函数 $g_T(z) \coloneqq \int_0^T f(t) e^{-zt}\,\mathrm{d} t$，目标即证 $\lim_{T\to\infty} g_T(0) = g(0)$。直接积分得两项基本尾估计：

$$
\begin{gathered}
|g(z) - g_T(z)| \le \|f\|_\infty \frac{e^{-T\operatorname{Re} z}}{\operatorname{Re} z}\quad (\operatorname{Re} z > 0), \\
    |g_T(z)| \le \|f\|_\infty \frac{e^{-T\operatorname{Re} z}}{|\operatorname{Re} z|}\quad (\operatorname{Re} z < 0).
\end{gathered}
$$

  任固定大半径 $R > 0$。因虚轴闭线段 $[-iR, iR] \subset \Omega$ 紧致，存在 $\delta_R \in (0, R)$ 使被直线 $\operatorname{Re} z = -\delta_R$ 截出的“左平切圆盘”围道 $C_R \coloneqq \{|z| = R,\, \operatorname{Re} z \ge -\delta_R\} \cup \{\operatorname{Re} z = -\delta_R,\, |z| \le R\}$ 及其内部全落入 $\Omega$。对 $g_T(z) - g(z)$ 在 $C_R$ 上乘以权因子 $e^{zT}(1 + z^2/R^2)$（在原点取值为 $1$），由 Cauchy 积分公式得

$$
\begin{gathered}
g_T(0) - g(0) \\
    = \frac{1}{2\pi i}\oint_{C_R} \bigl(g_T(z) - g(z)\bigr)\, e^{zT}\!\left(1 + \frac{z^2}{R^2}\right)\frac{\mathrm{d} z}{z}.
\end{gathered}
$$

  在圆周 $|z| = R$ 上恒有

$$
\left|\frac{1}{z}\!\left(1 + \frac{z^2}{R^2}\right)\right|
    = \frac{1}{R^2}\left|\frac{R^2}{z} + z\right|
    = \frac{|\bar{z} + z|}{R^2} = \frac{2|\operatorname{Re} z|}{R^2},
$$

  分母 $|\operatorname{Re} z|$ 与分子的 $|\operatorname{Re} z|$ 正好相消。将 $C_R$ 拆为右半圆 $C_R^+ = C_R \cap \{\operatorname{Re} z \ge 0\}$ 与左弧 $C_R^- = C_R \cap \{\operatorname{Re} z \le 0\}$：

- *右半圆 $C_R^+$*：结合 $|e^{zT}| = e^{T\operatorname{Re} z}$ 与第一尾估计，积分模长至多为 $\frac{1}{2\pi}\cdot \frac{\|f\|_\infty}{\operatorname{Re} z}\cdot \frac{2\operatorname{Re} z}{R^2}\cdot \pi R = \frac{\|f\|_\infty}{R}$。
- *左弧 $C_R^-$ 上的 $g_T$ 项*：因 $g_T$ 为整函数，由 Cauchy 定理可将 $C_R^-$ 向左同伦变形至完整左半圆 $\{|z|=R,\, \operatorname{Re} z \le 0\}$。复用第二尾估计与同一恒等式，其贡献同样至多为 $\frac{\|f\|_\infty}{R}$。
- *左弧 $C_R^-$ 上的 $g$ 项*：在 $C_R^-$ 上除两个端点 $\pm iR$ 外处处有 $\operatorname{Re} z < 0$，故被积函数被常数 $M_R$ 一致控制且逐点随 $T \to \infty$ 指数衰减至 $0$，由控制收敛定理（卷三第 4 章）其积分趋于 $0$。

  三项汇总得 $\limsup_{T\to\infty}|g_T(0) - g(0)| \le \frac{2\|f\|_\infty}{R}$。令 $R \to \infty$ 即证 $\lim_{T\to\infty} g_T(0) = g(0)$。

  **(2) 素数定理的完整推演**：定义素数 Dirichlet 级数 $\Phi(s) \coloneqq \sum_p \frac{\ln p}{p^s}$。对 $\ln\zeta(s) = -\sum_p \ln(1 - p^{-s})$ 逐项求导得

$$
-\frac{\zeta'(s)}{\zeta(s)} = \sum_{p} \frac{\ln p}{p^s - 1}
    = \Phi(s) + \sum_{p} \frac{\ln p}{p^s(p^s - 1)}.
$$

  右末项在每个闭半平面 $\operatorname{Re} s \ge \frac{1}{2}+\varepsilon$（$\varepsilon>0$）绝对一致收敛从而全纯；由卷三第 8.2 节 $\zeta(s)$ 解析延拓公式与定理 2.4，$-\frac{\zeta'(s)}{\zeta(s)} - \frac{1}{s-1}$ 在 $\operatorname{Re} s \ge 1$ 上无极点，故 $\Phi(s) - \frac{1}{s-1}$ 解析延拓至包含 $\operatorname{Re} s \ge 1$ 的开邻域。另一方面，分部求和与换元 $x = e^t$ 给出 $\frac{\Phi(s)}{s} = \int_0^\infty \vartheta(e^t)e^{-st}\,\mathrm{d} t$（$\operatorname{Re} s > 1$）。

  令 $f(t) \coloneqq \vartheta(e^t)e^{-t} - 1$。由例 2.3 知 $|f(t)| \le 4$ 有界，其 Laplace 变换 $g(z) = \frac{\Phi(z+1)}{z+1} - \frac{1}{z}$ 解析延拓至 $\operatorname{Re} z \ge 0$ 的开邻域。调用 (1) 立得 $\int_0^\infty (\vartheta(e^t)e^{-t}-1)\,\mathrm{d} t = \int_1^\infty \frac{\vartheta(x) - x}{x^2}\,\mathrm{d} x$ 收敛。反证 $\vartheta(x)\sim x$：若存在 $\alpha > 1$ 与任意大的 $x$ 使 $\vartheta(x) > \alpha x$，由 $\vartheta$ 单调递增知

$$
\int_{x}^{\alpha x} \frac{\vartheta(t) - t}{t^2}\,\mathrm{d} t
    \ge \int_{x}^{\alpha x} \frac{\alpha x - t}{t^2}\,\mathrm{d} t
    = \alpha - 1 - \ln\alpha > 0,
$$

  与积分收敛的 Cauchy 尾趋零矛盾；同理若存在 $\beta \in (0,1)$ 与任意大的 $x$ 使 $\vartheta(x) < \beta x$，在 $[\beta x, x]$ 上积分 $\le 1 - \beta + \ln\beta < 0$ 亦矛盾。故 $\vartheta(x) \sim x$，结合命题 2.2 即得 $\pi(x) \sim \operatorname{Li}(x) \sim x/\ln x$。 $\blacksquare$

## 2.2 定量无零点区域、Perron 显式公式与 Mertens 估计

要将 $\pi(x)\sim \operatorname{Li}(x)$ 推进为带定量误差阶的渐近公式，需要两个核心工具：定量截断的 Perron 反演公式，以及向临界带内部推进的 de la Vallée Poussin 无零点区域。

> [!IMPORTANT] 引理 2.6（定量截断 Perron 反演公式）
> 对任意实数 $y > 0$、$c > 0$ 与 $T > 0$，记指示函数 $\delta(y) \coloneqq 1$（$y > 1$），$\frac{1}{2}$（$y = 1$），$0$（$0 < y < 1$）。则
>
> $$
> \left|\frac{1}{2\pi i}\int_{c-iT}^{c+iT} \frac{y^s}{s}\,\mathrm{d} s - \delta(y)\right|
>   \le
>   \begin{cases}
>     y^c \min\!\left(1,\, \dfrac{1}{T|\ln y|}\right), & y \neq 1, \\[8pt]
>     \dfrac{c}{T}, & y = 1.
>   \end{cases}
> $$

**证明.** 当 $y = 1$ 时，直接参数化 $s = c + it$ 得 $\frac{1}{2\pi i}\int_{c-iT}^{c+iT}\frac{\mathrm{d} s}{s} = \frac{1}{\pi}\arctan(T/c)$，由 $\frac{1}{2} - \frac{1}{\pi}\arctan(T/c) = \frac{1}{\pi}\arctan(c/T) \le \frac{c}{\pi T} < \frac{c}{T}$。

当 $0 < y < 1$ 时，向右闭合矩形 $[c\pm iT, M\pm iT]$ 并令 $M\to+\infty$：因被积函数在右侧全纯且 $y^M\to 0$，积分化为两条水平射线之和

$$
\left|\frac{1}{2\pi i}\int_{c-iT}^{c+iT}\frac{y^s}{s}\,\mathrm{d} s\right|
  \le \frac{1}{\pi}\int_c^\infty \frac{y^\sigma}{\sqrt{\sigma^2+T^2}}\,\mathrm{d}\sigma
  \le \frac{1}{\pi T}\int_c^\infty e^{\sigma\ln y}\,\mathrm{d}\sigma
  = \frac{y^c}{\pi T|\ln y|}.
$$

同时改用以原点为心、半径 $R=\sqrt{c^2+T^2}$ 的右圆弧 $\{Re^{i\theta} : |\theta|\le \arccos(c/R)\}$ 闭合：其上 $\operatorname{Re} s \ge c$，故恒有 $|y^s| \le y^c$ 且弧长小于 $\pi R$，从而 $|I| \le \frac{1}{2\pi}\cdot \frac{y^c}{R}\cdot \pi R = \frac{y^c}{2} < y^c$。

当 $y > 1$ 时，向左闭合矩形 $[-M\pm iT, c\pm iT]$ 并令 $M\to+\infty$，仅拾取原点处留数 $1$；水平射线给出误差界 $\frac{y^c}{\pi T\ln y}$，而左侧大圆弧给出误差界 $y^c$。综合三者即证。 $\blacksquare$

> [!IMPORTANT] 定理 2.7（de la Vallée Poussin 无零点区域与 von Mangoldt 显式公式）
> 1. **（de la Vallée Poussin 无零点区域）** 存在绝对常数 $c > 0$，使得 $\zeta(\sigma + it) \neq 0$ 在如下无零点区域内处处成立：
>
> $$
> \sigma \ge 1 - \frac{c}{\ln(|t| + 2)}.
> $$
>
>     由此推出带定量误差项的素数定理（存在常数 $c' > 0$）：
>
> $$
> \psi(x) = x + O\!\left(x e^{-c'\sqrt{\ln x}}\right),
>       \qquad
>       \pi(x) = \operatorname{Li}(x) + O\!\left(x e^{-c'\sqrt{\ln x}}\right).
> $$
> 2. **（von Mangoldt 显式公式）** 对一切实数 $x > 1$，精确成立
>
> $$
> \psi_0(x) = x - \sum_{\rho} \frac{x^\rho}{\rho} - \ln(2\pi) - \frac{1}{2}\ln\bigl(1 - x^{-2}\bigr),
> $$
>
>     其中求和按对称截断 $\lim_{T\to\infty}\sum_{|\operatorname{Im}\rho| \le T}$ 遍历 $\zeta(s)$ 的全体非平凡零点 $\rho$（计重数），末项 $-\frac{1}{2}\ln(1-x^{-2}) = \sum_{m=1}^\infty \frac{x^{-2m}}{2m}$ 来自负偶数平凡零点 $s = -2m$，常数项 $-\ln(2\pi) = -\frac{\zeta'(0)}{\zeta(0)}$ 来自原点。

**核心推导机制.** **(1)** 完备整函数 $s(s-1)\xi(s)$ 具有增长阶 $1$，由 Hadamard 分解（卷三第 8.1 节）取对数导数得

$$
-\frac{\zeta'}{\zeta}(s) = \frac{1}{s-1} - \sum_\rho \frac{1}{s-\rho} + O\bigl(\ln(|t|+2)\bigr)
$$

  （在 $\sigma \in (1, 2]$、$|t| \ge 2$ 上），其中每个非平凡零点 $\rho$ 满足 $\operatorname{Re}\rho \in (0, 1)$，故 $\operatorname{Re}\frac{1}{s-\rho} = \frac{\sigma - \operatorname{Re}\rho}{|s-\rho|^2} > 0$。若存在非平凡零点 $\rho_0 = \beta + it$（$|t| \ge 2$），则仅保留 $\rho_0$ 的正贡献得 $-\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + it) \le C\ln(|t|+2) - \frac{1}{\sigma - \beta}$，而 $-\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + 2it) \le C\ln(|t|+2)$ 且 $-\frac{\zeta'}{\zeta}(\sigma) \le \frac{1}{\sigma - 1} + C$。将其代入源于 $3 + 4\cos\theta + \cos 2\theta \ge 0$ 的不等式

$$
-3\frac{\zeta'}{\zeta}(\sigma) - 4\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + it)
    - \operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + 2it) \ge 0,
$$

  立得 $\frac{4}{\sigma - \beta} \le \frac{3}{\sigma - 1} + 8C\ln(|t|+2)$。取 $\sigma = 1 + \frac{\delta}{\ln(|t|+2)}$（选 $\delta \in (0, 1)$ 使 $8C\delta < \frac{1}{2}$），解出 $\sigma - \beta \ge \frac{4\delta}{(3 + 1/2)\ln(|t|+2)} = \frac{8\delta}{7\ln(|t|+2)}$，即 $1 - \beta \ge \frac{\delta}{7\ln(|t|+2)}$（对 $|t| < 2$ 由紧集与定理 2.4 补全）。

  **(2)** 在 $\operatorname{Re} s > 1$ 上对 $-\frac{\zeta'(s)}{\zeta(s)} = \sum_{n=1}^\infty \Lambda(n) n^{-s}$ 应用引理 2.6（取 $c = 1 + 1/\ln x$，并取截断高度 $T \ge 2$ 远离零点使 $|\operatorname{Im}\rho - T| \gg 1/\ln T$）得截断显式公式

$$
\psi(x) = x - \sum_{|\operatorname{Im}\rho|\le T} \frac{x^\rho}{\rho} + O\!\left(\frac{x\ln^2(xT)}{T} + \ln x\right).
$$

  将 (1) 的无零点区域代入每个非平凡零点（利用 $N(T) = O(T\ln T)$ 及零点实部 $\le 1 - c/\ln(T+2)$），得

$$
\left|\sum_{|\operatorname{Im}\rho|\le T}\frac{x^\rho}{\rho}\right|
    \ll x^{1 - c/\ln(T+2)}\sum_{|\operatorname{Im}\rho|\le T}\frac{1}{|\rho|}
    \ll x\exp\!\left(-\frac{c\ln x}{\ln(T+2)}\right)\ln^2 T.
$$

  平衡两误差项的指数 $\frac{c\ln x}{\ln T} \approx \ln T$，取 $\ln T = \sqrt{c\ln x}+o(1)$ 即得 $\psi(x) = x + O(x e^{-c'\sqrt{\ln x}})$（再经命题 2.2 与分部求和转至 $\pi(x) - \operatorname{Li}(x)$）。另一方面，固定 $x > 1$ 令 $T \to \infty$ 并把围道向左推至 $\operatorname{Re} s \to -\infty$，留数定理依次拾取 $s=1$（留数 $x$）、全体非平凡零点 $\rho$（$-x^\rho/\rho$）、$s=0$（$-\zeta'(0)/\zeta(0) = -\ln(2\pi)$）以及负偶数平凡零点 $s=-2m$（$x^{-2m}/(2m)$），精确得出 von Mangoldt 显式公式。 $\blacksquare$

> [!IMPORTANT] 命题 2.8（Mertens 第一、第二定理）
> 当 $x \ge 2$ 时，成立如下渐近估计（其中 $B_1$ 为 Mertens 常数）：
>
> $$
> \begin{aligned}
> \sum_{p \le x} \frac{\ln p}{p} &= \ln x + O(1), \\
>   \sum_{p \le x} \frac{1}{p} &= \ln\ln x + B_1 + O\!\left(\frac{1}{\ln x}\right), \\
>   \prod_{p \le x} \left(1 - \frac{1}{p}\right) &\sim \frac{e^{-\gamma}}{\ln x},
> \end{aligned}
> $$
>
> 其中 $\gamma \approx 0.577216$ 为 Euler–Mascheroni 常数。

**证明.** 对 $\ln(\lfloor x\rfloor!) = \sum_{n\le x}\Lambda(n)\lfloor x/n\rfloor$ 运用 Stirling 近似 $\ln(\lfloor x\rfloor!) = x\ln x - x + O(\ln x)$ 与 $\lfloor x/n\rfloor = x/n + O(1)$，并由 $\psi(x) = O(x)$ 控制误差项：

$$
x\ln x + O(x) = x\sum_{n\le x}\frac{\Lambda(n)}{n} + O(\psi(x))
  = x\sum_{p\le x}\frac{\ln p}{p} + x\sum_{p\le x}\sum_{k\ge 2}\frac{\ln p}{p^k} + O(x).
$$

因 $\sum_p \sum_{k\ge 2}\frac{\ln p}{p^k} = \sum_p \frac{\ln p}{p(p-1)} < \infty$ 收敛，除以 $x$ 立得第一定理 $M_1(x) \coloneqq \sum_{p\le x}\frac{\ln p}{p} = \ln x + R(x)$（$R(x) = O(1)$）。

对第二定理作分部求和：

$$
\begin{aligned}
\sum_{p\le x}\frac{1}{p}
  &= \frac{M_1(x)}{\ln x} + \int_2^x \frac{M_1(t)}{t\ln^2 t}\,\mathrm{d} t \\
  &= 1 + \frac{R(x)}{\ln x} + \int_2^x \frac{\mathrm{d} t}{t\ln t} + \int_2^x \frac{R(t)}{t\ln^2 t}\,\mathrm{d} t.
\end{aligned}
$$

因 $R(t) = O(1)$，广义积分 $\int_2^\infty \frac{R(t)}{t\ln^2 t}\,\mathrm{d} t$ 绝对收敛且尾项 $\int_x^\infty = O(1/\ln x)$；而 $\int_2^x \frac{\mathrm{d} t}{t\ln t} = \ln\ln x - \ln\ln 2$。整理即得 $\ln\ln x + B_1 + O(1/\ln x)$。第三式则将 $-\ln\prod_{p\le x}(1-1/p) = \sum_{p\le x}\frac{1}{p} + \sum_{p\le x}\sum_{k\ge 2}\frac{1}{kp^k}$ 取指数即得量级 $c/\ln x$（精确常数 $e^{-\gamma}$ 由 $\zeta(s)$ 在 $s\to 1^+$ 的 Abel 比较确定）。 $\blacksquare$

#### 例 2.9（第一对非平凡零点驱动的振荡波）

在 von Mangoldt 显式公式中，第一对共轭非平凡零点为 $\rho_1, \bar\rho_1 \approx \frac{1}{2} \pm 14.134725i$。它们对 $\psi_0(x) - x$ 的合成贡献为

$$
-\left(\frac{x^{\rho_1}}{\rho_1} + \frac{x^{\bar\rho_1}}{\bar\rho_1}\right)
  = -\frac{2\sqrt{x}}{|\rho_1|}\cos\bigl(\gamma_1\ln x - \arg\rho_1\bigr),
$$

其中 $\gamma_1 = 14.134725$，$2/|\rho_1| \approx 0.1414$。在 $\ln x$ 尺度上这表现为波长 $2\pi/\gamma_1 \approx 0.4445$ 的余弦振荡，振幅随 $\sqrt{x}$ 增长。所有零点叠加恰好在每个素数幂 $x = p^k$ 处同步相干，重建出高度为 $\ln p$ 的阶跃函数。

## 2.3 Dirichlet 特征、$L(1,\chi)\neq 0$ 与等差数列素数

将素数定理推广到等差数列 $\{qk + a\}$（$\gcd(a,q)=1$），需要将 Riemann $\zeta(s)$ 替换为模 $q$ 乘法群 $({\mathbb{Z}}/q{\mathbb{Z}})^\times$ 特征标扭转出的 Dirichlet $L$-函数。

> [!NOTE] 定义 2.10（Dirichlet 特征与 Dirichlet $L$-函数）
> 固定正整数 $q \ge 1$。模 $q$ 的**Dirichlet 特征**是一个函数 $\chi : {\mathbb{Z}} \to {\mathbb{C}}$，由有限阿贝尔群 $({\mathbb{Z}}/q{\mathbb{Z}})^\times$ 的一个群特征 $\chi : ({\mathbb{Z}}/q{\mathbb{Z}})^\times \to S^1$ 延拓而来（对 $\gcd(n,q)>1$ 规定 $\chi(n)=0$）。主特征 $\chi_0$ 对所有互素 $n$ 取 $1$。对 $\operatorname{Re} s > 1$，定义其 **Dirichlet $L$-函数**及 Euler 乘积为
>
> $$
> L(s, \chi) \coloneqq \sum_{n=1}^\infty \frac{\chi(n)}{n^s}
>   = \prod_p \left(1 - \frac{\chi(p)}{p^s}\right)^{-1}.
> $$
>
> 对任意非主特征 $\chi \neq \chi_0$，由特征正交性知部分和 $S(x) \coloneqq \sum_{n\le x}\chi(n)$ 一致有界（$|S(x)| \le \varphi(q)$），故经 Abel 分部求和 $L(s,\chi) = s\int_1^\infty S(t)t^{-s-1}\,\mathrm{d} t$ 解析延拓为半平面 $\operatorname{Re} s > 0$ 上的全纯函数。

> [!IMPORTANT] 定理 2.11（$L(1,\chi)\neq 0$ 与等差数列素数定理）
> 设 $q \ge 1$，$\chi$ 为任意模 $q$ Dirichlet 特征。
>
> 1. 若 $\chi \neq \chi_0$，则对一切实数 $t \in {\mathbb{R}}$ 均有 $L(1 + it, \chi) \neq 0$；特别地，$L(1, \chi) \neq 0$。
> 2. （Dirichlet 等差数列素数定理）对任意满足 $\gcd(a,q)=1$ 的整数 $a$，等差数列 $\{qk+a : k\ge 0\}$ 包含无穷多素数，且满足渐近分布
>
> $$
> \pi(x; q, a) \coloneqq \#\{p \le x : p \equiv a \pmod q\}
>     \sim \frac{1}{\varphi(q)}\frac{x}{\ln x} \qquad (x \to \infty).
> $$

**证明.** **(1) 边界线无零点**：先证 $L(1,\chi) \neq 0$。

- *复特征情形（$\chi^2 \neq \chi_0$）*：考虑乘积 $Z_q(s) \coloneqq \prod_\psi L(s, \psi)$（遍历全部 $\varphi(q)$ 个模 $q$ 特征）。对 $\sigma > 1$，特征正交性给出

$$
\ln Z_q(\sigma) = \sum_{p\nmid q}\sum_{k=1}^\infty \frac{1}{kp^{k\sigma}}\sum_\psi \psi(p^k)
    = \varphi(q)\sum_{\substack{p^k \equiv 1\pmod q}} \frac{1}{kp^{k\sigma}} \ge 0,
$$

  故 $Z_q(\sigma) \ge 1$。若 $L(1,\chi) = 0$，则因 $\overline{L(1,\chi)} = L(1,\bar\chi)$ 且 $\bar\chi \neq \chi$，必同时有 $L(1,\bar\chi) = 0$，产生至少 $2$ 阶零点；而因子中仅有 $L(s, \chi_0) = \zeta(s)\prod_{p\mid q}(1-p^{-s})$ 在 $s=1$ 有一阶极点，故 $\lim_{\sigma\to 1^+} Z_q(\sigma) = 0$，与 $Z_q(\sigma)\ge 1$ 矛盾。
- *实非主特征情形（$\chi^2 = \chi_0,\ \chi\neq\chi_0$）*：采用 Landau 论证。考察亚纯函数 $G(s) \coloneqq \zeta(s)L(s,\chi) = \sum_{n=1}^\infty f(n)n^{-s}$（$\operatorname{Re} s > 1$），其中积性系数 $f(n) = \sum_{d\mid n}\chi(d)$ 满足：对素数幂 $p^k$，$f(p^k) = \sum_{j=0}^k \chi(p)^j$，因 $\chi(p)\in\{-1, 0, 1\}$ 故恒有 $f(p^k) \ge 0$，且当 $k$ 为偶数时 $f(p^k) \ge 1$；从而对一切 $n$ 有 $f(n) \ge 0$ 且对一切完全平方数 $n=m^2$ 有 $f(m^2) \ge 1$。反设 $L(1,\chi) = 0$，它恰好抵消 $\zeta(s)$ 在 $s=1$ 的一阶极点，故 $G(s)$ 在整个右半平面 $\operatorname{Re} s > 0$ 全纯。在 $s = 2$ 处作 Taylor 展开 $G(s) = \sum_{r=0}^\infty \frac{(-1)^r G^{(r)}(2)}{r!}(2-s)^r$，其收敛半径至少为 $2$，故在 $s = 1/2$ 处绝对收敛。由于非负系数允许由 Tonelli 定理交换求和次序：

$$
\infty > G(1/2)
    = \sum_{r=0}^\infty \frac{(3/2)^r}{r!}\sum_{n=1}^\infty \frac{f(n)(\ln n)^r}{n^2}
    = \sum_{n=1}^\infty \frac{f(n)}{n^{1/2}}
    \ge \sum_{m=1}^\infty \frac{f(m^2)}{m}
    \ge \sum_{m=1}^\infty \frac{1}{m} = \infty,
$$

  矛盾。因此必有 $L(1,\chi) \neq 0$。

对于 $t \neq 0$，复用定理 2.4 的三角恒等式：

$$
\ln\bigl|L^3(\sigma, \chi_0)\, L^4(\sigma+it, \chi)\, L(\sigma+2it, \chi^2)\bigr|
  = \sum_{n=1}^\infty \frac{c_n\chi_0(n)}{n^\sigma}\bigl[3 + 4\cos\theta_n + \cos(2\theta_n)\bigr] \ge 0,
$$

其中 $\theta_n = t\ln n - \arg\chi(n)$（对 $\chi(n)=0$ 项贡献为 $0$）。若 $L(1+it, \chi) = 0$，则因子 $L^4(s+it,\chi)$ 给出 $\ge 4$ 阶零点，而无论 $\chi^2 = \chi_0$（在 $s=1$ 处因 $t\neq 0$ 无极点）还是 $\chi^2\neq\chi_0$，其余因子在 $s=1$ 的总极点阶至多 $3$（来自 $L^3(s,\chi_0)$），矛盾。故 $L(1+it, \chi)\neq 0$。

**(2) 等差数列渐近密度**：定义 $\vartheta(x; q, a) \coloneqq \sum_{p\le x,\, p\equiv a\pmod q}\ln p$ 与 $\Phi_\chi(s) \coloneqq \sum_p \chi(p)\frac{\ln p}{p^s}$。由群特征正交关系，

$$
\vartheta(x; q, a) = \frac{1}{\varphi(q)}\sum_{\chi\bmod q} \overline{\chi(a)}\,\vartheta_\chi(x),
  \qquad
  \vartheta_\chi(x) \coloneqq \sum_{p\le x}\chi(p)\ln p.
$$

对每个特征 $\chi$，由 (1) 知 $-\frac{L'(s,\chi)}{L(s,\chi)}$ 在 $\operatorname{Re} s \ge 1$ 上除主特征在 $s=1$ 的一阶极点外全纯。直接对 $f_\chi(t) \coloneqq \vartheta_\chi(e^t)e^{-t} - \mathbf{1}_{\chi=\chi_0}$（由例 2.3 一致有界）应用定理 2.5(1)，得 $\int_1^\infty \frac{\vartheta_\chi(x) - \mathbf{1}_{\chi=\chi_0} x}{x^2}\,\mathrm{d} x$ 收敛；按正交性线性组合立得 $\int_1^\infty \frac{\vartheta(x; q, a) - x/\varphi(q)}{x^2}\,\mathrm{d} x$ 收敛。再由 $\vartheta(x; q, a)$ 单调递增重复定理 2.5(2) 的反证步骤，即证 $\vartheta(x; q, a) \sim x/\varphi(q)$，从而 $\pi(x; q, a) \sim \frac{1}{\varphi(q)}\frac{x}{\ln x}$。 $\blacksquare$

> **注 2.12（Riemann 猜想、广义 Riemann 猜想与跨卷接口）**：

1. **Riemann 猜想（RH）与最优误差阶**：若 $\zeta(s)$ 在半平面 $\operatorname{Re} s > \sigma$（$\frac{1}{2}\le\sigma<1$）无零点，则显式公式立刻给出 $|\pi(x) - \operatorname{Li}(x)| \le C_\sigma x^\sigma \ln x$。**Riemann 猜想**断言全部非平凡零点均位于临界线 $\operatorname{Re} s = \frac{1}{2}$ 上，等价于最优误差界 $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\ln x)$。
2. **广义 Riemann 猜想（GRH）与 Siegel 零点**：若将 RH 推广至一切 Dirichlet $L(s,\chi)$，则对所有互素 $(q,a)$ 成立 $\psi(x;q,a) = x/\varphi(q) + O(\sqrt{x}\ln^2(qx))$；无条件情形下，实特征可能存在的极靠近 $1$ 的实零点（Siegel 零点）是解析数论的核心障碍之一（详见第 11 章）。
3. **跨卷直连**：本章的 $\zeta(s)$、$L$-函数与显式公式直连**卷六第 1 章**（数域上的 Dedekind $\zeta_K(s)$）、**卷六第 3 章**（模形式 $L$-函数与 Langlands 纲领）及后续**第 11–12 章**（零点密度、临界线矩与筛法）。

> [!WARNING] 素数分布与陶伯定理中的三类常见误区
> 1. **误以为 $\pi(x) < \operatorname{Li}(x)$ 永远成立**：本章采用从 $2$ 起积分的定义，已有 $\pi(2)=1>\operatorname{Li}(2)=0$。更重要的是，Littlewood 定理给出 $\pi(x) - \operatorname{Li}(x)=\Omega_\pm\bigl(\sqrt{x}\ln\ln\ln x / \ln x\bigr)$，即在两列趋于无穷的点上分别有正、负两种达到该量级的偏差，因而差值会无穷多次变号。
> 2. **忽视 Perron 截断与实特征障碍**：在引理 2.6 中，若直接取 $x\in{\mathbb{Z}}$ 处未平均的 $\psi(x)$ 会与左端 $\psi_0(x)$ 相差 $\frac{1}{2}\Lambda(x)$；在证明 $L(1,\chi)\neq 0$ 时，不能直接套用 $3+4\cos\theta+\cos 2\theta$（因实特征 $\chi^2=\chi_0$ 使 $L(s,\chi^2)$ 在 $s=1$ 也产生极点，极点总阶变为 $3+1=4$ 恰与零点抵消），必须另行使用 Landau 论证或类数公式。
> 3. **误将 $\vartheta(x) \sim x$ 仅靠 $\int_1^\infty \frac{\vartheta(x)-x}{x^2}\,\mathrm{d} x$ 收敛推出**：Newman 定理的尾部转化中“$\vartheta(x)$ 单调非降”不可或缺；若替换为一般振荡有界函数，反常积分收敛并不推出逐点趋零（如 $\sin(e^t)$）。

## 2.4 数值实验：$\zeta(\frac{1}{2}+it)$ 零点追踪与素数计数误差

### Python / NumPy / SciPy：Borwein 加速 $\zeta$ 零点与 $\pi(x)$ 误差对照

```python
import math
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import expi

def make_zeta_borwein(n: int = 35):
    c = [n * math.factorial(n + j - 1) * (4 ** j)
         // (math.factorial(n - j) * math.factorial(2 * j))
         for j in range(n + 1)]
    d = [sum(c[:k + 1]) for k in range(n + 1)]
    dn = d[n]
    w = np.array([((-1) ** k) * (dn - d[k]) / dn for k in range(n)])
    ks = np.arange(1, n + 1, dtype=float)
    def zeta(s: complex) -> complex:
        eta = np.sum(w * (ks ** (-complex(s))))
        return eta / (1.0 - 2.0 ** (1.0 - complex(s)))
    return zeta

def demo_zeta_zeros() -> None:
    zeta = make_zeta_borwein(35)
    print("--- 1. First 5 nontrivial zeros on Re(s) = 1/2 ---")
    ts = np.linspace(12.0, 35.0, 2301)
    mags = np.array([abs(zeta(0.5 + 1j * t)) for t in ts])
    idx = 0
    for i in range(1, len(ts) - 1):
        if (mags[i] < mags[i - 1] and mags[i] < mags[i + 1] and mags[i] < 0.2):
            res = minimize_scalar(lambda t: abs(zeta(0.5 + 1j * t)),
                                  bounds=(ts[i - 1], ts[i + 1]), method="bounded")
            idx += 1
            print(f"zero {idx}: t={res.x:.6f}, |zeta|={res.fun:.2e}")

def demo_pnt_errors() -> None:
    print("\n--- 2. Prime counting pi(x) vs x/ln(x) vs Li(x) ---")
    nmax = 1000000
    is_p = np.ones(nmax + 1, dtype=bool)
    is_p[:2] = False
    for p in range(2, int(nmax ** 0.5) + 1):
        if is_p[p]:
            is_p[p * p :: p] = False
    pi_arr = np.cumsum(is_p)
    for exp in [2, 3, 4, 5, 6]:
        x = 10 ** exp
        px = int(pi_arr[x])
        pnt = x / math.log(x)
        li_x = float(expi(math.log(x)) - expi(math.log(2.0)))
        print(f"x=10^{exp}: pi={px:6d}, pi/(x/lnx)={px/pnt:.5f}, "
              f"err_pnt={(px-pnt)/px:+.4f}, err_Li={(px-li_x)/px:+.5f}")

if __name__ == "__main__":
    demo_zeta_zeros()
    demo_pnt_errors()
```

> [!NOTE] 多维视角与跨卷贯通：解析数论、复分析与代数 $L$-函数
> 1. **与卷三复分析和调和分析的界面**：本章直接承接卷三第 8 章 $\Gamma/\zeta$ 解析延拓与 Hadamard 分解，并把围道积分与 Mellin 变换化为算术计数的精确谱分解。
> 2. **与本卷第 1、3、11–12 章的串联**：$\zeta(s)$ 与 Dirichlet $L(s,\chi)$ 是 Dedekind $\zeta_K(s)$（第 1 章）与模形式 $L(f,s)$（第 3 章）的一维模型；定量无零点区域、Siegel 零点与零点密度则在第 11 章全面展开，并与第 12 章筛法协同控制短区间与等差数列中的素数分布。

## 本章习题

1. **2.1** **[基础]**  验证 von Mangoldt 恒等式 $\sum_{d\mid n} \Lambda(d) = \ln n$（对一切 $n \ge 1$），并据此证明在 $\operatorname{Re} s > 1$ 上成立 $-\zeta'(s)/\zeta(s) = \sum_{n=1}^\infty \Lambda(n) n^{-s}$ 与 $\ln\zeta(s) = \sum_{n=2}^\infty \frac{\Lambda(n)}{\ln n} n^{-s}$。
2. **2.2** **[基础]**  按例 2.3 的思路，精确证明对一切 $n \ge 1$ 均有 $\vartheta(2n) - \vartheta(n) \le (2\ln 2)n$，再用归纳法证明对一切实数 $x \ge 1$ 均有 $\vartheta(x) \le (4\ln 2)x$（提示：取 $n$ 为偶数/奇数分别缩减区间）。
3. **2.3** **[进阶]**  证明若单调非降函数 $g:[1,\infty)\to[0,\infty)$ 满足 $\int_1^\infty \frac{g(x)-x}{x^2}\,\mathrm{d} x$ 收敛，则必有 $\lim_{x\to\infty} g(x)/x = 1$（补全定理 2.5(2) 中的上下极限两个反证不等式 $\alpha - 1 - \ln\alpha > 0$ 与 $1 - \beta + \ln\beta < 0$）；再举出一个非单调函数 $g:[1,\infty)\to[0,\infty)$（且 $g(x)/x$ 有界），使 $\int_1^\infty \frac{g(x)-x}{x^2}\,\mathrm{d} x$ 收敛但 $\lim_{x\to\infty} g(x)/x$ 不存在。
4. **2.4** **[进阶]**  利用 Mertens 第一、第二定理（命题 2.8）与素数幂计数证明函数 $\omega(n) \coloneqq \#\{p : p\mid n\}$（互异素因子个数）在 $[1, x]$ 上的均值与方差满足 Hardy–Ramanujan 估计：

$$
\frac{1}{x}\sum_{n\le x}\omega(n) = \ln\ln x + O(1),
    \qquad
    \frac{1}{x}\sum_{n\le x}\bigl(\omega(n) - \ln\ln x\bigr)^2 = O(\ln\ln x)
$$

  （注：精确主项为 $\ln\ln x$，这就是 Turán 简洁证明）。
5. **2.5** **[挑战]**  证明对模 $4$ 非主实特征 $\chi_{-4}(n) = (-1)^{(n-1)/2}$（奇 $n$）与模 $3$ 非主实特征 $\chi_{-3}(n) = \left(\frac{n}{3}\right)$，精确成立

$$
L(1, \chi_{-4}) = \frac{\pi}{4}, \qquad L(1, \chi_{-3}) = \frac{\pi}{3\sqrt{3}},
$$

  并利用 Abel 延拓与定理 2.11(1) 证明它们在 $\{4k+1\}, \{4k+3\}$ 与 $\{3k+1\}, \{3k+2\}$ 中各自导出渐近密度 $\frac{1}{2}\frac{x}{\ln x}$。
6. **2.6** **[编程]**  编写自包含 Python（NumPy / SciPy）程序完成三项数值检验：(a) 计算 $x = 10^2, 10^3, 10^4, 10^5$ 处的 $\pi(x), \vartheta(x), \psi(x)$ 并核验 $|\psi(x) - \vartheta(x)| / (\sqrt{x}\ln x) = O(1)$；(b) 计算 $\chi_{-4}$ 与 $\chi_{-3}$ 前 $50000$ 项部分和并验证其收敛至 $\pi/4$ 与 $\pi/(3\sqrt{3})$；(c) 在 $x \in [20, 200]$ 上对比 $\psi(x) - x$ 与前 $20$ 对非平凡零点重构出的显式公式近似值。
