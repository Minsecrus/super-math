# 第 2 章 素数定理、无零点区域与显式公式

> [!TIP] 从复平面解析延拓到素数宏观分布
> 在卷三·第 8 章建立了 Euler $\Gamma$ 函数与 Riemann $\zeta(s)$ 的 Euler 乘积、解析延拓及函数方程之后，本章将 $\zeta(s)$ 的零点分布转化为素数计数的精确渐近律：先证临界带右边界无零点，再经 Newman 复解析陶伯定理抵达素数定理（PNT），最后借助 Hadamard 分解与 Mellin–Perron 反演导出 de la Vallée Poussin 无零点区域与 von Mangoldt 显式公式。

## 2.1 边界线无零点、Newman 陶伯定理与素数定理（PNT）

> [!IMPORTANT] 定理 2.1（临界带右边界无零点）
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

> [!IMPORTANT] 定理 2.2（Newman 复解析陶伯定理与素数定理（PNT））
> 1. **Newman 陶伯定理**：设 $f : [0, \infty) \to {\mathbb{C}}$ 有界（$\|f\|_\infty < \infty$）且在任意有限区间分段连续。若其 Laplace 变换 $g(z) \coloneqq \int_0^\infty f(t) e^{-zt}\,\mathrm{d} t$（$\operatorname{Re} z > 0$）可全纯延拓至包含闭右半平面 $\{\operatorname{Re} z \ge 0\}$ 的某个开邻域 $\Omega$，则广义积分 $\int_0^\infty f(t)\,\mathrm{d} t$ 收敛且恰等于 $g(0)$。
> 2. **素数定理**（Prime Number Theorem）：记素数计数函数 $\pi(x) \coloneqq \#\{p \le x \mid p \text{ 素数}\}$ 与对数积分 $\operatorname{Li}(x) \coloneqq \int_2^x \frac{\mathrm{d} t}{\ln t}$，则当 $x \to \infty$ 时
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

  任固定大半径 $R > 0$。因虚轴闭线段 $[-iR, iR] \subset \Omega$ 紧致，存在 $\delta_R \in (0, R)$ 使被直线 $\operatorname{Re} z = -\delta_R$ 截出的“左平切圆盘”围道 $C_R \coloneqq \{|z| = R,\, \operatorname{Re} z \ge -\delta_R\} \cup \{\operatorname{Re} z = -\delta_R,\, |z| \le R\}$ 及其内部全落入 $\Omega$。现在对 $g_T(z) - g(z)$ 在 $C_R$ 上乘以辅助权因子 $e^{zT}(1 + z^2/R^2)$（在原点取值为 $1$），由 Cauchy 积分公式得

$$
\begin{gathered}
g_T(0) - g(0) \\
    = \frac{1}{2\pi i}\oint_{C_R} \bigl(g_T(z) - g(z)\bigr)\, e^{zT}\!\left(1 + \frac{z^2}{R^2}\right)\frac{\mathrm{d} z}{z}.
\end{gathered}
$$

  该权因子的关键性质在于圆周 $|z| = R$ 上的恒等式：

$$
\begin{aligned}
\left|\frac{1}{z}\!\left(1 + \frac{z^2}{R^2}\right)\right|
    &= \frac{1}{R^2}\left|\frac{R^2}{z} + z\right| \\
    &= \frac{|\bar{z} + z|}{R^2} = \frac{2|\operatorname{Re} z|}{R^2},
\end{aligned}
$$

  分母 $|\operatorname{Re} z|$ 与分子的 $|\operatorname{Re} z|$ 正好相消。将 $C_R$ 拆为右半圆 $C_R^+ = C_R \cap \{\operatorname{Re} z \ge 0\}$ 与左弧 $C_R^- = C_R \cap \{\operatorname{Re} z \le 0\}$：

- *右半圆 $C_R^+$*：结合 $|e^{zT}| = e^{T\operatorname{Re} z}$ 与第一尾估计，积分模长至多为 $\frac{1}{2\pi}\cdot \frac{\|f\|_\infty}{\operatorname{Re} z}\cdot \frac{2\operatorname{Re} z}{R^2}\cdot \pi R = \frac{\|f\|_\infty}{R}$。
- *左弧 $C_R^-$ 上的 $g_T$ 项*：因 $g_T$ 整函数，由 Cauchy 定理可将 $C_R^-$ 向左同伦变形至完整左半圆 $\{|z|=R,\, \operatorname{Re} z \le 0\}$。复用第二尾估计与同一恒等式，其贡献同样至多为 $\frac{\|f\|_\infty}{R}$。
- *左弧 $C_R^-$ 上的 $g$ 项*：在 $C_R^-$ 上除两个端点 $\pm iR$ 外处处有 $\operatorname{Re} z < 0$，故被积函数被常数 $M_R$ 一致控制且逐点随 $T \to \infty$ 指数衰减至 $0$，由控制收敛定理（卷三·第 4 章）其积分趋于 $0$。

  三项汇总得 $\limsup_{T\to\infty}|g_T(0) - g(0)| \le \frac{2\|f\|_\infty}{R}$。令 $R \to \infty$ 即证 $\lim_{T\to\infty} g_T(0) = g(0)$。

  **(2) 素数定理的完整推演骨架**：定义 Chebyshev 函数 $\vartheta(x) \coloneqq \sum_{p \le x}\ln p$ 与素数 Dirichlet 级数 $\Phi(s) \coloneqq \sum_p \frac{\ln p}{p^s}$。
  *第一步（Chebyshev 线性上界）*：对任意正整数 $n$，所有满足 $n < p \le 2n$ 的素数必整除二项式系数 $\binom{2n}{n} = \frac{(2n)!}{(n!)^2}$，故 $\exp[\vartheta(2n)-\vartheta(n)] = \prod_{n<p\le 2n} p \le \binom{2n}{n} < 2^{2n}$，取对数得 $\vartheta(2n) - \vartheta(n) \le 2n\ln 2$，二进伸缩求和立得 $\vartheta(x) \le (4\ln 2) x < 3x$。
  *第二步（$\Phi(s)$ 的延拓与 Laplace 表示）*：对 $\ln\zeta(s) = -\sum_p \ln(1 - p^{-s})$ 逐项求导得

$$
-\frac{\zeta'(s)}{\zeta(s)} = \sum_{p} \frac{\ln p}{p^s - 1}
    = \Phi(s) + \sum_{p} \frac{\ln p}{p^s(p^s - 1)}.
$$

  右末项在 $\operatorname{Re} s > \frac{1}{2}$ 绝对一致收敛从而全纯；而由卷三·第 8.2 节 $\zeta(s)$ 解析延拓公式 与定理 2.1，$-\frac{\zeta'(s)}{\zeta(s)} - \frac{1}{s-1}$ 在 $\operatorname{Re} s \ge 1$ 上无极点，故 $\Phi(s) - \frac{1}{s-1}$ 解析延拓至包含 $\operatorname{Re} s \ge 1$ 的开邻域。另一方面，同卷三·第 8.2 节 $\zeta(s)$ 解析延拓公式 分部求和与换元 $x = e^t$ 给出 $\frac{\Phi(s)}{s} = \int_0^\infty \vartheta(e^t)e^{-st}\,\mathrm{d} t$（$\operatorname{Re} s > 1$）。
  *第三步（调用 Newman 定理得 $\vartheta(x) \sim x$）*：令 $f(t) \coloneqq \vartheta(e^t)e^{-t} - 1$，由第一步 $|f(t)| \le 4$ 有界，其 Laplace 变换

$$
g(z) = \frac{\Phi(z+1)}{z+1} - \frac{1}{z}
$$

  解析延拓至 $\operatorname{Re} z \ge 0$ 的开邻域。由 (1) 立得 $\int_0^\infty (\vartheta(e^t)e^{-t}-1)\,\mathrm{d} t = \int_1^\infty \frac{\vartheta(x) - x}{x^2}\,\mathrm{d} x$ 收敛。据此反证 $\vartheta(x) \sim x$：若存在 $\alpha > 1$ 与任意大 $x$ 使 $\vartheta(x) > \alpha x$，由 $\vartheta$ 递增知

$$
\begin{aligned}
\int_{x}^{\alpha x} \frac{\vartheta(t) - t}{t^2}\,\mathrm{d} t
    &\ge \int_{x}^{\alpha x} \frac{\alpha x - t}{t^2}\,\mathrm{d} t \\
    &= \alpha - 1 - \ln\alpha > 0,
\end{aligned}
$$

  与积分收敛的 Cauchy 尾趋零矛盾。同理若存在 $\beta \in (0,1)$ 与任意大 $x$ 使 $\vartheta(x) < \beta x$，在 $[\beta x, x]$ 上积分 $\le 1 - \beta + \ln\beta < 0$ 亦矛盾，故 $\lim_{x\to\infty} \vartheta(x)/x = 1$。
  *第四步（抵达 PNT）*：上界由 $\vartheta(x) \le \pi(x)\ln x$ 直接得 $\liminf \frac{\pi(x)\ln x}{x} \ge 1$；下界对任意 $\varepsilon \in (0,1)$ 截断 $\vartheta(x) \ge \sum_{x^{1-\varepsilon} < p \le x}\ln p \ge (1-\varepsilon)(\pi(x) - x^{1-\varepsilon})\ln x$，除以 $x$ 取上极限得 $(1-\varepsilon)\limsup \frac{\pi(x)\ln x}{x} \le 1$，令 $\varepsilon \to 0^+$ 即证 $\pi(x) \sim x/\ln x$；最后 L'H\^opital 法则立验 $\operatorname{Li}(x) \sim x/\ln x$。 $\blacksquare$

Newman 定理简洁地给出了 $\pi(x) \sim x/\ln x$，但未给出误差阶。若将定理 2.1 的三角不等式与 Hadamard 分解结合，便可把无零点线向临界带内部推进一段对数宽度的区域，并借助围道积分直接建立素数分布与 $\zeta$ 零点谱之间的精确桥梁：

> [!IMPORTANT] 定理 2.3（de la Vallée Poussin 无零点区域与 von Mangoldt 显式公式）
> 定义 von Mangoldt 函数 $\Lambda(n) \coloneqq \ln p$（若 $n = p^k$ 为素数幂，否则取 $0$）及第二 Chebyshev 函数 $\psi(x) \coloneqq \sum_{n \le x} \Lambda(n)$，在跳跃点处取左右极限均值 $\psi_0(x) \coloneqq \frac{1}{2}(\psi(x^+) + \psi(x^-))$。
>
> 1. **（de la Vallée Poussin 无零点区域）** 存在绝对常数 $c > 0$，使得 $\zeta(\sigma + it) \neq 0$ 在如下经典无零点区域内处处成立：
>
> $$
> \sigma \ge 1 - \frac{c}{\ln(|t| + 2)}.
> $$
>
>     由此推出带定量误差项的素数定理（存在常数 $c' > 0$）：
>
> $$
> \pi(x) = \operatorname{Li}(x) + O\!\left(x \exp\!\left(-c'\sqrt{\ln x}\right)\right).
> $$
> 2. **（von Mangoldt 显式公式）** 对一切实数 $x > 1$，精确成立
>
> $$
> \psi_0(x) = x - \sum_{\rho} \frac{x^\rho}{\rho} - \ln(2\pi) - \frac{1}{2}\ln\bigl(1 - x^{-2}\bigr),
> $$
>
>     其中求和按对称截断 $\lim_{T\to\infty}\sum_{|\operatorname{Im}\rho| \le T}$ 遍历 $\zeta(s)$ 的全体非平凡零点 $\rho$（计重数），末项 $-\frac{1}{2}\ln(1-x^{-2}) = \sum_{m=1}^\infty \frac{x^{-2m}}{2m}$ 来自负偶数平凡零点 $s = -2m$，常数项 $-\ln(2\pi) = -\frac{\zeta'(0)}{\zeta(0)}$ 来自原点。

**核心推导机制.** **(1)** 完备整函数 $s(s-1)\xi(s)$ 具有增长阶 $1$，由 Hadamard 分解（卷三·第 8.1 节 Hadamard 分解定理）取对数导数得 $-\frac{\zeta'}{\zeta}(s) = \frac{1}{s-1} - \sum_\rho \frac{1}{s-\rho} + O(\ln(|t|+2))$（在 $\sigma \in (1, 2]$、$|t| \ge 2$ 上），其中每项满足 $\operatorname{Re}\frac{1}{s - \rho} > 0$。若存在非平凡零点 $\rho_0 = \beta + it$（$|t| \ge 2$），则仅保留 $\rho_0$ 的贡献得 $-\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + it) \le C\ln(|t|+2) - \frac{1}{\sigma - \beta}$，而 $-\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + 2it) \le C\ln(|t|+2)$ 且 $-\frac{\zeta'}{\zeta}(\sigma) \le \frac{1}{\sigma - 1} + C$。将其代入源于 $3 + 4\cos\theta + \cos 2\theta \ge 0$ 的对数导数不等式

$$
-3\frac{\zeta'}{\zeta}(\sigma) - 4\operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + it)
    - \operatorname{Re}\frac{\zeta'}{\zeta}(\sigma + 2it) \ge 0,
$$

  立得 $\frac{4}{\sigma - \beta} \le \frac{3}{\sigma - 1} + 8C\ln(|t|+2)$。取 $\sigma = 1 + \frac{\delta}{\ln(|t|+2)}$（$\delta$ 充分小使 $8C\delta < \frac{1}{2}$），解出 $1 - \beta \ge \frac{c}{\ln(|t|+2)}$（对 $|t| < 2$ 由紧集与定理 2.1 补全）。

  **(2)** 在 $\operatorname{Re} s > 1$ 上有 Dirichlet 级数 $-\frac{\zeta'(s)}{\zeta(s)} = \sum_{n=1}^\infty \Lambda(n) n^{-s}$。利用 Mellin–Perron 截断反演公式 $\frac{1}{2\pi i}\int_{c-i\infty}^{c+i\infty} y^s\,\frac{\mathrm{d} s}{s} = \mathbf{1}_{\{y > 1\}} + \frac{1}{2}\mathbf{1}_{\{y = 1\}}$（$c > 0$），逐项积分得

$$
\psi_0(x) = \frac{1}{2\pi i}\int_{c - i\infty}^{c + i\infty}
      \left(-\frac{\zeta'(s)}{\zeta(s)}\right)\frac{x^s}{s}\,\mathrm{d} s \qquad (c > 1).
$$

  将竖直围道逐次向左平移至 $\operatorname{Re} s \to -\infty$（在零点间避开奇点的水平线上控制积分衰减），留数定理依次拾取 $s = 1$（留数 $x$）、全体非平凡零点 $s = \rho$（留数 $-x^\rho/\rho$）、$s = 0$（留数 $-\zeta'(0)/\zeta(0) = -\ln(2\pi)$）以及平凡零点 $s = -2m$（留数 $x^{-2m}/(2m)$），汇总即得 von Mangoldt 显式公式。将 (1) 的无零点区域代入截断显式公式并平衡截断高度 $T = \exp(\sqrt{\ln x})$，即得定量素数定理误差项。 $\blacksquare$

> **注 2.4（Dirichlet $L$-函数、Riemann 猜想与跨卷接口）**：

1. **Dirichlet $L$-函数与等差数列素数**：给定模 $q$ 的乘法特征 $\chi : ({\mathbb{Z}}/q{\mathbb{Z}})^\times \to S^1$（扩充到 ${\mathbb{Z}}$ 时对 $\gcd(n,q)>1$ 取 $0$），定义 $L(s, \chi) \coloneqq \sum_{n=1}^\infty \chi(n) n^{-s} = \prod_p (1 - \chi(p) p^{-s})^{-1}$。对非主特征 $\chi \neq \chi_0$，$L(s, \chi)$ 延拓为 $\operatorname{Re} s > 0$ 的全纯函数，关键非零性 $L(1, \chi) \neq 0$ 导出任意互素等差数列 $\{qk + a\}$（$\gcd(a,q)=1$）含无穷多素数（Dirichlet 定理）；进一步由 $L(1 + it, \chi) \neq 0$（$t \in {\mathbb{R}}$，类比定理 2.1）可得其渐近密度 $\frac{1}{\varphi(q)}\frac{x}{\ln x}$。
2. **Riemann 猜想（RH）与误差阶**：若 $\zeta(s)$ 在半平面 $\operatorname{Re} s > \sigma$（$\frac{1}{2} \le \sigma < 1$）无零点，则素数计数误差满足 $|\pi(x) - \operatorname{Li}(x)| \le C_\sigma x^\sigma \ln x$。著名的 **Riemann 猜想**断言全部非平凡零点皆位于临界线 $\operatorname{Re} s = \frac{1}{2}$ 上，精确等价于最优波动界 $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\ln x)$。
3. **跨卷直连**：本节的 $\zeta(s)$、$L$-函数与解析延拓范式直连**卷六·第 1 章**（数域上的 Dedekind $\zeta_K(s)$ 与局部域类域论）及**卷六·第 3 章**（模形式 $L$-函数、$\ell$-进 Galois 表示与 Langlands 纲领）。

## 2.2 数值镜像：$\zeta(\frac{1}{2}+it)$ 零点追踪与素数计数误差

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
