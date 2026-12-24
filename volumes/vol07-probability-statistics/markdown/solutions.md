# 配套习题全解（第 1–19 章）

## 第 1 章\quad现代概率极限定理、遍历论与 Markov/Lévy 过程

### 1.1

对任意 $\varepsilon > 0$，分别考察事件列 $A_n \coloneqq \{X_n > (1 + \varepsilon)\ln n\}$ 与 $B_n \coloneqq \{X_n \ge \ln n\}$（$n \ge 2$）。

1. 由 ${\mathbb{P}}(X_n > x) = e^{-x}$ 得 ${\mathbb{P}}(A_n) = e^{-(1+\varepsilon)\ln n} = n^{-(1+\varepsilon)}$，故 $\sum_{n=2}^\infty {\mathbb{P}}(A_n) < \infty$。由第一 Borel–Cantelli 引理（引理 1.1(1)）知 ${\mathbb{P}}(A_n \text{ i.o.}) = 0$，即几乎必然有 $\limsup_{n\to\infty} \frac{X_n}{\ln n} \le 1 + \varepsilon$。沿 $\varepsilon = 1/m$ 取可数交即得 $\limsup_{n\to\infty}\frac{X_n}{\ln n} \le 1$ a.s.。
2. 另一方面，事件列 $\{B_n\}$ 相互独立且 ${\mathbb{P}}(B_n) = e^{-\ln n} = \frac{1}{n}$，满足 $\sum_{n=2}^\infty {\mathbb{P}}(B_n) = \infty$。由第二 Borel–Cantelli 引理（引理 1.1(2)）知 ${\mathbb{P}}(B_n \text{ i.o.}) = 1$，故 $\limsup_{n\to\infty}\frac{X_n}{\ln n} \ge 1$ a.s.。

  合并上下界即证 $\limsup_{n\to\infty} \frac{X_n}{\ln n} = 1$ a.s.。

### 1.2

对 $t = 0$，显然 $\varphi_X(0) = 1$。设 $t > 0$，在复上半平面沿半圆围道 $[-R, R] \cup \{Re^{i\theta} \mid \theta \in [0, \pi]\}$ 积分 $g(z) = \frac{e^{itz}}{\pi(z^2 + 1)}$。围道内仅有单极点 $z = i$，其留数为 $\operatorname{Res}_{z=i} g(z) = \frac{e^{it\cdot i}}{\pi(2i)} = \frac{e^{-t}}{2\pi i}$。由 Jordan 引理，当 $R \to \infty$ 时半圆弧积分趋于 $0$，留数定理给出

$$
\varphi_X(t) = \int_{-\infty}^{\infty} \frac{e^{itx}}{\pi(1 + x^2)}\,\mathrm{d} x = 2\pi i \cdot \frac{e^{-t}}{2\pi i} = e^{-t}, \qquad t > 0.
$$

  因 $f$ 偶对称，$\varphi_X(-t) = \varphi_X(t)$，故对一切 $t \in {\mathbb{R}}$ 均有 $\varphi_X(t) = e^{-|t|}$。若 $X_1, \dots, X_n$ 独立同分布于标准 Cauchy，则样本均值 $\bar{X}_n = \frac{1}{n}\sum_{k=1}^n X_k$ 的特征函数为

$$
\varphi_{\bar{X}_n}(t) = \prod_{k=1}^n \varphi_{X_k}\!\left(\frac{t}{n}\right) = \bigl(e^{-|t|/n}\bigr)^n = e^{-|t|} = \varphi_{X_1}(t).
$$

  由特征函数唯一性知 $\bar{X}_n \stackrel{d}{=} X_1$（分布不随 $n$ 收缩），故 $\bar{X}_n$ 不依概率收敛于任何常数，大数定律失效（对应 $\mathbb{E}|X_1| = \infty$）。

### 1.3

**(a) $\mathrm{Exp}(1)$**：当 $\theta < 1$ 时 $\Lambda(\theta) = \ln \int_0^\infty e^{(\theta-1)x}\,\mathrm{d} x = -\ln(1 - \theta)$（$\theta \ge 1$ 时 $+\infty$）。对 $a > 0$，最大化 $g(\theta) = \theta a + \ln(1 - \theta)$：令 $g'(\theta) = a - \frac{1}{1-\theta} = 0$ 得唯一驻点 $\theta^* = 1 - \frac{1}{a} < 1$（且 $g''(\theta) = -(1-\theta)^{-2} < 0$），代入得

$$
I(a) = \left(1 - \frac{1}{a}\right)a + \ln\frac{1}{a} = a - 1 - \ln a, \qquad a > 0.
$$

  **(b) $\mathrm{Bernoulli}(p)$**：对一切 $\theta \in {\mathbb{R}}$，$\Lambda(\theta) = \ln(1 - p + p e^\theta)$。对 $a \in (0, 1)$，令 $\frac{\mathrm{d}}{\mathrm{d}\theta}(\theta a - \Lambda(\theta)) = a - \frac{p e^\theta}{1 - p + p e^\theta} = 0$，解得 $e^{\theta^*} = \frac{a(1-p)}{(1-a)p}$ 与 $1 - p + p e^{\theta^*} = \frac{1-p}{1-a}$。代回即得二元相对熵：

$$
I(a) = a \ln\frac{a}{p} + (1 - a)\ln\frac{1 - a}{1 - p} = D_{\mathrm{KL}}\bigl(\mathrm{Ber}(a) \,\|\, \mathrm{Ber}(p)\bigr).
$$

  **(c) 均值处的二阶局域展开**：因 $\Lambda$ 严格凸（$\Lambda'' > 0$）且 $\Lambda(0) = 0,\, \Lambda'(0) = \mu,\, \Lambda''(0) = \sigma^2 > 0$，方程 $\Lambda'(\theta(a)) = a$ 由反函数定理（卷三·第 3.3 节反函数定理）在 $\mu$ 附近确定光滑隐函数 $\theta(a)$，满足 $\theta(\mu) = 0$ 与 $\theta'(a) = \frac{1}{\Lambda''(\theta(a))}$。于是 $I(a) = \theta(a)a - \Lambda(\theta(a))$ 满足：

$$
I(\mu) = 0, \qquad I'(a) = \theta'(a)a + \theta(a) - \Lambda'(\theta(a))\theta'(a) = \theta(a) \implies I'(\mu) = 0,
$$


$$
I''(a) = \theta'(a) = \frac{1}{\Lambda''(\theta(a))} \implies I''(\mu) = \frac{1}{\Lambda''(0)} = \frac{1}{\sigma^2}.
$$

  从而当 $a = \mu + \frac{x}{\sqrt{n}}$ 时，大偏差指数因子满足 $e^{-n I(a)} \approx \exp\!\bigl(-n \cdot \frac{1}{2\sigma^2}\frac{x^2}{n}\bigr) = e^{-x^2/(2\sigma^2)}$，精确还原了中心极限定理的高斯二次指数项，而实际的高斯尾概率 $1 - \Phi(x/\sigma)$ 在大 $x$ 渐近中还带有多项式前因子 $\frac{\sigma}{\sqrt{2\pi}\,x}$。

### 1.4

**(a) 遍历性**：设 $A \in \mathcal{B}({\mathbb{T}})$ 为 $T_\alpha$-不变集，记 $f = \mathbf{1}_A \in L^2({\mathbb{T}})$，其 Fourier 级数展开为 $f(x) \sim \sum_{k \in {\mathbb{Z}}} c_k e^{2\pi i k x}$。由 $f(x + \alpha) = f(x)$ a.e. 对比第 $k$ 个 Fourier 系数：

$$
c_k = \int_{\mathbb{T}} f(x + \alpha) e^{-2\pi i k x}\,\mathrm{d} x = e^{2\pi i k \alpha} c_k \implies \bigl(1 - e^{2\pi i k\alpha}\bigr) c_k = 0, \quad \forall k \in {\mathbb{Z}}.
$$

  因 $\alpha \notin {\mathbb{Q}}$，对一切 $k \neq 0$ 均有 $k\alpha \notin {\mathbb{Z}}$，故 $1 - e^{2\pi i k\alpha} \neq 0$，迫使 $c_k = 0$（$\forall k \neq 0$）。由 Parseval 恒等式知 $f = c_0$ 几乎处处为常数。因 $f = \mathbf{1}_A$ 只取 $0$ 或 $1$，必有 $\mu(A) \in \{0, 1\}$，即 $T_\alpha$ 遍历。

  **(b) 非强混合性**：由 Dirichlet 逼近定理（或鸽巢原理），存在严格递增正整数列 $n_k \to \infty$ 使 $d_{\mathbb{T}}(n_k \alpha, 0) \to 0$。取区间 $A = [0, 1/2) \subset {\mathbb{T}}$，则 $\mu(A) = 1/2$，但因 $T_\alpha^{-n_k} A = [0 - n_k\alpha, 1/2 - n_k\alpha) \bmod 1$ 与 $A$ 的对称差测度趋于 $0$，立得

$$
\lim_{k\to\infty} \mu\bigl(A \cap T_\alpha^{-n_k} A\bigr) = \mu(A) = \frac{1}{2} \neq \frac{1}{4} = \mu(A)^2.
$$

  因此 $T_\alpha$ 不是强混合的。

### 1.5

**(a) 强混合性与遍历性**：先验保测性：对任意区间 $[a, b) \subseteq [0, 1)$，$T^{-1}([a, b)) = [a/2, b/2) \cup [(a+1)/2, (b+1)/2)$，总长度为 $b - a$，故 $T$ 保 Lebesgue 测度 $\lambda$。在 $L^2([0, 1))$ 中取标准正交基 $e_k(x) = e^{2\pi i k x}$（$k \in {\mathbb{Z}}$）。注意 $(e_k \circ T^n)(x) = e^{2\pi i (2^n k) x} = e_{2^n k}(x)$，故

$$
\langle e_k \circ T^n, e_\ell \rangle = \delta_{2^n k,\, \ell}.
$$

  若 $k = 0$，上式恒等于 $\delta_{0, \ell} = \langle 1, 1\rangle \langle 1, e_\ell\rangle$；若 $k \neq 0$，由于 $|2^n k| \to \infty$，对一切充分大的 $n$ 必有 $2^n k \neq \ell$，故 $\langle e_k \circ T^n, e_\ell\rangle = 0 = \langle e_k, 1\rangle \langle 1, e_\ell\rangle$。因三角多项式在 $L^2([0, 1))$ 中稠密且 $f \mapsto f \circ T^n$ 为等距算子，三角不等式立得对一切 $f, g \in L^2$ 均有 $\langle f \circ T^n, g\rangle \to \langle f, 1\rangle \langle 1, g\rangle$（取 $f = \mathbf{1}_A, g = \mathbf{1}_B$ 即 $\lambda(T^{-n}A \cap B) \to \lambda(A)\lambda(B)$，故强混合）。若 $A$ 为 $T$-不变集，取 $B = A$ 得 $\lambda(A) = \lambda(A)^2 \implies \lambda(A) \in \{0, 1\}$，故 $T$ 遍历。

  **(b) Borel 正规数定理**：去掉可数个二进有理点（零测集），每个 $x \in [0, 1)$ 具有唯一二进制展开 $x = \sum_{j=1}^\infty \omega_j(x) 2^{-j}$（$\omega_j \in \{0, 1\}$）。二倍映射 $T$ 恰把二进制小数点左移一位，从而第 $n+1$ 位数字满足 $\omega_{n+1}(x) = \mathbf{1}_{[1/2, 1)}(T^n x)$。对 $f = \mathbf{1}_{[1/2, 1)} \in L^1([0, 1))$ 应用 Birkhoff 逐点遍历定理（定理 1.13），立得对 Lebesgue 几乎所有 $x \in [0, 1)$，

$$
\lim_{n\to\infty} \frac{1}{n}\sum_{j=1}^n \omega_j(x) = \lim_{n\to\infty} \frac{1}{n}\sum_{k=0}^{n-1} f(T^k x) = \int_0^1 \mathbf{1}_{[1/2, 1)}\,\mathrm{d}\lambda = \frac{1}{2}.
$$

### 1.6

下面给出完整的 Python 验证代码：

```python
import numpy as np
from scipy import stats

def demo_bernoulli_ldp() -> None:
    rng = np.random.default_rng(19)
    p0, a, M = 0.2, 0.5, 40000
    rate = (a * np.log(a / p0)
            + (1.0 - a) * np.log((1.0 - a) / (1.0 - p0)))
    theta = np.log((a * (1.0 - p0)) / ((1.0 - a) * p0))
    lam = np.log(1.0 - p0 + p0 * np.exp(theta))
    c_even = 1.0 / (np.sqrt(2.0 * np.pi * a * (1.0 - a))
                    * (1.0 - np.exp(-theta)))
    c_odd = np.exp(-0.5 * theta) * c_even
    print(f"BR limits: even={c_even:.4f}, odd={c_odd:.4f}")
    for n in [20, 21, 40, 41, 80, 81]:
        k0 = int(np.ceil(n * a))
        exact = float(stats.binom.sf(k0 - 1, n, p0))
        S = rng.binomial(n, a, size=M)
        lr = np.exp(-theta * S + n * lam)
        est = float(np.mean(lr * (S >= k0)))
        br = exact * np.exp(n * rate) * np.sqrt(n)
        print(f"n={n:2d}: ex={exact:.3e}, IS={est:.3e}, "
              f"BR={br:.4f}")

def demo_cat_vs_rotation_mixing() -> None:
    # 有限时窗检验: k=1..5 在 N=200 可分辨, 与 N=800 对比
    for N in [200, 800]:
        u = (np.arange(N) + 0.5) / N
        X, Y = np.meshgrid(u, u)
        g0 = ((X < 0.5) & (Y < 0.5)).astype(float) - 0.25
        Xc, Yc = X.copy(), Y.copy()
        cat_c = []
        for _ in range(6):
            Xc, Yc = (2.0 * Xc + Yc) % 1.0, (Xc + Yc) % 1.0
            fk = ((Xc < 0.5) & (Yc < 0.5)).astype(float)
            cat_c.append(round(float(
                np.mean((fk - 0.25) * g0)), 5))
        print(f"Cat N={N:3d} corr(1..6): {cat_c}")
    # 模 400 精确整数算术验证 200x200 中点有理格点周期
    A = np.array([[2, 1], [1, 1]], dtype=int)
    P, per = A.copy(), 1
    while not np.array_equal(P, np.eye(2, dtype=int)):
        P = (P @ A) % 400
        per += 1
    print(f"Exact cat period on 200x200 grid: {per}")
    u = (np.arange(200) + 0.5) / 200
    f0 = (u < 0.5).astype(float) - 0.5
    rot_c = [
        round(float(np.mean(
            (((u + k * np.sqrt(2.0)) % 1.0 < 0.5)
             .astype(float) - 0.5) * f0
        )), 4)
        for k in range(1, 7)
    ]
    print("Rotation non-mixing:", rot_c)

if __name__ == "__main__":
    demo_bernoulli_ldp()
    demo_cat_vs_rotation_mixing()
```

  运行结果显示：(a) 对格点分布 $\mathrm{Bernoulli}(0.2)$ 于 $a = 0.5$，倾移参数满足 $e^\theta = 4$。偶数 $n = 20, 40, 80$ 下 $\lceil na \rceil = na$，精确尾概率依次为 $2.595 \times 10^{-3}$、$2.169 \times 10^{-5}$、$2.068 \times 10^{-9}$（指数倾移重要抽样对应给出 $2.608 \times 10^{-3}$、$2.178 \times 10^{-5}$、$2.068 \times 10^{-9}$），Bahadur–Rao 修正因子沿偶数子列单调逼近 $C_{\mathrm{even}} = \frac{4}{3}\sqrt{2/\pi} \approx 1.0638$（$1.0065 \to 1.0321 \to 1.0470$）；而在奇数 $n = 21, 41, 81$ 处存在格点半步偏移 $\lceil na \rceil - na = \frac{1}{2}$，精确尾概率为 $9.697 \times 10^{-4}$、$8.360 \times 10^{-6}$、$8.112 \times 10^{-10}$（重要抽样给出 $9.673 \times 10^{-4}$、$8.558 \times 10^{-6}$、$8.031 \times 10^{-10}$），因额外因子 $e^{-\theta/2} = \frac{1}{2}$ 使修正因子沿奇数子列趋近 $C_{\mathrm{odd}} = \frac{2}{3}\sqrt{2/\pi} \approx 0.5319$（$0.4818 \to 0.5034 \to 0.5165$），整列在两极限间振荡而非收敛于单一常数；(b) 在有限时窗 $k = 1, \dots, 5$ 内，拉伸丝间距 $\lambda_+^{-k} \ge \lambda_+^{-5} \approx 1/123$ 尚可被 $200 \times 200$ 网格分辨，猫映射自相关迅速衰减至近零（$N = 200$ 得 $[0.0,\, 7\times 10^{-5},\, -0.0029,\, 8\times 10^{-5},\, -6\times 10^{-5}]$，与加密网格 $N = 800$ 的 $[0.0,\, 2\times 10^{-5},\, -0.00289,\, -1\times 10^{-5},\, 0.0]$ 吻合），而无理旋转的自相关持续在 $[-0.235, 0.180]$ 间振荡不衰减。须同时看到固定有理网格的局限：至 $k = 6$ 时 $\lambda_+^{-6} \approx 1/322 < 1/200$ 已低于 $N = 200$ 分辨率（网格值 $-0.0005$ 明显偏离 $N = 800$ 下的 $0.0$ 及连续解析值 $-1.9 \times 10^{-5}$），且精确模 $400$ 整数算术证实 $200 \times 200$ 中点格点在猫映射下以周期 $300$ 严格复现（浮点迭代则在约 $38$ 步后受舍入放大支配），故有限网格采样仅在 $\lambda_+^k \ll N$ 的有限时窗内检验混合衰减。

## 第 2 章\quad条件期望与鞅论

### 2.1

记 $Y \coloneqq \mathbb{E}[X \mid \mathcal{G}]$、$\mu \coloneqq \mathbb{E}[X] = \mathbb{E}[Y]$。将偏差分解为 $X - \mu = (X - Y) + (Y - \mu)$。因 $Y - \mu$ 是 $\mathcal{G}$-可测且 $\mathbb{E}[X - Y \mid \mathcal{G}] = 0$，由塔性质与取出已知量性质得交叉内积为零：

$$
\mathbb{E}\bigl[(X - Y)(Y - \mu)\bigr] = \mathbb{E}\Bigl[(Y - \mu)\,\mathbb{E}[X - Y \mid \mathcal{G}]\Bigr] = 0.
$$

  于是展开方差即得全方差公式：

$$
\operatorname{Var}(X) = \mathbb{E}\bigl[(X - Y)^2\bigr] + \mathbb{E}\bigl[(Y - \mu)^2\bigr] = \mathbb{E}\bigl[\operatorname{Var}(X \mid \mathcal{G})\bigr] + \operatorname{Var}\bigl(\mathbb{E}[X \mid \mathcal{G}]\bigr).
$$

  **几何意义**：在 Hilbert 空间 $L^2(\Omega, \mathcal{F}, {\mathbb{P}})$ 中，$Y - \mu$ 是向量 $X - \mu$ 在闭子空间 $L^2(\mathcal{G})$ 上的正交投影，而 $X - Y$ 落在正交补 $L^2(\mathcal{G})^\perp$ 中，故上式正是勾股定理 $\|X - \mu\|_2^2 = \|X - Y\|_2^2 + \|Y - \mu\|_2^2$。

### 2.2

显然 $M_n = S_n^2 - V_n$ 是 $\mathcal{F}_n$-可测且 $\mathbb{E}|M_n| \le \mathbb{E}[S_n^2] + V_n = 2V_n < \infty$。利用 $S_n = S_{n-1} + X_n$、$S_{n-1} \in \mathcal{F}_{n-1}$ 以及 $X_n \perp \mathcal{F}_{n-1}$：

$$
\begin{aligned}
\mathbb{E}\bigl[S_n^2 \mid \mathcal{F}_{n-1}\bigr]
    &= \mathbb{E}\bigl[S_{n-1}^2 + 2 S_{n-1} X_n + X_n^2 \mid \mathcal{F}_{n-1}\bigr] \\
    &= S_{n-1}^2 + 2 S_{n-1}\mathbb{E}[X_n] + \mathbb{E}[X_n^2] = S_{n-1}^2 + \sigma_n^2.
\end{aligned}
$$

  两端同时减去确定数 $V_n = V_{n-1} + \sigma_n^2$，立得 $\mathbb{E}[M_n \mid \mathcal{F}_{n-1}] = S_{n-1}^2 - V_{n-1} = M_{n-1}$，故 $(M_n)$ 为鞅。由于 $V_n$ 为确定性（从而可预测）递增过程且 $V_0 = M_0 = 0$，下鞅 $S_n^2$ 的唯一离散 Doob 分解（定理 2.13(1)）正是 $S_n^2 = M_n + V_n$。

### 2.3

记 $r \coloneqq q/p \neq 1$。因 $\xi_n \perp \mathcal{F}_{n-1}$，有 $\mathbb{E}[r^{\xi_n} \mid \mathcal{F}_{n-1}] = p r + q r^{-1} = q + p = 1$，故

$$
\mathbb{E}\bigl[Z_n \mid \mathcal{F}_{n-1}\bigr] = Z_{n-1}\,\mathbb{E}[r^{\xi_n} \mid \mathcal{F}_{n-1}] = Z_{n-1}, \qquad Z_0 = 1,
$$

  即 $Z_n = r^{S_n}$ 是鞅。对于双边界停时 $\tau$，先证 ${\mathbb{P}}(\tau < \infty) = 1$：在任意连续 $m = a + b$ 步内全取 $+1$ 必越过 $b$，概率 $\ge p^m > 0$，故 ${\mathbb{P}}(\tau > k m) \le (1 - p^m)^k \to 0$（$\tau$ 具指数尾）。再考察停止鞅 $Z_{n \wedge \tau}$：因在停时之前恒有 $-a \le S_{n \wedge \tau} \le b$，故 $|Z_{n \wedge \tau}| \le \max(r^{-a}, r^b) < \infty$ 一致有界。由有界停时可选停时定理（定理 2.11(1)）得 $\mathbb{E}[Z_{n \wedge \tau}] = Z_0 = 1$；令 $n \to \infty$ 并应用控制收敛定理（因一致有界且 $\tau < \infty$ a.s.），得

$$
1 = \mathbb{E}[Z_\tau] = r^b\,{\mathbb{P}}(S_\tau = b) + r^{-a}\bigl(1 - {\mathbb{P}}(S_\tau = b)\bigr).
$$

  解出 ${\mathbb{P}}(S_\tau = b) = \frac{1 - r^{-a}}{r^b - r^{-a}} = \frac{r^a - 1}{r^{a+b} - 1} = \frac{1 - (q/p)^a}{1 - (q/p)^{a+b}}$。当 $p \to 1/2$ 时 $r = q/p \to 1$，由 L'H\^opital 法则立得极限为 $\lim_{r\to 1}\frac{-a r^{a-1}}{-(a+b)r^{a+b-1}} = \frac{a}{a+b}$。

### 2.4

**(a)** 因 $M_n \ge 0$ 是鞅（亦为非负上鞅），$\sup_n \mathbb{E}[M_n^+] = \sup_n \mathbb{E}[M_n] = 1 < \infty$。由 Doob 鞅收敛定理（定理 2.8），存在 $M_\infty \in L^1$ 使 $M_n \to M_\infty$ a.s.；由 Fatou 引理得 $\mathbb{E}[M_\infty] \le \liminf_{n\to\infty}\mathbb{E}[M_n] = 1$。

  **(b)** 取对数得 $\ln M_n = \sum_{k=1}^n \ln Y_k$。由于函数 $x \mapsto \ln x$ 在 $(0, \infty)$ 上严格凹且 $Y_1$ 不几乎必然等于常数 $1$，严格 Jensen 不等式给出

$$
\mathbb{E}[\ln Y_1] < \ln \mathbb{E}[Y_1] = \ln 1 = 0
$$

  （当 $\mathbb{E}[(\ln Y_1)^-] = \infty$ 时该式理解为 $-\infty < 0$，可截断 $\ln(Y_k \vee \varepsilon)$ 处理：对充分小 $\varepsilon > 0$ 仍有 $\mathbb{E}[\ln(Y_1 \vee \varepsilon)] < 0$）。由强大数定律（定理 1.4），$\frac{1}{n}\sum_{k=1}^n \ln(Y_k \vee \varepsilon) \to \mathbb{E}[\ln(Y_1 \vee \varepsilon)] < 0$ a.s.，从而 $\ln M_n \le \sum_{k=1}^n \ln(Y_k \vee \varepsilon) \to -\infty$ a.s.，即 $M_n \to 0$ a.s.。但 $\mathbb{E}[M_n] \equiv 1 \not\to 0 = \mathbb{E}[M_\infty]$，由一致可积鞅收敛定理（定理 2.9）知 $\{M_n\}$ 非一致可积。

### 2.5

**(a) 条件 Hoeffding 引理**：固定 $\lambda \in {\mathbb{R}}$。对任意 $x \in [-c, c]$，写成凸组合 $x = \frac{c + x}{2c}\cdot c + \frac{c - x}{2c}\cdot(-c)$。由 $x \mapsto e^{\lambda x}$ 凸性得

$$
e^{\lambda x} \le \frac{c + x}{2c} e^{\lambda c} + \frac{c - x}{2c} e^{-\lambda c} = \cosh(\lambda c) + \frac{x}{c}\sinh(\lambda c).
$$

  将 $x = D$ 代入并取条件期望 $\mathbb{E}[\cdot \mid \mathcal{G}]$，利用 $\mathbb{E}[D \mid \mathcal{G}] = 0$ 消去线性项：

$$
\mathbb{E}\bigl[e^{\lambda D} \mid \mathcal{G}\bigr] \le \cosh(\lambda c) = \sum_{m=0}^\infty \frac{(\lambda c)^{2m}}{(2m)!} \le \sum_{m=0}^\infty \frac{(\lambda c)^{2m}}{2^m m!} = e^{\lambda^2 c^2 / 2},
$$

  其中用到了 $(2m)! \ge 2^m m!$（对一切 $m \ge 0$ 成立）。

  **(b) Azuma–Hoeffding 界**：记 $D_k \coloneqq M_k - M_{k-1}$，则 $\mathbb{E}[D_k \mid \mathcal{F}_{k-1}] = 0$ 且 $|D_k| \le c_k$ a.s.。对任意 $\lambda > 0$，由塔性质与 (a) 递推：

$$
\begin{aligned}
\mathbb{E}\bigl[e^{\lambda(M_n - M_0)}\bigr]
    &= \mathbb{E}\!\left[e^{\lambda(M_{n-1} - M_0)}\,\mathbb{E}\bigl[e^{\lambda D_n} \mid \mathcal{F}_{n-1}\bigr]\right] \\
    &\le e^{\lambda^2 c_n^2 / 2}\,\mathbb{E}\bigl[e^{\lambda(M_{n-1} - M_0)}\bigr]
     \le \exp\!\left(\frac{\lambda^2}{2}\sum_{k=1}^n c_k^2\right).
\end{aligned}
$$

  由 Chernoff 上界，记 $V \coloneqq \sum_{k=1}^n c_k^2$，对一切 $\lambda > 0$ 有

$$
{\mathbb{P}}(M_n - M_0 \ge t) \le e^{-\lambda t} \mathbb{E}\bigl[e^{\lambda(M_n - M_0)}\bigr] \le \exp\!\left(-\lambda t + \frac{\lambda^2}{2} V\right).
$$

  选取最优点 $\lambda = t / V > 0$ 得 ${\mathbb{P}}(M_n - M_0 \ge t) \le \exp(-t^2 / (2V))$。对对称鞅 $-M_n$ 重复即得下尾界，两式相加证毕。

### 2.6

下面给出完整的 Python 验证代码：

```python
import numpy as np

def demo_azuma_and_unbounded_stop() -> None:
    rng = np.random.default_rng(20)
    # (a) 历史状态符号调制步幅的非独立鞅差和 vs Azuma-Hoeffding 界
    n_az, M_az = 100, 100000
    D = rng.choice([-1.0, 1.0], size=(M_az, n_az))
    S_az = np.zeros(M_az)
    for k in range(n_az):
        amp = np.where(S_az >= 0.0, 1.0, 0.5)
        S_az += amp * D[:, k]
    for t in [10.0, 20.0, 30.0]:
        emp = float(np.mean(np.abs(S_az) >= t))
        bnd = float(2.0 * np.exp(-t * t / (2.0 * n_az)))
        print(f"Azuma t={t:4.1f}: emp={emp:.3e} <= bound={bnd:.3e}")

    # (b) 无界停时首达 1 在截断上限下的守恒与发散
    N_rw = 10000
    for T_max in [100, 1000, 10000]:
        steps = rng.choice([-1, 1], size=(N_rw, T_max))
        S = np.cumsum(steps, axis=1)
        hit = np.any(S == 1, axis=1)
        idx = np.argmax(S == 1, axis=1) + 1
        tau_c = np.where(hit, idx, T_max)
        S_st = np.where(hit, 1, S[:, -1])
        print(f"T={T_max:5d}: hit={hit.mean():.4f}, "
              f"E[tau^T]={tau_c.mean():.2f}, E[S_stop]={S_st.mean():.4f}")

if __name__ == "__main__":
    demo_azuma_and_unbounded_stop()
```

  实验结果清晰印证：(a) 在 $t = 10, 20, 30$ 处，实证尾概率 $0.161,\, 0.0200,\, 1.26 \times 10^{-3}$ 严格落于 Azuma–Hoeffding 理论界 $1.21,\, 0.271,\, 2.22 \times 10^{-2}$ 之内；(b) 随着截断上限 $T_{\max}$ 按 $10$ 倍扩增（$10^2 \to 10^3 \to 10^4$），命中 $+1$ 比例趋近 $1$（$0.9194 \to 0.9764 \to 0.9927$），截断平均停时按 $\sqrt{10} \approx 3.16$ 倍发散（$15.25 \to 47.67 \to 148.87$），而极少数未命中轨道的深幅回撤精确抵消了 $+1$ 盈利，使 $\mathbb{E}[S_{\tau \wedge T_{\max}}] \approx 0$ 始终守恒。

## 第 3 章\quad布朗运动、It\^o 随机分析、随机控制/滤波与粗糙路径

### 3.1

**(a) 几何布朗运动**：记 $Y_t = \ln X_t$（由停时局部化或直接验证下方显式解恒正）。套用 It\^o 公式（$f(x) = \ln x,\, f'(x) = 1/x,\, f''(x) = -1/x^2$）：

$$
\mathrm{d}(\ln X_t) = \frac{1}{X_t}\mathrm{d} X_t - \frac{1}{2 X_t^2}(\sigma X_t)^2\,\mathrm{d} t
    = \left(\mu - \frac{1}{2}\sigma^2\right)\mathrm{d} t + \sigma\,\mathrm{d} B_t.
$$

  两端积分并取指数即得唯一强解 $X_t = x_0 \exp\bigl((\mu - \frac{1}{2}\sigma^2)t + \sigma B_t\bigr)$。

  **(b) Ornstein–Uhlenbeck 过程**：对 $f(t, u) = e^{\theta t} u$ 用 It\^o 公式（$\partial_{uu} f = 0$）：

$$
\mathrm{d}(e^{\theta t} U_t) = \theta e^{\theta t} U_t\,\mathrm{d} t + e^{\theta t}(-\theta U_t\,\mathrm{d} t + \sigma\,\mathrm{d} B_t) = \sigma e^{\theta t}\,\mathrm{d} B_t.
$$

  两端积分并同乘 $e^{-\theta t}$ 得显式解 $U_t = e^{-\theta t} u_0 + \sigma \int_0^t e^{-\theta(t-s)}\,\mathrm{d} B_s$。确定性被积函数的 It\^o 积分为高斯变量，由 It\^o 等距立得

$$
U_t \sim \mathcal{N}\!\left(e^{-\theta t} u_0,\; \sigma^2\int_0^t e^{-2\theta(t-s)}\,\mathrm{d} s\right)
    = \mathcal{N}\!\left(e^{-\theta t} u_0,\; \frac{\sigma^2}{2\theta}\bigl(1 - e^{-2\theta t}\bigr)\right).
$$

  当 $t \to \infty$ 时，$U_t$ 弱收敛于平稳高斯分布 $\mathcal{N}\bigl(0, \frac{\sigma^2}{2\theta}\bigr)$。

### 3.2

对 $f(t, x) = x^3 - 3tx$ 应用 It\^o 公式：$\partial_t f = -3x,\, \partial_x f = 3x^2 - 3t,\, \partial_{xx} f = 6x$，于是漂移系数 $\partial_t f + \frac{1}{2}\partial_{xx} f = -3x + 3x \equiv 0$，故 $M_t = \int_0^t 3(B_s^2 - s)\,\mathrm{d} B_s$。因 $\mathbb{E}\bigl[\int_0^T (B_s^2 - s)^2\,\mathrm{d} s\bigr] < \infty$，由定理 3.7 知 $M_t$ 是真鞅。同理对 $g(t, x) = \exp(\lambda x - \frac{1}{2}\lambda^2 t)$ 有 $\partial_t g + \frac{1}{2}\partial_{xx} g = (-\frac{1}{2}\lambda^2 + \frac{1}{2}\lambda^2)g \equiv 0$，且 $\mathbb{E}\bigl[\int_0^T g(s, B_s)^2\,\mathrm{d} s\bigr] = \int_0^T e^{\lambda^2 s}\,\mathrm{d} s < \infty$，故 $N_t(\lambda)$ 为真鞅。按 $\lambda$ 展开（Hermite 生成函数）：

$$
\begin{aligned}
N_t(\lambda)
    &= 1 + \lambda B_t + \frac{\lambda^2}{2!}(B_t^2 - t) + \frac{\lambda^3}{3!}(B_t^3 - 3t B_t) \\
    &\quad + \frac{\lambda^4}{4!}(B_t^4 - 6t B_t^2 + 3t^2) + \cdots.
\end{aligned}
$$

  因对一切 $\lambda \in {\mathbb{R}}$ 均有 $\mathbb{E}[N_t(\lambda) \mid \mathcal{F}_s] = N_s(\lambda)$，逐阶求导（由控制收敛允许导数与条件期望交换）即得前四阶 Hermite 多项式鞅：$H_1 = B_t$、$H_2 = B_t^2 - t$、$H_3 = B_t^3 - 3t B_t$、$H_4 = B_t^4 - 6t B_t^2 + 3t^2$。

### 3.3

取常值过程 $\theta_s \equiv \mu$，显见满足 Novikov 条件。由 Girsanov 定理（定理 3.12），定义测度 $\mathrm{d}\mathbb{Q} \coloneqq \exp(-\mu B_T - \frac{1}{2}\mu^2 T)\,\mathrm{d}{\mathbb{P}}$，则 $X_t = B_t + \mu t$ 在 $\mathbb{Q}$ 下为标准布朗运动，且反演密度为

$$
\frac{\mathrm{d}{\mathbb{P}}}{\mathrm{d}\mathbb{Q}}\Big|_{\mathcal{F}_T} = \exp\!\left(\mu B_T + \frac{1}{2}\mu^2 T\right) = \exp\!\left(\mu X_T - \frac{1}{2}\mu^2 T\right).
$$

  拆分事件 $\{M_T \ge a\} = \{X_T \ge a\} \sqcup \{M_T \ge a,\, X_T < a\}$。第一块由 $X_T \sim \mathcal{N}(\mu T, T)$（在 ${\mathbb{P}}$ 下）直接给出

$$
{\mathbb{P}}(X_T \ge a) = {\mathbb{P}}\!\left(\frac{X_T - \mu T}{\sqrt{T}} \ge \frac{a - \mu T}{\sqrt{T}}\right) = \Phi\!\left(\frac{-a + \mu T}{\sqrt{T}}\right).
$$

  第二块借 $\mathbb{Q}$ 测度与反射原理 $\mathbb{Q}(M_T \ge a,\, X_T \in \mathrm{d} x) = \frac{1}{\sqrt{2\pi T}} e^{-(2a-x)^2/(2T)}\,\mathrm{d} x$（$x < a$）计算：

$$
\begin{aligned}
{\mathbb{P}}(M_T \ge a,\, X_T < a)
    &= \int_{-\infty}^{a} e^{\mu x - \frac{1}{2}\mu^2 T}\,\frac{1}{\sqrt{2\pi T}} e^{-(2a - x)^2 / (2T)}\,\mathrm{d} x \\
    &= e^{2\mu a}\int_{-\infty}^{a} \frac{1}{\sqrt{2\pi T}}\exp\!\left(-\frac{(x - 2a - \mu T)^2}{2T}\right)\mathrm{d} x \\
    &= e^{2\mu a}\,\Phi\!\left(\frac{a - (2a + \mu T)}{\sqrt{T}}\right) = e^{2\mu a}\,\Phi\!\left(\frac{-a - \mu T}{\sqrt{T}}\right).
\end{aligned}
$$

  两式相加即证所求公式。进一步地，利用 $\{M_T \ge a\} = \{\tau_a \le T\}$ 对 $T > 0$ 求导，可得首次击中 $a > 0$ 时刻 $\tau_a$ 的分布密度 $f_{\tau_a}(T) = \frac{a}{\sqrt{2\pi T^3}}\exp\!\bigl(-\frac{(a - \mu T)^2}{2T}\bigr)$：当 $\mu > 0$ 时 ${\mathbb{P}}(\tau_a < \infty) = 1$，此即标准的逆高斯概率密度；当 $\mu = 0$ 时亦满足 ${\mathbb{P}}(\tau_a < \infty) = 1$，退化为 Lévy 首达时间密度；而当 $\mu < 0$ 时 ${\mathbb{P}}(\tau_a < \infty) = e^{2\mu a} < 1$，轨道以正概率 $1 - e^{2\mu a}$ 永不击中 $a$，此时 $f_{\tau_a}$ 仅为总质量等于 $e^{2\mu a}$ 的次概率密度。

### 3.4

受控生成元为 $\mathcal{L}^a W = a \partial_x W + \frac{1}{2}\sigma^2 \partial_{xx} W$，HJB 方程为

$$
\partial_t W + \frac{1}{2}\sigma^2 \partial_{xx} W + \inf_{a \in {\mathbb{R}}}\bigl(a\,\partial_x W + r a^2\bigr) + q x^2 = 0, \qquad W(T, x) = c x^2.
$$

  对 $a$ 求极小，唯一驻点为 $a^* = -\frac{\partial_x W}{2r}$，最小值为 $-\frac{(\partial_x W)^2}{4r}$。代入猜测 $W(t, x) = \alpha(t) x^2 + \beta(t)$（$\partial_x W = 2\alpha x,\, \partial_{xx} W = 2\alpha$），合并 $x^2$ 项与常数项：

$$
\bigl(\dot{\alpha}(t) - \frac{\alpha(t)^2}{r} + q\bigr) x^2 + \bigl(\dot{\beta}(t) + \sigma^2 \alpha(t)\bigr) = 0,
$$

  匹配终值 $\alpha(T) = c,\, \beta(T) = 0$，解耦得到标量 Riccati ODE 与噪声成本积分：

$$
\dot{\alpha}(t) = \frac{\alpha(t)^2}{r} - q \quad (\alpha(T) = c), \qquad
    \beta(t) = \sigma^2 \int_t^T \alpha(s)\,\mathrm{d} s.
$$

  容易验证 $\alpha(t) \ge 0$ 在 $[0, T]$ 上光滑有界（在 $[0, T)$ 上严格为正，因 $q > 0, c \ge 0$ 阻止有限时间爆破）。最优反馈策略为线性反馈 $u^*(t, x) = -\frac{\alpha(t)}{r} x$；闭环系统 $\mathrm{d} X_s^* = -\frac{\alpha(s)}{r} X_s^*\,\mathrm{d} s + \sigma\,\mathrm{d} B_s$ 是线性高斯 SDE，满足 $\mathbb{E}[\int_0^T |X_s^*|^2\,\mathrm{d} s] < \infty$，故 $\int_t^\cdot 2\alpha(s) X_s^* \sigma\,\mathrm{d} B_s$ 为真鞅（$u^* \in \mathcal{K}$）。由验证定理 3.17，$W(t, x) = \alpha(t)x^2 + \beta(t)$ 恰为值函数且 $u^*$ 全局最优。

### 3.5

**(a) Chen 恒等式**：对 $0 \le s \le u \le t \le T$，拆分积分区间 $[s, t] = [s, u] \cup [u, t]$，并在后段写入 $X_r - X_s = (X_r - X_u) + (X_u - X_s)$：

$$
\begin{aligned}
X^2_{s,t}
    &= \int_s^u (X_r - X_s) \otimes \mathrm{d} X_r + \int_u^t (X_r - X_u) \otimes \mathrm{d} X_r
       + (X_u - X_s) \otimes \int_u^t \mathrm{d} X_r \\
    &= X^2_{s,u} + X^2_{u,t} + X^1_{s,u} \otimes X^1_{u,t}.
\end{aligned}
$$

  **(b) 洗牌积对称部与 Lévy 面积**：对光滑分量函数 $(X^i_r - X^i_s)(X^j_r - X^j_s)$ 在 $[s, t]$ 上作经典分部积分：

$$
\begin{aligned}
X^{1; i}_{s,t} X^{1; j}_{s,t}
    &= \bigl[(X^i_r - X^i_s)(X^j_r - X^j_s)\bigr]_{r=s}^{r=t} \\
    &= \int_s^t (X^i_r - X^i_s)\,\mathrm{d} X^j_r + \int_s^t (X^j_r - X^j_s)\,\mathrm{d} X^i_r
     = X^{2; i,j}_{s,t} + X^{2; j,i}_{s,t},
\end{aligned}
$$

  此即二阶洗牌积恒等式。对反对称部，在 $d = 2$ 时不妨平移使 $X_s = (0, 0)$，记有向闭曲线 $\Gamma$ 为路径 $X|_{[s,t]}$ 接上从 $X_t$ 回到原点的直弦 $L$。沿径向直弦参数化 $(1 - \tau)X_t$ 验证立得 $x^1\,\mathrm{d} x^2 - x^2\,\mathrm{d} x^1 \equiv 0$。当 $\Gamma$ 为简单闭曲线时，平面 Green 公式直接给出 $\frac{1}{2}\oint_\Gamma (x^1\,\mathrm{d} x^2 - x^2\,\mathrm{d} x^1) = \pm\iint_{\mathrm{int}(\Gamma)} \mathrm{d} x^1\,\mathrm{d} x^2$，其中逆时针绕行取正号、顺时针绕行取负号；对允许自交或多重绕行的一般分段光滑闭曲线 $\Gamma$，按 ${\mathbb{R}}^2 \setminus \Gamma$ 各连通分支上的环绕数 $\operatorname{wind}(\Gamma; x) \in {\mathbb{Z}}$ 运用 Green 公式，即得

$$
A^{1,2}_{s,t} = \frac{1}{2}\int_s^t \bigl(X^1_r\,\mathrm{d} X^2_r - X^2_r\,\mathrm{d} X^1_r\bigr)
    = \frac{1}{2}\oint_\Gamma \bigl(x^1\,\mathrm{d} x^2 - x^2\,\mathrm{d} x^1\bigr)
    = \iint_{{\mathbb{R}}^2 \setminus \Gamma} \operatorname{wind}(\Gamma; x)\,\mathrm{d} x^1\,\mathrm{d} x^2,
$$

  精确等于路径与首尾弦围成的按环绕数加权的有向 Lévy 面积。

### 3.6

下面给出完整的 Python 验证代码：

```python
import numpy as np

def demo_lqr_and_ito_strat_sig() -> None:
    rng = np.random.default_rng(21)
    # (a) 逆时 RK4 解 LQR Riccati 方程并作 Monte Carlo 验证
    q, r_c, c_term, sig, T, x0 = 2.0, 0.5, 0.2, 0.8, 1.5, 1.2
    N_t = 1500
    dt = T / N_t
    alp = np.zeros(N_t + 1)
    alp[-1] = c_term
    f_ric = lambda val: q - (val * val) / r_c
    for k in range(N_t - 1, -1, -1):
        a_k = alp[k + 1]
        k1 = f_ric(a_k)
        k2 = f_ric(a_k + 0.5 * dt * k1)
        k3 = f_ric(a_k + 0.5 * dt * k2)
        k4 = f_ric(a_k + dt * k3)
        alp[k] = a_k + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    beta0 = sig * sig * float(np.trapezoid(alp, dx=dt))
    V0 = alp[0] * x0 * x0 + beta0

    M = 6000
    dB = rng.normal(0.0, np.sqrt(dt), size=(M, N_t))
    def eval_ctrl(gain_fn) -> float:
        X = np.full(M, x0)
        cost = np.zeros(M)
        for k in range(N_t):
            u = -gain_fn(k) * X
            cost += (q * X * X + r_c * u * u) * dt
            X = X + u * dt + sig * dB[:, k]
        return float(np.mean(cost + c_term * X * X))

    J_opt = eval_ctrl(lambda k: alp[k] / r_c)
    J_sub = eval_ctrl(lambda k: 0.5)
    print(f"LQR: V0={V0:.4f}, opt={J_opt:.4f}, const0.5={J_sub:.4f}")

    # (b) 二维布朗路径 Ito vs Stratonovich 二阶面积矩阵对比
    N_s, M_s = 4000, 400
    dt_s = 1.0 / N_s
    diff_sym = np.zeros((2, 2))
    max_anti_diff = 0.0
    for _ in range(M_s):
        inc = rng.normal(0.0, np.sqrt(dt_s), size=(N_s, 2))
        B = np.vstack([np.zeros((1, 2)), np.cumsum(inc, axis=0)])
        X2_ito = B[:-1].T @ inc
        X2_str = (0.5 * (B[:-1] + B[1:])).T @ inc
        d = X2_str - X2_ito
        diff_sym += 0.5 * (d + d.T) / M_s
        a_i = 0.5 * (X2_ito[0, 1] - X2_ito[1, 0])
        a_s = 0.5 * (X2_str[0, 1] - X2_str[1, 0])
        max_anti_diff = max(max_anti_diff, abs(a_s - a_i))
    print("Mean (Strat-Ito) sym:", np.round(diff_sym, 4).tolist())
    print(f"Max |Levy_strat - Levy_ito| = {max_anti_diff:.2e}")

if __name__ == "__main__":
    demo_lqr_and_ito_strat_sig()
```

  数值实验印证：(a) Riccati 方程从 $\alpha(T) = 0.2$ 逆时演化至 $\alpha(0) = 0.9967$，叠加噪声成本 $\beta(0) = 0.7971$ 给出精确值函数 $V(0, 1.2) = 2.2323$；最优线性反馈控制的实证期望成本为 $2.2502$，远低于非最优常数增益控制的 $3.5679$；(b) Stratonovich 与 It\^o 二阶矩阵对称部之差均值精准收敛于 $\frac{1}{2} I_2$（实测对角 $0.4993, 0.4998$，非对角 $0.0002$），而反对称 Lévy 面积逐路径差不超过 $1.78 \times 10^{-15}$，验证了两种积分约定下反对称 Lévy 面积一致。

## 第 4 章\quad集中不等式、高维几何与随机矩阵

### 4.1

令中心化变量 $Y_i \coloneqq X_i - 0.01 \in [-0.01, 0.99]$（区间长度 $b_i - a_i = 1$，一致绝对值上界 $M = 0.99 < 1$），总方差 $v = \sum_{i=1}^{1000}\operatorname{Var}(X_i) = 1000\times 0.01\times 0.99 = 9.9$，目标偏差 $t = 15$。

1. **Hoeffding 不等式** (4.1)：仅利用区间长度 $b_i-a_i=1$，得

$$
{\mathbb{P}}(S - 10 \ge 15)
    \le \exp\!\left(-\frac{2\times 15^2}{1000 \times 1^2}\right)
    = e^{-0.45} \approx 0.6376.
$$
2. **Bernstein 不等式** (4.2)：同时利用小方差 $v=9.9$ 与幅值界 $M=0.99$（或保守取 $M=1$），得

$$
{\mathbb{P}}(S - 10 \ge 15)
    \le \exp\!\left(-\frac{15^2 / 2}{9.9 + 0.99\times 15 / 3}\right)
    = \exp\!\left(-\frac{112.5}{14.85}\right)
    = e^{-250/33} \approx 5.13\times 10^{-4}
$$

  （若保守代 $M=1$ 则为 $\exp(-112.5/14.9)\approx 5.26\times 10^{-4}$）。

Bernstein 界比 Hoeffding 界锐利超过 $1000$ 倍：因为 Hoeffding 引理对支集在 $[0,1]$ 的任意变量默认最坏方差代理 $\frac{1}{4}$（对应 $p=0.5$，总方差代理高达 $250$），忽略了稀有事件 $p=0.01$ 带来 $25$ 倍方差缩减的信息。

### 4.2

(a) 单位球 $B_2^d$ 的体积为 $\mathrm{Vol}(B_2^d) = \frac{\pi^{d/2}}{\Gamma(d/2+1)}$，立方体 $Q_d=[-1,1]^d$ 的体积为 $2^d$。当 $d=2m$ 为偶数时，$\Gamma(d/2+1)=\Gamma(m+1)=m!$。代入 Stirling 近似 $m!\sim\sqrt{2\pi m}(m/e)^m = \sqrt{\pi d}\bigl(\frac{d}{2e}\bigr)^{d/2}$：

$$
\frac{\mathrm{Vol}(B_2^d)}{\mathrm{Vol}(Q_d)}
  = \frac{\pi^{d/2}}{2^d\,m!}
  \sim \frac{\pi^{d/2}}{2^d\,\sqrt{\pi d}\,(d/(2e))^{d/2}}
  = \frac{1}{\sqrt{\pi d}}\left(\frac{\pi e}{2 d}\right)^{d/2}.
$$

当 $d > \frac{\pi e}{2}\approx 4.27$ 后底数严格小于 $1$，该比值随 $d$ 呈超指数衰减至 $0$。

(b) 设 $U=(U_1,\dots,U_d)\sim\mathrm{Unif}([-1,1]^d)$，则各分量平方 $U_i^2 \in [0,1]$ 相互独立，且 $\mathbb{E}[U_i^2] = \frac{1}{2}\int_{-1}^1 u^2\,\mathrm{d} u = \frac{1}{3}$。对 $S_d = \sum_{i=1}^d (U_i^2 - \frac{1}{3})$ 应用双侧 Hoeffding 不等式 (4.1)（每项区间长度 $1$，偏差 $t = d\varepsilon$），立得

$$
{\mathbb{P}}\!\left(\left|\frac{1}{d}\|U\|_2^2 - \frac{1}{3}\right| \ge \varepsilon\right)
  \le 2\exp\!\left(-\frac{2(d\varepsilon)^2}{d\cdot 1^2}\right)
  = 2 e^{-2 d\varepsilon^2}.
$$

对最大坐标，因 $|U_i|\sim\mathrm{Unif}(0,1)$ 且相互独立，由 $1-x\le e^{-x}$ 得

$$
{\mathbb{P}}\!\left(\max_{1\le i\le d}|U_i| \le 1 - \frac{\ln d}{d}\right)
  = \left(1 - \frac{\ln d}{d}\right)^d
  \le \exp\bigl(-\ln d\bigr) = \frac{1}{d}.
$$

两式合并说明，高维立方体中绝大多数点同时满足 $\|U\|_2 \approx \sqrt{d/3}$ 且至少一个坐标紧贴边界超面 $|x_i|=1$，即体积高度集中于距原点约 $\sqrt{d/3}$ 的边界薄壳层，而几乎完全落在内切单位球之外。需要区分的是，这并不意味着点集中在立方体顶点附近：由于 $1-|U_i|\stackrel{d}{=}|U_i|\sim\mathrm{Unif}(0,1)$，随机点 $U$ 到最近顶点 $\{\pm 1\}^d$ 的欧氏距离 $\bigl(\sum_{i=1}^d(1-|U_i|)^2\bigr)^{1/2}$ 与 $\|U\|_2$ 同分布，同样集中在 $\sqrt{d/3}\to\infty$，故典型点紧贴的是某 $(d-1)$ 维超面而非任何顶点。

### 4.3

(a) 当 $k<d$ 时，线性映射 $G:{\mathbb{R}}^d\to{\mathbb{R}}^k$ 的秩至多为 $k<d$，由秩-零度定理其零空间 $\ker(G)$ 维数至少为 $d-k\ge 1$，必存在非零向量 $v\in\ker(G)$。对该向量有 $\|Gv\|_2 = 0 \neq \|v\|_2$，任何相对保距条件均失效。不矛盾之处在于 JL 引理中的点集必须*预先独立于随机矩阵 $G$ 固定*，而 $\ker(G)$ 中的向量依赖 $G$ 的实现。

(b) 固定 $r$ 维子空间 $V\subseteq{\mathbb{R}}^d$，其单位球面 $S_V \coloneqq \{v\in V : \|v\|_2=1\}$ 等距同构于 $S^{r-1}$。由线性齐次性，全体 $v\in V$ 满足 $(1-\varepsilon)\|v\|_2^2 \le \|Gv\|_2^2 \le (1+\varepsilon)\|v\|_2^2$ 等价于令 $P_V:{\mathbb{R}}^r\to V$ 为 $V$ 的正交基矩阵、对称矩阵 $M \coloneqq (GP_V)^T(GP_V) - I_r\in{\mathbb{R}}^{r\times r}$ 满足 $\|M\|_{\mathrm{op}}\le \varepsilon$。

取 $S^{r-1}$ 上的 $\frac{1}{4}$-网 $\mathcal{N}_{1/4}$，由定理 4.21(1) 有 $|\mathcal{N}_{1/4}|\le (1+8)^r = 9^r$ 且 $\|M\|_{\mathrm{op}} \le 2\max_{u\in\mathcal{N}_{1/4}} |\langle Mu,u\rangle|$。因此只要对所有 $u\in\mathcal{N}_{1/4}$ 同时成立 $|\|GP_V u\|_2^2 - 1| \le \varepsilon/2$，即保证 $\|M\|_{\mathrm{op}}\le \varepsilon$。由定理 4.9 证明中的单向量 $\chi_k^2$ 尾界，单个网点违背 $\varepsilon/2$ 精度（$\varepsilon\in(0,1)$）的概率至多为 $2\exp(-k(\varepsilon/2)^2/8) = 2\exp(-k\varepsilon^2/32)$。对至多 $9^r$ 个网点取并界，令

$$
9^r \cdot 2\exp\!\left(-\frac{k\varepsilon^2}{32}\right) \le \delta
  \iff k \ge \frac{32}{\varepsilon^2}\left(r\ln 9 + \ln\frac{2}{\delta}\right)
  = O\!\left(\frac{r + \ln(1/\delta)}{\varepsilon^2}\right),
$$

即证高概率子空间嵌入。

### 4.4

(a) 若 $R=0$，则对所有 $j\neq i$ 均有 $x_j=0$，此时 $\widehat{x}_i \equiv x_i$ 恒精确成立，故严格越界事件 $\{|\widehat{x}_i - x_i| > 0\}$ 为空集，其概率为 $0 \le \frac{1}{4}$；注意在此退化情形下非严格事件 $\{|\widehat{x}_i - x_i| \ge 0\}$ 的概率为 $1$，因而非严格界仅在 $R>0$ 时成立。当 $R>0$ 时，由命题 4.10 知 $\mathbb{E}[\widehat{x}_i]=x_i$ 且 $\operatorname{Var}(\widehat{x}_i)=R^2/b > 0$，直接应用 Chebyshev 不等式即得

$$
\begin{aligned}
{\mathbb{P}}\!\left(|\widehat{x}_i - x_i| > \frac{2R}{\sqrt{b}}\right)
  &\le {\mathbb{P}}\!\left(|\widehat{x}_i - x_i| \ge \frac{2R}{\sqrt{b}}\right) \\
  &\le \frac{\operatorname{Var}(\widehat{x}_i)}{(2R/\sqrt{b})^2}
   = \frac{R^2/b}{4 R^2/b}
   = \frac{1}{4}.
\end{aligned}
$$

(b) 记阈值 $\varepsilon \coloneqq 2R/\sqrt{b}$，设 $m=5$ 张草图彼此独立，记每张草图越界事件为 $B_r \coloneqq \{|\widehat{x}_i^{(r)} - x_i| > \varepsilon\}$，其概率满足 $p \coloneqq {\mathbb{P}}(B_r)\le \frac{1}{4}$，并记越界总数为 $Z \coloneqq \sum_{r=1}^5 \mathbf{1}_{B_r}$。若中位数 $\widetilde{x}_i$ 落出闭区间 $[x_i - \varepsilon,\, x_i + \varepsilon]$，则或者有 $\widetilde{x}_i > x_i + \varepsilon$，迫使至少 $3$ 个估计同时大于 $x_i + \varepsilon$；或者有 $\widetilde{x}_i < x_i - \varepsilon$，迫使至少 $3$ 个估计同时小于 $x_i - \varepsilon$。无论哪种情形，均蕴含至少有 $3$ 个估计落入越界事件 $B_r$，即成立单向事件包含关系

$$
\bigl\{|\widetilde{x}_i - x_i| > \varepsilon\bigr\} \subseteq \{Z \ge 3\}.
$$

反向包含一般并不成立：例如当各有 $2$ 个估计分别偏出上下界而居中估计落在区间内部时，虽有 $Z=4\ge 3$，中位数仍在闭区间内。由于二项尾概率 $\sum_{j=3}^5\binom{5}{j}p^j(1-p)^{5-j}$ 关于 $p\in[0,1]$ 单调递增，利用上述单向包含关系并代入 $p\le\frac{1}{4}$ 即得

$$
\begin{aligned}
{\mathbb{P}}\bigl(|\widetilde{x}_i - x_i| > \varepsilon\bigr)
  &\le {\mathbb{P}}(Z \ge 3)
   \le \binom{5}{3}\frac{3^2}{4^5} + \binom{5}{4}\frac{3}{4^5} + \binom{5}{5}\frac{1}{4^5} \\
  &= \frac{90 + 15 + 1}{1024}
   = \frac{106}{1024} = \frac{53}{512}.
\end{aligned}
$$

(c) 对一般正整数 $m$，同上可知中位数越界仍满足单向包含关系 $\{|\widetilde{x}_i - x_i| > \varepsilon\} \subseteq \{Z \ge m/2\}$：当 $m$ 为奇数时须至少有 $\lceil m/2\rceil > m/2$ 个估计同侧越界；当 $m=2k$ 为偶数时，第 $k$ 与第 $k+1$ 顺序统计量均值越界迫使两者之一越界，从而至少有 $k=m/2$ 个估计同侧越界。因 $\mathbb{E}[Z] = m p \le m/4$，故 $Z \ge m/2$ 蕴含 $Z - \mathbb{E}[Z] \ge m/4$。对独立 $[0,1]$ 指示变量应用 Hoeffding 不等式 (4.1)：

$$
\begin{aligned}
{\mathbb{P}}\bigl(|\widetilde{x}_i - x_i| > \varepsilon\bigr)
  &\le {\mathbb{P}}(Z \ge m/2)
   \le {\mathbb{P}}\bigl(Z - \mathbb{E}[Z] \ge m/4\bigr) \\
  &\le \exp\!\left(-\frac{2(m/4)^2}{m}\right)
   = e^{-m/8}.
\end{aligned}
$$

取 $m \ge 8\ln(1/\delta)$ 即可确保失败概率不超过 $\delta$。

### 4.5

将 $X\in{\mathbb{R}}^{d\times n}$ 按列写为独立同分布的标准高斯向量 $x_1,\dots,x_n\sim\mathcal{N}(0,I_d)$，则 $S = \frac{1}{n}\sum_{i=1}^n x_i x_i^T$。展开 $\operatorname{Tr}(S^2)$：

$$
\operatorname{Tr}(S^2)
  = \frac{1}{n^2}\sum_{i=1}^n\sum_{j=1}^n \operatorname{Tr}(x_i x_i^T x_j x_j^T)
  = \frac{1}{n^2}\sum_{i=1}^n \|x_i\|_2^4
  + \frac{1}{n^2}\sum_{i\neq j} (x_i^T x_j)^2.
$$

逐项求精确期望：

1. **同列项（$n$ 项）**：$\|x_i\|_2^2 = \sum_{a=1}^d Z_a^2$（$Z_a\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,1)$）。利用 $\mathbb{E}[Z_a^4]=3$ 与 $\mathbb{E}[Z_a^2 Z_b^2]=1$（$a\neq b$）：

$$
\mathbb{E}\bigl[\|x_i\|_2^4\bigr]
    = \sum_{a=1}^d \mathbb{E}[Z_a^4] + \sum_{a\neq b}\mathbb{E}[Z_a^2]\mathbb{E}[Z_b^2]
    = 3d + d(d-1) = d(d + 2).
$$
2. **异列项（$n(n-1)$ 项）**：当 $i\neq j$ 时 $x_i,x_j$ 独立，故

$$
\mathbb{E}\bigl[(x_i^T x_j)^2\bigr]
    = \mathbb{E}\bigl[x_i^T \mathbb{E}[x_j x_j^T]\, x_i\bigr]
    = \mathbb{E}\bigl[\|x_i\|_2^2\bigr] = d.
$$

合并两类期望并除以 $d$：

$$
\frac{1}{d}\mathbb{E}[\operatorname{Tr}(S^2)]
  = \frac{n\cdot d(d+2) + n(n-1)\cdot d}{d n^2}
  = \frac{d + 2 + n - 1}{n}
  = 1 + \frac{d + 1}{n}.
$$

当 $d/n = c$ 时，它等于 $1 + c + \frac{1}{n}$，精确比 Marchenko–Pastur 极限二阶矩 $1+c$ 多出一个 $O(1/n)$ 的有限样本正偏差项（源于高斯四阶矩 $\mathbb{E}[Z_a^4]=3$ 与同列对角自交互项；高斯四阶累积量本身为零）。

### 4.6

当样本来自 $\mathcal{N}(0, I_d + \theta e_1 e_1^T)$（$c=d/n=0.25$）时，BBP 相变阈值为 $\theta_c = \sqrt{c} = 0.5$：若 $\theta\le 0.5$，最大特征值仍贴合 MP 边缘 $\lambda_+=(1+\sqrt{c})^2=2.25$，主成分向量 $\widehat{v}_1$ 与真方向 $e_1$ 近乎正交；若 $\theta > 0.5$，最大特征值跳离至 $\lambda_{\mathrm{BBP}}=(1+\theta)(1+c/\theta)$，且主成分对齐度满足 $|\langle\widehat{v}_1,e_1\rangle|^2 \to \frac{1-c/\theta^2}{1+c/\theta}$。自包含验证程序如下：

```python
import numpy as np

rng = np.random.default_rng(156)
d, n = 200, 800
c = d / n
lp, lm = (1.0 + c ** 0.5) ** 2, (1.0 - c ** 0.5) ** 2

for th in (0.2, 2.0):
    X = rng.normal(size=(d, n))
    X[0, :] *= np.sqrt(1.0 + th)
    S = (X @ X.T) / n
    evals, evecs = np.linalg.eigh(S)
    lam1 = float(evals[-1])
    align2 = float(evecs[0, -1] ** 2)
    # 剔除最大特征值后检验主体与 MP 密度拟合
    bulk = evals[:-1]
    cnt, ed = np.histogram(bulk, bins=12, range=(lm, lp))
    emp = cnt / (len(bulk) * np.diff(ed))
    xc = 0.5 * (ed[:-1] + ed[1:])
    rad = np.maximum((lp - xc) * (xc - lm), 0.0)
    pdf = np.sqrt(rad) / (2.0 * np.pi * c * xc)
    l1 = float(np.sum(np.abs(emp - pdf) * np.diff(ed)))
    if th <= np.sqrt(c):
        lam_th, al_th = lp, 0.0
        assert abs(lam1 - lp) < 0.25 and l1 < 0.12
    else:
        lam_th = (1.0 + th) * (1.0 + c / th)
        al_th = (1.0 - c / th ** 2) / (1.0 + c / th)
        assert abs(lam1 - lam_th) < 0.35 and align2 > 0.70
        assert l1 < 0.12
    print(f"th={th:.1f}: lam1={lam1:.3f} (th={lam_th:.3f})")
    print(f"  cos2={align2:.3f} (th={al_th:.3f}) "
          f"L1={l1:.3f}")
```

**实际运行输出与解读**：

```text
th=0.2: lam1=2.227 (th=2.250)
  cos2=0.011 (th=0.000) L1=0.088
th=2.0: lam1=3.295 (th=3.375)
  cos2=0.826 (th=0.833) L1=0.069
```

实验精确复现了 BBP 相变：(1) 亚临界 $\theta=0.2 < 0.5$ 时，尖峰完全被高维噪声淹没，最大特征值 $2.227$ 贴近 MP 边缘 $2.250$，主成分与真方向 $e_1$ 的余弦平方仅为 $0.011$（理论渐近值 $0$）；(2) 超临界 $\theta=2.0 > 0.5$ 时，最大特征值跃离连续谱至 $3.295$（理论值 $3.375$），主成分对齐度跃升至 $0.826$（高度贴近理论值 $\frac{5}{6}\approx 0.833$）；(3) 两种情形下剔除最大特征值后的主体谱与 Marchenko–Pastur 密度的 $L^1$ 误差分别为 $0.088$ 与 $0.069$，直接佐证了仅凭经验谱直方图无法排除离群特征值的警示。

## 第 5 章\quad现代数理统计推断、高维估计与信息几何

### 5.1

在概率坐标 $p\in(0,1)$ 下，对数似然为 $\ell_p(x)=x\log p + (1-x)\log(1-p)$。求一阶与二阶导数：

$$
s_p(x) = \frac{\partial\ell_p}{\partial p} = \frac{x}{p} - \frac{1-x}{1-p} = \frac{x-p}{p(1-p)},
  \qquad
  \frac{\partial^2\ell_p}{\partial p^2} = -\frac{x}{p^2} - \frac{1-x}{(1-p)^2}.
$$

由 $\mathbb{E}_p[X]=p$ 与 $\operatorname{Var}_p(X)=p(1-p)$，单样本 Fisher 信息为

$$
I_p(p) = \mathbb{E}_p[s_p(X)^2] = \frac{\operatorname{Var}_p(X)}{p^2(1-p)^2} = \frac{1}{p(1-p)}
  = -\mathbb{E}_p\!\left[\frac{\partial^2\ell_p}{\partial p^2}\right].
$$

在自然坐标 $\theta=\log\frac{p}{1-p}$ 下，$p=\frac{e^\theta}{1+e^\theta}$、$\ell_\theta(x)=\theta x - \log(1+e^\theta)$，故得分函数为 $s_\theta(x)=x - p$，Fisher 信息为 $I_\theta(\theta)=\operatorname{Var}_\theta(X)=p(1-p)$。另一方面，$\frac{\mathrm{d} p}{\mathrm{d}\theta}=p(1-p)$，故

$$
\left(\frac{\mathrm{d} p}{\mathrm{d}\theta}\right)^2 I_p(p) = p^2(1-p)^2 \cdot \frac{1}{p(1-p)} = p(1-p) = I_\theta(\theta),
$$

严格符合二阶协变张量变换律。对 $n$ 个独立同分布样本，样本比例 $\bar{X}_n=\frac{1}{n}\sum_{i=1}^n X_i$ 是 $g(p)=p$（$g'(p)=1$）的无偏估计，其方差 $\operatorname{Var}_p(\bar{X}_n)=\frac{p(1-p)}{n} = \frac{1}{n I_p(p)}$ 精确达到 Cramér–Rao 下界（因其偏差 $\bar{X}_n-p = \frac{p(1-p)}{n}S_n(p)$ 恰与总得分成比例）。

### 5.2

Poisson 分布的概率质量函数为 $p_\lambda(x) = \frac{\lambda^x e^{-\lambda}}{x!} = \frac{1}{x!}\exp(x\log\lambda - \lambda)$（$x\in{\mathbb{N}}$）。对照 (5.1)，取基密度 $h(x)=\frac{1}{x!}$、充分统计量 $T(x)=x$、自然参数 $\theta=\log\lambda\in{\mathbb{R}}$，则对数配分函数为

$$
A(\theta) = e^\theta.
$$

求导得均值坐标 $\eta = A'(\theta) = e^\theta = \lambda > 0$ 与方差 $A''(\theta)=e^\theta=\lambda$。计算 Legendre 共轭（对 $\eta>0$）：

$$
A^*(\eta) = \sup_{\theta\in{\mathbb{R}}} \{\theta\eta - e^\theta\}
  = \eta\log\eta - \eta
$$

（最大值在 $e^\theta=\eta$ 即 $\theta=\log\eta$ 处取得）。计算对应的 Bregman 散度（注意 $(A^*)'(\eta) = \log\eta$）：

$$
\begin{aligned}
D_{A^*}(\lambda_1, \lambda_2)
  &= (\lambda_1\log\lambda_1 - \lambda_1) - (\lambda_2\log\lambda_2 - \lambda_2) - (\log\lambda_2)(\lambda_1 - \lambda_2) \\
  &= \lambda_1\log\frac{\lambda_1}{\lambda_2} - \lambda_1 + \lambda_2.
\end{aligned}
$$

另一方面直接由定义计算相对熵：

$$
\mathrm{KL}\bigl(\mathrm{Poisson}(\lambda_1)\|\mathrm{Poisson}(\lambda_2)\bigr)
  = \mathbb{E}_{\lambda_1}\!\left[X\log\frac{\lambda_1}{\lambda_2} - (\lambda_1-\lambda_2)\right]
  = \lambda_1\log\frac{\lambda_1}{\lambda_2} - \lambda_1 + \lambda_2,
$$

与 $D_{A^*}(\lambda_1,\lambda_2)$ 精确一致（即广义 I-散度）。

### 5.3

一元高斯对数密度为 $\ell(\mu,\sigma;x) = -\frac{1}{2}\log(2\pi) - \log\sigma - \frac{(x-\mu)^2}{2\sigma^2}$。令标准化随机变量 $Z \coloneqq \frac{X-\mu}{\sigma}\sim\mathcal{N}(0,1)$（满足 $\mathbb{E}[Z]=0,\,\mathbb{E}[Z^2]=1,\,\mathbb{E}[Z^3]=0,\,\mathbb{E}[Z^4]=3,\,\mathbb{E}[Z^6]=15$）。计算两个得分分量：

$$
s_\mu \coloneqq \partial_\mu\ell = \frac{Z}{\sigma}, \qquad
  s_\sigma \coloneqq \partial_\sigma\ell = \frac{Z^2 - 1}{\sigma}.
$$

由此直接算得 Fisher 信息矩阵各分量：

$$
\begin{aligned}
I_{\mu\mu} &= \mathbb{E}[s_\mu^2] = \frac{\mathbb{E}[Z^2]}{\sigma^2} = \frac{1}{\sigma^2}, \qquad
  I_{\mu\sigma} = \mathbb{E}[s_\mu s_\sigma] = \frac{\mathbb{E}[Z^3 - Z]}{\sigma^2} = 0, \\
  I_{\sigma\sigma} &= \mathbb{E}[s_\sigma^2] = \frac{\mathbb{E}[(Z^2-1)^2]}{\sigma^2} = \frac{3 - 2 + 1}{\sigma^2} = \frac{2}{\sigma^2}.
\end{aligned}
$$

故 $I(\mu,\sigma) = \operatorname{diag}\!\bigl(\frac{1}{\sigma^2},\,\frac{2}{\sigma^2}\bigr)$，线元平方为

$$
\mathrm{d} s^2 = \frac{\mathrm{d}\mu^2 + 2\,\mathrm{d}\sigma^2}{\sigma^2}
  = 2\cdot\frac{(\mathrm{d}\mu/\sqrt{2})^2 + \mathrm{d}\sigma^2}{\sigma^2}.
$$

作线性坐标伸缩 $u\coloneqq\mu/\sqrt{2},\,v\coloneqq\sigma>0$，即得 $\mathrm{d} s^2 = 2\,\frac{\mathrm{d} u^2 + \mathrm{d} v^2}{v^2}$，恰为常负高斯曲率 $K=-\frac{1}{2}$ 的 Poincaré 上半平面双曲度规。再计算完全对称三阶 Amari–Chentsov 张量 $T_{ijk}=\mathbb{E}[s_i s_j s_k]$：

$$
\begin{aligned}
T_{\mu\mu\mu} &= \frac{\mathbb{E}[Z^3]}{\sigma^3} = 0, \qquad
  T_{\mu\mu\sigma} = \frac{\mathbb{E}[Z^2(Z^2-1)]}{\sigma^3} = \frac{3-1}{\sigma^3} = \frac{2}{\sigma^3}, \\
  T_{\mu\sigma\sigma} &= \frac{\mathbb{E}[Z(Z^2-1)^2]}{\sigma^3} = 0, \qquad
  T_{\sigma\sigma\sigma} = \frac{\mathbb{E}[(Z^2-1)^3]}{\sigma^3} = \frac{15 - 9 + 3 - 1}{\sigma^3} = \frac{8}{\sigma^3}.
\end{aligned}
$$

其余对称置换分量如 $T_{\mu\sigma\mu}=T_{\sigma\mu\mu}=\frac{2}{\sigma^3}$，其余全为 $0$。

### 5.4

由基本最优性不等式 (5.22)，利用 $\|\frac{1}{n}X^T\xi\|_\infty\le c\lambda$ 与 $\|\beta^*\|_1 - \|\beta^*+\Delta\|_1 \le \|\Delta_S\|_1 - \|\Delta_{S^c}\|_1$ 得

$$
\frac{1}{2n}\|X\Delta\|_2^2
  \le c\lambda\bigl(\|\Delta_S\|_1 + \|\Delta_{S^c}\|_1\bigr) + \lambda\bigl(\|\Delta_S\|_1 - \|\Delta_{S^c}\|_1\bigr).
$$

移项整理（同乘 $2$）即得修正后的关键不等式：

$$
\frac{1}{n}\|X\Delta\|_2^2 + 2(1-c)\lambda\|\Delta_{S^c}\|_1 \le 2(1+c)\lambda\|\Delta_S\|_1.
$$

因 $0\le c < 1$，舍去非负项 $\frac{1}{n}\|X\Delta\|_2^2$ 并两边同除以 $2(1-c)\lambda > 0$，立即得到误差锥条件

$$
\|\Delta_{S^c}\|_1 \le \gamma(c)\|\Delta_S\|_1, \qquad \gamma(c) \coloneqq \frac{1+c}{1-c}.
$$

特殊情形分析如下：

- **无噪声极限（$c=0$）**：$\gamma(0)=1$，误差落入最小基追踪锥 $\|\Delta_{S^c}\|_1\le \|\Delta_S\|_1$（零空间性质 NSP 正是精确稀疏恢复的充要条件）；取 $c=1/2$ 即还原正文 $\gamma(1/2)=3$。
- **零真信号（$\beta^*=0,\,S=\emptyset$）**：右端 $\|\Delta_S\|_1=0$，而左端两项均非负且 $1-c>0$，故迫使 $\|\Delta_{S^c}\|_1=0$，即精确输出 $\widehat\beta=0$（不产生任何假阳性变量）。
- **临界点（$c\uparrow 1$）**：系数 $1-c\to 0$ 使 $\gamma(c)\to +\infty$，支集外 $\ell_1$ 惩罚失去对 $\Delta_{S^c}$ 的约束，误差锥扩张为全空间 ${\mathbb{R}}^d$；在高维 $d>n$ 下 $\ker(X)\neq\{0\}$，限制特征值条件随之失效。

### 5.5

(i) 对任意固定 $m\in{\mathbb{R}}^d$，作平移换元 $\widetilde{X} \coloneqq X - m \sim \mathcal{N}(\theta - m,\ \sigma^2 I_d)$，并记 $\widetilde\theta \coloneqq \theta - m$。于是 $\widehat\theta_m(X) - \theta = \widehat\theta_{\mathrm{JS}}(\widetilde{X}) - \widetilde\theta$，直接套用定理 5.23 的 (5.26) 得

$$
\mathbb{E}_\theta\|\widehat\theta_m(X)-\theta\|_2^2
  = d\sigma^2 - (d-2)^2\sigma^4\,\mathbb{E}_\theta\!\left[\frac{1}{\|X-m\|_2^2}\right]
  < d\sigma^2,
$$

故向任意预设目标中心 $m$ 收缩均严格占优 $X$（且越靠近真值 $\theta$ 收益越大）。

(ii) 当 $\theta=0$ 时，令 $U \coloneqq \|X\|_2^2/\sigma^2 \sim \chi_d^2$，其密度为 $f_d(u) = \frac{1}{2^{d/2}\Gamma(d/2)}u^{d/2-1}e^{-u/2}$（$u>0$）。当 $d\ge 3$ 时直接积分：

$$
\mathbb{E}[U^{-1}]
  = \frac{1}{2^{d/2}\Gamma(d/2)} \int_0^\infty u^{(d-2)/2 - 1} e^{-u/2}\,\mathrm{d} u
  = \frac{2^{(d-2)/2}\Gamma\bigl(\frac{d-2}{2}\bigr)}{2^{d/2}\Gamma\bigl(\frac{d}{2}\bigr)}
  = \frac{1}{2\cdot \frac{d-2}{2}}
  = \frac{1}{d-2}.
$$

于是 $\mathbb{E}_0[\|X\|_2^{-2}] = \frac{1}{(d-2)\sigma^2}$，代入 (5.26) 得精确风险 $\mathbb{E}_0\|\widehat\theta_{\mathrm{JS}}\|_2^2 = d\sigma^2 - (d-2)^2\sigma^4\cdot\frac{1}{(d-2)\sigma^2} = 2\sigma^2$。对一般 $\theta\in{\mathbb{R}}^d$，因函数 $t\mapsto 1/t$ 在 $(0,\infty)$ 上严格凸，由 Jensen 不等式有

$$
\mathbb{E}_\theta\!\left[\frac{1}{\|X\|_2^2}\right]
  \ge \frac{1}{\mathbb{E}_\theta[\|X\|_2^2]}
  = \frac{1}{d\sigma^2 + \|\theta\|_2^2}.
$$

将其代入 (5.26)（注意负号改变不等号方向），立得对一切 $\theta\in{\mathbb{R}}^d$ 成立的显式风险上界：

$$
\mathbb{E}_\theta\|\widehat\theta_{\mathrm{JS}}(X)-\theta\|_2^2
  \le d\sigma^2 - \frac{(d-2)^2\sigma^4}{d\sigma^2 + \|\theta\|_2^2}.
$$

### 5.6

奇异值软阈值算子（SVT）是核范数的邻近算子：对 $Y=U\operatorname{diag}(\sigma)V^T$，定义 $\mathcal{D}_\tau(Y) \coloneqq U\operatorname{diag}((\sigma-\tau)_+)V^T$。对精确约束程序 $\min_M \|M\|_*$ s.t. $P_\Omega(M)=P_\Omega(M^*)$，引入分裂变量 $Z=M$，ADMM 迭代交替执行奇异值软阈值 $M\leftarrow\mathcal{D}_{1/\rho}(Z-U)$、观测投影 $Z\leftarrow M+U$（并在 $\Omega$ 上重置为观测值 $M^*$）与对偶更新 $U\leftarrow U+M-Z$。自包含验证程序如下：

```python
import numpy as np

rng = np.random.default_rng(186)
n, r, p_obs, n_trials = 40, 2, 0.45, 20

def admm_complete(M_true, mask, steps=350, rho=0.2):
    M = np.zeros_like(M_true)
    Z = M_true * mask
    U = np.zeros_like(M_true)
    for _ in range(steps):
        u, s, vt = np.linalg.svd(Z - U, full_matrices=False)
        M = (u * np.maximum(s - 1.0 / rho, 0.0)) @ vt
        Z = M + U
        Z[mask] = M_true[mask]
        U += M - Z
    sv = np.linalg.svd(M, compute_uv=False)
    err = float(np.linalg.norm(M - M_true, "fro") /
                np.linalg.norm(M_true, "fro"))
    rk = int(np.sum(sv > 1e-3 * sv[0])) if sv[0] > 0 else 0
    return err, rk

# 1. 低相干秩-2 矩阵(行归一化)与尖峰矩阵 e1*e1.T
U0 = rng.normal(size=(n, r))
V0 = rng.normal(size=(n, r))
U0 /= np.linalg.norm(U0, axis=1, keepdims=True)
V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
M_inc = U0 @ V0.T
M_spk = np.zeros((n, n))
M_spk[0, 0] = 1.0

# 2. 独立抽取多组观测率 0.45 随机掩码, 统计命中与漏观情形
inc_e, inc_k = [], []
hit_e, hit_k, miss_e, miss_k = [], [], [], []
for _ in range(n_trials):
    mask = rng.random((n, n)) < p_obs
    ei, ki = admm_complete(M_inc, mask)
    es, ks = admm_complete(M_spk, mask)
    inc_e.append(ei); inc_k.append(ki)
    if mask[0, 0]:
        hit_e.append(es); hit_k.append(ks)
    else:
        miss_e.append(es); miss_k.append(ks)

n_inc = sum(e < 1e-10 and k == r
            for e, k in zip(inc_e, inc_k))
print(f"Incoh r=2 : succ={n_inc:2d}/{n_trials} "
      f"max_err={max(inc_e):.2e} rk={max(inc_k)}")
print(f"Spiky hit : n={len(hit_e):2d}/{n_trials} "
      f"max_err={max(hit_e):.2e} rk={max(hit_k)}")
print(f"Spiky miss: n={len(miss_e):2d}/{n_trials} "
      f"min_err={min(miss_e):.2e} rk={max(miss_k)}")
assert n_inc == n_trials and max(inc_e) < 1e-12
assert len(hit_e) > 0 and max(hit_e) < 1e-12
assert len(miss_e) > 0 and min(miss_e) > 0.99
```

**实际运行输出与解读**：

```text
Incoh r=2 : succ=20/20 max_err=1.06e-15 rk=2
Spiky hit : n= 9/20 max_err=0.00e+00 rk=1
Spiky miss: n=11/20 min_err=1.00e+00 rk=0
```

实验结果精确阐明了命题 5.22 中非相干条件的真正角色：对于行归一化后能量均匀分散的 $40\times 40$ 低相干秩-$2$ 矩阵，在全部 $20$ 组独立 $45\%$ 随机掩码下，核范数 ADMM–SVT 求解器均以不超过 $1.06\times 10^{-15}$ 的相对误差精确恢复出原矩阵及准确秩 $2$。相反，对极端相干的尖峰矩阵 $e_1 e_1^T$，可恢复性完全取决于唯一非零条目 $(0,0)$ 是否落入随机掩码 $\Omega$：当 $(0,0)\in\Omega$ 时（$20$ 次中出现 $9$ 次，接近理论概率 $p_{\mathrm{obs}}=0.45$），任意满足 $M_{00}=1$ 的矩阵皆有 $\|M\|_*\ge\sigma_1(M)\ge |M_{00}|=1=\|e_1 e_1^T\|_*$ 且仅在 $M=e_1 e_1^T$ 处取等，故核范数极小化以严格零误差与准确秩 $1$ 唯一恢复原矩阵；而当 $(0,0)\notin\Omega$ 时（$20$ 次中出现 $11$ 次，理论失败概率为 $1-p_{\mathrm{obs}}=0.55$），所有观测条目全为零，最小核范数解只能输出零矩阵（误差 $100\%$、秩 $0$）。可见单一掩码下的低秩恢复并不逐例排除相干矩阵，但一旦采样率 $p_{\mathrm{obs}}=m/n^2\ll 1$，相干矩阵 $e_1 e_1^T$ 的失败概率 $1-m/n^2\to 1$，因此非相干条件是均匀随机欠采样下保证*高概率*精确补全的必要前提。

## 第 6 章\quad信息论极小极大下界与统计学习理论

### 6.1

当 $P_{\theta_0}=P_{\theta_1}$ 时，总变差 $\mathrm{TV}(P_{\theta_0}, P_{\theta_1}) = 0$。记 $2a \coloneqq \rho(\theta_0,\theta_1) > 0$，代入定理 6.6 的 Le Cam 两点下界 (6.6) 立得

$$
\mathfrak{M}(\Theta,\rho^2) \ge \frac{a^2}{2}(1 - 0) = \frac{\rho(\theta_0,\theta_1)^2}{8} > 0,
$$

且该正下界与样本量 $n$ 完全无关——不可辨识模型的两个参数无法通过增加任意多同分布观测来区分，任何检验的两类错误率之和恒为 $1$。

对一元 Bernoulli 均值估计（$X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Bernoulli}(p)$，$p\in[0,1]$），选取两个关于 $1/2$ 对称的候选参数 $p_0 \coloneqq \frac{1}{2} - a$ 与 $p_1 \coloneqq \frac{1}{2} + a$（$0 < a \le \frac{1}{4}$），则 $|p_1 - p_0| = 2a$。计算单样本 KL 散度：

$$
\mathrm{KL}(P_1 \| P_0)
  = \left(\frac{1}{2}+a\right)\log\frac{\frac{1}{2}+a}{\frac{1}{2}-a}
  + \left(\frac{1}{2}-a\right)\log\frac{\frac{1}{2}-a}{\frac{1}{2}+a}
  = 2a\log\frac{1+2a}{1-2a}.
$$

利用初等不等式 $\log\frac{1+u}{1-u} \le \frac{2u}{1-u^2} \le \frac{8}{3}u$（对 $u=2a\in(0,\frac{1}{2}]$ 成立，因 $1-u^2\ge\frac{3}{4}$），得 $\mathrm{KL}(P_1\|P_0) \le \frac{32}{3}a^2$。由 KL 张量化与 Pinsker 不等式 (6.3)：

$$
\mathrm{TV}(P_1^{\otimes n}, P_0^{\otimes n})
  \le \sqrt{\frac{n}{2}\mathrm{KL}(P_1\|P_0)}
  \le \sqrt{\frac{16}{3} n a^2}
  = 4a\sqrt{\frac{n}{3}}.
$$

令 $a \coloneqq \min\bigl\{\frac{1}{4},\, \frac{\sqrt{3}}{8\sqrt{n}}\bigr\}$，使 $\mathrm{TV}\le \frac{1}{2}$。代入 (6.6)，当 $n\ge 1$ 时得 $\mathfrak{M}_n \ge \frac{a^2}{2}\cdot\frac{1}{2} = \frac{3}{256 n} = \Omega(1/n)$，与样本比例风险 $\frac{p(1-p)}{n}\le \frac{1}{4n}$ 阶数匹配。

### 6.2

按定义式 (6.13) 将 $\mathcal{F}_B$ 代入，并交换内积与求和次序：

$$
\widehat{\mathfrak{R}}_n(\mathcal{F}_B; X)
  = \mathbb{E}_\sigma\!\left[\sup_{\|w\|_2\le B} \frac{1}{n}\sum_{i=1}^n \sigma_i \langle w, x_i\rangle\right]
  = \frac{1}{n}\mathbb{E}_\sigma\!\left[\sup_{\|w\|_2\le B}\Bigl\langle w,\, \sum_{i=1}^n \sigma_i x_i\Bigr\rangle\right].
$$

由 Cauchy–Schwarz 不等式，内层上确界在 $w$ 沿 $\sum_{i=1}^n\sigma_i x_i$ 方向取模长 $B$ 时精确达到，即 $\sup_{\|w\|_2\le B}\langle w, \sum_i\sigma_i x_i\rangle = B\bigl\|\sum_{i=1}^n \sigma_i x_i\bigr\|_2$。对凹函数 $t\mapsto\sqrt{t}$ 应用 Jensen 不等式，再利用 $\sigma_1,\dots,\sigma_n$ 相互独立、零均值且 $\sigma_i^2=1$ 消去所有交叉项：

$$
\begin{aligned}
\widehat{\mathfrak{R}}_n(\mathcal{F}_B; X)
  &= \frac{B}{n}\mathbb{E}_\sigma\!\left[\left\|\sum_{i=1}^n \sigma_i x_i\right\|_2\right]
   \le \frac{B}{n}\left(\mathbb{E}_\sigma\!\left[\left\|\sum_{i=1}^n \sigma_i x_i\right\|_2^2\right]\right)^{1/2} \\
  &= \frac{B}{n}\left(\sum_{i=1}^n \|x_i\|_2^2 + \sum_{i\neq j} \mathbb{E}[\sigma_i\sigma_j]\langle x_i,x_j\rangle\right)^{1/2}
   = \frac{B\|X\|_F}{n}.
\end{aligned}
$$

若所有样本均落在半径 $R$ 的欧氏球内（$\|x_i\|_2\le R$），则 $\|X\|_F = \sqrt{\sum_{i=1}^n \|x_i\|_2^2} \le R\sqrt{n}$，故 $\widehat{\mathfrak{R}}_n(\mathcal{F}_B; X) \le \frac{BR}{\sqrt{n}}$。该界完全不显式依赖特征维数 $d$，即使在无穷维再生核 Hilbert 空间（RKHS）中依然成立。

### 6.3

(i) 对单点集 $\{x_1\}$，取 $t=x_1$ 给标记 $1$，取 $t=x_1+1$ 给标记 $0$，故可打散 $1$ 点，$\operatorname{VC}(\mathcal{H}_{\mathrm{thr}})\ge 1$。对任意两点 $x_1 < x_2$，任何单调非减阈值函数 $h_t(x)=\mathbf{1}\{x\ge t\}$ 必满足 $h_t(x_1)\le h_t(x_2)$，因此无法实现 $(1,0)$ 标记，故不能打散任何 $2$ 点集，即 $\operatorname{VC}(\mathcal{H}_{\mathrm{thr}})=1$。

(ii) 一方面，取标准单纯形的 $d+1$ 个顶点 $x_0=0$ 与 $x_k=e_k$（$k=1,\dots,d$）。对任意二值标签向量 $(y_0,y_1,\dots,y_d)\in\{0,1\}^{d+1}$，令 $b \coloneqq y_0 - \frac{1}{2}$、$w_k \coloneqq y_k - y_0$（$k=1,\dots,d$），则 $w^T x_0 + b = y_0 - \frac{1}{2}$ 与 $w^T x_k + b = y_k - \frac{1}{2}$ 的符号恰好逐点实现全部 $2^{d+1}$ 种标记，故 $\operatorname{VC}(\mathcal{H}_{\mathrm{lin}})\ge d+1$。

另一方面，任取 ${\mathbb{R}}^d$ 中 $d+2$ 个点 $x_1,\dots,x_{d+2}$。考虑齐次线性方程组 $\sum_{j=1}^{d+2}\alpha_j x_j = 0$ 且 $\sum_{j=1}^{d+2}\alpha_j = 0$；该系统有 $d+1$ 个方程与 $d+2$ 个未知数，必存在非零解 $\alpha\neq 0$。将正负系数分为两非空不相交子集 $I_+ \coloneqq \{j : \alpha_j > 0\}$ 与 $I_- \coloneqq \{j : \alpha_j < 0\}$，令 $S \coloneqq \sum_{j\in I_+}\alpha_j = \sum_{j\in I_-}(-\alpha_j) > 0$，则凸组合点 $z \coloneqq \sum_{j\in I_+}\frac{\alpha_j}{S} x_j = \sum_{j\in I_-}\frac{-\alpha_j}{S} x_j$ 同时属于 $\operatorname{conv}(I_+)$ 与 $\operatorname{conv}(I_-)$（Radon 定理）。反设存在半空间把 $I_+$ 全标为 $1$（即 $w^T x_j + b \ge 0$）而把 $I_-$ 全标为 $0$（即 $w^T x_j + b < 0$），取凸组合立得 $w^T z + b \ge 0$ 且 $w^T z + b < 0$，矛盾。故任何 $d+2$ 点集均不可被打散，从而 $\operatorname{VC}(\mathcal{H}_{\mathrm{lin}})=d+1$。

### 6.4

取 $M=d$ 个 $1$-稀疏候选参数 $\theta_j = r e_j \in \Theta_1$（$j=1,\dots,d$，$r>0$ 待定）。任意不同两者之间的欧氏距离为 $\|\theta_j - \theta_k\|_2 = \sqrt{2}\,r$，对应归约间距 $a = \frac{r}{\sqrt{2}}$（故 $a^2 = \frac{r^2}{2}$）。取零均值高斯乘积分布 $Q = \mathcal{N}(0,\sigma^2 I_d)^{\otimes n}$ 作为辅助参考分布，由例 6.3 的张量化公式算得每个候选模型到 $Q$ 的相对熵均为

$$
\mathrm{KL}\bigl(P_{\theta_j}^{\otimes n} \| Q\bigr)
  = \frac{n\|\theta_j - 0\|_2^2}{2\sigma^2}
  = \frac{n r^2}{2\sigma^2}.
$$

代入定理 6.6 的互信息上界 (6.8) 得 $I(J; X^n) \le \frac{n r^2}{2\sigma^2}$。因为 $d\ge 4$，有 $\log 2 \le \frac{1}{2}\log d$；选取半径使 $\frac{n r^2}{2\sigma^2} = \frac{1}{4}\log d$，即 $r^2 \coloneqq \frac{\sigma^2 \log d}{2n}$。代入 Fano 下界 (6.7) 得错误率下界与平方风险下界：

$$
p_e \ge 1 - \frac{\frac{1}{4}\log d + \frac{1}{2}\log d}{\log d} = \frac{1}{4},
  \qquad
  \mathfrak{M}_n(\Theta_1,\|\cdot\|_2^2) \ge a^2 p_e = \frac{r^2}{2}\cdot\frac{1}{4} = \frac{\sigma^2\log d}{16 n}.
$$

将此结果与第 5 章定理 5.21 在 $s=1$ 时给出的 Lasso 上界 $O\bigl(\frac{\sigma^2\log(2d/\delta)}{n}\bigr)$ 对比时，需注意两处技术衔接：首先，本例 $n$ 重复的 $d$ 维高斯均值模型经充分统计量 $\bar{X}_n\sim\mathcal{N}(\theta,\frac{\sigma^2}{n}I_d)$ 对应正交设计 $\frac{1}{n_{\mathrm{reg}}}X^T X = I_d$ 下的高斯序列模型，即 $n_{\mathrm{reg}}=d$ 且有效噪声方差为 $\sigma^2/n$，而非直接对应 $d\gg n_{\mathrm{reg}}$ 的欠定回归，不过上述 Fano 构造经列归一化设计阵同样可扩展至欠定情形；其次，定理 5.21 给出的是正则系数 $\lambda$ 显式依赖 $\delta$ 的固定置信度高概率上界，并未直接控制小概率失败事件对期望风险的贡献，因此不能径直与期望平方风险下界配对。严格配对有两条标准途径：一是直接由上述 Fano 推导中的 $a^2 = \frac{\sigma^2\log d}{4n}$ 与 $p_e \ge \frac{1}{4}$ 得到依概率极小极大下界 $\inf_{\widehat\theta}\sup_{\theta\in\Theta_1} P_\theta\bigl(\|\widehat\theta-\theta\|_2^2 \ge \frac{\sigma^2\log d}{4n}\bigr) \ge \frac{1}{4}$，从而与定理 5.21 在常数置信度下严格匹配；二是在正交高斯序列模型中取与 $\delta$ 无关的固定软阈值 $\lambda = 2\sigma\sqrt{\frac{2\log d}{n}}$，对 $d-1$ 个零坐标上的高斯尾误差逐项积分即得正交 Lasso 的期望平方风险上界 $\mathbb{E}\|\widehat\theta_{\mathrm{Lasso}}-\theta\|_2^2 = O\bigl(\frac{\sigma^2\log d}{n}\bigr)$。两条途径共同确证了 Lasso 在 $1$-稀疏估计中达到极小极大最优速率 $\Theta\bigl(\frac{\sigma^2\log d}{n}\bigr)$，显著优于稠密全坐标估计的 $\Theta(\sigma^2 d/n)$。

### 6.5

在定理 6.6 的证明中，不要将 $H(E)$ 粗放地放大为 $\log 2$、也不要将 $\log(M-1)$ 放大为 $\log M$，直接保留 $H(E)=h_2(p_e)$ 与 $H(J\mid E=1,\widehat{J})\le \log(M-1)$，即得精细化 Fano 不等式：

$$
\log M - I(J; X) \le H(J\mid\widehat{J}) \le h_2(p_e) + p_e\log(M-1).
$$

(i) 当 $M=2$ 且 $X$ 与 $J$ 独立时，$I(J;X)=0$ 且 $\log(M-1)=\log 1=0$，上式直接化为 $\log 2 \le h_2(p_e)$。由于二元熵 $h_2(t)$ 在 $[0,1]$ 上严格凹且在 $t=1/2$ 处取唯一最大值 $\log 2$，迫使 $p_e=1/2$（最优策略不会弱于随机猜测，故确定下界 $p_e\ge 1/2$）；而粗界 $1 - \frac{0+\log 2}{\log 2} = 0$ 则完全丢失有效信息。

(ii) 对 $\varphi(t) \coloneqq -t\log t - (1-t)\log(1-t) + t\log(M-1)$ 在 $(0,1)$ 上求导：

$$
\varphi'(t) = -\log t + \log(1-t) + \log(M-1) = \log\!\left(\frac{(1-t)(M-1)}{t}\right).
$$

当 $0 < t < 1 - \frac{1}{M} = \frac{M-1}{M}$ 时，有 $(1-t)(M-1) > \frac{M-1}{M} > t$（因 $t < \frac{M-1}{M} \iff (1-t)(M-1) > t$），故 $\frac{(1-t)(M-1)}{t} > 1$、$\varphi'(t) > 0$，即 $\varphi$ 在 $[0, 1-\frac{1}{M}]$ 上严格单调递增，值域从 $\varphi(0)=0$ 增至 $\varphi(1-\frac{1}{M})=\log M$。因此对任意 $0\le I(J;X)\le \log M$，方程 $\varphi(t)=\log M - I(J;X)$ 在 $[0,1-\frac{1}{M}]$ 上存在唯一根 $t^*$，且必有 $p_e\ge t^*$，可直接用二分法以机器精度反求紧致下界。

### 6.6

结合精确二项枚举、$12$ 点 Gauss–Legendre 数值求积（对最高 $23$ 次多项式精确，故对 $16$ 次二项风险乘二次先验的 $18$ 次多项式精确无误）以及题6.5 的精细 Fano 方程二分反演，编写自包含验证程序如下：

```python
import numpy as np
from scipy.stats import binom
from scipy.special import roots_legendre

# (a) n=16 次抛币的精确极小极大估计与 Beta(2,2) 最不利先验
s = np.arange(17)
def risk(p_grid, est):
    prob = binom.pmf(s[None, :], 16, p_grid[:, None])
    sq = (est[None, :] - p_grid[:, None]) ** 2
    return np.sum(prob * sq, axis=1)

p_grid = np.linspace(0.0, 1.0, 401)
est_mle = s / 16.0
est_mm = (s + 2.0) / 20.0
r_mle_max = float(np.max(risk(p_grid, est_mle)))
r_mm_min = float(np.min(risk(p_grid, est_mm)))
r_mm_max = float(np.max(risk(p_grid, est_mm)))

t_gl, w_gl = roots_legendre(12)
z = 0.5 * (t_gl + 1.0)
# Beta(2,2) 密度 6 z(1-z), 积分区间 [0,1] 雅可比为 1/2
w_prior = 3.0 * w_gl * z * (1.0 - z)
b_mm = float(w_prior @ risk(z, est_mm))
b_shift = float(w_prior @ risk(z, est_mm + 0.03))
print(f"Coin n=16: MLE_max={r_mle_max:.6f} MM={r_mm_max:.6f}")
print(f"Bayes risk: MM={b_mm:.6f} shifted={b_shift:.6f}")
assert abs(r_mle_max - 1.0 / 64.0) < 1e-12
assert abs(r_mm_min - 0.01) < 1e-14
assert abs(r_mm_max - 0.01) < 1e-14
assert abs(b_mm - 0.01) < 1e-14
assert abs(b_shift - 0.0109) < 1e-14

# (b) 精细 Fano 方程二分反演 vs 粗放 Fano 下界 (取 I = 0.2 log M)
def phi_fano(t, M):
    if t <= 0.0:
        return 0.0
    h2 = -t * np.log(t) - (1.0 - t) * np.log(1.0 - t)
    return float(h2 + t * np.log(M - 1))

for M in (2, 8, 32):
    I_val = 0.2 * np.log(M)
    rhs = np.log(M) - I_val
    lo, hi = 0.0, 1.0 - 1.0 / M
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if phi_fano(mid, M) < rhs:
            lo = mid
        else:
            hi = mid
    pe_exact = 0.5 * (lo + hi)
    pe_coarse = max(
        0.0, 1.0 - (I_val + np.log(2.0)) / np.log(M))
    print(f"M={M:2d} I=0.2logM: exact={pe_exact:.4f} "
          f"coarse={pe_coarse:.4f}")
    assert pe_exact > pe_coarse + 0.01
```

**实际运行输出与解读**：

```text
Coin n=16: MLE_max=0.015625 MM=0.010000
Bayes risk: MM=0.010000 shifted=0.010900
M= 2 I=0.2logM: exact=0.2430 coarse=0.0000
M= 8 I=0.2logM: exact=0.4987 coarse=0.4667
M=32 I=0.2logM: exact=0.6131 coarse=0.6000
```

实验结果精确验证了两个理论结论：(1) 在 $16$ 次抛币问题中，平滑估计 $(S+2)/20$ 在整个区间 $[0,1]$ 上保持恒定风险 $0.010000$（比样本比例的最大风险 $1/64=0.015625$ 降低 $36\%$），且在 $\mathrm{Beta}(2,2)$ 先验下通过 $12$ 点 Gauss–Legendre 积分验证其精确 Bayes 平均风险恰为 $0.010000$，施加 $0.03$ 恒定偏移即令平均风险精确增加 $0.03^2=0.0009$ 至 $0.010900$；(2) 在固定相对互信息 $I=0.2\log M$ 下，对 $M=2,8,32$，精细二分反演给出的错误率下界（$0.2430,\,0.4987,\,0.6131$）始终严格紧于粗放 Fano 下界（$0.0000,\,0.4667,\,0.6000$），尤其在 $M=2$ 时粗界退化为 $0$，而精细反演成功恢复实质性的非零下界 $0.2430$。
