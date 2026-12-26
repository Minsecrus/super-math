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

  **(c) 均值处的二阶局域展开**：因 $\Lambda$ 严格凸（$\Lambda'' > 0$）且 $\Lambda(0) = 0,\, \Lambda'(0) = \mu,\, \Lambda''(0) = \sigma^2 > 0$，方程 $\Lambda'(\theta(a)) = a$ 由反函数定理（卷三第 3.3 节反函数定理）在 $\mu$ 附近确定光滑隐函数 $\theta(a)$，满足 $\theta(\mu) = 0$ 与 $\theta'(a) = \frac{1}{\Lambda''(\theta(a))}$。于是 $I(a) = \theta(a)a - \Lambda(\theta(a))$ 满足：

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

  **(b) Borel 正规数定理**：去掉可数个二进有理点（零测集），每个 $x \in [0, 1)$ 具有唯一二进制展开 $x = \sum_{j=1}^\infty \omega_j(x) 2^{-j}$（$\omega_j \in \{0, 1\}$）。二倍映射 $T$ 去掉二进制小数的首位，其余数字依次左移一位，从而第 $n+1$ 位数字满足 $\omega_{n+1}(x) = \mathbf{1}_{[1/2, 1)}(T^n x)$。对 $f = \mathbf{1}_{[1/2, 1)} \in L^1([0, 1))$ 应用 Birkhoff 逐点遍历定理（定理 1.13），立得对 Lebesgue 几乎所有 $x \in [0, 1)$，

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

  运行结果显示：(a) 对格点分布 $\mathrm{Bernoulli}(0.2)$ 于 $a = 0.5$，倾移参数满足 $e^\theta = 4$。偶数 $n = 20, 40, 80$ 下 $\lceil na \rceil = na$，精确尾概率依次为 $2.595 \times 10^{-3}$、$2.169 \times 10^{-5}$、$2.068 \times 10^{-9}$（指数倾移重要抽样对应给出 $2.608 \times 10^{-3}$、$2.178 \times 10^{-5}$、$2.068 \times 10^{-9}$），Bahadur–Rao 修正因子沿偶数子列单调逼近 $C_{\mathrm{even}} = \frac{4}{3}\sqrt{2/\pi} \approx 1.0638$（$1.0065 \to 1.0321 \to 1.0470$）；而在奇数 $n = 21, 41, 81$ 处存在格点半步偏移 $\lceil na \rceil - na = \frac{1}{2}$，精确尾概率为 $9.697 \times 10^{-4}$、$8.360 \times 10^{-6}$、$8.112 \times 10^{-10}$（重要抽样给出 $9.673 \times 10^{-4}$、$8.558 \times 10^{-6}$、$8.031 \times 10^{-10}$），因额外因子 $e^{-\theta/2} = \frac{1}{2}$ 使修正因子沿奇数子列趋近 $C_{\mathrm{odd}} = \frac{2}{3}\sqrt{2/\pi} \approx 0.5319$（$0.4818 \to 0.5034 \to 0.5165$），整列在两极限间振荡而非收敛于单一常数；(b) 在有限时窗 $k = 1, \dots, 5$ 内，拉伸丝间距 $\lambda_+^{-k} \ge \lambda_+^{-5} \approx 1/123$ 尚可被 $200 \times 200$ 网格分辨，猫映射自相关迅速衰减至近零（$N = 200$ 得 $[0.0,\, 7\times 10^{-5},\, -0.0029,\, 8\times 10^{-5},\, -6\times 10^{-5}]$，与加密网格 $N = 800$ 的 $[0.0,\, 2\times 10^{-5},\, -0.00289,\, -1\times 10^{-5},\, 0.0]$ 吻合），而无理旋转的自相关持续在 $[-0.235, 0.180]$ 间振荡不衰减。须同时看到固定有理网格的局限：至 $k = 6$ 时 $\lambda_+^{-6} \approx 1/322 < 1/200$ 已低于 $N = 200$ 分辨率（网格值 $-0.0005$ 明显偏离 $N = 800$ 下的 $0.0$ 及连续解析值 $-1.98 \times 10^{-5}$），且精确模 $400$ 整数算术证实 $200 \times 200$ 中点格点在猫映射下以周期 $300$ 严格复现（浮点迭代则在约 $38$ 步后受舍入放大支配），故有限网格采样仅在 $\lambda_+^k \ll N$ 的有限时窗内检验混合衰减。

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

  解出 ${\mathbb{P}}(S_\tau = b) = \frac{1 - r^{-a}}{r^b - r^{-a}} = \frac{r^a - 1}{r^{a+b} - 1} = \frac{1 - (q/p)^a}{1 - (q/p)^{a+b}}$。当 $p \to 1/2$ 时 $r = q/p \to 1$，由 L'Hôpital 法则立得极限为 $\lim_{r\to 1}\frac{-a r^{a-1}}{-(a+b)r^{a+b-1}} = \frac{a}{a+b}$。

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

  选取最优点 $\lambda = t / V > 0$ 得 ${\mathbb{P}}(M_n - M_0 \ge t) \le \exp(-t^2 / (2V))$。对鞅 $-M_n$ 重复即得下尾界，两式相加证毕。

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

  实验结果清晰印证：(a) 在 $t = 10, 20, 30$ 处，实证尾概率 $0.161,\, 0.0200,\, 1.26 \times 10^{-3}$ 严格落于 Azuma–Hoeffding 理论界 $1.21,\, 0.271,\, 2.22 \times 10^{-2}$ 之内；(b) 随着截断上限 $T_{\max}$ 按 $10$ 倍扩增（$10^2 \to 10^3 \to 10^4$），命中 $+1$ 比例趋近 $1$（$0.9194 \to 0.9764 \to 0.9927$），截断平均停时按 $\sqrt{10} \approx 3.16$ 倍发散（$15.25 \to 47.67 \to 148.87$），极少数未命中轨道的损失在期望上恰好抵消了 $+1$ 盈利，即 $\mathbb{E}[S_{\tau \wedge T_{\max}}]=0$。三组样本均值分别为 $0.0048,\,0.1426,\,0.0039$。

## 第 3 章\quad布朗运动、Itô 随机分析、随机控制/滤波与粗糙路径

### 3.1

**(a) 几何布朗运动**：记 $Y_t = \ln X_t$（由停时局部化或直接验证下方显式解恒正）。套用 Itô 公式（$f(x) = \ln x,\, f'(x) = 1/x,\, f''(x) = -1/x^2$）：

$$
\mathrm{d}(\ln X_t) = \frac{1}{X_t}\mathrm{d} X_t - \frac{1}{2 X_t^2}(\sigma X_t)^2\,\mathrm{d} t
    = \left(\mu - \frac{1}{2}\sigma^2\right)\mathrm{d} t + \sigma\,\mathrm{d} B_t.
$$

  两端积分并取指数即得唯一强解 $X_t = x_0 \exp\bigl((\mu - \frac{1}{2}\sigma^2)t + \sigma B_t\bigr)$。

  **(b) Ornstein–Uhlenbeck 过程**：对 $f(t, u) = e^{\theta t} u$ 用 Itô 公式（$\partial_{uu} f = 0$）：

$$
\mathrm{d}(e^{\theta t} U_t) = \theta e^{\theta t} U_t\,\mathrm{d} t + e^{\theta t}(-\theta U_t\,\mathrm{d} t + \sigma\,\mathrm{d} B_t) = \sigma e^{\theta t}\,\mathrm{d} B_t.
$$

  两端积分并同乘 $e^{-\theta t}$ 得显式解 $U_t = e^{-\theta t} u_0 + \sigma \int_0^t e^{-\theta(t-s)}\,\mathrm{d} B_s$。确定性被积函数的 Itô 积分为高斯变量，由 Itô 等距立得

$$
U_t \sim \mathcal{N}\!\left(e^{-\theta t} u_0,\; \sigma^2\int_0^t e^{-2\theta(t-s)}\,\mathrm{d} s\right)
    = \mathcal{N}\!\left(e^{-\theta t} u_0,\; \frac{\sigma^2}{2\theta}\bigl(1 - e^{-2\theta t}\bigr)\right).
$$

  当 $t \to \infty$ 时，$U_t$ 弱收敛于平稳高斯分布 $\mathcal{N}\bigl(0, \frac{\sigma^2}{2\theta}\bigr)$。

### 3.2

对 $f(t, x) = x^3 - 3tx$ 应用 Itô 公式：$\partial_t f = -3x,\, \partial_x f = 3x^2 - 3t,\, \partial_{xx} f = 6x$，于是漂移系数 $\partial_t f + \frac{1}{2}\partial_{xx} f = -3x + 3x \equiv 0$，故 $M_t = \int_0^t 3(B_s^2 - s)\,\mathrm{d} B_s$。因 $\mathbb{E}\bigl[\int_0^T (B_s^2 - s)^2\,\mathrm{d} s\bigr] < \infty$，由定理 3.7 知 $M_t$ 是真鞅。同理对 $g(t, x) = \exp(\lambda x - \frac{1}{2}\lambda^2 t)$ 有 $\partial_t g + \frac{1}{2}\partial_{xx} g = (-\frac{1}{2}\lambda^2 + \frac{1}{2}\lambda^2)g \equiv 0$，且 $\mathbb{E}\bigl[\int_0^T g(s, B_s)^2\,\mathrm{d} s\bigr] = \int_0^T e^{\lambda^2 s}\,\mathrm{d} s < \infty$，故 $N_t(\lambda)$ 为真鞅。按 $\lambda$ 展开（Hermite 生成函数）：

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

  两式相加即证所求公式。对 $a>\max(0,x)$，将第二块积分中的密度对 $a$ 取负导数，即得 $(M_T,X_T)$ 的联合密度

$$
f_{M_T,X_T}(a,x)=\frac{2(2a-x)}{T\sqrt{2\pi T}}
      \exp\!\left(\mu x-\frac{\mu^2T}{2}-\frac{(2a-x)^2}{2T}\right)
      \mathbf{1}_{\{a>\max(0,x)\}}.
$$

  进一步地，利用 $\{M_T \ge a\} = \{\tau_a \le T\}$ 对 $T > 0$ 求导，可得首次击中 $a > 0$ 时刻 $\tau_a$ 的分布密度 $f_{\tau_a}(T) = \frac{a}{\sqrt{2\pi T^3}}\exp\!\bigl(-\frac{(a - \mu T)^2}{2T}\bigr)$：当 $\mu > 0$ 时 ${\mathbb{P}}(\tau_a < \infty) = 1$，此即标准的逆高斯概率密度；当 $\mu = 0$ 时亦满足 ${\mathbb{P}}(\tau_a < \infty) = 1$，退化为 Lévy 首达时间密度；而当 $\mu < 0$ 时 ${\mathbb{P}}(\tau_a < \infty) = e^{2\mu a} < 1$，轨道以正概率 $1 - e^{2\mu a}$ 永不击中 $a$，此时 $f_{\tau_a}$ 仅为总质量等于 $e^{2\mu a}$ 的次概率密度。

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

  容易验证 $\alpha(t) \ge 0$ 在 $[0, T]$ 上光滑有界（在 $[0, T)$ 上严格为正，因 $q > 0, c \ge 0$ 阻止有限时间爆破）。最优反馈策略为线性反馈 $u^*(t, x) = -\frac{\alpha(t)}{r} x$；闭环系统 $\mathrm{d} X_s^* = -\frac{\alpha(s)}{r} X_s^*\,\mathrm{d} s + \sigma\,\mathrm{d} B_s$ 是线性高斯 SDE，满足 $\mathbb{E}[\int_0^T |X_s^*|^2\,\mathrm{d} s] < \infty$，故 $\int_t^\cdot 2\alpha(s) X_s^* \sigma\,\mathrm{d} B_s$ 为真鞅（$u^* \in \mathcal{K}$）。对任一有限成本控制，因 $q>0$ 也有 $\mathbb{E}\int_t^T |X_s^u|^2\,\mathrm{d} s<\infty$，故同样属于 $\mathcal K$。由验证定理 3.17，$W(t, x) = \alpha(t)x^2 + \beta(t)$ 恰为值函数且 $u^*$ 全局最优。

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

  数值实验印证：(a) Riccati 方程从 $\alpha(T) = 0.2$ 逆时演化至 $\alpha(0) = 0.9967$，叠加噪声成本 $\beta(0) = 0.7971$ 给出精确值函数 $V(0, 1.2) = 2.2323$；最优线性反馈控制的实证期望成本为 $2.2502$，远低于非最优常数增益控制的 $3.5679$；(b) Stratonovich 与 Itô 二阶矩阵对称部之差均值精准收敛于 $\frac{1}{2} I_2$（实测对角 $0.4993, 0.4998$，非对角 $0.0002$），而反对称 Lévy 面积逐路径差不超过 $1.78 \times 10^{-15}$，验证了两种积分约定下反对称 Lévy 面积一致。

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

（最大值在 $e^\theta=\eta$ 即 $\theta=\log\eta$ 处取得）。此外 $A^*(0)=0$，$\eta<0$ 时 $A^*(\eta)=+\infty$。计算对应的 Bregman 散度（注意 $(A^*)'(\eta) = \log\eta$）：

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

- **无噪声极限（$c=0$）**：$\gamma(0)=1$，误差落入最小基追踪锥 $\|\Delta_{S^c}\|_1\le \|\Delta_S\|_1$。零空间性质 NSP 刻画的是带等式约束的基追踪能否一致精确恢复稀疏向量；这里 $\lambda>0$ 的 Lasso 仍可有收缩偏差；取 $c=1/2$ 即还原正文 $\gamma(1/2)=3$。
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

实验结果精确阐明了命题 5.22 中非相干条件的真正角色：对于行归一化后能量均匀分散的 $40\times 40$ 低相干秩-$2$ 矩阵，在全部 $20$ 组独立 $45\%$ 随机掩码下，核范数 ADMM–SVT 求解器均以 $10^{-15}$ 量级的相对误差精确恢复出原矩阵及准确秩 $2$。相反，对极端相干的尖峰矩阵 $e_1 e_1^T$，可恢复性完全取决于唯一非零条目 $(0,0)$ 是否落入随机掩码 $\Omega$：当 $(0,0)\in\Omega$ 时（$20$ 次中出现 $9$ 次，接近理论概率 $p_{\mathrm{obs}}=0.45$），任意满足 $M_{00}=1$ 的矩阵皆有 $\|M\|_*\ge\|M\|_F\ge |M_{00}|=1=\|e_1 e_1^T\|_*$ 且仅在 $M=e_1 e_1^T$ 处取等，故核范数极小化以严格零误差与准确秩 $1$ 唯一恢复原矩阵；而当 $(0,0)\notin\Omega$ 时（$20$ 次中出现 $11$ 次，理论失败概率为 $1-p_{\mathrm{obs}}=0.55$），所有观测条目全为零，最小核范数解只能输出零矩阵（误差 $100\%$、秩 $0$）。可见单一掩码下的低秩恢复并不逐例排除相干矩阵，但一旦采样率 $p_{\mathrm{obs}}=m/n^2\ll 1$，相干矩阵 $e_1 e_1^T$ 的失败概率 $1-m/n^2\to 1$，因此单靠低秩无法保证均匀随机欠采样下的高概率精确补全。命题 5.22 的非相干条件排除了这类尖峰。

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
  \mathfrak{M}_n(\Theta_1,\|\cdot\|_2^2) \ge a^2\inf_\Psi p_e(\Psi)\ge \frac{r^2}{2}\cdot\frac{1}{4} = \frac{\sigma^2\log d}{16 n}.
$$

将此结果与第 5 章定理 5.21 在 $s=1$ 时给出的 Lasso 上界 $O\bigl(\frac{\sigma^2\log(2d/\delta)}{n}\bigr)$ 对比时，需注意两处技术衔接：首先，本例 $n$ 重复的 $d$ 维高斯均值模型经充分统计量 $\bar{X}_n\sim\mathcal{N}(\theta,\frac{\sigma^2}{n}I_d)$ 对应正交设计 $\frac{1}{n_{\mathrm{reg}}}X^T X = I_d$ 下的高斯序列模型，例如取 $n_{\mathrm{reg}}=d$、$X=\sqrt d\,I_d$，回归噪声方差取 $d\sigma^2/n$，则充分统计量 $X^Ty/d$ 的噪声方差为 $\sigma^2/n$，而非直接对应 $d\gg n_{\mathrm{reg}}$ 的欠定回归，不过上述 Fano 构造经列归一化设计阵同样可扩展至欠定情形；其次，定理 5.21 给出的是正则系数 $\lambda$ 显式依赖 $\delta$ 的固定置信度高概率上界，并未直接控制小概率失败事件对期望风险的贡献，因此不能径直与期望平方风险下界配对。严格配对有两条标准途径：一是直接由上述 Fano 推导中的 $a^2 = \frac{\sigma^2\log d}{4n}$ 与 $p_e \ge \frac{1}{4}$ 得到依概率极小极大下界 $\inf_{\widehat\theta}\sup_{\theta\in\Theta_1} P_\theta\bigl(\|\widehat\theta-\theta\|_2^2 \ge \frac{\sigma^2\log d}{4n}\bigr) \ge \frac{1}{4}$，从而与定理 5.21 在常数置信度下严格匹配；二是在正交高斯序列模型中取与 $\delta$ 无关的固定软阈值 $\lambda = 2\sigma\sqrt{\frac{2\log d}{n}}$，对 $d-1$ 个零坐标上的高斯尾误差逐项积分即得正交 Lasso 的期望平方风险上界 $\mathbb{E}\|\widehat\theta_{\mathrm{Lasso}}-\theta\|_2^2 = O\bigl(\frac{\sigma^2\log d}{n}\bigr)$。两条途径共同确证了 Lasso 在 $1$-稀疏估计中达到极小极大最优速率 $\Theta\bigl(\frac{\sigma^2\log d}{n}\bigr)$，显著优于稠密全坐标估计的 $\Theta(\sigma^2 d/n)$。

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

结合精确二项枚举、$12$ 点 Gauss–Legendre 数值求积（对最高 $23$ 次多项式精确，故对 $n=16$ 二项平方风险乘二次先验所得至多 $20$ 次多项式精确无误）以及题6.5 的精细 Fano 方程二分反演，编写自包含验证程序如下：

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

实验结果精确验证了两个理论结论：(1) 在 $16$ 次抛币问题中，平滑估计 $(S+2)/20$ 在整个区间 $[0,1]$ 上保持恒定风险 $0.010000$（比样本比例的最大风险 $1/64=0.015625$ 降低 $36\%$），且在 $\mathrm{Beta}(2,2)$ 先验下通过 $12$ 点 Gauss–Legendre 积分验证其精确 Bayes 平均风险恰为 $0.010000$，因后验均值误差与任意关于 $S$ 的偏移 $b(S)$ 正交，偏移后平均风险增加 $\mathbb{E}[b(S)^2]$，只要有一处偏移非零，该增量便严格为正。施加 $0.03$ 恒定偏移即令平均风险精确增加 $0.03^2=0.0009$ 至 $0.010900$；(2) 在固定相对互信息 $I=0.2\log M$ 下，对 $M=2,8,32$，精细二分反演给出的错误率下界（$0.2430,\,0.4987,\,0.6131$）始终严格紧于粗放 Fano 下界（$0.0000,\,0.4667,\,0.6000$），尤其在 $M=2$ 时粗界退化为 $0$，而精细反演成功恢复实质性的非零下界 $0.2430$。

## 第 7 章\quad完整大偏差理论：Sanov、Gärtner–Ellis 与 Freidlin–Wentzell 原理

### 7.1

取有限字母表 $\mathcal{X} = \{0, 1\}$ 与参考测度 $\mu = (\frac{1}{2}, \frac{1}{2})$。记样本正面比例 $p_n \coloneqq \frac{1}{n}\sum_{i=1}^n X_i$，则经验测度 $L_n = (1 - p_n, p_n) \in \Delta_1$。对任意 $\nu_p = (1-p, p) \in \Delta_1$，相对熵为

$$
h(p) \coloneqq D_{\mathrm{KL}}(\nu_p \,\|\, \mu)
  = p\ln(2p) + (1 - p)\ln\bigl(2(1 - p)\bigr).
$$

目标事件 $\{p_n \ge \frac{3}{4}\}$ 等价于 $\{L_n \in \Gamma\}$，其中闭集 $\Gamma \coloneqq \{\nu_p : p \in [\frac{3}{4}, 1]\}$，其在单纯形 $\Delta_1$ 相对拓扑中的内部为 $\Gamma^\circ = \{\nu_p : p \in (\frac{3}{4}, 1]\}$。由于 $h'(p) = \ln\frac{p}{1-p} > 0$ 在 $(\frac{1}{2}, 1)$ 上严格为正，$h$ 在 $[\frac{1}{2}, 1]$ 上严格单调递增且连续，故

$$
\inf_{\nu \in \Gamma^\circ} D_{\mathrm{KL}}(\nu \,\|\, \mu)
  = \inf_{\nu \in \Gamma} D_{\mathrm{KL}}(\nu \,\|\, \mu)
  = h\!\left(\frac{3}{4}\right)
  = \frac{3}{4}\ln\!\frac{3}{2} + \frac{1}{4}\ln\!\frac{1}{2}
  = \frac{3}{4}\ln 3 - \ln 2.
$$

由定理 7.9（Sanov 定理）的闭集上界与开集下界夹逼，得精确指数衰减速率：

$$
\lim_{n\to\infty} \frac{1}{n}\ln {\mathbb{P}}\!\left(\frac{1}{n}\sum_{i=1}^n X_i \ge \frac{3}{4}\right)
  = -\!\left(\frac{3}{4}\ln 3 - \ln 2\right)
  \approx -0.130812.
$$

作为比较，对 $X_i \in [0, 1]$ 应用第 4 章 Hoeffding 不等式（偏差 $t = \frac{1}{4}n$、单变量区间长度 $1$）给出

$$
{\mathbb{P}}\!\left(\frac{1}{n}\sum_{i=1}^n X_i \ge \frac{3}{4}\right)
  \le \exp\!\left(-2n\left(\frac{1}{4}\right)^2\right)
  = e^{-0.125 n}.
$$

Hoeffding 指数速率 $0.1250$ 严格弱于精确 Sanov 速率 $0.1308$：将 $h(\frac{1}{2} + \delta)$ 在 $\delta = 0$ 处作 Taylor 展开得 $h(\frac{1}{2} + \delta) = 2\delta^2 + \frac{4}{3}\delta^4 + \cdots$，可见 Hoeffding 界仅保留了二阶项 $2\delta^2$，舍去了全部正的高阶项，因而当偏离幅度增大时与精确相对熵速率的差距愈发显著。

### 7.2

**正向推导**：因 $f : \mathcal{X} \to \mathcal{Y}$ 连续且 $\{\mu_n\}$ 在 $\mathcal{X}$ 上满足良速率函数为 $I$ 的 LDP，直接由定理 7.4(1)（收缩原理）知推送列 $\{\mu_n \circ f^{-1}\}$ 在 $\mathcal{Y}$ 上满足良速率函数为 $J(y) = \inf\{I(x) : f(x) = y\}$ 的 LDP。因为 $f$ 是双射，对每个 $y \in \mathcal{Y}$，纤维 $f^{-1}(\{y\})$ 恰为单点集 $\{f^{-1}(y)\}$，从而

$$
J(y) = I\bigl(f^{-1}(y)\bigr).
$$

值得注意的是，即便 $f^{-1}$ 不连续，$J$ 仍自动为良速率函数：对任意 $\alpha \in [0, \infty)$，子水平集满足 $\Psi_J(\alpha) = \{y \in \mathcal{Y} : I(f^{-1}(y)) \le \alpha\} = f(\Psi_I(\alpha))$。由于 $I$ 为良速率函数，$\Psi_I(\alpha)$ 是 $\mathcal{X}$ 中紧集；连续映射 $f$ 将紧集映为 Hausdorff 空间 $\mathcal{Y}$ 中的紧集（从而也是闭集），因此 $J$ 既下半连续又具紧子水平集。

**逆向失效原因与补充条件**：反之，若仅知 $\{\mu_n \circ f^{-1}\}$ 在 $\mathcal{Y}$ 上满足速率函数为 $J$ 的 LDP，而 $f^{-1}$ 不连续（典型如 $\mathcal{X}, \mathcal{Y}$ 为同一底集但 $\mathcal{X}$ 配更强的拓扑、$f = \mathrm{id}$），则 $\mathcal{X}$ 中存在比 $\mathcal{Y}$ 更多的闭集与开集，$\mathcal{Y}$ 中的闭集上界与开集下界无法自动移植至 $\mathcal{X}$（例如 $\{\mu_n\}$ 在强拓扑 $\mathcal{X}$ 下可能丧失指数紧性）。

补充条件为要求 $\{\mu_n\}$ 在 $\mathcal{X}$ 中**指数紧**，即**逆收缩原理**（inverse contraction principle）。记 $I(x) \coloneqq J(f(x))$：一方面，紧集 $K \subset \mathcal{X}$ 的像 $f(K)$ 亦为 $\mathcal{Y}$ 中紧集（从而闭），直接由 $\mathcal{Y}$ 的闭集上界得 $\mathcal{X}$ 上的紧集上界；另一方面，对任意开集 $G\subseteq\mathcal{X}$ 及满足 $I(x)<\infty$ 的 $x\in G$，取 $M > I(x)$ 与指数紧性紧集 $K_M \subset \mathcal{X}$（不妨令 $x\in K_M$），因限制映射 $f|_{K_M} : K_M \to f(K_M)$ 是紧 Hausdorff 空间上的连续双射从而为同胚，存在 $\mathcal{Y}$ 中开集 $U$ 使 $G\cap K_M = f^{-1}(U)\cap K_M$，借 $\mu_n(G) \ge \mu_n(f^{-1}(U)) - \mu_n(K_M^c)$ 并令 $M\to\infty$ 即得开集下界，最后由命题 7.2(2) 升级为 $\mathcal{X}$ 上的全 LDP。

### 7.3

(a) 因 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$，取速度 $a_n = n$，对任意 $(\lambda_1, \lambda_2) \in {\mathbb{R}}^2$ 有

$$
\Lambda(\lambda_1, \lambda_2)
  = \ln \mathbb{E}\bigl[e^{\lambda_1 X_1 + \lambda_2 X_1^2}\bigr]
  = \ln\!\left(\frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty} e^{-\frac{1}{2}(1-2\lambda_2)x^2 + \lambda_1 x}\,\mathrm{d} x\right).
$$

当且仅当 $1 - 2\lambda_2 > 0$（即 $\lambda_2 < \frac{1}{2}$）时积分收敛，配方立得

$$
\Lambda(\lambda_1, \lambda_2) =
  \begin{cases}
    -\dfrac{1}{2}\ln(1 - 2\lambda_2) + \dfrac{\lambda_1^2}{2(1 - 2\lambda_2)}, & \lambda_2 < \dfrac{1}{2}, \\[6pt]
    +\infty, & \lambda_2 \ge \dfrac{1}{2}.
  \end{cases}
$$

于是 $\mathcal{D}_\Lambda = {\mathbb{R}} \times (-\infty, \frac{1}{2})$ 为开集且 $(0,0) \in \mathcal{D}_\Lambda^\circ$。当 $\lambda_2 \uparrow \frac{1}{2}$ 时 $\Lambda(\lambda_1, \lambda_2) \to +\infty$，故 $\Lambda$ 全局下半连续。验证本性光滑性：(1) $\mathcal{D}_\Lambda^\circ \neq \emptyset$；(2) $\Lambda$ 在 $\mathcal{D}_\Lambda^\circ$ 上光滑可微，梯度为

$$
\nabla \Lambda(\lambda_1, \lambda_2)
  = \left(\frac{\lambda_1}{1 - 2\lambda_2},\; \frac{1}{1 - 2\lambda_2} + \frac{\lambda_1^2}{(1 - 2\lambda_2)^2}\right);
$$

(3) 任取 $\mathcal{D}_\Lambda^\circ$ 中点列 $(\lambda_1^{(k)}, \lambda_2^{(k)}) \to (\bar{\lambda}_1, \frac{1}{2}) \in \partial\mathcal{D}_\Lambda$，第二分量满足 $\partial_{\lambda_2}\Lambda \ge (1 - 2\lambda_2^{(k)})^{-1} \to +\infty$，故 $\|\nabla\Lambda\|_2 \to +\infty$（满足陡峭性）。据定理 7.7(3)，$\{Z_n\}$ 满足良速率函数为 $\Lambda^*(u, v)$ 的全 LDP。

计算凸共轭 $\Lambda^*(u, v) = \sup_{\lambda_1 \in {\mathbb{R}},\; \lambda_2 < 1/2}\bigl(\lambda_1 u + \lambda_2 v + \frac{1}{2}\ln(1 - 2\lambda_2) - \frac{\lambda_1^2}{2(1-2\lambda_2)}\bigr)$：先对 $\lambda_1$ 极大化二次项，驻点为 $\lambda_1^* = u(1 - 2\lambda_2)$，代入化为

$$
\Lambda^*(u, v)
  = \sup_{\lambda_2 < 1/2}\left(\frac{1}{2}u^2 + \lambda_2(v - u^2) + \frac{1}{2}\ln(1 - 2\lambda_2)\right).
$$

若 $v \le u^2$，令 $\lambda_2 \to -\infty$ 即见上确界为 $+\infty$；若 $v > u^2$，求导得 $(v - u^2) - (1 - 2\lambda_2)^{-1} = 0$，即 $1 - 2\lambda_2^* = (v - u^2)^{-1} > 0$（$\lambda_2^* < \frac{1}{2}$），代入即得

$$
\Lambda^*(u, v) =
  \begin{cases}
    \dfrac{1}{2}\bigl(v - 1 - \ln(v - u^2)\bigr), & v > u^2, \\[4pt]
    +\infty, & v \le u^2.
  \end{cases}
$$

(b) 由定理 7.4(1)（收缩原理）：

1. 取连续投影 $f_1(u, v) = v$，则 $\chi_n^2 / n = f_1(Z_n)$ 的良速率函数在 $v \le 0$ 处为 $+\infty$，在 $v > 0$ 处为

$$
I_{\chi^2}(v)
    = \inf_{u^2 < v} \frac{1}{2}\bigl(v - 1 - \ln(v - u^2)\bigr)
    = \frac{1}{2}(v - 1 - \ln v)
$$

  （当且仅当 $u = 0$ 时 $\ln(v - u^2)$ 取最大，从而整体取最小）。
2. 取连续映射 $f_2(u, v) = v - u^2$，则经验方差 $\widehat{\sigma}_n^2 = f_2(Z_n)$ 的良速率函数在 $s \le 0$ 处为 $+\infty$，在 $s > 0$ 处令 $v = s + u^2$ 得

$$
I_{\widehat{\sigma}^2}(s)
    = \inf_{u \in {\mathbb{R}}} \Lambda^*(u, s + u^2)
    = \inf_{u \in {\mathbb{R}}} \frac{1}{2}\bigl(s + u^2 - 1 - \ln s\bigr)
    = \frac{1}{2}(s - 1 - \ln s),
$$

  同样在 $u = 0$ 处取最小。

两个统计量的速率函数相同，但它们在同一样本上的差为 $\bar X_n^2$。由 $\sqrt n\,\bar X_n\sim\mathcal N(0,1)$ 及高斯尾渐近，对任意 $\delta>0$ 有

$$
\lim_{n\to\infty}\frac{1}{n}\ln{\mathbb{P}}\!\left(\frac{\chi_n^2}{n}-\widehat{\sigma}_n^2>\delta\right)
  =\lim_{n\to\infty}\frac{1}{n}\ln\bigl(2\Phi(-\sqrt{n\delta})\bigr)
  =-\frac{\delta}{2}.
$$

因此它们在速度 $n$ 下不满足 (7.5) 的指数等价条件。

### 7.4

(a) 首先验证 $\nu^* \in \Gamma_a$：直接求期望得

$$
\int_{\mathbb{R}} x\,\mathrm{d}\nu^*(x)
  = \int_{\mathbb{R}} x\,e^{\theta^* x - \Lambda(\theta^*)}\,\mathrm{d}\mu(x)
  = \Lambda'(\theta^*) = a,
$$

故 $\nu^* \in \Gamma_a$，且其相对熵恰为

$$
D_{\mathrm{KL}}(\nu^* \,\|\, \mu)
  = \int_{\mathbb{R}} \bigl(\theta^* x - \Lambda(\theta^*)\bigr)\,\mathrm{d}\nu^*(x)
  = \theta^* a - \Lambda(\theta^*)
  = \Lambda^*(a)
$$

（因 $\Lambda$ 凸且 $\Lambda'(\theta^*) = a$）。任取 $\nu \in \Gamma_a$ 使 $D_{\mathrm{KL}}(\nu \,\|\, \mu) < \infty$。因 $\nu \ll \mu$ 且倾斜密度处处为正，有 $\nu \ll \nu^*$ 及链式法则 $\frac{\mathrm{d}\nu}{\mathrm{d}\mu}(x) = \frac{\mathrm{d}\nu}{\mathrm{d}\nu^*}(x)\,e^{\theta^* x - \Lambda(\theta^*)}$。代入相对熵定义并利用 $\theta^* > 0$ 与 $\int x\,\mathrm{d}\nu \ge a$：

$$
\begin{aligned}
D_{\mathrm{KL}}(\nu \,\|\, \mu)
  &= \int_{\mathbb{R}} \ln\!\left(\frac{\mathrm{d}\nu}{\mathrm{d}\nu^*}\right)\mathrm{d}\nu + \theta^*\int_{\mathbb{R}} x\,\mathrm{d}\nu - \Lambda(\theta^*) \\
  &= D_{\mathrm{KL}}(\nu \,\|\, \nu^*) + \theta^*\int_{\mathbb{R}} x\,\mathrm{d}\nu - \Lambda(\theta^*) \\
  &\ge D_{\mathrm{KL}}(\nu \,\|\, \nu^*) + \theta^* a - \Lambda(\theta^*)
   = D_{\mathrm{KL}}(\nu \,\|\, \nu^*) + D_{\mathrm{KL}}(\nu^* \,\|\, \mu).
\end{aligned}
$$

由 Gibbs 不等式 $D_{\mathrm{KL}}(\nu \,\|\, \nu^*) \ge 0$（等号成立当且仅当 $\nu = \nu^*$），即证 $\nu^*$ 是 $D_{\mathrm{KL}}(\cdot\,\|\,\mu)$ 在 $\Gamma_a$ 上的唯一极小点，极小值为 $\Lambda^*(a)$。

(b) 先设 $\mu$ 具有紧支集 $[-M, M]$。此时坐标函数 $x \mapsto x$ 属于 $C_b([-M, M])$，故 $\Gamma_a$ 在 $\mathcal{P}([-M, M])$ 弱拓扑下为闭凸集。由于 $\theta^* \in \mathcal{D}_\Lambda^\circ$ 且 $\Lambda'(\theta^*) = a > \mu_0$，存在比 $\theta^*$ 略大的 $\theta_k \downarrow \theta^*$ 使 $\nu_{\theta_k} \in \Gamma_a^\circ$ 且 $D_{\mathrm{KL}}(\nu_{\theta_k}\,\|\,\mu) = \Lambda^*(\Lambda'(\theta_k)) \to \Lambda^*(a)$，满足正则条件 $\inf_{\Gamma_a^\circ} D_{\mathrm{KL}} = \inf_{\Gamma_a} D_{\mathrm{KL}}$。由命题 7.10(2)（取 $k = 1$）立即得在条件 $\{\bar{X}_n \ge a\}$ 下，$X_1$ 的条件分布弱收敛至唯一 $I$-投影 $\nu^*$。

一般情形下，记 $P_n\coloneqq\mu^{\otimes n}$、$Q_n\coloneqq(\nu^*)^{\otimes n}$、$A_n\coloneqq\{\bar X_n\ge a\}$。由 Cramér 定理 1.7，$P_n(A_n)=e^{-n\Lambda^*(a)+o(n)}$。在 $A_n$ 上，换回原测度的密度满足

$$
\frac{\mathrm{d} P_n}{\mathrm{d} Q_n}
  =\exp\!\bigl(-n\theta^*\bar X_n+n\Lambda(\theta^*)\bigr)
  \le e^{-n\Lambda^*(a)}.
$$

因此对任意事件 $B$，有 $P_n(B\mid A_n)\le e^{o(n)}Q_n(B)$。任取实值 $f\in C_b({\mathbb{R}})$，记 $L_n(f)\coloneqq n^{-1}\sum_{i=1}^n f(X_i)$。在 $Q_n$ 下应用 Hoeffding 不等式 (4.1)，对任意 $\delta>0$ 存在 $c>0$ 使

$$
P_n\!\left(\left|L_n(f)-\int f\,\mathrm{d}\nu^*\right|>\delta\,\middle|\,A_n\right)
  \le 2e^{-cn+o(n)}\longrightarrow 0.
$$

由于 $f$ 有界，条件期望也收敛。再由 $A_n$ 在样本置换下不变，$\mathbb{E}_{P_n}[f(X_1)\mid A_n]=\mathbb{E}_{P_n}[L_n(f)\mid A_n]\to\int f\,\mathrm{d}\nu^*$，即 $\operatorname{Law}(X_1\mid A_n)\Rightarrow\nu^*$。

### 7.5

一维梯度系统 $\mathrm{d} X^\varepsilon_t = -V'(X^\varepsilon_t)\,\mathrm{d} t + \sqrt{\varepsilon}\,\mathrm{d} B_t$ 的 Freidlin–Wentzell 作用量为 $I_{[0,T]}(\varphi) = \frac{1}{2}\int_0^T \bigl(\dot{\varphi}(t) + V'(\varphi(t))\bigr)^2\,\mathrm{d} t$（$\varphi \in H^1([0,T])$）。

**下界证明**：对任意 $T > 0$ 与任意满足 $\varphi(0) = x_0, \varphi(T) = x_s$ 的 $\varphi \in H^1([0,T])$，直接展开配平方：

$$
\begin{aligned}
I_{[0,T]}(\varphi)
  &= \frac{1}{2}\int_0^T \bigl(\dot{\varphi}(t) - V'(\varphi(t))\bigr)^2\,\mathrm{d} t + 2\int_0^T V'\bigl(\varphi(t)\bigr)\dot{\varphi}(t)\,\mathrm{d} t \\
  &= \frac{1}{2}\int_0^T \bigl(\dot{\varphi}(t) - V'(\varphi(t))\bigr)^2\,\mathrm{d} t + 2\bigl(V(x_s) - V(x_0)\bigr).
\end{aligned}
$$

因首项非负，故恒有 $I_{[0,T]}(\varphi) \ge 2\bigl(V(x_s) - V(x_0)\bigr)$，对一切 $T > 0$ 与路径取下确界立得 $Q(x_0, x_s) \ge 2\bigl(V(x_s) - V(x_0)\bigr)$。

**有限时间不可严格达到**：若存在有限 $T > 0$ 与 $\varphi \in H^1([0,T])$ 使等号成立，则几乎处处满足常微分方程 $\dot{\varphi}(t) = V'(\varphi(t))$ 且 $\varphi(0) = x_0$。因 $V \in C^2({\mathbb{R}})$，$V'$ 局部 Lipschitz 且 $V'(x_0) = 0$，由 ODE 解唯一性必有 $\varphi(t) \equiv x_0$，与 $\varphi(T) = x_s > x_0$ 矛盾。故对任意有限 $T > 0$ 严格有 $I_{[0,T]}(\varphi) > 2\bigl(V(x_s) - V(x_0)\bigr)$。

**可达上界路径族构造**：取充分小的 $\delta > 0$ 使 $x_0 + \delta < x_s - \delta$，记 $L \coloneqq \max_{x \in [x_0, x_s]} |V''(x)|$。构造三段拼接的 $H^1$ 路径 $\varphi_\delta$：

1. **起步段 $[0, 1]$**：以匀速 $\delta$ 从 $x_0$ 移至 $x_0 + \delta$。因 $V'(x_0) = 0$，区间上 $|V'(\varphi_\delta(t))| \le L\delta$，该段作用量至多为 $\frac{1}{2}(\delta + L\delta)^2 = O(\delta^2)$。
2. **异宿攀爬段 $[1, 1 + T_\delta]$**：求解时间反转梯度上升方程 $\dot{\psi} = +V'(\psi)$，初值 $\psi(1) = x_0 + \delta$，直至抵达 $x_s - \delta$。因为在闭区间 $[x_0 + \delta, x_s - \delta]$ 上 $V'(x)$ 连续严格为正，抵达时间

$$
T_\delta = \int_{x_0 + \delta}^{x_s - \delta} \frac{\mathrm{d} x}{V'(x)} < +\infty
$$

  有限；在此段上 $\dot{\psi} - V'(\psi) \equiv 0$，作用量精确等于 $2\bigl(V(x_s - \delta) - V(x_0 + \delta)\bigr)$。
3. **收尾段 $[1 + T_\delta, 2 + T_\delta]$**：以匀速 $\delta$ 从 $x_s - \delta$ 移至 $x_s$。因 $V'(x_s) = 0$，该段作用量同样为 $O(\delta^2)$。

将三段相加并令 $\delta \downarrow 0$（此时 $T_\delta \to +\infty$），得

$$
Q(x_0, x_s)
  \le \lim_{\delta \downarrow 0} I_{[0, 2+T_\delta]}(\varphi_\delta)
  = 2\bigl(V(x_s) - V(x_0)\bigr).
$$

合并上下界证毕 $Q(x_0, x_s) = 2\bigl(V(x_s) - V(x_0)\bigr)$，且最小作用量沿时间反转梯度上升异宿轨 $\dot{\varphi} = +V'(\varphi)$ 在 $T \to +\infty$ 极限下渐近实现。

### 7.6

对势函数 $V(x) = \frac{1}{4}(x^2 - 1)^2$，有 $V'(x) = x^3 - x$、$V''(-1) = 2$、$V''(0) = -1$、势垒 $\Delta V = \frac{1}{4}$。在热浴噪声标度 $\mathrm{d} X^\varepsilon_t = (X^\varepsilon_t - (X^\varepsilon_t)^3)\,\mathrm{d} t + \sqrt{2\varepsilon}\,\mathrm{d} B_t$ 下，精确一维后向 ODE 平均首达时间双积分为 $u_\varepsilon(-1) = \frac{1}{\varepsilon}\int_{-1}^1 e^{V(y)/\varepsilon}\bigl(\int_{-\infty}^y e^{-V(z)/\varepsilon}\,\mathrm{d} z\bigr)\mathrm{d} y$，而式 (7.18) 给出的一阶 Kramers 渐近为 $\mathbb{E}_{-1}[\tau^\varepsilon_{+1}] \sim \pi\sqrt{2}\,e^{0.25/\varepsilon}$。采用批量化二阶 Heun 预测–校正格式模拟的自包含验证代码如下：

```python
import numpy as np
from scipy.integrate import quad
from scipy.stats import kstest

rng = np.random.default_rng(706)
eps_list = (0.10, 0.08, 0.065, 0.055)
dt = 0.03
n_traj = 500
means = []
last_tau = None

for eps in eps_list:
    x = np.full(n_traj, -1.0)
    alive = np.ones(n_traj, dtype=bool)
    tau = np.zeros(n_traj)
    sd = np.sqrt(2.0 * eps * dt)
    step = 0
    while np.any(alive):
        idx = np.flatnonzero(alive)
        xa = x[idx]
        m = len(idx)
        dw = sd * rng.normal(size=(16, m))
        hit_any = np.zeros(m, dtype=bool)
        hit_step = np.zeros(m, dtype=int)
        for k in range(16):
            f1 = xa - xa ** 3
            xp = xa + f1 * dt + dw[k]
            xa = xa + 0.5 * (f1 + xp - xp ** 3) * dt + dw[k]
            newly = (~hit_any) & (xa >= 1.0)
            if np.any(newly):
                hit_any[newly] = True
                hit_step[newly] = step + k + 1
        step += 16
        x[idx] = xa
        if np.any(hit_any):
            done = idx[hit_any]
            tau[done] = hit_step[hit_any] * dt
            alive[done] = False
    m_tau = float(np.mean(tau))
    cv = float(np.std(tau, ddof=1) / m_tau)
    ks_s, _ = kstest(tau / m_tau, "expon")
    # 对比精确一维后向 ODE 双积分与一阶 Kramers 渐近公式
    v = lambda u: 0.25 * (u * u - 1.0) ** 2
    u_ode, _ = quad(
        lambda y: quad(
            lambda z: np.exp(-(v(z) - v(y)) / eps), -4.0, y
        )[0],
        -1.0, 1.0,
    )
    u_ode /= eps
    kr = np.pi * np.sqrt(2.0) * np.exp(0.25 / eps)
    assert abs(m_tau - u_ode) / u_ode < 0.12
    assert 0.85 < cv < 1.15 and ks_s < 0.08
    means.append(m_tau)
    last_tau = tau
    print(
        f"e={eps:.3f}: E={m_tau:5.1f} ODE={u_ode:5.1f} "
        f"Kr={kr:5.1f} CV={cv:.2f} KS={ks_s:.2f}"
    )

# 检验最小噪声下的指数分布直方图误差与 Kramers 对数斜率
z = last_tau / np.mean(last_tau)
ed = np.r_[np.linspace(0.0, 4.0, 17), np.inf]
cnt, _ = np.histogram(z, bins=ed)
l1_exp = float(np.sum(np.abs(cnt / len(z) + np.diff(np.exp(-ed)))))
slope, _ = np.polyfit(1.0 / np.array(eps_list), np.log(means), 1)
assert abs(slope - 0.25) < 0.025 and l1_exp < 0.15
print(f"slope={slope:.4f} (dV=0.2500) Exp(1) L1={l1_exp:.3f}")
```

**实际运行输出与解读**：

```text
e=0.100: E= 71.0 ODE= 66.3 Kr= 54.1 CV=0.93 KS=0.04
e=0.080: E=121.9 ODE=120.0 Kr=101.1 CV=0.95 KS=0.04
e=0.065: E=241.9 ODE=239.0 Kr=208.0 CV=0.96 KS=0.04
e=0.055: E=487.3 ODE=469.1 Kr=418.5 CV=0.94 KS=0.03
slope=0.2359 (dV=0.2500) Exp(1) L1=0.098
```

定量结果从三个层面印证了定理 7.16(3)：(1) 各噪声水平下的模拟平均逃逸时间与精确一维后向 ODE 数值解高度吻合（相对误差仅 $1\%$–$7\%$，均在约两个标准误以内），且随 $\varepsilon$ 减小逐步向一阶 Kramers 渐近公式收敛（二者之差源于 Laplace 展开的 $O(\varepsilon)$ 次阶修正）；(2) 在 $\varepsilon = 0.055$ 下，归一化逃逸时间 $\tau^\varepsilon / \widehat{\mathbb{E}}[\tau^\varepsilon]$ 的变异系数为 $0.94$（理论值 $1$）、KS 统计量仅 $0.03$、包含尾箱在内的经验分箱频率与指数分布各箱概率之 $\ell^1$ 距离为 $0.098$，验证了亚稳态逃逸时间的渐近无记忆指数分布律；(3) 对 $\ln\widehat{\mathbb{E}}[\tau^\varepsilon]$ 关于 $1/\varepsilon$ 的线性回归斜率为 $0.2359$，逼近渐近理论势垒 $\Delta V = 0.2500$（略低约 $5.6\%$ 同样对应有限 $\varepsilon$ 处的次阶修正效应）。

## 第 8 章\quad分枝过程、Kingman 合并过程与可逆 Markov 链截断

### 8.1

由几何分布 $p_k = (1-p)p^k$（$k\ge 0$，$0<p<1$），概率生成函数在 $s\in[0,1]$ 上为

$$
f(s) = \sum_{k=0}^\infty (1-p)(ps)^k = \frac{1-p}{1-ps}.
$$

求导得均值 $m = f'(1) = \frac{p}{1-p}$，二阶因子矩 $f''(1) = \frac{2p^2}{(1-p)^2} = 2m^2$，故方差 $\sigma^2 = f''(1) + m - m^2 = m(m+1) = \frac{p}{(1-p)^2}$。分两种情形求 $f_n(s)$：

1. **临界情形 $m = 1$（即 $p = 1/2$，$\sigma^2 = 2$）**：此时 $f(s) = \frac{1}{2-s}$，作线性分式变换得

$$
\frac{1}{1 - f(s)} = \frac{2-s}{1-s} = 1 + \frac{1}{1-s}.
$$

  对 $n$ 归纳立得 $\frac{1}{1 - f_n(s)} = n + \frac{1}{1-s}$，解出显式迭代公式

$$
f_n(s) = 1 - \frac{1-s}{1 + n(1-s)} = \frac{n - (n-1)s}{n + 1 - ns}.
$$

  代入 $s=0$ 得精确存续概率 ${\mathbb{P}}(Z_n > 0) = 1 - f_n(0) = \frac{1}{n+1}$，从而灭绝概率 $q = \lim_{n\to\infty} f_n(0) = 1$，且 $n\,{\mathbb{P}}(Z_n>0) = \frac{n}{n+1} \to 1 = \frac{2}{\sigma^2}$，与定理 8.5 完全吻合。
2. **非临界情形 $m \neq 1$（即 $p \neq 1/2$）**：不动点方程 $f(s) = s$ 等价于 $ps^2 - s + (1-p) = (s-1)(ps - (1-p)) = 0$，两根为 $s_1 = 1$ 与 $s_0 \coloneqq \frac{1-p}{p} = \frac{1}{m}$。直接计算 Möbius 比值：

$$
\frac{f(s) - s_0}{f(s) - 1}
    = \frac{(1-p)(s - s_0)/(1-ps)}{p(s-1)/(1-ps)}
    = \frac{1}{m}\cdot\frac{s - s_0}{s - 1}.
$$

  由归纳法得 $\frac{f_n(s) - s_0}{f_n(s) - 1} = m^{-n}\frac{s - s_0}{s - 1}$，整理（利用 $s_0 = 1/m$）解得

$$
f_n(s) = \frac{(m^n - 1) - m(m^{n-1} - 1)s}{(m^{n+1} - 1) - m(m^n - 1)s}.
$$

  代入 $s=0$ 得 $f_n(0) = \frac{m^n - 1}{m^{n+1} - 1}$。若 $m < 1$（$p < 1/2$），则 $m^n\to 0$，故 $q = \lim_{n\to\infty} f_n(0) = 1$；若 $m > 1$（$p > 1/2$），则 $f_n(0) = \frac{1 - m^{-n}}{m - m^{-n}} \to \frac{1}{m} = \frac{1-p}{p} < 1$，故 $q = \frac{1-p}{p}$，与定理 8.2 一致。

### 8.2

(a) 由于 $T_k \sim \mathrm{Exp}\bigl(\binom{k}{2}\bigr)$ 的期望为 $\mathbb{E}[T_k] = \binom{k}{2}^{-1} = \frac{2}{k(k-1)} = 2\bigl(\frac{1}{k-1} - \frac{1}{k}\bigr)$，对 $n$ 个样本的最近共同祖先时间 $T_{\mathrm{MRCA}}^{(n)} = \sum_{k=2}^n T_k$ 作裂项求和：

$$
\mathbb{E}\bigl[T_{\mathrm{MRCA}}^{(n)}\bigr]
  = 2\sum_{k=2}^n \left(\frac{1}{k-1} - \frac{1}{k}\right)
  = 2\left(1 - \frac{1}{n}\right).
$$

因为非负随机变量列 $T_{\mathrm{MRCA}}^{(n)} \uparrow T_{\mathrm{MRCA}} = \sum_{k=2}^\infty T_k$，由单调收敛定理得从无穷块汇聚至 $1$ 个祖先的总期望时间为

$$
\mathbb{E}[T_{\mathrm{MRCA}}] = \lim_{n\to\infty} 2\left(1 - \frac{1}{n}\right) = 2.
$$

(b) 验证恒等式：

$$
\frac{1}{k^2(k-1)^2}
  = \left(\frac{1}{k-1} - \frac{1}{k}\right)^2
  = \frac{1}{(k-1)^2} + \frac{1}{k^2} - \frac{2}{k-1} + \frac{2}{k}.
$$

由于各 $T_k$ 相互独立且 $\operatorname{Var}(T_k) = \binom{k}{2}^{-2} = \frac{4}{k^2(k-1)^2}$，结合 Basel 级数 $\sum_{j=1}^\infty \frac{1}{j^2} = \frac{\pi^2}{6}$ 与裂项求和，得

$$
\begin{aligned}
\operatorname{Var}(T_{\mathrm{MRCA}})
  &= 4\sum_{k=2}^\infty \frac{1}{k^2(k-1)^2} \\
  &= 4\left[\sum_{k=2}^\infty \frac{1}{(k-1)^2}
     + \sum_{k=2}^\infty \frac{1}{k^2}
     - 2\sum_{k=2}^\infty \left(\frac{1}{k-1} - \frac{1}{k}\right)\right] \\
  &= 4\left[\frac{\pi^2}{6} + \left(\frac{\pi^2}{6} - 1\right) - 2\right]
   = 4\left(\frac{\pi^2}{3} - 3\right) \approx 1.1595 < \infty.
\end{aligned}
$$

### 8.3

在连通 Hamming 图上，两构型 $x,y\in\mathcal{X}=\{1,\dots,q\}^V$ 相邻（$\rho(x,y)=1$）当且仅当它们仅在唯一顶点 $v\in V$ 处取值不同（$x(v)\neq y(v)$），其余顶点全同。记 $N(v)$ 为 $v$ 的邻点集，对任意顶点 $w$ 记其可用色集为 $A_w(x) \coloneqq \{1,\dots,q\}\setminus\{x(u) : u\in N(w)\}$，显然 $|A_w(x)| \ge q - \deg(w) \ge q - \Delta \ge 1$。

构造 $P(x,\cdot)$ 与 $P(y,\cdot)$ 的一步耦合 $(X_1,Y_1)$：两链同时均匀选取同一待更新顶点 $w\in V$，按 $w$ 分类：

1. **$w \notin N(v)$**（包含 $w = v$）：此时 $x$ 与 $y$ 在 $N(w)$ 上完全一致，故 $A_w(x) = A_w(y)$。抽取同一均匀随机色 $U\sim\mathrm{Unif}(A_w(x))$ 并同时赋给 $X_1(w)=Y_1(w)=U$。特别地，若 $w = v$（概率 $1/n$），则 $X_1=Y_1$，距离降至 $\rho(X_1,Y_1)=0$；若 $w\notin N(v)\cup\{v\}$，则 $\rho(X_1,Y_1)=1$。
2. **$w \in N(v)$**：不妨设 $|A_w(x)| \le |A_w(y)|$。因 $x,y$ 仅在 $v$ 处不同，任何颜色 $c\in A_w(y)\setminus\{x(v)\}$ 均未在 $x$ 的 $N(w)$ 中出现，故 $A_w(y)\setminus\{x(v)\} \subseteq A_w(x)$。抽 $U\sim\mathrm{Unif}(A_w(y))$ 令 $Y_1(w)=U$，并规定 $X_1(w)$：

- 若 $U\neq x(v)$，令 $X_1(w) = U$（此时 $X_1(w)=Y_1(w)$，距离保持 $1$）；
- 若 $U = x(v)$ 且 $|A_w(x)| = |A_w(y)|$，此时必有 $A_w(x)\setminus A_w(y) = \{y(v)\}$，令 $X_1(w) = y(v)$；
- 若 $U = x(v)$ 且 $|A_w(x)| < |A_w(y)|$，此时必有 $|A_w(y)| = |A_w(x)| + 1$ 且 $A_w(x) = A_w(y)\setminus\{x(v)\}$，独立均匀抽取 $X_1(w)\sim\mathrm{Unif}(A_w(x))$。

检验边缘分布正确性：若两集合相同，两链取同一均匀颜色。若两集合不同且 $|A_w(x)|=|A_w(y)|=m$ 时，每个 $c\in A_w(x)\cap A_w(y)$ 被选概率为 $1/m$，而 $y(v)$ 被选概率为 ${\mathbb{P}}(U=x(v))=1/m$；当 $|A_w(y)|=m+1$ 且 $|A_w(x)|=m$ 时，每个 $c\in A_w(x)$ 被选概率为 $\frac{1}{m+1} + \frac{1}{m+1}\cdot\frac{1}{m} = \frac{1}{m}$，故 $X_1(w)\sim\mathrm{Unif}(A_w(x))$ 精确成立。

在 $w\in N(v)$ 情形下，距离由 $1$ 增至 $2$ 仅可能发生在 $U = x(v)$ 时，其条件概率至多为 $\frac{1}{|A_w(y)|} \le \frac{1}{q-\Delta}$。综合全部 $w\in V$，

$$
\begin{aligned}
\mathbb{E}\bigl[\rho(X_1,Y_1)\bigr]
  &\le 1 - \frac{1}{n} + \frac{\deg(v)}{n}\cdot\frac{1}{q-\Delta} \\
  &\le 1 - \frac{1}{n}\left(1 - \frac{\Delta}{q-\Delta}\right)
   = 1 - \frac{q-2\Delta}{n(q-\Delta)}
   \le \exp\!\left(-\frac{q-2\Delta}{n(q-\Delta)}\right).
\end{aligned}
$$

因 $q > 2\Delta$，收缩率 $\alpha \coloneqq \frac{q-2\Delta}{n(q-\Delta)} > 0$，且 $\operatorname{diam}_\rho(\mathcal{X}) = n$。由定理 8.14 知延拓链具唯一平稳分布（恰为正常 $q$-着色上的均匀分布 $\pi$），且混合时间满足

$$
t_{\mathrm{mix}}(\varepsilon)
  \le \left\lceil\frac{\ln(n/\varepsilon)}{\alpha}\right\rceil
   = \left\lceil\frac{q-\Delta}{q-2\Delta}\,n\ln\!\left(\frac{n}{\varepsilon}\right)\right\rceil
   = O(n\ln n).
$$

### 8.4

(a) 追踪原底牌下方牌数 $K_t\in\{0,1,\dots,n-1\}$ 的递增过程。当 $K_t = k$（$0\le k\le n-2$）时，牌堆位于原底牌下方（含紧贴其下）的空位共有 $k+1$ 个，在全部 $n$ 个等概率空位中占比 $\frac{k+1}{n}$。故每步洗牌使原底牌上升一位的概率独立地恒为 $\frac{k+1}{n}$，所需步数 $G_k \sim \mathrm{Geom}\bigl(\frac{k+1}{n}\bigr)$ 彼此独立。当 $K_t$ 首次达到 $n-1$（原底牌升至牌顶）后，再经确定性 $1$ 步 $G_{n-1} \equiv 1 \sim \mathrm{Geom}(n/n)$ 将其随机插回牌堆，即到达 $\tau_{\mathrm{top}}$。因此

$$
\tau_{\mathrm{top}} = \sum_{k=0}^{n-1} G_k, \qquad
  G_k \stackrel{\text{indep.}}{\sim} \mathrm{Geom}\!\left(\frac{k+1}{n}\right).
$$

令 $j = n - 1 - k$，则 $G_k$ 恰与收集 $n$ 种等概率赠券时从已有 $j$ 种增至 $j+1$ 种的等待时间 $\mathrm{Geom}\bigl(\frac{n-j}{n}\bigr)$ 同分布，故 $\tau_{\mathrm{top}}$ 与赠券收集时间精确同分布。

(b) 借助上述同分布表示，将 $\tau_{\mathrm{top}}$ 视为独立均匀抽取 $\{1,\dots,n\}$ 集全所有元素所需次数。记 $B_i(t)$ 为前 $t$ 次抽样均未抽中编号 $i$ 的事件，则由并界与 $1-x\le e^{-x}$：

$$
{\mathbb{P}}(\tau_{\mathrm{top}} > t)
  = {\mathbb{P}}\!\left(\bigcup_{i=1}^n B_i(t)\right)
  \le \sum_{i=1}^n {\mathbb{P}}(B_i(t))
  = n\left(1 - \frac{1}{n}\right)^t
  \le n e^{-t/n}.
$$

对任意 $c > 0$ 与满足 $t \ge n\ln n + cn$ 的正整数 $t$，立得 ${\mathbb{P}}(\tau_{\mathrm{top}} > t) \le n e^{-\ln n - c} = e^{-c}$。

(c) 由例 8.13 知 $\tau_{\mathrm{top}}$ 是强平稳时；又因顶牌插入是群 $S_n$ 上的随机游走，全变差距离与初态无关。结合命题 8.12(2) 并取 $c = \ln(1/\varepsilon)$，对 $t = \lceil n\ln n + n\ln(1/\varepsilon)\rceil$ 有

$$
d(t) = \|P^t(\mathrm{id},\cdot) - \pi\|_{\mathrm{TV}}
  \le {\mathbb{P}}_{\mathrm{id}}(\tau_{\mathrm{top}} > t)
  \le e^{-\ln(1/\varepsilon)} = \varepsilon,
$$

从而 $t_{\mathrm{mix}}(\varepsilon) \le \lceil n\ln n + n\ln(1/\varepsilon)\rceil$。

### 8.5

(a) **上界（Fourier $\ell^2$ 谱界）**：由定理 8.18(1) 取 $\alpha=1/2$，半懒惰游走的特征值为 $\lambda_S = 1 - |S|/n$（对 $|S|=k$ 重数为 $\binom{n}{k}$）。因链顶点传递，应用命题 8.16(1) 与 $1-u\le e^{-u}$ 得

$$
\begin{aligned}
4 d_n(t)^2
  &\le \sum_{k=1}^n \binom{n}{k}\left(1 - \frac{k}{n}\right)^{2t}
   \le \sum_{k=1}^n \binom{n}{k} e^{-2kt/n} \\
  &= \left(1 + e^{-2t/n}\right)^n - 1.
\end{aligned}
$$

取 $t = \lceil\frac{1}{2}n\ln n + cn\rceil$（$c>0$），有 $e^{-2t/n} \le n^{-1} e^{-2c}$，从而 $4 d_n(t)^2 \le (1 + e^{-2c}/n)^n - 1 \le \exp(e^{-2c}) - 1$，两边开方得

$$
d_n\!\left(\left\lceil\tfrac{1}{2}n\ln n + cn\right\rceil\right)
  \le \frac{1}{2}\sqrt{\exp(e^{-2c}) - 1}
  \xrightarrow{c\to+\infty} 0.
$$

(b) **下界（Hamming 权重方差界与 CLT 轮廓）**：从 $X_0 = \mathbf{1}$ 出发，设 $R_t \coloneqq \sum_{i=1}^n U_i$ 为前 $t$ 步中从未被选中的坐标个数，其中 $U_i = \mathbf{1}_{\{\text{坐标 }i\text{ 未被刷新}\}}$。给定 $R_t = r$，未刷新的 $r$ 个坐标保持为 $1$，其余 $n-r$ 个已刷新坐标为独立均匀比特，故条件分布满足

$$
W(X_t) \mid R_t \stackrel{d}{=} R_t + B_{n-R_t},
  \qquad B_m \sim \mathrm{Bin}(m, 1/2).
$$

于是 $\mathbb{E}_{\mathbf{1}}[W(X_t)\mid R_t] = \frac{n + R_t}{2}$，$\operatorname{Var}_{\mathbf{1}}(W(X_t)\mid R_t) = \frac{n - R_t}{4}$。因 $\mathbb{E}[R_t] = n(1 - 1/n)^t$，立得 $\mathbb{E}_{\mathbf{1}}[W(X_t)] = \frac{n}{2}\bigl(1 + (1-1/n)^t\bigr)$。

对任意 $i\neq j$，由于 $1 - \frac{2}{n} < (1 - \frac{1}{n})^2$，有非正相关性：

$$
\operatorname{Cov}(U_i, U_j)
  = \left(1 - \frac{2}{n}\right)^t - \left(1 - \frac{1}{n}\right)^{2t} \le 0,
$$

由此 $\operatorname{Var}(R_t) \le \sum_{i=1}^n \operatorname{Var}(U_i) \le \sum_{i=1}^n \mathbb{E}[U_i] = \mathbb{E}[R_t]$。代入全方差公式：

$$
\operatorname{Var}_{\mathbf{1}}\bigl(W(X_t)\bigr)
  = \frac{1}{4}\operatorname{Var}(R_t) + \frac{n - \mathbb{E}[R_t]}{4}
  \le \frac{n}{4}.
$$

现取 $t_n \coloneqq \lfloor\frac{1}{2}n\ln n - cn\rfloor$（$c>0$），则 $\mathbb{E}[R_{t_n}] = n(1-1/n)^{t_n} = e^c\sqrt{n}\,(1 + o(1))$，而 $\operatorname{Var}(R_{t_n}/\sqrt{n}) \le \mathbb{E}[R_{t_n}]/n = O(n^{-1/2}) \to 0$，由 Chebyshev 不等式得 $R_{t_n}/\sqrt{n} \xrightarrow{{\mathbb{P}}} e^c$ 且 $(n - R_{t_n})/n \xrightarrow{{\mathbb{P}}} 1$。对特征函数取条件期望并应用控制收敛定理，得归一化二项项 $\frac{B_{n-R_{t_n}} - (n-R_{t_n})/2}{\sqrt{n}/2} \xrightarrow{d} \mathcal{N}(0,1)$。由 Slutsky 定理，

$$
\frac{W(X_{t_n}) - n/2}{\sqrt{n}/2}
  = \frac{R_{t_n}}{\sqrt{n}} + \frac{B_{n-R_{t_n}} - (n-R_{t_n})/2}{\sqrt{n}/2}
  \xrightarrow{\;d\;} \mathcal{N}(e^c, 1),
$$

而在平稳分布下 $\frac{W - n/2}{\sqrt{n}/2} \xrightarrow{d} \mathcal{N}(0,1)$。考察测试集 $A_n \coloneqq \bigl\{x\in Q_n : W(x) > \frac{n}{2} + \frac{1}{4}e^c\sqrt{n}\bigr\}$，得

$$
\begin{aligned}
\liminf_{n\to\infty} d_n(t_n)
  &\ge \lim_{n\to\infty}\bigl({\mathbb{P}}_{\mathbf{1}}(X_{t_n}\in A_n) - \pi(A_n)\bigr) \\
  &= \bigl(1 - \Phi(-e^c/2)\bigr) - \bigl(1 - \Phi(e^c/2)\bigr) \\
  &= 1 - 2\Phi(-e^c/2) \xrightarrow{c\to+\infty} 1.
\end{aligned}
$$

综合 (a) 与 (b)，半懒惰游走在 $\frac{1}{2}n\ln n$ 处呈现窗宽 $O(n)$ 的 Cutoff。

### 8.6

利用 Eulerian 数递推与精确大整数分数算术计算 $n=52$ 张牌在 $k=5,6,7,8,9$ 步后的精确全变差距离，并以稳定排序模拟 $2000$ 次逆鸽尾洗牌验证平均上升序列数。自包含程序如下：

```python
import math
from fractions import Fraction
import numpy as np

rng = np.random.default_rng(86)
n = 52

def eulerian_row(m_max):
    row = [0, 1]
    for m in range(2, m_max + 1):
        nxt = [0] * (m + 1)
        for r in range(1, m + 1):
            pr = row[r] if r < m else 0
            nxt[r] = r * pr + (m - r + 1) * row[r - 1]
        row = nxt
    return row[1:]

eul = eulerian_row(n)
nf = math.factorial(n)
assert sum(eul) == nf

# 逐项计算精确 TV、渐近截断轮廓与逆洗牌模拟均值
for k in (5, 6, 7, 8, 9):
    a = 1 << k
    an = a ** n
    num = 0
    probs_r = []
    for r, cnt in enumerate(eul, 1):
        top = a + n - r
        cv = math.comb(top, n) if top >= n else 0
        num += cnt * abs(nf * cv - an)
        probs_r.append(float(Fraction(cnt * cv, an)))
    tv = float(Fraction(num, 2 * an * nf))
    c = a / (n ** 1.5)
    asymp = math.erf(1.0 / (4.0 * math.sqrt(6.0) * c))
    assert abs(sum(probs_r) - 1.0) < 1e-12
    assert abs(tv - asymp) < 0.02
    # 模拟 2000 次逆 $a$-洗牌, 统计下降数加 1 即上升序列数
    reps = 2000
    digits = rng.integers(0, a, size=(reps, n))
    order = np.argsort(digits, axis=1, kind="stable")
    r_emp = 1 + np.sum(order[:, :-1] > order[:, 1:], axis=1)
    r_th = sum(r * p for r, p in enumerate(probs_r, 1))
    assert abs(float(r_emp.mean()) - r_th) < 0.35
    print(f"k={k}: TV={tv:.5f} asymp={asymp:.5f} "
          f"E[R]={r_emp.mean():.2f}({r_th:.2f})")
```

**实际运行输出与解读**：

```text
k=5: TV=0.92373 asymp=0.90923 E[R]=19.59(19.61)
k=6: TV=0.61355 asymp=0.60227 E[R]=22.98(22.95)
k=7: TV=0.33406 asymp=0.32759 E[R]=24.70(24.71)
k=8: TV=0.16716 asymp=0.16744 E[R]=25.65(25.60)
k=9: TV=0.08542 asymp=0.08419 E[R]=26.04(26.05)
```

实验结果精确复现了定理 8.19 的结论：(1) 在 $k=5$ 次洗牌时精确全变差距离仍高达 $0.92373$，而跨越 $k=6,7,8$ 时发生骤降（$0.61355 \to 0.33406 \to 0.16716$），此后每增加一次洗牌全变差距离近似减半（$0.16716 \to 0.08542$）；(2) 即使对有限样本 $n=52$，渐近截断轮廓 $\operatorname{erf}\bigl(\frac{1}{4\sqrt{6}\,c}\bigr)$ 已与精确值高度吻合（最大误差不足 $0.015$）；(3) $2000$ 次逆鸽尾洗牌模拟所得平均上升序列数 $E[R]$ 与精确理论期望的偏差不超过 $0.05$，随 $k$ 增大稳步逼近均匀置换期望 $(52+1)/2 = 26.50$。

## 第 9 章\quadLévy 过程、Dirichlet 型与奇异 SPDE 正则性结构

### 9.1

首先验证 $(C_t)_{t \ge 0} \coloneqq (B_{\tau_t})_{t \ge 0}$ 为 Lévy 过程：因 $\tau_0 = 0$ 且 $B_0 = 0$，故 $C_0 = 0$ a.s.；$B$ 轨道连续而 $\tau$ 轨道非降且 càdlàg，复合轨道 $t \mapsto B_{\tau_t}$ 仍为 càdlàg。对任意 $0 = t_0 < t_1 < \dots < t_m$，在给定 $\sigma(\tau_s : s \ge 0)$ 条件下，增量 $C_{t_j} - C_{t_{j-1}} = B_{\tau_{t_j}} - B_{\tau_{t_{j-1}}}$ 相互条件独立且分别服从 $\mathcal{N}(0, \tau_{t_j} - \tau_{t_{j-1}})$。取任意实数 $\theta_1, \dots, \theta_m$，利用塔性质与 $\tau$ 的独立平稳增量：

$$
\begin{aligned}
\mathbb{E}\!\left[\exp\!\left(i\sum_{j=1}^m \theta_j (C_{t_j} - C_{t_{j-1}})\right)\right]
    &= \mathbb{E}\!\left[\prod_{j=1}^m \exp\!\left(-\frac{1}{2}\theta_j^2 (\tau_{t_j} - \tau_{t_{j-1}})\right)\right] \\
    &= \prod_{j=1}^m \exp\!\left(-(t_j - t_{j-1})\sqrt{2 \cdot \frac{1}{2}\theta_j^2}\right) \\
    &= \prod_{j=1}^m e^{-(t_j - t_{j-1})|\theta_j|}.
\end{aligned}
$$

  上式不仅证明了 $(C_t)$ 具有独立平稳增量与随机连续性（$\lim_{h\downarrow 0} e^{-h|\theta|} = 1$），而且精确给出特征函数 $\mathbb{E}[e^{i\theta C_t}] = e^{-t|\theta|}$，即特征指数 $\psi(\theta) = -|\theta|$，故 $C$ 为标准对称 Cauchy 过程。

  因 $e^{-t|\theta|} \in L^1({\mathbb{R}})$（$t > 0$），由 Fourier 逆转公式立得概率密度：

$$
f_{C_t}(x) = \frac{1}{2\pi}\int_{-\infty}^\infty e^{-i\theta x - t|\theta|}\,\mathrm{d}\theta
    = \frac{1}{\pi}\operatorname{Re}\!\int_0^\infty e^{-(t + ix)\theta}\,\mathrm{d}\theta
    = \frac{t}{\pi(t^2 + x^2)}.
$$

  当 $t = 1$ 时，$f_{C_1}(x) = \frac{1}{\pi(1 + x^2)}$。因为 $|x|^p (1 + x^2)^{-1} \sim |x|^{p - 2}$（$|x| \to \infty$），绝对矩积分 $\mathbb{E}[|C_1|^p] = \frac{2}{\pi}\int_0^\infty \frac{x^p}{1 + x^2}\,\mathrm{d} x$ 收敛须同时满足原点处 $p>-1$ 与无穷远处 $p-2<-1$，这两条件也充分，即 $p \in (-1, 1)$（对正指数 $p > 0$ 为 $0 < p < 1$）；特别地，均值与方差均不存在。

### 9.2

按方程 (9.1) 的标准截断约定 $\mathbf{1}_{|x|<1}$ 逐一计算三元组 $(b, \sigma^2, \nu)$：

  (a) **标准 Poisson 过程**（速率 $\lambda > 0$）：$X_t \sim \mathrm{Pois}(\lambda t)$，直接求和得

$$
\mathbb{E}[e^{i\theta X_t}] = \sum_{n=0}^\infty e^{-\lambda t}\frac{(\lambda t)^n}{n!} e^{i\theta n}
    = \exp\!\bigl(t\lambda(e^{i\theta} - 1)\bigr),
$$

  故 $\psi(\theta) = \lambda(e^{i\theta} - 1)$。因唯一跳跃幅度 $x = 1$ 落在 $|x| \ge 1$ 区域，截断项 $i\theta x\,\mathbf{1}_{|x|<1}$ 为零，从而三元组为 $(b, \sigma^2, \nu) = (0, 0, \lambda\delta_1)$。此时 $\int(1 \wedge x^2)\,\nu(\mathrm{d} x) = \lambda < \infty$，且 $\int_{|x|<1}|x|\,\nu(\mathrm{d} x) = 0 < \infty$，为有限活动、有限变差过程。

  (b) **复合 Poisson 过程**（速率 $\lambda > 0$，跳幅分布 $\mu_Y$）：不失一般性设 $\mu_Y(\{0\}) = 0$（零跳不改变路径），由条件期望得 $\psi(\theta) = \lambda\int_{{\mathbb{R}}\setminus\{0\}}(e^{i\theta x} - 1)\,\mu_Y(\mathrm{d} x)$。改写为方程 (9.1) 形式：

$$
\psi(\theta) = i\theta\left(\lambda\int_{0 < |x| < 1} x\,\mu_Y(\mathrm{d} x)\right)
    + \int_{{\mathbb{R}}\setminus\{0\}} \bigl(e^{i\theta x} - 1 - i\theta x\,\mathbf{1}_{|x|<1}\bigr)\,\lambda\mu_Y(\mathrm{d} x).
$$

  故三元组为 $\sigma^2 = 0$、$\nu = \lambda\mu_Y|_{{\mathbb{R}}\setminus\{0\}}$、$b = \lambda\int_{0 < |x| < 1} x\,\mu_Y(\mathrm{d} x)$。显然 $\int(1 \wedge x^2)\,\nu(\mathrm{d} x) \le \lambda < \infty$ 与 $\int_{|x|<1}|x|\,\nu(\mathrm{d} x) \le \lambda < \infty$，同样有限活动且有限变差。

  (c) **Gamma 过程**（参数 $\alpha, \beta > 0$）：由 Gamma 分布特征函数 $\mathbb{E}[e^{i\theta X_t}] = (1 - i\theta/\beta)^{-\alpha t}$，得 $\psi(\theta) = -\alpha\ln(1 - i\theta/\beta)$（取主值分支）。为将其写成 Lévy–Khintchine 积分，考虑函数 $g(\theta) \coloneqq \int_0^\infty (e^{i\theta x} - 1)\frac{e^{-\beta x}}{x}\,\mathrm{d} x$。因被积函数对 $\theta$ 的导数受 $e^{-\beta x} \in L^1(0,\infty)$ 控制，积分号下求导得

$$
g'(\theta) = i\int_0^\infty e^{-(\beta - i\theta)x}\,\mathrm{d} x = \frac{i}{\beta - i\theta}
    = \frac{\mathrm{d}}{\mathrm{d}\theta}\bigl[-\ln(1 - i\theta/\beta)\bigr],
$$

  且 $g(0) = 0$，故 $\psi(\theta) = \alpha\int_0^\infty (e^{i\theta x} - 1)\frac{e^{-\beta x}}{x}\,\mathrm{d} x$。由此读出三元组：$\sigma^2 = 0$，Lévy 测度 $\nu(\mathrm{d} x) = \alpha x^{-1} e^{-\beta x}\mathbf{1}_{(0,\infty)}(x)\,\mathrm{d} x$，截断漂移 $b = \alpha\int_0^1 e^{-\beta x}\,\mathrm{d} x = \frac{\alpha}{\beta}(1 - e^{-\beta})$。检验可积条件：

$$
\int_0^1 x\,\nu(\mathrm{d} x) = \alpha\int_0^1 e^{-\beta x}\,\mathrm{d} x < \infty, \qquad
    \int_1^\infty 1\,\nu(\mathrm{d} x) \le \alpha\int_1^\infty e^{-\beta x}\,\mathrm{d} x < \infty,
$$

  故 $\int(1\wedge x^2)\,\nu(\mathrm{d} x) < \infty$ 且 $\int_{|x|<1}|x|\,\nu(\mathrm{d} x) < \infty$。值得注意的是，尽管 $\nu((0,\infty)) = \infty$（任意正时间段内均有无穷多次正小跳），Gamma 过程仍具有有限变差，是一个纯跳跃下属过程（Laplace 指数 $\Phi(\lambda) = \alpha\ln(1 + \lambda/\beta)$）。

### 9.3

对任意 $u \in {\mathcal{S}}({\mathbb{R}}^d)$，按给定 Fourier 约定，Plancherel 定理为 $\int_{{\mathbb{R}}^d} |f(x)|^2\,\mathrm{d} x = (2\pi)^{-d}\int_{{\mathbb{R}}^d} |\widehat{f}(\xi)|^2\,\mathrm{d}\xi$。令平移差分 $f_h(x) \coloneqq u(x + h) - u(x)$，则 $\widehat{f_h}(\xi) = (e^{i\xi\cdot h} - 1)\widehat{u}(\xi)$，且 $|e^{i\xi\cdot h} - 1|^2 = 2\bigl(1 - \cos(\xi\cdot h)\bigr)$。令 $y = x + h$ 并应用 Tonelli 定理与 Plancherel 定理：

$$
\begin{aligned}
\frac{1}{2}\iint_{{\mathbb{R}}^d \times {\mathbb{R}}^d} \frac{|u(x) - u(y)|^2}{|x - y|^{d+\alpha}}\,\mathrm{d} x\,\mathrm{d} y
    &= \frac{1}{2}\int_{{\mathbb{R}}^d} \frac{\mathrm{d} h}{|h|^{d+\alpha}}\int_{{\mathbb{R}}^d} |u(x + h) - u(x)|^2\,\mathrm{d} x \\
    &= \frac{1}{(2\pi)^d}\int_{{\mathbb{R}}^d} |\widehat{u}(\xi)|^2 I(\xi)\,\mathrm{d}\xi,
\end{aligned}
$$

  其中 $I(\xi) \coloneqq \int_{{\mathbb{R}}^d} \frac{1 - \cos(\xi\cdot h)}{|h|^{d+\alpha}}\,\mathrm{d} h$。对非零 $\xi \in {\mathbb{R}}^d$，借旋转不变性与伸缩变换 $z = |\xi| h$ 得 $I(\xi) = |\xi|^\alpha I(e_1)$，其中 $e_1 = (1, 0, \dots, 0)$。

  为显式计算 $I(e_1)$，代入提示中的 Schwinger 参数恒等式并交换积分次序（被积函数非负）：

$$
\begin{aligned}
I(e_1)
    &= \frac{1}{\Gamma\bigl(\frac{d+\alpha}{2}\bigr)} \int_0^\infty t^{\frac{d+\alpha}{2} - 1}
       \left(\int_{{\mathbb{R}}^d} (1 - \cos z_1) e^{-t|z|^2}\,\mathrm{d} z\right)\mathrm{d} t.
\end{aligned}
$$

  由高斯积分公式 $\int_{{\mathbb{R}}^d} e^{-t|z|^2}\,\mathrm{d} z = (\pi/t)^{d/2}$ 与 $\int_{\mathbb{R}} \cos(z_1) e^{-t z_1^2}\,\mathrm{d} z_1 = (\pi/t)^{1/2} e^{-1/(4t)}$，内层积分恰为 $(\pi/t)^{d/2}(1 - e^{-1/(4t)})$。代入并作变量代换 $s = \frac{1}{4t}$（$\mathrm{d} t = -\frac{\mathrm{d} s}{4s^2}$）：

$$
\begin{aligned}
I(e_1)
    &= \frac{\pi^{d/2}}{\Gamma\bigl(\frac{d+\alpha}{2}\bigr)} \int_0^\infty t^{\frac{\alpha}{2} - 1}\bigl(1 - e^{-1/(4t)}\bigr)\,\mathrm{d} t \\
    &= \frac{\pi^{d/2} 2^{-\alpha}}{\Gamma\bigl(\frac{d+\alpha}{2}\bigr)} \int_0^\infty s^{-\frac{\alpha}{2} - 1}\bigl(1 - e^{-s}\bigr)\,\mathrm{d} s.
\end{aligned}
$$

  由于 $\alpha \in (0, 2)$，对最后积分作一次分部积分（边界项 $s^{-\alpha/2}(1 - e^{-s})$ 在 $s \to 0^+$ 时为 $O(s^{1 - \alpha/2}) \to 0$，在 $s \to \infty$ 时为 $O(s^{-\alpha/2}) \to 0$）：

$$
\int_0^\infty s^{-\frac{\alpha}{2} - 1}(1 - e^{-s})\,\mathrm{d} s
    = \frac{2}{\alpha}\int_0^\infty s^{-\frac{\alpha}{2}} e^{-s}\,\mathrm{d} s
    = \frac{2}{\alpha}\Gamma\!\left(1 - \frac{\alpha}{2}\right).
$$

  从而 $I(e_1) = \frac{\pi^{d/2}\Gamma(1 - \alpha/2)}{\alpha 2^{\alpha - 1}\Gamma((d+\alpha)/2)}$。令 $c_{d,\alpha} \coloneqq I(e_1)^{-1} = \frac{\alpha 2^{\alpha - 1}\Gamma((d+\alpha)/2)}{\pi^{d/2}\Gamma(1 - \alpha/2)}$，即有

$$
\frac{c_{d,\alpha}}{2}\iint_{{\mathbb{R}}^d\times{\mathbb{R}}^d} \frac{|u(x)-u(y)|^2}{|x-y|^{d+\alpha}}\,\mathrm{d} x\,\mathrm{d} y
    = \frac{1}{(2\pi)^d}\int_{{\mathbb{R}}^d} |\xi|^\alpha |\widehat{u}(\xi)|^2\,\mathrm{d}\xi
    = \bigl\langle (-\Delta)^{\alpha/2} u,\, u\bigr\rangle_{L^2}.
$$

### 9.4

(a) 记 $\sigma_k^2 \coloneqq (4\pi^2 |k|^2 + m^2)^{-1}$。因 $\mathbb{E}[\xi_k \overline{\xi_\ell}] = \delta_{k\ell}$ 且 $X_N(0) = \sum_{|k| \le N} \sigma_k \xi_k$ 为实值高斯变量，直接计算方差：

$$
C_N = \mathbb{E}\bigl[X_N(0)^2\bigr] = \sum_{k \in {\mathbb{Z}}^2,\, |k| \le N} \frac{1}{4\pi^2 |k|^2 + m^2}.
$$

  用平面极坐标积分比较格点求和：对 $|k| \ge 1$，将单位正方形 $Q_k = k + [-\frac{1}{2}, \frac{1}{2})^2$ 上的函数 $g(y) \coloneqq (4\pi^2 |y|^2 + m^2)^{-1}$ 与 $g(k)$ 比较，由中值定理 $|g(y) - g(k)| \lesssim (1 + |k|)^{-3}$（其在 ${\mathbb{Z}}^2$ 上绝对可和），故

$$
\begin{aligned}
C_N &= \int_{|y| \le N} \frac{\mathrm{d} y}{4\pi^2 |y|^2 + m^2} + O(1) \\
        &= \int_0^N \frac{2\pi r\,\mathrm{d} r}{4\pi^2 r^2 + m^2} + O(1)
         = \frac{1}{4\pi}\ln\!\left(1 + \frac{4\pi^2 N^2}{m^2}\right) + O(1)
         = \frac{1}{2\pi}\ln N + O(1).
\end{aligned}
$$

  故 $C_N = \Theta(\ln N) \to \infty$。特别地，$\mathbb{E}[\langle X_N^2, 1\rangle] = C_N \to \infty$，而下文 (b) 取 $n=0$ 给出方差至多 $2\sum_k\sigma_k^4<\infty$。由 Chebyshev 不等式，$\langle X_N^2,1\rangle$ 依概率趋于 $+\infty$，故 $X_N^2$ 不能依概率收敛为随机分布。

  (b) 记 $\widehat{X}_k \coloneqq \sigma_k \xi_k$，则 $\mathbb{E}[\widehat{X}_k \widehat{X}_\ell] = \delta_{k+\ell,0}\,\sigma_k^2$。展开 Wick 平方的 Fourier 系数：

$$
\widehat{:\!X_N^2\!:}(n) = \sum_{\substack{k + \ell = n \\ |k|, |\ell| \le N}} \Bigl(\widehat{X}_k \widehat{X}_\ell - \mathbb{E}[\widehat{X}_k \widehat{X}_\ell]\Bigr), \qquad n \in {\mathbb{Z}}^2.
$$

  对零均值复高斯变量应用 Isserlis–Wick 公式，$\operatorname{Cov}(\widehat{X}_k \widehat{X}_\ell, \widehat{X}_{k'}\widehat{X}_{\ell'}) = \sigma_k^2 \sigma_\ell^2(\delta_{k,k'}\delta_{\ell,\ell'} + \delta_{k,\ell'}\delta_{\ell,k'})$。对所有满足 $M < \max(|k|, |\ell|) \le N$（设 $N > M$）的指标求和，得差分的 $n$ 阶频谱方差：

$$
\mathbb{E}\bigl[\bigl|\widehat{:\!X_N^2\!:}(n) - \widehat{:\!X_M^2\!:}(n)\bigr|^2\bigr]
    = 2\sum_{\substack{k + \ell = n \\ M < \max(|k|, |\ell|) \le N}} \sigma_k^2 \sigma_\ell^2.
$$

  下面证明全和 $S(n) \coloneqq \sum_{k \in {\mathbb{Z}}^2} \sigma_k^2 \sigma_{n - k}^2$ 满足 $S(n) \lesssim \frac{\ln(2 + |n|)}{1 + |n|^2}$：当 $n = 0$ 时 $\sum_k (4\pi^2|k|^2 + m^2)^{-2} < \infty$；当 $|n| \ge 1$ 时将求和拆成三区：(i) $|k| \le |n|/2$ 时 $|n - k| \ge |n|/2$，故该部分受控于 $|n|^{-2}\sum_{|k| \le |n|/2} (1 + |k|^2)^{-1} \lesssim \frac{\ln(2 + |n|)}{|n|^2}$；(ii) $|n - k| \le |n|/2$ 由对称性具相同界；(iii) $|k| > |n|/2$ 且 $|n - k| > |n|/2$ 时，由 Cauchy–Schwarz 或分片比较受控于 $\sum_{|k| > |n|/2} |k|^{-4} \lesssim |n|^{-2}$。

  于是对任意 $\varepsilon > 0$，级数

$$
\sum_{n \in {\mathbb{Z}}^2} (1 + |n|^2)^{-\varepsilon}\,S(n)
    \lesssim \sum_{n \in {\mathbb{Z}}^2} \frac{\ln(2 + |n|)}{(1 + |n|^2)^{1 + \varepsilon}} < \infty
$$

  收敛（二维极坐标下 $\int_1^\infty r^{-1 - 2\varepsilon}\ln r\,\mathrm{d} r < \infty$）。由于对每个固定 $n$，截断尾和 $2\sum_{k+\ell=n,\, \max(|k|,|\ell|)>M} \sigma_k^2 \sigma_\ell^2 \to 0$（$M \to \infty$）且被 $2 S(n)$ 一致控制，由控制收敛定理得

$$
\mathbb{E}\Bigl[\bigl\|:\!X_N^2\!: - :\!X_M^2\!:\bigr\|_{H^{-\varepsilon}({\mathbb{T}}^2)}^2\Bigr]
    = \sum_{n \in {\mathbb{Z}}^2} (1 + |n|^2)^{-\varepsilon} \mathbb{E}\bigl[\bigl|\widehat{:\!X_N^2\!:}(n) - \widehat{:\!X_M^2\!:}(n)\bigr|^2\bigr]
    \xrightarrow{M, N \to \infty} 0,
$$

  故 $\{:\!X_N^2\!:\}$ 在 $L^2(\Omega; H^{-\varepsilon}({\mathbb{T}}^2))$ 中 Cauchy 收敛于良定义的随机分布。

### 9.5

(a) 在 $d$ 维空间配抛物标度 $\mathfrak{s} = (2, 1, \dots, 1)$ 下，有效抛物维数为 $|\mathfrak{s}| = d + 2$。由命题 9.12(1)，对任意极小 $\kappa > 0$：

- 时空白噪声 $\Xi$（对应 $\xi$）的齐次度为 $|\Xi| = -\frac{d+2}{2} - \kappa$；
- 线性解 $\mathcal{I}(\Xi)$（对应 $\Psi = (\partial_t - \Delta)^{-1}\xi$）提升 $2$ 阶，齐次度为 $|\mathcal{I}(\Xi)| = 1 - \frac{d}{2} - \kappa$；
- 空间梯度 $\mathcal{I}'(\Xi)$（对应 $\nabla\Psi$）降 $1$ 阶，齐次度为 $|\mathcal{I}'(\Xi)| = -\frac{d}{2} - \kappa$；
- 二次非线性驱动项 $(\mathcal{I}'(\Xi))^2$（对应 $|\nabla\Psi|^2$）的齐次度为 $-d - 2\kappa$。

  (b) **视角一（微观抛物重标度）**：令 $h_\lambda(t, x) \coloneqq \lambda^{-\alpha} h(\lambda^2 t, \lambda x)$（$\lambda \downarrow 0$），则 $(\partial_t - \Delta)h_\lambda = \lambda^{2 - \alpha}[(\partial_t - \Delta)h](\lambda^2 t, \lambda x)$，且 $\nabla h(\lambda^2 t, \lambda x) = \lambda^{\alpha - 1}\nabla h_\lambda(t, x)$。代入 KPZ 方程并记重标度白噪声 $\xi_\lambda(t, x) \coloneqq \lambda^{(d+2)/2}\xi(\lambda^2 t, \lambda x) \stackrel{d}{=} \xi$：

$$
(\partial_t - \Delta) h_\lambda
    = \lambda^{2 - \alpha + 2(\alpha - 1)}|\nabla h_\lambda|^2 + \lambda^{2 - \alpha - (d+2)/2}\xi_\lambda.
$$

  令噪声前幂次为零得 $\alpha = 1 - \frac{d}{2}$，此时非线性项前的标度因子为 $\lambda^\alpha = \lambda^{1 - d/2}$。因此当 $\lambda \downarrow 0$ 时：

- $d = 1$：标度盈余 $\delta = 1 - \frac{1}{2} = \frac{1}{2} > 0$，非线性项在小尺度严格衰减，满足局部亚临界条件；
- $d = 2$：标度盈余 $\delta = 1 - \frac{2}{2} = 0$，非线性项与线性扩散及噪声具有完全相同的标度，处于精确临界状态。

  **视角二（正则性结构树展开齐次度增量）**：在抽象不动点 $H = \mathcal{I}((\nabla H)^2 + \Xi) + \cdots$ 中，用任意子节点 $\mathcal{I}'(\tau_1)\mathcal{I}'(\tau_2)$ 替换一个噪声叶节点 $\Xi$（等价于将方程展开深入一步），若每增加一次二元树分叉（新添两个边 $\mathcal{I}'$ 与一个叶 $\Xi$），齐次度变化量为

$$
\Delta_{\mathrm{tree}} = |\mathcal{I}'(\Xi)^2| - |\Xi|
    = (-d - 2\kappa) - \left(-\frac{d+2}{2} - \kappa\right)
    = 1 - \frac{d}{2} - \kappa.
$$

  当 $d = 1$ 且取 $\kappa < \frac{1}{2}$ 时，$\Delta_{\mathrm{tree}} = \frac{1}{2} - \kappa > 0$，故任意给定阈值 $\gamma$ 以下仅存在有限个树符号，模型空间各齐次层有限维且 $A$ 无聚点。反之当 $d = 2$ 时，形式齐次度增量 $1 - \frac{d}{2} = 0$（计入 $-\kappa$ 甚至为 $-\kappa < 0$），沿链条 $\Xi \to (\mathcal{I}'(\Xi))^2 \to \mathcal{I}'(\Xi)\mathcal{I}'((\mathcal{I}'(\Xi))^2) \to \cdots$ 生成无穷多个齐次度均为 $-2$（或向 $-\infty$ 漂移）的树符号，使常规的亚临界构造无法在有限阶截断中只保留有限个符号。

  (c) 在 $d = 1$ 中，记 $|\Xi| = -\frac{3}{2} - \kappa$、$|\mathcal{I}'(\Xi)| = -\frac{1}{2} - \kappa$（$\mathcal{I}'$ 提升齐次度 $+1$）。仅计噪声叶与二元分叉，按分叉次数从少到多，1D KPZ 方程右端 $(\partial_x h)^2 + \Xi$ 展开出的前四组负齐次度核心树符号依次为：

1. $\Xi$：齐次度 $-\frac{3}{2} - \kappa$；
2. $\bigl(\mathcal{I}'(\Xi)\bigr)^2$：齐次度 $-1 - 2\kappa$；
3. $\mathcal{I}'(\Xi)\,\mathcal{I}'\bigl((\mathcal{I}'(\Xi))^2\bigr)$：齐次度 $-\frac{1}{2} - 3\kappa$（单因子 $\mathcal{I}'(\Xi)$ 为 $-\frac{1}{2} - \kappa$）；
4. $\bigl(\mathcal{I}'((\mathcal{I}'(\Xi))^2)\bigr)^2$ 与 $\mathcal{I}'(\Xi)\,\mathcal{I}'\bigl(\mathcal{I}'(\Xi)\,\mathcal{I}'((\mathcal{I}'(\Xi))^2)\bigr)$：齐次度均为 $-4\kappa$。

### 9.6

对 $\alpha = 1/2, \beta = 1$，取 $B_{\alpha,\beta} = \alpha^{-1}\arctan(\beta\tan(\frac{\pi\alpha}{2})) = \frac{\pi}{2}$ 与 $S_{\alpha,\beta} = (1 + \beta^2\tan^2(\frac{\pi\alpha}{2}))^{1/(2\alpha)} = 2$，一般 CMS 抽样公式对 $t = 1$ 生成 $1/2$-稳定下属过程变量 $\tau_1$，其精确分布与标准布朗运动首达水平 $1$ 的首达时 $T_1 \stackrel{d}{=} 1/Z^2$ 完全一致。在一维布朗路径模拟中，若相邻网格点均满足 $b_0, b_1 < 1$，步内布朗桥越过水平 $1$ 的精确概率为 $\exp\bigl(-2(1 - b_0)(1 - b_1)/\Delta t\bigr)$，加入该修正即可准确判定首达时所在的网格区间。以区间中点近似首达时不影响网格端点上的分布函数估计。自包含验证程序如下：

```python
import numpy as np
from scipy import stats

rng = np.random.default_rng(96)
t_lev, M_cms = 1.0, 80000

# (a) CMS 算法抽取 beta=1 的 1/2-稳定下属过程样本
al, be = 0.5, 1.0
B_ab = np.arctan(be * np.tan(0.5 * np.pi * al)) / al
S_ab = (1.0 + (be * np.tan(0.5 * np.pi * al)) ** 2) ** (
    0.5 / al
)
U = rng.uniform(-0.5 * np.pi, 0.5 * np.pi, size=M_cms)
W = rng.exponential(1.0, size=M_cms)
p1 = np.sin(al * (U + B_ab)) / (np.cos(U) ** (1.0 / al))
p2 = (np.cos(U - al * (U + B_ab)) / W) ** ((1.0 - al) / al)
tau_cms = (t_lev ** 2) * S_ab * p1 * p2

def levy_cdf(s):
    return 2.0 * (1.0 - stats.norm.cdf(t_lev / np.sqrt(s)))

def levy_pdf(s):
    c0 = t_lev / np.sqrt(2.0 * np.pi * (s ** 3))
    return c0 * np.exp(-0.5 * (t_lev ** 2) / s)

ks_cms = stats.kstest(tau_cms, levy_cdf)
cnt, ed = np.histogram(tau_cms, bins=40, range=(0.1, 6.0))
emp_pdf = cnt / (M_cms * np.diff(ed))
width = np.diff(ed)
pts = ed[:-1, None] + (np.arange(256) + 0.5) * width[:, None] / 256
l1_cms = float(width @ np.abs(emp_pdf[:, None] - levy_pdf(pts)).mean(axis=1))
assert ks_cms.statistic < 0.01 and l1_cms < 0.04
print(f"CMS 1/2-stable: KS={ks_cms.statistic:.4f} "
      f"(p={ks_cms.pvalue:.3f}) L1={l1_cms:.4f}")

# (b) 一维布朗运动首达水平 1 的首达时 (含布朗桥步内越界修正)
M_bm, dt_bm, T_max = 15000, 0.005, 40.0
n_bm = int(T_max / dt_bm)
hits = np.full(M_bm, np.inf)
B = np.zeros(M_bm)
alive = np.ones(M_bm, dtype=bool)
sq_dt = np.sqrt(dt_bm)
for k in range(n_bm):
    idx = np.flatnonzero(alive)
    if idx.size == 0:
        break
    b0 = B[idx]
    b1 = b0 + rng.normal(0.0, sq_dt, size=idx.size)
    crossed = b1 >= t_lev
    sub = ~crossed
    if np.any(sub):
        p_br = np.exp(-2.0 * (t_lev - b0[sub])
                      * (t_lev - b1[sub]) / dt_bm)
        br_hit = rng.random(size=p_br.size) < p_br
        c_idx = idx[crossed]
        b_idx = idx[sub][br_hit]
        if c_idx.size > 0:
            hits[c_idx] = (k + 0.5) * dt_bm
            alive[c_idx] = False
        if b_idx.size > 0:
            hits[b_idx] = (k + 0.5) * dt_bm
            alive[b_idx] = False
    else:
        hits[idx] = (k + 0.5) * dt_bm
        alive[idx] = False
    B[idx] = b1

s_grid = np.array([0.25, 0.5, 1.0, 2.0, 5.0, 15.0, 35.0])
emp_cdf = np.array([np.mean(hits <= s) for s in s_grid])
th_cdf = levy_cdf(s_grid)
max_err = float(np.max(np.abs(emp_cdf - th_cdf)))
assert max_err < 0.015
print(f"BM hit: max_CDF_err={max_err:.4f} "
      f"P(T<=1)={emp_cdf[2]:.4f} (th={th_cdf[2]:.4f})")

# (c) 独立布朗从属变换验证 Cauchy 分布 (呼应习题 9.1)
Z = rng.normal(size=M_cms)
C = np.sqrt(tau_cms) * Z
ks_c = stats.kstest(C, stats.cauchy.cdf)
assert ks_c.statistic < 0.01
print(f"Subord BM -> Cauchy: KS={ks_c.statistic:.4f} "
      f"(p={ks_c.pvalue:.3f})")
```

**实际运行输出与解读**：

```text
CMS 1/2-stable: KS=0.0028 (p=0.557) L1=0.0343
BM hit: max_CDF_err=0.0064 P(T<=1)=0.3169 (th=0.3173)
Subord BM -> Cauchy: KS=0.0019 (p=0.933)
```

实验结果与理论相符：(1) CMS 生成的 $80{,}000$ 个 $1/2$-稳定下属过程样本与精确 Lévy 分布的 KS 统计量仅为 $0.0028$（$p = 0.557$），直方图与 Lévy 密度在 $[0.1, 6.0]$ 上的 $L^1$ 误差按每箱 $256$ 个中点求积，约为 $0.0343$；(2) $15{,}000$ 条布朗路径经步内桥修正后的首达时经验分布函数在跨度为 $140$ 倍的 $7$ 个测试点上与 Lévy 分布函数最大绝对误差仅 $0.0064$（$P(T_1 \le 1) = 0.3169$ 紧贴理论值 $0.3173$）；(3) 独立正态变量按 $\sqrt{\tau_1}$ 缩放后与标准 Cauchy 分布的 KS 统计量为 $0.0019$（$p = 0.933$），数值上直观印证了习题 9.1 的从属表示。

## 第 10 章\quad点过程、行列式点过程（DPP）与随机几何

### 10.1

由 Slivnyak–Mecke 定理 10.5，齐次 Poisson 点过程 $\Phi\sim\mathrm{PPP}(\lambda\,\mathrm{d} x)$ 的 Palm 分布满足 ${\mathbb{P}}_\Phi^0 = \operatorname{Law}(\Phi+\delta_0)$，即在典型点移至原点后，其余点构型 $\Phi\setminus\{0\}$ 在 ${\mathbb{P}}_\Phi^0$ 下与原始 $\mathrm{PPP}(\lambda\,\mathrm{d} x)$ 同分布。因此对任意 $r\ge 0$，最近邻距离 $D_1$ 的生存函数恰等于半径 $r$ 闭圆盘 $B_r(0)$ 的空隙概率：${\mathbb{P}}_\Phi^0(D_1 > r) = {\mathbb{P}}(\Phi(B_r(0)) = 0) = \exp(-\lambda\pi r^2)$。由此得分布函数 $F_{D_1}(r) = 1 - e^{-\lambda\pi r^2}$（$r\ge 0$），求导得 Rayleigh 概率密度 $f_{D_1}(r) = 2\lambda\pi r\, e^{-\lambda\pi r^2}$（$r\ge 0$）。令 $u=\lambda\pi r^2$ 计算前两阶矩：

$$
\begin{aligned}
\mathbb{E}^0[D_1]
  &= \int_0^\infty e^{-\lambda\pi r^2}\,\mathrm{d} r = \frac{1}{2\sqrt{\lambda}}, \\
  \mathbb{E}^0[D_1^2]
  &= \int_0^\infty 2r\,e^{-\lambda\pi r^2}\,\mathrm{d} r
   = \frac{1}{\lambda\pi}\int_0^\infty e^{-u}\,\mathrm{d} u = \frac{1}{\lambda\pi},
\end{aligned}
$$

于是方差为 $\operatorname{Var}^0(D_1) = \mathbb{E}^0[D_1^2] - (\mathbb{E}^0[D_1])^2 = \frac{4 - \pi}{4\pi\lambda}$。

### 10.2

(a) 将总点数写为 $|\Phi| = \sum_{i=1}^N \mathbf{1}_{\{i\in\Phi\}}$。由定义 10.7，${\mathbb{P}}(i\in\Phi)=K_{ii}$，对 $i\neq j$ 有 ${\mathbb{P}}(i,j\in\Phi) = K_{ii}K_{jj} - |K_{ij}|^2$，故一阶矩 $\mathbb{E}[|\Phi|] = \sum_{i=1}^N K_{ii} = \operatorname{Tr}(K)$。利用 Hermitian 性 $K_{ji}=\overline{K_{ij}}$ 计算二阶矩：

$$
\begin{aligned}
\mathbb{E}\bigl[|\Phi|^2\bigr]
  &= \sum_{i=1}^N K_{ii} + \sum_{i\neq j}\bigl(K_{ii}K_{jj} - |K_{ij}|^2\bigr) \\
  &= \bigl(\operatorname{Tr}(K)\bigr)^2 + \operatorname{Tr}(K) - \sum_{i,j=1}^N K_{ij}K_{ji}
   = \bigl(\operatorname{Tr}(K)\bigr)^2 + \operatorname{Tr}\bigl(K - K^2\bigr).
\end{aligned}
$$

减去 $(\operatorname{Tr}(K))^2$ 即得 $\operatorname{Var}(|\Phi|) = \operatorname{Tr}(K(I - K)) = \sum_{j=1}^N \lambda_j(1 - \lambda_j)$，其中 $\lambda_j\in[0,1]$ 为 $K$ 的特征值（亦可对 (10.10) 令 $z_1=\cdots=z_N=z$ 得 $\mathbb{E}[z^{|\Phi|}] = \prod_{j=1}^N (1 - \lambda_j + \lambda_j z)$ 后求导验证）。

(b) 若 $K$ 为正交投影阵（特征值全为 $0$ 或 $1$，即 $K^2 = K$），则 $K(I-K)=0$，由 (a) 立得 $\operatorname{Var}(|\Phi|)=0$ 且 $\mathbb{E}[|\Phi|] = \operatorname{Tr}(K) = \operatorname{rank}(K)$。方差为零的随机变量几乎必然等于其期望，故 ${\mathbb{P}}(|\Phi|=\operatorname{rank}(K))=1$。

### 10.3

先验证函数系 $\psi_j(z) \coloneqq \frac{z^j}{\sqrt{\pi j!}}e^{-|z|^2/2}$（$j=0,1,\dots,n-1$）在 $L^2({\mathbb{C}},\mathrm{d}^2 z)$ 中标准正交：用极坐标 $z=re^{i\theta}$，

$$
\begin{aligned}
\int_{\mathbb{C}} \psi_j(z)\overline{\psi_k(z)}\,\mathrm{d}^2 z
  &= \frac{1}{\pi\sqrt{j!\,k!}}\int_0^\infty r^{j+k+1}e^{-r^2}\,\mathrm{d} r
     \int_0^{2\pi} e^{i(j-k)\theta}\,\mathrm{d}\theta \\
  &= \frac{\delta_{jk}}{j!}\int_0^\infty 2r^{2j+1}e^{-r^2}\,\mathrm{d} r
   = \frac{\delta_{jk}}{j!}\int_0^\infty u^j e^{-u}\,\mathrm{d} u
   = \delta_{jk}.
\end{aligned}
$$

构造 $n\times n$ 矩阵 $M = \bigl(\psi_{a-1}(z_b)\bigr)_{a,b=1}^n$。提出第 $a$ 行公因子 $(\pi(a-1)!)^{-1/2}$ 及第 $b$ 列公因子 $e^{-|z_b|^2/2}$，余下为 Vandermonde 矩阵 $(z_b^{a-1})_{a,b=1}^n$，故

$$
\det(M)
  = \left(\prod_{j=0}^{n-1}\frac{1}{\sqrt{\pi\,j!}}\right)
    \left(\prod_{b=1}^n e^{-|z_b|^2/2}\right)
    \prod_{1\le j<k\le n}(z_k - z_j).
$$

注意到矩阵乘积 $M^* M$ 的 $(j,k)$ 元恰为

$$
(M^* M)_{jk}
  = \sum_{a=0}^{n-1}\overline{\psi_a(z_j)}\psi_a(z_k)
  = K_n^{\mathrm{Gin}}(z_k, z_j)
  = \overline{K_n^{\mathrm{Gin}}(z_j, z_k)},
$$

从而

$$
\begin{aligned}
\det\bigl(K_n^{\mathrm{Gin}}(z_j,z_k)\bigr)_{j,k=1}^n
  &= \det(M^* M) = |\det(M)|^2 \\
  &= \frac{1}{\pi^n \prod_{j=0}^{n-1} j!}
     \prod_{1\le j<k\le n}|z_j-z_k|^2
     \prod_{j=1}^n e^{-|z_j|^2}.
\end{aligned}
$$

对上式在 ${\mathbb{C}}^n$ 上积分，反复调用引理 10.10（从 $m=n$ 降到 $m=1$）得

$$
\int_{{\mathbb{C}}^n}\det\bigl(K_n^{\mathrm{Gin}}(z_j,z_k)\bigr)_{j,k=1}^n\,\mathrm{d}^2 z_1\cdots\mathrm{d}^2 z_n
  = 1\cdot 2\cdots n = n!.
$$

因此归一化常数必为 $Z_n = \pi^n n!\prod_{j=0}^{n-1} j!$，且对称联合概率密度精确写作 $p_n(z_1,\dots,z_n) = \frac{1}{n!}\det(K_n^{\mathrm{Gin}}(z_j,z_k))_{j,k=1}^n$。再次应用引理 10.10 积分消去 $z_{k+1},\dots,z_n$，立得对一切 $1\le k\le n$ 有 $\rho_k(z_1,\dots,z_k) = \det(K_n^{\mathrm{Gin}}(z_i,z_j))_{i,j=1}^k$（对 $k>n$ 显然 $\rho_k\equiv 0$ 且 $\operatorname{rank}(K_n^{\mathrm{Gin}})=n$ 致行列式亦为零），证毕。

### 10.4

(a) 记窗口 $W_L \coloneqq [-L,L]^2$（面积 $4L^2$）。对任意点 $x\in\Phi$，若其 Voronoi 胞腔 $C(x,\Phi)$ 含某点 $y$ 满足 $\|y-x\|_2 > r$，则在以 $x$ 为心、张角为 $\pi/3$ 的 $6$ 个扇形中至少存在一个半径 $r$ 扇形 $S_k(x,r)$ 内不含任何 $\Phi\setminus\{x\}$ 的点（反证：若 $6$ 个扇形各含一点，则任意距 $x$ 超过 $r$ 的点 $y$ 必落在某扇形所张的无穷角域内，其到该扇形内点的距离严格小于 $\|y-x\|_2$，与 $y\in C(x,\Phi)$ 矛盾）。对每个扇形面积 $\frac{\pi}{6}r^2$ 应用 Slivnyak–Mecke 与并界，得典型胞腔外接半径 $R(C_0)$ 具高斯型尾界：

$$
{\mathbb{P}}_\Phi^0\bigl(R(C_0) > r\bigr)
  \le 6\exp\!\left(-\frac{\lambda\pi}{6}r^2\right).
$$

由此，所有与边界 $\partial W_L$ 相交的胞腔集合 $\mathcal{F}_{\partial}(L)$ 满足期望上界（令 $d(x)\coloneqq \operatorname{dist}(x,\partial W_L)$）：

$$
\begin{aligned}
\mathbb{E}\bigl[|\mathcal{F}_{\partial}(L)|\bigr]
  &\le \lambda \int_{{\mathbb{R}}^2}{\mathbb{P}}_\Phi^0\bigl(R(C_0) \ge d(x)\bigr)\,\mathrm{d} x \\
  &\le 6\lambda \int_{{\mathbb{R}}^2} e^{-\frac{\lambda\pi}{6}d(x)^2}\,\mathrm{d} x
   = O(L),
\end{aligned}
$$

因距周长为 $8L$ 的边界 $\partial W_L$ 距离为 $s$ 的带状区域面积密度为 $O(L+s)$，乘以 $e^{-c s^2}$ 积分后精确为 $O(L)$。类似地，每个胞腔的顶点数 $N(x)$ 满足 $\mathbb{E}^0[N_0^2]<\infty$（由三点 Mecke 亦可证），故跨越 $\partial W_L$ 的边与顶点数期望亦受控于 $O(L)$。

(b) 构造包含全部与 $W_L$ 相交之胞腔及其全部顶点和边的有限连通平面图 $G_L = (V_L, E_L, F_L)$（含无界外表面计入 $F_L$）。由平面 Euler 公式，$V_L - E_L + F_L = 2$。记严格落入 $W_L$ 内部的顶点数、边中点数与核点数分别为 $\widetilde{V}_L, \widetilde{E}_L, \widetilde{F}_L$，则由 (a) 可知 $|\mathbb{E}[V_L]-\mathbb{E}[\widetilde{V}_L]|$、$|\mathbb{E}[E_L]-\mathbb{E}[\widetilde{E}_L]|$ 与 $|\mathbb{E}[F_L]-\mathbb{E}[\widetilde{F}_L]|$ 均为 $O(L)$。由平稳性，$\mathbb{E}[\widetilde{V}_L]=4L^2\lambda_V$、$\mathbb{E}[\widetilde{E}_L]=4L^2\lambda_E$、$\mathbb{E}[\widetilde{F}_L]=4L^2\lambda$。对 $\mathbb{E}[V_L-E_L+F_L]=2$ 两侧同除 $4L^2$ 并令 $L\to\infty$：

$$
\lambda_V - \lambda_E + \lambda
  = \lim_{L\to\infty}\frac{2 + O(L)}{4L^2}
  = 0.
$$

又因几乎必然每个 Voronoi 顶点度数为 $3$、每条边关联 $2$ 个顶点，对 $W_L$ 内部顶点-边关联双重计数（边界误差仍为 $O(L)$）得 $3\lambda_V = 2\lambda_E$。联立两式解得 $\lambda_V = 2\lambda$ 与 $\lambda_E = 3\lambda$。最后，在 Palm 测度定义下对 $W_L$ 内胞腔-边关联双重计数（每条内部边恰被 $2$ 个胞腔共享）：

$$
\lambda\,\mathbb{E}[N_0]
  = \lim_{L\to\infty}\frac{1}{4L^2}\mathbb{E}\!\left[\sum_{x\in\Phi\cap W_L} N(x)\right]
  = 2\lambda_E = 6\lambda,
$$

即证 $\mathbb{E}[N_0]=6$。

### 10.5

(a) **孤立点数 $I_n\xrightarrow{d}\mathrm{Poisson}(e^{-c})$**：记 $A_i \coloneqq \{\forall j\neq i,\, d_{{\mathbb{T}}^2}(X_i,X_j)>r_n\}$，则 $I_n = \sum_{i=1}^n\mathbf{1}_{A_i}$。对任意固定正整数 $k\ge 1$，其 $k$-阶阶乘矩为

$$
\mathbb{E}[(I_n)_k]
  = (n)_k \int_{({\mathbb{T}}^2)^k}
    \Bigl(1 - \operatorname{Area}\!\Bigl(\bigcup_{j=1}^k B(x_j,r_n)\Bigr)\Bigr)^{n-k}
    \mathbf{1}_{\{\min_{a\neq b} d(x_a,x_b)>r_n\}}\,\mathrm{d} x.
$$

将积分域按点间 $2r_n$-邻近图（距离 $\le 2r_n$ 连边）的连通分量结构拆分：

1. **全分离情形**（$\min_{a\neq b} d(x_a,x_b) > 2r_n$）：$k$ 个圆盘两两不交，并集面积恰为 $k\pi r_n^2$，且该区域在 $({\mathbb{T}}^2)^k$ 中的体积为 $1 - O(k^2 r_n^2) = 1 - o(1)$。其贡献为

$$
(n)_k\bigl(1-o(1)\bigr)\left(1 - \frac{k(\ln n+c)}{n}\right)^{n-k}
    \xrightarrow{n\to\infty} e^{-kc}.
$$
2. **含重叠圆盘情形**：设 $2r_n$-邻近图有 $s_1$ 个单点团簇和 $s_2\ge 1$ 个非单点团簇（大小分别为 $m_1,\dots,m_{s_2}\ge 2$，满足 $s_1+\sum m_\ell=k$）。不同团簇间圆盘不交；对任意非单点团簇，任取其中两点（间距 $>r_n$），其两圆盘交集面积至多为间距恰为 $r_n$ 时的透镜面积 $(\frac{2}{3}-\frac{\sqrt{3}}{2\pi})\pi r_n^2$，故该团簇圆盘并集面积至少为 $(1+\delta)\pi r_n^2$，其中 $\delta \coloneqq \frac{1}{3}+\frac{\sqrt{3}}{2\pi} > 0.608$。于是总并集面积 $\ge (s_1+s_2+\delta s_2)\pi r_n^2$。同时，每个大小 $m_\ell$ 的团簇除首点外其余 $m_\ell-1$ 点须逐次落入半径 $2r_n$ 邻域内，故该类构型体积至多为 $O\bigl((r_n^2)^{k-s_1-s_2}\bigr)$。总贡献受控于

$$
O\!\left(n^k\cdot \left(\frac{\ln n}{n}\right)^{k-s_1-s_2}
      \cdot n^{-(s_1+s_2+\delta s_2)}\right)
    = O\bigl(n^{-\delta s_2}(\ln n)^k\bigr) \to 0.
$$

从而对一切 $k\ge 1$ 有 $\mathbb{E}[(I_n)_k]\to e^{-kc}$，即 $\mathrm{Poisson}(e^{-c})$ 的全部阶乘矩，故 $I_n\xrightarrow{d}\mathrm{Poisson}(e^{-c})$。

(b) **控制非孤立分量的个数**：令 $K_0\coloneqq 40$，分直径两区讨论。

1. **小直径分量**（$|C|\ge 2$ 且 $d\coloneqq\operatorname{diam}(C)\le K_0 r_n$）：取实现直径的两点 $x_a,x_b\in C$（$d(x_a,x_b)=d$），建立局域直角坐标使 $x_a=(0,0)$、$x_b=(d,0)$。所有 $x\in C$ 必满足 $x\in B(x_a,d)\cap B(x_b,d)\subset [0,d]\times{\mathbb{R}}$（否则距另一端点超 $d$），且所有 $x'\in\mathcal{X}_n\setminus C$ 落在 $B(x_a,r_n)\cup B(x_b,r_n)$ 之外。

- 若 $0<d\le r_n/2$：禁区 $E(x_a,x_b) \coloneqq (B(x_a,r_n)\cup B(x_b,r_n))\setminus(B(x_a,d)\cap B(x_b,d))$ 不含其余 $n-2$ 个点。利用 $\frac{\mathrm{d}}{\mathrm{d} u}\operatorname{Area}(B(0,r_n)\cup B(ue_1,r_n)) = 2\sqrt{r_n^2-u^2/4}\ge 1.93 r_n$（$u\le r_n/2$）与 $\operatorname{Area}(B(x_a,d)\cap B(x_b,d))\le 1.23 d^2\le 0.62 dr_n$，得 $\operatorname{Area}(E(x_a,x_b))\ge \pi r_n^2 + 1.3 dr_n$。对 $\binom{n}{2}$ 对点取并界并作极坐标积分：

$$
\binom{n}{2}\int_0^{r_n/2} 2\pi d\, e^{-(n-2)(\pi r_n^2+1.3dr_n)}\,\mathrm{d} d
      = O\!\left(\frac{n}{(n r_n)^2}\right)
      = O\!\left(\frac{1}{\ln n}\right) \to 0.
$$
- 若 $r_n/2 < d \le K_0 r_n$：取 $C$ 中纵坐标最大点 $x_t=(x_{t,1},y_{\max})$（可能与 $x_a$ 或 $x_b$ 重合）。左半盘 $H_a^-=\{y\in B(x_a,r_n):y_1<0\}$、右半盘 $H_b^+=\{y\in B(x_b,r_n):y_1>d\}$ 以及竖带内上半盘 $H_t^+\cap\{0\le y_1\le d\}$（$H_t^+=\{y\in B(x_t,r_n):y_2>y_{\max}\}$）三者两两不交且均不含任何其他点。因 $x_{t,1}\in[0,d]$，区间 $[0,x_{t,1}]$ 与 $[x_{t,1},d]$ 至少其一长度 $\ge d/2 \ge r_n/4$，故 $H_t^+\cap\{0\le y_1\le d\}$ 面积至少为 $\frac{r_n}{4}\cdot\frac{\sqrt{15}}{4}r_n = \eta\pi r_n^2$（$\eta\coloneqq \frac{\sqrt{15}}{16\pi}>0.077$），三者总空洞面积 $\ge (1+\eta)\pi r_n^2$。对 $2$-元组（$x_t\in\{x_a,x_b\}$）与 $3$-元组（$x_t\notin\{x_a,x_b\}$）取并界：

$$
O\!\left(n^2 r_n^2 e^{-(1+\eta)\ln n} + n^3 r_n^4 e^{-(1+\eta)\ln n}\right)
      = O\bigl(n^{-\eta}(\ln n)^2\bigr) \to 0.
$$
2. **大直径分量的唯一性**。设 $C_1,C_2$ 是两个直径均超过 $40r_n$ 的不同分量。将环面等分为 $M_n\times M_n$ 个方格，$M_n=\lceil 7/r_n\rceil$，边长 $a_n=1/M_n$。取与 $\bigcup_{x\in C_1} B^\circ(x,3r_n/5)$ 相交的所有闭格之并 $U$。与 $U$ 共边的外格中每一点距 $C_1$ 不超过 $3r_n/5+\sqrt5 a_n<r_n$，故这些外格全空。用最短线段连接各分量的相邻顶点。$C_1$ 的折线图位于 $U$ 内部，而 $C_2$ 的每条边距 $C_1$ 至少 $\sqrt3 r_n/2$（边长至多 $r_n$，两端距 $C_1$ 均大于 $r_n$），故整条边都在 $U$ 外，因为 $3r_n/5+\sqrt2 a_n<\sqrt3 r_n/2$。

  沿 $U$ 的边界追踪闭曲线，在格点处略作圆滑以分开相触的边界，保持两幅折线图分居内外。每条曲线沿途的外格构成 $8$-连通空格集。若有不可缩曲线，沿途至少经过 $M_n$ 个格。否则各曲线均围成圆盘，最外层圆盘之外连通，故至少一个圆盘包含一幅折线图。将此圆盘提升到平面，边界直径至少为所含折线图的直径，超过 $40r_n$。由于圆滑幅度可任意小，沿途外格数 $L$ 必满足 $\sqrt2 a_n L\ge 40r_n$（若格子在提升后重复投影，则已有 $L\ge M_n$）。两种情形在 $n$ 充分大时均有 $L\ge190$。由生成树深度优先遍历计数，大小为 $L$ 的 $8$-连通格集至多有 $M_n^2 64^L$ 个，每集全空的概率至多为 $e^{-Ln a_n^2}$，其中 $n a_n^2=(\ln n+c)/(49\pi)+o(1)$。故大直径分量不唯一的概率至多为

$$
\sum_{L\ge 190} M_n^2\bigl(64 e^{-n a_n^2}\bigr)^L
    = O\!\left(n^{1 - 190/(49\pi)}\right) \to 0
$$

  （因 $190/(49\pi)>1.23>1$）。

综上，事件 $\{G(\mathcal{X}_n,r_n)\text{ 不连通且 }I_n=0\}$ 的概率趋于 $0$，因此 ${\mathbb{P}}(G(\mathcal{X}_n,r_n)\text{ 连通}) = {\mathbb{P}}(I_n=0) + o(1) \to \exp(-e^{-c})$。

### 10.6

对按 $1/\sqrt{n}$ 缩放的 $n\times n$ 复 Ginibre 矩阵（$n=100$），截断 Bargmann–Fock 核给出归一化一点密度 $\frac{1}{n}\widetilde{\rho}_n(w) = \frac{1}{\pi}e^{-n|w|^2}\sum_{j=0}^{n-1}\frac{(n|w|^2)^j}{j!}$。内部 $|w|<1$ 趋于圆盘定律常数 $1/\pi\approx 0.3183$，边界 $|w|\approx 1$ 处按 $\frac{1}{2\pi}\operatorname{erfc}(\sqrt{2n}(r-1))$ 过渡，而微观间距 $s=\sqrt{n}|w_i-w_j|$ 在体域的极限对相关函数为 $g(s)=1-e^{-s^2}$。自包含验证程序如下：

```python
import numpy as np
from scipy.special import erfc

rng = np.random.default_rng(106)

# 1. 采样 60 个 $100\times 100$ 缩放复 Ginibre 矩阵特征值
n, trials = 100, 60
all_w = np.empty((trials, n), dtype=np.complex128)
for t in range(trials):
    A = rng.normal(size=(n, n))
    B = rng.normal(size=(n, n))
    all_w[t] = np.linalg.eigvals((A + 1j * B) / np.sqrt(2.0 * n))

r_all = np.abs(all_w.ravel())
frac_in = float(np.mean(r_all <= 1.0))

# 2. 在 $100\times 100$ 网格上评估截断核一点密度并验证归一化
gn = 100
lin = np.linspace(-1.25, 1.25, gn)
dx = lin[1] - lin[0]
X, Y = np.meshgrid(lin, lin, indexing='ij')
u = n * (X ** 2 + Y ** 2)
term = np.exp(-u)
acc = term.copy()
for j in range(1, n):
    term = term * (u / j)
    acc += term
rho_grid = acc / np.pi
grid_mass = float(np.sum(rho_grid) * (dx ** 2))
assert abs(grid_mass - 1.0) < 1e-3

# 3. 核对圆盘体域均匀密度与边界 erfc 剖面
edges = np.array([0.0, 0.4, 0.7, 0.85, 0.92,
                  0.96, 1.00, 1.04, 1.08, 1.15, 1.25])
cnt, _ = np.histogram(r_all, bins=edges)
s_area = np.pi * (edges[1:] ** 2 - edges[:-1] ** 2)
emp_d = cnt / (trials * n * s_area)
rmid = 0.5 * (edges[:-1] + edges[1:])
erfc_d = 0.5 / np.pi * erfc(np.sqrt(2.0 * n) * (rmid - 1.0))
bulk_err = float(np.max(np.abs(emp_d[:3] - 1.0 / np.pi)))
edge_err = float(np.max(np.abs(emp_d[4:9] - erfc_d[4:9])))
assert bulk_err < 0.03 and edge_err < 0.04
assert 0.90 < frac_in < 0.98

# 4. 检验体域微观对相关函数 $g(s)=1-e^{-s^2}$ 的短程排斥
s_ed = np.linspace(0.0, 2.5, 11)
s_acc = np.zeros(len(s_ed) - 1)
n_core = 0
for t in range(trials):
    z = np.sqrt(n) * all_w[t]
    core = z[np.abs(z) <= 0.65 * np.sqrt(n)]
    n_core += len(core)
    dm = np.abs(core[:, None] - z[None, :])
    h, _ = np.histogram(dm[dm > 0.0], bins=s_ed)
    s_acc += h
ring = np.pi * (s_ed[1:] ** 2 - s_ed[:-1] ** 2)
g_emp = s_acc / (n_core * (1.0 / np.pi) * ring)
s_mid = 0.5 * (s_ed[:-1] + s_ed[1:])
g_th = 1.0 - np.exp(-(s_mid ** 2))
g_err = float(np.max(np.abs(g_emp - g_th)))
assert g_emp[0] < 0.15 and g_err < 0.08

print(f"Ginibre n={n} ({gn}x{gn} grid): "
      f"in_disk={frac_in:.3f} mass={grid_mass:.4f}")
print(f"bulk_err={bulk_err:.4f} edge_err={edge_err:.4f} "
      f"g_err={g_err:.4f}")
print("Edge radial profile (r: emp vs erfc):")
for rv, ev, fv in zip(rmid[3:9], emp_d[3:9], erfc_d[3:9]):
    bar = "*" * int(round(ev * 40))
    print(f"  r={rv:.2f}: emp={ev:.3f} erfc={fv:.3f} |{bar}")
print("Microscopic pair correlation g(s):")
for sv, gv, tv in zip(s_mid[:6], g_emp[:6], g_th[:6]):
    print(f"  s={sv:.2f}: emp={gv:.3f} th={tv:.3f}")
```

**实际运行输出与解读**：

```text
Ginibre n=100 (100x100 grid): in_disk=0.962 mass=1.0000
bulk_err=0.0025 edge_err=0.0137 g_err=0.0479
Edge radial profile (r: emp vs erfc):
  r=0.89: emp=0.316 erfc=0.315 |*************
  r=0.94: emp=0.285 erfc=0.282 |***********
  r=0.98: emp=0.195 erfc=0.209 |********
  r=1.02: emp=0.107 erfc=0.110 |****
  r=1.06: emp=0.033 erfc=0.037 |*
  r=1.11: emp=0.005 erfc=0.003 |
Microscopic pair correlation g(s):
  s=0.12: emp=0.063 th=0.016
  s=0.38: emp=0.144 th=0.131
  s=0.62: emp=0.355 th=0.323
  s=0.88: emp=0.505 th=0.535
  s=1.12: emp=0.748 th=0.718
  s=1.38: emp=0.835 th=0.849
```

实验完整印证了定理 10.11(2)：(1) $100\times 100$ 网格上精确截断核积分质量为 $1.0000$，体域经验密度与圆盘定律 $1/\pi\approx 0.3183$ 的最大误差仅 $0.0025$，且 $96.2\%$ 的特征值落于单位圆盘内；(2) 在边界 $|w|=1$ 附近宽 $O(n^{-1/2})=0.1$ 的过渡带内，经验径向密度由 $0.316$ 光滑跌落至 $0.005$，与 $\frac{1}{2\pi}\operatorname{erfc}(\sqrt{2n}(r-1))$ 的最大误差仅为 $0.0137$；(3) 微观对相关函数在 $s=0.12$ 处骤降至 $0.063$，随后沿 $1-e^{-s^2}$ 单调爬升至 $1$（全段最大误差 $0.0479$），直观呈现复平面特征值间的费米排斥与边缘刚性。

## 第 11 章\quad随机矩阵进阶：BBP 相变、Tracy–Widom 律与自由概率接口

### 11.1

(1) **$\mathrm{GOE}_2$（$\beta = 1$）**：按定义 11.1，写 $M = \begin{pmatrix} a & b \\ b & c \end{pmatrix}$，其中 $a, c\sim\mathcal{N}(0, 2)$、$b\sim\mathcal{N}(0, 1)$ 相互独立。两特征值为 $\lambda_{1,2} = \frac{a+c}{2} \mp \frac{1}{2}\sqrt{(a-c)^2 + 4b^2}$，故间距

$$
\Delta = \lambda_2 - \lambda_1 = \sqrt{(a - c)^2 + 4 b^2} = 2\sqrt{Z_1^2 + Z_2^2},
$$

其中 $Z_1 \coloneqq (a - c)/2$ 与 $Z_2 \coloneqq b$ 独立同分布于 $\mathcal{N}(0, 1)$。半径 $R_2 \coloneqq \sqrt{Z_1^2 + Z_2^2}$ 在极坐标下服从 Rayleigh 分布，密度为 $f_{R_2}(r) = r e^{-r^2/2}$（$r\ge 0$），其均值为 $\mathbb{E}[R_2] = \int_0^\infty r^2 e^{-r^2/2}\,\mathrm{d} r = \sqrt{\pi/2}$，故 $\mathbb{E}[\Delta] = 2\sqrt{\pi/2} = \sqrt{2\pi}$。令 $s \coloneqq \Delta/\sqrt{2\pi} = \sqrt{2/\pi}\,R_2$，即 $R_2 = \sqrt{\pi/2}\,s$、$\mathrm{d} r = \sqrt{\pi/2}\,\mathrm{d} s$，作变量代换立得

$$
p_1(s) = f_{R_2}\!\left(\sqrt{\frac{\pi}{2}}\,s\right)\sqrt{\frac{\pi}{2}} = \frac{\pi}{2}\,s\,\exp\!\left(-\frac{\pi}{4} s^2\right) \qquad (s \ge 0).
$$

直接积分验证归一化与单位均值：$\int_0^\infty p_1(s)\,\mathrm{d} s = \bigl[-e^{-\pi s^2/4}\bigr]_0^\infty = 1$；利用高斯积分 $\int_0^\infty s^2 e^{-\alpha s^2}\,\mathrm{d} s = \frac{\sqrt{\pi}}{4\alpha^{3/2}}$（取 $\alpha = \pi/4$）得 $\int_0^\infty s\,p_1(s)\,\mathrm{d} s = \frac{\pi}{2}\cdot\frac{\sqrt{\pi}}{4(\pi/4)^{3/2}} = 1$。

(2) **$\mathrm{GUE}_2$（$\beta = 2$）**：写 $M = \begin{pmatrix} a & b+\mathrm{i}c \\ b-\mathrm{i}c & d \end{pmatrix}$，其中 $a, d\sim\mathcal{N}(0, 1)$、$b, c\sim\mathcal{N}(0, 1/2)$ 相互独立。特征值间距为

$$
\Delta = \sqrt{(a - d)^2 + 4b^2 + 4c^2} = \sqrt{2}\,R_3, \qquad R_3 \coloneqq \sqrt{Z_1^2 + Z_2^2 + Z_3^2},
$$

其中 $Z_1 = (a-d)/\sqrt{2}$、$Z_2 = \sqrt{2}b$、$Z_3 = \sqrt{2}c$ 独立同分布于 $\mathcal{N}(0, 1)$。在三维球坐标下，$R_3$ 的密度为 $f_{R_3}(r) = \frac{4\pi r^2}{(2\pi)^{3/2}} e^{-r^2/2} = \sqrt{\frac{2}{\pi}}\,r^2 e^{-r^2/2}$（$r\ge 0$），均值为 $\mathbb{E}[R_3] = \sqrt{\frac{2}{\pi}}\int_0^\infty r^3 e^{-r^2/2}\,\mathrm{d} r = 2\sqrt{\frac{2}{\pi}}$，故 $\mathbb{E}[\Delta] = \sqrt{2}\cdot 2\sqrt{2/\pi} = 4/\sqrt{\pi}$。令 $s \coloneqq \Delta / (4/\sqrt{\pi})$，则 $R_3 = \frac{2\sqrt{2}}{\sqrt{\pi}}\,s$ 且 $R_3^2/2 = \frac{4}{\pi} s^2$，代入变换公式立得

$$
p_2(s) = \sqrt{\frac{2}{\pi}}\left(\frac{8}{\pi} s^2\right) e^{-4s^2/\pi}\cdot\frac{2\sqrt{2}}{\sqrt{\pi}} = \frac{32}{\pi^2}\,s^2\,\exp\!\left(-\frac{4}{\pi} s^2\right) \qquad (s \ge 0).
$$

验证积分：取 $\alpha = 4/\pi$，有 $\int_0^\infty s^2 e^{-\alpha s^2}\,\mathrm{d} s = \frac{\sqrt{\pi}}{4\alpha^{3/2}} = \frac{\pi^2}{32}$ 与 $\int_0^\infty s^3 e^{-\alpha s^2}\,\mathrm{d} s = \frac{1}{2\alpha^2} = \frac{\pi^2}{32}$，故 $\int_0^\infty p_2(s)\,\mathrm{d} s = 1$ 且 $\int_0^\infty s\,p_2(s)\,\mathrm{d} s = 1$。

### 11.2

(1) 构造指数生成函数：对光滑函数 $t\mapsto e^{-(x-t)^2/2}$ 在 $t=0$ 处作 Taylor 展开并利用 $\frac{\partial^k}{\partial t^k}\big|_{t=0} e^{-(x-t)^2/2} = (-1)^k \frac{\mathrm{d}^k}{\mathrm{d} x^k} e^{-x^2/2} = e^{-x^2/2}\mathrm{He}_k(x)$，消去 $e^{-x^2/2}$ 得

$$
F(x, t) \coloneqq \exp\!\left(x t - \frac{t^2}{2}\right) = \sum_{k=0}^\infty \mathrm{He}_k(x)\,\frac{t^k}{k!}.
$$

对 $F(x, t)$ 关于 $x$ 求偏导得 $\partial_x F = t F$，即

$$
\sum_{k=1}^\infty \mathrm{He}_k'(x)\,\frac{t^k}{k!}
  = \sum_{m=0}^\infty \mathrm{He}_m(x)\,\frac{t^{m+1}}{m!}
  = \sum_{k=1}^\infty k\,\mathrm{He}_{k-1}(x)\,\frac{t^k}{k!},
$$

比较 $t^k$ 系数立得 $\mathrm{He}_k'(x) = k\,\mathrm{He}_{k-1}(x)$。再对 $F(x, t)$ 关于 $t$ 求偏导得 $\partial_t F = (x - t)F$，即

$$
\sum_{k=0}^\infty \mathrm{He}_{k+1}(x)\,\frac{t^k}{k!}
  = \sum_{k=0}^\infty x\,\mathrm{He}_k(x)\,\frac{t^k}{k!}
    - \sum_{k=1}^\infty k\,\mathrm{He}_{k-1}(x)\,\frac{t^k}{k!},
$$

比较 $t^k$ 系数即证三项递推 $x\,\mathrm{He}_k(x) = \mathrm{He}_{k+1}(x) + k\,\mathrm{He}_{k-1}(x)$（$k\ge 1$，约定 $\mathrm{He}_{-1} \equiv 0$ 时对 $k=0$ 亦成立）。

(2) 将三项递推两端同乘 $(2\pi)^{-1/4}(k!)^{-1/2} e^{-x^2/4}$ 并代入 (11.2)，即得

$$
x\,\psi_k(x) = \sqrt{k + 1}\,\psi_{k+1}(x) + \sqrt{k}\,\psi_{k-1}(x)
  \qquad (k \ge 0,\; \psi_{-1} \equiv 0).
$$

对任意 $x\neq y$，定义辅助序列 $a_k \coloneqq \sqrt{k}\bigl(\psi_k(x)\psi_{k-1}(y) - \psi_{k-1}(x)\psi_k(y)\bigr)$（$a_0 = 0$）。由上述递推直接展开差分：

$$
\begin{aligned}
(x - y)\,\psi_k(x)\psi_k(y)
  &= \bigl(\sqrt{k+1}\,\psi_{k+1}(x) + \sqrt{k}\,\psi_{k-1}(x)\bigr)\psi_k(y) \\
  &\quad - \psi_k(x)\bigl(\sqrt{k+1}\,\psi_{k+1}(y) + \sqrt{k}\,\psi_{k-1}(y)\bigr) \\
  &= a_{k+1} - a_k.
\end{aligned}
$$

对 $k = 0, 1, \dots, n-1$ 伸缩求和，得 $(x - y)K_n(x, y) = a_n - a_0 = \sqrt{n}\bigl(\psi_n(x)\psi_{n-1}(y) - \psi_{n-1}(x)\psi_n(y)\bigr)$，两端除以 $x - y$ 即证 (11.4)。最后固定 $x$ 令 $y\to x$：

$$
\frac{\psi_n(x)\psi_{n-1}(y) - \psi_{n-1}(x)\psi_n(y)}{x - y}
  = \frac{\psi_n(x)-\psi_n(y)}{x - y}\psi_{n-1}(y)
    - \frac{\psi_{n-1}(x)-\psi_{n-1}(y)}{x - y}\psi_n(y),
$$

取极限立得对角公式 $K_n(x, x) = \sqrt{n}\bigl(\psi_n'(x)\psi_{n-1}(x) - \psi_{n-1}'(x)\psi_n(x)\bigr)$。

### 11.3

(1) 记无尖峰阵 $H_0 \coloneqq W_n/\sqrt{n}$ 及其预解阵 $G_0(z) \coloneqq (H_0 - z I_n)^{-1}$。对任意落在 $H_0$ 谱外的实数 $\lambda$，应用矩阵行列式引理 $\det(A + u w^T) = \det(A)(1 + w^T A^{-1} u)$ 得

$$
\det(M_n - \lambda I_n) = \det(H_0 - \lambda I_n + \theta v v^T) = \det(H_0 - \lambda I_n)\bigl(1 + \theta\,v^T G_0(\lambda) v\bigr).
$$

因此 $M_n$ 位于 $H_0$ 最大特征值之上的离群特征值精确满足 $1 + \theta\,v^T G_0(\lambda) v = 0$。由各向同性局部律，在 $(2,\infty)$ 的紧子区间上 $v^T G_0(\lambda) v$ 几乎必然一致收敛至半圆律 Stieltjes 变换 $m_{\mathrm{sc}}(\lambda) = \int_{-2}^2 \frac{\rho_{\mathrm{sc}}(x)}{x - \lambda}\,\mathrm{d} x = \frac{-\lambda + \sqrt{\lambda^2 - 4}}{2}$（$\lambda > 2$）。在 $(2, \infty)$ 上，因 $m_{\mathrm{sc}}'(\lambda) = \int_{-2}^2 \frac{\rho_{\mathrm{sc}}(x)}{(x-\lambda)^2}\,\mathrm{d} x > 0$，函数 $m_{\mathrm{sc}}$ 从右端点值 $m_{\mathrm{sc}}(2^+) = -1$ 严格单调递增至 $\lim_{\lambda\to+\infty} m_{\mathrm{sc}}(\lambda) = 0$。故极限方程 $1 + \theta m_{\mathrm{sc}}(\lambda) = 0$（即 $m_{\mathrm{sc}}(\lambda) = -1/\theta$）在 $(2, \infty)$ 上存在唯一实解当且仅当 $-1 < -1/\theta < 0$，即 $\theta > 1$。将 $m_{\mathrm{sc}}(\lambda) = -1/\theta$ 代入半圆律自洽二次方程 $m_{\mathrm{sc}}(\lambda)^2 + \lambda m_{\mathrm{sc}}(\lambda) + 1 = 0$，得 $\theta^{-2} - \lambda\theta^{-1} + 1 = 0$，即 $\lambda_0 \coloneqq \theta + \frac{1}{\theta}$，由极限方程在 $\lambda_0$ 两侧变号和一致收敛，充分大时该点任意小邻域内都有根。由秩一交错性，这正是唯一高于 $\lambda_{\max}(H_0)$ 的特征值，从而 $\lambda_1(M_n) \xrightarrow{\text{a.s.}} \theta + 1/\theta$。

(2) 对 $(M_n - z I_n)^{-1} = (H_0 - z I_n + \theta v v^T)^{-1}$ 应用 Sherman–Morrison 秩一求逆公式并两端夹以 $v^T(\cdot)v$：

$$
v^T (M_n - z I_n)^{-1} v = v^T G_0(z) v - \frac{\theta\bigl(v^T G_0(z) v\bigr)^2}{1 + \theta\,v^T G_0(z) v} = \frac{v^T G_0(z) v}{1 + \theta\,v^T G_0(z) v}.
$$

记 $M_n$ 的谱分解为 $\sum_{k=1}^n \lambda_k \hat{v}_k \hat{v}_k^T$，则左端等于 $\sum_{k=1}^n \frac{\langle \hat{v}_k, v\rangle^2}{\lambda_k - z}$。在复平面上取以 $\lambda_0 = \theta + 1/\theta > 2$ 为心、充分小半径（与 $[-2, 2]$ 严格分离）的正向闭圆周 $\Gamma$。对充分大的 $n$，圆周 $\Gamma$ 内恰含孤立单特征值 $\lambda_1(M_n)$，由 Cauchy 留数定理：

$$
\langle \hat{v}_1, v\rangle^2 = -\frac{1}{2\pi\mathrm{i}}\oint_\Gamma v^T (M_n - z I_n)^{-1} v\,\mathrm{d} z = -\frac{1}{2\pi\mathrm{i}}\oint_\Gamma \frac{v^T G_0(z) v}{1 + \theta\,v^T G_0(z) v}\,\mathrm{d} z.
$$

在 $\Gamma$ 上 $v^T G_0(z) v \xrightarrow{\text{a.s.}} m_{\mathrm{sc}}(z)$ 一致成立，且极限分母 $1 + \theta m_{\mathrm{sc}}(z)$ 在 $\Gamma$ 内仅有简单零点 $z = \lambda_0$。取 $n\to\infty$ 并计算留数得 $\langle \hat{v}_1, v\rangle^2 \xrightarrow{\text{a.s.}} -\frac{m_{\mathrm{sc}}(\lambda_0)}{\theta\,m_{\mathrm{sc}}'(\lambda_0)}$。对 $m_{\mathrm{sc}}(z)^2 + z m_{\mathrm{sc}}(z) + 1 = 0$ 关于 $z$ 隐函数求导得 $(2 m_{\mathrm{sc}} + z) m_{\mathrm{sc}}' + m_{\mathrm{sc}} = 0$，代入 $z = \theta + \theta^{-1}$ 与 $m_{\mathrm{sc}}(\lambda_0) = -\theta^{-1}$ 算得 $m_{\mathrm{sc}}'(\lambda_0) = \frac{\theta^{-1}}{-2\theta^{-1} + \theta + \theta^{-1}} = \frac{1}{\theta^2 - 1}$。代回留数式立得 $\langle \hat{v}_1, v\rangle^2 \xrightarrow{\text{a.s.}} \frac{\theta^{-1}}{\theta/(\theta^2 - 1)} = 1 - \frac{1}{\theta^2}$。

### 11.4

(1) 测度 $\mu_{1/2} = \frac{1}{2}(\delta_0 + \delta_1)$ 的 Cauchy 变换为 $G_{\mu_{1/2}}(z) = \frac{1}{2}(\frac{1}{z} + \frac{1}{z - 1}) = \frac{2z - 1}{2z(z - 1)}$。令 $w = G_{\mu_{1/2}}(z)$，整理为关于 $z$ 的二次方程 $2w z^2 - 2(w + 1)z + 1 = 0$，求根得 $z = \frac{w + 1 \pm \sqrt{1 + w^2}}{2w}$。因为 $z\to\infty$ 时 $w = G_{\mu_{1/2}}(z) \sim z^{-1}$，故复合逆须满足 $G_{\mu_{1/2}}^{\langle -1\rangle}(w) \sim w^{-1}$（$w\to 0$），这唯一选取正号分支 $G_{\mu_{1/2}}^{\langle -1\rangle}(w) = \frac{w + 1 + \sqrt{1 + w^2}}{2w}$（其中 $w=0$ 处 $\sqrt{1+w^2} = 1$）。因此自由 $R$-变换为

$$
R_{\mu_{1/2}}(w) = G_{\mu_{1/2}}^{\langle -1\rangle}(w) - \frac{1}{w} = \frac{w - 1 + \sqrt{1 + w^2}}{2w}.
$$

(2) 记 $\nu \coloneqq \mu_{1/2}\boxplus\mu_{1/2}$。由自由加性卷积对 $R$-变换的线性化性质得 $R_\nu(w) = 2 R_{\mu_{1/2}}(w) = \frac{w - 1 + \sqrt{1 + w^2}}{w}$，从而 $G_\nu^{\langle -1\rangle}(w) = R_\nu(w) + \frac{1}{w} = 1 + \frac{\sqrt{1 + w^2}}{w}$。设 $z = G_\nu^{\langle -1\rangle}(w)$，移项平方得

$$
(z - 1)^2 w^2 = 1 + w^2 \implies \bigl((z - 1)^2 - 1\bigr) w^2 = z(z - 2) w^2 = 1.
$$

结合 $G_\nu(z)\sim z^{-1}$（$z\to+\infty$）且 $G_\nu:{\mathbb{C}}^+\to{\mathbb{C}}^-$，在上半平面 ${\mathbb{C}}^+$ 上唯一选取全纯分支 $G_\nu(z) = \frac{1}{\sqrt{z}\sqrt{z - 2}}$，其中 $\sqrt{z}$ 与 $\sqrt{z-2}$ 在 ${\mathbb{C}}^+$ 上均取幅角位于 $(0, \pi/2)$ 的主支。现作 Stieltjes 反演，令 $z = x + \mathrm{i}\eta$（$\eta\downarrow 0$）：

- 当 $x > 2$ 或 $x < 0$ 时，$\sqrt{z}\sqrt{z-2}$ 趋于非零实数（分别为 $+\sqrt{x(x-2)}$ 与 $-\sqrt{|x|(2-x)}$），故 $\operatorname{Im} G_\nu(x + \mathrm{i}0^+) = 0$。
- 当 $x \in (0, 2)$ 时，$\arg(x + \mathrm{i}\eta)\to 0$ 而 $\arg(x - 2 + \mathrm{i}\eta)\to\pi$，故 $\sqrt{z}\sqrt{z-2}\to \sqrt{x}\cdot\mathrm{i}\sqrt{2 - x} = \mathrm{i}\sqrt{x(2 - x)}$，从而 $G_\nu(x + \mathrm{i}0^+) = -\mathrm{i}/\sqrt{x(2 - x)}$。
- 在端点 $x_0 \in \{0, 2\}$ 处，$|z - x_0|\,|G_\nu(z)| = O(|z - x_0|^{1/2}) \to 0$，故无点质量原子。

代入 Stieltjes 反演公式 $\rho_\nu(x) = -\frac{1}{\pi}\lim_{\eta\downarrow 0}\operatorname{Im} G_\nu(x + \mathrm{i}\eta)$，立得极限谱密度为 $(0, 2)$ 上的自由反正弦律

$$
\rho_\nu(x) = \frac{1}{\pi\sqrt{x(2 - x)}}\,\mathbf{1}_{(0, 2)}(x),
$$

且总质量 $\frac{1}{\pi}\int_0^2 \frac{\mathrm{d} x}{\sqrt{x(2-x)}} = \frac{1}{\pi}\bigl[\arcsin(x - 1)\bigr]_0^2 = 1$。

### 11.5

(1) 定义积分算子 $A_s : L^2([s,\infty)) \to L^2([0,\infty))$ 为 $(A_s f)(t) \coloneqq \int_s^\infty \mathrm{Ai}(x + t) f(x)\,\mathrm{d} x$。其伴随算子 $A_s^* : L^2([0,\infty)) \to L^2([s,\infty))$ 满足 $(A_s^* g)(x) = \int_0^\infty \mathrm{Ai}(x + t) g(t)\,\mathrm{d} t$。由 Airy 核积分表示 (11.8) 及 Fubini 定理，对任意 $f\in L^2([s,\infty))$ 有

$$
(A_s^* A_s f)(x)
  = \int_s^\infty \left(\int_0^\infty \mathrm{Ai}(x + t)\mathrm{Ai}(y + t)\,\mathrm{d} t\right) f(y)\,\mathrm{d} y
  = (K_s f)(x),
$$

即 $K_s = A_s^* A_s$。由此立即知道 $K_s$ 是正自伴算子（$\langle K_s f, f\rangle = \|A_s f\|^2 \ge 0$），且其迹范数与 Hilbert–Schmidt 范数满足 $\|K_s\|_1 = \operatorname{Tr}(K_s) = \operatorname{Tr}(A_s^* A_s) = \|A_s\|_{\mathrm{HS}}^2$。应用 Tonelli 定理并作换元 $u = x + t$（$u\ge s$，$t\in[0, u-s]$）：

$$
\|A_s\|_{\mathrm{HS}}^2
  = \int_0^\infty \int_s^\infty \mathrm{Ai}(x + t)^2\,\mathrm{d} x\,\mathrm{d} t
  = \int_s^\infty \left(\int_0^{u-s} \mathrm{d} t\right)\mathrm{Ai}(u)^2\,\mathrm{d} u
  = \int_s^\infty (u - s)\,\mathrm{Ai}(u)^2\,\mathrm{d} u.
$$

(2) 令 $s_0 \coloneqq \max(s, 0)$。在紧区间 $[s, s_0]$ 上被积函数连续有界；在 $[s_0, \infty)$ 上代入衰减界 $\mathrm{Ai}(u)^2 \le C^2 (1 + u)^{-1/2}\exp(-\frac{4}{3} u^{3/2})$，立见 $(u - s)\mathrm{Ai}(u)^2$ 呈超指数衰减，故 $\operatorname{Tr}(K_s) < \infty$，即 $K_s$ 为迹类算子。进一步，令 $\Phi(x) \coloneqq \frac{1}{3}\bigl(2x^2\mathrm{Ai}(x)^2 - 2x\mathrm{Ai}'(x)^2 - \mathrm{Ai}(x)\mathrm{Ai}'(x)\bigr)$，利用 $\mathrm{Ai}''(x) = x\mathrm{Ai}(x)$ 求导：

$$
\begin{aligned}
3\Phi'(x)
  &= 4x\mathrm{Ai}^2 + 4x^2\mathrm{Ai}\mathrm{Ai}' - 2(\mathrm{Ai}')^2 - 4x\mathrm{Ai}'(x\mathrm{Ai}) - (\mathrm{Ai}')^2 - x\mathrm{Ai}^2 \\
  &= 3\bigl(x\mathrm{Ai}(x)^2 - \mathrm{Ai}'(x)^2\bigr)
   = -3 K_{\mathrm{Airy}}(x, x).
\end{aligned}
$$

由 $\mathrm{Ai}, \mathrm{Ai}'$ 在 $+\infty$ 处的超指数衰减有 $\lim_{x\to+\infty}\Phi(x) = 0$。结合 $K_{\mathrm{Airy}}(x, x) = \int_0^\infty \mathrm{Ai}(x + t)^2\,\mathrm{d} t$ 沿 $x\in[s,\infty)$ 积分即得精确闭式迹公式

$$
\operatorname{Tr}(K_s) = \int_s^\infty K_{\mathrm{Airy}}(x, x)\,\mathrm{d} x = \Phi(s) = \frac{1}{3}\Bigl(2s^2\mathrm{Ai}(s)^2 - 2s\mathrm{Ai}'(s)^2 - \mathrm{Ai}(s)\mathrm{Ai}'(s)\Bigr).
$$

(3) 考察 $L^2({\mathbb{R}})$ 上的全实轴 Airy 变换 $(\mathcal{A} f)(t) \coloneqq \int_{\mathbb{R}} \mathrm{Ai}(x + t) f(x)\,\mathrm{d} x$。因 Airy 函数的 Fourier 变换 $\widehat{\mathrm{Ai}}(\xi) = e^{\mathrm{i}\xi^3/3}$ 处处具有单位模长 $|\widehat{\mathrm{Ai}}(\xi)| \equiv 1$，由 Plancherel 定理知 $\mathcal{A}$ 是 $L^2({\mathbb{R}})$ 上的酉算子。对任意 $f\in L^2([s,\infty))$，将其在 $(-\infty, s)$ 上零延拓记为 $\tilde{f}\in L^2({\mathbb{R}})$，则 $A_s f = \mathbf{1}_{[0,\infty)}\mathcal{A}\tilde{f}$，从而

$$
\langle K_s f, f\rangle = \int_0^\infty |(\mathcal{A}\tilde{f})(t)|^2\,\mathrm{d} t \le \int_{\mathbb{R}} |(\mathcal{A}\tilde{f})(t)|^2\,\mathrm{d} t = \|\tilde{f}\|_{L^2({\mathbb{R}})}^2 = \|f\|_{L^2([s,\infty))}^2,
$$

故 $0 \le K_s \le I$。反证法：若存在非零 $f\in L^2([s,\infty))$ 使 $K_s f = f$，则上式取等，迫使 $(\mathcal{A}\tilde{f})(t) = 0$ 对几乎所有 $t < 0$ 成立。但对任意紧集 $E\subset{\mathbb{C}}$ 与 $t\in E$，当 $x\to+\infty$ 时 $\operatorname{Re}((x+t)^{3/2}) \ge \frac{1}{2}x^{3/2}$，故 $\int_s^\infty |\mathrm{Ai}(x+t)|^2\,\mathrm{d} x$ 在 $E$ 上一致有界，由 Morera 定理知 $t\mapsto \int_s^\infty \mathrm{Ai}(x+t) f(x)\,\mathrm{d} x$ 可解析延拓为 ${\mathbb{C}}$ 上的整函数。其在负半轴 $(-\infty, 0)$ 上恒为零，由解析函数唯一性定理必有 $\mathcal{A}\tilde{f} \equiv 0$，再由 $\mathcal{A}$ 酉性推出 $f = 0$，矛盾。因此紧正算子 $K_s$ 的全部特征值 $\lambda_j(K_s)\in[0, 1)$，从而 $F_2(s) = \prod_{j\ge 1}(1 - \lambda_j(K_s)) > 0$；同时核 $K_{\mathrm{Airy}}(x,y)$ 的整函数光滑性与右端超指数衰减保证了 Bornemann Nyström 离散行列式随求积阶数呈谱精度收敛。

### 11.6

由定理 11.4，$F_1(s) = \det(I - T_s)$，其中 $T_s(u, v) = \mathrm{Ai}(u + v + s)$ 作用在 $L^2([0,\infty))$ 上。截断至 $[0, 14]$ 上作 $m=48$ 阶 Gauss–Legendre Nyström 求积即可高精度计算 $F_1(s)$（理论均值 $-1.2065$，标准差 $1.2680$）。下方自包含程序对 $n=350$ 的 Rademacher $\pm 1$ Wigner 阵与 $\mathrm{GOE}_n$ 各抽样 $400$ 次，同时核验原始经验分布与扣除有限维 $O(n^{-1/3})$ 四阶累积量偏移后的分布形状：

```python
import numpy as np
from scipy.special import airy
from scipy.sparse.linalg import eigsh

rng = np.random.default_rng(1106)

# Bornemann Nystrom 求积计算 F1(s) = det(I - T s)
def tw1_cdf(s, m=48, L=14.0):
    t, w = np.polynomial.legendre.leggauss(m)
    u = 0.5 * L * (t + 1.0)
    wt = 0.5 * L * w
    ai, _, _, _ = airy(u[:, None] + u[None, :] + s)
    sw = np.sqrt(wt)
    M = (sw[:, None] * ai) * sw[None, :]
    return float(np.linalg.det(np.eye(m) - M))

s_pts = (-3.0, -2.0, -1.0, 0.0, 1.0, 2.0)
f1_th = np.array([tw1_cdf(s) for s in s_pts])

# 抽样 Rademacher 与 GOE 比较边缘最大特征值
n, n_mc = 350, 400
xi_rad = np.empty(n_mc)
xi_goe = np.empty(n_mc)
v0 = np.ones(n)
scale = n ** (2.0 / 3.0)
for k in range(n_mc):
    U = rng.choice([-1.0, 1.0], size=(n, n))
    W = np.triu(U, 1)
    D = np.sqrt(2.0) * np.diag(np.diag(U))
    H_r = (W + W.T + D) / np.sqrt(n)
    ev_r = eigsh(H_r, k=1, which="LA", v0=v0, tol=1e-7,
                 return_eigenvectors=False)
    xi_rad[k] = scale * (float(ev_r[0]) - 2.0)

    G = rng.normal(size=(n, n))
    H_g = (G + G.T) / np.sqrt(2.0 * n)
    ev_g = eigsh(H_g, k=1, which="LA", v0=v0, tol=1e-7,
                 return_eigenvectors=False)
    xi_goe[k] = scale * (float(ev_g[0]) - 2.0)

f_rad = np.array([float(np.mean(xi_rad <= s)) for s in s_pts])
f_goe = np.array([float(np.mean(xi_goe <= s)) for s in s_pts])
shift = float(xi_rad.mean() - (-1.206534))
f_adj = np.array(
    [float(np.mean(xi_rad - shift <= s)) for s in s_pts]
)
err_rg = float(np.max(np.abs(f_rad - f_goe)))
err_r1 = float(np.max(np.abs(f_rad - f1_th)))
err_g1 = float(np.max(np.abs(f_goe - f1_th)))
err_adj = float(np.max(np.abs(f_adj - f1_th)))

assert err_rg < 0.12 and err_g1 < 0.08 and err_adj < 0.05
assert abs(xi_rad.std() - 1.268) < 0.15
assert abs(xi_goe.std() - 1.268) < 0.15
print(f"Rad n={n}: mean={xi_rad.mean():.3f} "
      f"std={xi_rad.std():.3f} err={err_r1:.4f} "
      f"adj={err_adj:.4f}")
print(f"GOE n={n}: mean={xi_goe.mean():.3f} "
      f"std={xi_goe.std():.3f} err={err_g1:.4f}")
for s, fr, fa, fg, ft in zip(
    s_pts, f_rad, f_adj, f_goe, f1_th
):
    print(f"  s={s:4.1f}: rad={fr:.3f} adj={fa:.3f} "
          f"goe={fg:.3f} F1={ft:.4f}")
```

**实际运行输出与解读**：

```text
Rad n=350: mean=-1.534 std=1.205 err=0.1137 adj=0.0196
GOE n=350: mean=-1.236 std=1.179 err=0.0262
  s=-3.0: rad=0.098 adj=0.050 goe=0.045 F1=0.0696
  s=-2.0: rad=0.370 adj=0.287 goe=0.273 F1=0.2743
  s=-1.0: rad=0.698 adj=0.570 goe=0.610 F1=0.5838
  s= 0.0: rad=0.897 adj=0.840 goe=0.838 F1=0.8319
  s= 1.0: rad=0.980 adj=0.965 goe=0.960 F1=0.9514
  s= 2.0: rad=0.990 adj=0.988 goe=0.998 F1=0.9896
```

在 $n=350$ 时，Rademacher 阵与 GOE 的重标度最大特征值标准差分别为 $1.205$ 和 $1.179$，接近 $\mathrm{TW}_1$ 的 $1.268$。Rademacher 阵相对理论极限的样本均值偏移约为 $-0.327$，与四阶累积量给出的估计 $-2n^{-1/3}\approx-0.284$ 方向和大小相近。按样本均值平移后，六个考察点的最大分布函数偏差从 $0.1137$ 降至 $0.0196$。这与定理 11.10 的边缘普适性相符，单个维数的模拟无法确定偏移的收敛阶。

## 第 12 章\quad渗流理论、FKG/BK 不等式、随机簇模型与临界指数

### 12.1

**下界 $p_c({\mathbb{Z}}^2) \ge \frac{1}{3}$**：设 $\Omega_n$ 为 ${\mathbb{Z}}^2$ 上从原点出发、长度为 $n$ 的自回避路径集合。第一步有 $4$ 个方向可选，此后每步不得立刻原路折返，故至多有 $3$ 种选择，由此 $|\Omega_n| \le 4\cdot 3^{n-1}$。若 $0\leftrightarrow\infty$，则对任意 $n\ge 1$ 必存在 $\gamma\in\Omega_n$ 全部由开放边构成。由并界与边独立性，

$$
\theta(p)
    \le \sum_{\gamma\in\Omega_n}{\mathbb{P}}_p(\gamma\text{ 全开放})
    = |\Omega_n|\,p^n
    \le 4 p\,(3p)^{n-1}.
$$

  当 $p < \frac{1}{3}$ 时有 $3p < 1$，令 $n\to\infty$ 即得 $\theta(p) = 0$，从而 $p_c({\mathbb{Z}}^2) \ge \frac{1}{3}$。

  **上界 $p_c({\mathbb{Z}}^2) \le \frac{2}{3}$**：任取 $p > \frac{2}{3}$，令 $r \coloneqq 3(1-p) < 1$。考虑对偶格 $({\mathbb{Z}}^2)^* = {\mathbb{Z}}^2 + (\frac{1}{2},\frac{1}{2})$ 上的对偶构型 $\omega^*_{e^*} = 1 - \omega_e \sim {\mathbb{P}}_{1-p}$。对正整数 $M\ge 1$，定义递增事件 $F_M \coloneqq \{\omega_e = 1,\;\forall e\in E(\Lambda_M)\}$ 以及 $G_M \coloneqq \{\text{在 }E({\mathbb{Z}}^2)^*\setminus E(\Lambda_M)^*\text{ 中不存在包围 }\Lambda_M\text{ 的对偶开放简单闭回路}\}$。显然 $F_M$ 仅依赖 $E(\Lambda_M)$ 内的边，而 $G_M$ 仅依赖 $E({\mathbb{Z}}^2)\setminus E(\Lambda_M)$ 中的边，故两事件相互独立；且当 $F_M\cap G_M$ 发生时，$\Lambda_M$ 连通为一个整体且无法被任何有限关闭边轮廓隔离，从而 $0\leftrightarrow\infty$。

  下界估计 ${\mathbb{P}}_p(G_M)$：任意包围 $\Lambda_M = [-M,M]^2$ 的对偶简单闭回路 $\gamma^*$ 长度为偶数 $k\ge 4(2M+1) = 8M+4$。取 $\gamma^*$ 与正半横轴相交的最右一条对偶竖边 $e_m^* = \{(m+\frac{1}{2},-\frac{1}{2}),(m+\frac{1}{2},\frac{1}{2})\}$，必有 $m\ge M$；又因 $\gamma^*$ 同时包围 $(-M,0)$ 与 $(m,0)$ 且纵跨至少 $2M+1$，其周长满足 $k\ge 2(m+M+1)+2(2M+1) > 2m$，故 $m\in\{M,M+1,\dots,\lfloor k/2\rfloor\}$ 至多有 $k/2$ 种选择。从 $(m+\frac{1}{2},-\frac{1}{2})$ 向上跨过 $e_m^*$ 到 $(m+\frac{1}{2},\frac{1}{2})$ 后，接下来的 $k-2$ 步无立刻折返至多各有 $3$ 种选择，最后一步须回到起点（至多 $1$ 种选择）。因此长为 $k$ 的此类对偶回路至多有 $\frac{k}{2}\cdot 3^{k-2}$ 条，每条全在 $\omega^*$ 中开放的概率为 $(1-p)^k$。由并界，

$$
{\mathbb{P}}_p(G_M^c)
    \le \sum_{\substack{k\ge 8M+4\\ k\text{ 为偶数}}}\frac{k}{2}\,3^{k-2}(1-p)^k
    \le \frac{1}{18}\sum_{k=8M+4}^\infty k\,r^k.
$$

  因为 $r < 1$，级数 $\sum_{k=1}^\infty k r^k$ 收敛，故可选取足够大的 $M$ 使 ${\mathbb{P}}_p(G_M^c) \le \frac{1}{2}$，即 ${\mathbb{P}}_p(G_M) \ge \frac{1}{2}$。由独立性立得

$$
\theta(p) \ge {\mathbb{P}}_p(F_M \cap G_M) = p^{|E(\Lambda_M)|}\,{\mathbb{P}}_p(G_M) \ge \frac{1}{2}p^{|E(\Lambda_M)|} > 0,
$$

  从而 $p_c({\mathbb{Z}}^2) \le p$。由 $p > \frac{2}{3}$ 的任意性即证 $p_c({\mathbb{Z}}^2) \le \frac{2}{3}$。

### 12.2

在矩形 $R_n = \{0,1,\dots,n\}\times\{0,1,\dots,n-1\}$ 中，左边界 $L_n = \{0\}\times\{0,\dots,n-1\}$ 与右边界 $R'_n = \{n\}\times\{0,\dots,n-1\}$ 内部的竖直边均不改变 $L_n$ 与 $R'_n$ 之间的连通性。删去这些边界竖边后，有效边集 $E(R_n)$ 恰好由以下两类边组成：

1. $n^2$ 条水平边：$\{(i,j),(i+1,j)\}$（$0\le i\le n-1$，$0\le j\le n-1$）；
2. $(n-1)^2$ 条内部竖直边：$\{(i,j),(i,j+1)\}$（$1\le i\le n-1$，$0\le j\le n-2$）。

  取 $E(R_n)$ 中每条边的对偶边，构成对偶图 $R_n^*$ 的边集 $E^*(R_n)$：

1. $n^2$ 条竖直对偶边：$\{(i+\frac{1}{2}, j-\frac{1}{2}),(i+\frac{1}{2}, j+\frac{1}{2})\}$（$0\le i\le n-1$，$0\le j\le n-1$）；
2. $(n-1)^2$ 条内部水平对偶边：$\{(i-\frac{1}{2}, j+\frac{1}{2}),(i+\frac{1}{2}, j+\frac{1}{2})\}$（$1\le i\le n-1$，$0\le j\le n-2$）。

  可见 $R_n^*$ 恰是以顶边 $\{i+\frac{1}{2} : 0\le i\le n-1\}\times\{n-\frac{1}{2}\}$ 与底边 $\{i+\frac{1}{2} : 0\le i\le n-1\}\times\{-\frac{1}{2}\}$ 为上下边界的对偶近正方形，经绕中心顺时针旋转 $\pi/2$ 后与原图 $(R_n, E(R_n))$ 精确同构，且左右穿越 $H_n$ 对应于对偶图上的上下穿越 $V_n^*$。

  下证 $H_n$ 与 $V_n^*$ 互斥且穷尽整个构型空间：

- **互斥性**：若同时存在 $R_n$ 内的原开放左右路径 $\gamma$ 与 $R_n^*$ 内的对偶开放上下路径 $\gamma^*$，由平面 Jordan 曲线定理，两条折线必在某对正交相交的边 $(e,e^*)$ 处相交，但这要求 $\omega_e = 1$ 与 $\omega^*_{e^*} = 1-\omega_e = 1$ 同时成立，矛盾。
- **穷尽性**：若 $H_n$ 不发生，记 $K$ 为 $R_n$ 中在 $\omega$ 下与左边界 $L_n$ 连通的全部顶点集合，则 $K\cap R'_n = \emptyset$。所有一端在 $K$、另一端在其补集的边均关闭。取这些边的开放对偶边，每个内部对偶顶点的度为偶数，因为绕原图的一个方格走一周，指示函数 $\mathbf{1}_K$ 改变偶数次。沿顶行从左到右该函数由 $1$ 变为 $0$，故顶边上有奇数个度为 $1$ 的对偶顶点，底边亦然。每个连通分支有偶数个奇度顶点，故至少一个分支同时触及顶边与底边，即 $V_n^*$ 发生。

  因此 $H_n \sqcup V_n^* = \Omega$。由于 $\omega\sim{\mathbb{P}}_p$ 时 $\omega^*\sim{\mathbb{P}}_{1-p}$ 且图旋转同构，故 ${\mathbb{P}}_p(V_n^*) = {\mathbb{P}}_{1-p}(H_n)$，从而 ${\mathbb{P}}_p(H_n) + {\mathbb{P}}_{1-p}(H_n) = 1$。代入 $p = \frac{1}{2}$ 立得 ${\mathbb{P}}_{1/2}(H_n) = \frac{1}{2}$。

  **正方形 $[0,n]^2$ 边界细节**：若改用正方形 $[0,n]^2$，删去左右边界竖边后含 $n(n+1)$ 条水平边与 $n(n-1)$ 条内部竖边，其对偶图有 $n(n+1)$ 条竖边与 $n(n-1)$ 条横边——经旋转 $\pi/2$ 后对应矩形 $[0,n+1]\times[0,n-1]$ 的水平穿越（跨距比原正方形宽 $1$ 格、高少 $1$ 格），不再与 $[0,n]^2$ 自身同构。因 $[0,n]^2$ 严格包含 $R_n$，事实上恒有 ${\mathbb{P}}_{1/2}(H([0,n]^2)) > \frac{1}{2}$（如 $n=1$ 时原事件概率为 $1-(1/2)^2 = \frac{3}{4}$，对偶为两条串联边概率 $\frac{1}{4}$），仅在 $n\to\infty$ 的标度极限中趋于 $\frac{1}{2}$。

### 12.3

先对仅依赖有限条边 $e_1,\dots,e_n$ 的有界递增函数 $f,g:\{0,1\}^n\to{\mathbb{R}}$ 对 $n$ 施数学归纳法证明 $\mathbb{E}_p[fg]\ge\mathbb{E}_p[f]\mathbb{E}_p[g]$。

  **基础步（$n=1$）**：设 $X,Y$ 独立同分布于 $\mathrm{Bernoulli}(p)$。由于 $f,g$ 递增，对任意 $x,y\in\{0,1\}$ 恒有 $(f(x)-f(y))(g(x)-g(y)) \ge 0$。取期望并展开即得

$$
0 \le \mathbb{E}\bigl[(f(X)-f(Y))(g(X)-g(Y))\bigr]
    = 2\bigl(\mathbb{E}[f(X)g(X)] - \mathbb{E}[f(X)]\mathbb{E}[g(X)]\bigr),
$$

  故 $\mathbb{E}_p[fg] \ge \mathbb{E}_p[f]\mathbb{E}_p[g]$。

  **归纳步**：假设命题对 $n-1$（$n\ge 2$）成立。记 $\omega' = (\omega_1,\dots,\omega_{n-1})$，令

$$
\tilde{f}(\omega') \coloneqq \mathbb{E}_p[f(\omega',\omega_n)\mid\omega']
    = p f(\omega',1) + (1-p) f(\omega',0),
$$

  类似定义 $\tilde{g}(\omega')$。验证单调性：若 $\omega'\le \eta'$，则 $(\omega',1)\le(\eta',1)$ 且 $(\omega',0)\le(\eta',0)$；因 $f$ 递增且 $p,1-p\ge 0$，必有

$$
\tilde{f}(\omega') = p f(\omega',1) + (1-p) f(\omega',0)
    \le p f(\eta',1) + (1-p) f(\eta',0) = \tilde{f}(\eta'),
$$

  故 $\tilde{f},\tilde{g}$ 均为仅依赖 $n-1$ 条边的有界递增函数。固定 $\omega'$，映射 $\omega_n\mapsto f(\omega',\omega_n)$ 与 $\omega_n\mapsto g(\omega',\omega_n)$ 为单变量递增函数，由 $n=1$ 情形立得

$$
\mathbb{E}_p[f g\mid\omega'] \ge \tilde{f}(\omega')\,\tilde{g}(\omega').
$$

  再对 $\omega'$ 取期望并应用 $n-1$ 步归纳假设于 $\tilde{f},\tilde{g}$：

$$
\mathbb{E}_p[fg] = \mathbb{E}_p\bigl[\mathbb{E}_p[fg\mid\omega']\bigr]
    \ge \mathbb{E}_p[\tilde{f}\tilde{g}]
    \ge \mathbb{E}_p[\tilde{f}]\,\mathbb{E}_p[\tilde{g}]
    = \mathbb{E}_p[f]\,\mathbb{E}_p[g],
$$

  完成有限边情形归纳。

  **推广至无穷边集**：枚举 $E({\mathbb{Z}}^d) = \{e_1,e_2,\dots\}$，令 $\mathcal{F}_n = \sigma(\omega_{e_1},\dots,\omega_{e_n})$，定义有界 Doob 鞅 $f_n \coloneqq \mathbb{E}_p[f\mid\mathcal{F}_n]$ 与 $g_n \coloneqq \mathbb{E}_p[g\mid\mathcal{F}_n]$。由独立性，对 $\omega^{(n)}\le\eta^{(n)}$ 可通过固定剩余坐标 $\tilde\omega$ 逐点验证 $f(\omega^{(n)},\tilde\omega)\le f(\eta^{(n)},\tilde\omega)$ 再对 $\tilde\omega$ 积分，故 $f_n,g_n$ 仍是仅依赖前 $n$ 条边的有界递增函数，从而对每个 $n$ 有 $\mathbb{E}_p[f_n g_n]\ge\mathbb{E}_p[f_n]\mathbb{E}_p[g_n]$。因为 $\bigvee_n\mathcal{F}_n = \mathcal{F}$ 且 $f,g$ 有界，由 Lévy 鞅收敛定理（第 2 章）及控制收敛定理，$f_n\to f$、$g_n\to g$ 在 $L^2({\mathbb{P}}_p)$ 中收敛，故

$$
\mathbb{E}_p[fg] = \lim_{n\to\infty}\mathbb{E}_p[f_n g_n]
    \ge \lim_{n\to\infty}\mathbb{E}_p[f_n]\mathbb{E}_p[g_n]
    = \mathbb{E}_p[f]\mathbb{E}_p[g].
$$

  **递减事件正关联**：若 $A,B$ 为递减事件，则 $A^c,B^c$ 为递增事件，令 $f = 1 - \mathbf{1}_A = \mathbf{1}_{A^c}$、$g = 1 - \mathbf{1}_B = \mathbf{1}_{B^c}$，代入不等式得

$$
{\mathbb{P}}_p(A\cap B) = \mathbb{E}_p[(1-f)(1-g)] = 1 - \mathbb{E}_p[f] - \mathbb{E}_p[g] + \mathbb{E}_p[fg]
    \ge (1-\mathbb{E}_p[f])(1-\mathbb{E}_p[g]) = {\mathbb{P}}_p(A){\mathbb{P}}_p(B).
$$

### 12.4

**(1) 证明 ${\mathbb{P}}_p(N_\infty = \infty) = 1 \implies {\mathbb{P}}_p(T_0) > 0$**：对任意整数 $m\ge 4$，记 $K_m$ 为限制构型 $\omega|_{E({\mathbb{Z}}^2)\setminus E_m}$ 中与 $\partial\Lambda_m$ 相交的不同无穷开放团簇个数。删去有限边集 $E_m$ 不会减少无穷团簇总数，且每个无穷团簇最终必与大盒 $\Lambda_m$ 相交，故在 $\{N_\infty=\infty\}$ 上几乎必然有 $K_m\to\infty$（$m\to\infty$）。选取 $m\ge 4$ 足够大使 ${\mathbb{P}}_p(K_m \ge 15) \ge \frac{1}{2}$。

  记 $C_{\mathrm{cor}}\subset\partial\Lambda_m$ 为与四个角点 $(\pm m,\pm m)$ 之 $\ell_1$ 距离不超过 $1$ 的 $12$ 个边界顶点。当事件 $\{K_m\ge 15\}$ 发生时，为 $K_m$ 个不同的外部无穷团簇各任选一个边界代表点，剔除落入 $C_{\mathrm{cor}}$ 的至多 $12$ 个点后，必仍余至少 $3$ 个顶点 $u,v,w\in\partial\Lambda_m\setminus C_{\mathrm{cor}}$ 分属三个互不相交的外部无穷团簇（可按字典序唯一选定）。由于 $u,v,w\notin C_{\mathrm{cor}}$，它们向内一步的唯一邻点 $u',v',w'\in\partial\Lambda_{m-1}$ 互不相同且均非 $\Lambda_{m-1}$ 的角点。

  断言在 $\Lambda_{m-1}$ 中存在三条除原点 $0$ 外两两顶点不相交的路径分别连接 $0$ 与 $u',v',w'$。按 Menger 定理，只需验证任意不含 $0$ 的二元顶点集 $S\subset\Lambda_{m-1}\setminus\{0\}$（$|S|\le 2$）均无法阻断 $0$ 至 $\{u',v',w'\}$ 的全部路径：

- 若 $|S\cap\partial\Lambda_{m-1}| = 2$，则 $S\cap\Lambda_{m-2} = \emptyset$；此时 $u',v',w'$ 中至少一点（如 $u'$）不在 $S$ 中，且因其非角点，其向内一步邻点 $u''\in\Lambda_{m-2}$ 在完整的 $\Lambda_{m-2}$ 内与 $0$ 连通，从而 $0$ 可避开 $S$ 抵达 $u'$。
- 若 $|S\cap\partial\Lambda_{m-1}| \le 1$，则圈 $\partial\Lambda_{m-1}$ 删去至多一点后仍连通，且包含 $\{u',v',w'\}$ 中至少两点；又从 $0$ 沿四条坐标轴出发抵达 $\partial\Lambda_{m-1}$ 的四条射线除原点外互不相交，因 $|S|\le 2$，至少两条射线避开 $S$ 抵达连通的 $\partial\Lambda_{m-1}\setminus S$，从而连通至 $\{u',v',w'\}$。

  由 Menger 定理即得三条所需内部点不相交路径，再分别接上互不相交的三条外伸边 $u'u,v'v,w'w$，即得 $\Lambda_m$ 内仅在原点相交且仅于 $u,v,w$ 触及 $\partial\Lambda_m$ 的三条路径 $\gamma_1,\gamma_2,\gamma_3$（可按字典序唯一确定为 $\omega|_{E({\mathbb{Z}}^2)\setminus E_m}$ 的可测函数）。定义在 $E_m$ 上仅打开 $\gamma_1\cup\gamma_2\cup\gamma_3$ 之边并关闭 $E_m$ 中其余全部边的构型，该事件发生时 $0$ 必为三分叉点（删去 $0$ 后三支分别连向三个在外部互不相连的无穷团簇），且条件于任意 $\omega|_{E({\mathbb{Z}}^2)\setminus E_m}\in\{K_m\ge 15\}$，该特定有限构型的条件概率不低于 $[\min(p,1-p)]^{|E_m|} \ge [p(1-p)]^{|E_m|}$。由此得

$$
{\mathbb{P}}_p(T_0) \ge \frac{1}{2}\,[p(1-p)]^{|E_m|} > 0.
$$

  **(2) 确定性森林修剪界 $|T\cap\Lambda_{n-1}| \le |\partial\Lambda_n|$**：固定 $n\ge 2$ 与构型 $\omega$，记 $T\cap\Lambda_{n-1}$ 为落在 $\Lambda_{n-1}$ 内的三分叉点集合。对有限子图 $G_0 \coloneqq (\Lambda_n, \omega|_{E_n})$ 执行两步修剪：

1. **破圈**：若图中尚存在圈，任选圈上一条边删去，直至得到 $G_0$ 的生成森林 $F$（保持 $G_0$ 的所有连通分量不变）。考察任意三分叉点 $x\in T\cap\Lambda_{n-1}$：在 ${\mathbb{Z}}^2\setminus\{x\}$ 中有至少三个不同无穷开放团簇 $C_1,C_2,C_3$ 与 $x$ 相邻，它们均须触及 $\partial\Lambda_n$，且在 $\Lambda_n\setminus\{x\}$ 中彼此完全不连通。故 $G_0$ 中不存在同时经过 $C_i$ 与 $C_j$（$i\neq j$）的圈，因此破圈后 $F$ 中仍保留从 $x$ 出发、分别经 $C_1,C_2,C_3$ 抵达 $\partial\Lambda_n$ 的三条互不相交支路。
2. **剪叶**：反复删去所有不落在 $\partial\Lambda_n$ 上的度为 $1$ 的顶点及其关联边（同时丢弃孤立点），直至所得森林 $\tilde{F}$ 的全部度为 $1$ 的叶顶点均位于 $\partial\Lambda_n$。因连接 $x\in T\cap\Lambda_{n-1}$ 与 $\partial\Lambda_n$ 的简单路径不含 $\Lambda_{n-1}$ 内的叶顶点，修剪不会切断上述三条支路，故每个 $x\in T\cap\Lambda_{n-1}$ 在 $\tilde{F}$ 中仍满足 $\deg_{\tilde{F}}(x)\ge 3$。

  若 $T\cap\Lambda_{n-1}=\emptyset$ 则界显然成立；否则 $\tilde{F}$ 非空，设其有 $c\ge 1$ 个连通分支（树），记 $V_k$ 为 $\tilde{F}$ 中度为 $k$ 的顶点集（$k\ge 1$）。由森林边数公式 $|E(\tilde{F})| = \sum_{k\ge 1}|V_k| - c$ 及握手引理 $\sum_{k\ge 1} k|V_k| = 2|E(\tilde{F})|$，整理得

$$
\sum_{k\ge 3}(k - 2)|V_k| = |V_1| - 2c \implies |T\cap\Lambda_{n-1}| \le \sum_{k\ge 3}|V_k| < |V_1| \le |\partial\Lambda_n|.
$$

  取期望并利用平移不变性：${\mathbb{P}}_p(T_0) = \frac{\mathbb{E}_p[|T\cap\Lambda_{n-1}|]}{|\Lambda_{n-1}|} \le \frac{8n}{(2n-1)^2}\xrightarrow{n\to\infty} 0$，与 (1) 中 ${\mathbb{P}}_p(T_0)>0$ 矛盾，故 ${\mathbb{P}}_p(N_\infty = \infty)=0$。结合正文排除 $2\le N_\infty<\infty$ 的粘合论证，即证 ${\mathbb{P}}_p(N_\infty\le 1)=1$。

### 12.5

**(1) 锋利相变差分不等式与平均场下界**：记 $\theta_n(p) \coloneqq {\mathbb{P}}_p(0\leftrightarrow\partial\Lambda_n)$ 及随机顶点集 $\mathcal{S} \coloneqq \{z\in\Lambda_n : z\not\leftrightarrow\partial\Lambda_n\text{ 于 }\Lambda_n\text{ 内}\}$。由 Margulis–Russo 公式 (12.6) 与 $\mathrm{Piv}_e$ 独立于 $\omega_e$，

$$
\theta_n'(p)
    = \sum_{e\in E_n}{\mathbb{P}}_p\bigl(\mathrm{Piv}_e(0\leftrightarrow\partial\Lambda_n)\bigr)
    = \frac{1}{1-p}\sum_{e\in E_n}{\mathbb{P}}_p\bigl(\omega_e = 0,\;\mathrm{Piv}_e(0\leftrightarrow\partial\Lambda_n)\bigr).
$$

  无向边 $e=\{x,y\}\in E_n$ 同时关闭且关键，当且仅当 $0\in\mathcal{S}$ 且 $e$ 的两端恰好一端（记作 $x$）在 $\mathcal{S}$ 内与 $0$ 连通（因不触及 $\partial\Lambda_n$，连通路径必全位于 $\mathcal{S}$ 中）、另一端 $y\notin\mathcal{S}$（因与 $\partial\Lambda_n$ 连通，迫使 $e$ 必关闭），即 $(x,y)\in\Delta\mathcal{S}$ 唯一确定。按 $\mathcal{S}$ 的取值 $S\subseteq\Lambda_n\setminus\partial\Lambda_n$（含 $0$）分解：事件 $\{\mathcal{S}=S\}$ 仅取决于 $\Lambda_n\setminus S$ 内部的边及 $\Delta S$ 上的关闭边，与仅依赖两端皆在 $S$ 内之边的事件 $\{0\xleftrightarrow{S} x\}$ 独立。由此

$$
\begin{aligned}
\theta_n'(p)
    &= \frac{1}{1-p}\sum_{\substack{S\subseteq\Lambda_n\setminus\partial\Lambda_n\\ 0\in S}}
       \sum_{(x,y)\in\Delta S}{\mathbb{P}}_p\bigl(0\xleftrightarrow{S} x\bigr)\,{\mathbb{P}}_p(\mathcal{S}=S) \\
    &= \frac{1}{p(1-p)}\sum_{\substack{S\subseteq\Lambda_n\setminus\partial\Lambda_n\\ 0\in S}}
       \varphi_p(S)\,{\mathbb{P}}_p(\mathcal{S}=S) \\
    &\ge \frac{1}{p(1-p)}\Bigl(\inf_{0\in S\subseteq\Lambda_n\setminus\partial\Lambda_n}\varphi_p(S)\Bigr)
       {\mathbb{P}}_p(0\in\mathcal{S}).
\end{aligned}
$$

  注意到 $\{0\in\mathcal{S}\} = \{0\not\leftrightarrow\partial\Lambda_n\}$，即得所求差分不等式。

  若 $p > \tilde{p}_c$，则对任意 $q\in(\tilde{p}_c, p]$ 均有 $\inf_{0\in S\subseteq\Lambda_n\setminus\partial\Lambda_n}\varphi_q(S)\ge 1$，故

$$
\frac{\theta_n'(q)}{1-\theta_n(q)} \ge \frac{1}{q(1-q)}
    \iff \frac{\mathrm{d}}{\mathrm{d} q}\ln\frac{1}{1-\theta_n(q)} \ge \frac{\mathrm{d}}{\mathrm{d} q}\ln\frac{q}{1-q}.
$$

  在 $[\tilde{p}_c, p]$ 上积分并利用 $\theta_n(\tilde{p}_c)\ge 0$ 得 $\frac{1}{1-\theta_n(p)} \ge \frac{p(1-\tilde{p}_c)}{\tilde{p}_c(1-p)}$，解出 $\theta_n(p) \ge \frac{p-\tilde{p}_c}{p(1-\tilde{p}_c)}$；令 $n\to\infty$ 即得 $\theta(p)\ge\frac{p-\tilde{p}_c}{p(1-\tilde{p}_c)}$。

  **(2) 直接磁化率上界**：设 $0\in S$ 为有限集且 $\varphi_p(S) < 1$。对固定 $n\ge 1$，定义有限量

$$
M_n \coloneqq \max_{x\in\Lambda_n}\sum_{y\in\Lambda_n}{\mathbb{P}}_p\bigl(x\xleftrightarrow{\Lambda_n} y\bigr).
$$

  任取 $x\in\Lambda_n$ 并令平移集 $S_x \coloneqq x + S$。将和式拆为 $y\in\Lambda_n\cap S_x$ 与 $y\in\Lambda_n\setminus S_x$ 两部分：前一部分至多有 $|S|$ 项，每项不超过 $1$，故和不超过 $|S|$；对后一部分中的任意 $y\in\Lambda_n\setminus S_x$，任何从 $x$ 到 $y$ 的 $\Lambda_n$ 内自回避开放路径必经某条首次离开 $S_x$ 的边 $(u,v)\in\Delta S_x$（满足 $v\in\Lambda_n$），从而拆成三个互斥发生事件 $\{x\xleftrightarrow{S_x} u\}\circ\{\omega_{uv}=1\}\circ\{v\xleftrightarrow{\Lambda_n} y\}$。应用 BK 不等式 (12.4) 并对 $y\in\Lambda_n\setminus S_x$ 求和：

$$
\begin{aligned}
\sum_{y\in\Lambda_n}{\mathbb{P}}_p\bigl(x\xleftrightarrow{\Lambda_n} y\bigr)
    &\le |S| + p\sum_{\substack{(u,v)\in\Delta S_x\\ v\in\Lambda_n}}{\mathbb{P}}_p\bigl(x\xleftrightarrow{S_x} u\bigr)
       \sum_{y\in\Lambda_n}{\mathbb{P}}_p\bigl(v\xleftrightarrow{\Lambda_n} y\bigr) \\
    &\le |S| + \left(p\sum_{(u,v)\in\Delta S_x}{\mathbb{P}}_p\bigl(x\xleftrightarrow{S_x} u\bigr)\right) M_n
     = |S| + \varphi_p(S)\,M_n,
\end{aligned}
$$

  其中最后一步用到了平移不变性，将 $S_x$ 与出发点 $x$ 同时平移回 $S$ 与 $0$。对左端关于 $x\in\Lambda_n$ 取极大值，得 $M_n \le |S| + \varphi_p(S)\,M_n$，移项即证

$$
\sum_{y\in\Lambda_n}{\mathbb{P}}_p\bigl(0\xleftrightarrow{\Lambda_n} y\bigr)
    \le M_n \le \frac{|S|}{1 - \varphi_p(S)}.
$$

  令 $n\to\infty$ 由单调收敛定理得 $\chi(p) \le \frac{|S|}{1-\varphi_p(S)} < \infty$。该论证仅用到图传递性与 BK 不等式，完全不依赖 $|\partial\Lambda_n|$ 的多项式增长，故同样适用于指数增长的传递图（如正则树与非顺从 Cayley 图）。

### 12.6

根据命题 12.15 的 Edwards–Sokal 耦合，Swendsen–Wang 算法的每步迭代由两步交替构成：(1) 给定自旋构型 $\sigma$，对所有同色相邻边以概率 $p$ 独立激活开放键，异色边关闭；(2) 提取开放键图的连通分支，为每个分支独立等概率赋予 $\{0,\dots,q-1\}$ 中的一种颜色。在二维方格上，精确临界点为 $p_c(q) = \frac{\sqrt{q}}{1+\sqrt{q}}$。自包含验证程序如下：

```python
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

rng = np.random.default_rng(126)

def sw_run(L, q, p, n_burn, n_meas, ordered, rng):
    N = L * L
    idx = np.arange(N).reshape(L, L)
    eu = np.concatenate([idx.ravel(), idx.ravel()])
    ev = np.concatenate([np.roll(idx, -1, 1).ravel(),
                         np.roll(idx, -1, 0).ravel()])
    m_e = len(eu)
    if ordered:
        spins = np.zeros(N, dtype=np.int32)
    else:
        spins = rng.integers(0, q, size=N, dtype=np.int32)
    mags = []
    for step in range(n_burn + n_meas):
        # 1. 仅在同色边上以概率 p 独立开放键
        same = (spins[eu] == spins[ev])
        bond = same & (rng.random(m_e) < p)
        ones = np.ones(int(bond.sum()), dtype=np.int8)
        adj = coo_matrix((ones, (eu[bond], ev[bond])),
                         shape=(N, N))
        # 2. 对每个随机簇独立均匀重着色
        nc, lab = connected_components(adj, directed=False)
        cols = rng.integers(0, q, size=nc, dtype=np.int32)
        spins = cols[lab]
        if step >= n_burn:
            cnt = np.bincount(spins, minlength=q)
            mags.append((q * cnt.max() / N - 1.0) / (q - 1.0))
    return float(np.mean(mags))

L = 40
gaps = {}
for q in (2, 3, 5, 10):
    pc = np.sqrt(q) / (1.0 + np.sqrt(q))
    m_lo = sw_run(L, q, pc - 0.03, 60, 80, False, rng)
    m_dis = sw_run(L, q, pc, 100, 150, False, rng)
    m_ord = sw_run(L, q, pc, 100, 150, True, rng)
    m_hi = sw_run(L, q, pc + 0.03, 60, 80, True, rng)
    gap = m_ord - m_dis
    gaps[q] = gap
    assert m_lo < 0.25 and m_hi > 0.85
    print(f"q={q:2d} pc={pc:.4f}: lo={m_lo:.3f} hi={m_hi:.3f}")
    print(f"  pc dis={m_dis:.3f} ord={m_ord:.3f} gap={gap:+.3f}")

assert abs(gaps[2]) < 0.12 and abs(gaps[3]) < 0.12
assert gaps[10] > 0.70
```

  **实际运行输出与解读**：

```text
q= 2 pc=0.5858: lo=0.226 hi=0.859
  pc dis=0.629 ord=0.616 gap=-0.013
q= 3 pc=0.6340: lo=0.099 hi=0.902
  pc dis=0.698 ord=0.627 gap=-0.070
q= 5 pc=0.6910: lo=0.064 hi=0.924
  pc dis=0.558 ord=0.773 gap=+0.215
q=10 pc=0.7597: lo=0.034 hi=0.968
  pc dis=0.116 ord=0.877 gap=+0.761
```

  在这次模拟中，$q=2,3$ 时两种初态的临界序参量均值差分别为 $-0.013$ 和 $-0.070$，$q=5,10$ 时分别为 $+0.215$ 和 $+0.761$。结合例 12.18，$q=5$ 的临界关联长度约为 $2512$，远大于 $L=40$，有限尺度效应显著。$q=10$ 时关联长度约为 $10.6$，两种初态在观测时段内仍有明显差距。有限格上每轮都有正概率关闭全部键再任意着色，故自旋链有唯一平稳分布。有限步差距反映混合速度和抽样误差，不能单凭它判定无限体积下的相共存。

## 第 13 章\quadSchramm–Loewner 演化（SLE）、高斯自由场（GFF）与 Liouville 量子引力

### 13.1

(a) 当 $W_t \equiv 0$ 时，弦向 Loewner 方程 (13.1) 化为 $\partial_t g_t(z) = \frac{2}{g_t(z)}$，即 $\partial_t\bigl(g_t(z)^2\bigr) = 4$。结合初值 $g_0(z) = z$，立即解得

$$
g_t(z) = \sqrt{z^2 + 4t},
$$

其中平方根取在 $\mathbb{H}\setminus(0,2i\sqrt t]$ 上保上半平面且满足 $g_t(z) = z + \frac{2t}{z} + O(|z|^{-2})$ 的解析分支。点 $z \in \mathbb{H}$ 在时刻 $t$ 被吞没当且仅当 $z^2 + 4t = 0$，即 $z = 2i\sqrt{t}$。故紧包为垂直狭缝 $K_t = (0, 2i\sqrt{t}]$，生成曲线为垂直射线 $\gamma(t) = 2i\sqrt{t}$。

(b) 当 $W_t = c t$（先设 $c > 0$）时，令 $f_t(z) \coloneqq g_t(z) - c t$，则 $f_0(z) = z$ 且

$$
\partial_t f_t(z) = \frac{2}{f_t(z)} - c = \frac{2 - c f_t(z)}{f_t(z)}.
$$

分离变量并作部分分式分解：

$$
\mathrm{d} t = \frac{f}{2 - c f}\,\mathrm{d} f = \left(-\frac{1}{c} + \frac{2/c}{2 - c f}\right)\mathrm{d} f.
$$

自初值 $f_0 = z$ 积分至 $f_t$，得隐式共形映射关系：

$$
-\frac{f_t - z}{c} - \frac{2}{c^2}\ln\!\left(\frac{2 - c f_t}{2 - c z}\right) = t
  \iff \left(1 - \frac{c f_t}{2}\right)e^{c f_t / 2} = \left(1 - \frac{c z}{2}\right)e^{c z / 2 - c^2 t / 2}.
$$

轨迹尖端 $z = \gamma(t)$ 恰是在时刻 $t$ 满足 $f_t(z) = 0$ 的点；将 $f_t = 0$ 代入上式，记无量纲复变量 $u \coloneqq \frac{c\gamma(t)}{2} = \xi + i\eta$（$\eta > 0$），得到

$$
(1 - u)\,e^u = e^{c^2 t / 2} > 1.
$$

右端为正实数，故左端虚部为零、实部为正。计算虚部条件：

$$
\operatorname{Im}\!\bigl((1 - \xi - i\eta)(\cos\eta + i\sin\eta)\bigr) = (1 - \xi)\sin\eta - \eta\cos\eta = 0.
$$

当 $\eta \in (0, \pi)$ 时 $\sin\eta > 0$，解得 $\xi(\eta) = 1 - \eta\cot\eta$。将其代回左端得

$$
1 - \xi - i\eta = \eta(\cot\eta - i) = \frac{\eta}{\sin\eta}\,e^{-i\eta},
$$

于是 $(1 - u)e^u = \frac{\eta}{\sin\eta}\,e^{1 - \eta\cot\eta} > 1$（实部确为正且随 $\eta \in (0, \pi)$ 从 $1$ 严格递增至 $+\infty$）。由此获得 $\gamma(t)$ 的显式参数方程（$\eta \in (0, \pi)$）：

$$
\gamma = \frac{2}{c}\bigl(1 - \eta\cot\eta + i\eta\bigr), \qquad
  t(\eta) = \frac{2}{c^2}\!\left(\ln\frac{\eta}{\sin\eta} + 1 - \eta\cot\eta\right).
$$

验证渐近行为：当 $\eta \downarrow 0$ 时，$t(\eta) = \frac{\eta^2}{c^2} + O(\eta^4)$，从而 $\gamma(t) \approx \frac{2}{3}c t + 2i\sqrt{t}$；当 $\eta \uparrow \pi$ 时，$\cot\eta \to -\infty$，$t(\eta) \to +\infty$，$\operatorname{Re}\gamma(t) \to +\infty$，而虚部严格递增趋于水平渐近线 $\operatorname{Im}\gamma(t) = \frac{2\eta}{c} \uparrow \frac{2\pi}{c}$。对 $c < 0$，由镜像对称 $\gamma_c(t) = -\overline{\gamma_{|c|}(t)}$ 立即知曲线向左弯折并趋近水平渐近线 $\operatorname{Im} z = 2\pi / |c|$。

### 13.2

固定常数 $\lambda > 0$，对每个 $z \in \mathbb{H}$ 与 $t \ge 0$（满足 $\lambda z \in \mathbb{H}_{\lambda^2 t}$），定义 $\tilde{g}_t(z) \coloneqq \lambda^{-1} g_{\lambda^2 t}(\lambda z)$。逐项核验弦向 Loewner 链的全部条件：

1. **初值与归一化**：$\tilde{g}_0(z) = \lambda^{-1} g_0(\lambda z) = z$；当 $z \to \infty$ 时，

$$
\tilde{g}_t(z) = \lambda^{-1}\!\left(\lambda z + \frac{2\lambda^2 t}{\lambda z} + O(|z|^{-2})\right)
    = z + \frac{2t}{z} + O(|z|^{-2}),
$$

  故 $\tilde{g}_t$ 是紧 $\mathbb{H}$-包 $\widetilde{K}_t \coloneqq \lambda^{-1} K_{\lambda^2 t}$ 的唯一流体力学共形映射（对应 $\operatorname{hcap}(\widetilde{K}_t) = \lambda^{-2}\operatorname{hcap}(K_{\lambda^2 t}) = 2t$）。
2. **Loewner 微分方程**：应用链式法则与 (13.1)，

$$
\partial_t \tilde{g}_t(z)
    = \lambda^{-1} \cdot \lambda^2 \cdot \frac{2}{g_{\lambda^2 t}(\lambda z) - W_{\lambda^2 t}}
    = \frac{2}{\lambda^{-1} g_{\lambda^2 t}(\lambda z) - \lambda^{-1} W_{\lambda^2 t}}
    = \frac{2}{\tilde{g}_t(z) - \widetilde{W}_t},
$$

  其中驱动函数为 $\widetilde{W}_t \coloneqq \lambda^{-1} W_{\lambda^2 t}$。
3. **布朗缩放同分布**：当 $W_t = \sqrt{\kappa}\,B_t$ 时，由标准布朗运动的扩散缩放不变性，$(\lambda^{-1} B_{\lambda^2 t})_{t\ge 0} \stackrel{d}{=} (B_t)_{t\ge 0}$，故 $(\widetilde{W}_t)_{t\ge 0} \stackrel{d}{=} (W_t)_{t\ge 0}$。由于 Loewner 微分方程的解映射 $W \mapsto (K_t)_{t\ge 0}$ 是确定性可测映射，立即推出 $(\lambda^{-1} K_{\lambda^2 t})_{t\ge 0} \stackrel{d}{=} (K_t)_{t\ge 0}$。

### 13.3

设 $0 < \varepsilon_2 \le \varepsilon_1 < \operatorname{dist}(z, \partial D)$。首先对任意 $y \in \overline{B(z, \varepsilon_1)}$ 计算内层圆周积分

$$
I(y) \coloneqq \int_{\partial B(z, \varepsilon_1)} G_D(x, y)\,\mathrm{d}\rho_{z,\varepsilon_1}(x)
  = \frac{1}{2\pi}\int_0^{2\pi} \Bigl(-\ln|\varepsilon_1 e^{i\theta} - w| + \phi_y(z + \varepsilon_1 e^{i\theta})\Bigr)\mathrm{d}\theta,
$$

其中 $w \coloneqq y - z$ 满足 $|w| \le \varepsilon_1$。分别计算两项：

1. **对数奇异项**：对 $|w| < \varepsilon_1$，复函数 $\zeta \mapsto \ln(1 - w/\zeta)$ 在 $|\zeta| > |w|$ 内解析，且在 $\zeta = \varepsilon_1 e^{i\theta}$ 上可展开为一致收敛幂级数 $-\sum_{k=1}^\infty \frac{1}{k}(w/\varepsilon_1)^k e^{-ik\theta}$。由于 $\int_0^{2\pi} e^{-ik\theta}\,\mathrm{d}\theta = 0$（$k \ge 1$），取实部得

$$
\frac{1}{2\pi}\int_0^{2\pi} \ln|\varepsilon_1 e^{i\theta} - w|\,\mathrm{d}\theta
    = \ln\varepsilon_1 + \operatorname{Re}\!\left(\frac{1}{2\pi}\int_0^{2\pi} \ln\!\left(1 - \frac{w}{\varepsilon_1}e^{-i\theta}\right)\mathrm{d}\theta\right)
    = \ln\varepsilon_1.
$$

  当 $|w| = \varepsilon_1$ 时，由对称性与经典积分 $\int_0^{2\pi} \ln|1 - e^{i\theta}|\,\mathrm{d}\theta = 0$（或令 $r \uparrow 1$ 由控制收敛定理）该等式仍精确成立。
2. **调和补偿项**：由 Green 函数对称性 $G_D(x, y) = G_D(y, x)$ 知 $\phi_y(x) = \phi_x(y)$ 关于 $x \in D$ 调和。应用调和函数的圆周平均值定理，立即得到

$$
\frac{1}{2\pi}\int_0^{2\pi} \phi_y(z + \varepsilon_1 e^{i\theta})\,\mathrm{d}\theta = \phi_y(z) = \phi_z(y).
$$

合并两项，对一切 $y \in \overline{B(z, \varepsilon_1)}$ 恒有 $I(y) = -\ln\varepsilon_1 + \phi_z(y)$。现因 $\varepsilon_2 \le \varepsilon_1$，圆周 $\partial B(z, \varepsilon_2)$ 落入 $\overline{B(z, \varepsilon_1)}$ 内，故可对 $y$ 沿 $\rho_{z, \varepsilon_2}$ 再次积分并利用 $\phi_z(y)$ 的调和性：

$$
\begin{aligned}
\operatorname{Cov}\bigl(h_{\varepsilon_1}(z),\, h_{\varepsilon_2}(z)\bigr)
  &= \int_{\partial B(z, \varepsilon_2)} I(y)\,\mathrm{d}\rho_{z, \varepsilon_2}(y) \\
  &= -\ln\varepsilon_1 + \int_{\partial B(z, \varepsilon_2)} \phi_z(y)\,\mathrm{d}\rho_{z, \varepsilon_2}(y) \\
  &= -\ln\varepsilon_1 + \phi_z(z) = -\ln\varepsilon_1 + \ln R(z, D).
\end{aligned}
$$

设 $t_0 = -\ln\varepsilon_0$，令 $B_u \coloneqq h_{e^{-(t_0 + u)}}(z) - h_{e^{-t_0}}(z)$（$u \ge 0$）。$(B_u)_{u\ge 0}$ 是中心连续高斯过程（联合 Hölder 连续修正），满足 $B_0 = 0$，且对任意 $0 \le u_1 \le u_2$，代入上述协方差公式（记 $\varepsilon_j = e^{-(t_0+u_j)}$，有 $\varepsilon_2 \le \varepsilon_1 \le \varepsilon_0$）：

$$
\begin{aligned}
\operatorname{Cov}(B_{u_1}, B_{u_2})
  &= \operatorname{Cov}(h_{\varepsilon_1}, h_{\varepsilon_2}) - \operatorname{Cov}(h_{\varepsilon_1}, h_{\varepsilon_0})
   - \operatorname{Cov}(h_{\varepsilon_0}, h_{\varepsilon_2}) + \operatorname{Var}(h_{\varepsilon_0}) \\
  &= (t_0 + u_1) - t_0 - t_0 + t_0 = u_1 = \min(u_1, u_2).
\end{aligned}
$$

由中心连续高斯过程的有限维分布唯一性，$(B_u)_{u\ge 0}$ 即为标准一维布朗运动。

### 13.4

(a) 在 $t < \tau_A$ 内，$h_t(u)$ 关于 $(t, u)$ 在 $u = W_t$ 附近光滑，且 $W_t = \sqrt{\kappa}\,B_t$ 满足 $\mathrm{d}\langle W\rangle_t = \kappa\,\mathrm{d} t$。对 $\widetilde{W}_t = h_t(W_t)$ 应用 Itô 公式，并代入命题 13.4 证明中导出的 $(\partial_t h_t)(W_t) = -3 h_t''(W_t)$：

$$
\begin{aligned}
\mathrm{d}\widetilde{W}_t
  &= (\partial_t h_t)(W_t)\,\mathrm{d} t + h_t'(W_t)\,\mathrm{d} W_t + \frac{1}{2} h_t''(W_t)\,\mathrm{d}\langle W\rangle_t \\
  &= h_t'(W_t)\sqrt{\kappa}\,\mathrm{d} B_t + \left(\frac{\kappa}{2} - 3\right) h_t''(W_t)\,\mathrm{d} t.
\end{aligned}
$$

(b) 像包 $\widetilde{K}_t = \Phi_A(K_t)$ 的半平面容量速率为 $\dot{\tilde{a}}(t) = 2 h_t'(W_t)^2 > 0$，因此标准 Loewner 容时重参数化为 $s(t) \coloneqq \frac{1}{2}\tilde{a}(t) = \int_0^t h_u'(W_u)^2\,\mathrm{d} u$。注意到 $\widetilde{W}_t$ 鞅部分的二次变差精确为

$$
\mathrm{d}\langle \widetilde{W}\rangle_t = \kappa\,h_t'(W_t)^2\,\mathrm{d} t = \kappa\,\mathrm{d} s(t).
$$

由 Dambis–Dubins–Schwarz 局部鞅时间变换定理（第 3 章），重参数化后的过程 $\widehat{W}_s \coloneqq \widetilde{W}_{s^{-1}(s)}$ 与 $\sqrt{\kappa}\widetilde{B}_s$ 同分布（即 $\mathrm{SLE}_\kappa$ 满足局域性），当且仅当 $\widetilde{W}_t$ 的漂移项 $\bigl(\frac{\kappa}{2} - 3\bigr) h_t''(W_t)\,\mathrm{d} t$ 对所有此类紧包 $A$ 恒为零：

- 若 $\kappa = 6$，系数 $\frac{\kappa}{2} - 3 = 0$，漂移项恒消失，故 $\widehat{W}_s = \sqrt{6}\widetilde{B}_s$ 精确满足局域性；
- 若 $\kappa \neq 6$，只需选取一个使 $h_0''(0) = \Phi_A''(0) \neq 0$ 的紧包 $A$，即可知漂移在 $t = 0$ 附近非零，破坏局部鞅性与局域性。例如取半圆凸起 $A = \{z \in \mathbb{H} : |z - 1| \le r\}$（$0 < r < 1$），其共形映射为 $\Phi_A(z) = z + \frac{r^2}{z - 1} + r^2$，求二阶导数得

$$
\Phi_A''(z) = \frac{2r^2}{(z - 1)^3} \implies \Phi_A''(0) = -2r^2 \neq 0.
$$

由此证毕：$\mathrm{SLE}_\kappa$ 具有局域性当且仅当 $\kappa = 6$，这与第 12 章三角格临界渗流探索路径在撞击外部边界前仅依赖已探索局部格点颜色的离散局域性完全对应。

### 13.5

取开正方形 $U$ 使 $\overline U\subset D$，记 $r_n\coloneqq 2^{-n}$、$L_n\coloneqq\ln(1/r_n)$。以下只用充分大的 $n$，使所取圆周均在 $D$ 内。

**第一步（覆盖上界）**。用边长 $r_n$ 的二进正方形覆盖 $U$。先控制一个方格内圆平均的振荡。对 $U$ 附近的 $z,w$，有

$$
\operatorname{Var}\bigl(h_r(z)-h_r(w)\bigr)\le C\,|z-w|/r.
$$

事实上，对数核 $-\ln|x-y|$ 关于 $x$ 在 $\partial B(z,r)$ 上的平均为 $-\ln\max(r,|z-y|)$。当 $y\in\partial B(w,r)$ 时，它与 $-\ln r$ 相差至多 $\ln(1+|z-w|/r)$，而 Green 函数的光滑部分只贡献 $O(|z-w|)$。

固定圆半径 $r_n$，把每个方格逐层四等分。第 $j$ 层小格中心与其父格中心间的圆平均之差为中心高斯变量，方差至多 $C2^{-j}$。这样的中心对至多有 $C4^{n+j}$ 个，故其中任一差的绝对值超过 $A\sqrt{(n+j)2^{-j}}$ 的概率至多为 $C4^{n+j}e^{-A^2(n+j)/(2C)}$。取 $A$ 足够大，此界对 $n,j\ge1$ 可和。由 Borel–Cantelli 引理及圆平均的连续性，几乎必然对充分大的 $n$，每个方格 $Q$ 及其中心 $w_Q$ 都满足

$$
\sup_{z\in Q}|h_{r_n}(z)-h_{r_n}(w_Q)|
  \le A\sum_{j\ge1}\sqrt{(n+j)2^{-j}}=O(\sqrt n)=o(L_n).
$$

固定 $0<\delta<\gamma$，保留满足 $h_{r_n}(w_Q)\ge(\gamma-\delta)L_n$ 的方格，记其数目为 $N_n$。每个 $\gamma$-厚点最终都落在保留的方格中。由 (13.11)，各中心的圆平均方差为 $L_n+O(1)$，高斯尾界给出

$$
\mathbb{E}[N_n]\le C r_n^{-2+(\gamma-\delta)^2/2}.
$$

若 $\gamma>2$，取 $\gamma-\delta>2$，则 $\sum_n\mathbb{E}[N_n]<\infty$，几乎必然最终无格可留，故 $T_\gamma\cap U=\emptyset$。若 $0<\gamma<2$，则对任意 $s>2-(\gamma-\delta)^2/2$，有 $\sum_n\mathbb{E}[N_n](\sqrt 2\,r_n)^s<\infty$。从任意尺度起取所有保留的方格便覆盖 $T_\gamma\cap U$，其 $s$ 维覆盖和随起始尺度趋细而趋于零。沿可数序列令 $\delta\downarrow0$，再以这样的 $U$ 可数穷竭 $D$，即得所求上界及 $\gamma>2$ 时的空集结论。

**第二步（截断能量下界）**。设 $0<\gamma<2$，记 $\mu\coloneqq\mu_\gamma$。由定理 13.12，$\mu$ 几乎必然非零、无原子，且 $\mu(D\setminus T_\gamma)=0$。固定 $0<s<2-\gamma^2/2$，选取 $0<\delta<\gamma$ 使

$$
b\coloneqq 2-s-\gamma^2+(\gamma-\delta)^2/2>0.
$$

对 $r=r_n$，在圆环 $r/3<|z-w|<r$ 上只计入满足 $h_{2r}(z)<(\gamma+\delta)L_n$ 的点对，记这些 $(z,w)\in U^2$ 构成的开集为 $E_n$。我们证明

$$
\mathbb{E}\!\iint_{E_n}|z-w|^{-s}\,\mathrm{d}\mu(z)\,\mathrm{d}\mu(w)\le C r_n^b.
$$

先以 (13.13) 的近似测度 $\mu_{\gamma,\varepsilon}$ 代替 $\mu$，取 $\varepsilon<r/8$。在上述圆环内，两个小圆互不相交，故两点质量乘积的期望密度由 $C e^{\gamma^2 G_D(z,w)}\le C' r^{-\gamma^2}$ 控制。以这两个密度的乘积归一化后作高斯倾斜，$h_{2r}(z)$ 的方差仍为 $L_n+O(1)$，均值变为

$$
\gamma\operatorname{Cov}\bigl(h_{2r}(z),h_\varepsilon(z)+h_\varepsilon(w)\bigr)
  =2\gamma L_n+O(1),
$$

因为两个小圆都在 $B(z,2r)$ 内。于是倾斜后满足截断条件的概率至多为 $C r^{(\gamma-\delta)^2/2}$。再乘以圆环面积 $O(r^2)$ 和能量核上界 $(3/r)^s$ 即得所需估计，且常数与 $\varepsilon$ 无关。沿二进尺度令 $\varepsilon\downarrow0$，由开集上的弱收敛下界及 Fatou 引理，估计对 $\mu$ 仍成立。

因 $\sum_n r_n^b<\infty$，上述截断能量之和几乎必然有限。令

$$
F_m\coloneqq\{z\in T_\gamma\cap U:h_{2r_n}(z)<(\gamma+\delta)L_n,\ \forall n\ge m\}.
$$

由厚点定义，$F_m\uparrow T_\gamma\cap U$。若 $\mu(U)>0$，则某个 $F_m$ 有正质量。限制测度 $\mu|_{F_m}$ 的 $s$ 阶能量有限，因为距离小于 $r_m$ 的非重合点对已由上述圆环覆盖，较远处核有界，且对角线的乘积测度为零。由 Frostman 能量判据，$\dim_{\mathcal H}(T_\gamma)\ge s$。在可数穷竭中几乎必然有某个 $U$ 满足 $\mu(U)>0$，沿可数序列令 $s\uparrow2-\gamma^2/2$ 即得下界。

### 13.6

(a) 检验 Joukowsky 映射 $\Phi_{A_r}(z) = (z - 1) + \frac{r^2}{z - 1} + 1 + r^2 = z + \frac{r^2}{z - 1} + r^2$：

- 在半圆弧 $z = 1 + r e^{i\theta}$（$\theta \in (0, \pi)$）上，$\Phi_{A_r}(z) = 1 + r^2 + 2r\cos\theta \in {\mathbb{R}}$；
- 对 $z \in \mathbb{H} \setminus A_r$，记 $z - 1 = \rho e^{i\theta}$（$\rho > r, \theta \in (0, \pi)$），则 $\operatorname{Im}\Phi_{A_r}(z) = (\rho - r^2/\rho)\sin\theta > 0$，反之，对 $w\in\mathbb H$，方程 $\zeta+r^2/\zeta=w-1-r^2$ 的两根之积为 $r^2$ 且均不在圆 $|\zeta|=r$ 上，故恰有一根模大于 $r$，由虚部公式它在上半平面。因此 $\Phi_{A_r}$ 为 $\mathbb{H}\setminus A_r \to \mathbb{H}$ 的共形双射；
- 满足归一化 $\Phi_{A_r}(0) = 0$ 与 $\Phi_{A_r}(z) = z + r^2 + O(|z|^{-1})$（$z \to \infty$）。

求导得 $\Phi_{A_r}'(z) = 1 - \frac{r^2}{(z - 1)^2}$，故 $\Phi_{A_r}'(0) = 1 - r^2$。代入 (13.5)，立得弦向 $\mathrm{SLE}_{8/3}$ 撞击 $A_r$ 的精确理论概率为

$$
p_{\mathrm{hit}}(r) = 1 - \Phi_{A_r}'(0)^{5/8} = 1 - (1 - r^2)^{5/8}.
$$

对 $r \in \{0.50, 0.65, 0.80\}$，精确理论值分别为 $0.1646$、$0.2905$ 与 $0.4719$。

(b) 下面给出自包含 Python 验证程序：采用四段分级时间步长（近原点细步长 $\Delta t = 0.0015$ 精确分辨贴近实轴的掠碰，远端增步至总容时 $T \approx 36.5$ 以减少漏计后期撞击的概率），通过逆狭缝映射生成 $\mathrm{SLE}_{8/3}$ 样本曲线，计算折线段到圆心 $\pm 1$ 的精确最短欧氏距离以利用对称性降低蒙特卡洛方差，并与 $\kappa = 4$ 对比：

```python
import numpy as np

rng = np.random.default_rng(136)
x0 = 1.0
# 四段分级容量步长: 近原点加密, 远端延伸至 T = 36.51
dt_arr = np.concatenate([
    np.full(140, 0.0015),
    np.full(100, 0.008),
    np.full(70, 0.05),
    np.full(40, 0.80),
])
n_st = len(dt_arr)

def hit_probs(kappa, n_tr, radii_list, rng_in):
    batch = 450
    md_p = np.empty(n_tr)
    md_m = np.empty(n_tr)
    for b0 in range(0, n_tr, batch):
        b1 = min(b0 + batch, n_tr)
        nb = b1 - b0
        dW = rng_in.normal(0.0, 1.0, size=(nb, n_st))
        dW *= np.sqrt(kappa * dt_arr)[None, :]
        pts = np.zeros((nb, n_st + 1), dtype=np.complex128)
        for k in range(n_st - 1, -1, -1):
            z = pts[:, k + 1:]
            w = np.sqrt(z * z - 4.0 * dt_arr[k])
            neg = (w.imag < 0.0) | (
                (w.imag == 0.0) & (z.real < 0.0)
            )
            pts[:, k + 1:] = (
                np.where(neg, -w, w) + dW[:, k:k + 1]
            )
        # 精确计算点 +/-x0 到各折线段的最短距离
        for sgn, out in ((1.0, md_p), (-1.0, md_m)):
            a = pts[:, :-1] - sgn * x0
            b = pts[:, 1:] - sgn * x0
            ab = b - a
            ab2 = ab.real ** 2 + ab.imag ** 2
            dot = -(a.real * ab.real + a.imag * ab.imag)
            safe = np.where(ab2 > 0.0, ab2, 1.0)
            s = np.clip(
                np.where(ab2 > 0.0, dot / safe, 0.0),
                0.0, 1.0,
            )
            out[b0:b1] = np.min(np.abs(a + s * ab), axis=1)
    return [
        0.5 * (float(np.mean(md_p <= r))
               + float(np.mean(md_m <= r)))
        for r in radii_list
    ]

radii = (0.50, 0.65, 0.80)
p83 = hit_probs(8.0 / 3.0, 1800, radii, rng)
p40 = hit_probs(4.0, 800, radii, rng)
for r, ph, ph4 in zip(radii, p83, p40):
    phi_p = 1.0 - (r / x0) ** 2
    p_th = 1.0 - phi_p ** (5.0 / 8.0)
    err = abs(ph - p_th)
    a_hat = np.log(1.0 - ph) / np.log(phi_p)
    assert err < 0.030 and ph4 > ph + 0.04
    print(f"r={r:.2f}: p={ph:.4f} th={p_th:.4f} "
          f"err={err:.4f} a={a_hat:.3f} k4={ph4:.4f}")
```

**实际运行输出与解读**：

```text
r=0.50: p=0.1442 th=0.1646 err=0.0204 a=0.541 k4=0.2750
r=0.65: p=0.2731 th=0.2905 err=0.0174 a=0.581 k4=0.4363
r=0.80: p=0.4664 th=0.4719 err=0.0055 a=0.615 k4=0.6238
```

实验结果表明：(1) 在 $r = 0.80$ 处，经验撞击概率 $0.4664$ 与共形限制精确值 $0.4719$ 仅相差 $0.0055$，经验限制指数 $\widehat{\alpha} = 0.615$ 紧贴理论值 $5/8 = 0.625$；(2) 随着凸起半径缩小至 $r = 0.50$，有限离散步长（单步狭缝高度 $2\sqrt{\Delta t} \approx 0.077$）对贴近实轴的微小掠碰存在轻微低估偏倚，经验误差为 $0.0204$，其中还包含时间截断和抽样误差；(3) 相比之下，非限制参数 $\kappa = 4$ 的撞击概率（$0.2750, 0.4363, 0.6238$）系统性高出 $\mathrm{SLE}_{8/3}$ 约 $13\text{--}16$ 个百分点，与两类曲线的限制性质不同相符。

## 第 14 章\quadKPZ 普适类与自旋玻璃：SK 模型与 Parisi 公式

### 14.1

先作形式经典微积分推导：设严格正的光滑场 $Z(t, x) = e^{h(t, x)}$ 满足随机热方程 $\partial_t Z = \frac{1}{2}\partial_x^2 Z + Z\xi$。由链式法则直接计算偏导数：

$$
\partial_t Z = Z\,\partial_t h, \qquad
  \partial_x Z = Z\,\partial_x h, \qquad
  \partial_x^2 Z = Z\bigl(\partial_x^2 h + (\partial_x h)^2\bigr).
$$

代入 $\partial_t Z = \frac{1}{2}\partial_x^2 Z + Z\xi$ 并同除以 $Z > 0$，立即得到 KPZ 方程 (14.1)：

$$
\partial_t h = \frac{1}{2}\partial_x^2 h + \frac{1}{2}(\partial_x h)^2 + \xi.
$$

再考察随机分析中的 Itô 修正机制。将时空白噪声 $\xi$ 在空间上以对称光滑核 $\rho_\varepsilon(x) = \varepsilon^{-1}\rho(x/\varepsilon)$ 磨光，记空间光滑、时间白噪声场为 $\xi_\varepsilon(t, x) \coloneqq (\xi(t, \cdot) * \rho_\varepsilon)(x)$，其时间积分 $W_\varepsilon(t,x)=\int_0^t \xi_\varepsilon(s,x)\,\mathrm{d} s$ 的二次协变差满足

$$
\mathrm{d}\langle W_\varepsilon(\cdot, x), W_\varepsilon(\cdot, y) \rangle_t
  = R_\varepsilon(x - y)\,\mathrm{d} t, \qquad
  R_\varepsilon(z) \coloneqq (\rho_\varepsilon * \rho_\varepsilon)(z).
$$

在 Itô 随机积分意义下，方程 $\mathrm{d} Z_\varepsilon = \frac{1}{2}\partial_x^2 Z_\varepsilon\,\mathrm{d} t + Z_\varepsilon\,\mathrm{d} W_\varepsilon$（其中 $\mathrm{d} W_\varepsilon = \xi_\varepsilon\,\mathrm{d} t$）对任意固定点 $x$ 满足二次变差 $\mathrm{d}\langle Z_\varepsilon(\cdot, x) \rangle_t = Z_\varepsilon(t, x)^2 R_\varepsilon(0)\,\mathrm{d} t$。对 $h_\varepsilon = \ln Z_\varepsilon$ 应用 Itô 公式（第 3 章），除经典一阶链式法则项外，还多出二阶 Itô 修正项 $-\frac{1}{2 Z_\varepsilon^2}\mathrm{d}\langle Z_\varepsilon \rangle_t = -\frac{1}{2} R_\varepsilon(0)\,\mathrm{d} t$，因而 $h_\varepsilon$ 实际满足

$$
\partial_t h_\varepsilon
  = \frac{1}{2}\partial_x^2 h_\varepsilon
  + \frac{1}{2}\Bigl((\partial_x h_\varepsilon)^2 - R_\varepsilon(0)\Bigr)
  + \xi_\varepsilon.
$$

由于 $R_\varepsilon(0) = \int_{\mathbb{R}} \rho_\varepsilon(y)^2\,\mathrm{d} y = \varepsilon^{-1}\|\rho\|_{L^2}^2 \to +\infty$（$\varepsilon \downarrow 0$），这表明 Cole–Hopf 解并非裸方程 (14.1) 的极限，而是经过无限减法常数 $C_\varepsilon = R_\varepsilon(0) \asymp \varepsilon^{-1}$ 重整化后的 Wick 方程极限；该发散项在微观上抵消了粗糙梯度平方 $(\partial_x h_\varepsilon)^2$ 的发散期望。

### 14.2

(a) 对任意固定构型 $\sigma \in \Sigma_N = \{\pm 1\}^N$，因 $\sigma_i \sigma_j \in \{\pm 1\}$ 且 $(g_{ij})_{1\le i,j\le N}$ 独立服从 $\mathcal{N}(0, 1)$，有 $H_N(\sigma) = \frac{1}{\sqrt{2N}}\sum_{i,j=1}^N g_{ij}\sigma_i\sigma_j \sim \mathcal{N}(0, N/2)$。由高斯矩母函数 $\mathbb{E}[e^{\beta H_N(\sigma)}] = \exp\bigl(\frac{1}{2}\beta^2 \cdot \frac{N}{2}\bigr) = e^{N\beta^2/4}$。对全部 $2^N$ 个构型求和得

$$
\mathbb{E}[Z_N] = 2^N e^{N\beta^2/4}
  \implies F_N^{\mathrm{ann}}(\beta, 0) = \frac{1}{N}\ln\mathbb{E}[Z_N] = \ln 2 + \frac{\beta^2}{4}.
$$

若采用不含对角项的哈密顿量 $\widetilde{H}_N(\sigma) = \frac{1}{\sqrt{N}}\sum_{1\le i < j \le N} \tilde{g}_{ij}\sigma_i\sigma_j$，则 $\operatorname{Var}(\widetilde{H}_N(\sigma)) = \frac{1}{N}\binom{N}{2} = \frac{N-1}{2}$，故 $\frac{1}{N}\ln\mathbb{E}[\widetilde{Z}_N] = \ln 2 + \frac{\beta^2}{4}(1 - \frac{1}{N})$，与前者恰好相差 $-\frac{\beta^2}{4N}$。

(b) 展开二阶矩并利用双构型高斯和的方差 $\operatorname{Var}\bigl(H_N(\sigma^1) + H_N(\sigma^2)\bigr) = N(1 + R_{1,2}^2)$：

$$
\frac{\mathbb{E}[Z_N^2]}{(\mathbb{E}[Z_N])^2}
  = \frac{1}{4^N}\sum_{\sigma^1,\sigma^2\in\Sigma_N} \exp\!\left(\frac{N\beta^2}{2} R_{1,2}^2\right)
  = \mathbb{E}\!\left[\exp\!\left(\frac{\beta^2}{2} \frac{S_N^2}{N}\right)\right],
$$

其中 $S_N \coloneqq \sum_{i=1}^N \varepsilon_i$ 为独立 Rademacher 变量之和（因对称性 $R_{1,2} \stackrel{d}{=} S_N/N$）。当 $\beta < 1$ 时，由中心极限定理 $S_N/\sqrt{N} \xrightarrow{d} Z \sim \mathcal{N}(0, 1)$，且利用 Hoeffding 亚高斯尾界 ${\mathbb{P}}(|S_N| \ge t\sqrt{N}) \le 2 e^{-t^2/2}$ 可验证 $\exp(\frac{\beta^2}{2}S_N^2/N)$ 一致可积（取任意 $p \in (1, \beta^{-2})$ 均有 $\sup_N \mathbb{E}[e^{p\beta^2 S_N^2/(2N)}] < \infty$）。由此推出极限

$$
\lim_{N\to\infty}\frac{\mathbb{E}[Z_N^2]}{(\mathbb{E}[Z_N])^2}
  = \mathbb{E}\!\left[e^{\frac{1}{2}\beta^2 Z^2}\right]
  = \frac{1}{\sqrt{1 - \beta^2}} < \infty.
$$

记常数 $C_\beta \coloneqq (1-\beta^2)^{-1/2}$。由 Paley–Zygmund 不等式，对任意 $\delta \in (0, 1)$ 有 ${\mathbb{P}}(Z_N \ge \delta \mathbb{E}[Z_N]) \ge (1-\delta)^2 (\mathbb{E} Z_N)^2 / \mathbb{E}[Z_N^2] \to (1-\delta)^2 C_\beta^{-1} > 0$。另一方面，将 $\frac{1}{N}\ln Z_N$ 视为独立标准高斯变量 $(g_{ij})$ 的函数，其欧氏梯度范数平方为

$$
\sum_{i,j=1}^N \left(\frac{\partial}{\partial g_{ij}} \frac{\ln Z_N}{N}\right)^2
  = \frac{\beta^2}{2 N^3}\sum_{i,j=1}^N \langle \sigma_i\sigma_j \rangle^2
  \le \frac{\beta^2}{2 N},
$$

即 $\frac{1}{N}\ln Z_N$ 是 $L = \frac{\beta}{\sqrt{2N}}$-Lipschitz 函数。由第 4 章高斯 Lipschitz 集中不等式，${\mathbb{P}}\bigl(|\frac{1}{N}\ln Z_N - F_N| \ge \varepsilon\bigr) \le 2\exp(-N\varepsilon^2/\beta^2) \to 0$。对充分大的 $N$，该小概率事件的补集与上述具有正下界概率的事件 $\{Z_N \ge \frac{1}{2}\mathbb{E}[Z_N]\}$ 必相交，迫使 $F_N \ge F_N^{\mathrm{ann}} - \frac{\ln 2}{N} - \varepsilon$。结合 Jensen 上界 $F_N \le F_N^{\mathrm{ann}}$，立得 $\lim_{N\to\infty} F_N(\beta, 0) = \ln 2 + \frac{\beta^2}{4}$（$\beta < 1$）。

(c) 对退火自由能 $F^{\mathrm{ann}}(\beta) = \ln 2 + \frac{\beta^2}{4}$ 计算热力学熵：

$$
s_{\mathrm{ann}}(\beta) = F^{\mathrm{ann}}(\beta) - \beta\frac{\partial F^{\mathrm{ann}}}{\partial\beta}(\beta)
  = \ln 2 + \frac{\beta^2}{4} - \frac{\beta^2}{2}
  = \ln 2 - \frac{\beta^2}{4}.
$$

当 $\beta > 2\sqrt{\ln 2} \approx 1.665$ 时，$s_{\mathrm{ann}}(\beta) < 0$。然而对离散自旋系统，Gibbs 测度的香农熵满足 $s_N(\beta) = -\frac{1}{N}\mathbb{E}\sum_\sigma G_N(\sigma)\ln G_N(\sigma) \ge 0$ 恒成立。该负熵矛盾直接证明退火自由能不可能在低温区与真实淬火极限一致：低温下配分函数 $Z_N$ 的期望由指数级稀有极值无序实现主导，而非典型无序样本（事实上相变在 $\beta_c = 1$ 处即已发生）。

### 14.3

(a) 设 $X = (X_1, \dots, X_m)$ 为中心多元高斯随机向量，协方差矩阵 $C_{ab} = \mathbb{E}[X_a X_b]$，设 $f \in C^1({\mathbb{R}}^m)$ 及其梯度至多呈次指数增长。若 $C_{aa} = 0$，则 $X_a = 0$ 几乎必然且 $C_{ab} = 0$，等式两端皆为零。设 $C_{aa} > 0$，令标准高斯变量 $g \coloneqq X_a / \sqrt{C_{aa}} \sim \mathcal{N}(0, 1)$，并作正交投影分解

$$
X_b = \frac{C_{ab}}{C_{aa}} X_a + Y_b = \frac{C_{ab}}{\sqrt{C_{aa}}}\,g + Y_b \qquad (b = 1, \dots, m).
$$

直接验证协方差：$\mathbb{E}[g Y_b] = \frac{1}{\sqrt{C_{aa}}}\bigl(C_{ab} - \frac{C_{ab}}{C_{aa}} C_{aa}\bigr) = 0$。因为 $(g, Y_1, \dots, Y_m)$ 联合高斯，零协方差等价于 $g$ 与向量 $Y = (Y_1, \dots, Y_m)$ 相互独立。在给定 $Y$ 的条件下，将 $f(X) = f\bigl((C_{ab}/\sqrt{C_{aa}})\,g + Y_b\bigr)_{b=1}^m$ 视为 $g$ 的一元函数并应用一维高斯分部积分引理 $\mathbb{E}[g \psi(g)] = \mathbb{E}[\psi'(g)]$：

$$
\mathbb{E}\bigl[X_a f(X) \mid Y\bigr]
  = \sqrt{C_{aa}}\,\mathbb{E}\bigl[g f(X) \mid Y\bigr]
  = \sqrt{C_{aa}} \sum_{b=1}^m \frac{C_{ab}}{\sqrt{C_{aa}}}\,\mathbb{E}\bigl[\partial_b f(X) \mid Y\bigr].
$$

两端再取关于 $Y$ 的外层期望并消去 $\sqrt{C_{aa}}$，即得 $\mathbb{E}[X_a f(X)] = \sum_{b=1}^m C_{ab}\,\mathbb{E}[\partial_b f(X)]$。

(b) 在 SK 模型 RS 插值中，记 $X_\sigma = \beta H_N(\sigma)$，$Y_\sigma = \beta\sqrt{q}\sum_{i=1}^N z_i \sigma_i$，$U_\sigma(t) = \sqrt{t} X_\sigma + \sqrt{1-t} Y_\sigma + h\sum_{i=1}^N \sigma_i$，配分函数 $Z(t) = \sum_{\sigma\in\Sigma_N} e^{U_\sigma(t)}$ 与 Gibbs 权 $p_\sigma(t) = e^{U_\sigma(t)}/Z(t)$。对 $\varphi(t) = \frac{1}{N}\mathbb{E}\ln Z(t)$ 求导得

$$
\varphi'(t)
  = \frac{1}{2N\sqrt{t}}\sum_{\sigma} \mathbb{E}\bigl[X_\sigma p_\sigma(t)\bigr]
  - \frac{1}{2N\sqrt{1-t}}\sum_{\sigma} \mathbb{E}\bigl[Y_\sigma p_\sigma(t)\bigr].
$$

计算两者的协方差矩阵：

$$
C^X_{\sigma^1, \sigma^2} = \frac{\beta^2}{2N}\sum_{i,j=1}^N \sigma_i^1\sigma_i^2 \sigma_j^1\sigma_j^2 = \frac{N\beta^2}{2} R_{1,2}^2, \qquad
  C^Y_{\sigma^1, \sigma^2} = \beta^2 q \sum_{i=1}^N \sigma_i^1\sigma_i^2 = N\beta^2 q R_{1,2}.
$$

应用 (a) 中多元高斯分部积分公式及偏导 $\partial_{X_\tau} p_\sigma(t) = \sqrt{t}(\delta_{\sigma\tau} p_\sigma - p_\sigma p_\tau)$、$\partial_{Y_\tau} p_\sigma(t) = \sqrt{1-t}(\delta_{\sigma\tau} p_\sigma - p_\sigma p_\tau)$，并将对角项 $R_{1,1} = 1$ 代入：

$$
\begin{aligned}
\varphi'(t)
  &= \frac{1}{2N}\mathbb{E}\bigl\langle C^X_{1,1} - C^X_{1,2} - C^Y_{1,1} + C^Y_{1,2} \bigr\rangle_t \\
  &= \frac{\beta^2}{4}\mathbb{E}\bigl\langle (1 - R_{1,2}^2) - 2q(1 - R_{1,2}) \bigr\rangle_t \\
  &= \frac{\beta^2}{4}(1 - 2q + q^2) - \frac{\beta^2}{4}\mathbb{E}\bigl\langle R_{1,2}^2 - 2q R_{1,2} + q^2 \bigr\rangle_t \\
  &= \frac{\beta^2}{4}(1 - q)^2 - \frac{\beta^2}{4}\mathbb{E}\bigl\langle (R_{1,2} - q)^2 \bigr\rangle_t,
\end{aligned}
$$

恰为 (14.20)。

### 14.4

(a) 设 $(u_j)_{j\ge 1}$ 为 $(0, \infty)$ 上强度测度 $\mu(\mathrm{d} x) = m x^{-1-m}\,\mathrm{d} x$（$m\in(0,1)$）的 Poisson 点过程，总和 $S \coloneqq \sum_{j\ge 1} u_j$。先由 Campbell 指数公式计算 Laplace 变换：

$$
\mathbb{E}\bigl[e^{-t S}\bigr]
  = \exp\!\left(-\int_0^\infty (1 - e^{-tx})\, m x^{-1-m}\,\mathrm{d} x\right)
  = \exp\!\bigl(-c_m t^m\bigr),
$$

其中经分部积分得 $c_m = m\int_0^\infty (1 - e^{-y}) y^{-1-m}\,\mathrm{d} y = \Gamma(1-m)$。更一般地，对任意实数 $p \in [0, m)$，利用恒等式 $S^{p-2} = \frac{1}{\Gamma(2-p)}\int_0^\infty t^{1-p} e^{-t S}\,\mathrm{d} t$、$S^{p-1} = \frac{1}{\Gamma(1-p)}\int_0^\infty t^{-p} e^{-t S}\,\mathrm{d} t$ 以及 Poisson 点过程的 Mecke 公式 $\mathbb{E}[\sum_j f(u_j, S)] = \int_0^\infty \mathbb{E}[f(x, x+S)]\,\mu(\mathrm{d} x)$，分别计算分子与分母：

$$
\begin{aligned}
\mathbb{E}\Bigl[S^{p-2}\sum_{j\ge 1} u_j^2\Bigr]
  &= \frac{m}{\Gamma(2-p)}\int_0^\infty t^{1-p} e^{-c_m t^m} \left(\int_0^\infty x^{1-m} e^{-tx}\,\mathrm{d} x\right)\mathrm{d} t \\
  &= \frac{m\,\Gamma(2-m)}{\Gamma(2-p)}\int_0^\infty t^{m-p-1} e^{-c_m t^m}\,\mathrm{d} t, \\
  \mathbb{E}[S^p] = \mathbb{E}\Bigl[S^{p-1}\sum_{j\ge 1} u_j\Bigr]
  &= \frac{m}{\Gamma(1-p)}\int_0^\infty t^{-p} e^{-c_m t^m} \left(\int_0^\infty x^{-m} e^{-tx}\,\mathrm{d} x\right)\mathrm{d} t \\
  &= \frac{m\,\Gamma(1-m)}{\Gamma(1-p)}\int_0^\infty t^{m-p-1} e^{-c_m t^m}\,\mathrm{d} t.
\end{aligned}
$$

因为 $p < m$，外层积分 $\int_0^\infty t^{m-p-1} e^{-c_m t^m}\,\mathrm{d} t < \infty$ 在两式中完全相同，相除直接消去并利用 $\Gamma(2-a) = (1-a)\Gamma(1-a)$ 得

$$
\frac{\mathbb{E}\bigl[S^p \sum_{j\ge 1} w_j^2\bigr]}{\mathbb{E}[S^p]}
  = \frac{\Gamma(2-m)/\Gamma(2-p)}{\Gamma(1-m)/\Gamma(1-p)}
  = \frac{1 - m}{1 - p} \qquad \bigl(\forall p \in [0, m)\bigr). \tag{0.1}
$$

取 $p = 0$ 即证 $\mathbb{E}\sum_{j\ge 1} w_j^2 = 1 - m$。

(b) 固定深度 $r \in \{1, \dots, k\}$，将深度 $r$ 节点 $\gamma = (\alpha_1, \dots, \alpha_r) \in {\mathbb{N}}^r$ 下的子树总未归一化权记为 $Y_\gamma \coloneqq u_{\alpha_1}\cdots u_{\alpha_1,\dots,\alpha_r} Z_\gamma$，其中 $Z_\gamma$ 为 $\gamma$ 下方 $(k-r)$ 层子树的未归一化总权（$r=k$ 时 $Z_\gamma \equiv 1$），总和 $S \coloneqq \sum_{\gamma \in {\mathbb{N}}^r} Y_\gamma$，则两独立叶的公共前缀深度满足 ${\mathbb{P}}(\alpha^1 \wedge \alpha^2 \ge r) = \mathbb{E}\sum_{\gamma \in {\mathbb{N}}^r} (Y_\gamma / S)^2$。先注意到对任意独立正标记 $Z_j$（满足 $\mathbb{E}[Z_j^m] < \infty$），标记点过程 $(u_j Z_j)_{j\ge 1}$ 仍是强度为 $\mathbb{E}[Z^m] m y^{-1-m}\,\mathrm{d} y$ 的 Poisson 点过程，因此只需对深度 $r$ 处的点过程吸收独立标记 $Z_\gamma$（由于 $m_r < m_{r+1}$，子树总权满足 $\mathbb{E}[Z_\gamma^{m_r}] < \infty$），即可在不失一般性的前提下直接对层数 $r$ 归纳证明：对一切 $p \in [0, m_1)$ 均有

$$
\frac{\mathbb{E}\bigl[S^p \sum_{\gamma \in {\mathbb{N}}^r} (Y_\gamma / S)^2\bigr]}{\mathbb{E}[S^p]} = \frac{1 - m_r}{1 - p}.
$$

当 $r = 1$ 时由 (0.1) 成立。设对 $r - 1$ 成立，对 $r$ 层树将第一层分离写为 $S = \sum_{j\ge 1} u_j S_j$ 与 $Y_{j,\beta} = u_j Y_\beta^{(j)}$（$\beta \in {\mathbb{N}}^{r-1}$），其中 $(u_j)$ 具有指数 $m_1$，而 $(S_j, Y^{(j)})$ 为独立同分布的 $(r-1)$ 层级联（参数 $m_2 < \dots < m_r$）。对任意 $p \in [0, m_1)$，再次对第一层点过程 $(u_j)$ 使用 Mecke 公式并在内层作代换 $y = tx$：

$$
\begin{aligned}
\mathbb{E}\Bigl[S^{p-2}\sum_{j,\beta} u_j^2 (Y_\beta^{(j)})^2\Bigr]
  &= \frac{m_1 \Gamma(2-m_1)}{\Gamma(2-p)}\,\mathbb{E}\Bigl[S_1^{m_1-2}\sum_\beta (Y_\beta^{(1)})^2\Bigr]
     \int_0^\infty t^{m_1-p-1}\mathbb{E}[e^{-tS}]\,\mathrm{d} t, \\
  \mathbb{E}[S^p] = \mathbb{E}\Bigl[S^{p-1}\sum_j u_j S_j\Bigr]
  &= \frac{m_1 \Gamma(1-m_1)}{\Gamma(1-p)}\,\mathbb{E}[S_1^{m_1}]
     \int_0^\infty t^{m_1-p-1}\mathbb{E}[e^{-tS}]\,\mathrm{d} t.
\end{aligned}
$$

两式相除消去相同外层积分，并对 $(r-1)$ 层子树调用归纳假设（取 $p' = m_1 \in (0, m_2)$）：

$$
\frac{\mathbb{E}\bigl[S^p \sum_{\gamma\in{\mathbb{N}}^r} (Y_\gamma / S)^2\bigr]}{\mathbb{E}[S^p]}
  = \frac{1 - m_1}{1 - p}\cdot \frac{\mathbb{E}\bigl[S_1^{m_1}\sum_\beta (Y_\beta^{(1)}/S_1)^2\bigr]}{\mathbb{E}[S_1^{m_1}]}
  = \frac{1 - m_1}{1 - p}\cdot \frac{1 - m_r}{1 - m_1}
  = \frac{1 - m_r}{1 - p}.
$$

归纳完成。取 $p = 0$ 得 ${\mathbb{P}}(\alpha^1 \wedge \alpha^2 \ge r) = 1 - m_r$（$1 \le r \le k$），连同边界 ${\mathbb{P}}(\alpha^1 \wedge \alpha^2 \ge 0) = 1 = 1 - m_0$ 与 ${\mathbb{P}}(\alpha^1 \wedge \alpha^2 \ge k+1) = 0 = 1 - m_{k+1}$ 相邻作差，立得

$$
{\mathbb{P}}(\alpha^1 \wedge \alpha^2 = \ell)
  = (1 - m_\ell) - (1 - m_{\ell+1})
  = m_{\ell+1} - m_\ell \qquad (0 \le \ell \le k).
$$

因此两独立复本的树状重叠 $q_{\alpha^1\wedge\alpha^2}$ 精确服从台阶分布 $\zeta = \sum_{\ell=0}^k (m_{\ell+1} - m_\ell)\delta_{q_\ell}$。

### 14.5

(a) 固定 $q = q_{\mathrm{RS}} \in (0, 1)$ 与 $m \in (0, 1)$，取足够小的 $\varepsilon > 0$ 使 $q_0 = q - (1-m)\varepsilon > 0$ 且 $q_1 = q + m\varepsilon < 1$（注意 $q_1 - q_0 = \varepsilon$）。对于 SK 模型（$\xi(s) = \frac{\beta^2}{2} s^2$），由定理 14.13 中的 (14.26) 写出 $1$-RSB 泛函：

$$
\mathcal{P}_{1\text{-RSB}}(q_0, q_1; m)
  = \ln 2 + \mathbb{E}_{z_0}\!\left[\frac{1}{m}\ln \mathbb{E}_{z_1}\cosh^m\bigl(Y_0 + \sigma z_1\bigr)\right]
  + \frac{\beta^2}{4}\Bigl[(1 - q_1)^2 - m(q_1^2 - q_0^2)\Bigr],
$$

其中 $Y_0 \coloneqq h + \beta\sqrt{q_0}\,z_0$，$\sigma \coloneqq \beta\sqrt{\varepsilon}$，$z_0, z_1$ 独立服从 $\mathcal{N}(0, 1)$。记 $g(y) \coloneqq \ln\cosh y$，其前四阶导数以 $t \coloneqq \tanh y$ 表示为

$$
g' = t, \quad g'' = 1 - t^2, \quad g''' = -2t(1-t^2), \quad g^{(4)} = -2(1-t^2)(1-3t^2).
$$

先计算二次罚项之差：由 $(1-q_1)^2 - m(q_1^2 - q_0^2) = 1 - 2(q+m\varepsilon) + (1-m)(q+m\varepsilon)^2 + m(q-(1-m)\varepsilon)^2 = (1-q)^2 - 2m\varepsilon + m(1-m)\varepsilon^2$，得

$$
\Delta_{\mathrm{pen}} = -\frac{m\beta^2}{2}\varepsilon + \frac{m(1-m)\beta^2}{4}\varepsilon^2. \tag{0.2}
$$

再对内层累积量生成函数作关于 $\sigma^2 = \beta^2\varepsilon$ 的四阶展开。记 $\Delta \coloneqq g(Y_0 + \sigma z_1) - g(Y_0) = g'\sigma z_1 + \frac{1}{2}g''\sigma^2 z_1^2 + \frac{1}{6}g'''\sigma^3 z_1^3 + \frac{1}{24}g^{(4)}\sigma^4 z_1^4 + O(\sigma^5)$（各导数在 $Y_0$ 处取值，因 $g^{(r)}$ 一致有界，余项关于 $Y_0$ 一致受控）。利用 $\mathbb{E}[z_1^2] = 1, \mathbb{E}[z_1^4] = 3$ 及高斯变量四阶累积量为零（$\kappa_4(g'\sigma z_1) = 0$）：

$$
\begin{aligned}
\mathbb{E}_{z_1}[\Delta] &= \frac{1}{2}g''\sigma^2 + \frac{1}{8}g^{(4)}\sigma^4 + O(\sigma^6), \\
  \operatorname{Var}_{z_1}(\Delta) &= (g')^2\sigma^2 + \left(\frac{1}{2}(g'')^2 + g' g'''\right)\sigma^4 + O(\sigma^6), \\
  \kappa_3(\Delta) &= \mathbb{E}_{z_1}\bigl[(\Delta - \mathbb{E}\Delta)^3\bigr] = 3(g')^2 g'' \sigma^4 + O(\sigma^6).
\end{aligned}
$$

代入 $\frac{1}{m}\ln\mathbb{E}_{z_1}[e^{m\Delta}] = \mathbb{E}[\Delta] + \frac{m}{2}\operatorname{Var}(\Delta) + \frac{m^2}{6}\kappa_3(\Delta) + O(\sigma^6)$，并对 $z_0$ 取期望。为将 $Y_0 = h + \beta\sqrt{q - (1-m)\varepsilon}\,z_0$ 统一归约至 $Y_q \coloneqq h + \beta\sqrt{q}\,z$，利用热半群展开 $\mathbb{E}[F(Y_0)] = \mathbb{E}[F(Y_q)] - \frac{\beta^2}{2}(1-m)\varepsilon\,\mathbb{E}[F''(Y_q)] + \frac{\beta^4}{8}(1-m)^2\varepsilon^2\,\mathbb{E}[F^{(4)}(Y_q)] + O(\varepsilon^3)$，记所有期望均在 $Y_q$ 处取值：

- **$O(\varepsilon)$ 项**：来自 $\mathbb{E}[g(Y_0)] - \mathbb{E}[g(Y_q)]$、$\mathbb{E}[\Delta]$ 与 $\frac{m}{2}\operatorname{Var}(\Delta)$ 的贡献之和为

$$
\frac{\beta^2\varepsilon}{2}\Bigl(-(1-m)\mathbb{E}[g''] + \mathbb{E}[g''] + m\mathbb{E}[(g')^2]\Bigr)
    = \frac{m\beta^2\varepsilon}{2}\mathbb{E}\bigl[g'' + (g')^2\bigr]
    = \frac{m\beta^2\varepsilon}{2},
$$

  因为 $g'' + (g')^2 = (1-t^2) + t^2 \equiv 1$；该项与 (0.2) 中的 $-\frac{m\beta^2}{2}\varepsilon$ 精确相消。
- **$O(\varepsilon^2)$ 项**：合并 $\beta^4\varepsilon^2$ 的全部系数（注意 $((g')^2)'' = 2(g'')^2 + 2g'g'''$）：

$$
\begin{aligned}
&\left(\frac{(1-m)^2}{8} - \frac{1-m}{4} + \frac{1}{8}\right)\mathbb{E}[g^{(4)}]
    - \frac{m(1-m)}{2}\mathbb{E}\bigl[(g'')^2 + g'g'''\bigr] \\
    &\qquad + \frac{m}{4}\mathbb{E}[(g'')^2] + \frac{m}{2}\mathbb{E}[g'g'''] + \frac{m^2}{2}\mathbb{E}[(g')^2 g''] \\
    &= \frac{m^2}{4}\mathbb{E}\!\left[\frac{1}{2}g^{(4)} + 2(g'')^2 + 2g'g''' + 2(g')^2 g''\right]
    - \frac{m}{4}\mathbb{E}[(g'')^2].
\end{aligned}
$$

  直接代入 $g', g'', g''', g^{(4)}$ 的 $t$ 表达式检验方括号内的代数恒等式：

$$
\frac{1}{2}g^{(4)} + 2(g'')^2 + 2g'g''' + 2(g')^2 g''
    = (1-t^2)\bigl(-(1-3t^2) + 2(1-t^2) - 4t^2 + 2t^2\bigr)
    = (1-t^2)^2 = (g'')^2.
$$

  故 $O(\varepsilon^2)$ 项精确化简为 $\bigl(\frac{m^2}{4} - \frac{m}{4}\bigr)\beta^4\varepsilon^2\mathbb{E}[(g'')^2] = -\frac{m(1-m)\beta^4}{4}\varepsilon^2\mathbb{E}[\operatorname{sech}^4(Y_q)]$。

与 (0.2) 的二次项相加，即证得精确渐近展开

$$
\mathcal{P}_{1\text{-RSB}}(q_0, q_1; m) - \mathcal{P}_{\mathrm{RS}}(q)
  = \frac{m(1-m)\beta^2}{4}\,\varepsilon^2\Bigl(1 - \beta^2\,\mathbb{E}\bigl[\operatorname{sech}^4(h + \beta\sqrt{q}\,z)\bigr]\Bigr) + O(\varepsilon^3).
$$

(b) 由于 $(\beta, h)$ 位于 AT 线以下，因子 $1 - \beta^2\mathbb{E}[\operatorname{sech}^4(Y_q)] < 0$，故固定 $m_1 \in (0, 1)$ 并取充分小的 $\varepsilon > 0$，即有严格不等式

$$
\mathcal{P}_{1\text{-RSB}}(q_0, q_1; m_1) < \mathcal{P}_{\mathrm{RS}}(q_{\mathrm{RS}}) = \inf_{s \in [0, 1]} \mathcal{P}_{\mathrm{RS}}(s)
$$

（且 $0 < q_0 < q_1 < 1$）。任取 $m_2 \in (m_1, 1)$ 与 $q_2 \in (q_1, 1)$，考察严格非退化的 $2$-RSB 泛函 $\mathcal{P}_{2\text{-RSB}}(q_0, q_1, q_2; m_1, m_2)$。由 (14.26)，内层函数 $X_2(x; q_2) = \frac{1}{m_2}\ln\mathbb{E}_z[\cosh^{m_2}(x + \beta\sqrt{q_2 - q_1}\,z)] + \ln 2$ 满足一致增长控制 $|X_2(x; q_2)| \le |x| + \ln 2 + \frac{1}{2}\beta^2$，且当 $q_2 \downarrow q_1$ 时逐点收敛于 $\ln(2\cosh x)$。连续两次应用控制收敛定理即得

$$
\lim_{q_2 \downarrow q_1} \mathcal{P}_{2\text{-RSB}}(q_0, q_1, q_2; m_1, m_2)
  = \mathcal{P}_{1\text{-RSB}}(q_0, q_1; m_1) < \inf_{s \in [0, 1]} \mathcal{P}_{\mathrm{RS}}(s).
$$

因此只要取 $q_2 > q_1$ 充分靠近 $q_1$，便获得满足 $0 < q_0 < q_1 < q_2 < 1$ 与 $0 < m_1 < m_2 < 1$ 的严格 $2$-RSB 参数，使 $2$-RSB 高斯插值上界严格优于 RS 自由能上界。

### 14.6

在二维指数 LPP 中，沿反对角线 $(N-u, N+u)$ 减去确定性极限形状 $(\sqrt{N-u}+\sqrt{N+u})^2$ 并除以纵向标度 $2^{4/3} N^{1/3}$ 后，剖面 $h_N(u)$ 应按横向标度 $\sigma_x(N) = 2^{2/3} N^{2/3}$ 收敛至平稳 Airy$_2$ 过程 $\mathcal{A}_2(\tau)$（$\tau = u / \sigma_x(N)$）。以下自包含程序利用反对角波前向量化分别对 $N = 50$ 与 $N = 200$ 抽样 $450$ 组独立实现，对比 KPZ 标度 $N^{2/3}$ 塌缩、扩散标度 $N^{1/2}$ 漂移以及小间距增量方差比 $\operatorname{Var}(h_N(\Delta u) - h_N(0)) / (2|\Delta\tau|)$：

```python
import numpy as np

rng = np.random.default_rng(1406)

def lpp_antidiag(n_sz, m_rep, u_max, gen):
    # 沿反对角线推进并提取 L(n-u, n+u) 剖面
    g_sz = n_sz + u_max
    dp = gen.exponential(1.0, size=(m_rep, 1))
    s_tgt = 2 * n_sz - 2
    for s in range(1, s_tgt + 1):
        i_lo = max(0, s - g_sz + 1)
        i_hi = min(g_sz - 1, s)
        k = i_hi - i_lo + 1
        w = gen.exponential(1.0, size=(m_rep, k))
        if s < g_sz:
            nxt = np.empty((m_rep, k), dtype=np.float64)
            nxt[:, 0] = dp[:, 0] + w[:, 0]
            nxt[:, -1] = dp[:, -1] + w[:, -1]
            if k > 2:
                nxt[:, 1:-1] = (
                    np.maximum(dp[:, :-1], dp[:, 1:])
                    + w[:, 1:-1]
                )
        else:
            nxt = np.maximum(dp[:, :-1], dp[:, 1:]) + w
        dp = nxt
    i_lo = max(0, s_tgt - g_sz + 1)
    us = np.arange(-u_max, u_max + 1)
    idx = (n_sz - 1 - us) - i_lo
    return us, dp[:, idx]

m_rep = 450
taus = [0.15, 0.5, 1.0, 1.5]
corrs_kpz, corrs_diff = {}, {}
for n_sz in (50, 200):
    sc_x = (2.0 ** (2.0 / 3.0)) * (n_sz ** (2.0 / 3.0))
    sc_h = (2.0 ** (4.0 / 3.0)) * (n_sz ** (1.0 / 3.0))
    u_max = int(round(2.0 * sc_x))
    us, l_ad = lpp_antidiag(n_sz, m_rep, u_max, rng)
    shape = (np.sqrt(n_sz - us) + np.sqrt(n_sz + us)) ** 2
    h_res = (l_ad - shape[None, :]) / sc_h
    c0 = h_res[:, u_max]
    c_kpz, ivar = [], []
    for tau in taus:
        du = int(round(tau * sc_x))
        cu = h_res[:, u_max + du]
        c_kpz.append(float(np.corrcoef(c0, cu)[0, 1]))
        ivar.append(float(np.var(cu - c0)) / (2.0 * du / sc_x))
    # 对照扩散标度下偏移 3 倍根号 N 时的相关系数
    du_d = int(round(3.0 * np.sqrt(n_sz)))
    c_d = float(np.corrcoef(c0, h_res[:, u_max + du_d])[0, 1])
    corrs_kpz[n_sz] = c_kpz
    corrs_diff[n_sz] = c_d
    print(f"N={n_sz:3d} sc_x={sc_x:4.1f} "
          f"corr={np.round(c_kpz, 3).tolist()}")
    print(f"  loc_BM={np.round(ivar, 3).tolist()} "
          f"diff_c={c_d:.3f}")

max_gap = max(
    abs(a - b) for a, b in zip(corrs_kpz[50], corrs_kpz[200])
)
assert max_gap < 0.08
assert corrs_diff[200] > corrs_diff[50] + 0.08
assert 0.72 < corrs_kpz[200][0] < 0.94
assert corrs_kpz[200][-1] < 0.35
print(f"KPZ collapse max_gap={max_gap:.3f} (PASS)")
```

**实际运行输出与解读**：

```text
N= 50 sc_x=21.5 corr=[0.845, 0.621, 0.327, 0.237]
  loc_BM=[0.81, 0.534, 0.467, 0.376] diff_c=0.333
N=200 sc_x=54.3 corr=[0.845, 0.578, 0.393, 0.164]
  loc_BM=[0.813, 0.609, 0.449, 0.461] diff_c=0.492
KPZ collapse max_gap=0.073 (PASS)
```

实验结果清晰验证了 Airy$_2$ 过程的 $t^{2/3}$ 空间关联标度律：(1) 当尺寸由 $N=50$ 增大四倍至 $N=200$ 时，横向 KPZ 特征尺度由 $21.5$ 增长至 $54.3$，但在无量纲坐标 $\tau \in \{0.15, 0.5, 1.0, 1.5\}$ 下两条空间自相关曲线高度塌缩（最大偏差仅 $0.073$，在 $\tau=0.15$ 处均为 $0.845$）；(2) 作为反照，若按扩散标度 $\Delta u = 3\sqrt{N}$ 固定偏移，相关系数由 $0.333$ 显著抬升至 $0.492$，与上述两条曲线靠拢的情形不同；(3) 在最小间距 $\tau = 0.15$ 处，增量方差比 $\operatorname{Var}(h_N(\Delta u)-h_N(0))/(2\Delta\tau)$ 在两尺寸上稳定于 $0.810$ 与 $0.813$，均比更大间距处接近布朗极限值 $1$。有限组方差数据只能检验这一趋势。

## 第 15 章\quad因果推断：潜在结果框架、结构因果图与不变预测

### 15.1

构造总样本量 $N=1000$ 的二元变量 $(Z,A,Y)\in\{0,1\}^3$ 列联表（分层概率 ${\mathbb{P}}(Z=0)={\mathbb{P}}(Z=1)=0.5$）：

- **分层 $Z=0$（共 $500$ 人）**：处理组 $A=1$ 共 $100$ 人，其中 $Y=1$ 有 $90$ 人，故 ${\mathbb{P}}(Y=1\mid A=1,Z=0)=0.90$；对照组 $A=0$ 共 $400$ 人，其中 $Y=1$ 有 $320$ 人，故 ${\mathbb{P}}(Y=1\mid A=0,Z=0)=0.80$。该层条件风险差为 $0.90 - 0.80 = +0.10$。
- **分层 $Z=1$（共 $500$ 人）**：处理组 $A=1$ 共 $400$ 人，其中 $Y=1$ 有 $200$ 人，故 ${\mathbb{P}}(Y=1\mid A=1,Z=1)=0.50$；对照组 $A=0$ 共 $100$ 人，其中 $Y=1$ 有 $40$ 人，故 ${\mathbb{P}}(Y=1\mid A=0,Z=1)=0.40$。该层条件风险差亦为 $0.50 - 0.40 = +0.10$。

合并两层计算总体边际概率：处理组 $A=1$ 共 $500$ 人，共有 $90+200=290$ 人取得 $Y=1$，故 ${\mathbb{P}}(Y=1\mid A=1) = 290/500 = 0.58$；对照组 $A=0$ 共 $500$ 人，共有 $320+40=360$ 人取得 $Y=1$，故 ${\mathbb{P}}(Y=1\mid A=0) = 360/500 = 0.72$。总体边际风险差为 $0.58 - 0.72 = -0.14 < 0$，与两层内部的 $+0.10$ 方向严格相反，构成辛普森悖论。

依据因果图的不同，同一张列联表对应截然不同的真实平均处理效应：

1. **(a) 混杂图（$Z\to A, Z\to Y, A\to Y$）**：$Z$ 不是 $A$ 的后代且阻断唯一后门路径 $A\leftarrow Z\to Y$，满足定理 15.8 的后门准则。由后门调整公式 (15.12) 得

$$
\begin{aligned}
\mathrm{ATE}
    &= \sum_{z\in\{0,1\}} \bigl({\mathbb{P}}(Y=1\mid A=1,Z=z) - {\mathbb{P}}(Y=1\mid A=0,Z=z)\bigr){\mathbb{P}}(Z=z) \\
    &= 0.5\times 0.10 + 0.5\times 0.10 = +0.10.
\end{aligned}
$$

  处理具有净正向因果效应 $+0.10$；边际差之所以呈负值，是因为 $Z=1$（例如重症患者）更易被分配到处理组（${\mathbb{P}}(Z=1\mid A=1)=0.80$ vs ${\mathbb{P}}(Z=1\mid A=0)=0.20$）且基础恢复率低 $0.40$，从而产生了 $-0.24$ 的混杂偏倚。
2. **(b) 中介图（$A\to Z\to Y, A\to Y$）**：此时 $A$ 到 $Y$ 不存在任何后门路径（空集 $\varnothing$ 即为有效后门集），而 $Z$ 是 $A$ 的后代中介变量，若对 $Z$ 分层会错误截断经由 $A\to Z\to Y$ 的间接通路。因此真实总平均处理效应恰为未调整的边际风险差：

$$
\mathrm{ATE}
    = {\mathbb{P}}(Y=1\mid A=1) - {\mathbb{P}}(Y=1\mid A=0)
    = 0.58 - 0.72 = -0.14.
$$

  从机制分解看，尽管在固定 $Z$ 时处理的直接效应为 $+0.10$，但处理使不良中介状态 $Z=1$ 的概率净增加 $0.80 - 0.20 = 0.60$，后者又使恢复概率下降 $0.40$，导致间接负效应为 $-0.60\times 0.40 = -0.24$，总效应为 $+0.10 - 0.24 = -0.14$。

### 15.2

将 AIPW 影响得分拆分为处理组部分与对照组部分之差：

$$
\psi_1(W;\widetilde\mu_1,\widetilde e) \coloneqq \widetilde\mu_1(X) + \frac{A\bigl(Y - \widetilde\mu_1(X)\bigr)}{\widetilde e(X)},
  \quad
  \psi_0(W;\widetilde\mu_0,\widetilde e) \coloneqq \widetilde\mu_0(X) + \frac{(1-A)\bigl(Y - \widetilde\mu_0(X)\bigr)}{1 - \widetilde e(X)}.
$$

由一致性 $AY = AY(1)$ 与条件可忽略性 $Y(1)\perp A\mid X$，先对给定 $X$ 取条件期望：

$$
\begin{aligned}
\mathbb{E}\bigl[\psi_1(W;\widetilde\mu_1,\widetilde e) \mid X\bigr]
  &= \widetilde\mu_1(X) + \frac{\mathbb{E}[A(Y(1) - \widetilde\mu_1(X))\mid X]}{\widetilde e(X)} \\
  &= \widetilde\mu_1(X) + \frac{\mathbb{E}[A\mid X]\,\bigl(\mathbb{E}[Y(1)\mid X] - \widetilde\mu_1(X)\bigr)}{\widetilde e(X)} \\
  &= \widetilde\mu_1(X) + \frac{e(X)}{\widetilde e(X)}\bigl(\mu_1(X) - \widetilde\mu_1(X)\bigr),
\end{aligned}
$$

其中用到 $\mu_1(X)=\mathbb{E}[Y\mid A=1,X]=\mathbb{E}[Y(1)\mid X]$。两端减去 $\mu_1(X)$ 并合并同类项：

$$
\mathbb{E}\bigl[\psi_1(W;\widetilde\mu_1,\widetilde e) - \mu_1(X) \mid X\bigr]
  = \left(1 - \frac{e(X)}{\widetilde e(X)}\right)\bigl(\widetilde\mu_1(X) - \mu_1(X)\bigr)
  = \frac{\widetilde e(X) - e(X)}{\widetilde e(X)}\bigl(\widetilde\mu_1(X) - \mu_1(X)\bigr).
$$

类似地，由 $(1-A)Y = (1-A)Y(0)$、$\mathbb{E}[1-A\mid X]=1-e(X)$ 与 $\mathbb{E}[Y(0)\mid X]=\mu_0(X)$，对 $\psi_0$ 得

$$
\begin{aligned}
\mathbb{E}\bigl[\psi_0(W;\widetilde\mu_0,\widetilde e) - \mu_0(X) \mid X\bigr]
  &= \left(1 - \frac{1 - e(X)}{1 - \widetilde e(X)}\right)\bigl(\widetilde\mu_0(X) - \mu_0(X)\bigr) \\
  &= -\frac{\widetilde e(X) - e(X)}{1 - \widetilde e(X)}\bigl(\widetilde\mu_0(X) - \mu_0(X)\bigr).
\end{aligned}
$$

因 $\tau = \mathbb{E}[\mu_1(X) - \mu_0(X)]$，将上述两式相减并对 $X$ 取全期望即得精确乘积恒等式 (15.6)：

$$
\mathbb{E}\bigl[\psi_{\mathrm{AIPW}}(W;\widetilde\mu,\widetilde e)\bigr] - \tau
  = \mathbb{E}\!\left[\frac{\widetilde e(X)-e(X)}{\widetilde e(X)}\bigl(\widetilde\mu_1(X)-\mu_1(X)\bigr)\right]
    + \mathbb{E}\!\left[\frac{\widetilde e(X)-e(X)}{1-\widetilde e(X)}\bigl(\widetilde\mu_0(X)-\mu_0(X)\bigr)\right].
$$

只要结果模型正确（$\widetilde\mu_1=\mu_1$ 且 $\widetilde\mu_0=\mu_0$ a.s.）或倾向得分模型正确（$\widetilde e=e$ a.s.），两个乘积便都几乎处处为零。只有两类模型同时误设时才可能产生偏差，偏差的大小与方向由上式中两个加权乘积的期望之和决定。

### 15.3

(a) 在含隐变量 $U$ 的全图 Markov 分解 $p(u,x,m,y) = p(u)\,p(x\mid u)\,p(m\mid x)\,p(y\mid m, u)$ 中，施加干预 $\mathrm{do}(X=x)$ 即删去因子 $p(x\mid u)$ 并将 $X$ 固定为 $x$，按截断因子分解 (15.11) 对 $(u,m)$ 求和得

$$
p\bigl(y\mid\mathrm{do}(x)\bigr)
  = \sum_m p(m\mid x) \sum_u p(y\mid m, u)\,p(u). \tag{0.3}
$$

核心目标是用纯观测分布表达 $\sum_u p(y\mid m, u)\,p(u)$。在观测分布中，先对任意 $(x', m)$ 计算 $p(y\mid m, x')$：利用图中 $Y\perp X\mid (M, U)$（由因子分解知 $p(y\mid m, x', u) = p(y\mid m, u)$）与 $M\perp U\mid X$（由 $p(m\mid x', u) = p(m\mid x')$ 推出 $p(u\mid m, x') = p(u\mid x')$）：

$$
p(y\mid m, x')
  = \sum_u p(y\mid m, x', u)\,p(u\mid m, x')
  = \sum_u p(y\mid m, u)\,p(u\mid x').
$$

两端同乘观测边际概率 $p(x')$ 并对所有 $x'$ 求和，再利用全概率公式 $\sum_{x'} p(u\mid x')p(x') = p(u)$：

$$
\sum_{x'} p(y\mid m, x')\,p(x')
  = \sum_u p(y\mid m, u)\sum_{x'} p(u\mid x')\,p(x')
  = \sum_u p(y\mid m, u)\,p(u).
$$

将此恒等式代回 (0.3)，立即得到前门调整公式

$$
p\bigl(y\mid\mathrm{do}(x)\bigr)
  = \sum_m p(m\mid x)\sum_{x'} p(y\mid m, x')\,p(x').
$$

(b) 若额外添加直接有向边 $X\to Y$，则全图因子分解中 $p(y\mid m, u)$ 变为 $p(y\mid x, m, u)$，从而干预分布变为

$$
p\bigl(y\mid\mathrm{do}(x)\bigr) = \sum_m p(m\mid x)\sum_u p(y\mid x, m, u)\,p(u),
$$

而上述推导中 $p(y\mid m, x', u) = p(y\mid m, u)$ 的条件独立性中断：现在对 $x'$ 加权平均得到 $\sum_{x',u} p(y\mid x', m, u)\,p(u, x')$，其中 $x'$ 同时耦合了 $u$ 与直接路径 $X\to Y$，无法分离出固定为 $x$ 的 $p(y\mid x, m, u)$ 与边际 $p(u)$ 之积。事实上，此时子图 $X\to Y$ 与 $X\leftarrow U\to Y$ 构成弓形图树篱障碍（例 15.11），干预分布 $p(y\mid\mathrm{do}(x))$ 非参数不可识别。

### 15.4

(a) 因 $Z\in\{0,1\}$ 为二元随机变量，第一阶段条件期望 $\widehat A \coloneqq \mathbb{E}[A\mid Z]$ 必为 $Z$ 的严格仿射函数：

$$
\widehat A = \alpha_0 + \alpha_1 Z,
  \qquad
  \alpha_0 = \mathbb{E}[A\mid Z=0], \quad
  \alpha_1 = \mathbb{E}[A\mid Z=1] - \mathbb{E}[A\mid Z=0].
$$

由相关性条件知 $\alpha_1 \neq 0$。直接计算 2SLS 总体斜率：

$$
\tau_{\mathrm{2SLS}}
  = \frac{\operatorname{Cov}(\widehat A, Y)}{\operatorname{Var}(\widehat A)}
  = \frac{\operatorname{Cov}(\alpha_0 + \alpha_1 Z, Y)}{\operatorname{Var}(\alpha_0 + \alpha_1 Z)}
  = \frac{\alpha_1 \operatorname{Cov}(Z, Y)}{\alpha_1^2 \operatorname{Var}(Z)}
  = \frac{\operatorname{Cov}(Z, Y)}{\alpha_1 \operatorname{Var}(Z)}.
$$

又因对任意随机变量 $W$ 与二元 $Z$（记 $q={\mathbb{P}}(Z=1)\in(0,1)$），有 $\operatorname{Var}(Z)=q(1-q)$ 且 $\operatorname{Cov}(Z, W) = \mathbb{E}[ZW] - q\mathbb{E}[W] = q(1-q)\bigl(\mathbb{E}[W\mid Z=1] - \mathbb{E}[W\mid Z=0]\bigr)$，代入上式立得

$$
\tau_{\mathrm{2SLS}}
  = \frac{q(1-q)\bigl(\mathbb{E}[Y\mid Z=1] - \mathbb{E}[Y\mid Z=0]\bigr)}{\alpha_1 q(1-q)}
  = \frac{\mathbb{E}[Y\mid Z=1] - \mathbb{E}[Y\mid Z=0]}{\mathbb{E}[A\mid Z=1] - \mathbb{E}[A\mid Z=0]}
  = \frac{\operatorname{Cov}(Z, Y)}{\operatorname{Cov}(Z, A)}.
$$

再由排他限制 $Y(a,z)=Y(a)$、独立性与单调性 $A(1)-A(0) = \mathbf{1}_{\{A(1)>A(0)\}}$：

$$
\begin{aligned}
\mathbb{E}[Y\mid Z=1] - \mathbb{E}[Y\mid Z=0]
  &= \mathbb{E}\bigl[Y(A(1)) - Y(A(0))\bigr]
   = \mathbb{E}\Bigl[\bigl(A(1)-A(0)\bigr)\bigl(Y(1)-Y(0)\bigr)\Bigr] \\
  &= {\mathbb{P}}\bigl(A(1)>A(0)\bigr)\,\mathbb{E}\bigl[Y(1)-Y(0)\mid A(1)>A(0)\bigr],
\end{aligned}
$$

而分母 $\alpha_1 = \mathbb{E}[A(1)-A(0)] = {\mathbb{P}}(A(1)>A(0)) > 0$，相除即证 $\tau_{\mathrm{2SLS}} = \mathrm{LATE}$。

(b) 令加权结果 $A Y$ 与 $(1-A) Y$ 分别替代上述证明中的 $Y$，利用主分层在无违逆者条件下的性质：

- 当 $Z=1$ 时 $AY = A(1)Y(1)$，当 $Z=0$ 时 $AY = A(0)Y(1)$，故两者之差为 $\bigl(A(1)-A(0)\bigr)Y(1) = \mathbf{1}_{\{A(1)>A(0)\}} Y(1)$。取期望即得

$$
\mathbb{E}\bigl[Y(1)\mid A(1)>A(0)\bigr]
    = \frac{\mathbb{E}[AY\mid Z=1] - \mathbb{E}[AY\mid Z=0]}{\mathbb{E}[A\mid Z=1] - \mathbb{E}[A\mid Z=0]}.
$$
- 同理，$(1-A)Y$ 在 $Z=0$ 与 $Z=1$ 下之差为 $\bigl((1-A(0)) - (1-A(1))\bigr)Y(0) = \mathbf{1}_{\{A(1)>A(0)\}} Y(0)$，故

$$
\mathbb{E}\bigl[Y(0)\mid A(1)>A(0)\bigr]
    = \frac{\mathbb{E}[(1-A)Y\mid Z=0] - \mathbb{E}[(1-A)Y\mid Z=1]}{\mathbb{E}[A\mid Z=1] - \mathbb{E}[A\mid Z=0]}.
$$

两式相减恰好还原 Wald 比值 (15.7)，且可由此识别依从者的两个反事实潜在均值本身。

### 15.5

(a) 任取部分线性条件均值模型中经过真分布的正则子模型，记得分为 $s(W)$，参数与回归函数的路径导数分别为 $\dot\tau,\dot g$。对 $\mathbb{E}_t[Y\mid A,X]=\tau_t A+g_t(X)$ 求导得 $\mathbb{E}[\varepsilon s(W)\mid A,X]=\dot\tau A+\dot g(X)$。

两侧乘以 $V=A-m_0(X)$ 后取期望，有

$$
\mathbb{E}[V\varepsilon s(W)]=\dot\tau\,\mathbb{E}[V A]+\mathbb{E}[V\dot g(X)]
  =\dot\tau\,\mathbb{E}[V^2],
  \qquad \mathbb{E}[V\mid X]=0.
$$

故 $V\varepsilon/\mathbb{E}[V^2]$ 是影响函数。为证明它在切空间内，固定 $(A,X)$ 的边际分布，将 $Y$ 的条件分布乘以 $1+t V\varepsilon/\sigma^2$。因 $V,\varepsilon$ 有界，充分小的 $|t|$ 使密度非负，且条件总质量为一。新条件均值恰为 $(\tau_0+t)A+g_0(X)-tm_0(X)$，故这确是一条模型内路径。其得分为

$$
S_{\mathrm{eff}}(W)=V\varepsilon/\sigma^2,
$$

与该影响函数成正比，因而是有效得分。注意到 $\varepsilon = Y - \tau_0 A - g_0(X) = Y - \ell_0(X) - \tau_0 V$。半参数有效信息为 $I_{\mathrm{eff}} = \mathbb{E}[S_{\mathrm{eff}}^2] = \frac{1}{\sigma^4}\mathbb{E}[V^2\mathbb{E}[\varepsilon^2\mid A,X]] = \frac{\mathbb{E}[V^2]}{\sigma^2}$，故有效影响函数为

$$
\phi_{\mathrm{eff}}(W)
  = I_{\mathrm{eff}}^{-1} S_{\mathrm{eff}}(W)
  = \frac{V\bigl(Y - \ell_0(X) - \tau_0 V\bigr)}{\mathbb{E}[V^2]}
$$

半参数有效方差下界为

$$
V_{\mathrm{eff}} = \operatorname{Var}\bigl(\phi_{\mathrm{eff}}(W)\bigr) = \frac{\sigma^2}{\mathbb{E}[(A - m_0(X))^2]}.
$$

(b) 将 $Y - \ell(X) = \varepsilon + \tau_0 V + (\ell_0(X) - \ell(X))$ 与 $A - m(X) = V + (m_0(X) - m(X))$ 代入 Robinson 得分 $\psi(W;\tau_0,(\ell,m))$：

$$
\begin{aligned}
\psi\bigl(W;\tau_0,(\ell,m)\bigr)
  &= \Bigl(\varepsilon + \bigl(\ell_0(X)-\ell(X)\bigr) - \tau_0\bigl(m_0(X)-m(X)\bigr)\Bigr) \\
  &\quad \times \Bigl(V + \bigl(m_0(X)-m(X)\bigr)\Bigr).
\end{aligned}
$$

利用 $\mathbb{E}[\varepsilon\mid A,X]=0$ 与 $\mathbb{E}[V\mid X]=0$，所有含 $\varepsilon$ 的项以及 $V$ 与仅依赖 $X$ 的函数之乘积项在取期望后全部精确消去，仅剩纯二阶项：

$$
\begin{aligned}
  \mathbb{E}\bigl[\psi\bigl(W;\tau_0,(\ell,m)\bigr)\bigr]
  &= \mathbb{E}\Bigl[\bigl(\ell_0(X)-\ell(X)\bigr)\bigl(m_0(X)-m(X)\bigr)\Bigr] \\
  &\quad - \tau_0\,\mathbb{E}\Bigl[\bigl(m_0(X)-m(X)\bigr)^2\Bigr].
\end{aligned} \tag{0.4}
$$

令 $\ell = \ell_0 + r(\widetilde\ell - \ell_0)$、$m = m_0 + r(\widetilde m - m_0)$，式 (0.4) 关于 $r$ 精确为 $O(r^2)$，因此在 $r=0$ 处 Gateaux 导数恒等于 $0$，即证 Neyman 正交性 (15.18)。由 Cauchy–Schwarz 不等式，该二阶偏差的绝对值不超过

$$
\|\ell - \ell_0\|_{L^2}\,\|m - m_0\|_{L^2} + |\tau_0|\,\|m - m_0\|_{L^2}^2.
$$

在 $K$-折交叉拟合 DML 展开中，需将此二阶偏差乘以 $\sqrt{n}$ 使其趋于 $0$；因此只要非参数干扰估计满足 $\|\widehat\ell^{(-k)} - \ell_0\|_{L^2} = o_{{\mathbb{P}}}(n^{-1/4})$ 且 $\|\widehat m^{(-k)} - m_0\|_{L^2} = o_{{\mathbb{P}}}(n^{-1/4})$，上述乘积与平方误差均为 $o_{{\mathbb{P}}}(n^{-1/2})$。在每个验证折上，含单个估计误差的项条件均值为零，因 $V,\varepsilon$ 有界，其条件方差受相应 $L^2$ 误差平方控制；二阶项的条件绝对一阶矩由上述乘积与平方误差控制。故合并各折、解线性得分方程并利用分母依概率收敛至 $\mathbb{E}[V^2]>0$，即得 $\sqrt n(\widehat\tau-\tau_0)=n^{-1/2}\sum_i\phi_{\mathrm{eff}}(W_i)+o_{{\mathbb{P}}}(1)$。

### 15.6

构造 5 节点线性结构因果模型：$X_0\to X_1, X_0\to X_2$，$Y = 1.5 X_1 - 1.2 X_2 + \varepsilon_Y$（真实因果父节点集 $S^*=\{1,2\}$，噪声 $\varepsilon_Y\sim\mathcal{N}(0, 0.7^2)$ 跨环境严格不变），以及受 $Y$ 直接驱动的子节点 $X_3 = 1.2 Y + 0.4 X_1 + \varepsilon_3$。设计 4 个环境（每环境 $n_e=500$）：$e=0$ 为观测基准环境，$e=1,2,3$ 分别对 $(X_0, X_1)$、$X_2$ 与子节点 $X_3$ 施加软干预（平移均值与改变噪声尺度）。

对每个候选子集 $S\subseteq\{0,1,2,3\}$，以 Chow $F$-检验检验各环境回归系数与截距一致（$p_{\mathrm{Chow}}$），以池化残差跨全部 $\binom{4}{2}=6$ 对环境的两样本 Kolmogorov–Smirnov 检验（加 Bonferroni 校正得 $p_{\mathrm{KS}}$）检验残差分布一致。池化残差受同一拟合约束，故各对的 KS 统计量须重新校准。在本题的高斯原假设下，给定设计矩阵 $D$，残差同分布于 $\sigma(I-P_D)Z$，其中 $P_D$ 为列空间正交投影，$Z$ 为独立标准高斯向量。KS 统计量对共同正尺度不变，因而可将观测值和独立模拟值一并排名，得到有效的 Monte Carlo 检验。再用 $p_S = \min\bigl(1, 2\min(p_{\mathrm{Chow}}, p_{\mathrm{KS}})\bigr)$ 在 $\alpha=0.05$ 下判定是否拒绝 $H_{0,S}(\mathcal{E})$，取未拒绝子集之交即得 $\widehat S(\mathcal{E})$。自包含验证程序如下：

```python
import numpy as np
from scipy import stats
from itertools import combinations

rng = np.random.default_rng(1506)

# 构造 4 环境 5 节点线性 SCM: X0 影响 X1 与 X2, (X1, X2) 影响 Y, Y 影响 X3
# 真实因果父集为 (1, 2), 真实系数 (1.5, -1.2)
def sim_env(e, n, rng_loc):
    if e == 0:
        x0 = rng_loc.normal(0.0, 1.0, n)
        x1 = 0.8 * x0 + rng_loc.normal(0.0, 1.0, n)
        x2 = -0.6 * x0 + rng_loc.normal(0.0, 1.0, n)
        y = 1.5 * x1 - 1.2 * x2 + rng_loc.normal(0.0, 0.7, n)
        x3 = 1.2 * y + 0.4 * x1 + rng_loc.normal(0.0, 0.5, n)
    elif e == 1:
        x0 = rng_loc.normal(1.8, 1.6, n)
        x1 = 0.8 * x0 + rng_loc.normal(-1.2, 1.8, n)
        x2 = -0.6 * x0 + rng_loc.normal(0.0, 1.0, n)
        y = 1.5 * x1 - 1.2 * x2 + rng_loc.normal(0.0, 0.7, n)
        x3 = 1.2 * y + 0.4 * x1 + rng_loc.normal(0.0, 0.5, n)
    elif e == 2:
        x0 = rng_loc.normal(0.0, 1.0, n)
        x1 = 0.8 * x0 + rng_loc.normal(0.0, 1.0, n)
        x2 = -0.6 * x0 + rng_loc.normal(2.0, 2.2, n)
        y = 1.5 * x1 - 1.2 * x2 + rng_loc.normal(0.0, 0.7, n)
        x3 = 1.2 * y + 0.4 * x1 + rng_loc.normal(0.0, 0.5, n)
    else:
        x0 = rng_loc.normal(0.0, 1.0, n)
        x1 = 0.8 * x0 + rng_loc.normal(0.0, 1.0, n)
        x2 = -0.6 * x0 + rng_loc.normal(0.0, 1.0, n)
        y = 1.5 * x1 - 1.2 * x2 + rng_loc.normal(0.0, 0.7, n)
        x3 = 1.2 * y + 0.4 * x1 + rng_loc.normal(1.8, 1.1, n)
    return np.column_stack([x0, x1, x2, x3]), y

E, n_e = 4, 500
Xs, Ys = zip(*[sim_env(e, n_e, rng) for e in range(E)])
X_all = np.vstack(Xs)
Y_all = np.concatenate(Ys)
env_id = np.repeat(np.arange(E), n_e)

def fit_ols(X, y):
    D = np.column_stack([np.ones(len(y)), X])
    b, _, _, _ = np.linalg.lstsq(D, y, rcond=None)
    r = y - D @ b
    return b, r, float(np.sum(r ** 2))

sim = np.random.default_rng(1516)

def ks_gap(a, b):
    # 等样本量时，KS 统计量乘以每组人数
    a, b = np.sort(a), np.sort(b)
    k = np.arange(1, len(a) + 1)
    return max(np.max(k - np.searchsorted(b, a)),
               np.max(k - np.searchsorted(a, b)))

def icp_pval(S):
    k = len(S) + 1
    Xs_sub = X_all[:, S] if S else np.empty((len(Y_all), 0))
    _, r_pool, rss_p = fit_ols(Xs_sub, Y_all)
    rss_s = sum(
        fit_ols(Xs_sub[env_id == e], Y_all[env_id == e])[2]
        for e in range(E)
    )
    df1, df2 = (E - 1) * k, len(Y_all) - E * k
    f_val = ((rss_p - rss_s) / df1) / (rss_s / df2)
    p_chow = float(stats.f.sf(max(f_val, 0.0), df1, df2))
    D = np.column_stack([np.ones(len(Y_all)), Xs_sub])
    Q = np.linalg.qr(D, mode="reduced")[0]
    B = 399
    Z = sim.standard_normal((len(Y_all), B))
    R = (Z - Q @ (Q.T @ Z)).T.reshape(B, E, n_e)
    obs = r_pool.reshape(E, n_e)
    pairs = list(combinations(range(E), 2))
    pvals = []
    for i, j in pairs:
        gap = ks_gap(obs[i], obs[j])
        count = sum(ks_gap(r[i], r[j]) >= gap for r in R)
        pvals.append((count + 1) / (B + 1))
    # 对所有环境对同时作 Bonferroni 校正
    p_ks = min(1.0, len(pairs) * min(pvals))
    return min(1.0, 2.0 * min(p_chow, p_ks)), p_chow, p_ks

alpha = 0.05
acc = []
for r in range(5):
    for sub in combinations(range(4), r):
        pv, pc, pk = icp_pval(list(sub))
        if pv >= alpha:
            acc.append(set(sub))
            print(f"Accept S={list(sub)}: p={pv:.3f} "
                  f"(Chow={pc:.3f}, KS={pk:.3f})")

s_hat = set.intersection(*acc) if acc else set()
b_full = fit_ols(X_all, Y_all)[0][1:]
b_icp = fit_ols(X_all[:, sorted(s_hat)], Y_all)[0][1:]

assert s_hat == {1, 2}
assert abs(b_full[3]) > 0.20 and abs(b_full[1] - 1.5) > 0.30
assert abs(b_icp[0] - 1.5) < 0.08 and abs(b_icp[1] + 1.2) < 0.08
print(f"ICP parents: {sorted(s_hat)}")
print(f"Full OLS (X0..X3): {np.round(b_full, 3)}")
print(f"ICP OLS (X1, X2):  {np.round(b_icp, 3)}")
```

**实际运行输出与解读**：

```text
Accept S=[1, 2]: p=0.545 (Chow=0.272, KS=0.540)
Accept S=[0, 1, 2]: p=0.336 (Chow=0.168, KS=1.000)
ICP parents: [1, 2]
Full OLS (X0..X3): [ 0.066  0.734 -0.683  0.342]
ICP OLS (X1, X2):  [ 1.514 -1.208]
```

实验清晰展示了不变因果预测的识别机制：(1) 在全部 $16$ 个候选子集中，凡遗漏 $X_1$ 或 $X_2$ 的子集在环境 $1,2$ 的干预下残差均值与方差剧烈漂移，凡纳入子节点 $X_3$ 的子集则在环境 $3$ 的干预下破坏回归系数不变性，唯有真实父集 $\{1,2\}$ 及其超集 $\{0,1,2\}$（因 $X_0\perp Y\mid (X_1,X_2)$，系数为 $0$）通过检验；(2) 取交集 $\widehat S(\mathcal{E})=\{1,2\}\cap\{0,1,2\}=\{1,2\}$ 精确剔除了祖先冗余变量 $X_0$ 与强相关子节点 $X_3$，估计因果系数 $(1.514, -1.208)$ 高度贴近真值 $(1.5, -1.2)$；(3) 反观池化全变量 OLS，因 $X_3$ 与 $Y$ 高度相关而为其赋予虚假正权重 $0.342$，并将真实因果效应严重扭曲为 $(0.734, -0.683)$。

## 第 16 章\quad实验设计、自适应推断与多重假设检验（FDR）

### 16.1

对 $f(x)=(1,x,x^2)^T$，在三点等权设计 $\xi^* = \frac{1}{3}\delta_{-1}+\frac{1}{3}\delta_0+\frac{1}{3}\delta_1$ 下，由 $f(-1)=(1,-1,1)^T$、$f(0)=(1,0,0)^T$ 与 $f(1)=(1,1,1)^T$ 直接计算信息阵：

$$
M(\xi^*)
  = \frac{1}{3}\begin{pmatrix}
    3 & 0 & 2 \\
    0 & 2 & 0 \\
    2 & 0 & 2
  \end{pmatrix}.
$$

对 $(1,3)$ 子块 $\frac{1}{3}\bigl(\begin{smallmatrix}3 & 2 \\ 2 & 2\end{smallmatrix}\bigr)$（行列式 $\frac{2}{9}$）与 $(2,2)$ 元 $\frac{2}{3}$ 分别求逆，得

$$
M(\xi^*)^{-1}
  = \begin{pmatrix}
    3 & 0 & -3 \\
    0 & 3/2 & 0 \\
    -3 & 0 & 9/2
  \end{pmatrix}.
$$

由此计算标准化预测方差函数：

$$
\begin{aligned}
d(x, \xi^*)
  &= f(x)^T M(\xi^*)^{-1} f(x) \\
  &= 3 + \frac{3}{2}x^2 - 6x^2 + \frac{9}{2}x^4
   = 3 - \frac{9}{2}x^2(1 - x^2).
\end{aligned}
$$

对一切 $x\in[-1,1]$ 均有 $x^2(1-x^2)\ge 0$，故 $d(x,\xi^*)\le 3 = p$，且等号成立当且仅当 $x^2(1-x^2)=0$，即 $x\in\{-1, 0, 1\}$。由定理 16.4（Kiefer–Wolfowitz 一般等价定理）立知 $\xi^*$ 为 D-最优兼 G-最优设计。

下证唯一性：因 $\phi(M) = -\ln\det M$ 在正定锥 $\mathbb{S}_{++}^3$ 上严格凸，所有 D-最优设计必共享唯一的最优信息阵 $M^* = M(\xi^*)$，从而共享相同的预测方差函数 $d(x, \xi^*)$。再由定理 16.4 的支集结论，任何 D-最优设计 $\xi$ 的支集必满足 $\operatorname{supp}(\xi) \subseteq \{x\in[-1,1] : d(x,\xi^*) = 3\} = \{-1, 0, 1\}$。设 $\xi = w_{-1}\delta_{-1} + w_0\delta_0 + w_1\delta_1$（$w_i\ge 0, \sum w_i=1$），记基向量矩阵 $F = [f(-1), f(0), f(1)]$，易算 $\det F = 2$，故 $M(\xi) = F\operatorname{diag}(w_{-1}, w_0, w_1) F^T$ 的行列式为

$$
\det M(\xi) = (\det F)^2 w_{-1} w_0 w_1 = 4 w_{-1} w_0 w_1.
$$

由算术–几何平均不等式，其在 $w_{-1}=w_0=w_1=1/3$ 处取得唯一最大值 $4/27$，故 $\xi^*$ 唯一。

### 16.2

(a) 因 $E \ge 0$ 且 $\mathbb{E}_P[E]\le 1$（$\forall P\in\mathcal{P}_0$），由 Markov 不等式立得

$$
{\mathbb{P}}_P\!\left(E \ge \frac{1}{\alpha}\right)
  \le \alpha\,\mathbb{E}_P[E] \le \alpha,
  \qquad \forall P\in\mathcal{P}_0.
$$

(b) 设 $E_1,\dots,E_K$ 为非负适应变量且满足序贯条件有效 $\mathbb{E}_P[E_k\mid\mathcal{F}_{k-1}]\le 1$（独立 e-值是其特例）。由条件期望塔性质自 $k=K$ 逐层迭代：

$$
\begin{aligned}
\mathbb{E}_P\!\left[\prod_{k=1}^K E_k\right]
  &= \mathbb{E}_P\!\left[\left(\prod_{k=1}^{K-1} E_k\right)\mathbb{E}_P[E_K\mid\mathcal{F}_{K-1}]\right] \\
  &\le \mathbb{E}_P\!\left[\prod_{k=1}^{K-1} E_k\right] \le \cdots \le \mathbb{E}_P[E_1] \le 1,
\end{aligned}
$$

且非负性显然保持，故乘积仍为 e-值。

(c) 对任意相依结构的 e-值 $E_1,\dots,E_K$ 与非负凸权重 $\sum_{k=1}^K w_k = 1$，显然 $\sum w_k E_k \ge 0$，由期望线性性（不依赖独立性）得

$$
\mathbb{E}_P\!\left[\sum_{k=1}^K w_k E_k\right]
  = \sum_{k=1}^K w_k\,\mathbb{E}_P[E_k]
  \le \sum_{k=1}^K w_k = 1,
$$

故仍为 e-值。相反，对 $\alpha\in(0, 1/2]$，取 $U\sim\mathrm{Unif}[0,1]$，令 $p_1 \coloneqq U$ 并构造

$$
p_2 \coloneqq \begin{cases}
    2\alpha - U, & U \in [0, 2\alpha], \\
    U, & U \in (2\alpha, 1].
  \end{cases}
$$

映射 $u \mapsto 2\alpha - u$ 是 $[0, 2\alpha]$ 上的保测对合双射，故 $p_1, p_2$ 的边缘分布均为精确的 $\mathrm{Unif}[0,1]$。然而当 $U\in[0, 2\alpha]$ 时，算术平均恒等于 $\frac{p_1+p_2}{2} = \frac{U + (2\alpha - U)}{2} = \alpha \le \alpha$，因此

$$
{\mathbb{P}}\!\left(\frac{p_1 + p_2}{2} \le \alpha\right)
  \ge {\mathbb{P}}(U \le 2\alpha) = 2\alpha > \alpha
$$

（事实上等号成立），可见相依 $p$-值取平均可令第一类错误率直接翻倍。

### 16.3

记 $t_k \coloneqq kq/m$（$k=1,\dots,m$），对每个 $i\in\mathcal{H}_0$ 定义分量过程（$r=0,\dots,m-1$）：

$$
N_r^{(i)} \coloneqq \begin{cases}
    \dfrac{\mathbf{1}_{\{p_i\le t_{m-r}\}}}{F_i(t_{m-r})}, & F_i(t_{m-r}) > 0, \\[4pt]
    0, & F_i(t_{m-r}) = 0,
  \end{cases}
  \qquad N_m^{(i)} \coloneqq 0,
$$

从而 $\widetilde{M}_r = \sum_{i\in\mathcal{H}_0} N_r^{(i)}$。记递增滤子 $\widetilde{\mathcal{H}}_r \coloneqq \mathcal{H}_{m-r}$（$r=0,\dots,m-1$），并设 $\widetilde{\mathcal{H}}_m$ 为全 $\sigma$-代数。

**第一步：$\tau \coloneqq m - k^*$ 为有界停时。**
对 $r\in\{0,\dots,m-1\}$，令 $k = m-r\in\{1,\dots,m\}$。注意到 $R(t_j) = \sum_{i=1}^m \mathbf{1}_{\{p_i\le t_j\}}$ 对一切 $j\ge k$ 均 $\mathcal{H}_k$-可测。由 $k^* = \max\{j : p_{(j)}\le t_j\} = \max\{j : R(t_j)\ge j\}$（空集取 $0$），有

$$
\{\tau = r\} = \{k^* = k\}
  = \{R(t_k)\ge k\} \cap \bigcap_{j=k+1}^m \{R(t_j) < j\}
  \in \mathcal{H}_k = \widetilde{\mathcal{H}}_r,
$$

且 $\{\tau = m\} = \{k^*=0\}\in\widetilde{\mathcal{H}}_m$，故 $\tau\in\{0,\dots,m\}$ 为有界 $(\widetilde{\mathcal{H}}_r)$-停时。

**第二步：$(\widetilde{M}_r)_{r=0}^m$ 为非负超鞅。**
显然 $N_r^{(i)}\ge 0$ 且 $\widetilde{\mathcal{H}}_r$-可测。对 $r = m-1$，$\mathbb{E}[N_m^{(i)}\mid\widetilde{\mathcal{H}}_{m-1}] = 0 \le N_{m-1}^{(i)}$ 平凡成立。对 $0\le r\le m-2$，令 $k = m-r \ge 2$：若 $F_i(t_{k-1})=0$，则 $N_{r+1}^{(i)} = 0 \le N_r^{(i)}$；若 $F_i(t_{k-1}) > 0$，由分布函数单调性知 $F_i(t_k)\ge F_i(t_{k-1}) > 0$。因 $p_i$ 独立于 $p_{-i}$，事件 $\{p_i\le t_{k-1}\}$ 关于 $\mathcal{H}_k$ 的条件概率仅依赖 $\{p_i\le t_k\}$（若 $p_i > t_k$ 则必有 $p_i > t_{k-1}$；若 $p_i\le t_k$ 则 $p_i$ 不落入任何 $(t_j, t_{j+1}]$ 区间，$j\ge k$），于是

$$
\mathbb{E}\bigl[\mathbf{1}_{\{p_i\le t_{k-1}\}}\mid\mathcal{H}_k\bigr]
  = \mathbf{1}_{\{p_i\le t_k\}}\,{\mathbb{P}}(p_i\le t_{k-1}\mid p_i\le t_k)
  = \mathbf{1}_{\{p_i\le t_k\}}\frac{F_i(t_{k-1})}{F_i(t_k)}.
$$

两边同除以 $F_i(t_{k-1})$ 得 $\mathbb{E}[N_{r+1}^{(i)}\mid\widetilde{\mathcal{H}}_r] = N_r^{(i)}$。对 $i\in\mathcal{H}_0$ 求和即证 $(\widetilde{M}_r)_{r=0}^m$ 为非负超鞅，且初值期望满足 $\mathbb{E}[\widetilde{M}_0] = \sum_{i\in\mathcal{H}_0}\mathbf{1}_{\{F_i(t_m)>0\}} \le m_0$。

**第三步：导出 FDR 界与均匀情形精确取等。**
若 $k^*\ge 1$，由 $k^*$ 极大性必有 $R(t_{k^*}) = k^*$，否则 $p_{(k^*+1)}\le t_{k^*} < t_{k^*+1}$ 矛盾。又对每个 $i\in\mathcal{H}_0$：当 $F_i(t_{k^*})=0$ 时 $\mathbf{1}_{\{p_i\le t_{k^*}\}}=0$ 几乎必然成立；当 $F_i(t_{k^*})>0$ 时由超均匀性 $F_i(t_{k^*})\le t_{k^*}$ 得 $\frac{\mathbf{1}_{\{p_i\le t_{k^*}\}}}{t_{k^*}} \le N_{m-k^*}^{(i)}$。故几乎必然有

$$
\mathrm{FDP}
  = \mathbf{1}_{\{k^*\ge 1\}}\frac{V(t_{k^*})}{k^*}
  = \frac{q}{m}\,\mathbf{1}_{\{k^*\ge 1\}}\frac{V(t_{k^*})}{t_{k^*}}
  \le \frac{q}{m}\widetilde{M}_\tau
$$

（$k^*=0$ 时两侧均为 $0$）。由第 2 章 Doob 可选停时定理立得

$$
\mathrm{FDR} = \mathbb{E}[\mathrm{FDP}]
  \le \frac{q}{m}\mathbb{E}[\widetilde{M}_\tau]
  \le \frac{q}{m}\mathbb{E}[\widetilde{M}_0]
  \le \frac{m_0}{m} q.
$$

当全部真零 $p_i\sim\mathrm{Unif}[0,1]$ 时，$F_i(t)=t > 0$ 对一切 $t>0$ 成立，上述逐项不等式均为等号（$\mathrm{FDP}=\frac{q}{m}\widetilde{M}_\tau$ 且 $\mathbb{E}[\widetilde{M}_0]=m_0$）；而且在 $\{\tau = m\} = \{k^*=0\}$ 上必有 $R(t_1)=0 \implies V(t_1)=0 \implies \widetilde{M}_{m-1} = 0 = \widetilde{M}_m$，故停止过程 $(\widetilde{M}_{r\wedge\tau})_{r=0}^m$ 在末步无严格下降而是精确鞅，因此 $\mathrm{FDR} = \frac{q}{m}\mathbb{E}[\widetilde{M}_0] = \frac{m_0}{m} q$ 精确成立。

### 16.4

(a) **允许任意平局的确定性等价关系**：将 $S_{n+1}$ 插入已排序的校准得分 $u_1\le u_2\le\cdots\le u_n$ 后得到全集排序 $v_1\le v_2\le\cdots\le v_{n+1}$。下证 $S_{n+1}\le u_k \iff S_{n+1}\le v_k$：

- 若 $S_{n+1} > u_k$，则 $S_{n+1}$ 必插入于前 $k$ 个元素 $u_1,\dots,u_k$ 之后，故前 $k$ 个顺序统计量完全不变，即 $v_k = u_k < S_{n+1}$；
- 若 $S_{n+1} \le u_k$，则 $S_{n+1}$ 可插入于某个位次 $j \le k$（当 $S_{n+1}=u_k$ 时可将新拷贝置于不晚于 $u_k$ 的位置），因 $v$ 单调不减，立得 $S_{n+1} = v_j \le v_k$。

等价关系对任意重值均严格成立。现条件化于全集无序多重集 $\mathcal{M} \coloneqq \{v_1,\dots,v_{n+1}\}$。由 $(S_1,\dots,S_{n+1})$ 的可交换性，给定 $\mathcal{M}$ 后测试得分 $S_{n+1}$ 等概率取到这 $n+1$ 个位置中的任意一个（每个位置概率 $\frac{1}{n+1}$）。注意到索引 $j=1,\dots,k$ 均满足 $v_j \le v_k$，故满足 $v_j\le v_k$ 的位置个数 $N(\mathcal{M}) \coloneqq \#\{j\in\{1,\dots,n+1\} : v_j\le v_k\} \ge k$。因此

$$
{\mathbb{P}}\bigl(S_{n+1}\le u_k \mid \mathcal{M}\bigr)
  = {\mathbb{P}}\bigl(S_{n+1}\le v_k \mid \mathcal{M}\bigr)
  = \frac{N(\mathcal{M})}{n+1} \ge \frac{k}{n+1}.
$$

对 $\mathcal{M}$ 取全期望并代入 $k = \lceil (n+1)(1-\alpha)\rceil \ge (n+1)(1-\alpha)$，即证 ${\mathbb{P}}(Y_{n+1}\in C(X_{n+1})) = {\mathbb{P}}(S_{n+1}\le u_k) \ge \frac{k}{n+1} \ge 1-\alpha$。

(b) **连续无平局上界**：当 $S_1,\dots,S_{n+1}$ 几乎必然两两互异时，多重集 $\mathcal{M}$ 中几乎必然有 $v_1 < \cdots < v_k < v_{k+1} < \cdots < v_{n+1}$，故 $N(\mathcal{M}) = k$ 几乎必然成立。代入上式取全期望得精确覆盖率

$$
{\mathbb{P}}\bigl(Y_{n+1}\in C(X_{n+1})\bigr)
  = \frac{k}{n+1}
  = \frac{\lceil (n+1)(1-\alpha)\rceil}{n+1}.
$$

利用取整基本性质 $\lceil x\rceil < x + 1$（$\forall x\in{\mathbb{R}}$），即得

$$
\frac{\lceil (n+1)(1-\alpha)\rceil}{n+1}
  < \frac{(n+1)(1-\alpha) + 1}{n+1}
  = 1 - \alpha + \frac{1}{n+1}.
$$

### 16.5

固定步长 $k\in\{1,\dots,m\}$，考查从第 $k$ 位回退至 $k-1$ 位（即剔除幅值排序第 $k$ 的指标 $(k)$）时 $M_k = \frac{V^+(k)}{1+V^-(k)}$ 的条件期望。因 $\mathcal{F}_k$ 包含 $|W|$ 及集合 $\mathcal{H}_0$ 的确定性结构，事件 $\{(k)\in\mathcal{H}_0\}$ 是 $\mathcal{F}_k$-可测的。当 $k=1$ 时 $M_0 = 0 \le M_1$ 平凡成立；以下设 $k\ge 2$ 并分三种情形验证 $\mathbb{E}[M_{k-1}\mid\mathcal{F}_k] \le M_k$：

**情形 1：$(k)\notin\mathcal{H}_0$（非零特征）。**
剔除位次 $k$ 不改变任何真零计数，即 $V^+(k-1) = V^+(k)$ 且 $V^-(k-1) = V^-(k)$，故 $M_{k-1} = M_k$，从而 $\mathbb{E}[M_{k-1}\mid\mathcal{F}_k] = M_k$。

**情形 2：$(k)\in\mathcal{H}_0$ 且 $V^-(k) = 0$。**
此时前 $k$ 项中的全部真零特征（含 $(k)$ 本身）符号均为正，故必有 $W_{(k)} > 0$，$V^+(k)\ge 1$，剔除 $(k)$ 后得 $V^+(k-1) = V^+(k) - 1$ 且 $V^-(k-1) = 0$。于是

$$
M_{k-1} = \frac{V^+(k) - 1}{1 + 0}
  < \frac{V^+(k)}{1 + 0} = M_k,
$$

故 $\mathbb{E}[M_{k-1}\mid\mathcal{F}_k] < M_k$。

**情形 3：$(k)\in\mathcal{H}_0$ 且 $V^-(k) \ge 1$。**
记前 $k$ 项中的真零总数 $N_k \coloneqq V^+(k) + V^-(k) \ge 1$。在给定 $|W|$、非零符号、后段 $\{W_{(r)} : r > k\}$ 以及前 $k$ 项真零正负总数 $(V^+(k), V^-(k))$ 的条件下，因真零符号原本独立同分布于 $\mathrm{Unif}\{-1,+1\}$，这 $N_k$ 个真零指标中恰有 $V^+(k)$ 个取正号的所有 $\binom{N_k}{V^+(k)}$ 种配置等概率出现。因此位次 $k$ 取正号的条件概率为 $\frac{V^+(k)}{N_k}$，取负号的条件概率为 $\frac{V^-(k)}{N_k}$。直接计算条件期望：

$$
\begin{aligned}
\mathbb{E}\bigl[M_{k-1}\mid\mathcal{F}_k\bigr]
  &= \frac{V^+(k)}{N_k}\cdot\frac{V^+(k) - 1}{1 + V^-(k)}
   + \frac{V^-(k)}{N_k}\cdot\frac{V^+(k)}{V^-(k)} \\
  &= \frac{V^+(k)}{N_k}\left[\frac{V^+(k) - 1}{1 + V^-(k)} + 1\right] \\
  &= \frac{V^+(k)}{N_k}\cdot\frac{V^+(k) + V^-(k)}{1 + V^-(k)}
   = \frac{V^+(k)}{1 + V^-(k)} = M_k.
\end{aligned}
$$

综合三种情形，$(M_k)_{k=m,\dots,0}$ 为非负倒向超鞅。

最后计算初值期望 $\mathbb{E}[M_m]$。记非零幅值中真零总数为 $N_0 \coloneqq V^+(m) + V^-(m)$（由 $|W|$ 确定）。给定 $N_0$ 后，由独立 Rademacher 对称性知 $V^-(m) \mid N_0 \sim \mathrm{Binomial}(N_0, 1/2)$ 且 $V^+(m) = N_0 - V^-(m)$。与定理 16.8(3) 的二项逆矩恒等式相同（令 $\lambda = 1/2$）：

$$
\mathbb{E}\bigl[M_m \mid N_0\bigr]
  = \mathbb{E}\!\left[\frac{N_0 - V^-(m)}{1 + V^-(m)} \,\middle|\, N_0\right]
  = (N_0+1)\cdot\frac{1 - 2^{-(N_0+1)}}{(N_0+1)/2} - 1
  = 1 - 2^{-N_0}.
$$

两边再取全期望即证 $\mathbb{E}[M_m] = 1 - \mathbb{E}[2^{-N_0}] \le 1$。

### 16.6

在 $[-1,1]$ 的 $401$ 点均匀网格上实现混合优化算法：每轮先执行一次基于秩-2 行列式公式精确步长的顶点交换（将权重由最小 $d(x,\xi)$ 支撑点移向全局最大 $d(x,\xi)$ 网格点），再对相邻活跃支撑点执行邻接交换消除集群，最后执行乘性权重更新 $w_i \leftarrow w_i\, d(x_i,\xi)/p$ 精细收敛。自包含验证程序如下：

```python
import numpy as np

grid = np.linspace(-1.0, 1.0, 401)
for p_dim in (3, 4, 5):
    F = np.vander(grid, N=p_dim, increasing=True)
    w = np.zeros(len(grid))
    # 从非最优内部均匀点出发避免预设答案
    w[np.linspace(40, 360, p_dim, dtype=int)] = 1.0 / p_dim
    for _ in range(200):
        supp = np.where(w > 0.0)[0]
        M = (F[supp].T * w[supp]) @ F[supp]
        Minv = np.linalg.inv(M)
        d_val = np.sum((F @ Minv) * F, axis=1)
        ip = int(np.argmax(d_val))
        im = int(supp[np.argmin(d_val[supp])])
        dp, dm = float(d_val[ip]), float(d_val[im])
        if dp - p_dim < 1e-8 and p_dim - dm < 1e-8:
            break
        # 1. 顶点交换精确步长
        dpm = float(F[ip] @ Minv @ F[im])
        denom = 2.0 * (dp * dm - dpm * dpm)
        if denom <= 1e-15:
            delta = w[im]
        else:
            delta = min(w[im], (dp - dm) / denom)
        w[ip] += delta
        w[im] -= delta
        w[w < 1e-12] = 0.0
        # 2. 相邻活跃点权重交换
        supp = np.where(w > 0.0)[0]
        for k in range(len(supp) - 1):
            a, b = int(supp[k]), int(supp[k + 1])
            if w[a] == 0.0 or w[b] == 0.0:
                continue
            M = (F[supp].T * w[supp]) @ F[supp]
            Minv = np.linalg.inv(M)
            da = float(F[a] @ Minv @ F[a])
            db = float(F[b] @ Minv @ F[b])
            dab = float(F[a] @ Minv @ F[b])
            den = 2.0 * (da * db - dab * dab)
            if den > 1e-15:
                st = max(-w[a], min(w[b], (da - db) / den))
                w[a] += st
                w[b] -= st
        w[w < 1e-12] = 0.0
        # 3. 乘性权重微调
        supp = np.where(w > 0.0)[0]
        for _m in range(3):
            M = (F[supp].T * w[supp]) @ F[supp]
            Minv = np.linalg.inv(M)
            ds = np.sum((F[supp] @ Minv) * F[supp], axis=1)
            w[supp] *= ds / p_dim
            w[supp] /= w[supp].sum()
        w[w < 1e-11] = 0.0
        w /= w.sum()
    supp = np.where(w > 1e-4)[0]
    M = (F[supp].T * w[supp]) @ F[supp]
    Minv = np.linalg.inv(M)
    d_val = np.sum((F @ Minv) * F, axis=1)
    max_d = float(np.max(d_val))
    err = float(np.max(np.abs(d_val[supp] - p_dim)))
    assert abs(max_d - p_dim) < 1e-5 and err < 1e-5
    if p_dim == 3:
        assert np.allclose(grid[supp], [-1.0, 0.0, 1.0])
        assert np.allclose(w[supp], [1 / 3, 1 / 3, 1 / 3])
    pts = np.round(grid[supp], 3).tolist()
    wts = np.round(w[supp], 4).tolist()
    print(f"p={p_dim}: max_d={max_d:.6f} err={err:.2e}")
    print(f"  pts={pts} w={wts}")
```

**实际运行输出与解读**：

```text
p=3: max_d=3.000000 err=0.00e+00
  pts=[-1.0, 0.0, 1.0] w=[0.3333, 0.3333, 0.3333]
p=4: max_d=4.000000 err=7.41e-09
  pts=[-1.0, -0.45, -0.445, 0.445, 0.45, 1.0]
  w=[0.25, 0.0975, 0.1525, 0.1525, 0.0975, 0.25]
p=5: max_d=5.000000 err=1.24e-14
  pts=[-1.0, -0.655, 0.0, 0.655, 1.0]
  w=[0.2, 0.2, 0.2, 0.2, 0.2]
```

数值结果高精度印证了 Kiefer–Wolfowitz 等价定理：(1) 当 $p=3,4,5$ 时，最优设计处的最大预测方差均以 $<10^{-8}$ 的精度收敛至参数维数 $p$，且全部正权重支撑点处预测方差与 $p$ 的最大偏差不超过 $7.41\times 10^{-9}$；(2) $p=3$ 精确重现习题 16.1 的理论唯一解 $\{-1,0,1\}$ 各权 $1/3$；(3) $p=4,5$ 的支撑位置高度吻合连续 Gauss–Lobatto 节点（$p=4$ 理论内点为 $\pm 1/\sqrt{5}\approx \pm 0.4472$，网格解自动将 $0.25$ 质量分配于紧邻两点 $\pm 0.445, \pm 0.450$ 且重心约为 $\pm 0.44695$；$p=5$ 理论内点为 $0$ 与 $\pm\sqrt{3/7}\approx\pm 0.6547$，五点各权 $0.20$）。

## 第 17 章\quad时间序列分析：ARMA/GARCH、谱密度与状态空间滤波

### 17.1

记自回归多项式 $\phi(z)=1-\phi z$、移动平均多项式 $\theta(z)=1+\theta z$。其唯一根分别为 $z_\phi=1/\phi$（$\phi\neq 0$）与 $z_\theta=-1/\theta$（$\theta\neq 0$）。条件 $\phi+\theta\neq 0$ 保证两多项式无公根。由命题 17.4(1)，因果性要求 $|z_\phi|>1\iff|\phi|<1$，可逆性要求 $|z_\theta|>1\iff|\theta|<1$，故因果可逆参数域为

$$
\mathcal{D} = \bigl\{(\phi,\theta)\in(-1,1)^2 : \phi + \theta \neq 0\bigr\}.
$$

当 $|\phi|<1$ 时，将传递函数在闭单位圆盘上展开为幂级数：

$$
\psi(z) = \frac{1+\theta z}{1-\phi z}
  = (1+\theta z)\sum_{k=0}^{\infty}\phi^k z^k
  = 1 + (\phi+\theta)\sum_{j=1}^{\infty}\phi^{j-1} z^j,
$$

故 $\mathrm{MA}(\infty)$ 展开系数为 $\psi_0 = 1$、$\psi_j = (\phi+\theta)\phi^{j-1}$（$j\ge 1$）。

由 $X_t = \sum_{j=0}^\infty \psi_j Z_{t-j}$ 与白噪声正交性直接计算自协方差：

$$
\begin{aligned}
\gamma(0) &= \sigma^2\sum_{j=0}^{\infty}\psi_j^2
  = \sigma^2\!\left(1 + \frac{(\phi+\theta)^2}{1-\phi^2}\right)
  = \sigma^2\frac{1 + 2\phi\theta + \theta^2}{1 - \phi^2}, \\
  \gamma(1) &= \sigma^2\sum_{j=0}^{\infty}\psi_j\psi_{j+1}
  = \sigma^2\!\left((\phi+\theta) + \frac{\phi(\phi+\theta)^2}{1-\phi^2}\right)
  = \sigma^2\frac{(\phi+\theta)(1+\phi\theta)}{1-\phi^2}.
\end{aligned}
$$

对任意 $h\ge 2$，将 $X_t - \phi X_{t-1} = Z_t + \theta Z_{t-1}$ 两边乘以 $X_{t-h}$ 并取期望，由因果性知 $Z_t, Z_{t-1}$ 均与 $X_{t-h}$ 正交，故 $\gamma(h)-\phi\gamma(h-1)=0$。归纳并利用偶对称性 $\gamma(-h)=\gamma(h)$ 得

$$
\gamma(h) = \sigma^2\frac{(\phi+\theta)(1+\phi\theta)}{1-\phi^2}\,\phi^{|h|-1}
  \qquad (|h|\ge 1).
$$

最后由有理谱密度公式 (17.4)，对任意 $\omega\in[-\pi,\pi]$ 有

$$
f(\omega) = \frac{\sigma^2}{2\pi}\frac{|1+\theta e^{-i\omega}|^2}{|1-\phi e^{-i\omega}|^2}
  = \frac{\sigma^2}{2\pi}\frac{1 + 2\theta\cos\omega + \theta^2}{1 - 2\phi\cos\omega + \phi^2}.
$$

### 17.2

记 $a_t\coloneqq\alpha_1\eta_t^2+\beta_1\ge 0$，则 $\{a_t\}$ 独立同分布，且 $\mathbb{E}[a_t]=\alpha_1\mathbb{E}[\eta_t^2]+\beta_1=\alpha_1+\beta_1$，条件方差满足 $\sigma_t^2=\omega + a_{t-1}\sigma_{t-1}^2$。

(a) **必要性**：设 $\{X_t\}$ 为有限二阶矩宽平稳解，记 $v\coloneqq\mathbb{E}[X_t^2]=\mathbb{E}[\sigma_t^2]\in(0,\infty)$。因非预期性保证 $a_{t-1}$ 与 $\sigma_{t-1}^2$ 独立，对递推式取期望得 $v = \omega + (\alpha_1+\beta_1)v$，即 $(1-\alpha_1-\beta_1)v = \omega > 0$，必有 $\alpha_1+\beta_1 < 1$ 且 $v = \frac{\omega}{1-\alpha_1-\beta_1}$。

**充分性**：若 $\alpha_1+\beta_1 < 1$，构造非负级数

$$
\sigma_t^2 \coloneqq \omega\!\left(1 + \sum_{k=1}^{\infty}\prod_{j=1}^{k} a_{t-j}\right).
$$

由独立性与 Tonelli 单调收敛定理，

$$
\mathbb{E}[\sigma_t^2]
  = \omega\!\left(1 + \sum_{k=1}^{\infty}(\alpha_1+\beta_1)^k\right)
  = \frac{\omega}{1 - \alpha_1 - \beta_1} < \infty.
$$

故级数几乎必然收敛，显然满足 $\sigma_t^2 = \omega + a_{t-1}\sigma_{t-1}^2$ 且为 $\{\eta_s:s\le t-1\}$ 的可测函数。令 $X_t\coloneqq\sigma_t\eta_t$，则 $\mathbb{E}[X_t]=\mathbb{E}[\sigma_t]\mathbb{E}[\eta_t]=0$，$\mathbb{E}[X_t^2]=\mathbb{E}[\sigma_t^2]=\frac{\omega}{1-\alpha_1-\beta_1}<\infty$；对任意 $h\ge 1$，由塔性质 $\operatorname{Cov}(X_t,X_{t-h})=\mathbb{E}\bigl[X_{t-h}\sigma_t\mathbb{E}[\eta_t\mid\mathcal{F}_{t-1}]\bigr]=0$，故 $\{X_t\}$ 为宽平稳过程。

(b) 当 $\eta_0\sim\mathcal{N}(0,1)$ 且 $\alpha_1>0$、$\alpha_1+\beta_1=1$ 时，随机变量 $a_0=\alpha_1\eta_0^2+\beta_1 > 0$ a.s. 且非常数（$\eta_0^2\sim\chi_1^2$）。由于函数 $x\mapsto\ln x$ 在 $(0,\infty)$ 上严格凹，且 $\mathbb{E}[|\ln a_0|]<\infty$，应用严格 Jensen 不等式即得

$$
\gamma_L = \mathbb{E}\bigl[\ln(\alpha_1\eta_0^2 + \beta_1)\bigr]
  < \ln\mathbb{E}\bigl[\alpha_1\eta_0^2 + \beta_1\bigr]
  = \ln(\alpha_1 + \beta_1) = 0.
$$

按定理 17.10(2)，由强大数律 $\frac{1}{k}\sum_{j=1}^k\ln a_{t-j}\to\gamma_L<0$ a.s.，级数 $\sigma_t^2 = \omega\bigl(1+\sum_{k=1}^\infty\prod_{j=1}^k a_{t-j}\bigr)$ 仍几乎必然收敛，给出唯一非预期严平稳遍历解；然而由 (a) 的必要性可知任意平稳解均无法具有有限二阶矩，实际上 $\mathbb{E}[X_t^2]=\omega\sum_{k=0}^\infty 1^k = +\infty$。

### 17.3

记 $m\coloneqq\lfloor(n-1)/2\rfloor$，对每个 $1\le k\le m$ 定义余弦与正弦线性变换

$$
C_k \coloneqq \sqrt{\frac{2}{n}}\sum_{t=1}^{n} Z_t\cos(t\omega_k), \qquad
  S_k \coloneqq \sqrt{\frac{2}{n}}\sum_{t=1}^{n} Z_t\sin(t\omega_k),
$$

其中 $\omega_k=2\pi k/n\in(0,\pi)$。直接展开复模平方得

$$
I_n(\omega_k)
  = \frac{1}{2\pi n}\left[\left(\sum_{t=1}^n Z_t\cos(t\omega_k)\right)^2
    + \left(\sum_{t=1}^n Z_t\sin(t\omega_k)\right)^2\right]
  = \frac{1}{4\pi}\bigl(C_k^2 + S_k^2\bigr).
$$

验证变换向量族的正交归一性：对任意不被 $n$ 整除的整数 $r$，等比求和给出 $\sum_{t=1}^n e^{i 2\pi r t/n}=0$，取实部与虚部得 $\sum_{t=1}^n\cos(2\pi rt/n)=0$ 与 $\sum_{t=1}^n\sin(2\pi rt/n)=0$。对任意 $1\le j,k\le m$，因 $2\le j+k\le 2m\le n-1$，故 $j+k$ 绝不被 $n$ 整除；而 $|j-k|\le m-1<n$ 被 $n$ 整除当且仅当 $j=k$。应用积化和差恒等式：

$$
\begin{aligned}
\frac{2}{n}\sum_{t=1}^{n}\cos(t\omega_j)\cos(t\omega_k)
  &= \frac{1}{n}\sum_{t=1}^{n}\bigl[\cos(t\omega_{j-k})+\cos(t\omega_{j+k})\bigr] = \delta_{jk}, \\
  \frac{2}{n}\sum_{t=1}^{n}\sin(t\omega_j)\sin(t\omega_k)
  &= \frac{1}{n}\sum_{t=1}^{n}\bigl[\cos(t\omega_{j-k})-\cos(t\omega_{j+k})\bigr] = \delta_{jk}, \\
  \frac{2}{n}\sum_{t=1}^{n}\cos(t\omega_j)\sin(t\omega_k)
  &= \frac{1}{n}\sum_{t=1}^{n}\bigl[\sin(t\omega_{j+k})-\sin(t\omega_{j-k})\bigr] = 0.
\end{aligned}
$$

因此 $2m$ 个行向量 $u_k\coloneqq\sqrt{\frac{2}{n}}(\cos(t\omega_k))_{t=1}^n$ 与 $v_k\coloneqq\sqrt{\frac{2}{n}}(\sin(t\omega_k))_{t=1}^n$ 在 ${\mathbb{R}}^n$ 中两两正交归一。由于 $Z=(Z_1,\dots,Z_n)^\top\sim\mathcal{N}(0,\sigma^2 I_n)$，线性像 $(C_1,S_1,\dots,C_m,S_m)^\top$ 联合高斯，均值为 $0$ 且协方差阵为 $\sigma^2 I_{2m}$，故全部 $2m$ 个随机变量精确独立同分布于 $\mathcal{N}(0,\sigma^2)$。

由此立得：随机变量 $I_n(\omega_1),\dots,I_n(\omega_m)$ 精确相互独立，且对每个 $k$ 有 $(C_k^2+S_k^2)/\sigma^2\sim\chi_2^2=\mathrm{Exp}(1/2)$，从而

$$
I_n(\omega_k) = \frac{\sigma^2}{4\pi}\frac{C_k^2+S_k^2}{\sigma^2}
  \sim \frac{\sigma^2}{2\pi}\mathrm{Exp}(1) = f_Z(\omega_k)\,\mathrm{Exp}(1).
$$

对任意样本量 $n$，均有 $\mathbb{E}[I_n(\omega_k)]=f_Z(\omega_k)$ 而方差恒为 $\operatorname{Var}(I_n(\omega_k))=f_Z(\omega_k)^2>0$，不随 $n\to\infty$ 趋于 $0$；且 ${\mathbb{P}}(|I_n(\omega_k)-f_Z(\omega_k)|>\frac{1}{2}f_Z(\omega_k)) = 1 - e^{-1/2} + e^{-3/2} \approx 0.617$ 恒定为正，直接证伪了依概率收敛性。

### 17.4

$\mathrm{MA}(1)$ 过程 $X_t=Z_t+\theta Z_{t-1}$ 的谱密度为 $f(\omega)=\frac{\sigma^2}{2\pi}|1+\theta e^{-i\omega}|^2$（$\omega\in[-\pi,\pi]$），无奇异谱测度。由 Szegő–Kolmogorov 公式 (17.13)，

$$
\sigma_\infty^2
  = 2\pi\exp\!\left(\frac{1}{2\pi}\int_{-\pi}^{\pi}\ln f(\omega)\,\mathrm{d}\omega\right)
  = \sigma^2\exp\bigl(2 J(\theta)\bigr),
$$

其中 $J(\theta)\coloneqq\frac{1}{2\pi}\int_{-\pi}^\pi\ln|1+\theta e^{i\omega}|\,\mathrm{d}\omega$（由变量代换 $\omega\mapsto-\omega$ 与偶性相等）。按 $|\theta|$ 分类计算 $J(\theta)$：

1. **$|\theta|<1$**：全纯函数 $g(z)\coloneqq 1+\theta z$ 在闭单位圆盘 $|z|\le 1$ 上无零点，故 $\ln|1+\theta z|$ 在包含闭单位圆盘的开区域上调和。由调和函数平均值性质（卷三第 7 章），$J(\theta)=\ln|g(0)|=\ln 1 = 0$。
2. **$|\theta|>1$**：在单位圆周上恒有 $|1+\theta e^{i\omega}|=|\theta|\cdot|e^{i\omega}|\cdot|1+\theta^{-1}e^{-i\omega}|=|\theta|\cdot|1+\theta^{-1}e^{-i\omega}|$。因 $|\theta^{-1}|<1$，应用情形 (1) 立得

$$
J(\theta) = \ln|\theta| + J(\theta^{-1}) = \ln|\theta|.
$$
3. **$|\theta|=1$**：对称性化为 $\theta=1$，此时 $|1+e^{i\omega}|=2|\cos(\omega/2)|$，故

$$
J(\pm 1) = \ln 2 + \frac{2}{\pi}\int_0^{\pi/2}\ln(\cos u)\,\mathrm{d} u.
$$

  记 $I\coloneqq\int_0^{\pi/2}\ln(\cos u)\,\mathrm{d} u=\int_0^{\pi/2}\ln(\sin u)\,\mathrm{d} u$，相加得 $2I=\int_0^{\pi/2}\ln\bigl(\frac{1}{2}\sin 2u\bigr)\,\mathrm{d} u = -\frac{\pi}{2}\ln 2 + \frac{1}{2}\int_0^\pi\ln(\sin v)\,\mathrm{d} v = -\frac{\pi}{2}\ln 2 + I$，解出 $I=-\frac{\pi}{2}\ln 2$，代入即得 $J(\pm 1)=\ln 2-\ln 2=0$。

综合三情形均有 $J(\theta)=\ln\max(1,|\theta|)$，代入公式立得

$$
\sigma_\infty^2 = \sigma^2\exp\bigl(2\ln\max(1,|\theta|)\bigr) = \sigma^2\max(1,\theta^2).
$$

**最小相解释**：当 $|\theta|>1$ 时，原表示 $X_t=Z_t+\theta Z_{t-1}$ 不可逆，$Z_{t-1}$ 无法表示为过去观测 $\{X_s:s\le t-1\}$ 的线性极限（实则 $Z_{t-1}$ 依赖未来观测），故基于过去 $\mathcal{H}_{t-1}$ 的线性预测无法消除 $\theta Z_{t-1}$ 误差。按例 17.5，具有相同自协方差的唯一可逆（最小相）Wold 表示为 $X_t=\widetilde{Z}_t+\theta^{-1}\widetilde{Z}_{t-1}$，其创新 $\widetilde{Z}_t\in\mathcal{H}_t$ 满足 $\operatorname{Var}(\widetilde{Z}_t)=\sigma^2\theta^2$，这正是最小一步线性预测误差方差。

### 17.5

定义阶梯过程 $B_n(s)\coloneqq\frac{1}{\sigma\sqrt{n}}X_{\lfloor ns\rfloor}$（$s\in[0,1]$）。由 Donsker 函数型中心极限定理，$B_n\Rightarrow B$ 于 $D[0,1]$。

(b)（先证 $n(\widehat{\rho}_n-1)$ 以供 (a) 使用）由精确恒等式 $X_t^2-X_{t-1}^2=(X_{t-1}+Z_t)^2-X_{t-1}^2=2X_{t-1}Z_t+Z_t^2$ 对 $t=1,\dots,n$ 求和，注意到 $X_0=0$：

$$
\frac{1}{\sigma^2 n}\sum_{t=1}^{n} X_{t-1}Z_t
  = \frac{1}{2}\left(\frac{X_n}{\sigma\sqrt{n}}\right)^2 - \frac{1}{2n\sigma^2}\sum_{t=1}^{n} Z_t^2
  = \frac{1}{2}B_n(1)^2 - \frac{1}{2n\sigma^2}\sum_{t=1}^{n} Z_t^2.
$$

又因在区间 $s\in[\frac{t-1}{n},\frac{t}{n})$ 上 $\lfloor ns\rfloor=t-1$，故精确成立

$$
\frac{1}{\sigma^2 n^2}\sum_{t=1}^{n} X_{t-1}^2
  = \sum_{t=1}^{n}\int_{(t-1)/n}^{t/n} B_n(s)^2\,\mathrm{d} s
  = \int_0^1 B_n(s)^2\,\mathrm{d} s.
$$

由弱大数律 $\frac{1}{n\sigma^2}\sum_{t=1}^n Z_t^2\xrightarrow{{\mathbb{P}}} 1$，结合 Slutsky 定理及连续映射 $x\mapsto\bigl(\frac{1}{2}x(1)^2,\ \int_0^1 x(s)^2\,\mathrm{d} s\bigr)$ 在 $D[0,1]$ 上的连续性（$B$ 几乎必然连续），得联合弱收敛

$$
\left(\frac{1}{\sigma^2 n}\sum_{t=1}^{n} X_{t-1}Z_t,\;
        \frac{1}{\sigma^2 n^2}\sum_{t=1}^{n} X_{t-1}^2\right)
  \xrightarrow{\;d\;}
  \left(\frac{1}{2}\bigl(B(1)^2-1\bigr),\;
        \int_0^1 B(s)^2\,\mathrm{d} s\right).
$$

因 ${\mathbb{P}}\bigl(\int_0^1 B(s)^2\,\mathrm{d} s > 0\bigr)=1$ 且 Itô 公式给出 $\frac{1}{2}(B(1)^2-1)=\int_0^1 B(s)\,\mathrm{d} B(s)$，连续映射立得

$$
n(\widehat{\rho}_n - 1)
  = \frac{\frac{1}{\sigma^2 n}\sum_{t=1}^n X_{t-1}Z_t}{\frac{1}{\sigma^2 n^2}\sum_{t=1}^n X_{t-1}^2}
  \xrightarrow{\;d\;}
  \frac{\int_0^1 B(s)\,\mathrm{d} B(s)}{\int_0^1 B(s)^2\,\mathrm{d} s}.
$$

(a) 展开残差方差 $\widehat{\sigma}_n^2=\frac{1}{n}\sum_{t=1}^n\bigl(Z_t-(\widehat{\rho}_n-1)X_{t-1}\bigr)^2$：

$$
\widehat{\sigma}_n^2
  = \frac{1}{n}\sum_{t=1}^{n} Z_t^2
    - 2(\widehat{\rho}_n-1)\frac{1}{n}\sum_{t=1}^{n} X_{t-1}Z_t
    + (\widehat{\rho}_n-1)^2\frac{1}{n}\sum_{t=1}^{n} X_{t-1}^2.
$$

由 (b) 已证 $\widehat{\rho}_n-1=O_p(n^{-1})$、$\frac{1}{n}\sum X_{t-1}Z_t=O_p(1)$、$\frac{1}{n}\sum X_{t-1}^2=O_p(n)$，故后两项均为 $O_p(n^{-1})\xrightarrow{{\mathbb{P}}}0$；而首项由大数律依概率收敛于 $\sigma^2$，从而 $\widehat{\sigma}_n^2\xrightarrow{{\mathbb{P}}}\sigma^2$。再由 Slutsky 定理立即得 $t$-统计量极限：

$$
t_n = \frac{\sigma}{\widehat{\sigma}_n}\cdot
    \frac{\frac{1}{\sigma^2 n}\sum_{t=1}^n X_{t-1}Z_t}{\bigl(\frac{1}{\sigma^2 n^2}\sum_{t=1}^n X_{t-1}^2\bigr)^{1/2}}
  \xrightarrow{\;d\;}
  \frac{\int_0^1 B(s)\,\mathrm{d} B(s)}{\bigl(\int_0^1 B(s)^2\,\mathrm{d} s\bigr)^{1/2}}.
$$

(c) 当回归加入截距项 $X_t=\alpha+\rho X_{t-1}+Z_t$ 时，由 Frisch–Waugh–Lovell 投影定理，OLS 斜率估计等价于将 $X_{t-1}$ 替换为去均值序列 $X_{t-1}-\bar{X}_{-1}$，其中 $\bar{X}_{-1}\coloneqq\frac{1}{n}\sum_{t=1}^n X_{t-1}=\sigma\sqrt{n}\int_0^1 B_n(u)\,\mathrm{d} u$。于是分母化为

$$
\frac{1}{\sigma^2 n^2}\sum_{t=1}^{n}(X_{t-1}-\bar{X}_{-1})^2
  = \int_0^1\left(B_n(s)-\int_0^1 B_n(u)\,\mathrm{d} u\right)^2\mathrm{d} s
  \xrightarrow{\;d\;} \int_0^1 B_\mu(s)^2\,\mathrm{d} s,
$$

分子化为（利用 $\sum_{t=1}^n Z_t=X_n$）

$$
\begin{aligned}
\frac{1}{\sigma^2 n}\sum_{t=1}^{n}(X_{t-1}-\bar{X}_{-1})Z_t
  &= \frac{1}{\sigma^2 n}\sum_{t=1}^{n} X_{t-1}Z_t
     - \left(\int_0^1 B_n(u)\,\mathrm{d} u\right) B_n(1) \\
  &\xrightarrow{\;d\;} \int_0^1 B(s)\,\mathrm{d} B(s)
     - \left(\int_0^1 B(u)\,\mathrm{d} u\right) B(1)
   = \tfrac12\bigl(B_\mu(1)^2-B_\mu(0)^2-1\bigr),
\end{aligned}
$$

同理 $\widehat{\sigma}_n^2\xrightarrow{{\mathbb{P}}}\sigma^2$，故积分形式极限中的被积函数 $B(s)$ 替换为 $B_\mu(s)$。由于 $B_\mu(s)$ 含有整条路径的平均值，分子按上述左端点和的极限理解，不能直接套用要求被积过程适应的 Itô 积分定义。

### 17.6

自包含 Monte Carlo 验证程序如下（同步检验独立随机游走伪回归、一阶差分回归与协整回归）：

```python
import numpy as np

rng = np.random.default_rng(176)
trials = 500

def ols_stats(x, y):
    xc = x - x.mean(axis=1, keepdims=True)
    yc = y - y.mean(axis=1, keepdims=True)
    sxx = np.sum(xc * xc, axis=1)
    syy = np.sum(yc * yc, axis=1)
    sxy = np.sum(xc * yc, axis=1)
    beta = sxy / sxx
    r2 = (sxy * sxy) / (sxx * syy)
    resid = yc - beta[:, None] * xc
    s2 = np.sum(resid * resid, axis=1) / (x.shape[1] - 2)
    tval = beta / np.sqrt(s2 / sxx)
    return beta, r2, tval

rej_prev = 0.0
coint_scaled = []
for n in (100, 400, 1600):
    X = np.cumsum(rng.normal(size=(trials, n)), axis=1)
    Y = np.cumsum(rng.normal(size=(trials, n)), axis=1)
    # 1. 独立随机游走伪回归
    _, r2, tval = ols_stats(X, Y)
    rej = float(np.mean(np.abs(tval) > 1.96))
    t_norm = float(np.mean(np.abs(tval)) / np.sqrt(n))
    r2_med = float(np.median(r2))
    assert rej > rej_prev and r2_med > 0.14
    assert 0.25 < t_norm < 0.70
    rej_prev = rej
    # 2. 一阶差分回归 (恢复正常 0.05 显著水平)
    _, _, td = ols_stats(np.diff(X, axis=1),
                         np.diff(Y, axis=1))
    rej_d = float(np.mean(np.abs(td) > 1.96))
    assert 0.02 < rej_d < 0.09
    # 3. 协整回归 (AR(1) 误差, 超一致收敛)
    eps = np.zeros((trials, n))
    en = rng.normal(size=(trials, n))
    for k in range(1, n):
        eps[:, k] = 0.5 * eps[:, k - 1] + en[:, k]
    bc, _, _ = ols_stats(X, 2.0 * X + eps)
    rmse_c = float(np.sqrt(np.mean((bc - 2.0) ** 2)))
    coint_scaled.append(n * rmse_c)
    print(f"n={n:4d}: R2_med={r2_med:.3f} rej={rej:.3f} "
          f"|t|/sqrt(n)={t_norm:.3f}")
    print(f"  diff_rej={rej_d:.3f} coint_nRMSE={n*rmse_c:.2f}")

assert rej_prev > 0.85
assert max(coint_scaled) / min(coint_scaled) < 1.5
```

**实际运行输出与解读**：

```text
n= 100: R2_med=0.172 rej=0.762 |t|/sqrt(n)=0.564
  diff_rej=0.058 coint_nRMSE=6.01
n= 400: R2_med=0.175 rej=0.884 |t|/sqrt(n)=0.552
  diff_rej=0.034 coint_nRMSE=6.92
n=1600: R2_med=0.174 rej=0.928 |t|/sqrt(n)=0.587
  diff_rej=0.040 coint_nRMSE=6.22
```

实验结果精确印证了命题 17.15：(1) 两条完全独立的随机游走直接回归时，决定系数中位数稳定在 $0.172$–$0.175$ 而不趋于 $0$，归一化统计量 $|t_{\widehat{\beta}}|/\sqrt{n}$ 稳定在 $0.55$–$0.59$ 证实 $|t_{\widehat{\beta}}|=O_p(\sqrt{n})$ 发散，导致虚假拒绝率随 $n$ 从 $76.2\%$ 攀升至 $92.8\%$；(2) 作一阶差分后拒绝率恢复至名义 $5\%$ 水平附近（$3.4\%$–$5.8\%$）；(3) 当两序列存在真实协整关系 $Y_t=2X_t+\varepsilon_t$ 时，$n\cdot\mathrm{RMSE}(\widehat{\beta})$ 稳定在 $6.0$–$6.9$，直接验证了斜率估计的超一致 $O(n^{-1})$ 收敛速率。

## 第 18 章\quad生存分析、鞅残差估计与非参数贝叶斯（Dirichlet 过程）

### 18.1

(1) 无右删失时，所有观测的退出均由失效事件引起，没有个体在事件时刻之间因删失离开风险集。设互异失效时刻为 $0 < t_1 < t_2 < \cdots < t_m$，则起始风险集规模 $n_1 = n$，且对任意相邻时刻满足精确递推关系

$$
n_{j+1} = n_j - d_j \qquad (j = 1,\dots,m-1), \qquad n_m - d_m = 0.
$$

对任意 $t \ge 0$：若 $t < t_1$，空乘积为 $1$，与 $\widehat{S}_n(t) = 1$ 一致；若 $t \ge t_m$，末项因子 $1 - d_m/n_m = 0$，故 $\widehat{S}_{\mathrm{KM}}(t) = 0 = \widehat{S}_n(t)$。当 $t_k \le t < t_{k+1}$（$1\le k\le m-1$）时，将 $n_j - d_j = n_{j+1}$ 代入 (18.4) 得望远镜相消：

$$
\widehat{S}_{\mathrm{KM}}(t)
  = \prod_{j=1}^k \frac{n_j - d_j}{n_j}
  = \prod_{j=1}^k \frac{n_{j+1}}{n_j}
  = \frac{n_{k+1}}{n_1}
  = \frac{n_{k+1}}{n}.
$$

由于 $n_{k+1} = \sum_{i=1}^n \mathbf{1}_{\{T_i \ge t_{k+1}\}} = \sum_{i=1}^n \mathbf{1}_{\{T_i > t\}}$，故 $\widehat{S}_{\mathrm{KM}}(t) = \frac{1}{n}\sum_{i=1}^n \mathbf{1}_{\{T_i > t\}} = 1 - \widehat{F}_n(t)$，即使存在并列结值（$d_j > 1$）亦完全精确成立。

(2) 对 $t_k \le t < t_{k+1}$，利用部分分式分解与 $n_j - d_j = n_{j+1}$ 化简 Greenwood 方差 (18.6)：

$$
\begin{aligned}
\widehat{\operatorname{Var}}\bigl(\widehat{S}_{\mathrm{KM}}(t)\bigr)
  &= \widehat{S}_{\mathrm{KM}}(t)^2 \sum_{j=1}^k \frac{d_j}{n_j(n_j - d_j)} \\
  &= \left(\frac{n_{k+1}}{n}\right)^2 \sum_{j=1}^k \left(\frac{1}{n_j - d_j} - \frac{1}{n_j}\right) \\
  &= \left(\frac{n_{k+1}}{n}\right)^2 \sum_{j=1}^k \left(\frac{1}{n_{j+1}} - \frac{1}{n_j}\right) \\
  &= \left(\frac{n_{k+1}}{n}\right)^2 \left(\frac{1}{n_{k+1}} - \frac{1}{n}\right)
   = \frac{n_{k+1}(n - n_{k+1})}{n^3} \\
  &= \frac{\widehat{S}_n(t)\bigl(1 - \widehat{S}_n(t)\bigr)}{n}.
\end{aligned}
$$

当 $t < t_1$ 或 $t \ge t_m$ 时两端均为 $0$（在末次失效时，Greenwood 式按上一步已化简的表达式取极限）。因此无删失情形下 Greenwood 公式精确退化为二项比例估计 $\widehat{S}_n(t)$ 的标准抽样方差估计。

### 18.2

对每个 $i\in\{1,\dots,n\}$，定义示性变量 $\xi_i \coloneqq \mathbf{1}\{X_i \notin \{X_1,\dots,X_{i-1}\}\}$ 表示第 $i$ 个样本是否取到一个全新值（约定 $\xi_1 = 1$），则互异取值个数满足 $K_n = \sum_{i=1}^n \xi_i$。

由 Blackwell–MacQueen 预测律 (18.15)，给定前 $i-1$ 个观测 $X_1,\dots,X_{i-1}$ 后，$X_i$ 以概率 $\frac{\alpha}{\alpha+i-1}$ 从基测度 $G_0$ 中独立抽取，以概率 $\frac{i-1}{\alpha+i-1}$ 重复之前某个取值。因为 $G_0$ 无原子，从 $G_0$ 新抽的值落入有限集 $\{X_1,\dots,X_{i-1}\}$ 的概率为 $0$，于是

$$
{\mathbb{P}}(\xi_i = 1 \mid X_1,\dots,X_{i-1}) = \frac{\alpha}{\alpha + i - 1}.
$$

该条件概率为确定性常数，与历史 $(X_1,\dots,X_{i-1})$（从而与 $\xi_1,\dots,\xi_{i-1}$）完全无关。由此 $\xi_1,\dots,\xi_n$ 相互独立，且 $\xi_i \sim \mathrm{Bernoulli}\bigl(\frac{\alpha}{\alpha+i-1}\bigr)$。立得精确期望与方差：

$$
\mathbb{E}[K_n] = \sum_{i=1}^n \frac{\alpha}{\alpha + i - 1}, \qquad
  \operatorname{Var}(K_n) = \sum_{i=1}^n \frac{\alpha(i - 1)}{(\alpha + i - 1)^2}.
$$

利用单调递减函数 $x\mapsto \frac{\alpha}{\alpha+x}$ 的积分夹逼：

$$
\alpha\ln\frac{\alpha + n}{\alpha}
  = \int_0^n \frac{\alpha\,\mathrm{d} x}{\alpha + x}
  \le \sum_{i=1}^n \frac{\alpha}{\alpha + i - 1}
  \le 1 + \int_0^{n-1} \frac{\alpha\,\mathrm{d} x}{\alpha + x}
  = 1 + \alpha\ln\frac{\alpha + n - 1}{\alpha},
$$

故 $\mathbb{E}[K_n] = \alpha\ln n + O(1)$。同时方差满足 $\operatorname{Var}(K_n) \le \sum_{i=1}^n \frac{\alpha}{\alpha+i-1} = \mathbb{E}[K_n] = O(\ln n)$。对任意 $\varepsilon > 0$，当 $n$ 充分大时 $\bigl|\frac{\mathbb{E}[K_n]}{\ln n} - \alpha\bigr| < \frac{\varepsilon}{2}$，应用 Chebyshev 不等式：

$$
{\mathbb{P}}\!\left(\left|\frac{K_n}{\ln n} - \alpha\right| \ge \varepsilon\right)
  \le {\mathbb{P}}\!\left(\left|K_n - \mathbb{E}[K_n]\right| \ge \frac{\varepsilon}{2}\ln n\right)
  \le \frac{4\operatorname{Var}(K_n)}{\varepsilon^2 (\ln n)^2}
  = O\!\left(\frac{1}{\ln n}\right) \to 0,
$$

从而 $K_n / \ln n \xrightarrow{{\mathbb{P}}} \alpha$。

### 18.3

(1) 由定理 18.8，后验分布为 $P \mid X_{1:n} \sim \mathrm{DP}(\alpha_n, G_n)$，其中 $\alpha_n \coloneqq \alpha + n$，后验基测度 $G_n \coloneqq \frac{\alpha}{\alpha+n}G_0 + \frac{n}{\alpha+n}{\mathbb{P}}_n$。令 $w_n \coloneqq \frac{\alpha}{\alpha+n}\in(0,1)$，对任意 $A\in\mathcal{B}$ 代入 (18.12)，即得后验均值与方差：

$$
\begin{aligned}
\widehat{p}_n(A) &\coloneqq \mathbb{E}[P(A)\mid X_{1:n}] = G_n(A) = w_n G_0(A) + (1 - w_n){\mathbb{P}}_n(A), \\
  \operatorname{Var}\bigl(P(A)\mid X_{1:n}\bigr) &= \frac{\widehat{p}_n(A)\bigl(1 - \widehat{p}_n(A)\bigr)}{\alpha + n + 1}.
\end{aligned}
$$

显然 $\widehat{p}_n(A)$ 是先验概率 $G_0(A)$ 与经验频率 ${\mathbb{P}}_n(A)$ 的精确凸组合，权重由先验等效样本量 $\alpha$ 与实际样本量 $n$ 决定。

(2) 给定样本 $X_{1:n}$，后验均方误差按“后验方差 + 偏差平方”分解：

$$
\mathbb{E}\bigl[(P(A) - P_0(A))^2 \mid X_{1:n}\bigr]
  = \operatorname{Var}(P(A)\mid X_{1:n}) + \bigl(\widehat{p}_n(A) - P_0(A)\bigr)^2.
$$

第一项恒满足 $\operatorname{Var}(P(A)\mid X_{1:n}) \le \frac{1}{4(\alpha + n + 1)}$（因 $p(1-p)\le\frac{1}{4}$）。对第二项，在 $X_1,\dots,X_n \stackrel{\mathrm{i.i.d.}}{\sim} P_0$ 下有 $\mathbb{E}_{P_0^n}[{\mathbb{P}}_n(A)] = P_0(A)$ 与 $\operatorname{Var}_{P_0^n}({\mathbb{P}}_n(A)) = \frac{P_0(A)(1-P_0(A))}{n}$，故展开得

$$
\begin{aligned}
&\mathbb{E}_{P_0^n}\Bigl[\bigl(\widehat{p}_n(A) - P_0(A)\bigr)^2\Bigr] \\
  &\qquad = \left(\frac{\alpha}{\alpha+n}\bigl(G_0(A)-P_0(A)\bigr)\right)^2
          + \left(\frac{n}{\alpha+n}\right)^2\frac{P_0(A)(1-P_0(A))}{n} \\
  &\qquad \le \frac{\alpha^2}{(\alpha+n)^2} + \frac{n}{4(\alpha+n)^2}.
\end{aligned}
$$

两项相加即证

$$
\mathbb{E}_{P_0^n}\Bigl[\mathbb{E}\bigl[(P(A)-P_0(A))^2 \mid X_{1:n}\bigr]\Bigr]
  \le \frac{1}{4(\alpha+n+1)} + \frac{\alpha^2 + n/4}{(\alpha+n)^2}
  = O\!\left(\frac{1}{n}\right).
$$

对任意 $\varepsilon > 0$，在后验分布下应用 Markov 不等式得 $\Pi_n(\{|P(A)-P_0(A)| > \varepsilon\}\mid X_{1:n}) \le \varepsilon^{-2}\mathbb{E}[(P(A)-P_0(A))^2\mid X_{1:n}]$，再取 $P_0^n$-期望即见其以 $O(n^{-1})$ 速率趋于 $0$，从而依 $P_0^n$-概率收敛至 $0$。

### 18.4

记 $t' \coloneqq t\wedge\tau_n$，则在 $(0, t']$ 上恒有 $Y(s)\ge 1$ 与 $J(s)=1$。因 $H$ 连续，函数 $V(s) \coloneqq 1/S(s) = e^{H(s)}$ 连续且有界变差，其 Stieltjes 微分为 $\mathrm{d} V(s) = e^{H(s)}\,\mathrm{d} H(s) = \frac{\mathrm{d} H(s)}{S(s)}$。另一方面，$\widehat{S}_{\mathrm{KM}}(s)$ 是右连续阶梯函数，仅在失效时刻 $t_j \le t'$ 产生跳跃：

$$
\Delta \widehat{S}_{\mathrm{KM}}(t_j)
  = \widehat{S}_{\mathrm{KM}}(t_j-) \left(1 - \frac{d_j}{n_j} - 1\right)
  = -\widehat{S}_{\mathrm{KM}}(t_j-)\frac{\Delta N(t_j)}{Y(t_j)},
$$

即 $\mathrm{d}\widehat{S}_{\mathrm{KM}}(s) = -\widehat{S}_{\mathrm{KM}}(s-)\frac{\mathrm{d} N(s)}{Y(s)}$。对 $U(s)=\widehat{S}_{\mathrm{KM}}(s)$ 与连续函数 $V(s)=1/S(s)$ 逐段应用微积分基本定理（或 Stieltjes 分部积分，且 $U(0)V(0)=1$）：

$$
\begin{aligned}
Z_n(t) \coloneqq \frac{\widehat{S}_{\mathrm{KM}}(t')}{S(t')} - 1
  &= \int_{(0, t']} \widehat{S}_{\mathrm{KM}}(s-)\,\mathrm{d} V(s) + \int_{(0, t']} V(s)\,\mathrm{d}\widehat{S}_{\mathrm{KM}}(s) \\
  &= \int_{(0, t']} \frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\left(\mathrm{d} H(s) - \frac{\mathrm{d} N(s)}{Y(s)}\right) \\
  &= -\int_{(0, t]} \frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\frac{J(s)}{Y(s)}\bigl(\mathrm{d} N(s) - Y(s)\,\mathrm{d} H(s)\bigr) \\
  &= -\int_{(0, t]} K(s)\,\mathrm{d} M(s),
\end{aligned}
$$

其中被积函数 $K(s) \coloneqq \frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\frac{J(s)}{Y(s)}$ 左连续且 $(\mathcal{F}_s)$-适应（故可预测），并在 $[0,t]$ 上被 $1/S(t)$ 一致有界。

由定理 18.2，$\mathrm{d}\langle M\rangle(s) = Y(s)\,\mathrm{d} H(s)$，于是 $Z_n(t)$ 的精确可预测二次变差为

$$
\langle Z_n\rangle(t)
  = \int_0^t K(s)^2\,\mathrm{d}\langle M\rangle(s)
  = \int_0^t \left(\frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\right)^2 \frac{J(s)}{Y(s)}\,\mathrm{d} H(s).
$$

若 ${\mathbb{P}}(\widetilde T_i\ge t)>0$ 且样本同分布，则当 $n\to\infty$ 时，$\widehat{S}_{\mathrm{KM}}(s-)/S(s) \xrightarrow{{\mathbb{P}}} 1$，故 $\operatorname{Var}(\widehat{S}_{\mathrm{KM}}(t)) \approx S(t)^2 \int_0^t \frac{J(s)}{Y(s)}\,\mathrm{d} H(s)$。在离散事件时刻 $t_j$，条件失效比例 $\widehat{q}_j = d_j/n_j$ 服从近似二项模型 $\mathrm{Bin}(n_j, q_j)/n_j$，其方差为 $q_j(1-q_j)/n_j$；由 Delta 方法，$\ln(1 - \widehat{q}_j)$ 的条件方差为

$$
\operatorname{Var}\bigl(\ln(1 - \widehat{q}_j) \mid \mathcal{F}_{t_j-}\bigr)
  \approx \frac{q_j(1-q_j)/n_j}{(1-q_j)^2}
  = \frac{q_j}{n_j(1-q_j)}.
$$

代入 $\widehat{q}_j = d_j/n_j$ 恰得增量 $\frac{d_j}{n_j(n_j-d_j)}$：当 $d_j \ll n_j$ 时它与 Nelson–Aalen 替代增量 $d_j/n_j^2$ 一阶等价，且在无删失情形下即使出现结值也能够精确匹配二项方差（见习题 18.1）。

### 18.5

(1) 定义受限归一化概率测度 $\widetilde{\Pi}(\mathrm{d} p) \coloneqq \Pi(\mathrm{d} p) / \Pi(B_n)$（支集于 $B_n$）。由于 $D_n \ge \Pi(B_n)\int_{B_n}\prod_{i=1}^n \frac{p(X_i)}{p_0(X_i)}\,\mathrm{d}\widetilde{\Pi}(p)$，两边取对数并对凹函数 $\ln$ 应用 Jensen 不等式：

$$
\ln\frac{D_n}{\Pi(B_n)}
  \ge \int_{B_n} \sum_{i=1}^n \ln\frac{p(X_i)}{p_0(X_i)}\,\mathrm{d}\widetilde{\Pi}(p)
  = \sum_{i=1}^n Z_i,
$$

其中 $Z_i \coloneqq \int_{B_n} \ln\frac{p(X_i)}{p_0(X_i)}\,\mathrm{d}\widetilde{\Pi}(p)$ 在 $P_0^n$ 下独立同分布。利用 Fubini 定理与 $B_n = B_{\mathrm{KL}}(p_0, \varepsilon_n)$ 的定义计算均值与方差：

$$
\begin{aligned}
\mathbb{E}_{P_0}[Z_1] &= -\int_{B_n} \mathrm{KL}(p_0\|p)\,\mathrm{d}\widetilde{\Pi}(p) \ge -\varepsilon_n^2, \\
  \operatorname{Var}_{P_0}(Z_1) &\le \mathbb{E}_{P_0}[Z_1^2]
  \le \int_{B_n} \mathbb{E}_{P_0}\!\left[\Bigl(\ln\frac{p_0(X_1)}{p(X_1)}\Bigr)^2\right]\mathrm{d}\widetilde{\Pi}(p) \\
  &= \int_{B_n} V_2(p_0\|p)\,\mathrm{d}\widetilde{\Pi}(p) \le \varepsilon_n^2,
\end{aligned}
$$

其中第二行对凸函数 $u\mapsto u^2$ 再次应用了 Jensen 不等式。由此事件 $\{D_n \le \Pi(B_n)e^{-(1+K)n\varepsilon_n^2}\}$ 包含于 $\{\sum_{i=1}^n Z_i \le -(1+K)n\varepsilon_n^2\} \subseteq \{\sum_{i=1}^n(Z_i - \mathbb{E}_{P_0}[Z_i]) \le -K n\varepsilon_n^2\}$。应用 Chebyshev 不等式即得

$$
{\mathbb{P}}_{P_0^n}\!\left(D_n \le \Pi(B_n)e^{-(1+K)n\varepsilon_n^2}\right)
  \le \frac{n\operatorname{Var}_{P_0}(Z_1)}{(K n\varepsilon_n^2)^2}
  \le \frac{1}{K^2 n\varepsilon_n^2}.
$$

(2) 取 $K=1$，记好事件 $\mathcal{A}_n \coloneqq \{D_n > \Pi(B_n) e^{-2n\varepsilon_n^2}\}$。由 (1) 知 ${\mathbb{P}}_{P_0^n}(\mathcal{A}_n^c) \le (n\varepsilon_n^2)^{-1}$，而在 $\mathcal{A}_n$ 上结合 $\Pi(B_n)\ge e^{-C n\varepsilon_n^2}$ 有 $D_n > e^{-(C+2)n\varepsilon_n^2}$。

记目标尾集 $U_n^c \coloneqq \{p\in\mathcal{P} : d_H(p,p_0) > M\varepsilon_n\}$（要求 $M \ge 2$），拆为 $\mathcal{P}_n^c$ 与 $E_n \coloneqq \mathcal{P}_n \cap U_n^c$。取 $\mathcal{P}_n$ 的最小 $(\varepsilon_n/2)$-覆盖（球数 $N \le \exp(C_1 n\varepsilon_n^2)$）；对每个与 $E_n$ 相交的覆盖球，任取交点 $p_k \in E_n$，则以 $p_k$ 为心、半径 $\varepsilon_n \le M\varepsilon_n/2$ 的 Hellinger 球必覆盖原球，故 $E_n \subseteq \bigcup_{k=1}^{N'} B_H(p_k, M\varepsilon_n/2)$（$N'\le N$）且每个球心满足 $d_H(p_0, p_k) > M\varepsilon_n$。对每个球应用引理 18.15（取 $\varepsilon = M\varepsilon_n$）得检验 $\phi_{n,k}$，令 $\phi_n \coloneqq \max_{1\le k\le N'}\phi_{n,k}$。则

$$
\mathbb{E}_{P_0^n}[\phi_n] \le N e^{-M^2 n\varepsilon_n^2 / 4} \le e^{(C_1 - M^2/4)n\varepsilon_n^2},
  \quad
  \sup_{p\in E_n}\mathbb{E}_{P^n}[1-\phi_n] \le e^{-M^2 n\varepsilon_n^2 / 4}.
$$

将后验期望按 $\mathcal{A}_n^c$、$\phi_n$ 与 $(1-\phi_n)\mathbf{1}_{\mathcal{A}_n}$ 分裂并利用 Fubini 定理：

$$
\begin{aligned}
&\mathbb{E}_{P_0^n}\bigl[\Pi_n(U_n^c\mid X_{1:n})\bigr] \\
  &\quad \le {\mathbb{P}}_{P_0^n}(\mathcal{A}_n^c) + \mathbb{E}_{P_0^n}[\phi_n]
         + e^{(C+2)n\varepsilon_n^2}\Bigl(\Pi(\mathcal{P}_n^c) + \sup_{p\in E_n}\mathbb{E}_{P^n}[1-\phi_n]\Bigr) \\
  &\quad \le \frac{1}{n\varepsilon_n^2} + e^{(C_1 - M^2/4)n\varepsilon_n^2} + e^{-n\varepsilon_n^2} + e^{(C+2 - M^2/4)n\varepsilon_n^2}.
\end{aligned}
$$

显式选取 $M(C, C_1) \coloneqq \max\bigl(2,\, 2\sqrt{\max(C_1, C+2) + 1}\bigr)$，则上述最后三项均被 $e^{-n\varepsilon_n^2}$ 控制，从而总上界为 $\frac{1}{n\varepsilon_n^2} + 3 e^{-n\varepsilon_n^2} \xrightarrow{n\to\infty} 0$。

### 18.6

当对照组 $h_0(t)\equiv 1$、处理组 $h_1(t) = (k/\lambda)(t/\lambda)^{k-1}$（$k=2.5, \lambda=1.2$）时，解 $h_1(t^*) = 1$ 得风险交叉时刻 $t^* = \lambda(\lambda/k)^{1/(k-1)} \approx 0.736$：在 $t < t^*$ 时处理组风险显著低于对照组，在 $t > t^*$ 后则反超。自包含验证程序如下：

```python
import numpy as np
from scipy.stats import chi2

rng = np.random.default_rng(1806)
n0, n1 = 800, 800
k_w, lam_w = 2.5, 1.2
# 对照组 Exp(1), 处理组 Weibull(k=2.5, lam=1.2)
T0 = rng.exponential(scale=1.0, size=n0)
T1 = lam_w * rng.weibull(k_w, size=n1)
T = np.concatenate([T0, T1])
x = np.concatenate([np.zeros(n0), np.ones(n1)])
C = rng.exponential(scale=1.0 / 0.3, size=n0 + n1)
Y = np.minimum(T, C)
d = (T <= C).astype(int)

t_cross = lam_w * (lam_w / k_w) ** (1.0 / (k_w - 1.0))

def km_curve(time, ev):
    ut = np.sort(np.unique(time[ev == 1]))
    s = np.empty(len(ut))
    cur = 1.0
    for j, t in enumerate(ut):
        nr = np.sum(time >= t)
        de = np.sum((time == t) & (ev == 1))
        cur *= (1.0 - de / nr)
        s[j] = cur
    return ut, s

def eval_step(ut, s, t0):
    i = np.searchsorted(ut, t0, side="right") - 1
    return 1.0 if i < 0 else float(s[i])

ut0, s0_km = km_curve(Y[x == 0], d[x == 0])
ut1, s1_km = km_curve(Y[x == 1], d[x == 1])

# Cox 偏似然 Newton 求解器与 Breslow 基准累加风险
ord_i = np.argsort(-Y)
ys, ds, xs = Y[ord_i], d[ord_i], x[ord_i]
beta = 0.0
for _ in range(15):
    w = np.exp(beta * xs)
    s0c = np.cumsum(w)
    s1c = np.cumsum(w * xs)
    s2c = np.cumsum(w * xs * xs)
    ev = ds == 1
    mu = s1c[ev] / s0c[ev]
    var = s2c[ev] / s0c[ev] - mu ** 2
    step = float(np.sum(xs[ev] - mu) / np.sum(var))
    beta += step
    if abs(step) < 1e-10:
        break

w_fin = np.exp(beta * xs)
s0_fin = np.cumsum(w_fin)
ev_t = ys[ds == 1][::-1]
H0_cum = np.cumsum((1.0 / s0_fin[ds == 1])[::-1])

def cox_s1(t0):
    i = np.searchsorted(ev_t, t0, side="right") - 1
    h0_val = 0.0 if i < 0 else float(H0_cum[i])
    return float(np.exp(-h0_val * np.exp(beta)))

def logrank(time, ev, grp):
    ut = np.sort(np.unique(time[ev == 1]))
    U, V = 0.0, 0.0
    for t in ut:
        r0 = np.sum((time >= t) & (grp == 0))
        r1 = np.sum((time >= t) & (grp == 1))
        rt = r0 + r1
        d1 = np.sum((time == t) & (ev == 1) & (grp == 1))
        dt = np.sum((time == t) & (ev == 1))
        if rt > 1:
            U += d1 - dt * (r1 / rt)
            V += (r0 * r1 * dt * (rt - dt)
                  / (rt ** 2 * (rt - 1.0)))
    stat = float((U ** 2) / V)
    return stat, float(chi2.sf(stat, df=1))

lr_all, p_all = logrank(Y, d, x)
Y_ear = np.minimum(Y, t_cross)
d_ear = d * (Y <= t_cross)
lr_ear, p_ear = logrank(Y_ear, d_ear, x)

print(f"t_cross={t_cross:.3f}, Cox_beta={beta:.3f}")
errs_km, errs_cox = [], []
for t_pt in (0.4, 1.6):
    s1_true = float(np.exp(-(t_pt / lam_w) ** k_w))
    skm = eval_step(ut1, s1_km, t_pt)
    scx = cox_s1(t_pt)
    ekm, ecx = abs(skm - s1_true), abs(scx - s1_true)
    errs_km.append(ekm)
    errs_cox.append(ecx)
    print(f"t={t_pt:.1f}: true={s1_true:.3f} KM={skm:.3f} "
          f"(e={ekm:.3f}) Cox={scx:.3f} (e={ecx:.3f})")
print(f"LogRank full: chi2={lr_all:.2f} p={p_all:.3f}")
print(f"LogRank t<=t*: chi2={lr_ear:.2f} p={p_ear:.2e}")
assert max(errs_km) < 0.03 and min(errs_cox) > 0.04
assert errs_cox[0] > 5.0 * errs_km[0]
assert lr_ear > 10.0 * lr_all and p_ear < 1e-10
```

**实际运行输出与解读**：

```text
t_cross=0.736, Cox_beta=-0.098
t=0.4: true=0.938 KM=0.928 (e=0.010) Cox=0.819 (e=0.119)
t=1.6: true=0.128 KM=0.117 (e=0.011) Cox=0.178 (e=0.050)
LogRank full: chi2=2.70 p=0.100
LogRank t<=t*: chi2=122.69 p=1.63e-28
```

实测结果清晰揭示了违背比例风险假设时的双重失效：(1) 常系数 Cox 模型将早期的保护效应与晚期的超额风险强行折衷为近似零系数 $\widehat\beta = -0.098$，导致在交叉前 $t=0.4$ 处严重低估处理组生存率（Cox $0.819$ vs 真值 $0.938$，误差 $0.119$ 为 KM 误差 $0.010$ 的近 $12$ 倍），而在交叉后 $t=1.6$ 处又系统性高估生存率（Cox $0.178$ vs 真值 $0.128$，相对误差高达 $39\%$）；相反，完全非参数的 KM 曲线在两个时刻均保持约 $0.01$ 的高精度。(2) 全程 Log-rank 检验因正负得分贡献在 $t^* = 0.736$ 两侧相互抵消，统计量坍缩至 $\chi^2 = 2.70$（$p=0.100$），在 $5\%$ 显著性水平下甚至无法拒绝同分布零假设；而截断至早期窗口 $t\le t^*$ 的 Log-rank 检验立即可测出极强差异（$\chi^2 = 122.69,\, p=1.63\times 10^{-28}$）。

## 第 19 章\quad代数统计、图模型 Markov 性质与奇异学习理论

### 19.1

按顺序 $(11, 12, 21, 22)$ 排列 $2\times 2$ 列联表的四个格子，两个行边缘和与两个列边缘和对应的 $4\times 4$ 设计矩阵为

$$
A = \begin{pmatrix}
    1 & 1 & 0 & 0 \\
    0 & 0 & 1 & 1 \\
    1 & 0 & 1 & 0 \\
    0 & 1 & 0 & 1
  \end{pmatrix}.
$$

显然前两行之和等于后两行之和等于 $\mathbf{1}_4^T$，且前三行线性无关，故 $\operatorname{rank}(A) = 3$，且 $\mathbf{1}_4^T\in\mathrm{row}(A)$。环同态 $\phi_A:{\mathbb{K}}[p_{11},p_{12},p_{21},p_{22}]\to{\mathbb{K}}[r_1,r_2,c_1,c_2]$ 由 $\phi_A(p_{ij}) = r_i c_j$ 给出。

直接解齐次线性方程组 $Au = 0$ 得整数核为一维格 $\ker_{\mathbb{Z}}(A) = {\mathbb{Z}}\cdot v$，其中 $v = (1,-1,-1,1)^T$（$v^+=(1,0,0,1)^T$，$v^-=(0,1,1,0)^T$）。记 $J \coloneqq \langle p_{11}p_{22} - p_{12}p_{21}\rangle \subseteq I_A = \ker\phi_A$。由定理 19.5 证明中的向量空间张成结论，$I_A$ 由所有满足 $Au = Aw$ 的二项式 $p^u - p^w$ 线性张成。对任一此类二项式，必存在整数 $k\in{\mathbb{Z}}$ 使 $u - w = k v$；不妨设 $k\ge 1$（$k=0$ 平凡，$k<0$ 仅差一负号）。由于 $v^+$ 与 $v^-$ 支集不相交，逐分量取 $\alpha \coloneqq \min(u, w)\in{\mathbb{Z}}_{\ge 0}^4$，必有 $u = \alpha + k v^+$ 且 $w = \alpha + k v^-$，于是

$$
\begin{aligned}
p^u - p^w
  &= p^\alpha\bigl((p_{11}p_{22})^k - (p_{12}p_{21})^k\bigr) \\
  &= p^\alpha(p_{11}p_{22} - p_{12}p_{21})\sum_{j=0}^{k-1}(p_{11}p_{22})^{k-1-j}(p_{12}p_{21})^j \in J.
\end{aligned}
$$

故 $I_A = J = \langle p_{11}p_{22} - p_{12}p_{21}\rangle$。由 Diaconis–Sturmfels 定理，极小 Markov 基仅含单个基本 $2\times 2$ 移动 $\mathcal{B} = \{(1,-1,-1,1)^T\}$（对角格加 $1$、反对角格减 $1$）。

对最大似然度，Birch 方程 $Ap = A\bar{u}$ 与独立方程 $p_{11}p_{22} = p_{12}p_{21}$ 联立（记经验行边缘和 $\bar{u}_{i+}$ 与列边缘和 $\bar{u}_{+j}$）给出唯一解 $\widehat{p}_{ij} = \bar{u}_{i+}\bar{u}_{+j}$（只需验证 $\widehat{p}_{11}+\widehat{p}_{12} = \bar{u}_{1+}(\bar{u}_{+1}+\bar{u}_{+2}) = \bar{u}_{1+}$ 等等，且 $\widehat{p}_{11}\widehat{p}_{22} = \widehat{p}_{12}\widehat{p}_{21}$）。因为 MLE 是数据的唯一有理封闭公式，故 $\mathrm{MLdeg} = 1$。

### 19.2

将三元正定协方差阵 $\Sigma\succ 0$ 按 $\{1,2\}$ 与 $\{3\}$ 分块写为

$$
\Sigma = \begin{pmatrix} B & c \\ c^T & \sigma_{33} \end{pmatrix}, \qquad
  B \coloneqq \begin{pmatrix} \sigma_{11} & \sigma_{12} \\ \sigma_{12} & \sigma_{22} \end{pmatrix}, \quad
  c \coloneqq \begin{pmatrix} \sigma_{13} \\ \sigma_{23} \end{pmatrix}.
$$

由多元正态条件分布公式（或 Schur 补分解），给定 $Z$ 时 $(X,Y)^T$ 的 $2\times 2$ 条件协方差矩阵为

$$
\begin{aligned}
\Sigma_{XY\mid Z}
  &= B - \frac{1}{\sigma_{33}} c c^T \\
  &= \frac{1}{\sigma_{33}}
     \begin{pmatrix}
       \sigma_{11}\sigma_{33} - \sigma_{13}^2 & \sigma_{12}\sigma_{33} - \sigma_{13}\sigma_{23} \\
       \sigma_{12}\sigma_{33} - \sigma_{13}\sigma_{23} & \sigma_{22}\sigma_{33} - \sigma_{23}^2
     \end{pmatrix}.
\end{aligned}
$$

另一方面，按分块矩阵求逆公式，精度矩阵 $\Theta = \Sigma^{-1}$ 的左上 $2\times 2$ 子块 $\Theta_{XY} \coloneqq \bigl(\begin{smallmatrix}\Theta_{11}&\Theta_{12}\\\Theta_{12}&\Theta_{22}\end{smallmatrix}\bigr)$ 恰好等于 Schur 补的逆阵 $\Sigma_{XY\mid Z}^{-1}$。因此对 $2\times 2$ 正定矩阵 $\Theta_{XY}$ 直接求逆得

$$
\Sigma_{XY\mid Z} = \Theta_{XY}^{-1}
  = \frac{1}{\Theta_{11}\Theta_{22} - \Theta_{12}^2}
    \begin{pmatrix}
      \Theta_{22} & -\Theta_{12} \\
      -\Theta_{12} & \Theta_{11}
    \end{pmatrix}.
$$

因为 $(X,Y)\mid Z$ 服从二元高斯分布，故 $X\perp\!\!\!\perp Y\mid Z$ 当且仅当条件协方差 $(\Sigma_{XY\mid Z})_{12} = 0$。对照上述两个等价表达式的 $(1,2)$ 元（注意 $\sigma_{33} > 0$ 且 $\det\Theta_{XY} = \Theta_{11}\Theta_{22}-\Theta_{12}^2 > 0$），立得

$$
X\perp\!\!\!\perp Y\mid Z
  \iff \Theta_{12} = 0
  \iff \sigma_{12}\sigma_{33} - \sigma_{13}\sigma_{23} = 0.
$$

进一步代入第二个表达式的对角元与非对角元，即得偏相关系数公式：

$$
\rho_{XY\cdot Z}
  = \frac{(\Sigma_{XY\mid Z})_{12}}{\sqrt{(\Sigma_{XY\mid Z})_{11}(\Sigma_{XY\mid Z})_{22}}}
  = \frac{-\Theta_{12}}{\sqrt{\Theta_{22}\Theta_{11}}}.
$$

### 19.3

(a) 在 $2\times 2\times 2$ 无三阶交互设计矩阵 $A\in\{0,1\}^{12\times 8}$ 中，全部 $12$ 个二维边缘和包含 $1$ 个总和约束、$3$ 个独立一维边缘自由度与 $3$ 个独立二维交互自由度（给定总和与一维边缘后，每张二维边缘表还需一个独立格值即可确定），故 $\operatorname{rank}(A) = 7$。由于 $\mathbf{1}_8^T\in\mathrm{row}(A)$，全部 $8$ 个列向量 $a_{ijk}$ 均位于超平面 $\{y\in{\mathbb{R}}^{12} : y_1+y_2+y_3+y_4 = 1\}$ 内，因此边缘多面体 $P_A = \mathrm{conv}\{a_{ijk}\}$ 的仿射维数为 $\operatorname{rank}(A) - 1 = 6$。

因为 $\dim\ker(A) = 8 - 7 = 1$，列向量间在标量倍意义下存在唯一仿射依赖关系（电路）：

$$
a_{000} + a_{011} + a_{101} + a_{110}
  = a_{001} + a_{010} + a_{100} + a_{111},
$$

即对应奇偶支集 $C_+ \coloneqq \{000,011,101,110\}$ 与 $C_- \coloneqq \{001,010,100,111\}$。任一列向量都不可能表示为其余 $7$ 列的凸组合（因为唯一仿射关系有 $4$ 个正系数与 $4$ 个负系数，不可能仅含 $1$ 个负系数），故全部 $8$ 列均为 $P_A$ 的顶点。由电路多面体结构（$6$ 维空间中 $8$ 个顶点具唯一平衡电路 $C_+\sqcup C_-$），一个真子集 $F\subsetneq\{0,1\}^3$ 为 $P_A$ 的维面（$5$ 维极大真脸）当且仅当其补集恰好从 $C_+$ 与 $C_-$ 各取 $1$ 个顶点，因此共有 $|C_+|\cdot|C_-| = 4\times 4 = 16$ 个维面，每个维面均为由 $6$ 个仿射无关顶点张成的 $5$-单纯形。

(b) 令 $u_{000} = u_{111} = 0$，其余 $6$ 格均取 $1$（$N = 6$，$\bar{u} = u/6$）。直接求和可见：

$$
u_{00+}=u_{0+0}=u_{+00}=u_{11+}=u_{1+1}=u_{+11}=1,
$$

其余 $6$ 个二维边缘和（如 $u_{01+}=u_{010}+u_{011}=2$）均等于 $2$，故全部 $12$ 个二维边缘和均严格为正。将 $\bar{u}$ 代入恒等式 (19.4) 的左端：

$$
(\bar{u}_{00+}+\bar{u}_{0+0}+\bar{u}_{+00}) + (\bar{u}_{11+}+\bar{u}_{1+1}+\bar{u}_{+11}) - 1
  = \frac{6}{6} - 1 = 0.
$$

因此任何满足 $Ap = A\bar{u}$ 的概率分布 $p\in\Delta_7$ 均须满足 $2p_{000} + 2p_{111} = 0$，即 $p_{000}=p_{111}=0$。这说明 $\bar{t} = A\bar{u}$ 落在补集为 $\{000,111\}$（恰分属 $C_+$ 与 $C_-$）的边界维面 $F = \{000,111\}^c$ 的相对内部，而不属于 $\mathrm{relint}(P_A)$。由 Birch 定理（定理 19.2(1)），开模型 $\mathcal{M}_A$ 中不存在 MLE。在扩展闭包 $\overline{\mathcal{M}}_A$ 上，由于 $F$ 的 $6$ 个顶点仿射无关，满足 $Ap = A\bar{u}$ 且支集在 $F$ 内的分布唯一，即 $\widehat{p} = \bar{u}$（$\widehat{p}_{000}=\widehat{p}_{111}=0$，其余 $6$ 格全为 $\frac{1}{6}$）；又 $\widehat{p}$ 显然满足环面方程 $p_{000}p_{011}p_{101}p_{110} = p_{001}p_{010}p_{100}p_{111} = 0$，故由定理 19.2(2) 知 $\widehat{p}=\bar{u}$ 即为 $\overline{\mathcal{M}}_A$ 上的唯一精确 MLE。

### 19.4

因先验 $\varphi\equiv\frac{1}{4}$ 为正定常函数，无须额外消解先验因子，只需在原点 $(0,0)$ 处依次作三次吹胀，使 $K(x,y)=(x^2-y^3)^2$ 与总 Jacobian 行列式同时化为法正交叉单项式形式。

**第一步（在原点 $(0,0)$ 吹胀）**：以两张标准图卡覆盖：

- *图卡 1a*：$x = x_1 y_1,\; y = y_1$，Jacobian 为 $|y_1|$，代换得 $K = y_1^4(x_1^2 - y_1)^2$。在 $(x_1,y_1)\neq(0,0)$ 处：沿光滑曲线 $y_1 = x_1^2\neq 0$ 局部取坐标 $v = x_1^2 - y_1$ 得 $k=1, h=0$，比值 $\frac{h+1}{2k}=\frac{1}{2}$；沿 $y_1=0, x_1\neq 0$ 得 $2k=4, h=1$，比值 $\frac{1+1}{4}=\frac{1}{2}$。原点 $(x_1,y_1)=(0,0)$ 处两曲线相切，尚非法正交叉，须继续吹胀。
- *图卡 1b*：$x = x_1,\; y = x_1 y_1$，Jacobian 为 $|x_1|$，代换得 $K = x_1^4(1 - x_1 y_1^3)^2$。在例外除子 $x_1 = 0$ 邻域内 $1 - x_1 y_1^3 \neq 0$ 为非零可逆因子，已为法正交叉，指数 $2k_1=4, h_1=1$，比值 $\frac{1+1}{4}=\frac{1}{2}$。

**第二步（在图卡 1a 的原点 $(x_1,y_1)=(0,0)$ 吹胀）**：

- *图卡 2a*：$x_1 = x_2,\; y_1 = x_2 y_2$，本步 Jacobian 为 $|x_2|$，总 Jacobian 为 $|y_1||x_2| = |x_2^2 y_2|$，代换得

$$
K = (x_2 y_2)^4 (x_2^2 - x_2 y_2)^2 = x_2^6 y_2^4 (x_2 - y_2)^2.
$$

  在 $(x_2,y_2)=(0,0)$ 处三条直线 $x_2=0, y_2=0, x_2=y_2$ 交于同一点，仍非法正交叉（非原点处三条直线各自给出的比值分别为 $\frac{2+1}{6}=\frac{1}{2}$、$\frac{1+1}{4}=\frac{1}{2}$ 与 $\frac{0+1}{2}=\frac{1}{2}$）。
- *图卡 2b*：$x_1 = x_2 y_2,\; y_1 = y_2$，总 Jacobian 为 $|y_2^2|$，代换得 $K = y_2^6(x_2^2 y_2 - 1)^2$。沿 $y_2=0$ 处 $x_2^2 y_2 - 1\neq 0$，已为法正交叉，指数 $2k=6, h=2$，比值 $\frac{2+1}{6}=\frac{1}{2}$。

**第三步（在图卡 2a 的原点 $(x_2,y_2)=(0,0)$ 吹胀）**：

- *图卡 3a*：$x_2 = x_3,\; y_2 = x_3 y_3$，本步 Jacobian 为 $|x_3|$，总 Jacobian 为 $|x_2^2 y_2||x_3| = |x_3^4 y_3|$，代换得

$$
K = x_3^6 (x_3 y_3)^4 (x_3 - x_3 y_3)^2 = x_3^{12} y_3^4 (1 - y_3)^2.
$$

  此时三个除子 $\{x_3=0\}$、$\{y_3=0\}$ 与 $\{y_3=1\}$ 任意交点至多两条横向相交，已全局化为法正交叉形。在交点 $(0,0)$ 处：$x_3$ 的指数为 $2k_1=12, h_1=4$，比值 $\frac{4+1}{12}=\frac{5}{12}$；$y_3$ 的指数为 $2k_2=4, h_2=1$，比值 $\frac{1+1}{4}=\frac{1}{2}$。在交点 $(0,1)$ 处（令 $v=1-y_3$）：$x_3$ 给出 $\frac{5}{12}$，$v$ 给出 $\frac{0+1}{2}=\frac{1}{2}$。
- *图卡 3b*：$x_2 = x_3 y_3,\; y_2 = y_3$，总 Jacobian 为 $|x_3^2 y_3^4|$，代换得 $K = x_3^6 y_3^{12}(x_3 - 1)^2$，同样已全局法正交叉。在交点 $(0,0)$ 处 $x_3$ 给出 $\frac{2+1}{6}=\frac{1}{2}$、$y_3$ 给出 $\frac{4+1}{12}=\frac{5}{12}$；在 $(1,0)$ 处 $(x_3-1)$ 给出 $\frac{1}{2}$、$y_3$ 给出 $\frac{5}{12}$。

汇总全部覆盖图卡，按公式 (19.10) 取极小值得 $\lambda = \min(\frac{5}{12}, \frac{1}{2}) = \frac{5}{12}$；在任意单张图卡的任一交点处至多只有一个坐标达到 $\frac{5}{12}$，故多重数 $m = 1$。对照二维正则值 $\frac{d}{2}=1$，尖点奇点处的低损参数体积按 $t^{5/12}$ 膨胀（远大于正则的 $t^1$），使贝叶斯泛化误差降至 $\mathbb{E}[G_n] = \frac{5}{12n} + o(1/n)$，不及正则模型的一半，且自由能复杂度惩罚为 $\frac{5}{12}\log n$ 而非 BIC 预测的 $\log n$。

### 19.5

(a) 记 $J_{\mathcal{B}} \coloneqq \langle p^{v^+} - p^{v^-} : v\in\mathcal{B}\rangle \subseteq I_A = \ker\phi_A$。先证 $I_A$ 作为 ${\mathbb{K}}$-向量空间由所有满足 $Au = Aw$ 的二项式 $p^u - p^w$ 张成：对任意 $f = \sum_\beta c_\beta p^\beta\in\ker\phi_A$，按 $b = A\beta$ 归并得 $\sum_b\bigl(\sum_{A\beta=b} c_\beta\bigr)t^b = 0$，由于不同 $t^b$ 线性无关，必对每个 $b$ 均有 $\sum_{A\beta=b} c_\beta = 0$；对每个非空项固定 $\beta_b\in\mathcal{F}_A(b)$ 即得 $f = \sum_b\sum_{A\beta=b} c_\beta(p^\beta - p^{\beta_b})$。

*充分性（$J_{\mathcal{B}} = I_A \Rightarrow \mathcal{B}$ 为 Markov 基）*：任取非空纤维 $\mathcal{F}_A(b)$ 中的 $u, w$，因 $Au = Aw$ 有 $p^u - p^w\in I_A = J_{\mathcal{B}}$。将理想生成式展开为单项式线性组合，并按 $A$-分次投影仅保留 $A$-次为 $b$ 的项（每项括号内两个单项式具相同 $A$-次）：

$$
p^u - p^w = \sum_{s=1}^L c_s\, p^{\alpha_s}\bigl(p^{v^{(i_s)+}} - p^{v^{(i_s)-}}\bigr),
  \qquad c_s\in{\mathbb{K}}\setminus\{0\},\; \alpha_s\in{\mathbb{Z}}_{\ge 0}^m.
$$

构造以 $\mathcal{F}_A(b)$ 中出现的所有指数向量为顶点、对每个 $s$ 连接 $\alpha_s + v^{(i_s)+}$ 与 $\alpha_s + v^{(i_s)-}$ 的无向图 $H$。因 $\alpha_s, v^{(i_s)\pm}\in{\mathbb{Z}}_{\ge 0}^m$ 且两者之差为 $v^{(i_s)}\in\mathcal{B}$，$H$ 为 $G_{\mathcal{B}}(b)$ 的子图。设 $C_u$ 为 $H$ 中含 $u$ 的连通分量，若将恒等式两边截断为仅保留指数落入 $C_u$ 的单项式，则右端每条边的两端点要么同在 $C_u$ 内、要么同在 $C_u$ 外，故截断后右端在 $p = (1,\dots,1)$ 处取值为 $0$。若 $w\notin C_u$，截断后左端为 $p^u$，在 $p=(1,\dots,1)$ 处取值为 $1\neq 0$，矛盾。故 $w\in C_u$，即 $G_{\mathcal{B}}(b)$ 连通。

*必要性（$\mathcal{B}$ 为 Markov 基 $\Rightarrow J_{\mathcal{B}} = I_A$）*：按前证张成引理，只需证任意二项式 $p^u - p^w\in I_A$（$Au = Aw = b$）均属 $J_{\mathcal{B}}$。由 $G_{\mathcal{B}}(b)$ 连通，存在 $\mathcal{F}_A(b)$ 内路径 $u = u^{(0)}, u^{(1)},\dots,u^{(L)} = w$ 使每步满足 $u^{(k)} - u^{(k-1)} = \epsilon_k v^{(i_k)}$（$\epsilon_k\in\{\pm 1\}$）。当 $\epsilon_k = +1$ 时，由于 $v^{(i_k)+}$ 与 $v^{(i_k)-}$ 支集不相交，令 $\alpha_k \coloneqq \min(u^{(k-1)}, u^{(k)})\in{\mathbb{Z}}_{\ge 0}^m$，必有 $u^{(k)} = \alpha_k + v^{(i_k)+}$ 与 $u^{(k-1)} = \alpha_k + v^{(i_k)-}$，故 $p^{u^{(k)}} - p^{u^{(k-1)}} = p^{\alpha_k}(p^{v^{(i_k)+}} - p^{v^{(i_k)-}})\in J_{\mathcal{B}}$；$\epsilon_k=-1$ 同理。裂项求和即得 $p^u - p^w = -\sum_{k=1}^L(p^{u^{(k)}} - p^{u^{(k-1)}})\in J_{\mathcal{B}}$，证毕。

(b) 对 $A = \bigl(\begin{smallmatrix}1&1&1&1\\0&1&2&3\end{smallmatrix}\bigr)$，由 $u_0+u_1+u_2+u_3 = 0$ 与 $u_1+2u_2+3u_3 = 0$ 消去 $u_1, u_2$ 得 $u_1 = -2u_0 + u_3$、$u_2 = u_0 - 2u_3$，故任意 $u\in\ker_{\mathbb{Z}}(A)$ 唯一表为 $u = u_0 v_1 + u_3 v_2$（$u_0, u_3\in{\mathbb{Z}}$），即 $\{v_1,v_2\}$ 为 $\ker_{\mathbb{Z}}(A)$ 的 ${\mathbb{Z}}$-格基。

考察纤维 $\mathcal{F}_A((2,3)^T)$（满足 $u_0+u_1+u_2+u_3=2$ 且 $u_1+2u_2+3u_3=3$ 的非负整数解）：若 $u_3=1$ 则唯一解为 $u^{(1)}=(1,0,0,1)$；若 $u_3=0$ 则唯一解为 $u^{(2)}=(0,1,1,0)$；$u_3\ge 2$ 无解。检验可见 $(1,0,0,1) \pm v_1$ 与 $(1,0,0,1) \pm v_2$ 均至少含一个负分量，故格基 $\{v_1,v_2\}$ 在 $\mathcal{F}_A((2,3)^T)$ 上无任何合法边，纤维不连通。

从交换代数看，格基对应理想 $J_{\mathrm{lat}} = \langle p_0 p_2 - p_1^2,\; p_1 p_3 - p_2^2\rangle$，而 $u^{(1)}-u^{(2)} = v_1+v_2 = (1,-1,-1,1)$ 对应二次二项式 $g \coloneqq p_0 p_3 - p_1 p_2\in I_A$。由于 $J_{\mathrm{lat}}$ 的二次齐次部分仅由两个生成元线性张成且均不含单项式 $p_0 p_3$，故在多项式环 ${\mathbb{K}}[p]$ 中 $g\notin J_{\mathrm{lat}}$。但在 Laurent 环 ${\mathbb{K}}[p^{\pm 1}]$ 中允许乘以负幂（对应允许列联表中间步暂取负值），利用恒等式

$$
p_2(p_0 p_3 - p_1 p_2) = p_3(p_0 p_2 - p_1^2) + p_1(p_1 p_3 - p_2^2) \in J_{\mathrm{lat}}
$$

除以 $p_2$ 即知 $g\in J_{\mathrm{lat}}\cdot{\mathbb{K}}[p^{\pm 1}]$。因此格基仅生成 Laurent 环内的理想，而完整环面理想为 $I_A = \langle p_0 p_2 - p_1^2,\; p_1 p_3 - p_2^2,\; p_0 p_3 - p_1 p_2\rangle$，最小 Markov 基为 $\{v_1, v_2, v_1+v_2\}$。为验证生成性，可将单项式的每个因子 $p_i$ 看作取值 $i$。上述三条关系依次允许把 $(0,2),(1,3),(0,3)$ 换成 $(1,1),(2,2),(1,2)$。每步保持个数和总和，严格减小平方和，最终所有取值相差至多 $1$，此时多重集由个数和总和唯一决定。因此任意同纤维的两张表都可化至同一张表，由 (a) 知三个二项式生成 $I_A$。

### 19.6

在真实零参数点 $w_0 = 0$（真实函数 $f_0\equiv 0$）处，1 隐层 $H=3$ 节点网络 $f(x;w) = \sum_{j=1}^3 a_j\sigma(b_j x)$ 具有 $d = 2H = 6$ 个参数（正则半维数 $d/2 = 3.00$），在零参数处一阶信息退化。下面将 WBIC 的温度斜率用作有限样本的数值指标。程序采用未截断高斯先验，且 ReLU 在原点不解析，不能直接套用上述紧域解析模型的渐近结论。在临界逆温度 $\beta_n = 1/\log n$ 附近取 $5$ 组逆温度运行并行局部 Metropolis MCMC，对后验平均负对数似然 $\mathbb{E}_w^{(\beta)}[n L_n(w)]$ 关于 $1/\beta$ 作线性回归得到数值斜率 $\widehat{\lambda}$，并与同维数 $d=6$ 的正交基正则线性回归对照。自包含程序如下：

```python
import numpy as np

rng = np.random.default_rng(1906)
n, H, sigma = 300, 3, 0.25
d = 2 * H  # 参数维数 6, 正则半维数为 3.0
x = rng.normal(0.0, 1.0, size=n)
y = rng.normal(0.0, sigma, size=n)  # 真实零参数样本

# 同维数正交基正则线性模型作为对照
raw_phi = np.column_stack([
    x, x ** 2 - 1.0, np.sin(x), np.cos(x),
    np.sin(2.0 * x), np.cos(2.0 * x),
])
Q, _ = np.linalg.qr(raw_phi)
Phi = Q * np.sqrt(n)

def wbic_slope_rlct(nll_fn, betas, chains=36,
                    steps=900, burn=300):
    W = rng.normal(0.0, 0.15, size=(chains, d))
    e_nll = []
    for beta in betas:
        L_cur = nll_fn(W)
        lp_cur = -beta * L_cur - 0.125 * np.sum(W ** 2, axis=1)
        sig = 0.12 / ((n * beta) ** 0.22)
        buf = []
        for s in range(steps):
            prop = W + rng.normal(0.0, sig, size=(chains, d))
            L_prop = nll_fn(prop)
            lp_prop = (
                -beta * L_prop - 0.125 * np.sum(prop ** 2, axis=1)
            )
            hit = np.log(rng.uniform(size=chains)) < (
                lp_prop - lp_cur
            )
            W[hit] = prop[hit]
            L_cur[hit], lp_cur[hit] = L_prop[hit], lp_prop[hit]
            if s >= burn:
                buf.append(float(L_cur.mean()))
        e_nll.append(float(np.mean(buf)))
    slope, _ = np.polyfit(1.0 / betas, e_nll, 1)
    return float(slope), float(e_nll[2])

beta_n = 1.0 / np.log(n)
betas = beta_n * np.array([0.6, 0.8, 1.0, 1.3, 1.7])
nSn = 0.5 * float(np.sum(y ** 2)) / (sigma ** 2)

def nll_linear(W):
    pred = W @ Phi.T
    return 0.5 * np.sum(
        (y[None, :] - pred) ** 2, axis=1
    ) / (sigma ** 2)

def make_nn_nll(act_fn):
    def nll(W):
        a, b = W[:, :H], W[:, H:]
        act = act_fn(np.outer(b.ravel(), x).reshape(-1, H, n))
        pred = np.sum(a[:, :, None] * act, axis=1)
        return 0.5 * np.sum(
            (y[None, :] - pred) ** 2, axis=1
        ) / (sigma ** 2)
    return nll

lam_reg, wb_reg = wbic_slope_rlct(nll_linear, betas)
lam_tanh, wb_tanh = wbic_slope_rlct(make_nn_nll(np.tanh), betas)
lam_relu, wb_relu = wbic_slope_rlct(
    make_nn_nll(lambda z: np.maximum(z, 0.0)), betas
)

assert abs(lam_reg - d / 2.0) < 0.45
assert 0.30 < lam_tanh < 0.5 * (d / 2.0)
assert 0.30 < lam_relu < 0.5 * (d / 2.0)
for name, lam, wb in [
    ('Regular linear', lam_reg, wb_reg),
    ('1-layer tanh  ', lam_tanh, wb_tanh),
    ('1-layer ReLU  ', lam_relu, wb_relu),
]:
    ex_wb = (wb - nSn) / np.log(n)
    print(f'{name}: lam_hat={lam:.3f}, '
          f'(WBIC-nSn)/ln(n)={ex_wb:.3f}')
print(f'Reference regular d/2={d / 2.0:.2f}')
```

**实际运行输出与解读**：

```text
Regular linear: lam_hat=2.968, (WBIC-nSn)/ln(n)=1.975
1-layer tanh  : lam_hat=0.743, (WBIC-nSn)/ln(n)=0.732
1-layer ReLU  : lam_hat=0.719, (WBIC-nSn)/ln(n)=0.352
Reference regular d/2=3.00
```

本次实验得到以下结果：(1) 同为 $6$ 参数的正交基正则线性模型，WBIC 多逆温度斜率给出 $\widehat{\lambda} = 2.968$，紧贴理论正则值 $d/2 = 3.00$；(2) 1 隐层 $H=3$ 的 $\tanh$ 网络与 $\mathrm{ReLU}$ 网络在真实零参数奇点处的斜率估计分别为 $0.743$与 $0.719$，均小于正则参考值 $3.00$ 的四分之一。单次有限样本模拟不能确定这两个网络的精确学习系数。
