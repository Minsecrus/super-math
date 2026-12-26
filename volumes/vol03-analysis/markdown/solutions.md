# 配套习题全解（第 1–22 章全 132 题）

## 第 1 章

**1.1.** 设 $R \neq \{0\}$ 为交换幺环，故 $1 \neq 0$。考察由 $R$ 的全部**真理想**构成的偏序集
  
$$
\mathcal{I} \coloneqq \{I \trianglelefteq R \mid I \neq R\} = \{I \trianglelefteq R \mid 1 \notin I\},
$$

  赋予集合包含偏序 $\subseteq$。
  
1. **非空性**：因 $1 \neq 0$，零理想 $\{0\} \neq R$，故 $\{0\} \in \mathcal{I}$。
2. **链的上界**：设 $\mathcal{C} = \{I_\alpha\}_{\alpha \in \Lambda} \subseteq \mathcal{I}$ 为任意非空全序链，令 $I^* \coloneqq \bigcup_{\alpha \in \Lambda} I_\alpha$。任取 $x, y \in I^*$ 与 $r \in R$，因 $\mathcal{C}$ 全序，存在公共下标 $\gamma$ 使 $x, y \in I_\gamma$，从而 $x - y \in I_\gamma \subseteq I^*$ 且 $rx \in I_\gamma \subseteq I^*$，故 $I^*$ 为 $R$ 的理想。关键步骤是验证 $I^*$ 为真理想：若 $1 \in I^*$，则存在某个 $\alpha_0$ 使 $1 \in I_{\alpha_0}$，导致 $I_{\alpha_0} = R$，与 $I_{\alpha_0} \in \mathcal{I}$ 矛盾。因此 $1 \notin I^*$，即 $I^* \in \mathcal{I}$ 是链 $\mathcal{C}$ 的上界。

  由 Zorn 引理（定理 1.4），$\mathcal{I}$ 至少存在一个极大元 $\mathfrak{m}$，即为 $R$ 的极大理想。

**1.2.** 设 $\mathcal{U}$ 为闭区间 $[a, b]$（$a \le b$）的任意开覆盖。定义集合
  
$$
E \coloneqq \bigl\{x \in [a, b] \;\big|\; [a, x] \text{ 可被 } \mathcal{U} \text{ 的有限子族覆盖}\bigr\}.
$$

  由于 $a \in U_a$（某 $U_a \in \mathcal{U}$），故 $a \in E$；且 $E$ 有上界 $b$。由确界原理 (LUB)，存在 $c \coloneqq \sup E \in [a, b]$。取开集 $U_0 \in \mathcal{U}$ 使 $c \in U_0$，再取 $\delta > 0$ 使 $(c - \delta, c + \delta) \subseteq U_0$。
  
- 若 $c > a$，则 $c - \delta$ 不是 $E$ 的上界，存在 $x_0 \in E$ 使 $\max(a, c - \delta) < x_0 \le c$。取覆盖 $[a, x_0]$ 的有限子族 $\mathcal{F}_0 \subseteq \mathcal{U}$，则有限族 $\mathcal{F}_0 \cup \{U_0\}$ 覆盖 $[a, c]$，故 $c \in E$。若 $c = a$，则 $\{U_0\}$ 覆盖 $[a, a]$，同样有 $c \in E$。
- 若 $c < b$，令 $x_1 \coloneqq \min(b, c + \delta/2) > c$。上述有限族 $\mathcal{F}_0 \cup \{U_0\}$（或 $\{U_0\}$）一并覆盖 $[a, x_1]$，故 $x_1 \in E$，与 $c = \sup E$ 矛盾。

  因此必有 $c = b \in E$，即 $[a, b]$ 存在有限子覆盖。

**1.3.** 先由可加性 $f(x+y)=f(x)+f(y)$ 归纳得：对一切 $n \in \mathbb{Z}$ 有 $f(nx) = n f(x)$，进而对任意 $q = m/n \in \mathbb{Q}$ 有 $n f(\frac{m}{n}x) = f(mx) = m f(x)$，即 $f(qx) = q f(x)$。令 $c \coloneqq f(1)$ 并记残差函数 $g(x) \coloneqq f(x) - c x$，则 $g$ 仍满足 Cauchy 方程且对一切 $q \in \mathbb{Q}$ 有 $g(q) = 0$。
  
1. **若 $f$ 在一点 $x_0$ 连续**：对任意 $x \in \mathbb{R}$ 与 $h \to 0$，有 $f(x+h) - f(x) = f(h) = f(x_0+h) - f(x_0) \to 0$，故 $f$（从而 $g$）处处连续。任取 $x \in \mathbb{R}$，取有理列 $q_n \to x$，由连续性得 $g(x) = \lim_{n\to\infty} g(q_n) = 0$，即 $f(x) = cx$。
2. **若 $f$ 在 $(a, b)$ 上有上界 $M$**：令 $m = (a+b)/2,\, \delta = (b-a)/2 > 0$。对任意 $h \in (-\delta, \delta)$ 有 $m + h \in (a, b)$，故 $f(h) = f(m+h) - f(m) \le M - f(m) \eqqcolon K$。以 $-h$ 代 $h$ 得 $-f(h) = f(-h) \le K$，从而 $|f(h)| \le K$，进而 $|g(h)| \le K + |c|\delta \eqqcolon K'$ 对一切 $h \in (-\delta, \delta)$ 成立。反证：若存在 $x_0 \in \mathbb{R}$ 使 $g(x_0) \neq 0$，任取整数 $N > K' / |g(x_0)|$。由 $\mathbb{Q}$ 在 $\mathbb{R}$ 中稠密，存在 $q \in \mathbb{Q}$ 使 $y \coloneqq N x_0 - q \in (-\delta, \delta)$。然而因 $g(q) = 0$，有
    
$$
|g(y)| = |g(N x_0 - q)| = N\,|g(x_0)| > K',
$$

    矛盾。故 $g \equiv 0$，即 $f(x) = cx$。

**1.4.** 因 $\mathcal{C} \subseteq [0, 1]$，显然 $\mathcal{C} + \mathcal{C} \subseteq [0, 2]$。反过来任取 $t \in [0, 2]$，则 $t/2 \in [0, 1]$，故存在标准三进制展开
  
$$
\frac{t}{2} = \sum_{j=1}^{\infty} \frac{c_j}{3^j}, \qquad c_j \in \{0, 1, 2\}.
$$

  对每个 $j \ge 1$，按如下确定规则将 $2 c_j \in \{0, 2, 4\}$ 拆分为两个属于 $\{0, 2\}$ 的数字之和 $2 c_j = a_j + b_j$：
  
$$
(a_j, b_j) \coloneqq
    \begin{cases}
      (0, 0), & c_j = 0, \\
      (0, 2), & c_j = 1, \\
      (2, 2), & c_j = 2.
    \end{cases}
$$

  令 $x \coloneqq \sum_{j=1}^\infty a_j 3^{-j}$ 与 $y \coloneqq \sum_{j=1}^\infty b_j 3^{-j}$。由定理 1.10(1) 知 $x, y \in \mathcal{C}$，且逐项相加得
  
$$
x + y = \sum_{j=1}^{\infty} \frac{a_j + b_j}{3^j} = \sum_{j=1}^{\infty} \frac{2 c_j}{3^j} = 2 \cdot \frac{t}{2} = t.
$$

  故 $[0, 2] \subseteq \mathcal{C} + \mathcal{C}$，证毕。

**1.5.** **(a) 证明 $|\varphi(x) - \varphi(y)| \le 2\,|x - y|^\alpha$（$\alpha = \ln 2 / \ln 3$）。**
  不妨设 $0 \le x < y \le 1$。若 $y - x = 1$ 则 $|\varphi(1) - \varphi(0)| = 1 \le 2 \cdot 1^\alpha$。对 $0 < y - x < 1$，取唯一非负整数 $k \ge 0$ 使
  
$$
3^{-(k+1)} < y - x \le 3^{-k}.
$$

  回想 $C_k$ 由 $2^k$ 个长度为 $3^{-k}$ 的闭区间组成，且任意两个不同闭区间之间至少被一个长度 $\ge 3^{-k}$ 的开间隙隔开；同时 $\varphi$ 在 $C_k$ 的每个闭区间上增量恰为 $2^{-k}$，而在所有被挖开的间隙上恒为常数。由于 $y - x \le 3^{-k}$，开区间 $(x, y)$ 至多与 $C_k$ 中的**一个**闭区间内部相交（即使 $x, y$ 恰为某间隙两端点，$\varphi(y) - \varphi(x) = 0$）。故由 $\varphi$ 的单调性必有
  
$$
0 \le \varphi(y) - \varphi(x) \le 2^{-k} = 2 \cdot 2^{-(k+1)} = 2 \cdot \bigl(3^{-(k+1)}\bigr)^{\alpha} < 2\,|y - x|^{\alpha}.
$$

  **(b) 临界指数最优性与 $\mathcal{C}$ 上处处不可微。**
  任取 $x \in \mathcal{C}$。对每个 $k \ge 1$，$x$ 落入 $C_k$ 的唯一闭区间 $I_k = [a_k, b_k]$ 中，满足 $b_k - a_k = 3^{-k}$ 且 $\varphi(b_k) - \varphi(a_k) = 2^{-k}$。由 $\varphi$ 的单调性，$|\varphi(b_k) - \varphi(x)| + |\varphi(x) - \varphi(a_k)| = 2^{-k}$，故至少存在一端点 $y_k \in \{a_k, b_k\} \setminus \{x\}$ 使 $0 < |y_k - x| \le 3^{-k}$ 且 $|\varphi(y_k) - \varphi(x)| \ge 2^{-(k+1)}$。对任意 $\beta > \alpha = \ln 2 / \ln 3$，有 $3^\beta > 2$，于是
  
$$
\frac{|\varphi(y_k) - \varphi(x)|}{|y_k - x|^\beta} \ge \frac{2^{-(k+1)}}{3^{-\beta k}} = \frac{1}{2}\left(\frac{3^\beta}{2}\right)^k \xrightarrow{k \to \infty} +\infty.
$$

  因此 $\varphi$ 对任意 $\beta > \alpha$ 均非 $\beta$-Hölder 连续；特别取 $\beta = 1$（注意 $\alpha < 1$），即知 $\varphi$ 在 $\mathcal{C}$ 的每一点处差商均无界，故不可有限可微。

**1.6.** 下面给出完整可运行的 Python 数值实验脚本：

```python
import numpy as np

def fat_cantor_length(steps: int = 15) -> None:
    # Smith-Volterra-Cantor 集: 第 k 步从 2^(k-1) 段各挖长 4^(-k)
    remaining = 1.0
    for k in range(1, steps + 1):
        removed = (2 ** (k - 1)) * (4.0 ** (-k))
        remaining -= removed
    print(f"Fat Cantor remaining length after {steps} steps: {remaining:.8f} (limit 0.5)")

def cantor_devil(x: float, depth: int = 60) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    y, w, cur = 0.0, 0.5, float(x)
    for _ in range(depth):
        cur *= 3.0
        d = int(cur)
        if d == 1:
            return y + w
        if d == 2:
            y += w
        cur -= d
        w *= 0.5
    return y

if __name__ == "__main__":
    fat_cantor_length()
    alpha = np.log(2.0) / np.log(3.0)
    n8 = 3 ** 8
    xs8 = np.arange(n8 + 1) / float(n8)
    ys8 = np.array([cantor_devil(t) for t in xs8])
    # 沿三进尺度对比临界与超临界 Holder 差商
    for m in [2, 4, 6, 8]:
        st = 3 ** (8 - m)
        h = 3.0 ** (-m)
        d = float(np.max(np.abs(ys8[st:] - ys8[:-st])))
        ra, rb = d / (h ** alpha), d / (h ** 0.8)
        print(f"m={m}: alpha={ra:.4f}, beta=0.8 -> {rb:.4f}")
    # 在 730 点三进网格上遍历全部不同点对
    n6 = 3 ** 6
    xs6 = np.arange(n6 + 1) / float(n6)
    ys6 = np.array([cantor_devil(t) for t in xs6])
    dx = np.abs(xs6[:, None] - xs6[None, :])
    dy = np.abs(ys6[:, None] - ys6[None, :])
    mask = dx > 0.0
    r_all = float(np.max(dy[mask] / (dx[mask] ** alpha)))
    print(f"All-pair max (730 pts): alpha={r_all:.4f}")
```

  运行结果表明：胖 Cantor 集剩余长度在 $15$ 步后为 $0.50001526$，指数逼近 $1 - \sum_{k=1}^\infty 2^{k-1} 4^{-k} = 0.5$。对 Cantor 魔鬼函数，沿三进尺度 $h_m = 3^{-m}$ 取 $m = 2, 4, 6, 8$ 测得临界指数 $\alpha = \ln 2 / \ln 3$ 处的最大 Hölder 差商恒为 $1.0000 \le 2.0$，且在 $3^6 + 1 = 730$ 个三进点构成的全部不同点对上全局最大比值同样精确等于 $1.0000$；一旦取超临界指数 $\beta = 0.8 > \alpha$，最大差商随步长缩小依次增至 $1.4499$、$2.1022$、$3.0479$、$4.4191$，按 $(3^{\beta-\alpha})^m$ 指数发散。

## 第 2 章

**2.1.** **证明 $f$ 是同胚**：只需证 $f$ 为闭映射（即任意闭集 $F \subseteq X$ 的像 $f(F)$ 在 $Y$ 中闭，等价于 $(f^{-1})^{-1}(F)$ 闭，从而 $f^{-1}$ 连续）。设 $F \subseteq X$ 为闭集。因 $X$ 紧致，闭子集 $F$ 亦紧致（任意开覆盖补上 $X \setminus F$ 得 $X$ 的开覆盖，抽有限子覆盖后去掉 $X \setminus F$）。因 $f$ 连续，紧集之像 $f(F)$ 在 $Y$ 中紧致。最后，因 $Y$ 是 Hausdorff 空间，紧子集 $f(F)$ 必为闭集（对任一 $y \notin f(F)$，用 Hausdorff 分离 $y$ 与 $f(F)$ 中每一点，借紧性取有限交即得 $y$ 的不交开邻域）。因此 $f^{-1}$ 连续，$f$ 是同胚。

  **反例**：(1) 去掉“$X$ 紧致”：半开区间到圆周的连续双射 $e : [0, 1) \to S^1,\, t \mapsto e^{2\pi i t}$ 逆映射在 $z=1$ 处不连续（见卷一·例 1.18）。(2) 去掉“$Y$ 是 Hausdorff”：取含两点的有限集 $X = \{0, 1\}$，源赋予离散拓扑（有限故紧致），目标赋予平凡拓扑 $\{\emptyset, X\}$（非 Hausdorff），恒等映射 $\mathrm{id}_X$ 为连续双射但逆不连续。

**2.2.** 反证。假设对任意 $n \ge 1$ 均存在子集 $A_n \subseteq K$ 满足 $\operatorname{diam}(A_n) < 1/n$ 且 $A_n$ 不含于 $\mathcal{U}$ 中任何一个开集。任选点 $x_n \in A_n$。因 $(K, d)$ 为紧致度量空间（等价于序列紧致），存在收敛子列 $x_{n_k} \to x^* \in K$。因 $\mathcal{U}$ 覆盖 $K$，存在开集 $U_0 \in \mathcal{U}$ 使 $x^* \in U_0$，进而存在半径 $r > 0$ 使开球 $B_r(x^*) \subseteq U_0$。选取充分大的 $k$ 使 $d(x_{n_k}, x^*) < r/2$ 且 $1/n_k < r/2$。则对任意 $y \in A_{n_k}$，有
  
$$
d(y, x^*) \le d(y, x_{n_k}) + d(x_{n_k}, x^*) < \frac{1}{n_k} + \frac{r}{2} < r,
$$

  从而 $A_{n_k} \subseteq B_r(x^*) \subseteq U_0$，与 $A_{n_k}$ 的选取矛盾。故必存在 Lebesgue 数 $\delta > 0$。

**2.3.** 反证。假设非空无孤立点的完备度量空间 $(X, d)$ 是可数集，枚举为 $X = \{x_1, x_2, \dots\}$。对每个 $n \ge 1$，单点集 $\{x_n\}$ 是闭集，故 $U_n \coloneqq X \setminus \{x_n\}$ 是开集。又因为 $x_n$ 不是孤立点，任何包含 $x_n$ 的非空开球都必含异于 $x_n$ 的点，因此 $U_n$ 在 $X$ 中稠密。由 Baire 纲定理（定理 2.17），可数个稠密开集之交 $\bigcap_{n=1}^\infty U_n$ 必须在 $X$ 中稠密（特别地非空）。然而
  
$$
\bigcap_{n=1}^{\infty} U_n = X \setminus \bigcup_{n=1}^{\infty} \{x_n\} = \emptyset,
$$

  与 $X \neq \emptyset$ 矛盾。故 $X$ 必不可数。

**2.4.** 我们逐条检验 Arzelà–Ascoli 定理（定理 2.20）在紧致度量空间 $K = [0, 1]$ 上的两个条件：
  
1. **一致有界**：由题设直接有 $\sup_n \|f_n\|_\infty \le M < \infty$。
2. **一致等度连续**：对任意 $n \ge 1$ 与任意 $x, y \in [0, 1]$（不妨设 $y \le x$），利用微积分基本定理与 Cauchy–Schwarz 不等式估算：
    
$$
|f_n(x) - f_n(y)| = \left|\int_y^x f_n'(t)\,\mathrm{d} t\right| \le \left(\int_y^x 1^2\,\mathrm{d} t\right)^{1/2} \left(\int_y^x |f_n'(t)|^2\,\mathrm{d} t\right)^{1/2} \le \sqrt{C}\,|x - y|^{1/2}.
$$

    故对任意 $\varepsilon > 0$，取 $\delta \coloneqq \varepsilon^2 / (C + 1) > 0$（完全与 $n$ 及 $x, y$ 无关），只要 $|x - y| < \delta$ 即有 $|f_n(x) - f_n(y)| < \varepsilon$。

  由定理 2.20，族 $\{f_n\}$ 在 $C([0, 1], \mathbb{R})$ 中相对紧，因而必含一致收敛子列。

**2.5.** **(a) 三角多项式在 $C(\mathbb{T}, \mathbb{C})$ 中的稠密性。**
  将一维环面 $\mathbb{T} = \mathbb{R}/\mathbb{Z}$ 同胚等同于紧致 Hausdorff 空间 $S^1 = \{z \in \mathbb{C} \mid |z| = 1\}$（借助 $[x] \mapsto e^{2\pi i x}$）。三角多项式集合 $\mathcal{A} = \operatorname{span}_\mathbb{C}\{e^{2\pi i k x} \mid k \in \mathbb{Z}\}$ 显然包含常函数 $1$（$k=0$），且由 $e^{2\pi i k x} e^{2\pi i \ell x} = e^{2\pi i (k+\ell)x}$ 构成复子代数。若 $x, y \in \mathbb{T}$ 不等，则 $e^{2\pi i x} \neq e^{2\pi i y}$，故 $\mathcal{A}$ 分离点。最关键地，对任意 $\sum c_k e^{2\pi i k x} \in \mathcal{A}$，其复共轭 $\sum \overline{c_k} e^{2\pi i (-k) x}$ 仍属 $\mathcal{A}$，即 $\mathcal{A}$ **对复共轭封闭**。按复数版 Stone–Weierstrass 定理（拆分为实部与虚部应用定理 2.21），立得 $\overline{\mathcal{A}} = C(\mathbb{T}, \mathbb{C})$。

  **(b) Hausdorff 矩唯一性。**
  由线性性，题设蕴含对一切实多项式 $p(x)$ 均有 $\int_0^1 p(x) f(x)\,\mathrm{d} x = 0$。由 Weierstrass 逼近定理（定理 2.21 在 $K = [0, 1]$ 上取多项式代数），存在多项式列 $(p_n)$ 在 $[0, 1]$ 上一致收敛于 $f$。于是
  
$$
\int_0^1 f(x)^2\,\mathrm{d} x = \lim_{n\to\infty} \int_0^1 p_n(x) f(x)\,\mathrm{d} x = 0.
$$

  因 $f^2 \ge 0$ 连续，若存在 $x_0 \in [0, 1]$ 使 $f(x_0)^2 > 0$，则由连续性在某非空子区间上 $f(x)^2 \ge \frac{1}{2}f(x_0)^2 > 0$，积分必严格大于 $0$，矛盾。故 $f \equiv 0$。

**2.6.** 下面给出完整的 Python 验证代码：

```python
import numpy as np
from math import comb

def bernstein_sin_rate() -> None:
    xs = np.linspace(0.0, 1.0, 1001)
    g = lambda t: np.sin(np.pi * t)
    y_true = g(xs)
    for n in [10, 20, 40, 80]:
        bn = sum(
            g(k / n) * comb(n, k) * (xs ** k) * ((1.0 - xs) ** (n - k))
            for k in range(n + 1)
        )
        err = np.max(np.abs(bn - y_true))
        # Voronovskaya 定理预测误差约 |g''(0.5)|/(8n) = pi^2 / (8n)
        print(f"n={n:2d}: err={err:.5f}, n*err={n * err:.4f} (pred {np.pi**2/8:.4f})")

def compact_integral_operator_smoothing() -> None:
    rng = np.random.default_rng(42)
    m = 201
    x = np.linspace(0.0, 1.0, m)
    dx = x[1] - x[0]
    K = np.exp(-np.abs(x[:, None] - x[None, :]))
    # 梯形求积权重
    w = np.full(m, dx)
    w[0] *= 0.5
    w[-1] *= 0.5
    max_lip = 0.0
    for _ in range(50):
        # 随机粗糙有界函数 f, ||f||_inf <= 1
        f = rng.choice([-1.0, 1.0], size=m)
        Tf = K @ (w * f)
        lip = np.max(np.abs(np.diff(Tf))) / dx
        max_lip = max(max_lip, lip)
    print(f"Empirical max Lipschitz constant of Tf over 50 rough inputs: {max_lip:.4f} (<= 1.0)")

if __name__ == "__main__":
    bernstein_sin_rate()
    compact_integral_operator_smoothing()
```

  数值实验印证：$n \cdot \|B_n(\sin\pi x) - \sin\pi x\|_\infty \to \pi^2/8 \approx 1.2337$（严格 $O(n^{-1})$ 收敛）；且对一切满足 $\|f\|_\infty \le 1$ 的任意粗糙函数，由核函数满足 $|e^{-|x_1-y|} - e^{-|x_2-y|}| \le |x_1 - x_2|$，积分像 $Tf$ 自动满足一致 $1$-Lipschitz 等度连续性，构成 Arzelà–Ascoli 相对紧集。

## 第 3 章

**3.1.** 设 $S \coloneqq T^m$ 是压缩映射。因 $(X, d)$ 非空完备，由 Banach 压缩映射原理（定理 3.2），$S$ 在 $X$ 中存在唯一不动点 $x^* \in X$，即 $T^m(x^*) = x^*$。考察点 $T(x^*)$：
  
$$
S\bigl(T(x^*)\bigr) = T^m\bigl(T(x^*)\bigr) = T\bigl(T^m(x^*)\bigr) = T(x^*),
$$

  故 $T(x^*)$ 也是 $S = T^m$ 的不动点。由 $S$ 的不动点唯一性，立得 $T(x^*) = x^*$，即 $x^*$ 是 $T$ 的不动点。最后，若 $y^*$ 是 $T$ 的任意不动点，则反复作用 $T$ 得 $T^m(y^*) = y^*$，即 $y^*$ 必为 $S$ 的不动点，从而 $y^* = x^*$。故 $T$ 有唯一不动点。

**3.2.** 在 $X \times X$ 上赋予乘积范数 $\|(h, k)\| \coloneqq \|h\|_X + \|k\|_X$。对任意 $(u, v), (h, k) \in X \times X$，展开双线性映射 $B$ 得
  
$$
B(u + h, v + k) - B(u, v) = \underbrace{B(u, k) + B(h, v)}_{A_{u,v}(h, k)} + B(h, k).
$$

  显然 $A_{u,v}(h, k) \coloneqq B(u, k) + B(h, v)$ 关于 $(h, k)$ 线性，且 $\|A_{u,v}(h, k)\|_Y \le C(\|u\|_X + \|v\|_X)\|(h, k)\|$，故 $A_{u,v} \in \mathcal{B}(X \times X, Y)$。余项满足
  
$$
\|B(h, k)\|_Y \le C \|h\|_X \|k\|_X \le C \|(h, k)\|^2 = o\bigl(\|(h, k)\|\bigr),
$$

  故 $B$ 处处 Fréchet 可微且 $DB(u, v)[h, k] = B(u, k) + B(h, v)$。

  进一步观察映射 $(u, v) \mapsto DB(u, v)$ 本身是 $X \times X \to \mathcal{B}(X \times X, Y)$ 的**有界线性映射**。有界线性算子的 Fréchet 导数恒等于其自身，因此对任意方向 $(h_1, k_1), (h_2, k_2) \in X \times X$ 有常值对称二阶导数
  
$$
D^2 B(u, v)\bigl[(h_1, k_1),\, (h_2, k_2)\bigr] = B(h_1, k_2) + B(h_2, k_1).
$$

  因 $D^2 B$ 与 $(u, v)$ 无关，其导数 $D^3 B \equiv 0$（所有更高阶导数亦恒为零），故 $B \in C^\infty(X \times X, Y)$。

**3.3.** 在 Banach 空间 $C([0, 1])$ 上定义 Volterra 积分算子
  
$$
(Tu)(t) \coloneqq g(t) + \mu \int_0^t k(t, s)\,u(s)\,\mathrm{d} s.
$$

  记 $M \coloneqq \sup_{(t,s)\in[0,1]^2} |k(t, s)| < \infty$。任给 $\mu \in \mathbb{R}$，选取加权参数 $\lambda \coloneqq 2|\mu|M + 1 > 0$，并在 $C([0, 1])$ 上赋予等价完备 Bielecki 范数 $\|u\|_\lambda \coloneqq \sup_{t \in [0, 1]} e^{-\lambda t} |u(t)|$。对任意 $u, v \in C([0, 1])$ 与 $t \in [0, 1]$，有
  
$$
\begin{aligned}
|(Tu)(t) - (Tv)(t)|
    &\le |\mu| M \int_0^t |u(s) - v(s)|\,\mathrm{d} s \\
    &\le |\mu| M \|u - v\|_\lambda \int_0^t e^{\lambda s}\,\mathrm{d} s
    = \frac{|\mu| M}{\lambda}\bigl(e^{\lambda t} - 1\bigr)\|u - v\|_\lambda \\
    &\le \frac{|\mu| M}{2|\mu|M + 1} e^{\lambda t} \|u - v\|_\lambda \le \frac{1}{2} e^{\lambda t} \|u - v\|_\lambda.
\end{aligned}
$$

  两边同乘 $e^{-\lambda t}$ 并对 $t \in [0, 1]$ 取上确界，得 $\|Tu - Tv\|_\lambda \le \frac{1}{2}\|u - v\|_\lambda$。由 Banach 压缩映射原理（定理 3.2），方程 $u = Tu$ 对任意 $\mu \in \mathbb{R}$ 均存在唯一连续解。

**3.4.** 任取 $y \in C$。因 $C$ 凸，对任意 $t \in (0, 1]$ 点 $x_t \coloneqq (1-t)x_0 + t y = x_0 + t(y - x_0)$ 均落入 $C$ 中。由 $x_0$ 为 $f|_C$ 的局部极小点，存在 $\delta \in (0, 1]$ 使当 $t \in (0, \delta)$ 时 $\|x_t - x_0\| = t\|y - x_0\|$ 充分小且 $f(x_0 + t(y - x_0)) \ge f(x_0)$。两边除以 $t > 0$ 并利用 Fréchet 可微性令 $t \to 0^+$：
  
$$
Df(x_0)[y - x_0] = \lim_{t \to 0^+} \frac{f(x_0 + t(y - x_0)) - f(x_0)}{t} \ge 0.
$$

  特别地，若 $x_0 \in \operatorname{int}(C)$，则存在 $r > 0$ 使 $B_r(x_0) \subseteq C$。对任意 $h \in X \setminus \{0\}$，令 $\varepsilon = \frac{r}{2\|h\|}$，则 $y_\pm \coloneqq x_0 \pm \varepsilon h \in C$。分别代入变分不等式得 $\pm \varepsilon Df(x_0)[h] \ge 0$，从而 $Df(x_0)[h] = 0$ 对一切 $h \in X$ 成立，即 $Df(x_0) = 0$。

**3.5.** 对称矩阵空间 $\mathrm{Sym}_n(\mathbb{R})$ 是有限维欧氏空间，映射 $F(A, v, \lambda) = (Av - \lambda v,\; \|v\|_2^2 - 1)$ 为二次多项式映射，显然 $C^\infty$ 且 $F(A_0, v_0, \lambda_0) = (0, 0)$。

  **第一步：检验偏导数 $D_{(v,\lambda)} F(A_0, v_0, \lambda_0)$ 可逆。**
  对增量 $(w, \mu) \in \mathbb{R}^n \times \mathbb{R}$，计算得线性算子
  
$$
L(w, \mu) \coloneqq D_{(v,\lambda)} F(A_0, v_0, \lambda_0)[w, \mu] = \bigl((A_0 - \lambda_0 I)w - \mu v_0,\; 2 v_0^\top w\bigr).
$$

  因 $L$ 是有限维空间 $\mathbb{R}^n \times \mathbb{R}$ 到自身的线性映射，只需证 $\ker L = \{0\}$。设 $L(w, \mu) = (0, 0)$，即 $(A_0 - \lambda_0 I)w = \mu v_0$ 且 $v_0^\top w = 0$。将第一式左乘 $v_0^\top$，由 $A_0^\top = A_0$ 与 $A_0 v_0 = \lambda_0 v_0$ 得 $v_0^\top (A_0 - \lambda_0 I) = 0$，从而
  
$$
0 = v_0^\top(A_0 - \lambda_0 I)w = \mu\, v_0^\top v_0 = \mu \implies \mu = 0.
$$

  代回得 $(A_0 - \lambda_0 I)w = 0$。因为 $\lambda_0$ 是**单特征值**，$\ker(A_0 - \lambda_0 I) = \operatorname{span}\{v_0\}$，故 $w = c v_0$；再结合 $0 = v_0^\top w = c \|v_0\|_2^2 = c$，立得 $w = 0$。于是 $L \in \mathrm{GL}(\mathbb{R}^n \times \mathbb{R})$。

  **第二步：应用隐函数定理与推导 Hellmann–Feynman 公式。**
  由隐函数定理（定理 3.12 及其 $C^\infty$ 推广），在 $A_0$ 的某邻域内存在唯一的 $C^\infty$ 隐映射 $A \mapsto (v(A), \lambda(A))$ 满足 $A v(A) = \lambda(A) v(A)$、$\|v(A)\|_2 = 1$ 且 $(v(A_0), \lambda(A_0)) = (v_0, \lambda_0)$。对恒等式 $A v(A) = \lambda(A) v(A)$ 在 $A_0$ 处沿对称方向 $H \in \mathrm{Sym}_n(\mathbb{R})$ 取 Fréchet 导数：
  
$$
H v_0 + A_0\, Dv(A_0)[H] = \bigl(D\lambda(A_0)[H]\bigr) v_0 + \lambda_0\, Dv(A_0)[H].
$$

  移项整理为 $H v_0 + (A_0 - \lambda_0 I) Dv(A_0)[H] = (D\lambda(A_0)[H]) v_0$，两边左乘 $v_0^\top$ 并再次利用 $v_0^\top (A_0 - \lambda_0 I) = 0$ 与 $v_0^\top v_0 = 1$，立即消去未知的特征向量导数项 $Dv(A_0)[H]$，得出
  
$$
D\lambda(A_0)[H] = v_0^\top H v_0.
$$

**3.6.** 下面给出完整的 Python 验证脚本：

```python
import numpy as np

def demo_hellmann_feynman() -> None:
    rng = np.random.default_rng(2026)
    M = rng.standard_normal((5, 5))
    A0 = 0.5 * (M + M.T)
    P = rng.standard_normal((5, 5))
    H = 0.5 * (P + P.T)
    evals, evecs = np.linalg.eigh(A0)
    v0 = evecs[:, -1]  # 最大特征值对应单位特征向量
    hf_deriv = float(v0 @ H @ v0)
    eps = 1e-6
    lam_plus = np.linalg.eigvalsh(A0 + eps * H)[-1]
    lam_minus = np.linalg.eigvalsh(A0 - eps * H)[-1]
    fd_deriv = (lam_plus - lam_minus) / (2.0 * eps)
    print(f"Hellmann-Feynman: {hf_deriv:.12f}, FD: {fd_deriv:.12f}, diff={abs(hf_deriv-fd_deriv):.2e}")

def demo_newton_fractal_stats() -> None:
    roots = np.exp(2j * np.pi * np.arange(3) / 3.0)
    grid = np.linspace(-1.5, 1.5, 121)
    X, Y = np.meshgrid(grid, grid)
    Z = X + 1j * Y
    iters = np.zeros(Z.shape, dtype=int)
    active = np.ones(Z.shape, dtype=bool)
    for k in range(1, 35):
        z_cur = Z[active]
        # 避开导数为零的原点奇点
        safe = np.abs(z_cur) > 1e-12
        z_next = z_cur.copy()
        z_next[safe] = z_cur[safe] - (z_cur[safe] ** 3 - 1.0) / (3.0 * z_cur[safe] ** 2)
        Z[active] = z_next
        dist = np.min(np.abs(Z[..., None] - roots[None, None, :]), axis=-1)
        newly_done = active & (dist < 1e-8)
        iters[newly_done] = k
        active &= ~newly_done
    basin = np.argmin(np.abs(Z[..., None] - roots[None, None, :]), axis=-1)
    counts = [int(np.sum((basin == r) & (iters > 0))) for r in range(3)]
    unconv = int(np.sum(iters == 0))
    avg_it = iters[iters > 0].mean()
    print(f"Basin counts: {counts}, unconv={unconv}")
    print(f"avg iters={avg_it:.2f}, max={iters.max()}")

if __name__ == "__main__":
    demo_hellmann_feynman()
    demo_newton_fractal_stats()
```

  实验结果表明：Hellmann–Feynman 隐式微分公式与 $\varepsilon = 10^{-6}$ 中心差分之差仅为 $4.62 \times 10^{-11}$，无需对特征向量求导。在 $z^3 - 1 = 0$ 的复平面 Newton 迭代中，全部 $121 \times 121 = 14641$ 个格点共有 $14638$ 点在 $34$ 步内收敛至 $10^{-8}$ 精度，其中实根 $1$ 对应的吸引域含 $5066$ 点，一对共轭复根 $e^{\pm 2\pi i/3}$ 各自的吸引域按实轴共轭对称均含 $4786$ 点，另有 $3$ 点未在 $34$ 步内达标，即导数为零的原点 $z = 0$ 与靠近分形边界的 $-1.2 \pm 0.1i$。由于正方形区域 $[-1.5, 1.5]^2$ 只具实轴反射对称而不具 $2\pi/3$ 三重旋转对称，三块吸引域并不均分网格；但在任意两块吸引域交界处总紧邻第三块吸引域，形成 Wada 湖分形边界，迭代步数随之显著增大。

## 第 4 章

**4.1.** 对每个正整数 $N \ge 1$，令尾部并集 $B_N \coloneqq \bigcup_{n=N}^\infty A_n \in \mathcal{F}$。显然 $B_1 \supseteq B_2 \supseteq \cdots$ 且 $\limsup_{n\to\infty} A_n = \bigcap_{N=1}^\infty B_N$。由测度的可数次可加性（命题 4.2(1)）与题设级数收敛，有
  
$$
\mu(B_1) \le \sum_{n=1}^{\infty} \mu(A_n) < \infty.
$$

  因此满足测度上连续性（命题 4.2(3)）的有限前提，故
  
$$
\mu\Bigl(\limsup_{n\to\infty} A_n\Bigr) = \lim_{N\to\infty} \mu(B_N) \le \lim_{N\to\infty} \sum_{n=N}^{\infty} \mu(A_n) = 0,
$$

  最后一步源自收敛正项级数的余项趋于零。

**4.2.** **第一部分（积分号下求导）**。固定 $t \in (a, b)$，任取非零序列 $h_n \to 0$ 使 $t + h_n \in (a, b)$。对每个 $x \in X$，由微分中值定理存在介于 $t$ 与 $t + h_n$ 之间的 $\xi_n(x)$，使差商满足
  
$$
\left|\frac{f(x, t + h_n) - f(x, t)}{h_n}\right| = \bigl|\partial_t f(x, \xi_n(x))\bigr| \le g(x) \in L^1(\mu).
$$

  当 $n \to \infty$ 时，差商逐点收敛于 $\partial_t f(x, t)$（从而后者可测）。由控制收敛定理 4.11，
  
$$
\lim_{n\to\infty} \frac{F(t + h_n) - F(t)}{h_n} = \int_X \partial_t f(x, t)\,\mathrm{d}\mu(x).
$$

  因 $\{h_n\}$ 任意，即证 $F'(t) = \int_X \partial_t f(x, t)\,\mathrm{d}\mu(x)$。

  **第二部分（计算 Frullani 积分）**。给定 $0 < \alpha < \beta$，固定 $a = \alpha / 2 > 0$，对 $t \in (a, +\infty)$ 定义 $f(x, t) \coloneqq \frac{e^{-\alpha x} - e^{-tx}}{x}$（$x > 0$）。对每个 $t > a$，在 $(0, 1]$ 上由中值定理 $|f(x, t)| \le |t - \alpha|$，在 $[1, \infty)$ 上 $|f(x, t)| \le e^{-\alpha x} + e^{-tx} \in L^1$，故 $f(\cdot, t) \in L^1(0, \infty)$。偏导数满足
  
$$
\bigl|\partial_t f(x, t)\bigr| = e^{-tx} \le e^{-ax} \in L^1(0, \infty).
$$

  应用第一部分，对一切 $t > a$ 有 $F'(t) = \int_0^\infty e^{-tx}\,\mathrm{d} x = \frac{1}{t}$。结合初值 $F(\alpha) = 0$，积分得
  
$$
\int_0^{\infty} \frac{e^{-\alpha x} - e^{-\beta x}}{x}\,\mathrm{d} x = F(\beta) - F(\alpha) = \int_\alpha^\beta \frac{\mathrm{d} t}{t} = \ln\frac{\beta}{\alpha}.
$$

**4.3.** 令 $g_n \coloneqq (f - f_n)^+ = \max(f - f_n, 0)$。因 $f_n \ge 0$ 且 $f \ge 0$，恒有
  
$$
0 \le g_n(x) \le f(x) \in L^1(\mu),
$$

  且由 $f_n \to f$ $\mu$-a.e. 知 $g_n \to 0$ $\mu$-a.e.。对序列 $\{g_n\}$ 应用控制收敛定理 4.11（控制函数为 $f$），立即得到
  
$$
\lim_{n\to\infty} \int_X (f - f_n)^+\,\mathrm{d}\mu = 0.
$$

  再利用实数恒等式 $|u| = u^+ + u^- = 2 u^+ - u$ 于 $u = f - f_n$ 并逐项积分：
  
$$
\int_X |f - f_n|\,\mathrm{d}\mu = 2\int_X (f - f_n)^+\,\mathrm{d}\mu - \Bigl(\int_X f\,\mathrm{d}\mu - \int_X f_n\,\mathrm{d}\mu\Bigr).
$$

  令 $n \to \infty$，右端第一项由上式趋于 $0$，第二项由题设 $\int f_n \to \int f$ 亦趋于 $0$，故 $\lim_{n\to\infty} \int_X |f_n - f|\,\mathrm{d}\mu = 0$。

**4.4.** **(a) 无限测度空间上 Egorov 定理失效**。在 $(\mathbb{R}, \mathcal{L}(\mathbb{R}), m)$ 上取 $f_n \coloneqq \mathbf{1}_{[n, n+1]}$，则 $f_n(x) \to 0$ 处处成立。反设存在可测集 $E \subseteq \mathbb{R}$ 使 $m(\mathbb{R} \setminus E) < 1/2$ 且 $f_n \to 0$ 在 $E$ 上一致收敛。对每个 $n \ge 1$，有
  
$$
m\bigl(E \cap [n, n+1]\bigr) = 1 - m\bigl([n, n+1] \setminus E\bigr) \ge 1 - m(\mathbb{R} \setminus E) > \frac{1}{2} > 0,
$$

  故每个 $E \cap [n, n+1]$ 皆非空，从而 $\sup_{x \in E} |f_n(x) - 0| = 1 \not\to 0$，矛盾。

  **(b) 胖 Cantor 集 $C_{\text{fat}}$ 的 Riemann 与 Lebesgue 可积性对照**。设 $F_0 = [0, 1]$，第 $k$ 步从 $F_{k-1}$ 的 $2^{k-1}$ 段等长闭区间中心各挖去长为 $4^{-k}$ 的开区间得 $F_k$，令 $C_{\text{fat}} = \bigcap_{k=0}^\infty F_k$。所有被挖开区间两两不交，总测度为 $\sum_{k=1}^\infty 2^{k-1} 4^{-k} = \frac{1}{4}\sum_{j=0}^\infty 2^{-j} = \frac{1}{2}$，由测度上连续性得 $m(C_{\text{fat}}) = \lim_{k\to\infty} m(F_k) = 1 - \frac{1}{2} = \frac{1}{2}$。

  由于 $F_k$ 由 $2^k$ 段等长闭区间构成，每段长度为 $\ell_k = m(F_k)/2^k = 2^{-(k+1)} + 2^{-(2k+1)} \to 0$，故 $C_{\text{fat}}$ 不含任何非空开区间（内点为空）。由此对 $[0, 1]$ 的任意分划 $P$，每个子区间 $I_i$ 必含 $C_{\text{fat}}^c$ 中的点，故 $\inf_{I_i} \mathbf{1}_{C_{\text{fat}}} = 0$，下 Darboux 积分恒为 $0$。另一方面，对任意分划 $P$，所有与 $C_{\text{fat}}$ 相交的子区间之并覆盖 $C_{\text{fat}}$，故上和 $U(\mathbf{1}_{C_{\text{fat}}}, P) \ge m(C_{\text{fat}}) = 1/2$；而对第 $k$ 步已挖去的 $2^k - 1$ 个开区间 $(u_j, v_j)$（每段长度均至少为 $4^{-k}$），取 $\delta_k \coloneqq 4^{-(k+1)}$ 并以各 $[u_j + \delta_k, v_j - \delta_k] \subset (u_j, v_j) \subseteq C_{\text{fat}}^c$ 的端点（连同 $0, 1$）构成分划 $P_k$，则这些闭子区间上 $\sup \mathbf{1}_{C_{\text{fat}}} = 0$，其余子区间总长为 $m(F_k) + 2(2^k - 1)\delta_k = \frac{1}{2} + 2^{-k} - 2^{-(2k+1)}$，故 $U(\mathbf{1}_{C_{\text{fat}}}, P_k) \le \frac{1}{2} + 2^{-k} \to \frac{1}{2}$。故上 Darboux 积分为 $1/2 \neq 0$，$\mathbf{1}_{C_{\text{fat}}}$ Riemann 不可积，但其 Lebesgue 积分恰等于 $m(C_{\text{fat}}) = 1/2$。

**4.5.** 先证 $\frac{\sin x}{x} \notin L^1(0, \infty)$：逐段拆分并缩减分母，
  
$$
\begin{aligned}
\int_0^{\infty} \frac{|\sin x|}{x}\,\mathrm{d} x
    &= \sum_{k=0}^{\infty} \int_{k\pi}^{(k+1)\pi} \frac{|\sin x|}{x}\,\mathrm{d} x \\
    &\ge \sum_{k=0}^{\infty} \frac{1}{(k+1)\pi} \int_0^\pi \sin u\,\mathrm{d} u = \frac{2}{\pi}\sum_{k=1}^{\infty} \frac{1}{k} = +\infty.
\end{aligned}
$$

  **(a) 有限区间上的 Fubini 恒等式**。固定 $R > 0$，在乘积空间 $[0, R] \times (0, \infty)$ 上考察 $h(x, y) \coloneqq e^{-xy}\sin x$。由 $|\sin x| \le x$（$x \ge 0$）与 Tonelli 定理 4.19(1)：
  
$$
\begin{aligned}
\int_0^R \int_0^{\infty} |e^{-xy}\sin x|\,\mathrm{d} y\,\mathrm{d} x
    &\le \int_0^R x\Bigl(\int_0^{\infty} e^{-xy}\,\mathrm{d} y\Bigr)\mathrm{d} x \\
    &= \int_0^R 1\,\mathrm{d} x = R < \infty.
\end{aligned}
$$

  故 $h \in L^1([0, R] \times (0, \infty))$。由 Fubini 定理 4.19(2) 合法交换积分次序，并两次分部积分求得内层积分：
  
$$
\begin{aligned}
\int_0^R \frac{\sin x}{x}\,\mathrm{d} x
    &= \int_0^{\infty} \Bigl(\int_0^R e^{-xy}\sin x\,\mathrm{d} x\Bigr)\mathrm{d} y \\
    &= \int_0^{\infty} \frac{1 - e^{-Ry}(y\sin R + \cos R)}{1 + y^2}\,\mathrm{d} y \\
    &= \frac{\pi}{2} - \int_0^{\infty} e^{-Ry}\,\frac{y\sin R + \cos R}{1 + y^2}\,\mathrm{d} y.
\end{aligned}
$$

  **(b) DCT 收敛至 $\pi/2$**。当 $R \ge 1$ 时，由 Cauchy–Schwarz 得 $|y\sin R + \cos R| \le \sqrt{y^2 + 1}$，故被积函数受一致可积函数控制：
  
$$
\left|e^{-Ry}\,\frac{y\sin R + \cos R}{1 + y^2}\right| \le \frac{e^{-Ry}}{\sqrt{1 + y^2}} \le e^{-y} \in L^1(0, \infty).
$$

  且对每个 $y > 0$ 当 $R \to \infty$ 时被积函数趋于 $0$。由控制收敛定理 4.11，余项极限为 $0$，从而 $\lim_{R\to\infty} \int_0^R \frac{\sin x}{x}\,\mathrm{d} x = \frac{\pi}{2}$。

**4.6.** 完整可运行的 Python 验证代码如下：

```python
import numpy as np
from scipy import integrate

def demo_fatou_vs_scheffe() -> None:
    x = np.linspace(0.0, 1.0, 100001)
    for n in [10, 100, 1000]:
        # Fatou 严格空隙列: 尖峰质量恒为 1, 逐点极限为 0
        fn = np.where((x > 0.0) & (x < 1.0 / n), float(n), 0.0)
        int_spike = float(np.trapezoid(fn, x))
        # Scheffe 强收敛列: 在 (0, 1] 逐点趋于 1 (a.e.), 积分恒为 1
        gn = (1.0 + 1.0 / n) * (x ** (1.0 / n))
        l1_err = float(np.trapezoid(np.abs(gn - 1.0), x))
        print(
            f"n={n:4d}: spike integral={int_spike:.4f} (exact 1), "
            f"Scheffe L1={l1_err:.5f}"
        )

def demo_dirichlet_fubini() -> None:
    for R in [10.0, 50.0, 200.0]:
        lhs, _ = integrate.quad(
            lambda t: np.sin(t) / t, 0.0, R, limit=400
        )
        rem, _ = integrate.quad(
            lambda y: np.exp(-R * y)
            * (y * np.sin(R) + np.cos(R))
            / (1.0 + y * y),
            0.0, np.inf, limit=200,
        )
        rhs = 0.5 * np.pi - rem
        diff = abs(lhs - rhs)
        print(
            f"R={R:5.1f}: lhs={lhs:.8f}, "
            f"rhs={rhs:.8f}, diff={diff:.2e}"
        )

if __name__ == "__main__":
    demo_fatou_vs_scheffe()
    demo_dirichlet_fubini()
```

  实验输出显示：尖峰列积分停留在 $1.0$ 附近（体现 Fatou 严格空隙 $0 < 1$），而满足 Scheffé 条件的 $g_n$ 其 $L^1$ 误差按 $0.07010 \to 0.00733 \to 0.00074$ 严格收敛至 $0$；对 $R = 10, 50, 200$，Dirichlet 积分的 Fubini 恒等式左右两端吻合至 $4.44 \times 10^{-16} \sim 1.78 \times 10^{-15}$，达到双精度机器极限。

## 第 5 章

**5.1.** 设 $X = P \sqcup N$ 为 $\nu$ 的 Hahn 分解，$\nu = \nu^+ - \nu^-$ 且 $|\nu| = \nu^+ + \nu^-$（定理 5.2）。对任意满足 $|f(x)| \le 1$ 的可测函数 $f$，有
  
$$
\int_X f\,\mathrm{d}\nu = \int_X f\,\mathrm{d}\nu^+ - \int_X f\,\mathrm{d}\nu^- \le \int_X 1\,\mathrm{d}\nu^+ + \int_X 1\,\mathrm{d}\nu^- = \nu^+(X) + \nu^-(X) = |\nu|(X),
$$

  故上确界不超过 $|\nu|(X)$。反过来，取可测函数 $f^* \coloneqq \mathbf{1}_P - \mathbf{1}_N$，显然 $|f^*| \equiv 1$，且
  
$$
\int_X f^*\,\mathrm{d}\nu = \nu(P) - \nu(N) = \nu^+(X) + \nu^-(X) = |\nu|(X).
$$

  因此上确界精确等于 $|\nu|(X)$ 且可达到。

**5.2.** 若 $\mu(E) = 0$，由 $\nu \ll \mu$ 得 $\nu(E) = 0$，再由 $\lambda \ll \nu$ 得 $\lambda(E) = 0$，故 $\lambda \ll \mu$。记非负可测导数 $g \coloneqq \frac{\mathrm{d}\lambda}{\mathrm{d}\nu}$ 与 $h \coloneqq \frac{\mathrm{d}\nu}{\mathrm{d}\mu}$。先验证换元公式：对一切非负可测函数 $\varphi : X \to [0, \infty]$，均有
  
$$
\int_X \varphi\,\mathrm{d}\nu = \int_X \varphi\,h\,\mathrm{d}\mu.
$$

  事实上，当 $\varphi = \mathbf{1}_A$ 时即为 $\nu(A) = \int_A h\,\mathrm{d}\mu$；由线性性推广至一切非负简单函数；对一般 $\varphi \ge 0$，取简单列 $0 \le \varphi_n \uparrow \varphi$ 并对两端同用 MCT（定理 4.9）即证。现在对任意 $E \in \mathcal{F}$，取 $\varphi = \mathbf{1}_E g \ge 0$ 代入上式，得
  
$$
\lambda(E) = \int_E g\,\mathrm{d}\nu = \int_X (\mathbf{1}_E g)\,\mathrm{d}\nu = \int_X \mathbf{1}_E g h\,\mathrm{d}\mu = \int_E g h\,\mathrm{d}\mu.
$$

  由 Radon–Nikodym 导数的 $\mu$-a.e. 唯一性（定理 5.4），即得 $\frac{\mathrm{d}\lambda}{\mathrm{d}\mu} = gh = \frac{\mathrm{d}\lambda}{\mathrm{d}\nu}\frac{\mathrm{d}\nu}{\mathrm{d}\mu}$ $\mu$-a.e.。

  特别地，若 $\nu \ll \mu$ 与 $\mu \ll \nu$ 互为绝对连续，取 $\lambda = \mu$ 得 $1 = \frac{\mathrm{d}\mu}{\mathrm{d}\mu} = \frac{\mathrm{d}\mu}{\mathrm{d}\nu}\frac{\mathrm{d}\nu}{\mathrm{d}\mu}$ $\mu$-a.e.，这表明 $\frac{\mathrm{d}\nu}{\mathrm{d}\mu} > 0$ $\mu$-a.e. 且 $\frac{\mathrm{d}\mu}{\mathrm{d}\nu} = \bigl(\frac{\mathrm{d}\nu}{\mathrm{d}\mu}\bigr)^{-1}$ $\mu$-a.e.。

**5.3.** 令 $s \coloneqq \frac{\ln 3}{\ln 2}$，满足 $3 \cdot 2^{-s} = 1$。

  **上界**：第 $k$ 步剩余集 $S_k$ 由 $3^k$ 个边长（即直径）为 $2^{-k}$ 的闭等边三角形组成，构成 $S$ 的一个 $2^{-k}$-覆盖。于是
  
$$
\mathcal{H}^s_{2^{-k}}(S) \le 3^k \omega_s \Bigl(\frac{2^{-k}}{2}\Bigr)^s = \frac{\omega_s}{2^s} \bigl(3 \cdot 2^{-s}\bigr)^k = \frac{\omega_s}{2^s}.
$$

  令 $k \to \infty$ 得 $\mathcal{H}^s(S) \le \omega_s 2^{-s} < \infty$，故 $\dim_{\mathcal{H}}(S) \le s$。

  **下界（自相似测度与面积堆积）**：在 $S$ 上构造唯一自相似 Borel 概率测度 $\mu$，使其赋予每个 $k$ 阶子三角形 $T_\sigma$ 相等质量 $\mu(T_\sigma) = 3^{-k}$（可由将 $S$ 映射自符号空间 $\{1,2,3\}^\mathbb{N}$ 上 $(1/3,1/3,1/3)$ 乘积测度的推前获得）。取闭包不改变直径，故可任取闭覆盖集 $U \subseteq \mathbb{R}^2$ 满足 $0 < \operatorname{diam} U < 1$，取唯一整数 $k \ge 0$ 使 $2^{-(k+1)} < \operatorname{diam} U \le 2^{-k}$。若 $U \cap S \neq \emptyset$，任取一点 $x_0 \in U \cap S$。任何与 $U$ 相交的 $k$ 阶子三角形 $T_\sigma$（直径 $2^{-k}$）皆完全落入闭圆盘 $\overline B_{2 \cdot 2^{-k}}(x_0)$ 内。因为所有 $k$ 阶子三角形内部两两不交且各自面积为 $\frac{\sqrt{3}}{4} 4^{-k}$，而该圆盘面积为 $4\pi \cdot 4^{-k}$，故与 $U$ 相交的 $k$ 阶子三角形个数至多为常数 $M \coloneqq \lfloor \frac{16\pi}{\sqrt{3}} \rfloor = 29$（完全独立于 $k$）。由此立得质量分布界：
  
$$
\mu(U) \le M \cdot 3^{-k} = 3M \cdot 3^{-(k+1)} = 3M\,\bigl(2^{-(k+1)}\bigr)^s \le 3M\,(\operatorname{diam} U)^s.
$$

  对 $S$ 的任意 $\delta$-覆盖 $\{U_j\}$ 求和：$1 = \mu(S) \le \sum_j \mu(U_j) \le 3M \sum_j (\operatorname{diam} U_j)^s$，故 $\mathcal{H}^s(S) \ge \frac{\omega_s}{3M 2^s} > 0$。综上 $\dim_{\mathcal{H}}(S) = \frac{\ln 3}{\ln 2}$。

**5.4.** 记 $C_n \coloneqq \frac{1}{n\omega_n^{1/n}}$ 与 $p^* \coloneqq \frac{n}{n-1}$。对非负函数 $u \in C_c^\infty(\mathbb{R}^n)$，分布函数 $V(t) \coloneqq m^n(\{u > t\})$ 单调不增且在 $t > \|u\|_\infty$ 时为零。定义绝对连续函数
  
$$
F(t) \coloneqq \int_0^t V(s)^{\frac{n-1}{n}}\,\mathrm{d} s.
$$

  因 $V$ 单调不增，对一切 $s \in [0, t]$ 有 $V(s) \ge V(t)$，故 $F(t) \ge t\,V(t)^{(n-1)/n}$。对函数 $F(t)^{p^*}$ 关于 $t$ 求导（几乎处处成立）：
  
$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t}\bigl(F(t)^{\frac{n}{n-1}}\bigr)
    &= \frac{n}{n-1} F(t)^{\frac{1}{n-1}} V(t)^{\frac{n-1}{n}} \\
    &\ge \frac{n}{n-1} \bigl(t\,V(t)^{\frac{n-1}{n}}\bigr)^{\frac{1}{n-1}} V(t)^{\frac{n-1}{n}} \\
    &= \frac{n}{n-1}\, t^{\frac{1}{n-1}} V(t).
\end{aligned}
$$

  注意到 $F(0) = 0$，将两端对 $t$ 从 $0$ 积到 $\infty$，并结合层蛋糕公式（命题 6.11 取 $p = \frac{n}{n-1}$）：
  
$$
\begin{aligned}
\Bigl(\int_0^{\infty} V(t)^{\frac{n-1}{n}}\,\mathrm{d} t\Bigr)^{\frac{n}{n-1}}
    &\ge \frac{n}{n-1} \int_0^{\infty} t^{\frac{1}{n-1}} V(t)\,\mathrm{d} t \\
    &= \int_{\mathbb{R}^n} u(x)^{\frac{n}{n-1}}\,\mathrm{d} x.
\end{aligned}
$$

  两边取 $\frac{n-1}{n}$ 次方，随后依次使用整体等周不等式（定理 5.15(1)）与余面积公式（定理 5.13(2)，以及对光滑 $u$ 的正则值 $P(\{u>t\}; \mathbb{R}^n) = \mathcal{H}^{n-1}(u^{-1}(t))$ a.e. $t$）：
  
$$
\begin{aligned}
\|u\|_{L^{\frac{n}{n-1}}(\mathbb{R}^n)}
    &\le \int_0^{\infty} V(t)^{\frac{n-1}{n}}\,\mathrm{d} t \\
    &\le C_n \int_0^{\infty} \mathcal{H}^{n-1}\bigl(u^{-1}(t)\bigr)\,\mathrm{d} t \\
    &= \frac{1}{n\,\omega_n^{1/n}} \int_{\mathbb{R}^n} |\nabla u(x)|\,\mathrm{d} x.
\end{aligned}
$$

**5.5.** **(a) 弱收敛与分布函数连续点收敛等价**。
  
- **必要性（$\Rightarrow$）**：设 $x$ 为 $F$ 的连续点，则 $\mu(\{x\}) = F(x) - F(x^-) = 0$。令 $A = (-\infty, x]$，其边界 $\partial A = \{x\}$ 满足 $\mu(\partial A) = 0$，由 Portmanteau 定理 5.20(v) 立得 $F_n(x) = \mu_n(A) \to \mu(A) = F(x)$。
- **充分性（$\Leftarrow$）**：依 Portmanteau 定理 5.20(iv)，只需对任意开集 $G \subseteq \mathbb{R}$ 证明 $\liminf_{n\to\infty} \mu_n(G) \ge \mu(G)$。将 $G$ 唯一分解为至多可数个两两不交开区间之并 $G = \bigsqcup_{k \ge 1} (a_k, b_k)$。因单调函数 $F$ 的间断点至多可数，其连续点集 $D_F$ 在 $\mathbb{R}$ 中稠密。任给 $\varepsilon > 0$，先取有限项 $K$ 使 $\sum_{k=1}^K \mu((a_k, b_k)) > \mu(G) - \varepsilon$；再由测度下连续性与 $D_F$ 的稠密性，在每段 $(a_k, b_k)$ 内取连续点 $c_k < d_k$（$c_k, d_k \in D_F$）使 $\mu((c_k, d_k]) > \mu((a_k, b_k)) - \varepsilon 2^{-k}$。则
    
$$
\mu_n(G) \ge \sum_{k=1}^K \mu_n\bigl((c_k, d_k]\bigr) = \sum_{k=1}^K \bigl(F_n(d_k) - F_n(c_k)\bigr).
$$

    两边令 $n \to \infty$ 取下极限，利用 $c_k, d_k \in D_F$ 处收敛性得
    
$$
\liminf_{n\to\infty} \mu_n(G) \ge \sum_{k=1}^K \bigl(F(d_k) - F(c_k)\bigr) = \sum_{k=1}^K \mu\bigl((c_k, d_k]\bigr) > \mu(G) - 2\varepsilon.
$$

    由 $\varepsilon > 0$ 任意性证毕。

  **(b) 一致矩界蕴含胎紧与弱收敛子列**。任给 $\varepsilon > 0$，选取 $R > (M / \varepsilon)^{1/p}$ 并取紧区间 $K = [-R, R]$。由 Markov 不等式，对一切 $n \ge 1$ 均有
  
$$
\mu_n(\mathbb{R} \setminus K) = \mu_n\bigl(\{|x| > R\}\bigr) \le \frac{1}{R^p} \int_\mathbb{R} |x|^p\,\mathrm{d}\mu_n(x) \le \frac{M}{R^p} < \varepsilon.
$$

  故 $\{\mu_n\}$ 胎紧。因 $\mathbb{R}$ 为完备可分度量（Polish）空间，由 Prokhorov 定理 5.22 立得 $\{\mu_n\}$ 必含弱收敛子列。

**5.6.** 由 Cantor 测度自相似律（例 5.9(iii)），对任意有界 Borel 函数 $g$ 有 $\int_0^1 g(x)\,\mathrm{d}\mu_\varphi(x) = \frac{1}{2}\int_0^1 g(\frac{x}{3})\,\mathrm{d}\mu_\varphi + \frac{1}{2}\int_0^1 g(\frac{x+2}{3})\,\mathrm{d}\mu_\varphi$。代入 $g(x) = x^m$ 并二项展开，整理得精确递推公式（$M_0 = 1$）：
  
$$
M_m = \frac{1}{2(1 - 3^{-m})} \sum_{j=0}^{m-1} \binom{m}{j} \Bigl(\frac{2}{3}\Bigr)^{m-j} \Bigl(\frac{1}{3}\Bigr)^j M_j.
$$

  逐次代入得 $(M_1,\ldots,M_6)=(1/2,3/8,5/16,87/320,31/128,10215/46592)$。
  完整 Python 验证脚本如下：

```python
from math import comb
import numpy as np

def demo_cantor_moments() -> None:
    M = [1.0]
    for m in range(1, 7):
        rhs = 0.5 * sum(
            comb(m, j) * ((2.0 / 3.0) ** (m - j))
            * ((1.0 / 3.0) ** j) * M[j]
            for j in range(m)
        )
        M.append(rhs / (1.0 - (1.0 / 3.0) ** m))
    # 构造 12 阶 Cantor 区间中点作对称原子逼近
    pts = np.array([0.0])
    for _ in range(12):
        pts = np.concatenate([pts / 3.0, pts / 3.0 + 2.0 / 3.0])
    pts = pts + 0.5 * (3.0 ** (-12))
    for m in range(1, 7):
        est = float(np.mean(pts ** m))
        err = abs(M[m] - est)
        print(
            f"m={m}: exact={M[m]:.8f}, "
            f"atomic={est:.8f}, err={err:.3e}"
        )

def exp1_w1_exact(s: np.ndarray) -> float:
    # 精确分段计算 Exp(1) 分位数绝对差积分 W1
    n = len(s)
    k = np.arange(1, n + 1, dtype=float)
    a, b = 1.0 - k / n, 1.0 - (k - 1.0) / n
    v0 = np.clip(np.exp(-s), a, b)

    def prim(v: np.ndarray, xv: np.ndarray) -> np.ndarray:
        with np.errstate(divide="ignore", invalid="ignore"):
            vlnv = np.where(v > 0.0, v * np.log(v), 0.0)
        return (xv - 1.0) * v + vlnv

    vals = prim(b, s) + prim(a, s) - 2.0 * prim(v0, s)
    return float(np.sum(vals))

def demo_exp_w1_rate() -> None:
    rng = np.random.default_rng(7)
    trials = 400
    lim = np.sqrt(np.pi / 2.0)
    print(f"Theory E[sqrt(N)*W1] -> sqrt(pi/2)={lim:.4f}")
    for n in [100, 400, 1600, 6400]:
        vals = []
        for _ in range(trials):
            samp = np.sort(rng.exponential(1.0, size=n))
            vals.append(np.sqrt(n) * exp1_w1_exact(samp))
        arr = np.array(vals)
        mean = float(np.mean(arr))
        se = float(np.std(arr, ddof=1) / np.sqrt(trials))
        print(f"N={n:4d}: mean={mean:.4f} +/- {se:.4f}")

if __name__ == "__main__":
    demo_cantor_moments()
    demo_exp_w1_rate()
```

  数值结果显示：Cantor 测度前六阶矩分别为 $0.50000000$、$0.37500000$、$0.31250000$、$0.27187500$、$0.24218750$ 与 $0.21924365$，$k=12$ 阶中点原子逼近误差均低于 $2 \times 10^{-12}$，其中六阶矩误差最大，实测为 $1.805 \times 10^{-12}$。对指数分布，令 $G_N(u)=\sqrt N(F_N(F^{-1}(u))-u)$。由分布函数积分公式，$\sqrt N\,W_1=\int_0^1 |G_N(u)|/(1-u)\,\mathrm{d} u$。在截断区间 $[0,1-\delta]$ 上，Donsker 定理给出以布朗桥 $B$ 替换 $G_N$ 的分布极限。又因 $\mathbb{E} G_N(u)^2=u(1-u)$，尾段积分的期望一致不超过 $\int_{1-\delta}^1\sqrt{u/(1-u)}\,\mathrm{d} u\to0$，故极限可延至全区间。逐点由二阶矩界得 $\mathbb{E} |G_N(u)|\to\mathbb{E} |B(u)|$，再用控制收敛得 $\mathbb{E}[\sqrt N\,W_1]\to\sqrt{2/\pi}\int_0^1\sqrt{u/(1-u)}\,\mathrm{d} u=\sqrt{\pi/2}$。对各规模独立重复 $400$ 次精确分段分位数积分后，实测均值与标准误依次为 $1.2346 \pm 0.0224$、$1.2607 \pm 0.0237$、$1.2459 \pm 0.0220$ 与 $1.2653 \pm 0.0233$，均落于理论极限 $\sqrt{\pi/2}$ 的一个标准误之内，在期望意义下确认了 $O(N^{-1/2})$ 收敛率。

## 第 6 章

**6.1.** **第一步**（Lyapunov 对数凸性）。若 $p_1 = \infty$，则 $\frac{1}{p} = \frac{1-\theta}{p_0}$，即 $p_0 = (1-\theta)p$ 且 $p - p_0 = \theta p$，故
  
$$
\int_X |f|^p\,\mathrm{d}\mu = \int_X |f|^{p_0} |f|^{p - p_0}\,\mathrm{d}\mu \le \|f\|_\infty^{\theta p} \|f\|_{p_0}^{(1-\theta)p},
$$

  两边开 $p$ 次方即得。若 $p_1 < \infty$，将 $|f|^p$ 拆为 $|f|^{(1-\theta)p} \cdot |f|^{\theta p}$。注意到指标 $r \coloneqq \frac{p_0}{(1-\theta)p} > 1$ 与 $r' \coloneqq \frac{p_1}{\theta p} > 1$ 满足 $\frac{1}{r} + \frac{1}{r'} = p\bigl(\frac{1-\theta}{p_0} + \frac{\theta}{p_1}\bigr) = 1$。应用 Hölder 不等式（定理 6.2(1)）：
  
$$
\begin{aligned}
\int_X |f|^p\,\mathrm{d}\mu
    &\le \Bigl(\int_X |f|^{p_0}\,\mathrm{d}\mu\Bigr)^{\frac{(1-\theta)p}{p_0}} \Bigl(\int_X |f|^{p_1}\,\mathrm{d}\mu\Bigr)^{\frac{\theta p}{p_1}} \\
    &= \|f\|_{p_0}^{(1-\theta)p} \|f\|_{p_1}^{\theta p},
\end{aligned}
$$

  两边开 $p$ 次方即证。

  **第二步（$\lim_{p\to\infty} \|f\|_p = \|f\|_\infty$）**。若 $\|f\|_\infty = 0$ 则恒为零，显然成立；若 $M \coloneqq \|f\|_\infty > 0$ 且 $0 < \mu(X) < \infty$，一方面有上界 $\|f\|_p \le \mu(X)^{1/p} M$，故 $\limsup_{p\to\infty} \|f\|_p \le M$。另一方面，任给 $\varepsilon \in (0, M)$，集合 $E_\varepsilon \coloneqq \{|f| \ge M - \varepsilon\}$ 必满足 $\mu(E_\varepsilon) > 0$，于是
  
$$
\|f\|_p \ge \Bigl(\int_{E_\varepsilon} (M - \varepsilon)^p\,\mathrm{d}\mu\Bigr)^{1/p} = (M - \varepsilon)\,\mu(E_\varepsilon)^{1/p}.
$$

  令 $p \to \infty$ 得 $\liminf_{p\to\infty} \|f\|_p \ge M - \varepsilon$；由 $\varepsilon$ 任意性得 $\lim_{p\to\infty} \|f\|_p = M = \|f\|_\infty$。

**6.2.** **(a) 凹次加性与完备度量**。若 $a = 0$ 或 $b = 0$ 显然；若 $a, b > 0$，令 $u = \frac{a}{a+b} \in (0, 1)$ 与 $v = \frac{b}{a+b} \in (0, 1)$。因 $0 < p < 1$，有 $u^p \ge u$ 且 $v^p \ge v$，相加得 $u^p + v^p \ge u + v = 1$，乘回 $(a+b)^p$ 即得 $(a+b)^p \le a^p + b^p$。据此 $d_p(f, h) = \int |f - h|^p\,\mathrm{d}\mu \le \int |f - g|^p\,\mathrm{d}\mu + \int |g - h|^p\,\mathrm{d}\mu = d_p(f, g) + d_p(g, h)$，结合非负性与对称性即证 $d_p$ 为度量。完备性证明与定理 6.7 平行：对 $d_p$-Cauchy 列抽子列使 $d_p(f_{n_{k+1}}, f_{n_k}) < 2^{-k}$，令 $g_k = f_{n_{k+1}} - f_{n_k}$，由 $\int \sum_{k=1}^\infty |g_k|^p\,\mathrm{d}\mu < \infty$（MCT）知 $\sum |g_k|^p < \infty$ a.e.，进而 $|g_k| \to 0$ 且 $\sum |g_k| \le (\sum |g_k|^p)^{1/p} < \infty$ a.e.（利用 $(\sum |g_k|)^p \le \sum |g_k|^p$），故 $f_{n_k} \to f$ a.e.，再对 $|f - f_{n_k}|^p \le \sum_{j\ge k} |g_j|^p \le \sum_{j=1}^\infty |g_j|^p \in L^1$ 用 DCT 得 $d_p(f_{n_k}, f) \to 0$，从而全列收敛。

  **(b) 最优拟三角常数**。因 $1/p > 1$，函数 $t \mapsto t^{1/p}$ 凸，故对任意 $u, v \ge 0$ 有 $\bigl(\frac{u+v}{2}\bigr)^{1/p} \le \frac{u^{1/p} + v^{1/p}}{2}$，即 $(u+v)^{1/p} \le 2^{\frac{1}{p}-1}(u^{1/p} + v^{1/p})$。代入 $u = \|f\|_p^p,\; v = \|g\|_p^p$ 并用 (a) 得
  
$$
\|f + g\|_p \le \bigl(\|f\|_p^p + \|g\|_p^p\bigr)^{1/p} \le 2^{\frac{1}{p}-1}\bigl(\|f\|_p + \|g\|_p\bigr).
$$

  在 $[0, 1]$ 上取不交半区间示性函数 $f = \mathbf{1}_{[0, 1/2]}$ 与 $g = \mathbf{1}_{(1/2, 1]}$，则 $\|f\|_p = \|g\|_p = 2^{-1/p}$，而 $\|f+g\|_p = \|\mathbf{1}_{[0,1]}\|_p = 1 = 2^{\frac{1}{p}-1} (2 \cdot 2^{-1/p})$，精确取等。

**6.3.** **证法一（直接 Hölder 拆核）**。当 $p = 1$ 时由 Tonelli 得
  
$$
\|Tf\|_1 \le \int_Y |f(y)| \Bigl(\int_X |K(x,y)|\,\mathrm{d}\mu(x)\Bigr)\mathrm{d}\nu(y) \le B\,\|f\|_1;
$$

  当 $p = \infty$ 时直接得 $|(Tf)(x)| \le \|f\|_\infty \int_Y |K(x,y)|\,\mathrm{d}\nu(y) \le A\,\|f\|_\infty$。对 $1 < p < \infty$，拆核 $|K(x,y)||f(y)| = |K(x,y)|^{1/p'} \cdot \bigl(|K(x,y)|^{1/p}|f(y)|\bigr)$，先对 $y$ 用 Hölder 不等式：
  
$$
\begin{aligned}
|(Tf)(x)|
    &\le \Bigl(\int_Y |K(x,y)|\,\mathrm{d}\nu(y)\Bigr)^{\frac{1}{p'}} \Bigl(\int_Y |K(x,y)|\,|f(y)|^p\,\mathrm{d}\nu(y)\Bigr)^{\frac{1}{p}} \\
    &\le A^{\frac{1}{p'}} \Bigl(\int_Y |K(x,y)|\,|f(y)|^p\,\mathrm{d}\nu(y)\Bigr)^{\frac{1}{p}}.
\end{aligned}
$$

  两边取 $p$ 次方、对 $x$ 积分并应用 Tonelli 定理 4.19(1)：
  
$$
\|Tf\|_p^p \le A^{\frac{p}{p'}} \int_Y |f(y)|^p \Bigl(\int_X |K(x,y)|\,\mathrm{d}\mu(x)\Bigr)\mathrm{d}\nu(y) \le A^{p - 1} B\,\|f\|_p^p,
$$

  开 $p$ 次方立得 $\|Tf\|_p \le A^{1 - 1/p} B^{1/p} \|f\|_p$。

  **证法二**（Riesz–Thorin 插值法）。由上述两端估计已知 $\|T\|_{L^\infty \to L^\infty} \le A$（$p_0 = q_0 = \infty, M_0 = A$）与 $\|T\|_{L^1 \to L^1} \le B$（$p_1 = q_1 = 1, M_1 = B$）。对任意 $p \in (1, \infty)$，取 $\theta = 1/p \in (0, 1)$，满足 $\frac{1}{p_\theta} = \frac{1-\theta}{\infty} + \frac{\theta}{1} = \frac{1}{p}$ 且 $q_\theta = p$。直接套用 Riesz–Thorin 复插值定理 6.15 即得 $\|T\|_{L^p \to L^p} \le A^{1 - 1/p} B^{1/p}$。

**6.4.** **(a) $L^\infty([0, 1])$ 不可分**。对每个 $t \in (0, 1)$ 定义 $f_t \coloneqq \mathbf{1}_{[0, t]} \in L^\infty([0, 1])$。对任意 $0 < s < t < 1$，差函数 $|f_t - f_s| = \mathbf{1}_{(s, t]}$ 在正测度区间 $(s, t]$ 上恒取 $1$，故 $\|f_t - f_s\|_\infty = 1$。由此以 $f_t$ 为心、$1/2$ 为半径的开球族 $\{B_{1/2}(f_t)\}_{t \in (0,1)}$ 构成不可数个两两不相交的非空开集。任何稠密子集 $D \subseteq L^\infty([0, 1])$ 必在每个球内至少含有一点，故 $|D| \ge |(0, 1)| = 2^{\aleph_0}$，不可能是可数集。

  **(b) $L^1([0, 1]) \subsetneq (L^\infty([0, 1]))^*$**。反设存在 $h \in L^1([0, 1])$ 使得对一切 $g \in C([0, 1])$ 有 $\int_0^1 g(x) h(x)\,\mathrm{d} x = g(0)$。考察连续分段线性“帐篷”序列
  
$$
g_n(x) \coloneqq \max(0,\, 1 - nx) \in C([0, 1]), \qquad n = 1, 2, \dots.
$$

  显然对一切 $n$ 有 $g_n(0) = 1$，而在一切 $x \in (0, 1]$ 上有 $\lim_{n\to\infty} g_n(x) = 0$（即 $g_n h \to 0$ a.e.），且 $|g_n(x) h(x)| \le |h(x)| \in L^1([0, 1])$。应用控制收敛定理 4.11，立得矛盾：
  
$$
1 = \lim_{n\to\infty} g_n(0) = \lim_{n\to\infty} \int_0^1 g_n(x) h(x)\,\mathrm{d} x = \int_0^1 0\,\mathrm{d} x = 0.
$$

  故 $\delta_0$ 的 Hahn–Banach 延拓 $\Lambda \in (L^\infty([0, 1]))^*$ 不能由任何 $L^1$ 函数表示。

**6.5.** **(a) 尖锐性、不可达性与对偶 Hardy 不等式**。
  
- *尖锐性*：对测试函数 $f_\varepsilon(x) = x^{-1/p + \varepsilon}\mathbf{1}_{(0, 1)}(x)$（$\varepsilon > 0$），直接积分得 $\|f_\varepsilon\|_{L^p(0,\infty)}^p = \int_0^1 x^{-1 + p\varepsilon}\,\mathrm{d} x = \frac{1}{p\varepsilon}$。而在 $x \in (0, 1)$ 上有
    
$$
(H f_\varepsilon)(x) = \frac{1}{x}\int_0^x t^{-1/p + \varepsilon}\,\mathrm{d} t = \frac{x^{-1/p + \varepsilon}}{1 - \frac{1}{p} + \varepsilon} = \frac{f_\varepsilon(x)}{1 - \frac{1}{p} + \varepsilon},
$$

    在 $x \ge 1$ 上有 $(Hf_\varepsilon)(x) = \bigl(1 - \frac{1}{p} + \varepsilon\bigr)^{-1} x^{-1}$。于是
    
$$
\begin{aligned}
\frac{\|Hf_\varepsilon\|_{L^p(0,\infty)}}{\|f_\varepsilon\|_{L^p(0,\infty)}}
      &= \frac{1}{1 - \frac{1}{p} + \varepsilon}\left(1 + \frac{p\varepsilon}{p - 1}\right)^{1/p} \\
      &= \frac{p}{p - 1}\left(1 + \frac{p\varepsilon}{p - 1}\right)^{-\frac{p-1}{p}} \xrightarrow{\varepsilon \to 0^+} \frac{p}{p - 1}.
\end{aligned}
$$

    结合定理 6.4(1) 的上界，即证精确算子范数 $\|H\|_{L^p \to L^p} = \frac{p}{p-1}$。
- *不可达性*：反设存在非零非负函数 $f \in L^p(0, \infty)$ 使 $\|Hf\|_p = \frac{p}{p-1}\|f\|_p > 0$。回溯定理 6.4(1) 所调用的 Minkowski 积分不等式证明（定理 6.2(3)），等号成立要求对几乎处处 $s \in (0, 1)$，Hölder 不等式在函数 $x \mapsto f(sx)$ 与 $x \mapsto (Hf)(x)^{p-1}$ 上均取等，故存在 $c(s) > 0$ 使 $f(sx) = c(s)(Hf)(x)$ 对几乎处处 $x > 0$ 成立。两边取 $L^p(\mathrm{d} x)$ 范数得 $s^{-1/p}\|f\|_p = c(s)\|Hf\|_p = c(s)\frac{p}{p-1}\|f\|_p$，从而 $c(s) = \frac{p-1}{p} s^{-1/p}$，即
    
$$
(sx)^{1/p} f(sx) = \frac{p - 1}{p}\,x^{1/p}(Hf)(x) \qquad \text{对 a.e. } (s, x) \in (0, 1) \times (0, \infty).
$$

    因 $f \ge 0$ 非零，存在 $x_1 > 0$ 使 $x > x_1$ 时恒有 $(Hf)(x) > 0$。由 Fubini 定理，可选递增列 $x_k \uparrow \infty$ 使对每个 $k$ 均有 $0 < (Hf)(x_k) < \infty$，且令 $t = s x_k$ 后得 $t^{1/p} f(t) = \frac{p-1}{p} x_k^{1/p}(Hf)(x_k) \eqqcolon C_k > 0$ 对 a.e. $t \in (0, x_k)$ 成立。因区间 $(0, x_k)$ 逐次嵌套，所有 $C_k$ 必等于同一正常数 $C > 0$，故 $f(t) = C t^{-1/p}$ a.e. 于 $(0, \infty)$，这导致 $\int_0^\infty f(t)^p\,\mathrm{d} t = C^p \int_0^\infty t^{-1}\,\mathrm{d} t = +\infty$，与 $f \in L^p(0, \infty)$ 矛盾。
- *对偶 Hardy 不等式*：对任意非负 $f \in L^p(0, \infty)$ 与 $g \in L^{p'}(0, \infty)$，由 Tonelli 定理 4.19(1) 换序得
    
$$
\int_0^{\infty} (Hf)(x)\,g(x)\,\mathrm{d} x
      = \int_0^{\infty} f(t)\left(\int_t^{\infty} \frac{g(x)}{x}\,\mathrm{d} x\right)\mathrm{d} t
      = \int_0^{\infty} f(t)\,(H^* g)(t)\,\mathrm{d} t.
$$

    由 $L^p$ 对偶定理 6.9，伴随算子满足 $\|H^*\|_{L^{p'} \to L^{p'}} = \|H\|_{L^p \to L^p} = \frac{p}{p-1} = p'$。记 $q \coloneqq p' \in (1, \infty)$，即得尖锐对偶 Hardy 不等式 $\|H^* g\|_{L^q(0,\infty)} \le q\,\|g\|_{L^q(0,\infty)}$。

  **(b) 端点性质与 Marcinkiewicz 常数渐近对比**。在 $L^1(0, \infty)$ 上取 $f = \mathbf{1}_{(0, 1]}$，当 $x > 1$ 时 $(Hf)(x) = 1/x$，故 $\int_0^\infty (Hf)(x)\,\mathrm{d} x \ge \int_1^\infty \frac{\mathrm{d} x}{x} = +\infty$，$H$ 不在 $L^1$ 上有界。但对任意 $f \in L^1(0, \infty)$ 与 $\alpha > 0$，由积分三角不等式恒有 $|(Hf)(x)| \le \frac{1}{x}\int_0^x |f(t)|\,\mathrm{d} t \le \frac{\|f\|_1}{x}$，故 $\{x > 0 \mid |(Hf)(x)| > \alpha\} \subseteq (0, \|f\|_1 / \alpha)$，立得弱型 $(1, 1)$ 界
  
$$
m\bigl(\{|Hf| > \alpha\}\bigr) \le \frac{\|f\|_1}{\alpha} \implies \|Hf\|_{L^{1,\infty}} \le \|f\|_{L^1} \quad (A_0 = 1).
$$

  又显然 $|(Hf)(x)| \le \frac{1}{x}\int_0^x \|f\|_\infty\,\mathrm{d} t = \|f\|_\infty$（强型 $(\infty, \infty)$，$A_1 = 1$）。代入 Marcinkiewicz 定理 6.16（$p_0=1, p_1=\infty$）得 $\|Hf\|_p \le C_{\mathrm{M}}(p)\,\|f\|_p$，其中 $C_{\mathrm{M}}(p) = 2\bigl(\frac{p}{p-1}\bigr)^{1/p}$。对比尖锐常数 $C_{\mathrm{sharp}}(p) = \frac{p}{p-1}$：
  
- 当 $p \to 1^+$ 时，因 $\lim_{p\to 1^+} (p-1)^{1 - 1/p} = \lim_{p\to 1^+} e^{\frac{p-1}{p}\ln(p-1)} = 1$，有 $C_{\mathrm{M}}(p) / C_{\mathrm{sharp}}(p) = 2\bigl(\frac{p-1}{p}\bigr)^{1 - 1/p} \to 2$，两者具有**完全相同的奇异发散阶 $O((p-1)^{-1})$**，实插值仅多出一个普遍因子 $2$；
- 当 $p \to \infty$ 时，$C_{\mathrm{sharp}}(p) \to 1$ 而 $C_{\mathrm{M}}(p) \to 2$（同样仅差截断分裂因子 $2$）。

**6.6.** 完整可运行的 Python 数值验证脚本如下：

```python
import numpy as np
from scipy import integrate

def demo_sharp_hardy_constant() -> None:
    # 对数网格 x = exp(s), s in [-200, 0], dx = x ds
    s = np.linspace(-200.0, 0.0, 20001)
    t = np.exp(s)
    for p in [1.5, 2.0, 3.0]:
        sharp = p / (p - 1.0)
        ratios = []
        for eps in [0.2, 0.05, 0.01]:
            alpha = -1.0 / p + eps
            f = t ** alpha
            # 计入 [0, t0] 解析初值积分, 消除左端边界层亏损
            init = (t[0] ** (1.0 + alpha)) / (1.0 + alpha)
            cum = init + integrate.cumulative_trapezoid(
                f * t, s, initial=0.0
            )
            hf = cum / t
            tail = t[0] ** (p * eps) / (p * eps)
            norm_f = (tail + np.trapezoid((f ** p) * t, s)) ** (1.0 / p)
            norm_hf = (
                tail / (1.0 + alpha) ** p
                + np.trapezoid((hf ** p) * t, s)
            ) ** (1.0 / p)
            ratios.append(norm_hf / norm_f)
        vals = ", ".join(f"{v:.4f}" for v in ratios)
        print(f"p={p:.1f} (sharp={sharp:.4f}): {vals}")

def demo_dft_riesz_thorin() -> None:
    n = 16
    k = np.arange(n)
    F = np.exp(-2j * np.pi * np.outer(k, k) / n) / np.sqrt(n)
    rng = np.random.default_rng(123)
    e0 = np.zeros(n)
    e0[0] = 1.0
    for p in [1.0, 1.25, 1.5, 1.75, 2.0]:
        q = np.inf if p == 1.0 else p / (p - 1.0)
        rt_bound = n ** (0.5 - 1.0 / p)
        best = 0.0
        for _ in range(2000):
            v = rng.standard_normal(n) + 1j * rng.standard_normal(n)
            num = np.linalg.norm(F @ v, ord=q)
            den = np.linalg.norm(v, ord=p)
            best = max(best, float(num / den))
        e0_num = np.linalg.norm(F @ e0, ord=q)
        e0_ratio = float(e0_num / np.linalg.norm(e0, ord=p))
        print(
            f"p={p:.2f}, q={q:5.2f}: rand={best:.4f}, "
            f"e0={e0_ratio:.4f}, RT={rt_bound:.4f}"
        )

if __name__ == "__main__":
    demo_sharp_hardy_constant()
    demo_dft_riesz_thorin()
```

  实验结果清晰证实：(a) 计入 $[0, e^{-200}]$ 上的解析初值积分后，随 $\varepsilon = 0.2, 0.05, 0.01$ 递降，测试族 $f_\varepsilon(x) = x^{-1/p + \varepsilon}$ 在 $(0, 1]$ 上的 Hardy 范数比在数值误差内符合解析值 $(1 - 1/p + \varepsilon)^{-1}$ 并单调逼近尖锐常数 $p/(p-1)$，实测为 $p=1.5$ 对应 $1.8750 \to 2.6087 \to 2.9126 \uparrow 3.0$，$p=2$ 对应 $1.4286 \to 1.8182 \to 1.9608 \uparrow 2.0$，$p=3$ 对应 $1.1539 \to 1.3954 \to 1.4778 \uparrow 1.5$；(b) 归一化 DFT 矩阵 $F_{16}$ 满足两端界 $\|F_{16}\|_{1\to\infty} = 0.25$ 与 $\|F_{16}\|_{2\to 2} = 1.0$，所有中间指标随机向量的比值均严格落入 Riesz–Thorin 上界 $16^{\frac{1}{2}-\frac{1}{p}}$（依次为 $0.2500, 0.4353, 0.6300, 0.8203, 1.0000$）之下，且标准基向量 $e_0$ 精确取达等号（离散 Hausdorff–Young 极值性）。

## 第 7 章

**7.1.** 记 $u(x, y) = e^x(x\cos y - y\sin y)$，逐项求一、二阶偏导数：
  
$$
\begin{aligned}
u_x &= e^x\bigl((x+1)\cos y - y\sin y\bigr), &
    u_{xx} &= e^x\bigl((x+2)\cos y - y\sin y\bigr), \\
    u_y &= e^x\bigl(-(x+1)\sin y - y\cos y\bigr), &
    u_{yy} &= e^x\bigl(-(x+2)\cos y + y\sin y\bigr).
\end{aligned}
$$

  两式相加立即得 $\Delta u = u_{xx} + u_{yy} \equiv 0$，故 $u$ 在全平面 $\mathbb{R}^2$ 上调和。

  为求共轭调和函数 $v(x, y)$，利用 Cauchy–Riemann 方程的第一式 $v_y = u_x = e^x\bigl((x+1)\cos y - y\sin y\bigr)$ 关于 $y$ 不定积分（注意 $\int (-y\sin y)\,\mathrm{d} y = y\cos y - \sin y$）：
  
$$
v(x, y) = e^x\bigl((x+1)\sin y + y\cos y - \sin y\bigr) + \phi(x)
    = e^x(x\sin y + y\cos y) + \phi(x),
$$

  其中 $\phi(x)$ 为仅依赖 $x$ 的光滑实函数。再代入第二式 $v_x = -u_y$：
  
$$
e^x\bigl((x+1)\sin y + y\cos y\bigr) + \phi'(x)
    = e^x\bigl((x+1)\sin y + y\cos y\bigr),
$$

  故 $\phi'(x) \equiv 0$，即 $\phi(x) \equiv C \in \mathbb{R}$ 为任意实常数。因此全体共轭调和函数为 $v(x, y) = e^x(x\sin y + y\cos y) + C$，合并成全纯函数：
  
$$
f(z) = u + iv = e^x(x + iy)(\cos y + i\sin y) + iC = z e^z + iC.
$$

**7.2.** 被积函数为偶函数，故 $I \coloneqq \int_0^\infty \frac{\mathrm{d} x}{1+x^4} = \frac{1}{2}\int_{-\infty}^\infty \frac{\mathrm{d} x}{1+x^4}$。考虑亚纯函数 $f(z) = \frac{1}{1+z^4}$ 沿上半平面正向半圆围道 $\gamma_R = [-R, R] \cup C_R$（$C_R = \{R e^{i\theta} \mid 0 \le \theta \le \pi\},\; R > 1$）的积分。

  方程 $z^4 = -1 = e^{i\pi}$ 的四个根为 $e^{i(\pi+2k\pi)/4}$（$k=0,1,2,3$），落入上半平面的单极点为 $z_1 = e^{i\pi/4}$ 与 $z_2 = e^{3i\pi/4}$。利用单极点留数速算公式（定理 7.10）及 $z_k^4 = -1$：
  
$$
\operatorname{Res}(f, z_k) = \frac{1}{4 z_k^3} = \frac{z_k}{4 z_k^4} = -\frac{z_k}{4}
    \qquad (k = 1, 2).
$$

  两留数之和为
  
$$
\begin{aligned}
\operatorname{Res}(f, z_1) + \operatorname{Res}(f, z_2)
    &= -\frac{1}{4}\!\left(\frac{1+i}{\sqrt{2}} + \frac{-1+i}{\sqrt{2}}\right) \\
    &= -\frac{i}{2\sqrt{2}}.
\end{aligned}
$$

  在圆弧 $C_R$ 上，由反三角不等式 $|1 + z^4| \ge R^4 - 1$，故
  
$$
\left|\int_{C_R} \frac{\mathrm{d} z}{1 + z^4}\right| \le \frac{\pi R}{R^4 - 1} \xrightarrow{R \to \infty} 0.
$$

  由 Cauchy 留数定理令 $R \to \infty$ 得 $\int_{-\infty}^\infty \frac{\mathrm{d} x}{1+x^4} = 2\pi i \bigl(-\frac{i}{2\sqrt{2}}\bigr) = \frac{\pi}{\sqrt{2}}$，除以 $2$ 即得
  
$$
\int_{0}^{\infty} \frac{\mathrm{d} x}{1 + x^4} = \frac{\pi}{2\sqrt{2}}.
$$

**7.3.** 设 $p(z) = z^4 - 6z + 3$。
  
1. **在圆周 $|z| = 1$ 上**：拆分 $f_1(z) = -6z$ 与 $g_1(z) = z^4 + 3$。沿 $|z| = 1$ 恒有
    
$$
|g_1(z)| \le |z|^4 + 3 = 4 < 6 = |f_1(z)|.
$$

    由 Rouché 定理（定理 7.12(2)），$p = f_1 + g_1$ 在 $|z| < 1$ 内与 $f_1(z) = -6z$ 具有相同零点数，即恰有 $1$ 个零点，且 $|z| = 1$ 上无零点。
2. **在圆周 $|z| = 2$ 上**：拆分 $f_2(z) = z^4$ 与 $g_2(z) = -6z + 3$。沿 $|z| = 2$ 恒有
    
$$
|g_2(z)| \le 6|z| + 3 = 15 < 16 = |f_2(z)|.
$$

    由 Rouché 定理，$p$ 在 $|z| < 2$ 内与 $f_2(z) = z^4$ 具有相同零点数，即全部 $4$ 个零点均落于 $|z| < 2$ 内。减去 $|z| < 1$ 内的 $1$ 个零点（边界 $|z|=1$ 无根），圆环 $\{1 < |z| < 2\}$ 内精确包含 $4 - 1 = 3$ 个零点。
3. **全部为单根**：反证。若 $z_0 \in \mathbb{C}$ 为重根，则同时满足 $p(z_0) = 0$ 与 $p'(z_0) = 4 z_0^3 - 6 = 0$，后者给出 $z_0^3 = \frac{3}{2}$。代入 $p(z_0) = z_0 \cdot z_0^3 - 6z_0 + 3 = -\frac{9}{2} z_0 + 3 = 0$ 解得 $z_0 = \frac{2}{3}$；但 $(\frac{2}{3})^3 = \frac{8}{27} \neq \frac{3}{2}$，矛盾。故四个复根两两互异，皆为单根。

**7.4.** 固定任意 $z_0 \in \mathbb{D}$，记 $w_0 \coloneqq f(z_0) \in \mathbb{D}$。利用定理 7.15(3) 中的单位圆盘自同构 $\psi_a(z) = \frac{z-a}{1-\bar{a}z}$（其逆为 $\psi_{-a}$，将 $0$ 映至 $a$），构造复合全纯自映射
  
$$
g \coloneqq \psi_{w_0} \circ f \circ \psi_{-z_0} : \mathbb{D} \to \mathbb{D}.
$$

  显然 $g(0) = \psi_{w_0}(f(z_0)) = \psi_{w_0}(w_0) = 0$，满足 Schwarz 引理条件。直接求导得
  
$$
\psi_a'(z) = \frac{(1 - \bar{a}z) + \bar{a}(z - a)}{(1 - \bar{a}z)^2} = \frac{1 - |a|^2}{(1 - \bar{a}z)^2},
$$

  故 $\psi_{w_0}'(w_0) = \frac{1}{1 - |w_0|^2}$ 与 $\psi_{-z_0}'(0) = 1 - |z_0|^2$。由链式法则算出
  
$$
g'(0) = \psi_{w_0}'(w_0)\, f'(z_0)\, \psi_{-z_0}'(0)
    = \frac{1 - |z_0|^2}{1 - |f(z_0)|^2}\, f'(z_0).
$$

  对 $g$ 应用 Schwarz 引理（定理 7.15(1)），立得 $|g'(0)| \le 1$，移项即证
  
$$
\frac{|f'(z_0)|}{1 - |f(z_0)|^2} \le \frac{1}{1 - |z_0|^2}.
$$

  等号在 $z_0$ 成立 $\iff |g'(0)| = 1 \iff$ 存在旋转常数 $e^{i\theta}$ 使 $g(z) = e^{i\theta} z$（定理 7.15(2)）$\iff f(z) = \psi_{-w_0}\bigl(e^{i\theta}\psi_{z_0}(z)\bigr) \in \operatorname{Aut}(\mathbb{D})$。

**7.5.** 因闭圆环 $A = \{z \in \mathbb{C} \mid r_1 \le |z| \le r_2\}$ 连通，它必含于开集 $\Omega$ 的唯一连通分支 $U_0$ 中。若 $f|_{U_0} \equiv 0$，则 $M(r) = 0$ 对一切 $r \in [r_1, r_2]$ 成立，不等式 $M(r) \le M(r_1)^{1-\theta} M(r_2)^\theta$ 平凡成立。以下设 $f|_{U_0} \not\equiv 0$。因圆周 $\{|z| = r_1\}$ 与 $\{|z| = r_2\}$ 在连通区域 $U_0$ 内皆含聚点，由全纯函数唯一性定理（定理 7.6(4)）立知 $M(r_1) > 0$ 与 $M(r_2) > 0$；又由题设 $0 < r_1 < r_2$ 保证分母 $\ln r_2 - \ln r_1 > 0$。

  任取有理数 $p/q \in \mathbb{Q}$（$p \in \mathbb{Z},\; q \in \mathbb{Z}_{>0}$）。因指数为整数，辅助函数 $h(z) \coloneqq z^p f(z)^q$ 是闭圆环 $A = \{r_1 \le |z| \le r_2\}$ 邻域上的**单值全纯函数**（无需割缝取分支）。对 $h$ 在有界区域 $A$ 上应用最大模原理（定理 7.14(2)），对一切满足 $|z| = r \in [r_1, r_2]$ 的点有
  
$$
r^p |f(z)|^q = |h(z)| \le \max\bigl\{r_1^p M(r_1)^q,\; r_2^p M(r_2)^q\bigr\}.
$$

  两边先取 $q$ 次正实根再对 $|z| = r$ 取最大值，得
  
$$
r^{p/q} M(r) \le \max\bigl\{r_1^{p/q} M(r_1),\; r_2^{p/q} M(r_2)\bigr\}.
$$

  由有理数集 $\mathbb{Q}$ 在 $\mathbb{R}$ 中稠密以及实函数 $\alpha \mapsto r^\alpha$ 连续，上述不等式对**一切实数** $\alpha \in \mathbb{R}$ 成立：
  
$$
r^\alpha M(r) \le \max\bigl\{r_1^\alpha M(r_1),\; r_2^\alpha M(r_2)\bigr\}.
$$

  现选取唯一实数 $\alpha$ 平衡右端两项，使 $r_1^\alpha M(r_1) = r_2^\alpha M(r_2)$，即
  
$$
\alpha \coloneqq -\frac{\ln M(r_2) - \ln M(r_1)}{\ln r_2 - \ln r_1}.
$$

  代入不等式并取对数，整理得
  
$$
\begin{aligned}
\ln M(r) &\le \ln M(r_1) + \alpha(\ln r_1 - \ln r) \\
    &= \ln M(r_1) + \frac{\ln(r/r_1)}{\ln(r_2/r_1)}\bigl(\ln M(r_2) - \ln M(r_1)\bigr) \\
    &= (1 - \theta)\ln M(r_1) + \theta\ln M(r_2),
\end{aligned}
$$

  两边取指数即证 $M(r) \le M(r_1)^{1-\theta} M(r_2)^\theta$。

**7.6.** 对 $f(z) = e^z - 3z^2$，在单位圆周 $|z| = 1$ 上有 $|e^z| = e^{\operatorname{Re} z} \le e < 3 = |-3z^2|$，由 Rouché 定理知 $f$ 在 $|z| < 1$ 内恰有 $2$ 个零点 $z_1, z_2$（计重数）。对数导数 $f'/f$ 在 $m$ 重零点 $z_j$ 处留数为 $m$，故 $z^k f'(z)/f(z)$ 的留数为 $m z_j^k$，由留数定理得幂和 $S_k = z_1^k + z_2^k = \frac{1}{2\pi i}\oint_{|z|=1} z^k \frac{f'(z)}{f(z)}\,\mathrm{d} z$；再由 Newton 恒等式 $e_1 = S_1,\; e_2 = \frac{1}{2}(S_1^2 - S_2)$ 直接还原二次方程 $z^2 - e_1 z + e_2 = 0$。完整可运行脚本如下：

```python
import numpy as np

def delves_lyness_demo() -> None:
    # Delves-Lyness 围道求根法: 求解 exp(z) - 3*z*z = 0 于单位圆盘内
    n = 512
    th = 2.0 * np.pi * np.arange(n) / n
    z = np.exp(1j * th)
    f = np.exp(z) - 3.0 * (z ** 2)
    fp = np.exp(z) - 6.0 * z
    # 沿单位圆周 (1/(2pi i)) g(z) dz = z g(z) dtheta/(2pi)
    weight = z * fp / f
    cnt = np.mean(weight)
    s1 = np.mean(z * weight)
    s2 = np.mean((z ** 2) * weight)
    e1, e2 = s1, 0.5 * (s1 ** 2 - s2)
    roots = np.roots([1.0, -e1, e2])
    print(f"Zero count N = {cnt.real:.12f}")
    for idx, r in enumerate(roots, 1):
        res = abs(np.exp(r) - 3.0 * (r ** 2))
        print(f"root {idx}: z={r.real:+.12f}{r.imag:+.2e}j, "
              f"|f(z)|={res:.2e}")

def poisson_step_boundary_demo() -> None:
    # 阶跃边值 h(phi) = 1 (0 < phi < pi), 0 (pi < phi < 2pi)
    m = 512
    phi = 2.0 * np.pi * (np.arange(m) + 0.5) / m
    h_step = (phi < np.pi).astype(float)
    th = np.linspace(0.15, np.pi - 0.15, 50)
    print("\n--- Step boundary Poisson error vs radius r ---")
    for r in [0.5, 0.9, 0.99]:
        diff = th[:, None] - phi[None, :]
        kernel = (1.0 - r ** 2) / (1.0 - 2.0 * r * np.cos(diff) + r ** 2)
        u_num = np.mean(kernel * h_step[None, :], axis=1)
        u_ex = (0.5
                + np.arctan(2.0 * r * np.sin(th) / (1.0 - r ** 2))
                / np.pi)
        err = np.max(np.abs(u_num - u_ex))
        print(f"r={r:.2f}, M={m}: max_err={err:.3e}")

if __name__ == "__main__":
    delves_lyness_demo()
    poisson_step_boundary_demo()
```

  运行结果显示：(a) 围道积分准确还原两个实根 $z_1 \approx 0.910007572489$ 与 $z_2 \approx -0.458962267537$，残差 $|f(z_j)|$ 均达到 $10^{-15}$ 机器精度；(b) 对不连续阶跃边值，固定 $M=512$ 节点时，随着半径 $r$ 逼近边界（$0.5 \to 0.9 \to 0.99$），Poisson 核峰宽缩小为 $O(1-r)$，数值最大误差从 $2.75\times 10^{-6}$、$5.59\times 10^{-5}$ 增至 $1.16\times 10^{-2}$，反映了近边界层奇性对离散求积分辨率的更高要求。

## 第 8 章

**8.1.** 记 $S_M(w) \coloneqq \pi w \prod_{m=1}^M \bigl(1 - \frac{w^2}{m^2}\bigr)$，由例 8.6 知 $S_M(w) \to \sin(\pi w)$。对任意非整数 $z \notin \frac{1}{2}\mathbb{Z}$，将 $S_{2N}(2z)$ 中的偶指标 $m = 2k$（$1 \le k \le N$）与奇指标 $m = 2n + 1$（$0 \le n \le N - 1$）分离：
  
$$
\begin{aligned}
\frac{S_{2N}(2z)}{2 S_N(z)}
    &= \frac{2\pi z \prod_{k=1}^N \bigl(1 - \frac{z^2}{k^2}\bigr)\prod_{n=0}^{N-1}\bigl(1 - \frac{4z^2}{(2n+1)^2}\bigr)}{2\pi z \prod_{k=1}^N \bigl(1 - \frac{z^2}{k^2}\bigr)} \\
    &= \prod_{n=0}^{N-1}\left(1 - \frac{4z^2}{(2n+1)^2}\right).
\end{aligned}
$$

  令 $N \to \infty$，左端收敛至 $\frac{\sin(2\pi z)}{2\sin(\pi z)} = \cos(\pi z)$，再由连续性延拓至全体 $z \in \mathbb{C}$ 即证
  
$$
\cos(\pi z) = \prod_{n=0}^{\infty} \left(1 - \frac{4z^2}{(2n+1)^2}\right).
$$

  在 $\sin(\pi z) = \pi z \prod_{n=1}^\infty \bigl(1 - \frac{z^2}{n^2}\bigr)$ 中代入 $z = \frac{1}{2}$：
  
$$
\begin{aligned}
1 &= \sin\frac{\pi}{2}
    = \frac{\pi}{2}\prod_{n=1}^{\infty}\left(1 - \frac{1}{4n^2}\right) \\
    &= \frac{\pi}{2}\prod_{n=1}^{\infty}\frac{(2n-1)(2n+1)}{(2n)^2},
\end{aligned}
$$

  两边取倒数即得 Wallis 乘积公式 $\frac{\pi}{2} = \prod_{n=1}^\infty \frac{(2n)^2}{(2n-1)(2n+1)}$。

**8.2.** 1. 在 Euler 余元公式 $\Gamma(s)\Gamma(1-s) = \frac{\pi}{\sin(\pi s)}$ 中令 $s = \frac{1}{2}$，得 $\Gamma(\frac{1}{2})^2 = \pi$。由定义 $\Gamma(\frac{1}{2}) = \int_0^\infty t^{-1/2}e^{-t}\,\mathrm{d} t > 0$，故 $\Gamma(\frac{1}{2}) = \sqrt{\pi}$。
2. 连续两次调用 $\Gamma(s) = \Gamma(s+1)/s$：
    
$$
\Gamma\!\left(-\frac{3}{2}\right)
      = \frac{\Gamma(-1/2)}{-3/2}
      = \frac{\Gamma(1/2)}{(-3/2)(-1/2)}
      = \frac{4}{3}\sqrt{\pi}.
$$
3. 对 $\operatorname{Re} s > 0$，取积分共轭直接得 $\overline{\Gamma(s)} = \Gamma(\bar{s})$（由唯一性定理延拓至全平面）。特别对 $s = \frac{1}{2} + it$（$t \in \mathbb{R}$），$1 - s = \frac{1}{2} - it = \bar{s}$，故
    
$$
\begin{aligned}
\left|\Gamma\!\left(\frac{1}{2} + it\right)\right|^2
      &= \Gamma\!\left(\frac{1}{2} + it\right)\Gamma\!\left(\frac{1}{2} - it\right) \\
      &= \frac{\pi}{\sin\bigl(\frac{\pi}{2} + i\pi t\bigr)}
      = \frac{\pi}{\cos(i\pi t)}
      = \frac{\pi}{\cosh(\pi t)}.
\end{aligned}
$$

**8.3.** **(a) 证明 $\sum_p \frac{1}{p} = +\infty$**：对 $0 \le x \le \frac{1}{2}$，由幂级数展开有
  
$$
\ln\frac{1}{1 - x} = \sum_{k=1}^{\infty} \frac{x^k}{k}
    \le \sum_{k=1}^{\infty} x^k = \frac{x}{1 - x} \le 2x.
$$

  对任意实数 $\sigma > 1$ 及素数 $p \ge 2$，均有 $p^{-\sigma} < \frac{1}{2}$，从而由 Euler 乘积取对数得
  
$$
\ln\zeta(\sigma) = \sum_{p} \ln\frac{1}{1 - p^{-\sigma}}
    \le 2\sum_{p} p^{-\sigma} \le 2\sum_{p} \frac{1}{p}.
$$

  令 $\sigma \to 1^+$，因 $\zeta(\sigma) \ge \frac{1}{\sigma - 1} \to +\infty$，左端 $\ln\zeta(\sigma) \to +\infty$，迫使 $\sum_p \frac{1}{p} = +\infty$。

  **(b) 证明 $\lim_{s\to 1}\bigl(\zeta(s) - \frac{1}{s-1}\bigr) = \gamma$**：由定理 8.13(2)，积分 $I(s) = \int_1^\infty \frac{x-\lfloor x\rfloor}{x^{s+1}}\,\mathrm{d} x$ 在 $\operatorname{Re} s > 0$ 全纯连续，故
  
$$
\lim_{s \to 1}\left(\zeta(s) - \frac{1}{s - 1}\right)
    = 1 - \int_{1}^{\infty} \frac{x - \lfloor x \rfloor}{x^2}\,\mathrm{d} x.
$$

  对任意整数 $N \ge 2$ 计算有限区间积分：
  
$$
\begin{aligned}
\int_{1}^{N} \frac{x - \lfloor x \rfloor}{x^2}\,\mathrm{d} x
    &= \ln N - \sum_{k=1}^{N-1} k \int_{k}^{k+1} \frac{\mathrm{d} x}{x^2}
    = \ln N - \sum_{k=1}^{N-1} k\left(\frac{1}{k} - \frac{1}{k+1}\right) \\
    &= \ln N - \sum_{k=1}^{N-1} \frac{1}{k+1}
    = 1 - \left(\sum_{k=1}^{N} \frac{1}{k} - \ln N\right).
\end{aligned}
$$

  移项得 $1 - \int_1^N \frac{x-\lfloor x\rfloor}{x^2}\,\mathrm{d} x = \sum_{k=1}^N \frac{1}{k} - \ln N \xrightarrow{N\to\infty} \gamma$，证毕。

**8.4.** 设 $\Lambda = \mathbb{Z} \oplus i\mathbb{Z}$，注意到 $i\Lambda = \Lambda$ 且复共轭保持格不变 $\overline{\Lambda} = \Lambda$。
  
1. **证明 $g_3(\Lambda) = 0$ 与 $\wp(iz) = -\wp(z)$**：因 $i\Lambda = \Lambda$，在绝对收敛级数中作双射换元 $\omega = i\omega'$：
    
$$
G_6(\Lambda) = \sum_{\omega \neq 0} \omega^{-6}
      = \sum_{\omega' \neq 0} (i\omega')^{-6}
      = i^{-6} G_6(\Lambda) = -G_6(\Lambda),
$$

    立得 $G_6(\Lambda) = 0$，从而 $g_3(\Lambda) = 140 G_6(\Lambda) = 0$。同理代入定义式：
    
$$
\wp(iz) = \frac{1}{(iz)^2} + \sum_{\omega' \neq 0}\left(\frac{1}{(iz - i\omega')^2} - \frac{1}{(i\omega')^2}\right)
      = -\wp(z).
$$
2. **半周期值 $e_1, e_2, e_3$ 关系**：由 $\wp(iz) = -\wp(z)$ 与 $\Lambda$-周期性立即算出：
    
$$
\begin{aligned}
e_2 &= \wp\!\left(\frac{i}{2}\right) = -\wp\!\left(\frac{1}{2}\right) = -e_1, \\
      e_3 &= \wp\!\left(\frac{1+i}{2}\right)
      = \wp\!\left(i\cdot\frac{1-i}{2}\right)
      = -\wp\!\left(\frac{1-i}{2}\right)
      = -\wp\!\left(\frac{1+i}{2} - i\right) = -e_3,
\end{aligned}
$$

    故 $e_3 = 0$ 且 $e_2 = -e_1$。
3. **证明 $g_2(\Lambda) > 0$**：对任意常数 $c \in \mathbb{C}$，由辐角原理与基本平行四边形对边双周期抵消，$\wp(z) - c$ 在基本域内恰有 $2$ 个零点（计重数，等于极点阶数 $2$）。对三个半周期 $w_1 = \frac{1}{2}, w_2 = \frac{i}{2}, w_3 = \frac{1+i}{2}$，因 $\wp'(w_j) = 0$，$\wp(z) - e_j$ 在 $w_j$ 处已占满 $2$ 重零点，故不会在其他半周期再取到 $e_j$——这表明 $e_1, e_2, e_3$ 两两互异。特别地 $e_1 \neq e_3 = 0$。另一方面，由 $\overline{\Lambda} = \Lambda$ 逐项取共轭得 $\overline{\wp(z)} = \wp(\bar{z})$，故 $e_1 = \wp(\frac{1}{2}) \in \mathbb{R} \setminus \{0\}$。将 $\wp'(w_j) = 0$ 代入微分方程 $(\wp')^2 = 4\wp^3 - g_2\wp$ 知 $e_1, -e_1, 0$ 是三次方程 $4x^3 - g_2 x = 0$ 的三根，比较系数立得 $g_2(\Lambda) = 4 e_1^2 > 0$。

**8.5.** **(a) 单位球面 $S^3$ 不含非常数解析圆盘**：设全纯映射 $g = (g_1, g_2) : \mathbb{D} \to \mathbb{C}^2$ 满足 $|g_1(\zeta)|^2 + |g_2(\zeta)|^2 \equiv 1$。用 Wirtinger 算子（定义 7.2）作用 $\frac{\partial^2}{\partial\zeta\,\partial\bar\zeta}$ 于恒等式两边，利用 $\frac{\partial g_j}{\partial\bar\zeta} = 0$ 与 $\frac{\partial\bar{g}_j}{\partial\zeta} = 0$：
  
$$
\begin{aligned}
0 &= \frac{\partial^2}{\partial\zeta\,\partial\bar\zeta}\bigl(g_1\bar{g}_1 + g_2\bar{g}_2\bigr) \\
    &= \frac{\partial}{\partial\zeta}\bigl(g_1\overline{g_1'} + g_2\overline{g_2'}\bigr)
    = |g_1'(\zeta)|^2 + |g_2'(\zeta)|^2.
\end{aligned}
$$

  故 $g_1'(\zeta) \equiv 0$ 且 $g_2'(\zeta) \equiv 0$ 于 $\mathbb{D}$，即 $g$ 必为常值映射。

  **(b) 证明不存在双全纯映射 $F : \mathbb{D}^2 \xrightarrow{\sim} \mathbb{B}^2$**：反证。设 $F = (F_1, F_2) : \mathbb{D}^2 \xrightarrow{\sim} \mathbb{B}^2$ 为双全纯同构，则 $F$ 为同胚从而必为**真映射**（任意紧集 $K \subset \mathbb{B}^2$ 之原像 $F^{-1}(K)$ 紧致），由此立知若点列 $p_k \in \mathbb{D}^2$ 趋于边界点 $p \in \partial\mathbb{D}^2$，则 $\{F(p_k)\}$ 的全部聚点必落入 $\partial\mathbb{B}^2 = S^3$（否则若有子列收敛至内点 $q \in \mathbb{B}^2$，则该子列落入某紧球 $K \subset \mathbb{B}^2$，从而原像有收敛至 $\mathbb{D}^2$ 内点的子列，与 $p_k \to \partial\mathbb{D}^2$ 矛盾）。

  任固定边界点 $e^{i\theta} \in \partial\mathbb{D}$ 与任意趋近序列 $w_k \in \mathbb{D}$ 满足 $w_k \to e^{i\theta}$。考虑全纯映射列 $g_k(\zeta) \coloneqq F(\zeta, w_k) : \mathbb{D} \to \mathbb{B}^2$。因各分量满足 $|F_j| < 1$ 一致有界，由 Montel 定理（定理 7.16(1)）存在子列 $g_{k_\ell}$ 在 $\mathbb{D}$ 上局部一致收敛于全纯映射 $g : \mathbb{D} \to \overline{\mathbb{B}^2}$。因对每个 $\zeta \in \mathbb{D}$ 有 $(\zeta, w_{k_\ell}) \to (\zeta, e^{i\theta}) \in \partial\mathbb{D}^2$，由真映射性得 $g(\zeta) \in \partial\mathbb{B}^2 = S^3$ 对一切 $\zeta \in \mathbb{D}$ 成立。由 (a)，$g$ 必为常值映射，故 $g'(\zeta) \equiv 0$。

  由 Cauchy 导数积分公式，局部一致收敛蕴含导数收敛，即对任意固定 $\zeta \in \mathbb{D}$ 有
  
$$
\frac{\partial F}{\partial z_1}(\zeta, w_{k_\ell}) = g_{k_\ell}'(\zeta) \xrightarrow{\ell \to \infty} g'(\zeta) = 0.
$$

  因**任意**趋向 $e^{i\theta}$ 的序列 $\{w_k\}$ 都存在子列使 $\frac{\partial F}{\partial z_1}(\zeta, w_{k_\ell}) \to 0$，必有完整极限 $\lim_{w \to e^{i\theta}} \frac{\partial F}{\partial z_1}(\zeta, w) = 0$（对一切 $e^{i\theta} \in \partial\mathbb{D}$）。因此单复变全纯函数 $w \mapsto \frac{\partial F}{\partial z_1}(\zeta, w)$ 的两分量均可连续延拓至闭圆盘 $\overline{\mathbb{D}}$ 且在圆周 $\partial\mathbb{D}$ 恒为零。由最大模原理（定理 7.14(2)），$\frac{\partial F}{\partial z_1}(\zeta, w) \equiv 0$ 于 $\mathbb{D}^2$。由变量对称性同样证得 $\frac{\partial F}{\partial z_2} \equiv 0$，故 $F$ 为常值映射，与双全纯（单射）矛盾。

**8.6.** 下面给出完整可运行的 Python 数值验证脚本：

```python
import math
import numpy as np
from scipy.special import gamma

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

def demo_part_a() -> None:
    print("--- (a) Weierstrass product for sin(pi z) and Gamma ---")
    for z in [0.5, 0.3 + 0.4j]:
        exact = np.sin(np.pi * z)
        for n in [10, 100, 1000]:
            ns = np.arange(1, n + 1, dtype=float)
            prod = np.pi * z * np.prod(1.0 - (z / ns) ** 2)
            print(f"z={z}, N={n:4d}: err={abs(prod - exact):.3e}")
    s = 0.3 + 0.7j
    err_ref = abs(gamma(s) * gamma(1.0 - s) - np.pi / np.sin(np.pi * s))
    print(f"Euler reflection err at {s}: {err_ref:.2e}")

def demo_part_b() -> None:
    print("\n--- (b) xi(s) = xi(1-s) symmetry and Chebyshev psi(x)/x ---")
    zeta = make_zeta_borwein(35)
    def xi(s: complex) -> complex:
        return (np.pi ** (-0.5 * s)) * gamma(0.5 * s) * zeta(s)
    for s in [0.3 + 5.0j, 0.25 + 14.13j]:
        rel = abs(xi(s) - xi(1.0 - s)) / abs(xi(s))
        print(f"s={s}: |xi(s)-xi(1-s)|/|xi(s)| = {rel:.2e}")

    nmax = 1000000
    is_p = np.ones(nmax + 1, dtype=bool)
    is_p[:2] = False
    for p in range(2, int(nmax ** 0.5) + 1):
        if is_p[p]:
            is_p[p * p :: p] = False
    psi = np.zeros(nmax + 1)
    for p in np.nonzero(is_p)[0]:
        pk, lp = int(p), math.log(int(p))
        while pk <= nmax:
            psi[pk] += lp
            pk *= int(p)
    psi = np.cumsum(psi)
    for exp in [2, 3, 4, 5, 6]:
        x = 10 ** exp
        print(f"x=10^{exp}: psi(x)/x = {psi[x] / x:.6f}")

if __name__ == "__main__":
    demo_part_a()
    demo_part_b()
```

  运行结果显示：(a) Weierstrass 有限乘积在 $N$ 每次放大 $10$ 倍时误差约缩小 $10$ 倍（$z=0.5$ 处依次为 $2.41\times 10^{-2},\; 2.49\times 10^{-3},\; 2.50\times 10^{-4}$），验证尾项 $\sum_{n>N} n^{-2} \sim 1/N$ 的 $O(1/N)$ 收敛阶；Euler 余元公式误差为 $6.28\times 10^{-16}$。(b) 完备函数方程 $\xi(s) = \xi(1-s)$ 在 $0.3+5i$ 与 $0.25+14.13i$ 处的相对误差分别为 $2.52\times 10^{-15}$ 与 $1.53\times 10^{-14}$；第二 Chebyshev 函数比值 $\psi(x)/x$ 在 $x=10^2, 10^3, 10^4, 10^5, 10^6$ 依次为 $0.940453,\; 0.996681,\; 1.001340,\; 1.000516,\; 0.999587$，围绕 $1$ 逐渐收敛，数值印证素数定理的等价形式 $\psi(x) \sim x$。

## 第 9 章

**9.1.** 任取 $\xi \in \mathbb{R}^n \setminus \{0\}$，令平移向量 $h \coloneqq \frac{\xi}{2|\xi|^2}$。此时 $2\pi h\cdot\xi = \pi$，从而 $e^{-2\pi i h\cdot\xi} = -1$。利用 Lebesgue 测度的平移不变性作变量替换 $x \mapsto x - h$：
  
$$
\begin{aligned}
\widehat{f}(\xi)
    &= \int_{\mathbb{R}^n} f(x - h)\,e^{-2\pi i (x-h)\cdot\xi}\,\mathrm{d} x \\
    &= -\int_{\mathbb{R}^n} f(x - h)\,e^{-2\pi i x\cdot\xi}\,\mathrm{d} x.
\end{aligned}
$$

  将此式与 $\widehat{f}(\xi)$ 原定义相加除以 $2$，得
  
$$
\widehat{f}(\xi) = \frac{1}{2}\int_{\mathbb{R}^n} \bigl(f(x) - f(x - h)\bigr) e^{-2\pi i x\cdot\xi}\,\mathrm{d} x,
$$

  取模即得 $|\widehat{f}(\xi)| \le \frac{1}{2}\|f - \tau_h f\|_{L^1(\mathbb{R}^n)}$。当 $|\xi| \to \infty$ 时，$|h| = \frac{1}{2|\xi|} \to 0$。对任意 $\varepsilon > 0$，由 $C_c(\mathbb{R}^n)$ 在 $L^1(\mathbb{R}^n)$ 中稠密，取 $g \in C_c(\mathbb{R}^n)$ 使 $\|f - g\|_{L^1} < \varepsilon/2$。因 $g$ 一致连续且紧支，当 $|h|$ 充分小时有 $\|g - \tau_h g\|_{L^1} < \varepsilon$，从而
  
$$
\|f - \tau_h f\|_{L^1} \le 2\|f - g\|_{L^1} + \|g - \tau_h g\|_{L^1} < 2\varepsilon,
$$

  即 $|\widehat{f}(\xi)| < \varepsilon$，证得 $\lim_{|\xi|\to\infty} \widehat{f}(\xi) = 0$。

**9.2.** 对 $a > 0$，将积分在原点拆分为左右两支直接计算：
  
$$
\begin{aligned}
\widehat{f_a}(\xi)
    &= \int_0^\infty e^{-(a + 2\pi i\xi)x}\,\mathrm{d} x + \int_{-\infty}^0 e^{(a - 2\pi i\xi)x}\,\mathrm{d} x \\
    &= \frac{1}{a + 2\pi i\xi} + \frac{1}{a - 2\pi i\xi} = \frac{2a}{a^2 + 4\pi^2\xi^2}.
\end{aligned}
$$

  取 $a = 2\pi y$（$y > 0$），立见
  
$$
\widehat{f_{2\pi y}}(\xi) = \frac{4\pi y}{4\pi^2 y^2 + 4\pi^2\xi^2} = \frac{1}{\pi}\frac{y}{y^2 + \xi^2} = P_y(\xi).
$$

  由于 $f_{2\pi y}, P_y \in L^1(\mathbb{R}) \cap C(\mathbb{R})$ 且 $P_y$ 为偶函数，直接应用 Fourier 逆转定理（定理 9.10 之后的 $L^1$ 推论）：
  
$$
\widehat{P_y}(\xi) = \int_\mathbb{R} \widehat{f_{2\pi y}}(x)\,e^{2\pi i (-\xi)x}\,\mathrm{d} x = f_{2\pi y}(-\xi) = e^{-2\pi y|\xi|}.
$$

  进而对任意 $s, t > 0$，由卷积定理（命题 9.8(2)）：
  
$$
\widehat{P_s * P_t}(\xi) = \widehat{P_s}(\xi)\widehat{P_t}(\xi) = e^{-2\pi(s+t)|\xi|} = \widehat{P_{s+t}}(\xi).
$$

  因两端皆为连续 $L^1(\mathbb{R})$ 函数且 Fourier 变换可积，由逆转唯一性立得半群律 $P_s * P_t = P_{s+t}$。

**9.3.** **(a)** 令 $f(x) = e^{-\pi t x^2} = g(\sqrt{t}\,x) \in \mathcal{S}(\mathbb{R})$（其中 $g(x) = e^{-\pi x^2}$）。由引理 9.9 与伸缩律（命题 9.8(1)），$\widehat{f}(\xi) = t^{-1/2} e^{-\pi\xi^2/t}$。将其代入 $x = 0$ 处的 Poisson 求和公式（定理 9.12），立即得到
  
$$
\sum_{k\in\mathbb{Z}} e^{-\pi t k^2} = t^{-1/2}\sum_{m\in\mathbb{Z}} e^{-\pi m^2 / t}.
$$

  **(b)** 取连续函数 $g(x) = e^{-2\pi a|x|}$（$a > 0$）。由习题 9.2，$\widehat{g}(\xi) = \frac{a}{\pi(\xi^2 + a^2)}$。显然 $|g(x)| + |\widehat{g}(x)| \le C(1+|x|)^{-2}$，满足定理 9.12 末尾指出的多项式衰减条件，故 Poisson 求和成立：
  
$$
\sum_{k\in\mathbb{Z}} e^{-2\pi a|k|} = \sum_{m\in\mathbb{Z}} \frac{a}{\pi(m^2 + a^2)}.
$$

  左端按等比级数显式求和：
  
$$
1 + 2\sum_{k=1}^{\infty} e^{-2\pi a k} = 1 + \frac{2 e^{-2\pi a}}{1 - e^{-2\pi a}} = \frac{e^{\pi a} + e^{-\pi a}}{e^{\pi a} - e^{-\pi a}} = \coth(\pi a).
$$

  两端同乘 $\frac{\pi}{a}$ 即得 $\sum_{m\in\mathbb{Z}} \frac{1}{m^2 + a^2} = \frac{\pi}{a}\coth(\pi a)$。

**9.4.** 先证 $\psi \in \mathcal{S}(\mathbb{R})$。因 $g(x) = \varphi(x) - \varphi(0)\chi(x) \in \mathcal{S}(\mathbb{R})$ 满足 $g(0) = 0$，微积分基本定理给出
  
$$
g(x) = \int_0^1 \frac{\mathrm{d}}{\mathrm{d} t}\bigl[g(tx)\bigr]\,\mathrm{d} t = x\int_0^1 g'(tx)\,\mathrm{d} t = x\psi(x).
$$

  在 $|x| < 2$ 上，对紧区间 $[0, 1]$ 积分号下逐阶求导知 $\psi \in C^\infty((-2, 2))$，且 $\psi^{(k)}(x) = \int_0^1 t^k g^{(k+1)}(tx)\,\mathrm{d} t$；在 $|x| \ge 1$ 上，直接写作 $\psi(x) = g(x)/x$，由 $g \in \mathcal{S}(\mathbb{R})$ 及 $(1/x)^{(k)}$ 在 $|x|\ge 1$ 上有界，Leibniz 法则立证 $\sup_{|x|\ge 1} |x^\alpha \psi^{(\beta)}(x)| < \infty$（$\forall \alpha, \beta \in \mathbb{N}_0$）。因此 $\psi \in \mathcal{S}(\mathbb{R})$。

  **基步（$m = 1$）**：若 $xu = 0$，则 $\langle u, x\psi\rangle = 0$，故对任意 $\varphi \in \mathcal{S}(\mathbb{R})$ 有
  
$$
\langle u, \varphi\rangle = \varphi(0)\langle u, \chi\rangle + \langle u, x\psi\rangle = c\,\varphi(0) = \langle c\,\delta, \varphi\rangle,
$$

  其中 $c \coloneqq \langle u, \chi\rangle$，即 $u = c\,\delta$。

  **归纳步（$m \ge 2$）**：先算 $x\delta^{(k)}$（$k \ge 1$）：对任意 $\varphi \in \mathcal{S}(\mathbb{R})$，
  
$$
\begin{aligned}
\langle x\delta^{(k)}, \varphi\rangle
    &= (-1)^k \left.\frac{\mathrm{d}^k}{\mathrm{d} x^k}\bigl(x\varphi(x)\bigr)\right|_{x=0} \\
    &= (-1)^k k\,\varphi^{(k-1)}(0) = -k\,\langle \delta^{(k-1)}, \varphi\rangle,
\end{aligned}
$$

  即 $x\delta^{(k)} = -k\delta^{(k-1)}$。设结论对 $m - 1$ 成立，现 $x^m u = x^{m-1}(xu) = 0$，由归纳假设存在 $a_0, \dots, a_{m-2} \in \mathbb{C}$ 使 $xu = \sum_{j=0}^{m-2} a_j \delta^{(j)}$。置 $v \coloneqq u + \sum_{j=0}^{m-2} \frac{a_j}{j+1}\delta^{(j+1)}$，则
  
$$
xv = xu - \sum_{j=0}^{m-2} a_j \delta^{(j)} = 0.
$$

  由 $m = 1$ 情形得 $v = c_0\delta$，于是 $u = c_0\delta - \sum_{j=0}^{m-2} \frac{a_j}{j+1}\delta^{(j+1)} = \sum_{j=0}^{m-1} c_j\delta^{(j)}$。反之对任意 $0 \le j \le m - 1$，因 $(x^m\varphi)^{(j)}(0) = 0$，显然 $x^m \delta^{(j)} = 0$。

**9.5.** 因 $\widehat{f} \in L^2(\mathbb{R})$ 且支集含于 $[-B, B]$，由 Cauchy–Schwarz 知 $\widehat{f} \in L^1([-B, B])$。在 Hilbert 空间 $L^2([-B, B], \mathrm{d}\xi)$ 上，函数族
  
$$
e_k(\xi) \coloneqq \frac{1}{\sqrt{2B}}\,e^{-2\pi i \frac{k}{2B}\xi} \qquad (k \in \mathbb{Z})
$$

  构成完备标准正交基（定理 9.4 经伸缩变换至 $[-B, B]$）。因 $f \in L^2(\mathbb{R}) \cap C(\mathbb{R})$ 且 $\widehat{f} \in L^1([-B, B])$，由 Plancherel 逆转知 $f(x)$ 与连续函数 $\int_{-B}^{B} \widehat{f}(\xi)e^{2\pi i x\xi}\,\mathrm{d}\xi$ 几乎处处相等，从而处处相等；于是第 $k$ 个展开系数为
  
$$
c_k = \int_{-B}^{B} \widehat{f}(\xi)\,\overline{e_k(\xi)}\,\mathrm{d}\xi = \frac{1}{\sqrt{2B}}\int_{-B}^{B} \widehat{f}(\xi)\,e^{2\pi i \frac{k}{2B}\xi}\,\mathrm{d}\xi = \frac{1}{\sqrt{2B}}\,f\!\left(\frac{k}{2B}\right).
$$

  于是部分和 $g_N(\xi) \coloneqq \sum_{|k|\le N} c_k e_k(\xi)\mathbf{1}_{[-B, B]}(\xi)$ 在 $L^2(\mathbb{R})$ 中强收敛于 $\widehat{f}$。计算每个基函数的逆 Fourier 变换：
  
$$
\begin{aligned}
\phi_k(x) &\coloneqq \frac{1}{2B}\int_{-B}^{B} e^{2\pi i(x - \frac{k}{2B})\xi}\,\mathrm{d}\xi \\
    &= \frac{e^{i\pi(2Bx-k)} - e^{-i\pi(2Bx-k)}}{2\pi i(2Bx - k)} = \frac{\sin\bigl(\pi(2Bx - k)\bigr)}{\pi(2Bx - k)}.
\end{aligned}
$$

  记重构部分和 $S_N(x) \coloneqq (\mathcal{F}^{-1} g_N)(x) = \sum_{|k|\le N} f(\frac{k}{2B})\phi_k(x)$。
  
1. **$L^2(\mathbb{R})$ 收敛**：由 Plancherel 酉等距（定理 9.11），$\|f - S_N\|_{L^2(\mathbb{R})} = \|\widehat{f} - g_N\|_{L^2([-B, B])} \to 0$。
2. **$\mathbb{R}$ 上一致收敛**：由逆转公式与 Cauchy–Schwarz，对一切 $x \in \mathbb{R}$ 均有
    
$$
\begin{aligned}
|f(x) - S_N(x)| &= \left|\int_{-B}^{B} \bigl(\widehat{f}(\xi) - g_N(\xi)\bigr) e^{2\pi i x\xi}\,\mathrm{d}\xi\right| \\
      &\le \sqrt{2B}\,\|\widehat{f} - g_N\|_{L^2([-B, B])} \xrightarrow{N\to\infty} 0,
\end{aligned}
$$

    右端与 $x$ 无关，故级数在 $\mathbb{R}$ 上一致收敛于 $f(x)$。

**9.6.** 完整可运行的 Python 数值验证脚本如下：

```python
import numpy as np

def demo_poisson_speedup() -> None:
    # 验证 sum exp(-pi t k**2) = t**(-1/2) sum exp(-pi m**2 / t)
    ks_full = np.arange(-100, 101)
    ks_3 = np.arange(-3, 4)
    for t in [0.01, 0.1, 1.0, 10.0]:
        lhs = np.sum(np.exp(-np.pi * t * ks_full ** 2))
        rhs = np.sum(np.exp(-np.pi * ks_full ** 2 / t)) / np.sqrt(t)
        lhs3 = np.sum(np.exp(-np.pi * t * ks_3 ** 2))
        rhs3 = np.sum(np.exp(-np.pi * ks_3 ** 2 / t)) / np.sqrt(t)
        print(f"t={t:5.2f}: diff={abs(lhs-rhs):.1e}, "
              f"err_x(|k|<=3)={abs(lhs3-rhs):.2e}, "
              f"err_xi(|m|<=3)={abs(rhs3-rhs):.2e}")

def demo_sampling_aliasing() -> None:
    # 带宽 B = 2.0 (sinc(2x)**2 频谱支集 [-2, 2])
    def f_band(x: np.ndarray) -> np.ndarray:
        return np.sinc(2.0 * x) ** 2 + 0.5 * np.sinc(3.0 * (x - 0.3))
    x_eval = np.linspace(-2.0, 2.0, 401)
    y_true = f_band(x_eval)
    ks = np.arange(-200, 201)
    for fs, tag in [(4.0, "Nyquist=4.0"), (5.0, "Over=5.0"),
                    (2.5, "Aliased=2.5")]:
        tk = ks / fs
        s = f_band(tk)
        ker = np.sinc(fs * (x_eval[None, :] - tk[:, None]))
        y_rec = np.sum(s[:, None] * ker, axis=0)
        err = np.max(np.abs(y_rec - y_true))
        print(f"{tag:12s}: max recon err = {err:.3e}")

if __name__ == "__main__":
    demo_poisson_speedup()
    demo_sampling_aliasing()
```

  运行结果验证：(a) 在 $t \in \{0.01, 0.1, 1.0, 10.0\}$ 上左右全和误差均为 $0.0 \times 10^0$（机器精度一致）；当 $t = 0.01$ 时空间域仅取 $|k|\le 3$ 的误差高达 $3.79$，而切换至对偶频域仅取 $|m|\le 3$ 误差降至 $0.00$（$t=10.0$ 时两者角色互换），直观体现了 Poisson 求和（及 Ewald 求和）的指数加速效果；(b) 在 Nyquist 采样率 $f_s = 4.0$ 与过采样 $f_s = 5.0$ 下，有限截断重构最大误差分别仅 $6.32 \times 10^{-7}$ 与 $7.97 \times 10^{-7}$，而欠采样 $f_s = 2.5 < 2B$ 时误差骤增至 $1.89 \times 10^{-1}$，出现不可逆的频谱混叠失真。

## 第 10 章

**10.1.** 因 $f \in L^1(\mathbb{R}^n)$ 且 $\|f\|_{L^1} > 0$，由单调收敛定理 $\lim_{R\to\infty} \int_{B_R(0)} |f(y)|\,\mathrm{d} y = \|f\|_{L^1} > 0$，故存在 $R > 0$ 使 $I_0 \coloneqq \int_{B_R(0)} |f(y)|\,\mathrm{d} y \ge \frac{1}{2}\|f\|_{L^1} > 0$。

  对任意满足 $|x| \ge R$ 的点 $x \in \mathbb{R}^n$，考察球 $B_{2|x|}(x)$：对一切 $y \in B_R(0)$，三角不等式给出 $|y - x| \le |y| + |x| < R + |x| \le 2|x|$，即 $B_R(0) \subseteq B_{2|x|}(x)$。记单位球体积 $\omega_n = |B_1(0)|$ 与单位球面面积 $|S^{n-1}| = n\omega_n$，于是
  
$$
Mf(x) \ge \frac{1}{|B_{2|x|}(x)|}\int_{B_{2|x|}(x)} |f(y)|\,\mathrm{d} y \ge \frac{I_0}{\omega_n (2|x|)^n} = \frac{c}{|x|^n},
$$

  其中 $c \coloneqq \frac{I_0}{2^n \omega_n} > 0$。在区域 $|x| \ge R$ 上改用极坐标积分：
  
$$
\int_{\mathbb{R}^n} Mf(x)\,\mathrm{d} x \ge c\,|S^{n-1}|\int_R^\infty r^{-n}\cdot r^{n-1}\,\mathrm{d} r = c\,|S^{n-1}|\int_R^\infty \frac{\mathrm{d} r}{r} = +\infty,
$$

  故 $Mf \notin L^1(\mathbb{R}^n)$，证毕。

**10.2.** 对任意 $x \notin \{a, b\}$ 计算 $H(\mathbf{1}_{[a, b]})(x) = \frac{1}{\pi}\operatorname{p.v.}\int_a^b \frac{\mathrm{d} y}{x-y}$：
  
- 若 $x < a$ 或 $x > b$，被积函数在 $[a, b]$ 上无奇点，直接积分得
    
$$
H(\mathbf{1}_{[a, b]})(x) = \frac{1}{\pi}\bigl[-\ln|x - y|\bigr]_a^b = \frac{1}{\pi}\ln\left|\frac{x - a}{x - b}\right|.
$$
- 若 $a < x < b$，对充分小的 $\varepsilon > 0$ 挖去 $(x - \varepsilon, x + \varepsilon)$：
    
$$
\begin{aligned}
\int_a^{x-\varepsilon}\frac{\mathrm{d} y}{x-y} + \int_{x+\varepsilon}^b \frac{\mathrm{d} y}{x-y}
      &= \bigl(\ln(x-a) - \ln\varepsilon\bigr) + \bigl(\ln\varepsilon - \ln(b-x)\bigr) \\
      &= \ln\frac{x - a}{b - x}.
\end{aligned}
$$

  合并两种情形，对一切 $x \neq a, b$ 皆有 $H(\mathbf{1}_{[a, b]})(x) = \frac{1}{\pi}\ln\left|\frac{x-a}{x-b}\right|$。当 $x \to a$ 或 $x \to b$ 时该函数呈对数发散至 $\pm\infty$，故不在 $L^\infty(\mathbb{R})$ 中；当 $|x| \to \infty$ 时有渐近 $H(\mathbf{1}_{[a, b]})(x) = \frac{b-a}{\pi x} + O(x^{-2})$，因 $|x|^{-1}$ 在无穷远不可积，故亦不在 $L^1(\mathbb{R})$ 中。然而 $\mathbf{1}_{[a, b]} \in L^\infty(\mathbb{R})$，且 Hilbert 变换 $H$ 是 Calderón–Zygmund 奇异积分算子，由命题 10.15（或由习题 10.3(a) 中 $\ln|x| \in \mathrm{BMO}(\mathbb{R})$ 的平移线性组合）即得 $H(\mathbf{1}_{[a, b]}) \in \mathrm{BMO}(\mathbb{R})$。

**10.3.** **(a) 证明 $\ln|x| \in \mathrm{BMO}(\mathbb{R}^n)$。**采用等价的球平均定义：只需证明存在常数 $C_n$ 使对任意球 $B = B_r(x_0)$ 均存在常数 $c_B$ 满足 $\frac{1}{|B|}\int_B |\ln|x| - c_B|\,\mathrm{d} x \le C_n$（三角不等式随即保证均值偏离 $\le 2C_n$）。分两类讨论：
  
1. **靠近原点（$|x_0| \le 2r$）**：此时 $B \subseteq B_{3r}(0)$。取 $c_B \coloneqq \ln(3r)$ 并作缩放换元 $x = 3r\,y$：
    
$$
\begin{aligned}
\frac{1}{|B|}\int_B |\ln|x| - \ln(3r)|\,\mathrm{d} x
      &\le \frac{3^n}{|B_{3r}(0)|}\int_{B_{3r}(0)} \ln\frac{3r}{|x|}\,\mathrm{d} x \\
      &= \frac{3^n}{\omega_n}\int_{B_1(0)} \ln\frac{1}{|y|}\,\mathrm{d} y = \frac{3^n}{n}.
\end{aligned}
$$
2. **远离原点（$|x_0| > 2r$）**：对一切 $x \in B_r(x_0)$，三角不等式保证 $\frac{1}{2}|x_0| \le |x| \le \frac{3}{2}|x_0|$。取 $c_B \coloneqq \ln|x_0|$，则逐点有 $|\ln|x| - \ln|x_0|| = \bigl|\ln\frac{|x|}{|x_0|}\bigr| \le \ln 2$，平均亦 $\le \ln 2$。

  综合两类即知 $\ln|x|$ 的球平均 $\mathrm{BMO}$ 范数不超过 $2\max(3^n/n, \ln 2) < \infty$，从而 $\ln|x| \in \mathrm{BMO}(\mathbb{R}^n)$。

  **(b) 证明 $g(x) = \operatorname{sgn}(x)\ln|x| \notin \mathrm{BMO}(\mathbb{R})$。**考察对称区间 $I_\varepsilon \coloneqq [-\varepsilon, \varepsilon]$（$0 < \varepsilon < 1$）。由于 $g$ 是奇函数，其在 $I_\varepsilon$ 上的均值为 $g_{I_\varepsilon} = 0$。直接计算平均振荡：
  
$$
\frac{1}{|I_\varepsilon|}\int_{-\varepsilon}^{\varepsilon} |g(x) - g_{I_\varepsilon}|\,\mathrm{d} x
    = \frac{1}{\varepsilon}\int_0^\varepsilon (-\ln x)\,\mathrm{d} x
    = 1 + \ln\frac{1}{\varepsilon} \xrightarrow{\varepsilon \to 0^+} +\infty,
$$

  故 $g \notin \mathrm{BMO}(\mathbb{R})$。

**10.4.** **(a)** 设 $u \in C_c^\infty(\mathbb{R}^n) \subset \mathcal{S}(\mathbb{R}^n)$。由例 10.8，二阶偏导数与 Laplacian 满足算子恒等式 $\partial_j \partial_k u = -R_j R_k(\Delta u)$。因为每个 Riesz 变换 $R_j$ 都是定理 10.6 所涵盖的 Calderón–Zygmund 奇异积分算子，对任意 $1 < p < \infty$ 均存在 $M_{n,p} > 0$ 使 $\|R_j f\|_{L^p} \le M_{n,p}\|f\|_{L^p}$。复合两次得 $\|\partial_j\partial_k u\|_{L^p} \le M_{n,p}^2 \|\Delta u\|_{L^p}$，对 $1 \le j, k \le n$ 求和即得所求估计（$C_{n,p} = n^2 M_{n,p}^2$）。

  **(b)** 当 $p = 2$ 时，由 Plancherel 定理（定理 9.11）与微分–乘法对偶 $\widehat{\partial_j\partial_k u}(\xi) = -4\pi^2\xi_j\xi_k\widehat{u}(\xi)$、$\widehat{\Delta u}(\xi) = -4\pi^2|\xi|^2\widehat{u}(\xi)$：
  
$$
\begin{aligned}
\sum_{j,k=1}^{n} \|\partial_j\partial_k u\|_{L^2}^2
    &= \sum_{j,k=1}^{n} \int_{\mathbb{R}^n} 16\pi^4 \xi_j^2 \xi_k^2 |\widehat{u}(\xi)|^2\,\mathrm{d}\xi \\
    &= \int_{\mathbb{R}^n} 16\pi^4 \left(\sum_{j=1}^n \xi_j^2\right)^2 |\widehat{u}(\xi)|^2\,\mathrm{d}\xi = \|\Delta u\|_{L^2}^2.
\end{aligned}
$$

**10.5.** 对任意截断半径 $M > 1$ 与 $R \ge 1$，记 $\lambda \coloneqq R^{3/2} \ge 1$、$\phi(u) \coloneqq \frac{u^3}{3} - u$，则 $\phi'(u) = u^2 - 1$、$\phi''(u) = 2u$。将积分区间 $[-M, M]$ 拆为四段分别估计：
  
1. **中段 $[-1/2, 0]$ 与 $[0, 1/2]$**：在两段上均有 $|\phi'(u)| = 1 - u^2 \ge \frac{3}{4}$，且 $\phi'$ 在 $[-1/2, 0]$ 上单调减、在 $[0, 1/2]$ 上单调增。将相位缩放为 $\frac{4}{3}\phi$（等效参数 $\frac{3}{4}\lambda$）调用引理 10.18（$k = 1,\, c_1 = 3$）：
    
$$
\left|\int_{-1/2}^{1/2} e^{i\lambda\phi(u)}\,\mathrm{d} u\right| \le 2\cdot\frac{3}{(3/4)\lambda} = \frac{8}{\lambda} = 8 R^{-3/2}.
$$
2. **左右尾段 $[1/2, M]$ 与 $[-M, -1/2]$**：在两段上均有 $|\phi''(u)| = 2|u| \ge 1$。直接施用引理 10.18（$k = 2,\, c_2 = 8$）得到与 $M$ 无关的一致界：
    
$$
\left|\int_{1/2}^{M} e^{i\lambda\phi(u)}\,\mathrm{d} u\right| \le 8\lambda^{-1/2}, \qquad
      \left|\int_{-M}^{-1/2} e^{i\lambda\phi(u)}\,\mathrm{d} u\right| \le 8\lambda^{-1/2}.
$$

    （同时对任意 $M_2 > M_1 > 2$，因 $[M_1, M_2]$ 上 $\phi'(u) \ge M_1^2 - 1$ 单调增，$k = 1$ 给出 $|\int_{M_1}^{M_2} e^{i\lambda\phi}\,\mathrm{d} u| \le \frac{3}{\lambda(M_1^2-1)} \to 0$，从而保证反常积分在 $M \to \infty$ 时收敛。）

  合并四段并乘 $\frac{R^{1/2}}{2\pi}$，注意到 $R \ge 1 \implies R^{-3/2} \le R^{-3/4}$：
  
$$
|\operatorname{Ai}(-R)| \le \frac{R^{1/2}}{2\pi}\bigl(8 R^{-3/2} + 16 R^{-3/4}\bigr) \le \frac{12}{\pi}\,R^{-1/4}.
$$

**10.6.** 完整可运行的 Python 数值实验脚本如下：

```python
import numpy as np
from scipy.special import airy

def demo_riesz_2d() -> None:
    N, L = 256, 8.0
    dx = 2.0 * L / N
    x = -L + np.arange(N) * dx
    X, Y = np.meshgrid(x, x, indexing="ij")
    u = (X * Y + 0.5 * X ** 2) * np.exp(-0.5 * (X ** 2 + Y ** 2))
    k = np.fft.fftfreq(N, d=dx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    K2 = KX ** 2 + KY ** 2
    Kabs = np.sqrt(K2)
    U_hat = np.fft.fft2(u)
    lap_hat = -4.0 * (np.pi ** 2) * K2 * U_hat
    uxx = np.real(np.fft.ifft2(-4.0 * np.pi ** 2 * KX ** 2 * U_hat))
    uyy = np.real(np.fft.ifft2(-4.0 * np.pi ** 2 * KY ** 2 * U_hat))
    uxy = np.real(np.fft.ifft2(-4.0 * np.pi ** 2 * KX * KY * U_hat))
    lap = np.real(np.fft.ifft2(lap_hat))
    # 构造二维 Riesz 乘子 -i k / |k|
    m1 = np.divide(-1j * KX, Kabs, out=np.zeros_like(KX, complex),
                   where=Kabs > 0)
    m2 = np.divide(-1j * KY, Kabs, out=np.zeros_like(KY, complex),
                   where=Kabs > 0)
    r_uxy = np.real(np.fft.ifft2(-m1 * m2 * lap_hat))
    hess2 = np.sum(uxx ** 2 + 2.0 * uxy ** 2 + uyy ** 2) * dx * dx
    lap2 = np.sum(lap ** 2) * dx * dx
    err_r = np.max(np.abs(uxy - r_uxy))
    rel_l2 = abs(hess2 - lap2) / lap2
    print(f"max |u_xy + R1 R2 Delta u| = {err_r:.2e}")
    print(f"||D2 u||2^2={hess2:.8f}, rel diff={rel_l2:.2e}")

def demo_airy_decay() -> None:
    # 数值积分 vs scipy.special.airy vs 稳相渐近公式
    for R in [4.0, 16.0, 25.0, 49.0]:
        ai_ref = airy(-R)[0]
        asym = (R ** -0.25 / np.sqrt(np.pi)) * np.sin(
            (2.0 / 3.0) * (R ** 1.5) + np.pi / 4.0
        )
        T = 4.0 * np.sqrt(R) + 12.0
        ts = np.linspace(0.0, T, 40000)
        win = 0.5 * (1.0 - np.tanh((ts - 0.85 * T) / (0.04 * T)))
        ai_num = np.trapezoid(np.cos(ts ** 3 / 3.0 - R * ts) * win, ts)
        ai_num /= np.pi
        print(f"R={R:4.1f}: ref={ai_ref:+.6f}, num={ai_num:+.6f}, "
              f"asym={asym:+.6f}")
    # 检验最大包络 max R**(1/4) |Ai(-R)| 收敛于 1/sqrt(pi)
    for a, b in [(2, 10), (10, 25), (25, 50), (50, 100)]:
        Rs = np.linspace(a, b, 2000)
        env = np.max((Rs ** 0.25) * np.abs(airy(-Rs)[0]))
        print(f"Window [{a:2d},{b:3d}]: max env={env:.5f} "
              f"(1/sqrt(pi)={1.0/np.sqrt(np.pi):.5f})")

if __name__ == "__main__":
    demo_riesz_2d()
    demo_airy_decay()
```

  运行结果验证：(a) 二维 Riesz 变换恒等式 $|\partial_x\partial_y u + R_1 R_2\Delta u|_\infty = 2.22 \times 10^{-16}$，且 Hessian $L^2$ 等距相对误差仅 $1.33 \times 10^{-16}$（均为 $13.35176878$），均达到双精度浮点精度；(b) 截断振荡积分在 $R = 4, 16, 25, 49$ 处均与 `scipy.special.airy` 吻合至小数点后 $6$ 位，最大绝对误差约为 $4.0 \times 10^{-7}$、相对误差在 $6 \times 10^{-6}$ 以内，对应 $5$ 位有效数字精度；各区间 $[2,10], [10,25], [25,50], [50,100]$ 内的最大标度包络依次为 $0.56413,\, 0.56418,\, 0.56419,\, 0.56419$，逼近稳相理论极限 $\pi^{-1/2} \approx 0.56419$。

## 第 11 章

**11.1.** **(a) $X^*$ 恒为 Banach 空间。**
  设 $(\varphi_n) \subseteq X^*$ 为 Cauchy 列。对每个固定的 $x \in X$，有 $|\varphi_n(x) - \varphi_m(x)| \le \|\varphi_n - \varphi_m\|_{X^*}\|x\|_X \to 0$，由标量域 $\mathbb{K}$ 完备，逐点极限 $\varphi(x) \coloneqq \lim_{n\to\infty}\varphi_n(x)$ 存在且显然线性。任给 $\varepsilon > 0$，取 $N$ 使当 $n, m \ge N$ 时 $\|\varphi_n - \varphi_m\|_{X^*} \le \varepsilon$，即 $|\varphi_n(x) - \varphi_m(x)| \le \varepsilon\|x\|_X$（$\forall x \in X$）。令 $m \to \infty$ 得 $|\varphi_n(x) - \varphi(x)| \le \varepsilon\|x\|_X$（$\forall n \ge N,\, \forall x \in X$）。于是 $\varphi - \varphi_N \in X^*$（从而 $\varphi = \varphi_N + (\varphi - \varphi_N) \in X^*$）且 $\|\varphi_n - \varphi\|_{X^*} \le \varepsilon$（$\forall n \ge N$），故 $\varphi_n \to \varphi$ 于 $X^*$。

  **(b) $X^*$ 可分 $\implies X$ 可分。**
  因 $X^*$ 可分，其度量闭子集——单位球面 $S_{X^*} = \{\varphi \in X^* \mid \|\varphi\| = 1\}$ 亦必可分：取可数稠密子集 $\{\varphi_n\}_{n=1}^\infty \subseteq S_{X^*}$。由范数定义，对每个 $n$ 选取 $x_n \in X$ 使 $\|x_n\| = 1$ 且 $|\varphi_n(x_n)| \ge 1/2$。令闭子空间 $M \coloneqq \overline{\operatorname{span}}\{x_n \mid n \ge 1\}$，显然 $M$ 可分（所有以有理数或高斯有理数为系数的有限线性组合在 $M$ 中稠密）。断言 $M = X$：反证，若 $M \subsetneq X$，由 Hahn–Banach 推论 11.3(4) 存在 $\psi \in S_{X^*}$ 使 $\psi|_M = 0$。则对一切 $n \ge 1$ 均有
  
$$
\|\psi - \varphi_n\|_{X^*} \ge |(\psi - \varphi_n)(x_n)| = |\varphi_n(x_n)| \ge \frac{1}{2},
$$

  与 $\{\varphi_n\}$ 在 $S_{X^*}$ 中稠密矛盾。故 $X = M$ 可分。

  **逆命题反例**：取 $X = \ell^1(\mathbb{N})$，有限支集有理序列在其中稠密故 $X$ 可分；但其对偶 $(\ell^1)^* \cong \ell^\infty(\mathbb{N})$ 不可分（全部 $\{0, 1\}$-序列构成基数为 $\mathfrak{c}$ 的集合，任意两不同成员间距恒为 $1$）。

**11.2.** 按闭图像定理（定理 11.9），只需验证图像 $\Gamma(T) \subseteq H \times H$ 闭。设序列 $(x_n) \subseteq H$ 满足 $x_n \to x$ 且 $T x_n \to y$（于 $H$ 中）。对任意 $z \in H$，利用内积连续性与 $T$ 的对称性：
  
$$
\begin{aligned}
\langle z, y\rangle
    &= \lim_{n\to\infty} \langle z, T x_n\rangle
     = \lim_{n\to\infty} \langle T z, x_n\rangle \\
    &= \langle T z, x\rangle = \langle z, T x\rangle.
\end{aligned}
$$

  因 $z \in H$ 任意，取 $z = y - Tx$ 立得 $\|y - Tx\|^2 = 0$，即 $y = Tx$。故 $\Gamma(T)$ 闭，由闭图像定理知 $T \in \mathcal{B}(H)$。

**11.3.** **(a) 证 $\operatorname{ext}(B_{c_0}) = \emptyset$。**
  任取 $x = (x_1, x_2, \dots) \in B_{c_0}$，则 $\|x\|_\infty \le 1$ 且 $\lim_{k\to\infty} x_k = 0$。故必存在下标 $N \ge 1$ 使 $|x_N| \le 1/2$。令 $y \coloneqq x + \frac{1}{2} e_N$、$z \coloneqq x - \frac{1}{2} e_N$（其中 $e_N$ 为第 $N$ 标准基向量）。显然 $y, z \in c_0$、$y \neq z$，且第 $N$ 分量满足 $|x_N \pm 1/2| \le |x_N| + 1/2 \le 1$，其余分量同 $x$，故 $y, z \in B_{c_0}$。又 $x = \frac{1}{2}(y + z)$，表明 $x$ 不是极点。因 $x$ 任意，得 $\operatorname{ext}(B_{c_0}) = \emptyset$。

  **(b) $c_0$ 不是任何 Banach 空间的对偶。**
  反证：假设存在 Banach 空间 $Y$ 与线性等距同构 $\Phi : Y^* \xrightarrow{\sim} c_0$。由 Banach–Alaoglu 定理（定理 11.12），$B_{Y^*}$ 在 Hausdorff 局部凸空间 $(Y^*, \sigma(Y^*, Y))$ 中是非空紧致凸集。由 Krein–Milman 定理（定理 11.20），$\operatorname{ext}(B_{Y^*}) \neq \emptyset$。因线性等距双射将 $B_{Y^*}$ 映为 $B_{c_0}$ 并保持凸组合，故 $\Phi(\operatorname{ext}(B_{Y^*})) = \operatorname{ext}(B_{c_0}) \neq \emptyset$，与 (a) 矛盾。

**11.4.** **(a) 弱收敛序列必范数有界。**
  考虑二次对偶中的有界线性泛函族 $\{J x_n\}_{n=1}^\infty \subseteq \mathcal{B}(X^*, \mathbb{K}) = X^{**}$。对任意固定 $\varphi \in X^*$，因 $x_n \rightharpoonup x$ 故数列 $(Jx_n)(\varphi) = \varphi(x_n)$ 收敛于 $\varphi(x)$，特别地有界：$\sup_n |(Jx_n)(\varphi)| < \infty$。由习题 11.1(a) 知 $X^*$ 是 Banach 空间，施以一致有界性原理（定理 11.5）并调用推论 11.3(3) 的等距性，立得
  
$$
\sup_{n \ge 1} \|x_n\|_X = \sup_{n \ge 1} \|J x_n\|_{X^{**}} < \infty.
$$

  **(b) 范数的弱下半连续性。**
  若 $x = 0$ 则结论平凡；若 $x \neq 0$，由推论 11.3(2) 存在 $\varphi \in X^*$ 满足 $\|\varphi\|_{X^*} = 1$ 且 $\varphi(x) = \|x\|_X$。于是
  
$$
\begin{aligned}
\|x\|_X &= \varphi(x) = \lim_{n\to\infty} \varphi(x_n) = \liminf_{n\to\infty} |\varphi(x_n)| \\
            &\le \liminf_{n\to\infty} \|\varphi\|_{X^*}\|x_n\|_X = \liminf_{n\to\infty} \|x_n\|_X.
\end{aligned}
$$

  **严格不等实例**：在 $L^2(0, 1)$ 中取 $e_n(x) = \sqrt{2}\sin(n\pi x)$（或在 $\ell^2(\mathbb{N})$ 中取标准正交基 $e_n$），由第 11.4 节或 Bessel 不等式知 $e_n \rightharpoonup 0$，但 $\|0\| = 0 < 1 = \liminf_{n\to\infty}\|e_n\|$。

**11.5.** 先验证 $p(x) = \limsup_{n\to\infty} \frac{1}{n}\sum_{k=1}^n x_k$ 是实向量空间 $\ell^\infty(\mathbb{N}, \mathbb{R})$ 上的次线性泛函：对任意 $x, y \in \ell^\infty$ 与 $\lambda \ge 0$，由上极限次可加性与正齐次性立得 $p(x + y) \le p(x) + p(y)$ 与 $p(\lambda x) = \lambda p(x)$，且显然满足
  
$$
\inf_k x_k \le \liminf_{n\to\infty} \frac{1}{n}\sum_{k=1}^n x_k = -p(-x) \le p(x) \le \sup_k x_k.
$$

  在常值序列子空间 $M = \mathbb{R} \mathbf{1}$ 上定义 $f_0(c \mathbf{1}) \coloneqq c$，显然 $f_0(c\mathbf{1}) = p(c\mathbf{1})$。由实 Hahn–Banach 定理（定理 11.2(1)），存在线性延拓 $\mathrm{LIM} : \ell^\infty(\mathbb{N}, \mathbb{R}) \to \mathbb{R}$ 使 $\mathrm{LIM}(x) \le p(x)$ 对一切 $x \in \ell^\infty$ 成立。以 $-x$ 代入并取负号，立即得到核心夹逼不等式：
  
$$
-p(-x) \le \mathrm{LIM}(x) \le p(x) \qquad (\forall x \in \ell^\infty(\mathbb{N}, \mathbb{R})).
$$

  逐条验证三条性质：
  
1. **正性与单位范数**：若 $x_k \ge 0$，则 $-p(-x) \ge \inf_k x_k \ge 0$，故 $\mathrm{LIM}(x) \ge 0$。又 $|\mathrm{LIM}(x)| \le \max(|p(x)|, |p(-x)|) \le \|x\|_\infty$ 且 $\mathrm{LIM}(\mathbf{1}) = 1$，故 $\mathrm{LIM}$ 连续且 $\|\mathrm{LIM}\| = 1$。
2. **延拓通常极限**：若 $x_k \to a$，则 Cesàro 平均 $\frac{1}{n}\sum_{k=1}^n x_k \to a$，故 $-p(-x) = p(x) = a$，由夹逼不等式立得 $\mathrm{LIM}(x) = a$。
3. **平移不变性**：对任意 $x \in \ell^\infty$，记 $y \coloneqq Sx - x$，则其前 $n$ 项平均发生伸缩相消：
    
$$
\Bigl|\frac{1}{n}\sum_{k=1}^{n} (x_{k+1} - x_k)\Bigr| = \frac{|x_{n+1} - x_1|}{n} \le \frac{2\|x\|_\infty}{n} \xrightarrow{n\to\infty} 0.
$$

    故 $p(y) = p(-y) = 0$，夹逼不等式给出 $0 \le \mathrm{LIM}(Sx - x) \le 0$，即 $\mathrm{LIM}(Sx) = \mathrm{LIM}(x)$。

**11.6.** 完整可运行的 Python 数值实验代码如下：

```python
import numpy as np
from scipy.optimize import linprog

def dirichlet_l1_norms() -> None:
    print("Dirichlet kernel L1 norms vs (4/pi^2)*ln(N):")
    for N in [4, 8, 16, 32, 64, 128, 256]:
        M = 200 * N
        t = np.linspace(0.0, 0.5, M + 1)
        dt = t[1] - t[0]
        vals = np.empty_like(t)
        vals[0] = 2 * N + 1
        vals[1:] = np.abs(
            np.sin((2 * N + 1) * np.pi * t[1:]) / np.sin(np.pi * t[1:])
        )
        w = np.full_like(t, dt)
        w[0] *= 0.5
        w[-1] *= 0.5
        l1 = 2.0 * float(np.sum(w * vals))
        asymp = (4.0 / (np.pi ** 2)) * np.log(N)
        print(f"  N={N:3d}: ||D_N||1={l1:.5f}, diff={l1 - asymp:.5f}")

def basis_pursuit_sparsity() -> None:
    rng = np.random.default_rng(116)
    m, d = 5, 20
    A = rng.standard_normal((m, d))
    b = rng.standard_normal(m)
    res = linprog(np.ones(2 * d), A_eq=np.hstack([A, -A]),
                  b_eq=b, bounds=(0.0, None))
    x_l1 = res.x[:d] - res.x[d:]
    nnz = int(np.sum(np.abs(x_l1) > 1e-8))
    resid = float(np.linalg.norm(A @ x_l1 - b))
    print(f"L1 min (m={m}, d={d}): nnz={nnz} (<= m={m}), "
          f"||Ax-b||2={resid:.2e}")

if __name__ == "__main__":
    dirichlet_l1_norms()
    basis_pursuit_sparsity()
```

  运行结果表明：$\|D_N\|_{L^1(\mathbb{T})}$ 从 $N=4$ 时的 $1.88008$ 单调发散至 $N=256$ 时的 $3.51852$，且差值 $\|D_N\|_{L^1(\mathbb{T})} - \frac{4}{\pi^2}\ln N$ 稳步收敛至约 $1.270$，精确印证一致有界性原理中 Fourier 泛函族范数按对数发散。而在 $5 \times 20$ 高斯随机欠定系统中，一般线性规划理论保证必存在满足 $\mathrm{nnz} \le m = 5$ 的极点最优解；在连续高斯随机系数的几乎必然唯一情形下，求解器返回的极点最优解恰含 $\mathrm{nnz} = 5$ 个非零坐标，残差 $\|Ax - b\|_2 = 7.39 \times 10^{-16}$。

## 第 12 章

**12.1.** 若范数 $\|\cdot\|$ 由某个内积诱导，则它必对一切 $x, y$ 满足平行四边形法则 (12.1)：$\|x+y\|^2 + \|x-y\|^2 = 2\|x\|^2 + 2\|y\|^2$。
  
1. **空间 $(C([0,1]), \|\cdot\|_\infty)$**：取 $f(t) = t$ 与 $g(t) = 1 - t$，则 $\|f\|_\infty = \|g\|_\infty = 1$，$f + g \equiv 1$ 故 $\|f+g\|_\infty = 1$，而 $f(t) - g(t) = 2t - 1$ 故 $\|f-g\|_\infty = 1$。代入法则得左端 $1^2 + 1^2 = 2 \neq 4 = 2(1^2 + 1^2)$，违背平行四边形法则。
2. **空间 $\ell^p(\mathbb{N})$（$p \neq 2$）**：取前两个标准基向量 $e_1 = (1, 0, \dots)$ 与 $e_2 = (0, 1, 0, \dots)$，有 $\|e_1\|_p = \|e_2\|_p = 1$ 及 $\|e_1 \pm e_2\|_p = 2^{1/p}$（$p = \infty$ 时为 $1$）。左端为 $2 \cdot 2^{2/p} = 2^{1 + 2/p}$（$p = \infty$ 时为 $2$），右端为 $4 = 2^2$；二者相等当且仅当 $1 + 2/p = 2 \iff p = 2$。故 $p \neq 2$ 时范数绝不由内积诱导。

**12.2.** 因 $\|S\| = \|S^*\| = 1$，二者的谱均含于闭单位圆盘 $\overline{\mathbb{D}} = \{\lambda \in \mathbb{C} \mid |\lambda| \le 1\}$。
  
1. **右移位 $S$**：若 $S x = \lambda x$，逐分量比较得 $0 = \lambda x_1$ 与 $x_k = \lambda x_{k+1}$（$k \ge 1$），无论 $\lambda = 0$ 或 $\lambda \neq 0$ 均推出 $x = 0$，故**点谱 $\sigma_p(S) = \emptyset$**。求 $(S - \lambda I)$ 值域的正交补：$\operatorname{ran}(S - \lambda I)^\perp = \ker(S^* - \bar\lambda I)$。方程 $S^* y = \bar\lambda y$ 即 $y_{k+1} = \bar\lambda y_k$，通解为 $y = c(1, \bar\lambda, \bar\lambda^2, \dots)$，其落入 $\ell^2(\mathbb{N})$ 当且仅当 $\sum_{k=0}^\infty |\lambda|^{2k} < \infty \iff |\lambda| < 1$。因此当 $|\lambda| < 1$ 时值域不稠密，得**剩余谱 $\sigma_r(S) = \mathbb{D}$**。因 $\sigma(S)$ 为闭集，必含圆周 $S^1 = \partial\mathbb{D}$；而在 $|\lambda| = 1$ 上既非特征值又值域稠密（$\ker(S^* - \bar\lambda I) = \{0\}$），故**连续谱 $\sigma_c(S) = S^1$**。
2. **左移位 $S^*$**：上述求解已表明**点谱 $\sigma_p(S^*) = \mathbb{D}$**，且 $S^1 \cap \sigma_p(S^*) = \emptyset$。对 $|\lambda| = 1$，$\operatorname{ran}(S^* - \lambda I)^\perp = \ker(S - \bar\lambda I) = \{0\}$，故**剩余谱 $\sigma_r(S^*) = \emptyset$**；又因 $\sigma(S^*)$ 闭且含 $\mathbb{D}$，立得**连续谱 $\sigma_c(S^*) = S^1$**。
3. **指标验证**：$S^k(x_1, x_2, \dots) = (0, \dots, 0, x_1, x_2, \dots)$ 是等距算子，故 $\ker S^k = \{0\}$ 且值域 $\{y \in \ell^2 \mid y_1 = \cdots = y_k = 0\}$ 闭、余维数为 $k$，于是 $\operatorname{ind}(S^k) = 0 - k = -k$（亦与定理 12.6(2) 的 $\operatorname{ind}(S^k) = k\operatorname{ind}(S) = -k$ 一致）。

**12.3.** 若 $K = 0$，取空指标集 $I = \emptyset$，约定空和为零算子，分解式平凡成立。以下设 $K \neq 0$，此时 $\|K^* K\| = \|K\|^2 > 0$，故算子 $A \coloneqq K^* K \in \mathcal{K}(H_1)$ 为**非零**紧自伴算子且满足非负性 $\langle x, Ax\rangle = \|Kx\|^2 \ge 0$。由紧自伴谱定理（定理 12.4），$A$ 的全体非零特征值（按重数计）皆严格为正，记作单调不增的至多可数族 $\{\mu_n\}_{n \in I}$，其中 $I = \{1, \dots, r\}$ 为有限集，或 $I = \mathbb{N}$ 且 $\mu_n \to 0$；同时存在相应标准正交特征向量族 $\{e_n\}_{n \in I} \subseteq H_1$ 使 $H_1 = \ker A \oplus \overline{\operatorname{span}}\{e_n\}_{n \in I}$。注意 $x \in \ker A \iff \|Kx\|^2 = \langle x, K^* K x\rangle = 0 \iff x \in \ker K$。

  对每个 $n \in I$ 令奇异值 $s_n \coloneqq \sqrt{\mu_n} > 0$（当 $I = \mathbb{N}$ 时 $s_n \to 0$）并定义向量 $f_n \coloneqq s_n^{-1} K e_n \in H_2$。检验 $\{f_n\}_{n \in I}$ 标准正交：
  
$$
\begin{aligned}
\langle f_m, f_n\rangle_{H_2}
    &= \frac{1}{s_m s_n}\langle K e_m, K e_n\rangle
     = \frac{1}{s_m s_n}\langle e_m, A e_n\rangle \\
    &= \frac{s_n^2}{s_m s_n}\delta_{mn} = \delta_{mn}.
\end{aligned}
$$

  任取 $x \in H_1$，分解 $x = x_0 + \sum_{n \in I} \langle e_n, x\rangle e_n$（其中 $x_0 \in \ker K$），由 $K$ 连续性即得 $Kx = \sum_{n \in I} \langle e_n, x\rangle K e_n = \sum_{n \in I} s_n \langle e_n, x\rangle f_n$。若 $I = \{1, \dots, r\}$ 有限，则 $K$ 为秩 $r$ 的有限秩算子，展开式为有限和并自动在算子范数意义下等于 $K$。若 $I = \mathbb{N}$ 无限，定义有限秩截断 $K_N x \coloneqq \sum_{n=1}^N s_n \langle e_n, x\rangle f_n$；由 $\{f_n\}$ 标准正交性与 Bessel 不等式，
  
$$
\begin{aligned}
\|(K - K_N)x\|^2
    &= \sum_{n > N} s_n^2 |\langle e_n, x\rangle|^2 \\
    &\le s_{N+1}^2 \sum_{n > N} |\langle e_n, x\rangle|^2 \le s_{N+1}^2 \|x\|^2.
\end{aligned}
$$

  故 $\|K - K_N\|_{\mathcal{B}(H_1, H_2)} \le s_{N+1} \to 0$，即奇异值展开在算子范数意义下收敛。

**12.4.** **(a) 位置算子 $Q$ 的自伴性、纯连续谱与谱测度。**
  因 $C_c^\infty(\mathbb{R}) \subseteq \mathcal{D}(Q)$，$Q$ 稠定，且显然满足 $\langle \phi, Q\psi\rangle = \int_\mathbb{R} x\,\overline{\phi(x)}\psi(x)\,\mathrm{d} x = \langle Q\phi, \psi\rangle$（对称）。任取 $\phi \in \mathcal{D}(Q^*)$ 并记 $\eta \coloneqq Q^* \phi \in L^2(\mathbb{R})$；对一切 $\psi \in C_c^\infty(\mathbb{R})$ 有 $\int_\mathbb{R} \overline{(x\phi(x) - \eta(x))}\psi(x)\,\mathrm{d} x = 0$，故 $x\phi(x) = \eta(x)$ 几乎处处成立，从而 $x\phi \in L^2(\mathbb{R})$，即 $\phi \in \mathcal{D}(Q)$。因此 $Q = Q^*$ 自伴。

  若 $Q\psi = \lambda\psi$，则 $(x - \lambda)\psi(x) = 0$ a.e.，因单点集 $\{\lambda\}$ 零测故 $\psi = 0$ a.e.，从而 $\sigma_p(Q) = \emptyset$。由命题 12.16 知 $\sigma_r(Q) = \emptyset$ 且 $\sigma(Q) \subseteq \mathbb{R}$。对任意 $\lambda \in \mathbb{R}$，构造归一化集中波包 $\psi_n \coloneqq \sqrt{n/2}\,\mathbf{1}_{[\lambda - 1/n, \lambda + 1/n]} \in \mathcal{D}(Q)$，有 $\|\psi_n\|_2 = 1$ 而 $\|(Q - \lambda I)\psi_n\|_2 \le 1/n \to 0$，故 $Q - \lambda I$ 无有界逆，即 $\sigma(Q) = \sigma_c(Q) = \mathbb{R}$。易验其投影值测度即为指示函数乘法 $(E(\Delta)\psi)(x) = \mathbf{1}_\Delta(x)\psi(x)$，对应 Stone 酉群为 $(e^{-itQ}\psi)(x) = e^{-itx}\psi(x)$。

  **(b) 经 Fourier 变换推导动量算子 $P$。**
  由第 9 章 Plancherel 定理，Fourier 变换 $\mathcal{F} : L^2(\mathbb{R}) \to L^2(\mathbb{R})$ 是酉算子。在归一化 $\widehat{\psi}(\xi) = \int_\mathbb{R} \psi(x) e^{-2\pi i x\xi}\,\mathrm{d} x$ 下，对光滑速降函数分部积分得 $\mathcal{F}(-i\psi')(\xi) = 2\pi\xi\,\widehat{\psi}(\xi)$，且由定义 $\psi \in H^1(\mathbb{R}) \iff \xi\widehat{\psi}(\xi) \in L^2(\mathbb{R}) \iff \widehat{\psi} \in \mathcal{D}(Q)$。因此 $P = \mathcal{F}^*(2\pi Q)\mathcal{F}$ 精确酉等价于自伴算子 $2\pi Q$，故 $P$ 自伴且 $\sigma(P) = \sigma_c(P) = \mathbb{R}$。

**12.5.** **(a) 三维 $H^2(\mathbb{R}^3) \hookrightarrow L^\infty(\mathbb{R}^3)$ 的插值型定量界。**
  沿用第 9 章酉归一化 Fourier 变换 $\widehat{\psi}(\xi) = \int_{\mathbb{R}^3} \psi(x) e^{-2\pi i x\cdot\xi}\,\mathrm{d} x$。对任意 $\psi \in H^2(\mathbb{R}^3)$，由 Plancherel 定理（定理 9.11）有 $\|\widehat{\psi}\|_{L^2(\mathbb{R}^3)} = \|\psi\|_{L^2(\mathbb{R}^3)}$ 以及 $\|4\pi^2|\xi|^2\widehat{\psi}\|_{L^2(\mathbb{R}^3)} = \|\Delta\psi\|_{L^2(\mathbb{R}^3)}$。

  任取缩放参数 $R > 0$，先计算权重函数 $(1 + R|\xi|^2)^{-1}$ 的 $L^2(\mathbb{R}^3)$ 范数：作变量替换 $\eta = \sqrt{R}\,\xi$（$\mathrm{d}\xi = R^{-3/2}\,\mathrm{d}\eta$）并转球坐标（再令 $r = \tan\theta$）：
  
$$
\begin{aligned}
\int_{\mathbb{R}^3} \frac{\mathrm{d}\xi}{(1 + R|\xi|^2)^2}
    &= R^{-3/2} \cdot 4\pi \int_0^\infty \frac{r^2\,\mathrm{d} r}{(1 + r^2)^2} \\
    &= 4\pi R^{-3/2} \int_0^{\pi/2} \sin^2\theta\,\mathrm{d}\theta = \pi^2 R^{-3/2},
\end{aligned}
$$

  故 $\|(1 + R|\xi|^2)^{-1}\|_{L^2(\mathbb{R}^3)} = \pi R^{-3/4} < \infty$。对 $\widehat{\psi}$ 乘除权因子并应用 Cauchy–Schwarz 不等式与 $L^2$ 三角不等式，得
  
$$
\begin{aligned}
\|\widehat{\psi}\|_{L^1(\mathbb{R}^3)}
    &= \int_{\mathbb{R}^3} \frac{1}{1 + R|\xi|^2}\,(1 + R|\xi|^2)|\widehat{\psi}(\xi)|\,\mathrm{d}\xi \\
    &\le \pi R^{-3/4}\,\bigl\|(1 + R|\xi|^2)\widehat{\psi}\bigr\|_{L^2(\mathbb{R}^3)} \\
    &\le \pi R^{-3/4}\Bigl(\|\widehat{\psi}\|_{L^2(\mathbb{R}^3)} + R\bigl\||\xi|^2\widehat{\psi}\bigr\|_{L^2(\mathbb{R}^3)}\Bigr) \\
    &= \frac{R^{1/4}}{4\pi}\|\Delta\psi\|_{L^2(\mathbb{R}^3)} + \pi R^{-3/4}\|\psi\|_{L^2(\mathbb{R}^3)}.
\end{aligned}
$$

  特别地，$\widehat{\psi} \in L^1(\mathbb{R}^3)$，故由 Fourier 逆转定理（定理 9.10），$\psi$ 几乎处处等于连续函数 $x \mapsto \int_{\mathbb{R}^3} \widehat{\psi}(\xi) e^{2\pi i x\cdot\xi}\,\mathrm{d}\xi \in C_0(\mathbb{R}^3)$，从而 $\|\psi\|_{L^\infty(\mathbb{R}^3)} \le \|\widehat{\psi}\|_{L^1(\mathbb{R}^3)}$。对任意给定 $\varepsilon > 0$，选取 $R \coloneqq (4\pi\varepsilon)^4 > 0$，即有 $\frac{R^{1/4}}{4\pi} = \varepsilon$ 与 $C_\varepsilon \coloneqq \pi R^{-3/4} = (64\pi^2\varepsilon^3)^{-1}$，证得
  
$$
\|\psi\|_{L^\infty(\mathbb{R}^3)} \le \varepsilon\|\Delta\psi\|_{L^2(\mathbb{R}^3)} + C_\varepsilon\|\psi\|_{L^2(\mathbb{R}^3)}.
$$

  **(b) 无穷小相对界与三维 Schrödinger 算子的自伴下半有界性。**
  由 Plancherel 定理，自由动能算子 $A = -\Delta$（定义域 $\mathcal{D}(A) = H^2(\mathbb{R}^3)$）经酉算子 $\mathcal{F}$ 酉等价于 $L^2(\mathbb{R}^3)$ 上的非负实函数极大乘法算子 $(M_{4\pi^2|\xi|^2}\phi)(\xi) = 4\pi^2|\xi|^2\phi(\xi)$。与习题 12.4(a) 同理，$M_{4\pi^2|\xi|^2}$ 自伴且非负，故 $A = -\Delta$ 在 $H^2(\mathbb{R}^3)$ 上**自伴且下半有界**（$A \ge 0$，即下界 $m = 0$）。

  设实势函数 $V = V_1 + V_2$，其中 $V_1 \in L^2(\mathbb{R}^3)$、$V_2 \in L^\infty(\mathbb{R}^3)$（对实势可取实部保持二者为实值）。对三维氢原子 Coulomb 势 $V(x) = -Z/|x|$，拆分为 $V_1(x) \coloneqq -Z|x|^{-1}\mathbf{1}_{\{|x|\le 1\}}$ 与 $V_2(x) \coloneqq -Z|x|^{-1}\mathbf{1}_{\{|x|>1\}}$，直接计算球坐标积分得 $\|V_1\|_{L^2(\mathbb{R}^3)}^2 = 4\pi Z^2 \int_0^1 r^{-2} r^2\,\mathrm{d} r = 4\pi Z^2 < \infty$ 且 $\|V_2\|_{L^\infty(\mathbb{R}^3)} = |Z| < \infty$，确属 $L^2(\mathbb{R}^3) + L^\infty(\mathbb{R}^3)$。

  对任意 $\psi \in H^2(\mathbb{R}^3)$，由 (a) 知 $\psi \in L^\infty(\mathbb{R}^3)$，因而 $V_1\psi \in L^2(\mathbb{R}^3)$ 且 $V_2\psi \in L^2(\mathbb{R}^3)$，表明 $\mathcal{D}(A) = H^2(\mathbb{R}^3) \subseteq \mathcal{D}(V)$；又 $V$ 为实值函数，乘法算子 $V$ 在 $\mathcal{D}(V)$ 上对称。任给 $\varepsilon > 0$，令 $\tilde{\varepsilon} \coloneqq \varepsilon / (\|V_1\|_{L^2(\mathbb{R}^3)} + 1) > 0$，结合 (a) 估计：
  
$$
\begin{aligned}
\|V\psi\|_{L^2(\mathbb{R}^3)}
    &\le \|V_1\psi\|_{L^2(\mathbb{R}^3)} + \|V_2\psi\|_{L^2(\mathbb{R}^3)} \\
    &\le \|V_1\|_{L^2(\mathbb{R}^3)}\|\psi\|_{L^\infty(\mathbb{R}^3)} + \|V_2\|_{L^\infty(\mathbb{R}^3)}\|\psi\|_{L^2(\mathbb{R}^3)} \\
    &\le \|V_1\|_2\bigl(\tilde{\varepsilon}\|\Delta\psi\|_2 + C_{\tilde{\varepsilon}}\|\psi\|_2\bigr) + \|V_2\|_\infty\|\psi\|_2 \\
    &\le \varepsilon\|A\psi\|_{L^2(\mathbb{R}^3)} + b_\varepsilon\|\psi\|_{L^2(\mathbb{R}^3)},
\end{aligned}
$$

  其中 $b_\varepsilon \coloneqq \|V_1\|_2 C_{\tilde{\varepsilon}} + \|V_2\|_\infty < \infty$。由此证明 $V$ 关于 $A = -\Delta$ 具有无穷小相对界（相对界 $a = 0$）。任取 $\varepsilon \in (0, 1)$（例如 $\varepsilon = 1/2$），应用 Kato–Rellich 微扰定理（定理 12.12），立得 $H = -\Delta + V$ 在 $\mathcal{D}(H) = \mathcal{D}(A) = H^2(\mathbb{R}^3)$ 上**自伴**（且 $C_c^\infty(\mathbb{R}^3)$ 与 $\mathcal{S}(\mathbb{R}^3)$ 仍为 $H$ 的核）；再由 $A \ge 0$ 与定理 12.12 的下界估计，得 $H \ge -\frac{b_\varepsilon}{1 - \varepsilon} I$（例如 $H \ge -2 b_{1/2} I$），故 $H$ **下半有界**（确保三维氢原子基态能量存在有限下界）。

**12.6.** 为避免非正规矩阵的特征值舍入误差影响谱距离，利用三对角 Toeplitz 矩阵的精确谱。设主、上、下对角元分别为 $a,b,c$，以 $\operatorname{diag}(1,r,\ldots,r^{N-1})$ 作相似变换，其中 $r=\sqrt{bc}/b$，上下对角元便同为 $\sqrt{bc}$。代入正弦向量得特征值 $a+2\sqrt{bc}\cos(k\pi/(N+1))$，$1\le k\le N$。

```python
import numpy as np
from scipy.linalg import svdvals

def green_compact_spectrum() -> None:
    M = 200
    h = 1.0 / M
    x = (np.arange(M) + 0.5) * h
    K = np.minimum(x[:, None], x[None, :]) - np.outer(x, x)
    evals = np.linalg.eigvalsh(h * K)[::-1]
    print("Green operator K(x,y)=min(x,y)-xy top 5 eigenvalues:")
    for k in range(1, 6):
        exact = 1.0 / ((k * np.pi) ** 2)
        rel = abs(evals[k - 1] - exact) / exact
        print(f"  k={k}: num={evals[k-1]:.6f}, "
              f"exact={exact:.6f}, rel={rel:.2e}")

def conv_diff_pseudospectrum() -> None:
    N = 40
    h = 1.0 / (N + 1)
    nu = 0.01
    # 非正规一维对流扩散阵 A = -nu * u'' + u' (中心差分)
    A = np.zeros((N, N))
    for i in range(N):
        A[i, i] = 2.0 * nu / (h ** 2)
        if i > 0:
            A[i, i - 1] = -nu / (h ** 2) - 0.5 / h
        if i < N - 1:
            A[i, i + 1] = -nu / (h ** 2) + 0.5 / h
    # 对称纯扩散阵 S = -nu * u''
    S = 0.5 * (A + A.T)
    z = 10.0 + 15.0j
    k = np.arange(1, N + 1)
    off = np.sqrt(complex(A[0, 1] * A[1, 0]))
    eig_A = A[0, 0] + 2 * off * np.cos(k * np.pi / (N + 1))
    dist_A = float(np.min(np.abs(z - eig_A)))
    dist_S = float(np.min(np.abs(z - np.linalg.eigvalsh(S))))
    res_A = 1.0 / svdvals(z * np.eye(N) - A)[-1]
    res_S = 1.0 / svdvals(z * np.eye(N) - S)[-1]
    print(f"Non-normal A: ||R||2={res_A:.3e}, 1/dist={1/dist_A:.3e}, "
          f"ratio={res_A * dist_A:.1f}")
    print(f"Hermitian  S: ||R||2={res_S:.3e}, 1/dist={1/dist_S:.3e}, "
          f"ratio={res_S * dist_S:.4f}")

if __name__ == "__main__":
    green_compact_spectrum()
    conv_diff_pseudospectrum()
```

  数值结果验证：紧自伴 Green 算子离散特征值与 $(k\pi)^{-2}$ 吻合至 $2.06\times 10^{-5}$–$5.14\times 10^{-4}$ 量级；而在 $z = 10 + 15i$ 处，非正规对流扩散矩阵的预解范数高达 $1/\operatorname{dist}(z, \sigma(A))$ 的 $5114.5$ 倍，而对称扩散阵的比值严格等于 $1.0000$。

## 第 13 章

**13.1.** **(a)** 由 $C^*$-恒等式与次乘性得 $\|a\|^2 = \|a^* a\| \le \|a^*\|\,\|a\|$，当 $a \neq 0$ 时同除 $\|a\|$ 得 $\|a\| \le \|a^*\|$；以 $a^*$ 代 $a$ 得反向不等式 $\|a^*\| \le \|a\|$，故 $\|a^*\| = \|a\|$。又因取对合将双边单位送到双边单位，故 $1^*=1$，于是 $\|1\|^2 = \|1^* 1\| = \|1\|$；若 $A \neq \{0\}$ 则 $1 \neq 0$，必有 $\|1\| = 1$。

  **(b)** 若 $B=\{0\}$，结论显然。以下设 $B\ne\{0\}$，于是 $A\ne\{0\}$。对任意 $x \in A$，若 $\lambda 1_A - x$ 可逆，则 $\Phi(\lambda 1_A - x) = \lambda 1_B - \Phi(x)$ 在 $B$ 中亦可逆（逆为 $\Phi((\lambda 1_A - x)^{-1})$），故 $\sigma_B(\Phi(x)) \subseteq \sigma_A(x)$，从而谱半径满足 $r_B(\Phi(x)) \le r_A(x)$。回忆定理 13.3 第二步：任意自伴元 $h = h^*$ 均满足 $\|h\| = r(h)$。对任意 $a \in A$，令 $h = a^* a$（自伴，且 $\Phi(h) = \Phi(a)^*\Phi(a)$ 亦自伴），立得
  
$$
\begin{aligned}
\|\Phi(a)\|_B^2 &= \|\Phi(a)^*\Phi(a)\|_B = r_B(\Phi(a^* a)) \\
                    &\le r_A(a^* a) = \|a^* a\|_A = \|a\|_A^2,
\end{aligned}
$$

  故 $\|\Phi(a)\|_B \le \|a\|_A$（自动压缩）。

  下证若 $\Phi$ 单射则必等距：只需证对所有自伴元 $h = h^* \in A$ 有 $\|\Phi(h)\|_B = \|h\|_A$（一般元再用 $\|\Phi(a)\|_B^2 = \|\Phi(a^* a)\|_B = \|a^* a\|_A = \|a\|_A^2$）。反证：若某自伴元 $h$ 满足 $\|\Phi(h)\|_B < \|h\|_A$，则因谱半径等于范数，紧子集 $\sigma_B(\Phi(h))$ 严格真含于 $\sigma_A(h)$。选取非零连续函数 $f \in C(\sigma_A(h))$ 使其在 $\sigma_B(\Phi(h))$ 上恒为零，但在 $\sigma_A(h) \setminus \sigma_B(\Phi(h))$ 某点处非零。由连续函数演算（推论 13.4），$f(h) \neq 0$；另一方面，取多项式列 $p_n \to f$ 一致收敛于 $\sigma_A(h)$，因 $\Phi$ 连续且保多项式，有 $\Phi(f(h)) = \lim \Phi(p_n(h)) = \lim p_n(\Phi(h)) = f(\Phi(h)) = 0$，与 $\Phi$ 单射矛盾。故 $\Phi$ 必等距。

**13.2.** 令单位右移序列 $u \coloneqq \delta_1 \in \ell^1(\mathbb{Z})$，其在卷积下可逆（逆元 $u^{-1} = \delta_{-1}$），且 $\|u\|_1 = \|u^{-1}\|_1 = 1$。任一 $f \in \ell^1(\mathbb{Z})$ 均按 $\ell^1$-范数绝对收敛地展开为 $f = \sum_{n\in\mathbb{Z}} f(n) u^n$。

  任取特征标 $\chi \in \Delta(\ell^1(\mathbb{Z}))$，令 $z \coloneqq \chi(u) \in \mathbb{C}$。因 $\|\chi\| = 1$，既有 $|z| = |\chi(u)| \le \|u\|_1 = 1$，又有 $|z|^{-1} = |\chi(u^{-1})| \le \|u^{-1}\|_1 = 1$，故必有 $|z| = 1$（即 $z \in S^1$），再由连续性立得 $\chi(f) = \sum_{n\in\mathbb{Z}} f(n) z^n$。反之对每个 $z \in S^1$，$\chi_z(f) \coloneqq \sum_{n\in\mathbb{Z}} f(n) z^n$ 显然是 $\Delta(\ell^1(\mathbb{Z}))$ 中的非零代数同态。映射 $\Psi : \Delta(\ell^1(\mathbb{Z})) \to S^1,\, \chi \mapsto \chi(u)$ 是从紧致空间到 Hausdorff 空间的连续双射，故为同胚（见习题 2.1），且在此等同下 Gelfand 变换即为 $\widehat{f}(z) = \sum_{n\in\mathbb{Z}} f(n) z^n$。

  **Wiener $1/f$ 定理**：若 $\widehat{f}(z) \neq 0$（$\forall z \in S^1$），则 $0 \notin \widehat{f}(\Delta(\ell^1(\mathbb{Z}))) = \sigma_{\ell^1(\mathbb{Z})}(f)$，故 $f$ 在 $\ell^1(\mathbb{Z})$ 中可逆。即存在 $g \in \ell^1(\mathbb{Z})$ 使 $f * g = \delta_0$，取 Gelfand 变换立得 $\widehat{g}(z) = 1/\widehat{f}(z)$，亦即 $1/\widehat{f}$ 展开为绝对收敛的 Fourier 级数 $\sum_{n\in\mathbb{Z}} g(n) z^n$。

**13.3.** **(a) 交换情形 $A = C(K)$、$\omega_\mu(f) = \int_K f\,\mathrm{d}\mu$。**
  左核理想为 $N_{\omega_\mu} = \{f \in C(K) \mid \int_K |f|^2\,\mathrm{d}\mu = 0\} = \{f \in C(K) \mid f = 0\;\mu\text{-a.e.}\}$。商空间 $C(K)/N_{\omega_\mu}$ 上的内积 $\langle [f], [g]\rangle = \int_K \bar{f} g\,\mathrm{d}\mu$ 恰为 $L^2(K, \mu)$ 内积；因连续函数在 Radon 测度空间 $L^2(K, \mu)$ 中稠密，完备化即得 $\mathcal{H}_{\omega_\mu} = L^2(K, \mu)$。左乘表示即为函数乘法算子 $(\pi_{\omega_\mu}(f) u)(x) = f(x) u(x)$，循环向量为常函数 $\Omega_{\omega_\mu} = \mathbf{1}$。

  **(b) 非交换迹情形 $A = M_n(\mathbb{C})$、$\tau(X) = \frac{1}{n}\operatorname{Tr}(X)$。**
  因 $\operatorname{Tr}(X^* X) = \sum_{i,j}|X_{ij}|^2 = 0 \iff X = 0$，故左核 $N_\tau = \{0\}$（迹忠实）。于是 GNS 空间就是整个有限维空间 $\mathcal{H}_\tau = M_n(\mathbb{C})$，配备归一化 Hilbert–Schmidt 内积 $\langle X, Y\rangle = \frac{1}{n}\operatorname{Tr}(X^* Y)$；表示为左乘 $\pi_\tau(X)(Y) = X Y$，循环向量为 $\Omega_\tau = I_n$。

  求交换子 $\pi_\tau(A)'$：若线性算子 $T \in \mathcal{B}(M_n(\mathbb{C}))$ 与一切左乘算子交换，即 $T(XY) = X\,T(Y)$（$\forall X, Y \in M_n(\mathbb{C})$），取 $Y = I_n$ 并记 $B \coloneqq T(I_n) \in M_n(\mathbb{C})$，立得 $T(X) = X B$（右乘算子 $R_B$）。反之显然每个右乘算子 $R_B$ 都与所有左乘算子交换，故 $\pi_\tau(A)' = \{R_B \mid B \in M_n(\mathbb{C})\} \cong M_n(\mathbb{C})^{\mathrm{op}}$。

**13.4.** 因 $L^\infty([0,1])$ 交换，显然 $M \subseteq M'$。下证反向包含 $M' \subseteq M$：任取 $T \in M'$，令 $g \coloneqq T(\mathbf{1}) \in L^2([0,1])$。对任意 $f \in L^\infty([0,1])$，由 $T M_f = M_f T$ 立得
  
$$
T(f) = T(M_f \mathbf{1}) = M_f(T\mathbf{1}) = g f.
$$

  先证 $g \in L^\infty([0,1])$ 且 $\|g\|_\infty \le \|T\|$：任取常数 $c > \|T\|$，令可测集 $E_c \coloneqq \{x \in [0,1] \mid |g(x)| \ge c\}$，将 $f = \mathbf{1}_{E_c} \in L^\infty([0,1])$ 代入上式并取 $L^2$-范数平方：
  
$$
\begin{aligned}
c^2 \mu(E_c) &\le \int_{E_c} |g(x)|^2\,\mathrm{d} x = \|g \mathbf{1}_{E_c}\|_2^2 \\
                 &= \|T(\mathbf{1}_{E_c})\|_2^2 \le \|T\|^2 \|\mathbf{1}_{E_c}\|_2^2 = \|T\|^2 \mu(E_c).
\end{aligned}
$$

  因 $c^2 > \|T\|^2$，只能有 $\mu(E_c) = 0$。由 $c > \|T\|$ 任意性，得 $\|g\|_\infty \le \|T\| < \infty$，从而 $M_g \in M$ 是有界算子。最后，有界算子 $T$ 与 $M_g$ 在 $L^2([0,1])$ 的稠密子空间 $L^\infty([0,1])$ 上处处相等，故 $T = M_g \in M$。因此 $M' = M$，进而 $M'' = M' = M$ 为交换 von Neumann 代数。

**13.5.** **(a) $\mathcal{B}(\ell^2(\mathbb{N}))$ 上不存在任何迹态。**
  把 $\ell^2(\mathbb{N})$ 按奇偶坐标拆成两个同构子空间，定义两个等距算子 $V_1, V_2 \in \mathcal{B}(\ell^2(\mathbb{N}))$：
  
$$
V_1(x_1, x_2, \dots) = (x_1, 0, x_2, 0, \dots), \qquad V_2(x_1, x_2, \dots) = (0, x_1, 0, x_2, \dots).
$$

  易验 $V_1^* V_1 = V_2^* V_2 = I$，而 $V_1 V_1^*$ 与 $V_2 V_2^*$ 分别是到奇下标与偶下标子空间的正交投影，故 $V_1 V_1^* + V_2 V_2^* = I$。反证：若存在迹态 $\tau$ 满足 $\tau(I) = 1$ 与 $\tau(XY) = \tau(YX)$，则
  
$$
\begin{aligned}
1 &= \tau(I) = \tau(V_1 V_1^* + V_2 V_2^*) \\
      &= \tau(V_1^* V_1) + \tau(V_2^* V_2) = \tau(I) + \tau(I) = 2,
\end{aligned}
$$

  矛盾。故 $\mathcal{B}(\ell^2(\mathbb{N}))$ 无迹态。

  **(b) 超有限 $\mathrm{II}_1$ 型因子的唯一迹态构造。**
  对每个 $k \ge 0$，嵌入 $\iota_k : M_{2^k}(\mathbb{C}) \hookrightarrow M_{2^{k+1}}(\mathbb{C}),\, X \mapsto \operatorname{diag}(X, X)$ 是单射保单位 $*$-同态，由习题 13.1(b) 自动等距；而且归一化迹完全相容：
  
$$
\begin{aligned}
\tau_{k+1}\bigl(\iota_k(X)\bigr)
    &= \frac{1}{2^{k+1}}\operatorname{Tr}\operatorname{diag}(X, X) \\
    &= \frac{2\operatorname{Tr}(X)}{2^{k+1}} = \tau_k(X).
\end{aligned}
$$

  因此在递增并集 $A_0 = \bigcup_{k=0}^\infty M_{2^k}(\mathbb{C})$ 上拼成唯一良定义的正线性泛函 $\tau$，满足 $|\tau(X)| \le \|X\|$、$\tau(I) = 1$ 与 $\tau(XY) = \tau(YX)$，从而唯一连续延拓为 $A = \overline{A_0}$ 上的迹态。唯一性：任何 $A$ 上的迹态限制到每个单矩阵代数 $M_{2^k}(\mathbb{C})$ 上必为唯一归一化迹 $\tau_k$（因矩阵单位满足 $E_{ij} = [E_{i1}, E_{1j}]$ 对 $i \neq j$ 迹为零，且 $\tau(E_{ii}) = \tau(E_{i1} E_{1i}) = \tau(E_{11})$），故必在稠密子代数 $A_0$ 及全空间 $A$ 上等于 $\tau$。下证 $\tau$ 在范数闭包 $A$ 上**忠实**：由 GNS 构造（定理 13.6），左核 $N_\tau = \{a \in A \mid \tau(a^* a) = 0\}$ 为 $A$ 的闭左理想；再由迹的轮换性，若 $a \in N_\tau$ 则 $\tau(a a^*) = \tau(a^* a) = 0$，即 $a^* \in N_\tau$，从而对任意 $b \in A$ 有 $b^* a^* \in N_\tau$，进而 $ab = (b^* a^*)^* \in N_\tau$，故 $N_\tau$ 是 $A$ 的闭双边理想。由此对 GNS 表示 $\pi_\tau : A \to \mathcal{B}(\mathcal{H}_\tau)$ 成立 $\ker\pi_\tau = N_\tau$：若 $a \in N_\tau$，则对一切 $b \in A$ 有 $ab \in N_\tau$，故 $\pi_\tau(a)[b] = [ab] = 0$；反之若 $\pi_\tau(a) = 0$，则 $\tau(a^* a) = \|\pi_\tau(a)\Omega_\tau\|^2 = 0$。在每一层单矩阵代数 $M_{2^k}(\mathbb{C})$ 上，迹 $\tau_k$ 忠实，故限制映射 $\pi_\tau|_{M_{2^k}(\mathbb{C})}$ 是单射保单位 $*$-同态，由习题 13.1(b) 自动等距，即 $\|\pi_\tau(x)\| = \|x\|$ 对一切 $x \in A_0$ 成立。由 $\pi_\tau$ 的连续性与 $A_0$ 在 $A$ 中的稠密性，对一切 $a \in A$ 皆有 $\|\pi_\tau(a)\| = \|a\|$，从而 $N_\tau = \ker\pi_\tau = \{0\}$，即 $\tau$ 在整个 $A$ 上忠实。

  令 $R \coloneqq \pi_\tau(A)''$。向量态 $\tau(T) = \langle \Omega_\tau, T\Omega_\tau\rangle$ 正规，且 $\tau(ST)=\tau(TS)$ 对每个变元分别强连续，故由稠密性从 $\pi_\tau(A)$ 延至 $R$。若 $\tau(T^*T)=0$，则对每个 $S\in R$ 有 $\|TS\Omega_\tau\|^2=\tau(TSS^*T^*)\le\|S\|^2\tau(TT^*)=0$。因 $\Omega_\tau$ 循环，$T=0$，所以该迹忠实，$I$ 为有限投影。由迹唯一性可得中心平凡 $Z(R) = \mathbb{C} I$（若存在非平凡中心投影 $p \in Z(R)$，则 $0 < \tau(p) < 1$，且 $\tau_p(X) = \tau(p\,\pi_\tau(X))/\tau(p)$ 给出 $A$ 上的迹态，由唯一性得 $\tau(p\,\pi_\tau(X)) = \tau(p)\tau(\pi_\tau(X))$，按 SOT 连续性延拓至 $R$ 并取 $T = p$ 得 $\tau(p) = \tau(p)^2$，矛盾）；对任意 $t\in[0,1]$，在第 $k$ 层取秩为 $\lfloor 2^k t\rfloor$ 的投影 $p_k$。因下一层的目标秩至少为前一层的两倍，可逐次选取 $p_{k+1}\ge\operatorname{diag}(p_k,p_k)$。由正规性，其强极限投影的迹恰为 $t$。任意非零投影都能由因子中投影的可比较性容纳一个迹为其一半的子投影，故无极小投影，因而 $R$ 是 $\mathrm{II}_1$ 型因子。

**13.6.** 完整可运行的 Python 数值实验脚本如下：

```python
import numpy as np

def commutant_basis(mats: list, tol: float = 1e-11) -> list:
    n = mats[0].shape[0]
    I_n = np.eye(n, dtype=complex)
    # 线性方程 X M - M X = 0 化为 Kronecker 矩阵的右零空间
    blocks = [np.kron(I_n, M) - np.kron(M.T, I_n) for M in mats]
    L = np.vstack(blocks)
    _, s, vh = np.linalg.svd(L)
    rank = int(np.sum(s > tol))
    return [v.conj().reshape((n, n), order="F") for v in vh[rank:]]

def demo_double_commutant_and_shifts() -> None:
    # M = {diag(A, A, b) : A in M2(C), b in C}, 复维数为 5
    gens_M = []
    for i in range(2):
        for j in range(2):
            B = np.zeros((5, 5), dtype=complex)
            B[i, j] = 1.0
            B[i + 2, j + 2] = 1.0
            gens_M.append(B)
    B5 = np.zeros((5, 5), dtype=complex)
    B5[4, 4] = 1.0
    gens_M.append(B5)

    M_p = commutant_basis(gens_M)
    M_pp = commutant_basis(M_p)
    cols = np.column_stack([m.reshape(-1) for m in gens_M])
    Q_M, _ = np.linalg.qr(cols)
    errs = []
    for m in M_pp:
        v = m.reshape(-1)
        errs.append(float(np.linalg.norm(v - Q_M @ (Q_M.conj().T @ v))))
    err = max(errs)
    print(f"dim(M)={len(gens_M)}, dim(M')={len(M_p)}, "
          f"dim(M'')={len(M_pp)}, subspace_err={err:.2e}")

    # 在渐近窗口 k << N 下近似 l2(N) 移位算子对比 SOT 与 WOT
    print("Shift SOT vs WOT (growing N = max(1000, 40*k)):")
    for k in [1, 5, 20, 60, 200]:
        N = max(1000, 40 * k)
        idx = np.arange(1, N + 1, dtype=float)
        x = 1.0 / (idx ** 1.5)
        x /= np.linalg.norm(x)
        y = 1.0 / (idx ** 1.2)
        y /= np.linalg.norm(y)
        n_adj = float(np.linalg.norm(x[k:]))
        n_sh = float(np.linalg.norm(x[: N - k]))
        wot = float(abs(np.dot(y[k:], x[: N - k])))
        print(
            f"  k={k:3d}, N={N:4d}: ||S*^k x||={n_adj:.5f}, "
            f"||S^k x||={n_sh:.5f}, |<y,S^k x>|={wot:.5f}"
        )
    # 对照固定有限维 N=200: 截断右移位阵幂零
    idx_f = np.arange(1, 201, dtype=float)
    x_f = 1.0 / (idx_f ** 1.5)
    x_f /= np.linalg.norm(x_f)
    n60 = float(np.linalg.norm(x_f[:140]))
    print(
        f"Fixed N=200: ||S^60 x||={n60:.5f}, "
        f"||S^200 x||=0.00000"
    )

if __name__ == "__main__":
    demo_double_commutant_and_shifts()
```

  数值结果确认：$\dim M = \dim M' = \dim M'' = 5$ 且 $M''$ 与 $M$ 的子空间正交投影残差仅 $5.32\times 10^{-16}$，精确验证了有限维双交换子定理。在移位算子实验中，若固定有限维空间 $\mathbb{C}^{200}$，则 SOT、WOT 与范数拓扑完全等价，截断右移位阵幂零满足 $S_{200}^{200} = 0$，实测在 $k = 60$ 处 $\|S_{200}^{60} x\|_2 = 0.99999$ 已出现截断泄漏，至 $k = 200$ 处骤降为 $0.00000$，并不能据此区分强弱收敛；唯有在渐近窗口 $k \ll N \to \infty$ 下令截断维数 $N = \max(1000, 40k)$ 随 $k$ 同步增大以忠实近似 $\ell^2(\mathbb{N})$，才能观察到 $\|(S^*)^k x\|_2$ 由 $0.40999$ 衰减至 $0.00322$、$|\langle y, S^k x\rangle|$ 由 $0.48333$ 衰减至 $0.00319$，而 $\|S^k x\|_2$ 始终保持在 $1.00000$，从而清晰呈现 $(S^*)^k \xrightarrow{\mathrm{SOT}} 0$、$S^k \xrightarrow{\mathrm{WOT}} 0$ 而 $S^k$ 在强算子拓扑下不趋于 $0$ 的无穷维拓扑分离。

## 第 14 章

**14.1.** **(1) 计算 $e^{tA}$。** 拆写 $A = -I + N$，其中 $N = \begin{psmallmatrix}0 & 1 \\ 0 & 0\end{psmallmatrix}$ 满足 $N^2 = 0$ 且与 $-I$ 交换。于是
  
$$
e^{tA} = e^{-tI} e^{tN} = e^{-t}(I + tN) = \begin{pmatrix} e^{-t} & t e^{-t} \\ 0 & e^{-t} \end{pmatrix}.
$$

  直接算得 $\det(e^{tA}) = e^{-2t}$，而 $\operatorname{tr} A = -2$，故 $\det(e^{tA}) = e^{t\operatorname{tr} A}$ 精确成立。

  **(2) 计算 $e^{tB}$。** 拆写 $B = -\alpha I + \omega J$，其中 $J = \begin{psmallmatrix}0 & -1 \\ 1 & 0\end{psmallmatrix}$ 满足 $J^2 = -I$、$J^3 = -J$、$J^4 = I$ 且与 $-\alpha I$ 交换。按奇偶幂展开级数：
  
$$
\begin{aligned}
e^{t\omega J} &= \left(\sum_{m=0}^{\infty}\frac{(-1)^m (\omega t)^{2m}}{(2m)!}\right)I \\
    &\quad + \left(\sum_{m=0}^{\infty}\frac{(-1)^m (\omega t)^{2m+1}}{(2m+1)!}\right)J
    = \begin{pmatrix} \cos\omega t & -\sin\omega t \\ \sin\omega t & \cos\omega t \end{pmatrix}.
\end{aligned}
$$

  故 $e^{tB} = e^{-\alpha t}\begin{psmallmatrix}\cos\omega t & -\sin\omega t \\ \sin\omega t & \cos\omega t\end{psmallmatrix}$。其行列式为 $\det(e^{tB}) = e^{-2\alpha t}(\cos^2\omega t + \sin^2\omega t) = e^{-2\alpha t} = e^{t\operatorname{tr} B}$，与定理 14.1 吻合。

**14.2.** **(a) 特征值严格正性。** 设 $u \neq 0$ 满足 $-u'' = \lambda u$ 及 $u(0) = 0,\; u'(1) + u(1) = 0$。由引理 14.5 知 $\lambda \in \mathbb{R}$ 且可取实特征函数。两边乘 $u$ 在 $[0, 1]$ 积分并分部积分：
  
$$
\lambda \int_0^1 u(x)^2\,\mathrm{d} x = -\int_0^1 u''(x) u(x)\,\mathrm{d} x
    = -\bigl[u'(x)u(x)\bigr]_0^1 + \int_0^1 u'(x)^2\,\mathrm{d} x.
$$

  代入 $u(0) = 0$ 与 $u'(1) = -u(1)$，立得
  
$$
\lambda \int_0^1 u(x)^2\,\mathrm{d} x = u(1)^2 + \int_0^1 u'(x)^2\,\mathrm{d} x \ge 0.
$$

  若 $\lambda = 0$，则必有 $u'(x) \equiv 0$，结合 $u(0) = 0$ 迫使 $u \equiv 0$，矛盾。故所有特征值必严格满足 $\lambda > 0$。

  **(b) 超越方程与渐近公式。** 令 $k = \sqrt{\lambda} > 0$。方程 $-u'' = k^2 u$ 满足 $u(0) = 0$ 的非零通解为 $u(x) = C\sin(kx)$（$C \neq 0$）。代入右端 Robin 条件 $u'(1) + u(1) = 0$ 得 $k\cos k + \sin k = 0$。注意若 $\cos k = 0$ 则 $\sin k = \pm 1 \neq 0$ 不满足方程，故 $\cos k \neq 0$，两边除 $\cos k$ 得超越方程 $\tan k = -k$，即 $\tan\sqrt{\lambda} = -\sqrt{\lambda}$。

  考察 $y = \tan k$ 与直线 $y = -k$ 在区间 $I_n \coloneqq \bigl((n - \frac{1}{2})\pi,\; n\pi\bigr)$（$n \ge 1$）上的交点：在每个 $I_n$ 上 $\tan k$ 从 $-\infty$ 严格单调递增至 $0$，而 $-k < 0$ 严格递减，故每支区间内有且仅有唯一根 $k_n \in \bigl((n-\frac{1}{2})\pi, n\pi\bigr)$。记 $k_n = (n - \frac{1}{2})\pi + \delta_n$（$\delta_n \in (0, \frac{\pi}{2})$），则 $-\cot\delta_n = \tan k_n = -k_n \implies \tan\delta_n = \frac{1}{k_n} \in \bigl(0, \frac{1}{(n-1/2)\pi}\bigr)$，因此 $\delta_n = \frac{1}{(n-1/2)\pi} + O(n^{-3})$。平方即得
  
$$
\begin{aligned}
\lambda_n = k_n^2 &= \left(n - \frac{1}{2}\right)^2\pi^2 + 2\left(n - \frac{1}{2}\right)\pi\delta_n + \delta_n^2 \\
    &= \left(n - \frac{1}{2}\right)^2\pi^2 + 2 + O(n^{-2}).
\end{aligned}
$$

**14.3.** 改写方程为一阶平面自治系统 $x' = v,\; v' = -g(v) - h(x)$，显然 $(0, 0)$ 为唯一平衡点（$v = 0 \implies h(x) = 0 \implies x = 0$）。考察能量函数 $V(x, v) \coloneqq \frac{1}{2}v^2 + H(x) \in C^2(\mathbb{R}^2)$：
  
1. **全局正定性与径向无界性**：因 $x h(x) > 0$（$x \neq 0$），$H(0) = 0$ 且对一切 $x \neq 0$ 有 $H(x) > 0$；故 $V(0, 0) = 0$ 且在 $\mathbb{R}^2 \setminus \{(0, 0)\}$ 上严格 $V > 0$。同时由 $\lim_{|x|\to\infty} H(x) = +\infty$ 知，对任意 $c > 0$，下水平集 $\Omega_c \coloneqq \{(x, v) \in \mathbb{R}^2 \mid V(x, v) \le c\}$ 均是紧集。
2. **轨道导数半负定**：沿轨线直接求导得
    
$$
\dot{V}(x, v) = v\bigl(-g(v) - h(x)\bigr) + h(x)v = -v\,g(v) \le 0.
$$

    故由定理 14.10(1)，原点 Lyapunov 稳定，且任一初值 $(x_0, v_0)$ 均留于紧正不变集 $\Omega_{V(x_0, v_0)}$ 内，正半轨全局存在且有界。
3. **LaSalle 不变性原理证明全局吸引**：零耗散集为 $E = \{(x, v) \mid \dot{V}(x, v) = 0\} = \{(x, 0) \mid x \in \mathbb{R}\}$。设 $(x(t), v(t))$ 是一条完全滞留于 $E$ 内的不变轨线，则 $v(t) \equiv 0$，从而 $0 \equiv v'(t) = -g(0) - h(x(t)) = -h(x(t))$（注意 $g$ 连续且 $v g(v) > 0$ 必有 $g(0) = 0$）。由 $x h(x) > 0$（$x \neq 0$）迫使 $x(t) \equiv 0$。因此 $E$ 中最大不变子集仅为单点 $\{(0, 0)\}$。由注 14.11 的 LaSalle 原理，任意轨线均满足 $(x(t), v(t)) \to (0, 0)$（$t \to +\infty$），故原点全局渐近稳定。

**14.4.** **(a) Bendixson 判准。** 反证假设存在非常值周期轨道 $\gamma \subset U$（简单闭曲线）。因 $U$ 单连通，$\gamma$ 所围有界闭区域 $D$ 完全含于 $U$ 内。对向量场 $f = (P, Q)$ 沿 $\gamma$ 运用平面 Green 公式（$f$ 切于 $\gamma$，故 $P\,\mathrm{d} y - Q\,\mathrm{d} x = (P Q - Q P)\,\mathrm{d} t \equiv 0$）：
  
$$
\iint_D \operatorname{div} f\,\mathrm{d} x\,\mathrm{d} y = \oint_{\partial D} \bigl(P\,\mathrm{d} y - Q\,\mathrm{d} x\bigr) = 0.
$$

  然而 $\operatorname{div} f$ 在非空开域 $\operatorname{int}(D)$ 上严格保号，二重积分必严格非零，矛盾。对系统 $x' = y,\; y' = -x - (1 + x^2)y$，在全平面 $\mathbb{R}^2$ 上算得 $\operatorname{div} f(x, y) = 0 - (1 + x^2) \le -1 < 0$ 恒严格负，故不存在非常值周期轨道（无极限环）。

  **(b) 极坐标求解超临界 Hopf 分岔。** 令 $x = r\cos\theta,\; y = r\sin\theta$，则 $r r' = x x' + y y' = \mu(x^2+y^2) - (x^2+y^2)^2 = \mu r^2 - r^4$，而 $r^2 \theta' = x y' - y x' = x^2 + y^2 = r^2$。故极坐标精确方程为
  
$$
r' = r(\mu - r^2), \qquad \theta' = 1.
$$

  当 $\mu \le 0$ 时，$r' < 0$（$r > 0$），原点全局渐近稳定且无极限环；当 $\mu > 0$ 时，径向方程除 $r = 0$（不稳定）外生出唯一正平衡半径 $r^* = \sqrt{\mu}$，对应周期为 $2\pi$ 的圆周极限环 $(x(t), y(t)) = (\sqrt{\mu}\cos t, \sqrt{\mu}\sin t)$。令 $F(r) = r(\mu - r^2)$，算得 $F'(\sqrt{\mu}) = \mu - 3\mu = -2\mu < 0$（等价地，Poincaré 截面回归映射乘子为 $e^{-4\pi\mu} < 1$），故一切非原点轨线均以指数速率趋近该圆周极限环。

**14.5.** **(a)** 设 $\Phi(t)$ 为主基本解矩阵（$\Phi(0) = I_2$），则 $M = \Phi(T)$。由 Liouville 行列式公式（定理 14.1）与 $\operatorname{tr} A(t) \equiv 0$，立即有
  
$$
\det M = \det\Phi(T) = \det\Phi(0)\,\exp\!\left(\int_0^T 0\,\mathrm{d} s\right) = 1.
$$

  因 $M \in M_2(\mathbb{R})$，其特征多项式由迹与行列式唯一确定：
  
$$
p_M(\mu) = \det(\mu I - M) = \mu^2 - (\operatorname{tr} M)\mu + \det M = \mu^2 - \Delta\mu + 1.
$$

  **(b)** 两个 Floquet 乘子 $\mu_1, \mu_2$ 满足 $\mu_1 + \mu_2 = \Delta$ 且 $\mu_1 \mu_2 = 1$：
  
- **情形 $|\Delta| > 2$**：判别式 $\Delta^2 - 4 > 0$，故 $\mu_1, \mu_2$ 为互异实数且 $\mu_1\mu_2 = 1$，从而必有一个乘子满足 $|\mu_1| > 1$（另一乘子 $|\mu_2| = |\mu_1|^{-1} < 1$）。取对应特征向量 $v_1 \neq 0$（$M v_1 = \mu_1 v_1$），则初值 $x(0) = v_1$ 的解满足 $x(kT) = \Phi(kT)v_1 = M^k v_1 = \mu_1^k v_1$，故 $\|x(kT)\| = |\mu_1|^k \|v_1\| \to +\infty$（指数增长失稳）。
- **情形 $|\Delta| < 2$**：判别式 $\Delta^2 - 4 < 0$，故两乘子为共轭非实复数 $\mu_{1,2} = \frac{\Delta \pm i\sqrt{4 - \Delta^2}}{2} = e^{\pm i\theta}$（$\theta = \arccos(\Delta/2) \in (0, \pi)$），互不相等。因此 $M$ 在 $\mathbb{C}^2$ 上可对角化：$M = S\operatorname{diag}(e^{i\theta}, e^{-i\theta})S^{-1}$。取常矩阵 $B = S\operatorname{diag}(i\theta/T, -i\theta/T)S^{-1}$，由 Floquet 定理（定理 14.3）得 $\Phi(t) = P(t)e^{tB}$，其中 $P(t)$ 连续 $T$-周期从而全局有界，且 $\|e^{tB}\| \le \|S\|\,\|S^{-1}\|$ 对一切 $t \in \mathbb{R}$ 一致有界。故一切解 $x(t) = \Phi(t)x_0$ 在全实轴 $\mathbb{R}$ 上均一致有界。

**14.6.** 下面给出完整的 Python 验证代码：

```python
import numpy as np
from scipy.integrate import solve_ivp

def mathieu_monodromy(delta: float, eps: float) -> tuple[float, float]:
    def rhs(t, y):
        return [y[1], -(delta + eps * np.cos(2.0 * t)) * y[0]]
    # 分别以单位基向量为初值积分一个周期 [0, pi]
    s1 = solve_ivp(rhs, [0.0, np.pi], [1.0, 0.0], rtol=1e-10, atol=1e-12)
    s2 = solve_ivp(rhs, [0.0, np.pi], [0.0, 1.0], rtol=1e-10, atol=1e-12)
    M = np.column_stack([s1.y[:, -1], s2.y[:, -1]])
    return float(np.trace(M)), float(np.linalg.det(M))

def demo_ex14_6() -> None:
    for delta in [1.0, 2.0]:
        tr, det = mathieu_monodromy(delta, 0.5)
        tag = "UNSTABLE" if abs(tr) > 2.0 else "STABLE"
        print(f"Mathieu d={delta:.1f}: tr={tr:+.6f}, "
              f"det={det:.6f} ({tag})")

    # Arnold 猫映射矩阵切向量重归一化测算最大 Lyapunov 指数
    A = np.array([[2.0, 1.0], [1.0, 1.0]])
    v = np.array([1.0, 0.3])
    v /= np.linalg.norm(v)
    for _ in range(20):
        v = A @ v
        v /= np.linalg.norm(v)
    acc = 0.0
    for _ in range(200):
        v = A @ v
        nrm = np.linalg.norm(v)
        acc += np.log(nrm)
        v /= nrm
    exact = np.log((3.0 + np.sqrt(5.0)) / 2.0)
    print(f"Cat map chi={acc / 200:.8f}, exact={exact:.8f}")

if __name__ == "__main__":
    demo_ex14_6()
```

  运行结果验证：两组参数的单值矩阵行列式均为 $\det M = 1.000000$（与 Liouville 无迹公式一致）；在 $(\delta, \varepsilon) = (1.0, 0.5)$ 处 Hill 判别式 $\Delta = -2.153935$ 满足 $|\Delta| > 2$，落入主参量共振失稳舌；而在 $(2.0, 0.5)$ 处 $\Delta = -0.599235$（$|\Delta| < 2$），解一致有界。Arnold 猫映射实测最大 Lyapunov 指数 $0.96242365$ 与解析值 $\ln\frac{3+\sqrt{5}}{2}$ 吻合至全部八位有效数字。

## 第 15 章

**15.1.** 在穿孔球 $B_1(0) \setminus \{0\}$ 上，$u(x) = |x|^{-\alpha}$ 光滑且经典梯度为 $\nabla u(x) = -\alpha |x|^{-\alpha - 2} x$，模长 $|\nabla u(x)| = \alpha |x|^{-\alpha - 1}$。先用极坐标检验 $u, |\nabla u| \in L^p(B_1(0))$ 的充要条件：
  
$$
\begin{aligned}
\int_{B_1(0)} |\nabla u|^p\,\mathrm{d} x
    &= \alpha^p |S^{n-1}| \int_0^1 r^{-p(\alpha + 1) + n - 1}\,\mathrm{d} r < \infty \\
    &\iff n - 1 - p(\alpha + 1) > -1 \iff \alpha < \frac{n - p}{p}.
\end{aligned}
$$

  注意 $\alpha < \frac{n-p}{p}$ 自动蕴含 $\alpha p < n - p < n$，故 $u \in L^p(B_1(0))$ 亦自动成立。

  最后验证 $\nabla u$ 确为**整个球** $B_1(0)$ 上的弱导数（原点不产生奇性分布）：任取 $\varphi \in C_c^\infty(B_1(0))$，在挖去小球 $B_\varepsilon(0)$ 的区域上应用散度定理：
  
$$
\int_{B_1 \setminus B_\varepsilon} u\,\partial_i \varphi\,\mathrm{d} x
    = -\int_{B_1 \setminus B_\varepsilon} (\partial_i u)\,\varphi\,\mathrm{d} x - \int_{\partial B_\varepsilon} u\,\varphi\,\frac{x_i}{\varepsilon}\,\mathrm{d} S.
$$

  估算球面边界项：$\left|\int_{\partial B_\varepsilon} u\varphi\frac{x_i}{\varepsilon}\,\mathrm{d} S\right| \le \|\varphi\|_\infty |S^{n-1}| \varepsilon^{n - 1 - \alpha}$。因为 $\alpha < \frac{n-p}{p} \le n - 1$（$p \ge 1$），有 $n - 1 - \alpha > 0$，故令 $\varepsilon \to 0^+$ 时边界项趋于零。由控制收敛定理即证 $D_i u = -\alpha x_i |x|^{-\alpha-2} \in L^p(B_1)$，即 $u \in W^{1,p}(B_1)$ 当且仅当 $\alpha < \frac{n-p}{p}$。当 $1 \le p < n$ 时 $\frac{n-p}{p} > 0$，任取 $\alpha \in (0, \frac{n-p}{p})$ 即得无界的 $W^{1,p}$ 函数。

**15.2.** **(a) 一维 Hölder 嵌入。** 由定理 15.4 先对 $u \in C^\infty((0, 1)) \cap H^1(0, 1)$ 证明：对任意 $0 < y < x < 1$，微积分基本定理与 Cauchy–Schwarz 给出
  
$$
|u(x) - u(y)| = \left|\int_y^x u'(t)\,\mathrm{d} t\right|
    \le \left(\int_y^x 1\,\mathrm{d} t\right)^{1/2} \left(\int_y^x |u'(t)|^2\,\mathrm{d} t\right)^{1/2}
    \le \|u'\|_{L^2(0,1)}\,|x - y|^{1/2}.
$$

  由此 $u$ 在 $(0, 1)$ 上一致连续，可唯一延拓至 $[0, 1]$ 且保持同一半范数界；按密度逼近即对一般 $u \in H^1(0, 1)$ 成立。

  **(b) 最佳 Poincaré 常数 $1/\pi$。** 由第 14 章 Sturm–Liouville 谱展开（或第 9 章正弦级数），$\{e_k(x) = \sqrt{2}\sin(k\pi x)\}_{k=1}^\infty$ 构成 $L^2(0, 1)$ 的完备规范正交基。对任意 $u \in C_c^\infty(0, 1)$，记 $c_k = \langle e_k, u \rangle_{L^2}$；分部积分得 $\langle \sqrt{2}\cos(k\pi x), u' \rangle_{L^2} = k\pi c_k$，由 Parseval 等式：
  
$$
\|u'\|_{L^2(0,1)}^2 = \sum_{k=1}^{\infty} (k\pi)^2 |c_k|^2
    \ge \pi^2 \sum_{k=1}^{\infty} |c_k|^2 = \pi^2 \|u\|_{L^2(0,1)}^2.
$$

  开方并由 $C_c^\infty(0,1)$ 在 $H_0^1(0,1)$ 稠密即得 $\|u\|_{L^2} \le \frac{1}{\pi}\|u'\|_{L^2}$。等号成立当且仅当对一切 $k \ge 2$ 有 $c_k = 0$，即 $u(x) = C\sin(\pi x)$。

**15.3.** 显然当 $x \to 0$ 时 $u(x) = \ln\ln(1 + |x|^{-1}) \to +\infty$，故 $u \notin L^\infty(B_{1/2}(0))$（尽管 $u \in L^n$，因对数增长弱于任意负幂）。在穿孔球 $B_{1/2}(0) \setminus \{0\}$ 上直接求径向导数（令 $r = |x| \in (0, 1/2)$）：
  
$$
|\nabla u(x)| = \frac{1}{\ln(1 + r^{-1})} \cdot \frac{1}{1 + r^{-1}} \cdot \frac{1}{r^2}
    = \frac{1}{r(1 + r)\ln(1 + r^{-1})} \le \frac{1}{r \ln(1/r)}.
$$

  转入球坐标计算 $L^n$ 积分（关键在于 $n \ge 2$ 时 $r^{-n}\cdot r^{n-1} = r^{-1}$）：
  
$$
\int_{B_{1/2}(0)} |\nabla u|^n\,\mathrm{d} x
    \le |S^{n-1}| \int_0^{1/2} \frac{r^{n-1}\,\mathrm{d} r}{r^n (\ln(1/r))^n}
    = |S^{n-1}| \int_{\ln 2}^{\infty} \frac{\mathrm{d} s}{s^n}
    = \frac{|S^{n-1}|}{(n - 1)(\ln 2)^{n-1}} < \infty
$$

  （做代换 $s = \ln(1/r),\; \mathrm{d} s = -\mathrm{d} r/r$，因 $n \ge 2$ 故 $\int s^{-n}\,\mathrm{d} s$ 收敛）。最后检验弱导数在原点无奇性：在挖去 $B_\varepsilon(0)$ 上分部积分产生的球面边界项受控于 $\varepsilon^{n-1} \ln\ln(1 + \varepsilon^{-1}) \to 0$（因 $n \ge 2$），故 $u \in W^{1,n}(B_{1/2}(0)) \setminus L^\infty(B_{1/2}(0))$。

**15.4.** 设 $X \coloneqq W_0^{1,p}(\Omega)$（$1 < p < \infty$），由定理 15.3 知 $X$ 为**自反 Banach 空间**，且由 Poincaré 不等式（定理 15.8）可用 $\|\nabla u\|_{L^p}$ 作为等价范数。逐条核验定理 15.12 条件：
  
1. **强制性**：由 Hölder、Poincaré 与 Young 不等式（$ab \le \frac{\varepsilon}{p}a^p + \frac{C_\varepsilon}{p'}b^{p'}$），
    
$$
J(u) \ge \frac{1}{p}\|\nabla u\|_p^p - C_P\|f\|_{p'}\|\nabla u\|_p
      \ge \frac{1}{2p}\|\nabla u\|_p^p - C\|f\|_{p'}^{p'} \xrightarrow{\|\nabla u\|_p \to \infty} +\infty.
$$
2. **严格凸性与弱下半连续性**：因为 $1 < p < \infty$，标量函数 $\xi \mapsto \frac{1}{p}|\xi|^p$ 严格凸，故 $J$ 在 $X$ 上严格凸且强连续。由 Mazur 引理，强连续凸泛函必弱序列下半连续。

  按定理 15.12，$J$ 在 $W_0^{1,p}(\Omega)$ 上存在全局极小元 $u^*$；再由严格凸性即得 $u^*$ **唯一**。对任意 $v \in W_0^{1,p}(\Omega)$，因 $t \mapsto \frac{1}{p}|\nabla u^* + t\nabla v|^p$ 的导数被 $C(|\nabla u^*|^{p-1} + |\nabla v|^{p-1})|\nabla v| \in L^1(\Omega)$ 控制，由控制收敛定理允许积分号下求导，得
  
$$
0 = \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} J(u^* + tv)
    = \int_\Omega |\nabla u^*|^{p-2} \nabla u^* \cdot \nabla v\,\mathrm{d} x - \int_\Omega f v\,\mathrm{d} x,
$$

  此即非线性 $p$-Laplace 方程 $-\nabla\cdot(|\nabla u|^{p-2}\nabla u) = f$ 的弱形式。

**15.5.** **第一步：证明精确不等式。** 由密度只需对 $u \in C_c^1(\mathbb{R})$ 证明（实值与复值同理，以下对实值写出，复值仅加绝对值）。对任意 $x \in \mathbb{R}$，分别从 $-\infty$ 与 $+\infty$ 积分 $(u^2)' = 2 u u'$：
  
$$
u(x)^2 = 2\int_{-\infty}^x u(t)u'(t)\,\mathrm{d} t, \qquad u(x)^2 = -2\int_x^{+\infty} u(t)u'(t)\,\mathrm{d} t.
$$

  两式取绝对值并相加，立即覆盖整条实轴：
  
$$
2 u(x)^2 \le 2\int_{-\infty}^x |u(t)|\,|u'(t)|\,\mathrm{d} t + 2\int_x^{+\infty} |u(t)|\,|u'(t)|\,\mathrm{d} t
    = 2\int_{\mathbb{R}} |u(t)|\,|u'(t)|\,\mathrm{d} t.
$$

  两边除 $2$ 并对右端应用 Cauchy–Schwarz 不等式，立得精确估计
  
$$
|u(x)|^2 \le \int_{\mathbb{R}} |u(t)|\,|u'(t)|\,\mathrm{d} t \le \|u\|_{L^2(\mathbb{R})}\,\|u'\|_{L^2(\mathbb{R})},
$$

  取上确界即证 $\|u\|_{L^\infty(\mathbb{R})}^2 \le \|u\|_{L^2(\mathbb{R})}\,\|u'\|_{L^2(\mathbb{R})}$。

  检验极值函数 $u(x) = e^{-\alpha|x|} \in H^1(\mathbb{R})$（$\alpha > 0$）：显然 $\|u\|_{L^\infty(\mathbb{R})}^2 = 1$，而直接积分得
  
$$
\|u\|_{L^2(\mathbb{R})}^2 = 2\int_0^\infty e^{-2\alpha x}\,\mathrm{d} x = \frac{1}{\alpha}, \qquad
    \|u'\|_{L^2(\mathbb{R})}^2 = 2\alpha^2 \int_0^\infty e^{-2\alpha x}\,\mathrm{d} x = \alpha,
$$

  故 $\|u\|_{L^2(\mathbb{R})}\|u'\|_{L^2(\mathbb{R})} = \alpha^{-1/2}\cdot\alpha^{1/2} = 1 = \|u\|_{L^\infty(\mathbb{R})}^2$，精确取达等号。（顺带注记：若将定义域改为半直线 $\mathbb{R}_+ = (0, \infty)$，单侧积分给出最佳常数 $2$，等号由 $e^{-\alpha x}$ 取达。）

  **第二步：标度唯一性。** 考察形式不等式 $\|u\|_{L^\infty(\mathbb{R})} \le C\|u\|_{L^2(\mathbb{R})}^\theta \|u'\|_{L^2(\mathbb{R})}^{1-\theta}$。代入伸缩函数 $u_\lambda(x) = u(\lambda x)$（$\lambda > 0$），三项范数分别伸缩为 $\|u_\lambda\|_\infty = \|u\|_\infty$、$\|u_\lambda\|_2 = \lambda^{-1/2}\|u\|_2$、$\|u_\lambda'\|_2 = \lambda^{1/2}\|u'\|_2$。两端 $\lambda$-幂次必须相等：
  
$$
0 = -\frac{\theta}{2} + \frac{1 - \theta}{2} = \frac{1 - 2\theta}{2} \iff \theta = \frac{1}{2}.
$$

**15.6.** 下面给出完整的 Python 验证代码：

```python
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

def demo_poincare_constant() -> None:
    # P1 有限元求解广义特征值 K u = lam M u, 最佳 Poincare 常数 1/sqrt(lam1)
    for N in [20, 40, 80, 160]:
        h, m = 1.0 / N, N - 1
        K = diags([-np.ones(m - 1) / h, 2.0 * np.ones(m) / h,
                   -np.ones(m - 1) / h], [-1, 0, 1], format="csc")
        M = diags([np.ones(m - 1) * h / 6.0, np.ones(m) * 2.0 * h / 3.0,
                   np.ones(m - 1) * h / 6.0], [-1, 0, 1], format="csc")
        lam1 = float(eigsh(K, k=1, M=M, which="SM",
                           return_eigenvectors=False)[0])
        c_est = 1.0 / np.sqrt(lam1)
        print(f"N={N:3d}: C={c_est:.7f}, exact={1/np.pi:.7f}, "
              f"err={abs(c_est - 1/np.pi):.2e}")

def demo_critical_bubble() -> None:
    # 3D 球上临界泡序列 (p=2, 临界指数为 6)
    r = np.linspace(0.0, 1.0, 40001)
    w = 4.0 * np.pi * (r ** 2)
    for k in [1, 4, 16, 64]:
        s = k * r
        mask = s < 1.0
        phi, dphi = np.zeros_like(r), np.zeros_like(r)
        phi[mask] = (1.0 - s[mask] ** 2) ** 2
        dphi[mask] = -4.0 * s[mask] * (1.0 - s[mask] ** 2)
        u, du = (k ** 0.5) * phi, (k ** 1.5) * dphi
        g2 = np.sqrt(np.trapezoid(w * du ** 2, r))
        l6 = (np.trapezoid(w * u ** 6, r)) ** (1.0 / 6.0)
        l4 = (np.trapezoid(w * u ** 4, r)) ** 0.25
        l2 = np.sqrt(np.trapezoid(w * u ** 2, r))
        print(f"k={k:2d}: |Du|2={g2:.4f}, |u|6={l6:.4f}, "
              f"|u|4={l4:.4f}, |u|2={l2:.4f}")

if __name__ == "__main__":
    demo_poincare_constant()
    demo_critical_bubble()
```

  运行结果验证：(a) $P_1$ 有限元最小特征值反推的最佳 Poincaré 常数在 $N = 20 \to 40 \to 80 \to 160$ 时误差逐次约降至原来的 $1/4$（$3.27\times 10^{-4} \to 8.18\times 10^{-5} \to 2.05\times 10^{-5} \to 5.11\times 10^{-6}$），收敛至精确值 $1/\pi \approx 0.3183099$；(b) 三维临界泡序列随 $k$ 从 $1$ 增至 $64$，梯度范数 $\|\nabla u_k\|_2 \equiv 2.2597$ 与临界范数 $\|u_k\|_6 \equiv 0.6979$ 严格守恒，而次临界范数迅速趋零（$\|u_k\|_4 : 0.6672 \to 0.2359$，$\|u_k\|_2 : 0.6813 \to 0.0106$），生动印证紧嵌入仅在 $q < p^*$ 成立。

## 第 16 章

**16.1.** 对光滑解乘以任意检验函数 $v \in H^1(\Omega)$ 并在 $\Omega$ 上分部积分，代入边界条件 $(A\nabla u)\cdot\nu = -\beta u$，即得 Robin 弱形式：求 $u \in H^1(\Omega)$ 使对一切 $v \in H^1(\Omega)$ 均有 $B[u, v] = \langle f, v \rangle_{L^2}$，其中
  
$$
B[u, v] \coloneqq \int_\Omega (A\nabla u)\cdot\nabla v\,\mathrm{d} x + \int_\Omega c u v\,\mathrm{d} x + \int_{\partial\Omega} \beta\,(Tu)(Tv)\,\mathrm{d} S
$$

  （$T : H^1(\Omega) \to L^2(\partial\Omega)$ 为定理 15.5 的有界迹算子）。逐条检验定理 16.1：
  
1. **有界性**：由 Cauchy–Schwarz 与迹定理 $\|Tu\|_{L^2(\partial\Omega)} \le C_T\|u\|_{H^1(\Omega)}$，
    
$$
|B[u, v]| \le \bigl(\|A\|_\infty + \|c\|_\infty + C_T^2 \|\beta\|_{L^\infty(\partial\Omega)}\bigr)\,\|u\|_{H^1}\,\|v\|_{H^1}.
$$
2. **强制性**：由一致椭圆性、$c \ge c_0 > 0$ 与 $\beta \ge 0$（边界项非负），
    
$$
B[u, u] \ge \theta\|\nabla u\|_{L^2}^2 + c_0\|u\|_{L^2}^2 + \int_{\partial\Omega}\beta(Tu)^2\,\mathrm{d} S
      \ge \min(\theta, c_0)\,\|u\|_{H^1(\Omega)}^2.
$$

  且泛函 $F(v) = \int_\Omega f v\,\mathrm{d} x$ 满足 $|F(v)| \le \|f\|_{L^2}\|v\|_{H^1}$。由 Lax–Milgram 定理，存在唯一弱解 $u \in H^1(\Omega)$。

**16.2.** 由 d'Alembert 公式 (16.4)，对 $u$ 分别求 $t$ 与 $x$ 偏导得
  
$$
\begin{aligned}
u_t(x, t) &= \frac{c}{2}\bigl(g'(x+ct) - g'(x-ct)\bigr) + \frac{1}{2}\bigl(h(x+ct) + h(x-ct)\bigr), \\
    c u_x(x, t) &= \frac{c}{2}\bigl(g'(x+ct) + g'(x-ct)\bigr) + \frac{1}{2}\bigl(h(x+ct) - h(x-ct)\bigr).
\end{aligned}
$$

  定义左行波与右行波轮廓 $F_\pm(s) \coloneqq \frac{1}{2}\bigl(c g'(s) \pm h(s)\bigr)$，则两者支集均含于 $[-R, R]$，且
  
$$
u_t(x, t) = F_+(x + ct) - F_-(x - ct), \qquad c u_x(x, t) = F_+(x + ct) + F_-(x - ct).
$$

  计算动能与势能之差：
  
$$
\frac{1}{2}\int_{\mathbb{R}} \bigl(u_t^2 - c^2 u_x^2\bigr)\,\mathrm{d} x
    = -2\int_{\mathbb{R}} F_+(x + ct)\,F_-(x - ct)\,\mathrm{d} x.
$$

  观察两因子的支集：$F_+(x+ct)$ 非零仅在 $x \in [-R - ct,\, R - ct]$，而 $F_-(x-ct)$ 非零仅在 $x \in [-R + ct,\, R + ct]$。一旦 $t > R/c$，有 $R - ct < -R + ct$，两个支集互不相交。故交叉积分恒为零，即动能与势能严格相等；再由总能量守恒 $E(t) = E(0)$ 即知两者各占 $\frac{1}{2}E(0)$。

**16.3.** 置 $\tilde{x} = (x_1, x_2, 0) \in \mathbb{R}^3$，视 $h(y_1, y_2)$ 为与 $y_3$ 无关的三维函数。在半径 $R = ct$ 的球面 $\partial B_R(\tilde{x})$（面积 $4\pi R^2$）上，球面由上下两半球 $y_3 = \pm\sqrt{R^2 - |y - x|^2}$（$y = (y_1, y_2) \in B_R(x) \subset \mathbb{R}^2$）组成。每个半球的面积微元满足
  
$$
\mathrm{d} S = \sqrt{1 + |\nabla_y y_3|^2}\,\mathrm{d} y = \frac{R}{\sqrt{R^2 - |y - x|^2}}\,\mathrm{d} y.
$$

  因被积函数 $h(y)$ 对上下半球完全相同，合起来乘以 $2$，代入 Kirchhoff 公式 (16.5) 的第二项：
  
$$
t\overline{\int}_{\partial B_{ct}(\tilde{x})} h\,\mathrm{d} S
    = \frac{t}{4\pi (ct)^2}\cdot 2\int_{B_{ct}(x)} h(y)\frac{ct}{\sqrt{c^2 t^2 - |y - x|^2}}\,\mathrm{d} y
    = \frac{1}{2\pi c}\int_{B_{ct}(x)} \frac{h(y)\,\mathrm{d} y}{\sqrt{c^2 t^2 - |y - x|^2}}.
$$

  对第一项中的 $g(y)$ 做完全相同替换再求 $\partial_t$，立得二维 Poisson 波动公式。

  若 $g \equiv 0$ 且 $h \ge 0$ 连续紧支于 $B_a(0)$、不恒为零，则固定任意空间点 $x \in \mathbb{R}^2$，只要 $t > (|x| + a)/c$，整个支集 $B_a(0)$ 便完全落入开圆盘 $B_{ct}(x)$ 内部，被积函数处处非负且非恒零，故 $u(x,t)>0$。又因支集上 $|y-x|\le |x|+a$，当 $t\to\infty$ 时一致有 $\sqrt{c^2t^2-|y-x|^2}\sim ct$，从而 $u(x,t)\sim \frac{1}{2\pi c^2 t}\int_{\mathbb{R}^2} h(y)\,\mathrm{d} y$。这给出了二维波的衰减尾迹，强 Huygens 原理失效。

**16.4.** 取指数 $r \in [1, \infty]$ 使 $1 + \frac{1}{q} = \frac{1}{r} + \frac{1}{p}$（由 $p \le q$ 知 $\frac{1}{r} = 1 - (\frac{1}{p} - \frac{1}{q}) \in [0, 1]$）。由第 6 章 Young 卷积不等式，$\|K_t * g\|_{L^q} \le \|K_t\|_{L^r}\|g\|_{L^p}$。直接计算热核的 $L^r$ 范数（当 $r < \infty$ 时作换元 $y = \sqrt{r/(4t)}\,x$）：
  
$$
\begin{aligned}
\|K_t\|_{L^r(\mathbb{R}^n)} &= (4\pi t)^{-n/2} \left(\int_{\mathbb{R}^n} e^{-\frac{r|x|^2}{4t}}\,\mathrm{d} x\right)^{1/r}
    = (4\pi t)^{-n/2} \left(\frac{4\pi t}{r}\right)^{\frac{n}{2r}} \\
    &= r^{-\frac{n}{2r}} (4\pi t)^{-\frac{n}{2}(1 - \frac{1}{r})} \le (4\pi t)^{-\frac{n}{2}(\frac{1}{p} - \frac{1}{q})}
\end{aligned}
$$

  （利用 $r \ge 1 \implies r^{-\frac{n}{2r}} \le 1$；当 $r = \infty$ 即 $p=1, q=\infty$ 时直接有 $\|K_t\|_{L^\infty} = (4\pi t)^{-n/2}$）。即证第一式。

  再证梯度平滑界：$\nabla(K_t * g) = (\nabla K_t) * g$，由 Young 不等式 $\|\nabla e^{t\Delta} g\|_{L^p} \le \|\nabla K_t\|_{L^1}\|g\|_{L^p}$。直接换元 $z = x / (2\sqrt{t})$ 计算 $\|\nabla K_t\|_{L^1}$：
  
$$
\int_{\mathbb{R}^n} |\nabla K_t(x)|\,\mathrm{d} x
    = \int_{\mathbb{R}^n} \frac{|x|}{2t}\frac{e^{-\frac{|x|^2}{4t}}}{(4\pi t)^{n/2}}\,\mathrm{d} x
    = \frac{1}{\sqrt{t}} \cdot \frac{1}{\pi^{n/2}}\int_{\mathbb{R}^n} |z| e^{-|z|^2}\,\mathrm{d} z
    = C_n t^{-1/2},
$$

  由此立得 $\|\nabla e^{t\Delta} g\|_{L^p(\mathbb{R}^n)} \le C_n t^{-1/2}\|g\|_{L^p(\mathbb{R}^n)}$。

**16.5.** **(a) 压缩 $C_0$-半群。** 显然 $T(0) = I$，$T(t)T(s)f(x) = f(x+t+s) = T(t+s)f(x)$，且 $\|T(t)f\|_\infty = \sup_{x \ge 0}|f(x+t)| \le \|f\|_\infty$（压缩界 $\le 1$）。强连续性：因 $f \in C_0([0, \infty))$ 在无穷远处趋零，易证 $f$ 在 $[0, \infty)$ 上**一致连续**。故对任意 $\varepsilon > 0$ 存在 $\delta > 0$ 使 $0 \le t < \delta \implies \sup_{x \ge 0}|f(x+t) - f(x)| < \varepsilon$，即 $\|T(t)f - f\|_\infty \to 0$。

  **(b) 无穷小生成元与精确定义域。** 若 $f \in D(A)$ 且 $Af = g \in C_0([0, \infty))$，则逐点极限表明 $f$ 处处有右导数 $f'_+(x) = g(x)$；对任意 $x \ge 0$ 积分恒等式 $T(h)f(x) - f(x) = \int_0^h T(s)g(x)\,\mathrm{d} s$（或由连续右导数蕴含经典 $C^1$ 可微）得 $f(x+h) - f(x) = \int_x^{x+h} g(s)\,\mathrm{d} s$，故 $f \in C^1([0, \infty))$ 且 $f' = g \in C_0([0, \infty))$。反之，若 $f \in C^1 \cap C_0$ 且 $f' \in C_0$，则 $f'$ 在 $[0, \infty)$ 上一致连续，由中值定理
  
$$
\begin{aligned}
\left|\frac{f(x+t) - f(x)}{t} - f'(x)\right|
    &= \left|\frac{1}{t}\int_0^t \bigl(f'(x+s) - f'(x)\bigr)\,\mathrm{d} s\right| \\
    &\le \sup_{y \ge 0,\, 0 \le s \le t} |f'(y+s) - f'(y)| \xrightarrow{t \to 0^+} 0,
\end{aligned}
$$

  即一致收敛，故 $f \in D(A)$ 且 $Af = f'$。

  **(c) 显式预解算子与 Hille–Yosida 界。** 对 $\lambda > 0$ 与 $g \in C_0([0, \infty))$，将常微分方程 $\lambda f(x) - f'(x) = g(x)$ 乘以积分因子 $e^{-\lambda x}$ 得 $-\frac{\mathrm{d}}{\mathrm{d} x}(e^{-\lambda x} f(x)) = e^{-\lambda x} g(x)$。在 $[x, +\infty)$ 上积分并利用 $f \in C_0$（故 $\lim_{s\to\infty} e^{-\lambda s} f(s) = 0$），得唯一解
  
$$
\begin{aligned}
f(x) &= \bigl(R(\lambda, A)g\bigr)(x) = \int_x^\infty e^{-\lambda(s - x)} g(s)\,\mathrm{d} s \\
    &= \int_0^\infty e^{-\lambda \tau} g(x + \tau)\,\mathrm{d}\tau.
\end{aligned}
$$

  由控制收敛立知 $f \in C_0([0, \infty))$ 且 $f' = \lambda f - g \in C_0$（即 $f \in D(A)$）。直接估计一致范数：
  
$$
\bigl|(R(\lambda, A)g)(x)\bigr| \le \|g\|_\infty \int_0^\infty e^{-\lambda \tau}\,\mathrm{d}\tau = \frac{1}{\lambda}\|g\|_\infty,
$$

  从而 $\|R(\lambda, A)\|_{\mathcal{B}(X)} \le \lambda^{-1}$，符合定理 16.15。

**16.6.** 下面给出完整的 Python 验证代码：

```python
import numpy as np

def demo_wave_cfl() -> None:
    c, L, nx, steps = 1.0, 2.0, 201, 120
    x = np.linspace(-L, L, nx)
    g = np.exp(-25.0 * (x ** 2))
    # 对比 CFL 数 nu = 0.8, 1.0 (稳定) 与 1.05 (越界发散)
    for nu in [0.8, 1.0, 1.05]:
        u0 = g.copy()
        u1 = u0.copy()
        lap0 = u0[2:] - 2 * u0[1:-1] + u0[:-2]
        u1[1:-1] = u0[1:-1] + 0.5 * (nu ** 2) * lap0
        for _ in range(1, steps):
            u2 = np.zeros_like(u1)
            lap = u1[2:] - 2 * u1[1:-1] + u1[:-2]
            u2[1:-1] = (2 * u1[1:-1] - u0[1:-1]
                        + (nu ** 2) * lap)
            u0, u1 = u1, u2
        m_u = float(np.max(np.abs(u1)))
        print(f"Wave CFL nu={nu:.2f}: max|u|={m_u:.3e}")

def demo_heat_l1_linf() -> None:
    N, Lbox = 2048, 20.0
    x = np.linspace(-Lbox / 2, Lbox / 2, N, endpoint=False)
    dx = Lbox / N
    # 局部方脉冲: 在 t << Lbox**2 时窗内逼近全直线热方程
    g = np.where(np.abs(x) < 0.2, 2.5, 0.0)
    g_l1 = float(np.sum(np.abs(g)) * dx)
    g_bar = float(np.mean(g))
    g_hat = np.fft.rfft(g)
    k2 = (2.0 * np.pi * np.fft.rfftfreq(N, d=dx)) ** 2
    for t in [0.05, 0.20, 0.80]:
        u = np.fft.irfft(g_hat * np.exp(-k2 * t), n=N)
        bound = g_l1 / np.sqrt(4.0 * np.pi * t)
        umax = float(np.max(np.abs(u)))
        print(f"Heat t={t:.2f}: |u|inf={umax:.5f} "
              f"<= {bound:.5f}")
    # 检验大时间 t=50 时周期均值下限对全直线界的偏离
    t_far = 50.0
    u_far = np.fft.irfft(g_hat * np.exp(-k2 * t_far), n=N)
    b_far = g_l1 / np.sqrt(4.0 * np.pi * t_far)
    u_fm = float(np.max(np.abs(u_far)))
    print(f"Far t=50: |u|inf={u_fm:.5f}, "
          f"mean={g_bar:.5f} > {b_far:.5f}")

if __name__ == "__main__":
    demo_wave_cfl()
    demo_heat_l1_linf()
```

  运行结果验证：(a) 1D 波动跳蛙格式在第 1 步启动后再迭代 $119$ 步至精确第 $120$ 步：在 $\nu = 0.80, 1.00$ 下振幅稳定在 $0.311$ 与 $0.500$，而仅将步长越界至 $\nu = 1.05$（数值依赖域窄于物理特征光锥），第 $120$ 步振幅便增至 $4.675 \times 10^{15}$，迅速发散；(b) 在周期区间 $[-10, 10]$ 上，于满足 $t \ll L_{\mathrm{box}}^2 = 400$ 的短中时窗 $t = 0.05, 0.20, 0.80$ 内，边界折返尾项低至 $O(e^{-L_{\mathrm{box}}^2/(16t)}) < 10^{-13}$，FFT 周期解高精逼近全直线热解，实测峰值 $\|u(\cdot, t)\|_\infty$ 依次为 $1.18333, 0.62102, 0.31439$，严格低于全直线理论界 $(4\pi t)^{-1/2}\|g\|_{L^1}$（$1.26280, 0.63140, 0.31570$）并在该时窗内迅速贴合该最优常数；反之，当时间远超扩散特征尺度 $L_{\mathrm{box}}^2/(4\pi) \approx 31.83$（例如 $t = 50$）时，周期热方程受守恒非零均值 $\bar{g} = 0.05005$ 的下限约束，测得峰值 $0.05077$ 反而高于全直线衰减界 $0.03993$，印证周期截断仅在 $t \ll L_{\mathrm{box}}^2$ 时窗内近似全直线演化。

## 第 17 章

**17.1.** 对无粘 Burgers 方程 $f(u) = \frac{1}{2}u^2$，有 $f''(u) \equiv 1$，由定理 17.1，精确梯度爆破时间为 $T^* = -1 / \inf_{x_0\in\mathbb{R}} u_0'(x_0)$。
  
1. 对 $u_0(x) = (1 + x^2)^{-1}$，求一阶与二阶导数：
    
$$
u_0'(x) = \frac{-2x}{(1 + x^2)^2}, \qquad
      u_0''(x) = \frac{6x^2 - 2}{(1 + x^2)^3}.
$$

    临界点为 $x = \pm 1/\sqrt{3}$。当 $x > 0$ 时 $u_0'(x) < 0$ 且 $\lim_{x\to\infty} u_0'(x) = 0$，故 $u_0'$ 在 $x_0^* = \frac{1}{\sqrt{3}}$ 处取到唯一全局极小值：
    
$$
u_0'\!\left(\frac{1}{\sqrt{3}}\right) = \frac{-2/\sqrt{3}}{(4/3)^2} = -\frac{3\sqrt{3}}{8}.
$$

    由此得精确梯度爆破时刻 $T^* = \frac{8}{3\sqrt{3}} = \frac{8\sqrt{3}}{9}$，对应特征线出发位置 $x_0^* = \frac{1}{\sqrt{3}}$，此后形成激波。
2. 对 $u_0(x) = -\arctan x$，一阶导数 $u_0'(x) = -(1 + x^2)^{-1}$ 显然在 $x_0^* = 0$ 处达到全局极小值 $-1$，故 $T^* = 1$，梯度率先在从 $x_0^* = 0$ 出发的特征线上爆破，解自 $t > 1$ 起演化出间断激波。

**17.2.** **第一步：写出唯一 Kruzhkov 熵解。**
  
- 若 $u_L > u_R$（压缩激波）：特征速度 $f'(u_L) = u_L > s \coloneqq \frac{u_L + u_R}{2} > u_R = f'(u_R)$ 满足 Lax 熵条件，唯一熵解为行进激波
    
$$
u(x, t) = u_L\,\mathbf{1}_{x < st} + u_R\,\mathbf{1}_{x > st}, \qquad s = \frac{u_L + u_R}{2}.
$$
- 若 $u_L \le u_R$（中心稀疏波）：唯一熵解为连续分段光滑函数
    
$$
u(x, t) =
      \begin{cases}
        u_L, & x \le u_L t, \\
        x / t, & u_L t < x < u_R t, \\
        u_R, & x \ge u_R t.
      \end{cases}
$$

  **第二步：计算二次熵 $\eta(u) = \frac{1}{2}u^2$、$q(u) = \frac{1}{3}u^3$ 的分布熵产生率。**
  在激波情形 $u_L > u_R$ 下，任取非负 $\varphi \in C_c^\infty(\mathbb{R} \times (0, \infty))$。如同定理 17.3 在左右常值区域 $\Omega_L = \{x < st\}$ 与 $\Omega_R = \{x > st\}$ 应用散度定理（两侧 $\eta_t + q_x = 0$）：
  
$$
\begin{aligned}
\langle \partial_t \eta(u) + \partial_x q(u),\, \varphi \rangle
    &= -\iint_{\mathbb{R}\times(0,\infty)} \bigl(\eta(u)\varphi_t + q(u)\varphi_x\bigr)\,\mathrm{d} x\,\mathrm{d} t \\
    &= \int_0^\infty \Bigl(\bigl(q(u_R) - q(u_L)\bigr) - s\bigl(\eta(u_R) - \eta(u_L)\bigr)\Bigr)\varphi(st, t)\,\mathrm{d} t.
\end{aligned}
$$

  将 $s = \frac{u_L + u_R}{2}$、$[\eta] = \frac{1}{2}(u_R^2 - u_L^2)$ 与 $[q] = \frac{1}{3}(u_R^3 - u_L^3)$ 代入括号：
  
$$
\begin{aligned}
[q] - s[\eta]
    &= (u_R - u_L)\left(\frac{u_R^2 + u_R u_L + u_L^2}{3} - \frac{(u_R + u_L)^2}{4}\right) \\
    &= \frac{(u_R - u_L)^3}{12} = -\frac{(u_L - u_R)^3}{12} < 0.
\end{aligned}
$$

  因此在分布意义下精确成立 $\partial_t\eta(u) + \partial_x q(u) = -\frac{1}{12}(u_L - u_R)^3\,\delta(x - st) < 0$（激波严格耗散动能）。而在稀疏波情形 $u_L \le u_R$ 下，$u$ 连续且分段 $C^1$，跨过扇形边界 $x = u_L t, u_R t$ 无跳跃项，且各分片内逐点有 $\eta(u)_t + q(u)_x = u(u_t + u u_x) = 0$，故分布熵产生率恒为零。

**17.3.** **(a) 证明 $u_1(x) = 1 - |x|$ 是 $|u'| - 1 = 0$ 的粘性解。**
  在 $x_0 \in (-1, 1) \setminus \{0\}$ 处，$u_1$ 光滑且 $|u_1'(x_0)| = 1$；任何在此处与 $u_1$ 相切的 $C^1$ 测试函数 $\varphi$ 均满足 $\varphi'(x_0) = u_1'(x_0) = \pm 1$，从而 $|\varphi'(x_0)| - 1 = 0$，同时满足子解与超解不等式。
  关键检验折角点 $x_0 = 0$：
  
- *粘性子解*：设 $\varphi \in C^1(-1, 1)$ 使 $u_1 - \varphi$ 在 $0$ 取局部极大值，即在 $0$ 附近恒有 $1 - |x| - \varphi(x) \le 1 - \varphi(0)$，等价于 $\varphi(x) - \varphi(0) \ge -|x|$。分别取 $x \to 0^+$ 与 $x \to 0^-$ 除以 $x$ 得
    
$$
\varphi'(0) = \lim_{x\to 0^+}\frac{\varphi(x) - \varphi(0)}{x} \ge -1, \qquad
      \varphi'(0) = \lim_{x\to 0^-}\frac{\varphi(x) - \varphi(0)}{x} \le +1.
$$

    于是 $|\varphi'(0)| \le 1$，即 $|\varphi'(0)| - 1 \le 0$，粘性子解条件成立。
- *粘性超解*：若存在 $\varphi \in C^1$ 使 $u_1 - \varphi$ 在 $0$ 取局部极小值，则 $\varphi(x) - \varphi(0) \le -|x|$，同理推得 $\varphi'(0) \le -1$（由 $x \to 0^+$）且 $\varphi'(0) \ge +1$（由 $x \to 0^-$），矛盾。因此不存在从下方相切于 $u_1$ 的 $C^1$ 函数，超解条件在 $x_0 = 0$ 处空真成立。

  **(b) 检验 $u_2(x) = |x| - 1$。**
  在 $x_0 \neq 0$ 处同理满足方程；在 $x_0 = 0$ 处，由对称论证不存在使 $u_2 - \varphi$ 取局部极大值的 $C^1$ 函数（迫使 $+1 \le \varphi'(0) \le -1$ 矛盾），故 $u_2$ 确为粘性子解。但取常值测试函数 $\varphi(x) \equiv -1 \in C^1$，则 $u_2(x) - \varphi(x) = |x|$ 在 $x_0 = 0$ 取严格局部极小值，而 $|\varphi'(0)| - 1 = 0 - 1 = -1 < 0$，违反粘性超解要求 $\ge 0$。故 $u_2$ 不是粘性解。

**17.4.** **(a) 直接验证 Hopf–Lax 半群性质。**
  先证关于任意向量 $a, b \in \mathbb{R}^n$ 与正数 $s, t > 0$ 的初等凸性恒等式：
  
$$
\frac{|a|^2}{s} + \frac{|b|^2}{t} - \frac{|a + b|^2}{t + s}
    = \frac{|t a - s b|^2}{s t (t + s)} \ge 0,
$$

  且等号成立当且仅当 $t a = s b$。
  
- 任取 $z, y \in \mathbb{R}^n$，令 $a = x - z,\; b = z - y$，得
    
$$
u(x, t + s) \le g(y) + \frac{|x - y|^2}{2(t + s)} \le g(y) + \frac{|z - y|^2}{2t} + \frac{|x - z|^2}{2s}.
$$

    先对 $y$ 取下确界得 $u(x, t + s) \le u(z, t) + \frac{|x - z|^2}{2s}$，再对 $z$ 取下确界即证 $u(x, t+s) \le \inf_z\{u(z, t) + \frac{|x-z|^2}{2s}\}$。
- 反之，任取 $y \in \mathbb{R}^n$，选定分点 $z_* \coloneqq \frac{t x + s y}{t + s}$，此时 $t(x - z_*) = s(z_* - y)$，上述恒等式精确取等。于是
    
$$
\begin{aligned}
\inf_{z\in\mathbb{R}^n}\left\{u(z, t) + \frac{|x - z|^2}{2s}\right\}
      &\le u(z_*, t) + \frac{|x - z_*|^2}{2s} \\
      &\le g(y) + \frac{|z_* - y|^2}{2t} + \frac{|x - z_*|^2}{2s} \\
      &= g(y) + \frac{|x - y|^2}{2(t + s)}.
\end{aligned}
$$

    对 $y \in \mathbb{R}^n$ 取下确界即得反向不等式，半群性质证毕。

  **(b) 计算 $g(x) = |x|$ 的粘性解并验证 Burgers 稀疏波。**
  固定 $x \in \mathbb{R},\, t > 0$，极小化 $h(y) \coloneqq |y| + \frac{(x - y)^2}{2t}$：
  
- 当 $x > t$ 时，$h'(y) = 1 - \frac{x-y}{t}$ 在 $y = x - t > 0$ 处为零（且 $y < 0$ 时 $h' < 0$），故全局极小点 $y_* = x - t$，得 $u(x, t) = (x - t) + \frac{t^2}{2t} = x - \frac{t}{2}$；
- 当 $x < -t$ 时，对称地在 $y_* = x + t < 0$ 取极小值，得 $u(x, t) = -x - \frac{t}{2}$；
- 当 $|x| \le t$ 时，$y > 0$ 恒有 $h'(y) > 0$，$y < 0$ 恒有 $h'(y) < 0$，故唯一极小点为 $y_* = 0$，得 $u(x, t) = \frac{x^2}{2t}$。

  对 $u(x, t)$ 关于 $x$ 求导得 $u_x(x, t) = -1$（$x \le -t$）、$x / t$（$|x| < t$）、$+1$（$x \ge t$），恰好是无粘 Burgers 方程对初值 $g'(x) = \operatorname{sgn}(x)$ 的唯一物理中心稀疏波。

**17.5.** **(a) 推导维里恒等式。**
  由 $i u_t = -\Delta u - |u|^2 u$，得 $u_t = i\Delta u + i|u|^2 u$。先算密度演化律：
  
$$
\partial_t(|u|^2) = 2\operatorname{Re}(\overline{u}\, u_t) = 2\operatorname{Re}\bigl(i\overline{u}\Delta u + i|u|^4\bigr) = -2\operatorname{Im}(\overline{u}\Delta u) = -2\nabla\cdot\operatorname{Im}(\overline{u}\nabla u).
$$

  乘以 $|x|^2$ 并对全空间分部积分（$u \in \mathcal{S}(\mathbb{R}^n)$ 保证边界项为零）：
  
$$
V'(t) = -2\int_{\mathbb{R}^n} |x|^2\,\nabla\cdot\operatorname{Im}(\overline{u}\nabla u)\,\mathrm{d} x
    = 4\operatorname{Im}\int_{\mathbb{R}^n} (x \cdot \nabla u)\,\overline{u}\,\mathrm{d} x \eqqcolon 4 M(t).
$$

  再对 $M(t)$ 求导，并对含 $\nabla u_t$ 的第二项分部积分（$\partial_j(x_j \overline{u}) = n\overline{u} + x\cdot\nabla\overline{u}$）：
  
$$
\begin{aligned}
M'(t) &= \operatorname{Im}\int_{\mathbb{R}^n} \bigl(\overline{u}_t (x\cdot\nabla u) + \overline{u}(x\cdot\nabla u_t)\bigr)\,\mathrm{d} x \\
    &= \operatorname{Im}\int_{\mathbb{R}^n} \bigl(\overline{u}_t (x\cdot\nabla u) - (x\cdot\nabla\overline{u}) u_t - n\,\overline{u}\, u_t\bigr)\,\mathrm{d} x \\
    &= \operatorname{Im}\int_{\mathbb{R}^n} \bigl(-2(x\cdot\nabla\overline{u}) u_t - n\,\overline{u}\, u_t\bigr)\,\mathrm{d} x,
\end{aligned}
$$

  其中利用了 $\operatorname{Im}(\bar{z}) = -\operatorname{Im}(z)$ 将前两项合并。代入 $u_t = i(\Delta u + |u|^2 u)$ 得
  
$$
M'(t) = -2\operatorname{Re}\int_{\mathbb{R}^n}(x\cdot\nabla\overline{u})(\Delta u + |u|^2 u)\,\mathrm{d} x
            - n\operatorname{Re}\int_{\mathbb{R}^n}\overline{u}(\Delta u + |u|^2 u)\,\mathrm{d} x.
$$

  分别化简线性（$\Delta u$）与非线性（$|u|^2 u$）两部分（采用爱因斯坦求和约定）：
  
- 线性部分：$-n\operatorname{Re}\int \overline{u}\Delta u = n\int|\nabla u|^2$；另对 $-2\operatorname{Re}\int x_j (\partial_j\overline{u})\partial_k^2 u$ 关于 $x_k$ 分部积分得
    
$$
2\operatorname{Re}\int \partial_k(x_j\partial_j\overline{u})\partial_k u = 2\int |\nabla u|^2 + \int x_j\,\partial_j(|\nabla u|^2) = (2 - n)\int |\nabla u|^2.
$$

    两项相加恰消去 $n$，净得 $2\int_{\mathbb{R}^n} |\nabla u|^2\,\mathrm{d} x$。
- 非线性部分：$-n\int |u|^4$ 加上 $-2\operatorname{Re}\int x_j (\partial_j\overline{u})|u|^2 u = -\frac{1}{2}\int x_j\,\partial_j(|u|^4) = \frac{n}{2}\int |u|^4$，净得 $-\frac{n}{2}\int_{\mathbb{R}^n} |u|^4\,\mathrm{d} x$。

  将 $M'(t)$ 乘以 $4$，并结合 $E[u] = \frac{1}{2}\int|\nabla u|^2 - \frac{1}{4}\int|u|^4$，立即得出
  
$$
V''(t) = 8\int_{\mathbb{R}^n}|\nabla u|^2\,\mathrm{d} x - 2n\int_{\mathbb{R}^n}|u|^4\,\mathrm{d} x = 16\,E[u] - 2(n - 2)\int_{\mathbb{R}^n}|u|^4\,\mathrm{d} x.
$$

  **(b) 证明 Glassey 有限时间爆破定理。**
  反证假设存在全局速降解 $u \in C^1([0, \infty); \mathcal{S}(\mathbb{R}^n))$。由于能量守恒 $E[u(t)] \equiv E[u_0] < 0$ 且 $n \ge 2$，由 (a) 立得对一切 $t \ge 0$ 有
  
$$
V''(t) \le 16\,E[u_0] < 0.
$$

  对时间两次积分得 $V(t) \le V(0) + V'(0)\,t + 8\,E[u_0]\,t^2$。由于二次项系数 $8 E[u_0] < 0$，存在有限时刻 $T_1 > 0$ 使右端严格小于零，与非负定义 $V(t) = \int |x|^2 |u(x,t)|^2\,\mathrm{d} x \ge 0$ 矛盾。故光滑解必在有限时间内爆破。

**17.6.** 下面给出完整的自包含 Python 验证脚本：

```python
import numpy as np

def demo_kruzhkov_contraction() -> None:
    N = 400
    dx = 2.0 / N
    x = np.linspace(-1.0, 1.0, N, endpoint=False) + 0.5 * dx
    u = -np.sin(np.pi * x)
    v = -np.sin(np.pi * x) + 0.25 * np.sin(2.0 * np.pi * x)
    d0 = float(np.sum(np.abs(u - v)) * dx)
    # Tu* = 1/pi (~0.3183), Tv* = 4/(3*pi) (~0.4244)
    T, t = 0.6, 0.0
    while t < T - 1e-12:
        amax = max(float(np.max(np.abs(u))),
                   float(np.max(np.abs(v))))
        dt = min(0.45 * dx / max(amax, 1e-6), T - t)
        def godunov_step(w: np.ndarray) -> np.ndarray:
            wR = np.roll(w, -1)
            pos = np.maximum(w, 0.0) ** 2
            neg = np.minimum(wR, 0.0) ** 2
            F = 0.5 * np.maximum(pos, neg)
            return w - (dt / dx) * (F - np.roll(F, 1))
        u, v = godunov_step(u), godunov_step(v)
        t += dt
    dT = float(np.sum(np.abs(u - v)) * dx)
    print(f"Kruzhkov L1: d0={d0:.5f}, dT={dT:.5f} "
          f"(ratio={dT/d0:.3f})")

def demo_two_soliton_collision() -> None:
    N, L = 512, 40.0
    dx = L / N
    x = np.linspace(-L / 2.0, L / 2.0, N, endpoint=False)
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    # 两孤子以速度 +2 与 -2 相向运动, t=2.5 附近弹性碰撞
    s2 = np.sqrt(2.0)
    u = ((s2 / np.cosh(x + 5.0)) * np.exp(1j * x)
         + (s2 / np.cosh(x - 5.0)) * np.exp(-1j * x))
    def invariants(w: np.ndarray):
        M = float(np.sum(np.abs(w) ** 2) * dx)
        wx = np.fft.ifft(1j * k * np.fft.fft(w))
        kin = 0.5 * np.abs(wx) ** 2
        pot = 0.25 * np.abs(w) ** 4
        return M, float(np.sum(kin - pot) * dx)
    M0, E0 = invariants(u)
    dt, steps = 0.005, 1000
    lin = np.exp(-1j * (k ** 2) * dt)
    max_dM, max_dE, t_dE = 0.0, 0.0, 0.0
    for step in range(1, steps + 1):
        u *= np.exp(0.5j * (np.abs(u) ** 2) * dt)
        u = np.fft.ifft(np.fft.fft(u) * lin)
        u *= np.exp(0.5j * (np.abs(u) ** 2) * dt)
        Ms, Es = invariants(u)
        max_dM = max(max_dM, abs(Ms - M0))
        if abs(Es - E0) > max_dE:
            max_dE = abs(Es - E0)
            t_dE = step * dt
    M1, E1 = invariants(u)
    peak = float(np.max(np.abs(u)))
    print(f"End T=5: dM={abs(M1-M0):.2e}, "
          f"dE={abs(E1-E0):.2e}")
    print(f"Max: dM={max_dM:.2e}, dE={max_dE:.3e} "
          f"(t={t_dE:.3f}), peak={peak:.4f}")

if __name__ == "__main__":
    demo_kruzhkov_contraction()
    demo_two_soliton_collision()
```

  运行结果验证：(a) 两组初值各自的梯度爆破时刻分别为 $T^*_u = 1/\pi \approx 0.3183$ 与 $T^*_v = 4/(3\pi) \approx 0.4244$；演进至同时越过二者的 $T = 0.6$ 后，Godunov 格式中变号扰动的 $L^1$ 距离由 $0.31832$ 严格收缩至 $0.13882$（缩减约 $56\%$），直观验证了激波吸收特征信息带来的 $L^1$ 耗散；(b) 两支 NLS 孤子于 $t = 2.5$ 附近穿越彼此后保持各自峰值 $\sqrt{2} \approx 1.4142$，无论全程最大偏差还是首末偏差，质量漂移均维持在 $1.69 \times 10^{-12}$；对于哈密顿能量，首末差 $|E(5) - E(0)| = 3.51 \times 10^{-9}$，而逐时刻监测显示演化全程的最大能量偏差达 $1.244 \times 10^{-3}$（出现在 $t = 2.325$ 孤子强烈重叠的碰撞瞬间），将时间步长减半并迭代 $2000$ 步，最大能量偏差降至 $3.117\times10^{-4}$，与 Strang 分裂的二阶精度吻合。

## 第 18 章

**18.1.** **(a) 左量子化的非自伴性。**
  对任意 $u, v \in \mathcal{S}(\mathbb{R}^n)$，由 $D_{x_j} = \frac{1}{2\pi i}\partial_{x_j}$ 与分部积分计算 $L^2$ 内积：
  
$$
\begin{aligned}
\langle x_j D_{x_j} u,\, v \rangle_{L^2}
    &= \int_{\mathbb{R}^n} \overline{x_j D_{x_j} u(x)}\,v(x)\,\mathrm{d} x
    = \int_{\mathbb{R}^n} \left(-\frac{1}{2\pi i}\partial_{x_j}\overline{u(x)}\right) x_j v(x)\,\mathrm{d} x \\
    &= \int_{\mathbb{R}^n} \overline{u(x)}\,\frac{1}{2\pi i}\partial_{x_j}\bigl(x_j v(x)\bigr)\,\mathrm{d} x
    = \bigl\langle u,\, D_{x_j}(x_j v) \bigr\rangle_{L^2}.
\end{aligned}
$$

  于是 $\operatorname{Op}(x_j\xi_j)^* v = D_{x_j}(x_j v) = x_j D_{x_j} v + \frac{1}{2\pi i} v \neq \operatorname{Op}(x_j\xi_j) v$。尽管 $x_j\xi_j$ 随 $x_j$ 增长而不属全域一致符号类 $S^1$，但作为多项式增长符号，该直接计算结果仍与定理 18.4(1) 的有限项形式伴随展开 $a^* = x_j\xi_j + \partial_{\xi_j} D_{x_j}(x_j\xi_j) = x_j\xi_j + \frac{1}{2\pi i}$ 完全一致。

  **(b) Weyl 量子化的对称性。**
  直接展开定义式 (18.3) 中 $a(\frac{x+y}{2}, \xi) = \frac{1}{2}x_j \xi_j + \frac{1}{2}y_j \xi_j$：
  
$$
\begin{aligned}
\operatorname{Op}^w(x_j\xi_j) u(x)
    &= \frac{1}{2} x_j \iint e^{2\pi i(x-y)\cdot\xi}\xi_j u(y)\,\mathrm{d} y\,\mathrm{d}\xi
     + \frac{1}{2}\iint e^{2\pi i(x-y)\cdot\xi}\xi_j \bigl(y_j u(y)\bigr)\,\mathrm{d} y\,\mathrm{d}\xi \\
    &= \frac{1}{2}\bigl(x_j D_{x_j} u(x) + D_{x_j}(x_j u)(x)\bigr).
\end{aligned}
$$

  由 (a) 知 $(x_j D_{x_j})^* = D_{x_j} x_j$ 与 $(D_{x_j} x_j)^* = x_j D_{x_j}$，故 $\bigl(\operatorname{Op}^w(x_j\xi_j)\bigr)^* = \frac{1}{2}(D_{x_j} x_j + x_j D_{x_j}) = \operatorname{Op}^w(x_j\xi_j)$，严格形式自伴。

**18.2.** 1. $u_1(x_1, x_2) = \delta(x_1)$ 是光滑超曲面（直线）$\Sigma_1 = \{x_1 = 0\}$ 上的面测度。由例 18.12(4)，其波前集为 $\Sigma_1$ 的非零余法丛：
    
$$
\operatorname{WF}\bigl(\delta(x_1)\bigr) = \bigl\{(0, x_2;\, \xi_1, 0) \;\big|\; x_2 \in \mathbb{R},\; \xi_1 \neq 0\bigr\}.
$$
2. 同理，$\operatorname{WF}(\delta(x_2)) = \{(x_1, 0;\, 0, \xi_2) \mid x_1 \in \mathbb{R},\; \xi_2 \neq 0\}$。两者的空间投影仅在原点 $(0, 0)$ 相交；而在原点处，任意 $(\xi_1, 0) \in \operatorname{WF}_0(\delta(x_1))$ 与 $(0, \xi_2) \in \operatorname{WF}_0(\delta(x_2))$ 之和 $(\xi_1, \xi_2)$ 必非零（因 $\xi_1 \neq 0$ 且 $\xi_2 \neq 0$）。从而满足 Hörmander 乘法准则（定理 18.13），乘积 $u_2 = \delta(x_1)\cdot\delta(x_2) = \delta_{(0,0)}$ 合法，且由定理 18.13（及例 18.12(1)）得出
    
$$
\operatorname{WF}\bigl(\delta_{(0,0)}\bigr) = \bigl\{(0, 0;\, \xi_1, \xi_2) \;\big|\; (\xi_1, \xi_2) \neq (0, 0)\bigr\}.
$$
3. $u_3 = \mathbf{1}_{B_1(0)}$ 在单位圆周 $S^1 = \{|x| = 1\}$ 以外局部常值光滑，故 $\operatorname{sing\,supp}(u_3) = S^1$。在任意边界点 $x_0 \in S^1$ 附近，局部光滑微分同胚（如极坐标 $(r, \theta) \mapsto (1 - r, \theta)$）把 $B_1(0)$ 映为半空间 $\{y_1 > 0\}$，$u_3$ 拉回为阶跃函数 $H(y_1)$。因余法丛在微分同胚余切拉回下保持不变，而 $S^1$ 在点 $x$ 处的法向量恰为径向向量 $\lambda x$（$\lambda \neq 0$），故
    
$$
\operatorname{WF}\bigl(\mathbf{1}_{B_1(0)}\bigr) = N^* S^1 \setminus 0 = \bigl\{(x,\, \lambda x) \;\big|\; x \in S^1,\; \lambda \in \mathbb{R} \setminus \{0\}\bigr\}.
$$

**18.3.** 记主符号 $a_2(\xi) \coloneqq 4\pi^2|\xi|^2 \in S^2$ 与零阶势项 $a_0(x) \coloneqq V(x) \in S^0$，则 $a(x, \xi) = a_2(\xi) + a_0(x)$。关键观察：$a_2(\xi)$ 与 $x$ 无关，故对一切 $|\alpha| \ge 1$ 均有 $D_x^\alpha a = D_x^\alpha V \in S^0$。

  取光滑截断 $\psi(\xi) \in C^\infty(\mathbb{R}^n)$ 使 $|\xi| \le \frac{1}{2}$ 时 $\psi = 0$、$|\xi| \ge 1$ 时 $\psi = 1$。在高频区 $|\xi| \ge 1$ 上，按 Kohn–Nirenberg 复合展开 (18.5) 逐阶匹配 $(b_0 + b_1 + b_2) \# a \equiv 1 \pmod{S^{-3}}$：
  
1. **零阶项（$S^0$）**：$b_0 a_2 = 1$，立得
    
$$
b_0(x, \xi) = \frac{\psi(\xi)}{4\pi^2|\xi|^2} \in S^{-2}.
$$
2. **负一阶项（$S^{-1}$）**：检查 $b_0 \# a - 1$ 的余项，展开为
    
$$
b_0 \# a - 1 = \underbrace{b_0 V}_{\in S^{-2}} + \underbrace{\sum_{j=1}^n (\partial_{\xi_j} b_0)(D_{x_j} V)}_{\in S^{-3}} + \cdots \in S^{-2} \qquad (|\xi| \ge 1).
$$

    因不存在任何 $S^{-1} \setminus S^{-2}$ 阶误差项，故 $b_1 a_2 = 0$，即
    
$$
b_1(x, \xi) \equiv 0 \in S^{-3}.
$$
3. **负二阶项（$S^{-2}$）**：令 $b_2 a_2 + b_0 V = 0$，立得
    
$$
b_2(x, \xi) = -\frac{\psi(\xi)\, V(x)}{16\pi^4|\xi|^4} \in S^{-4}.
$$

  回代检验复合残差（在 $|\xi| \ge 1$ 上）：
  
$$
\begin{aligned}
(b_0 + b_1 + b_2) \# a - 1
    &\sim \sum_{j=1}^n (\partial_{\xi_j} b_0)(D_{x_j} V) + b_2 V \\
    &\quad + \sum_{|\alpha|\ge 2}\frac{1}{\alpha!}(\partial_\xi^\alpha b_0)(D_x^\alpha V)
           + \sum_{|\alpha|\ge 1}\frac{1}{\alpha!}(\partial_\xi^\alpha b_2)(D_x^\alpha V),
\end{aligned}
$$

  其中首项属 $S^{-3}$，其余各项皆属 $S^{-4}$ 或更低阶，故满足 $(b_0 + b_1 + b_2) \# a - 1 \in S^{-3}$。（注：若继续求 $b_3 \in S^{-5}$，则由 $b_3 a_2 + \sum_j (\partial_{\xi_j} b_0)(D_{x_j} V) = 0$ 得出 $b_3(x, \xi) = \frac{\psi(\xi)\,\xi\cdot\nabla V(x)}{16\pi^5 i\,|\xi|^6}$。）

**18.4.** **(a) 两条边缘恒等式。**
  记 $F(x, v) \coloneqq u(x + \frac{v}{2})\overline{u(x - \frac{v}{2})} \in \mathcal{S}(\mathbb{R}^2)$，则 $W_u(x, \xi) = (\mathcal{F}_v F)(x, \xi)$。
  
- 固定 $x$，对 $\xi$ 积分即是在 $v = 0$ 处应用 Fourier 逆转公式：
    
$$
\int_\mathbb{R} W_u(x, \xi)\,\mathrm{d}\xi = \int_\mathbb{R} e^{2\pi i \cdot 0 \cdot \xi} (\mathcal{F}_v F)(x, \xi)\,\mathrm{d}\xi = F(x, 0) = |u(x)|^2.
$$
- 固定 $\xi$，对 $x$ 积分并作保面积线性换元 $r = x + \frac{v}{2},\; s = x - \frac{v}{2}$（$v = r - s$，Jacobian 行列式 $|\det\frac{\partial(x,v)}{\partial(r,s)}| = 1$）：
    
$$
\begin{aligned}
\int_\mathbb{R} W_u(x, \xi)\,\mathrm{d} x
      &= \iint_{\mathbb{R}^2} e^{-2\pi i(r - s)\xi} u(r)\overline{u(s)}\,\mathrm{d} r\,\mathrm{d} s \\
      &= \left(\int_\mathbb{R} e^{-2\pi i r\xi} u(r)\,\mathrm{d} r\right)
         \overline{\left(\int_\mathbb{R} e^{-2\pi i s\xi} u(s)\,\mathrm{d} s\right)}
       = |\widehat{u}(\xi)|^2.
\end{aligned}
$$

  **(b) 谐振子 Wigner 分布的精确 Liouville 输运方程。**
  方程化为 $u_t = \frac{i}{2} u_{xx} - \frac{i}{2} x^2 u$ 与 $\overline{u}_t = -\frac{i}{2}\overline{u}_{xx} + \frac{i}{2} x^2 \overline{u}$。记 $u_\pm \coloneqq u(x \pm \frac{v}{2}, t)$，求 $\partial_t F(x, v, t)$：
  
$$
\partial_t F = \underbrace{\frac{i}{2}\bigl(u''_+ \overline{u_-} - u_+ \overline{u''_-}\bigr)}_{\text{动能项}}
                 \underbrace{-\frac{i}{2}\left[\left(x + \frac{v}{2}\right)^2 - \left(x - \frac{v}{2}\right)^2\right] F}_{\text{势能项}}.
$$

  直接展开混合偏导验证 $\partial_x\partial_v F = \frac{1}{2}(u''_+\overline{u_-} - u_+\overline{u''_-})$，故动能项恰等于 $i\,\partial_x\partial_v F$；势能项中平方差化简为 $2 x v$，故势能项等于 $-i x v F$（因为势能为二次多项式，高阶奇数次 $v^3, v^5, \dots$ 均消失）。两边乘 $e^{-2\pi i v\xi}$ 对 $v$ 积分：
  
- 动能项分部积分：$i\,\partial_x \int_\mathbb{R} e^{-2\pi i v\xi} \partial_v F\,\mathrm{d} v = i\,\partial_x \int_\mathbb{R} (2\pi i\xi) e^{-2\pi i v\xi} F\,\mathrm{d} v = -2\pi\xi\,\partial_x W_u$；
- 势能项利用 $v e^{-2\pi i v\xi} = -\frac{1}{2\pi i}\partial_\xi(e^{-2\pi i v\xi})$：
    
$$
\int_\mathbb{R} e^{-2\pi i v\xi}(-i x v F)\,\mathrm{d} v = \frac{i x}{2\pi i}\partial_\xi \int_\mathbb{R} e^{-2\pi i v\xi} F\,\mathrm{d} v = \frac{x}{2\pi}\partial_\xi W_u.
$$

  移项即得精确经典 Liouville 方程 $\partial_t W_u + 2\pi\xi\,\partial_x W_u - \frac{x}{2\pi}\partial_\xi W_u = 0$。

**18.5.** **(a) anti-Wick 量子化的严格非负性。**
  在定义中令 $v = u$，因 $a(q, p) \ge 0$ 与 $|\langle u, \phi_{q,p}^h\rangle_{L^2}|^2 \ge 0$ 处处非负，立得
  
$$
\bigl\langle \operatorname{Op}_h^{\mathrm{AW}}(a) u,\, u\bigr\rangle_{L^2}
    = h^{-n}\iint_{\mathbb{R}^{2n}} a(q, p)\,\bigl|\langle u, \phi_{q,p}^h\rangle_{L^2}\bigr|^2\,\mathrm{d} q\,\mathrm{d} p \ge 0.
$$

  **(b) 验证 $\operatorname{Op}_h^{\mathrm{AW}}(a) = \operatorname{Op}_h^w(a * G_h)$。**
  引入半经典 Wigner 分布 $W_u^h(X, \eta) \coloneqq h^{-n}\int_{\mathbb{R}^n} e^{-\frac{2\pi i}{h}v\cdot\eta} u(X + \frac{v}{2})\overline{u(X - \frac{v}{2})}\,\mathrm{d} v$。如同换元 $X = \frac{x+y}{2},\; v = y - x$，有精确对偶 $\langle u,\operatorname{Op}_h^w(b) u\rangle_{L^2} = \iint b(X, \eta) W_u^h(X, \eta)\,\mathrm{d} X\,\mathrm{d}\eta$ 及 **Moyal 正交恒等式**：
  
$$
\iint_{\mathbb{R}^{2n}} W_u^h(X, \eta)\, W_w^h(X, \eta)\,\mathrm{d} X\,\mathrm{d}\eta = h^{-n}\bigl|\langle u, w\rangle_{L^2}\bigr|^2.
$$

  （证明：对 $\eta$ 积分出 $h^n\delta(v_1 + v_2)$，再作保体积换元 $r = X + v_1/2,\; s = X - v_1/2$ 即得。）

  现计算相干态 $w = \phi_{q,p}^h$ 的半经典 Wigner 分布。注意到
  
$$
\phi_{q,p}^h\!\left(X + \frac{v}{2}\right)\overline{\phi_{q,p}^h\!\left(X - \frac{v}{2}\right)}
    = \left(\frac{2}{h}\right)^{n/2} \exp\!\left(-\frac{2\pi}{h}|X - q|^2 - \frac{\pi}{2h}|v|^2 + \frac{2\pi i}{h}v\cdot p\right).
$$

  乘以 $h^{-n} e^{-\frac{2\pi i}{h}v\cdot\eta}$ 对 $v \in \mathbb{R}^n$ 做高斯积分（由 $\int_{\mathbb{R}^n} e^{-\pi\alpha|v|^2 - 2\pi i v\cdot\zeta}\,\mathrm{d} v = \alpha^{-n/2} e^{-\pi|\zeta|^2/\alpha}$，取 $\alpha = \frac{1}{2h}$、$\zeta = \frac{\eta - p}{h}$）：
  
$$
W_{\phi_{q,p}^h}^h(X, \eta)
    = h^{-n}\left(\frac{2}{h}\right)^{n/2}(2h)^{n/2} \exp\!\left(-\frac{2\pi}{h}\bigl(|X - q|^2 + |\eta - p|^2\bigr)\right)
    = G_h(X - q,\, \eta - p).
$$

  将 Moyal 恒等式代入 (a) 并利用 Fubini 换序与 $G_h$ 偶对称性：
  
$$
\begin{aligned}
\bigl\langle \operatorname{Op}_h^{\mathrm{AW}}(a) u,\, u\bigr\rangle_{L^2}
    &= \iint_{\mathbb{R}^{2n}} a(q, p)\!\iint_{\mathbb{R}^{2n}} W_u^h(X, \eta) \\
    &\quad \cdot G_h(X - q, \eta - p)\,\mathrm{d} X\,\mathrm{d}\eta\,\mathrm{d} q\,\mathrm{d} p \\
    &= \iint_{\mathbb{R}^{2n}} (a * G_h)(X, \eta)\, W_u^h(X, \eta)\,\mathrm{d} X\,\mathrm{d}\eta \\
    &= \bigl\langle \operatorname{Op}_h^w(a * G_h) u,\, u\bigr\rangle_{L^2}.
\end{aligned}
$$

  由极化恒等式即证 $\operatorname{Op}_h^{\mathrm{AW}}(a) = \operatorname{Op}_h^w(a * G_h)$。

  **(c) 导出半经典锐 Gå rding 不等式。**
  因为 $\int_{\mathbb{R}^{2n}} G_h(z)\,\mathrm{d} z = 1$ 且 $G_h(-z) = G_h(z)$ 为偶函数，对 $a(Z - z)$（记 $Z = (X, \eta)$）作二阶积分余项 Taylor 展开时一阶奇次项严格积分为零：
  
$$
\begin{aligned}
r_h(Z) &\coloneqq (a * G_h)(Z) - a(Z) \\
    &= \int_{\mathbb{R}^{2n}}\!\int_0^1 (1 - \theta)\bigl\langle D^2 a(Z - \theta z) z, z\bigr\rangle G_h(z)\,\mathrm{d}\theta\,\mathrm{d} z.
\end{aligned}
$$

  令 $z = \sqrt{h}\, w$，因 $G_h(\sqrt{h}\, w)\,\mathrm{d} z = 2^n e^{-2\pi|w|^2}\,\mathrm{d} w$ 与 $h$ 无关，且 $|z|^2 = h|w|^2$，对任意多重指标 $\gamma$ 逐项微分（将导数作用在 $D^2 a$ 上）立得 $h^{-1} r_h$ 在 $S^0_{0,0}$ 中关于 $h \in (0, 1]$ 一致有界。套用半经典 Calderón–Vaillancourt 定理（定理 18.5(1)），存在常数 $C > 0$ 使 $\|\operatorname{Op}_h^w(r_h)\|_{\mathcal{B}(L^2)} \le C h$。最后结合 (a) 与 (b) 得出
  
$$
\begin{aligned}
\bigl\langle \operatorname{Op}_h^w(a) u,\, u\bigr\rangle_{L^2}
    &= \bigl\langle \operatorname{Op}_h^{\mathrm{AW}}(a) u,\, u\bigr\rangle_{L^2}
       - \bigl\langle \operatorname{Op}_h^w(r_h) u,\, u\bigr\rangle_{L^2} \\
    &\ge -C h\,\|u\|_{L^2}^2.
\end{aligned}
$$

**18.6.** 下面给出完整的自包含 Python 验证脚本：

```python
import numpy as np

def demo_quantization_and_poisson() -> None:
    N = 128
    x = np.arange(N) / N
    xi = np.fft.fftfreq(N, d=1.0 / N)
    F_fwd = np.exp(-2j * np.pi * (x[:, None] * xi[None, :])).T / N
    F_inv = np.exp(2j * np.pi * (x[:, None] * xi[None, :]))

    def op_left(fn, h: float) -> np.ndarray:
        return (F_inv * fn(x[:, None], h * xi[None, :])) @ F_fwd

    def op_weyl(fn, h: float) -> np.ndarray:
        xm = 0.5 * (x[:, None] + x[None, :])
        dx_m = x[:, None] - x[None, :]
        K = np.zeros((N, N), dtype=complex)
        for xik in xi:
            K += np.exp(2j * np.pi * dx_m * xik) * fn(xm, h * xik)
        return K / N

    def a_fn(xx, e):
        num = 1.0 + 0.5 * np.cos(4.0 * np.pi * xx)
        return num / np.sqrt(1.0 + e ** 2)

    def b_fn(xx, e):
        return np.sin(4.0 * np.pi * xx) * e / (1.0 + e ** 2)

    def pb_fn(xx, e):
        c4, s4 = np.cos(4.0 * np.pi * xx), np.sin(4.0 * np.pi * xx)
        g2 = 1.0 + e ** 2
        da_de = -(1.0 + 0.5 * c4) * e / (g2 ** 1.5)
        da_dx = -2.0 * np.pi * s4 / np.sqrt(g2)
        db_dx = 4.0 * np.pi * c4 * e / g2
        db_de = s4 * (1.0 - e ** 2) / (g2 ** 2)
        return da_de * db_dx - da_dx * db_de

    AL, AW = op_left(a_fn, 0.1), op_weyl(a_fn, 0.1)
    dl = np.linalg.norm(AL - AL.conj().T, 2)
    dw = np.linalg.norm(AW - AW.conj().T, 2)
    print(f"Hermitian defect: left={dl:.3e}, Weyl={dw:.3e}")
    for h in [0.1, 0.05, 0.025]:
        A, B, PB = op_left(a_fn, h), op_left(b_fn, h), op_left(pb_fn, h)
        # 光滑振荡测试态 (避开 Nyquist 混叠频率边界)
        osc = np.exp(2j * np.pi * int(0.8 / h) * x)
        u = np.exp(np.cos(2.0 * np.pi * x)) * osc
        u /= np.linalg.norm(u)
        comm_u = (2j * np.pi / h) * (A @ (B @ u) - B @ (A @ u))
        err = float(np.linalg.norm(comm_u - PB @ u))
        print(f"h={h:.3f}: err={err:.4e}, err/h={err/h:.3f}")

def demo_wave_four_branches() -> None:
    N, L = 256, 20.0
    dx = L / N
    x = np.linspace(-L / 2.0, L / 2.0, N, endpoint=False)
    xi = np.fft.fftfreq(N, d=dx)
    c, xi0, sig, T = 2.0, 1.5, 0.6, 2.0
    u0 = np.exp(-0.5 * (x / sig) ** 2) * np.cos(2.0 * np.pi * xi0 * x)
    # 精确频域演化 u(x, T) = F-inv(cos(2*pi*c*|xi|*T) * uhat0)
    mult = np.cos(2.0 * np.pi * c * np.abs(xi) * T)
    uT = np.real(np.fft.ifft(np.fft.fft(u0) * mult))
    diff = (x[None, :] - x[:, None] + 0.5 * L) % L - 0.5 * L
    G = np.exp(-0.5 * (diff / 0.7) ** 2)
    spec = np.abs(np.fft.fft(uT[None, :] * G, axis=1) * dx) ** 2
    peaks = []
    for sx, sxi in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
        mask = (sx * x[:, None] > 0) & (sxi * xi[None, :] > 0)
        masked = np.where(mask, spec, -1.0)
        ix, ik = np.unravel_index(np.argmax(masked), spec.shape)
        peaks.append((round(float(x[ix]), 2), round(float(xi[ik]), 2)))
    print(f"Wave T=2 STFT 4 peaks (theory +-4.0, +-1.5): {peaks}")

if __name__ == "__main__":
    demo_quantization_and_poisson()
    demo_wave_four_branches()
```

  运行结果验证：(a) 左量子化矩阵与自身共轭转置的谱范数差为 $3.287 \times 10^{-2}$，而 Weyl 对称量子化矩阵精确自伴（误差 $0.000 \times 10^0$）；在 $h = 0.1, 0.05, 0.025$ 下，交换子与 Poisson 括号算子之差依次为 $1.727 \times 10^{-1}$、$8.573 \times 10^{-2}$、$4.281 \times 10^{-2}$，比值 $\text{err}/h \approx 1.71$ 稳定恒定，验证了 $O(h)$ 一阶半经典展开；(b) 一维波动方程的余弦波包在 $T = 2.0$ 时于 Gabor STFT 相空间中分裂为四支峰值 $(\pm 3.98, \pm 1.50)$，与理论双特征光锥支路 $(\pm 4.00, \pm 1.50)$ 一致。

## 第 19 章

**19.1.** **(a) Koopman 算子的等距性与相关系数表示。**
  因 $T$ 保测（$\mu(T^{-1}A) = \mu(A)$），对任意非负可测函数 $h$，换元公式给出 $\int_X (h\circ T)\,\mathrm{d}\mu = \int_X h\,\mathrm{d}\mu$。取 $h = |f|^2$（$f \in L^2(\mu)$）立得
  
$$
\|U_T f\|_{L^2}^2 = \int_X |f \circ T|^2\,\mathrm{d}\mu = \int_X |f|^2\,\mathrm{d}\mu = \|f\|_{L^2}^2,
$$

  故 $U_T$ 为线性等距算子。因 $\mathbf{1}_B \circ T^n = \mathbf{1}_{T^{-n}B}$，直接计算内积得 $\langle \mathbf{1}_A, U_T^n \mathbf{1}_B \rangle = \int_X \mathbf{1}_A \mathbf{1}_{T^{-n}B}\,\mathrm{d}\mu = \mu(A \cap T^{-n}B)$。

  **(b) 混合层级蕴含与无理旋转反例。**
  若强混合，则 $a_n \coloneqq |\mu(A \cap T^{-n}B) - \mu(A)\mu(B)| \to 0$，由 Cesàro 平均定理知 $\frac{1}{N}\sum_{n=0}^{N-1} a_n \to 0$，即弱混合。若弱混合且 $T^{-1}A = A$，取 $B = A$ 得对一切 $n$ 有 $\mu(A \cap T^{-n}A) = \mu(A)$，于是 $|\mu(A) - \mu(A)^2| = 0$，即 $\mu(A) \in \{0, 1\}$，故 $T$ 遍历。

  对于圆周 $\mathbb{T} = \mathbb{R}/\mathbb{Z}$ 上的无理旋转 $R_\alpha(x) = x + \alpha \pmod{1}$（$\alpha \notin \mathbb{Q}$）：设 $f \in L^2(\mathbb{T})$ 满足 $f \circ R_\alpha = f$，展开 Fourier 级数 $f(x) = \sum_{k\in\mathbb{Z}} \hat{f}(k) e^{2\pi i k x}$，比较系数得 $\hat{f}(k)(e^{2\pi i k\alpha} - 1) = 0$；因 $\alpha \notin \mathbb{Q}$，对一切 $k \neq 0$ 皆有 $e^{2\pi i k\alpha} \neq 1$，故 $\hat{f}(k) = 0$（$k \neq 0$），$f$ 几乎处处为常数，证得 $R_\alpha$ 遍历。然而取非平凡特征函数 $g(x) = e^{2\pi i x} \in L^2_0(\mathbb{T})$（$\int g = 0$），则 $U_{R_\alpha} g = e^{2\pi i \alpha} g$ 具有模 $1$ 的非平凡特征值；亦可直接取 $A = [0, 1/2)$，则 $\mu(A \cap R_\alpha^{-n}A) = \frac{1}{2} - d_{\mathbb{T}}(n\alpha, 0)$，由 $n\alpha \bmod 1$ 的均匀分布性知 Cesàro 平均 $|\mu(A \cap R_\alpha^{-n}A) - \frac{1}{4}| \to \frac{1}{8} > 0$，故 $R_\alpha$ 不弱混合。

**19.2.** **(a) 逃逸半径判准。**
  记 $R \coloneqq \max(|c|, 2)$，假设 $w \coloneqq f^{n_0}(z)$ 满足 $|w| > R$，则存在 $\delta > 0$ 使 $|w| \ge R + \delta \ge 2 + \delta$。利用三角不等式与 $|c| \le R < |w|$：
  
$$
|f(w)| = |w^2 + c| \ge |w|^2 - |c| > |w|^2 - |w| = |w|(|w| - 1) \ge (1 + \delta)|w|.
$$

  归纳可得对一切 $k \ge 0$ 皆有 $|f^{n_0+k}(z)| \ge (1 + \delta)^k |w| \to \infty$。由于开集 $U = \{z \mid |f^{n_0}(z)| > R\}$ 上迭代一致趋于 $\infty$（即在球面度量下局部一致收敛于常映射 $\infty$），族 $\{f^n\}$ 在 $U$ 上正规，故 $z \in F(f)$。

  **(b) 主心形边界。**
  不动点 $z_0$ 满足 $z_0^2 + c = z_0$，其乘子为 $\lambda = f'(z_0) = 2z_0$，故 $z_0 = \lambda/2$。代回不动点方程立得参数与乘子的显式关系：
  
$$
c = z_0 - z_0^2 = \frac{\lambda}{2} - \frac{\lambda^2}{4}.
$$

  该不动点吸引或中性当且仅当 $|\lambda| \le 1$（单位闭圆盘 $\overline{\mathbb{D}}$）。令边界 $\lambda = e^{i\theta}$（$\theta \in [0, 2\pi)$），即得主心形边界曲线 $c(\theta) = \frac{1}{2}e^{i\theta} - \frac{1}{4}e^{2i\theta}$：当 $\theta = 0$ 时 $\lambda = 1$ 得尖点 $c = \frac{1}{4}$；当 $\theta = \pi$ 时 $\lambda = -1$ 得倍周期分岔点 $c = -\frac{3}{4}$。

**19.3.** 先投影到非负坐标上的单边移位。不变测度由有限柱概率决定，故单边不变测度有唯一的平稳双边延拓，熵率和势积分均保持不变。由于 $\phi(\omega) = \log p_{\omega_0}$ 仅依赖首字母，对应的 RPF 转移算子作用为 $(\mathcal{L}_\phi f)(x) = \sum_{a=1}^k e^{\phi(a)} f(ax) = \sum_{a=1}^k p_a f(ax)$。在单字母矩阵化表示下，矩阵元素为 $L_{b, a} = p_a$（行指标为输出、列指标为输入，即秩 $1$ 矩阵 $L = \mathbf{1}\,p^\top$）。因 $p^\top \mathbf{1} = \sum_{i=1}^k p_i = 1$，有 $L\mathbf{1} = \mathbf{1}$ 与 $p^\top L = p^\top$，故唯一主特征值为 $\lambda = 1$，右特征向量 $r = \mathbf{1}$、左特征向量 $\ell = p$。
  
- 拓扑压 $P(\sigma, \phi) = \log\lambda = \log 1 = 0$；
- 平衡态 Markov 转移概率为 $P_{b, a} = \frac{L_{b, a} r_a}{\lambda r_b} = p_a$（各步独立同分布抽样），平稳分布 $\pi_a = \ell_a r_a = p_a$，恰好还原 Bernoulli 乘积测度 $\mu = \prod p_{\omega_n}$！检验其变分等式：$h_\mu(\sigma) + \int \phi\,\mathrm{d}\mu = (-\sum p_i\log p_i) + (\sum p_i\log p_i) = 0 = P(\sigma, \phi)$，由定理 19.7 知 $\mu$ 是唯一平衡态。

  对于常数倍数势 $\beta\phi(\omega) = \beta\log p_{\omega_0}$，转移算子为 $\mathcal{L}_{\beta\phi} f(x) = \sum_{a=1}^k p_a^\beta f(ax)$，作用在常函数 $1$ 上立得特征值 $\lambda(\beta) = \sum_{i=1}^k p_i^\beta$，故拓扑压（自由能）为
  
$$
P(\beta) = \log\!\left(\sum_{i=1}^k p_i^\beta\right).
$$

  对 $\beta$ 求导得 $P'(\beta) = \frac{\sum_{i=1}^k p_i^\beta \log p_i}{\sum_{i=1}^k p_i^\beta} = \int \phi\,\mathrm{d}\mu_\beta$（其中 $\mu_\beta$ 为概率向量 $q_i(\beta) = p_i^\beta / \sum_j p_j^\beta$ 的 Bernoulli 测度，恰好验证线性响应公式！），特别在 $\beta = 1$ 时 $P'(1) = -h_\mu(\sigma)$。

**19.4.** **(a) 3-IET 与圆周旋转的诱导共轭。**
  记总长为 $1$，置换 $\pi = (3, 2, 1)$ 把三个子区间依次平移为：
  
$$
T(x) =
    \begin{cases}
      x + \lambda_2 + \lambda_3, & x \in [0, \lambda_1), \\
      x - \lambda_1 + \lambda_3, & x \in [\lambda_1, \lambda_1 + \lambda_2), \\
      x - \lambda_1 - \lambda_2, & x \in [\lambda_1 + \lambda_2, 1).
    \end{cases}
$$

  引入扩充圆周 $S^1_L = \mathbb{R} / L\mathbb{Z}$，总周长 $L \coloneqq 1 + \lambda_2 = \lambda_1 + 2\lambda_2 + \lambda_3$，将 $[0, 1)$ 嵌入其中并把多出的“屋顶”区间 $E = [1, 1 + \lambda_2)$ 放在最右端；考察旋转 $R_\alpha(x) = x + \alpha \pmod{L}$，取旋转角 $\alpha \coloneqq \lambda_2 + \lambda_3$。直接追踪各子区间在 $R_\alpha$ 下的首次返回 $[0, 1)$：
  
- $x \in [0, \lambda_1)$：$R_\alpha(x) = x + \lambda_2 + \lambda_3 \in [\lambda_2 + \lambda_3, 1) \subset [0, 1)$，一步返回；
- $x \in [\lambda_1, \lambda_1 + \lambda_2)$：$R_\alpha(x) = x + \lambda_2 + \lambda_3 \in [1, 1 + \lambda_2) = E$，须再作用一步 $R_\alpha^2(x) = x + 2\lambda_2 + 2\lambda_3 - (\lambda_1 + 2\lambda_2 + \lambda_3) = x - \lambda_1 + \lambda_3 \in [\lambda_3, \lambda_2 + \lambda_3)$，二步返回；
- $x \in [\lambda_1 + \lambda_2, 1)$：$R_\alpha(x) = x + \lambda_2 + \lambda_3 - L = x - \lambda_1 - \lambda_2 \in [0, \lambda_3)$，一步返回。

  三段公式与 $T$ 逐点完全吻合！特别当 $\lambda_1 = \lambda_3 = \frac{1 - \lambda_2}{2}$ 时，总周长为 $L = 1 + \lambda_2$，旋转角恰好为 $\alpha = \lambda_2 + \lambda_1 = \frac{1 + \lambda_2}{2} = \frac{L}{2}$（半周对折的周期-2 退化旋转，故不遍历；而当 $\alpha/L \notin \mathbb{Q}$ 时 $T$ 极小且唯一遍历）。

  **(b) 一次 Rauzy–Veech 诱导。**
  因 $\lambda_1>\lambda_3$，底行末段 $T(I_1)$ 比顶行末段 $I_3$ 长。截去 $I_3$，在 $[0,1-\lambda_3)$ 上考察首次返回。将 $I_1$ 在 $\lambda_1-\lambda_3$ 处分成左、右两段，连同 $I_2$ 从左至右编号为 $1,2,3$。第 $2$ 段先映到 $I_3$，再映到 $[0,\lambda_3)$，其余两段一步返回。三个像从左至右依次为 $2,3,1$，归一化后得

$$
\lambda'=\frac{(\lambda_1-\lambda_3,\lambda_3,\lambda_2)}{1-\lambda_3},
    \qquad \pi'=(2,3,1)\quad\text{（底行次序）}.
$$

**19.5.** **(a) 凸性与 $1$-Lipschitz 连续性。**
  对每个固定不变测度 $\mu \in \mathcal{M}(X, T)$，泛函 $L_\mu(\phi) \coloneqq h_\mu(T) + \int_X \phi\,\mathrm{d}\mu$ 关于 $\phi$ 仿射。由变分原理 $P(T, \phi) = \sup_{\mu \in \mathcal{M}(X, T)} L_\mu(\phi)$ 为一族仿射函数的逐点上确界，故 $P(T, \cdot)$ 必为凸泛函。又对任意 $\phi, \psi \in C(X, \mathbb{R})$ 与 $\mu \in \mathcal{M}(X, T)$，有 $\int \phi\,\mathrm{d}\mu \le \int \psi\,\mathrm{d}\mu + \|\phi - \psi\|_\infty$，两端加 $h_\mu(T)$ 并取上确界得 $P(T, \phi) \le P(T, \psi) + \|\phi - \psi\|_\infty$，对称交换 $\phi, \psi$ 即证 $|P(T, \phi) - P(T, \psi)| \le \|\phi - \psi\|_\infty$。

  **(b) 唯一平衡态处的 Gâteaux 可微性。**
  记 $g(t) \coloneqq P(T, \phi + t\psi)$，它是 $\mathbb{R}$ 上有限凸函数，故在 $t = 0$ 处左右导数 $g'_-(0) \le g'_+(0)$ 皆存在。一方面，对所有 $t \in \mathbb{R}$ 有 $g(t) \ge h_{\mu_\phi}(T) + \int (\phi + t\psi)\,\mathrm{d}\mu_\phi = g(0) + t\int \psi\,\mathrm{d}\mu_\phi$，故
  
$$
g'_-(0) \le \int_X \psi\,\mathrm{d}\mu_\phi \le g'_+(0).
$$

  另一方面，取 $t_k \to 0^+$，由 $\mathcal{M}(X, T)$ 的弱$^*$ 紧性与 $h_\mu(T)$ 上半连续性，对每个 $t_k$ 选出 $\phi + t_k\psi$ 的平衡态 $\mu_k$，并抽弱$^*$ 收敛子列 $\mu_{k_j} \xrightharpoonup{*} \nu \in \mathcal{M}(X, T)$。利用 $\mu_k$ 极值性：
  
$$
\frac{g(t_{k_j}) - g(0)}{t_{k_j}}
    \le \frac{L_{\mu_{k_j}}(\phi + t_{k_j}\psi) - L_{\mu_{k_j}}(\phi)}{t_{k_j}}
    = \int_X \psi\,\mathrm{d}\mu_{k_j} \xrightarrow{j\to\infty} \int_X \psi\,\mathrm{d}\nu.
$$

  同时由 $L_{\mu_{k_j}}(\phi + t_{k_j}\psi) = g(t_{k_j}) \to g(0)$ 与上半连续性得 $L_\nu(\phi) \ge \limsup_j L_{\mu_{k_j}}(\phi) = g(0)$，故 $\nu$ 是 $\phi$ 的平衡态！由唯一性假设必有 $\nu = \mu_\phi$，于是 $g'_+(0) \le \int_X \psi\,\mathrm{d}\mu_\phi$。同理对 $t_k \to 0^-$ 得 $g'_-(0) \ge \int_X \psi\,\mathrm{d}\mu_\phi$。合并全部不等式证得 $g'_-(0) = g'_+(0) = \int_X \psi\,\mathrm{d}\mu_\phi$。

**19.6.** 由 Parseval 等式，$C(n)=\sum_{k\ne0}\hat f(k)\overline{\hat f((A^\top)^nk)}$，特别地 $C(0)=3/16$。对 $n>0$，记 $(A^\top)^n=\left(\begin{smallmatrix}a&b\\ b&d\end{smallmatrix}\right)$。坐标轴上的非零系数为纯虚数，轴外仅两坐标均为奇数时有 $\hat f(k,l)=-1/(\pi^2kl)$。轴上的模态被送到轴外，其贡献与反向模态抵消。由于 $A$ 模 $2$ 循环置换三个非零向量，$3\nmid n$ 时 $C(n)=0$；当 $3\mid n$ 时

$$
C(n)=\frac1{\pi^4}\sum_{k,l\ \text{奇}}\frac1{kl(ak+bl)(bk+dl)}.
$$

  先对 $l$ 作部分分式分解。由 $ad-b^2=1$，被加数为

$$
\frac1{k^3}\left(\frac1{ab\,l}+\frac{b/a}{l+ak/b}-\frac{d/b}{l+bk/d}\right).
$$

  对称求和用 $\sum_{l\ \text{奇}}(l+x)^{-1}=-(\pi/2)\tan(\pi x/2)$。再按 $k$ 的剩余类分组，用 $\sum_{m\in\mathbb{Z}}(m+x)^{-3}=\pi^3\cot(\pi x)\csc^2(\pi x)$，即得下列有限和。

```python
import numpy as np

def demo_cat_mixing(steps: int = 9):
    A = np.array([[2, 1], [1, 1]], dtype=int)
    grid = np.indices((200, 200)).reshape(2, -1)
    images = (A @ grid) % 200
    print("Distinct images:", np.unique(images, axis=1).shape[1])

    def S(p, q):
        j = np.arange(1, 2*q, 2)
        t = np.pi * j / (2*q)
        y = np.pi * ((p*j) % (2*q)) / (2*q)
        return np.sum(np.tan(y) / np.tan(t) / np.sin(t)**2) / q**3

    for n in range(steps + 1):
        if n == 0:
            corr = 3.0 / 16
        elif n % 3:
            corr = 0.0
        else:
            (a, b), (_, d) = np.linalg.matrix_power(A.T, n)
            corr = ((d/b) * S(b, d) - (b/a) * S(a, b)) / 16
        print(f"n={n}: C(n)={corr:+.6e}")

def demo_mandelbrot(nx: int = 240, ny: int = 200, max_it: int = 150):
    xs = np.linspace(-2.0, 0.7, nx)
    ys = np.linspace(1.2, -1.2, ny)
    C = xs[None, :] + 1j * ys[:, None]
    Z = np.zeros_like(C)
    escape = np.zeros(C.shape, dtype=int)
    for n in range(1, max_it + 1):
        alive = escape == 0
        Z[alive] = Z[alive] ** 2 + C[alive]
        escape[alive & (np.abs(Z) > 2.0)] = n
    # 绘制灰度图，黑色表示迭代上限内未逃逸
    np.savetxt("escape.pgm", escape, fmt="%d", comments="",
               header=f"P2\n{nx} {ny}\n{max_it}")
    for c in (0.0, -0.5, -1.0, -1.75, 0.26, -2.02):
        z = 0j
        for n in range(1, 401):
            z = z * z + c
            if abs(z) > 2.0:
                print(f"c={c:+.2f}: escape at n={n}")
                break
        else:
            print(f"c={c:+.2f}: no escape in 400 steps")

if __name__ == "__main__":
    demo_cat_mixing()
    demo_mandelbrot()
```

  网格上的 $40000$ 个点被置换，连续映射也因 $\det A=1$ 而保面积。$C(3),C(6),C(9)$ 依次约为 $-2.885\times10^{-3},-1.976\times10^{-5},-9.485\times10^{-8}$，呈快速衰减。参数 $0.26,-2.02$ 的临界轨道都逃逸。其余四个参数均在 $[-2,0]$ 内；令 $r=(1+\sqrt{1-4c})/2\in[1,2]$，则 $P_c([-r,r])=[c,r]\subseteq[-r,r]$，故临界轨道有界，确属 $\mathcal M$。

## 第 20 章

**20.1.** **(a) 调和平均与算术平均。**
  算术平均显然为 $\bar{a} = \int_0^1 (2 + \cos 2\pi y)\,\mathrm{d} y = 2$。对调和积分作半角/复围道替换 $z = e^{2\pi i y}$（$\mathrm{d} y = \frac{\mathrm{d} z}{2\pi i z}$、$\cos 2\pi y = \frac{z + z^{-1}}{2}$）：
  
$$
\int_0^1 \frac{\mathrm{d} y}{2 + \cos 2\pi y}
    = \frac{1}{\pi i}\oint_{|z|=1} \frac{\mathrm{d} z}{z^2 + 4z + 1}.
$$

  单位圆内唯一极点为 $z_+ = -2 + \sqrt{3}$（另一根 $-2 - \sqrt{3}$ 在圆外），留数为 $\frac{1}{2z_+ + 4} = \frac{1}{2\sqrt{3}}$，故积分值等于 $\frac{1}{\sqrt{3}}$，即 $a_{\mathrm{eff}} = \sqrt{3} \approx 1.73205 < 2 = \bar{a}$（严格满足 Cauchy–Schwarz 不等式）。

  **(b) 一维周期校正子。**
  由 $\bigl(a(y)(1 + \chi'(y))\bigr)' = 0$ 知通量 $a(y)(1 + \chi'(y)) \equiv C$ 为常数。除以 $a(y)$ 得 $1 + \chi'(y) = \frac{C}{a(y)}$；在 $[0, 1]$ 上积分并由周期性 $\int_0^1 \chi'(y)\,\mathrm{d} y = 0$ 确定常数 $C = \bigl(\int_0^1 a(y)^{-1}\,\mathrm{d} y\bigr)^{-1} = \sqrt{3}$。于是
  
$$
\chi(y) = \int_0^y \left(\frac{\sqrt{3}}{2 + \cos 2\pi t} - 1\right)\mathrm{d} t + c_0,
$$

  因被积函数关于 $1/2$ 对称且积分为零，其从 $0$ 起的原函数关于 $1/2$ 反对称，故 $c_0=0$。直接代入式 (20.3) 得 $a_{\mathrm{eff}} = \int_0^1 a(y)(1 + \chi'(y))\,\mathrm{d} y = \int_0^1 C\,\mathrm{d} y = \sqrt{3}$。

**20.2.** 由偶对称性，试取接触集为闭区间 $[-a, a]$（$0 < a < \frac{1}{2}$）。在非接触区 $[a, 1]$ 上 $u$ 调和（即线性函数）且满足 $u(a) = \psi(a) = 1 - 4a^2$、$u(1) = 0$，故
  
$$
u(x) = \frac{1 - 4a^2}{1 - a}(1 - x), \qquad x \in [a, 1].
$$

  由 $C^1$ 相切条件 $u'(a^+) = \psi'(a)$ 得
  
$$
-\frac{1 - 4a^2}{1 - a} = -8a
    \;\Longleftrightarrow\;
    1 - 4a^2 = 8a - 8a^2
    \;\Longleftrightarrow\;
    4a^2 - 8a + 1 = 0.
$$

  解得两根 $a = 1 \pm \frac{\sqrt{3}}{2}$，仅 $a^* = 1 - \frac{\sqrt{3}}{2} \in (0, \frac{1}{2})$ 落在区间内。验证变分不等式条件：在 $[-a^*, a^*]$ 上 $u = \psi$ 且 $-u'' = 8 > 0$；在 $(a^*, 1)$ 上 $u'' = 0$ 且由严格凹性知 $u > \psi$。同时一阶导数 $u'$ 连续且 Lipschitz，但二阶导数在 $x = \pm a^*$ 处从内侧 $-8$ 跳跃至外侧 $0$（跳跃幅度 $8$），直接证得 $u \in C^{1,1}(-1, 1) \setminus C^2(-1, 1)$。

**20.3.** **对称性**：对任意 $j, k$，用 $\chi_j$ 测试第 $k$ 个单元方程 (20.2) 得 $\int_Y \langle A(e_k + \nabla\chi_k), \nabla\chi_j\rangle\,\mathrm{d} y = 0$，故可将式 (20.3) 改写为对称二次型形式：
  
$$
(A_{\mathrm{eff}})_{jk} = \int_Y \bigl\langle A(y)(e_k + \nabla\chi_k),\, e_j + \nabla\chi_j\bigr\rangle\,\mathrm{d} y.
$$

  因 $A(y)$ 对称，立即得出 $(A_{\mathrm{eff}})_{jk} = (A_{\mathrm{eff}})_{kj}$。

  **Voigt 上界**：由单元方程的 Euler–Lagrange 变分刻画，对任意 $\xi \in \mathbb{R}^n$ 有
  
$$
\langle A_{\mathrm{eff}}\xi, \xi\rangle = \min_{\phi \in H^1_{\mathrm{per}}(Y)} \int_Y \bigl\langle A(y)(\xi + \nabla\phi(y)),\, \xi + \nabla\phi(y)\bigr\rangle\,\mathrm{d} y.
$$

  代入试探函数 $\phi \equiv 0$ 即得 $\langle A_{\mathrm{eff}}\xi, \xi\rangle \le \xi^\top \bigl(\int_Y A(y)\,\mathrm{d} y\bigr)\xi$。

  **Reuss 下界**：记 $\bar{\sigma} \coloneqq \bigl(\int_Y A^{-1}\bigr)^{-1}\xi$，则 $\int_Y A^{-1}\bar{\sigma} = \xi$。对任意 $\phi \in H^1_{\mathrm{per}}(Y)$，利用 $A$ 正定对称时的 Cauchy–Schwarz 不等式展开：
  
$$
\int_Y \bigl\langle A(\xi + \nabla\phi),\, \xi + \nabla\phi\bigr\rangle\,\mathrm{d} y
    \;\ge\; 2\int_Y \langle \bar{\sigma},\, \xi + \nabla\phi\rangle\,\mathrm{d} y
    - \int_Y \langle A^{-1}\bar{\sigma},\, \bar{\sigma}\rangle\,\mathrm{d} y.
$$

  （证明只需把非负项 $\int_Y \langle A(\xi + \nabla\phi - A^{-1}\bar{\sigma}),\, \xi + \nabla\phi - A^{-1}\bar{\sigma}\rangle\,\mathrm{d} y \ge 0$ 展开！）因 $\bar{\sigma}$ 为常向量且 $\int_Y \nabla\phi = 0$，右端精确化简为 $2\langle\bar{\sigma}, \xi\rangle - \langle \bar{\sigma}, \int_Y A^{-1}\bar{\sigma}\rangle = \langle\bar{\sigma}, \xi\rangle = \xi^\top\bigl(\int_Y A^{-1}\bigr)^{-1}\xi$！取极小即证 Reuss 下界。

**20.4.** **(a) 弱收敛但不强收敛。**
  显然 $\|u_\varepsilon\|_{L^\infty} = \varepsilon \to 0$。计算梯度得 $\nabla u_\varepsilon(x) = (\cos(x_1/\varepsilon),\, 0)$：它在 $L^2_{\mathrm{loc}}(\mathbb{R}^2)$ 中一致有界，且对任意 $\varphi = (\varphi_1, \varphi_2) \in C_c^\infty(\mathbb{R}^2; \mathbb{R}^2)$ 分部积分给出 $\int_{\mathbb{R}^2} \nabla u_\varepsilon\cdot\varphi\,\mathrm{d} x = -\int_{\mathbb{R}^2} u_\varepsilon\operatorname{div}\varphi\,\mathrm{d} x = O(\varepsilon) \to 0$，故 $\nabla u_\varepsilon \rightharpoonup 0$ 于 $L^2_{\mathrm{loc}}$。然而 $|\nabla u_\varepsilon|^2 = \cos^2(x_1/\varepsilon) = \frac{1}{2} + \frac{1}{2}\cos(2x_1/\varepsilon) \rightharpoonup \frac{1}{2} \neq 0$，平方极限不等于弱极限的平方。

  **(b) div–curl 假设检验。**
  对 $E_\varepsilon = B_\varepsilon = \nabla u_\varepsilon$，有 $\operatorname{curl} E_\varepsilon \equiv 0$（紧性 trivially 成立），但 $\operatorname{div} B_\varepsilon = \Delta u_\varepsilon = -\varepsilon^{-1}\sin(x_1/\varepsilon)$：对任意 $\psi \in H^1_0(B_1)$ 分部积分得 $\langle \operatorname{div} B_\varepsilon, \psi\rangle = -\int_{B_1} \cos(x_1/\varepsilon)\partial_1\psi\,\mathrm{d} x$，它在 $H^{-1}(B_1)$ 中一致有界却仅弱收敛于 $0$ 而不强收敛于 $0$（取非负非零 $\chi\in C_c^\infty(B_1)$，则 $\psi_\varepsilon=\varepsilon\sin(x_1/\varepsilon)\chi$ 在 $H^1_0$ 中一致有界，而配对极限为 $-\frac12\int\chi<0$）。故失效的是 **$\operatorname{div} B_\varepsilon$ 的 $H^{-1}_{\mathrm{loc}}$ 预紧性**。反之若改取 $B_\varepsilon = \nabla^\perp u_\varepsilon = (0, \cos(x_1/\varepsilon))$，则 $\operatorname{div} B_\varepsilon \equiv 0$，满足 div–curl 引理全部条件，且事实上逐点恒有 $E_\varepsilon \cdot B_\varepsilon \equiv 0 \to 0$（精确匹配弱极限内积 $0 \cdot 0 = 0$）。

**20.5.** 因系数 $A(y_1, y_2) = a(y_1) I_2$ 与 $y_2$ 无关，可设单元校正子仅依赖 $y_1$：
  
- **方向 $e_1$（垂直于分层）**：单元方程化为 $-\partial_{y_1}\bigl(a(y_1)(1 + \chi_1'(y_1))\bigr) = 0$。与习题 20.1 完全相同，得 $a(y_1)(1 + \chi_1'(y_1)) \equiv a_{\mathrm{harm}} \coloneqq \bigl(\int_0^1 a(y_1)^{-1}\,\mathrm{d} y_1\bigr)^{-1}$ 且 $\chi_1'(y_1) = \frac{a_{\mathrm{harm}}}{a(y_1)} - 1$。代回 (20.3) 得 $(A_{\mathrm{eff}})_{11} = a_{\mathrm{harm}}$，$(A_{\mathrm{eff}})_{21} = \int_Y 0 = 0$。
- **方向 $e_2$（平行于分层）**：试探 $\chi_2 \equiv 0$，代入方程 $-\operatorname{div}_y(a(y_1) e_2) = -\partial_{y_2}(a(y_1)) \equiv 0$ 精确满足！由唯一性（差常数）知 $\chi_2 \equiv 0$。代回 (20.3) 得 $(A_{\mathrm{eff}})_{22} = \int_0^1 a(y_1)\,\mathrm{d} y_1 \eqqcolon a_{\mathrm{arith}}$ 与 $(A_{\mathrm{eff}})_{12} = 0$。

  综上所述，有效张量为对角各向异性矩阵 $A_{\mathrm{eff}} = \operatorname{diag}(a_{\mathrm{harm}},\, a_{\mathrm{arith}})$：沿垂直分层的串联方向取调和平均（高阻层支配总电流），沿平行分层的并联方向取算术平均（低阻层提供捷径通道）。

**20.6.** 将各方程乘以 $X_n$ 后求和，相邻壳层的交换项恰好抵消，得

$$
E'(t)=-\nu\sum_{n=0}^{18}\lambda^{2n} X_n(t)^2.
$$

  因而无粘时能量守恒，有粘时能量严格递减。有限截断下，拟能至多为 $2\lambda^{36}E(0)$，虽可急剧增长，却不会在有限时间内发散。

```python
import numpy as np
from scipy.integrate import solve_ivp

def run_cascade(nu: float, T: float = 4.0, K: int = 19, lam: float = 2.0):
    def rhs(_t, X):
        dX = np.zeros_like(X)
        for n in range(K):
            gain = (lam ** (n - 1)) * X[n - 1] ** 2 if n > 0 else 0.0
            loss = (lam ** n) * X[n] * X[n + 1] if n < K - 1 else 0.0
            dX[n] = gain - loss - nu * (lam ** (2 * n)) * X[n]
        return dX

    X0 = np.zeros(K)
    X0[0] = 1.0
    ts = np.linspace(0.0, T, 8)
    sol = solve_ivp(rhs, (0.0, T), X0, t_eval=ts, method="Radau", rtol=1e-9, atol=1e-11)
    ns = np.arange(K)
    print(f"=== nu={nu} ===")
    for j, t in enumerate(sol.t):
        X = sol.y[:, j]
        E = 0.5 * float(np.sum(X ** 2))
        nbar = float(np.sum(ns * X ** 2) / max(2.0 * E, 1e-30))
        enst = float(np.sum((lam ** (2 * ns)) * X ** 2))
        print(f"  t={t:.1f}: E={E:.8f}, n_bar={nbar:.3f}, enstrophy={enst:.3e}")

if __name__ == "__main__":
    run_cascade(nu=0.0, T=3.5)
    run_cascade(nu=1e-3, T=3.5)
```

  实测无粘情形（$\nu = 0$）精确守恒 $E(t) \equiv 0.500000$，而在 $t = 0 \to 1.5 \to 3.5$ 期间能量质心 $\bar{n}(t)$ 从 $0.00$ 冲高至 $1.64 \to 13.23$、拟能从 $1.00$ 暴增至 $7.56\times 10^1 \to 4.74\times 10^{10}$；引入小粘性 $\nu = 10^{-3}$ 后，能量在 $t = 1.5$ 仍维持 $0.4890$，随后至 $t = 3.5$ 迅速耗散至 $0.1368$（能量质心停在 $1.98$）。

## 第 21 章

**21.1.** 固定 $y \in \mathbb{R}$ 与 $\operatorname{Im}\lambda > 0$，记 $g(x) \coloneqq R_0(\lambda)(x, y) = \frac{i}{2\lambda} e^{i\lambda|x - y|}$。因 $\operatorname{Im}\lambda > 0$，$g \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$ 且连续。对任意测试函数 $\varphi \in C_c^\infty(\mathbb{R})$，分两段 $(-\infty, y)$ 与 $(y, +\infty)$ 两次分部积分：
  
- 在各开区间上 $-g'' - \lambda^2 g = -(-\lambda^2)g - \lambda^2 g = 0$，内部积分为零；
- 边界处 $g$ 连续故 $g\varphi'$ 抵消，仅留下导数跳跃项 $-[g'(y^+) - g'(y^-)]\varphi(y)$。

  计算导数：$g'(x) = -\frac{1}{2}e^{i\lambda(x-y)}$（$x > y$），$g'(x) = +\frac{1}{2}e^{-i\lambda(x-y)}$（$x < y$），故 $g'(y^+) - g'(y^-) = -1$。于是 $\langle (-g'' - \lambda^2 g), \varphi\rangle = \varphi(y)$，即 $(-\partial_x^2 - \lambda^2) R_0(\lambda)(x, y) = \delta(x - y)$。

  在 $\operatorname{supp}\chi\times\operatorname{supp}\chi$ 上将 $e^{i\lambda|x-y|}$ 按 $\lambda$ 展开，截断核的主部为 $\frac{i}{2\lambda}\chi(x)\chi(y)$，其余各项之和全纯。因 $\chi\not\equiv 0$，原点是单极点，留数为秩一算子

$$
u\longmapsto\frac{i}{2}\chi\int_\mathbb{R}\chi(y)u(y)\,\mathrm{d} y
    =\frac{i}{2}\langle\bar\chi,u\rangle\chi.
$$

**21.2.** 在极坐标下，二维 Laplace 方程对模态 $u_m(r) e^{im\theta}$（$m \ge 1$）化为欧拉 ODE：$r^2 u_m'' + r u_m' - m^2 u_m = 0$，通解为 $c_1 r^m + c_2 r^{-m}$。
  
- 内域 $0 \le r \le R$ 由原点有界性必有 $u_m(r) = A r^m$；
- 外域 $R < r \le 1$ 写为 $u_m(r) = B r^m + C r^{-m}$，边界电压归一化 $u_m(1) = B + C = 1$。

  在界面 $r = R$ 处匹配连续条件 $u_m(R^-) = u_m(R^+)$ 与通量连续 $\sigma_0 u_m'(R^-) = u_m'(R^+)$：
  
$$
A R^m = B R^m + C R^{-m}, \qquad
    \sigma_0 A R^m = B R^m - C R^{-m}.
$$

  记 $c\coloneqq(\sigma_0-1)/(\sigma_0+1)$，联立 $B+C=1$ 得
  
$$
(A,B,C)=\frac{(1-c,1,-cR^{2m})}{1-cR^{2m}}.
$$

  因而 $\lambda_m=u_m'(1)=m(B-C)$，即

$$
\lambda_m(\sigma_0, R) = m\,\frac{1+cR^{2m}}{1-cR^{2m}}
    = m\,\frac{(\sigma_0 + 1) + (\sigma_0 - 1)R^{2m}}{(\sigma_0 + 1) - (\sigma_0 - 1)R^{2m}}.
$$

  当 $m \to \infty$ 时，直接作差得
  
$$
\lambda_m(\sigma_0, R) - m = m\,\frac{2(\sigma_0 - 1) R^{2m}}{(\sigma_0 + 1) - (\sigma_0 - 1)R^{2m}} = O(m R^{2m}).
$$

  高频模态对内部电导率变化的响应呈指数衰减。取 $t_m\coloneqq(\lambda_m-m)/(\lambda_m+m)=cR^{2m}$。当 $\sigma_0\neq 1$ 时，$t_1,t_2$ 同号且非零，故

$$
R=\sqrt{\frac{t_2}{t_1}},\qquad c=\frac{t_1^2}{t_2},\qquad \sigma_0=\frac{1+c}{1-c}.
$$

  这些表达式在真实数据附近光滑，故反演局部 Lipschitz 连续。若 $\sigma_0=1$，则所有 $\lambda_m=m$，半径无法确定。

**21.3.** 对纯外行 ansatz $\psi(x) = e^{i\lambda|x|}$（显然在 $x = 0$ 连续且满足 $-\psi'' = \lambda^2 \psi$ 于 $x \neq 0$），计算左右导数：
  
$$
\psi'(0^+) = i\lambda, \qquad \psi'(0^-) = -i\lambda.
$$

  代入导数跳跃条件 $\psi'(0^+) - \psi'(0^-) = -\alpha\psi(0)$：
  
$$
2i\lambda = -\alpha \;\Longrightarrow\; \lambda = \frac{i\alpha}{2}.
$$

  
- **吸引情形（$\alpha > 0$）**：唯一极点位于物理正虚轴 $\lambda = \frac{i\alpha}{2}$（$\operatorname{Im}\lambda > 0$），对应平方可积束缚态 $\psi(x) = e^{-\alpha|x|/2} \in L^2(\mathbb{R})$ 与负离散特征值 $E = \lambda^2 = -\frac{\alpha^2}{4} < 0$；
- **排斥情形（$\alpha < 0$）**：唯一极点位于非物理负虚轴 $\lambda = -i\frac{|\alpha|}{2}$（$\operatorname{Im}\lambda < 0$），此时 $\psi(x) = e^{|\alpha||x|/2}$ 指数发散而不属 $L^2(\mathbb{R})$，但仍是截断预解式 $\chi R_V(\lambda)\chi$ 的纯散射共振极点。

**21.4.** **(a) 等距性**：因 $e^{itH}$ 与 $e^{-itH_0}$ 均为酉算子，对任意 $\phi \in L^2(\mathbb{R}^n)$ 皆有 $\|e^{itH}e^{-itH_0}\phi\| = \|\phi\|$。令 $t \to \pm\infty$ 得 $\|\Omega_\pm\phi\| = \|\phi\|$，即 $\Omega_\pm^*\Omega_\pm = I$。

  **(b) 交织关系与绝对连续谱包含**：对固定 $s \in \mathbb{R}$ 与任意 $\phi \in L^2$，利用群性质与 $e^{isH}$ 的连续性：
  
$$
e^{isH}\Omega_\pm\phi = \lim_{t\to\pm\infty} e^{i(t+s)H} e^{-i(t+s)H_0} \bigl(e^{isH_0}\phi\bigr) = \Omega_\pm e^{isH_0}\phi.
$$

  由此对任意有界 Borel 函数 $f$（由 Stone 定理与谱测度唯一性）有 $f(H)\Omega_\pm = \Omega_\pm f(H_0)$。故对任意 $\phi \in L^2$ 与零 Lebesgue 测度 Borel 集 $E$，谱测度满足 $\mu_{\Omega_\pm\phi}^H(E) = \|\mathbf{1}_E(H)\Omega_\pm\phi\|^2 = \|\Omega_\pm\mathbf{1}_E(H_0)\phi\|^2 = \|\mathbf{1}_E(H_0)\phi\|^2 = 0$（因 $H_0 = -\Delta$ 全为绝对连续谱），证得 $\operatorname{Ran}\Omega_\pm \subseteq \mathcal{H}_{\mathrm{ac}}(H)$。

  **(c) 散射算子与自由哈密顿量对易**：由交织关系及其共轭 $e^{isH_0}\Omega_+^* = \Omega_+^* e^{isH}$，得
  
$$
e^{isH_0} S = e^{isH_0}\Omega_+^*\Omega_- = \Omega_+^* e^{isH}\Omega_- = \Omega_+^*\Omega_- e^{isH_0} = S e^{isH_0}.
$$

  对 $s$ 在 $0$ 处求强导数即得 $S H_0 = H_0 S$（于 $\operatorname{Dom}(H_0)$ 上）。

**21.5.** 考察偶宇称纯外行解：$\psi(x) = A\cos(\lambda x)$（$|x| \le L$），$\psi(x) = e^{i\lambda(|x|-L)}$（$|x| > L$）。在 $x = L$ 处匹配连续性得 $A\cos(\lambda L) = 1$；匹配导数跳跃 $\psi'(L^+) - \psi'(L^-) = \alpha\psi(L)$ 得
  
$$
i\lambda + A\lambda\sin(\lambda L) = \alpha \;\Longrightarrow\; \lambda\bigl(\tan(\lambda L) + i\bigr) = \alpha.
$$

  记无量纲参数 $z \coloneqq \lambda L$ 与 $M \coloneqq \alpha L \gg 1$，方程化为精确形式
  
$$
\tan z + i = \frac{M}{z}
    \;\Longleftrightarrow\;
    \cot z = \frac{z}{M - iz}.
$$

  在硬壁零点 $z_n^{(0)} \coloneqq (n - \frac{1}{2})\pi$ 附近写 $z = z_n^{(0)} + \delta$（$|\delta| \ll 1$），利用展开 $\cot(z_n^{(0)} + \delta) = -\tan\delta = -\delta - \frac{1}{3}\delta^3 + O(\delta^5)$ 与右端大参数展开：
  
$$
-\delta + O(\delta^3) = \frac{z_n^{(0)} + \delta}{M}\left(1 + \frac{i(z_n^{(0)} + \delta)}{M} + O(M^{-2})\right).
$$

  逐阶匹配：
  
- $O(M^{-1})$ 项给出实频移 $\delta_1 = -\frac{z_n^{(0)}}{M}$；
- 将 $\delta = \delta_1 + \delta_2$ 代入 $O(M^{-2})$ 项得 $-\delta_2 = \frac{\delta_1}{M} + \frac{i(z_n^{(0)})^2}{M^2}$，从而虚部为 $\operatorname{Im}\delta_2 = -\frac{(z_n^{(0)})^2}{M^2} < 0$！

  代回 $\lambda_n = z_n / L$ 立得共振位置与反平方窄化律：
  
$$
\lambda_n = \frac{(n - \frac{1}{2})\pi}{L}\left(1 - \frac{1}{\alpha L} + \frac{1}{(\alpha L)^2}\right)
    - i\,\frac{(n - \frac{1}{2})^2 \pi^2}{\alpha^2 L^3} + O(\alpha^{-3}),
$$

  其中 $\gamma_n \sim c_n \alpha^{-2}$ 且随能级序号 $n$ 按 $n^2$ 展宽（越低能级越难隧穿出高势垒腔体，寿命 $\propto \gamma_n^{-1} \propto \alpha^2$ 越长）。

**21.6.** 对 $k>\sqrt{V_0}$，令 $q=\sqrt{k^2-V_0}$，则

$$
|T(k)|^2=\left(1+\frac{V_0^2\sin^2(2qL)}{4k^2q^2}\right)^{-1}.
$$

  因而 $2qL=j\pi$（$j=1,2,\dots$）时透射率达到 $1$。下列脚本绘制曲线，标出透射峰和共振实部，并以同一批噪声样本比较两种反演结果。

```python
import numpy as np
from scipy import optimize
import matplotlib.pyplot as plt

def demo_transmission_peaks(V0: float = 4.0, L: float = 1.0):
    ks = np.linspace(0.2, 6.0, 2000)
    q = np.sqrt(ks**2 - V0 + 0j)
    denom = (np.cos(2*q*L) - 1j * (ks**2 + q**2)
             * L * np.sinc(2*q*L/np.pi) / ks)
    T2 = 1.0 / (np.abs(denom) ** 2)
    peaks = np.sqrt(V0 + (np.arange(1, 4) * np.pi / (2*L))**2)
    poles = np.array([2.330036, 3.379719, 4.787533])
    print("Peaks:", peaks, "Shifts:", peaks - poles)
    plt.plot(ks, T2)
    plt.scatter(peaks, np.ones_like(peaks), label="Transmission peaks")
    plt.vlines(poles, 0, 1, colors="gray", linestyles="--", label="Re poles")
    plt.xlabel("k")
    plt.ylabel("|T(k)|^2")
    plt.legend()
    plt.show()

def demo_noisy_calderon(trials: int = 100, seed: int = 7):
    def dtn(s0, R, ms):
        rm = R ** (2 * ms)
        return ms * ((s0 + 1.0) + (s0 - 1.0) * rm) / ((s0 + 1.0) - (s0 - 1.0) * rm)

    ms = np.arange(1, 9, dtype=float)
    true_p = np.array([3.5, 0.62])
    clean = dtn(true_p[0], true_p[1], ms)
    rng = np.random.default_rng(seed)
    samples = rng.standard_normal((trials, len(ms)))
    for eps in (1e-3, 1e-2):
        for reg in (0.0, 1e-2):
            recs = []
            for sample in samples:
                noisy = clean * (1.0 + eps * sample)
                def res_fn(p):
                    r = dtn(p[0], p[1], ms) - noisy
                    if reg > 0:
                        return np.concatenate([r, reg * (p - np.array([2.0, 0.5]))])
                    return r
                sol = optimize.least_squares(res_fn, [2.0, 0.5], bounds=([0.1, 0.05], [20.0, 0.95]))
                recs.append(sol.x)
            arr = np.array(recs)
            std = arr.std(axis=0)
            print(f"  eps={eps:.0e}, reg={reg:.0e}: std(sigma0)={std[0]:.4f}, std(R)={std[1]:.4f}")

if __name__ == "__main__":
    demo_transmission_peaks()
    demo_noisy_calderon()
```

  区间内三个透射峰位于 $k\approx2.5431,3.7242,5.1192$，分别比相应共振极点的实部大 $0.2131,0.3445,0.3317$。相对噪声由 $10^{-3}$ 增至 $10^{-2}$ 时，无正则化的 $\hat\sigma_0$ 标准差由 $0.0403$ 升至 $0.4396$，$\hat R$ 的标准差由 $0.0018$ 升至 $0.0184$。加入上述微弱正则化后，两组标准差分别为 $(0.0378,0.0018)$ 与 $(0.3985,0.0177)$，离散程度略有降低。

## 第 22 章

**22.1.** 记 $\rho = \operatorname{diag}(p, 1 - p)$，标准矩阵基满足 $\rho E_{ij}\rho^{-1} = (\rho_{ii}/\rho_{jj}) E_{ij}$。逐一算出模算子 $\Delta$ 的四个特征值与特征向量：
  
$$
\Delta(E_{11}) = E_{11},\quad
    \Delta(E_{22}) = E_{22},\quad
    \Delta(E_{12}) = \frac{p}{1 - p} E_{12},\quad
    \Delta(E_{21}) = \frac{1 - p}{p} E_{21}.
$$

  由此模自同构群 $\sigma_t^\varphi(x) = \Delta^{it} x \Delta^{-it} = \rho^{it} x \rho^{-it}$ 给出
  
$$
\sigma_t^\varphi(E_{12}) = \left(\frac{p}{1 - p}\right)^{it} E_{12}, \qquad
    \sigma_t^\varphi(E_{21}) = \left(\frac{1 - p}{p}\right)^{it} E_{21}.
$$

  构造整解析函数 $F(z) \coloneqq \varphi(\sigma_z^\varphi(E_{12}) E_{21})$：因 $E_{12}E_{21} = E_{11}$ 且 $\varphi(E_{11}) = \operatorname{tr}(\rho E_{11}) = p$，得 $F(z) = p\bigl(\frac{p}{1-p}\bigr)^{iz}$。直接检验 $z = t + i$：
  
$$
F(t + i) = p\left(\frac{p}{1 - p}\right)^{it - 1} = (1 - p)\left(\frac{p}{1 - p}\right)^{it}.
$$

  另一方面，因 $E_{21} E_{12} = E_{22}$ 且 $\varphi(E_{22}) = 1 - p$，得
  
$$
\varphi\bigl(E_{21}\sigma_t^\varphi(E_{12})\bigr)
    = \left(\frac{p}{1 - p}\right)^{it}\varphi(E_{22})
    = (1 - p)\left(\frac{p}{1 - p}\right)^{it} = F(t + i).
$$

  KMS 条件对一切 $t \in \mathbb{R}$ 精确成立！

**22.2.** 由递推式依次得到
  
$$
\begin{aligned}
P_2&=1-\lambda, & P_3&=1-2\lambda,\\
    P_4&=1-3\lambda+\lambda^2, & P_5&=(1-\lambda)(1-3\lambda).
\end{aligned}
$$

  代入四个指标，列出从 $P_2$ 到首次为零的各项。
  
$$
\begin{array}{c|c|l}
      k & \lambda^{-1} & (P_2,\dots,P_{k-1})\\ \hline
      3 & 1 & (0)\\
      4 & 2 & (1/2,\,0)\\
      5 & (3+\sqrt{5})/2 & ((\sqrt{5}-1)/2,\,\sqrt{5}-2,\,0)\\
      6 & 3 & (2/3,\,1/3,\,1/9,\,0)
    \end{array}
$$

  若指标为 $2.3$，则 $\lambda=10/23$，因而

$$
P_2=\frac{13}{23},\qquad P_3=\frac{3}{23},\qquad
    P_4=\frac{3}{23}-\frac{10}{23}\cdot\frac{13}{23}=-\frac{61}{529}.
$$

  前三项 $P_1,P_2,P_3$ 均为正，故能构造投影 $p_4$。但其迹 $\tau(p_4)=P_4<0$，与迹的正性矛盾。

**22.3.** 在正交基 $\{\delta_g\}_{g \in G}$ 配备内积 $\langle \delta_g, \delta_h\rangle = \delta_{g,h}$ 上，$\mathbb{C} G$ 以左正则表示作用：$\lambda(g)\delta_h = \delta_{gh}$。正交投影 $e_H : \ell^2(G) \to \ell^2(H)$ 为 $e_H(\delta_g) = \mathbf{1}_{g \in H}\delta_g$。对任意 $x = \sum_{g\in G} c_g \lambda(g) \in \mathbb{C} G$，定义群代数条件期望 $E_H(x) \coloneqq \sum_{h \in H} c_h \lambda(h)$。直接作用在任意基向量 $\delta_k$ 上：
  
- 若 $k \notin H$，则 $e_H\delta_k = 0$，两边均为 $0$；
- 若 $k \in H$，则 $e_H x e_H \delta_k = e_H\sum_{g\in G} c_g \delta_{gk} = \sum_{gk \in H} c_g \delta_{gk} = \sum_{g\in H} c_g \delta_{gk} = E_H(x) e_H \delta_k$（因 $k \in H \implies (gk \in H \iff g \in H)$）。

  因此 $e_H x e_H=E_H(x)e_H$。取归一化矩阵迹 $\tau_1(T)\coloneqq |G|^{-1}\operatorname{Tr}_{\ell^2(G)}(T)$。只有 $h\in H$ 的基向量对迹有贡献，故

$$
\tau_1(x e_H)=\frac{1}{|G|}\sum_{h\in H}\langle\delta_h,x\delta_h\rangle
    =\frac{|H|}{|G|}c_e=[G:H]^{-1}\tau(x).
$$

**22.4.** 按非交叉划分个数 $|NC(1)| = 1,\; |NC(2)| = 2,\; |NC(3)| = 5$ 逐一列出矩–cumulant 展开（记 $m_k = \varphi(a^k)$）：
  
- $n = 1$：$m_1 = \kappa_1 \implies \kappa_1 = m_1$。
- $n = 2$：$m_2 = \kappa_2 + \kappa_1^2 \implies \kappa_2 = m_2 - m_1^2$。
- $n = 3$：$NC(3)$ 含 $\{123\}$、三个 $(2,1)$ 型划分与 $\{1\}\{2\}\{3\}$，故 $m_3 = \kappa_3 + 3\kappa_2\kappa_1 + \kappa_1^3$，反解得
    
$$
\kappa_3 = m_3 - 3m_2 m_1 + 2m_1^3.
$$
- $n = 4$（设 $m_1 = \kappa_1 = 0$）：唯有全块 $\{1234\}$ 与两个非交叉对划分 $\{12\}\{34\}, \{14\}\{23\}$ 非零（交叉划分 $\{13\}\{24\}$ 不属 $NC(4)$！），故 $m_4 = \kappa_4 + 2\kappa_2^2 \implies \kappa_4 = m_4 - 2m_2^2$。

  **符号对比**：经典四阶 cumulant 为 $c_4 = m_4 - 3m_2^2$，自由四阶 cumulant 为 $\kappa_4 = m_4 - 2m_2^2$：
  
- 对经典标准高斯（$m_2 = 1, m_4 = 3$）：$c_4 = 0$（高斯自由度基准），但自由 cumulant $\kappa_4 = 3 - 2 = +1 > 0$（重尾相对半圆律）；
- 对 Wigner 半圆律（$m_2 = 1, m_4 = 2$）：$\kappa_4 = 0$（自由基准），但 $c_4 = -1 < 0$；
- 对对称 Bernoulli（$m_2 = 1, m_4 = 1$）：两者均为负（$c_4 = -2,\; \kappa_4 = -1$），因为其四阶矩低于以上两种基准。

**22.5.** **(a) $G_\beta$ 与 $R_\beta$。**
  
$$
G_\beta(z) = \frac{1}{2}\left(\frac{1}{z - 1} + \frac{1}{z + 1}\right) = \frac{z}{z^2 - 1}.
$$

  解方程 $G_\beta(z) = w \iff w z^2 - z - w = 0$。选取 $w \to 0$ 时满足 $z \sim 1/w$ 的分支：$z = \frac{1 + \sqrt{1 + 4w^2}}{2w}$。于是
  
$$
R_\beta(w) = z - \frac{1}{w} = \frac{\sqrt{1 + 4w^2} - 1}{2w}.
$$

  **(b) 反解 $G_{\beta\boxplus\beta}(z)$。**
  由自由可加性得 $R_{\beta\boxplus\beta}(w) = 2R_\beta(w) = \frac{\sqrt{1 + 4w^2} - 1}{w}$。代入 Voiculescu 恒等式 $R_{\beta\boxplus\beta}(G) + \frac{1}{G} = z$，恰得惊人的抵消：
  
$$
\frac{\sqrt{1 + 4G^2}}{G} = z \;\Longleftrightarrow\; 1 + 4G^2 = z^2 G^2 \;\Longleftrightarrow\; G_{\beta\boxplus\beta}(z) = \frac{1}{\sqrt{z^2 - 4}},
$$

  其中根号取使 $z \to +\infty$ 时 $G(z) \sim +1/z$ 的解析分支。

  **(c) Stieltjes 反演导出 arcsine 律。**
  令 $z = x + i\varepsilon$（$\varepsilon \to 0^+$）：
  
- 当 $|x| > 2$ 时，$(x + i\varepsilon)^2 - 4 \to x^2 - 4 > 0$，极限 $G$ 为实数，故 $\rho(x) = 0$；
- 当 $x \in (-2, 2)$ 时，因分支满足 $z = +R$ 时 $\arg = 0$，在上半平面解析延拓至 $x \in (-2, 2)$ 期间 $z - 2$ 辐角升至 $+\pi$ 而 $z + 2$ 辐角仍为 $0$，故 $\sqrt{z^2 - 4} \to +i\sqrt{4 - x^2}$。

  代回得 $G(x + i0^+) = \frac{1}{i\sqrt{4 - x^2}} = \frac{-i}{\sqrt{4 - x^2}}$，从而
  
$$
\rho(x) = -\frac{1}{\pi}\lim_{\varepsilon\to 0^+}\operatorname{Im} G(x + i\varepsilon) = \frac{1}{\pi\sqrt{4 - x^2}}\,\mathbf{1}_{(-2, 2)}(x),
$$

  其中等式按几乎处处理解。此密度的积分为 $\int_{-2}^2 \frac{\mathrm{d} x}{\pi\sqrt{4-x^2}} = 1$，已占全部概率质量，故没有奇异部分，特别是两个端点均无原子。

**22.6.** 六个端点的五种非交叉配对构成链路基。这组基并不正交。记 $\delta=2\cos(\pi/5)$，将配对 $p,q$ 上下粘合，若得到 $c$ 个闭环，就令 $G_{pq}=\delta^c$。对六个端点，共用 $0,1,3$ 条弧分别形成 $1,2,3$ 个环。由 Cholesky 分解 $G=U^*U$，将链路基矩阵 $E$ 换到正交归一基下得到 $UEU^{-1}$，这时可用通常的共轭转置检验自伴性。

```python
import numpy as np
from scipy import linalg

def demo_tl_rep():
    # q = exp(i pi / 5), delta = 2 cos(pi / 5) = phi, tau = 1 / (phi * phi)
    delta = 2.0 * np.cos(np.pi / 5.0)
    tau = 1.0 / (delta**2)
    # 5-dim link-state representation of TL4 on 6-point non-crossing pairings (C3 = 5)
    # 0: {(1,2),(3,4),(5,6)}, 1: {(1,2),(3,6),(4,5)}, 2: {(1,4),(2,3),(5,6)},
    # 3: {(1,6),(2,3),(4,5)}, 4: {(1,6),(2,5),(3,4)}
    pairings = [
        {(1, 2), (3, 4), (5, 6)},
        {(1, 2), (3, 6), (4, 5)},
        {(1, 4), (2, 3), (5, 6)},
        {(1, 6), (2, 3), (4, 5)},
        {(1, 6), (2, 5), (3, 4)},
    ]
    loops = {0: 1, 1: 2, 3: 3}
    gram = [[delta**loops[len(p & q)] for q in pairings]
            for p in pairings]
    U = linalg.cholesky(gram)
    def build_e(i):
        # 把匹配归一化为 sorted 元组集合
        norm = lambda s: frozenset(tuple(sorted(p)) for p in s)
        idx = {norm(p): k for k, p in enumerate(pairings)}
        M = np.zeros((5, 5))
        for col, p in enumerate(pairings):
            # 在左侧叠加盖帽 (i, i+1) 并将原配对中的 i, i+1 端点重连
            arcs = dict()
            for u, v in p:
                arcs[u], arcs[v] = v, u
            a, b = arcs[i], arcs[i + 1]
            if a == i + 1:
                # 形成闭环，乘以 delta，配对不变
                M[col, col] = delta
            else:
                new_p = {(min(u, v), max(u, v)) for u, v in p if i not in (u, v) and i + 1 not in (u, v)}
                new_p.add((min(i, i + 1), max(i, i + 1)))
                new_p.add((min(a, b), max(a, b)))
                M[idx[norm(new_p)], col] = 1.0
        return U @ (M / delta) @ linalg.inv(U)

    E = [build_e(i) for i in (1, 2, 3)]
    errs = [
        max(linalg.norm(a@a - a) for a in E),
        max(linalg.norm(a.conj().T - a) for a in E),
        max(linalg.norm(a@b@a - tau*a)
            for i, a in enumerate(E) for j, b in enumerate(E)
            if abs(i-j) == 1),
        linalg.norm(E[0]@E[2] - E[2]@E[0]),
    ]
    print("TL_4 errors:", [f"{e:.2e}" for e in errs])
    assert max(errs) < 1e-13

def demo_two_gue(N: int = 800, seed: int = 11):
    rng = np.random.default_rng(seed)
    def sample_gue():
        G = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
        return (G + G.conj().T) / (2.0 * np.sqrt(N))

    H1, H2 = sample_gue(), sample_gue()
    ev = linalg.eigvalsh(H1 + H2)
    m2, m4 = float(np.mean(ev**2)), float(np.mean(ev**4))
    alt = abs(np.trace(H1 @ H2 @ H1 @ H2) / N)
    print(f"N={N}, m2={m2:.5f}, m4={m4:.5f}, |alt|={alt:.5f}")
    # 等宽直方图，另计分箱范围外的特征值
    edges = np.linspace(-3, 3, 13)
    counts, _ = np.histogram(ev, bins=edges)
    u = np.clip(edges / np.sqrt(8), -1, 1)
    cdf = 0.5 + (np.arcsin(u) + u*np.sqrt(1-u*u))/np.pi
    print("Outside bins:", N - counts.sum())
    if N == 800:
        print("Left edge, observed mass, semicircle mass")
        for left, mass, theory in zip(edges[:-1], counts/N, np.diff(cdf)):
            print(f"{left:+.1f} {mass:.4f} {theory:.4f} " + "#"*round(200*mass))

if __name__ == "__main__":
    demo_tl_rep()
    for N in (200, 400, 800):
        demo_two_gue(N)
```

  本次运行中，三个投影的幂等性、自伴性、相邻三重乘积关系与远端对易性的最大残差均低于 $10^{-15}$。当 $N=200,400,800$ 时，交错矩的绝对值依次为 $0.00425,0.00196,0.00027$。在 $N=800$ 时，矩阵和的二、四阶矩为 $2.00265,7.99731$，与方差为 $2$ 的半圆律的 $2,8$ 接近。直方图中，例如 $[0,0.5)$ 的经验质量为 $0.1125$，理论质量约为 $0.1120$。这些数据与渐近自由性相符。
