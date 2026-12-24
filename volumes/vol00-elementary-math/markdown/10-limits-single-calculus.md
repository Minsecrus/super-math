# 第 10 章 极限、连续与一元微积分核心

> [!TIP] 局部线性化与无限细分的累加
> 一元微积分围绕两个互逆的极限过程展开：**微分**把弯曲的曲线在极小尺度上拉直为切线（局部线性逼近）；**积分**把不规则的面积切分成无数细窄矩形并求和累加。微积分基本定理揭示两者互为逆运算。本章以几何画面与严谨骨架梳理这一核心引擎，为卷三·第 1–6 章（实分析与 Lebesgue 测度）搭桥。

## 10.1 数列与函数极限：$\varepsilon$-$\delta$ 图像与连续性

### 10.1.1 数列极限、两大准则与自然常数 $e$

称数列 $\{a_n\}$ **收敛**于 $L \in {\mathbb{R}}$（记作 $\lim_{n\to\infty} a_n = L$），是指：对任意给定精度 $\varepsilon > 0$，总存在下标 $N \in {\mathbb{N}}$，使得只要 $n \ge N$ 就有 $|a_n - L| < \varepsilon$。两条高频判别准则是：

- **夹逼准则**：若对充分大的 $n$ 有 $b_n \le a_n \le c_n$ 且 $\lim b_n = \lim c_n = L$，则 $\lim a_n = L$（证明：取两列共用的 $N$ 使 $L - \varepsilon < b_n \le a_n \le c_n < L + \varepsilon$）。
- **单调有界准则**：单调递增且有上界（或递减且有下界）的实数列必收敛（它等价于实数的完备性，详见卷三·第 1 章）。

一个经典应用是自然常数 $e$ 的存在性：考察 $a_n \coloneqq (1 + \frac{1}{n})^n$。由二项式定理展开：

$$
a_n = 1 + 1 + \sum_{k=2}^n \frac{1}{k!}\left(1 - \frac{1}{n}\right)\left(1 - \frac{2}{n}\right)\cdots\left(1 - \frac{k-1}{n}\right).
$$

当 $n$ 增大时，每一项因子 $(1 - j/n)$ 变大且末尾多出一项正项，故 $a_n$ 严格递增；另一方面，每项括号均小于 $1$ 且对 $k \ge 2$ 有 $k! \ge 2^{k-1}$，故

$$
a_n \le 1 + 1 + \frac{1}{2} + \frac{1}{4} + \cdots + \frac{1}{2^{n-1}} < 1 + 2 = 3.
$$

由单调有界准则，极限 $e \coloneqq \lim_{n\to\infty}(1 + \frac{1}{n})^n$ 存在（约为 $2.718281828\ldots$）。

### 10.1.2 函数极限的 $\varepsilon$-$\delta$ 矩形盒图像与重要极限

写作 $\lim_{x\to x_0} f(x) = L$，严格定义（直接呼应第 2 章量词顺序）为：

$$
\forall \varepsilon > 0,\;\exists \delta > 0,\;\forall x,\quad 0 < |x - x_0| < \delta \implies |f(x) - L| < \varepsilon.
$$

几何上是一场“矩形盒挑战”：对手先在 $y = L$ 上下划出高为 $2\varepsilon$ 的水平带；你必须围绕 $x = x_0$ 找出一个宽为 $2\delta$ 的窄竖带（挖去 $x_0$ 本身），让函数图像在这个窄带里的部分**全部落进水平带内部**。

![矢量示意图](./figures/tikz-2b42877537.svg)

用单位圆面积夹逼立得重要极限 $\lim_{x\to 0}\frac{\sin x}{x} = 1$：对 $x \in (0, \frac{\pi}{2})$，对比内三角形、扇形与外切直角三角形面积：

$$
\frac{1}{2}\sin x < \frac{1}{2} x < \frac{1}{2}\tan x
  \;\Longrightarrow\; \cos x < \frac{\sin x}{x} < 1.
$$

因偶函数 $\frac{\sin(-x)}{-x} = \frac{\sin x}{x}$，不等式对 $x \in (-\frac{\pi}{2}, 0)$ 同样成立；当 $x \to 0$ 时 $\cos x \to 1$，由夹逼准则立得 $\lim_{x\to 0}\frac{\sin x}{x} = 1$。

### 10.1.3 连续性与闭区间三大性质

若 $\lim_{x\to x_0} f(x) = f(x_0)$，称 $f$ 在 $x_0$ 处**连续**。定义在闭区间 $[a, b]$ 上的连续函数具有三项全局性质（完整严格证明见卷三·第 2 章）：

1. **最值定理**：$f$ 在 $[a, b]$ 上必能取得最大值与最小值；
2. **介值定理**：若 $f(a) < c < f(b)$，必存在 $\xi \in (a, b)$ 使 $f(\xi) = c$（直观上由二分法不断把异号区间对半夹逼至一点）；
3. **一致连续直观**：整个 $[a, b]$ 上能找到一个*不依赖具体位置 $x$* 的统一 $\delta$（反例：开区间 $(0, 1)$ 上的 $1/x$ 越靠近 $0$ 越陡，无法用同一个 $\delta$ 控制全场）。

## 10.2 导数、中值定理与局部极值

### 10.2.1 导数、求导法则与局部线性逼近

若极限

$$
f'(x_0) \coloneqq \lim_{h\to 0} \frac{f(x_0 + h) - f(x_0)}{h}
$$

存在，称 $f$ 在 $x_0$ 处**可导**，等价于局部线性逼近式 $f(x_0 + h) = f(x_0) + f'(x_0)h + o(h)$（其中 $o(h)/h \to 0$）。由此一行证出**可导必连续**：当 $h \to 0$ 时 $f(x_0 + h) - f(x_0) = f'(x_0)h + o(h) \to 0$（但反之不成立，如 $|x|$ 在 $0$ 处连续却有尖角不可导）。

常用求导法则均由差商极限直接导出：

- **乘积法则**：$(uv)' = u'v + uv'$（技巧：分子加减中间项 $u(x+h)v(x)$ 拆成两项）；
- **商法则**：$(u/v)' = \frac{u'v - uv'}{v^2}$（$v \neq 0$）；
- **链式法则**：$(f \circ g)'(x) = f'(g(x))\,g'(x)$（用线性逼近最干净，避开 $g(x+h) = g(x)$ 除零陷阱：记 $\eta(k) = \frac{f(g(x)+k)-f(g(x))}{k} - f'(g(x))$ 并规定 $\eta(0) = 0$，取 $k = g(x+h) - g(x)$，则恒有 $f(g(x+h)) - f(g(x)) = [f'(g(x)) + \eta(k)]k$，除以 $h$ 令 $h \to 0$ 即得）；
- **反函数与隐函数**：$(f^{-1})'(y_0) = \frac{1}{f'(x_0)}$（$f'(x_0) \neq 0$）；方程 $F(x, y) = 0$ 求导时视 $y = y(x)$ 应用链式法则。

### 10.2.2 四大微分中值定理与 L'H\^opital 法则

微分中值定理把“区间两端整体变化”与“内部某点瞬时斜率”联系在一起：

> [!IMPORTANT] 定理 10.1（Fermat、Rolle、Lagrange 与 Cauchy 中值定理）
> 1. **Fermat 引理**：若 $f$ 在内点 $x_0$ 取局部极值且可导，则 $f'(x_0) = 0$。
> 2. **Rolle 定理**：若 $f$ 在 $[a, b]$ 连续、在 $(a, b)$ 可导，且 $f(a) = f(b)$，则存在 $\xi \in (a, b)$ 使 $f'(\xi) = 0$。
> 3. **Lagrange 中值定理**：若 $f$ 在 $[a, b]$ 连续、在 $(a, b)$ 可导，则存在 $\xi \in (a, b)$ 使
>
> $$
> f'(\xi) = \frac{f(b) - f(a)}{b - a}.
> $$
> 4. **Cauchy 中值定理**：若 $f, g$ 在 $[a, b]$ 连续、在 $(a, b)$ 可导，则存在 $\xi \in (a, b)$ 使
>
> $$
> \bigl(f(b) - f(a)\bigr) g'(\xi) = \bigl(g(b) - g(a)\bigr) f'(\xi).
> $$

**证明.** **(1)** 设 $x_0$ 为局部极大点。对小 $h > 0$，差商 $\frac{f(x_0+h)-f(x_0)}{h} \le 0$，故右极限 $f'(x_0) \le 0$；对小 $h < 0$，差商 $\ge 0$，故左极限 $f'(x_0) \ge 0$。两者夹得 $f'(x_0) = 0$（极小同理）。

  **(2)** 由最值定理，$f$ 在 $[a, b]$ 上取到最大值 $M$ 与最小值 $m$。若 $M = m$，则 $f$ 为常函数，任一点导数为 $0$。否则 $M$ 或 $m$ 中至少有一个不同于端点值 $f(a) = f(b)$，从而必在开区间内点 $\xi \in (a, b)$ 处取得；由 (1) 得 $f'(\xi) = 0$。

  **(4)** 构造辅助函数 $H(x) \coloneqq \bigl(f(b) - f(a)\bigr) g(x) - \bigl(g(b) - g(a)\bigr) f(x)$。它连续于 $[a, b]$、可导于 $(a, b)$，且直接代入端点可见

$$
H(a) = f(b)g(a) - g(b)f(a) = H(b).
$$

  由 (2) Rolle 定理，存在 $\xi \in (a, b)$ 使 $H'(\xi) = 0$，即得 (4)。

  **(3)** 在 (4) 中特取 $g(x) = x$ 即得。 $\blacksquare$

直接推论包括：若区间上 $f' \equiv 0$ 则 $f$ 为常数；若 $f' \ge 0$ 则 $f$ 单调不减；二阶导 $f'' \ge 0$ 则斜率递增，函数为**凸函数**（如第 5 章定义），驻点处 $f''(x_0) > 0$ 判定为严格局部极小，$f''(x_0) < 0$ 为严格局部极大（二阶导变号处为拐点）。

**L'H\^opital 法则**（$0/0$ 型）：若 $\lim_{x\to x_0} f(x) = \lim_{x\to x_0} g(x) = 0$，在 $x_0$ 的去心邻域内可导且 $g'(x) \neq 0$，并且 $\lim_{x\to x_0}\frac{f'(x)}{g'(x)} = L$ 存在，则 $\lim_{x\to x_0}\frac{f(x)}{g(x)} = L$。（证明：补定义 $f(x_0) = g(x_0) = 0$，对区间 $[x_0, x]$ 套用 Cauchy 中值定理得 $\frac{f(x)}{g(x)} = \frac{f'(\xi)}{g'(\xi)}$，当 $x \to x_0$ 时 $\xi \to x_0$。）

## 10.3 Riemann 积分、微积分基本定理与核心技巧

### 10.3.1 Riemann 和与微积分基本定理

将 $[a, b]$ 划分为 $a = x_0 < x_1 < \cdots < x_n = b$（子区间长 $\Delta x_i = x_i - x_{i-1}$），各段任取样本点 $\xi_i \in [x_{i-1}, x_i]$，若当最大步长 $\max \Delta x_i \to 0$ 时 **Riemann 和** $\sum_{i=1}^n f(\xi_i)\,\Delta x_i$ 趋向唯一极限，便定义为定积分 $\int_a^b f(x)\,\mathrm{d} x$（几何上即有向面积：轴上方为正、下方为负；连续函数在 $[a, b]$ 上必可积）。

![矢量示意图](./figures/tikz-9f89d5e5ba.svg)

> [!IMPORTANT] 定理 10.2（微积分基本定理（FTC））
> 设 $f$ 在闭区间 $[a, b]$ 上连续。
>
> 1. **第一形式（变上限积分求导）**：定义 $F(x) \coloneqq \int_a^x f(t)\,\mathrm{d} t$，则 $F$ 在 $[a, b]$ 上可导且 $F'(x) = f(x)$。
> 2. **第二形式（Newton–Leibniz 公式）**：若 $G$ 是 $f$ 的任意原函数（即 $G' = f$），则
>
> $$
> \int_a^b f(x)\,\mathrm{d} x = G(b) - G(a).
> $$

**证明.** **(1)** 固定 $x \in [a, b]$ 及小增量 $h \neq 0$（使 $x + h \in [a, b]$）。由积分区间可加性，

$$
\frac{F(x + h) - F(x)}{h} = \frac{1}{h}\int_x^{x+h} f(t)\,\mathrm{d} t.
$$

  记 $m_h, M_h$ 为 $f$ 在 $x$ 与 $x + h$ 闭区间上的最小值与最大值（最值定理保证存在），则 $m_h \le \frac{1}{h}\int_x^{x+h} f(t)\,\mathrm{d} t \le M_h$。因 $f$ 在 $x$ 连续，当 $h \to 0$ 时 $m_h \to f(x)$ 且 $M_h \to f(x)$，由夹逼准则即得 $F'(x) = f(x)$（端点取单侧导数）。

  **(2)** 既然 $G'(x) = f(x) = F'(x)$，则 $(G - F)' \equiv 0$。由中值定理推论，存在常数 $C$ 使 $G(x) = F(x) + C$。分别代入 $x = a$（注意 $F(a) = 0$）得 $C = G(a)$，再代 $x = b$ 得 $G(b) - G(a) = F(b) = \int_a^b f(x)\,\mathrm{d} x$。 $\blacksquare$

### 10.3.2 核心积分技巧与两类反常积分

- **换元法**：逆用链式法则，$\int f(g(x))g'(x)\,\mathrm{d} x = \int f(u)\,\mathrm{d} u$（定积分同步更换上下限 $g(a), g(b)$）。
- **分部积分**：逆用乘积法则，$\int u\,\mathrm{d} v = uv - \int v\,\mathrm{d} u$（适用于幂函数 $\times$ 指数/三角/对数，或推导递推式）。
- **有理分式部分分式分解**：先做多项式除法化成真分式，再把分母拆成一次因子 $(x - r)^m$ 与不可约二次因子 $(x^2 + px + q)^k$，例如 $\frac{1}{x^2 - 1} = \frac{1}{2}\bigl(\frac{1}{x-1} - \frac{1}{x+1}\bigr)$。
- **两类反常积分与 $p$-积分阈值**：


1. 无穷区间 $\int_1^\infty \frac{\mathrm{d} x}{x^p} = \lim_{R\to\infty}\left[\frac{x^{1-p}}{1-p}\right]_1^R$（$p \neq 1$；$p=1$ 时为 $\ln R$）：当且仅当 **$p > 1$ 收敛**（值为 $\frac{1}{p-1}$）；
2. 无界奇点 $\int_0^1 \frac{\mathrm{d} x}{x^p} = \lim_{\delta\to 0^+}\left[\frac{x^{1-p}}{1-p}\right]_\delta^1$：当且仅当 **$p < 1$ 收敛**（值为 $\frac{1}{1-p}$）。

  两者恰好在临界点 $p = 1$（即 $\ln x$ 边界）对偶分界。

## 10.4 代码镜像：差分误差与数值积分收敛阶

### Python：前向/中心差分浮点陷阱与矩形/梯形/Simpson 收敛阶

下方脚本比较前向差分 $O(h)$ 与中心差分 $O(h^2)$ 逼近 $\sin'(1) = \cos(1)$ 的误差变化，同时在 $\int_0^\pi \sin x\,\mathrm{d} x = 2$ 上对比左矩形、梯形与 Simpson 公式随子区间数 $n$ 加密的收敛速度。

```python
import math, numpy as np

f = math.sin
x0, exact_d = 1.0, math.cos(1.0)
print("--- Derivative error at x=1 ---")
for k in (1, 3, 5, 7, 10):
    h = 10.0 ** (-k)
    fwd = abs((f(x0 + h) - f(x0)) / h - exact_d)
    cen = abs((f(x0 + h) - f(x0 - h)) / (2 * h) - exact_d)
    print(f"h=1e-{k:2d}: fwd={fwd:.2e}, cen={cen:.2e}")

print("--- Integral of sin on [0, pi] (exact=2) ---")
for n in (10, 20, 40, 80):
    xs = np.linspace(0.0, math.pi, n + 1)
    h = math.pi / n
    ys = np.sin(xs)
    left = h * np.sum(ys[:-1])
    trap = h * (0.5 * ys[0] + np.sum(ys[1:-1]) + 0.5 * ys[-1])
    simp = (h / 3.0) * (ys[0] + 4 * np.sum(ys[1:-1:2]) + 2 * np.sum(ys[2:-2:2]) + ys[-1])
    print(f"n={n:2d}: left={abs(left-2):.2e}, trap={abs(trap-2):.2e}, simp={abs(simp-2):.2e}")
```

  **运行结果与观察**：中心差分在 $h = 10^{-5}$ 处达到约 $10^{-11}$ 极佳精度，但当 $h$ 缩至 $10^{-10}$ 时，由于双精度浮点相减**有效数字抵消**（卷十·第 1 章），误差反而反弹回 $10^{-7}$；在数值积分上，每次 $n$ 加倍，左矩形与梯形误差均缩小至约 $1/4$（因 $\sin 0 = \sin\pi$，左矩形公式在此与梯形公式完全重合，才从一阶提为二阶），而 Simpson 误差以约 $1/16$ 的速率四阶下降，在 $n = 80$ 时已达 $10^{-8}$ 量级。

> [!WARNING] L'H\^opital 法则的常见误用
> 只有当*求导后的比值极限 $\lim f'/g'$ 存在（或为 $\pm\infty$）*时，才能反推原比值极限存在。反例：$\lim_{x\to\infty} \frac{x + \sin x}{x}$ 显然等于 $1$（拆成 $1 + \frac{\sin x}{x}$）；但如果盲目套用 L'H\^opital 法则，会得到 $\frac{1 + \cos x}{1}$，它在 $0$ 与 $2$ 之间振荡、根本没有极限，切不可据此误判原极限不存在。

> [!NOTE] 从一元微积分走向卷三与卷十
> 本章的 $\varepsilon$-$\delta$ 语言、单调有界准则与连续函数性质在卷三·第 1–2 章升格为实数完备性等价环与紧致空间定理；Riemann 积分因无法容忍剧烈震荡函数与取极限换序，在卷三·第 4 章被更强大的 Lebesgue 积分接管；差分误差反弹与 Simpson 收敛阶则直连卷十·第 1、5 章浮点舍入分析与高阶求积。

## 本章习题

1. **10.1** **[基础]**
    (a) 用严格的 $\varepsilon$-$\delta$ 定义证明 $\lim_{x\to 3} x^2 = 9$（提示：先限制 $\delta \le 1$ 以控制因子 $|x + 3| \le 7$）；
    (b) 用重要极限 $\lim_{x\to 0}\frac{\sin x}{x} = 1$ 与半角公式计算 $\lim_{x\to 0}\frac{1 - \cos x}{x^2}$。
2. **10.2** **[基础]**
    (a) 曲线 $x^3 + y^3 = 6xy$（Descartes 叶形线）过点 $(3, 3)$，用隐函数求导法求出该点处的切线方程；
    (b) 不用 L'H\^opital 法则求出 $\lim_{x\to\infty}\frac{x + \cos x}{x - \sin x}$，并说明为何盲目使用 L'H\^opital 法则会失败。
3. **10.3** **[进阶]**
    利用微分中值定理或导数单调性证明以下三条常用分析不等式：
    (a) 对所有 $x \in {\mathbb{R}}$，$e^x \ge 1 + x$；
    (b) 对所有 $x > 0$，$\ln x \le x - 1$；
    (c) 函数 $g(x) = \frac{\sin x}{x}$ 在 $(0, \frac{\pi}{2})$ 上严格递减，并由此推出 Jordan 不等式 $\frac{2}{\pi}x \le \sin x \le x$（$x \in [0, \frac{\pi}{2}]$）。
4. **10.4** **[进阶]**
    计算下列三个积分：
    (a) $\int_0^1 x^2 e^x\,\mathrm{d} x$（分部积分）；
    (b) $\int \frac{\mathrm{d} x}{x^3 + x}$（部分分式分解）；
    (c) 反常积分 $\int_1^\infty \frac{\ln x}{x^2}\,\mathrm{d} x$（说明收敛性并求精确值）。
5. **10.5** **[挑战]**
    （**Wallis 递推公式**）令 $I_n \coloneqq \int_0^{\pi/2} \sin^n x\,\mathrm{d} x$（$n \ge 0$）。
    (a) 用分部积分证明递推关系 $I_n = \frac{n - 1}{n} I_{n-2}$（$n \ge 2$），并据此写出偶数项 $I_{2k}$ 与奇数项 $I_{2k+1}$ 的连乘积表达式；
    (b) 利用 $0 \le \sin x \le 1$ 推出夹逼不等式 $I_{2k+1} \le I_{2k} \le I_{2k-1}$，从而推导著名的 Wallis 乘积：

$$
\frac{\pi}{2} = \lim_{k\to\infty} \prod_{j=1}^k \frac{4j^2}{4j^2 - 1}.
$$
6. **10.6** **[编程]**
    编写 Python（NumPy）脚本完成两项数值实验：(a) 对 $I = \int_0^1 e^x\,\mathrm{d} x = e - 1$，分别在 $n = 8, 16, 32, 64$ 上运行左矩形、梯形与 Simpson 公式，用相邻误差比 $\log_2(e_n / e_{2n})$ 自动打印经验收敛阶（理论值应分别接近 $1, 2, 4$）；(b) 对 $f(x) = e^x$ 在 $x_0 = 0.5$ 处测试 $h = 10^{-1}, 10^{-2}, \dots, 10^{-12}$ 的中心差分误差，找到误差最小的“最优步长”数量级。
