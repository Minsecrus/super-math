# 第 11 章 Taylor 展开、级数与初等函数统一观

> [!TIP] 用多项式逼近光滑函数，用指数函数统一三角与双曲
> 初等函数看起来门类繁多——幂、指数、对数、三角、反三角、双曲。Taylor 级数把它们统一翻译成“无穷次多项式”；复指数 $e^{ix} = \cos x + i\sin x$ 更进一步将三角、双曲与振荡积分收编在同一个指数运算之下。本章直连卷三第 7 章（复幂级数与全纯函数）、卷九第 1–2 章（生成函数）与卷十第 5 章（逼近论）。

## 11.1 无穷级数敛散判别

### 11.1.1 部分和、调和级数发散与 $p$-级数

无穷级数 $\sum_{n=1}^\infty a_n$ 的和定义为**部分和**数列 $S_N \coloneqq \sum_{n=1}^N a_n$ 的极限 $\lim_{N\to\infty} S_N$。若级数收敛，必有一般项 $\lim_{n\to\infty} a_n = 0$（因为 $a_n = S_n - S_{n-1} \to S - S = 0$）。

然而逆命题不成立。最著名的反例是**调和级数** $\sum_{n=1}^\infty \frac{1}{n}$：按 $2$ 的幂次分块，

$$
1 + \frac{1}{2} + \underbrace{\left(\frac{1}{3} + \frac{1}{4}\right)}_{> 2\cdot\frac{1}{4} = \frac{1}{2}} + \underbrace{\left(\frac{1}{5} + \frac{1}{6} + \frac{1}{7} + \frac{1}{8}\right)}_{> 4\cdot\frac{1}{8} = \frac{1}{2}} + \cdots
$$

每块之和均大于 $\frac{1}{2}$，故部分和无界发散（精确增速约 $\ln N + \gamma$，其中 $\gamma \approx 0.5772$ 为 Euler–Mascheroni 常数）。

等比级数 $\sum_{n=0}^\infty ar^n$（$a \neq 0$）收敛当且仅当 $|r| < 1$，其和为 $\frac{a}{1 - r}$。

### 11.1.2 正项级数判别法与交错级数

当 $a_n \ge 0$ 时，部分和单调递增，收敛等价于部分和有上界。常用四条判别工具：

1. **比较与极限比较**：若 $0 \le a_n \le b_n$，大收则小收、小发则大发；若正项满足 $\lim \frac{a_n}{b_n} = c \in (0, \infty)$，则两级数同敛散。
2. **积分判别法**：若 $f(x) > 0$ 在 $[1, \infty)$ 连续递减且 $a_n = f(n)$，则 $\sum_{n=1}^\infty a_n$ 与反常积分 $\int_1^\infty f(x)\,\mathrm{d} x$ 同敛散（面积夹逼 $\int_1^{N+1} f \le \sum_{n=1}^N a_n \le a_1 + \int_1^N f$）。据此立得 **$p$-级数** $\sum_{n=1}^\infty \frac{1}{n^p}$ 收敛当且仅当 $p > 1$。

3. **比值判别法（d'Alembert）**：若 $\lim_{n\to\infty}\frac{a_{n+1}}{a_n} = \rho$，则 $\rho < 1$ 收敛、$\rho > 1$ 发散（$\rho = 1$ 无定论）。
4. **根值判别法（Cauchy）**：若 $\lim_{n\to\infty}\sqrt[n]{a_n} = \rho$，同样 $\rho < 1$ 收敛、$\rho > 1$ 发散。

对于正负交替的级数，有极为简洁的收敛判准：

> [!IMPORTANT] 定理 11.1（Leibniz 交错级数判别法）
> 若数列 $\{b_n\}$ 满足 $b_n \ge 0$、单调递减（$b_{n+1} \le b_n$）且 $\lim_{n\to\infty} b_n = 0$，则交错级数 $\sum_{n=1}^\infty (-1)^{n-1} b_n$ 收敛，且截断误差不超过首个被舍弃项：$|S - S_N| \le b_{N+1}$。

**证明.** 考察偶数项部分和 $S_{2k}$ 与奇数项部分和 $S_{2k-1}$：

$$
S_{2k+2} - S_{2k} = b_{2k+1} - b_{2k+2} \ge 0, \qquad
    S_{2k+1} - S_{2k-1} = -(b_{2k} - b_{2k+1}) \le 0.
$$

  因此 $\{S_{2k}\}$ 单调递增，$\{S_{2k-1}\}$ 单调递减，且恒有 $S_{2k} = S_{2k-1} - b_{2k} \le S_{2k-1}$。于是两者分别有上界 $S_1$ 与下界 $S_2$，由单调有界准则各自收敛；又因 $S_{2k-1} - S_{2k} = b_{2k} \to 0$，两者必趋向同一个极限 $S$，故 $\{S_N\}$ 收敛于 $S$。且 $S$ 始终夹在任意相邻两项 $S_N$ 与 $S_{N+1}$ 之间，故 $|S - S_N| \le |S_{N+1} - S_N| = b_{N+1}$。 $\blacksquare$

称 $\sum a_n$ **绝对收敛**，若 $\sum |a_n|$ 收敛（由 $0 \le a_n + |a_n| \le 2|a_n|$ 与比较判别法立知：绝对收敛必收敛）。若 $\sum a_n$ 收敛而 $\sum |a_n|$ 发散，称为**条件收敛**（如交错调和级数 $\sum_{n=1}^\infty \frac{(-1)^{n-1}}{n} = \ln 2$）。条件收敛级数不满足无限加法交换律——**Riemann 重排定理**指出，重排其项的次序可以得到*任意*预先指定的实数（或发散到 $\pm\infty$），见习题 11.3。

## 11.2 Taylor 公式、余项与局部阶数估算

### 11.2.1 Taylor 定理：Peano 与 Lagrange 余项

想在 $x_0$ 附近用一个 $n$ 次多项式 $P_n(x)$ 最好地拟合光滑函数 $f(x)$，只需让它们在 $x_0$ 处的函数值及直到 $n$ 阶的全部导数完全吻合，唯一解出 **Taylor 多项式**：

$$
P_n(x) \coloneqq \sum_{k=0}^n \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k.
$$

记余项为 $R_n(x) \coloneqq f(x) - P_n(x)$。

> [!IMPORTANT] 定理 11.2（带 Lagrange 余项的 Taylor 定理）
> 设 $f$ 在含 $x_0$ 与 $x$ 的闭区间上具有 $n$ 阶连续导数，并在开区间上具有 $n + 1$ 阶导数。则存在介于 $x_0$ 与 $x$ 之间的点 $\xi$，使得
>
> $$
> f(x) = \sum_{k=0}^n \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k + \frac{f^{(n+1)}(\xi)}{(n + 1)!}(x - x_0)^{n+1}.
> $$
>
>   若仅需局部渐近精度，则有 **Peano 余项**形式：$R_n(x) = o\bigl((x - x_0)^n\bigr)$（$x \to x_0$）。

**证明.** （$x = x_0$ 平凡；不妨设 $x > x_0$。）定义一个常数 $K$ 使得 $R_n(x) = K\frac{(x - x_0)^{n+1}}{(n + 1)!}$，然后构造关于 $t \in [x_0, x]$ 的辅助函数：

$$
\Phi(t) \coloneqq f(x) - \sum_{k=0}^n \frac{f^{(k)}(t)}{k!}(x - t)^k - K\frac{(x - t)^{n+1}}{(n + 1)!}.
$$

  检查两端点值：$\Phi(x) = f(x) - f(x) - 0 = 0$；$\Phi(x_0) = R_n(x) - K\frac{(x - x_0)^{n+1}}{(n + 1)!} = 0$。

  对 $\Phi(t)$ 求导，求和中的相邻项逐项裂项相消：

$$
\begin{aligned}
\Phi'(t) &= -\sum_{k=0}^n \frac{f^{(k+1)}(t)}{k!}(x - t)^k + \sum_{k=1}^n \frac{f^{(k)}(t)}{(k - 1)!}(x - t)^{k-1} + K\frac{(x - t)^n}{n!} \\
             &= \left(K - f^{(n+1)}(t)\right)\frac{(x - t)^n}{n!}.
\end{aligned}
$$

  由 Rolle 定理，存在 $\xi \in (x_0, x)$ 使 $\Phi'(\xi) = 0$。因 $(x - \xi)^n > 0$，立得 $K = f^{(n+1)}(\xi)$，回代即得 Lagrange 余项。Peano 余项只需对 $\frac{R_n(x)}{(x - x_0)^n}$ 连续使用 $n$ 次 L'Hôpital 法则即可（第 $n$ 次得到 $\frac{f^{(n)}(x) - f^{(n)}(x_0)}{n!} \to 0$）。 $\blacksquare$

### 11.2.2 常用 Maclaurin 展开、渐近记号与幂级数收敛半径

取 $x_0 = 0$ 称为 **Maclaurin 级数**。下表列出六个最常用的展开及其有效范围：




**表 11.1：六个基础初等函数的 Maclaurin 展开**


| 函数 | 幂级数展开 | 收敛区间 |
| --- | --- | --- |
| $e^x$ | $\sum_{n=0}^\infty \frac{x^n}{n!} = 1 + x + \frac{x^2}{2!} + \frac{x^3}{3!} + \cdots$ | $(-\infty, +\infty)$ |
| $\sin x$ | $\sum_{n=0}^\infty \frac{(-1)^n x^{2n+1}}{(2n+1)!} = x - \frac{x^3}{3!} + \frac{x^5}{5!} - \cdots$ | $(-\infty, +\infty)$ |
| $\cos x$ | $\sum_{n=0}^\infty \frac{(-1)^n x^{2n}}{(2n)!} = 1 - \frac{x^2}{2!} + \frac{x^4}{4!} - \cdots$ | $(-\infty, +\infty)$ |
| $\ln(1+x)$ | $\sum_{n=1}^\infty \frac{(-1)^{n-1} x^n}{n} = x - \frac{x^2}{2} + \frac{x^3}{3} - \cdots$ | $(-1, 1]$ |
| $\arctan x$ | $\sum_{n=0}^\infty \frac{(-1)^n x^{2n+1}}{2n+1} = x - \frac{x^3}{3} + \frac{x^5}{5} - \cdots$ | $[-1, 1]$ |
| $(1+x)^\alpha$ | $\sum_{n=0}^\infty \binom{\alpha}{n} x^n = 1 + \alpha x + \frac{\alpha(\alpha-1)}{2!}x^2 + \cdots$ | 随 $\alpha$ 而定 |

最后一行若 $\alpha$ 是非负整数，级数就是二项式定理中的有限和，对所有实数 $x$ 成立。其余实数 $\alpha$ 对应的收敛半径为 $1$，在 $x=1$ 处当且仅当 $\alpha>-1$ 收敛，在 $x=-1$ 处当且仅当 $\alpha>0$ 收敛。

**渐近记号**（$x \to x_0$ 时）：$f = o(g)$ 表示 $\lim \frac{f(x)}{g(x)} = 0$（高阶无穷小）；$f = O(g)$ 表示局部 $|f(x)| \le C|g(x)|$（同阶或更高阶）。例如利用 $\sin x = x - \frac{x^3}{6} + \frac{x^5}{120} + o(x^5)$，立刻算出

$$
\lim_{x\to 0}\frac{\sin x - x + x^3/6}{x^5} = \lim_{x\to 0}\frac{x^5/120 + o(x^5)}{x^5} = \frac{1}{120},
$$

免去了连续五次 L'Hôpital 求导。

对于一般幂级数 $\sum_{n=0}^\infty a_n (x - x_0)^n$，存在唯一的**收敛半径**（radius of convergence）$R \in [0, +\infty]$，使得 $|x - x_0| < R$ 内绝对收敛、$|x - x_0| > R$ 外发散（边界 $|x - x_0| = R$ 须单独判断）。若极限存在，比值或根值法给出

$$
R = \lim_{n\to\infty}\left|\frac{a_n}{a_{n+1}}\right| = \frac{1}{\limsup_{n\to\infty} |a_n|^{1/n}}
$$

（Cauchy–Hadamard 公式）。在开区间 $(x_0 - R, x_0 + R)$ 内，幂级数可以像有限多项式一样**逐项求导与逐项积分**，且新幂级数的收敛半径仍为 $R$（例如对 $\frac{1}{1+t^2} = \sum_{n=0}^\infty (-1)^n t^{2n}$ 从 $0$ 积到 $x$ 立得 $\arctan x$ 的展开）。

## 11.3 Euler 公式与初等函数的统一

### 11.3.1 从幂级数导出 Euler 公式 $e^{ix} = \cos x + i\sin x$

指数级数 $\sum_{n=0}^\infty \frac{z^n}{n!}$ 对*一切*复数 $z \in {\mathbb{C}}$ 都绝对收敛（由比值法 $\frac{|z|}{n+1} \to 0$），因此可直接用来定义复指数 $e^z$。将纯虚数 $z = ix$（$x \in {\mathbb{R}}$）代入，利用 $i^0 = 1, i^1 = i, i^2 = -1, i^3 = -i$ 四周期循环，将绝对收敛级数安全拆分为偶次实部与奇次虚部：

$$
\begin{aligned}
e^{ix} &= \sum_{n=0}^\infty \frac{(ix)^n}{n!}
          = \left(1 - \frac{x^2}{2!} + \frac{x^4}{4!} - \cdots\right) + i\left(x - \frac{x^3}{3!} + \frac{x^5}{5!} - \cdots\right) \\
         &= \cos x + i\sin x.
\end{aligned}
$$

这就是 **Euler 公式**（Euler's formula）。代入 $x = \pi$ 即得连结五个基本常数的恒等式 $e^{i\pi} + 1 = 0$。结合指数加法律 $e^{i(\alpha+\beta)} = e^{i\alpha} e^{i\beta}$，第 5 章的 de Moivre 定理与第 8 章的全部三角和差公式瞬间压缩为一行代数乘法；同时也解出

$$
\cos x = \frac{e^{ix} + e^{-ix}}{2}, \qquad \sin x = \frac{e^{ix} - e^{-ix}}{2i}.
$$

### 11.3.2 双曲函数与复指数求积分技巧

模仿上述两式，将虚指数换为实指数，即得**双曲余弦与双曲正弦**：

$$
\cosh x \coloneqq \frac{e^x + e^{-x}}{2}, \qquad \sinh x \coloneqq \frac{e^x - e^{-x}}{2}.
$$

它们满足 $\cosh^2 x - \sinh^2 x = 1$（参数化单位双曲线 $X^2 - Y^2 = 1$ 的右支，正如 $\cos, \sin$ 参数化单位圆）、$(\sinh x)' = \cosh x$ 与 $(\cosh x)' = \sinh x$。两者在复平面上实际上是同一个函数在不同轴上的切片：

$$
\cos x = \cosh(ix), \qquad \sin x = -i\sinh(ix).
$$

复指数还让三角积分大幅简化。例如计算 $\int e^{ax}\cos(bx)\,\mathrm{d} x$，不再需要两次分部积分回代，只需取 $\int e^{(a+ib)x}\,\mathrm{d} x$ 的实部：

$$
\begin{aligned}
\int e^{ax}\cos(bx)\,\mathrm{d} x
  &= \operatorname{Re}\!\left(\frac{e^{(a+ib)x}}{a + ib}\right) + C \\
  &= \operatorname{Re}\!\left(\frac{(a - ib)e^{ax}(\cos bx + i\sin bx)}{a^2 + b^2}\right) + C \\
  &= \frac{e^{ax}(a\cos bx + b\sin bx)}{a^2 + b^2} + C.
\end{aligned}
$$

## 11.4 代码：Taylor 误差、Runge 振荡与调和级数

### Python：Taylor 逼近精度、Runge 边缘振荡与调和级数对数增长

下方脚本验证三件经典现象：$\sin x$ 的 Taylor 多项式阶数升高时在 $x = 1$ 误差骤降；用等距节点多项式插值逼近 $f(x) = \frac{1}{1 + 25x^2}$ 在区间边缘出现剧烈 **Runge 振荡**；调和部分和 $H_n - \ln n$ 稳定收敛至 Euler–Mascheroni 常数 $\gamma$。

```python
import math, numpy as np

# 1) sin(1) 的 Taylor 多项式误差
x = 1.0
for deg in (1, 3, 5, 7, 9):
    approx = sum(((-1)**k) * (x**(2*k+1)) / math.factorial(2*k+1) for k in range((deg+1)//2))
    print(f"sin(1) deg={deg}: err={abs(approx - math.sin(1.0)):.2e}")

# 2) Runge 现象: 等距节点多项式插值有理钟形函数
f_runge = lambda t: 1.0 / (1.0 + 25.0 * t * t)
grid = np.linspace(-1.0, 1.0, 401)
for n in (6, 10, 14):
    nodes = np.linspace(-1.0, 1.0, n + 1)
    y_nodes = f_runge(nodes)
    coef = np.polyfit(nodes, y_nodes, n)
    max_err = float(np.max(np.abs(np.polyval(coef, grid) - f_runge(grid))))
    print(f"Runge equispaced n={n:2d}: max_err={max_err:.4f}")

# 3) 调和级数部分和减去对数逼近 gamma
for n in (10, 100, 1000, 10000):
    H = sum(1.0 / k for k in range(1, n + 1))
    print(f"n={n:5d}: H_n={H:.6f}, H_n - ln(n)={H - math.log(n):.8f}")
```

  **运行结果与观察**：$\sin(1)$ 的 $9$ 次 Taylor 多项式误差已降至 $2.5\times 10^{-8}$ 量级；而对光滑函数 $\frac{1}{1+25x^2}$ 做等距节点高次插值时，阶数从 $6$ 升至 $14$，最大误差显著上升至约 $7.19$（卷十第 5 章用 Chebyshev 节点抑制该现象）；调和部分和在 $n = 10000$ 时逼近 $\ln n + \gamma$（$\gamma \approx 0.57721566$）。

> [!WARNING] “无穷次可微”不等于“等于自己的 Taylor 级数”
> 函数 $f(x) = \begin{cases} e^{-1/x^2}, & x \neq 0, \\ 0, & x = 0 \end{cases}$ 在整个实数轴上无穷次可微，且它在 $x = 0$ 处的*每一阶*导数都等于 $0$（见习题 11.5）。因此它在 $0$ 处的 Taylor 级数是恒零级数 $0$，在任何 $x \neq 0$ 处都**不等于** $f(x)$。只有当余项 $R_n(x) \to 0$ 时，Taylor 级数才真正还原原函数（实解析 vs 光滑，卷三第 7 章解释原因在于复平面原点处存在本质奇点）。

> [!NOTE] 从级数与 Euler 公式走向卷三、卷九与卷十
> 本章的幂级数与复指数在卷三第 7 章升格为全纯函数、Laurent 级数与留数理论；形式幂级数系数匹配则直接演化为卷九第 1–2 章的生成函数与奇点渐近分析；Runge 振荡揭示“多项式逼近依赖节点选择”，直连卷十第 5 章 Chebyshev 逼近与样条理论。

## 本章习题

1. **11.1** **[基础]**
    判定下列四个级数的敛散性（写出所用判别法并区分绝对收敛与条件收敛）：
    (a) $\sum_{n=1}^\infty \frac{n}{2^n}$；
    (b) $\sum_{n=2}^\infty \frac{1}{n\ln n}$；
    (c) $\sum_{n=1}^\infty \frac{(-1)^{n-1}}{\sqrt{n}}$；
    (d) $\sum_{n=1}^\infty \frac{\sin n}{n^2}$。
2. **11.2** **[基础]**
    利用常用 Maclaurin 展开与小 $o$ 记号，不用 L'Hôpital 法则计算：
    (a) $\lim_{x\to 0}\frac{e^x - 1 - x - x^2/2}{x^3}$；
    (b) $\lim_{x\to 0}\frac{\ln(1+x) - \sin x}{x^2}$。
3. **11.3** **[进阶]**
    (a) 用带 Lagrange 余项的 Taylor 定理证明：若用 $P_n(1) = \sum_{k=0}^n \frac{1}{k!}$ 逼近 $e$，误差不超过 $\frac{3}{(n+1)!}$；据此确定保证误差 $< 10^{-6}$ 的最小 $n$；
    (b) （**条件收敛重排直觉**）已知交错调和级数 $S = 1 - \frac{1}{2} + \frac{1}{3} - \frac{1}{4} + \cdots = \ln 2$。将每一项写成“$1$ 个正项后面紧跟 $2$ 个负项”的重排级数：

$$
\left(1 - \frac{1}{2} - \frac{1}{4}\right) + \left(\frac{1}{3} - \frac{1}{6} - \frac{1}{8}\right) + \left(\frac{1}{5} - \frac{1}{10} - \frac{1}{12}\right) + \cdots
$$

    证明该重排级数恰好收敛到 $\frac{1}{2}\ln 2$（提示：先合并每组前两项 $1/(2k-1) - 1/(4k-2) = 1/(4k-2)$）。
4. **11.4** **[进阶]**
    (a) 确定幂级数 $\sum_{n=1}^\infty \frac{(-1)^n x^n}{n \cdot 3^n}$ 的收敛半径与完整收敛区间（逐个检查两个端点）；
    (b) 对 $\frac{1}{1 + t^2} = \sum_{n=0}^\infty (-1)^n t^{2n}$ 在 $[0, x]$ 上逐项积分推出 $\arctan x$ 的展开，并代入 $x = 1$ 得到 Gregory–Leibniz 公式 $\frac{\pi}{4} = 1 - \frac{1}{3} + \frac{1}{5} - \frac{1}{7} + \cdots$。
5. **11.5** **[挑战]**
    (a) 直接用绝对收敛级数 Cauchy 乘积（配合二项式定理）证明复指数函数 $E(z) \coloneqq \sum_{n=0}^\infty \frac{z^n}{n!}$ 满足加法公式 $E(z + w) = E(z) E(w)$；
    (b) 证明无穷次可微反例 $f(x) = e^{-1/x^2}$（$x \neq 0$），$f(0) = 0$ 满足 $f'(0) = f''(0) = 0$，并说明对任意 $k \ge 0$，$f^{(k)}(x)$ 在 $x \neq 0$ 处总形如 $P_k(1/x) e^{-1/x^2}$（$P_k$ 为多项式），从而由 $\lim_{u\to+\infty} u^m e^{-u} = 0$ 推出 $f^{(k)}(0) = 0$。
6. **11.6** **[编程]**
    编写 Python（NumPy）脚本完成三项实验：(a) 比较 Gregory–Leibniz 级数与 Machin 公式 $\frac{\pi}{4} = 4\arctan\frac{1}{5} - \arctan\frac{1}{239}$ 在前 $10$ 项与前 $1000$ 项时的 $\pi$ 近似误差；(b) 计算 $n = 10^2, 10^3, 10^4, 10^5$ 时的 $H_n - \ln n - \frac{1}{2n}$ 并观察它逼近 $\gamma = 0.5772156649\ldots$ 的速度；(c) 对 $f(x) = \frac{1}{1+25x^2}$ 对比 $n = 14$ 阶**等距节点**与 **Chebyshev 节点** $x_k = \cos\frac{(2k+1)\pi}{2(n+1)}$ 的最大插值误差。
