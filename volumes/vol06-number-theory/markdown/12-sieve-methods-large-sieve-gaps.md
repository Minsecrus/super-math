# 第 12 章 筛法理论：Brun 筛、Selberg 筛、大筛法与素数间隔

> [!TIP] 用权重近似筛选素数并突破奇偶性障碍
> 素数作为乘法生成元难以直接用加法或有限同余刻画，筛法的核心策略是以局部同余计数构造可计算的加权指示函数，从上方或下方逼近无小素因子整数的指示函数：
>
> 1. 在组合侧，截断 Eratosthenes–Legendre 容斥和得到 **Brun 纯筛**与组合筛，导出孪生素数倒数和收敛与 Brun–Titchmarsh 不等式，并揭示仅依赖 I 型等差数列信息时不可逾越的 **Selberg 奇偶性障碍**；
> 2. 在分析侧，以非负二次型取代交错 Möbius 权重的 **Selberg $\Lambda^2$-筛**经对角化给出封闭最优上界；通过线性算子对偶与极值函数建立的**解析大筛法**与**算术大筛法**直接支撑第 11 章的 Bombieri–Vinogradov 平均分布定理；
> 3. 在前沿侧，围绕容许 $k$-元组，剖析一维 GPY 权重在分布水平 $\theta = 1/2$ 处受限于常数 $4$ 的结构瓶颈，以及 **Maynard–Tao 多维光滑筛**如何借变分极大化在不超越 $\theta = 1/2$ 的前提下确立任意重有界素数间隔与 Polymath8b 界 $246$。

## 12.1 组合筛、Brun 定理与奇偶性障碍

> [!NOTE] 定义 12.1（筛问题公理与分布水平）
> 设 $\mathcal{A} = (a_n)_{n \ge 1}$ 为紧支非负实权序列（经典情形为有限整数集之指示函数），$\mathcal{P}$ 为给定的素数子集。对实数 $z \ge 2$，记
>
> $$
> P(z) \coloneqq \prod_{\substack{p < z \\ p \in \mathcal{P}}} p, \qquad
>   S(\mathcal{A}, \mathcal{P}, z) \coloneqq \sum_{\substack{n \ge 1 \\ \gcd(n, P(z)) = 1}} a_n.
> $$
>
> 对任意无平方因子正整数 $d \mid P(z)$，记同余子列和 $|\mathcal{A}_d| \coloneqq \sum_{d \mid n} a_n$，并假设其分解为
>
> $$
> |\mathcal{A}_d| = X\, g(d) + r_d, \tag{12.1}
> $$
>
> 其中 $X > 0$ 为总规模近似值，$g : {\mathbb{N}} \to [0, 1)$ 为**乘性密度函数**（multiplicative density function，满足 $g(1) = 1$ 且对 $p \in \mathcal{P}$ 有 $0 \le g(p) < 1$），$r_d$ 为**余项**（remainder term）。
>
> 1. 若存在常数 $\kappa > 0$ 与 $L \ge 1$ 使对一切 $2 \le w < z$ 满足
>
> $$
> \prod_{\substack{w \le p < z \\ p \in \mathcal{P}}} \bigl(1 - g(p)\bigr)^{-1}
>     \le \Bigl(\frac{\ln z}{\ln w}\Bigr)^\kappa
>         \Bigl(1 + \frac{L}{\ln w}\Bigr), \tag{12.2}
> $$
>
>   称 $\kappa$ 为该筛问题的**筛维数**（sieve dimension）。
> 2. 若对任意 $A > 0$ 均满足
>
> $$
> \sum_{\substack{d \le X^\theta / (\ln X)^{B(A)} \\ d \mid P(z)}} |r_d|
>     \ll_A \frac{X}{(\ln X)^A},
> $$
>
>   称 $\theta \in (0, 1]$ 为序列 $\mathcal{A}$ 的**分布水平**（level of distribution）。

依据 Möbius 恒等式 $\mathbf{1}_{\gcd(n, P(z))=1} = \sum_{d \mid \gcd(n, P(z))} \mu(d)$，代入 (12.1) 立刻给出 **Eratosthenes–Legendre 容斥公式**：

$$
S(\mathcal{A}, \mathcal{P}, z)
  = X \prod_{\substack{p < z \\ p \in \mathcal{P}}} \bigl(1 - g(p)\bigr)
    + \sum_{d \mid P(z)} \mu(d)\, r_d.
$$

记 $V(z) \coloneqq \prod_{p < z,\, p \in \mathcal{P}} (1 - g(p))$。在理想情形 $r_d = 0$ 下，主项恰为 $X V(z)$；然而当 $z$ 略大时，余项和包含 $2^{\pi(z)}$ 项。即便每个 $|r_d| \le 1$，只要 $z > 2\ln X$，平凡三角界 $2^{\pi(z)} \gg X^2$ 便远远压倒主项 $X V(z)$，这就是**容斥组合爆炸陷阱**。解决途径是用支集受控的截断权重替代精确的 Möbius 函数。

> [!NOTE] 定义 12.2（上界筛权与下界筛权）
> 设序列 $\lambda^\pm = (\lambda_d^\pm)_{d \mid P(z)}$ 满足 $\lambda_1^\pm = 1$ 且当 $d > D$ 时 $\lambda_d^\pm = 0$。若对一切正整数 $n \mid P(z)$ 均有
>
> $$
> \sum_{d \mid n} \lambda_d^- \;\le\; \mathbf{1}_{n = 1} \;\le\; \sum_{d \mid n} \lambda_d^+,
> $$
>
> 分别称 $\lambda^+$ 与 $\lambda^-$ 为筛截断界 $D$ 处的**上界筛权**（upper-bound sieve weights）与**下界筛权**（lower-bound sieve weights）。此时
>
> $$
> X \sum_{d \mid P(z)} \lambda_d^- g(d) - \sum_{d \le D} |\lambda_d^-|\,|r_d|
>   \le S(\mathcal{A}, \mathcal{P}, z)
>   \le X \sum_{d \mid P(z)} \lambda_d^+ g(d) + \sum_{d \le D} |\lambda_d^+|\,|r_d|.
> $$

最简洁的截断方案是按素因子个数 $\omega(d)$ 截断，即 **Brun 纯筛**（Brun's pure sieve）。尽管它并非最尖锐的组合筛，但已足以证明孪生素数倒数和收敛这一历史性结果。

> [!IMPORTANT] 定理 12.3（Brun 纯筛与 Brun 孪生素数定理）
> 1. **（Brun 纯筛）** 对任意正整数 $r \ge 1$，取
>
> $$
> \lambda_d^+ \coloneqq \mu(d)\,\mathbf{1}_{\omega(d) \le 2r}, \qquad
>     \lambda_d^- \coloneqq \mu(d)\,\mathbf{1}_{\omega(d) \le 2r - 1},
> $$
>
>   则 $\lambda^\pm$ 为合法的上下界筛权。若记 $S_g(z) \coloneqq \sum_{p < z,\, p \in \mathcal{P}} g(p)$ 且存在常数 $C \ge 1$ 使 $|r_d| \le C^{\omega(d)}$，则
>
> $$
> S(\mathcal{A}, \mathcal{P}, z)
>     = X V(z) \Bigl(1 + O\!\Bigl(\frac{S_g(z)^{2r}}{(2r)!\, V(z)}\Bigr)\Bigr)
>       + O\bigl((Cz)^{2r}\bigr).
> $$
> 2. **（Brun 定理）** 记 $\pi_2(x) \coloneqq |\{p \le x : p,\, p + 2 \text{ 均为素数}\}|$。则对充分大的 $x$ 有
>
> $$
> \pi_2(x) \ll x\Bigl(\frac{\ln\ln x}{\ln x}\Bigr)^2, \tag{12.3}
> $$
>
>   从而孪生素数倒数和收敛至有限的 **Brun 常数**（Brun's constant）
>
> $$
> B_2 \coloneqq \sum_{\substack{p \text{ prime} \\ p + 2 \text{ prime}}}
>     \Bigl(\frac{1}{p} + \frac{1}{p + 2}\Bigr) \approx 1.90216058 < \infty.
> $$

**证明.** (1) 设 $k \coloneqq \omega(\gcd(n, P(z)))$。当 $k = 0$ 时，$\sum_{d \mid 1} \lambda_d^\pm = 1$。当 $k \ge 1$ 时，由二项式系数的交错恒等式

$$
\sum_{j = 0}^{m} (-1)^j \binom{k}{j} = (-1)^m \binom{k - 1}{m},
$$

取 $m = 2r$ 时右端非负（$\ge 0 = \mathbf{1}_{k=0}$），取 $m = 2r - 1$ 时右端非正（$\le 0 = \mathbf{1}_{k=0}$），故 $\lambda^\pm$ 满足定义 12.2。

主项与 $X V(z)$ 之差受尾部绝对和所控：

$$
\Bigl|\sum_{\substack{d \mid P(z) \\ \omega(d) > m}} \mu(d) g(d)\Bigr|
  \le \sum_{j = m + 1}^\infty \sum_{\substack{d \mid P(z) \\ \omega(d) = j}} g(d)
  \le \sum_{j = m + 1}^\infty \frac{S_g(z)^j}{j!}.
$$

余项绝对和至多包含 $\sum_{j=0}^{2r} \binom{\pi(z)}{j} \le z^{2r}$ 个无平方因子 $d$，结合 $|r_d| \le C^{\omega(d)} \le C^{2r}$ 即得误差界 $O((Cz)^{2r})$（主项尾和在 $2r > e S_g(z)$ 时由几何级数主导为首项 $O(S_g(z)^{2r}/(2r)!)$）。

(2) 对孪生素数取 $\mathcal{A} \coloneqq \{n(n+2) : 1 \le n \le x\}$、$\mathcal{P}$ 为全部素数，$X = x$。同余 $n(n+2) \equiv 0 \pmod p$ 在 $p = 2$ 时有 $1$ 解，在奇素数 $p \ge 3$ 时有 $2$ 解，故 $g(2) = 1/2$、$g(p) = 2/p$（$p \ge 3$），且 $|r_d| \le 2^{\omega(d)}$（取 $C = 2$，筛维数 $\kappa = 2$）。由 Mertens 估计（见第 2 章），

$$
S_g(z) = 2\ln\ln z + O(1), \qquad
  V(z) = \frac{1}{2}\prod_{3 \le p < z}\Bigl(1 - \frac{2}{p}\Bigr) \asymp \frac{1}{(\ln z)^2}.
$$

现选定 $2r \coloneqq 2\lfloor 5\ln\ln x\rfloor$ 与 $z \coloneqq x^{1/(20\ln\ln x)}$。由 Stirling 下界 $(2r)! \ge (2r/e)^{2r}$ 及 $e S_g(z) / (2r) \le (2e + o(1))/10 < e^{-1/2}$，主项相对尾误差满足

$$
\frac{S_g(z)^{2r}}{(2r)!\, V(z)}
  \ll (\ln z)^2 \Bigl(\frac{e S_g(z)}{2r}\Bigr)^{2r}
  \ll (\ln x)^2 e^{-r} = o(1).
$$

另一方面，余项满足 $(2z)^{2r} \le (2x^{1/(20\ln\ln x)})^{10\ln\ln x} = 2^{10\ln\ln x} x^{1/2} = o\bigl(x / (\ln x)^2\bigr)$。注意 $\pi_2(x) \le z + S(\mathcal{A}, \mathcal{P}, z)$，代入 $V(z) \asymp (\ln z)^{-2} \asymp (\ln\ln x / \ln x)^2$ 即证 (12.3)。

最后由分部求和（Abel 求和）估计倒数和：

$$
\sum_{\substack{p \le x \\ p + 2 \in \mathcal{P}}} \frac{1}{p}
  = \frac{\pi_2(x)}{x} + \int_2^x \frac{\pi_2(t)}{t^2}\,\mathrm{d} t
  \ll 1 + \int_3^x \frac{(\ln\ln t)^2}{t(\ln t)^2}\,\mathrm{d} t.
$$

作代换 $u = \ln t$，右端积分化为 $\int_{\ln 3}^{\ln x} \frac{(\ln u)^2}{u^2}\,\mathrm{d} u < \infty$。因 $\frac{1}{p+2} < \frac{1}{p}$，级数 $B_2$ 绝对收敛。 $\blacksquare$

若按素因子大小分层而非单一截断 $\omega(d) \le 2r$，即得 **Brun 组合筛**与 **Iwaniec–Rosser 线性筛**：在线性筛（$\kappa = 1$）中，记筛选参数 $s \coloneqq \frac{\ln D}{\ln z}$，最优上下界分别趋近于 $X V(z) F(s)$ 与 $X V(z) f(s)$，其中连续函数 $F(s), f(s)$ 由微分延迟方程唯一确定，特别地：

$$
F(s) = \frac{2 e^\gamma}{s} \quad (0 < s \le 3), \qquad
  f(s) = \begin{cases}
    0, & 0 < s \le 2, \\
    \dfrac{2 e^\gamma \ln(s - 1)}{s}, & 2 \le s \le 4.
  \end{cases}
$$

此处 $\gamma \approx 0.57721566$ 为 Euler 常数。注意到下界函数 $f(s)$ 在 $s \le 2$ 时恒为零（**筛选极限** $\beta = 2$），而上界函数 $F(2) = e^\gamma$ 与 Mertens 渐近 $V(z) \sim \frac{e^{-\gamma}}{\ln z}$ 相乘恰好在 $z = D^{1/2}$ 处消去 $e^\gamma$ 并留下因子 $2$：

$$
X V(z) F(2) \sim X \cdot \frac{e^{-\gamma}}{\frac{1}{2}\ln D} \cdot e^\gamma = \frac{2 X}{\ln D}.
$$

这正是著名 **Brun–Titchmarsh 不等式**中系数 $2$ 的深层来源（对等差数列 $n \equiv a \pmod q$，分布规模约为 $D \approx x/q$，故 $\pi(x; q, a) \le \frac{2x}{\varphi(q)\ln(x/q)}$，其严格推导见第 12.2 节推论 12.7）。

为何线性筛下界 $f(s)$ 在 $s = 2$ 处戛然而止，而上界 $F(s)$ 始终难以把因子 $2$ 压低至 $1$？这并非技巧不足，而是由乘性结构决定的固有障碍。

> [!IMPORTANT] 定理 12.4（Selberg 奇偶性障碍）
> 设 $\lambda(n) \coloneqq (-1)^{\Omega(n)}$ 为 Liouville 函数（$\Omega(n)$ 为 $n$ 计重数的素因子个数）。定义两个定义在 $[1, x]$ 上的非负序列
>
> $$
> a_n^+ \coloneqq 1 + \lambda(n), \qquad a_n^- \coloneqq 1 - \lambda(n)
>   \qquad (1 \le n \le x).
> $$
>
> 则：
>
> 1. $a_n^+$ 仅支集于含偶数个素因子的整数，从而对一切素数 $p$ 恒有 $a_p^+ = 0$；$a_n^-$ 仅支集于含奇数个素因子的整数，从而对一切素数 $p$ 恒有 $a_p^- = 2$。
> 2. 对任意固定的分布水平 $\theta < 1$ 与任意 $A > 0$（以及每个无平方因子 $d \le x^\theta$，在等价的广义 Riemann 假设或 Bombieri–Vinogradov 对应平均 $\theta = 1/2$ 下），$\mathcal{A}^+$ 与 $\mathcal{A}^-$ 满足完全相同的 I 型同余主项 $g(d) = 1/d$ 与可忽略余项：
>
> $$
> \sum_{\substack{n \le x \\ d \mid n}} a_n^\pm = \frac{x}{d} + r_d^\pm, \qquad
>     \sum_{d \le x^{1/2} / (\ln x)^B} |r_d^\pm| \ll_A \frac{x}{(\ln x)^A}.
> $$
> 3. 因此，任何仅依赖 I 型整除公理 (12.1)（不区分奇偶素因子个数）的通用筛法，对素数计数的最尖锐下界恒为 $0$，最尖锐上界恒不优于真实密度的 $2$ 倍。

**证明.** (1) 对素数 $p$ 有 $\Omega(p) = 1$，故 $\lambda(p) = -1$，立即得 $a_p^+ = 0$ 与 $a_p^- = 2$；对两素数乘积 $p_1 p_2 \in P_2$ 则有 $\lambda(p_1 p_2) = +1$，故 $a_{p_1 p_2}^+ = 2$、$a_{p_1 p_2}^- = 0$。

(2) 考察余项 $r_d^\pm = \pm \sum_{m \le x/d} \lambda(dm) + O(1) = \pm \lambda(d) \sum_{m \le x/d} \lambda(m) + O(1)$，其中使用了 $\lambda$ 的完全乘性。在 $\operatorname{Re}(s) > 1$ 上有 Dirichlet 级数恒等式

$$
\sum_{n = 1}^\infty \frac{\lambda(n)}{n^s} = \frac{\zeta(2s)}{\zeta(s)}.
$$

由素数定理（第 2 章无零点区域）给出经典相消界 $\bigl|\sum_{m \le y} \lambda(m)\bigr| \ll_A y / (\ln(y + 2))^A$ 对一切 $y \ge 1$ 成立（无条件成立，且在任意 $\theta < 1$ 下对 $d \le x^\theta$ 均有 $y = x/d \ge x^{1-\theta}$）。代入并对 $d \le x^\theta$ 求和得

$$
\sum_{d \le x^\theta} |r_d^\pm|
  \ll_A \sum_{d \le x^\theta} \frac{x}{d\,(\ln(x/d))^A} + x^\theta
  \ll_A \frac{x}{(\ln x)^{A - 1}}.
$$

故对任意 $\theta < 1$，$\mathcal{A}^+$ 与 $\mathcal{A}^-$ 甚至无条件地共享完全一致的 I 型分布水平与密度函数 $g(d) = 1/d$。

(3) 若存在仅依据公理 (12.1)（且分布水平 $\theta < 1$）输出的通用界 $c_- \frac{x}{\ln x} \le \sum_{p \le x} a_p \le c_+ \frac{x}{\ln x}$，分别代入 $a_n^+$（$\sum a_p^+ = 0$）与 $a_n^-$（$\sum a_p^- = 2\pi(x) \sim 2x/\ln x$）立刻迫使 $c_- \le 0$ 且 $c_+ \ge 2$。 $\blacksquare$

#### 例 12.5（突破奇偶性障碍的两类现代路径）

定理 12.4 说明，要从筛法中提取素数（而非 $P_2$ 几乎素数），必须引入超越 I 型整除性的额外算术信息：

1. **Chen $1 + 2$ 加权转换筛**：为证明对充分大偶数 $2N$ 存在素数 $p$ 使 $2N - p \in P_2$（至多两个素数之积，同理对 $p + 2 \in P_2$），在 $\mathcal{A} = \{2N - p : p < 2N\}$ 上选取筛限 $z = (2N)^{1/10}$、$y = (2N)^{1/3}$，以 Richert 加权筛给出含至多 $3$ 个素因子的下界，再单独扣除形如 $2N - p = q_1 q_2 q_3$（$z \le q_1 < y \le q_2 \le q_3$）的三素数乘积项。关键的**角色转换**是将扣除项重写为对序列 $\mathcal{B} \coloneqq \{2N - q_1 q_2 q_3\}$ 筛选素数 $p$ 的**上界**问题——这一上界不受奇偶性下界为零的限制，配合 Bombieri–Vinogradov 定理（$\theta = 1/2$）将其压低到严格小于主项下界，从而净剩正数量的 $P_2$ 解。
2. **I/II 型双线性素数筛与大素数筛选阈值**：当除 I 型和（范围 $m \le x^\gamma$）外，还拥有双线性 II 型和估计

$$
\Bigl|\sum_{\substack{(x/2)^\theta < m \le x^{\theta + \nu} \\ x/2 < mn \le x}}
      \xi_m \kappa_n (a_{mn} - b_{mn})\Bigr| \le \frac{x}{(\ln x)^B}
$$

  （$|\xi_m| \le \tau^B(m),\, |\kappa_n| \le \tau^B(n)$）时，双线性结构耦合了两个相近尺度的因子，有效打破 Liouville 函数 $\lambda(mn) = \lambda(m)\lambda(n)$ 在单变量上的奇偶隐蔽。当 $\gamma + \nu > 1$ 时 Vaughan 恒等式直接给出素数渐近；而即便 $\gamma + \nu \le 1$，通过高维单步优化筛仍可确定保证 $\sum_p a_p \ge c_- \sum_p b_p$（$c_- > 0$）的参数区域，且对任意 $\gamma < 1$ 都存在严格的最小 II 型宽度 $\nu_0(\gamma) > 0$ 使 $\nu \le \nu_0(\gamma)$ 时必有类 Liouville 反例令 $c_- = 0$。另一方面，当筛素数集 $\mathcal{P}^c$ 包含超过 $\sqrt{x}$ 的大素数时，记 $\Psi(x; \mathcal{P}) \coloneqq |\{n \le x : p \mid n \Rightarrow p \in \mathcal{P}\}|$，其最坏情形受 Dickman–de Bruijn 函数 $\rho(u)$ 下界制约（$u \rho'(u) = -\rho(u-1)$），而大素数筛选保持预期量级 $\Psi(x; \mathcal{P}) \asymp x \prod_{p \notin \mathcal{P}}(1-1/p)$ 的核心判据在于尾部倒数和 $\sum_{p \in \mathcal{P},\, p > x^{1/e^v}} 1/p$ 是否严格超过临界阈值 $1$。

## 12.2 Selberg $\Lambda^2$-筛与解析大筛法

与组合筛通过繁复的容斥截断维持符号交替不同，Selberg 提出用完全平方强制保证上界权重的非负性，将筛上界优化转化为一个可精确对角化的正定二次型极小值问题。

> [!IMPORTANT] 定理 12.6（Selberg $\Lambda^2$-上界筛）
> 在定义 12.1 的筛问题框架下，任取截断参数 $D \ge 1$ 与 $z \ge 2$。对无平方因子 $m \mid P(z)$ 定义正乘性函数
>
> $$
> h(m) \coloneqq \prod_{p \mid m} \frac{g(p)}{1 - g(p)}, \qquad
>   G(D, z) \coloneqq \sum_{\substack{m \le D \\ m \mid P(z)}} h(m).
> $$
>
> 则存在满足 $\lambda_1 = 1$、$\lambda_d = 0$（当 $d > D$ 或 $d \nmid P(z)$）且 $|\lambda_d| \le 1$ 的最优实权重 $(\lambda_d)$，给出筛上界
>
> $$
> S(\mathcal{A}, \mathcal{P}, z)
>   \;\le\; \frac{X}{G(D, z)}
>     + \sum_{\substack{d_1, d_2 \le D \\ d_1, d_2 \mid P(z)}}
>       |\lambda_{d_1} \lambda_{d_2}|\,|r_{[d_1, d_2]}|. \tag{12.4}
> $$

**证明.** 对任意满足 $\lambda_1 = 1$ 且支集在 $\{d \le D : d \mid P(z)\}$ 的实数列 $(\lambda_d)$，总有逐点非负上界

$$
\mathbf{1}_{\gcd(n, P(z)) = 1}
  \;\le\; \Bigl(\sum_{d \mid n} \lambda_d\Bigr)^2,
$$

因当 $\gcd(n, P(z)) = 1$ 时右端仅余 $d = 1$ 项 $\lambda_1^2 = 1$，其余情形为实数平方故非负。对 $n$ 加权求和并展开平方，交换求和次序得

$$
\begin{aligned}
S(\mathcal{A}, \mathcal{P}, z)
  &\le \sum_{n \ge 1} a_n \Bigl(\sum_{d \mid n} \lambda_d\Bigr)^2
   = \sum_{d_1, d_2 \le D} \lambda_{d_1}\lambda_{d_2} |\mathcal{A}_{[d_1, d_2]}| \\
  &= X \underbrace{\sum_{d_1, d_2 \le D} \lambda_{d_1}\lambda_{d_2} g([d_1, d_2])}_{\eqqcolon\, Q(\lambda)}
     + \sum_{d_1, d_2 \le D} \lambda_{d_1}\lambda_{d_2} r_{[d_1, d_2]}.
\end{aligned}
$$

利用 $g$ 的乘性，对无平方因子 $d_1, d_2 \mid P(z)$ 有 $g([d_1, d_2]) = \frac{g(d_1) g(d_2)}{g(\gcd(d_1, d_2))}$。又由 $h$ 的定义，对任意无平方因子 $r \mid P(z)$ 成立恒等式

$$
\sum_{m \mid r} \frac{1}{h(m)}
  = \prod_{p \mid r} \Bigl(1 + \frac{1 - g(p)}{g(p)}\Bigr)
  = \prod_{p \mid r} \frac{1}{g(p)} = \frac{1}{g(r)}.
$$

将其代入 $r = \gcd(d_1, d_2)$ 并交换求和次序，立刻将二次型 $Q(\lambda)$ 精确对角化：

$$
\begin{aligned}
Q(\lambda)
  &= \sum_{d_1, d_2 \le D} \lambda_{d_1}\lambda_{d_2} g(d_1) g(d_2)
     \sum_{\substack{m \mid d_1,\, m \mid d_2}} \frac{1}{h(m)} \\
  &= \sum_{\substack{m \le D \\ m \mid P(z)}} \frac{1}{h(m)}
     \Bigl(\sum_{\substack{d \le D,\, m \mid d \\ d \mid P(z)}} \lambda_d g(d)\Bigr)^2
   = \sum_{\substack{m \le D \\ m \mid P(z)}} \frac{y_m^2}{h(m)},
\end{aligned}
$$

其中作上三角可逆线性变换

$$
y_m \coloneqq \sum_{\substack{d \le D,\, m \mid d \\ d \mid P(z)}} \lambda_d g(d). \tag{12.5}
$$

由 Möbius 反演，从 (12.5) 唯一反解出

$$
\lambda_d g(d) = \sum_{\substack{m \le D,\, d \mid m \\ m \mid P(z)}} \mu(m/d)\, y_m. \tag{12.6}
$$

特别地，取 $d = 1$（$g(1) = 1$），归一化约束 $\lambda_1 = 1$ 化为线性约束 $\sum_{m \le D,\, m \mid P(z)} \mu(m)\, y_m = 1$。由 Cauchy–Schwarz 不等式，

$$
1 = \Bigl(\sum_{\substack{m \le D \\ m \mid P(z)}} \mu(m)\, y_m\Bigr)^2
  \le \Bigl(\sum_{\substack{m \le D \\ m \mid P(z)}} h(m)\Bigr)
      \Bigl(\sum_{\substack{m \le D \\ m \mid P(z)}} \frac{y_m^2}{h(m)}\Bigr)
  = G(D, z)\, Q(\lambda).
$$

等号成立当且仅当对一切 $m \le D$（$m \mid P(z)$）取 $y_m = \frac{\mu(m) h(m)}{G(D, z)}$，此时 $Q(\lambda)$ 达到严格极小值 $1 / G(D, z)$。代回 (12.6) 即得显式最优权重

$$
\lambda_d
  = \frac{\mu(d)}{G(D, z)\prod_{p \mid d}(1 - g(p))}
    \sum_{\substack{r \le D/d,\, (r, d) = 1 \\ r \mid P(z)}} h(r). \tag{12.7}
$$

有界性 $|\lambda_d| \le 1$ 的完整验证及矩阵分解视角见习题 12.3，代入余项绝对值界即证 (12.4)。 $\blacksquare$

> [!IMPORTANT] 推论 12.7（Selberg 筛导出 Brun–Titchmarsh 渐近界）
> 设 $1 \le q < x$、$\gcd(a, q) = 1$ 且 $y \ge 0$。则对任意 $D \ge 2$ 均有
>
> $$
> \pi(y + x; q, a) - \pi(y; q, a)
>   \;\le\; \frac{x}{\varphi(q)\ln D} + D^2 + D.
> $$
>
> 特别地，当 $x / q \to \infty$ 时取 $D = (x/q)^{1/2} / (\ln(x/q))^2$，即得
>
> $$
> \pi(y + x; q, a) - \pi(y; q, a)
>   \;\le\; \frac{\bigl(2 + o(1)\bigr)\, x}{\varphi(q)\ln(x/q)}.
> $$

**证明.** 取 $\mathcal{A} = \{n \in (y, y+x] : n \equiv a \pmod q\}$、$\mathcal{P} = \{p : p \nmid q\}$ 与 $z = D$。对无平方因子 $d \mid P(D)$ 有 $(d, q) = 1$，故 $|\mathcal{A}_d| = \frac{x}{qd} + r_d$（$X = x/q,\, g(d) = 1/d,\, |r_d| \le 1$），且 $h(m) = \prod_{p \mid m} \frac{1}{p - 1} = \frac{1}{\varphi(m)}$。由 Euler 乘积展开，每个正整数 $n \le D$ 唯一分解为 $n = n_1 n_2$（$n_1$ 仅含 $q$ 的素因子，$(n_2, q) = 1$，且 $n_2$ 的无平方因子核 $m \le D$ 满足 $(m, q) = 1$），故

$$
\begin{aligned}
\frac{q}{\varphi(q)} G_q(D)
  &= \Bigl(\prod_{p \mid q} \sum_{e \ge 0} \frac{1}{p^e}\Bigr)
     \Bigl(\sum_{\substack{m \le D \\ (m, q) = 1}} \mu^2(m)
       \prod_{p \mid m} \sum_{f \ge 1} \frac{1}{p^f}\Bigr) \\
  &\ge \sum_{n \le D} \frac{1}{n} > \ln D.
\end{aligned}
$$

从而 $G_q(D) > \frac{\varphi(q)}{q}\ln D$。因落入 $(y, y+x]$ 的素数至多有 $D$ 个 $\le D$，结合定理 12.6 与 $|\lambda_d| \le 1$（余项和至多 $D^2$）即得所证不等式；令 $D = (x/q)^{1/2} / (\ln(x/q))^2$ 使 $D^2 = o(x / (q \ln(x/q)))$ 而 $\ln D \sim \frac{1}{2}\ln(x/q)$，常数因子 $2$ 由此自然涌现。 $\blacksquare$

> **注 12.8（光滑截断 Möbius 权重与高阶矩临界光滑度）**：
考察公式 (12.7) 在典型 $\kappa$ 维筛问题中的渐近行为：由于 $\sum_{r \le D/d} h(r) \asymp (\ln(D/d))^\kappa$ 而 $G(D) \asymp (\ln D)^\kappa$，Selberg 最优权重渐近表现为**光滑截断 Möbius 权重**（smoothed sieve weights）

$$
\lambda_d \approx \mu(d)\Bigl(\frac{\ln(D/d)}{\ln D}\Bigr)^\kappa \qquad (d \le D).
$$

一般地，对支集含于 $(-\infty, 1]$ 的函数 $f$，定义光滑 Möbius 因子和 $M_f(n; R) \coloneqq \sum_{d \mid n} \mu(d) f(\ln d / \ln R)$。研究表明，当取幂型光滑 $f(t) = (1 - t)_+^A$ 并考察其 $2k$ 阶矩 $\sum_{n \le x} M_f(n; R)^{2k}$ 时，存在精确的光滑度相变阈值

$$
A_k \coloneqq \frac{1}{2k}\binom{2k}{k} - 1
$$

（如 $k = 1$ 时 $A_1 = 0$ 对应二阶矩仅需 $A > 0$，但 $k = 2$ 时 $A_2 = 1/2$）：仅当 $A > A_k$ 时，高阶矩的主导贡献才真正来自仅含大素因子的整数；若 $A$ 过小（例如尖锐截断 $f = \mathbf{1}_{(-\infty, 1]}$），则含众多小素因子的合数将反客为主。这一光滑化机制正是第 12.3 节多维光滑筛权重的结构基石。

接下来转向筛法的另一核心解析引擎——**大筛法**（large sieve）。它不再逐一筛除单个剩余类，而是借助调和分析中的准正交性，一次性控制指数和在全部低分母有理点上的平方平均。先准备两个基础引理（约定记号 $e(\theta) \coloneqq e^{2\pi i \theta}$）。

> [!IMPORTANT] 引理 12.9（Gallagher 微分引理与算子对偶原理）
> 1. **（Gallagher 一维 Sobolev 引理）** 设 $f \in C^1([x_0 - \delta/2, x_0 + \delta/2])$（$\delta > 0$）。则
>
> $$
> |f(x_0)| \;\le\; \frac{1}{\delta}\int_{x_0 - \delta/2}^{x_0 + \delta/2} |f(t)|\,\mathrm{d} t
>       + \frac{1}{2}\int_{x_0 - \delta/2}^{x_0 + \delta/2} |f'(t)|\,\mathrm{d} t. \tag{12.8}
> $$
> 2. **（线性算子对偶原理）** 设 $T : {\mathbb{C}}^N \to {\mathbb{C}}^R$ 为有限维线性映射，$T^* : {\mathbb{C}}^R \to {\mathbb{C}}^N$ 为其共轭转置。则存在常数 $\Delta > 0$ 使对一切 $a \in {\mathbb{C}}^N$ 有 $\|Ta\|_2^2 \le \Delta \|a\|_2^2$，当且仅当对一切 $c \in {\mathbb{C}}^R$ 有 $\|T^* c\|_2^2 \le \Delta \|c\|_2^2$。

**证明.** (1) 记 $a = x_0 - \delta/2,\, b = x_0 + \delta/2$。对 $t \in [x_0, b]$ 写 $f(x_0) = f(t) - \int_{x_0}^t f'(u)\,\mathrm{d} u$，对 $t \in [a, x_0]$ 写 $f(x_0) = f(t) + \int_t^{x_0} f'(u)\,\mathrm{d} u$。对 $t \in [a, b]$ 取平均并交换积分次序得

$$
f(x_0) = \frac{1}{\delta}\int_a^b f(t)\,\mathrm{d} t
  - \frac{1}{\delta}\int_{x_0}^b (b - u) f'(u)\,\mathrm{d} u
  + \frac{1}{\delta}\int_a^{x_0} (u - a) f'(u)\,\mathrm{d} u.
$$

因积分核 $\frac{b - u}{\delta}$ 与 $\frac{u - a}{\delta}$ 均介于 $[0, 1/2]$，取绝对值即证 (12.8)。(2) 由 Cauchy–Schwarz 与伴随关系 $\langle Ta, c \rangle = \langle a, T^* c \rangle$ 立得 $\|T\| = \sup_{\|a\|_2 = \|c\|_2 = 1} |\langle Ta, c\rangle| = \|T^*\|$。 $\blacksquare$

> [!IMPORTANT] 定理 12.10（解析大筛法不等式）
> 设 $(a_n)_{n = M + 1}^{M + N}$ 为任意复数列，记指数和 $S(\alpha) \coloneqq \sum_{n = M + 1}^{M + N} a_n e(n\alpha)$。设实数 $\alpha_1, \dots, \alpha_R \in {\mathbb{R}}/{\mathbb{Z}}$ 满足 $\delta$-**良分离条件**（$\delta$-well-spaced）：对一切 $r \neq s$ 有 $\|\alpha_r - \alpha_s\|_{{\mathbb{R}}/{\mathbb{Z}}} \ge \delta$（其中 $\|t\|_{{\mathbb{R}}/{\mathbb{Z}}} \coloneqq \min_{k \in {\mathbb{Z}}} |t - k|$ 且 $0 < \delta \le 1/2$）。则
>
> $$
> \sum_{r = 1}^R \bigl|S(\alpha_r)\bigr|^2
>   \;\le\; \bigl(N - 1 + \delta^{-1}\bigr)\sum_{n = M + 1}^{M + N} |a_n|^2. \tag{12.9}
> $$
>
> 特别地，取全部 Farey 分数 $a/q$（$1 \le q \le Q,\, 1 \le a \le q,\, \gcd(a, q) = 1$），因相异分数满足 $|a/q - a'/q'| \ge \frac{1}{qq'} \ge Q^{-2}$，取 $\delta = Q^{-2}$ 即得经典形式
>
> $$
> \sum_{q \le Q} \sum_{\substack{a = 1 \\ \gcd(a, q) = 1}}^q
>   \Bigl|S\!\Bigl(\frac{a}{q}\Bigr)\Bigr|^2
>   \;\le\; \bigl(N - 1 + Q^2\bigr) \sum_{n = M + 1}^{M + N} |a_n|^2. \tag{12.10}
> $$

**证明.** 通过给 $a_n$ 乘以模为 $1$ 的相位因子，不失一般性设求和指标对称平移为 $n \in [-L, L] \cap {\mathbb{Z}}$（允许半整数平移，长度 $2L = N - 1$）。定义算子 $(Ta)_r \coloneqq S(\alpha_r)$。由引理 12.9(2)，证明常数 $\Delta$ 的不等式 (12.9) 等价于对一切 $c_1, \dots, c_R \in {\mathbb{C}}$ 证明对偶不等式

$$
\sum_{|n| \le L} \Bigl|\sum_{r = 1}^R c_r e(-n\alpha_r)\Bigr|^2
  \;\le\; \Delta \sum_{r = 1}^R |c_r|^2.
$$

任取可积实函数 $\Phi \in L^1({\mathbb{R}})$ 满足两个条件：(i) 对一切 $x \in {\mathbb{R}}$ 有 $\Phi(x) \ge \mathbf{1}_{[-L, L]}(x)$；(ii) 其 Fourier 变换 $\widehat{\Phi}(\xi) \coloneqq \int_{\mathbb{R}} \Phi(x) e(-x\xi)\,\mathrm{d} x$ 连续且支集包含于 $[-\delta, \delta]$（从而 $\widehat{\Phi}(\xi) = 0$ 对一切 $|\xi| \ge \delta$）。将有限和用 $\Phi$ 放大至全体整数并应用 Poisson 求和公式：

$$
\begin{aligned}
\sum_{|n| \le L} \Bigl|\sum_{r = 1}^R c_r e(-n\alpha_r)\Bigr|^2
  &\le \sum_{n \in {\mathbb{Z}}} \Phi(n) \Bigl|\sum_{r = 1}^R c_r e(-n\alpha_r)\Bigr|^2 \\
  &= \sum_{r, s = 1}^R c_r \overline{c_s} \sum_{n \in {\mathbb{Z}}} \Phi(n) e\bigl(n(\alpha_s - \alpha_r)\bigr) \\
  &= \sum_{r, s = 1}^R c_r \overline{c_s} \sum_{m \in {\mathbb{Z}}} \widehat{\Phi}(\alpha_r - \alpha_s + m).
\end{aligned}
$$

关键步骤在于良分离性：当 $r \neq s$ 时，对任意 $m \in {\mathbb{Z}}$ 均有 $|\alpha_r - \alpha_s + m| \ge \delta$，从而 $\widehat{\Phi}(\alpha_r - \alpha_s + m) = 0$；当 $r = s$ 且 $m \neq 0$ 时，$|\alpha_r - \alpha_r + m| = |m| \ge 1 > \delta$，同样全部为零。故双重求和精确坍缩为对角项 $r = s,\, m = 0$：

$$
\sum_{|n| \le L} \Bigl|\sum_{r = 1}^R c_r e(-n\alpha_r)\Bigr|^2
  \;\le\; \widehat{\Phi}(0) \sum_{r = 1}^R |c_r|^2.
$$

至此，解析大筛法完全归结为 Fourier 极值问题 $\Delta = \inf\{\widehat{\Phi}(0)\}$。

- *初等自包含构造*：取 Fejér 核 $\Phi_0(x) \coloneqq \bigl(\frac{\sin(\pi\delta x)}{\pi\delta x}\bigr)^2$（其 Fourier 变换 $\widehat{\Phi_0}(\xi) = \delta^{-1}(1 - |\xi|/\delta)_+$ 支集恰为 $[-\delta, \delta]$），并与区间指示函数 $g = \mathbf{1}_{[-A, A]}$（$A \coloneqq L + \delta^{-1}$）作卷积。则 $\widehat{g * \Phi_0} = \widehat{g}\cdot\widehat{\Phi_0}$ 仍支集于 $[-\delta, \delta]$，且对任意 $|x| \le L$ 有 $(g * \Phi_0)(x) \ge \int_{-1/\delta}^{1/\delta}\Phi_0(t)\,\mathrm{d} t = \delta^{-1} I_1$（其中 $I_1 \coloneqq \int_{-1}^1 (\frac{\sin(\pi u)}{\pi u})^2\mathrm{d} u > 0.902$）。置 $\Phi \coloneqq (\delta / I_1)(g * \Phi_0)$，立得 $\widehat{\Phi}(0) = \frac{2A}{I_1} < 1.11(N - 1 + 2\delta^{-1})$。
- *精确最优常数*：采用 **Beurling–Selberg 极值函数**（以指数型 $2\pi\delta$ 的整函数精准逼近区间指示函数 $\mathbf{1}_{[-L, L]}$，其极值构造满足 $\Phi_{\mathrm{BS}}(x) \ge \mathbf{1}_{[-L, L]}(x)$ 且 $\operatorname{supp}\widehat{\Phi}_{\mathrm{BS}} \subseteq [-\delta, \delta]$），可将 $\widehat{\Phi}(0)$ 严格压缩至精确下确界 $2L + \delta^{-1} = N - 1 + \delta^{-1}$，即证 (12.9) 与 (12.10)。

（此外，若直接以引理 12.9(1) 应用于 $f(\alpha) = |S(\alpha)|^2$，亦可不经对偶与 Poisson 求和而立得经典常数 $\pi(N - 1) + Q^2$，详见习题 12.4。） $\blacksquare$

借助第 11 章原特征 Gauss 和的酉性，加性频率 $e(an/q)$ 上的解析大筛法立即转化为乘性 Dirichlet 特征上的**算术大筛法**。

> [!IMPORTANT] 定理 12.11（算术大筛法与 Montgomery 筛）
> 1. **（乘性原特征大筛法）** 对任意复数列 $(a_n)_{n = M + 1}^{M + N}$ 与 $Q \ge 1$，记 $\sum^*_{\chi \bmod q}$ 为对模 $q$ 全体原特征求和，则
>
> $$
> \sum_{q \le Q} \frac{q}{\varphi(q)} \sideset{}{^*}\sum_{\chi \bmod q}
>     \Bigl|\sum_{n = M + 1}^{M + N} a_n \chi(n)\Bigr|^2
>     \;\le\; \bigl(N - 1 + Q^2\bigr) \sum_{n = M + 1}^{M + N} |a_n|^2. \tag{12.11}
> $$
> 2. **（Montgomery 算术筛上界）** 若集合 $\mathcal{A} \subseteq (M, M + N]$ 对每个素数 $p \le Q$ 均避开 $\omega(p)$ 个模 $p$ 剩余类（$0 \le \omega(p) < p$），则
>
> $$
> |\mathcal{A}| \;\le\; \frac{N - 1 + Q^2}{L(Q)}, \qquad
>     L(Q) \coloneqq \sum_{q \le Q} \mu^2(q) \prod_{p \mid q} \frac{\omega(p)}{p - \omega(p)}. \tag{12.12}
> $$

**证明.** (1) 设 $\chi$ 为模 $q$ 的**原特征**（primitive character）。由第 11 章 Gauss 和的基本性质，对*一切*整数 $n \in {\mathbb{Z}}$（含 $\gcd(n, q) > 1$ 情形，因原特征导子恰为 $q$ 使两端同为零）均成立

$$
\tau(\overline{\chi})\,\chi(n)
  = \sum_{\substack{a = 1 \\ \gcd(a, q) = 1}}^q \overline{\chi}(a)\, e\!\Bigl(\frac{an}{q}\Bigr),
  \qquad \bigl|\tau(\overline{\chi})\bigr|^2 = q.
$$

乘以 $a_n$ 对 $n$ 求和并取模平方，随后对模 $q$ 全体原特征求和并放宽至全体模 $q$ 特征（因每项非负），应用特征正交性 $\sum_{\chi \bmod q} \overline{\chi}(a)\chi(b) = \varphi(q)\mathbf{1}_{a \equiv b \pmod q}$ 得

$$
\begin{aligned}
q \sideset{}{^*}\sum_{\chi \bmod q} \Bigl|\sum_{n} a_n \chi(n)\Bigr|^2
  &\le \sum_{\chi \bmod q}
       \Bigl|\sum_{\substack{a = 1 \\ (a, q) = 1}}^q \overline{\chi}(a)\, S\!\Bigl(\frac{a}{q}\Bigr)\Bigr|^2 \\
  &= \varphi(q) \sum_{\substack{a = 1 \\ (a, q) = 1}}^q \Bigl|S\!\Bigl(\frac{a}{q}\Bigr)\Bigr|^2.
\end{aligned}
$$

两边除以 $\varphi(q)$ 并对 $q \le Q$ 求和，代入定理 12.10 的 (12.10) 即证 (12.11)。

(2) 令 $a_n \coloneqq \mathbf{1}_{n \in \mathcal{A}}$，则 $\sum |a_n|^2 = |\mathcal{A}| = S(0)$。对素数 $p$，因 $\mathcal{A}$ 仅占 $p - \omega(p)$ 个模 $p$ 剩余类，由 Cauchy–Schwarz 与模 $p$ 有限 Fourier 反演得

$$
\sum_{a = 1}^{p - 1} \Bigl|S\!\Bigl(\frac{a}{p}\Bigr)\Bigr|^2
  = p \sum_{r \bmod p} |\mathcal{A}_{p, r}|^2 - |\mathcal{A}|^2
  \ge \frac{\omega(p)}{p - \omega(p)} |\mathcal{A}|^2.
$$

对无平方因子 $q \le Q$ 由中国剩余定理归纳可得 $\sum_{(a,q)=1} |S(a/q)|^2 \ge |\mathcal{A}|^2 \prod_{p \mid q} \frac{\omega(p)}{p - \omega(p)}$。对 $q \le Q$ 求和并代入 (12.10) 整理即证 (12.12)。 $\blacksquare$

乘性大筛法 (12.11) 构成了第 11 章 **Bombieri–Vinogradov 定理**的核心分析引擎：将 $\Lambda(n)$ 通过 Vaughan 恒等式拆分为 I 型和与双线性 II 型和后，对 II 型和按模 $q \le Q$ 与原特征 $\chi$ 平均，应用 Cauchy–Schwarz 与 (12.11) 可得

$$
\sum_{q \le Q} \frac{q}{\varphi(q)} \sideset{}{^*}\sum_{\chi \bmod q}
  \Bigl|\sum_{m \sim M} \alpha_m \chi(m)\Bigr|
  \Bigl|\sum_{n \sim N} \beta_n \chi(n)\Bigr|
  \ll (M + Q^2)^{1/2}(N + Q^2)^{1/2} \|\alpha\|_2 \|\beta\|_2.
$$

当 $MN \asymp x$ 且 $M, N$ 介于合理双线性区间时，$Q$ 最高可取至 $x^{1/2} / (\ln x)^B$ 而不失主项节省，直接确立素数在等差数列中的无条件平均分布水平 $\theta = 1/2$。上述从加性对偶到乘性分布的传递结构可归纳为如下交换图：

```mermaid
flowchart LR
    n0_0["\ell^2([N])"]
    n0_1["\ell^2(X_Q)"]
    n1_0["\bigoplus_q ≤ Q \ell^2(\widehat(Z/qZ)^×^*)"]
    n1_1["II 型和 \Longrightarrow BV (\theta = 1/2)"]
    n0_0 -->|"T (指数和)"| n0_1
    n0_0 -->|"原特征投影"| n1_0
    n0_1 -->|"T^* (对偶)"| n0_0
    n0_1 -->|"Gauss 和 \tau(\overline\chi)"| n1_1
    n1_0 -->|"Cauchy--Schwarz"| n1_1
```

此外，Montgomery–Vaughan 经加权改进 (12.12) 还可完全消除推论 12.7 中的 $o(1)$ 项，对一切 $1 \le q < x$ 给出精确无渐近误差的 Brun–Titchmarsh 界 $\pi(x; q, a) \le \frac{2x}{\varphi(q)\ln(x/q)}$。

## 12.3 有界素数间隔：GPY 与 Maynard–Tao 多维筛

孪生素数猜想断言 $\liminf_{n \to \infty}(p_{n+1} - p_n) = 2$。由于奇偶性障碍阻碍直接证明 $k = 2$ 元组 $(n, n+2)$ 同时为素数，现代突破转而研究更宽松的 $k$-元组：只需在 $k$ 个线性型 $n + h_1, \dots, n + h_k$ 中保证至少有 $m \ge 2$ 个同时为素数，即可迫使素数间隔有界。

> [!NOTE] 定义 12.12（容许 $k$-元组与 Hardy–Littlewood 猜想）
> 设 $\mathcal{H} = \{h_1, \dots, h_k\} \subset {\mathbb{Z}}$（$h_1 < h_2 < \cdots < h_k$）为 $k$ 个互异整数。对每个素数 $p$，记 $\nu_{\mathcal{H}}(p) \coloneqq |\{h \bmod p : h \in \mathcal{H}\}|$。
>
> 1. 若对*一切*素数 $p$ 均有 $\nu_{\mathcal{H}}(p) < p$（注：对 $p > k$ 自动成立，故只需逐一检验全部素数 $p \le k$），称 $\mathcal{H}$ 为**容许 $k$-元组**（admissible $k$-tuple），其**直径**（diameter）为 $h_k - h_1$。记所有容许 $k$-元组的最小直径为 $H(k)$。
> 2. 对容许 $k$-元组 $\mathcal{H}$，定义**奇异级数**（singular series）
>
> $$
> \mathfrak{S}(\mathcal{H}) \coloneqq \prod_p \frac{1 - \nu_{\mathcal{H}}(p)/p}{(1 - 1/p)^k} > 0.
> $$
>
>   **Hardy–Littlewood 素数 $k$-元组猜想**预言：存在无穷多正整数 $n$ 使 $n + h_1, \dots, n + h_k$ 全部为素数，且计数渐近为 $\mathfrak{S}(\mathcal{H}) \frac{x}{(\ln x)^k}$。

#### 例 12.13（容许与非容许元组对比）

1. $(0, 2, 4)$ 模 $3$ 的像为 $\{0, 2, 1\}$，覆盖全部 $3$ 个剩余类（$\nu(3) = 3$），故**非容许**：对一切整数 $n$，三数 $n, n+2, n+4$ 必有一数为 $3$ 的倍数，唯一全素数平移仅为 $(3, 5, 7)$。
2. $(0, 2, 6)$ 模 $2$ 仅占 $\{0\}$、模 $3$ 仅占 $\{0, 2\}$，容许，直径为 $6 = H(3)$；$(0, 2, 6, 8)$ 容许，直径为 $8 = H(4)$；$(0, 2, 6, 8, 12)$ 容许，直径为 $12 = H(5)$（详见习题 12.1）。
3. 取区间 $[37, 283]$ 内连续 $50$ 个素数并平移 $-37$，得 $\mathcal{H}_{50} = \{p - 37 : p \text{ prime},\, 37 \le p \le 283\}$：因其中一切素数均 $\ge 37$，对 $p \le 31$ 恒避开 $-37 \bmod p$，经逐一核验对 $p \in \{37, 41, 43, 47\}$ 亦满足 $\nu(p) < p$，故 $\mathcal{H}_{50}$ 为直径恰等于 $283 - 37 = 246 = H(50)$ 的最小容许 $50$-元组。

在固定容许 $k$-元组 $\mathcal{H} = \{h_1, \dots, h_k\}$ 上，核心策略是构造非负权重 $w_n \ge 0$ 集中于“$n + h_1, \dots, n + h_k$ 几乎无小素因子”的整数，并考察检测和

$$
S(N, \rho) \coloneqq \sum_{N < n \le 2N}
  \Bigl(\sum_{i = 1}^k \mathbf{1}_{\mathcal{P}}(n + h_i) - \rho\Bigr) w_n. \tag{12.13}
$$

只要对某个阈值 $\rho > m - 1$ 与充分大的 $N$ 能够证明 $S(N, \rho) > 0$，由于 $w_n \ge 0$ 且 $\sum_{i=1}^k \mathbf{1}_{\mathcal{P}}(n + h_i)$ 取整数值，必存在 $n \in (N, 2N]$ 使 $n + h_1, \dots, n + h_k$ 中至少含 $m$ 个素数，从而立即推出

$$
\liminf_{n \to \infty} (p_{n + m - 1} - p_n) \;\le\; h_k - h_1.
$$

> [!IMPORTANT] 定理 12.14（Maynard–Tao 多维光滑筛判准）
> 设 $\mathcal{H} = \{h_1, \dots, h_k\}$ 为容许 $k$-元组，且素数在等差数列中具有分布水平 $\theta \in (0, 1]$（即对任意 $A > 0$ 与 $Q = x^\theta / (\ln x)^{B(A)}$ 满足 Bombieri–Vinogradov 型平均误差界；无条件可取 $\theta = 1/2$）。记标准 $k$-维单纯形
>
> $$
> \Delta_k \coloneqq \Bigl\{(t_1, \dots, t_k) \in [0, 1]^k : \sum_{i = 1}^k t_i \le 1\Bigr\}.
> $$
>
> 对任意分段光滑、支集包含于 $\Delta_k$ 且非恒为零的实函数 $F : [0, \infty)^k \to {\mathbb{R}}$，定义两个二次泛函
>
> $$
> \begin{aligned}
> I_k(F) &\coloneqq \int_{\Delta_k} F(t_1, \dots, t_k)^2\,\mathrm{d} t_1 \cdots \mathrm{d} t_k, \\
>   J_k^{(i)}(F) &\coloneqq \int_{\Delta_{k - 1}}
>     \Bigl(\int_0^{1 - \sum_{j \neq i} t_j} F(t_1, \dots, t_k)\,\mathrm{d} t_i\Bigr)^2
>     \prod_{j \neq i} \mathrm{d} t_j,
> \end{aligned}
> $$
>
> 以及 **Maynard–Tao 权重比**（sieve ratio）
>
> $$
> M_k(F) \coloneqq \frac{\sum_{i = 1}^k J_k^{(i)}(F)}{I_k(F)}, \qquad
>   M_k \coloneqq \sup_{F} M_k(F). \tag{12.14}
> $$
>
> 若存在测试函数 $F$ 与正整数 $m \ge 2$ 满足
>
> $$
> \frac{\theta}{2}\, M_k(F) \;>\; m - 1, \tag{12.15}
> $$
>
> 则存在无穷多正整数 $n$ 使 $\{n + h_1, \dots, n + h_k\}$ 中至少有 $m$ 个素数；特别地，$\liminf_{n \to \infty}(p_{n + m - 1} - p_n) \le h_k - h_1$。

**证明要点.** 核心机制是将一维 Selberg $\Lambda^2$-权重推广为对每个平移坐标 $n + h_i$ 独立追踪因子的**多维 Selberg 权重**：

1. *$W$-技巧消除小素数干扰*：取 $D_0 \coloneqq \ln\ln\ln N$ 与 $W \coloneqq \prod_{p \le D_0} p$。由 $\mathcal{H}$ 的容许性与 CRT，存在剩余类 $v_0 \bmod W$ 使 $\gcd(v_0 + h_i, W) = 1$ 对一切 $1 \le i \le k$ 成立，将 (12.13) 限制于 $n \equiv v_0 \pmod W$。
2. *多维权重与对角化*：取截断尺度 $R \coloneqq N^{\theta/2 - \varepsilon}$，置

$$
w_n \coloneqq \Bigl(\sum_{\substack{d_1, \dots, d_k \\ d_i \mid n + h_i\ \forall i}}
      \lambda_{d_1, \dots, d_k}\Bigr)^2,
$$

  要求 $\lambda_{d_1, \dots, d_k}$ 仅支集于 $d_1 \cdots d_k < R$ 且 $\prod d_i$ 无平方因子并与 $W$ 互素。仿照定理 12.6 的对角化思想，引入多维对角坐标

$$
y_{r_1, \dots, r_k} \coloneqq \Bigl(\prod_{i = 1}^k \mu(r_i) g_1(r_i)\Bigr)
    \sum_{\substack{d_1, \dots, d_k \\ r_i \mid d_i\ \forall i}}
      \frac{\lambda_{d_1, \dots, d_k}}{\prod_{i = 1}^k \varphi(d_i)},
$$

  （此处 $g_1(r) = \prod_{p \mid r}(p - 1)$），并将 $y_{r_1, \dots, r_k}$ 显式指定为光滑函数采样 $y_{r_1, \dots, r_k} \coloneqq F\bigl(\frac{\ln r_1}{\ln R}, \dots, \frac{\ln r_k}{\ln R}\bigr)$（当 $r_1 \cdots r_k < R$ 且两两互素、与 $W$ 互素时）。由多维 Möbius 反演，反解出的 $\lambda_{d_1, \dots, d_k}$ 自动满足支集约束 $d_1 \cdots d_k < R$ 与可控上界 $|\lambda_{\mathbf{d}}| \ll (\ln R)^k$。
3. *主项渐近与分布水平匹配*：分别计算 $S_1 \coloneqq \sum_{n \equiv v_0 \pmod W} w_n$ 与 $S_2^{(i)} \coloneqq \sum_{n \equiv v_0 \pmod W} \mathbf{1}_{\mathcal{P}}(n + h_i) w_n$。展开平方后，涉及的最小公倍数模长均不超过 $W R^2 \approx N^{\theta - 2\varepsilon}$。在 $S_1$ 中仅需初等整除计数，直接将对角和转为 $k$ 重 Riemann 积分得

$$
S_1 = \bigl(1 + o(1)\bigr) \frac{\varphi(W)^k}{W^{k + 1}} N (\ln R)^k\, I_k(F).
$$

  在 $S_2^{(i)}$ 中，因 $n + h_i$ 为素数（$> R$），平方内仅 $d_i = 1$ 项存活；固定其余 $k - 1$ 个因子后，由 $n + h_i$ 落入等差数列的素数分布水平 $\theta$（模长 $< W R^2 < N^{\theta - \varepsilon}$ 可由 Bombieri–Vinogradov 统一控制余项），沿第 $i$ 维对 $y$-坐标执行一次离散求和即转为内层积分 $\int_0^{1 - \sum_{j \neq i} t_j} F\,\mathrm{d} t_i$，从而

$$
S_2^{(i)} = \bigl(1 + o(1)\bigr) \frac{\varphi(W)^k}{W^{k + 1}}
    \frac{N}{\ln N} (\ln R)^{k + 1}\, J_k^{(i)}(F).
$$
4. *比值判别*：两式相除并代入 $\frac{\ln R}{\ln N} = \frac{\theta}{2} - \varepsilon$，得

$$
\frac{\sum_{i = 1}^k S_2^{(i)}}{S_1}
    = \bigl(1 + o(1)\bigr)\Bigl(\frac{\theta}{2} - \varepsilon\Bigr) M_k(F).
$$

  由条件 (12.15)，取充分小的 $\varepsilon > 0$ 与 $\rho \in \bigl(m - 1,\, (\frac{\theta}{2} - \varepsilon)M_k(F)\bigr)$ 即有 $S(N, \rho) > 0$ 对一切充分大的 $N$ 成立。 $\blacksquare$

由判准 (12.15)，在无条件 Bombieri–Vinogradov 分布水平 $\theta = 1/2$ 下，要证明至少 $m = 2$ 个素数落入同一有界区间，临界门槛恰为

$$
\frac{1/2}{2}\, M_k(F) > 1 \;\Longleftrightarrow\; M_k(F) > 4.
$$

历史上的 Goldston–Pintz–Y\i ld\i r\i m（GPY）方法正是定理 12.14 中将 $F$ 限制为一维和函数 $F(t_1, \dots, t_k) = P(t_1 + \cdots + t_k)$ 的特例，但这一限制遭遇了严格的解析天花板。

> [!IMPORTANT] 命题 12.15（GPY 一维权重天花板与 Zhang 光滑模突破）
> 设 $F(t_1, \dots, t_k) = P(t_1 + \cdots + t_k)$（支集于 $\Delta_k$），其中 $P : [0, 1] \to {\mathbb{R}}$ 非恒为零。
>
> 1. 当 $P(u) = (1 - u)^\ell$（$\ell \ge 0$）时，权重比具有闭式公式
>
> $$
> M_k(F) = \frac{2k(2\ell + 1)}{(\ell + 1)(k + 2\ell + 1)}
>     \;\le\; \frac{4}{\bigl(1 + 1/\sqrt{k}\bigr)^2} \;<\; 4, \tag{12.16}
> $$
>
>   且取 $\ell = \lfloor\sqrt{k}/2\rfloor$ 时 $M_k(F) = 4 - \frac{8}{\sqrt{k}} + O(1/k) \to 4^-$。
> 2. 即便允许 $P$ 遍历一切连续函数 $C([0, 1])$，仍恒有严格上界 $M_k(F) < 4$（精确上确界为 $\frac{4k(k - 1)}{j_{k - 2, 1}^2}$，其中 $j_{\nu, 1}$ 为 Bessel 函数 $J_\nu$ 首个正零点；初等完整证明见习题 12.5）。

命题 12.15 清晰揭示了两条突破路径：(a) **提高分布水平 $\theta > 1/2$**：只要使 $2/\theta < 4$，一维 GPY 权重在 $k$ 充分大时即可越过门槛 $2/\theta$；Zhang 正是通过将素数等差数列分布水平在**光滑模**（所有素因子均 $\le N^{\varpi}$ 的模 $q$）上推进至 $\theta = \frac{1}{2} + \frac{1}{1168}$，利用 Deligne 指数和界与分散法首次无条件证明 $\liminf_{n \to \infty}(p_{n+1} - p_n) \le 7\times 10^7$。(b) **解放测试函数维数，使 $M_k$ 突破 $4$ 乃至趋于无穷**：Maynard–Tao 表明，一旦允许 $F(t_1, \dots, t_k)$ 自由依赖各个坐标而非仅依赖其和，权重比 $M_k$ 将以 $\ln k$ 速度无界增长。

> [!IMPORTANT] 定理 12.16（Maynard–Tao 变分下界与任意重有界素数间隔）
> 当维数 $k \to \infty$ 时，单纯形 $\Delta_k$ 上对称测试函数的最优权重比满足渐近下界
>
> $$
> M_k \;\ge\; \ln k - 2\ln\ln k - O(1). \tag{12.17}
> $$
>
> 特别地，仅依赖无条件 Bombieri–Vinogradov 定理（$\theta = 1/2$），对任意正整数 $m \ge 2$ 均存在常数 $C_m < \infty$ 使得
>
> $$
> \liminf_{n \to \infty}\bigl(p_{n + m - 1} - p_n\bigr) \;\le\; C_m.
> $$

**证明.** 构造乘积型对称试探函数：取截断参数 $T > 0$ 与斜率 $A > 0$，置

$$
g(u) \coloneqq \frac{1}{1 + A u}\,\mathbf{1}_{[0, T]}(u), \qquad
  F(t_1, \dots, t_k) \coloneqq \mathbf{1}_{\Delta_k}(t_1, \dots, t_k) \prod_{i = 1}^k g(k t_i).
$$

记 $\gamma \coloneqq \int_0^T g(u)^2\,\mathrm{d} u$，并令 $U_1, \dots, U_k$ 为独立同分布随机变量，其概率密度为 $g(u)^2 / \gamma$（支集在 $[0, T]$），均值 $\mu \coloneqq \mathbb{E}[U_i]$，方差 $\sigma^2 \coloneqq \operatorname{Var}(U_i)$。

第一步，放宽积分区域得 $I_k(F)$ 上界：

$$
I_k(F) \le \int_{[0, \infty)^k} \prod_{i = 1}^k g(k t_i)^2\,\mathrm{d} t_1 \cdots \mathrm{d} t_k
  = \Bigl(\frac{\gamma}{k}\Bigr)^k.
$$

第二步，估计 $J_k^{(1)}(F)$ 下界：将外层积分限制在子域 $\mathcal{S} \coloneqq \{(t_2, \dots, t_k) \in [0, \infty)^{k-1} : \sum_{i = 2}^k t_i \le 1 - T/k\}$。对任意 $(t_2, \dots, t_k) \in \mathcal{S}$ 与 $t_1 \in [0, T/k]$，自动有 $\sum_{i = 1}^k t_i \le 1$，故内层积分不受单纯形边界截断：

$$
\int_0^{1 - \sum_{i = 2}^k t_i} F(t_1, \dots, t_k)\,\mathrm{d} t_1
  = \frac{1}{k}\Bigl(\int_0^T g(u)\,\mathrm{d} u\Bigr)\prod_{i = 2}^k g(k t_i).
$$

平方后在 $\mathcal{S}$ 上积分并换元 $u_i = k t_i$，化为概率测度：

$$
J_k^{(1)}(F) \ge \frac{1}{k^2}\Bigl(\int_0^T g(u)\,\mathrm{d} u\Bigr)^2
  \Bigl(\frac{\gamma}{k}\Bigr)^{k - 1}
  \mathbb{P}\!\Bigl(\sum_{i = 2}^k U_i \le k - T\Bigr).
$$

因 $F$ 对称，$\sum_{i=1}^k J_k^{(i)}(F) = k J_k^{(1)}(F)$，两式相除得

$$
M_k(F) \;\ge\; \frac{\bigl(\int_0^T g(u)\,\mathrm{d} u\bigr)^2}{\gamma}\,
  \mathbb{P}\!\Bigl(\sum_{i = 2}^k U_i \le k - T\Bigr). \tag{12.18}
$$

第三步，精确计算一维积分并选取参数使 $1 + AT = e^A$（即 $T = \frac{e^A - 1}{A}$）：

$$
\begin{aligned}
\int_0^T g(u)\,\mathrm{d} u &= \frac{\ln(1 + AT)}{A} = 1, \qquad
  \gamma = \frac{1 - e^{-A}}{A}, \\
  \mu &= \frac{1}{\gamma}\int_0^T \frac{u}{(1 + Au)^2}\,\mathrm{d} u
       = \frac{1}{1 - e^{-A}} - \frac{1}{A}
       = 1 - \frac{1}{A} + \frac{1}{e^A - 1}.
\end{aligned}
$$

因对一切 $A > 0$ 恒有 $e^A - 1 > A$，故 $\mu < 1$。又因 $0 \le U_i \le T$，方差满足 $\sigma^2 \le \mathbb{E}[U_i^2] \le T\mu < T$。现取 $A \coloneqq \ln k - 2\ln\ln k$（对充分大的 $k$），则 $e^A = k / (\ln k)^2$，$T < \frac{k}{A(\ln k)^2}$，偏差余量

$$
\eta \coloneqq 1 - \mu - \frac{T}{k}
  = \frac{1}{A} - \frac{1}{e^A - 1} - \frac{e^A - 1}{A k}
  = \frac{1}{A}\bigl(1 - o(1)\bigr) > 0.
$$

注意到 $(k - T) - (k - 1)\mu = k\eta + \mu > k\eta$，由 Chebyshev 不等式：

$$
\mathbb{P}\!\Bigl(\sum_{i = 2}^k U_i > k - T\Bigr)
  \le \frac{(k - 1)\sigma^2}{(k\eta)^2}
  < \frac{T}{k\eta^2}
  \le \frac{A}{(\ln k)^2\bigl(1 - o(1)\bigr)^2}
  = O\!\Bigl(\frac{1}{\ln k}\Bigr).
$$

代回 (12.18) 即得

$$
M_k(F) \ge \frac{A}{1 - e^{-A}}\Bigl(1 - O\!\Bigl(\frac{1}{\ln k}\Bigr)\Bigr)
  = \ln k - 2\ln\ln k - O(1).
$$

对任意 $m \ge 2$，只需取足够大的 $k$（典型量级 $k \asymp m^2 e^{4m}$）使 $M_k > 4(m - 1)$，任取一个容许 $k$-元组（例如大于 $k$ 的连续 $k$ 个素数），代入定理 12.14（$\theta = 1/2$）即确立有界常数 $C_m$。 $\blacksquare$

> [!IMPORTANT] 推论 12.17（无条件与条件素数间隔量化界）
> 1. **（无条件界）** 在标准单纯形 $\Delta_k$ 上取有限维对称多项式基极大化 Rayleigh 商 $M_k(F)$，当 $k = 105$ 时已满足 $M_{105} > 4$，给出 $\liminf_{n \to \infty}(p_{n+1} - p_n) \le H(105) = 600$。进一步，Polymath8b 通过将测试函数支集扩展至扩大区域 $\mathcal{R}_k^{\mathrm{ext}} \coloneqq \{t \in [0, 1]^k : \sum_{i = 1}^k t_i - \max_i t_i \le 1\}$ 并将变分上限推进至 $k = 50$，结合例 12.13(3) 的最小容许 $50$-元组确立无条件记录
>
> $$
> \liminf_{n \to \infty}(p_{n + 1} - p_n) \;\le\; H(50) = 246.
> $$
> 2. **（条件界）** 假定 **Elliott–Halberstam 猜想**（素数在等差数列中达到极限分布水平 $\theta = 1$），门槛 (12.15) 降至 $M_k > 2$：在 $k = 5$ 处即有 $M_5 > 2.006 > 2$，导出 $\liminf_{n \to \infty}(p_{n+1} - p_n) \le H(5) = 12$；若进一步假定**广义 Elliott–Halberstam 猜想**（GEH，对双线性卷积序列具有分布水平 $\theta = 1$），结合局部奇偶破缺细化可将维数降至 $k = 3$，给出 $\liminf_{n \to \infty}(p_{n+1} - p_n) \le H(3) = 6$。

> [!WARNING] 筛法与素数间隔中的三类典型误区
> 1. **误将上界筛当作下界工具或忽视奇偶性障碍**：Selberg $\Lambda^2$-筛因其平方非负性天生只给**上界**，无法直接给出素数下界；即便是组合下界筛，在仅具备 I 型等差数列信息时也必受定理 12.4 制约，无法单凭筛法直接推出孪生素数无穷性。
> 2. **混淆 Selberg 截断界 $D$ 与双线性余项上限 $D^2$**：展开 $\bigl(\sum_{d \le D} \lambda_d\bigr)^2$ 会产生最小公倍数 $[d_1, d_2] \le D^2$，故模长必须满足 $D^2 \ll X^\theta$ 而非 $D \ll X^\theta$；这一平方根损失正是 Brun–Titchmarsh 因子 $2$ 及 Maynard–Tao 判准中 $\theta / 2$ 的根源。
> 3. **混淆非容许元组与一维/多维权重差异**：未检验 $p \le k$ 容许性便套用定理 12.14 会导致 $W$-技巧无解（奇异级数为零）；而误以为提高一元多项式 $P(\sum t_i)$ 次数即可突破 $M_k < 4$，则忽视了命题 12.15(2) 所揭示的一维 Sturm–Liouville 谱天花板——只有引入关于单坐标非均匀分配的多维函数 $F(t_1, \dots, t_k)$ 才能突破 $4$。

## 12.4 算法镜像与跨卷贯通

下面的自包含 Python 脚本分三部分实现本章核心计算：(1) 精确构造 Selberg $\Lambda^2$-筛最优权重 $\lambda_d$，核验对角化等式 $Q(\lambda^*) = 1/G(D)$ 与 $|\lambda_d| \le 1$，并对比区间 $[10^5, 2\times 10^5]$ 的孪生素数计数、Hardy–Littlewood 预测与 Selberg 上界；(2) 在二维生成对称多项式子空间 $\phi_{a,b}(t) = (1 - \sum t_i)^a (\sum t_i^2)^b$ 上以精确单纯形积分组装广义特征值问题 $M_J c = \lambda M_I c$，对 $k = 5, 10, 50, 105$ 数值求解 Maynard–Tao Rayleigh 商极大值，当场复现 $M_5 > 2$（EH 阈值）与 $M_{105} > 4$（无条件 Bombieri–Vinogradov 阈值）；(3) 构造并逐一核验直径 $246$ 的最小容许 $50$-元组。

### Python (`NumPy`/`SciPy`)：Selberg 最优权、Maynard–Tao 广义特征值与 $50$-元组核验

```python
import math
from collections import Counter
import numpy as np
from scipy.linalg import eigh

# (1) Primes, Mobius function, and exact Selberg Lambda2 optimal weights
def sieve_primes(n):
    is_p = [True] * (n + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if is_p[i]:
            for j in range(i * i, n + 1, i):
                is_p[j] = False
    return [i for i, v in enumerate(is_p) if v], is_p

def mobius_up_to(n):
    mu = [1] * (n + 1)
    mu[0] = 0
    is_p = [True] * (n + 1)
    for p in range(2, n + 1):
        if is_p[p]:
            for j in range(p, n + 1, p):
                is_p[j] = False
                mu[j] = -mu[j]
            p2 = p * p
            for j in range(p2, n + 1, p2):
                mu[j] = 0
    return mu

def selberg_weights(D, g_prime):
    mu = mobius_up_to(D)
    sqfree = [d for d in range(1, D + 1) if mu[d] != 0]
    primes, _ = sieve_primes(D)
    g, h = {1: 1.0}, {1: 1.0}
    for d in sqfree[1:]:
        gd, hd, tmp = 1.0, 1.0, d
        for p in primes:
            if p * p > tmp:
                break
            if tmp % p == 0:
                gp = g_prime(p)
                gd *= gp
                hd *= gp / (1.0 - gp)
                tmp //= p
        if tmp > 1:
            gp = g_prime(tmp)
            gd *= gp
            hd *= gp / (1.0 - gp)
        g[d], h[d] = gd, hd
    G_val = sum(h[m] for m in sqfree)
    lam = {}
    for d in sqfree:
        lim = D // d
        s = sum(h[r] for r in sqfree if r <= lim and math.gcd(r, d) == 1)
        lam[d] = (mu[d] * h[d] / (g[d] * G_val)) * s
    return sqfree, g, h, G_val, lam

g_twin = lambda p: 0.5 if p == 2 else 2.0 / p
sqf, g_map, _, G30, lam30 = selberg_weights(30, g_twin)
assert abs(lam30[1] - 1.0) < 1e-12
assert max(abs(v) for v in lam30.values()) <= 1.0 + 1e-12
Q_val = sum(
    lam30[d1] * lam30[d2] * g_map[d1] * g_map[d2] / g_map[math.gcd(d1, d2)]
    for d1 in sqf for d2 in sqf
)
assert abs(Q_val - 1.0 / G30) < 1e-12
print(f"Selberg D=30: Q(lam*)={Q_val:.6f}, 1/G={1/G30:.6f}, max|lam|={max(abs(v) for v in lam30.values()):.4f}")

# Compare twin primes on [100000, 200000] against HL prediction and Selberg main term
x_val = 100000
ps_2x, is_p_2x = sieve_primes(2 * x_val + 2)
pi2_int = sum(1 for n in range(x_val, 2 * x_val + 1) if is_p_2x[n] and is_p_2x[n + 2])
D_twin = int(x_val ** 0.35)
_, _, _, G_twin, _ = selberg_weights(D_twin, g_twin)
S2 = 2.0 * math.prod(1.0 - 1.0 / ((p - 1) ** 2) for p in ps_2x if p >= 3)
hl_est = S2 * x_val / (math.log(1.5 * x_val) ** 2)
selb_main = x_val / G_twin
assert pi2_int < selb_main
print(f"Twin primes in [1e5, 2e5]: actual={pi2_int}, HL~{hl_est:.1f}, Selberg(D={D_twin})={selb_main:.1f}")

# (2) Maynard-Tao generalized eigenvalue Rayleigh quotient for k = 5, 10, 50, 105
def partitions(n, max_v=None):
    if max_v is None:
        max_v = n
    if n == 0:
        yield ()
        return
    for i in range(min(n, max_v), 0, -1):
        for p in partitions(n - i, i):
            yield (i,) + p

def maynard_rayleigh(k, max_deg=11, max_b=5):
    def E_scaled(m, A, B):
        if m == 0:
            return math.factorial(k) if B == 0 else 0.0
        tot = 0.0
        lg_base = math.lgamma(k + 1) + math.lgamma(A + 1) + math.lgamma(B + 1) - math.lgamma(m + A + 2 * B + 1)
        for lam in partitions(B):
            r = len(lam)
            if r > m:
                continue
            cnt = Counter(lam)
            lg_w = math.lgamma(m + 1) - math.lgamma(m - r + 1)
            for v in cnt.values():
                lg_w -= math.lgamma(v + 1)
            lg_t = lg_base + lg_w + sum(math.lgamma(2 * p + 1) - math.lgamma(p + 1) for p in lam)
            tot += math.exp(lg_t)
        return tot

    basis = [(a, b) for b in range(max_b + 1) for a in range(max_deg + 1) if a + 2 * b <= max_deg]
    nb = len(basis)
    M_I, M_J = np.zeros((nb, nb)), np.zeros((nb, nb))
    for i, (a1, b1) in enumerate(basis):
        for j, (a2, b2) in enumerate(basis):
            M_I[i, j] = E_scaled(k, a1 + a2, b1 + b2)
            val = 0.0
            for j1 in range(b1 + 1):
                c1 = math.comb(b1, j1) * math.exp(math.lgamma(a1 + 1) + math.lgamma(2 * j1 + 1) - math.lgamma(a1 + 2 * j1 + 2))
                for j2 in range(b2 + 1):
                    c2 = math.comb(b2, j2) * math.exp(math.lgamma(a2 + 1) + math.lgamma(2 * j2 + 1) - math.lgamma(a2 + 2 * j2 + 2))
                    val += c1 * c2 * E_scaled(k - 1, a1 + a2 + 2 * (j1 + j2) + 2, b1 + b2 - j1 - j2)
            M_J[i, j] = k * val
    return float(eigh(M_J, M_I, eigvals_only=True)[-1])

mk_vals = {kv: maynard_rayleigh(kv) for kv in (5, 10, 50, 105)}
for kv, val in mk_vals.items():
    print(f"Maynard-Tao k={kv:3d}: M_k >= {val:.6f}")
assert mk_vals[5] > 2.0 and mk_vals[105] > 4.0

# (3) Verify minimal admissible 50-tuple of diameter 246
ps_300, _ = sieve_primes(300)
H50 = [p - 37 for p in ps_300 if 37 <= p <= 283]
assert len(H50) == 50 and H50[-1] - H50[0] == 246
for p in [q for q in ps_300 if q <= 50]:
    assert len({h % p for h in H50}) < p
print(f"Admissible 50-tuple verified: len={len(H50)}, diameter={H50[-1] - H50[0]}")
```

> [!NOTE] 多维视角与跨卷贯通：筛法、$L$-函数与加性数论的合流
> 1. **与卷三·第 8 章及本卷第 2、11 章的闭环**：第 2 章的 Mertens 乘积与无零点区域为 Brun 纯筛和奇偶性障碍提供渐近标尺；第 11 章的 Dirichlet 原特征、Gauss 和与 Vaughan 恒等式与本章算术大筛法相互耦合，共同锁死 Bombieri–Vinogradov 的分布水平 $\theta = 1/2$，再反哺本章 Maynard–Tao 多维筛产出无条件有界素数间隔。
> 2. **与第 13 章加性圆法与谱论的接口**：大筛法将整数序列嵌入加性频率空间并利用准正交性控制 $L^2$ 平均，这正是第 13 章 Hardy–Littlewood 圆法优弧/劣弧分离与自守形式谱大筛法（Kloosterman 和与 Kuznetsov 迹公式）的原型机制；而多维测试函数的变分极大化则将离散素数分布问题转化为 Hilbert 空间上的特征值优化与概率集中问题。

## 本章习题

1. **12.1** **[基础]**  验证三元组 $(0, 2, 4)$ 非容许而四元组 $(0, 2, 6, 8)$ 容许；严格求出最小容许直径 $H(3), H(4), H(5)$，并各给出一个达到最小直径的容许元组。
2. **12.2** **[基础]**  运用 Selberg $\Lambda^2$-上界筛（定理 12.6），对序列 $\mathcal{A} = \{n(n + 2) : x \le n \le 2x\}$ 完整证明区间 $[x, 2x]$ 内的孪生素数计数满足上界 $\pi_2(2x) - \pi_2(x) \ll \frac{x}{(\ln x)^2}$（提示：将任意正整数唯一分解为 $n = m s^2$（$m$ 无平方因子），比较 $G(D)$ 与 $\sum_{n \le D} \tau(n)/n$）。
3. **12.3** **[进阶]**  补全 Selberg 二次型最小化的完整推导：将矩阵 $M_{d_1, d_2} \coloneqq g([d_1, d_2])$（$d_1, d_2 \le D$ 无平方因子且 $d_i \mid P(z)$）显式分解为 $M = U^\top \operatorname{diag}(h(m)^{-1}) U$（$U$ 为上三角矩阵），由 Möbius 反演求出 $U^{-1}$ 与最优权重 (12.7)，严格证明 $|\lambda_d| \le 1$，并在 $D = 6,\, g(d) = 1/d,\, P(z) = 30$ 时精确算出全部 $\lambda_d$ 并核验 $Q(\lambda^*) = 1 / G(6) = 4/13$。
4. **12.4** **[进阶]**  仅使用 Gallagher 微分引理（引理 12.9(1)）与 Parseval 恒等式，不借助对偶原理与 Poisson 求和，完整证明对任意 $\delta$-分离点集 $\{\alpha_r\}_{r=1}^R \subset {\mathbb{R}}/{\mathbb{Z}}$ 成立

$$
\sum_{r = 1}^R |S(\alpha_r)|^2 \;\le\; \bigl(\pi(N - 1) + \delta^{-1}\bigr)\sum_{n = M + 1}^{M + N} |a_n|^2,
$$

  进而对 Farey 分数导出经典大筛法界 $\bigl(\pi N + Q^2\bigr)\sum |a_n|^2$（并说明为何 Beurling–Selberg 极值函数可进一步将常数 $\pi$ 优化至 $1$）。
5. **12.5** **[挑战]**  考虑一维 GPY 权重 $F(t_1, \dots, t_k) = P(t_1 + \cdots + t_k)$（支集在 $\Delta_k$，$k \ge 2$）：(1) 对 $P(u) = (1 - u)^\ell$（$\ell \ge 0$），通过单纯形 Dirichlet 积分精确计算 $I_k(F), J_k^{(1)}(F)$ 与 $M_k(F) = \frac{2k(2\ell+1)}{(\ell+1)(k+2\ell+1)}$，证明其恒小于 $4$；(2) 对任意非零连续函数 $P \in C([0, 1])$，置 $g(t) \coloneqq \int_t^1 P(u)\,\mathrm{d} u$ 并作代换 $t = x^2$、$f(x) \coloneqq g(x^2)$，利用配方法 $\int_0^1 x^{2k-3}(f'(x) + h(x) f(x))^2\,\mathrm{d} x \ge 0$（取 $h(x) = \frac{kx}{2 - x^2}$）严格证明恒有 $M_k(F) < 4$，阐明 $\theta = 1/2$ 下 GPY 方法的固有瓶颈。
6. **12.6** **[编程]**  编写自包含 Python（`NumPy`/`SciPy`）程序：针对 $k = 5$，分别采用一维 GPY 基 $\{(1 - S)^a\}_{a=0}^6$ 与总次数 $\le 3, 4, 5$ 的全体对称单项式基 $\{m_\lambda(t_1, \dots, t_5)\}$ 精确计算矩阵 $M_I, M_J$ 并通过广义特征值求解 Rayleigh 商极大值，与一维 Bessel 理论上限 $4k(k-1)/j_{k-2,1}^2 \approx 1.9653$ 比对，验证多维对称基严格突破 Elliott–Halberstam 阈值 $M_5 > 2$（达到 $M_5 \ge 2.0067$）。
