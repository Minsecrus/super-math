# 第 6 章 经典不等式引擎、$L^p$ 空间与算子插值

> [!TIP] 分析估计的两条基本思想：标度分析与算子插值
> 翻开调和分析或偏微分方程专著，最常见的基础工具往往是各类积分不等式——Hölder、Minkowski、Young 卷积、Sobolev 嵌入与 Strichartz 估计。初学者常误以为这些指数条件 $\frac{1}{p}+\frac{1}{q}=1$、$\frac{1}{p}+\frac{1}{q}=1+\frac{1}{r}$ 是偶然拼凑出的公式。事实上，它们大多由**标度对称性**（scaling symmetry）唯一决定。
>
>   把空间作伸缩 $x \mapsto \lambda x$、把函数振幅作数乘 $f \mapsto c f$：任何与尺度 $\lambda$ 无关的全局不等式，其左右两端的伸缩幂次必须精确抵消，从而像物理学的量纲分析一样**唯一确定临界指数**。而在指数确定之后，如何避免对所有中间指标 $p$ 逐一证明？答案便是**算子插值**：只要在两个端点（如 $L^1$ 与 $L^\infty$，或弱 $L^1$ 与 $L^2$）建立算子估计，Riesz–Thorin 复插值与 Marcinkiewicz 实插值便能自动推得中间全部 $L^p$ 指标上的有界性。

## 6.1 标度齐次直觉与经典积分不等式引擎

在正式证明任何不等式之前，先掌握这套贯穿全卷的**量纲标度检验法**。在 $\mathbb{R}^d$ 上，给定伸缩因子 $\lambda > 0$，定义函数的空间缩放 $f_\lambda(x) \coloneqq f(\lambda x)$。由换元 $y = \lambda x$（$\mathrm{d} x = \lambda^{-d}\,\mathrm{d} y$），其 $L^p$ 范数按幂律变换：

$$
\|f_\lambda\|_{L^p(\mathbb{R}^d)} = \Bigl(\int_{\mathbb{R}^d} |f(\lambda x)|^p\,\mathrm{d} x\Bigr)^{1/p} = \lambda^{-d/p}\,\|f\|_{L^p(\mathbb{R}^d)}.
$$

假设期望建立形如 $\|f g\|_{L^1(\mathbb{R}^d)} \le C\,\|f\|_{L^p(\mathbb{R}^d)}\,\|g\|_{L^q(\mathbb{R}^d)}$ 的双线性估计。以 $(f_\lambda, g_\lambda)$ 代入，左端乘以 $\lambda^{-d}$，右端乘以 $\lambda^{-d/p - d/q}$；若 $\frac{1}{p} + \frac{1}{q} \neq 1$，令 $\lambda \to 0^+$ 或 $\lambda \to \infty$ 必使不等式失效。因此**标度不变性唯一决定了 Hölder 共轭关系 $\frac{1}{p} + \frac{1}{q} = 1$**。

再检验卷积 $(f * g)(x) \coloneqq \int_{\mathbb{R}^d} f(y) g(x - y)\,\mathrm{d} y$：伸缩变换给出 $(f_\lambda * g_\lambda)(x) = \lambda^{-d}(f * g)(\lambda x)$，故

$$
\|f_\lambda * g_\lambda\|_{L^r(\mathbb{R}^d)} = \lambda^{-d - d/r}\,\|f * g\|_{L^r(\mathbb{R}^d)}.
$$

要使 $\|f * g\|_{L^r} \le C \|f\|_{L^p}\|g\|_{L^q}$ 在一切尺度下成立，必须令左右幂次相等：$-d - d/r = -d/p - d/q$，即**唯一确定 Young 卷积临界指数 $\frac{1}{p} + \frac{1}{q} = 1 + \frac{1}{r}$**（同样地，第 15 章也可由 $\|\nabla f_\lambda\|_{L^p} = \lambda^{1 - d/p}\|\nabla f\|_{L^p}$ 直接读出 Sobolev 临界指数 $\frac{1}{p^*} = \frac{1}{p} - \frac{1}{d}$）。

### 6.1.1 Jensen、Young、Hölder 与 Minkowski 积分不等式

> [!IMPORTANT] 定理 6.1（Jensen 不等式与 Young 乘积不等式）
> 1. **（Jensen 不等式）** 设 $(X, \mathcal{F}, \mu)$ 为概率空间（$\mu(X)=1$），$f \in L^1(\mu)$ 为实值函数，$\Phi : \mathbb{R} \to \mathbb{R}$ 为凸函数。则
>
> $$
> \Phi\Bigl(\int_X f\,\mathrm{d}\mu\Bigr) \le \int_X \Phi(f)\,\mathrm{d}\mu.
> $$
> 2. **（Young 乘积不等式）** 设 $1 < p, q < \infty$ 满足 $\frac{1}{p} + \frac{1}{q} = 1$（称 $q = p' \coloneqq \frac{p}{p-1}$ 为 $p$ 的共轭指标）。对任意实数 $a, b \ge 0$，有
>
> $$
> a b \le \frac{a^p}{p} + \frac{b^q}{q},
> $$
>
>     等号成立当且仅当 $a^p = b^q$。

**证明.** (1) 令 $t_0 \coloneqq \int_X f\,\mathrm{d}\mu \in \mathbb{R}$。因 $\Phi$ 凸，其左右导数存在且 $\Phi'_-(t_0) \le \Phi'_+(t_0)$；任取次梯度斜率 $c \in [\Phi'_-(t_0), \Phi'_+(t_0)]$，支撑直线不等式 $\Phi(t) \ge \Phi(t_0) + c(t - t_0)$ 对一切 $t \in \mathbb{R}$ 成立。代入 $t = f(x)$ 并对 $\mu$ 积分（利用 $\mu(X)=1$ 与 $\int (f - t_0)\,\mathrm{d}\mu = 0$），立得 $\int_X \Phi(f)\,\mathrm{d}\mu \ge \Phi(t_0)$。

  (2) 若 $a=0$ 或 $b=0$ 显然成立。对 $a, b > 0$，由对数函数 $\ln$ 的严格凹性及 $\frac{1}{p} + \frac{1}{q} = 1$，有
  
$$
\ln(ab) = \frac{1}{p}\ln(a^p) + \frac{1}{q}\ln(b^q) \le \ln\Bigl(\frac{a^p}{p} + \frac{b^q}{q}\Bigr),
$$

  两边取指数即证；由严格凹性知等号当且仅当 $a^p = b^q$。 $\blacksquare$

在测度空间 $(X, \mathcal{F}, \mu)$ 上，对可测函数 $f$ 与 $1 \le p < \infty$ 记 $\|f\|_p \coloneqq \bigl(\int_X |f|^p\,\mathrm{d}\mu\bigr)^{1/p}$，并记本性上确界 $\|f\|_\infty \coloneqq \operatorname*{ess\,sup}_{x \in X} |f(x)| \coloneqq \inf\{M \ge 0 \mid \mu(\{|f| > M\}) = 0\}$。

> [!IMPORTANT] 定理 6.2（Hölder 与 Minkowski（含积分版）不等式）
> 设 $(X, \mathcal{F}, \mu)$ 与 $(Y, \mathcal{G}, \nu)$ 为 $\sigma$-有限测度空间。
>
> 1. **（Hölder 不等式）** 若 $1 \le p, q \le \infty$ 且 $\frac{1}{p} + \frac{1}{q} = 1$，则对任意可测函数 $f, g$ 有 $\|fg\|_1 \le \|f\|_p\,\|g\|_q$。更一般地，若 $1 \le p_1, \dots, p_m, r \le \infty$ 且 $\sum_{j=1}^m \frac{1}{p_j} = \frac{1}{r}$，则有**多因子 Hölder 不等式**：
>
> $$
> \Bigl\|\prod_{j=1}^m f_j\Bigr\|_r \le \prod_{j=1}^m \|f_j\|_{p_j}.
> $$
> 2. **（Minkowski 三角不等式）** 对一切 $1 \le p \le \infty$，有 $\|f + g\|_p \le \|f\|_p + \|g\|_p$。
> 3. **（Minkowski 积分不等式）** 对 $1 \le p < \infty$ 及非负 $\mathcal{F} \otimes \mathcal{G}$-可测函数 $F(x, y) \ge 0$，积分范数不超过范数积分：
>
> $$
> \Bigl\|\int_Y F(\cdot, y)\,\mathrm{d}\nu(y)\Bigr\|_{L^p(X,\mu)} \le \int_Y \|F(\cdot, y)\|_{L^p(X,\mu)}\,\mathrm{d}\nu(y).
> $$

**证明.** (1) 端点 $p=1, q=\infty$ 由 $|fg| \le |f|\,\|g\|_\infty$ a.e. 显见。对 $1 < p, q < \infty$，不妨设 $0 < \|f\|_p, \|g\|_q < \infty$，归一化 $\tilde{f} = |f|/\|f\|_p$、$\tilde{g} = |g|/\|g\|_q$ 并应用 Young 不等式：
  
$$
\int_X \tilde{f}\tilde{g}\,\mathrm{d}\mu \le \frac{1}{p}\int_X \tilde{f}^p\,\mathrm{d}\mu + \frac{1}{q}\int_X \tilde{g}^q\,\mathrm{d}\mu = \frac{1}{p} + \frac{1}{q} = 1,
$$

  乘回 $\|f\|_p \|g\|_q$ 即得。多因子版由对 $m$ 归纳立得（如 $m=3$ 先对 $f_1$ 与 $f_2 f_3$ 用共轭指数 $(p_1/r, s/r)$，其中 $1/s = 1/p_2 + 1/p_3$）。

  (2) $p = 1, \infty$ 显然；对 $1 < p < \infty$，只需考虑 $f,g\in L^p$。由 $|f+g|^p\le 2^{p-1}(|f|^p+|g|^p)$ 知 $\|f+g\|_p$ 有限。若它非零，按 $|f+g|^p \le (|f|+|g|)|f+g|^{p-1}$ 对两项分别施以 Hölder 不等式（共轭指标 $p$ 与 $p'$，注意 $(p-1)p' = p$）：
  
$$
\|f+g\|_p^p \le \bigl(\|f\|_p + \|g\|_p\bigr)\,\|f+g\|_p^{p/p'},
$$

  两边除以 $\|f+g\|_p^{p-1}$ 即证。

  (3) 令 $h(x) \coloneqq \int_Y F(x, y)\,\mathrm{d}\nu(y)$。当 $p=1$ 时直接即为 Tonelli 定理 4.19(1)。对 $1 < p < \infty$，先设 $\|h\|_p < \infty$（一般情形可对截断 $F_N = \min(F, N)\mathbf{1}_{X_N \times Y_N}$ 证毕后借 MCT 过渡）。由 Tonelli 与 Hölder：
  
$$
\begin{aligned}
\|h\|_p^p
    &= \int_X \Bigl(\int_Y F(x,y)\,\mathrm{d}\nu(y)\Bigr) h(x)^{p-1}\,\mathrm{d}\mu(x) \\
    &= \int_Y \Bigl(\int_X F(x,y)\,h(x)^{p-1}\,\mathrm{d}\mu(x)\Bigr)\mathrm{d}\nu(y) \\
    &\le \int_Y \|F(\cdot,y)\|_{L^p(\mu)}\,\|h^{p-1}\|_{L^{p'}(\mu)}\,\mathrm{d}\nu(y) \\
    &= \|h\|_p^{p-1} \int_Y \|F(\cdot, y)\|_{L^p(\mu)}\,\mathrm{d}\nu(y),
\end{aligned}
$$

  约去 $\|h\|_p^{p-1}$ 即证。 $\blacksquare$

### 6.1.2 Young 卷积不等式：完整三因子 Hölder 证明

与逐点乘积（降低可积指数）恰相反，**卷积具有平滑作用并能提升可积指数**。

> [!IMPORTANT] 定理 6.3（Young 卷积不等式）
> 设 $1 \le p, q, r \le \infty$ 满足标度临界条件
>
> $$
> \frac{1}{p} + \frac{1}{q} = 1 + \frac{1}{r}.
> $$
>
>   若 $f \in L^p(\mathbb{R}^d)$ 且 $g \in L^q(\mathbb{R}^d)$，则卷积 $(f * g)(x) = \int_{\mathbb{R}^d} f(y) g(x - y)\,\mathrm{d} y$ 对几乎处处 $x \in \mathbb{R}^d$ 绝对收敛，且
>
> $$
> \|f * g\|_{L^r(\mathbb{R}^d)} \le \|f\|_{L^p(\mathbb{R}^d)}\,\|g\|_{L^q(\mathbb{R}^d)}.
> $$

**证明.** 先处理端点情形：若 $r = \infty$，则 $\frac{1}{p} + \frac{1}{q} = 1$，由平移不变性与 Hölder 不等式立得 $|(f*g)(x)| \le \|f\|_p \|g(x-\cdot)\|_q = \|f\|_p \|g\|_q$；若 $q = 1$，则 $r = p$，由 Minkowski 积分不等式（定理 6.2(3)）及平移不变性得
  
$$
\|f * g\|_p \le \int_{\mathbb{R}^d} \|f(\cdot - y)\|_p\,|g(y)|\,\mathrm{d} y = \|f\|_p\,\|g\|_1
$$

  （$p = 1$ 对称相同）。

  现在设 $1 < p, q, r < \infty$。记共轭指标 $\frac{1}{p'} = 1 - \frac{1}{p}$ 与 $\frac{1}{q'} = 1 - \frac{1}{q}$。由题设条件立即验证三项倒数和恰为 $1$：
  
$$
\frac{1}{r} + \frac{1}{q'} + \frac{1}{p'} = \frac{1}{r} + \Bigl(1 - \frac{1}{q}\Bigr) + \Bigl(1 - \frac{1}{p}\Bigr) = 1,
$$

  且同时满足 $\frac{p}{r} + \frac{p}{q'} = 1$ 与 $\frac{q}{r} + \frac{q}{p'} = 1$。据此将卷积核拆分为三个非负因子之积：
  
$$
|f(y)\,g(x - y)| = \bigl(|f(y)|^p |g(x - y)|^q\bigr)^{\frac{1}{r}} \cdot |f(y)|^{\frac{p}{q'}} \cdot |g(x - y)|^{\frac{q}{p'}}.
$$

  固定 $x \in \mathbb{R}^d$，对关于 $y$ 的积分施以三因子 Hölder 不等式（指数 $r, q', p'$），并利用 $\|g(x - \cdot)\|_q = \|g\|_q$：
  
$$
\begin{aligned}
\int_{\mathbb{R}^d} |f(y)\,g(x - y)|\,\mathrm{d} y
    &\le \Bigl(\int_{\mathbb{R}^d} |f(y)|^p |g(x - y)|^q\,\mathrm{d} y\Bigr)^{\frac{1}{r}} \\
    &\quad \cdot \Bigl(\int_{\mathbb{R}^d} |f(y)|^p\,\mathrm{d} y\Bigr)^{\frac{1}{q'}} \Bigl(\int_{\mathbb{R}^d} |g(x - y)|^q\,\mathrm{d} y\Bigr)^{\frac{1}{p'}} \\
    &= \Bigl(\int_{\mathbb{R}^d} |f(y)|^p |g(x - y)|^q\,\mathrm{d} y\Bigr)^{\frac{1}{r}} \|f\|_p^{\frac{p}{q'}} \|g\|_q^{\frac{q}{p'}}.
\end{aligned}
$$

  两边取 $r$ 次方并对 $x \in \mathbb{R}^d$ 积分，借助 Tonelli 定理 4.19(1) 换序：
  
$$
\begin{aligned}
\int_{\mathbb{R}^d} \Bigl(\int_{\mathbb{R}^d} |f(y)\,g(x - y)|\,\mathrm{d} y\Bigr)^r\,\mathrm{d} x
    &\le \|f\|_p^{\frac{pr}{q'}} \|g\|_q^{\frac{qr}{p'}} \int_{\mathbb{R}^d} |f(y)|^p \Bigl(\int_{\mathbb{R}^d} |g(x - y)|^q\,\mathrm{d} x\Bigr)\mathrm{d} y \\
    &= \|f\|_p^{p + \frac{pr}{q'}} \|g\|_q^{q + \frac{qr}{p'}} = \|f\|_p^r\,\|g\|_q^r.
\end{aligned}
$$

  由此既知 $f * g$ 几乎处处有限（绝对收敛），且两边开 $r$ 次方即得 $\|f * g\|_r \le \|f\|_p \|g\|_q$。 $\blacksquare$

### 6.1.3 Hardy 不等式与 Prékopa–Leindler / Brunn–Minkowski 不等式

除 Hölder 与 Young 卷积外，分析与几何中还有两类经常出现的基本估计：一类控制带有奇异权 $x^{-1}$ 的平均或梯度（**Hardy 不等式**），另一类刻画欧氏体积与对数凹函数的几何凸性（**Prékopa–Leindler 与 Brunn–Minkowski 不等式**）。

> [!IMPORTANT] 定理 6.4（Hardy 不等式（积分、离散与高维梯度形式））
> 1. **（一维积分与离散形式）** 设 $1 < p < \infty$。对 $(0, \infty)$ 上任意非负可测函数 $f$，定义 Hardy 平均 $(Hf)(x) \coloneqq \frac{1}{x}\int_0^x f(t)\,\mathrm{d} t$，则成立尖锐估计
>
> $$
> \|Hf\|_{L^p(0,\infty)} \le \frac{p}{p - 1}\,\|f\|_{L^p(0,\infty)}.
> $$
>
>     将 $(|a_n|)$ 按非增重排后取阶梯函数立得离散版本：对任意数列 $(a_n)_{n \ge 1} \in \ell^p$，
>
> $$
> \left(\sum_{n=1}^{\infty} \left(\frac{1}{n}\sum_{k=1}^{n} |a_k|\right)^p\right)^{1/p}
>       \le \frac{p}{p - 1}\left(\sum_{n=1}^{\infty} |a_n|^p\right)^{1/p}.
> $$
> 2. **（高维梯度 Hardy 不等式）** 设 $1 < p < d$，则对任意 $u \in C_c^\infty(\mathbb{R}^d)$ 成立尖锐加权估计
>
> $$
> \int_{\mathbb{R}^d} \frac{|u(x)|^p}{|x|^p}\,\mathrm{d} x
>       \le \left(\frac{p}{d - p}\right)^p \int_{\mathbb{R}^d} |\nabla u(x)|^p\,\mathrm{d} x.
> $$

**证明.** (1) 在 $(Hf)(x) = \int_0^1 f(s x)\,\mathrm{d} s$ 中直接施用 Minkowski 积分不等式（定理 6.2(3)）及伸缩换元 $\|f(s\cdot)\|_{L^p(0,\infty)} = s^{-1/p}\|f\|_{L^p(0,\infty)}$，立得
  
$$
\begin{aligned}
\|Hf\|_{L^p(0,\infty)}
    &\le \int_0^1 s^{-1/p}\,\mathrm{d} s \cdot \|f\|_{L^p(0,\infty)} \\
    &= \frac{p}{p - 1}\,\|f\|_{L^p(0,\infty)}
\end{aligned}
$$

  （尖锐性、不可达性、对偶形式及与 Marcinkiewicz 插值常数的渐近对照见习题 6.5）。对离散情形，因 $(a_n) \in \ell^p$ 故 $|a_n| \to 0$，可将 $(|a_n|)$ 重排为非增数列 $a_1^* \ge a_2^* \ge \cdots \ge 0$，它保持 $\ell^p$ 范数不变且使每个部分和满足 $\sum_{k=1}^n a_k^* \ge \sum_{k=1}^n |a_k|$。令非增阶梯函数 $f \coloneqq \sum_{n=1}^\infty a_n^*\mathbf{1}_{(n-1, n]}$，则均值函数 $x \mapsto \frac{1}{x}\int_0^x f$ 亦单调不增，从而对一切 $x \in (n-1, n]$ 均有 $\frac{1}{x}\int_0^x f \ge \frac{1}{n}\int_0^n f = \frac{1}{n}\sum_{k=1}^n a_k^* \ge \frac{1}{n}\sum_{k=1}^n |a_k|$，分段积分并套用积分形式即证。

  (2) 注意在 $\mathbb{R}^d \setminus \{0\}$ 上散度 $\operatorname{div}\bigl(|x|^{-p} x\bigr) = (d - p)|x|^{-p}$。因 $p < d$，$|x|^{-p}$ 与 $|x|^{1-p}$ 均在原点附近局部可积，在挖球域 $\{|x| > \varepsilon\}$ 上分部积分并令 $\varepsilon \to 0^+$，再施用 Hölder 不等式（共轭指标 $p$ 与 $p' = \frac{p}{p-1}$）：
  
$$
\begin{aligned}
\int_{\mathbb{R}^d} \frac{|u|^p}{|x|^p}\,\mathrm{d} x
    &= \frac{1}{d - p}\int_{\mathbb{R}^d} |u|^p \operatorname{div}\!\left(\frac{x}{|x|^p}\right)\mathrm{d} x \\
    &= -\frac{p}{d - p}\int_{\mathbb{R}^d} |u|^{p-2}\operatorname{Re}\bigl(\bar{u}\,\nabla u \cdot x\bigr)\,\frac{\mathrm{d} x}{|x|^p} \\
    &\le \frac{p}{d - p}\left(\int_{\mathbb{R}^d} \frac{|u|^p}{|x|^p}\,\mathrm{d} x\right)^{1 - \frac{1}{p}} \|\nabla u\|_{L^p(\mathbb{R}^d)},
\end{aligned}
$$

  两边约去非负因子并取 $p$ 次方即得证（$p = 2, d \ge 3$ 时给出量子力学不确定性界 $\int |\nabla u|^2 \ge \frac{(d-2)^2}{4}\int |x|^{-2}|u|^2$）。 $\blacksquare$

下面的函数型不等式从一维单调传输出发，不仅统一了对数凹测度的乘积凸性，而且几行之内即可推导出凸几何中的 Brunn–Minkowski 定理与第 5 章的尖锐欧氏等周不等式。

> [!IMPORTANT] 定理 6.5（Prékopa–Leindler 不等式与 Brunn–Minkowski 不等式）
> 1. **（Prékopa–Leindler 不等式）** 设 $\theta \in (0, 1)$，非负可测函数 $f, g, h : \mathbb{R}^d \to [0, \infty)$ 满足
>
> $$
> h\bigl((1 - \theta) x + \theta y\bigr) \ge f(x)^{1 - \theta}\, g(y)^\theta \qquad (\forall x, y \in \mathbb{R}^d).
> $$
>
>     则
>
> $$
> \int_{\mathbb{R}^d} h(z)\,\mathrm{d} z \ge \left(\int_{\mathbb{R}^d} f(x)\,\mathrm{d} x\right)^{1-\theta} \left(\int_{\mathbb{R}^d} g(y)\,\mathrm{d} y\right)^\theta.
> $$
> 2. **（Brunn–Minkowski 不等式）** 对任意非空紧集（或满足 $A+B$ 可测的非空可测集）$A, B \subseteq \mathbb{R}^d$ 及 Minkowski 和 $A + B \coloneqq \{a + b \mid a \in A,\; b \in B\}$，有
>
> $$
> m^d(A + B)^{1/d} \ge m^d(A)^{1/d} + m^d(B)^{1/d}.
> $$

**证明.** **(1) 维数归纳证明**。首先将 $f, g, h$ 修正为几乎处处相等的 Borel 可测函数：任取与 $f, g, h$ 几乎处处相等的非负 Borel 函数 $f_0, g_0, h_0$，并取包含各自例外集的 Borel 零测集 $B_f, B_g, B_h \subseteq \mathbb{R}^d$。在 $B_f, B_g$ 上将 $f_0, g_0$ 改为 $0$ 得到 $f_1 \le f$ 与 $g_1 \le g$，在 $B_h$ 上将 $h_0$ 改为 $+\infty$ 得到 $h_1 \ge h$。三者均为取值于 $[0, \infty]$ 的 Borel 可测函数，积分与原函数完全相同，且对一切 $x, y \in \mathbb{R}^d$ 仍满足 $h_1((1-\theta)x + \theta y) \ge f_1(x)^{1-\theta} g_1(y)^\theta$。因此以下不妨直接设 $f, g, h$ 为 Borel 可测函数，其中 $h$ 允许取值 $+\infty$。若 $\int_{\mathbb{R}^d} h = +\infty$ 则结论平凡；否则不妨设 $0 < I \coloneqq \int_{\mathbb{R}^d} f < \infty$ 且 $0 < J \coloneqq \int_{\mathbb{R}^d} g < \infty$，积分无穷情形可借由截断函数单调逼近处理。经归一化 $\tilde{f} = f/I,\, \tilde{g} = g/J,\, \tilde{h} = h/(I^{1-\theta} J^\theta)$，问题化归为：若非负 Borel 函数满足 $\int \tilde{f} = \int \tilde{g} = 1$ 且 $\tilde{h}((1-\theta)x + \theta y) \ge \tilde{f}(x)^{1-\theta}\tilde{g}(y)^\theta$，则 $\int \tilde{h} \ge 1$。

  *基础步 $d = 1$*：记分布函数 $F(x) \coloneqq \int_{-\infty}^x \tilde{f}(s)\,\mathrm{d} s$ 与 $G(y) \coloneqq \int_{-\infty}^y \tilde{g}(s)\,\mathrm{d} s$，在 $(0, 1)$ 上定义分位数右逆 $u(t) \coloneqq \inf\{x \in \mathbb{R} \mid F(x) \ge t\}$ 与 $v(t) \coloneqq \inf\{y \in \mathbb{R} \mid G(y) \ge t\}$。由 $F, G$ 连续且 $\lim_{-\infty} = 0,\, \lim_{+\infty} = 1$，有 $F(u(t)) = t$ 与 $G(v(t)) = t$，故 $u, v$ 严格递增从而几乎处处可微。由第 5 章 Lebesgue 微分定理，$F$ 在除去零测集 $N$ 外处处可微且 $F' = \tilde{f}$；因 $F$ 绝对连续故 $F(N)$ 为零测集，而 $u^{-1}(N) \subseteq F(N)$ 亦为零测集，从而对几乎所有 $t \in (0, 1)$ 满足链式法则 $\tilde{f}(u(t)) u'(t) = 1$（同理 $\tilde{g}(v(t)) v'(t) = 1$ a.e.）。令 $w(t) \coloneqq (1 - \theta) u(t) + \theta v(t)$，则 $w$ 严格递增且由加权算术–几何平均不等式（Young 不等式）得 $w'(t) = (1 - \theta) u'(t) + \theta v'(t) \ge u'(t)^{1-\theta} v'(t)^\theta > 0$ a.e.。因 $\tilde{h}$ 为 Borel 可测且 $w$ 严格递增，复合函数 $\tilde{h} \circ w$ 自动 Borel 可测；由单调函数积分换元且跳跃部仅贡献非负测度，得
  
$$
\begin{aligned}
\int_\mathbb{R} \tilde{h}(z)\,\mathrm{d} z
    &\ge \int_0^1 \tilde{h}\bigl(w(t)\bigr)\,w'(t)\,\mathrm{d} t \\
    &\ge \int_0^1 \tilde{f}\bigl(u(t)\bigr)^{1-\theta}\tilde{g}\bigl(v(t)\bigr)^\theta\, u'(t)^{1-\theta} v'(t)^\theta\,\mathrm{d} t
     = \int_0^1 1\,\mathrm{d} t = 1.
\end{aligned}
$$

  *归纳步 $d - 1 \to d$*：将 $z \in \mathbb{R}^d$ 记为 $(z', z_d) \in \mathbb{R}^{d-1} \times \mathbb{R}$。由于 $\tilde{f}, \tilde{g}, \tilde{h}$ 在 $\mathbb{R}^{d-1} \times \mathbb{R}$ 上为 Borel 可测函数，对**每一个**固定的 $x_d, y_d, z_d \in \mathbb{R}$，截面函数 $\tilde{f}(\cdot, x_d), \tilde{g}(\cdot, y_d), \tilde{h}(\cdot, z_d)$ 均为 $\mathbb{R}^{d-1}$ 上的 Borel 可测函数；进而由 Tonelli 定理，边缘积分 $F(x_d) \coloneqq \int_{\mathbb{R}^{d-1}} \tilde{f}(x', x_d)\,\mathrm{d} x'$、$G(y_d) \coloneqq \int_{\mathbb{R}^{d-1}} \tilde{g}(y', y_d)\,\mathrm{d} y'$ 与 $H(z_d) \coloneqq \int_{\mathbb{R}^{d-1}} \tilde{h}(z', z_d)\,\mathrm{d} z'$ 皆为 $\mathbb{R}$ 上取值于 $[0, \infty]$ 的 Borel 可测函数，且 $\int_\mathbb{R} F = \int_\mathbb{R} G = 1$。因 Borel 集 $\{F = \infty\}$ 与 $\{G = \infty\}$ 均为一维零测集，令 $F_0 \coloneqq F\mathbf{1}_{\{F < \infty\}}$ 与 $G_0 \coloneqq G\mathbf{1}_{\{G < \infty\}}$。对任意 $x_d, y_d \in \mathbb{R}$ 及 $z_d = (1 - \theta)x_d + \theta y_d$，当 $F_0(x_d)$ 或 $G_0(y_d)$ 为零时 $H(z_d) \ge F_0(x_d)^{1-\theta} G_0(y_d)^\theta$ 平凡成立；其余情形下 $F(x_d), G(y_d) < \infty$，对 Borel 截面施用 $d-1$ 维归纳假设即得 $H(z_d) \ge F_0(x_d)^{1-\theta} G_0(y_d)^\theta$。最后对一维 Borel 函数 $F_0, G_0, H$ 施用 $d = 1$ 结论并结合 Tonelli 定理，即完成归纳。

  **(2) 推演 Brunn–Minkowski 与欧氏等周不等式**。若两集合中有一个测度为零或无穷，由 $A+B$ 包含两者各自的平移即得结论。以下设二者测度均为正且有限。当 $(1-\theta)A+\theta B$ 可测时，在 (1) 中取 $f = \mathbf{1}_A,\, g = \mathbf{1}_B,\, h = \mathbf{1}_{(1-\theta)A + \theta B}$，立得乘性形式 $m^d((1-\theta)A + \theta B) \ge m^d(A)^{1-\theta} m^d(B)^\theta$。若 $m^d(A), m^d(B) > 0$，作单位体积缩放 $\widetilde{A} \coloneqq m^d(A)^{-1/d} A$、$\widetilde{B} \coloneqq m^d(B)^{-1/d} B$，并选取 $\theta \coloneqq \frac{m^d(B)^{1/d}}{m^d(A)^{1/d} + m^d(B)^{1/d}} \in (0, 1)$，则 $(1-\theta)\widetilde{A} + \theta\widetilde{B} = \frac{A + B}{m^d(A)^{1/d} + m^d(B)^{1/d}}$。代入乘性不等式得
  
$$
\frac{m^d(A + B)}{\bigl(m^d(A)^{1/d} + m^d(B)^{1/d}\bigr)^d} \ge 1^{1-\theta}\cdot 1^\theta = 1,
$$

  开 $d$ 次方即得 Brunn–Minkowski 不等式。进一步，取 $B = \varepsilon \mathbb{B}^d$（半径 $\varepsilon$ 的欧氏球，$m^d(B) = \varepsilon^d \omega_d$），二项展开右端得 $m^d(A + \varepsilon \mathbb{B}^d) \ge m^d(A) + d\,\varepsilon\,\omega_d^{1/d} m^d(A)^{\frac{d-1}{d}}$，由此立得 Minkowski 外表面积下界
  
$$
\liminf_{\varepsilon \to 0^+} \frac{m^d(A + \varepsilon \mathbb{B}^d) - m^d(A)}{\varepsilon}
    \ge d\,\omega_d^{1/d}\, m^d(A)^{\frac{d-1}{d}},
$$

  直接衔接第 5 章定理 5.15 的尖锐欧氏等周不等式。 $\blacksquare$

## 6.2 $L^p$ 空间完备性、对偶性与弱 $L^{p,\infty}$ 几何

> [!NOTE] 定义 6.6（$L^p(X, \mu)$ 空间）
> 设 $(X, \mathcal{F}, \mu)$ 为测度空间，$1 \le p \le \infty$。将满足 $\|f\|_p < \infty$ 的复值（或实值）可测函数按“几乎处处相等”（$f \sim g \iff \mu(\{f \neq g\}) = 0$）取商等价类，所得赋范线性空间记为 $L^p(X, \mu)$（Minkowski 不等式保证 $\|\cdot\|_p$ 满足三角不等式）。

不同底空间上 $L^p$ 的包含方向截然相反，常令初学者混淆，特归纳如下：

  
  
  
**表 6.1：三类典型测度空间上 $L^p$ 空间的包含关系（$1 \le p < q \le \infty$）**

  
  
| **底空间** | **包含方向** | **决定机理** | **典型标尺反例** |
| --- | --- | --- | --- |
| 有限测度（如 $[0,1]$） | $L^q \hookrightarrow L^p$ | Hölder：$\\|f\\|_p \le \mu(X)^{\frac{1}{p}-\frac{1}{q}}\\|f\\|_q$ | 局部奇性 $x^{-\alpha}$ |
| 计数测度 $\ell^p(\mathbb{N})$ | $\ell^p \hookrightarrow \ell^q$ | 尾部小项满足 $\|a_k\|^q \le \|a_k\|^p$ | 缓衰序列 $k^{-\beta}$ |
| 欧氏空间 $\mathbb{R}^d$ | **互不包含** | 局部奇性与无穷远衰减相互制约 | $\|x\|^{-\alpha}\mathbf{1}_{B_1}$ 与 $(1+\|x\|)^{-\beta}$ |

  

### 6.2.1 Riesz–Fischer 完备性定理与稠密子空间

正是下面这条定理彻底弥补了 Riemann 积分空间不完备的历史缺口。

> [!IMPORTANT] 定理 6.7（Riesz–Fischer 完备性定理）
> 对任意测度空间 $(X, \mathcal{F}, \mu)$ 与任意 $1 \le p \le \infty$，$L^p(X, \mu)$ 是**完备赋范空间**（Banach 空间）。而且若 $f_n \to f$ 于 $L^p$ 中收敛，必存在子列 $f_{n_k} \to f$ $\mu$-a.e.。

**证明.** **情形一：$1 \le p < \infty$**。设 $\{f_n\}$ 为 $L^p(\mu)$ 中的 Cauchy 序列。逐项抽取递增下标 $n_1 < n_2 < \cdots$ 使
  
$$
\|f_{n_{k+1}} - f_{n_k}\|_p < 2^{-k}, \qquad \forall k \ge 1.
$$

  令 $g_1 \coloneqq f_{n_1}$、$g_{k+1} \coloneqq f_{n_{k+1}} - f_{n_k}$，则 $\sum_{k=1}^\infty \|g_k\|_p \le \|f_{n_1}\|_p + 1 \eqqcolon M < \infty$。考察非负部分和 $G_N \coloneqq \sum_{k=1}^N |g_k|$ 及其逐点递增极限 $G \coloneqq \sum_{k=1}^\infty |g_k|$。由 Minkowski 不等式，对一切 $N$ 有 $\|G_N\|_p \le \sum_{k=1}^N \|g_k\|_p \le M$，故 $\int_X G_N^p\,\mathrm{d}\mu \le M^p$。对 $G_N^p \uparrow G^p$ 应用单调收敛定理 4.9，得 $\int_X G^p\,\mathrm{d}\mu \le M^p < \infty$，从而 $G(x) < \infty$ $\mu$-a.e.。

  因此级数 $\sum_{k=1}^\infty g_k(x)$ 在 $\mu$-a.e. $x$ 处绝对收敛，即子列 $f_{n_k}(x) = \sum_{j=1}^k g_j(x)$ 在 $\mu$-a.e. 处收敛于某可测函数 $f(x)$（在零测集上令 $f=0$）。因 $|f - f_{n_k}|^p \le (2G)^p \in L^1(\mu)$ 且 $|f - f_{n_k}|^p \to 0$ $\mu$-a.e.，由控制收敛定理 4.11 立得 $\|f - f_{n_k}\|_p \to 0$（同时 $f \in L^p$）。最后，因 $\{f_n\}$ 本身是 Cauchy 列，由 $\|f_n - f\|_p \le \|f_n - f_{n_k}\|_p + \|f_{n_k} - f\|_p$ 即证全列 $f_n \to f$ 于 $L^p$ 中收敛。

  **情形二：$p = \infty$**。令零测集
  
$$
\begin{aligned}
N &\coloneqq \Bigl(\bigcup_{n=1}^{\infty} \{|f_n| > \|f_n\|_\infty\}\Bigr) \\
      &\quad \cup \Bigl(\bigcup_{m,n=1}^{\infty} \{|f_m - f_n| > \|f_m - f_n\|_\infty\}\Bigr).
\end{aligned}
$$

  显然 $\mu(N) = 0$，而在 $X \setminus N$ 上 $\{f_n\}$ 为**一致 Cauchy 列**，故在 $X \setminus N$ 上一致收敛于某有界可测函数 $f$（在 $N$ 上补定义 $0$），从而 $\|f_n - f\|_\infty = \sup_{X \setminus N} |f_n - f| \to 0$。 $\blacksquare$

> [!IMPORTANT] 命题 6.8（$L^p$ 的稠密子空间与可分性）
> 对 $1 \le p < \infty$：(1) 有限测度支集上的简单函数在 $L^p(X, \mu)$ 中稠密；(2) 在欧氏空间 $\mathbb{R}^d$ 上，紧支连续函数空间 $C_c(\mathbb{R}^d)$ 与紧支光滑函数空间 $C_c^\infty(\mathbb{R}^d)$（借由标准磨光子 $\eta_\varepsilon * f \to f$）均在 $L^p(\mathbb{R}^d)$ 中稠密，且 $L^p(\mathbb{R}^d)$ 是**可分 Banach 空间**；(3) 反观端点 $L^\infty(\mathbb{R}^d)$ 既不含稠密连续子空间，也**不可分**（见习题 6.4）。

### 6.2.2 对偶空间 $(L^p)^* \cong L^{p'}$ 与非自反性

由 Hölder 不等式，每个 $g \in L^{p'}(X, \mu)$ 通过配对 $\Lambda_g(f) \coloneqq \int_X f g\,\mathrm{d}\mu$ 诱导出 $L^p(X, \mu)$ 上范数不超过 $\|g\|_{p'}$ 的有界线性泛函。利用 Radon–Nikodym 定理可以证明：当 $1 \le p < \infty$ 且测度空间 $\sigma$-有限时，这就是全部连续线性泛函。

> [!IMPORTANT] 定理 6.9（$L^p$ 空间的对偶表示定理）
> 设 $(X, \mathcal{F}, \mu)$ 为 $\sigma$-有限测度空间，$1 \le p < \infty$，共轭指标 $p'$ 满足 $\frac{1}{p} + \frac{1}{p'} = 1$。则映射 $g \mapsto \Lambda_g$（$\Lambda_g(f) \coloneqq \int_X f g\,\mathrm{d}\mu$）给出等距同构
>
> $$
> \bigl(L^p(X, \mu)\bigr)^* \cong L^{p'}(X, \mu), \qquad \|\Lambda_g\|_{(L^p)^*} = \|g\|_{p'}.
> $$

**完整证明（有限测度核心情形）.** 先设 $\mu(X) < \infty$（$\sigma$-有限情形由递增有限耗尽 $X_n \uparrow X$ 拼合及 MCT 过渡）。

  **第一步（保范单射）**。Hölder 不等式给出 $\|\Lambda_g\| \le \|g\|_{p'}$。为证反向不等式，若 $p > 1$ 且 $\|g\|_{p'} > 0$，取对偶极值函数 $f \coloneqq |g|^{p'-2}\overline{g} \cdot \mathbf{1}_{\{g \neq 0\}}$，易算得 $\|f\|_p = \|g\|_{p'}^{p'/p}$ 且 $\Lambda_g(f) = \int |g|^{p'}\,\mathrm{d}\mu = \|g\|_{p'} \|f\|_p$；当 $p=1, p'=\infty$ 且 $\|g\|_\infty > 0$ 时，对任意 $\varepsilon \in (0, \|g\|_\infty)$ 取 $E_\varepsilon = \{|g| \ge \|g\|_\infty - \varepsilon\}$（$\mu(E_\varepsilon) > 0$）并令 $f = \mu(E_\varepsilon)^{-1}\frac{\overline{g}}{|g|}\mathbf{1}_{E_\varepsilon}$，有 $\|f\|_1 = 1$ 且 $\Lambda_g(f) \ge \|g\|_\infty - \varepsilon$。综上恒有 $\|\Lambda_g\| = \|g\|_{p'}$。

  **第二步（满射：借 Radon–Nikodym 构造 $g$）**。任取 $\Lambda \in (L^p(\mu))^*$。对每个 $E \in \mathcal{F}$，因 $\mu(X) < \infty$ 故 $\mathbf{1}_E \in L^p(\mu)$，定义复（或实）集函数 $\nu(E) \coloneqq \Lambda(\mathbf{1}_E)$。若 $\{E_k\}$ 两两不交且 $E = \bigsqcup_{k=1}^\infty E_k$，记部分和 $S_N = \sum_{k=1}^N \mathbf{1}_{E_k}$，则 $\|\mathbf{1}_E - S_N\|_p^p = \mu(\bigsqcup_{k>N} E_k) \to 0$（此处**关键依赖 $p < \infty$**），由 $\Lambda$ 连续性立得 $\nu(E) = \sum_{k=1}^\infty \nu(E_k)$，故 $\nu$ 的实部与虚部均为有限符号测度。

  且若 $\mu(E) = 0$ 则 $\mathbf{1}_E = 0$ 于 $L^p$ 中，故 $\nu(E) = 0$，即 $\nu \ll \mu$。对实虚部分别应用 Radon–Nikodym 定理 5.4，存在唯一 $g \in L^1(\mu)$ 使 $\Lambda(\mathbf{1}_E) = \int_E g\,\mathrm{d}\mu$，由线性性推广至一切简单函数。为证 $g \in L^{p'}(\mu)$，对每个 $n \ge 1$ 置截断集 $A_n = \{0 < |g| \le n\}$ 与有界测试函数 $f_n \coloneqq \mathbf{1}_{A_n} |g|^{p'-2}\overline{g}$（$p>1$）。由简单函数在 $L^\infty$ 中的一致逼近，有 $\Lambda(f_n) = \int_{A_n} |g|^{p'}\,\mathrm{d}\mu$，同时 $|\Lambda(f_n)| \le \|\Lambda\|\,\|f_n\|_p = \|\Lambda\| (\int_{A_n} |g|^{p'}\,\mathrm{d}\mu)^{1/p}$。整理得 $(\int_{A_n} |g|^{p'}\,\mathrm{d}\mu)^{1/p'} \le \|\Lambda\|$；令 $n \to \infty$ 借 MCT 得 $\|g\|_{p'} \le \|\Lambda\| < \infty$（$p=1$ 时同理验证 $|g| \le \|\Lambda\|$ a.e.）。最后因简单函数在 $L^p$ 稠密（命题 6.8），$\Lambda$ 与 $\Lambda_g$ 在整个 $L^p(\mu)$ 上一致。 $\blacksquare$

当 $1 < p < \infty$ 时，$(L^p)^{**} \cong (L^{p'})^* \cong L^p$，即 $L^p$ 是**自反 Banach 空间**；但 $p = 1$ 时上述可数可加性证明在 $L^\infty$ 处断裂（$\|\mathbf{1}_E - S_N\|_\infty = 1 \not\to 0$），事实上 $L^1([0,1]) \subsetneq (L^\infty([0,1]))^*$（见习题 6.4 与第 11 章 Hahn–Banach 延拓），$L^1$ 与 $L^\infty$ 皆**非自反**。

从单位球几何来看，$L^p$（$1 < p < \infty$）不仅自反，还具有定量圆润的**一致凸性**（第 11 章 Milman–Pettis 定理表明任意一致凸 Banach 空间皆自动自反）。定量刻画这一几何性质的正是平行四边形法则的 $L^p$ 推广——**Clarkson 不等式**：

> [!IMPORTANT] 定理 6.10（Clarkson 不等式与 $L^p$ 的一致凸性）
> 设 $(X, \mathcal{F}, \mu)$ 为测度空间，$f, g \in L^p(X, \mu)$，$p' = \frac{p}{p-1}$。
>
> 1. 当 $2 \le p < \infty$ 时，有
>
> $$
> \left\|\frac{f + g}{2}\right\|_p^p + \left\|\frac{f - g}{2}\right\|_p^p
>       \le \frac{1}{2}\bigl(\|f\|_p^p + \|g\|_p^p\bigr).
> $$
> 2. 当 $1 < p \le 2$ 时，有
>
> $$
> \left\|\frac{f + g}{2}\right\|_p^{p'} + \left\|\frac{f - g}{2}\right\|_p^{p'}
>       \le \left(\frac{\|f\|_p^p + \|g\|_p^p}{2}\right)^{p' - 1}.
> $$
>
>   由此立得：对一切 $1 < p < \infty$，$L^p(X, \mu)$ 是**一致凸 Banach 空间**（即对任意 $\varepsilon \in (0, 2]$ 存在 $\delta(\varepsilon) > 0$，使只要 $\|f\|_p, \|g\|_p \le 1$ 且 $\|f - g\|_p \ge \varepsilon$ 就有 $\bigl\|\frac{f+g}{2}\bigr\|_p \le 1 - \delta(\varepsilon)$）。

**证明.** **(1) $2 \le p < \infty$ 情形**。因 $q \coloneqq p/2 \ge 1$，初等不等式 $u^q + v^q \le (u+v)^q$（$u, v \ge 0$）与凸性 $\bigl(\frac{s+t}{2}\bigr)^q \le \frac{s^q + t^q}{2}$ 配合平行四边形法则给出对任意复数 $a, b \in \mathbb{C}$ 的逐点估计：
  
$$
\begin{aligned}
|a + b|^p + |a - b|^p
    &\le \bigl(|a + b|^2 + |a - b|^2\bigr)^{p/2}
     = 2^{p/2}\bigl(|a|^2 + |b|^2\bigr)^{p/2} \\
    &\le 2^{p - 1}\bigl(|a|^p + |b|^p\bigr).
\end{aligned}
$$

  两边除以 $2^p$ 后令 $a = f(x),\, b = g(x)$ 并对 $X$ 积分即得 (1)。

  **(2) $1 < p \le 2$ 情形**。考察二维线性变换 $S(a, b) \coloneqq (a + b,\, a - b)$：显然 $\|S\|_{\ell^1 \to \ell^\infty} = 1$（$\max(|a+b|, |a-b|) \le |a| + |b|$），而由平行四边形法则有 $\|S\|_{\ell^2 \to \ell^2} = \sqrt{2}$。对 $S$ 在 $(1, \infty)$ 与 $(2, 2)$ 间施用下文 Riesz–Thorin 复插值定理 6.15（参数 $\theta = 2/p'$，不依赖本定理），立得逐点界 $\bigl(|a+b|^{p'} + |a-b|^{p'}\bigr)^{1/p'} \le 2^{1/p'}\bigl(|a|^p + |b|^p\bigr)^{1/p}$，整理即
  
$$
\left(\left|\frac{a+b}{2}\right|^{p'} + \left|\frac{a-b}{2}\right|^{p'}\right)^{p/p'}
    \le \frac{|a|^p + |b|^p}{2}.
$$

  记 $r \coloneqq p'/p = p' - 1 \ge 1$，$h_1 \coloneqq \bigl|\frac{f+g}{2}\bigr|^p$ 与 $h_2 \coloneqq \bigl|\frac{f-g}{2}\bigr|^p$。对二点计数空间与 $(X, \mu)$ 施用指数 $r \ge 1$ 的 Minkowski 积分不等式（定理 6.2(3)），再代入上述逐点界：
  
$$
\begin{aligned}
\left(\left\|\frac{f+g}{2}\right\|_p^{p'} + \left\|\frac{f-g}{2}\right\|_p^{p'}\right)^{1/r}
    &= \left[\left(\int_X h_1\,\mathrm{d}\mu\right)^r + \left(\int_X h_2\,\mathrm{d}\mu\right)^r\right]^{1/r} \\
    &\le \int_X \bigl(h_1^r + h_2^r\bigr)^{1/r}\,\mathrm{d}\mu
     \le \frac{\|f\|_p^p + \|g\|_p^p}{2}.
\end{aligned}
$$

  两边取 $r = p' - 1$ 次方即证 (2)。最后，若 $\|f\|_p, \|g\|_p \le 1$ 且 $\|f - g\|_p \ge \varepsilon$，由 (1) 得 $\|\frac{f+g}{2}\|_p \le \bigl(1 - (\varepsilon/2)^p\bigr)^{1/p}$（$p \ge 2$），由 (2) 得 $\|\frac{f+g}{2}\|_p \le \bigl(1 - (\varepsilon/2)^{p'}\bigr)^{1/p'}$（$1 < p \le 2$），故 $L^p$ 一致凸。 $\blacksquare$

### 6.2.3 层蛋糕公式与弱 $L^{p,\infty}$（Marcinkiewicz）空间几何

调和分析中许多核心算子（如第 10 章的 Hardy–Littlewood 极大函数与 Hilbert 变换）在 $L^1$ 上并无界，但仍映射到更宽的**弱 $L^p$（Marcinkiewicz）空间**。理解它的钥匙是分布函数 $\lambda_f(\alpha) \coloneqq \mu(\{x \in X \mid |f(x)| > \alpha\})$（$\alpha > 0$）。

> [!IMPORTANT] 命题 6.11（层蛋糕表示公式（Layer-Cake Formula））
> 设 $(X, \mathcal{F}, \mu)$ 为 $\sigma$-有限测度空间，$f$ 可测，$0 < p < \infty$。则
>
> $$
> \int_X |f(x)|^p\,\mathrm{d}\mu(x) = p \int_0^{\infty} \alpha^{p-1}\,\lambda_f(\alpha)\,\mathrm{d}\alpha.
> $$

**证明.** 直接改写 $|f(x)|^p = \int_0^{|f(x)|} p\,\alpha^{p-1}\,\mathrm{d}\alpha = \int_0^\infty p\,\alpha^{p-1}\,\mathbf{1}_{\{|f(x)| > \alpha\}}\,\mathrm{d}\alpha$，两边对 $\mathrm{d}\mu(x)$ 积分并用 Tonelli 定理 4.19(1) 交换积分次序即证。 $\blacksquare$

> [!NOTE] 定义 6.12（弱 $L^{p,\infty}$ 空间（Marcinkiewicz 空间））
> 对 $0 < p < \infty$，定义可测函数 $f$ 的 **弱 $L^p$ 拟范数**为
>
> $$
> \|f\|_{L^{p,\infty}(X,\mu)} \coloneqq \sup_{\alpha > 0} \alpha\,\lambda_f(\alpha)^{1/p}.
> $$
>
>   记 $L^{p,\infty}(X, \mu) \coloneqq \{f \mid \|f\|_{L^{p,\infty}} < \infty\}$（约定 $L^{\infty,\infty} \coloneqq L^\infty$）。

由 Markov–Chebyshev 不等式 $\alpha^p \lambda_f(\alpha) \le \int_{\{|f|>\alpha\}} |f|^p\,\mathrm{d}\mu \le \|f\|_p^p$，立得连续嵌入 $L^p \hookrightarrow L^{p,\infty}$ 且 $\|f\|_{L^{p,\infty}} \le \|f\|_p$。但此嵌入严格真包含：在 $\mathbb{R}^d$ 上，临界幂函数

$$
f(x) = |x|^{-d/p}
$$

满足 $\lambda_f(\alpha) = m^d(B_{\alpha^{-p/d}}(0)) = \omega_d \alpha^{-p}$，从而 $\|f\|_{L^{p,\infty}} = \omega_d^{1/p} < \infty$，但它在原点与无穷远处双双对数发散，不属于任何强 $L^p(\mathbb{R}^d)$。此外，由包含关系 $\{|f+g| > \alpha\} \subseteq \{|f| > \alpha/2\} \cup \{|g| > \alpha/2\}$ 可得拟三角不等式：对 $p \ge 1$ 有 $\|f + g\|_{L^{p,\infty}} \le 2(\|f\|_{L^{p,\infty}} + \|g\|_{L^{p,\infty}})$（对 $0 < p < 1$ 常数改为 $2^{1/p}$）；当 $p > 1$ 时它等价于一个真范数，而 $p = 1$ 时 $L^{1,\infty}$ 距可范化恰好差一个对数因子 $\log N$。

为统一强 $L^p$、弱 $L^{p,\infty}$ 以及高维概率论中的亚高斯/次指数尾估计，现代分析将 $L^p$ 推广为**Lorentz 空间**与 **Orlicz 空间**两类精细尺度：

> [!NOTE] 定义 6.13（Lorentz 空间 $L^{p,q}$ 与 Orlicz 空间 $L^\Phi$）
> 设 $(X, \mathcal{F}, \mu)$ 为 $\sigma$-有限测度空间。
>
> 1. **递减重排与 Lorentz 空间**（Lorentz space）：定义可测函数 $f$ 的**递减重排**（decreasing rearrangement）为 $f^*(t) \coloneqq \inf\{\alpha > 0 \mid \lambda_f(\alpha) \le t\}$（$t > 0$）。对 $0 < p < \infty$ 与 $0 < q \le \infty$，定义 Lorentz 拟范数与空间 $L^{p, q}(X, \mu)$ 为
>
> $$
> \|f\|_{L^{p,q}} \coloneqq
>       \begin{cases}
>         \displaystyle\left(\int_0^{\infty} \bigl(t^{1/p} f^*(t)\bigr)^q\,\frac{\mathrm{d} t}{t}\right)^{1/q}, & 0 < q < \infty, \\[8pt]
>         \displaystyle\sup_{t > 0} t^{1/p} f^*(t) = \|f\|_{L^{p,\infty}}, & q = \infty.
>       \end{cases}
> $$
>
>     由层蛋糕公式易验证 $L^{p, p} = L^p$（严格等距：$\|f\|_{L^{p,p}} = \|f^*\|_{L^p(0,\infty)} = \|f\|_{L^p}$），$L^{p, \infty}$ 即弱 $L^p$ 空间，且对次指标单调嵌入：$0 < q_1 < q_2 \le \infty \implies L^{p, q_1} \hookrightarrow L^{p, q_2}$（故当 $p\ge 1$ 时 $L^{p, 1} \hookrightarrow L^p \hookrightarrow L^{p, \infty}$，当 $0<p<1$ 时则有 $L^p\hookrightarrow L^{p,1}\hookrightarrow L^{p,\infty}$）。
> 2. **Orlicz 空间与 Luxemburg 范数**（Orlicz space）：设 $\Phi : [0, \infty) \to [0, \infty)$ 为递增凸函数，满足 $\Phi(0) = 0$ 与 $\lim_{t\to\infty}\Phi(t) = \infty$（称为 **Orlicz / Young 函数**）。定义 **Luxemburg 范数**
>
> $$
> \begin{aligned}
> \|f\|_{L^\Phi} \coloneqq \inf\Bigl\{\lambda > 0 \;\Big|\;
>       &\int_X \Phi\!\left(\frac{|f(x)|}{\lambda}\right)\mathrm{d}\mu(x) \le 1\Bigr\},
> \end{aligned}
> $$
>
>     相应空间 $L^\Phi(X, \mu) \coloneqq \{f \mid \|f\|_{L^\Phi} < \infty\}$ 构成 Banach 空间。

Lorentz 空间把 Marcinkiewicz 实插值细化为 Hunt 插值尺度，且对卷积有 O'Neil 精细不等式（解释了为何下文 $|x|^{\alpha-d} \in L^{\frac{d}{d-\alpha}, \infty}$ 与 $L^p$ 卷积能升级入强 $L^q$）。而 Orlicz 空间在 $\Phi(t) = t^p$ 时退化为 $L^p$，在 $\Phi(t) = t\ln(1+t)$ 时给出 $L\log L$ 空间（恰好刻画局部 Hardy–Littlewood 极大函数可积性）；在概率空间上取指数 Orlicz 函数 $\psi_2(t) = e^{t^2} - 1$ 与 $\psi_1(t) = e^t - 1$，所得 Luxemburg 范数 $\|X\|_{\psi_2}$ 与 $\|X\|_{\psi_1}$ 正是**卷七第 4 章**中刻画亚高斯（sub-Gaussian）与次指数（sub-exponential）随机变量及高维集中不等式的标准范数。

## 6.3 算子插值引擎：Riesz–Thorin 复插值与 Marcinkiewicz 实插值

算子插值理论是现代调和分析与 PDE 估计的核心工具，主要包含两类互补的方法：依赖复分析最大模原理的**复插值**（Riesz–Thorin）与依赖水平集实截断的**实插值**（Marcinkiewicz）。

### 6.3.1 Hadamard 三线引理与 Riesz–Thorin 复插值定理

> [!IMPORTANT] 引理 6.14（Hadamard 三线引理）
> 设函数 $F(z)$ 在闭带形域 $S = \{z \in \mathbb{C} \mid 0 \le \operatorname{Re} z \le 1\}$ 上连续且有界，在开带形域 $0 < \operatorname{Re} z < 1$ 上全纯。若在两条边界直线上满足
>
> $$
> \sup_{t \in \mathbb{R}} |F(it)| \le M_0, \qquad \sup_{t \in \mathbb{R}} |F(1 + it)| \le M_1 \qquad (M_0, M_1 > 0),
> $$
>
>   则对一切 $\theta \in [0, 1]$ 与 $t \in \mathbb{R}$ 均有对数凸界：$|F(\theta + it)| \le M_0^{1-\theta} M_1^\theta$。

**证明.** 对任意阻尼参数 $\varepsilon > 0$，构造辅助全纯函数
  
$$
F_\varepsilon(z) \coloneqq F(z)\,M_0^{z - 1} M_1^{-z}\,e^{\varepsilon(z^2 - 1)}.
$$

  在两条竖直边界 $\operatorname{Re} z = 0$ 与 $\operatorname{Re} z = 1$ 上，因 $|e^{\varepsilon(x^2 - y^2 - 1)}| \le e^{-\varepsilon y^2} \le 1$，有 $|F_\varepsilon(it)| \le 1$ 与 $|F_\varepsilon(1 + it)| \le 1$。而在带形域内部，设 $|F(z)| \le B$，则
  
$$
|F_\varepsilon(x + iy)| \le B\,\max(M_0^{-1}, M_1^{-1})\,e^{-\varepsilon y^2} \xrightarrow{|y| \to \infty} 0
$$

  关于 $x \in [0, 1]$ 一致成立。于是选取充分大的 $R > 0$ 使上下水平边 $|y| = R$ 上亦有 $|F_\varepsilon| \le 1$。在有界矩形 $[0, 1] \times [-R, R]$ 上应用全纯函数最大模原理（见第 7 章），立得 $|F_\varepsilon(z)| \le 1$ 对矩形内一切点成立；令 $R \to \infty$ 再令 $\varepsilon \to 0^+$，即得 $|F(\theta + it)| \le M_0^{1-\theta} M_1^\theta$。 $\blacksquare$

> [!IMPORTANT] 定理 6.15（Riesz–Thorin 复插值定理）
> 设 $(X, \mu)$ 与 $(Y, \nu)$ 为 $\sigma$-有限测度空间，$1 \le p_0, p_1, q_0, q_1 \le \infty$。设 $T$ 是定义在复值简单可积函数空间 $\mathcal{S}_0(X)$ 上的线性算子，在两端点均满足强型界：
>
> $$
> \|Tf\|_{L^{q_0}(Y)} \le M_0\,\|f\|_{L^{p_0}(X)}, \qquad \|Tf\|_{L^{q_1}(Y)} \le M_1\,\|f\|_{L^{p_1}(X)}.
> $$
>
>   对任意 $\theta \in (0, 1)$，定义插值指标 $p_\theta, q_\theta \in [1, \infty]$ 满足倒数线性凸组合
>
> $$
> \frac{1}{p_\theta} = \frac{1 - \theta}{p_0} + \frac{\theta}{p_1}, \qquad \frac{1}{q_\theta} = \frac{1 - \theta}{q_0} + \frac{\theta}{q_1}.
> $$
>
>   则 $T$ 对一切 $f \in \mathcal{S}_0(X)$（从而在 $p_\theta < \infty$ 时唯一连续延拓至 $L^{p_\theta}(X)$）满足**无常数损失的对数凸界**：
>
> $$
> \|Tf\|_{L^{q_\theta}(Y)} \le M_0^{1-\theta} M_1^\theta\,\|f\|_{L^{p_\theta}(X)}.
> $$

**证明.** 不妨设 $M_0, M_1 > 0$（否则 $T \equiv 0$ 显然）；若 $p_0 = p_1$ 且 $q_0 = q_1$ 亦显然。由对偶性（定理 6.9 及简单函数稠密性，$q_\theta=1$ 时用有限测度集截断符号函数并作简单函数逼近），只需对一切满足 $\|f\|_{p_\theta} = 1$ 与 $\|g\|_{q_\theta'} = 1$ 的非零简单函数
  
$$
f = \sum_{j=1}^m a_j e^{i\alpha_j}\,\mathbf{1}_{A_j}, \qquad g = \sum_{k=1}^\ell b_k e^{i\beta_k}\,\mathbf{1}_{B_k}
$$

  （$a_j, b_k > 0$，$\{A_j\}$、$\{B_k\}$ 各两两不交且有限测度）证明 $\bigl|\int_Y (Tf)\,g\,\mathrm{d}\nu\bigr| \le M_0^{1-\theta} M_1^\theta$。

  构造复仿射倒数指数函数
  
$$
\alpha(z) \coloneqq \frac{1-z}{p_0} + \frac{z}{p_1}, \qquad \beta(z) \coloneqq \frac{1-z}{q_0'} + \frac{z}{q_1'},
$$

  注意 $\alpha(\theta) = 1/p_\theta$ 与 $\beta(\theta) = 1/q_\theta'$。若 $p_\theta < \infty$ 且 $q_\theta' < \infty$（若其一为 $\infty$，则对应的 $p_0=p_1=\infty$ 或 $q_0=q_1=1$，此时直接令 $f_z \equiv f$ 或 $g_z \equiv g$ 即可），定义解析函数族
  
$$
\begin{aligned}
f_z &\coloneqq \sum_{j=1}^m a_j^{p_\theta \alpha(z)} e^{i\alpha_j}\,\mathbf{1}_{A_j}, \\
    g_z &\coloneqq \sum_{k=1}^\ell b_k^{q_\theta' \beta(z)} e^{i\beta_k}\,\mathbf{1}_{B_k},
\end{aligned}
$$

  并考察复函数
  
$$
\begin{aligned}
F(z) &\coloneqq \int_Y (T f_z)\,g_z\,\mathrm{d}\nu \\
         &= \sum_{j=1}^m \sum_{k=1}^\ell a_j^{p_\theta \alpha(z)} b_k^{q_\theta' \beta(z)} e^{i(\alpha_j+\beta_k)} \int_Y (T\mathbf{1}_{A_j})\mathbf{1}_{B_k}\,\mathrm{d}\nu.
\end{aligned}
$$

  由于 $a_j, b_k > 0$ 且总和仅有限项，$F(z)$ 是整函数且在闭带形域 $0 \le \operatorname{Re} z \le 1$ 上有界，同时 $F(\theta) = \int_Y (Tf)\,g\,\mathrm{d}\nu$。

  现在检验两条边界直线。当 $z = it$（$\operatorname{Re} z = 0$）时，$\operatorname{Re}\alpha(it) = 1/p_0$，故 $|f_{it}| = |f|^{p_\theta / p_0}$。若 $p_0 < \infty$，则 $\|f_{it}\|_{p_0}^{p_0} = \int |f|^{p_\theta}\,\mathrm{d}\mu = 1$；若 $p_0 = \infty$，则 $|f_{it}| = \mathbf{1}_{\{f\neq 0\}}$ 从而 $\|f_{it}\|_\infty = 1$。同理恒有 $\|g_{it}\|_{q_0'} = 1$。于是 Hölder 不等式与端点界给出
  
$$
|F(it)| \le \|T f_{it}\|_{q_0}\,\|g_{it}\|_{q_0'} \le M_0\,\|f_{it}\|_{p_0}\,\|g_{it}\|_{q_0'} = M_0.
$$

  完全对称地，在右边界 $z = 1 + it$ 上有 $|F(1 + it)| \le M_1$。应用 Hadamard 三线引理 6.14 于 $z = \theta$，立即证得
  
$$
\Bigl|\int_Y (Tf)\,g\,\mathrm{d}\nu\Bigr| = |F(\theta)| \le M_0^{1-\theta} M_1^\theta. \qedhere
$$ $\blacksquare$

Riesz–Thorin 定理的直观几何图像是**算子型图**（type diagram）的凸性：将 $(\frac{1}{p}, \frac{1}{q}) \in [0,1]^2$ 绘在单位正方形中，则 $\ln \|T\|_{L^p \to L^q}$ 是 $(\frac{1}{p}, \frac{1}{q})$ 上的凸函数。其直接应用包括：(1) 第 9 章的 **Hausdorff–Young 不等式** $\|\widehat{f}\|_{p'} \le \|f\|_p$（$1 \le p \le 2$），仅需在 $\|\widehat{f}\|_\infty \le \|f\|_1$ 与 Plancherel 等距 $\|\widehat{f}\|_2 = \|f\|_2$ 之间直接插值；(2) 若算子本身随复参数 $z$ 解析变化，上述证明可推广为 **Stein 解析插值定理**。

### 6.3.2 Marcinkiewicz 实插值定理：由弱型端点升级为强型

然而在奇异积分与极大函数理论（第 10 章）中，端点往往**不再满足强型界**（例如 Hilbert 变换与 Hardy–Littlewood 极大算子在 $L^1$ 上无界），而仅满足**弱型 $(p, q)$ 界**：$\|Tf\|_{L^{q,\infty}} \le A \|f\|_{L^p}$。此时 Riesz–Thorin 定理不再适用，而 **Marcinkiewicz 实插值定理**不仅只需两端弱型估计，还可放宽至**次线性算子**（$|T(f+g)| \le |Tf| + |Tg|$）。

> [!IMPORTANT] 定理 6.16（Marcinkiewicz 实插值定理）
> 设 $(X, \mu)$ 与 $(Y, \nu)$ 为 $\sigma$-有限测度空间，$1 \le p_0 < p_1 \le \infty$。设 $T$ 为定义在 $L^{p_0}(X) + L^{p_1}(X)$ 上的次线性算子，同时满足弱型 $(p_0, p_0)$ 与弱型 $(p_1, p_1)$ 估计（当 $p_1 = \infty$ 时即强型 $(\infty, \infty)$）：
>
> $$
> \|Tf\|_{L^{p_0, \infty}(Y)} \le A_0\,\|f\|_{L^{p_0}(X)}, \qquad \|Tf\|_{L^{p_1, \infty}(Y)} \le A_1\,\|f\|_{L^{p_1}(X)}.
> $$
>
>   则对任意中间指标 $p \in (p_0, p_1)$（记 $\frac{1}{p} = \frac{1-\theta}{p_0} + \frac{\theta}{p_1}$），$T$ 自动升级为**强型 $(p, p)$ 有界算子**：
>
> $$
> \|Tf\|_{L^p(Y)} \le C(p, p_0, p_1)\,A_0^{1-\theta} A_1^\theta\,\|f\|_{L^p(X)},
> $$
>
>   其中显式常数在 $p_1 < \infty$ 时取 $C = 2\bigl(\frac{p}{p-p_0} + \frac{p}{p_1-p}\bigr)^{1/p}$，在 $p_1 = \infty$ 时取 $C = 2\bigl(\frac{p}{p-p_0}\bigr)^{1/p}$。

**证明.** 不妨设 $A_0, A_1 > 0$（若有常数为零，先用正数代替，最后令其趋于零）。证明的核心思想是**随高度 $\alpha$ 动态调节的水平截断拆分**：固定待优化的标度常数 $\gamma > 0$，对每个阈值 $\alpha > 0$ 将 $f \in L^p(X)$ 拆为高部（放进 $L^{p_0}$）与低部（放进 $L^{p_1}$）：
  
$$
\begin{gathered}
f = f_0^\alpha + f_1^\alpha, \\
    f_0^\alpha \coloneqq f\,\mathbf{1}_{\{|f| > \gamma\alpha\}}, \qquad f_1^\alpha \coloneqq f\,\mathbf{1}_{\{|f| \le \gamma\alpha\}}.
\end{gathered}
$$

  注意当 $|f| > \gamma\alpha$ 时 $|f|^{p_0} \le (\gamma\alpha)^{p_0 - p}|f|^p$，而 $p_1<\infty$ 且 $|f| \le \gamma\alpha$ 时 $|f|^{p_1} \le (\gamma\alpha)^{p_1 - p}|f|^p$，故 $f_0^\alpha \in L^{p_0}(X)$ 且 $f_1^\alpha \in L^{p_1}(X)$。由次线性性 $|Tf| \le |T f_0^\alpha| + |T f_1^\alpha|$，立得分布函数拆分：
  
$$
\lambda_{Tf}(\alpha) \le \lambda_{T f_0^\alpha}\Bigl(\frac{\alpha}{2}\Bigr) + \lambda_{T f_1^\alpha}\Bigl(\frac{\alpha}{2}\Bigr).
$$

  **情形一：$p_1 < \infty$**。将两端弱型界代入层蛋糕公式（命题 6.11）：
  
$$
\begin{aligned}
\|Tf\|_p^p
    &= p \int_0^{\infty} \alpha^{p-1} \lambda_{Tf}(\alpha)\,\mathrm{d}\alpha \\
    &\le p \int_0^{\infty} \alpha^{p-1} \Bigl(\frac{2 A_0}{\alpha}\Bigr)^{p_0} \Bigl(\int_{\{|f|>\gamma\alpha\}} |f(x)|^{p_0}\,\mathrm{d}\mu(x)\Bigr)\mathrm{d}\alpha \\
    &\quad + p \int_0^{\infty} \alpha^{p-1} \Bigl(\frac{2 A_1}{\alpha}\Bigr)^{p_1} \Bigl(\int_{\{|f|\le\gamma\alpha\}} |f(x)|^{p_1}\,\mathrm{d}\mu(x)\Bigr)\mathrm{d}\alpha.
\end{aligned}
$$

  对两项分别应用 Tonelli 定理 4.19(1) 交换 $\mathrm{d}\alpha$ 与 $\mathrm{d}\mu(x)$：
  
- 第一项内层积分（因 $p > p_0$ 收敛）：$\int_0^{|f(x)|/\gamma} \alpha^{p - p_0 - 1}\,\mathrm{d}\alpha = \frac{(|f(x)|/\gamma)^{p - p_0}}{p - p_0}$；
- 第二项内层积分（因 $p < p_1$ 收敛）：$\int_{|f(x)|/\gamma}^\infty \alpha^{p - p_1 - 1}\,\mathrm{d}\alpha = \frac{(|f(x)|/\gamma)^{p - p_1}}{p_1 - p}$。

  合并得到对任意 $\gamma > 0$ 成立的精确不等式：
  
$$
\|Tf\|_p^p \le p\Bigl[\frac{(2A_0)^{p_0}}{\gamma^{p - p_0}(p - p_0)} + \frac{(2A_1)^{p_1}}{\gamma^{p - p_1}(p_1 - p)}\Bigr] \|f\|_p^p.
$$

  令两项分子系数平衡，即取 $\gamma^{p_1 - p_0} = \frac{(2A_0)^{p_0}}{(2A_1)^{p_1}}$。代入检验幂次：由 $\frac{1}{p} = \frac{1-\theta}{p_0} + \frac{\theta}{p_1}$ 解得 $p(1-\theta) = \frac{p_0(p_1-p)}{p_1-p_0}$ 与 $p\theta = \frac{p_1(p-p_0)}{p_1-p_0}$，于是
  
$$
(2A_0)^{p_0} \gamma^{p_0 - p} = (2A_1)^{p_1} \gamma^{p_1 - p} = 2^p A_0^{p(1-\theta)} A_1^{p\theta}.
$$

  两边开 $p$ 次方即得所证显式常数界。

  **情形二：$p_1 = \infty$**。直接选定 $\gamma \coloneqq \frac{1}{2 A_1}$。则 $\|T f_1^\alpha\|_\infty \le A_1 \|f_1^\alpha\|_\infty \le A_1 \gamma \alpha = \frac{\alpha}{2}$，故 $\lambda_{T f_1^\alpha}(\alpha/2) = 0$ 恒为零。仅存第一项，代入 $\gamma = (2A_1)^{-1}$ 并注意到 $1-\theta = \frac{p_0}{p}$、$\theta = \frac{p-p_0}{p}$：
  
$$
\begin{aligned}
\|Tf\|_p^p
    &\le \frac{p}{p - p_0} (2A_0)^{p_0} (2A_1)^{p - p_0} \|f\|_p^p \\
    &= \frac{p}{p - p_0}\, 2^p A_0^{p(1-\theta)} A_1^{p\theta} \|f\|_p^p,
\end{aligned}
$$

  两边开 $p$ 次方即得证。 $\blacksquare$

当端点算子改变可积指标（即非对角情形：$T$ 满足弱型 $(p_0, q_0)$ 与弱型 $(p_1, q_1)$，其中 $1 \le p_0 < p_1 < \infty$、$q_0 \neq q_1$ 且 $p_i \le q_i$）时，借助上述水平截断配合指数 $r_i \coloneqq q_i/p_i \ge 1$ 的 Minkowski 积分不等式，同样可导出中间指标 $(p_\theta, q_\theta)$ 上的强型 $(p_\theta, q_\theta)$ 界。其最核心的应用之一是如下分数阶积分不等式——它在第 15 章用于推导 Sobolev 嵌入，在第 17 章直接驱动色散方程的 Strichartz 估计：

> [!IMPORTANT] 定理 6.17（Hardy–Littlewood–Sobolev（HLS）分数阶积分不等式）
> 设 $d \ge 1$，$0 < \alpha < d$。定义 $\mathbb{R}^d$ 上的 **Riesz 位势（分数阶积分算子）**
>
> $$
> (I_\alpha f)(x) \coloneqq \int_{\mathbb{R}^d} \frac{f(y)}{|x - y|^{d - \alpha}}\,\mathrm{d} y.
> $$
>
>   设 $1 < p < q < \infty$ 满足标度临界关系
>
> $$
> \frac{1}{p} - \frac{1}{q} = \frac{\alpha}{d}.
> $$
>
>   则存在仅依赖 $d, \alpha, p$ 的常数 $C_{d, \alpha, p} > 0$，使得对一切 $f \in L^p(\mathbb{R}^d)$ 均有
>
> $$
> \|I_\alpha f\|_{L^q(\mathbb{R}^d)} \le C_{d, \alpha, p}\,\|f\|_{L^p(\mathbb{R}^d)}.
> $$
>
>   （端点 $p = 1,\, q = \frac{d}{d - \alpha}$ 处则成立弱型估计 $\|I_\alpha f\|_{L^{q,\infty}} \le C_{d,\alpha}\|f\|_{L^1}$。）

**证明.** 首先检验量纲标度：$(I_\alpha f_\lambda)(x) = \lambda^{-\alpha}(I_\alpha f)(\lambda x)$，故 $\|I_\alpha f_\lambda\|_q = \lambda^{-\alpha - d/q}\|I_\alpha f\|_q$ 与 $\|f_\lambda\|_p = \lambda^{-d/p}\|f\|_p$ 匹配唯一确定 $\frac{1}{p} - \frac{1}{q} = \frac{\alpha}{d}$。完整证明分两步：

  **第一步（核截断拆分导出全范围弱型 $(p, q)$ 界）**。对任意 $1 \le p < d/\alpha$（令 $\frac{1}{q} = \frac{1}{p} - \frac{\alpha}{d}$），不妨设 $f \ge 0$ 且 $\|f\|_p = 1$。给定阈值 $\lambda > 0$ 与待定截断半径 $R > 0$，将奇异核拆为近部与远部：$K(x) \coloneqq |x|^{\alpha - d} = K_1(x) + K_\infty(x)$，其中
  
$$
K_1(x) \coloneqq |x|^{\alpha - d}\,\mathbf{1}_{|x| \le R}, \qquad
    K_\infty(x) \coloneqq |x|^{\alpha - d}\,\mathbf{1}_{|x| > R}.
$$

  分别计算两核范数，利用单位球面 $S^{d-1}$ 的表面积 $|S^{d-1}| = d\omega_d$：
  
- 近核 $K_1 \in L^1(\mathbb{R}^d)$：$\|K_1\|_1 = d\omega_d \int_0^R r^{\alpha - 1}\,\mathrm{d} r = \frac{d\omega_d}{\alpha} R^\alpha \eqqcolon c_1 R^\alpha$。由 Young 卷积不等式（定理 6.3），$\|K_1 * f\|_p \le c_1 R^\alpha \|f\|_p = c_1 R^\alpha$。
- 远核 $K_\infty \in L^{p'}(\mathbb{R}^d)$：当 $p = 1$ 时 $\|K_\infty\|_\infty = R^{\alpha - d} = R^{-d/q}$；当 $1 < p < d/\alpha$ 时，因 $(d - \alpha)p' - d = \frac{d - \alpha p}{p - 1} > 0$，极坐标积分得
    
$$
\begin{aligned}
\|K_\infty\|_{p'}
      &= \left(\frac{d\omega_d}{(d-\alpha)p' - d}\right)^{1/p'}
         R^{\frac{d}{p'} - (d - \alpha)} \\
      &\eqqcolon c_2 R^{-d/q}.
\end{aligned}
$$

    由 Hölder 不等式，处处有 $|(K_\infty * f)(x)| \le \|K_\infty\|_{p'}\|f\|_p = c_2 R^{-d/q}$。

  现选定平衡半径 $R \coloneqq (2 c_2 / \lambda)^{q/d}$，使 $\|K_\infty * f\|_\infty \le \lambda/2$，从而 $\{I_\alpha f > \lambda\} \subseteq \{K_1 * f > \lambda/2\}$。由 Chebyshev 不等式，
  
$$
\bigl|\{I_\alpha f > \lambda\}\bigr|
    \le \left(\frac{2}{\lambda}\right)^p \|K_1 * f\|_p^p
    \le (2 c_1)^p \lambda^{-p} \left(\frac{2 c_2}{\lambda}\right)^{\frac{\alpha p q}{d}}.
$$

  由 $\frac{\alpha}{d} = \frac{1}{p} - \frac{1}{q}$ 算得总幂次 $p + \frac{\alpha p q}{d} = q$，故对一切 $1 \le p < d/\alpha$ 均成立弱型估计 $\|I_\alpha f\|_{L^{q,\infty}} \le A_p \|f\|_p$。

  **第二步（非对角 Marcinkiewicz 插值升级至强型 $(p, q)$）**。给定 $1 < p < d/\alpha$，选取两端点 $1 \le p_0 < p < p_1 < d/\alpha$ 及对应 $q_0 < q < q_1$（满足 $\frac{1}{p_i} - \frac{1}{q_i} = \frac{\alpha}{d}$，故 $r_i \coloneqq q_i/p_i > 1$）。对 $\|f\|_p = 1$ 与高度 $\lambda > 0$，沿标度阈值 $\lambda^{q/p}$ 拆分 $f = f_0^\lambda + f_1^\lambda$（$f_0^\lambda = f\mathbf{1}_{\{|f| > \lambda^{q/p}\}}$，$f_1^\lambda = f\mathbf{1}_{\{|f| \le \lambda^{q/p}\}}$）。代入层蛋糕公式与两弱型界得
  
$$
\begin{aligned}
\|I_\alpha f\|_q^q
    &\le q \int_0^{\infty} \lambda^{q - q_0 - 1} (2 A_{p_0})^{q_0} \|f_0^\lambda\|_{p_0}^{q_0}\,\mathrm{d}\lambda \\
    &\quad + q \int_0^{\infty} \lambda^{q - q_1 - 1} (2 A_{p_1})^{q_1} \|f_1^\lambda\|_{p_1}^{q_1}\,\mathrm{d}\lambda.
\end{aligned}
$$

  对第一项中的 $\int_0^\infty \lambda^{q - q_0 - 1} \bigl(\int_{\{|f|>\lambda^{q/p}\}} |f|^{p_0}\,\mathrm{d} x\bigr)^{r_0}\,\mathrm{d}\lambda$ 应用指数 $r_0 = q_0/p_0 > 1$ 的 Minkowski 积分不等式（定理 6.2(3)）：先取 $1/r_0$ 次方，交换积分后内层 $\lambda$-积分为 $\int_0^{|f|^{p/q}} \lambda^{q - q_0 - 1}\,\mathrm{d}\lambda = \frac{1}{q - q_0} |f|^{\frac{p}{q}(q - q_0)}$；开 $r_0$ 次方与 $|f|^{p_0}$ 相乘，指数恰为
  
$$
p_0 + \frac{p_0}{q_0}\cdot\frac{p}{q}(q - q_0)
    = p_0\Bigl(1 + p\Bigl(\frac{1}{q_0} - \frac{1}{q}\Bigr)\Bigr)
    = p_0\Bigl(1 + p\Bigl(\frac{1}{p_0} - \frac{1}{p}\Bigr)\Bigr) = p,
$$

  故第一项受控于 $C_0 \|f\|_p^{p q_0 / p_0} = C_0$。完全对称地，因 $q < q_1$，对第二项施用指数 $r_1 = q_1/p_1 > 1$ 的 Minkowski 积分不等式，内层 $\int_{|f|^{p/q}}^\infty \lambda^{q - q_1 - 1}\,\mathrm{d}\lambda$ 的指数亦精确化归为 $p$，从而第二项受控于 $C_1 \|f\|_p^{p q_1 / p_1} = C_1$。汇总开 $q$ 次方并由齐次性即证 $\|I_\alpha f\|_q \le C_{d,\alpha,p}\|f\|_p$。 $\blacksquare$

  
  
  
**表 6.2：复插值（Riesz–Thorin）与实插值（Marcinkiewicz）核心特性对照**

  
  
| **比较维度** | **Riesz–Thorin 复插值** | **Marcinkiewicz 实插值** |
| --- | --- | --- |
| 算子要求 | 必须**线性**（复值空间） | 允许**次线性**（如极大函数） |
| 端点条件 | 必须两端皆为**强型** | 仅需两端为**弱型**（甚至限制弱型） |
| 插值常数 | 尖锐无损：$M_0^{1-\theta} M_1^\theta$ | 乘常数 $C(p,p_0,p_1)$，逼近端点时发散 |
| 核心证明工具 | Hadamard 三线引理（复分析） | 水平截断 $f = f_0^\alpha + f_1^\alpha$ + 层蛋糕 |
| 典型应用 | Hausdorff–Young、Young 卷积 | Hardy–Littlewood 极大函数、Hilbert 变换 |

  

> [!WARNING] 插值定理的两大边界陷阱
> 1. **Marcinkiewicz 常数在端点处的必然发散**：常数 $C(p, p_0, p_1) \asymp (p - p_0)^{-1/p}$ 在 $p \to p_0^+$ 时发散至 $+\infty$——一般不能仅据弱型端点估计消去这一发散。例如第 10 章的 Hardy–Littlewood 极大算子满足弱 $(1,1)$ 与强 $(\infty, \infty)$，故对一切 $1 < p \le \infty$ 强有界，但其在 $p = 1$ 上根本不是强 $(1,1)$ 算子（任何非零 $f \in L^1(\mathbb{R}^d)$ 的极大函数在充分大的 $|x|$ 处均有下界 $Mf(x)\ge c_f|x|^{-d}$，其中 $c_f>0$）。
> 2. **Riesz–Thorin 实空间与复空间的细微差别**：对实线性算子，将其复线性化后常会引入 $\sqrt{2}$ 等实复常数；若涉及正算子（$f \ge 0 \Rightarrow Tf \ge 0$）或仅关心标度等价，复化后的常数仍完全可控，但在追求精确最佳常数（如 Babenko–Beckner 尖锐 Hausdorff–Young 常数）时需另行研究高斯极值函数。

## 6.4 数值实验：Young 临界指数扫描、$L^p$ 球几何与弱 $L^{1,\infty}$

——

#### Python / NumPy：标度临界扫描、$L^p$ 凸性破缺与弱 $L^{1,\infty}$ 实验

下方脚本验证本章的三个代表性现象：(1) 固定 $(p, q) = (1.5, 2.0)$，沿伸缩因子 $\lambda \in \{0.5, 1, 2, 4\}$ 扫描 Young 卷积比值 $\|f_\lambda * g_\lambda\|_r / (\|f_\lambda\|_p \|g_\lambda\|_q)$，对比临界指数 $r^* = 6.0$ 与偏离指数 $r = 4.0, 8.0$；(2) 计算 $\mathbb{R}^2$ 上单位向量中点范数 $\|(e_1+e_2)/2\|_p$，揭示 $p < 1$ 时单位球失凸；(3) 验证截断奇异函数 $f_\delta(x) = |x|^{-1}\mathbf{1}_{\{\delta \le |x| \le 1\}}$ 的弱 $L^{1,\infty}$ 拟范数趋近于 $2.0$，而强 $L^1$ 范数呈对数发散。

```python
import numpy as np

def demo_young_scaling_scan() -> None:
    x = np.linspace(-12.0, 12.0, 4801)
    dx = x[1] - x[0]

    def lp_norm(u: np.ndarray, p: float) -> float:
        return float((np.sum(np.abs(u) ** p) * dx) ** (1.0 / p))

    # p=1.5, q=2.0 -> 临界指标 r* = 1 / (1/1.5 + 1/2 - 1) = 6.0
    p, q = 1.5, 2.0
    for r in [4.0, 6.0, 8.0]:
        ratios = []
        for lam in [0.5, 1.0, 2.0, 4.0]:
            f = np.exp(-((lam * x) ** 2))
            g = np.exp(-np.abs(lam * x))
            conv = np.convolve(f, g, mode="same") * dx
            val = lp_norm(conv, r) / (lp_norm(f, p) * lp_norm(g, q))
            ratios.append(val)
        tag = " (CRITICAL)" if r == 6.0 else ""
        vals = ", ".join(f"{v:.4f}" for v in ratios)
        print(f"Young r={r:.1f}{tag}: ratios(lam=0.5..4) = {vals}")

def demo_lp_convexity_and_weak_l1() -> None:
    # R2 中单位基向量中点 (0.5, 0.5) 的 Lp 范数: p<1 时超过 1 (非凸)
    for p_val in [0.5, 1.0, 2.0, 4.0]:
        mid = (0.5 ** p_val + 0.5 ** p_val) ** (1.0 / p_val)
        print(f"p={p_val:.1f}: ||(e1+e2)/2||_p = {mid:.4f}")

    # f(x) = 1/|x| 在 [-1,1] 截断 |x|>=delta: L1 发散而弱 L1 恒受限于 2
    for delta in [1e-1, 1e-2, 1e-3, 1e-4]:
        t = np.linspace(delta, 1.0, 200000)
        l1 = 2.0 * float(np.trapezoid(1.0 / t, t))
        alphas = np.geomspace(1.0, 1.0 / delta, 400)
        width = np.minimum(1.0, 1.0 / alphas) - delta
        meas = np.maximum(0.0, 2.0 * width)
        w1 = float(np.max(alphas * meas))
        print(f"delta={delta:.0e}: L1={l1:.4f}, weak-L1={w1:.4f}")

if __name__ == "__main__":
    demo_young_scaling_scan()
    demo_lp_convexity_and_weak_l1()
```

  **现象解读**：在 Young 卷积扫描中，仅当 $r = r^* = 6.0$ 时，伸缩比值跨三个倍频程（$\lambda = 0.5, 1, 2, 4$）**保持恒定为 $0.8729 < 1$**（严格小于 $1$ 呼应了尖锐 Beckner 常数）；而当 $r = 4.0 < 6$ 时比值随 $\lambda$ 缩小单调增大，当 $r = 8.0 > 6$ 时则随 $\lambda$ 放大持续增大，令 $\lambda \to 0$ 或 $\infty$ 将超过任意有限常数界。其次，当 $p = 0.5 < 1$ 时 $\|(e_1+e_2)/2\|_{0.5} = 2.0 > 1$，单位球向内凹陷为星形非凸集。最后，截断核 $|x|^{-1}\mathbf{1}_{\{\delta\le|x|\le 1\}}$ 的弱 $L^{1,\infty}$ 拟范数平缓收敛于精确界 $2.0$，而强 $L^1$ 范数严格遵循 $2\ln(1/\delta)$ 线性增长（$4.6052 \to 9.2103 \to 13.8155 \to 18.4211$），直观呈现了 $L^1 \subsetneq L^{1,\infty}$ 的临界差异。

——

> [!NOTE] 多维视角贯通：不等式、几何与插值的下游枢纽
> - **对称与硬分析视角**：量纲标度分析可在具体证明之前确定临界指数；Young 卷积与 Minkowski 积分不等式则是磨光子逼近与热核平滑估计（第 16 章）的核心工具。
> - **泛函几何视角**：Riesz–Fischer 与 $(L^p)^* \cong L^{p'}$ 把函数积分转化为 Banach 空间对偶几何（直连第 11 章弱紧性与自反性）；$L^1$ 与 $L^\infty$ 端点处的非自反性等现象则推动了第 10 章 Hardy 空间 $H^1$ 与 $\mathrm{BMO}$ 替代对偶的发展。
> - **调和分析与 PDE 应用**：Riesz–Thorin 复插值直接给出第 9 章 Hausdorff–Young 不等式，并为第 17 章色散 PDE 的 Strichartz 估计提供衰减界；Marcinkiewicz 实插值则是第 10 章 Calderón–Zygmund 奇异积分从弱 $(1,1)$ 提升至全 $L^p$ 有界性的核心工具。

## 本章习题

1. **6.1** **[基础]**
    **（$L^p$ 范数的对数凸性与 $p \to \infty$ 极限）** 设 $0 < p_0 < p < p_1 \le \infty$ 且 $\frac{1}{p} = \frac{1-\theta}{p_0} + \frac{\theta}{p_1}$（$\theta \in (0, 1)$）。利用 Hölder 不等式证明 Lyapunov 插值不等式
    
$$
\|f\|_p \le \|f\|_{p_0}^{1-\theta}\,\|f\|_{p_1}^\theta.
$$

    进一步，若 $\mu(X) < \infty$ 且 $f \in L^\infty(X, \mu)$，证明 $\lim_{p \to \infty} \|f\|_p = \|f\|_\infty$。
2. **6.2** **[基础]**
    **（$0 < p < 1$ 时的拟三角不等式与完备度量）** 设 $0 < p < 1$。
    (a) 证明对一切 $a, b \ge 0$ 有 $(a + b)^p \le a^p + b^p$，进而验证 $d_p(f, g) \coloneqq \int_X |f - g|^p\,\mathrm{d}\mu$ 定义 $L^p(X, \mu)$ 上的完备度量；
    (b) 证明拟三角不等式 $\|f + g\|_p \le 2^{\frac{1}{p} - 1}(\|f\|_p + \|g\|_p)$，并在 $[0, 1]$ 上构造显式非零函数对 $(f, g)$ 使等号成立。
3. **6.3** **[进阶]**
    **（Schur 积分算子有界性检验）** 设 $(X, \mu)$ 与 $(Y, \nu)$ 为 $\sigma$-有限测度空间，可测核 $K : X \times Y \to \mathbb{C}$ 满足行/列一致 $L^1$ 界：
    
$$
\operatorname*{ess\,sup}_{x \in X} \int_Y |K(x, y)|\,\mathrm{d}\nu(y) \le A, \qquad \operatorname*{ess\,sup}_{y \in Y} \int_X |K(x, y)|\,\mathrm{d}\mu(x) \le B.
$$

    考察积分算子 $(Tf)(x) \coloneqq \int_Y K(x, y) f(y)\,\mathrm{d}\nu(y)$。分别用**直接 Hölder 拆核法**与**Riesz–Thorin 插值法**证明：对一切 $1 \le p \le \infty$，$T$ 是 $L^p(Y) \to L^p(X)$ 的有界线性算子，且
    
$$
\|T\|_{L^p(Y) \to L^p(X)} \le A^{1 - \frac{1}{p}} B^{\frac{1}{p}}.
$$
4. **6.4** **[进阶]**
    **（$L^\infty$ 的不可分性与 $L^1$ 的非自反性）**
    (a) 构造 $L^\infty([0, 1])$ 中的不可数子集 $\{f_t\}_{t \in (0, 1)}$ 使任意 $s \neq t$ 满足 $\|f_s - f_t\|_\infty = 1$，由此证明 $L^\infty([0, 1])$ 不可分；
    (b) 在闭子空间 $C([0, 1]) \subset L^\infty([0, 1])$ 上定义点赋值泛函 $\delta_0(g) = g(0)$（第 11 章 Hahn–Banach 定理可将其保范延拓为 $\Lambda \in (L^\infty([0, 1]))^*$）。证明不存在任何 $h \in L^1([0, 1])$ 使得 $\int_0^1 g(x) h(x)\,\mathrm{d} x = g(0)$ 对一切 $g \in C([0, 1])$ 成立，从而 $L^1([0, 1]) \subsetneq (L^\infty([0, 1]))^*$。
5. **6.5** **[挑战]**
    **（Hardy 平均算子的尖锐常数、不可达性、对偶与 Marcinkiewicz 插值对照）** 承接定理 6.4(1) 中定义的 Hardy 平均算子 $(Hf)(x) \coloneqq \frac{1}{x} \int_0^x f(t)\,\mathrm{d} t$（$1 < p < \infty$）。
    (a) 构造截断幂测试族 $f_\varepsilon(x) \coloneqq x^{-1/p + \varepsilon}\mathbf{1}_{(0, 1)}(x)$（$\varepsilon > 0$），令 $\varepsilon \to 0^+$ 严格证明定理 6.4(1) 中的常数 $\frac{p}{p-1}$ **尖锐不可改进**（即精确算子范数 $\|H\|_{L^p \to L^p} = \frac{p}{p-1}$），且对一切非零非负函数 $f \in L^p(0, \infty)$ 该等号**永不可达**；进一步利用 $L^p$ 对偶性（定理 6.9）导出伴随算子 $(H^* g)(x) \coloneqq \int_x^\infty \frac{g(t)}{t}\,\mathrm{d} t$ 的尖锐 Hardy 不等式 $\|H^* g\|_{L^q(0,\infty)} \le q\,\|g\|_{L^q(0,\infty)}$（$1 < q < \infty$）；
    (b) 证明 $H$ 在 $L^1(0, \infty)$ 上无界，却满足弱型 $(1, 1)$ 界 $\|Hf\|_{L^{1,\infty}} \le \|f\|_{L^1}$ 与强型 $(\infty, \infty)$ 界 $\|Hf\|_\infty \le \|f\|_\infty$；对比 Marcinkiewicz 插值定理 6.16 给出的常数 $2(\frac{p}{p-1})^{1/p}$ 与尖锐常数 $\frac{p}{p-1}$ 在 $p \to 1^+$ 与 $p \to \infty$ 时的渐近行为。
6. **6.6** **[编程]**
    编写 Python 脚本完成两项实验：(a) 在 $(0, 1]$ 上采用对数网格 $x = e^s$ 覆盖 $s \in [-200, 0]$，并计入区间 $[0, e^{-200}]$ 上的解析初值积分，对测试族 $f_\varepsilon(x) = x^{-1/p + \varepsilon}$ 取 $\varepsilon \in \{0.2, 0.05, 0.01\}$ 与 $p \in \{1.5, 2.0, 3.0\}$ 数值计算 $\|Hf_\varepsilon\|_{L^p(0,1)} / \|f_\varepsilon\|_{L^p(0,1)}$，验证当 $\varepsilon \to 0^+$ 时比值逼近习题 6.5 的尖锐 Hardy 常数 $p/(p-1)$；(b) 对 $N = 16$ 维归一化离散 Fourier 变换矩阵 $(F_N)_{jk} = N^{-1/2} e^{-2\pi i jk / N}$，数值验证 Riesz–Thorin 插值界 $\|F_N\|_{\ell^p \to \ell^{p'}} \le N^{\frac{1}{2} - \frac{1}{p}}$（$p \in \{1, 1.25, 1.5, 1.75, 2\}$）及标准基向量 $e_0$ 精确取等。
