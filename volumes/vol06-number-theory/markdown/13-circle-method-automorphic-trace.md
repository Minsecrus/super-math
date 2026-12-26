# 第 13 章 Hardy–Littlewood 圆法、自守形式谱论与 Selberg/Arthur 迹公式入门

> [!TIP] 以 Fourier 主次弧分解与双曲谱几何贯通加性与谱解析数论
> 本章收束解析数论深水区编，在两条主线上建立调和分析与算术对象的深层对应：
>
> 1. **加性数论的圆法框架**：借圆周正交性将丢番图表示数写成单位圆积分，按有理逼近把积分域划分为主弧与次弧；主弧汇集 $p$-进局部解密度（奇异级数）与实数解体积密度（奇异积分），次弧由 Weyl 微分、Hua 均值界与 Vaughan 双线性分解压制，由此完整证明 Waring 问题渐近公式与 Vinogradov 三素数定理。
> 2. **自守形式谱论与迹公式**：将第 3 章古典全纯模形式推广到双曲平面 $\mathbb{H}$ 上自守 Laplacian 的非全纯 Maass 尖点波与 Eisenstein 连续谱，建立 Roelcke–Selberg 谱分解、Kloosterman 和的 Weil 界、Kuznetsov 相对迹公式与 Selberg 迹公式，并由此导出双曲 Weyl 律、Huber 素测地线定理以及连接 Langlands 函子性的 Arthur–Selberg 迹公式鸟瞰。

## 13.1 Hardy–Littlewood 圆法：主弧、次弧与奇异级数

记标准加性特征 $e(x) \coloneqq e^{2\pi i x}$（$x \in {\mathbb{R}}$）。圆法立足于最基本的圆周正交关系

$$
\int_0^1 e(m\alpha)\,\mathrm{d}\alpha = \begin{cases} 1, & m = 0, \\ 0, & m \in {\mathbb{Z}}\setminus\{0\}. \end{cases} \tag{13.1}
$$

给定权重序列 $\{w(n)\}_{n=1}^M$，构造指数和 $S(\alpha) \coloneqq \sum_{n=1}^M w(n) e(\alpha n)$，则加权 $s$ 项表示数立即可化为圆周积分：

$$
r_s(N) \coloneqq \sum_{\substack{n_1 + \cdots + n_s = N \\ 1 \le n_i \le M}} \prod_{i=1}^s w(n_i)
  = \int_0^1 S(\alpha)^s e(-N\alpha)\,\mathrm{d}\alpha. \tag{13.2}
$$

两类典型模型贯穿本节：(1) **Waring 问题**：取 $k \ge 2$、$P \coloneqq \lfloor N^{1/k}\rfloor$ 与 $S_k(\alpha) \coloneqq \sum_{n=1}^P e(\alpha n^k)$，则 $R_{s,k}(N) \coloneqq \#\{(n_1,\dots,n_s)\in{\mathbb{Z}}_{>0}^s : \sum_{i=1}^s n_i^k = N\} = \int_0^1 S_k(\alpha)^s e(-N\alpha)\,\mathrm{d}\alpha$；(2) **三素数问题**：取 von Mangoldt 权 $S(\alpha) \coloneqq \sum_{n=1}^N \Lambda(n) e(\alpha n)$，则 $r_3(N) = \sum_{n_1+n_2+n_3=N}\Lambda(n_1)\Lambda(n_2)\Lambda(n_3) = \int_0^1 S(\alpha)^3 e(-N\alpha)\,\mathrm{d}\alpha$。

由于指数和 $S(\alpha)$ 在小分母有理点 $a/q$ 附近发生相位相长干涉并出现高尖峰，而在远离小分母有理点处发生高频相消，自然引入基于 Dirichlet 逼近（见第 9 章）与 Farey 剖分的圆周划分。

> [!NOTE] 定义 13.1（主弧与次弧分解）
> 给定主弧阈值参数 $Q \ge 1$ 与弧宽参数 $\Delta_Q > 0$（要求 $2 Q^2 \Delta_Q < 1$ 以保证各弧两两不相交），对每对互素整数 $1 \le a \le q \le Q$（$\gcd(a,q)=1$），定义单个**主弧**（major arc）为
>
> $$
> \mathfrak{M}(q, a) \coloneqq \Bigl\{\alpha \in {\mathbb{R}}/{\mathbb{Z}} : \Bigl|\alpha - \frac{a}{q}\Bigr| \le \Delta_Q\Bigr\}
> $$
>
> （或依分母调节弧宽为 $|\alpha - a/q| \le \Delta_Q/q$）。记全部主弧之并为 $\mathfrak{M} \coloneqq \bigcup_{1\le q\le Q}\bigcup_{\substack{1\le a\le q\\(a,q)=1}} \mathfrak{M}(q,a)$，其在单位圆 $\mathbb{T} = {\mathbb{R}}/{\mathbb{Z}}$（常取代表区间 $[Q^{-1}, 1+Q^{-1}]$）中的补集称为**次弧**（minor arcs）：
>
> $$
> \mathfrak{m} \coloneqq \mathbb{T} \setminus \mathfrak{M}.
> $$
>
> 对每个 $\alpha \in \mathfrak{m}$，由 Dirichlet 逼近定理存在互素整数 $a, q$ 满足 $1 \le q \le \Delta_Q^{-1}$ 且 $|\alpha - a/q| \le \frac{1}{q\Delta_Q^{-1}} \le \frac{1}{q^2}$，而因 $\alpha \notin \mathfrak{M}$ 必迫使分母落入中段区间 $Q < q \le \Delta_Q^{-1}$。

为在次弧上压制高次多项式指数和 $S_k(\alpha)$，需要两项基础解析工具：逐次差分降次的 Weyl 微分引理与控制 $L^{2^j}$ 均值的 Hua 引理。

> [!IMPORTANT] 引理 13.2（Weyl 微分引理与 Hua 引理）
> 设 $k \ge 2$，$f(x) = \alpha x^k + c_{k-1} x^{k-1} + \cdots + c_1 x \in {\mathbb{R}}[x]$，记 $T(f; P) \coloneqq \sum_{n=1}^P e(f(n))$，并记 $\|x\| \coloneqq \min_{m\in{\mathbb{Z}}}|x - m|$ 为 $x$ 到最近整数的距离。
>
> 1. **（Weyl 微分不等式）** 对任意正整数 $P \ge 1$，有
>
> $$
> \begin{aligned}
>       |T(f; P)|^{2^{k-1}} \le{}& (2P)^{2^{k-1}-1} + (2P)^{2^{k-1}-k} \\
>       &\times \sum_{1 \le |h_1|, \dots, |h_{k-1}| < P} \min\!\left(P,\, \frac{1}{2\|k!\,h_1\cdots h_{k-1}\alpha\|}\right).
>     \end{aligned} \tag{13.3}
> $$
>
>   特别地，若存在互素整数 $a, q$ 使 $|\alpha - a/q| \le q^{-2}$，则对任意 $\varepsilon > 0$ 有 **Weyl 界**
>
> $$
> |T(f; P)| \ll_{k,\varepsilon} P^{1+\varepsilon}\bigl(q^{-1} + P^{-1} + q P^{-k}\bigr)^{2^{1-k}}. \tag{13.4}
> $$
> 2. **（Hua 引理）** 对 $S_k(\alpha) = \sum_{n=1}^P e(\alpha n^k)$、任意整数 $1 \le j \le k$ 与 $\varepsilon > 0$，成立均值估计
>
> $$
> \int_0^1 |S_k(\alpha)|^{2^j}\,\mathrm{d}\alpha \ll_{k,\varepsilon} P^{2^j - j + \varepsilon}. \tag{13.5}
> $$

**证明.** (1) 定义前向差分算子 $\Delta_h g(x) \coloneqq g(x+h) - g(x)$，它使多项式次数严格降 $1$，且 $k-1$ 次差分后得到线性多项式

$$
\Delta_{h_{k-1}}\cdots\Delta_{h_1} f(x) = k!\, h_1\cdots h_{k-1}\alpha\, x + \text{常数}.
$$

对任意实函数 $g$ 及长度不超过 $P$ 的整数区间 $I$，将 $|T|^2$ 展开并令 $h = n_2 - n_1$：

$$
\Bigl|\sum_{n \in I} e(g(n))\Bigr|^2
  = |I| + \sum_{1 \le |h| < P} \sum_{n \in I \cap (I-h)} e(\Delta_h g(n)).
$$

对 $j = 1, 2, \dots, k-1$ 归纳证明

$$
|T(f; P)|^{2^j} \le (2P)^{2^j-1} + (2P)^{2^j-j-1}
  \sum_{1\le |h_1|,\dots,|h_j|<P} \sum_{n \in I(\mathbf{h})} e(\Delta_{\mathbf{h}} f(n)), \tag{13.6}
$$

其中 $I(\mathbf{h}) \subseteq [1, P]$ 为依赖于 $\mathbf{h}=(h_1,\dots,h_j)$ 的整数区间。$j=1$ 时由上式直接成立。由 $j$ 推至 $j+1$ 时，记非零元组总数 $M_j \coloneqq (2P-2)^j$ 并置首项权 $w_0 \coloneqq (2P)^j - M_j \ge 2(2P)^{j-1}$。对 (13.6) 两边平方并对首项（配权 $w_0$）与 $M_j$ 个非零求和项（各配权 $1$，总权恰为 $(2P)^j$）联合应用 Cauchy–Schwarz 不等式，得

$$
\begin{aligned}
|T(f; P)|^{2^{j+1}}
  &\le (2P)^j\biggl(\frac{(2P)^{2^{j+1}-2}}{w_0} + (2P)^{2^{j+1}-2j-2} \\
  &\qquad\times \sum_{1\le |h_1|,\dots,|h_j|<P} \Bigl|\sum_{n \in I(\mathbf{h})} e(\Delta_{\mathbf{h}} f(n))\Bigr|^2\biggr) \\
  &\le \frac{1}{2}(2P)^{2^{j+1}-1} + (2P)^{2^{j+1}-j-2} \\
  &\qquad\times \sum_{1\le |h_1|,\dots,|h_j|<P} \Bigl|\sum_{n \in I(\mathbf{h})} e(\Delta_{\mathbf{h}} f(n))\Bigr|^2.
\end{aligned}
$$

对内层模平方再作一次平移差分 $h_{j+1}$，$h_{j+1}=0$ 的贡献不超过 $(2P)^{2^{j+1}-j-2}\cdot (2P)^j\cdot P = \frac{1}{2}(2P)^{2^{j+1}-1}$，与首项合并恰好给出 $(2P)^{2^{j+1}-1}$，即得 $j+1$ 阶不等式 (13.6)。取 $j = k-1$ 后，内层恰为公比 $e(k!\,h_1\cdots h_{k-1}\alpha)$ 的等比数列求和，应用标准界 $|\sum_{n\in I} e(\theta n)| \le \min(|I|, \frac{1}{2\|\theta\|})$ 立得 (13.3)。

进而设 $|\alpha - a/q| \le q^{-2}$。令 $m = k!\,|h_1\cdots h_{k-1}| \le k!\, P^{k-1}$，利用除数界 $\tau(m) \ll_\varepsilon m^\varepsilon$（每个 $m$ 至多有 $O_\varepsilon(P^\varepsilon)$ 组 $(h_1,\dots,h_{k-1})$ 分解）将 (13.3) 化为

$$
|T(f;P)|^{2^{k-1}} \ll P^{2^{k-1}-1} + P^{2^{k-1}-k+\varepsilon} \sum_{m=1}^{k!\,P^{k-1}} \min\!\left(P,\, \frac{1}{2\|m\alpha\|}\right).
$$

将 $m$ 按每段长度 $q$ 分块，每块内 $m\alpha$ 模 $1$ 落在间距 $\ge \frac{1}{2q}$ 的离散点列附近，故每块对上述求和贡献不超过 $O(P + q\ln(2q))$，总块数为 $O(1 + P^{k-1}/q)$，由此即推出 (13.4)（二次情形的细化推导见习题 13.2）。

(2) 对 $j = 1, \dots, k$ 归纳。当 $j = 1$ 时，由 Parseval 恒等式有 $\int_0^1 |S_k(\alpha)|^2\,\mathrm{d}\alpha = P$，成立。假设对 $j$（$1 \le j \le k-1$）成立，考察

$$
\int_0^1 |S_k(\alpha)|^{2^{j+1}}\,\mathrm{d}\alpha = \int_0^1 |S_k(\alpha)|^{2^j} \cdot |S_k(\alpha)|^{2^j}\,\mathrm{d}\alpha.
$$

对其中一个因子 $|S_k(\alpha)|^{2^j}$ 代入 (13.6)，并乘以 $|S_k(\alpha)|^{2^j}$ 后在 $[0,1]$ 上积分：首项直接由归纳假设给出 $O(P^{2^j-1}\cdot P^{2^j-j+\varepsilon}) = O(P^{2^{j+1}-(j+1)+\varepsilon})$；次项积分通过正交性 (13.1) 化为丢番图方程

$$
\Delta_{h_j}\cdots\Delta_{h_1}(n^k) = x_1^k + \cdots + x_{2^{j-1}}^k - y_1^k - \cdots - y_{2^{j-1}}^k
$$

的解数计数。因左侧必含因子 $h_1\cdots h_j$ 且在 $I(\mathbf h)$ 上非零（所有步长非零，差分各顶点为正，而 $x^k$ 的 $j$ 阶导数在正轴上严格为正）。右侧由 $x_i, y_i$ 唯一确定，除数界 $\tau(m) \ll_\varepsilon m^\varepsilon$ 表明每组非零右侧值仅对应 $O_\varepsilon(P^\varepsilon)$ 组 $(h_1,\dots,h_j, n)$（给定 $h_1,\dots,h_j$ 时 $n$ 作为 $k-j$ 次多项式根至多有 $k$ 个），从而次项贡献为 $O(P^{2^j-j-1}\cdot P^{2^j + \varepsilon}) = O(P^{2^{j+1}-(j+1)+\varepsilon})$。归纳完成（$k=2$ 的初等直接证明见习题 13.5）。 $\blacksquare$

主弧上的核心机制是将完整指数和分离出局部算术因子（Gauss/Ramanujan 和）与连续振荡积分（奇异积分），从而显现解析数论版本的“局部–整体原理”。

> [!IMPORTANT] 命题 13.3（奇异级数与奇异积分的局部–整体分解）
> 1. **（Waring 模型）** 设 $k \ge 2$，$S(q, a) \coloneqq \sum_{r=1}^q e(ar^k/q)$ 为完全 $k$ 次 Gauss 和，定义
>
> $$
> \begin{align*}
> A_{s,k}(q; N) &\coloneqq q^{-s}\sum_{\substack{a=1 \\ (a,q)=1}}^q S(q,a)^s e\!\left(-\frac{aN}{q}\right), \nonumber\\
>     \mathfrak{S}_{s,k}(N) &\coloneqq \sum_{q=1}^\infty A_{s,k}(q; N), \tag{13.7} \\
>     \mathfrak{I}_{s,k} &\coloneqq \int_{-\infty}^\infty \Bigl(\int_0^1 e(\beta t^k)\,\mathrm{d} t\Bigr)^s e(-\beta)\,\mathrm{d}\beta. \tag{13.8}
> \end{align*}
> $$
>
>   则当 $s \ge \max(5, 2k+1)$ 时，奇异级数 $\mathfrak{S}_{s,k}(N)$ 绝对收敛并分解为全部素数 $p$ 处局部 $p$-进解密度的 Euler 乘积：
>
> $$
> \mathfrak{S}_{s,k}(N) = \prod_p \chi_p(N), \qquad
>     \chi_p(N) \coloneqq \lim_{\ell \to \infty} \frac{\#\bigl\{\mathbf{x} \in ({\mathbb{Z}}/p^\ell{\mathbb{Z}})^s : \sum_{i=1}^s x_i^k \equiv N \pmod{p^\ell}\bigr\}}{p^{\ell(s-1)}}.
> $$
>
>   同时，实数位局部密度（奇异积分）精确等于
>
> $$
> \mathfrak{I}_{s,k} = \frac{\Gamma(1 + 1/k)^s}{\Gamma(s/k)}.
> $$
> 2. **（三素数模型）** 记 **Ramanujan 和** $c_q(m) \coloneqq \sum_{\substack{a=1\\(a,q)=1}}^q e(am/q) = \frac{\mu(q/(q,m))\varphi(q)}{\varphi(q/(q,m))}$，则三素数奇异级数与奇异积分分别为
>
> $$
> \mathfrak{S}_3(N) \coloneqq \sum_{q=1}^\infty \frac{\mu(q)}{\varphi(q)^3} c_q(N)
>     = \prod_{p \mid N}\!\left(1 - \frac{1}{(p-1)^2}\right)
>       \prod_{p \nmid N}\!\left(1 + \frac{1}{(p-1)^3}\right), \tag{13.9}
> $$
>
>   以及 $\mathfrak{I}_3 \coloneqq \int_{-\infty}^\infty \bigl(\int_0^1 e(\beta t)\,\mathrm{d} t\bigr)^3 e(-\beta)\,\mathrm{d}\beta = \frac{1}{2}$。

**证明.** (1) 若 $\gcd(q_1, q_2) = 1$，则由中国剩余定理，令 $r \equiv q_2 r_1 + q_1 r_2 \pmod{q_1 q_2}$ 与 $a \equiv a_1 q_2 + a_2 q_1 \pmod{q_1 q_2}$，有 $S(q_1 q_2, a) = S(q_1, a_1 q_2^k) S(q_2, a_2 q_1^k)$ 及 $e(-aN/(q_1 q_2)) = e(-a_1 N/q_1)e(-a_2 N/q_2)$；对内层变量作模 $q_1, q_2$ 伸缩 $r_1' \equiv q_2 r_1$、$r_2' \equiv q_1 r_2$ 立得 $S(q_1, a_1 q_2^k) = S(q_1, a_1)$ 与 $S(q_2, a_2 q_1^k) = S(q_2, a_2)$，从而证得 $q \mapsto A_{s,k}(q; N)$ 为乘性函数。由 Hua 对完全指数和的界 $|S(q, a)| \ll_{k,\varepsilon} q^{1 - 1/k + \varepsilon}$（对素数 $p$ 更由 Weil 界有 $|S(p,a)| \le (k-1)\sqrt{p}$），当 $s \ge 2k+1$ 时 $|A_{s,k}(q;N)| \ll q^{1 - s/k + \varepsilon}$ 保证级数绝对收敛，故 $\mathfrak{S}_{s,k}(N) = \prod_p \sum_{h=0}^\infty A_{s,k}(p^h; N)$。而有限和 $\sum_{h=0}^\ell A_{s,k}(p^h; N)$ 恰通过有限群 ${\mathbb{Z}}/p^\ell{\mathbb{Z}}$ 上的特征正交性还原为

$$
p^{-\ell s}\sum_{b=1}^{p^\ell}\sum_{\mathbf{x}\in({\mathbb{Z}}/p^\ell{\mathbb{Z}})^s} e\!\left(\frac{b(\sum x_i^k - N)}{p^\ell}\right)
  = \frac{\#\{\mathbf{x}\in({\mathbb{Z}}/p^\ell{\mathbb{Z}})^s : \sum x_i^k \equiv N \pmod{p^\ell}\}}{p^{\ell(s-1)}},
$$

令 $\ell \to \infty$ 即得局部 $p$-进解密度 $\chi_p(N)$。至于奇异积分，作换元 $u = t^k$ 使 $\int_0^1 e(\beta t^k)\,\mathrm{d} t = \int_0^1 \frac{1}{k} u^{1/k-1} e(\beta u)\,\mathrm{d} u$，视为函数 $f(u) \coloneqq \frac{1}{k} u^{1/k-1}\mathbf{1}_{[0,1]}(u)$ 的逆 Fourier 变换；由 Fourier 反演定理，$\mathfrak{I}_{s,k}$ 恰为 $s$ 重卷积 $(f * \cdots * f)(1)$，利用标准 Dirichlet 单纯形积分即得 $\frac{1}{k^s}\frac{\Gamma(1/k)^s}{\Gamma(s/k)} = \frac{\Gamma(1+1/k)^s}{\Gamma(s/k)}$。

(2) 乘法性与各素数因子的直接计算见习题 13.1；$\mathfrak{I}_3$ 对应 $k=1, s=3$，即 $\frac{\Gamma(2)^3}{\Gamma(3)} = \frac{1}{2}$。 $\blacksquare$

#### 例 13.4（奇异级数的局部阻塞与定量估值）

(1) 在三素数奇异级数 (13.9) 中，当 $N$ 为偶数时素数 $p=2$ 处的因子为 $1 - \frac{1}{(2-1)^2} = 0$，立即给出 $\mathfrak{S}_3(N) = 0$（三个奇素数之和不可能为偶数，反映 $2$-进局部阻塞）；而对一切奇数 $N$，$p=2$ 处因子为 $1 + \frac{1}{1^3} = 2$，其余奇素数因子均正，特别地对 $N=15=3\cdot 5$ 有 $\mathfrak{S}_3(15) = 2\cdot\frac{3}{4}\cdot\frac{15}{16}\prod_{p\ge 7}(1+(p-1)^{-3}) \approx 1.416$，对素数 $N=17$ 则有 $\mathfrak{S}_3(17) \approx 2.291$。
(2) 在 $k=2$ 的平方和问题中，对 $s=3$（三平方和），$N \equiv 7 \pmod 8$ 时模 $8$ 无解导致 $\chi_2(N) = 0$；而当 $s = 4$（Lagrange 四平方和定理）时，对所有 $N \ge 1$ 皆有 $\chi_p(N) > 0$，且结合 $\mathfrak{I}_{4,2} = \frac{\Gamma(3/2)^4}{\Gamma(2)} = \frac{\pi^2}{16}$（计入正负号 $2^4=16$ 给出主系数 $\pi^2$）恰与 Jacobi 四平方和公式 $r_4(N) = 8\sum_{d\mid N,\, 4\nmid d} d$ 的平均量级吻合。

至此我们即可完整建立圆法的两座里程碑定理。

> [!IMPORTANT] 定理 13.5（Waring 问题的 Hardy–Littlewood 渐近公式）
> 设 $k \ge 2$，且变量个数满足 $s \ge 2^k + 1$。则存在仅依赖 $s, k$ 的常数 $\delta > 0$，使得对任意正整数 $N$ 成立
>
> $$
> R_{s,k}(N) = \frac{\Gamma(1 + 1/k)^s}{\Gamma(s/k)}\,\mathfrak{S}_{s,k}(N)\, N^{s/k - 1} + O_{s,k}\bigl(N^{s/k - 1 - \delta}\bigr). \tag{13.10}
> $$
>
> 进一步，当 $s \ge 2^k + 1$ 时（事实上 $s \ge 4k$ 即可）存在常数 $c_{s,k} > 0$ 使 $\mathfrak{S}_{s,k}(N) \ge c_{s,k}$ 对一切 $N \ge 1$ 成立，故充分大的正整数均可表为 $s$ 个正整数的 $k$ 次幂之和。

**证明.** 记 $P \coloneqq \lfloor N^{1/k}\rfloor$，选定小参数 $\nu \in (0, \frac{1}{5})$，置主弧阈值 $Q \coloneqq P^\nu$ 与弧宽 $\Delta_Q \coloneqq P^{\nu - k}$（当 $P$ 充分大时 $2Q^2\Delta_Q = 2P^{3\nu - k} < 1$，主弧两两不相交）。按定义 13.1 将 (13.2) 拆为 $\int_{\mathfrak{M}} + \int_{\mathfrak{m}}$。

*步骤 1（次弧估计）*：对任意 $\alpha \in \mathfrak{m}$，由 Dirichlet 逼近存在互素 $a, q$ 满足 $1 \le q \le P^{k-\nu}$ 与 $|\alpha - a/q| \le q^{-1} P^{\nu-k} \le q^{-2}$，且 $\alpha \notin \mathfrak{M}$ 迫使 $q > P^\nu$。代入 Weyl 界 (13.4) 立得一致上界

$$
\sup_{\alpha \in \mathfrak{m}} |S_k(\alpha)| \ll_{k,\varepsilon} P^{1 + \varepsilon - \nu 2^{1-k}}.
$$

结合 $s \ge 2^k + 1$ 与 Hua 引理 (13.5)（取 $j = k$），提取 $s - 2^k \ge 1$ 个因子取上确界：

$$
\begin{aligned}
\Bigl|\int_{\mathfrak{m}} S_k(\alpha)^s e(-N\alpha)\,\mathrm{d}\alpha\Bigr|
  &\le \Bigl(\sup_{\alpha\in\mathfrak{m}} |S_k(\alpha)|\Bigr)^{s - 2^k} \int_0^1 |S_k(\alpha)|^{2^k}\,\mathrm{d}\alpha \\
  &\ll P^{(s-2^k)(1 - \nu 2^{1-k} + \varepsilon)} \cdot P^{2^k - k + \varepsilon}
  \ll P^{s - k - \delta_1},
\end{aligned}
$$

只要取 $\varepsilon$ 充分小即可保证 $\delta_1 > 0$，即次弧贡献为 $O(N^{s/k - 1 - \delta_1/k})$。

*步骤 2（主弧渐近）*：设 $\alpha = a/q + \beta \in \mathfrak{M}(q, a)$（$q \le P^\nu$, $|\beta| \le P^{\nu - k}$）。将 $n = mq + r$ 按模 $q$ 剩余类分组并作 Abel 分部求和，将离散求和替换为连续振荡积分 $v(\beta) \coloneqq \int_0^{N^{1/k}} e(\beta x^k)\,\mathrm{d} x$（用 $N^{1/k}$ 替换 $P$ 所增误差不超过 $1$）：

$$
S_k\!\left(\frac{a}{q} + \beta\right)
  = \frac{S(q,a)}{q} v(\beta) + O\bigl(q(1 + P^k|\beta|)\bigr)
  = \frac{S(q,a)}{q} v(\beta) + O(P^{2\nu}).
$$

由于主弧总测度 $\operatorname{meas}(\mathfrak{M}) \ll Q^2 \Delta_Q = P^{3\nu - k}$，在 $\mathfrak{M}(q, a)$ 上将 $S_k(\alpha)^s$ 替换为 $(q^{-1}S(q,a)v(\beta))^s$ 引入的总误差不超过 $O(P^{s-1+2\nu} \cdot P^{3\nu-k}) = O(P^{s-k-(1-5\nu)})$，因 $\nu < 1/5$ 严格低于主项。

*步骤 3（尾项补全）*：在剩余主项中对 $\beta$ 做换元 $\gamma = N\beta$，注意到 $|v(\beta)| \ll \min(P, |\beta|^{-1/k})$，将有限积分 $|\beta| \le P^{\nu-k}$ 延拓至 $(-\infty, \infty)$ 的截断误差为 $O(P^{s-k-\nu(s/k-1)})$，而延拓后的积分恰等于 $N^{s/k - 1}\mathfrak{I}_{s,k}$；再将 $q \le P^\nu$ 延拓至全体 $q \ge 1$，结合命题 13.3 中 $A_{s,k}(q; N)$ 的幂次衰减，截断误差同为 $O(P^{s-k-\delta_2})$。合并即证 (13.10)。

*步骤 4（局部密度的一致下界）*：设 $a=v_p(k)$。若 $a=0$，先指定一个坐标为 $1$，其余坐标模 $p$ 的 $k$ 次幂可取 $1+(p-1)/\gcd(k,p-1)$ 个值。由 Cauchy–Davenport 定理，其和遍历 ${\mathbb{F}}_p$，再由 Hensel 引理提升指定坐标。若 $a>0$，取 $b=a+1$（$p$ 奇）或 $b=a+2$（$p=2$）。由主单位群结构，$1+p^b{\mathbb{Z}}_p$ 中每个数都是单位的 $k$ 次幂。奇素数时 $p^b\le k^2\le2^k+1$，$p=2$ 且 $k\ge4$ 时 $2^b\le4k\le 2^k+1$。于是模 $p^b$ 可用 $1$ 至 $p^b$ 个 $1$ 加若干 $0$ 表出 $N$；例外的 $(p,k)=(2,2)$ 也可用一至四个 $1$ 和至多一个 $2^2$ 表出模 $8$ 的任意剩余类。

取 $a=0$ 时 $b=1$。在以上各情形中，保留一个取值为 $1$ 的坐标待定，其余 $s-1$ 个坐标可在各自模 $p^b$ 的剩余类内自由提升，最后总能解出待定坐标。因此 $\chi_p(N)\ge p^{-b(s-1)}$。由命题 13.3 的一致绝对收敛估计，大素数对应的乘积尾项一致趋于 $1$。结合有限个小素数的下界，即得 $\mathfrak S_{s,k}(N)\ge c_{s,k}>0$。 $\blacksquare$

当权重从多项式序列换成素数序列 $\Lambda(n)$ 时，Weyl 微分不再直接适用，但 Vaughan 组合恒等式（与第 12 章筛法中的 I 型与 II 型双线性指数和框架一脉相承）为素数指数和提供了次弧上的对数幂次节余。

> [!IMPORTANT] 定理 13.6（Vinogradov 三素数定理）
> 记 $r_3(N) \coloneqq \sum_{n_1+n_2+n_3=N}\Lambda(n_1)\Lambda(n_2)\Lambda(n_3)$。对任意固定实数 $A > 0$，成立渐近公式
>
> $$
> r_3(N) = \frac{1}{2}\,\mathfrak{S}_3(N)\, N^2 + O_A\!\left(\frac{N^2}{(\ln N)^A}\right). \tag{13.11}
> $$
>
> 特别地，由于对一切奇数 $N$ 均有 $\mathfrak{S}_3(N) \ge 2\prod_{p\ge 3}(1-(p-1)^{-2}) > 1.32$，而素数幂项贡献仅为 $O(N^{3/2}\ln^2 N)$，故每个充分大的奇数都可表为三个奇素数之和。

**证明.** 给定 $A > 0$，选取参数 $B \coloneqq 2A + 10$，定义主弧参数 $Q \coloneqq (\ln N)^B$ 与弧宽 $\Delta_Q \coloneqq Q/N$。同样将 $r_3(N) = \int_0^1 S(\alpha)^3 e(-N\alpha)\,\mathrm{d}\alpha$ 分为主弧 $\mathfrak{M}$ 与次弧 $\mathfrak{m}$。

*步骤 1（主弧与 Siegel–Walfisz 定理）*：对 $\alpha = a/q + \beta \in \mathfrak{M}(q,a)$（$q \le (\ln N)^B$, $|\beta| \le Q/N$），记 $v(\beta) \coloneqq \sum_{n=1}^N e(\beta n)$。将 $S(a/q + \beta)$ 按模 $q$ 剩余类拆分，与 $q$ 不互素的项仅贡献 $O((\ln N)^2)$；对 $\gcd(r,q)=1$ 的剩余类，由第 11 章 **Siegel–Walfisz 定理**，存在绝对常数 $c > 0$ 使对一切 $x \le N$ 与 $q \le (\ln N)^B$ 一致有

$$
\psi(x; q, r) = \frac{x}{\varphi(q)} + O_B\bigl(N \exp(-c\sqrt{\ln N})\bigr).
$$

经分部求和，对所有 $\alpha \in \mathfrak{M}(q, a)$ 一致得到

$$
S\!\left(\frac{a}{q} + \beta\right) = \frac{c_q(a)}{\varphi(q)}\, v(\beta) + O_B\bigl(N\exp(-c'\sqrt{\ln N})\bigr),
$$

其中因 $\gcd(a,q)=1$ 有 $c_q(a) = \mu(q)$。取立方后在 $|\beta| \le Q/N$ 上积分，利用 $|v(\beta)| \le \min(N, (2\|\beta\|)^{-1})$ 将积分区间延拓至 $[-1/2, 1/2]$，其误差为 $O(N^2 Q^{-2})$；而 $\int_{-1/2}^{1/2} v(\beta)^3 e(-N\beta)\,\mathrm{d}\beta = \binom{N-1}{2} = \frac{1}{2}N^2 + O(N)$。对 $q \le Q$ 求和 $\frac{\mu(q)^3}{\varphi(q)^3}\sum_{(a,q)=1} e(-aN/q) = \frac{\mu(q)}{\varphi(q)^3} c_q(N)$ 并延拓至 $q \ge 1$（尾项误差 $O(Q^{-1+\varepsilon})$），即得主弧贡献为 $\frac{1}{2}\mathfrak{S}_3(N) N^2 + O_A(N^2(\ln N)^{-A})$。

*步骤 2（次弧：Vaughan 恒等式与双线性指数和）*：由 Parseval 恒等式，二阶矩

$$
\int_0^1 |S(\alpha)|^2\,\mathrm{d}\alpha = \sum_{n=1}^N \Lambda(n)^2 \le (\ln N)\psi(N) \ll N \ln N.
$$

因此次弧积分满足

$$
\Bigl|\int_{\mathfrak{m}} S(\alpha)^3 e(-N\alpha)\,\mathrm{d}\alpha\Bigr|
  \le \Bigl(\sup_{\alpha\in\mathfrak{m}}|S(\alpha)|\Bigr) \int_0^1 |S(\alpha)|^2\,\mathrm{d}\alpha
  \ll N\ln N \cdot \sup_{\alpha\in\mathfrak{m}} |S(\alpha)|. \tag{13.12}
$$

为了证明对任意满足 $|\alpha - a/q| \le q^{-2}$（$\gcd(a,q)=1$）的实数均成立 **Vinogradov 次弧界**

$$
|S(\alpha)| \ll \bigl(N q^{-1/2} + N^{4/5} + N^{1/2} q^{1/2}\bigr)(\ln N)^4, \tag{13.13}
$$

取截断参数 $U = V \coloneqq N^{2/5}$ 并应用 **Vaughan 恒等式**：将 $-\frac{\zeta'}{\zeta}(s) = F(s) - \zeta(s)F(s)G(s) - \zeta'(s)G(s) + (1-\zeta(s)G(s))(-\frac{\zeta'}{\zeta}(s) - F(s))$（其中 $F(s) = \sum_{n\le U}\Lambda(n)n^{-s}$，$G(s)=\sum_{n\le V}\mu(n)n^{-s}$）逐项比对 Dirichlet 系数，将 $\sum_{n\le N}\Lambda(n)e(\alpha n)$ 拆为三部分：

- 截断余项 $O(U\ln N)$；
- **I 型和**：形如 $\sum_{d \le UV} a_d \sum_{m \le N/d} (\ln m)^j e(\alpha dm)$（$j\in\{0,1\}$，$j=0$ 时由 $\sum_{b\mid d}\Lambda(b)=\ln d$ 得 $|a_d|\le\ln d$，$j=1$ 时 $|a_d|\le1$）。内层和经分部求和由 $O((\ln N)^j\min(N/d,(2\|\alpha d\|)^{-1}))$ 控制，按每段长 $q$ 分块求和得 $O\bigl((N q^{-1} + UV + q)(\ln N)^3\bigr)$；
- **II 型双线性指数和**：形如 $\sum_{U < m \le N/V} \sum_{V < n \le N/m} b_m c_n e(\alpha mn)$（$|b_m| \le \ln m$，$|c_n| \le \tau(n)$）。将 $m$ 按二进区间 $M < m \le 2M$ 剖分并应用 Cauchy–Schwarz 消去 $b_m$：

$$
\Bigl|\sum_{M<m\le 2M} b_m \sum_{n} c_n e(\alpha mn)\Bigr|^2
    \ll M(\ln N)^2 \sum_{n_1, n_2} |c_{n_1} c_{n_2}| \min\!\left(M,\, \frac{1}{2\|\alpha(n_1-n_2)\|}\right).
$$

  合并 $h = |n_1 - n_2| \le N/M$ 并按模 $q$ 分块，得每个二进块贡献不超过 $O\bigl((N q^{-1/2} + N M^{-1/2} + N^{1/2} M^{1/2} + N^{1/2} q^{1/2})(\ln N)^3\bigr)$。

由 $U = V = N^{2/5}$ 有 $UV = N^{4/5}$，且在 $M \in [N^{2/5}, N^{3/5}]$ 上 $N M^{-1/2} \le N^{4/5}$ 与 $N^{1/2} M^{1/2} \le N^{4/5}$ 同时成立；又当 $q \le N$ 时 $q \le N^{1/2}q^{1/2}$（而 $q > N$ 时平凡界已涵括），对 $O(\ln N)$ 个二进块求和即证 (13.13)。

在次弧 $\mathfrak{m}$ 上，Dirichlet 逼近保证 $(\ln N)^B < q \le N(\ln N)^{-B}$，代入 (13.13) 得 $|S(\alpha)| \ll N (\ln N)^{4 - B/2}$。代回 (13.12) 便有次弧总贡献 $O(N^2(\ln N)^{5 - B/2}) = O(N^2(\ln N)^{-A})$，从而完成 (13.11) 的证明。 $\blacksquare$

> **注 13.7（完全三素数定理、$\delta$-方法与高维代数簇有理点）**：
(1) **完全三素数定理**：定理 13.6 因依赖非有效的 Siegel 零点界而仅对充分大奇数有效；通过显式验证 Dirichlet $L$-函数在有限高度内的广义 Riemann 猜想、优化平滑核函数与大筛法次弧界，Helfgott（2013）将有效下界压至 $N \ge 10^{27}$，配合 $8.875\times 10^{30}$ 以内的有限计算核验，彻底确立了一切奇数 $N \ge 7$ 皆为三素数之和。
(2) **$\delta$-方法与 Birch 定理**：经典圆法在变量数 $s$ 偏小时（如三元、四元二次型）主次弧硬截断会损失 Kloosterman 和之间的相消；Duke–Friedlander–Iwaniec 与 Heath-Brown 的 **$\delta$-方法** 用光滑截断与 Ramanujan/Kloosterman 调和展开替代圆周积分 (13.1)，将二次型计数自然接入第 13.3 节的自守谱论。另一方向上，**Birch 定理**将高维圆法推广至 ${\mathbb{Q}}$ 上 $r$ 个 $d$ 次齐次多项式定义的完全交簇 $V \subset {\mathbb{P}}^{n-1}$：令 $V^*$ 为仿射空间 $\mathbb A^n$ 中 Jacobian 矩阵秩小于 $r$ 的点集（无需满足原方程）。当 $n-\dim V^*>r(r+1)(d-1)2^{d-1}$ 时，固定盒子放大 $B$ 倍后的整数解计数为 $\mathfrak I_V\prod_p\sigma_p(V)\cdot B^{n-rd}+o(B^{n-rd})$。

## 13.2 Maass 形式、Eisenstein 级数与 Roelcke–Selberg 谱分解

第 3 章研究的古典全纯模形式由 Cauchy–Riemann 方程 $\bar\partial f = 0$ 刻画，构成离散权空间；但从 $\mathrm{SL}_2({\mathbb{R}})$ 群调和分析的视角看，模曲面 $\Gamma\backslash\mathbb{H}$ 上的平方可积函数空间 $L^2(\Gamma\backslash\mathbb{H})$ 还需要引入非全纯的自守特征函数。

在双曲上半平面 $\mathbb{H} = \{z = x + iy : y > 0\}$ 上，配备 $\mathrm{SL}_2({\mathbb{R}})$ 左不变双曲度量 $\mathrm{d} s^2 = y^{-2}(\mathrm{d} x^2 + \mathrm{d} y^2)$ 与不变面积测度 $\mathrm{d}\mu(z) = y^{-2}\,\mathrm{d} x\,\mathrm{d} y$（全模群基本域 $\mathcal{F} = \{|x|\le \frac{1}{2}, |z|\ge 1\}$ 的面积为 $\operatorname{Vol}(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H}) = \frac{\pi}{3}$）。对应的 **双曲 Laplace–Beltrami 算子**（hyperbolic Laplacian）定义为

$$
\Delta \coloneqq -y^2\Bigl(\frac{\partial^2}{\partial x^2} + \frac{\partial^2}{\partial y^2}\Bigr). \tag{13.14}
$$

直接验证 $\Delta$ 与分式线性变换 $z \mapsto \gamma z = \frac{az+b}{cz+d}$（$\gamma \in \mathrm{SL}_2({\mathbb{R}})$）可交换；且在 $C_c^\infty(\Gamma\backslash\mathbb{H})$ 上由 Green 恒等式有

$$
\langle \Delta f, g\rangle = \int_{\Gamma\backslash\mathbb{H}} (f_x \bar g_x + f_y \bar g_y)\,\mathrm{d} x\,\mathrm{d} y = \langle f, \Delta g\rangle, \qquad \langle \Delta f, f\rangle \ge 0,
$$

从而 $\Delta$ 在 $L^2(\Gamma\backslash\mathbb{H})$ 上拥有唯一的正半定自伴 Friedrichs 扩张（参见卷三第 12 章与卷五第 17 章）。为衔接谱几何与函数方程，常将特征值参数化为 $\lambda = s(1-s) = \frac{1}{4} + r^2$（$s = \frac{1}{2} + ir$，其中 $\lambda \ge \frac{1}{4}$ 对应实谱参数 $r \in {\mathbb{R}}$，$0 \le \lambda < \frac{1}{4}$ 对应纯虚谱参数 $r \in i(0, \frac{1}{2}]$）。

> [!NOTE] 定义 13.8（Maass 形式与 Maass 尖点波）
> 设 $\Gamma \subseteq \mathrm{SL}_2({\mathbb{Z}})$ 为有限指数子群（典型取 $\mathrm{SL}_2({\mathbb{Z}})$ 或同余子群 $\Gamma_0(N)$）。光滑函数 $f : \mathbb{H} \to {\mathbb{C}}$ 称为 $\Gamma$ 的 **Maass 形式**（Maass form），若满足：
>
> 1. **自守不变性**：对一切 $\gamma \in \Gamma$ 与 $z \in \mathbb{H}$ 有 $f(\gamma z) = f(z)$；
> 2. **特征函数方程**：存在 $\lambda \in {\mathbb{C}}$ 使 $\Delta f = \lambda f$；
> 3. **尖点温和增长**：对 $\Gamma$ 的每个尖点 ${\mathfrak{a}}$（取缩放矩阵 $\sigma_{{\mathfrak{a}}} \in \mathrm{SL}_2({\mathbb{R}})$ 使 $\sigma_{{\mathfrak{a}}}\infty = {\mathfrak{a}}$ 且共轭后的尖点稳定子以 $z\mapsto z+1$ 为平移生成元），存在 $C > 0$ 使 $f(\sigma_{{\mathfrak{a}}} z) = O(y^C)$（$y \to \infty$）。
>
> 若进一步在每个尖点处零次 Fourier 系数恒为零，即 $\int_0^1 f(\sigma_{{\mathfrak{a}}}(x+iy))\,\mathrm{d} x = 0$（$\forall y > 0$），则称 $f$ 为 **Maass 尖点波**（Maass cusp form）。

> [!IMPORTANT] 命题 13.9（Whittaker–Fourier 展开与 Hecke 特征值）
> 设 $f$ 为 $\mathrm{SL}_2({\mathbb{Z}})$ 上的非零 Maass 尖点波，特征值 $\lambda = \frac{1}{4} + r^2$。则：
>
> 1. $f$ 具有在每个区域 $y\ge y_0>0$ 上绝对一致收敛的 **Whittaker–Fourier 展开**
>
> $$
> f(x + iy) = \sum_{n \neq 0} \rho(n)\,\sqrt{y}\, K_{ir}(2\pi |n| y)\, e(nx), \tag{13.15}
> $$
>
>   其中 $K_\nu(t) \coloneqq \frac{1}{2}\int_0^\infty u^{\nu-1} e^{-\frac{t}{2}(u+u^{-1})}\,\mathrm{d} u$ 为第二类修正 Bessel 函数（当 $t\to\infty$ 时呈指数衰减 $K_\nu(t) \sim \sqrt{\frac{\pi}{2t}} e^{-t}$），故尖点波在 $y\to\infty$ 时急速衰减且必属 $L^2(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})$。
> 2. 对每个正整数 $n \ge 1$，定义 Hecke 算子
>
> $$
> (T_n f)(z) \coloneqq \frac{1}{\sqrt{n}} \sum_{\substack{ad = n \\ d > 0}} \sum_{b=0}^{d-1} f\!\left(\frac{az+b}{d}\right)
> $$
>
>   以及反射算子 $(T_{-1} f)(z) \coloneqq f(-\bar z)$。族 $\{\Delta, T_{-1}, T_n\}_{n\ge 1}$ 在 $L^2_{\mathrm{cusp}}(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})$ 上两两交换且皆为自伴算子。对联合特征函数（Hecke–Maass 尖点波），有 $\rho(-n) = \pm \rho(n)$（偶/奇性）、$\rho(n) = \rho(1)\lambda_f(n)$（$n \ge 1$），且实特征值 $\lambda_f(n)$ 满足乘性关系
>
> $$
> \lambda_f(m)\lambda_f(n) = \sum_{d \mid \gcd(m, n)} \lambda_f\!\left(\frac{mn}{d^2}\right).
> $$

**证明.** (1) 因 $f(z+1) = f(z)$ 光滑且尖点零次项消失，可展开为 $f(x+iy) = \sum_{n\neq 0} a_n(y) e(nx)$。代入 $\Delta f = (\frac{1}{4}+r^2)f$，对每个 $n \neq 0$ 得到常微分方程

$$
y^2 a_n''(y) + \Bigl(\frac{1}{4} + r^2 - 4\pi^2 n^2 y^2\Bigr) a_n(y) = 0.
$$

令 $a_n(y) = \sqrt{y}\, w(2\pi |n| y)$（置 $t = 2\pi|n|y$），化为标准修正 Bessel 方程 $t^2 w'' + t w' - (t^2 + (ir)^2)w = 0$。其二维解空间由指数增长解 $I_{ir}(t) \sim \frac{e^t}{\sqrt{2\pi t}}$ 与指数衰减解 $K_{ir}(t) \sim \sqrt{\frac{\pi}{2t}}e^{-t}$ 张成；由温和增长条件 $f(z) = O(y^C)$ 唯一排除 $I_{ir}(t)$，故 $a_n(y) = \rho(n)\sqrt{y}\,K_{ir}(2\pi|n|y)$。

(2) $T_n$ 与 $\Delta$ 可交换因每个 $\begin{pmatrix}a & b\\0 & d\end{pmatrix} \in \mathrm{GL}_2^+({\mathbb{R}})$ 均保持 $\Delta$ 不变；利用行列式为 $n$ 的全体整数矩阵按 $\mathrm{SL}_2({\mathbb{Z}})$ 左作用的轨道分解作标准组合计算（同第 3 章全纯 Hecke 算子）即得 $T_m T_n = \sum_{d\mid(m,n)} T_{mn/d^2}$ 与自伴性。将 $T_n$ 作用于 (13.15) 并利用内层和 $\sum_{b=0}^{d-1} e(kb/d) = d\cdot \mathbf{1}_{d\mid k}$ 比较 $e(mx)$ 系数，立即给出 $\lambda_f(n)\rho(m) = \sum_{d\mid(m,n)} \rho(mn/d^2)$；取 $m=1$ 得 $\rho(n) = \rho(1)\lambda_f(n)$（且若 $\rho(1)=0$ 则全部 $\rho(n)=0$，与非零矛盾）。 $\blacksquare$

除离散尖点波外，非紧商 $\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H}$ 的尖点方向还孕育了由非全纯 Eisenstein 级数生成的连续谱。

> [!IMPORTANT] 定理 13.10（非全纯 Eisenstein 级数的解析延拓与函数方程）
> 记 $\Gamma_\infty \coloneqq \{\pm\begin{pmatrix}1 & n\\ 0 & 1\end{pmatrix} : n\in{\mathbb{Z}}\}$ 为 $\infty$ 尖点稳定子群。对 $\operatorname{Re}(s) > 1$ 定义 **非全纯 Eisenstein 级数**（non-holomorphic Eisenstein series）：
>
> $$
> E(z, s) \coloneqq \sum_{\gamma \in \Gamma_\infty \backslash \mathrm{SL}_2({\mathbb{Z}})} (\operatorname{Im}\gamma z)^s
>   = \frac{1}{2}\sum_{\substack{(c,d)\in{\mathbb{Z}}^2 \\ \gcd(c,d)=1}} \frac{y^s}{|cz+d|^{2s}}. \tag{13.16}
> $$
>
> 记完备黎曼 $\zeta$ 函数 $\xi(w) \coloneqq \pi^{-w/2}\Gamma(w/2)\zeta(w)$，并定义 $\mathrm{SL}_2({\mathbb{Z}})$ 的 **散射函数**（scattering function）为 $\varphi(s) \coloneqq \frac{\xi(2s-1)}{\xi(2s)}$。则：
>
> 1. $E(z, s)$ 满足 $\Delta E(z, s) = s(1-s)E(z, s)$，且具有显式 Fourier 展开
>
> $$
> \begin{aligned}
>       E(z, s) ={}& y^s + \varphi(s)\, y^{1-s} \\
>       &+ \frac{2\sqrt{y}}{\xi(2s)} \sum_{n \neq 0} |n|^{s - 1/2} \sigma_{1-2s}(|n|)\, K_{s-1/2}(2\pi |n| y)\, e(nx),
>     \end{aligned} \tag{13.17}
> $$
>
>   其中 $\sigma_\alpha(m) \coloneqq \sum_{d\mid m} d^\alpha$。
> 2. $E(z, s)$ 亚纯延拓至全复平面 $s \in {\mathbb{C}}$；在半平面 $\operatorname{Re}(s) \ge \frac{1}{2}$ 内除 $s = 1$ 处一阶极点外全纯，留数为常数 $\operatorname{Res}_{s=1} E(z, s) = \frac{3}{\pi} = \operatorname{Vol}(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})^{-1}$。
> 3. $E(z, s)$ 满足函数方程
>
> $$
> E(z, s) = \varphi(s)\, E(z, 1 - s), \qquad \varphi(s)\varphi(1-s) = 1, \tag{13.18}
> $$
>
>   且在临界线 $s = \frac{1}{2} + it$（$t\in{\mathbb{R}}$）上有 $|\varphi(\frac{1}{2}+it)| = 1$（散射幺正性）与 $\varphi(\frac{1}{2}) = -1$。

**证明.** (1) 因 $\Delta(y^s) = s(1-s)y^s$ 且 $\Delta$ 与 $\mathrm{SL}_2({\mathbb{Z}})$ 交换，故 $\Delta E(z,s) = s(1-s)E(z,s)$。在 (13.16) 中分离 $c = 0$（仅 $d=\pm 1$，贡献 $y^s$）与 $c \neq 0$（由 $(c,d)\mapsto(-c,-d)$ 对称化为 $c \ge 1$），并写 $d = r + mc$（$1\le r\le c, (r,c)=1, m\in{\mathbb{Z}}$）：

$$
E(z, s) = y^s + \sum_{c=1}^\infty c^{-2s} y^s \sum_{\substack{r=1\\(r,c)=1}}^c \sum_{m\in{\mathbb{Z}}} \bigl((x + r/c + m)^2 + y^2\bigr)^{-s}.
$$

对内层关于 $m \in {\mathbb{Z}}$ 的求和施加 Poisson 求和公式（卷三第 9 章），得 $\sum_{m\in{\mathbb{Z}}}((u+m)^2+y^2)^{-s} = \sum_{n\in{\mathbb{Z}}} e(nu) I_n(y, s)$，其中 $I_n(y, s) \coloneqq \int_{-\infty}^\infty (t^2+y^2)^{-s} e(-nt)\,\mathrm{d} t$。

- 当 $n = 0$ 时，$I_0(y,s) = y^{1-2s}\int_{-\infty}^\infty (v^2+1)^{-s}\,\mathrm{d} v = y^{1-2s}\frac{\sqrt{\pi}\,\Gamma(s-1/2)}{\Gamma(s)}$；对 $r$ 求和得 $\varphi(c)$，而 $\sum_{c=1}^\infty \varphi(c)c^{-2s} = \frac{\zeta(2s-1)}{\zeta(2s)}$，合并系数 $\frac{\sqrt{\pi}\,\Gamma(s-1/2)\zeta(2s-1)}{\Gamma(s)\zeta(2s)} = \frac{\xi(2s-1)}{\xi(2s)} = \varphi(s)$，给出 $\varphi(s)y^{1-s}$。
- 当 $n \neq 0$ 时，由 $K$-Bessel 函数的标准 Fourier 积分表示有 $I_n(y,s) = \frac{2\pi^s}{\Gamma(s)} |n|^{s-1/2} y^{1/2-s} K_{s-1/2}(2\pi|n|y)$；对 $r$ 求和得 Ramanujan 和 $c_c(n)$，利用恒等式 $\sum_{c=1}^\infty c_c(n)c^{-2s} = \frac{\sigma_{1-2s}(|n|)}{\zeta(2s)}$ 并合并 $\frac{2\pi^s}{\Gamma(s)\zeta(2s)} = \frac{2}{\xi(2s)}$，即证 (13.17)。

(2)–(3) 由于 $K_{s-1/2}(2\pi|n|y)$ 随 $|n| \to \infty$ 指数衰减且对 $s \in {\mathbb{C}}$ 为整函数，(13.17) 右侧非零项级数连同因子 $\xi(2s)^{-1}$ 自动延拓为全平面亚纯函数（其极点仅来自 $\xi(2s)$ 的零点，全部位于临界带 $0 < \operatorname{Re}(2s) < 1$ 内，即 $\operatorname{Re}(s) < \frac{1}{2}$）。在 $\operatorname{Re}(s) \ge \frac{1}{2}$ 上唯一极点来自 $\varphi(s) = \frac{\xi(2s-1)}{\xi(2s)}$ 的分子在 $2s-1 = 1$（即 $s=1$）处的一阶极点：因 $\xi(w) \sim \frac{1}{w-1}$（$w\to 1$）且 $\xi(2) = \pi^{-1}\Gamma(1)\zeta(2) = \frac{\pi}{6}$，故留数为 $\frac{1/2}{\pi/6} = \frac{3}{\pi}$。最后验证函数方程：利用 $\xi(w)=\xi(1-w)$、$K_{-\nu}=K_\nu$ 以及 $|n|^{s-1/2}\sigma_{1-2s}(|n|) = \sum_{d\mid|n|}(|n|/d)^{s-1/2} d^{-(s-1/2)}$ 在 $s \mapsto 1-s$ 下的不变性，立见 (13.17) 逐项满足 $E(z,s) = \varphi(s)E(z,1-s)$。在 $s = \frac{1}{2}+it$ 上，$\overline{\varphi(\frac{1}{2}+it)} = \varphi(\frac{1}{2}-it) = \varphi(\frac{1}{2}+it)^{-1}$，故 $|\varphi(\frac{1}{2}+it)|=1$；又因 $\xi(w)$ 在 $w=0,1$ 处留数分别为 $-1, +1$，令 $s\to\frac{1}{2}$ 即得 $\varphi(\frac{1}{2}) = -1$。 $\blacksquare$

结合离散尖点波与 Eisenstein 连续波包，我们获得模曲面 $L^2$ 空间的完整谱分解定理。

> [!IMPORTANT] 定理 13.11（Roelcke–Selberg 谱分解定理）
> 空间 $L^2(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})$ 存在 $\Delta$-不变的正交直和分解
>
> $$
> L^2(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})
>   = {\mathbb{C}}\cdot 1 \;\oplus\; L^2_{\mathrm{cusp}}(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H}) \;\oplus\; L^2_{\mathrm{cont}}(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H}), \tag{13.19}
> $$
>
> 其中常数空间对应特征值 $\lambda_0 = 0$，尖点空间 $L^2_{\mathrm{cusp}}$ 拥有可数规范正交基 $\{u_j\}_{j\ge 1}$（可选为联合 Hecke–Maass 尖点波，$\Delta u_j = \lambda_j u_j$ 且 $\lambda_j \to \infty$），连续谱空间 $L^2_{\mathrm{cont}}$ 由不完全 Eisenstein 级数减去其常数投影后取闭线性包得到。对任意 $f \in L^2(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})$，在 $L^2$ 意义下成立谱展开与 Parseval 恒等式：
>
> $$
> \begin{aligned}
> f(z) &= \frac{3}{\pi}\langle f, 1\rangle + \sum_{j=1}^\infty \langle f, u_j\rangle u_j(z)
>           + \frac{1}{4\pi}\int_{-\infty}^\infty \langle f, E(\cdot, \tfrac{1}{2}+it)\rangle E(z, \tfrac{1}{2}+it)\,\mathrm{d} t,  \\
>   \|f\|_2^2 &= \frac{3}{\pi}|\langle f, 1\rangle|^2 + \sum_{j=1}^\infty |\langle f, u_j\rangle|^2
>                + \frac{1}{4\pi}\int_{-\infty}^\infty |\langle f, E(\cdot, \tfrac{1}{2}+it)\rangle|^2\,\mathrm{d} t.
> \end{aligned} \tag{13.20}
> $$

**证明要点.** 首先将 $L^2(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})$ 拆为不完全 Eisenstein 级数 $\theta_\psi(z) \coloneqq \sum_{\gamma\in\Gamma_\infty\backslash\mathrm{SL}_2({\mathbb{Z}})}\psi(\operatorname{Im}\gamma z)$（$\psi\in C_c^\infty(0,\infty)$）张成的闭包 $\mathcal{E}$ 与其正交补；由展开定义直接检验 $\langle f, \theta_\psi\rangle = \int_0^\infty (\int_0^1 f(x+iy)\,\mathrm{d} x)\overline{\psi(y)}\,y^{-2}\,\mathrm{d} y$，故 $\mathcal{E}^\perp$ 恰等于尖点空间 $L^2_{\mathrm{cusp}}$。在 $L^2_{\mathrm{cusp}}$ 上，由零次 Fourier 项消失和 Wirtinger 不等式，尖点区 $y>Y\ge1$ 上的 $L^2$ 范数平方至多为 Dirichlet 能量的 $(2\pi Y)^{-2}$ 倍。结合紧部的 Rellich 紧嵌入，得到能量有界的 $L^2$ 单位球子集相对紧，从而预解式 $(\Delta + 1)^{-1}|_{L^2_{\mathrm{cusp}}}$ 为紧自伴算子，由 Hilbert–Schmidt 谱定理（卷三第 12 章）给出离散规范正交基 $\{u_j\}$ 且 $\lambda_j \to \infty$。在 $\mathcal{E}$ 上，利用 Mellin 反演将 $\theta_\psi(z) = \frac{1}{2\pi i}\int_{(\sigma)} \widetilde\psi(s) E(z, s)\,\mathrm{d} s$（$\sigma > 1$）的积分线左移至 $\operatorname{Re}(s) = \frac{1}{2}$，跨过 $s=1$ 的极点析出常数留数项 $\frac{3}{\pi}\langle \theta_\psi, 1\rangle$，再配合截断 Eisenstein 级数的 **Maass–Selberg 内积关系**即证得 $E(z, \frac{1}{2}+it)$ 的连续 Plancherel 测度恰为 $\frac{\mathrm{d} t}{4\pi}$。 $\blacksquare$

自守谱理论的核心猜想关注离散谱下界（无穷远素位温和性）与有限素位 Hecke 特征值上界之间的统一性。

> [!IMPORTANT] 命题 13.12（Roelcke 下界、Selberg 特征值猜想与 Ramanujan–Petersson 猜想）
> 1. **（全模群无例外特征值）** 对 $\Gamma = \mathrm{SL}_2({\mathbb{Z}})$，一切非零 Maass 尖点波特征值满足
>
> $$
> \lambda_1\bigl(\mathrm{SL}_2({\mathbb{Z}})\bigr) \ge \frac{3\pi^2}{2} > \frac{1}{4}.
> $$
> 2. **（Selberg 特征值猜想与 Kim–Sarnak 界）** 猜想对任意同余子群 $\Gamma_0(N)$ 均有 $\lambda_1(\Gamma_0(N)) \ge \frac{1}{4}$（即不存在例外特征值 $\lambda_j \in (0, 1/4)$）。利用 Kloosterman 和 Weil 界可无条件证得 $\lambda_1(\Gamma_0(N)) \ge \frac{3}{16}$；借助对称四次幂函子提升 $\operatorname{Sym}^4 : \mathrm{GL}_2 \to \mathrm{GL}_5$，目前最佳无条件界为 **Kim–Sarnak 界**
>
> $$
> \lambda_1\bigl(\Gamma_0(N)\bigr) \ge \frac{1}{4} - \Bigl(\frac{7}{64}\Bigr)^2 = \frac{975}{4096} \approx 0.23804.
> $$
> 3. **（Ramanujan–Petersson 猜想）** 对 $\Gamma_0(N)$ 上归一化的 Hecke–Maass 尖点波 $f$ 与一切素数 $p \nmid N$，猜想 $|\lambda_f(p)| \le 2$（全纯尖点形式情形已由 Deligne 证明；Maass 形式目前最佳无条件界同为 Kim–Sarnak 的 $|\lambda_f(p)| \le p^{7/64} + p^{-7/64}$）。

**证明.** 这里给出 (1) 的完整初等证明。考虑覆盖基本域 $\mathcal{F} = \{|x|\le \frac{1}{2}, |z|\ge 1\}$ 的垂直带域 $\mathcal{S} \coloneqq \{z = x+iy : |x|\le \frac{1}{2},\ y \ge \frac{\sqrt{3}}{2}\}$。验证 $\mathcal{S}$ 覆盖 $\mathcal{F}$ 的重数至多为 $2$：对 $z = x+iy \in \mathcal{F}$（设 $x \ge 0$），其像 $-1/z$ 与 $-1/(z-1)$ 同时满足虚部 $> \frac{\sqrt{3}}{2}$ 要求 $x^2 + (y - \frac{1}{\sqrt{3}})^2 < \frac{1}{3}$ 与 $(x-1)^2 + (y - \frac{1}{\sqrt{3}})^2 < \frac{1}{3}$，而这两个圆盘的交集仅落在 $y < \frac{\sqrt{3}}{2}$ 处，位于 $\mathcal{F}$ 之外；故 $\mathcal{F}$ 中每个内点在 $\mathcal{S}$ 中至多有 $2$ 个 $\mathrm{SL}_2({\mathbb{Z}})$-等价原像。

对任意归一化 Maass 尖点波 $u$（$\Delta u = \lambda u$），由零次 Fourier 项消失，对每个固定 $y \ge \frac{\sqrt{3}}{2}$ 应用一维 Wirtinger/Parseval 不等式 $\int_{-1/2}^{1/2} |u_x|^2\,\mathrm{d} x = \sum_{n\neq 0} (2\pi n)^2 |a_n(y)|^2 \ge 4\pi^2 \int_{-1/2}^{1/2} |u|^2\,\mathrm{d} x$。两边对 $y \in [\frac{\sqrt{3}}{2}, \infty)$ 积分并利用 $y^2 \ge \frac{3}{4}$ 与二重覆盖性：

$$
\begin{aligned}
3\pi^2 \int_{\mathcal{F}} |u|^2\,\mathrm{d}\mu
  &\le 3\pi^2 \int_{\mathcal{S}} |u|^2\,\frac{\mathrm{d} x\,\mathrm{d} y}{y^2}
  \le 4\pi^2 \int_{\mathcal{S}} |u|^2\,\mathrm{d} x\,\mathrm{d} y \\
  &\le \int_{\mathcal{S}} (|u_x|^2 + |u_y|^2)\,\mathrm{d} x\,\mathrm{d} y
  \le 2 \int_{\mathcal{F}} (|u_x|^2 + |u_y|^2)\,\mathrm{d} x\,\mathrm{d} y
  = 2\lambda \int_{\mathcal{F}} |u|^2\,\mathrm{d}\mu.
\end{aligned}
$$

消去正值 $\|u\|_2^2$ 即得 $\lambda \ge \frac{3\pi^2}{2} \approx 14.804 > \frac{1}{4}$。 $\blacksquare$

#### 例 13.13（全模群首个 Maass 尖点波与散射共振极点）

与全纯模形式不同，Maass 尖点波无法用简单的初等级数显式写出；数值计算表明 $\mathrm{SL}_2({\mathbb{Z}})$ 的最小非零特征值对应一个奇 Maass 尖点波，其谱参数为 $r_1 \approx 9.533695$（$\lambda_1 = \frac{1}{4}+r_1^2 \approx 91.1413$），接着是另一个奇尖点波 $r_2\approx12.17301$，首个偶 Maass 尖点波则出现在 $r_3 \approx 13.77975$（$\lambda_3 \approx 190.13$）。另一方面，散射函数 $\varphi(s) = \frac{\xi(2s-1)}{\xi(2s)}$ 除 $s=1$ 外的极点恰好位于 $s = \rho/2$（其中 $\rho$ 遍历 $\zeta(w)$ 的全部非平凡零点）；由此 Riemann 猜想（第 2 章）等价于 $\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H}$ 的左半平面 $\operatorname{Re}s<1/2$ 中的全部双曲散射共振极点（卷三第 21 章）严格排列在直线 $\operatorname{Re}(s) = \frac{1}{4}$ 之上。

## 13.3 Kuznetsov 与 Selberg 迹公式及素测地线定理

自守谱理论之所以成为现代解析数论的核心引擎，在于两类将“谱侧特征值”与“几何/算术侧指数和或闭测地线”精确对等的迹公式：连接 Kloosterman 和的 Kuznetsov 相对迹公式，以及连接素测地线的 Selberg 迹公式。

> [!NOTE] 定义 13.14（Kloosterman 和）
> 对整数 $m, n \in {\mathbb{Z}}$ 与正整数模 $c \in {\mathbb{Z}}_{>0}$，定义 **Kloosterman 和**（Kloosterman sum）为
>
> $$
> S(m, n; c) \coloneqq \sum_{\substack{a \bmod c \\ \gcd(a, c) = 1}} e\!\left(\frac{ma + n\bar a}{c}\right), \tag{13.21}
> $$
>
> 其中 $\bar a$ 表示 $a$ 模 $c$ 的乘法逆元（$a\bar a \equiv 1 \pmod c$）。

由代换 $a \mapsto -a$ 知 $S(m,n;c) \in {\mathbb{R}}$ 恒为实数；由 $a \mapsto \bar a$ 知 $S(m,n;c) = S(n,m;c)$；当 $n = 0$ 时退化为 Ramanujan 和 $S(m, 0; c) = c_c(m)$；并且满足扭曲中国剩余乘法性（习题 13.3）。对单个 Kloosterman 和，代数几何中有限域曲线的 Riemann 猜想给出根号级相消的最优单点上界：

$$
|S(m, n; c)| \le \tau(c)\,\gcd(m, n, c)^{1/2}\, c^{1/2}. \tag{13.22}
$$

特别地，对素数 $p \nmid mn$ 有 $|S(m,n;p)| \le 2\sqrt{p}$，故可定义归一化 **Kloosterman 角度** $\theta_p \coloneqq \arccos\!\bigl(S(1,1;p)/(2\sqrt{p})\bigr) \in [0,\pi]$；固定参数 $(1,1)$ 让素数 $p$ 变化，*水平 Sato–Tate 猜想*预言角度分布趋于 $\frac{2}{\pi}\sin^2\theta\,\mathrm{d}\theta$。Katz 的垂直等分布定理研究另一种取样：对每个 $p$ 让 $a$ 遍历 ${\mathbb{F}}_p^\times$，考察 $S(1,a;p)$ 对应角度的分布，再令 $p\to\infty$。

然而在许多数论问题中，单点 Weil 界 (13.22) 仍不够强，需要利用不同模 $c$ 之间 Kloosterman 和的二次相消（Linnik–Selberg 猜想）。Petersson 与 Kuznetsov 迹公式正是把关于 $c$ 加权的 Kloosterman 和转化为自守形式 Fourier 系数的谱均值。

> [!IMPORTANT] 定理 13.15（Petersson 与 Kuznetsov 迹公式）
> 设 $m, n \ge 1$ 为正整数。
>
> 1. **（Petersson 迹公式）** 对偶整数权 $k \ge 4$，设 $\{f\}$ 为全纯尖点形式空间 $S_k(\mathrm{SL}_2({\mathbb{Z}}))$ 的一组规范正交基（第 3 章），其 Fourier 系数为 $a_f(n)$。则
>
> $$
> \frac{\Gamma(k-1)}{(4\pi\sqrt{mn})^{k-1}} \sum_f \overline{a_f(m)} a_f(n)
>     = \delta_{m,n} + 2\pi i^{-k} \sum_{c=1}^\infty \frac{S(m,n;c)}{c}\, J_{k-1}\!\left(\frac{4\pi\sqrt{mn}}{c}\right). \tag{13.23}
> $$
> 2. **（Kuznetsov 迹公式）** 设 $\{u_j\}_{j\ge 1}$ 为 $L^2_{\mathrm{cusp}}(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})$ 的规范正交 Maass 尖点波基（Fourier 系数 $\rho_j(n)$，谱参数 $r_j$）。设测试函数 $h(r)$ 为偶函数，在带域 $|\operatorname{Im}(r)| \le \frac{1}{2}+\delta$（$\delta > 0$）内全纯且满足衰减 $|h(r)| \ll (1+|r|)^{-2-\delta}$。则成立
>
> $$
> \begin{aligned}
>       &\sum_{j=1}^\infty \frac{\overline{\rho_j(m)}\rho_j(n)}{\cosh(\pi r_j)}\, h(r_j)
>       + \frac{1}{\pi}\int_{-\infty}^\infty \frac{(n/m)^{it}\sigma_{2it}(m)\sigma_{-2it}(n)}{|\zeta(1+2it)|^2}\, h(t)\,\mathrm{d} t \\
>       &\quad = \frac{\delta_{m,n}}{\pi^2}\int_{-\infty}^\infty r\tanh(\pi r)\, h(r)\,\mathrm{d} r
>         + \sum_{c=1}^\infty \frac{S(m,n;c)}{c}\, H^+\!\left(\frac{4\pi\sqrt{mn}}{c}\right),
>     \end{aligned} \tag{13.24}
> $$
>
>   其中同号 Bessel 积分变换定义为
>
> $$
> H^+(x) \coloneqq \frac{2i}{\pi}\int_{-\infty}^\infty J_{2ir}(x)\,\frac{r\, h(r)}{\cosh(\pi r)}\,\mathrm{d} r.
> $$

**证明要点.** 两式均源于在幂零群 $N({\mathbb{Z}})\backslash N({\mathbb{R}})$（即水平极限圆 $x \in [0,1]$）上计算两类 Poincaré 级数的 Petersson 内积 $\langle P_m, P_n\rangle$，从群表示论视角即是关于 $(N, \psi_m) \times (N, \psi_n)$ 的**相对迹公式**。
在 (1) 中，全纯 Poincaré 级数 $P_m(z,k) \coloneqq \sum_{\gamma\in\Gamma_\infty\backslash\mathrm{SL}_2({\mathbb{Z}})} (cz+d)^{-k} e(m\gamma z)$ 满足再生性质 $\langle f, P_m\rangle = \frac{\Gamma(k-1)}{(4\pi m)^{k-1}} a_f(m)$，一方面按正交基展开 $\langle P_m, P_n\rangle$ 得到左侧谱和，另一方面用 Bruhat 分解 $\mathrm{SL}_2({\mathbb{Z}}) = \Gamma_\infty \sqcup \bigsqcup_{c\ge 1}\bigsqcup_{d\in({\mathbb{Z}}/c{\mathbb{Z}})^\times} \Gamma_\infty \begin{pmatrix}a & *\\ c & d\end{pmatrix}\Gamma_\infty$ 直接展开 $P_m$ 的第 $n$ 个 Fourier 系数，其中固定 $c$ 后对 $d$ 求和自然产生 Kloosterman 和 $S(m,n;c)$ 与 $J_{k-1}$-Bessel 积分，即得 (13.23)。
在 (2) 中，以非全纯 Poincaré 级数 $U_m(z, s) \coloneqq \sum_{\gamma\in\Gamma_\infty\backslash\mathrm{SL}_2({\mathbb{Z}})} (\operatorname{Im}\gamma z)^s e(m\gamma z)$ 替代，通过定理 13.11 的 Roelcke–Selberg 谱展开计算内积 $\langle U_m(\cdot, s_1), U_n(\cdot, \bar s_2)\rangle$（给出 Maass 尖点波与 Eisenstein 连续谱两项），并与 Bruhat 展开产生的 Kloosterman–Bessel 级数逐项对比，再经 Mellin/Kontorovich–Lebedev 反演延拓至一般测试函数 $h(r)$ 即得 (13.24)。 $\blacksquare$

现转向对角迹 $\int_{\Gamma\backslash\mathbb{H}} K(z, z)\,\mathrm{d}\mu(z)$，完整推导双曲谱几何的基石——Selberg 迹公式。

> [!IMPORTANT] 定理 13.16（Selberg 迹公式）
> 设测试函数 $h(r)$ 为偶函数，在带域 $|\operatorname{Im}(r)| \le \frac{1}{2}+\delta$ 内全纯且满足 $|h(r)| \ll (1+|r|)^{-2-\delta}$，其 Fourier 逆变换为
>
> $$
> g(u) \coloneqq \frac{1}{2\pi}\int_{-\infty}^\infty h(r)\, e^{-iru}\,\mathrm{d} r.
> $$
>
>
> 1. **（紧商双曲曲面）** 设 $\Gamma \subset \mathrm{PSL}_2({\mathbb{R}})$ 为无挠余紧 Fuchs 群（使得 $\Gamma\backslash\mathbb{H}$ 为亏格 $g \ge 2$、面积 $\operatorname{Vol}(\Gamma\backslash\mathbb{H}) = 4\pi(g-1)$ 的紧双曲黎曼面），$\Delta$ 的离散特征值为 $0 = \lambda_0 < \lambda_1 \le \lambda_2 \le \cdots$（$\lambda_j = \frac{1}{4}+r_j^2$）。则成立
>
> $$
> \begin{aligned}
>       \sum_{j=0}^\infty h(r_j) ={}& \frac{\operatorname{Vol}(\Gamma\backslash\mathbb{H})}{4\pi} \int_{-\infty}^\infty r\tanh(\pi r)\, h(r)\,\mathrm{d} r \\
>       &+ \sum_{\{\gamma_0\}_{\mathrm{prim}}} \sum_{m=1}^\infty \frac{\ell(\gamma_0)}{2\sinh\bigl(m\ell(\gamma_0)/2\bigr)}\, g\bigl(m\ell(\gamma_0)\bigr),
>     \end{aligned} \tag{13.25}
> $$
>
>   其中 $\{\gamma_0\}_{\mathrm{prim}}$ 遍历 $\Gamma$ 中全部**本原双曲共轭类**（primitive hyperbolic conjugacy classes），$\ell(\gamma_0) = 2\operatorname{arcosh}(|\operatorname{tr}\gamma_0|/2) > 0$ 为对应的本原定向闭测地线长度（范数 $N(\gamma_0) \coloneqq e^{\ell(\gamma_0)}$）。
> 2. **（非紧全模群 $\Gamma = \mathrm{PSL}_2({\mathbb{Z}})$ 的散射、椭圆与抛物修正）** 对 $\Gamma = \mathrm{PSL}_2({\mathbb{Z}})$（面积 $\frac{\pi}{3}$，含 $2$ 阶椭圆类 $S$、$3$ 阶椭圆类 $ST, (ST)^2$ 与单一抛物尖点 $\infty$），左侧须计入连续谱散射项 $-\frac{1}{4\pi}\int_{-\infty}^\infty h(r)\frac{\varphi'}{\varphi}(\frac{1}{2}+ir)\,\mathrm{d} r$，右侧除单位项与双曲项外还须增添椭圆项与抛物项：
>
> $$
> \begin{aligned}
>       &\sum_{j=0}^\infty h(r_j) - \frac{1}{4\pi}\int_{-\infty}^\infty h(r)\,\frac{\varphi'}{\varphi}\!\left(\tfrac{1}{2}+ir\right)\mathrm{d} r \\
>       &\quad = \frac{1}{12}\int_{-\infty}^\infty r\tanh(\pi r)\, h(r)\,\mathrm{d} r
>         + \sum_{\{\gamma_0\}_{\mathrm{prim}}} \sum_{m=1}^\infty \frac{\ell(\gamma_0)}{2\sinh(m\ell(\gamma_0)/2)}\, g(m\ell(\gamma_0)) \\
>       &\qquad + \sum_{\{\gamma\}_{\mathrm{ell}}} \frac{1}{2m_\gamma \sin\theta_\gamma}\int_{-\infty}^\infty \frac{e^{-2\theta_\gamma r}}{1 + e^{-2\pi r}}\, h(r)\,\mathrm{d} r \\
>       &\qquad + \frac{1}{2}h(0) - g(0)\ln 2 - \frac{1}{2\pi}\int_{-\infty}^\infty h(r)\,\frac{\Gamma'}{\Gamma}(1+ir)\,\mathrm{d} r,
>     \end{aligned} \tag{13.26}
> $$
>
>   其中椭圆类旋转角的一半 $\theta_\gamma \in (0, \pi)$、稳定子阶 $m_\gamma \in \{2, 3\}$，常项 $\frac{1}{2}h(0) = \frac{1}{4}\bigl(1 - \varphi(\frac{1}{2})\bigr)h(0)$ 来自抛物项与连续谱项的合并（用到 $\varphi(\frac{1}{2}) = -1$）。

**证明.** 这里完整推导紧商公式 (13.25)，并说明非紧情形 (13.26) 的截断机制。

*步骤 1（点对不变量与 Selberg–Harish-Chandra 变换）*：引入双曲点对不变量 $u(z, w) \coloneqq \frac{|z - w|^2}{4\operatorname{Im}(z)\operatorname{Im}(w)} = \sinh^2(\frac{1}{2}\dist(z,w))$。给定光滑紧支函数 $k : [0,\infty) \to {\mathbb{C}}$，构造 $\Gamma$-自守核与积分算子

$$
K(z, w) \coloneqq \sum_{\gamma \in \Gamma} k\bigl(u(z, \gamma w)\bigr), \qquad
  (L_k f)(z) \coloneqq \int_{\Gamma\backslash\mathbb{H}} K(z, w) f(w)\,\mathrm{d}\mu(w).
$$

先证 $\Delta$ 的任意特征函数 $f$（$\Delta f = (\frac{1}{4}+r^2)f$）皆为 $L_k$ 的特征函数，且特征值 $h(r)$ 仅依赖 $k$ 与 $r$：将积分展开到 $\mathbb H$ 后，先在以 $z$ 为中心、半径为 $t$ 的双曲圆上取平均。圆均值 $A(t)$ 满足 $A''+\coth(t)A'+(\tfrac14+r^2)A=0$，初值为 $A(0)=f(z)$、$A'(0)=0$，故由正则解的唯一性，它是 $f(z)$ 乘以只依赖 $t,r$ 的函数。于是可用特殊特征函数 $f_s(z)=y^s$（$s=\tfrac12+ir$）在点 $z=i$ 处求出乘子：

$$
h(r) = \int_0^\infty \int_{-\infty}^\infty k\!\left(\frac{x^2 + (y-1)^2}{4y}\right) y^{s-2}\,\mathrm{d} x\,\mathrm{d} y.
$$

作代换 $x = 2\sqrt{y}\,t$ 并记 $q(v) \coloneqq \int_v^\infty \frac{k(w)}{\sqrt{w-v}}\,\mathrm{d} w$（置 $v = \frac{(y-1)^2}{4y} = \sinh^2(\frac{\ln y}{2})$），由 $w = v + t^2$ 知内层积分 $\int_{-\infty}^\infty k(v+t^2)\,\mathrm{d} x = 4\sqrt{y}\int_0^\infty k(v+t^2)\,\mathrm{d} t = 2\sqrt{y}\,q(v)$，故得

$$
h(r) = \int_0^\infty 2\, q\!\left(\sinh^2\tfrac{\ln y}{2}\right) y^{s - 3/2}\,\mathrm{d} y
  \xlongequal{y = e^u} \int_{-\infty}^\infty 2\, q\bigl(\sinh^2(u/2)\bigr)\, e^{iru}\,\mathrm{d} u.
$$

因此置 $g(u) \coloneqq 2q(\sinh^2(u/2))$，即得 $h(r) = \int_{-\infty}^\infty g(u) e^{iru}\,\mathrm{d} u$；反之由 Abel 积分方程反演可得 $k(u) = -\frac{1}{\pi}\int_u^\infty \frac{q'(v)}{\sqrt{v-u}}\,\mathrm{d} v$。

*步骤 2（谱侧与几何侧展开）*：因 $\Gamma\backslash\mathbb{H}$ 紧致且核光滑，$L_k$ 为迹类算子，由光滑核的迹公式有 $\sum_{j=0}^\infty h(r_j) = \operatorname{Tr}(L_k) = \int_{\Gamma\backslash\mathbb{H}} K(z, z)\,\mathrm{d}\mu(z)$。将求和按 $\Gamma$-共轭类 $\{\gamma\}$ 分组，记 $\gamma$ 在 $\Gamma$ 中的中心化子为 $\Gamma_\gamma$，通过标准展开（unfolding）将每个共轭类合并为轨道积分：

$$
\int_{\Gamma\backslash\mathbb{H}} \sum_{\gamma \in \Gamma} k\bigl(u(z,\gamma z)\bigr)\,\mathrm{d}\mu(z)
  = \sum_{\{\gamma\}} \int_{\Gamma_\gamma \backslash \mathbb{H}} k\bigl(u(z, \gamma z)\bigr)\,\mathrm{d}\mu(z).
$$

*步骤 3（单位元项与双曲轨道积分精确求值）*：

- **单位类 $\gamma = I$**：贡献 $\operatorname{Vol}(\Gamma\backslash\mathbb{H})\, k(0)$。令 $u = 0$ 于 Abel 反演式并换元 $v = \sinh^2(t/2)$，得

$$
k(0) = -\frac{1}{2\pi}\int_0^\infty \frac{g'(t)}{\sinh(t/2)}\,\mathrm{d} t
    = -\frac{1}{4\pi}\int_{-\infty}^\infty \frac{g'(t)}{\sinh(t/2)}\,\mathrm{d} t.
$$

  代入 $g'(t) = -\frac{1}{2\pi}\int_{-\infty}^\infty r h(r)\sin(rt)\,\mathrm{d} r$ 并利用标准积分 $\int_{-\infty}^\infty \frac{\sin(rt)}{\sinh(t/2)}\,\mathrm{d} t = 2\pi\tanh(\pi r)$，精确算出

$$
k(0) = \frac{1}{4\pi}\int_{-\infty}^\infty r\tanh(\pi r)\, h(r)\,\mathrm{d} r.
$$
- **双曲类 $\gamma \neq I$**：因 $\Gamma$ 余紧且无挠，一切非单位元 $\gamma$ 皆为双曲元，可唯一写作本原双曲元幂次 $\gamma = \gamma_0^m$（$m\ge 1$），其中心化子恰为循环群 $\Gamma_\gamma = \langle \gamma_0\rangle$。在 $\mathrm{PSL}_2({\mathbb{R}})$ 内共轭使 $\gamma_0 z = N_0 z$（$N_0 = e^{\ell_0}$），从而 $\gamma z = N z$（$N = N_0^m = e^{\ell}$，$\ell = m\ell_0$），轨道基本域取极坐标环域 $\{z = \rho e^{i\theta} : 1 \le \rho < N_0,\ 0 < \theta < \pi\}$。此时 $u(z, Nz) = \frac{(N-1)^2}{4N\sin^2\theta} = \frac{\sinh^2(\ell/2)}{\sin^2\theta}$ 与 $\mathrm{d}\mu(z) = \frac{\mathrm{d}\rho}{\rho}\frac{\mathrm{d}\theta}{\sin^2\theta}$。先对 $\rho$ 积分得 $\ln N_0 = \ell_0$；再令 $t = \cot\theta$（$1/\sin^2\theta = 1+t^2$）并记 $v = \sinh^2(\ell/2)$：

$$
\begin{aligned}
\int_{\Gamma_\gamma\backslash\mathbb{H}} k\bigl(u(z, \gamma z)\bigr)\,\mathrm{d}\mu(z)
    &= \ell_0 \cdot 2\int_0^\infty k(v + vt^2)\,\mathrm{d} t \\
    &= \frac{\ell_0}{\sqrt{v}}\int_v^\infty \frac{k(w)}{\sqrt{w-v}}\,\mathrm{d} w
    = \frac{\ell_0\, q(v)}{\sinh(\ell/2)}
    = \frac{\ell_0\, g(m\ell_0)}{2\sinh(m\ell_0/2)}.
\end{aligned}
$$

汇总全部共轭类并由稠密性延拓至满足全纯衰减条件的 $h(r)$，即证 (13.25)。

*步骤 4（$\mathrm{PSL}_2({\mathbb{Z}})$ 的非紧截断修正）*：当商空间非紧时，$K(z,z)$ 在尖点处发散而不再可积。由定理 13.11 减去连续谱核 $K_{\mathrm{cont}}(z, w) \coloneqq \frac{1}{4\pi}\int_{-\infty}^\infty h(t) E(z, \frac{1}{2}+it) E(w, \frac{1}{2}-it)\,\mathrm{d} t$，并在截断基本域 $\mathcal{F}^Y = \{z\in\mathcal{F} : y \le Y\}$ 上对 $\int_{\mathcal{F}^Y} (K(z,z) - K_{\mathrm{cont}}(z,z))\,\mathrm{d}\mu(z)$ 取 $Y \to \infty$ 极限：抛物共轭类 $\sum_{n\neq 0} k(u(z, z+n))$ 产生的发散主项 $g(0)\ln Y$ 与 Maass–Selberg 关系给出的 $\int_{\mathcal{F}^Y} K_{\mathrm{cont}}(z,z)\,\mathrm{d}\mu$ 中的发散项 $g(0)\ln Y$ 精确抵消，余留的有限项即为 (13.26) 中的散射项 $-\frac{1}{4\pi}\int h\frac{\varphi'}{\varphi}$、椭圆轨道积分、常项 $\frac{1}{2}h(0)$ 与抛物项 $-g(0)\ln 2 - \frac{1}{2\pi}\int h\frac{\Gamma'}{\Gamma}(1+ir)\,\mathrm{d} r$。 $\blacksquare$

Selberg 迹公式立即导出谱计数与闭测地线计数的两项基本定理，并揭示其与第 2 章素数定理的精确镜像。

> [!IMPORTANT] 推论 13.17（双曲 Weyl 律与 Huber 素测地线定理）
> 1. **（双曲曲面 Weyl 律）** 对余紧无挠群 $\Gamma$，记特征值计数函数 $N_\Gamma(T) \coloneqq \#\{j \ge 0 : \lambda_j \le T\}$，则当 $T \to \infty$ 时有
>
> $$
> N_\Gamma(T) = \frac{\operatorname{Vol}(\Gamma\backslash\mathbb{H})}{4\pi}\, T + O_\Gamma\!\left(\frac{T^{1/2}}{\ln T}\right).
> $$
>
>   对非紧群 $\Gamma = \mathrm{PSL}_2({\mathbb{Z}})$，令 $M(R) \coloneqq -\frac{1}{4\pi}\int_{-R}^R \frac{\varphi'}{\varphi}(\frac{1}{2}+ir)\,\mathrm{d} r = \frac{1}{\pi}R\ln R + O(R)$，则尖点波谱计数满足
>
> $$
> N_{\mathrm{cusp}}(R) \coloneqq \#\{j \ge 1 : r_j \le R\}
>     = \frac{1}{12} R^2 - \frac{2}{\pi} R\ln R + O(R),
> $$
>
>   由此无条件证得 $\mathrm{SL}_2({\mathbb{Z}})$ 存在无穷多个独立的 Maass 尖点波。
> 2. **（Selberg $\zeta$ 函数与 Huber 素测地线定理）** 定义 **Selberg $\zeta$ 函数**
>
> $$
> Z_\Gamma(s) \coloneqq \prod_{\{\gamma_0\}_{\mathrm{prim}}} \prod_{k=0}^\infty \bigl(1 - N(\gamma_0)^{-(s+k)}\bigr) \qquad (\operatorname{Re}(s) > 1).
> $$
>
>   对余紧无挠群，固定 $a>1$，先取 $\operatorname{Re}s>1$。将测试函数 $h(r) = \frac{1}{r^2 + (s-1/2)^2} - \frac{1}{r^2 + (a-1/2)^2}$ 代入 (13.25) 可证 $Z_\Gamma(s)$ 延拓为整函数，常数特征函数给出 $s=1$ 的单零点，此外的非平凡谱零点为 $s = \frac{1}{2} \pm ir_j$（$j\ge1$；当 $\lambda_1 \ge \frac{1}{4}$ 时全部落在临界线 $\operatorname{Re}(s) = \frac{1}{2}$ 上）。记本原闭测地线计数函数 $\pi_\Gamma(X) \coloneqq \#\{\{\gamma_0\}_{\mathrm{prim}} : N(\gamma_0) \le X\}$，则成立 **素测地线定理**（Prime Geodesic Theorem）：
>
> $$
> \pi_\Gamma(X) = \operatorname{Li}(X) + \sum_{\frac{1}{2} < s_j < 1} \operatorname{Li}(X^{s_j}) + O_\Gamma\!\left(\frac{X^{3/4}}{\ln X}\right), \tag{13.27}
> $$
>
>   其中 $s_j \in (\frac{1}{2}, 1)$ 对应可能存在的例外特征值 $\lambda_j = s_j(1-s_j) < \frac{1}{4}$（对 $\mathrm{PSL}_2({\mathbb{Z}})$ 该项为空，且指数 $3/4$ 可借 Kuznetsov 迹公式进一步改进）。

**证明要点.** (1) 在 (13.25) 中取热核测试函数 $h_t(r) = e^{-t(1/4 + r^2)}$（$t \to 0^+$），则 $g_t(u) = \frac{e^{-t/4}}{\sqrt{4\pi t}} e^{-u^2/(4t)}$；因最短闭测地线长 $\ell_{\min} > 0$，双曲项呈 $O(t^{-1/2}e^{-\ell_{\min}^2/(4t)})$ 指数小，单位项渐近为 $\frac{\operatorname{Vol}(\Gamma\backslash\mathbb{H})}{4\pi t}$，经 Karamata Tauber 定理（或取平滑指示函数 $h(r)$ 截断）即得 Weyl 律主项。对 $\mathrm{PSL}_2({\mathbb{Z}})$，由 $\varphi(\tfrac12+ir)=\overline{\xi(1+2ir)}/\xi(1+2ir)$，散射项可通过 $\xi(1+2ir)$ 的辐角变化计算。结合 Stirling 公式与 $\arg\zeta(1+2iR)=O(\ln R)$ 得 $M(R)=\frac{1}{\pi}R\ln R+O(R)$。再用 $\frac{\Gamma'}{\Gamma}(1+ir) = \ln|r| + O(1)$，在 (13.26) 中分别贡献 $+\frac{1}{\pi}R\ln R$（左侧）与 $-\frac{1}{\pi}R\ln R$（右侧），移项即得 $-\frac{2}{\pi}R\ln R$ 修正项与 $\frac{1}{12}R^2$ 主项。

(2) 对数求导得 $\frac{Z'_\Gamma(s)}{Z_\Gamma(s)} = \sum_{\{\gamma_0\}}\sum_{m\ge 1} \frac{\ell(\gamma_0)}{1 - N(\gamma_0)^{-m}} N(\gamma_0)^{-ms} = \sum_{\{\gamma_0\}}\sum_{m\ge 1} \frac{\ell(\gamma_0)}{2\sinh(m\ell(\gamma_0)/2)} e^{-(s-1/2)m\ell(\gamma_0)}$，将此式除以 $2s-1$，再减去 $s=a$ 时的相应表达式，恰与 $g(u) = \frac{e^{-(s-1/2)|u|}}{2s-1}-\frac{e^{-(a-1/2)|u|}}{2a-1}$ 对应的双曲项吻合，故 $Z_\Gamma(s)$ 的谱零点精确由谱特征值 $s = \frac{1}{2}\pm ir_j$ 控制，且 $s=1$ 处因 $\lambda_0 = 0$（$r_0 = i/2$）有唯一一阶零点，贡献主项 $\operatorname{Li}(X)$；借 Perron 公式或平滑核截断并利用 Weyl 律控制非平凡零点密度，即导出 (13.27)（与第 2 章由 $\zeta(s)$ 显式公式导出 $\pi(x) \sim \operatorname{Li}(x)$ 完全对应）。 $\blacksquare$

#### 例 13.18（小素数 Kloosterman 和与 $\mathrm{PSL}_2({\mathbb{Z}})$ 最短双曲闭测地线）

(1) 直接计算小素数模的 $S(1,1;p) = \sum_{a=1}^{p-1}\cos\!\bigl(\frac{2\pi(a+\bar a)}{p}\bigr)$：对 $p = 3$，$1+\bar 1 = 2$ 与 $2+\bar 2 = 4 \equiv 1$ 给出 $S(1,1;3) = 2\cos(2\pi/3) = -1$（满足 $|-1| \le 2\sqrt{3} \approx 3.464$）；对 $p = 5$，诸 $a+\bar a \bmod 5$ 为 $2, 0, 0, 3$，给出 $S(1,1;5) = 2 + 2\cos(4\pi/5) = \frac{3-\sqrt{5}}{2} \approx 0.382$（满足 $\le 2\sqrt{5} \approx 4.472$）。
(2) 在 $\mathrm{PSL}_2({\mathbb{Z}})$ 中，非单位双曲元迹的最小绝对值为 $3$，代表元 $\gamma_0 = \begin{pmatrix}2 & 1\\ 1 & 1\end{pmatrix}$ 对应的本原闭测地线长度为 $\ell(\gamma_0) = 2\operatorname{arcosh}(3/2) = 2\ln\frac{3+\sqrt{5}}{2} \approx 1.9248$，范数 $N(\gamma_0) = \frac{7+3\sqrt{5}}{2} \approx 6.8541$（恰好与第 9 章黄金比例 $\varphi$ 的二次域单位 $\varphi^4$ 相连）。

> **注 13.19（Arthur–Selberg 迹公式与 Langlands 函子性鸟瞰）**：
将 $\mathrm{SL}_2({\mathbb{R}})$ 推广至一般数域 $F$ 上的约化代数群 $G$ 与第 10 章 Adèle 环 ${\mathbb{A}}_F$，设测试函数 $f \in C_c^\infty(G({\mathbb{A}}_F))$，右卷积算子 $(K_f\psi)(x) = \int_{G({\mathbb{A}}_F)}\psi(xy)f(y)\,\mathrm{d} y$ 在自守函数空间 $L^2(G(F)\backslash G({\mathbb{A}}_F))$ 上对应自守核 $K_f(x, y) = \sum_{\gamma \in G(F)} f(x^{-1}\gamma y)$。当商空间 $G(F)\backslash G({\mathbb{A}}_F)$ 紧致（各向异性群）时，**Arthur–Selberg 迹公式**具有极为凝练的对称形式：

$$
\sum_{\pi} m_\pi \operatorname{Tr}\bigl(\pi(f)\bigr)
  = \sum_{\{\gamma\} \subset G(F)} \operatorname{Vol}\bigl(G_\gamma(F)\backslash G_\gamma({\mathbb{A}}_F)\bigr)\, O_\gamma(f), \tag{13.28}
$$

其中左侧遍历不可约自守表示 $\pi$（重数 $m_\pi$），右侧为全体有理共轭类的整体 **轨道积分**（orbital integral）$O_\gamma(f) \coloneqq \int_{G_\gamma({\mathbb{A}}_F)\backslash G({\mathbb{A}}_F)} f(g^{-1}\gamma g)\,\mathrm{d} g$。在非紧情形下，Arthur 通过尖点截断核 $K_f^T(x,x)$ 引入加权轨道积分与交织算子项，建立了对任意约化群成立的不变迹公式。

迹公式驱动 **Langlands 函子性猜想**（第 3 章）的核心机制如下图所示：给定 $L$-群同态 ${}^L H \to {}^L G$，若能构造局部测试函数转移 $f_v \mapsto f_v^H$ 使得全部局域素位上的轨道积分（及其内窥稳定化版本，核心障碍即 Ngô 证明的基本引理）满足 $O_\gamma(f_v) \leftrightarrow O_{\gamma_H}(f_v^H)$，则 (13.28) 的几何侧匹配给出谱侧分布之间的恒等式。在能进一步分离所需谱项并控制重数的情形，可由此证明自守表示的函子转移 $\pi_H \mapsto \pi_G$（经典范例包括四元数体 $D^\times$ 与 $\mathrm{GL}_2$ 间的 Jacquet–Langlands 对应、循环基变换以及 Arthur 对经典群自守谱的分类）。

![矢量示意图](./figures/tikz-7fcd5685c6.svg)

> [!WARNING] 圆法与自守谱论中的四类常见误区
> 1. **误以为圆法可直接解决二素数 Goldbach 猜想**：对 $s=2$，次弧积分满足 $\int_{\mathfrak{m}}|S(\alpha)|^2\,\mathrm{d}\alpha \le \int_0^1|S(\alpha)|^2\,\mathrm{d}\alpha \asymp N\ln N$，已高于主弧量级 $N$；缺少第三个因子 $S(\alpha)$ 来借 $\sup_{\mathfrak{m}}|S(\alpha)|$ 抽取节余，这一解析障碍与第 12 章筛法的奇偶问题本质同源。
> 2. **忽略奇异级数的局部阻塞**：主弧形式积分得到正的奇异积分 $\mathfrak{I} > 0$ 并不保证方程有解，必须检验每个素数 $p$ 处的局部密度 $\chi_p(N) > 0$（如偶数时 $\mathfrak{S}_3(N)=0$，或 $N\equiv 7\pmod 8$ 对三平方和无解）。
> 3. **误将 Eisenstein 级数 $E(z, \frac{1}{2}+it)$ 当作 $L^2(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})$ 中的元素**：由 (13.17) 知其在尖点处零次项为 $y^{1/2+it} + \varphi(\frac{1}{2}+it)y^{1/2-it}$，关于测度 $y^{-2}\,\mathrm{d} y$ 在 $t\ne0$ 时不可平方可积，仅作为连续谱广义特征函数以波包积分形式参与谱展开。例外的 $t=0$ 由函数方程知 $E(z,1/2)=0$。
> 4. **对非紧模曲面直接套用紧曲面 Selberg 迹公式**：若忽略 $\mathrm{PSL}_2({\mathbb{Z}})\backslash\mathbb{H}$ 的尖点散射项 $-\frac{1}{4\pi}\int h\frac{\varphi'}{\varphi}$ 与抛物修正项，将丢失 Weyl 律中的 $-\frac{2}{\pi}R\ln R$ 次主项并错失 $\zeta(s)$ 零点与散射共振的内在联系。

## 13.4 数值实验：圆法尖峰、奇异级数与 Kloosterman 统计

本节以自包含 Python 数值实验直观测验本章三条主线：(1) 三素数指数和 $|S(\alpha)|^3$ 在主弧有理点 $0, 1/2, 1/3, 2/3$ 处的尖峰高度与次弧压制比；(2) 用快速 Fourier 卷积数值计算三项与两项的 von Mangoldt 加权表示数，将样本值与三素数定理的主项、Goldbach 猜想的预测主项比较；(3) 计算全部素数 $p \le 500$ 的 Kloosterman 和 $S(1,1;p)$，检验 Weil 界，对照水平 Sato–Tate 猜想预测的半圆矩（$\mathbb{E}[x_p^2]\to 1,\ \mathbb{E}[x_p^4]\to 2$）。

### Python (`NumPy`)：圆法主弧尖峰、奇异级数收敛与 Kloosterman 分布

```python
import math
import numpy as np

# (1) Build von Mangoldt weights Lambda(n) up to Nmax
def mangoldt_array(n_max):
    lam = np.zeros(n_max + 1, dtype=np.float64)
    is_p = np.ones(n_max + 1, dtype=bool)
    is_p[:2] = False
    for p in range(2, n_max + 1):
        if is_p[p]:
            is_p[p * p : n_max + 1 : p] = False
            lp = math.log(p)
            pk = p
            while pk <= n_max:
                lam[pk] = lp
                pk *= p
    return lam, np.flatnonzero(is_p)

lam, primes = mangoldt_array(4000)

# (2) Peak structure of cubed |S(alpha)| on [0, 1] at major vs minor arcs
N_scan = 2000
n_idx = np.arange(1, N_scan + 1, dtype=np.float64)
w = lam[1 : N_scan + 1]
psi_N = float(w.sum())

def eval_S(alpha):
    phases = np.exp(2j * np.pi * alpha * n_idx)
    return complex(np.dot(w, phases))

major_pts = [(0, 1), (1, 2), (1, 3), (2, 3), (1, 4), (1, 5)]
print("=== Major-arc peaks of |S(a/q)| vs |mu(q)|/phi(q)*psi(N) ===")
for a, q in major_pts:
    val = abs(eval_S(a / q))
    phi_q = sum(1 for k in range(1, q + 1) if math.gcd(k, q) == 1)
    mu_abs = 0 if q == 4 else 1
    pred = (mu_abs / phi_q) * psi_N
    print(f"  a/q={a}/{q}: |S|={val:7.1f} (pred={pred:7.1f}), |S|^3={val**3:10.3e}")

# Verify minor-arc suppression away from small-denominator rationals
grid = np.linspace(0.0, 1.0, 2001, endpoint=False)
def is_near_small_rat(x, q_max=6, tol=0.015):
    for q in range(1, q_max + 1):
        if abs(x * q - round(x * q)) <= tol * q:
            return True
    return False

minor_vals = [abs(eval_S(x)) for x in grid if not is_near_small_rat(x)]
max_minor = max(minor_vals)
assert max_minor < 0.25 * psi_N
print(f"Minor-arc max |S| = {max_minor:.1f} vs peak |S(0)| = {psi_N:.1f}, "
      f"cube ratio = {(max_minor / psi_N)**3:.4e}")

# (3) Three-primes and Goldbach singular series vs exact FFT representation counts
def singular_series_3(N, p_list):
    if N % 2 == 0:
        return 0.0
    prod = 2.0
    for p in p_list:
        if p == 2:
            continue
        if N % p == 0:
            prod *= 1.0 - 1.0 / ((p - 1) ** 2)
        else:
            prod *= 1.0 + 1.0 / ((p - 1) ** 3)
    return prod

def singular_series_2(N, p_list):
    if N % 2 == 1:
        return 0.0
    prod = 2.0
    for p in p_list:
        if p == 2:
            continue
        if N % p == 0:
            prod *= 1.0 + 1.0 / (p - 1)
        else:
            prod *= 1.0 - 1.0 / ((p - 1) ** 2)
    return prod

fft_len = 1 << 14
F = np.fft.rfft(lam, n=fft_len)
r3_exact = np.fft.irfft(F ** 3, n=fft_len)
r2_exact = np.fft.irfft(F ** 2, n=fft_len)

print("=== Three-primes r3(N) / (0.5 * S3(N) * N^2) ===")
for N in (501, 1005, 2001, 3001, 3999):
    s3 = singular_series_3(N, primes)
    asymp = 0.5 * s3 * (N ** 2)
    ratio = r3_exact[N] / asymp
    assert 0.85 < ratio < 1.15
    print(f"  N={N:4d}: r3={r3_exact[N]:11.1f}, main={asymp:11.1f}, ratio={ratio:.4f}")

print("=== Goldbach r2(N) / (S2(N) * N) ===")
for N in (1000, 2000, 3000, 3990):
    s2 = singular_series_2(N, primes)
    asymp = s2 * N
    ratio = r2_exact[N] / asymp
    assert 0.85 < ratio < 1.15
    print(f"  N={N:4d}: r2={r2_exact[N]:8.1f}, main={asymp:8.1f}, ratio={ratio:.4f}")

# (4) Kloosterman sums S(1, 1; p) for primes p <= 500: Weil bound and Sato-Tate moments
p_kloo = [int(p) for p in primes if 2 <= p <= 500]
x_vals = []
for p in p_kloo:
    a = np.arange(1, p, dtype=np.int64)
    ainv = np.array([pow(int(t), p - 2, p) for t in a], dtype=np.int64)
    s_val = float(np.sum(np.cos(2.0 * np.pi * ((a + ainv) % p) / p)))
    bound = 2.0 * math.sqrt(p)
    assert abs(s_val) <= bound + 1e-9
    x_vals.append(s_val / math.sqrt(p))

x_arr = np.array(x_vals)
m2 = float(np.mean(x_arr ** 2))
m4 = float(np.mean(x_arr ** 4))
assert 0.8 < m2 < 1.2 and 1.4 < m4 < 2.6
print(f"Kloosterman p<=500 ({len(p_kloo)} primes): max|S|/(2sqrt(p))="
      f"{np.max(np.abs(x_arr))/2:.4f}, E[x^2]={m2:.3f} (ST 1.0), E[x^4]={m4:.3f} (ST 2.0)")
```

> [!NOTE] 多维视角与跨卷贯通：从 Fourier 调和分析到 Langlands 谱几何
> 1. **解析数论内部闭环**：第 2 章的素数定理与 $\zeta$ 显式公式在本章镜像为 Huber 素测地线定理与 Selberg 迹公式；第 3 章全纯模形式经由 Maass 尖点波与 Eisenstein 级数升格为完整 $L^2(\Gamma\backslash\mathbb{H})$ 谱论；第 8、10 章的 Hasse–Minkowski 与 Adèle 局部–整体框架分别在圆法奇异级数 $\mathfrak{I}\prod_p \chi_p$ 与 Arthur–Selberg 迹公式中实现解析化；第 11、12 章的 Siegel–Walfisz 定理与 I/II 型双线性指数和直接支撑 Vinogradov 三素数定理的主次弧收口。
> 2. **跨卷分析与几何支撑**：本章自始至终调用卷三第 9、12、21 章的 Fourier/Poisson 求和、紧自伴算子谱理论与散射共振框架，以及卷五第 5、13、17 章的双曲几何、闭测地线与 Laplace–Beltrami 算子理论，并为后续第 14–16 章的算术几何、模性定理与 Shimura 簇迹公式铺平道路。

## 本章习题

1. **13.1** **[基础]**  计算三素数奇异级数 $\mathfrak{S}_3(N) = \sum_{q=1}^\infty \frac{\mu(q)}{\varphi(q)^3} c_q(N)$ 的 Euler 乘积形式 (13.9)，验证当 $N$ 为偶数时 $\mathfrak{S}_3(N) = 0$，并证明存在绝对常数 $c_0 > 1$ 使对一切奇数 $N \ge 1$ 均有 $\mathfrak{S}_3(N) \ge c_0$。
2. **13.2** **[基础]**  独立证明二次指数和 $S_2(\alpha) \coloneqq \sum_{n=1}^N e(\alpha n^2)$ 的 Weyl 一次微分估计：先证明 $|S_2(\alpha)|^2 \le N + 2\sum_{h=1}^{N-1} \min\!\bigl(N, \frac{1}{2\|2h\alpha\|}\bigr)$，再结合有理逼近 $|\alpha - a/q| \le q^{-2}$（$\gcd(a,q)=1$）导出 $|S_2(\alpha)| \ll \bigl(N q^{-1/2} + N^{1/2} + q^{1/2}\bigr)(\ln(2q))^{1/2}$。
3. **13.3** **[进阶]**  证明 Kloosterman 和 $S(m,n;c)$ 的两项代数恒等式：(1) 若 $\gcd(m,c)=1$，则 $S(m,n;c) = S(mn,1;c) = S(1,mn;c)$；(2) 若 $c = c_1 c_2$ 且 $\gcd(c_1, c_2) = 1$，证明扭曲乘法性 $S(m, n; c_1 c_2) = S(m\bar c_2, n\bar c_2; c_1)\, S(m\bar c_1, n\bar c_1; c_2)$（其中 $c_2\bar c_2 \equiv 1\pmod{c_1}$，$c_1\bar c_1 \equiv 1\pmod{c_2}$），并据此将合数模的 Weil 界 (13.22) 归约到素数幂模情形。
4. **13.4** **[进阶]**  以紧商环面 ${\mathbb{Z}}\backslash{\mathbb{R}}$ 上的经典 Poisson 求和公式 $\sum_{n\in{\mathbb{Z}}} \hat g(2\pi n) = \sum_{m\in{\mathbb{Z}}} g(m)$ 为参照，将卷积核 $K(x,y) = \sum_{m\in{\mathbb{Z}}} g(x-y-m)$ 视作平移不变 Laplacian $-\frac{\mathrm{d}^2}{\mathrm{d} x^2}$ 的谱算子核，逐项对照论证定理 13.16 的 Selberg 迹公式恰是非交换群 $\mathrm{SL}_2({\mathbb{R}})$ 上的非交换 Poisson 求和公式（明确谱特征值、Plancherel 单位项与闭测地线轨道项的一一对应）。
5. **13.5** **[挑战]**  给出 Hua 引理 (13.5) 在二次情形 $k = 2$ 的完整自包含证明：设 $S_2(\alpha) = \sum_{n=1}^N e(\alpha n^2)$，利用 Parseval 恒等式将 $\int_0^1 |S_2(\alpha)|^4\,\mathrm{d}\alpha$ 化为丢番图方程 $n_1^2 + n_2^2 = n_3^2 + n_4^2$（$1\le n_i\le N$）的解数，结合因式分解 $(n_1-n_3)(n_1+n_3) = (n_4-n_2)(n_4+n_2)$、次乘性 $\tau(uv)\le\tau(u)\tau(v)$ 与除数均值估计 $\sum_{m\le M}\tau(m) \ll M\ln M$，证得 $\int_0^1 |S_2(\alpha)|^4\,\mathrm{d}\alpha \ll N^2 (\ln N)^2 \ll_\varepsilon N^{2+\varepsilon}$。
6. **13.6** **[编程]**  编写自包含 Python（`NumPy`/`SciPy`）程序：数值计算全部素数 $p \le 200$（并扩展至 $p \le 500$）的 Kloosterman 和 $S(1,1;p)$，检验 Weil 界 $|S(1,1;p)| \le 2\sqrt{p}$，计算归一化角度 $\theta_p \coloneqq \arccos\!\bigl(S(1,1;p)/(2\sqrt{p})\bigr) \in [0, \pi]$，将其在 $[0,\pi]$ 上等分 $6$ 格的分箱频率与 Sato–Tate 密度 $f_{\mathrm{ST}}(\theta) = \frac{2}{\pi}\sin^2\theta$ 的精确区间积分概率及双侧 Kolmogorov–Smirnov 统计量进行定量比对。
