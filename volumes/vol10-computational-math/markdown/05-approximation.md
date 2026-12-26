# 第 5 章 多项式、有理逼近、样条与数值求积

> [!TIP] 等距插值发散与解析域对逼近率的决定作用
> 考虑在 $[-1,1]$ 上处处无穷次可微的 Runge 函数 $f(x)=\frac{1}{1+25x^2}$。若在 $[-1,1]$ 上取 $n+1$ 个等距节点构造 $n$ 次插值多项式，当 $n$ 从 $10$ 增至 $40$ 时，区间两端的最大误差非但不趋于零，反而从 $1.92$ 增至 $10^5$ 以上。尽管 Weierstrass 定理保证连续函数可被多项式任意一致逼近，提高等距插值次数仍可能导致指数级发散。
>
> 其原因在于复平面奇点与节点分布的几何交互：$f(x)$ 在复平面上存在共轭极点 $\pm i/5$，紧贴实轴。将节点改为按余弦聚集于端点的 Chebyshev 网格后，插值误差即以几何速度衰减；而若改用有理函数逼近，仅 $2$ 次分母便可将极点精确吸收，误差降至机器精度。相对地，对于在原点存在尖角奇性的 $|x|$，任何 $n$ 次多项式的最佳一致误差均受限于 $O(n^{-1})$，有理逼近却能凭借极点向尖点指数聚集实现根指数收敛 $O(e^{-\pi\sqrt{n}})$。本章围绕三条主线建立函数逼近与数值积分的现代理论：
>
> 1. **极小极大、插值与有理逼近**：证明 Chebyshev 首一多项式的极小极大性质、等振荡定理与 Bernstein 椭圆几何收敛率，揭示 Lebesgue 常数对插值算子范数的控制，并引入 Padé 与 AAA 重心有理逼近；
> 2. **正交多项式与高阶求积**：从三项递推与 Jacobi 矩阵出发，完整证明 Gauss 求积的 $2n-1$ 阶代数精度、权重正性与 Golub–Welsch 特征值算法，并与基于快速余弦变换的 Clenshaw–Curtis 求积对照；
> 3. **样条与变分最优性**：构造自然三次样条与紧支 B-样条基，证明自然三次样条在二阶 Sobolev 空间 $H^2$ 中唯一极小化弯曲能量的 Holladay 变分定理。

## 5.1 Chebyshev 等振荡、Lebesgue 常数与有理逼近

设 $\mathcal{P}_n$ 为次数不超过 $n$ 的实系数代数多项式空间，在连续函数空间 $C([-1,1])$ 上赋予一致范数 $\|f\|_\infty \coloneqq \max_{x\in[-1,1]}|f(x)|$。函数逼近论的出发点是刻画最佳一致逼近的存在性、唯一性与可构造替代。

> [!NOTE] 定义 5.1（最佳一致逼近、连续模与 Chebyshev 多项式）
> 设 $f\in C([-1,1])$，定义如下基本对象：
>
> 1. $f$ 的 $n$ 次**最佳一致逼近误差**为 $E_n(f) \coloneqq \inf_{p\in\mathcal{P}_n}\|f-p\|_\infty$；达到下确界的多项式 $p^*\in\mathcal{P}_n$ 称为 $f$ 的 $n$ 次最佳一致逼近。
> 2. $f$ 的**连续模**（modulus of continuity）定义为
>
> $$
> \omega_f(\delta) \coloneqq \sup\bigl\{|f(x)-f(y)| : x,y\in[-1,1],\ |x-y|\le\delta\bigr\},\qquad \delta>0.
> $$
> 3. 对 $n\in{\mathbb{N}}$，第一类 **Chebyshev 多项式** $T_n\in\mathcal{P}_n$ 定义为
>
> $$
> T_n(x) \coloneqq \cos(n\theta),\qquad x=\cos\theta\in[-1,1]. \tag{5.1}
> $$
>
>   由积化和差恒等式 $\cos((n+1)\theta)+\cos((n-1)\theta)=2\cos\theta\cos(n\theta)$，$T_n$ 满足三项递推 $T_0(x)=1$、$T_1(x)=x$ 与
>
> $$
> T_{n+1}(x) = 2x\,T_n(x) - T_{n-1}(x),\qquad n\ge 1.
> $$
>
>   区间 $[-1,1]$ 上含端点的 $n+1$ 个极值点 $x_j \coloneqq \cos(j\pi/n)$（$j=0,1,\dots,n$）称为第二类 **Chebyshev 节点**。

对任意 $f\in C([0,1])$，记二项随机变量 $K\sim\mathrm{Bin}(n,x)$，其期望 $B_n f(x) \coloneqq \mathbb{E}[f(K/n)] = \sum_{k=0}^n f(k/n)\binom{n}{k}x^k(1-x)^{n-k}$ 称为 **Bernstein 多项式**。将事件按 $|K/n-x|\le\delta$ 及其补集分解，并利用方差 $\operatorname{Var}(K/n)=\frac{x(1-x)}{n}\le\frac{1}{4n}$ 与 Chebyshev 不等式，可得定量 Weierstrass 界

$$
\|B_n f - f\|_\infty \le \omega_f(\delta) + \frac{\|f\|_\infty}{2n\delta^2}.
$$

先取小 $\delta>0$ 使 $\omega_f(\delta)$ 任意小，再令 $n\to\infty$，即以构造性概率论证证明多项式在 $C([0,1])$ 中稠密（Weierstrass 逼近定理）。然而 Bernstein 算子收敛极慢（即使对光滑函数也仅达 $O(n^{-1})$）；欲逼近理论极限 $E_n(f)$，必须借助 Chebyshev 多项式的极小极大结构。

> [!IMPORTANT] 定理 5.2（Chebyshev 首一多项式极小极大定理）
> 对任意整数 $n\ge 1$，记 $\widetilde{\mathcal{P}}_n \coloneqq \{x^n + q(x) : q\in\mathcal{P}_{n-1}\}$ 为所有 $n$ 次**首一多项式**（monic polynomial）的集合。则对一切 $p\in\widetilde{\mathcal{P}}_n$ 恒有
>
> $$
> \|p\|_\infty = \max_{x\in[-1,1]} |p(x)| \ge 2^{1-n}, \tag{5.2}
> $$
>
> 且等号当且仅当 $p(x) = \widetilde{T}_n(x) \coloneqq 2^{1-n} T_n(x)$ 时成立。

**证明.** 由三项递推 $T_{k+1}=2xT_k - T_{k-1}$ 归纳可知，当 $n\ge 1$ 时 $T_n(x)$ 的首项为 $2^{n-1}x^n$，故 $\widetilde{T}_n = 2^{1-n}T_n\in\widetilde{\mathcal{P}}_n$。在 $n+1$ 个 Chebyshev 极值点 $x_j=\cos(j\pi/n)$（$j=0,1,\dots,n$，满足 $1=x_0>x_1>\dots>x_n=-1$）处有

$$
\widetilde{T}_n(x_j) = 2^{1-n}\cos(j\pi) = (-1)^j 2^{1-n},
$$

且对一切 $x\in[-1,1]$ 有 $|\widetilde{T}_n(x)|\le 2^{1-n}$，故 $\|\widetilde{T}_n\|_\infty = 2^{1-n}$。

现设某 $p\in\widetilde{\mathcal{P}}_n$ 满足 $\|p\|_\infty \le 2^{1-n}$ 且 $p\not\equiv \widetilde{T}_n$。构造差多项式 $r(x) \coloneqq \widetilde{T}_n(x) - p(x)$，因两者首项 $x^n$ 精确抵消，故 $r\in\mathcal{P}_{n-1}$ 非零。先假定严格不等式 $\|p\|_\infty < 2^{1-n}$：则在每个 $x_j$ 上，$r(x_j)$ 与 $(-1)^j$ 同号，故 $r$ 在 $n$ 个开区间 $(x_{j+1},x_j)$（$j=0,\dots,n-1$）内各至少有一个实根，合计至少 $n$ 个互异实根，与 $\deg r\le n-1$ 矛盾。由此证得 (5.2)。

再证唯一性：若 $\|p\|_\infty = 2^{1-n}$，则在每个 $x_j$ 处有 $(-1)^j r(x_j) \ge 0$。若 $r$ 在内部节点 $x_j$（$1\le j\le n-1$）处取零，由于 $p(x)$ 与 $\widetilde{T}_n(x)$ 在该点同取局部极值 $\pm 2^{1-n}$，必有 $p'(x_j)=\widetilde{T}_n'(x_j)=0$，即 $x_j$ 至少是 $r$ 的二重根。考察 $n$ 个闭区间 $[x_{j+1},x_j]$。每个区间或者有端点为根，或者两端异号、内部有根。共享端点若为根，其重数至少为二，足以在相邻区间各计一次。于是 $r$ 按重数计至少有 $n$ 个根，与 $\deg r\le n-1$ 矛盾。 $\blacksquare$

这一“交错极值计数根”的思想可以直接推广为一般连续函数最佳一致逼近的充要刻画。

> [!IMPORTANT] 定理 5.3（Chebyshev 等振荡定理）
> 设 $f\in C([-1,1])$，$n\in{\mathbb{N}}$。多项式 $p^*\in\mathcal{P}_n$ 是 $f$ 在 $\mathcal{P}_n$ 中的最佳一致逼近，当且仅当误差函数 $e(x)\coloneqq f(x)-p^*(x)$ 在 $[-1,1]$ 上至少存在 $n+2$ 个**等振荡点** $-1\le t_0 < t_1 < \dots < t_{n+1}\le 1$，满足
>
> $$
> e(t_j) = \sigma (-1)^j \|e\|_\infty,\qquad j=0,1,\dots,n+1, \tag{5.3}
> $$
>
> 其中符号 $\sigma\in\{+1,-1\}$ 与 $j$ 无关。此外，最佳一致逼近 $p^*\in\mathcal{P}_n$ 存在且唯一。

**证明.** 存在性由有限维空间闭球紧性直接保证：$\mathcal{P}_n$ 中满足 $\|p\|_\infty \le 2\|f\|_\infty$ 的子集紧致，连续泛函 $p\mapsto\|f-p\|_\infty$ 必在该紧集上达到最小值。

先证**充分性**：设 $p^*\in\mathcal{P}_n$ 使 $e=f-p^*$ 满足 (5.3)（若 $\|e\|_\infty=0$ 则显然最优）。反证设存在 $q\in\mathcal{P}_n$ 满足 $\|f-q\|_\infty < \|e\|_\infty$，记 $r\coloneqq q-p^* = e - (f-q)\in\mathcal{P}_n$。则在每个等振荡点 $t_j$ 上均有 $\sigma(-1)^j r(t_j) = \sigma(-1)^j e(t_j) - \sigma(-1)^j(f(t_j)-q(t_j)) \ge \|e\|_\infty - \|f-q\|_\infty > 0$。于是 $r$ 在 $n+1$ 个开区间 $(t_j,t_{j+1})$ 内各至少有一个根，与 $\deg r\le n$ 矛盾，故 $p^*$ 必为最佳逼近。

再证**必要性**（反证）：设 $p^*$ 最优且 $E\coloneqq\|e\|_\infty > 0$，但最大交错等振荡点列的长度 $m < n+2$。令 $A_+ \coloneqq \{x: e(x)=E\}$、$A_- \coloneqq \{x: e(x)=-E\}$，两组极值点为不交紧集，若均非空则间距为正，故从左到右可将极值点分成 $m$ 个符号交替的同号组，从而可取 $m-1$ 个分离点 $-1 < s_1 < s_2 < \dots < s_{m-1} < 1$（$m-1\le n$），满足在每段内 $e(x)$ 仅能触及 $+E$ 与 $-E$ 之一。令 $h(x) \coloneqq \pm \prod_{r=1}^{m-1}(x-s_r)\in\mathcal{P}_n$，调整首项符号使 $h$ 在每个极值点处与 $e$ 严格同号。由紧性，存在 $\eta>0$ 使在极值点邻域 $|e(x)|\ge E-\eta$ 上 $e(x)h(x)\ge c_0 > 0$。取充分小的 $\varepsilon>0$，则 $p^* + \varepsilon h\in\mathcal{P}_n$ 在极值点邻域上严格压低 $|e(x)-\varepsilon h(x)|$，而在其余区域 $|e(x)|+\varepsilon\|h\|_\infty < E$，于是 $\|f-(p^*+\varepsilon h)\|_\infty < E$，与 $p^*$ 最优矛盾。

最后证**唯一性**：设 $p^*, q\in\mathcal{P}_n$ 均为最佳一致逼近，误差同为 $E$（$E=0$ 时显然 $p^*=q$）。取中点多项式 $p_m \coloneqq \frac{1}{2}(p^*+q)\in\mathcal{P}_n$，由三角不等式 $\|f-p_m\|_\infty \le \frac{1}{2}\|f-p^*\|_\infty + \frac{1}{2}\|f-q\|_\infty = E$，故 $p_m$ 亦为最佳逼近。由已证必要性，$f-p_m$ 存在 $n+2$ 个等振荡点 $t_0<\dots<t_{n+1}$ 满足 $f(t_j)-p_m(t_j)=\pm E$。由于 $\frac{1}{2}\bigl(f(t_j)-p^*(t_j)\bigr) + \frac{1}{2}\bigl(f(t_j)-q(t_j)\bigr) = \pm E$ 且两项绝对值均不超过 $E$，两者必同等于 $\pm E$，从而 $(p^*-q)(t_j)=0$（$j=0,\dots,n+1$）。次数不超过 $n$ 的多项式 $p^*-q$ 有 $n+2$ 个互异零点，必恒为零，即 $q=p^*$。 $\blacksquare$

实际计算最佳逼近需用 Remez 迭代算法；但在绝大多数科学计算中，直接构造 Chebyshev 节点上的多项式插值几乎与最佳逼近无异。下面通过 Lebesgue 常数与第二类重心公式将插值误差定量化。

> [!NOTE] 定义 5.4（Lagrange 插值算子、Lebesgue 常数与重心公式）
> 给定 $[-1,1]$ 上 $n+1$ 个互异节点 $x_0,\dots,x_n$，定义**节点多项式** $\ell(x) \coloneqq \prod_{j=0}^n (x-x_j)$ 及第 $j$ 个 Lagrange 基多项式 $\ell_j(x) \coloneqq \prod_{k\neq j}\frac{x-x_k}{x_j-x_k} = \frac{\ell(x)}{\ell'(x_j)(x-x_j)}$。线性投影算子 $P_n: C([-1,1])\to\mathcal{P}_n$ 定义为 $(P_n f)(x) \coloneqq \sum_{j=0}^n f(x_j)\ell_j(x)$。
>
> 1. $P_n$ 在一致范数下的算子范数称为该节点集的 **Lebesgue 常数**：
>
> $$
> \Lambda_n \coloneqq \|P_n\|_{\infty\to\infty}
>     = \max_{x\in[-1,1]} \sum_{j=0}^n |\ell_j(x)|.
> $$
> 2. 定义**重心权** $w_j \coloneqq \frac{1}{\ell'(x_j)} = \prod_{k\neq j}(x_j-x_k)^{-1}$。因 $\sum_{j=0}^n \ell_j(x)\equiv 1$，将 $P_n f(x)=\ell(x)\sum_j \frac{w_j f_j}{x-x_j}$ 除以 $1=\ell(x)\sum_j \frac{w_j}{x-x_j}$，消去 $\ell(x)$ 得到**第二类重心插值公式**：
>
> $$
> (P_n f)(x)
>     = \frac{\sum_{j=0}^n \dfrac{w_j}{x-x_j}\,f(x_j)}{\sum_{j=0}^n \dfrac{w_j}{x-x_j}},
>     \qquad x\notin\{x_0,\dots,x_n\}, \tag{5.4}
> $$
>
>   且在节点处取极限值 $f(x_j)$。对第二类 Chebyshev 节点 $x_j=\cos(j\pi/n)$，重心权可消去公因子 $2^{n-1}/n$ 化简为极简闭式：$w_j = (-1)^j \delta_j$（其中 $\delta_0=\delta_n=\frac{1}{2}$，其余 $\delta_j=1$）。

重心公式 (5.4) 仅需 $O(n)$ 运算即可稳定求值，避免显式计算节点多项式带来的指数上下溢，并且即便 $w_j$ 存在舍入微扰也仍严格保持分母分子同步归一的插值性质。

> [!IMPORTANT] 命题 5.5（近最佳逼近不等式与插值余项）
> 对任意节点集 $\{x_j\}_{j=0}^n \subset [-1,1]$ 与 $f\in C([-1,1])$：
>
> 1. 插值误差受 Lebesgue 常数与最佳逼近误差控制：
>
> $$
> \|f - P_n f\|_\infty \le (1 + \Lambda_n)\, E_n(f). \tag{5.5}
> $$
> 2. 若 $f\in C^{n+1}([-1,1])$，则对任意 $x\in[-1,1]$ 存在 $\xi\in(-1,1)$ 使
>
> $$
> f(x) - (P_n f)(x) = \frac{f^{(n+1)}(\xi)}{(n+1)!}\,\ell(x).
> $$

**证明.** (1) 设 $p^*\in\mathcal{P}_n$ 为 $f$ 的最佳一致逼近，由 $P_n$ 在 $\mathcal{P}_n$ 上为恒等映射（$P_n p^* = p^*$）及三角不等式，

$$
\|f - P_n f\|_\infty
  \le \|f - p^*\|_\infty + \|P_n(p^* - f)\|_\infty
  \le (1 + \|P_n\|_{\infty\to\infty})\|f - p^*\|_\infty
  = (1+\Lambda_n)E_n(f).
$$

(2) 若 $x=x_j$ 结论平凡。否则固定 $x\notin\{x_0,\dots,x_n\}$，构造辅助函数 $g(t) \coloneqq f(t) - (P_n f)(t) - c\,\ell(t)$，选常数 $c = \frac{f(x)-(P_n f)(x)}{\ell(x)}$ 使 $g(x)=0$。于是 $g$ 在 $[-1,1]$ 上至少有 $n+2$ 个互异零点 $x_0,\dots,x_n,x$。反复应用 Rolle 定理 $n+1$ 次，存在 $\xi\in(-1,1)$ 使 $g^{(n+1)}(\xi) = f^{(n+1)}(\xi) - c\,(n+1)! = 0$，回代 $c$ 即证。 $\blacksquare$

不等式 (5.5) 阐明了节点选择的决定性意义：对等距节点，Lebesgue 常数随 $n$ 呈指数增长，渐近满足 $\Lambda_n^{\mathrm{equi}}\sim \frac{2^{n+1}}{e\,n\log n}$；而对第二类 Chebyshev 节点，$\Lambda_n^{\mathrm{Cheb}}\le \frac{2}{\pi}\log(n+1)+1$——即使取到 $n=1000$，因子 $1+\Lambda_n^{\mathrm{Cheb}}$ 仍不足 $7$。换言之，Chebyshev 插值几乎损失不到一个十进制有效数字就追平了理论最佳逼近。更进一步，若函数可解析延拓至复平面，则 Chebyshev 级数与插值呈现精确的几何收敛率。

> [!IMPORTANT] 定理 5.6（Bernstein 椭圆解析几何收敛定理）
> 对参数 $\rho>1$，定义复平面上的 **Bernstein 椭圆** $E_\rho$ 为圆周 $|z|=\rho$ 在 Joukowski 映射 $x=\frac{1}{2}(z+z^{-1})$ 下的像（焦点在 $\pm 1$，半长轴 $\frac{1}{2}(\rho+\rho^{-1})$，半短轴 $\frac{1}{2}(\rho-\rho^{-1})$）。设 $f:[-1,1]\to{\mathbb{R}}$ 可解析延拓至 $E_\rho$ 内部且满足 $|f(x)|\le M$，其 Chebyshev 级数为 $f(x)=\sum_{k=0}^\infty a_k T_k(x)$。则：
>
> 1. Chebyshev 系数呈几何衰减：$|a_0|\le M$，且对一切 $k\ge 1$ 有
>
> $$
> |a_k| \le 2M\rho^{-k}. \tag{5.6}
> $$
> 2. 截断投影 $f_n \coloneqq \sum_{k=0}^n a_k T_k$ 与 Chebyshev 插值 $p_n \coloneqq P_n^{\mathrm{Cheb}} f$ 分别满足
>
> $$
> \|f - f_n\|_\infty \le \frac{2M\rho^{-n}}{\rho - 1},
>     \qquad
>     \|f - p_n\|_\infty \le \frac{4M\rho^{-n}}{\rho - 1}. \tag{5.7}
> $$

**证明.** (1) 令 $x=\frac{1}{2}(z+z^{-1})$，将 $f$ 提升为圆环 $\rho^{-1}<|z|<\rho$ 上满足倒数对称性 $F(z^{-1}) = F(z)$ 的解析函数 $F(z) \coloneqq f\bigl(\frac{z+z^{-1}}{2}\bigr)$。当 $z=e^{i\theta}$ 在单位圆上时，它关于辐角 $\theta$ 为偶函数，且 $T_k(x)=\cos(k\theta)=\frac{1}{2}(z^k+z^{-k})$，故 $F$ 的 Laurent 展开为 $F(z) = a_0 + \frac{1}{2}\sum_{k=1}^\infty a_k(z^k+z^{-k})$。由 Cauchy 积分公式（卷三第 7 章），对任意 $1<r<\rho$ 将积分路径从单位圆连续形变至 $|z|=r$：

$$
a_k = \frac{1}{\pi i}\oint_{|z|=1} F(z) z^{-k-1}\,\mathrm{d} z
  = \frac{1}{\pi i}\oint_{|z|=r} F(z) z^{-k-1}\,\mathrm{d} z,\qquad k\ge 1.
$$

在 $|z|=r$ 上 $|F(z)|\le M$ 且弧长为 $2\pi r$，故 $|a_k|\le \frac{1}{\pi}\cdot M r^{-k-1}\cdot 2\pi r = 2Mr^{-k}$。令 $r\to\rho^-$ 即得 (5.6)（$k=0$ 时系数为 $\frac{1}{2\pi i}$，得 $|a_0|\le M$）。

(2) 对截断投影，由 $|T_k(x)|\le 1$ 直接求和：

$$
\|f - f_n\|_\infty \le \sum_{k=n+1}^\infty |a_k|
  \le 2M \sum_{k=n+1}^\infty \rho^{-k} = \frac{2M\rho^{-n}}{\rho - 1}.
$$

对第二类 Chebyshev 节点 $x_j=\cos(j\pi/n)$，三角混叠恒等式表明对任意 $k=2mn\pm r$（$0\le r\le n$）均有 $T_k(x_j)=T_r(x_j)$。于是插值多项式 $p_n = \sum_{r=0}^n c_r T_r$ 与 $f_n$ 的系数差完全由高阶项混叠产生：$c_r - a_r = \sum_{m=1}^\infty (a_{2mn-r}+a_{2mn+r})$（$1\le r\le n-1$），$c_0-a_0=\sum_{m=1}^\infty a_{2mn}$，$c_n-a_n=\sum_{m=1}^\infty a_{(2m+1)n}$。每个下标 $k\ge n+1$ 恰出现在某一个 $c_r - a_r$ 中一次，因此 $\|p_n - f_n\|_\infty \le \sum_{k=n+1}^\infty |a_k|$，再由三角不等式 $\|f - p_n\|_\infty \le \|f-f_n\|_\infty + \|p_n-f_n\|_\infty \le 2\sum_{k=n+1}^\infty |a_k| \le \frac{4M\rho^{-n}}{\rho-1}$。 $\blacksquare$

#### 例 5.7（经典反例：等距 Runge 发散与 $|x|$ 的多项式慢收敛）

上述理论量化了两类截然不同的逼近退化现象：

1. **Runge 现象**：$f(x)=\frac{1}{1+25x^2}$ 在 ${\mathbb{R}}$ 上 $C^\infty$，但在复平面有极点 $x=\pm \frac{i}{5}$。解半短轴方程 $\frac{1}{2}(\rho-\rho^{-1})=\frac{1}{5}$ 得最大解析 Bernstein 椭圆参数 $\rho = \frac{1+\sqrt{26}}{5}\approx 1.2198$。因此 Chebyshev 插值以约 $1.22^{-n}$ 几何收敛（$n=40$ 时误差已降至 $3.4\times 10^{-4}$）。反观等距节点，其势函数等值线穿过了复平面矩形内距实轴约 $0.5255$ 的区域，极点 $\pm 0.2i$ 位于该区域深处，导致等距插值误差在端点附近按指数放大并最终发散。
2. **非光滑函数 $|x|$**：奇点 $x=0$ 直接落在逼近区间 $[-1,1]$ 内部，故不存在任何 $\rho>1$ 的解析 Bernstein 椭圆。其 Chebyshev 级数 $|x|=\frac{2}{\pi} + \frac{4}{\pi}\sum_{m=1}^\infty \frac{(-1)^{m+1}}{4m^2-1}T_{2m}(x)$ 的系数仅按 $O(m^{-2})$ 代数衰减，截断可得 $E_n(|x|)=O(n^{-1})$。更强的 Bernstein 定理给出 $E_n(|x|)\sim \frac{\beta}{n}$（$\beta\approx 0.28017$），增加千倍次数也仅多获三位精度。

多项式对近实轴极点与区间内奇点的无力，自然引出允许分母零点（极点）自由配置的有理函数空间 $\mathcal{R}_{m,k} \coloneqq \{P/Q : P\in\mathcal{P}_m,\ Q\in\mathcal{P}_k,\ Q\not\equiv 0\}$。

> [!NOTE] 定义 5.8（Padé 逼近与 AAA 重心有理逼近）
> 设目标函数为 $f$：
>
> 1. **Padé 逼近**：给定 $f$ 在原点的幂级数 $\sum_{j=0}^\infty c_j x^j$，$(m,k)$ 型 Padé 逼近 $R_{m,k}=P/Q\in\mathcal{R}_{m,k}$ 由线性化条件 $Q(x)f(x)-P(x)=O(x^{m+k+1})$（$Q(0)=1$）确定，前提是归一化方程组相容（例如 $f(x)=x$ 的 $(0,1)$ 型不满足这一条件）。它仅利用原点局部导数信息，在原点的 Taylor 意义下阶数最优，但易在远离原点处失真。
> 2. **AAA 算法**（Adaptive Antoulas–Anderson）：给定样本集 $Z\subset{\mathbb{C}}$ 及函数值 $F=f(Z)$，以**重心有理形式**表示逼近函数
>
> $$
> r(x) = \frac{N(x)}{D(x)}
>     = \frac{\sum_{j=1}^m \dfrac{w_j f_j}{x - z_j}}{\sum_{j=1}^m \dfrac{w_j}{x - z_j}}, \tag{5.8}
> $$
>
>   其中 $\{z_1,\dots,z_m\}\subset Z$ 为动态选出的**支撑点**，$f_j=f(z_j)$，权重向量 $w=(w_1,\dots,w_m)^T$ 满足 $\|w\|_2=1$。每一步采用贪心策略：先将当前残差 $|f(x)-r(x)|$ 最大的样本点加入支撑点集；再对剩余测试点集 $Z^{(m)}\coloneqq Z\setminus\{z_1,\dots,z_m\}$ 构造 **Loewner 矩阵**
>
> $$
> L_{ij} \coloneqq \frac{f(x_i) - f_j}{x_i - z_j},\qquad x_i\in Z^{(m)},\ j=1,\dots,m,
> $$
>
>   解线性化最小二乘 $\min_{\|w\|_2=1}\|Lw\|_2$（取 $L$ 的最小右奇异向量），直至最大残差低于设定阈值。

由于式 (5.8) 对任意非零权向量 $w$ 自动满足 $r(z_j)=f_j$（只要 $w_j\neq 0$），且 $(Lw)_i = f(x_i)D(x_i)-N(x_i)$，最小化 $\|Lw\|_2$ 以一次 SVD 便完成了非线性有理拟合的核心步骤。相比多项式对 $|x|$ 的 $O(n^{-1})$ 慢代数收敛，Newman 证明了有理逼近可实现根指数收敛。Stahl 进一步证明，$[-1,1]$ 上 $|x|$ 的最佳 $(n,n)$ 型有理逼近误差渐近等于 $8e^{-\pi\sqrt n}$。AAA 常能自适应地将极点聚集到尖点附近，但不保证得到最佳一致逼近。

> [!WARNING] 重心极限求值与有理逼近的 Froissart 伪极点
> 实现重心插值 (5.4) 或 AAA 公式 (5.8) 时存在两大经典陷阱：
>
> 1. **支撑点除零**：当求值点 $x$ 恰与某个节点 $z_j$ 重合时，分子分母均出现 $\infty$ 导致 `NaN`；必须在代码中显式检测 $|x-z_j|\le 10^{-15}$ 并直接返回精确极限值 $f_j$。
> 2. **Froissart 双重奇点（伪极点）**：当有理次数过高、样本含噪或选取的次数不合适时，逼近函数可能在样本间隙产生一对间距极小（如 $10^{-12}$）、留数极小的伪极点与零点。它们在离散样本集 $Z$ 上几乎不可见，却会在更细的独立检验网格上引发局部尖峰误差。因此工程上必须在独立密网格上检验误差，并在确认伪极点后移去其附近的支撑点并重算权重。

## 5.2 正交多项式、Golub–Welsch 与数值求积

数值计算带权定积分 $I(f) \coloneqq \int_a^b f(x)w(x)\,\mathrm{d} x$（其中权函数 $w(x)>0$ 几乎处处成立且各阶矩 $\mu_k \coloneqq \int_a^b x^k w(x)\,\mathrm{d} x$ 有限）时，高阶等距 Newton–Cotes 公式可能出现负权重，且对某些函数会发散（常权闭型公式用 $8$ 个等分子区间时即出现负权重）。要同时实现最高代数精度、全部正权重与数值稳定，核心工具正是加权正交多项式。

> [!NOTE] 定义 5.9（正交多项式族与 Jacobi 三对角矩阵）
> 在区间 $[a,b]$ 上定义加权内积 $\langle f,g\rangle_w \coloneqq \int_a^b f(x)g(x)w(x)\,\mathrm{d} x$。对单项式基 $1,x,x^2,\dots$ 执行 Gram–Schmidt 正交归一化（规定首项系数为正），得到唯一一列**正交归一多项式** $\{p_k\}_{k=0}^\infty$，满足 $\deg p_k = k$ 与 $\langle p_j,p_k\rangle_w = \delta_{jk}$（特别地 $p_0(x)\equiv \mu_0^{-1/2}$）。与递推系数 $\alpha_k, \beta_k$ 对应的 $n\times n$ 对称三对角矩阵
>
> $$
> J_n \coloneqq
>   \begin{pmatrix}
>     \alpha_0 & \beta_1 & & \\
>     \beta_1 & \alpha_1 & \ddots & \\
>     & \ddots & \ddots & \beta_{n-1} \\
>     & & \beta_{n-1} & \alpha_{n-1}
>   \end{pmatrix}
> $$
>
> 称为该权函数对应的 $n$ 阶 **Jacobi 矩阵**。

> [!IMPORTANT] 定理 5.10（三项递推关系与正交多项式零点分布）
> 设 $\{p_k\}_{k\ge 0}$ 为正权内积 $\langle\cdot,\cdot\rangle_w$ 下的正交归一多项式族，约定 $p_{-1}\equiv 0,\ \beta_0=0$。则：
>
> 1. **三项递推**：存在实数 $\alpha_k$（$k\ge 0$）与正实数 $\beta_k>0$（$k\ge 1$），使对一切 $k\ge 0$ 成立
>
> $$
> x\,p_k(x) = \beta_{k+1} p_{k+1}(x) + \alpha_k p_k(x) + \beta_k p_{k-1}(x), \tag{5.9}
> $$
>
>   其中 $\alpha_k = \langle x p_k, p_k\rangle_w$（$k\ge 0$），$\beta_k = \langle x p_k, p_{k-1}\rangle_w > 0$（$k\ge 1$）。
> 2. **单实内零点**：对任意 $n\ge 1$，$p_n(x)$ 在开区间 $(a,b)$ 内恰有 $n$ 个互异的简单实零点（称为**高斯节点**）。

**证明.** (1) 因 $x p_k\in\mathcal{P}_{k+1}$，它必可唯一展开为 $x p_k = \sum_{j=0}^{k+1} c_{kj} p_j$，系数 $c_{kj}=\langle x p_k, p_j\rangle_w = \langle p_k, x p_j\rangle_w$。当 $j\le k-2$ 时，$\deg(x p_j) = j+1 \le k-1 < k$，由 $p_k$ 与 $\mathcal{P}_{k-1}$ 全体正交立得 $c_{kj}=0$。仅余 $j\in\{k-1,k,k+1\}$ 三项，对称性给 $c_{k,k-1}=\langle p_k, x p_{k-1}\rangle_w = c_{k-1,k} \eqqcolon \beta_k$（$k\ge 1$）。比较 $x p_{k-1}$ 与 $\beta_k p_k$ 的首项系数（均正），即知 $\beta_k > 0$（$k\ge 1$）。

(2) 设 $p_n$ 在开区间 $(a,b)$ 内所有*奇数重*实根为 $r_1,\dots,r_m$（必有 $0\le m\le n$）。构造辅助多项式 $q(x)\coloneqq\prod_{j=1}^m(x-r_j)$（若 $m=0$ 令 $q\equiv 1$）。由于 $q$ 与 $p_n$ 在 $(a,b)$ 内恰在相同的点变号，乘积 $p_n(x)q(x)$ 在 $(a,b)$ 上严格保持同一符号且不恒为零，故 $\langle p_n, q\rangle_w = \int_a^b p_n(x)q(x)w(x)\,\mathrm{d} x \neq 0$。若 $m < n$，则 $q\in\mathcal{P}_{n-1}$ 必与 $p_n$ 正交，矛盾。故 $m=n$，即 $p_n$ 的全部 $n$ 个根均落在 $(a,b)$ 内且均为简单实根。 $\blacksquare$

当 $[a,b]=[-1,1]$ 且 $w(x)\equiv 1$ 时，$p_k$ 即归一化 Legendre 多项式，其 Jacobi 递推系数具有对称闭式 $\alpha_k=0$、$\beta_k = \frac{k}{\sqrt{4k^2-1}}$（$k\ge 1$）。以正交多项式零点作求积节点，可将代数精度提高一倍。

> [!IMPORTANT] 定理 5.11（Gauss 求积的 $2n-1$ 阶代数精度与权重正性）
> 取 $n$ 次正交归一多项式 $p_n$ 的 $n$ 个互异零点 $x_1,\dots,x_n\in(a,b)$ 为求积节点，令权重为 $w_j \coloneqq \int_a^b \ell_j(x)w(x)\,\mathrm{d} x$（$\ell_j$ 为相应 Lagrange 基）。则 $n$ 点 **Gauss 求积公式** $Q_n(f)\coloneqq\sum_{j=1}^n w_j f(x_j)$ 满足：
>
> 1. **最高代数精度**：$Q_n(f)=I(f)$ 对一切 $f\in\mathcal{P}_{2n-1}$ 精确成立；且不存在任何 $n$ 点求积公式能对全部 $\mathcal{P}_{2n}$ 精确。
> 2. **权重严格为正**：对所有 $j=1,\dots,n$ 有 $w_j > 0$，且 $\sum_{j=1}^n w_j = \mu_0$。

**证明.** (1) 任取 $f\in\mathcal{P}_{2n-1}$，以 $p_n$ 作带余除法得 $f = p_n q + r$，其中 $q,r\in\mathcal{P}_{n-1}$。一方面，因 $p_n\perp \mathcal{P}_{n-1}$，有 $\int_a^b p_n q w\,\mathrm{d} x = 0$，故 $I(f)=I(r)$。另一方面，在所有节点处 $p_n(x_j)=0$，故 $f(x_j)=r(x_j)$，进而 $Q_n(f)=Q_n(r)$。而 $r\in\mathcal{P}_{n-1}$ 可由其 Lagrange 插值精确重构 $r(x)=\sum_{j=1}^n r(x_j)\ell_j(x)$，两端带权积分即得 $I(r)=\sum_{j=1}^n w_j r(x_j)=Q_n(r)$，从而 $Q_n(f)=I(f)$。

反之，对任意给定的 $n$ 个节点 $\tilde{x}_1,\dots,\tilde{x}_n$，构造 $2n$ 次多项式 $g(x)\coloneqq\prod_{j=1}^n (x-\tilde{x}_j)^2\in\mathcal{P}_{2n}$。它在全部节点取零，故任何基于这 $n$ 个节点的求积值均为 $0$，但 $I(g)=\int_a^b g(x)w(x)\,\mathrm{d} x > 0$，因此代数精度绝不可能达到 $2n$。

(2) 对任意 $j\in\{1,\dots,n\}$，多项式 $\ell_j(x)^2$ 次数为 $2n-2 \le 2n-1$，故由 (1) 求积公式对其精确成立：

$$
0 < \int_a^b \ell_j(x)^2 w(x)\,\mathrm{d} x = Q_n(\ell_j^2) = \sum_{k=1}^n w_k \ell_j(x_k)^2 = w_j.
$$

最后取 $f\equiv 1\in\mathcal{P}_{2n-1}$ 即得 $\sum_{j=1}^n w_j = \int_a^b w(x)\,\mathrm{d} x = \mu_0$。 $\blacksquare$

直接展开高次多项式 $p_n$ 再求根既病态又低效；Golub 与 Welsch 揭示了节点与权重完全编码在对称三对角 Jacobi 矩阵 $J_n$ 的谱分解之中。

> [!IMPORTANT] 定理 5.12（Golub–Welsch 特征值求积定理）
> 设 $J_n\in{\mathbb{R}}^{n\times n}$ 为定义 5.9 的对称三对角 Jacobi 矩阵，其特征分解为 $J_n = V \operatorname{diag}(\lambda_1,\dots,\lambda_n) V^T$（$V$ 正交，第 $j$ 列 $v_j$ 为单位特征向量）。则 $n$ 点 Gauss 求积节点恰为特征值 $x_j = \lambda_j$，对应权重为
>
> $$
> w_j = \mu_0 \, v_{1,j}^2,
>   \qquad j=1,\dots,n, \tag{5.10}
> $$
>
> 其中 $\mu_0 = \int_a^b w(x)\,\mathrm{d} x$，$v_{1,j}$ 为单位特征向量 $v_j$ 的首分量。

**证明.** 记列向量 $\mathbf{p}(x) \coloneqq (p_0(x),p_1(x),\dots,p_{n-1}(x))^T$。将三项递推 (5.9) 对 $k=0,\dots,n-1$ 叠写成矩阵恒等式：

$$
x\,\mathbf{p}(x) = J_n\,\mathbf{p}(x) + \beta_n p_n(x)\,e_n.
$$

令 $x=x_j$ 为 $p_n$ 的零点，则末项 $\beta_n p_n(x_j)e_n=0$，立得 $J_n\,\mathbf{p}(x_j) = x_j\,\mathbf{p}(x_j)$。因首分量 $p_0(x_j)=\mu_0^{-1/2}\neq 0$，故 $\mathbf{p}(x_j)\neq 0$ 是 $J_n$ 对应于特征值 $x_j$ 的特征向量。又 $x_1,\dots,x_n$ 互异，对称矩阵 $J_n$ 的全部 $n$ 个特征值恰为 $x_1,\dots,x_n$ 且各为单特征值。

现定权重：对任意 $0\le r,s\le n-1$，多项式 $p_r p_s$ 次数至多 $2n-2\le 2n-1$，由定理 5.11 精确性得

$$
\delta_{rs} = \langle p_r, p_s\rangle_w = \sum_{j=1}^n w_j p_r(x_j) p_s(x_j).
$$

定义 $n\times n$ 矩阵 $U$，其 $(r,j)$ 元为 $\sqrt{w_j}\,p_{r-1}(x_j)$（$r,j=1,\dots,n$）。上式等价于 $U U^T = I_n$，故 $U$ 是正交矩阵，其各列均为单位向量。于是第 $j$ 列 $\sqrt{w_j}\,\mathbf{p}(x_j)$ 恰为 $J_n$ 对应于 $x_j$ 的归一化特征向量 $\pm v_j$。取首分量平方：

$$
v_{1,j}^2 = w_j\,p_0(x_j)^2 = \frac{w_j}{\mu_0},
$$

即得 $w_j = \mu_0 v_{1,j}^2$。 $\blacksquare$

利用第 2 章的对称三对角 QR 迭代，只累积特征向量矩阵的首行，Golub–Welsch 算法可在 $O(n^2)$ 时间内计算 Gauss 节点与权重。与此同时，基于 Chebyshev 节点与 FFT 的 Clenshaw–Curtis 求积构成了另一条重要路线。

> [!IMPORTANT] 命题 5.13（Clenshaw–Curtis 求积、嵌套性与收敛对比）
> 在 $[-1,1]$ 上对 $f$ 在 $n+1$ 个第二类 Chebyshev 节点 $x_j=\cos(j\pi/n)$ 上作插值 $p_n(x)=\sum_{k=0}^n c_k T_k(x)$，逐项积分得到 **Clenshaw–Curtis 求积**：
>
> $$
> I_n^{\mathrm{CC}}(f) \coloneqq \int_{-1}^1 p_n(x)\,\mathrm{d} x
>   = \sum_{\substack{0\le k\le n\\ k\text{ 偶}}} \frac{2\,c_k}{1 - k^2}. \tag{5.11}
> $$
>
> 该公式满足：(1) 代数精度至少为 $n$（当 $n$ 为偶数时达 $n+1$）；(2) 所有权重均为正且可通过长度为 $2n$ 的离散余弦/Fourier 逆变换在 $O(n\log n)$ 时间内计算；(3) 节点集在倍增 $n\to 2n$ 时严格嵌套（旧函数值可全部复用）；(4) 若 $f$ 在 Bernstein 椭圆 $E_\rho$ 内解析有界，则 Gauss–Legendre 满足 $|I(f)-Q_n^{\mathrm{GL}}(f)|=O(\rho^{-2n})$，而 Clenshaw–Curtis 在渐近上界为 $O(\rho^{-n})$，在一些算例的前期也能观察到接近 Gauss 求积的速率。

**证明.** 对任意 $k\ge 0$ 作代换 $x=\cos\theta$：当 $k$ 为奇数时 $T_k$ 为奇函数故积分为零；当 $k$ 为偶数时

$$
\int_{-1}^1 T_k(x)\,\mathrm{d} x
  = \int_0^\pi \cos(k\theta)\sin\theta\,\mathrm{d}\theta
  = \frac{1}{2}\int_0^\pi \bigl[\sin((k+1)\theta)-\sin((k-1)\theta)\bigr]\mathrm{d}\theta
  = \frac{2}{1 - k^2}.
$$

由此立得 (5.11)。对任意 $f\in\mathcal{P}_n$，插值精确复现 $p_n=f$，故代数精度至少为 $n$（$n$ 为偶时 $T_{n+1}$ 奇对称在对称节点上插值亦奇，积分皆为零，精度达 $n+1$）。节点嵌套性由 $\cos(j\pi/n)=\cos(2j\pi/(2n))$ 直接可见。将下文 DCT-I 系数代回 (5.11)，令 $\gamma_0=\gamma_n=2$、其余 $\gamma_j=1$，则节点 $x_j$ 的权重为

$$
\frac{2}{n\gamma_j}\left(1-\sum_{m=1}^{\lfloor n/2\rfloor}
  \frac{2\cos(2mj\pi/n)}{\gamma_{2m}(4m^2-1)}\right).
$$

因 $2/(4m^2-1)=1/(2m-1)-1/(2m+1)$，括号内有限和的绝对值严格小于 $1$，故权重均正。该余弦变换可用长度 $2n$ 的 FFT 计算。最后对解析函数，由定理 5.6 的一致界 $\|f-p_n\|_\infty\le \frac{4M\rho^{-n}}{\rho-1}$ 积分即得 $|I(f)-I_n^{\mathrm{CC}}(f)|\le \frac{8M\rho^{-n}}{\rho-1}$；而对 Gauss–Legendre，因 $Q_n^{\mathrm{GL}}$ 精确积分 $\mathcal{P}_{2n-1}$ 且权重和为 $2$，以 $f_{2n-1}$ 逼近 $f$ 即得 $|I(f)-Q_n^{\mathrm{GL}}(f)|\le 4\|f-f_{2n-1}\|_\infty \le \frac{8M\rho^{-(2n-1)}}{\rho-1}=O(\rho^{-2n})$。 $\blacksquare$

> **注 5.14（离散余弦/正弦变换（DCT / DST）与边值谱计算）**：
Chebyshev 节点 $x_j=\cos(j\pi/n)$ 上的展开系数 $c_k$ 与 Clenshaw–Curtis 权重实质上由**第一类离散余弦变换**（DCT-I）给出：$c_k = \frac{2}{n\gamma_k}\sum_{j=0}^n{}'' f(x_j)\cos(jk\pi/n)$（双撇表示首末项取半权，且 $\gamma_0=\gamma_n=2$，其余 $\gamma_k=1$）；而将区间均值采样于半整数节点 $\cos\bigl((j+\frac{1}{2})\pi/N\bigr)$ 时对应 **DCT-II**（广泛用于图像压缩与齐次 Neumann 边界条件特征基）。对称地，**第一类离散正弦变换**（DST-I）$y_k = \sum_{j=1}^n x_j\sin\bigl(\frac{jk\pi}{n+1}\bigr)$ 精确对角化第 3 章的一维 Dirichlet Poisson 三对角矩阵 $T_n$。所有 DCT 与 DST 均可通过实偶/奇对称延拓化归为实数 FFT，在 $O(n\log n)$ 时间内稳定求值，从而成为快速谱方法与快速椭圆 Poisson 求解器的基础组件。

表 5.1 概括了三类主要一维数值求积公式的核心特性。




**表 5.1：三类一维数值求积公式（$[-1,1]$ 常权）核心指标对比**


| 求积方法 | 代数精度 | 权重正性与代价 | 解析收敛与嵌套性 |
| --- | --- | --- | --- |
| Newton–Cotes | $n$（或 $n+1$） | $n=8$ 已出现负权，可能不稳定 | 可发散（Runge 效应）；局部嵌套 |
| Gauss–Legendre | $2n-1$（最优） | 全正；Golub–Welsch $O(n^2)$ | $O(\rho^{-2n})$；非嵌套 |
| Clenshaw–Curtis | $n$（偶 $n$ 达 $n+1$） | 全正；FFT 仅 $O(n\log n)$ | $O(\rho^{-n})$；倍增嵌套 |

#### 例 5.15（端点代数奇性破坏高斯收敛与变量代换修复）

考虑带左端点奇性的广义积分 $I = \int_0^1 \frac{\mathrm{d} x}{\sqrt{x}(1+x)}$。尽管 Gauss–Legendre 节点全部位于开区间 $(0,1)$ 内、不会触发除零，但被积函数在 $x=0$ 处的分支点奇性导致解析延拓半径退化，直接套用 $n=16$ 点 Gauss–Legendre 公式时误差仍高达 $5.28\times 10^{-2}$（仅呈缓慢的 $O(n^{-1})$ 衰减）。

若先施行变量代换 $x=t^2$（$\mathrm{d} x = 2t\,\mathrm{d} t$），则在积分层次精确消去 $1/\sqrt{x}$ 奇性：

$$
I = \int_0^1 \frac{2}{1+t^2}\,\mathrm{d} t = 2\arctan(1) = \frac{\pi}{2}.
$$

代换后的被积函数 $g(t)=\frac{2}{1+t^2}$ 在复平面上的极点位于 $t=\pm i$，距区间 $[0,1]$ 的线性映射标准区间 $[-1,1]$ 较远，具有充裕的 Bernstein 椭圆解析域。在相同节点数 $n=16$ 下，误差由 $5.28\times 10^{-2}$ 降至 $2.00\times 10^{-15}$，恢复机器精度几何收敛。

## 5.3 三次样条、B-样条与最小曲率变分原理

当函数光滑度有限、数据存在局部突变或节点呈任意非均匀分布时，全局高次多项式难以胜任，此时应改用低次分段光滑多项式——样条（spline）。

> [!NOTE] 定义 5.16（三次样条、自然边界条件与弯曲能量）
> 给定严格递增剖分 $\Delta: a=x_0 < x_1 < \dots < x_m = b$，记步长 $h_j \coloneqq x_{j+1}-x_j$（$j=0,\dots,m-1$）。
>
> 1. 函数 $s\in C^2([a,b])$ 称为关于 $\Delta$ 的**三次样条**，若它在每个子区间 $[x_j,x_{j+1}]$ 上均为次数不超过 $3$ 的多项式。
> 2. 给定插值数据 $s(x_j)=y_j$（$j=0,\dots,m$），三次样条共有 $4m$ 个待定系数，而端点插值与内节点 $C^0,C^1,C^2$ 连续性共提供 $4m-2$ 个线性约束。补充**自然边界条件** $s''(a)=s''(b)=0$ 后所得唯一插值样条称为**自然三次样条**（其他常用边界条件包括夹持边界给定 $s'(a),s'(b)$ 与非扭结边界要求 $s'''$ 在 $x_1,x_{m-1}$ 连续）。
> 3. 在二阶 Sobolev 空间 $H^2([a,b]) \coloneqq \{f\in C^1([a,b]) : f'\text{ 绝对连续},\ f''\in L^2([a,b])\}$ 中，定义**弯曲能量**泛函
>
> $$
> J(f) \coloneqq \int_a^b \bigl(f''(x)\bigr)^2\,\mathrm{d} x.
> $$

记内节点弯矩 $M_j \coloneqq s''(x_j)$（$j=0,\dots,m$，自然条件下 $M_0=M_m=0$）。因 $s''$ 在 $[x_j,x_{j+1}]$ 上线性，二次积分并代入 $s(x_j)=y_j,\ s(x_{j+1})=y_{j+1}$ 立得显式分段表达

$$
\begin{aligned}
s(x) &= \frac{M_j}{6h_j}(x_{j+1}-x)^3 + \frac{M_{j+1}}{6h_j}(x-x_j)^3 \\
       &\quad + \Bigl(\frac{y_j}{h_j}-\frac{M_j h_j}{6}\Bigr)(x_{j+1}-x)
              + \Bigl(\frac{y_{j+1}}{h_j}-\frac{M_{j+1} h_j}{6}\Bigr)(x-x_j).
\end{aligned} \tag{5.12}
$$

令内节点 $x_j$（$j=1,\dots,m-1$）处左、右一阶导数相等，得关于 $(M_1,\dots,M_{m-1})^T$ 的对称三对角线性系统：

$$
h_{j-1} M_{j-1} + 2(h_{j-1}+h_j)M_j + h_j M_{j+1}
  = 6\Bigl(\frac{y_{j+1}-y_j}{h_j} - \frac{y_j - y_{j-1}}{h_{j-1}}\Bigr). \tag{5.13}
$$

因为对角元 $2(h_{j-1}+h_j) > h_{j-1}+h_j$，系数矩阵严格对角占优且对称正定，从而自然三次样条不仅必存在唯一，且可用追赶法（Thomas 算法）在 $O(m)$ 时间内无选主元稳定求解。更深刻的是，它恰好对应薄弹性木条穿过钉子的最小弹性能量形状。

> [!IMPORTANT] 定理 5.17（Holladay 自然三次样条最小曲率变分定理）
> 设 $s$ 为关于数据 $(x_j,y_j)_{j=0}^m$ 的自然三次样条。则对任意满足插值条件 $f(x_j)=y_j$（$j=0,\dots,m$）的函数 $f\in H^2([a,b])$，精确成立能量正交恒等式（勾股定理）：
>
> $$
> \int_a^b \bigl(f''(x)\bigr)^2\,\mathrm{d} x
>   = \int_a^b \bigl(s''(x)\bigr)^2\,\mathrm{d} x
>     + \int_a^b \bigl(f''(x)-s''(x)\bigr)^2\,\mathrm{d} x. \tag{5.14}
> $$
>
> 特别地，$J(s)\le J(f)$，且等号当且仅当 $f\equiv s$ 时成立。

**证明.** 令差函数 $v \coloneqq f - s \in H^2([a,b])$，则 $v(x_j)=0$（$j=0,\dots,m$）。展开 $f''=s''+v''$ 的平方积分得

$$
\int_a^b (f'')^2\,\mathrm{d} x
  = \int_a^b (s'')^2\,\mathrm{d} x + \int_a^b (v'')^2\,\mathrm{d} x + 2\int_a^b s''(x)v''(x)\,\mathrm{d} x.
$$

只需证明交叉项 $\int_a^b s''v''\,\mathrm{d} x = 0$。将其拆到各子区间 $[x_j,x_{j+1}]$ 上连续两次分部积分：

$$
\begin{aligned}
\int_a^b s''v''\,\mathrm{d} x
  &= \sum_{j=0}^{m-1} \Bigl[ s''(x)v'(x)\Bigr]_{x_j}^{x_{j+1}}
     - \sum_{j=0}^{m-1} \int_{x_j}^{x_{j+1}} s'''(x)v'(x)\,\mathrm{d} x.
\end{aligned}
$$

第一项中，由于 $s''$ 与 $v'$ 在全体内节点 $x_1,\dots,x_{m-1}$ 上均连续，内节点端值逐一望远镜相消，仅余外部边界项 $s''(b)v'(b)-s''(a)v'(a)$，它因自然边界条件 $s''(a)=s''(b)=0$ 而精确为零。第二项中，每个子区间上 $s$ 为三次多项式故 $s'''(x)\equiv c_j$ 为常数，于是

$$
\int_{x_j}^{x_{j+1}} s'''(x)v'(x)\,\mathrm{d} x
  = c_j\bigl(v(x_{j+1}) - v(x_j)\bigr) = c_j(0 - 0) = 0.
$$

因此交叉项恒为零，恒等式 (5.14) 成立。若 $J(f)=J(s)$，则 $\int_a^b (v'')^2\,\mathrm{d} x=0$，故 $v''=0$ 几乎处处成立，即 $v$ 为至多一次多项式；因 $m\ge 1$ 至少有两个互异零点 $v(x_0)=v(x_m)=0$，迫使 $v\equiv 0$，即 $f\equiv s$。 $\blacksquare$

#### 例 5.18（三点自然样条的显式求解与能量验证）

取节点 $x=(0,1,2)$、函数值 $y=(0,1,0)$。由自然边界条件 $M_0=M_2=0$，三对角方程 (5.13) 退化为单一方程 $4M_1 = 6(-1-1) = -12$，解得 $M_1=-3$。代入 (5.12) 得第一段 $s(x)=\frac{3x-x^3}{2}$（$x\in[0,1]$），由对称性第二段为 $s(2-x)$。其弯曲能量为

$$
J(s) = 2\int_0^1 (-3x)^2\,\mathrm{d} x = 6.
$$

作为对照，穿过同三点的全局二次抛物线 $q(x)=2x-x^2$ 具有常二阶导数 $q''(x)\equiv -2$，其弯曲能量 $J(q)=\int_0^2 4\,\mathrm{d} x = 8 > 6$；且两者差函数的弯曲能量为 $J(q-s)=2\int_0^1 (-2+3x)^2\,\mathrm{d} x = 2$，精准满足 $8 = 6 + 2$。

在几何造型、数值偏微分方程与高阶样条逼近中，直接以分段幂基表示容易病态，标准工程基是具有最小紧支的 B-样条（Basis-spline）。

> [!NOTE] 定义 5.19（Cox–de Boor 递推与 $p$ 次 B-样条基）
> 给定单调不减的**节点向量** $\tau = (t_0\le t_1\le\dots\le t_{N+p})$，定义 $0$ 次 B-样条为半开区间示性函数 $B_{i,0}(x)\coloneqq\mathbf{1}_{[t_i,t_{i+1})}(x)$，并对次数 $r=1,\dots,p$ 由 **Cox–de Boor 递推**定义
>
> $$
> B_{i,r}(x) \coloneqq \frac{x - t_i}{t_{i+r}-t_i}B_{i,r-1}(x)
>               + \frac{t_{i+r+1}-x}{t_{i+r+1}-t_{i+1}}B_{i+1,r-1}(x), \tag{5.15}
> $$
>
> 约定分母为零时对应分式取 $0$。

> [!IMPORTANT] 命题 5.20（B-样条的紧支性、非负性与单位分解）
> 由递推 (5.15) 生成的 $p$ 次 B-样条基满足：
>
> 1. **最小紧支**：$\operatorname{supp}(B_{i,p})\subseteq [t_i, t_{i+p+1}]$，从而在任一区间 $[t_k,t_{k+1})$ 上至多有 $p+1$ 个 B-样条非零；
> 2. **非负性**：对一切 $x\in{\mathbb{R}}$ 有 $B_{i,p}(x)\ge 0$（内部严格为正）；
> 3. **单位分解与凸包性**：对任意 $x\in[t_p, t_N)$ 恒有 $\sum_{i=0}^{N-1} B_{i,p}(x) = 1$；故样条曲线 $\sum_i c_i B_{i,p}(x)$ 必局部落在相应 $p+1$ 个控制点 $c_i$ 的凸包之内。

**证明.** 对次数 $r=0,1,\dots,p$ 作归纳。当 $r=0$ 时，$B_{i,0}=\mathbf{1}_{[t_i,t_{i+1})}$ 显然支集包含于 $[t_i,t_{i+1}]$、非负且在 $[t_0,t_N)$ 上互斥求和恒为 $1$。设结论对 $r-1$ 成立：在递推式 (5.15) 中，$B_{i,r-1}$ 的支集包含于 $[t_i,t_{i+r}]$，在此区间内权系数 $\frac{x-t_i}{t_{i+r}-t_i}\in[0,1]$；同理 $B_{i+1,r-1}$ 的支集包含于 $[t_{i+1},t_{i+r+1}]$，其权系数亦落在 $[0,1]$。于是 $B_{i,r}\ge 0$ 且支集包含于两区间的并 $[t_i,t_{i+r+1}]$。

再证单位分解：对 $x\in[t_r, t_N)$，利用 $B_{i,r-1}(x)=0$（当 $i<0$ 或 $i\ge N$ 时在有效区间内不贡献）将求和按 $B_{i,r-1}$ 重新配对整理：

$$
\begin{aligned}
\sum_i B_{i,r}(x)
  &= \sum_i \frac{x-t_i}{t_{i+r}-t_i}B_{i,r-1}(x)
     + \sum_i \frac{t_{i+r+1}-x}{t_{i+r+1}-t_{i+1}}B_{i+1,r-1}(x) \\
  &= \sum_j \Bigl(\frac{x-t_j}{t_{j+r}-t_j} + \frac{t_{j+r}-x}{t_{j+r}-t_j}\Bigr)B_{j,r-1}(x)
   = \sum_j B_{j,r-1}(x) = 1.
\end{aligned}
$$ $\blacksquare$

由于紧支性，以 $p$ 次 B-样条作基函数构造插值或配点系统时，每行至多有 $p+1$ 个相邻的非零元。对按节点顺序排列且满足 $t_i<x_i<t_{i+p+1}$ 的配点方阵，带宽不超过 $2p+1$；且当节点均为单节点时，$B_{i,p}\in C^{p-1}$，恰好张成整个 $p$ 次样条空间。

### 5.3.1 多元稀疏网格、径向基函数与 Kolmogorov $n$-宽度

当逼近域从一维区间跃升至高维区域 $\Omega\subseteq{\mathbb{R}}^d$ 或无网格散乱点集时，直接构造一维网格的全张量积会导致节点数按 $O(N^d)$ 指数爆炸（维数灾难）。应对这一挑战的三项核心工具分别是 Smolyak 稀疏网格、无网格径向基函数（RBF）以及刻画线性逼近极限的 Kolmogorov $n$-宽度。

> [!NOTE] 定义 5.21（Smolyak 稀疏网格逼近与求积）
> 设 $\{U^{(\ell)}\}_{\ell\ge 1}$ 为一维 $[-1,1]$ 上一列逐层加密的嵌套插值或求积算子（例如 Clenshaw–Curtis 节点数 $m_1=1,\ m_\ell = 2^{\ell-1}+1$），约定 $U^{(0)} \coloneqq 0$，定义**分层差分算子**（hierarchical difference operator）$\Delta^{(k)} \coloneqq U^{(k)} - U^{(k-1)}$（$k\ge 1$）。对维数 $d\ge 1$ 与层级指标 $q \ge d$（记级数 $L \coloneqq q - d$），$d$ 维 **Smolyak 稀疏网格算子**（Smolyak sparse grid operator）定义为截断总层和的张量积组合：
>
> $$
> \begin{aligned}
>   A(q, d)
>   &\coloneqq \sum_{\substack{\mathbf{k}\in{\mathbb{N}}_+^d \\ |\mathbf{k}|_1 \le q}}
>     \Delta^{(k_1)} \otimes \cdots \otimes \Delta^{(k_d)} \\
>   &= \sum_{\substack{\mathbf{k}\in{\mathbb{N}}_+^d \\ q - d + 1 \le |\mathbf{k}|_1 \le q}}
>     (-1)^{q - |\mathbf{k}|_1} \binom{d - 1}{q - |\mathbf{k}|_1}
>     \bigl(U^{(k_1)} \otimes \cdots \otimes U^{(k_d)}\bigr).
> \end{aligned} \tag{5.16}
> $$

对具有有界混合导数的 Sobolev 空间 $W_{\mathrm{mix}}^r([-1,1]^d) \coloneqq \{f : \partial^{\alpha} f \in L^\infty,\ \|\alpha\|_\infty \le r\}$（各坐标方向至多求导 $r$ 次，而非总阶数不超过 $r$），记最细一维步长 $h \sim 2^{-L}$。全张量积需 $O(h^{-d})$ 个节点；对每层节点数为 $O(2^\ell)$ 的嵌套网格，Smolyak 公式仅需 $N = O\bigl(h^{-1}(\log h^{-1})^{d-1}\bigr)$ 个节点。若混合差分项满足 $\|(\bigotimes_{j=1}^d\Delta^{(k_j)}) f\| \le C 2^{-r|\mathbf k|_1}$ 且全张量积逼近收敛，则按总层数求和，舍弃项的误差为 $O\bigl(2^{-rL}L^{d-1}\bigr)$。按节点预算表示即为 $O\bigl(N^{-r}(\log N)^{(d-1)(r+1)}\bigr)$，在中高维（$d \approx 5\sim 20$）光滑参数积分与不确定性量化中极具优势。

面对几何复杂区域上的散乱采样点 $X = \{x_1,\dots,x_n\}\subset{\mathbb{R}}^d$，多元多项式插值不仅极易出现节点共线奇异（Mairhuber–Curtis 定理），而且无法自适应局部几何；**径向基函数**（radial basis function，RBF）以仅依赖欧氏距离的旋转不变核函数天然破解了这一难题。

> [!IMPORTANT] 命题 5.22（径向基函数（RBF）、条件正定性与原生空间最小范数性）
> 给定散乱中心集 $X=\{x_1,\dots,x_n\}\subset{\mathbb{R}}^d$（互异）与径向核 $\Phi(x) = \phi(\|x\|_2)$：
>
> 1. **严格正定核与原生空间最优性**：设连续对称径向核 $\Phi\in C({\mathbb{R}}^d)\cap L^1({\mathbb{R}}^d)$ 的对称 Fourier 变换 $\widehat{\Phi}(\omega)\coloneqq (2\pi)^{-d/2}\int_{{\mathbb{R}}^d} \Phi(x)e^{-\mathrm{i}\omega^T x}\,\mathrm{d} x$ 在 ${\mathbb{R}}^d$ 上处处严格为正。由 Bochner 定理知 $\Phi$ 严格正定，典型例子包括高斯核 $\phi(r)=e^{-(\varepsilon r)^2}$、参数 $\beta > d/2$ 的广义逆多二次核 $\phi(r)=(1+(\varepsilon r)^2)^{-\beta}$ 以及频谱严格为正的 Wendland 紧支核。此时 Gram 插值矩阵 $A_{ij} = \Phi(x_i - x_j)$ 对任意互异点集均对称正定，唯一确定插值函数 $s(x) = \sum_{j=1}^n c_j \Phi(x - x_j)$。在这一可积且频谱处处为正的设定下，其**原生空间**（native space，即第 6 章的 RKHS）$\mathcal{N}_\Phi$ 由满足频域范数
>
> $$
> \|f\|_{\mathcal{N}_\Phi}^2
>     \coloneqq (2\pi)^{-d/2}\int_{{\mathbb{R}}^d} \frac{|\widehat{f}(\omega)|^2}{\widehat{\Phi}(\omega)}\,\mathrm{d}\omega < \infty
> $$
>
>   的函数 $f\in C({\mathbb{R}}^d)\cap L^2({\mathbb{R}}^d)$ 构成。则对任意满足插值条件 $f(x_j)=s(x_j)$ 的 $f\in\mathcal{N}_\Phi$，精确成立正交勾股等式
>
> $$
> \|f\|_{\mathcal{N}_\Phi}^2 = \|s\|_{\mathcal{N}_\Phi}^2 + \|f - s\|_{\mathcal{N}_\Phi}^2, \tag{5.17}
> $$
>
>   因而 $s$ 是 $\mathcal{N}_\Phi$ 中唯一的最小范数插值函数，且逐点误差满足 $|f(x)-s(x)| \le P_{\Phi,X}(x)\|f\|_{\mathcal{N}_\Phi}$。其中的幂函数 $P_{\Phi,X}(x) \coloneqq \bigl(\Phi(0) - \mathbf{k}(x)^T A^{-1}\mathbf{k}(x)\bigr)^{1/2}$ 仅依赖核 $\Phi$、具体节点配置 $X$ 与求值点 $x$，而与目标函数 $f$ 无关；在有界区域 $\Omega$ 上，其一致上界可进一步由节点填充距 $h_{X,\Omega} \coloneqq \sup_{x\in\Omega}\min_{x_j\in X}\|x - x_j\|_2$ 加以控制。
> 2. **条件正定核与薄板样条**：对**$m$ 阶条件正定核**（conditionally positive definite of order $m$，即对所有满足 $\sum_{j=1}^n c_j p(x_j)=0,\ \forall p\in\mathcal{P}_{m-1}({\mathbb{R}}^d)$ 的非零向量 $c$ 有 $c^T A c > 0$，典型如二维薄板样条 $\phi(r)=r^2\log r$ 取 $m=2$ 或多二次核 $-\sqrt{1+(\varepsilon r)^2}$ 取 $m=1$），增广插值形式为
>
> $$
> s(x) = \sum_{j=1}^n c_j \Phi(x - x_j) + \sum_{\ell=1}^Q d_\ell p_\ell(x),
>     \qquad \sum_{j=1}^n c_j p_\ell(x_j) = 0,
> $$
>
>   只要点集关于 $\mathcal{P}_{m-1}({\mathbb{R}}^d)$ 单一可解（unisolvent），鞍点插值系统即非奇异；且二维薄板样条在 Beppo–Levi 半范数 $\iint_{{\mathbb{R}}^2}(f_{xx}^2 + 2f_{xy}^2 + f_{yy}^2)\,\mathrm{d} x\,\mathrm{d} y$ 下极小化弯曲能量，正是定理 5.17 的高维推广。

**证明.** 由于 $\Phi\in C({\mathbb{R}}^d)\cap L^1({\mathbb{R}}^d)$ 且 $\widehat{\Phi}>0$ 处处成立，由 Bochner 定理与 Fourier 反演知 $\widehat{\Phi}\in L^1({\mathbb{R}}^d)$；对任意 $f\in\mathcal{N}_\Phi$，Cauchy–Schwarz 不等式进一步保证 $\widehat{f}\in L^1({\mathbb{R}}^d)$，从而逐点 Fourier 逆变换成立。在原生空间内积 $\langle f,g\rangle_{\mathcal{N}_\Phi} \coloneqq (2\pi)^{-d/2}\int_{{\mathbb{R}}^d} \frac{\widehat{f}(\omega)\overline{\widehat{g}(\omega)}}{\widehat{\Phi}(\omega)}\,\mathrm{d}\omega$ 下，由 Fourier 逆变换有再生恒等式 $\langle f, \Phi(\cdot - x_j)\rangle_{\mathcal{N}_\Phi} = (2\pi)^{-d/2}\int_{{\mathbb{R}}^d} \widehat{f}(\omega) e^{\mathrm{i}\omega^T x_j}\,\mathrm{d}\omega = f(x_j)$。对任意插值函数 $f\in\mathcal{N}_\Phi$，余项 $e \coloneqq f - s$ 满足 $e(x_j)=0$（$j=1,\dots,n$），故与每个基函数 $\Phi(\cdot - x_j)$ 正交，从而 $\langle f-s, s\rangle_{\mathcal{N}_\Phi} = \sum_{j=1}^n c_j e(x_j) = 0$，立得勾股等式 (5.17)。进一步，将 Lagrange 基函数记为 $u_j(x) = (A^{-1}\mathbf{k}(x))_j$（其中 $\mathbf{k}(x)_i = \Phi(x-x_i)$），由再生性与 Cauchy–Schwarz 不等式得

$$
|f(x) - s(x)|
  = \Bigl|\Bigl\langle f - s,\, \Phi(\cdot - x) - \sum_{j=1}^n u_j(x)\Phi(\cdot - x_j)\Bigr\rangle_{\mathcal{N}_\Phi}\Bigr|
  \le P_{\Phi,X}(x)\|f - s\|_{\mathcal{N}_\Phi},
$$

而直接展开后者范数平方即得 $P_{\Phi,X}(x)^2 = \Phi(0) - \mathbf{k}(x)^T A^{-1}\mathbf{k}(x)$。条件正定情形按鞍点矩阵 $\begin{pmatrix}A & P \\ P^T & 0\end{pmatrix}$ 检验零空间：若 $Ac + Pd = 0$ 且 $P^T c = 0$，左乘 $c^T$ 得 $c^T A c = 0$，由条件正定性迫使 $c=0$，再由 $P$ 列满秩（单一可解）得 $d=0$，故解存在唯一。 $\blacksquare$

不论使用多项式、样条、稀疏网格还是 RBF，本质上都是用某个 $n$ 维线性子空间去逼近一族函数或参数化偏微分方程的解流形 $\mathcal{M}$。这一线性逼近范式能达到的理论最优极限，由 **Kolmogorov $n$-宽度**精准刻画。

> [!IMPORTANT] 定理 5.23（Kolmogorov $n$-宽度：紧椭球刻画与输运解流形障碍）
> 设 $X$ 为赋范线性空间，$\mathcal{M}\subseteq X$ 为紧子集。定义 $\mathcal{M}$ 在 $X$ 中的 **Kolmogorov $n$-宽度**（Kolmogorov $n$-width）为所有 $n$ 维线性子空间所能达到的最坏情形逼近误差的下确界：
>
> $$
> d_n(\mathcal{M}; X)
>   \coloneqq \inf_{\substack{V_n \subseteq X \\ \dim V_n = n}}
>     \sup_{u \in \mathcal{M}} \inf_{v \in V_n} \|u - v\|_X. \tag{5.18}
> $$
>
>
> 1. **Hilbert 空间椭球的精确 $n$-宽度**：设 $H$ 为可分 Hilbert 空间，$\{e_k\}_{k=1}^\infty$ 为标准正交基，非增正数列 $\sigma_1 \ge \sigma_2 \ge \cdots \to 0$。对紧椭球 $\mathcal{E} \coloneqq \bigl\{\sum_{k=1}^\infty c_k e_k : \sum_{k=1}^\infty (c_k/\sigma_k)^2 \le 1\bigr\}$，精确成立
>
> $$
> d_n(\mathcal{E}; H) = \sigma_{n+1},
> $$
>
>   且下确界由前 $n$ 个主轴张成的子空间 $V_n^* = \operatorname{span}\{e_1,\dots,e_n\}$ 达到（可视为第 2 章 Eckart–Young–Mirsky 定理的无穷维版本）。
> 2. **输运/激波解流形的代数障碍**：考虑平移阶跃波流形 $\mathcal{M}_{\mathrm{step}} \coloneqq \{\mathbf{1}_{[0,\mu]} : \mu\in[0,1]\} \subset L^2([0,1])$（一维线性对流方程在阶跃初值下的时间演化轨线）。对任意正整数 $n\ge 1$，其 $L^2$ Kolmogorov $n$-宽度严格受制于缓慢代数下界
>
> $$
> d_n\bigl(\mathcal{M}_{\mathrm{step}};\, L^2([0,1])\bigr)
>     \ge \frac{1}{4\sqrt{n}}. \tag{5.19}
> $$

**证明.** (1) 取 $V_n^* = \operatorname{span}\{e_1,\dots,e_n\}$，对任意 $u = \sum_{k=1}^\infty c_k e_k \in \mathcal{E}$，正交残差满足 $\|(I-\Pi_{V_n^*})u\|_H^2 = \sum_{k>n} c_k^2 \le \sigma_{n+1}^2 \sum_{k>n} (c_k/\sigma_k)^2 \le \sigma_{n+1}^2$，故 $d_n(\mathcal{E};H)\le \sigma_{n+1}$。反之，对任意 $n$ 维子空间 $V_n\subset H$，记 $W_{n+1} \coloneqq \operatorname{span}\{e_1,\dots,e_{n+1}\}$。因 $\dim W_{n+1} = n+1 > \dim V_n$，交空间 $W_{n+1}\cap V_n^\perp$ 必含非零向量 $w = \sum_{k=1}^{n+1} \alpha_k e_k$（归一化使 $\|w\|_H = 1$）。构造 $u \coloneqq \sigma_{n+1} w$：验证 $\sum_{k=1}^{n+1} (\sigma_{n+1}\alpha_k/\sigma_k)^2 \le \sum_{k=1}^{n+1} \alpha_k^2 = 1$，故 $u\in\mathcal{E}$；又 $u\perp V_n$，因此 $\inf_{v\in V_n}\|u-v\|_H = \|u\|_H = \sigma_{n+1}$，从而 $d_n(\mathcal{E};H)\ge \sigma_{n+1}$。

(2) 令 $m \coloneqq 2n$，在流形中取 $2n$ 个等距采样态 $g_k \coloneqq \mathbf{1}_{[0, k/m]} \in \mathcal{M}_{\mathrm{step}}$（$k=1,\dots,m$，约定 $g_0 \coloneqq 0$）。定义分段指示函数 $e_k \coloneqq \sqrt{m}(g_k - g_{k-1}) = \sqrt{m}\,\mathbf{1}_{((k-1)/m,\, k/m]}$（$k=1,\dots,m$）。由构造，各 $e_k$ 支集两两不交且 $\|e_k\|_{L^2} = 1$，构成 $L^2([0,1])$ 中的标准正交族。任取 $n$ 维子空间 $V_n$，记正交投影 $P \coloneqq \Pi_{V_n}$、补投影 $Q \coloneqq I - P$，并取 $V_n$ 的一组标准正交基 $\{v_1,\dots,v_n\}$。由 Bessel 不等式，

$$
\sum_{k=1}^{m} \|P e_k\|_{L^2}^2
  = \sum_{j=1}^{n} \sum_{k=1}^{m} \langle v_j, e_k\rangle^2
  \le \sum_{j=1}^{n} \|v_j\|_{L^2}^2 = n.
$$

于是 $\sum_{k=1}^m \|Q e_k\|_{L^2}^2 = \sum_{k=1}^m (1 - \|P e_k\|_{L^2}^2) \ge 2n - n = n$。由鸽巢原理，必存在 $k^*\in\{1,\dots,2n\}$ 使 $\|Q e_{k^*}\|_{L^2}^2 \ge \frac{n}{2n} = \frac{1}{2}$，从而

$$
\|Q(g_{k^*} - g_{k^*-1})\|_{L^2}
  = \frac{1}{\sqrt{2n}}\|Q e_{k^*}\|_{L^2}
  \ge \frac{1}{2\sqrt{n}}.
$$

注意到 $Q g_0 = 0$，由三角不等式必有 $\max_{1\le k\le 2n}\|Q g_k\|_{L^2} \ge \frac{1}{2}\|Q(g_{k^*}-g_{k^*-1})\|_{L^2} \ge \frac{1}{4\sqrt{n}}$。对所有 $n$ 维子空间取下确界即证 (5.19)。 $\blacksquare$

定理 5.23 直接为第 9 章的**模型降阶**（MOR：本征正交分解 POD 与约化基法 RBM）划定了理论分水岭：对有限维紧参数域上可一致解析延拓的椭圆型偏微分方程解流形，$d_n(\mathcal{M})$ 呈指数衰减 $O(e^{-c n^\alpha})$，极少数线性基即可达到高精度；而对于平移阶跃波这样的输运问题，式 (5.19) 揭示了任何线性降阶子空间的最坏误差都不可能是 $o(n^{-1/2})$。要突破此下界，可引入非线性流形降阶或特征对齐变换。

## 5.4 数值实验：重心插值、AAA 有理逼近与求积实测

本节编写自包含 Python（纯 NumPy）实验程序，完整验证本章两大核心数值路线：

1. 手写第二类重心插值公式 (5.4) 与基于 Loewner 矩阵 SVD 的 AAA 重心有理逼近（式 (5.8)），在 Runge 函数 $f(x)=\frac{1}{1+25x^2}$ 与非光滑函数 $|x|$ 上定量对比等距插值、Chebyshev 插值与 AAA 在 $4001$ 点检验网格上的最大绝对误差；
2. 手写基于 Jacobi 矩阵特征分解的 Golub–Welsch 算法（式 (5.10)）与基于 FFT 的 Clenshaw–Curtis 求积（式 (5.11)），对比两者在解析函数 $\frac{1}{1+x^2}$ 上的收敛速度，并验证例 5.15 的 $x=t^2$ 代换对端点奇性积分的修复效果。

### 重心插值、自写 AAA 有理逼近与 Golub–Welsch / Clenshaw–Curtis 求积

```python
import numpy as np

# 1. 第二类重心公式求值与一般重心权
def bary_eval(xj, fj, wj, x):
    diff = x[:, None] - xj[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        k = wj[None, :] / diff
        val = (k @ fj) / np.sum(k, axis=1)
    r, c = np.where(np.isclose(diff, 0.0, atol=1e-15))
    val[r] = fj[c]
    return val

def bary_weights(xj):
    d = xj[:, None] - xj[None, :]
    np.fill_diagonal(d, 1.0)
    return 1.0 / np.prod(d, axis=1)

# 2. 自包含 AAA 重心有理逼近 (Loewner 矩阵 SVD)
def aaa_fit(Z, F, m_max=21, tol=1e-13):
    Z, F = np.asarray(Z, float), np.asarray(F, float)
    fnorm = np.max(np.abs(F))
    R = np.full_like(F, np.mean(F))
    idx_s, idx_t = [], list(range(len(Z)))
    w = np.array([1.0])
    for _ in range(m_max):
        err = np.abs(F[idx_t] - R[idx_t])
        k_loc = int(np.argmax(err))
        if err[k_loc] <= tol * fnorm and idx_s:
            break
        idx_s.append(idx_t.pop(k_loc))
        Zs, Fs = Z[idx_s], F[idx_s]
        Zt, Ft = Z[idx_t], F[idx_t]
        C = 1.0 / (Zt[:, None] - Zs[None, :])
        L = (Ft[:, None] - Fs[None, :]) * C
        _, _, Vt = np.linalg.svd(L, full_matrices=False)
        w = Vt[-1]
        R = F.copy()
        R[idx_t] = (C @ (w * Fs)) / (C @ w)
    return Z[idx_s], F[idx_s], w

# 3. Golub-Welsch Gauss-Legendre 与 FFT Clenshaw-Curtis
def golub_welsch(n):
    k = np.arange(1, n, dtype=float)
    beta = k / np.sqrt(4.0 * k * k - 1.0)
    J = np.diag(beta, 1) + np.diag(beta, -1)
    x, V = np.linalg.eigh(J)
    return x, 2.0 * (V[0, :] ** 2)

def clenshaw_curtis(n):
    k = np.arange(n + 1)
    x = np.cos(k * np.pi / n)
    c = np.zeros(n + 1)
    c[0::2] = 2.0 / (1.0 - np.arange(0, n + 1, 2) ** 2)
    v = np.concatenate([c, c[n - 1:0:-1]])
    w = np.fft.ifft(v).real[:n + 1]
    w[1:n] *= 2.0
    return x, w

xg = np.linspace(-1.0, 1.0, 4001)
f_runge = lambda t: 1.0 / (1.0 + 25.0 * t * t)

# 实验 A: Runge 函数等距 vs Chebyshev vs AAA
Z_r = np.linspace(-1.0, 1.0, 201)
zr, fr, wr = aaa_fit(Z_r, f_runge(Z_r), m_max=10)
e_aaa_r = np.max(np.abs(
    bary_eval(zr, fr, wr, xg) - f_runge(xg)
))
for n in (10, 20, 40):
    xe = np.linspace(-1.0, 1.0, n + 1)
    xc = np.cos(np.arange(n + 1) * np.pi / n)
    wc = (-1.0) ** np.arange(n + 1)
    wc[0] *= 0.5
    wc[-1] *= 0.5
    ee = np.max(np.abs(
        bary_eval(xe, f_runge(xe), bary_weights(xe), xg)
        - f_runge(xg)
    ))
    ec = np.max(np.abs(
        bary_eval(xc, f_runge(xc), wc, xg) - f_runge(xg)
    ))
    print(f"Runge n={n:2d}: Equi={ee:.2e} Cheb={ec:.2e}")
print(f"Runge AAA(deg={len(zr) - 1}): err={e_aaa_r:.2e}")
assert ee > 1e4 and ec < 5e-4 and e_aaa_r < 1e-13

# 实验 B: 非光滑函数 $|x|$ 的 Chebyshev vs AAA
Z_a = np.geomspace(1e-7, 1.0, 100)
Z_a = np.concatenate([-Z_a[::-1], [0.0], Z_a])
for deg in (6, 12, 20):
    xc = np.cos(np.arange(deg + 1) * np.pi / deg)
    wc = (-1.0) ** np.arange(deg + 1)
    wc[0] *= 0.5
    wc[-1] *= 0.5
    ec = np.max(np.abs(
        bary_eval(xc, np.abs(xc), wc, xg) - np.abs(xg)
    ))
    za, fa, wa = aaa_fit(Z_a, np.abs(Z_a), m_max=deg + 1)
    ea = np.max(np.abs(
        bary_eval(za, fa, wa, xg) - np.abs(xg)
    ))
    print(f"|x| deg={deg:2d}: Cheb={ec:.2e} AAA={ea:.2e}")
assert ea < 1e-4 and ec > 2e-2

# 实验 C: Gauss-Legendre vs Clenshaw-Curtis 求积对比
f1 = lambda t: 1.0 / (1.0 + t * t)
ex1 = 0.5 * np.pi
for n in (8, 16, 24):
    xgl, wgl = golub_welsch(n)
    xcc, wcc = clenshaw_curtis(n)
    egl = abs(wgl @ f1(xgl) - ex1)
    ecc = abs(wcc @ f1(xcc) - ex1)
    print(f"Quad 1/(1+x^2) n={n:2d}: "
          f"GL={egl:.2e} CC={ecc:.2e}")
assert egl < 1e-14 and ecc < 1e-12

# 实验 D: 端点奇性积分代换修复
ex_s = 0.5 * np.pi
for n in (4, 8, 16):
    y, w = golub_welsch(n)
    t, wt = 0.5 * (y + 1.0), 0.5 * w
    eraw = abs(wt @ (1.0 / (np.sqrt(t) * (1.0 + t))) - ex_s)
    esub = abs(wt @ (2.0 / (1.0 + t * t)) - ex_s)
    print(f"Sing n={n:2d}: raw={eraw:.2e} sub={esub:.2e}")
assert eraw > 0.05 and esub < 1e-14
```

**实际运行输出与解读**：

```text
Runge n=10: Equi=1.92e+00 Cheb=1.32e-01
Runge n=20: Equi=5.98e+01 Cheb=1.77e-02
Runge n=40: Equi=1.05e+05 Cheb=3.40e-04
Runge AAA(deg=2): err=1.11e-15
|x| deg= 6: Cheb=9.73e-02 AAA=7.09e-02
|x| deg=12: Cheb=4.95e-02 AAA=7.32e-03
|x| deg=20: Cheb=2.98e-02 AAA=6.18e-05
Quad 1/(1+x^2) n= 8: GL=1.91e-06 CC=9.77e-06
Quad 1/(1+x^2) n=16: GL=1.45e-12 CC=5.30e-10
Quad 1/(1+x^2) n=24: GL=4.44e-16 CC=1.34e-13
Sing n= 4: raw=1.95e-01 sub=9.63e-06
Sing n= 8: raw=1.03e-01 sub=3.53e-11
Sing n=16: raw=5.28e-02 sub=2.00e-15
```

实测数据与本章定理一致：(1) 在 Runge 函数上，等距插值误差从 $1.92$ 增至 $1.05\times 10^5$；Chebyshev 插值每增 $10$ 阶误差缩小约 $1.2198^{10}\approx 7.3$ 倍（$n=40$ 达 $3.40\times 10^{-4}$）；而自写 AAA 仅用 $3$ 个支撑点（$2$ 次有理式）便以 $1.11\times 10^{-15}$ 精确复现极点结构；(2) 在非光滑 $|x|$ 上，Chebyshev 插值从 $9.73\times 10^{-2}$ 缓慢降至 $2.98\times 10^{-2}$（严格符合 $O(n^{-1})$），而 AAA 在 $20$ 次时误差已降至 $6.18\times 10^{-5}$，这里的误差仅指网格上的最大值。例如本次 $6$ 次逼近的重心分母在约 $-5.56\times10^{-4}$ 与 $-2.48\times10^{-5}$ 处为零，分子非零。检验网格漏过了这两个极点，尽管表中误差只有 $7.09\times10^{-2}$，该次逼近在整个区间上的误差却无界；(3) 在解析被积函数 $\frac{1}{1+x^2}$（$\rho=1+\sqrt{2}\approx 2.414$）上，Gauss–Legendre 在 $n=24$ 时已达到机器精度 $4.44\times 10^{-16}$，而仅具半阶代数精度的 Clenshaw–Curtis 亦达 $1.34\times 10^{-13}$；(4) 对端点奇性积分 $\int_0^1\frac{\mathrm{d} x}{\sqrt{x}(1+x)}$，未代换的 $16$ 点 Gauss–Legendre 误差仍为 $5.28\times 10^{-2}$，经 $x=t^2$ 消除分支奇性后仅 $16$ 点便达 $2.00\times 10^{-15}$。

> [!NOTE] 多维视角与跨卷贯通：极小极大、正交谱与变分样条的统一
> 本章的“插值—求积—样条”三个主题共享同一套分析与代数框架，并与全套六卷前后衔接：
>
> 1. **复分析与泛函接口**：定理 5.6 通过 Joukowski 共形映射与卷三第 7 章 Cauchy 积分，将实轴上的多项式逼近率转化为复平面最近奇点的几何距离；定理 5.17 则是卷三第 12 章 Hilbert 空间正交投影在 Sobolev 半范数 $\int(f'')^2$ 上的具体体现。
> 2. **数值线性代数与 Krylov 接口**：定理 5.2 的 Chebyshev 极小极大性质正是第 3 章共轭梯度法（CG）证明 $\bigl(\frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}\bigr)^k$ 收敛率的核心引理；而定理 5.12 中的对称三对角 Jacobi 矩阵，与第 3 章对称 Lanczos 迭代生成的三对角矩阵在代数上完全同构——Lanczos 求矩阵函数二次型 $v^T f(A)v$ 本质上就是在矩阵谱测度上执行 Gauss 求积。
> 3. **偏微分方程与机器学习接口**：B-样条的局部紧支性、单位分解与带状矩阵结构，直接构成第 9 章有限元方法（FEM）与等几何分析的基函数原型；而 Holladay 最小弯曲能量变分问题将在第 6 章推广为一般再生核 Hilbert 空间（RKHS）中的平滑样条与核岭回归表示定理。

## 本章习题

1. **5.1** **[基础]**  由三项递推写出四次 Chebyshev 多项式 $T_4(x)$ 及其首一形式 $\widetilde{T}_4(x)=2^{-3}T_4(x)$，列出全部 $5$ 个等振荡极值点；并利用定理 5.2 证明对任意实数 $c_0,c_2$ 恒有 $\max_{x\in[-1,1]}|x^4 - c_2 x^2 - c_0| \ge \frac{1}{8}$。
2. **5.2** **[基础]**  写出 $[-1,1]$ 上常权 Legendre 多项式的 $2\times 2$ 与 $3\times 3$ Jacobi 矩阵 $J_2, J_3$，直接用定理 5.12（Golub–Welsch 特征分解）求出 $2$ 点与 $3$ 点 Gauss–Legendre 求积的全部节点与权重。
3. **5.3** **[进阶]**  设 $f\in C^{2n}([a,b])$，记 $\widetilde{p}_n$ 为 $n$ 次首一正交多项式，$x_1,\dots,x_n$ 为其零点。利用 Hermite 插值多项式 $H_{2n-1}\in\mathcal{P}_{2n-1}$（满足 $H_{2n-1}(x_j)=f(x_j)$ 且 $H'_{2n-1}(x_j)=f'(x_j)$），证明 $n$ 点 Gauss 求积的精确余项公式：存在 $\xi\in(a,b)$ 使

$$
\int_a^b f(x)w(x)\,\mathrm{d} x - \sum_{j=1}^n w_j f(x_j)
    = \frac{f^{(2n)}(\xi)}{(2n)!}\int_a^b \bigl[\widetilde{p}_n(x)\bigr]^2 w(x)\,\mathrm{d} x.
$$
4. **5.4** **[进阶]**  对参数 $a>0$，考察函数 $f_a(x)=\frac{1}{1+a^2 x^2}$（$x\in[-1,1]$）。求其最大解析 Bernstein 椭圆参数 $\rho(a)$，给出 $a\to\infty$ 时 $\rho(a)-1$ 的渐近阶，并解释为何随着极点逼近实轴，Chebyshev 插值所需次数按 $O(a\log(1/\varepsilon))$ 线性增长。
5. **5.5** **[挑战]**  设 $f\in C([0,1])$ 满足 Lipschitz 条件 $|f(x)-f(y)|\le L|x-y|$。(1) 证明 Bernstein 多项式满足一致误差界 $\|B_n f - f\|_\infty \le \frac{L}{2\sqrt{n}}$；(2) 取 $f(x)=|x-\frac{1}{2}|$（$L=1$）与偶数 $n=2m$，精确计算 $B_{2m}f(\frac{1}{2}) = \frac{1}{2\cdot 4^m}\binom{2m}{m}$ 并应用 Stirling 公式证明在 Lipschitz 类上收敛阶 $O(n^{-1/2})$ 不可改进。
6. **5.6** **[编程]**  编写自包含 Python 程序，求解三对角弯矩方程 (5.13) 构造 $[0,1]$ 上 $f(x)=\sin(\pi x)$ 在 $m=4,8,16,32$ 等分网格上的自然三次样条 $s_m$。在密网格上测量一致误差 $\|f-s_m\|_\infty$ 以验证 $O(h^4)$ 收敛阶，并用高阶 Gauss–Legendre 求积逐段验证 Holladay 能量勾股恒等式 $J(f)=J(s_m)+J(f-s_m)$。
