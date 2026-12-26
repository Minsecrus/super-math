# 第 11 章 Dirichlet $L$-函数、零点密度估计与临界线矩问题

> [!TIP] 量化素数在算术级数中的均匀分布与零点群统计
> 本章将第 2 章单一 Riemann $\zeta(s)$ 的经典复分析方法推广到整族 Dirichlet $L$-函数 $\{L(s, \chi)\}$，并沿四条主线定量刻画素数在算术级数与短区间中的分布规律：
>
> 1. 由原特征、导子与 Gauss 和 $\tau(\chi)$ 导出 Pólya–Vinogradov 特征和界，经 Poisson 求和证明完备函数 $\Lambda(s,\chi)$ 的解析延拓、函数方程与截断显式公式；
> 2. 建立广义无零点区域与 Page 定理，面对可能存在的实异常零点（Landau–Siegel 零点），完整证明 Siegel 定理并剖析其无效性根源，进而得到 Siegel–Walfisz 一致分布定理以及由 Deuring–Heilbronn 零点排斥支撑的有效 Linnik 最小素数定理；
> 3. 通过大值 Dirichlet 多项式建立 Ingham–Huxley 零点密度界与短区间素数定理，并结合 Vaughan 恒等式与第 12 章算术大筛法完整证明 Bombieri–Vinogradov “平均 GRH”定理（平均分布水平 $\theta = 1/2$）；
> 4. 转向临界线上的统计与增长律：阐述 Hardy–Littlewood 二次矩、Ingham 四次矩、Keating–Snaith 随机矩阵高阶矩预测、Montgomery 对偶关联与 GUE 零点间隔统计（衔接卷七第 4、11 章），并由 Phragmén–Lindelöf 凸性界跃升至 Weyl 差方法、Burgess 特征和界、次凸性界及其与量子唯一遍历性（QUE，衔接卷八第 8 章）的深层联系。

## 11.1 Dirichlet 特征、Gauss 和与 $L(s,\chi)$ 函数方程

在第 2 章中，我们对给定模 $q \ge 1$ 定义了 Dirichlet 特征 $\chi \pmod q$ 与级数 $L(s,\chi) = \sum_{n=1}^\infty \chi(n) n^{-s}$。为了在全体模 $q$ 之间建立整洁的函数方程与正交谱结构，必须剔除可由更小模诱导出的冗余特征，聚焦于不可再约化的原特征。

> [!NOTE] 定义 11.1（原特征、导子与 Gauss 和）
> 设 $\chi$ 为模 $q \ge 1$ 的 Dirichlet 特征。若存在正因子 $d \mid q$ 及模 $d$ 的特征 $\chi_1$，使得对一切满足 $\gcd(n, q) = 1$ 的整数 $n$ 均有 $\chi(n) = \chi_1(n)$，则称 $\chi$ 由 $\chi_1$ **诱导**（induced），并称 $d$ 为 $\chi$ 的一个**诱导模**（inducing modulus）。
>
> 1. 所有诱导模中的最小正整数 $q^* \mid q$ 称为 $\chi$ 的**导子**（conductor）；对应的唯一模 $q^*$ 特征 $\chi^*$ 满足 $\chi = \chi^*\chi_0^{(q)}$（$\chi_0^{(q)}$ 为模 $q$ 主特征），且其 $L$-函数仅差有限个 Euler 因子：
>
> $$
> L(s, \chi) = L(s, \chi^*) \prod_{p \mid q}\!\left(1 - \frac{\chi^*(p)}{p^s}\right). \tag{11.1}
> $$
> 2. 若 $q^* = q$，则称 $\chi$ 为模 $q$ 的**原特征**（primitive character）；记模 $q$ 全体原特征的求和为 $\sum_{\chi\bmod q}^*$。定义 $\chi$ 的**奇偶指标** $\mathfrak{a} \in \{0, 1\}$ 使 $\chi(-1) = (-1)^{\mathfrak{a}}$（$\mathfrak{a}=0$ 称偶特征，$\mathfrak{a}=1$ 称奇特征）。
> 3. 记加法特征 $e(x) \coloneqq e^{2\pi i x}$。对任意整数 $n \in {\mathbb{Z}}$，定义 $\chi$ 的**Gauss 和**（Gauss sum）为
>
> $$
> \tau(n, \chi) \coloneqq \sum_{a \bmod q} \chi(a)\,e\!\left(\frac{an}{q}\right),
>     \qquad
>     \tau(\chi) \coloneqq \tau(1, \chi).
> $$

原特征的 Gauss 和起到离散乘法–加法 Fourier 变换核的作用：它使乘法周期函数 $\chi(n)$ 可精确展开为加法特征 $e(an/q)$ 的线性组合，并直接导出非平凡特征和的经典抵消估计。

> [!IMPORTANT] 命题 11.2（Gauss 和可分离性、模长与 Pólya–Vinogradov 不等式）
> 设 $\chi \pmod q$（$q > 1$）为原特征。则：
>
> 1. **（可分离性与精确模长）** 对一切整数 $n \in {\mathbb{Z}}$ 皆成立
>
> $$
> \tau(n, \chi) = \overline{\chi(n)}\,\tau(\chi),
>     \qquad
>     |\tau(\chi)| = \sqrt{q},
>     \qquad
>     \tau(\bar\chi) = \chi(-1)\,\overline{\tau(\chi)}. \tag{11.2}
> $$
>
>   特别地，反演给出 $\chi(n) = \frac{1}{\tau(\bar\chi)}\sum_{a=1}^{q-1}\overline{\chi(a)}\,e(an/q)$。
> 2. **（Pólya–Vinogradov 不等式）** 对任意整数 $M \in {\mathbb{Z}}$ 与 $N \ge 1$，有
>
> $$
> \left|\sum_{n=M+1}^{M+N} \chi(n)\right| \le 2\sqrt{q}\ln q. \tag{11.3}
> $$
>
>   更一般地，对任意模 $q \ge 3$ 的非主特征 $\chi$（未必本原），均有 $\left|\sum_{n=M+1}^{M+N}\chi(n)\right| \le 4\sqrt{q}\ln q$。

**证明.** (1) 若 $\gcd(n, q) = 1$，令 $b \equiv an \pmod q$ 遍历模 $q$ 缩剩余系，立得 $\tau(n,\chi) = \sum_{b\bmod q}\chi(b n^{-1})e(b/q) = \overline{\chi(n)}\tau(\chi)$。若 $d \coloneqq \gcd(n, q) > 1$，记 $q_1 \coloneqq q/d < q$ 与 $n_1 \coloneqq n/d$。因 $\chi$ 本原，$q_1$ 不是诱导模，故存在与 $q$ 互素的整数 $c \equiv 1 \pmod{q_1}$ 使 $\chi(c) \neq 1$；令 $a \mapsto ca$ 变换求和指标，由 $ca n/q \equiv an/q \pmod 1$ 知 $\tau(n,\chi) = \chi(c)\tau(n,\chi)$，从而 $\tau(n,\chi) = 0 = \overline{\chi(n)}\tau(\chi)$。关系 $\tau(\bar\chi) = \chi(-1)\overline{\tau(\chi)}$ 由 $a \mapsto -a$ 直接验证；而 $|\tau(\chi)| = \sqrt{q}$ 经对 $|\tau(n,\chi)|^2$ 关于 $n \bmod q$ 求和结合正交性导出（完整细节见习题 11.1）。

(2) 将反演式代入 $\sum_{n=M+1}^{M+N}\chi(n)$ 并对等比级数 $\sum_{n=M+1}^{M+N} e(an/q)$ 取绝对值上界 $\frac{1}{|\sin(\pi a/q)|} \le \frac{1}{2\|a/q\|}$，再对 $1 \le a \le q-1$ 求和即得 (11.3)；非原特征经 Möbius 反演归约至导子 $q^*$ 并利用 $2^{\omega(q/q^*)} \le 2\sqrt{q/q^*}$ 完成推广（详证见习题 11.2）。 $\blacksquare$

借助原特征 Gauss 和的可分离性 (11.2)，可将 Riemann 对 $\zeta(s)$ 的 $\theta$-函数 Poisson 求和论证精确推广至任意原特征的完备 $L$-函数。

> [!IMPORTANT] 定理 11.3（完备 Dirichlet $L$-函数的解析延拓与函数方程）
> 设 $\chi \pmod q$（$q > 1$）为奇偶指标为 $\mathfrak{a} \in \{0, 1\}$ 的原特征。定义**完备 $L$-函数**（completed $L$-function）为
>
> $$
> \Lambda(s, \chi) \coloneqq \left(\frac{q}{\pi}\right)^{\frac{s+\mathfrak{a}}{2}} \Gamma\!\left(\frac{s+\mathfrak{a}}{2}\right) L(s, \chi). \tag{11.4}
> $$
>
> 则 $\Lambda(s, \chi)$ 可解析延拓为复平面 ${\mathbb{C}}$ 上的 $1$ 阶整函数，且满足函数方程
>
> $$
> \Lambda(s, \chi) = \varepsilon(\chi)\,\Lambda(1 - s, \bar\chi),
>   \qquad
>   \varepsilon(\chi) \coloneqq \frac{\tau(\chi)}{i^{\mathfrak{a}}\sqrt{q}}, \tag{11.5}
> $$
>
> 其中**根数**（root number）$\varepsilon(\chi)$ 满足 $|\varepsilon(\chi)| = 1$ 及 $\varepsilon(\chi)\varepsilon(\bar\chi) = 1$。

**证明.** 对 $t > 0$，引入特征 $\theta$-级数

$$
\theta(t, \chi) \coloneqq \sum_{n=-\infty}^{\infty} n^{\mathfrak{a}}\,\chi(n)\,e^{-\pi n^2 t / q}
  = 2\sum_{n=1}^{\infty} n^{\mathfrak{a}}\,\chi(n)\,e^{-\pi n^2 t / q}
$$

（因 $q > 1$ 故 $\chi(0) = 0$，且 $n^{\mathfrak{a}}\chi(n)$ 恒为偶函数）。对 $\operatorname{Re} s > 1$，逐项取 Mellin 变换（变元代换 $u = \pi n^2 t/q$）得

$$
\int_0^\infty \theta(t, \chi)\,t^{\frac{s+\mathfrak{a}}{2}}\,\frac{\mathrm{d} t}{t}
  = 2\sum_{n=1}^{\infty} \frac{\chi(n)}{n^s}\left(\frac{q}{\pi}\right)^{\frac{s+\mathfrak{a}}{2}}\Gamma\!\left(\frac{s+\mathfrak{a}}{2}\right)
  = 2\Lambda(s, \chi). \tag{11.6}
$$

接下来建立 $\theta(t,\chi)$ 在 $t \mapsto t^{-1}$ 下的模变换律。将求和指标按模 $q$ 剩余类写成 $n = kq + r$（$0 \le r < q,\ k \in {\mathbb{Z}}$），置 $f_r(u) \coloneqq (qu+r)^{\mathfrak{a}} e^{-\pi q t (u + r/q)^2} \in \mathcal{S}({\mathbb{R}})$。作平移 $y = u + r/q$ 计算其 Fourier 变换：

$$
\begin{aligned}
\widehat{f_r}(m)
  &= \int_{-\infty}^{\infty} (qy)^{\mathfrak{a}} e^{-\pi q t y^2} e^{-2\pi i m (y - r/q)}\,\mathrm{d} y \\
  &= e\!\left(\frac{mr}{q}\right)\frac{q^{\mathfrak{a}}}{i^{\mathfrak{a}}\,(qt)^{\mathfrak{a} + 1/2}}\,m^{\mathfrak{a}}\,e^{-\pi m^2 / (qt)}
\end{aligned}
$$

（其中 $\mathfrak{a}=0$ 直接用标准高斯积分，$\mathfrak{a}=1$ 对 $\int e^{-\pi\alpha y^2 - 2\pi i \xi y}\,\mathrm{d} y = \alpha^{-1/2}e^{-\pi\xi^2/\alpha}$ 关于 $\xi$ 求导并除以 $-2\pi i$ 即得）。应用 ${\mathbb{R}}$ 上的 Poisson 求和公式 $\sum_{k\in{\mathbb{Z}}} f_r(k) = \sum_{m\in{\mathbb{Z}}}\widehat{f_r}(m)$，再乘以 $\chi(r)$ 对 $r \bmod q$ 求和，并代入 (11.2) 的 $\tau(m,\chi) = \overline{\chi(m)}\tau(\chi)$，立得

$$
\theta(t, \chi) = \frac{\tau(\chi)}{i^{\mathfrak{a}}\sqrt{q}}\,t^{-\mathfrak{a}-\frac{1}{2}}\,\theta(t^{-1}, \bar\chi)
  = \varepsilon(\chi)\,t^{-\mathfrak{a}-\frac{1}{2}}\,\theta(t^{-1}, \bar\chi). \tag{11.7}
$$

将 (11.6) 的积分拆为 $\int_0^1 + \int_1^\infty$，对 $\int_0^1$ 作代换 $t \mapsto t^{-1}$ 并代入 (11.7)，得到对一切 $\operatorname{Re} s > 1$ 成立的积分表示：

$$
2\Lambda(s, \chi)
  = \int_1^\infty \theta(t, \chi)\,t^{\frac{s+\mathfrak{a}}{2}}\,\frac{\mathrm{d} t}{t}
  + \varepsilon(\chi)\int_1^\infty \theta(t, \bar\chi)\,t^{\frac{1-s+\mathfrak{a}}{2}}\,\frac{\mathrm{d} t}{t}. \tag{11.8}
$$

因 $t \ge 1$ 时 $|\theta(t,\chi)| \ll_q e^{-\pi t/q}$ 呈指数衰减，右端两个积分在 ${\mathbb{C}}$ 的任意紧子集上一致绝对收敛，故 $\Lambda(s,\chi)$ 延拓为整函数。由 (11.2) 有 $|\varepsilon(\chi)| = 1$ 与 $\varepsilon(\chi)\varepsilon(\bar\chi) = \frac{\chi(-1)|\tau(\chi)|^2}{(-1)^{\mathfrak{a}}q} = 1$；在 (11.8) 中以 $(1-s, \bar\chi)$ 替换 $(s, \chi)$ 并乘以 $\varepsilon(\chi)$，两项恰好互换，即得函数方程 (11.5)。最后由 Stirling 估计与 (11.8) 知 当 $|s|$ 充分大时 $|\Lambda(s,\chi)| \le \exp(C_q|s|\ln(|s|+2))$，而实轴上 $L(\sigma,\chi)\to1$，故 $\ln|\Lambda(\sigma,\chi)|\sim\frac12\sigma\ln\sigma$，从而 $\Lambda(s,\chi)$ 为 $1$ 阶整函数。 $\blacksquare$

上述 Poisson 求和与 Mellin 变换之间的对偶结构可凝练为如下交换图（记 $\mathcal{M}$ 为 Mellin 变换 $g \mapsto \int_0^\infty g(t)t^{(s+\mathfrak{a})/2}\frac{\mathrm{d} t}{t}$）：

![矢量示意图](./figures/tikz-a938f1937a.svg)

在第 10 章的 Adèle 框架下，这一对称性正是 ${\mathbb{A}}_{\mathbb{Q}}$ 上整体 Poisson 求和与局部根数乘积 $\varepsilon(\chi) = \prod_v \varepsilon_v(1/2,\chi_v,\psi_v)$ 的经典投影。

#### 例 11.4（实原特征的 Gauss 和、根数与虚二次域类数公式）

对二次特征，Gauss 确定了二次 Gauss 和的精确符号：一切实原特征 $\chi \pmod q$ 皆满足 $\tau(\chi) = i^{\mathfrak{a}}\sqrt{q}$，从而根数恒为 $\varepsilon(\chi) = +1$，即 $\Lambda(s, \chi) = \Lambda(1-s, \chi)$。例如：

- $q = 4$ 的奇特征 $\chi_{-4}$（$\chi_{-4}(1)=1, \chi_{-4}(3)=-1$）：$\tau(\chi_{-4}) = e(1/4) - e(3/4) = 2i = i\sqrt{4}$，故 $\varepsilon(\chi_{-4}) = 1$；
- $q = 5$ 的偶特征 $\chi_5(n) = \left(\frac{n}{5}\right)$：$\tau(\chi_5) = 2\cos(2\pi/5) - 2\cos(4\pi/5) = \sqrt{5}$，故 $\varepsilon(\chi_5) = 1$；
- $q = 8$ 的奇特征 $\chi_{-8}$（$1,3 \mapsto 1$；$5,7 \mapsto -1$）：$\tau(\chi_{-8}) = 2i(\sin\frac{\pi}{4} + \sin\frac{3\pi}{4}) = 2\sqrt{2}\,i = i\sqrt{8}$，$\varepsilon(\chi_{-8}) = 1$。

结合第 8 章虚二次域 ${\mathbb{Q}}(\sqrt{D})$（基本判别式 $D < 0$，单位根阶 $w(D) = 6, 4, 2$ 分别对应 $D = -3, -4, D < -4$）的类数 $h(D)$ 与 Dedekind $\zeta$-函数分解 $\zeta_{{\mathbb{Q}}(\sqrt{D})}(s) = \zeta(s)L(s, \chi_D)$，计算 $s=1$ 留数即得 **Dirichlet 类数公式**：

$$
L(1, \chi_D) = \frac{2\pi\, h(D)}{w(D)\sqrt{|D|}}
  = -\frac{\pi}{|D|^{3/2}}\sum_{a=1}^{|D|-1} a\,\chi_D(a) \tag{11.9}
$$

（后一有限和由 $\chi_D$ 离散 Fourier 展开与 $\tau(\chi_D) = i\sqrt{|D|}$ 推出，见习题 11.3）。该公式将解析量 $L(1, \chi_D)$ 与代数不变量 $h(D) \ge 1$ 刚性锁死，直接导出平凡下界 $L(1, \chi_D) \ge \frac{\pi}{3\sqrt{|D|}}$；然而这一 $q^{-1/2}$ 级下界尚远弱于第 11.2 节即将证明的 Siegel 定理。

因 $\Lambda(s,\chi)$ 为 $1$ 阶整函数且由第 2 章知 $L(1+it, \chi) \neq 0$，按函数方程其全部**非平凡零点**（nontrivial zeros）$\rho = \beta + i\gamma$ 均位于开临界带 $0 < \beta < 1$ 内，且成对满足 $\rho \leftrightarrow 1 - \bar\rho$（对实特征还满足 $\rho \leftrightarrow \bar\rho$）。类似于第 2 章对 $\zeta(s)$ 的 Hadamard 分解与 Perron 围道平移，可立即得到原特征 $L$-函数的对数导数展开与算术级数显式公式。

> [!IMPORTANT] 命题 11.5（Hadamard 乘积与算术级数截断显式公式）
> 设 $\chi \pmod q$（$q > 1$）为原特征，记 $\psi(x, \chi) \coloneqq \sum_{n\le x}\Lambda(n)\chi(n)$。则：
>
> 1. 存在仅依赖 $\chi$ 的复常数 $B(\chi)$ 满足 $\operatorname{Re} B(\chi) = -\sum_\rho \operatorname{Re}\frac{1}{\rho}$，使得对一切 $s \in {\mathbb{C}}$ 有
>
> $$
> -\frac{L'(s,\chi)}{L(s,\chi)}
>     = \frac{1}{2}\ln\frac{q}{\pi} + \frac{1}{2}\frac{\Gamma'}{\Gamma}\!\left(\frac{s+\mathfrak{a}}{2}\right)
>       - B(\chi) - \sum_\rho \left(\frac{1}{s-\rho} + \frac{1}{\rho}\right), \tag{11.10}
> $$
>
>   且在任意高 $T \ge 2$ 处的零点计数满足 $N(T, \chi) \coloneqq \#\{\rho : |\gamma| \le T\} = \frac{T}{\pi}\ln\frac{qT}{2\pi e} + O(\ln(qT))$，单位区间零点数 $N(T+1,\chi) - N(T,\chi) \ll \ln(q(|T|+2))$。
> 2. 对一切 $2 \le T \le x$，有截断显式公式
>
> $$
> \psi(x, \chi) = -\sum_{\substack{|\gamma| \le T\\ \beta \ge 1/4}} \frac{x^\rho}{\rho}
>       + O\!\left(\frac{x\ln^2(qx)}{T} + x^{1/4}\ln^2(qx)\right), \tag{11.11}
> $$
>
>   其中隐含常数绝对有效（不依赖 $q, x, T$）。

**证明要点.** (1) 对 $1$ 阶整函数 $\Lambda(s,\chi) = e^{A(\chi)+B(\chi)s}\prod_\rho (1-s/\rho)e^{s/\rho}$ 取对数导数得 (11.10)；由函数方程 (11.5) 得 $\Lambda'(s,\chi)/\Lambda(s,\chi) = -\Lambda'(1-s,\bar\chi)/\Lambda(1-s,\bar\chi)$，结合 $\overline{\Lambda(\bar s,\bar\chi)} = \Lambda(s,\chi)$ 比较 $s$ 与 $1-\bar s$ 处实部并利用零点对称性 $\rho\leftrightarrow 1-\bar\rho$ 即得 $\operatorname{Re} B(\chi) = -\sum_\rho \operatorname{Re}\frac{1}{\rho}$。辐角原理沿矩形 $[-1, 2]\times[-T, T]$ 与 Stirling 公式给出 $N(T,\chi)$ 的主项与余项。

(2) 对 $-\frac{L'(s,\chi)}{L(s,\chi)}$ 应用第 2 章的截断 Perron 公式（取横线 $\sigma = 1 + 1/\ln x$ 并将围道左移至 $\operatorname{Re} s = 1/4$ 或 $-1/2$，在水平边 $|\operatorname{Im} s| = T^*$ 微调 $T^* \in [T, T+1]$ 以避开零点，利用 (1) 的零点间距界控制水平边积分），收集 $\beta \ge 1/4$ 处的留数 $-x^\rho/\rho$；而全部 $\beta < 1/4$ 零点（含可能极近 $0$ 的对称零点 $\rho = 1 - \beta_1$，其留数 $-x^\rho/\rho$ 与 $s=0$ 处留数中的 $+1/\rho$ 合并为 $-\frac{x^\rho - 1}{\rho}$）的总贡献受 $O(x^{1/4}\ln^2(qx))$ 吸收。 $\blacksquare$

对等差数列计数函数 $\psi(x; q, a) \coloneqq \sum_{n\le x,\, n\equiv a\pmod q}\Lambda(n)$（$\gcd(a,q)=1$），特征正交性给出分解

$$
\psi(x; q, a) = \frac{\psi(x, \chi_0)}{\varphi(q)} + \frac{1}{\varphi(q)}\sum_{\substack{\chi\bmod q\\ \chi\neq\chi_0}} \overline{\chi(a)}\,\psi(x, \chi), \tag{11.12}
$$

且由 (11.1) 知诱导特征与原特征之差至多来自 $p \mid q$ 的素数幂，仅造成误差 $|\psi(x,\chi) - \psi(x,\chi^*)| \le \sum_{p^k\le x,\, p\mid q}\ln p \le \frac{\ln q}{\ln 2}\ln x$。由此，控制 $\psi(x; q, a) - x/\varphi(q)$ 的一致误差界完全归结为研究整族原特征 $L(s,\chi)$ 在 $\operatorname{Re} s = 1$ 左侧的无零点区域与零点密度。

## 11.2 Landau–Siegel 零点与 Siegel–Walfisz 定理

将第 2 章 $\zeta(s)$ 的经典无零点区域推广至 $L(s, \chi)$ 时，复特征情形完全顺畅，但实特征在实轴 $t = 0$ 附近会出现本质障碍：三角不等式 $3 + 4\cos\theta + \cos(2\theta) \ge 0$ 中 $L(s, \chi^2) = L(s, \chi_0)$ 在 $s = 1$ 处也出现一阶极点，使极点总阶由 $3$ 升为 $4$，恰与可能存在的实零点抵消。这一障碍引出解析数论中尚未解决的核心困难——Landau–Siegel 零点。

> [!IMPORTANT] 定理 11.6（Dirichlet $L$-函数的无零点区域与 Page 定理）
> 1. **（单模广义无零点区域）** 存在绝对有效常数 $c_1 > 0$，使得对任意模 $q \ge 1$ 与任意特征 $\chi \pmod q$，$L(s, \chi)$ 在区域
>
> $$
> \sigma \ge 1 - \frac{c_1}{\ln\bigl(q(|t| + 2)\bigr)} \tag{11.13}
> $$
>
>   内至多只有一个零点；若存在这样的零点 $\beta_1$，则 $\chi$ 必为实特征（$\chi^2 = \chi_0, \chi \neq \chi_0$），且 $\beta_1$ 必为实单零点，称为 **Landau–Siegel 零点**（Landau–Siegel zero，或异常零点）。
> 2. **（Page 定理）** 存在绝对有效常数 $c_2 > 0$，使得对任意 $Q \ge 2$，在全部导子 $q \le Q$ 的原特征族中，乘积 $\prod_{q\le Q}\prod_{\chi\bmod q}^* L(s, \chi)$ 在区域
>
> $$
> \sigma \ge 1 - \frac{c_2}{\ln\bigl(Q(|t| + 2)\bigr)}
> $$
>
>   内至多只有一个零点（必为某个唯一实原特征 $\chi_1 \pmod{q_1}$ 的实单零点 $\beta_1$）。

**证明.** 由 (11.1) 不失一般性设 $\chi \pmod q$ 为非主原特征。先据 (11.10) 与 Stirling 公式 $\operatorname{Re}\frac{\Gamma'}{\Gamma}(z) = \ln|z| + O(1)$ 及 $\operatorname{Re} B(\chi) = -\sum_\rho \operatorname{Re}\frac{1}{\rho}$，对一切 $s = \sigma + it$（$1 < \sigma \le 2$）成立有效不等式

$$
-\operatorname{Re}\frac{L'(\sigma + it, \chi)}{L(\sigma + it, \chi)}
  \le C_0 \ln\bigl(q(|t|+2)\bigr) - \sum_\rho \operatorname{Re}\frac{1}{\sigma + it - \rho}, \tag{11.14}
$$

其中由于 $0 < \beta < 1 < \sigma$，和式内每一项 $\operatorname{Re}\frac{1}{\sigma + it - \rho} = \frac{\sigma - \beta}{(\sigma - \beta)^2 + (t - \gamma)^2}$ 皆严格为正。

(1) *情形 A：$\chi$ 为复特征，或 $\chi$ 为实特征且 $|t| \ge \frac{1}{2}(\sigma - 1)$。* 记 $\mathcal{L} \coloneqq \ln(q(|t|+2))$。利用 $3 + 4\cos\theta + \cos 2\theta \ge 0$ 得对 $\sigma > 1$ 有

$$
-3\frac{\zeta'(\sigma)}{\zeta(\sigma)} - 4\operatorname{Re}\frac{L'(\sigma+it,\chi)}{L(\sigma+it,\chi)}
  - \operatorname{Re}\frac{L'(\sigma+2it,\chi^2)}{L(\sigma+2it,\chi^2)} \ge 0.
$$

设 $\rho = \beta + it$ 为 $L(s,\chi)$ 的零点。对三项分别应用 $-\frac{\zeta'(\sigma)}{\zeta(\sigma)} \le \frac{1}{\sigma-1} + C_0$ 与 (11.14)（仅保留 $\rho$ 一项，其余正项舍去）。对第三项：若 $\chi^2 \neq \chi_0$ 则 $L(s,\chi^2)$ 在 $s=1$ 无极点；若 $\chi^2 = \chi_0$，因 $|t| \ge \frac{1}{2}(\sigma - 1)$，极点贡献满足

$$
\operatorname{Re}\frac{1}{\sigma - 1 + 2it} = \frac{\sigma - 1}{(\sigma - 1)^2 + 4t^2} \le \frac{1}{2(\sigma - 1)}.
$$

故两种情形下极点总系数均不超过 $3 + \frac{1}{2} = \frac{7}{2} < 4$，于是

$$
\frac{4}{\sigma - \beta} \le \frac{7/2}{\sigma - 1} + C_1 \mathcal{L}.
$$

增大 $C_1$ 使其不小于下文的 $C_2$，取 $\sigma = 1 + \frac{1}{4C_1\mathcal{L}}$，整理得 $\frac{4}{\sigma - \beta} \le 15 C_1\mathcal{L}$，即 $\sigma - \beta \ge \frac{4}{15 C_1\mathcal{L}}$，从而 $1 - \beta \ge (\frac{4}{15} - \frac{1}{4})\frac{1}{C_1\mathcal{L}} = \frac{1}{60 C_1\mathcal{L}}$。

*情形 B：$\chi$ 为实特征且 $|\gamma| < \frac{1}{2}(\sigma - 1)$。* 考察辅助乘积 $G(s) \coloneqq \zeta(s)L(s,\chi)$，其对数导数 $-\frac{G'(\sigma)}{G(\sigma)} = \sum_{n=1}^\infty \Lambda(n)(1+\chi(n))n^{-\sigma} \ge 0$ 对一切 $\sigma > 1$ 非负。代入 (11.14) 得

$$
\sum_{\rho} \operatorname{Re}\frac{1}{\sigma - \rho} \le \frac{1}{\sigma - 1} + C_2 \ln q.
$$

若 $L(s,\chi)$ 存在非实共轭零点对 $\beta \pm i\gamma$（$0 < |\gamma| < \frac{1}{2}(\sigma - 1)$），则二者共同贡献 $\frac{2(\sigma-\beta)}{(\sigma-\beta)^2 + \gamma^2} \ge \frac{2(\sigma-\beta)}{(\sigma-\beta)^2 + \frac{1}{4}(\sigma-\beta)^2} = \frac{8}{5(\sigma-\beta)}$；因 $\frac{8}{5} > 1$，取 $\sigma = 1 + \frac{1}{4C_2\ln q}$ 同样导出 $1 - \beta \ge \frac{c_1}{\ln q}$。同理，若存在两个实零点 $\beta_1 \ge \beta_2$（计重数），则 $\frac{2}{\sigma - \beta_2} \le \frac{1}{\sigma-\beta_1} + \frac{1}{\sigma-\beta_2} \le \frac{1}{\sigma-1} + C_2\ln q$，仍导出 $1 - \beta_2 \ge \frac{c_1}{\ln q}$。故在 (11.13) 内至多容许一个实单零点 $\beta_1$。

(2) 对两个互异实原特征 $\chi_1 \pmod{q_1}$ 与 $\chi_2 \pmod{q_2}$（$q_1, q_2 \le Q$），考察系数非负的乘积

$$
\zeta(s)L(s,\chi_1)L(s,\chi_2)L(s,\chi_1\chi_2),
$$

并将 $\chi_1\chi_2$ 归约为其原特征，即可证明二者不能同时拥有大于 $1 - c_2/\ln Q$ 的实零点（完整定量证明留作习题 11.5）。 $\blacksquare$

Page 定理的常数 $c_2$ 完全有效，但它只能说明例外实零点“至多一个”，无法排除那唯一可能存在的 $\beta_1$ 极度逼近 $1$。若想将 $1 - \beta_1$ 从平庸的 $q^{-1/2}$ 推进至任意小负幂 $q^{-\varepsilon}$，则必须动用著名的 Siegel 定理。

> [!IMPORTANT] 定理 11.7（Siegel 定理）
> 对任意 $\varepsilon > 0$，存在常数 $C(\varepsilon) > 0$ 与 $C'(\varepsilon) > 0$，使得对一切实原特征 $\chi \pmod q$（$q > 1$）均成立
>
> $$
> L(1, \chi) \ge \frac{C(\varepsilon)}{q^\varepsilon},
>   \qquad
>   1 - \beta_1 \ge \frac{C'(\varepsilon)}{q^\varepsilon} \tag{11.15}
> $$
>
> （其中 $\beta_1$ 为 $L(s,\chi)$ 的任意实零点）。

**证明.** 不失一般性设 $\varepsilon \in (0, 1/2)$。给定任意两个互异实原特征 $\chi_1 \pmod{q_1}$ 与 $\chi_2 \pmod{q_2}$，构造四重乘积（即双二次域的 Dedekind $\zeta$-函数，最多差有限个 Euler 因子）：

$$
F(s) \coloneqq \zeta(s)\,L(s,\chi_1)\,L(s,\chi_2)\,L(s,\chi_1\chi_2) = \sum_{n=1}^{\infty} \frac{a_n}{n^s} \qquad (\operatorname{Re} s > 1).
$$

先核验系数非负性：对 $\operatorname{Re} s > 1$，

$$
\ln F(s) = \sum_{p}\sum_{k=1}^{\infty} \frac{\bigl(1 + \chi_1(p^k)\bigr)\bigl(1 + \chi_2(p^k)\bigr)}{k\,p^{ks}},
$$

因 $\chi_1(p^k), \chi_2(p^k) \in \{-1, 0, 1\}$，每一项系数均 $\ge 0$；取指数得 $a_n \ge 0$ 且 $a_1 = 1$。又因 $\chi_1 \neq \chi_2$，特征 $\chi_1\chi_2 \pmod{q_1 q_2}$ 非主，故 $F(s)$ 在 ${\mathbb{C}}$ 上亚纯且仅在 $s = 1$ 处有一阶极点，留数为

$$
\lambda \coloneqq \operatorname{Res}_{s=1} F(s) = L(1,\chi_1)\,L(1,\chi_2)\,L(1,\chi_1\chi_2) > 0.
$$

于是 $H(s) \coloneqq F(s) - \frac{\lambda}{s-1}$ 为整函数。在圆盘 $|s - 2| \le 3/2$（落在 $\operatorname{Re} s \ge 1/2$ 内）上对任意非主特征 $\psi \pmod k$ 作分部求和：

$$
L(s, \psi) = \sum_{n\le k}\frac{\psi(n)}{n^s} + s\int_k^\infty \frac{S_\psi(u) - S_\psi(k)}{u^{s+1}}\,\mathrm{d} u,
$$

结合平凡界 $|S_\psi(u)| \le k$ 与 $|s| \le 7/2$ 得 $|L(s,\psi)| \ll \sqrt{k}$；再结合圆周 $|s-2| = 3/2$ 上 $|\zeta(s)| \ll 1$ 与 $|s-1| \ge 1/2$，得一致上界

$$
M \coloneqq \max_{|s-2|=3/2} |H(s)| \le C_0\, q_1 q_2,
$$

其中 $C_0 > 0$ 为绝对常数。在 $s = 2$ 处将 $H(s)$ 展开为幂级数：因 $F(s) = \sum_{m=0}^\infty b_m (2-s)^m$（其中 $b_m \coloneqq \frac{1}{m!}\sum_{n=1}^\infty a_n (\ln n)^m n^{-2} \ge 0$ 且 $b_0 = F(2) \ge a_1 = 1$），且 $\frac{\lambda}{s-1} = \frac{\lambda}{1 - (2-s)} = \sum_{m=0}^\infty \lambda(2-s)^m$，故

$$
H(s) = \sum_{m=0}^{\infty} (b_m - \lambda)(2 - s)^m.
$$

由 Cauchy 系数估计得 $|b_m - \lambda| \le M (2/3)^m$。对任意 $\beta \in [7/8, 1)$ 与正整数 $N$，将级数在 $m = N$ 处截断：

$$
\begin{aligned}
F(\beta) + \frac{\lambda}{1 - \beta}
  &= \sum_{m=0}^{N-1} b_m(2-\beta)^m - \lambda\frac{(2-\beta)^N - 1}{1-\beta} \\
  &\quad + \sum_{m=N}^{\infty} (b_m - \lambda)(2-\beta)^m.
\end{aligned}
$$

两端消去 $\frac{\lambda}{1-\beta}$，利用 $\sum_{m=0}^{N-1} b_m(2-\beta)^m \ge b_0 \ge 1$，并记 $r \coloneqq \frac{2(2-\beta)}{3} \le \frac{3}{4}$，可得

$$
F(\beta) \ge 1 - \frac{\lambda (2-\beta)^N}{1-\beta} - \frac{M r^N}{1 - r}
  \ge 1 - \frac{\lambda (2-\beta)^N}{1-\beta} - 4M r^N.
$$

选取最小正整数 $N$ 使 $4M r^N \le \frac{1}{2}$。记 $\delta \coloneqq 1 - \beta \in (0, 1/8]$，注意到 $\ln(2-\beta) = \ln(1+\delta) \le \delta$ 而 $\ln(1/r) = \ln(3/2) - \ln(1+\delta) > \frac{1}{4}$，故

$$
(2-\beta)^N \le (2-\beta)(8M)^{\ln(2-\beta)/\ln(1/r)} \le 2(8C_0 q_1 q_2)^{4(1-\beta)}.
$$

因此，只要 $F(\beta) \le 0$，必有绝对常数 $c_0 > 0$ 使

$$
\lambda = L(1,\chi_1)\,L(1,\chi_2)\,L(1,\chi_1\chi_2)
  \ge c_0\,(1-\beta)\,(q_1 q_2)^{-4(1-\beta)}. \tag{11.16}
$$

现在固定 $\varepsilon \in (0, 1/2)$，按如下二分法选定依赖 $\varepsilon$ 的辅助对 $(\chi_1, \beta)$：

- **情形 1**：所有实原特征 $\chi$ 在区间 $[1 - \varepsilon/16, 1)$ 内均无实零点。此时令 $\beta \coloneqq 1 - \varepsilon/16 \ge 7/8$，并任取固定实原特征 $\chi_1 \pmod{q_1}$（如 $q_1 = 4$）。因 $\sigma > 1$ 时各 $L(\sigma,\psi) > 0$，由连续性知对任意 $\chi_2 = \chi \neq \chi_1$ 均有 $L(\beta,\chi_1) > 0$、$L(\beta,\chi) > 0$ 及 $L(\beta,\chi_1\chi) > 0$（注意非本原 Euler 因子 $1 \pm p^{-\beta} > 0$）；而 $\zeta(\beta) = (1 - 2^{1-\beta})^{-1}\sum_{n=1}^\infty (-1)^{n-1}n^{-\beta} < 0$，故 $F(\beta) < 0$。
- **情形 2**：存在某个实原特征 $\chi_1 \pmod{q_1}$ 在 $[1 - \varepsilon/16, 1)$ 内拥有实零点 $\beta_1$。固定此对 $(\chi_1, \beta)$（置 $\beta \coloneqq \beta_1$）。于是对任意异于 $\chi_1$ 的实原特征 $\chi_2 = \chi$，因 $L(\beta, \chi_1) = 0$ 而直接成立 $F(\beta) = 0 \le 0$。

两种情形均保证 $1 - \beta \le \varepsilon/16$ 且 $F(\beta) \le 0$。代入 (11.16) 并结合初等上界 $L(1,\psi) = \sum_{n\le k}\frac{\psi(n)}{n} + \int_k^\infty \frac{S_\psi(u)-S_\psi(k)}{u^2}\,\mathrm{d} u \le 3 + \ln k$（应用于 $\psi = \chi_1\chi \pmod{q_1 q}$），即得

$$
L(1,\chi) \ge \frac{c_0(1-\beta)\,q_1^{-\varepsilon/4}}{L(1,\chi_1)\bigl(3+\ln(q_1 q)\bigr)}\,q^{-\varepsilon/4} \ge C(\varepsilon)\,q^{-\varepsilon}
$$

（调节 $C(\varepsilon) > 0$ 以同时覆盖 $\chi = \chi_1$ 与有限个小模 $q$）。最后推导实零点下界：若 $L(\beta_1, \chi) = 0$ 且 $\beta_1 \in (1 - 1/\ln q, 1)$，由中值定理存在 $\xi \in (\beta_1, 1)$ 使 $L(1,\chi) = (1-\beta_1)L'(\xi, \chi)$；类似分部求和给出 $|L'(\xi,\chi)| \ll \ln^2 q$，从而 $1 - \beta_1 \gg L(1,\chi)/\ln^2 q \gg_\varepsilon q^{-\varepsilon}$。 $\blacksquare$

> **注 11.8（Siegel 无效性的根源与 Tatuzawa 修正）**：
审视上述证明中情形 1 与情形 2 的逻辑分支：常数 $C(\varepsilon)$ 显式依赖辅助特征 $\chi_1 \pmod{q_1}$ 与零点 $\beta_1$ 的位置。然而在尚未证明广义 Riemann 猜想（GRH）的前提下，我们既无法判定情形 2 是否发生，更无法在假设情形 2 发生时给出首个反例模 $q_1$ 与 $1/(1-\beta_1)$ 的显式上界。因此 Siegel 定理中的常数 $C(\varepsilon), C'(\varepsilon)$ 属于典型的**无效常数**（ineffective constant）。与之形成鲜明对照的是：**Tatuzawa 定理**证明，对任意 $\varepsilon\in(0, 1/2)$，若在 $q \ge \max(e^{1/\varepsilon}, e^{11.2})$ 的实原特征族中排除*至多一个*例外模 $q_0$，则对所有其余模 $q$ 均成立显式有效的下界 $L(1,\chi) > 0.655\,\varepsilon\, q^{-\varepsilon}$。

将 Siegel 定理代入显式公式 (11.11) 与正交分解 (11.12)，立即获得模 $q$ 对数多项式增长范围内的等差数列素数一致分布定理。

> [!IMPORTANT] 推论 11.9（Siegel–Walfisz 定理）
> 对任意常数 $A > 0$，存在（无效）常数 $c_A > 0$，使得对一切 $x \ge 2$、$1 \le q \le (\ln x)^A$ 以及 $\gcd(a, q) = 1$ 一致成立
>
> $$
> \psi(x; q, a) = \frac{x}{\varphi(q)} + O_A\!\left(x\exp\!\bigl(-c_A\sqrt{\ln x}\bigr)\right), \tag{11.17}
> $$
>
> 且由分部求和相应成立 $\pi(x; q, a) = \frac{\operatorname{Li}(x)}{\varphi(q)} + O_A\!\bigl(x\exp(-c_A\sqrt{\ln x})\bigr)$。

**证明.** 对 (11.12) 中每个非主特征 $\chi \pmod q$，过渡至其原特征 $\chi^* \pmod{q^*}$（$q^* \le q \le (\ln x)^A$，误差 $O(\ln q\ln x)$），并应用截断显式公式 (11.11)，取 $T \coloneqq \exp(\eta\sqrt{\ln x})$（$\eta > 0$ 适当小）。对所有非异常零点 $\rho = \beta + i\gamma$（$|\gamma| \le T$），由定理 11.6(1) 有 $\beta \le 1 - \frac{c_1}{\ln(qT)} \le 1 - \frac{c_1'}{\sqrt{\ln x}}$，再结合 $N(T,\chi^*) \ll T\ln(qT)$ 与 $\sum_{|\gamma|\le T,\,\beta\ge1/4} |\rho|^{-1} \ll \ln^2(qT)$ 得总和 $\ll x\exp(-c'\sqrt{\ln x})$。若存在异常实零点 $\beta_1$，则在定理 11.7 中取 $\varepsilon \coloneqq \frac{1}{2A}$，得

$$
1 - \beta_1 \ge C'\!\left(\frac{1}{2A}\right) q^{-1/(2A)} \ge C'\!\left(\frac{1}{2A}\right) (\ln x)^{-1/2},
$$

从而 $x^{\beta_1} = x\exp\bigl(-(1-\beta_1)\ln x\bigr) \le x\exp(-C'\sqrt{\ln x})$。主特征项 $\psi(x,\chi_0)$ 依第 2 章素数定理余项估计，汇总即证 (11.17)。 $\blacksquare$

若希望突破 $q \le (\ln x)^A$ 限制并询问等差数列 $a \pmod q$ 中最小素数 $p(q, a)$ 的多项式上界 $q^L$，Siegel–Walfisz 完全失效。值得注意的是，假想的 Landau–Siegel 零点本身具有显著的“零点排斥”效应：若它越接近 $1$，则同一模族下所有其他零点都被推离直线 $\operatorname{Re} s = 1$ 越远，这一现象使得最小素数问题能够得到完全**有效**的多项式界。

> [!IMPORTANT] 定理 11.10（Deuring–Heilbronn 零点排斥与 Linnik 最小素数定理）
> 1. **（Deuring–Heilbronn 现象）** 存在绝对有效常数 $c_3, c_4 > 0$：若实原特征 $\chi_1 \pmod{q_1}$ 拥有实零点 $\beta_1 \in (1/2, 1)$，则对任意模 $q \ge 1$、任意特征 $\chi \pmod q$ 及其任意其他非平凡零点 $\rho = \beta + i\gamma \neq \beta_1$，每当 $\Delta \coloneqq (1-\beta_1)\ln(qq_1(|\gamma|+2)) \le c_4/e$ 时均成立
>
> $$
> 1 - \beta \ge \frac{c_3}{\ln\bigl(q q_1(|\gamma|+2)\bigr)}\,\ln\!\left(\frac{c_4}{\Delta}\right). \tag{11.18}
> $$
> 2. **（Linnik 定理）** 存在绝对有效常数 $L > 0$，使得对一切 $q \ge 2$ 与 $1\le a<q$、$\gcd(a, q) = 1$，算术级数 $\{qk + a : k \ge 0\}$ 中的最小素数满足 $p(q, a) \ll q^L$（可取 $L = 5$）。

**证明要点.** (1) 将 $\zeta(s)$、$L(s,\chi_1)$ 的负对数导数与 $L(s+i\gamma,\chi)$、$L(s+i\gamma,\chi\chi_1)$ 的负对数导数的实部相加。对实数 $s>1$，所得级数的系数 $\Lambda(n)(1+\chi_1(n))(1+\operatorname{Re}(\chi(n)n^{-i\gamma}))$ 非负。对这一组合及其高阶导数，在点 $s = \sigma_0 + i\gamma$（$\sigma_0 > 1$）与 $s = \beta_1$ 之间利用 Turán 幂和法（或正核卷积）建立联系：因 $L(\beta_1,\chi_1) = 0$，极点 $s = 1$ 的贡献被 $(1-\beta_1)$ 因子大幅抑制，迫使任意其他零点 $\rho = \beta + i\gamma$ 必须远离 $\sigma = 1$，从而将标准无零点宽度放大 $\ln(c_4/\Delta)$ 倍。

(2) Linnik 定理综合三大有效支柱，在尺度 $x = q^L$ 上对光滑加权素数和 $\sum_{n\equiv a\pmod q}\Lambda(n) w(n/x)$ 应用显式公式：(i) *无对数零点密度界* $N(\sigma, T; q) \coloneqq \sum_{\chi\bmod q} N(\sigma, T, \chi) \ll (qT)^{C(1-\sigma)}$（$T \ge 1$，不含 $\ln(qT)$ 因子）；(ii) Page 无零点区域；(iii) Deuring–Heilbronn 排斥 (11.18)。若不存在异常零点 $\beta_1 > 1 - \eta/\ln q$，则由 (i) 与 (ii) 对 $L$ 充分大时全部非平凡零点之和严格小于主项 $x/\varphi(q)$ 的一半；若存在异常零点 $\beta_1$，取支于 $(1,2)$ 的非负光滑权 $w$，其 Mellin 变换满足 $W(1)=1$，则主项与异常项合并为 $\frac{x}{\varphi(q)}\bigl(1 - \chi_1(a)W(\beta_1)x^{\beta_1-1}\bigr)$，其下界至少量级 $\min\bigl(1,\, (1-\beta_1)\ln x\bigr)\frac{x}{\varphi(q)}$，而 (iii) 将其余全部零点左推 $\ln\frac{1}{(1-\beta_1)\ln q}$ 倍，使之仍严格小于缩减后的主项。全程无需 Siegel 定理，故指数 $L$ 完全有效。 $\blacksquare$

## 11.3 零点密度、Vaughan 恒等式与 Bombieri–Vinogradov 定理

虽然目前尚无法排除 $\operatorname{Re} s > 1/2$ 上的零点（RH/GRH），但只要能证明靠近直线 $\operatorname{Re} s = 1$ 的零点极其稀少，便足以导出大批与 RH/GRH 同等威力的算术推论。本节建立零点密度估计与双线性分解方法，并给出 Bombieri–Vinogradov 定理的完整证明。

> [!NOTE] 定义 11.11（零点密度计数函数与密度假设）
> 对 $\sigma \in [1/2, 1]$ 与 $T \ge 2$，定义 $\zeta(s)$ 与 $L(s,\chi)$ 的**零点密度计数函数**（zero-density counting function）分别为
>
> $$
> \begin{aligned}
> N(\sigma, T) &\coloneqq \#\bigl\{\rho = \beta + i\gamma : \zeta(\rho)=0,\ \beta \ge \sigma,\ |\gamma| \le T\bigr\}, \\
>   N^*(\sigma, T; Q) &\coloneqq \sum_{q\le Q}\sum_{\chi\bmod q}^* \#\bigl\{\rho = \beta + i\gamma : L(\rho,\chi)=0,\ \beta \ge \sigma,\ |\gamma| \le T\bigr\}.
> \end{aligned}
> $$
>
> 若对任意 $\varepsilon > 0$ 一致成立 $N(\sigma, T) \ll_\varepsilon T^{2(1-\sigma)+\varepsilon}$（$\frac{1}{2}\le \sigma \le 1$），则称**密度假设**（Density Hypothesis）成立。

估计 $N(\sigma, T)$ 的核心工具是“柔化子零点探测器”与**大值 Dirichlet 多项式**（large-value Dirichlet polynomial）计数界。

> [!IMPORTANT] 定理 11.12（大值 Dirichlet 多项式、Ingham–Huxley 零点密度界与短区间素数）
> 1. **（Halász–Montgomery–Huxley 大值估计）** 设 $D(s) \coloneqq \sum_{N < n \le 2N} a_n n^{-s}$，$G \coloneqq \sum_{N<n\le 2N}|a_n|^2$。若点集 $\{s_r = \sigma_r + it_r\}_{r=1}^R \subset [0,1]\times[-T,T]$ 满足 $1$-良分离（$|t_r - t_{r'}| \ge 1$ 对 $r \neq r'$）且 $|D(s_r)| \ge V > 0$，则
>
> $$
> R \ll \bigl(G N V^{-2} + T G^3 N V^{-6}\bigr)\,(\ln(2NT))^C. \tag{11.19}
> $$
> 2. **（Ingham 与 Huxley 零点密度定理）** 对一切 $\frac{1}{2} \le \sigma \le 1$ 与 $T \ge 2$，一致成立
>
> $$
> N(\sigma, T) \ll T^{\frac{3(1-\sigma)}{2-\sigma}}(\ln T)^5 \quad (\text{Ingham}),
>     \qquad
>     N(\sigma, T) \ll T^{\frac{12}{5}(1-\sigma)}(\ln T)^C \quad (\text{Huxley}). \tag{11.20}
> $$
> 3. **（短区间素数定理）** 若 $N(\sigma, T) \ll T^{A(1-\sigma)}(\ln T)^C$（$A \ge 2$），则对一切满足 $\theta > 1 - 1/A$ 的常数 $\theta$，短区间 $[x, x + x^\theta]$ 内均成立渐近式 $\psi(x + x^\theta) - \psi(x) \sim x^\theta$。特别地，Huxley 界 $A = 12/5$ 无条件导出对任意 $\theta > 7/12$ 成立短区间素数定理（若上式能取 $A=2$，仅损失对数幂，则对应 $\theta>1/2$）。

**证明要点.** (1) 构造对偶算子并结合 Halász 引理与 $|\zeta(it)| \ll (|t|+1)^{1/2}\ln(|t|+2)$，在长为 $T_0$ 的子段上得 Halász–Montgomery 界 $R_0 \ll G N V^{-2}\ln(2N) + R_0 G T_0^{1/2} V^{-2}\ln(2T_0)$。Huxley 将 $[-T, T]$ 细分为长度 $T_0 \asymp V^4/\bigl(G^2\ln^2(2NT)\bigr)$ 的子段，使右端第二项被左端 $R_0$ 吸收而每段满足 $R_0 \ll G N V^{-2}\ln(2N)$，对 $T/T_0 + 1$ 个子段求和立得 (11.19)。

(2) 选取 Möbius 柔化子 $M_X(s) \coloneqq \sum_{n\le X}\mu(n)n^{-s}$，使 $\zeta(s)M_X(s) = 1 + \sum_{n > X} c_n n^{-s}$（其中 $c_n = \sum_{d\mid n,\, d\le X}\mu(d)$）。对任意零点 $\rho = \beta + i\gamma$（$\beta \ge \sigma,\ |\gamma| \ge \ln^2 T$；低位零点总数至多 $O(\ln^3 T)$），由光滑 Mellin 积分 $\frac{1}{2\pi i}\int_{2-i\infty}^{2+i\infty} \zeta(\rho+w)M_X(\rho+w)\Gamma(w)Y^w\,\mathrm{d} w$ 向左移至 $\operatorname{Re} w = 1/2 - \beta$，因 $\zeta(\rho)=0$ 无 $w=0$ 留数，得恒等式

$$
e^{-1/Y} + \sum_{n > X} c_n n^{-\rho} e^{-n/Y}
  = \frac{1}{2\pi i}\int_{\operatorname{Re} w = 1/2-\beta} \zeta(\rho+w)M_X(\rho+w)\Gamma(w)Y^w\,\mathrm{d} w + O(Y^{1-\beta}e^{-c|\gamma|}).
$$

由此每个零点必落入两类之一：I 类零点使某个二进长多项式 $\sum_{N<n\le 2N} c_n n^{-\rho}e^{-n/Y}$（$X < N \le Y\ln^2 T$）取值 $\gg (\ln T)^{-1}$，用 (11.19) 计数（对其高次幂取恰当长度以平衡 $N$ 与 $Y$）；II 类零点使右侧临界线积分 $\gg 1$，结合 $\zeta(\frac{1}{2}+it)$ 的四次矩（定理 11.17）与 Hölder 不等式计数。选取最优参数 $X, Y$ 后，当 $\sigma \ge 3/4$ 时大值界主导，当 $\sigma \le 3/4$ 时 Ingham 的 $\frac{3(1-\sigma)}{2-\sigma} \le \frac{12}{5}(1-\sigma)$ 主导，合并即得全局指数 $12/5$（Guth 与 Maynard 的大值估计给出 $N(\sigma,T)\le T^{30(1-\sigma)/13+o(1)}$，并导出 $\theta > 17/30$ 的结果）。

(3) $\theta\ge1$ 时由素数定理即得。设 $\theta<1$，在第 2 章显式公式中作差并取 $h = x^\theta$、$T = x^{1-\theta}\ln^3 x$：

$$
\frac{\psi(x+h) - \psi(x) - h}{h}
  = -\frac{1}{h}\sum_{|\gamma|\le T}\frac{(x+h)^\rho - x^\rho}{\rho} + O\!\left(\frac{1}{\ln x}\right).
$$

因 $\left|\frac{(x+h)^\rho - x^\rho}{\rho}\right| = \left|\int_x^{x+h} u^{\rho-1}\,\mathrm{d} u\right| \le h x^{\beta - 1}$，由零点对称性及分部积分，归一化和式的绝对值至多为 $O(x^{-1/2}T\ln T)+2\int_{1/2}^{1-\eta(T)} x^{\sigma-1} N(\sigma, T)\,\ln x\,\mathrm{d}\sigma$。代入 $N(\sigma, T) \ll T^{A(1-\sigma)}(\ln T)^C$，被积函数主导项为 $(T^A / x)^{1-\sigma}$；只要 $A(1-\theta) < 1$（即 $\theta > 1 - 1/A$）并配合 Vinogradov–Korobov 无零点区域 $\eta(T) \gg (\ln T)^{-2/3}(\ln\ln T)^{-1/3}$，积分随 $x\to\infty$ 趋于 $0$。 $\blacksquare$

类似地，若将零点密度方法应用到整族 $L(s,\chi)$（$q \le Q$），或更直接地跳过零点而采用双线性分解，便可得到算术级数素数分布的核心定理——Bombieri–Vinogradov 定理。其代数发动机是把难以直接求和的 $\Lambda(n)$ 拆分为 I 型（单变元光滑和）与 II 型（双变元双线性乘积和）的 Vaughan 恒等式。

> [!IMPORTANT] 引理 11.13（Vaughan 恒等式与 Heath-Brown 推广）
> 对任意实参数 $U, V \ge 1$，记截断级数 $F(s) \coloneqq \sum_{m\le U} \Lambda(m) m^{-s}$ 与 $G(s) \coloneqq \sum_{d\le V} \mu(d) d^{-s}$。则对 $\operatorname{Re} s > 1$ 成立恒等式
>
> $$
> -\frac{\zeta'(s)}{\zeta(s)} = F(s) - \zeta'(s)G(s) - \zeta(s)F(s)G(s)
>   + \left(-\frac{\zeta'(s)}{\zeta(s)} - F(s)\right)\bigl(1 - \zeta(s)G(s)\bigr). \tag{11.21}
> $$
>
> 比较两端 $n^{-s}$ 系数，对一切整数 $n > U$ 均有 $\Lambda(n) = a_1(n) + a_2(n) + a_3(n)$，其中
>
> $$
> \begin{aligned}
> a_1(n) &\coloneqq \sum_{\substack{d\ell = n\\ d\le V}} \mu(d)\ln\ell, \qquad
>   a_2(n) \coloneqq -\sum_{\substack{dmk = n\\ d\le V,\, m\le U}} \mu(d)\Lambda(m),  \\
>   a_3(n) &\coloneqq -\sum_{\substack{mk = n\\ m > U,\, k > V}} \Lambda(m)\sum_{\substack{d\mid k\\ d\le V}}\mu(d).
> \end{aligned} \tag{11.22}
> $$
>
> 更一般地，对任意整数 $h \ge 1$，记 $M_y(s) \coloneqq \sum_{d\le y}\mu(d)d^{-s}$，由恒等式 $\frac{\zeta'}{\zeta} = \frac{\zeta'}{\zeta}(1 - \zeta M_y)^h + \sum_{j=1}^h (-1)^{j-1}\binom{h}{j} M_y^j \zeta^{j-1}\zeta'$ 取 $y = x^{1/h}$ 即得 **Heath-Brown 恒等式**，将 $\Lambda(n)$（$n \le x$）表为至多 $2h$ 重因子的多线性卷积。

**证明.** 将 (11.21) 右端末项展开：$-\frac{\zeta'}{\zeta} + \zeta' G - F + \zeta F G$，与前三项相加恰好抵消余项仅剩 $-\frac{\zeta'}{\zeta}$。因 $1 - \zeta(s)G(s)$ 的第 $k$ 项系数 $\mathbf{1}_{k=1} - \sum_{d\mid k,\, d\le V}\mu(d)$ 对一切 $1 \le k \le V$ 恒为零，故末项乘积中仅存 $m > U$ 且 $k > V$ 之项；逐项比对系数即得 (11.22)（完整系数组合界与 I/II 型分解细节见习题 11.4）。 $\blacksquare$

在第 12 章中，我们将由对偶原理证明**算术大筛法不等式**（arithmetic large sieve inequality）：对任意复数列 $\{a_n\}_{M < n \le M+N}$ 与 $Q \ge 1$，有

$$
\sum_{q \le Q}\frac{q}{\varphi(q)}\sum_{\chi\bmod q}^* \left|\sum_{n=M+1}^{M+N} a_n \chi(n)\right|^2
  \le (N + Q^2)\sum_{n=M+1}^{M+N} |a_n|^2. \tag{11.23}
$$

现在我们将 Siegel–Walfisz 定理、Pólya–Vinogradov 界、Vaughan 恒等式与算术大筛法 (11.23) 四者精密咬合，给出 Bombieri–Vinogradov 定理的完整自包含证明。

> [!IMPORTANT] 定理 11.14（Bombieri–Vinogradov 定理）
> 对任意常数 $A > 0$，存在（无效）常数 $B = B(A) > 0$（可取 $B = A + 7$），使得对一切 $x \ge 2$ 及 $Q \coloneqq x^{1/2}(\ln x)^{-B}$ 成立
>
> $$
> \sum_{q \le Q} \max_{y \le x} \max_{\gcd(a,q)=1}
>   \left|\psi(y; q, a) - \frac{y}{\varphi(q)}\right|
>   \ll_A \frac{x}{(\ln x)^A}. \tag{11.24}
> $$

**证明.** **第一步（归约为原特征求和）**。由正交分解 (11.12)，主特征项 $\psi(y,\chi_0) - y$ 由第 2 章素数定理加素因子 $p\mid q$ 误差贡献总和 $\ll \sum_{q\le Q}\frac{1}{\varphi(q)}(x e^{-c\sqrt{\ln x}} + \ln q\ln x) \ll_A x(\ln x)^{-A}$。对其余 $\chi \neq \chi_0$，过渡至诱导原特征 $\chi^* \pmod{q^*}$（$1 < q^* \mid q$），误差 $\ll \sum_{q\le Q}\ln q\ln x \ll Q\ln^2 x \ll x^{1/2}\ln^2 x$。整理同导子 $q^*$ 对应的倍模 $q = r q^* \le Q$，利用 $\varphi(r q^*) \ge \varphi(r)\varphi(q^*)$ 与 $\sum_{r\le Q}\frac{1}{\varphi(r)} \ll \ln Q \le \ln x$，只需证明

$$
\sum_{1 < q \le Q} \frac{1}{\varphi(q)} \sum_{\chi\bmod q}^* \max_{y \le x} |\psi(y, \chi)|
  \ll_A \frac{x}{(\ln x)^{A+1}}. \tag{11.25}
$$

**第二步（小模段由 Siegel–Walfisz 吸收）**。置 $Q_0 \coloneqq (\ln x)^{A+7}$ 与 $U = V \coloneqq (\ln x)^{2A+14}$。对所有满足 $1 < q \le Q_0$ 的模，直接调用推论 11.9（Siegel–Walfisz 定理）得每个 $|\psi(y,\chi)| \ll_A x\exp(-c_A\sqrt{\ln x})$，累加贡献至多 $Q_0 x\exp(-c_A\sqrt{\ln x}) \ll_A x(\ln x)^{-A-1}$。

**第三步（中大模段作二进切分与 Vaughan 分解）**。将区间 $(Q_0, Q]$ 分为 $O(\ln x)$ 个二进段 $(R, 2R]$（$Q_0 \le R \le Q$）。对每个 $R < q \le 2R$ 及原特征 $\chi \pmod q$，按引理 11.13 将 $\psi(y,\chi)$ 拆为四部分：

$$
\psi(y, \chi) = \sum_{n\le \min(y, U)} \Lambda(n)\chi(n) + S_1(y,\chi) + S_2(y,\chi) + S_3(y,\chi),
$$

其中 $S_j(y,\chi) \coloneqq \sum_{U < n \le y} a_j(n)\chi(n)$（$j=1,2,3$）。先处理头部与两个 I 型和：

- *头部*：$|\sum_{n\le \min(y,U)}\Lambda(n)\chi(n)| \le \psi(U) \ll U$，对 $R < q \le 2R$ 按权 $\frac{1}{\varphi(q)}$ 求和（总权 $\sum_{R<q\le 2R} \frac{\varphi^*(q)}{\varphi(q)} \ll R$）仅贡献 $\ll R U \le Q U \ll x^{1/2}(\ln x)^{2A+14}$。
- *I 型和 $S_1, S_2$*：写成

$$
\begin{aligned}
      S_1(y,\chi)&=\sum_{d\le V}\mu(d)\chi(d)\sum_{U/d < \ell \le y/d}(\ln\ell)\chi(\ell),\\
      S_2(y,\chi)&=-\sum_{t\le UV} c_t \chi(t)\sum_{U/t < k \le y/t}\chi(k),
    \end{aligned}
$$

  其中 $|c_t| \le \sum_{m\mid t}\Lambda(m) = \ln t \le \ln x$。对内层和逐个应用分部求和与 Pólya–Vinogradov 界 (11.3)（$\ll R^{1/2}\ln x$），得一致界 $|S_1(y,\chi)| + |S_2(y,\chi)| \ll UV R^{1/2}(\ln x)^2$。按权 $\frac{1}{\varphi(q)}$ 在 $R < q \le 2R$ 上求和，贡献至多

$$
\ll R \cdot UV R^{1/2}(\ln x)^2 \le Q^{3/2} UV(\ln x)^2
    \ll x^{3/4}(\ln x)^{4A+30} \ll_A \frac{x}{(\ln x)^{A+2}}.
$$

**第四步（II 型双线性奇异和 $S_3$：Perron 解耦与算术大筛法）**。记 $b_k \coloneqq \sum_{d\mid k,\, d\le V}\mu(d)$（故 $|b_k| \le \tau(k)$），将 $S_3(y,\chi) = -\sum_{mk\le y,\, m>U,\, k>V}\Lambda(m)b_k\chi(mk)$ 按 $m \in (M, 2M]$ 作 $O(\ln x)$ 段二进切分（$U \le M \le x/V$，对应 $K \coloneqq x/M \ge V$）。将 $x$ 向上取整到下一个半整数，不影响量级。因 $\psi(y,\chi)$ 仅在整数点跳跃，可令 $y\in[0,x]\cap({\mathbb{Z}}+\tfrac12)$。置 $\sigma_0 \coloneqq (\ln x)^{-1}$ 与 $T \coloneqq x^3$，应用截断 Perron 恒等式

$$
\mathbf{1}_{mk < y} = \frac{1}{2\pi i}\int_{\sigma_0 - iT}^{\sigma_0 + iT} \left(\frac{y}{mk}\right)^s \frac{\mathrm{d} s}{s}
  + O\!\left(\frac{e}{T |\ln(y/(mk))|}\right)
$$

解耦条件 $mk < y$ 与 $\max_{y\le x}$：因 $|y - mk| \ge \frac{1}{2}$ 使 $|\ln(y/(mk))| \gg x^{-1}$，余项和为 $O(x^2(\ln x)^2 / T) = O(x^{-1}\ln^2 x)$；主项满足与 $y$ 无关的一致上界

$$
\max_{y\le x} \left|\sum_{\substack{M<m\le 2M,\, V<k\le K\\ mk < y}} \Lambda(m)b_k\chi(mk)\right|
  \le \frac{e}{2\pi}\int_{-T}^{T} |P_M(\chi, t)|\,|Q_K(\chi, t)|\,\frac{\mathrm{d} t}{|\sigma_0 + it|} + O(x^{-1}\ln^2 x),
$$

其中 $P_M(\chi, t) \coloneqq \sum_{M<m\le 2M}\Lambda(m)\chi(m) m^{-\sigma_0 - it}$，$Q_K(\chi, t) \coloneqq \sum_{V<k\le K} b_k\chi(k) k^{-\sigma_0 - it}$。对固定的 $t \in [-T, T]$，提取 $\frac{1}{\varphi(q)} \le \frac{1}{R}\frac{q}{\varphi(q)}$，应用 Cauchy–Schwarz 不等式与算术大筛法 (11.23)：

$$
\begin{aligned}
&\sum_{R < q \le 2R} \frac{1}{\varphi(q)}\sum_{\chi\bmod q}^* |P_M(\chi, t)|\,|Q_K(\chi, t)| \\
  &\le \frac{1}{R}\Bigl((M + 4R^2)\sum_{M<m\le 2M}\Lambda(m)^2\Bigr)^{1/2}
     \Bigl((K + 4R^2)\sum_{V<k\le K}\tau(k)^2\Bigr)^{1/2}.
\end{aligned}
$$

代入基本估计 $\sum_{m\le 2M}\Lambda(m)^2 \ll M\ln x$ 与 $\sum_{k\le K}\tau(k)^2 \ll K(\ln x)^3$，并利用 $MK = x$ 及 $M \ge U,\ K \ge V$，得上界

$$
\ll \left(\frac{x}{R} + x(U^{-1/2} + V^{-1/2}) + x^{1/2}R\right)(\ln x)^2.
$$

对 $t \in [-T, T]$ 积分引入因子 $\int_{-T}^T \frac{\mathrm{d} t}{\sqrt{\sigma_0^2 + t^2}} \ll \ln(T/\sigma_0) \ll \ln x$；再乘以二进参数 $M$ 与 $R$ 各 $O(\ln x)$ 个切片，得到 $S_3$ 在全体 $Q_0 < q \le Q$ 上的总贡献为

$$
\ll \left(\frac{x}{Q_0} + x(U^{-1/2} + V^{-1/2}) + x^{1/2}Q\right)(\ln x)^5.
$$

代入参数 $Q_0 = (\ln x)^{A+7}$、$U = V = (\ln x)^{2A+14}$ 与 $Q = x^{1/2}(\ln x)^{-(A+7)}$，三项皆为 $O(x(\ln x)^{-A-2})$，从而确立 (11.25) 与定理 11.14。 $\blacksquare$

#### 例 11.15（等差数列素数误差的 $q$-平均与 $\sqrt{x}$ 标度）

若假定 GRH，则对每个单独的模 $q \le x$ 均成立 $\max_{(a,q)=1}|\psi(x; q, a) - x/\varphi(q)| \ll \sqrt{x}\ln^2 x$；将该界对 $q \le Q$ 累加得误差总和 $\ll Q\sqrt{x}\ln^2 x$，这恰好要求 $Q \le x^{1/2}(\ln x)^{-A-2}$ 才能压至 $O(x(\ln x)^{-A})$。因此，Bombieri–Vinogradov 定理虽无法排除某个别大模 $q$ 出现异常偏离，却无条件达到了与 GRH 完全相同的**平均分布水平** $\theta = 1/2$，这正是它被称为“平均意义下的 GRH”的精确含义。

> **注 11.16（Elliott–Halberstam 猜想与算术分布极限）**：
定理 11.14 的指数 $Q = x^{1/2 - o(1)}$ 直接源于算术大筛法 (11.23) 中的平方项 $N + Q^2$。**Elliott–Halberstam 猜想**断言分布水平可推进至任意 $\theta < 1$，即对任意 $\varepsilon > 0$ 与 $A > 0$，(11.24) 对 $Q = x^{1-\varepsilon}$ 成立。正如第 12 章将展示的那样，仅凭无条件的 Bombieri–Vinogradov 水平 $\theta = 1/2$ 配合多维筛权重便已足以证明素数有界间隔（$\liminf (p_{n+1} - p_n) \le 246$），在 Elliott–Halberstam 猜想下 Maynard 得到上界 $12$，Polymath 在广义 Elliott–Halberstam 猜想下进一步得到 $6$。

## 11.4 临界线矩、随机矩阵类比、次凸性界与数值实验

除零点在临界带内的横向位置外，$L$-函数沿临界线 $\operatorname{Re} s = \frac{1}{2}$ 的纵向均值（矩）与逐点增长界同样深刻控制着零点统计与算术几何应用。

> [!IMPORTANT] 定理 11.17（临界线矩、随机矩阵预测与 Montgomery 对偶关联）
> 1. **（二、四次矩经典定理）** 当 $T \to \infty$ 时，成立 Hardy–Littlewood 二次矩与 Ingham 四次矩渐近式：
>
> $$
> \int_0^T \left|\zeta\!\left(\frac{1}{2}+it\right)\right|^2 \mathrm{d} t \sim T\ln T,
>     \qquad
>     \int_0^T \left|\zeta\!\left(\frac{1}{2}+it\right)\right|^4 \mathrm{d} t \sim \frac{1}{2\pi^2}\,T(\ln T)^4. \tag{11.26}
> $$
> 2. **（高阶矩与 Keating–Snaith 随机矩阵预测）** 对一般正整数 $k \ge 1$，猜想成立
>
> $$
> \frac{1}{T}\int_0^T \left|\zeta\!\left(\frac{1}{2}+it\right)\right|^{2k}\mathrm{d} t
>     \sim a_k\, g_k\,\frac{(\ln T)^{k^2}}{(k^2)!}, \tag{11.27}
> $$
>
>   其中算术 Euler 乘积因子为
>
> $$
> a_k \coloneqq \prod_p \left(1 - \frac{1}{p}\right)^{k^2}
>     \sum_{m=0}^{\infty}\left(\frac{\Gamma(m+k)}{m!\,\Gamma(k)}\right)^2 p^{-m},
> $$
>
>   而随机矩阵几何因子由 Haar 随机酉矩阵 $U \in U(N)$（CUE 族，$N \sim \ln(T/(2\pi))$）特征多项式 $Z_U(\theta) \coloneqq \det(I - U e^{-i\theta})$ 的 $2k$ 次矩给出：
>
> $$
> g_k = (k^2)!\,\frac{G(k+1)^2}{G(2k+1)} = (k^2)!\prod_{j=0}^{k-1}\frac{j!}{(j+k)!}
> $$
>
>   （$G$ 为 Barnes $G$-函数）。
> 3. **（Montgomery 对偶关联定理与 GUE 间隔猜想）** 假定 RH 成立，定义对偶关联和
>
> $$
> F(\alpha, T) \coloneqq \left(\frac{T}{2\pi}\ln T\right)^{-1}
>     \sum_{0 < \gamma, \gamma' \le T} T^{i\alpha(\gamma - \gamma')}\,\frac{4}{4 + (\gamma - \gamma')^2}.
> $$
>
>   则对 $|\alpha| < 1$ 一致成立 $F(\alpha, T) = (1 + o(1))T^{-2|\alpha|}\ln T + |\alpha| + o(1)$。**Montgomery 对偶关联猜想**进一步断言对一切 $|\alpha| \ge 1$ 皆有 $F(\alpha, T) = 1 + o(1)$，相应地，对规范化零点高度 $\tilde\gamma_n \coloneqq \frac{\gamma_n}{2\pi}\ln\frac{\gamma_n}{2\pi e}$ 的对偶关联密度，猜想其趋向于**高斯酉系综（GUE）**体谱核：
>
> $$
> \lim_{T\to\infty}\frac{1}{N(T)}\#\Bigl\{0 < \gamma \neq \gamma' \le T : \alpha \le \frac{\ln T}{2\pi}(\gamma - \gamma') \le \beta\Bigr\}
>     = \int_\alpha^\beta \left(1 - \left(\frac{\sin(\pi u)}{\pi u}\right)^2\right)\mathrm{d} u. \tag{11.28}
> $$

**证明要点.** (1) 利用近似函数方程将 $\zeta(\frac{1}{2}+it)$ 近似表为长度 $N \asymp \sqrt{T/(2\pi)}$ 的 Dirichlet 多项式 $\sum_{n\le N} n^{-1/2-it} + \chi(\frac{1}{2}+it)\sum_{n\le N} n^{-1/2+it}$。展开平方并积分，对角项给出 $\sum_{n\le N} n^{-1} \sim \frac{1}{2}\ln T$（两项相加得 $\ln T$），非对角振荡项受 Hilbert 型不等式压低至 $O(T)$。四次矩则从 $\zeta(s)^2=\sum_{n\ge1}\tau(n)n^{-s}$（$\operatorname{Re}s>1$）出发，在临界线上应用长度 $N \asymp T/(2\pi)$ 的近似函数方程，对角项 $\sum_{n\le N}\tau(n)^2 n^{-1} \sim \frac{1}{4\pi^2}(\ln N)^4$ 配合双项系数产生 $\frac{1}{2\pi^2}(\ln T)^4$。

(2) 算术因子 $a_k$ 捕捉素数之间的局域乘法相关性（由 $\zeta(s)^k = \sum \tau_k(n)n^{-s}$ 对角均值导出），而 $g_k$ 由 Selberg 积分计算 $\mathbb{E}_{U\in U(N)}[|Z_U(\theta)|^{2k}] \sim \frac{G(k+1)^2}{G(2k+1)} N^{k^2}$ 得出；$k \ge 3$ 的无条件渐近式至今仍是公开难题。

(3) 在 RH 下，对显式公式测试函数取 Fourier 变换，将 $F(\alpha, T)$ 转化为素数对和 $\sum_{p,q} \Lambda(p)\Lambda(q)$；当 $|\alpha| < 1$ 时仅素数对角项主导，给出 $|\alpha|$；而 $|\alpha| \ge 1$ 需要非对角素数对（孪生素数型）的精细 Hardy–Littlewood 渐近猜想，其 Fourier 变换正是 GUE 行列式点过程对偶核 $1 - \operatorname{sinc}^2(\pi u)$（衔接卷七第 4、11 章随机矩阵理论与 Odlyzko 在 $10^{20}$ 量级零点处的精密数值验证；近邻规范化间隔分布高度吻合 Wigner 猜想曲线 $p_{\mathrm{GUE}}(s) = \frac{32}{\pi^2}s^2 e^{-4s^2/\pi}$，呈现显著的二次能级排斥 $p_{\mathrm{GUE}}(s) \sim c s^2$）。更广义地，**Katz–Sarnak 哲学**指出不同 $L$-函数族在中心点 $s=1/2$ 附近的低位零点统计分别对应经典紧群 $U(N)$、$\mathrm{USp}(2N)$ 或 $O(N)$ 的特征值统计。 $\blacksquare$

与平均矩并行的另一核心维度是逐点上界——**次凸性问题**（subconvexity problem）。

> [!IMPORTANT] 定理 11.18（凸性界、Weyl 差方法、Burgess 特征和界与次凸性）
> 设 $\chi \pmod q$（$q \ge 1$，$\chi = \chi_0$ 时取 $\zeta(s)$）为原特征，定义**解析导子**（analytic conductor）$C(s, \chi) \coloneqq q(|t| + 3)$。
>
> 1. **（Phragmén–Lindelöf 凸性界）** 在临界带 $0 \le \sigma \le 1$ 上（离开极点 $s=1$）一致成立 $L(\sigma + it, \chi) \ll_\varepsilon C(s, \chi)^{\frac{1-\sigma}{2}+\varepsilon}$；特别地，临界线上的**凸性界**（convexity bound）为
>
> $$
> \left|L\!\left(\frac{1}{2} + it, \chi\right)\right| \ll_\varepsilon \bigl(q(|t|+3)\bigr)^{\frac{1}{4} + \varepsilon}. \tag{11.29}
> $$
>
>   （**Lindelöf 猜想**断言指数可压至 $\varepsilon$，它由 GRH 推出。）
> 2. **（Weyl 差方法与 $t$-方面次凸性）** 经由 Weyl 差分法（迭代应用 Cauchy–Schwarz 将指数和 $\sum_{n\sim N} e(f(n))$ 降次归约至 van der Corput 估计），$\zeta(s)$ 在 $t$-方面打破凸性指数 $1/4$，达到 **Weyl 次凸性界**
>
> $$
> \left|\zeta\!\left(\frac{1}{2} + it\right)\right| \ll_\varepsilon (|t| + 3)^{\frac{1}{6} + \varepsilon}.
> $$
> 3. **（Burgess 特征和界与 $q$-方面次凸性）** 对任意非主原特征 $\chi \pmod q$（$q$ 无立方因子，或 $r \le 3$ 对任意 $q$）及正整数 $r \ge 1$，**Burgess 不等式**断言
>
> $$
> \left|\sum_{n=M+1}^{M+N} \chi(n)\right| \ll_{r,\varepsilon} N^{1 - \frac{1}{r}}\, q^{\frac{r+1}{4r^2} + \varepsilon}, \tag{11.30}
> $$
>
>   当 $q$ 无立方因子时，取充分大的 $r$ 与充分小的 $\varepsilon$，在 $N > q^{1/4+\delta}$ 时即给出非平凡抵消（突破 Pólya–Vinogradov 的 $q^{1/2}$ 阈值）。取 $r = 2$ 代入近似函数方程立即导出 $q$-方面的 **Burgess 次凸性界**：
>
> $$
> \left|L\!\left(\frac{1}{2} + it, \chi\right)\right| \ll_{\varepsilon, t} q^{\frac{3}{16} + \varepsilon}
> $$
>
>   （近代通过高阶矩放大法已对一切 Dirichlet $L$-函数统一推进至 Weyl 指数 $q^{1/6+\varepsilon}$）。

**证明与核心机制.** (1) 固定 $\varepsilon > 0$。在右竖线 $\operatorname{Re} s = 1 + \varepsilon$ 上，绝对收敛级数直接给出 $|L(1+\varepsilon+it,\chi)| \le \zeta(1+\varepsilon) \ll_\varepsilon 1$。在左竖线 $\operatorname{Re} s = -\varepsilon$ 上，由函数方程 (11.5)：

$$
L(-\varepsilon + it, \chi) = \varepsilon(\chi)\left(\frac{q}{\pi}\right)^{\frac{1}{2}+\varepsilon-it}
  \frac{\Gamma\!\left(\frac{1+\varepsilon+\mathfrak{a}-it}{2}\right)}{\Gamma\!\left(\frac{-\varepsilon+\mathfrak{a}+it}{2}\right)}\,L(1+\varepsilon-it, \bar\chi).
$$

应用 Stirling 渐近式 $|\Gamma(\sigma + iy)| \asymp (|y|+2)^{\sigma - 1/2}e^{-\pi|y|/2}$ 计算 $\Gamma$ 比值模长，得

$$
|L(-\varepsilon + it, \chi)| \ll_\varepsilon q^{\frac{1}{2}+\varepsilon}(|t|+3)^{\frac{1}{2}+\varepsilon} = C(s,\chi)^{\frac{1}{2}+\varepsilon}.
$$

对 $\zeta(s)$ 先乘 $(s-1)/(s+1)$ 消去极点。因所得函数在带域内呈有限阶增长，应用复分析中的 Phragmén–Lindelöf 凸性原理在 $\sigma = -\varepsilon$ 与 $\sigma = 1+\varepsilon$ 之间作对数线性插值，立得 $|L(\sigma+it,\chi)| \ll_\varepsilon C(s,\chi)^{\frac{1-\sigma+\varepsilon}{2}}$；取 $\sigma = \frac{1}{2}$ 即证 (11.29)。

(2) 欲突破 $1/4$，须在近似函数方程 $\sum_{n\le \sqrt{t}} n^{-1/2-it}$ 中对长约 $N \asymp t^{1/2}$ 的和 $\sum_{n\sim N} e(-\frac{t}{2\pi}\ln n)$ 获得优于平凡界 $N$ 的节省。Weyl 差方法反复施加 Cauchy–Schwarz 不等式（$A$-过程）：$\bigl|\sum_{n\sim N} e(f(n))\bigr|^2 \le \frac{N+H}{H}\sum_{|h|<H}\bigl|\sum_n e(f(n+h)-f(n))\bigr|$，对 $f(u)=-t\ln u/(2\pi)$，差分的二阶导数大小约为 $t|h|/N^3$。用 van der Corput 三阶导数估计得和式 $\ll N(t/N^3)^{1/6}+N^{1/2}(t/N^3)^{-1/6}$，分部求和并合并 $N\ll\sqrt t$ 的二进段即得 $\zeta(\frac{1}{2}+it) \ll_\varepsilon t^{1/6+\varepsilon}$。

(3) Burgess 方法对特征和 $\sum_{n\in I}\chi(n)$ 引入平移放大 $\sum_{a\le A}\sum_{b\le B}\chi(n + ab)$，应用 Hölder 不等式把 $2r$ 次均值化为模 $q$ 完备特征和 $\sum_{x\bmod q}\prod_{j=1}^r \chi(x+a_j)\overline{\chi(x+b_j)}$。当 $q=p$ 为素数时，令 $g(X)=\prod_j(X+a_j)/\prod_j(X+b_j)$。若某个零极点的重数不是 $\chi$ 的阶的倍数，则 Weil 特征和界给出 $O_r(\sqrt p)$。其余情形每个平移量至少出现两次，按重合模式计数并用平凡界处理，从而导出 (11.30)。将 $r=2$ 的界 $N^{1/2} q^{3/16+\varepsilon}$ 代入长度 $N \le q^{1/2+\varepsilon}$ 的近似函数方程，按分部求和得 $N^{-1/2}\cdot N^{1/2}q^{3/16+\varepsilon} = q^{3/16+\varepsilon}$。 $\blacksquare$

#### 例 11.19（低阶矩常数 $(a_k, g_k)$ 核验与 Burgess 阈值）

核验定理 11.17(2) 中的 Keating–Snaith 公式：

- $k = 1$：$g_1 = 1!\cdot\frac{0!}{1!} = 1$，$a_1 = \prod_p (1-p^{-1})\sum_{m\ge 0} p^{-m} = 1$，系数 $a_1 g_1/1! = 1$，吻合 Hardy–Littlewood 二次矩 $T\ln T$。
- $k = 2$：$g_2 = 4!\cdot\frac{0!\,1!}{2!\,3!} = 2$；因 $\sum_{m\ge 0}(m+1)^2 p^{-m} = \frac{1+p^{-1}}{(1-p^{-1})^3}$，故 $a_2 = \prod_p(1-p^{-2}) = \zeta(2)^{-1} = \frac{6}{\pi^2}$，得 $a_2 g_2/4! = \frac{1}{2\pi^2}$，精确吻合 Ingham 四次矩。
- $k = 3$：$g_3 = 9!\cdot\frac{0!\,1!\,2!}{3!\,4!\,5!} = 42$，预测六次矩系数为 $42 a_3 / 9!$。

而在 Burgess 界 (11.30) 中，令右端小于平凡界 $N$ 即得非平凡阈值 $N > q^{\frac{r+1}{4r}}$：$r = 1$ 退回 $q^{1/2}$，$r = 2$ 降至 $q^{3/8}$，$r = 3$ 降至 $q^{1/3}$，当 $r\to\infty$ 时逼近 $q^{1/4+\delta}$；结合 Vinogradov 筛技巧可推出模素数 $p$ 的最小二次非剩余满足 $n_p \ll_\varepsilon p^{\frac{1}{4\sqrt{e}}+\varepsilon}$。

> **注 11.20（次凸性与算术量子唯一遍历性（QUE））**：
次凸性界并非孤立的复分析技巧，它与**卷八第 8 章**的半经典谱渐近深度交汇。在模曲面 $\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H}$ 上，设 $\{\phi_j\}$ 为一列特征值 $\lambda_j \to \infty$ 的 $L^2$-归一化 Hecke–Maa\ss{} 本征尖点形式。对固定的 $L^2$ 归一化 Hecke–Maa\ss{} 尖点形式 $\psi$，**Watson–Ichino 三重积公式**将量子概率测度 $|\phi_j(z)|^2\mathrm{d}\mu(z)$ 与 $\psi$ 的内积平方精确表示为完备中央 $L$-值之比：

$$
\begin{aligned}
\bigl|\langle |\phi_j|^2,\, \psi \rangle\bigr|^2
  &\propto_\psi \frac{\Lambda(\tfrac12,\psi)\,\Lambda\!\left(\frac{1}{2},\, \operatorname{Sym}^2\phi_j \times \psi\right)}{\Lambda(1, \operatorname{Sym}^2\phi_j)^2} \\
  &\ll_\psi \frac{1}{\sqrt{\lambda_j}}\frac{\left|L\!\left(\frac{1}{2},\, \operatorname{Sym}^2\phi_j \times \psi\right)\right|}{L(1, \operatorname{Sym}^2\phi_j)^2}.
\end{aligned}
$$

由对称平方 $L$-函数的解析导子标度可知：凸性界只给出 $O_\varepsilon(\lambda_j^\varepsilon)$，没有幂次衰减，而**任意一点次凸性节省** $\delta > 0$（以及对 Eisenstein 级数测试函数对应的 $L(\frac{1}{2}+it, \operatorname{Sym}^2\phi_j)$ 次凸性）都会迫使 $\langle |\phi_j|^2, \psi \rangle \to 0$，即确立**算术量子唯一遍历性（Arithmetic QUE）**——高能本征态的概率密度唯一弱收敛于双曲均匀面积测度（Lindenstrauss 与 Soundararajan 分别从遍历论与弱次凸性途径完成了无条件证明）。

> [!WARNING] $L$-函数零点、Siegel 无效性与分布水平中的四类常见误区
> 1. **对非原特征直接套用 $|\tau(\chi)| = \sqrt{q}$ 或函数方程 (11.5)**：若 $\chi \pmod q$ 非本原（例如模 $4$ 主特征满足 $\tau(\chi_0) = 0$，或由 $\chi_{-4}$ 诱导出的模 $8$ 特征亦有 $\tau(\chi) = 0$），Gauss 和不再满足 $|\tau(\chi)| = \sqrt{q}$，若存在 $p\mid q$ 且 $p\nmid q^*$，则附加 Euler 因子 $(1-\chi^*(p)p^{-s})$ 会在虚轴 $\operatorname{Re} s = 0$ 上引入周期零点，破坏 $\Lambda(s,\chi) = \varepsilon(\chi)\Lambda(1-s,\bar\chi)$ 的干净对称。
> 2. **误将 Siegel–Walfisz 或 Bombieri–Vinogradov 当作有效界**：因两者证明均依赖 Siegel 定理（情形 1/2 不可判定），隐含常数均**无效**；若工程或算法需要完全可计算的显式上界，应改用有效的 Page 定理、Tatuzawa 单例外下界或有效的 Linnik 最小素数界。
> 3. **混淆 Bombieri–Vinogradov 平均分布与逐模 GRH**：定理 11.14 仅控制 $q \le x^{1/2}(\ln x)^{-B}$ 上的绝对误差*总和*，并不排除单一模 $q$ 偏离 $\sqrt{x}\ln^2 x$；同样不可指望仅靠微调大筛法突破 $\theta = 1/2$，因为 (11.23) 的 $N + Q^2$ 项天生锁死了 $Q \le x^{1/2}$ 屏障。
> 4. **混淆 Wigner 猜想近似曲线与精确 GUE 间隔分布**：曲线 $p_{\mathrm{GUE}}(s) = \frac{32}{\pi^2}s^2 e^{-4s^2/\pi}$ 是 $2\times 2$ GUE 的精确近邻间隔分布，对大维体谱 GUE 的 Fredholm 行列式精确分布仅是极高精度近似；同时 Montgomery 的经典结论假设 RH，适用于 Fourier 变换支集落于 $(-1,1)$ 的检验函数。

下面通过一段自包含 Python 数值实验统一验证本章三项核心计算现象：(a) 经 Hurwitz $\zeta$-函数 Euler–Maclaurin 加速计算实原特征 $q = 5, 8, 12$ 的 Hardy $Z$-函数，检验虚部趋零（函数方程数值自洽）并精确提取临界线低位零点；(b) 定位前 $100$ 个 $\zeta(\frac{1}{2}+it)$ 非平凡零点，统计规范化近邻间隔直方图并与 GUE Wigner 猜想曲线比对；(c) 在 $x = 10^6,\ Q = 200$ 处累计最大误差 $\max_{(a,q)=1}|\psi(x;q,a) - x/\varphi(q)|$，观察固定 $Q$ 下误差相对于 $\sqrt{x}$ 的大小。

### Python（NumPy / SciPy）：$L(\frac{1}{2}+it,\chi)$ 低零点、GUE 零点间隔与 Bombieri–Vinogradov 验证

```python
import math
import numpy as np
from scipy.optimize import brentq
from scipy.special import loggamma

# Bernoulli B2..B20 divided by (2k)! for Euler-Maclaurin acceleration
B2K = [
    1.0 / 6.0, -1.0 / 30.0, 1.0 / 42.0, -1.0 / 30.0,
    5.0 / 66.0, -691.0 / 2730.0, 7.0 / 6.0, -3617.0 / 510.0,
    43867.0 / 798.0, -174611.0 / 330.0,
]
COEFF = [B2K[k] / math.factorial(2 * (k + 1)) for k in range(len(B2K))]

def hurwitz_zeta(s, alpha, M=40, K=8):
    ns = np.arange(M, dtype=float) + alpha
    res = np.sum(ns ** (-s))
    ma = M + alpha
    res += (ma ** (1.0 - s)) / (s - 1.0) + 0.5 * (ma ** (-s))
    term = s * (ma ** (-s - 1.0))
    ma2 = ma * ma
    for k in range(K):
        res += COEFF[k] * term
        if k + 1 < K:
            j = 2 * k + 1
            term *= (s + j) * (s + j + 1) / ma2
    return res

def dirichlet_Z(t, q, vals, parity):
    s = 0.5 + 1j * t
    Lval = sum(v * hurwitz_zeta(s, a / q) for a, v in vals.items())
    Lval *= q ** (-s)
    theta = (0.5 * t * math.log(q / math.pi)
             + loggamma(0.25 + 0.5 * parity + 0.5j * t).imag)
    return np.exp(1j * theta) * Lval

# (a) Low critical-line zeros of primitive real L(1/2+it, chi) (q=5,8,12)
chars = [
    ("chi5", 5, {1: 1, 2: -1, 3: -1, 4: 1}, 0, 6.648453),
    ("chi-8", 8, {1: 1, 3: 1, 5: -1, 7: -1}, 1, 3.576155),
    ("chi12", 12, {1: 1, 5: -1, 7: -1, 11: 1}, 0, 3.804628),
]
for name, q, vals, par, ref0 in chars:
    ts = np.linspace(0.5, 14.0, 271)
    zs = [dirichlet_Z(t, q, vals, par) for t in ts]
    assert max(abs(z.imag) for z in zs) < 1e-11
    zeros = []
    for i in range(len(ts) - 1):
        if zs[i].real * zs[i + 1].real < 0:
            r = brentq(lambda u: dirichlet_Z(u, q, vals, par).real,
                       ts[i], ts[i + 1], xtol=1e-10)
            zeros.append(r)
    assert abs(zeros[0] - ref0) < 1e-5
    print(f"{name:5s} zeros: {[round(z, 6) for z in zeros[:3]]}")

# (b) First 100 zeros of zeta(1/2+it) and GUE Wigner spacing check
ts = np.linspace(13.0, 240.0, 2271)
ns = np.arange(1, 121, dtype=float)[:, None]
s_arr = 0.5 + 1j * ts[None, :]
res = np.sum(ns ** (-s_arr), axis=0)
ma = 121.0
res += (ma ** (1.0 - s_arr[0])) / (s_arr[0] - 1.0) + 0.5 * (ma ** (-s_arr[0]))
term = s_arr[0] * (ma ** (-s_arr[0] - 1.0))
for k in range(10):
    res += COEFF[k] * term
    if k + 1 < 10:
        j = 2 * k + 1
        term = term * (s_arr[0] + j) * (s_arr[0] + j + 1) / (ma * ma)
theta = -0.5 * ts * math.log(math.pi) + loggamma(0.25 + 0.5j * ts).imag
Zvals = (np.exp(1j * theta) * res).real

def zeta_Z(t):
    s = 0.5 + 1j * t
    val = hurwitz_zeta(s, 1.0, M=120, K=10)
    th = -0.5 * t * math.log(math.pi) + loggamma(0.25 + 0.5j * t).imag
    return (np.exp(1j * th) * val).real

zeros_z = []
for i in range(len(ts) - 1):
    if Zvals[i] * Zvals[i + 1] < 0:
        zeros_z.append(brentq(zeta_Z, ts[i], ts[i + 1], xtol=1e-9))
        if len(zeros_z) == 100:
            break
zeros_z = np.array(zeros_z)
assert len(zeros_z) == 100 and abs(zeros_z[0] - 14.134725) < 1e-5
unfolded = (zeros_z / (2.0 * math.pi)) * np.log(
    zeros_z / (2.0 * math.pi * math.e)
)
sp = np.diff(unfolded)
sp = sp / np.mean(sp)
bins = [0.0, 0.4, 0.8, 1.2, 1.6, 2.5]
hist, _ = np.histogram(sp, bins=bins, density=True)
mids = 0.5 * (np.array(bins[:-1]) + np.array(bins[1:]))
gue = (32.0 / (math.pi ** 2)) * (mids ** 2) * np.exp(-4.0 * mids ** 2 / math.pi)
assert hist[0] < 0.25 and np.var(sp) < 0.35
print("GUE hist:", [round(float(v), 3) for v in hist],
      "Wigner:", [round(float(v), 3) for v in gue])

# (c) Bombieri-Vinogradov average error at x=1000000, q <= 200
x, Q = 1000000, 200
is_p = np.ones(x + 1, dtype=bool)
is_p[:2] = False
for p in range(2, math.isqrt(x) + 1):
    if is_p[p]:
        is_p[p * p :: p] = False
primes = np.nonzero(is_p)[0]
pp_n, pp_w = [primes], [np.log(primes.astype(float))]
for p in primes:
    if p * p > x:
        break
    pk, lp = int(p) * int(p), math.log(int(p))
    en, ew = [], []
    while pk <= x:
        en.append(pk)
        ew.append(lp)
        pk *= int(p)
    pp_n.append(np.array(en, dtype=np.int64))
    pp_w.append(np.array(ew, dtype=float))
all_n, all_w = np.concatenate(pp_n), np.concatenate(pp_w)
tot_err = 0.0
for q in range(1, Q + 1):
    cnt = np.bincount(all_n % q, weights=all_w, minlength=q)
    cop = np.array([math.gcd(a, q) == 1 for a in range(q)], dtype=bool)
    phi = int(np.sum(cop))
    tot_err += float(np.max(np.abs(cnt[cop] - x / phi)))
ratio = tot_err / (math.sqrt(x) * math.log(x))
assert tot_err / x < 0.15
print(f"BV x=10^6, Q=200: sum_err={tot_err:.1f}, "
      f"err/(sqrt(x)*ln x)={ratio:.3f}, err/x={tot_err / x:.4f}")
```

> [!NOTE] 多维视角与跨卷贯通：$L$-函数族、筛法引擎与随机矩阵谱统计
> 1. **与本卷前序章节的汇合**：本章将第 2 章单一 $\zeta(s)$ 推进至整族 $L(s,\chi)$，把第 1 章与第 8 章的虚二次域类数 $h(D)$ 转化为 $L(1,\chi_D)$ 的 Siegel 下界问题，并为第 10 章 Adèle 视角下的 Tate 局部–整体根数 $\varepsilon(\chi)$ 提供经典解析实例。
> 2. **向本卷第 12–13 章的输出**：Bombieri–Vinogradov 定理（$\theta = 1/2$）与 Vaughan 双线性分解构成第 12 章 Maynard–Tao 有界素数间隔与 Selberg 筛法的核心算术输入；零点密度与次凸性方法则将在第 13 章圆法与自守形式谱论、迹公式中全面升级至 $\mathrm{GL}_2$ 及高秩自守 $L$-函数。
> 3. **跨卷直连概率统计与数学物理**：临界线高阶矩（Keating–Snaith）与 Montgomery 对偶关联把素数谱直接映射为**卷七第 4、11 章**的 CUE/GUE 随机矩阵特征值统计；次凸性界通过 Watson–Ichino 公式成为**卷八第 8 章**算术量子唯一遍历性（QUE）的决定性解析支柱。

## 本章习题

1. **11.1** **[基础]**  补全命题 11.2(1) 的完整证明：设 $\chi \pmod q$（$q > 1$）为原特征，验证 $\sum_{n \bmod q} |\tau(n, \chi)|^2 = q\varphi(q)$ 并结合可分离性 $\tau(n, \chi) = \overline{\chi(n)}\tau(\chi)$ 导出 $|\tau(\chi)| = \sqrt{q}$；再举出一个模 $q$ 的非原特征 $\psi$，显式计算 $\tau(\psi)$ 并验证 $|\tau(\psi)| \neq \sqrt{q}$。
2. **11.2** **[基础]**  由原特征 Gauss 和的反演公式 $\chi(n) = \frac{1}{\tau(\bar\chi)}\sum_{a=1}^{q-1}\overline{\chi(a)}\,e(an/q)$ 完整证明 Pólya–Vinogradov 不等式（命题 11.2(2)）：先对原特征证明 $\left|\sum_{n=M+1}^{M+N}\chi(n)\right| \le 2\sqrt{q}\ln q$（$q \ge 3$），再利用 Möbius 反演与 $2^{\omega(k)} \le 2\sqrt{k}$ 将其推广至任意非主特征 $\chi \pmod q$。
3. **11.3** **[进阶]**  对虚二次域基本判别式 $D < 0$ 对应的奇实原特征 $\chi_D(n) = \left(\frac{D}{n}\right)$，结合 $\sum_{n=1}^\infty \frac{e(nx)}{n} = -\ln(2\sin(\pi x)) + i\pi(\frac{1}{2} - x)$（$0 < x < 1$）与 $\tau(\chi_D) = i\sqrt{|D|}$，推导有限和公式 $L(1,\chi_D) = -\frac{\pi}{|D|^{3/2}}\sum_{a=1}^{|D|-1} a\,\chi_D(a)$；进而对 $D \in \{-3, -4, -7, -8, -11, -23\}$ 逐一显式计算 $L(1, \chi_D)$，并与 Dirichlet 类数公式 $\frac{2\pi h(D)}{w(D)\sqrt{|D|}}$（特别对 $D < -4$ 即 $\frac{\pi h(D)}{\sqrt{|D|}}$）逐项核验。
4. **11.4** **[进阶]**  完成 Vaughan 恒等式（引理 11.13）的完整代数推导：逐项核验 (11.21) 两端 $n^{-s}$ 系数，证明对一切 $n > U$ 成立 $\Lambda(n) = a_1(n) + a_2(n) + a_3(n)$；进而将特征和 $\sum_{n\le x}\Lambda(n)\chi(n)$ 显式改写为 I 型和与二进 II 型双线性指数和，并证明系数界 $|c_t| \le \ln t$ 与 $|b_k| \le \tau(k)$。
5. **11.5** **[挑战]**  完整证明 Page 定理（定理 11.6(2)）：证明存在绝对有效常数 $c_2 > 0$，使得对任意 $Q \ge 2$，导子不超过 $Q$ 的全部原特征之 $L$-函数在区域 $\sigma \ge 1 - c_2/\ln(Q(|t|+2))$ 内至多有一个零点（必为实单零点）。提示：对两个互异实原特征 $\chi_1 \pmod{q_1}$、$\chi_2 \pmod{q_2}$ 考察 $F(s) = \zeta(s)L(s,\chi_1)L(s,\chi_2)L(s,\chi_1\chi_2)$，仔细处理 $\chi_1\chi_2$ 诱导自导子 $q_3 \mid q_1 q_2$ 时的有限 Euler 因子贡献，并在 $\sigma = 1 + \delta/\ln Q$ 处优化 $\delta > 0$。
6. **11.6** **[编程]**  编写自包含 Python（NumPy）程序，对 $x \in \{10^4,\, 5\times 10^4,\, 10^5\}$ 与 $Q = 100$ 精确计算算术级数最大误差之和 $E(x, Q) \coloneqq \sum_{q\le Q}\max_{(a,q)=1}|\psi(x; q, a) - x/\varphi(q)|$，输出比率 $E(x, Q)/\sqrt{x}$、$E(x, Q)/(\sqrt{x}\ln x)$ 及与平方根启发和 $\sum_{q\le Q}\sqrt{x/\varphi(q)}$ 的比值，并定位取得单模最大偏离的 $(q, a)$ 组合，考察固定 $Q$ 时的平方根抵消启发。
