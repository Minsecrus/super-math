# 第 16 章 $p$-进 $L$-函数、$p$-进 Hodge 理论、类完美空间与 Shimura 簇

> [!TIP] 以 Fontaine 周期环与倾斜等价贯通特征 0 与特征 $p$ 算术几何
> 本章衔接第 3 章模形式与 Galois 表示、第 10 章局部类域论以及第 15 章 Iwasawa 理论，系统建立现代 $p$-进算术几何的三根支柱：
>
> 1. **$p$-进插值分析与 $p$-进 $L$-函数**：以 Mahler 正交基与 Amice 变换实现 $p$-进测度代数、Iwasawa 代数与幂级数环的三方同构；借 Mazur 测度统一证明 Kummer 同余并构造 Kubota–Leopoldt $p$-进 $L$-函数，再经 Manin 模符号推广至椭圆曲线的 Mazur–Swinnerton-Dyer $p$-进 $L$-函数；
> 2. **$p$-进 Hodge 理论与 Fontaine 周期环**：由 Tate–Sen 上同调与倾斜环 ${\mathcal{O}}_{{\mathbb{C}}_p}^\flat$ 出发，构造 Fontaine 映射 $\theta : A_{\inf} \twoheadrightarrow {\mathcal{O}}_{{\mathbb{C}}_p}$ 与四级周期环塔（$\mathbf{B}_{\mathrm{HT}}, \mathbf{B}_{\mathrm{dR}}, \mathbf{B}_{\mathrm{cris}}, \mathbf{B}_{\mathrm{st}}$），刻画四类可容许表示、$p$-进比较定理与棱镜上同调；
> 3. **类完美几何、钻石与 Shimura 簇**：建立类完美域与类完美空间的倾斜等价、Huber 随伴空间、几乎纯度定理与 pro-étale / v-拓扑；引入钻石与 Fargues–Fontaine 曲线，收束于无限层 Shimura 簇的 Hodge–Tate 周期映射及局部 Langlands 对应的几何化框架。

## 16.1 $p$-进插值测度、Kummer 同余与 $p$-进 $L$-函数

经典复 $L$-函数在负整数处的特殊值往往落入代数数域；若将其在素数 $p$ 处作 $p$-进插值，关键困难在于复域上的积分与解析延拓无法直接照搬到非阿基米德域上。$p$-进分析的突破口是把“连续函数上的有界线性泛函”（即 $p$-进测度）与第 15 章的 Iwasawa 代数及形式幂级数环精确等同起来。

固定素数 $p$ 与有限扩张 $L/{\mathbb{Q}}_p$，记 ${\mathcal{O}}_L$ 为其整数环，绝对值规范化为 $|p|_p = p^{-1}$。对紧致完全不连通的射有限交换群 $G$（主要取 $G = {\mathbb{Z}}_p$ 或 ${\mathbb{Z}}_p^\times$），记 $C(G, L)$ 为 $G \to L$ 的连续函数空间，赋予上确界范数 $\|f\|_\infty \coloneqq \sup_{x \in G} |f(x)|_p$，成为非阿基米德 Banach 空间；其单位闭球恰为 $C(G, {\mathcal{O}}_L)$。

> [!NOTE] 定义 16.1（$p$-进测度、差分算子与 Amice 变换）
> 1. $G$ 上的一个**${\mathcal{O}}_L$-值 $p$-进测度**（$p$-adic measure）是指连续 ${\mathcal{O}}_L$-线性泛函 $\mu : C(G, {\mathcal{O}}_L) \to {\mathcal{O}}_L$，记全体测度构成的空间为 $\mathcal{D}(G, {\mathcal{O}}_L) \coloneqq \operatorname{Hom}_{{\mathcal{O}}_L}^{\mathrm{cts}}(C(G, {\mathcal{O}}_L), {\mathcal{O}}_L)$，并记 $\int_G f(x)\,\mathrm{d}\mu(x) \coloneqq \mu(f)$。
> 2. 由于局部常值函数在 $C(G, {\mathcal{O}}_L)$ 中稠密，$\mathcal{D}(G, {\mathcal{O}}_L)$ 典范同构于 $G$ 的全体紧开子集上的 ${\mathcal{O}}_L$-值有限可加函数空间：$\mu(U) \coloneqq \int_G \mathbf{1}_U(x)\,\mathrm{d}\mu(x)$；两个测度的**卷积**（convolution）用加法记号定义为
>
> $$
> \int_G f(z)\,\mathrm{d}(\mu * \nu)(z) \coloneqq \int_G \!\left(\int_G f(x+y)\,\mathrm{d}\nu(y)\right)\!\mathrm{d}\mu(x),
> $$
>
>   使 $\mathcal{D}(G, {\mathcal{O}}_L)$ 成为交换 ${\mathcal{O}}_L$-代数（单位元为 Dirac 测度 $\delta_0$）。
> 3. 在 $G = {\mathbb{Z}}_p$ 上，对 $f \in C({\mathbb{Z}}_p, L)$ 定义前向差分算子 $(\Delta f)(x) \coloneqq f(x+1) - f(x)$ 与广义二项式函数 $\binom{x}{n} \coloneqq \frac{x(x-1)\cdots(x-n+1)}{n!}$（$\binom{x}{0} \coloneqq 1$）。对测度 $\mu \in \mathcal{D}({\mathbb{Z}}_p, {\mathcal{O}}_L)$，定义其**Amice–Mahler 变换**（Amice–Mahler transform）为形式幂级数
>
> $$
> A_\mu(T) \coloneqq \int_{{\mathbb{Z}}_p} (1 + T)^x\,\mathrm{d}\mu(x)
>     = \sum_{n=0}^\infty \left(\int_{{\mathbb{Z}}_p} \binom{x}{n}\,\mathrm{d}\mu(x)\right) T^n \in {\mathcal{O}}_L[[T]].
> $$

由于 $\binom{x}{n}$ 在非负整数上取整值且 ${\mathbb{N}}$ 在 ${\mathbb{Z}}_p$ 中稠密，连续性保证 $\binom{x}{n} \in C({\mathbb{Z}}_p, {\mathbb{Z}}_p)$ 且 $\|\binom{\cdot}{n}\|_\infty = 1$。以下定理奠定了 $p$-进函数分析与 Iwasawa 代数的桥梁。

> [!IMPORTANT] 定理 16.2（Mahler 正交基定理与 Amice 变换同构）
> 1. **（Mahler 定理）**任意连续函数 $f \in C({\mathbb{Z}}_p, L)$ 具有唯一的一致收敛展开
>
> $$
> f(x) = \sum_{n=0}^\infty a_n(f)\binom{x}{n}, \qquad a_n(f) \coloneqq (\Delta^n f)(0) = \sum_{j=0}^n (-1)^{n-j}\binom{n}{j}f(j), \tag{16.1}
> $$
>
>   满足 $\lim_{n\to\infty} |a_n(f)|_p = 0$，且具有非阿基米德等距性 $\|f\|_\infty = \sup_{n \ge 0} |a_n(f)|_p$。
> 2. **（Amice–Mahler 同构）**令 $\Lambda({\mathbb{Z}}_p) \coloneqq \varprojlim_n {\mathcal{O}}_L[{\mathbb{Z}}_p/p^n{\mathbb{Z}}_p]$ 为 ${\mathbb{Z}}_p$ 的 Iwasawa 代数。测度取弱拓扑，${\mathcal{O}}_L[[T]]$ 取 $(p,T)$-进拓扑。自然映射 $\delta_a \mapsto [a]$ 与 Amice–Mahler 变换 $\mu \mapsto A_\mu(T)$ 诱导出连续 ${\mathcal{O}}_L$-代数同构
>
> $$
> \mathcal{D}({\mathbb{Z}}_p, {\mathcal{O}}_L) \;\xrightarrow{\;\sim\;}\; \Lambda({\mathbb{Z}}_p) \;\xrightarrow{\;\sim\;}\; {\mathcal{O}}_L[[T]],
>     \qquad \delta_1 \longmapsto [1] \longmapsto 1 + T.
> $$
> 3. **（算子字典）**记微分算子 $\partial \coloneqq (1+T)\frac{\mathrm{d}}{\mathrm{d} T}$。对任意 $\mu \in \mathcal{D}({\mathbb{Z}}_p, {\mathcal{O}}_L)$ 与非负整数 $m \ge 0$，有 $A_{x\mu}(T) = (\partial A_\mu)(T)$，从而矩公式成立：
>
> $$
> \int_{{\mathbb{Z}}_p} x^m\,\mathrm{d}\mu(x) = (\partial^m A_\mu)(0). \tag{16.2}
> $$
>
>   此外，记 Frobenius 算子 $(\varphi F)(T) \coloneqq F((1+T)^p - 1)$ 与左逆 $\psi$（满足 $(\varphi\circ\psi)(F)(T) = \frac{1}{p}\sum_{\zeta \in \mu_p} F((1+T)\zeta - 1)$），则将 $\mu$ 限制于单位群 ${\mathbb{Z}}_p^\times$ 所得测度 $\mu|_{{\mathbb{Z}}_p^\times}$ 的 Amice 变换为 $(1 - \varphi\circ\psi) A_\mu(T)$。

**证明.** (1) 经伸缩不妨设 $f \in C({\mathbb{Z}}_p, {\mathcal{O}}_L)$，则 $a_n(f) = \Delta^n f(0) \in {\mathcal{O}}_L$。首先对 $m \ge 1$ 归纳证明存在 $N_m$ 使对一切 $n \ge N_m$ 有 $|a_n(f)|_p \le p^{-m}$：因 $f$ 一致连续且 ${\mathbb{Z}}_p$ 紧致，存在 $r \ge 1$ 使得 $x \equiv y \pmod{p^r}$ 蕴含 $f(x) \equiv f(y) \pmod{p}$。记平移算子 $(Ef)(x) \coloneqq f(x+1)$，则 $\Delta = E - 1$。在模 $p$ 的环同态下 $\Delta^{p^r} = (E - 1)^{p^r} \equiv E^{p^r} - 1 \pmod p$，故对一切 $x \in {\mathbb{Z}}_p$ 均有 $(\Delta^{p^r} f)(x) \equiv f(x + p^r) - f(x) \equiv 0 \pmod p$，即 $g \coloneqq p^{-1}\Delta^{p^r} f \in C({\mathbb{Z}}_p, {\mathcal{O}}_L)$。当 $m = 1$ 时取 $N_1 = p^r$ 即得 $|a_n(f)|_p = |(\Delta^{n-p^r}(\Delta^{p^r}f))(0)|_p \le p^{-1}$；当 $m > 1$ 时对 $g$ 施用归纳假设并取 $N_m = p^r + N_{m-1}(g)$ 即证，故 $\lim_{n\to\infty} |a_n(f)|_p = 0$。

由此级数 $g(x) \coloneqq \sum_{n=0}^\infty a_n(f)\binom{x}{n}$ 在 ${\mathbb{Z}}_p$ 上一致收敛，定义连续函数 $g \in C({\mathbb{Z}}_p, {\mathcal{O}}_L)$。对任意非负整数 $k \in {\mathbb{N}}$，由于 $\binom{k}{n} = 0$（$n > k$），恒等式 $E^k = (1 + \Delta)^k = \sum_{n=0}^k \binom{k}{n}\Delta^n$ 在 $x = 0$ 处求值即得 $g(k) = \sum_{n=0}^k \binom{k}{n}(\Delta^n f)(0) = f(k)$。由 ${\mathbb{N}}$ 在 ${\mathbb{Z}}_p$ 中稠密推出 $g \equiv f$。等距性两向不等式（$|f(x)|_p \le \sup_n |a_n(f)|_p$ 与 $|\Delta^n f(0)|_p \le \|f\|_\infty$）立即可得（参见习题 16.3），且等距性自动导出展开的唯一性。

(2) 局部常值函数空间 $C^{\mathrm{lc}}({\mathbb{Z}}_p, {\mathcal{O}}_L) = \varinjlim_n C({\mathbb{Z}}_p/p^n{\mathbb{Z}}_p, {\mathcal{O}}_L)$ 取连续对偶即得

$$
\mathcal{D}({\mathbb{Z}}_p, {\mathcal{O}}_L) \cong \varprojlim_n {\mathcal{O}}_L[{\mathbb{Z}}_p/p^n{\mathbb{Z}}_p] = \Lambda({\mathbb{Z}}_p),
$$

其中 Dirac 测度 $\delta_a$ 映至群元 $[a]$。另一方面，由 (1) 的正交规范基性质，连续线性泛函 $\mu \in \mathcal{D}({\mathbb{Z}}_p, {\mathcal{O}}_L)$ 与其在基元 $\binom{x}{n}$ 上的有界取值序列 $(c_n)_{n\ge 0} \in {\mathcal{O}}_L^{{\mathbb{N}}}$ 一一对应，故 $A : \mathcal{D}({\mathbb{Z}}_p, {\mathcal{O}}_L) \to {\mathcal{O}}_L[[T]]$ 为 ${\mathcal{O}}_L$-模同构。验证其为代数同态只需在稠密生成元 $\{\delta_a : a \in {\mathbb{Z}}_p\}$ 上检验：$A_{\delta_a * \delta_b}(T) = A_{\delta_{a+b}}(T) = (1+T)^{a+b} = A_{\delta_a}(T) A_{\delta_b}(T)$，故三者构成交换的拓扑 ${\mathcal{O}}_L$-代数同构三角。

(3) 由 $\partial((1+T)^x) = (1+T)\frac{\mathrm{d}}{\mathrm{d} T}(1+T)^x = x(1+T)^x$，对测度 $\mu$ 逐项积分即得 $A_{x\mu}(T) = \partial A_\mu(T)$；迭代 $m$ 次并令 $T = 0$ 即得 (16.2)。最后，单位根正交性 $\frac{1}{p}\sum_{\zeta \in \mu_p} \zeta^x = \mathbf{1}_{p{\mathbb{Z}}_p}(x)$ 表明

$$
\int_{p{\mathbb{Z}}_p} (1+T)^x\,\mathrm{d}\mu(x)
  = \frac{1}{p}\sum_{\zeta \in \mu_p} \int_{{\mathbb{Z}}_p} \bigl((1+T)\zeta\bigr)^x\,\mathrm{d}\mu(x)
  = (\varphi\circ\psi)(A_\mu)(T),
$$

从而 $\mu|_{{\mathbb{Z}}_p^\times} = \mu - \mu|_{p{\mathbb{Z}}_p}$ 的 Amice 变换恰为 $(1 - \varphi\circ\psi)A_\mu(T)$。 $\blacksquare$

上述三方代数同构可概括为如下交换三角：

![矢量示意图](./figures/tikz-45161dc7b8.svg)

现在将这台测度机器用于 Riemann $\zeta$-函数与 Dirichlet $L$-函数的负整数特殊值。回忆 Bernoulli 数 $B_k \in {\mathbb{Q}}$ 由生成函数 $\frac{z}{e^z - 1} = \sum_{k=0}^\infty B_k \frac{z^k}{k!}$ 定义（$B_0 = 1, B_1 = -\frac{1}{2}, B_2 = \frac{1}{6}, B_4 = -\frac{1}{30}, B_6 = \frac{1}{42}$），其与 $\zeta$-函数非正整数值的关系为 $\zeta(1-k) = -\frac{B_k}{k}$（$k \ge 2$；$\zeta(0) = -\frac{1}{2}$）。对导子为 $N$ 的 Dirichlet 特征标 $\chi$，广义 Bernoulli 数 $B_{k,\chi}$ 由 $\sum_{a=1}^N \frac{\chi(a)\,z e^{az}}{e^{Nz}-1} = \sum_{k=0}^\infty B_{k,\chi}\frac{z^k}{k!}$ 给出，满足 $L(1-k, \chi) = -\frac{B_{k,\chi}}{k}$。对奇素数 $p$，乘法群典范分解为

$$
{\mathbb{Z}}_p^\times \;\cong\; \mu_{p-1} \times (1 + p{\mathbb{Z}}_p), \qquad x = \omega(x)\,\langle x \rangle,
$$

其中 $\omega : {\mathbb{Z}}_p^\times \to \mu_{p-1} \subset {\mathbb{Z}}_p^\times$ 是 **Teichmüller 特征标**（Teichmüller character，满足 $\omega(x) \equiv x \pmod p$ 且 $\omega(x)^{p-1} = 1$），$\langle x \rangle \coloneqq \omega(x)^{-1} x \in 1 + p{\mathbb{Z}}_p$。对一切 $s \in {\mathbb{Z}}_p$，由 $p$-进指数与对数收敛半径知 $\langle x \rangle^s \coloneqq \exp_p(s\log_p\langle x \rangle) \in 1 + p{\mathbb{Z}}_p$ 良定义且关于 $(x, s)$ 连续。

> [!IMPORTANT] 定理 16.3（Mazur 测度、Kummer 同余与 Kubota–Leopoldt $p$-进 $L$-函数）
> 设 $p$ 为奇素数，$c \in {\mathbb{Z}}_{>1}$ 满足 $p \nmid c$。记 $\langle m \rangle_{p^n} \in \{0, 1, \dots, p^n-1\}$ 为 $m$ 模 $p^n$ 的最小非负剩余。
>
> 1. **（Mazur 测度）**形式幂级数 $F_c(T) \coloneqq \frac{c}{(1+T)^c - 1} - \frac{1}{T}$ 落入 ${\mathbb{Z}}_p[[T]]$，对应的测度 $\mu_c \in \mathcal{D}({\mathbb{Z}}_p, {\mathbb{Z}}_p)$ 在紧开球上的显式取值为
>
> $$
> \mu_c(a + p^n{\mathbb{Z}}_p) = \frac{c\,\langle c^{-1}a \rangle_{p^n} - \langle a \rangle_{p^n}}{p^n} - \frac{c - 1}{2} \in \frac{1}{2}{\mathbb{Z}} \subset {\mathbb{Z}}_p, \tag{16.3}
> $$
>
>   且对一切正整数 $k \ge 1$ 满足
>
> $$
> \int_{{\mathbb{Z}}_p^\times} x^{k-1}\,\mathrm{d}\mu_c(x) = (1 - c^k)(1 - p^{k-1})\,\zeta(1 - k). \tag{16.4}
> $$
> 2. **（Kummer 同余）**若正整数 $k, k' \ge 2$ 均为偶数，$(p-1) \nmid k$，且 $k \equiv k' \pmod{(p-1)p^m}$（$m \ge 0$），则
>
> $$
> (1 - p^{k-1})\,\zeta(1 - k) \;\equiv\; (1 - p^{k'-1})\,\zeta(1 - k') \pmod{p^{m+1}}. \tag{16.5}
> $$
> 3. **（Kubota–Leopoldt $p$-进 $L$-函数）**设 $\chi$ 为偶本原 Dirichlet 特征标（分解为 $\chi = \chi_p \eta$，其中 $\eta$ 导子 $D$ 与 $p$ 互素，$\chi_p$ 导子为 $p$-幂）。则存在唯一的 $p$-进亚纯函数 $L_p(s, \chi)$（$s \in {\mathbb{Z}}_p$，当 $\chi \neq \mathbf{1}$ 时解析；当 $\chi = \mathbf{1}$ 时记作 $\zeta_p(s)$，仅在 $s=1$ 处有一阶极点且留数为 $1 - p^{-1}$），对一切正整数 $k \ge 1$ 满足插值公式
>
> $$
> L_p(1 - k, \chi) = \bigl(1 - (\chi\omega^{-k})(p)\,p^{k-1}\bigr)\,L(1 - k, \chi\omega^{-k}), \tag{16.6}
> $$
>
>   其中乘积特征标取其本原代表。若 $\chi$ 的导子为 $p$ 的幂（含 $1$，即 $\eta = \mathbf{1}$），有下列 Mellin 积分公式（分母为零处按亚纯延拓理解）：
>
> $$
> L_p(s, \chi) = \frac{1}{1 - \chi(c)\langle c \rangle^{1-s}} \int_{{\mathbb{Z}}_p^\times} \chi(x)\,\omega(x)^{-1}\langle x \rangle^{-s}\,\mathrm{d}\mu_c(x). \tag{16.7}
> $$
>
>   此外，对任意非平凡偶本原特征标 $\chi$（导子 $N$），在非临界点 $s = 1$ 处成立 **Leopoldt 公式**：
>
> $$
> L_p(1, \chi) = -\left(1 - \frac{\chi(p)}{p}\right)\frac{1}{G(\chi^{-1})}
>     \sum_{a \in ({\mathbb{Z}}/N{\mathbb{Z}})^\times} \chi^{-1}(a)\,\log_p(1 - \zeta_N^a),
> $$
>
>   其中 $G(\chi^{-1}) \coloneqq \sum_{a=1}^N \chi^{-1}(a)\zeta_N^a$ 为 Gauss 和。

**证明.** (1) 展开 $(1+T)^c - 1 = cT(1 + T g(T))$，其中 $g(T) = \frac{1}{c}\sum_{j=2}^c \binom{c}{j} T^{j-2} \in {\mathbb{Z}}_p[T]$（因 $p \nmid c$）。从而

$$
F_c(T) = \frac{1}{T}\!\left(\frac{1}{1 + T g(T)} - 1\right) = \sum_{r=1}^\infty (-1)^r T^{r-1} g(T)^r \in {\mathbb{Z}}_p[[T]].
$$

令 $1 + T = e^z$，则算子 $\partial = (1+T)\frac{\mathrm{d}}{\mathrm{d} T}$ 恰化为 $\frac{\mathrm{d}}{\mathrm{d} z}$，且

$$
\begin{aligned}
F_c(e^z - 1) &= \frac{c}{e^{cz}-1} - \frac{1}{e^z - 1}
  = \sum_{k=1}^\infty (c^k - 1)\frac{B_k}{k}\frac{z^{k-1}}{(k-1)!} \\
  &= -\frac{c - 1}{2} + \sum_{k=2}^\infty (1 - c^k)\zeta(1-k)\frac{z^{k-1}}{(k-1)!}.
\end{aligned}
$$

由定理 16.2(3) 知 $\int_{{\mathbb{Z}}_p} x^{k-1}\,\mathrm{d}\mu_c(x) = (\partial^{k-1} F_c)(0) = (c^k - 1)\frac{B_k}{k}$（当 $k \ge 2$ 时即 $(1 - c^k)\zeta(1-k)$）。又部分分式恒等式给出

$$
(\varphi\circ\psi)\!\left(\frac{1}{T}\right)
  = \frac{1}{p}\sum_{\zeta \in \mu_p} \frac{1}{(1+T)\zeta - 1}
  = \frac{1}{(1+T)^p - 1} = \varphi\!\left(\frac{1}{T}\right),
$$

由 $\varphi$ 的单射性得 $\psi(1/T) = 1/T$，进而 $\psi(F_c) = F_c$。因此限制到 ${\mathbb{Z}}_p^\times$ 给出 $(1 - \varphi\circ\psi)(F_c) = F_c - \varphi(F_c)$；而对任意幂级数有 $\partial^{k-1}(\varphi F)(0) = p^{k-1}(\partial^{k-1} F)(0)$，于是立即导出 (16.4)。显式公式 (16.3) 可通过检验 $B_1(x) = x - \frac{1}{2}$ 的 Raabe 分布关系 $\sum_{j=0}^{p-1} B_1(\frac{a+jp^n}{p^{n+1}}) = B_1(\frac{a}{p^n})$ 及对 $1 + T = \zeta_{p^n}$ 求值验证（$\mu_c(a+p^n{\mathbb{Z}}_p) = c B_1(\frac{\langle c^{-1}a\rangle_{p^n}}{p^n}) - B_1(\frac{\langle a\rangle_{p^n}}{p^n})$）。

(2) 选取 $c \in {\mathbb{Z}}$ 为模 $p$ 的原根（满足 $p \nmid c$ 且 $c$ 模 $p$ 阶为 $p-1$）。因 $(p-1)\nmid k$，有 $c^k \not\equiv 1 \pmod p$，故 $1 - c^k \in {\mathbb{Z}}_p^\times$。由 Euler 定理，对一切 $x \in {\mathbb{Z}}_p^\times$ 及 $k \equiv k' \pmod{(p-1)p^m}$，有 $x^{k-1} \equiv x^{k'-1} \pmod{p^{m+1}}$（且 $1 - c^k \equiv 1 - c^{k'} \pmod{p^{m+1}}$）。由于 $\mu_c$ 是 ${\mathbb{Z}}_p$-值有界测度，积分保持模 $p^{m+1}$ 同余：

$$
(1-c^k)(1-p^{k-1})\zeta(1-k) = \int_{{\mathbb{Z}}_p^\times} x^{k-1}\,\mathrm{d}\mu_c(x)
  \equiv \int_{{\mathbb{Z}}_p^\times} x^{k'-1}\,\mathrm{d}\mu_c(x) \pmod{p^{m+1}}.
$$

两端同除以单位 $1 - c^k \equiv 1 - c^{k'} \pmod{p^{m+1}}$ 即得 Kummer 同余 (16.5)。

(3) 对导子为 $p$ 的幂的 $\chi$，在 (16.7) 中令 $s = 1 - k$，则被积函数为 $\rho(x)x^{k-1}$，其中 $\rho=\chi\omega^{-k}$。当 $\rho$ 平凡时用 (16.4)；若 $\rho$ 的导子为 $q=p^n>1$，将 $F_c$ 中的 $1+T$ 换成 $\zeta_q^a e^z$，按 $\rho^{-1}(a)/G(\rho^{-1})$ 加权求和，即得

$$
(1-c\rho(c)\,\mathcal{S}_c)\left(-\sum_{a=1}^q \frac{\rho(a)e^{az}}{e^{qz}-1}\right),\qquad
  (\mathcal{S}_c h)(z)=h(cz).
$$

比较 $z^{k-1}/(k-1)!$ 的系数，得 $(1-\rho(c)c^k)L(1-k,\rho)$，故插值式成立。对非平凡 $\chi$ 可选 $\chi(c)\ne 1$，在 ${\mathbb{Z}}_p$ 上分母无零点。对 $\chi=\mathbf{1}$，$s=1$ 处分母有单零点，留数由插值式取 $k=(p-1)p^m\to0$ 算出：$-kL_p(1-k,\mathbf{1})=(1-p^{k-1})B_k\to1-p^{-1}$，其中 Bernoulli 数的极限见下。
确实，Faulhaber 公式给出 $B_k=\lim_{n\to\infty}p^{-n}\sum_{a=0}^{p^n-1}a^k$。对 $k\ge2$，相邻两层平均之差属于 $k{\mathbb{Z}}_p$：将 $(a+bp^n)^k$ 展开，一阶项用 $\sum_{b=0}^{p-1}b=p(p-1)/2$，其余项用 $\binom{k}{j}=(k/j)\binom{k-1}{j-1}$（$n\ge1$）。故沿上述序列 $B_k$ 与第一层平均有相同极限。

若 $\eta$ 的导子 $D>1$ 与 $p$ 互素，改用测度的 Amice 变换

$$
F_{\eta}(T) = -\frac{1}{G(\eta^{-1})}\sum_{a\in({\mathbb{Z}}/D{\mathbb{Z}})^\times} \frac{\eta^{-1}(a)}{(1+T)\zeta_D^a - 1} \in {\mathcal{O}}_L[[T]]
$$

（必要时扩大 $L$），在积分中用 $\chi_p$ 代替 $\chi$ 并去掉平滑分母。相同的 Gauss 和计算给出插值式。若 $(N,p)=1$，则
$\widetilde{F}_\chi(T)=-G(\chi^{-1})^{-1}\sum_{a\in({\mathbb{Z}}/N{\mathbb{Z}})^\times}\chi^{-1}(a)\log_p(1-(1+T)\zeta_N^a)$
满足 $\partial \widetilde{F}_\chi = F_\chi$。作用限制算子 $1-\varphi\circ\psi$ 并令 $T=0$，利用 $\prod_{\zeta\in\mu_p}(1-\zeta\zeta_N^a)=1-\zeta_N^{ap}$ 即得 Leopoldt 公式。$p\mid N$ 时直接引用 Leopoldt 公式。 $\blacksquare$

#### 例 16.4（$p=5$ 与 $\chi = \omega^2 = \bigl(\frac{\cdot}{5}\bigr)$ 的 Kubota–Leopoldt 插值与类数公式）

取 $p = 5$，Teichmüller 特征标的平方 $\omega^2$ 恰为实二次域 ${\mathbb{Q}}(\sqrt{5})$（类数 $h = 1$，基本单位 $\varepsilon = \frac{1+\sqrt{5}}{2}$）的 Legendre 特征标 $\chi_5(a) = (\frac{a}{5})$。由 (16.6)：

- 当 $k \equiv 2 \pmod 4$ 时，$\omega^{2-k} = \mathbf{1}$，故 $L_5(1-k, \omega^2) = -(1 - 5^{k-1})\frac{B_k}{k}$；例如 $k = 2$ 时 $L_5(-1, \omega^2) = -(1-5)\frac{1/6}{2} = \frac{1}{3} \equiv 2 + 3\cdot 5 + 1\cdot 5^2 + 3\cdot 5^3 \pmod{5^4}$。
- 当 $k \equiv 0 \pmod 4$ 时，$\omega^{2-k} = \omega^2$（导子 $5$，故 $\omega^2(5)=0$），有 $L_5(1-k, \omega^2) = -\frac{B_{k,\omega^2}}{k}$；直接算得 $B_{4,\omega^2} = -8$，故 $L_5(-3, \omega^2) = 2$。
- 在 $s = 1$ 处，由 Leopoldt 公式化简（实二次域 $G(\chi_5) = \sqrt{5}$）得 $p$-进类数公式：

$$
L_5(1, \omega^2) = \frac{2 h\,\log_5(\varepsilon)}{\sqrt{5}} = \frac{2\log_5\bigl(\frac{1+\sqrt{5}}{2}\bigr)}{\sqrt{5}}
    = 2 + 1\cdot 5 + 2\cdot 5^2 + 4\cdot 5^3 + \cdots \in {\mathbb{Z}}_5^\times.
$$

  因 $-\varepsilon^{10} = 1 + 5\bigl(-\frac{25+11\sqrt{5}}{2}\bigr)$ 且 $\log_5(-1)=0$，故 $\log_5(\varepsilon) = \frac{1}{10}\log_5(-\varepsilon^{10})$，且插值极限 $L_5(1 - 4\cdot 5^m, \omega^2) \equiv L_5(1, \omega^2) \pmod{5^{m+1}}$（例如 $k=4$ 给出 $2 \equiv L_5(1,\omega^2) \pmod 5$）。

从 $\mathrm{GL}_1$ 跃升至 $\mathrm{GL}_2$（模形式与椭圆曲线），插值工具由 Bernoulli 分布升级为 Manin 模符号。记 $\mathrm{Div}^0({\mathbb{P}}^1({\mathbb{Q}}))$ 为尖点集合 ${\mathbb{P}}^1({\mathbb{Q}}) = {\mathbb{Q}} \cup \{\infty\}$ 上次数为零的除子群，由符号 $\{r, s\} \coloneqq [s] - [r]$ 生成；对偶数权 $k \ge 2$，记 $V_{k-2} \coloneqq \operatorname{Sym}^{k-2}({\mathbb{Q}}^2) \cong {\mathbb{Q}}[X, Y]_{k-2}$ 为 $k-2$ 次齐次多项式空间，赋予 $\gamma = \bigl(\begin{smallmatrix}a & b \\ c & d\end{smallmatrix}\bigr) \in \mathrm{SL}_2({\mathbb{Z}})$ 的右作用 $(P \mid \gamma)(X, Y) \coloneqq P(aX + bY, cX + dY)$。对同余子群 $\Gamma \le \mathrm{SL}_2({\mathbb{Z}})$，**模符号空间**（space of modular symbols）定义为

$$
\mathcal{M}_k(\Gamma) \coloneqq \bigl(\mathrm{Div}^0({\mathbb{P}}^1({\mathbb{Q}})) \otimes_{\mathbb{Z}} V_{k-2}\bigr)_\Gamma.
$$

对 $\Gamma = \mathrm{SL}_2({\mathbb{Z}})$，由连分数约简算法，每个 $\{r, s\}$ 均可表为 $\mathrm{SL}_2({\mathbb{Z}})$-平移下的 $\{0, \infty\}$ 之和；令 $S \coloneqq \begin{pmatrix}0 & -1 \\ 1 & 0\end{pmatrix}$ 与 $U \coloneqq \begin{pmatrix}0 & -1 \\ 1 & -1\end{pmatrix}$（满足 $S^2 = -I, U^3 = I$），由 $\{0,\infty\} + S\{0,\infty\} = 0$ 及 $\{0,\infty\} + U\{0,\infty\} + U^2\{0,\infty\} = 0$，即得 **Manin 关系**（Manin relations）：

$$
\mathcal{M}_k(\mathrm{SL}_2({\mathbb{Z}})) \;\cong\; V_{k-2} \big/\, \langle P + P\mid S,\; P + P\mid U + P\mid U^2 \rangle. \tag{16.8}
$$

一般层级 $\Gamma_0(N)$ 上 Manin 符号由 ${\mathbb{P}}^1({\mathbb{Z}}/N{\mathbb{Z}})$ 指标化，同样仅由二项与三项关系完全确定。

> [!IMPORTANT] 命题 16.5（模符号分布与 Mazur–Swinnerton-Dyer $p$-进 $L$-函数）
> 设 $f \in S_k(\Gamma_0(N))$ 为新形式（$p \nmid N$），$T_p f = a_p f$，记 $\alpha \in \overline{{\mathbb{Q}}}_p$ 为 Hecke 多项式 $X^2 - a_p X + p^{k-1}$ 的一个根，并设 $v \coloneqq v_p(\alpha) < k - 1$（非临界斜率）。对 $r \in {\mathbb{Q}}$，选取周期 $\Omega_f^\pm \in {\mathbb{C}}^\times$，使
>
> $$
> \lambda_f^\pm(r) \coloneqq \frac{1}{2\Omega_f^\pm}\left(\int_\infty^r f(z)\,\mathrm{d} z \pm \int_\infty^{-r} f(z)\,\mathrm{d} z\right)
> $$
>
> 为代数数，在固定的 $p$-进嵌入下取值于 $L$ 的一个有界格（必要时扩大 $L$）。则在 ${\mathbb{Z}}_p$ 的紧开球上定义
>
> $$
> \mu_{f,\alpha}^\pm(a + p^n{\mathbb{Z}}_p) \coloneqq \frac{1}{\alpha^n}\lambda_f^\pm\!\left(\frac{a}{p^n}\right)
>   - \frac{p^{k-2}}{\alpha^{n+1}}\lambda_f^\pm\!\left(\frac{a}{p^{n-1}}\right) \tag{16.9}
> $$
>
> 满足有限可加分布条件 $\sum_{b=0}^{p-1}\mu_{f,\alpha}^\pm(a + b p^n + p^{n+1}{\mathbb{Z}}_p) = \mu_{f,\alpha}^\pm(a + p^n{\mathbb{Z}}_p)$，且增长阶为 $O(p^{nv})$：
>
> 1. **（常约化情形，$v_p(a_p) = 0$）**存在唯一单位根 $\alpha \in {\mathcal{O}}_L^\times$（$v = 0$），$\mu_{f,\alpha}^\pm$ 为有界 $p$-进测度；对权 $k=2$ 的有理椭圆曲线 $E/{\mathbb{Q}}$，其 Mellin 变换
>
> $$
> L_p(E, \alpha, s) \coloneqq \int_{{\mathbb{Z}}_p^\times} \langle x \rangle^{s-1}\,\mathrm{d}\mu_{f,\alpha}^+(x)
> $$
>
>   给出解析的 Mazur–Swinnerton-Dyer $p$-进 $L$-函数。取 $2\pi i\Omega_f^+=\Omega_E$，则 $L_p(E,\alpha,1)=(1-\alpha^{-1})^2L(E,1)/\Omega_E$。对导子为 $p^n$（$n\ge1$）的本原特征标 $\chi$，按 $\epsilon=\chi(-1)$ 选取符号，扭转插值公式为
>
> $$
> \int_{{\mathbb{Z}}_p^\times}\chi(x)\,\mathrm{d}\mu_{f,\alpha}^{\epsilon}(x)
>     =\frac{G(\chi)}{\alpha^n}\frac{L(f,\chi^{-1},1)}{2\pi i\Omega_f^{\epsilon}}.
> $$
> 2. **（超奇异约化情形，$v_p(a_p) > 0$）**对 $k=2$ 椭圆曲线，两根 $\alpha, \beta$ 均满足 $v_p(\alpha) = v_p(\beta) = \frac{1}{2} < 1$，分布 $\mu_{f,\alpha}^\pm$ 无界但属 $1/2$-容许分布（Amice–Vélu / Vishik 理论），唯一确定对数阶增长的解析函数 $L_p(E, \alpha, s), L_p(E, \beta, s)$；当 $a_p = 0$ 时经有理分圆对数分解可得到一对有界测度 $L_p^\pm(E, s)$，对接第 15 章的超奇异 Iwasawa 主猜想。

**证明.** 仅验证 $k = 2$ 时 (16.9) 的分布相容性（一般偶权 $k$ 只需在多项式模 $V_{k-2}$ 上并作二项展开）。由 Hecke 算子作用 $(T_p f)(z) = p f(pz) + \frac{1}{p}\sum_{b=0}^{p-1} f(\frac{z+b}{p}) = a_p f(z)$，沿路径从 $\infty$ 到 $\frac{a}{p^n}$ 积分并作变量代换：

$$
a_p \int_\infty^{a/p^n} f(z)\,\mathrm{d} z
  = \int_\infty^{a/p^{n-1}} f(w)\,\mathrm{d} w + \sum_{b=0}^{p-1} \int_\infty^{(a+bp^n)/p^{n+1}} f(w)\,\mathrm{d} w.
$$

除以 $\Omega_f^\pm$ 并代入 $a_p = \alpha + p\alpha^{-1}$，化为

$$
\sum_{b=0}^{p-1} \lambda_f^\pm\!\left(\frac{a+bp^n}{p^{n+1}}\right)
  = \left(\alpha + \frac{p}{\alpha}\right)\lambda_f^\pm\!\left(\frac{a}{p^n}\right)
  - \lambda_f^\pm\!\left(\frac{a}{p^{n-1}}\right).
$$

将 (16.9) 对 $b = 0, \dots, p-1$ 求和，注意到第二项与 $b$ 无关故乘以 $p$：

$$
\begin{aligned}
\sum_{b=0}^{p-1}\mu_{f,\alpha}^\pm(a+bp^n+p^{n+1}{\mathbb{Z}}_p)
  &= \frac{1}{\alpha^{n+1}}\sum_{b=0}^{p-1}\lambda_f^\pm\!\left(\frac{a+bp^n}{p^{n+1}}\right) - \frac{p}{\alpha^{n+2}}\lambda_f^\pm\!\left(\frac{a}{p^n}\right) \\
  &= \frac{1}{\alpha^n}\lambda_f^\pm\!\left(\frac{a}{p^n}\right) - \frac{1}{\alpha^{n+1}}\lambda_f^\pm\!\left(\frac{a}{p^{n-1}}\right)
  = \mu_{f,\alpha}^\pm(a+p^n{\mathbb{Z}}_p).
\end{aligned}
$$

因 $\lambda_f^\pm(r)$ 取值于有界格，立得 $|\mu_{f,\alpha}^\pm(a+p^n{\mathbb{Z}}_p)|_p \le C\cdot p^{nv}$。当 $v = 0$ 时 $\mu_{f,\alpha}^\pm$ 有界即构成 $p$-进测度；当 $0 < v < 1$ 时，上述球值及增长界给出对局部解析函数的唯一 $v$-容许积分。对一般权的 $1\le v<k-1$，还需由带多项式的模符号给出至 $\lfloor v\rfloor$ 阶的局部矩，才能应用 Amice–Vélu 与 Vishik 的延拓定理。 $\blacksquare$

## 16.2 Fontaine 周期环与 $p$-进 Hodge 理论

在复几何中（参见卷五第 18 章），紧 Kähler 流形的 Betti 上同调与 de Rham 上同调在系数扩张至 ${\mathbb{C}}$ 后发生 Hodge 分解；然而在 $p$-进域 $K/{\mathbb{Q}}_p$ 上，光滑射影簇 $X/K$ 的 $p$-进平展上同调 $H^i_{\text{ét}}(X_{\overline{K}}, {\mathbb{Q}}_p)$ 是带有连续 $G_K \coloneqq \operatorname{Gal}(\overline{K}/K)$-作用的 ${\mathbb{Q}}_p$-向量空间，而代数 de Rham 上同调 $H^i_{\mathrm{dR}}(X/K)$ 是带 Hodge 滤过的 $K$-向量空间。为了在二者之间建立比较同构，系数环 ${\mathbb{C}}$ 必须替换为一套既携带 $G_K$-作用、又携带滤过、Frobenius 与单值算子的 Fontaine 周期环体系。

全文固定有限扩张 $K/{\mathbb{Q}}_p$，剩余域 $k$，最大非分歧子扩张 $K_0 \coloneqq W(k)[1/p] \subset K$，代数闭包 $\overline{K}$ 及其 $p$-进完备化 ${\mathbb{C}}_p \coloneqq \widehat{\overline{K}}$（带整数环 ${\mathcal{O}}_{{\mathbb{C}}_p}$）。记 $\chi_{\mathrm{cyc}} : G_K \to {\mathbb{Z}}_p^\times$ 为 $p$-进分圆特征标，令 ${\mathbb{C}}_p(r) \coloneqq {\mathbb{C}}_p \otimes_{{\mathbb{Q}}_p} {\mathbb{Q}}_p(\chi_{\mathrm{cyc}}^r)$。

> [!IMPORTANT] 定理 16.6（Tate–Sen 上同调与 Hodge–Tate 权）
> 对任意整数 $r \in {\mathbb{Z}}$，连续 Galois 上同调满足
>
> $$
> H^0(G_K, {\mathbb{C}}_p(r)) = \begin{cases} K, & r = 0, \\ 0, & r \neq 0, \end{cases}
>   \qquad
>   H^1(G_K, {\mathbb{C}}_p(r)) \cong \begin{cases} K, & r = 0, \\ 0, & r \neq 0, \end{cases} \tag{16.10}
> $$
>
> 其中 $r = 0$ 时的 $H^1(G_K, {\mathbb{C}}_p)$ 由 $1$-上循环 $\log_p \circ \chi_{\mathrm{cyc}} \in \operatorname{Hom}_{\mathrm{cts}}(G_K, {\mathbb{Q}}_p)$ 张成。进一步，记分圆塔 $K_\infty \coloneqq K(\mu_{p^\infty})$、$H_K \coloneqq \operatorname{Gal}(\overline{K}/K_\infty)$ 与 $\Gamma_K \coloneqq \operatorname{Gal}(K_\infty/K)$。对任意有限维半线性 ${\mathbb{C}}_p$-表示 $W$，记 $W_{\mathrm{fin}}$ 为 $W^{H_K}$ 中 $\Gamma_K$-轨道位于有限维 $K$-子空间内的元素之并，则 $W_{\mathrm{fin}}$ 上存在典范 $K_\infty$-线性 **Sen 算子**（Sen operator）
>
> $$
> \Theta_{\mathrm{Sen}}(w) \coloneqq \lim_{\gamma \to 1} \frac{\gamma(w) - w}{\log_p \chi_{\mathrm{cyc}}(\gamma)},
> $$
>
> 其全体特征值（计重数）称为 $W$ 的广义 Hodge–Tate 权；$W$ 可分解为 $\bigoplus_r {\mathbb{C}}_p(r)^{h_r}$（即 Hodge–Tate 表示）当且仅当 $\Theta_{\mathrm{Sen}}$ 半单且所有特征值均属 ${\mathbb{Z}}$。

**证明要点.** 核心机制在于分圆塔 $K_\infty/K$ 的*深度分歧*（deeply ramified）性质，即有限层 $K_n = K(\mu_{p^n})$ 的差理想满足 $v_p(\mathfrak{d}_{K_{n+1}/K_n}) = 1 - O(p^{-n})$，导致规范化迹映射 $R_n \coloneqq [K_{n+1}:K_n]^{-1}\operatorname{Tr}_{K_{n+1}/K_n} : K_{n+1} \to K_n$ 的核满足 $\|x\|_p \le p^{c} \|(\gamma_n - 1)x\|_p$（对充分大的 $n$ 及 $\operatorname{Gal}(K_\infty/K_n)$ 的拓扑生成元 $\gamma_n$ 有一致常数 $c$）。由此：
(1) 利用近似迹的收缩界先证 $H^0(H_K, {\mathbb{C}}_p) = \widehat{K_\infty}$ 且 $H^1(H_K, {\mathbb{C}}_p) = 0$（前者为 Ax–Sen–Tate 定理，后者用 Tate 的上同调消失定理）；
(2) 借通胀–限制正合列归约到 $\Gamma_K$ 上对 $\widehat{K_\infty}(r)$ 的上同调计算。先取充分大的 $n$，对开子群 $\operatorname{Gal}(K_\infty/K_n)\cong{\mathbb{Z}}_p$ 考察算子 $\chi_{\mathrm{cyc}}(\gamma_n)^r\gamma_n-1$。在到 $K_n$ 的规范化迹的核上，Tate 的估计保证该算子可逆；在 $K_n$ 上，它是标量 $\chi_{\mathrm{cyc}}(\gamma_n)^r-1$，恰在 $r=0$ 时为零。由此算出核与余核，再取有限商 $\operatorname{Gal}(K_n/K)$ 的不动点即得 (16.10)。Sen 理论则是该下降机制在非交换矩阵系数 $\mathrm{GL}_d({\mathbb{C}}_p)$ 上的推广。 $\blacksquare$

为构造超越 $\mathbf{B}_{\mathrm{HT}}$ 的精细周期环，需先从 ${\mathcal{O}}_{{\mathbb{C}}_p}$ 构造特征 $p$ 的**倾斜环**（tilt）

$$
{\mathcal{O}}_{{\mathbb{C}}_p}^\flat \coloneqq \varprojlim_{x \mapsto x^p} {\mathcal{O}}_{{\mathbb{C}}_p}/p
  \;\cong\; \varprojlim_{x \mapsto x^p} {\mathcal{O}}_{{\mathbb{C}}_p}, \tag{16.11}
$$

后一环同构将兼容序列 $x = (x^{(0)}, x^{(1)}, \dots) \in \varprojlim_{x\mapsto x^p}{\mathcal{O}}_{{\mathbb{C}}_p}$ 赋予逐分量乘法与特征 $p$ 加法

$$
(x + y)^{(n)} \coloneqq \lim_{m \to \infty} \bigl(x^{(n+m)} + y^{(n+m)}\bigr)^{p^m} \in {\mathcal{O}}_{{\mathbb{C}}_p}
$$

（收敛性与环公理见习题 16.2）。其零号坐标投影 $x \mapsto x^\sharp \coloneqq x^{(0)}$ 连续保乘但不保加。${\mathcal{O}}_{{\mathbb{C}}_p}^\flat$ 是特征 $p$ 的完美完备秩 $1$ 赋值环，其赋值由 $|x|^\flat \coloneqq |x^\sharp|_p$ 给出，分式域 ${\mathbb{C}}_p^\flat \coloneqq \operatorname{Frac}({\mathcal{O}}_{{\mathbb{C}}_p}^\flat)$ 是特征 $p$ 的代数闭完备非阿基米德域。

取 $p$-典型 Witt 向量环 $A_{\inf} \coloneqq W({\mathcal{O}}_{{\mathbb{C}}_p}^\flat)$。因 ${\mathcal{O}}_{{\mathbb{C}}_p}^\flat$ 完美，每个元素唯一表为 Teichmüller 展开 $\sum_{n=0}^\infty [r_n]\,p^n$（$r_n \in {\mathcal{O}}_{{\mathbb{C}}_p}^\flat$），且 $A_{\inf}$ 带有连续 $G_K$-作用与环自同构 Frobenius $\varphi([r]) = [r^p]$。

> [!IMPORTANT] 命题 16.7（Fontaine 映射 $\theta$ 与主核理想）
> 存在典范 $G_K$-等变满环同态
>
> $$
> \theta : A_{\inf} = W({\mathcal{O}}_{{\mathbb{C}}_p}^\flat) \twoheadrightarrow {\mathcal{O}}_{{\mathbb{C}}_p},
>   \qquad \sum_{n=0}^\infty [r_n]\,p^n \longmapsto \sum_{n=0}^\infty r_n^\sharp\, p^n.
> $$
>
> 任取兼容 $p$-幂根序列 $p^\flat \coloneqq (p, p^{1/p}, p^{1/p^2}, \dots) \in {\mathcal{O}}_{{\mathbb{C}}_p}^\flat$ 与兼容的本原 $p$-幂单位根序列 $\varepsilon \coloneqq (1, \zeta_p, \zeta_{p^2}, \dots) \in {\mathcal{O}}_{{\mathbb{C}}_p}^\flat$，则 $\ker(\theta)$ 是由非零因子 $\xi \coloneqq p - [p^\flat]$（亦可换作 $\tilde{\xi} \coloneqq \frac{[\varepsilon]-1}{[\varepsilon^{1/p}]-1} = \sum_{j=0}^{p-1}[\varepsilon^{j/p}]$）生成的主理想。

**证明.** *环同态性*：对每个 $m \ge 1$，记 Witt 向量第 $m$ 个幽灵映射 $w_m : W({\mathcal{O}}_{{\mathbb{C}}_p}) \to {\mathcal{O}}_{{\mathbb{C}}_p}/p^m$，$(a_0, a_1, \dots) \mapsto \sum_{n=0}^{m-1} a_n^{p^{m-1-n}} p^n$。因 $a \equiv b \pmod p \implies a^{p^r} \equiv b^{p^r} \pmod{p^{r+1}}$，该环同态唯一分解通过 $W({\mathcal{O}}_{{\mathbb{C}}_p}/p)$。将其与第 $(m-1)$ 分量映射诱导的环同态 $W({\mathcal{O}}_{{\mathbb{C}}_p}^\flat) \to W({\mathcal{O}}_{{\mathbb{C}}_p}/p)$ 复合，直接验证即与 $\theta \bmod p^m$ 一致；取逆极限得 $\theta$ 为环同态。

*满射性*：因 ${\mathbb{C}}_p$ 代数闭，其整数环中的每个元素皆有 $p$-幂根，故 ${\mathcal{O}}_{{\mathbb{C}}_p}^\flat \to {\mathcal{O}}_{{\mathbb{C}}_p}/p$ 满射，从而 $\theta \bmod p$ 满射；由 $A_{\inf}$ 与 ${\mathcal{O}}_{{\mathbb{C}}_p}$ 的 $p$-进完备性即得 $\theta$ 满射。

*主理想核*：显然 $\theta(\xi) = p - (p^\flat)^\sharp = 0$。模 $p$ 后，$\xi$ 的像是整环 ${\mathcal{O}}_{{\mathbb{C}}_p}^\flat$ 中的非零元 $-p^\flat$。因 $A_{\inf}$ 无 $p$-挠且 $p$-进分离，$\xi$ 是非零因子。又有

$$
A_{\inf}/(\xi,p) = {\mathcal{O}}_{{\mathbb{C}}_p}^\flat/(p^\flat) \;\xrightarrow{\;\sim\;}\; {\mathcal{O}}_{{\mathbb{C}}_p}/p.
$$

故任意 $y\in\ker\theta$ 可写成 $y=\xi z_0+p y_1$，而 ${\mathcal{O}}_{{\mathbb{C}}_p}$ 无 $p$-挠，故 $y_1\in\ker\theta$。迭代并取极限得 $y=\xi\sum_{i\ge0}p^i z_i$。最后 $\theta(\tilde{\xi})=\sum_{j=0}^{p-1}\zeta_p^j=0$，且 $\tilde{\xi}\bmod p=(\varepsilon^{1/p}-1)^{p-1}$ 与 $p^\flat$ 的赋值均为 $1$，故 $\tilde{\xi}/\xi$ 模 $p$ 为单位，从而在 $A_{\inf}$ 中也是单位。 $\blacksquare$

> [!NOTE] 定义 16.8（Fontaine 四级周期环塔）
> 基于 $A_{\inf}$ 与 $\theta_{{\mathbb{Q}}} : A_{\inf}[1/p] \twoheadrightarrow {\mathbb{C}}_p$，依次构造四类周期环：
>
> 1. **de Rham 周期环 $\mathbf{B}_{\mathrm{dR}}$**：定义 $\mathbf{B}_{\mathrm{dR}}^+ \coloneqq \varprojlim_n A_{\inf}[1/p]/(\ker\theta_{{\mathbb{Q}}})^n$，这是剩余域为 ${\mathbb{C}}_p$ 的完备离散赋值环，极大理想由 $\xi$ 生成。元素 $[\varepsilon] - 1 \in \ker\theta$ 在 $\mathbf{B}_{\mathrm{dR}}^+$ 中拓扑幂零，从而定义 **$p$-进 $2\pi i$ 元素**
>
> $$
> t \coloneqq \log([\varepsilon]) = \sum_{n=1}^\infty \frac{(-1)^{n-1}}{n}\bigl([\varepsilon] - 1\bigr)^n \in \ker\theta_{\mathbf{B}_{\mathrm{dR}}^+},
> $$
>
>   它是 $\mathbf{B}_{\mathrm{dR}}^+$ 的一致化元且满足 $g(t) = \chi_{\mathrm{cyc}}(g)\,t$（$g \in G_K$）。令 $\mathbf{B}_{\mathrm{dR}} \coloneqq \mathbf{B}_{\mathrm{dR}}^+[1/t]$，赋予递减 ${\mathbb{Z}}$-滤过 $\mathrm{Fil}^r \mathbf{B}_{\mathrm{dR}} \coloneqq t^r \mathbf{B}_{\mathrm{dR}}^+$。由定理 16.6 知 $(\mathbf{B}_{\mathrm{dR}})^{G_K} = K$。
> 2. **Hodge–Tate 周期环 $\mathbf{B}_{\mathrm{HT}}$**：定义为 $\mathbf{B}_{\mathrm{dR}}$ 的相伴分次环
>
> $$
> \mathbf{B}_{\mathrm{HT}} \coloneqq \mathrm{gr}^\bullet \mathbf{B}_{\mathrm{dR}}
>     = \bigoplus_{r \in {\mathbb{Z}}} \mathrm{Fil}^r \mathbf{B}_{\mathrm{dR}} / \mathrm{Fil}^{r+1}\mathbf{B}_{\mathrm{dR}}
>     \;\cong\; \bigoplus_{r \in {\mathbb{Z}}} {\mathbb{C}}_p\cdot t^r = \bigoplus_{r \in {\mathbb{Z}}} {\mathbb{C}}_p(r).
> $$
> 3. **晶态周期环 $\mathbf{B}_{\mathrm{cris}}$**：令 $A_{\mathrm{cris}}$ 为 $A_{\inf}$ 沿 $\ker\theta = (\xi)$ 的 $p$-进完备除幂包络（即 $A_{\inf}[\xi^n/n! : n \ge 1]$ 的 $p$-进完备化）。则 $t \in A_{\mathrm{cris}}$，且 $A_{\inf}$ 上的 Frobenius $\varphi$ 延拓至 $A_{\mathrm{cris}}$ 并满足 $\varphi(t) = pt$。定义 $\mathbf{B}_{\mathrm{cris}}^+ \coloneqq A_{\mathrm{cris}}[1/p]$、$\mathbf{B}_{\mathrm{cris}} \coloneqq A_{\mathrm{cris}}[1/t] \subset \mathbf{B}_{\mathrm{dR}}$，其上兼具 $G_K$-作用、Frobenius $\varphi$ 与继承自 $\mathbf{B}_{\mathrm{dR}}$ 的滤过，且 $(\mathbf{B}_{\mathrm{cris}})^{G_K} = K_0$。
> 4. **半稳定周期环 $\mathbf{B}_{\mathrm{st}}$**：令 $u \coloneqq \log([p^\flat]/p) = -\sum_{n=1}^\infty \frac{1}{n}(1 - [p^\flat]/p)^n \in \mathbf{B}_{\mathrm{dR}}^+$，可证 $u$ 在 $\mathbf{B}_{\mathrm{cris}}$ 上超越。定义 $\mathbf{B}_{\mathrm{st}} \coloneqq \mathbf{B}_{\mathrm{cris}}[u] \subset \mathbf{B}_{\mathrm{dR}}$，赋予 Frobenius $\varphi(u) \coloneqq pu$ 与 $\mathbf{B}_{\mathrm{cris}}$-导子（**单值算子**）$N \coloneqq -\frac{\mathrm{d}}{\mathrm{d} u}$，满足核心交换关系
>
> $$
> N\varphi = p\,\varphi N, \qquad \mathbf{B}_{\mathrm{st}}^{N=0} = \mathbf{B}_{\mathrm{cris}}, \qquad (\mathbf{B}_{\mathrm{st}})^{G_K} = K_0. \tag{16.12}
> $$

下面示意四类周期环的关系，右侧竖线表示取相伴分次，并非环同态。

![矢量示意图](./figures/tikz-e3387b29f0.svg)

对上述四个周期环 $B \in \{\mathbf{B}_{\mathrm{HT}}, \mathbf{B}_{\mathrm{dR}}, \mathbf{B}_{\mathrm{st}}, \mathbf{B}_{\mathrm{cris}}\}$（令 $E \coloneqq B^{G_K}$，分别为 $K, K, K_0, K_0$），任意有限维连续 $p$-进 Galois 表示 $V \in {\mathbf{Rep}}_{{\mathbb{Q}}_p}(G_K)$ 均可赋予 $E$-向量空间（附带相应的分次、滤过、$(\varphi, N)$ 结构）

$$
D_B(V) \coloneqq (B \otimes_{{\mathbb{Q}}_p} V)^{G_K}.
$$

由于四环皆为 $G_K$-正则环，线性无关性导出基本不等式 $\dim_E D_B(V) \le \dim_{{\mathbb{Q}}_p} V$。当等号成立时（等价于典范比较映射 $B \otimes_E D_B(V) \to B \otimes_{{\mathbb{Q}}_p} V$ 为同构），称 $V$ 为 **$B$-可容许表示**（$B$-admissible representation），依次称为 **Hodge–Tate**、**de Rham**、**半稳定**（semistable）与**晶态**（crystalline）表示。我们约定 ${\mathbb{C}}_p(1)$ 的 Hodge–Tate 权为 $+1$（即 $D_{\mathrm{dR}}(V)$ 的滤过跳跃位 $-r$ 对应 Hodge–Tate 权 $r$）。

> [!IMPORTANT] 定理 16.9（可容许表示层级、$p$-进比较定理与棱镜上同调）
> 1. **（四级严格层级与线性代数分类）**对 $V \in {\mathbf{Rep}}_{{\mathbb{Q}}_p}(G_K)$，成立严格蕴含链
>
> $$
> \text{晶态} \;\Longrightarrow\; \text{半稳定} \;\Longrightarrow\; \text{de Rham} \;\Longrightarrow\; \text{Hodge--Tate}.
> $$
>
>   更深地：**$p$-进单值定理**断言 $V$ 是 de Rham 表示当且仅当 $V$ 是**潜在半稳定**的（限制到某有限扩张 $K'/K$ 的 Galois 群后半稳定）；**Colmez–Fontaine 定理**断言 $D_{\mathrm{st}}$（及 $D_{\mathrm{cris}}$）给出半稳定（及晶态）表示范畴到弱可容许滤过 $(\varphi, N)$-模（及滤过 $\varphi$-模）范畴的等价（弱可容许要求 $t_H(D)=t_N(D)$，且对每个稳定子对象 $D'$，用诱导滤过计算有 $t_H(D')\le t_N(D')$，其中 $t_H,t_N$ 分别为 Hodge 与 Newton 斜率之和）。
> 2. **（$p$-进 Hodge 比较定理 $C_{\mathrm{dR}}, C_{\mathrm{cris}}, C_{\mathrm{st}}$）**设 $X$ 为 $K$ 上光滑射影簇。则对一切 $i \ge 0$，$V \coloneqq H^i_{\text{ét}}(X_{\overline{K}}, {\mathbb{Q}}_p)$ 是 de Rham 表示，且存在典范 $G_K$-等变、保滤过的 **$C_{\mathrm{dR}}$ 比较同构**：
>
> $$
> H^i_{\text{ét}}(X_{\overline{K}}, {\mathbb{Q}}_p) \otimes_{{\mathbb{Q}}_p} \mathbf{B}_{\mathrm{dR}} \;\cong\; H^i_{\mathrm{dR}}(X/K) \otimes_K \mathbf{B}_{\mathrm{dR}}, \tag{16.13}
> $$
>
>   取相伴分次即得 **Hodge–Tate 分解** $H^i_{\text{ét}}(X_{\overline{K}}, {\mathbb{Q}}_p)\otimes_{{\mathbb{Q}}_p}{\mathbb{C}}_p \cong \bigoplus_{a+b=i} H^b(X, \Omega^a_{X/K})\otimes_K {\mathbb{C}}_p(-a)$。若 $X$ 具有光滑（或半稳定）射影整模型 $\mathfrak{X}/{\mathcal{O}}_K$，则 $V$ 是晶态（或半稳定）表示，且存在保 $(\varphi, N)$ 与滤过的 **$C_{\mathrm{cris}}$ / $C_{\mathrm{st}}$ 比较同构**：
>
> $$
> H^i_{\text{ét}}(X_{\overline{K}}, {\mathbb{Q}}_p) \otimes_{{\mathbb{Q}}_p} \mathbf{B}_{\mathrm{cris}}
>     \;\cong\; H^i_{\mathrm{cris}}(\mathfrak{X}_k/W(k)) \otimes_{W(k)} \mathbf{B}_{\mathrm{cris}}
> $$
>
>   （半稳定情形以 Hyodo–Kato 上同调与 $\mathbf{B}_{\mathrm{st}}$ 替换）。
> 3. **（棱镜上同调概览）**一个**棱镜**（prism）是指对偶 $(A, I)$，其中 $A$ 为配备 $p$-导子 $\delta$（满足 $\varphi(x) = x^p + p\delta(x)$）的 $\delta$-环，$I \subset A$ 为 Cartier 除子理想且 $A$ 关于 $(p, I)$ 导出完备、满足 $p \in I + \varphi(I)A$（典范例为 $(A_{\inf}, (\xi))$）。设棱镜有界，即 $A/I$ 的 $p$-幂挠元被某个固定的 $p$ 的幂零化。对 $A/I$ 上光滑 $p$-进形式概形 $\mathfrak{X}$，存在统一的整系数**棱镜上同调**（prismatic cohomology）$R\Gamma_{\triangle}(\mathfrak{X}/A)$，其在不同基换下同时回收 de Rham（沿 $A\xrightarrow{\varphi}A\to A/I$ 作导出基换）、Hodge–Tate（沿 $A\to A/I$ 作导出基换并赋予共轭滤过）、晶态（在晶态棱镜 $(W(k), (p))$ 处）与 $p$-进平展上同调（在 $A_{\inf}$ 情形，反转 $I$、作导出 $p$-进完备化并取 $\varphi$ 的同伦不动点），且通过 Nygaard 滤过与拓扑循环同调 $\mathrm{TC}^-$/$\mathrm{THH}$ 的圆周等变结构相连（衔接卷四第 21 章的谱代数几何迹方法）。

**证明要点.** (1) 包含关系由 $\mathbf{B}_{\mathrm{cris}} \subset \mathbf{B}_{\mathrm{st}} \subset \mathbf{B}_{\mathrm{dR}}$ 及取相伴分次 $\mathbf{B}_{\mathrm{HT}} = \mathrm{gr}^\bullet \mathbf{B}_{\mathrm{dR}}$ 立刻导出（若 $B_1 \subset B_2$ 且 $\dim D_{B_1}(V) = \dim V$，则 $B_2 \otimes_{E_1} D_{B_1}(V) \cong B_2 \otimes_{{\mathbb{Q}}_p} V$，取 $G_K$-不动点立得 $\dim_{E_2} D_{B_2}(V) = \dim V$）。严格性可由显式低维反例见证：例 16.10 的 Tate 椭圆曲线是半稳定但非晶态的；有分歧的有限阶特征标是 de Rham 但非半稳定的。再由局部 Euler 示性数公式，$H^1(G_K,{\mathbb{Q}}_p(-1))\neq0$。取非分裂扩张 $0\to{\mathbb{Q}}_p(-1)\to V\to{\mathbb{Q}}_p\to0$，由 (16.10) 知它在 ${\mathbb{C}}_p$ 上分裂，故为 Hodge–Tate 表示。若它是 de Rham 表示，则在某有限 Galois 扩张上半稳定。此时对应模的斜率 $1$ 子空间来自 ${\mathbb{Q}}_p(-1)$，也是 $\mathrm{Fil}^1$ 在标量扩张后所给的直线；斜率 $0$ 的补空间被 $N$ 零化，因为 $N$ 降斜率 $1$。于是模按斜率分裂，表示也在该有限扩张上分裂。对截面取有限 Galois 群平均即得原扩张分裂，矛盾。

(2) $C_{\mathrm{dR}}$ 与 $C_{\mathrm{cris}}$ 的证明（Faltings 几乎平展法、Tsuji 合成上同调法或基于第 16.3 节的 pro-étale 层法）均围绕局部构造进行：在 $X$ 的 pro-étale 位点上引入周期环层 $\mathbb{B}_{\mathrm{dR}}^+$ 与带联络的相对 de Rham 周期层 $\mathcal{O}\mathbb{B}_{\mathrm{dR}}^+$，借局部 Poincaré 引理给出正合列 $0 \to \mathbb{B}_{\mathrm{dR}}^+ \to \mathcal{O}\mathbb{B}_{\mathrm{dR}}^+ \xrightarrow{\nabla} \mathcal{O}\mathbb{B}_{\mathrm{dR}}^+ \otimes \Omega^1_X \to \cdots$；随后由几乎纯度定理将局部上同调计算化归至几乎零消失，并经类完美覆叠的投影公式推出整体比较同构 (16.13)。 $\blacksquare$

#### 例 16.10（分圆特征标与 Tate 椭圆曲线的 $p$-进 Hodge 不变量）

1. **分圆特征标 ${\mathbb{Q}}_p(1)$**：以 $e_1$ 为 ${\mathbb{Q}}_p(1)$ 的基元，则 $v_0 \coloneqq t^{-1} \otimes e_1 \in \mathbf{B}_{\mathrm{cris}} \otimes_{{\mathbb{Q}}_p} {\mathbb{Q}}_p(1)$ 满足 $g(v_0) = (\chi_{\mathrm{cyc}}(g)^{-1} t^{-1}) \otimes (\chi_{\mathrm{cyc}}(g) e_1) = v_0$，故 $D_{\mathrm{cris}}({\mathbb{Q}}_p(1)) = K_0 v_0$ 维数为 $1$，从而 ${\mathbb{Q}}_p(1)$ 为晶态表示（详见习题 16.4）。其 Frobenius 为 $\varphi(v_0) = p^{-1}v_0$（Newton 斜率 $-1$），滤过在 $r = -1$ 处跃变（Hodge 斜率 $-1$，Hodge–Tate 权为 $+1$），恰满足弱可容许条件。
2. **Tate 椭圆曲线 $E_q$**：设 $q \in K^\times$ 且 $v_p(q) > 0$，则 $E_q(\overline{K}) \cong \overline{K}^\times / q^{\mathbb{Z}}$ 具有乘性坏约化。其 $p$-进 Tate 模 $V_p(E_q)$ 嵌入非分裂短正合列 $0 \to {\mathbb{Q}}_p(1) \to V_p(E_q) \to {\mathbb{Q}}_p \to 0$，Kummer 类由 $q^{1/p^n}$ 决定。在 $\mathbf{B}_{\mathrm{st}}$ 中选取 $u_q \coloneqq \log([q^\flat]/q) + \log_p(q) \in \mathbf{B}_{\mathrm{st}}$（取 $\log_p(p) = 0$ 的 Iwasawa 分支，满足 $\varphi(u_q) = p u_q$ 且 $N(u_q) = -v_p(q) \neq 0$），可得二维 $K_0$-模 $D_{\mathrm{st}}(V_p(E_q)) = K_0 e_1 \oplus K_0 e_2$，其上 $\varphi(e_1) = p^{-1}e_1$、$\varphi(e_2) = e_2$，而单值算子满足 $N(e_2) = e_1 \neq 0$、$N(e_1) = 0$。故 $V_p(E_q)$ 是半稳定表示，但因 $N \neq 0$ 绝非晶态表示。

## 16.3 类完美空间、钻石与 Shimura 簇

第 16.2 节中的倾斜环 ${\mathcal{O}}_{{\mathbb{C}}_p}^\flat$ 将特征 $0$ 域 ${\mathbb{C}}_p$ 映射到了特征 $p$ 域 ${\mathbb{C}}_p^\flat$，且完整保留绝对 Galois 群信息。将这一现象从单点推广到高维刚性解析空间，便诞生了类完美空间与钻石理论——它把混合特征 $(0, p)$ 的困难几何问题经“倾斜”整体搬运至等特征 $p$ 世界求解。

> [!NOTE] 定义 16.11（类完美域与类完美 Tate 环）
> 1. 完备非阿基米德域 $K$（带秩 $1$ 赋值 $|\cdot|_K$，整数环 ${\mathcal{O}}_K$）称为**类完美域**（perfectoid field），若：(i) 值群 $|K^\times| \subset {\mathbb{R}}_{>0}$ 非离散；(ii) $|p|_K < 1$；(iii) Frobenius 同态 $\Phi : {\mathcal{O}}_K/p \to {\mathcal{O}}_K/p$（$x \mapsto x^p$）满射。
> 2. 设 $R$ 为拓扑环。若 $R$ 含有开有界子环 $R_0 \subset R$ 与拓扑幂零单位元 $\varpi \in R$（称为**伪一致化元**，pseudo-uniformizer），则称 $R$ 为 **Tate 环**（Tate ring）。记 $R^\circ \subset R$ 为幂有界元子环。一个完备、一致（即 $R^\circ$ 有界）的 Tate 环 $R$ 称为**类完美 Tate 环**（perfectoid Tate ring），若存在伪一致化元 $\varpi \in R$ 使得 $\varpi^p \mid p$ 于 $R^\circ$ 中且 Frobenius 映射
>
> $$
> \Phi : R^\circ/\varpi \;\xrightarrow{\;\sim\;}\; R^\circ/\varpi^p, \qquad x \longmapsto x^p
> $$
>
>   为同构（在保留 $\varpi^p\mid p$ 的条件下，等价于 $\Phi : R^\circ/p \to R^\circ/p$ 满射）。
> 3. 对类完美 Tate 环 $R$，定义其**倾斜**（tilt）为拓扑环 $R^\flat \coloneqq \varprojlim_{x\mapsto x^p} R$，具有逐分量乘法与特征 $p$ 加法 $(x+y)^{(i)} \coloneqq \lim_{n\to\infty}(x^{(i+n)}+y^{(i+n)})^{p^n}$，构成特征 $p$ 的完美类完美 Tate 环，且 $(R^\flat)^\circ \cong \varprojlim_\Phi R^\circ/\varpi$。

注意当 $\operatorname{char}(R) = p$ 时，条件 $\varpi^p \mid 0$ 平凡成立，故特征 $p$ 的类完美 Tate 环恰为完美完备 Tate 环（如 ${\mathbb{F}}_p((t^{1/p^\infty}))^\wedge$）。而任何离散赋值域（如 ${\mathbb{Q}}_p$ 或其有限扩张）皆*不是*类完美域：若 $\varpi$ 为非零极大理想元，则 ${\mathcal{O}}_K/\varpi$ 与 ${\mathcal{O}}_K/\varpi^p$ 作为 Artin 局部环长度不等，Frobenius 绝非同构。

> [!IMPORTANT] 定理 16.12（Fontaine–Wintenberger 倾斜等价与逆倾斜分类）
> 1. **（Fontaine–Wintenberger 定理）**设 $K$ 为类完美域，则 $K^\flat = \operatorname{Frac}({\mathcal{O}}_K^\flat)$ 为特征 $p$ 类完美域；$K$ 的任意有限扩张 $L/K$ 仍是类完美域，且倾斜函子 $L \mapsto L^\flat$ 给出有限可分扩张范畴的等价 $\mathbf{FEt}_K \simeq \mathbf{FEt}_{K^\flat}$，从而诱导绝对 Galois 群的典范拓扑群同构
>
> $$
> \operatorname{Gal}(\overline{K}/K) \;\cong\; \operatorname{Gal}(\overline{K^\flat}/K^\flat). \tag{16.14}
> $$
> 2. **（类完美代数与逆倾斜分类）**设 $R$ 为类完美 Tate 环，则倾斜函子 $S \mapsto S^\flat$ 诱导类完美 $R$-代数范畴与类完美 $R^\flat$-代数范畴的等价。更一般地，类完美对 $(S, S^+)$（$S^+ \subset S^\circ$ 为开整闭子环）的范畴等价于三元组 $(R_0, R_0^+, J)$ 的范畴，其中 $R_0$ 为特征 $p$ 类完美 Tate 环，$R_0^+ \subset R_0^\circ$ 为开整闭子环，$J \subset W(R_0^+)$ 为 $1$ 次本原理想（由 $\xi = p + [\varpi]\alpha$ 生成，$\varpi \in R_0^+$ 为伪一致化元）；互逆函子分别为 $(S, S^+) \mapsto (S^\flat, S^{\flat+}, \ker\theta)$ 与 $(R_0, R_0^+, J) \mapsto \bigl(W(R_0^+)[[\varpi]^{-1}]/J,\; W(R_0^+)/J\bigr)$。

**证明要点.** 对于 (2)，命题 16.7 的证明逐字推广至任意类完美对 $(S, S^+)$：选取带 $p$-幂根序列 $\varpi^\flat \in S^{\flat+}$ 的伪一致化元 $\varpi = (\varpi^\flat)^\sharp$（$\varpi^p \mid p$），映射 $\theta : W(S^{\flat+}) \twoheadrightarrow S^+$ 的核由 $1$ 次本原非零因子 $\xi = p + [\varpi^\flat]\alpha$ 生成，且 $S^{\flat+} = \varprojlim_{x\mapsto x^p} S^+$ 与 $S^+ \subset S^\circ$ 在共同商环 $S^{\flat+}/\varpi^\flat \cong S^+/\varpi$ 的整闭子环下建立一一对应。反之，给定特征 $p$ 类完美对 $(R_0, R_0^+)$ 与 $1$ 次本原理想 $J = (\xi)$，由 $\xi$ 非零因子及 $[\varpi]$-进完备性可验证 $S^+ \coloneqq W(R_0^+)/J$ 无 $[\varpi]$-挠、$S \coloneqq S^+[\varpi^{-1}]$ 为完备一致类完美 Tate 环且其倾斜自然同构回 $(R_0, R_0^+)$。

对于 (1)，先对类完美 $K$-代数用 (2) 的逆倾斜构造：给定特征 $p$ 有限可分扩张 $L_0 / K^\flat$，取其整环 ${\mathcal{O}}_{L_0}$ 并构造逆倾斜 $L \coloneqq W({\mathcal{O}}_{L_0})[[\varpi^\flat]^{-1}]/(\xi_K)$（此处 $\xi_K$ 生成 $\ker\theta_K$），利用 $L_0/K^\flat$ 的可分性与几乎纯度技术可证 $L/K$ 是同次有限可分扩张且 $L^\flat \cong L_0$；反过来，任一有限可分扩张 $L/K$ 均由几乎平展下降保持类完美性（实质上化归为 ${\mathcal{O}}_L/\varpi$ 上的 Frobenius 满射），从而给出范畴等价与 Galois 群同构 (16.14)。 $\blacksquare$

#### 例 16.13（两类典型类完美域及其倾斜）

1. **Kummer 塔完备化** $K_{\mathrm{Kum}} \coloneqq {\mathbb{Q}}_p(p^{1/p^\infty})^\wedge$：值群为 $p^{{\mathbb{Z}}[1/p]}$（非离散），${\mathcal{O}}_{K_{\mathrm{Kum}}}/p \cong {\mathbb{F}}_p[t^{1/p^\infty}]/(t)$（$t = p^\flat$），故其倾斜为 $K_{\mathrm{Kum}}^\flat \cong {\mathbb{F}}_p((t^{1/p^\infty}))^\wedge$。
2. **分圆塔完备化** $K_{\mathrm{cyc}} \coloneqq {\mathbb{Q}}_p(\zeta_{p^\infty})^\wedge$：同样是类完美域，且取 $t \coloneqq \varepsilon - 1 \in {\mathcal{O}}_{K_{\mathrm{cyc}}}^\flat$ 亦得 $K_{\mathrm{cyc}}^\flat \cong {\mathbb{F}}_p((t^{1/p^\infty}))^\wedge$（完整证明见习题 16.5）。由此可见两个在特征 $0$ 中互不同构的类完美域（$K_{\mathrm{Kum}} \not\cong K_{\mathrm{cyc}}$）可以拥有同构的特征 $p$ 倾斜，二者对应 $W({\mathcal{O}}_{K^\flat})$ 上两个不同的 $1$ 次本原理想 $(p - [t])$ 与 $(\tilde{\xi})$；再由定理 16.12(1) 与 Krasner 引理（Hensel 域完备化不改变有限可分扩张范畴）推出 $\operatorname{Gal}(\overline{{\mathbb{Q}}_p}/{\mathbb{Q}}_p(p^{1/p^\infty})) \cong \operatorname{Gal}(\overline{{\mathbb{Q}}_p}/{\mathbb{Q}}_p(\zeta_{p^\infty}))$。

为将代数理论几何化，需引入 Huber 随伴空间框架。对一个 **Huber 对**（Huber pair）$(R, R^+)$（$R$ 为 Tate 环，$R^+ \subset R^\circ$ 为开整闭子环），其**随伴谱**（adic spectrum）$\mathrm{Spa}(R, R^+)$ 定义为 $R$ 上满足 $|R^+|_x \le 1$ 的连续赋值 $x$ 的等价类集合，以**有理开子集**

$$
U\!\left(\frac{f_1, \dots, f_n}{g}\right) \coloneqq \bigl\{x \in \mathrm{Spa}(R, R^+) : |f_i(x)| \le |g(x)| \neq 0,\ \forall i\bigr\}
$$

（要求 $(f_1, \dots, f_n)$ 生成 $R$ 的开理想）为拓扑基，成为谱空间（spectral space），并赋予完备化有理局部化预层 ${\mathcal{O}}_X$ 及整子预层 ${\mathcal{O}}_X^+$。由仿射类完美空间 $\mathrm{Spa}(R, R^+)$ 粘合而成的随伴空间称为**类完美空间**（perfectoid space）。在类完美环 $R^\circ$ 上，若模 $M$ 被一切伪一致化元 $\varpi$ 零化，则称 $M$ 为**几乎零模**（almost zero）；模去几乎零模的厚 Serre 子范畴即得几乎模范畴 $R^{\circ a}\text{-}\mathbf{Mod}$。

> [!IMPORTANT] 定理 16.14（类完美空间倾斜等价、几乎纯度与 pro-étale / v-拓扑）
> 1. **（几何倾斜等价）**对任意类完美对 $(R, R^+)$，$X = \mathrm{Spa}(R, R^+)$ 的结构预层 ${\mathcal{O}}_X$ 为层，每个有理开子集 $U \subset X$ 上 ${\mathcal{O}}_X(U)$ 仍是类完美 Tate 环；映射 $x \mapsto x^\flat$（由 $|f(x^\flat)| \coloneqq |f^\sharp(x)|$ 定义）给出底层空间同胚 $|X| \cong |X^\flat|$，保持有理开集且对每块有理开集满足 ${\mathcal{O}}_X(U)^\flat \cong {\mathcal{O}}_{X^\flat}(U^\flat)$。整体上，倾斜函子 $Y \mapsto Y^\flat$ 诱导 $X$ 上类完美空间范畴与 $X^\flat$ 上类完美空间范畴的等价。
> 2. **（几乎纯度定理）**若 $X = \mathrm{Spa}(R, R^+)$ 为仿射类完美空间且 $Y \to X$ 为有限平展态射，则 $Y$ 仍为仿射类完美空间，平展位点同构 $X_{\text{ét}} \simeq X^\flat_{\text{ét}}$；且对一切 $i > 0$，上同调群 $H^i(X, {\mathcal{O}}_X^+)$ 是几乎零 $R^+$-模。
> 3. **（pro-étale 与 v-拓扑）**称仿射类完美空间态射 $Y \to X$ 为**仿射 pro-étale**的，若它可表为仿射平展态射 $Y_i \to X$ 的滤过逆极限；称态射族 $\{Y_i \to X\}$ 为**v-覆盖**（v-cover），若 $X$ 的每个拟紧开子集均可被有限个 $Y_i$ 的拟紧开子集之像覆叠。类完美空间范畴 $\mathbf{Perfd}$ 上的 v-拓扑是次典范的，且对仿射类完美空间 $X = \mathrm{Spa}(R, R^+)$ 有 $H^0_v(X, {\mathcal{O}}_X) = R$、$H^i_v(X, {\mathcal{O}}_X) = 0$（$i > 0$）以及 $H^i_v(X, {\mathcal{O}}_X^+)$ 对 $i > 0$ 几乎零。

**证明要点.** (1) 由有理开集的乘性逼近引理：任意 $f \in R$ 可在局部由倾斜元之像 $g^\sharp$ 逼近，确保有理开集在 $|X| \leftrightarrow |X^\flat|$ 下精确对应；局部完美化则利用定理 16.12(2) 将特征 $p$ 上熟知的 Tate 无环性经逆倾斜拉回特征 $0$。
(2) 先用有限平展扩张在特征 $p$ 完美环上自动完美且几乎平展的性质，再借倾斜等价把 $X^\flat_{\mathrm{f\text{ét}}} \simeq X_{\mathrm{f\text{ét}}}$ 与 $H^i(X^\flat, {\mathcal{O}}_{X^\flat}^+/\varpi^\flat)^a = 0$ 经 $S^+/\varpi \cong S^{\flat+}/\varpi^\flat$ 与 $\varpi$-进极限搬回特征 $0$。
(3) 关键步骤是将任意仿射类完美空间经 pro-étale 覆盖拉回至**严格完全不连通**（strictly totally disconnected）类完美空间（其每个连通分支均为 $\mathrm{Spa}(C, C^+)$，$C$ 代数闭）：在此基底上，对仿射类完美空间的满射 $\mathrm{Spa}(S,S^+)\to\mathrm{Spa}(R,R^+)$，映射 $R^+/\varpi\to S^+/\varpi$ 忠实平坦，从而由经典 fpqc 下降导出 v-拓扑上的结构层下降与高阶几乎消失。 $\blacksquare$

> **注 16.15（在高维权–单值猜想中的应用）**：设 $K/{\mathbb{Q}}_p$ 为有限扩张，$X\subset{\mathbb{P}}^n_K$ 为光滑射影完全交。权–单值猜想预言 $H^i_{\text{ét}}(X_{\overline K},{\mathbb{Q}}_\ell)$（$\ell\ne p$）的单值滤过经平移后与 Frobenius 权滤过一致。取一致化元 $\pi$，先扩张到类完美域 $L=K(\pi^{1/p^\infty})^\wedge$。射影空间沿坐标 $p$ 次幂映射的逆极限给出类完美空间 $\widetilde{{\mathbb{P}}}^n_L$，其倾斜为 $\widetilde{{\mathbb{P}}}^n_{L^\flat}$。Scholze 的方法是把 $X$ 的充分小管状开邻域拉回这座塔，再在倾斜一侧用代数方程逼近，得到落入相应开邻域的等维代数簇。必要时对它作改换（alteration）得到光滑射影簇 $Y$。利用邻域上同调比较及 Poincaré 对偶，可将 $X$ 的上同调实现为 $Y$ 的上同调的直和因子，最终归约至 Deligne 的等特征 $p$ 权–单值定理。

普通刚性解析簇（如 $\mathrm{Spa}({\mathbb{Q}}_p, {\mathbb{Z}}_p)$ 或 ${\mathbb{P}}^n_{{\mathbb{Q}}_p}$）并非类完美空间，却总能被类完美空间作 pro-étale 覆盖（如沿无限 Galois 覆叠取逆极限）。若类比代数空间之于概形，允许对类完美空间作 pro-étale 商，即得**钻石**理论。

> [!NOTE] 定义 16.16（钻石与解析随伴空间的钻石化）
> 记 $\mathbf{Perf}$ 为特征 $p$ 类完美空间范畴。
>
> 1. $\mathbf{Perf}$ 上关于 pro-étale 拓扑的层 $Y$ 称为**钻石**（diamond），若存在 $X \in \mathbf{Perf}$ 及可表等价关系 $R \subset X \times X$（双投影 $s, t : R \to X$ 均为 pro-étale 态射）使得 $Y \cong X/R$。若 $Y$ 拟紧拟分离且底层商空间 $|Y| = |X|/|R|$ 拥有由拟紧开子钻石构成的拓扑基，则称 $Y$ 为**空间钻石**（spatial diamond）。
> 2. 对 ${\mathbb{Z}}_p$ 上任意解析随伴空间 $Z$，定义其伴随 v-层 $Z^\Diamond : \mathbf{Perf}^{\mathrm{op}} \to {\mathbf{Set}}$ 为
>
> $$
> Z^\Diamond(X) \coloneqq \bigl\{\bigl((X^\sharp, \iota),\, f : X^\sharp \to Z\bigr)\bigr\} \big/ \cong,
> $$
>
>   其中 $(X^\sharp, \iota)$ 是 $X$ 的一个逆倾斜（即类完美空间 $X^\sharp$ 配同构 $\iota : (X^\sharp)^\flat \xrightarrow{\sim} X$），$f$ 为随伴空间态射。

> [!IMPORTANT] 定理 16.17（钻石基本定理、Fargues–Fontaine 曲线与 Shimura 簇）
> 1. **（钻石层与六函子形式体系）**任意钻石自动为 v-拓扑层；对 ${\mathbb{Z}}_p$ 上解析随伴空间 $Z$，$Z^\Diamond$ 为局部空间钻石，且保持底层空间与平展位点：$|Z^\Diamond| = |Z|$，$Z^\Diamond_{\text{ét}} \simeq Z_{\text{ét}}$。进一步，对任意小 v-叠 $Y$ 与 $p$ 互素的挠系数环 $\Lambda$，其左完备导出平展范畴 $D_{\text{ét}}(Y, \Lambda) \subset D(Y_v, \Lambda)$ 具备完整的六函子形式体系（$\otimes^{\mathbf{L}}_\Lambda, R\mathcal{H}om_\Lambda, f^*, Rf_*, Rf_!, Rf^!$），其中使用 $Rf_!,Rf^!$ 时要求 $f$ 满足相应条件，例如可由局部空间钻石表示、可紧化且相对极限维数有限。对 $\ell$-上同调光滑态射成立 Poincaré 对偶与基换定理。
> 2. **（Fargues–Fontaine 曲线）**设 $F$ 为特征 $p$ 代数闭类完美域（如 $F = {\mathbb{C}}_p^\flat$），令 $Y_{\mathrm{FF}} \coloneqq \mathrm{Spa}(W({\mathcal{O}}_F)) \setminus V(p[\varpi])$，商去自由真不连续的 Frobenius 作用 $\varphi$ 得到一维解析随伴空间（亦可代数化为一维正则 Noether 概形）
>
> $$
> X_{\mathrm{FF}} \;\coloneqq\; Y_{\mathrm{FF}} / \varphi^{\mathbb{Z}},
>     \qquad X_{\mathrm{FF}}^\Diamond \;\cong\; \bigl(\mathrm{Spd}\,{\mathbb{Q}}_p \times \mathrm{Spa}(F, {\mathcal{O}}_F)\bigr) / \varphi^{\mathbb{Z}}.
> $$
>
>   $X_{\mathrm{FF}}$ 的闭点在 $\varphi^{\mathbb{Z}}$ 意义下与 $F$ 的特征 $0$ 逆倾斜 $F^\sharp$ 一一对应；$X_{\mathrm{FF}}$ 上每个向量丛可分解为斜率 $\lambda=d/r\in{\mathbb{Q}}$ 的稳定丛 ${\mathcal{O}}(\lambda)$ 的直和，斜率与重数唯一确定（Fargues–Fontaine 分类）。对有限扩张 $K/{\mathbb{Q}}_p$ 上的滤过 $\varphi$-模，由其等晶体构造向量丛，再用滤过在对应点给出的 $\mathbf{B}_{\mathrm{dR}}^+$-格作修饰；弱可容许等价于修饰后的向量丛半稳定且斜率为 $0$。
> 3. **（无限层 Shimura 簇与 Hodge–Tate 周期映射）**设 $(G, X)$ 为 Hodge 型 Shimura 数据（典型如 $G = \mathrm{GSp}_{2g}$ 的 Siegel 模簇），固定素于 $p$ 的充分小开紧子群 $K^p \subset G({\mathbb{A}}_f^p)$。在 ${\mathbb{C}}_p$ 上，沿 $p$-处层群 $K_p \to \{1\}$ 取逆极限得到类完美空间 $\mathcal{S}_{K^p} \sim \varprojlim_{K_p} \mathcal{S}_{K^p K_p}$，并存在典范的 $G({\mathbb{Q}}_p)$-等变 **Hodge–Tate 周期映射**（Hodge–Tate period map）
>
> $$
> \pi_{\mathrm{HT}} : \mathcal{S}_{K^p} \longrightarrow \mathcal{F}\ell_{G,\mu}, \tag{16.15}
> $$
>
>   将点 $x$ 映至万有 Abel 簇在 $x$ 处由 Hodge–Tate 分解导出的旗流形滤过位置。该映射的纤维在经典点处对应 Igusa 簇，将 $p$-进自守形式与旗流形 $\mathcal{F}\ell_{G,\mu}$ 上的相干层上同调贯通。
> 4. **（局部 Langlands 对应的几何化鸟瞰）**对约化群 $G/{\mathbb{Q}}_p$，记 $\mathrm{Bun}_G$ 为将 $S \in \mathbf{Perf}$ 映至相对 Fargues–Fontaine 曲线 $X_{\mathrm{FF}, S}$ 上 $G$-主丛群胚的小 v-叠（其点集为 Kottwitz 集合 $B(G)$，平凡丛所对应的开子叠 $[*/G({\mathbb{Q}}_p)]$ 承载光滑 $G({\mathbb{Q}}_p)$-表示）。借助钻石六函子体系，在导出平展层范畴 $D_{\mathrm{lis}}(\mathrm{Bun}_G, \overline{{\mathbb{Q}}}_\ell)$（$\ell \neq p$）上由几何 Satake 等价与 Hecke 对应构造游走算子（excursion operators），为每个不可约光滑 $G({\mathbb{Q}}_p)$-表示 $\pi$ 典范赋予半单 $L$-参数 $\varphi_\pi : W_{{\mathbb{Q}}_p} \to {}^L G(\overline{{\mathbb{Q}}}_\ell)$，将第 3 章的经典局部 Langlands 对应纳入 $p$-进几何 Langlands 纲领。

**证明要点.** 对于 (1)，在仿射开集 $Z=\mathrm{Spa}(A,A^+)$ 上，按 Scholze 的钻石化构造（*Étale Cohomology of Diamonds*，引理 15.3 与命题 15.4），取相容的有限平展挠子塔，使其直极限不再有非平凡的有限平展覆盖。该直极限的一致完备化为类完美环，相应空间的倾斜给出 $Z^\Diamond$ 的 pro-étale 覆盖；再沿塔作平展下降得到 $Z^\Diamond_{\text{ét}}\simeq Z_{\text{ét}}$。对于 (3)，无限层 Siegel 模簇的类完美性由标准反典范塔上的 Hasse 不变量截断结合局部模的 Frobenius 满射性证明；Hodge–Tate 周期映射 $\pi_{\mathrm{HT}}$ 则由万有 $p$-可除群的 Hodge–Tate 精确列 $0 \to \mathrm{Lie}(A)(1) \to T_p(A)\otimes_{{\mathbb{Z}}_p} {\mathcal{O}}_{\mathcal{S}_{K^p}} \to \mathrm{Lie}(A^\vee)^\vee \to 0$ 直接定义。 $\blacksquare$

钻石化与无限层 Shimura 簇的核心几何关系可归纳为如下交换图：

![矢量示意图](./figures/tikz-e21b086954.svg)

## 16.4 数值实验、常见误区与跨卷贯通

> [!WARNING] $p$-进测度、周期环与类完美几何中的三类常见误区
> 1. **混淆实值 Haar 测度与 $p$-进测度**：${\mathbb{Z}}_p$ 上的实值 Haar 测度满足 $\mu_{\mathrm{Haar}}(a + p^n{\mathbb{Z}}_p) = p^{-n}$，在 $p$-进范数下 $|p^{-n}|_p = p^n \to \infty$ 无界，故它*不是* $p$-进测度（也无法直接积分连续函数）。这正是构造 Kubota–Leopoldt $p$-进 $L$-函数必须引入平滑因子 $c$（Mazur 测度）的原因。
> 2. **误将 ${\mathbb{Q}}_p$ 当作类完美域，或将逆倾斜投影 $x \mapsto x^\sharp$ 当作环同态**：任何离散赋值域（如 ${\mathbb{Q}}_p$ 或有限扩张 $K/{\mathbb{Q}}_p$）均非类完美域，须经深度分歧无限塔（如 ${\mathbb{Q}}_p(\zeta_{p^\infty})^\wedge$）方能成为类完美域；且投影 $(\cdot)^\sharp : R^\flat \to R$ 保持乘法，在混合特征下不保持加法（模 $\varpi$ 后保持加法），在特征 $p$ 下则为同构。
> 3. **混淆四级周期环的附加结构**：$\mathbf{B}_{\mathrm{dR}}$ 上虽有滤过与 $G_K$-作用，却*不存在*与 $G_K$ 交换的连续 Frobenius 自同态（Frobenius 仅存在于子环 $\mathbf{B}_{\mathrm{cris}} \subset \mathbf{B}_{\mathrm{st}}$ 上）；同时 $\mathbf{B}_{\mathrm{HT}}$ 丢失非分裂扩张信息，故 Hodge–Tate 表示严格宽于 de Rham 表示。

### Python (`sympy` / 精确整数)：Kummer 同余、Mazur 测度、截断倾斜与 Manin 模符号

```python
from fractions import Fraction
import sympy as sp

def vp(q, p):
    if q == 0:
        return 999
    n, d, v = abs(q.numerator), q.denominator, 0
    while n % p == 0:
        v, n = v + 1, n // p
    while d % p == 0:
        v, d = v - 1, d // p
    return v

def to_frac(q):
    return Fraction(int(q.p), int(q.q))

# (a) Kummer congruences (p = 5, 7, 11) and Mazur measure approximations
chi8 = {1: 1, 3: -1, 5: -1, 7: 1}
xs = sp.Symbol("x")

def B_chi8(k):
    Bk = sp.bernoulli(k, xs)
    return to_frac(sp.Rational(8 ** (k - 1)) * sum(v * Bk.subs(xs, sp.Rational(a, 8)) for a, v in chi8.items()))

for p in (5, 7, 11):
    k1, k2 = 2, 2 + (p - 1)
    z1 = -(1 - p ** (k1 - 1)) * to_frac(sp.bernoulli(k1)) / k1
    z2 = -(1 - p ** (k2 - 1)) * to_frac(sp.bernoulli(k2)) / k2
    assert vp(z1 - z2, p) >= 1
    cp = chi8[p % 8]
    L1 = -(1 - cp * p ** (k1 - 1)) * B_chi8(k1) / k1
    L2 = -(1 - cp * p ** (k2 - 1)) * B_chi8(k2) / k2
    assert vp(L1 - L2, p) >= 1
    # Mazur measure partial sum at level p**3 for k = 6 (p=5) or k = 4 (p=7,11)
    kt = 6 if p == 5 else 4
    pn, c = p ** 3, 2
    inv_c = pow(c, -1, pn)
    rsum = sum(
        Fraction(a ** (kt - 1)) * (Fraction((c * ((inv_c * a) % pn) - a) // pn) - Fraction(1, 2))
        for a in range(1, pn) if a % p != 0
    )
    zt = -(1 - p ** (kt - 1)) * to_frac(sp.bernoulli(kt)) / kt
    err_v = vp(rsum / (1 - c ** kt) - zt, p)
    assert err_v >= 3
    print(f"p={p:2d}: Kummer OK, chi8 Kummer OK, Mazur(k={kt}) v_p(err)={err_v}")

# Mazur sum vs Leopoldt class number formula for L5(1, omega2) mod 5**5
mod, chi5 = 5 ** 5, {1: 1, 2: -1, 3: -1, 4: 1}
inv2 = pow(2, -1, mod)
maz = sum(
    chi5[a % 5] * pow(a, -1, mod) * (((2 * ((inv2 * a) % mod) - a) // mod - inv2) % mod)
    for a in range(1, mod) if a % 5 != 0
)
L5_maz = (maz * inv2) % mod
def q5mul(u, v):
    return (u[0] * v[0] + 5 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])
rz, rzn, rlog = (Fraction(-125, 2), Fraction(-55, 2)), (Fraction(1), Fraction(0)), (Fraction(0), Fraction(0))
for m in range(1, 16):
    rzn = q5mul(rzn, rz)
    s = 1 if m % 2 == 1 else -1
    rlog = (rlog[0] + s * rzn[0] / m, rlog[1] + s * rzn[1] / m)
L5_ex = rlog[1] / 5
L5_leo = (L5_ex.numerator * pow(L5_ex.denominator, -1, mod)) % mod
assert L5_maz == L5_leo
print(f"L5(1, omega2) mod 5**5: Mazur={L5_maz}, Leopoldt={L5_leo}")

# (b) Truncated tilt addition in Z3[pi]/(pi**27 - 3) mod 3**5 (p = 3)
PT, DEG, MT = 3, 27, 3 ** 5
def padd(a, b): return [(x + y) % MT for x, y in zip(a, b)]
def pmul(a, b):
    res = [0] * DEG
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    k = i + j
                    if k < DEG: res[k] = (res[k] + ai * bj) % MT
                    else: res[k - DEG] = (res[k - DEG] + PT * ai * bj) % MT
    return res
def ppow(a, e):
    res, base = [1] + [0] * (DEG - 1), a[:]
    while e:
        if e & 1: res = pmul(res, base)
        base, e = pmul(base, base), e >> 1
    return res
def pvp(a):
    vals = []
    for i, c in enumerate(a):
        if c % MT:
            v, t = 0, c
            while t % PT == 0: v, t = v + 1, t // PT
            vals.append(v + Fraction(i, DEG))
    return min(vals) if vals else float("inf")

one = [1] + [0] * (DEG - 1)
yseq = [[3] + [0] * 26, [0] * 9 + [1] + [0] * 17, [0] * 3 + [1] + [0] * 23, [0, 1] + [0] * 25]
assert all(ppow(yseq[i + 1], 3) == yseq[i] for i in range(3))
zap = [ppow(padd(one, yseq[m]), 3 ** m) for m in range(4)]
for m in range(3):
    vd = pvp([(zap[m + 1][i] - zap[m][i]) % MT for i in range(DEG)])
    assert vd >= m + 1
    print(f"Tilt Cauchy step m={m}->{m+1}: v3(diff)={vd}")
assert all((3 ** (3 ** m)) % (3 ** (m + 1)) == 0 for m in range(1, 4))
assert all((zap[1][i] - padd(one, yseq[0])[i]) % 3 == 0 for i in range(DEG))

# (c) Manin modular symbols on SL2(Z) for weights k = 2, 4, 12
Xs, Ys = sp.symbols("X Y")
def act_mat(k, mat):
    d, (a, b, c, dd) = k - 2, mat
    cols = []
    for j in range(d + 1):
        poly = sp.Poly(sp.expand((a * Xs + b * Ys) ** (d - j) * (c * Xs + dd * Ys) ** j), Xs, Ys)
        cols.append([poly.coeff_monomial(Xs ** (d - i) * Ys ** i) for i in range(d + 1)])
    return sp.Matrix(cols).T

for k, exp_d in ((2, 0), (4, 1), (12, 3)):
    Im = sp.eye(k - 1)
    MS, MU, MU2 = act_mat(k, (0, -1, 1, 0)), act_mat(k, (0, -1, 1, -1)), act_mat(k, (-1, 1, -1, 0))
    assert MS * MS == Im and MU * MU2 == Im
    dim_M = (k - 1) - sp.Matrix.hstack(Im + MS, Im + MU + MU2).rank()
    assert dim_M == exp_d
    print(f"SL2(Z) weight k={k:2d}: dim V={k-1:2d}, dim M_k={dim_M}")
```

> [!NOTE] 多维视角与跨卷贯通：从 Iwasawa 测度到 $p$-进几何 Langlands
> 1. **与卷六前十五章的汇合**：第 1 章的局部域分歧理论在第 16.2–16.3 节演化为深度分歧塔与类完美域；第 3 章的模形式、椭圆曲线与 Langlands 对应经本章模符号 $p$-进 $L$-函数、Shimura 簇 Hodge–Tate 周期映射与 $\mathrm{Bun}_G$ 几何化获得 $p$-进刚性结构；第 10 章的局部类域论与第 15 章的 Iwasawa 主猜想直接在本章 Amice 同构与 Mazur 测度中落地为可计算对象。
> 2. **跨卷回响与后文铺垫**：本章的 $p$-进比较定理呼应卷四第 12 章平展上同调与卷五第 18 章经典复 Hodge 理论；棱镜上同调直接对接卷四第 21 章的 $\mathrm{THH}/\mathrm{TC}$ 谱代数几何迹方法；钻石与严格完全不连通空间的技术底座亦同源地通向卷四第 22 章的凝缩数学，并为本卷第 19–20 章算术张量几何中的 $p$-进局部估值与 Hodge 滤过提供工具储备。

## 本章习题

1. **16.1** **[基础]**  直接计算验证当 $p = 5$ 时成立 $\frac{B_2}{2} \equiv \frac{B_6}{6} \pmod 5$ 与 $(1-5)\zeta(-1) \equiv (1-5^5)\zeta(-5) \pmod 5$；在一般奇素数 $p$ 下写明 $(1 - p^{k-1})\zeta(1-k)$ 满足 Kummer 同余的精确条件，并说明为何必须排除 $(p-1) \mid k$ 的情形。
2. **16.2** **[基础]**  设 $x = (x^{(n)})_{n\ge 0},\ y = (y^{(n)})_{n\ge 0} \in \varprojlim_{z\mapsto z^p}{\mathcal{O}}_{{\mathbb{C}}_p}$。证明极限 $(x+y)^{(n)} \coloneqq \lim_{m\to\infty}(x^{(n+m)} + y^{(n+m)})^{p^m}$ 在 ${\mathcal{O}}_{{\mathbb{C}}_p}$ 中存在且满足 $((x+y)^{(n+1)})^p = (x+y)^{(n)}$，进而证明它与逐分量乘法构成特征 $p$ 交换环，且典范同构于 ${\mathcal{O}}_{{\mathbb{C}}_p}^\flat = \varprojlim_{z\mapsto z^p}{\mathcal{O}}_{{\mathbb{C}}_p}/p$。
3. **16.3** **[进阶]**  对任意 $p$-进多项式 $f(x) = \sum_{j=0}^d c_j x^j \in L[x]$，验证其 Mahler 展开 $f(x) = \sum_{n=0}^\infty (\Delta^n f)(0)\binom{x}{n}$ 在 $n > d$ 时恒为零（有限终止性），并证明一般连续函数 $f \in C({\mathbb{Z}}_p, L)$ 满足超度量等距关系 $\|f\|_\infty = \sup_{n \ge 0} |(\Delta^n f)(0)|_p$。
4. **16.4** **[进阶]**  证明 $p$-进分圆特征标 $\chi_{\mathrm{cyc}} : G_{{\mathbb{Q}}_p} \to {\mathbb{Z}}_p^\times$ 对应的一维表示 ${\mathbb{Q}}_p(1)$ 是晶态表示；显式验证 Fontaine 元素 $t = \log[\varepsilon] \in \mathbf{B}_{\mathrm{cris}}$ 满足 $g(t) = \chi_{\mathrm{cyc}}(g)\,t$ 与 $\varphi(t) = pt$，并完整计算滤过 $\varphi$-模 $D_{\mathrm{cris}}({\mathbb{Q}}_p(1))$ 及其 Hodge–Tate 权。
5. **16.5** **[挑战]**  证明分圆完备域 $K \coloneqq {\mathbb{Q}}_p(\zeta_{p^\infty})^\wedge$ 是类完美域，并利用相容单位根序列 $\varepsilon = (1, \zeta_p, \zeta_{p^2}, \dots) \in {\mathcal{O}}_K^\flat$ 构造显式拓扑域同构 $K^\flat \cong {\mathbb{F}}_p((t^{1/p^\infty}))^\wedge$（其中 $t \coloneqq \varepsilon - 1$）。
6. **16.6** **[编程]**  编写自包含 Python 程序，在 $p = 5$ 下实现 $p$-进对数 $\log_5(1+5x)$（支持 ${\mathbb{Q}}_5$ 与二次扩域 ${\mathbb{Q}}_5(\sqrt{5})$）并构造 Kubota–Leopoldt 插值表：计算 $L_5(1-k, \omega^2)$ 在 $k \in \{4, 20, 100\}$ 及 $k \in \{2, 6, 22, 102\}$ 处的 $5$-进展开，验证同余逼近并用 Leopoldt 公式 $\frac{2\log_5(\frac{1+\sqrt{5}}{2})}{\sqrt{5}}$ 与 Mazur 测度部分和三重交叉核验 $L_5(1, \omega^2)$。
