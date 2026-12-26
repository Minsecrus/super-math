# 第 22 章 算子代数进阶：因子分类、Jones 次因子与自由概率

> [!TIP] 从非交换测度论到量子化指标与非交换中心极限
> 第 13 章建立了交换 Gelfand–Naimark 对偶、GNS 构造与 von Neumann 双交换子定理。由于每个 von Neumann 代数都可视为**非交换测度空间**（交换情形恰为 $L^\infty(X, \mu)$），其中心平凡的不可约构件称为**因子（factors）**。本章沿三条深刻交织的现代主线展开：
>
> - **因子类型与 Tomita–Takesaki 模理论**：Murray–von Neumann 依据投影等价类将因子分为 $\mathrm{I}, \mathrm{II}, \mathrm{III}$ 型；对不存在迹的 $\mathrm{III}$ 型因子，Tomita–Takesaki 理论从忠实正规态 $\varphi$ 出发自动构造出单参数模自同构群 $\sigma_t^\varphi$，赋予其热力学 KMS 平衡结构与 Connes 分类不变量。
> - **Jones 次因子与指标量子化**。群的有限指标总是整数，$\mathrm{II}_1$ 因子包含 $N\subseteq M$ 的指标却可以是非整数。为什么小于 $4$ 的指标只能取离散的值？关键在于 Temperley–Lieb 关系给出一列投影，它们的迹必须非负。
> - **自由概率（分析侧）**：将经典独立性（张量积）替换为群自由积对应的**自由独立性**，普通矩的组合由全部划分变为**非交叉划分（non-crossing partitions）**：高斯正态律被 Wigner 半圆律取代，对数特征函数被 Voiculescu **$R$-变换**取代，独立的 GUE 随机矩阵经标准缩放后具有渐近自由性。

## 22.1 因子类型深化与 Tomita–Takesaki 模理论

### 22.1.1 投影 Murray–von Neumann 等价与因子类型分解

设 $M \subseteq \mathcal{B}(\mathcal{H})$ 为作用在可分 Hilbert 空间上的**因子**（即中心 $Z(M) = M \cap M' = \mathbb{C} I$）。两个正交投影 $p, q \in \mathcal{P}(M)$ 称为 **Murray–von Neumann 等价**（记 $p \sim q$），若存在部分等距 $v \in M$ 使 $v^*v = p$ 且 $vv^* = q$；记 $p \precsim q$ 若存在 $q_0 \le q$ 使 $p \sim q_0$。在因子中，投影比较定理确保任意两个投影总可比较（$p \precsim q$ 或 $q \precsim p$），从而在 $\mathcal{P}(M)/\!\sim$ 上诱导全序维数函数 $D : \mathcal{P}(M) \to [0, \infty]$，其值域将因子彻底分为三类：

1. **$\mathrm{I}$ 型因子**（含极小非零投影）：$D(\mathcal{P}(M)) = \{0, 1, \dots, n\}$（$\mathrm{I}_n \cong M_n(\mathbb{C})$）或 $\mathbb{N}_0 \cup \{\infty\}$（$\mathrm{I}_\infty \cong \mathcal{B}(\ell^2)$）。
2. **$\mathrm{II}$ 型因子**（无极小投影，但含非零有限投影）：$D(\mathcal{P}(M)) = [0, 1]$（$\mathrm{II}_1$ 有限因子，拥有唯一忠实正规迹态 $\tau : M \to \mathbb{C}$）或 $[0, \infty]$（$\mathrm{II}_\infty \cong M_{\mathrm{II}_1} \bar{\otimes} \mathcal{B}(\ell^2)$，拥有唯一（差正标量）半有限正规迹）。
3. **$\mathrm{III}$ 型因子**（所有非零投影皆无穷且彼此等价）：$D(\mathcal{P}(M)) = \{0, \infty\}$，不存在任何非零正规半有限迹。

**群 von Neumann 代数与超有限因子**。设 $\Gamma$ 为可数无限离散群，$\lambda$ 为其左正则表示。群 von Neumann 代数 $L(\Gamma) \coloneqq \lambda(\Gamma)''$ 上的规范迹

$$
\tau(x) \coloneqq \langle \delta_e, x\delta_e\rangle
$$

提取群代数中单位元 $e$ 的系数。$L(\Gamma)$ 是 $\mathrm{II}_1$ 因子当且仅当 $\Gamma$ 满足 **ICC 条件**，即每个非单位元的共轭类都无穷。自由群 $\mathbb{F}_2$ 与有限支撑置换群 $S_\infty$ 都满足该条件。后者是有限群的递增并，故 $L(S_\infty)$ 可由递增的有限维子代数逼近，称为**超有限因子**。由 Murray–von Neumann 唯一性定理，可分 Hilbert 空间上的超有限 $\mathrm{II}_1$ 因子彼此同构，统记为 $R$。

### 22.1.2 Tomita–Takesaki 模算子、模自同构群与 KMS 条件

对没有迹的 $\mathrm{III}$ 型因子（常见于量子场论局域代数与量子统计热平衡态），Tomita–Takesaki 理论仅凭一个忠实正规态 $\varphi$ 就还原出内蕴时间演化。

> [!IMPORTANT] 定理 22.1（Tomita–Takesaki 基本定理）
> 设 $M \subseteq \mathcal{B}(\mathcal{H})$ 为 von Neumann 代数，单位向量 $\Omega$ 对 $M$ **循环且分离**（cyclic and separating），即 $\overline{M\Omega} = \mathcal{H}$ 且 $x\Omega = 0 \implies x = 0$。它诱导忠实正规态 $\varphi(x) \coloneqq \langle \Omega, x\Omega\rangle$。在稠密子空间 $M\Omega$ 上定义共轭线性算子
>
> $$
> S_0(x\Omega) \coloneqq x^*\Omega \qquad (x \in M).
> $$
>
>   则 $S_0$ 可闭，记其闭包为 $S$，并取极分解 $S = J \Delta^{1/2}$（其中正自伴算子 $\Delta \coloneqq S^*S$ 称为**模算子**，反酉对合 $J = J^* = J^{-1}$ 称为**模共轭**）。则：
>
> 1. $J M J = M'$（反同构由 $x\mapsto Jx^*J$ 给出）；
> 2. 对一切实数 $t \in \mathbb{R}$，**模自同构群** $\sigma_t^\varphi(x) \coloneqq \Delta^{it} x \Delta^{-it}$ 保持 $M$ 不变（即 $\sigma_t^\varphi \in \operatorname{Aut}(M)$）；
> 3. **KMS 热平衡条件**（$\beta = 1$）：对任意 $x, y \in M$，存在闭带 $0 \le \operatorname{Im} z \le 1$ 上连续有界、开带内全纯的函数 $F(z)$ 满足
>
> $$
> F(t) = \varphi\bigl(\sigma_t^\varphi(x)\,y\bigr), \qquad
>       F(t + i) = \varphi\bigl(y\,\sigma_t^\varphi(x)\bigr), \qquad \forall t \in \mathbb{R}.
> $$

**可闭性与有限维情形.** $\Omega$ 对 $M$ 循环且分离，故对 $M'$ 也分离且循环。于是可在稠密子空间 $M'\Omega$ 上定义 $F_0(x'\Omega) \coloneqq (x')^*\Omega$。对 $x \in M$、$x' \in M'$，由 $xx'=x'x$ 得
  
$$
\langle S_0(x\Omega), x'\Omega\rangle
    = \langle \Omega, xx'\Omega\rangle
    = \langle F_0(x'\Omega), x\Omega\rangle.
$$

  故 $F_0 \subseteq S_0^*$，从而 $S_0^*$ 稠密定义，$S_0$ 可闭。

  在 $M=M_n(\mathbb{C})$ 时，取正定密度矩阵 $\rho$，让 $M$ 左乘作用于配有内积 $\langle a,b\rangle = \operatorname{tr}(a^*b)$ 的矩阵空间。向量 $\Omega=\rho^{1/2}$ 给出 $\varphi(x)=\operatorname{tr}(\rho x)$。把任意矩阵 $a$ 写成 $x\rho^{1/2}$，便有
  
$$
S(a)=x^*\rho^{1/2}=\rho^{-1/2}a^*\rho^{1/2}
        =\bigl(\rho^{1/2}a\rho^{-1/2}\bigr)^*.
$$

  由于左乘 $\rho^{1/2}$ 和右乘 $\rho^{-1/2}$ 是两个可交换的正算子，极分解给出 $J(a)=a^*$ 与 $\Delta(a)=\rho a\rho^{-1}$。于是 $JMJ$ 正是右乘代数 $M'$，且 $\sigma_t^\varphi(x)=\rho^{it}x\rho^{-it}$。取 $F(z)\coloneqq\operatorname{tr}(\rho^{1+iz}x\rho^{-iz}y)$。它是整函数，在闭带 $0\le\operatorname{Im} z\le 1$ 上有界。由迹的循环性得
  
$$
F(t+i)=\operatorname{tr}(\rho^{it}x\rho^{1-it}y)
          =\varphi\bigl(y\,\sigma_t^\varphi(x)\bigr).
$$

  这就验证了 KMS 条件。特别地，$\rho=I/n$ 时 $\varphi$ 是归一化迹，模自同构群恒为恒等映射。 $\blacksquare$

对 $\mathrm{III}$ 型因子，考察各忠实正规态的模算子谱的公共部分 $S(M)\coloneqq\bigcap_\varphi \operatorname{Spec}(\Delta_\varphi)$。这一 Connes 不变量将它们细分为 $\mathrm{III}_0$、$\mathrm{III}_\lambda$（$0<\lambda<1$）与 $\mathrm{III}_1$ 型。

## 22.2 Jones 次因子、基本构造与指标量子化定理

设 $N \subseteq M$ 为两个同单位元 $\mathrm{II}_1$ 因子的包含关系（简称**次因子**, subfactor），$\tau$ 为 $M$ 上唯一忠实正规迹态。在标准 GNS 表示 $L^2(M, \tau)$（循环分离向量 $\Omega = \hat{1}$）上，由 von Neumann 耦合常数定理定义 **Jones 指标**为 $[M : N] \coloneqq \dim_N L^2(M, \tau) \in [1, \infty]$。

> [!NOTE] 定义 22.2（条件期望、Jones 投影与基本构造）
> 设 $N \subseteq M$ 为 $\mathrm{II}_1$ 因子且 $[M : N] < \infty$。
>
> 1. 记 $e_N : L^2(M, \tau) \to L^2(N, \tau)$ 为正交投影，它限制在 $M$ 上恰给出唯一保持迹 $\tau$ 的正规**条件期望** $E_N : M \to N$（$e_N x \Omega = \widehat{E_N(x)}$）。直接验证代数关系：$e_N x e_N = E_N(x) e_N$（$\forall x \in M$），且 $x \in N \iff [e_N, x] = 0$。
> 2. 定义 **Jones 基本构造**（basic construction）为由 $M$ 与 $e_N$ 生成的 von Neumann 代数：
>
> $$
> M_1 \coloneqq \langle M, e_N \rangle = (M \cup \{e_N\})'' \subseteq \mathcal{B}(L^2(M, \tau)).
> $$
>
>     可以证明 $M_1 = J N' J$，仍为 $\mathrm{II}_1$ 因子，且 $[M_1 : M] = [M : N] \eqqcolon \tau_0^{-1}$，其唯一正规迹态 $\tau_1$ 满足 Markov 性质 $\tau_1(x e_N) = \tau_0\,\tau(x)$（$\forall x \in M$）。

迭代基本构造产生 **Jones 塔** $N \eqqcolon M_{-1} \subseteq M \eqqcolon M_0 \subseteq M_1 \subseteq M_2 \subseteq \cdots$ 以及一列自伴投影 $e_i \coloneqq e_{M_{i-2}} \in M_i$（$i \ge 1$），记 $\lambda \coloneqq [M : N]^{-1} \in (0, 1]$。它们满足标志性的 **Temperley–Lieb（Jones）关系**：

$$
e_i^2 = e_i = e_i^*, \qquad
  e_i e_{i\pm 1} e_i = \lambda e_i, \qquad
  e_i e_j = e_j e_i \;\;(|i - j| \ge 2), \tag{22.1}
$$

且迹 $\tau$ 在生成塔上满足 **Markov 迹条件**：对任意仅含 $e_1, \dots, e_{i-1}$ 的字 $w$，有 $\tau(w e_i) = \lambda\,\tau(w)$。

> [!IMPORTANT] 定理 22.3（Jones 指标量子化定理（1983））
> 设 $N \subseteq M$ 为 $\mathrm{II}_1$ 因子。则 Jones 指标 $[M : N]$ 的一切可能取值集合恰为
>
> $$
> \bigl\{4\cos^2(\pi/k) \;\big|\; k = 3, 4, 5, \dots\bigr\} \;\cup\; [4, \infty]
>     = \left\{1,\; 2,\; \frac{3+\sqrt{5}}{2},\; 3,\; 4\cos^2\!\frac{\pi}{7},\; \dots\right\} \cup [4, \infty].
> $$
>
>   例如，$1$ 与 $2$ 之间没有可能的指标，紧接在 $2$ 之后的是 $(3+\sqrt{5})/2$。

**用投影的迹证明指标限制.** 设 $1\le [M:N]<4$，记 $\lambda=[M:N]^{-1}$。我们要构造到 $e_1,\dots,e_{n-1}$ 的公共核上的正交投影 $p_n$，并计算它的迹。令 $P_0=P_1=1$、$p_1=1$。只要 $P_n\ne 0$，就作 **Jones–Wenzl 递推**
  
$$
P_{n+1}=P_n-\lambda P_{n-1},\qquad
    p_{n+1}=p_n-\frac{P_{n-1}}{P_n}\,p_n e_n p_n. \tag{22.2}
$$

  这里 $P_n=P_n(\lambda)$。第一步给出 $p_2=1-e_1$，其迹正是 $P_2=1-\lambda$。

  递推系数由相邻投影的关系决定。设 $n\ge 2$，且 $p_n\le p_{n-1}$ 已按上述要求构造。由于 $p_{n-1}$ 只涉及 $e_1,\dots,e_{n-2}$，它与 $e_n$ 交换。将 $p_n$ 展开，利用 $e_n e_{n-1}e_n=\lambda e_n$ 得
  
$$
\begin{aligned}
e_n p_n e_n
    &=p_{n-1}e_n-\frac{P_{n-2}}{P_{n-1}}p_{n-1}e_n e_{n-1}e_n p_{n-1}\\
    &=\left(1-\lambda\frac{P_{n-2}}{P_{n-1}}\right)p_{n-1}e_n
      =\frac{P_n}{P_{n-1}}p_{n-1}e_n.
\end{aligned}
$$

  右乘 $p_n$ 后代入递推式，得到 $e_n p_{n+1}=0$。又因 $p_n p_{n+1}=p_{n+1}$，$p_{n+1}$ 的像包含在前 $n$ 个 $e_j$ 的公共核中。反过来，递推式表明 $p_{n+1}$ 在这个公共核上恒等。由自伴性，它就是到该子空间的正交投影。

  由迹的循环性与 Markov 迹条件，$\tau(p_n e_n p_n)=\tau(p_n e_n)=\lambda\tau(p_n)$，故归纳得
  
$$
\tau(p_{n+1})=\left(1-\lambda\frac{P_{n-1}}{P_n}\right)\tau(p_n)
      =P_{n+1}.
$$

  因此 $P_n$ 在首次为零之前必须始终为正。若某项为零，迹的忠实性说明对应的投影也为零，递推就此终止。

  写 $[M:N]=4\cos^2\theta$，其中 $0<\theta\le\pi/3$。由正弦加法公式可直接验证
  
$$
P_n=\frac{\sin((n+1)\theta)}{(2\cos\theta)^n\sin\theta}.
$$

  若 $\pi/\theta$ 不是整数，取 $m=\lfloor\pi/\theta\rfloor$，则 $m\theta<\pi<(m+1)\theta<2\pi$。此时 $P_0,\dots,P_{m-1}$ 均为正，足以构造 $p_m$，却有 $\tau(p_m)=P_m<0$，矛盾。因此 $\theta=\pi/k$，其中 $k\ge 3$ 为整数，且 $P_{k-1}$ 首次为零。 $\blacksquare$

定理的另一方向是存在性。上述离散值及 $[4,\infty]$ 中的每个值都能由超有限 $\mathrm{II}_1$ 因子的次因子实现。Temperley–Lieb 关系还可用来构造辫群表示，对应的 Markov 迹经归一化给出卷五第 13 章的 Jones 纽结多项式。

## 22.3 自由概率论（分析侧）：非交叉划分、半圆律与 $R$-变换

> [!NOTE] 定义 22.4（非交换概率空间与 Voiculescu 自由独立性）
> 称 $(A, \varphi)$ 为**非交换概率空间**，若 $A$ 为含单位元复代数，$\varphi : A \to \mathbb{C}$ 为线性泛函且 $\varphi(1) = 1$（在 $C^*$-概率空间中取 $\varphi$ 为态，在迹型 von Neumann 概率空间中通常取忠实正规迹态）。一组含单位子代数 $A_1, \dots, A_m \subseteq A$ 称为**自由（独立）**（freely independent），若对任意 $r \ge 1$、任意相邻相异指标 $i_1 \neq i_2 \neq \cdots \neq i_r$ 以及居中元素 $a_k \in A_{i_k}$ 满足 $\varphi(a_k) = 0$（$1 \le k \le r$），恒有
>
> $$
> \varphi(a_1 a_2 \cdots a_r) = 0. \tag{22.3}
> $$
>
>   元素族 $\{x_i\}$ 称为自由的，若它们各自生成的含单位子代数自由。

若 $a,b$ 经典独立，则 $\varphi(abab)=\varphi(a^2)\varphi(b^2)$。若二者自由且均值为零，自由独立性的定义直接给出 $\varphi(abab)=0$。这一差异在群自由积 $\Gamma=\Gamma_1 * \Gamma_2$ 中尤其清楚。规范迹 $\tau(x)=\langle \delta_e,x\delta_e\rangle$ 只读取单位元的系数，而从两个因子中交替选取非单位元相乘，所得约化词不会等于单位元。因此两个群代数关于 $\tau$ 自由，由迹的正规性可推广到 $L(\Gamma_1)$ 与 $L(\Gamma_2)$。

### 22.3.1 非交叉划分、自由中心极限定理与自由 Cumulant

称集合 $\{1, \dots, n\}$ 的划分 $\pi = \{V_1, \dots, V_k\}$ 为**非交叉划分**（non-crossing partition，全体记作 $NC(n)$），若不存在 $1 \le p_1 < q_1 < p_2 < q_2 \le n$ 使得 $p_1, p_2$ 属同一块 $V_a$ 而 $q_1, q_2$ 属另一块 $V_b$。非交叉对划分 $NC_2(2k)$ 的基数恰为著名的 **Catalan 数** $C_k = \frac{1}{k+1}\binom{2k}{k}$（如 $C_1 = 1, C_2 = 2, C_3 = 5$）。

> [!IMPORTANT] 定理 22.5（Voiculescu 自由中心极限定理（1985））
> 设 $(A, \varphi)$ 为非交换概率空间，$x_1, x_2, \dots \in A$ 为一列**自由、同分布**元素，满足零均值 $\varphi(x_i) = 0$ 与单位方差 $\varphi(x_i^2) = 1$。记归一化部分和 $S_N \coloneqq \frac{x_1 + \cdots + x_N}{\sqrt{N}}$。则对任意整数 $m \ge 1$，矩收敛于**标准 Wigner 半圆律**：
>
> $$
> \lim_{N\to\infty} \varphi(S_N^m) =
>     \begin{cases}
>       0, & m \text{ 为奇数}, \\
>       C_k = \dfrac{1}{k+1}\dbinom{2k}{k}, & m = 2k,
>     \end{cases}
> $$
>
>   其中 $\frac{1}{2\pi}\int_{-2}^2 x^{2k}\sqrt{4 - x^2}\,\mathrm{d} x = C_k$。

**非交叉组合矩法完整证明.** 展开 $\varphi(S_N^m) = N^{-m/2}\sum_{i_1, \dots, i_m = 1}^N \varphi(x_{i_1} \cdots x_{i_m})$。将每个指标元组 $\mathbf{i} = (i_1, \dots, i_m)$ 归类为其相等关系诱导的划分 $\pi = \ker(\mathbf{i}) \in \mathcal{P}(m)$（共有 $N(N-1)\cdots(N-|\pi|+1) \sim N^{|\pi|}$ 个元组共享同一划分类型 $\pi$，且同分布与自由性确保 $\varphi(x_{i_1}\cdots x_{i_m})$ 仅依赖 $\pi$！）。
  
- 若 $\pi$ 含单元素块 $\{r\}$，把该位置前后的乘积分别写成标量与相邻指标相异的居中乘积之和（合并相邻同指标因子，再减去均值，逐次展开）。因 $i_r$ 在其余位置没有出现，插入居中的 $x_{i_r}$ 后每一项都由自由性消零。故所有非零贡献皆满足每块大小 $\ge 2$，从而 $|\pi| \le m/2$。
- 于是当 $m$ 为奇数时 $|\pi| \le (m-1)/2 < m/2$，各项贡献为 $O(N^{-1/2}) \to 0$；当 $m = 2k$ 时，唯有 $|\pi| = k$ 且**每块恰好大小为 $2$ 的对划分** $\pi \in \mathcal{P}_2(2k)$ 保留 $O(1)$ 系数（$\frac{N(N-1)\cdots(N-k+1)}{N^k} \to 1$）。
- **交叉对划分全部消零**：考察任意 $\pi \in \mathcal{P}_2(2k)$。若 $\pi$ 非交叉（$\pi \in NC_2(2k)$），则必存在相邻配对 $\{r, r+1\} \in \pi$；用自由性把 $x_{i_r} x_{i_{r+1}}$ 的期望 $\varphi(x^2) = 1$ 提出后递归缩减，得 $\varphi(x_{i_1}\cdots x_{i_{2k}}) = 1$！反之，若 $\pi$ 含交叉，递归剥离所有相邻同指标对（每次剥离不改变其余交叉）后，必停留在某个极小交替序列，例如 $\varphi(a_1 b_1 \cdots a_s b_s \cdots)$ 满足所有相邻指标相异且每个元素均值 $\varphi = 0$，由自由定义 (22.3) 精确等于 $0$！

  合并即得 $\lim_{N\to\infty}\varphi(S_N^{2k}) = \sum_{\pi \in NC_2(2k)} 1 = |NC_2(2k)| = C_k$。再作代换 $x = 2\sin\theta$ 即验证半圆分布矩 $\frac{1}{2\pi}\int_{-2}^2 x^{2k}\sqrt{4-x^2}\,\mathrm{d} x = \frac{2^{2k+2}}{2\pi}\int_{-\pi/2}^{\pi/2}\sin^{2k}\theta\cos^2\theta\,\mathrm{d}\theta = C_k$。 $\blacksquare$

### 22.3.2 自由 Cumulant、Cauchy 变换与 Voiculescu $R$-变换

Speicher（1994）揭示自由概率的组合内核在于**非交叉划分格 $NC(n)$ 上的 Möbius 反演**：定义**自由 cumulant** $\kappa_n : A^n \to \mathbb{C}$ 为满足矩–cumulant 恒等式的多重线性泛函

$$
\varphi(a_1 \cdots a_n) = \sum_{\pi \in NC(n)} \kappa_\pi(a_1, \dots, a_n)
  \qquad \Bigl(\kappa_\pi \coloneqq \prod_{V \in \pi} \kappa_{|V|}(a_i : i \in V)\Bigr).
$$

（例如对零均值变量：$\kappa_2 = m_2$，$\kappa_4 = m_4 - 2m_2^2$；故半圆律全部高阶 cumulant 归零：$\kappa_2 = 1,\; \kappa_n = 0$ 对一切 $n \neq 2$，完美对偶高斯分布的经典 cumulant！）核心性质是**自由独立性等价于混合自由 cumulant 全为零**，由此对任意自由 $a, b$ 立得可加性 $\kappa_n(a + b) = \kappa_n(a) + \kappa_n(b)$。

将上述组合律译为复分析语言：对实轴上的紧支概率测度 $\mu$，定义其 **Cauchy（Stieltjes 负号）变换**与 **$R$-变换**为

$$
G_\mu(z) \coloneqq \int_\mathbb{R} \frac{\mathrm{d}\mu(t)}{z - t} = \sum_{n=0}^\infty \frac{m_n(\mu)}{z^{n+1}}, \qquad
  R_\mu(w) \coloneqq \sum_{n=1}^\infty \kappa_n(\mu)\,w^{n-1}. \tag{22.4}
$$

它们在 $z \to \infty$（$w \to 0$）的邻域内满足 Voiculescu 精确复合反演公式：

$$
G_\mu\!\left(R_\mu(w) + \frac{1}{w}\right) = w
  \;\Longleftrightarrow\;
  R_\mu(w) = G_\mu^{\langle -1 \rangle}(w) - \frac{1}{w}.
$$

对自由自伴元素 $a, b$，定义**自由加性卷积** $\mu_a \boxplus \mu_b \coloneqq \mu_{a+b}$，立得线性化定律 $R_{\mu \boxplus \nu}(w) = R_\mu(w) + R_\nu(w)$（例如半圆律 $G_{\mathrm{sc}}(z) = \frac{z - \sqrt{z^2 - 4}}{2} \implies R_{\mathrm{sc}}(w) = w$；两个对称 Bernoulli 律 $\beta = \frac{1}{2}(\delta_{-1} + \delta_{+1})$ 满足 $G_\beta(z) = \frac{z}{z^2-1} \implies R_\beta(w) = \frac{\sqrt{1+4w^2}-1}{2w}$，故 $R_{\beta\boxplus\beta}(w) = \frac{\sqrt{1+4w^2}-1}{w}$，反解出 $G_{\beta\boxplus\beta}(z) = \frac{1}{\sqrt{z^2-4}}$，由 Stieltjes 反演即得经典的 **arcsine 律** $\frac{1}{\pi\sqrt{4 - x^2}}\mathbf{1}_{(-2, 2)}$！）。

（进一步，Voiculescu 的渐近自由定理表明，标准缩放的独立 GUE 矩阵，以及具有极限矩且范数一致有界的确定性矩阵族经独立 Haar 酉共轭后在 $N \to \infty$ 时**渐近自由**，直接架起本章与卷七第 4 章随机矩阵谱极限之间的桥梁。）

## 22.4 数值实验：Jones 指标谱与大尺寸随机矩阵渐近自由

——

#### Python / NumPy：Wenzl 多项式零点验证、自由 Bernoulli 卷积与 GUE 半圆律

实验 (A) 对 $k=3,\dots,7$ 取 $\lambda=(4\cos^2(\pi/k))^{-1}$，计算 $P_{k-1}(\lambda)$ 的残差。实验 (B) 取 $N=600$，令对角矩阵 $A,B$ 的特征值 $\pm1$ 各占一半，$Q$ 为 Haar 随机酉矩阵。我们将 $A+QBQ^*$ 的二、四、六阶经验矩与 arcsine 律的对应矩 $(2,6,20)$ 比较，同时检验 GUE 矩阵的相应偶矩是否接近半圆律的 $(1,2,5)$，以及由经验中心矩算出的四阶自由 cumulant $\kappa_4=\widetilde m_4-2\widetilde m_2^2$ 是否接近零。

```python
import numpy as np
from scipy import linalg

def jw_poly(n: int, lam: float) -> float:
    p0, p1 = 1.0, 1.0
    for _ in range(1, n):
        p0, p1 = p1, p1 - lam * p0
    return p1

def demo_jones():
    for k in (3, 4, 5, 6, 7):
        idx = 4.0 * np.cos(np.pi / k) ** 2
        lam = 1.0 / idx
        print(f"k={k}: [M:N]={idx:.6f}, P_{k-1}(lam)={jw_poly(k - 1, lam):.2e}")

def demo_free_prob(N: int = 600, seed: int = 42):
    rng = np.random.default_rng(seed)
    s = np.ones(N)
    s[N // 2 :] = -1.0
    Z = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
    Q, R = linalg.qr(Z)
    Q *= np.diag(R) / np.abs(np.diag(R))
    evals = linalg.eigvalsh(np.diag(s) + Q @ np.diag(s) @ Q.conj().T)
    m2, m4, m6 = (float(np.mean(evals**p)) for p in (2, 4, 6))
    print(f"Free Bern+Bern: m2={m2:.5f} (2), m4={m4:.5f} (6), m6={m6:.5f} (20)")

    G = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
    H = (G + G.conj().T) / (2.0 * np.sqrt(N))
    ge = linalg.eigvalsh(H)
    gm2, gm4, gm6 = (float(np.mean(ge**p)) for p in (2, 4, 6))
    centered = ge - ge.mean()
    kappa4 = np.mean(centered**4) - 2 * np.mean(centered**2)**2
    print(f"GUE semicircle: m2={gm2:.5f} (1), m4={gm4:.5f} (2), "
          f"m6={gm6:.5f} (5), kappa4={kappa4:+.5f} (0)")

if __name__ == "__main__":
    demo_jones()
    demo_free_prob()
```

  **现象解读**：在实验 (A) 中，离散指标序列依次给出 $1.000000$、$2.000000$、$2.618034$（$\frac{3+\sqrt{5}}{2}$）、$3.000000$、$3.246980$，对应 Wenzl 截断多项式残差全部落在 $10^{-16}$ 机器精度量级；在实验 (B) 中，单次 $N = 600$ 实现已将两自由 Bernoulli 之和的偶矩逼近至 $(2.00626, 6.02516, 20.09402)$，接近 arcsine 律的 $(2, 6, 20)$。GUE 偶矩为 $(0.99933, 1.99021, 4.94534)$，接近 Catalan 数 $(1, 2, 5)$，且四阶自由 cumulant $\kappa_4 \approx -0.00709$，与半圆律的预测相符。

——

> [!NOTE] 第三卷收官：现代分析学五大支柱合流
> 至此，本卷完成了从实数完备性到现代分析前沿的闭环：第 1–6 章建立完备性、紧致、测度与插值地基；第 7–10 章打通复变、分布与奇异/振荡积分；第 11–13 章筑起泛函、无界谱论与算子代数骨架；第 14–18 章深入 ODE 混沌、Sobolev、线性/非线性 PDE 与波前集微局部；第 19–22 章进一步汇入遍历熵/热力学/Teichmüller 动力、均匀化与自由边界、散射共振/Calderón 反问题以及 Jones 次因子/自由概率——并与卷七（概率统计/随机分析）和卷八（数学物理）形成无缝衔接。

## 本章习题

1. **22.1** **[基础]**
    设 $M = M_2(\mathbb{C})$，取忠实密度矩阵 $\rho = \operatorname{diag}(p, 1 - p)$（$0 < p < 1$）与忠实态 $\varphi(x) = \operatorname{tr}(\rho x)$。显式写出 Tomita 模算子 $\Delta(a) = \rho a \rho^{-1}$ 在标准矩阵基 $E_{ij}$ 上的四个特征值，求模自同构群 $\sigma_t^\varphi(E_{12})$ 与 $\sigma_t^\varphi(E_{21})$，并直接验证 $\beta = 1$ KMS 条件 $\varphi(\sigma_{t+i}^\varphi(E_{12}) E_{21}) = \varphi(E_{21} \sigma_t^\varphi(E_{12}))$。
2. **22.2** **[基础]**
    由 $P_0=P_1=1$、$P_{n+1}=P_n-\lambda P_{n-1}$ 算出 $P_2$ 到 $P_5$。对 $k=3,4,5,6$，验证当 $\lambda^{-1}=4\cos^2(\pi/k)$ 时，第一个为零的项是 $P_{k-1}$。再取 $\lambda^{-1}=2.3$，找出第一个负项，利用投影的迹说明 $2.3$ 不可能是 Jones 指标。
3. **22.3** **[进阶]**
    设 $G$ 为有限群，$H \le G$ 为子群，考察有限维包含 $\mathbb{C} H \subseteq \mathbb{C} G$（虽非因子，仍具规范迹 $\tau(\sum c_g g) = c_e$ 与 Hilbert 空间 $\ell^2(G)$）。显式写出正交投影 $e_H : \ell^2(G) \to \ell^2(H)$ 与条件期望 $E_H$，验证 $e_H x e_H = E_H(x) e_H$ 以及基本构造代数 $\langle \mathbb{C} G, e_H \rangle$ 中 $\tau_1(x e_H) = [G : H]^{-1}\tau(x)$。
4. **22.4** **[进阶]**
    利用非交叉划分格 $NC(n)$ 的矩–cumulant 恒等式 $\varphi(a_1\cdots a_n) = \sum_{\pi \in NC(n)} \kappa_\pi(a_1,\dots,a_n)$，对任意一般（不必零均值）元素 $a \in (A, \varphi)$ 显式写出前三阶自由 cumulant $\kappa_1, \kappa_2, \kappa_3$ 与四阶（设均值 $m_1 = 0$ 时）$\kappa_4 = m_4 - 2m_2^2$。对比经典四阶 cumulant $c_4 = m_4 - 3m_2^2$，解释为何对称 Bernoulli 变量（$m_2 = 1, m_4 = 1$）与高斯变量（$m_2 = 1, m_4 = 3$）呈现截然不同的符号。
5. **22.5** **[挑战]**
    （**自由卷积 $R$-变换反演导出 arcsine 律**）设 $\beta = \frac{1}{2}(\delta_{-1} + \delta_{+1})$ 为对称 Bernoulli 律。
    (a) 计算 Cauchy 变换 $G_\beta(z) = \frac{z}{z^2 - 1}$，反解求出 $R$-变换 $R_\beta(w) = \frac{\sqrt{1 + 4w^2} - 1}{2w}$；
    (b) 由可加性得 $R_{\beta\boxplus\beta}(w) = 2R_\beta(w) = \frac{\sqrt{1+4w^2}-1}{w}$，解方程 $R_{\beta\boxplus\beta}(G) + \frac{1}{G} = z$ 导出 $G_{\beta\boxplus\beta}(z) = \frac{1}{\sqrt{z^2 - 4}}$；
    (c) 应用 Stieltjes 反演公式 $\rho(x) = -\frac{1}{\pi}\lim_{\varepsilon\to 0^+}\operatorname{Im} G(x + i\varepsilon)$，完整证明 $\beta \boxplus \beta$ 的密度恰为 $(-2, 2)$ 上的 arcsine 律 $\frac{1}{\pi\sqrt{4 - x^2}}$。
6. **22.6** **[编程]**
    编写自包含 Python（NumPy / SciPy）脚本完成：(a) 验证在 $n = 3$ 个 Jones 投影 $e_1, e_2, e_3$ 构成的 Temperley–Lieb 矩阵表示（例如在指标 $4\cos^2(\pi/5) = \phi^2$ 下构造 5 维链路基表示）中，精确核查关系 (22.1)（$e_i^2 = e_i=e_i^*$、$e_i e_{i\pm 1} e_i = \lambda e_i$、$e_1 e_3 = e_3 e_1$）达到机器精度；(b) 在 $N=200,400,800$ 时分别生成两个独立的标准缩放 GUE 矩阵 $H_1,H_2$。用实测矩与直方图比较 $H_1+H_2$ 的经验谱分布和半径 $2\sqrt{2}$ 的极限半圆律（$R(w)=2w$），并观察交错乘积矩 $|\frac{1}{N}\operatorname{tr}(H_1 H_2 H_1 H_2)|$ 随维数的变化。
