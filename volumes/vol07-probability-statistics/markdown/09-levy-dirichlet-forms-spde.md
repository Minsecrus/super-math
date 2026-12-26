# 第 9 章 Lévy 过程、Dirichlet 型与奇异 SPDE 正则性结构

> [!TIP] 融合跳跃扩散、对称能量型与奇异随机偏微分方程的重正化机制
> 第 1 章建立了 Lévy–Khintchine 特征指数表示，第 3 章系统发展了连续布朗路径上的 Itô 积分、半线性温和解与粗糙路径框架。在现代随机分析的更深层次中，三类突破经典连续半鞅边界的核心结构相继浮现：
>
> 1. **不连续跳跃路径与涨落代数**：Lévy 过程在轨道层面由确定漂移、高斯扩散与 Poisson 跳跃测度三部分独立合成；当存在无穷多小跳时，须借补偿鞅在 $L^2$ 与一致范数下收敛。指数随机时刻上的 Wiener–Hopf 因子分解把极值与首达时规律归结为特征指数的复分析分解，从属时间变换则在布朗运动与 $\alpha$-稳定过程间建立精确桥梁。
> 2. **对称能量型与超越半鞅的 Markov 过程**：对称 Dirichlet 型绕开光滑系数假设，直接由闭非负能量型与 Markov 收缩性定义自伴生成元与 Hunt 过程。Beurling–Deny 定理将正则对称能量唯一拆分为强局部扩散、非局部跳跃与杀灭三部分，Fukushima 分解以零能量项超越有限变差半鞅，并统一导出 Aronson 高斯界与稳定跳跃核重尾双边界。
> 3. **奇异 SPDE 与正则性结构重正化**：当空间维数 $d \ge 2$ 时，时空白噪声驱动的随机热方程仅得负阶分布解，使 $\Phi^4_2$、$\Phi^4_3$ 与一维 KPZ 的非线性项撞上分布乘法障碍。在局部亚临界条件下，二维 $\Phi^4_2$ 借 Da Prato–Debussche 分解与 Wick 抵消常数求解；三维 $\Phi^4_3$ 依托正则性结构与重构定理，将全部发散隔离于有限维重正化群对模型的作用中（衔接卷八第 14 章构造量子场论）。

## 9.1 Lévy–Itô 分解、涨落理论与稳定过程

### 9.1.1 无限可分分布与 Lévy–Itô 路径分解

第 1 章陈述了实值 Lévy 过程的特征指数表示，本节从无限可分分布出发完成路径层面的 Lévy–Itô 分解证明，并深化至从属变换、Wiener–Hopf 涨落理论与稳定过程标度。

> [!NOTE] 定义 9.1（无限可分分布与 Lévy 特征三元组）
> 称 ${\mathbb{R}}$ 上的 Borel 概率测度 $\mu$ 为**无限可分分布**（infinitely divisible distribution），若对每个 $n \ge 1$ 存在概率测度 $\mu_n$ 满足 $\mu = \mu_n^{*n}$。设 $(X_t)_{t \ge 0}$ 为 càdlàg（右连左极）实值 Lévy 过程，则 $X_1$ 无限可分且 $\mathbb{E}[e^{i\theta X_t}] = e^{t\psi(\theta)}$（$\theta \in {\mathbb{R}}$），其中 **Lévy–Khintchine 指数**为
>
> $$
> \psi(\theta) = i b \theta - \frac{1}{2}\sigma^2 \theta^2 + \int_{{\mathbb{R}} \setminus \{0\}} \bigl(e^{i\theta x} - 1 - i\theta x\,\mathbf{1}_{|x|<1}\bigr)\,\nu(\mathrm{d} x). \tag{9.1}
> $$
>
>   此处 $b \in {\mathbb{R}}$ 为截断漂移，$\sigma^2 \ge 0$ 为高斯方差，${\mathbb{R}}\setminus\{0\}$ 上的正 Borel 测度 $\nu$ 称为 **Lévy 测度**（Lévy measure），满足可积条件
>
> $$
> \int_{{\mathbb{R}} \setminus \{0\}} \bigl(1 \wedge x^2\bigr)\,\nu(\mathrm{d} x) < \infty. \tag{9.2}
> $$

条件 (9.2) 刻画了跳跃活动的双重边界：$\nu(\{|x| \ge 1\}) < \infty$ 保证有限时间内仅有有限次大跳；$\int_{|x|<1} x^2\,\nu(\mathrm{d} x) < \infty$ 允许无穷多次小跳（$\nu({\mathbb{R}}\setminus\{0\}) = \infty$），但确保补偿后小跳的二次变差有限，从而在 $L^2$ 鞅空间中收敛。

> [!IMPORTANT] 定理 9.2（Lévy–Itô 路径分解定理）
> 设 $(X_t)_{t \ge 0}$ 为特征三元组 $(b, \sigma^2, \nu)$ 的实值 Lévy 过程，记跳幅 $\Delta X_s \coloneqq X_s - X_{s-}$，在 $[0,\infty) \times ({\mathbb{R}}\setminus\{0\})$ 上定义跳跃计数测度 $N([0, t] \times B) \coloneqq \#\{0 < s \le t : \Delta X_s \in B\}$ 及补偿测度 $\widetilde{N}(\mathrm{d} s, \mathrm{d} x) \coloneqq N(\mathrm{d} s, \mathrm{d} x) - \mathrm{d} s\,\nu(\mathrm{d} x)$。则：
>
> 1. $N$ 是强度测度为 $\mathrm{d} s \otimes \nu(\mathrm{d} x)$ 的 Poisson 随机测度；
> 2. 大跳过程 $X_t^{(1)} \coloneqq \int_0^t \int_{|x| \ge 1} x\,N(\mathrm{d} s, \mathrm{d} x)$ 为复合 Poisson 过程；
> 3. 截断补偿过程 $X_t^{(2,\varepsilon)} \coloneqq \int_0^t \int_{\varepsilon \le |x| < 1} x\,\widetilde{N}(\mathrm{d} s, \mathrm{d} x)$ 当 $\varepsilon \downarrow 0$ 时在任意 $[0, T]$ 上几乎必然一致收敛（且 $L^2$ 收敛）于纯跳跃平方可积鞅 $X^{(2)}$；
> 4. 残差 $X_t^{(0)} \coloneqq X_t - X_t^{(1)} - X_t^{(2)}$ 几乎必然轨道连续且独立于 $N$，必要时扩充概率空间，存在标准布朗运动 $B$ 使 $X_t^{(0)} = b t + \sigma B_t$，即成立独立三分分解：
>
> $$
> X_t = b t + \sigma B_t + X_t^{(1)} + X_t^{(2)}, \qquad t \ge 0. \tag{9.3}
> $$

**证明.** (1) **按给定三元组构造过程**。先在辅助空间上取强度为 $\mathrm{d} s\otimes\nu(\mathrm{d} x)$ 的 Poisson 随机测度 $N$ 和与之独立的标准布朗运动 $B$。由 (9.2)，$|x|\ge1$ 的点在有限时间内只有有限个，故按题述积分定义的 $X^{(1)}$ 为复合 Poisson 过程。下文先从这些独立对象构造右端，再由路径分布的唯一性回到原过程。

  (2) **小跳补偿鞅收敛**：对 $0 < \delta < \varepsilon < 1$，记 $M_t^{\delta,\varepsilon} \coloneqq X_t^{(2,\delta)} - X_t^{(2,\varepsilon)}$。它是零均值复合 Poisson 补偿鞅，由 $L^2$ 等距与第 2 章 Doob $L^2$ 极大不等式得

$$
\mathbb{E}\!\left[\sup_{0 \le t \le T} \bigl|M_t^{\delta,\varepsilon}\bigr|^2\right]
    \le 4\,\mathbb{E}\bigl[(M_T^{\delta,\varepsilon})^2\bigr]
    = 4 T \int_{\delta \le |x| < \varepsilon} x^2\,\nu(\mathrm{d} x).
$$

  对于 $\delta\le a\le\varepsilon$，按截断值 $a$ 从大到小逐步加入独立的跳幅区间。由条件 Jensen 不等式，$\sup_{t\le T}|M_t^{a,\varepsilon}|$ 对此滤过为非负下鞅。先取有限个截断值，再用稠密集逼近（积分随 $a$ 从下方趋近时连续），再用一次 Doob 不等式，得

$$
\mathbb{E}\sup_{\delta\le a\le\varepsilon}\sup_{t\le T}|M_t^{a,\varepsilon}|^2
    \le16T\int_{\delta\le |x|<\varepsilon}x^2\,\nu(\mathrm{d} x).
$$

  令 $\delta\downarrow0$，取 $\varepsilon_k\downarrow0$ 使右端在 $\varepsilon=\varepsilon_k$ 时至多为 $2^{-3k}$。由 Chebyshev 不等式和 Borel–Cantelli 引理，左端两重上确界中的绝对值最终不超过 $2^{-k}$，故全部截断补偿过程几乎必然一致收敛，且在一致范数下 $L^2$ 收敛。其极限 $X^{(2)}$ 是右连左极的平方可积鞅。

  (3) **识别路径分布**。令 $Y_t=bt+\sigma B_t+X_t^{(1)}+X_t^{(2)}$。各项相互独立，均有平稳独立增量。由 Poisson 指数公式，截断后 $Y$ 的特征指数正是 (9.1) 中将积分限制到 $|x|\ge\varepsilon$ 所得的表达式。令 $\varepsilon\downarrow0$，小跳被积函数为 $O(x^2)$，故极限指数为 $\psi$。于是 $Y$ 与 $X$ 的有限维分布相同，从而在右连左极路径空间上同分布。

  (4) **从路径恢复各项**。时间强度无原子，按跳幅分层即知 $N$ 的点几乎必然没有重合的时刻。由一致收敛，任一时刻 $Y$ 的跳幅都是截断跳幅的极限，故 $Y$ 的跳跃测度恰为 $N$。跳跃测度、大跳和、补偿小跳的极限及连续残差都是路径的可测泛函，因而把它们从 $Y$ 换成 $X$ 不改变联合分布。特别地，$X^{(0)}$ 独立于跳跃测度，且与 $bt+\sigma B_t$ 同分布。当 $\sigma>0$ 时取 $B_t=(X_t^{(0)}-bt)/\sigma$ 即可。 $\blacksquare$

由式 (9.3) 立得 Lévy 路径的变差二分律：$X$ 几乎必然局部有限变差当且仅当 $\sigma = 0$ 且 $\int_{|x|<1} |x|\,\nu(\mathrm{d} x) < \infty$，此时特征指数化简为 $\psi(\theta) = i\mathrm{d}\theta + \int_{{\mathbb{R}}\setminus\{0\}}(e^{i\theta x} - 1)\,\nu(\mathrm{d} x)$（纯漂移 $\mathrm{d} \coloneqq b - \int_{|x|<1} x\,\nu(\mathrm{d} x)$）。

### 9.1.2 下属过程、Wiener–Hopf 因子分解与稳定过程

> [!NOTE] 定义 9.3（下属过程与 Bochner 从属变换）
> 几乎必然非降的一维 Lévy 过程 $(\tau_t)_{t \ge 0}$ 称为**下属过程**（subordinator），它等价于 $\sigma = 0$、$\nu((-\infty, 0)) = 0$、$\int_{(0,\infty)} (1 \wedge x)\,\nu(\mathrm{d} x) < \infty$ 与纯漂移 $\mathrm{d} \ge 0$。其分布由 **Laplace 指数**（Bernstein 函数）$\Phi(\lambda)$ 唯一刻画：$\mathbb{E}[e^{-\lambda \tau_t}] = e^{-t\Phi(\lambda)}$（$\lambda \ge 0$），其中
>
> $$
> \Phi(\lambda) = \mathrm{d}\lambda + \int_{(0,\infty)} \bigl(1 - e^{-\lambda x}\bigr)\,\Pi(\mathrm{d} x), \qquad \int_0^\infty (1 \wedge x)\,\Pi(\mathrm{d} x) < \infty. \tag{9.4}
> $$
>
>   若 $d$ 维 Lévy 过程 $Y$（指数 $\psi_Y$）独立于 $\tau$，则时间变换 $Z_t \coloneqq Y_{\tau_t}$ 称为 **Bochner 从属过程**，仍为 Lévy 过程且满足 $\psi_Z(\xi) = -\Phi\bigl(-\psi_Y(\xi)\bigr)$。

> [!IMPORTANT] 定理 9.4（Wiener–Hopf 因子分解与谱负 Lévy 首达律）
> 设 $(X_t)_{t \ge 0}$ 为实值 Lévy 过程，记 $\overline{X}_t \coloneqq \sup_{0 \le s \le t} X_s$ 与 $\underline{X}_t \coloneqq \inf_{0 \le s \le t} X_s$。
>
> 1. **Wiener–Hopf 因子分解**：取独立指数随机时间 $e_q \sim \mathrm{Exp}(q)$（$q > 0$）。则 $\overline{X}_{e_q}$ 与 $\overline{X}_{e_q} - X_{e_q}$ 相互独立，后者与 $-\underline{X}_{e_q}$ 同分布，且成立因子分解
>
> $$
> \frac{q}{q - \psi(\theta)} = \Psi_q^+(\theta)\,\Psi_q^-(\theta), \qquad \theta \in {\mathbb{R}}, \tag{9.5}
> $$
>
>     其中 $\Psi_q^+(\theta) \coloneqq \mathbb{E}[e^{i\theta \overline{X}_{e_q}}]$、$\Psi_q^-(\theta) \coloneqq \mathbb{E}[e^{i\theta \underline{X}_{e_q}}]$ 为无限可分特征函数，满足 **Spitzer–Baxter 恒等式**：
>
> $$
> \Psi_q^+(\theta) = \exp\!\left(\int_0^\infty \frac{\mathrm{d} t}{t}\,e^{-qt} \int_{(0,\infty)} \bigl(e^{i\theta x} - 1\bigr)\,{\mathbb{P}}(X_t \in \mathrm{d} x)\right). \tag{9.6}
> $$
> 2. **谱负 Lévy 过程首达时**：若 $X$ 无正跳（$\nu((0,\infty)) = 0$）且非单调，则 Laplace 指数 $\Psi(\lambda) \coloneqq \ln\mathbb{E}[e^{\lambda X_1}]$（$\lambda \ge 0$）严格凸且 $\lim_{\lambda\to\infty}\Psi(\lambda) = +\infty$；记其最大右逆 $\Phi(q) \coloneqq \sup\{\lambda \ge 0 : \Psi(\lambda) = q\}$。对 $a > 0$，首达时 $T_a^+ \coloneqq \inf\{t > 0 : X_t > a\}$ 在 $\{T_a^+ < \infty\}$ 上满足无越过性 $X_{T_a^+} = a$，且
>
> $$
> \mathbb{E}\!\left[e^{-q T_a^+}\mathbf{1}_{\{T_a^+ < \infty\}}\right] = e^{-\Phi(q) a}, \qquad q > 0. \tag{9.7}
> $$

**证明.** 先证 (2)。对任意 $\lambda \ge 0$，$M_t(\lambda) \coloneqq \exp(\lambda X_t - \Psi(\lambda) t)$ 为均值 $1$ 的指数鞅。取 $\lambda = \Phi(q) > 0$（$\Psi(\lambda) = q$）；因 $X$ 无正跳，在 $[0, T_a^+]$ 上恒有 $X_s \le a$ 且 $\{T_a^+ < \infty\}$ 上 $X_{T_a^+} = a$，故停时鞅一致有界：$0 < M_{T_a^+ \wedge t}(\Phi(q)) \le e^{\Phi(q) a}$。由可选停时定理 $\mathbb{E}[M_{T_a^+ \wedge t}(\Phi(q))] = 1$，令 $t \to \infty$ 并注意到在 $\{T_a^+ = \infty\}$ 上 $M_t \le e^{\Phi(q) a - qt} \to 0$，由控制收敛定理立得 (9.7)。故 $(T_a^+)_{a \ge 0}$ 在有限时为 Laplace 指数 $\Phi(q)$ 的下属过程（可能带杀灭率 $\Phi(0) \ge 0$）。

  再证 (1) 主干。对离散时间采样序列 $S_n^{(h)} \coloneqq X_{nh}$（$h > 0$）及 $M_n^{(h)} \coloneqq \max_{0 \le k \le n} S_k^{(h)}$，离散 Spitzer 恒等式给出（$\forall r \in (0, 1)$）：

$$
(1 - r)\sum_{n=0}^\infty r^n \mathbb{E}\bigl[e^{i\theta M_n^{(h)}}\bigr]
    = \exp\!\left(\sum_{n=1}^\infty \frac{r^n}{n}\mathbb{E}\bigl[e^{i\theta (S_n^{(h)})^+} - 1\bigr]\right).
$$

  取 $r = e^{-qh}$ 并令 $h \downarrow 0$，左端随几何时间 $h G_h \Rightarrow e_q$ 与右连性收敛至 $\Psi_q^+(\theta)$，右端黎曼和收敛至 (9.6)。对 $-X$ 重复得 $\Psi_q^-(\theta)$ 对应 $(-\infty, 0)$ 上积分；两者相乘将积分合并为 $\int_{\mathbb{R}} (e^{i\theta x}-1){\mathbb{P}}(X_t\in\mathrm{d} x) = e^{t\psi(\theta)} - 1$。因 $\operatorname{Re}\psi(\theta) \le 0$ 且 $q > 0$，由 Frullani 积分

$$
\int_0^\infty \frac{e^{-qt}\bigl(e^{t\psi(\theta)} - 1\bigr)}{t}\,\mathrm{d} t = \ln\frac{q}{q - \psi(\theta)}
$$

  即证 (9.5)。独立性也可在离散骨架上验证。取 $G_h=\lfloor e_q/h\rfloor$，略去上标 $(h)$。首次最大值在第 $j$ 步且 $G_h=j+\ell$ 时，前 $j$ 步须满足 $S_i<S_j$（$i<j$），后 $\ell$ 步相对于 $S_j$ 的部分和须全非正。两段限制各自只涉及本段增量，几何权重 $(1-r)r^{j+\ell}$ 也分解为两因子。对 $j,\ell$ 分别求和，便知 $M_{G_h}$ 与 $M_{G_h}-S_{G_h}$ 独立。固定总步数并反转增量次序可知后者与 $-\min_{k\le G_h} S_k$ 同分布。由于 $e_q$ 几乎必然不是跳点，令 $h\downarrow0$ 即得所述联合分布。 $\blacksquare$

#### 例 9.5（$\alpha$-稳定 Lévy 过程自相似标度与 Cauchy 从属实现）

  对 $\alpha \in (0, 2)$，取 $b = \sigma = 0$ 与对称 Lévy 测度 $\nu(\mathrm{d} x) = c_\alpha |x|^{-1-\alpha}\,\mathrm{d} x$ 得特征指数 $\psi(\theta) = -c|\theta|^\alpha$，即**对称 $\alpha$-稳定过程**（symmetric $\alpha$-stable process），其满足精确 $1/\alpha$-自相似性 $(X_{at})_{t \ge 0} \stackrel{d}{=} (a^{1/\alpha} X_t)_{t \ge 0}$（$\forall a > 0$）。当 $\alpha \in (0, 1)$ 时轨道局部有限变差；当 $\alpha \in [1, 2)$ 时轨道无穷变差，须借补偿鞅构造；$\alpha = 2$ 退化为连续布朗运动。

  进一步，对 $\beta \in (0, 1)$，测度 $\Pi(\mathrm{d} x) = \frac{\beta}{\Gamma(1-\beta)} x^{-1-\beta}\mathbf{1}_{(0,\infty)}(x)\,\mathrm{d} x$ 生成 Laplace 指数为 $\Phi(\lambda) = \lambda^\beta$ 的**$\beta$-稳定下属过程**。特别地，标准布朗运动 $B$（$\Psi(\lambda) = \frac{1}{2}\lambda^2$，$\Phi(q) = \sqrt{2q}$）的首达时 $T_t \coloneqq \inf\{s > 0 : B_s > t\}$ 由定理 9.4(2) 恰为 $1/2$-稳定下属过程，其密度为 **Lévy 分布** $f_{T_t}(s) = \frac{t}{\sqrt{2\pi s^3}}\exp(-\frac{t^2}{2s})$（$s > 0$）。对独立标准布朗运动 $\widetilde{B}$ 作时间变换 $C_t \coloneqq \widetilde{B}_{T_t}$，特征指数为 $-\sqrt{2(\theta^2/2)} = -|\theta|$，精确还原标准 Cauchy 过程（参见习题 9.1 与习题 9.6）。

## 9.2 Dirichlet 型、Beurling–Deny 分解与热核估计

### 9.2.1 闭对称 Markov 型、自伴生成元与 Beurling–Deny 分解

若扩散矩阵 $A(x)$ 仅可测有界而无光滑性，或过程含非局部跳跃，经典微分算子 $L u = \operatorname{div}(A\nabla u)$ 在 $C^2$ 上不再良定义。Dirichlet 型直接从 $L^2$ 对称能量出发，连接卷三第 12 章自伴谱定理、卷三第 16 章 Hille–Yosida 半群与对称 Markov 过程。

> [!NOTE] 定义 9.6（对称 Dirichlet 型与正则性）
> 设 $E$ 为局部紧可分度量空间，$m$ 为全支正 Radon 测度，$H \coloneqq L^2(E, m)$。定义于稠密子空间 $\mathcal{F} \subseteq H$ 上的非负对称双线性型 $\mathcal{E} : \mathcal{F} \times \mathcal{F} \to {\mathbb{R}}$ 称为**对称 Dirichlet 型**（symmetric Dirichlet form），若：(1) **闭性**：配内积 $\mathcal{E}_1(u, v) \coloneqq \mathcal{E}(u, v) + \langle u, v \rangle_H$ 后 $(\mathcal{F}, \mathcal{E}_1)$ 为 Hilbert 空间；(2) **Markov 收缩性**：对任意 $u \in \mathcal{F}$，截断 $v \coloneqq (0 \vee u) \wedge 1$ 仍属 $\mathcal{F}$ 且 $\mathcal{E}(v, v) \le \mathcal{E}(u, u)$。若 $\mathcal{F} \cap C_c(E)$ 在 $(\mathcal{F}, \mathcal{E}_1)$ 与 $(C_c(E), \|\cdot\|_\infty)$ 中同时稠密，称 $(\mathcal{E}, \mathcal{F})$ 为**正则 Dirichlet 型**（regular Dirichlet form）。

> [!IMPORTANT] 定理 9.7（Dirichlet 型与对称 Markov 半群的对应）
> $L^2(E, m)$ 上的闭非负对称型 $(\mathcal{E}, \mathcal{F})$、非正自伴算子 $(L, D(L))$、强连续对称压缩半群 $T_t = e^{tL}$ 以及对称预解式 $G_\alpha = (\alpha I - L)^{-1}$（$\alpha > 0$）之间存在一一对应，满足 $\mathcal{F} = D((-L)^{1/2})$、$\mathcal{E}(u, v) = \langle (-L)^{1/2} u, (-L)^{1/2} v\rangle_H$，且对 $u \in D(L),\, v \in \mathcal{F}$ 有 $\mathcal{E}(u, v) = \langle -L u, v \rangle_H$。进一步，$(\mathcal{E}, \mathcal{F})$ 满足 Markov 收缩性当且仅当 $(T_t)$ 亚 Markov（$0 \le f \le 1 \implies 0 \le T_t f \le 1$ $m$-a.e.），等价于一切 $\alpha G_\alpha$ 亚 Markov。

**证明.** 闭非负对称型与自伴生成元、半群及预解式的双射对应由卷三第 12 章谱定理与卷三第 16 章 Hille–Yosida 定理确立；下面证明 Markov 收缩性与亚 Markov 性的等价性。

  **($\Rightarrow$)** 任取 $f \in H$ 使 $0 \le f \le 1$ 及 $\alpha > 0$，令 $u \coloneqq \alpha G_\alpha f \in D(L) \subseteq \mathcal{F}$。由 $(\alpha I - L)u = \alpha f$，对任意 $w \in \mathcal{F}$ 有 $\mathcal{E}(u, w) + \alpha \langle u - f, w \rangle_H = 0$，故严格凸泛函 $\Phi(w) \coloneqq \mathcal{E}(w, w) + \alpha \|w - f\|_H^2$ 满足 $\Phi(w) - \Phi(u) = \mathcal{E}(w - u, w - u) + \alpha\|w - u\|_H^2 \ge 0$，$u$ 为其唯一极小元。置 $v \coloneqq (0 \vee u) \wedge 1 \in \mathcal{F}$，Markov 收缩性给 $\mathcal{E}(v, v) \le \mathcal{E}(u, u)$，而 $0 \le f \le 1$ 给逐点 $|v - f| \le |u - f|$，故 $\Phi(v) \le \Phi(u)$，由唯一性知 $u = v$ $m$-a.e.，即 $0 \le \alpha G_\alpha f \le 1$；再由指数公式 $T_t f = \lim_{n\to\infty}(\frac{n}{t}G_{n/t})^n f$ 得 $T_t$ 亚 Markov。

  **($\Leftarrow$)** 设各 $\beta G_\beta$ 亚 Markov。令逼近型 $\mathcal{E}^{(\beta)}(u, u) \coloneqq \beta \langle u - \beta G_\beta u, u\rangle_H$；由谱定理，它随 $\beta \uparrow \infty$ 单调递增至 $\mathcal{E}(u, u)$（$u \in \mathcal{F}$ 当且仅当极限有限）。由 $\beta G_\beta$ 对称保正压缩，存在非负对称测度核 $k_\beta(\mathrm{d} x, \mathrm{d} y)$ 使 $\beta G_\beta 1 \le 1$ 且

$$
\begin{aligned}
\mathcal{E}^{(\beta)}(u, u)
    &= \frac{\beta}{2}\iint_{E\times E} \bigl(u(x) - u(y)\bigr)^2\,k_\beta(\mathrm{d} x, \mathrm{d} y) \\
    &\quad + \beta \int_E u(x)^2\bigl(1 - \beta G_\beta 1(x)\bigr)\,m(\mathrm{d} x).
\end{aligned}
$$

  对 $v = (0 \vee u) \wedge 1$，逐点有 $|v(x) - v(y)| \le |u(x) - u(y)|$ 与 $|v| \le |u|$，故 $\mathcal{E}^{(\beta)}(v, v) \le \mathcal{E}^{(\beta)}(u, u)$；令 $\beta \uparrow \infty$ 即证 $v \in \mathcal{F}$ 且 $\mathcal{E}(v, v) \le \mathcal{E}(u, u)$。 $\blacksquare$

> [!IMPORTANT] 定理 9.8（Beurling–Deny 分解定理）
> 设 $(\mathcal{E}, \mathcal{F})$ 为 $L^2(E, m)$ 上的正则对称 Dirichlet 型。则对一切 $u, v \in \mathcal{F} \cap C_c(E)$，存在唯一三分分解：
>
> $$
> \begin{aligned}
> \mathcal{E}(u, v)
>     &= \mathcal{E}^{(c)}(u, v)
>        + \iint_{E \times E \setminus d} \bigl(u(x) - u(y)\bigr)\bigl(v(x) - v(y)\bigr)\,J(\mathrm{d} x, \mathrm{d} y)  \\
>     &\quad + \int_E u(x) v(x)\,k(\mathrm{d} x),
> \end{aligned} \tag{9.8}
> $$
>
>   其中 $d \coloneqq \{(x, x) : x \in E\}$ 为对角线：(1) $\mathcal{E}^{(c)}$ 为非负对称**强局部型**（strongly local form），即只要 $u$ 在 $\operatorname{supp}(v)$ 的某开邻域上为常数就有 $\mathcal{E}^{(c)}(u, v) = 0$；(2) $J$ 为 $E \times E \setminus d$ 上的对称正 Radon **跳跃测度**；(3) $k$ 为 $E$ 上的正 Radon **杀灭测度**。

**证明要点.** 借助定理 9.7 证明中的逼近型 $\mathcal{E}^{(\beta)}(u, v)$：(1) 对支集不交的非负函数 $u, v \in \mathcal{F} \cap C_c(E)$，有 $-\mathcal{E}(u, v) = \lim_{\beta\to\infty} \beta^2 \langle G_\beta u, v \rangle_H \ge 0$；由正则性与 Riesz 表示定理，双线性泛函 $(u, v) \mapsto -\frac{1}{2}\mathcal{E}(u, v)$ 唯一确定 $E \times E \setminus d$ 上的对称正 Radon 测度 $J$。(2) 对非负 $u\in\mathcal F\cap C_c(E)$，取同属此空间的 $0\le w\le1$，使其在 $\operatorname{supp}(u)$ 邻域恒为 $1$。由 (1)，

$$
k(u)=\mathcal E(u,w)-2\iint u(x)(1-w(y))\,J(\mathrm{d} x,\mathrm{d} y)
$$

  与 $w$ 的选取无关。令截断 $w$ 递增至 $1$，可见 $k(u)$ 是 $\mathcal E(u,w)$ 的极限。后者非负，因为把 $w+\epsilon u$ 截断至 $1$ 得 $w$，令 $\epsilon\downarrow0$ 即可。由正则性与 Riesz 表示得杀灭测度。(3) 扣除跳跃与杀灭项后，残余型在两函数支集不交时为零，且由上式知 $\mathcal E^{(c)}(u,w)=0$，故有强局部性。非负性可由逼近型推得。对 $v\in\mathcal F\cap C_c(E)$ 取上述截断 $w$ 覆盖其支集，则 $\mathcal E^{(\beta)}(v,v)-\mathcal E^{(\beta)}(v^2,w)$ 等于逼近型跳跃积分加权 $w(x)w(y)$ 后的值。对远离对角线的部分取下极限，再逼近对角线，得 $\mathcal E^{(c)}(v,v)\ge0$。 $\blacksquare$

### 9.2.2 容量、Fukushima 分解与热核双边界估计

正则 Dirichlet 型在概率侧在除去例外集的意义下唯一对应 $m$-对称 **Hunt 过程**（强 Markov、拟左连续 càdlàg 过程）$X = (X_t)_{t \ge 0}$。为刻画轨道可击中但 $m$-测度为零的集合，对开集 $U \subseteq E$ 定义 **$1$-容量**（$1$-capacity）

$$
\mathrm{Cap}(U) \coloneqq \inf\bigl\{\mathcal{E}_1(u, u) : u \in \mathcal{F},\; u \ge 1\; m\text{-a.e. on } U\bigr\},
$$

外延至任意集为 $\mathrm{Cap}(A) \coloneqq \inf\{\mathrm{Cap}(U) : U \text{ 开},\, A \subseteq U\}$。容量为零的集合称为**例外集**（exceptional set）；除去例外集后成立称为**拟处处**（quasi-everywhere, q.e.）；若存在递减开集列 $\{G_k\}$ 使 $\mathrm{Cap}(G_k) \to 0$ 且 $\widetilde{u}|_{E \setminus G_k}$ 连续，称 $\widetilde{u}$ 为**拟连续函数**。正则性保证每个 $u \in \mathcal{F}$ 皆存在 q.e. 唯一的拟连续修正 $\widetilde{u}$。

> [!IMPORTANT] 定理 9.9（Fukushima 分解定理）
> 设 $(X_t)_{t \ge 0}$ 为与正则对称 Dirichlet 型 $(\mathcal{E}, \mathcal{F})$ 关联的 Hunt 过程，定义加性泛函 $A_t$ 的**能量** $e(A) \coloneqq \lim_{t \downarrow 0}\frac{1}{2t}\mathbb{E}_m[A_t^2]$。则对每个 $u \in \mathcal{F}$，在 ${\mathbb{P}}_x$-a.s.（q.e. $x \in E$）意义下存在唯一分解：
>
> $$
> \widetilde{u}(X_t) - \widetilde{u}(X_0) = M_t^{[u]} + N_t^{[u]}, \qquad t \ge 0, \tag{9.9}
> $$
>
>   其中 $M^{[u]}$ 为有限能量鞅加性泛函（$e(M^{[u]}) \le \mathcal{E}(u, u)$），$N^{[u]}$ 为**零能量连续加性泛函**（$e(N^{[u]}) = 0$）。当 $u \in D(L)$ 时，$N_t^{[u]} = \int_0^t L u(X_s)\,\mathrm{d} s$ 为有界变差漂移；一般情形 $N^{[u]}$ 可具无穷变差，此时 $\widetilde{u}(X_t)$ 构成超越半鞅的 **Dirichlet 过程**。

**证明要点.** 取 $u_n \in D(L)$ 使 $\mathcal{E}_1(u_n - u, u_n - u) \to 0$。由 Dynkin 鞅公式，$u_n(X_t) - u_n(X_0) = M_t^{[u_n]} + \int_0^t L u_n(X_s)\,\mathrm{d} s$，其中 $e(M^{[u_n]}) \le \mathcal{E}(u_n, u_n)$ 且有限变差漂移项能量为零。由有限能量鞅加性泛函空间在半范数 $e(\cdot)^{1/2}$ 下的完备性与极大不等式，提取子列在有限时间上一致收敛于 $M^{[u]}$；同时由容量不等式 $\mathrm{Cap}(\{|\widetilde{u}_n - \widetilde{u}| > \varepsilon\}) \le \varepsilon^{-2}\mathcal{E}_1(u_n - u, u_n - u)$ 得子列沿轨道一致收敛于 $\widetilde{u}(X_t)$。残差 $N_t^{[u]} \coloneqq \widetilde{u}(X_t) - \widetilde{u}(X_0) - M_t^{[u]}$ 即为零能量连续加性泛函；唯一性源于同时为鞅与零能量连续加性泛函者必恒为零。 $\blacksquare$

#### 例 9.10（分数阶 Laplace 纯跳跃型与非半鞅 Fukushima 零能量项）

  (a) **分数阶 Laplace 算子**：对 $\alpha \in (0, 2)$，对称 $\alpha$-稳定生成元 $L = -(-\Delta)^{\alpha/2}$（$\widehat{(-\Delta)^{\alpha/2} u}(\xi) = |\xi|^\alpha\widehat{u}(\xi)$）对应纯跳跃正则 Dirichlet 型（$\mathcal{F} = H^{\alpha/2}({\mathbb{R}}^d)$，无扩散与杀灭项）：

$$
\mathcal{E}^{(\alpha)}(u, v) = \frac{c_{d,\alpha}}{2} \iint_{{\mathbb{R}}^d \times {\mathbb{R}}^d} \frac{\bigl(u(x) - u(y)\bigr)\bigl(v(x) - v(y)\bigr)}{|x - y|^{d+\alpha}}\,\mathrm{d} x\,\mathrm{d} y,
$$

  归一化常数 $c_{d,\alpha}$ 的显式推导见习题 9.3。

  (b) **超越半鞅的 Dirichlet 过程**：一维布朗运动的 Dirichlet 型为 $\mathcal{E}(u, v) = \frac{1}{2}\int_{\mathbb{R}} u'v'\,\mathrm{d} x$（$\mathcal{F} = H^1({\mathbb{R}})$）。取 $\beta \in (\frac{1}{2}, 1)$ 与在 $[-1, 1]$ 上恒为 $1$ 的截断 $\chi \in C_c^\infty({\mathbb{R}})$，令 $u(x) \coloneqq |x|^\beta \chi(x)$。因 $u'$ 紧支且在原点附近等于 $\beta\operatorname{sgn}(x)|x|^{\beta - 1}\in L^2(-1,1)$，故 $u \in \mathcal{F}$；但其二阶分布导数含非局部可积奇点 $|x|^{\beta - 2} \notin L^1_{\mathrm{loc}}({\mathbb{R}})$，不能表为两凸函数之差，由 Itô–Tanaka 理论知 $u(B_t)$ **不是半鞅**。但定理 9.9 仍给出 $u(B_t) - u(B_0) = \int_0^t u'(B_s)\,\mathrm{d} B_s + N_t^{[u]}$，其中 $N_t^{[u]}$ 可用扣去原点局部时后的奇异积分表示（无穷变差而零能量）。

> [!IMPORTANT] 定理 9.11（Aronson 高斯热核界与 $\alpha$-稳定重尾热核界）
> 1. **Aronson 高斯双边界**：设可测对称矩阵场 $A : {\mathbb{R}}^d \to {\mathbb{R}}^{d \times d}$ 满足一致椭圆条件 $\lambda|\xi|^2 \le \langle A(x)\xi, \xi\rangle \le \Lambda|\xi|^2$（$0 < \lambda \le \Lambda < \infty$），强局部型 $\mathcal{E}(u, v) = \int_{{\mathbb{R}}^d} \langle A(x)\nabla u, \nabla v\rangle\,\mathrm{d} x$（$\mathcal{F} = H^1({\mathbb{R}}^d)$）对应的连续热核 $p_t(x, y)$ 存在仅依赖 $(d, \lambda, \Lambda)$ 的常数 $c_1, c_2, c_3, c_4 > 0$，使对一切 $t > 0$ 及 $x, y \in {\mathbb{R}}^d$ 有
>
> $$
> c_1 t^{-d/2}\exp\!\left(-\frac{|x - y|^2}{c_2 t}\right)
>       \le p_t(x, y)
>       \le c_3 t^{-d/2}\exp\!\left(-\frac{|x - y|^2}{c_4 t}\right). \tag{9.10}
> $$
> 2. **$\alpha$-稳定跳跃核重尾双边界**：对 $\alpha \in (0, 2)$ 与满足 $\lambda \le c(x, y) \le \Lambda$ 的对称可测核 $c(x, y)$，纯跳跃型 $\mathcal{E}(u, v) = \iint (u(x) - u(y))(v(x) - v(y))\frac{c(x, y)}{|x - y|^{d+\alpha}}\,\mathrm{d} x\,\mathrm{d} y$ 的热核满足多项式重尾双边界：
>
> $$
> p_t(x, y) \asymp \min\!\left(t^{-d/\alpha},\; \frac{t}{|x - y|^{d+\alpha}}\right)
>       \asymp \frac{t}{\bigl(t^{1/\alpha} + |x - y|\bigr)^{d+\alpha}}. \tag{9.11}
> $$

**证明要点（Nash 对角上界完整证明与非对角机制）.** 先完整推导两类算子的对角上界 $\sup_{x,y} p_t(x, y) \le C t^{-d/\alpha}$（扩散情形取 $\alpha = 2$）。由 Plancherel / 分数阶 Sobolev 嵌入与下界 $\lambda$，成立 **Nash 不等式**：$\|u\|_{L^2}^{2 + 2\alpha/d} \le C_N\,\mathcal{E}(u, u)\,\|u\|_{L^1}^{2\alpha/d}$。任取 $\|f\|_{L^1} = 1$（$f \in L^1 \cap L^2$），记 $u_t \coloneqq T_t f$、$y(t) \coloneqq \|u_t\|_{L^2}^2$。由 $L^1$ 压缩性 $\|u_t\|_{L^1} \le 1$ 及 $y'(t) = -2\mathcal{E}(u_t, u_t)$ 得

$$
y'(t) \le -\frac{2}{C_N}\,y(t)^{1 + \alpha/d}
    \implies \frac{\mathrm{d}}{\mathrm{d} t}\bigl(y(t)^{-\alpha/d}\bigr) \ge \frac{2\alpha}{d C_N}.
$$

  积分得 $y(t) \le (\frac{d C_N}{2\alpha t})^{d/\alpha}$，即 $\|T_t\|_{L^1 \to L^2} \le C t^{-d/(2\alpha)}$。由自伴性与半群律，$\|T_{2t}\|_{L^1 \to L^\infty} \le \|T_t\|_{L^2 \to L^\infty}\|T_t\|_{L^1 \to L^2} = \|T_t\|_{L^1 \to L^2}^2 \le C^2 t^{-d/\alpha}$，证得对角上界。

  **非对角衰减与下界**：(1) 对强局部扩散型，取 Davies 指数微扰 $T_t^\psi f \coloneqq e^{-\psi} T_t(e^\psi f)$（$|\nabla\psi| \le \gamma$），强局部性保证 $\langle -L^\psi u, u\rangle \ge \frac{1}{2}\mathcal{E}(u, u) - C\Lambda\gamma^2\|u\|_{L^2}^2$，重演 Nash 估计并优化 $\psi(z) = -\gamma|z - y|$ 的斜率 $\gamma = \frac{|x - y|}{2 C \Lambda t}$ 即得高斯上界 (9.10)；匹配下界由 Moser 抛物 Harnack 不等式沿测地链递推得出。(2) 对纯跳跃型，按 Meyer 截断在尺度 $r = t^{1/\alpha} \vee |x - y|$ 处分离大跳：小跳由截断 Davies 估计呈指数衰减，单次大跳跨越距离 $|x - y|$ 贡献密度 $t|x - y|^{-d-\alpha}$，结合非局部 Harnack 链即得 (9.11)。 $\blacksquare$

## 9.3 奇异 SPDE、Wick 重正化与正则性结构

### 9.3.1 抛物标度、负阶分布空间与局部亚临界性

在 ${\mathbb{R}} \times {\mathbb{R}}^d$ 上引入**抛物标度**（parabolic scaling）$\mathfrak{s} \coloneqq (2, 1, \dots, 1)$，其**有效抛物维数**为 $|\mathfrak{s}| \coloneqq d + 2$，抛物拟距离 $\|z\|_{\mathfrak{s}} \coloneqq |t|^{1/2} + |x|$（$z = (t, x)$）。对 $\phi \in \mathcal{B}_r$（支集在单位抛物球内且 $\|\phi\|_{C^r} \le 1$），定义局域测试函数 $\phi_z^\lambda(s, y) \coloneqq \lambda^{-|\mathfrak{s}|}\phi(\lambda^{-2}(s - t), \lambda^{-1}(y - x))$。对 $\alpha > 0$，称 $\eta \in {\mathcal{S}}'$ 属**负阶抛物 Hölder–Besov 空间** $\mathcal{C}^{-\alpha}$，若取整数 $r > \alpha$ 后对每个紧集 $K$ 有 $|\eta(\phi_z^\lambda)| \le C \lambda^{-\alpha}$（$\forall z \in K,\, \phi \in \mathcal{B}_r,\, \lambda \in (0, 1]$，局域等价于 $B^{-\alpha}_{\infty,\infty}$）。经典调和分析中的分布乘法障碍断言：$(f, g) \mapsto fg$ 连续延拓至 $\mathcal{C}^\alpha \times \mathcal{C}^\beta \to \mathcal D'$ 当且仅当 $\alpha + \beta > 0$。

> [!IMPORTANT] 命题 9.12（随机热方程正则性标度与半线性 SPDE 亚临界性）
> 1. **白噪声与线性随机热方程**：${\mathbb{R}} \times {\mathbb{T}}^d$ 上时空白噪声 $\xi$ 对任意 $\kappa > 0$ 几乎必然满足 $\xi \in \mathcal{C}^{-(d+2)/2 - \kappa}$。线性随机热方程 $(\partial_t - \Delta + m^2)\Psi = \xi$（$m > 0$）经抛物 Schauder 提升 $2$ 阶，平稳解满足 $\Psi \in \mathcal{C}^{1 - d/2 - \kappa}$：故 $d = 1$ 时连续（空间 $C^{1/2-}$），$d = 2$ 时为分布 $\mathcal{C}^{0-}$，$d = 3$ 时为分布 $\mathcal{C}^{-1/2-}$。
> 2. **局部亚临界性**：对 $(\partial_t - \Delta)u = F(u, \nabla u) + \xi$，作微观缩放 $u_\lambda(t, x) \coloneqq \lambda^{-\alpha} u(\lambda^2 t, \lambda x)$（取 $\alpha = 1 - d/2$ 保持线性算子与噪声 $\xi_\lambda(t,x) \coloneqq \lambda^{(d+2)/2}\xi(\lambda^2 t, \lambda x) \stackrel{d}{=} \xi$ 同步不变）。若非线性项系数随 $\lambda \downarrow 0$ 带正幂次 $\lambda^\delta$（$\delta > 0$，等价于树展开齐次度严格递增），称方程**局部亚临界**（locally subcritical）。具体地：动态 $\Phi^4_d$（$-\Phi^3 + \xi$）的盈余 $\delta_{\Phi^4_d} = 4 - d$（$d = 2, 3$ 亚临界，$d = 4$ 临界）；$d$ 维 KPZ（$|\nabla h|^2 + \xi$）的盈余 $\delta_{\mathrm{KPZ}_d} = 1 - d/2$（$d = 1$ 亚临界，$d = 2$ 临界，见习题 9.5）。

**证明.** (1) 由白噪声等距，$\mathbb{E}[\langle \xi, \phi_z^\lambda\rangle^2] = \|\phi_z^\lambda\|_{L^2}^2 \lesssim \lambda^{-(d+2)}$；由高斯矩等价性，$\mathbb{E}[|\langle \xi, \phi_z^\lambda\rangle|^{2p}] \le C_p \lambda^{-p(d+2)}$。在紧集二进抛物格点上取充分大 $p$ 作并界估计，立得 $\xi \in \mathcal{C}^{-(d+2)/2 - \kappa}$ a.s.。热核齐次度为 $-d = 2 - |\mathfrak{s}|$，抛物 Schauder 估计提升 $2$ 阶即得 $\Psi \in \mathcal{C}^{1 - d/2 - \kappa}$。

  (2) 将 $\Phi(\lambda^2 t, \lambda x) = \lambda^\alpha \Phi_\lambda(t, x)$（$\alpha = 1 - d/2$）代入动态 $\Phi^4_d$ 方程并同乘 $\lambda^{2-\alpha}$：

$$
(\partial_t - \Delta)\Phi_\lambda = -\lambda^{2 - \alpha + 3\alpha}\Phi_\lambda^3 + \xi_\lambda = -\lambda^{4 - d}\Phi_\lambda^3 + \xi_\lambda.
$$

  当 $\lambda \downarrow 0$ 时非线性项趋弱当且仅当 $4 - d > 0$（等价于对充分小的 $\kappa>0$，树齐次度增量 $|\mathcal{I}(\Xi)^3| - |\Xi| = 4 - d-2\kappa > 0$）。KPZ 情形留作习题 9.5。 $\blacksquare$

### 9.3.2 Da Prato–Debussche 技巧与二维 $\Phi^4_2$ Wick 重正化

> [!IMPORTANT] 定理 9.13（Da Prato–Debussche 技巧与二维 $\Phi^4_2$ 局部适定性）
> 在二维环面 ${\mathbb{T}}^2 = ({\mathbb{R}}/{\mathbb{Z}})^2$ 上，设 $\xi_N$ 为频率截断 $|k| \le N$ 的时空白噪声，$(\partial_t - \Delta + 1)\Psi_N = \xi_N$ 为线性平稳解，记逐点发散方差 $C_N \coloneqq \mathbb{E}[\Psi_N(t, x)^2] = \Theta(\ln N)$ 与 **Wick 幂** ${:\!\Psi_N^2\!:} \coloneqq \Psi_N^2 - C_N$、${:\!\Psi_N^3\!:} \coloneqq \Psi_N^3 - 3 C_N \Psi_N$。考察带抵消项的截断方程
>
> $$
> (\partial_t - \Delta + 1) u_N = -\bigl(u_N^3 - 3 C_N u_N\bigr) + \xi_N, \qquad u_N(0) = \Psi_N(0) + v_0. \tag{9.12}
> $$
>
>   则：(1) 对任意 $\kappa > 0$ 与 $p \ge 1$，$(\Psi_N, {:\!\Psi_N^2\!:}, {:\!\Psi_N^3\!:})$ 在 $C([0, T]; \mathcal{C}^{-\kappa}({\mathbb{T}}^2))^3$ 中依 $L^p(\Omega)$ 收敛于截断无关极限 $(\Psi, {:\!\Psi^2\!:}, {:\!\Psi^3\!:})$；(2) 作余项分解 $u_N = \Psi_N + v_N$，则 $v_N$ 满足无发散常数的余项方程
>
> $$
> (\partial_t - \Delta + 1) v_N = -v_N^3 - 3\Psi_N v_N^2 - 3\,{:\!\Psi_N^2\!:}\,v_N - {:\!\Psi_N^3\!:}, \tag{9.13}
> $$
>
>   且对 $v_0$ 属于光滑函数在 $\mathcal{C}^\beta({\mathbb{T}}^2)$ 中的闭包（$\beta \in (\kappa, 2-\kappa)$），存在随机局部时间 $T^* > 0$ 使 $v_N \to v$ 在 $C([0, T^*); \mathcal{C}^\beta({\mathbb{T}}^2))$ 中依概率收敛于极限方程的唯一温和解，从而 $u \coloneqq \Psi + v$ 给出 $\Phi^4_2$ 的唯一局部重正化解。

**证明.** **第一步（代数抵消）**：代入 $u_N = \Psi_N + v_N$ 并展开：

$$
(\Psi_N + v_N)^3 - 3 C_N(\Psi_N + v_N) = v_N^3 + 3\Psi_N v_N^2 + 3(\Psi_N^2 - C_N) v_N + (\Psi_N^3 - 3 C_N \Psi_N),
$$

  全部 $C_N$ 精确吸收进 Wick 幂，立得 (9.13)。

  **第二步（Wiener 混沌收敛）**：由高斯 Isserlis–Wick 收缩公式，$\mathbb{E}[{:\!\Psi_N^m(t, x)\!:}\,{:\!\Psi_N^m(t, y)\!:}] = m!\,G_N(x - y)^m$（$m = 1, 2, 3$），其中等时协方差核 $G_N(x) = \sum_{|k| \le N} \frac{e^{2\pi i k \cdot x}}{2(4\pi^2|k|^2 + 1)}$ 在二维仅具对数奇点 $|G(x)| \lesssim 1 + \ln_+ |x|^{-1}$（方差对数发散见习题 9.4）。由于 $(\ln_+ |x|^{-1})^m \in L^1_{\mathrm{loc}}({\mathbb{R}}^2)$ 对一切 $m \ge 1$ 成立，在 Littlewood–Paley 频带上估 $L^2(\Omega)$ 范数并应用有限阶 Wiener 混沌的 Nelson 超压缩矩等价性，证得 $\{:\!\Psi_N^m\!:\}$ 在 $C([0, T]; \mathcal{C}^{-\kappa}({\mathbb{T}}^2))$ 中 $L^p(\Omega)$ 收敛于唯一极限。

  **第三步（温和不动点）**：固定样本路径使 $\Theta \coloneqq \max_{m=1,2,3} \sup_{t \le 1} \|{:\!\Psi^m(t)\!:}\|_{\mathcal{C}^{-\kappa}} < \infty$，取 $0<\kappa<1$ 与 $\kappa<\beta<2-\kappa$。在上述闭包中由光滑逼近知 $S(t)v_0\to v_0$ 于 $\mathcal C^\beta$。因 $\beta - \kappa > 0$，分布乘积在 $\mathcal{C}^\beta \times \mathcal{C}^{-\kappa} \to \mathcal{C}^{-\kappa}$ 连续，故 (9.13) 右端 $F(v)$ 局部 Lipschitz 映 $\mathcal{C}^\beta$ 入 $\mathcal{C}^{-\kappa}$。借热半群 $S(t) = e^{t(\Delta - 1)}$ 的 Schauder 界 $\|S(t)f\|_{\mathcal{C}^\beta} \lesssim t^{-(\beta+\kappa)/2}\|f\|_{\mathcal{C}^{-\kappa}}$（$\frac{\beta+\kappa}{2} < 1$ 可积），Duhamel 算子 $(\mathcal{M}v)(t) \coloneqq S(t)v_0 + \int_0^t S(t - s)F(v(s))\,\mathrm{d} s$ 在小随机时间 $T^* > 0$ 上成为 $C([0, T^*]; \mathcal{C}^\beta)$ 闭球上的压缩映射，交付唯一温和解 $v$ 且关于数据连续，故 $v_N \to v$ 依概率收敛。 $\blacksquare$

#### 例 9.14（二维 $\Phi^4_2$ 与三维 $\Phi^4_3$ 的正则性鸿沟）

  对比 $d = 2$ 与 $d = 3$ 即可看清为何一次余项分解在三维失效：在 $d = 3$ 时，$\Psi \in \mathcal{C}^{-1/2-}$，在时空抛物标度下有 ${:\!\Psi^2\!:} \in \mathcal{C}^{-1-}$、${:\!\Psi^3\!:} \in \mathcal{C}^{-3/2-}$。若沿用 $u = \Psi + v$，右端最奇异项 $-{:\!\Psi^3\!:}$ 经热核提升 $2$ 阶后，余项正则性至多为 $v \in \mathcal{C}^{1/2-}$；此时乘积 ${:\!\Psi^2\!:}\,v$ 属于 $\mathcal{C}^{-1-} \times \mathcal{C}^{1/2-}$，正则性之和为 $-\frac{1}{2} < 0$，再次撞上分布乘法障碍。必须把局域 Taylor 展开从光滑多项式扩充为含噪声迭代树的抽象模型空间。

### 9.3.3 正则性结构、重构定理与三维 $\Phi^4_3$ 模型重正化

> [!NOTE] 定义 9.15（正则性结构、模型与模型化分布）
> 1. **正则性结构**（regularity structure）是三元组 $\mathcal{T} = (A, T, G)$：指标集 $A \subset {\mathbb{R}}$ 下有界无聚点；模型空间 $T = \bigoplus_{\alpha \in A} T_\alpha$ 为 $A$-分次空间（各 $T_\alpha$ 为配范数 $\|\cdot\|_\alpha$ 的 Banach 空间，常含 $0 \in A,\, T_0 = {\mathbb{R}}\mathbf{1}$）；结构群 $G \subset \mathcal{L}(T)$ 为连续线性自同构群，满足下三角重展开律 $\Gamma\tau - \tau \in \bigoplus_{\beta < \alpha} T_\beta$（$\forall \Gamma \in G,\, \tau \in T_\alpha$）。
> 2. $\mathcal{T}$ 在带缩放 $\mathfrak{s}$ 的 ${\mathbb{R}}^n$ 上的**模型**（model）为映射对 $(\Pi, \Gamma)$，满足 $\Pi_x \in \mathcal{L}(T, {\mathcal{S}}'({\mathbb{R}}^n))$、$\Gamma_{xy} \in G$、代数律 $\Gamma_{xy}\Gamma_{yz} = \Gamma_{xz}$ 与 $\Pi_x\Gamma_{xy} = \Pi_y$，且对任意紧集 $K$、$\gamma > 0$ 与整数 $r > |\inf A|$ 存在 $C > 0$ 使（$\forall \phi \in \mathcal{B}_r,\, \lambda \in (0, 1],\, x, y \in K,\, \tau \in T_\alpha,\, \alpha \le \gamma,\, \beta < \alpha$）：
>
> $$
> \bigl|(\Pi_x\tau)(\phi_x^\lambda)\bigr| \le C \lambda^\alpha \|\tau\|_\alpha, \qquad
>       \|\Gamma_{xy}\tau\|_\beta \le C \|x - y\|_{\mathfrak{s}}^{\alpha - \beta} \|\tau\|_\alpha. \tag{9.14}
> $$
> 3. 给定模型 $(\Pi, \Gamma)$ 与 $\gamma > 0$，**模型化分布空间** $\mathcal{D}^\gamma = \mathcal{D}^\gamma(\mathcal{T}, \Gamma)$ 由全体映射 $f : {\mathbb{R}}^n \to \bigoplus_{\alpha < \gamma} T_\alpha$ 构成，满足对每个紧集 $K$ 与 $\alpha < \gamma$ 存在 $C > 0$ 使
>
> $$
> \|f(x) - \Gamma_{xy} f(y)\|_\alpha \le C \|x - y\|_{\mathfrak{s}}^{\gamma - \alpha}, \qquad \forall x, y \in K. \tag{9.15}
> $$

经典多项式空间 $T = {\mathbb{R}}[X_1,\dots,X_n]$ 配 $\Gamma_h X^k = (X - h)^k$ 还原标准 Hölder 空间 $C^\gamma$（$\gamma \notin {\mathbb{N}}$）；第 3 章受控粗糙路径对应 $A = \{\alpha-1, 2\alpha-1, 0, \alpha\}$ 的结构。将抽象系数 $f \in \mathcal{D}^\gamma$ 粘合为具体广义函数（分布）的核心定理如下。

> [!IMPORTANT] 定理 9.16（重构定理（Reconstruction Theorem））
> 设 $\mathcal{T} = (A, T, G)$ 为正则性结构，$(\Pi, \Gamma)$ 为其模型且 $\gamma > 0$。则存在唯一连续线性算子 $\mathcal{R} : \mathcal{D}^\gamma \to \mathcal{D}'({\mathbb{R}}^n)$（**重构算子**），使对紧集 $K$、$x \in K$、$\phi \in \mathcal{B}_r$（$r > |\inf A|$）与 $\lambda \in (0, 1]$ 局部一致成立
>
> $$
> \bigl|(\mathcal{R}f - \Pi_x f(x))(\phi_x^\lambda)\bigr| \lesssim \lambda^\gamma. \tag{9.16}
> $$
>
>   特别地，若所有 $\Pi_x \tau$ 均连续，则 $\mathcal{R}f$ 亦连续且 $(\mathcal{R}f)(x) = (\Pi_x f(x))(x)$。

**证明.** 以欧氏缩放（$|\mathfrak{s}| = n$）给出完整小波证明（抛物缩放仅换用抛物二进格点，论证平行）。取阶数 $r > |\inf A|$ 的紧支 $C^r$ 正交 Daubechies 尺度函数 $\varphi$，满足整平移正交性 $\langle\varphi(\cdot), \varphi(\cdot - k)\rangle = \delta_{k,0}$、细化方程 $2^{-n/2}\varphi(x/2) = \sum_k a_k \varphi(x - k)$（有限和），且伴随有限母小波集 $\Phi$ 对次数不超过 $r$ 的多项式具消失矩 $\int \widehat{\varphi}(x) P(x)\,\mathrm{d} x = 0$。记 $\Lambda_m \coloneqq 2^{-m}{\mathbb{Z}}^n$、$\varphi_x^m(y) \coloneqq 2^{mn/2}\varphi(2^m(y - x))$、$V_m \coloneqq \mathrm{span}\{\varphi_x^m : x \in \Lambda_m\}$ 及正交补 $\widehat{V}_{m+1} \coloneqq \mathrm{span}\{\widehat{\varphi}_x^m : x \in \Lambda_m,\, \widehat{\varphi} \in \Phi\}$。

  **第一步（多尺度逼近）**：令 $(\mathcal{R}_m f)(y) \coloneqq \sum_{x \in \Lambda_m} (\Pi_x f(x))(\varphi_x^m)\,\varphi_x^m(y) \in V_m$，拆差分 $\mathcal{R}_{m+1}f - \mathcal{R}_m f = \delta\mathcal{R}_m f + \widehat{\delta}\mathcal{R}_m f \in V_m \oplus \widehat{V}_{m+1}$。利用细化方程（$a_k^m \coloneqq a_{2^{m+1} k}$）与 $\Pi_x = \Pi_{x+k}\Gamma_{x+k,x}$：

$$
\langle \delta\mathcal{R}_m f, \varphi_x^m \rangle
    = \sum_{k \in \Lambda_{m+1}} a_k^m \Bigl(\Pi_{x+k}\bigl(f(x+k) - \Gamma_{x+k,x} f(x)\bigr)\Bigr)(\varphi_{x+k}^{m+1}).
$$

  求和仅有限项且 $|k| \lesssim 2^{-m}$；联立 (9.15) 与 (9.14)（含 $L^2/L^1$ 缩放比 $2^{-mn/2}$），齐次度 $\alpha$ 精确对消，得一致界

$$
\bigl|\langle \delta\mathcal{R}_m f, \varphi_x^m \rangle\bigr| \lesssim 2^{-\gamma m - mn/2}. \tag{9.17}
$$

  **第二步（$\mathcal{D}'$ 收敛）**：对紧支 $\psi \in C_c^r({\mathbb{R}}^n)$，因 $|\langle\varphi_x^m, \psi\rangle| \lesssim 2^{-mn/2}$ 且有效格点 $O(2^{mn})$ 个，由 (9.17) 得 $|\langle\delta\mathcal{R}_m f, \psi\rangle| \lesssim 2^{-\gamma m}$。在 $\widehat{V}_{m+1}$ 上，消失矩给 $|\langle\widehat{\varphi}_x^m, \psi\rangle| \lesssim 2^{-mn/2 - mr}$，模型界给 $|\langle\mathcal{R}_{m+1}f, \widehat{\varphi}_x^m\rangle| \lesssim 2^{-mn/2 - \alpha_0 m}$（$\alpha_0 \coloneqq \inf A$），故 $|\langle\widehat{\delta}\mathcal{R}_m f, \psi\rangle| \lesssim 2^{-(r + \alpha_0)m}$。由 $\gamma > 0$ 与 $r + \alpha_0 > 0$，两级数均几何收敛，故极限 $\mathcal{R}f \coloneqq \lim_{m\to\infty}\mathcal{R}_m f \in \mathcal{D}'({\mathbb{R}}^n)$ 存在。

  **第三步（局域界 (9.16) 与唯一性）**：记 $P_m\eta \coloneqq \sum_{y \in \Lambda_m} \eta(\varphi_y^m)\varphi_y^m$ 与 $\widehat{P}_m\eta \coloneqq \sum_{\widehat{\varphi}, z} \eta(\widehat{\varphi}_z^m)\widehat{\varphi}_z^m$。取 $2^{-m_0} \asymp \lambda$ 并伸缩展开

$$
\mathcal{R}f - \Pi_x f(x) = (\mathcal{R}_{m_0}f - P_{m_0}\Pi_x f(x)) + \sum_{m \ge m_0} (\widehat{\delta}\mathcal{R}_m f - \widehat{P}_m\Pi_x f(x)) + \sum_{m \ge m_0} \delta\mathcal{R}_m f.
$$

  作用 $\phi_x^\lambda$ 于三项：(a) 首项仅有限个满足 $|y - x| \lesssim \lambda$ 的格点，各给 $2^{m_0 n/2} \cdot 2^{-m_0 n/2 - \gamma m_0} \asymp \lambda^\gamma$；(b) 末项每层 $O(\lambda^n 2^{mn})$ 个格点配 (9.17) 与 $\lambda^{-n} 2^{-mn/2}$，求和得 $\sum_{m \ge m_0} 2^{-\gamma m} \lesssim \lambda^\gamma$；(c) 中间项借消失矩 $\lambda^{-n-r} 2^{-rm - mn/2}$ 与格点计数，化为 $\sum_{\alpha < \gamma}\lambda^{\gamma - \alpha - r}\sum_{m \ge m_0} 2^{-(\alpha + r)m} \lesssim \lambda^\gamma$，即证 (9.16)。若另存在 $\widetilde{\mathcal{R}}$ 满足同界，差分布 $\zeta$ 处处满足 $|\zeta(\phi_x^\lambda)| \lesssim \lambda^\gamma$（$\gamma > 0$），按尺度 $\lambda \downarrow 0$ 单位分解即证 $\zeta \equiv 0$。 $\blacksquare$

若正则性结构包含多项式扇区 $\overline{T}$ 与抽象积分 $\mathcal{I} : T_\alpha \to T_{\alpha+2}$，配与热核奇异部 $K$ 相容的**容许模型**（admissible model），在核满足所需消失矩、$\gamma+2$ 非整数且模型乘积与重展开相容时，可建立抽象 Schauder 算子 $\mathcal{K} : \mathcal{D}^\gamma \to \mathcal{D}^{\gamma+2}$（$\mathcal{R}\mathcal{K}f = K * \mathcal{R}f$）与模型乘积律 $\mathcal{D}^{\gamma_1}_{\alpha_1} \star \mathcal{D}^{\gamma_2}_{\alpha_2} \subseteq \mathcal{D}^{(\gamma_1+\alpha_2)\wedge(\gamma_2+\alpha_1)}_{\alpha_1+\alpha_2}$，进而求解三维动态 $\Phi^4_3$ 方程。

> [!IMPORTANT] 定理 9.17（三维动态 $\Phi^4_3$ 的模型重正化与局部适定性）
> 在三维环面 ${\mathbb{T}}^3$ 上，设 $\xi_\varepsilon \coloneqq \delta_\varepsilon * \xi$ 为抛物磨光白噪声（$\delta_\varepsilon(t, x) = \varepsilon^{-5}\varrho(\varepsilon^{-2}t, \varepsilon^{-1}x)$），考察磨光方程
>
> $$
> \partial_t \Phi_\varepsilon = \Delta \Phi_\varepsilon + C_\varepsilon \Phi_\varepsilon - \Phi_\varepsilon^3 + \xi_\varepsilon, \qquad \Phi_\varepsilon(0) = \Phi_0 \in \mathcal{C}^{-\beta}({\mathbb{T}}^3) \tag{9.18}
> $$
>
>   （$\beta < \frac{2}{3}$，$\varrho$ 为积分为 $1$ 的光滑紧支函数）。在由多项式、噪声符号 $\Xi$（$|\Xi| = -\frac{5}{2} - \kappa$）与 $\mathcal{I}$ 递归生成的树正则性结构 $\mathcal{T}_{\Phi^4_3}$ 上，存在二参数重正化群变换 $M_\varepsilon = \exp(-C_1^\varepsilon L_1 - C_2^\varepsilon L_2)$ 及发散常数 $C_1^\varepsilon = c_1 \varepsilon^{-1} + O(1)$、$C_2^\varepsilon = \tilde{c}\ln\varepsilon^{-1} + O(1)$、$C_\varepsilon \coloneqq 3 C_1^\varepsilon - 9 C_2^\varepsilon$（$\tilde{c}$ 普适、$c_1$ 依赖 $\varrho$），使得：(1) 重正化模型 $M_\varepsilon \iota\xi_\varepsilon$ 依概率收敛于与 $\varrho$ 无关的极限容许模型 $(\widehat{\Pi}, \widehat{\Gamma})$；(2) 经典解 $\Phi_\varepsilon$ 在随机局部时间上依概率收敛于与 $\varrho$ 无关的唯一分布过程 $\Phi$。对 $\max(\beta,1/2)<b<2/3$，可在 $C([0,T];\mathcal C^{-b})$ 中取此极限。离开初始时刻后，$\Phi$ 具有 $\mathcal{C}^{-1/2-\kappa}$ 正则性。

**证明要点.** 核心是解映射的三步分解 $(\Phi_0, \xi_\varepsilon) \mapsto (\Phi_0, M_\varepsilon \iota\xi_\varepsilon) \mapsto \Phi \in \mathcal{D}^\gamma \mapsto \Phi_\varepsilon = \mathcal{R}^{M_\varepsilon\iota\xi_\varepsilon}\Phi$。(1) **确定性连续不动点**：将热核拆为奇异核 $K$ 与光滑核 $\widehat{K}$，抽象方程 $\Phi = \mathcal{K}(\Xi - \Phi^3) + \widehat{\mathcal{K}}(\Xi - \Phi^3) + G\Phi_0$ 因亚临界性（命题 9.12）在齐次度小于 $1$ 处仅有有限个树符号（如 $\mathcal{I}(\Xi)$ 阶 $-\frac{1}{2}-$、$\mathcal{I}(\Xi)^2$ 阶 $-1-$、$\mathcal{I}(\Xi)^3$ 阶 $-\frac{3}{2}-$、$\mathcal{I}(\mathcal{I}(\Xi)^3)\mathcal{I}(\Xi)^2$ 阶 $-\frac{1}{2}-$）。取充分小的 $\kappa>0$ 及 $1+2\kappa<\gamma<2$，在初始时刻使用带权模型化分布空间，由抽象 Schauder 估计与定理 9.16，后两步对模型局部 Lipschitz 连续。(2) **BPHZ 重正化群与修正方程**：定义 $L_1 : \mathcal{I}(\Xi)^2 \mapsto \mathbf{1}$（并延拓为 $\mathcal{I}(\Xi)^3 \mapsto 3\mathcal{I}(\Xi)$）与 $L_2 : \mathcal{I}(\mathcal{I}(\Xi)^2)\mathcal{I}(\Xi)^2 \mapsto \mathbf{1}$（并延拓为 $\mathcal{I}(\mathcal{I}(\Xi)^3)\mathcal{I}(\Xi)^2 \mapsto 3\mathcal{I}(\Xi)$）。将 $\Phi \in \mathcal{D}^\gamma$ 展开至齐次度 $1+2\kappa$，直接计算模正齐次项有 $M_\varepsilon(\Xi - \Phi^3) = \Xi - (M_\varepsilon\Phi)^3 + (3 C_1^\varepsilon - 9 C_2^\varepsilon) M_\varepsilon\Phi$，故重构解严格满足 (9.18)。(3) **Wiener 混沌抵消**：在有效维数 $5$ 中，$|K(z)| \lesssim |z|_{\mathfrak{s}}^{-3}$，一阶 Wick 收缩 $C_1^\varepsilon = \int K_\varepsilon(z)^2\,\mathrm{d} z$ 被积阶为 $-6$，呈线性发散 $c_1\varepsilon^{-1}$；两点协方差 $Q_\varepsilon = K_\varepsilon * \widetilde{K}_\varepsilon$（$\widetilde{K}_\varepsilon(z)\coloneqq K_\varepsilon(-z)$）奇异阶为 $-1$，故 $C_2^\varepsilon = 2\int K(z)Q_\varepsilon(z)^2\,\mathrm{d} z$ 被积阶为 $-5$，呈对数发散 $\tilde{c}\ln\varepsilon^{-1}$（与卷八第 14 章 BPHZ 森林减除法同构）。抵消后有限个负齐次度树在混沌中全部收敛，交付与 $\varrho$ 无关的唯一极限 $\Phi$。 $\blacksquare$

> **注 9.18（仿控制微积分的平行 Fourier 视角）**：
  与实空间局域展开的正则性结构并行，**仿控制微积分**（paracontrolled calculus）借助 Littlewood–Paley 分解与 Bony 仿积 $fg = f \prec g + f \circ g + f \succ g$ 将全部奇性归入共振项 $f \circ g$。在 $\Phi^4_3$ 中先从 $u-\Psi$ 中扣除 $-\mathcal{I}({:\!\Psi^3\!:})$，再令余项满足 $v = v' \prec \mathcal{I}({:\!\Psi^2\!:}) + v^\sharp$（$v^\sharp \in \mathcal{C}^{1+}$），在 $0<\alpha<1$、$\beta+\gamma<0<\alpha+\beta+\gamma$ 下，借交换子引理 $(f \prec g) \circ h - f(g \circ h) \in \mathcal{C}^{\alpha+\beta+\gamma}$ 将病态乘积 $v \circ {:\!\Psi^2\!:}$ 化归为纯概率对象 $\mathcal{I}({:\!\Psi^2\!:}) \circ {:\!\Psi^2\!:}$ 的对数重正化，在周期 Fourier 框架下得到等价的局部适定性理论。

> [!WARNING] 跳跃补偿缺失与奇异 SPDE 朴素离散的双重陷阱
> 1. **小跳补偿与半鞅公式**：当 $\int_{|x|<1}|x|\,\nu(\mathrm{d} x)=\infty$ 时，小跳和几乎必然不绝对收敛。对称 $\alpha$-稳定过程（$1\le\alpha<2$）按 $|x|\ge\varepsilon$ 截断时，补偿积分由对称性恰为零，故这种截断下的跳跃和仍收敛。对一般非对称测度，省略补偿则可能导致发散。对一般 $u \in \mathcal{F}\setminus D(L)$（如例 9.10(b)），误套经典 Itô 有限变差漂移展开亦会失效。
> 2. **朴素离散奇异 SPDE 导致宏观平凡化**：在二维直接离散未重正化的 $\partial_t u_N = (\Delta_N - m^2) u_N - \lambda u_N^3 + \sqrt{2}\,\xi_N$ 时，高频涨落诱导的有效质量 $m^2 + 3\lambda C_N$ 随网格加密呈 $\Theta(\ln N)$ 发散，导致宏观低频模态塌缩为零解而非收敛至非平凡场。只有显式补入发散 Wick 反项 $+3\lambda C_N u_N$，才能消除网格依赖。

## 9.4 数值实验：稳定跳跃涨落与二维 $\Phi^4_2$ Wick 重正化

本节以纯 Python（NumPy，固定随机种子）完成两项对照实验：(1) 用 Chambers–Mallows–Stuck（CMS）算法模拟 $\alpha \in \{1.0, 1.5, 2.0\}$ 的对称 $\alpha$-稳定过程，核对 $1/\alpha$-自相似标度并对比重尾概率与越过障碍 $a = 1$ 的过冲幅度；(2) 在环面 $[0, 2\pi)^d$ 上对噪声 $\sqrt{2}\,\xi$ 比较 1D 随机热方程方差收敛与 2D 高斯自由场截断方差 $C_N \sim \frac{1}{2\pi}\ln N$ 发散，并在 $N \in \{8, 16, 32\}$ 格点上并行演化未重正化与 Wick 重正化的二维 $\Phi^4_2$ Langevin 方程，验证 $+3\lambda C_N u_N$ 对消除网格依赖的决定作用。

### Python / NumPy：稳定 Lévy 涨落与二维 $\Phi^4_2$ Wick 重正化验证

```python
import numpy as np

rng = np.random.default_rng(909)

# 1. CMS 算法模拟对称 alpha-稳定 Levy 过程 (alpha=1.0, 1.5, 2.0)
def sample_sym_stable(rng, alpha, size):
    if abs(alpha - 2.0) < 1e-12:
        return rng.normal(0.0, np.sqrt(2.0), size=size)
    U = rng.uniform(-0.5 * np.pi, 0.5 * np.pi, size=size)
    if abs(alpha - 1.0) < 1e-12:
        return np.tan(U)
    W = rng.exponential(1.0, size=size)
    a1 = np.sin(alpha * U) / (np.cos(U) ** (1.0 / alpha))
    a2 = (np.cos((1.0 - alpha) * U) / W) ** ((1.0 - alpha) / alpha)
    return a1 * a2

M_p, N_st = 2500, 240
dt = 1.0 / N_st
for alpha in (1.0, 1.5, 2.0):
    inc = (dt ** (1.0 / alpha)) * sample_sym_stable(
        rng, alpha, (M_p, N_st)
    )
    X = np.cumsum(inc, axis=1)
    q1 = float(np.quantile(np.abs(X[:, -1]), 0.75))
    q2 = float(np.quantile(
        np.abs(X[:, N_st // 3 - 1]) * (3.0 ** (1.0 / alpha)), 0.75
    ))
    p_tail = float(np.mean(np.abs(X[:, -1]) > 6.0))
    hit = np.any(X >= 1.0, axis=1)
    idx = np.argmax(X >= 1.0, axis=1)
    over = X[hit, idx[hit]] - 1.0
    assert abs(q1 - q2) / q1 < 0.08
    print(f"alpha={alpha:.1f}: q75={q1:.3f} (sc={q2:.3f}) "
          f"P>6={p_tail:.4f} over={np.median(over):.3f}")

# 2. 1D SHE 方差收敛 vs 2D GFF 对数发散 $C_N \sim \ln N/(2\pi)$
m2, L = 2.0, 2.0 * np.pi
ex_1d = 0.5 / (np.sqrt(m2) * np.tanh(np.pi * np.sqrt(m2)))
for K in (16, 32, 64):
    ks = np.arange(-K, K + 1)
    v1d = float(np.sum(1.0 / (ks ** 2 + m2)) / L)
    assert abs(v1d - ex_1d) < 0.03
    print(f"1D SHE K={K:2d}: var={v1d:.6f} (ex={ex_1d:.6f})")

ns_cn = np.array([8, 16, 32, 64, 128], dtype=float)
cns = []
for N in (8, 16, 32, 64, 128):
    dx, f = L / N, np.fft.fftfreq(N) * N
    kx, ky = np.meshgrid(f, f, indexing="ij")
    s2 = np.sin(np.pi * kx / N) ** 2 + np.sin(np.pi * ky / N) ** 2
    cns.append(float(np.sum(1.0 / ((4.0 / dx ** 2) * s2 + m2)) / L ** 2))
slope = float(np.polyfit(np.log(ns_cn), cns, 1)[0])
assert abs(slope - 1.0 / (2.0 * np.pi)) < 0.015
print(f"2D GFF slope={slope:.4f} (th={1.0/(2.0*np.pi):.4f})")

# 3. 2D Phi4 Langevin: 未重正化 (raw) vs Wick 重正化 (wick)
lam, M_e, dt_s, steps_s = 3.0, 64, 0.012, 200
raw_v0s, wick_v0s = [], []
for N in (8, 16, 32):
    dx = L / N
    fx, fy = np.fft.fftfreq(N) * N, np.fft.rfftfreq(N) * N
    kx, ky = np.meshgrid(fx, fy, indexing="ij")
    s2 = np.sin(np.pi * kx / N) ** 2 + np.sin(np.pi * ky / N) ** 2
    eig = (4.0 / dx ** 2) * s2 + m2
    kxf, kyf = np.meshgrid(fx, fx, indexing="ij")
    s2f = np.sin(np.pi * kxf / N) ** 2 + np.sin(np.pi * kyf / N) ** 2
    CN = float(np.sum(1.0 / ((4.0 / dx ** 2) * s2f + m2)) / L ** 2)
    dec, phi1 = np.exp(-eig * dt_s), (1.0 - np.exp(-eig * dt_s)) / eig
    n_amp = np.sqrt((1.0 - dec ** 2) / eig) / dx
    out = {}
    for tag, cw in (("raw", 0.0), ("wick", CN)):
        u, v0_acc = np.zeros((M_e, N, N)), []
        for s in range(steps_s):
            w_h = np.fft.rfft2(rng.normal(size=(M_e, N, N)), norm="ortho")
            u_h = np.fft.rfft2(u, norm="ortho")
            nl_h = np.fft.rfft2(-lam * (u ** 3 - 3.0 * cw * u), norm="ortho")
            u = np.fft.irfft2(
                dec * u_h + phi1 * nl_h + n_amp * w_h, s=(N, N), norm="ortho"
            )
            if s >= steps_s // 2:
                v0_acc.append(float(np.mean((L * np.mean(u, axis=(1, 2))) ** 2)))
        out[tag] = float(np.mean(v0_acc))
    raw_v0s.append(out["raw"])
    wick_v0s.append(out["wick"])
    print(f"2D Phi4 N={N:2d}: C_N={CN:.4f} "
          f"raw={out['raw']:.4f} wick={out['wick']:.4f}")

assert raw_v0s[0] > raw_v0s[1] > raw_v0s[2]
assert max(wick_v0s) / min(wick_v0s) < 1.25
```

**实际运行输出与解读**：

```text
alpha=1.0: q75=2.436 (sc=2.381) P>6=0.1108 over=0.625
alpha=1.5: q75=1.721 (sc=1.707) P>6=0.0276 over=0.098
alpha=2.0: q75=1.626 (sc=1.626) P>6=0.0000 over=0.043
1D SHE K=16: var=0.334413 (ex=0.353651)
1D SHE K=32: var=0.343864 (ex=0.353651)
1D SHE K=64: var=0.348717 (ex=0.353651)
2D GFF slope=0.1673 (th=0.1592)
2D Phi4 N= 8: C_N=0.2352 raw=0.2874 wick=0.5388
2D Phi4 N=16: C_N=0.3587 raw=0.2267 wick=0.5976
2D Phi4 N=32: C_N=0.4759 raw=0.1778 wick=0.5823
```

实验清晰印证了本章核心机制：(1) 三类对称稳定过程在 $t=1$ 与按 $3^{1/\alpha}$ 重标度的 $t=1/3$ 处 $75\%$ 分位数误差均小于 $3\%$；随 $\alpha$ 减小，远尾概率 ${\mathbb{P}}(|X_1| > 6)$ 由布朗运动（$\alpha=2.0$）的 $0.0000$ 升至 Cauchy 过程（$\alpha=1.0$）的 $0.1108$，离散采样的越界中位过冲由 $0.043$ 升至 $0.625$（连续观察时布朗运动的过冲为零）；(2) 1D 随机热方程平稳方差迅速收敛至解析值 $\frac{1}{2\sqrt{2}}\coth(\pi\sqrt{2}) \approx 0.353651$，而 2D GFF 截断方差 $C_N$ 按 $\ln N$ 线性发散（斜率 $0.1673$ 贴近 $\frac{1}{2\pi} \approx 0.1592$）；(3) 在 2D $\Phi^4_2$ 演化中，随着 $N$ 从 $8$ 加密至 $32$，未重正化零模方差从 $0.2874$ 单调塌缩至 $0.1778$（降幅 $38\%$），而补入 $+3\lambda C_N u_N$ 后零模方差稳定在 $0.54$–$0.60$，在所测网格上显示出较弱的网格依赖。

> [!NOTE] 多维视角与跨卷贯通：跳跃分析、非局部能量与构造量子场
> 1. **算子谱与非局部 PDE 接口**：Dirichlet 型与 Beurling–Deny 分解直接调用卷三第 12 章自伴谱定理与卷三第 16 章 Hille–Yosida 半群，并将 Lévy 过程的 Fourier 乘子符号 $\psi(2\pi\xi)$（呼应卷三第 18 章拟微分算子）推广至一致椭圆散度算子与非局部跳跃算子，以 Aronson 高斯界与稳定重尾界贯通抛物 PDE 与热核几何。
> 2. **粗糙路径、高斯自由场与 KPZ 普适类**：正则性结构将第 3 章一维受控粗糙路径推广至高维非各向同性时空；2D GFF 对数方差发散与 Wick 幂直接衔接本卷第 13 章 GFF / Liouville 量子引力，一维 KPZ 重正化则与本卷第 14 章 KPZ 普适类相呼应。
> 3. **构造量子场论与 BPHZ 重正化**：动态 $\Phi^4_2/\Phi^4_3$ 方程正是欧氏标量场的 Parisi–Wu 随机量子化动力学；定理 9.17 中模型重正化群 $M_\varepsilon$ 的子树收缩与卷八第 14 章构造量子场论的 BPHZ 森林减除法同构。

## 本章习题

1. **9.1** **[基础]**  设 $(B_t)_{t \ge 0}$ 为标准一维布朗运动，$(\tau_t)_{t \ge 0}$ 为与 $B$ 独立的 $1/2$-稳定下属过程，其 Laplace 变换满足 $\mathbb{E}[e^{-\lambda \tau_t}] = e^{-t\sqrt{2\lambda}}$（$\lambda \ge 0$）。证明时间变换过程 $C_t \coloneqq B_{\tau_t}$ 为标准对称 Cauchy 过程（特征指数 $\psi(\theta) = -|\theta|$），并由此求出 $C_t$ 的概率密度及绝对矩 $\mathbb{E}[|C_1|^p] < \infty$ 成立的精确指数范围。
2. **9.2** **[基础]**  显式计算下列三类基础 Lévy 过程的 Lévy 测度 $\nu$、Lévy–Khintchine 指数 $\psi(\theta)$ 与对应方程 (9.1) 的三元组 $(b, \sigma^2, \nu)$，并逐一验证可积条件 (9.2) 与路径有限变差条件 $\int_{|x|<1}|x|\,\nu(\mathrm{d} x) < \infty$：(a) 速率 $\lambda > 0$ 的标准 Poisson 过程；(b) 速率 $\lambda > 0$、跳跃分布为 $\mu_Y$ 的复合 Poisson 过程；(c) 参数 $(\alpha, \beta)$（$\alpha, \beta > 0$）的 Gamma 过程（$X_t \sim \mathrm{Gamma}(\alpha t, \beta)$，密度为 $\frac{\beta^{\alpha t}}{\Gamma(\alpha t)} x^{\alpha t - 1} e^{-\beta x}\mathbf{1}_{x > 0}$）。
3. **9.3** **[进阶]**  设 $\alpha \in (0, 2)$，在 ${\mathbb{R}}^d$ 上以 Fourier 变换 $\widehat{u}(\xi) \coloneqq \int_{{\mathbb{R}}^d} e^{-i\xi\cdot x} u(x)\,\mathrm{d} x$ 定义分数阶 Laplace 算子 $\widehat{(-\Delta)^{\alpha/2} u}(\xi) = |\xi|^\alpha \widehat{u}(\xi)$。对任意 $u \in {\mathcal{S}}({\mathbb{R}}^d)$，结合 Plancherel 定理与 Schwinger 参数恒等式 $|z|^{-(d+\alpha)} = \Gamma(\frac{d+\alpha}{2})^{-1}\int_0^\infty t^{(d+\alpha)/2 - 1} e^{-t|z|^2}\,\mathrm{d} t$，严格证明其对应纯跳跃 Dirichlet 型

$$
\bigl\langle (-\Delta)^{\alpha/2} u,\, u \bigr\rangle_{L^2({\mathbb{R}}^d)}
    = \frac{c_{d,\alpha}}{2} \iint_{{\mathbb{R}}^d \times {\mathbb{R}}^d} \frac{\bigl|u(x) - u(y)\bigr|^2}{|x - y|^{d+\alpha}}\,\mathrm{d} x\,\mathrm{d} y,
$$

  并显式导出归一化常数 $c_{d,\alpha} = \frac{\alpha 2^{\alpha - 1}\Gamma((d+\alpha)/2)}{\pi^{d/2}\Gamma(1 - \alpha/2)}$。
4. **9.4** **[进阶]**  在二维环面 ${\mathbb{T}}^2 = ({\mathbb{R}}/{\mathbb{Z}})^2$ 上考虑带质量 $m > 0$ 的频率截断高斯自由场 $X_N(x) \coloneqq \sum_{k \in {\mathbb{Z}}^2,\, |k| \le N} (4\pi^2|k|^2 + m^2)^{-1/2}\,\xi_k e^{2\pi i k\cdot x}$，其中复标准高斯变量满足 $\xi_{-k} = \overline{\xi_k}$、$\mathbb{E}[\xi_k] = 0$ 与 $\mathbb{E}[\xi_k \overline{\xi_\ell}] = \delta_{k\ell}$。(a) 证明截断逐点方差满足渐近 $C_N \coloneqq \mathbb{E}[X_N(0)^2] = \frac{1}{2\pi}\ln N + O(1)$，说明 $X_N^2$ 当 $N \to \infty$ 时发散；(b) 定义 Wick 平方 ${:\!X_N^2(x)\!:} \coloneqq X_N(x)^2 - C_N$，借助 Isserlis–Wick 公式估计其 Fourier 系数均方值，证明 $\{:\!X_N^2\!:\}$ 对任意 $\varepsilon > 0$ 在 $L^2(\Omega; H^{-\varepsilon}({\mathbb{T}}^2))$ 中构成 Cauchy 列从而收敛于良定义随机分布。
5. **9.5** **[挑战]**  考察 $d$ 维空间上的 KPZ 方程 $\partial_t h = \Delta h + |\nabla h|^2 + \xi$（$\xi$ 为 $d+1$ 维时空白噪声）。(a) 在抛物标度 $\mathfrak{s} = (2, 1, \dots, 1)$ 下写出 $\xi$、线性解 $\Psi = (\partial_t - \Delta)^{-1}\xi$、梯度 $\nabla\Psi$ 与非线性项 $|\nabla\Psi|^2$ 的齐次度；(b) 同时从微观抛物缩放 $h_\lambda(t, x) = \lambda^{-\alpha} h(\lambda^2 t, \lambda x)$（$\lambda \downarrow 0$）与正则性结构树展开两个角度，严格证明 1D KPZ（$d = 1$）满足局部亚临界条件（盈余 $\delta = 1/2$）而 2D KPZ（$d = 2$）处于临界状态（$\delta = 0$，产生无穷多个相同非正齐次度符号）；(c) 写出 1D KPZ 方程右端按二元分叉次数列出的前四组负齐次度核心树符号及其齐次度。
6. **9.6** **[编程]**  编写自包含 Python 脚本，数值核验 $1/2$-稳定下属过程、一维布朗运动首达时与 Lévy 分布密度的一致性：(a) 用一般偏斜参数 $\beta = 1$ 的 CMS 算法抽取 $M = 80{,}000$ 个 $1/2$-稳定下属过程样本 $\tau_1$（尺度 $t = 1$），检验其经验分布函数与精确 Lévy 分布函数 $F_1(s) = 2(1 - \Phi(1/\sqrt{s}))$ 的 Kolmogorov–Smirnov 统计量，以及直方图与精确 Lévy 密度 $f_1(s) = (2\pi s^3)^{-1/2} e^{-1/(2s)}$ 在 $[0.1, 6.0]$ 上的 $L^1$ 误差；(b) 模拟 $15{,}000$ 条带步内布朗桥越界修正的一维标准布朗路径，计算首达水平 $t = 1$ 的首达时 $T_1 = \inf\{s > 0 : B_s \ge 1\}$ 并验证其分布与 $F_1(s)$ 一致；(c) 取独立标准正态 $Z$ 构造 $C = \sqrt{\tau_1}\,Z$，验证其与标准 Cauchy 分布一致。
