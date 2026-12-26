# 第 17 章 Strassen 张量渐近谱、通用点与连通性理论

> [!TIP] 以半环同态空间刻画张量渐近限制与矩阵乘法复杂度
> 本章开启全卷第六编（张量渐近谱 $\to$ 欧氏张量几何 $\to$ 算术张量几何）：矩阵乘法指数 $\omega$、图论中的 Shannon 零误差容量 $\Theta(G)$ 以及有限域加法组合中的 Cap Set 增长率，本质上都在追问同一个抽象问题——给定带加法与乘法的对象半环及归约预序，高次张量幂在渐近尺度下能被多少份“单位货币”合成，又能反过来提炼出多少份单位货币。Strassen 的渐近谱对偶理论将这一离散、高维且往往不可直接求解的渐近比较问题，整体对偶为一个紧 Hausdorff 空间 $\Delta(\mathcal{S})$（全体单调半环同态构成的谱空间）上的逐点函数极值问题，相当于预序半环上的 Hahn–Banach 与实代数 Positivstellensatz 对偶。在此框架下，本章依次展开三层结构：
>
> 1. 完整建立并证明 Strassen 渐近谱对偶定理，将张量秩/次秩、矩阵乘法、图强积与切片秩统一纳入预序半环语言；
> 2. 构造斜交/紧张量上的 Strassen 支撑泛函与适用于全体复张量的通用量子泛函，并揭示其与几何不变量理论（GIT）矩映射、Kempf–Ness 定理及量子边缘多面体的等价；
> 3. 刻画核心张量在渐近谱中的极值边界，并证明复张量渐近谱的道路连通性与可缩性定理，为第 18 章在渐近谱上引入欧氏凸几何与平均宽度定价奠定拓扑与代数基础。

## 17.1 预序半环与 Strassen 渐近谱对偶定理

为统一处理张量、图与连续函数等不同数学对象，我们首先抽离出只含加法、乘法、单位元与归约预序的代数框架。为记号简明，本节默认半环不含零元（若含零元 $0$ 且 $0\le a$ 对所有 $a$ 成立，以下公理施于非零元组成的子半环）。

> [!NOTE] 定义 17.1（Strassen 预序半环与渐近秩/次秩）
> 设 $(\mathcal{S}, +, \cdot, 1)$ 为含乘法单位元 $1$ 的交换半环（加法与乘法均结合、交换，乘法对加法分配；自然数集 ${\mathbb{N}}_{\ge 1}$ 通过 $n \mapsto 1 + \cdots + 1$ 映入 $\mathcal{S}$）。称 $\mathcal{S}$ 上的自反传递关系 $P = \{(a,b) \in \mathcal{S}^2 : a \le_P b\}$ 为 **Strassen 预序**（Strassen preorder），若对一切 $a,b,c,d \in \mathcal{S}$ 与 $m,n \in {\mathbb{N}}_{\ge 1}$ 满足：
>
> 1. **半环相容性**：$a \le_P b$ 且 $c \le_P d \implies a + c \le_P b + d$ 与 $ac \le_P bd$；
> 2. **自然数保序嵌入**：$m \le n$（在 ${\mathbb{N}}_{\ge 1}$ 中）$\iff m \le_P n$（在 $\mathcal{S}$ 中）；
> 3. **加性单调**：$a \le_P a + b$；
> 4. **强阿基米德性**：对任意 $a \in \mathcal{S}$，存在 $n \in {\mathbb{N}}_{\ge 1}$ 使 $1 \le_P a \le_P n$。
>
> 对任意 $a \in \mathcal{S}$，分别定义其 **秩**（rank）与 **次秩**（subrank）为
>
> $$
> \mathrm{R}_P(a) \coloneqq \min\{n \in {\mathbb{N}}_{\ge 1} : a \le_P n\},\qquad \mathrm{Q}_P(a) \coloneqq \max\{n \in {\mathbb{N}}_{\ge 1} : n \le_P a\},
> $$
>
> 并定义其 **渐近秩**（asymptotic rank）与 **渐近次秩**（asymptotic subrank）为
>
> $$
> \underset{\sim}{\mathrm{R}}_P(a) \coloneqq \lim_{n\to\infty} \mathrm{R}_P(a^n)^{1/n},\qquad \underset{\sim}{\mathrm{Q}}_P(a) \coloneqq \lim_{n\to\infty} \mathrm{Q}_P(a^n)^{1/n}.
> $$
>
> 进一步定义 $P$ 的 **渐近闭包**（asymptotic closure）$\widetilde{P}$ 为：记 $a \lesssim_P b$（即 $(a,b) \in \widetilde{P}$），当且仅当存在 $f : {\mathbb{N}}_{\ge 1} \to {\mathbb{N}}$ 满足 $f(n)/n \to 0$，使得对一切 $n \in {\mathbb{N}}_{\ge 1}$ 有 $a^n \le_P b^n \cdot 2^{f(n)}$（简记作 $a^n \le_P b^n \cdot 2^{o(n)}$）。若 $\widetilde{P} = P$，则称 $P$ 为 **闭 Strassen 预序**。

由公理 (1) 与 (4) 直接可得 $\mathrm{R}_P$ 次可加、次乘且满足 $1 \le \mathrm{Q}_P(a) \le \mathrm{R}_P(a) < \infty$，而 $\mathrm{Q}_P$ 超可加、超乘。因此 $\ln \mathrm{R}_P(a^n)$ 为次可加实数列、$-\ln \mathrm{Q}_P(a^n)$ 亦次可加，由 Fekete 引理知上述两个极限必定存在，且恰等于

$$
\underset{\sim}{\mathrm{R}}_P(a) = \inf_{n \ge 1} \mathrm{R}_P(a^n)^{1/n},\qquad \underset{\sim}{\mathrm{Q}}_P(a) = \sup_{n \ge 1} \mathrm{Q}_P(a^n)^{1/n}.
$$

> [!NOTE] 定义 17.2（渐近谱与有限谱投影）
> 设 $(\mathcal{S}, P)$ 为 Strassen 预序半环。定义其 **渐近谱**（asymptotic spectrum）$\Delta(\mathcal{S}, P)$（无歧义时简记为 $\Delta(\mathcal{S})$ 或 $\Delta$）为全体保序半环同态的集合：
>
> $$
> \Delta(\mathcal{S}, P) \coloneqq \Bigl\{\phi : \mathcal{S} \to {\mathbb{R}}_{\ge 1} \;\Big|\;
>     \begin{aligned}
>       &\phi(a+b) = \phi(a)+\phi(b),\ \phi(ab) = \phi(a)\phi(b),\\
>       &\phi(1)=1,\ \text{且}\ a \le_P b \implies \phi(a) \le \phi(b)
>     \end{aligned}
>   \Bigr\},
> $$
>
> 其元素称为 **谱点**（spectral point）。赋予 $\Delta(\mathcal{S}, P)$ 源自乘积空间 ${\mathbb{R}}_{\ge 1}^{\mathcal{S}}$ 的逐点收敛拓扑（即由全部求值映射 $\widehat{a} : \Delta \to {\mathbb{R}}_{\ge 1},\ \phi \mapsto \phi(a)$ 生成的最粗拓扑）。对有限元组 $a_1, \dots, a_m \in \mathcal{S}$，定义其有限维谱像为
>
> $$
> \Delta(a_1, \dots, a_m) \coloneqq \bigl\{(\phi(a_1), \dots, \phi(a_m)) : \phi \in \Delta(\mathcal{S}, P)\bigr\} \subseteq {\mathbb{R}}_{\ge 1}^m.
> $$

任何 $\phi \in \Delta(\mathcal{S}, P)$ 自动满足 $\phi(n) = n$（$n \in {\mathbb{N}}_{\ge 1}$），从而对 $a \le_P \mathrm{R}_P(a)$ 应用 $\phi$ 得 $1 \le \phi(a) \le \mathrm{R}_P(a)$；对 $a^n \le_P b^n \cdot 2^{o(n)}$ 取 $n$ 次方根令 $n \to \infty$ 得 $\phi(a) \le \phi(b)$，故每个谱点自动在渐近闭包 $\widetilde{P}$ 下单调。

> [!IMPORTANT] 引理 17.3（渐近谱的紧 Hausdorff 性）
> 在逐点收敛拓扑下，$\Delta(\mathcal{S}, P)$ 是紧 Hausdorff 空间；对任意 $a_1, \dots, a_m \in \mathcal{S}$，$\Delta(a_1, \dots, a_m)$ 是 ${\mathbb{R}}_{\ge 1}^m$ 中的紧子集。

**证明.** 对每个 $a \in \mathcal{S}$，区间 $K_a \coloneqq [1, \mathrm{R}_P(a)] \subset {\mathbb{R}}_{\ge 1}$ 紧致。由 Tychonoff 定理，乘积空间 $K \coloneqq \prod_{a\in\mathcal{S}} K_a$ 紧 Hausdorff。上述估计表明 $\Delta(\mathcal{S}, P) \subseteq K$。将定义 17.2 的四组条件写为闭集交：

$$
\begin{aligned}
Z_1 &= \bigcap_{a,b\in\mathcal{S}} \{\phi \in K : \widehat{a}(\phi) + \widehat{b}(\phi) - \widehat{a+b}(\phi) = 0\}, \\
  Z_2 &= \bigcap_{a,b\in\mathcal{S}} \{\phi \in K : \widehat{a}(\phi)\widehat{b}(\phi) - \widehat{ab}(\phi) = 0\}, \\
  Z_3 &= \bigcap_{(a,b)\in P} \{\phi \in K : \widehat{b}(\phi) - \widehat{a}(\phi) \ge 0\}, \qquad
  Z_4 = \{\phi \in K : \widehat{1}(\phi) = 1\}.
\end{aligned}
$$

因每个求值映射 $\widehat{a}$ 在乘积拓扑下连续，四者均为 $K$ 的闭子集，故 $\Delta(\mathcal{S}, P) = Z_1 \cap Z_2 \cap Z_3 \cap Z_4$ 紧 Hausdorff。若 $\phi \neq \psi$，则存在 $a$ 使 $\widehat{a}(\phi) \neq \widehat{a}(\psi)$，由 ${\mathbb{R}}$ 的 Hausdorff 性拉回即得不相交开邻域。最后，$\Delta(a_1,\dots,a_m)$ 是紧空间在连续映射 $(\widehat{a}_1,\dots,\widehat{a}_m)$ 下的像，故紧致。 $\blacksquare$

在证明对偶定理之前，称元素 $a \in \mathcal{S}$ 满足 **间隔条件**（gapped），若存在 $k \in {\mathbb{N}}_{\ge 1}$ 使 $2 \le_P a^k$，或者存在 $\phi \in \Delta(\mathcal{S}, P)$ 使 $\phi(a) = 1$。下文实例表明，张量半环与图半环中的全体元素均自动满足间隔条件。

> [!IMPORTANT] 定理 17.4（Strassen 渐近谱对偶定理）
> 设 $(\mathcal{S}, P)$ 为 Strassen 预序半环。则 $\Delta(\mathcal{S}, P)$ 非空，且对一切 $a, b \in \mathcal{S}$ 成立：
>
> 1. **渐近比较刻画**：$a \lesssim_P b \iff \forall \phi \in \Delta(\mathcal{S}, P),\ \phi(a) \le \phi(b)$；
> 2. **渐近秩对偶**：$\underset{\sim}{\mathrm{R}}_P(a) = \max_{\phi \in \Delta(\mathcal{S}, P)} \phi(a)$；
> 3. **渐近次秩对偶**：若 $a$ 满足间隔条件，则 $\underset{\sim}{\mathrm{Q}}_P(a) = \min_{\phi \in \Delta(\mathcal{S}, P)} \phi(a)$。

**证明.** 分四步完成完整证明。

*第一步：渐近闭包 $\widetilde{P}$ 的性质。*先验证 $\widetilde{P}$ 为闭 Strassen 预序。若 $a^n \le_P b^n 2^{f(n)}$（取单调不降 $f(n) = o(n)$），由二项式展开

$$
(a+c)^n = \sum_{i=0}^n \binom{n}{i} a^i c^{n-i}
  \le_P \sum_{i=0}^n \binom{n}{i} b^i 2^{f(i)} c^{n-i}
  \le_P (b+c)^n 2^{f(n)},
$$

故 $a+c \lesssim_P b+c$；其余半环公理直接验证即得。令 $c(n)$ 为使 $a^n\le_P b^n2^{c(n)}$ 的最小非负整数，则 $c$ 次可加。若 $a\lesssim_{\widetilde P} b$，即 $a^n\lesssim_P b^n2^{f(n)}$、$f(n)=o(n)$，则固定 $n$ 后 $c(nm)\le mf(n)+o(m)$。由 Fekete 引理，$\lim_j c(j)/j\le f(n)/n$，再令 $n\to\infty$ 得幂等性 $\widetilde{\widetilde P}=\widetilde P$。进一步，任意闭 Strassen 预序 $Q$ 必满足以下三条关键律：

- **乘消去律**：若 $ac \le_Q bc$，取 $N \in {\mathbb{N}}_{\ge 1}$ 使 $1 \le_Q c \le_Q N$，对任意 $n$ 递推得 $a^n \le_Q a^n c \le_Q b^n c \le_Q b^n N$，由 $Q$ 闭性即得 $a \le_Q b$；
- **加消去律**：若 $a+c \le_Q b+c$，先对 $k \in {\mathbb{N}}_{\ge 1}$ 归纳证得 $ka + c \le_Q kb + c$（由 $(k+1)a + c = a + (ka+c) \le_Q a + (kb+c) = kb + (a+c) \le_Q (k+1)b + c$）。再取 $m \in {\mathbb{N}}_{\ge 1}$ 使 $c \le_Q m \le_Q mb$，则对一切 $k \ge 1$ 有 $ka \le_Q ka + c \le_Q (k+m)b$。两边取 $n$ 次幂得

$$
k^n a^n \le_Q (k+m)^n b^n \le_Q \left\lceil\Bigl(1 + \frac{m}{k}\Bigr)^n\right\rceil k^n b^n.
$$

  由上述乘消去律消去公因子 $k^n$ 后取 $k = n^2$：当 $n \ge 2m$ 时 $(1 + m/n^2)^n \le e^{m/n} < 2$，从而 $a^n \le_Q 2b^n$，再由 $Q$ 的闭性即得 $a \le_Q b$；
- **间隔律**：若 $a \not\le_Q b$，则存在 $k \in {\mathbb{N}}_{\ge 1}$ 使 $ka \not\le_Q kb + 1$。否则对一切 $k \ge 1$ 均有 $ka \le_Q kb + 1 \le_Q (k+1)b$，与上一步完全相同地导出 $a \le_Q b$，矛盾。

*第二步：一步扩张引理与 Zorn 引理。*设 $Q$ 为闭 Strassen 预序且 $(a,b) \notin Q$。令

$$
Q' \coloneqq \bigl\{(x,y) \in \mathcal{S}^2 : x \le_Q y\ \text{或}\ \exists s \in \mathcal{S},\ x + sa \le_Q y + sb\bigr\}.
$$

易验 $Q'$ 含 $Q$、包含 $(b,a)$（取 $s=1$），且为半环预序（如对传递性，若 $x+sa \le_Q y+sb$ 且 $y+ta \le_Q z+tb$，两式相加后由 $Q$ 的加消去律消去 $y$ 得 $x+(s+t)a \le_Q z+(s+t)b$）。验证自然数保序嵌入：若 $m, n \in {\mathbb{N}}_{\ge 1}$ 且 $(m, n) \in Q'$，若 $m > n$ 则必有 $s \in \mathcal{S}$ 使 $m + sa \le_Q n + sb$，加消去 $n$ 得 $(m-n) + sa \le_Q sb$，从而 $sa \le_Q sb$，再由 $Q$ 的乘消去律得 $a \le_Q b$，矛盾。故 $Q'$ 是扩展 $Q$ 且含 $(b,a)$ 的 Strassen 预序。

现设 $(a, b) \notin \widetilde{P}$。由第一步间隔律，存在 $k \in {\mathbb{N}}_{\ge 1}$ 使 $(ka, kb+1) \notin \widetilde{P}$。对闭预序 $\widetilde{P}$ 与元对 $(ka, kb+1)$ 施用一步扩张引理，得到扩展 $\widetilde{P}$ 且包含 $(kb+1, ka)$ 的 Strassen 预序 $Q_0$。考察全体扩展 $Q_0$ 的 Strassen 预序族 $\mathcal{F}$（按包含关系偏序）：任意链之并显然仍满足定义 17.1 的四条公理，属于 $\mathcal{F}$。由 Zorn 引理，$\mathcal{F}$ 存在极大元 $Q$。因 $\widetilde{Q}$ 仍为扩展 $Q_0$ 的 Strassen 预序，极大性迫使 $Q = \widetilde{Q}$ 即 $Q$ 闭；同理若存在 $(u, v) \notin Q$ 且 $(v, u) \notin Q$，对闭预序 $Q$ 施用一步扩张将产生严格更大的 $Q' \in \mathcal{F}$，矛盾，故 $Q$ 必为全预序且满足 $kb+1 \le_Q ka$。

*第三步：全闭 Strassen 预序对应谱点。*设 $Q$ 为极大（从而任意两元可比较且闭的）Strassen 预序。对任意 $x \in \mathcal{S}$ 定义其分数秩

$$
\rho_Q(x) \coloneqq \inf\left\{\frac{m}{n} : m, n \in {\mathbb{N}}_{\ge 1},\ n x \le_Q m\right\} \in [1, \mathrm{R}_P(x)].
$$

因 $Q$ 为全预序，对任意有理数 $m/n$，要么 $nx \le_Q m$ 要么 $m \le_Q nx$，故 $\rho_Q(x) = \sup\{m/n : m \le_Q nx\}$。由此立得：若 $x \le_Q y$ 则 $\rho_Q(x) \le \rho_Q(y)$；对任意 $\varepsilon > 0$，取有理数 $r_1, s_1, r_2, s_2$ 逼近 $\rho_Q(x), \rho_Q(y)$ 满足 $r_1 \le \rho_Q(x) \le s_1$（$s_1 - r_1 < \varepsilon$）与 $r_2 \le \rho_Q(y) \le s_2$（$s_2 - r_2 < \varepsilon$），由半环相容性立得 $r_1 + r_2 \le \rho_Q(x+y) \le s_1 + s_2$ 与 $r_1 r_2 \le \rho_Q(xy) \le s_1 s_2$。令 $\varepsilon \to 0$ 即证 $\rho_Q \in \Delta(\mathcal{S}, P)$。对第二步所得 $Q$，由 $kb+1 \le_Q ka$ 应用 $\rho_Q$ 得 $k\rho_Q(b) + 1 \le k\rho_Q(a)$，故 $\rho_Q(a) > \rho_Q(b)$。此即证成 (1) 以及 $\Delta(\mathcal{S}, P) \neq \emptyset$。

*第四步：渐近秩与渐近次秩公式。*对 (2)：对任意 $\phi \in \Delta$ 与 $n \ge 1$，由 $a^n \le_P \mathrm{R}_P(a^n)$ 得 $\phi(a) \le \mathrm{R}_P(a^n)^{1/n} \to \underset{\sim}{\mathrm{R}}_P(a)$，故 $M \coloneqq \max_{\phi \in \Delta}\phi(a) \le \underset{\sim}{\mathrm{R}}_P(a)$（最大值由引理 17.3 紧性取到）。反之，对任意正整数 $t \ge 1$，取 $s \coloneqq \lfloor M^t \rfloor + 1 > M^t$，则对一切 $\phi \in \Delta$ 有 $\phi(a^t) = \phi(a)^t \le M^t < s = \phi(s)$。由 (1) 知 $a^t \lesssim_P s$，即 $a^{tn} \le_P s^n 2^{o(n)}$，故 $\mathrm{R}_P(a^{tn}) \le s^n 2^{o(n)}$；取 $tn$ 次根令 $n \to \infty$ 得 $\underset{\sim}{\mathrm{R}}_P(a) \le s^{1/t}$，再令 $t \to \infty$ 得 $\underset{\sim}{\mathrm{R}}_P(a) \le M$，证得 (2)。

对 (3)：同样有 $\underset{\sim}{\mathrm{Q}}_P(a) \le m_0 \coloneqq \min_{\phi\in\Delta}\phi(a)$。反之，若存在 $\phi \in \Delta$ 使 $\phi(a)=1$，则 $m_0 = 1 \le \underset{\sim}{\mathrm{Q}}_P(a)$ 平凡成立。否则由间隔条件存在 $k \in {\mathbb{N}}_{\ge 1}$ 使 $2 \le_P a^k$。任取 $1 \le r < m_0$ 与充分大 $n$，对一切 $\phi \in \Delta$ 有 $\phi(\lfloor r^n\rfloor) \le r^n < \phi(a^n)$，由 (1) 得 $\lfloor r^n \rfloor \lesssim_P a^n$，即对固定 $n$ 存在 $g_n(m) = o(m)$ 使 $\lfloor r^n \rfloor^m \le_P a^{nm} 2^{g_n(m)}$。当 $m$ 充分大时 $g_n(m) \le m$，从而 $2^{g_n(m)} \le_P 2^m \le_P a^{km}$，于是 $\lfloor r^n \rfloor^m \le_P a^{(n+k)m}$，即 $\mathrm{Q}_P(a^{(n+k)m})^{1/((n+k)m)} \ge \lfloor r^n \rfloor^{1/(n+k)}$。令 $m \to \infty$ 再令 $n \to \infty$ 得 $\underset{\sim}{\mathrm{Q}}_P(a) \ge r$。由 $r < m_0$ 的任意性得 (3)。 $\blacksquare$

从范畴与泛函分析的视角看，定理 17.4 建立了一个类似于交换 Banach 代数 Gelfand 变换的泛性质图式（记 $\mathcal{S}/\!\sim_{\widetilde{P}}$ 为渐近等价类半环，配以偏序 $\le_{\widetilde{P}}$）：

![矢量示意图](./figures/tikz-7e98286fef.svg)

其中 $\Phi(a)(\phi) \coloneqq \phi(a)$ 为求值同态。定理 17.4(1) 恰好断言 $\overline{\Phi}$ 是**序嵌入**（$a \lesssim_P b \iff \Phi(a) \le \Phi(b)$ 逐点成立），从而将半环的渐近比较无损嵌入紧 Hausdorff 空间上的连续函数半环中。

#### 例 17.5（三大典范半环的统一：张量、图强积与 Cap Set）

1. **$k$ 阶张量半环与矩阵乘法**：固定域 ${\mathbb{F}}$ 与阶数 $k \ge 3$。考察有限维向量空间张量积中的非零 $k$ 阶张量 $T \in V_1 \otimes \cdots \otimes V_k$。若存在线性映射 $A_i : V_i \to W_i$ 使 $S = (A_1 \otimes \cdots \otimes A_k) T$，称 $S$ 是 $T$ 的 **限制**（restriction），记作 $S \le T$。非零 $k$ 阶张量的限制等价类在直和 $\oplus$ 与 Kronecker 积 $\otimes$ 下构成交换半环 $\mathcal{T}_k({\mathbb{F}})$，自然数 $r$ 对应 **单位张量**（unit tensor）$\langle r\rangle \coloneqq \sum_{j=1}^r e_j^{\otimes k}$。易验 $\le$ 为 Strassen 预序，其秩 $\mathrm{R}(T)$ 即张量秩、次秩 $\mathrm{Q}(T)$ 即能限制出的最大单位张量规模。
  对任意 $T \in \mathcal{T}_k({\mathbb{F}})$ 与第 $i$ 条腿，记其第 $i$ 展平秩（$i$-flattening rank）为 $\mathrm{R}_i(T) \coloneqq \operatorname{rank}\bigl(T : V_i^* \to \bigotimes_{j\neq i} V_j\bigr)$。易验 $\mathrm{R}_i \in \Delta(\mathcal{T}_k({\mathbb{F}}))$。特别当 $k=3$ 时，任意 $T \in \mathcal{T}_3({\mathbb{F}})$ 均满足间隔条件：若某个 $\mathrm{R}_i(T) = 1$ 则取 $\phi = \mathrm{R}_i$ 有 $\phi(T) = 1$；若三个展平秩均 $\ge 2$，则存在切片泛函将 $T$ 限制到矩阵张量 $\langle 2,1,1\rangle$ 与 $\langle 1,2,1\rangle$（否则所有 $V_3^*$-切片秩 $\le 1$ 将迫使 $\mathrm{R}_1(T)=1$ 或 $\mathrm{R}_2(T)=1$），从而 $T^{\otimes 2} \ge \langle 2,1,1\rangle \otimes \langle 1,2,1\rangle = \langle 2,2,1\rangle \ge \langle 2\rangle$。对一般 $k \ge 3$，若存在非平凡二分割使展平秩 $\mathrm{R}_{I\mid I^c}(T) = 1$，则该谱点取值为 $1$；否则，将 $T$ 写成各腿对偶坐标的多重线性多项式 $f$。多重齐次性使任一非平凡因式分解都按腿分组，故 $f$ 不可约。任取两腿上实际出现的变量 $x,y$，则 $f f_{xy}-f_x f_y\ne0$，否则 $f$ 整除两个非零低次导数之一。这个式子是收缩其余腿后某二阶子式的线性组合，故至少有一个子式不恒为零。各子式在其余每条腿上齐二次，由在基向量及两基向量之和处取值即可确定，故即使在有限域上也可取收缩使其非零。这给出任意两腿之间秩 $2$ 的连线张量，沿生成树取积并在每个顶点仅保留相邻边标号全相同的项，即得 $T^{\otimes (k-1)} \ge \langle 2\rangle$，故全体 $k$ 阶张量皆满足间隔条件。
  特别地，记 $n_1\times n_2$ 与 $n_2\times n_3$ 矩阵乘法张量为

$$
\langle n_1, n_2, n_3 \rangle \coloneqq \sum_{x=1}^{n_1}\sum_{y=1}^{n_2}\sum_{z=1}^{n_3} e_{xy} \otimes e_{yz} \otimes e_{zx} \in {\mathbb{F}}^{n_1 n_2} \otimes {\mathbb{F}}^{n_2 n_3} \otimes {\mathbb{F}}^{n_3 n_1}.
$$

  回扣卷九第 20 章，矩阵乘法指数 $\omega \coloneqq \inf\{\tau : \mathrm{R}(\langle n,n,n\rangle) = O(n^\tau)\}$ 精确等于 $\omega = \log_2 \underset{\sim}{\mathrm{R}}(\langle 2,2,2\rangle) = \max_{\phi \in \Delta(\mathcal{T}_3({\mathbb{F}}))} \log_2 \phi(\langle 2,2,2\rangle)$。
2. **图强积半环与 Shannon 容量**：取全体非空有限简单图（模同构）构成集合 $\mathcal{G}$，加法取不相交并 $G \sqcup H$，乘法取强积 $G \boxtimes H$（顶点集 $V(G)\times V(H)$，两异点 $(u_1,v_1),(u_2,v_2)$ 相邻当且仅当各坐标相等或相邻），自然数 $r$ 对应空图 $\overline{K}_r$。定义补图同态预序 $G \le H \iff \exists$ 图同态 $\overline{G} \to \overline{H}$。此时 $\mathrm{Q}(G) = \alpha(G)$（独立数），$\mathrm{R}(G) = \chi(\overline{G})$（团覆盖数），而渐近次秩恰为 Shannon 零误差容量 $\Theta(G) = \lim_{n\to\infty}\alpha(G^{\boxtimes n})^{1/n}$。对任一非空图 $G$，要么 $G$ 为团（此时分数团覆盖数 $\bar{\chi}_f(G) = 1$ 且 $\bar{\chi}_f \in \Delta(\mathcal{G})$），要么 $G$ 含两不相邻顶点（从而 $\overline{K}_2 \le G$），故 $\mathcal{G}$ 中全体元素满足间隔条件，于是 $\Theta(G) = \min_{\phi \in \Delta(\mathcal{G})} \phi(G)$。著名谱点包括 Lovász $\vartheta$ 函数（习题 17.2）与分数团覆盖数，而 $\Theta$ 本身并不属于 $\Delta(\mathcal{G})$（对某些图存在非加性或非乘性跳变）。
3. **Cap Set 问题与多线性切片秩**：呼应卷九第 5 章，${\mathbb{F}}_3^n$ 中不含非平凡三项等差数列的子集称为 **Cap Set**。设 $T_{\mathrm{cap}} \coloneqq \sum_{a+b+c=0 \text{ in }{\mathbb{F}}_3} e_a \otimes e_b \otimes e_c \in ({\mathbb{F}}_3^3)^{\otimes 3}$。任意 Cap Set $A \subseteq {\mathbb{F}}_3^n$ 对应 $T_{\mathrm{cap}}^{\otimes n}$ 的一条大小为 $|A|$ 的主对角限制 $\langle |A| \rangle \le T_{\mathrm{cap}}^{\otimes n}$，故其渐近增长率受控于 $\underset{\sim}{\mathrm{Q}}(T_{\mathrm{cap}}) \le \min_{\phi \in \Delta(\mathcal{T}_3({\mathbb{F}}_3))} \phi(T_{\mathrm{cap}})$。这个渐近次秩与该张量的渐近**切片秩**（slice rank）相等，二者都给出 Cap Set 增长率的上界。

> **注 17.6（限制预序与退化预序的渐近等价性）**：
对 ${\mathbb{C}}$（或任意代数闭域）上的 $k$ 阶张量，除线性限制 $S \le T$ 外，还可定义 **退化预序**（degeneration preorder）$S \trianglelefteq T$：存在多项式矩阵 $A_i(\varepsilon) \in \mathrm{Mat}({\mathbb{C}}[\varepsilon])$ 与 $e \in {\mathbb{N}}$ 使

$$
\bigl(A_1(\varepsilon) \otimes \cdots \otimes A_k(\varepsilon)\bigr) T = \varepsilon^e S + O(\varepsilon^{e+1})
$$

（几何上等价于 $S$ 落在轨道 $\mathrm{End}(V_1)\times\cdots\times\mathrm{End}(V_k)\cdot T$ 的 Zariski 闭包（在 ${\mathbb{C}}$ 上也即欧氏闭包）中）。对应的最小 $r$ 使 $T \trianglelefteq \langle r\rangle$ 称为 **边界秩**（border rank）$\underline{\mathrm{R}}(T)$。利用多项式系数提取（将各 $A_i(\varepsilon)$ 截断至次数 $\le e$ 后按 $\varepsilon$ 插值），若 $S \trianglelefteq T$ 的逼近阶为 $e$，则 $S \le \bigl((k-1)e+1\bigr) T$；取 $n$ 次张量幂后因子 $\bigl((k-1)ne+1\bigr)$ 仅为次指数项 $2^{o(n)}$。因此，$\le$ 与 $\trianglelefteq$ 诱导出**完全相同的渐近闭包与渐近谱**，且任何渐近谱点 $\phi \in \Delta(\mathcal{T}_k({\mathbb{C}}))$ 自动关于退化预序 $\trianglelefteq$ 单调，满足 $\underset{\sim}{\mathrm{R}}(T) = \lim_{n\to\infty}\underline{\mathrm{R}}(T^{\otimes n})^{1/n}$。

## 17.2 通用谱点：Strassen 支撑泛函与量子泛函

定理 17.4 保证渐近谱 $\Delta(\mathcal{T}_k({\mathbb{F}}))$ 存在并完全决定渐近秩与渐近次秩，但除 $k$ 个平凡的展平秩 $\mathrm{R}_1, \dots, \mathrm{R}_k$ 外，显式构造非平凡谱点极具挑战性。本节依次建立两类核心构造：在斜交/紧张量子半环上有效的 Strassen 支撑泛函，以及跨越基依赖障碍、定义于全体复张量上的通用量子泛函。

> [!NOTE] 定义 17.7（Strassen 支撑泛函、斜交张量与紧张量）
> 设 $T \in V_1 \otimes \cdots \otimes V_k$ 为域 ${\mathbb{F}}$ 上的非零 $k$ 阶张量，$\mathcal{C}(T)$ 表示各 $V_i$ 的有序基 $k$-元组 $C = (C_1, \dots, C_k)$ 构成的集合。记 $T$ 在基 $C$ 下的非零坐标集为 **支集** $\operatorname{supp}_C T \subseteq [d_1]\times\cdots\times[d_k]$。对概率向量 $\theta = (\theta_1,\dots,\theta_k) \in \mathcal{P}([k])$（即 $\theta_i \ge 0,\ \sum_i \theta_i = 1$）与非空子集 $\Phi \subseteq [d_1]\times\cdots\times[d_k]$，定义加权边缘 Shannon 熵极值
>
> $$
> H_\theta(\Phi) \coloneqq \max_{P \in \mathcal{P}(\Phi)} \sum_{i=1}^k \theta_i H(P_i),
> $$
>
> 其中 $P_i$ 为分布 $P$ 在第 $i$ 坐标上的边缘分布，$H(p) \coloneqq -\sum_x p(x)\log_2 p(x)$。定义 **Strassen 上支撑泛函**（upper support functional）$\zeta^\theta(T) \coloneqq 2^{\rho^\theta(T)}$ 与 **下支撑泛函**（lower support functional）$\zeta_\theta(T) \coloneqq 2^{\rho_\theta(T)}$，其中
>
> $$
> \rho^\theta(T) \coloneqq \min_{C \in \mathcal{C}(T)} H_\theta(\operatorname{supp}_C T),\qquad \rho_\theta(T) \coloneqq \max_{C \in \mathcal{C}(T)} H_\theta\bigl(\max \operatorname{supp}_C T\bigr),
> $$
>
> 这里 $\max\Phi$ 表示 $\Phi$ 在乘积偏序 $\alpha \le \beta \iff \forall i,\,\alpha_i \le \beta_i$ 下的极大元集。
> 进一步，称 $T$ 为：
>
> 1. **斜交张量**（oblique tensor），若存在 $C \in \mathcal{C}(T)$ 使 $\operatorname{supp}_C T$ 是乘积偏序下的反链（即 $\operatorname{supp}_C T = \max\operatorname{supp}_C T$）；
> 2. **紧张量**（tight tensor），若存在 $C \in \mathcal{C}(T)$ 与单射映射 $u_i : [d_i] \to {\mathbb{Z}}$（$i \in [k]$），使一切 $\alpha \in \operatorname{supp}_C T$ 均满足 $\sum_{i=1}^k u_i(\alpha_i) = 0$；
> 3. **自由张量**（free tensor），若存在 $C \in \mathcal{C}(T)$ 使 $\operatorname{supp}_C T$ 中任意两个不同元组至少在两个坐标位置上不同。

按包含关系，这三类张量满足包含关系 $\{\text{紧张量}\} \subseteq \{\text{斜交张量}\} \subseteq \{\text{自由张量}\}$：若 $\Phi$ 紧致，按 $u_i$ 值重排各基即可使 $\alpha \le \beta$ 推出 $\sum u_i(\alpha_i) \le \sum u_i(\beta_i)$，等号迫使 $\alpha = \beta$，故 $\Phi$ 必为反链；而任意反链中两个不同元素不可能仅在单一坐标上不同，故必自由。三类张量在 $\oplus$ 与 $\otimes$ 下均封闭，构成 $\mathcal{T}_k({\mathbb{F}})$ 的子半环。

> [!IMPORTANT] 定理 17.8（支撑泛函的性质与斜交谱点定理）
> 设 $\theta \in \mathcal{P}([k])$，$S, T \in \mathcal{T}_k({\mathbb{F}})$。则：
>
> 1. $\zeta^\theta(\langle r\rangle) = \zeta_\theta(\langle r\rangle) = r$，且对一切 $T$ 有 $\zeta_\theta(T) \le \zeta^\theta(T)$；
> 2. $\zeta^\theta$ 满足直和可加性 $\zeta^\theta(S \oplus T) = \zeta^\theta(S) + \zeta^\theta(T)$、张量积次乘性 $\zeta^\theta(S \otimes T) \le \zeta^\theta(S)\zeta^\theta(T)$ 与限制单调性（$S \le T \implies \zeta^\theta(S) \le \zeta^\theta(T)$）；在 ${\mathbb{C}}$ 上亦关于退化预序 $\trianglelefteq$ 单调；
> 3. $\zeta_\theta$ 满足超可加性 $\zeta_\theta(S \oplus T) \ge \zeta_\theta(S) + \zeta_\theta(T)$、超乘性 $\zeta_\theta(S \otimes T) \ge \zeta_\theta(S)\zeta_\theta(T)$ 与限制单调性；
> 4. 若 $\mathcal{X} \subseteq \mathcal{T}_k({\mathbb{F}})$ 为全体斜交张量构成的子半环，则对一切 $T \in \mathcal{X}$ 均有 $\zeta^\theta(T) = \zeta_\theta(T) = 2^{H_\theta(\operatorname{supp}_{C_T} T)}$（$C_T$ 为任意反链基），从而 $\zeta^\theta \in \Delta(\mathcal{X})$；
> 5. 对任意紧 $3$-张量 $T \in \mathcal{T}_3({\mathbb{F}})$，其渐近次秩精确由支撑单形极小值给出：
>
> $$
> \underset{\sim}{\mathrm{Q}}(T) = \min_{\theta \in \mathcal{P}([3])} \zeta^\theta(T) = \max_{P \in \mathcal{P}(\operatorname{supp}_{C_T} T)} \min_{i \in \{1,2,3\}} 2^{H(P_i)}.
> $$

**证明要点.** (1) 将 $T$ 视为各 $V_i^*$ 上的多重线性型。对各腿递降全旗 $F$，记 $\Phi_F$ 为 $T$ 在相应子空间乘积上不恒为零的下标集，即适配基支集的向下闭包。用 Strassen 的全旗刻画 $\rho^\theta(T)=\min_F H_\theta(\Phi_F)$。这里从支集换成向下闭包不会改变极小值：先取支集上的最优分布，按其各边缘概率递减排序。对正权重腿，支集中出现的坐标边缘概率必为正，否则向该点混入少量质量可增加目标值。加权熵的偏导数随概率递减而增大，故向下闭包新增各点的方向导数也非正，原分布仍最优。任意两组全旗 $F,F'$ 可逐腿取共同适配基，仅需改变排列。于是 $\max\Phi_{F'}$ 经相应置换后包含于 $\Phi_F$，故 $H_\theta(\max\Phi_{F'})\le H_\theta(\Phi_F)$，即 $\zeta_\theta(T)\le\zeta^\theta(T)$。单位张量在适当排列下支集为反链，均匀分布使各边缘熵均为 $\log_2 r$，故上下泛函均为 $r$。

(2) 对次乘性：取 $C_S, C_T$ 分别达到 $\rho^\theta(S), \rho^\theta(T)$，则乘积基 $C_S \otimes C_T$ 下 $\operatorname{supp}(S\otimes T) = \operatorname{supp}(S)\times\operatorname{supp}(T)$；对任意分布 $P \in \mathcal{P}(\Phi\times\Psi)$，由 Shannon 熵次可加性 $H(P_i) \le H(P_i^{(1)}) + H(P_i^{(2)})$ 立得 $H_\theta(\Phi\times\Psi) \le H_\theta(\Phi) + H_\theta(\Psi)$，即 $\zeta^\theta(S\otimes T) \le \zeta^\theta(S)\zeta^\theta(T)$。对直和可加性：在分块基下，$\Phi_S \sqcup \Phi_T$ 上的任意分布可写为 $\lambda P_S + (1-\lambda) P_T$（$\lambda \in [0,1]$），边缘熵分解为 $\lambda H(P_{S,i}) + (1-\lambda) H(P_{T,i}) + h(\lambda)$，对 $\lambda$ 极大化由初等恒等式 $\max_{\lambda\in[0,1]}(2^{\lambda a + (1-\lambda)b + h(\lambda)}) = 2^a + 2^b$（在 $\lambda^* = 2^a/(2^a+2^b)$ 处取等）导出 $\zeta^\theta(S\oplus T) \le \zeta^\theta(S) + \zeta^\theta(T)$；反向不等式通过过滤基投影验证。对限制与退化单调性：线性限制不扩大全旗支集，而全旗簇 $\mathrm{Fl}(V_1)\times\cdots\times\mathrm{Fl}(V_k)$ 紧致，故支集包含于给定闭集的条件在轨道闭包下保持，自动赋予 $\zeta^\theta$ 退化单调性。

(3) 对 $\zeta_\theta$，直和时在第一腿与第二腿按相反次序排列两个块，使跨块元不可比，张量积时用字典序。这样所得极大元集包含各自极大元集的并/笛卡尔积，取独立乘积分布与上述 $\lambda^*$ 凸组合即得超可加与超乘性。作限制时可取各腿满射，先在像空间中取基，再把其对偶基拉回并置于原对偶基的末段。像张量支集的极大元仍为原支集的极大元，故下泛函单调。

(4) 若 $T$ 斜交且 $C_T$ 为反链基，则 $\max\operatorname{supp}_{C_T} T = \operatorname{supp}_{C_T} T$，故 $2^{H_\theta(\operatorname{supp}_{C_T} T)} \le \zeta_\theta(T) \le \zeta^\theta(T) \le 2^{H_\theta(\operatorname{supp}_{C_T} T)}$，夹逼迫使处处取等。兼具次乘与超乘性即乘性，故 $\zeta^\theta \in \Delta(\mathcal{X})$。

(5) 紧 $3$-张量上界由 $\underset{\sim}{\mathrm{Q}}(T) \le \min_\theta \zeta^\theta(T)$ 给出；下界通过对 $T^{\otimes n}$ 的型分布块（呼应卷七第 7 章型方法）施用 Behrend–Salem–Spencer 无三项等差数列子集构造，在整数和恒等式 $\sum_{i=1}^3 u_i(\alpha_i) = 0$ 中消除非对角碰撞，得到 $\mathrm{Q}(T^{\otimes n}) \ge 2^{n \min_i H(P_i) - o(n)}$，再由 Sion 极小极大定理将 $\max_P \min_i H(P_i)$ 与 $\min_\theta \max_P \sum_i \theta_i H(P_i)$ 等同。 $\blacksquare$

#### 例 17.9（$W$-张量、Cap Set 紧张量与 Coppersmith–Winograd 张量）

1. **$W$-张量**：$W \coloneqq e_0\otimes e_0\otimes e_1 + e_0\otimes e_1\otimes e_0 + e_1\otimes e_0\otimes e_0 \in ({\mathbb{F}}^2)^{\otimes 3}$，支集 $\Phi_2 = \{(0,0,1),(0,1,0),(1,0,0)\}$ 满足 $a+b+c=1$，故为紧张量。由对称性，$\theta = (1/3,1/3,1/3)$ 时最优分布均匀，各边缘均为 $(2/3, 1/3)$，得

$$
\underset{\sim}{\mathrm{Q}}(W) = \zeta^{(1/3,1/3,1/3)}(W) = 2^{h(1/3)} = 3\cdot 2^{-2/3} \approx 1.88988,
$$

  其中 $h(p) \coloneqq -p\log_2 p - (1-p)\log_2(1-p)$ 为二元熵函数。
2. **简约多项式乘法与 Cap Set 紧张量**：代数 ${\mathbb{F}}[x]/(x^n)$ 的乘法结构张量在重标号后具有紧支集 $\Phi_n \coloneqq \{(a,b,c) \in \{0,\dots,n-1\}^3 : a+b+c = n-1\}$。对称化后三个边缘相同，均值为 $(n-1)/3$。Lagrange 乘子法给出该均值下最大熵分布 $p_j\propto x^j$，还须用 Pebody 的边缘分布定理保证它确能由 $\Phi_n$ 上的联合分布实现。故其渐近次秩为

$$
z(n) \coloneqq \underset{\sim}{\mathrm{Q}}(\Phi_n) = \min_{x > 0} \frac{1 + x + \cdots + x^{n-1}}{x^{(n-1)/3}}.
$$

  当 $n=2$ 时即得 $z(2) = 3\cdot 2^{-2/3}$；当 $n=3$ 时，在 ${\mathbb{F}}_3$ 上线性变换将 Cap Set 张量 $T_{\mathrm{cap}}$ 化为 $\Phi_3$ 的结构张量（通过 ${\mathbb{F}}_3[x]/(x^3-1) \cong {\mathbb{F}}_3[t]/(t^3)$，其中 $t = x - 1$），极值在 $x^* = (\sqrt{33}-1)/8$ 处取到，给出精确界

$$
z(3) = \frac{3(207 + 33\sqrt{33})^{1/3}}{8} \approx 2.75510,
$$

  直接确立 ${\mathbb{F}}_3^n$ 中 Cap Set 大小的指数上界 $|A| \le (2.75511 + o(1))^n$（详见习题 17.4）。
3. **简化 Coppersmith–Winograd 张量**：对 $q \ge 1$，定义

$$
\mathrm{cw}_q \coloneqq \sum_{i=1}^q \bigl(e_0\otimes e_i\otimes e_i + e_i\otimes e_0\otimes e_i + e_i\otimes e_i\otimes e_0\bigr) \in ({\mathbb{C}}^{q+1})^{\otimes 3}.
$$

  各 $\mathrm{cw}_q$ 均为自由张量。三条腿同时互换 $e_0,e_1$ 即将 $\mathrm{cw}_1$ 化为 $W$。当 $q=2$ 时，以 $e_0,e_1+i e_2,e_1-i e_2$ 为基，支集为 $(0,1,2)$ 的所有排列，故 $\mathrm{cw}_2$ 也是紧张量。记 $s \coloneqq \sum_{i=1}^q e_i$，考察如下含 $q+2$ 个秩 $1$ 项的族：

$$
\mathrm{cw}_q(\varepsilon) \coloneqq \frac{1}{\varepsilon^4}\!\left[\sum_{i=1}^q (e_0+\varepsilon^2 e_i)^{\otimes 3} - \frac{1}{\varepsilon}(e_0+\varepsilon^3 s)^{\otimes 3} + \Bigl(\frac{1}{\varepsilon}-q\Bigr)e_0^{\otimes 3}\right],
$$

  展开立见 $\varepsilon^{-1},\varepsilon^0,\varepsilon^2$ 项精确抵消且 $\lim_{\varepsilon\to 0}\mathrm{cw}_q(\varepsilon) = \mathrm{cw}_q$，故边界秩 $\underline{\mathrm{R}}(\mathrm{cw}_q) \le q+2$。标准基下均匀分布的三条边缘都等于 $(1/3,2/(3q),\dots,2/(3q))$。对支集的对称群取平均可知其熵最优，而张量本身的约化密度矩阵也有这些谱值，故由下文的 $F^\theta\le\zeta^\theta$ 得 $\zeta^{(1/3,1/3,1/3)}(\mathrm{cw}_q) = 2^{\frac{2}{3}\log_2 q + h(1/3)} = 3(q/2)^{2/3}$（在 $q=2$ 处恰为 $3$，与展平秩 $q+1=3$ 重合）。将其外支集 $W$（渐近次秩 $2^{h(1/3)}$）与三个内块 $\langle 1,1,q\rangle,\langle q,1,1\rangle,\langle 1,q,1\rangle$ 经激光法耦合，得 $3\cdot 2^{-2/3} q^{\omega/3} \le \underline{\mathrm{R}}(\mathrm{cw}_q) \le q+2$；取 $q=8$ 立即给出经典上界 $\omega \le 3\log_8(10\cdot 2^{2/3}/3) \approx 2.4036$；且若 $\underset{\sim}{\mathrm{R}}(\mathrm{cw}_2) = 3$ 成立，则立得 $\omega = 2$。

遗憾的是，Strassen 下支撑泛函在一般张量上丧失可加性，而上支撑泛函的次乘性也不能直接推出乘性。为在**全体**复张量半环 $\mathcal{T}_k({\mathbb{C}})$ 上构造真正的通用谱点，必须用酉不变的量子信息量替代依赖基选择的经典 Shannon 熵。

> [!NOTE] 定义 17.10（复张量的上/下量子泛函）
> 设 $T \in V_1 \otimes \cdots \otimes V_k$ 为非零复 $k$ 阶张量（$d_i \coloneqq \dim_{\mathbb{C}} V_i$），$\theta \in \mathcal{P}([k])$。
>
> 1. **上量子泛函**（upper quantum functional）：对任意 $n \ge 1$ 与整数分拆 $\lambda \vdash n$（长度至多 $d_i$），由 Schur–Weyl 对偶 $V_i^{\otimes n} \cong \bigoplus_{\lambda\vdash n} \mathbb{S}_\lambda(V_i) \otimes [\lambda]$，记 $P_\lambda^{V_i} \in \operatorname{End}(V_i^{\otimes n})$ 为向 $\lambda$-同型分量的等变投影。定义对数上量子泛函与上量子泛函为
>
> $$
> E^\theta(T) \coloneqq \sup_{\substack{n \ge 1,\ \lambda^{(i)} \vdash n \\ (P_{\lambda^{(1)}}^{V_1}\otimes\cdots\otimes P_{\lambda^{(k)}}^{V_k})T^{\otimes n} \neq 0}} \sum_{i=1}^k \theta_i H\!\left(\frac{\lambda^{(i)}}{n}\right),\qquad
>     F^\theta(T) \coloneqq 2^{E^\theta(T)},
> $$
>
>   其中 $H(\lambda/n) \coloneqq -\sum_j (\lambda_j/n)\log_2(\lambda_j/n)$ 为归一化分拆的 Shannon 熵。
> 2. **下量子泛函**（lower quantum functional）：在每个 $V_i$ 上任取 Hermitian 内积使 $V_i$ 成为 Hilbert 空间。对非零向量 $\psi \in V_1\otimes\cdots\otimes V_k$，记其第 $i$ 个约化密度矩阵为 $\rho_i(\psi) \coloneqq \operatorname{Tr}_{\bar{i}}\!\left(\frac{|\psi\rangle\langle\psi|}{\|\psi\|^2}\right)$（正半定且 $\operatorname{Tr}\rho_i = 1$），并记其 von Neumann 熵为 $H(\rho_i) \coloneqq -\operatorname{Tr}(\rho_i\log_2\rho_i)$。定义对数下量子泛函与下量子泛函为
>
> $$
> E_\theta(T) \coloneqq \sup_{A_i \in \mathrm{GL}(V_i)} \sum_{i=1}^k \theta_i H\Bigl(\rho_i\bigl((A_1\otimes\cdots\otimes A_k)T\bigr)\Bigr),\qquad
>     F_\theta(T) \coloneqq 2^{E_\theta(T)}.
> $$

上述 $E_\theta(T)$ 与初始内积选取无关（因任意两内积由 $\mathrm{GL}(V_i)$ 变换相联系），等价于在轨道闭包 $\overline{(\mathrm{GL}(V_1)\times\cdots\times\mathrm{GL}(V_k))\cdot [T]}$ 上对加权 von Neumann 熵取最大值。

> [!IMPORTANT] 定理 17.11（通用谱点定理与支撑泛函正则化）
> 对任意 $\theta \in \mathcal{P}([k])$ 与一切复 $k$ 阶张量 $S, T \in \mathcal{T}_k({\mathbb{C}})$，成立：
>
> 1. $F^\theta$ 规范化、退化单调、次可加且次乘；$F_\theta$ 规范化、退化单调、超可加且超乘；
> 2. **上下量子泛函重合**：$F^\theta(T) = F_\theta(T)$，从而 $F^\theta \in \Delta(\mathcal{T}_k({\mathbb{C}}))$ 是定义于全体复 $k$ 阶张量上的 **通用谱点**（universal spectral point）；
> 3. **支撑泛函正则化与渐近切片秩**：对任意 $T \in \mathcal{T}_k({\mathbb{C}})$，恒有 $F^\theta(T) \le \zeta^\theta(T)$，且
>
> $$
> F^\theta(T) = \lim_{n\to\infty} \zeta^\theta(T^{\otimes n})^{1/n},\qquad
>     \underset{\sim}{\mathrm{SR}}(T) \coloneqq \lim_{n\to\infty}\operatorname{sr}(T^{\otimes n})^{1/n} = \min_{\theta\in\mathcal{P}([k])} F^\theta(T),
> $$
>
>   其中 $\operatorname{sr}(T)$ 为 $T$ 的切片秩（可表示为最少个形如 $v\otimes w \in V_j \otimes V_{\bar{j}}$ 的切片张量之和）。

**证明要点.** (1) 对 $F^\theta$：由投影算子 $P_\lambda^{V_i}$ 与 $(A_1\otimes\cdots\otimes A_k)^{\otimes n}$ 的等变交换性，若某同型分量在 $T^{\otimes n}$ 上消失，则在其整个线性像及其闭包上均消失；因而当 $S \trianglelefteq T$ 时，$S$ 的非零同型指标集含于 $T$ 的对应集合，故 $F^\theta(S) \le F^\theta(T)$。张量积次乘性归结为 Kronecker 系数非零条件 $g_{\lambda,\mu,\nu} > 0 \implies H(\lambda/n) \le H(\mu/n) + H(\nu/n)$（由对称群不可约表示维数的渐近阶 $\dim[\lambda] = 2^{n H(\lambda/n) - o(n)}$ 及 Kronecker 系数的半群性导出：对每个 $m$ 有 $[m\lambda]\hookrightarrow[m\mu]\otimes[m\nu]$，维数取对数后除以 $mn$ 再令 $m\to\infty$）；直和次可加性来自 Littlewood–Richardson 系数的熵凹性估计。对 $F_\theta$：直和上取正交子空间并以适当尺度因子 $c_1, c_2$ 放缩使 $\|\psi_1\|^2/\|\psi_2\|^2 = F_\theta(S)/F_\theta(T)$，由 von Neumann 熵的块直和公式 $H(\lambda\rho_1 \oplus (1-\lambda)\rho_2) = \lambda H(\rho_1)+(1-\lambda)H(\rho_2)+h(\lambda)$ 导出超可加性；乘积态的约化密度矩阵为张量积，熵严格可加，直接给出超乘性。

(2) 证 $F_\theta(T) \le F^\theta(T)$：任取充分小的 $\varepsilon > 0$ 与轨道中单位向量 $\psi = (A_1\otimes\cdots\otimes A_k)T$ 使 $\sum_i \theta_i H(\rho_i(\psi)) \ge E_\theta(T) - \varepsilon$。由量子谱估计定理，对单个密度矩阵 $\rho$（维数 $d$）及 $\lambda \vdash n$，有大偏差界

$$
\operatorname{Tr}\bigl(P_\lambda^V \rho^{\otimes n}\bigr) \le (n+1)^{d(d-1)/2} 2^{-n D(\lambda/n \,\|\, \operatorname{spec}(\rho))},
$$

其中 $D(p\|q)$ 为 Kullback–Leibler 散度。故高熵投影 $X_i \coloneqq \sum_{\lambda\vdash n : H(\lambda/n) \ge H(\rho_i)-\varepsilon} P_\lambda^{V_i}$ 满足 $\lim_{n\to\infty}\operatorname{Tr}(X_i \rho_i^{\otimes n}) = 1$。因各 $X_i$ 作用于互不相交的腿上从而两两交换，由温测引理（Gentle Measurement Lemma），当 $n$ 充分大时 $\operatorname{Tr}\bigl((X_1\otimes\cdots\otimes X_k)|\psi\rangle\langle\psi|^{\otimes n}\bigr) \ge 1 - 2k\sqrt{\varepsilon} > 0$，故必存在 $(\lambda^{(1)},\dots,\lambda^{(k)})$ 同时使 $(\bigotimes_i P_{\lambda^{(i)}}^{V_i})\psi^{\otimes n} \neq 0$ 且 $\sum_i \theta_i H(\lambda^{(i)}/n) \ge E_\theta(T) - 2\varepsilon$，令 $\varepsilon \to 0$ 得 $E_\theta(T) \le E^\theta(T)$。
反方向 $E^\theta(T) \le E_\theta(T)$ 由下述几何不变量理论的矩多面体定理保证：每个满足 $(\bigotimes_i P_{\lambda^{(i)}}^{V_i})T^{\otimes n} \neq 0$ 的归一化分拆元组 $(\lambda^{(1)}/n,\dots,\lambda^{(k)}/n)$ 均落在 $\overline{(\mathrm{GL}(V_1)\times\cdots\times\mathrm{GL}(V_k))\cdot [T]}$ 的边缘谱集合（即纠缠多面体）内，从而可由轨道中的量子态边缘谱逼近。上下重合后，$F^\theta = F_\theta$ 同时兼具次/超可加与次/超乘性，因而严格加性、乘性，属于 $\Delta(\mathcal{T}_k({\mathbb{C}}))$。

(3) 固定达到 $\rho^\theta(T)$ 的基 $C$ 并分解 $T^{\otimes n} = \sum_Q t_Q v_Q$ 为型分量之和（$Q \in \mathcal{P}_n(\operatorname{supp}_C T)$）。向量 $v_Q$ 在第 $i$ 条腿的对角环面作用下权为 $n Q_i$，而 Schur 模 $\mathbb{S}_{\lambda^{(i)}}(V_i)$ 的最高权为 $\lambda^{(i)}$，故 $P_{\lambda^{(i)}}^{V_i} v_Q \neq 0$ 蕴含控制序（majorization）$Q_i \preceq \lambda^{(i)}/n$。由 Shannon 熵的 Schur 凹性得 $H(\lambda^{(i)}/n) \le H(Q_i)$，从而 $E^\theta(T) \le \rho^\theta(T)$，即 $F^\theta(T) \le \zeta^\theta(T)$。反之，在 Schur–Weyl 分解基下估计 $\operatorname{supp}(T^{\otimes n})$ 的型熵，可得 $\frac{1}{n}\rho^\theta(T^{\otimes n}) \le E^\theta(T) + O(\frac{\log n}{n})$，令 $n \to \infty$ 即得正则化极限 $F^\theta(T) = \lim_{n\to\infty}\zeta^\theta(T^{\otimes n})^{1/n}$。再置 $h=\min_\theta E^\theta(T)$。每个非零同型分量至少有一腿满足 $H(\lambda^{(i)}/n)\le h$，该腿的同型空间维数至多为 $2^{nh}$ 乘以多项式，分量数也是多项式，得到切片秩上界。由矩多面体的凸性及极小极大定理，可在轨道中取单位向量使各腿边缘熵都大于 $h-\varepsilon$。对其 $n$ 次幂，各边缘典型子空间的质量趋于 $1$，其中单个特征值至多 $2^{-n(h-2\varepsilon)}$。若仅用 $2^{n(h-3\varepsilon)}$ 个切片即可表示，则各腿上投影到相应切片向量张成空间的正交补，损失的总质量趋于零，而这些投影的乘积却湮灭整个张量，矛盾。令 $\varepsilon\to0$ 即得下界。 $\blacksquare$

> [!IMPORTANT] 命题 17.12（GIT 矩映射、Kempf–Ness 定理与量子边缘多面体）
> 令紧群 $K \coloneqq \mathrm{U}(V_1)\times\cdots\times\mathrm{U}(V_k)$ 与复约化群 $G \coloneqq \mathrm{GL}(V_1)\times\cdots\times\mathrm{GL}(V_k)$ 作用在射影空间 ${\mathbb{P}}(V_1\otimes\cdots\otimes V_k)$ 上。该哈密顿作用的 **非阿贝尔矩映射**（moment map）恰由各腿约化密度矩阵给出：
>
> $$
> \mu : {\mathbb{P}}(V_1\otimes\cdots\otimes V_k) \to \mathrm{i}\mathfrak{k}^*,\qquad
>   \mu([T]) = \bigl(\rho_1(T),\, \dots,\, \rho_k(T)\bigr).
> $$
>
> 定义 $T$ 的 **纠缠多面体**（entanglement polytope，亦称矩多面体）为轨道闭包在矩映射像下的有序特征值集合：
>
> $$
> \Delta_{\mathrm{mom}}(T) \coloneqq \Bigl\{\bigl(\operatorname{spec}^\downarrow(\rho_1(\psi)), \dots, \operatorname{spec}^\downarrow(\rho_k(\psi))\bigr) : [\psi] \in \overline{G\cdot [T]}\Bigr\}.
> $$
>
> 则：
>
> 1. **Kirwan 凸性与渐近表示刻画**：$\Delta_{\mathrm{mom}}(T)$ 是凸多面体，精确等于所有使 $(\bigotimes_i P_{\lambda^{(i)}}^{V_i})T^{\otimes n} \neq 0$ 的归一化分拆元组 $(\lambda^{(1)}/n,\dots,\lambda^{(k)}/n)$ 之闭包，且
>
> $$
> E^\theta(T) = \max_{(p^{(1)},\dots,p^{(k)}) \in \Delta_{\mathrm{mom}}(T)} \sum_{i=1}^k \theta_i H(p^{(i)}).
> $$
> 2. **Kempf–Ness 极小范数等价**：设 $G_0 \coloneqq \mathrm{SL}(V_1)\times\cdots\times\mathrm{SL}(V_k)$。向量 $T$ 是 $G_0$-半稳定的（即 $0 \notin \overline{G_0\cdot T}$），当且仅当极大混合态点 $(u_{d_1},\dots,u_{d_k}) \in \Delta_{\mathrm{mom}}(T)$（其中 $u_d \coloneqq (\frac{1}{d},\dots,\frac{1}{d})$），此时 $F^\theta(T) = \prod_{i=1}^k d_i^{\theta_i}$ 达到维数上界；且轨道闭包中极小 Frobenius 范数向量恰满足约化密度矩阵全均匀 $\rho_i(\psi) = I_{d_i}/d_i$。

这一等价将纯代数的张量渐近谱问题直接翻译为两座经典桥梁：其一是量子多体物理中的 **量子边缘问题**（Quantum Marginal Problem，判定给定局部谱元组是否来自某个全局纯态）；其二是通过极小化 Kempf–Ness 对数范数泛函 $\ln\|(A_1\otimes\cdots\otimes A_k)T\|^2 - \sum_{i=1}^k \frac{1}{d_i}\ln\det(A_i^\dagger A_i)$ 可在半稳定情形下用交替算子缩放（Quantum Sinkhorn）逼近均匀边缘。不稳定时，达到任一轨道点的加权熵只给出相应对数量子泛函的下界。此问题自然引出第 18 章欧氏张量几何中的测地凸流与平均宽度定价理论。

## 17.3 渐近谱几何、极值边界与连通性定理

在构造出局部谱点之后，一个自然而深刻的问题浮现出来：张量渐近谱 $\Delta(\mathcal{T}_k({\mathbb{C}}))$ 作为整体拓扑空间究竟长什么样？对单个张量 $T$，其谱值集合 $\Delta(T) = \{\phi(T) : \phi \in \Delta(\mathcal{T}_k({\mathbb{C}}))\} \subset [\underset{\sim}{\mathrm{Q}}(T),\, \underset{\sim}{\mathrm{R}}(T)]$ 究竟是离散点簇还是连续闭区间？先通过一组典范张量观察渐近谱的边界格局。

#### 例 17.13（核心张量在 $\Delta(\mathcal{T}_3({\mathbb{C}}))$ 上的取值边界对比）

表 17.1 汇总了四类核心 $3$-张量的普通秩 $\mathrm{R}$、边界秩 $\underline{\mathrm{R}}$、普通次秩 $\mathrm{Q}$、渐近次秩 $\underset{\sim}{\mathrm{Q}}$、均匀量子泛函 $F^{\mathrm{unif}} \coloneqq F^{(1/3,1/3,1/3)}$ 与渐近秩 $\underset{\sim}{\mathrm{R}}$。



**表 17.1：典范 $3$-张量在渐近谱 $\Delta(\mathcal{T}_3({\mathbb{C}}))$ 上的关键参数对比**



| 张量 $T$ | $\mathrm{R}(T)$ | $\underline{\mathrm{R}}(T)$ | $\mathrm{Q}(T)$ | $\underset{\sim}{\mathrm{Q}}(T)$ | $F^{\mathrm{unif}}(T)$ | $\underset{\sim}{\mathrm{R}}(T)$ |
| --- | --- | --- | --- | --- | --- | --- |
| $\langle r\rangle$ | $r$ | $r$ | $r$ | $r$ | $r$ | $r$ |
| $W$ | $3$ | $2$ | $1$ | $2^{h(1/3)}\approx 1.890$ | $2^{h(1/3)}$ | $2$ |
| $\langle 2,2,2\rangle$ | $7$ | $7$ | $2$ | $4$ | $4$ | $2^\omega$ |
| $\mathrm{cw}_2$ | $4$ | $4$ | $2$ | $3$ | $3$ | $\in [3, 4]$ |

表中呈现出三项极具启发性的现象：

1. **单位张量的刚性**：$\langle r\rangle$ 在全体谱点上取值恒定为 $r$，故 $\Delta(\langle r\rangle) = \{r\}$；
2. **矩阵乘法张量 $\langle 2,2,2\rangle$ 的谱隙与障碍**：单拷贝 Strassen 分解给出最优秩与边界秩 $\mathrm{R}(\langle 2,2,2\rangle) = \underline{\mathrm{R}}(\langle 2,2,2\rangle) = 7$（对应指数 $\log_2 7 \approx 2.8074$），其普通次秩为 $2$，而渐近次秩则跃升至 $\underset{\sim}{\mathrm{Q}}(\langle 2,2,2\rangle) = 2^2 = 4$（对数尺度下恰对应下界指数 $2$）。但所有通用量子泛函与展平秩在 $\langle 2,2,2\rangle$ 上恒取最小值 $4$（因为 $\langle 2,2,2\rangle$ 对称且三条腿的约化密度矩阵均为 $I_4/4$，故 $F^\theta(\langle 2,2,2\rangle) \equiv 4$）。这揭示了一个深刻壁垒：仅靠已知的量子泛函无法区分 $\omega = 2$ 与 $\omega > 2$，必须寻找落在 $\Delta(\langle 2,2,2\rangle) \subseteq [4, 2^\omega]$ 右端的新谱点；
3. **$W$-张量的严格裂隙**：$\mathrm{R}(W) = 3$ 而 $\underline{\mathrm{R}}(W) = \underset{\sim}{\mathrm{R}}(W) = 2$（因 $W \trianglelefteq \langle 2\rangle$ 且 $\mathrm{R}_i(W) = 2$），同时 $\mathrm{Q}(W) = 1 < \underset{\sim}{\mathrm{Q}}(W) = 2^{h(1/3)} < 2$，说明 $W$ 在谱空间中占据非退化闭区间 $[2^{h(1/3)}, 2]$。

以下我们建立复张量渐近谱的整体连通性与可缩性定理。其核心机制是通过在半环中选取一组乘法封闭的“不可约原子”集 $A$，以类似信息论型方法的方式在任意两个满足覆盖条件的谱点间作**几何平均插值**。

> [!NOTE] 定义 17.14（$A$-可分解半环、$A$-良函数与 $A$-覆盖性）
> 设 $(\mathcal{S}, +, \cdot, \le)$ 为含零元 $0$（满足 $0 \le s$ 且对非零元有 $1 \le s \le n$）的 Strassen 预序半环，子集 $A \subseteq \mathcal{S}\setminus\{0\}$ 乘法封闭且包含全部正整数 ${\mathbb{N}}_{\ge 1}$。
>
> 1. 对 $s \in \mathcal{S}$，若存在 $a_1, \dots, a_q \in A$ 使 $a_j \le s$（$\forall j$）且 $s \le a_1 + \cdots + a_q$，称 $(a_1,\dots,a_q)$ 为 $s$ 的一个 **$A$-分解**，其最短长度记为 $L_A(s)$，渐近长度记为 $\underset{\sim}{L}_A(s) \coloneqq \inf_{n \ge 1} L_A(s^n)^{1/n}$。若对一切非零 $s \in \mathcal{S}$ 均有 $\underset{\sim}{L}_A(s) = 1$（即 $s^n$ 具有次指数长度的 $A$-分解），称 $\mathcal{S}$ 是 **$A$-可分解的**（$A$-decomposable）。
> 2. 称函数 $w : A \to {\mathbb{R}}_{\ge 0}$ 为 **$A$-良函数**（$A$-good），若对一切 $a, b, a_1, \dots, a_q \in A$ 与 $m \in {\mathbb{N}}_{\ge 1}$ 满足：$w(ab) = w(a)w(b)$，$w(m) = m$，且 $a \le \sum_{j=1}^q a_j \implies w(a) \le \sum_{j=1}^q w(a_j)$。
> 3. 称谱点对 $g_0, g_1 \in \Delta(\mathcal{S})$ 具有 **$A$-覆盖性**（$A$-cover property），若对每个 $a \in A$ 存在正数列 $\kappa_a(n)$ 满足 $\kappa_a(n)^{1/n} \to 1$，使得对一切 $n \ge 1$ 及任意满足 $a^n \le s_0 + s_1$ 的 $s_0, s_1 \in \mathcal{S}$ 均有
>
> $$
> \frac{1}{\kappa_a(n)} \le \frac{g_0(s_0)}{g_0(a)^n} + \frac{g_1(s_1)}{g_1(a)^n}.
> $$

这一抽象结构产生两条立竿见影的推论（统称为**谱点插值机制**）：

- **由 $A$-良函数唯一延拓谱点**：若 $\mathcal{S}$ 是 $A$-可分解的且 $w : A \to {\mathbb{R}}_{\ge 0}$ 为 $A$-良函数，则

$$
F_w(s) \coloneqq \sup\bigl\{w(a)^{1/n} : n \ge 1,\ a \in A,\ a \le s^n\bigr\}
$$

  必属于 $\Delta(\mathcal{S})$，且是唯一延拓。确实，置 $F_w(0)=0$，由定义 $F_w$ 在 $A$ 上等于 $w$，并且单调、超乘。对任一 $s^n\le\sum_j a_j$，若 $b\in A$ 且 $b\le s^m$，则 $b^n\le(\sum_j a_j)^m$，故 $w(b)^n\le(\sum_j w(a_j))^m$，即 $F_w(s)^n\le\sum_j w(a_j)$。记 $U_n(s)$ 为最短 $A$-分解的权重和，则 $F_w(s)^n\le U_n(s)\le L_A(s^n)F_w(s)^n$，同一夹逼对任何谱点延拓成立，从而唯一。乘积的上界由相乘两组分解得到。对 $(s+t)^n$ 作二项展开并逐项使用分解，得 $F_w(s+t)^n\le\sum_j\binom nj U_j(s)U_{n-j}(t)$，约定 $U_0=1$。由于 $U_j(s)\le C_\varepsilon(F_w(s)+\varepsilon)^j$，开方取极限即得次可加性。反向由 $F_w(s+t)^n=F_w((s+t)^n)\ge\binom nj F_w(s)^jF_w(t)^{n-j}$ 取最大项得到，其中幂乘性已由乘积上下界证出；
- **几何平均保 $A$-良性**：若 $(g_0, g_1)$ 具有 $A$-覆盖性，则对任意 $t \in [0, 1]$，几何平均 $w_t(a) \coloneqq g_0(a)^{1-t} g_1(a)^t$ 仍是 $A$-良函数（给定 $a \le \sum_{j=1}^q a_j$，展开 $a^n \le \sum_{J\in[q]^n} a_J$，按 $g_0(a_J)/g_0(a)^n$ 与 $g_1(a_J)/g_1(a)^n$ 孰小将诸项分为两组 $s_0 + s_1$，代入覆盖不等式并利用最小值不超过加权几何平均，即得 $\kappa_a(n)^{-1} \le \bigl(\sum_j w_t(a_j)/w_t(a)\bigr)^n$，取 $n$ 次方根令 $n\to\infty$ 即证）。

> [!IMPORTANT] 定理 17.15（复张量渐近谱的道路连通性与可缩性定理）
> 对任意固定阶数 $k \ge 3$，复 $k$ 阶张量的渐近谱 $\Delta \coloneqq \Delta(\mathcal{T}_k({\mathbb{C}}))$ 是道路连通的，进而甚至是 **可缩的**（contractible）：对每一条腿 $i \in [k]$，存在连续同伦 $H : \Delta \times [0, 1] \to \Delta$，满足对一切 $\phi \in \Delta$ 与 $t \in [0, 1]$ 有
>
> $$
> H(\phi, 0) = \phi,\qquad H(\phi, 1) = \mathrm{R}_i,\qquad H(\mathrm{R}_i, t) = \mathrm{R}_i.
> $$

**证明要点.** 不失一般性取 $i = 1$。称 $T \in \mathcal{T}_k({\mathbb{C}})\setminus\{0\}$ 为 **$1$-不可约张量**，若 $T$ 有一个紧凑（concise，即各腿维数等于展平秩）代表元 $a \in V_1\otimes\cdots\otimes V_k$，且存在有限群 $G$ 及其表示 $\rho_j : G \to \mathrm{GL}(V_j)$（$j \in [k]$）使 $\rho_1$ 不可约并且 $(\rho_1(g)\otimes\cdots\otimes\rho_k(g))a = a$（$\forall g\in G$）。记全体 $1$-不可约张量为 $A_1$，分三步检验定义 17.14 的条件：

*第一步：$A_1$-可分解性。*首先，若 $a, b \in A_1$ 对应有限群 $G, H$，则 $a \otimes b$ 在 $G \times H$ 的外张量积不可约表示 $\rho_1 \boxtimes \sigma_1$ 下不变，故 $A_1$ 乘法封闭；对单位张量 $\langle m\rangle \in ({\mathbb{C}}^m)^{\otimes k}$，带单位根符号的单项置换群 $G_{m,k} \subset \mathrm{GL}({\mathbb{C}}^m)$（将 $e_x \mapsto \zeta_x e_{\pi(x)}$ 且 $\zeta_x^k = 1$）在 ${\mathbb{C}}^m$ 上不可约且对角作用固定 $\langle m\rangle$，故 ${\mathbb{N}}_{\ge 1} \subseteq A_1$。对任意紧凑张量 $T \in V_1\otimes\cdots\otimes V_k$，将 $V_1^{\otimes n}$ 作为 $S_n$-表示分解为不可约直和。Schur–Weyl 对偶中分拆数及重数 $\dim\mathbb S_\lambda(V_1)$ 均为 $n$ 的多项式阶。将 $T^{\otimes n}$ 的第一腿投影到各个不可约直和项，所得非零张量仍在 $S_n$ 对角作用下不变，压缩到各腿支撑空间后属于 $A_1$。每项都是原张量的限制，其直和又能经各腿求和恢复原张量，由此建立 $\underset{\sim}{L}_{A_1}(T) = 1$。

*第二步：逆单调引理与 $A_1$-覆盖性。*设 $a \in A_1$ 为紧凑张量，$d \coloneqq \mathrm{R}_1(a) = \dim V_1$，$G$ 为固定 $a$ 且在 $V_1$ 上不可约的有限群。若 $\pi : V_1 \to W$ 为秩 $r \ge 1$ 的线性映射，记 $b \coloneqq (\pi\otimes I\otimes\cdots\otimes I)a$。因 $\rho_1$ 不可约，对核空间 $K \coloneqq \ker\pi$（维数 $d-r$）在 $G$ 上均匀抽样平移并取交，迭代概率平均论证给出至多 $q \le \frac{d}{r}(1 + \ln d)$ 个群元 $g_1, \dots, g_q \in G$ 使 $\bigcap_{\ell=1}^q \rho_1(g_\ell)K = \{0\}$。由此映射 $v \mapsto (\pi\rho_1(g_1)^{-1}v, \dots, \pi\rho_1(g_q)^{-1}v)$ 单射，存在左逆 $L$ 推出 $a \le \bigoplus_{\ell=1}^q b_\ell$，而由 $G$-不变性每个 $b_\ell$ 均等价于 $b$。对任意 $\phi \in \Delta$ 有 $\phi(a) \le q\phi(b) \le \frac{d}{r}(1+\ln d)\phi(b)$。对 $a^{\otimes n} \in A_1$ 与 $\pi^{\otimes n}$ 施用同一估计后取 $n$ 次根令 $n\to\infty$，彻底消去对数因子，得到精确的 **逆单调不等式**：

$$
\phi(b) \ge \frac{r}{d}\,\phi(a).
$$

现设 $a \le s_0 \oplus s_1$（$a = (L_1\otimes\cdots\otimes L_k)(s_0\oplus s_1)$）。若 $\mathrm{R}_1(s_1) < d$，令 $U \subseteq V_1$ 为 $L_1$ 作用在 $s_1$ 第一腿上的像（$\dim U \le \mathrm{R}_1(s_1)$），取商映射 $\pi : V_1 \to V_1/U$（秩 $r = d - \dim U$），则 $\pi$ 湮灭 $s_1$ 的贡献，故 $b \coloneqq (\pi\otimes I\otimes\cdots\otimes I)a \le s_0$。代入逆单调不等式立得

$$
\phi(s_0) \ge \phi(b) \ge \left(1 - \frac{\mathrm{R}_1(s_1)}{\mathrm{R}_1(a)}\right)\phi(a) \implies 1 \le \frac{\phi(s_0)}{\phi(a)} + \frac{\mathrm{R}_1(s_1)}{\mathrm{R}_1(a)}.
$$

对 $a^{\otimes n}$ 重复即证任意谱点对 $(\phi, \mathrm{R}_1)$ 均以常系数 $\kappa_a(n) \equiv 1$ 满足 $A_1$-覆盖性。

*第三步：连续收缩同伦。*令 $H(\phi, t) \coloneqq F_{\phi^{1-t}\mathrm{R}_1^t}$。由前两步，$H(\phi, t) \in \Delta$ 且满足 $H(\phi, 0) = \phi$、$H(\phi, 1) = \mathrm{R}_1$、$H(\mathrm{R}_1, t) = \mathrm{R}_1$。又因限制映射 $\rho : \Delta \to {\mathbb{R}}^{A_1},\ \psi \mapsto (\psi(a))_{a\in A_1}$ 是从紧空间 $\Delta$ 到 Hausdorff 空间的连续单射（由唯一延拓性），故为到其像上的同胚。因 $(\phi, t) \mapsto (\phi(a)^{1-t}\mathrm{R}_1(a)^t)_{a\in A_1}$ 在 $\Delta \times [0,1]$ 上联合连续，复合 $\rho^{-1}$ 即证 $H$ 联合连续，从而 $\Delta$ 可缩。 $\blacksquare$

> [!IMPORTANT] 推论 17.16（单张量谱像闭区间定理与对数星凸性）
> 1. 对任意复 $k$ 阶张量 $T \in \mathcal{T}_k({\mathbb{C}})$，其渐近谱值像恰为闭区间：
>
> $$
> \Delta(T) = \bigl[\underset{\sim}{\mathrm{Q}}(T),\, \underset{\sim}{\mathrm{R}}(T)\bigr].
> $$
>
>   特别地，矩阵乘法张量的渐近谱为 $\Delta(\langle 2,2,2\rangle) = [4,\, 2^\omega]$，$W$-张量的渐近谱为 $\Delta(W) = [2^{h(1/3)},\, 2]$。
> 2. 记矩形矩阵乘法生成元 $b_1 \coloneqq \langle 2,1,1\rangle,\ b_2 \coloneqq \langle 1,2,1\rangle,\ b_3 \coloneqq \langle 1,1,2\rangle$，则三维对数渐近谱 $\log_2 \Delta(b_1, b_2, b_3) \subset [0, 1]^3$ 关于三个展平秩角点 $(1,1,0),(0,1,1),(1,0,1)$ 均为 **星凸**（star-convex），其对数坐标和的最大值恰为 $\omega$。

**证明.** (1) $\Delta(T)$ 是紧连通空间 $\Delta$ 在连续求值映射 $\widehat{T}$ 下的像，必为 ${\mathbb{R}}$ 中的非空紧连通子集，即闭区间 $[\min\Delta(T),\, \max\Delta(T)]$；再由定理 17.4（结合例 17.5(1) 的间隔性）即得端点恰为 $\underset{\sim}{\mathrm{Q}}(T)$ 与 $\underset{\sim}{\mathrm{R}}(T)$。
(2) 注意每个 $b_j$ 均在各腿上具有不可约对称群（从而落在共同 $A_i$ 中），故沿同伦 $H(\phi, t)$ 有 $\log_2 H(\phi, t)(b_j) = (1-t)\log_2\phi(b_j) + t\log_2\mathrm{R}_i(b_j)$，在对数坐标下恰为连接 $\log_2\phi$ 与展平秩角点的直线段；又 $\langle 2,2,2\rangle = b_1\otimes b_2\otimes b_3$，故 $\omega = \max_{\phi\in\Delta}\sum_{j=1}^3\log_2\phi(b_j)$。 $\blacksquare$

推论 17.16 顺势引出了第 18 章的核心动机：既然渐近谱的对数坐标像 $\log \Delta(T_1,\dots,T_m)$ 具有丰富的连通性与星凸边界结构，便可在其凸包上引入欧氏支撑函数、高斯平均宽度与对偶定价机制，将抽象的谱极值比较转化为定量的高维凸几何不等式。

## 17.4 常见陷阱、算法实现与跨卷贯通

> [!WARNING] 非渐近秩/次秩的非乘积性与渐近谱理论中的三类误区
> 1. **误将单拷贝秩或次秩当作乘性不变量**：普通张量秩与次秩均不满足乘积性。最经典的反例即 $W$-张量：单拷贝下易证 $\mathrm{R}(W) = 3$ 且 $\mathrm{Q}(W) = 1$；但在二次张量幂 $W^{\otimes 2} \in ({\mathbb{C}}^4)^{\otimes 3}$ 中，将基标号为 $e_0=(00),\ e_1=(01),\ e_2=(10),\ e_3=(11)$，展开得
>
> $$
> W^{\otimes 2} = \sum_{\sigma \in S_3} e_{\sigma(0)}\otimes e_{\sigma(1)}\otimes e_{\sigma(2)}
>       + e_0\otimes e_0\otimes e_3 + e_0\otimes e_3\otimes e_0 + e_3\otimes e_0\otimes e_0.
> $$
>
>   利用三次对称极化恒等式
>
> $$
> \begin{aligned}
> 4\sum_{\sigma\in S_3} e_{\sigma(0)}\otimes e_{\sigma(1)}\otimes e_{\sigma(2)}
>     &= (e_0+e_1+e_2)^{\otimes 3} - (e_0+e_1-e_2)^{\otimes 3} \\
>     &\quad - (e_0-e_1+e_2)^{\otimes 3} + (e_0-e_1-e_2)^{\otimes 3},
> \end{aligned}
> $$
>
>   前六项仅需 $4$ 个秩 $1$ 张量即可合成，加上后三项立得 $\mathrm{R}(W^{\otimes 2}) \le 4 + 3 = 7 < 9 = \mathrm{R}(W)^2$；与此同时 $\mathrm{Q}(W^{\otimes 2}) \ge 2 > 1 = \mathrm{Q}(W)^2$。因此，必须先通过 $\lim_{n\to\infty}\mathrm{R}(T^{\otimes n})^{1/n}$ 与 $\lim_{n\to\infty}\mathrm{Q}(T^{\otimes n})^{1/n}$ 完成渐近正则化，才能接入 Strassen 对偶框架。
> 2. **误以为切片秩具有次乘性或超乘性**：切片秩既非次乘（三个单位矩阵切片 $b_1, b_2, b_3$ 的切片秩均为 $1$，而乘积 $\langle 2,2,2\rangle$ 切片秩为 $4 > 1^3$）亦非超乘（$\operatorname{sr}(W)=2$ 但 $\operatorname{sr}(W^{\otimes n}) \le 2^{h(1/3)n + o(n)} \ll 2^n$），唯有取渐近极限后才与 $\min_\theta F^\theta$ 精确吻合。
> 3. **数值算子缩放忽视不稳定轨道的边界敏感性**：对处于开轨道闭包边界的不稳定张量（如 $W \in \overline{\mathrm{GL}_2({\mathbb{C}})^{\times 3}\cdot \mathrm{GHZ}}$，其 Cayley 超行列式为零），一般非对角浮点扰动会令数值脱离零超行列式超曲面，进而被量子 Sinkhorn 迭代指数放大并“漂移”至开轨道极大混合点 $F^{\mathrm{unif}} = 2$；数值验证必须保持轨道不变子结构或监测超行列式退化。

### Python (`numpy`/`scipy`)：支撑泛函、$W^{\otimes 2}$ 秩界与量子 Sinkhorn 缩放

下面的自包含脚本完成三项核心验证：(1) 精确核验 $W^{\otimes 2}$ 的 $7$ 项显式秩分解；(2) 以凸优化计算 $W$、Cap Set 紧张量 $\Phi_3$、$\mathrm{cw}_2$ 与 $\langle 2,2,2\rangle$ 的均匀 Strassen 支撑泛函 $\zeta^{(1/3,1/3,1/3)}$ 及简化 CW 激光法 $\omega$ 上界；(3) 在 $2\times 2\times 2$ 复张量上实现同步量子算子缩放（Quantum Sinkhorn），对给定样例估计通用量子泛函 $F^{(1/3,1/3,1/3)}$ 与渐近秩下界。

```python
import math
import numpy as np
from scipy.optimize import minimize

# (1) Verify explicit rank-7 decomposition of W tensor-squared
W = np.zeros((2, 2, 2))
W[0, 0, 1] = W[0, 1, 0] = W[1, 0, 0] = 1.0
W2 = np.einsum("ijk,abc->iajbkc", W, W).reshape(4, 4, 4)
e0, e1, e2, e3 = np.eye(4)
decomp = [
    (0.25, e0 + e1 + e2, e0 + e1 + e2, e0 + e1 + e2),
    (-0.25, e0 + e1 - e2, e0 + e1 - e2, e0 + e1 - e2),
    (-0.25, e0 - e1 + e2, e0 - e1 + e2, e0 - e1 + e2),
    (0.25, e0 - e1 - e2, e0 - e1 - e2, e0 - e1 - e2),
    (1.0, e0, e0, e3), (1.0, e0, e3, e0), (1.0, e3, e0, e0),
]
W2_rec = sum(c * np.einsum("i,j,k->ijk", a, b, d) for c, a, b, d in decomp)
assert np.allclose(W2, W2_rec, atol=1e-12)
print("W^(x2) rank-7 check err =", float(np.max(np.abs(W2 - W2_rec))))

# (2) Compute Strassen support functional zeta on finite supports
def support_functional(supp, theta=(1.0 / 3, 1.0 / 3, 1.0 / 3)):
    dims = [max(t[ax] for t in supp) + 1 for ax in range(3)]
    def neg_H(logits):
        p = np.exp(logits - np.max(logits))
        p /= np.sum(p)
        val = 0.0
        for ax in range(3):
            marg = np.zeros(dims[ax])
            for idx, tup in enumerate(supp):
                marg[tup[ax]] += p[idx]
            nz = marg[marg > 1e-15]
            val += theta[ax] * (-np.sum(nz * np.log2(nz)))
        return -val
    res = minimize(neg_H, np.zeros(len(supp)), method="BFGS")
    return float(2.0 ** (-res.fun))

supp_W = [(0, 0, 1), (0, 1, 0), (1, 0, 0)]
supp_Phi3 = [(a, b, c) for a in range(3) for b in range(3) for c in range(3) if a + b + c == 2]
supp_cw2 = [(0, i, i) for i in (1, 2)] + [(i, 0, i) for i in (1, 2)] + [(i, i, 0) for i in (1, 2)]
supp_mm2 = [(2 * x + y, 2 * y + z, 2 * z + x) for x in range(2) for y in range(2) for z in range(2)]
zW, zPhi3 = support_functional(supp_W), support_functional(supp_Phi3)
zcw2, zmm2 = support_functional(supp_cw2), support_functional(supp_mm2)
exact_W = 3.0 * (2.0 ** (-2.0 / 3.0))
exact_Phi3 = 3.0 * ((207.0 + 33.0 * math.sqrt(33.0)) ** (1.0 / 3.0)) / 8.0
omega_cw8 = 3.0 * math.log(10.0 * (2.0 ** (2.0 / 3.0)) / 3.0) / math.log(8.0)
assert abs(zW - exact_W) < 1e-6 and abs(zPhi3 - exact_Phi3) < 1e-6
assert abs(zcw2 - 3.0) < 1e-6 and abs(zmm2 - 4.0) < 1e-6 and omega_cw8 < 2.41
print(f"zeta(W)={zW:.6f}, zeta(Phi3)={zPhi3:.6f}, zeta(cw2)={zcw2:.6f}, zeta(<2,2,2>)={zmm2:.6f}")
print(f"Easy CW (q=8) laser bound: omega <= {omega_cw8:.6f}")

# (3) Quantum Operator Scaling (simultaneous Sinkhorn) on 2x2x2 complex tensors
def marginal_rhos(T):
    T = T / np.linalg.norm(T)
    return (np.einsum("ijk,ajk->ia", T, T.conj()),
            np.einsum("ijk,ibk->jb", T, T.conj()),
            np.einsum("ijk,ijc->kc", T, T.conj()))

def quantum_sinkhorn(T, steps=100, damp=0.5):
    cur = T.astype(np.complex128) / np.linalg.norm(T)
    for _ in range(steps):
        mats = []
        for rho in marginal_rhos(cur):
            ev, U = np.linalg.eigh(rho)
            mats.append(U @ np.diag(np.maximum(ev, 1e-12) ** (-0.5 * damp)) @ U.conj().T)
        cur = np.einsum("ai,bj,ck,ijk->abc", mats[0], mats[1], mats[2], cur)
        cur /= np.linalg.norm(cur)
    ent = 0.0
    for rho in marginal_rhos(cur):
        ev = np.linalg.eigvalsh(rho)
        ev = ev[ev > 1e-14]
        ent += float(-np.sum(ev * np.log2(ev)))
    return float(2.0 ** (ent / 3.0))

rng = np.random.default_rng(7)
GHZ = np.zeros((2, 2, 2), dtype=np.complex128)
GHZ[0, 0, 0] = GHZ[1, 1, 1] = 1.0
A = [rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)) for _ in range(3)]
GHZ_skew = np.einsum("ia,jb,kc,abc->ijk", A[0], A[1], A[2], GHZ)
W_diag = np.einsum("ia,jb,kc,abc->ijk", np.diag([1.0, 3.0]), np.diag([2.0, 0.5]), np.diag([0.7, 2.5]), W)
T_rand = rng.normal(size=(2, 2, 2)) + 1j * rng.normal(size=(2, 2, 2))
f_ghz, f_w, f_rand = quantum_sinkhorn(GHZ_skew), quantum_sinkhorn(W_diag), quantum_sinkhorn(T_rand)
assert abs(f_ghz - 2.0) < 1e-6 and abs(f_w - exact_W) < 1e-6 and abs(f_rand - 2.0) < 1e-6
print(f"Quantum Sinkhorn F_unif: Skew-GHZ={f_ghz:.6f}, W-diag={f_w:.6f}, Random={f_rand:.6f}")
```

> [!NOTE] 多维视角与跨卷贯通：从渐近谱到欧氏与算术张量几何
> 1. **与计算机科学及概率大偏差的闭环**：本章将卷九第 20 章的矩阵乘法激光法与卷九第 5 章的 Cap Set 切片秩界统一归入 $\Delta(\mathcal{T}_k)$ 的谱点评估；在技术引擎上，Strassen 支撑泛函与量子泛函的同型分解本质上正是卷七第 7 章型方法（Method of Types）与大偏差原理在经典分布与非交换 Schur–Weyl 表示上的平行实现。
> 2. **向第 18–20 章的推进路径**：本章确立了 $\Delta(\mathcal{T}_k({\mathbb{C}}))$ 的紧性、通用量子谱点与拓扑连通性，同时暴露了通用量子泛函在 $\langle 2,2,2\rangle$ 处停滞于下界 $4$ 的壁垒。第 18 章将在对数渐近谱的凸包上引入欧氏范数、Kempf–Ness 几何与平均宽度定价（呼应卷七第 4 章集中现象），进而于第 19–20 章将阿基米德局部分量与非阿基米德 $p$-进赋值并置，构建算术张量几何与 Adèle 比较机器。

## 本章习题

1. **17.1** **[基础]**  设 $(\mathcal{S}, \oplus, \otimes, \le)$ 为 Strassen 预序半环（特别取 $k$ 阶张量半环 $\mathcal{T}_k({\mathbb{F}})$）。证明对任意正整数 $r \ge 1$ 及任意谱点 $\phi \in \Delta(\mathcal{S})$，单位张量（自然数嵌入元）$\langle r\rangle$ 恒满足 $\phi(\langle r\rangle) = r$；进而证明 $\mathrm{R}(\langle r\rangle) = \underset{\sim}{\mathrm{R}}(\langle r\rangle) = \mathrm{Q}(\langle r\rangle) = \underset{\sim}{\mathrm{Q}}(\langle r\rangle) = r$ 且 $\Delta(\langle r\rangle) = \{r\}$。
2. **17.2** **[基础]**  在非空简单图于不相交并 $\sqcup$、强积 $\boxtimes$ 与补图同态预序 $\le$ 构成的 Strassen 预序半环 $\mathcal{G}$ 中，取 Lovász $\vartheta$ 函数的正交规范表示定义 $\vartheta(G) \coloneqq \min_{\{u_v\},\,\|c\|=1}\max_{v\in V(G)}(c^\top u_v)^{-2}$ 及其对偶半定规划刻画 $\vartheta(G) = \max\{\operatorname{Tr}(J B) : B \succeq 0,\ \operatorname{Tr}(B)=1,\ B_{uv}=0\ \forall\{u,v\}\in E(G)\}$。证明 $\vartheta$ 满足规范化、加性、乘性与单调性，从而 $\vartheta \in \Delta(\mathcal{G})$ 且对一切图 $G$ 有 $\Theta(G) \le \vartheta(G)$。
3. **17.3** **[进阶]**  考察 $3$ 阶 $W$-张量 $W = e_0\otimes e_0\otimes e_1 + e_0\otimes e_1\otimes e_0 + e_1\otimes e_0\otimes e_0 \in ({\mathbb{C}}^2)^{\otimes 3}$。(1) 证明普通次秩 $\mathrm{Q}(W) = 1$（即不存在线性限制将 $W$ 映至 $\langle 2\rangle$）；(2) 证明 $W$ 为紧张量，显式求得 $\zeta^{(1/3,1/3,1/3)}(W) = 2^{h(1/3)} = 3\cdot 2^{-2/3} \approx 1.88988$，并结合对称性与定理 17.8(5) 推出 $\underset{\sim}{\mathrm{Q}}(W) = 2^{h(1/3)} > \mathrm{Q}(W)$。
4. **17.4** **[进阶]**  考察 ${\mathbb{F}}_3$ 上的 Cap Set 张量 $T_{\mathrm{cap}} = \sum_{a+b+c=0 \text{ in }{\mathbb{F}}_3} e_a\otimes e_b\otimes e_c \in ({\mathbb{F}}_3^3)^{\otimes 3}$。(1) 构造显式 $\mathrm{GL}_3({\mathbb{F}}_3)^{\times 3}$ 变换证明 $T_{\mathrm{cap}}$ 等价于简约多项式乘法紧张量 $T_{\Phi_3} = \sum_{a+b+c=2} e_a\otimes e_b\otimes e_c$（$a,b,c \in \{0,1,2\}$）；(2) 用 Lagrange 乘子法显式推导 $\zeta^{(1/3,1/3,1/3)}(T_{\Phi_3}) = \min_{x>0}\frac{1+x+x^2}{x^{2/3}} = \frac{3(207+33\sqrt{33})^{1/3}}{8} \approx 2.75510$，并结合渐近切片秩上界导出 ${\mathbb{F}}_3^n$ 中任意 Cap Set 大小满足 $|A| \le (2.75511 + o(1))^n$。
5. **17.5** **[挑战]**  从凸锥分离与极点视角证明抽象对偶定理的核心分离引擎（Kadison–Dubois 表示定理）：设 $A$ 为含单位元 $1$ 的交换 ${\mathbb{Q}}$-代数，$T \subseteq A$ 为阿基米德预序锥（满足 $T+T\subseteq T$、$T\cdot T\subseteq T$、${\mathbb{Q}}_{\ge 0}\subseteq T$、$-1\notin T$，且对任意 $x\in A$ 存在 $n\in{\mathbb{N}}$ 使 $n \pm x \in T$）。令状态空间 $E \coloneqq \{L \in \operatorname{Hom}_{\mathbb{Q}}(A,{\mathbb{R}}) : L(T) \ge 0,\ L(1) = 1\}$ 赋予弱$^*$拓扑。(1) 证明 $E$ 为紧 Hausdorff 凸集；(2) 若 $f \in A$ 且存在 $\varepsilon \in {\mathbb{Q}}_{>0}$ 使 $f + \varepsilon \notin T$，利用 Hahn–Banach 凸锥分离定理与 Krein–Milman 定理证明存在极点 $L_0 \in \operatorname{ext}(E)$ 使 $L_0(f) < 0$；(3) 证明 $E$ 的每个极点必为代数同态 $L_0(xy) = L_0(x)L_0(y)$，进而导出 Positivstellensatz 刻画。
6. **17.6** **[编程]**  编写自包含 Python（`numpy`/`scipy`）程序，复现五元环图 $C_5$ 的 Shannon 容量精确值 $\Theta(C_5) = \sqrt{5}$：(1) 显式构造强积图 $C_5 \boxtimes C_5$ 中大小为 $5$ 的独立集并程序核验任意两点不相邻，从而确立下界 $\Theta(C_5) \ge \sqrt{5}$；(2) 利用 Lovász 对偶特征值极小化形式 $\vartheta(G) = \min\{\lambda_{\max}(M) : M = M^\top,\ M_{ij} = 1\ \text{对 }i=j\text{ 或 }\{i,j\}\notin E(G)\}$ 数值求解 $\vartheta(C_5)$ 与 $\vartheta(C_7)$，验证 $\vartheta(C_5) = \sqrt{5}$ 及显式伞状正交规范表示，并与奇环解析公式 $\vartheta(C_{2k+1}) = \frac{(2k+1)\cos(\pi/(2k+1))}{1+\cos(\pi/(2k+1))}$ 对照。
