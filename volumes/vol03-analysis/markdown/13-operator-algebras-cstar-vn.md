# 第 13 章 算子代数导引：$C^*$-代数与 von Neumann 代数

> [!TIP] 从点集空间到“非交换拓扑”与“非交换测度论”
> 传统的几何与分析总是先给定一个底空间 $X$，再去研究 $X$ 上的函数或测度。算子代数采取了相反的视角：**不再以底空间的点为出发点，而是直接把可观测量构成的代数作为研究对象。**
>
>   这一视角的起点是交换 Gelfand–Naimark 定理：每一个交换幺 $C^*$-代数 $A$ 都精确等距 $*$-同构于某个紧 Hausdorff 空间上的连续函数代数 $C(\Delta(A))$——换言之，**紧致拓扑被完整编码进了纯代数–范数公理中**。一旦卸下交换律，非交换 $C^*$-代数就成为“非交换拓扑学”，借由 GNS 构造总能忠实表示为 Hilbert 空间上的算子代数；若进一步把范数闭性替换为强/弱算子闭性，便进入 von Neumann 代数对应的“非交换测度论”：双交换子定理将拓扑闭包等同于纯代数的二次交换子 $M''$，而 Murray–von Neumann 分类则在无穷维中揭示了具有**连续维数**的 $\mathrm{II}_1$ 型因子与无迹的 $\mathrm{III}$ 型因子。

## 13.1 交换 Banach 代数与 Gelfand–Naimark 对偶

### 13.1.1 Banach 代数、谱半径公式与 Gelfand–Mazur 定理

> [!NOTE] 定义 13.1（Banach 代数与 $C^*$-代数）
> 1. 复 Banach 空间 $A$ 若装备 $\mathbb{C}$-双线性结合乘法——即满足结合律、对加法的左右分配律以及与复标量乘法的相容性 $\lambda(ab) = (\lambda a)b = a(\lambda b)$——并且对一切 $a, b \in A$ 满足次乘性 $\|ab\| \le \|a\|\,\|b\|$，则称为 **Banach 代数**；若含乘法单位元 $1$ 且 $\|1\| = 1$，则称**幺 Banach 代数**。记 $A^\times$ 为 $A$ 的可逆元群；对 $a \in A$，定义其**谱**与**谱半径**为
>
> $$
> \begin{aligned}
> \sigma_A(a) &\coloneqq \{\lambda \in \mathbb{C} \mid \lambda 1 - a \notin A^\times\}, \\
>       r(a) &\coloneqq \sup_{\lambda \in \sigma_A(a)} |\lambda|.
> \end{aligned}
> $$
> 2. 装备共轭线性对合 $a \mapsto a^*$（满足 $(ab)^* = b^* a^*$ 与 $(a^*)^* = a$）的 Banach 代数 $A$ 称为 **$C^*$-代数**，若范数与对合满足 **$C^*$-恒等式**：
>
> $$
> \|a^* a\| = \|a\|^2 \qquad (\forall a \in A). \tag{13.1}
> $$

$C^*$-恒等式 (13.1) 对范数施加了极强约束：它不仅推出 $\|a^*\| = \|a\|$，而且表明 $C^*$-代数上的范数由其纯代数结构唯一决定（见习题 13.1）。最基本的范例是紧 Hausdorff 空间上的 $C(K)$（对合取复共轭，交换）以及 Hilbert 空间上的 $\mathcal{B}(\mathcal{H})$ 及其任意范数闭 $*$-子代数（可非交换）。

复分析中的 Liouville 定理、Laurent 展开与第 11 章的一致有界性原理，共同构成 Banach 代数谱理论的三个基本定理：

> [!IMPORTANT] 定理 13.2（谱的非空紧性、谱半径公式与 Gelfand–Mazur 定理）
> 设 $A$ 为复幺 Banach 代数，$a \in A$。
>
> 1. **谱的非空紧致性**：$\sigma_A(a)$ 是闭圆盘 $\{\lambda \in \mathbb{C} \mid |\lambda| \le \|a\|\}$ 中的**非空紧子集**。
> 2. **Gelfand–Mazur 定理**：若 $A$ 为除环（每个非零元皆可逆），则 $A \cong \mathbb{C}$（即 $A = \mathbb{C} 1$）。
> 3. **Beurling–Gelfand 谱半径公式**：极限 $\lim_{n\to\infty}\|a^n\|^{1/n}$ 存在且
>
> $$
> r(a) = \lim_{n \to \infty} \|a^n\|^{1/n} = \inf_{n \ge 1} \|a^n\|^{1/n}.
> $$

**证明.** **(1)** 由 Neumann 级数（引理 3.10 在一般 Banach 代数中照常成立），若 $|\lambda| > \|a\|$ 则 $(\lambda 1 - a)^{-1} = \sum_{n=0}^\infty \lambda^{-(n+1)} a^n \in A^\times$，且可逆元集 $A^\times$ 是开集、求逆映射连续。于是 $\sigma_A(a)$ 是闭有界集（故紧致），且预解映射 $R(\lambda) \coloneqq (\lambda 1 - a)^{-1}$ 在开集 $\mathbb{C} \setminus \sigma_A(a)$ 上满足预解恒等式 $R(\lambda) - R(\mu) = (\mu - \lambda)R(\lambda)R(\mu)$。由此对任意 $\varphi \in A^*$，复值函数 $f_\varphi(\lambda) \coloneqq \varphi(R(\lambda))$ 在 $\mathbb{C} \setminus \sigma_A(a)$ 上全纯（导数为 $-\varphi(R(\lambda)^2)$），且当 $|\lambda| \to \infty$ 时 $|f_\varphi(\lambda)| \le \|\varphi\|\,(|\lambda| - \|a\|)^{-1} \to 0$。若 $\sigma_A(a) = \emptyset$，则 $f_\varphi$ 为有界整函数并在无穷远趋零，由第 7 章 Liouville 定理必 $f_\varphi \equiv 0$；再由 Hahn–Banach 点分离（推论 11.3(2)）迫使 $R(\lambda) \equiv 0$，与 $(\lambda 1 - a)R(\lambda) = 1 \neq 0$ 矛盾。故 $\sigma_A(a) \neq \emptyset$。

  **(2)** 任取 $a \in A$，由 (1) 存在 $\lambda_0 \in \sigma_A(a)$。因 $a - \lambda_0 1$ 不可逆且 $A$ 为除环，必有 $a - \lambda_0 1 = 0$，即 $a = \lambda_0 1$。故 $\lambda \mapsto \lambda 1$ 给出等距同构 $\mathbb{C} \xrightarrow{\sim} A$。

  **(3)** 一方面，对任意 $\lambda \in \sigma_A(a)$ 与 $n \ge 1$，分解 $\lambda^n 1 - a^n = (\lambda 1 - a)\sum_{k=0}^{n-1} \lambda^{n-1-k} a^k$ 知 $\lambda^n \in \sigma_A(a^n)$，由 (1) 得 $|\lambda|^n \le \|a^n\|$，取上确界即 $r(a) \le \|a^n\|^{1/n}$，从而 $r(a) \le \inf_{n\ge 1}\|a^n\|^{1/n} \le \liminf_{n\to\infty}\|a^n\|^{1/n}$。另一方面，任取 $\varphi \in A^*$，函数 $f_\varphi(\lambda) = \varphi((\lambda 1 - a)^{-1})$ 在环形外域 $|\lambda| > r(a)$ 上全纯，且在 $|\lambda| > \|a\|$ 上等于收敛的 Laurent 级数 $\sum_{n=0}^\infty \lambda^{-(n+1)}\varphi(a^n)$。由第 7 章 Laurent 展开唯一性，该级数必在*整个* $|\lambda| > r(a)$ 上收敛。于是对任意固定的 $|\lambda| > r(a)$，一般项趋零：$\sup_{n\ge 0} |\varphi(\lambda^{-n} a^n)| < \infty$ 对一切 $\varphi \in A^*$ 成立。将一致有界性原理（定理 11.5）施于二次对偶族 $\{J(\lambda^{-n} a^n)\} \subseteq A^{**}$，立即得到常数 $M_\lambda < \infty$ 使 $\|\lambda^{-n} a^n\| \le M_\lambda$（$\forall n$），即 $\|a^n\|^{1/n} \le M_\lambda^{1/n} |\lambda|$。令 $n \to \infty$ 得 $\limsup_{n\to\infty}\|a^n\|^{1/n} \le |\lambda|$；由 $|\lambda| > r(a)$ 任意性即得 $\limsup_{n\to\infty}\|a^n\|^{1/n} \le r(a)$。 $\blacksquare$

### 13.1.2 极大理想空间与交换 Gelfand–Naimark 定理

现在设 $A$ 为**交换**复幺 Banach 代数。定义其**特征标空间（极大理想空间 / Gelfand 谱）**：

$$
\Delta(A) \coloneqq \bigl\{\chi : A \to \mathbb{C} \;\big|\; \chi \text{ 为非零代数同态}\bigr\}.
$$

注意我们甚至*无需事先假设 $\chi$ 连续*：因为任意 $\chi \in \Delta(A)$ 必满足 $\chi(1) = 1$ 且 $a - \chi(a)1 \in \ker\chi$ 必不可逆（否则 $1 \in \ker\chi$），故 $\chi(a) \in \sigma_A(a)$，立得自动连续界 $|\chi(a)| \le r(a) \le \|a\|$ 且 $\|\chi\|_{A^*} = 1$。而且映射 $\chi \mapsto \ker\chi$ 建立起 $\Delta(A)$ 与 $A$ 的全体极大理想 $\operatorname{Max}(A)$ 之间的一一对应（若 $\mathfrak{m}$ 为极大理想，其闭包因与可逆元开球 $B_1(1)$ 不交 故仍为真理想，因此 $\mathfrak{m}$ 自动闭；商空间 $A/\mathfrak{m}$ 为 Banach 域，由 Gelfand–Mazur 定理 13.2(2) 得 $A/\mathfrak{m} \cong \mathbb{C}$，商投影即为对应特征标 $\chi$）。

进一步，$\Delta(A)$ 作为对偶闭单位球 $B_{A^*}$ 中的子集，由条件 $\chi(1) = 1$ 与 $\chi(ab) - \chi(a)\chi(b) = 0$（$\forall a, b \in A$）截出，因而在弱$^*$ 拓扑 $\sigma(A^*, A)$ 下必为闭集——由 Banach–Alaoglu 定理（定理 11.12），**$\Delta(A)$ 是非空紧致 Hausdorff 空间**。定义 **Gelfand 变换** $\Gamma : A \to C(\Delta(A))$ 为

$$
\Gamma(a)(\chi) = \widehat{a}(\chi) \coloneqq \chi(a) \qquad (a \in A,\; \chi \in \Delta(A)).
$$

易见 $\Gamma$ 是压缩代数同态，且值域精确复现谱：$\widehat{a}(\Delta(A)) = \sigma_A(a)$、$\|\widehat{a}\|_\infty = r(a)$。当 $A$ 进一步是交换 $C^*$-代数时，Gelfand 变换成为等距 $*$-同构：

> [!IMPORTANT] 定理 13.3（交换 Gelfand–Naimark 定理）
> 设 $A$ 为**交换幺 $C^*$-代数**。则 Gelfand 变换
>
> $$
> \Gamma : A \xrightarrow{\;\sim\;} C\bigl(\Delta(A)\bigr), \qquad a \longmapsto \widehat{a}
> $$
>
>   是等距 $*$-同构（即 $\widehat{a^*} = \overline{\widehat{a}}$ 且 $\|\widehat{a}\|_\infty = \|a\|$）。

**证明.** 分三步检验 $\Gamma$ 保对合、保距且满射：

  **第一步（自伴元谱实与保对合）**：任取自伴元 $a = a^* \in A$ 与特征标 $\chi \in \Delta(A)$，记 $\chi(a) = \alpha + i\beta$（$\alpha, \beta \in \mathbb{R}$）。对任意实数 $t \in \mathbb{R}$，利用 $|\chi(\cdot)| \le \|\cdot\|$ 与 $C^*$-恒等式 (13.1) 估算：
  
$$
\begin{aligned}
\alpha^2 + (\beta + t)^2
    &= |\chi(a + i t 1)|^2 \le \|a + i t 1\|^2 \\
    &= \|(a - i t 1)(a + i t 1)\| = \|a^2 + t^2 1\| \le \|a\|^2 + t^2.
\end{aligned}
$$

  消去两边 $t^2$ 得 $2\beta t \le \|a\|^2 - \alpha^2 - \beta^2$ 对一切 $t \in \mathbb{R}$ 成立，迫使 $\beta = 0$，即 $\chi(a) \in \mathbb{R}$。对一般元素 $b \in A$，拆解为自伴实部与虚部 $b = a_1 + i a_2$（$a_1 = \frac{b+b^*}{2},\, a_2 = \frac{b-b^*}{2i}$），立得 $\chi(b^*) = \chi(a_1) - i\chi(a_2) = \overline{\chi(b)}$，故 $\widehat{b^*} = \overline{\widehat{b}}$。

  **第二步（等距性）**：若 $a = a^*$，由 $C^*$-恒等式得 $\|a^2\| = \|a^* a\| = \|a\|^2$，归纳得 $\|a^{2^k}\| = \|a\|^{2^k}$，代入定理 13.2(3) 的谱半径公式立得 $r(a) = \lim_{k\to\infty}\|a^{2^k}\|^{2^{-k}} = \|a\|$。于是对任意 $b \in A$，因 $b^* b$ 自伴，
  
$$
\begin{aligned}
\|\widehat{b}\|_\infty^2
    &= \|\overline{\widehat{b}}\,\widehat{b}\|_\infty
     = \|\widehat{b^* b}\|_\infty \\
    &= r(b^* b) = \|b^* b\| = \|b\|^2,
\end{aligned}
$$

  故 $\|\widehat{b}\|_\infty = \|b\|$。等距性自动保证 $\Gamma$ 单射且像 $\Gamma(A)$ 在 $C(\Delta(A))$ 中范数闭。

  **第三步（满射性）**：$\Gamma(A) \subseteq C(\Delta(A))$ 是含常函数 $\mathbf{1} = \widehat{1}$、对复共轭封闭（第一步）且分离 $\Delta(A)$ 点的闭子代数（若 $\chi_1 \neq \chi_2$ 则必存在 $a \in A$ 使 $\widehat{a}(\chi_1) \neq \widehat{a}(\chi_2)$）。由复数版 Stone–Weierstrass 定理（定理 2.21 及第 2.3 节陷阱注记），$\Gamma(A) = C(\Delta(A))$。 $\blacksquare$

调用**卷一第 3 章**的范畴等价语言，交换 Gelfand–Naimark 定理给出了代数与拓扑之间的**逆变范畴等价**（记 $\mathbf{CommC^*_1}$ 为交换幺 $C^*$-代数与保单位 $*$-同态范畴，并纳入退化零代数 $\{0\}$ 作为终对象，其中 $1 = 0$、$\Delta(\{0\}) = \emptyset$，以与始对象 $\emptyset \in \mathbf{cHaus}$ 对应）：

![矢量示意图](./figures/tikz-92bee0dd27.svg)

其中紧 Hausdorff 空间上的连续映射 $\phi : K_1 \to K_2$ 精确对应拉回 $*$-同态 $\phi^* : C(K_2) \to C(K_1)$，而空集 $\emptyset$ 对应零代数 $\{0\}$、单点空间对应 $\mathbb{C}$、闭子集对应闭理想商、开子集 $U \subseteq K$ 对应闭理想 $C_0(U) \trianglelefteq C(K)$；特别地，局部紧 Hausdorff 空间 $U$ 的紧化 $K$ 对应于以 $C_0(U)$ 为本质理想的交换幺扩张 $C(K)$，这构成了非交换几何的出发点。

作为直接推论，即便在**非交换**幺 $C^*$-代数 $A$ 中，任意单个**正规元** $a$（满足 $a^* a = a a^*$）与 $1$ 生成的闭 $*$-子代数 $C^*(1, a)$ 都是交换的，且求值映射 $\chi \mapsto \chi(a)$ 将 $\Delta(C^*(1, a))$ 同胚映为 $\sigma_A(a)$（注：含同一单位元的 $C^*$-子代数中的谱与大代数谱相等，称为**谱不变性**）。这里可直接验证所需的谱不变性。若 $\lambda=\chi(a)$，在 $\Delta(C^*(1,a))$ 上取 $f_n=\max\{0,1-n|\widehat a-\lambda|\}$，其原像 $b_n$ 满足 $\|b_n\|=1$ 且 $\|(a-\lambda 1)b_n\|\le 1/n$，所以 $a-\lambda 1$ 在 $A$ 中不可逆。反向包含显然，而特征标由它在 $a$ 上的值唯一决定。由此得到第 12.3 节所调用的**连续函数演算**：

> [!IMPORTANT] 推论 13.4（连续函数演算）
> 设 $a$ 为幺 $C^*$-代数 $A$ 中的正规元。存在唯一的等距 $*$-同构
>
> $$
> \Phi_a : C\bigl(\sigma_A(a)\bigr) \xrightarrow{\;\sim\;} C^*(1, a) \subseteq A, \qquad f \longmapsto f(a),
> $$
>
>   将恒等函数 $z \mapsto z$ 映为 $a$、常函数 $1$ 映为 $1$，并满足**谱映射定理** $\sigma_A(f(a)) = f(\sigma_A(a))$。

## 13.2 非交换 $C^*$-代数、态与 GNS 表示构造

一旦放弃交换律，$\Delta(A)$ 甚至可能是空集（例如 $M_n(\mathbb{C})$（$n \ge 2$）不存在非零的到 $\mathbb{C}$ 的代数同态）。取代特征标成为非交换“点”的对象，是**态**（states）与 Hilbert 空间表示。

### 13.2.1 正元、正泛函与态空间

> [!NOTE] 定义 13.5（正元、正泛函与态）
> 设 $A$ 为幺 $C^*$-代数。
>
> 1. 元素 $a \in A$ 称为**正元**（positive element），记 $a \ge 0$，若 $a = a^*$ 且 $\sigma_A(a) \subseteq [0, \infty)$。由推论 13.4 施加函数 $\sqrt{t}$，正元等价于存在唯一正平方根 $a^{1/2} \ge 0$ 使 $a = (a^{1/2})^2$，也等价于 $a = b^* b$，其中 $b \in A$。
> 2. 线性泛函 $\omega : A \to \mathbb{C}$ 称为**正泛函**，若对一切 $a \in A$ 均有 $\omega(a^* a) \ge 0$。若正泛函还满足归一化条件 $\omega(1) = 1$，则称 $\omega$ 为 $A$ 上的**态**（state）。全体态构成 $B_{A^*}$ 中的弱$^*$ 紧凸子集 $\mathcal{S}(A)$，其 Krein–Milman 极点（定理 11.20）称为**纯态**（pure states）。

说明为何 $b^*b$ 总是正元。对自伴元 $x$，由连续函数演算知 $x\ge0$ 等价于某个 $r\ge0$ 满足 $\|r1-x\|\le r$，故正元对加法封闭。取 $h=\max\{-b^*b,0\}$（连续函数演算），令 $c=bh$，则 $c^*c=-h^3\le0$。又 $cc^*$ 与 $c^*c$ 的非零谱相同，故 $cc^*\le0$（若 $1-uv$ 可逆，则 $(1-vu)^{-1}=1+v(1-uv)^{-1}u$）。写 $c=x+iy$，其中 $x,y$ 自伴，则 $0\ge c^*c+cc^*=2(x^2+y^2)\ge0$，从而 $h=0$，即 $b^*b\ge0$。

正泛函在幺 $C^*$-代数上具有三条基本性质：(1) **半内积 Cauchy–Schwarz 不等式**：$|\omega(a^* b)|^2 \le \omega(a^* a)\,\omega(b^* b)$ 且 $\omega(a^*) = \overline{\omega(a)}$（由 $\omega((a + t b)^*(a + tb)) \ge 0$ 对任意 $t \in \mathbb{C}$ 成立立得）；(2) **自动有界**：$\|\omega\|_{A^*} = \omega(1)$（证：对任意 $a \in A$，因 $\|a\|^2 1 - a^* a \ge 0$ 有 $\omega(a^* a) \le \|a\|^2 \omega(1)$，结合 $|\omega(a)|^2 = |\omega(1^* a)|^2 \le \omega(1)\,\omega(a^* a) \le \|a\|^2 \omega(1)^2$ 即得）；(3) **关键左乘控制界**：对一切 $a, b \in A$，

$$
\omega(b^* a^* a b) \le \|a\|^2\,\omega(b^* b) \tag{13.2}
$$

（证：对固定 $b$，泛函 $\tilde\omega(x) \coloneqq \omega(b^* x b)$ 仍为正泛函，故由 (2) 立得 $\tilde\omega(a^* a) \le \|a^* a\|\,\tilde\omega(1) = \|a\|^2\,\omega(b^* b)$）。

### 13.2.2 GNS 构造与非交换 Gelfand–Naimark 定理

给定可观测量代数 $A$ 和态 $\omega$，可以在酉等价意义下唯一重构实现该态的循环表示，这就是算子代数中的 **GNS 构造**：

> [!IMPORTANT] 定理 13.6（GNS 表示构造定理（Gelfand–Naimark–Segal））
> 设 $\omega$ 为幺 $C^*$-代数 $A$ 上的任意态。则存在三元组 $(\mathcal{H}_\omega, \pi_\omega, \Omega_\omega)$，其中 $\mathcal{H}_\omega$ 为 Hilbert 空间，$\pi_\omega : A \to \mathcal{B}(\mathcal{H}_\omega)$ 为保单位 $*$-同态（称为**表示**），$\Omega_\omega \in \mathcal{H}_\omega$ 为单位**循环向量**（即 $\overline{\pi_\omega(A)\Omega_\omega} = \mathcal{H}_\omega$），使得
>
> $$
> \omega(a) = \langle \Omega_\omega,\, \pi_\omega(a)\Omega_\omega\rangle \qquad (\forall a \in A).
> $$
>
>   而且此三元组在酉等价意义下唯一。

**证明.** **第一步（构造左核理想 $N_\omega$ 与 Hilbert 空间 $\mathcal{H}_\omega$）**：定义零空间
  
$$
N_\omega \coloneqq \bigl\{a \in A \;\big|\; \omega(a^* a) = 0\bigr\}.
$$

  由 Cauchy–Schwarz 不等式 $|\omega(c^* a)|^2 \le \omega(c^* c)\,\omega(a^* a)$ 知 $a \in N_\omega \iff \forall c \in A,\,\omega(c^* a) = 0$，故 $N_\omega$ 为闭线性子空间；再由式 (13.2)，若 $a \in N_\omega$ 且 $b \in A$ 任意，则 $0 \le \omega((ba)^*(ba)) = \omega(a^* b^* b a) \le \|b\|^2\,\omega(a^* a) = 0$，故 $ba \in N_\omega$，即 **$N_\omega$ 是 $A$ 的闭左理想**。

  在商向量空间 $A / N_\omega$ 上定义半双线性型（第一变元共轭线性、第二变元线性）：
  
$$
\bigl\langle [a],\, [b]\bigr\rangle \coloneqq \omega(a^* b) \qquad \bigl([a] = a + N_\omega,\; [b] = b + N_\omega\bigr).
$$

  由 $N_\omega$ 的等价刻画立知该内积与代表元选取无关，且 $\langle [a], [a]\rangle = \omega(a^* a) = 0 \iff a \in N_\omega \iff [a] = 0$，故 $A / N_\omega$ 是严格的内积空间。取其完备化即得 Hilbert 空间 $\mathcal{H}_\omega \coloneqq \overline{A / N_\omega}$。

  **第二步（构造左乘表示 $\pi_\omega$ 与循环向量 $\Omega_\omega$）**：对每个 $a \in A$，先在稠密子空间 $A / N_\omega$ 上定义左乘算子 $\pi_\omega(a)[b] \coloneqq [a b]$。因 $N_\omega$ 为左理想，该定义与 $b$ 的代表元无关；且由式 (13.2)：
  
$$
\begin{aligned}
\bigl\|\pi_\omega(a)[b]\bigr\|^2
    &= \omega\bigl((ab)^*(ab)\bigr) = \omega(b^* a^* a b) \\
    &\le \|a\|^2\,\omega(b^* b) = \|a\|^2\,\bigl\|[b]\bigr\|^2.
\end{aligned}
$$

  故 $\pi_\omega(a)$ 连续且范数 $\le \|a\|$，唯一连续延拓为有界算子 $\pi_\omega(a) \in \mathcal{B}(\mathcal{H}_\omega)$。直接校验代数同态性与对合相容性：$\pi_\omega(a_1 a_2)[b] = [a_1 a_2 b] = \pi_\omega(a_1)\pi_\omega(a_2)[b]$，且
  
$$
\begin{aligned}
\bigl\langle \pi_\omega(a)[b],\, [c]\bigr\rangle
    &= \omega\bigl((ab)^* c\bigr) = \omega(b^* a^* c) \\
    &= \bigl\langle [b],\, \pi_\omega(a^*)[c]\bigr\rangle,
\end{aligned}
$$

  故 $\pi_\omega(a)^* = \pi_\omega(a^*)$。取 $\Omega_\omega \coloneqq [1] \in \mathcal{H}_\omega$，则 $\|\Omega_\omega\|^2 = \omega(1) = 1$，$\pi_\omega(A)\Omega_\omega = A / N_\omega$ 在 $\mathcal{H}_\omega$ 中稠密（循环性），且
  
$$
\langle \Omega_\omega,\, \pi_\omega(a)\Omega_\omega\rangle = \bigl\langle [1],\, [a]\bigr\rangle = \omega(1^* a) = \omega(a).
$$

  **第三步（酉唯一性）**：若 $(\mathcal{H}', \pi', \Omega')$ 亦满足条件，在稠密子空间 $\pi_\omega(A)\Omega_\omega$ 上令 $U(\pi_\omega(a)\Omega_\omega) \coloneqq \pi'(a)\Omega'$。因 $\|\pi'(a)\Omega'\|^2 = \langle \Omega', \pi'(a^*a)\Omega'\rangle = \omega(a^*a) = \|\pi_\omega(a)\Omega_\omega\|^2$，$U$ 良定义且等距，延拓为酉算子 $U : \mathcal{H}_\omega \xrightarrow{\sim} \mathcal{H}'$ 满足 $U\pi_\omega(a)U^* = \pi'(a)$ 与 $U\Omega_\omega = \Omega'$。 $\blacksquare$

更进一步可以证明（此处简记）：GNS 表示 $\pi_\omega$ 是**不可约的**（不存在非平凡闭不变子空间，等价于交换子 $\pi_\omega(A)' = \mathbb{C} I$），当且仅当 $\omega$ 是态空间 $\mathcal{S}(A)$ 的极点（**纯态**）。将全部态的 GNS 表示作直和，即可得到非交换 $C^*$-代数的基本表示定理：

> [!IMPORTANT] 定理 13.7（非交换 Gelfand–Naimark 嵌入定理）
> 任意幺 $C^*$-代数 $A$ 均等距 $*$-同构于某个 Hilbert 空间 $\mathcal{H}$ 上 $\mathcal{B}(\mathcal{H})$ 的一个范数闭 $*$-子代数。

**证明.** 先证：对任意 $a \in A$，存在态 $\omega_a \in \mathcal{S}(A)$ 使 $\omega_a(a^* a) = \|a\|^2$。事实上，考虑自伴元 $h \coloneqq a^* a$ 生成的交换 $C^*$-子代数 $B = C^*(1, h)$；由定理 13.3，存在特征标 $\chi \in \Delta(B)$ 使 $\chi(h) = \|h\| = \|a\|^2$ 且 $\|\chi\| = \chi(1) = 1$。借 Hahn–Banach 定理（推论 11.3(1)）将 $\chi$ 保范延拓为 $\omega_a \in A^*$，使 $\|\omega_a\| = \omega_a(1) = 1$。验证 $\omega_a$ 必为正泛函（态）：先对任意自伴元 $x = x^*$ 记 $\omega_a(x) = \alpha + i\beta$，如定理 13.3 第一步比较 $|\omega_a(x + it1)|^2 \le \|x + it1\|^2 \le \|x\|^2 + t^2$（$\forall t \in \mathbb{R}$）得 $\beta = 0$，即 $\omega_a(x) \in \mathbb{R}$；再对任意正元 $0 \le y \le 1$，有 $\|1 - y\| \le 1$，故 $1 - \omega_a(y) = \omega_a(1 - y) \le 1 \implies \omega_a(y) \ge 0$。因此 $\omega_a \in \mathcal{S}(A)$，且对应 GNS 表示满足
  
$$
\|\pi_{\omega_a}(a)\|^2 \ge \|\pi_{\omega_a}(a)\Omega_{\omega_a}\|^2 = \omega_a(a^* a) = \|a\|^2.
$$

  最后构造**泛表示**：取 Hilbert 直和 $\mathcal{H} \coloneqq \bigoplus_{\omega \in \mathcal{S}(A)} \mathcal{H}_\omega$ 与 $\pi(a) \coloneqq \bigoplus_{\omega \in \mathcal{S}(A)} \pi_\omega(a) \in \mathcal{B}(\mathcal{H})$。由于 $\|\pi_\omega(a)\| \le \|a\|$ 对一切 $\omega$ 成立且在 $\omega_a$ 处取到下界 $\|a\|$，故 $\|\pi(a)\| = \sup_{\omega\in\mathcal{S}(A)}\|\pi_\omega(a)\| = \|a\|$。因此 $\pi : A \hookrightarrow \mathcal{B}(\mathcal{H})$ 是等距 $*$-同态，其像在 $\mathcal{B}(\mathcal{H})$ 中范数闭。 $\blacksquare$

## 13.3 算子拓扑谱系、von Neumann 双交换子定理与因子分类掠影

$C^*$-代数只要求范数闭，常常缺少足够的投影（例如 $C([0,1])$ 除 $0, 1$ 外没有其他投影），因此无法在其内部执行 Borel 函数演算。转向更粗的算子拓扑，我们便转向 **von Neumann 代数**（又称 $W^*$-代数）。

### 13.3.1 $\mathcal{B}(\mathcal{H})$ 上的算子拓扑谱系

在无穷维 $\mathcal{B}(\mathcal{H})$ 上，除一致算子范数外，最重要还有三种局部凸拓扑：

  
  
  
**表 13.1：$\mathcal{B}(\mathcal{H})$ 上四大算子拓扑速览（严格粗细链：$\text{WOT} \subsetneq \text{超弱} \subsetneq \text{范数}$ 且 $\text{WOT} \subsetneq \text{SOT} \subsetneq \text{范数}$）**

  
  
| 拓扑名称 | 生成半范数族 / 收敛判准（$T_\alpha \to T$） | 典型性质与连续性 |
| --- | --- | --- |
| **范数拓扑** | $\\|T_\alpha - T\\| \to 0$ | 乘法、对合均联合连续；定义 $C^*$-代数 |
| **强算子拓扑**（SOT） | $\forall x \in \mathcal{H},\; \\|(T_\alpha - T)x\\| \to 0$ | 乘法在有界球上联合连续；**对合不连续** |
| **弱算子拓扑**（WOT） | $\forall x, y \in \mathcal{H},\; \|\langle y, (T_\alpha - T)x\rangle\| \to 0$ | 对合连续；有界闭球 WOT-紧（Alaoglu） |
| **超弱（$\sigma$-弱）拓扑** | $\forall \sum\\|x_n\\|^2, \sum\\|y_n\\|^2 < \infty,\; \|\sum\langle y_n, (T_\alpha-T)x_n\rangle\|\to 0$ | 恰为 $\mathcal{B}(\mathcal{H}) \cong \mathcal{S}_1(\mathcal{H})^*$ 上的弱$^*$ 拓扑 $\sigma(\mathcal{B}(\mathcal{H}), \mathcal{S}_1(\mathcal{H}))$ |

  

> [!WARNING] 算子拓扑辨析：单边移位表明 SOT 中对合 $T \mapsto T^*$ 不连续
> 在 $\mathcal{H} = \ell^2(\mathbb{N})$ 上考察右移位算子 $S$ 与其伴随左移位 $S^*$（例 12.7）：
>
> - 对任意 $x = (x_1, x_2, \dots) \in \ell^2(\mathbb{N})$，$\|(S^*)^n x\|^2 = \sum_{k=n+1}^\infty |x_k|^2 \to 0$，故 $(S^*)^n \to 0$ **在 SOT 中成立**（但 $\|(S^*)^n\| = 1$，故不按范数收敛）。
> - 然而取伴随后得 $S^n$：因 $\|S^n x\| = \|x\|$ 对一切 $n$ 恒成立，**$S^n$ 在 SOT 中不收敛于 $0$**。可见伴随映射 $T \mapsto T^*$ 在 SOT 下**不连续**；与此同时，对任意 $x, y \in \ell^2$ 均有 $|\langle y, S^n x\rangle| = |\langle (S^*)^n y, x\rangle| \to 0$，即 $S^n \to 0$ **在 WOT 中成立**，展现 $\text{WOT} \subsetneq \text{SOT} \subsetneq \text{Norm}$ 的严格分离。

### 13.3.2 von Neumann 双交换子定理与 Kaplansky 稠密性定理

对任意子集 $\mathcal{M} \subseteq \mathcal{B}(\mathcal{H})$，定义其**交换子**（commutant）为

$$
\mathcal{M}' \coloneqq \bigl\{T \in \mathcal{B}(\mathcal{H}) \;\big|\; TA = AT,\; \forall A \in \mathcal{M}\bigr\},
$$

以及**双交换子**（bicommutant） $\mathcal{M}'' \coloneqq (\mathcal{M}')'$。若 $\mathcal{M}$ 自伴（$A \in \mathcal{M} \Rightarrow A^* \in \mathcal{M}$），则 $\mathcal{M}'$ 必为含 $I$ 的 WOT-闭（从而 SOT-闭、范数闭）$*$-子代数。von Neumann 证明了以下将代数交换子与算子拓扑闭包联系起来的定理：

> [!IMPORTANT] 定理 13.8（von Neumann 双交换子定理）
> 设 $M \subseteq \mathcal{B}(\mathcal{H})$ 为含单位元 $I$ 的 $*$-子代数。则以下三条等价：
>
> 1. **纯代数刻画**：$M = M''$；
> 2. **强算子闭**：$M$ 在 SOT 下闭；
> 3. **弱算子闭**：$M$ 在 WOT 下闭（等价于超弱闭）。
>
>   满足上述等价条件的 $M$ 称为 **von Neumann 代数**；一般地，对任意含 $I$ 的 $*$-子代数 $M$ 恒有 $\overline{M}^{\mathrm{SOT}} = \overline{M}^{\mathrm{WOT}} = M''$。

**证明.** 由定义立见 $M \subseteq \overline{M}^{\mathrm{SOT}} \subseteq \overline{M}^{\mathrm{WOT}} \subseteq M''$（因 $M''$ 作为 $M'$ 的交换子自动 WOT-闭）。因此全部等价性归结为证明唯一的关键包含关系：$M'' \subseteq \overline{M}^{\mathrm{SOT}}$。

  任取 $T \in M''$、有限向量组 $x_1, \dots, x_n \in \mathcal{H}$ 与 $\varepsilon > 0$，我们必须寻找 $A \in M$ 使 $\sum_{k=1}^n \|(A - T)x_k\|^2 < \varepsilon^2$。

  **第一步（$n = 1$ 的不变子空间引理）**：对单个向量 $x \in \mathcal{H}$，令闭子空间 $K \coloneqq \overline{M x} \subseteq \mathcal{H}$，记正交投影 $P_K \in \mathcal{B}(\mathcal{H})$。对任意 $B \in M$，显然 $B(K) \subseteq K$；又因 $M$ 对伴随封闭，$B^* \in M$ 也保持 $K$ 不变，从而 $B(K^\perp) \subseteq K^\perp$。由此推出对一切 $B \in M$ 有 $B P_K = P_K B P_K = P_K B$，即 **$P_K \in M'$**。既然 $T \in M''$，必有 $T P_K = P_K T$，故 $T(K) \subseteq K$。又因 $I \in M$，有 $x = Ix \in K$，从而 $Tx \in K = \overline{M x}$——于是存在 $A \in M$ 使 $\|Ax - Tx\| < \varepsilon$。

  **第二步（$n$ 重对角放大技巧 / Amplification）**：构造直和空间 $\widetilde{\mathcal{H}} \coloneqq \mathcal{H}^{\oplus n}$、向量 $\tilde{x} \coloneqq (x_1, \dots, x_n) \in \widetilde{\mathcal{H}}$，以及对角嵌入的含幺 $*$-子代数
  
$$
\begin{aligned}
\widetilde{M} &\coloneqq \bigl\{A^{\oplus n} = \operatorname{diag}(A, \dots, A) \;\big|\; A \in M\bigr\}
      \subseteq \mathcal{B}(\widetilde{\mathcal{H}}).
\end{aligned}
$$

  将 $\mathcal{B}(\widetilde{\mathcal{H}})$ 中的任意算子写成 $n \times n$ 算子矩阵 $S = (S_{jk})_{1\le j, k\le n}$（$S_{jk} \in \mathcal{B}(\mathcal{H})$）。直接乘积比较立见
  
$$
\begin{aligned}
S A^{\oplus n} = A^{\oplus n} S \; (\forall A \in M)
    &\iff S_{jk} A = A S_{jk} \; (\forall j, k,\; \forall A \in M) \\
    &\iff S_{jk} \in M'\; (\forall j, k).
\end{aligned}
$$

  现在考察 $T^{\oplus n} = \operatorname{diag}(T, \dots, T)$（$T \in M''$）：因 $T$ 与每一个 $S_{jk} \in M'$ 交换，故 $T^{\oplus n}$ 与一切 $S \in (\widetilde{M})'$ 交换，即 **$T^{\oplus n} \in (\widetilde{M})''$**。对三元组 $(\widetilde{\mathcal{H}}, \widetilde{M}, \tilde{x})$ 施加第一步，立即存在 $A \in M$ 使
  
$$
\sum_{k=1}^{n} \|A x_k - T x_k\|^2 = \bigl\|A^{\oplus n}\tilde{x} - T^{\oplus n}\tilde{x}\bigr\|_{\widetilde{\mathcal{H}}}^2 < \varepsilon^2.
$$

  这就证明了 $T \in \overline{M}^{\mathrm{SOT}}$。同一论证对可数直和及平方可和向量族 $(x_k)$ 仍成立，因为交换性可逐个矩阵元检验。于是 $\sum_k\|(A-T)x_k\|^2$ 可任意小，配合 Cauchy–Schwarz 不等式便同时控制有限多个超弱半范数（把各向量族并成一列）。故超弱闭包也等于 $M''$。 $\blacksquare$

与双交换子定理配套的 Kaplansky 稠密性定理进一步保证，SOT 逼近可以在**不放大算子范数**的前提下完成：

> [!IMPORTANT] 定理 13.9（Kaplansky 稠密性定理）
> 设 $M \subseteq \mathcal{B}(\mathcal{H})$ 为 $*$-子代数，$\overline{M} = \overline{M}^{\mathrm{SOT}}$ 为其强算子闭包。则 $M$ 的闭单位球 $B_M = \{A \in M \mid \|A\| \le 1\}$ 在 $\overline{M}$ 的闭单位球 $B_{\overline{M}}$ 中关于 SOT 稠密；同样，$M$ 中的自伴单位球也在 $\overline{M}$ 的自伴单位球中 SOT 稠密。

### 13.3.3 因子与 Murray–von Neumann 分类掠影

任意交换 von Neumann 代数（在可分 Hilbert 空间上）皆同构于某测度空间的 $L^\infty(X, \mu)$（验证了“von Neumann 代数 = 非交换测度论”，参见习题 13.4）；与之相对，中心平凡的 von Neumann 代数称为**因子**（factors），它们构成一般 von Neumann 代数分解的基本单元。

> [!NOTE] 定义 13.10（中心、因子与投影等价）
> 设 $M \subseteq \mathcal{B}(\mathcal{H})$ 为 von Neumann 代数，其**中心**为 $Z(M) \coloneqq M \cap M'$。若 $Z(M) = \mathbb{C} I$，则称 $M$ 为**因子**（factor）。在 $M$ 的投影格 $\mathcal{P}(M) = \{p \in M \mid p^2 = p = p^*\}$ 上定义 **Murray–von Neumann 等价**：$p \sim q$ 当且仅当存在部分等距 $v \in M$ 使 $v^* v = p$ 且 $v v^* = q$；据此在 $\mathcal{P}(M)$ 上定义预序 $p \precsim q \iff \exists q_0 \le q,\, p \sim q_0$，它在等价类商集 $\mathcal{P}(M)/\!\sim$ 上诱导偏序关系。称投影 $p$ **有限**，若不存在真子投影 $q < p$ 使 $q \sim p$（Dedekind 有限性）；称非零投影 $p$ **极小**，若 $0 < q \le p \Rightarrow q = p$。

在因子中，任意两个投影总可比较（$p \precsim q$ 或 $q \precsim p$），而一般 von Neumann 代数则可唯一中心分解为四大纯型直和 $M = M P_{\mathrm{I}} \oplus M P_{\mathrm{II}_1} \oplus M P_{\mathrm{II}_\infty} \oplus M P_{\mathrm{III}}$。对因子而言，恰好落入如下四类之一（表中相对维数按可分 Hilbert 空间列出）：

  
  
  
**表 13.2：Murray–von Neumann 因子分类总览（记 $\mathcal{P}(M)$ 为投影格）**

  
  
| 类型 | 投影与迹的本质特征 | 相对维数像集 | 典范标本与跨卷联系 |
| --- | --- | --- | --- |
| **$\mathrm{I}_n$（$n \in \mathbb{N} \cup \{\infty\}$）** | 存在极小投影 | $\{0, 1, \dots, n\}$ | $M \cong \mathcal{B}(\mathcal{H}_n)$；经典量子力学 |
| **$\mathrm{II}_1$** | 无极小投影，$I$ 有限；存在唯一忠实正规迹态 $\tau$ | 连续闭区间 $[0, 1]$ | 超有限因子 $R$、自由群因子 $L(F_2)$；Jones 纽结指标（卷五第 13 章） |
| **$\mathrm{II}_\infty$** | 无极小投影，$I$ 无限，但含非零有限投影（半有限迹） | 连续半直线 $[0, \infty]$ | $N \bar\otimes \mathcal{B}(\ell^2)$（$N$ 为 $\mathrm{II}_1$ 因子） |
| **$\mathrm{III}$** | 任何非零投影均无限；**无任何非零半有限迹** | $\{0, \infty\}$ | 相对论量子场论局域代数与热平衡 KMS 态 |

  

$\mathrm{II}_1$ 型因子的典型特征在于：它没有极小投影（每个非零投影都可继续分解），却存在唯一的归一化忠实正规有限迹 $\tau : M \to \mathbb{C}$（满足 $\tau(AB) = \tau(BA),\, \tau(I) = 1$），从而使投影的相对维数取遍**连续区间 $[0, 1]$ 中的全部实数**（构造参见习题 13.5）。$\mathrm{III}$ 型因子（经 Tomita–Takesaki 模理论与 Connes 的 $\mathrm{III}_\lambda$ 细分）则在相对论量子场论与统计力学中发挥核心作用。

## 13.4 数值实验：有限维矩阵 $C^*$-代数上的 GNS 表示与态纯化

——

#### Python / NumPy：在 $M_3(\mathbb{C})$ 上显式执行 GNS 构造与量子态纯化

在 $9$ 维矩阵 $C^*$-代数 $A = M_3(\mathbb{C})$ 中，每个态都由密度矩阵 $\rho \ge 0,\, \operatorname{Tr}(\rho) = 1$ 表示为 $\omega_\rho(X) = \operatorname{Tr}(\rho X)$。下方脚本显式构造 GNS 商空间 $\mathcal{H}_\omega = M_3(\mathbb{C})/N_\omega$ 的 $9 \times 9$ Gram 矩阵 $G_{pq} = \operatorname{Tr}(\rho E_p^* E_q)$，对秩 $1$ 纯态、秩 $2$ 退化混合态与满秩混合态自动求得左核理想维数 $\dim N_\omega = 9 - 3\operatorname{rank}(\rho)$ 与表示空间维数 $\dim\mathcal{H}_\omega = 3\operatorname{rank}(\rho)$，显式组装表示矩阵 $\pi_\omega(X)$ 与循环矢量 $\Omega_\omega = [I_3]$，并与量子信息中的典范**纯化矢量** $|\Omega_\rho\rangle = \operatorname{vec}(\rho^{1/2}) \in \mathbb{C}^3 \otimes \mathbb{C}^3$（对应 $\pi_\rho(X) = X \otimes I_3$）对照验证恒等式 $\omega_\rho(X) = \langle \Omega_\rho, \pi_\rho(X)\Omega_\rho\rangle$。

```python
import numpy as np

def gns_construct(rho: np.ndarray, label: str) -> None:
    n = rho.shape[0]
    dim_a = n * n
    # M3(C) 的标准矩阵单位基 Eij (按行主序排列)
    basis = []
    for i in range(n):
        for j in range(n):
            E = np.zeros((n, n), dtype=complex)
            E[i, j] = 1.0
            basis.append(E)
    # 构造 GNS 半正定 Gram 矩阵 G(p, q) = Tr(rho * Ep* Eq)
    G = np.zeros((dim_a, dim_a), dtype=complex)
    for p in range(dim_a):
        for q in range(dim_a):
            G[p, q] = np.trace(rho @ basis[p].conj().T @ basis[q])
    evals, evecs = np.linalg.eigh(G)
    keep = evals > 1e-12
    dim_H = int(np.sum(keep))
    dim_N = dim_a - dim_H
    S_sqrt = np.diag(np.sqrt(evals[keep]))
    S_inv = np.diag(1.0 / np.sqrt(evals[keep]))
    U_keep = evecs[:, keep]
    # 循环向量 Omega = [I] 在商空间正交基下的坐标
    vec_I = np.eye(n, dtype=complex).reshape(-1)
    Omega = S_sqrt @ (U_keep.conj().T @ vec_I)

    rng = np.random.default_rng(13)
    X = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    # 左乘算子 L(X): B -> X B 在行主序向量化下即为 X (kron) I
    L_X = np.kron(X, np.eye(n, dtype=complex))
    pi_X = S_sqrt @ U_keep.conj().T @ L_X @ U_keep @ S_inv
    val_tr = complex(np.trace(rho @ X))
    val_gns = complex(np.vdot(Omega, pi_X @ Omega))

    # 量子态纯化矢量: vec(sqrt(rho)) 属于 C3 张量 C3
    r_vals, r_vecs = np.linalg.eigh(rho)
    s_diag = np.diag(np.sqrt(np.maximum(r_vals, 0.0)))
    rho_half = r_vecs @ s_diag @ r_vecs.conj().T
    psi_pur = rho_half.reshape(-1)
    val_pur = complex(np.vdot(psi_pur, L_X @ psi_pur))
    print(f"{label:9s}: dim(N)={dim_N}, dim(H)={dim_H}, "
          f"||Omega||={np.linalg.norm(Omega):.5f}, "
          f"|gns-tr|={abs(val_gns - val_tr):.2e}, "
          f"|pur-tr|={abs(val_pur - val_tr):.2e}")

if __name__ == "__main__":
    v = np.array([1.0, 1j, -1.0]) / np.sqrt(3.0)
    gns_construct(np.outer(v, v.conj()), "Pure rk1")
    gns_construct(np.diag([0.7, 0.3, 0.0]).astype(complex), "Mixed rk2")
    gns_construct(np.diag([0.5, 0.3, 0.2]).astype(complex), "Mixed rk3")
```

  **现象解读**：输出清晰验证了 GNS 构造的商空间几何规律 $\dim \mathcal{H}_\omega = 3\,\operatorname{rank}(\rho)$ 与 $\dim N_\omega = 9 - 3\,\operatorname{rank}(\rho)$：对秩 $1$ 纯态，高达 $6$ 维的左核理想 $N_\omega$ 被商去，所得表示空间 $\mathcal{H}_\omega \cong \mathbb{C}^3$ 恰为不可约定义表示；对秩 $2$ 混合态得到 $6$ 维可约表示（$\mathbb{C}^3 \oplus \mathbb{C}^3$）；对满秩混合态 $N_\omega = \{0\}$，GNS 空间恰为 $9$ 维 Hilbert–Schmidt 空间 $\mathbb{C}^3 \otimes \mathbb{C}^3$。三种情形下 $\|\Omega_\omega\| = 1.00000$，且 GNS 期望与量子纯化期望均以机器精度（$0$ 至 $5.55\times 10^{-16}$）精确复现 $\operatorname{Tr}(\rho X)$；映射 $[B]\mapsto\operatorname{vec}(B\rho^{1/2})$ 将 GNS 空间等距映到纯化矢量在 $X\otimes I_3$ 作用下生成的循环子空间。只有满秩时，这个子空间才是整个 $\mathbb{C}^3\otimes\mathbb{C}^3$。

——

> [!NOTE] 知识脉络与跨章联系：算子代数框架
> - **范畴对偶视角（卷一第 3 章）**：交换 Gelfand–Naimark 定理将 $\mathbf{CommC^*_1}^{\mathrm{op}} \simeq \mathbf{cHaus}$ 确立为分析与拓扑之间的基本逆变对偶，与卷四中的布尔代数 Stone 对偶及仿射概形对偶 $\mathbf{CRing}^{\mathrm{op}} \simeq \mathbf{AffSch}$ 处于同一概念脉络。
> - **前置工具的汇合**：本章综合运用了前文多项核心工具——Neumann 级数（第 3 章）、Liouville 与 Laurent 展开（第 7 章）、Stone–Weierstrass（第 2 章）、Hahn–Banach、一致有界性、Banach–Alaoglu 与 Krein–Milman（第 11 章）共同织就了非交换谱与表示理论。
> - **物理与低维拓扑出口**：GNS 构造把混合态纯化为循环矢量，von Neumann 双交换子定理奠定非交换测度论，而 $\mathrm{II}_1$ 型因子的连续维数与子因子理论直接联系到**卷五第 13 章**中的 Jones 纽结多项式。

## 本章习题

1. **13.1** **[基础]**
    设 $A, B$ 为含乘法单位元 $1$ 的 $C^*$-代数（暂不预设 $\|1\| = 1$）。仅从 $C^*$-恒等式 (13.1) 出发证明：
    (a) 对一切 $a \in A$ 有 $\|a^*\| = \|a\|$，且当 $A \neq \{0\}$ 时必有 $\|1\| = 1$；
    (b) 任意保单位 $*$-同态 $\Phi : A \to B$ **自动压缩**：$\|\Phi(a)\|_B \le \|a\|_A$（提示：先对自伴元用谱包含 $\sigma_B(\Phi(x)) \subseteq \sigma_A(x)$ 与谱半径公式 $r(x) = \|x\|$）；进一步若 $\Phi$ 单射则 $\Phi$ 必为**等距**（从而 $C^*$-代数上的范数是纯代数唯一确定的）。
2. **13.2** **[基础]**
    （**Wiener $1/f$ 定理**）在绝对可和双边序列空间 $A = \ell^1(\mathbb{Z})$ 上配备卷积乘法 $(f * g)(n) = \sum_{k\in\mathbb{Z}} f(n-k) g(k)$ 与 $\ell^1$-范数，使其成为交换幺 Banach 代数（单位元为 $\delta_0$）。证明其极大理想空间 $\Delta(\ell^1(\mathbb{Z}))$ 同胚于单位圆周 $S^1$，且 Gelfand 变换恰为 Fourier 级数 $\widehat{f}(z) = \sum_{n\in\mathbb{Z}} f(n) z^n$（$z \in S^1$）；由此一行推导出著名的 **Wiener 定理**：若 $f \in \ell^1(\mathbb{Z})$ 满足 $\widehat{f}(z) \neq 0$（$\forall z \in S^1$），则 $1/\widehat{f}(z)$ 亦展开为绝对收敛的 Fourier 级数。
3. **13.3** **[进阶]**
    显式计算以下两个典范态的 GNS 表示三元组 $(\mathcal{H}_\omega, \pi_\omega, \Omega_\omega)$：
    (a) 交换情形：$A = C(K)$（$K$ 紧 Hausdorff），态 $\omega_\mu(f) = \int_K f\,\mathrm{d}\mu$（$\mu$ 为 Radon 概率测度）；
    (b) 非交换迹情形：$A = M_n(\mathbb{C})$，归一化迹态 $\tau(X) = \frac{1}{n}\operatorname{Tr}(X)$，并求出像代数 $\pi_\tau(A)$ 在 $\mathcal{B}(\mathcal{H}_\tau)$ 中的交换子 $\pi_\tau(A)'$。
4. **13.4** **[进阶]**
    在 $\mathcal{H} = L^2([0, 1])$ 上，考虑全体有界可测函数构成的乘法算子代数 $M \coloneqq \{M_f \mid f \in L^\infty([0, 1])\} \subseteq \mathcal{B}(\mathcal{H})$（其中 $(M_f u)(x) = f(x) u(x)$）。证明 $M$ 是**极大交换自伴代数**（MASA），即 $M' = M$（特别地，$M = M''$ 为交换 von Neumann 代数）。
5. **13.5** **[挑战]**
    （**$\mathcal{B}(\ell^2(\mathbb{N}))$ 上迹态的不存在性与超有限 $\mathrm{II}_1$ 型因子构造**）
    (a) 证明在 $\mathcal{B}(\ell^2(\mathbb{N}))$ 上**不存在任何迹态**（即不存在满足 $\tau(AB) = \tau(BA)$ 的态 $\tau$）。（提示：将 $\ell^2(\mathbb{N})$ 拆分为奇偶下标两个等距副本，构造两等距算子 $V_1, V_2$ 使 $V_1^* V_1 = V_2^* V_2 = I$ 且 $V_1 V_1^* + V_2 V_2^* = I$。）
    (b) 相反，考察按块对角嵌入 $X \mapsto \operatorname{diag}(X, X)$ 嵌套而成的矩阵代数递增链 $M_{2^0}(\mathbb{C}) \hookrightarrow M_{2^1}(\mathbb{C}) \hookrightarrow M_{2^2}(\mathbb{C}) \hookrightarrow \cdots$ 及其并集范数闭包 $A \coloneqq \overline{\bigcup_{k=0}^\infty M_{2^k}(\mathbb{C})}$（CAR / UHF 代数）。证明各层归一化迹 $\tau_k(X) = 2^{-k}\operatorname{Tr}(X)$ 拼接成 $A$ 上唯一的忠实迹态 $\tau$，并指出其 GNS 强闭包 $\pi_\tau(A)''$ 构成一个具有连续维数像集 $[0, 1]$ 的 $\mathrm{II}_1$ 型因子。
6. **13.6** **[编程]**
    编写 Python 脚本完成以下两项算子代数数值验证：
    (a) 在 $M_5(\mathbb{C})$ 中考察 $5$ 维含幺 $*$-子代数 $M = \{\operatorname{diag}(A, A, b) \mid A \in M_2(\mathbb{C}),\, b \in \mathbb{C}\}$。把交换方程 $X B_j - B_j X = 0$ 写成 Kronecker 线性方程组并用 SVD 求出交换子 $M'$ 的一组基，再同理求 $M''$ 的基，验证 $\dim M = \dim M' = \dim M'' = 5$ 且 $M''$ 与 $M$ 的子空间重合误差 $< 10^{-14}$（有限维双交换子定理实测）；
    (b) 在有限维截断空间 $\mathbb{C}^N$ 上用切片移位近似 $\ell^2(\mathbb{N})$ 的右移位 $S$ 与左移位 $S^*$：取归一化衰减矢量 $x_j \propto j^{-3/2}$ 与 $y_j \propto j^{-6/5}$，对 $k \in \{1, 5, 20, 60, 200\}$ 选取同步增长的截断维数 $N = \max(1000, 40k)$ 以维持渐近窗口 $k \ll N$，对比 $\|(S^*)^k x\|_2$、$\|S^k x\|_2$ 与 $|\langle y, S^k x\rangle|$，并与固定维数 $N = 200$ 上幂零截断阵 $S_{200}^{200} = 0$ 对照，说明为何 SOT 与 WOT 的严格分离是真正的无穷维现象。
