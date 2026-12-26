# 第 17 章 超对称量子力学与 Witten–Morse 理论

> [!TIP] 把外微分的半经典共轭形变视为超对称哈密顿量，以量子隧穿与局域化直接读出流形拓扑
> 本章系统构建超对称量子力学与微分拓扑之间的桥梁，衔接卷五第 17、19 章的 Morse 理论、Hodge 理论与 Atiyah–Singer 指标定理，以及卷五第 8 章的辛几何，全文沿四条主线推进：
>
> 1. 在 ${\mathbb{Z}}_2$-分次 Hilbert 空间上建立超对称量子力学代数、玻色–费米能级配对与抽象 Hodge 分解，证明 Witten 指标 $\operatorname{Tr}\bigl((-1)^F e^{-\beta H}\bigr)$ 的 $\beta$-无关性与形变不变性；
> 2. 构造 de Rham 复形的指数共轭形变 $\mathrm{d}_t = e^{-tf}\mathrm{d} e^{tf}$ 与 Witten 拉普拉斯算子 $\Delta_t = \Delta + t^2\abs{\mathrm{d} f}^2 + t L_f$，借助临界点谐振子模型与 IMS 局域化公式严格证明半经典谱隙分离以及弱、强 Morse 不等式；
> 3. 通过欧氏作用量的 Bogomol'nyi 下界与梯度流方程 $\dot{\gamma} = -\nabla f(\gamma)$ 刻画非微扰量子隧穿瞬子与定向符号，以不稳定流形积分映射建立低能特征空间与 Morse–Smale–Witten 复形的渐近同构；
> 4. 将局域化思想推广至环面作用等变外微分 $\mathrm{d}_X = \mathrm{d} - \iota_X$，严格证明 Atiyah–Bott–Berline–Vergne 局域化定理与 Duistermaat–Heckman 驻相精确性公式，并借 Mathai–Quillen 形式贯通一维超对称路径积分与指标定理。

## 17.1 超对称量子力学（SUSY QM）与 Witten 指标

超对称量子力学把微分几何中的椭圆复形与椭圆微分算子统一为 ${\mathbb{Z}}_2$-分次 Hilbert 空间上的算子代数结构，其核心特征在于正能谱的严格玻色–费米配对与零能基态的拓扑刚性。

> [!NOTE] 定义 17.1（超对称量子力学系统）
> 设 ${\mathcal{H}} = {\mathcal{H}}_+ \oplus {\mathcal{H}}_-$ 为可分复 ${\mathbb{Z}}_2$-分次 Hilbert 空间，其中 ${\mathcal{H}}_+$ 称为**玻色子空间**（bosonic sector），${\mathcal{H}}_-$ 称为**费米子空间**（fermionic sector），费米子宇称对合算子定义为 $(-1)^F \coloneqq \operatorname{diag}(\mathrm{id}_{{\mathcal{H}}_+}, -\mathrm{id}_{{\mathcal{H}}_-})$。称 $({\mathcal{H}}, (-1)^F, Q, H)$ 为（$\mathcal{N}=2$）**超对称量子力学**（supersymmetric quantum mechanics, SUSY QM）系统，若存在稠定闭奇算子 $Q : \operatorname{Dom}(Q) \subset {\mathcal{H}} \to {\mathcal{H}}$（称为**超荷**，supercharge）满足：
>
> 1. 奇次性与幂零性：$(-1)^F Q + Q(-1)^F = 0$（即 $Q({\mathcal{H}}_\pm \cap \operatorname{Dom}(Q)) \subset {\mathcal{H}}_\mp$），且 $\operatorname{im} Q \subset \operatorname{Dom}(Q)$、$Q^2 = 0$；
> 2. 自伴超荷与哈密顿量：记 $Q^*$ 为 $Q$ 的伴随（同样满足 $(Q^*)^2 = 0$ 与 $\{(-1)^F, Q^*\} = 0$），构造两个自伴奇算子 $Q_1 \coloneqq Q + Q^*$、$Q_2 \coloneqq -i(Q - Q^*)$，并定义非负自伴的**超对称哈密顿量**（supersymmetric Hamiltonian）
>
> $$
> H \coloneqq Q Q^* + Q^* Q = \{Q, Q^*\} = Q_1^2 = Q_2^2. \tag{17.1}
> $$
>
> 在分次分解 ${\mathcal{H}} = {\mathcal{H}}_+ \oplus {\mathcal{H}}_-$ 下，$Q_1$ 与 $H$ 分别具有分块形式
>
> $$
> Q_1 = \begin{pmatrix} 0 & Q_1^- \\ Q_1^+ & 0 \end{pmatrix},
>   \qquad
>   H = \begin{pmatrix} H_+ & 0 \\ 0 & H_- \end{pmatrix}
>   = \begin{pmatrix} Q_1^- Q_1^+ & 0 \\ 0 & Q_1^+ Q_1^- \end{pmatrix},
> $$
>
> 其中 $Q_1^- = (Q_1^+)^*$，且满足超对称代数关系 $\{Q_1, Q_2\} = 0$ 与 $[H, Q] = [H, Q^*] = [H, (-1)^F] = 0$。

一维量子力学中最基本的具体实现来自实值光滑**超势**（superpotential）$W \in C^\infty({\mathbb{R}}, {\mathbb{R}})$：取 ${\mathcal{H}} = L^2({\mathbb{R}}) \oplus L^2({\mathbb{R}})$ 与一阶微分算子

$$
A \coloneqq \frac{\mathrm{d}}{\mathrm{d} x} + W(x), \qquad A^* = -\frac{\mathrm{d}}{\mathrm{d} x} + W(x), \tag{17.2}
$$

置 $Q \coloneqq \begin{pmatrix} 0 & 0 \\ A & 0 \end{pmatrix}$、$Q^* = \begin{pmatrix} 0 & A^* \\ 0 & 0 \end{pmatrix}$，直接展开即得一对**超对称伴哈密顿量**（supersymmetric partner Hamiltonians）：

$$
H_+ = A^* A = -\frac{\mathrm{d}^2}{\mathrm{d} x^2} + W(x)^2 - W'(x),
  \qquad
  H_- = A A^* = -\frac{\mathrm{d}^2}{\mathrm{d} x^2} + W(x)^2 + W'(x), \tag{17.3}
$$

合写作 $H = -\frac{\mathrm{d}^2}{\mathrm{d} x^2} + W(x)^2 - W'(x)(-1)^F$。

> [!IMPORTANT] 定理 17.2（玻色–费米能级配对与抽象 Hodge 分解）
> 设 $({\mathcal{H}}, (-1)^F, Q, H)$ 为定义 17.1 中的超对称量子力学系统，则：
>
> 1. **（非负性与零能基态刻画）** 对任意 $\psi \in \operatorname{Dom}(H)$，有 $\langle H\psi, \psi\rangle = \norm{Q\psi}^2 + \norm{Q^*\psi}^2 = \norm{Q_1\psi}^2 \ge 0$，从而 $\operatorname{Spec}(H) \subset [0, +\infty)$ 且 $\ker H = \ker Q \cap \ker Q^* = \ker Q_1$。特别地，$\psi$ 为零能基态当且仅当它同时被 $Q$ 与 $Q^*$ 湮灭。
> 2. **（正能谱严格配对）** 对任意 $\lambda > 0$，记 ${\mathcal{H}}_\pm(\lambda) \coloneqq \ker(H_\pm - \lambda)$，则算子
>
> $$
> U_\lambda \coloneqq \lambda^{-1/2} Q_1^+|_{{\mathcal{H}}_+(\lambda)} : {\mathcal{H}}_+(\lambda) \xrightarrow{\;\sim\;} {\mathcal{H}}_-(\lambda) \tag{17.4}
> $$
>
>   为酉同构，其逆为 $\lambda^{-1/2} Q_1^-|_{{\mathcal{H}}_-(\lambda)}$。从而 $H_+$ 与 $H_-$ 的一切正特征值完全重合且重数相等：$\dim {\mathcal{H}}_+(\lambda) = \dim {\mathcal{H}}_-(\lambda)$。
> 3. **（抽象 Hodge 分解与 $Q$-上同调）** 若 存在 $c>0$ 使 $\operatorname{Spec}(H)\cap(0,c)=\varnothing$（特别地，当 $H$ 具有紧预解式时），则 $\operatorname{im} Q$ 与 $\operatorname{im} Q^*$ 均为闭子空间，且存在正交直和分解
>
> $$
> {\mathcal{H}} = \ker H \oplus \operatorname{im} Q \oplus \operatorname{im} Q^*, \tag{17.5}
> $$
>
>   自然商映射诱导出向量空间同构 $\ker H \cong H^\bullet({\mathcal{H}}, Q) \coloneqq \ker Q / \operatorname{im} Q$。

**证明.** (1) 对 $\psi \in \operatorname{Dom}(H) \subset \operatorname{Dom}(Q)\cap\operatorname{Dom}(Q^*)$，由 $H = Q^*Q + QQ^* = Q_1^2$ 及 $\langle Q\psi, Q^*\psi\rangle = \langle Q^2\psi, \psi\rangle = 0$，直接得 $\langle H\psi, \psi\rangle = \norm{Q\psi}^2 + \norm{Q^*\psi}^2 = \norm{Q_1\psi}^2$，由此立得 $\ker H = \ker Q \cap \ker Q^* = \ker Q_1$。

(2) 设 $\psi_+ \in {\mathcal{H}}_+(\lambda)$（$\lambda > 0$），由 $Q_1^- Q_1^+ \psi_+ = \lambda\psi_+$ 左乘 $Q_1^+$ 得 $H_-(Q_1^+\psi_+) = Q_1^+ Q_1^- Q_1^+ \psi_+ = \lambda(Q_1^+\psi_+)$，故 $U_\lambda(\psi_+) \in {\mathcal{H}}_-(\lambda)$。计算保范性：

$$
\norm{U_\lambda \psi_+}^2 = \lambda^{-1}\langle Q_1^+\psi_+, Q_1^+\psi_+\rangle
  = \lambda^{-1}\langle Q_1^- Q_1^+\psi_+, \psi_+\rangle = \norm{\psi_+}^2.
$$

同理 $V_\lambda \coloneqq \lambda^{-1/2} Q_1^-|_{{\mathcal{H}}_-(\lambda)} : {\mathcal{H}}_-(\lambda) \to {\mathcal{H}}_+(\lambda)$ 等距且与 $U_\lambda$ 互逆，故 $U_\lambda$ 为酉同构。

(3) 设存在 $c > 0$ 使 $\operatorname{Spec}(H) \cap (0, c) = \varnothing$。由谱定理，$H$ 在 $(\ker H)^\perp$ 上有有界自伴逆（Green 算子）$G$ 满足 $HG = GH = \mathrm{id}_{(\ker H)^\perp}$。对任意 $\psi = \Pi_0\psi + \psi_\perp \in {\mathcal{H}}$，有 $\psi_\perp = H(G\psi_\perp) = Q(Q^* G\psi_\perp) + Q^*(Q G\psi_\perp) \in \operatorname{im} Q + \operatorname{im} Q^*$。因为 $\langle Q\alpha, Q^*\beta\rangle = \langle Q^2\alpha, \beta\rangle = 0$ 且二者均正交于 $\ker H$，故 (17.5) 成立。若 $\psi \in \ker Q$，其分量 $Q^*(QG\psi_\perp)$ 满足 $\norm{Q^*QG\psi_\perp}^2 = \langle Q\psi_\perp, QG\psi_\perp\rangle = 0$，于是 $\ker Q = \ker H \oplus \operatorname{im} Q$，自然商映射给出 $\ker H \xrightarrow{\sim} \ker Q / \operatorname{im} Q$。 $\blacksquare$

当系统受到连续形变时，由定理 17.2(2)，任何离开或进入零能的态必以“一玻色 + 一费米”配对发生，故两扇区零能维数之差构成拓扑不变量。

> [!IMPORTANT] 定理 17.3（Witten 指标、$\beta$-无关性与形变不变性）
> 设超对称量子力学系统 $({\mathcal{H}}, (-1)^F, Q, H)$ 满足对一切 $\beta > 0$，热算子 $e^{-\beta H}$ 均为迹类（从而 $H$ 具有离散有限重谱 $0 \le \lambda_0 \le \lambda_1 \le \cdots \to +\infty$）。定义**Witten 指标**（Witten index）为热算子的**超迹**（supertrace，见卷一第 13 章）：
>
> $$
> \operatorname{Ind}_W(H) \coloneqq \operatorname{Str}\bigl(e^{-\beta H}\bigr)
>   \coloneqq \operatorname{Tr}\bigl((-1)^F e^{-\beta H}\bigr)
>   = \operatorname{Tr}_{{\mathcal{H}}_+}\bigl(e^{-\beta H_+}\bigr) - \operatorname{Tr}_{{\mathcal{H}}_-}\bigl(e^{-\beta H_-}\bigr). \tag{17.6}
> $$
>
> 则成立：
>
> 1. **（McKean–Singer 型 $\beta$-无关公式）** 对一切 $\beta > 0$，超迹 (17.6) 与 $\beta$ 无关，且等于奇算子 $Q_1^+ : {\mathcal{H}}_+ \to {\mathcal{H}}_-$ 的 Fredholm 指标：
>
> $$
> \operatorname{Tr}\bigl((-1)^F e^{-\beta H}\bigr)
>     = \dim \ker H_+ - \dim \ker H_-
>     = \dim \ker Q_1^+ - \dim \ker Q_1^-
>     = \operatorname{Ind}(Q_1^+). \tag{17.7}
> $$
> 2. **（形变不变性）** 设 $\{H_s = Q_{1,s}^2\}_{s \in [0, 1]}$ 是一族满足上述条件的超对称哈密顿量，若其预解式 $(H_s + \mathrm{id})^{-1}$ 随 $s$ 按算子范数连续变化，则 $\operatorname{Ind}_W(H_s)$ 为 $[0, 1]$ 上的常数整数。
> 3. **（超对称不破缺判准）** 若 $\operatorname{Ind}_W(H) \neq 0$，则 $\ker H \neq \{0\}$，即系统必存在零能超对称基态（超对称不能自发破缺）。

**证明.** (1) 按 $H_\pm$ 的离散特征值展开绝对收敛迹级数并应用定理 17.2(2)：

$$
\operatorname{Tr}\bigl((-1)^F e^{-\beta H}\bigr)
  = \bigl(\dim\ker H_+ - \dim\ker H_-\bigr)
  + \sum_{\lambda > 0} e^{-\beta\lambda}\bigl(\dim{\mathcal{H}}_+(\lambda) - \dim{\mathcal{H}}_-(\lambda)\bigr).
$$

每个正能项均因酉同构 $U_\lambda$ 严格抵消，仅余零能差值；结合 $\ker H_\pm = \ker Q_1^\pm$ 得 (17.7)（与卷五第 19 章 McKean–Singer 热核公式在抽象层面上完全同构）。

(2) 固定 $s_0 \in [0, 1]$，取 $c > 0$ 使 $c \notin \operatorname{Spec}(H_{s_0})$。由预解式范数连续性，存在邻域 $I \ni s_0$ 使 $c \notin \operatorname{Spec}(H_s)$（$\forall s \in I$）。绕逆时针圆周 $\Gamma_c = \{\abs{z} = c\}$ 定义有限秩 Riesz 谱投影 $P_s \coloneqq \frac{1}{2\pi i}\oint_{\Gamma_c}(z - H_s)^{-1}\,\mathrm{d} z$，其像为 $H_s$ 在 $[0, c)$ 上的低能特征空间。因 $[(-1)^F, P_s] = 0$ 且 $(0, c)$ 内全部正能级玻色–费米成对相消，有 $\operatorname{Ind}_W(H_s) = \operatorname{Tr}((-1)^F P_s)$。由 $s \mapsto P_s$ 范数连续且有限秩，该整数函数在 $I$ 上局部常值，从而在连通区间 $[0, 1]$ 上全局常值。

(3) 若 $\ker H = \{0\}$，则 $\dim\ker H_+ = \dim\ker H_- = 0$，故 $\operatorname{Ind}_W(H) = 0$，逆否命题即证。 $\blacksquare$

#### 例 17.4（一维超对称谐振子与超势渐近符号判准）

在 (17.2)–(17.3) 中取线性超势 $W(x) = \omega x$（$\omega > 0$），得伴哈密顿量 $H_\pm = -\frac{\mathrm{d}^2}{\mathrm{d} x^2} + \omega^2 x^2 \mp \omega$。由于 $-\partial_x^2 + \omega^2 x^2$ 的特征值为 $(2n + 1)\omega$（$n \in {\mathbb{Z}}_{\ge 0}$），有 $\operatorname{Spec}(H_+) = \{2n\omega : n \ge 0\}$ 而 $\operatorname{Spec}(H_-) = \{2(n+1)\omega : n \ge 0\}$：全部正能级 $2\omega, 4\omega, \dots$ 由 $A, A^*$ 严格配对，唯独 $H_+$ 具有唯一归一化零模 $\psi_+(x) = (\omega/\pi)^{1/4} e^{-\omega x^2/2} \in \ker A$（而 $e^{+\omega x^2/2} \notin L^2({\mathbb{R}})$），故 $\operatorname{Ind}_W(H) = +1$。相反，若取偶次超势 $W(x) = \omega x^2 + c$（$\omega > 0$），两零模方程通解 $\psi_\pm(x) = C_\pm \exp\bigl(\mp(\frac{\omega}{3}x^3 + cx)\bigr)$ 必有一端在 $\pm\infty$ 指数发散，均不属于 $L^2({\mathbb{R}})$，于是 $\ker H = \{0\}$、$\operatorname{Ind}_W(H) = 0$，发生**超对称自发破缺**（spontaneous supersymmetry breaking）；一般渐近符号判准见习题 17.1。

## 17.2 Witten 形变与弱/强 Morse 不等式完整证明

现在将超对称量子力学实例化于微分流形的 de Rham 复形上，并引入由 Morse 函数控制的单参数共轭形变，从而把大参数极限 $t \to +\infty$ 下的半经典谱分析转化为微分拓扑中的 Morse 不等式。

全节设 $(M, g)$ 为紧致、无边、连通的 $n$ 维定向黎曼流形，$f \in C^\infty(M, {\mathbb{R}})$ 为**Morse 函数**（Morse function），即每个临界点 $p \in \operatorname{Crit}(f) \coloneqq \{x \in M : \mathrm{d} f(x) = 0\}$ 均非退化（$\det\nabla^2 f(p) \neq 0$，故 $\operatorname{Crit}(f)$ 有限）。记 $p$ 的**Morse 指标**（Morse index）$\mu(p)$ 为 $\nabla^2 f(p)$ 的负特征值个数，置 $\operatorname{Crit}_k(f) \coloneqq \{p \in \operatorname{Crit}(f) : \mu(p) = k\}$，记**Morse 数** $m_k \coloneqq \#\operatorname{Crit}_k(f)$ 与**Betti 数** $b_k \coloneqq \dim_{\mathbb{R}} H_{\mathrm{dR}}^k(M; {\mathbb{R}})$（$0 \le k \le n$）。在 $\Omega^\bullet(M) = \bigoplus_{k=0}^n \Omega^k(M)$ 上配 $L^2$ 内积 $\langle \alpha, \beta\rangle = \int_M \alpha \wedge \star\beta$ 及奇偶分次 $(-1)^F|_{\Omega^k} = (-1)^k$。

> [!NOTE] 定义 17.5（Witten 形变复形与 Witten 拉普拉斯算子）
> 对任意 $t \in {\mathbb{R}}$，定义**Witten 形变外微分**（Witten deformed exterior derivative）及其形式 $L^2$-伴随为
>
> $$
> \mathrm{d}_t \coloneqq e^{-tf}\mathrm{d}\, e^{tf} = \mathrm{d} + t\,\mathrm{d} f \wedge (\cdot),
>   \qquad
>   \mathrm{d}_t^* \coloneqq e^{tf}\mathrm{d}^* e^{-tf} = \mathrm{d}^* + t\,\iota_{\nabla f}, \tag{17.8}
> $$
>
> 并定义**Witten 拉普拉斯算子**（Witten Laplacian）$\Delta_t \coloneqq \mathrm{d}_t\mathrm{d}_t^* + \mathrm{d}_t^*\mathrm{d}_t = (\mathrm{d}_t + \mathrm{d}_t^*)^2$，记其在 $\Omega^k(M)$ 上的限制为 $\Delta_t^{(k)}$。

显然 $\mathrm{d}_t^2 = 0$ 且 $\Delta_t$ 保次数，故 $\bigl(L^2\Omega^\bullet(M), (-1)^F, \mathrm{d}_t, \Delta_t\bigr)$ 构成单参数超对称量子力学族（当 $M = {\mathbb{R}}$ 或 $S^1$ 时，$\mathrm{d}_t = (\partial_x + t f')\mathrm{d} x\wedge$ 恰对应 (17.2) 中超势 $W = tf'$）。

> [!IMPORTANT] 命题 17.6（Witten–Bochner 展开公式与上同调不变性）
> 设 $(M, g)$ 为闭定向黎曼流形，$f \in C^\infty(M, {\mathbb{R}})$，则对一切 $t \in {\mathbb{R}}$：
>
> 1. **（复形同构与调和维数不变性）** 乘法算子 $T_t(\omega) \coloneqq e^{-tf}\omega$ 给出上链同构 $(\Omega^\bullet(M), \mathrm{d}) \xrightarrow{\sim} (\Omega^\bullet(M), \mathrm{d}_t)$。$\Delta_t^{(k)}$ 为二阶自伴椭圆算子，满足 $\ker\Delta_t^{(k)} \cong H^k(\Omega^\bullet(M), \mathrm{d}_t) \cong H_{\mathrm{dR}}^k(M; {\mathbb{R}})$，从而 $\dim\ker\Delta_t^{(k)} = b_k$ 与 $t$ 无关，且 $\operatorname{Ind}_W(\Delta_t) = \sum_{k=0}^n (-1)^k b_k = \chi(M)$。
> 2. **（Witten–Bochner 公式）** 算子 $\Delta_t$ 具有精确分解
>
> $$
> \Delta_t = \Delta + t^2\abs{\mathrm{d} f}_g^2 + t L_f, \tag{17.9}
> $$
>
>   其中 $\Delta = \mathrm{d}\mathrm{d}^* + \mathrm{d}^*\mathrm{d}$ 为 Hodge 拉普拉斯算子，$L_f \coloneqq \{\mathrm{d}, \iota_{\nabla f}\} + \{\mathrm{d}^*, \mathrm{d} f\wedge\}$ 为 $\Lambda^\bullet T^*M$ 上的零阶对称自同态；在任意局部规范正交标架 $\{e_i\}$ 及对偶余标架 $\{e^i\}$ 下，记 $a_i^* \coloneqq e^i\wedge$、$a_i \coloneqq \iota_{e_i}$，则
>
> $$
> L_f = \sum_{i,j=1}^n (\nabla^2 f)(e_i, e_j)\,[a_i^*, a_j]
>         = \sum_{i,j=1}^n (\nabla^2 f)(e_i, e_j)\,(2 a_i^* a_j - \delta_{ij}). \tag{17.10}
> $$

**证明.** (1) 由 $\mathrm{d}_t(T_t\omega) = e^{-tf}\mathrm{d}(e^{tf}e^{-tf}\omega) = T_t(\mathrm{d}\omega)$ 及光滑逆 $T_{-t}$，知 $T_t$ 为上链同构。由 (17.9)（下证）可见 $\Delta_t - \Delta$ 为零阶算子，故 $\Delta_t$ 与 $\Delta$ 主象征相同，均为紧流形上的二阶自伴椭圆算子（具有紧预解式与有限重离散谱，见卷五第 19 章）。再由定理 17.2(3) 立得 $\ker\Delta_t^{(k)} \cong H_{\mathrm{dR}}^k(M; {\mathbb{R}})$（详见习题 17.3）。

(2) 展开 $\Delta_t = \mathrm{d}_t\mathrm{d}_t^* + \mathrm{d}_t^*\mathrm{d}_t$ 得 $\Delta_t = \Delta + t^2(\mathrm{d} f\wedge\iota_{\nabla f} + \iota_{\nabla f}(\mathrm{d} f\wedge)) + t L_f$。由内乘分次 Leibniz 律，$\{\mathrm{d} f\wedge, \iota_{\nabla f}\} = \iota_{\nabla f}\mathrm{d} f = \abs{\mathrm{d} f}_g^2$。为算 $L_f$，任取 $x_0 \in M$ 及测地法坐标下的平行规范正交标架 $\{e_i\}$（使 $\nabla_{e_i}e_j(x_0) = 0$）。算子 $a_i^* = e^i\wedge, a_i = \iota_{e_i}$ 满足典范反对易关系 $\{a_i^*, a_j\} = \delta_{ij}$、$\{a_i, a_j\} = \{a_i^*, a_j^*\} = 0$；在 $x_0$ 处 $\mathrm{d} = \sum_i a_i^*\nabla_{e_i}$、$\mathrm{d}^* = -\sum_i a_i\nabla_{e_i}$，且 $\iota_{\nabla f} = \sum_j (e_j f)a_j$、$\mathrm{d} f\wedge = \sum_j (e_j f)a_j^*$。逐项计算两反交换子：

$$
\begin{aligned}
\{\mathrm{d}, \iota_{\nabla f}\}
  &= \sum_{i,j}(\nabla^2 f)(e_i, e_j)\,a_i^* a_j + \sum_{i,j}(e_j f)\{a_i^*, a_j\}\nabla_{e_i}
   = \sum_{i,j}(\nabla^2 f)(e_i, e_j)\,a_i^* a_j + \sum_i (e_i f)\nabla_{e_i}, \\
  \{\mathrm{d}^*, \mathrm{d} f\wedge\}
  &= -\sum_{i,j}(\nabla^2 f)(e_i, e_j)\,a_i a_j^* - \sum_{i,j}(e_j f)\{a_i, a_j^*\}\nabla_{e_i}
   = -\sum_{i,j}(\nabla^2 f)(e_i, e_j)\,a_i a_j^* - \sum_i (e_i f)\nabla_{e_i}.
\end{aligned}
$$

相加后一阶微分项严格相消；利用 $(\nabla^2 f)(e_i, e_j)$ 对称性与 $a_i a_j^* = \delta_{ij} - a_j^* a_i$，即得张量恒等式 (17.10)。 $\blacksquare$

当 $t \to +\infty$ 时，势能 $t^2\abs{\mathrm{d} f}_g^2$ 迫使低能特征形式高度局域化于 $\operatorname{Crit}(f)$ 的微小邻域，并在各临界点退化为 $n$ 维超对称谐振子。

> [!IMPORTANT] 引理 17.7（临界点局部超对称谐振子模型与唯一零模）
> 在标准欧氏空间 ${\mathbb{R}}^n$ 上取二次 Morse 函数 $f_0(x) = c_0 + \frac{1}{2}\sum_{i=1}^n \lambda_i x_i^2$（$\lambda_1, \dots, \lambda_\mu < 0 < \lambda_{\mu+1}, \dots, \lambda_n$，Morse 指标为 $\mu$），记费米数算子 $N_i \coloneqq a_i^* a_i = \mathrm{d} x^i\wedge\iota_{\partial_i}$。则对任意 $t > 0$，模型算子
>
> $$
> H_{t,0} \coloneqq \sum_{i=1}^n \left(-\frac{\partial^2}{\partial x_i^2} + t^2\lambda_i^2 x_i^2 + t\lambda_i(2N_i - 1)\right) \tag{17.11}
> $$
>
> 在 $L^2\Omega^\bullet({\mathbb{R}}^n)$ 上具有纯离散谱 $\bigl\{t\sum_{i=1}^n \bigl(\abs{\lambda_i}(2n_i + 1) + \lambda_i(2\nu_i - 1)\bigr) : n_i \in {\mathbb{Z}}_{\ge 0},\ \nu_i \in \{0, 1\}\bigr\}$。特别地：
>
> 1. $H_{t,0}$ 拥有唯一的归一化零能基态，其形式次数恰好等于 Morse 指标 $\mu$：
>
> $$
> \psi_{t,0}(x) = \prod_{i=1}^n \left(\frac{t\abs{\lambda_i}}{\pi}\right)^{1/4}
>     \exp\!\left(-\frac{t}{2}\sum_{i=1}^n \abs{\lambda_i} x_i^2\right)\mathrm{d} x^1 \wedge \cdots \wedge \mathrm{d} x^\mu. \tag{17.12}
> $$
> 2. 在一切 $k \neq \mu$ 的 $k$-形式以及 $\mu$-形式中与 $\psi_{t,0}$ 正交的子空间上，有谱隙下界 $H_{t,0} \ge 2t\,\lambda_{\min}$，其中 $\lambda_{\min} \coloneqq \min_{1 \le i \le n}\abs{\lambda_i} > 0$。

**证明.** $H_{t,0}$ 是 $n$ 个可交换一维超对称谐振子之和，第 $i$ 方向能量贡献为 $E_i(n_i, \nu_i) = t\bigl(\abs{\lambda_i}(2n_i + 1) + \lambda_i(2\nu_i - 1)\bigr) \ge 0$。该项为零当且仅当 $n_i = 0$（高斯基态），且 $\lambda_i < 0$ 时 $\nu_i = 1$（含 $\mathrm{d} x^i$）、$\lambda_i > 0$ 时 $\nu_i = 0$（不含 $\mathrm{d} x^i$），故唯一零模恰为 (17.12) 且次数为 $\mu$。一旦任一 $n_i \ge 1$ 或 $\nu_i$ 偏离此配置，能量至少跃升 $2t\abs{\lambda_i} \ge 2t\lambda_{\min}$。 $\blacksquare$

> [!IMPORTANT] 引理 17.8（IMS 局域化恒等式）
> 设 $\{J_\alpha\}_{\alpha=0}^N \subset C^\infty(M, {\mathbb{R}})$ 为闭黎曼流形 $M$ 上的光滑二次单位分解（$\sum_{\alpha=0}^N J_\alpha^2 \equiv 1$），则对一切 $t \in {\mathbb{R}}$ 与 $\omega \in \Omega^\bullet(M)$ 成立
>
> $$
> \langle \Delta_t\omega, \omega\rangle
>   = \sum_{\alpha=0}^N \langle \Delta_t(J_\alpha\omega), J_\alpha\omega\rangle
>   - \sum_{\alpha=0}^N \langle \abs{\mathrm{d} J_\alpha}_g^2\,\omega, \omega\rangle. \tag{17.13}
> $$

**证明.** 记自伴算子 $D_t \coloneqq \mathrm{d}_t + \mathrm{d}_t^*$（$\Delta_t = D_t^2$）与交换子 $c(J) \coloneqq [D_t, J] = \mathrm{d} J\wedge - \iota_{\nabla J}$，易验 $c(J)^* = -c(J)$ 且 $c(J)^* c(J) = -c(J)^2 = \abs{\mathrm{d} J}_g^2$。展开 $D_t(J_\alpha\omega) = J_\alpha D_t\omega + c(J_\alpha)\omega$ 并求和：

$$
\sum_{\alpha=0}^N \norm{D_t(J_\alpha\omega)}^2
  = \sum_{\alpha=0}^N \Bigl(\norm{J_\alpha D_t\omega}^2 + \norm{c(J_\alpha)\omega}^2
    + 2\operatorname{Re}\langle D_t\omega, J_\alpha c(J_\alpha)\omega\rangle\Bigr).
$$

首项因 $\sum_\alpha J_\alpha^2 = 1$ 等于 $\langle \Delta_t\omega, \omega\rangle$；次项等于 $\sum_\alpha \langle \abs{\mathrm{d} J_\alpha}_g^2\omega, \omega\rangle$；交叉项因 $\sum_\alpha J_\alpha c(J_\alpha) = \frac{1}{2}\mathrm{d}(\sum_\alpha J_\alpha^2)\wedge - \frac{1}{2}\iota_{\nabla(\sum_\alpha J_\alpha^2)} = 0$ 而严格消失，移项即得 (17.13)。 $\blacksquare$

> [!IMPORTANT] 定理 17.9（半经典谱隙分离与弱、强 Morse 不等式）
> 设 $M$ 为闭定向 $n$ 维光滑流形，$f \in C^\infty(M, {\mathbb{R}})$ 为 Morse 函数，Morse 数与 Betti 数分别为 $m_k, b_k$。
>
> 1. **（半经典谱隙分离）** 在 $M$ 上可选取黎曼度量 $g$（在各临界点 $p$ 的 Morse 局部图卡内欧氏平坦），使得存在 $t_0, C, c > 0$：对一切 $t \ge t_0$ 及 $0 \le k \le n$，$\Delta_t^{(k)}$ 在 $[0, C e^{-ct}]$ 内恰好有 $m_k$ 个特征值（计重数），其余特征值均落在 $[t, +\infty)$ 中。
> 2. **（有限维 Witten 低能复形）** 对 $t \ge t_0$，记 $F_t^k \subset \Omega^k(M)$ 为 $\Delta_t^{(k)}$ 对应于 $[0, 1]$ 内特征值的特征空间（$\dim F_t^k = m_k$），则 $(F_t^\bullet, \mathrm{d}_t)$ 是 $(\Omega^\bullet(M), \mathrm{d}_t)$ 的有限维子复形且 $H^k(F_t^\bullet, \mathrm{d}_t) \cong H_{\mathrm{dR}}^k(M; {\mathbb{R}})$。
> 3. **（强与弱 Morse 不等式）** 对每个 $0 \le k \le n$，成立**强 Morse 不等式**（strong Morse inequalities）：
>
> $$
> \sum_{j=0}^k (-1)^{k-j} m_j \ge \sum_{j=0}^k (-1)^{k-j} b_j, \tag{17.14}
> $$
>
>   在 $k = n$ 处取等号给出 $\sum_{j=0}^n (-1)^j m_j = \chi(M)$；等价地，记 Morse 多项式 $M_s(f) \coloneqq \sum_{k=0}^n m_k s^k$ 与 Poincaré 多项式 $P_s(M) \coloneqq \sum_{k=0}^n b_k s^k$，则存在 $Q_s \in {\mathbb{Z}}_{\ge 0}[s]$ 使
>
> $$
> M_s(f) - P_s(M) = (1 + s) Q_s. \tag{17.15}
> $$
>
>   特别地，成立**弱 Morse 不等式**（weak Morse inequalities）$m_k \ge b_k$；若 $m_{k-1} = m_{k+1} = 0$（隙间条件），则 $b_k = m_k$。

**证明.** (1) 因 $b_k$ 不依赖度量，按 Morse 引理（卷五第 17 章）在各 $p \in \operatorname{Crit}(f)$ 处取互不相交坐标球 $B_{2\varepsilon}(p)$，使 $f(x) = f(p) - \frac{1}{2}\sum_{i=1}^{\mu(p)} x_i^2 + \frac{1}{2}\sum_{j=\mu(p)+1}^n x_j^2$，借单位分解构造在各 $B_{2\varepsilon}(p)$ 上为欧氏度量的度量 $g$（于是 $\Delta_t|_{B_{2\varepsilon}(p)}$ 与引理 17.7 中 $\abs{\lambda_i}=1$ 的 $H_{t,p}$ 重合）。取二次单位分解 $J_0^2 + \sum_{p} J_p^2 \equiv 1$，使 $\operatorname{supp}(J_p) \subset B_{2\varepsilon}(p)$、$J_p|_{B_\varepsilon(p)} \equiv 1$ 且 $\operatorname{supp}(J_0) \subset M \setminus \bigcup_p B_\varepsilon(p)$。

*上界（前 $m_k$ 个特征值指数小）*：对每个 $p \in \operatorname{Crit}_k(f)$，置截断试探态 $\phi_{t,p} \coloneqq J_p\psi_{t,p} / \norm{J_p\psi_{t,p}}_{L^2}$，它们两两正交且支集互不相交。因 $D_t\psi_{t,p} = 0$ 且 $\mathrm{d} J_p$ 支于圆环 $\varepsilon \le \abs{x} \le 2\varepsilon$（其上 $\abs{\psi_{t,p}}^2 \le (t/\pi)^{n/2}e^{-t\varepsilon^2}$），有

$$
\langle \Delta_t\phi_{t,p}, \phi_{t,p}\rangle
  = \frac{\norm{c(J_p)\psi_{t,p}}^2}{\norm{J_p\psi_{t,p}}^2} \le C e^{-ct}
$$

（取 $c = \frac{1}{2}\varepsilon^2$）。由 Rayleigh–Ritz 极小极大原理，$\Delta_t^{(k)}$ 至少有 $m_k$ 个特征值不超过 $C e^{-ct}$。

*下界（第 $m_k + 1$ 个特征值线性增长）*：令 $E_t^k \coloneqq \operatorname{span}\{J_p\psi_{t,p} : p \in \operatorname{Crit}_k(f)\}$，任取 $\omega \in \Omega^k(M)$ 满足 $\omega \perp E_t^k$。对每个 $p \in \operatorname{Crit}_k(f)$，因 $\langle J_p\omega, \psi_{t,p}\rangle_{L^2({\mathbb{R}}^n)} = \langle \omega, J_p\psi_{t,p}\rangle_{L^2(M)} = 0$，引理 17.7(2) 给出 $\langle \Delta_t(J_p\omega), J_p\omega\rangle \ge 2t\norm{J_p\omega}^2$；对 $\mu(q) \neq k$ 的临界点 $q$，因无 $k$-形式零模同样成立该下界。在外部紧集 $\operatorname{supp}(J_0)$ 上 $\abs{\mathrm{d} f}_g^2 \ge \delta_0 > 0$ 且 $\norm{L_f} \le C_L$，由 (17.9) 得 $\langle \Delta_t(J_0\omega), J_0\omega\rangle \ge (t^2\delta_0 - C_L t)\norm{J_0\omega}^2 \ge 2t\norm{J_0\omega}^2$（当 $t \ge (C_L + 2)/\delta_0$）。置 $C_J \coloneqq \sup_M \sum_\alpha \abs{\mathrm{d} J_\alpha}_g^2$，代入 IMS 恒等式 (17.13) 得

$$
\langle \Delta_t\omega, \omega\rangle
  \ge 2t\left(\norm{J_0\omega}^2 + \sum_p \norm{J_p\omega}^2\right) - C_J\norm{\omega}^2
  = (2t - C_J)\norm{\omega}^2 \ge t\norm{\omega}^2
$$

（取 $t \ge t_0 \coloneqq \max\{C_J, (C_L + 2)/\delta_0\}$ 且满足 $Ce^{-ct_0} < 1 < t_0$）。由极小极大原理，第 $m_k + 1$ 个特征值必不小于 $t$。

(2) 由 $\mathrm{d}_t\Delta_t = \Delta_t\mathrm{d}_t$，复形直和分解为 $(F_t^\bullet, \mathrm{d}_t) \oplus ((F_t^\bullet)^\perp, \mathrm{d}_t)$。在 $(F_t^\bullet)^\perp$ 上 $\Delta_t \ge t > 0$ 有界可逆，置 $G_t \coloneqq (\Delta_t|_{(F_t^\bullet)^\perp})^{-1}$ 得链同伦恒等式 $\mathrm{d}_t(\mathrm{d}_t^* G_t) + (\mathrm{d}_t^* G_t)\mathrm{d}_t = \mathrm{id}$，故 $((F_t^\bullet)^\perp, \mathrm{d}_t)$ 无上同调，从而 $H^k(F_t^\bullet, \mathrm{d}_t) \cong H^k(\Omega^\bullet(M), \mathrm{d}_t) \cong H_{\mathrm{dR}}^k(M; {\mathbb{R}})$。

(3) 对有限维复形 $0 \to F_t^0 \xrightarrow{\mathrm{d}_t^0} \cdots \xrightarrow{\mathrm{d}_t^{n-1}} F_t^n \to 0$，记 $r_k \coloneqq \operatorname{rank}(\mathrm{d}_t^k) \ge 0$（$r_{-1} = r_n = 0$）。由秩–零化度定理得 $b_k = m_k - r_k - r_{k-1}$，于是交错望远镜求和给出 $\sum_{j=0}^k (-1)^{k-j}(m_j - b_j) = r_k \ge 0$（$k = n$ 时 $r_n = 0$ 取等号），而乘以 $s^k$ 求和得 $M_s(f) - P_s(M) = (1 + s)\sum_{k=0}^{n-1} r_k s^k$。其余推论立得。 $\blacksquare$

#### 例 17.10（球面 $S^2$ 与环面 ${\mathbb{T}}^2$ 上的完备与非完备 Morse 函数）

(1) 单位球面 $S^2 \subset {\mathbb{R}}^3$ 上的高度函数 $f(x, y, z) = z$ 仅在南极（$\mu = 0$）与北极（$\mu = 2$）有临界点，$M_s(f) = 1 + s^2$；由隙间条件立得 $b_0 = 1, b_1 = 0, b_2 = 1$ 与 $\chi(S^2) = 2$，此类满足 $m_k = b_k$ 的函数称为**完备 Morse 函数**（perfect Morse function）。
(2) 环面 ${\mathbb{T}}^2 = ({\mathbb{R}}/2\pi{\mathbb{Z}})^2$ 上 $f_1(\theta, \phi) = \cos\theta + \cos\phi$ 给出 $M_s(f_1) = 1 + 2s + s^2 = P_s({\mathbb{T}}^2)$（完备）；改取 $f_2(\theta, \phi) = \cos(2\theta) + \cos\phi$ 则有 $m_0 = 2, m_1 = 4, m_2 = 2$ 与 $M_s(f_2) - P_s({\mathbb{T}}^2) = (1 + s)(1 + s)$，对应 $r_0 = r_1 = 1$，说明 $\mathrm{d}_t$ 必须在 $F_t^0 \to F_t^1$ 与 $F_t^1 \to F_t^2$ 中各抬升一对非零特征值。

## 17.3 量子隧穿瞬子与 Morse–Smale–Witten 复形

定理 17.9 的半经典分析表明，在任意有限阶 $1/t$ 微扰展开下全部 $m_k$ 个局域谐振子基态能量恒为零；真正抬升多余的 $m_k - b_k$ 个态并决定 $\mathrm{d}_t|_{F_t}$ 矩阵元的机制，是临界点之间的**非微扰量子隧穿瞬子**（non-perturbative instanton tunneling）。

> [!IMPORTANT] 命题 17.11（欧氏作用量的 Bogomol'nyi 下界与梯度流瞬子）
> 考虑与 Witten 哈密顿量 $H_{\mathrm{phys}} = \frac{1}{2}\Delta_t$ 对应的欧氏玻色子作用量
>
> $$
> S_E[\gamma] \coloneqq \frac{1}{2}\int_{-\infty}^{+\infty}\Bigl(\abs{\dot{\gamma}(\tau)}_g^2 + t^2\abs{\nabla f(\gamma(\tau))}_g^2\Bigr)\,\mathrm{d}\tau \qquad (t > 0), \tag{17.16}
> $$
>
> 作用在渐近连接临界点 $q = \lim_{\tau\to-\infty}\gamma(\tau)$ 与 $p = \lim_{\tau\to+\infty}\gamma(\tau)$（$f(q) > f(p)$）的光滑路径上。则成立 **Bogomol'nyi 下界**（Bogomol'nyi bound）$S_E[\gamma] \ge t\bigl(f(q) - f(p)\bigr)$，等号成立当且仅当路径满足一阶负梯度流（瞬子）方程
>
> $$
> \dot{\gamma}(\tau) = -t\nabla f\bigl(\gamma(\tau)\bigr)
>   \quad\Longleftrightarrow\quad
>   \frac{\mathrm{d}\gamma}{\mathrm{d} u} = -\nabla f(\gamma) \qquad (u \coloneqq t\tau). \tag{17.17}
> $$

**证明.** 对 (17.16) 配方并利用 $\langle \dot{\gamma}, \nabla f(\gamma)\rangle_g = \frac{\mathrm{d}}{\mathrm{d}\tau}f(\gamma)$：

$$
S_E[\gamma]
  = \frac{1}{2}\int_{-\infty}^{+\infty}\abs{\dot{\gamma}(\tau) + t\nabla f(\gamma(\tau))}_g^2\,\mathrm{d}\tau
   + t\bigl(f(q) - f(p)\bigr) \ge t\bigl(f(q) - f(p)\bigr),
$$

当且仅当平方项恒为零即 (17.17) 成立时取等号。 $\blacksquare$

在半经典路径积分下，负梯度流瞬子 $\gamma$ 的 WKB 权重由 $e^{-S_E[\gamma]} = e^{-t(f(q)-f(p))}$ 控制；同时瞬子背景破缺一半超对称，对模去时间平移后孤立的横截瞬子，沿切向 $\dot{\gamma}$ 产生单一费米子零模（Goldstino 模），在 Berezin 积分中恰好吸收外微分算符 $\mathrm{d}_t$ 的一个费米子产生算子，故对此外微分矩阵元有贡献的轨线须满足指标差 $\mu(q) - \mu(p) = 1$。

> [!NOTE] 定义 17.12（Morse–Smale–Witten 复形与瞬子定向符号）
> 设 $\varphi_u$ 为 $-\nabla f$ 生成的流。对每个 $p \in \operatorname{Crit}(f)$，定义其**稳定流形**（stable manifold）$W^s(p) \coloneqq \{x : \lim_{u\to+\infty}\varphi_u(x) = p\}$（维数 $n - \mu(p)$）与**不稳定流形**（unstable manifold）$W^u(p) \coloneqq \{x : \lim_{u\to-\infty}\varphi_u(x) = p\}$（维数 $\mu(p)$）。称 $(f, g)$ 满足 **Morse–Smale 横截条件**（Morse–Smale transversality），若对一切 $p, q \in \operatorname{Crit}(f)$ 均有 $W^u(q) \pitchfork W^s(p)$。此时：
>
> 1. 当 $q \neq p$ 时，商去时间平移 ${\mathbb{R}}$-作用后的**无参数化瞬子模空间** $\widehat{{\mathcal{M}}}(q, p) \coloneqq (W^u(q) \cap W^s(p))/{\mathbb{R}}$ 维数为 $\mu(q) - \mu(p) - 1$；当 $\mu(q) = \mu(p) + 1$ 时，$\widehat{{\mathcal{M}}}(q, p)$ 为有限点集。
> 2. 为每个 $p$ 预选 $T_p W^u(p)$ 的定向 $\mathfrak{o}_p$。当 $\mu(q) = \mu(p) + 1$ 时，沿轨线 $\gamma \in \widehat{{\mathcal{M}}}(q, p)$，横截性给出定向线的自然识别 ${\mathbb{R}}\cdot(-\nabla f(\gamma))\otimes\det T_p W^u(p)\cong\det T_q W^u(q)$（分析上等价于线性化费米子算子 $D_\gamma = \nabla_u + \nabla^2 f(\gamma(u))$ 的定向行列式符号）；该同构保定向时置**瞬子符号** $\varepsilon(\gamma) \coloneqq +1$，反之置 $\varepsilon(\gamma) \coloneqq -1$。
> 3. 定义**Morse–Smale–Witten 上链复形**（Morse–Smale–Witten cochain complex）$\bigl(C^\bullet_{\mathrm{Morse}}(M, f), \delta_{\mathrm{M}}\bigr)$，其中 $C^k_{\mathrm{Morse}}(M, f) \coloneqq \bigoplus_{p\in\operatorname{Crit}_k(f)}{\mathbb{R}}\ket{p}$，上边缘算子为
>
> $$
> \delta_{\mathrm{M}}\ket{p} \coloneqq \sum_{q\in\operatorname{Crit}_{k+1}(f)} n(q, p)\ket{q},
>     \qquad
>     n(q, p) \coloneqq \sum_{\gamma \in \widehat{{\mathcal{M}}}(q, p)} \varepsilon(\gamma) \in {\mathbb{Z}}. \tag{17.18}
> $$
>
>   其对偶算子 $\partial_{\mathrm{M}}\ket{q} \coloneqq \sum_{p\in\operatorname{Crit}_{k-1}(f)} n(q, p)\ket{p}$ 给出 Morse 同调链复形。

> [!IMPORTANT] 定理 17.13（Witten–Helffer–Sjöstrand 复形渐近同构定理）
> 设 $(f, g)$ 满足 Morse–Smale 条件，且 $g$ 在各临界点 $p$ 的 Morse 图卡内欧氏平坦（$\abs{\nabla^2 f(p)}$ 特征值均为 $1$）。在定理 17.9 的低能特征空间 $F_t^k$（$t \ge t_0$）上定义不稳定流形积分映射 $\mathcal{P}_t : F_t^k \to C^k_{\mathrm{Morse}}(M, f)$：
>
> $$
> \mathcal{P}_t(\omega) \coloneqq \sum_{p \in \operatorname{Crit}_k(f)} \left(\int_{W^u(p)} e^{tf}\,\omega\right)\ket{p}. \tag{17.19}
> $$
>
> 则：
>
> 1. **（精确上链映射）** 对一切 $t \ge t_0$ 成立 $\mathcal{P}_t \circ \mathrm{d}_t = \delta_{\mathrm{M}} \circ \mathcal{P}_t$，下述复形图严格交换：
>
> ![矢量示意图](./figures/tikz-3f3778759a.svg)
> 2. **（大 $t$ 复形同构）** 当 $t$ 充分大时，$\mathcal{P}_t$ 为线性同构，从而 $\delta_{\mathrm{M}}^2 = 0$ 且 $H^k(C^\bullet_{\mathrm{Morse}}(M, f), \delta_{\mathrm{M}}) \cong H^k(F_t^\bullet, \mathrm{d}_t) \cong H_{\mathrm{dR}}^k(M; {\mathbb{R}})$。
> 3. **（WKB 隧穿矩阵元渐近公式）** 记 $e_{t,p} \in F_t^k$ 为由投影态 $\Pi_{F_t}\phi_{t,p}$ 经 Löwdin 正交化得到的规范正交基。对任意 $p \in \operatorname{Crit}_k(f)$ 与 $q \in \operatorname{Crit}_{k+1}(f)$，当 $t \to +\infty$ 时有
>
> $$
> \langle \mathrm{d}_t e_{t,p}, e_{t,q}\rangle
>     = \left(\frac{t}{\pi}\right)^{1/2} e^{-t(f(q) - f(p))}\Bigl(n(q, p) + O(t^{-1})\Bigr). \tag{17.20}
> $$

**证明.** (1) 因 $e^{tf}\mathrm{d}_t\omega = \mathrm{d}(e^{tf}\omega)$，对每个 $q \in \operatorname{Crit}_{k+1}(f)$，紧化不稳定流形 $\overline{W^u(q)}$ 的余维一边界作为定向链恰为 $\partial\overline{W^u(q)} = \sum_{p\in\operatorname{Crit}_k(f)} n(q, p) W^u(p)$。由 Stokes 定理，

$$
\int_{W^u(q)} e^{tf}(\mathrm{d}_t\omega) = \int_{W^u(q)} \mathrm{d}(e^{tf}\omega)
  = \int_{\partial\overline{W^u(q)}} e^{tf}\omega
  = \sum_{p\in\operatorname{Crit}_k(f)} n(q, p)\int_{W^u(p)} e^{tf}\omega,
$$

即 $\mathcal{P}_t \circ \mathrm{d}_t = \delta_{\mathrm{M}} \circ \mathcal{P}_t$。

(2) 置对角缩放矩阵 $D_t^{(k)} \coloneqq \operatorname{diag}\bigl(e^{tf(p)}(\pi/t)^{(2k-n)/4}\bigr)_{p\in\operatorname{Crit}_k(f)}$ 与归一化矩阵 $M_t^{(k)} \coloneqq (D_t^{(k)})^{-1}\mathcal{P}_t|_{\{e_{t,p}\}}$。对角元由 $W^u(p) \cap B_\varepsilon(p)$ 上的高斯积分给出（该处 $f(x) = f(p) - \frac{1}{2}\sum_{i=1}^k x_i^2$）：

$$
\int_{W^u(p)\cap B_\varepsilon(p)} e^{tf}\psi_{t,p}
  = e^{tf(p)}\left(\frac{t}{\pi}\right)^{n/4}\int_{\abs{x}<\varepsilon} e^{-t\abs{x}^2}\,\mathrm{d}^k x
  = e^{tf(p)}\left(\frac{\pi}{t}\right)^{(2k-n)/4}\bigl(1 + O(e^{-ct})\bigr).
$$

对角元中将 $e_{t,p}$ 换成 $\phi_{t,p}$ 的误差在归一化后指数小。事实上，由截断导数的支集，$\Delta_t^j\phi_{t,p}$ 对每个固定 $j\ge1$ 的 $L^2$ 范数均指数小，故由谱隙、椭圆估计和 Sobolev 嵌入，投影及正交化误差在 $C^0$ 中亦指数小（估计常数至多损失 $t$ 的多项式因子）。对异点项，按 Helffer–Sjöstrand 的 Agmon 距离估计（退化度规 $\mathrm{d} s_{\mathrm{Ag}}^2 = \abs{\mathrm{d} f}_g^2 g$ 下 $\abs{e_{t,p}(x)} \le C_\eta e^{-t(\mathrm{d}_{\mathrm{Ag}}(x,p)-\eta)}$，且 $\mathrm{d}_{\mathrm{Ag}}(x,p) \ge \abs{f(x) - f(p)}$），对异点 $p' \neq p$（$\mu(p') = \mu(p) = k$），在紧集 $\overline{W^u(p')}$ 上考察函数 $f(x) - \mathrm{d}_{\mathrm{Ag}}(x, p)$。由于 $f \le f(p')$ 仅在 $x = p'$ 取等，而 $\mathrm{d}_{\mathrm{Ag}}(p', p) > 0$，它处处小于 $f(p')$；又 $f(x) - \mathrm{d}_{\mathrm{Ag}}(x, p) = f(p)$ 意味着从 $x$ 有一条可能分段的负梯度轨线通向 $p$，而 Morse–Smale 条件排除了 $\overline{W^u(p')}$ 中的点到达同指标临界点 $p$，故它也处处小于 $f(p)$。由紧性，存在 $c' > 0$ 使其不超过 $\min\{f(p), f(p')\} - c'$。于是

$$
\bigl(M_t^{(k)}\bigr)_{p'p} = \delta_{p'p} + O\bigl(e^{-c't - t(f(p') - f(p))_+}\bigr), \qquad a_+ \coloneqq \max\{a, 0\},
$$

由 $(a + b)_+ \le a_+ + b_+$，Neumann 级数表明 $(M_t^{(k)})^{-1}$ 满足同样的估计。因此 $\mathcal{P}_t$ 在大 $t$ 时为复形同构，并导出 $\delta_{\mathrm{M}}^2 = 0$。

(3) 由 $[\mathrm{d}_t^k] = (M_t^{(k+1)})^{-1}(D_t^{(k+1)})^{-1}[\delta_{\mathrm{M}}^k]D_t^{(k)}M_t^{(k)}$，结合缩放因子之比 $\frac{e^{tf(p)}(\pi/t)^{(2k-n)/4}}{e^{tf(q)}(\pi/t)^{(2(k+1)-n)/4}} = \sqrt{t/\pi}\,e^{-t(f(q)-f(p))}$，其 $(q, p)$ 元的主项为 $\sqrt{t/\pi}\,e^{-t(f(q)-f(p))}n(q,p)$；经由 $(q', p') \neq (q, p)$ 的各项由 (2) 的估计带有因子 $e^{-t(f(q)-f(q'))}e^{-t(f(q')-f(p'))}e^{-t(f(p')-f(p))} = e^{-t(f(q)-f(p))}$ 与附加的 $e^{-c't}$，立得 (17.20)。 $\blacksquare$

> **注 17.14（一般 Hessian 曲率的一维 WKB 前置因子）**：
若一维临界点 $p$（极小）与 $q$（极大）处曲率满足 $f''(p) = \omega_p > 0$、$f''(q) = -\omega_q < 0$，将引理 17.7 归一化常数 $(t\omega_p/\pi)^{1/4}$ 与 $(t\omega_q/\pi)^{1/4}$ 代入积分比值，(17.20) 中的 $\sqrt{t/\pi}$ 推广为 $\bigl(\frac{t\sqrt{\omega_p\omega_q}}{\pi}\bigr)^{1/2}$；相应地，被抬升特征值作为 $\mathrm{d}_t|_{F_t}$ 奇异值平方满足 $\lambda_{\mathrm{tun}}(t) \sim C\,t\,e^{-2t\Delta f}$。

#### 例 17.15（圆周 $S^1$ 上完备函数与双井函数的瞬子相消与劈裂）

(1) 在 $S^1 = {\mathbb{R}}/2\pi{\mathbb{Z}}$ 上取 $f_1(\theta) = \cos\theta$：极大值 $q = 0$（$\mu = 1$）与极小值 $p = \pi$（$\mu = 0$）之间有顺、逆时针两条负梯度流瞬子 $\gamma_\pm$（$\Delta f = 2$）。取 $\mathfrak{o}_q = +\partial_\theta$，则 $\varepsilon(\gamma_+) = +1$、$\varepsilon(\gamma_-) = -1$，连接数 $n(q, p) = 0$，两瞬子严格相消，给出 $\delta_{\mathrm{M}} = 0$ 与 $b_0 = b_1 = 1$。
(2) 改取双井函数 $f_2(\theta) = \cos(2\theta)$，有两个极小值 $p_1 = \frac{\pi}{2}, p_2 = \frac{3\pi}{2}$ 与两个极大值 $q_1 = 0, q_2 = \pi$（$\omega_p = \omega_q = 4$，$\Delta f = 2$）。四个瞬子给出上边缘矩阵 $[\delta_{\mathrm{M}}] = \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}$（秩为 $1$，非零奇异值为 $2$），仍还原 $b_0 = b_1 = 1$；而由 (17.20) 与注 17.14，反对称组合 $\frac{1}{\sqrt{2}}(\ket{p_1} - \ket{p_2})$ 的隧穿矩阵元为 $2\sqrt{\frac{4t}{\pi}}e^{-2t} = 4\sqrt{\frac{t}{\pi}}e^{-2t}$，给出 $\Delta_t^{(0)}$ 第一正特征值的精确半经典渐近：

$$
\lambda_1(t) \sim \frac{16 t}{\pi}\,e^{-4t} \qquad (t \to +\infty). \tag{17.21}
$$

## 17.4 等变局域化与 Duistermaat–Heckman 公式

当闭定向流形 $M$ 配备光滑 $S^1$-作用（无穷小生成向量场 $X \in \mathfrak{X}(M)$）时，同样可用超对称风格的外微分形变将全局积分精确局域化至不动点集。记 $S^1$-不变微分形式空间为 $\Omega^\bullet(M)^{S^1} \coloneqq \{\alpha \in \Omega^\bullet(M) : \mathcal{L}_X\alpha = 0\}$，引入形式偶次变量 $u$（$\deg u = 2$ 或视作复参数 $u \in {\mathbb{C}}$），在 Cartan 复形 $\Omega_{S^1}^\bullet(M) \coloneqq {\mathbb{C}}[u] \otimes \Omega^\bullet(M)^{S^1}$ 上定义**等变外微分**（equivariant exterior derivative）

$$
\mathrm{d}_{uX} \coloneqq \mathrm{d} - u\,\iota_X \qquad (\text{记 } \mathrm{d}_X \coloneqq \mathrm{d} - \iota_X). \tag{17.22}
$$

由 Cartan 魔术公式 $\mathcal{L}_X = \mathrm{d}\iota_X + \iota_X\mathrm{d}$，直接验证 $\mathrm{d}_{uX}^2 = -u\,\mathcal{L}_X$，因而在 $\Omega_{S^1}^\bullet(M)$ 上严格满足 $\mathrm{d}_{uX}^2 = 0$，定义出**Cartan 模型等变上同调**（equivariant cohomology）$H_{S^1}^\bullet(M) \coloneqq \ker\mathrm{d}_{uX}/\operatorname{im}\mathrm{d}_{uX}$；满足 $\mathrm{d}_{uX}\alpha = 0$ 的形式称为**等变闭形式**（equivariantly closed form）（对一般紧致环面 $T = (S^1)^r$，只需以 $S(\mathfrak{t}^*)$ 替代 ${\mathbb{C}}[u]$ 并取 $\mathrm{d}_T = \mathrm{d} - \sum_{a=1}^r u_a\iota_{X_a}$）。

> [!IMPORTANT] 定理 17.16（Atiyah–Bott–Berline–Vergne 局域化定理）
> 设 $M$ 为闭定向 $2m$ 维流形，带光滑 $S^1$-作用及生成向量场 $X$，其不动点集 $F \coloneqq \{p \in M : X(p) = 0\}$ 由孤立点组成。选取 $S^1$-不变黎曼度量 $g$（于是 $X$ 为 Killing 向量场）。在每个不动点 $p \in F$ 处，反对称非退化算子 $L_p \coloneqq \mathcal{L}_X|_{T_p M} \in {\mathfrak{so}}(T_p M)$ 在某正定向规范正交基下化为分块对角阵 $\bigoplus_{j=1}^m \begin{pmatrix} 0 & w_j(p) \\ -w_j(p) & 0 \end{pmatrix}$（称 $w_1(p), \dots, w_m(p) \in {\mathbb{R}}\setminus\{0\}$ 为**旋转权**，满足 $\operatorname{Pf}(L_p) = \prod_{j=1}^m w_j(p)$）。则对任意等变闭形式 $\alpha \in \Omega^\bullet(M)^{S^1}$（$\mathrm{d}_X\alpha = 0$），其在 $M$ 上的积分（取最高次 $2m$-形式分量）精确等于
>
> $$
> \int_M \alpha = \sum_{p \in F} \frac{\alpha_{[0]}(p)}{\operatorname{Pf}\bigl(L_p/(2\pi)\bigr)}
>   = (2\pi)^m \sum_{p \in F} \frac{\alpha_{[0]}(p)}{\prod_{j=1}^m w_j(p)}. \tag{17.23}
> $$

**证明.** 构造与 $X$ 对偶的 $S^1$-不变 $1$-形式 $\theta(Y) \coloneqq g(X, Y)$，其等变外微分为 $\mathrm{d}_X\theta = \mathrm{d}\theta - \abs{X}_g^2$。对 $s \ge 0$ 定义形变积分 $I(s) \coloneqq \int_M \alpha\, e^{s\,\mathrm{d}_X\theta}$。由 $\mathrm{d}_X\alpha = 0$ 与 $\mathrm{d}_X^2\theta = -\mathcal{L}_X\theta = 0$，求导得

$$
I'(s) = \int_M \alpha\,(\mathrm{d}_X\theta)\,e^{s\,\mathrm{d}_X\theta}
  = \int_M \mathrm{d}_X\bigl(\alpha\,\theta\,e^{s\,\mathrm{d}_X\theta}\bigr)
  = \int_M \mathrm{d}\bigl(\alpha\,\theta\,e^{s\,\mathrm{d}_X\theta}\bigr) = 0
$$

（因 $\iota_X$ 降次不含最高次 $2m$-形式分量，末步用闭流形 Stokes 定理），故 $I(s) \equiv I(0) = \int_M\alpha$。

令 $s \to +\infty$。在 $M \setminus \bigcup_{p\in F} B_\varepsilon(p)$ 上 $\abs{X}_g^2 \ge \delta > 0$，积分受 $O(s^m e^{-s\delta}) \to 0$ 控制。在各孤立不动点 $p \in F$ 的正定向法坐标 $(x_1, y_1, \dots, x_m, y_m)$ 中，由 $L_p(\partial_{x_j}) = -w_j\partial_{y_j}$、$L_p(\partial_{y_j}) = w_j\partial_{x_j}$ 得 $X = \sum_{j=1}^m w_j(-y_j\partial_{x_j} + x_j\partial_{y_j}) + O(\abs{x}^2)$，从而

$$
\begin{aligned}
\theta &= \sum_{j=1}^m w_j(-y_j\,\mathrm{d} x_j + x_j\,\mathrm{d} y_j) + O(\abs{x}^2), \\
  \mathrm{d}\theta &= \sum_{j=1}^m 2w_j\,\mathrm{d} x_j \wedge \mathrm{d} y_j + O(\abs{x}), \qquad
  \abs{X}_g^2 = \sum_{j=1}^m w_j^2(x_j^2 + y_j^2) + O(\abs{x}^3).
\end{aligned}
$$

作缩放 $(\tilde{x}_j, \tilde{y}_j) \coloneqq \sqrt{s}\,(x_j, y_j)$，此时 $\alpha$ 的 $2k$-形式分量伴随 $s^{m-k} \cdot s^{-m} = s^{-k}$，当 $s \to +\infty$ 时仅 $0$-形式分量 $\alpha_{[0]}(p)$ 存活，其余高次分量与泰勒余项均以 $O(s^{-1/2})$ 消失。直接计算高斯积分乘积：

$$
\lim_{s\to+\infty}\int_{B_\varepsilon(p)} \alpha\,e^{s\,\mathrm{d}_X\theta}
  = \alpha_{[0]}(p)\prod_{j=1}^m \int_{{\mathbb{R}}^2} e^{-w_j^2(\tilde{x}_j^2 + \tilde{y}_j^2)}\,2w_j\,\mathrm{d}\tilde{x}_j\wedge\mathrm{d}\tilde{y}_j
  = (2\pi)^m \frac{\alpha_{[0]}(p)}{\prod_{j=1}^m w_j(p)}.
$$

对所有 $p \in F$ 求和即证 (17.23)。 $\blacksquare$

若不动点集 $F = \bigsqcup_i F_i$ 含高维子流形，同样的法丛高斯积分把分母推广为等变 Euler 类 $e_{S^1}(\nu_{F_i})$，得 $\int_M \alpha = \sum_i \int_{F_i} \iota_{F_i}^*\alpha / e_{S^1}(\nu_{F_i})$。将定理 17.16 应用于哈密顿圆作用（卷五第 8 章），即得著名的驻相精确性定理。

> [!IMPORTANT] 推论 17.17（Duistermaat–Heckman 驻相精确性公式）
> 设 $(M^{2m}, \omega)$ 为紧致辛流形，带哈密顿 $S^1$-作用（生成向量场 $X$，孤立不动点集 $F$）及动量映射 $H \in C^\infty(M, {\mathbb{R}})$（满足 $\iota_X\omega = \mathrm{d} H$）。则：
>
> 1. 对一切 $u \in {\mathbb{C}}\setminus\{0\}$，形式 $\alpha_u \coloneqq e^{\omega + uH}$ 关于 $\mathrm{d}_{uX} = \mathrm{d} - u\iota_X$ 等变闭，且成立
>
> $$
> \int_M e^{u H}\frac{\omega^m}{m!}
>     = \left(\frac{2\pi}{u}\right)^m \sum_{p \in F} \frac{e^{u H(p)}}{\prod_{j=1}^m w_j(p)}. \tag{17.24}
> $$
>
>   特别地，取 $u = it$（$t \in {\mathbb{R}}\setminus\{0\}$）时，振荡积分 $\int_M e^{itH}\frac{\omega^m}{m!}$ 的驻相公式严格精确，全部高阶 $O(t^{-m-1})$ 修正恒为零。
> 2. $H$ 为 Morse 函数且各临界点指标皆为偶数 $\mu(p) = 2\#\{j : w_j(p) > 0\}$；由定理 17.9(3) 的隙间条件，$b_{2k+1}(M) = 0$ 且 $H$ 为完备 Morse 函数。

**证明.** (1) 因 $\mathrm{d}_{uX}(\omega + uH) = \mathrm{d}\omega - u\iota_X\omega + u\,\mathrm{d} H = 0$，故 $\mathrm{d}_{uX}(e^{\omega + uH}) = 0$。对实数 $u \neq 0$，向量场 $uX$ 的权为 $u w_j(p)$，$\alpha_u$ 的最高次与零次分量分别为 $e^{uH}\frac{\omega^m}{m!}$ 与 $e^{uH}$，由定理 17.16 即得 (17.24)；两端关于 $u \in {\mathbb{C}}\setminus\{0\}$ 全纯，故等式对一切非零复数 $u$ 成立。

(2) 取 $S^1$-不变 $\omega$-相容度量 $g$，在 $p \in F$ 处辛正交坐标下 $\omega = \sum_j \mathrm{d} x_j\wedge\mathrm{d} y_j$、$\mathrm{d} H = \iota_X\omega = -\sum_j w_j(x_j\mathrm{d} x_j + y_j\mathrm{d} y_j) + O(\abs{x}^2)$，即 $H = H(p) - \frac{1}{2}\sum_j w_j(p)(x_j^2 + y_j^2) + O(\abs{x}^3)$。每个 $w_j(p) > 0$ 贡献两个负 Hessian 特征值，故 $\mu(p) = 2\#\{j : w_j(p) > 0\}$ 必为偶数；由此 $m_{2k+1} = 0$，隙间条件直接给出 $b_{2k+1}(M) = 0$ 与 $b_{2k}(M) = m_{2k}$，且 (17.24) 在 $u = it$ 处恰好与驻相首项公式一致。 $\blacksquare$

作为等变局域化与超对称指标之间的纽带，考虑有限维向量丛的 Mathai–Quillen 形式及其环路空间路径积分诠释。

> [!IMPORTANT] 命题 17.18（Mathai–Quillen 形式与超对称路径积分局域化）
> 设 $E \to M$ 为闭定向 $2r$ 维流形上的定向实秩 $2r$ 欧氏向量丛，配度量联络 $\nabla^E$、曲率 $R^E \in \Omega^2(M, {\mathfrak{so}}(E))$ 及仅有孤立非退化零点的截面 $s \in \Gamma(M, E)$。引入纤维奇 Grassmann 变量 $\chi^1, \dots, \chi^{2r}$（$\int^B \chi^1\cdots\chi^{2r}\,\mathrm{d}\chi^{2r}\cdots\mathrm{d}\chi^1 = 1$），对 $t \ge 0$ 定义 **Mathai–Quillen 形式**（Mathai–Quillen form）
>
> $$
> U_t(s) \coloneqq (2\pi)^{-r} \int^B \exp\!\left(-t^2\frac{\abs{s}^2}{2}
>   + \frac{1}{2}\langle \chi, R^E\chi\rangle
>   + i t \langle \nabla^E s, \chi\rangle\right)\mathrm{d}\chi. \tag{17.25}
> $$
>
> 则：(1) $\mathrm{d} U_t(s) = 0$ 且 $\frac{\mathrm{d}}{\mathrm{d} t}U_t(s)$ 恰当；(2) $U_0(s) = \operatorname{Pf}\bigl(\frac{R^E}{2\pi}\bigr) = e(E, \nabla^E)$；(3) 当 $t \to +\infty$ 时，$\int_M U_t(s) \to \sum_{s(p)=0}\operatorname{sgn}\det(\nabla^E s(p))$。取 $E = TM, s = \nabla f$ 时即统一 Gauss–Bonnet–Chern 与 Poincaré–Hopf 公式：$\int_M \operatorname{Pf}(R^{TM}/(2\pi)) = \sum_{p\in\operatorname{Crit}(f)}(-1)^{\mu(p)} = \chi(M)$。

**证明.** 记 (17.25) 指数为 $S_t$，构作奇导子 $\delta \coloneqq \nabla^E + it\sum_{a=1}^{2r} s_a \frac{\partial}{\partial\chi^a}$。由 Bianchi 恒等式 $\nabla^E R^E = 0$、$(\nabla^E)^2 s = R^E s$ 及反对称性 $R^E_{ac} = -R^E_{ca}$（使 $\sum_{a,c} s_a R^E_{ac}\chi^c = -\langle R^E s, \chi\rangle$），立验 $\delta(S_t) = 0$，从而 $\mathrm{d} U_t(s) = (2\pi)^{-r}\int^B \delta(e^{S_t})\,\mathrm{d}\chi = 0$。同理 $\frac{\mathrm{d}}{\mathrm{d} t}e^{S_t} = \delta(i\langle s, \chi\rangle e^{S_t})$ 表明 $\frac{\mathrm{d}}{\mathrm{d} t}U_t(s)$ 恰当，故 $\int_M U_t(s)$ 与 $t$ 无关。当 $t = 0$ 时，$\int^B e^{\frac{1}{2}\chi^T R^E\chi}\,\mathrm{d}\chi = \operatorname{Pf}(R^E)$ 给出 $e(E, \nabla^E)$。当 $t \to +\infty$ 时，积分局域化于 $s(p) = 0$ 附近线性化 $s(x) = Ax + O(\abs{x}^2)$：Grassmann 积分从 $\frac{1}{(2r)!}(it\langle A\mathrm{d} x, \chi\rangle)^{2r}$ 提取 $+t^{2r}\det A\,\mathrm{d}^{2r}x$，乘以高斯积分 $(2\pi/t^2)^r\abs{\det A}^{-1}$ 与 $(2\pi)^{-r}$ 恰得 $\operatorname{sgn}\det A$；对 $s = \nabla f$ 则为 $(-1)^{\mu(p)}$。 $\blacksquare$

从形式路径积分看，一维超对称非线性 $\sigma$-模型的 Witten 指标 $\operatorname{Tr}\bigl((-1)^F e^{-\beta H}\bigr)$ 对应于在自由环路空间 $LM \coloneqq C^\infty(S^1, M)$ 上对周期玻色与费米路径积分：环路旋转 $S^1 \curvearrowright LM$ 由速度向量场 $\dot{x}$ 生成，不动点集恰为常值环路 $M \subset LM$，超荷化为等变外微分 $Q = \mathrm{d} - \iota_{\dot{x}}$。将 Duistermaat–Heckman 局域化形式推广至 $LM$，无限维法丛正则化 Pfaffian 比率把指标局域化为 $M$ 上的曲率示性类积分：以旋量 Dirac 算子为超荷的 $\mathcal{N}=1$ 模型给出 $\widehat{A}$-亏格（卷五第 19 章 Atiyah–Singer 指标定理），以 de Rham 复形为态空间的 $\mathcal{N}=2$ 模型给出 Gauss–Bonnet–Chern 公式。

### Witten 拉普拉斯算子的谱隙分离与瞬子隧穿数值验证

利用奇数网格上的 Fourier 谱外微分矩阵构造严格保持离散超对称代数（$\Delta_t^{(0)} = D_t^\top D_t$、$\Delta_t^{(1)} = D_t D_t^\top$ 且二维上链满足 $d_1 d_0 = 0$）的离散 Witten 拉普拉斯算子：在 $S^1$ 上检验 $f(\theta) = \cos\theta$ 的谱隙增长 $\sim 2t$，在双井 $f_2(\theta) = \cos(2\theta)$ 上拟合瞬子隧穿率 $e^{-t\Delta f}$ 并核验精确渐近式 (17.21)，并在二维环面 ${\mathbb{T}}^2$ 上对 $f(\theta,\phi) = \cos\theta + \cos\phi$ 验证 Betti 数 $(1, 2, 1)$ 与 Witten 指标恒为零。

```python
import numpy as np
from scipy import sparse
from scipy.linalg import eigvalsh

def spectral_dt(n, f_vals, t):
    # Odd-grid Fourier spectral exterior derivative d + t f'
    assert n % 2 == 1
    k = np.fft.fftfreq(n, d=1.0 / n)
    D = np.fft.ifft(1j * k[:, None] * np.fft.fft(np.eye(n), axis=0), axis=0).real
    return D + t * np.diag(D @ f_vals)

# (1) S1 with perfect Morse function f(theta) = cos(theta)
n1 = 71
th1 = np.linspace(0.0, 2.0 * np.pi, n1, endpoint=False)
gaps_s1 = []
for t in (0.0, 2.0, 5.0, 10.0):
    Dt = spectral_dt(n1, np.cos(th1), t)
    e0, e1 = eigvalsh(Dt.T @ Dt), eigvalsh(Dt @ Dt.T)
    wi = float(np.sum(np.exp(-0.5 * e0)) - np.sum(np.exp(-0.5 * e1)))
    gaps_s1.append(float(e0[1]))
    assert abs(e0[0]) < 1e-11 and abs(e1[0]) < 1e-11
    assert np.max(np.abs(e0[1:] - e1[1:])) < 1e-9 and abs(wi) < 1e-11
assert abs(gaps_s1[0] - 1.0) < 1e-11 and 19.0 < gaps_s1[-1] < 20.0

# (2) S1 with double-well f2(theta) = cos(2 theta), Delta f = 2
ts = np.array([2.0, 3.0, 4.0, 5.0, 6.0])
amps, ratios = [], []
for t in ts:
    Dt = spectral_dt(n1, np.cos(2.0 * th1), float(t))
    e0 = eigvalsh(Dt.T @ Dt)
    assert abs(e0[0]) < 1e-11 and e0[2] > 6.0 * t
    amps.append(np.sqrt(e0[1]))
    ratios.append(e0[1] / ((16.0 * t / np.pi) * np.exp(-4.0 * t)))
slope, _ = np.polyfit(ts, np.log(np.array(amps) / np.sqrt(ts)), 1)
assert abs(slope + 2.0) < 0.03 and abs(ratios[-1] - 1.0) < 0.03

# (3) T2 with f(theta, phi) = cos(theta) + cos(phi)
n2 = 21
th2 = np.linspace(0.0, 2.0 * np.pi, n2, endpoint=False)
I2 = sparse.eye(n2, format="csr")
gaps_t2 = []
for t in (0.0, 2.0, 5.0, 10.0):
    Dx = sparse.csr_matrix(spectral_dt(n2, np.cos(th2), t))
    Dy = sparse.csr_matrix(spectral_dt(n2, np.cos(th2), t))
    d0 = sparse.vstack([sparse.kron(Dx, I2), sparse.kron(I2, Dy)], format="csr")
    d1 = sparse.hstack([-sparse.kron(I2, Dy), sparse.kron(Dx, I2)], format="csr")
    assert sparse.linalg.norm(d1 @ d0) < 1e-11
    e0 = eigvalsh((d0.T @ d0).toarray())
    e1 = eigvalsh((d0 @ d0.T + d1.T @ d1).toarray())
    e2 = eigvalsh((d1 @ d1.T).toarray())
    betti = tuple(int(np.sum(ev < 1e-6)) for ev in (e0, e1, e2))
    wi = float(
        np.sum(np.exp(-0.5 * e0))
        - np.sum(np.exp(-0.5 * e1))
        + np.sum(np.exp(-0.5 * e2))
    )
    gaps_t2.append(float(e0[1]))
    assert betti == (1, 2, 1) and abs(wi) < 1e-10
assert abs(gaps_t2[-1] - gaps_s1[-1]) < 0.05
print("S1 gaps:", [round(v, 4) for v in gaps_s1], "WKB slope:", round(slope, 4))
print("T2 gaps:", [round(v, 4) for v in gaps_t2], "ratio@t=6:", round(ratios[-1], 4))
```

> [!WARNING] 超对称量子力学与局域化分析中的四类典型误区
> 1. **误将 $\operatorname{Ind}_W(H) = 0$ 等同于超对称自发破缺**：定理 17.3(3) 仅保证 $\operatorname{Ind}_W(H) \neq 0 \implies \ker H \neq \{0\}$，逆命题不成立。例如 $S^1$ 与 ${\mathbb{T}}^2$ 上 $\operatorname{Ind}_W(\Delta_t) = \chi = 0$，但玻色与费米零模成对存在（$b_0 = 1 > 0$），超对称并未破缺。
> 2. **将任意阶微扰零模混同为真实调和形式**：对非完备 Morse 函数，全部 $m_k$ 个局部谐振子基态在 $1/t$ 微扰论的每一阶均保持零能量；唯有计入非微扰瞬子隧穿 $O(t e^{-2t\Delta f})$，多余的 $m_k - b_k$ 个态才被抬升。
> 3. **在含连续谱的开放系统上盲用 $\beta$-无关性**：例如超势 $W(x)=\tanh x$ 的伴算子有连续谱，两热算子均非迹类，故普通热超迹没有定义。若改取热算子之差的相对迹，散射态也会贡献，该正则化指标可以依赖 $\beta$ 并取非整数值。
> 4. **等变局域化中忽略局部定向或高维不动点**：(17.23) 中的权乘积 $\prod_j w_j(p)$ 严格依赖正定向标架（如 $S^2$ 南北极权异号为 $\pm 1$，漏记负号会把面积算成 $0$）；若不动点含正维子流形，须改用等变 Euler 类 $e_{S^1}(\nu_{F_i})$ 并在不动点子流形上积分。

> [!NOTE] 多维视角与跨卷贯通：超对称、Morse 理论与等变局域化的统一架构
> 本章四大核心机制构成如下闭环结构：
>
> ![矢量示意图](./figures/tikz-b62fd531b4.svg)
>
> 跨卷与本卷衔接：(1) 超迹与 ${\mathbb{Z}}_2$-分次代数承接卷一第 13 章；(2) Witten 形变与 Mathai–Quillen 形式把卷五第 17 章 Morse 理论与卷五第 19 章 Hodge–Atiyah–Singer 指标定理统一于同一超对称框架；(3) Duistermaat–Heckman 公式深化了卷五第 8 章辛动量映射的全局几何；(4) 幂零超荷 $Q^2 = 0$ 的上同调筛选机制直接呼应第 16 章规范场论的 BRST 上同调，而等变局域化与超对称基态环结构将成为第 18–19 章拓扑场论、Gromov–Witten 不变量与镜像对称的核心计算引擎。

## 本章习题

1. **17.1** **[基础]**  考虑一维超对称量子力学系统 $H = \operatorname{diag}(H_+, H_-) = -\frac{\mathrm{d}^2}{\mathrm{d} x^2} + W(x)^2 - W'(x)(-1)^F$ 作用在 ${\mathcal{H}} = L^2({\mathbb{R}})\oplus L^2({\mathbb{R}})$ 上，其中光滑超势 $W \in C^\infty({\mathbb{R}}, {\mathbb{R}})$ 满足当 $x \to \pm\infty$ 时极限 $W(\pm\infty) \in [-\infty, +\infty]\setminus\{0\}$ 存在（即在无穷远一致远离零）。
  (1) 显式求解一阶零模方程 $A\psi_+ = 0$ 与 $A^*\psi_- = 0$，证明 $H$ 存在可归一化零能基态当且仅当 $W(+\infty)$ 与 $W(-\infty)$ 异号，并导出 $\dim\ker H_+ - \dim\ker H_- = \frac{1}{2}\bigl(\operatorname{sgn} W(+\infty) - \operatorname{sgn} W(-\infty)\bigr)$，当 $e^{-\beta H}$ 为迹类时它就是 $\operatorname{Ind}_W(H)$；
  (2) 对超对称谐振子 $W(x) = \omega x$（$\omega > 0$）显式写出 $H_+$ 与 $H_-$ 的全部特征值与归一化特征函数，直接验证全部正能级的玻色–费米配对与唯一零模，并对比 $W(x) = \omega x^2 + c$（$\omega > 0$）的超对称破缺机制。
2. **17.2** **[基础]**  在配备标准度量 $\mathrm{d}\theta^2$ 的圆周 $S^1 = {\mathbb{R}}/2\pi{\mathbb{Z}}$ 上，给定光滑函数 $f \in C^\infty(S^1, {\mathbb{R}})$。
  (1) 显式计算 Witten 形变算子 $\mathrm{d}_t : \Omega^0(S^1) \to \Omega^1(S^1)$、伴随算子 $\mathrm{d}_t^* : \Omega^1(S^1) \to \Omega^0(S^1)$ 以及作用在 $0$-形式与 $1$-形式上的 Witten 拉普拉斯算子 $\Delta_t^{(0)}$ 与 $\Delta_t^{(1)}$；
  (2) 显式构造 $\ker\Delta_t^{(0)}$ 与 $\ker\Delta_t^{(1)}$ 的归一化基底，并针对 $f(\theta) = \cos\theta$ 用 Laplace 渐近法计算当 $t \to +\infty$ 时零模在临界点 $\theta = \pi$ 与 $\theta = 0$ 附近的高斯局域化主项。
3. **17.3** **[进阶]**  设 $(M, g)$ 为闭定向 $n$ 维黎曼流形，$f \in C^\infty(M, {\mathbb{R}})$，$t \in {\mathbb{R}}$。
  (1) 严格证明 $T_t(\omega) = e^{-tf}\omega$ 诱导出上同调同构 $H^k(\Omega^\bullet(M), \mathrm{d}_t) \cong H_{\mathrm{dR}}^k(M; {\mathbb{R}})$；
  (2) 利用 $\Delta_t^{(k)}$ 的椭圆性与自伴性证明 Witten–Hodge 正交分解 $\Omega^k(M) = \ker\Delta_t^{(k)} \oplus \operatorname{im}\mathrm{d}_t \oplus \operatorname{im}\mathrm{d}_t^*$，从而证明 $\dim\ker\Delta_t^{(k)} = \dim H_{\mathrm{dR}}^k(M; {\mathbb{R}})$ 对一切 $t \in {\mathbb{R}}$ 与 $f$ 严格不变；
  (3) 由此直接验证 $\operatorname{Tr}\bigl((-1)^F e^{-\beta\Delta_t}\bigr) = \chi(M)$ 与 $\beta > 0$ 及 $t \in {\mathbb{R}}$ 均无关。
4. **17.4** **[进阶]**  考虑单位球面 $S^2 \subset {\mathbb{R}}^3$，配标准面积 $2$-形式 $\omega = \sin\theta\,\mathrm{d}\theta\wedge\mathrm{d}\varphi$ 以及绕 $z$ 轴的圆群旋转向量场 $X = \frac{\partial}{\partial\varphi}$。
  (1) 验证 $\iota_X\omega = \mathrm{d} H$（其中 $H = \cos\theta$），并验证 $\alpha \coloneqq \omega + H$ 关于 $\mathrm{d}_X = \mathrm{d} - \iota_X$、$\alpha_u \coloneqq e^{\omega + uH}$ 关于 $\mathrm{d}_{uX} = \mathrm{d} - u\iota_X$ 均等变闭；
  (2) 在北极 $N$ 与南极 $S$ 的正定向局部坐标中显式计算旋转权 $w(N)$ 与 $w(S)$；
  (3) 应用 ABBV 局域化定理 (17.23) 对 $\alpha$ 积分算出球面面积 $\operatorname{Area}(S^2) = 4\pi$；再应用 Duistermaat–Heckman 公式 (17.24) 计算 $\int_{S^2} e^{u\cos\theta}\omega$，取 $u \to 0$ 极限并核验其与直接积分完全一致。
5. **17.5** **[挑战]**  考虑 ${\mathbb{R}}^2$（配标准欧氏度量）上的二维对称双井 Morse 函数 $f(x, y) \coloneqq \frac{1}{4}(x^2 - 1)^2 + \frac{1}{2}y^2$。
  (1) 求出 $f$ 的全部临界点、Hessian 矩阵与 Morse 指标，并显式解出沿负梯度流 $\frac{\mathrm{d}\gamma}{\mathrm{d} u} = -\nabla f(\gamma)$ 从鞍点 $q = (0, 0)$ 连向两极小值 $p_\pm = (\pm 1, 0)$ 的两条瞬子轨线 $\gamma_\pm(u)$；
  (2) 验证 Morse–Smale 横截性，选定各不稳定流形定向并计算瞬子符号 $\varepsilon(\gamma_\pm)$ 与 Morse 上边缘算子 $\delta_{\mathrm{M}}$，进而确定 Morse 上同调；
  (3) 计算单瞬子欧氏作用量 $S_E[\gamma_\pm]$，用沿井间通道重叠的截断 WKB 试探态 $\phi$ 推导出矩阵元 $\langle \mathrm{d}_t\phi_{t,p_\pm}, \phi_{t,q}\rangle$ 的 WKB 阶与精确前置因子，并给出 $\Delta_t^{(0)}$ 第一激发特征值 $\lambda_1(t)$ 随 $t \to +\infty$ 的指数劈裂渐近式。
6. **17.6** **[编程]**  编写自包含 Python（NumPy/SciPy）程序，在奇数网格（如 $N = 95$）上分别采用 (a) 因子化超对称离散化（$\Delta_t^{(0)} = D_t^\top D_t$、$\Delta_t^{(1)} = D_t D_t^\top$）与 (b) 直接 Witten–Bochner 谱离散化（$H_\pm = -D_2 + t^2(f')^2 \mp t f''$）离散 $S^1$ 上的 Witten 拉普拉斯算子。针对 $f_1(\theta) = \cos\theta$ 与非对称双井函数 $f_2(\theta) = \cos(2\theta) + 0.4\sin\theta$，遍历 $t \in \{0, 1, 3, 6, 10\}$ 与 $\beta \in \{0.05, 0.2, 1.0, 5.0\}$，以断言数值验证：(1) 两种离散化下前 $20$ 个特征值均满足数值上的玻色–费米配对（偏差 $< 10^{-10}$）；(2) Witten 指标 $\operatorname{Tr}(e^{-\beta\Delta_t^{(0)}}) - \operatorname{Tr}(e^{-\beta\Delta_t^{(1)}})$ 对所有 $(t, \beta)$ 均恒等于 $0$（绝对误差 $< 10^{-10}$）；(3) 用 $D_t$ 的奇异值分辨极小的正能级和零模，验证零模维数满足 $b_0 = b_1 = 1$ 且 $f_2$ 的次低能态展现隧穿指数衰减。
