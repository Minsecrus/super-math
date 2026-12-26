# 第 14 章 高度机器、Mordell–Weil 下降与 Faltings 定理路线

> [!TIP] 用算术高度衡量有理点复杂度并证明高亏格曲线有理点有限
> 本章将第 3 章关于椭圆曲线有理点的定性结构展开为可定量、可计算且直通高亏格曲线的算术几何体系：
>
> 1. 由数域绝对值的乘积公式建立射影空间上的对数 **Weil 高度**，借助 **Northcott 有限性定理**与 **Weil 高度机器**将代数几何中的线丛拉回转化为算术高度函数；再通过 Tate 望远镜极限消去 $O(1)$ 误差，在 Abel 簇上构造正定二次型 **Néron–Tate 典范高度**，精确刻画挠点与秩，并串联 Nagell–Lutz、Mazur 与 Merel 的挠群有界层级；
> 2. 通过 Galois 上同调与 Kummer 局部–整体正合列引入可计算的 **$m$-Selmer 群**与度量局部–整体障碍的 **Tate–Shafarevich 群 $\mathrm{III}(E/K)$**，借助非分歧 Kummer 扩张与 Hermite–Minkowski 定理完整证明弱 Mordell–Weil 定理与 Mordell–Weil 定理，阐述 Cassels–Tate 交错配对，并执行完全 $2$-下降法与 Selmer 三次曲线反例分析；
> 3. 剖析 **Faltings 定理（Mordell 猜想）**的两条核心证明主干：Parshin 构造与 Faltings 的 Arakelov 模高度/同源高度比较/Tate 同态猜想路线，以及将 Roth 丢番图逼近思想几何化到 $C \times C$ 上的 Mumford 间隙原理与 Vojta 不等式路线；最后给出当 $\operatorname{rank} J({\mathbb{Q}}) < g$ 时用于确定 $C({\mathbb{Q}})$ 的 **Chabauty–Coleman $p$-进积分方法**。

## 14.1 Weil 高度机器与 Néron–Tate 典范高度

设 $K$ 为数域，$M_K$ 为 $K$ 的全部位（等价绝对值类）集合，分为无穷位 $M_K^\infty$ 与有限素位 $M_K^0$。对每个位 $v \in M_K$，将其规范化绝对值 $|\cdot|_v$ 选定为在 ${\mathbb{Q}}$ 上与标准实绝对值 $|\cdot|_\infty$ 或 $p$-进绝对值 $|p|_p = p^{-1}$ 一致，并记局部次数 $n_v \coloneqq [K_v : {\mathbb{Q}}_v]$（其中 ${\mathbb{Q}}_v = {\mathbb{R}}$ 或 ${\mathbb{Q}}_p$）。由第 1 章代数数论基本事实，对任意 $x \in K^\times$ 均有**乘积公式**（product formula）：

$$
\prod_{v \in M_K} |x|_v^{n_v} = 1, \qquad
  \sum_{v \in M_K} n_v \ln |x|_v = 0. \tag{14.1}
$$

> [!NOTE] 定义 14.1（绝对对数 Weil 高度）
> 设 $P = [x_0 : x_1 : \cdots : x_n] \in {\mathbb{P}}^n({\overline{\mathbb{Q}}})$，选取包含全部齐次坐标 $x_0, \dots, x_n$ 的数域 $K$。定义 $P$ 的**绝对乘性高度**（absolute multiplicative height）与**绝对对数 Weil 高度**（absolute logarithmic Weil height）为
>
> $$
> \begin{aligned}
> H(P) &\coloneqq \Bigl(\prod_{v \in M_K} \max_{0 \le i \le n} |x_i|_v^{n_v}\Bigr)^{1/[K:{\mathbb{Q}}]}, \\
>   h(P) &\coloneqq \ln H(P) = \frac{1}{[K:{\mathbb{Q}}]} \sum_{v \in M_K} n_v \ln \max_{0 \le i \le n} |x_i|_v.
> \end{aligned}
> $$
>
> 对代数数 $\alpha \in {\overline{\mathbb{Q}}}$，定义其高度 $h(\alpha) \coloneqq h([\alpha : 1])$。

由乘积公式 (14.1)，将坐标整体乘以任意 $\lambda \in K^\times$ 使每个局部最大值乘以 $|\lambda|_v^{n_v}$，总乘积不变，故 $H(P)$ 与 $h(P)$ 不依赖齐次代表元的选取；再由数域扩张的局部次数求和公式 $\sum_{w \mid v} [L_w : K_v] = [L : K]$，$H(P)$ 与 $h(P)$ 亦不依赖数域 $K$ 的选取，从而良定义于整个 ${\mathbb{P}}^n({\overline{\mathbb{Q}}})$ 且恒满足 $h(P) \ge 0$（将某一非零坐标缩放为 $1$ 后，每一项 $\max_i |x_i|_v \ge 1$）。当 $K = {\mathbb{Q}}$ 时，取互素整数代表元 $x_0, \dots, x_n \in {\mathbb{Z}}$（$\gcd(x_0,\dots,x_n) = 1$），所有有限位均给出 $\max_i |x_i|_p = 1$，于是退化为朴素高度

$$
H(P) = \max_{0 \le i \le n} |x_i|, \qquad h(P) = \ln \max_{0 \le i \le n} |x_i|.
$$

特别地，对既约分数 $a/b \in {\mathbb{Q}}$（$b \ge 1, \gcd(a,b)=1$），有 $h(a/b) = \ln\max(|a|, b)$。此外，因 Galois 共轭仅置换局部嵌入，$h$ 在 $\operatorname{Gal}({\overline{\mathbb{Q}}}/{\mathbb{Q}})$ 作用下不变：$h(\sigma(P)) = h(P)$。

> [!IMPORTANT] 定理 14.2（Northcott 有限性定理）
> 对任意正整数 $n, D \ge 1$ 及实数 $B \ge 0$，集合
>
> $$
> \bigl\{ P \in {\mathbb{P}}^n({\overline{\mathbb{Q}}}) : [{\mathbb{Q}}(P) : {\mathbb{Q}}] \le D,\; h(P) \le B \bigr\}
> $$
>
> 为有限集（其中 ${\mathbb{Q}}(P)$ 为由 $P$ 的仿射坐标比值生成的域）。特别地，对任意数域 $K$，集合 $\{P \in {\mathbb{P}}^n(K) : h(P) \le B\}$ 有限。

**证明.** 先证 $n = 1$ 的情形。设 $\alpha \in {\overline{\mathbb{Q}}}$ 满足 $d \coloneqq [{\mathbb{Q}}(\alpha):{\mathbb{Q}}] \le D$ 且 $H(\alpha) \le e^B$，记 $\alpha_1, \dots, \alpha_d$ 为 $\alpha$ 在 ${\mathbb{Q}}$ 上的全部共轭根，并记 $f_\alpha(T) = \prod_{j=1}^d (T - \alpha_j) = T^d + \sum_{k=1}^d (-1)^k s_k T^{d-k} \in {\mathbb{Q}}[T]$ 为其首一极小多项式。在 $\alpha$ 的正规闭包 $L$ 中，对每一有限位 $w \in M_L^0$，由非阿基米德三角不等式有 $|s_k|_w \le \prod_{j=1}^d \max(1, |\alpha_j|_w)$；对每一无穷位 $w \in M_L^\infty$，由 $\binom{d}{k} \le 2^d$ 有 $|s_k|_w \le 2^d \prod_{j=1}^d \max(1, |\alpha_j|_w)$。将 $P_f \coloneqq [1 : -s_1 : \cdots : (-1)^d s_d] \in {\mathbb{P}}^d({\mathbb{Q}})$ 代入定义 14.1，并利用 $H(\alpha_j) = H(\alpha)$：

$$
H(P_f) \le 2^d \prod_{j=1}^d H(\alpha_j) = (2 H(\alpha))^d \le (2 e^B)^D.
$$

由于 $P_f \in {\mathbb{P}}^d({\mathbb{Q}})$，写成既约整系数向量后其每个分量绝对值至多为 $(2 e^B)^D$，故此类有理系数首一多项式 $f_\alpha$ 仅有有限个，从而满足条件的 $\alpha$ 仅有有限个。

对一般维数 $n \ge 1$，将 $P = [x_0 : \cdots : x_n]$ 按某个非零坐标 $x_r$ 规范化为 $x_r = 1$。对每个 $i \neq r$，有 $h(x_i) = h([x_i : 1]) \le h(P) \le B$ 且 $[{\mathbb{Q}}(x_i) : {\mathbb{Q}}] \le [{\mathbb{Q}}(P) : {\mathbb{Q}}] \le D$。由 $n = 1$ 情形每个分量 $x_i$ 仅有有限种可能，故此类点 $P$ 总数必有限。 $\blacksquare$

> [!IMPORTANT] 命题 14.3（射影态射下的高度变换与结式估计）
> 设 $\varphi = [F_0 : \cdots : F_m] : {\mathbb{P}}^n \to {\mathbb{P}}^m$ 是由定义在 ${\overline{\mathbb{Q}}}$ 上、无公共非平凡零点的 $d$ 次齐次多项式 $F_0, \dots, F_m$ 给出的态射（$d \ge 1$）。则存在仅依赖 $\varphi$ 的常数 $C_1, C_2 \ge 0$，使对一切 $P \in {\mathbb{P}}^n({\overline{\mathbb{Q}}})$ 均有
>
> $$
> d\, h(P) - C_1 \;\le\; h(\varphi(P)) \;\le\; d\, h(P) + C_2. \tag{14.2}
> $$

**证明.** 取数域 $K$ 同时包含 $P = [x_0:\cdots:x_n]$ 的坐标与诸 $F_j$ 的全部系数。令 $N \coloneqq \binom{n+d}{d}$ 为 $n+1$ 元 $d$ 次单项式个数。对每个位 $v \in M_K$，记 $\|F\|_v$ 为所有 $F_j$ 系数的 $v$-进模最大值，$\|x\|_v \coloneqq \max_i |x_i|_v$。按三角不等式，对有限位有 $\|F(x)\|_v \le \|F\|_v \|x\|_v^d$，对无穷位有 $\|F(x)\|_v \le N \|F\|_v \|x\|_v^d$。取对数并按 $n_v/[K:{\mathbb{Q}}]$ 求和立即得上界 $h(\varphi(P)) \le d\,h(P) + C_2$（其中 $C_2 = \ln N + h_{\mathrm{coeff}}(F)$）。

对于下界，因 $F_0, \dots, F_m$ 在 ${\mathbb{P}}^n({\overline{\mathbb{Q}}})$ 上无公共零点，由 Hilbert 零点定理（卷四第 12 章），存在整数 $e \ge d$ 及齐次多项式 $G_{ij} \in K[X_0,\dots,X_n]$（次数 $e - d$）使得对每个 $i \in \{0, \dots, n\}$ 均有恒等式

$$
X_i^e = \sum_{j=0}^m G_{ij}(X_0, \dots, X_n)\, F_j(X_0, \dots, X_n).
$$

（当 $n = m = 1$ 时，$G_{ij}$ 可直接取为 $F_0, F_1$ 的结式 Bézout 组合，且 $e = 2d - 1$。）对任意位 $v \in M_K$，用三角不等式估计上式右侧得 $\|x\|_v^e \le \kappa_v \|G\|_v \|x\|_v^{e-d} \|F(x)\|_v$（其中 $\kappa_v = 1$ 对有限位，$\kappa_v = (m+1)\binom{n+e-d}{n}$ 对无穷位）。两边消去 $\|x\|_v^{e-d} > 0$ 并取对数按 $n_v/[K:{\mathbb{Q}}]$ 求和，即得 $d\,h(P) \le h(\varphi(P)) + C_1$。 $\blacksquare$

借助射影嵌入与极丰富线丛分解，上述估计可系统推广为任意光滑射影簇上的高度函子，称为 **Weil 高度机器**。

> [!IMPORTANT] 定理 14.4（Weil 高度机器）
> 对定义在 ${\overline{\mathbb{Q}}}$ 上的每个光滑射影簇 $X$，存在唯一的群同态
>
> $$
> h_{X,\bullet} : \operatorname{Pic}(X) \longrightarrow \mathrm{Map}(X({\overline{\mathbb{Q}}}), {\mathbb{R}}) / O(1), \qquad L \longmapsto h_L \bmod O(1)
> $$
>
> （其中 $O(1)$ 表示 $X({\overline{\mathbb{Q}}})$ 上的全体有界实值函数空间），满足以下性质：
>
> 1. **（规范化）** 对 $X = {\mathbb{P}}^n$ 与超平面线丛 $L = {\mathcal{O}}_{{\mathbb{P}}^n}(1)$，$h_{{\mathcal{O}}_{{\mathbb{P}}^n}(1)}(P) = h(P) + O(1)$；
> 2. **（函子性）** 对任意态射 $f : X \to Y$ 与 $L \in \operatorname{Pic}(Y)$，$h_{f^* L}(P) = h_L(f(P)) + O(1)$；
> 3. **（可加性）** 对任意 $L_1, L_2 \in \operatorname{Pic}(X)$，$h_{L_1 \otimes L_2} = h_{L_1} + h_{L_2} + O(1)$；
> 4. **（基点外正性）** 若 $D$ 为有效除子且 $\operatorname{Bs}|D|$ 为其基轨迹，则对一切 $P \in (X \setminus \operatorname{Bs}|D|)({\overline{\mathbb{Q}}})$ 有 $h_D(P) \ge -O(1)$；
> 5. **（有界集合有限性）** 若 $L$ 为丰富线丛，则对任意 $D, B$，集合 $\{P \in X({\overline{\mathbb{Q}}}) : [{\mathbb{Q}}(P):{\mathbb{Q}}] \le D,\; h_L(P) \le B\}$ 有限。

**证明要点.** 若 $L$ 极丰富，选取由完整线性系诱导的闭嵌入 $\iota : X \hookrightarrow {\mathbb{P}}^n$ 使 $L \cong \iota^* {\mathcal{O}}_{{\mathbb{P}}^n}(1)$，置 $h_L(P) \coloneqq h(\iota(P))$。两个不同极丰富嵌入 $\iota_1, \iota_2$ 给出 $h(\iota_1(P)) = h(\iota_2(P)) + O(1)$（详证见习题 14.5），且由 Segre 嵌入 ${\mathbb{P}}^m \times {\mathbb{P}}^n \hookrightarrow {\mathbb{P}}^{mn+m+n}$ 上恒等式 $h(s(P, Q)) = h(P) + h(Q)$ 立得极丰富线丛的可加性。对一般 $L \in \operatorname{Pic}(X)$，取充分丰富的线丛 $M$ 使 $L_1 \coloneqq L \otimes M$ 与 $L_2 \coloneqq M$ 均极丰富，则 $L \cong L_1 \otimes L_2^{-1}$，定义 $h_L \coloneqq h_{L_1} - h_{L_2} \bmod O(1)$。可加性保证该定义与分解选取无关，从而给出良定义的群同态 $\operatorname{Pic}(X) \to \mathrm{Map}(X({\overline{\mathbb{Q}}}),{\mathbb{R}})/O(1)$。性质 (4) 将 $D$ 的截面写成极丰富线丛之比后由坐标最大值比较得出；性质 (5) 由 $L^{\otimes k}$ 极丰富与定理 14.2 直接推出。 $\blacksquare$

> **注 14.5（Arakelov 几何中的无误差代表元）**：Weil 高度机器在模去有界函数 $O(1)$ 的意义下唯一。设 $X$ 与丰富线丛 $L$ 均定义在 ${\mathbb{Q}}$ 上。若选取 $X$ 在 ${\mathbb{Z}}$ 上的固有平坦整模型 $\mathcal{X}$ 并在延拓线丛 $\mathcal{L}$ 的复纤维上赋予 Hermite 度量（构成 Hermite 线丛 $\overline{\mathcal{L}}$），则 Arakelov 算术相交数（详见第 15 与第 19 章）为任意 $d$ 维闭整子簇 $Z \subset X$（整闭包 $\mathcal{Z} \subset \mathcal{X}$）给出**不含 $O(1)$ 歧义**的规范高度：

$$
h_{\overline{\mathcal{L}}}(Z) \coloneqq \frac{\widehat{\deg}\bigl(\widehat{c}_1(\overline{\mathcal{L}})^{d+1} \mid \mathcal{Z}\bigr)}{(d+1)\deg_L(Z)},
$$

当 $Z = \{P\}$ 为 $0$ 维闭点时即精确落在 $h_L(P) + O(1)$ 等价类中。

在具备群结构的 Abel 簇（特别是椭圆曲线）上，无需引入外部度量即可用动力学极限完全消去 $O(1)$ 误差，获得高度精确的二次型。

> [!IMPORTANT] 定理 14.6（Néron–Tate 典范高度与正定二次型）
> 设 $A$ 为定义在 ${\overline{\mathbb{Q}}}$ 上的 Abel 簇，$D$ 为 $A$ 上的对称除子（即 $[-1]^* D \sim D$）。则存在唯一的函数 $\widehat{h}_D : A({\overline{\mathbb{Q}}}) \to {\mathbb{R}}$，称为关于 $D$ 的 **Néron–Tate 典范高度**（Néron–Tate canonical height），满足：
>
> 1. $\widehat{h}_D(P) = h_D(P) + O(1)$，其中 $h_D$ 为定理 14.4 赋予的 Weil 高度；
> 2. **（严格二次齐次性）** 对任意整数 $m \in {\mathbb{Z}}$ 与 $P \in A({\overline{\mathbb{Q}}})$，$\widehat{h}_D(mP) = m^2 \widehat{h}_D(P)$；
> 3. **（平行四边形恒等式与双线性配对）** 对一切 $P, Q \in A({\overline{\mathbb{Q}}})$ 有
>
> $$
> \widehat{h}_D(P + Q) + \widehat{h}_D(P - Q) = 2\widehat{h}_D(P) + 2\widehat{h}_D(Q), \tag{14.3}
> $$
>
>   故 $\langle P, Q \rangle_D \coloneqq \frac{1}{2}\bigl(\widehat{h}_D(P + Q) - \widehat{h}_D(P) - \widehat{h}_D(Q)\bigr)$ 为对称双线性型；
> 4. **（正定性与挠点刻画）** 若 $D$ 为对称丰富除子，则 $\widehat{h}_D(P) \ge 0$，且 $\widehat{h}_D(P) = 0$ 当且仅当 $P \in A({\overline{\mathbb{Q}}})_{\mathrm{tors}}$；对 $A$ 的任意定义数域 $K$，$\widehat{h}_D$ 诱导出有限维实向量空间 $A(K) \otimes_{\mathbb{Z}} {\mathbb{R}}$ 上的**正定二次型**。

**证明.** *存在性与唯一性（Tate 望远镜极限）*。因 $D$ 对称，由 Abel 簇上的立方定理（椭圆曲线情形见下文显式倍乘公式）有 $[2]^* D \sim 4D$。结合定理 14.4(2)–(3)，存在常数 $C \ge 0$ 使对一切 $P \in A({\overline{\mathbb{Q}}})$ 均有 $|h_D(2P) - 4h_D(P)| \le C$。考察序列 $a_n(P) \coloneqq 4^{-n} h_D(2^n P)$：对任意 $N > M \ge 0$，

$$
\bigl|a_N(P) - a_M(P)\bigr| \le \sum_{n=M}^{N-1} \frac{|h_D(2^{n+1}P) - 4h_D(2^n P)|}{4^{n+1}} \le \sum_{n=M}^{N-1} \frac{C}{4^{n+1}} \le \frac{C}{3\cdot 4^M}.
$$

故 $\{a_n(P)\}$ 为 ${\mathbb{R}}$ 中一致 Cauchy 列，收敛至极限 $\widehat{h}_D(P) \coloneqq \lim_{n\to\infty} 4^{-n} h_D(2^n P)$。令 $M = 0, N \to \infty$ 立得 $|\widehat{h}_D(P) - h_D(P)| \le C/3$，且 $\widehat{h}_D(2P) = 4\widehat{h}_D(P)$。若 $\tilde{h}$ 亦满足 (1) 与 $\tilde{h}(2P) = 4\tilde{h}(P)$，则 $|\tilde{h}(P) - \widehat{h}_D(P)| = 4^{-n}|\tilde{h}(2^n P) - \widehat{h}_D(2^n P)| \le 4^{-n} C' \to 0$，故唯一。类似地，由 $[m]^* D \sim m^2 D$ 有 $h_D(mP) = m^2 h_D(P) + O(1)$，代入 $2^n P$ 除以 $4^n$ 取极限即得 $\widehat{h}_D(mP) = m^2\widehat{h}_D(P)$。

*平行四边形恒等式与双线性性*。在 $A \times A$ 上记加法态射 $\sigma(P,Q) = P+Q$、减法态射 $\delta(P,Q) = P-Q$ 及两投影 $p_1, p_2$。立方定理给出线丛同构 $\sigma^* D + \delta^* D \sim 2 p_1^* D + 2 p_2^* D$（对短型椭圆曲线 $E: y^2 = x^3 + ax + b$ 与 $D = 2(O)$，这直接对应恒等式 $h_x(P+Q) + h_x(P-Q) = 2h_x(P) + 2h_x(Q) + O(1)$，源自三元二次映射 $(x_3 x_4 : x_3 z_4 + x_4 z_3 : z_3 z_4) = (W_0 : W_1 : W_2)$ 与 Veronese 估计 $H(ac:ad+bc:bd) \asymp H(a:b)H(c:d)$）。由此存在常数 $B$ 使 $|h_D(P+Q) + h_D(P-Q) - 2h_D(P) - 2h_D(Q)| \le B$。将 $(P, Q)$ 替换为 $(2^n P, 2^n Q)$，同除以 $4^n$ 并令 $n \to \infty$，立即得 (14.3)。由纯代数恒等式（对三变量反复应用 (14.3)），满足平行四边形恒等式的函数自动诱导对称双线性型 $\langle \cdot, \cdot \rangle_D$。

*正定性与挠点刻画*。设 $D$ 丰富，则 $h_D(P) \ge -C_0$，故 $\widehat{h}_D(P) = \lim_{n\to\infty} 4^{-n} h_D(2^n P) \ge 0$。若 $mP = O$（$m \ge 1$），则 $m^2 \widehat{h}_D(P) = \widehat{h}_D(O) = 0$，故 $\widehat{h}_D(P) = 0$。反之，若 $\widehat{h}_D(P) = 0$，取数域 $K$ 使 $P \in A(K)$，则对一切 $k \in {\mathbb{Z}}$ 均有 $\widehat{h}_D(kP) = k^2 \widehat{h}_D(P) = 0$，于是 $h_D(kP) \le C/3$ 对所有 $k \in {\mathbb{Z}}$ 一致有界。由定理 14.4(5)（Northcott 性质），集合 $\{kP : k \in {\mathbb{Z}}\} \subseteq A(K)$ 必有限，即存在 $k_1 \neq k_2$ 使 $(k_1 - k_2)P = O$，故 $P \in A({\overline{\mathbb{Q}}})_{\mathrm{tors}}$。最后，由下文 Mordell–Weil 定理有 $A(K)/A(K)_{\mathrm{tors}}\cong{\mathbb{Z}}^r$；其证明只用到上述非负性及 Northcott 性质。二次型由连续性在 ${\mathbb{R}}^r$ 上半正定。若有非零核向量 $v$，把 $nv$ 的各坐标四舍五入得到的格点与 $nv$ 距离一致有界，故二次型值一致有界，而这些格点组成无穷集，与 Northcott 性质矛盾。 $\blacksquare$

**椭圆曲线上的标准规范化与调节子。**对数域 $K$ 上的短 Weierstrass 椭圆曲线 $E: y^2 = x^3 + ax + b$，度数为 $2$ 的坐标态射 $x : E \to {\mathbb{P}}^1$ 对应对称丰富除子 $2(O)$，其朴素高度为 $h_x(P) \coloneqq h([x(P):1])$（并约定 $h_x(O) = 0$）。为与除子 $(O)$ 对齐，本章与习题全解统一采用标准规范化

$$
\widehat{h}(P) \coloneqq \widehat{h}_{(O)}(P) = \frac{1}{2}\lim_{n\to\infty} \frac{h_x(2^n P)}{4^n}, \tag{14.4}
$$

相应的 BSD 高度配对（对应除子 $2(O)$）为 $\langle P, Q \rangle \coloneqq \widehat{h}(P+Q) - \widehat{h}(P) - \widehat{h}(Q)$（故 $\langle P, P \rangle = 2\widehat{h}(P) = \lim_{n\to\infty} 4^{-n} h_x(2^n P)$）。若 $P_1, \dots, P_r$ 是 $E(K)/E(K)_{\mathrm{tors}}$ 的一组 ${\mathbb{Z}}$-基，则其 Gram 行列式 $R(E/K) \coloneqq \det\bigl(\langle P_i, P_j \rangle\bigr)_{1 \le i,j \le r} > 0$ 称为 $E/K$ 的**椭圆调节子**（elliptic regulator），不依赖基的选取（当 $r = 0$ 时约定 $R(E/K) = 1$）；它将在第 15 章 Birch–Swinnerton-Dyer（BSD）公式中与 $\#\mathrm{III}(E/K)$ 一同刻画 $L(E, s)$ 在 $s = 1$ 处的首项系数。

**挠子群的算术有界层级。**结合定理 14.6(4) 与第 3 章结果，椭圆曲线有理挠点构成三条由特例至一致性的理论台阶：

1. **Nagell–Lutz 定理**（第 3 章）：对整系数短型 $y^2 = x^3 + ax + b$（$D = 4a^3 + 27b^2 \neq 0$），任何非零有理挠点 $(x, y) \in E({\mathbb{Q}})_{\mathrm{tors}}$ 满足 $x, y \in {\mathbb{Z}}$ 且 $y = 0$ 或 $y^2 \mid D$，由此给出求全挠群的有限可判定算法；
2. **Mazur 挠群分类定理**（第 3 章）：$E({\mathbb{Q}})_{\mathrm{tors}}$ 恰同构于 $15$ 种有限阿贝尔群之一（${\mathbb{Z}}/m{\mathbb{Z}}$ 对 $1 \le m \le 10$ 或 $m = 12$，以及 ${\mathbb{Z}}/2{\mathbb{Z}} \times {\mathbb{Z}}/2m{\mathbb{Z}}$ 对 $1 \le m \le 4$）；
3. **Merel 一致有界定理**：对任意正整数 $d \ge 1$，存在仅依赖 $d$ 的显式常数 $B(d) > 0$，使得对任意次数 $[K : {\mathbb{Q}}] \le d$ 的数域 $K$ 以及 $K$ 上任意椭圆曲线 $E$，均有 $\#E(K)_{\mathrm{tors}} \le B(d)$（特别地，当 $d \ge 2$ 时，任何出现在 $E(K)_{\mathrm{tors}}$ 中的素数阶 $p$ 满足 $p \le d^{3d^2}$）。

#### 例 14.7（Tate 局部级数加速计算典范高度）

直接按 (14.4) 在 ${\mathbb{Q}}$ 上对整系数短型曲线的非挠点精确计算 $2^n P$ 时，坐标比特长度按 $4^n$ 指数爆炸（$n = 8$ 即达数万位）。利用齐次倍乘映射 $x(2P) = \Phi(X, Z)/\Psi(X, Z)$，其中

$$
\begin{aligned}
\Phi(X, Z) &= X^4 - 2a X^2 Z^2 - 8b X Z^3 + a^2 Z^4, \\
  \Psi(X, Z) &= 4 Z (X^3 + a X Z^2 + b Z^3),
\end{aligned}
$$

对每个位 $v \in M_{\mathbb{Q}}$ 定义齐次缩放因子 $R_v(Q) \coloneqq \max(|\Phi(X,Z)|_v, |\Psi(X,Z)|_v)/\max(|X|_v, |Z|_v)^4$。由乘积公式，单步倍乘差精确分解为 $h_x(2Q) - 4h_x(Q) = \sum_{v \in M_{\mathbb{Q}}} \ln R_v(Q)$。关键观察在于：对任意不整除结式 $\operatorname{Res}(\Phi, \Psi)$（进而对一切 $p \nmid 2(4a^3 + 27b^2)$）的素数 $p$，$\Phi$ 与 $\Psi$ 模 $p$ 无公共非零根，故 $R_p(Q) \equiv 1$ 恒成立。于是仅有**有限个**坏素位与无穷位贡献非零项，置 $S \coloneqq \{\infty\} \cup \{p \text{ 素数} : p \mid 2(4a^3 + 27b^2)\}$，即得快速收敛的 Tate–Silverman 局部分解级数：

$$
\widehat{h}(P) = \frac{1}{2} h_x(P) + \frac{1}{2} \sum_{v \in S} \sum_{n=0}^{\infty} \frac{\ln R_v(2^n P)}{4^{n+1}}. \tag{14.5}
$$

每步只需在 ${\mathbb{R}}$ 中做归一化浮点（高精度小数）迭代以及在 ${\mathbb{Z}}/p^K{\mathbb{Z}}$ 中做模幂整数迭代，截断到 $26$ 项时尾项为 $O_E(4^{-26})$。例如在 $E: y^2 = x^3 - 2$ 上取 $P = (3, 5)$，算得 $\widehat{h}(P) \approx 0.674788417840$，且 $\widehat{h}(5P) = 25\widehat{h}(P) \approx 16.869710446001$；而在 $E_5: y^2 = x^3 - 25x$ 上取 $P = (-4, 6)$，算得 $\widehat{h}(P) \approx 0.949741086266$。

## 14.2 Galois 上同调、Selmer 群、$\mathrm{III}$ 与下降法

设 $E$ 为数域 $K$ 上的椭圆曲线，$G_K \coloneqq \operatorname{Gal}({\overline{\mathbb{Q}}}/K)$ 为绝对 Galois 群，对正整数 $m \ge 2$，乘 $m$ 同源 $[m] : E({\overline{\mathbb{Q}}}) \twoheadrightarrow E({\overline{\mathbb{Q}}})$ 满射且核为 $E[m] \cong ({\mathbb{Z}}/m{\mathbb{Z}})^2$（第 3 章）。取连续 Galois 上同调（卷四第 6 章与第 8 章）长正合列，由 $H^0(G_K, E({\overline{\mathbb{Q}}})) = E(K)$ 提取出全局 **Kummer 短正合列**：

$$
0 \longrightarrow E(K)/mE(K) \xrightarrow{\;\delta\;} H^1(K, E[m]) \longrightarrow H^1(K, E)[m] \longrightarrow 0
$$

（其中简记 $H^i(K, M) \coloneqq H^i(G_K, M)$）。此处 $H^1(K, E[m])$ 一般仍是无限群（例如当 $E[2] \subseteq E(K)$ 时，$H^1(K, E[2]) \cong (K^\times/(K^\times)^2)^2$ 无限维），无法直接推出 $E(K)/mE(K)$ 有限。解决办法是引入对全部局部完备化 $K_v$（$v \in M_K$）的限制态射，形成如下全局–局部交换图：

![矢量示意图](./figures/tikz-bbfd2934bd.svg)

> [!NOTE] 定义 14.8（$m$-Selmer 群与 Tate–Shafarevich 群）
> 利用上述交换图，定义 $E/K$ 的**$m$-Selmer 群**（$m$-Selmer group）与 **Tate–Shafarevich 群**（Tate–Shafarevich group）分别为：
>
> $$
> \begin{aligned}
> \mathrm{Sel}^{(m)}(E/K) &\coloneqq \operatorname{ker}\Bigl(H^1(K, E[m]) \longrightarrow \prod_{v \in M_K} H^1(K_v, E)[m]\Bigr), \\
>   \mathrm{III}(E/K) &\coloneqq \operatorname{ker}\Bigl(H^1(K, E) \longrightarrow \prod_{v \in M_K} H^1(K_v, E)\Bigr).
> \end{aligned}
> $$
>
> 由蛇引理（或直接追图），立即导出基本下降短正合列：
>
> $$
> 0 \longrightarrow E(K)/mE(K) \xrightarrow{\;\delta\;} \mathrm{Sel}^{(m)}(E/K) \longrightarrow \mathrm{III}(E/K)[m] \longrightarrow 0. \tag{14.6}
> $$

从几何视角看，$H^1(K, E)$ 典范同构于 $E$ 的主齐性空间（即带 $E$-单传递作用的亏格 $1$ 光滑射影曲线 $C/K$，亦称 $E$-扭子）同构类构成的 **Weil–Châtelet 群** $\mathrm{WC}(E/K)$，其中零元对应拥有 $K$-有理点的平凡扭子。因此，$\mathrm{III}(E/K)$ 的非零元素精确参数化了所有**在每个完备化 $K_v$ 上都有有理点，但在整体数域 $K$ 上无有理点**的主齐性空间同构类——它正是亏格 $1$ 曲线偏离 Hasse 局部–整体原理的精确障碍群。

> [!IMPORTANT] 定理 14.9（Selmer 群有限性与 Mordell–Weil 定理）
> 设 $E$ 为数域 $K$ 上的椭圆曲线，$m \ge 2$ 为整数。则：
>
> 1. **（弱 Mordell–Weil 定理）** $\mathrm{Sel}^{(m)}(E/K)$ 为有限群；由 (14.6) 立得 $E(K)/mE(K)$ 有限；
> 2. **（Mordell–Weil 定理）** 有理点群 $E(K)$（更一般地，任意 Abel 簇 $A(K)$）是有限生成阿贝尔群，即 $E(K) \cong E(K)_{\mathrm{tors}} \oplus {\mathbb{Z}}^r$。

**证明.** **(1) 证明分三步。**第一步（约化至全 $m$-挠有理）：置 $L \coloneqq K(E[m])$，$G \coloneqq \operatorname{Gal}(L/K)$。限制–膨胀正合列 $0 \to H^1(G, E[m]) \to H^1(K, E[m]) \to H^1(L, E[m])$ 的核有限且限制映射保持 Selmer 条件，故不妨设 $E[m] \subseteq E(K)$。第二步（$S$-外非分歧）：取有限位集 $S \subset M_K$ 包含无穷位、整除 $m$ 的素位及 $E$ 的坏约化素位。对任意 $\xi \in \mathrm{Sel}^{(m)}(E/K)$ 与 $v \notin S$，$\xi_v$ 来自某 $P_v \in E(K_v)$ 的 $1$-上循环 $\sigma \mapsto \sigma(Q_v) - Q_v$（$mQ_v = P_v$）。因 $v \notin S$，约化映射在 $m$-挠上单射 $E[m] \hookrightarrow \widetilde{E}(\overline{{\mathbb{F}}}_v)$，而惯性群 $I_v$ 在剩留域上平凡作用，故 $\sigma(Q_v) - Q_v = O$ 对一切 $\sigma \in I_v$，即 $\xi \in H^1(K, E[m]; S)$（$S$ 外处处非分歧）。第三步（Kummer 与 Hermite–Minkowski 有限性）：因 $G_K$ 在 $E[m] \cong ({\mathbb{Z}}/m{\mathbb{Z}})^2$ 上作用平凡，$H^1(K, E[m]; S) = \operatorname{Hom}_{\mathrm{cont}}(G_K^{\mathrm{unr}, S}, E[m])$。由 Hermite–Minkowski 定理（或由 $S$-整数环类群有限性与 Dirichlet 单位定理，第 1 章），$K$ 上 $S$ 外非分歧且指数整除 $m$ 的极大阿贝尔扩张 $K_{S,m}^{\mathrm{ab}}/K$ 必有限，故 $H^1(K, E[m]; S)$ 及其子群 $\mathrm{Sel}^{(m)}(E/K)$ 均有限。

**(2) 高度下降。**取 $m = 2$，设 $P_1, \dots, P_s$ 为 $E(K)/2E(K)$ 的代表元，$C \coloneqq \max_i \widehat{h}(P_i)$。由定理 14.2 与定理 14.6(1)，集合 $S_C \coloneqq \{P \in E(K) : \widehat{h}(P) \le C\}$ 有限。反设 $S_C$ 未生成 $E(K)$，由 $\widehat{h}$ 取值离散性可选取 $Q \in E(K) \setminus \langle S_C \rangle$ 使 $\widehat{h}(Q)$ 最小（必有 $\widehat{h}(Q) > C$）。写 $Q = P_i + 2R$，则 $R \notin \langle S_C \rangle$，故 $\widehat{h}(R) \ge \widehat{h}(Q)$。由平行四边形恒等式 (14.3)：

$$
2\widehat{h}(P_i) = \widehat{h}(Q + P_i) + \widehat{h}(Q - P_i) - 2\widehat{h}(Q)
  \ge \widehat{h}(2R) - 2\widehat{h}(Q)
  = 4\widehat{h}(R) - 2\widehat{h}(Q) \ge 2\widehat{h}(Q),
$$

导出 $\widehat{h}(P_i) \ge \widehat{h}(Q) > C$，矛盾。故有限集 $S_C$ 生成整个 $E(K)$。 $\blacksquare$

在正合列 (14.6) 中，$\mathrm{Sel}^{(m)}(E/K)$ 可由有限局部检验算出，而真正阻碍直接读出秩 $r$ 的未知量是 $\mathrm{III}(E/K)[m]$。尽管 $\mathrm{III}(E/K)$ 的一般有限性仍是核心公开猜想，它却携带极强的内在反对称结构。

> [!IMPORTANT] 定理 14.10（Cassels–Tate 交错配对）
> 存在典范的双线性配对 $\langle \cdot, \cdot \rangle_{\mathrm{CT}} : \mathrm{III}(E/K) \times \mathrm{III}(E/K) \to {\mathbb{Q}}/{\mathbb{Z}}$，它是**交错的**（即 $\langle a, a \rangle_{\mathrm{CT}} = 0$ 对一切 $a \in \mathrm{III}(E/K)$），且其左、右核恰好等于最大可除子群 $\mathrm{III}(E/K)_{\mathrm{div}}$。因此，若 $\mathrm{III}(E/K)$ 有限，其阶必为**完全平方数**。同一结论也适用于模去最大可除子群后所得群的每个有限 $p$-准素分量。

**证明要点.** 用第 1 章的 Brauer–Manin 配对描述这一构造。设 $C$ 是 $a$ 对应的扭子。由 $\operatorname{Pic}^0(\overline C)\cong E({\overline{\mathbb{Q}}})$，将 $b$ 映至 $H^1(K,\operatorname{Pic}(\overline C))$，再通过 Hochschild–Serre 正合列取相应的 $\mathcal B\in\operatorname{Br}(C)$，它模常数类唯一。对各位选 $P_v\in C(K_v)$，配对（取一种符号约定）为 $\sum_v\operatorname{inv}_v\mathcal B(P_v)$。因为 $b_v=0$，局部限制是常数类，故取值与 $P_v$ 无关；更换全局代表元也由互反律不改变总和。对 $b=a$，该类在 $H^1(K,\operatorname{Pic}(\overline C))$ 中为零，因为 $a$ 是次数正合列中 $1\in{\mathbb{Z}}$ 的连接像（至多差符号）。这给出交错性，核的刻画则用 Poitou–Tate 全局对偶。最后，任何有限阿贝尔群 $A$ 若携带非退化交错配对 $A \times A \to {\mathbb{Q}}/{\mathbb{Z}}$，必可分解为 $B \oplus B$ 型直和（按最高阶元素 $x$ 取其对偶配对元素 $y$ 生成双曲平面 $\langle x, y \rangle$ 并取正交补归纳），故 $\#A = (\#B)^2$ 必为平方数。 $\blacksquare$

当椭圆曲线 $E/{\mathbb{Q}}$ 具有全部三个有理 $2$-挠点时，上述上同调下降化为完全显式的初等方程检验。

> [!IMPORTANT] 命题 14.11（全有理 $2$-挠椭圆曲线的完全 $2$-下降）
> 设 $E/{\mathbb{Q}} : y^2 = (x - e_1)(x - e_2)(x - e_3)$（$e_1, e_2, e_3 \in {\mathbb{Z}}$ 两两互异），记 $S \coloneqq \{\infty\} \cup \{p \text{ 素数} : p \mid 2\prod_{i<j}(e_i - e_j)\}$，并记 ${\mathbb{Q}}(S, 2) \coloneqq \{d \in {\mathbb{Q}}^\times/({\mathbb{Q}}^\times)^2 : \forall p \notin S,\; 2 \mid v_p(d)\}$。则 Kummer 态射 $\delta : E({\mathbb{Q}})/2E({\mathbb{Q}}) \hookrightarrow {\mathbb{Q}}(S, 2) \times {\mathbb{Q}}(S, 2)$ 由
>
> $$
> \delta(P) = \begin{cases}
>     (1, 1), & P = O, \\
>     (x - e_1,\; x - e_2), & P = (x, y),\; x \neq e_1, e_2, \\
>     \bigl((e_1 - e_2)(e_1 - e_3),\; e_1 - e_2\bigr), & P = (e_1, 0), \\
>     \bigl(e_2 - e_1,\; (e_2 - e_1)(e_2 - e_3)\bigr), & P = (e_2, 0)
>   \end{cases}
> $$
>
> 给出（均取模 $({\mathbb{Q}}^\times)^2$）。对任意 $(b_1, b_2) \in {\mathbb{Q}}(S, 2)^2$，记 $b_3 \coloneqq \mathrm{sqfree}(b_1 b_2)$ 为 $b_1 b_2$ 的无平方因子代表元，则 $(b_1, b_2) \in \mathrm{Sel}^{(2)}(E/{\mathbb{Q}})$ 当且仅当 ${\mathbb{P}}^3$ 中两个二次曲面的光滑交线
>
> $$
> C_{b_1, b_2} :
>   \begin{cases}
>     b_1 z_1^2 - b_2 z_2^2 = (e_2 - e_1) z_0^2, \\
>     b_1 z_1^2 - b_3 z_3^2 = (e_3 - e_1) z_0^2
>   \end{cases} \tag{14.7}
> $$
>
> 在 ${\mathbb{R}}$ 以及每个有限素位 $p \in S$ 的完备化 ${\mathbb{Q}}_p$ 上均有非平凡射影点。

**证明要点.** 因 $E[2] = \{O, (e_1,0), (e_2,0), (e_3,0)\} \subseteq E({\mathbb{Q}})$，由 Kummer 同构 $H^1({\mathbb{Q}}, \mu_2) \cong {\mathbb{Q}}^\times/({\mathbb{Q}}^\times)^2$ 得 $H^1({\mathbb{Q}}, E[2]) \cong ({\mathbb{Q}}^\times/({\mathbb{Q}}^\times)^2)^2$。直接验证函数 $x - e_i$ 的除子为 $2(e_i, 0) - 2O$，故 $P \mapsto (x(P)-e_1, x(P)-e_2) \bmod ({\mathbb{Q}}^\times)^2$ 在非挠点处与 Kummer 边界态射一致，且由 $y^2 = \prod_{i=1}^3 (x - e_i)$ 自动有 $x - e_3 \equiv b_1 b_2 \equiv b_3 \pmod{({\mathbb{Q}}^\times)^2}$。置 $x - e_i = b_i (z_i/z_0)^2$（$i=1,2,3$）消去 $x$ 恰得 (14.7)，它即 $\delta$ 对应主齐性空间的显式模型。对任意 $p \notin S$，系数 $b_1, b_2, b_3$ 及 $e_i - e_j$ 均为 ${\mathbb{Z}}_p$-单位且 $p \ge 3$，故 $C_{b_1, b_2}$ 模 $p$ 光滑且亏格为 $1$；由 Hasse–Weil 界 $\#C_{b_1, b_2}({\mathbb{F}}_p) \ge p + 1 - 2\sqrt{p} \ge 1$，结合 Hensel 引理自动存在 ${\mathbb{Q}}_p$-点。因此局部检验只需在 $S$ 内有限个位执行。 $\blacksquare$

#### 例 14.12（同余数曲线 $y^2 = x^3 - x$ 与 $y^2 = x^3 - 25x$ 的完全 $2$-下降）

考察同余数族 $E_n : y^2 = x^3 - n^2 x = x(x - n)(x + n)$（$e_1 = 0, e_2 = n, e_3 = -n$）。方程 (14.7) 化为 $b_1 z_1^2 - b_2 z_2^2 = n z_0^2$ 与 $b_3 z_3^2 - b_1 z_1^2 = n z_0^2$。在实位 ${\mathbb{R}}$ 上，因 $E_n({\mathbb{R}})$ 的两个连通分支分别位于 $x \in [-n, 0]$ 与 $x \in [n, +\infty)$，均有 $x + n \ge 0$，故 $C_{b_1, b_2}({\mathbb{R}}) \neq \emptyset$ 当且仅当 $b_3 > 0$（即 $b_1 b_2 > 0$）。

1. **$n = 1$（$E_1 : y^2 = x^3 - x$）**：$S = \{\infty, 2\}$，${\mathbb{Q}}(S, 2) = \{\pm 1, \pm 2\}$。$E_1({\mathbb{Q}})[2]$ 的像为 $H_0 = \{(1,1), (-1,-1), (1,2), (-1,-2)\}$。在 ${\mathbb{Q}}(S,2)^2$ 的 $16$ 对元素中，$b_1 b_2 > 0$ 仅留 $8$ 对，即 $H_0$ 与其唯一实可解非平凡陪集 $(2, 1) H_0$。对 $(b_1, b_2, b_3) = (2, 1, 2)$，方程组为 $2z_1^2 - z_2^2 = z_0^2$ 与 $2(z_3^2 - z_1^2) = z_0^2$：在 ${\mathbb{Z}}_2$ 中取本原解，由第二式 $2 \mid z_0$；若 $z_1, z_3$ 同奇则 $z_3^2 - z_1^2 \equiv 0 \pmod 8 \implies 4 \mid z_0$，代入第一式得 $z_2^2 \equiv 2z_1^2 \equiv 2 \pmod 8$ 矛盾；若 $z_1, z_3$ 同偶则第一式迫使 $2 \mid z_2$，违背本原性。故 $C_{2,1}({\mathbb{Q}}_2) = \emptyset$，从而 $\mathrm{Sel}^{(2)}(E_1/{\mathbb{Q}}) = H_0 \cong ({\mathbb{Z}}/2{\mathbb{Z}})^2$。由 (14.6) 得 $2^{r+2} \le 4$，故 $\operatorname{rank} E_1({\mathbb{Q}}) = 0$ 且 $\mathrm{III}(E_1/{\mathbb{Q}})[2] = 0$（进一步推出 $1$ 非同余数与 $x^4 - y^4 = z^2$ 无解，见习题 14.4）。
2. **$n = 5$（$E_5 : y^2 = x^3 - 25x$）**：$S = \{\infty, 2, 5\}$，${\mathbb{Q}}(S,2) = \langle -1, 2, 5 \rangle$ 有 $8$ 元。$E_5({\mathbb{Q}})[2]$ 的像为 $H_0 = \{(1,1), (-1,-5), (5,2), (-5,-10)\}$。逐对检验 ${\mathbb{R}}, {\mathbb{Q}}_2, {\mathbb{Q}}_5$ 可解性（见第 14.4 节代码验证）得 $\#\mathrm{Sel}^{(2)}(E_5/{\mathbb{Q}}) = 8$，其元素恰为 $H_0 \cup (-1, -1) H_0$，故 $2^{r+2} \le 8 \implies r \le 1$。另一方面，$P = (-4, 6) \in E_5({\mathbb{Q}})$ 满足 $\delta(P) = (-4, -9) \equiv (-1, -1) \notin H_0$，从而 $\#(E_5({\mathbb{Q}})/2E_5({\mathbb{Q}})) \ge 8$。综合立证 $\operatorname{rank} E_5({\mathbb{Q}}) = 1$、$\mathrm{III}(E_5/{\mathbb{Q}})[2] = 0$，且 $P$ 给出面积为 $5$ 的有理直角三角形 $(3/2,\ 20/3,\ 41/6)$。

#### 例 14.13（Selmer 三次曲线与非平凡 $\mathrm{III}$ 元素）

第 8 章的 Hasse–Minkowski 定理表明二次型（亏格 $0$）严格服从局部–整体原理。然而在亏格 $1$ 时，**Selmer 三次曲线** $C : 3x^3 + 4y^3 + 5z^3 = 0 \subset {\mathbb{P}}^2_{\mathbb{Q}}$ 提供了著名的反例。$C$ 是其 Jacobian 椭圆曲线 $E : u^3 + v^3 = 60 w^3$（经坐标变换 $X = \frac{720 w}{u+v},\ Y = \frac{2160(u-v)}{u+v}$ 化为短型 $Y^2 = X^3 - 1\,555\,200$）上的主齐性空间，代表 $\mathrm{WC}(E/{\mathbb{Q}})[3]$ 中的一个类。检查局部可解性：

- 在 ${\mathbb{R}}$ 上，$(1, 1, -(7/5)^{1/3}) \in C({\mathbb{R}})$；
- 在 ${\mathbb{Q}}_2$ 上，$(1, 0, 1)$ 满足 $3 + 5 = 8 \equiv 0 \pmod 8$ 且 $\partial_x F(1,0,1) = 9 \not\equiv 0 \pmod 2$，由 Hensel 引理提升至 $C({\mathbb{Q}}_2)$；
- 在 ${\mathbb{Q}}_3$ 上，$(0, 1, 4)$ 满足 $4 + 5\cdot 64 = 324 = 4\cdot 3^4$ 且 $v_3(\partial_y F(0,1,4)) = v_3(12) = 1$，因 $v_3(F) = 4 > 2\cdot 1$，由广义 Hensel 引理提升至 $C({\mathbb{Q}}_3)$；
- 在 ${\mathbb{Q}}_5$ 上，$(1, 2, 0)$ 满足 $3 + 32 = 35 \equiv 0 \pmod 5$ 且 $\partial_x F(1,2,0) = 9 \not\equiv 0 \pmod 5$，提升至 $C({\mathbb{Q}}_5)$；
- 对一切 $p \ge 7$，$C$ 模 $p$ 光滑，由 Hasse–Weil 界 $\#C({\mathbb{F}}_p) \ge p + 1 - 2\sqrt{p} > 2$，均经 Hensel 引理提升至 $C({\mathbb{Q}}_p)$。

故 $C$ 在 ${\mathbb{Q}}$ 的全部位上均有局部有理点，从而 $[C] \in \mathrm{III}(E/{\mathbb{Q}})[3]$。但通过三次域 ${\mathbb{Q}}(\sqrt[3]{6})$ 中的理想分解与 $3$-下降可证 $C({\mathbb{Q}}) = \emptyset$，因而 $[C]$ 确为 $\mathrm{III}(E/{\mathbb{Q}})[3]$ 中的非零元素。若再知其 $3$-准素部分有限，由定理 14.10 的双曲平面分解可得 $\#\mathrm{III}(E/{\mathbb{Q}})[3]\ge 9$。

## 14.3 Faltings 定理（Mordell 猜想）两条证明主干

当光滑射影曲线 $C/K$ 的亏格从 $g = 1$ 跃升至 $g \ge 2$ 时，其有理点集不再具有亏格 $1$ 时选定基点后的自然群结构，反而必然坍缩为有限集。

> [!IMPORTANT] 定理 14.14（Faltings 定理 / Mordell 猜想）
> 设 $C$ 为数域 $K$ 上亏格 $g \ge 2$ 的光滑射影几何不可约曲线，则有理点集 $C(K)$ 必为**有限集**。

历史上对该定理存在两条截然不同、各自开启深远理论分支的证明路线：Faltings（1983）借助 Arakelov 几何与 $\ell$-进 Galois 表示走通的模空间路线，以及 Vojta（1991）与 Bombieri 将第 9 章 Roth 丢番图逼近方法几何化的高度不等式路线。

### 14.3.1 路线一：Parshin 构造、Faltings 模高度与 Tate 同态猜想

**Parshin 覆叠构造与向 Shafarevich 猜想的化归。**对 $C/K$（$g \ge 2$），**Parshin 构造**将每个有理点 $P \in C(K)$ 映至一个仅在 $P$ 上方分歧的有限覆叠 $\pi_P : C_P \to C_L$，使全部 $C_P$ 定义在同一个有限扩张 $L/K$ 上、具一致有界的亏格 $g' \ge 2$，且在统一有限位集 $S' \subset M_L$ 外处处好约化（实现方式是将 $C \hookrightarrow J(C)$ 拉回乘 $2$ 覆叠后再作在 $P$ 的两个不同原像处分歧的二次覆叠，并用 Chevalley–Weil 与 Hermite–Minkowski 定理锁死公共域 $L$ 与坏位集 $S'$）。由 de Franchis 有限性定理，同一同构类 $[C_P]$ 至多来自有限个点 $P \in C(K)$。于是 Mordell 猜想化归为 **Shafarevich 猜想**（给定 $L, S', g' \ge 2$，在 $S'$ 外好约化的亏格 $g'$ 曲线仅有限个同构类），再由 Torelli 定理化归为主极化 Abel 簇同构类的有限性：

![矢量示意图](./figures/tikz-d082b033ec.svg)

> [!IMPORTANT] 定理 14.15（Faltings 同源高度比较与 Tate 同态定理）
> 设 $A, B$ 为数域 $K$ 上的 $g$ 维 Abel 簇，取使 $A_L$ 具半稳定 Néron 模型 $\mathcal{A}/{\mathcal{O}}_L$ 的有限扩张 $L/K$，定义 **Faltings 模高度** $h_F(A) \coloneqq \frac{1}{[L:{\mathbb{Q}}]}\widehat{\deg}(\omega_{\mathcal{A}/{\mathcal{O}}_L})$（其中 $\omega_{\mathcal{A}/{\mathcal{O}}_L} = e^* \Omega^g_{\mathcal{A}/{\mathcal{O}}_L}$ 配以自然 $L^2$ Hermite 度量）。则：
>
> 1. **（高度有限性）** 对任意 $B_0 > 0$，满足 $h_F(A) \le B_0$ 的 $g$ 维主极化 Abel 簇 $A/K$ 的 ${\overline{\mathbb{Q}}}$-同构类仅有限个。限制为在 $K$ 上半稳定的簇时，$K$-同构类亦仅有限个；
> 2. **（同源高度比较）** 对任意同源 $\phi : A \to A'$，存在显式 Arakelov 比较公式
>
> $$
> h_F(A') - h_F(A) = \frac{1}{2}\ln\deg\phi - \frac{1}{[L:{\mathbb{Q}}]}\ln\#\operatorname{coker}\bigl(\phi^* \omega_{\mathcal{A}'} \to \omega_{\mathcal{A}}\bigr),
> $$
>
>   结合 Raynaud 有限平坦群概形分类可证：同一 $K$-同源类内所有 Abel 簇的 Faltings 高度仅取**有限个值**，进而同源类内仅含有限个 $K$-同构类；
> 3. **（半单性与 Tate 同态定理）** 对任意素数 $\ell$，有理 $\ell$-进 Tate 模 $V_\ell(A) \coloneqq T_\ell(A) \otimes_{{\mathbb{Z}}_\ell} {\mathbb{Q}}_\ell$ 作为 $G_K$-表示半单，且自然映射 $\operatorname{Hom}_K(A, B) \otimes_{\mathbb{Z}} {\mathbb{Z}}_\ell \xrightarrow{\sim} \operatorname{Hom}_{G_K}(T_\ell(A), T_\ell(B))$ 为同构；特别地，$A$ 与 $B$ 在 $K$ 上同源当且仅当 $V_\ell(A) \cong V_\ell(B)$；
> 4. **（同源类有限性）** 给定 $K, S, g$，在 $S$ 外好约化的 $g$ 维 Abel 簇的 $K$-同源类仅有限个。

**证明要点.** (1) 将 Hodge 线丛延拓到模空间的紧化，比较稳定 Faltings 高度与模点的射影高度，再用 Northcott 定理。这里先得到几何同构类有限性；同一几何类的扭曲具有相同的稳定高度。若在 $K$ 上半稳定，则在几何上具有潜在好约化的位必有好约化。于是坏位落在固定有限集内，再由极化自同构群有限和 Hermite–Minkowski 定理控制扭曲。

(2) 比较复周期体积与整数微分格的指数得到同源高度差公式。统一控制同源类内的高度是 Faltings 证明中的深层步骤。可先作固定有限扩张使全类半稳定，再利用高度有限性（一般情形借助 Zarhin 技巧给 $(A\times A^\vee)^4$ 配主极化）、固定 Abel 簇的直因子有限性和下降，得到 $K$-同构类有限性。

(3) 给定 $G_K$-稳定子空间 $W\subset V_\ell(A)$，置 $T=T_\ell(A)$、$U=W\cap T$，取 $A_n=A/(U\bmod\ell^n T)$，其中 $T/\ell^n T=A[\ell^n]$。由 (2) 可让无穷多个 $A_n$ 同构于同一个 $B$。商同源 $f_n:A\to A_n$ 的反向同源 $\ell^n f_n^{-1}$ 把 $T_\ell(A_n)$ 映到 $U+\ell^n T$。与固定同源 $A\to B$ 复合，就得到自同态 $u_n$，对某个固定 $c$ 满足

$$
\ell^c U\subseteq u_n T\subseteq U+\ell^nT.
$$

在紧集 $\operatorname{End}_K(A)\otimes{\mathbb{Z}}_\ell$ 中取收敛子列，极限的有理像恰为 $W$。由 Poincaré 完全可约性，$\operatorname{End}_K(A)\otimes{\mathbb{Q}}_\ell$ 为半单代数，故存在同像的幂等元，给出 $G_K$-稳定补空间。对 $A\times B$ 上任意 $G_K$-同态的图像作同一构造，并将到图像的投影与第一坐标投影比较，即得有理 Tate 同态定理。整系数形式由饱和性得到：若一个同态在 $A[\ell]$ 上为零，它即经 $[\ell]$ 分解。

(4) 将 $\ell$ 上方的素位加入 $S$。由 (3)，同源类由好位特征多项式 $P_v(T)=\det(1-T\operatorname{Frob}_v\mid V_\ell(A))$ 决定。Faltings 有限素位集引理（基于 Hermite–Minkowski 与 Chebotarev 定理）表明，对固定维数 $2g$、在 $S$ 外非分歧的半单 ${\mathbb{Q}}_\ell$-表示只需比较有限多个 $v\notin S$。每个 $P_v$ 的系数为整数，根的倒数绝对值为 $q_v^{1/2}$，故可能性有限。结合 (2) 以及固定 Abel 簇上主极化在自同构下的有限性，即得 Shafarevich 猜想。 $\blacksquare$

### 14.3.2 路线二：Mumford 间隙原理与 Vojta 丢番图逼近路线

第二条路线完全绕开了模空间与 $\ell$-进 Galois 表示，直接将第 9 章 Roth 定理的辅助多项式与指标引理搬运至曲面 $C \times C$ 上。取基点 $P_0 \in C(K)$ 并将曲线通过 Abel–Jacobi 映射 $j : C \hookrightarrow J(C)$（$P \mapsto [P - P_0]$）嵌入其 Jacobian 簇。在 $J(C)$ 上固定对称丰富 Theta 除子 $\Theta$（使 $\deg(j^*\Theta) = g$），记 $\widehat{h}_\Theta$ 为相应的 Néron–Tate 典范高度，$\langle P, Q \rangle_\Theta$ 为双线性配对，$\|P\| \coloneqq \sqrt{\widehat{h}_\Theta(P)}$ 为有限维欧氏空间 $J(K) \otimes_{\mathbb{Z}} {\mathbb{R}}$ 中的欧氏范数（其维数 $r = \operatorname{rank} J(K) < \infty$ 由定理 14.9(2) 保证）。

> [!IMPORTANT] 引理 14.16（Mumford 间隙原理）
> 在曲面 $C \times C$ 上，对任意两个相异点 $P \neq Q \in C({\overline{\mathbb{Q}}})$，均有
>
> $$
> \langle P, Q \rangle_\Theta \;\le\; \frac{1}{2g}\bigl(\|P\|^2 + \|Q\|^2\bigr) + O\bigl(\|P\| + \|Q\| + 1\bigr). \tag{14.8}
> $$
>
> 特别地，当 $g \ge 2$ 时，在 $J(K) \otimes_{\mathbb{Z}} {\mathbb{R}}$ 中夹角充分小（$\cos\theta > \frac{1}{g} + \delta$）的锥内，高度充分大的按范数递增排列的相异有理点序列 $P_1, P_2, \dots \in C(K)$ 满足几何增长间隙：$\|P_{k+1}\| \ge (2g\cos\theta - 1 - \varepsilon)\|P_k\|$（例如当 $\cos\theta \approx 1$ 时 $\|P_{k+1}\| \gtrsim (2g-1)\|P_k\| \ge 3\|P_k\|$），即点高度呈指数递增。

**证明.** 在 $C \times C$ 上记纤维 $F_1 \coloneqq \{P_0\} \times C$、$F_2 \coloneqq C \times \{P_0\}$ 及对角线 $\Delta \subset C \times C$。由 Poincaré 线丛 $\mathcal{P} = \sigma^*\Theta - p_1^*\Theta - p_2^*\Theta$ 的几何拉回公式（核验其与对角线交数：因 $(\Delta \cdot \Delta) = 2 - 2g$，有 $((F_1 + F_2 - \Delta) \cdot \Delta) = 2g = \deg(j^*(2\Theta))$），$(j \times j)^* \mathcal{P}$ 与 $F_1 + F_2 - \Delta$ 仅差由 $C$ 上零度除子拉回的项，从而由定理 14.4 有 $2\langle P, Q \rangle_\Theta = h_{F_1 + F_2 - \Delta}(P, Q) + O(\|P\| + \|Q\| + 1)$。当 $P \neq Q$ 时 $(P, Q) \notin \Delta$，而 $\Delta$ 为有效除子，由基点外正性（定理 14.4(4)）有 $h_\Delta(P, Q) \ge -O(1)$。另一方面，$j^*\Theta - g(P_0)$ 在 $C$ 上度数为 $0$，故 $h_{P_0}(P) = \frac{1}{g}\|P\|^2 + O(\|P\| + 1)$。合并得

$$
2\langle P, Q \rangle_\Theta \le h_{P_0}(P) + h_{P_0}(Q) + O(\|P\| + \|Q\| + 1) = \frac{1}{g}\bigl(\|P\|^2 + \|Q\|^2\bigr) + O(\|P\| + \|Q\| + 1),
$$

同除以 $2$ 即证 (14.8)。设 $\|Q\| = \lambda \|P\|$（$\lambda \ge 1$）且 $\langle P, Q \rangle_\Theta = \|P\|\|Q\|\cos\theta$，则 (14.8) 化为 $2g\cos\theta\le \lambda+\lambda^{-1}+O(1/\|P\|)$。因 $\lambda^{-1}\le1$，若 $\cos\theta>1/g+\delta$，则对充分大的 $\|P\|$ 和充分小的 $\varepsilon>0$ 有 $\lambda\ge2g\cos\theta-1-\varepsilon>1$。 $\blacksquare$

Mumford 间隙原理仅给出下界间隙（高度至少指数增长，尚不能直接排除无穷多点）。要锁死有限性，必须引入与间隙方向相反的夹角上界——这正是 **Vojta 不等式**。

> [!IMPORTANT] 定理 14.17（Vojta 不等式与 Mordell 猜想的逼近证法）
> 设 $C/K$ 为亏格 $g \ge 2$ 的光滑射影曲线。对任意 $\varepsilon > 0$，存在仅依赖 $(C, K, \varepsilon)$ 的正常数 $c_1, c_2 > 0$，使得对一切满足 $\|P\| \ge c_1$ 且 $\|Q\| / \|P\| \ge c_2$ 的有理点 $P, Q \in C(K)$，均有
>
> $$
> \langle P, Q \rangle_\Theta \;\le\; \left(\frac{3}{4} + \varepsilon\right) \|P\|\,\|Q\|. \tag{14.9}
> $$

**由 Vojta 不等式与 Mumford 间隙原理推出 Faltings 定理.** 固定 $\varepsilon = \frac{1}{16}$ 使 (14.9) 右侧系数为 $\frac{13}{16} < 1$。在有限维欧氏空间 $J(K) \otimes_{\mathbb{Z}} {\mathbb{R}}$（定理 14.9(2)）中，单位球面紧致，故可用有限个小张角锥覆盖，使得同一锥内任意两点夹角均满足 $\cos\theta > \frac{7}{8} > \max(\frac{1}{g}, \frac{13}{16})$。若 $C(K)$ 无限，由鸽巢原理至少有一个锥含无穷多点；由 Northcott 定理（定理 14.2），这些点的范数必无界，故可按递增顺序排列为 $P_1, P_2, \dots$ 使 $\|P_1\| \ge c_1$。反复调用引理 14.16，点列范数以不低于固定公比 $\rho > 1$ 几何递增，故存在下标 $m$ 使 $\|P_m\| / \|P_1\| \ge c_2$。此时对 $(P_1, P_m)$ 应用 (14.9) 得 $\langle P_1, P_m \rangle_\Theta \le \frac{13}{16}\|P_1\|\|P_m\|$，与同锥夹角条件 $\langle P_1, P_m \rangle_\Theta > \frac{7}{8}\|P_1\|\|P_m\|$ 矛盾。故 $C(K)$ 必有限。 $\blacksquare$

> **注 14.18（Vojta 不等式的三步机制与前沿联系）**：(14.9) 的证明与第 9 章 Roth 定理高度平行：在 $C \times C$ 上选取权比 $d_1 / d_2 \approx \|Q\|^2 / \|P\|^2$ 及除子 $L = d_1 F_1+d_2 F_2+d(\Delta-F_1-F_2)$（取 $d>0$ 略小于 $\sqrt{d_1d_2/g}$，使 $L^2=2d_1d_2-2gd^2>0$），依次完成：(1) 用算术 Riemann–Roch 与 Siegel 引理（第 7 章）构造小高度非零整体截面 $s \in H^0(C \times C, L)$；(2) 用 Roth–Dyson 指标引理在 $(P, Q)$ 处给出截面加权消失阶的上界；(3) 在 Arakelov 度量下比较 $s$ 在 $(P,Q)$ 的首个非零局部展开系数的乘积公式下界与 $p$-进/阿基米德局部衰减上界，当 $\langle P, Q \rangle_\Theta > (\frac{3}{4}+\varepsilon)\|P\|\|Q\|$ 时导出指数冲突。该框架在高维簇上推广为 Vojta 猜想与 Bombieri–Lang 猜想，详见第 19–20 章。

### 14.3.3 有效求点：Chabauty–Coleman $p$-进积分方法

Faltings 路线与 Vojta 路线皆具**无效性**（与第 9 章 Roth 定理同理：Vojta 证法对“首个异常大点 $P_1$”的高度不给出显式上界）。当 Jacobian 秩严格小于曲线亏格时，可改用 $p$-进解析几何给出有理点数的显式上界，并在许多实例中确定全部有理点。

> [!IMPORTANT] 定理 14.19（Chabauty–Coleman 有效界）
> 设 $C/{\mathbb{Q}}$ 为亏格 $g \ge 2$ 的光滑射影曲线，其 Jacobian $J = J(C)$ 满足 $\operatorname{rank} J({\mathbb{Q}}) < g$。设素数 $p > 2g$ 为 $C$ 的好约化素数（记模 $p$ 约化曲线为 $\widetilde{C}/{\mathbb{F}}_p$）。若 $C({\mathbb{Q}})\ne\emptyset$，固定 $P_0\in C({\mathbb{Q}})$，则存在非零正则微分形式 $\omega \in H^0(C_{{\mathbb{Q}}_p}, \Omega^1)$ 使 Coleman $p$-进积分 $P \mapsto \int_{P_0}^P \omega$ 在所有 $P \in C({\mathbb{Q}})$ 处恒为零，且由此导出显式上界：
>
> $$
> \#C({\mathbb{Q}}) \;\le\; \#\widetilde{C}({\mathbb{F}}_p) + 2g - 2. \tag{14.10}
> $$

**证明要点.** 考虑 $p$-进 Lie 群 $J({\mathbb{Q}}_p)$（$p$-进维数为 $g$）及其闭子群 $\overline{J({\mathbb{Q}})}$。因 $\operatorname{rank} J({\mathbb{Q}}) = r < g$，$\overline{J({\mathbb{Q}})}$ 的 $p$-进 Lie 维数至多为 $r \le g - 1$。通过 $p$-进对数映射 $\log : J({\mathbb{Q}}_p) \to \mathrm{Lie}(J_{{\mathbb{Q}}_p}) \cong H^0(C_{{\mathbb{Q}}_p}, \Omega^1)^\vee$，必存在非零正则 $1$-形式 $\omega \in H^0(C_{{\mathbb{Q}}_p}, \Omega^1)$（可规范化使其约化 $\widetilde{\omega} \in H^0(\widetilde{C}, \Omega^1)$ 非零）在 $\log(\overline{J({\mathbb{Q}})})$ 上恒为零。于是对一切 $P \in C({\mathbb{Q}}) \subseteq C({\mathbb{Q}}_p) \cap \overline{J({\mathbb{Q}})}$，其 $p$-进 Abel 积分 $\int_{P_0}^P \omega = 0$。在每个剩留圆盘 $U_{\widetilde{Q}} = \{P \in C({\mathbb{Q}}_p) : \widetilde{P} = \widetilde{Q}\}$ 内，取局部参数 $t \in p{\mathbb{Z}}_p$，将 $\omega = f(t)\,\mathrm{d} t$ 逐项积分得幂级数 $F(t) = F(0)+\int_0^t f(u)\,\mathrm{d} u$。设 $\widetilde{\omega}$ 在 $\widetilde{Q}$ 处的零点阶为 $m_{\widetilde{Q}}$；因 $p > 2g \ge m_{\widetilde{Q}} + 2$，由 Strassmann 零点定理（卷六第 1 章非阿基米德分析）知 $F(t)$ 在 $p{\mathbb{Z}}_p$ 中至多有 $1 + m_{\widetilde{Q}}$ 个零点。对全部 $\widetilde{Q} \in \widetilde{C}({\mathbb{F}}_p)$ 求和，结合典范除子度数 $\sum_{\widetilde{Q}} m_{\widetilde{Q}} \le \deg(\operatorname{div}(\widetilde{\omega})) = 2g - 2$，立得 (14.10)。 $\blacksquare$

#### 例 14.20（亏格 $2$ 曲线上的 Chabauty–Coleman 界）

考虑亏格 $g = 2$ 的超椭圆曲线 $C : y^2 = x^6 + 1$。两个度数为 $2$ 的态射 $(x, y) \mapsto (x^2, y)$ 与 $(x, y) \mapsto (x^{-2}, y x^{-3})$ 将 $C$ 映至椭圆曲线 $E : v^2 = u^3 + 1$，诱导出 ${\mathbb{Q}}$-同源 $J(C) \sim E \times E$。由 $2$-下降知 $\operatorname{rank} E({\mathbb{Q}}) = 0$（第 3 章已算出 $\#E({\mathbb{Q}})_{\mathrm{tors}} = 6$），故 $\operatorname{rank} J(C)({\mathbb{Q}}) = 0 < g = 2$。取好约化素数 $p = 5 > 2g = 4$，统计 $\widetilde{C}({\mathbb{F}}_5)$：当 $x = 0$ 时 $y = \pm 1$（$2$ 点）；$x = \pm 1$ 时 $x^6+1 = 2$ 非平方（$0$ 点）；$x = \pm 2$ 时 $x^6 + 1 \equiv 5 \equiv 0$（$2$ 点）；加无穷远两点 $\infty^\pm$，共 $\#\widetilde{C}({\mathbb{F}}_5) = 6$。由 (14.10) 立得 $\#C({\mathbb{Q}}) \le 6 + 2 = 8$（进一步由 $E({\mathbb{Q}})$ 的 $u \in \{-1, 0, 2\}$ 仅 $u = 0$ 为有理平方，直接确定 $C({\mathbb{Q}}) = \{\infty^+, \infty^-, (0, 1), (0, -1)\}$）。当 $\operatorname{rank} J({\mathbb{Q}}) = 1 < g = 2$ 时，唯一（差常数倍）零化微分 $\omega = (c_0 + c_1 x)\,\mathrm{d} x/y$ 的 $p$-进积分同样能用 (14.10) 给出有理点数的上界。

> [!WARNING] 高度机器、下降法与 Faltings 证明中的四类常见误区
> 1. **混淆典范高度的 $(O)$ 与 $2(O)$ 两种规范化**：本章取 $\widehat{h}(P) = \widehat{h}_{(O)}(P) = \frac{1}{2}\lim_{n\to\infty} 4^{-n} h_x(2^n P)$，其对应的 BSD 高度配对不带因子 $\frac{1}{2}$，即 $\langle P, Q \rangle = \widehat{h}(P+Q) - \widehat{h}(P) - \widehat{h}(Q)$；而第 3、15 章及部分文献直接取二倍规范化 $\widehat{h}_{2(O)}(P) = \lim_{n\to\infty} 4^{-n} h_x(2^n P)$ 并配以 $\frac{1}{2}\bigl(\widehat{h}_{2(O)}(P+Q)-\widehat{h}_{2(O)}(P)-\widehat{h}_{2(O)}(Q)\bigr)$，两者给出完全相同的高度配对与椭圆调节子 $R(E/{\mathbb{Q}})$，切忌同时乘以两个 $\frac{1}{2}$ 导致调节子偏差 $2^r$ 倍。
> 2. **误以为 $\#\mathrm{Sel}^{(2)}(E/{\mathbb{Q}})$ 直接给出精确秩**：$\#\mathrm{Sel}^{(2)}(E/{\mathbb{Q}}) = 2^{r + \dim_{{\mathbb{F}}_2} E({\mathbb{Q}})[2] + \dim_{{\mathbb{F}}_2}\mathrm{III}(E/{\mathbb{Q}})[2]}$ 仅给出秩的**上界**；只有当构造出足够多线性无关有理点填满商群、或排除非平凡 $\mathrm{III}[2]$（如借助 $4$-下降或 有限性假设下的 Cassels–Tate 偶数维约束）后，才能锁定精确秩。
> 3. **将 Faltings/Vojta 定理当作可计算高度上界**：与第 9 章 Roth 定理一样，Mordell 猜想的两条经典证明均无法输出 $h(P) \le C_{\mathrm{eff}}(C)$ 的显式高度界；实际穷举认证高亏格曲线全部有理点须求助于 Chabauty–Coleman（$\operatorname{rank} < g$）或二次 Chabauty 等有效 $p$-进方法。
> 4. **在 Nagell–Lutz 判别式中漏检整点是否为无限阶**：$x, y \in {\mathbb{Z}}$ 且 $y^2 \mid D$ 仅为挠点的**必要条件**，例如 $y^2 = x^3 - 2$ 上的 $(3, 5)$ 满足 $5^2 \nmid 108$ 虽被排除，但 $y^2 = x^3 + 17$ 上整点 $(-2, 3)$ 满足 $3^2 \mid 27\cdot 17^2$ 却是无限阶点（须验算至 $12$ 倍点或计算 $\widehat{h}(P) > 0$）。

## 14.4 算法实现：典范高度、挠点搜索与完全 2-下降

### Python (`fractions`/`decimal`)：Lutz–Nagell 挠点、Tate–Silverman 典范高度与完全 2-下降

```python
import math
from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import product

getcontext().prec = 60

# (1) Group law, scalar multiplication and prime factorization
def ec_add(P, Q, a, b):
    if P is None or Q is None: return Q if P is None else P
    x1, y1, x2, y2 = P[0], P[1], Q[0], Q[1]
    if x1 == x2:
        if y1 + y2 == 0: return None
        lam = (3 * x1 * x1 + a) / (2 * y1)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = lam * lam - x1 - x2
    return (x3, lam * (x1 - x3) - y1)

def ec_mul(n, P, a, b):
    if n < 0: P, n = ((P[0], -P[1]) if P else None), -n
    R, Q = None, P
    while n > 0:
        if n & 1: R = ec_add(R, Q, a, b)
        Q, n = ec_add(Q, Q, a, b), n >> 1
    return R

def pfactors(n):
    n, res, d = abs(n), set(), 2
    while d * d <= n:
        while n % d == 0: res.add(d); n //= d
        d += 1
    return sorted(res | ({n} if n > 1 else set()))

# (2) Complete Nagell-Lutz torsion search (order bounded by 12 via Mazur)
def lutz_nagell(a, b):
    D = abs(4 * a ** 3 + 27 * b ** 2)
    ys = [0] + [y for y in range(1, math.isqrt(D) + 1) if D % (y * y) == 0]
    tors = [None]
    for y in ys:
        c = b - y * y
        xs = ({0} | ({math.isqrt(-a), -math.isqrt(-a)} if a < 0 and math.isqrt(-a) ** 2 == -a else set())) if c == 0 else {
            u for d in range(1, math.isqrt(abs(c)) + 1) if abs(c) % d == 0
            for u in (d, -d, abs(c) // d, -(abs(c) // d)) if u ** 3 + a * u + c == 0
        }
        for x in sorted(xs):
            for sy in ([0] if y == 0 else [y, -y]):
                P = (Fraction(x), Fraction(sy)); Q = P
                for k in range(1, 13):
                    if Q is None: tors.append((P, k)); break
                    Q = ec_add(Q, P, a, b)
    return tors

# (3) Truncated Tate-Silverman local series for canonical height
def canon_height(P, a, b, steps=26):
    Q = P
    for _ in range(5):
        if Q is None: return 0.0
        Q = ec_add(Q, Q, a, b)
    x = P[0]
    h0 = 0.5 * math.log(max(abs(x.numerator), x.denominator))
    X, Z = Decimal(x.numerator), Decimal(x.denominator)
    m = max(abs(X), abs(Z)); X, Z, aD, bD = X / m, Z / m, Decimal(a), Decimal(b)
    arch, w = Decimal(0), Decimal(1) / Decimal(4)
    for _ in range(steps):
        X2, Z2 = X * X, Z * Z
        U = X2 * X2 - 2 * aD * X2 * Z2 - 8 * bD * X * Z2 * Z + aD * aD * Z2 * Z2
        V = 4 * Z * (X2 * X + aD * X * Z2 + bD * Z2 * Z)
        R = max(abs(U), abs(V)); arch += w * R.ln(); X, Z, w = U / R, V / R, w / 4
    D, nonarch = abs(4 * a ** 3 + 27 * b ** 2), 0.0
    for p in pfactors(2 * D):
        vpD, tmp = 0, 16 * D
        while tmp % p == 0: vpD, tmp = vpD + 1, tmp // p
        mod = p ** ((steps + 5) * (2 * vpD + 6) + 20)
        Xn, Zn, sp, wp = x.numerator % mod, x.denominator % mod, 0.0, 0.25
        for _ in range(steps):
            X2, Z2 = (Xn * Xn) % mod, (Zn * Zn) % mod
            U = (X2 * X2 - 2 * a * X2 * Z2 - 8 * b * Xn * Z2 * Zn + a * a * Z2 * Z2) % mod
            V = (4 * Zn * (X2 * Xn + a * Xn * Z2 + b * Z2 * Zn)) % mod
            k, ut, vt = 0, U, V
            while ut % p == 0 and vt % p == 0: ut, vt, k = ut // p, vt // p, k + 1
            if k: sp -= wp * k; pk = p ** k; Xn, Zn = (U // pk) % mod, (V // pk) % mod
            else: Xn, Zn = U, V
            wp *= 0.25
        nonarch += sp * math.log(p)
    return h0 + 0.5 * (float(arch) + nonarch)

# (4) Complete 2-descent for congruent curves via multivariate Hensel lift
def sqfree(v):
    sgn, v, res, d = (-1 if v < 0 else 1), abs(v), 1, 2
    while d * d <= v:
        c = 0
        while v % d == 0: v, c = v // d, c ^ 1
        res *= d if c else 1; d += 1
    return sgn * res * v

def pval(a, p):
    if a == 0: return math.inf
    v = 0
    while a % p == 0: a, v = a // p, v + 1
    return v

def solvable_Qp(b1, b2, b3, n, p):
    def jmin(z):
        r0 = (-2 * n * z[0], 2 * b1 * z[1], -2 * b2 * z[2], 0)
        r1 = (-2 * n * z[0], -2 * b1 * z[1], 0, 2 * b3 * z[3])
        return min(pval(r0[i] * r1[j] - r0[j] * r1[i], p) for i in range(4) for j in range(i + 1, 4))
    eq = lambda z, m: (b1 * z[1] ** 2 - b2 * z[2] ** 2 - n * z[0] ** 2) % m == 0 and (b3 * z[3] ** 2 - b1 * z[1] ** 2 - n * z[0] ** 2) % m == 0
    stack = [(1, ld, z) for ld in range(4) for z in product(*([[0] if i < ld else ([1] if i == ld else range(p)) for i in range(4)])) if eq(z, p)]
    while stack:
        k, ld, z = stack.pop()
        if k > 2 * jmin(z): return True
        pk, pk1, free = p ** k, p ** (k + 1), [i for i in range(4) if i != ld]
        for ds in product(range(p), repeat=3):
            zn = list(z)
            for idx, d in zip(free, ds): zn[idx] += d * pk
            if eq(zn, pk1): stack.append((k + 1, ld, tuple(zn)))
    return False

def two_descent(n):
    ps = pfactors(2 * n); gens = [-1] + ps
    qs2 = [math.prod(g for g, b in zip(gens, bits) if b) for bits in product((0, 1), repeat=len(gens))]
    return [(b1, b2) for b1 in qs2 for b2 in qs2 if sqfree(b1 * b2) > 0 and all(solvable_Qp(b1, b2, sqfree(b1 * b2), n, p) for p in ps)]

# Verification suite
assert len(lutz_nagell(-43, 166)) == 7 and abs(canon_height((Fraction(3), Fraction(8)), -43, 166)) < 1e-12
P2 = (Fraction(3), Fraction(5)); hP2 = canon_height(P2, 0, -2)
for m in (2, 3, 5): assert abs(canon_height(ec_mul(m, P2, 0, -2), 0, -2) - m * m * hP2) < 1e-10
sel1, sel5 = two_descent(1), two_descent(5)
assert len(sel1) == 4 and len(sel5) == 8
P5 = (Fraction(-4), Fraction(6)); hP5 = canon_height(P5, -25, 0)
assert abs(canon_height(ec_mul(3, P5, -25, 0), -25, 0) - 9 * hP5) < 1e-10
print(f"Torsion(x3-43x+166)=7; h((3,5))={hP2:.12f}; Sel2(n=1)={len(sel1)}, Sel2(n=5)={len(sel5)}, h(-4,6)={hP5:.9f}")
```

> [!NOTE] 多维视角与跨卷贯通：从丢番图高度到算术张量几何
> 1. **与卷四及卷六前序章节的闭环**：卷四第 6 章与第 8 章的群上同调与 Kummer 理论、第 12 章的线丛与 Riemann–Roch 为本章高度机器与 Selmer 群提供代数基础；本章完整补足第 3 章椭圆曲线的定量理论框架，以 Selmer 三次曲线对照第 8 章二次型 Hasse–Minkowski 定理，并将第 7 章 Siegel 引理与第 9 章 Roth 辅助多项式推演至 Vojta 曲线定理。
> 2. **直通第 15 与第 19–20 章前沿**：本章的椭圆调节子 $R(E/K)$ 与 Tate–Shafarevich 群阶 $\#\mathrm{III}(E/K)$ 将在第 15 章精确进入 BSD 猜想首项公式与 Arakelov/Iwasawa 理论；而 Arakelov 无误差高度、Faltings 模高度与 Vojta 丢番图不等式将在第 19–20 章升格为算术张量几何与高维 Bombieri–Lang/Vojta 纲领的核心工具。

## 本章习题

1. **14.1** **[基础]**  设 $P = [x_0 : \cdots : x_n] \in {\mathbb{P}}^n(K)$。直接利用数域乘积公式 (14.1) 证明对任意 $\lambda \in K^\times$ 均有 $h(\lambda P) = h(P)$，并完整证明在 $K = {\mathbb{Q}}$ 上任意给定界 $B \ge 0$ 时集合 $\{P \in {\mathbb{P}}^n({\mathbb{Q}}) : h(P) \le B\}$ 有限（以及简要说明如何通过极小多项式推广至 $[{\mathbb{Q}}(P):{\mathbb{Q}}] \le D$ 的 Northcott 定理）。
2. **14.2** **[基础]**  利用 Nagell–Lutz 定理求出椭圆曲线 $E : y^2 = x^3 - 43x + 166$ 在 ${\mathbb{Q}}$ 上的全部挠点，验证 $E({\mathbb{Q}})_{\mathrm{tors}} \cong {\mathbb{Z}}/7{\mathbb{Z}}$ 并明确列出生成元 $(3, 8)$ 的全部倍数。
3. **14.3** **[进阶]**  考察椭圆曲线 $E : y^2 = x^3 + x$ 上的朴素高度 $h_x(P) \coloneqq h([x(P):1])$。直接利用倍乘公式 $x(2P) = \frac{(X^2 - Z^2)^2}{4XZ(X^2 + Z^2)}$ 导出显式双向常数界：对一切满足 $2P \neq O$ 的 $P \in E({\mathbb{Q}})$，证明

$$
-\ln\!\left(\frac{2048}{225}\right) \;\le\; h_x(2P) - 4h_x(P) \;\le\; \ln 8,
$$

  并由此给出 $\bigl|\widehat{h}(P) - \frac{1}{2} h_x(P)\bigr|$ 的显式一致上界。
4. **14.4** **[进阶]**  结合命题 14.11 的完全 $2$-下降法与 Nagell–Lutz 定理，完整证明 $E_1 : y^2 = x^3 - x$ 满足 $E_1({\mathbb{Q}}) = \{O, (0, 0), (1, 0), (-1, 0)\}$；进而构造到 $E_1$ 的非常值有理映射，证明 Fermat 方程 $x^4 - y^4 = z^2$ 没有满足 $xyz \neq 0$ 的整数解（从而特别推出 $x^4 + y^4 = z^4$ 无非平凡整数解）。
5. **14.5** **[挑战]**  证明 Weil 高度机器（定理 14.4）的函子性：设 $f : X \to Y$ 为 ${\overline{\mathbb{Q}}}$ 上光滑射影簇之间的态射，$L \in \operatorname{Pic}(Y)$ 且 $M \cong f^* L$，证明在 $X({\overline{\mathbb{Q}}})$ 上成立 $h_L(f(P)) = h_M(P) + O(1)$。（提示：先对极丰富线丛处理，利用基点自由截面张成射影态射与命题 14.3，证明两个给出同构线丛的嵌入高度差有界，再推广至任意线丛分解 $L \cong L_1 \otimes L_2^{-1}$。）
6. **14.6** **[编程]**  编写自包含 Python（`fractions`/`decimal`/`numpy`）程序，对 Mordell 曲线族 $E_k : y^2 = x^3 + k$（$|k| \le 20,\ k \neq 0$）搜索小高度有理点并剔除挠点，调用 Tate–Silverman 局部级数计算 Néron–Tate 高度配对矩阵（Gram 矩阵），自动判定候选点组的线性无关性并输出秩下界与候选点组的 Gram 行列式（特别核验 $k = -11, 15, 17$ 的秩 $\ge 2$ 与正的 Gram 行列式，以及 $k = 17$ 上三点 $(-2,3), (-1,4), (2,5)$ 的线性相关性）。
