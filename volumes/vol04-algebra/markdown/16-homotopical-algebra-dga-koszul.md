# 第 16 章 同伦代数：DGA、Koszul 对偶与 André–Quillen 同调

> [!TIP] 把分解本身当作代数对象
> 第 5 章用投射分解计算 $\operatorname{Tor}$ 与 $\operatorname{Ext}$，第 10.1 节用 Koszul 复形分解 $k = k[x_1, \dots, x_n]/(x_1, \dots, x_n)$。这些分解本身带有乘法：Koszul 复形 $S \otimes \bigwedge(e_1, \dots, e_n)$ 是一个微分分次交换代数，它与 $k$ 拟同构，却记录了“各个 $x_i$ 以何种方式变为零”。本章把这一观察系统化：以微分分次代数（DGA）及其拟同构为基本对象，使导出张量积、$\operatorname{Tor}$ 代数、Koszul 对偶与余切复形都成为在拟同构意义下定义良好的构造（模型范畴与导出范畴的一般框架见卷一第 17 章）。全章回答三个问题：DGA 上的模应当用什么分解（第 16.1 节）；二次代数 $A$ 的 $\operatorname{Ext}_A(k,k)$ 何时恰好是另一个二次代数 $A^!$（第 16.2 节）；Kähler 微分 $\Omega_{B/A}$ 的左导出对象 ${\mathbb{L}}_{B/A}$ 怎样度量光滑性并控制形变（第 16.3 节）。
>
>   在算术宇宙中，${\mathbb{F}}_p$ 由 CDGA ${\mathbb{Z}}[e]/(e^2)$（$|e| = 1$，$de = p$）分解，于是 ${\mathbb{F}}_p \otimes^{\mathbf L}_{\mathbb{Z}} {\mathbb{F}}_p$ 是 ${\mathbb{F}}_p$ 上以一个一次元 $e$ 生成的外代数，$\operatorname{Tor}_1^{\mathbb{Z}}({\mathbb{F}}_p, {\mathbb{F}}_p) = {\mathbb{F}}_p$ 正是 $e$ 的类；余切复形 ${\mathbb{L}}_{{\mathbb{F}}_p/{\mathbb{Z}}} \simeq {\mathbb{F}}_p[1]$ 非零，尽管 $\Omega_{{\mathbb{F}}_p/{\mathbb{Z}}} = 0$；而 ${\mathbb{Q}}(\sqrt d)/{\mathbb{Q}}$ 平展，${\mathbb{L}} = 0$。在几何宇宙中，$S = k[x_1, \dots, x_n] = \operatorname{Sym}(V)$ 是 Koszul 代数，$\operatorname{Ext}_S(k,k) \cong \bigwedge(V^*) = \operatorname{Sym}(V)^!$，Hilbert 级数满足 $(1-t)^{-n}(1-t)^{n} = 1$；光滑代数的余切复形就是 $\Omega$，尖点 $y^2 = x^3$（$\operatorname{char} k \ne 2, 3$）的一阶形变空间是二维的。在非交换线性宇宙中，复形 $X$ 的自同态 $\operatorname{End}(X)$ 是以矩阵代数为零次部分的 DGA；张量代数 $T(V)$ 与平方零代数 $k \oplus V^*$ 互为 Koszul 对偶，量子平面 $k\langle x, y\rangle/(yx - qxy)$ 的对偶是 $k\langle\xi, \eta\rangle/(\xi^2, \eta^2, \xi\eta + q\eta\xi)$；在算畴层面，结合代数的算畴是自对偶的，交换代数与李代数的算畴互为对偶。

本章约定：除第 16.3 节外 $k$ 为域，$\otimes = \otimes_k$；第 16.1 节前两小节（DGA、dg 模、半自由分解与导出张量积）的定义与结论对任意交换基环（例如 ${\mathbb{Z}}$）逐字成立，只需把分次向量空间换成分次模，并在半自由滤过的定义中要求 $V_i$ 分次自由；形式性与 $A_\infty$-结构的讨论则要求 $k$ 是域。分次对象采用同调分次，微分次数为 $-1$；需要上同调分次时令 $A^n = A_{-n}$。对复形 $X$，平移 $X[1]$ 满足 $X[1]_n = X_{n-1}$、$d_{X[1]} = -d_X$；模 $M$ 视为集中在零次的复形，$M[1]$ 集中在一次。齐次元 $v$ 的次数记作 $|v|$，处处使用 **Koszul 符号规则**（Koszul sign rule）：交换两个齐次对象时乘以 $(-1)^{|v||w|}$，例如 $(f \otimes g)(v \otimes w) = (-1)^{|g||v|} f(v) \otimes g(w)$。对复形 $X, Y$，令 $\operatorname{Hom}(X, Y)_n = \prod_p \operatorname{Hom}_k(X_p, Y_{p+n})$，$\partial f = d_Y f - (-1)^{|f|} f d_X$；其零次循环是链映射，零次边缘是零伦映射，$H_0\operatorname{Hom}(X, Y)$ 是链映射的同伦类之集（卷一第 10 章）。

## 16.1 微分分次代数与导出张量积

### 16.1.1 DGA、dg 模与拟同构

> [!NOTE] 定义 16.1（DGA、dg 模与拟同构）
> **微分分次代数**（differential graded algebra，DGA）是分次 $k$-代数 $A = \bigoplus_{n \in {\mathbb{Z}}} A_n$（$1 \in A_0$，$A_pA_q \subseteq A_{p+q}$）配以次数 $-1$ 的线性映射 $d$，满足 $d^2 = 0$ 与 Leibniz 法则 $d(ab) = (da)b + (-1)^{|a|}a\,db$。若还有 $ab = (-1)^{|a||b|}ba$ 且奇次元的平方为零，称 $A$ 为**交换 DGA**（commutative DGA，CDGA）。DGA 同态是保持次数、乘法、单位与微分的线性映射；给定 DGA 同态 $\varepsilon\colon A \to k$ 时称 $A$ **增广**（augmented），记 $\bar A = \operatorname{ker}\varepsilon$。左 **dg $A$-模**（dg module）是分次左 $A$-模 $M$ 配以次数 $-1$ 的微分，满足 $d(am) = (da)m + (-1)^{|a|}a\,dm$；右模类似。诱导同调同构的链映射称为**拟同构**（quasi-isomorphism），记作 $\xrightarrow{\sim}$。

> [!IMPORTANT] 引理 16.2（同调是分次代数）
> 设 $A$ 为 DGA，$M$ 为 dg $A$-模。则 $Z(A) = \operatorname{ker} d$ 是子代数，$dA$ 是 $Z(A)$ 的双边理想，从而 $H_*(A)$ 是分次代数，$H_*(M)$ 是分次 $H_*(A)$-模；CDGA 的同调是分次交换代数，DGA 拟同构诱导分次代数同构。

**证明.** 若 $dz = dw = 0$，Leibniz 法则给出 $d(zw) = 0$。若 $dz = 0$，则 $(da)z = d(az)$，$z(da) = (-1)^{|z|}d(za)$，故 $dA$ 是 $Z(A)$ 的双边理想。模的情形逐字相同；交换性在商中保持。 $\blacksquare$

#### 例 16.3（三个宇宙中的 DGA）

  (1) 环 $R$ 视为集中在零次、微分为零的 DGA，dg $R$-模就是 $R$-模的复形。

  (2) 对复形 $X$，$\operatorname{End}(X) = \operatorname{Hom}(X, X)$ 以复合为乘法、$\partial$ 为微分构成 DGA：$\partial(fg) = (\partial f)g + (-1)^{|f|}f\,\partial g$ 可直接展开验证。若各 $X_p = k^{n_p}$ 有限维且只有有限个非零，则 $\operatorname{End}(X)_0 = \prod_p M_{n_p}(k)$；$X = k^n$ 集中在零次时 $\operatorname{End}(X) = M_n(k)$。$H_0(\operatorname{End} X)$ 是链映射同伦类构成的代数。$k$ 为域时，选取分裂 $X_n = B_n \oplus H_n \oplus B'_n$（$B_n$ 为边缘，$d$ 把 $B'_n$ 同构地映到 $B_{n-1}$）可得 $X$ 与 $(H_*X, 0)$ 同伦等价，于是 $[f] \mapsto H_*(f)$ 给出分次代数同构 $H_*(\operatorname{End} X) \cong \operatorname{End}(H_*X)$。

  (3) 设 $S = k[x_1, \dots, x_n]$。在 $K(\mathbf x) = S \otimes \bigwedge(e_1, \dots, e_n)$（$|x_i| = 0$，$|e_i| = 1$）上令 $de_i = x_i$、$dx_i = 0$，按 Leibniz 法则延拓。$d^2$ 是次数 $-2$ 的偶导子（展开 $d^2(ab)$ 时交叉项相消），在生成元上为零，故 $d^2 = 0$。这是第 10.1 节的 Koszul 复形，带有 CDGA 结构；由于 $x_1, \dots, x_n$ 是正则序列，增广 $K(\mathbf x) \to k$（$e_i, x_i \mapsto 0$）是 CDGA 拟同构。算术类比：${\mathbb{Z}}[e]/(e^2)$，$de = p$，到 ${\mathbb{F}}_p$ 的增广是拟同构。

### 16.1.2 半自由分解与导出张量积

> [!NOTE] 定义 16.4（半自由、K-投射与 K-平坦）
> dg 右 $A$-模 $P$ 称为**半自由**（semi-free）的，若有由 dg 子模构成的滤过 $0 = F_{-1} \subseteq F_0 \subseteq F_1 \subseteq \cdots$，$\bigcup_i F_i = P$，使每个 $F_i/F_{i-1}$ 同构于 $V_i \otimes A$，$V_i$ 为微分为零的分次向量空间。等价地，$P$ 作为分次模有一组分层的基 $\{e_\alpha\}$，每个 $de_\alpha$ 落在较低层基元生成的子模中。若对每个零调（acyclic）dg 右模 $N$，$A$-线性映射构成的复形 $\operatorname{Hom}_A(P, N)$ 零调，称 $P$ 为 **K-投射**的；若对每个零调左 dg 模 $N$，$P \otimes_A N$ 零调，称 $P$ 为 **K-平坦**的。

> [!IMPORTANT] 定理 16.5（半自由分解）
> 设 $A$ 为 DGA。
>
> 1. 每个 dg 右 $A$-模 $M$ 都有**半自由分解**（semi-free resolution）：半自由模 $P$ 与拟同构 $P \xrightarrow{\sim} M$。
> 2. 半自由模既是 K-投射的，也是 K-平坦的。
> 3. 若 $P$ 是 K-投射的，$s\colon N \to N'$ 是拟同构，则 $s_*\colon \operatorname{Hom}_A(P, N) \to \operatorname{Hom}_A(P, N')$ 是拟同构；特别地，每个链映射 $P \to N'$ 在同伦意义下唯一地提升为 $P \to N$。K-投射模之间的拟同构是同伦等价。

**证明.** (1) 对 $M$ 的每个循环 $z$ 取生成元 $e_z$，$|e_z| = |z|$，令 $F_0 = \bigoplus_z e_zA$，$de_z = 0$，$\varphi_0(e_z) = z$；$H(\varphi_0)$ 是满射。设已构造 $\varphi_i\colon F_i \to M$。对 $F_i$ 中每个满足 $\varphi_i(c) \in dM$ 的循环 $c$，取 $m_c$ 使 $dm_c = \varphi_i(c)$，令 $F_{i+1} = F_i \oplus \bigoplus_c e_cA$，$|e_c| = |c| + 1$，$de_c = c$，$\varphi_{i+1}(e_c) = m_c$；由 $\varphi_{i+1}(de_c) = dm_c$ 知 $\varphi_{i+1}$ 是链映射。$P = \bigcup_i F_i$ 半自由，$H(P) \to H(M)$ 满。若 $P$ 中循环 $c$ 的像是边缘，则 $c$ 属于某个 $F_i$，而在 $F_{i+1}$ 中 $c = de_c$，故 $H(P) \to H(M)$ 单。

  (2) 设 $N$ 零调。$F_i \cong F_{i-1} \oplus (V_i \otimes A)$ 作为分次模成立，故 $0 \to \operatorname{Hom}_A(V_i \otimes A, N) \to \operatorname{Hom}_A(F_i, N) \to \operatorname{Hom}_A(F_{i-1}, N) \to 0$ 正合，而 $\operatorname{Hom}_A(V_i \otimes A, N) \cong \operatorname{Hom}_k(V_i, N)$ 是 $N$ 的若干平移之积，零调。对 $i$ 归纳并用长正合列，各 $\operatorname{Hom}_A(F_i, N)$ 零调。$\operatorname{Hom}_A(P, N)$ 是满射塔 $\{\operatorname{Hom}_A(F_i, N)\}$ 的极限。设 $f = (f_i)$ 是其中的循环：取 $g_0$ 使 $\partial g_0 = f_0$；已有 $g_i$ 时任取 $g'$ 使 $\partial g' = f_{i+1}$，则 $g'|_{F_i} - g_i$ 是循环，等于某个 $\partial h$；把 $h$ 延拓为 $\tilde h \in \operatorname{Hom}_A(F_{i+1}, N)$，令 $g_{i+1} = g' - \partial\tilde h$，则 $g_{i+1}|_{F_i} = g_i$。诸 $g_i$ 拼成 $g$，$\partial g = f$。K-平坦性同理：$0 \to F_{i-1} \otimes_A N \to F_i \otimes_A N \to V_i \otimes N \to 0$ 正合且 $V_i \otimes N$ 零调，归纳后取递增并，同调与递增并交换。

  (3) $\operatorname{Hom}_A(P, -)$ 把 $s$ 的映射锥映为 $s_*$ 的映射锥；前者零调，故后者零调，取 $H_0$ 即得提升性质。设 $s\colon P \to P'$ 是 K-投射模之间的拟同构。把 $\mathrm{id}_{P'}$ 沿 $s$ 提升得 $t$ 使 $st \simeq \mathrm{id}$；$t$ 也是拟同构，同理有 $t'$ 使 $tt' \simeq \mathrm{id}$。于是 $s \simeq stt' \simeq t'$，$ts \simeq tt' \simeq \mathrm{id}$。 $\blacksquare$

> [!NOTE] 定义 16.6（导出张量积）
> 设 $M$ 为右、$N$ 为左 dg $A$-模，$P \xrightarrow{\sim} M$ 为半自由分解。定义**导出张量积**（derived tensor product）$M \otimes^{\mathbf L}_A N = P \otimes_A N$，并令 $\operatorname{Tor}^A_n(M, N) = H_n(M \otimes^{\mathbf L}_A N)$。

由定理 16.5(3)，两个半自由分解之间有覆盖 $M$ 的同伦等价，张量后仍为同伦等价，故 $M \otimes^{\mathbf L}_A N$ 在同伦等价意义下不依赖分解；由 K-平坦性，$N$ 换成拟同构的模时结果在拟同构意义下不变。若 $A = R$ 是集中在零次的环而 $M, N$ 是模，自由分解 $P_\bullet \to M$ 按 $F_i = P_{\le i}$ 是半自由的，于是这里的 $\operatorname{Tor}$ 就是第 5.3 节的 $\operatorname{Tor}$。若 $A$ 交换，$M, N$ 是交换 $A$-代数，且 $M$ 有本身为 CDGA 的半自由分解 $P$（如下例的 Koszul 分解），则 $P \otimes_A N$ 是 CDGA，$\operatorname{Tor}^A_*(M, N)$ 成为分次交换代数。

#### 例 16.7（Koszul 分解与 $\operatorname{Tor}$ 代数）

  例 16.3(3) 中 $K(\mathbf x)$ 按外次数滤过是半自由的。$K(\mathbf x) \otimes_S k = \bigwedge(e_1, \dots, e_n)$ 的微分为零（$x_i$ 在 $k$ 上作用为零），故 $\operatorname{Tor}^S_*(k, k) \cong \bigwedge(k^n)$，作为分次代数是一次生成元上的外代数。同理 ${\mathbb{F}}_p \otimes^{\mathbf L}_{\mathbb{Z}} {\mathbb{F}}_p = {\mathbb{F}}_p \oplus {\mathbb{F}}_p e$，$\operatorname{Tor}^{\mathbb{Z}}_0 = \operatorname{Tor}^{\mathbb{Z}}_1 = {\mathbb{F}}_p$。

> [!WARNING] 普通张量积不保持拟同构；投射项的无界复形未必 K-投射
> (1) $({\mathbb{Z}} \xrightarrow{p} {\mathbb{Z}}) \to {\mathbb{F}}_p$ 是拟同构，但与 ${\mathbb{F}}_p$ 作普通张量积后，左边成为 ${\mathbb{F}}_p \xrightarrow{0} {\mathbb{F}}_p$，同调为 ${\mathbb{F}}_p \oplus {\mathbb{F}}_p[1]$，右边是 ${\mathbb{F}}_p$。差别恰是 $\operatorname{Tor}_1^{\mathbb{Z}}({\mathbb{F}}_p, {\mathbb{F}}_p)$：普通张量积不是拟同构不变的，只有当一侧换成 K-平坦对象时，它才保证算出导出张量积。
>
>   (2) 设 $A = k[x]/(x^2)$，$P$ 是双向无限复形 $\cdots \to A \xrightarrow{x} A \xrightarrow{x} A \to \cdots$。由 $\operatorname{ker} x = xA = \operatorname{im} x$，$P$ 零调且各项自由，但 $P \otimes_A k$ 是微分为零的 $\cdots \to k \to k \to \cdots$，处处有同调。$P$ 不是 K-平坦的：否则取 $k$ 的半自由分解 $Q \xrightarrow{\sim} k$，由 $P$ 的 K-平坦性 $P \otimes_A Q \to P \otimes_A k$ 是拟同构，而由 $Q$ 的 K-平坦性（定理 16.5(2)）与 $P$ 零调，$P \otimes_A Q$ 零调，矛盾。它也不是 K-投射的：否则零调 K-投射模的 $\mathrm{id}_P$ 是零调复形 $\operatorname{Hom}_A(P, P)$ 中的循环，从而零伦，张量 $k$ 后仍零伦，矛盾。这一现象只在整体维数无穷的环上出现：若 $\operatorname{gl.dim} A = d < \infty$，零调的投射项复形中每个循环模 $Z_n$ 都是 $Z_{n-d}$ 的第 $d$ 个合冲，因而投射，复形逐段分裂而可缩。这里 $\operatorname{Tor}^A_n(k, k) = k$ 对一切 $n \ge 0$ 成立，$A$ 的整体维数无穷（第 10.2 节）。另一方面，有界下方（$P_n = 0$，$n \ll 0$）的投射项复形总是 K-投射的，问题只出现在无界方向。

### 16.1.3 形式性、$A_\infty$-代数与 Sullivan 极小模型

DGA $A$ 称为**形式的**（formal），若存在一串拟同构 $A \xleftarrow{\sim} A_1 \xrightarrow{\sim} \cdots \xleftarrow{\sim} A_r \xrightarrow{\sim} (H_*A, 0)$，即 $A$ 与它的同调代数（微分为零）在拟同构意义下无法区分。形式性一般不成立；度量其失效的是同调上的高阶运算。

> [!NOTE] 定义 16.8（$A_\infty$-代数）
> **$A_\infty$-代数**（$A_\infty$-algebra）是分次向量空间 $W$ 连同次数为 $n - 2$ 的线性映射 $m_n\colon W^{\otimes n} \to W$（$n \ge 1$），满足对每个 $n \ge 1$
>
> $$
> \sum_{p + q + r = n} (-1)^{p + qr}\, m_{p+1+r} \circ (\mathrm{id}^{\otimes p} \otimes m_q \otimes \mathrm{id}^{\otimes r}) = 0 .
> $$

$n = 1$ 时 $m_1^2 = 0$；$n = 2$ 时 $m_1m_2 = m_2(m_1 \otimes \mathrm{id} + \mathrm{id} \otimes m_1)$，即 Leibniz 法则；$n = 3$ 时

$$
\begin{aligned}
    &m_2(m_2 \otimes \mathrm{id}) - m_2(\mathrm{id} \otimes m_2) \\
    &\quad = -\bigl(m_1m_3 + m_3(m_1 \otimes \mathrm{id}^{\otimes 2} + \mathrm{id} \otimes m_1 \otimes \mathrm{id} + \mathrm{id}^{\otimes 2} \otimes m_1)\bigr),
  \end{aligned}
$$

即 $m_2$ 的结合子是由 $m_3$ 给出的零伦映射。DGA 就是 $m_n = 0$（$n \ge 3$）的 $A_\infty$-代数。

> [!IMPORTANT] 定理 16.9（Kadeishvili 极小模型定理）
> 设 $k$ 为域，$A$ 为 DGA。则 $H = H_*(A)$ 上有 $A_\infty$-结构 $\{m_n\}$，$m_1 = 0$，$m_2$ 是诱导乘法，并有 $A_\infty$-拟同构 $H \to A$，其一次分量把同调类映为代表循环；这样的结构在 $A_\infty$-同构意义下唯一。$A$ 形式当且仅当可以取 $m_n = 0$（$n \ge 3$）。

**证明要点.** 按例 16.3(2) 的分裂取形变收缩 $i\colon H \to A$、$p\colon A \to H$、$h\colon A \to A_{\bullet+1}$，满足 $pi = \mathrm{id}$，$\mathrm{id} - ip = dh + hd$。令 $m_2 = p\mu(i \otimes i)$，$m_3 = p\mu(h\mu(i \otimes i) \otimes i) \pm p\mu(i \otimes h\mu(i \otimes i))$；一般的 $m_n$ 是对 $n$ 叶平面二叉树求和：叶上放 $i$，内顶点放乘法 $\mu$，内边放 $h$，根放 $p$。$A_\infty$ 关系对树的大小归纳验证。唯一性与形式性判据依赖两个事实：极小 $A_\infty$-代数（$m_1 = 0$）之间的 $A_\infty$-拟同构必是 $A_\infty$-同构；两个 DGA 由拟同构串相连当且仅当它们之间存在 $A_\infty$-拟同构。这两点的证明从略。 $\blacksquare$

下面改用上同调分次（$d$ 的次数为 $+1$），这是拓扑中的习惯。设 $a, b, c$ 为上循环，$ab = ds$，$bc = dt$。由 $d(sc) = abc$ 与 $d(at) = (-1)^{|a|}abc$ 知 $sc - (-1)^{|a|}at$ 是上循环。

> [!NOTE] 定义 16.10（三重 Massey 积）
> 在上述记号下，类 $[sc - (-1)^{|a|}at]$ 对 $s, t$ 的全部选取构成的集合 $\langle a, b, c\rangle \subseteq H^{|a|+|b|+|c|-1}(A)$ 称为**三重 Massey 积**（triple Massey product）。改变 $s, t$ 相当于加上上循环，故 $\langle a, b, c\rangle$ 是子群 $[a]H^{|b|+|c|-1} + H^{|a|+|b|-1}[c]$（称为**不定性**，indeterminacy）的一个陪集。

> [!IMPORTANT] 命题 16.11（Massey 积是形式性的障碍）
> 若 $A$ 形式，则只要 $\langle a, b, c\rangle$ 有定义，它就含有 $0$。

**证明要点.** DGA 同态 $f$ 把定义 $\langle a, b, c\rangle$ 的数据映为定义 $\langle fa, fb, fc\rangle$ 的数据，故 $f^*\langle a, b, c\rangle \subseteq \langle f^*a, f^*b, f^*c\rangle$；$f$ 为拟同构时 $f^*$ 是代数同构，把不定性子群映满对应的不定性子群，两个陪集相等。于是“$0 \in \langle a, b, c\rangle$”在拟同构串下不变。在 $(H, 0)$ 中 $ab = 0 = d0$，可取 $s = t = 0$，得 $0 \in \langle a, b, c\rangle$。 $\blacksquare$

对单连通空间 $X$，有理上同调由分段多项式微分形式构成的 CDGA $A_{\mathrm{PL}}(X)$ 计算。**Sullivan 代数**（Sullivan algebra）是自由分次交换代数 $(\Lambda V, d)$，$V = \bigoplus_{n \ge 2}V^n$（单连通情形），有一组良序齐次基使每个基元的微分由在先的基元生成。称它为**极小**（minimal）的，若 $dV \subseteq \Lambda^{\ge 2}V$。Sullivan 定理断言：若 $X$ 单连通且各 $H^n(X; {\mathbb{Q}})$ 有限维，则存在在同构意义下唯一的极小 Sullivan 代数 $(\Lambda V, d) \xrightarrow{\sim} A_{\mathrm{PL}}(X)$，且 $V^n \cong \operatorname{Hom}(\pi_n(X), {\mathbb{Q}})$（卷五第 11 章）。在 Koszul 对偶的语言下（第 16.2.4 小节），它是交换代数一侧的极小模型。

#### 例 16.12（$S^2$ 的极小模型是形式的）

  令 $\Lambda(x, y)$，$|x| = 2$，$|y| = 3$，$dy = x^2$。次数 $2k$ 的元素 $x^k$ 是上循环，$k \ge 2$ 时 $x^k = d(x^{k-2}y)$；次数 $2k+3$ 的元素 $x^ky$ 满足 $d(x^ky) = x^{k+2} \ne 0$。故上同调为 ${\mathbb{Q}} \oplus {\mathbb{Q}} x$，即 $H^*(S^2; {\mathbb{Q}})$。映射 $x \mapsto [x]$、$y \mapsto 0$ 是 CDGA 同态（$dy = x^2 \mapsto [x]^2 = 0$）且是拟同构，所以该模型形式。$V^2 = {\mathbb{Q}} x$、$V^3 = {\mathbb{Q}} y$ 分别对应 $\pi_2(S^2) \otimes {\mathbb{Q}}$ 与 Hopf 映射生成的 $\pi_3(S^2) \otimes {\mathbb{Q}}$。非形式的例子见习题 16.3：那里由三个一次元生成的 CDGA（Heisenberg 幂零流形的极小模型）具有非零 Massey 积。

## 16.2 二次代数与 Koszul 对偶

本节 $V$ 为有限维向量空间，置于权 $1$、同调次数 $0$；$V^{\otimes i}RV^{\otimes j}$ 是 $V^{\otimes i} \otimes R \otimes V^{\otimes j}$ 的简写。

### 16.2.1 二次代数与二次对偶

> [!NOTE] 定义 16.13（二次代数与二次对偶）
> **二次资料**（quadratic data）是 $(V, R)$，$R \subseteq V \otimes V$。**二次代数**（quadratic algebra）$A = A(V, R) = T(V)/(R)$ 按权分次：$A^{(n)} = V^{\otimes n}/\sum_{i+2+j=n}V^{\otimes i}RV^{\otimes j}$。借配对 $\langle f_1 \otimes f_2, v_1 \otimes v_2\rangle = f_1(v_1)f_2(v_2)$ 令 $R^\perp \subseteq V^* \otimes V^*$ 为 $R$ 的零化子，定义**二次对偶**（quadratic dual）$A^! = T(V^*)/(R^\perp)$。由 $(R^\perp)^\perp = R$ 得 $(A^!)^! = A$。令
>
> $$
> A^{\text{!`}(n)} = \bigcap_{i+2+j=n} V^{\otimes i}RV^{\otimes j} \subseteq V^{\otimes n}
> $$
>
>   （$A^{\text{!`}(0)} = k$，$A^{\text{!`}(1)} = V$）。$A^{\text{!`}} = \bigoplus_n A^{\text{!`}(n)}$ 对拆分余乘法 $v_1 \cdots v_n \mapsto \sum_i (v_1 \cdots v_i) \otimes (v_{i+1} \cdots v_n)$ 封闭，称为 $A$ 的 **Koszul 对偶余代数**（Koszul dual coalgebra）。

有限维情形，交的零化子等于零化子之和，而 $V^{\otimes i}RV^{\otimes j}$ 的零化子是 $(V^*)^{\otimes i}R^\perp(V^*)^{\otimes j}$，故 $(A^{\text{!`}(n)})^* \cong A^{!(n)}$，$\dim A^{\text{!`}(n)} = \dim A^{!(n)}$。

> [!IMPORTANT] 命题 16.14（基本例子）
> 1. $\operatorname{Sym}(V)^! = \bigwedge(V^*)$（任意特征）。
> 2. $T(V)^! = k \oplus V^*$（正次部分乘积为零）；$k[x]/(x^2)$ 的对偶是 $k[\xi]$。
> 3. 对 $q \in k^\times$，量子平面 $k_q[x, y] = k\langle x, y\rangle/(yx - qxy)$ 的对偶是 $k\langle\xi, \eta\rangle/(\xi^2, \eta^2, \xi\eta + q\eta\xi)$。

**证明.** (1) $R$ 由 $v \otimes w - w \otimes v$ 张成，故 $\varphi \in R^\perp$ 当且仅当 $\varphi(v \otimes w) = \varphi(w \otimes v)$，即 $\varphi$ 是对称张量；对偶基下对称张量由 $\xi_i \otimes \xi_i$ 与 $\xi_i \otimes \xi_j + \xi_j \otimes \xi_i$ 张成，它们生成的理想与 $\{\xi \otimes \xi\}$ 生成的理想相同（$(\xi + \eta)^{\otimes 2}$ 展开即见），商为 $\bigwedge(V^*)$。(2) $R = 0$ 时 $R^\perp = V^* \otimes V^*$；$R = kx^{\otimes 2}$ 时 $R^\perp = 0$。(3) 写 $\varphi = a\xi\xi + b\xi\eta + c\eta\xi + e\eta\eta$，则 $\varphi(yx - qxy) = c - qb$，故 $R^\perp$ 由 $\xi\xi$、$\eta\eta$、$\xi\eta + q\eta\xi$ 张成。 $\blacksquare$

### 16.2.2 Koszul 复形、Koszul 代数与 Hilbert 级数

对 $c \in A^{\text{!`}(m)} \subseteq A^{\text{!`}(m-1)} \otimes V$ 写 $c = \sum c' \otimes v$。定义 $K_m = A^{\text{!`}(m)} \otimes A$ 与右 $A$-线性映射

$$
d(c \otimes a) = \textstyle\sum c' \otimes va \in A^{\text{!`}(m-1)} \otimes A .
$$

$d^2(c \otimes a) = \sum c'' \otimes (v'v)a$，其中 $\sum c'' \otimes v' \otimes v \in V^{\otimes(m-2)} \otimes R$，故 $(v'v)$ 在 $A$ 中的像之和为零，$d^2 = 0$。$K = (K_\bullet, d)$ 带增广 $K_0 = A \to k$，称为 $A$ 的 **Koszul 复形**（Koszul complex）；它按总权 $N$ 分解为有限维复形 $0 \to A^{\text{!`}(N)} \to A^{\text{!`}(N-1)} \otimes A^{(1)} \to \cdots \to A^{(N)} \to 0$。总有 $H_0(K) = A/A^{(\ge 1)} = k$ 与 $H_1(K) = 0$：$d\colon V \otimes A \to A$ 的核由 $R \otimes A$ 的像组成，因为 $(R) = R \otimes T(V) + V \otimes (R)$。

> [!NOTE] 定义 16.15（Koszul 代数）
> 二次代数 $A$ 称为 **Koszul 代数**（Koszul algebra），若 $H_m(K) = 0$（$m \ge 1$），即 $K \to k$ 是 $k$ 的自由右 $A$-分解。这时 $K_m$ 由权 $m$ 的元素生成，称分解是**线性**（linear）的。

> [!IMPORTANT] 定理 16.16（Hilbert 级数关系）
> 记 $H_A(t) = \sum_n \dim A^{(n)}t^n$。若 $A$ 是 Koszul 代数，则 $H_A(t)\,H_{A^!}(-t) = 1$。

**证明.** 权 $N \ge 1$ 的分量是有限维零调复形，Euler 示性数为零：
  
$$
\textstyle\sum_{m=0}^N (-1)^m \dim A^{\text{!`}(m)}\dim A^{(N-m)} = 0 .
$$

  由 $\dim A^{\text{!`}(m)} = \dim A^{!(m)}$，左边是 $H_A(t)H_{A^!}(-t)$ 的 $t^N$ 系数；常数项为 $1$。 $\blacksquare$

> [!IMPORTANT] 命题 16.17（Koszul 代数的例子）
> $\operatorname{Sym}(V)$、$T(V)$ 与量子平面 $k_q[x, y]$ 都是 Koszul 代数。

**证明.** $\operatorname{Sym}(V)$：取 $V$ 的基 $x_1, \dots, x_n$。对 $J = \{j_1 < \cdots < j_m\}$ 令 $a_J = \sum_{\sigma \in S_m}\operatorname{sgn}(\sigma)\,x_{j_{\sigma(1)}} \otimes \cdots \otimes x_{j_{\sigma(m)}}$。把 $\sigma$ 与 $\sigma \circ (i+1\ i+2)$ 配对可见 $a_J \in V^{\otimes i}RV^{\otimes j}$；不同的 $J$ 支集不交，故诸 $a_J$ 线性无关。又 $\dim A^{\text{!`}(m)} = \dim\bigwedge^m(V^*) = \binom nm$，所以 $\{a_J\}$ 是 $A^{\text{!`}(m)}$ 的基。按末位拆分 $a_J = \sum_p (-1)^{m-p}a_{J \setminus j_p} \otimes x_{j_p}$，得 $d(a_J \otimes f) = \sum_p (-1)^{m-p}a_{J\setminus j_p} \otimes x_{j_p}f$；把第 $m$ 项乘以 $(-1)^{m(m-1)/2}$ 后，这正是第 10.1 节的 Koszul 复形 $K_\bullet(x_1, \dots, x_n)$。$x_1, \dots, x_n$ 是正则序列，故它是 $k$ 的分解。

  $T(V)$：$R = 0$，$A^{\text{!`}} = k \oplus V$，$K$ 为 $0 \to V \otimes T(V) \to T(V) \to k$，$v \otimes a \mapsto va$ 是到 $T(V)^{(\ge 1)}$ 的同构。

  $k_q[x, y]$：先证 $x^iy^j$ 构成基。由 $yx = qxy$ 它们张成。令 $X, Y$ 作用于 $k[u, v]$：$Xf = uf$，$(Yf)(u, v) = vf(qu, v)$，则 $YXf = quvf(qu, v) = qXYf$，得到 $A$ 的表示，且 $x^iy^j \cdot 1 = u^iv^j$ 线性无关。由命题 16.14(3)，$A^!$ 在权 $3$ 为零，故 $A^{\text{!`}(m)} = 0$（$m \ge 3$），$A^{\text{!`}(2)} = kr$，$r = y \otimes x - qx \otimes y$。Koszul 复形为 $0 \to r \otimes A \to V \otimes A \to A \to k$，$d(r \otimes a) = y \otimes xa - qx \otimes ya$。左乘 $x$ 把基元 $x^iy^j$ 映为 $x^{i+1}y^j$，是单射，故 $d$ 在 $K_2$ 上单；又 $H_1 = 0$、$H_0 = k$ 总成立，所以增广复形正合。 $\blacksquare$

> [!WARNING] Koszul 性的数值判据只是必要条件
> (1) 取 $A = k\langle x, y\rangle/(x^2, xy + y^2)$。改写规则 $x^2 \to 0$、$xy \to -y^2$ 加上重叠 $x \cdot xy$ 的两种算法给出 $y^3 = 0$，于是 $A$ 的基为 $1, x, y, yx, y^2, y^2x$，$H_A = 1 + 2t + 2t^2 + t^3$。$R^\perp$ 由 $\eta\xi$ 与 $\xi\eta - \eta^2$ 张成，同样的计算给出 $H_{A^!} = 1 + 2t + 2t^2 + t^3 + t^4 + \cdots$。$H_A(t)H_{A^!}(-t)$ 的 $t^4$ 系数是 $1 \ne 0$，故 $A$ 不是 Koszul 代数；权 $4$ 的 Koszul 复形在 $K_2$ 处有一维同调，由 $(xy + y^2) \otimes y^2$ 代表（第 16.4.1 小节的脚本给出同一结论）。度量失效的是权 $\ne$ 同调次数的 $\operatorname{Tor}^A_*(k, k)$。一个常用的检验是：若 $A$ 是 Koszul 代数，则 $1/H_A(-t) = H_{A^!}(t)$ 的系数都非负，因此 $1/H_A(-t)$ 一旦出现负系数，$A$ 就不是 Koszul 代数。
>
>   (2) 反过来，Hilbert 级数关系成立并不蕴含 Koszul 性：存在满足该关系的非 Koszul 二次代数，Euler 示性数为零不等于复形零调。
>
>   (3) 非二次代数谈不上二次对偶。$k[x]/(x^3)$ 上 $k$ 的极小分解 $\cdots \to A(-4) \xrightarrow{x} A(-3) \xrightarrow{x^2} A(-1) \xrightarrow{x} A \to k$ 的生成元权为 $0, 1, 3, 4, \dots$，不是线性的；$\operatorname{Ext}_A(k,k)$ 不由 $\operatorname{Ext}^1$ 生成。

### 16.2.3 Bar 构造、Cobar 构造与扭曲态射

设 $A$ 为增广代数（集中在零次；一般 DGA 情形取张量余代数 $T^c(s\bar A)$，在 $sa$ 及 $sa\otimes sb$ 上分别以 $-s(d_Aa)$ 和 $(-1)^{|a|}s(ab)$ 为到 $s\bar A$ 的分量，延拓为余导子）。**Bar 构造**（bar construction）$B(A)$ 在次数 $n$ 处为 $\bar A^{\otimes n}$，元素记作 $[a_1|\cdots|a_n]$，

$$
b'[a_1|\cdots|a_n] = \sum_{i=1}^{n-1} (-1)^{i-1}[a_1|\cdots|a_ia_{i+1}|\cdots|a_n],
$$

拆分余乘法 $[a_1|\cdots|a_n] \mapsto \sum_i [a_1|\cdots|a_i] \otimes [a_{i+1}|\cdots|a_n]$ 使之成为余结合的 dg 余代数，且**余幂零**（conilpotent）：每个元素在有限次约化余乘法后变为零。

> [!IMPORTANT] 命题 16.18（Bar 构造计算 $\operatorname{Tor}$）
> $H_n(B(A)) \cong \operatorname{Tor}^A_n(k, k)$。若 $A = A(V, R)$ 是二次代数，则对一切 $n$ 有 $\operatorname{Tor}^A_n(k, k)^{(n)} \cong A^{\text{!`}(n)}$，且 $\operatorname{Tor}^A_n(k,k)^{(w)} = 0$（$w < n$）。

**证明.** 考虑自由右 $A$-模的复形 $\bar A^{\otimes n} \otimes A$，其微分 $d$ 在 $b'$ 之外再加末项 $(-1)^{n-1}[a_1|\cdots|a_{n-1}]a_na$，并以 $\varepsilon$ 增广到 $k$。令 $h([a_1|\cdots|a_n]a) = (-1)^n[a_1|\cdots|a_n|\bar a]$，$\bar a = a - \varepsilon(a)$。逐项比较（$b'$ 部分的项成对相消，末项与 $h$ 的交互给出 $[a_1|\cdots|a_n](\varepsilon(a) + \bar a)$）可得 $n \ge 1$ 时 $dh + hd = \mathrm{id}$，$n = 0$ 时 $dh = \mathrm{id} - \varepsilon$，故它是 $k$ 的自由分解。与 $k$ 作张量时末项消失（$\bar A$ 在 $k$ 上作用为零），剩下的正是 $B(A)$。二次情形 $\bar A$ 的权 $\ge 1$，$B_n(A)$ 的权 $\ge n$；权 $n$ 部分为 $V^{\otimes n}$，$B_{n+1}(A)^{(n)} = 0$，而 $V^{\otimes n} \to B_{n-1}(A)^{(n)} = \bigoplus V^{\otimes i} \otimes A^{(2)} \otimes V^{\otimes j}$ 的分量是各个商映射，其核为 $\bigcap V^{\otimes i}RV^{\otimes j} = A^{\text{!`}(n)}$。 $\blacksquare$

对偶地，设 $C$ 为余增广 dg 余代数，$\bar C = \operatorname{ker}\varepsilon$，约化余乘法 $\bar\Delta c = \sum c_{(1)} \otimes c_{(2)}$。**Cobar 构造**（cobar construction）$\Omega(C)$ 是自由代数 $T(s^{-1}\bar C)$（$s^{-1}$ 把次数降 $1$），微分由 $s^{-1}c \mapsto -s^{-1}(d_C c) - \sum (-1)^{|c_{(1)}|}s^{-1}c_{(1)} \otimes s^{-1}c_{(2)}$ 按导子延拓而得；余结合性与 $d_C$ 为余导子保证其平方为零。

> [!NOTE] 定义 16.19（扭曲态射）
> 设 $C$ 为余增广 dg 余代数，$A$ 为增广 DGA。$\operatorname{Hom}(C, A)$ 在**卷积**（convolution）$f \star g = \mu(f \otimes g)\Delta$ 与 $\partial$ 下是 DGA。次数 $-1$、在 $k \subseteq C$ 上为零且取值于 $\bar A$ 的 $\alpha$ 若满足 Maurer–Cartan 方程 $\partial\alpha + \alpha \star \alpha = 0$，称为**扭曲态射**（twisting morphism），全体记作 $\operatorname{Tw}(C, A)$。此时 $C \otimes A$ 上的 $d_\alpha = d_{C \otimes A} + (\mathrm{id} \otimes \mu)(\mathrm{id} \otimes \alpha \otimes \mathrm{id})(\Delta \otimes \mathrm{id})$ 满足 $d_\alpha^2 = 0$，得到**扭曲张量积**（twisted tensor product）$C \otimes_\alpha A$；若增广 $C\otimes_\alpha A\to k$ 是拟同构，称 $\alpha$ 为 **Koszul 态射**（Koszul morphism）。

> [!IMPORTANT] 定理 16.20（Bar–Cobar 伴随）
> 对增广 DGA $A$ 与余增广的余幂零 dg 余代数 $C$，有自然双射
>
> $$
> \operatorname{Hom}_{\mathrm{dga}}(\Omega C, A) \cong \operatorname{Tw}(C, A) \cong \operatorname{Hom}_{\mathrm{dgc}}(C, BA),
> $$
>
>   故 $\Omega$ 是 $B$ 的左伴随。若 $A$、$C$ 按权连通分次，则对保持权的 $\alpha \in \operatorname{Tw}(C, A)$，以下等价：$C \otimes_\alpha A \to k$ 是拟同构；对应的 $C \to BA$ 是拟同构；对应的 $\Omega C \to A$ 是拟同构。特别地伴随余单位 $\Omega BA \to A$ 是拟同构。

**证明要点.** $\Omega C$ 作为分次代数是自由的，代数同态 $\Phi$ 由其在 $s^{-1}\bar C$ 上的限制决定；令 $\alpha(c) = \Phi(s^{-1}c)$，次数为 $-1$。$\Phi$ 与微分交换当且仅当在生成元上 $d_A\alpha = -\alpha d_C - \alpha \star \alpha$，即 Maurer–Cartan 方程。第二个双射对偶，需要余幂零性才能把 $C \to s\bar A$ 延拓为到余自由余代数 $T^c(s\bar A)$ 的余代数同态。等价性的证明：增广 $BA \otimes_\pi A\to k$（$\pi$ 为万有扭曲态射）是拟同构（命题 16.18 的证明），而 $C \otimes_\alpha A \to BA \otimes_\pi A$ 是相容的链映射；固定总权 $n$，按右因子权 $\ge j$ 作有限递降滤过。逐商上的映射为 $(C\to BA)^{(n-j)}\otimes\mathrm{id}_{A^{(j)}}$。若 $C\to BA$ 是拟同构，各逐商上都是拟同构，故全体上也是。反之，若全体上是拟同构，对 $n$ 归纳，$j\ge1$ 的各逐商已是拟同构，故 $j=0$ 的逐商 $(C\to BA)^{(n)}$ 也是。cobar 一侧同理，改用左因子的权。 $\blacksquare$

对二次代数 $A$，把 $A^{\text{!`}(n)}$ 放在同调次数 $n$，令 $\kappa\colon A^{\text{!`}} \to A$ 在 $A^{\text{!`}(1)} = V$ 上为 $V \hookrightarrow A$、其余为零（次数 $-1$）。$\kappa \star \kappa$ 只在权 $2$ 上可能非零，在那里是复合 $R \hookrightarrow V^{\otimes 2} \to A^{(2)}$ 的负值，为零；故 $\kappa$ 是扭曲态射，且扭曲张量积的第 $m$ 个微分为 $(-1)^{m-1}d_m$（符号来自 $\mathrm{id}\otimes\kappa$），第 $m$ 项乘以 $(-1)^{m(m-1)/2}$ 即与上一小节的 Koszul 复形同构。

> [!IMPORTANT] 定理 16.21（Koszul 判据）
> 对二次代数 $A = A(V, R)$，下列条件等价：
>
> 1. $A$ 是 Koszul 代数；
> 2. 包含 $A^{\text{!`}} \hookrightarrow BA$ 是拟同构，即 $\operatorname{Tor}^A_n(k,k)$ 集中在权 $n$；
> 3. $\Omega(A^{\text{!`}}) \to A$ 是拟同构；
> 4. Yoneda 代数 $\operatorname{Ext}^*_A(k, k)$ 由 $\operatorname{Ext}^1$ 生成。
>
>   此时 $\operatorname{Ext}^*_A(k, k) \cong A^!$，$\Omega(A^{\text{!`}})$ 是 $A$ 的**极小模型**（minimal model）：拟自由，且微分把生成元映入可分解元。并且 $A$ 是 Koszul 代数当且仅当 $A^!$ 是。

**证明要点.** (1) $\Rightarrow$(2)：$K \to k$ 是自由分解，$K \otimes_A k = A^{\text{!`}}$ 的微分为零，故 $\operatorname{Tor}^A_n(k,k) = A^{\text{!`}(n)}$。(1) $\Leftrightarrow$(2)$\Leftrightarrow$(3) 由定理 16.20 用于 $\kappa$。(2) $\Leftrightarrow$(4)：逐权取线性对偶，$\operatorname{Ext}$ 是 $\operatorname{Tor}$ 的对偶，Yoneda 积对偶于余乘法；由 $\operatorname{Ext}^1$ 生成的子代数恰是对角部分 $\bigoplus_n(A^{\text{!`}(n)})^* = A^!$。最后，$A^!$ 的左 Koszul 复形逐权对偶于 $A$ 的右 Koszul 复形，左右 Koszul 性等价。 $\blacksquare$

于是 $\operatorname{Ext}_{\operatorname{Sym} V}(k, k) \cong \bigwedge(V^*)$，$\operatorname{Ext}_{\bigwedge V}(k, k) \cong \operatorname{Sym}(V^*)$：多项式环与外代数的这一对偶是 Bernstein–Gelfand–Gelfand 对应的代数基础。

### 16.2.4 算畴的 Koszul 对偶掠影

> [!NOTE] 定义 16.22（二元二次算畴及其对偶）
> （对称）**算畴**（operad）$\mathcal P$ 由 $S_n$-模 $\mathcal P(n)$（$n$ 元运算）、单位 $\mathrm{id} \in \mathcal P(1)$ 与满足结合、单位、等变公理的复合构成（卷一第 14 章）。由 $S_2$-模 $E$ 生成的自由算畴 $\mathcal T(E)$ 在元数 $3$ 处是三份 $E \otimes E$，对 $\mu, \nu \in E$ 记 $\mu \circ_{\mathrm I} \nu = \mu(\nu(x,y),z)$、$\mu \circ_{\mathrm{II}} \nu = \mu(\nu(z,x),y)$、$\mu \circ_{\mathrm{III}} \nu = \mu(\nu(y,z),x)$。二元二次算畴是 $\mathcal P(E, R) = \mathcal T(E)/(R)$，$R \subseteq \mathcal T(E)(3)$ 为 $S_3$-子模。其 **Koszul 对偶算畴**（Koszul dual operad）是 $\mathcal P^! = \mathcal P(E^\vee, R^\perp)$，其中 $E^\vee = E^* \otimes \operatorname{sgn}_2$，$R^\perp$ 是关于配对 $\langle \alpha \circ_u \beta, \mu \circ_v \nu\rangle = \delta_{uv}\,\alpha(\mu)\beta(\nu)$ 的零化子。

> [!IMPORTANT] 定理 16.23（经典算畴的 Koszul 对偶）
> $\mathrm{Com}^! = \mathrm{Lie}$，$\mathrm{Lie}^! = \mathrm{Com}$，$\mathrm{Ass}^! = \mathrm{Ass}$，三者都是 Koszul 算畴。若 $\mathcal P$ 为 Koszul 算畴，$f_{\mathcal P}(t) = \sum_{n \ge 1}\dim\mathcal P(n)\,t^n/n!$，则 $f_{\mathcal P^!}(-f_{\mathcal P}(t)) = -t$。

**证明要点.** $\mathrm{Com}$ 由一个对称运算 $\mu$ 生成，$\mathcal T(E)(3)$ 以 $u_{\mathrm I}, u_{\mathrm{II}}, u_{\mathrm{III}}$（$u_\bullet = \mu \circ_\bullet \mu$）为基，结合律给出 $R = \langle u_{\mathrm I} - u_{\mathrm{II}}, u_{\mathrm{II}} - u_{\mathrm{III}}\rangle$。$E^\vee$ 由反对称运算 $\nu = [\,,]$ 张成，$R^\perp$ 一维，由 $v_{\mathrm I} + v_{\mathrm{II}} + v_{\mathrm{III}}$ 张成，即 Jacobi 恒等式 $[[x,y],z] + [[z,x],y] + [[y,z],x] = 0$，故 $\mathrm{Com}^! = \mathrm{Lie}$。$\mathrm{Ass}$ 由 $\mu$ 与 $\mu' = \mu^{(12)}$ 生成，$\mathcal T(E)(3)$ 为 $12$ 维，$R$ 与 $R^\perp$ 都是 $6$ 维，$\nu \mapsto \mu$、$\nu' \mapsto -\mu'$ 给出 $\mathrm{Ass}^! \cong \mathrm{Ass}$。Koszul 性需要算畴的 Koszul 复形或 PBW 基理论，从略；级数关系来自逐元数 Euler 示性数。验证：$f_{\mathrm{Com}} = e^t - 1$，$f_{\mathrm{Lie}} = -\log(1 - t)$，$f_{\mathrm{Ass}} = t/(1-t)$，则 $f_{\mathrm{Lie}}(-f_{\mathrm{Com}}(t)) = -\log e^t = -t$，$f_{\mathrm{Ass}}(-f_{\mathrm{Ass}}(t)) = -t$。 $\blacksquare$

与定理 16.21 平行，Koszul 算畴的极小模型是 $\mathcal P_\infty = \Omega(\mathcal P^{\text{!`}})$：$\mathrm{Ass}_\infty$-代数即定义 16.8 的 $A_\infty$-代数，$\mathrm{Lie}_\infty$-代数即 $L_\infty$-代数，$\mathrm{Com}_\infty$-代数即 $C_\infty$-代数。有理同伦论有两种代数模型：Sullivan 的 CDGA 模型（交换一侧）与 Quillen 的 dg 李代数模型（李一侧），$\mathrm{Com}^! = \mathrm{Lie}$ 正是二者之间的关系：dg 李代数 $\mathfrak g$ 的 Chevalley–Eilenberg 上链 $C^*(\mathfrak g)$ 是一个 CDGA，在适当的有限型条件下 Quillen 模型经此构造给出 Sullivan 模型（卷五第 11 章）。

## 16.3 单纯交换环、余切复形与 André–Quillen 同调

本节环均为交换含幺环。

### 16.3.1 单纯对象与 Dold–Kan 对应

> [!NOTE] 定义 16.24（单纯对象）
> 单纯范畴 $\Delta$ 的对象为有序集 $[n] = \{0 < 1 < \cdots < n\}$，态射为保序映射。范畴 $\mathcal C$ 中的**单纯对象**（simplicial object）是函子 $X\colon \Delta^{\mathrm{op}} \to \mathcal C$，$X_n = X([n])$。它由面映射 $d_i\colon X_n \to X_{n-1}$（$0 \le i \le n$，由略去 $i$ 的单射诱导）与退化映射 $s_j\colon X_n \to X_{n+1}$（由重复 $j$ 的满射诱导）决定，满足单纯恒等式
>
> $$
> \begin{aligned}
>       d_id_j &= d_{j-1}d_i \ (i < j), & s_is_j &= s_{j+1}s_i \ (i \le j), \\
>       d_is_j &= s_{j-1}d_i \ (i < j), & d_is_j &= s_jd_{i-1} \ (i > j+1),
>     \end{aligned}
> $$
>
>   以及 $d_js_j = d_{j+1}s_j = \mathrm{id}$。${\mathbf{Set}}$ 中的单纯对象即单纯集（单纯集与拟范畴详见卷一第 18 章）；${\mathbf{CRing}}$ 中的单纯对象称为**单纯交换环**（simplicial commutative ring）；单纯 $A$-代数、单纯模类似定义。

> [!IMPORTANT] 定理 16.25（Dold–Kan 对应）
> 对单纯阿贝尔群 $X$，令 Moore 复形 $C(X)_n = X_n$，$\partial = \sum_{i=0}^n(-1)^id_i$；正规化复形 $N(X)_n = \bigcap_{i=1}^n\operatorname{ker} d_i$，微分为 $d_0$。则 $\partial^2 = 0$，包含 $N(X) \hookrightarrow C(X)$ 是链同伦等价，且 $N$ 是单纯阿贝尔群范畴到 ${\mathbf{Ch}}_{\ge 0}({\mathbf{Ab}})$ 的范畴等价，单纯同伦对应链同伦。记 $\pi_n(X) = H_n(N X)$。把阿贝尔群换成固定环 $R$ 上的模，同样成立。

**证明要点.** $\partial^2 = \sum_{i,j}(-1)^{i+j}d_id_j$；$(i, j)$（$i < j$）与 $(j-1, i)$ 的两项由 $d_id_j = d_{j-1}d_i$ 相等而符号相反，且 $(i, j) \mapsto (j-1, i)$ 是 $\{i < j\}$ 到 $\{i' \ge j'\}$ 的双射，故相消。$N(X)$ 对 $d_0$ 封闭：$i \ge 1$ 时 $d_id_0 = d_0d_{i+1}$。$C(X) = N(X) \oplus D(X)$，$D(X)$ 由退化元生成且零调。逆函子为 $\Gamma(K)_n = \bigoplus_{[n] \twoheadrightarrow [m]} K_m$，验证 $N\Gamma \cong \mathrm{id}$、$\Gamma N \cong \mathrm{id}$ 是组合计算，从略。 $\blacksquare$

若 $X$ 是单纯交换环，$\pi_0(X) = X_0/(d_0 - d_1)X_1$ 是环（$(d_0 - d_1)X_1 = d_0(\operatorname{ker} d_1)$ 是理想：$x \in \operatorname{ker} d_1$ 时 $s_0(p)x \in \operatorname{ker} d_1$ 且 $d_0(s_0(p)x) = pd_0x$），$\pi_*(X)$ 是分次交换的 $\pi_0(X)$-代数；$N(X)$ 借 Eilenberg–Zilber 洗牌积成为 CDGA。特征零时，单纯交换 ${\mathbb{Q}}$-代数与非负次 CDGA 的同伦论等价（Quillen），故 Koszul CDGA $K(\mathbf x)$ 可以看作单纯交换环中“导出商” $S/\!\!/(x_1, \dots, x_n)$ 的模型。

### 16.3.2 余切复形与 André–Quillen 同调

设 $A \to B$ 为环同态。$B$ 的**自由单纯分解**（free simplicial resolution）是单纯 $A$-代数 $P_\bullet$ 连同增广 $P_\bullet \to B$，使每个 $P_n$ 是 $A$ 上的多项式代数（变量可以无限多），且增广诱导 $\pi_0(P) \cong B$、$\pi_n(P) = 0$（$n \ge 1$）。由伴随 $A[-] \dashv$ 遗忘可得**标准分解**（standard resolution）$P_n = A[A[\cdots A[B]\cdots]]$（$n+1$ 层），面映射来自余单位，退化映射来自单位；遗忘到集合后，增广单纯集有额外退化，从而零调。任意两个这样的分解都通过增广与 $B$ 弱等价，所得余切复形在导出范畴中典范同构（证明从略）。

> [!NOTE] 定义 16.26（余切复形与 André–Quillen（上）同调）
> 取自由单纯分解 $P_\bullet \to B$，单纯 $B$-模 $\Omega_{P_\bullet/A} \otimes_{P_\bullet} B$ 的 Moore 复形（各项是自由 $B$-模；换成正规化复形只差链同伦等价，见定理 16.25）称为 $B$ 在 $A$ 上的**余切复形**（cotangent complex），记作 ${\mathbb{L}}_{B/A}$；它在同伦等价意义下不依赖分解的选取。对 $B$-模 $M$，**André–Quillen 同调与上同调**（André–Quillen homology and cohomology）定义为
>
> $$
> D_n(B/A; M) = H_n({\mathbb{L}}_{B/A} \otimes_B M), \quad D^n(B/A; M) = H^n(\operatorname{Hom}_B({\mathbb{L}}_{B/A}, M)).
> $$

> [!IMPORTANT] 命题 16.27（$H_0$ 是 Kähler 微分）
> $H_0({\mathbb{L}}_{B/A}) \cong \Omega_{B/A}$，$D^0(B/A; M) = \operatorname{Der}_A(B, M)$。

**证明.** $H_0$ 是 $(d_0 - d_1)\colon \Omega_{P_1/A} \otimes B \to \Omega_{P_0/A} \otimes B$ 的余核。对 $B$-模 $M$，$\operatorname{Hom}_B(H_0, M)$ 是满足 $Dd_0 = Dd_1$ 的导子 $D \in \operatorname{Der}_A(P_0, M)$ 之集（第 12.2 节的泛性质）。$B = P_0/I$，$I = (d_0 - d_1)P_1$，而 $D$ 在 $I$ 上为零当且仅当 $Dd_0 = Dd_1$，这又等价于 $D$ 下降为 $B$ 上的导子。故 $\operatorname{Hom}_B(H_0, M) \cong \operatorname{Der}_A(B, M) \cong \operatorname{Hom}_B(\Omega_{B/A}, M)$，由米田引理 $H_0 \cong \Omega_{B/A}$。${\mathbb{L}}_{B/A}$ 由自由模构成，$D^0 = \operatorname{Hom}_B(H_0, M)$。 $\blacksquare$

> [!IMPORTANT] 定理 16.28（余切复形的基本性质）
> 1. 若 $B = A[x_s : s \in \Sigma]$ 是多项式代数，则 ${\mathbb{L}}_{B/A} \simeq \Omega_{B/A}[0]$，以 $dx_s$ 为基。
> 2. （传递性）对 $A \to B \to C$ 有正合三角 ${\mathbb{L}}_{B/A} \otimes_B C \to {\mathbb{L}}_{C/A} \to {\mathbb{L}}_{C/B} \to ({\mathbb{L}}_{B/A} \otimes_B C)[1]$，从而对 $C$-模 $M$ 有长正合列
>
> $$
> \begin{aligned}
>         \cdots &\to D_1(C/A; M) \to D_1(C/B; M) \to \Omega_{B/A} \otimes_B M \\
>         &\to \Omega_{C/A} \otimes_C M \to \Omega_{C/B} \otimes_C M \to 0.
>       \end{aligned}
> $$
> 3. （基变换）若 $\operatorname{Tor}^A_i(B, A') = 0$（$i \ge 1$，例如 $A \to A'$ 平坦），$B' = B \otimes_A A'$，则 ${\mathbb{L}}_{B'/A'} \simeq {\mathbb{L}}_{B/A} \otimes_B B'$。
> 4. （截断）若 $B = P/I$，$P$ 为 $A$ 上多项式代数，则 $\tau_{\le 1}{\mathbb{L}}_{B/A}$ 拟同构于两项复形 $I/I^2 \xrightarrow{\ \bar f \mapsto df\ } \Omega_{P/A} \otimes_P B$（**朴素余切复形**，naive cotangent complex；$I/I^2$ 在一次）。
> 5. （商）若 $I$ 由正则序列 $f_1, \dots, f_c$ 生成，则 ${\mathbb{L}}_{(A/I)/A} \simeq (I/I^2)[1]$，$I/I^2$ 是以诸 $\bar f_i$ 为基的自由模。

**证明要点.** (1) 常值单纯代数 $B$ 本身是自由分解。(2) 取 $B$ 在 $A$ 上的自由分解 $P$，再取 $C$ 在 $P$ 上逐次为多项式代数的分解 $Q$；每一层 $0 \to \Omega_{P_n/A} \otimes Q_n \to \Omega_{Q_n/A} \to \Omega_{Q_n/P_n} \to 0$ 是可裂正合列，张量 $C$ 后仍正合，取同调即可。(3) $P \otimes_A A'$ 是 $B'$ 的自由分解，Tor 独立性保证它仍零调。(4) 用 (2) 比较 $A \to P \to B$，并在低次直接计算标准分解。(5) 对 $c = 1$：$A/(f) = A \otimes_{{\mathbb{Z}}[t]} {\mathbb{Z}}$（$t \mapsto f$，$t \mapsto 0$），$f$ 正则使 $\operatorname{Tor}^{{\mathbb{Z}}[t]}_i(A, {\mathbb{Z}}) = 0$（$i \ge 1$），由 (3) 归结为 ${\mathbb{L}}_{{\mathbb{Z}}/{\mathbb{Z}}[t]}$；对 ${\mathbb{Z}} \to {\mathbb{Z}}[t] \to {\mathbb{Z}}$ 用 (2) 与 ${\mathbb{L}}_{{\mathbb{Z}}/{\mathbb{Z}}} = 0$ 得 ${\mathbb{L}}_{{\mathbb{Z}}/{\mathbb{Z}}[t]} \simeq ({\mathbb{Z}}\,dt)[1]$，$dt$ 对应 $t \bmod t^2$。$c > 1$ 时用 ${\mathbb{Z}}[t_1, \dots, t_c]$ 同理。 $\blacksquare$

> [!IMPORTANT] 推论 16.29（完全交与光滑代数）
> 设 $P = A[x_1, \dots, x_N]$，$f_1, \dots, f_c \in P$ 是正则序列，$B = P/(f_1, \dots, f_c)$。则
>
> $$
> {\mathbb{L}}_{B/A} \simeq \Bigl[\, \textstyle\bigoplus_{i=1}^c Be_i \xrightarrow{\ J\ } \bigoplus_{j=1}^N B\,dx_j \,\Bigr], \quad e_i \mapsto \textstyle\sum_j \frac{\partial f_i}{\partial x_j}dx_j,
> $$
>
>   两项分别在一次与零次。若 Jacobi 矩阵 $J$ 的 $c$ 阶子式生成 $B$ 的单位理想，则 $J$ 是可裂单射，${\mathbb{L}}_{B/A} \simeq \Omega_{B/A}[0]$，$\Omega_{B/A}$ 是秩 $N - c$ 的投射模。

**证明.** 对 $A \to P \to B$ 用定理 16.28(2)：${\mathbb{L}}_{P/A} \otimes B = \bigoplus B\,dx_j$ 在零次，${\mathbb{L}}_{B/P} \simeq (I/I^2)[1]$ 由 (5)，故 ${\mathbb{L}}_{B/A}$ 是连接映射 $I/I^2 \to \Omega_{P/A} \otimes B$ 的映射锥，由 (4) 该映射为 $\bar f \mapsto df$。若某个 $c$ 阶子式 $g$ 可逆，在 $B_g$ 上 $J$ 有左逆；诸 $D(g)$ 覆盖 $\operatorname{Spec} B$，故 $J$ 单且余核 $\Omega_{B/A}$ 局部自由，从而投射，序列分裂。 $\blacksquare$

反过来（证明从略）：对有限表现的 $A \to B$，$B$ 光滑当且仅当 ${\mathbb{L}}_{B/A}$ 拟同构于零次的有限投射模，平展当且仅当 ${\mathbb{L}}_{B/A} \simeq 0$；Avramov 证明（Quillen 的猜想），对 Noether 环之间本质有限型的同态 $A\to B$，若 $B$ 作为 $A$-模有有限平坦维数，则 ${\mathbb{L}}_{B/A}$ 在 $B$ 上具有有限平坦维数当且仅当该同态是局部完全交。余切复形因而把同态按“光滑 $\subset$ 局部完全交 $\subset$ 一般”分层。

#### 例 16.30（算术与几何中的余切复形）

  (a) ${\mathbb{Z}} \to {\mathbb{F}}_p$：${\mathbb{L}} \simeq (p{\mathbb{Z}}/p^2{\mathbb{Z}})[1] \cong {\mathbb{F}}_p[1]$，$D_0 = \Omega_{{\mathbb{F}}_p/{\mathbb{Z}}} = 0$ 而 $D_1({\mathbb{F}}_p/{\mathbb{Z}}; {\mathbb{F}}_p) = {\mathbb{F}}_p$。
  (b) ${\mathbb{Z}} \to {\mathbb{Z}}[i] = {\mathbb{Z}}[x]/(x^2 + 1)$：${\mathbb{L}} \simeq [{\mathbb{Z}}[i] \xrightarrow{2i} {\mathbb{Z}}[i]\,dx]$，映射单，故 ${\mathbb{L}} \simeq \Omega_{{\mathbb{Z}}[i]/{\mathbb{Z}}}[0] = ({\mathbb{Z}}[i]/2{\mathbb{Z}}[i])[0]$，支撑在分歧素理想 $(1+i)$ 上；在 ${\mathbb{Z}}[\tfrac12]$ 上 $2i$ 可逆，${\mathbb{L}} = 0$，即平展。同理 ${\mathbb{L}}_{{\mathbb{Q}}(\sqrt d)/{\mathbb{Q}}} = 0$。
  (c) $K = {\mathbb{F}}_p(s) \to F = K[x]/(x^p - s)$：$d(x^p - s) = px^{p-1}dx = 0$，${\mathbb{L}} \simeq F[1] \oplus F[0]$，$D_0$ 与 $D_1$ 都非零；不可分扩张不是平展的。
  (d) 尖点 $B = k[x,y]/(y^2 - x^3)$（$\operatorname{char} k \ne 2, 3$）：$e \mapsto -3x^2dx + 2y\,dy$ 在整环 $B$ 上单，故 ${\mathbb{L}} \simeq \Omega_{B/k}[0]$，但 $\Omega_{B/k}$ 在原点的纤维是二维的，不投射，$B$ 不光滑。

> [!WARNING] 只看 $\Omega$ 不足以判断光滑或平展
> 对有限表现的同态，$\Omega_{B/A} = 0$ 只说明 $A \to B$ 非分歧。例 16.30(a) 中 $\Omega_{{\mathbb{F}}_p/{\mathbb{Z}}} = 0$，但 ${\mathbb{F}}_p$ 不是 ${\mathbb{Z}}$ 的平展代数（不平坦），障碍是 $D_1 = I/I^2 \ne 0$；(d) 中 $D_1 = 0$ 而 $\Omega$ 不投射；(c) 中 $\Omega$ 是自由模，但 $D_1 \ne 0$。光滑性要求整个 ${\mathbb{L}}_{B/A}$ 集中在零次且投射，这是两个独立的条件：$H_1({\mathbb{L}}) = \operatorname{ker}(I/I^2 \to \Omega_{P/A} \otimes_P B)$ 记录微分为零的方程（(a) 中的 $p$、(c) 中的 $x^p - s$），$\Omega$ 的投射性度量切空间维数是否跳跃。

### 16.3.3 平方零扩张与形变理论

> [!NOTE] 定义 16.31（平方零扩张）
> 设 $A \to B$ 为环同态，$M$ 为 $B$-模。$B$ 被 $M$ 的 $A$-代数**平方零扩张**（square-zero extension）是 $A$-代数满同态 $E \to B$，其核 $J$ 满足 $J^2 = 0$，并给定 $B$-模同构 $J \cong M$（$J$ 经 $E \to B$ 自然是 $B$-模）。同构类之集记作 $\operatorname{Exal}_A(B, M)$；平凡扩张 $B \oplus M$（$M^2 = 0$）是其中的零元，其 $A$-代数截面恰与 $\operatorname{Der}_A(B, M)$ 一一对应。

> [!IMPORTANT] 定理 16.32（$D^1$ 分类平方零扩张）
> 设 $B = P/I$，$P$ 为 $A$ 上多项式代数。则
>
> $$
> \operatorname{Exal}_A(B, M) \cong \operatorname{coker}\bigl(\operatorname{Der}_A(P, M) \to \operatorname{Hom}_B(I/I^2, M)\bigr) \cong D^1(B/A; M),
> $$
>
>   第一个映射为 $D \mapsto D|_I$。

**证明.** 给定 $\varphi \in \operatorname{Hom}_B(I/I^2, M)$，把平方零扩张 $0 \to I/I^2 \to P/I^2 \to B \to 0$ 沿 $\varphi$ 推出：$E_\varphi = (P/I^2 \oplus M)/\{(\bar\imath, -\varphi(\bar\imath)) : i \in I\}$。反之，给定扩张 $E \to B$，因 $P$ 是多项式代数，$P \to B$ 可提升为 $A$-代数同态 $\sigma\colon P \to E$；$\sigma(I) \subseteq M$、$\sigma(I^2) \subseteq M^2 = 0$，得 $B$-线性映射 $\varphi = \sigma|_I\colon I/I^2 \to M$，且 $(\bar p, m) \mapsto \sigma(p) + m$ 给出扩张同构 $E_\varphi \cong E$。两个提升之差 $\sigma - \sigma'$ 是 $A$-导子 $P \to M$，相应的 $\varphi - \varphi'$ 是其限制；反之 $\varphi' = \varphi + D|_I$ 时 $\sigma + D$ 是另一提升。这证明了第一个同构。对第二个：由定理 16.28(4)，到 $M[1]$ 的映射只看 $\tau_{\le 1}{\mathbb{L}}_{B/A} \simeq [N_1 \to N_0]$，其中 $N_1 = I/I^2$，$N_0 = \Omega_{P/A} \otimes_P B$ 是自由模；正合三角 $N_0 \to [N_1 \to N_0] \to N_1[1]$ 与 $\operatorname{Ext}^1_B(N_0, M) = 0$ 给出 $\operatorname{Ext}^1_B({\mathbb{L}}_{B/A}, M) = \operatorname{coker}(\operatorname{Hom}_B(N_0, M) \to \operatorname{Hom}_B(N_1, M))$，而 $\operatorname{Hom}_B(N_0, M) = \operatorname{Der}_A(P, M)$，所给映射正是限制 $D \mapsto D|_I$。 $\blacksquare$

> [!IMPORTANT] 命题 16.33（一阶形变）
> 设 $k$ 为域，$B$ 为交换 $k$-代数，$k[\varepsilon]$ 记对偶数环 $k[t]/(t^2)$（$\varepsilon$ 为 $t$ 的像）。$B$ 的**一阶形变**（first-order deformation）是平坦的 $k[\varepsilon]$-代数 $B_\varepsilon$ 连同 $B_\varepsilon \otimes_{k[\varepsilon]} k \cong B$。一阶形变的同构类与 $T^1(B) = D^1(B/k; B) = \operatorname{Exal}_k(B, B)$ 一一对应。

**证明.** $k[\varepsilon]$ 唯一的非零真理想是 $(\varepsilon) \cong k$。由平坦性的理想判据（第 5.2 节），$k[\varepsilon]$-模 $N$ 平坦当且仅当 $(\varepsilon) \otimes N = N/\varepsilon N \to N$，$\bar n \mapsto \varepsilon n$ 是单射，即 $\operatorname{ker}(\varepsilon|_N) = \varepsilon N$。若 $B_\varepsilon$ 平坦，则 $0 \to \varepsilon B_\varepsilon \to B_\varepsilon \to B \to 0$ 中 $\varepsilon B_\varepsilon \cong B_\varepsilon/\operatorname{ker}\varepsilon = B_\varepsilon/\varepsilon B_\varepsilon = B$，这是 $B$ 被 $B$ 的平方零扩张。反之，给定扩张 $0 \to B \xrightarrow{\iota} E \xrightarrow{\pi} B \to 0$，令 $\varepsilon = \iota(1)$，则 $\varepsilon^2 = 0$ 且 $\varepsilon e = \iota\pi(e)$，$E$ 是 $k[\varepsilon]$-代数；$\varepsilon E = \iota(B) = \operatorname{ker}\pi = \operatorname{ker}(\varepsilon|_E)$，故 $E$ 平坦，$E/\varepsilon E = B$。两个构造互逆且保持同构。 $\blacksquare$

#### 例 16.34（超曲面的 Tjurina 代数）

  设 $P = k[x_1, \dots, x_n]$，$0 \ne f \in P$，$B = P/(f)$。$I/I^2 = B\bar f$ 自由，$\operatorname{Der}_k(P, B) = B^n$，限制映射为 $(g_j) \mapsto \sum_j g_j\,\partial f/\partial x_j$。由定理 16.32，$T^1(B) \cong k[x_1, \dots, x_n]/(f, \partial_1 f, \dots, \partial_n f)$，类 $[g]$ 对应形变 $k[\varepsilon][x]/(f - \varepsilon g)$（在 $E_\varphi$ 中 $f = \varphi(\bar f) = \varepsilon g$）。尖点 $y^2 = x^3$（$\operatorname{char} k \ne 2, 3$）：$T^1 = k[x,y]/(x^2, y)$，基为 $1, x$，对应 $y^2 = x^3 + \varepsilon(ax + b)$；结点 $xy = 0$：$T^1 = k$，对应 $xy = \varepsilon$；若 $(f, \partial_1f, \dots, \partial_nf) = (1) $（光滑超曲面），则 $T^1 = 0$。

> **注 16.35（障碍与 Hochschild 上同调）**：
  一阶以上的提升由 $T^2(B) = D^2(B/k; B)$ 控制：对 Artin 局部 $k$-代数的小扩张 $0 \to J \to \Lambda' \to \Lambda \to 0$（${\mathfrak{m}}_{\Lambda'}J = 0$）与平坦形变 $B_\Lambda$，存在障碍类 $\mathrm{ob} \in T^2(B) \otimes_k J$，它为零当且仅当 $B_\Lambda$ 可提升为 $\Lambda'$ 上的平坦形变，且提升存在时，其同构类构成 $T^1(B) \otimes_k J$ 的主齐性空间（证明从略）。推论 16.29 中完全交 $B$ 的 ${\mathbb{L}}_{B/k}$ 拟同构于两项都是有限自由模的复形 $[N_1 \to N_0]$（一般的局部完全交在局部上如此），由正合三角 $N_0 \to {\mathbb{L}} \to N_1[1]$ 与 $\operatorname{Ext}^2_B(N_0, M) = 0$ 得 $\operatorname{Ext}^2_B({\mathbb{L}}, M)$ 是 $\operatorname{Ext}^1_B(N_1, M) = 0$ 的商，故 $T^2(B) = 0$，形变无障碍。与第 6.2 节比较：$\mathit{HH}^2(B)$ 分类 $B$ 作为结合代数的无穷小形变，其中乘法保持交换的那些由对称 $2$-上循环给出；$\operatorname{char} k = 0$ 时 Hochschild 上同调有 Hodge 分解，第一个分量（Harrison 上同调）满足 $\operatorname{Harr}^{n+1}(B, M) \cong D^n(B/k; M)$。光滑 $B$ 的 $T^1 = 0$ 而 $\mathit{HH}^2(B) \cong \bigwedge^2_B\operatorname{Der}_k(B)$（HKR 定理），所以 $k[x, y]$ 到 Weyl 代数的形变（第 6.2 节）必然是非交换的。

### 16.3.4 导出代数几何鸟瞰

在经典概形理论（第 11 章）中，两个闭子概形沿非横向位置相交时，纤维积的坐标环 $B \otimes_A C$ 会丢失高阶 $\operatorname{Tor}$ 信息；在形变理论中，经典基变换常需 $\operatorname{Tor}$-独立等假设（定理 16.28(3)），且一阶切空间与二阶障碍被迫分离处理。**导出代数几何**（derived algebraic geometry，DAG）以本节的单纯交换环取代普通交换环，使上述所有导出结构成为几何空间本身的内在部分。

> [!NOTE] 定义 16.36（导出仿射概形与导出概形）
> 设 $A_\bullet$ 为单纯交换环（在 ${\mathbb{Q}}$ 上可等价地用非负同调次 CDGA 建模）。其**导出仿射概形**（derived affine scheme）$X = \operatorname{Spec}(A_\bullet)$ 定义为底拓扑空间 $|X| \coloneqq \operatorname{Spec}(\pi_0(A_\bullet))$ 配以取值于单纯交换环（的 $\infty$-范畴，见卷一第 18 章）的结构层 ${\mathcal{O}}_X$，使其在主开集 $D(f)$（$f \in \pi_0(A_\bullet)$）上的截面为同伦局部化 $(A_\bullet)_f$，满足 $\pi_i((A_\bullet)_f) \cong \pi_i(A_\bullet)_f$。一般地，拓扑空间配单纯交换环层 $(X, {\mathcal{O}}_X)$ 若局部同构于导出仿射概形，且每个同伦层 $\pi_i({\mathcal{O}}_X)$ 都是底经典概形 $t_0(X) \coloneqq (|X|, \pi_0({\mathcal{O}}_X))$（称为**经典截断**，classical truncation）上的准凝聚模层，则称 $X$ 为**导出概形**（derived scheme）。

普通概形恰对应 $\pi_i({\mathcal{O}}_X) = 0$（$i \ge 1$）的离散情形。在导出概形范畴中，仿射情形的纤维积由单纯交换环的同伦推出（导出张量积）给出：对仿射态射 $\operatorname{Spec}(B_\bullet) \to \operatorname{Spec}(A_\bullet) \leftarrow \operatorname{Spec}(C_\bullet)$，其**导出纤维积**（derived fiber product）为

$$
\begin{aligned}
    \operatorname{Spec}(B_\bullet) &\times^{\mathbf{L}}_{\operatorname{Spec}(A_\bullet)} \operatorname{Spec}(C_\bullet) \\
    &\coloneqq \operatorname{Spec}\bigl(B_\bullet \otimes^{\mathbf{L}}_{A_\bullet} C_\bullet\bigr),
  \end{aligned}
$$

其结构层同伦群满足 $\pi_i\bigl(B_\bullet \otimes^{\mathbf{L}}_{A_\bullet} C_\bullet\bigr) \cong \operatorname{Tor}_i^{A_\bullet}(B_\bullet, C_\bullet)$。当两个闭子概形 $Y, Z \subseteq X$ 发生非横向相交时，经典纤维积往往丢失高阶相交信息：例如在 ${\mathbb{A}}^2_k$ 中直线 $V(x)$ 与自身的超额自交里，经典纤维积仅得 $\operatorname{Spec} k[y]$，而导出纤维积 $V(x) \times^{\mathbf{L}}_{{\mathbb{A}}^2_k} V(x)$ 的结构环作为链复形可由 Koszul CDGA $K(x; k[y]) = k[y][e]/(e^2)$（$|e| = 1, de = 0$）计算，其非零 $\pi_1 \cong k[y]$ 精确记录了超额相交。另一方面，若 $X$ 在闭点 $P$ 处正则，且 $P$ 是 $Y \cap Z$ 的孤立点使 ${\mathcal{O}}_{Y,P} \otimes_{{\mathcal{O}}_{X,P}} {\mathcal{O}}_{Z,P}$ 具有有限长度，则各高阶 $\operatorname{Tor}$ 模皆有限长度且高于 $\dim{\mathcal{O}}_{X,P}$ 次为零，此时导出纤维积结构层同伦群的交错长度和 $\sum_{i \ge 0} (-1)^i \ell\bigl(\operatorname{Tor}_i^{{\mathcal{O}}_{X,P}}({\mathcal{O}}_{Y,P}, {\mathcal{O}}_{Z,P})\bigr)$ 正是 **Serre 相交重数公式**。

余切复形（定义 16.26）同样无条件地粘合为任意导出概形态射 $f \colon X \to Y$ 的**相对余切复形** ${\mathbb{L}}_{X/Y} \in \mathrm{QCoh}(X)$，且对*任意*导出基变换 $Y' \to Y$ 自动满足 ${\mathbb{L}}_{X'/Y'} \simeq g^*{\mathbb{L}}_{X/Y}$（无需平坦或 $\operatorname{Tor}$-独立性假设），传递正合三角也整体成立。此外，导出概形与导出 Artin 叠（卷一第 16–18 章）将模空间（第 12.3 节）的无穷小形变 $T^1$ 与障碍空间 $T^2$ 统一编码进余切复形的导出对偶中：光滑与局部完全交模空间自然升级为**准光滑**（quasi-smooth，在域上局部有限表现，且 ${\mathbb{L}}_X$ 是 $\operatorname{Tor}$-振幅在同调次数 $[0,1]$ 内的完美复形）导出概形，在域上拟射影的情形，其结构层在经典截断 $t_0(X)$ 的凝聚层 Grothendieck 群 $G_0(t_0(X))$ 中的类给出**虚结构层** $[{\mathcal{O}}_X^{\mathrm{vir}}] = \sum_{i \ge 0}(-1)^i[\pi_i({\mathcal{O}}_X)]$，亦即 $K$-理论虚拟基本类；该类经 Riemann–Roch 同态 $\tau([{\mathcal{O}}_X^{\mathrm{vir}}]) = \operatorname{td}(T_X^{\mathrm{vir}}) \cap [X]^{\mathrm{vir}}$ 扣除虚切丛的 Todd 类后，方给出 Chow 群 $A_{\mathrm{vdim}}(t_0(X))_{\mathbb{Q}}$ 中通常的 Behrend–Fantechi 虚拟基本类 $[X]^{\mathrm{vir}}$。

## 16.4 形式化与符号计算

### 16.4.1 SymPy：Hilbert 级数与 Koszul 复形的维数计数

——

#### SymPy：二次对偶、Hilbert 级数关系与 Koszul 同调

脚本对给定的二次资料 $(V, R)$ 在张量空间中做精确线性代数：用 $R$ 生成的理想求 $\dim A^{(m)}$；求 $R^\perp$ 并用它求 $A^{\text{!`}(m)} = \bigcap V^{\otimes i}RV^{\otimes j}$（即以 $R^\perp$ 为关系的线性条件的解空间）；检验 $H_A(t)H_{A^!}(-t)$ 的系数；再对每个总权 $N \le 4$ 计算 Koszul 复形 $A^{\text{!`}(m)} \otimes A^{(N-m)}$ 的同调维数。记 $I^{(n)} = \sum_{i+2+j=n}V^{\otimes i}RV^{\otimes j}$，微分 $d\colon K_m \to K_{m-1}$ 的秩在 $V^{\otimes N}$ 模去 $V^{\otimes(m-1)} \otimes I^{(N-m+1)}$ 的商中计算：$A^{\text{!`}(m)} \otimes V^{\otimes(N-m)}$ 在其中的像就是 $d$ 的像。三组资料依次是 ${\mathbb{Q}}[x,y,z] = \operatorname{Sym}({\mathbb{Q}}^3)$、$q = 2$ 的量子平面与第 16.2.2 小节误区 (1) 中的 ${\mathbb{Q}}\langle x, y\rangle/(x^2, xy + y^2)$。

```python
from itertools import product
from sympy import QQ, Rational
from sympy.polys.matrices import DomainMatrix

q = lambda c: QQ.from_sympy(Rational(c))

def rank(rows, n):
    # 有理数域上一组行向量张成空间的维数
    return DomainMatrix(rows, (len(rows), n), QQ).rank() if rows else 0

def kernel(rows, n):
    # 满足全部线性条件的向量构成的子空间的一组基
    if not rows:
        return [[q(int(i == j)) for j in range(n)] for i in range(n)]
    N = DomainMatrix(rows, (len(rows), n), QQ).nullspace().to_Matrix()
    return [[q(N[i, j]) for j in range(n)] for i in range(N.rows)]

def ideal(n, rels, m, start=0):
    # 理想 (R) 在 m 重张量中的生成向量，只取关系起点位置不小于 start 的部分
    pos = {w: k for k, w in enumerate(product(range(n), repeat=m))}
    out = []
    for i in range(start, m - 1):
        for u in product(range(n), repeat=i):
            for v in product(range(n), repeat=m - 2 - i):
                for r in rels:
                    row = [q(0)] * n ** m
                    for (a, b), c in r.items():
                        row[pos[u + (a, b) + v]] += q(c)
                    out.append(row)
    return out

def report(name, n, rels, W):
    gram = [[q(r.get((a, b), 0)) for a in range(n) for b in range(n)] for r in rels]
    dual = [{(j // n, j % n): QQ.to_sympy(c) for j, c in enumerate(v) if c} for v in kernel(gram, n * n)]
    dA = [n ** m - rank(ideal(n, rels, m), n ** m) for m in range(W + 1)]
    C = [kernel(ideal(n, dual, m), n ** m) for m in range(W + 1)]
    dB = [len(c) for c in C]
    hs = [sum((-1) ** (w - k) * dA[k] * dB[w - k] for k in range(w + 1)) for w in range(W + 1)]
    print(name, "| dim A:", dA, "| dim A!:", dB, "| H_A(t)H_A!(-t):", hs)
    for N in range(1, W + 1):
        r = [0] * (N + 2)
        for m in range(1, N + 1):
            low, s = ideal(n, rels, N, start=m - 1), n ** (N - m)
            img = [[c[k // s] if k % s == j else q(0) for k in range(n ** N)] for c in C[m] for j in range(s)]
            r[m] = rank(img + low, n ** N) - rank(low, n ** N)
        print("   weight", N, "Koszul homology H_0..H_N:", [dB[m] * dA[N - m] - r[m] - r[m + 1] for m in range(N + 1)])

report("Q[x,y,z]", 3, [{(0, 1): 1, (1, 0): -1}, {(0, 2): 1, (2, 0): -1}, {(1, 2): 1, (2, 1): -1}], 4)
report("quantum plane q=2", 2, [{(1, 0): 1, (0, 1): -2}], 4)
report("Q<x,y>/(x^2, xy+y^2)", 2, [{(0, 0): 1}, {(0, 1): 1, (1, 1): 1}], 4)
```

  **运行结果**：对 ${\mathbb{Q}}[x,y,z]$，脚本输出 `dim A: [1, 3, 6, 10, 15]`、`dim A!: [1, 3, 3, 1, 0]`、`H_A(t)H_A!(-t): [1, 0, 0, 0, 0]`，权 $1$ 到 $4$ 的 Koszul 同调全为零列表（如权 $4$ 为 `[0, 0, 0, 0, 0]`）。对量子平面，输出 `dim A: [1, 2, 3, 4, 5]`、`dim A!: [1, 2, 1, 0, 0]`、系数列表 `[1, 0, 0, 0, 0]`，各权 Koszul 同调全为零。对 ${\mathbb{Q}}\langle x,y\rangle/(x^2, xy+y^2)$，输出 `dim A: [1, 2, 2, 1, 0]`、`dim A!: [1, 2, 2, 1, 1]`、系数列表 `[1, 0, 0, 0, 1]`；权 $1$ 到 $3$ 的 Koszul 同调为零，权 $4$ 为 `[0, 0, 1, 0, 0]`。

  **解读**：前两组数据与命题 16.14、命题 16.17 一致：$\dim\operatorname{Sym}^m({\mathbb{Q}}^3) = \binom{m+2}{2}$、$\dim\bigwedge^m = \binom 3m$，量子平面与其对偶分别有 Hilbert 级数 $(1-t)^{-2}$ 与 $(1+t)^2$，Koszul 复形在所算范围内零调，与定理 16.16 相符。第三组复现了误区 (1) 中的计算：级数关系在 $t^4$ 处失效，Koszul 复形在权 $4$、同调次数 $2$ 处有一维同调，$A$ 不是 Koszul 代数。这里的“零调”只覆盖权 $\le 4$；对 $\operatorname{Sym}$ 与量子平面的一般结论由命题 16.17 的证明给出。

——

### 16.4.2 Lean 4：分次复形与 $d \circ d = 0$

——

#### Lean 4：用核心语言描述分次复形并验证 $d \circ d = 0$

下面的代码只用 Lean 4 核心语言，不依赖外部库。结构 `ChainCx` 把非负次分次复形记为“各次自由 ${\mathbb{Z}}$-模的秩”与“各次微分的整数矩阵”；`shapeOk` 检查矩阵形状与秩相符，`ddZero` 检查相邻微分的矩阵乘积为零。实例 `koszulW2` 是 ${\mathbb{Q}}[x,y,z]$ 的 Koszul 复形（命题 16.17）的权 $2$ 部分 $0 \to \bigwedge^2V \to V \otimes S^{(1)} \to S^{(2)} \to 0$：第 $1$ 项基为 $e_1x, e_1y, e_1z, e_2x, \dots, e_3z$，第 $2$ 项基为 $e_1e_2, e_1e_3, e_2e_3$，第 $0$ 项基为 $x^2, xy, xz, y^2, yz, z^2$，$d(e_ae_b) = e_b x_a - e_a x_b$。两个定理用 `decide` 让 Lean 对这些有限数据求值。最后一部分在算术宇宙中对 ${\mathbb{Z}}$ 中元素 $2, 3$ 的 Koszul 复形 $0 \to {\mathbb{Z}} \to {\mathbb{Z}}^2 \to {\mathbb{Z}} \to 0$ 逐点陈述 $d_1 d_2 = 0$：目标按定义展开（`show` 改写为定义上相等的形式）后是线性整数等式 $2 \cdot (-(3s)) + 3 \cdot (2s) = 0$，交给 `omega`。

```lean
namespace DGMirror

-- 分次复形的有限数据：第 n 项是秩为 rank n 的自由 Z 模
-- d n 是从第 n 项到第 n-1 项的整数矩阵，按行列出
structure ChainCx where
  rank : Nat -> Nat
  d : Nat -> List (List Int)

-- 两个整数向量的内积
def dot : List Int -> List Int -> Int
  | a :: s, b :: t => a * b + dot s t
  | _, _ => 0

-- 向量的第 j 个分量，越界时按 0 处理
def entry : List Int -> Nat -> Int
  | [], _ => 0
  | a :: _, 0 => a
  | _ :: s, j + 1 => entry s j

-- 矩阵乘积 M B，其中 B 有 k 列
def mul (M B : List (List Int)) (k : Nat) : List (List Int) :=
  M.map (fun row => (List.range k).map (fun j => dot row (B.map (fun r => entry r j))))

def isZero (M : List (List Int)) : Bool :=
  M.all (fun row => row.all (fun a => a == 0))

-- 形状：d (i+1) 有 rank i 行，每行 rank (i+1) 个元素
def ChainCx.shapeOk (K : ChainCx) (N : Nat) : Bool :=
  (List.range N).all (fun i =>
    (K.d (i + 1)).length == K.rank i &&
      (K.d (i + 1)).all (fun row => row.length == K.rank (i + 1)))

-- 复形条件：d (i+1) 与 d (i+2) 的复合是零矩阵
def ChainCx.ddZero (K : ChainCx) (N : Nat) : Bool :=
  (List.range N).all (fun i =>
    isZero (mul (K.d (i + 1)) (K.d (i + 2)) (K.rank (i + 2))))

-- Q[x,y,z] 上 Koszul 复形的权 2 部分，三项的秩依次为 6, 9, 3
def koszulW2 : ChainCx where
  rank := fun n => match n with
    | 0 => 6
    | 1 => 9
    | 2 => 3
    | _ => 0
  d := fun n => match n with
    | 1 => [[1, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 1, 0, 1, 0, 0, 0, 0, 0],
            [0, 0, 1, 0, 0, 0, 1, 0, 0],
            [0, 0, 0, 0, 1, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 1, 0, 1, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 1]]
    | 2 => [[0, 0, 0], [-1, 0, 0], [0, -1, 0],
            [1, 0, 0], [0, 0, 0], [0, 0, -1],
            [0, 1, 0], [0, 0, 1], [0, 0, 0]]
    | _ => []

theorem koszulW2_shape : koszulW2.shapeOk 2 = true := by decide
theorem koszulW2_dd : koszulW2.ddZero 2 = true := by decide

-- 算术宇宙：Z 中元素 2 与 3 的 Koszul 复形，逐点验证复合为零
def k1 (u v : Int) : Int := 2 * u + 3 * v
def k2 (s : Int) : Prod Int Int := (-(3 * s), 2 * s)

theorem k1_k2 (s : Int) : k1 (k2 s).1 (k2 s).2 = 0 := by
  show 2 * (-(3 * s)) + 3 * (2 * s) = 0
  omega

end DGMirror
```

  **说明**：`koszulW2_dd` 陈述 $6 \times 9$ 矩阵 $d_1$ 与 $9 \times 3$ 矩阵 $d_2$ 的乘积为零；例如 $d_2(e_1e_2) = e_2x - e_1y$ 在 $d_1$ 下映为 $xy - xy = 0$。这两个矩阵的秩分别为 $6$ 与 $3$：$d_1$ 满（$6 = \dim K_0$），$d_2$ 单（$3 = \dim K_2$），且 $6 + 3 = 9 = \dim K_1$，故该权分量正合，与 SymPy 脚本在权 $2$ 输出的零列表一致（秩的结论不在 Lean 代码中陈述）。`k1_k2` 对一切整数 $s$ 成立，是第 10.1 节中 $d_1d_2 = 0$ 在 ${\mathbb{Z}}$ 上的最小实例。

——

> [!NOTE] 分类不变量账本与跨章联系：拟同构、Koszul 对偶与余切复形
> - **DGA 的拟同构分类**：域上 DGA 在拟同构串意义下由极小 $A_\infty$-代数 $(H_*A, m_2, m_3, \dots)$ 在 $A_\infty$-同构下完全决定（定理 16.9）；$H_*A$ 只是一阶信息，非平凡的 Massey 积（命题 16.11）是形式性的障碍。有限型单连通有理空间的有理同伦型由极小 Sullivan 模型完全分类（卷五第 11 章）。
> - **导出张量积**：任何 dg 模都有半自由分解，K-投射/K-平坦对象上的普通函子计算导出函子；$\operatorname{Tor}^A_*(k,k) = H_*(BA)$。导出范畴与模型范畴的一般理论见卷一第 17 章，模上的 $\operatorname{Tor}$、$\operatorname{Ext}$ 见第 5.3 节。
> - **Koszul 对偶**：二次代数 $A$ 是 Koszul 的，当且仅当 $\operatorname{Tor}^A(k,k)$ 集中在对角线，此时 $\operatorname{Ext}_A(k,k) = A^!$、$\Omega(A^{\text{!`}})$ 是极小模型，且 $H_A(t)H_{A^!}(-t) = 1$（必要不充分）。$\operatorname{Sym} V \leftrightarrow \bigwedge V^*$ 回到第 10.1 节的 Koszul 复形；$\mathrm{Com}^! = \mathrm{Lie}$、$\mathrm{Ass}^! = \mathrm{Ass}$ 是卷一第 14 章算畴理论中的对应陈述。
> - **余切复形与导出几何**：$H_0({\mathbb{L}}_{B/A}) = \Omega_{B/A}$（第 12.2 节）；对 Noether 环之间的有限表现同态，${\mathbb{L}} \simeq 0$ 刻画平展，${\mathbb{L}}$ 集中在零次且投射刻画光滑，${\mathbb{L}}$ 为 $\operatorname{Tor}$-振幅在 $[0,1]$ 内的完美复形刻画局部完全交。$D^0 = \operatorname{Der}$，$D^1 = \operatorname{Exal}$ 分类平方零扩张与一阶形变（$T^1$，超曲面情形为 Tjurina 代数），$D^2$ 容纳障碍；结合代数一侧的对应物是第 6.2 节的 $\mathit{HH}^2$ 与 $\mathit{HH}^3$，特征零时 $D^n \cong \operatorname{Harr}^{n+1}$。以单纯交换环为局部模型的导出概形 $\operatorname{Spec}(A_\bullet)$ 将导出张量积实现为导出纤维积 $\times^{\mathbf{L}}$，并使 ${\mathbb{L}}_{X/Y}$ 无条件满足基变换，直接支撑现代相交理论与形变–障碍理论。

## 本章习题

1. **16.1** **[基础]**
    设 $A = k\langle x, y\rangle/(xy)$，$V = kx \oplus ky$。(a) 证明 $A$ 以 $y^ax^b$（$a, b \ge 0$）为基，并求 $A^!$ 的二次表现与一组基；(b) 验证 $H_A(t)H_{A^!}(-t) = 1$；(c) 证明 $A^{\text{!`}(m)} = 0$（$m \ge 3$），写出 Koszul 复形 $0 \to A^{\text{!`}(2)} \otimes A \to V \otimes A \to A \to k$，并证明 $A$ 是 Koszul 代数。
2. **16.2** **[基础]**
    利用定理 16.28 与推论 16.29 计算下列同态的 ${\mathbb{L}}$，以及 $D_0$ 与 $D_1$（系数取在目标环中）：(a) ${\mathbb{Z}} \to {\mathbb{Z}}/n{\mathbb{Z}}$（$n \ge 2$）；(b) ${\mathbb{Z}} \to {\mathbb{Z}}[\sqrt{-5}]$，求 $\Omega_{{\mathbb{Z}}[\sqrt{-5}]/{\mathbb{Z}}}$ 的支集，并说明 ${\mathbb{Z}}[\tfrac1{10}] \to {\mathbb{Z}}[\sqrt{-5}, \tfrac1{10}]$ 是平展的；(c) $k \to B = k[x, y]/(xy)$（结点），证明 $D_1(B/k; B) = 0$，但 $B$ 在 $k$ 上不光滑。
3. **16.3** **[进阶]**
    （Heisenberg 模型的非形式性）在 ${\mathbb{Q}}$ 上考虑上同调分次的 CDGA $A = \Lambda(x, y, z)$，$|x| = |y| = |z| = 1$，$dx = dy = 0$，$dz = xy$。(a) 验证 $d^2 = 0$，并求 $H^*(A)$ 各次的维数与基（答案为 $1, 2, 2, 1$）；(b) 证明 Massey 积 $\langle [x], [y], [y]\rangle$ 有定义、不定性为零，且由单个非零类 $\pm[yz]$ 组成；(c) 由命题 16.11 推出 $A$ 不是形式的，并与例 16.12 对比。
4. **16.4** **[进阶]**
    设 $A = k[x]/(x^2)$，$x$ 的权为 $1$。(a) 证明 $A^{\text{!`}(m)} = kx^{\otimes m}$，$A^! = k[\xi]$；(b) 写出 Koszul 复形并证明 $A$ 是 Koszul 代数，求 $\operatorname{Tor}^A_n(k, k)$ 及其权，并验证 $H_A(t)H_{A^!}(-t) = 1$；(c) 验证 $P = \bigoplus_{n \ge 0}e_nA$（$|e_n| = n$，$de_0 = 0$，$de_n = e_{n-1}x$）连同 $e_0 \mapsto 1$ 是 $k$ 作为 dg 右 $A$-模的半自由分解，由此计算 $k \otimes^{\mathbf L}_A k$，并说明 $P$ 与第 16.1 节误区 (2) 中双向无限复形的区别。
5. **16.5** **[挑战]**
    （形式光滑性与 $\operatorname{Exal}$）设 $A \to B$ 为环同态，$B = P/I$，$P$ 为 $A$ 上多项式代数。称 $B$ 在 $A$ 上**形式光滑**（formally smooth），若对每个 $A$-代数 $E$、平方零理想 $J \subseteq E$ 与 $A$-代数同态 $u\colon B \to E/J$，存在提升 $B \to E$。证明以下等价：(i) $B$ 在 $A$ 上形式光滑；(ii) 对一切 $B$-模 $M$，$\operatorname{Exal}_A(B, M) = 0$；(iii) $0 \to I/I^2 \to \Omega_{P/A} \otimes_P B \to \Omega_{B/A} \to 0$ 是可裂短正合列。（提示：(ii)$\Rightarrow$(iii) 把定理 16.32 用于 $M = I/I^2$ 与扩张 $P/I^2$；(iii)$\Rightarrow$(i) 先任取提升 $\sigma\colon P \to E$，再用收缩 $\Omega_{P/A} \otimes B \to I/I^2$ 构造导子修正 $\sigma$。）
6. **16.6** **[编程]**
    用 SymPy 完成：(a) 对 $f = y^2 - x^{k+1}$（$1 \le k \le 6$）、$f = x^2y - y^3$、$f = x^3 + y^4$、$f = x^3 + y^5$，借 `groebner` 计算 Tjurina 代数 ${\mathbb{Q}}[x,y]/(f, f_x, f_y)$ 的维数（应依次为 $k$、$4$、$6$、$8$），并对 $(f_x, f_y)$ 的 Gröbner 基用 `reduce` 验证 $f \in (f_x, f_y)$（直接对生成元 $f_x, f_y$ 作带余除法，余式未必为零），用加权 Euler 恒等式解释这一点；(b) 把 $f_{\mathrm{Com}}$、$f_{\mathrm{Lie}}$、$f_{\mathrm{Ass}}$ 展开到 $t^{10}$，验证定理 16.23 的三个级数关系，并由 $f_{\mathrm{Lie}}$ 读出 $\dim\mathrm{Lie}(n) = (n-1)!$。
