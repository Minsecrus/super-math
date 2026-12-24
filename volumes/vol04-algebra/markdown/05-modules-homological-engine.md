# 第 5 章 模论与同调计算引擎

> [!TIP] 从向量空间到模：分类问题与偏离自由的度量
> 域上的有限生成模就是有限维向量空间：它由维数完全分类，每个子空间都有补空间，每个短正合列都分裂。换成一般的环，这三条都会失效：${\mathbb{Z}}/2$ 不是自由 ${\mathbb{Z}}$-模，$2{\mathbb{Z}} \subseteq {\mathbb{Z}}$ 没有补，$0 \to {\mathbb{Z}} \xrightarrow{2} {\mathbb{Z}} \to {\mathbb{Z}}/2 \to 0$ 不分裂。本章处理两个问题。第一，在主理想整环上把分类做完：有限生成模由秩与不变因子完全决定，而计算归结为矩阵的 Smith 标准型。第二，在一般环上，用投射、内射、平坦三类模刻画 $\operatorname{Hom}$ 与张量积何时保持正合，并用导出函子 $\operatorname{Tor}$ 与 $\operatorname{Ext}$ 度量正合性的失效：$\operatorname{Tor}_1$ 记录张量积丢失的单射性，$\operatorname{Ext}^1$ 分类不分裂的扩张。
>
>   三个试水模型分别给出典型现象。在算术的 ${\mathbb{Z}}$ 上，有限生成阿贝尔群同构于 ${\mathbb{Z}}^r \oplus {\mathbb{Z}}/d_1 \oplus \cdots \oplus {\mathbb{Z}}/d_t$（$d_1 \mid \cdots \mid d_t$），且 $\operatorname{Tor}_1^{\mathbb{Z}}({\mathbb{Z}}/m, {\mathbb{Z}}/n)$ 与 $\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/m, {\mathbb{Z}}/n)$ 都同构于 ${\mathbb{Z}}/\gcd(m,n)$。在几何的 $k[x]$ 上，带一个线性算子 $A$ 的向量空间就是 $k[x]$-模，其不变因子由 $xI - A$ 的 Smith 标准型给出，由此得到有理标准型与 Jordan 标准型；而在 $k[x]/(x^2)$ 上，剩余域 $k$ 的投射分解无限延续。在非交换线性的 $M_n(k)$ 上，每个模都是列空间 $k^n$ 的直和，因而既投射又内射，一切高阶 $\operatorname{Ext}$ 消失；但当 $n \ge 2$ 时 $k^n$ 投射而不自由。

## 5.1 PID 上有限生成模的结构定理

本节中 $R$ 表示主理想整环（PID），$K = \operatorname{Frac} R$。对非零 $a \in R$，记 $\ell(a)$ 为 $a$ 的素因子个数（计重数，单位的 $\ell$ 为 $0$）；PID 是唯一因子分解整环，故 $\ell$ 良定义。$R$-模 $M$ 的**挠子模**（torsion submodule）为 $M_{\mathrm{tors}} = \{x \in M : \text{存在 } a \ne 0 \text{ 使 } ax = 0\}$；$M_{\mathrm{tors}} = 0$ 时称 $M$ **无挠**（torsion-free）。

### 5.1.1 自由模与主理想整环上的子模

> [!NOTE] 定义 5.1（自由模与秩）
> 设 $R$ 为任意环。左 $R$-模 $F$ 称为**自由模**（free module），若它有一族**基** $(b_i)_{i\in I}$：每个元素唯一地写成有限和 $\sum r_i b_i$；等价地 $F \cong R^{(I)}$。若 $R$ 交换且非零，则 $R^{(I)} \cong R^{(J)}$ 蕴含 $|I| = |J|$：取极大理想 ${\mathfrak{m}}$，同构诱导 $(R/{\mathfrak{m}})^{(I)} \cong (R/{\mathfrak{m}})^{(J)}$，再比较域 $R/{\mathfrak{m}}$ 上的维数。此时基的基数称为 $F$ 的**秩**（rank）。

非交换环上秩可以不良定义：若 $V$ 是可数无限维 $k$-向量空间，$S = \operatorname{End}_k(V)$，则 $S \cong S^2$ 作为左 $S$-模。本卷交换情形不会遇到这种现象。

> [!IMPORTANT] 定理 5.2（PID 上自由模的子模是自由模）
> 设 $R$ 为 PID，$F$ 为秩 $n$ 的自由 $R$-模，$N \subseteq F$ 为子模。则 $N$ 是秩 $\le n$ 的自由模。

**证明.** 不妨设 $F = R^n$，对 $n$ 归纳。$n = 0$ 时无需证明。$n = 1$ 时 $N$ 是理想 $(a)$；若 $a \ne 0$，则因 $R$ 是整环，$r \mapsto ra$ 给出同构 $R \cong (a)$。设结论对 $R^n$ 成立，$N \subseteq R^{n+1}$。令 $\pi\colon R^{n+1} \to R^n$ 为去掉最后一个坐标的投影，其核为 $0 \oplus R \cong R$。由归纳假设 $\pi(N) \subseteq R^n$ 是秩 $d \le n$ 的自由模；取 $e_1, \dots, e_d \in N$ 使 $\pi(e_1), \dots, \pi(e_d)$ 为 $\pi(N)$ 的基。又 $N \cap \operatorname{ker} \pi$ 是 $0 \oplus R$ 的子模，由 $n=1$ 的情形是秩 $\le 1$ 的自由模。

  断言 $N = (Re_1 \oplus \cdots \oplus Re_d) \oplus (N \cap \operatorname{ker} \pi)$。对 $x \in N$，写 $\pi(x) = \sum a_i \pi(e_i)$，则 $x - \sum a_i e_i \in N \cap \operatorname{ker}\pi$，故 $N$ 是两者之和。若 $\sum a_i e_i \in \operatorname{ker} \pi$，则 $\sum a_i \pi(e_i) = 0$，从而全部 $a_i = 0$；这同时说明 $e_1, \dots, e_d$ 线性无关且和是直和。于是 $N$ 是秩 $d$ 或 $d+1$ 的自由模，而 $d + 1 \le n + 1$。 $\blacksquare$

> **注 5.3**：
  定理对任意秩的自由模都成立：对基的良序作超限归纳（或用 Zorn 引理），每一步只需要上面 $n = 1$ 的情形；证明从略。PID 的条件不能去掉：在 $R = {\mathbb{Z}}[\sqrt{-5}]$ 中理想 $(2, 1+\sqrt{-5})$ 不是自由模（见例 5.16）；在 $k[x,y]$ 中理想 $(x, y)$ 也不是自由模，因为非零理想中任意两个非零元素 $a, b$ 满足非平凡关系 $b\cdot a - a\cdot b = 0$，自由理想的基只能含一个元素，即自由理想必为主理想。

### 5.1.2 Smith 标准型

对 $A \in M_{m\times n}(R)$，若存在 $P \in \mathrm{GL}_m(R)$、$Q \in \mathrm{GL}_n(R)$ 使 $B = PAQ$，则称 $A$ 与 $B$ **相抵**（equivalent）。记 $\Delta_k(A)$ 为 $A$ 的全体 $k$ 阶子式生成的理想。

> [!IMPORTANT] 定理 5.4（Smith 标准型）
> 设 $R$ 为 PID，$A \in M_{m\times n}(R)$。则 $A$ 相抵于“对角”矩阵
>
> $$
> D = \operatorname{diag}(d_1, \dots, d_s, 0, \dots, 0) \in M_{m \times n}(R),
> $$
>
>   其中 $d_i \ne 0$ 且 $d_1 \mid d_2 \mid \cdots \mid d_s$。并且 $s$ 与各 $d_i$（在相差单位的意义下）由 $A$ 唯一确定：$\Delta_k(A) = (d_1 d_2 \cdots d_k)$（$k \le s$），$\Delta_k(A) = 0$（$k > s$）。$D$ 称为 $A$ 的 **Smith 标准型**（Smith normal form），$d_i$ 称为 $A$ 的**不变因子**（invariant factor），$d_1\cdots d_k$ 称为 $k$ 阶**行列式因子**（determinantal divisor）。

**证明.** **存在性。**对 $m + n$ 归纳；$A = 0$ 时无需证明。在与 $A$ 相抵的全体矩阵的全体非零元素中取 $\ell$ 最小者；置换行列后可设它是某个 $B \sim A$ 的 $(1,1)$ 元 $b_{11}$。

  **第一步：$b_{11}$ 整除第一行与第一列的每个元素。**设 $b_{11} \nmid b_{1j}$。取 $d$ 生成理想 $(b_{11}, b_{1j})$，写 $d = u b_{11} + v b_{1j}$，$b_{11} = d\alpha$，$b_{1j} = d\beta$，则 $u\alpha + v\beta = 1$。令 $Q'$ 为在第 $1, j$ 行列处取 $2\times 2$ 块 $\left(\begin{smallmatrix} u & -\beta \\ v & \alpha\end{smallmatrix}\right)$、其余为单位矩阵的方阵，其行列式为 $1$，故 $Q' \in \mathrm{GL}_n(R)$。$BQ'$ 的 $(1,1)$ 元是 $ub_{11} + vb_{1j} = d$。由于 $d \mid b_{11}$ 而 $d$ 与 $b_{11}$ 不相伴（否则 $b_{11} \mid b_{1j}$），有 $\ell(d) < \ell(b_{11})$，与最小性矛盾。对列的论证相同（左乘 $2\times 2$ 块的转置）。

  **第二步：消去。**从第 $j$ 列减去第 $1$ 列的 $b_{1j}/b_{11}$ 倍，从第 $i$ 行减去第 $1$ 行的 $b_{i1}/b_{11}$ 倍，得到 $B' = \operatorname{diag}(b_{11}, B'')$，且 $B' \sim A$。

  **第三步：$b_{11}$ 整除 $B''$ 的每个元素。**若 $b_{11} \nmid b'_{ij}$（$i, j \ge 2$），把第 $i$ 行加到第 $1$ 行，新矩阵仍与 $A$ 相抵，$(1,1)$ 元仍是 $b_{11}$，但第一行出现了不被 $b_{11}$ 整除的元素 $b'_{ij}$，与第一步矛盾。

  **第四步：归纳。**对 $B''$ 用归纳假设得 $P''B''Q'' = \operatorname{diag}(d_2, \dots, d_s, 0, \dots)$，$d_2 \mid \cdots \mid d_s$。$P''B''Q''$ 的元素是 $B''$ 元素的 $R$-线性组合，故仍被 $b_{11}$ 整除；令 $d_1 = b_{11}$，则 $d_1 \mid d_2$。

  **唯一性。**$PA$ 的每一行是 $A$ 各行的 $R$-线性组合。把 $PA$ 的一个 $k$ 阶子式按行多重线性展开，每一项是 $P$ 的元素之积乘以 $A$ 在某 $k$ 行（可能重复）上的同列子式，重复行的子式为零，其余是 $\pm$ $A$ 的 $k$ 阶子式。故 $\Delta_k(PA) \subseteq \Delta_k(A)$；对列同理得 $\Delta_k(PAQ) \subseteq \Delta_k(A)$。$P, Q$ 可逆，故等号成立。对 $D$，行集 $I$ 与列集 $J$ 上的子式仅当 $I = J \subseteq \{1, \dots, s\}$ 时非零，值为 $\prod_{i\in I} d_i$；因 $d_{i_j}$ 被 $d_j$ 整除，这些乘积都被 $d_1\cdots d_k$ 整除。所以 $\Delta_k(A) = \Delta_k(D) = (d_1 \cdots d_k)$，从而 $s$ 与 $d_k = (d_1\cdots d_k)/(d_1 \cdots d_{k-1})$ 在相差单位的意义下唯一。 $\blacksquare$

当 $R$ 是欧氏整环（如 ${\mathbb{Z}}$、$k[x]$）时，第一步可以只用带余除法与初等行列变换完成，通常的计算机实现采用的就是这一算法。对一般 PID，$2\times 2$ 的 Bezout 块不可省：已知 ${\mathbb{Z}}[(1+\sqrt{-19})/2]$ 是 PID，但其 $\mathrm{SL}_2$ 不由初等矩阵生成。

#### 例 5.5（手算一个 Smith 标准型）

  设阿贝尔群 $G$ 由 $e_1, e_2, e_3$ 生成，关系为 $2e_1 + 2e_2 + 4e_3 = 0$ 与 $4e_1 - 2e_2 + 2e_3 = 0$，关系矩阵（列为关系）
  
$$
A = \begin{pmatrix} 2 & 4 \\ 2 & -2 \\ 4 & 2 \end{pmatrix}.
$$

  元素的最大公因数为 $2$，三个 $2$ 阶子式为 $-12, -12, 12$，故 $\Delta_1 = (2) $，$\Delta_2 = (12)$，不变因子为 $d_1 = 2$、$d_2 = 6$。由下面定理 5.6 的证明，$G \cong {\mathbb{Z}}^3/A{\mathbb{Z}}^2 \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/6 \oplus {\mathbb{Z}}$。第 5.4 节的脚本给出同一结果与变换矩阵。

### 5.1.3 结构定理：不变因子、初等因子与对偶

> [!IMPORTANT] 定理 5.6（PID 上有限生成模的结构定理）
> 设 $R$ 为 PID，$M$ 为有限生成 $R$-模。
>
> 1. （不变因子形式）$M \cong R^r \oplus R/(a_1) \oplus \cdots \oplus R/(a_t)$，其中 $a_i$ 为非零非单位且 $a_1 \mid a_2 \mid \cdots \mid a_t$。
> 2. （初等因子形式）$M \cong R^r \oplus \bigoplus_{j=1}^{u} R/(p_j^{e_j})$，其中 $p_j$ 为素元（可以重复），$e_j \ge 1$。
> 3. （唯一性）$r$、理想组 $(a_1), \dots, (a_t)$ 以及理想的多重集 $\{(p_j^{e_j})\}$ 都由 $M$ 唯一确定。$r$ 是 $M/M_{\mathrm{tors}}$ 的秩，称为 $M$ 的秩；$a_i$ 称为 $M$ 的不变因子，$p_j^{e_j}$ 称为 $M$ 的**初等因子**（elementary divisor）。

**证明.** **(1)** 取生成元 $x_1, \dots, x_n$，得满射 $\varphi\colon R^n \to M$。由定理 5.2，$\operatorname{ker}\varphi$ 是秩 $m \le n$ 的自由模；以其一组基为列得 $A \in M_{n\times m}(R)$，于是 $M \cong R^n/AR^m$。由定理 5.4，$PAQ = D$。自同构 $P\colon R^n \to R^n$ 把 $AR^m = AQR^m$ 映到 $DR^m$，故
  
$$
M \cong R^n / DR^m \cong R/(d_1) \oplus \cdots \oplus R/(d_s) \oplus R^{n-s}.
$$

  去掉 $d_i$ 为单位的项（$R/(d_i) = 0$）即得 (1)。

  **(2)** 若 $a = u\prod p^{e_p}$ 为素因子分解，不同素元的幂生成两两互素的理想，中国剩余定理给出 $R/(a) \cong \prod R/(p^{e_p})$。

  **(3)** 在 $R^r \oplus T'$（$T'$ 为挠模）中，因 $R$ 是整环，挠元恰是自由部分为零的元素，故 $M_{\mathrm{tors}} \cong T'$，$M/M_{\mathrm{tors}} \cong R^r$，由定义 5.1 知 $r$ 唯一。设 $T = M_{\mathrm{tors}} \cong \bigoplus_j R/(p_j^{e_j})$，固定素元 $p$，$\kappa = R/(p)$。对循环模 $C = R/(q^e)$：若 $q$ 与 $p$ 不相伴，则 $p$ 在 $C$ 上可逆，$p^{i-1}C/p^iC = 0$；若 $q \sim p$，则 $p^{i-1}C/p^iC \cong (p^{i-1})/(p^i) \cong \kappa$（$i \le e$），而 $i > e$ 时为 $0$。对直和逐项计算得
  
$$
\dim_\kappa \bigl(p^{i-1}T / p^i T\bigr) = \#\{j : p_j \sim p,\ e_j \ge i\}. \tag{5.1}
$$

  左边只依赖于 $T$ 的同构类，故形如 $p^e$ 的初等因子个数 $\dim(p^{e-1}T/p^eT) - \dim(p^eT/p^{e+1}T)$ 由 $T$ 唯一确定。最后，不变因子由初等因子唯一确定：整除链 $a_1 \mid \cdots \mid a_t$ 迫使对每个素元 $p$，指数列 $v_p(a_1) \le \cdots \le v_p(a_t)$ 的非零项恰是 $p$ 的初等因子的指数，于是 $a_t$ 是各素元最高次幂之积，$a_{t-1}$ 是各素元次高次幂之积，依此类推。 $\blacksquare$

式 (5.1) 有一个组合解释：$p$-准素部分的初等因子指数构成一个整数分拆 $\lambda$，而数列 $i \mapsto \dim(p^{i-1}T/p^iT)$ 恰是 $\lambda$ 的共轭分拆 $\lambda'$。不变因子形式把各素元分拆中第 $i$ 大的部分合成同一个 $a_{t-i+1}$，初等因子形式则按素元分别列出，两种形式是同一组数据的两种排列。

> [!IMPORTANT] 推论 5.7
> PID 上有限生成无挠模是自由模；有限生成模 $M$ 有分解 $M = M_{\mathrm{tors}} \oplus F$，$F$ 自由，其中 $F$ 不唯一而 $M_{\mathrm{tors}}$ 唯一。有限生成的条件不能去掉：${\mathbb{Q}}$ 是无挠 ${\mathbb{Z}}$-模，但非零自由 ${\mathbb{Z}}$-模 $F$ 满足 $2F \ne F$，而 $2{\mathbb{Q}} = {\mathbb{Q}}$。

> **注 5.8（非 PID 上挠子模未必是直和项）**：
  设 $S = {\mathbb{Z}}[x]$，${\mathfrak{a}} = (2, x)$，$v = (2, x) \in S^2$，$M = S^2/{\mathfrak{a}} v$，$\bar e_1, \bar e_2, \bar v$ 为 $e_1, e_2, v$ 在 $M$ 中的像。因 $1 \notin {\mathfrak{a}}$，$\bar v \ne 0$，而 $2\bar v = x\bar v = 0$。若 $(a, b) \in S^2$ 的像是挠元，则有 $c \ne 0$ 与 $d \in {\mathfrak{a}}$ 使 $c(a, b) = dv$。$d = 0$ 时 $(a, b) = 0$；$d \ne 0$ 时由 $d(2b - xa) = (ca)b - (cb)a = 0$ 得 $2b = xa$，又 $x$ 是素元且 $x \nmid 2$，故 $b = xs$、$a = 2s$，$(a, b) = sv$。所以 $M_{\mathrm{tors}} = S\bar v$，它被 ${\mathfrak{a}}$ 零化。若 $M = M_{\mathrm{tors}} \oplus N$，投影 $p\colon M \to M_{\mathrm{tors}}$ 满足 $\bar v = p(\bar v) = 2p(\bar e_1) + xp(\bar e_2) = 0$，矛盾。

> **注 5.9（指数的行列式公式）**：
  若 $A \in M_n(R)$ 且 $\det A \ne 0$，则 $A$ 的 Smith 标准型 $D$ 满足 $\det D = d_1 \cdots d_n$，它与 $\det A = \det(P)^{-1}\det D\det(Q)^{-1}$ 相伴，而由定理 5.6 的证明 $R^n/AR^n \cong \bigoplus_i R/(d_i)$。特别地，对 $R = {\mathbb{Z}}$ 有 $[{\mathbb{Z}}^n : A{\mathbb{Z}}^n] = |\det A|$。例如 ${\mathbb{Z}}[i]$ 中理想 $(1 + 2i)$ 以 $1 + 2i, -2 + i$ 为 ${\mathbb{Z}}$-基，在基 $1, i$ 下的坐标矩阵为 $\left(\begin{smallmatrix} 1 & -2 \\ 2 & 1 \end{smallmatrix}\right)$，故 $[{\mathbb{Z}}[i] : (1+2i)] = 5$。

结构定理的挠部分还有一种对偶。对有限生成挠模 $T$，令 $T^\vee = \operatorname{Hom}_R(T, K/R)$；$R = {\mathbb{Z}}$ 时这是有限阿贝尔群的特征标群 $\operatorname{Hom}(G, {\mathbb{Q}}/{\mathbb{Z}})$。

> [!IMPORTANT] 命题 5.10（挠模的对偶）
> 设 $T$ 为 PID $R$ 上的有限生成挠模。则 $T^\vee \cong T$（非典范），且典范映射 $\mathrm{ev}\colon T \to T^{\vee\vee}$，$x \mapsto (\chi \mapsto \chi(x))$ 是同构。

**证明.** $\operatorname{Hom}_R(-, K/R)$ 与有限直和交换，$\mathrm{ev}$ 关于直和分量相容，故只需处理 $T = R/(d)$，$d \ne 0$。同态 $R/(d) \to K/R$ 由 $1$ 的像 $y$ 决定，条件是 $dy = 0$，故 $T^\vee \cong \{y \in K/R : dy = 0\} = d^{-1}R/R \cong R/(d)$，生成元为 $\chi_0\colon 1 \mapsto 1/d$。同理 $T^{\vee\vee}$ 是由 $\chi_0 \mapsto 1/d$ 生成的循环模，而 $\mathrm{ev}(1)(\chi_0) = 1/d$，所以 $\mathrm{ev}$ 把生成元映为生成元，是满射；又 $\mathrm{ev}(r) = 0$ 当且仅当 $r/d \in R$，即 $r \in (d)$，故 $\mathrm{ev}$ 是单射。 $\blacksquare$

对有限阿贝尔群 $G$，在第 5.2 节证明 ${\mathbb{Q}}/{\mathbb{Z}}$ 是内射模之后，$H \mapsto H^\perp = \{\chi \in G^\vee : \chi|_H = 0\}$ 给出 $G$ 的子群与 $G^\vee$ 的子群之间的反序双射，且 $H^\perp \cong (G/H)^\vee$、$G^\vee/H^\perp \cong H^\vee$。特别地，$G$ 中 $m$ 阶子群的个数等于指数为 $m$ 的子群的个数。在第 5.3 节将看到 $T^\vee \cong \operatorname{Ext}^1_R(T, R)$。

### 5.1.4 应用：有限生成阿贝尔群与 $k[x]$-模

取 $R = {\mathbb{Z}}$：每个有限生成阿贝尔群同构于 ${\mathbb{Z}}^r \oplus \bigoplus {\mathbb{Z}}/p_j^{e_j}$，且 $n = \prod p^{e_p}$ 阶阿贝尔群的同构类个数为 $\prod_p \mathrm{p}(e_p)$，$\mathrm{p}(e)$ 为 $e$ 的分拆数。例如 $360 = 2^3\cdot 3^2 \cdot 5$ 阶阿贝尔群共 $3\cdot 2\cdot 1 = 6$ 个：

  
  
| 初等因子 | 不变因子形式 |
| --- | --- |
| $8, 9, 5$ | ${\mathbb{Z}}/360$ |
| $2, 4, 9, 5$ | ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/180$ |
| $2, 2, 2, 9, 5$ | ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/90$ |
| $8, 3, 3, 5$ | ${\mathbb{Z}}/3 \oplus {\mathbb{Z}}/120$ |
| $2, 4, 3, 3, 5$ | ${\mathbb{Z}}/6 \oplus {\mathbb{Z}}/60$ |
| $2, 2, 2, 3, 3, 5$ | ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/6 \oplus {\mathbb{Z}}/30$ |

取 $R = k[x]$：给定 $A \in M_n(k)$，令 $V_A$ 为 $k^n$ 配以 $x \cdot v = Av$ 的 $k[x]$-模。两个矩阵 $A, B$ 相似当且仅当 $V_A \cong V_B$：$k[x]$-模同构就是满足 $SA = BS$ 的可逆线性映射 $S$。

> [!IMPORTANT] 定理 5.11（特征矩阵给出的表现）
> 设 $e_1, \dots, e_n$ 为 $k[x]^n$ 的标准基，$\varphi\colon k[x]^n \to V_A$，$\sum f_i e_i \mapsto \sum f_i(A) e_i$。则
>
> $$
> 0 \to k[x]^n \xrightarrow{\;xI - A\;} k[x]^n \xrightarrow{\;\varphi\;} V_A \to 0
> $$
>
>   正合。因此 $V_A \cong \bigoplus_{i} k[x]/(f_i)$，其中 $f_1 \mid \cdots \mid f_t$ 是 $xI - A$ 的非单位不变因子（取首一），且 $f_1 \cdots f_t = \det(xI - A)$。

**证明.** $\varphi$ 在常向量 $k^n \subseteq k[x]^n$ 上是恒等，故为满射。$\varphi((xI-A)e_j) = Ae_j - \sum_i a_{ij} e_i = 0$，故 $\varphi \circ (xI - A) = 0$。$\det(xI - A)$ 是非零多项式，乘以伴随矩阵可知 $xI - A$ 在整环 $k[x]$ 上是单射。记 $W$ 为 $xI - A$ 的像。由 $xe_j = (xI - A)e_j + Ae_j$ 知 $W + k^n$ 在 $x$ 的作用下封闭，从而是包含全部 $e_j$ 的 $k[x]$-子模，即 $W + k^n = k[x]^n$。若 $\varphi(f) = 0$，写 $f = w + c$（$w \in W$，$c \in k^n$），则 $0 = \varphi(f) = \varphi(c) = c$，故 $f \in W$。其余结论由定理 5.6 与 $\Delta_n(xI - A) = (\det(xI-A))$ 得到。 $\blacksquare$

> [!IMPORTANT] 推论 5.12（有理标准型与 Jordan 标准型）
> 记 $f_1 \mid \cdots \mid f_t$ 为 $A$ 的不变因子。
>
> 1. $A$ 与 $B$ 相似当且仅当 $xI - A$ 与 $xI - B$ 在 $k[x]$ 上相抵，当且仅当二者不变因子相同。
> 2. $A$ 相似于分块对角矩阵 $C(f_1) \oplus \cdots \oplus C(f_t)$，其中 $C(f)$ 是 $k[x]/(f)$ 上乘 $x$ 在基 $1, x, \dots, x^{d-1}$（$d = \deg f$）下的矩阵（友矩阵）；这是**有理标准型**（rational canonical form），且唯一。
> 3. $f_t$ 是 $A$ 的最小多项式，$f_1\cdots f_t$ 是特征多项式 $\chi_A$；特别地 $\chi_A(A) = 0$（Cayley–Hamilton）。
> 4. 若 $\chi_A$ 在 $k$ 上分裂，则初等因子形如 $(x - \lambda)^e$。在 $k[x]/((x-\lambda)^e)$ 中取基 $v_j = (x-\lambda)^{e-j}$（$1 \le j \le e$），则 $xv_j = \lambda v_j + v_{j-1}$（$v_0 = 0$），乘 $x$ 的矩阵是 Jordan 块 $J_e(\lambda)$。于是 $A$ 相似于由初等因子决定的 Jordan 标准型，且在块的排列之外唯一。

第 1.1 节用广义特征空间与幂零算子的结构直接证明了 Jordan 标准型；这里则从结构定理推出它，同时得到对任意域都成立的有理标准型。两条路线给出同一个分类。不变因子也可以由行列式因子 $\Delta_k(xI - A)$ 的比值直接算出；第 5.4 节的脚本正是比较 $xI - A$ 的不变因子来判定相似性。

> [!WARNING] 特征多项式与最小多项式不足以判定相似
> $N_1 = J_2(0) \oplus J_2(0)$ 与 $N_2 = J_2(0) \oplus J_1(0) \oplus J_1(0)$ 的特征多项式都是 $x^4$，最小多项式都是 $x^2$，但不变因子分别为 $(x^2, x^2)$ 与 $(x, x, x^2)$，故不相似。$\chi_A$ 只记录全部不变因子之积，最小多项式只记录最后一个，完全不变量是整个整除链。另一个常见误解是认为 Jordan 标准型对任意域都存在：在 ${\mathbb{R}}$ 上 $\left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right)$ 的不变因子是 $x^2 + 1$，它没有实的 Jordan 型，只有有理标准型。

## 5.2 投射、内射与平坦模

本节 $R$ 为任意环，模为左模；讨论平坦性时设 $R$ 交换（非交换情形中把“理想”换成“右理想”，证明不变）。$\operatorname{Hom}_R(P, -)$ 与 $\operatorname{Hom}_R(-, I)$ 总是左正合，$-\otimes_R M$ 总是右正合（卷一·第 6 章与卷一·第 10 章）；三类模分别是使这三个函子正合的模。

### 5.2.1 投射模

> [!NOTE] 定义 5.13（投射模）
> $R$-模 $P$ 称为**投射模**（projective module），若对任意满射 $g\colon M \to N$ 与同态 $f\colon P \to N$，存在 $h\colon P \to M$ 使 $g h = f$：
>
> ```mermaid
flowchart LR
    n0_1["P"]
    n1_0["M"]
    n1_1["N"]
    n1_2["0"]
    n0_1 -.->|"h"| n1_0
    n0_1 -->|"f"| n1_1
    n1_0 -->|"g"| n1_1
    n1_1 --> n1_2
```

> [!IMPORTANT] 命题 5.14（投射模的等价刻画）
> 对 $R$-模 $P$，下列条件等价：(a) $P$ 投射；(b) $\operatorname{Hom}_R(P, -)$ 是正合函子；(c) 每个短正合列 $0 \to K \to M \to P \to 0$ 都分裂；(d) $P$ 同构于某个自由模的直和项。

**证明.** (a)$\Leftrightarrow$(b)：$\operatorname{Hom}_R(P,-)$ 左正合，在右端正合恰是提升性质。(a)$\Rightarrow$(c)：沿 $M \to P$ 提升 $\mathrm{id}_P$ 得截面。(c)$\Rightarrow$(d)：取自由模 $F = R^{(P)}$ 到 $P$ 的满射，它分裂，故 $F \cong P \oplus K$。(d)$\Rightarrow$(a)：先设 $P = F$ 自由，基为 $(b_i)$；对满射 $g$ 与 $f\colon F \to N$，取 $m_i$ 使 $g(m_i) = f(b_i)$，令 $h(b_i) = m_i$ 即可。若 $F = P \oplus Q$，把 $f\colon P \to N$ 在 $Q$ 上延拓为零，提升到 $F$ 后限制在 $P$ 上。 $\blacksquare$

#### 例 5.15（投射模的典型例子）

  (1) PID 上投射模是自由模的子模，由定理 5.2 与注 5.3 它是自由模。特别地 ${\mathbb{Z}}/n$（$n \ge 2$）不是投射 ${\mathbb{Z}}$-模：它有挠，而自由 ${\mathbb{Z}}$-模无挠。
  (2) 若 $R = R_1 \times R_2$，$e = (1, 0)$，则 $R = Re \oplus R(1-e)$，$Re \cong R_1$ 投射；当 $R_1, R_2$ 都非零时它不自由：$1 - e$ 零化 $Re \ne 0$，而非零自由模的零化子为零。例如 ${\mathbb{Z}}/6 \cong {\mathbb{Z}}/2 \times {\mathbb{Z}}/3$，${\mathbb{Z}}/2$ 是投射而不自由的 ${\mathbb{Z}}/6$-模。
  (3) 在 $R = M_n(k)$（$n \ge 2$）中，按列分解得 $R \cong (k^n)^{\oplus n}$，故列空间 $k^n$ 投射；但非零自由 $R$-模的 $k$-维数不小于 $n^2$，而 $\dim_k k^n = n$，故 $k^n$ 不自由。

#### 例 5.16（Dedekind 整环中投射而不自由的理想）

  设 $R = {\mathbb{Z}}[\sqrt{-5}]$，$\alpha = 1 + \sqrt{-5}$，$\bar\alpha = 1 - \sqrt{-5}$，$\alpha\bar\alpha = 6$，${\mathfrak{p}} = (2, \alpha)$。令 $\pi\colon R^2 \to {\mathfrak{p}}$，$(a, b) \mapsto 2a + \alpha b$，以及 $s\colon {\mathfrak{p}} \to R^2$，$s(y) = (-y,\ y\bar\alpha/2)$。对 $y = 2a + \alpha b$ 有 $y\bar\alpha/2 = a\bar\alpha + 3b \in R$，故 $s$ 有定义且 $R$-线性；又 $\pi(s(y)) = -2y + 3y = y$。于是 ${\mathfrak{p}}$ 是 $R^2$ 的直和项，从而投射。${\mathfrak{p}}$ 不是主理想：${\mathfrak{p}} \subseteq \{a + b\sqrt{-5} : a \equiv b \pmod 2\}$，后者是指数 $2$ 的理想，故 ${\mathfrak{p}} \ne R$；若 ${\mathfrak{p}} = (\gamma)$，则范数 $N(\gamma)$ 整除 $N(2) = 4$ 与 $N(\alpha) = 6$，而 $a^2 + 5b^2 = 2$ 无解，只能 $N(\gamma) = 1$，矛盾。由注 5.3，非主理想不是自由模。这一障碍由理想类群 $\operatorname{Cl}(R) \cong {\mathbb{Z}}/2$ 度量（见卷六·第 1 章）。

> [!IMPORTANT] 定理 5.17（局部环上有限生成投射模是自由模）
> 设 $(A, {\mathfrak{m}}, \kappa)$ 为交换局部环，$P$ 为有限生成投射 $A$-模。则 $P$ 是自由模，秩为 $\dim_\kappa P/{\mathfrak{m}} P$。

**证明.** 取 $x_1, \dots, x_r \in P$，使其像构成 $\kappa$-向量空间 $P/{\mathfrak{m}} P$ 的基。令 $N = \sum Ax_i$，则 $N + {\mathfrak{m}} P = P$，即 ${\mathfrak{m}}(P/N) = P/N$；由 Nakayama 引理（第 4.1 节），$P = N$。于是有满射 $\varphi\colon A^r \to P$，$e_i \mapsto x_i$。$P$ 投射，故 $\varphi$ 分裂：$A^r \cong P \oplus K$，$K = \operatorname{ker}\varphi$，且 $K$ 作为 $A^r$ 的直和项是有限生成的。模 ${\mathfrak{m}}$ 得 $\kappa^r \cong P/{\mathfrak{m}} P \oplus K/{\mathfrak{m}} K$，比较维数得 $K/{\mathfrak{m}} K = 0$，再由 Nakayama 引理 $K = 0$。 $\blacksquare$

更一般的结论（证明从略）：对交换环 $A$，有限生成投射 $A$-模等价于有限表现且在每个极大理想处局部自由的模，也等价于有限表现的平坦模；在几何上，这些模对应仿射概形上有限秩的局部自由层，即代数向量丛（第 11 章）。Quillen–Suslin 定理断言 $k[x_1, \dots, x_n]$ 上有限生成投射模都是自由模。

### 5.2.2 内射模与 Baer 判准

> [!NOTE] 定义 5.18（内射模）
> $R$-模 $I$ 称为**内射模**（injective module），若对任意单射 $j\colon M \to N$ 与同态 $f\colon M \to I$，存在 $g\colon N \to I$ 使 $gj = f$；等价地，$\operatorname{Hom}_R(-, I)$ 正合。

> [!IMPORTANT] 定理 5.19（Baer 判准）
> $R$-模 $I$ 是内射模，当且仅当对每个左理想 ${\mathfrak{a}} \subseteq R$ 与每个 $R$-线性映射 $f\colon {\mathfrak{a}} \to I$，存在 $y \in I$ 使 $f(a) = ay$ 对一切 $a \in {\mathfrak{a}}$ 成立（即 $f$ 可延拓到 $R$）。

**证明.** 必要性是定义的特例。充分性：设 $M \subseteq N$，$f\colon M \to I$。考虑全体对 $(M', f')$，$M \subseteq M' \subseteq N$，$f'$ 延拓 $f$，按延拓关系排序。它非空，每条链的并给出上界，由 Zorn 引理有极大元 $(M_0, f_0)$。若 $M_0 \ne N$，取 $b \in N \setminus M_0$，令 ${\mathfrak{a}} = \{r \in R : rb \in M_0\}$，这是左理想，$h\colon {\mathfrak{a}} \to I$，$r \mapsto f_0(rb)$ 是 $R$-线性的。由假设存在 $y$ 使 $h(r) = ry$。在 $M_0 + Rb$ 上令 $f_1(m + rb) = f_0(m) + ry$。若 $m + rb = m' + r'b$，则 $(r - r')b = m' - m \in M_0$，故 $r - r' \in {\mathfrak{a}}$，$f_0(m' - m) = h(r - r') = (r - r')y$，即 $f_0(m) + ry = f_0(m') + r'y$，$f_1$ 良定义。这与极大性矛盾，故 $M_0 = N$。 $\blacksquare$

> [!IMPORTANT] 推论 5.20（PID 上内射等于可除）
> 称 $R$-模 $I$ **可除**（divisible），若对每个非零 $a \in R$ 有 $aI = I$。若 $R$ 是整环，内射模可除；若 $R$ 是 PID，可除模内射。

**证明.** 设 $R$ 为整环，$I$ 内射，$y \in I$，$a \ne 0$。因 $a$ 非零因子，$ra \mapsto ry$ 是 $Ra \to I$ 的良定义同态，延拓到 $R$ 后 $y = a \cdot g(1)$。反之设 $R$ 为 PID，$I$ 可除。每个理想形如 $(a)$；$a = 0$ 时无需延拓，$a \ne 0$ 时取 $y$ 使 $ay = f(a)$，则 $f(ra) = ray$。由 Baer 判准，$I$ 内射。 $\blacksquare$

于是 ${\mathbb{Q}}$、${\mathbb{Q}}/{\mathbb{Z}}$、${\mathbb{R}}/{\mathbb{Z}}$、Prüfer 群 ${\mathbb{Z}}[1/p]/{\mathbb{Z}}$ 都是内射 ${\mathbb{Z}}$-模；可除群的商仍可除，故在 PID 上内射模的商仍是内射模。${\mathbb{Z}}$ 与 ${\mathbb{Z}}/n$（$n \ge 2$）都不可除，因而不是内射模。

> [!IMPORTANT] 命题 5.21（内射模足够多）
> 每个 $R$-模都可嵌入某个内射 $R$-模。

**证明.** 先设 $R = {\mathbb{Z}}$。写阿贝尔群 $M = F/L$，$F = {\mathbb{Z}}^{(J)}$，则 $M \subseteq {\mathbb{Q}}^{(J)}/L$，后者可除，因而内射。一般情形，取 ${\mathbb{Z}}$-嵌入 $\iota\colon M \to D$，$D$ 可除。$\operatorname{Hom}_{\mathbb{Z}}(R, D)$ 以 $(r\phi)(s) = \phi(sr)$ 成为左 $R$-模，且有自然同构 $\operatorname{Hom}_R(N, \operatorname{Hom}_{\mathbb{Z}}(R, D)) \cong \operatorname{Hom}_{\mathbb{Z}}(N, D)$，$\Phi \mapsto (n \mapsto \Phi(n)(1))$。右边关于 $N$ 正合，故 $\operatorname{Hom}_{\mathbb{Z}}(R, D)$ 是内射 $R$-模。映射 $m \mapsto (r \mapsto \iota(rm))$ 是 $R$-线性的单射（在 $r = 1$ 处取值即得 $\iota(m)$）。 $\blacksquare$

> [!IMPORTANT] 引理 5.22（${\mathbb{Q}}/{\mathbb{Z}}$ 检测正合性）
> 对阿贝尔群 $A$ 与 $0 \ne a \in A$，存在 $\chi\colon A \to {\mathbb{Q}}/{\mathbb{Z}}$ 使 $\chi(a) \ne 0$。因此阿贝尔群的序列 $A \xrightarrow{f} B \xrightarrow{g} C$ 正合，当且仅当 $C^\vee \xrightarrow{g^\vee} B^\vee \xrightarrow{f^\vee} A^\vee$ 正合，其中 $(-)^\vee = \operatorname{Hom}_{\mathbb{Z}}(-, {\mathbb{Q}}/{\mathbb{Z}})$。

**证明.** ${\mathbb{Z}} a$ 同构于 ${\mathbb{Z}}$ 或 ${\mathbb{Z}}/n$（$n \ge 2$），令 $\chi_0(a) = 1/2$ 或 $1/n$，再由 ${\mathbb{Q}}/{\mathbb{Z}}$ 内射延拓到 $A$。若原序列正合，对偶序列正合，因为 $(-)^\vee$ 正合。反之，对偶序列正合给出 $\chi \circ g \circ f = 0$ 对一切 $\chi$ 成立，由第一部分 $gf = 0$。若 $b \in \operatorname{ker} g \setminus \operatorname{im} f$，取 $\psi\colon B/\operatorname{im} f \to {\mathbb{Q}}/{\mathbb{Z}}$ 使 $\psi(\bar b) \ne 0$；$\psi$ 诱导的 $B^\vee$ 中元素被 $f^\vee$ 映为零，故等于某个 $\chi \circ g$，于是 $\psi(\bar b) = \chi(g(b)) = 0$，矛盾。 $\blacksquare$

### 5.2.3 平坦模与理想判据

> [!NOTE] 定义 5.23（平坦模）
> 设 $R$ 交换。$R$-模 $M$ 称为**平坦模**（flat module），若函子 $-\otimes_R M$ 正合；由右正合性，这等价于它保持单射。

自由模平坦（$R^{(J)} \otimes_R N \cong N^{(J)}$）；平坦模的直和与直和项平坦，故投射模平坦。张量积与余极限交换，而滤余极限正合，所以平坦模的滤余极限平坦；局部化 $S^{-1}R$ 平坦，因为 $S^{-1}R \otimes_R N \cong S^{-1}N$ 关于 $N$ 正合；${\mathbb{Q}} = \operatorname{colim} \frac{1}{n!}{\mathbb{Z}}$ 是平坦 ${\mathbb{Z}}$-模。${\mathbb{Z}}/n$（$n \ge 2$）不平坦：单射 ${\mathbb{Z}} \xrightarrow{n} {\mathbb{Z}}$ 张量 ${\mathbb{Z}}/n$ 后成为零映射。另一个例子：$2{\mathbb{Z}} \otimes_{\mathbb{Z}} {\mathbb{Z}}/2 \cong {\mathbb{Z}}/2$ 中 $2 \otimes 1 \ne 0$，但它在 ${\mathbb{Z}} \otimes_{\mathbb{Z}} {\mathbb{Z}}/2$ 中的像 $2 \otimes 1 = 1 \otimes 2 = 0$。

> [!IMPORTANT] 定理 5.24（平坦性的理想判据）
> 设 $R$ 交换。$R$-模 $M$ 平坦，当且仅当对每个理想 ${\mathfrak{a}}$，乘法映射 ${\mathfrak{a}} \otimes_R M \to M$ 是单射；只需对有限生成理想验证。

**证明.** 令 $M^+ = \operatorname{Hom}_{\mathbb{Z}}(M, {\mathbb{Q}}/{\mathbb{Z}})$，以 $(r\chi)(m) = \chi(rm)$ 成为 $R$-模。有关于 $N$ 自然的同构 $\operatorname{Hom}_{\mathbb{Z}}(N \otimes_R M, {\mathbb{Q}}/{\mathbb{Z}}) \cong \operatorname{Hom}_R(N, M^+)$，$\psi \mapsto (n \mapsto (m \mapsto \psi(n \otimes m)))$。由引理 5.22，$N' \otimes_R M \to N \otimes_R M$ 是单射当且仅当 $\operatorname{Hom}_R(N, M^+) \to \operatorname{Hom}_R(N', M^+)$ 是满射。取 $N' \to N$ 跑遍全体单射，得：$M$ 平坦当且仅当 $M^+$ 内射。取 $N' \to N$ 跑遍 ${\mathfrak{a}} \subseteq R$，得：每个 ${\mathfrak{a}} \otimes M \to M$ 单当且仅当 $M^+$ 满足 Baer 判准，即 $M^+$ 内射。最后，${\mathfrak{a}}$ 是其有限生成子理想 ${\mathfrak{a}}_\lambda$ 的滤并，${\mathfrak{a}} \otimes M = \operatorname{colim}\, {\mathfrak{a}}_\lambda \otimes M$，而单射的滤余极限仍是单射。 $\blacksquare$

> [!IMPORTANT] 推论 5.25
> PID 上的模平坦当且仅当无挠。

**证明.** 对 ${\mathfrak{a}} = (a)$，$a \ne 0$，同构 $R \cong {\mathfrak{a}}$ 把 ${\mathfrak{a}} \otimes M \to M$ 化为 $m \mapsto am$；它对一切 $a \ne 0$ 为单射恰是无挠。 $\blacksquare$

#### 例 5.26（${\mathbb{Q}}$ 平坦而不投射）

  ${\mathbb{Q}}$ 无挠，故平坦。可除群的同态像可除，而 ${\mathbb{Z}}$ 的可除子群只有 $0$，故 $\operatorname{Hom}_{\mathbb{Z}}({\mathbb{Q}}, {\mathbb{Z}}) = 0$。若 ${\mathbb{Q}}$ 投射，则 ${\mathbb{Q}}$ 是某个 ${\mathbb{Z}}^{(J)}$ 的直和项，某个坐标函数在 ${\mathbb{Q}}$ 上非零，矛盾。

> [!IMPORTANT] 定理 5.27（Lazard）
> 设 $R$ 交换。$R$-模 $M$ 平坦，当且仅当 $M$ 同构于有限生成自由模的某个滤余极限。

**证明要点.** 充分性已在上文说明。必要性分三步。第一步是**方程判据**（equational criterion）：$M$ 平坦当且仅当每个关系 $\sum_{i} f_i x_i = 0$（$f_i \in R$，$x_i \in M$）都是平凡的，即存在 $y_j \in M$ 与 $a_{ij} \in R$ 使 $x_i = \sum_j a_{ij}y_j$ 且对每个 $j$ 有 $\sum_i f_i a_{ij} = 0$。第二步，对有限表现模 $R^n/N$ 中 $N$ 的有限个生成元逐个应用方程判据，得到：$M$ 平坦时，每个从有限表现模到 $M$ 的同态都经过某个有限生成自由模分解。第三步，任何模 $M$ 都是有限表现模 $R^J/N$ 的定向余极限，其中 $J$ 跑遍某个生成元族的有限子集，$N$ 跑遍 $R^J$ 与关系模之交的有限生成子模；取生成元族使 $M$ 的每个元素在其中出现无限多次，第二步给出的有限自由模可以实现为该系统中更大的一项，于是同构于有限自由模的项构成共尾子系统，$M$ 是它们的定向余极限。 $\blacksquare$

由定理 5.27，有限表现的平坦模 $M$ 是投射模：写 $M = \operatorname{colim} F_i$，$F_i$ 有限生成自由；$M$ 有限表现时 $\operatorname{Hom}_R(M, -)$ 与滤余极限交换，故 $\mathrm{id}_M$ 经某个 $F_i \to M$ 分解，$M$ 是 $F_i$ 的直和项。结合定理 5.17，Noether 局部环上的有限生成平坦模是自由模。

> [!WARNING] 自由、投射、平坦、无挠之间的严格包含
> 一般地，自由 $\Rightarrow$ 投射 $\Rightarrow$ 平坦 $\Rightarrow$ 无挠（整环上），每个箭头都不可逆，且失效各有其度量。(1) 投射不自由：例 5.16 中的理想 ${\mathfrak{p}}$，障碍是类群中的非零元 $[{\mathfrak{p}}]$；$M_n(k)$ 上的列空间 $k^n$，障碍是维数不被 $n^2$ 整除。(2) 平坦不投射：${\mathbb{Q}}$ 是平坦 ${\mathbb{Z}}$-模，但由第 5.3 节，$\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Q}}, {\mathbb{Z}}) \ne 0$，而投射模的 $\operatorname{Ext}^1$ 全为零。(3) 无挠不平坦：在 $R = k[x, y]$ 中，${\mathfrak{m}} = (x, y)$ 无挠。令 $c_x(f)$、$c_y(f)$ 分别为 $f$ 中单项式 $x$、$y$ 的系数，$\beta(f, g) = c_x(f)\, c_y(g) \in k$。因 ${\mathfrak{m}}$ 中元素常数项为零，$c_x(rf) = r(0)c_x(f)$，$c_y(rg) = r(0)c_y(g)$，故 $\beta$ 是 $R$-双线性的（$R$ 经 $r \mapsto r(0)$ 作用于 $k$），诱导 ${\mathfrak{m}} \otimes_R {\mathfrak{m}} \to k$，把 $x \otimes y - y \otimes x$ 映为 $1$。于是 $x \otimes y - y\otimes x \ne 0$，但它在 $R \otimes_R {\mathfrak{m}} = {\mathfrak{m}}$ 中的像是 $xy - yx = 0$。由理想判据，${\mathfrak{m}}$ 不平坦。

## 5.3 Tor 与 Ext 的计算

### 5.3.1 投射分解与导出函子

$M$ 的**投射分解**（projective resolution）是正合列 $\cdots \to P_2 \to P_1 \to P_0 \to M \to 0$，其中各 $P_i$ 投射，记作 $P_\bullet \to M$；对偶地，$N$ 的**内射分解**（injective resolution）是正合列 $0 \to N \to I^0 \to I^1 \to \cdots$，各 $I^j$ 内射。取自由模逐次覆盖核可得投射分解；由命题 5.21 逐次嵌入余核可得内射分解。以下用到卷一·第 10 章中复形、同调、链同伦与蛇引理的基本事实。

> [!IMPORTANT] 引理 5.28（比较定理）
> 设 $\cdots \to P_1 \to P_0 \to M \to 0$ 是复形且各 $P_i$ 投射，$\cdots \to Q_1 \to Q_0 \to M' \to 0$ 正合，$\varphi\colon M \to M'$。则存在与 $\varphi$ 相容的链映射 $\varphi_\bullet\colon P_\bullet \to Q_\bullet$，且任意两个这样的链映射链同伦。

**证明.** $P_0$ 投射，$Q_0 \to M'$ 满，故 $P_0 \to M \to M'$ 提升为 $\varphi_0$。设已构造 $\varphi_0, \dots, \varphi_i$。复合 $P_{i+1} \to P_i \to Q_i$ 映入 $Q_i \to Q_{i-1}$ 的核（$i = 0$ 时为 $Q_0 \to M'$ 的核），由正合性它等于 $Q_{i+1}$ 的像，再由 $P_{i+1}$ 投射提升得 $\varphi_{i+1}$。同伦：设 $\gamma = \varphi_\bullet - \psi_\bullet$ 与零映射相容，则 $\gamma_0$ 映入 $\operatorname{ker}(Q_0 \to M') = \operatorname{im}(Q_1 \to Q_0)$，提升得 $h_0\colon P_0 \to Q_1$；$\gamma_1 - h_0 d$ 映入 $\operatorname{ker}(Q_1 \to Q_0)$，提升得 $h_1$，使 $\gamma_1 = d h_1 + h_0 d$；如此继续。 $\blacksquare$

> [!NOTE] 定义 5.29（$\operatorname{Ext}$ 与 $\operatorname{Tor}$）
> 取投射分解 $P_\bullet \to M$。定义
>
> $$
> \operatorname{Ext}^n_R(M, N) = H^n(\operatorname{Hom}_R(P_\bullet, N)), \qquad \operatorname{Tor}_n^R(M, N) = H_n(P_\bullet \otimes_R N),
> $$
>
>   后者设 $R$ 交换（一般情形 $M$ 取右模）。由比较定理，不同分解给出的结果之间有典范同构，且两者都是两个变量的函子；它们分别是 $\operatorname{Hom}_R(-, N)$ 的右导出函子与 $-\otimes_R N$ 的左导出函子（一般导出函子构造见卷一·第 10 章）。

> [!IMPORTANT] 定理 5.30（$\operatorname{Ext}$ 与 $\operatorname{Tor}$ 的基本性质）
> 1. $\operatorname{Ext}^0_R(M, N) = \operatorname{Hom}_R(M, N)$，$\operatorname{Tor}_0^R(M, N) = M \otimes_R N$。
> 2. 短正合列 $0 \to N' \to N \to N'' \to 0$ 给出长正合列
>
> $$
> \begin{gathered}
> 0 \to \operatorname{Hom}_R(M, N') \to \operatorname{Hom}_R(M, N) \to \operatorname{Hom}_R(M, N'') \\
>       \to \operatorname{Ext}^1_R(M, N') \to \operatorname{Ext}^1_R(M, N) \to \cdots;
> \end{gathered}
> $$
>
>     第一变量的短正合列给出方向相反的长正合列；$\operatorname{Tor}$ 在每个变量上有类似的长正合列。
> 3. （平衡性）若 $N \to I^\bullet$ 是内射分解，则 $\operatorname{Ext}^n_R(M, N) \cong H^n(\operatorname{Hom}_R(M, I^\bullet))$；$R$ 交换时 $\operatorname{Tor}^R_n(M, N) \cong \operatorname{Tor}_n^R(N, M)$，且可用 $N$ 的平坦分解计算。
> 4. $P$ 投射 $\iff$ $\operatorname{Ext}^1_R(P, -) = 0$；$I$ 内射 $\iff$ $\operatorname{Ext}^1_R(R/{\mathfrak{a}}, I) = 0$ 对一切左理想 ${\mathfrak{a}}$ 成立；$M$ 平坦 $\iff$ $\operatorname{Tor}_1^R(R/{\mathfrak{a}}, M) = 0$ 对一切理想 ${\mathfrak{a}}$ 成立，且 $\operatorname{Tor}_1^R(R/{\mathfrak{a}}, M) \cong \operatorname{ker}({\mathfrak{a}} \otimes_R M \to M)$。
> 5. （维数移位）若 $0 \to K \xrightarrow{\iota} P \to M \to 0$ 正合且 $P$ 投射，则 $\operatorname{Ext}^1_R(M, N) \cong \operatorname{coker}(\iota^*\colon \operatorname{Hom}_R(P, N) \to \operatorname{Hom}_R(K, N))$，且 $\operatorname{Ext}^{n+1}_R(M, N) \cong \operatorname{Ext}^n_R(K, N)$（$n \ge 1$）。

**证明要点.** (1) 由 $\operatorname{Hom}_R(-, N)$ 左正合与 $-\otimes_R N$ 右正合。(2) 各 $P_i$ 投射，故 $0 \to \operatorname{Hom}(P_\bullet, N') \to \operatorname{Hom}(P_\bullet, N) \to \operatorname{Hom}(P_\bullet, N'') \to 0$ 是复形的短正合列，用蛇引理得长正合列；第一变量的情形先用马蹄引理构造相容的投射分解，再同样处理。(3) 考虑双复形 $\operatorname{Hom}(P_\bullet, I^\bullet)$ 或 $P_\bullet \otimes Q_\bullet$：其行与列除边缘外都正合，沿两个方向的“之字形”追踪给出两种同调之间的典范同构。(4) 与 (5) 由长正合列：对 $0 \to K \to F \to P \to 0$，$\operatorname{Ext}^1(P, K) = 0$ 使 $\mathrm{id}_K$ 延拓到 $F$，序列分裂；对 $0 \to {\mathfrak{a}} \to R \to R/{\mathfrak{a}} \to 0$，$\operatorname{Ext}^1(R/{\mathfrak{a}}, I) = 0$ 恰是 Baer 判准的条件，而 $\operatorname{Tor}_1(R, M) = 0$ 给出 $\operatorname{Tor}_1(R/{\mathfrak{a}}, M) \cong \operatorname{ker}({\mathfrak{a}} \otimes M \to M)$，再用定理 5.24。 $\blacksquare$

$M$ 的**投射维数**（projective dimension）$\operatorname{pd}_R M$ 是其投射分解的最小长度（不存在有限长投射分解时记为 $\infty$），环的**整体维数**（global dimension）$\operatorname{gl.dim} R = \sup_M \operatorname{pd}_R M$。由维数移位，$\operatorname{pd}_R M \le n$ 当且仅当 $\operatorname{Ext}^{n+1}_R(M, -) = 0$。若 $R$ 为 PID，由定理 5.2 与注 5.3，每个模有长度 $\le 1$ 的自由分解 $0 \to K \to F \to M \to 0$，故 $\operatorname{gl.dim} R \le 1$，$n \ge 2$ 时 $\operatorname{Ext}^n_R$ 与 $\operatorname{Tor}_n^R$ 恒为零。深度、投射维数与 Auslander–Buchsbaum 公式见第 10 章。

### 5.3.2 显式计算：${\mathbb{Z}}$、$k[x]/(x^2)$ 与 $M_n(k)$

#### 例 5.31（${\mathbb{Z}}$ 上的 $\operatorname{Tor}$ 与 $\operatorname{Ext}$）

  对阿贝尔群 $N$，记 $N[m] = \{x \in N : mx = 0\}$。${\mathbb{Z}}/m$ 的自由分解为 $0 \to {\mathbb{Z}} \xrightarrow{m} {\mathbb{Z}} \to {\mathbb{Z}}/m \to 0$，因此
  
$$
\operatorname{Tor}_1^{\mathbb{Z}}({\mathbb{Z}}/m, N) \cong N[m], \qquad \operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/m, N) \cong N/mN,
$$

  而 $\operatorname{Tor}_0 = N/mN$，$\operatorname{Ext}^0 = N[m]$，$n \ge 2$ 时全为零。取 $N = {\mathbb{Z}}/n$，$d = \gcd(m, n)$，则 $({\mathbb{Z}}/n)[m] = (n/d){\mathbb{Z}}/n{\mathbb{Z}} \cong {\mathbb{Z}}/d$ 且 $({\mathbb{Z}}/n)/m({\mathbb{Z}}/n) \cong {\mathbb{Z}}/d$，于是
  
$$
{\mathbb{Z}}/m \otimes {\mathbb{Z}}/n \cong \operatorname{Hom}({\mathbb{Z}}/m, {\mathbb{Z}}/n) \cong \operatorname{Tor}_1^{\mathbb{Z}}({\mathbb{Z}}/m, {\mathbb{Z}}/n) \cong \operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/m, {\mathbb{Z}}/n) \cong {\mathbb{Z}}/d.
$$

  又 $\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/m, {\mathbb{Z}}) \cong {\mathbb{Z}}/m$。由可加性，若有限生成阿贝尔群 $G$ 的秩为 $r$、不变因子为 $d_1, \dots, d_t$，则
  
$$
\operatorname{Tor}_1^{\mathbb{Z}}(G, {\mathbb{Z}}/n) \cong \operatorname{Ext}^1_{\mathbb{Z}}(G, {\mathbb{Z}}/n) \cong \textstyle\bigoplus_i {\mathbb{Z}}/\gcd(d_i, n),
$$

  $\operatorname{Hom}(G, {\mathbb{Z}}) \cong {\mathbb{Z}}^r$，$\operatorname{Ext}^1_{\mathbb{Z}}(G, {\mathbb{Z}}) \cong \bigoplus_i {\mathbb{Z}}/d_i$。后者有内在解释：对 $0 \to {\mathbb{Z}} \to {\mathbb{Q}} \to {\mathbb{Q}}/{\mathbb{Z}} \to 0$ 用 $\operatorname{Hom}(G_{\mathrm{tors}}, -)$，因 ${\mathbb{Q}}$ 内射且 $\operatorname{Hom}(G_{\mathrm{tors}}, {\mathbb{Q}}) = 0$，得 $\operatorname{Ext}^1_{\mathbb{Z}}(G_{\mathrm{tors}}, {\mathbb{Z}}) \cong G_{\mathrm{tors}}^\vee$，这就是命题 5.10 中的对偶。一般 PID 上用 $0 \to R \to K \to K/R \to 0$（$K$ 可除，因而内射）同理得 $\operatorname{Ext}^1_R(T, R) \cong T^\vee$。

#### 例 5.32（$k[x]/(x^2)$ 上的周期分解）

  设 $A = k[x]/(x^2) = k \oplus k\varepsilon$，$\varepsilon = \bar x$。乘 $\varepsilon$ 把 $a + b\varepsilon$ 映为 $a\varepsilon$，故其核与像都是 $k\varepsilon$。于是
  
$$
\cdots \xrightarrow{\varepsilon} A \xrightarrow{\varepsilon} A \xrightarrow{\varepsilon} A \to k \to 0
$$

  是 $k = A/(\varepsilon)$ 的周期自由分解。张量 $k$ 或取 $\operatorname{Hom}_A(-, k)$ 后所有微分为零，故对一切 $n \ge 0$
  
$$
\operatorname{Tor}_n^A(k, k) \cong k, \qquad \operatorname{Ext}^n_A(k, k) \cong k.
$$

  因此 $\operatorname{pd}_A k = \infty$，$\operatorname{gl.dim} A = \infty$。对照 $k[x]$：分解 $0 \to k[x] \xrightarrow{x} k[x] \to k \to 0$ 给出 $\operatorname{pd} k = 1$。另一方面，$\operatorname{Hom}_A(-, A)$ 作用于上述分解得复形 $A \xrightarrow{\varepsilon} A \xrightarrow{\varepsilon} \cdots$，其 $n \ge 1$ 次上同调为 $\operatorname{ker}\varepsilon/\operatorname{im}\varepsilon = 0$，即 $\operatorname{Ext}^n_A(k, A) = 0$。$A$ 的理想只有 $0$、$(\varepsilon)$、$A$，相应的 $A/{\mathfrak{a}}$ 为 $A$、$k$、$0$，它们与 $A$ 的 $\operatorname{Ext}^1$ 都为零；由定理 5.30(4)，$A$ 作为自身上的模是内射模：局部环 $A$ 自身既投射又内射，而剩余域 $k$ 两者都不是。

对第三个试水模型 $R = M_n(k)$：它是半单环（第 4.2 节），每个模是单模 $k^n$ 的直和，每个短正合列都分裂，故每个模既投射又内射，$\operatorname{Ext}^m_R = 0$（$m \ge 1$），$\operatorname{gl.dim} R = 0$。三个模型的整体维数依次为 $\operatorname{gl.dim} {\mathbb{Z}} = 1$、$\operatorname{gl.dim} k[x]/(x^2) = \infty$、$\operatorname{gl.dim} M_n(k) = 0$。

### 5.3.3 $\operatorname{Ext}^1$ 与模扩张

$M$ 被 $N$ 的**扩张**（extension）是短正合列 $0 \to N \xrightarrow{\alpha} E \xrightarrow{\beta} M \to 0$。两个扩张称为等价，若存在同态 $E \to E'$ 使相应图表交换；由五引理这样的同态是同构。

> [!IMPORTANT] 定理 5.33（$\operatorname{Ext}^1$ 分类扩张）
> $M$ 被 $N$ 的扩张的等价类与 $\operatorname{Ext}^1_R(M, N)$ 的元素一一对应，分裂扩张对应 $0$。

**证明.** 取正合列 $0 \to K \xrightarrow{\iota} P \xrightarrow{\pi} M \to 0$，$P$ 投射。由定理 5.30(5)，$\operatorname{Ext}^1_R(M, N) \cong \operatorname{Hom}_R(K, N)/\iota^*\operatorname{Hom}_R(P, N)$。

  **从扩张到类。**给定扩张 $E$，由 $P$ 投射取 $g\colon P \to E$ 使 $\beta g = \pi$。则 $\beta g \iota = 0$，故 $g\iota = \alpha f$，$f\colon K \to N$ 唯一：
  
```mermaid
flowchart LR
    n0_0["0"]
    n0_1["K"]
    n0_2["P"]
    n0_3["M"]
    n0_4["0"]
    n1_0["0"]
    n1_1["N"]
    n1_2["E"]
    n1_3["M"]
    n1_4["0"]
    n0_0 --> n0_1
    n0_1 -->|"ι"| n0_2
    n0_1 -->|"f"| n1_1
    n0_2 -->|"π"| n0_3
    n0_2 -->|"g"| n1_2
    n0_3 --> n0_4
    n0_3 --- n1_3
    n1_0 --> n1_1
    n1_1 -->|"α"| n1_2
    n1_2 -->|"β"| n1_3
    n1_3 --> n1_4
```

  另取 $g'$，则 $\beta(g' - g) = 0$，$g' - g = \alpha h$，$h\colon P \to N$，相应 $f' - f = h\iota \in \iota^*\operatorname{Hom}(P, N)$。若 $\phi\colon E \to E'$ 是扩张的等价，则 $\phi g$ 是 $E'$ 中的提升，且 $\phi g\iota = \phi\alpha f = \alpha' f$，故等价的扩张给出同一个类。记所得之类为 $\Theta(E) = [f]$。

  **从类到扩张。**对 $f\colon K \to N$，令 $E_f = (N \oplus P)/\{(f(k), -\iota(k)) : k \in K\}$（推出），$\alpha(n) = [(n, 0)]$，$\beta[(n, p)] = \pi(p)$。$\beta$ 良定义且满；若 $(n, 0) = (f(k), -\iota(k))$，则 $\iota(k) = 0$，$k = 0$，$n = 0$，故 $\alpha$ 单；若 $\pi(p) = 0$，则 $p = \iota(k)$，$[(n, p)] = [(n + f(k), 0)]$，故 $\operatorname{ker}\beta = \operatorname{im}\alpha$。取 $g(p) = [(0, p)]$ 得 $\Theta(E_f) = [f]$，故 $\Theta$ 是满射。若 $f' = f + h\iota$，则 $(n, p) \mapsto [(n + h(p), p)]$ 诱导等价 $E_{f'} \to E_f$。对任一扩张 $E$ 及满足 $g\iota = \alpha f$ 的 $g$，映射 $(n, p) \mapsto \alpha(n) + g(p)$ 消去 $(f(k), -\iota(k))$，诱导与 $\alpha, \beta$ 相容的 $E_f \to E$，即 $E$ 与 $E_f$ 等价。因此 $\Theta(E) = \Theta(E')$ 时 $E$ 与 $E'$ 等价于同一个 $E_f$，$\Theta$ 是单射。若 $E$ 有截面 $\sigma$，取 $g = \sigma\pi$，则 $g\iota = 0$，$\Theta(E) = 0$；而 $E_0 = N \oplus M$ 分裂。 $\blacksquare$

在此对应下，$\operatorname{Ext}^1$ 的加法对应扩张的 **Baer 和**（Baer sum）：对扩张 $E_1, E_2$，先沿对角线 $M \to M \oplus M$ 拉回 $E_1 \oplus E_2$，再沿加法映射 $N \oplus N \to N$ 推出。更高阶地，$\operatorname{Ext}^n_R(M, N)$（$n \ge 1$）分类长度为 $n$ 的正合列 $0 \to N \to Z_{n-1} \to \cdots \to Z_0 \to M \to 0$ 在适当等价关系下的类（Yoneda 描述），拼接正合列给出乘积 $\operatorname{Ext}^j \times \operatorname{Ext}^i \to \operatorname{Ext}^{i+j}$。在导出范畴中 $\operatorname{Ext}^n_R(M, N) = \operatorname{Hom}_{D(R)}(M, N[n])$（卷一·第 17 章）。第 6 章把群上同调定义为 $H^n(G, M) = \operatorname{Ext}^n_{{\mathbb{Z}}[G]}({\mathbb{Z}}, M)$，并给出其低次群用交叉同态与群扩张的解释。

#### 例 5.34（${\mathbb{Z}}/p$ 被 ${\mathbb{Z}}/p$ 的扩张）

  $\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/p, {\mathbb{Z}}/p) \cong {\mathbb{Z}}/p$。对 $c \in ({\mathbb{Z}}/p)^\times$，扩张 $E_c\colon 0 \to {\mathbb{Z}}/p \xrightarrow{1 \mapsto cp} {\mathbb{Z}}/p^2 \to {\mathbb{Z}}/p \to 0$ 的类可如下计算：取 $P = {\mathbb{Z}}$，$K = p{\mathbb{Z}}$，$g(1) = 1$，则 $g(p) = p = \alpha(c^{-1})$，故 $\Theta(E_c)$ 是 $p \mapsto c^{-1}$ 的类。因此 $E_1, \dots, E_{p-1}$ 两两不等价，连同分裂扩张恰好是 $p$ 个类。

> [!WARNING] 扩张的等价不同于中间项的同构
> 例 5.34 中 $p - 1$ 个非分裂扩张的中间项都是 ${\mathbb{Z}}/p^2$，作为扩张却两两不等价：$\operatorname{Ext}^1$ 记录的是 $N$ 如何嵌入、$M$ 如何作为商，而不仅是 $E$ 的同构类。另一方面，$\operatorname{Ext}^1$ 也检测非有限生成模的现象：由 $0 \to {\mathbb{Z}} \to {\mathbb{Q}} \to {\mathbb{Q}}/{\mathbb{Z}} \to 0$ 得正合列 $\operatorname{Hom}({\mathbb{Q}}, {\mathbb{Q}}) \to \operatorname{Hom}({\mathbb{Q}}, {\mathbb{Q}}/{\mathbb{Z}}) \to \operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Q}}, {\mathbb{Z}}) \to \operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Q}}, {\mathbb{Q}}) = 0$。同态 ${\mathbb{Q}} \to {\mathbb{Q}}/{\mathbb{Z}}$ 由相容的 $\phi(1/n!)$ 决定，第 $n$ 步有 $n$ 种选择，故 $\operatorname{Hom}({\mathbb{Q}}, {\mathbb{Q}}/{\mathbb{Z}})$ 不可数，而 $\operatorname{Hom}({\mathbb{Q}}, {\mathbb{Q}}) \cong {\mathbb{Q}}$ 可数，所以 $\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Q}}, {\mathbb{Z}}) \ne 0$。这正是 ${\mathbb{Q}}$ 不投射的同调表述。

### 5.3.4 万有系数定理

> [!IMPORTANT] 定理 5.35（万有系数定理）
> 设 $R$ 为 PID，$C_\bullet$ 为自由 $R$-模的链复形，$G$ 为 $R$-模。则有自然的短正合列
>
> $$
> \begin{gathered}
> 0 \to H_n(C) \otimes_R G \to H_n(C \otimes_R G) \\
>     \to \operatorname{Tor}_1^R(H_{n-1}(C), G) \to 0,
> \end{gathered}
> $$
>
>
> $$
> \begin{gathered}
> 0 \to \operatorname{Ext}^1_R(H_{n-1}(C), G) \to H^n(\operatorname{Hom}_R(C, G)) \\
>     \to \operatorname{Hom}_R(H_n(C), G) \to 0,
> \end{gathered}
> $$
>
>   且二者都分裂（分裂不自然）。

**证明要点.** 记 $Z_n = \operatorname{ker} d_n$，$B_{n-1} = \operatorname{im} d_n \subseteq C_{n-1}$。$B_{n-1}$ 是自由模的子模，在 PID 上自由，故 $0 \to Z_n \to C_n \to B_{n-1} \to 0$ 分裂，张量 $G$ 后仍正合。把它看作复形的短正合列（$Z_\bullet$ 与 $B_\bullet$ 的微分为零），长正合列的连接映射由包含 $B_n \otimes G \to Z_n \otimes G$ 诱导。再用自由分解 $0 \to B_n \to Z_n \to H_n(C) \to 0$ 识别其核与余核为 $\operatorname{Tor}_1(H_n(C), G)$ 与 $H_n(C) \otimes G$。上同调的情形用 $\operatorname{Hom}(-, G)$ 同样处理。 $\blacksquare$

例如实射影平面的胞腔链复形为 $0 \to {\mathbb{Z}} \xrightarrow{2} {\mathbb{Z}} \xrightarrow{0} {\mathbb{Z}} \to 0$（次数 $2, 1, 0$），$H_1 = {\mathbb{Z}}/2$，$H_2 = 0$。系数 ${\mathbb{Z}}/2$ 时 $H_2(C \otimes {\mathbb{Z}}/2) = {\mathbb{Z}}/2 \cong \operatorname{Tor}_1^{\mathbb{Z}}({\mathbb{Z}}/2, {\mathbb{Z}}/2)$；整系数上同调 $H^2 = {\mathbb{Z}}/2 \cong \operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/2, {\mathbb{Z}})$。其在奇异同调与奇异上同调中的对应版本及拓扑应用见卷五·第 10 章。

### 5.3.5 代数 $K$-理论导引：$K_0, K_1, K_2$ 与高阶 $K$-群

第 5.2 节表明，有限生成投射模未必自由（如 Dedekind 整环中的非主理想与 $M_n(k)$ 上的列空间）；更进一步，可逆矩阵也未必能分解为初等矩阵之积。代数 $K$-理论将投射模的分类、一般线性群的交换化以及初等矩阵之间的万有关系组织成一列同调不变量 $K_0(R), K_1(R), K_2(R), \dots$。

> [!NOTE] 定义 5.36（Grothendieck 群 $K_0(R)$）
> 设 $R$ 为含幺环，$\mathbf{Proj}(R)$ 为有限生成投射左 $R$-模构成的范畴。定义 $R$ 的**零阶 $K$-群**（Grothendieck 群）$K_0(R)$ 为由同构类 $[P]$（$P \in \mathbf{Proj}(R)$）生成、满足关系 $[P \oplus Q] = [P] + [Q]$ 的交换群（由于投射模的短正合列皆分裂，这等价于对每条短正合列 $0 \to P' \to P \to P'' \to 0$ 施加 $[P] = [P'] + [P'']$）。

由群完备化的性质，在 $K_0(R)$ 中 $[P] = [Q]$ 当且仅当存在 $m \ge 0$ 使 $P \oplus R^m \cong Q \oplus R^m$（称 $P$ 与 $Q$ **稳定同构**）。对秩良定义的环，记**约化 $K_0$-群** $\widetilde{K}_0(R) \coloneqq K_0(R)/\langle [R] \rangle$（连通交换环上即 $\operatorname{ker}(\operatorname{rank} \colon K_0(R) \to {\mathbb{Z}})$）。典型例子如下：

- 域、除环、交换局部环（定理 5.17）、PID（定理 5.2）以及多项式环 $k[x_1, \dots, x_n]$（Quillen–Suslin 定理）上有限生成投射模皆自由，故 $K_0(R) \cong {\mathbb{Z}}$，$\widetilde{K}_0(R) = 0$。
- 若 $R$ 为 Dedekind 整环，顶外幂（行列式）诱导群同构 $\widetilde{K}_0(R) \xrightarrow{\sim} \operatorname{Pic}(R) \cong \operatorname{Cl}(R)$，于是 $K_0(R) \cong {\mathbb{Z}} \oplus \operatorname{Cl}(R)$（例如例 5.16 中 ${\mathbb{Z}}[\sqrt{-5}]$ 有 $K_0 \cong {\mathbb{Z}} \oplus {\mathbb{Z}}/2$，衔接卷六·第 1 章与第 11 章的 Picard 群 $\operatorname{Pic}(R)$）。
- $K_0$ 是 Morita 不变量（第 4.2 节定理 4.26）：$K_0(M_n(R)) \cong K_0(R)$，例如 $K_0(M_n(k)) \cong {\mathbb{Z}}$ 由列空间 $[k^n]$ 生成。

为构造 $K_1(R)$，沿嵌入 $A \mapsto \left(\begin{smallmatrix} A & 0 \\ 0 & 1 \end{smallmatrix}\right)$ 取稳定一般线性群 $\mathrm{GL}(R) \coloneqq \varinjlim \mathrm{GL}_n(R)$，并记 $E_n(R) \le \mathrm{GL}_n(R)$ 为初等矩阵 $e_{ij}(r) \coloneqq I + r E_{ij}$（$i \ne j$，$r \in R$）生成的子群，$E(R) \coloneqq \varinjlim E_n(R)$。

> [!IMPORTANT] 引理 5.37（Whitehead 引理）
> 对任意含幺环 $R$，初等子群 $E(R)$ 恰为 $\mathrm{GL}(R)$ 的换位子群：$E(R) = [\mathrm{GL}(R), \mathrm{GL}(R)]$；特别地 $E(R)$ 是完满群（$[E(R), E(R)] = E(R)$）。

**证明.** 对两两不同的指标 $i, j, l$（$n \ge 3$）有换位子关系 $[e_{il}(r), e_{lj}(1)] = e_{ij}(r)$，故 $E(R) \subseteq [E(R), E(R)] \subseteq [\mathrm{GL}(R), \mathrm{GL}(R)]$。反之，对任意 $A \in \mathrm{GL}_n(R)$，令
  
$$
\begin{aligned}
      W(A) &\coloneqq
      \begin{pmatrix} I & A \\ 0 & I \end{pmatrix}
      \begin{pmatrix} I & 0 \\ -A^{-1} & I \end{pmatrix}
      \begin{pmatrix} I & A \\ 0 & I \end{pmatrix} \\
      &= \begin{pmatrix} 0 & A \\ -A^{-1} & 0 \end{pmatrix} \in E_{2n}(R),
    \end{aligned}
$$

  则 $\operatorname{diag}(A, A^{-1}) = W(A) W(-I) \in E_{2n}(R)$。因而对任意 $A, B \in \mathrm{GL}_n(R)$，
  
$$
\begin{aligned}
      \operatorname{diag}\bigl(ABA^{-1}B^{-1}, I\bigr)
      &= \operatorname{diag}(A, A^{-1})\operatorname{diag}(B, B^{-1}) \\
      &\quad \cdot \operatorname{diag}\bigl((BA)^{-1}, BA\bigr) \in E_{2n}(R),
    \end{aligned}
$$

  故 $[\mathrm{GL}(R), \mathrm{GL}(R)] \subseteq E(R)$。 $\blacksquare$

> [!NOTE] 定义 5.38（Whitehead 群 $K_1(R)$、Steinberg 群与 Milnor $K_2(R)$）
> 1. 定义**一阶 $K$-群**（Whitehead 群）为 $K_1(R) \coloneqq \mathrm{GL}(R)/E(R) = \mathrm{GL}(R)^{\mathrm{ab}}$。当 $R$ 交换时，行列式给出可裂满射 $\det \colon K_1(R) \twoheadrightarrow R^\times$，于是 $K_1(R) \cong R^\times \oplus SK_1(R)$，其中 $SK_1(R) \coloneqq \mathrm{SL}(R)/E(R)$；对域与欧氏整环（如 ${\mathbb{Z}}, k[x]$）有 $SK_1(R) = 0$，故 $K_1(k) \cong k^\times$、$K_1({\mathbb{Z}}) \cong \{\pm 1\}$。对除环 $D$，$K_1(D) \cong D^\times/[D^\times, D^\times]$（Dieudonné 行列式）。
> 2. 对 $n \ge 3$，定义 **Steinberg 群**（Steinberg group）$\mathrm{St}_n(R)$ 为由生成元 $x_{ij}(r)$（$1 \le i \ne j \le n$，$r \in R$）受以下初等关系生成的群：
>
> $$
> \begin{gathered}
> x_{ij}(r)x_{ij}(s) = x_{ij}(r + s), \\
>       [x_{ij}(r), x_{kl}(s)] = \begin{cases}
>         x_{il}(rs), & j = k,\ i \ne l, \\
>         1, & j \ne k,\ i \ne l.
>       \end{cases}
> \end{gathered}
> $$
>
>     令 $\mathrm{St}(R) \coloneqq \varinjlim \mathrm{St}_n(R)$，满同态 $\phi \colon \mathrm{St}(R) \twoheadrightarrow E(R)$（$x_{ij}(r) \mapsto e_{ij}(r)$）是完满群 $E(R)$ 的万有中心扩张。定义 **Milnor $K_2$-群**为
>
> $$
> \begin{aligned}
>         K_2(R) &\coloneqq \operatorname{ker}\bigl(\phi \colon \mathrm{St}(R) \twoheadrightarrow E(R)\bigr) \\
>         &= Z(\mathrm{St}(R)) \cong H_2(E(R), {\mathbb{Z}}).
>       \end{aligned}
> $$

对域 $F$，**Matsumoto 定理**给出 $K_2(F)$ 的纯算术展示：它由双线性**Steinberg 符号** $\{u, v\}$（$u, v \in F^\times$）生成，受 Steinberg 关系 $\{u, 1 - u\} = 1$（$u \ne 0, 1$）约束（即与 Milnor $K$-群 $K_2^M(F)$ 一致）。据此有 $K_2({\mathbb{F}}_q) = 0$，$K_2({\mathbb{Z}}) \cong {\mathbb{Z}}/2$（由 $\{-1, -1\}$ 生成），而 Tate 定理给出 $K_2({\mathbb{Q}}) \cong \{\pm 1\} \oplus \bigoplus_{p \text{ 奇素数}} {\mathbb{F}}_p^\times$（其分解蕴含二次互反律）。更深刻地，**Merkurjev–Suslin 定理**断言：若 $n$ 在域 $F$ 中可逆且 $F$ 含 $n$ 次本原单位根 $\zeta_n$，则范数剩余同态诱导同构

$$
K_2(F)/n K_2(F) \xrightarrow{\;\sim\;} \operatorname{Br}_n(F),
$$

将 $\{a, b\}$ 映至循环代数类（$n = 2$ 时即第 4.2 节四元数代数 $[(a, b)_F] \in \operatorname{Br}_2(F)$，并与第 1.2 节的 Hasse–Witt / Clifford 不变量直接对接）。

> **注 5.39（高阶代数 $K$-群：Quillen $+$-构造与 $Q$-构造）**：
  为统一定义任意阶的代数 $K$-群 $K_n(R)$（$n \ge 0$），Quillen 给出了两种等价的拓扑–范畴构造。(1) **$+$-构造**：在分类空间 $B\mathrm{GL}(R)$（卷五·第 14 章）上粘贴 $2$-胞腔与 $3$-胞腔以杀去完满正规子群 $E(R) \trianglelefteq \pi_1(B\mathrm{GL}(R))$ 而不改变整同调，所得空间记为 $B\mathrm{GL}(R)^+$，令 $K_n(R) \coloneqq \pi_n(B\mathrm{GL}(R)^+)$（$n \ge 1$），它在 $n = 1, 2$ 时分别复原 $K_1(R)$ 与 $K_2(R) \cong H_2(E(R), {\mathbb{Z}})$。(2) **$Q$-构造**：对任意正合范畴 $\mathcal{E}$（如 $\mathbf{Proj}(R)$ 或概形上的凝聚层范畴），构造范畴 $Q\mathcal{E}$ 将可容许单射与满射编入态射，令 $K_n(\mathcal{E}) \coloneqq \pi_{n+1}(BQ\mathcal{E}, 0)$（$n \ge 0$）。借助 $Q$-构造，Quillen 算出有限域的高阶 $K$-群：$K_{2i}({\mathbb{F}}_q) = 0$、$K_{2i-1}({\mathbb{F}}_q) \cong {\mathbb{Z}}/(q^i - 1)$（$i \ge 1$），并建立了局部化长正合列，使代数 $K$-理论成为连接算术几何、拓扑与同调代数的统一框架。

## 5.4 形式化与符号镜像

### 5.4.1 Lean 4：模、自由模与投射模

——

#### 数值与代码镜像：Lean 4 / Mathlib：Module、Module.Free 与 Module.Projective

在 Mathlib 中，`Module R M` 表示加法交换幺半群 `M` 上满足分配律与结合律的 `R`-数乘结构，本章的左模即 `[AddCommGroup M] [Module R M]`。`Module.Free R M` 断言 `M` 在某个指标类型上有一组基。`Module.Projective R P` 的定义是：存在线性映射 $s$ 从 `P` 到以 `P` 的元素为基的自由模（有限支集函数模 `Finsupp P R`），且 $s$ 是典范满射的右逆；这正是命题 5.14 中的条件 (d)。下面的代码陈述四个事实：自由模投射（对应 (d)$\Rightarrow$(a)），$R \times R$ 投射，域上向量空间投射，以及投射模的提升性质。

```lean
import Mathlib

-- 记号约定：R 为环，P M N 为 R 上的左模
variable (R : Type) [Ring R] (P M N : Type)
variable [AddCommGroup P] [Module R P] [AddCommGroup M] [Module R M]
variable [AddCommGroup N] [Module R N]

-- 自由模都是投射模：由类型类实例推出
example [Module.Free R P] : Module.Projective R P := inferInstance

-- 两个自由模之积自由，因而 R x R 是投射模
example : Module.Projective R (Prod R R) := inferInstance

-- 域上的向量空间都有基，因而都是投射模
example (K V : Type) [Field K] [AddCommGroup V] [Module K V] :
    Module.Projective K V := inferInstance

-- 提升性质：g 沿满射 f 提升为 h，使 f 与 h 的复合等于 g
example [Module.Projective R P] (f : LinearMap (RingHom.id R) M N)
    (g : LinearMap (RingHom.id R) P N) (hf : Function.Surjective f) :
    exists h : LinearMap (RingHom.id R) P M, f.comp h = g :=
  Module.projective_lifting_property f g hf
```

  前三个 `example` 交给类型类推断：`Module.Free` 实例或者作为假设给出，或者由积与域的已有实例推出，再经“自由蕴含投射”的实例得到结论。最后一个直接引用库中的提升定理，其中 `LinearMap (RingHom.id R) M N` 是 $R$-线性映射类型的 ASCII 写法，`exists` 是存在量词。这些陈述没有触及 ${\mathbb{Z}}/n$ 不投射这类否定性结论，后者需要在库中构造具体的挠元论证。

——

### 5.4.2 SymPy：Smith 标准型与 $\operatorname{Tor}$/$\operatorname{Ext}$

——

#### 数值与代码镜像：Python / SymPy：由 Smith 标准型读出不变因子并计算 Tor 与 Ext

脚本处理三件事。(1) 对例 5.5 的关系矩阵 $A$ 调用 `smith_normal_decomp`，得到 $SAT = D$，读出 $G = {\mathbb{Z}}^3/A{\mathbb{Z}}^2$ 的不变因子与秩。(2) $0 \to {\mathbb{Z}}^2 \xrightarrow{A} {\mathbb{Z}}^3 \to G \to 0$ 是自由分解，故 $\operatorname{Tor}_1^{\mathbb{Z}}(G, {\mathbb{Z}}/n) = \operatorname{ker}(A \bmod n)$，$\operatorname{Ext}^1_{\mathbb{Z}}(G, {\mathbb{Z}}/n) = \operatorname{coker}(A^{\mathsf{T}} \bmod n)$；脚本对 $n = 2, \dots, 12$ 枚举计算其阶，并与例 5.31 的公式 $\prod_i \gcd(d_i, n)$ 比较，再由 $A^{\mathsf{T}}$ 的不变因子读出 $\operatorname{Ext}^1_{\mathbb{Z}}(G, {\mathbb{Z}})$。(3) 用一个有理可逆矩阵 $P$ 共轭 $J_2(0)\oplus J_2(0)$ 与 $J_2(0)\oplus J_1(0)\oplus J_1(0)$，在 ${\mathbb{Q}}[x]$ 上计算 $xI - N$ 的不变因子，复现第 5.1 节误区盒中的例子。

```python
from itertools import product
from math import gcd, prod
from sympy import Matrix, ZZ, QQ, symbols, eye, factor
from sympy.matrices.normalforms import smith_normal_decomp, invariant_factors

# 生成元 e1, e2, e3；矩阵 A 的两列是两条关系
A = Matrix([[2, 4], [2, -2], [4, 2]])
D, S, T = smith_normal_decomp(A, domain=ZZ)
print("S*A*T == D:", S * A * T == D, "| det S, det T:", S.det(), T.det())
d = [int(D[i, i]) for i in range(A.cols)]
print("invariant factors:", d, "| free rank:", A.rows - len(d))

def kernel_size(M, n):
    # 在 Z/n 上枚举，统计 M v = 0 的解的个数
    return sum(1 for v in product(range(n), repeat=M.cols)
               if all(c % n == 0 for c in M * Matrix(v)))

def cokernel_size(M, n):
    # 余核的阶：全空间的元素个数除以像的元素个数
    image = {tuple(c % n for c in M * Matrix(v))
             for v in product(range(n), repeat=M.cols)}
    return n ** M.rows // len(image)

ok = True
for n in range(2, 13):
    formula = prod(gcd(a, n) for a in d)
    tor1, ext1 = kernel_size(A, n), cokernel_size(A.T, n)
    ok = ok and tor1 == formula == ext1
    if n in (4, 6, 9):
        print(f"n={n}: |Tor1|={tor1}, |Ext1|={ext1}, prod gcd={formula}")
print("Tor1 and Ext1 formula hold for n=2..12:", ok)
print("Ext1(G, Z) invariant factors:", invariant_factors(A.T, domain=ZZ))

# 两个 4 阶幂零矩阵，用同一个可逆矩阵 P 共轭以隐去块结构
x = symbols("x")
def jordan0(sizes):
    return Matrix.diag(*[Matrix(s, s, lambda i, j: int(j == i + 1))
                         for s in sizes])
P = Matrix([[1, 2, 0, 1], [0, 1, 1, 0], [1, 0, 1, 1], [0, 1, 0, 1]])
print("det P:", P.det())
for sizes in ([2, 2], [2, 1, 1]):
    N = P * jordan0(sizes) * P.inv()
    f = invariant_factors(x * eye(4) - N, domain=QQ[x])
    print(sizes, "charpoly:", factor(N.charpoly(x).as_expr()),
          "| N^2 == 0:", N**2 == Matrix.zeros(4, 4),
          "| invariant factors:", [factor(g.as_expr()) for g in f])
```

  **运行结果**：第一行输出 `S*A*T == D: True | det S, det T: -1 1`，两个变换矩阵确为整数可逆矩阵；第二行给出 `invariant factors: [2, 6] | free rank: 1`，即 $G \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/6 \oplus {\mathbb{Z}}$，与例 5.5 的手算一致。对 $n = 4, 6, 9$，$|\operatorname{Tor}_1|$ 与 $|\operatorname{Ext}^1|$ 分别为 $4, 12, 3$，等于 $\gcd(2,n)\gcd(6,n)$；脚本报告公式对 $n = 2, \dots, 12$ 全部成立（`True`）。$A^{\mathsf{T}}$ 的不变因子为 `(2, 6)`，即 $\operatorname{Ext}^1_{\mathbb{Z}}(G, {\mathbb{Z}}) \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/6 \cong G_{\mathrm{tors}}$。最后，$P$ 的行列式为 $3$；两个共轭后的矩阵的特征多项式都是 `x**4`，平方都为零（最小多项式都是 $x^2$），而不变因子分别为 `[1, 1, x**2, x**2]` 与 `[1, x, x, x**2]`，故二者不相似。

——

> [!NOTE] 分类不变量账本与跨章联系
> - **完全不变量**：PID 上有限生成模在同构下由（秩，不变因子 $a_1 \mid \cdots \mid a_t$）完全分类，等价地由（秩，初等因子的多重集）分类；PID 上矩阵在相抵下由 Smith 标准型分类，可由行列式因子 $\Delta_k$ 算出；$M_n(k)$ 中矩阵在相似下由 $xI - A$ 的不变因子分类（有理标准型），$\chi_A$ 分裂时由初等因子分类（Jordan 标准型，第 1.1 节）；有限阿贝尔群由每个素数 $p$ 上的一个整数分拆分类。
> - **同调判据**：$P$ 投射 $\iff \operatorname{Ext}^1(P, -) = 0$；$I$ 内射 $\iff \operatorname{Ext}^1(R/{\mathfrak{a}}, I) = 0$（Baer）；$F$ 平坦 $\iff \operatorname{Tor}_1(R/{\mathfrak{a}}, F) = 0$（理想判据）；$\operatorname{pd} M \le n \iff \operatorname{Ext}^{n+1}(M, -) = 0$；$M$ 被 $N$ 的扩张由 $\operatorname{Ext}^1(M, N)$ 分类。
> - **障碍的度量与代数 $K$-理论**：投射不自由由 Grothendieck 群 $K_0(R)$ 度量（Dedekind 整环上 $\widetilde{K}_0(R) \cong \operatorname{Pic}(R) \cong \operatorname{Cl}(R)$，第 11、12 章）；稳定线性群的交换化给出 $K_1(R) = \mathrm{GL}(R)/E(R)$；Steinberg 群的核给出 $K_2(R) = H_2(E(R), {\mathbb{Z}})$，经 Merkurjev–Suslin 定理连接 Brauer 群 $\operatorname{Br}_n(F)$（第 4.2 节）；高阶 $K_n(R)$ 由 Quillen $+$-构造与 $Q$-构造定义。无挠不平坦由 $\operatorname{Tor}_1$ 度量；整体维数在三个试水模型上分别为 $1$、$\infty$、$0$。
> - **跨章贯通**：导出函子的一般框架见卷一·第 10 章，$\operatorname{Ext}^n = \operatorname{Hom}_{D(R)}(-, -[n])$ 见卷一·第 17 章；第 6 章把群上同调与 Hochschild 上同调写成 $\operatorname{Ext}_{{\mathbb{Z}}[G]}$ 与 $\operatorname{Ext}_{A^e}$；第 10 章用 Koszul 复形与 $\operatorname{Ext}$ 定义深度，证明 $\operatorname{gl.dim} k[x_1, \dots, x_n] = n$；万有系数定理用于卷五·第 10 章的同调计算。

## 本章习题

1. **5.1** **[基础]**
    (a) 列出全部互不同构的 $72$ 阶阿贝尔群的初等因子形式与不变因子形式。(b) 判断 ${\mathbb{Z}}/6 \oplus {\mathbb{Z}}/12$ 与 ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/36$ 是否同构。(c) 用行列式因子求由 $a, b$ 生成、关系为 $4a + 6b = 0$、$6a + 4b = 0$ 的阿贝尔群的结构。
2. **5.2** **[基础]**
    (a) 证明 $n \ge 2$ 时 ${\mathbb{Z}}/n$ 作为 ${\mathbb{Z}}$-模既不投射，也不内射，也不平坦。(b) 利用幂等元 $3, 4 \in {\mathbb{Z}}/6$ 证明：每个 ${\mathbb{Z}}/6$-模都既是投射模又是内射模，并说明 ${\mathbb{Z}}/2$（经 ${\mathbb{Z}}/6 \to {\mathbb{Z}}/2$ 视为 ${\mathbb{Z}}/6$-模）投射而不自由。
3. **5.3** **[进阶]**
    设 $k$ 为域，$A, B \in M_n(k)$。(a) 用行列式因子证明 $A$ 与其转置 $A^{\mathsf{T}}$ 相似。(b) 设 $L \supseteq k$ 为域扩张。证明若 $A$ 与 $B$ 在 $M_n(L)$ 中相似，则它们在 $M_n(k)$ 中相似。（提示：$k[x]$ 中多项式的最大公因式在 $L[x]$ 中不变。）(c) 求 $\left(\begin{smallmatrix} 0 & 0 & -1 \\ 1 & 0 & -3 \\ 0 & 1 & -3 \end{smallmatrix}\right) \in M_3({\mathbb{Q}})$ 的不变因子与 Jordan 标准型。
4. **5.4** **[进阶]**
    设 $p$ 为素数。(a) 利用定理 5.33 说明 ${\mathbb{Z}}/p$ 被 ${\mathbb{Z}}/p$ 的扩张恰有 $p$ 个等价类，并对每一类写出代表。(b) 证明这些扩张的中间项在同构意义下只有 ${\mathbb{Z}}/p^2$ 与 ${\mathbb{Z}}/p \oplus {\mathbb{Z}}/p$ 两种。(c) 计算 $\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/4, {\mathbb{Z}}/2)$，并写出每个等价类的代表扩张及其中间项。
5. **5.5** **[挑战]**
    (a)（Schanuel 引理）设 $0 \to K \to P \to M \to 0$ 与 $0 \to K' \to P' \to M \to 0$ 正合，$P, P'$ 投射。证明 $K \oplus P' \cong K' \oplus P$。(b) 设 $\cdots \to P_1 \to P_0 \to M \to 0$ 为任一投射分解，$\Omega^n = \operatorname{ker}(P_{n-1} \to P_{n-2})$（约定 $P_{-1} = M$，$\Omega^0 = M$）。证明 $\operatorname{pd}_R M \le n$ 当且仅当 $\Omega^n$ 投射。(c) 设 $A = {\mathbb{Z}}/4$。对一切 $n \ge 0$ 计算 $\operatorname{Ext}^n_A({\mathbb{Z}}/2, {\mathbb{Z}}/2)$ 与 $\operatorname{Tor}_n^A({\mathbb{Z}}/2, {\mathbb{Z}}/2)$，由此求 $\operatorname{pd}_A {\mathbb{Z}}/2$，并证明 $A$ 作为 $A$-模是内射模。
6. **5.6** **[编程]**
    编写 Python/SymPy 脚本：(a) 对 $\left(\begin{smallmatrix} 4 & 6 \\ 6 & 4 \end{smallmatrix}\right)$ 与 $\left(\begin{smallmatrix} 2 & 4 & 4 \\ -6 & 6 & 12 \\ 10 & -4 & -16 \end{smallmatrix}\right)$ 用 `smith_normal_decomp` 求 Smith 标准型与变换矩阵，验证 $SAT = D$，并写出相应余核的结构；(b) 对第二个矩阵 $A$ 的余核 $G$，在 $n = 2, \dots, 12$ 上用枚举计算 $|\operatorname{Hom}(G, {\mathbb{Z}}/n)|$ 与 $|\operatorname{Ext}^1_{\mathbb{Z}}(G, {\mathbb{Z}}/n)|$，与由不变因子给出的公式比较（注意 $A$ 是否为单射）；(c) 随机生成若干 $4\times 4$ 整数矩阵，验证 $xI - A$ 与 $xI - A^{\mathsf{T}}$ 在 ${\mathbb{Q}}[x]$ 上不变因子相同。
