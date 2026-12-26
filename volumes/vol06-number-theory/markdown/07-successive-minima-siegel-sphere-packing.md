# 第 7 章 Minkowski 第二定理、逐次极小、Siegel 引理与球填充界

> [!TIP] 凸几何与格点体积之间的定量张力
> 第 6 章的 Minkowski 第一定理只控制了单个最短非零格向量的长度 $\lambda_1$；但在丢番图逼近、辅助多项式构造与高维球堆积中，往往需要同时控制 $n$ 个线性无关方向的短向量乘积，甚至把整格上的 Poisson 求和转化为最优密度上界。本章沿三条主线展开：
>
> 1. 由 Blichfeldt 体积叠加原理与连续挤压缩放证明 **Minkowski 第二定理**，剖析 $5$ 维体心格中“最短独立向量组不张成全格”的经典反例，并建立对偶格 Banaszczyk 转移界；
> 2. 证明欠定整线性系统的经典鸽巢版 **Siegel 引理**，并说明如何借 Minkowski 第二定理升级为 Bombieri–Vaaler 几何强化版；
> 3. 完整证明球堆积密度的 **Cohn–Elkies Fourier 线性规划定理**，剖析 $8$ 维 $E_8$ 格与 $24$ 维 Leech 格 $\Lambda_{24}$ 最优性证明中的径向“魔法函数”机制，并用 Python（NumPy / SciPy）实算验证。

## 7.1 Blichfeldt 原理、逐次极小与 Minkowski 第二定理

> [!IMPORTANT] 引理 7.1（Blichfeldt 体积叠加原理）
> 设 $\Lambda \subset {\mathbb{R}}^n$ 为满秩格，$S \subset {\mathbb{R}}^n$ 为 Lebesgue 可测集。若 $\operatorname{Vol}(S) > \det(\Lambda)$，则存在两个互异点 $x, y \in S$ 使得 $x - y \in \Lambda\setminus\{0\}$。（若 $\operatorname{Vol}(S) > k\det(\Lambda)$ 对正整数 $k$ 成立，则至少存在 $k+1$ 个互异点 $x_0, \dots, x_k \in S$ 使任意两点之差均落入 $\Lambda$。）

**证明.** 取 $\Lambda$ 的一组基 $B$ 及其半开基本平行体 $P \coloneqq \mathcal{P}(B) = B[0,1)^n$（满足 $\operatorname{Vol}(P) = \det(\Lambda)$ 且 ${\mathbb{R}}^n = \bigsqcup_{v\in\Lambda}(P + v)$）。将 $S$ 按格平移分片并拉回 $P$ 内：记 $S_v \coloneqq (S - v) \cap P$（$v \in \Lambda$）。由 Lebesgue 测度的平移不变性与可数可加性，

$$
\int_P \sum_{v\in\Lambda} \mathbf{1}_{S_v}(z)\,\mathrm{d} z
  = \sum_{v\in\Lambda} \operatorname{Vol}(S_v)
  = \sum_{v\in\Lambda} \operatorname{Vol}\bigl(S \cap (P + v)\bigr)
  = \operatorname{Vol}(S) > k\det(\Lambda) = k\operatorname{Vol}(P).
$$

因此必存在某点 $z_0 \in P$ 使得被积和严格大于 $k$（即至少为 $k+1$）。设 $v_0, \dots, v_k \in \Lambda$ 为 $k+1$ 个互异格点使 $z_0 \in S_{v_j}$，令 $x_j \coloneqq z_0 + v_j \in S$，则 $x_0, \dots, x_k$ 两两互异且 $x_i - x_j = v_i - v_j \in \Lambda\setminus\{0\}$。取 $k=1$ 即得主结论。 $\blacksquare$

（注意：将 Blichfeldt 原理应用于中心对称凸体之半尺度集 $S = \frac{1}{2}K$ 立即重获 Minkowski 凸体定理：因 $x, y \in \frac{1}{2}K$ 时由对称凸性有 $x - y = \frac{1}{2}(2x) + \frac{1}{2}(-2y) \in K$。）

> [!NOTE] 定义 7.2（一般凸体下的逐次极小）
> 设 $\Lambda \subset {\mathbb{R}}^n$ 为满秩格，$K \subset {\mathbb{R}}^n$ 为关于原点中心对称的紧致凸体（内点含原点）。对 $1 \le i \le n$，定义 $K$ 关于 $\Lambda$ 的第 $i$ 个**逐次极小值**（successive minimum）为
>
> $$
> \lambda_i = \lambda_i(K, \Lambda) \coloneqq \inf\bigl\{\lambda > 0 : \dim\operatorname{span}(\lambda K \cap \Lambda) \ge i\bigr\}.
> $$
>
> 显然 $0 < \lambda_1 \le \lambda_2 \le \cdots \le \lambda_n < \infty$；因 $\Lambda$ 离散且 $K$ 紧致，上述下确界均可取到，即存在 $n$ 个线性无关格向量 $v_1, \dots, v_n \in \Lambda$ 满足 $v_i \in \lambda_i K$（且 $v_i \notin \operatorname{int}(\lambda_i K)$）。当 $K = \overline{B}_2(0, 1)$ 时即退化为第 6 章的欧氏逐次极小 $\lambda_i(\Lambda)$。

> [!IMPORTANT] 定理 7.3（Minkowski 第二定理）
> 设 $\Lambda \subset {\mathbb{R}}^n$ 为满秩格，$K \subset {\mathbb{R}}^n$ 为原点对称紧致凸体，其逐次极小为 $\lambda_1 \le \lambda_2 \le \cdots \le \lambda_n$。则成立双边夹逼不等式
>
> $$
> \frac{2^n}{n!}\,\det(\Lambda)
>   \;\le\; \lambda_1 \lambda_2 \cdots \lambda_n\,\operatorname{Vol}(K)
>   \;\le\; 2^n\,\det(\Lambda). \tag{7.1}
> $$

**证明.** 通过适当线性变换不失一般性设 $\Lambda = {\mathbb{Z}}^n$（$\det(\Lambda) = 1$），并取达到逐次极小的线性无关整向量 $v_1, \dots, v_n \in {\mathbb{Z}}^n$（$v_i \in \lambda_i K$）。

**(1) 左侧下界**：由 $K$ 的对称性与凸性，$v_1, \dots, v_n$ 的任意符号组合 $\pm \lambda_i^{-1} v_i$ 皆落入 $K$，故它们的凸包——广义交叉多胞体

$$
C \coloneqq \operatorname{conv}\bigl\{\pm \lambda_1^{-1} v_1, \dots, \pm \lambda_n^{-1} v_n\bigr\}
$$

包含于 $K$ 中。标准 $n$ 维交叉多胞体 $\operatorname{conv}\{\pm e_i\}$ 由 $2^n$ 个互不相交（除边界）的单形组成，体积为 $2^n / n!$；经线性映射 $e_i \mapsto \lambda_i^{-1} v_i$ 后，

$$
\operatorname{Vol}(K) \ge \operatorname{Vol}(C) = \frac{2^n}{n!}\,\frac{|\det(v_1, \dots, v_n)|}{\lambda_1 \lambda_2 \cdots \lambda_n}.
$$

因 $v_1, \dots, v_n \in {\mathbb{Z}}^n$ 线性无关，$|\det(v_1, \dots, v_n)| \ge 1$，移项立得 $\frac{2^n}{n!} \le \lambda_1\cdots\lambda_n \operatorname{Vol}(K)$。

**(2) 右侧上界（Fubini 切片缩放证明）**：令 $U \coloneqq \operatorname{int}(K)$，对 $r > 0$ 记 $E(r) \coloneqq \frac{r}{2}U$ 及商空间投影体积

$$
g(r) \coloneqq \operatorname{Vol}\bigl((E(r) + \Lambda)/\Lambda\bigr) \le \det(\Lambda) = 1.
$$

（经线性变换不失一般性设 $\Lambda = {\mathbb{Z}}^n$ 且对每个 $k = 1, \dots, n$ 有 $V_k \coloneqq \operatorname{span}(v_1, \dots, v_k) = \operatorname{span}(e_1, \dots, e_k)$，记 $\Lambda_k \coloneqq \Lambda \cap V_k$。）当 $r = \lambda_1$ 时，$(E(\lambda_1) - E(\lambda_1)) \cap \Lambda = \lambda_1 U \cap \Lambda = \{0\}$，故不同格平移两两不交，有 $g(\lambda_1) = \operatorname{Vol}(E(\lambda_1)) = (\lambda_1/2)^n \operatorname{Vol}(K)$。

我们证明对每个 $k \in \{1, \dots, n-1\}$ 均成立单调缩放不等式

$$
\frac{g(\lambda_{k+1})}{\lambda_{k+1}^{n-k}} \;\ge\; \frac{g(\lambda_k)}{\lambda_k^{n-k}}. \tag{7.2}
$$

在正交分解 ${\mathbb{R}}^n = V_k \oplus V_k^\perp \cong {\mathbb{R}}^k \oplus {\mathbb{R}}^{n-k}$ 中写 $x = (y, t)$，并定义切片 $U^{(k)}(u) \coloneqq \{y \in {\mathbb{R}}^k : (y, u) \in U\}$（$u \in {\mathbb{R}}^{n-k}$）。对 $s \in \{\lambda_k, \lambda_{k+1}\}$，由逐次极小定义有 $(E(s) - E(s)) \cap \Lambda = sU \cap \Lambda \subseteq V_k$；因此若两点 $(y, t), (y', t') \in E(s)$ 模 $\Lambda$ 同余，必有 $t = t'$ 且 $y - y' \in \Lambda_k$。于是不同 $t$ 处的切片在 ${\mathbb{R}}^n/\Lambda$ 中互不重叠，由 Fubini 定理与换元 $t = \frac{s}{2}u$（雅可比行列式 $(s/2)^{n-k}$）精确得到

$$
\frac{g(s)}{s^{n-k}}
  = 2^{-(n-k)} \int_{{\mathbb{R}}^{n-k}} \operatorname{Vol}_k\!\left(\frac{\frac{s}{2} U^{(k)}(u) + \Lambda_k}{\Lambda_k}\right)\mathrm{d} u.
$$

对开集 $\Omega_k \coloneqq \{u \in {\mathbb{R}}^{n-k} : U^{(k)}(u) \neq \emptyset\}$ 上的每个 $u$，令 $c(u) \in U^{(k)}(u)$ 为有界开凸集 $U^{(k)}(u)$ 的质心（随 $u$ 连续变化），置 $A(u) \coloneqq U^{(k)}(u) - c(u)$。因 $A(u)$ 为含原点的凸集且 $\lambda_k \le \lambda_{k+1}$，必有 $\frac{\lambda_k}{2} A(u) \subseteq \frac{\lambda_{k+1}}{2} A(u)$。由商环面 ${\mathbb{R}}^k/\Lambda_k$ 上 Lebesgue 测度的平移不变性，

$$
\begin{aligned}
\operatorname{Vol}_k\!\left(\frac{\frac{\lambda_k}{2} U^{(k)}(u) + \Lambda_k}{\Lambda_k}\right)
  &= \operatorname{Vol}_k\!\left(\frac{\frac{\lambda_k}{2} A(u) + \Lambda_k}{\Lambda_k}\right) \\
  &\le \operatorname{Vol}_k\!\left(\frac{\frac{\lambda_{k+1}}{2} A(u) + \Lambda_k}{\Lambda_k}\right)
   = \operatorname{Vol}_k\!\left(\frac{\frac{\lambda_{k+1}}{2} U^{(k)}(u) + \Lambda_k}{\Lambda_k}\right).
\end{aligned}
$$

对 $u \in \Omega_k$ 积分即证 (7.2)。将 (7.2) 对 $k = 1, \dots, n-1$ 递推连乘：

$$
1 = \det(\Lambda) \ge g(\lambda_n)
  \ge \left(\frac{\lambda_n}{\lambda_{n-1}}\right)^1 \left(\frac{\lambda_{n-1}}{\lambda_{n-2}}\right)^2 \cdots \left(\frac{\lambda_2}{\lambda_1}\right)^{n-1} g(\lambda_1)
  = \frac{\lambda_1 \lambda_2 \cdots \lambda_n}{2^n}\,\operatorname{Vol}(K).
$$

移项立得 $\lambda_1\cdots\lambda_n \operatorname{Vol}(K) \le 2^n\det(\Lambda)$。 $\blacksquare$

#### 例 7.4（$5$ 维体心格：达到全部逐次极小却不生成全格）

在 ${\mathbb{R}}^5$ 中考察格 $\Lambda_5 \coloneqq {\mathbb{Z}}^5 + \frac{1}{2}(1,1,1,1,1){\mathbb{Z}}$（其行列式为 $\det(\Lambda_5) = 1/2$）。任取格向量 $v \in \Lambda_5\setminus\{0\}$：

- 若 $v \in {\mathbb{Z}}^5\setminus\{0\}$，则 $\|v\|_2 \ge 1$，取等者恰为 $10$ 个标准基向量 $\pm e_1, \dots, \pm e_5$；
- 若 $v \in {\mathbb{Z}}^5 + \frac{1}{2}(1,1,1,1,1)$，则每个坐标的绝对值至少为 $1/2$，故 $\|v\|_2 \ge \sqrt{5\cdot (1/2)^2} = \sqrt{5}/2 \approx 1.1180 > 1$。

因此 $\Lambda_5$ 的全部 $5$ 个欧氏逐次极小均为 $\lambda_1 = \lambda_2 = \cdots = \lambda_5 = 1$；然而在 $\Lambda_5$ 中达到这些极小值的**唯一**线性无关五元组（至多差符号与排列）是 $\{e_1, \dots, e_5\}$，它们生成的只是指数为 $[\Lambda_5 : {\mathbb{Z}}^5] = 2$ 的真子格。与 $n \le 4$ 时总存在达到全部逐次极小的格基形成鲜明对比，这揭示了高维格几何的一个本质突变：从维数 $n = 5$ 起，格可能根本不存在达到全部逐次极小的格基。

> [!IMPORTANT] 定理 7.5（Banaszczyk 高斯转移定理）
> 对任意 $n$ 维满秩格 $\Lambda \subset {\mathbb{R}}^n$ 及其对偶格 $\Lambda^* = \{y\in{\mathbb{R}}^n : \langle y, x\rangle\in{\mathbb{Z}},\ \forall x\in\Lambda\}$，成立转移不等式
>
> $$
> 1 \;\le\; \lambda_1(\Lambda)\,\lambda_n(\Lambda^*) \;\le\; n.
> $$
>
> （同法亦可证覆盖半径界 $\lambda_1(\Lambda^*)\,\mu(\Lambda) \le n/2$，其中覆盖半径 $\mu(\Lambda) \coloneqq \max_{x\in{\mathbb{R}}^n}\dist(x,\Lambda)$。）

**证明要点.** 左侧下界 $1 \le \lambda_1(\Lambda)\lambda_n(\Lambda^*)$ 已在第 6 章习题中由 Cauchy–Schwarz 直接证得。右侧上界利用卷九第 19 章的 Banaszczyk 离散高斯尾界：对任意满秩格与任意平移 $u \in {\mathbb{R}}^n$，在 $c > 1/\sqrt{2\pi}$ 时有 $\rho_1(\Lambda\setminus B_2(0, c\sqrt{n})) < \varepsilon_n \rho_1(\Lambda)$ 与平移高斯下界。反设 $\lambda_1(\Lambda)\lambda_n(\Lambda^*) > n$，经尺度变换不妨令 $\lambda_1(\Lambda) > \sqrt{n}$ 且 $\lambda_n(\Lambda^*) > \sqrt{n}$；此时 $\Lambda$ 除原点外全落于 $B_2(0,\sqrt{n})$ 之外，高斯质量高度集中于原点；另一方面对 $\Lambda^*$ 运用 Poisson 求和并在覆盖半径方向构造极大平移点 $u$，结合 $\lambda_n(\Lambda^*) > \sqrt{n}$ 推出矛盾（完整常数调优见附录 B 所列文献）。 $\blacksquare$

## 7.2 Siegel 引理与 Bombieri–Vaaler 数域推广

在丢番图逼近（第 9 章 Roth 定理与 Baker 定理）中，核心一步是构造系数值不致过大的非零整系数辅助多项式，其等价线性代数问题便是为欠定整线性方程组寻找小高度非零整解。

> [!IMPORTANT] 定理 7.6（Siegel 引理：经典鸽巢版本）
> 设 $A = (a_{ij}) \in {\mathbb{Z}}^{M \times N}$ 为整矩阵，满足 $N > M \ge 1$，记 $H \coloneqq \max_{i,j}|a_{ij}| \ge 1$。则存在非零整数向量 $x \in {\mathbb{Z}}^N \setminus \{0\}$ 满足 $Ax = 0$ 且高度界
>
> $$
> \|x\|_\infty \;\le\; \bigl\lfloor (NH)^{M/(N-M)} \bigr\rfloor. \tag{7.3}
> $$

**证明.** 设正整数 $B \coloneqq \bigl\lfloor (NH)^{M/(N-M)} \bigr\rfloor$，考察非负整数立方体 $Q \coloneqq \{0, 1, \dots, B\}^N$，它恰好包含 $(B + 1)^N$ 个整点。对每个 $x \in Q$，考虑像向量 $y \coloneqq Ax \in {\mathbb{Z}}^M$ 的每个分量 $y_i = \sum_{j=1}^N a_{ij} x_j$。记行正负元素和分别为

$$
P_i \coloneqq \sum_{j : a_{ij} > 0} a_{ij} \ge 0,
  \qquad
  N_i \coloneqq \sum_{j : a_{ij} < 0} (-a_{ij}) \ge 0.
$$

因 $0 \le x_j \le B$，有 $-N_i B \le y_i \le P_i B$，故 $y_i$ 至多取 $(P_i + N_i)B + 1 \le NH B + 1$ 个整数值。因此像集 $A(Q) \subset {\mathbb{Z}}^M$ 的基数满足

$$
|A(Q)| \;\le\; (NHB + 1)^M.
$$

另一方面，按 $B$ 的定义有 $B + 1 > (NH)^{M/(N-M)}$，两边取 $(N-M)$ 次方得 $(B+1)^{N-M} > (NH)^M$；再乘以 $(B+1)^M$ 立得

$$
(B + 1)^N > (NH)^M (B + 1)^M = \bigl(NHB + NH\bigr)^M \ge (NHB + 1)^M \ge |A(Q)|
$$

（因 $NH \ge 1$）。故 $|Q| = (B+1)^N > |A(Q)|$。由鸽巢原理，必存在两个互异点 $x^{(1)}, x^{(2)} \in Q$ 使 $Ax^{(1)} = Ax^{(2)}$。令 $x \coloneqq x^{(1)} - x^{(2)} \in {\mathbb{Z}}^N \setminus \{0\}$，则 $Ax = 0$ 且因 $x_j^{(1)}, x_j^{(2)} \in [0, B]$，有 $\|x\|_\infty \le B$。 $\blacksquare$

（注意若 $A$ 无零行，将每行紧界 $L_i \coloneqq \sum_{j=1}^N |a_{ij}| \ge 1$ 保留而不粗放为 $NH$，上式可收紧为 $\|x\|_\infty \le \bigl(\prod_{i=1}^M L_i\bigr)^{1/(N-M)}$；若 $A$ 满行秩，进一步用几何数论替代鸽巢原理，可把 $\prod_{i=1}^M L_i$ 替换为 $\det(AA^\top)^{1/2}$。）

> [!IMPORTANT] 定理 7.7（Bombieri–Vaaler 几何强化版 Siegel 引理）
> 设 $A \in {\mathbb{Z}}^{M \times N}$ 满行秩（$1 \le M < N$），记 $D(A)$ 为 $A$ 的全部 $M\times M$ 子式最大公因数。则在解格 $\Lambda \coloneqq \{x \in {\mathbb{Z}}^N : Ax = 0\}$（秩为 $d \coloneqq N - M$）中，存在 $d$ 个线性无关整解 $x^{(1)}, \dots, x^{(d)} \in \Lambda$ 满足
>
> $$
> \prod_{k=1}^d \|x^{(k)}\|_\infty \;\le\; \frac{\sqrt{\det(AA^\top)}}{D(A)}.
> $$
>
> 特别地，最小非零整解满足 $\|x^{(1)}\|_\infty \le \bigl(D(A)^{-1}\sqrt{\det(AA^\top)}\bigr)^{1/(N-M)}$（可进一步将 ${\mathbb{R}}$ 上的欧氏体积替换为 Adèle 高度以推广至任意数域 $K$）。

**证明要点.** 将 $A$ 化为行 Smith 标准形或取子格饱和性可得：$\Lambda$ 是 ${\mathbb{Z}}^N$ 中秩 $d = N - M$ 的本原格（即 ${\mathbb{Z}}^N/\Lambda$ 无挠），其 $d$ 维欧氏行列式满足精确对偶公式 $\det(\Lambda) = D(A)^{-1}\sqrt{\det(AA^\top)}$（当 $D(A)=1$ 时即 Cauchy–Binet 恒等式下的正交补体积定理）。现考虑 $d$ 维子空间 $W \coloneqq \operatorname{ker}_{\mathbb{R}}(A) \subset {\mathbb{R}}^N$ 中的原点对称紧致凸体 $K \coloneqq [-1, 1]^N \cap W$。由 Vaaler 立方体截面体积定理（任意 $d$ 维子空间截单位立方体 $[-1,1]^N$ 的 $d$ 维体积恒至少为 $2^d$），有 $\operatorname{Vol}_d(K) \ge 2^d$。对 $(K, \Lambda)$ 直接应用定理 7.3（Minkowski 第二定理）：

$$
\prod_{k=1}^d \|x^{(k)}\|_\infty = \prod_{k=1}^d \lambda_k(K, \Lambda)
  \le \frac{2^d\,\det(\Lambda)}{\operatorname{Vol}_d(K)}
  \le \det(\Lambda) = \frac{\sqrt{\det(AA^\top)}}{D(A)}.
$$

取几何平均立得最短解上界。 $\blacksquare$

（注意：当 $A$ 的各行有明显公共因子或近似相关时，Bombieri–Vaaler 中的 $D(A)$ 与 $\sqrt{\det(AA^\top)}$ 远优于朴素界 $(NH)^M$；这一数域 Adèle 强化版也是第 9 章与第 14 章高度机器的基础。）

## 7.3 球填充密度的 Fourier 规划界与 $E_8 / \Lambda_{24}$

> [!NOTE] 定义 7.8（球堆积密度与中心密度）
> 设 $\mathcal{P} = \bigsqcup_{x\in\mathcal{C}} B_2(x, r)$ 是 ${\mathbb{R}}^n$ 中由互不相交的开球（半径 $r > 0$，球心集合 $\mathcal{C}$）构成的**球堆积**。其**上密度**定义为
>
> $$
> \Delta(\mathcal{P}) \coloneqq \limsup_{R\to\infty} \frac{\operatorname{Vol}\bigl(\mathcal{P} \cap B_2(0, R)\bigr)}{\operatorname{Vol}\bigl(B_2(0, R)\bigr)},
> $$
>
> 记 $\Delta_n \coloneqq \sup_{\mathcal{P}}\Delta(\mathcal{P})$ 为 $n$ 维最密球堆积常数，**中心密度** $\delta(\mathcal{P}) \coloneqq \Delta(\mathcal{P}) / \operatorname{Vol}(B_2(0, 1))$。对于由满秩格 $\Lambda \subset {\mathbb{R}}^n$ 生成的格堆积（取 $r = \frac{1}{2}\lambda_1(\Lambda)$），其密度精确等于
>
> $$
> \Delta(\Lambda) = \frac{\operatorname{Vol}\bigl(B_2(0, \lambda_1(\Lambda)/2)\bigr)}{\det(\Lambda)},
>   \qquad
>   \delta(\Lambda) = \frac{(\lambda_1(\Lambda)/2)^n}{\det(\Lambda)}.
> $$

在 ${\mathbb{R}}^n$ 中，对 Schwartz 函数 $f \in \mathcal{S}({\mathbb{R}}^n)$ 采用酉 Fourier 变换约定 $\widehat{f}(\xi) \coloneqq \int_{{\mathbb{R}}^n} f(x) e^{-2\pi i\langle x, \xi\rangle}\,\mathrm{d} x$。Poisson 求和公式给出对任意满秩格 $\Lambda$ 与位移 $u\in{\mathbb{R}}^n$：

$$
\sum_{x\in\Lambda} f(x + u) = \frac{1}{\det(\Lambda)} \sum_{y\in\Lambda^*} \widehat{f}(y)\, e^{2\pi i\langle y, u\rangle}.
$$

> [!IMPORTANT] 定理 7.9（Cohn–Elkies 球堆积线性规划界）
> 设实值 Schwartz 函数（或满足 Poisson 求和的径向连续可积函数）$f : {\mathbb{R}}^n \to {\mathbb{R}}$ 及实数 $r > 0$ 满足以下三条条件：
>
> 1. $f(0) = \widehat{f}(0) > 0$；
> 2. 对一切满足 $\|x\|_2 \ge r$ 的向量 $x \in {\mathbb{R}}^n$，均有 $f(x) \le 0$；
> 3. 对一切向量 $\xi \in {\mathbb{R}}^n$，均有 $\widehat{f}(\xi) \ge 0$。
>
> 则 ${\mathbb{R}}^n$ 中任意球堆积的密度满足 $\Delta_n \le \operatorname{Vol}\bigl(B_2(0, r/2)\bigr)$（即中心密度满足 $\delta_n \le (r/2)^n$；若仅要求 $f(0) > 0, \widehat{f}(0) > 0$，则缩放后给出 $\delta_n \le \frac{f(0)}{\widehat{f}(0)}(r/2)^n$）。特别地，若某格 $\Lambda$ 的最小非零向量长为 $r$ 且 $\det(\Lambda) = 1$，同时函数 $f$ 在所有 $x\in\Lambda\setminus\{0\}$ 处取零、在所有 $y\in\Lambda^*\setminus\{0\}$ 处有 $\widehat{f}(y) = 0$，则 $\Lambda$ 必为 $n$ 维最密球堆积。

**证明.** 先证格堆积情形（取 $\lambda_1(\Lambda) = r$，不妨缩放使 $r$ 即球直径）。对 $u = 0$ 应用 Poisson 求和公式：

$$
f(0) + \sum_{x\in\Lambda\setminus\{0\}} f(x)
  = \frac{1}{\det(\Lambda)}\Bigl(\widehat{f}(0) + \sum_{y\in\Lambda^*\setminus\{0\}} \widehat{f}(y)\Bigr).
$$

由条件 (2)，所有 $x\in\Lambda\setminus\{0\}$ 满足 $\|x\|_2 \ge r$，故左端 $\le f(0)$；由条件 (3)，所有 $y\in\Lambda^*\setminus\{0\}$ 满足 $\widehat{f}(y) \ge 0$，故右端 $\ge \widehat{f}(0)/\det(\Lambda)$。结合条件 (1) 约去 $f(0) = \widehat{f}(0) > 0$ 立得 $\det(\Lambda) \ge 1$。于是 $\delta(\Lambda) = (r/2)^n / \det(\Lambda) \le (r/2)^n$，即 $\Delta(\Lambda) \le \operatorname{Vol}(B_2(0, r/2))$。

再推广至任意周期球堆积（含 $N$ 个球心平移类 $\Lambda + t_1, \dots, \Lambda + t_N$，任意非周期堆积皆可用大周期盒截断并留薄缓冲带任意逼近）：对每对 $(j, k) \in [N]^2$ 施以 Poisson 求和并对 $j, k$ 求和：

$$
\sum_{j,k=1}^N \sum_{x\in\Lambda} f(x + t_j - t_k)
  = \frac{1}{\det(\Lambda)} \sum_{y\in\Lambda^*} \widehat{f}(y)\,\left|\sum_{j=1}^N e^{2\pi i\langle y, t_j\rangle}\right|^2.
$$

左端拆出 $N$ 个对角项 $j = k, x = 0$（贡献 $N f(0)$），其余所有向量 $x + t_j - t_k$ 皆为不同球心之差，长度 $\ge r$，故由条件 (2) 贡献 $\le 0$。右端每项因模平方非负及条件 (3) 皆 $\ge 0$，仅保留 $y = 0$ 项给出 $\frac{N^2}{\det(\Lambda)}\widehat{f}(0)$。因此

$$
N f(0) \ge \frac{N^2}{\det(\Lambda)} \widehat{f}(0)
  \implies \frac{N}{\det(\Lambda)} \le \frac{f(0)}{\widehat{f}(0)} = 1.
$$

中心密度即 $\delta = \frac{N (r/2)^n}{\det(\Lambda)} \le (r/2)^n$。最后，若 $\Lambda$ 取等号（$\det(\Lambda)=1$ 且全部不等式紧），则每条非零格点必须落入 $f$ 的零点、每条非零对偶格点必须落入 $\widehat{f}$ 的零点。 $\blacksquare$

#### 例 7.10（$D_4$、$E_8$ 与 Leech 格 $\Lambda_{24}$ 的精确几何参数）

- **棋盘格 $D_4 \subset {\mathbb{R}}^4$**：$D_4 \coloneqq \{(x_1,x_2,x_3,x_4)\in{\mathbb{Z}}^4 : \sum x_i \equiv 0\pmod 2\}$。指数 $[{\mathbb{Z}}^4 : D_4] = 2$ 故 $\det(D_4) = 2$；最小非零向量为 $\pm e_i \pm e_j$（共 $24$ 个），$\lambda_1 = \sqrt{2}$。中心密度 $\delta(D_4) = (\sqrt{2}/2)^4 / 2 = 1/8$，堆积密度 $\Delta(D_4) = \frac{\pi^2}{2}\cdot\frac{1}{8} = \frac{\pi^2}{16} \approx 0.61685$。
- **根格 $E_8 \subset {\mathbb{R}}^8$**：$E_8 \coloneqq D_8 \cup \bigl(D_8 + \frac{1}{2}\mathbf{1}_8\bigr)$（其中 $D_8 = \{x\in{\mathbb{Z}}^8 : \sum x_i \equiv 0\pmod 2\}$）。它是自对偶偶幺模格（$\det(E_8) = 1$，$E_8^* = E_8$），最小向量共 $240$ 个（$112$ 个 $\pm e_i\pm e_j$ 加 $128$ 个 $\frac{1}{2}(\pm 1)^8$ 偶负号向量），$\lambda_1(E_8) = \sqrt{2}$。中心密度 $\delta(E_8) = (\sqrt{2}/2)^8 = 1/16$，密度 $\Delta(E_8) = \frac{\pi^4}{24}\cdot\frac{1}{16} = \frac{\pi^4}{384} \approx 0.25367$。
- **Leech 格 $\Lambda_{24} \subset {\mathbb{R}}^{24}$**：它是 $24$ 维唯一无根偶幺模格（$\det(\Lambda_{24}) = 1$，$\Lambda_{24}^* = \Lambda_{24}$），最短非零向量范数平方为 $4$（$\lambda_1(\Lambda_{24}) = 2$，共 $196\,560$ 个最小向量，由扩展二元 Golay 码构造）。中心密度 $\delta(\Lambda_{24}) = (2/2)^{24} = 1$，密度 $\Delta(\Lambda_{24}) = \frac{\pi^{12}}{12!} \approx 0.00192957$。

**$8$ 维与 $24$ 维“魔法函数”的模形式机制（证明要点）。**对于 $E_8$（$r = \sqrt{2}$）和 $\Lambda_{24}$（$r = 2$），定理 7.9 中的紧条件要求径向 Schwartz 函数 $f$ 与 $\widehat{f}$ 在非零格点范数处均取零，除下述例外，径向导数也必须为零（以便 $f$ 在超过 $r$ 后保持 $\le 0$、$\widehat{f}$ 处处保持 $\ge 0$；唯一例外是 $f$ 在首零点 $r$ 处为单重零点并由正转负）。在 $8$ 维中，利用径向 Fourier 变换在特征值 $+1$ 与 $-1$ 子空间上的分解 $f = \frac{1}{2}(a + b)$（$\widehat{a} = a, \widehat{b} = -b$），借助权 $2$ 拟模形式 $E_2$ 与权 $4$ 模形式 $E_4$ 以及 $\Gamma(2)$ 模形式 $h_2, h_3, h_4$ 的 Laplace 积分变换

$$
a(x) = -4i\sin^2\!\Bigl(\frac{\pi\|x\|_2^2}{2}\Bigr) \int_0^{i\infty} z^2\phi_0\!\Bigl(-\frac{1}{z}\Bigr) e^{i\pi\|x\|_2^2 z}\,\mathrm{d} z,
$$

对 $\|x\|_2 > \sqrt{2}$ 收敛并解析延拓至 ${\mathbb{R}}^8$，其中 $\phi_0(z) = \frac{(E_2 E_4 - E_6)^2}{\Delta(z)}$（由 $\phi_0(w) = O(e^{2\pi i w})$ 知被积核在 $z\to 0$ 超指数衰减、在 $z\to i\infty$ 呈 $O(e^{-2\pi i z})$ 增长，并由 $S$-变换验证 $\widehat{a} = a$）；结合 $\Gamma(2)$ 分量给出的特征 $-1$ 函数 $b(x)$，精确实现了 $f(\sqrt{2k}) = \widehat{f}(\sqrt{2k}) = 0$（所有 $k \ge 1$，其中 $f$ 仅在 $k = 1$ 为单重零点，其余与 $\widehat{f}$ 的全部零点皆为二重零点）、$f(x) \le 0$（$\|x\|_2 \ge \sqrt{2}$）以及 $\widehat{f}(\xi) \ge 0$，从而无条件证明 $\Delta_8 = \pi^4/384$。相同架构推广到 $24$ 维（以 $\Delta(z)^2$ 为分母奇点）证明 $\Delta_{24} = \pi^{12}/12!$，甚至进一步导出 $E_8$ 与 $\Lambda_{24}$ 对一切完全单调势能 $p(\|x\|_2^2)$ 在固定点密度下均极小化能量的**泛最优性**（Universal Optimality）。

> [!WARNING] 逐次极小、Siegel 界与 Fourier 规划中的三类陷阱
> 1. **误以为达到 $\lambda_1, \dots, \lambda_n$ 的向量组必为格基**：例 7.4 表明从 $n = 5$ 起甚至可能不存在由逐次极小向量构成的格基（而在 $n = 4$ 的 $D_4^*$ 中已有达到逐次极小的四元组生成指数为 $2$ 的子格）；一般地，该子格指数可随 $n$ 超指数增长，但受 Minkowski 第二定理制约恒不超过 $2^n/\operatorname{Vol}(B_n)$。
> 2. **混淆 Cohn–Elkies 中的 $f$ 符号与归一化**：若仅在 $\|x\|_2 \ge 2r$ 时要求 $f(x) \le 0$，则无法控制距离介于 $r$ 与 $2r$ 之间的球心对。忽视 $\widehat{f}(\xi) \ge 0$ 在大 $|\xi|$ 处的符号也会破坏 Poisson 求和中的不等式；此外在数值线性规划中，有限采样点上满足 $\widehat{f}(\xi) \ge 0$ 并不自动证明全域非负，严谨证明须用 Sturm 序列或正交多项式平方和证书验证全轴非负性。
> 3. **误以为 Siegel 引理中的 $NH$ 可忽略常数因子**：当矩阵行稀疏或含极大公因数时，经典鸽巢界非常松弛；而真正驱动 Roth/Baker 的是“指数比 $\frac{M}{N-M}$ 可靠选取 $N \gg M$ 压至任意小 $\varepsilon > 0$”。

## 7.4 算法实现：5 维反例核验与径向 Cohn–Elkies 规划

### Python / NumPy / SciPy：5 维指数 2 格与 1D/8D Cohn–Elkies 线性规划

```python
import math
import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_genlaguerre

# (1) 5D body-centered lattice: successive minima vs basis index
B5 = np.eye(5, dtype=float)
B5[:, 4] = 0.5
det5 = abs(np.linalg.det(B5))
assert abs(det5 - 0.5) < 1e-12
# Search short nonzero vectors z in {-2..2}
short_len = []
for z0 in range(-2, 3):
    for z1 in range(-2, 3):
        for z2 in range(-2, 3):
            for z3 in range(-2, 3):
                for z4 in range(-2, 3):
                    if (z0, z1, z2, z3, z4) == (0, 0, 0, 0, 0):
                        continue
                    v = B5 @ np.array([z0, z1, z2, z3, z4], dtype=float)
                    n2 = float(np.dot(v, v))
                    if n2 <= 1.3:
                        short_len.append((round(n2, 4), tuple(v.tolist())))
min_n2 = min(x[0] for x in short_len)
min_vecs = [x[1] for x in short_len if x[0] == min_n2]
half_vecs = [x[0] for x in short_len if any(abs(c - round(c)) > 0.1 for c in x[1])]
print(f"5D det={det5}, lam1sq={min_n2}, count={len(min_vecs)}, min_halfsq={min(half_vecs)}")
assert abs(min_n2 - 1.0) < 1e-9 and len(min_vecs) == 10 and abs(min(half_vecs) - 1.25) < 1e-9

# (2) Radial Laguerre-Gaussian eigenfunctions in Rn (FT eigenvalue (-1) to the k)
def solve_ce_lp(n, deg_max, r_cut, grid_max=3.8, n_grid=200):
    alpha = n / 2.0 - 1.0
    xs = np.linspace(r_cut, grid_max, n_grid)
    xis = np.linspace(0.0, grid_max, n_grid)
    ex = np.exp(-math.pi * xs * xs)
    exi = np.exp(-math.pi * xis * xis)
    L_x = np.array([eval_genlaguerre(k, alpha, 2.0 * math.pi * xs * xs) * ex for k in range(deg_max + 1)]).T
    L_xi = np.array([((-1) ** k) * eval_genlaguerre(k, alpha, 2.0 * math.pi * xis * xis) * exi for k in range(deg_max + 1)]).T
    L_0 = np.array([float(eval_genlaguerre(k, alpha, 0.0)) for k in range(deg_max + 1)])
    L_0_hat = np.array([((-1) ** k) * L_0[k] for k in range(deg_max + 1)])
    # Column-scale basis to keep HiGHS well-conditioned
    scales = np.array([max(abs(L_0[k]), np.max(np.abs(L_x[:, k])), np.max(np.abs(L_xi[:, k]))) for k in range(deg_max + 1)])
    L_x /= scales
    L_xi /= scales
    L_0 /= scales
    L_0_hat /= scales
    # Fix f(0)=1 and maximize fhat(0) under sign constraints
    A_ub = np.vstack([L_x, -L_xi])
    b_ub = np.zeros(A_ub.shape[0])
    A_eq = L_0[None, :]
    b_eq = np.array([1.0])
    res = linprog(-L_0_hat, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(None, None), method="highs")
    if res.success and (-res.fun) > 1e-12:
        return ((r_cut / 2.0) ** n) / (-res.fun)
    return None

# Sweep cutoff radius for n=8 (exact E8 center density is 1/16 = 0.0625)
cands = [solve_ce_lp(8, 13, r) for r in np.linspace(1.415, 1.55, 14)]
best8 = min(v for v in cands if v is not None)
print(f"E8 exact center density = {1/16:.6f}, sampled LP(deg=13) estimate = {best8:.6f}")
assert 1/16 - 1e-4 <= best8 < 0.065
```

> [!NOTE] 多维视角与跨卷贯通：凸几何、模形式与高维密码
> 1. **与本卷第 6、8、9 章的闭环**：第 6 章提供 Minkowski 第一定理与 LLL；本章的第二定理直接支撑第 8 章 Minkowski 二次型约化与第 9 章 Siegel–Roth 辅助多项式，同时 $E_8, \Lambda_{24}$ 也是第 8 章偶幺模格分类与 Siegel 质量公式的明星标本。
> 2. **与第 14 章及卷九格密码的接口**：Bombieri–Vaaler 数域强化版 Siegel 引理直接过渡至第 14 章高度机器；Banaszczyk 转移定理则是卷九第 19 章 LWE 最坏到平均归约与平滑参数界的核心分析工具。

## 本章习题

1. **7.1** **[基础]**  应用 Blichfeldt 原理（引理 7.1）与欧氏圆盘的面积关系证明：在二维平面任意格球堆积中，堆积密度满足平凡体积界 $\Delta(\Lambda) \le 1$；再计算正方格 ${\mathbb{Z}}^2$ 的密度 $\pi/4$ 与六角正三角格 $A_2$（基 $b_1=(1,0), b_2=(1/2, \sqrt{3}/2)$）的精确密度 $\pi/(2\sqrt{3})$，说明为何后者才是二维最优格堆积密度（结合定理 6.7）。
2. **7.2** **[基础]**  显式写出棋盘格 $D_4$ 与根格 $E_8$ 的一组 ${\mathbb{Z}}$-基（或核验定义），证明 $\det(D_4) = 2, \lambda_1(D_4) = \sqrt{2}, \delta(D_4) = 1/8$ 以及 $E_8$ 为偶自对偶幺模格（即对一切 $x, y \in E_8$ 有 $\langle x, x\rangle \in 2{\mathbb{Z}}$、$\langle x, y\rangle \in {\mathbb{Z}}$ 且 $\det(E_8) = 1$）、$\lambda_1(E_8) = \sqrt{2}$ 与 $\delta(E_8) = 1/16$。
3. **7.3** **[进阶]**  对 $5$ 维体心格 $\Lambda_5 = {\mathbb{Z}}^5 + \frac{1}{2}(1,1,1,1,1){\mathbb{Z}}$（例 7.4），严格证明：(a) $\det(\Lambda_5) = 1/2$；(b) $\lambda_1(\Lambda_5) = \cdots = \lambda_5(\Lambda_5) = 1$；(c) 满足 $\|v\|_2 = 1$ 的全部非零格向量恰好是 $\pm e_1, \dots, \pm e_5$，因而任何达到全部逐次极小的独立向量组仅生成指数为 $2$ 的真子格 ${\mathbb{Z}}^5$。
4. **7.4** **[进阶]**  按定理 7.6 证明改进版行范数 Siegel 引理：设 $A \in {\mathbb{Z}}^{M\times N}$（$N > M \ge 1$），记第 $i$ 行 $\ell_1$-范数 $L_i \coloneqq \sum_{j=1}^N |a_{ij}| \ge 1$，证明存在 $x \in {\mathbb{Z}}^N\setminus\{0\}$ 使 $Ax = 0$ 且 $\|x\|_\infty \le \bigl(\prod_{i=1}^M L_i\bigr)^{1/(N-M)}$；并在 $M=1, N=3, A = (1, 1, 100)$ 上对比该界与朴素界 $(NH)^{M/(N-M)}$。
5. **7.5** **[挑战]**  证明在一维空间 ${\mathbb{R}}$ 上，函数

$$
f(x) \coloneqq \frac{1}{1 - x^2}\left(\frac{\sin(\pi x)}{\pi x}\right)^2
$$

  （在 $x = 0$ 处补定义 $f(0) = 1$，在 $x = \pm 1$ 处补定义 $f(\pm 1) = 0$）满足 Cohn–Elkies 定理 7.9 的全部三条条件且取 $r = 1$：提示验证其 Fourier 变换为紧支函数 $\widehat{f}(\xi) = \bigl(1 - |\xi| + \frac{\sin(2\pi|\xi|)}{2\pi}\bigr)\mathbf{1}_{[-1,1]}(\xi)$，从而精确证明一维球堆积密度 $\Delta_1 = 1$。
6. **7.6** **[编程]**  编写自包含 Python（NumPy）程序：对 $2$ 维六角格 $A_2$、$3$ 维面心立方格 $D_3$ 与 $4$ 维棋盘格 $D_4$，分别计算精确 $\lambda_1(\Lambda)$、对偶格 $\Lambda^*$ 的 $\lambda_n(\Lambda^*)$（经精确搜索短向量）以及覆盖半径近似值 $\mu(\Lambda)$，逐一核验 Minkowski 第二定理夹逼界 (7.1) 与 Banaszczyk 转移不等式 $1 \le \lambda_1(\Lambda)\lambda_n(\Lambda^*) \le n$。
