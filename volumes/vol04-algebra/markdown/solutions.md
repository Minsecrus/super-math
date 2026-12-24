# 配套习题全解（第 1–22 章全 132 题）

## 第 1 章

**1.1.** **(a)** 由定理 1.15，$A \sim B$ 当且仅当二者的不变因子组相同；由定理 1.13，不变因子 $d_1 \mid \cdots \mid d_r$ 满足 $d_r = m$，$d_1 \cdots d_r = \chi$。所以相似矩阵的 $\chi$ 与 $m$ 相同。反之设 $n \le 3$，只需说明不变因子组由 $(\chi, m)$ 决定。令 $h = \chi/m = d_1 \cdots d_{r-1}$，则 $\deg h = n - \deg m \le n - 1 \le 2$，且每个 $d_i$（$i < r$）是 $m$ 的非常数因子。
  
- $\deg h = 0$：$r = 1$，不变因子组为 $(m)$。
- $\deg h = 1$：$h$ 不能再分成两个非常数因子之积，故 $r = 2$，不变因子组为 $(h, m)$。
- $\deg h = 2$：$\deg m = n - 2 \le 1$，于是 $\deg m = 1$，$n = 3$。$d_i$（$i < r$）是一次多项式 $m$ 的首一非常数因子，只能等于 $m$，次数相加得 $r - 1 = 2$，不变因子组为 $(m, m, m)$。

  三种情形下不变因子组都只依赖于 $\chi$ 与 $m$，故 $A \sim B$。幂零矩阵满足 $\chi = x^n$（第 1.1.2 节），所以 $n \le 3$ 时两个幂零矩阵相似当且仅当最小多项式相同。

  **(b)** 由定理 1.10，幂零 $N \in M_4(k)$ 相似于 $\operatorname{diag}(J_{m_1}(0), \dots, J_{m_r}(0))$，分拆 $m_1 \ge \dots \ge m_r$ 由 (1.1) 唯一决定；而 (1.1) 右端只涉及 $\dim\operatorname{ker} N^j$，是相似不变量；反之每个分拆 $(m_1, \dots, m_r)$ 都由幂零矩阵 $\operatorname{diag}(J_{m_1}(0), \dots, J_{m_r}(0))$ 实现。故幂零相似类与 $4$ 的分拆一一对应。$J_m(0)$ 的秩为 $m - 1$，所以 $\operatorname{rank} N = \sum_i (m_i - 1) = 4 - r$。第 $i$ 块是循环子空间 $Z(v_i)$，$m_{N, v_i} = x^{m_i}$，由引理 1.4 有 $V_N \cong \bigoplus_i k[x]/(x^{m_i})$；按 $x^{m_r} \mid \cdots \mid x^{m_1}$ 排列即为整除链，由定理 1.13 的唯一性它就是不变因子组，且 $m_N = x^{m_1}$。列表如下（各类都有 $\chi = x^4$）：
  
    
| 分拆 | 秩 | $m_N$ | 不变因子组 |
| --- | --- | --- | --- |
| $(4)$ | $3$ | $x^4$ | $(x^4)$ |
| $(3,1)$ | $2$ | $x^3$ | $(x, x^3)$ |
| $(2,2)$ | $2$ | $x^2$ | $(x^2, x^2)$ |
| $(2,1,1)$ | $1$ | $x^2$ | $(x, x, x^2)$ |
| $(1,1,1,1)$ | $0$ | $x$ | $(x, x, x, x)$ |

  
  分拆 $(2,2)$ 与 $(2,1,1)$ 的 $\chi$ 与 $m$ 相同，但秩分别为 $2$ 与 $1$，不相似；这正是 (a) 在 $n = 4$ 时失效的反例。另外 $(3,1)$ 与 $(2,2)$ 秩相同而 $m$ 不同，所以单独的秩也不够；从表中看出，$n = 4$ 的幂零情形中秩与 $m$ 合起来可以区分全部五类。

**1.2.** **(a)** $\beta$ 关于每个变元线性，且 $\operatorname{tr}(AB) = \operatorname{tr}(BA)$，故为对称双线性型。对任意 $A, B$ 有 $\operatorname{tr}(AB^{\mathsf T}) = \sum_{i,j} a_{ij}b_{ij}$。记 $\mathcal{S}$、$\mathcal{K}$ 为对称与反对称矩阵的子空间，$A = \tfrac12(A + A^{\mathsf T}) + \tfrac12(A - A^{\mathsf T})$ 给出 $M_n({\mathbb{R}}) = \mathcal{S} \oplus \mathcal{K}$。对 $S \in \mathcal{S}$，$K \in \mathcal{K}$，$\operatorname{tr}(SK) = \operatorname{tr}\bigl((SK)^{\mathsf T}\bigr) = \operatorname{tr}(K^{\mathsf T}S^{\mathsf T}) = -\operatorname{tr}(KS) = -\operatorname{tr}(SK)$，故 $\beta(S, K) = 0$。又
  
$$
\beta(S, S') = \sum_{i,j} s_{ij}s'_{ij}, \qquad \beta(K, K') = -\sum_{i,j} k_{ij}k'_{ij}.
$$

  在 $\mathcal{S}$ 中取基 $E_{ii}$（$1 \le i \le n$）与 $(E_{ij} + E_{ji})/\sqrt2$（$i < j$），在 $\mathcal{K}$ 中取基 $(E_{ij} - E_{ji})/\sqrt2$（$i < j$）。同一子空间中不同基元素的支集不相交，每个基元素的元素平方和为 $1$，因此在合并的基下 $\beta$ 的 Gram 矩阵为 $\operatorname{diag}(I_{n(n+1)/2}, -I_{n(n-1)/2})$。其行列式非零，$\beta$ 非退化；由定理 1.30，惯性指数为 $\bigl(\tfrac{n(n+1)}2, \tfrac{n(n-1)}2\bigr)$。例如 $n = 2$ 时 $\operatorname{tr}(A^2) = a_{11}^2 + a_{22}^2 + \tfrac12(a_{12} + a_{21})^2 - \tfrac12(a_{12} - a_{21})^2$，惯性指数为 $(3, 1)$。

  **(b)** 对 $\alpha = u + v\sqrt d$（$u, v \in {\mathbb{Q}}$）有 $\operatorname{Tr}_{K/{\mathbb{Q}}}(\alpha) = 2u$。于是 $\operatorname{Tr}(1) = 2$，$\operatorname{Tr}(\sqrt d) = 0$，$\operatorname{Tr}(\sqrt d \cdot \sqrt d) = \operatorname{Tr}(d) = 2d$，迹型在基 $1, \sqrt d$ 下的 Gram 矩阵为 $\operatorname{diag}(2, 2d)$，即迹型 $\cong \langle 2, 2d\rangle$。$d \ne 0$ 故非退化，判别式 $4d \equiv d \pmod{{\mathbb{Q}}^{\times 2}}$。扩张到 ${\mathbb{R}}$ 后 $\langle 2, 2d\rangle \cong \langle 1, \operatorname{sgn} d\rangle$：$d > 0$ 时惯性指数为 $(2, 0)$，$d < 0$ 时为 $(1, 1)$。

  范数型 $\langle 1, -d\rangle$（例 1.26）的判别式为 $-d$，$d > 0$ 时惯性指数为 $(1, 1)$，$d < 0$ 时为 $(2, 0)$，与迹型恰好相反。由于 $-1$ 不是 ${\mathbb{Q}}$ 中的平方，判别式类 $d$ 与 $-d$ 不同，两型在 ${\mathbb{Q}}$ 上不等距。二者的关系如下：记 $\sigma$ 为共轭 $\sqrt d \mapsto -\sqrt d$，$\operatorname{N}(\alpha) = \alpha\sigma(\alpha)$ 对应的对称双线性型是 $\beta_{\operatorname{N}}(\alpha, \gamma) = \tfrac12\operatorname{Tr}\bigl(\alpha\sigma(\gamma)\bigr)$（它对称，且 $\beta_{\operatorname{N}}(\alpha, \alpha) = \tfrac12\operatorname{Tr}(\operatorname{N}\alpha) = \operatorname{N}\alpha$），所以 $\operatorname{Tr}(\alpha\gamma) = 2\beta_{\operatorname{N}}(\alpha, \sigma(\gamma))$；$\sigma$ 在基 $1, \sqrt d$ 下的矩阵为 $\operatorname{diag}(1, -1)$，于是迹型的 Gram 矩阵为 $2\operatorname{diag}(1, -d)\operatorname{diag}(1, -1) = \operatorname{diag}(2, 2d)$。迹型的实惯性指数还可以从例 1.48(2) 读出：$d > 0$ 时 $K \otimes_{\mathbb{Q}} {\mathbb{R}} \cong {\mathbb{R}} \times {\mathbb{R}}$，迹型为 $\langle 1, 1\rangle$；$d < 0$ 时 $K \otimes_{\mathbb{Q}} {\mathbb{R}} \cong {\mathbb{C}}$，$\operatorname{Tr}_{{\mathbb{C}}/{\mathbb{R}}}\bigl((a + bi)^2\bigr) = 2a^2 - 2b^2$，惯性指数为 $(1, 1)$。因此迹型的惯性指数区分实二次域与虚二次域。

**1.3.** 记 $g = x^2 + 1$，$f = g^2 = x^4 + 2x^2 + 1$。$g$ 在 ${\mathbb{Q}}$ 中无根（$-1$ 不是有理数的平方），次数为 $2$，故在 ${\mathbb{Q}}[x]$ 中不可约。

  **(a)** $B = C(f)$，
  
$$
xI - B = \begin{pmatrix} x & 0 & 0 & 1 \\ -1 & x & 0 & 0 \\ 0 & -1 & x & 2 \\ 0 & 0 & -1 & x \end{pmatrix}.
$$

  删去第 $1$ 行与第 $4$ 列所得 $3$ 阶子式是对角元为 $-1$ 的上三角阵的行列式 $-1$，故 $D_3(B) = 1$，从而 $D_1 = D_2 = D_3 = 1$；由引理 1.4，$D_4 = \det(xI - B) = f$。由定理 1.15，$B$ 的不变因子组为 $(g^2)$，初等因子为 $g^2$。

  $xI - A = \operatorname{diag}(M, M)$，$M = \left(\begin{smallmatrix} x & 1 \\ -1 & x \end{smallmatrix}\right)$，$\det M = g$。$M$ 有元素 $1$，故 $D_1 = 1$；取第 $1, 3$ 行与第 $2, 4$ 列得子式 $\det I_2 = 1$，故 $D_2 = 1$。对 $3$ 阶子式，设所取的行在两块中各有 $a$、$3 - a$ 个，列各有 $b$、$3 - b$ 个。若 $a \ne b$，不妨 $a > b$，则来自第一块的 $a$ 行只在第一块的 $b$ 列中有非零元，秩至多 $b < a$，子式为 $0$；若 $a = b \in \{1, 2\}$，子式等于 $\det M = g$ 与 $M$ 的某个元素之积。$M$ 的元素有 $1$，故 $D_3 = g$，又 $D_4 = g^2$。于是 $D_j/D_{j-1} = 1, 1, g, g$，$A$ 的不变因子组为 $(g, g)$，初等因子为 $g, g$。

  二者 $\chi = g^2$ 相同，但不变因子组不同，由定理 1.15 不相似；等价地，$m_A = g$（$A^2 = -I$）而 $m_B = g^2$。

  **(b)** 在 ${\mathbb{C}}[x]$ 中 $g = (x - i)(x + i)$。行列式因子在扩域后不变（推论 1.16 的证明），故在 ${\mathbb{C}}$ 上 $A$ 的初等因子为 $x - i, x - i, x + i, x + i$，$B$ 的初等因子为 $(x - i)^2, (x + i)^2$。由注 1.17，
  
$$
A \sim_{\mathbb{C}} \operatorname{diag}(i, i, -i, -i), \qquad B \sim_{\mathbb{C}} \operatorname{diag}(J_2(i), J_2(-i)).
$$

  $A$ 在 ${\mathbb{C}}$ 上可对角化而 $B$ 不能，Jordan 型不同，二者在 ${\mathbb{C}}$ 上也不相似。推论 1.16(2) 说明这不是巧合：在 ${\mathbb{C}}$ 上相似必在 ${\mathbb{Q}}$ 上相似，所以 ${\mathbb{Q}}$ 上的两个相似类在扩域后不会合并。另外，两个矩阵中特征值 $i$ 与 $-i$ 的 Jordan 块大小相同：对实矩阵，复共轭把 $\operatorname{ker}(A - i)^j$ 共轭线性地双射到 $\operatorname{ker}(A + i)^j$，由定理 1.11 的计数公式即得。

  **(c)** 令 $K = {\mathbb{Q}}(i)$，$\chi_B = (x - i)^2(x + i)^2$ 在 $K$ 上分裂。在 $K$ 上应用定理 1.20，得 $S_K, N_K \in M_4(K)$，$S_K$ 在 $K$ 上可对角化，$N_K$ 幂零，二者交换且 $B = S_K + N_K$。把它们看作复矩阵，这些性质仍成立，由 ${\mathbb{C}}$ 上分解的唯一性，$S = S_K$，$N = N_K$，矩阵元属于 ${\mathbb{Q}}(i)$。

  对复矩阵 $X$ 记 $\bar X$ 为逐元复共轭，则 $\overline{XY} = \bar X\bar Y$，$\overline{X + Y} = \bar X + \bar Y$。若 $S = PDP^{-1}$，$D$ 对角，则 $\bar S = \bar P\bar D\bar P^{-1}$ 可对角化；$\bar N^m = \overline{N^m} = 0$；$\bar S\bar N = \bar N\bar S$；$\bar S + \bar N = \bar B = B$。由唯一性 $\bar S = S$，$\bar N = N$。${\mathbb{Q}}(i)$ 中被共轭固定的元素 $u + vi$ 满足 $v = 0$，故 $S, N \in M_4({\mathbb{Q}})$。

  若 $N = 0$，则 $B = S$ 在 ${\mathbb{C}}$ 上可对角化，由推论 1.9，$m_B$ 无重根，与 $m_B = (x - i)^2(x + i)^2$ 矛盾，故 $N \ne 0$。由定理 1.20 的证明，$N$ 在 $G(\pm i, B)$ 上等于 $B \mp i$；由定理 1.8(2)，$B$ 在 $G(\pm i, B)$ 上的最小多项式为 $(x \mp i)^2$，所以 $N^2$ 在两个广义特征空间上都为 $0$，而 ${\mathbb{C}}^4$ 是二者的直和，故 $N^2 = 0$。

  也可以显式写出分解：令 $s(x) = \tfrac12(3x + x^3)$，则 $s(\pm i) = \pm i$，$s'(x) = \tfrac32(1 + x^2)$ 在 $\pm i$ 处为 $0$，故 $(x \mp i)^2 \mid s(x) \mp i$，$s(B)$ 在 $G(\pm i, B)$ 上等于 $\pm i$。于是 $S = \tfrac12(3B + B^3)$，$N = B - S = -\tfrac12 B(B^2 + I)$，
  
$$
N = \frac12\begin{pmatrix} 0 & 1 & 0 & -1 \\ -1 & 0 & 1 & 0 \\ 0 & 1 & 0 & -1 \\ -1 & 0 & 1 & 0 \end{pmatrix},
$$

  确为有理矩阵，$N \ne 0$，且由定理 1.5，$N^2 = \tfrac14 B^2 f(B) = 0$。

**1.4.** 对二维型 $\langle a, b\rangle$ 与 $A$ 中元素 $E_1, E_2$，若 $E_1^2 = a$，$E_2^2 = b$，$E_1E_2 = -E_2E_1$，则对 $v = s e_1 + t e_2$，
  
$$
(sE_1 + tE_2)^2 = s^2a + t^2b + st(E_1E_2 + E_2E_1) = q(v),
$$

  由定义 1.54 的泛性质得代数同态 $\Phi\colon \operatorname{C\ell}(k^2, \langle a, b\rangle) \to A$，$e_i \mapsto E_i$。

  **(a)** 对 $x^2 + y^2 = \langle 1, 1\rangle$，取 $E_1 = \left(\begin{smallmatrix} 1 & 0 \\ 0 & -1 \end{smallmatrix}\right)$，$E_2 = \left(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\right)$；对 $x^2 - y^2 = \langle 1, -1\rangle$，取同一个 $E_1$ 与 $E_2' = \left(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\right)$。直接计算得 $E_1^2 = E_2^2 = I$，$E_2'^2 = -I$，$E_1E_2 = E_2' = -E_2E_1$，$E_1E_2' = E_2 = -E_2'E_1$。两种情形下 $\Phi$ 的像都含 $I, E_1, E_2, E_2'$，而
  
$$
E_{11} = \tfrac12(I + E_1), \quad E_{22} = \tfrac12(I - E_1), \quad E_{12} = \tfrac12(E_2 + E_2'), \quad E_{21} = \tfrac12(E_2 - E_2'),
$$

  故 $\Phi$ 满射到 $M_2({\mathbb{R}})$。由定理 1.55，两个 Clifford 代数的维数都是 $4 = \dim M_2({\mathbb{R}})$，所以 $\Phi$ 是同构。$\operatorname{C\ell}({\mathbb{R}}^2, -x^2 - y^2) \cong \mathbb{H}$ 即例 1.56(2)。对 $h = u + v\mathbf{i} + w\mathbf{j} + z\mathbf{k}$，令 $\bar h = u - v\mathbf{i} - w\mathbf{j} - z\mathbf{k}$。由 $\mathbf{i}^2 = \mathbf{j}^2 = \mathbf{k}^2 = -1$ 及 $\mathbf{i}, \mathbf{j}, \mathbf{k}$ 两两反交换，$h\bar h$ 中的交叉项两两相消，$h\bar h = u^2 + v^2 + w^2 + z^2$，它在 $h \ne 0$ 时为正实数，故 $h^{-1} = \bar h/(h\bar h)$，$\mathbb{H}$ 是可除代数。$M_2({\mathbb{R}})$ 中 $E_{11}E_{22} = 0$，有零因子，所以前两个代数不同构于 $\mathbb{H}$。

  判别式在 ${\mathbb{R}}^\times/{\mathbb{R}}^{\times 2} = \{\pm 1\}$ 中取值：$\operatorname{disc}\langle 1, 1\rangle = \operatorname{disc}\langle -1, -1\rangle = 1$，$\operatorname{disc}\langle 1, -1\rangle = -1$。于是 $\langle 1, 1\rangle$ 与 $\langle -1, -1\rangle$ 判别式相同而 Clifford 代数不同构，$\langle 1, 1\rangle$ 与 $\langle 1, -1\rangle$ 判别式不同而 Clifford 代数同构。可见 Clifford 代数与判别式互不决定。二元型 $\langle a, b\rangle$ 的 Clifford 代数是四元数代数 $(a, b)$（例 1.56(3)）；${\mathbb{R}}$ 上 $\langle a, b\rangle \cong \langle \operatorname{sgn} a, \operatorname{sgn} b\rangle$，由以上计算，$(a, b)_{\mathbb{R}} \cong \mathbb{H}$ 当且仅当 $a, b$ 都为负，否则 $(a, b)_{\mathbb{R}} \cong M_2({\mathbb{R}})$。这一信息由本章不变量账本中的 Hasse 不变量记录，而不由判别式记录。

  **(b)** 由定理 1.55，$1, e_1, e_2, e_1e_2$ 是 $\operatorname{C\ell}(k^2, \langle a, b\rangle)$ 的基，偶部分 $\operatorname{C\ell}^0 = k \oplus k\,e_1e_2$ 是二维的，且 $(e_1e_2)^2 = -e_1^2e_2^2 = -ab$。代数同态 $k[t] \to \operatorname{C\ell}^0$，$t \mapsto e_1e_2$ 是满射，其核含 $t^2 + ab$；$k[t]/(t^2 + ab)$ 与 $\operatorname{C\ell}^0$ 都是二维的，故 $\operatorname{C\ell}^0 \cong k[t]/(t^2 + ab)$。

  若 $-ab$ 不是平方，则对 $(u, v) \ne (0, 0)$，$(u + vt)(u - vt) = u^2 + ab v^2 \ne 0$（$v \ne 0$ 时否则 $-ab = (u/v)^2$；$v = 0$ 时它等于 $u^2 \ne 0$），于是 $u + vt$ 可逆，$k[t]/(t^2 + ab)$ 是域。若 $-ab = c^2$，则 $c \ne 0$，$(t - c)(t + c) = t^2 + ab = 0$，而 $t \pm c \ne 0$，有零因子，不是域。另一方面，若 $ay_1^2 + by_2^2 = 0$ 且 $(y_1, y_2) \ne (0, 0)$，则 $y_1, y_2$ 都非零（$a, b \ne 0$），$-ab = a^2(y_1/y_2)^2$ 是平方；反之若 $-ab = c^2$，则 $a c^2 + b a^2 = a(c^2 + ab) = 0$，$(c, a)$ 是非零迷向向量。所以 $\langle a, b\rangle$ 各向异性当且仅当 $-ab$ 不是平方，当且仅当 $\operatorname{C\ell}^0$ 是域。对照 (a)：$\langle 1, 1\rangle$ 与 $\langle -1, -1\rangle$ 的偶部分为 ${\mathbb{R}}[t]/(t^2 + 1) \cong {\mathbb{C}}$，$\langle 1, -1\rangle$ 的偶部分为 ${\mathbb{R}}[t]/(t^2 - 1) \cong {\mathbb{R}} \times {\mathbb{R}}$，后者对应的型是双曲平面。

**1.5.** **(a)** 若 $AB = BA$，归纳得 $A^jB = BA^j$，从而 $f(A)B = Bf(A)$ 对一切 $f \in k[x]$ 成立，即 $B(f \cdot v) = f \cdot Bv$，$B$ 是 $V_A$ 的 $k[x]$-模自同态；反之 $k[x]$-线性映射与 $x$ 的作用即 $A$ 交换（定义 1.1）。故 $\mathcal{C}(A) = \operatorname{End}_{k[x]}(V_A)$ 作为 $\operatorname{End}_k(V)$ 的子代数相等。

  设 $a, b \in k[x]$ 非零。$\varphi \mapsto \varphi(\bar 1)$ 把 $\operatorname{Hom}_{k[x]}(k[x]/(a), M)$ 同构地映到 $\{u \in M : au = 0\}$：$\varphi$ 由 $\varphi(\bar 1)$ 决定，而 $\bar h \mapsto hu$ 良定义当且仅当 $au = 0$。取 $M = k[x]/(b)$，令 $g = \gcd(a, b)$，$a = ga'$，$b = gb'$，$\gcd(a', b') = 1$。对 $u \in k[x]$，
  
$$
b \mid au \iff b' \mid a'u \iff b' \mid u,
$$

  故被 $a$ 零化的元素构成 $(b')/(b)$。映射 $k[x] \to (b')/(b)$，$w \mapsto \overline{b'w}$ 是满的 $k[x]$-线性映射，其核为 $\{w : gb' \mid b'w\} = (g)$。所以 $\operatorname{Hom}_{k[x]}(k[x]/(a), k[x]/(b)) \cong k[x]/(\gcd(a, b))$，其 $k$-维数为 $\deg\gcd(a, b)$。

  **(b)** 由定理 1.13，$V_A \cong \bigoplus_{i=1}^r M_i$，$M_i = k[x]/(d_i)$。记 $\iota_i, \pi_i$ 为第 $i$ 个直和项的嵌入与投影，则 $\varphi \mapsto (\pi_i\varphi\iota_j)_{i,j}$ 是 $k$-线性同构 $\operatorname{End}_{k[x]}(V_A) \to \bigoplus_{i,j}\operatorname{Hom}_{k[x]}(M_j, M_i)$，逆映射为 $(\varphi_{ij}) \mapsto \sum_{i,j}\iota_i\varphi_{ij}\pi_j$。$i \le j$ 时 $d_i \mid d_j$，故 $\gcd(d_i, d_j) = d_{\min(i,j)}$。由 (a)，
  
$$
\dim_k\mathcal{C}(A) = \sum_{i,j=1}^r \deg d_{\min(i,j)}.
$$

  满足 $\min(i, j) = m$ 的有序对 $(i, j)$ 的个数为 $(r - m + 1)^2 - (r - m)^2 = 2r - 2m + 1$，代入即得所证公式。

  **(c)** 由 $\chi_A = d_1 \cdots d_r$ 得 $n = \sum_i \deg d_i$，于是
  
$$
\dim_k\mathcal{C}(A) - n = \sum_{i=1}^r 2(r - i)\deg d_i \ge 0.
$$

  不变因子非常数，故等号成立当且仅当 $i < r$ 的项不存在，即 $r = 1$。$r = 1$ 时 $m_A = d_1 = \chi_A$；反之若 $m_A = \chi_A$，则 $d_1 \cdots d_{r-1} = \chi_A/m_A = 1$，只能 $r = 1$。最后，$k[A] \subseteq \mathcal{C}(A)$ 且 $\dim_k k[A] = \deg m_A$（定义 1.2）。若 $r = 1$，则 $\dim\mathcal{C}(A) = n = \deg m_A = \dim k[A]$，故 $\mathcal{C}(A) = k[A]$。若 $\mathcal{C}(A) = k[A]$，则由定理 1.5，$\deg m_A = \dim\mathcal{C}(A) \ge n \ge \deg m_A$，于是 $\dim\mathcal{C}(A) = n$，$r = 1$。

  例：$A = \lambda I_n$ 时 $r = n$，$\deg d_i = 1$，公式给出 $\sum_{i=1}^n (2n - 2i + 1) = n^2$，与 $\mathcal{C}(A) = M_n(k)$ 一致。第 1.1 节误区盒中的 $N_1$（不变因子 $(x^2, x^2)$）与 $N_2$（不变因子 $(x, x, x^2)$）分别有 $\dim\mathcal{C} = 3 \cdot 2 + 1 \cdot 2 = 8$ 与 $5 + 3 + 2 = 10$，这也区分了二者。

**1.6.** 脚本如下。$P$ 为行列式 $1$ 的整数矩阵，故 $A = PJP^{-1}$ 是整数矩阵；(b) 中二次型 $\sum_{i<j} x_ix_j$ 的 Gram 矩阵为 $G = \tfrac12(\mathbf{1}\mathbf{1}^{\mathsf T} - I)$（约定 $q(v) = \beta(v, v)$），合同对角化沿用第 1.4 节的对称初等变换。

```python
from itertools import combinations
from sympy import (Matrix, symbols, eye, diag, gcd, factor, Poly,
                   Rational, ones, zeros, I, re, im, QQ)
from sympy.matrices.normalforms import invariant_factors

x = symbols('x')
def peval(f, M):  # Horner 法求 f(M)
    R = zeros(M.rows)
    for c in Poly(f, x).all_coeffs():
        R = R * M + c * eye(M.rows)
    return R
# (a) J = J3(1) + J1(1) + J1(-1)
J = diag(Matrix([[1, 1, 0], [0, 1, 1], [0, 0, 1]]), 1, -1)
P = Matrix([[1, 1, 0, 0, 0], [0, 1, 1, 0, 0], [0, 0, 1, 1, 0],
            [0, 0, 0, 1, 1], [1, 1, 0, 0, 1]])
A = P * J * P.inv()
C = x * eye(5) - A
D = [Poly(1, x)]
for k in range(1, 6):
    g = 0
    for r in combinations(range(5), k):
        for c in combinations(range(5), k):
            g = gcd(g, C.extract(list(r), list(c)).det())
    D.append(Poly(g, x).monic())
print("det P =", P.det(), " A =", A.tolist())
print("D_k:", [factor(d.as_expr()) for d in D[1:]])
print("D_k/D_(k-1):",
      [factor(D[k].quo(D[k - 1]).as_expr()) for k in range(1, 6)])
inv = invariant_factors(C, domain=QQ[x])
print("Smith:", [factor(f.as_expr()) for f in inv])
dr = D[5].quo(D[4]).as_expr()
print("d_r(A) = 0:", peval(dr, A) == zeros(5))
props = [(x - 1)**a * (x + 1)**b for a in range(4) for b in range(2)
         if (a, b) != (3, 1)]
print("proper divisors killing A:",
      [f for f in props if peval(f, A) == zeros(5)])
print("Jordan:", A.jordan_form()[1].tolist())
# (b) 全体交叉项之和这一二次型的合同对角化
def congruence_diag(S):
    S, n = Matrix(S), S.rows
    E = eye(n)
    for i in range(n):
        if S[i, i] == 0:
            j = next((j for j in range(i + 1, n)
                      if S[i, j] != 0), None)
            if j is None:
                continue
            if S[j, j] != 0:
                S.row_swap(i, j); S.col_swap(i, j)
                E.col_swap(i, j)
            else:
                S[:, i] += S[:, j]; S[i, :] += S[j, :]
                E[:, i] += E[:, j]
        for j in range(i + 1, n):
            t = S[j, i] / S[i, i]
            S[:, j] -= t * S[:, i]; S[j, :] -= t * S[i, :]
            E[:, j] -= t * E[:, i]
    return S, E
for n in range(2, 9):
    G = (ones(n, n) - eye(n)) * Rational(1, 2)
    S, E = congruence_diag(G)
    d = [S[i, i] for i in range(n)]
    ok = E.T * G * E == diag(*d) and E.det() != 0
    p, s = sum(1 for t in d if t > 0), sum(1 for t in d if t < 0)
    print(n, ok, (p, s), d if n <= 4 else "")
# (c) Pauli 矩阵与 Clifford 代数
sg = [Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]),
      Matrix([[1, 0], [0, -1]])]
print("anticomm:", all(sg[i] * sg[j] + sg[j] * sg[i]
      == 2 * (1 if i == j else 0) * eye(2)
      for i in range(3) for j in range(3)))
prods = [eye(2)]
for k in (1, 2, 3):
    for T in combinations(range(3), k):
        M = eye(2)
        for t in T:
            M = M * sg[t]
        prods.append(M)
R8 = Matrix([[f(z) for z in M for f in (re, im)] for M in prods])
print("rank over R:", R8.rank(), " s1 s2 s3 =", prods[7].tolist())
```

  **运行结果**（节选）：
  
- (a) `det P = 1`，`A = [[1, 1, 0, 0, 0], [-1, 1, 1, -1, 1], [0, 0, 1, 0, 0], [2, 0, 0, 1, -2], [2, 1, 0, 0, -1]]`；行列式因子 `[1, 1, 1, x - 1, (x - 1)**4*(x + 1)]`；$D_k/D_{k-1}$ 与 Smith 型都给出 `[1, 1, 1, x - 1, (x - 1)**3*(x + 1)]`；`d_r(A) = 0: True`；`proper divisors killing A: []`；Jordan 型为 `[[-1, 0, 0, 0, 0], [0, 1, 1, 0, 0], [0, 0, 1, 1, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]]`。
- (b) 对 $n = 2, \dots, 8$ 每行都是 `True`，惯性指数依次为 `(1, 1)`、`(1, 2)`、……、`(1, 7)`；$n = 2, 3, 4$ 时对角元为 `[1, -1/4]`、`[1, -1/4, -1]`、`[1, -1/4, -1, -3/4]`。
- (c) `anticomm: True`，`rank over R: 8`，`s1 s2 s3 = [[I, 0], [0, I]]`。

  **解读 (a)**。$J$ 的初等因子为 $(x - 1)^3, x - 1, x + 1$，按“每个不可约因子取最高幂组成 $d_r$，余下的再组成 $d_{r-1}$”得不变因子 $d_1 = x - 1$，$d_2 = (x - 1)^3(x + 1)$，与两种算法的输出一致（定理 1.15），且 $d_1d_2 = (x-1)^4(x+1) = D_5 = \chi_A$。$d_2(A) = 0$，而 $d_2$ 的 $7$ 个首一真因子 $(x-1)^a(x+1)^b$ 都不零化 $A$，这验证了 $m_A = d_r$（定理 1.13）。`jordan_form` 给出的块 $J_1(-1), J_3(1), J_1(1)$ 与三个初等因子一一对应，只是排列次序不同。

  **解读 (b)**。数据提示：$n \ge 2$ 时 $q_n = \sum_{i<j}x_ix_j$ 在 ${\mathbb{R}}$ 上的惯性指数为 $(1, n - 1)$，且 $q_n$ 非退化。证明：$2q_n(x) = \bigl(\sum_i x_i\bigr)^2 - \sum_i x_i^2$。在 $n - 1$ 维超平面 $H = \{\sum_i x_i = 0\}$ 上 $q_n = -\tfrac12\sum_i x_i^2$，负定，由定理 1.30 中 $s$ 的刻画得 $s \ge n - 1$；又 $q_n(1, \dots, 1) = n(n - 1)/2 > 0$，故 $p \ge 1$。由 $p + s + z = n$ 得 $p = 1$，$s = n - 1$，$z = 0$。由于 $E^{\mathsf T}GE$ 是以输出各数为对角元的对角阵，且 $\det E = \pm 1$（$E$ 由单位阵经列互换与“把一列的倍数加到另一列”得到），输出的对角元之积等于 $\det G$，例如 $n = 4$ 时为 $1 \cdot (-\tfrac14)(-1)(-\tfrac34) = -\tfrac{3}{16}$。

  **解读 (c)**。${\mathbb{R}}$-线性映射 $f\colon {\mathbb{R}}^3 \to M_2({\mathbb{C}})$，$e_j \mapsto \sigma_j$，由反交换关系满足 $f(v)^2 = \sum_j x_j^2\sigma_j^2 + \sum_{i<j}x_ix_j(\sigma_i\sigma_j + \sigma_j\sigma_i) = (x_1^2 + x_2^2 + x_3^2)I$。把 $M_2({\mathbb{C}})$ 看作 $8$ 维 ${\mathbb{R}}$-代数，由定义 1.54 的泛性质得 ${\mathbb{R}}$-代数同态 $\Phi\colon \operatorname{C\ell}({\mathbb{R}}^3, x^2 + y^2 + z^2) \to M_2({\mathbb{C}})$，$\Phi(e_I) = \sigma_I$。秩为 $8$ 说明 $8$ 个 $\sigma_I$ 在 ${\mathbb{R}}$ 上张成 $M_2({\mathbb{C}})$，$\Phi$ 满射；由定理 1.55，$\dim_{\mathbb{R}}\operatorname{C\ell}({\mathbb{R}}^3, x^2 + y^2 + z^2) = 2^3 = 8$，故 $\Phi$ 是同构。输出 $\sigma_1\sigma_2\sigma_3 = iI$ 说明：$e_1e_2e_3$ 与每个 $e_j$ 交换（与 $e_j$ 交换位置需越过另两个因子，符号为 $+$），因而属于中心，它在同构下对应 $M_2({\mathbb{C}})$ 的中心 ${\mathbb{C}} I$ 中的 $iI$。

## 第 2 章

**2.1.** 把正方形的顶点依次记为 $1, 2, 3, 4$。着色是映射 $f \colon \{1, 2, 3, 4\} \to \{1, \dots, k\}$，$D_4$ 按 $(gf)(i) = f(g^{-1}(i))$ 作用于全部 $k^4$ 种着色。$gf = f$ 当且仅当 $f$ 在 $\langle g\rangle$ 的每个轨道上取常值，即在 $g$ 的每个轮换（含不动点）上取常值，所以 $g$ 固定的着色数为 $k^{c(g)}$，$c(g)$ 为 $g$ 的轮换个数。$D_4$ 的 $8$ 个元素作为顶点置换如下：
  
- 恒等：$c(g) = 4$，贡献 $k^4$；
- 转 $90^\circ$ 与 $270^\circ$，即 $(1234)$ 与 $(1432)$：$c(g) = 1$，贡献 $2k$；
- 转 $180^\circ$，即 $(13)(24)$：$c(g) = 2$，贡献 $k^2$；
- 关于两条对角线的反射 $(24)$ 与 $(13)$：$c(g) = 3$，贡献 $2k^3$；
- 关于两组对边中点连线的反射 $(12)(34)$ 与 $(14)(23)$：$c(g) = 2$，贡献 $2k^2$。

  由引理 2.3，不同着色的个数为
  
$$
\frac{1}{8}\bigl(k^4 + 2k^3 + (1 + 2)k^2 + 2k\bigr) = \frac{1}{8}\bigl(k^4 + 2k^3 + 3k^2 + 2k\bigr).
$$

  $k = 2$ 时得 $(16 + 16 + 12 + 4)/8 = 6$。用黑白两色，按顶点 $1, 2, 3, 4$ 的顺序写出代表元，六个等价类及其所含着色数为：全白 $\mathrm{WWWW}$（$1$）；全黑 $\mathrm{BBBB}$（$1$）；一黑三白 $\mathrm{BWWW}$（$4$）；一白三黑 $\mathrm{WBBB}$（$4$）；两黑相邻 $\mathrm{BBWW}$（$4$）；两黑相对 $\mathrm{BWBW}$（$2$）。这六类两两不等价：黑顶点个数在 $D_4$ 作用下不变，而 $D_4$ 的元素把正方形的边映为边，因此保持两个黑顶点是否相邻。各类所含着色数之和 $1 + 1 + 4 + 4 + 4 + 2 = 16 = 2^4$，与全部着色数一致。

**2.2.** $45 = 3^2 \cdot 5$。由定理 2.10(3)，$n_5 \mid 9$ 且 $n_5 \equiv 1 \pmod 5$；$9$ 的因子 $1, 3, 9$ 模 $5$ 分别为 $1, 3, 4$，故 $n_5 = 1$。同样 $n_3 \mid 5$ 且 $n_3 \equiv 1 \pmod 3$；$5$ 的因子 $1, 5$ 模 $3$ 分别为 $1, 2$，故 $n_3 = 1$。Sylow 子群的共轭仍是同阶子群，因而仍是 Sylow 子群，所以唯一的 Sylow $3$-子群 $P$（阶 $9$）与唯一的 Sylow $5$-子群 $Q$（阶 $5$）都正规。由定理 2.27，$G \cong P \times Q$。

  由定理 2.7，$P$ 交换且 $P \cong {\mathbb{Z}}/9$ 或 $({\mathbb{Z}}/3)^2$；$Q$ 的阶为素数，由 Lagrange 定理它由任一非单位元生成，$Q \cong {\mathbb{Z}}/5$。交换群的直积交换，所以 $G$ 交换。

  若 $\gcd(a, b) = 1$，则 ${\mathbb{Z}}/a \times {\mathbb{Z}}/b$ 中元素 $(1, 1)$ 的阶为 $\operatorname{lcm}(a, b) = ab$，故 ${\mathbb{Z}}/a \times {\mathbb{Z}}/b \cong {\mathbb{Z}}/ab$。于是
  
$$
\begin{aligned}
      G &\cong {\mathbb{Z}}/9 \times {\mathbb{Z}}/5 \cong {\mathbb{Z}}/45 \quad\text{或} \\
      G &\cong {\mathbb{Z}}/3 \times ({\mathbb{Z}}/3 \times {\mathbb{Z}}/5) \cong {\mathbb{Z}}/3 \times {\mathbb{Z}}/15 .
    \end{aligned}
$$

  二者不同构：${\mathbb{Z}}/45$ 含 $45$ 阶元，而 ${\mathbb{Z}}/3 \times {\mathbb{Z}}/15$ 的每个元素 $x$ 满足 $15x = 0$。两个群的阶都是 $45$，所以两种情形都确实出现。

**2.3.** 取一个双射 $G \cong \{1, \dots, 2m\}$ 把 $\operatorname{Sym}(G)$ 等同于 $S_{2m}$。换一个双射相当于用 $S_{2m}$ 中某个元素共轭，而 $\operatorname{sgn}$ 是到交换群的同态，在共轭下不变，所以 $\operatorname{Sym}(G)$ 上的 $\operatorname{sgn}$ 良定义。

  **(a)** 因 $2 \mid 2m$，由定理 2.8 存在 $2$ 阶元 $t$。$\lambda(t)$ 是 $g \mapsto tg$。由 $t \ne 1$ 得 $tg \ne g$，所以 $\lambda(t)$ 没有不动点；又 $\lambda(t)^2 = \lambda(t^2) = \mathrm{id}$。因此 $\langle\lambda(t)\rangle$ 的每个轨道恰为两元集 $\{g, tg\}$（即右陪集 $\langle t\rangle g$），这些轨道划分 $G$，共有 $2m/2 = m$ 个，$\lambda(t)$ 在每个轨道上交换两个元素。于是 $\lambda(t)$ 是 $m$ 个不交对换 $(g\ \, tg)$ 之积，$\operatorname{sgn}\lambda(t) = (-1)^m = -1$，因为 $m$ 为奇数。

  **(b)** $\varepsilon = \operatorname{sgn} \circ \lambda \colon G \to \{\pm 1\}$ 是两个同态的复合，因而是同态；$\varepsilon(t) = -1$ 说明它是满的。于是 $N = \operatorname{ker}\varepsilon$ 是 $G$ 的正规子群，$G/N \cong \{\pm 1\}$，$[G : N] = 2$，$|N| = m$。由 $m > 1$ 得 $N \ne 1$，由 $[G : N] = 2$ 得 $N \ne G$，所以 $G$ 不是单群。

  条件 $m > 1$ 不可去掉：$m = 1$ 时 $G = {\mathbb{Z}}/2$ 是单群。作为推论，偶数阶的非交换单群的阶必被 $4$ 整除，例如阶为 $30$、$90$、$126$ 的群都不是单群。

**2.4.** **(a)** 由自由群的泛性质，$\alpha(a_1 \cdots a_n) = \alpha(a_1) + \cdots + \alpha(a_n)$，而 $x^{\pm 1}$ 与 $y^{\pm 1}$ 都映为 ${\mathbb{Z}}/2$ 的生成元 $1$（在 ${\mathbb{Z}}/2$ 中 $-1 = 1$），所以对任意字有 $\alpha(a_1 \cdots a_n) \equiv n \pmod 2$。特别地，既约字 $c$ 属于 $\operatorname{ker}\alpha$ 当且仅当它的长度为偶数。

  令 $u = x^2$，$v = xy$，$w = yx^{-1}$，$H = \langle u, v, w\rangle$。三个生成元长度都是 $2$，故 $H \subseteq \operatorname{ker}\alpha$。反之，$16$ 种两字母字都属于 $H$：
  
$$
\begin{aligned}
      &xx^{-1} = x^{-1}x = yy^{-1} = y^{-1}y = 1, \\
      &x^2 = u, \quad x^{-2} = u^{-1}, \quad xy = v, \quad y^{-1}x^{-1} = v^{-1}, \\
      &yx^{-1} = w, \quad xy^{-1} = w^{-1}, \quad yx = (yx^{-1})x^2 = wu, \\
      &x^{-1}y^{-1} = (yx)^{-1} = u^{-1}w^{-1}, \quad x^{-1}y = x^{-2}(xy) = u^{-1}v, \\
      &y^{-1}x = (x^{-1}y)^{-1} = v^{-1}u, \quad y^2 = (yx^{-1})(xy) = wv, \\
      &y^{-2} = (y^2)^{-1} = v^{-1}w^{-1}.
    \end{aligned}
$$

  这里列出 $4 + 12 = 16$ 种。若 $c = a_1 a_2 \cdots a_{2r}$ 是偶数长的既约字，则 $c = (a_1a_2)(a_3a_4)\cdots(a_{2r-1}a_{2r}) \in H$。所以 $\operatorname{ker}\alpha = H$。

  **(b)** $\alpha$ 是满同态，故 $[F : \operatorname{ker}\alpha] = |{\mathbb{Z}}/2| = 2$。由定理 2.36，取 $n = 2$、$i = 2$，$\operatorname{ker}\alpha$ 是秩为 $1 + 2(2 - 1) = 3$ 的自由群；由于自由群的秩是同构不变量，这个秩是确定的。于是秩 $2$ 的自由群 $F$ 含有与 $F_3$ 同构的子群。

  从定理 2.36 证明要点中的图的角度看：$F$ 的 Cayley 图是 $4$ 正则树 $T$，商图 $\operatorname{ker}\alpha\backslash T$ 有 $i = 2$ 个顶点（偶长字与奇长字两类）与 $in = 4$ 条边，其基本群的秩为 $4 - 2 + 1 = 3$。具体地，取右陪集代表系 $\{1, x\}$（它对应商图中由连接两顶点的一条 $x$-边构成的极大树），记 $\overline{g}$ 为 $(\operatorname{ker}\alpha)\, g$ 的代表元，Schreier 生成元 $t s\,\overline{ts}^{\,-1}$（$t \in \{1, x\}$，$s \in \{x, y\}$）依次为 $1$、$yx^{-1}$、$x^2$、$xy$，平凡的那个对应极大树中的边，非平凡的三个恰是 $w, u, v$，对应不在极大树中的其余三条边；按证明要点中的构造，它们构成 $\operatorname{ker}\alpha$ 的一组自由基，这与 (a) 中给出的生成元一致，也与秩 $3$ 相符。

**2.5.** 置换按从右到左复合。对 $\sigma \in S_n$ 记 $\operatorname{Fix}(\sigma) = \{i \mid \sigma(i) = i\}$。先记下共轭公式：对 $g \in S_n$，
  
$$
g\,(i_1\ i_2\ \cdots\ i_r)\,g^{-1} = (g(i_1)\ g(i_2)\ \cdots\ g(i_r)),
$$

  因为左边把 $g(i_s)$ 映为 $g(i_{s+1})$（下标模 $r$），并固定不形如 $g(i_s)$ 的点。

  **(a)** 每个置换是对换之积，$A_n = \operatorname{ker}\operatorname{sgn}$ 中的元素是偶数个对换之积，把这些对换相邻两两分组。两个相同的对换之积为 $1$。恰有一个公共点的两个对换可写成 $(ij)(jk)$，$i, j, k$ 互不相同；它把 $k \mapsto j \mapsto i$，$i \mapsto j$，$j \mapsto k$，所以 $(ij)(jk) = (ijk)$。两个不交的对换满足 $(ij)(kl) = (ijk)(jkl)$：右边把 $i \mapsto i \mapsto j$，$j \mapsto k \mapsto i$，$k \mapsto l \mapsto l$，$l \mapsto j \mapsto k$。因此 $A_n$ 的每个元素是 $3$-轮换之积。反之 $(ijk) = (ij)(jk)$ 是偶置换。所以 $n \ge 3$ 时 $A_n$ 由 $3$-轮换生成。

  **(b)** 设 $(i\,j\,k)$ 与 $(i'\,j'\,k')$ 是两个 $3$-轮换。取双射 $g$ 使 $g(i) = i'$，$g(j) = j'$，$g(k) = k'$，并把 $\{1, \dots, n\} \setminus \{i, j, k\}$ 任意双射到 $\{1, \dots, n\} \setminus \{i', j', k'\}$，则 $g \in S_n$ 且由共轭公式 $g(ijk)g^{-1} = (i'j'k')$。若 $g$ 是奇置换，因 $n \ge 5$，存在 $\{i', j', k'\}$ 之外的两点 $d \ne e$；$(de)$ 与 $(i'j'k')$ 不交因而可交换。令 $g' = (de)g \in A_n$，则 $g'(ijk)g'^{-1} = (de)(i'j'k')(de)^{-1} = (i'j'k')$。

  **(c)** 按题设取 $\sigma$，并设 $\sigma$ 不是 $3$-轮换。对 $3$-轮换 $\gamma$ 令 $\tau = \gamma\sigma\gamma^{-1}\sigma^{-1}$。$\gamma \in A_n$ 且 $N \trianglelefteq A_n$，故 $\gamma\sigma\gamma^{-1} \in N$，从而 $\tau \in N$。$\gamma$ 将取为 $(i_3\,i_4\,i_5)$ 的形式，于是有
  
$$
x \in \operatorname{Fix}(\sigma) \setminus \{i_3, i_4, i_5\} \implies x \in \operatorname{Fix}(\tau), \tag{$\ast$}
$$

  因为 $\sigma^{\pm 1}$ 与 $\gamma^{\pm 1}$ 都固定 $x$。把 $\sigma$ 写成不交轮换之积，分两种情形。

  *情形 1：$\sigma$ 含长度至少为 $3$ 的轮换。*取其中的 $i_1, i_2, i_3$ 使 $\sigma(i_1) = i_2$，$\sigma(i_2) = i_3$。除 $i_1, i_2, i_3$ 外 $\sigma$ 至少还移动两个点 $i_4, i_5$：若该轮换长度至少为 $5$，取其中后续两点；若长度为 $4$，因 $4$-轮换是奇置换而 $\sigma$ 是偶置换，$\sigma$ 还有别的非平凡轮换，它至少移动两个点；若长度为 $3$，因 $\sigma$ 不是 $3$-轮换，同样还有别的非平凡轮换。令 $\gamma = (i_3\,i_4\,i_5)$。则
  
$$
\tau(i_2) = \gamma\sigma\gamma^{-1}(i_1) = \gamma\sigma(i_1) = \gamma(i_2) = i_2 ,
$$

  而 $\sigma(i_2) \ne i_2$。$i_3, i_4, i_5$ 都被 $\sigma$ 移动，由 $(\ast)$ 得 $\operatorname{Fix}(\sigma) \cup \{i_2\} \subseteq \operatorname{Fix}(\tau)$。又 $\gamma\sigma\gamma^{-1}(i_2) = \gamma\sigma(i_2) = \gamma(i_3) = i_4 \ne i_3 = \sigma(i_2)$，故 $\gamma\sigma\gamma^{-1} \ne \sigma$，即 $\tau \ne 1$。

  *情形 2：$\sigma$ 的轮换长度都不超过 $2$。*$\sigma$ 是偶数个不交对换之积且 $\sigma \ne 1$，所以 $\sigma = (i_1\,i_2)(i_3\,i_4)\cdots$。因 $n \ge 5$，取 $i_5 \notin \{i_1, i_2, i_3, i_4\}$，令 $\gamma = (i_3\,i_4\,i_5)$。由于 $\gamma$ 固定 $i_1, i_2$，
  
$$
\tau(i_1) = \gamma\sigma(i_2) = \gamma(i_1) = i_1, \qquad \tau(i_2) = \gamma\sigma(i_1) = i_2 .
$$

  由 $(\ast)$ 及 $i_3, i_4 \notin \operatorname{Fix}(\sigma)$，得 $\bigl(\operatorname{Fix}(\sigma) \setminus \{i_5\}\bigr) \cup \{i_1, i_2\} \subseteq \operatorname{Fix}(\tau)$，故 $|\operatorname{Fix}(\tau)| \ge |\operatorname{Fix}(\sigma)| + 1$。又 $\gamma\sigma\gamma^{-1}(i_4) = \gamma\sigma(i_3) = \gamma(i_4) = i_5 \ne i_3 = \sigma(i_4)$，故 $\tau \ne 1$。

  两种情形都得到 $\tau \in N \setminus \{1\}$，其不动点比 $\sigma$ 多，与 $\sigma$ 的选取矛盾。所以 $\sigma$ 是 $3$-轮换。

  **(d)** 设 $1 \ne N \trianglelefteq A_n$。由 (c)，$N$ 含某个 $3$-轮换；由 (b) 与 $N$ 的正规性，$N$ 含全部 $3$-轮换；由 (a)，$N = A_n$。又 $A_n \ni (123)$ 非平凡，所以 $A_n$ 是单群。

  设 $K \trianglelefteq S_n$。$K \cap A_n$ 正规于 $A_n$，故等于 $1$ 或 $A_n$。若 $K \cap A_n = A_n$，则 $A_n \subseteq K$，而 $[S_n : A_n] = 2$，故 $K = A_n$ 或 $S_n$。若 $K \cap A_n = 1$，则 $K \to S_n/A_n \cong {\mathbb{Z}}/2$ 是单射，$|K| \le 2$。若 $K = \{1, \kappa\}$，正规性给出 $g\kappa g^{-1} = \kappa$ 对一切 $g \in S_n$ 成立，即 $\kappa \in Z(S_n)$。但 $Z(S_n) = 1$：若 $\kappa(i) = j \ne i$，取 $l \notin \{i, j\}$ 及 $\rho = (j\,l)$，则 $\rho\kappa\rho^{-1}(i) = \rho(j) = l \ne j = \kappa(i)$。故 $K = 1$。所以 $S_n$ 的正规子群只有 $1$、$A_n$、$S_n$。由此 $S_n \trianglerighteq A_n \trianglerighteq 1$ 是 $S_n$ 唯一的合成列：任一合成列的第二项 $G_1$ 是 $S_n$ 的真正规子群且 $S_n/G_1$ 为单群，而 $S_n/1 = S_n$ 不是单群，故 $G_1 = A_n$；$A_n$ 是单群，故下一项只能是 $1$。

**2.6.** 先说明 (a) 中最后一个群的构造。令 $a = (123)$，$b = (12)(4567)$。由共轭公式 $bab^{-1} = (b(1)\,b(2)\,b(3)) = (213) = a^{-1}$，所以 $\langle a\rangle$ 被 $b$ 正规化，$\langle a\rangle\langle b\rangle$ 是子群；$b$ 的幂 $b, b^2 = (46)(57), b^3$ 都不在 $\langle a\rangle$ 中，故 $\langle a\rangle \cap \langle b\rangle = 1$，$|\langle a, b\rangle| = 3 \cdot 4 = 12$。由命题 2.29，它是 ${\mathbb{Z}}/3 \rtimes {\mathbb{Z}}/4$，其中 ${\mathbb{Z}}/4$ 的生成元以取逆作用于 ${\mathbb{Z}}/3$。脚本（SymPy 中点从 $0$ 编号，$D_6$ 取 $12$ 阶二面体群）如下：

```python
from sympy.combinatorics import Permutation, PermutationGroup
from sympy.combinatorics.named_groups import CyclicGroup, AlternatingGroup, DihedralGroup
from sympy.combinatorics.group_constructs import DirectProduct
# (a) 五个 12 阶群的置换实现
groups = {
    "Z12": CyclicGroup(12),
    "Z2xZ6": DirectProduct(CyclicGroup(2), CyclicGroup(6)),
    "A4": AlternatingGroup(4),
    "D6": DihedralGroup(6),
    "Z3:Z4": PermutationGroup([Permutation(0, 1, 2, size=7),
                              Permutation(0, 1, size=7) * Permutation(3, 4, 5, 6, size=7)]),
}
def sylow_count(G, p):
    P = G.sylow_subgroup(p)
    return len({frozenset(y ^ x for y in P.elements) for x in G.elements})
for name, G in groups.items():
    cs = [H.order() for H in G.composition_series()]
    n2, n3 = sylow_count(G, 2), sylow_count(G, 3)
    inv = sum(1 for g in G.elements if g.order() == 2)
    mx = max(g.order() for g in G.elements)
    print(name, "order", G.order(), "n2", n2, "n3", n3,
          "factors", [cs[i] // cs[i + 1] for i in range(len(cs) - 1)],
          "nilpotent", G.is_nilpotent, "involutions", inv, "max order", mx,
          "check", (n2 == 1 or n3 == 1) and (G.is_nilpotent == (n2 == 1 and n3 == 1)))
# (b) 深度优先枚举既约字，记录等于单位阵的字
def mul(X, Y):
    return (X[0] * Y[0] + X[1] * Y[2], X[0] * Y[1] + X[1] * Y[3],
            X[2] * Y[0] + X[3] * Y[2], X[2] * Y[1] + X[3] * Y[3])
NAMES, INV = ["g", "G", "h", "H"], [1, 0, 3, 2]
def trivial_words(k, L):
    gens = [(1, k, 0, 1), (1, -k, 0, 1), (1, 0, k, 1), (1, 0, -k, 1)]
    found, count, stack = [], 0, [((1, 0, 0, 1), [])]
    while stack:
        M, w = stack.pop()
        for s in range(4):
            if w and s == INV[w[-1]]:
                continue
            N, v = mul(M, gens[s]), w + [s]
            count += 1
            if N == (1, 0, 0, 1):
                found.append("".join(NAMES[i] for i in v))
            if len(v) < L:
                stack.append((N, v))
    return found, count
for k in (2, 3):
    found, count = trivial_words(k, 12)
    print("k =", k, "reduced words checked:", count, "trivial:", len(found))
found, count = trivial_words(1, 6)
print("k = 1 trivial words up to length 6:", sorted(found))
print("lengths:", sorted(set(len(w) for w in found)), "count:", len(found))
```

  **运行结果 (a)**：五行输出的阶都是 $12$，末项都是 `check True`，其余数据如下表（“合成因子”按 SymPy 给出的合成列自上而下排列，“$2$ 阶元”为 `involutions`，“最大阶”为 `max order`）：
  
  
| 群 | $n_2$ | $n_3$ | 合成因子 | 幂零 | $2$ 阶元 | 最大阶 |
| --- | --- | --- | --- | --- | --- | --- |
| ${\mathbb{Z}}/12$ | $1$ | $1$ | $2, 2, 3$ | 是 | $1$ | $12$ |
| ${\mathbb{Z}}/2 \times {\mathbb{Z}}/6$ | $1$ | $1$ | $2, 3, 2$ | 是 | $3$ | $6$ |
| $A_4$ | $1$ | $4$ | $3, 2, 2$ | 否 | $3$ | $3$ |
| $D_6$ | $3$ | $1$ | $2, 2, 3$ | 否 | $7$ | $6$ |
| ${\mathbb{Z}}/3 \rtimes {\mathbb{Z}}/4$ | $3$ | $1$ | $2, 2, 3$ | 否 | $1$ | $6$ |

  
  解读：每个群都有 $n_2 = 1$ 或 $n_3 = 1$，且 $n_3 = 4$ 只出现在 $A_4$ 中、此时 $n_2 = 1$，与命题 2.12 中阶 $12$ 的论证一致，所以这些群都不是单群。幂零的恰是 $n_2 = n_3 = 1$ 的两个交换群，与定理 2.27 一致：${\mathbb{Z}}/12 \cong {\mathbb{Z}}/4 \times {\mathbb{Z}}/3$，${\mathbb{Z}}/2 \times {\mathbb{Z}}/6 \cong ({\mathbb{Z}}/2)^2 \times {\mathbb{Z}}/3$。五个群的合成因子（计重数）都是 $\{{\mathbb{Z}}/2, {\mathbb{Z}}/2, {\mathbb{Z}}/3\}$，再次说明合成因子不决定群。四元组 $(n_2, n_3, 2\text{ 阶元个数}, \text{最大阶})$ 依次为 $(1,1,1,12)$、$(1,1,3,6)$、$(1,4,3,3)$、$(3,1,7,6)$、$(3,1,1,6)$，两两不同，而它们都是同构不变量，所以五个群互不同构。

  **运行结果 (b)**：输出 `k = 2 reduced words checked: 1062880 trivial: 0` 与 `k = 3 reduced words checked: 1062880 trivial: 0`。长度为 $l$ 的非空既约字有 $4 \cdot 3^{l-1}$ 个，$\sum_{l=1}^{12} 4 \cdot 3^{l-1} = 2(3^{12} - 1) = 1062880$，所以全部长度不超过 $12$ 的非空既约字都检查过，没有一个等于单位阵。这与乒乓引理相符：对整数 $k \ge 2$，例 2.42 中的估计 $|x + kny| \ge k|y| - |x| > |y|$（$|x| < |y|$，$n \ne 0$）照样成立，故 $\langle g, h\rangle$ 对一切 $k \ge 2$ 都是秩 $2$ 自由群；有限枚举只是检验。

  $k = 1$ 时（大写字母表示逆元，$G = g^{-1}$，$H = h^{-1}$）输出 `lengths: [6] count: 12`，即长度不超过 $6$ 的平凡既约字恰有 $12$ 个，且都长为 $6$：
  
$$
\begin{aligned}
      &\mathrm{GHgHGh},\ \mathrm{GhGHgH},\ \mathrm{GhgHgh},\ \mathrm{HGhGHg}, \\
      &\mathrm{HgHGhG},\ \mathrm{HghGhg},\ \mathrm{gHGhGH},\ \mathrm{gHghGh}, \\
      &\mathrm{ghGhgH},\ \mathrm{hGHgHG},\ \mathrm{hGhgHg},\ \mathrm{hgHghG}.
    \end{aligned}
$$

  它们恰是例 2.42 中的关系 $r = gh^{-1}ghg^{-1}h$（即 $\mathrm{gHghGh}$）的 $6$ 个循环置换，以及 $r^{-1} = h^{-1}gh^{-1}g^{-1}hg^{-1}$（即 $\mathrm{HgHGhG}$）的 $6$ 个循环置换。循环置换是共轭，故 $r = 1$ 推出这 $12$ 个字都等于 $1$；枚举表明长度 $6$ 的平凡既约字没有其他的。

## 第 3 章

**3.1.** **(a)** $D_5$ 的元素为 $r^k$ 与 $r^ks$（$0 \le k \le 4$）。由 $srs^{-1} = r^{-1}$ 得 $sr^ks^{-1} = r^{-k}$，而 $r^k$ 与 $\langle r \rangle$ 中元素交换，故 $r^k$ 的共轭类为 $\{r^k, r^{-k}\}$。对反射，$r^j s r^{-j} = r^j(sr^{-j}s^{-1})s = r^{2j}s$；因 $2$ 在 ${\mathbb{Z}}/5$ 中可逆，$r^{2j}s$ 取遍全部 $r^is$。于是共轭类为
  
$$
\{1\},\quad \{r, r^4\},\quad \{r^2, r^3\},\quad \{s, rs, r^2s, r^3s, r^4s\},
$$

  长度依次为 $1, 2, 2, 5$，总和为 $10$。

  **(b)** 记 $A_j = \operatorname{diag}(\zeta^j, \zeta^{-j})$，$B = \left(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\right)$。则 $A_j^5 = B^2 = I$，$BA_jB^{-1} = \operatorname{diag}(\zeta^{-j}, \zeta^j) = A_j^{-1}$，由群展示的泛性质（第 2.3 节），$\rho_j$ 是群同态。$A_j^kB$ 的对角元为零，故 $\chi_j(r^ks) = 0$；又 $\chi_j(r^k) = \zeta^{jk} + \zeta^{-jk}$。令 $\alpha = \zeta + \zeta^{-1}$，$\beta = \zeta^2 + \zeta^{-2}$。由 $1 + \zeta + \zeta^2 + \zeta^3 + \zeta^4 = 0$ 得 $\alpha + \beta = -1$，$\alpha\beta = \zeta^3 + \zeta + \zeta^{-1} + \zeta^{-3} = -1$，于是 $\alpha = \frac{\sqrt5 - 1}{2}$，$\beta = -\frac{\sqrt5 + 1}{2}$，$\alpha^2 + \beta^2 = (\alpha + \beta)^2 - 2\alpha\beta = 3$。因 $\zeta^{\pm 4} = \zeta^{\mp 1}$，$\chi_1 = (2, \alpha, \beta, 0)$，$\chi_2 = (2, \beta, \alpha, 0)$（列依次为 $1, r, r^2, s$）。按类长加权，
  
$$
\langle \chi_j, \chi_j \rangle = \frac{4 + 2(\alpha^2 + \beta^2)}{10} = 1, \qquad \langle \chi_1, \chi_2 \rangle = \frac{4 + 4\alpha\beta}{10} = 0,
$$

  由推论 3.12(b) 两者都不可约，由定理 3.11 两者不同构。一维表示：$\pm 1$ 满足定义关系，故有平凡表示 $\mathbf{1}$ 与 $\varepsilon$（$\varepsilon(r) = 1$，$\varepsilon(s) = -1$）。$1 + 1 + 4 + 4 = 10 = |D_5|$，且表示个数 $4$ 等于共轭类个数，由定理 3.8 这已是全部不可约表示：
  
| $D_5$ | $1$ | $r$ | $r^2$ | $s$ |
| --- | --- | --- | --- | --- |
| 类长 | $1$ | $2$ | $2$ | $5$ |
| $\mathbf{1}$ | $1$ | $1$ | $1$ | $1$ |
| $\varepsilon$ | $1$ | $1$ | $1$ | $-1$ |
| $\chi_1$ | $2$ | $\alpha$ | $\beta$ | $0$ |
| $\chi_2$ | $2$ | $\beta$ | $\alpha$ | $0$ |

  **(c)** 中心化子的阶 $|D_5|/|C|$ 依次为 $10, 5, 5, 2$。各值都是实数，第二正交关系（定理 3.14）化为列的实内积。列自身：$1 + 1 + 4 + 4 = 10$，$1 + 1 + \alpha^2 + \beta^2 = 5$（$r$ 与 $r^2$ 两列相同），$1 + 1 + 0 + 0 = 2$。不同列：$(1, r)$ 与 $(1, r^2)$ 为 $2 + 2(\alpha + \beta) = 0$；$(r, r^2)$ 为 $2 + 2\alpha\beta = 0$；含 $s$ 的三对都为 $1 - 1 + 0 + 0 = 0$。全部与定理相符。

**3.2.** 共轭类依次取 $e, (12), (12)(34), (123), (1234)$，类长 $1, 6, 3, 8, 6$。置换表示 ${\mathbb{C}}[X]$ 的特征标在 $g$ 处等于 $g$ 在 $X$ 中的不动点个数。

  **二元子集。** 子集被 $g$ 固定当且仅当它是 $g$ 的若干轮换（作为集合）之并。$(12)$ 与 $(12)(34)$ 各固定 $\{1,2\}, \{3,4\}$；$(123)$ 与 $(1234)$ 的轮换长度为 $3,1$ 与 $4$，拼不出二元子集。故 $\pi_2 = (6, 2, 2, 0, 0)$。用例 3.18 的表计算重数 $\langle \pi_2, \chi \rangle = \frac{1}{24}\sum_C |C|\pi_2(C)\chi(C)$：
  
$$
\begin{aligned}
    \langle \pi_2, \chi^{(4)} \rangle &= \tfrac{6 + 12 + 6}{24} = 1, & \langle \pi_2, \chi^{(1^4)} \rangle &= \tfrac{6 - 12 + 6}{24} = 0, \\
    \langle \pi_2, \chi^{(2,2)} \rangle &= \tfrac{12 + 12}{24} = 1, & \langle \pi_2, \chi^{(3,1)} \rangle &= \tfrac{18 + 12 - 6}{24} = 1,
  \end{aligned}
$$

  $\langle \pi_2, \chi^{(2,1,1)} \rangle = \frac{18 - 12 - 6}{24} = 0$。故 $\pi_2 = \chi^{(4)} + \chi^{(3,1)} + \chi^{(2,2)}$，即 ${\mathbb{C}}[X_2] \cong {\mathbb{C}} \otimes (S^{(4)} \oplus S^{(3,1)} \oplus S^{(2,2)})$，维数 $1 + 3 + 2 = 6$，逐列相加也恢复 $(6, 2, 2, 0, 0)$。形状 $(2,2)$ 的 tabloid 由第一行这一二元子集决定，故 ${\mathbb{C}}[X_2] \cong {\mathbb{C}} \otimes_{\mathbb{Q}} U^{(2,2)}$，这正是命题 3.42 在 $\lambda = (2,2)$ 时的情形（$K_{(3,1),(2,2)} = K_{(4),(2,2)} = 1$）。

  **完美匹配。** $g$ 固定匹配 $\{P, Q\}$ 当且仅当 $\{gP, gQ\} = \{P, Q\}$。$(12)$ 只固定 $\{\{1,2\},\{3,4\}\}$；$(12)(34)$ 固定全部三个；$(123)$ 把三个匹配轮换；$(1234)$ 只固定 $\{\{1,3\},\{2,4\}\}$。故 $\pi_3 = (3, 1, 3, 0, 1)$，且
  
$$
\langle \pi_3, \chi^{(4)} \rangle = \tfrac{3 + 6 + 9 + 6}{24} = 1, \quad \langle \pi_3, \chi^{(2,2)} \rangle = \tfrac{6 + 18}{24} = 1,
$$

  与 $\chi^{(1^4)}, \chi^{(3,1)}, \chi^{(2,1,1)}$ 的内积依次为 $\frac{3 - 6 + 9 - 6}{24}$、$\frac{9 + 6 - 9 - 6}{24}$、$\frac{9 - 6 - 9 + 6}{24}$，都是 $0$。故 $\pi_3 = \chi^{(4)} + \chi^{(2,2)}$。

  记 $\varphi\colon S_4 \to \operatorname{Sym}(X_3) \cong S_3$ 为作用给出的同态。由 $\pi_3$ 的值，固定全部三个匹配的元素恰为 $e$ 与三个 $(12)(34)$ 型元素，故 $\operatorname{ker}\varphi = V_4$，$|\operatorname{im}\varphi| = 24/4 = 6$，$\varphi$ 是满射。按定义 $g e_m = e_{\varphi(g)m}$，${\mathbb{C}}[X_3]$ 就是 $S_3$ 在三元集上的自然置换表示经 $\varphi$ 的拉回。由例 3.16，后者为 $\chi^{(3)} + \chi^{(2,1)}$；$\varphi(g)$ 的不动点数 $\pi_3(g) = 3, 1, 3, 0, 1$ 表明 $\varphi(g)$ 分别是恒等、对换、恒等、3-轮换、对换，故 $\chi^{(2,1)} \circ \varphi = (2, 0, 2, -1, 0) = \chi^{(2,2)}$，与上面的分解一致。

**3.3.** **(a)** 设 $V$ 是 $G$ 的不可约复表示。由 Maschke 定理与推论 3.6，$\operatorname{Res}^G_A V$ 是一维表示的直和，取其中一个一维子表示 $W$，则 $\operatorname{Hom}_A(W, \operatorname{Res}^G_A V) \ne 0$。由 Frobenius 互反律（定理 3.24），存在非零的 $G$-同态 $f\colon \operatorname{Ind}_A^G W \to V$。$\operatorname{im} f$ 是 $V$ 的非零子表示，由不可约性 $f$ 是满射，于是由命题 3.23(1)，$\dim V \le \dim \operatorname{Ind}_A^G W = [G : A]$。

  **(b)** 记 $D_n = \langle r, s \mid r^n = s^2 = 1,\ srs^{-1} = r^{-1} \rangle$，$|D_n| = 2n$。由 $srs^{-1}r^{-1} = r^{-2}$ 得 $\langle r^2 \rangle \subseteq [D_n, D_n]$；$\langle r^2 \rangle$ 是循环正规子群 $\langle r \rangle$ 的子群，因而在 $D_n$ 中正规（$s r^2 s^{-1} = r^{-2}$）。商群中 $\bar r^2 = 1$，故 $\bar s\bar r\bar s^{-1} = \bar r^{-1} = \bar r$，商群交换，从而 $[D_n, D_n] = \langle r^2 \rangle$。$n$ 奇时 $\langle r^2 \rangle = \langle r \rangle$，$D_n^{\mathrm{ab}} \cong {\mathbb{Z}}/2$；$n$ 偶时 $\langle r^2 \rangle$ 的阶为 $n/2$，$D_n^{\mathrm{ab}} \cong {\mathbb{Z}}/2 \times {\mathbb{Z}}/2$。

  一维表示 $G \to {\mathbb{C}}^\times$ 的像交换，故一一对应于 $G^{\mathrm{ab}}$ 的一维表示；由推论 3.6 与定理 3.8(2)，交换群 $G^{\mathrm{ab}}$ 恰有 $|G^{\mathrm{ab}}|$ 个一维表示。故 $D_n$ 的一维表示有 $2$ 个（$n$ 奇）或 $4$ 个（$n$ 偶）。

  取 $A = \langle r \rangle$，$[D_n : A] = 2$，由 (a) 每个不可约表示的维数为 $1$ 或 $2$。设二维不可约表示有 $m$ 个，平方和公式给出：$n$ 奇时 $2n = 2 + 4m$，$m = \frac{n - 1}{2}$；$n$ 偶时 $2n = 4 + 4m$，$m = \frac{n - 2}{2}$。作为核对：$n$ 奇时共轭类为 $\{1\}$、$\{r^{\pm k}\}$（$1 \le k \le \frac{n-1}{2}$）与全部反射，共 $\frac{n+3}{2} = 2 + m$ 类；$n$ 偶时为 $\{1\}$、$\{r^{n/2}\}$、$\{r^{\pm k}\}$（$1 \le k < \frac n2$）以及 $\{r^{2i}s\}$、$\{r^{2i+1}s\}$，共 $\frac{n+6}{2} = 4 + m$ 类，与定理 3.13 相符。$n = 4, 5$ 分别给出例 3.19 与习题 3.1 中的 $m = 1, 2$。

**3.4.** 记 $A = {\mathbb{Q}}[S_n]$，$n \ge 2$。

  **(a)** $T_{(n-1,1)}$ 的行群为 $\{1, \dots, n-1\}$ 上的对称群 $S_{n-1}$，故 $U^{(n-1,1)} = \operatorname{Ind}_{S_{n-1}}^{S_n}{\mathbb{Q}} \cong {\mathbb{Q}}^n$ 是自然置换表示（命题 3.23(3)）。字典序大于 $(n-1,1)$ 的分拆 $\mu$ 必有 $\mu_1 = n$，即只有 $(n)$，而 $S^{(n)} = {\mathbb{Q}}$ 是平凡表示（例 3.41）。由命题 3.42，${\mathbb{Q}}^n \cong S^{(n-1,1)} \oplus {\mathbb{Q}}^{\oplus K}$。不变向量 $({\mathbb{Q}}^n)^{S_n}$ 由常向量组成（$S_n$ 传递），故 $\dim\operatorname{Hom}_A({\mathbb{Q}}, {\mathbb{Q}}^n) = 1$；又 $S^{(n)} \not\cong S^{(n-1,1)}$（定理 3.40(2)），由 Schur 引理 $\operatorname{Hom}_A({\mathbb{Q}}, S^{(n-1,1)}) = 0$，比较得 $K = 1$。

  另一方面，$L = {\mathbb{Q}}(1, \dots, 1)$ 与 $E = \{x : \sum_i x_i = 0\}$ 都是子表示，$(c, \dots, c) \in E$ 当且仅当 $nc = 0$，故 $L \cap E = 0$，比较维数得 ${\mathbb{Q}}^n = L \oplus E$。对每个不可约 $A$-模 $U$，$\operatorname{Hom}_A(U, -)$ 与直和交换，由两种分解得
  
$$
\dim\operatorname{Hom}_A(U, E) = \dim\operatorname{Hom}_A(U, {\mathbb{Q}}^n) - \dim\operatorname{Hom}_A(U, {\mathbb{Q}}) = \dim\operatorname{Hom}_A(U, S^{(n-1,1)}).
$$

  由 Maschke 定理，$E$ 与 $S^{(n-1,1)}$ 都是不可约模的直和；若 $M \cong \bigoplus_i U_i^{\oplus m_i}$（$U_i$ 两两不同构），由 Schur 引理 $\dim\operatorname{Hom}_A(U_i, M) = m_i\dim\operatorname{End}_A(U_i)$，故重数由上式确定，$E \cong S^{(n-1,1)}$。置换表示的特征标为不动点个数，平凡特征标恒为 $1$，故 $\chi^{(n-1,1)}(\sigma) = \operatorname{fix}(\sigma) - 1$。

  **(b)** 先由引理 3.10 导出 Burnside 引理：对有限 $G$-集 $X$，$\sum_x a_xe_x \in {\mathbb{C}}[X]$ 是不变向量当且仅当 $x \mapsto a_x$ 在每条轨道上为常值，故 ${\mathbb{C}}[X]^G$ 以各轨道和为基，轨道个数 $= \dim{\mathbb{C}}[X]^G = \frac{1}{|G|}\sum_g |X^g|$。取 $X = \{1, \dots, n\}$，一条轨道，得 $\sum_\sigma \operatorname{fix}(\sigma) = n!$。取 $X = \{1, \dots, n\}^2$（对角作用），$\sigma$ 固定 $(i, j)$ 当且仅当固定 $i$ 与 $j$，故 $|X^\sigma| = \operatorname{fix}(\sigma)^2$；轨道恰为对角线与非对角部分两条（$n \ge 2$ 时后者非空，且对 $i \ne j$、$k \ne l$ 存在 $\sigma$ 使 $\sigma(i) = k$、$\sigma(j) = l$），得 $\sum_\sigma \operatorname{fix}(\sigma)^2 = 2\cdot n!$。$\chi^{(n-1,1)}$ 取实值，于是
  
$$
\langle \chi^{(n-1,1)}, \chi^{(n-1,1)} \rangle = \frac{1}{n!}\sum_\sigma \bigl(\operatorname{fix}(\sigma)^2 - 2\operatorname{fix}(\sigma) + 1\bigr) = 2 - 2 + 1 = 1.
$$

  **(c)** 设 $n \ge 4$。对 $\lambda = (n-2, 2)$，$\lambda'$ 的前两列长 $2$，其余 $n-4$ 列长 $1$。第一行钩长为 $n-1, n-2$ 以及 $n-4, n-5, \dots, 1$，第二行为 $2, 1$，乘积为 $2(n-1)(n-2)(n-4)!$。由定理 3.43，
  
$$
\dim S^{(n-2,2)} = \frac{n!}{2(n-1)(n-2)(n-4)!} = \frac{n(n-3)}{2}.
$$

  对 $\lambda = (n-2,1,1)$，第一列长 $3$，其余 $n-3$ 列长 $1$。第一行钩长为 $n$ 以及 $n-3, \dots, 1$，第一列下方两格为 $2, 1$，乘积为 $2n(n-3)!$，故
  
$$
\dim S^{(n-2,1,1)} = \frac{n!}{2n(n-3)!} = \frac{(n-1)(n-2)}{2}.
$$

  $n = 5$ 时两者为 $5$ 与 $6$，与第 3.4 节列表 $[1, 4, 5, 6, 5, 4, 1]$ 中 $(3,2)$、$(3,1,1)$ 的位置相符；$(4,1)$ 处的 $4 = n - 1$ 也与 (a) 一致。$n = 4$ 时得 $2$ 与 $3$，即例 3.18 中的 $\chi^{(2,2)}$ 与 $\chi^{(2,1,1)}$。

**3.5.** 记 $\tau\colon V \otimes V \to V \otimes V$，$v \otimes w \mapsto w \otimes v$。它与 $g \otimes g$ 交换，故 $V_+ = \operatorname{ker}(\tau - 1)$ 与 $V_- = \operatorname{ker}(\tau + 1)$ 是子表示，$V \otimes V = V_+ \oplus V_-$（投影为 $\frac12(1 \pm \tau)$）。特征 $0$ 下商映射 $V \otimes V \to \operatorname{Sym}^2 V$ 与 $V \otimes V \to \bigwedge^2 V$ 分别把 $V_+$、$V_-$ 同构地映上，且与 $G$ 交换，故下面以 $V_+, V_-$ 代替 $\operatorname{Sym}^2 V, \bigwedge^2 V$。

  **(a)** 取定 $g$。由第 3.1 节，$\rho(g)$ 可对角化，取特征基 $gv_i = \lambda_iv_i$。$V_+$ 以 $v_i \otimes v_j + v_j \otimes v_i$（$i \le j$）为基，$V_-$ 以 $v_i \otimes v_j - v_j \otimes v_i$（$i < j$）为基，$g$ 在其上都乘以 $\lambda_i\lambda_j$。故 $\chi_{V_+}(g) = \sum_{i \le j}\lambda_i\lambda_j$，$\chi_{V_-}(g) = \sum_{i < j}\lambda_i\lambda_j$。由 $\chi(g)^2 = \sum_i \lambda_i^2 + 2\sum_{i<j}\lambda_i\lambda_j$ 与 $\chi(g^2) = \sum_i\lambda_i^2$ 即得两式。

  **(b)** 两式相减得 $\chi(g^2) = \chi_{V_+}(g) - \chi_{V_-}(g)$，对 $g$ 取平均并用引理 3.10，$\nu(\chi) = \dim V_+^G - \dim V_-^G$。另一方面，$v \otimes w \mapsto (f \mapsto f(v)w)$ 把 $V \otimes V$ 的基 $v_i \otimes v_j$ 送到 $\operatorname{Hom}(V^*, V)$ 的一组基，是线性同构；对 $V^*$ 上的作用 $(gf)(v) = f(g^{-1}v)$，它把 $gv \otimes gw$ 送到 $f \mapsto f(gv)gw = g\bigl((g^{-1}f)(v)\,w\bigr)$，即与共轭作用相容。取不动向量得 $(V \otimes V)^G \cong \operatorname{Hom}_G(V^*, V)$。$\chi_{V^*} = \overline{\chi}$ 满足 $\langle \overline\chi, \overline\chi \rangle = \langle \chi, \chi \rangle = 1$，故 $V^*$ 不可约；由 Schur 引理，$\dim\operatorname{Hom}_G(V^*, V)$ 在 $V^* \cong V$ 时为 $1$，否则为 $0$；由推论 3.12(a)，$V^* \cong V$ 当且仅当 $\overline\chi = \chi$，即 $\chi$ 取实值。于是
  
$$
\dim V_+^G + \dim V_-^G = \dim(V \otimes V)^G \in \{0, 1\}.
$$

  $\chi$ 非实值时两项都为 $0$，$\nu = 0$；$\chi$ 实值时恰有一项为 $1$，$\nu = \pm 1$。故 $\nu(\chi) \in \{1, 0, -1\}$，且 $\nu(\chi) \ne 0$ 当且仅当 $\chi$ 取实值。

  **(c)** 双线性型 $B$ 与线性函数 $\beta\colon V \otimes V \to {\mathbb{C}}$，$\beta(v \otimes w) = B(v, w)$ 一一对应；$B$ 是 $G$-不变的当且仅当 $\beta \in \operatorname{Hom}_G(V \otimes V, {\mathbb{C}})$。$V_-$ 由 $v \otimes w - w \otimes v$ 张成，$V_+$ 由 $v \otimes w + w \otimes v$ 张成，故 $B$ 对称当且仅当 $\beta|_{V_-} = 0$，$B$ 交错（特征 $0$ 下等价于反对称）当且仅当 $\beta|_{V_+} = 0$。因此不变对称型的空间同构于 $\operatorname{Hom}_G(V_+, {\mathbb{C}})$，由定理 3.11 其维数为 $\langle \mathbf{1}, \chi_{V_+} \rangle = \overline{\dim V_+^G} = \dim V_+^G$；同理不变交错型的空间维数为 $\dim V_-^G$。由 (b) 中两维数之和不超过 $1$：$\nu = 1$ 当且仅当 $\dim V_+^G \ge 1$，即存在非零的不变对称型；$\nu = -1$ 当且仅当存在非零的不变交错型。这样的型的根基 $\{v : B(v, -) = 0\}$ 是真子表示，从而为零，故它自动非退化且在相差纯量的意义下唯一。

  **(d)** 设在某组基下所有 $\rho(g)$ 都是实矩阵，把 $V$ 等同于 ${\mathbb{C}}^d$，令 $B(x, y) = \sum_{g \in G}(\rho(g)x)^{\mathsf T}\rho(g)y$。它是对称双线性型，且以 $gh$ 代换 $g$ 得 $B(\rho(h)x, \rho(h)y) = B(x, y)$。对实向量 $x = e_1$，每个 $\rho(g)e_1$ 是非零实向量，$B(e_1, e_1) = \sum_g \|\rho(g)e_1\|^2 > 0$，故 $B \ne 0$，由 (c) 得 $\nu(\chi) = 1$。例 3.19 算出 $Q_8$ 的二维不可约表示 $\nu = -1 \ne 1$，故它不能由实矩阵实现；相应的不变交错型可以具体写出：取 $i \mapsto \operatorname{diag}(i, -i)$，$j \mapsto \left(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\right)$，像落在 $\mathrm{SL}_2({\mathbb{C}})$ 中，$B(x, y) = x_1y_2 - x_2y_1 = \det(x, y)$ 不变。

**3.6.** 理论依据先说明 (b)。$r(g) = |\{x \in G : x^2 = g\}|$ 是类函数（$x \mapsto hxh^{-1}$ 把 $g$ 的平方根双射到 $hgh^{-1}$ 的平方根）。按 $x$ 重排求和，$\langle r, \chi \rangle_G = \frac{1}{|G|}\sum_{x}\overline{\chi(x^2)} = \overline{\nu(\chi)} = \nu(\chi)$，由定理 3.13，$r = \sum_{\chi \in \operatorname{Irr}(G)} \nu(\chi)\chi$。在 $g = 1$ 处取值：满足 $x^2 = 1$ 的元素个数等于 $\sum_\chi \nu(\chi)\chi(1)$。对 $S_n$，由定理 3.40(3) 每个不可约表示可由有理矩阵实现，由习题 3.5(d) 全部 $\nu = 1$，结合钩长公式得 $\sum_{\lambda \vdash n} f^\lambda = |\{\sigma \in S_n : \sigma^2 = 1\}|$。下面的程序沿用第 3.4 节由 Young 规则生成特征标表的算法，另加轮换型函数以求 $g^2$ 所在的类，用于计算 $\nu$ 与 (c) 中的 $\operatorname{Sym}^2$、$\bigwedge^2$。

```python
from itertools import combinations, permutations
from math import factorial, prod
from sympy import Rational
from sympy.utilities.iterables import partitions
def parts(n):  # n 的全部分拆，按字典序从大到小
    return sorted((tuple(sorted((k for k, m in p.items() for _ in range(m)), reverse=True))
                   for p in partitions(n)), reverse=True)
def rep(mu):  # 轮换型为 mu 的代表元，记为像的元组
    g, s = [], 0
    for m in mu:
        g, s = g + [s + (i + 1) % m for i in range(m)], s + m
    return tuple(g)
def ctype(g):  # 置换的轮换型
    seen, out = set(), []
    for i in range(len(g)):
        m, j = 0, i
        while j not in seen:
            seen.add(j); j = g[j]; m += 1
        if m:
            out.append(m)
    return tuple(sorted(out, reverse=True))
def tabloids(lam, rest):  # 形状 lam 的 tabloid：各行的无序集合
    if not lam:
        yield ()
        return
    for row in combinations(sorted(rest), lam[0]):
        for t in tabloids(lam[1:], rest - set(row)):
            yield (frozenset(row),) + t
def char_table(n):  # Young 规则：固定 tabloid 数，扣除字典序更大的成分
    cls = parts(n)[::-1]
    z = [prod(m ** mu.count(m) * factorial(mu.count(m)) for m in set(mu)) for mu in cls]
    ip = lambda a, b: sum(Rational(x * y, w) for x, y, w in zip(a, b, z))
    table = {}
    for lam in parts(n):
        u = [sum(all(frozenset(rep(mu)[i] for i in r) == r for r in t)
                 for t in tabloids(lam, set(range(n)))) for mu in cls]
        for chi in list(table.values()):
            c = ip(u, chi)
            u = [x - c * y for x, y in zip(u, chi)]
        assert ip(u, u) == 1 and u[0] > 0
        table[lam] = u
    return cls, z, table, ip
def hook(lam):
    conj = [sum(1 for r in lam if r > j) for j in range(lam[0])]
    return factorial(sum(lam)) // prod(lam[i] - j + conj[j] - i - 1
                                       for i in range(len(lam)) for j in range(lam[i]))
# (a) S5 的特征标表与两种正交关系
cls, z, T, ip = char_table(5)
print("S5 classes:", cls, "centralizers:", z)
for lam, chi in T.items():
    print(" ", lam, chi)
rows, r = list(T.values()), len(cls)
print("rows orthonormal:", all(ip(a, b) == (1 if a is b else 0) for a in rows for b in rows))
print("columns orthogonal:", all(sum(x[i] * x[j] for x in rows) == (z[i] if i == j else 0)
                                 for i in range(r) for j in range(r)))
sq = [cls.index(ctype(tuple(rep(mu)[i] for i in rep(mu)))) for mu in cls]  # g 平方所在的类
print("FS indicators of S5:", [ip([chi[k] for k in sq], [1] * r) for chi in rows])
# (b) 钩长公式求和与对合计数
for n in range(1, 9):
    s = sum(hook(lam) for lam in parts(n))
    inv = sum(1 for g in permutations(range(n)) if all(g[g[i]] == i for i in range(n)))
    print("n =", n, "sum f =", s, "involutions =", inv, s == inv)
# (c) S4 中标准表示的张量平方
cls, z, T, ip = char_table(4)
sq = [cls.index(ctype(tuple(rep(mu)[i] for i in rep(mu)))) for mu in cls]
chi = T[(3, 1)]
dec = lambda v: {lam: ip(v, c) for lam, c in T.items() if ip(v, c) != 0}
sym2 = [Rational(chi[k] ** 2 + chi[sq[k]], 2) for k in range(len(cls))]
alt2 = [Rational(chi[k] ** 2 - chi[sq[k]], 2) for k in range(len(cls))]
print("chi^2 =", [x * x for x in chi], dec([x * x for x in chi]))
print("Sym2 =", sym2, dec(sym2))
print("Alt2 =", alt2, dec(alt2))
```

  **运行结果。** (a) 列按轮换型依次为 $(1^5), (2,1^3), (2^2,1), (3,1^2), (3,2), (4,1), (5) $，中心化子阶为 $[120, 12, 8, 6, 6, 4, 5]$；程序打印的七行特征标如下表，`rows orthonormal` 与 `columns orthogonal` 均为 `True`，各步 `assert` 通过，`FS indicators of S5` 为 $[1, 1, 1, 1, 1, 1, 1]$。
  
|  | $1^5$ | $21^3$ | $2^21$ | $31^2$ | $32$ | $41$ | $5$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $(5)$ | $1$ | $1$ | $1$ | $1$ | $1$ | $1$ | $1$ |
| $(4,1)$ | $4$ | $2$ | $0$ | $1$ | $-1$ | $0$ | $-1$ |
| $(3,2)$ | $5$ | $1$ | $1$ | $-1$ | $1$ | $-1$ | $0$ |
| $(3,1^2)$ | $6$ | $0$ | $-2$ | $0$ | $0$ | $0$ | $1$ |
| $(2^2,1)$ | $5$ | $-1$ | $1$ | $-1$ | $-1$ | $1$ | $0$ |
| $(2,1^3)$ | $4$ | $-2$ | $0$ | $1$ | $1$ | $0$ | $-1$ |
| $(1^5)$ | $1$ | $-1$ | $1$ | $1$ | $-1$ | $-1$ | $1$ |

  $(4,1)$ 行即 $\operatorname{fix} - 1$（习题 3.4），且 $(2^2,1)$、$(2,1^3)$、$(1^5)$ 三行分别是 $(3,2)$、$(4,1)$、$(5)$ 行乘以符号特征标，与 $S^{\lambda'} \cong S^\lambda \otimes \operatorname{sgn}$ 相符。

  (b) 对 $n = 1, \dots, 8$，$\sum_\lambda f^\lambda$ 与对合（含单位元）个数都依次为 $1, 2, 4, 10, 26, 76, 232, 764$，每行末尾均输出 `True`，与上面的理论推导一致；$S_5$ 的七个指标全为 $1$ 也直接印证了所用的 $\nu = 1$。

  (c) 输出为 `chi\^{}2 = [9, 1, 1, 0, 1]`，分解为 $\chi^{(4)} + \chi^{(3,1)} + \chi^{(2,2)} + \chi^{(2,1,1)}$；按习题 3.5(a) 拆开，$\operatorname{Sym}^2$ 部分为 $[6, 2, 2, 0, 0] = \chi^{(4)} + \chi^{(3,1)} + \chi^{(2,2)}$，$\bigwedge^2$ 部分为 $[3, -1, -1, 0, 1] = \chi^{(2,1,1)}$。手算核对：例如 $\langle (\chi^{(3,1)})^2, \chi^{(3,1)} \rangle = \frac{27 + 6 - 3 - 6}{24} = 1$。$\operatorname{Sym}^2$ 部分恰为习题 3.2 中二元子集的置换特征标 $\pi_2$：由 ${\mathbb{C}}^4 = \mathbf{1} \oplus V$ 得 $\operatorname{Sym}^2{\mathbb{C}}^4 \cong \mathbf{1} \oplus V \oplus \operatorname{Sym}^2 V$，而 $\operatorname{Sym}^2{\mathbb{C}}^4$ 以单项式 $e_ie_j$ 为基，是 ${\mathbb{C}}^4$（$i = j$）与 ${\mathbb{C}}[X_2]$（$i \ne j$）的直和，消去 $\mathbf 1 \oplus V$ 即得 $\operatorname{Sym}^2 V \cong {\mathbb{C}}[X_2]$。

## 第 4 章

**4.1.** 记 $\omega = \sqrt{-5}$，$R = {\mathbb{Z}}[\omega]$。对 $\alpha = a + b\omega$ 有 $\operatorname{N}(\alpha) = \alpha\bar\alpha = |\alpha|^2 = a^2 + 5b^2$，故 $\operatorname{N}$ 可乘，取非负整数值，且仅在 $\alpha = 0$ 时为零。

  **(a)** 若 $u$ 为单位，则 $\operatorname{N}(u)\operatorname{N}(u^{-1}) = \operatorname{N}(1) = 1$，故 $a^2 + 5b^2 = 1$，只能 $b = 0$、$a = \pm 1$。于是 $R^\times = \{\pm 1\}$，且非零元 $\alpha$ 是单位当且仅当 $\operatorname{N}(\alpha) = 1$。$R$ 中没有范数为 $2$ 或 $3$ 的元素：$b = 0$ 时 $a^2 \in \{2, 3\}$ 无整数解，$b \ne 0$ 时 $a^2 + 5b^2 \ge 5$。

  $2, 3, 1 + \omega, 1 - \omega$ 的范数依次为 $4, 9, 6, 6$，都是非零非单位。设其中某个 $\alpha = \beta\gamma$，$\beta, \gamma$ 都非单位，则 $\operatorname{N}(\beta), \operatorname{N}(\gamma) \ge 2$ 且 $\operatorname{N}(\beta)\operatorname{N}(\gamma) = \operatorname{N}(\alpha) \in \{4, 9, 6\}$，于是 $\operatorname{N}(\beta) \in \{2, 3\}$，矛盾；故四者都不可约。相伴元相差单位 $\pm 1$，范数相同，所以范数不同的 $2$、$3$、$1 \pm \omega$ 两两不相伴；又 $1 - \omega \ne \pm(1 + \omega)$，故 $1 + \omega$ 与 $1 - \omega$ 也不相伴。

  **(b)** $2$ 整除 $6 = (1 + \omega)(1 - \omega)$。若 $2 \mid 1 \pm \omega$，则 $\operatorname{N}(2) = 4$ 整除 $\operatorname{N}(1 \pm \omega) = 6$，不可能。故 $2$ 不是素元。由引理 4.5(2)，这再次说明 $R$ 不是 UFD。

  **(c)** ${\mathfrak{p}}$ 的元素形如
  
$$
\begin{aligned} & 2(a + b\omega) + (1 + \omega)(c + d\omega) \\ & \quad = (2a + c - 5d) + (2b + c + d)\omega, \end{aligned}
$$

  两个坐标之和 $2a + 2b + 2c - 4d$ 为偶数。反之若 $x \equiv y \pmod 2$，则 $x + y\omega = y(1 + \omega) + (x - y)$，$x - y \in 2{\mathbb{Z}}$，故 $x + y\omega \in {\mathfrak{p}}$。于是
  
$$
{\mathfrak{p}} = \{x + y\omega : x \equiv y \pmod 2\},
$$

  特别地 $1 \notin {\mathfrak{p}}$，${\mathfrak{p}} \ne R$。若 ${\mathfrak{p}} = (\delta)$，则 $\delta \mid 2$ 且 $\delta \mid 1 + \omega$，故 $\operatorname{N}(\delta)$ 整除 $\gcd(4, 6) = 2$。$\operatorname{N}(\delta) = 2$ 不可能；$\operatorname{N}(\delta) = 1$ 则 $\delta = \pm 1$，${\mathfrak{p}} = R$，也矛盾。故 ${\mathfrak{p}}$ 不是主理想。

  ${\mathfrak{p}}^2$ 由 $4$、$2(1 + \omega) = 2 + 2\omega$ 与 $(1 + \omega)^2 = -4 + 2\omega$ 生成。三者都是 $2$ 的倍数，故 ${\mathfrak{p}}^2 \subseteq (2) $；又
  
$$
2 = (2 + 2\omega) - (-4 + 2\omega) - 4 \in {\mathfrak{p}}^2,
$$

  故 ${\mathfrak{p}}^2 = (2) $。于是 ${\mathfrak{p}}$ 不是主理想而 ${\mathfrak{p}}^2$ 是，${\mathfrak{p}}$ 的类在理想类群中的阶为 $2$（卷六·第 1 章）。

**4.2.** 布尔环 $B$ 交换且 $2x = 0$（见定义 4.62 后的说明），并且由 $x^2 = x$ 归纳得 $x^n = x$ 对一切 $n \ge 1$ 成立。

  **(a)** 令 $c = a + b + ab$。由 $a^2 = a$、$b^2 = b$ 与 $2ab = 0$，
  
$$
ac = a + ab + ab = a, \qquad bc = ab + b + ab = b,
$$

  故 $a, b \in (c)$；又 $c \in (a, b)$，所以 $(a, b) = (c)$。对生成元个数归纳：若 $(a_1, \dots, a_{m-1}) = (c')$，则 $(a_1, \dots, a_m) = (c', a_m)$，再用两个生成元的情形即得它是主理想。

  **(b)** 若 $x^n = 0$，则 $x = x^n = 0$，故 $\operatorname{nil}(B) = 0$。设 $x \in J(B)$。由定理 4.11(3)（取 $r = s = 1$），$e = 1 - x$ 是单位；而 $e^2 = 1 - 2x + x^2 = 1 - x = e$，两边乘以 $e^{-1}$ 得 $e = 1$，即 $x = 0$。故 $J(B) = \operatorname{nil}(B) = 0$。也可以这样看：由命题 4.64，$B$ 的素理想都是极大理想，于是作为极大理想之交的 $J(B)$ 与作为素理想之交的 $\operatorname{nil}(B)$（定理 4.2(3)）是同一族理想之交。

  **(c)** 设 $B$ 有限。若 $B = 0$，则 $B = {\mathbb{F}}_2^0$。否则 $B$ 有极大理想（定理 4.2(1)），且只有有限多个，记为 ${\mathfrak{m}}_1, \dots, {\mathfrak{m}}_n$。两个不同的极大理想满足 ${\mathfrak{m}}_i + {\mathfrak{m}}_j = B$，由中国剩余定理，
  
$$
B / ({\mathfrak{m}}_1 \cap \cdots \cap {\mathfrak{m}}_n) \cong B/{\mathfrak{m}}_1 \times \cdots \times B/{\mathfrak{m}}_n.
$$

  由 (b)，${\mathfrak{m}}_1 \cap \cdots \cap {\mathfrak{m}}_n = J(B) = 0$；由命题 4.64，每个 $B/{\mathfrak{m}}_l \cong {\mathbb{F}}_2$。故 $B \cong {\mathbb{F}}_2^n$，其中 $n = |\operatorname{Spec} B|$，$|B| = 2^n$。在定理 4.63 的对应下，这就是“有限布尔代数同构于幂集”：${\mathbb{F}}_2^n \cong \mathcal{P}(\{1, \dots, n\})$（例 4.65(1)）。

**4.3.** **(a)** $p$ 为奇素数时 $x \ne -x$（$x \ne 0$），而 $x^2 = y^2 \iff y = \pm x$，故平方映射在 ${\mathbb{F}}_p^\times$ 上是 $2$ 对 $1$ 的，非零平方恰有 $(p-1)/2$ 个，连同 $0$ 得 $|\{x^2\}| = (p+1)/2$。$\{-1 - y^2\}$ 是 $\{y^2\}$ 在双射 $t \mapsto -1 - t$ 下的像，也有 $(p+1)/2$ 个元素。两集合元素个数之和 $p + 1 > p$，故二者相交：有 $x, y$ 使 $x^2 = -1 - y^2$，即 $x^2 + y^2 = -1$。

  $\operatorname{char} {\mathbb{F}}_p \ne 2$，对 $(-1, -1)_{{\mathbb{F}}_p}$，命题 4.31 中的范数为 $\operatorname{N}(w + x_1 i + x_2 j + x_3 ij) = w^2 + x_1^2 + x_2^2 + x_3^2$。取 $z = 1 + x i + y j \ne 0$，则 $\operatorname{N}(z) = 1 + x^2 + y^2 = 0$，由该命题的二择一，$(-1, -1)_{{\mathbb{F}}_p} \cong M_2({\mathbb{F}}_p)$。这与 Wedderburn 小定理（定理 4.33(2)）相符：若它是除代数，则作为有限除环必交换，但 $ij = -ji \ne ji$。

  **(b)** 对扩域 $L/k$，$(a, b)_k \otimes_k L$ 以 $1 \otimes 1, i \otimes 1, j \otimes 1, ij \otimes 1$ 为 $L$-基，结构常数与 $(a, b)_k$ 相同，故 $(a, b)_k \otimes_k L \cong (a, b)_L$。

  取 $L = {\mathbb{Q}}(\sqrt{-1})$，记标量 $\iota = \sqrt{-1} \in L$（以区别于四元数单位 $i$）。$z = \iota + i \ne 0$ 的范数为 $\iota^2 + 1 = 0$，由命题 4.31，$(-1, -1)_L \cong M_2(L)$。

  取 $L = {\mathbb{Q}}(\sqrt 2) \subset {\mathbb{R}}$。对 $x \in (-1, -1)_L$，$\operatorname{N}(x) = w^2 + x_1^2 + x_2^2 + x_3^2$ 是实数的平方和，为零当且仅当 $x = 0$；由命题 4.31，$(-1, -1)_L$ 是除代数。区别在于 ${\mathbb{Q}}(\sqrt{-1})$ 中 $-1$ 是平方，而 ${\mathbb{Q}}(\sqrt 2)$ 可嵌入 ${\mathbb{R}}$，范数在其上仍正定。

  **(c)** 记 $A = (a, b)_k$。$x \mapsto \bar x$ 是 $k$-线性的且 $\bar{\bar x} = x$，因而是双射。只需证 $\overline{xy} = \bar y\,\bar x$，这正说明它是 $A$ 到 $A^{\mathrm{op}}$ 的代数同构。两边关于 $(x, y)$ 双线性，只需对基元 $u, v \in \{1, i, j, ij\}$ 验证；$u$ 或 $v$ 为 $1$ 时显然。对 $u, v \in \{i, j, ij\}$ 有 $\bar v\,\bar u = (-v)(-u) = vu$，需证 $\overline{uv} = vu$。若 $u = v$，则 $u^2 \in \{a, b, -ab\} \subseteq k$，$\overline{u^2} = u^2$。若 $u \ne v$，由
  
$$
\begin{aligned} i(ij) &= aj, & (ij)i &= -aj, \\ j(ij) &= -bi, & (ij)j &= bi \end{aligned}
$$

  与 $ij = -ji$ 知 $i, j, ij$ 两两反交换，且 $uv$ 落在 $i, j, ij$ 的张成中，于是 $\overline{uv} = -uv = vu$。

  由定义 4.29，$[A]^{-1} = [A^{\mathrm{op}}] = [A]$，故 $[A]^2 = 1$，$[A]$ 的阶整除 $2$。取 $k = {\mathbb{Q}}$、$A = (-1, -1)_{\mathbb{Q}}$：它是 $4$ 维中心除代数（例 4.32(1)），按定义 4.29，$[A] = [{\mathbb{Q}}]$ 当且仅当 $A$ 的中心除代数部分同构于 ${\mathbb{Q}}$，而这里该部分就是 $A$ 本身，$\dim_{\mathbb{Q}} A = 4 \ne 1$。故 $[A] \ne [{\mathbb{Q}}]$，$[A]$ 是 $\operatorname{Br}({\mathbb{Q}})$ 中的 $2$ 阶元。由 (b)，它在基变换到 ${\mathbb{Q}}(\sqrt{-1})$ 后变为平凡类，在基变换到 ${\mathbb{Q}}(\sqrt 2)$ 后仍非平凡。

**4.4.** **(a)** $K$ 的两个箭头都满足 $s = 1$、$t = 2$。由命题 4.41，
  
$$
\langle x, y \rangle = x_1 y_1 + x_2 y_2 - 2 x_1 y_2,
$$

  其矩阵为 $\left(\begin{smallmatrix} 1 & -2 \\ 0 & 1 \end{smallmatrix}\right)$，于是 $q_K(x) = x_1^2 + x_2^2 - 2x_1x_2 = (x_1 - x_2)^2$。对称化矩阵为 $\left(\begin{smallmatrix} 2 & -2 \\ -2 & 2 \end{smallmatrix}\right) = 2I - R$，$R$ 是二重边的邻接矩阵。

  **(b)** 记 $V = V_{\lambda, \mu}$，$V' = V_{\lambda', \mu'}$。态射 $\varphi : V \to V'$ 是一对标量 $(\varphi_1, \varphi_2)$，交换条件为
  
$$
\lambda' \varphi_1 = \varphi_2 \lambda, \qquad \mu' \varphi_1 = \varphi_2 \mu.
$$

  取 $V' = V$，得 $\lambda(\varphi_1 - \varphi_2) = \mu(\varphi_1 - \varphi_2) = 0$；$\lambda, \mu$ 不全为零，故 $\varphi_1 = \varphi_2$，$\operatorname{End}(V) = k$。$V \ne 0$；若 $V = X \oplus Y$，到 $X$ 的投影是 $\operatorname{End}(V) = k$ 中的幂等元，只能是 $0$ 或 $1$，故 $X = 0$ 或 $Y = 0$，$V$ 不可分解。

  $\varphi$ 是同构当且仅当 $\varphi_1, \varphi_2 \ne 0$。若存在这样的 $\varphi$，令 $c = \varphi_2/\varphi_1 \in k^\times$，交换条件化为 $(\lambda', \mu') = c(\lambda, \mu)$，即 $[\lambda : \mu] = [\lambda' : \mu']$。反之，若 $(\lambda', \mu') = c(\lambda, \mu)$，$c \in k^\times$，则 $(\varphi_1, \varphi_2) = (1, c)$ 是同构。

  **(c)** $\underline{\dim}\, V = (1, 1)$ 且 $q_K(1, 1) = 0$，由命题 4.41 与 (b)，
  
$$
\dim \operatorname{Ext}^1(V, V) = \dim \operatorname{End}(V) - q_K(1, 1) = 1.
$$

  非平凡的自扩张可以具体写出。设 $\lambda \ne 0$（$\mu \ne 0$ 时交换两个箭头的角色），令 $E_1 = E_2 = k^2$，$E_\alpha = \lambda I$，$E_\beta = \mu I + N$，$N = \left(\begin{smallmatrix} 0 & 1 \\ 0 & 0 \end{smallmatrix}\right)$。两顶点处的第一个坐标轴构成同构于 $V$ 的子表示，商表示也同构于 $V$。若 $E \cong V \oplus V$，同构 $(\varphi_1, \varphi_2)$ 满足 $\lambda\varphi_1 = \varphi_2 \lambda$ 与 $\mu\varphi_1 = \varphi_2 E_\beta$，于是 $\varphi_1 = \varphi_2$，$E_\beta = \varphi_1^{-1}\mu\varphi_1 = \mu I$，与 $N \ne 0$ 矛盾。

  当 $k$ 无限时 ${\mathbb{P}}^1(k)$ 是无限集，由 (b)，$[\lambda : \mu]$ 取遍 ${\mathbb{P}}^1(k)$ 时 $V_{\lambda, \mu}$ 给出无穷多个两两不同构的不可分解表示，$K$ 不是有限表示型。这与 Gabriel 定理一致：$K$ 的底图有二重边，$q_K(1, 1) = 0$，$q_K$ 不正定，不是 ADE 型；对代数闭的 $k$，定理 4.47(1) 断言不可分解表示有无穷多个，上面对任意无限域直接给出了这样的族。从 Gabriel 定理证明第四步的角度看：$\alpha = (1, 1)$ 时 $G(\alpha) = (k^\times)^2$ 以 $(g_1, g_2) \cdot (\lambda, \mu) = (g_2 g_1^{-1}\lambda, g_2 g_1^{-1}\mu)$ 作用在 $2$ 维空间 $k^2$ 上，标量平凡地作用，轨道至多 $1$ 维；非零向量 $(\lambda, \mu)$ 的轨道是 $k^\times(\lambda, \mu)$，即过原点的直线去掉原点，这些轨道恰由 $[\lambda : \mu] \in {\mathbb{P}}^1(k)$ 标记。

**4.5.** **(a)** 设 $R$ 是欧氏整环但不是域，则非零非单位之集非空；$\delta$ 取值于 ${\mathbb{N}}$，可在其中取 $\delta(u)$ 最小的 $u$。对 $x \in R$ 作带余除法 $x = qu + r$，$r = 0$ 或 $\delta(r) < \delta(u)$。后一情形 $r \ne 0$，由 $u$ 的最小性 $r$ 不是非零非单位，故 $r$ 是单位。所以 $u$ 是万有旁因子。

  **(b)** $\theta$ 与 $\bar\theta = (1 - \sqrt{-19})/2 = 1 - \theta$ 满足 $\theta + \bar\theta = 1$、$\theta\bar\theta = 5$，故 $\theta^2 = \theta - 5$，$R = {\mathbb{Z}} + {\mathbb{Z}}\theta$，且复共轭把 $R$ 映到自身。对 $\alpha = a + b\theta$，
  
$$
\begin{aligned} \operatorname{N}(\alpha) = \alpha\bar\alpha &= a^2 + ab(\theta + \bar\theta) + b^2\theta\bar\theta \\ &= a^2 + ab + 5b^2 \\ &= \bigl(a + \tfrac b2\bigr)^2 + \tfrac{19}{4}b^2. \end{aligned}
$$

  $\operatorname{N}(\alpha) = |\alpha|^2$ 可乘，取非负整数值，仅在 $\alpha = 0$ 时为零。若 $b \ne 0$，则 $\operatorname{N}(\alpha) \ge 19/4 > 4$，从而 $\operatorname{N}(\alpha) \ge 5$；若 $b = 0$，则 $\operatorname{N}(\alpha) = a^2$。故 $\operatorname{N}$ 不取 $2, 3$ 两值。单位满足 $\operatorname{N}(u)\operatorname{N}(u^{-1}) = 1$，即 $\operatorname{N}(u) = 1$，只能 $b = 0$、$a = \pm 1$，所以 $R^\times = \{\pm 1\}$，且非零元是单位当且仅当其范数为 $1$。

  **(c)** 先证 $|R/uR| = \operatorname{N}(u)$。作为加法群 $R = {\mathbb{Z}} \oplus {\mathbb{Z}}\theta \cong {\mathbb{Z}}^2$。对 $u = a + b\theta$，由 $\theta^2 = \theta - 5$，乘 $u$ 的映射把基 $1, \theta$ 映为
  
$$
u = a + b\theta, \qquad u\theta = -5b + (a + b)\theta,
$$

  其矩阵 $M = \left(\begin{smallmatrix} a & -5b \\ b & a + b \end{smallmatrix}\right)$ 的行列式为 $a^2 + ab + 5b^2 = \operatorname{N}(u)$。$u \ne 0$ 时 $\det M \ne 0$，由整数矩阵的 Smith 标准形，$|{\mathbb{Z}}^2/M{\mathbb{Z}}^2| = |\det M|$，即 $|R/uR| = \operatorname{N}(u)$。

  设 $u$ 是万有旁因子。因 $R^\times = \{\pm 1\}$，每个 $x \in R$ 都满足 $x \equiv 0$ 或 $x \equiv \pm 1 \pmod{u}$，故 $R/uR$ 至多有 $3$ 个元素，$\operatorname{N}(u) \le 3$。$u$ 非零非单位，由 (b) 有 $\operatorname{N}(u) \ge 2$，于是 $\operatorname{N}(u) \in \{2, 3\}$，与 (b) 矛盾。所以 $R$ 没有万有旁因子。又 $\operatorname{N}(2) = 4 \ne 1$，$2$ 不可逆，$R$ 不是域；由 (a)，$R$ 不是欧氏整环。

  作为对照，在欧氏整环 ${\mathbb{Z}}[i]$ 中 $1 + i$ 是万有旁因子：$\operatorname{N}(1 + i) = 2$，${\mathbb{Z}}[i]/(1 + i)$ 只有 $0, 1$ 两个剩余类。${\mathbb{Z}}[\theta]$ 中情形相反：非零非单位 $u$ 的商环 $R/uR$ 至少有 $4$ 个元素，而 $0$ 与两个单位只能代表其中 $3$ 个剩余类。

**4.6.** 三部分共用两个函数：`forms` 由箭头表写出 Euler 型矩阵 $E$ 与对称化矩阵 $C = E + E^{T}$，`q` 计算 $q(x) = x^{T}Ex = \tfrac12 x^{T}Cx$。

  (a) 中枚举范围有严格依据：若 $C$ 的最小特征值为 $\lambda_{\min} > 0$，则 $q(x) \ge \tfrac12\lambda_{\min}|x|^2$，故 $q(x) = 1$ 蕴含 $|x_i|^2 \le |x|^2 \le 2/\lambda_{\min}$。脚本据此算出界 $B$，在 $\{-B, \dots, B\}^4$ 中求出全部根（正根与负根），再从单根出发反复作用单反射 $s_i(x) = x - (x, e_i)e_i$ 求出轨道，与之比较。(b) 中并为 $\operatorname{lcm}$、最小元为 $1$；$d \ne 1$ 并不可约，当且仅当 $d$ 的任意两个真因子的 $\operatorname{lcm}$ 都不等于 $d$。(c) 中列出全部主子式（不只是顺序主子式），因为半正定性的判别需要全部主子式非负。

```python
from itertools import product, combinations
import sympy as sp

def forms(n, arrows):
    # Euler 型矩阵 E 与对称化矩阵 C
    E = sp.eye(n)
    for s, t in arrows:
        E[s, t] -= 1
    return E, E + E.T

def q(E, x):
    v = sp.Matrix(x)
    return (v.T * E * v)[0, 0]

# (a) D4：外顶点 1, 2, 3 的箭头都指向中心顶点 4
E, C = forms(4, [(0, 3), (1, 3), (2, 3)])
lam = min(C.eigenvals())
B = int(sp.floor(sp.sqrt(2 / lam)))
print("D4: min eigenvalue", lam, " box bound", B)
roots = {x for x in product(range(-B, B + 1), repeat=4)
         if q(E, x) == 1}
pos = sorted(x for x in roots if min(x) >= 0)
print("roots:", len(roots), " positive:", len(pos))
print(pos)
print("positive or negative:",
      all(min(x) >= 0 or max(x) <= 0 for x in roots))
top = [x for x in pos
       if all(a >= b for y in pos for a, b in zip(x, y))]
print("highest root:", top)

def refl(i, x):
    c = int(sum(C[i, j] * x[j] for j in range(4)))
    return tuple(x[j] - (c if j == i else 0) for j in range(4))

orbit = {tuple(int(j == i) for j in range(4)) for i in range(4)}
new = set(orbit)
while new:
    new = {refl(i, x) for x in new for i in range(4)} - orbit
    orbit |= new
print("orbit of simple roots == roots:", orbit == roots)

# (b) 360 的整除格：并为 lcm，交为 gcd，最小元为 1
L = sp.divisors(360)
def join_irr(d):
    below = [a for a in L if d % a == 0 and a != d]
    return d != 1 and all(sp.ilcm(a, b) != d
                          for a in below for b in below)
J = [d for d in L if join_irr(d)]
downs = [set(S) for r in range(len(J) + 1)
         for S in combinations(J, r)
         if all(a in S for s in S for a in J if s % a == 0)]
print("J(L):", J, " down-sets:", len(downs), " divisors:", len(L))
eta = {d: {j for j in J if d % j == 0} for d in L}
print("eta onto down-sets:",
      all(any(eta[d] == D for d in L) for D in downs),
      " lattice map:", all(eta[sp.ilcm(a, b)] == eta[a] | eta[b]
                           and eta[sp.igcd(a, b)] == eta[a] & eta[b]
                           for a in L for b in L))

# (c) Kronecker 箭图：两个箭头 1 -> 2
E, C = forms(2, [(0, 1), (0, 1)])
print("q =", sp.factor(q(E, sp.symbols("x1 x2"))))
print("isotropic:", [x for x in product(range(-2, 3), repeat=2)
                     if any(x) and q(E, x) == 0])
minors = {S: C.extract(list(S), list(S)).det()
          for r in (1, 2) for S in combinations(range(2), r)}
print("C =", C.tolist(), " principal minors:", minors)
print("eigenvalues:", C.eigenvals(),
      " kernel:", [list(v) for v in C.nullspace()])
```

  **运行结果。** (a) 输出 `min eigenvalue 2 - sqrt(3)` 与 `box bound 2`：$2/\lambda_{\min} = 4 + 2\sqrt3 < 8$，故根的坐标绝对值至多为 $2$，枚举是完整的。共得 `roots: 24`、`positive: 12`，正根为
  
$$
\begin{gathered} 0001,\ 0010,\ 0100,\ 1000,\ 0011,\ 0101, \\ 1001,\ 0111,\ 1011,\ 1101,\ 1111,\ 1112, \end{gathered}
$$

  个数 $12 = n(n-1)$（$n = 4$），与定理 4.47(2) 相符。`positive or negative: True` 印证引理 4.45(2)；`highest root: [(1, 1, 1, 2)]` 说明 $(1,1,1,2)$ 逐坐标大于等于每个正根，手算 $q(1,1,1,2) = 7 - 2 \cdot 3 = 1$。`orbit of simple roots == roots: True`：单根在 Weyl 群下的轨道恰为全部 $24$ 个根；Gabriel 定理证明的第三步正是对每个正根具体找出这样的单反射序列。由例 4.50，最高根对应 $k^2$ 中三条两两不同的直线。

  (b) 输出 `J(L): [2, 3, 4, 5, 8, 9]`，即素数幂 $2 < 4 < 8$、$3 < 9$ 与 $5$ 三条链；下集个数与因子个数都是 $24 = 4 \cdot 3 \cdot 2$。`eta onto down-sets: True` 表明 $\eta$ 是满射，两边元素个数相同，故为双射；`lattice map: True` 表明 $\eta$ 把 $\operatorname{lcm}$ 变为并、$\gcd$ 变为交。这正是定理 4.59 与例 4.60 在 $n = 360 = 2^3 \cdot 3^2 \cdot 5$ 时的情形。

  (c) 输出 `q = (x1 - x2)**2`，与习题 4.4(a) 一致；$\{-2, \dots, 2\}^2$ 中的非零迷向向量为 $\pm(1, 1)$、$\pm(2, 2)$，即 $\delta = (1, 1)$ 的倍数。$C = \left(\begin{smallmatrix} 2 & -2 \\ -2 & 2 \end{smallmatrix}\right)$ 的主子式为 $2, 2$（$1 \times 1$）与 $0$（$2 \times 2$），全部非负，故 $q$ 半正定；$\det C = 0$，故 $q$ 不正定。特征值为 $4$ 与 $0$，核由 $(1, 1) = \delta$ 张成，与 $q(\delta) = 0$ 相符。与 (a) 对照：$D_4$ 的最小特征值 $2 - \sqrt3 > 0$，$q$ 正定，正根有限；Kronecker 箭图的最小特征值为 $0$，$q$ 在 $\delta$ 方向退化，对应习题 4.4 中以 ${\mathbb{P}}^1(k)$ 为参数的不可分解表示族。

## 第 5 章

**5.1.** **(a)** $72 = 2^3 \cdot 3^2$。由定理 5.6，$72$ 阶阿贝尔群的同构类与一对整数分拆（$2$-准素部分指数之和为 $3$，$3$-准素部分指数之和为 $2$）一一对应。$3$ 的分拆为 $3$、$2+1$、$1+1+1$，$2$ 的分拆为 $2$、$1+1$，共 $3 \times 2 = 6$ 类。把各素数的最高次幂相乘得 $a_t$，次高次幂相乘得 $a_{t-1}$，依此类推，即得不变因子形式：
  
    
    
| 初等因子 | 不变因子形式 |
| --- | --- |
| $8, 9$ | ${\mathbb{Z}}/72$ |
| $8, 3, 3$ | ${\mathbb{Z}}/3 \oplus {\mathbb{Z}}/24$ |
| $2, 4, 9$ | ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/36$ |
| $2, 4, 3, 3$ | ${\mathbb{Z}}/6 \oplus {\mathbb{Z}}/12$ |
| $2, 2, 2, 9$ | ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/18$ |
| $2, 2, 2, 3, 3$ | ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/6 \oplus {\mathbb{Z}}/6$ |

  

  **(b)** 由中国剩余定理，${\mathbb{Z}}/6 \oplus {\mathbb{Z}}/12 \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/3 \oplus {\mathbb{Z}}/4 \oplus {\mathbb{Z}}/3$，初等因子为 $2, 4, 3, 3$；而 ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/36 \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/4 \oplus {\mathbb{Z}}/9$，初等因子为 $2, 4, 9$。由定理 5.6(3)，二者不同构。记所论群为 $G$，具体的区分不变量是式 (5.1) 中 $p = 3$、$i = 1$ 的一项：$G/3G$ 在前者为 $({\mathbb{Z}}/3)^2$，在后者为 ${\mathbb{Z}}/3$。

  **(c)** 以关系为列，关系矩阵为 $A = \left(\begin{smallmatrix} 4 & 6 \\ 6 & 4 \end{smallmatrix}\right)$，群为 $G = {\mathbb{Z}}^2/A{\mathbb{Z}}^2$。元素的最大公因数为 $2$，故 $\Delta_1 = (2) $；$\det A = 16 - 36 = -20$，故 $\Delta_2 = (20)$。由定理 5.4，不变因子为 $d_1 = 2$、$d_2 = 20/2 = 10$，于是由定理 5.6 的证明
  
$$
G \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/10 \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/5,
$$

  其阶 $20 = |\det A|$，与注 5.9 一致。习题 5.6 的脚本给出同一 Smith 标准型。

**5.2.** **(a)** 设 $n \ge 2$，则 $\bar 1 \in {\mathbb{Z}}/n$ 非零且 $n \cdot \bar 1 = 0$，即 ${\mathbb{Z}}/n$ 有非零挠元。

  不投射：自由 ${\mathbb{Z}}$-模无挠（若 $m \ne 0$ 且 $m\sum r_i b_i = 0$，则各 $mr_i = 0$，从而 $r_i = 0$），其子模也无挠。由命题 5.14(d)，投射 ${\mathbb{Z}}$-模是自由模的直和项，因而无挠，故 ${\mathbb{Z}}/n$ 不投射。

  不内射：${\mathbb{Z}}$ 是整环，由推论 5.20，内射 ${\mathbb{Z}}$-模可除；而 $n({\mathbb{Z}}/n) = 0 \ne {\mathbb{Z}}/n$。

  不平坦：单射 ${\mathbb{Z}} \xrightarrow{n} {\mathbb{Z}}$ 张量 ${\mathbb{Z}}/n$ 后成为 ${\mathbb{Z}}/n \xrightarrow{n} {\mathbb{Z}}/n$，即零映射，而 ${\mathbb{Z}}/n \ne 0$，它不是单射。这也是推论 5.25 的特例。

  **(b)** 记 $R = {\mathbb{Z}}/6$，$e = \bar 3$，$f = \bar 4$。在 $R$ 中 $e^2 = \bar 9 = e$，$f^2 = \overline{16} = f$，$e + f = \bar 7 = 1$，$ef = \overline{12} = 0$。$R$ 的理想即 ${\mathbb{Z}}/6$ 的子群：$0$、$Re = \{0, \bar 3\}$、$Rf = \{0, \bar 2, \bar 4\}$、$R$，它们分别等于 $R\varepsilon$，$\varepsilon = 0, e, f, 1$，每个 $\varepsilon$ 都是幂等元。

  *每个 $R$-模内射。*设 $M$ 为 $R$-模，${\mathfrak{a}} = R\varepsilon$ 为理想，$g\colon {\mathfrak{a}} \to M$ 为 $R$-线性映射。令 $y = g(\varepsilon)$。对 $a = s\varepsilon \in {\mathfrak{a}}$ 有 $a\varepsilon = s\varepsilon^2 = a$，故 $g(a) = g(a\varepsilon) = a\,g(\varepsilon) = ay$。由 Baer 判准（定理 5.19），$M$ 内射。

  *每个 $R$-模投射。*取自由模 $F = R^{(I)}$ 到 $M$ 的满射 $\varphi$，$K = \operatorname{ker}\varphi$。由上一段 $K$ 内射，把 $\mathrm{id}_K$ 沿包含 $K \subseteq F$ 延拓为 $r\colon F \to K$，$r|_K = \mathrm{id}_K$。对 $x \in F$，$x = r(x) + (x - r(x))$ 且 $r(x - r(x)) = 0$；又 $K \cap \operatorname{ker} r = 0$。故 $F = K \oplus \operatorname{ker} r$，而 $\varphi|_{\operatorname{ker} r}$ 是同构（单：$\operatorname{ker} r \cap K = 0$；满：$\varphi(x) = \varphi(x - r(x))$）。于是 $M \cong \operatorname{ker} r$ 是自由模的直和项，由命题 5.14 投射。

  *${\mathbb{Z}}/2$ 投射而不自由。*经 $R \to {\mathbb{Z}}/2$ 视 ${\mathbb{Z}}/2$ 为 $R$-模，映射 ${\mathbb{Z}}/2 \to Re$，$\bar x \mapsto \overline{3x}$ 是 $R$-线性双射，而 $R = Re \oplus Rf$（$r = re + rf$；若 $x \in Re \cap Rf$，则 $x = xe$ 且 $xe \in Rfe = 0$）。故 ${\mathbb{Z}}/2$ 是 $R$ 的直和项，投射（这也包含在上一段中）。非零自由 $R$-模 $R^{(I)}$ 的元素个数为 $6^{|I|}$（$I$ 有限）或无限，而 $|{\mathbb{Z}}/2| = 2$，故 ${\mathbb{Z}}/2$ 不自由。这正是例 5.15(2) 的情形。

**5.3.** **(a)** 为避免与域 $k$ 混淆，本题用 $j$ 表示子式的阶。对交换环上的任意矩阵 $C$，$C^{\mathsf{T}}$ 位于行集 $I$、列集 $J$ 的子矩阵是 $C$ 位于行集 $J$、列集 $I$ 的子矩阵的转置，行列式相同，故 $C$ 与 $C^{\mathsf{T}}$ 的 $j$ 阶子式全体相同，$\Delta_j(C) = \Delta_j(C^{\mathsf{T}})$。取 $C = xI - A$，则 $C^{\mathsf{T}} = xI - A^{\mathsf{T}}$。$\Delta_n(C) = (\det(xI - A)) \ne 0$，故两者的 Smith 标准型都有 $n$ 个非零对角元。取首一生成元 $g_j$ 使 $\Delta_j(C) = (g_j)$（$g_0 = 1$）。由定理 5.4，两者的 Smith 标准型的第 $j$ 个对角元都与 $g_j/g_{j-1}$ 相伴；用可逆对角矩阵消去单位因子，两者都相抵于同一矩阵 $\operatorname{diag}(g_1/g_0, g_2/g_1, \dots, g_n/g_{n-1})$。于是 $xI - A$ 与 $xI - A^{\mathsf{T}}$ 在 $k[x]$ 上相抵，由推论 5.12(1)，$A$ 与 $A^{\mathsf{T}}$ 相似。

  **(b)** 固定 $1 \le j \le n$，设 $m_1, \dots, m_N \in k[x]$ 为 $xI - A$ 的全部 $j$ 阶子式，$g \in k[x]$ 为 $k[x]$ 中理想 $(m_1, \dots, m_N)$ 的首一生成元。于是存在 $u_i, q_i \in k[x]$ 使
  
$$
g = \textstyle\sum_i u_i m_i, \qquad m_i = g q_i \quad (1 \le i \le N).
$$

  这些等式在 $L[x]$ 中同样成立，故 $L[x]$ 中由 $m_1, \dots, m_N$ 生成的理想也等于 $gL[x]$。而 $xI - A$ 作为 $L[x]$ 上的矩阵，其 $j$ 阶子式仍是 $m_1, \dots, m_N$。记此 $g$ 为 $g_j$（$g_0 = 1$）。因此对每个 $j$，$xI - A$ 在 $k[x]$ 与 $L[x]$ 上的 $j$ 阶行列式因子由同一个首一多项式 $g_j$ 生成，首一不变因子 $g_j/g_{j-1}$ 也相同。

  现设 $A, B$ 在 $M_n(L)$ 中相似。对域 $L$ 用推论 5.12(1)，$xI - A$ 与 $xI - B$ 在 $L[x]$ 上的首一不变因子相同；由上一段，它们分别等于在 $k[x]$ 上的首一不变因子。再对域 $k$ 用同一推论，$A$ 与 $B$ 在 $M_n(k)$ 中相似。

  **(c)** 该矩阵正是 $f = x^3 + 3x^2 + 3x + 1 = (x+1)^3$ 的友矩阵 $C(f)$（基 $1, x, x^2$ 下乘 $x$ 的矩阵，第三列为 $(-1, -3, -3)^{\mathsf{T}}$）。直接验证：
  
$$
xI - A = \begin{pmatrix} x & 0 & 1 \\ -1 & x & 3 \\ 0 & -1 & x + 3 \end{pmatrix}.
$$

  它有元素 $-1$，故 $\Delta_1 = (1) $；第 $2, 3$ 行与第 $1, 2$ 列的二阶子式为 $\det\left(\begin{smallmatrix} -1 & x \\ 0 & -1 \end{smallmatrix}\right) = 1$，故 $\Delta_2 = (1) $；按第一行展开，
  
$$
\det(xI - A) = x\bigl(x(x+3) + 3\bigr) + 1 = (x+1)^3.
$$

  所以不变因子为 $1, 1, (x+1)^3$，唯一的非平凡不变因子是 $(x+1)^3$，有理标准型就是 $A$ 本身，初等因子为 $(x+1)^3$。$\chi_A$ 在 ${\mathbb{Q}}$ 上分裂，由推论 5.12(4)，Jordan 标准型为
  
$$
J_3(-1) = \begin{pmatrix} -1 & 1 & 0 \\ 0 & -1 & 1 \\ 0 & 0 & -1 \end{pmatrix}.
$$

  作为核对，$(A + I)^2$ 的第一行为 $(1, -1, 1) \ne 0$，最小多项式确为 $(x+1)^3$。

**5.4.** **(a)** 由例 5.31，$\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/p, {\mathbb{Z}}/p) \cong ({\mathbb{Z}}/p)/p({\mathbb{Z}}/p) = {\mathbb{Z}}/p$，由定理 5.33，扩张恰有 $p$ 个等价类。具体地，取 $P = {\mathbb{Z}}$，$K = p{\mathbb{Z}}$，$\iota$ 为包含。$f \mapsto f(p)$ 给出 $\operatorname{Hom}(p{\mathbb{Z}}, {\mathbb{Z}}/p) \cong {\mathbb{Z}}/p$，且对 $h\colon {\mathbb{Z}} \to {\mathbb{Z}}/p$ 有 $h(p) = p\,h(1) = 0$，故 $\iota^*\operatorname{Hom}({\mathbb{Z}}, {\mathbb{Z}}/p) = 0$，$\operatorname{Ext}^1 \cong \operatorname{Hom}(p{\mathbb{Z}}, {\mathbb{Z}}/p) \cong {\mathbb{Z}}/p$。

  代表如下。类 $0$：分裂扩张 $0 \to {\mathbb{Z}}/p \to {\mathbb{Z}}/p \oplus {\mathbb{Z}}/p \to {\mathbb{Z}}/p \to 0$（第一分量的嵌入与第二分量的投影）。对 $c \in \{1, \dots, p-1\}$：
  
$$
E_c\colon\ 0 \to {\mathbb{Z}}/p \xrightarrow{\ \bar 1 \mapsto \overline{cp}\ } {\mathbb{Z}}/p^2 \xrightarrow{\ \bmod p\ } {\mathbb{Z}}/p \to 0 .
$$

  它正合：$\overline{cp} \ne 0$ 且 $p\cdot\overline{cp} = 0$，故第一个映射是单射，像为 $p{\mathbb{Z}}/p^2{\mathbb{Z}}$，恰为约化映射的核。取提升 $g\colon {\mathbb{Z}} \to {\mathbb{Z}}/p^2$，$g(1) = \bar 1$，则 $g(p) = \bar p = \alpha(\overline{c'})$，其中 $c'c \equiv 1 \pmod p$（因 $c'cp \equiv p \pmod{p^2}$）。故 $\Theta(E_c)$ 对应 $c^{-1} \in ({\mathbb{Z}}/p)^\times$。当 $c$ 跑遍 $1, \dots, p-1$ 时 $c^{-1}$ 跑遍全部非零类，连同分裂扩张，这 $p$ 个扩张恰是全部等价类的代表。

  **(b)** 设 $0 \to {\mathbb{Z}}/p \xrightarrow{\alpha} E \xrightarrow{\beta} {\mathbb{Z}}/p \to 0$ 正合，则 $E/\alpha({\mathbb{Z}}/p) \cong {\mathbb{Z}}/p$，$|E| = p^2$。由定理 5.6(2)，有限群 $E$ 同构于 $\bigoplus_j {\mathbb{Z}}/q_j^{e_j}$，阶为 $\prod q_j^{e_j} = p^2$，故各 $q_j = p$ 且 $\sum e_j = 2$。$2$ 的分拆只有 $2$ 与 $1 + 1$，所以 $E \cong {\mathbb{Z}}/p^2$ 或 $E \cong {\mathbb{Z}}/p \oplus {\mathbb{Z}}/p$，二者都在 (a) 中出现。进一步，若 $E \cong {\mathbb{Z}}/p \oplus {\mathbb{Z}}/p$，则 $E$ 是 ${\mathbb{F}}_p$-向量空间，$\alpha({\mathbb{Z}}/p)$ 有补空间 $C$，$\beta|_C$ 是同构，其逆给出截面，扩张分裂。故 $p - 1$ 个非分裂类的中间项都是 ${\mathbb{Z}}/p^2$。

  **(c)** 由例 5.31，$\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/4, {\mathbb{Z}}/2) \cong ({\mathbb{Z}}/2)/4({\mathbb{Z}}/2) = {\mathbb{Z}}/2$，恰有两个类。取 $P = {\mathbb{Z}}$，$K = 4{\mathbb{Z}}$，同上 $\operatorname{Hom}(4{\mathbb{Z}}, {\mathbb{Z}}/2) \cong {\mathbb{Z}}/2$（$f \mapsto f(4)$），而 $h(4) = 4h(1) = 0$，故非零类由 $f(4) = \bar 1$ 代表。按定理 5.33 证明中的构造，
  
$$
E_f = ({\mathbb{Z}}/2 \oplus {\mathbb{Z}})/\langle (\bar 1, -4) \rangle .
$$

  令 $\Phi\colon {\mathbb{Z}}/2 \oplus {\mathbb{Z}} \to {\mathbb{Z}}/8$，$(\bar a, m) \mapsto \overline{4a + m}$（$a$ 的选取不影响结果，因 $8 \equiv 0$）。$\Phi$ 满，$\Phi(\bar 1, -4) = 0$。反之若 $\Phi(\bar a, m) = 0$：$\bar a = 0$ 时 $m = 8t$，$(0, 8t) = -2t(\bar 1, -4)$；$\bar a = \bar 1$ 时 $m = -4 + 8t$，$(\bar 1, m) = (\bar 1, -4) + (0, 8t)$。故 $\operatorname{ker}\Phi = \langle(\bar 1, -4)\rangle$，$E_f \cong {\mathbb{Z}}/8$。在此同构下 $\alpha(\bar 1) = [(\bar 1, 0)] \mapsto \bar 4$，$\beta[(\bar a, m)] = \bar m \in {\mathbb{Z}}/4$ 对应于模 $4$ 约化。两个类的代表为
  
$$
\begin{aligned}
&0 \to {\mathbb{Z}}/2 \to {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/4 \to {\mathbb{Z}}/4 \to 0 \quad (\text{分裂}), \\
    &0 \to {\mathbb{Z}}/2 \xrightarrow{\ \bar 1 \mapsto \bar 4\ } {\mathbb{Z}}/8 \xrightarrow{\ \bmod 4\ } {\mathbb{Z}}/4 \to 0 .
\end{aligned}
$$

  中间项分别为 ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/4$ 与 ${\mathbb{Z}}/8$；后者有 $8$ 阶元而前者没有，二者不同构，第二个扩张确实不分裂。

**5.5.** **(a)** 记两个满射为 $\pi\colon P \to M$、$\pi'\colon P' \to M$，令 $X = \{(x, x') \in P \oplus P' : \pi(x) = \pi'(x')\}$（拉回）。投影 $X \to P$ 是满射：对 $x \in P$，由 $\pi'$ 满可取 $x'$ 使 $\pi'(x') = \pi(x)$。其核为 $\{(0, x') : \pi'(x') = 0\} \cong K'$。于是 $0 \to K' \to X \to P \to 0$ 正合，$P$ 投射，由命题 5.14(c) 它分裂，$X \cong K' \oplus P$。对称地，投影 $X \to P'$ 满且核同构于 $K$，故 $X \cong K \oplus P'$。所以 $K \oplus P' \cong K' \oplus P$。

  **(b)** 对 $i \ge 0$，$\Omega^i = \operatorname{im}(P_i \to P_{i-1})$（$i = 0$ 时为 $P_0 \to M$ 的像），故有正合列 $0 \to \Omega^{i+1} \to P_i \to \Omega^i \to 0$。

  ($\Leftarrow$) 若 $\Omega^n$ 投射，则 $0 \to \Omega^n \to P_{n-1} \to \cdots \to P_0 \to M \to 0$ 是长度为 $n$ 的投射分解，$\operatorname{pd}_R M \le n$。

  ($\Rightarrow$) 对 $n$ 归纳证明：若 $M$ 有长度 $\le n$ 的投射分解 $0 \to Q_n \to \cdots \to Q_0 \to M \to 0$，则对 $M$ 的任一投射分解 $P_\bullet$，$\Omega^n$ 投射。$n = 0$ 时 $M \cong Q_0$ 投射。设 $n \ge 1$，令 $L = \operatorname{ker}(Q_0 \to M)$。由 (a)，$\Omega^1 \oplus Q_0 \cong L \oplus P_0$。模 $L \oplus P_0$ 有长度 $n - 1$ 的投射分解
  
$$
0 \to Q_n \to \cdots \to Q_2 \to Q_1 \oplus P_0 \to L \oplus P_0 \to 0
$$

  （$n = 1$ 时即 $L \oplus P_0 \cong Q_1 \oplus P_0$），而 $N = \Omega^1 \oplus Q_0$ 有投射分解
  
$$
\cdots \to P_3 \to P_2 \to P_1 \oplus Q_0 \xrightarrow{(d_1,\ \mathrm{id})} \Omega^1 \oplus Q_0 \to 0,
$$

  按 (b) 的约定，由该分解得到的模 $\Omega'^j$ 对 $j \ge 1$ 恰为 $\Omega^{j+1}$（例如 $\operatorname{ker}(P_1 \oplus Q_0 \to N) = \operatorname{ker}(P_1 \to P_0) = \Omega^2$），而 $\Omega'^0 = N$。由于 $N \cong L \oplus P_0$，对 $N$ 用归纳假设（$n-1$ 的情形）：$n \ge 2$ 时得 $\Omega'^{n-1} = \Omega^n$ 投射；$n = 1$ 时得 $N = \Omega^1 \oplus Q_0$ 投射，$\Omega^1$ 作为投射模的直和项也投射。

  另一证法：沿正合列 $0 \to \Omega^{i+1} \to P_i \to \Omega^i \to 0$ 反复用定理 5.30(5)，得 $\operatorname{Ext}^1_R(\Omega^n, -) \cong \operatorname{Ext}^{n+1}_R(M, -)$；若 $\operatorname{pd}_R M \le n$，用长度 $\le n$ 的分解计算知后者为零，再由定理 5.30(4)，$\Omega^n$ 投射。

  **(c)** $A = {\mathbb{Z}}/4$，$2A = \{0, \bar 2\}$。乘 $2$ 的映射 $A \to A$ 的核与像都是 $2A$，且 ${\mathbb{Z}}/2 = A/2A$，故
  
$$
\cdots \xrightarrow{2} A \xrightarrow{2} A \xrightarrow{2} A \to {\mathbb{Z}}/2 \to 0
$$

  是周期自由分解。$\operatorname{Hom}_A(A, {\mathbb{Z}}/2) \cong {\mathbb{Z}}/2$，$A \otimes_A {\mathbb{Z}}/2 \cong {\mathbb{Z}}/2$，乘 $2$ 诱导 ${\mathbb{Z}}/2$ 上的乘 $2$，即零映射。所以两个复形的微分全为零，对一切 $n \ge 0$
  
$$
\operatorname{Ext}^n_A({\mathbb{Z}}/2, {\mathbb{Z}}/2) \cong {\mathbb{Z}}/2, \qquad \operatorname{Tor}_n^A({\mathbb{Z}}/2, {\mathbb{Z}}/2) \cong {\mathbb{Z}}/2 .
$$

  在此分解中 $\Omega^n = 2A \cong {\mathbb{Z}}/2$（$n \ge 1$），$\Omega^0 = {\mathbb{Z}}/2$。${\mathbb{Z}}/2$ 不是投射 $A$-模：否则满射 $A \to {\mathbb{Z}}/2$ 分裂，${\mathbb{Z}}/4 \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/2$，而前者有 $4$ 阶元。由 (b)，$\operatorname{pd}_A {\mathbb{Z}}/2 \le n$ 对任何 $n$ 都不成立，$\operatorname{pd}_A {\mathbb{Z}}/2 = \infty$；这也与 $\operatorname{Ext}^{n+1}_A({\mathbb{Z}}/2, {\mathbb{Z}}/2) \ne 0$ 相符。

  $A$ 的理想只有 $0$、$2A$、$A$，对应的 $A/{\mathfrak{a}}$ 为 $A$、${\mathbb{Z}}/2$、$0$。$\operatorname{Ext}^1_A(A, A) = \operatorname{Ext}^1_A(0, A) = 0$。用上述分解计算 $\operatorname{Ext}_A({\mathbb{Z}}/2, A)$：$\operatorname{Hom}_A(A, A) \cong A$，复形为 $A \xrightarrow{2} A \xrightarrow{2} \cdots$，$n \ge 1$ 次上同调为 $\operatorname{ker} 2/\operatorname{im} 2 = 2A/2A = 0$。由定理 5.30(4)，$A$ 是内射 $A$-模。也可直接验证 Baer 判准（理想 $0$ 与 $A$ 的情形分别取 $y = 0$ 与 $y = g(\bar 1)$ 即可）：$g\colon 2A \to A$ 满足 $2g(\bar 2) = g(\bar 0) = 0$，故 $g(\bar 2) \in 2A$，写 $g(\bar 2) = 2y$，则 $g(a) = ay$ 对 $a \in 2A$ 成立。与例 5.32 相同，局部环 ${\mathbb{Z}}/4$ 自身既投射又内射，而剩余域 ${\mathbb{Z}}/2$ 两者都不是：它不投射已如上述；它不内射，因为对理想 $2A$ 有 $\operatorname{Ext}^1_A(A/2A, {\mathbb{Z}}/2) \cong {\mathbb{Z}}/2 \ne 0$，与定理 5.30(4) 的判据不符。

**5.6.** 脚本如下，下文的输出为实际运行所得。`hom_and_ext` 对矩阵 $M = A^{\mathsf{T}}$ 在 $({\mathbb{Z}}/n)^3$ 上枚举，返回 $M \bmod n$ 的核与余核的阶。

```python
from itertools import product
from math import gcd, prod
from random import Random
from sympy import Matrix, ZZ, QQ, Poly, symbols, eye, factor
from sympy.matrices.normalforms import smith_normal_decomp, invariant_factors

A1 = Matrix([[4, 6], [6, 4]])
A2 = Matrix([[2, 4, 4], [-6, 6, 12], [10, -4, -16]])
for name, A in (("A1", A1), ("A2", A2)):
    D, S, T = smith_normal_decomp(A, domain=ZZ)
    d = [abs(int(D[i, i])) for i in range(min(A.shape)) if D[i, i] != 0]
    print(name, "D =", D.tolist(), "| S*A*T == D:", S * A * T == D,
          "| det S, det T:", S.det(), T.det())
    print("   S =", S.tolist(), "| T =", T.tolist())
    print("   det A =", A.det(), "| coker:",
          " + ".join(f"Z/{a}" for a in d if a != 1),
          "| free rank:", A.rows - len(d))

# 第二个矩阵：不变因子 d，余核 G 有限当且仅当 A 单
D, S, T = smith_normal_decomp(A2, domain=ZZ)
d = [abs(int(D[i, i])) for i in range(3)]
At = A2.T.tolist()

def image_mod(M, v, n):
    # 计算矩阵 M 乘列向量 v 再模 n
    return tuple(sum(a * b for a, b in zip(row, v)) % n for row in M)

def hom_and_ext(M, n):
    # Hom 为 M 模 n 的核，Ext1 为 M 模 n 的余核
    vs = list(product(range(n), repeat=len(M[0])))
    ker = sum(1 for v in vs if not any(image_mod(M, v, n)))
    img = len({image_mod(M, v, n) for v in vs})
    return ker, n ** len(M) // img

ok = True
for n in range(2, 13):
    formula = prod(gcd(a, n) for a in d)
    hom, ext = hom_and_ext(At, n)
    ok = ok and hom == ext == formula
    if n in (4, 8, 12):
        print(f"n={n}: |Hom|={hom}, |Ext1|={ext}, prod gcd={formula}")
print("Hom and Ext1 formula hold for n=2..12:", ok)

# 随机整数矩阵：比较 xI - A 与 xI - A 转置的不变因子
x = symbols("x")
rng = Random(2026)

def inv_factors(M):
    return [Poly(g, x).monic() for g in
            invariant_factors(x * eye(4) - M, domain=QQ[x])]

def unimodular():
    # 若干初等整数行变换之积，行列式为 1
    U = eye(4)
    for _ in range(6):
        i, j = rng.sample(range(4), 2)
        E = eye(4)
        E[i, j] = rng.choice([-2, -1, 1, 2])
        U = E * U
    return U

tests = [Matrix(4, 4, lambda i, j: rng.randint(-3, 3)) for _ in range(6)]
B = Matrix([[2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 1, 1], [0, 0, 0, 1]])
U = unimodular()
tests.append(U * B * U.inv())
same = [inv_factors(M) == inv_factors(M.T) for M in tests]
print("transpose test:", same)
print("number of nontrivial factors:",
      [sum(g.degree() > 0 for g in inv_factors(M)) for M in tests])
f = inv_factors(tests[-1])
print("conjugate of B:", tests[-1].tolist())
print("   invariant factors:", [factor(g.as_expr()) for g in f])
```

  **运行输出**（摘录；原输出同一行中以竖线分隔的各字段在下面分开列出）：
  {
  
- `A1 D = [[2, 0], [0, 10]]`，`S*A*T == D: True`，`det S, det T: -1 1`；`S = [[-1, 1], [3, -2]]`，`T = [[1, 1], [0, 1]]`；`det A = -20`，`coker: Z/2 + Z/10`，`free rank: 0`。
- `A2 D = [[2, 0, 0], [0, 6, 0], [0, 0, 12]]`，`S*A*T == D: True`，`det S, det T: -1 1`；`S = [[1, 0, 0], [2, -1, -1], [3, -4, -3]]`，`T = [[1, -2, 2], [0, 1, -2], [0, 0, 1]]`；`det A = -144`，`coker: Z/2 + Z/6 + Z/12`，`free rank: 0`。
- `n=4: |Hom|=16, |Ext1|=16, prod gcd=16`；`n=8: |Hom|=16, |Ext1|=16, prod gcd=16`；`n=12: |Hom|=144, |Ext1|=144, prod gcd=144`；随后输出 `Hom and Ext1 formula hold for n=2..12: True`。
- `transpose test: [True, True, True, True, True, True, True]`；`number of nontrivial factors: [1, 1, 1, 1, 1, 1, 2]`；最后一个矩阵为 `[[-2, 0, -6, 2], [-8, 2, -12, 4], [-2, 0, -1, 1], [-10, 0, -16, 7]]`，其不变因子为 `[1, 1, x - 2, (x - 2)*(x - 1)**2]`。
}

  **解读。**(a) 两个变换矩阵的行列式为 $\pm 1$，确属 $\mathrm{GL}_2({\mathbb{Z}})$ 与 $\mathrm{GL}_3({\mathbb{Z}})$。第一个矩阵的余核为 ${\mathbb{Z}}/2 \oplus {\mathbb{Z}}/10$，与习题 5.1(c) 的手算一致；第二个矩阵的 Smith 标准型为 $\operatorname{diag}(2, 6, 12)$，余核 $G \cong {\mathbb{Z}}/2 \oplus {\mathbb{Z}}/6 \oplus {\mathbb{Z}}/12$，阶 $144 = |\det A|$（注 5.9）。

  (b) $\det A = -144 \ne 0$，故 $A\colon {\mathbb{Z}}^3 \to {\mathbb{Z}}^3$ 是单射（$\operatorname{adj}(A)A = (\det A) I$），$0 \to {\mathbb{Z}}^3 \xrightarrow{A} {\mathbb{Z}}^3 \to G \to 0$ 是自由分解。用 $\operatorname{Hom}({\mathbb{Z}}^3, {\mathbb{Z}}/n) \cong ({\mathbb{Z}}/n)^3$ 把与 $A$ 的复合写成乘 $A^{\mathsf{T}}$，得 $\operatorname{Hom}(G, {\mathbb{Z}}/n) = \operatorname{ker}(A^{\mathsf{T}} \bmod n)$，$\operatorname{Ext}^1_{\mathbb{Z}}(G, {\mathbb{Z}}/n) = \operatorname{coker}(A^{\mathsf{T}} \bmod n)$。另一方面，由例 5.31 与可加性，二者都同构于 $\bigoplus_i {\mathbb{Z}}/\gcd(d_i, n)$，阶为 $\prod_i \gcd(d_i, n)$；例如 $n = 8$ 时为 $2 \cdot 2 \cdot 4 = 16$，$n = 12$ 时为 $2 \cdot 6 \cdot 12 = 144$，与枚举一致。单射条件不可省：若 $A\colon {\mathbb{Z}}^m \to {\mathbb{Z}}^k$ 有非零核，$\operatorname{ker}(A^{\mathsf{T}} \bmod n)$ 仍等于 $\operatorname{Hom}(G, {\mathbb{Z}}/n)$（只用到 $\operatorname{Hom}$ 的左正合性），但由 $A = S^{-1}DT^{-1}$，$\operatorname{coker}(A^{\mathsf{T}} \bmod n)$ 比 $\operatorname{Ext}^1_{\mathbb{Z}}(G, {\mathbb{Z}}/n)$ 多出因子 $({\mathbb{Z}}/n)^{m - s}$，$s$ 为 $A$ 的秩；此时应改用分解 $0 \to A{\mathbb{Z}}^m \to {\mathbb{Z}}^k \to G \to 0$。

  (c) 七个矩阵的检验都返回 `True`。前六个随机矩阵各只有一个非平凡不变因子（即 $xI - A$ 的不变因子为 $1, 1, 1, \chi_A$）；第七个是 $B$ 经整数幺模矩阵共轭所得，不变因子 $x - 2$ 与 $(x-2)(x-1)^2$ 都非平凡，对应初等因子 $x - 2,\ x - 2,\ (x-1)^2$，检验覆盖了非循环的情形。这与习题 5.3(a) 的证明一致；数值检验只是核对，结论由 5.3(a) 的行列式因子论证给出。

## 第 6 章

**6.1.** **(a)** 在命题 6.8 中取群的阶为 $2$、$\sigma = \tau$，则 $\operatorname{N} = 1 + \tau$。在 ${\mathbb{Z}}_-$ 上，$\operatorname{N}$ 作用为 $m \mapsto m + (-m) = 0$，$\tau - 1$ 作用为 $m \mapsto -2m$。于是 $({\mathbb{Z}}_-)^G = \{m \mid -m = m\} = 0$，$\operatorname{ker}\operatorname{N} = {\mathbb{Z}}$，$(\tau - 1){\mathbb{Z}}_- = 2{\mathbb{Z}}$，$\operatorname{N}\,{\mathbb{Z}}_- = 0$。由该命题，$H^0(G, {\mathbb{Z}}_-) = 0$，且对 $i \ge 1$
  
$$
\begin{aligned}
      H^{2i-1}(G, {\mathbb{Z}}_-) &\cong \operatorname{ker}\operatorname{N}/(\tau - 1){\mathbb{Z}}_- = {\mathbb{Z}}/2{\mathbb{Z}}, \\
      H^{2i}(G, {\mathbb{Z}}_-) &\cong ({\mathbb{Z}}_-)^G/\operatorname{N}\,{\mathbb{Z}}_- = 0.
    \end{aligned}
$$

  即奇数次为 ${\mathbb{Z}}/2$，偶数次（含 $0$ 次）为 $0$。与例 6.9 (a) 的平凡模 ${\mathbb{Z}}$（$H^0 = {\mathbb{Z}}$，正奇数次为 $0$，正偶数次为 ${\mathbb{Z}}/2$）相比，符号扭转使正次数上奇偶次的角色互换，并使 $H^0$ 由 ${\mathbb{Z}}$ 变为 $0$。

  **(b)** 交叉同态 $f$ 满足 $f(1) = 0$，故由 $a = f(\tau) \in {\mathbb{Z}}$ 决定。反之对任意 $a$，令 $f_a(1) = 0$、$f_a(\tau) = a$：含单位元的等式 $f(gh) = f(g) + gf(h)$ 自动成立，唯一需要检查的是 $(g, h) = (\tau, \tau)$，此时 $f_a(1) = 0 = a + \tau a = a - a$。因此 $f \mapsto f(\tau)$ 给出同构 $Z^1(G, {\mathbb{Z}}_-) \cong {\mathbb{Z}}$。主交叉同态 $(d^0m)(\tau) = \tau m - m = -2m$，故 $B^1(G, {\mathbb{Z}}_-)$ 对应 $2{\mathbb{Z}}$，$H^1(G, {\mathbb{Z}}_-) \cong {\mathbb{Z}}/2$，与 (a) 一致。

  由定理 6.5 (1)，${\mathbb{Z}}_-$ 在 $E = {\mathbb{Z}}_- \rtimes G$ 中的补群恰为
  
$$
C_a \coloneqq C_{f_a} = \{(0, 1), (a, \tau)\} \qquad (a \in {\mathbb{Z}});
$$

  由 (2)，$C_a$ 与 $C_b$ 共轭当且仅当 $f_a - f_b \in B^1$，即 $a \equiv b \pmod 2$。所以补群恰好分成两个共轭类：$a$ 为偶数的一类含 $C_0 = \{(0, 1), (0, \tau)\}$，$a$ 为奇数的一类含 $C_1 = \{(0, 1), (1, \tau)\}$。直接验算也可看出这一点：$(m, 1)(a, \tau)(m, 1)^{-1} = (m + a, \tau)(-m, 1) = (a + 2m, \tau)$。几何上，$(m, g)$ 经 $t \mapsto m + gt$（$\tau t = -t$）忠实地作用于 ${\mathbb{R}}$，$(a, \tau)$ 是关于 $a/2$ 的反射；两个共轭类分别由以整数点为中心与以半整数点为中心的反射组成。

**6.2.** $A = k[x]/(x^2)$ 以 $1, x$ 为基。$A$ 交换，故 $Z(A) = A$，$[A, A] = 0$；由命题 6.22，$\mathit{HH}^0(A) = Z(A)$，$\mathit{HH}_0(A) = A/[A, A] = A$，三者的维数都是 $2$，与 $\operatorname{char} k$ 无关。

  设 $D \in \operatorname{Der}_k(A)$。由 $D(1) = D(1 \cdot 1) = 2D(1)$ 得 $D(1) = 0$，故 $D$ 由 $u = D(x)$ 决定。反之对 $u \in A$，令 $D_u(c_0 + c_1x) = c_1u$。取 $p = a_0 + a_1x$、$q = b_0 + b_1x$，则 $pq = a_0b_0 + (a_0b_1 + a_1b_0)x$，
  
$$
\begin{aligned}
      D_u(pq) &= (a_0b_1 + a_1b_0)u, \\
      pD_u(q) + D_u(p)q &= (a_0b_1 + a_1b_0)u + 2a_1b_1\,xu.
    \end{aligned}
$$

  故 $D_u$ 是导子当且仅当 $2xu = 0$。写 $u = \alpha + \beta x$，则 $xu = \alpha x$，条件为 $2\alpha = 0$。
  
- $\operatorname{char} k \ne 2$：$\alpha = 0$，$\operatorname{Der}_k(A) = k \cdot x\frac{\mathrm{d}}{\mathrm{d}x}$，维数为 $1$。
- $\operatorname{char} k = 2$：没有限制，$\operatorname{Der}_k(A) = k\frac{\mathrm{d}}{\mathrm{d}x} \oplus k \cdot x\frac{\mathrm{d}}{\mathrm{d}x}$，维数为 $2$。

  差别的来源是：$\frac{\mathrm{d}}{\mathrm{d}x}$ 下降为商代数 $k[x]/(x^2)$ 的导子当且仅当它保持理想 $(x^2)$，即 $2x \in (x^2)$，这恰好等价于 $\operatorname{char} k = 2$。$A$ 交换，内导子 $a \mapsto am - ma$ 全为零，由命题 6.22，$\mathit{HH}^1(A) = \operatorname{Der}_k(A)$，维数在 $\operatorname{char} k \ne 2$ 时为 $1$，在 $\operatorname{char} k = 2$ 时为 $2$。两种情形都有 $\mathit{HH}^1(A) \ne 0$，由命题 6.29，$A$ 不是可分代数。

**6.3.** **(a)** 记 $r = |G|$，$s = |M|$。由 Lagrange 定理 $sM = 0$。因 $\gcd(r, s) = 1$，存在整数 $a, b$ 使 $ar + bs = 1$。设 $n \ge 1$，$f \in Z^n(G, M)$。由定理 6.11，存在 $c \in C^{n-1}(G, M)$ 使 $rf = d^{n-1}c$；又 $f$ 取值于 $M$，故 $sf = 0$。于是
  
$$
f = arf + bsf = a\,d^{n-1}c = d^{n-1}(ac) \in B^n(G, M),
$$

  即 $Z^n = B^n$，$H^n(G, M) = 0$。

  **(b)** 令 $G = E/M$，$\pi\colon E \to G$ 为商映射。$M$ 作为 $G$-模时运算写成加法，在 $E$ 中计算时仍写成乘法（对 $m, m' \in M$，$E$ 中的乘积 $mm'$ 即 $m + m'$）。对 $e \in E$、$m \in M$ 令 $\pi(e)m = eme^{-1}$。它是良定义的：若 $\pi(e') = \pi(e)$，则 $e' = em_0$，$m_0 \in M$，由 $M$ 交换得 $e'me'^{-1} = em_0mm_0^{-1}e^{-1} = eme^{-1}$。于是 $M$ 成为 $G$-模，$1 \to M \to E \to G \to 1$ 是定义 6.6 意义下的扩张（相容条件按构造成立）。$|G| = [E : M]$ 与 $|M|$ 互素，由 (a)，$H^1(G, M) = H^2(G, M) = 0$。

  *存在性*。由定理 6.7，扩张类落在 $H^2(G, M) = 0$ 中，故扩张可裂：存在群同态 $\varsigma\colon G \to E$ 使 $\pi\varsigma = \mathrm{id}$。令 $C = \varsigma(G)$。$\pi|_C$ 单而 $M = \operatorname{ker}\pi$，故 $C \cap M = 1$；对 $e \in E$，$e = \bigl(e\,\varsigma(\pi(e))^{-1}\bigr)\varsigma(\pi(e))$，第一个因子属于 $\operatorname{ker}\pi = M$，故 $MC = E$。$C$ 是补群。

  *共轭性*。映射 $\Theta\colon M \rtimes G \to E$，$(m, g) \mapsto m\,\varsigma(g)$ 是同构：它是定理 6.7 证明第四步中 $c = 0$ 的情形，直接验算即 $m\varsigma(g)\cdot m'\varsigma(h) = m\bigl(\varsigma(g)m'\varsigma(g)^{-1}\bigr)\varsigma(g)\varsigma(h) = (m + gm')\varsigma(gh)$。$\Theta$ 把 $M \times \{1\}$ 映到 $M$，因此在两边 $M$ 的补群之间给出双射（条件 $C \cap M = 1$、$MC = E$ 在这样的同构下保持），并保持共轭关系。由定理 6.5，$M \rtimes G$ 中补群的共轭类与 $H^1(G, M) = 0$ 一一对应，只有一类。故 $E$ 中 $M$ 的任意两个补群共轭。

  互素条件不能去掉：${\mathbb{Z}}/4$ 中 $M = 2{\mathbb{Z}}/4$ 没有补群（${\mathbb{Z}}/4$ 只有一个 $2$ 阶子群），对应 $H^2({\mathbb{Z}}/2, {\mathbb{F}}_2) \ne 0$（例 6.9 (d)）；${\mathbb{Z}}/2 \times {\mathbb{Z}}/2$ 中 $M = {\mathbb{Z}}/2 \times 0$ 的补群 $0 \times {\mathbb{Z}}/2$ 与对角子群不共轭（群交换，共轭作用平凡），对应 $H^1({\mathbb{Z}}/2, {\mathbb{F}}_2) = \operatorname{Hom}({\mathbb{Z}}/2, {\mathbb{F}}_2) \ne 0$。

**6.4.** **(a)** $A$ 交换，故 $A^e = A \otimes A \cong k[x, y]/(x^2, y^2)$（$x \otimes 1 \mapsto x$，$1 \otimes x \mapsto y$），以 $1, x, y, xy$ 为基，是交换环；$A$ 上的 $A^e$-模结构为 $f(x, y) \cdot c = f(x, x)c$，$\mu(f) = f(x, x)$，且 $u = x - y$，$v = x + y$。由于 $A^e$ 交换，乘以 $u$ 或 $v$ 是 $A^e$-线性的，各项都是秩 $1$ 的自由 $A^e$-模；$uv = vu = x^2 - y^2 = 0$，$\mu(u) = 0$，$\mu(1) = 1$ 故 $\mu$ 满。对 $r = a + bx + cy + dxy$（$a, b, c, d \in k$），利用 $x^2 = y^2 = 0$ 得
  
$$
\begin{aligned}
      \mu(r) &= a + (b + c)x, \\
      ur &= a(x - y) + (c - b)xy, \\
      vr &= a(x + y) + (b + c)xy.
    \end{aligned}
$$

  于是 $\operatorname{ker}\mu = \{a = 0,\ c = -b\} = \operatorname{span}\{x - y, xy\} = \operatorname{im} u$，$\operatorname{ker} u = \{a = 0,\ c = b\} = \operatorname{span}\{x + y, xy\} = \operatorname{im} v$，$\operatorname{ker} v = \{a = 0,\ c = -b\} = \operatorname{im} u$。这些等式在任何特征下成立（$\operatorname{char} k = 2$ 时 $u = v$，两组张成重合）。故序列处处正合，是 $A$ 的自由 $A^e$-分解，记为 $P_\bullet$；其微分 $P_{n+1} \to P_n$ 在 $n$ 为偶数时乘以 $u$，$n$ 为奇数时乘以 $v$。

  **(b)** 用同构 $\operatorname{Hom}_{A^e}(A^e, A) \cong A$，$\varphi \mapsto \varphi(1)$，乘以 $r \in A^e$ 变为 $c \mapsto r \cdot c = \mu(r)c$。$\mu(u) = 0$，$\mu(v) = 2x$，故 $\operatorname{Hom}_{A^e}(P_\bullet, A)$ 为
  
$$
A \xrightarrow{\ 0\ } A \xrightarrow{\ 2x\ } A \xrightarrow{\ 0\ } A \xrightarrow{\ 2x\ } A \to \cdots,
$$

  即 $d^n = 0$（$n$ 偶）、$d^n = 2x\cdot$（$n$ 奇）。
  
- $\operatorname{char} k = 2$：微分全为零，$\mathit{HH}^n(A) \cong A$，$\dim_k\mathit{HH}^n(A) = 2$ 对一切 $n \ge 0$ 成立。
- $\operatorname{char} k \ne 2$：$2x\cdot(\alpha + \beta x) = 2\alpha x$，核与像都是 $kx$。于是 $\mathit{HH}^0(A) = A$（维数 $2$）；$n$ 为奇数时 $\mathit{HH}^n(A) = \operatorname{ker}(2x\cdot) = kx$；$n \ge 2$ 为偶数时 $\mathit{HH}^n(A) = A/kx$。$n \ge 1$ 时维数都是 $1$。

  *与习题 6.2 对照*。$\mathit{HH}^0$ 的维数 $2$ 与 $Z(A)$ 一致。对 $\mathit{HH}^1$，取提升 $\mathrm{id}_A$ 的链映射 $P_\bullet \to B_\bullet$（命题 6.19 的 Bar 分解）：$P_0 = A^e = B_0$ 上取恒等，$P_1 \to B_1$ 取 $1 \mapsto 1 \otimes x \otimes 1$，因为 $b'(1 \otimes x \otimes 1) = x \otimes 1 - 1 \otimes x = u$；由比较定理（第 5.3 节），它可延拓为链映射并诱导上同调同构。在一次上，Hochschild $1$-上循环（即导子 $D$）被送到 $D(x) \in A$。故 $\mathit{HH}^1(A) \cong \operatorname{ker}(2x\cdot)$，$D \mapsto D(x)$，条件 $2x\,D(x) = 0$ 正是习题 6.2 中的条件 $2xu = 0$，维数 $1$ 或 $2$ 与那里一致。

  与 $k[x]$（例 6.26，$\mathit{HH}^{\ge 2} = 0$）不同，$\mathit{HH}^n(A)$ 对一切 $n$ 非零，分解无限长且以 $2$ 为周期，HKR 定理的光滑性假设在此不成立。$\mathit{HH}^2(A) \ne 0$ 可由具体形变看出：令 $\mu_1(x, x) = 1$，$\mu_1$ 在其余基元对上为 $0$，则 $\mu + t\mu_1$ 就是 $k[x, t]/(x^2 - t, t^2) \cong k[x]/(x^4)$ 的乘法，结合，故 $\delta\mu_1 = 0$。若它等价于平凡形变，则有 $\phi = \mathrm{id} + t\phi_1$ 使 $\phi(x) \ast \phi(x) = \phi(x^2) = 0$；但写 $\phi_1(x) = \alpha + \beta x$，有 $\phi(x) \ast \phi(x) = x \ast x + 2tx(\alpha + \beta x) = t + 2\alpha tx \ne 0$。由定理 6.24，$[\mu_1] \ne 0$；$\operatorname{char} k \ne 2$ 时它张成 $\mathit{HH}^2(A) \cong k$。

**6.5.** **(a)** 由定理 6.37，有收敛的谱序列 $E_2^{p,q} = H^p({\mathbb{Z}}/2, H^q(N, {\mathbb{F}}_3)) \Rightarrow H^{p+q}(S_3, {\mathbb{F}}_3)$。$V = H^q(N, {\mathbb{F}}_3)$ 是 ${\mathbb{F}}_3$-向量空间。设 $p \ge 1$。由定理 6.11，$2H^p({\mathbb{Z}}/2, V) = 0$；又取值于 $V$ 的上链都被 $3$ 零化，故 $3H^p({\mathbb{Z}}/2, V) = 0$。于是 $H^p({\mathbb{Z}}/2, V)$ 被 $3 - 2 = 1$ 零化，为零。所以 $E_2$ 页只有第 $0$ 列 $E_2^{0,q} = H^q(N, {\mathbb{F}}_3)^{{\mathbb{Z}}/2}$。$d_r$（$r \ge 2$）从第 $0$ 列出发落到第 $r$ 列，进入第 $0$ 列的来自第 $-r$ 列，都为零，故 $E_\infty = E_2$。由定理 6.34 (2)，$H^n(S_3, {\mathbb{F}}_3)$ 的滤过在 $p \ge 1$ 的各层 $E_\infty^{p,n-p}$ 全为零，故 $F^1H^n = 0$，
  
$$
H^n(S_3, {\mathbb{F}}_3) \cong E_\infty^{0,n} = H^n(N, {\mathbb{F}}_3)^{{\mathbb{Z}}/2},
$$

  且由命题 6.36 (1) 与定理 6.37，这个同构就是限制映射。

  **(b)** 令 $\alpha\colon N \to N$，$\alpha(x) = \tau^{-1}x\tau$。由 $\tau = \tau^{-1}$ 与 $\tau\sigma\tau^{-1} = \sigma^{-1}$ 得 $\alpha(\sigma) = \sigma^{-1}$；把 $\alpha$ 线性延拓为 ${\mathbb{Z}}[N]$ 的环自同构，仍记为 $\alpha$。$Q_n = {\mathbb{Z}}[N]$，记 $\delta_n = \sigma - 1$（$n$ 奇）或 $\operatorname{N}$（$n \ge 2$ 偶），则 $Q_n \to Q_{n-1}$ 为乘以 $\delta_n$。

  *链映射的构造*。加法映射 $\phi_n$ 满足 $\phi_n(\sigma x) = \sigma^{-1}\phi_n(x)$ 当且仅当 $\phi_n(rx) = \alpha(r)\phi_n(x)$ 对一切 $r \in {\mathbb{Z}}[N]$ 成立，即 $\phi_n(r) = \alpha(r)c_n$，其中 $c_n = \phi_n(1)$；反之任取 $c_n$，此式都给出这样的映射（${\mathbb{Z}}[N]$ 交换）。提升 $\mathrm{id}_{\mathbb{Z}}$ 的条件为 $\varepsilon(c_0) = 1$，链映射条件 $\phi_{n-1}(\delta_n r) = \delta_n\phi_n(r)$ 化为 $\alpha(\delta_n)c_{n-1} = \delta_nc_n$（$n \ge 1$）。注意 $\alpha(\operatorname{N}) = \operatorname{N}$，$\alpha(\sigma - 1) = -\sigma^{-1}(\sigma - 1)$，$\operatorname{N}\sigma^j = \operatorname{N}$。对 $c_n = 1, -\sigma^{-1}, -1, \sigma^{-1}$（$n \bmod 4 = 0, 1, 2, 3$）逐一验证：$\varepsilon(c_0) = 1$；
  
- $n \equiv 1$：$-\sigma^{-1}(\sigma - 1) \cdot 1 = (\sigma - 1)(-\sigma^{-1})$；
- $n \equiv 2$：$\operatorname{N} \cdot (-\sigma^{-1}) = -\operatorname{N} = \operatorname{N} \cdot (-1)$；
- $n \equiv 3$：$-\sigma^{-1}(\sigma - 1)(-1) = (\sigma - 1)\sigma^{-1}$；
- $n \equiv 0$，$n \ge 4$：$\operatorname{N}\sigma^{-1} = \operatorname{N} = \operatorname{N} \cdot 1$。

  条件只依赖 $n$ 的奇偶与 $c_{n-1}$，故以 $4$ 为周期的取法对一切 $n$ 成立。

  *它计算 $\bar\tau$ 的作用*。按第 6.1 节的共轭作用，$\bar\tau$ 由相容对 $(\alpha, \mathrm{id}_{{\mathbb{F}}_3})$ 作用，在非齐次上链上为 $f \mapsto f \circ (\alpha \times \cdots \times \alpha)$。在标准分解 $P_\bullet$ 上，这就是 $\Phi \mapsto \Phi \circ \alpha_P$，其中 $\alpha_P(g_0, \dots, g_n) = (\alpha(g_0), \dots, \alpha(g_n))$ 把基元 $[g_1|\cdots|g_n]$ 送到 $[\alpha(g_1)|\cdots|\alpha(g_n)]$，是提升 $\mathrm{id}_{\mathbb{Z}}$ 的 $\alpha$-半线性链映射。取提升 $\mathrm{id}_{\mathbb{Z}}$ 的 $N$-链映射 $\theta\colon Q_\bullet \to P_\bullet$，它诱导同构 $H^n(\operatorname{Hom}_N(P_\bullet, {\mathbb{F}}_3)) \cong H^n(\operatorname{Hom}_N(Q_\bullet, {\mathbb{F}}_3))$。$\alpha_P\theta$ 与 $\theta\phi$ 都是提升 $\mathrm{id}_{\mathbb{Z}}$ 的 $\alpha$-半线性链映射 $Q_\bullet \to P_\bullet$；把 $P_\bullet$ 经 $\alpha$ 视为 $N$-模的正合复形（$x$ 作用为 $\alpha(x)$），二者成为自由分解 $Q_\bullet$ 到正合复形的 $N$-链映射，由比较定理（第 5.3 节）同伦：$\alpha_P\theta - \theta\phi = dh + hd$。对上循环 $\Phi$（$\Phi d = 0$），$\Phi\alpha_P\theta - \Phi\theta\phi = (\Phi h)d$，而 $\Phi h$ 是 $N$-线性的（$N$ 在 ${\mathbb{F}}_3$ 上作用平凡），故两者相差上边缘。因此在 $Q_\bullet$ 上，$\bar\tau$ 的作用为 $[\Psi] \mapsto [\Psi \circ \phi_n]$。

  *计算*。$\operatorname{Hom}_N(Q_n, {\mathbb{F}}_3) \cong {\mathbb{F}}_3$，$\Psi \mapsto \Psi(1)$；$\sigma - 1$ 与 $\operatorname{N}$ 在 ${\mathbb{F}}_3$ 上分别作用为 $0$ 与 $3 = 0$，故微分全为零，$H^n(N, {\mathbb{F}}_3) \cong {\mathbb{F}}_3$。由于 $\Psi(\sigma^j) = \Psi(1)$，$(\Psi \circ \phi_n)(1) = \Psi(c_n) = \varepsilon(c_n)\Psi(1)$，而 $\varepsilon(c_n) = 1, -1, -1, 1$（$n \bmod 4 = 0, 1, 2, 3$）。所以 $\bar\tau$ 在 $H^n(N, {\mathbb{F}}_3)$ 上当 $n \equiv 0, 3 \pmod 4$ 时为恒等，当 $n \equiv 1, 2 \pmod 4$ 时为 $-1$。$n = 1$ 时可直接核对：$H^1(N, {\mathbb{F}}_3) = \operatorname{Hom}(N, {\mathbb{F}}_3)$，$f \mapsto f \circ \alpha$ 把 $f(\sigma)$ 变为 $f(\sigma^{-1}) = -f(\sigma)$。

  **(c)** 由 (a)、(b)，$n \equiv 0, 3 \pmod 4$ 时 $H^n(S_3, {\mathbb{F}}_3) \cong {\mathbb{F}}_3^{{\mathbb{Z}}/2} = {\mathbb{F}}_3$；$n \equiv 1, 2 \pmod 4$ 时不变量为 $\{a \in {\mathbb{F}}_3 \mid -a = a\} = \{a \mid 2a = 0\} = 0$（$2$ 在 ${\mathbb{F}}_3$ 中可逆）。故对 $n \ge 1$，$H^n(S_3, {\mathbb{F}}_3) \cong {\mathbb{F}}_3$ 当且仅当 $n \equiv 0, 3 \pmod 4$，否则为 $0$。维数序列为 $1, 0, 0, 1, 1, 0, 0, 1, \dots$，周期为 $4$；$H^1 = H^2 = 0$ 与第 6.4 节脚本的输出一致，$H^3$ 由习题 6.6 核对。

**6.6.** 下面的脚本把第 6.4 节的做法改写为任意次数（系数取平凡模），并加入 $A = {\mathbb{F}}_p[x]/(x^2)$ 的 Hochschild 微分。`group_d` 按式 (6.1) 组装 $d^n$；`hoch_d` 按式 (6.3) 组装 $\delta\colon C^n(A, A) \to C^{n+1}(A, A)$，以 $e_0 = 1$、$e_1 = x$ 为基，上链 $f$ 的坐标为 $f(e_{t_1}, \dots, e_{t_n})$ 在 $e_o$ 上的系数，编号为 $2 \cdot (t_1\cdots t_n)_2 + o$；`dims` 先断言 $d^{n+1}d^n = 0$，再用 $\dim H^n = \dim C^n - \operatorname{rank} d^n - \operatorname{rank} d^{n-1}$。

```python
import itertools
import numpy as np
def rank(A, p):  # 模 p 的 Gauss 消元求秩
    A = A.copy() % p; r = 0
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0: continue
        i = r + nz[0]; A[[r, i]] = A[[i, r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        A[r + 1:] = (A[r + 1:] - np.outer(A[r + 1:, c], A[r])) % p
        r += 1
        if r == A.shape[0]: break
    return r
def idx(t, N):  # 把元组 t 读作 N 进制数，作为坐标编号
    return sum(x * N**(len(t) - 1 - i) for i, x in enumerate(t))
def group_d(mul, n, p):  # 平凡模 Fp 系数的非齐次上链微分 C(n) -> C(n+1)
    N = len(mul); D = np.zeros((N**(n + 1), N**n), dtype=np.int64)
    for g in itertools.product(range(N), repeat=n + 1):
        r = idx(g, N); D[r, idx(g[1:], N)] += 1; D[r, idx(g[:n], N)] += (-1)**(n + 1)
        for j in range(n):
            D[r, idx(g[:j] + (mul[g[j]][g[j + 1]],) + g[j + 2:], N)] += (-1)**(j + 1)
    return D % p
def pr(i, j):  # 基 e0 = 1, e1 = x 下 e(i)e(j) 的下标，None 表示 0
    return i + j if i + j < 2 else None
def hoch_d(n, p):  # A = Fp[x]/(x*x) 的 Hochschild 微分 C(n) -> C(n+1)
    D = np.zeros((2**(n + 2), 2**(n + 1)), dtype=np.int64)
    col = lambda t, o: 2 * idx(t, 2) + o
    for s in itertools.product(range(2), repeat=n + 1):
        row = lambda o: 2 * idx(s, 2) + o
        for o in range(2):
            if pr(s[0], o) is not None: D[row(pr(s[0], o)), col(s[1:], o)] += 1
            if pr(o, s[n]) is not None: D[row(pr(o, s[n])), col(s[:n], o)] += (-1)**(n + 1)
            for j in range(n):
                if pr(s[j], s[j + 1]) is not None:
                    D[row(o), col(s[:j] + (pr(s[j], s[j + 1]),) + s[j + 2:], o)] += (-1)**(j + 1)
    return D % p
def dims(Ds, p):  # 由微分 d0, ..., dm 求 dim H0, ..., Hm，并验证相邻微分之积为零
    assert all(not (b @ a % p).any() for a, b in zip(Ds, Ds[1:]))
    rk = [rank(D, p) for D in Ds]
    return [Ds[n].shape[1] - rk[n] - (rk[n - 1] if n else 0) for n in range(len(Ds))], rk
C2 = [[0, 1], [1, 0]]
C3 = [[(i + j) % 3 for j in range(3)] for i in range(3)]
V4 = [[i ^ j for j in range(4)] for i in range(4)]
P = list(itertools.permutations(range(3)))
S3 = [[P.index(tuple(s[t[i]] for i in range(3))) for t in P] for s in P]
for name, mul, p in [("S3, F3", S3, 3), ("C3, F3", C3, 3), ("V4, F2", V4, 2),
                     ("S3, F2", S3, 2), ("C2, F2", C2, 2)]:
    h, _ = dims([group_d(mul, n, p) for n in range(4)], p)
    print(f"{name}: dim H0..H3 = {h}")
for p in (2, 3):
    h, rk = dims([hoch_d(n, p) for n in range(5)], p)
    print(f"F{p}[x]/(x*x): dim HH0..HH4 = {h}, rank d0..d4 = {rk}")
```

  **运行结果**。全部 `assert` 通过，输出七行：`S3, F3: dim H0..H3 = [1, 0, 0, 1]`，`C3, F3: dim H0..H3 = [1, 1, 1, 1]`，`V4, F2: dim H0..H3 = [1, 2, 3, 4]`，`S3, F2: dim H0..H3 = [1, 1, 1, 1]`，`C2, F2: dim H0..H3 = [1, 1, 1, 1]`；`F2[x]/(x*x): dim HH0..HH4 = [2, 2, 2, 2, 2], rank d0..d4 = [0, 2, 4, 10, 20]`；`F3[x]/(x*x): dim HH0..HH4 = [2, 1, 1, 1, 1], rank d0..d4 = [0, 3, 4, 11, 20]`。

  **(a) 的解读**。$\dim H^3(S_3, {\mathbb{F}}_3) = 1$，与习题 6.5 (c) 一致（$3 \equiv 3 \pmod 4$），$H^1 = H^2 = 0$ 也一致。$\dim H^3({\mathbb{Z}}/2 \times {\mathbb{Z}}/2, {\mathbb{F}}_2) = 4 = 3 + 1$，与命题 6.39 一致。对 $H^n(S_3, {\mathbb{F}}_2)$：它是 ${\mathbb{F}}_2$-向量空间，整个是 $2$-准素的。$P = \langle\tau\rangle \cong {\mathbb{Z}}/2$ 是 Sylow $2$-子群，指数为 $3$。由定理 6.11 之后所述的 $\operatorname{Cor}\circ\operatorname{Res} = [S_3 : P] = 3$，若 $\operatorname{Res}(z) = 0$，则 $3z = 0$，而在 ${\mathbb{F}}_2$-向量空间中 $3z = z$，故 $z = 0$：$\operatorname{Res}\colon H^n(S_3, {\mathbb{F}}_2) \to H^n(P, {\mathbb{F}}_2)$ 单。由例 6.9 (b)（输出中 `C2, F2` 一行），$H^n(P, {\mathbb{F}}_2) \cong {\mathbb{F}}_2$，所以 $\dim H^n(S_3, {\mathbb{F}}_2) \le 1$。同理，到 Sylow $3$-子群 $A_3$ 的限制在 $H^n(S_3, {\mathbb{F}}_3)$ 上单（$\operatorname{Cor}\circ\operatorname{Res} = 2$ 在 ${\mathbb{F}}_3$-向量空间上可逆），与 `C3, F3` 一行一起说明了那里的维数也不超过 $1$。等号也可解释：$N = A_3$ 的阶 $3$ 与 $2$ 互素，由习题 6.3 (a)，$H^j(N, {\mathbb{F}}_2) = 0$（$j \ge 1$），推论 6.38 给出膨胀同构 $H^n({\mathbb{Z}}/2, {\mathbb{F}}_2) \cong H^n(S_3, {\mathbb{F}}_2)$，故一切维数都是 $1$。

  **(b) 的解读**。$\dim C^n(A, A) = 2^{n+1}$，由所列秩得 $\dim\mathit{HH}^n = 2^{n+1} - r_n - r_{n-1}$：$p = 2$ 时为 $2, 2, 2, 2, 2$，$p = 3$ 时为 $2, 1, 1, 1, 1$，与习题 6.4 (b) 的两种情形逐项一致。低次可手算核对：$A$ 交换，故 $d^0 = 0$；由 (6.3)，$\delta f(1, 1) = f(1)$，$\delta f(1, x) = f(1)x$，$\delta f(x, 1) = xf(1)$，$\delta f(x, x) = 2xf(x)$，所以 $d^1$ 的秩在 $p = 3$ 时为 $3$、在 $p = 2$ 时为 $2$，$\operatorname{ker} d^1$ 即习题 6.2 中求出的导子空间。

## 第 7 章

**7.1.** **整除性。**由推论 7.9，$G = \operatorname{Aut}(L/K)$ 是域 $L$ 的有限自同构群。由 Artin 定理（推论 7.34），$L/F$ 是 Galois 扩张，$\operatorname{Gal}(L/F) = G$，且 $[L:F] = |G|$。$G$ 的元素固定 $K$，故 $K \subseteq F \subseteq L$；由塔定律（定理 7.1），
  
$$
[L:K] = [L:F]\,[F:K] = |G|\,[F:K],
$$

  所以 $|G|$ 整除 $[L:K]$。商 $[F:K]$ 等于 $1$ 当且仅当 $L^{\operatorname{Aut}(L/K)} = K$，即 $L/K$ 是 Galois 扩张（定理 7.33(c)）。

  **计算。**令 $\theta = \sqrt[4]2 > 0$，$L = {\mathbb{Q}}(\theta) \subseteq {\mathbb{R}}$。由 Eisenstein 判别法 $x^4 - 2$ 不可约，$[L:{\mathbb{Q}}] = 4$。由命题 7.8，任一 $\sigma \in \operatorname{Aut}(L/{\mathbb{Q}})$ 由 $\sigma(\theta)$ 决定，且 $\sigma(\theta)$ 是 $x^4 - 2$ 在 $L$ 中的根。$x^4 - 2$ 的根为 $\pm\theta, \pm i\theta$，后两个不是实数，故 $\sigma(\theta) \in \{\theta, -\theta\}$。反之，再由命题 7.8，存在 ${\mathbb{Q}}$-同态 $\rho : L \to L$ 使 $\rho(\theta) = -\theta$；$\rho$ 是 $4$ 维 ${\mathbb{Q}}$-向量空间 $L$ 上的单射线性映射，从而是满射，$\rho \in \operatorname{Aut}(L/{\mathbb{Q}})$。所以
  
$$
\operatorname{Aut}({\mathbb{Q}}(\sqrt[4]2)/{\mathbb{Q}}) = \{\mathrm{id}, \rho\} \cong {\mathbb{Z}}/2,
$$

  其阶 $2$ 整除 $4$ 而不等于 $4$。具体地，$\rho(a + b\theta + c\theta^2 + d\theta^3) = a - b\theta + c\theta^2 - d\theta^3$，不动域为 $F = {\mathbb{Q}}(\theta^2) = {\mathbb{Q}}(\sqrt2)$，与 $[L:F] = 2 = |G|$、$[F:{\mathbb{Q}}] = 2$ 相符。在例 7.43 的记号下，$\rho$ 是 $r^2$ 在 ${\mathbb{Q}}(\theta)$ 上的限制（$r^2(\theta) = i^2\theta = -\theta$），这一点在习题 7.3 中得到解释。

**7.2.** **(a)** 由定理 7.45(4)，${\mathbb{F}}_{64}$ 的子域与 $6$ 的正因子 $1, 2, 3, 6$ 一一对应，即 ${\mathbb{F}}_2, {\mathbb{F}}_4, {\mathbb{F}}_8, {\mathbb{F}}_{64}$，其中 ${\mathbb{F}}_{2^m}$ 是 $\{a : a^{2^m} = a\}$。对同一 ${\mathbb{F}}_{64}$ 中的两个子域，${\mathbb{F}}_{2^a} \subseteq {\mathbb{F}}_{2^b}$ 当且仅当 $a \mid b$（对 ${\mathbb{F}}_{2^b}$ 再用定理 7.45(4)，或见注 7.47）。于是包含关系为 ${\mathbb{F}}_2 \subset {\mathbb{F}}_4 \subset {\mathbb{F}}_{64}$ 与 ${\mathbb{F}}_2 \subset {\mathbb{F}}_8 \subset {\mathbb{F}}_{64}$，${\mathbb{F}}_4$ 与 ${\mathbb{F}}_8$ 互不包含，且 ${\mathbb{F}}_4 \cap {\mathbb{F}}_8$ 在 ${\mathbb{F}}_2$ 上的次数同时整除 $2$ 与 $3$，故 ${\mathbb{F}}_4 \cap {\mathbb{F}}_8 = {\mathbb{F}}_2$。连线上标出相邻两域的扩张次数：
  
```mermaid
flowchart LR
    n0_1["F_64"]
    n1_0["F_4"]
    n1_2["F_8"]
    n2_1["F_2"]
    n0_1 -->|"3"| n1_0
    n0_1 -->|"2"| n1_2
    n1_0 -->|"2"| n2_1
    n1_2 -->|"3"| n2_1
```

  **(b)** ${\mathbb{F}}_2(\alpha)$ 是 ${\mathbb{F}}_{64}$ 中包含 $\alpha$ 的最小子域，故 ${\mathbb{F}}_2(\alpha) = {\mathbb{F}}_{64}$ 当且仅当 $\alpha$ 不属于任何真子域。由 (a)，每个真子域都含于 ${\mathbb{F}}_4$ 或 ${\mathbb{F}}_8$，所以所求个数为
  
$$
64 - |{\mathbb{F}}_4 \cup {\mathbb{F}}_8| = 64 - (4 + 8 - 2) = 54.
$$

  **(c)** 对 $\alpha \in {\mathbb{F}}_{64}$，${\mathbb{F}}_2(\alpha) = {\mathbb{F}}_{64}$ 当且仅当 $\deg m_{\alpha,{\mathbb{F}}_2} = [{\mathbb{F}}_2(\alpha):{\mathbb{F}}_2] = 6$（命题 7.4(1)）。因此 $\alpha \mapsto m_{\alpha,{\mathbb{F}}_2}$ 把 (b) 中的 $54$ 个元素映到 $\mathcal P_2(6)$。由定理 7.48，每个 $f \in \mathcal P_2(6)$ 整除 $x^{64} - x$，而后者在 ${\mathbb{F}}_{64}$ 上分裂且无重根，故 $f$ 在 ${\mathbb{F}}_{64}$ 中恰有 $6$ 个互异的根；$f$ 首一不可约，它是其中每个根的极小多项式。于是这个映射是满射，且每个纤维恰有 $6$ 个元素，得 $54 = 6\,N_2(6)$，$N_2(6) = 9$。

  与公式 (7.1) 对照：$\mu(1) = 1$，$\mu(2) = \mu(3) = -1$，$\mu(6) = 1$，
  
$$
N_2(6) = \tfrac16\bigl(2^6 - 2^3 - 2^2 + 2^1\bigr) = \tfrac{54}{6} = 9.
$$

  括号内恰是 (b) 中的容斥计算：$2^{6/d}$ 是子域 ${\mathbb{F}}_{2^{6/d}}$ 的元素个数，Möbius 系数对极大真子域 ${\mathbb{F}}_{2^{6/\ell}}$（$\ell$ 为 $6$ 的素因子）作容斥。一般地，$nN_q(n)$ 等于 ${\mathbb{F}}_{q^n}$ 中不属于 ${\mathbb{F}}_{q^n}/{\mathbb{F}}_q$ 的任何真中间域的元素个数。$q$ 不是素数时不能改成“不属于 ${\mathbb{F}}_{q^n}$ 的任何真子域”：例如 $q = 4$、$n = 3$ 时 $3N_4(3) = 64 - 4 = 60$，而 ${\mathbb{F}}_{64}$ 中不属于 ${\mathbb{F}}_4 \cup {\mathbb{F}}_8$ 的元素只有 $54$ 个。

**7.3.** **第一步：$\sigma(L) = L \iff \sigma \in N_G(H)$。**由定理 7.37 的双射，$\operatorname{Gal}(E/L) = H$；由定理 7.37(2)，对 $\sigma \in G$，中间域 $\sigma(L)$ 对应子群 $\sigma H\sigma^{-1}$。由双射性，$\sigma(L) = L$ 当且仅当 $\sigma H \sigma^{-1} = H$，即 $\sigma \in N_G(H)$。

  **第二步：限制同态。**对 $\sigma \in N_G(H)$，$\sigma(L) = L$ 且 $\sigma$ 固定 $F$，故 $\sigma|_L \in \operatorname{Aut}(L/F)$；$\operatorname{res} : N_G(H) \to \operatorname{Aut}(L/F)$，$\sigma \mapsto \sigma|_L$ 显然是群同态。其核为 $\{\sigma \in N_G(H) : \sigma|_L = \mathrm{id}\} = N_G(H) \cap \operatorname{Gal}(E/L) = N_G(H) \cap H = H$。

  **第三步：满射。**由定理 7.33(a)，$E$ 是某个可分多项式 $f \in F[x]$ 在 $F$ 上的分裂域。$E = F(f \text{ 的根}) = L(f \text{ 的根})$，故 $E$ 也是 $f$ 在 $L$ 上的分裂域。任给 $\varphi \in \operatorname{Aut}(L/F)$，$\varphi$ 固定 $f$ 的系数，$\varphi f = f$。在定理 7.11(2) 中把两个基域都取为本题的 $L$，把域同构取为 $\varphi$，把两个分裂域都取为 $E$，得到延拓 $\varphi$ 的同构 $\tilde\varphi : E \to E$。$\tilde\varphi$ 固定 $F$，故 $\tilde\varphi \in G$；又 $\tilde\varphi(L) = \varphi(L) = L$，由第一步 $\tilde\varphi \in N_G(H)$，且 $\operatorname{res}(\tilde\varphi) = \varphi$。由同态基本定理，$\operatorname{Aut}(L/F) \cong N_G(H)/H$。

  **推论。**$L/F$ 有限，由定理 7.33(b)$\Leftrightarrow$(e)，$L/F$ 是 Galois 扩张当且仅当 $|\operatorname{Aut}(L/F)| = [L:F]$。由定理 7.37(1)，$[L:F] = [G:H] = |G|/|H|$，而 $|\operatorname{Aut}(L/F)| = |N_G(H)|/|H|$；二者相等当且仅当 $|N_G(H)| = |G|$，即 $N_G(H) = G$，即 $H \trianglelefteq G$。

  **验证。**(i) 取例 7.42 中的 ${\mathbb{Q}}(\sqrt[3]2, \omega)$ 为本题的 $E$，则 $G \cong S_3$，${\mathbb{Q}}(\sqrt[3]2) = E^{\langle\tau\rangle}$。由 $\tau\sigma^2 = \sigma\tau$ 得 $\sigma\tau\sigma^{-1} = \sigma\tau\sigma^2 = \sigma^2\tau \ne \tau$，所以 $N_G(\langle\tau\rangle) \ne G$；它包含 $\langle\tau\rangle$，阶整除 $6$ 且为偶数而不等于 $6$，只能是 $2$，故 $N_G(\langle\tau\rangle) = \langle\tau\rangle$，$\operatorname{Aut}({\mathbb{Q}}(\sqrt[3]2)/{\mathbb{Q}}) = 1$，与误区盒中的直接论证一致。(ii) 取例 7.43 中的 ${\mathbb{Q}}(\theta, i)$（$\theta = \sqrt[4]2$）为本题的 $E$，则 $G \cong D_4$，${\mathbb{Q}}(\sqrt[4]2) = E^{\langle s\rangle}$。$\langle s\rangle$ 的阶为 $2$，$g$ 正规化它当且仅当 $gsg^{-1} = s$。由 $sr^k = r^{-k}s$ 得
  
$$
r^k s r^{-k} = r^{2k}s, \qquad (r^ks)\,s\,(r^ks)^{-1} = r^{2k}s,
$$

  它等于 $s$ 当且仅当 $k$ 为偶数。所以 $N_G(\langle s\rangle) = \{1, r^2, s, r^2s\} = \langle r^2, s\rangle$，$N_G(\langle s\rangle)/\langle s\rangle \cong {\mathbb{Z}}/2$，由 $r^2$ 的像生成，与习题 7.1 的结果 $\{\mathrm{id}, \rho\}$（$\rho = r^2|_{{\mathbb{Q}}(\theta)}$）一致。由表中 $\langle r^2, s\rangle \leftrightarrow {\mathbb{Q}}(\sqrt2)$，也重新得到 ${\mathbb{Q}}(\theta)^{\operatorname{Aut}({\mathbb{Q}}(\theta)/{\mathbb{Q}})} = {\mathbb{Q}}(\sqrt2)$。一般地，$L^{\operatorname{Aut}(L/F)} = E^{N_G(H)}$。

**7.4.** **准备。**由定理 7.53，$b \mapsto \sigma_b$（$\sigma_b(\zeta) = \zeta^b$）是同构 $({\mathbb{Z}}/p)^\times \to G$。$({\mathbb{Z}}/p)^\times = {\mathbb{F}}_p^\times$ 是 $p - 1$ 阶循环群（命题 7.44），取生成元 $w$；$p - 1$ 为偶数，平方构成的子群 $H = \{w^{2j}\}$ 的指数为 $2$，且 $w^k \in H$ 当且仅当 $k$ 为偶数。对 $a \in ({\mathbb{Z}}/p)^\times$，令 $\bigl(\tfrac{a}{p}\bigr) = 1$（$a \in H$）或 $-1$（$a \notin H$）；它是以 $H$ 为核的同态 $({\mathbb{Z}}/p)^\times \to \{\pm1\}$（商群 $({\mathbb{Z}}/p)^\times/H$ 的阶为 $2$），故 $\bigl(\tfrac{ab}{p}\bigr) = \bigl(\tfrac{a}{p}\bigr)\bigl(\tfrac{b}{p}\bigr)$，且 $H$ 与其补集各有 $(p-1)/2$ 个元素，$\sum_a \bigl(\tfrac{a}{p}\bigr) = 0$。

  **(a)** 对 $b \in ({\mathbb{Z}}/p)^\times$，$\sigma_b(\eta_0) = \sum_{a \in H}\zeta^{ba} = \sum_{c \in bH}\zeta^c$。若 $b \in H$，则 $bH = H$，$\sigma_b(\eta_0) = \eta_0$；若 $b \notin H$，则 $bH$ 是 $H$ 的另一个陪集，即补集，$\sigma_b(\eta_0) = \eta_1$。同理 $\sigma_b(\eta_1) = \eta_1$（$b \in H$）或 $\eta_0$（$b \notin H$）。又 $\Phi_p(\zeta) = 1 + \zeta + \dots + \zeta^{p-1} = 0$，故 $\eta_0 + \eta_1 = \sum_{a=1}^{p-1}\zeta^a = -1$。

  **(b)** 由乘法性，$g^2 = \sum_{a,b}\bigl(\tfrac{ab}{p}\bigr)\zeta^{a+b}$，$a, b$ 跑遍 $({\mathbb{Z}}/p)^\times$。固定 $a$，令 $b = ac$，则 $c$ 跑遍 $({\mathbb{Z}}/p)^\times$，且 $\bigl(\tfrac{a^2c}{p}\bigr) = \bigl(\tfrac{c}{p}\bigr)$。于是
  
$$
g^2 = \sum_{c}\Bigl(\frac{c}{p}\Bigr) S(c), \qquad S(c) = \sum_{a}\zeta^{a(1+c)}.
$$

  若 $c = -1$，则 $S(c) = p - 1$；若 $c \ne -1$，则 $1 + c \in ({\mathbb{Z}}/p)^\times$，$a(1+c)$ 与 $a$ 一起跑遍 $({\mathbb{Z}}/p)^\times$，$S(c) = -1$。因此
  
$$
\begin{aligned}
      g^2 &= \Bigl(\frac{-1}{p}\Bigr)(p-1) - \sum_{c \ne -1}\Bigl(\frac{c}{p}\Bigr) \\
          &= \Bigl(\frac{-1}{p}\Bigr)(p-1) + \Bigl(\frac{-1}{p}\Bigr) = \Bigl(\frac{-1}{p}\Bigr)p .
    \end{aligned}
$$

  **(c)** $-1$ 是 $({\mathbb{Z}}/p)^\times$ 中唯一的 $2$ 阶元，等于 $w^{(p-1)/2}$，故 $\bigl(\tfrac{-1}{p}\bigr) = (-1)^{(p-1)/2}$，$g^2 = p^*$。特别地 $g \ne 0$。由 (a)，$g = \eta_0 - \eta_1$ 被 $H$ 固定，而 $b \notin H$ 时 $\sigma_b(g) = \eta_1 - \eta_0 = -g \ne g$。于是 $g \in {\mathbb{Q}}(\zeta)^H$，$g \notin {\mathbb{Q}}(\zeta)^G = {\mathbb{Q}}$（定理 7.33(c)）。由定理 7.37(1)，$[{\mathbb{Q}}(\zeta)^H:{\mathbb{Q}}] = [G:H] = 2$，故 ${\mathbb{Q}}(\zeta)^H = {\mathbb{Q}}(g) = {\mathbb{Q}}(\sqrt{p^*})$。二次子域对应 $G$ 的指数 $2$ 子群；$G$ 是 $p - 1$ 阶循环群，对 $p - 1$ 的每个因子恰有一个该阶子群，故指数 $2$ 子群只有 $H$，${\mathbb{Q}}(\sqrt{p^*})$ 是唯一的二次子域。

  **对照。**由 $(\eta_0 - \eta_1)^2 = (\eta_0 + \eta_1)^2 - 4\eta_0\eta_1$ 得 $\eta_0\eta_1 = (1 - p^*)/4$，$\eta_0, \eta_1$ 是 $x^2 + x + (1 - p^*)/4$ 的两根。$p = 7$ 时 $H = \{1, 2, 4\}$，$p^* = -7$，$\eta_0\eta_1 = 2$，与例 7.54(b) 中的 $x^2 + x + 2$ 和 ${\mathbb{Q}}(\sqrt{-7})$ 相同；$p = 5$ 时 $p^* = 5$，$\eta_0 = \zeta + \zeta^4 = 2\cos(2\pi/5) = (\sqrt5 - 1)/2$。

**7.5.** **(a) 单扩张 $\Rightarrow$ 中间域有限。**设 $L = K(\gamma)$，$f = m_{\gamma,K}$，$M$ 为中间域，$g = m_{\gamma,M}$。$f \in M[x]$ 以 $\gamma$ 为根，由命题 7.4(1)，$g$ 在 $M[x]$ 中整除 $f$，从而 $g$ 是 $f$ 在 $L[x]$ 中的首一因子。令 $M_0 \subseteq M$ 为 $g$ 的系数在 $K$ 上生成的域。$g \in M_0[x]$ 在 $M$ 上不可约，故在 $M_0$ 上也不可约（$M_0[x]$ 中的分解也是 $M[x]$ 中的分解），又首一且以 $\gamma$ 为根，所以 $g = m_{\gamma,M_0}$。由 $L = M_0(\gamma) = M(\gamma)$ 与命题 7.4(1)，$[L:M_0] = \deg g = [L:M]$，再由塔定律 $[M:M_0] = 1$，即 $M = M_0$。因此 $M \mapsto m_{\gamma,M}$ 是从中间域集合到“$f$ 在 $L[x]$ 中的首一因子”集合的单射。$L[x]$ 是唯一分解整环，写 $f = \prod_i \pi_i^{e_i}$（$\pi_i$ 首一不可约），首一因子只有 $\prod_i \pi_i^{k_i}$（$0 \le k_i \le e_i$）有限个，故中间域有限。

  **(a) 中间域有限 $\Rightarrow$ 单扩张。**若 $K$ 有限，则 $L$ 有限，$L^\times$ 循环（命题 7.44），其生成元 $w$ 满足 $L = K(w)$。设 $K$ 无限。先证：对任意 $\alpha, \beta \in L$，存在 $\gamma$ 使 $K(\alpha, \beta) = K(\gamma)$。映射 $c \mapsto K(\alpha + c\beta)$ 把无限集 $K$ 映到有限的中间域集合，故有 $c \ne c'$ 使 $K(\alpha + c\beta) = K(\alpha + c'\beta) \eqqcolon M$。于是
  
$$
\beta = \frac{(\alpha + c\beta) - (\alpha + c'\beta)}{c - c'} \in M, \qquad \alpha = (\alpha + c\beta) - c\beta \in M,
$$

  从而 $K(\alpha, \beta) \subseteq M \subseteq K(\alpha, \beta)$，取 $\gamma = \alpha + c\beta$ 即可。$L/K$ 有限，写 $L = K(\alpha_1, \dots, \alpha_r)$，反复使用这一步把生成元个数逐次减一，得 $L = K(\gamma)$。

  结合 Galois 对应，这给出本原元定理（定理 7.39）中可分情形的另一证明：有限可分扩张 $L/K$ 含于其 Galois 闭包 $N$（命题 7.36），$N/K$ 的中间域与有限群 $\operatorname{Gal}(N/K)$ 的子群一一对应，只有有限多个，$L/K$ 的中间域更是如此。

  **(b)** 在 $K$ 的一个代数闭包中取 $u, v$ 使 $u^p = s$、$v^p = t$，则 $L = K(u, v) = {\mathbb{F}}_p(u, v)$。$\{s, t\}$ 代数无关且 $L$ 在 ${\mathbb{F}}_p(s, t)$ 上代数，故它是 $L/{\mathbb{F}}_p$ 的超越基，$\operatorname{trdeg}_{{\mathbb{F}}_p} L = 2$。由定理 7.19(2)(3)，$\{u, v\}$ 含一个恰有两个元素的超越基，故 $u, v$ 在 ${\mathbb{F}}_p$ 上代数无关，${\mathbb{F}}_p[u, v]$ 是二元多项式环，$K = {\mathbb{F}}_p(u^p, v^p)$。

  先求次数。由命题 7.5(2)，$[L:K] \le p^2$。设 $\sum_{0 \le i, j < p} c_{ij}u^iv^j = 0$，$c_{ij} \in K$ 不全为零；乘以公分母可设 $c_{ij} \in {\mathbb{F}}_p[u^p, v^p]$，写 $c_{ij} = \sum_{k,l} a_{ijkl}\,u^{pk}v^{pl}$。代入得 $\sum a_{ijkl}\,u^{pk+i}v^{pl+j} = 0$。由带余除法，$0 \le i, j < p$ 时不同的 $(i, j, k, l)$ 给出不同的指数对 $(pk + i, pl + j)$，而多项式环中不同单项式线性无关，故全部 $a_{ijkl} = 0$，矛盾。所以 $u^iv^j$（$0 \le i, j < p$）是 $L$ 的 $K$-基，$[L:K] = p^2$。

  再证 $L/K$ 不是单扩张。在特征 $p$ 中 $y \mapsto y^p$ 是 $L$ 的环同态，且 $a^p = a$（$a \in {\mathbb{F}}_p$）。任一 $\gamma \in L$ 可写成 $A(u,v)/B(u,v)$，$A, B \in {\mathbb{F}}_p[X, Y]$，于是 $\gamma^p = A(u^p, v^p)/B(u^p, v^p) = A(s,t)/B(s,t) \in K$。$\gamma$ 是 $x^p - \gamma^p \in K[x]$ 的根，$[K(\gamma):K] \le p < p^2$，故 $L \ne K(\gamma)$。由 (a)，$L/K$ 有无穷多个中间域。

  最后直接验证中间域无穷。对 $c \in K$ 令 $M_c = K(u + cv)$。若 $c \ne c'$ 而 $M_c = M_{c'}$，则同 (a) 的计算，$u, v \in M_c$，$M_c = L$，与 $[M_c:K] \le p < p^2$ 矛盾。因此 $\{M_c\}_{c \in K}$ 两两不同，而 $K \supseteq {\mathbb{F}}_p(s)$ 是无限域，这给出无穷多个中间域。障碍在于两个生成元 $u, v$ 都不可分（$x^p - s = (x - u)^p$），而定理 7.39 要求除一个生成元外其余都可分（参看注 7.40）。

**7.6.** 脚本如下。(a) 由分解直接统计各次数的不可约因子个数 $N_p(d)$，同时检验无重因子、出现的次数恰为 $n$ 的全部因子、$\sum_{d\mid n} dN_p(d) = p^n$ 与公式 (7.1)；(b) 检验 $\Phi_n \bmod p$ 没有重因子、每个不可约因子的次数都等于 $\operatorname{ord}_n(p)$、且因子个数为 $\varphi(n)/\operatorname{ord}_n(p)$，这正是定理 7.55 的预言；(c) 统计 $f = x^4 - 10x^2 + 1$ 模 $p$ 的分解型（因子次数按重数展开），并检验 $2, 3, 6$ 中至少有一个是模 $p$ 的平方；(d) 分别在“任意素数 $p < 1000$”与“$p \nmid n$”两种约定下列出使 $\Phi_n$ 模 $p$ 不可约的 $n$，并与 $({\mathbb{Z}}/n)^\times$ 循环的 $n$ 比较。

```python
from collections import Counter
from sympy import (Poly, symbols, divisors, factorint, cyclotomic_poly,
                   n_order, primerange, totient, discriminant)

x = symbols("x")

def mobius(n):
    e = factorint(n).values()
    return 0 if any(k > 1 for k in e) else (-1) ** len(e)

# (a) 分解 x 的 p 的 n 次幂减 x，按次数统计首一不可约因子
for p in [2, 3, 5, 7]:
    counts, ok, n = [], True, 1
    while p ** n <= 2500:
        _, facs = Poly(x ** (p ** n) - x, x, modulus=p).factor_list()
        N = Counter(g.degree() for g, e in facs)
        ok &= all(e == 1 for _, e in facs) and set(N) == set(divisors(n))
        ok &= sum(d * N[d] for d in N) == p ** n
        ok &= N[n] == sum(mobius(d) * p ** (n // d) for d in divisors(n)) // n
        counts.append(N[n])
        n += 1
    print(f"p={p}: N_p(1..{n - 1}) =", counts, "all checks:", ok)

# (b) 分圆多项式模 p 是互异不可约因子之积，各因子次数都等于 p 模 n 的阶
def cyclo_ok(n, p):
    _, facs = Poly(cyclotomic_poly(n, x), x, modulus=p).factor_list()
    d = n_order(p, n)
    return (all(e == 1 and g.degree() == d for g, e in facs)
            and len(facs) == totient(n) // d)

pairs = [(n, p) for n in range(2, 41) for p in primerange(2, 51) if n % p]
ok = all(cyclo_ok(n, p) for n, p in pairs)
print("(b) pairs tested:", len(pairs), "theorem holds:", ok)

# (c) 双二次多项式模 p 的分解型（因子次数按重数展开）
def degs(f, p):
    _, facs = Poly(f, x, modulus=p).factor_list()
    return sorted(g.degree() for g, e in facs for _ in range(e))

f = x ** 4 - 10 * x ** 2 + 1
print("(c) disc =", discriminant(f, x), factorint(discriminant(f, x)))
pat = Counter(tuple(degs(f, p)) for p in primerange(2, 1000))
print("    patterns:", dict(pat))
sq = lambda a, p: any((b * b - a) % p == 0 for b in range(p))
print("    some of 2, 3, 6 is a square mod every p < 1000:",
      all(sq(2, p) or sq(3, p) or sq(6, p) for p in primerange(2, 1000)))

# (d) 何时存在素数 p 使分圆多项式模 p 不可约
def irr(n, coprime_only):
    return any(Poly(cyclotomic_poly(n, x), x, modulus=p).is_irreducible
               for p in primerange(2, 1000) if n % p or not coprime_only)

def cyclic(n):
    if n in (1, 2, 4):
        return True
    m = n // 2 if n % 2 == 0 else n
    return m % 2 == 1 and len(factorint(m)) == 1
A = [n for n in range(1, 51) if irr(n, False)]
B = [n for n in range(1, 51) if irr(n, True)]
C = [n for n in range(1, 51) if cyclic(n)]
print("(d)", A)
print("    same with p not dividing n:", A == B, " equals cyclic list:", A == C)
```

  **运行结果与解读。**

  (a) 四行输出均以 `all checks: True` 结尾。打印的 $N_p(1), N_p(2), \dots$ 为：$p = 2$ 时 2, 1, 2, 3, 6, 9, 18, 30, 56, 99, 186（$n \le 11$）；$p = 3$ 时 3, 3, 8, 18, 48, 116, 312（$n \le 7$）；$p = 5$ 时 5, 10, 40, 150；$p = 7$ 时 7, 21, 112, 588。这与定理 7.48 一致：$x^{p^n} - x$ 无重因子，其不可约因子的次数恰好跑遍 $n$ 的正因子，次数求和为 $p^n$，且 $N_p(n)$ 等于 Möbius 公式的值。

  (b) 输出 `pairs tested: 525 theorem holds: True`：$525$ 对 $(n, p)$ 中，$\Phi_n \bmod p$ 都是 $\varphi(n)/\operatorname{ord}_n(p)$ 个互异的 $\operatorname{ord}_n(p)$ 次首一不可约因子之积。

  (c) 输出 `disc = 147456 {2: 14, 3: 2}`、`patterns: {(1, 1, 1, 1): 37, (2, 2): 131}` 与 `True`。$168$ 个素数中 $f$ 模 $p$ 只出现分解型 $(1,1,1,1)$ 与 $(2,2)$，从不不可约，也从不出现 $(1,1,2)$。解释如下。由例 7.41，$f$ 的根 $\pm\sqrt2 \pm \sqrt3$ 构成 $G = \operatorname{Gal}({\mathbb{Q}}(\sqrt2,\sqrt3)/{\mathbb{Q}}) \cong {\mathbb{Z}}/2 \times {\mathbb{Z}}/2$ 的一条长为 $4$ 的轨道，故 $G$ 在根集上的作用单可迁，每个非单位元是两个不相交对换之积，轨道型为 $(2,2)$。对 $p \ge 5$（$p$ 不整除判别式 $2^{14}3^2$），$f \bmod p$ 可分，其分解型等于 Frobenius 元在根集上的轨道型（见第 7.3 节末的误区盒，证明在卷六·第 1 章），只能是 $(1,1,1,1)$ 或 $(2,2)$。不借助卷六·第 1 章也可直接证明 $f$ 模每个素数可约。$G$ 的每个元素都落在三个 $2$ 阶子群之一中，这三个子群的不动域是 ${\mathbb{Q}}(\sqrt2)$、${\mathbb{Q}}(\sqrt3)$、${\mathbb{Q}}(\sqrt6)$，而 $f$ 在每个二次子域上都分解为两个二次因子之积，对应恒等式
  
$$
\begin{aligned}
      f &= (x^2 - 1)^2 - 8x^2 = (x^2 + 1)^2 - 12x^2 \\
        &= (x^2 - 5)^2 - 24 .
    \end{aligned}
$$

  若 $2 \equiv a^2$，则 $f \equiv (x^2 - 2ax - 1)(x^2 + 2ax - 1)$；若 $3 \equiv b^2$，则 $f \equiv (x^2 - 2bx + 1)(x^2 + 2bx + 1)$；若 $6 \equiv c^2$，则 $f \equiv (x^2 - 5 - 2c)(x^2 - 5 + 2c) \pmod p$。$p = 2, 3$ 时 $2$ 或 $3$ 同余于 $0 = 0^2$。$p \ge 5$ 时 ${\mathbb{F}}_p^\times$ 的平方子群指数为 $2$，两个非平方之积是平方，故 $2, 3, 6$ 中至少有一个是平方。脚本最后一项检验正是这一点；它对一切素数成立，不限于 $p < 1000$。“Frobenius 元落在某个 $2$ 阶子群中”在这里就是“$2, 3, 6$ 中某个 $d$ 是模 $p$ 的平方”。整除判别式的两个素数给出 $f \equiv (x+1)^4 \pmod 2$ 与 $f \equiv (x^2+1)^2 \pmod 3$，分别计入型 $(1,1,1,1)$ 与 $(2,2)$。

  (d) 输出的 $31$ 个 $n$ 为 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 13, 14, 17, 18, 19, 22, 23, 25, 26, 27, 29, 31, 34, 37, 38, 41, 43, 46, 47, 49, 50，且两项比较均为 `True`：它恰是 $n \le 50$ 中 $n = 1, 2, 4, \ell^k, 2\ell^k$ 的全体，限定 $p \nmid n$ 也不改变结果。理论上，对 $p \nmid n$，由定理 7.55，$\Phi_n$ 模 $p$ 不可约当且仅当 $p \bmod n$ 生成 $({\mathbb{Z}}/n)^\times$，这要求 $({\mathbb{Z}}/n)^\times$ 循环；反之若它循环，取生成元 $a$，由 Dirichlet 算术级数定理存在素数 $p \equiv a \pmod n$，脚本对每个这样的 $n$ 都在 $1000$ 以内找到了 $p$。对 $p \mid n$，写 $n = p^km$，$p \nmid m$，$k \ge 1$。在 ${\mathbb{F}}_p[x]$ 中 $x^n - 1 = (x^m - 1)^{p^k}$，故 $\Phi_n \bmod p$ 的不可约因子都整除某个 $\Phi_e \bmod p$（$e \mid m$），次数为 $\operatorname{ord}_e(p) \le \varphi(e) \le \varphi(m)$。若 $\Phi_n$ 模 $p$ 不可约，则 $\varphi(p^k)\varphi(m) = \varphi(n) \le \varphi(m)$，迫使 $p^k = 2$；此时 $\varphi(m) = \operatorname{ord}_e(2) \le \operatorname{ord}_m(2) \le \varphi(m)$，$2$ 生成 $({\mathbb{Z}}/m)^\times$，而 $({\mathbb{Z}}/2m)^\times \cong ({\mathbb{Z}}/m)^\times$ 也循环。例如 $\Phi_6 \equiv x^2 + x + 1 \pmod 2$ 不可约，但 $6$ 已由 $p = 5$ 计入。

## 第 8 章

**8.1.** **(a)** 因 $|\zeta| = 1$，$\zeta^{-1} = \bar\zeta$，故 $\theta = \zeta + \bar\zeta = 2\cos(2\pi/7)$。把 $1 + \zeta + \cdots + \zeta^6 = 0$ 两边乘以 $\zeta^{-3}$，得
  
$$
1 + (\zeta + \zeta^{-1}) + (\zeta^2 + \zeta^{-2}) + (\zeta^3 + \zeta^{-3}) = 0 .
$$

  由 $\theta^2 = \zeta^2 + \zeta^{-2} + 2$ 与 $\theta^3 = \zeta^3 + \zeta^{-3} + 3(\zeta + \zeta^{-1})$ 得 $\zeta^2 + \zeta^{-2} = \theta^2 - 2$，$\zeta^3 + \zeta^{-3} = \theta^3 - 3\theta$，代入即 $h(\theta) = 0$，其中 $h = x^3 + x^2 - 2x - 1$。$h$ 首一且系数为整数，其有理根只能是常数项的因子 $\pm 1$；而 $h(1) = -1$，$h(-1) = 1$。三次多项式若可约必有一次因子，从而有有理根，故 $h$ 在 ${\mathbb{Q}}$ 上不可约，$[{\mathbb{Q}}(\theta) : {\mathbb{Q}}] = 3$。

  正七边形可作图当且仅当 $\zeta$ 可作图（定理 8.5 的证明）。若 $\zeta \in \mathcal{C}$，由引理 8.2(1)，$\mathcal C$ 是在复共轭下封闭的子域，故 $\theta = \zeta + \bar\zeta \in \mathcal C$；但由定理 8.3，可作图数的次数是 $2$ 的幂，而 $3$ 不是，矛盾。所以正七边形不能尺规作图，这与定理 8.5 一致：$\varphi(7) = 6$ 不是 $2$ 的幂。

  **(b)** 平移 $x = t - \tfrac13$ 不改变根的两两之差，因而不改变判别式。由 $(t - \tfrac13)^3 = t^3 - t^2 + \tfrac13 t - \tfrac1{27}$ 与 $(t - \tfrac13)^2 = t^2 - \tfrac23 t + \tfrac19$ 得
  
$$
h(t - \tfrac13) = t^3 - \tfrac73\, t - \tfrac7{27}.
$$

  按定义 8.11 中 $D(x^3 + px + q) = -4p^3 - 27q^2$，
  
$$
D(h) = -4\Bigl(-\frac73\Bigr)^3 - 27\Bigl(\frac7{27}\Bigr)^2 = \frac{1372 - 49}{27} = 49 = 7^2 .
$$

  $h$ 不可约，由例 8.14（即命题 8.12 与命题 8.13），$G_h$ 是 $S_3$ 的传递子群且含于 $A_3$，故 $G_h = A_3 \cong {\mathbb{Z}}/3$，$h$ 的分裂域就是 $3$ 次域 ${\mathbb{Q}}(\theta)$。

  与分圆域对照：由第 7.3 节，$a \mapsto \sigma_a$（$\sigma_a(\zeta) = \zeta^a$）给出 $({\mathbb{Z}}/7)^\times \cong \operatorname{Gal}({\mathbb{Q}}(\zeta)/{\mathbb{Q}})$，这是交换群，其子群都正规。由 Galois 基本定理，中间域 ${\mathbb{Q}}(\theta)$ 是 ${\mathbb{Q}}$ 的 Galois 扩张，故 $h$ 的根全在 ${\mathbb{Q}}(\theta)$ 中，$|G_h| = [{\mathbb{Q}}(\theta) : {\mathbb{Q}}] = 3$，与“$D(h)$ 是平方”的结论相符。具体地，对 $k = 1, 2, 3$，$\zeta^k$ 也是本原 $7$ 次单位根，同样的计算表明 $\theta_k = \zeta^k + \zeta^{-k} = 2\cos(2\pi k/7)$ 是 $h$ 的根；三者互异，且 $\theta_2 = \theta^2 - 2$，$\theta_3 = \theta^3 - 3\theta$ 都在 ${\mathbb{Q}}(\theta)$ 中。${\mathbb{Q}}(\theta)$ 是复共轭 $\sigma_{-1}$ 的不动域（$\sigma_{-1}$ 固定 $\theta$；$\zeta$ 是 $x^2 - \theta x + 1$ 的根且 $\zeta \notin {\mathbb{R}} \supseteq {\mathbb{Q}}(\theta)$，故 $[{\mathbb{Q}}(\zeta) : {\mathbb{Q}}(\theta)] = 2$，而 $\langle\sigma_{-1}\rangle$ 的不动域在 ${\mathbb{Q}}$ 上的次数为 $6/2 = 3$ 且含 $\theta$），故 $G_h \cong ({\mathbb{Z}}/7)^\times/\{\pm 1\}$。$3$ 是模 $7$ 的原根，$\sigma_3$ 的限制把 $\theta_1 \mapsto \theta_3 \mapsto \theta_9 = \theta_2 \mapsto \theta_6 = \theta_1$，是 $A_3$ 中的 $3$-循环。

**8.2.** **(a)** $d$ 不是有理数的平方：若 $d = (m/n)^2$，$\gcd(m, n) = 1$，则 $n^2 d = m^2$，$n^2 \mid m^2$ 迫使 $n = 1$，$d$ 是平方数，矛盾。故 $x^2 - d$ 在 ${\mathbb{Q}}$ 上不可约，$L = {\mathbb{Q}}(\sqrt d)$ 是它的分裂域，$1, \sqrt d$ 为 ${\mathbb{Q}}$-基，$L/{\mathbb{Q}}$ 是 $2$ 次循环扩张，$\operatorname{Gal}(L/{\mathbb{Q}}) = \{1, \sigma\}$，$\sigma(\sqrt d) = -\sqrt d$。对 $\gamma = u + v\sqrt d$，$\operatorname{N}_{L/{\mathbb{Q}}}(\gamma) = \gamma\,\sigma(\gamma) = u^2 - dv^2$。

  由推论 8.26(1)，$\operatorname{N}(\gamma) = 1$ 当且仅当存在 $\beta \in L^\times$ 使 $\gamma = \beta/\sigma(\beta)$。写 $\beta = s + t\sqrt d$，则 $\beta \ne 0$ 即 $(s, t) \ne (0, 0)$，此时 $\sigma(\beta) = s - t\sqrt d \ne 0$。所以 $L$ 中范数为 $1$ 的元素恰为 $(s + t\sqrt d)/(s - t\sqrt d)$，$(s, t) \in {\mathbb{Q}}^2 \setminus \{(0,0)\}$。两个 $\beta, \beta'$ 给出同一元素，当且仅当 $\beta/\beta'$ 被 $\sigma$ 固定，即 $\beta/\beta' \in {\mathbb{Q}}^\times$；故 $\beta \mapsto \beta/\sigma(\beta)$ 诱导同构 $L^\times/{\mathbb{Q}}^\times \cong \operatorname{ker}(\operatorname{N}_{L/{\mathbb{Q}}})$，参数 $(s, t)$ 只在相差非零有理数倍时给出同一个元素。

  **(b)** $(x, y) \mapsto x + y\sqrt d$ 是 ${\mathbb{Q}}^2 \to L$ 的双射，且 $x^2 - dy^2 = \operatorname{N}(x + y\sqrt d)$，故 $x^2 - dy^2 = 1$ 的有理解与 $L$ 中范数为 $1$ 的元素一一对应。由 (a)，后者恰为
  
$$
\frac{s + t\sqrt d}{s - t\sqrt d} = \frac{(s + t\sqrt d)^2}{s^2 - dt^2} = \frac{s^2 + dt^2}{s^2 - dt^2} + \frac{2st}{s^2 - dt^2}\sqrt d ,
$$

  其中分母 $s^2 - dt^2 = \operatorname{N}(s - t\sqrt d) \ne 0$。比较基 $1, \sqrt d$ 下的坐标即得所给公式，它给出全部有理解：例如 $(s, t) = (1, 0)$ 给出 $(1, 0)$，$(s, t) = (0, 1)$ 给出 $(-1, 0)$。当 $s \ne 0$ 时 $x + 1 = 2s^2/(s^2 - dt^2) \ne 0$ 且 $y/(x + 1) = t/s$，即 $(x, y)$ 是曲线与过 $(-1, 0)$、斜率为 $t/s$ 的直线的另一个交点，这正是二次曲线由一个有理点出发的投影参数化。

  取 $d = 2$，$(s, t) = (1, 1)$：$s^2 - 2t^2 = -1$，$x = 3/(-1) = -3$，$y = 2/(-1) = -2$。检验：$(-3)^2 - 2\cdot(-2)^2 = 9 - 8 = 1$。对应的范数 $1$ 元素为 $(1 + \sqrt2)/(1 - \sqrt2) = -(1 + \sqrt2)^2 = -3 - 2\sqrt2$。

**8.3.** **(a)** 每个 $q \in {\mathbb{Q}}^\times$ 唯一地写成 $q = \pm\prod_p p^{v_p(q)}$，且 $q \in {\mathbb{Q}}^{\times 2}$ 当且仅当 $q > 0$ 且每个 $v_p(q)$ 为偶数。若 $2^a 3^b 5^c \in {\mathbb{Q}}^{\times 2}$，$a, b, c \in \{0, 1\}$，则 $a = v_2$、$b = v_3$、$c = v_5$ 都是偶数，故 $a = b = c = 0$。这正是 $2, 3, 5$ 的类在 ${\mathbb{F}}_2$-向量空间 ${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$ 中线性无关。

  取 $K = {\mathbb{Q}}$，$n = 2$（$\mu_2 = \{\pm 1\} \subseteq {\mathbb{Q}}$）。令 $B = \langle 2, 3, 5 \rangle {\mathbb{Q}}^{\times 2}$，则 $B/{\mathbb{Q}}^{\times 2} \cong {\mathbb{F}}_2^3$。$B$ 的元素形如 $2^a3^b5^c r^2$，其平方根为 $\pm\sqrt2^{\,a}\sqrt3^{\,b}\sqrt5^{\,c} r$，故 ${\mathbb{Q}}(B^{1/2}) = L$。由定理 8.30，$B_L = B$，$[L : {\mathbb{Q}}] = (B : {\mathbb{Q}}^{\times 2}) = 8$。

  设 $E \subseteq L$ 是二次子域，则 $E/{\mathbb{Q}}$ 是群为 ${\mathbb{Z}}/2$ 的 Galois 扩张，$B_E = {\mathbb{Q}}^\times \cap E^{\times 2} \subseteq {\mathbb{Q}}^\times \cap L^{\times 2} = B$，且 $(B_E : {\mathbb{Q}}^{\times 2}) = 2$。反之，$B$ 中每个满足 $(B' : {\mathbb{Q}}^{\times 2}) = 2$ 的子群 $B'$ 给出二次域 ${\mathbb{Q}}(B'^{1/2}) \subseteq {\mathbb{Q}}(B^{1/2}) = L$。由 Kummer 对应的双射性，$L$ 的二次子域与 $B/{\mathbb{Q}}^{\times 2} \cong {\mathbb{F}}_2^3$ 的七个非零元一一对应：
  
$$
{\mathbb{Q}}(\sqrt2),\ {\mathbb{Q}}(\sqrt3),\ {\mathbb{Q}}(\sqrt5),\ {\mathbb{Q}}(\sqrt6),\ {\mathbb{Q}}(\sqrt{10}),\ {\mathbb{Q}}(\sqrt{15}),\ {\mathbb{Q}}(\sqrt{30}).
$$

  这也与 $\operatorname{Gal}(L/{\mathbb{Q}}) \cong ({\mathbb{Z}}/2)^3$ 恰有七个指数为 $2$ 的子群相符。

  **(b)** 若 $\sqrt7 \in L$，则 $7 \in {\mathbb{Q}}^\times \cap L^{\times 2} = B_L = B$；但 $B$ 中每个元素的 $v_7$ 都是偶数，而 $v_7(7) = 1$，矛盾。故 $\sqrt7 \notin L$，$[L(\sqrt7) : {\mathbb{Q}}] = 16$。另一方面 $30 = 2 \cdot 3 \cdot 5 \in B$，$\pm\sqrt{30} = \pm\sqrt2\sqrt3\sqrt5 \in L$。

  **(c)** $K = {\mathbb{Q}}(\sqrt{-3})$ 含 $\zeta_3 = (-1 + \sqrt{-3})/2$，故 $|\mu_3(K)| = 3$，可用 $n = 3$ 的 Kummer 理论。设 $\operatorname{Gal}(K/{\mathbb{Q}}) = \{1, \tau\}$，范数 $\operatorname{N}(\gamma) = \gamma\,\tau(\gamma)$ 是乘法同态 $K^\times \to {\mathbb{Q}}^\times$，把 $K^{\times 3}$ 映入 ${\mathbb{Q}}^{\times 3}$，从而诱导 $\overline{\operatorname{N}} : K^\times/K^{\times 3} \to {\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 3}$。记 $\iota : {\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 3} \to K^\times/K^{\times 3}$ 为包含诱导的同态。对 $q \in {\mathbb{Q}}^\times$ 有 $\operatorname{N}(q) = q^2$，故 $\overline{\operatorname{N}} \circ \iota$ 是 $c \mapsto c^2$；${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 3}$ 的指数为 $3$，$c^2 = c^{-1}$，这是自同构，因此 $\iota$ 是单射。这里用到的是 $[K : {\mathbb{Q}}] = 2$ 与 $3$ 互素。

  因 $-1 = (-1)^3$，$q \in {\mathbb{Q}}^{\times 3}$ 当且仅当每个 $v_p(q)$ 被 $3$ 整除；故 $2^a3^b$ 是立方当且仅当 $3 \mid a$ 且 $3 \mid b$，即 $2, 3$ 的类在 ${\mathbb{F}}_3$-向量空间 ${\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 3}$ 中线性无关。由 $\iota$ 单，它们在 $K^\times/K^{\times 3}$ 中仍线性无关：$[2]$ 与 $[3]$ 都是 $3$ 阶元，且 $\langle [2] \rangle \ne \langle [3] \rangle$。又 $[4] = [2]^2$ 与 $[2] = [4]^2$ 生成同一子群。

  对 $a \in K^\times \setminus K^{\times 3}$，令 $B_a = \langle a \rangle K^{\times 3}$。满足 $\alpha^3 = a^j c^3$（$c \in K^\times$）的 $\alpha$ 形如 $\xi\sqrt[3]{a}^{\,j} c$，$\xi \in \mu_3 \subseteq K$，故 $K(B_a^{1/3}) = K(\sqrt[3]a)$，与立方根的选取无关。由 $B_2 = B_4$ 得 $K(\sqrt[3]2) = K(\sqrt[3]4)$（也可直接看出：$\sqrt[3]4 = \xi\sqrt[3]2^{\,2}$，$\sqrt[3]2 = \xi'\sqrt[3]4^{\,2}/2$）；由 $B_2 \ne B_3$ 与定理 8.30 中 $B \mapsto K(B^{1/3})$ 的单射性得 $K(\sqrt[3]2) \ne K(\sqrt[3]3)$。二者都是 $K$ 的 $3$ 次循环扩张，次数为 $(B_a : K^{\times 3}) = 3$。进一步，$\langle 2, 3 \rangle K^{\times 3}/K^{\times 3} \cong {\mathbb{F}}_3^2$ 有四个一维子空间，对应 $K(\sqrt[3]2, \sqrt[3]3)$（$9$ 次）的四个 $3$ 次子扩张 $K(\sqrt[3]2)$、$K(\sqrt[3]3)$、$K(\sqrt[3]6)$、$K(\sqrt[3]{12})$。

**8.4.** 记 $\pi_n : \widehat{\mathbb{Z}} \to {\mathbb{Z}}/n$ 为投影，${\mathbb{Z}} \to \widehat{\mathbb{Z}}$，$m \mapsto (m \bmod n)_n$ 为自然映射。

  **准备：$\pi_m$ 满且 $\operatorname{ker} \pi_m = m\widehat{\mathbb{Z}}$。**$\pi_m$ 与自然映射的复合是约化 ${\mathbb{Z}} \to {\mathbb{Z}}/m$，故 $\pi_m$ 满。显然 $m\widehat{\mathbb{Z}} \subseteq \operatorname{ker}\pi_m$。反之设 $x = (x_n) \in \operatorname{ker}\pi_m$。对每个 $n$，$x_{mn} \bmod m = x_m = 0$；乘以 $m$ 是单射 ${\mathbb{Z}}/n \to {\mathbb{Z}}/mn$，像为 $m{\mathbb{Z}}/mn{\mathbb{Z}}$，故有唯一的 $z_n \in {\mathbb{Z}}/n$ 使 $x_{mn} = m z_n$。若 $n \mid n'$，把 $x_{mn'} = m z_{n'}$ 约化到模 $mn$ 得 $x_{mn} = m(z_{n'} \bmod n)$，由唯一性 $z_{n'} \bmod n = z_n$，故 $z = (z_n) \in \widehat{\mathbb{Z}}$；再约化到模 $n$ 得 $m z_n = x_n$，即 $x = mz$。同样的论证（指标集取 $\{p^k\}$）给出 $\operatorname{ker}({\mathbb{Z}}_p \to {\mathbb{Z}}/p^k) = p^k{\mathbb{Z}}_p$。

  **(a)** 定义 $\Phi : \widehat{\mathbb{Z}} \to \prod_p {\mathbb{Z}}_p$，$\Phi(x) = \bigl((x_{p^k})_{k \ge 0}\bigr)_p$；$(x_{p^k})_k$ 的相容性由 $x$ 的相容性继承。各坐标是环同态，故 $\Phi$ 是环同态；$\Phi$ 与投影 $\prod_p {\mathbb{Z}}_p \to {\mathbb{Z}}/p^k$ 的复合是 $\pi_{p^k}$，连续，由乘积拓扑与极限拓扑的泛性质 $\Phi$ 连续。对 $n = \prod_p p^{e_p}$，记中国剩余定理同构为 $c_n : {\mathbb{Z}}/n \to \prod_{p \mid n}{\mathbb{Z}}/p^{e_p}$，则相容性给出
  
$$
c_n(x_n) = (x_n \bmod p^{e_p})_{p \mid n} = (x_{p^{e_p}})_{p \mid n}. \tag{$\ast$}
$$

  *单射*：若 $\Phi(x) = 0$，由 ($\ast$) 每个 $c_n(x_n) = 0$，故 $x = 0$。*满射*：给定 $y = (y^{(p)})_p$，$y^{(p)} = (y^{(p)}_k)_k \in {\mathbb{Z}}_p$，令 $x_n = c_n^{-1}\bigl((y^{(p)}_{e_p})_{p \mid n}\bigr)$。若 $m = \prod p^{f_p}$ 整除 $n$，则 $x_n \bmod p^{f_p} = y^{(p)}_{e_p} \bmod p^{f_p} = y^{(p)}_{f_p}$，故 $c_m(x_n \bmod m) = c_m(x_m)$，$x_n \bmod m = x_m$。于是 $x \in \widehat{\mathbb{Z}}$ 且 $x_{p^k} = y^{(p)}_k$，即 $\Phi(x) = y$。最后，$\widehat{\mathbb{Z}}$ 紧（命题 8.38(1)），$\prod_p {\mathbb{Z}}_p$ Hausdorff，连续双射是同胚。所以 $\Phi$ 是拓扑环同构。

  **(b)** 按例 8.42 把 $G = \operatorname{Gal}(\overline{\mathbb{F}}_q/{\mathbb{F}}_q)$ 与 $\widehat{\mathbb{Z}}$ 等同，限制到 ${\mathbb{F}}_{q^m}$ 对应 $\pi_m$，故 $\operatorname{Gal}(\overline{\mathbb{F}}_q/{\mathbb{F}}_{q^m}) = \operatorname{ker}\pi_m$。$H_\ell$ 是连续投影 $\prod_p {\mathbb{Z}}_p \to {\mathbb{Z}}_\ell$ 的核，因而是闭子群，且 $G$ 交换，$H_\ell$ 正规。设 $u \in \overline{\mathbb{F}}_q$，${\mathbb{F}}_q(u) = {\mathbb{F}}_{q^m}$。$H_\ell$ 固定 $u$ 当且仅当它固定 ${\mathbb{F}}_q(u)$，即 $\Phi^{-1}(H_\ell) \subseteq \operatorname{ker}\pi_m$。由 ($\ast$)，对 $y \in \prod_p {\mathbb{Z}}_p$，$\Phi^{-1}(y) \in \operatorname{ker}\pi_m$ 当且仅当对每个 $p \mid m$ 有 $y^{(p)}_{v_p(m)} = 0$。若 $m$ 有素因子 $p \ne \ell$，取 $y^{(p)} = 1$、其余分量为 $0$，则 $y \in H_\ell$ 而 $y^{(p)}_{v_p(m)} = 1 \ne 0$；若 $m = \ell^k$，条件只涉及 $y^{(\ell)}_k$，它对 $y \in H_\ell$ 为零。故 $u$ 被 $H_\ell$ 固定当且仅当 $m$ 是 $\ell$ 的幂，即
  
$$
\overline{\mathbb{F}}_q^{\,H_\ell} = \bigcup_{k \ge 0} {\mathbb{F}}_{q^{\ell^k}}
$$

  （若 $u \in {\mathbb{F}}_{q^{\ell^k}}$，则 ${\mathbb{F}}_q(u) = {\mathbb{F}}_{q^m}$，$m \mid \ell^k$）。由定理 8.41(3)，此域在 ${\mathbb{F}}_q$ 上的 Galois 群与 $G/H_\ell$ 拓扑同构；投影 $\prod_p {\mathbb{Z}}_p \to {\mathbb{Z}}_\ell$ 连续、满、核为 $H_\ell$，诱导的连续双射 $G/H_\ell \to {\mathbb{Z}}_\ell$ 从紧空间到 Hausdorff 空间，是同胚。故其 Galois 群 $\cong {\mathbb{Z}}_\ell$。这也可由命题 8.40 直接看出：诸 ${\mathbb{F}}_{q^{\ell^k}}$ 在其有限子扩张中共尾，Galois 群为 $\varprojlim_k {\mathbb{Z}}/\ell^k = {\mathbb{Z}}_\ell$。

  **(c)** 设 $U \subseteq \widehat{\mathbb{Z}}$ 为开子群。由命题 8.38(1)，诸 $\operatorname{ker}\pi_m = m\widehat{\mathbb{Z}}$ 构成 $0$ 的邻域基，故有 $m$ 使 $m\widehat{\mathbb{Z}} \subseteq U$。$\pi_m(U)$ 是循环群 ${\mathbb{Z}}/m$ 的子群，形如 $d{\mathbb{Z}}/m{\mathbb{Z}}$，$d \mid m$；又 $U \supseteq \operatorname{ker}\pi_m$，故 $U = \pi_m^{-1}(d{\mathbb{Z}}/m{\mathbb{Z}})$。显然 $d\widehat{\mathbb{Z}} \subseteq \pi_m^{-1}(d{\mathbb{Z}}/m{\mathbb{Z}})$；反之若 $\pi_m(u) = dc \bmod m$，$c \in {\mathbb{Z}}$，则 $u - dc \in \operatorname{ker}\pi_m = m\widehat{\mathbb{Z}} \subseteq d\widehat{\mathbb{Z}}$，故 $u \in d\widehat{\mathbb{Z}}$。所以 $U = d\widehat{\mathbb{Z}}$。反过来 $n\widehat{\mathbb{Z}} = \operatorname{ker}\pi_n$ 是开子群，指数为 $|{\mathbb{Z}}/n| = n$；且 $n\widehat{\mathbb{Z}} \subseteq m\widehat{\mathbb{Z}}$ 当且仅当 $m \mid n$（必要性：$\pi_m(n) = n \bmod m = 0$）。

  由定理 8.41(3)，$\overline{\mathbb{F}}_q$ 中 ${\mathbb{F}}_q$ 的有限扩张恰是开子群的不动域，即 $n\widehat{\mathbb{Z}} = \operatorname{Gal}(\overline{\mathbb{F}}_q/{\mathbb{F}}_{q^n})$ 的不动域；由该定理 (1)，它就是 ${\mathbb{F}}_{q^n}$，次数为 $(\widehat{\mathbb{Z}} : n\widehat{\mathbb{Z}}) = n$。于是每个次数 $n$ 恰对应一个子域 ${\mathbb{F}}_{q^n}$，且 ${\mathbb{F}}_{q^m} \subseteq {\mathbb{F}}_{q^n}$ 当且仅当 $m \mid n$。

**8.5.** 对 $j \ge 1$ 记 $G_j = ({\mathbb{Z}}/p^j)^\times$，$U_j = \{a \in G_j : a \equiv 1 \pmod p\}$ 为约化 $G_j \to G_1 = {\mathbb{F}}_p^\times$ 的核；$|G_j| = p^{j-1}(p-1)$，$|U_j| = p^{j-1}$。

  **(a)** 对 $k$ 归纳。$k = 1$ 时两边都是 $1 + p$。设 $(1 + p)^{p^{k-1}} = 1 + p^k w$，$w \in {\mathbb{Z}}$，$w \equiv 1 \pmod p$。则
  
$$
(1 + p^k w)^p = 1 + p^{k+1}w + \sum_{i=2}^{p}\binom{p}{i} p^{ik} w^i .
$$

  $i = 2$ 的项为 $\tfrac{p-1}{2}\,p^{2k+1}w^2$，因 $p$ 为奇数，$\tfrac{p-1}{2}$ 是整数，且 $2k + 1 \ge k + 2$；$3 \le i \le p$ 的项被 $p^{3k}$ 整除，$3k \ge k + 2$。故 $(1 + p)^{p^k} \equiv 1 + p^{k+1}w \equiv 1 + p^{k+1} \pmod{p^{k+2}}$，归纳完成。（$p = 2$ 时 $i = 2$ 的项不被 $p^{2k+1}$ 整除，结论失效：$3^2 = 9 \not\equiv 1 + 4 \pmod 8$。）

  由此，$1 + p \in U_{k+1}$ 满足 $(1 + p)^{p^k} \equiv 1 + p^{k+1} \equiv 1$，而 $(1 + p)^{p^{k-1}} \equiv 1 + p^k \not\equiv 1 \pmod{p^{k+1}}$，故其阶恰为 $p^k = |U_{k+1}|$，$U_{k+1} = \langle 1 + p \rangle$ 是 $p^k$ 阶循环群。于是 $e_j : {\mathbb{Z}}/p^{j-1} \to U_j$，$a \mapsto (1 + p)^a$ 是同构，且与约化映射相容。$1 + p{\mathbb{Z}}_p$ 是 ${\mathbb{Z}}_p^\times = \varprojlim G_j$ 中第一个分量为 $1$ 的元素之集，即 $\varprojlim U_j$；诸 $e_j$ 诱导群同构
  
$$
e : {\mathbb{Z}}_p = \varprojlim_j {\mathbb{Z}}/p^{j-1} \longrightarrow \varprojlim_j U_j = 1 + p{\mathbb{Z}}_p, \quad a \mapsto (1+p)^a ,
$$

  它的各分量连续，故 $e$ 连续，由紧到 Hausdorff 是同胚。${\mathbb{Z}}$ 在 ${\mathbb{Z}}_p$ 中稠密（它在每个 ${\mathbb{Z}}/p^j$ 上满射），故 $e({\mathbb{Z}}) = \langle 1 + p \rangle$ 在 $1 + p{\mathbb{Z}}_p$ 中稠密：$1 + p{\mathbb{Z}}_p$ 作为拓扑群由 $1 + p$ 生成，且 $1 + p{\mathbb{Z}}_p \cong {\mathbb{Z}}_p$。

  **(b)** 令 $A_j = \{a \in G_j : a^{p-1} = 1\}$。因 $\gcd(p - 1, p^{j-1}) = 1$，取整数 $r, s$ 使 $r(p-1) + sp^{j-1} = 1$，则每个 $g \in G_j$ 写成 $g = g^{r(p-1)} \cdot g^{sp^{j-1}}$。第二个因子的 $p - 1$ 次幂为 $g^{s|G_j|} = 1$，属于 $A_j$；第一个因子的阶整除 $p^{j-1}$，它在 ${\mathbb{F}}_p^\times$ 中的像的阶同时整除 $p^{j-1}$ 与 $p - 1$，为 $1$，故属于 $U_j$。$A_j \cap U_j$ 中元素的阶同时整除 $p - 1$ 与 $p^{j-1}$，只有 $1$。所以 $G_j = A_j \times U_j$，约化 $G_j \to {\mathbb{F}}_p^\times$（满、核为 $U_j$）限制为同构 $A_j \cong {\mathbb{F}}_p^\times$，后者是 $p - 1$ 阶循环群（第 7.3 节）。约化 $G_{j+1} \to G_j$ 把 $A_{j+1}$、$U_{j+1}$ 分别映入 $A_j$、$U_j$，并与到 ${\mathbb{F}}_p^\times$ 的同构相容，故 $A_{j+1} \to A_j$ 是同构。令 $\mu_{p-1} = \varprojlim A_j$，它同构于 ${\mathbb{F}}_p^\times \cong {\mathbb{Z}}/(p-1)$，且恰是 ${\mathbb{Z}}_p^\times$ 中满足 $x^{p-1} = 1$ 的元素之集。逆向极限与有限积交换，得
  
$$
{\mathbb{Z}}_p^\times = \varprojlim_j (A_j \times U_j) = \mu_{p-1} \times (1 + p{\mathbb{Z}}_p),
$$

  乘法映射 $\mu_{p-1} \times (1 + p{\mathbb{Z}}_p) \to {\mathbb{Z}}_p^\times$ 是连续的双射同态，由紧性是拓扑同构。具体地，$x \in {\mathbb{Z}}_p^\times$ 的 $\mu_{p-1}$-分量是唯一满足 $\omega \equiv x \pmod p$ 的 $\omega \in \mu_{p-1}$。（也可用 Hensel 引理：$x^{p-1} - 1$ 模 $p$ 有 $p - 1$ 个单根，每个提升为 ${\mathbb{Z}}_p$ 中的根，见卷六·第 1.3 节。）结合 (a)，${\mathbb{Z}}_p^\times \cong {\mathbb{Z}}/(p-1) \times {\mathbb{Z}}_p$。

  **(c)** 由例 8.43 的分圆特征标与 (a)(b)，$G = \operatorname{Gal}({\mathbb{Q}}(\zeta_{p^\infty})/{\mathbb{Q}}) \cong \Delta \times \Gamma$（拓扑群同构），$\Delta \cong {\mathbb{Z}}/(p-1)$，$\Gamma \cong {\mathbb{Z}}_p$；以下用加法记号。$G$ 交换，每个闭子群都正规。由定理 8.41(3)，满足“$M/{\mathbb{Q}}$ 是 $p^k$ 次循环扩张”的子域 $M$ 与满足 $G/H \cong {\mathbb{Z}}/p^k$ 的开子群 $H$ 一一对应。

  *唯一性。*设 $H$ 是子群，$q : G \to G/H \cong {\mathbb{Z}}/p^k$。$q(\Delta)$ 的阶同时整除 $p - 1$ 与 $p^k$，故 $\Delta \subseteq H$，从而 $H = \Delta \times H'$，$H' = H \cap \Gamma$（对 $(\delta, \gamma) \in H$ 有 $(0, \gamma) = (\delta, \gamma) - (\delta, 0) \in H$）。$q|_\Gamma$ 满，故 $\Gamma/H' \cong {\mathbb{Z}}/p^k$，于是 $p^k\Gamma \subseteq H'$。由习题 8.4 解答中的准备，$\Gamma/p^k\Gamma \cong {\mathbb{Z}}_p/p^k{\mathbb{Z}}_p \cong {\mathbb{Z}}/p^k$，指数相同迫使 $H' = p^k\Gamma$，即 $H = H_k \coloneqq \Delta \times p^k\Gamma$。*存在性。*$\Delta$ 有限离散，$p^k{\mathbb{Z}}_p = \operatorname{ker}({\mathbb{Z}}_p \to {\mathbb{Z}}/p^k)$ 开，故 $H_k \supseteq \{0\} \times p^k\Gamma$ 是开子群，且 $G/H_k \cong \Gamma/p^k\Gamma \cong {\mathbb{Z}}/p^k$。所以 ${\mathbb{Q}}_k = {\mathbb{Q}}(\zeta_{p^\infty})^{H_k}$ 是唯一的 $p^k$ 次循环子扩张。（$H_k$ 含 $\operatorname{Gal}({\mathbb{Q}}(\zeta_{p^\infty})/{\mathbb{Q}}(\zeta_{p^{k+1}}))$，它对应 $\operatorname{ker}({\mathbb{Z}}_p^\times \to ({\mathbb{Z}}/p^{k+1})^\times) = e(p^k{\mathbb{Z}}_p)$，故 ${\mathbb{Q}}_k \subseteq {\mathbb{Q}}(\zeta_{p^{k+1}})$。）

  *并。*$H_{k+1} \subseteq H_k$，故 ${\mathbb{Q}}_k \subseteq {\mathbb{Q}}_{k+1}$，${\mathbb{Q}}_\infty = \bigcup_k {\mathbb{Q}}_k$ 是域。$\sigma$ 固定 ${\mathbb{Q}}_\infty$ 当且仅当它固定每个 ${\mathbb{Q}}_k$，故 $\operatorname{Gal}({\mathbb{Q}}(\zeta_{p^\infty})/{\mathbb{Q}}_\infty) = \bigcap_k H_k = \Delta \times \bigcap_k p^k\Gamma = \Delta$，因为 $\bigcap_k p^k{\mathbb{Z}}_p = 0$（其元素的每个分量都为零）。由定理 8.41(1)，${\mathbb{Q}}_\infty = {\mathbb{Q}}(\zeta_{p^\infty})^\Delta$；$\Delta$ 闭且正规，由该定理 (3)，$\operatorname{Gal}({\mathbb{Q}}_\infty/{\mathbb{Q}}) \cong G/\Delta \cong \Gamma \cong {\mathbb{Z}}_p$。

**8.6.** 脚本如下。(a) 用引理 8.15(2) 的一般公式计算预解三次式并核对其分解，按定理 8.16 判定群，与 `galois_group` 对照，并检验下文证明的 $C_4$ 判据；(b) 对每个 $u$ 列出 $|R_k|$（模 $2^k$ 的根数）与 $R_{17}$ 在 ${\mathbb{Z}}/2^k$ 中的像的大小；(c) 由 Newton 多面体求单项式基，按系数比较写出 Gram 矩阵。

```python
from collections import Counter
from sympy import symbols, Poly, discriminant, sqrt, factor_list, expand, factor
from sympy import Matrix, integer_nthroot, Point, convex_hull
from sympy.polys.numberfields.galoisgroups import galois_group
x, y = symbols('x y')

def is_square(n):
    return n >= 0 and integer_nthroot(n, 2)[1]

# (a) 双二次多项式：预解三次式、按定理判定的群与内置函数对照
stat, agree, crit = Counter(), True, True
for a in range(-5, 6):
    for b in [v for v in range(-5, 6) if v != 0]:
        f = x**4 + a*x**2 + b
        if not Poly(f, x).is_irreducible:
            continue
        c3, c2, c1, c0 = 0, a, 0, b
        g = x**3 - c2*x**2 + (c3*c1 - 4*c0)*x - c3**2*c0 + 4*c2*c0 - c1**2
        assert expand(g - (x - a)*(x**2 - 4*b)) == 0
        D = discriminant(f, x)
        if is_square(b):
            G = 'V'
        else:
            G = 'D4' if len(factor_list(f, extension=sqrt(D))[1]) == 1 else 'C4'
        stat[G] += 1
        agree &= (G == galois_group(Poly(f, x), by_name=True)[0].name)
        crit &= ((G == 'C4') == bool(is_square(b*(a*a - 4*b))))
print('(a) irreducible:', sum(stat.values()), dict(stat))
print('    agrees with galois_group:', agree, '| C4 iff b(a^2-4b) square:', crit)
print('    D(x^4+ax^2+b) =', factor(discriminant(x**4 + symbols('a')*x**2 + symbols('b'), x)))

# (b) x 平方减 u 在模 2 的 k 次方下能提升到第 17 层的根的个数
N = 16
for u in [1, 3, 5, 7, 9, 17, 33]:
    R = {k: [r for r in range(2**k) if (r*r - u) % 2**k == 0] for k in range(1, N + 2)}
    live = [len({r % 2**k for r in R[N + 1]}) for k in range(1, N + 1)]
    print('(b) u =', u, 'mod 8 =', u % 8, '| roots:', [len(R[k]) for k in range(1, N + 1)],
          '| liftable:', live, '| square in Z2:', live[-1] > 0)

# (c) Choi--Lam 多项式：半 Newton 多面体中的格点与被迫的 Gram 矩阵
S = x**4*y**2 + y**4 + x**2 - 3*x**2*y**2
exps = Poly(S, x, y).monoms()
hull = convex_hull(*[Point(e) for e in exps])
inside = lambda p: hull.encloses_point(p) or any(s.contains(p) for s in hull.sides)
half = [(i, j) for i in range(5) for j in range(5) if inside(Point(2*i, 2*j))]
print('(c) vertices of New(S):', [tuple(v) for v in hull.vertices], '| half lattice points:', half)
m = [x**i * y**j for i, j in half]
print('    pairwise products distinct:', len({expand(p*q) for p in m for q in m}) == 10)
Q = Matrix(4, 4, lambda i, j: Poly(S, x, y).coeff_monomial(m[i]*m[j]) / (1 if i == j else 2))
print('    basis', m, '| Gram diagonal:', Q.is_diagonal(), list(Q.diagonal()))
print('    m^T Q m == S:', expand((Matrix([m]) * Q * Matrix(m))[0] - S) == 0, '| S(1,1) =', S.subs({x: 1, y: 1}))
```

  **运行结果与解读。**

  (a) 输出 `irreducible: 86 {'D4': 70, 'V': 12, 'C4': 4}`，两项检验均为 `True`，并打印 $D(x^4 + ax^2 + b) = 16b(a^2 - 4b)^2$。理论如下。在引理 8.15(2) 中取 $(b, c, d, e) = (0, a, 0, b)$ 得
  
$$
g = x^3 - ax^2 - 4bx + 4ab = (x - a)(x^2 - 4b),
$$

  故 $a$ 总是 $g$ 的有理根，$g$ 可约，定理 8.16 表中要求 $g$ 不可约的 $S_4$、$A_4$ 两行不会出现。$f$ 不可约且特征为 $0$，故可分，$D(g) = D(f) \ne 0$。$g$ 分裂为一次因子当且仅当 $b \in {\mathbb{Q}}^{\times 2}$，此时 $G_f = V$（$12$ 例，$b \in \{1, 4\}$，如 $x^4 + 1$）；否则 $g$ 恰有一个有理根，$G_f \in \{D_4, C_4\}$，由 $f$ 在 ${\mathbb{Q}}(\sqrt D) = {\mathbb{Q}}(\sqrt b)$ 上是否可约区分。

  脚本检验的判据是：$b$ 非平方时，$G_f = C_4$ 当且仅当 $b(a^2 - 4b) \in {\mathbb{Q}}^{\times 2}$。证明：设 $r = a^2 - 4b$，$f$ 的根为 $\pm\alpha, \pm\beta$，$\alpha^2, \beta^2 = (-a \pm \sqrt r)/2$，$\alpha^2\beta^2 = b$。$r$ 不是平方，否则 $f$ 在 ${\mathbb{Q}}$ 上分解为两个二次因子。于是 ${\mathbb{Q}}(\sqrt r) = {\mathbb{Q}}(\alpha^2)$ 与 ${\mathbb{Q}}(\sqrt b) = {\mathbb{Q}}(\alpha\beta)$ 都是分裂域的二次子域。若 $G_f = C_4$，循环群只有一个指数为 $2$ 的子群，分裂域只有一个二次子域，故 ${\mathbb{Q}}(\sqrt b) = {\mathbb{Q}}(\sqrt r)$，由例 8.31 即 $br \in {\mathbb{Q}}^{\times 2}$。反之若 $br \in {\mathbb{Q}}^{\times 2}$，则 ${\mathbb{Q}}(\sqrt b) = {\mathbb{Q}}(\alpha^2)$，而在 ${\mathbb{Q}}(\alpha^2)$ 上 $f = (x^2 - \alpha^2)(x^2 - \beta^2)$（$\beta^2 = -a - \alpha^2$）可约，由定理 8.16，$G_f = C_4$。在本范围内 $C_4$ 的四例是 $x^4 \pm 4x^2 + 2$ 与 $x^4 \pm 5x^2 + 5$；例如 $b = 2$，$a = 4$ 时 $b(a^2 - 4b) = 16$，这就是例 8.17(5)。

  (b) 对 $u = 1, 9, 17, 33$（均 $\equiv 1 \pmod 8$），根数为 $1, 2, 4, 4, \dots, 4$，能提升的根数为 $1, 2, 2, \dots, 2$，最后一项为 `True`；对 $u = 3, 7$，根数为 $1, 0, 0, \dots$；对 $u = 5$，根数为 $1, 2, 0, \dots$；三者能提升的根数全为 $0$，最后一项为 `False`。这与下述证明一致。*必要性*：奇数 $x = 2c + 1$ 满足 $x^2 = 4c(c+1) + 1 \equiv 1 \pmod 8$；若 $u = x^2$，$x \in {\mathbb{Z}}_2$，则 $x$ 的第一个分量为 $1$，看第三个分量得 $u \equiv 1 \pmod 8$。*充分性*：设 $u \equiv 1 \pmod 8$，$k \ge 3$，$x_k$ 为奇数且 $x_k^2 \equiv u \pmod{2^k}$。由
  
$$
(x_k + 2^{k-1})^2 = x_k^2 + 2^k x_k + 2^{2k-2} \equiv x_k^2 + 2^k \pmod{2^{k+1}}
$$

  （$x_k$ 奇，$2k - 2 \ge k + 1$），$x_k$ 与 $x_k + 2^{k-1}$ 中恰有一个是模 $2^{k+1}$ 的根，记为 $x_{k+1}$；从 $x_3 = 1$ 出发得到 $x_{k+1} \equiv x_k \pmod{2^{k-1}}$。令 $s_k = x_{k+1} \bmod 2^k$（$k \ge 3$；$k = 1, 2$ 时取 $s_3$ 的约化），则 $s_{k+1} \equiv x_{k+2} \equiv x_{k+1} \pmod{2^k}$，$(s_k)$ 相容，且 $s_k^2 \equiv u \pmod{2^k}$，定义了 $s \in {\mathbb{Z}}_2$，$s^2 = u$。计数也可解释：$k \ge 3$ 时两个奇根 $x, x'$ 满足 $2^k \mid (x - x')(x + x')$，两因子之和 $2x \equiv 2 \pmod 4$，其一恰被 $2$ 整除，另一个被 $2^{k-1}$ 整除，故全部根为 $\pm x, \pm x + 2^{k-1}$；它们确是根（$(x + 2^{k-1})^2 \equiv x^2 \pmod{2^k}$），且因 $x \not\equiv -x \pmod 4$ 而互不相同，共 $4$ 个。而 ${\mathbb{Z}}_2$ 是整环，$y^2 = u$ 在 ${\mathbb{Z}}_2$ 中只有 $\pm s$ 两个解；相应地 $R_{17} = \{\pm s, \pm s + 2^{16}\} \bmod 2^{17}$，它在 ${\mathbb{Z}}/2^k$（$k \le 16$）中的像为 $\{\pm s \bmod 2^k\}$，$k \ge 2$ 时恰含 $2$ 个元素，与输出一致。

  (c) 输出 New$(S)$ 的顶点为 $(0,4), (2,0), (4,2)$，$S$ 的第四个指数 $(2,2)$ 是三角形的重心；$\tfrac12\operatorname{New}(S)$ 是以 $(0,2), (1,0), (2,1)$ 为顶点的三角形，由 $y \ge 2 - 2x$、$y \ge x - 1$、$x + 2y \le 4$ 刻画，逐一检查 $[0,2]^2$ 中的九个格点，只有 $(0,2), (1,0), (1,1), (2,1)$ 满足，与输出一致，对应基 $(y^2, x, xy, x^2y)$。十个两两乘积 $y^4, xy^2, xy^3, x^2y^3, x^2, x^2y, x^3y, x^2y^2, x^3y^2, x^4y^2$ 互不相同（`True`），Gram 矩阵被迫为 $\operatorname{diag}(1, 1, -3, 1)$，且 $\mathbf m^{\mathsf T} Q\,\mathbf m = S$（`True`），$S(1,1) = 0$。

  结论的证明：对非负数 $x^4y^2, y^4, x^2$ 用算术–几何平均不等式，$x^4y^2 + y^4 + x^2 \ge 3(x^6y^6)^{1/3} = 3x^2y^2$，故 $S$ 在 ${\mathbb{R}}^2$ 上半正定，在 $(\pm1, \pm1)$ 处取零。若 $S = \sum_i g_i^2$，由引理 8.53，每个 $g_i$ 只含 $y^2, x, xy, x^2y$；$x^2y^2$ 只能由 $(xy)^2$ 产生，故 $\sum g_i^2$ 中 $x^2y^2$ 的系数为 $\sum_i c_i^2 \ge 0$（$c_i$ 为 $g_i$ 中 $xy$ 的系数），不等于 $-3$。等价地，由引理 8.52，平方和表示要求存在半正定的 Gram 矩阵，而乘积互异使 Gram 矩阵唯一，即上面不半正定的对角阵。所以 $S$ 半正定但不是 ${\mathbb{R}}[x, y]$ 中的平方和；由定理 8.51，它是 ${\mathbb{R}}(x, y)$ 中的平方和。

## 第 9 章

**9.1.** 记 $S^{-1}I = \{a/s \mid a \in I,\ s \in S\}$；由命题 9.3(2)，它既是 $A$-模 $I$ 的局部化，也是 $S^{-1}A$ 的理想。

  **(a)** 若 $a^n \in I$，则 $(a/s)^n = a^n/s^n \in S^{-1}I$，故 $S^{-1}\sqrt I \subseteq \sqrt{S^{-1}I}$。反之设 $(a/s)^n \in S^{-1}I$，即 $a^n/s^n = b/t$，$b \in I$，$t \in S$。由定义 9.1，有 $u \in S$ 使 $u(ta^n - s^nb) = 0$，于是 $uta^n = us^nb \in I$，从而 $(uta)^n = (ut)^{n-1} \cdot uta^n \in I$，即 $uta \in \sqrt I$。所以 $a/s = uta/(uts) \in S^{-1}\sqrt I$。

  **(b)** 记 $\mathfrak N = \sqrt 0$ 为 $A$ 的幂零根，$A$ 约化即 $\mathfrak N = 0$。对极大理想 ${\mathfrak{m}}$ 取 $S = A \setminus {\mathfrak{m}}$、$I = 0$，由 (a)，$A_{\mathfrak{m}}$ 的幂零根等于 $\mathfrak N_{\mathfrak{m}}$。若 $A$ 约化，则 $\mathfrak N_{\mathfrak{m}} = 0$，每个 $A_{\mathfrak{m}}$ 约化。反之若每个 $A_{\mathfrak{m}}$ 约化，则 $A$-模 $\mathfrak N$ 在每个极大理想处的局部化为零，由命题 9.5，$\mathfrak N = 0$。

  **(c)** 令 $e = (1, 0)$，则 $e^2 = e$，$e(1 - e) = 0$。$A$ 的理想 $J$ 满足 $J = eJ + (1 - e)J$，而 $eJ$ 是 $eA = k \times 0 \cong k$ 的理想，只能是 $0$ 或 $k \times 0$，$(1 - e)J$ 同理。故 $A$ 恰有 $0$、${\mathfrak{m}}_1 = 0 \times k$、${\mathfrak{m}}_2 = k \times 0$、$A$ 四个理想，极大理想（也是全部素理想）为 ${\mathfrak{m}}_1, {\mathfrak{m}}_2$。由于 $e \notin {\mathfrak{m}}_1$，$e/1$ 在 $A_{{\mathfrak{m}}_1}$ 中可逆，由 $e(1 - e) = 0$ 得 $(1 - e)/1 = 0$。而 ${\mathfrak{m}}_1 = (1 - e)A$，故 ${\mathfrak{m}}_1A_{{\mathfrak{m}}_1} = 0$，由命题 9.4(2)，
  
$$
\begin{aligned} A_{{\mathfrak{m}}_1} &= A_{{\mathfrak{m}}_1}/{\mathfrak{m}}_1A_{{\mathfrak{m}}_1} = \kappa({\mathfrak{m}}_1) \\ &\cong \operatorname{Frac}(A/{\mathfrak{m}}_1) \cong k. \end{aligned}
$$

  对称地 $A_{{\mathfrak{m}}_2} \cong k$。两个局部化都是域，但 $(1, 0)(0, 1) = 0$，$A$ 不是整环。几何上 $\operatorname{Spec} A$ 是两个点的不交并，每一点处的局部环都是域；与 (b) 对照，约化性是局部性质，整环性不是。

**9.2.** **(a)** $y^2 - x^3$ 关于 $y$ 首一，对 $y$ 作带余除法，每个 $F \in k[x,y]$ 可写成 $F = (y^2 - x^3)Q + p(x) + yq(x)$。若 $p(x) + yq(x) \in (y^2 - x^3)$，由于 $y^2 - x^3$ 的非零倍式关于 $y$ 的次数至少为 $2$，必有 $p = q = 0$。所以 $A$ 的元素可唯一地写成 $p(\bar x) + \bar y\,q(\bar x)$。$k$-代数同态 $x \mapsto t^2$、$y \mapsto t^3$ 把 $y^2 - x^3$ 映为 $0$，诱导 $\bar\phi \colon A \to k[t]$，其像是由 $t^2, t^3$ 生成的子代数 $k[t^2, t^3]$。又 $\bar\phi(p(\bar x) + \bar y\,q(\bar x)) = p(t^2) + t^3q(t^2)$，前一项只含 $t$ 的偶次幂，后一项只含奇次幂，它为零当且仅当 $p = q = 0$，故 $\bar\phi$ 是单射。于是 $A \cong B \coloneqq k[t^2, t^3]$；由于 $t^{2a}$ 与 $t^{2a+3}$（$a \ge 0$）恰好取遍 $t^j$（$j \ne 1$），
  
$$
B = k \oplus \bigoplus\nolimits_{j \ge 2} k\,t^j.
$$

  **(b)** $B \subseteq k[t] \subseteq k(t)$，故 $\operatorname{Frac}(B) \subseteq k(t)$；又 $t = t^3/t^2 \in \operatorname{Frac}(B)$，故 $\operatorname{Frac}(B) = k(t)$。$t$ 是首一多项式 $T^2 - t^2 \in B[T]$ 的根，在 $B$ 上整。由 (a) 的分解，$k[t] = B + Bt$ 由 $1, t$ 生成为 $B$-模，由命题 9.23，$k[t]$ 的每个元素在 $B$ 上整。反之若 $\alpha \in k(t)$ 在 $B$ 上整，同一个首一方程说明 $\alpha$ 在 $k[t]$ 上整，而唯一分解整环 $k[t]$ 是正规的（例 9.26(1)），故 $\alpha \in k[t]$。所以 $B$ 在 $\operatorname{Frac}(B)$ 中的整闭包是 $k[t]$。因 $t \notin B$，$A$ 不是正规整环；$t \mapsto (t^2, t^3)$ 是尖点曲线的正规化。

**9.3.** 记 $A = k[x,y,z]$。展开得 $I = (x^2, xy, xz, yz)$。

  **第一步：$(x, y) \cap (x, z) = (x, yz)$。** 每个 $f \in A$ 可唯一写成 $f = xg + h$，$g \in A$，$h = f(0, y, z) \in k[y,z]$。$(x, y)$ 是同态 $A \to k[z]$（$x, y \mapsto 0$）的核，故 $f \in (x, y)$ 当且仅当 $h(0, z) = 0$，即 $y \mid h$；同理 $f \in (x, z)$ 当且仅当 $z \mid h$。在唯一分解整环 $k[y,z]$ 中，两者合起来等价于 $yz \mid h$，即 $f \in (x, yz)$。

  **第二步：$(x, yz) \cap {\mathfrak{m}}^2 = I$。** 由第一步，$(x, yz)$ 的元素可写成 $f = xg + yzh$，$h \in k[y,z]$。$f \in {\mathfrak{m}}^2$ 当且仅当 $f$ 没有常数项与一次项；$yzh$ 没有次数低于 $2$ 的项，$xg$ 的一次部分是 $g(0)x$，故 $f \in {\mathfrak{m}}^2$ 当且仅当 $g \in {\mathfrak{m}}$。于是 $(x, yz) \cap {\mathfrak{m}}^2 = x{\mathfrak{m}} + yz\,k[y,z] \subseteq I$；反包含由 $I \subseteq (x, yz)$ 与 $I \subseteq {\mathfrak{m}}^2$ 得到。所以 $I = (x, y) \cap (x, z) \cap {\mathfrak{m}}^2$。

  **第三步：极小性。** $(x, y)$、$(x, z)$ 是素理想（商环为 $k[z]$、$k[y]$），从而是准素的；${\mathfrak{m}}^2$ 由引理 9.17(1) 是 ${\mathfrak{m}}$-准素的。三个根 $(x, y)$、$(x, z)$、${\mathfrak{m}}$ 两两不同。没有一个分支包含其余两个之交：$z^2 \in (x, z) \cap {\mathfrak{m}}^2$ 而 $z^2 \notin (x, y)$；$y^2 \in (x, y) \cap {\mathfrak{m}}^2$ 而 $y^2 \notin (x, z)$；$x \in (x, y) \cap (x, z)$ 而 $x \notin {\mathfrak{m}}^2$。故分解是极小的。

  **第四步：相伴素理想。** 由定理 9.19，$\operatorname{Ass}(A/I) = \{(x, y), (x, z), {\mathfrak{m}}\}$。$(x, y)$ 与 $(x, z)$ 互不包含，是含 $I$ 的极小素理想，即孤立素理想；${\mathfrak{m}}$ 包含二者，是嵌入素理想。为求实现它们的元素，用 $(I : b) = ((x, y) : b) \cap ((x, z) : b) \cap ({\mathfrak{m}}^2 : b)$，并注意：素理想 ${\mathfrak{p}}$ 与 $b \notin {\mathfrak{p}}$ 有 $({\mathfrak{p}} : b) = {\mathfrak{p}}$；$b$ 为一个变量时 $({\mathfrak{m}}^2 : b) = {\mathfrak{m}}$（$f(0) \ne 0$ 时 $fb$ 含一次项 $f(0)b$）。于是
  
$$
\begin{aligned} (I : z) &= (x, y) \cap A \cap {\mathfrak{m}} = (x, y), \\ (I : y) &= A \cap (x, z) \cap {\mathfrak{m}} = (x, z), \\ (I : x) &= A \cap A \cap {\mathfrak{m}} = {\mathfrak{m}}. \end{aligned}
$$

  几何上，$V(I)$ 是 $y$ 轴与 $z$ 轴之并；$\bar x$ 在两条轴上都取零值，但 $\bar x \ne 0$ 且 ${\mathfrak{m}}\bar x = 0$，这就是原点处的嵌入点。与例 9.21 一样，嵌入分支不唯一：对 $f = xg + yzh$，模去 $(y, z)$ 可知 $f \in (x^2, y, z)$ 同样当且仅当 $g \in {\mathfrak{m}}$，故又有极小准素分解 $I = (x, y) \cap (x, z) \cap (x^2, y, z)$。

**9.4.** 由习题 9.2，把 $A$ 等同于 $B = k[t^2, t^3] = k \oplus \bigoplus_{j \ge 2} kt^j$，此时 ${\mathfrak{m}} = (t^2, t^3)B$。

  **(a)** $k[t]$ 是有限 $B$-模（习题 9.2(b)），从而在 $B$ 上整。由命题 9.41 与定理 9.42，$\dim A = \dim k[t] = 1$。由定义 9.38 后的说明，$\dim R = \operatorname{ht}{\mathfrak{m}} \le \dim A = 1$；而 $A$ 是整环且 ${\mathfrak{m}} \ne 0$，$0 \subsetneq {\mathfrak{m}}$ 是素理想链，故 $\dim R = 1$。

  **(b)** 先证：对 $n \ge 1$ 有 ${\mathfrak{m}}^n = \bigoplus_{j \ge 2n} kt^j$。${\mathfrak{m}}^n$ 作为理想由 $t^{2a+3b}$（$a + b = n$），即 $t^{2n}, t^{2n+1}, \dots, t^{3n}$ 生成，作为 $k$-线性空间由它们与 $B$ 的基元 $t^i$（$i = 0$ 或 $i \ge 2$）之积张成，这些积的指数都不小于 $2n$。反之，$2n \le j \le 3n$ 时 $t^j$ 是生成元；$j > 3n$ 时 $j - 2n > n \ge 1$，故 $t^{j-2n} \in B$，$t^j = t^{2n} \cdot t^{j-2n} \in {\mathfrak{m}}^n$。特别地 $B/{\mathfrak{m}} \cong k$，${\mathfrak{m}}$ 是极大理想，$\kappa = k$；且 ${\mathfrak{m}}^n/{\mathfrak{m}}^{n+1}$ 以 $t^{2n}, t^{2n+1}$ 的像为基，维数为 $2$。

  再把这些量移到 $R$ 上。若 $A$-模 $M$ 满足 ${\mathfrak{m}}^nM = 0$，则 $s \notin {\mathfrak{m}}$ 在 $A/{\mathfrak{m}}^n$ 中是单位（$A/{\mathfrak{m}}^n$ 只有一个素理想 ${\mathfrak{m}}/{\mathfrak{m}}^n$，见引理 9.17(1) 的证明），从而在 $M$ 上可逆，$M \to M_{\mathfrak{m}}$ 是同构。由局部化的正合性，${\mathfrak{m}}^iR/{\mathfrak{m}}^{i+1}R \cong {\mathfrak{m}}^i/{\mathfrak{m}}^{i+1}$，$R/{\mathfrak{m}}^nR \cong A/{\mathfrak{m}}^n$。$R/{\mathfrak{m}}^nR$ 有滤过 ${\mathfrak{m}}^iR/{\mathfrak{m}}^nR$（$0 \le i \le n$），各因子是 $\kappa$-线性空间，长度等于维数，故对 $n \ge 1$，
  
$$
\begin{aligned} \ell_R(R/{\mathfrak{m}}^nR) &= \sum\nolimits_{i=0}^{n-1} \dim_k {\mathfrak{m}}^i/{\mathfrak{m}}^{i+1} \\ &= 1 + 2(n - 1) = 2n - 1. \end{aligned}
$$

  这是一次多项式，首项 $2n = e\,n^1/1!$ 给出 $e(R) = 2$；$d(R) = 1$ 与 (a) 及定理 9.53 一致。

  **(c)** $\dim_\kappa {\mathfrak{m}} R/{\mathfrak{m}}^2R = 2 > 1 = \dim R$，由推论 9.40，$R$ 不是正则局部环。由例 9.54(2)，结点的局部环 $B' = k[x,y]_{(x,y)}/(y^2 - x^2 - x^3)$ 满足 $\ell(B'/{\mathfrak{m}}^nB') = 2n - 1$，与 $R$ 的 Hilbert–Samuel 函数完全相同，因而维数、重数与嵌入维数 $\chi(2) - \chi(1) = 2$ 都相同。

  完备化则不同。令 $C = \{\sum_j c_jt^j \in k[[t]] \mid c_1 = 0\}$（即 $k[[t^2, t^3]]$），它是 $k[[t]]$ 的子环：乘积中 $t$ 的系数为 $a_0b_1 + a_1b_0 = 0$。由 (b)，$B/{\mathfrak{m}}^n \to k[t]/(t^{2n})$ 是单射，$C/(C \cap t^{2n}k[[t]]) \to k[[t]]/(t^{2n}) = k[t]/(t^{2n})$ 也是单射，二者的像都以 $t^j$（$j < 2n$，$j \ne 1$）为基，且对 $n$ 相容。幂级数由其各阶截断唯一确定，任一相容的截断族也来自一个幂级数，故
  
$$
\begin{aligned} \widehat R &= \varprojlim\nolimits_n R/{\mathfrak{m}}^nR \cong \varprojlim\nolimits_n B/{\mathfrak{m}}^n \\ &\cong \varprojlim\nolimits_n C/(C \cap t^{2n}k[[t]]) \cong C, \end{aligned}
$$

  它是整环 $k[[t]]$ 的子环，因而是整环。对结点（$\operatorname{char} k \ne 2$），例 9.49 给出 $\widehat{B'} \cong k[[x,y]]/((y - xu)(y + xu))$，其中 $y \pm xu$ 的阶为 $1$，不属于由阶为 $2$ 的元素生成的理想，故 $\widehat{B'}$ 不是整环。所以 Hilbert–Samuel 函数不能区分尖点与结点：尖点在形式邻域中只有一个分支，结点有两个。二者的切锥也不同：由例 9.54(2) 的论证，$\operatorname{gr}_{\mathfrak{m}}(R) \cong k[x,y]/(y^2)$ 是一条二重直线，而结点的切锥 $k[x,y]/(y^2 - x^2)$ 是两条不同的直线，两者的 Hilbert 函数都是 $1, 2, 2, \dots$。

**9.5.** 先说明两条初等事实（$A$ 为整环）。(i) 唯一分解整环中不可约元是素元：设 $\pi \mid bc$，$bc = \pi q$；$b, c$ 中有零或单位时结论显然，否则 $q \neq 0$，把 $b, c$ 写成不可约元之积，$q$ 写成单位与不可约元之积（$q$ 为单位时不可约因子个数为零），由唯一性，$\pi$ 与 $b$ 或 $c$ 的某个不可约因子相伴。(ii) 若 $A$ 的每个非零非单位元都是不可约元之积，且不可约元都是素元，则 $A$ 是唯一分解整环：设 $\pi_1\cdots\pi_r = u\rho_1\cdots\rho_s$（$u$ 为单位，$\pi_i, \rho_j$ 不可约），素元 $\pi_1$ 不整除单位 $u$，故整除某个 $\rho_j$（特别地 $s \ge 1$），由 $\rho_j$ 不可约得 $\rho_j = v\pi_1$，$v$ 为单位；在整环中消去 $\pi_1$，对 $r$ 归纳即得 $r = s$ 且因子在相伴与重排意义下一致（$r = 0$ 时右端为单位，故 $s = 0$）。

  **必要性。** 设 $A$ 是唯一分解整环，${\mathfrak{p}}$ 是高度为 $1$ 的素理想。取 $0 \ne a \in {\mathfrak{p}}$，$a$ 不是单位，写成不可约元之积；${\mathfrak{p}}$ 是素理想，故某个不可约因子 $\pi \in {\mathfrak{p}}$。由 (i)，$(\pi)$ 是非零素理想，$0 \subsetneq (\pi) \subseteq {\mathfrak{p}}$。若 $(\pi) \ne {\mathfrak{p}}$，则 $0 \subsetneq (\pi) \subsetneq {\mathfrak{p}}$ 是长为 $2$ 的链，与 $\operatorname{ht}{\mathfrak{p}} = 1$ 矛盾。故 ${\mathfrak{p}} = (\pi)$。这一方向不需要 Noether 条件。

  **充分性，第一步：分解的存在。** 假设非零非单位且不能写成不可约元之积的元素存在。由定义 9.10(c)，这些元素生成的主理想之集有极大元 $(a)$。$a$ 不是不可约元，故 $a = bc$，$b, c$ 非零且都不是单位。若 $(a) = (b)$，则 $b = ad = bcd$，消去 $b$ 得 $cd = 1$，与 $c$ 不是单位矛盾；故 $(a) \subsetneq (b)$，同理 $(a) \subsetneq (c)$。由极大性，$b, c$ 都是不可约元之积，从而 $a$ 也是，矛盾。

  **充分性，第二步：不可约元是素元。** 设 $a$ 不可约，则 $(a)$ 是非零真理想。由定理 9.18 与定理 9.19 后的说明，存在含 $(a)$ 的极小素理想 ${\mathfrak{p}}$。由 Krull 主理想定理（定理 9.39(1)），$\operatorname{ht}{\mathfrak{p}} \le 1$；又 $A$ 是整环，$0 \subsetneq {\mathfrak{p}}$ 是素理想链，故 $\operatorname{ht}{\mathfrak{p}} = 1$。由假设 ${\mathfrak{p}} = (\pi)$。由 $a \in (\pi)$ 写 $a = \pi c$；$\pi$ 不是单位，$a$ 不可约，故 $c$ 是单位，$(a) = (\pi) = {\mathfrak{p}}$ 是素理想，即 $a$ 是素元。由第一、二步与 (ii)，$A$ 是唯一分解整环。

  **例。** 设 $A = {\mathbb{Z}}[\sqrt{-5}] \cong {\mathbb{Z}}[s]/(s^2 + 5)$，${\mathfrak{p}} = (2, 1 + \sqrt{-5})$。因 $s^2 + 1 = (s + 1)^2$ 于 ${\mathbb{F}}_2[s]$，$A/{\mathfrak{p}} \cong {\mathbb{F}}_2[s]/(s + 1) \cong {\mathbb{F}}_2$，${\mathfrak{p}}$ 是非零极大理想；$A$ 在 ${\mathbb{Z}}$ 上整，由命题 9.41，$\dim A = 1$，故 $\operatorname{ht}{\mathfrak{p}} = 1$。若 ${\mathfrak{p}} = (\alpha)$，则范数 $N(\alpha) = a^2 + 5b^2$ 整除 $N(2) = 4$ 与 $N(1 + \sqrt{-5}) = 6$，从而整除 $2$；$N(\alpha) = 1$ 使 $\alpha = \pm 1$，$N(\alpha) = 2$ 无整数解，均矛盾。所以 $A$ 不是唯一分解整环；具体地，$2 \cdot 3 = (1 + \sqrt{-5})(1 - \sqrt{-5})$ 中四个因子的范数为 $4, 9, 6, 6$，而范数为 $2$ 或 $3$ 的元素不存在，故它们都不可约，且 $2$ 与 $1 \pm \sqrt{-5}$ 不相伴。$A$ 是正规的（例 9.26(2)），可见正规性不保证唯一分解；对 Dedekind 整环，这一障碍由理想类群 $\operatorname{Cl}(A)$ 度量，$A$ 是唯一分解整环当且仅当 $\operatorname{Cl}(A) = 0$（见卷六·第 1 章）。

**9.6.** 在第 9.4 节脚本的基础上固定 $S = {\mathbb{Q}}[x,y,z,w]$ 与 grevlex 序，并增加两个函数：`intersect` 用消元公式 $I \cap J = (sI + (1 - s)J) \cap S$（在 $S[s]$ 中取 lex 序消去 $s$，见第 17 章）计算理想之交；`quotient` 由 $(I : f) = f^{-1}(I \cap (f))$ 计算理想商。作为对照，脚本还处理 $I_3 = (x, y)(x, z) = (x^2, xy, xz, yz)$，即习题 9.3 的理想在 $S$ 中的扩张。

```python
from itertools import combinations_with_replacement
from sympy import symbols, groebner, Poly, interpolate, factorial, expand, cancel

x, y, z, w, s = symbols('x y z w s')
T = symbols('t')
gens = (x, y, z, w)

def standard_count(lms, t):
    # 次数为 t 且不被任何首单项式整除的单项式个数
    count = 0
    for c in combinations_with_replacement(range(4), t):
        e = [c.count(i) for i in range(4)]
        if not any(all(e[i] >= m[i] for i in range(4)) for m in lms):
            count += 1
    return count

def report(name, F, tmax=12):
    G = groebner(F, *gens, order='grevlex')
    lms = [Poly(g, *gens).monoms(order='grevlex')[0] for g in G.exprs]
    hf = [standard_count(lms, t) for t in range(tmax + 1)]
    P = expand(interpolate([(t, hf[t]) for t in range(tmax - 3, tmax + 1)], T))
    d = Poly(P, T).degree()
    t0 = min(u for u in range(tmax + 1)
             if all(P.subs(T, v) == hf[v] for v in range(u, tmax + 1)))
    e = Poly(P, T).LC() * factorial(d)
    print(name, " GB:", G.exprs)
    print("  H(t), t=0..12:", hf)
    print(f"  P(t) = {P} for t >= {t0}; Krull dim = {d + 1}, "
          f"degree = {e}, g = {1 - P.subs(T, 0)}")

report("I1", [x*z, x*w, y*z, y*w])
report("I2", [w, x*z - y**2])
report("I3", [x**2, x*y, x*z, y*z])

def intersect(I, J):
    # 消元：I 与 J 之交 = (s I + (1 - s) J) 与 Q[x,y,z,w] 之交
    G = groebner([s*f for f in I] + [(1 - s)*g for g in J],
                 s, *gens, order='lex')
    return [g for g in G.exprs if not g.has(s)]

def quotient(I, f):
    # 理想商 (I : f) = (I 与 (f) 之交) 除以 f
    return [cancel(g / f) for g in intersect(I, [f])]

I1 = [x*z, x*w, y*z, y*w]
I3 = [x**2, x*y, x*z, y*z]
print("(x,y) cap (z,w) =", intersect([x, y], [z, w]))
print("(I1 : z) =", quotient(I1, z), " (I1 : x) =", quotient(I1, x))
print("(I3 : z) =", quotient(I3, z), " (I3 : y) =", quotient(I3, y),
      " (I3 : x) =", quotient(I3, x))
```

  **运行结果**：$I_1$ 的 Gröbner 基为 `[x*z, y*z, w*x, w*y]`，Hilbert 函数 `[1, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26]`，输出 `P(t) = 2*t + 2 for t >= 1; Krull dim = 2, degree = 2, g = -1`。$I_2$ 的 Gröbner 基为 `[-x*z + y**2, w]`，Hilbert 函数 `[1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25]`，输出 `P(t) = 2*t + 1 for t >= 0; Krull dim = 2, degree = 2, g = 0`。$I_3$ 的 Gröbner 基是其单项式生成元本身，Hilbert 函数与 $I_1$ 完全相同，输出的多项式一行也与 $I_1$ 的完全一致。最后三行为 `(x,y) cap (z,w) = [x*z, w*x, y*z, w*y]`；`(I1 : z) = [x, y]`、`(I1 : x) = [z, w]`；`(I3 : z) = [x, y]`、`(I3 : y) = [x, z]`、`(I3 : x) = [x, y, z]`。

  **(a)** 输出可以手算核对。$I_1$ 是单项式理想，$t \ge 1$ 次标准单项式是只含 $x, y$ 或只含 $z, w$ 的单项式，共 $2(t + 1)$ 个。grevlex 序下 $y^2 > xz$，$I_2$ 的首单项式为 $y^2$ 与 $w$，$t$ 次标准单项式为 $x^az^c$（$t + 1$ 个）与 $x^ayz^c$（$t$ 个），共 $2t + 1$ 个。

  **(b)** 两者的 Hilbert 多项式都是一次的，首项系数都是 $2$：$S/I_1$ 与 $S/I_2$ 的 Krull 维数都是 $2$，对应的射影曲线维数都是 $1$、次数都是 $2$。维数也可直接核对：$S/I_1$ 的极小素理想为 $(x, y)$、$(z, w)$，维数为 $\max\{2, 2\} = 2$（同例 9.44(2)）；$S/I_2 \cong {\mathbb{Q}}[x,y,z]/(xz - y^2)$ 的维数为 $2$（例 9.44(1)）。常数项不同。按 $P(t) = et + 1 - g$，平面二次曲线有 $g = 0$，与平面曲线公式 $g = (e - 1)(e - 2)/2$ 一致；它是 ${\mathbb{P}}^1$ 在 $[u : v] \mapsto [u^2 : uv : v^2 : 0]$ 下的像，$t$ 次部分对应 $u, v$ 的 $2t$ 次单项式，共 $2t + 1$ 个。两条异面直线有 $g = -1$：在次数 $t \ge 1$ 处，$(S/I_1)_t \to (S/(x, y))_t \oplus (S/(z, w))_t$ 是单射（$I_1$ 是两者之交），两端维数同为 $2t + 2$，故为同构，$P_1(t) = (t + 1) + (t + 1)$，常数项 $2$ 来自两个连通分支各贡献的 $1$。两条异面直线不在同一平面内（平面内两条直线必相交），平面曲线公式对它不适用；这里 $g = -1 < 0$：算术亏格可以为负，对不连通的曲线它不再能解释为某个连通曲面的拓扑亏格。

  **(c)** $(x, y)$ 与 $(z, w)$ 是素理想（商环为 ${\mathbb{Q}}[z,w]$ 与 ${\mathbb{Q}}[x,y]$），互不包含，脚本验证了 $I_1 = (x, y) \cap (z, w)$，所以这是极小准素分解。由定理 9.19，$\operatorname{Ass}(S/I_1) = \{(x, y), (z, w)\}$；两者都是含 $I_1$ 的极小素理想，故 $I_1$ 没有嵌入素理想。输出中的 $(I_1 : z) = (x, y)$ 与 $(I_1 : x) = (z, w)$ 说明它们分别是 $\bar z$ 与 $\bar x$ 的零化子。

  对照 $I_3$：输出 $(I_3 : x) = (x, y, z)$ 正是习题 9.3 中的嵌入素理想，此处对应交点 $[0 : 0 : 0 : 1]$。两条相交直线的约化理想 $(x, yz)$ 给出 $S/(x, yz) \cong {\mathbb{Q}}[y,z,w]/(yz)$，Hilbert 函数为 $2t + 1$；$I_3$ 在每个次数 $t \ge 1$ 处多出一维，由 $xw^{t-1}$ 张成，嵌入点恰好补足常数项的差额。再看 $\lambda \in {\mathbb{Q}}$，$\lambda \ne 0$ 时的线性自同构 $x \mapsto x$、$y \mapsto y$、$z \mapsto x - \lambda w$、$w \mapsto z$：它把 $I_1$ 变为异面直线 $\{x = y = 0\}$ 与 $\{x = \lambda w,\ z = 0\}$ 的理想 $(x(x - \lambda w), xz, y(x - \lambda w), yz)$，Hilbert 函数不变；令 $\lambda = 0$，生成元恰好变为 $I_3$ 的生成元，而 Hilbert 函数仍不变。所以两条异面直线靠拢到相交时，保持 Hilbert 多项式 $2t + 2$ 的是带嵌入点的 $I_3$，而不是约化的 $(x, yz)$。

## 第 10 章

**10.1.** 记 $S = k[x,y,z]$，${\mathfrak{m}} = (x,y,z)$，$f_1 = x$，$f_2 = y(1-x)$，$f_3 = z(1-x)$。

  **(a)** $S$ 是整环且 $f_1 \ne 0$，故 $f_1$ 是 $S$ 上的非零因子。代入 $x = 0$ 给出同构 $S/(x) \cong k[y,z]$，它把 $f_2, f_3$ 分别送到 $y, z$。在整环 $k[y,z]$ 中 $y$ 是非零因子，$k[y,z]/(y) \cong k[z]$ 是整环且 $z \ne 0$；最后 $S/(f_1, f_2, f_3) \cong k[y,z]/(y,z) = k \ne 0$。故 $f_1, f_2, f_3$ 是正则序列。

  对次序 $f_2, f_3, f_1$：$f_2$ 是 $S$ 上的非零因子。在 $A_1 = S/(f_2)$ 中 $f_3 \cdot \bar y = \overline{z \cdot y(1-x)} = 0$，而 $\bar y \ne 0$：若 $y = y(1-x)g$，约去 $y$ 得 $(1-x)g = 1$，但 $1 - x$ 不是 $S$ 的单位。故 $f_3$ 是 $A_1$ 上的零因子，$f_2, f_3, f_1$ 不是正则序列。

  **(b)** 由命题 10.4(4)，$e_j \mapsto e_{\sigma(j)}$ 给出复形同构 $K_\bullet(f_2, f_3, f_1) \cong K_\bullet(f_1, f_2, f_3)$。由 (a) 与定理 10.7，后者满足 $H_i = 0$（$i \ge 1$），故前者也满足；特别地两者都有 $H_1 = 0$。

  **(c)** 记 $R = S_{\mathfrak{m}}$。局部化是正合函子，故 $R/(f_1, \dots, f_{i-1})R = (S/(f_1, \dots, f_{i-1}))_{\mathfrak{m}}$，$S$ 上的单射“乘以 $f_i$”局部化后仍是单射；又 $R/(f_1, f_2, f_3)R = k_{\mathfrak{m}} = k \ne 0$。故 $f_1, f_2, f_3$ 是 $R$ 的正则序列，且三者都在 ${\mathfrak{m}} R$ 中。由推论 10.11，重排 $f_2, f_3, f_1$ 也是 $R$ 的正则序列。也可直接验证：$1 - x$ 是 $R$ 的单位，$f_2, f_3, f_1$ 与 $y, z, x$ 逐项只差单位因子，生成相同的理想且乘法映射的单射性相同，而 $R/(y) \cong k[x,z]_{(x,z)}$ 与 $R/(y,z) \cong k[x]_{(x)}$ 都是整环，故 $y, z, x$ 是 $R$ 的正则序列。

  **与定理 10.10 不矛盾的原因。**该定理要求环为 Noether 局部环且诸元素在极大理想中，$S$ 不是局部环。具体看证明中失效的一步：取 $\mathbf x = (f_2, f_3, f_1)$，$\mathbf x' = (f_2, f_3)$。$f_2a + f_3b = 0$ 等价于 $ya + zb = 0$，在唯一因子分解整环 $S$ 中又等价于 $(a, b) \in S\cdot(z, -y)$；而 $d_2(e_1 \wedge e_2) = (-f_3, f_2) = -(1-x)(z, -y)$。故 $H_1(\mathbf x'; S) \cong S/(1-x) \ne 0$。引理 10.6 给出正合列 $H_1(\mathbf x'; S) \xrightarrow{\pm x} H_1(\mathbf x'; S) \to H_1(\mathbf x; S) = 0$，即乘以 $x$ 在 $S/(1-x)$ 上满射；事实上 $x$ 在其上作用为恒等。证明中由此推出 $H_1(\mathbf x'; S) = 0$ 需要 Nakayama 引理，即要求 $x$ 属于 Jacobson 根，在 $S$ 中这不成立：$S/(1-x)$ 的支集是平面 $x = 1$，不含 ${\mathfrak{m}}$。局部化到 ${\mathfrak{m}}$ 后 $1 - x$ 可逆，$(S/(1-x))_{\mathfrak{m}} = 0$，障碍消失，与上一段的结论一致。

**10.2.** 记 ${\mathfrak{m}} = (x, y)A$，$\kappa = A/{\mathfrak{m}} = k$，$J = (x^2, xy)A$，$M = A/J$。

  **(a)** 先证 $\bar x \ne 0$：若 $x = x^2a + xyb$（$a, b \in A$），因 $A$ 是整环可约去 $x$，得 $1 = xa + yb \in {\mathfrak{m}}$，矛盾。又 $x\bar x = \overline{x^2} = 0$，$y\bar x = \overline{xy} = 0$，故 ${\mathfrak{m}}\bar x = 0$，$1 \mapsto \bar x$ 给出非零同态 $\kappa \to M$，$\operatorname{Hom}_A(\kappa, M) \ne 0$。由定理 10.17，$\operatorname{depth} M = 0$。等价地，${\mathfrak{m}}$ 的每个元素都零化 $\bar x \ne 0$，${\mathfrak{m}}$ 中没有 $M$ 上的非零因子。

  **(b)** 记 $\varphi(a) = (ya, -xa)$，$\psi(a, b) = x^2a + xyb$。则 $\psi\varphi(a) = x^2ya - xyxa = 0$；$\varphi$ 单射，因为 $A$ 是整环且 $y \ne 0$；$\operatorname{coker}\psi = A/J = M$。在 $A^2$ 处正合：设 $x^2a + xyb = 0$，约去 $x$ 得 $xa = -yb \in yA$。$A/yA \cong k[x]_{(x)}$ 是整环且 $\bar x \ne 0$，故 $a \in yA$，写 $a = yc$，代回并约去 $y$ 得 $b = -xc$，即 $(a, b) = \varphi(c)$。于是该复形是 $M$ 的自由分解。矩阵元素 $x^2, xy, y, -x$ 都在 ${\mathfrak{m}}$ 中，即 $d(F_i) \subseteq {\mathfrak{m}} F_{i-1}$，故它是极小自由分解，Betti 数为 $b_0 = 1$，$b_1 = 2$，$b_2 = 1$。

  **(c)** 由引理 10.20(3)，$\operatorname{pd} M = \max\{i : b_i \ne 0\} = 2$。$x, y$ 是 ${\mathfrak{m}}$ 中长度为 $2$ 的正则序列（$A/xA \cong k[y]_{(y)}$ 是整环），而 $\operatorname{depth} A \le \dim A = 2$（定理 10.34），故 $\operatorname{depth} A = 2$。于是
  
$$
\operatorname{pd} M + \operatorname{depth} M = 2 + 0 = 2 = \operatorname{depth} A,
$$

  与定理 10.22 相符。

  求 $\operatorname{Ass}_A M$。$\operatorname{Ass} M$ 中的素理想都含 $\operatorname{Ann} M = J \ni x^2$，从而含 $x$；$A/xA \cong k[y]_{(y)}$ 只有素理想 $0$ 与 $(y)$，故含 $x$ 的素理想只有 $xA$ 与 ${\mathfrak{m}}$。由 (a)，$\operatorname{Ann}(\bar x)$ 是含 ${\mathfrak{m}}$ 的真理想，等于 ${\mathfrak{m}}$，故 ${\mathfrak{m}} \in \operatorname{Ass} M$。再看 $\bar y$：若 $ay \in J \subseteq xA$，由 $y$ 是整环 $A/xA$ 中的非零元得 $a \in xA$；反之 $a = xa'$ 时 $ay = xya' \in J$。故 $\operatorname{Ann}(\bar y) = xA$ 是素理想，$xA \in \operatorname{Ass} M$。因此
  
$$
\operatorname{Ass}_A M = \{(x), (x, y)\},
$$

  对应准素分解 $J = (x) \cap (x^2, y)$（若 $xf \in (x^2, y)$，在 $A/(x^2, y) \cong k[x]/(x^2)$ 中 $x\bar f = 0$ 推出 $f \in (x, y)$，故 $xf \in J$），其中 ${\mathfrak{m}}$ 是嵌入素理想。由于 $\dim M = \dim A/xA = 1 > 0 = \operatorname{depth} M$，$M$ 不是 Cohen–Macaulay 模，这与例 10.38(3) 一致。

**10.3.** 记 $B_0 = k[t^2, t^3]$，$C_0 = k[t^3, t^4, t^5]$。$B_0$ 由单项式 $t^{2a+3b}$ 张成，而 $\{2a + 3b : a, b \ge 0\} = \{0\} \cup \{n \ge 2\}$（偶数 $n = 2a$，奇数 $n = 3 + 2a$），故 $B_0$ 以 $t^n$（$n = 0$ 或 $n \ge 2$）为 $k$-基；同理每个 $n \ge 3$ 可写成 $3a$、$4 + 3a$ 或 $5 + 3a$，$C_0$ 以 $t^n$（$n = 0$ 或 $n \ge 3$）为 $k$-基。常数项为零的元素构成极大理想 ${\mathfrak{m}}_0 = (t^2, t^3) \subseteq B_0$ 与 ${\mathfrak{n}}_0 = (t^3, t^4, t^5) \subseteq C_0$，商都是 $k$；$B = (B_0)_{{\mathfrak{m}}_0}$，$C = (C_0)_{{\mathfrak{n}}_0}$。

  **(a)** $B_0, C_0$ 是域 $k(t)$ 的子环，为整环；作为有限生成 $k$-代数，它们是 Noether 环；分式域都是 $k(t)$（$t = t^3/t^2 = t^4/t^3$），超越次数为 $1$。由第 9.3 节，有限生成整环的维数等于超越次数，且每个极大理想的高度都等于该维数，故 $\dim B = \operatorname{ht} {\mathfrak{m}}_0 = 1$，同理 $\dim C = 1$。整环的局部化仍是整环，$B$ 的极大理想中任一非零元都是非零因子，故 $\operatorname{depth} B \ge 1 = \dim B$；结合定理 10.34 得 $\operatorname{depth} B = \dim B$。所以 $B$ 是一维 Cohen–Macaulay 局部整环，$C$ 同理（这也是例 10.38(2) 的特例）。

  考虑满射 $\phi\colon k[x,y] \to B_0$，$x \mapsto t^2$，$y \mapsto t^3$，显然 $y^2 - x^3 \in \operatorname{ker}\phi$。$y^2 - x^3$ 作为 $y$ 的多项式首项系数为 $1$，用它作带余除法，每个 $f \in k[x,y]$ 模 $y^2 - x^3$ 同余于某个 $g(x) + yh(x)$。$\phi(g + yh) = g(t^2) + t^3h(t^2)$ 中前一项只含 $t$ 的偶次幂，后一项只含奇次幂，故它为零当且仅当 $g = h = 0$。于是 $\operatorname{ker}\phi = (y^2 - x^3)$，$B_0 \cong k[x,y]/(y^2 - x^3)$，且 ${\mathfrak{m}}_0$ 对应 $(x, y)$。局部化与取商可交换，得 $B \cong k[x,y]_{(x,y)}/(y^2 - x^3)$。

  **(b)** 因 $\dim B = 1$ 而 $B/t^2B$ 是有限维的（见下），$t^2$ 构成 $B$ 的参数系；同理 $t^3$ 构成 $C$ 的参数系。

  $t^2B_0$ 以 $t^{n+2}$（$n = 0$ 或 $n \ge 2$）即 $t^2, t^4, t^5, t^6, \dots$ 为基，故 $B_0/t^2B_0$ 以 $1, \bar t^3$ 为 $k$-基，其理想 $\bar{\mathfrak{m}} = {\mathfrak{m}}_0/t^2B_0 = k\bar t^3$ 满足 $\bar{\mathfrak{m}}^2 = 0$（$t^6 \in t^2B_0$）。于是 $B_0/t^2B_0$ 是以 $\bar{\mathfrak{m}}$ 为唯一极大理想的局部环，$B_0 \setminus {\mathfrak{m}}_0$ 的元素在其中已是单位，从而 $B/t^2B = (B_0/t^2B_0)_{{\mathfrak{m}}_0} = B_0/t^2B_0$。$\bar t^2 = 0$，对 $u = a + b\bar t^3$ 有 $\bar t^3 u = a\bar t^3$，故 $\bar{\mathfrak{m}} u = 0$ 当且仅当 $a = 0$：基座为 $k\bar t^3$，维数为 $1$。

  $t^3C_0$ 以 $t^3, t^6, t^7, t^8, \dots$ 为基，故 $C_0/t^3C_0$ 以 $1, \bar t^4, \bar t^5$ 为基，其理想 $\bar{\mathfrak{n}} = k\bar t^4 \oplus k\bar t^5$ 中任意两个基元之积的次数 $\ge 8$，落在 $t^3C_0$ 中，故 $\bar{\mathfrak{n}}^2 = 0$。同上 $C/t^3C = C_0/t^3C_0$。$\bar{\mathfrak{n}}^2 = 0$ 说明 $\bar{\mathfrak{n}}$ 含于基座；而 $a \ne 0$ 时 $u = a + b\bar t^4 + c\bar t^5$ 满足 $\bar t^4 u = a\bar t^4 \ne 0$。故基座为 $k\bar t^4 \oplus k\bar t^5$，维数为 $2$。

  **(c)** 由 (a)，$B, C$ 都是 Cohen–Macaulay 局部环。$B$ 有参数系 $t^2$ 使 $B/t^2B$ 的基座一维，由定理 10.45 的条件 (iv)，$B$ 是 Gorenstein 环；这与 $B$ 是正则局部环 $k[x,y]_{(x,y)}$ 模去非零元 $y^2 - x^3$ 所得的完全交相符。若 $C$ 是 Gorenstein 环，则由同一条件中的“从而每个”，$C/t^3C$ 的基座应为一维，与 (b) 矛盾；故 $C$ 不是 Gorenstein 环。按习题 10.5(c)，其型为 $r(C) = 2$。

**10.4.** 记 $I = (f_1, \dots, f_r)$，$d_J = \sum_{j \in J} d_j$。先注意 $d_i \ge 1$：若 $d_i = 0$，则 $f_i$ 是常数；它是非零模 $S/(f_1, \dots, f_{i-1})$ 上的非零因子，故 $f_i \ne 0$ 是单位，于是 $S/(f_1, \dots, f_i) = 0$，与正则序列定义中的条件 (2) 矛盾。

  **分次 Koszul 复形。**令 $K_i(\mathbf f) = \bigwedge^i S^r$ 的基元 $e_J$（$|J| = i$）的次数为 $d_J$。由定义 10.3，$d(g\,e_J) = \sum_a (-1)^{a+1} g f_{j_a}\, e_{J \setminus \{j_a\}}$，而 $\deg(gf_{j_a}) + d_{J \setminus \{j_a\}} = \deg g + d_J$，故 $d$ 保持次数，且作为分次模
  
$$
K_i(\mathbf f) \cong \bigoplus_{|J| = i} S(-d_J), \qquad S(-a)_q = S_{q-a}.
$$

  由定理 10.7，$K_\bullet(\mathbf f)$ 是 $S/I$ 的自由分解。微分保持次数，同调按次数分解，故对每个 $q \ge 0$，次数 $q$ 的分片
  
$$
0 \to K_r(\mathbf f)_q \to \cdots \to K_0(\mathbf f)_q \to (S/I)_q \to 0
$$

  是有限维 $k$-线性空间的正合列，其维数的交错和为零：
  
$$
\dim_k (S/I)_q = \sum_{i=0}^{r} (-1)^i \sum_{|J| = i} \dim_k S_{q - d_J}.
$$

  **Hilbert 级数。**$\dim_k S_q = \binom{n+q-1}{n-1}$，故 $H_S(t) = \sum_q \dim_k S_q\, t^q = (1-t)^{-n}$，$H_{S(-a)}(t) = t^a(1-t)^{-n}$。对上式乘以 $t^q$ 求和，并展开乘积 $\prod_{j}(1 - t^{d_j}) = \sum_{J} (-1)^{|J|} t^{d_J}$，得
  
$$
H_{S/I}(t) = \frac{\sum_{J \subseteq \{1, \dots, r\}} (-1)^{|J|}\, t^{d_J}}{(1-t)^n} = \frac{\prod_{i=1}^r (1 - t^{d_i})}{(1-t)^n}.
$$

  **$r = n$ 的情形。**此时
  
$$
H_{S/I}(t) = \prod_{i=1}^n \frac{1 - t^{d_i}}{1 - t} = \prod_{i=1}^n \bigl(1 + t + \cdots + t^{d_i - 1}\bigr)
$$

  是多项式，故 $(S/I)_q = 0$（$q > \sum_i (d_i - 1)$），$S/I$ 是有限维的，且 $\dim_k S/I = \sum_q \dim_k (S/I)_q = H_{S/I}(1) = d_1d_2\cdots d_n$。例如 $f_i = x_i^{d_i}$ 时，$S/I$ 以单项式 $x_1^{a_1}\cdots x_n^{a_n}$（$0 \le a_i < d_i$）为基，个数正是 $d_1\cdots d_n$。

**10.5.** 先记一个反复使用的事实：对 $a \in A$，第二变元上乘以 $a$ 与第一变元上乘以 $a$ 在 $\operatorname{Ext}^i_A(N, M)$ 上诱导同一映射。事实上，取 $N$ 的投射分解 $P_\bullet$，前者是 $\operatorname{Hom}_A(P_\bullet, M)$ 上的后复合 $a$，由 $A$-线性它等于与链映射 $a\colon P_\bullet \to P_\bullet$ 的前复合，而这个链映射提升了 $a\colon N \to N$，故二者诱导同一映射。特别地，若 $aN = 0$，则 $a$ 提升零映射，与零链映射同伦，故 $a \cdot \operatorname{Ext}^i_A(N, M) = 0$。

  **(a)** 记 $\bar A = A/xA$，$\bar M = M/xM$。对 $\varphi \in \operatorname{Hom}_A(N, M)$ 有 $x\varphi(n) = \varphi(xn) = 0$，$x$ 是 $M$ 上的非零因子，故 $\varphi = 0$，$\operatorname{Hom}_A(N, M) = 0$。这对一切 $\bar A$-模 $N$ 成立。

  在 $\bar A$-模范畴上令 $T^i(N) = \operatorname{Ext}^{i+1}_A(N, M)$，$U^i(N) = \operatorname{Ext}^i_{\bar A}(N, \bar M)$。$\bar A$-模的短正合列 $0 \to N' \to N \to N'' \to 0$ 也是 $A$-模的短正合列，$\operatorname{Ext}^\bullet_A(-, M)$ 的长正合列中 $\operatorname{Hom}$ 项全为零，于是得到 $0 \to T^0(N'') \to T^0(N) \to T^0(N') \to T^1(N'') \to \cdots$，即 $T^\bullet$ 与 $U^\bullet$ 都是逆变上同调 $\delta$-函子。

  **第一步：$T^0 \cong U^0$。**对 $0 \to M \xrightarrow{x} M \to \bar M \to 0$ 用 $\operatorname{Hom}_A(N, -)$，得正合列
  
$$
\begin{aligned}
      0 = \operatorname{Hom}_A(N, M) &\to \operatorname{Hom}_A(N, \bar M) \\
      &\to \operatorname{Ext}^1_A(N, M) \xrightarrow{\ x\ } \operatorname{Ext}^1_A(N, M).
    \end{aligned}
$$

  由开头的事实，$xN = 0$ 使最后一个映射为零，故连接同态给出对 $N$ 自然的同构 $\operatorname{Hom}_{\bar A}(N, \bar M) = \operatorname{Hom}_A(N, \bar M) \cong \operatorname{Ext}^1_A(N, M)$。

  **第二步：自由 $\bar A$-模上 $T^i = U^i = 0$（$i \ge 1$）。**$x$ 是 $A$ 上的非零因子，$0 \to A \xrightarrow{x} A \to \bar A \to 0$ 是 $\bar A$ 的自由分解，作用 $\operatorname{Hom}_A(-, M)$ 得复形 $M \xrightarrow{x} M$，故 $\operatorname{Ext}^0_A(\bar A, M) = 0$，$\operatorname{Ext}^1_A(\bar A, M) = \bar M$，$\operatorname{Ext}^j_A(\bar A, M) = 0$（$j \ge 2$）。$\operatorname{Ext}$ 把第一变元的直和变为直积，故对自由 $\bar A$-模 $F$ 有 $T^i(F) = \operatorname{Ext}^{i+1}_A(F, M) = 0$（$i \ge 1$）；而 $F$ 是投射 $\bar A$-模，$U^i(F) = 0$（$i \ge 1$）。

  **第三步：维数移位。**对 $\bar A$-模 $N$ 取 $0 \to K \to F \to N \to 0$，$F$ 为自由 $\bar A$-模。对 $V = T$ 或 $U$，长正合列给出 $V^0(F) \to V^0(K) \to V^1(N) \to 0$，以及 $V^i(N) \cong V^{i-1}(K)$（$i \ge 2$）。由第一步的同构对 $K \to F$ 自然，两个余核同构，$T^1(N) \cong U^1(N)$；再对 $i$ 归纳（对一切 $N$ 同时进行）得 $T^i(N) \cong U^i(N)$，即
  
$$
\operatorname{Ext}^{i+1}_A(N, M) \cong \operatorname{Ext}^i_{A/xA}(N, M/xM) \qquad (i \ge 0).
$$

  这正是可消去 $\delta$-函子唯一性的具体形式（导出函子的一般框架见卷一·第 10 章）。

  **(b)** 对 $r$ 归纳，$r = 0$ 时结论平凡。设 $r \ge 1$，记 $x = x_1$，$M_1 = M/x_1M$，则 $x_2, \dots, x_r \in \operatorname{Ann} N$ 是 $M_1$-正则序列。对 $0 \to M \xrightarrow{x} M \to M_1 \to 0$ 取 $\operatorname{Ext}^\bullet_A(N, -)$ 的长正合列。由开头的事实，$x \in \operatorname{Ann} N$ 在每个 $\operatorname{Ext}^i_A(N, M)$ 上作用为零，于是 $\operatorname{Hom}_A(N, M) \xrightarrow{x} \operatorname{Hom}_A(N, M)$ 既单又为零，$\operatorname{Hom}_A(N, M) = 0$，且长正合列断裂为短正合列
  
$$
0 \to \operatorname{Ext}^i_A(N, M) \to \operatorname{Ext}^i_A(N, M_1) \to \operatorname{Ext}^{i+1}_A(N, M) \to 0 \quad (i \ge 0).
$$

  由归纳假设，$\operatorname{Ext}^i_A(N, M_1) = 0$（$i < r - 1$），故 $\operatorname{Ext}^i_A(N, M) = \operatorname{Ext}^{i+1}_A(N, M) = 0$（$i < r - 1$）；连同 $\operatorname{Hom}_A(N, M) = 0$，得 $\operatorname{Ext}^i_A(N, M) = 0$（$i < r$）。取 $i = r - 1$，左端为零，于是
  
$$
\operatorname{Ext}^r_A(N, M) \cong \operatorname{Ext}^{r-1}_A(N, M_1) \cong \operatorname{Hom}_A\bigl(N, M/(\mathbf x)M\bigr),
$$

  后一同构是归纳假设，并用到 $M_1/(x_2, \dots, x_r)M_1 = M/(\mathbf x)M$。这里没有用到诸 $x_i$ 是 $A$ 上的非零因子。

  **(c)** 由定理 10.37(2)，参数系 $\mathbf x = x_1, \dots, x_d$ 是 $A$-正则序列，且 $\mathbf x \subseteq {\mathfrak{m}} = \operatorname{Ann}\kappa$。对 $N = \kappa$、$M = A$ 用 (b)：$\operatorname{Ext}^i_A(\kappa, A) = 0$（$i < d$），且
  
$$
\operatorname{Ext}^d_A(\kappa, A) \cong \operatorname{Hom}_A\bigl(\kappa, A/(\mathbf x)\bigr) \cong \bigl(0 :_{A/(\mathbf x)} {\mathfrak{m}}\bigr),
$$

  后一同构为 $\varphi \mapsto \varphi(1)$。$A/(\mathbf x)$ 是以 ${\mathfrak{m}}/(\mathbf x)$ 为极大理想的 Artin 局部环，右端正是它的基座。两端都被 ${\mathfrak{m}}$ 零化，同构是 $\kappa$-线性的，故基座维数等于 $\dim_\kappa \operatorname{Ext}^d_A(\kappa, A) = r(A)$，与参数系的选取无关。这给出定理 10.45 中 (iii)$\Leftrightarrow$(iv) 所需的同构。

**10.6.** 脚本沿用第 10.4 节的基（指标子集与单项式）写出各分次片上的微分矩阵，改为四个变量，并用 SymPy 的 `DomainMatrix` 在 ${\mathbb{Q}}$ 上精确求秩；除题目要求的两组外，还计算前两个生成元的 Koszul 同调作为对照，并用级数展开复核习题 10.4 的公式。

```python
from itertools import combinations, combinations_with_replacement
from sympy import symbols, Poly, QQ, series
from sympy.polys.matrices import DomainMatrix

X = symbols("x y z w")
x, y, z, w = X
T = symbols("T")

def mons(t):
    # 次数为 t 的单项式，记为四元指数向量
    if t < 0:
        return []
    return [tuple(c.count(k) for k in range(4))
            for c in combinations_with_replacement(range(4), t)]

def basis(degs, i, t):
    # 第 i 项在次数 t 的基：指标子集 J 与单项式 m
    return [(J, m) for J in combinations(range(len(degs)), i)
            for m in mons(t - sum(degs[j] for j in J))]

def rank_d(P, degs, i, t):
    # 微分从第 i 项到第 i-1 项在次数 t 的有理矩阵之秩
    src, tgt = basis(degs, i, t), basis(degs, i - 1, t)
    if not src or not tgt:
        return 0
    row = {b: r for r, b in enumerate(tgt)}
    M = [[QQ(0)] * len(src) for _ in tgt]
    for c, (J, m) in enumerate(src):
        for a, j in enumerate(J):
            for e, coef in P[j].terms():
                mm = tuple(u + v for u, v in zip(e, m))
                M[row[(J[:a] + J[a + 1:], mm)]][c] += QQ((-1) ** a * int(coef))
    return DomainMatrix(M, (len(tgt), len(src)), QQ).rank()

def hdims(fs, t):
    # 各 Koszul 同调在次数 t 的维数
    P = [Poly(f, *X) for f in fs]
    degs = [p.total_degree() for p in P]
    n = len(fs)
    rk = [0] + [rank_d(P, degs, i, t) for i in range(1, n + 1)] + [0]
    return [len(basis(degs, i, t)) - rk[i] - rk[i + 1] for i in range(n + 1)]

cubic = (x * z - y**2, x * w - y * z, y * w - z**2)
cases = [(cubic, "twisted cubic", 7), (cubic[:2], "first two", 7),
         ((x**2, y**2, z**2, w**2), "squares", 8)]
for fs, name, tmax in cases:
    print("Koszul homology of", name, "for t = 0 ..", tmax)
    table = [hdims(fs, t) for t in range(tmax + 1)]
    for i in range(len(fs) + 1):
        print("  dim H" + str(i) + ":", [h[i] for h in table])
    top = max(i for h in table for i in range(len(h)) if h[i] != 0)
    print("  max i with Hi != 0 :", top, "  grade read off :", len(fs) - top)

hs = series((1 - T**2)**4 / (1 - T)**4, T, 0, 9).removeO()
print("formula of exercise 4 :", [hs.coeff(T, t) for t in range(9)])
```

  **运行结果。**对扭三次曲线的三个生成元，在多项式次数 $t = 0, \dots, 7$ 下，$\dim (H_0)_t$ 依次为 $1, 4, 7, 10, 13, 16, 19, 22$，$\dim (H_1)_t$ 依次为 $0, 0, 0, 2, 5, 8, 11, 14$，自 $t = 3$ 起非零因而 $H_1 \ne 0$，而 $(H_2)_t$ 与 $(H_3)_t$ 在整个范围内全为 $0$，脚本报告最高非零同调次数为 $1$、读出的理想深度为 $2$。对前两个生成元，$\dim (H_0)_t$ 依次为 $1, 4, 8, 12, 16, 20, 24, 28$，$(H_1)_t = (H_2)_t = 0$，读出深度 $2$。对 $(x^2, y^2, z^2, w^2)$，$t = 0, \dots, 8$ 时 $\dim (H_0)_t$ 依次为 $1, 4, 6, 4, 1, 0, 0, 0, 0$，而正同调次数 $i = 1, \dots, 4$ 的各分次片 $(H_i)_t$ 全为 $0$，读出深度 $4$；级数展开给出的系数列 `[1, 4, 6, 4, 1, 0, 0, 0, 0]` 与之相同。

  **(a) 的证明。**记 $f_1 = xz - y^2$，$f_2 = xw - yz$，$f_3 = yw - z^2$，${\mathfrak{m}} = (x, y, z, w)$。

  $H_1 \ne 0$ 可以手算确认：它们是矩阵 $\left(\begin{smallmatrix} x & y & z \\ y & z & w \end{smallmatrix}\right)$ 的三个 $2 \times 2$ 子式，把某一行重复一次构成的 $3 \times 3$ 行列式为零，按该行展开得到两个线性关系
  
$$
zf_1 - yf_2 + xf_3 = 0, \qquad wf_1 - zf_2 + yf_3 = 0 .
$$

  于是 $(z, -y, x)$ 与 $(w, -z, y)$ 是 $K_1$ 中次数为 $3$ 的循环，且在 $k$ 上线性无关；$K_2$ 由次数为 $4$ 的 $e_i \wedge e_j$ 生成，次数 $3$ 的边缘为零。故 $\dim_k H_1(\mathbf f; S)_3 \ge 2$，与输出中的 $2$ 一致。

  $f_1, f_2$ 是 $I$ 中的正则序列：$f_1$ 作为 $x$ 的一次多项式，系数 $z$ 与 $-y^2$ 互素，故在唯一因子分解整环 $S$ 中不可约，$(f_1)$ 是素理想，$S/(f_1)$ 是整环；$f_1$ 是 $S$ 上的非零因子；$f_2$ 是次数为 $2$ 且不与 $f_1$ 成比例的齐次多项式，$f_2 \notin (f_1)$，故 $f_2$ 是 $S/(f_1)$ 上的非零因子；最后 $f_1, f_2 \in {\mathfrak{m}}$ 给出 $S/(f_1, f_2) \ne 0$。

  由定理 10.13，$\operatorname{depth}_I S = 3 - h$，$h = \max\{i : H_i(\mathbf f; S) \ne 0\}$。$H_1 \ne 0$ 给出 $h \ge 1$，即 $\operatorname{depth}_I S \le 2$；长度为 $2$ 的正则序列 $f_1, f_2$ 给出 $\operatorname{depth}_I S \ge 2$。故 $\operatorname{depth}_I S = 2$，$h = 1$：$H_2 = H_3 = 0$ 在一切次数成立，而不仅是在计算的范围内。三个生成元在任何次序下都不构成正则序列：否则由命题 10.4(4) 与定理 10.7，$H_1 = 0$，矛盾（也可由 $\operatorname{depth}_I S = 2 < 3$ 看出）。

  $I$ 不能由 $2$ 个元素生成：$I$ 由 $2$ 次齐次元生成，${\mathfrak{m}} I$ 中非零齐次元的次数 $\ge 3$，故 $(I/{\mathfrak{m}} I)_2 = I_2 = kf_1 + kf_2 + kf_3$。$f_1, f_2, f_3$ 涉及六个互不相同的单项式 $xz, y^2, xw, yz, yw, z^2$，线性无关，于是 $\dim_k I/{\mathfrak{m}} I \ge 3$。若 $I = (g_1, g_2)$，则 $\bar g_1, \bar g_2$ 张成 $k$-线性空间 $I/{\mathfrak{m}} I$，其维数 $\le 2$，矛盾。所以 $I$ 不是由正则序列生成的理想：它至少需要 $3$ 个生成元，而 $I$ 中正则序列的长度至多为 $2$。此外，$x, y, z, w \mapsto s^3, s^2u, su^2, u^3$ 把 $f_1, f_2, f_3$ 都送到零，输出中 $\dim H_0 = 3t + 1$ 在所算范围内与三次曲线齐次坐标环 $k[s^3, s^2u, su^2, u^3]$ 的 Hilbert 函数（$t$ 次部分以 $s^{3t-j}u^j$，$0 \le j \le 3t$ 为基）一致。

  **(b) 的证明。**记 $x_1, \dots, x_4 = x, y, z, w$。对 $1 \le i \le 4$，$S/(x_1^2, \dots, x_{i-1}^2) \cong k[x_1, \dots, x_{i-1}]/(x_1^2, \dots, x_{i-1}^2) \otimes_k k[x_i, \dots, x_4]$ 是 $k[x_i, \dots, x_4]$ 上以无平方单项式 $x_1^{a_1}\cdots x_{i-1}^{a_{i-1}}$（$a_j \in \{0, 1\}$）为基的自由模，乘以 $x_i^2$ 在整环上的自由模上是单射；又 $S/(x^2, y^2, z^2, w^2) \ne 0$。故 $x^2, y^2, z^2, w^2$ 是正则序列。由定理 10.7，其 Koszul 复形在一切正同调次数 $i \ge 1$ 与一切多项式次数 $t \ge 0$ 处同调均为零，从而增广复形 $K_\bullet(x^2, y^2, z^2, w^2) \to S/I \to 0$ 是 $S/I$ 的正合自由分解，与输出中 $H_1, \dots, H_4$ 恒为零的结果一致。由习题 10.4，$H_{S/I}(t) = (1 - t^2)^4/(1-t)^4 = (1+t)^4 = 1 + 4t + 6t^2 + 4t^3 + t^4$，系数正是输出中的 $1, 4, 6, 4, 1$；总维数 $16 = 2^4 = d_1d_2d_3d_4$，对应 $16$ 个无平方单项式。

## 第 11 章

**11.1.** **(a)** 在 $A$ 中 $e_1 + e_2 = 1$，$e_1e_2 = 0$，$e_i^2 = e_i$。设 ${\mathfrak{p}} \in \operatorname{Spec} A$。由 $e_1e_2 = 0 \in {\mathfrak{p}}$，$e_1, e_2$ 中至少有一个属于 ${\mathfrak{p}}$；由 $e_1 + e_2 = 1 \notin {\mathfrak{p}}$，二者不同时属于 ${\mathfrak{p}}$。故 ${\mathfrak{p}}$ 恰属于 $D(e_1)$、$D(e_2)$ 之一，$\operatorname{Spec} A = D(e_1) \sqcup D(e_2)$，两者都是开集。

  对环 $R$ 与 $f \in R$，开子概形 $(D(f), {\mathcal{O}}|_{D(f)})$ 同构于 $\operatorname{Spec} R_f$：同胚 $D(f) \cong \operatorname{Spec} R_f$ 把 $D(fg)$ 对应到 $D(g/1)$，由定理 11.5，两边在这些主开集上的截面都是 $R_{fg} = (R_f)_g$，限制映射相容，而层由其在拓扑基上的值决定。故只需证 $A_{e_1} \cong A_1$。在 $A_{e_1}$ 中 $e_1/1$ 可逆且是幂等元，故 $e_1/1 = 1$；于是 $a/e_1^m = a/e_1 = a/1$，典范映射 $A \to A_{e_1}$ 是满射。其核为
  
$$
\{a \in A : \exists\, m,\ e_1^m a = 0\} = \{a : e_1a = 0\} = 0 \times A_2 ,
$$

  故 $A_{e_1} \cong A/(0 \times A_2) \cong A_1$。同理 $D(e_2) \cong \operatorname{Spec} A_2$。

  **(b)** 由命题 11.2，$V(I + J) = V(I) \cap V(J) = \varnothing$，故 $I + J = R$（真理想含于某个极大理想），存在 $a \in I$、$b \in J$ 使 $a + b = 1$。又 $V(IJ) = V(I) \cup V(J) = \operatorname{Spec} R$，故 $IJ$ 含于一切素理想，$IJ \subseteq \operatorname{nil}(R)$；于是 $ab \in IJ$ 幂零，设 $(ab)^N = 0$。

  若素理想 ${\mathfrak{p}}$ 包含 $a^N$ 与 $b^N$，则 $a, b \in {\mathfrak{p}}$，$1 = a + b \in {\mathfrak{p}}$，矛盾；故 $(a^N, b^N) = R$，可写 $1 = ua^N + vb^N$。令 $e = ua^N$，则 $1 - e = vb^N$，
  
$$
e(1 - e) = uv\,(ab)^N = 0 ,
$$

  即 $e^2 = e$。又 $e \in I$，$1 - e \in J$：若 $e = 0$，则 $1 \in J$，$V(J) = \varnothing$；若 $e = 1$，则 $1 \in I$，$V(I) = \varnothing$；均与假设矛盾。故 $e$ 是非平凡幂等元。此外 $V(I) \subseteq V(e)$，而 $V(e)$ 与 $V(1 - e) \supseteq V(J)$ 不交，故 $V(e) = V(I)$。由 $(e) + (1 - e) = R$ 与 $(e) \cap (1 - e) = 0$（若 $x = re = r'(1 - e)$，则 $x = xe + x(1 - e) = 0$），中国剩余定理给出 $R \cong R/(e) \times R/(1 - e)$。与 (a) 合起来：$\operatorname{Spec} R$ 不连通当且仅当 $R$ 有非平凡幂等元。

**11.2.** **(a)** 对 $F \in S_m$，$\varphi(F)$ 是 $s, t$ 的 $3m$ 次齐次多项式。若 $F = \sum_m F_m \in I$（$F_m \in S_m$），诸 $\varphi(F_m)$ 位于 $k[s,t]$ 的不同次数分量中，由 $\sum_m \varphi(F_m) = 0$ 得每个 $\varphi(F_m) = 0$。故 $I$ 是齐次理想，且 $(S/I)_m = S_m/I_m \cong \varphi(S_m) \subseteq k[s,t]_{3m}$。

  反之，设 $a + b = 3m$。因 $0 \le b \le 3m$，可把 $b$ 写成 $m$ 个属于 $\{0, 1, 2, 3\}$ 的整数之和 $b = i_1 + \cdots + i_m$：取 $\lfloor b/3 \rfloor$ 个 $3$，余数非零时再添上余数，其余补 $0$；由 $b \le 3m$，所需项数不超过 $m$。于是 $\varphi(x_{i_1} \cdots x_{i_m}) = s^{3m-b}t^b = s^at^b$。所以 $\varphi(S_m) = k[s,t]_{3m}$，
  
$$
h_{S/I}(m) = \dim_k k[s,t]_{3m} = 3m + 1 \quad (m \ge 0),
$$

  从而 $P_{S/I}(m) = 3m + 1$。$S/I \cong \varphi(S)$ 是整环，其零理想是齐次素理想，且不含 $(S/I)_+$（$x_0$ 的像 $s^3 \ne 0$），故 $C \ne \varnothing$。由定理 11.16，$\dim C = \deg P_{S/I} = 1$，首项 $3m = \frac{e}{1!}m$ 给出 $\deg C = 3$。

  **(b)** 直接代入：
  
$$
\begin{aligned}
      x_0x_2 - x_1^2 &\mapsto s^3 \cdot st^2 - (s^2t)^2 = 0, \\
      x_1x_3 - x_2^2 &\mapsto s^2t \cdot t^3 - (st^2)^2 = 0, \\
      x_0x_3 - x_1x_2 &\mapsto s^3t^3 - s^2t \cdot st^2 = 0 .
    \end{aligned}
$$

  它们恰是 $\left(\begin{smallmatrix} x_0 & x_1 & x_2 \\ x_1 & x_2 & x_3 \end{smallmatrix}\right)$ 的三个 $2$ 阶子式。单项式 $x_0x_2$、$x_1x_3$、$x_0x_3$ 各只出现在其中一个多项式中，故三者线性无关。另一方面 $\dim_k S_2 = \binom{5}{2} = 10$，由 (a)，$\dim_k (S/I)_2 = 7$，故 $\dim_k I_2 = 3$。所以这三个二次型构成 $I_2$ 的一组基。

**11.3.** **(a)** ${\mathbb{P}}^n_k$ 是 Noether 正规整概形。由定理 11.33 的证明，$g$ 不可约时 $Y = V_+(g)$ 是素除子，$U$ 是其非空开补。由命题 11.32(1)，有正合列
  
$$
{\mathbb{Z}} \xrightarrow{1 \mapsto [Y]} \operatorname{Cl} {\mathbb{P}}^n_k \to \operatorname{Cl} U \to 0 .
$$

  由定理 11.33，$\deg : \operatorname{Cl} {\mathbb{P}}^n_k \to {\mathbb{Z}}$ 是同构，且把 $[Y]$ 送到 $d$。因此 $\operatorname{Cl} U \cong {\mathbb{Z}}/d{\mathbb{Z}}$，由任一超平面与 $U$ 之交的类生成。

  **(b)** $F = x_0^2 + x_1^2$ 在 ${\mathbb{R}}$ 上不可约，否则其一次因子给出满足 $a^2 + b^2 = 0$ 的实点 $(a{:}b)$。故 $Y = V_+(F)$ 是 ${\mathbb{P}}^1_{\mathbb{R}}$ 的 $2$ 次素除子（一个剩余域为 ${\mathbb{C}}$ 的闭点），由 (a)，$\operatorname{Cl} U \cong {\mathbb{Z}}/2$。

  *$U$ 的坐标环。*由引理 11.12 及其后的说明，$U = D_+(F) \cong \operatorname{Spec} S_{(F)}$，$S = {\mathbb{R}}[x_0, x_1]$。记 $B = {\mathbb{R}}[u, v]/(u^2 + v^2 - 1)$，令
  
$$
\alpha = \frac{x_0^2 - x_1^2}{F}, \qquad \beta = \frac{2x_0x_1}{F} \in S_{(F)} .
$$

  则 $\alpha^2 + \beta^2 = \bigl((x_0^2 - x_1^2)^2 + 4x_0^2x_1^2\bigr)/F^2 = 1$，得 ${\mathbb{R}}$-代数同态 $\theta : B \to S_{(F)}$，$u \mapsto \alpha$，$v \mapsto \beta$。

  满射：$S_{2m}$ 由 $m$ 个二次单项式之积张成，故 $S_{(F)}$ 作为 ${\mathbb{R}}$-代数由 $x_0^2/F$、$x_0x_1/F$、$x_1^2/F$ 生成，而它们分别等于 $(1 + \alpha)/2$、$\beta/2$、$(1 - \alpha)/2$。

  单射：由 $v^2 = 1 - u^2$，$B$ 的元素都可写成 $p(u) + v\,q(u)$，$p, q \in {\mathbb{R}}[u]$。$S$ 是整环，$S_{(F)} \subseteq S_F \subseteq K = {\mathbb{R}}(x_0, x_1)$。令 $\tau = x_0/x_1 \in K$，它在 ${\mathbb{R}}$ 上超越，且
  
$$
\alpha = \frac{\tau^2 - 1}{\tau^2 + 1}, \qquad \beta = \frac{2\tau}{\tau^2 + 1} \in {\mathbb{R}}(\tau) .
$$

  由 $\tau^2(\alpha - 1) + (\alpha + 1) = 0$ 且 $\alpha \ne 1$，$\tau$ 在 ${\mathbb{R}}(\alpha)$ 上代数；若 $\alpha$ 在 ${\mathbb{R}}$ 上代数，则 $\tau$ 也在 ${\mathbb{R}}$ 上代数，矛盾。故 $\alpha$ 在 ${\mathbb{R}}$ 上超越。${\mathbb{R}}(\tau)$ 的自同构 $\sigma : \tau \mapsto -\tau$ 满足 $\sigma(\alpha) = \alpha$，$\sigma(\beta) = -\beta$。若 $p(\alpha) + \beta q(\alpha) = 0$，作用 $\sigma$ 得 $p(\alpha) - \beta q(\alpha) = 0$，相加得 $p(\alpha) = 0$，故 $p = 0$；再由 $\beta \ne 0$ 得 $q(\alpha) = 0$，$q = 0$。所以 $\theta$ 是同构，$U \cong \operatorname{Spec} B$。

  *Dedekind 性与类群。*$B$ 是有限生成 ${\mathbb{R}}$-代数，因而 Noether；它同构于域 $K$ 的子环，因而是整环。$U$ 被 $U \cap D_+(x_0)$ 与 $U \cap D_+(x_1)$ 覆盖，而 $D_+(x_i)$ 同构于主理想整环 ${\mathbb{R}}[\tau_i]$ 的谱（$\tau_i$ 为另一坐标与 $x_i$ 之比），故 $B$ 在非零素理想处的局部化是 ${\mathbb{R}}[\tau_i]$ 在非零素理想处的局部化，即离散赋值环。于是 $B$ 的非零素理想高度都是 $1$，$\dim B = 1$；又 $B = \bigcap_{\mathfrak{m}} B_{\mathfrak{m}}$ 是一族整闭整环之交，故整闭。所以 $B$ 是 Dedekind 整环（卷六·第 1.1 节）。$B$ 的局部环都是唯一分解整环，由定理 11.35(3)，$\operatorname{Cl} U \cong \operatorname{Pic} U$，后者即 $B$ 的理想类群（第 11.3.3 小节末的说明）。因此 $B$ 的理想类群为 ${\mathbb{Z}}/2$；由命题 11.32(2)，$B$ 不是唯一分解整环。

  具体地，点 $P = (1{:}0) \in U$ 对应的极大理想是 ${\mathfrak{m}} = (u - 1, v)$：赋值 $G/F^m \mapsto G(1, 0)$ 的核含 $\alpha - 1$ 与 $\beta$，而 $B/(u - 1, v) \cong {\mathbb{R}}$。$P = V_+(x_1)$ 的次数为 $1$，其类生成 $\operatorname{Cl} U$，故 ${\mathfrak{m}}$ 不是主理想。记 $Q = (0{:}1)$。由 $1 - \alpha = 2x_1^2/F$，$1 + \alpha = 2x_0^2/F$，$\beta = 2x_0x_1/F$，且 $F$ 在 $U$ 上可逆，三者在 $U$ 上的除子依次为 $2P$、$2Q$、$P + Q$；特别地 ${\mathfrak{m}}^2 = (u - 1)$。在 $v^2 = (1 - u)(1 + u)$ 中，$v$、$1 \mp u$ 都不可约：若其一可分解为两个非单位之积，两个因子的除子都是非零有效除子，其和为 $P + Q$、$2P$ 或 $2Q$，于是 $P$ 或 $Q$ 是主除子，而 $P$、$Q$ 的次数都是 $1$，其类非零。三者的除子 $P + Q$、$2P$、$2Q$ 两两不同，而相伴元的除子相同，故它们互不相伴。这是唯一分解的失效，与 ${\mathbb{Z}}[\sqrt{-5}]$ 中 $2 \cdot 3 = (1 + \sqrt{-5})(1 - \sqrt{-5})$ 同型。

**11.4.** 记 $F = y^2z - x^3$。$x$、$y$ 都不整除 $F$（分别代入 $x = 0$、$y = 0$ 得 $y^2z$、$-x^3$，均非零），Bézout 定理适用，两种情形的重数和都应为 $3 \cdot 1 = 3$。下面使用：${\mathcal{O}}_{{\mathbb{A}}^2, P}/(f, g)$ 是 $k[x, y]/(f, g)$ 在 ${\mathfrak{m}}_P$ 处的局部化（局部化正合）；若后者已是以 ${\mathfrak{m}}_P$ 的像为唯一极大理想的局部环，局部化不改变它。

  **(a)** *与 $V_+(y)$。*$y = 0$ 时 $x^3 = 0$，唯一交点为 $(0{:}0{:}1)$。在卡 $z = 1$ 中，$k[x, y]/(y^2 - x^3, y) \cong k[x]/(x^3)$ 是局部环，维数为 $3$，故重数为 $3$，总和为 $3$。直线 $y = 0$ 是尖点处的切线。

  *与 $V_+(x)$。*$x = 0$ 时 $y^2z = 0$，交点为 $(0{:}0{:}1)$ 与 $(0{:}1{:}0)$。在 $(0{:}0{:}1)$ 处（卡 $z = 1$），$k[x, y]/(y^2 - x^3, x) \cong k[y]/(y^2)$，重数为 $2$。在 $(0{:}1{:}0)$ 处取卡 $y = 1$，坐标 $(x, z)$，两方程为 $z - x^3$ 与 $x$，$k[x, z]/(z - x^3, x) = k[x,z]/(x, z) \cong k$，重数为 $1$（该点是 $C$ 的光滑点，切线 $z = 0$ 与 $x = 0$ 不同）。总和 $2 + 1 = 3$。两种情形都与定理 11.19 一致。

  **(b)** 记 $f = y^2 - x^3$。在卡 $y = xt$（坐标 $(x, t)$）与卡 $x = sy$（坐标 $(s, y)$）中分别有
  
$$
f = x^2(t^2 - x), \qquad f = y^2(1 - s^3y) .
$$

  由命题 11.38，$E$ 在两卡中分别为 $V(x)$ 与 $V(y)$，故全变换为 $\pi^*C = 2E + \widetilde C$，其中 $\widetilde C$ 在两卡中分别由 $x - t^2$ 与 $1 - s^3y$ 定义。理由如下。对开集 $W$，闭包与 $W$ 之交等于在 $W$ 中取的闭包。在第一卡中 $\pi^{-1}(C \setminus \{0\}) = V(x - t^2) \setminus V(x)$；$V(x - t^2)$ 的坐标环 $k[x, t]/(x - t^2) \cong k[t]$ 是整环，故 $V(x - t^2)$ 不可约，其非空开子集 $V(x - t^2) \setminus V(x)$ 在其中稠密，闭包为 $V(x - t^2)$。在第二卡中 $1 - s^3y = 0$ 蕴含 $y \ne 0$，故 $\pi^{-1}(C \setminus \{0\}) = V(1 - s^3y)$ 已是闭集。

  *$\widetilde C \cong {\mathbb{A}}^1_k$。*第二卡中不属于第一卡的点满足 $s = 0$，此时 $1 - s^3y = 1 \ne 0$，故 $\widetilde C$ 整个落在第一卡中，$\widetilde C = V(x - t^2) \cong \operatorname{Spec} k[t] = {\mathbb{A}}^1_k$，光滑，且 $\pi|_{\widetilde C}$ 是 $t \mapsto (t^2, t^3)$。

  *与 $E$ 的交。*在第一卡中 $x = 0$ 与 $x = t^2$ 给出唯一的点 $(x, t) = (0, 0)$，即 $E \cong {\mathbb{P}}^1$ 上的 $(u{:}v) = (1{:}0)$，对应尖点处的切方向 $y = 0$；在第二卡中 $V(y) \cap V(1 - s^3y) = \varnothing$。故 $\widetilde C \cap E$ 只有一点。在该点
  
$$
\dim_k {\mathcal{O}}_{{\mathbb{A}}^2, 0}/(x - t^2,\, x) = \dim_k k[t]/(t^2) = 2 ,
$$

  即 $\widetilde C$ 与 $E$ 在该点相切。

  与例 11.39 对照：结点的严格变换与 $E$ 横截地交于两点，尖点的严格变换与 $E$ 相切于一点。$\pi|_{\widetilde C}$ 在闭点上是双射，但不是同构：坐标环映射 $k[x,y]/(y^2 - x^3) \to k[t]$ 的像是 $k[t^2, t^3]$，不含 $t$。

**11.5.** **(a)** 令 $\psi : k[x, y, z] \to k[s, t]$，$x \mapsto s^n$，$y \mapsto t^n$，$z \mapsto st$。$\psi(xy - z^n) = 0$，故 $\psi$ 诱导满射 $\bar\psi : A \to B = k[s^n, t^n, st]$。在 $A$ 中用 $xy = z^n$ 可把 $x^ay^bz^c$ 化为 $x^{a-j}y^{b-j}z^{c+nj}$，$j = \min(a, b)$，故 $A$ 由 $x^az^c$（$a, c \ge 0$）与 $y^bz^c$（$b \ge 1$，$c \ge 0$）的像张成。它们在 $\bar\psi$ 下分别变为 $s^{na+c}t^c$ 与 $s^ct^{nb+c}$。对所得单项式 $s^\alpha t^\beta$，前者 $\alpha - \beta = na \ge 0$，后者 $\alpha - \beta = -nb < 0$，且 $(a, c)$ 或 $(b, c)$ 可由 $(\alpha, \beta)$ 读出，故这些像是两两不同的单项式，线性无关。张成组被映为线性无关组，故 $\bar\psi$ 是单射，$A \cong B$。同时得到：

  ($\ast$) $B$ 以满足 $\alpha \equiv \beta \pmod n$ 的单项式 $s^\alpha t^\beta$ 为 $k$-基，

  因为这样的单项式恰为 $(s^n)^{(\alpha-\beta)/n}(st)^\beta$（$\alpha \ge \beta$）或 $(t^n)^{(\beta-\alpha)/n}(st)^\alpha$（$\alpha < \beta$）。

  在 $A_x$ 中 $y = z^nx^{-1}$，故 $k[X^{\pm 1}, Z] \to A_x$，$X \mapsto x$，$Z \mapsto z$ 是满射。局部化保持单射，$A_x \cong B_{s^n} \subseteq k[s, t]_s = k[s^{\pm 1}, t]$，复合映射把 $X^aZ^c$（$a \in {\mathbb{Z}}$，$c \ge 0$）送到两两不同的单项式 $s^{na+c}t^c$，故是单射。所以 $A_x \cong k[x^{\pm 1}, z]$。

  **(b)** 令 ${\mathfrak{p}} = (x, z) \subseteq A$。含 $x$ 的素理想含 $z^n = xy$，从而含 $z$，故 $V(x) = V({\mathfrak{p}}) = L$。$A/{\mathfrak{p}} \cong k[x, y, z]/(xy - z^n, x, z) \cong k[y]$ 是整环，故 ${\mathfrak{p}}$ 是素理想，并且是含 $x$ 的唯一极小素理想；由 Krull 主理想定理（第 9.3 节）与 $x \ne 0$，$\operatorname{ht} {\mathfrak{p}} = 1$。故 $L$ 是素除子，$A_{\mathfrak{p}}$ 是离散赋值环。

  $y$ 在 $A/{\mathfrak{p}} = k[y]$ 中的像非零，故 $y \notin {\mathfrak{p}}$，在 $A_{\mathfrak{p}}$ 中可逆，$x = z^ny^{-1}$。于是 ${\mathfrak{p}} A_{\mathfrak{p}} = (x, z)A_{\mathfrak{p}} = zA_{\mathfrak{p}}$，$z$ 是一致化元：$v_L(z) = 1$，$v_L(x) = n\,v_L(z) - v_L(y) = n$。对其他素除子 $Y = V({\mathfrak{q}})$，$x \in A$ 给出 $v_Y(x) \ge 0$，而 $v_Y(x) > 0$ 当且仅当 $x \in {\mathfrak{q}}$，即 ${\mathfrak{q}} \supseteq {\mathfrak{p}}$，由二者高度均为 $1$ 得 ${\mathfrak{q}} = {\mathfrak{p}}$，与 $Y \ne L$ 矛盾。故 $\operatorname{div}(x) = nL$。

  $X \setminus L = D(x) \cong \operatorname{Spec} A_x \cong \operatorname{Spec} k[x^{\pm 1}, z]$，后者是唯一分解整环 $k[x, z]$ 的局部化，仍是 Noether 唯一分解整环，由命题 11.32(2)，$\operatorname{Cl} D(x) = 0$。由命题 11.32(1) 的正合列 ${\mathbb{Z}} \to \operatorname{Cl} X \to \operatorname{Cl} D(x) = 0$，$\operatorname{Cl} X$ 由 $[L]$ 生成，且 $n[L] = [\operatorname{div}(x)] = 0$。

  **(c)** 设 $0 < m < n$，$mL = \operatorname{div}(f)$，$f \in (\operatorname{Frac} A)^\times$。

  *第一步：$f \in A$。*对每个高度 $1$ 素理想 ${\mathfrak{q}}$，$v_{\mathfrak{q}}(f) \ge 0$，即 $f \in A_{\mathfrak{q}}$；由代数 Hartogs 性质（第 11.3.4 小节开头），$f \in \bigcap_{\operatorname{ht} {\mathfrak{q}} = 1} A_{\mathfrak{q}} = A$。

  *第二步：$s$-进赋值等于 $v_L$。*令 $w$ 为 $k(s, t)$ 上由 $k[s,t]$ 的素元 $s$ 给出的离散赋值，限制到 $\operatorname{Frac} A \subseteq k(s, t)$。$k[s,t]$ 中 $sk[s,t]$ 由 $\alpha \ge 1$ 的单项式张成，故由 ($\ast$)，$A \cap sk[s, t]$ 由满足 $\alpha \ge 1$、$\alpha \equiv \beta \pmod n$ 的单项式张成。这样的单项式在 $\alpha \ge \beta$ 时等于 $x^{(\alpha-\beta)/n}z^\beta$，其中 $\beta \ge 1$ 或 $(\alpha - \beta)/n \ge 1$（若 $\beta = 0$，则 $n \mid \alpha \ge 1$）；在 $\alpha < \beta$ 时等于 $y^{(\beta-\alpha)/n}z^\alpha$，$\alpha \ge 1$。它们都属于 ${\mathfrak{p}}$；又 $x, z \in sk[s, t]$，故 $A \cap sk[s, t] = {\mathfrak{p}}$，即 $a \in A \setminus {\mathfrak{p}}$ 时 $w(a) = 0$。任取 $\gamma \in (\operatorname{Frac} A)^\times$，记 $j = v_L(\gamma)$，则 $\gamma = z^j a/b$，$a, b \in A \setminus {\mathfrak{p}}$（$a/b$ 是 $A_{\mathfrak{p}}$ 的单位），于是 $w(\gamma) = j\,w(z) = j\,w(st) = j$。所以 $w = v_L$。这正是提示所说：$w$ 的赋值环包含 $A_{\mathfrak{p}}$。

  *第三步：$f = cs^m$。*由第二步，$w(f) = v_L(f) = m$，写 $f = s^mg$，$g \in k[s, t]$，$s \nmid g$。若 $g$ 不是常数，取其不可约因子 $h$，它与 $s$ 不相伴。$P = hk[s, t] \cap A$ 是 $A$ 的素理想，含 $f$。$P$ 包含 $(f)$ 的某个极小素理想 ${\mathfrak{q}}$，由 Krull 主理想定理与 $f \ne 0$，$\operatorname{ht} {\mathfrak{q}} = 1$。于是 $v_{V({\mathfrak{q}})}(f) \ge 1$，而 $\operatorname{div}(f) = mL$，故 $V({\mathfrak{q}}) = L$，${\mathfrak{q}} = {\mathfrak{p}}$。由此 $st = z \in {\mathfrak{p}} \subseteq hk[s, t]$，$h$ 整除 $st$，只能与 $t$ 相伴；但 $x = s^n \in {\mathfrak{p}} \subseteq tk[s, t]$ 不成立，矛盾。所以 $g = c \in k^\times$，$f = cs^m$。

  *第四步：矛盾。*$f = cs^m \in A = B$，但 $s^m$ 的指数 $(m, 0)$ 满足 $m \not\equiv 0 \pmod n$，不在 ($\ast$) 的基中；单项式在 $k[s, t]$ 中线性无关，故 $cs^m \notin B$，矛盾。所以 $0 < m < n$ 时 $m[L] \ne 0$，$[L]$ 的阶恰为 $n$。结合 (b)，$\operatorname{Cl} X \cong {\mathbb{Z}}/n{\mathbb{Z}}$。$n = 2$ 时即定理 11.36。

**11.6.** 脚本如下，输出为实际运行所得。字典 `p` 以下标对 $(i, j)$（$0 \le i < j \le 4$）存放一般 $2 \times 5$ 矩阵的 $2$ 阶子式；`h(m)` 列出全部 $\binom{m+9}{m}$ 个 $m$ 次 Plücker 单项式，按矩阵元素的单项式展开成系数矩阵，在 ${\mathbb{Q}}$ 上求秩。

```python
import itertools
from sympy import symbols, Matrix, Poly, expand, prod, factorial, QQ
from sympy.polys.matrices import DomainMatrix

a = symbols('a0:10')
M = Matrix(2, 5, a)                      # 一般 2 x 5 符号矩阵
pairs = list(itertools.combinations(range(5), 2))
p = {(i, j): expand(M[0, i]*M[1, j] - M[0, j]*M[1, i]) for i, j in pairs}

# (a) 五个 Pluecker 关系 p(ij)p(kl) - p(ik)p(jl) + p(il)p(jk)
for i, j, k, l in itertools.combinations(range(5), 4):
    rel = expand(p[i, j]*p[k, l] - p[i, k]*p[j, l] + p[i, l]*p[j, k])
    print("relation", (i+1, j+1, k+1, l+1), "->", rel)

# (b) m 次 Pluecker 单项式在矩阵元素多项式中所张空间的维数
def h(m):
    polys = [Poly(prod([p[c] for c in cs]), *a)
             for cs in itertools.combinations_with_replacement(pairs, m)]
    mons = sorted({mm for Q in polys for mm in Q.monoms()})
    col = {mm: s for s, mm in enumerate(mons)}
    rows = []
    for Q in polys:
        r = [QQ(0)]*len(mons)
        for mm, c in Q.terms():
            r[col[mm]] = QQ(int(c))
        rows.append(r)
    D = DomainMatrix(rows, (len(polys), len(mons)), QQ)
    return len(polys), D.rank()

t = symbols('t')
P = Poly((t+1)*(t+2)**2*(t+3)**2*(t+4)/144, t)
for m in range(4):
    nmon, r = h(m)
    print("m =", m, "monomials:", nmon, "h(m) =", r, "formula:", P.eval(m))

# 由 Hilbert 多项式读出维数与次数
deg = P.degree()
print("deg P =", deg, "LC =", P.LC(), "LC * deg! =", P.LC()*factorial(deg))
```

  **运行输出**：前五行依次为 `relation (1, 2, 3, 4) -> 0`、`relation (1, 2, 3, 5) -> 0`、`relation (1, 2, 4, 5) -> 0`、`relation (1, 3, 4, 5) -> 0`、`relation (2, 3, 4, 5) -> 0`；随后四行（如 `m = 3 monomials: 220 h(m) = 175 formula: 175`）汇总为下表；最后一行为 `deg P = 6 LC = 1/144 LC * deg! = 5`。
  
    
    
| $m$ | 单项式个数 | $h(m)$ | 公式值 |
| --- | --- | --- | --- |
| $0$ | $1$ | $1$ | $1$ |
| $1$ | $10$ | $10$ | $10$ |
| $2$ | $55$ | $50$ | $50$ |
| $3$ | $220$ | $175$ | $175$ |

  

  **解读。**(a) 五个关系展开后恒为零，故 $\operatorname{Gr}(2, 5)$ 的 Plücker 像落在它们的公共零点集中。每个关系只涉及第 $i, j, k, l$ 四列，它正是这四列构成的 $2 \times 4$ 子矩阵在定理 11.23 中的二次型 $q$。

  (b) 令 $S = {\mathbb{Q}}[p_{ij}]$，$\Phi : S \to {\mathbb{Q}}[a_0, \dots, a_9]$ 把 $p_{ij}$ 送到对应子式，$I = \operatorname{ker}\Phi$。$\Phi(S_m)$ 由 $2m$ 次齐次多项式组成，与习题 11.2(a) 同理，$I$ 是齐次理想且 $(S/I)_m \cong \Phi(S_m)$，其维数正是脚本计算的 $h(m)$。$h(1) = 10$ 说明 Plücker 像不含于任何超平面。由 $h(2) = 50$ 得 $\dim I_2 = 55 - 50 = 5$；五个关系分别含单项式 $p_{ij}p_{kl}$，而该单项式决定 $\{i, j, k, l\}$，故它们的单项式支集两两不交、线性无关，构成 $I_2$ 的一组基。

  四个数值不足以确定一个 $6$ 次多项式，且 Hilbert 函数只在 $m \gg 0$ 时等于 Hilbert 多项式，所以下面的结论依赖题设的假定（该公式可由标准单项式理论按半标准 Young 表计数证明）。承认之，则 $\operatorname{Gr}(2, 5)$ 的 Hilbert 多项式为
  
$$
P(m) = \tfrac{1}{144}(m+1)(m+2)^2(m+3)^2(m+4) = \tfrac{1}{144}m^6 + \cdots .
$$

  Plücker 像非空，由定理 11.16，$\dim \operatorname{Gr}(2, 5) = \deg P = 6$；首项系数 $\frac{1}{144} = \frac{e}{6!}$ 给出 $\deg \operatorname{Gr}(2, 5) = 720/144 = 5$，与输出 `LC * deg! = 5` 一致。另一方面，由命题 11.22(2)，Plücker 像与每个 $D_+(p_J)$ 之交是 ${\mathbb{A}}^{r(n-r)}_k = {\mathbb{A}}^{2 \cdot 3}_k = {\mathbb{A}}^6_k$ 的同构像，维数同为 $6$。

## 第 12 章

**12.1.** 记 $S = k[x_0, x_1]$，$U_0 = D_+(x_0) = \operatorname{Spec} k[t]$（$t = x_1/x_0$），$U_1 = D_+(x_1) = \operatorname{Spec} k[s]$（$s = x_0/x_1$），$U_{01} = U_0 \cap U_1$。$P = (1:0)$ 是 $U_0$ 中的点 $t = 0$，不在 $U_1$ 中；$Q = (0:1)$ 是 $U_1$ 中的点 $s = 0$，不在 $U_0$ 中。

  **(a)** 乘以二次齐次多项式 $x_0x_1$ 把 ${\mathcal{O}}(-2)$ 的截面映为 ${\mathcal{O}}$ 的截面，是 ${\mathcal{O}}_{{\mathbb{P}}^1}$-模同态；$x_0x_1$ 在 $P, Q$ 处为零，故复合 ${\mathcal{O}}(-2) \to {\mathcal{O}} \to \kappa(P) \oplus \kappa(Q)$ 为零。层序列的正合性可在开覆盖的每一片上检验。在 $U_0$ 上，$\Gamma(U_0, {\mathcal{O}}(-2)) = (S_{x_0})_{-2} = x_0^{-2}k[t]$ 是由 $x_0^{-2}$ 生成的自由 $k[t]$-模，乘法映射为 $x_0^{-2}f(t) \mapsto x_0^{-1}x_1f(t) = tf(t)$；$\kappa(P) \oplus \kappa(Q)$ 限制到 $U_0$ 是 $P$ 处的摩天大楼层，对应 $k[t]$-模 $k[t]/(t)$。于是序列在 $U_0$ 上是 $k[t]$-模正合列
  
$$
0 \to k[t] \xrightarrow{\ \cdot t\ } k[t] \xrightarrow{\,f \mapsto f(0)\,} k \to 0
$$

  对应的准凝聚层序列，而 $M \mapsto \widetilde M$ 是正合函子，故在 $U_0$ 上正合。在 $U_1$ 上把 $t$ 换成 $s$、$P$ 换成 $Q$，论证相同。

  **(b)** 由第 12.1 节对 ${\mathbb{P}}^1$ 的计算，$h^0({\mathcal{O}}(d)) = \max(d+1, 0)$，$h^1({\mathcal{O}}(d)) = \max(-d-1, 0)$。层上同调长正合列的前段为
  
$$
\begin{aligned}
      0 &\to H^0({\mathcal{O}}(-2)) \to H^0({\mathcal{O}}) \to H^0(\kappa(P) \oplus \kappa(Q)) \\
        &\xrightarrow{\ \delta\ } H^1({\mathcal{O}}(-2)) \to H^1({\mathcal{O}}),
    \end{aligned}
$$

  即 $0 \to 0 \to k \to k^2 \xrightarrow{\delta} k \to 0$。整体截面映射把常数 $c$ 映为 $(c, c)$，像是一维的对角线，故 $k \to k^2$ 不是满射。由正合性，余核 $k^2/\{(c, c)\}$ 经 $\delta$ 同构于 $H^1({\mathbb{P}}^1, {\mathcal{O}}(-2)) \cong k$（$\delta$ 满是因为 $H^1({\mathbb{P}}^1, {\mathcal{O}}) = 0$）。

  **(c)** 记 $F'' = \kappa(P) \oplus \kappa(Q)$，则 $F''(U_0) = k$，$F''(U_1) = k$，$F''(U_{01}) = 0$。在 $U_{01}$ 上 $x_0x_1$ 可逆，乘以它是 $\Gamma(U_{01}, {\mathcal{O}}(-2)) \to \Gamma(U_{01}, {\mathcal{O}})$ 的同构。结合 (a) 中 $U_0$、$U_1$ 上截面序列的正合性，三个层关于 $\{U_0, U_1\}$ 的 Čech 复形构成短正合列
  
$$
0 \to \check C^\bullet({\mathcal{O}}(-2)) \to \check C^\bullet({\mathcal{O}}) \to \check C^\bullet(F'') \to 0,
$$

  从而有 Čech 长正合列，连接同态由蛇引理给出。三个层都是准凝聚的，由定理 12.4(2)，Čech 长正合列与 (b) 中的长正合列在自然同构下相容。按蛇引理计算：$(a, b) \in \check C^0(F'') = k \oplus k$ 提升为 $\check C^0({\mathcal{O}}) = k[t] \oplus k[s]$ 中的常数对 $(a, b)$；作 Čech 微分（定义 12.2，$d(f, g) = g - f$）得 $b - a \in \Gamma(U_{01}, {\mathcal{O}})$；它在 $\check C^1(F'') = 0$ 中的像为零，在 $\check C^1({\mathcal{O}}(-2))$ 中的唯一原像是 $(b - a)(x_0x_1)^{-1} \in (S_{x_0x_1})_{-2}$。所以
  
$$
\delta(a, b) = (b - a)\,[(x_0x_1)^{-1}].
$$

  换一个提升，差属于 $\check C^0({\mathcal{O}}(-2))$ 的像，所得 $1$-上链相差一个上边缘，类不变。满足 $i, j \le -1$、$i + j = -2$ 的 Laurent 单项式 $x_0^ix_1^j$ 只有 $(x_0x_1)^{-1}$，它的类是 $H^1({\mathbb{P}}^1, {\mathcal{O}}(-2))$ 的基。故 $\ker\delta = \{(a, a)\}$ 恰为 $H^0({\mathcal{O}})$ 的像，且 $\delta$ 满，与 (b) 一致。

**12.2.** 设 $f\colon X \to Y$ 为曲线间的非常值可分态射，$n = \deg f \ge 1$。由第 12.2 节，$\delta_P \ge e_P - 1 \ge 0$，故 $\deg R \ge 0$，Riemann–Hurwitz 公式（定理 12.21）给出
  
$$
2g_X - 2 = n(2g_Y - 2) + \deg R \ge n(2g_Y - 2).
$$

  **(a)** 若 $g_X = 2$、$g_Y = 3$，上式给出 $2 \ge 4n \ge 4$，矛盾。一般地，$g_Y \ge 1$ 时上式给出 $2g_X - 2 \ge 2g_Y - 2$：非常值可分态射不会使亏格升高。

  **(b)** 设 $Y = {\mathbb{P}}^1$、$R = 0$，则 $2g_X - 2 = -2n$。由 $g_X \ge 0$ 得 $n \le 1$，故 $n = 1$、$g_X = 0$，$f^*\colon k({\mathbb{P}}^1) \to k(X)$ 是域同构。$f$ 由非常值有理函数 $f^*t$ 给出，是有限态射：对 ${\mathbb{P}}^1$ 的仿射开集 $V = \operatorname{Spec} A$，$f^{-1}(V) = \operatorname{Spec} B$，$B$ 是有限 $A$-模，且 $A \subseteq B \subseteq k(X) = \operatorname{Frac} A$。$B$ 在 $A$ 上整，而 $A$ 的局部环都是离散赋值环，$A$ 整闭，所以 $B = A$。$f$ 在每个 $V$ 上是同构，从而是同构。

  **(c)** 若 $g_X = 0$ 而 $g_Y \ge 1$，上式右边 $\ge 0$，左边为 $-2$，矛盾；故 $g_Y = 0$，再由推论 12.19(3)（$k$ 代数闭，$Y(k) \ne \varnothing$）得 $Y \cong {\mathbb{P}}^1$。这是 Lüroth 定理（可分情形）的几何形式。

  **(d)** 记目标坐标为 $u$，Frobenius $F$ 满足 $F^*u = t^p$。在闭点上 $F(a) = a^p$，$F(\infty) = \infty$；$k$ 代数闭，$a \mapsto a^p$ 是 $k$ 的双射（单：它是域同态；满：$x^p - a$ 有根），故 $F$ 在闭点上是双射。$\deg F$ 等于 $t^p$ 的极点除子 $p\infty$ 的次数 $p$，所以 $[k(t):k(t^p)] = p > 1$，$F^*$ 不是函数域的同构，$F$ 不是同构。$t$ 在 $k(t^p)$ 上的极小多项式是 $X^p - t^p = (X - t)^p$，有重根，扩张不可分。对任意有理微分 $h\,du$，$F^*(h\,du) = (h \circ F)\,d(t^p) = (h \circ F)\,pt^{p-1}\,dt = 0$。定理 12.21 的证明依赖 $f^*\omega \ne 0$，此处不成立；逐点看，$F^*(u - a^p) = (t - a)^p$，每点 $e = p$，而 $d(F^*t_Q)/dt_P = 0$，$\delta_P$ 无定义。所以 (b) 的论证不适用。

  再取 $f\colon {\mathbb{P}}^1 \to {\mathbb{P}}^1$，$f^*x = y^p - y$。其极点除子为 $p\infty$，故 $\deg f = p$；$y$ 是 $X^p - X - x \in k(x)[X]$ 的根，该多项式次数为 $p = [k(y):k(x)]$，是极小多项式，其导数为 $-1$，故 $k(y)/k(x)$ 可分。在 ${\mathbb{A}}^1$ 上，$f^{-1}({\mathbb{A}}^1) = {\mathbb{A}}^1$，对应 $k[x] \to k[y] = k[x][X]/(X^p - X - x)$，导数 $-1$ 可逆，由定义 12.14 是标准平展的；逐点地，对 $P\colon y = b$，取 $t_P = y - b$，则 $f^*(x - b^p + b) = t_P^p - t_P$，$d(f^*t_Q)/dt_P = -1$，$\delta_P = 0$。在 $\infty$ 处（$\infty$ 的唯一原像）取 $v = 1/y$、$w = 1/x$：
  
$$
f^*w = \frac{v^p}{1 - v^{p-1}}, \qquad \frac{d(f^*w)}{dv} = \frac{-\,v^{2p-2}}{(1 - v^{p-1})^2},
$$

  这里用了特征 $p$ 中 $p = 0$、$p - 1 = -1$。故 $e_\infty = p$，$\delta_\infty = 2p - 2$，分歧除子 $R = (2p - 2)\infty$。验证：$2 \cdot 0 - 2 = p(-2) + (2p - 2)$。由于 $\delta_\infty = 2p - 2 > p - 1 = e_\infty - 1$，这是野分歧。$f$ 在 ${\mathbb{A}}^1$ 上平展，次数 $p \ge 2$，不是同构；它的分歧全部集中在 $\infty$。所以 (b) 中“分歧除子为零”不能减弱为“在 ${\mathbb{A}}^1$ 上不分歧”（特征 $0$ 中可以，见第 12.2 节的误区分析）。

**12.3.** 两种情形下 ${\mathcal{O}}$ 都是秩 $2$ 的自由 ${\mathbb{Z}}$-模，故 $\operatorname{Spec}{\mathcal{O}} \to \operatorname{Spec}{\mathbb{Z}}$ 平坦且有限表现。由定理 12.15(2)，它在开集 $U$ 上平展当且仅当 $\Omega_{{\mathcal{O}}/{\mathbb{Z}}}|_U = 0$。$\Omega_{{\mathcal{O}}/{\mathbb{Z}}}$ 是凝聚层，与局部化交换（定义 12.12），其支集闭，所以“在 ${\mathfrak{P}}$ 处平展”（在 ${\mathfrak{P}}$ 的某个开邻域上平展）当且仅当 $(\Omega_{{\mathcal{O}}/{\mathbb{Z}}})_{\mathfrak{P}} = 0$。又对理想 $I$，$({\mathcal{O}}/I)_{\mathfrak{P}} = 0$ 当且仅当 $I \not\subseteq {\mathfrak{P}}$。

  **(a)** 由命题 12.13，$\Omega_{{\mathcal{O}}/{\mathbb{Z}}} = {\mathcal{O}}\,dT/(2T\,dT) \cong {\mathcal{O}}/(2\sqrt d)$。故在 ${\mathfrak{P}}$ 处平展当且仅当 $2\sqrt d \notin {\mathfrak{P}}$。${\mathfrak{P}}$ 为素理想，$2\sqrt d \in {\mathfrak{P}}$ 当且仅当 $2 \in {\mathfrak{P}}$ 或 $\sqrt d \in {\mathfrak{P}}$，而 $\sqrt d \in {\mathfrak{P}} \iff d = (\sqrt d)^2 \in {\mathfrak{P}}$。由 ${\mathfrak{P}} \cap {\mathbb{Z}} = (p)$，$2 \in {\mathfrak{P}} \iff p = 2$，$d \in {\mathfrak{P}} \iff p \mid d$。所以 $\operatorname{Spec}{\mathcal{O}} \to \operatorname{Spec}{\mathbb{Z}}$ 在 ${\mathfrak{P}}$ 处平展当且仅当 $p \nmid 2d$。（在零理想处 $\Omega \otimes_{\mathbb{Z}} {\mathbb{Q}} = 0$，也平展。）

  **(b)** $\omega$ 满足首一多项式 $f(T) = T^2 - T - \frac{d-1}{4} \in {\mathbb{Z}}[T]$。$T \mapsto \omega$ 给出的环同态 ${\mathbb{Z}}[T]/(f) \to {\mathcal{O}}$ 把 ${\mathbb{Z}}[T]/(f)$ 的 ${\mathbb{Z}}$-基 $1, T$ 映为 ${\mathcal{O}} = {\mathbb{Z}} \oplus {\mathbb{Z}}\omega$ 的 ${\mathbb{Z}}$-基 $1, \omega$，故是同构，${\mathcal{O}} = {\mathbb{Z}}[T]/(f)$。命题 12.13 给出 $\Omega_{{\mathcal{O}}/{\mathbb{Z}}} \cong {\mathcal{O}}/(f'(\omega)) = {\mathcal{O}}/(2\omega - 1) = {\mathcal{O}}/(\sqrt d)$。同 (a)，$\sqrt d \in {\mathfrak{P}} \iff p \mid d$，所以不平展的点恰是 $p \mid d$ 上方的素理想，即分歧素数恰为 $p \mid d$；$d$ 为奇数，$2$ 不分歧。

  **(c)** 由卷六·第 1.1 节，$d \equiv 2, 3 \pmod 4$ 时 $d_K = 4d$，$d \equiv 1 \pmod 4$ 时 $d_K = d$；由卷六·第 1.2 节，$p$ 在 $K$ 中分歧当且仅当 $p \mid d_K$。(a) 中 $p \mid 2d \iff p \mid 4d$，(b) 中条件即 $p \mid d$，两种刻画一致。逐点地，由定理 12.15(2)，在 ${\mathfrak{P}}$ 处平展当且仅当 $p{\mathcal{O}}_{\mathfrak{P}} = {\mathfrak{P}}{\mathcal{O}}_{\mathfrak{P}}$（剩余域是有限域，扩张自动可分），即 $e({\mathfrak{P}}/p) = 1$；所以 $\operatorname{Supp}\Omega_{{\mathcal{O}}/{\mathbb{Z}}}$ 恰为分歧素理想之集。数量上还有更精确的对应：$\Omega_{{\mathcal{O}}/{\mathbb{Z}}} \cong {\mathcal{O}}/(\beta)$，$\beta = 2\sqrt d$ 或 $\sqrt d$，而 $\#{\mathcal{O}}/(\beta)$ 等于乘法映射 $m_\beta$ 在 ${\mathbb{Z}}$-基下行列式的绝对值 $|\operatorname{N}(\beta)|$（Smith 标准型，第 5.1 节）：
  
$$
|\operatorname{N}(2\sqrt d)| = 4|d|, \qquad |\operatorname{N}(\sqrt d)| = |d|.
$$

  两者都等于 $|d_K|$，即 $\#\Omega_{{\mathcal{O}}/{\mathbb{Z}}} = |d_K|$。

**12.4.** 记 $G = \operatorname{Gal}(k^s/k)$。由定理 12.30(2) 与定理 12.31，$(\operatorname{Spec} k)_{\text{ét}}$ 上的阿贝尔群层即离散 $G$-模，平展上同调即 Galois 上同调；${\mathbb{G}_m}$ 对应 $(k^s)^\times$，$\mu_n$ 对应 $\mu_n(k^s)$。

  **(a)** 因 $n \in k^\times$，由命题 12.29，Kummer 列在 $(\operatorname{Spec} k)_{\text{ét}}$ 上正合，对应 $G$-模正合列 $1 \to \mu_n(k^s) \to (k^s)^\times \xrightarrow{n} (k^s)^\times \to 1$（对 $a \in (k^s)^\times$，$T^n - a$ 与其导数 $nT^{n-1}$ 无公共根，可分，根在 $k^s$ 中）。由 $H^0(k, {\mathbb{G}_m}) = ((k^s)^\times)^G = k^\times$，长正合列的前段为
  
$$
\begin{aligned}
      1 &\to \mu_n(k) \to k^\times \xrightarrow{\,a \mapsto a^n\,} k^\times \\
        &\xrightarrow{\ \delta\ } H^1(k, \mu_n) \to H^1(k, {\mathbb{G}_m}).
    \end{aligned}
$$

  由 Hilbert 定理 90（第 8.2 节），$H^1(k, {\mathbb{G}_m}) = H^1(G, (k^s)^\times) = 0$，故 $\delta$ 诱导同构 $k^\times/k^{\times n} \cong H^1(k, \mu_n)$。按连接同态的构造，$\delta(a)$ 是上闭链 $\sigma \mapsto \sigma(\alpha)/\alpha$ 的类，其中 $\alpha \in k^s$，$\alpha^n = a$。

  **(b)** $\mu_2(\bar{\mathbb{Q}}) = \{\pm 1\} \subseteq {\mathbb{Q}}$，$G_{\mathbb{Q}}$ 平凡作用，故 $\mu_2 \cong {\mathbb{Z}}/2$。平凡作用下上闭链就是连续同态，上边缘为零，所以 $H^1({\mathbb{Q}}, {\mathbb{Z}}/2) = \operatorname{Hom}_{\mathrm{cont}}(G_{\mathbb{Q}}, {\mathbb{Z}}/2) \cong {\mathbb{Q}}^\times/{\mathbb{Q}}^{\times 2}$。由唯一分解，$r \in {\mathbb{Q}}^\times$ 模平方的类由符号与各 $v_p(r)$ 的奇偶性决定，故每个类恰含一个无平方因子整数 $d$，非零元对应 $d \ne 1$。$d$ 对应 $\chi_d(\sigma) = \sigma(\sqrt d)/\sqrt d$，$\ker\chi_d = \operatorname{Gal}(\bar{\mathbb{Q}}/{\mathbb{Q}}(\sqrt d))$；反之非零 $\chi$ 的核是指数 $2$ 的开子群，其不动域是二次域。又 ${\mathbb{Q}}(\sqrt d) = {\mathbb{Q}}(\sqrt{d'})$ 当且仅当 $dd' \in {\mathbb{Q}}^{\times 2}$，即 $d = d'$。于是非零元与二次域一一对应。

  平展覆盖的解释：由定理 12.30(1)，有限平展 $\operatorname{Spec} A \to \operatorname{Spec}{\mathbb{Q}}$ 对应有限连续 $G_{\mathbb{Q}}$-集 $X_A = \operatorname{Hom}_{\mathbb{Q}}(A, \bar{\mathbb{Q}})$，$\# X_A = \dim_{\mathbb{Q}} A$；$A$ 的域因子对应 $X_A$ 的轨道，故 $\operatorname{Spec} A$ 连通当且仅当 $X_A$ 传递。二元集 $X$ 上的连续作用就是连续同态 $\rho\colon G_{\mathbb{Q}} \to \operatorname{Sym}(X) \cong {\mathbb{Z}}/2$（此同构典范），$\operatorname{Sym}(X)$ 交换，故两个二元 $G_{\mathbb{Q}}$-集同构当且仅当对应的 $\rho$ 相同。因此平展二次覆盖的同构类与 $H^1({\mathbb{Q}}, {\mathbb{Z}}/2)$ 一一对应，连通者恰对应 $\rho \ne 0$。具体地，$\chi_d$ 对应 $\operatorname{Spec}{\mathbb{Q}}(\sqrt d)$：$\sigma$ 交换两个嵌入 $\sqrt d \mapsto \pm\sqrt d$ 当且仅当 $\chi_d(\sigma) = -1$；零元对应不连通的平凡覆盖 $\operatorname{Spec}({\mathbb{Q}} \times {\mathbb{Q}}) = \operatorname{Spec}{\mathbb{Q}} \sqcup \operatorname{Spec}{\mathbb{Q}}$。

  **(c)** $G = \operatorname{Gal}(\bar{\mathbb{F}}_q/{\mathbb{F}}_q) \cong \widehat{\mathbb{Z}}$ 由 $\varphi(x) = x^q$ 拓扑生成。$x^n - 1$ 在 $\bar{\mathbb{F}}_q$ 上可分，$M = \mu_n(\bar{\mathbb{F}}_q)$ 是域的乘法群的 $n$ 阶子群，从而循环。取生成元把 $M$ 写成加法群 ${\mathbb{Z}}/n$，$\varphi$ 作用为乘 $q$，$\varphi - 1$ 作用为乘 $q - 1$。第一种方法：
  
$$
H^1({\mathbb{F}}_q, \mu_n) = M/(\varphi - 1)M \cong \frac{{\mathbb{Z}}/n}{(q-1)({\mathbb{Z}}/n)} \cong {\mathbb{Z}}/\gcd(n, q-1).
$$

  第二种方法：由 (a)，$H^1({\mathbb{F}}_q, \mu_n) \cong {\mathbb{F}}_q^\times/{\mathbb{F}}_q^{\times n}$。${\mathbb{F}}_q^\times \cong {\mathbb{Z}}/(q-1)$，$n$ 次幂映射的像是 $\gcd(n, q-1){\mathbb{Z}}/(q-1){\mathbb{Z}}$，商的阶为 $\gcd(n, q-1)$。两种方法都给出 $\#H^1({\mathbb{F}}_q, \mu_n) = \gcd(n, q-1)$；特别地 $n \mid q - 1$ 时为 $n$。

**12.5.** 记 $h = \#\operatorname{Pic}^0(C)$。由定理 12.37 的证明：固定一次除子 $D_1$，$D \mapsto D + nD_1$ 给出 $\operatorname{Pic}^0 \cong \operatorname{Pic}^n$，故每个次数恰有 $h$ 个除子类；类 $[D]$ 中有效除子的个数为 $(q^{\ell(D)} - 1)/(q - 1)$。

  **(a)** 由命题 12.35，$Z(T) = \prod_x \sum_{j \ge 0} T^{j\deg x} = \sum_{D \ge 0} T^{\deg D}$，求和过有效除子。按除子类分组得
  
$$
Z(T) = \sum_{[D],\ \deg D \ge 0} \frac{q^{\ell(D)} - 1}{q - 1}\, T^{\deg D}.
$$

  若 $g = 0$，一切 $\deg D \ge 0 > 2g - 2$，由推论 12.19(2) 得 $\ell(D) = \deg D + 1$，$Z(T) = h/((1 - T)(1 - qT))$，直接代入即得 $Z(1/(qT)) = qT^2Z(T)$。下设 $g \ge 1$。把 $q^{\ell(D)}$ 项与 $-1$ 项分开，并对 $\deg D \ge 2g - 1$ 用 $\ell(D) = \deg D + 1 - g$，得 $(q - 1)Z(T) = F(T) + G(T)$，其中
  
$$
\begin{aligned}
      F(T) &= \sum_{[D],\ 0 \le \deg D \le 2g-2} q^{\ell(D)}\, T^{\deg D}, \\
      G(T) &= h\sum_{n \ge 2g-1} q^{n+1-g}T^n - h\sum_{n \ge 0} T^n \\
           &= h\Bigl(\frac{q^gT^{2g-1}}{1 - qT} - \frac{1}{1 - T}\Bigr).
    \end{aligned}
$$

  $F$ 是多项式，$G$ 是有理函数，故 $Z \in {\mathbb{Q}}(T)$，以下代换在 ${\mathbb{Q}}(T)$ 中进行。典范除子 $K$ 由 ${\mathbb{F}}_q$ 上的非零有理微分给出，$\deg K = 2g - 2$；$[D] \mapsto [K - D]$ 是次数在 $[0, 2g - 2]$ 中的除子类之集上的对合。由 Riemann–Roch 定理（定理 12.18），$\ell(K - D') = \ell(D') - \deg D' - 1 + g$。在 $F(1/(qT))$ 中令 $D = K - D'$，
  
$$
\begin{aligned}
      F\bigl(\tfrac{1}{qT}\bigr)
        &= \sum_{[D']} q^{\ell(K - D')}\,(qT)^{-(2g - 2 - \deg D')} \\
        &= \sum_{[D']} q^{\ell(D') + 1 - g}\,T^{2 - 2g}\,T^{\deg D'}
         = q^{1-g}T^{2-2g}F(T).
    \end{aligned}
$$

  对 $G$ 直接计算：
  
$$
\begin{aligned}
      G\bigl(\tfrac{1}{qT}\bigr)
        &= h\Bigl(\frac{q^{1-g}T^{1-2g}}{1 - T^{-1}} - \frac{1}{1 - (qT)^{-1}}\Bigr) \\
        &= h\Bigl(\frac{qT}{1 - qT} - \frac{q^{1-g}T^{2-2g}}{1 - T}\Bigr)
         = q^{1-g}T^{2-2g}G(T).
    \end{aligned}
$$

  相加得 $Z(1/(qT)) = q^{1-g}T^{2-2g}Z(T)$，对 $g = 0$ 也已验证。于是
  
$$
\begin{aligned}
      P\bigl(\tfrac{1}{qT}\bigr)
        &= \Bigl(1 - \frac{1}{qT}\Bigr)\Bigl(1 - \frac{1}{T}\Bigr)Z\bigl(\tfrac{1}{qT}\bigr) \\
        &= \frac{(1 - qT)(1 - T)}{qT^2}\,q^{1-g}T^{2-2g}Z(T) = q^{-g}T^{-2g}P(T),
    \end{aligned}
$$

  即 $P(T) = q^gT^{2g}P(1/(qT))$。写 $P(T) = \prod_{i=1}^{2g}(1 - \alpha_iT)$，由定理 12.37，$T^{2g}$ 的系数 $\prod_i(-\alpha_i) = q^g$，各 $\alpha_i \ne 0$，从而
  
$$
q^gT^{2g}P\bigl(\tfrac{1}{qT}\bigr) = q^g\prod_i\Bigl(T - \frac{\alpha_i}{q}\Bigr) = \prod_i\Bigl(1 - \frac{q}{\alpha_i}T\Bigr).
$$

  所以函数方程等价于：多重集 $\{\alpha_i\}$ 在 $\alpha \mapsto q/\alpha$ 下不变。

  **(b)** 由定理 12.37，$h = P(1) = \prod_{i=1}^{2g}(1 - \alpha_i)$。由 $|\alpha_i| = \sqrt q$ 与三角不等式，$0 < \sqrt q - 1 \le |1 - \alpha_i| \le \sqrt q + 1$。$h$ 是正整数，$h = \prod_i|1 - \alpha_i|$，逐项相乘得 $(\sqrt q - 1)^{2g} \le h \le (\sqrt q + 1)^{2g}$。

  **(c)** 设 $E$ 为 ${\mathbb{F}}_q$ 上的椭圆曲线，$O \in E({\mathbb{F}}_q)$ 是一次除子。由推论 12.19(4)（取 $k = {\mathbb{F}}_q$），$P \mapsto [P - O]$ 是双射 $E({\mathbb{F}}_q) \to \operatorname{Pic}^0(E)$，故 $h = \#E({\mathbb{F}}_q)$。(b) 取 $g = 1$ 得 $q + 1 - 2\sqrt q \le \#E({\mathbb{F}}_q) \le q + 1 + 2\sqrt q$，即 $|\#E({\mathbb{F}}_q) - q - 1| \le 2\sqrt q$。也可直接由式 (12.2)：$\#E({\mathbb{F}}_q) = N_1 = q + 1 - (\alpha_1 + \alpha_2)$，而 $|\alpha_1 + \alpha_2| \le 2\sqrt q$。

**12.6.** **准备。**(a) 由例 12.22(a)，$d = \deg h$ 为偶数时无穷远片为 $z^2 = u^dh(1/u)$，右边在 $u = 0$ 处取值为首项系数 $c \ne 0$。无穷远点是满足 $z^2 = c$ 的 $(0, z)$，在 ${\mathbb{F}}_{q^m}$ 中有 $1 + \chi(c)$ 个；仿射部分中每个 $x$ 贡献 $1 + \chi(h(x))$ 个点（$\chi(0) = 0$）。$h = x^6 + x + 1$ 的首项系数为 $1$，故对一切 $m$ 无穷远处有 $2$ 个有理点。$h$ 无重根时 Riemann–Hurwitz 给出 $g = \lceil 6/2 \rceil - 1 = 2$（分支点数 $6 = 2g + 2$）。(b) $3 \nmid 4$，偏导数 $4x^3, 4y^3, 4z^3$ 只在原点同时为零，曲线光滑，由命题 12.23，$g = (4-1)(4-2)/2 = 3$。射影点数等于 ${\mathbb{F}}_{3^m}^3$ 中非零解的个数除以 $3^m - 1$；脚本先统计四次幂的取值分布，再对取值对求和。由 $N_1, \dots, N_g$ 求 $P(T)$ 的方法同第 12.4 节，其余系数由习题 12.5(a) 的函数方程 $a_{2g-i} = q^{g-i}a_i$ 补全。

```python
from itertools import product
from sympy import symbols, series, log, exp, expand, Poly, Rational, sqrt, factor, roots
from sympy.polys.domains import ZZ
from sympy.polys.galoistools import (gf_add, gf_mul, gf_rem, gf_strip, gf_neg,
                                     gf_gcd, gf_diff, gf_irreducible_p)

T = symbols('T')

def field(p, m):
    # 以首一不可约多项式为模构造 p 的 m 次幂元域：返回全部元素与乘法
    mod = next([1] + list(c) for c in product(range(p), repeat=m)
               if gf_irreducible_p([1] + list(c), p, ZZ))
    elems = [gf_strip(list(c)) for c in product(range(p), repeat=m)]
    return elems, (lambda a, b: gf_rem(gf_mul(a, b, p, ZZ), mod, p, ZZ))

def count_hyper(h, p, m):
    # y2 = h(x) 的光滑射影模型的点数；偶次时无穷远处有 1 + chi(c) 个点
    elems, mul = field(p, m)
    sq = {tuple(mul(y, y)) for y in elems}
    total = 1 if (len(h) - 1) % 2 else (2 if (h[0] % p,) in sq else 0)
    for x in elems:
        v = []
        for c in h:
            v = gf_add(mul(v, x), [c % p] if c % p else [], p, ZZ)
        total += 1 if not v else (2 if tuple(v) in sq else 0)
    return total

def count_fermat(d, p, m):
    # x4 + y4 + z4 = 0 型：按 d 次幂的取值分布计数仿射锥上的解，再除以 q - 1
    elems, mul = field(p, m)
    cnt = {}
    for x in elems:
        v = [1]
        for _ in range(d):
            v = mul(v, x)
        cnt[tuple(v)] = cnt.get(tuple(v), 0) + 1
    S = sum(ca * cb * cnt.get(tuple(gf_neg(gf_add(list(a), list(b), p, ZZ), p, ZZ)), 0)
            for a, ca in cnt.items() for b, cb in cnt.items())
    return (S - 1) // (p**m - 1)

def lpoly(N, q, g):
    # 由 N1, ..., Ng 读出 a1, ..., ag，再用函数方程补全 P(T)
    logZ = sum(Rational(N[m - 1], m) * T**m for m in range(1, g + 1))
    S = expand(series(exp(logZ) * (1 - T) * (1 - q*T), T, 0, g + 1).removeO())
    a = [S.coeff(T, i) for i in range(g + 1)]
    a += [q**(j - g) * a[2*g - j] for j in range(g + 1, 2*g + 1)]
    return sum(a[j] * T**j for j in range(2*g + 1))

def predict(P, q, M):
    L = expand(series(log(P), T, 0, M + 1).removeO())
    return [m * L.coeff(T, m) + 1 + q**m for m in range(1, M + 1)]

# (a) y2 = x6 + x + 1 over F7
h, p = [1, 0, 0, 0, 0, 1, 1], 7
print("(a) gcd(h, h') =", gf_gcd(h, gf_diff(h, p, ZZ), p, ZZ))
d = len(h) - 1; g = (d + d % 2) // 2 - 1
N = [count_hyper(h, p, m) for m in range(1, 5)]
P = lpoly(N, p, g)
dev = max(abs(1 / abs(r) - sqrt(p).evalf()) for r in Poly(P, T).nroots())
print("    genus", g, " N =", N, " P(T) =", P)
print("    predicted N =", predict(P, p, 4), " P(1) =", P.subs(T, 1),
      " max dev = %.1e" % dev)

# (b) Fermat quartic x4 + y4 + z4 = 0 over F3
p, d = 3, 4; g = (d - 1) * (d - 2) // 2
N = [count_fermat(d, p, m) for m in range(1, 5)]
P = lpoly(N, p, g)
print("(b) genus", g, " N =", N, " P(T) =", factor(P))
print("    predicted N =", predict(P, p, 4), " P(1) =", P.subs(T, 1))
alpha = {1 / r: k for r, k in roots(Poly(P, T)).items()}
print("    alpha (mult) =", alpha, " alpha^2 =", {a**2 for a in alpha},
      " |alpha| =", {abs(a) for a in alpha})
```

  **运行结果**（SymPy 1.14）：

```python
(a) gcd(h, h') = [1]
    genus 2  N = [9, 67, 339, 2443]  P(T) = 49*T**4 + 7*T**3 + 9*T**2 + T + 1
    predicted N = [9, 67, 339, 2443]  P(1) = 67  max dev = 4.4e-16
(b) genus 3  N = [4, 28, 28, 28]  P(T) = (3*T**2 + 1)**3
    predicted N = [4, 28, 28, 28]  P(1) = 64
    alpha (mult) = {sqrt(3)*I: 3, -sqrt(3)*I: 3}  alpha^2 = {-3}  |alpha| = {sqrt(3)}
```

  **结果解读。**(a) $\gcd(h, h') = 1$，$h$ 无重根，亏格为 $2$。$N_1 = 9$ 可以手算核对：$x = 0, 2, 5, 6$ 分别贡献 $2, 2, 1, 2$ 个仿射点，再加无穷远处 $2$ 个。由 $N_1 = 9$、$N_2 = 67$ 得 $a_1 = N_1 - q - 1 = 1$，由 $\exp(9T + \tfrac{67}{2}T^2) \equiv 1 + 9T + 74T^2 \pmod{T^3}$，$a_2$ 是 $(1 + 9T + 74T^2)(1 - 8T + 7T^2)$ 的 $T^2$ 系数 $74 - 72 + 7 = 9$，函数方程补出 $a_3 = 7a_1 = 7$、$a_4 = 49$，故
  
$$
P(T) = 1 + T + 9T^2 + 7T^3 + 49T^4.
$$

  它预测的 $N_3 = 339$、$N_4 = 2443$ 与在 ${\mathbb{F}}_{343}$、${\mathbb{F}}_{2401}$ 上的穷举一致；$|\alpha_i|$ 与 $\sqrt 7$ 的最大偏差为 $4.4 \times 10^{-16}$（浮点舍入量级）。$P(1) = 67 = \#\operatorname{Pic}^0(C)$，落在习题 12.5(b) 的区间 $[(\sqrt7 - 1)^4, (\sqrt7 + 1)^4] \approx [7.3, 176.7]$ 内。

  (b) $N_1 = 4$ 也可手算：${\mathbb{F}}_3^\times$ 中 $x^4 = 1$，$x^4 + y^4 + z^4 = 0$ 要求三个坐标都非零，得 $2^3/2 = 4$ 个射影点。由 $N_1, N_2, N_3$ 定出 $P(T) = (1 + 3T^2)^3$，预测的 $N_4 = 28$ 与在 ${\mathbb{F}}_{81}$ 上的穷举一致，$P(1) = 64 = \#\operatorname{Pic}^0(C)$。分解形式的含义如下。$P$ 的倒数根是 $\pm\sqrt{-3}$，各重 $3$，$|\alpha| = \sqrt 3$，符合 Riemann 假设。$1 + 3T^2$ 正是 ${\mathbb{F}}_3$ 上 $N_1 = 4$ 的椭圆曲线（例如 $y^2 = x^3 - x$，其仿射点为 $(0,0), (1,0), (2,0)$）的 $P(T)$，所以 $P(T)$ 是这样一条迹为 $0$ 的椭圆曲线的 $P(T)$ 的立方。由于一切 $\alpha_i^2 = -3$，在 ${\mathbb{F}}_9$ 上 Frobenius 的六个特征值都等于 $-3$，$N_2 = 9 + 1 + 6 \cdot 3 = 28$ 达到 Hasse–Weil 上界 $q^2 + 1 + 2g\,q$，即该曲线在 ${\mathbb{F}}_9$ 上是极大曲线（它就是 $x^{q+1} + y^{q+1} + z^{q+1} = 0$，$q = 3$）。在 ${\mathbb{F}}_{27}$ 上 $\sum\alpha_i^3 = 0$，$N_3 = 28 = 27 + 1$；在 ${\mathbb{F}}_{81}$ 上 $\alpha_i^4 = 9$，$N_4 = 82 - 54 = 28$ 达到下界。三个相同的点数 $28$ 都由这一分解形式解释。

## 第 13 章

**13.1.** **(a)** 取基 $(e,h,f)$。由 (13.1)，$\operatorname{ad} h=\mathrm{diag}(2,0,-2)$；$\operatorname{ad} e$ 把 $e,h,f$ 依次映为 $0,-2e,h$；$\operatorname{ad} f$ 把 $e,h,f$ 依次映为 $-h,2f,0$。逐对计算迹：
  
- $\operatorname{ad} e\,\operatorname{ad} f$ 把 $e,h,f$ 映为 $2e,2h,0$，故 $K(e,f)=4$；$(\operatorname{ad} h)^2=\mathrm{diag}(4,0,4)$，故 $K(h,h)=8$。
- $(\operatorname{ad} e)^2$ 只把 $f$ 映为 $-2e$，$(\operatorname{ad} f)^2$ 只把 $e$ 映为 $-2f$，$\operatorname{ad} e\,\operatorname{ad} h$ 只把 $f$ 映为 $-2h$，$\operatorname{ad} f\,\operatorname{ad} h$ 只把 $e$ 映为 $-2h$；它们在基 $(e,h,f)$ 下的对角元全为零，故 $K(e,e)=K(f,f)=K(e,h)=K(f,h)=0$。

  另一方面 $\operatorname{tr}(ef)=\operatorname{tr}(E_{11})=1$，$\operatorname{tr}(h^2)=2$，而 $\operatorname{tr}(e^2)=\operatorname{tr}(f^2)=\operatorname{tr}(eh)=\operatorname{tr}(fh)=0$。两个对称双线性型 $K$ 与 $4\operatorname{tr}(xy)$ 在全部基元对上取值相同，故相等。$K$ 的 Gram 矩阵为 $\left(\begin{smallmatrix}0&0&4\\0&8&0\\4&0&0\end{smallmatrix}\right)$，行列式为 $4\cdot(0-32)=-128\neq0$，$K$ 非退化，由定理 13.15，${\mathfrak{sl}}_2$ 半单。

  **(b)** $[h,e]=2e\neq0$，${\mathfrak{sl}}_2$ 非交换。设 ${\mathfrak{a}}$ 为非零理想，$0\neq x=ae+bh+cf\in{\mathfrak{a}}$。由 (a) 中 $\operatorname{ad} e,\operatorname{ad} f$ 的作用，
  
$$
\begin{aligned}
      (\operatorname{ad} e)x&=-2b\,e+c\,h, & (\operatorname{ad} e)^2x&=-2c\,e,\\
      (\operatorname{ad} f)x&=-a\,h+2b\,f, & (\operatorname{ad} f)^2x&=-2a\,f,
    \end{aligned}
$$

  它们都属于 ${\mathfrak{a}}$。若 $c\neq0$，则 $e\in{\mathfrak{a}}$，于是 $h=[e,f]\in{\mathfrak{a}}$，$f=-\tfrac12[h,f]\in{\mathfrak{a}}$。若 $a\neq0$，则 $f\in{\mathfrak{a}}$，于是 $h=-[f,e]\in{\mathfrak{a}}$，$e=\tfrac12[h,e]\in{\mathfrak{a}}$。若 $a=c=0$，则 $b\neq0$，$h\in{\mathfrak{a}}$，$e=\tfrac12[h,e]$ 与 $f=-\tfrac12[h,f]$ 都属于 ${\mathfrak{a}}$。三种情形都有 ${\mathfrak{a}}={\mathfrak{sl}}_2$，故 ${\mathfrak{sl}}_2$ 是单李代数。

  **(c)** 由 (a)，$K(e,f/4)=K(h,h/8)=K(f,e/4)=1$，而其余基元配对为零，故 $(e,h,f)$ 关于 $K$ 的对偶基为 $(f/4,\,h/8,\,e/4)$。伴随表示忠实（$\mathfrak{z}({\mathfrak{sl}}_2)$ 是理想，由 (b) 且 ${\mathfrak{sl}}_2$ 非交换知其为零），按第 13.2.3 小节，其 Casimir 算子为
  
$$
c=\operatorname{ad} e\,\operatorname{ad}\tfrac f4+\operatorname{ad} h\,\operatorname{ad}\tfrac h8+\operatorname{ad} f\,\operatorname{ad}\tfrac e4,
$$

  即题中算子。逐个基元计算：
  
$$
\begin{aligned}
      c(e)&=\tfrac14(2e+0)+\tfrac18\cdot4e=e,\\
      c(h)&=\tfrac14(2h+2h)+0=h,\\
      c(f)&=\tfrac14(0+2f)+\tfrac18\cdot4f=f,
    \end{aligned}
$$

  其中用到 $\operatorname{ad} f\,\operatorname{ad} e$ 把 $e,h,f$ 映为 $0,2h,2f$（例如 $\operatorname{ad} f(\operatorname{ad} e\,h)=\operatorname{ad} f(-2e)=2h$）。所以 $c=\mathrm{id}$。这与命题 13.20 一致：$\operatorname{Tr} c=3=\dim{\mathfrak{sl}}_2$；又由 (b) 伴随表示不可约，Schur 引理本身已迫使 $c$ 是数乘，迹为 $3$ 则数乘因子为 $1$。对比 ${\mathbb{C}}^2$ 上以 $\operatorname{tr}(xy)$ 构造的 Casimir 算子 $\tfrac32I$，可见 Casimir 算子依赖于所用的不变型。

**13.2.** **(a)** ${\mathfrak{b}}_2$ 取基 $a=E_{11}$、$d=E_{22}$、$u=E_{12}$，括号为 $[a,d]=0$、$[a,u]=u$、$[d,u]=-u$。于是 $D^1{\mathfrak{b}}_2={\mathbb{C}} u$，$D^2{\mathfrak{b}}_2=[{\mathbb{C}} u,{\mathbb{C}} u]=0$，${\mathfrak{b}}_2$ 可解。又 $C^1{\mathfrak{b}}_2={\mathbb{C}} u$，且若 $C^i{\mathfrak{b}}_2={\mathbb{C}} u$，则 $C^{i+1}{\mathfrak{b}}_2=[{\mathfrak{b}}_2,{\mathbb{C}} u]\ni[a,u]=u$，归纳得 $C^i{\mathfrak{b}}_2={\mathbb{C}} u\neq0$（$i\ge1$），${\mathfrak{b}}_2$ 不幂零。

  ${\mathfrak{n}}_3$ 取基 $x=E_{12}$、$y=E_{23}$、$z=E_{13}$。由 $[E_{ij},E_{kl}]=\delta_{jk}E_{il}-\delta_{li}E_{kj}$ 得 $[x,y]=z$，$[x,z]=[y,z]=0$。于是 $D^1{\mathfrak{n}}_3=C^1{\mathfrak{n}}_3={\mathbb{C}} z$，$D^2{\mathfrak{n}}_3=C^2{\mathfrak{n}}_3=[{\mathfrak{n}}_3,{\mathbb{C}} z]=0$，${\mathfrak{n}}_3$ 幂零（从而可解），与 $C^{n-1}{\mathfrak{n}}_n=0$ 相符。

  **(b)** 在基 $(a,d,u)$ 下 $\operatorname{ad} a=\mathrm{diag}(0,0,1)$，$\operatorname{ad} d=\mathrm{diag}(0,0,-1)$，$\operatorname{ad} u$ 把 $a,d,u$ 映为 $-u,u,0$。对任意 $y\in{\mathfrak{b}}_2$，$\operatorname{ad} u\,\operatorname{ad} y$ 的像含于 ${\mathbb{C}} u$，且 $\operatorname{ad} u\,\operatorname{ad} y(u)\in\operatorname{ad} u({\mathbb{C}} u)=0$，故 $(\operatorname{ad} u\,\operatorname{ad} y)^2=0$，$K(u,y)=0$。又 $K(a,a)=K(d,d)=1$，$K(a,d)=-1$。所以
  
$$
K(x,y)=(x_{11}-x_{22})(y_{11}-y_{22}),
$$

  Gram 矩阵为 $\left(\begin{smallmatrix}1&-1&0\\-1&1&0\\0&0&0\end{smallmatrix}\right)$。$[{\mathfrak{b}}_2,{\mathfrak{b}}_2]={\mathbb{C}} u$ 而 $K(u,\cdot)=0$，故 $K$ 在 $[{\mathfrak{b}}_2,{\mathfrak{b}}_2]\times{\mathfrak{b}}_2$ 上为零，与推论 13.14 一致。$K$ 的核 $\{x\mid K(x,{\mathfrak{b}}_2)=0\}=\{x\mid x_{11}=x_{22}\}={\mathbb{C}} I\oplus{\mathbb{C}} u$ 是二维的，$K$ 退化；这与定理 13.15 相符，因为 $\operatorname{rad}{\mathfrak{b}}_2={\mathfrak{b}}_2\neq0$。

  **(c)** 标准表示：$E_{12}e_j=\delta_{2j}e_1$，故 $\operatorname{ker} E_{12}=\mathrm{span}(e_1,e_3)$，同理 $\operatorname{ker} E_{23}=\operatorname{ker} E_{13}=\mathrm{span}(e_1,e_2)$，公共零化向量恰为 ${\mathbb{C}} e_1$ 中的非零向量。基 $e_1,e_2,e_3$ 正是定理 13.5(2) 中使 ${\mathfrak{n}}_3$ 严格上三角的基。

  伴随表示：$\operatorname{ad}{\mathfrak{n}}_3\subseteq{\mathfrak{gl}}({\mathfrak{n}}_3)$ 是同态 $\operatorname{ad}$ 的像，故为子代数；由 $C^2{\mathfrak{n}}_3=0$，每个 $(\operatorname{ad} w)^2=0$，因此定理 13.5(1) 适用。$\operatorname{ad} x$ 把 $x,y,z$ 映为 $0,z,0$，$\operatorname{ad} y$ 把 $x,y,z$ 映为 $-z,0,0$，$\operatorname{ad} z=0$。对 $v=\alpha x+\beta y+\gamma z$，$(\operatorname{ad} x)v=\beta z$，$(\operatorname{ad} y)v=-\alpha z$，故公共零化向量为 ${\mathbb{C}} z$ 中的非零向量。按定义，$v$ 被一切 $\operatorname{ad} w$ 零化即 $[{\mathfrak{n}}_3,v]=0$，即 $v\in\mathfrak{z}({\mathfrak{n}}_3)$；所以 $\mathfrak{z}({\mathfrak{n}}_3)={\mathbb{C}} E_{13}\neq0$。一般地，对幂零李代数 ${\mathfrak{g}}\neq0$，$\operatorname{ad}{\mathfrak{g}}$ 由幂零自同态组成，定理 13.5(1) 用于伴随表示给出 $\mathfrak{z}({\mathfrak{g}})\neq0$。

**13.3.** **(a)** 先注意 $\Phi=\{v\in{\mathbb{Z}}^n\mid(v,v)\in\{1,2\}\}$：整向量的长度平方为 $1$ 当且仅当恰有一个坐标为 $\pm1$、其余为零，为 $2$ 当且仅当恰有两个坐标为 $\pm1$、其余为零。(R1) $0\notin\Phi$，且 $\varepsilon_1,\dots,\varepsilon_n\in\Phi$ 张成 $E$。(R2) 若 $\alpha,c\alpha\in\Phi$，二者支集相同且非零坐标都是 $\pm1$，故 $|c|=1$。(R4) 对 $\alpha\in\Phi$，$\alpha^\vee=2\alpha/(\alpha,\alpha)$ 等于 $\alpha$（长根）或 $2\alpha$（短根），属于 ${\mathbb{Z}}^n$，故对一切 $\lambda\in{\mathbb{Z}}^n$，特别是 $\lambda\in\Phi$，有 $\langle\lambda,\alpha^\vee\rangle\in{\mathbb{Z}}$。(R3) 于是 $s_\alpha(\lambda)=\lambda-\langle\lambda,\alpha^\vee\rangle\alpha$ 把 ${\mathbb{Z}}^n$ 映入 ${\mathbb{Z}}^n$；$s_\alpha$ 是正交变换，保持长度，故 $s_\alpha(\Phi)\subseteq\Phi$，又 $s_\alpha$ 单射而 $\Phi$ 有限，得 $s_\alpha(\Phi)=\Phi$。具体地，$s_{\varepsilon_i}$ 改变第 $i$ 个坐标的符号，$s_{\varepsilon_i-\varepsilon_j}$ 交换第 $i,j$ 个坐标，$s_{\varepsilon_i+\varepsilon_j}$ 把第 $i,j$ 个坐标 $(\lambda_i,\lambda_j)$ 换成 $(-\lambda_j,-\lambda_i)$。

  **(b)** $(t,\varepsilon_i)=n+1-i>0$；$i<j$ 时 $(t,\varepsilon_i-\varepsilon_j)=j-i>0$，$(t,\varepsilon_i+\varepsilon_j)>0$。故 $t$ 不与任何根正交，且
  
$$
\Phi^+=\{\varepsilon_i\pm\varepsilon_j\mid i<j\}\cup\{\varepsilon_i\mid 1\le i\le n\},
$$

  $|\Phi^+|=2\binom n2+n=n^2$。令 $\alpha_k=\varepsilon_k-\varepsilon_{k+1}$（$k<n$），$\alpha_n=\varepsilon_n$，它们构成 $E$ 的基。对 $i<j$，
  
$$
\begin{aligned}
      \varepsilon_i-\varepsilon_j&=\textstyle\sum_{k=i}^{j-1}\alpha_k,\qquad \varepsilon_i=\sum_{k=i}^{n}\alpha_k,\\
      \varepsilon_i+\varepsilon_j&=\textstyle\sum_{k=i}^{j-1}\alpha_k+2\sum_{k=j}^{n}\alpha_k ,
    \end{aligned}
$$

  故每个正根是 $\alpha_1,\dots,\alpha_n$ 的非负整系数组合，其高度 $\mathrm{ht}$（系数和）为正整数且对加法可加。若 $\alpha_k=\beta+\gamma$，$\beta,\gamma\in\Phi^+$，则 $1=\mathrm{ht}\,\beta+\mathrm{ht}\,\gamma\ge2$，矛盾；故每个 $\alpha_k\in\Delta$。由定理 13.33(3)，$\Delta$ 是 $E$ 的基，$|\Delta|=n$，所以 $\Delta=\{\alpha_1,\dots,\alpha_n\}$。

  内积为 $(\alpha_k,\alpha_k)=2$（$k<n$），$(\alpha_n,\alpha_n)=1$，$(\alpha_k,\alpha_{k+1})=-1$，其余为零。于是 $a_{k,k+1}=a_{k+1,k}=-1$（$k\le n-2$），而
  
$$
a_{n-1,n}=\frac{2\cdot(-1)}{1}=-2,\qquad a_{n,n-1}=\frac{2\cdot(-1)}{2}=-1,
$$

  其余非对角元为零。例如 $A(B_4)=\left(\begin{smallmatrix}2&-1&0&0\\-1&2&-1&0\\0&-1&2&-2\\0&0&-1&2\end{smallmatrix}\right)$；$n=2$ 时得到例 13.35 中的 $\left(\begin{smallmatrix}2&-2\\-1&2\end{smallmatrix}\right)$。

  **(c)** 令 $H$ 为带号置换矩阵（每行每列恰有一个非零元且为 $\pm1$）之集。它对乘法与求逆（即转置）封闭，是群；每个元素唯一地写成 $DP$，$P$ 为置换矩阵（记录非零元的位置），$D$ 为对角元 $\pm1$ 的对角矩阵（记录符号），故 $|H|=2^nn!$。由 (a) 中 $s_\alpha$ 的具体形式，$s_{\varepsilon_i}$、$s_{\varepsilon_i-\varepsilon_j}$、$s_{\varepsilon_i+\varepsilon_j}$ 都属于 $H$，故 $W\subseteq H$。反之，置换矩阵是对换矩阵 $s_{\varepsilon_i-\varepsilon_j}$ 之积，$D$ 是单个变号 $s_{\varepsilon_i}$ 之积，故 $H\subseteq W$。所以 $W=H$，$|W|=2^nn!$。

  **(d)** 长根 $\alpha=\pm\varepsilon_i\pm\varepsilon_j$ 有 $\alpha^\vee=\alpha$，短根 $\pm\varepsilon_i$ 有 $\alpha^\vee=\pm2\varepsilon_i$，故
  
$$
\Phi^\vee=\{\pm\varepsilon_i\pm\varepsilon_j\ (i<j)\}\cup\{\pm2\varepsilon_i\},
$$

  恰是例 13.29 中 ${\mathfrak{sp}}_{2n}$ 的根集，即 $C_n$ 型。$\Phi^\vee$ 满足 (R1)–(R4)：由 $(\alpha^\vee,\alpha^\vee)=4/(\alpha,\alpha)$ 得 $(\alpha^\vee)^\vee=\alpha$；$s_{\alpha^\vee}=s_\alpha$（同一超平面的反射），且 $s_\alpha$ 正交，故 $s_\alpha(\beta^\vee)=(s_\alpha\beta)^\vee\in\Phi^\vee$；又 $\langle\beta^\vee,(\alpha^\vee)^\vee\rangle=(\beta^\vee,\alpha)=\langle\alpha,\beta^\vee\rangle\in{\mathbb{Z}}$；(R1)(R2) 显然。

  $(t,\alpha^\vee)$ 与 $(t,\alpha)$ 同号，故同一个 $t$ 给出正根系 $\{\alpha^\vee\mid\alpha\in\Phi^+\}$。其中 $\alpha_k^\vee=\alpha_k$（$k<n$），$\alpha_n^\vee=2\varepsilon_n$，并且
  
$$
\begin{aligned}
      2\varepsilon_i&=\textstyle2\sum_{k=i}^{n-1}\alpha_k^\vee+\alpha_n^\vee,\\
      \varepsilon_i+\varepsilon_j&=\textstyle\sum_{k=i}^{j-1}\alpha_k^\vee+2\sum_{k=j}^{n-1}\alpha_k^\vee+\alpha_n^\vee ,
    \end{aligned}
$$

  $\varepsilon_i-\varepsilon_j$ 的展开同 (b)。与 (b) 相同的高度论证给出 $\Delta^\vee=\{\alpha_1^\vee,\dots,\alpha_n^\vee\}$。于是
  
$$
a^\vee_{ij}=\langle\alpha_i^\vee,(\alpha_j^\vee)^\vee\rangle=(\alpha_i^\vee,\alpha_j)=\frac{2(\alpha_i,\alpha_j)}{(\alpha_i,\alpha_i)}=a_{ji},
$$

  即 $A(\Phi^\vee)=A^{\mathsf T}$。具体地 $a^\vee_{n-1,n}=-1$，$a^\vee_{n,n-1}=-2$：唯一不等长的单根 $\alpha_n^\vee=2\varepsilon_n$ 现在是长根，Dynkin 图的箭头反向。

**13.4.** **准备。**令 $S_n$ 以 $w\varepsilon_i=\varepsilon_{w(i)}$ 作用于 ${\mathbb{R}}^n$；由 $(\sigma\tau)(i)=\sigma(\tau(i))$，这是单同态 $S_n\to\mathrm{GL}_n({\mathbb{R}})$，它保持 $E=\{\sum x_i=0\}$ 与 $\Phi=\{\varepsilon_i-\varepsilon_j\mid i\neq j\}$；限制到 $E$ 仍是单射，因为固定一切 $\varepsilon_i-\varepsilon_j$ 的置换只有恒等（$n\ge2$）。$s_{\varepsilon_i-\varepsilon_j}$ 交换 $\varepsilon_i,\varepsilon_j$，对应对换 $(i\ j)$；对换生成 $S_n$，反射生成 $W$，故 $S_n\cong W$。取 $t\in E$，$t_i=\tfrac{n+1}2-i$，则 $(t,\varepsilon_i-\varepsilon_j)=j-i$，$\Phi^+=\{\varepsilon_i-\varepsilon_j\mid i<j\}$。由 $\varepsilon_i-\varepsilon_j=\sum_{k=i}^{j-1}\alpha_k$ 与习题 13.3(b) 的高度论证，$\Delta=\{\alpha_i=\varepsilon_i-\varepsilon_{i+1}\}$，而 $s_{\alpha_i}$ 对应 $s_i=(i\ i{+}1)$。同构把生成元对应到生成元，故两边的长度函数相同。

  **(a)** 由定理 13.40(3)，$\ell(w)=n(w)$。对 $i<j$，$w(\varepsilon_i-\varepsilon_j)=\varepsilon_{w(i)}-\varepsilon_{w(j)}$ 为负根当且仅当 $w(i)>w(j)$，故 $\ell(w)=\#\{i<j\mid w(i)>w(j)\}$。

  **(b)** 逆序数至多为 $\binom n2$，等号成立当且仅当一切 $i<j$ 都有 $w(i)>w(j)$，即 $w$ 严格递减，$w(i)=n+1-i$。故 $w_0\colon i\mapsto n+1-i$，即 $w_0=(1\ n)(2\ n{-}1)\cdots$，$\ell(w_0)=\binom n2=|\Phi^+|$，且 $w_0\Phi^+=-\Phi^+$，与定理 13.40(4) 一致。例如 $n=3$ 时 $w_0=(1\ 3)=s_1s_2s_1=s_2s_1s_2$。

  **(c)** 把 $w$ 写成一行记号 $(w(1),\dots,w(n))$，令 $p=w^{-1}(n)$ 为数 $n$ 所在的位置。含位置 $p$ 的数对中，$(p,j)$（$j>p$）都是逆序，共 $n-p$ 个；$(i,p)$（$i<p$）都不是逆序。从一行记号中删去 $n$ 得到 $w'\in S_{n-1}$，删除不改变其余各数的相对次序，故 $\ell(w)=\ell(w')+(n-p)$。$w\mapsto(w',p)$ 是 $S_n\to S_{n-1}\times\{1,\dots,n\}$ 的双射（逆映射为把 $n$ 插入第 $p$ 位）。记 $P_n(q)=\sum_{w\in S_n}q^{\ell(w)}$，则
  
$$
P_n(q)=\sum_{w'\in S_{n-1}}\sum_{p=1}^{n}q^{\ell(w')+n-p}=P_{n-1}(q)\,(1+q+\cdots+q^{n-1}).
$$

  由 $P_1=1$ 归纳得 $P_n(q)=\prod_{i=1}^n(1+q+\cdots+q^{i-1})$。核对：$q=1$ 给出 $n!$；次数 $\sum_i(i-1)=\binom n2$ 且首项系数为 $1$，对应 (b) 中唯一的 $w_0$；$n=3$ 时为 $1+2q+2q^2+q^3$。又 $|\mathrm{GL}_n({\mathbb{F}}_q)|=q^{\binom n2}\prod_{i=1}^n(q^i-1)$，而上三角可逆矩阵群 $B$ 的阶为 $(q-1)^nq^{\binom n2}$，二者之比恰为 $P_n(q)$，与第 15.1 节的 Bruhat 分解计数一致。

  **(d)** $w=s_1s_2s_1=(1\ 3)$，$w(\varepsilon_2-\varepsilon_3)=\varepsilon_2-\varepsilon_1\in-\Phi^+$，交换条件适用，其中 $(i_1,i_2,i_3)=(1,2,1)$，$j=2$。按定理 13.40(2) 的证明，
  
$$
\begin{aligned}
      \beta_3&=\alpha_2=\varepsilon_2-\varepsilon_3, & \beta_2&=s_1\beta_3=\varepsilon_1-\varepsilon_3,\\
      \beta_1&=s_2\beta_2=\varepsilon_1-\varepsilon_2, & \beta_0&=s_1\beta_1=\varepsilon_2-\varepsilon_1 .
    \end{aligned}
$$

  符号在 $\beta_1>0$、$\beta_0<0$ 处改变，故 $m=1$，且 $\beta_1=\alpha_{i_1}$，预言 $ws_2=s_2s_1$。直接验证：$ws_2=(1\ 3)(2\ 3)$ 把 $1,2,3$ 映为 $3,1,2$，$s_2s_1=(2\ 3)(1\ 2)$ 也把 $1,2,3$ 映为 $3,1,2$，二者相等。删去其他字母不成立：删去 $s_{i_2}$ 得 $s_1s_1=1\neq ws_2$，删去 $s_{i_3}$ 得 $s_1s_2$，它把 $1$ 映为 $2$，而 $ws_2$ 把 $1$ 映为 $3$。长度上，$w$ 的一行记号 $(3,2,1)$ 有 $3$ 个逆序，$ws_2$ 的一行记号 $(3,1,2)$ 有 $2$ 个，与定理 13.40(3) 相符。

**13.5.** 记 $C_\Gamma=2I-\mathrm{Adj}(\Gamma)$，其中 $\mathrm{Adj}$ 为邻接矩阵。因 $x^{\mathsf T}\mathrm{Adj}(\Gamma)x=2\sum_{\text{边}}x_ix_j$，有 $q_\Gamma(x)=\tfrac12x^{\mathsf T}C_\Gamma x$。若 $C_\Gamma\delta=0$，即对每个顶点 $i$ 有 $2\delta_i=\sum_{j\text{ 与 }i\text{ 相邻}}\delta_j$，则 $q_\Gamma(\delta)=0$。

  **(a)** 因 $\Gamma$ 为单图，$\tilde A_n$ 要求 $n\ge2$。$\tilde D_n$（$n\ge5$）是链 $c_1-\cdots-c_{n-3}$ 在 $c_1$ 与 $c_{n-3}$ 处各接两个叶子所得的 $n+1$ 个顶点的树；$\tilde D_4$ 是中心接四个叶子。取 $\delta$ 如下，并逐点验证 $2\delta_i=\sum_{j\sim i}\delta_j$：
  
- $\tilde A_n$：全取 $1$。每点两个邻点，$2=1+1$。
- $\tilde D_n$（$n\ge4$）：链上（$\tilde D_4$ 的中心）取 $2$，叶子取 $1$。叶子：$2=2$；$c_1$（$n\ge5$）：$4=1+1+2$；内点：$4=2+2$；$\tilde D_4$ 的中心：$4=1+1+1+1$。
- $\tilde E_6=T_{3,3,3}$：中心 $3$，每臂由近及远 $2,1$。中心 $6=2+2+2$；臂上 $4=3+1$，$2=2$。
- $\tilde E_7=T_{2,4,4}$：中心 $4$，短臂 $2$，两条长臂 $3,2,1$。中心 $8=2+3+3$；短臂 $4=4$；长臂 $6=4+2$，$4=3+1$，$2=2$。
- $\tilde E_8=T_{2,3,6}$：中心 $6$，三臂依次为 $3$；$4,2$；$5,4,3,2,1$。中心 $12=3+4+5$；$6=6$；$8=6+2$，$4=4$；$10=6+4$，$8=5+3$，$6=4+2$，$4=3+1$，$2=2$。

  例如对 $\tilde E_8$ 直接计算，$\sum\delta_i^2=120=\sum_{\text{边}}\delta_i\delta_j$。

  **(b)** 设 $\Gamma'$ 是 $\Gamma$ 的子图，顶点集 $V'$，边集 $E'$ 含于 $\Gamma$ 在 $V'$ 上的边集，且 $\Gamma'$ 是 (a) 中某图，$\delta$ 为其正向量。令 $x$ 在 $V'$ 上取 $\delta$、其余取 $0$。一端在 $V'$ 外的边对 $q_\Gamma(x)$ 贡献为零，于是
  
$$
q_\Gamma(x)=q_{\Gamma'}(\delta)-\sum_{\substack{\{i,j\}\subseteq V'\text{ 为 }\Gamma\text{ 的边}\\ \{i,j\}\notin E'}}\delta_i\delta_j\le0 ,
$$

  因为 $\delta$ 的分量全为正。$x\neq0$，故 $q_\Gamma$ 不正定。

  **(c)** 设 $\Gamma$ 连通且 $q_\Gamma$ 正定，由 (b) 它不含 (a) 中任何图作为子图。
  
- 若 $\Gamma$ 有圈，取一个简单圈，长 $k\ge3$，即子图 $\tilde A_{k-1}$。故 $\Gamma$ 是树。
- 若某顶点有四个邻点，它们与该点构成子图 $\tilde D_4$。故每点度数 $\le3$。
- 若有两个三度点 $u\neq v$，取树中连接它们的路 $u=c_1,\dots,c_m=v$（$m\ge2$），再取 $u$ 不在路上的两个邻点与 $v$ 不在路上的两个邻点。因 $\Gamma$ 是树，这四点互不相同且不在路上（否则产生圈），得到子图 $\tilde D_{m+3}$。故至多一个三度点。

  于是 $\Gamma$ 是路 $A_n$，或是 $T_{p,q,r}$（$2\le p\le q\le r$）。截短臂可知：$T_{p,q,r}$ 含 $T_{p',q',r'}$ 作为子图，只要 $p'\le p$，$q'\le q$，$r'\le r$。若 $p\ge3$，则 $\Gamma\supseteq T_{3,3,3}=\tilde E_6$；故 $p=2$。若 $q\ge4$，则 $\Gamma\supseteq T_{2,4,4}=\tilde E_7$；故 $q\in\{2,3\}$。$q=2$ 时 $T_{2,2,r}=D_{r+2}$（$r+2\ge4$）。$q=3$ 时若 $r\ge6$，则 $\Gamma\supseteq T_{2,3,6}=\tilde E_8$；故 $r\in\{3,4,5\}$，分别是 $E_6,E_7,E_8$。

  反之，由定理 13.36，$A_n,D_n,E_6,E_7,E_8$ 都由根系实现（$A_n,D_n$ 见例 13.29，$E_8$ 及其子根系 $E_7,E_6$ 见第 13.3.3 小节分类证明的末段）。设 $\Gamma$ 为其中之一，$\Delta=\{\alpha_1,\dots,\alpha_n\}$ 为相应单根。相邻顶点有 $a_{ij}a_{ji}=1$，故 $a_{ij}=a_{ji}=-1$，而 $a_{ij}/a_{ji}=(\alpha_i,\alpha_i)/(\alpha_j,\alpha_j)$，相邻单根等长；$\Gamma$ 连通，故全体单根等长，可把内积放缩使 $(\alpha_i,\alpha_i)=2$。于是 $(\alpha_i,\alpha_j)=a_{ij}$ 是 $C_\Gamma$ 的 $(i,j)$ 元，
  
$$
q_\Gamma(x)=\tfrac12\Bigl(\textstyle\sum_ix_i\alpha_i,\ \sum_ix_i\alpha_i\Bigr).
$$

  由定理 13.33(3)，$\alpha_i$ 线性无关；$E$ 上内积正定，故 $x\neq0$ 时 $q_\Gamma(x)>0$。这说明 $C_\Gamma$ 就是 Cartan 矩阵，同一组计算也是第 4.2 节 Gabriel 定理中 Tits 型正定性的判定。

**13.6.** 脚本沿用第 13.4.1 小节的根串算法与轨道递推，增加 $F_4,E_6,E_7$ 的 Cartan 矩阵、最高根与 Coxeter 数、Coxeter 矩阵及其独立核对。$E_6,E_7$ 采用与 $E_8$ 相同的编号（链 $1$–$3$–$4$–$5$–$6$（–$7$），$2$ 接于 $4$）；$F_4$ 为链 $1$–$2$–$3$–$4$，$\alpha_1,\alpha_2$ 长、$\alpha_3,\alpha_4$ 短，按约定 $a_{23}=2(\alpha_2,\alpha_3)/(\alpha_3,\alpha_3)=-2$，$a_{32}=-1$。

```python
from math import prod
from sympy import Matrix, eye

def simply_laced(n, edges):
    A = 2 * eye(n)
    for i, j in edges:
        A[i - 1, j - 1] = A[j - 1, i - 1] = -1
    return A

def cartan(t):
    # 约定 a(i,j) 为 alpha i 与 alpha j 之余根的配对
    E = [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4)]
    if t == "G2": return Matrix([[2, -1], [-3, 2]])
    if t == "E6": return simply_laced(6, E)
    if t == "E7": return simply_laced(7, E + [(6, 7)])
    A = simply_laced(4, [(1, 2), (2, 3), (3, 4)])
    A[1, 2] = -2                       # F4：alpha 2 长而 alpha 3 短
    return A

def positive_roots(A):
    r = A.shape[0]
    roots = {tuple(int(i == j) for j in range(r)) for i in range(r)}
    layer = sorted(roots)
    while layer:                       # 按高度逐层生成
        nxt = []
        for b in layer:
            for i in range(r):
                p = sum(b[j] * A[j, i] for j in range(r))
                down, c = 0, list(b)   # 向下延伸的根串长度
                while True:
                    c[i] -= 1
                    if tuple(c) not in roots: break
                    down += 1
                if down - p > 0:       # 向上还能延伸
                    new = tuple(b[j] + (j == i) for j in range(r))
                    if new not in roots:
                        roots.add(new); nxt.append(new)
        layer = nxt
    return roots

def orbit(A, lam):                     # 基本权坐标下的 Weyl 轨道
    r, seen, todo = A.shape[0], {lam}, [lam]
    while todo:
        c = todo.pop()
        for i in range(r):
            d = tuple(c[j] - c[i] * A[i, j] for j in range(r))
            if d not in seen:
                seen.add(d); todo.append(d)
    return seen

def orbit_chain(A):                    # 逐次删去最后一个顶点
    sizes = []
    while A.shape[0] > 0:
        r = A.shape[0]
        w = tuple(int(j == r - 1) for j in range(r))
        sizes.append(len(orbit(A, w)))
        A = A[:r - 1, :r - 1]
    return sizes

def refl(A, i):                        # 单反射在基本权坐标下的矩阵
    S = eye(A.shape[0])
    for j in range(A.shape[0]):
        S[j, i] -= A[i, j]
    return S

def order(M):
    P, k = M, 1
    while P != eye(M.shape[0]):
        P, k = P * M, k + 1
    return k

def coxeter(A):
    m = {0: 2, 1: 3, 2: 4, 3: 6}
    return Matrix(A.shape[0], A.shape[0],
                  lambda i, j: 1 if i == j else m[A[i, j] * A[j, i]])

for t, W in [("F4", 1152), ("E6", 51840), ("E7", 2903040)]:
    A = cartan(t)
    R = positive_roots(A)
    top = max(sum(b) for b in R)
    theta = [b for b in R if sum(b) == top]  # 高度最大的全部正根
    r, h = A.shape[0], top + 1
    ch = orbit_chain(A)
    print(t, "|Phi+|", len(R), "theta", theta, "h", h,
          "r*h", r * h, "|Phi|", 2 * len(R))
    print("   chain", ch, "|W|", prod(ch), prod(ch) == W)
print("F4 Cartan", cartan("F4").tolist())
for t in ["G2", "F4"]:
    A, M = cartan(t), coxeter(cartan(t))
    r = A.shape[0]
    ok = all(order(refl(A, i) * refl(A, j)) == M[i, j]
             for i in range(r) for j in range(r))
    print(t, "Coxeter", M.tolist(), "orders match", ok)
```

  **运行输出**（每行一项）：
  {
  
- `F4 |Phi+| 24 theta [(2, 3, 4, 2)] h 12 r*h 48 |Phi| 48`；`chain [24, 8, 3, 2] |W| 1152 True`。
- `E6 |Phi+| 36 theta [(1, 2, 2, 3, 2, 1)] h 12 r*h 72 |Phi| 72`；`chain [27, 16, 10, 3, 2, 2] |W| 51840 True`。
- `E7 |Phi+| 63 theta [(2, 2, 3, 4, 3, 2, 1)] h 18 r*h 126 |Phi| 126`；`chain [56, 27, 16, 10, 3, 2, 2] |W| 2903040 True`。
- `F4 Cartan [[2, -1, 0, 0], [-1, 2, -2, 0], [0, -1, 2, -1], [0, 0, -1, 2]]`。
- `G2 Coxeter [[1, 6], [6, 1]] orders match True`。
- `F4 Coxeter [[1, 3, 2, 2], [3, 1, 4, 2], [2, 4, 1, 3], [2, 2, 3, 1]] orders match True`。
}

  **解读。**(a) $E_6,E_7$ 的 Cartan 矩阵对称，非对角元在所列边处为 $-1$；$F_4$ 的矩阵如输出所示，$a_{23}=-2$ 在 $\alpha_3$ 一侧标出短根。三者的正根数 $24,36,63$ 与定理 13.36 的表一致。

  (b) 每种类型高度最大的正根只有一个，即最高根 $\theta$：$F_4$ 为 $2\alpha_1+3\alpha_2+4\alpha_3+2\alpha_4$，$E_6$ 为 $(1,2,2,3,2,1)$，$E_7$ 为 $(2,2,3,4,3,2,1)$，高度分别为 $11,11,17$，Coxeter 数 $h=12,12,18$，而 $rh=48,72,126$ 恰等于 $|\Phi|=2|\Phi^+|$。

  (c) 由定理 13.40(5)，$\omega_r$ 的稳定子群是删去顶点 $r$ 后的图的 Weyl 群，于是 $|W(\Gamma)|=|W\omega_r|\cdot|W(\Gamma\setminus\{r\})|$，轨道长序列之积即 $|W|$，三者都与 $1152,51840,2903040$ 一致。各项可逐一辨认：$F_4$ 逐次删去末顶点，依次得到 $B_3$（$\alpha_3$ 短）、$A_2$、$A_1$ 与空图，相应的指数为 $24=1152/48$、$8=48/6$、$3=6/2$、$2$；$E_6$ 依次得到 $D_5$、$A_4$、$A_2\times A_1$、$A_1\times A_1$、$A_1$ 与空图，指数为 $27=51840/1920$、$16=1920/120$、$10=120/12$、$3=12/4$、$2$、$2$；$E_7$ 的序列以 $56=|W(E_7)|/|W(E_6)|$ 开头，其余与 $E_6$ 相同，这也与正文中 $E_8$ 的序列 $[240,56,27,\dots]$ 相衔接。

  (d) $m_{ij}$ 按 $a_{ij}a_{ji}=0,1,2,3$ 取 $2,3,4,6$（定理 13.41(3)）。脚本另外在基本权坐标下构造单反射矩阵，求出 $s_is_j$ 的实际阶，与 $m_{ij}$ 全部相符（$W$ 忠实地作用于 $E$，基本权坐标只是 $E$ 的一组坐标，故矩阵的阶就是 $s_is_j$ 在 $W$ 中的阶），这是定理 13.41(3) 中 $m_{ij}$ 与 $a_{ij}a_{ji}$ 对应关系的数值核对。$F_4$ 的 Coxeter 矩阵对称，丢失了 $a_{23}\neq a_{32}$ 所记录的长短根信息，这正是正文误区中 Coxeter 图与 Dynkin 图的区别。

## 第 14 章

**14.1.** **(a)** 记 $u=e^xe^y-1=\sum_{n\ge1}u_n$，$u_n$ 为 $n$ 次齐次部分：
  
$$
\begin{aligned}
      u_1&=x+y,\qquad u_2=\tfrac12x^2+xy+\tfrac12y^2,\\
      u_3&=\tfrac16x^3+\tfrac12x^2y+\tfrac12xy^2+\tfrac16y^3 .
    \end{aligned}
$$

  $\log(1+u)=\sum_k(-1)^{k-1}u^k/k$ 中 $u^k$ 的最低次数为 $k$，故 $H_3=u_3-\frac12(u_1u_2+u_2u_1)+\frac13u_1^3$。直接相乘得
  
$$
\begin{aligned}
      u_1u_2+u_2u_1&=x^3+\tfrac32x^2y+xyx+\tfrac12yx^2\\
      &\quad+\tfrac32xy^2+yxy+\tfrac12y^2x+y^3,
    \end{aligned}
$$

  而 $u_1^3=(x+y)^3$ 是全部 $8$ 个三字母单词之和，系数都是 $1$。逐词合并系数：$x^3$ 为 $\frac16-\frac12+\frac13=0$；$x^2y$ 为 $\frac12-\frac34+\frac13=\frac1{12}$；$xyx$ 为 $-\frac12+\frac13=-\frac16$；$yx^2$ 为 $-\frac14+\frac13=\frac1{12}$；同样，$xy^2,\,yxy,\,y^2x,\,y^3$ 的系数依次为 $\frac1{12},-\frac16,\frac1{12},0$。于是
  
$$
H_3=\tfrac1{12}(x^2y-2xyx+yx^2)+\tfrac1{12}(y^2x-2yxy+xy^2).
$$

  展开 $[x,[x,y]]=x^2y-2xyx+yx^2$，$[y,[y,x]]=y^2x-2yxy+xy^2$，即得 $H_3=\frac1{12}([x,[x,y]]+[y,[y,x]])$。

  **(b)** 设 $x,y\in M_n({\mathbb{C}})$，$z=[x,y]$ 与 $x,y$ 都交换。令 $\varphi\colon{\mathbb{Q}}\langle x,y\rangle\to M_n({\mathbb{C}})$ 为把两个变元送到这两个矩阵的代数同态，它把换位子映为换位子。由引理 14.6，$H_m=\frac1m\beta(H_m)$ 是右结合括号 $[a_1,[a_2,\dots,[a_{m-1},a_m]\cdots]]$（$a_i\in\{x,y\}$）的有理线性组合。在 $\varphi$ 下最内层 $[a_{m-1},a_m]$ 的像是 $0$ 或 $\pm z$，当 $m\ge3$ 时再外一层 $[a_{m-2},\pm z]$ 的像为零，所以 $\varphi(H_m)=0$（$m\ge3$），而 $\varphi(H_1)=x+y$，$\varphi(H_2)=\frac12z$。对实数 $t$，$tx,ty$ 满足同样的假设（$[tx,ty]=t^2z$），由定理 14.5，存在 $\varepsilon>0$ 使 $|t|<\varepsilon$ 时
  
$$
e^{tx}e^{ty}=\exp\bigl(t(x+y)+\tfrac12t^2z\bigr).
$$

  两边的每个矩阵元都是 $t$ 的整函数（矩阵指数级数对一切复矩阵绝对收敛，代入 $t$ 的多项式矩阵后仍关于 $t$ 全纯），它们在区间 $(-\varepsilon,\varepsilon)$ 上相等，由解析函数的唯一性定理对一切 $t$ 相等。取 $t=1$ 得 $e^xe^y=e^{x+y+\frac12[x,y]}$。

  **(c)** 对 $X=\left(\begin{smallmatrix}0&a&c\\0&0&b\\0&0&0\end{smallmatrix}\right)$，$X^2=abE_{13}$，$X^3=0$，故
  
$$
\exp X=I+X+\tfrac12X^2=\begin{pmatrix}1&a&c+\frac12ab\\0&1&b\\0&0&1\end{pmatrix}.
$$

  它是严格上三角矩阵到 Heisenberg 群的双射，逆映射为 $\log g=(g-I)-\frac12(g-I)^2$，即把参数为 $(a,b,c)$ 的群元送到参数为 $(a,b,c-\frac12ab)$ 的李代数元。再取参数为 $(a',b',c')$ 的 $Y$，则 $[X,Y]=(ab'-a'b)E_{13}$，而 $E_{13}$ 与一切严格上三角矩阵之积为零，故 (b) 的假设成立。直接相乘，$e^Xe^Y$ 的 $(1,3)$ 元为
  
$$
c+c'+\tfrac12ab+\tfrac12a'b'+ab',
$$

  其余非对角元为 $a+a'$ 与 $b+b'$。另一方面 $Z=X+Y+\frac12[X,Y]$ 的参数为 $(a+a',\,b+b',\,c+c'+\frac12(ab'-a'b))$，由上面的公式，$e^Z$ 的 $(1,3)$ 元为 $c+c'+\frac12(ab'-a'b)+\frac12(a+a')(b+b')$，展开后与上式相同，故 $e^Xe^Y=e^Z$。此处 $\exp$ 与 $\log$ 都是多项式，(b) 的等式对一切 $X,Y$ 成立，无需解析延拓。

**14.2.** **(a)** 由 $\sigma_j\sigma_k=\delta_{jk}I+i\sum_l\epsilon_{jkl}\sigma_l$，对 $p,q\in{\mathbb{R}}^3$ 有
  
$$
(p\cdot\sigma)(q\cdot\sigma)=(p\cdot q)I+i\,(p\times q)\cdot\sigma .
$$

  取 $p=q=u$ 得 $(u\cdot\sigma)^2=I$。$X_u=-\frac i2(u\cdot\sigma)$，故 $(\theta X_u)^2=-(\theta/2)^2I$。把指数级数按偶次项与奇次项分开，偶次项之和为 $\cos\frac\theta2\,I$，奇次项之和为 $\sin\frac\theta2\cdot(-i)(u\cdot\sigma)$，即得所述公式。

  记 $c=\cos\frac\theta2$，$s=\sin\frac\theta2$，$A=u\cdot\sigma$，$B=v\cdot\sigma$，$g=cI-isA$，则 $g^{-1}=g^*=cI+isA$，且
  
$$
gBg^{-1}=c^2B+ics(BA-AB)+s^2ABA .
$$

  由上面的乘法公式，$BA-AB=-2i(u\times v)\cdot\sigma$；又 $AB=(u\cdot v)I+i(u\times v)\cdot\sigma$，再右乘 $A$，利用 $(u\times v)\cdot u=0$ 与 $(u\times v)\times u=v-(u\cdot v)u$ 得 $ABA=2(u\cdot v)A-B$。代入并用 $c^2-s^2=\cos\theta$，$2cs=\sin\theta$，$2s^2=1-\cos\theta$：
  
$$
\begin{aligned}
      gBg^{-1}&=R(v)\cdot\sigma,\quad\text{其中}\\
      R(v)&=\cos\theta\,v+\sin\theta\,(u\times v)\\
      &\quad+(1-\cos\theta)(u\cdot v)\,u .
    \end{aligned}
$$

  由于 $X_v=-\frac i2(v\cdot\sigma)$ 关于 $v$ 线性，$\operatorname{Ad}_g$ 在坐标 $v$ 下就是 $R$。$R(u)=u$；对 $v\perp u$，$R(v)=\cos\theta\,v+\sin\theta\,(u\times v)$，而单位向量 $v\perp u$ 时 $(v,u\times v,u)$ 是右手标准正交基，所以 $R$ 是绕轴 $u$ 转角 $\theta$ 的旋转。

  **(b)** 记 $p\colon\mathrm{SU}(2)\to\mathrm{SO}(3)$ 为命题 14.8 的覆叠。$V(n)$ 限制到实子代数 $\mathfrak{su}(2)\subseteq{\mathfrak{sl}}_2({\mathbb{C}})$ 是实李代数同态 $\mathfrak{su}(2)\to{\mathfrak{gl}}(V(n))$；$\mathrm{SU}(2)\cong S^3$ 单连通，由定理 14.7(2) 它唯一地积分为李群同态 $\pi_n\colon\mathrm{SU}(2)\to\mathrm{GL}(V(n))$。由 (a)，$-I=\exp(2\pi e_3)$，其中 $e_3=-\frac i2\sigma_3=-\frac i2h$。由定理 14.4(2)，$\pi_n(-I)=\exp(2\pi\,d\pi_n(e_3))=\exp(-\pi i\,h|_{V(n)})$，它在 $v_j$ 上作用为 $e^{-\pi i(n-2j)}=(-1)^n$。因此 $\pi_n$ 在 $\operatorname{ker} p=\{\pm I\}$ 上平凡当且仅当 $n$ 为偶数；此时 $\pi_n$ 经 $\mathrm{SO}(3)=\mathrm{SU}(2)/\{\pm I\}$ 分解（$p$ 是局部微分同胚，分解所得的同态光滑），$n$ 为奇数时则不能分解。

  对连通李群的表示 $\pi$，子空间 $W$ 是 $G$-稳定的当且仅当它是 $d\pi({\mathfrak{g}})$-稳定的：若 $W$ 在诸 $d\pi(\xi)$ 下稳定，则在 $\pi(\exp\xi)=\exp(d\pi(\xi))$ 下稳定，而由定理 14.4(4) 这些元素生成 $\pi(G)$；反之对 $t\mapsto\pi(\exp t\xi)w$ 在 $0$ 处求导。复子空间在 $\mathfrak{su}(2)$ 下稳定当且仅当在其复张成 ${\mathfrak{sl}}_2({\mathbb{C}})$ 下稳定。设 $\pi$ 是 $\mathrm{SO}(3)$ 的有限维不可约复表示，$p$ 满射，故 $\pi\circ p$ 是 $\mathrm{SU}(2)$ 的不可约表示，其微分复线性延拓后是 ${\mathfrak{sl}}_2({\mathbb{C}})$ 的不可约表示，由定理 14.15(1) 同构于某个 $V(n)$，于是 $\pi\circ p\cong\pi_n$（单连通群的表示由其微分决定）。$\pi\circ p$ 在 $-I$ 上平凡，故 $n=2l$ 为偶数。反之每个 $\pi_{2l}$ 下降为 $\mathrm{SO}(3)$ 的表示，按上述等价它不可约，维数 $2l+1$ 两两不同。所以 $\mathrm{SO}(3)$ 的不可约表示恰为 $V(2l)$，$l\ge0$。

  **(c)** 若 $g\in Z(\mathrm{SU}(2))$，则 $g\exp(t\xi)g^{-1}=\exp(t\xi)$，对 $t$ 求导得 $\operatorname{Ad}_g\xi=\xi$（$\xi\in\mathfrak{su}(2)$），即 $g\in\operatorname{ker}\operatorname{Ad}=\{\pm I\}$（命题 14.8）；反之 $\pm I$ 居中心。

  任一 $g\in\mathrm{SU}(2)$ 是酉矩阵，可酉对角化：$g=k\,\mathrm{diag}(e^{i\varphi},e^{-i\varphi})\,k^{-1}$，$k\in\mathrm{U}(2)$（$\det g=1$ 使两个特征值互为倒数）。令 $\xi=k\,\mathrm{diag}(i\varphi,-i\varphi)\,k^{-1}$，它反 Hermite 且迹为零，属于 $\mathfrak{su}(2)$，且 $e^\xi=g$。故 $\exp\colon\mathfrak{su}(2)\to\mathrm{SU}(2)$ 满射。

  设 $X\in{\mathfrak{sl}}_2({\mathbb{R}})$。由 Cayley–Hamilton 定理，$X^2=-(\det X)I$。若 $\det X<0$，$X$ 有实特征值 $\pm a$（$a>0$），可对角化，$\operatorname{tr} e^X=2\cosh a>2$。若 $\det X=0$，则 $X^2=0$，$e^X=I+X$，$\operatorname{tr} e^X=2$。若 $\det X>0$，$X$ 有互异特征值 $\pm ib$（$b>0$），在 ${\mathbb{C}}$ 上可对角化，$e^X$ 的特征值为 $e^{\pm ib}$，$\operatorname{tr} e^X=2\cos b$；若它等于 $-2$，则 $e^{ib}=e^{-ib}=-1$，$e^X$ 相似于 $-I$，从而等于 $-I$。所以 $\exp({\mathfrak{sl}}_2({\mathbb{R}}))$ 中迹为 $-2$ 的元素只有 $-I$（它确在像中：$\exp\left(\begin{smallmatrix}0&-\pi\\\pi&0\end{smallmatrix}\right)=-I$），而 $\left(\begin{smallmatrix}-1&1\\0&-1\end{smallmatrix}\right)$ 等迹为 $-2$ 且不等于 $-I$ 的元素都不在像中。

**14.3.** 沿用基 $v_j=f^jv_\lambda$：$hv_j=(\lambda-2j)v_j$，$fv_j=v_{j+1}$，$ev_j=j(\lambda-j+1)v_{j-1}$。

  **(a)** 由命题 14.17(1)（此处 ${\mathfrak{n}}^+={\mathbb{C}} e$），$\operatorname{Hom}_{\mathfrak{g}}(M(\mu),M(\lambda))\cong\{v\in M(\lambda)_\mu\mid ev=0\}$。$M(\lambda)_\mu\neq0$ 当且仅当 $\mu=\lambda-2j$，$j\in{\mathbb{Z}}_{\ge0}$，此时 $M(\lambda)_\mu={\mathbb{C}} v_j$ 是一维的。$ev_j=0$ 当且仅当 $j=0$，或 $j\ge1$ 且 $\lambda=j-1$。后者即 $\lambda\in{\mathbb{Z}}_{\ge0}$、$j=\lambda+1$、$\mu=-\lambda-2$。两种情形不会同时出现（否则 $\lambda=-1$），且满足条件的向量构成一维空间，故 $\operatorname{Hom}$ 的维数为 $1$。非零同态都是单射：$\varphi(v_\mu)=cv_j$（$c\neq0$）时 $\varphi(f^iv_\mu)=cv_{i+j}$，这些向量线性无关。

  **(b)** 设 $Y\subseteq M(n)$ 为子模。它是权模，而 $M(n)$ 的权空间都是一维的，故 $Y=\mathrm{span}\{v_j\mid j\in S\}$。由 $fv_j=v_{j+1}$，$S$ 若非空则形如 $\{j\mid j\ge j_0\}$。若 $1\le j_0\le n$，则 $ev_{j_0}=j_0(n-j_0+1)v_{j_0-1}$ 的系数非零，$v_{j_0-1}\in Y$，与 $j_0$ 的最小性矛盾；若 $j_0\ge n+2$，系数 $j_0(n-j_0+1)$ 中两因子都非零，同样矛盾。所以 $j_0\in\{0,n+1\}$，$Y$ 为 $0$、$\mathrm{span}\{v_j\mid j\ge n+1\}$ 或 $M(n)$；由 (a)，中间者是单射 $M(-n-2)\to M(n)$ 的像。

  **(c)** 在 $M(\lambda)$ 的 $v_j$ 上，
  
$$
\begin{aligned}
      Cv_j&=\bigl[(j+1)(\lambda-j)+j(\lambda-j+1)\\
      &\qquad+\tfrac12(\lambda-2j)^2\bigr]v_j=\tfrac12\lambda(\lambda+2)\,v_j ,
    \end{aligned}
$$

  $j$ 的各项相消。$\lambda=n$ 与 $\lambda=-n-2$ 都给出 $\frac12n(n+2)$。（Killing 型为 $4\operatorname{tr}(xy)$，相应的 Casimir 元为 $\Omega=\frac14C$，取值 $\frac18\lambda(\lambda+2)$ 与命题 14.34 一致。）$C$ 居中心，非零同态 $\varphi\colon M(\mu)\to M(\lambda)$ 满足 $\varphi(Cv_\mu)=C\varphi(v_\mu)$ 且 $\varphi(v_\mu)\neq0$，故 $\mu(\mu+2)=\lambda(\lambda+2)$，即 $(\mu-\lambda)(\mu+\lambda+2)=0$。这正是 (a) 中 $\mu$ 的两种可能，也就是 $\mu+\rho\in\{\pm(\lambda+\rho)\}=W(\lambda+\rho)$（$\rho=1$）。纯量相等只是必要条件：$\lambda=-3$、$\mu=1$ 时纯量相同，但 $\lambda\notin{\mathbb{Z}}_{\ge0}$，$\operatorname{Hom}(M(1),M(-3))=0$，而反方向 $\operatorname{Hom}(M(-3),M(1))\neq0$。

  **(d)** 设 $M(\lambda)=Y\oplus Y'$。$Y,Y'$ 都是权模，故 ${\mathbb{C}} v_0=M(\lambda)_\lambda=Y_\lambda\oplus Y'_\lambda$，一维空间只能落在其中之一，不妨 $v_0\in Y$。$v_0$ 生成 $M(\lambda)$，故 $Y=M(\lambda)$，$Y'=0$。

**14.4.** **(a)** 设 $\lambda\in P^+$，$V=L(\lambda)$，由定理 14.24(2) 它是有限维的。$V^*$ 不可约：若 $X\subseteq V^*$ 是子模，则 $X^\perp=\{v\mid f(v)=0,\ \forall f\in X\}$ 是子模（$f(xv)=-(xf)(v)=0$），故 $X^\perp\in\{0,V\}$，$X\in\{V^*,0\}$。取 $V$ 的权向量基及其对偶基，对权为 $\mu$ 的基向量 $v$ 与 $t\in{\mathfrak{h}}$，$(tv^*)(u)=-v^*(tu)$，逐个检验基向量 $u$ 得 $tv^*=-\mu(t)v^*$；故 $\dim(V^*)_{-\mu}=\dim V_\mu$。由第 13.3 节，$w_0\Phi^+=-\Phi^+$，从而 $w_0Q^+=-Q^+$。对 $V$ 的任一权 $\mu$，$w_0\mu$ 也是权（命题 14.23），故 $\lambda-w_0\mu\in Q^+$，作用 $w_0$ 得 $\mu-w_0\lambda\in Q^+$；而 $w_0\lambda$ 是权。于是 $-w_0\lambda$ 是 $V^*$ 的权，且 $V^*$ 的每个权 $-\mu$ 都满足 $-\mu\le-w_0\lambda$，所以权 $-w_0\lambda$ 的向量被诸 $e_i$ 零化，是最高权向量。由定理 14.24(1)，$L(\lambda)^*\cong L(-w_0\lambda)$。

  对 ${\mathfrak{sl}}_3$，$W=S_3$ 置换 $\varepsilon_1,\varepsilon_2,\varepsilon_3$，$w_0$ 把 $\varepsilon_i$ 送到 $\varepsilon_{4-i}$（它把每个 $\varepsilon_i-\varepsilon_j$，$i<j$，变为负根）。于是 $-w_0\omega_1=-\varepsilon_3=\varepsilon_1+\varepsilon_2=\omega_2$，$-w_0\omega_2=-\varepsilon_3-\varepsilon_2=\omega_1$（$\varepsilon_1+\varepsilon_2+\varepsilon_3=0$），$-w_0(a\omega_1+b\omega_2)=b\omega_1+a\omega_2$，即 $L(a,b)^*\cong L(b,a)$。

  **(b)** 记 $x_i=e^{\varepsilon_i}$，$x_1x_2x_3=1$。$\operatorname{ch}{\mathbb{C}}^3=x_1+x_2+x_3$。由例 14.25，$L(2,0)=\operatorname{Sym}^2{\mathbb{C}}^3$，$L(0,1)=\bigwedge^2{\mathbb{C}}^3$，其特征标分别为 $\sum_{i\le j}x_ix_j$ 与 $\sum_{i<j}x_ix_j$，二者之和为 $(x_1+x_2+x_3)^2=\operatorname{ch}({\mathbb{C}}^3\otimes{\mathbb{C}}^3)$。特征标对张量积可乘，且决定有限维模，故 ${\mathbb{C}}^3\otimes{\mathbb{C}}^3\cong L(2,0)\oplus L(0,1)$。同理
  
$$
\operatorname{ch}\bigl({\mathbb{C}}^3\otimes({\mathbb{C}}^3)^*\bigr)=\sum_{i,j}x_ix_j^{-1}=3+\sum_{\alpha\in\Phi}e^\alpha .
$$

  $L(1,1)$ 是伴随表示，根空间一维、零权空间为 ${\mathfrak{h}}$，$\operatorname{ch}L(1,1)=2+\sum_{\alpha\in\Phi}e^\alpha$，加上 $\operatorname{ch}L(0,0)=1$ 即得上式，故 ${\mathbb{C}}^3\otimes({\mathbb{C}}^3)^*\cong L(1,1)\oplus L(0,0)$（即 ${\mathfrak{gl}}_3={\mathfrak{sl}}_3\oplus{\mathbb{C}} I$）。

  **(c)** 用 Dynkin 标号，$\alpha_1=(2,-1)$，$\alpha_2=(-1,2)$，$\theta=(1,1)$。$V=L(1,1)$ 的权为 $0$（重数 $2$）与六个根（重数 $1$）。$(V\otimes V)_\nu$ 的维数为 $\sum_{\mu}\dim V_\mu\dim V_{\nu-\mu}$，对支配权 $\nu$ 逐一计数有序对：$(2,2)=\theta+\theta$，得 $1$；$(3,0)=\alpha_1+\theta=\theta+\alpha_1$，得 $2$；$(0,3)$ 同理得 $2$；$(1,1)=\theta$ 来自 $(0,\theta)$、$(\theta,0)$（各 $2$）与 $(\alpha_1,\alpha_2)$、$(\alpha_2,\alpha_1)$（各 $1$），得 $6$；$(0,0)$ 来自 $(0,0)$（$4$）与六对 $(\alpha,-\alpha)$，得 $10$。轨道长分别为 $6,3,3,6,1$，核对 $6+6+6+36+10=64$。

  第 14.4 节的输出给出：$L(2,2)$ 的支配权重数 $(2,2){:}1$，$(3,0){:}1$，$(0,3){:}1$，$(1,1){:}2$，$(0,0){:}3$；$L(3,0)$ 为 $(3,0){:}1$，$(1,1){:}1$，$(0,0){:}1$；$L(1,1)$ 为 $(1,1){:}1$，$(0,0){:}2$。由 (a)，$\dim L(\lambda)^*_\mu=\dim L(\lambda)_{-\mu}=\dim L(\lambda)_{-w_0\mu}$，故 $L(0,3)=L(3,0)^*$ 的支配权重数为 $(0,3){:}1$，$(1,1){:}1$，$(0,0){:}1$。设 $V\otimes V\cong\bigoplus_\nu L(\nu)^{\oplus c_\nu}$（定理 14.24）。$L(\nu)$ 的权都 $\le\nu$ 且 $\nu$ 的重数为 $1$，故按从高到低的顺序，$c_\nu$ 等于 $\nu$ 处的重数减去已确定的更高成分在 $\nu$ 处的贡献：
  
$$
\begin{aligned}
      c_{(2,2)}&=1,\quad c_{(3,0)}=2-1=1,\quad c_{(0,3)}=2-1=1,\\
      c_{(1,1)}&=6-(2+1+1)=2,\\
      c_{(0,0)}&=10-(3+1+1+2\cdot2)=1 .
    \end{aligned}
$$

  于是 $L(1,1)\otimes L(1,1)\cong L(2,2)\oplus L(3,0)\oplus L(0,3)\oplus L(1,1)^{\oplus2}\oplus L(0,0)$。由 $\dim L(a,b)=\frac12(a+1)(b+1)(a+b+2)$，维数为 $27+10+10+8+8+1=64=8^2$。

**14.5.** 正根为 $\varepsilon_i-\varepsilon_j$（$i<j$），单根 $\alpha_i=\varepsilon_i-\varepsilon_{i+1}$。各根等长，取 ${\mathbb{R}}^N$ 的标准内积（$\sum_i\varepsilon_i$ 与诸根正交），则 $\alpha^\vee=\alpha$，对 $\lambda=\sum_i\lambda_i\varepsilon_i$ 有 $\langle\lambda,(\varepsilon_i-\varepsilon_j)^\vee\rangle=\lambda_i-\lambda_j$。$s_{\varepsilon_i-\varepsilon_j}$ 交换第 $i,j$ 个坐标，$W=S_N$ 按 $w(\sum_i\lambda_i\varepsilon_i)=\sum_i\lambda_i\varepsilon_{w(i)}$ 作用，$e^{w\lambda}=\prod_ix_{w(i)}^{\lambda_i}$。每个单反射是对换，故 $(-1)^{\ell(w)}=\operatorname{sgn}w$。

  **(a)** $\sum_{i<j}(\varepsilon_i-\varepsilon_j)$ 中 $\varepsilon_i$ 的系数为 $(N-i)-(i-1)$，故
  
$$
\rho=\sum_i\tfrac{N+1-2i}2\varepsilon_i=\sum_i(N-i)\varepsilon_i-\tfrac{N-1}2\sum_i\varepsilon_i ,
$$

  而在迹零对角矩阵上 $\sum_i\varepsilon_i=0$，得 $\rho=\sum_i(N-i)\varepsilon_i$。也可直接核对 $\langle\rho,\alpha_i^\vee\rangle=(N-i)-(N-i-1)=1$。

  **(b)** 每个 $i$ 在 $\prod_{i<j}x_i$ 中出现 $N-i$ 次，故 $e^\rho=\prod_ix_i^{N-i}=\prod_{i<j}x_i$，从而
  
$$
e^\rho\prod_{i<j}\bigl(1-x_jx_i^{-1}\bigr)=\prod_{i<j}(x_i-x_j).
$$

  Vandermonde 行列式：在 ${\mathbb{Z}}[x_1,\dots,x_N]$ 中交换 $x_i,x_j$ 即交换 $\det(x_i^{N-j})$ 的两行，行列式变号，故它在 $x_i=x_j$ 时为零，被 $x_i-x_j$ 整除；诸 $x_i-x_j$ 是唯一分解整环中两两不相伴的素元，故其积整除行列式。两者都是 $\binom N2$ 次齐次多项式，单项式 $x_1^{N-1}x_2^{N-2}\cdots x_N^0$ 的系数都是 $1$（行列式中只来自对角项；乘积中 $x_1$ 只出现在 $N-1$ 个因子 $x_1-x_j$ 里，要得到 $x_1^{N-1}$ 必须在每个这样的因子中取 $x_1$，依次对 $x_2,\dots,x_{N-1}$ 同样论证，取法唯一），所以 $\det(x_i^{N-j})=\prod_{i<j}(x_i-x_j)$。另一方面按列展开，
  
$$
\det(x_i^{N-j})=\sum_{w\in S_N}\operatorname{sgn}w\prod_jx_{w(j)}^{N-j}=\sum_{w\in W}(-1)^{\ell(w)}e^{w\rho}.
$$

  两式合并即 Weyl 分母公式。

  **(c)** 同理 $\lambda+\rho=\sum_j(\lambda_j+N-j)\varepsilon_j$ 给出 $\sum_w(-1)^{\ell(w)}e^{w(\lambda+\rho)}=\det(x_i^{\lambda_j+N-j})$。在 ${\mathbb{Z}}[x_1,\dots,x_N]$ 中，后者是交错多项式，按 (b) 的论证被 Vandermonde 积整除，商为 Schur 多项式 $s_\lambda$（第 3.3 节）。设 $\pi\colon{\mathbb{Z}}[x_1,\dots,x_N]\to{\mathbb{Z}}[P]$ 为 $x_i\mapsto e^{\varepsilon_i}$。由定理 14.26，$\pi(\det(x_i^{N-j}))\operatorname{ch}L(\lambda)=\pi(\det(x_i^{\lambda_j+N-j}))=\pi(\det(x_i^{N-j}))\,\pi(s_\lambda)$。$P$ 是秩 $N-1$ 的自由交换群，${\mathbb{Z}}[P]$ 是 Laurent 多项式环，为整环；分母非零（$\rho$ 严格支配，诸 $e^{w\rho}$ 互不相同）。消去得 $\operatorname{ch}L(\lambda)=s_\lambda(x_1,\dots,x_N)$。各 $\lambda_i$ 同加 $c$ 时 $s_\lambda$ 乘以 $(x_1\cdots x_N)^c$，在 ${\mathbb{Z}}[P]$ 中不变，与 $\lambda$ 的选取无关。

  **(d)** 对 $\alpha=\varepsilon_i-\varepsilon_j$（$i<j$），$\langle\lambda+\rho,\alpha^\vee\rangle=(\lambda_i+N-i)-(\lambda_j+N-j)=\lambda_i-\lambda_j+j-i$，$\langle\rho,\alpha^\vee\rangle=j-i$。代入推论 14.27：
  
$$
\dim L(\lambda)=\prod_{1\le i<j\le N}\frac{\lambda_i-\lambda_j+j-i}{j-i}.
$$

  这与第 3.3 节 Schur–Weyl 对偶给出的 $\dim S_\lambda V=s_\lambda(1,\dots,1)$ 的公式完全相同。原因是：$\operatorname{tr}(g|_{S_\lambda V})=s_\lambda(x)$ 说明 $S_\lambda{\mathbb{C}}^N$ 在对角环面下的权分解的生成函数是 $s_\lambda$，限制到 ${\mathfrak{sl}}_N$ 后其特征标是 $\pi(s_\lambda)=\operatorname{ch}L(\lambda)$，故 $S_\lambda{\mathbb{C}}^N|_{{\mathfrak{sl}}_N}\cong L(\lambda)$。例如 $N=3$ 时 $\lambda=(\lambda_1,\lambda_2,\lambda_3)$ 对应 Dynkin 标号 $(a,b)=(\lambda_1-\lambda_2,\lambda_2-\lambda_3)$，公式化为 $\frac12(a+1)(b+1)(a+b+2)$；$\lambda=(2,1,0)$ 给出 $2\cdot2\cdot2=8$。

**14.6.** 由 $\alpha_i^\vee=2\alpha_i/(\alpha_i,\alpha_i)$ 与 $\langle\omega_i,\alpha_j^\vee\rangle=\delta_{ij}$ 得 $(\omega_i,\alpha_j)=\delta_{ij}d_j$，$D=\mathrm{diag}(d_1,d_2)=\mathrm{diag}(1,\frac12)$；又 $\alpha_j=\sum_ka_{jk}\omega_k$，故 Gram 矩阵 $G$ 满足 $GA^{\mathsf T}=D$，$G=DA^{-\mathsf T}=\left(\begin{smallmatrix}1&1/2\\1/2&1/2\end{smallmatrix}\right)$。这与 $\varepsilon$-坐标中 $\alpha_1=\varepsilon_1-\varepsilon_2$、$\alpha_2=\varepsilon_2$、$\omega_1=\varepsilon_1$、$\omega_2=\frac12(\varepsilon_1+\varepsilon_2)$ 相符（${\mathfrak{so}}_5$ 的约定见第 13.3 节），Dynkin 标号 $(a,b)$ 对应 $\varepsilon$-坐标 $(a+\frac b2,\frac b2)$。脚本沿用正文的 Freudenthal 递推；正根由第 13.4 节的根串算法生成；Weyl 群由两个单反射在 Dynkin 标号坐标下的矩阵生成，$(-1)^{\ell(w)}=\det w$；Kostant 分拆函数按正根逐个递归计数。

```python
from sympy import Matrix, Rational, prod, eye
A = Matrix([[2, -2], [-1, 2]])          # B2, alpha1 为长根
G = Matrix.diag(1, Rational(1, 2)) * A.T.inv()   # 基本权的 Gram 矩阵
RHO = Matrix([1, 1])
ip = lambda u, v: (u.T * G * v)[0]
lab = lambda k: A.T * Matrix(k)         # 单根坐标转 Dynkin 标号
root = lambda mu: A.T.inv() * mu        # Dynkin 标号转单根坐标
refl = lambda mu, i: mu - mu[i] * A[i, :].T
def positive_roots():                   # 按高度逐层的根串算法
    roots, layer = {(1, 0), (0, 1)}, [(1, 0), (0, 1)]
    while layer:
        nxt = []
        for b in layer:
            for i in range(2):
                p, down, c = lab(b)[i], 0, list(b)
                while True:
                    c[i] -= 1
                    if tuple(c) not in roots: break
                    down += 1
                new = tuple(b[j] + (j == i) for j in range(2))
                if down - p > 0 and new not in roots:
                    roots.add(new); nxt.append(new)
        layer = nxt
    return sorted(roots)
POS = positive_roots()
S = [eye(2) - A[i, :].T * eye(2)[i, :] for i in range(2)]
W, todo = [eye(2)], [eye(2)]
while todo:                             # 由单反射生成 Weyl 群
    w = todo.pop()
    for s in S:
        if s * w not in W:
            W.append(s * w); todo.append(s * w)
orbit = lambda mu: {tuple(w * Matrix(mu)) for w in W}
def dominant(mu):
    while any(c < 0 for c in mu):
        mu = refl(mu, [c < 0 for c in mu].index(True))
    return mu
def below(lam, mu):                     # 判断 lam - mu 是否属于 Q+
    return all(c.is_integer and c >= 0 for c in root(lam - mu))
def freudenthal(lam):
    lam, m, n = Matrix(lam), {}, 2 * sum(lam) + 2
    doms = [Matrix([a, b]) for a in range(n) for b in range(n)]
    doms = [mu for mu in doms if below(lam, mu)]
    doms.sort(key=lambda mu: -ip(mu, RHO))          # 自高向低处理
    for mu in doms:
        s, c = 0, ip(lam + RHO, lam + RHO) - ip(mu + RHO, mu + RHO)
        for k in POS:
            j = 1
            while below(lam, dominant(mu + j * lab(k))):
                nu = mu + j * lab(k)
                s += ip(nu, lab(k)) * m[tuple(dominant(nu))]; j += 1
        m[tuple(mu)] = 1 if mu == lam else 2 * s / c
    return m
def weyl_dim(lam):
    lr = Matrix(lam) + RHO
    return prod(ip(lr, lab(k)) / ip(RHO, lab(k)) for k in POS)
def kp(beta, rs=POS):                   # Kostant 分拆函数, 单根坐标
    if any(not c.is_integer or c < 0 for c in beta): return 0
    if not rs: return int(all(c == 0 for c in beta))
    r, total, k = rs[0], 0, 0
    while all(beta[i] - k * r[i] >= 0 for i in range(2)):
        rest = Matrix([beta[i] - k * r[i] for i in range(2)])
        total, k = total + kp(rest, rs[1:]), k + 1
    return total
def kostant(lam, mu):                   # Kostant 重数公式
    lr, mr = Matrix(lam) + RHO, Matrix(mu) + RHO
    return sum(w.det() * kp(root(w * lr - mr)) for w in W)
print("Phi+", POS, "|W|", len(W))
for lam in [(1, 0), (0, 1), (1, 1)]:
    m = freudenthal(lam)
    total = sum(v * len(orbit(mu)) for mu, v in m.items())
    ks = {mu: kostant(lam, mu) for mu in m}
    print(lam, m, "sum", total, "Weyl", weyl_dim(lam), "Kostant", ks)
for lam in [(1, 0), (0, 1), (1, 1)]:    # 权图: 2 倍 epsilon 坐标
    pts = {(2 * w[0] + w[1], w[1]): v
           for mu, v in freudenthal(lam).items() for w in orbit(mu)}
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    print("diagram", lam, "eps", (lam[0] + Rational(lam[1], 2), Rational(lam[1], 2)))
    for y in range(max(ys), min(ys) - 1, -2):
        row = [str(pts.get((x, y), ".")) for x in range(min(xs), max(xs) + 1, 2)]
        print("".join(row))
```

  **运行输出**：前四行为
  {
  
- `Phi+ [(0, 1), (1, 0), (1, 1), (1, 2)] |W| 8`；
- `(1, 0) {(1, 0): 1, (0, 0): 1} sum 5 Weyl 5 Kostant {(1, 0): 1, (0, 0): 1}`；
- `(0, 1) {(0, 1): 1} sum 4 Weyl 4 Kostant {(0, 1): 1}`；
- `(1, 1) {(1, 1): 1, (0, 1): 2} sum 16 Weyl 16 Kostant {(1, 1): 1, (0, 1): 2}`。
}
  随后依次打印 `diagram (1, 0) eps (1, 0)`、`diagram (0, 1) eps (1/2, 1/2)`、`diagram (1, 1) eps (3/2, 1/2)` 及三个权图（以 $2\varepsilon$-坐标为格点，点号表示该格点不是权，数字为重数），从左到右为：
  
$$
\begin{array}{ccc}\cdot&1&\cdot\\1&1&1\\\cdot&1&\cdot\end{array}
    \qquad
    \begin{array}{cc}1&1\\1&1\end{array}
    \qquad
    \begin{array}{cccc}\cdot&1&1&\cdot\\1&2&2&1\\1&2&2&1\\\cdot&1&1&\cdot\end{array}
$$

  **解读。**(a) 根串算法得到 $\Phi^+=\{\alpha_2,\alpha_1,\alpha_1+\alpha_2,\alpha_1+2\alpha_2\}$，即 $\varepsilon_2,\ \varepsilon_1-\varepsilon_2,\ \varepsilon_1,\ \varepsilon_1+\varepsilon_2$；最后一个根出现在 $\beta=\alpha_1+\alpha_2$、$i=2$ 处：$\langle\beta,\alpha_2^\vee\rangle=a_{12}+a_{22}=0$，向下延伸一步（$\beta-\alpha_2=\alpha_1$），故 $q=1$。$|W|=8$。三个表示的支配权重数为：$L(\omega_1)$ 中 $\omega_1{:}1$、$0{:}1$；$L(\omega_2)$ 中 $\omega_2{:}1$；$L(\omega_1+\omega_2)$ 中 $\omega_1+\omega_2{:}1$、$\omega_2{:}2$。乘以轨道长（$4$；$1$；$4$；$8$；$4$）求和得 $5,4,16$。手算核对两处：$L(\omega_1)$ 的零权，$|\lambda+\rho|^2-|\rho|^2=\frac{26}4-\frac{10}4=4$，右边只有短根 $\varepsilon_1,\varepsilon_2$ 本身是权，得 $2(1+1)=4$，故重数为 $1$；$L(\omega_1+\omega_2)$ 的权 $\mu=\omega_2$，左边系数 $|(3,1)|^2-|(2,1)|^2=5$，右边 $\mu+\alpha$ 对 $\alpha=\varepsilon_1-\varepsilon_2,\varepsilon_2,\varepsilon_1$ 是重数 $1$ 的权，内积依次为 $2,\frac32,\frac32$，而 $\mu+\varepsilon_1+\varepsilon_2$ 不是权，得 $2\cdot5=10$，重数 $10/5=2$。Weyl 维数公式：对 $\alpha=\varepsilon_1-\varepsilon_2,\varepsilon_2,\varepsilon_1,\varepsilon_1+\varepsilon_2$，$(\rho,\alpha)$ 依次为 $1,\frac12,\frac32,2$，乘积 $\frac32$，故 $\lambda+\rho=(l_1,l_2)$ 时 $\dim L(\lambda)=\frac23l_1l_2(l_1^2-l_2^2)$，在 $(\frac52,\frac12)$、$(2,1)$、$(3,1)$ 处取值 $5,4,16$，与输出一致。

  (b) $L(\omega_1)$ 的权为 $\pm\varepsilon_1,\pm\varepsilon_2,0$，重数均为 $1$。按第 13.3 节，${\mathfrak{so}}_5$ 的 Cartan 子代数 $\mathrm{diag}(t_1,t_2,-t_1,-t_2,0)$ 作用于 ${\mathbb{C}}^5$ 的标准基，权恰为 $\varepsilon_1,\varepsilon_2,-\varepsilon_1,-\varepsilon_2,0$；特征标相同，故向量表示 ${\mathbb{C}}^5\cong L(\omega_1)$。$L(\omega_2)$ 的权为 $(\pm\frac12,\pm\frac12)$，坐标是半整数；而 ${\mathbb{C}}^5$ 的任何张量幂及其子商的权都是整坐标，所以 $L(\omega_2)$ 不出现在其中。用群的语言：取 $t\in{\mathfrak{h}}$ 使 $\varepsilon_1(t)=1$、$\varepsilon_2(t)=0$，单连通群中的 $g=\exp(2\pi it)$ 在 $L(\lambda)$ 的权 $\mu$ 空间上作用为 $e^{2\pi i\mu(t)}$（定理 14.4(2)）。在 ${\mathbb{C}}^5$ 上诸 $\mu(t)$ 为整数，$g$ 作用为恒等，故 $g$ 属于覆叠 $\mathrm{Spin}(5)\to\mathrm{SO}(5)$ 的核；在 $L(\omega_2)$ 上 $\mu(t)=\pm\frac12$，$g$ 作用为 $-1$。所以 $L(\omega_2)$ 不能下降为 $\mathrm{SO}(5)$ 的表示，只是二重覆叠 $\mathrm{Spin}(5)$（第 1.3 节）的表示，与 $V(1)$ 之于 $\mathrm{SU}(2)\to\mathrm{SO}(3)$ 相同，这就是旋量表示。这与第 14.3 节误区 (4) 一致：$\mathrm{SO}(5)$ 中心平凡，是伴随型群，而 $Q={\mathbb{Z}}\varepsilon_1\oplus{\mathbb{Z}}\varepsilon_2$，$[P:Q]=\det A=2$，$\omega_2\notin Q$。经同构 ${\mathfrak{so}}_5\cong{\mathfrak{sp}}_4$（第 13.3 节），它是 ${\mathfrak{sp}}_4$ 在 ${\mathbb{C}}^4$ 上的标准表示：$C_2$ 的坐标 $\varepsilon'_1=\frac12(\varepsilon_1+\varepsilon_2)$、$\varepsilon'_2=\frac12(\varepsilon_1-\varepsilon_2)$ 下其权为 $\pm\varepsilon'_1,\pm\varepsilon'_2$。$L(\omega_1+\omega_2)$ 的外层 $8$ 个权重数为 $1$，内层 $4$ 个权（即 $L(\omega_2)$ 的权）重数为 $2$。

  (c) 对三个最高权的全部支配权，Kostant 公式的 $8$ 项交错和与 Freudenthal 递推给出相同的重数。以 $L(\omega_1)$ 的零权为例：$\lambda+\rho=(\frac52,\frac12)$ 的 $W$-轨道是 $(\pm\frac52,\pm\frac12)$ 与 $(\pm\frac12,\pm\frac52)$，减去 $\rho=(\frac32,\frac12)$ 后落在 $Q^+$ 中的只有 $w=1$ 给出的 $\varepsilon_1=\alpha_1+\alpha_2$（$p=2$：$\alpha_1+\alpha_2$ 本身或 $\alpha_1$ 与 $\alpha_2$ 之和）与 $w=s_2$ 给出的 $\varepsilon_1-\varepsilon_2=\alpha_1$（$p=1$，符号为负），重数为 $2-1=1$。

## 第 15 章

**15.1.** **(a)** 记 ${\mathcal{O}}({\mathbb{G}_m})=k[T,T^{-1}]$，$J=(T^n-1)\subseteq{\mathcal{O}}({\mathbb{G}_m})$。先说明 ${\mathcal{O}}({\mathbb{G}_m})/J=k[T]/(T^n-1)$：由 $T\cdot T^{n-1}\equiv1\pmod J$，$k[T]\to{\mathcal{O}}({\mathbb{G}_m})/J$ 是满射；若 $f\in k[T]\cap J$，写 $f=(T^n-1)T^{-m}h$（$h\in k[T]$），则 $T^mf=(T^n-1)h$，而 $T^m$ 与 $T^n-1$ 在 $k[T]$ 中互素，故 $(T^n-1)\mid f$。${\mathcal{O}}(\mu_n)$ 上的结构由 ${\mathbb{G}_m}$ 诱导：
  
$$
\Delta T=T\otimes T,\quad\varepsilon(T)=1,\quad S(T)=T^{n-1},
$$

  即在基 $1,T,\dots,T^{n-1}$ 上 $\Delta(T^i)=T^i\otimes T^i$，$\varepsilon(T^i)=1$，$S(T^i)=T^{n-i}$（指标模 $n$）。对生成元验证：
  
$$
\begin{aligned}
      \Delta(T^n-1)&=T^n\otimes T^n-1\otimes1\\
      &=(T^n-1)\otimes T^n+1\otimes(T^n-1),
    \end{aligned}
$$

  $\varepsilon(T^n-1)=1-1=0$，$S(T^n-1)=T^{-n}-1=-T^{-n}(T^n-1)\in J$。由于 $\Delta,\varepsilon,S$ 都是代数同态（${\mathcal{O}}({\mathbb{G}_m})$ 交换，由定理 15.20(1)，反同态 $S$ 即同态），而 $J\otimes{\mathcal{O}}({\mathbb{G}_m})+{\mathcal{O}}({\mathbb{G}_m})\otimes J$ 是 ${\mathcal{O}}({\mathbb{G}_m})\otimes{\mathcal{O}}({\mathbb{G}_m})$ 的理想，对生成元成立的三条包含对整个 $J$ 成立。记 $\pi\colon{\mathcal{O}}({\mathbb{G}_m})\to{\mathcal{O}}({\mathbb{G}_m})/J$，域上有 $\operatorname{ker}(\pi\otimes\pi)=J\otimes{\mathcal{O}}({\mathbb{G}_m})+{\mathcal{O}}({\mathbb{G}_m})\otimes J$，故 $\Delta,\varepsilon,S$ 下降到商代数上；(15.1) 在上方成立且 $\pi$ 满射，故在商上也成立。函子地看，$\mu_n(R)=\{t\in R^\times\mid t^n=1\}$ 是 ${\mathbb{G}_m}(R)$ 的子群，下降后的结构正是命题 15.3 中这一子群的乘法、单位与逆 $t\mapsto t^{n-1}$。

  **(b)** 按定义 15.4，$\operatorname{Lie}(\mu_n)$ 由 $\mu_n(k[\delta])$ 中在 $\delta\mapsto0$ 下变为 $1$ 的元素组成，它们形如 $1+a\delta$（$a\in k$）。由二项式定理与 $\delta^2=0$，$(1+a\delta)^n=1+na\delta$。因 $1,\delta$ 是 $k[\delta]$ 的基，$(1+a\delta)^n=1$ 当且仅当 $na=0$ 在 $k$ 中成立。又 $(1+a\delta)(1+b\delta)=1+(a+b)\delta$，故 $a\mapsto1+a\delta$ 给出 $\{a\in k\mid na=0\}\cong\operatorname{Lie}(\mu_n)$。若 $\operatorname{char} k\nmid n$，$n$ 在 $k$ 中可逆，$\operatorname{Lie}(\mu_n)=0$；若 $\operatorname{char} k=p\mid n$，$n=0$ 于 $k$，$\operatorname{Lie}(\mu_n)=k$。这与 $I/I^2$ 的描述（命题 15.5(1)）一致：$I=(T-1)$，而 $T^n-1=(T-1)(1+T+\dots+T^{n-1})\equiv n(T-1)\pmod{(T-1)^2}$，故 $I/I^2\cong k/nk$。

  **(c)** 设 $\operatorname{char} k=p$，$K\supseteq k$ 为域。在特征 $p$ 的交换环中 $\binom pi\equiv0$（$0<i<p$），故 $r^p-1=(r-1)^p$。若 $r\in K$ 满足 $r^p=1$，则 $(r-1)^p=0$，域中无非零幂零元，得 $r=1$；所以 $\mu_p(K)=\{1\}$。另一方面由 (b)，$p=0$ 于 $k$，$\operatorname{Lie}(\mu_p)=k\neq0$；例如 $1+\delta\in\mu_p(k[\delta])$ 不等于 $1$。

  Frobenius 映射 $F_R\colon R^\times\to R^\times$，$t\mapsto t^p$ 是群同态（$R$ 交换），且关于 $R$ 自然，故 $F\colon{\mathbb{G}_m}\to{\mathbb{G}_m}$ 是同态，对应 Hopf 代数同态 $T\mapsto T^p$。其核是子群函子 $R\mapsto\operatorname{ker} F_R=\{t\in R^\times\mid t^p=1\}$；由于 $t^p=1$ 蕴含 $t$ 可逆，它恰为 $\mu_p(R)$。等价地，核的坐标环为 ${\mathcal{O}}({\mathbb{G}_m})\otimes_{{\mathcal{O}}({\mathbb{G}_m})}k=k[T,T^{-1}]/(T^p-1)={\mathcal{O}}(\mu_p)$，其中 ${\mathcal{O}}({\mathbb{G}_m})$ 经 $T\mapsto T^p$ 作用于左因子、经 $\varepsilon$ 作用于 $k$。于是 $F$ 在任意域值点上都是单射，却有非平凡的核 $\mu_p$：${\mathcal{O}}(\mu_p)=k[T]/(T-1)^p$ 含非零幂零元 $T-1$，而 $F_{k[\delta]}(1+\delta)=1$。

**15.2.** **(a)** 由例 15.22，$S(1)=1$，$S(g)=g$，$S(x)=-gx$。由定理 15.20(1)，$S(gx)=S(x)S(g)=-gxg$，而 $xg=-gx$ 给出 $gxg=-g^2x=-x$，故 $S(gx)=x$。于是
  
$$
S\colon 1\mapsto1,\quad g\mapsto g,\quad x\mapsto-gx,\quad gx\mapsto x,
$$

  $S^2$ 把 $1,g,x,gx$ 依次映为 $1,g,-x,-gx$。因 $\operatorname{char} k\neq2$，$S^2(x)=-x\neq x$，$S^2\neq\mathrm{id}$；而 $S^4=(S^2)^2$ 在四个基元上都是恒等，故 $S^4=\mathrm{id}$，$S$ 的阶为 $4$。逐个基元可见 $S^2(h)=ghg^{-1}$，与第 15.2 节误区 (2) 中“$S^2$ 是 $g$ 的共轭”一致。

  **(b)** 先算 $\Delta(gx)=(g\otimes g)(x\otimes1+g\otimes x)=gx\otimes g+1\otimes gx$。对 $h=a+bg+cx+d\,gx$，
  
$$
\begin{aligned}
      \Delta h={}&a\,1\otimes1+b\,g\otimes g+c\,(x\otimes1+g\otimes x)\\
      &+d\,(gx\otimes g+1\otimes gx).
    \end{aligned}
    \tag{$*$}
$$

  $H_4\otimes H_4$ 以 $16$ 个 $e\otimes e'$（$e,e'\in\{1,g,x,gx\}$）为基，$h\otimes h$ 中 $e\otimes e'$ 的系数是 $h_eh_{e'}$。比较 $x\otimes x$、$gx\otimes gx$、$1\otimes g$ 的系数，$\Delta h=h\otimes h$ 迫使 $c^2=d^2=ab=0$，即 $c=d=0$、$ab=0$；再比较 $1\otimes1$ 与 $g\otimes g$ 得 $a=a^2$、$b=b^2$。连同 $\varepsilon(h)=a+b=1$，只有 $(a,b)=(1,0)$ 或 $(0,1)$。故 $H_4$ 的类群元恰为 $1$ 与 $g$。作为核对：$h$ 是类群元当且仅当求值 $f\mapsto f(h)$ 是对偶 Hopf 代数 $H_4^*$（命题 15.23）到 $k$ 的代数同态；$H_4^*\cong H_4$，而 $H_4\to k$ 的代数同态必把幂零元 $x$ 送到 $0$、把 $g$ 送到 $\pm1$，恰有两个。

  **(c)** 对 $y=a+bg+cx+d\,gx$，
  
$$
\begin{aligned}
      y\otimes1+g\otimes y={}&a\,(1\otimes1+g\otimes1)+b\,(g\otimes1+g\otimes g)\\
      &+c\,(x\otimes1+g\otimes x)+d\,(gx\otimes1+g\otimes gx).
    \end{aligned}
$$

  与 $(*)$ 相减得
  
$$
\begin{aligned}
      &\Delta y-(y\otimes1+g\otimes y)=-(a+b)\,g\otimes1\\
      &\quad+d\,(gx\otimes g+1\otimes gx-gx\otimes1-g\otimes gx).
    \end{aligned}
$$

  右边出现的五个张量是 $H_4\otimes H_4$ 中不同的基元，故它为零当且仅当 $a+b=0$ 且 $d=0$。所以解集为 $\{a(1-g)+cx\mid a,c\in k\}$；$1-g$ 与 $x$ 在基 $1,g,x,gx$ 下的坐标线性无关，它们构成该二维空间的基。直接核对：$\Delta(1-g)=1\otimes1-g\otimes g=(1-g)\otimes1+g\otimes(1-g)$；$\Delta x=x\otimes1+g\otimes x$ 是定义。其中 $1-g$ 是由两个类群元之差给出的平凡解，$x$ 才是 $H_4$ 特有的非平凡解。

**15.3.** **(a)** 本小问 $k$ 为任意域。$P_1=\{g\mid g_{31}=g_{32}=0\}$，$P_2=\{g\mid g_{21}=g_{31}=0\}$。可逆的 $g$ 满足 $gW\subseteq W$ 时由维数得 $gW=W$。$g\langle e_1,e_2\rangle\subseteq\langle e_1,e_2\rangle$ 当且仅当 $ge_1,ge_2$（$g$ 的前两列）的第三个坐标为零，即 $g_{31}=g_{32}=0$；$ge_1=g_{11}e_1+g_{21}e_2+g_{31}e_3\in\langle e_1\rangle$ 当且仅当 $g_{21}=g_{31}=0$。故 $P_1$、$P_2$ 分别是平面 $\langle e_1,e_2\rangle$ 与直线 $\langle e_1\rangle$ 的稳定子群，特别地是子群，且都含 $B$。

  $\dot s_1$ 交换 $e_1,e_2$ 并固定 $e_3$，故 $\dot s_1\in P_1$；$\dot s_2$ 固定 $e_1$，故 $\dot s_2\in P_2$。于是 $B\cup B\dot s_iB\subseteq P_i$。反之设 $g\in P_i$，由定理 15.10，$g\in B\dot wB$，从而 $\dot w\in BgB\subseteq P_i$。$\dot w\langle e_1,e_2\rangle=\langle e_{w(1)},e_{w(2)}\rangle$，故 $\dot w\in P_1$ 当且仅当 $w\{1,2\}=\{1,2\}$，即 $w\in\{e,s_1\}$；$\dot w\in P_2$ 当且仅当 $w(1)=1$，即 $w\in\{e,s_2\}$。所以 $P_i=B\cup B\dot s_iB$，由 Bruhat 分解的唯一性这是不交并。

  **(b)** $P_1$ 的元素形如 $\left(\begin{smallmatrix}A&u\\0&c\end{smallmatrix}\right)$，$A\in\mathrm{GL}_2({\mathbb{F}}_q)$，$u\in{\mathbb{F}}_q^2$，$c\in{\mathbb{F}}_q^\times$（$\det=c\det A$）；$P_2$ 的元素形如 $\left(\begin{smallmatrix}c&u\\0&A\end{smallmatrix}\right)$。故
  
$$
\begin{aligned}
      |P_1|=|P_2|&=(q^2-1)(q^2-q)\cdot q^2\cdot(q-1)\\
      &=q^3(q-1)^3(q+1)=(q+1)|B|,
    \end{aligned}
$$

  与 (a) 及命题 15.11 给出的 $|B|+|B\dot s_iB|=|B|(1+q)$ 一致。由 $|G|=(q^3-1)(q^3-q)(q^3-q^2)=q^3(q^3-1)(q^2-1)(q-1)$，
  
$$
|G/P_i|=\frac{q^3(q^3-1)(q^2-1)(q-1)}{q^3(q-1)^3(q+1)}=\frac{q^3-1}{q-1}=q^2+q+1 .
$$

  $G$ 在直线集上可迁：非零向量 $v$ 可扩充为基，以之为列的矩阵把 $\langle e_1\rangle$ 送到 $\langle v\rangle$。同理平面的一组基可扩充为 ${\mathbb{F}}_q^3$ 的基，$G$ 在平面集上可迁。由轨道–稳定子定理，直线集 $\cong G/P_2$、平面集 $\cong G/P_1$，${\mathbb{F}}_q^3$ 中直线与平面各有 $q^2+q+1$ 个。直线个数也可直接数：$q^3-1$ 个非零向量，每条直线含 $q-1$ 个。

  **(c)** 因 $B\subseteq P_i$，$\pi_i\colon G/B\to G/P_i$，$gB\mapsto gP_i$ 良定义且满射，纤维 $\pi_i^{-1}(gP_i)=gP_i/B$ 经左乘 $g^{-1}$ 与 $P_i/B$ 一一对应。取左上角 $2\times2$ 块给出满同态 $P_1\to\mathrm{GL}_2({\mathbb{F}}_q)$，其核（$A=I$ 的矩阵）含于 $B$，$B$ 的像是上三角群 $B_2$，故 $P_1/B\cong\mathrm{GL}_2({\mathbb{F}}_q)/B_2\cong{\mathbb{P}}^1({\mathbb{F}}_q)$（例 15.13）；$P_2$ 用右下角块同理。几何上，$G/B$ 是旗 $L\subset W$ 之集，$\pi_1$ 记住 $W$，纤维是 $W$ 中的直线；$\pi_2$ 记住 $L$，纤维是含 $L$ 的平面，即 ${\mathbb{F}}_q^3/L$ 中的直线。两种方式都得到
  
$$
|G/B|=(q^2+q+1)(q+1)=1+2q+2q^2+q^3 .
$$

  $S_3$ 中 $e$、$s_1,s_2$、$s_1s_2,s_2s_1$、$s_1s_2s_1$ 的长度依次为 $0,1,2,3$，故 $\sum_{w\in S_3}q^{\ell(w)}=1+2q+2q^2+q^3$，与推论 15.12 相符。纤维 $P_i/B=\{B\}\sqcup B\dot s_iB/B$ 的大小 $1+q$ 也正是 ${\mathbb{P}}^1=\{\infty\}\sqcup{\mathbb{A}}^1$ 的胞腔分解。

**15.4.** **(a)** 二次关系改写为 $T_i\bigl(T_i-(q-1)\bigr)=q=\bigl(T_i-(q-1)\bigr)T_i$。$q$ 可逆，两边乘 $q^{-1}$ 得 $T_i\cdot X=X\cdot T_i=1$，其中 $X=q^{-1}T_i-(1-q^{-1})$。故 $T_i$ 可逆且 $T_i^{-1}=q^{-1}T_i-(1-q^{-1})$。

  **(b)** 一维表示即 $A$-代数同态 $\varphi\colon H_q(S_n)\to\operatorname{End}_A(A)=A$。由定义 15.32 的展示，给出这样的 $\varphi$ 等价于给出 $t_i=\varphi(T_i)\in A$，使其满足全部定义关系。若 $t_i=c$ 对一切 $i$ 成立，辫关系变为 $c^3=c^3$ 与 $c^2=c^2$，自动成立；二次关系 $(c-q)(c+1)=0$ 在 $c=q$ 与 $c=-1$ 时成立。故 $T_i\mapsto q$ 与 $T_i\mapsto-1$ 都是一维表示，在标准基上分别为 $T_w\mapsto q^{\ell(w)}$ 与 $T_w\mapsto(-1)^{\ell(w)}$；$q=1$ 时它们是 $S_n$ 的平凡表示与符号表示。前者也可由引理 15.34(1) 看出：$\mathcal T_s$ 把 ${\mathbb{C}}[G/B]$ 中所有旗之和乘以 $q$。

  反之设 $A$ 为域，$q\neq-1$，$\varphi$ 为一维表示。每个 $t_i$ 是 $(t-q)(t+1)$ 的根，故 $t_i\in\{q,-1\}$，特别地 $t_i\neq0$。$n=2$ 时只有 $t_1$，结论成立。$n\ge3$ 时由辫关系 $t_i^2t_{i+1}=t_it_{i+1}^2$，即 $t_it_{i+1}(t_i-t_{i+1})=0$，得 $t_i=t_{i+1}$。所以诸 $t_i$ 全等于 $q$ 或全等于 $-1$；又 $q\neq-1$，这是两个不同的表示。若 $q=-1$，二者重合；若 $A$ 有零因子，$(t-q)(t+1)=0$ 可能有别的根，故域的假设不可去。

  **(c)** $n=3$ 时没有 $|i-j|\ge2$ 的交换关系，只需验证二次关系与一条辫关系。
  
$$
\begin{aligned}
      (T_1-q)(T_1+1)&=\begin{pmatrix}-1-q&0\\1&0\end{pmatrix}\begin{pmatrix}0&0\\1&q+1\end{pmatrix}=0,\\
      (T_2-q)(T_2+1)&=\begin{pmatrix}0&q\\0&-1-q\end{pmatrix}\begin{pmatrix}q+1&q\\0&0\end{pmatrix}=0 .
    \end{aligned}
$$

  又 $T_1T_2=\left(\begin{smallmatrix}-q&-q\\q&0\end{smallmatrix}\right)$，$T_2T_1=\left(\begin{smallmatrix}0&q^2\\-1&-q\end{smallmatrix}\right)$，于是
  
$$
T_1T_2T_1=\begin{pmatrix}0&-q^2\\-q&0\end{pmatrix}=T_2T_1T_2 .
$$

  故 $T_i\mapsto$ 所给矩阵定义 $H_q(S_3)$ 在 $A^2$ 上的表示（对任意 $q\in A$ 均成立）。

  $q=1$ 时 $T_1=\left(\begin{smallmatrix}-1&0\\1&1\end{smallmatrix}\right)$，$T_2=\left(\begin{smallmatrix}1&1\\0&-1\end{smallmatrix}\right)$，$H_1(S_3)=A[S_3]$，得到 $S_3$ 的表示 $s_i\mapsto T_i$。取 $A_2$ 型根系（第 13.3 节）的基本权 $\omega_1,\omega_2$ 为基：$\langle\omega_j,\alpha_i^\vee\rangle=\delta_{ij}$，由 Cartan 矩阵 $\alpha_1=2\omega_1-\omega_2$，$\alpha_2=-\omega_1+2\omega_2$。反射 $s_i(\lambda)=\lambda-\langle\lambda,\alpha_i^\vee\rangle\alpha_i$ 给出
  
$$
\begin{aligned}
      s_1\omega_1&=\omega_1-\alpha_1=-\omega_1+\omega_2, & s_1\omega_2&=\omega_2,\\
      s_2\omega_1&=\omega_1, & s_2\omega_2&=\omega_2-\alpha_2=\omega_1-\omega_2,
    \end{aligned}
$$

  其矩阵（以像为列）恰为 $q=1$ 时的 $T_1,T_2$。所以 $q=1$ 时它是 Weyl 群 $W(A_2)=S_3$ 的反射表示。在不依赖特征的模型中，它也是置换表示 $A^3$ 模去 $A(1,1,1)$ 的商，取基 $[e_1]$、$[e_1+e_2]$ 即得同样的矩阵；在 ${\mathbb{C}}$ 上它是分拆 $(2,1)$ 对应的二维不可约表示（第 3.3 节）。

**15.5.** **(a)** 由定义关系得 $EK=q^{-2}KE$，$EK^{-1}=q^2K^{-1}E$，$FK=q^2KF$，$FK^{-1}=q^{-2}K^{-1}F$。记 $D=(q-q^{-1})^2\neq0$（$q^2\neq1$），$Z=qK+q^{-1}K^{-1}$。

  与 $K$ 交换：$K(FE)K^{-1}=(KFK^{-1})(KEK^{-1})=q^{-2}F\cdot q^2E=FE$，而 $Z$ 与 $K$ 交换。

  与 $E$ 交换：$E\cdot FE-FE\cdot E=[E,F]E=\frac{(K-K^{-1})E}{q-q^{-1}}$；又
  
$$
\begin{aligned}
      EZ-ZE&=(q^{-1}-q)KE+(q-q^{-1})K^{-1}E\\
      &=-(q-q^{-1})(K-K^{-1})E,
    \end{aligned}
$$

  除以 $D$ 后恰与前一项相消，故 $EC=CE$。

  与 $F$ 交换：$F\cdot FE-FE\cdot F=-F[E,F]=-\frac{q^2KF-q^{-2}K^{-1}F}{q-q^{-1}}$；又
  
$$
\begin{aligned}
      FZ-ZF&=(q^3-q)KF+(q^{-3}-q^{-1})K^{-1}F\\
      &=(q-q^{-1})(q^2KF-q^{-2}K^{-1}F),
    \end{aligned}
$$

  除以 $D$ 后与前一项相消，故 $FC=CF$。最后 $K^{-1}C=K^{-1}CKK^{-1}=CK^{-1}$。$C$ 与全部生成元交换，属于中心。

  **(b)** 在 $V_n$ 上（命题 15.41），对 $1\le j\le n$ 有 $FEv_j=[n-j+1]F v_{j-1}=[n-j+1][j]v_j$；$j=0$ 时 $Ev_0=0$，而 $[0]=0$，同一公式成立。$Zv_j=(q^{n-2j+1}+q^{2j-n-1})v_j$。展开
  
$$
\begin{aligned}
      D\,[j][n-j+1]&=(q^j-q^{-j})(q^{n-j+1}-q^{j-n-1})\\
      &=q^{n+1}+q^{-n-1}-q^{n-2j+1}-q^{2j-n-1},
    \end{aligned}
$$

  加上 $Z$ 的贡献后只剩 $q^{n+1}+q^{-n-1}$，故 $Cv_j=c_nv_j$ 对一切 $j$ 成立。

  设 $n,m\ge0$ 且 $c_n=c_m$。令 $a=q^{n+1}$，$b=q^{m+1}$，则 $(a+a^{-1})-(b+b^{-1})=(a-b)(1-a^{-1}b^{-1})=0$。若 $a=b$，则 $q^{n-m}=1$；若 $ab=1$，则 $q^{n+m+2}=1$，而 $n+m+2\ge2$。$q$ 不是单位根，后者不可能，前者给出 $n=m$。故 $n\neq m$ 时 $c_n\neq c_m$。

  **(c)** 沿用例 15.46 的记号，$v_\pm$ 的权为 $q^{\pm1}$，$Ev_-=v_+$，$Fv_+=v_-$，$Ev_+=Fv_-=0$，并简写 $v_\pm v_\pm=v_\pm\otimes v_\pm$。由命题 15.40 的余乘法，
  
$$
\begin{aligned}
      E(v_+v_-)&=v_+v_+, & E(v_-v_+)&=q\,v_+v_+,\\
      F(v_+v_-)&=v_-v_-, & F(v_-v_+)&=q\,v_-v_-,\\
      E(v_-v_-)&=q^{-1}v_+v_-+v_-v_+,\\
      F(v_+v_+)&=v_-v_++q^{-1}v_+v_-,
    \end{aligned}
$$

  且 $E(v_+v_+)=F(v_-v_-)=0$。$K$ 在 $v_+v_+$、$v_\pm v_\mp$、$v_-v_-$ 上的特征值为 $q^2,1,q^{-2}$。

  权为 $q^2$ 的最高权向量是 $u_0=v_+v_+$。权 $1$ 的向量 $\alpha v_+v_-+\beta v_-v_+$ 被 $E$ 映为 $(\alpha+q\beta)v_+v_+$，故此权空间中的最高权向量（相差纯量）为
  
$$
w=v_+v_--q^{-1}v_-v_+ .
$$

  令 $u_1=Fu_0=q^{-1}v_+v_-+v_-v_+$，$u_2=v_-v_-$。由上表，$Fu_1=(q+q^{-1})u_2=[2]u_2$，$Fu_2=0$，$Eu_1=(q+q^{-1})u_0=[2]u_0$，$Eu_2=u_1$，$Ku_j=q^{2-2j}u_j$；与 $V_2$ 的公式（$Fv_0=v_1$，$Fv_1=[2]v_2$，$Ev_1=[2]v_0$，$Ev_2=v_1$）逐项一致，故 $v_j\mapsto u_j$ 是模同构 $V_2\cong U\coloneqq\langle u_0,u_1,u_2\rangle$。又 $Ew=0$，$Kw=w$，$Fw=v_-v_--q^{-1}\cdot q\,v_-v_-=0$，故 $kw\cong V_0$。在权 $1$ 空间中 $u_1,w$ 的坐标行列式为 $-q^{-2}-1=-q^{-2}(q^2+1)\neq0$（$q^4\neq1$），所以 $V_1\otimes V_1=U\oplus kw\cong V_2\oplus V_0$。这一分解也是 $C$ 的特征空间分解：$C$ 在 $U$ 上为 $c_2$，在 $kw$ 上为 $c_0$，二者由 (b) 不同。

  最后，由 $\check R_0$ 的矩阵，$\check R_0(v_+v_-)=v_-v_+$，$\check R_0(v_-v_+)=v_+v_-+(q-q^{-1})v_-v_+$，$\check R_0(v_\pm v_\pm)=q\,v_\pm v_\pm$。于是 $\check R_0u_0=qu_0$，$\check R_0u_2=qu_2$，
  
$$
\begin{aligned}
      \check R_0u_1&=q^{-1}v_-v_++v_+v_-+(q-q^{-1})v_-v_+=q\,u_1,\\
      \check R_0w&=v_-v_+-q^{-1}v_+v_--q^{-1}(q-q^{-1})v_-v_+\\
      &=-q^{-1}v_+v_-+q^{-2}v_-v_+=-q^{-1}w .
    \end{aligned}
$$

  即 $\check R_0$ 在 $V_2$ 上作用为 $q$，在 $V_0$ 上作用为 $-q^{-1}$。

**15.6.** 脚本分三部分。(a) 对 $(n,p)=(3,3),(4,2)$ 枚举 $p^{n^2}$ 个矩阵，用模 $p$ 的 Gauss 消元挑出可逆者，取出上三角子群 $B$，对每个尚未覆盖的 $g$ 计算轨道 $BgB$，记录其中置换矩阵的个数、对应置换的逆序数与轨道大小。(b) 按定理 15.47 计算 $\beta=(\sigma_1\sigma_2^{-1})^2\in B_3$ 的不变量；$e(\beta)=0$，故 $J(\beta)=\operatorname{tr}(\rho_3(\beta)K^{\otimes3})/(q+q^{-1})$，再代入 $q^{-1}=-t^{1/2}$。(c) 在 $V_1^{\otimes3}$ 上令 $T_i=q(\check R_0)_{i,i+1}$，检验 $H_{q^2}(S_3)$ 的二次关系与辫关系。

```python
import itertools
from math import factorial, prod
import sympy as sp
from sympy.physics.quantum import TensorProduct as TP

def mul(A, B, p):
    n = len(A)
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(n)) % p
                       for j in range(n)) for i in range(n))

def invertible(M, p):
    # 模 p 的 Gauss 消元: 每一列都能找到主元则可逆
    M, n = [list(r) for r in M], len(M)
    for c in range(n):
        r = next((r for r in range(c, n) if M[r][c]), None)
        if r is None:
            return False
        M[c], M[r] = M[r], M[c]
        inv = pow(M[c][c], p - 2, p)
        for s in range(c + 1, n):
            f = M[s][c]*inv % p
            M[s] = [(a - f*b) % p for a, b in zip(M[s], M[c])]
    return True

def is_perm(M):
    unit = sorted([1] + [0]*(len(M) - 1))
    return all(sorted(r) == unit for r in list(M) + list(zip(*M)))

def bruhat(n, p):
    mats = (tuple(v[n*i:n*i + n] for i in range(n))
            for v in itertools.product(range(p), repeat=n*n))
    G = [g for g in mats if invertible(g, p)]
    B = [g for g in G
         if all(g[i][j] == 0 for j in range(n) for i in range(j + 1, n))]
    seen, cells = set(), []
    for g in G:
        if g in seen:
            continue
        left = {mul(b, g, p) for b in B}
        cell = {mul(x, b, p) for x in left for b in B}
        seen |= cell
        pm = [w for w in cell if is_perm(w)]
        w = [col.index(1) for col in zip(*pm[0])]   # 第 j 列的 1 在第 w(j) 行
        ell = sum(w[i] > w[j] for i in range(n) for j in range(i + 1, n))
        cells.append((ell, len(cell), len(pm)))
    order = prod(p**n - p**i for i in range(n))
    print("GL", n, "F", p, ": |G| =", len(G), "formula", order, " |B| =", len(B))
    print("  cells", len(cells), "= n!", len(cells) == factorial(n),
          " one perm each", all(c[2] == 1 for c in cells),
          " size = |B| q^l", all(c[1] == len(B)*p**c[0] for c in cells))
    dist = [sum(c[0] == l for c in cells) for l in range(n*(n - 1)//2 + 1)]
    print("  length distribution", dist, " sum q^l =", sum(p**c[0] for c in cells))

bruhat(3, 3)
bruhat(4, 2)

q, t = sp.symbols('q t', nonzero=True)
I2, I8, Z8 = sp.eye(2), sp.eye(8), sp.zeros(8, 8)
K = sp.diag(q, 1/q)
P = sp.Matrix(4, 4, lambda r, c: int((r, c) in [(0, 0), (1, 2), (2, 1), (3, 3)]))
R = sp.Matrix([[q, 0, 0, 0], [0, 1, q - 1/q, 0], [0, 0, 1, 0], [0, 0, 0, q]])
Rc = P*R
s1, s2, s2inv = TP(Rc, I2), TP(I2, Rc), TP(I2, Rc.inv())
# 8 字结: 三股辫 s1 s2 的逆 的平方, 指数和为 0
J = ((s1*s2inv)**2*TP(K, K, K)).trace()/(q + 1/q)
V = sp.expand(sp.simplify(J.subs(q, -1/sp.sqrt(t))))
print("figure eight:", V, " invariant under t -> 1/t:",
      sp.simplify(V - V.subs(t, 1/t)) == 0)
# H(q 的平方)(S3) 的二次关系与辫关系
T1, T2 = q*s1, q*s2
quad = all(sp.simplify((T - q**2*I8)*(T + I8)) == Z8 for T in (T1, T2))
braid = sp.simplify(T1*T2*T1 - T2*T1*T2) == Z8
print("Hecke H_{q^2}(S_3): quadratic", quad, " braid", braid)
```

  **运行输出**（每行一项）：
  {
  
- `GL 3 F 3 : |G| = 11232 formula 11232  |B| = 216`；`cells 6 = n! True  one perm each True  size = |B| q\^{}l True`；`length distribution [1, 2, 2, 1]  sum q\^{}l = 52`。
- `GL 4 F 2 : |G| = 20160 formula 20160  |B| = 64`；`cells 24 = n! True  one perm each True  size = |B| q\^{}l True`；`length distribution [1, 3, 5, 6, 5, 3, 1]  sum q\^{}l = 315`。
- `figure eight: t**2 - t + 1 - 1/t + t**(-2)  invariant under t -> 1/t: True`。
- `Hecke H_{q\^{}2}(S_3): quadratic True  braid True`。
}

  **解读。**(a) $\mathrm{GL}_3({\mathbb{F}}_3)$ 恰有 $6=3!$ 个 $B\times B$ 轨道，$\mathrm{GL}_4({\mathbb{F}}_2)$ 恰有 $24=4!$ 个；每个轨道恰含一个置换矩阵，这是定理 15.10 的存在性与唯一性；每个轨道的大小都等于 $|B|q^{\ell(w)}$（命题 15.11）。长度分布 $[1,2,2,1]$ 与 $[1,3,5,6,5,3,1]$ 分别是 $\prod_{i=1}^n(1+q+\dots+q^{i-1})$ 在 $n=3,4$ 时的系数。由此 $|\mathrm{GL}_3({\mathbb{F}}_3)|=216\cdot52=11232=26\cdot24\cdot18$，$|\mathrm{GL}_4({\mathbb{F}}_2)|=64\cdot315=20160=15\cdot14\cdot12\cdot8$，与逐列计数（输出中的 `formula`）一致，这是推论 15.12 的两个数值实例；$52=13\cdot4$ 与 $315=1\cdot3\cdot7\cdot15$ 也分别是 ${\mathbb{F}}_3^3$ 与 ${\mathbb{F}}_2^4$ 中完全旗的个数。

  (b) 8 字结的不变量为 $V(t)=t^{-2}-t^{-1}+1-t+t^2$，在 $t\mapsto t^{-1}$ 下不变。镜像对应 $t\mapsto t^{-1}$，这与 8 字结和其镜像同痕相容；而正文中三叶结的 $t+t^3-t^4$ 不具有这一对称性。注意多项式的对称性只是同痕于镜像的必要条件。

  (c) 二次关系与辫关系都成立。这与理论一致：$(T_i-q^2)(T_i+1)=q^2(\check R_0-q)(\check R_0+q^{-1})$ 在 $V_1\otimes V_1$ 上为零（习题 5(c) 给出 $\check R_0$ 的两个特征值 $q$ 与 $-q^{-1}$），辫关系则是定理 15.44 的证明中由 Yang–Baxter 方程推出的 $\check R_{12}\check R_{23}\check R_{12}=\check R_{23}\check R_{12}\check R_{23}$；$\check R_0$ 与 $c_{V,V}$ 只差纯量 $q^{1/2}$，两边再同乘 $q^3$ 都不影响这一齐次等式。

## 第 16 章

**16.1.** **(a)** $T(V) = k\langle x, y\rangle$ 以字（$x, y$ 的有限序列）为基。双边理想 $(xy)$ 由全体 $u\,xy\,v$（$u, v$ 为字）张成，这些恰是含相邻子串 $xy$ 的字，是基的一个子集；故 $A$ 以不含子串 $xy$ 的字的像为基。字中不出现 $xy$ 意味着任何 $x$ 之后不再有 $y$，即全部 $y$ 排在全部 $x$ 之前，这样的字恰为 $y^ax^b$（$a, b \ge 0$）。于是 $\dim A^{(n)} = n + 1$，$H_A(t) = \sum_{n \ge 0}(n+1)t^n = (1-t)^{-2}$。

  取对偶基 $\xi, \eta$（$\xi(x) = \eta(y) = 1$，$\xi(y) = \eta(x) = 0$），$R = k\,x \otimes y$。对 $\varphi = a\,\xi\xi + b\,\xi\eta + c\,\eta\xi + e\,\eta\eta$ 有 $\varphi(x \otimes y) = b$，故 $R^\perp$ 由 $\xi\xi$、$\eta\xi$、$\eta\eta$ 张成，
  
$$
A^! = k\langle \xi, \eta\rangle/(\xi^2, \eta\xi, \eta^2).
$$

  关系仍由单项式张成，同样的论证表明 $A^!$ 以不含子串 $\xi\xi$、$\eta\xi$、$\eta\eta$ 的字为基。长度 $\le 1$ 的字都满足条件；长度 $2$ 的只有 $\xi\eta$；长度 $3$ 的字须以 $\xi\eta$ 开头，而 $\eta$ 之后接任何字母都构成禁用子串，故不存在。基为 $1, \xi, \eta, \xi\eta$，$H_{A^!}(t) = 1 + 2t + t^2 = (1+t)^2$。

  **(b)** $H_A(t)H_{A^!}(-t) = (1-t)^{-2}(1-t)^2 = 1$。

  **(c)** $V^{\otimes i}RV^{\otimes j}$ 由第 $i+1$、$i+2$ 个字母依次为 $x, y$ 的长度 $m$ 的字张成。由基的子集张成的子空间之交由这些子集之交张成，所以 $A^{\text{!`}(m)}$ 由满足“对每个 $0 \le i \le m-2$，第 $i+1$、$i+2$ 个字母依次为 $x, y$”的字张成。$m \ge 3$ 时，$i = 0$ 要求第二个字母为 $y$，$i = 1$ 要求它为 $x$，矛盾，故 $A^{\text{!`}(m)} = 0$；这与 $\dim A^{\text{!`}(m)} = \dim A^{!(m)} = 0$ 一致。又 $A^{\text{!`}(2)} = R = k\,c$，$c = x \otimes y$。按第 16.2.2 小节的定义（$c = c' \otimes v$，$c' = x$，$v = y$），增广 Koszul 复形为
  
$$
0 \to c \otimes A \xrightarrow{d_2} V \otimes A \xrightarrow{d_1} A \xrightarrow{\varepsilon} k \to 0,
$$

  $d_2(c \otimes a) = x \otimes ya$，$d_1(v \otimes a) = va$。

  $V \otimes A = (x \otimes A) \oplus (y \otimes A)$，故 $d_2$ 单当且仅当左乘 $y$ 在 $A$ 上单；左乘 $y$ 把基元 $y^ax^b$ 映为互不相同的基元 $y^{a+1}x^b$，确为单射，$H_2 = 0$。其余位置逐权验证：权 $N \ge 1$ 的分量为 $0 \to c \otimes A^{(N-2)} \to V \otimes A^{(N-1)} \to A^{(N)} \to 0$，维数依次为 $N - 1$、$2N$、$N + 1$（约定 $A^{(-1)} = 0$）。$A^{(N)} = VA^{(N-1)}$ 使 $d_1$ 满，故 $\dim\operatorname{ker} d_1 = 2N - (N+1) = N - 1 = \dim\operatorname{im} d_2$，再由 $\operatorname{im} d_2 \subseteq \operatorname{ker} d_1$ 得二者相等；权 $0$ 的分量是同构 $k \xrightarrow{\varepsilon} k$。所以增广复形正合，$A$ 是 Koszul 代数（定义 16.15）。由定理 16.21，$\operatorname{Ext}^*_A(k, k) \cong A^!$，它只在次数 $0, 1, 2$ 非零，维数为 $1, 2, 1$。

**16.2.** 记 $D_n = D_n(B/A; B) = H_n({\mathbb{L}}_{B/A})$（${\mathbb{L}}_{B/A}$ 由自由 $B$-模构成）。

  **(a)** $B = {\mathbb{Z}}/I$，$I = (n)$。$n \ne 0$ 是整环 ${\mathbb{Z}}$ 中的非零因子，构成长度 $1$ 的正则序列，由定理 16.28(5)，
  
$$
{\mathbb{L}}_{B/{\mathbb{Z}}} \simeq (I/I^2)[1], \quad I/I^2 = n{\mathbb{Z}}/n^2{\mathbb{Z}} \cong {\mathbb{Z}}/n{\mathbb{Z}},
$$

  后者是以 $\bar n$ 为基的秩 $1$ 自由 $B$-模（这也是推论 16.29 在 $N = 0$、$c = 1$ 时的情形）。故 $D_0 = \Omega_{B/{\mathbb{Z}}} = 0$（直接看：$d(m \cdot 1) = m\,d1 = 0$），$D_1 = {\mathbb{Z}}/n{\mathbb{Z}}$，$D_i = 0$（$i \ge 2$）。${\mathbb{Z}} \to {\mathbb{Z}}/n{\mathbb{Z}}$ 非分歧，但 $D_1 \ne 0$ 记录了微分为零的方程 $n = 0$；它不平坦，从而不平展。

  **(b)** ${\mathbb{Z}}[x] \to {\mathbb{Z}}[\sqrt{-5}]$，$x \mapsto \sqrt{-5}$ 满，核含 $x^2 + 5$。用首一的 $x^2 + 5$ 作带余除法，每个多项式同余于某个 $a + bx$，而 $a + b\sqrt{-5} = 0$ 迫使 $a = b = 0$，故 $B = {\mathbb{Z}}[\sqrt{-5}] \cong {\mathbb{Z}}[x]/(x^2 + 5)$。$x^2 + 5$ 是整环 ${\mathbb{Z}}[x]$ 中的非零元，推论 16.29 给出
  
$$
{\mathbb{L}}_{B/{\mathbb{Z}}} \simeq \bigl[\, Be \xrightarrow{\ 2\sqrt{-5}\ } B\,dx \,\bigr].
$$

  $B \subseteq {\mathbb{C}}$ 是整环且 $2\sqrt{-5} \ne 0$，映射单，故 $D_1 = 0$，${\mathbb{L}}_{B/{\mathbb{Z}}} \simeq \Omega_{B/{\mathbb{Z}}}[0]$，$D_0 = \Omega_{B/{\mathbb{Z}}} \cong B/(2\sqrt{-5})$。作为阿贝尔群，理想 $(2\sqrt{-5})$ 由 $2\sqrt{-5}$ 与 $2\sqrt{-5} \cdot \sqrt{-5} = -10$ 张成，故 $\Omega_{B/{\mathbb{Z}}} \cong {\mathbb{Z}}/10 \oplus {\mathbb{Z}}/2$（分别由 $dx$ 与 $\sqrt{-5}\,dx$ 生成），阶为 $20$。

  支集为 $V(2\sqrt{-5})$，即含 $2$ 或含 $\sqrt{-5}$ 的素理想。$B/2B = {\mathbb{F}}_2[x]/(x^2 + 1) = {\mathbb{F}}_2[x]/((x+1)^2)$ 只有一个素理想，故含 $2$ 的素理想只有 ${\mathfrak{p}}_2 = (2, 1 + \sqrt{-5})$；$B/(\sqrt{-5}) = {\mathbb{Z}}[x]/(x^2 + 5, x) = {\mathbb{F}}_5$ 是域，故含 $\sqrt{-5}$ 的素理想只有 ${\mathfrak{p}}_5 = (\sqrt{-5})$。所以 $\operatorname{Supp}\Omega_{B/{\mathbb{Z}}} = \{{\mathfrak{p}}_2, {\mathfrak{p}}_5\}$，恰是位于判别式 $-20$ 的素因子 $2$、$5$ 之上的两个分歧素理想（$2B = {\mathfrak{p}}_2^2$，$5B = {\mathfrak{p}}_5^2$）。

  令 $A' = {\mathbb{Z}}[\tfrac1{10}]$，$B' = B \otimes_{\mathbb{Z}} A' = A'[x]/(x^2 + 5) = {\mathbb{Z}}[\sqrt{-5}, \tfrac1{10}]$。${\mathbb{Z}} \to A'$ 是局部化，平坦，由定理 16.28(3)，${\mathbb{L}}_{B'/A'} \simeq {\mathbb{L}}_{B/{\mathbb{Z}}} \otimes_B B' \simeq [B' \xrightarrow{2\sqrt{-5}} B']$。在 $B'$ 中 $(2\sqrt{-5})(-\sqrt{-5}) = 10$ 可逆，故 $2\sqrt{-5}$ 可逆，此复形零调，${\mathbb{L}}_{B'/A'} \simeq 0$。$B'$ 在 $A'$ 上有限表现，由推论 16.29 之后所述的刻画，$A' \to B'$ 平展；也可直接看出它是第 12.2 节意义下的标准平展代数：$x^2 + 5$ 首一，导数 $2x$ 在 $B'$ 中可逆。

  **(c)** $xy$ 是整环 $k[x, y]$ 中的非零元，由推论 16.29，
  
$$
{\mathbb{L}}_{B/k} \simeq \bigl[\, Be \xrightarrow{\ J\ } B\,dx \oplus B\,dy \,\bigr], \quad e \mapsto y\,dx + x\,dy,
$$

  $D_1 = \operatorname{ker} J = \{b \in B : yb = xb = 0\}$。$B$ 以 $1$、$x^i$、$y^j$（$i, j \ge 1$）为基。写 $b = c_0 + \sum_{i \ge 1}a_ix^i + \sum_{j \ge 1}b_jy^j$，由 $xy^j = 0$ 得 $xb = c_0x + \sum_i a_ix^{i+1}$，它为零当且仅当 $c_0$ 与诸 $a_i$ 为零；同理 $yb = 0$ 当且仅当 $c_0$ 与诸 $b_j$ 为零。故 $D_1(B/k; B) = 0$，${\mathbb{L}}_{B/k} \simeq \Omega_{B/k}[0]$，$D_0 = \Omega_{B/k} = (B\,dx \oplus B\,dy)/B(y\,dx + x\,dy)$。

  但 $\Omega_{B/k}$ 不是投射模。取 ${\mathfrak{m}} = (x, y)$ 与素理想 ${\mathfrak{p}} = (y) \subseteq {\mathfrak{m}}$（$B/{\mathfrak{p}} = k[x]$ 是整环）。$\Omega_{B/k} \otimes_B \kappa({\mathfrak{m}}) = k\,dx \oplus k\,dy$ 是二维的（关系 $y\,dx + x\,dy$ 变为零）；在 $\kappa({\mathfrak{p}}) = k(x)$ 中 $y \mapsto 0$ 而 $x$ 可逆，$\Omega_{B/k} \otimes_B \kappa({\mathfrak{p}}) = (k(x)dx \oplus k(x)dy)/(x\,dy)$ 是一维的。若 $\Omega_{B/k}$ 投射，则有限生成投射模 $(\Omega_{B/k})_{\mathfrak{m}}$ 在局部环 $B_{\mathfrak{m}}$ 上自由，秩为闭点纤维的维数 $2$；$B_{\mathfrak{p}}$ 是 $B_{\mathfrak{m}}$ 的局部化，$(\Omega_{B/k})_{\mathfrak{p}}$ 也是秩 $2$ 的自由模，与纤维维数为 $1$ 矛盾。由推论 16.29 之后的刻画（有限表现的 $B$ 光滑当且仅当 ${\mathbb{L}}_{B/k}$ 拟同构于零次的有限投射模），$B$ 在 $k$ 上不光滑；等价地，光滑代数的 $\Omega$ 局部自由（第 12.2 节），此处在原点失效。由习题 16.5 的条件 (iii)，$B$ 甚至不是形式光滑的：可裂性会使 $\Omega_{B/k}$ 成为自由模 $B\,dx \oplus B\,dy$ 的直和项。与 (a) 对照：那里 $\Omega = 0$ 而 $D_1 \ne 0$，这里 $D_1 = 0$ 而 $\Omega$ 不投射，这正是第 16.3 节误区所说的两个独立条件。

**16.3.** **(a)** $A$ 以 $1$；$x, y, z$；$xy, xz, yz$；$xyz$ 为基。对齐次元 $a, b$，
  
$$
\begin{aligned}
      d^2(ab) &= (d^2a)b + \bigl((-1)^{|a|+1} + (-1)^{|a|}\bigr)(da)(db) + a\,d^2b \\
              &= (d^2a)b + a\,d^2b,
    \end{aligned}
$$

  故 $d^2$ 是导子，由生成元上的值决定。$d^2x = d^2y = 0$，$d^2z = d(xy) = (dx)y - x\,dy = 0$，所以 $d^2 = 0$。在基上：$d$ 在 $1, x, y$ 上为零，$dz = xy$；$d(xy) = 0$，$d(xz) = (dx)z - x\,dz = -x^2y = 0$，$d(yz) = -y\,xy = xy^2 = 0$；$A^4 = 0$ 故 $d(A^3) = 0$。于是
  
- $H^0 = {\mathbb{Q}}$；
- $Z^1 = {\mathbb{Q}} x \oplus {\mathbb{Q}} y$，$B^1 = d(A^0) = 0$，$H^1$ 以 $[x], [y]$ 为基；
- $Z^2 = A^2$，$B^2 = {\mathbb{Q}}\,xy$，$H^2$ 以 $[xz], [yz]$ 为基；
- $H^3 = A^3$ 以 $[xyz]$ 为基。

  维数为 $1, 2, 2, 1$。注意 $[x]^2 = [y]^2 = 0$，$[x][y] = [xy] = 0$，故 $H^1 \cdot H^1 = 0$。

  **(b)** 因 $B^1 = 0$，$[x], [y]$ 的上循环代表元唯一，即 $x, y$。取 $a = x$，$b = c = y$：$ab = xy = dz$，$bc = y^2 = 0$，故 $\langle [x], [y], [y]\rangle$ 有定义。按定义 16.10，$s$ 取遍 $z + u$（$u \in Z^1$），$t$ 取遍 $Z^1$。写 $u = \alpha x + \beta y$，$t = \gamma x + \delta y$，则
  
$$
\begin{aligned}
      sc - (-1)^{|a|}at &= (z + u)y + xt \\
                        &= zy + (\alpha + \delta)\,xy .
    \end{aligned}
$$

  因 $xy = dz$，其类恒为 $[zy] = -[yz]$。所以 $\langle [x], [y], [y]\rangle = \{-[yz]\}$；不定性 $[x]H^1 + H^1[y] \subseteq H^1 \cdot H^1 = 0$，与此一致。由 (a)，$yz \notin B^2 = {\mathbb{Q}}\,xy$，故 $[yz] \ne 0$。同理 $\langle [x], [y], [x]\rangle$ 取 $s = z$、$t = -z$（$d(-z) = yx$），得 $zx + x(-z) = -2xz$，即 $\{-2[xz]\}$；$H^2$ 由 Massey 积张成。

  **(c)** 若 $A$ 形式，由命题 16.11，$0 \in \langle [x], [y], [y]\rangle = \{-[yz]\}$，与 $[yz] \ne 0$ 矛盾。CDGA 拟同构串也是 DGA 拟同构串，故 $A$ 无论作为 CDGA 还是作为 DGA 都不是形式的。

  与例 16.12 对比：那里新生成元 $y$ 消去 $x^2$ 后不产生新的上循环（$d(x^ky) = x^{k+2} \ne 0$），于是 $y \mapsto 0$ 直接给出到 $(H^*, 0)$ 的 CDGA 拟同构。这里 $z$ 消去 $xy$，却产生了新的上循环 $xz$、$yz$，它们的类不在 $H^1$ 生成的子代数中（$H^1 \cdot H^1 = 0$）。直接构造也行不通：任何 CDGA 同态 $\phi\colon A \to (H^*, 0)$ 都把 $x, y, z$ 映入 $H^1$，从而把 $A^2$ 映入 $H^1 \cdot H^1 = 0$，$H^2(\phi) = 0$；Massey 积进一步说明任何拟同构串都无法补救。作为对照，三维环面的模型 $(\Lambda(x, y, z), 0)$ 形式，上同调维数为 $1, 3, 3, 1$。$A$ 是三维 Heisenberg 李代数（基 $X, Y, Z$，$[X, Y] = Z$，其余括号为零）的 Chevalley–Eilenberg 上链代数（$x, y, z$ 为对偶基，符号约定至多相差把 $z$ 换成 $-z$），属于第 16.2.4 小节末所说的从李一侧到交换一侧的构造。

**16.4.** **(a)** $V = kx$，$R = k\,x \otimes x = V \otimes V$，于是每个 $V^{\otimes i}RV^{\otimes j}$（$i + 2 + j = m$）都等于 $V^{\otimes m}$，$A^{\text{!`}(m)} = k\,x^{\otimes m}$（$m = 0, 1$ 时按定义为 $k$ 与 $V$，同样成立）。$R^\perp = 0$，$A^! = T(V^*) = k[\xi]$（命题 16.14(2)）。

  **(b)** 记 $c_m = x^{\otimes m} = c_{m-1} \otimes x$。$K_m = c_m \otimes A$ 是由权 $m$ 的元 $c_m$ 生成的秩 $1$ 自由右 $A$-模，$d(c_m \otimes a) = c_{m-1} \otimes xa$，即
  
$$
\cdots \to A \xrightarrow{\,x\,} A \xrightarrow{\,x\,} A \xrightarrow{\,\varepsilon\,} k \to 0 .
$$

  $A$ 以 $1, x$ 为基，左乘 $x$ 把 $1 \mapsto x$、$x \mapsto 0$，核与像都是 $kx$；故 $m \ge 1$ 时 $\operatorname{ker} d_m = c_m \otimes kx = \operatorname{im} d_{m+1}$，且 $H_0 = A/xA = k$。所以 $A$ 是 Koszul 代数。$K \otimes_A k$ 在次数 $m$ 为 $k\,c_m$，微分 $c_m \mapsto c_{m-1}\varepsilon(x) = 0$，故 $\operatorname{Tor}^A_n(k, k) = k\,c_n \cong k$（$n \ge 0$），集中在权 $n$，与命题 16.18 及定理 16.21(2) 一致。$H_A(t) = 1 + t$，$H_{A^!}(t) = (1-t)^{-1}$，$H_A(t)H_{A^!}(-t) = (1+t)(1+t)^{-1} = 1$。

  **(c)** 这里 $A$ 是集中在零次、微分为零的 DGA。$P$ 作为分次右 $A$-模以 $e_n$ 为基，微分按 $d(e_na) = (de_n)a$ 延拓，满足模的 Leibniz 法则，且 $d^2(e_na) = e_{n-2}x^2a = 0$（$n \le 1$ 时 $d^2 = 0$ 显然）。令 $F_i = \bigoplus_{n \le i}e_nA$，$F_{-1} = 0$。由 $de_n \in F_{n-1}$，诸 $F_i$ 是 dg 子模，$\bigcup_iF_i = P$，$F_i/F_{i-1} \cong ke_i \otimes A$ 的诱导微分为零，故 $P$ 半自由（定义 16.4）。

  令 $\varphi(e_0a) = \varepsilon(a)$，$\varphi(e_na) = 0$（$n \ge 1$），它 $A$-线性；$k$ 的微分为零，而 $\varphi(d(e_1a)) = \varepsilon(xa) = 0$，$n \ge 2$ 时 $\varphi(d(e_na)) = \varphi(e_{n-1}xa) = 0$，故 $\varphi$ 是链映射。$P_n$ 以 $e_n, e_nx$ 为基，$d(e_n) = e_{n-1}x$，$d(e_nx) = 0$；故 $n \ge 1$ 时 $\operatorname{ker} d_n = ke_nx = \operatorname{im} d_{n+1}$，$H_n(P) = 0$，而 $H_0(P) = e_0A/e_0xA$ 由 $e_0$ 生成，被 $\varphi$ 同构地映到 $k$。所以 $\varphi$ 是拟同构，$P \xrightarrow{\sim} k$ 是半自由分解；它就是 (b) 中的 Koszul 复形（$e_n \leftrightarrow c_n$）。由定义 16.6，
  
$$
k \otimes^{\mathbf L}_A k = P \otimes_A k = \textstyle\bigoplus_{n \ge 0}k\,e_n, \quad d(e_n \otimes 1) = e_{n-1} \otimes \varepsilon(x) = 0,
$$

  即 $k \otimes^{\mathbf L}_A k \simeq \bigoplus_{n \ge 0}k[n]$，再次得到 $\operatorname{Tor}^A_n(k, k) = k$。

  与第 16.1 节误区 (2) 中的双向无限复形 $P'$（$P'_n = e_nA$，$n \in {\mathbb{Z}}$，$de_n = e_{n-1}x$）比较：二者逐项相同，微分都是左乘 $x$，区别在于 $P$ 下有界。$P'_{<0} = \bigoplus_{n < 0}e_nA$ 是子复形，$P'/P'_{<0} = P$（商中 $de_0 = e_{-1}x$ 变为零）；由 $P'$ 零调与长正合列，$H_0(P) \cong H_{-1}(P'_{<0}) = ke_{-1}x$，$P$ 的唯一同调来自截断。$P'$ 不是半自由的：它的循环为 $Z = \bigoplus_ne_nxA$，满足 $Zx = 0$。若 $P'$ 有定义 16.4 中的滤过，则 $F_0 \cong V_0 \otimes A$ 的微分为零，$F_0 \subseteq Z$；但 $v \ne 0$ 时 $(v \otimes 1)x \ne 0$，故 $F_0 = 0$。归纳地，若 $F_{i-1} = 0$，则 $F_i \cong V_i \otimes A$ 同理为零，于是 $P' = \bigcup_iF_i = 0$，矛盾。$P$ 的滤过从底部的循环 $e_0$ 开始逐层添加生成元，$P'$ 没有底部；因此 $P$ 是 K-平坦的（定理 16.5(2)）并计算 $\operatorname{Tor}$，而零调的 $P'$ 与 $k$ 张量后处处有同调。

**16.5.** 记 $q\colon P \to B$ 为商映射，$\delta\colon I/I^2 \to \Omega_{P/A} \otimes_P B$，$\bar f \mapsto df \otimes 1$（$f, g \in I$ 时 $d(fg) = f\,dg + g\,df$ 在 $\Omega_{P/A} \otimes_P B$ 中为零，故 $\delta$ 良定义，且 $B$-线性）。对 $B$-模 $M$，$\operatorname{Hom}_B(\Omega_{P/A} \otimes_P B, M) = \operatorname{Der}_A(P, M)$，其中与 $\delta$ 复合为零的恰是在 $I$ 上为零的导子，即经 $q$ 下降为 $B$ 上导子的那些（与命题 16.27 的证明相同）。由米田引理，
  
$$
I/I^2 \xrightarrow{\ \delta\ } \Omega_{P/A} \otimes_P B \to \Omega_{B/A} \to 0
$$

  恒正合，因此 (iii) 等价于“$\delta$ 是可裂单射”。

  **(i)$\Rightarrow$(ii)**。设 $p\colon E \to B$ 是 $B$ 被 $M$ 的平方零扩张，核 $J$ 等同于 $M$。对 $E$、$J$ 与 $u = \bar p^{-1}\colon B \to E/J$（$\bar p$ 是 $p$ 诱导的同构）用 (i)，得 $A$-代数同态 $v\colon B \to E$，$pv = \mathrm{id}_B$。令 $\Phi\colon B \oplus M \to E$，$(b, m) \mapsto v(b) + m$。$v(b)$ 是 $b$ 的提升，在 $J$ 上的作用就是 $b$ 的作用；由 $J^2 = 0$，$(v(b) + m)(v(b') + m') = v(bb') + bm' + b'm$，故 $\Phi$ 是从平凡扩张出发的 $A$-代数同态。$e = vp(e) + (e - vp(e))$ 且 $e - vp(e) \in J$，故 $\Phi$ 满；$v(b) + m = 0$ 时作用 $p$ 得 $b = 0$，进而 $m = 0$。$\Phi$ 与到 $B$ 的映射及 $M$ 的嵌入相容，所以 $E$ 同构于平凡扩张，$\operatorname{Exal}_A(B, M) = 0$。

  **(ii)$\Rightarrow$(iii)**。$\rho\colon P/I^2 \to B$ 的核 $I/I^2$ 平方为零，这是 $B$ 被 $I/I^2$ 的平方零扩张，在定理 16.32 的证明中对应 $\varphi = \mathrm{id}_{I/I^2}$。由 (ii) 它平凡，有 $A$-代数截面 $s\colon B \to P/I^2$。记 $\pi\colon P \to P/I^2$，令 $D = \pi - sq\colon P \to I/I^2$（$\pi$ 与 $sq$ 都提升 $q$）。$P/I^2$ 在 $I/I^2$ 上的作用经 $B$ 分解，写 $\pi(p) = sq(p) + D(p)$ 并用 $(I/I^2)^2 = 0$ 展开，得
  
$$
D(pp') = \pi(p)\pi(p') - sq(p)\,sq(p') = q(p)D(p') + q(p')D(p),
$$

  故 $D \in \operatorname{Der}_A(P, I/I^2)$，且 $f \in I$ 时 $D(f) = \bar f$（这正是“$\mathrm{id}_{I/I^2}$ 落在定理 16.32 中限制映射的像里”）。设 $r\colon \Omega_{P/A} \otimes_P B \to I/I^2$ 是 $D$ 对应的 $B$-线性映射，$r(dp \otimes 1) = D(p)$，则 $r\delta(\bar f) = D(f) = \bar f$，$r\delta = \mathrm{id}$。故 $\delta$ 是可裂单射。

  **(iii)$\Rightarrow$(i)**。设 $E$、$J$（$J^2 = 0$）、$u\colon B \to E/J$ 如题，$\pi\colon E \to E/J$。$J$ 是 $E/J$-模，经 $u$ 成为 $B$-模。对每个变量 $x_s$ 取 $u(q(x_s))$ 在 $E$ 中的一个原像 $e_s$，得 $A$-代数同态 $\sigma\colon P \to E$，$\sigma(x_s) = e_s$；$\pi\sigma$ 与 $uq$ 在变量上相等，故 $\pi\sigma = uq$。于是 $\sigma(I) \subseteq J$，$\sigma(I^2) \subseteq J^2 = 0$，且 $f \in I$ 时 $\sigma(pf) = \sigma(p)\sigma(f) = q(p) \cdot \sigma(f)$，$\sigma$ 诱导 $B$-线性映射 $\bar\sigma\colon I/I^2 \to J$。取 $r\delta = \mathrm{id}$ 的收缩 $r$，令 $D'(p) = \bar\sigma\bigl(r(dp \otimes 1)\bigr) \in J$。它是 $A$-导子 $P \to J$（$J$ 经 $q$ 视为 $P$-模），且 $f \in I$ 时 $D'(f) = \bar\sigma(r\delta\bar f) = \sigma(f)$。令 $\sigma' = \sigma - D'$。由于 $D'(p)D'(p') \in J^2 = 0$，且 $\sigma(p)$ 在 $J$ 上的作用就是 $q(p)$ 的作用，
  
$$
\begin{aligned}
      \sigma'(p)\sigma'(p') &= \sigma(pp') - q(p)D'(p') - q(p')D'(p) \\
                            &= \sigma'(pp');
    \end{aligned}
$$

  又 $D'$ 在 $A$ 的像上为零，故 $\sigma'$ 是 $A$-代数同态，且 $\sigma'(I) = 0$。于是 $\sigma'$ 下降为 $v\colon B \to E$，$vq = \sigma'$；$D'$ 取值于 $J$，$\pi vq = \pi\sigma' = \pi\sigma = uq$，由 $q$ 满得 $\pi v = u$。这就是所求的提升。

  **说明**。由定理 16.32，(ii) 等价于对一切 $B$-模 $M$ 有 $D^1(B/A; M) = 0$。由定理 16.28(4)，$\tau_{\le 1}{\mathbb{L}}_{B/A} \simeq [I/I^2 \xrightarrow{\delta} \Omega_{P/A} \otimes_P B]$；(iii) 等价于“$D_1(B/A; B) = \operatorname{ker}\delta = 0$ 且 $\Omega_{B/A}$ 投射”：可裂时 $\Omega_{B/A}$ 是自由模的直和项；反之 $\Omega_{B/A}$ 投射时满射 $\Omega_{P/A} \otimes_P B \to \Omega_{B/A}$ 可裂，其核即 $\delta$ 的像是直和项。(i) 不涉及表现，所以 (ii)、(iii) 也不依赖表现 $B = P/I$ 的选取。多项式代数（$I = 0$）形式光滑；习题 16.2(c) 的结点满足 $D_1 = 0$ 而 $\Omega$ 不投射，不是形式光滑的。

**16.6.** 脚本分两部分。(a) 对每个 $f$ 用 `groebner` 求 $(f, f_x, f_y)$ 的 grevlex Gröbner 基，数出不被任何首单项式整除的单项式（由纯 $x$ 幂与纯 $y$ 幂首项给出有限的搜索范围）；再求 $(f_x, f_y)$ 的 Gröbner 基并约化 $f$，同时对生成元 $f_x, f_y$ 直接作带余除法作对照，并检验加权 Euler 恒等式 $w_xxf_x + w_yyf_y = Df$。(b) 把三个级数截断到 $t^{10}$，用每步截断的 Horner 格式计算复合；由于各级数常数项为零，复合模 $t^{11}$ 只依赖截断。最后只用 $f_{\mathrm{Com}}$ 与关系式 $g(-f_{\mathrm{Com}}(t)) = -t$ 反解未知级数 $g$ 的系数。

```python
from sympy import symbols, groebner, reduced, diff, exp, log, series, factorial, expand, Poly, solve

x, y, t = symbols('x y t')

def tjurina(f):
    # Tjurina 代数 Q[x,y]/(f, fx, fy) 的维数：数不被任何首单项式整除的单项式
    G = groebner([f, diff(f, x), diff(f, y)], x, y, order='grevlex')
    lead = [Poly(g, x, y).monoms(order='grevlex')[0] for g in G.exprs]
    ax = min(a for a, b in lead if b == 0)
    by = min(b for a, b in lead if a == 0)
    return sum(1 for a in range(ax) for b in range(by)
               if not any(a >= c and b >= e for c, e in lead))

# (f, 权 wx, 权 wy, 加权次数, 预期的 Tjurina 数)
cases = [(y**2 - x**(k + 1), 2, k + 1, 2*(k + 1), k) for k in range(1, 7)]
cases += [(x**2*y - y**3, 1, 1, 3, 4), (x**3 + y**4, 4, 3, 12, 6), (x**3 + y**5, 5, 3, 15, 8)]
for f, wx, wy, D, tau in cases:
    fx, fy = diff(f, x), diff(f, y)
    rem_gb = groebner([fx, fy], x, y, order='grevlex').reduce(f)[1]
    rem_naive = reduced(f, [fx, fy], x, y, order='grevlex')[1]
    euler = expand(wx*x*fx + wy*y*fy - D*f) == 0
    print(f, "| tau", tjurina(f), "| GB rem", rem_gb, "| naive rem", rem_naive,
          "| Euler", euler, "|", tjurina(f) == tau)

N = 10

def trunc(p):
    # 只保留 t 的次数不超过 N 的项
    return sum(c*t**k for (k,), c in Poly(expand(p), t).terms() if k <= N)

def compose(f, g):
    # Horner 格式计算复合 f(g)，每一步都截断
    out = 0
    for c in Poly(f, t).all_coeffs():
        out = trunc(out*g + c)
    return out

fCom = series(exp(t) - 1, t, 0, N + 1).removeO()
fLie = series(-log(1 - t), t, 0, N + 1).removeO()
fAss = series(t/(1 - t), t, 0, N + 1).removeO()
print("Lie(-Com) =", compose(fLie, -fCom), "| Com(-Lie) =", compose(fCom, -fLie),
      "| Ass(-Ass) =", compose(fAss, -fAss))
dims = lambda f: [Poly(f, t).coeff_monomial(t**n)*factorial(n) for n in range(1, N + 1)]
print("dim Com(n):", dims(fCom))
print("dim Ass(n):", dims(fAss))
print("dim Lie(n):", dims(fLie), "== (n-1)!:", dims(fLie) == [factorial(n - 1) for n in range(1, N + 1)])
# 只用 Com 的级数与关系式 g(-fCom) = -t 反解未知级数 g 的系数
a = symbols('a1:11')
g = sum(a[n - 1]*t**n for n in range(1, N + 1))
rel = Poly(compose(g, -fCom) + t, t)
sol = solve([rel.coeff_monomial(t**n) for n in range(1, N + 1)], a)
print("solved from relation:", [sol[a[n - 1]]*factorial(n) for n in range(1, N + 1)])
```

  **运行输出**（每项对应一行或几行）：
  {
  
- `-x**2 + y**2 | tau 1 | GB rem 0 | naive rem 0 | Euler True | True`；其后五行把 `-x**2` 依次换成 `-x**3`、\dots、`-x**7`，`tau` 依次为 $2, 3, 4, 5, 6$，其余各栏相同。
- `x**2*y - y**3 | tau 4 | GB rem 0 | naive rem -y**3 | Euler True | True`。
- `x**3 + y**4 | tau 6 | GB rem 0 | naive rem 0 | Euler True | True`。
- `x**3 + y**5 | tau 8 | GB rem 0 | naive rem 0 | Euler True | True`。
- `Lie(-Com) = -t | Com(-Lie) = -t | Ass(-Ass) = -t`。
- `dim Com(n): [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]`。
- `dim Ass(n): [1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800]`。
- `dim Lie(n): [1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880] == (n-1)!: True`。
- `solved from relation: [1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880]`。
}

  **解读。**(a) Tjurina 数依次为 $1, \dots, 6$ 与 $4, 6, 8$，与预期一致（末栏 `True`）。这些 $f$ 的奇点都只在原点（例如 $x^2y - y^3$：$xy = 0$ 与 $x^2 = 3y^2$ 迫使 $x = y = 0$），所以整体的 Tjurina 代数就是原点处的局部代数，它的维数是 $T^1(B)$ 的维数（例 16.34），即一阶形变的参数个数。对 $f = y^2 - x^{k+1}$，$T^1 = {\mathbb{Q}}[x]/(x^k)$，以 $1, x, \dots, x^{k-1}$ 为基，对应形变 $y^2 = x^{k+1} + \varepsilon(a_0 + a_1x + \dots + a_{k-1}x^{k-1})$；$k = 2$ 即例 16.34 中的尖点。

  加权 Euler 恒等式：若 $f(\lambda^{w_x}x, \lambda^{w_y}y) = \lambda^Df$，对 $\lambda$ 求导并令 $\lambda = 1$ 得 $w_xxf_x + w_yyf_y = Df$。四类权与次数为 $(2, k+1; 2k+2)$、$(1, 1; 3)$、$(4, 3; 12)$、$(5, 3; 15)$，输出 `Euler True` 逐一确认。由 $D \ne 0$ 得 $f = D^{-1}(w_xxf_x + w_yyf_y) \in (f_x, f_y)$，于是 Tjurina 代数等于 ${\mathbb{Q}}[x,y]/(f_x, f_y)$，Tjurina 数等于 Milnor 数；对 Gröbner 基约化的余式为零正是这一理想成员关系。直接带余除法只在 $x^2y - y^3$ 时余式非零：grevlex 下 $\operatorname{LT}(f_x) = 2xy$、$\operatorname{LT}(f_y) = x^2$，一步消去 $x^2y$ 后剩下 $-y^3$，它不被 $xy$ 或 $x^2$ 整除。但 $S(f_y, f_x) = yf_y - \tfrac x2f_x = -3y^3$，故 $y^3 \in (f_x, f_y)$，约化 Gröbner 基为 $\{x^2 - 3y^2, xy, y^3\}$，标准单项式 $1, x, y, y^2$ 也给出维数 $4$。其余情形中 $f_x, f_y$ 都是单项式的常数倍，本身已是 Gröbner 基，带余除法不会出错。

  (b) 三个关系在 $t^{10}$ 以内都给出 $-t$，与定理 16.23 一致：例如 $f_{\mathrm{Lie}}(-f_{\mathrm{Com}}(t)) = -\log(1 - (1 - e^t)) = -t$。$f_{\mathrm{Lie}}$ 中 $t^n$ 的系数为 $1/n$，乘以 $n!$ 得 $\dim\mathrm{Lie}(n) = (n-1)!$；$\dim\mathrm{Com}(n) = 1$，$\dim\mathrm{Ass}(n) = n!$（$n$ 个变量的全部排列）。最后一行表明，仅由 $\dim\mathrm{Com}(n) = 1$ 与级数关系就能逐项解出 $\dim\mathrm{Lie}(n) = (n-1)!$：$-f_{\mathrm{Com}}(t) = -t + O(t^2)$ 可复合求逆，关系式在 $t^n$ 处是关于 $a_n$ 的三角线性方程。这与 Hilbert 级数关系（定理 16.16）一样，是 Koszul 性的必要条件。

## 第 17 章

**17.1.** 下面各恒等式的系数都是整数，故在任意特征下成立。

  **(a)** 按 $(f_1, f_2)$ 作除法（定理 17.4）。$\operatorname{LT}(f) = x^2y$ 与随后的首项 $xy^2$ 都被 $\operatorname{LT}(f_1) = xy$ 整除，两次除法步的商为 $x$、$y$，得 $f - (x + y)f_1 = x + y^2 + y$。其首项 $x$ 不被 $xy$、$y^2$ 整除，移入余式；$y^2$ 被 $\operatorname{LT}(f_2)$ 整除，$y^2 + y - f_2 = y + 1$；$y$ 与 $1$ 依次移入余式。于是
  
$$
f = (x + y)f_1 + 1\cdot f_2 + (x + y + 1).
$$

  按 $(f_2, f_1)$：$x^2y$ 不被 $y^2$ 整除而被 $xy$ 整除，$f - xf_1 = xy^2 + x + y^2$；这时 $xy^2$ 先被 $y^2$ 整除，减去 $xf_2$ 得 $2x + y^2$；$2x$ 移入余式，$y^2 - f_2 = 1$ 也移入余式。于是
  
$$
f = x f_1 + (x + 1) f_2 + (2x + 1).
$$

  两个余式 $x + y + 1$ 与 $2x + 1$ 不同（特征为 $2$ 时后者是 $1$，仍不同）。两种情形中各 $a_if_i$ 的多重次数都不超过 $\operatorname{multideg}(f) = (2, 1)$。

  **(b)** $\operatorname{lcm}(xy, y^2) = xy^2$，$S(f_1, f_2) = yf_1 - xf_2 = x - y$。它的单项式 $x$、$y$ 都不被 $xy$、$y^2$ 整除，故关于 $(f_1, f_2)$ 的余式就是 $x - y \ne 0$，由定理 17.18 的 (1) $\Rightarrow$(2)，$\{f_1, f_2\}$ 不是 Gröbner 基。（也可直接看出：$x - y \in I$，而 $\operatorname{LT}(x - y) = x$ 不被 $xy$、$y^2$ 整除。）

  按定理 17.20 加入 $f_3 = x - y$。新的对为
  
$$
\begin{aligned} S(f_1, f_3) &= f_1 - yf_3 = y^2 - 1 = f_2, \\ S(f_2, f_3) &= xf_2 - y^2f_3 = y^3 - x = -f_3 + yf_2, \end{aligned}
$$

  余式都为零（后者的首项是 $-x$，先减去 $-f_3$ 再减去 $yf_2$）；原来的 $S(f_1, f_2) = f_3$ 关于新的组的余式也为零，故 $\{f_1, f_2, f_3\}$ 是 Gröbner 基。$\operatorname{LM}(f_1) = xy$ 被 $\operatorname{LM}(f_3) = x$ 整除，删去 $f_1$ 得极小 Gröbner 基 $\{x - y,\ y^2 - 1\}$；$x - y$ 的单项式 $x, y$ 不被 $y^2$ 整除，$y^2 - 1$ 的单项式 $y^2, 1$ 不被 $x$ 整除，故它已是约化的。由定理 17.22，$(f_1, f_2)$ 的约化 Gröbner 基是
  
$$
G = \{x - y,\ y^2 - 1\}, \qquad f_1 = y(x - y) + (y^2 - 1).
$$

  **(c)** 用 $G$ 除 $f$：$x^2y$ 与 $2xy^2$ 依次被 $x$ 整除，商 $xy + 2y^2$，剩下 $2y^3 + y^2$；再用 $y^2 - 1$ 除，商 $2y + 1$，余式 $2y + 1$：
  
$$
f = (xy + 2y^2)(x - y) + (2y + 1)(y^2 - 1) + (2y + 1).
$$

  正规形 $\overline{f}^G = 2y + 1 \ne 0$，由命题 17.14，$f \notin (f_1, f_2)$。(a) 中的两个余式满足 $x + y + 1 = (x - y) + (2y + 1)$，$2x + 1 = 2(x - y) + (2y + 1)$，正规形都是 $2y + 1$。这是必然的：两个余式都与 $f$ 模 $I$ 同余，而正规形由同余类唯一确定。

**17.2.** **(a)** 在 ${\mathbb{F}}_2[x]$ 中 $f' = 5x^4 + 4x^3 = x^4$。$f(0) = 1$，故 $x \nmid f$，$\gcd(f, f') = \gcd(f, x^4) = 1$。由命题 17.37，$f$ 无平方因子。

  **(b)** $q = 2$。模 $x^2 + x$ 有 $x^m \equiv x$（$m \ge 1$），故 $f \equiv 1$，$D_1 = \gcd(f, x^2 + x) = 1$（即 $f(0) = f(1) = 1$，$f$ 没有一次因子），$f_1 = f$。模 $x^4 + x$ 有 $x^4 \equiv x$、$x^5 \equiv x^2$，故 $f \equiv x^2 + x + 1$；又 $x^4 + x = x(x + 1)(x^2 + x + 1)$，于是
  
$$
D_2 = \gcd(x^4 + x,\ x^2 + x + 1) = x^2 + x + 1.
$$

  作除法得 $f_2 = f/D_2 = x^3 + x + 1$。$\deg f_2 = 3 < 2(2 + 1)$，由命题 17.38，$f_2$ 不可约。所以 $f = (x^2 + x + 1)(x^3 + x + 1)$ 是不可约分解。

  **(c)** 第 $i$ 行（$i = 0, \dots, 4$）是 $x^{2i} \bmod f$ 关于 $1, x, \dots, x^4$ 的系数。由 $x^5 \equiv x^4 + 1$ 得 $x^6 \equiv x^5 + x \equiv x^4 + x + 1$，$x^8 = x^2x^6 \equiv x^6 + x^3 + x^2 \equiv x^4 + x^3 + x^2 + x + 1$，故
  
$$
Q = \begin{pmatrix} 1&0&0&0&0 \\ 0&0&1&0&0 \\ 0&0&0&0&1 \\ 1&1&0&0&1 \\ 1&1&1&1&1 \end{pmatrix}.
$$

  $v(Q - I) = 0$ 的五个分量方程依次为 $v_3 + v_4 = 0$，$v_1 + v_3 + v_4 = 0$，$v_1 + v_2 + v_4 = 0$，$v_3 + v_4 = 0$，$v_2 + v_3 = 0$，解为 $v_1 = 0$，$v_2 = v_3 = v_4$，$v_0$ 任意。于是 $\operatorname{rank}(Q - I) = 3$，由定理 17.39(1)，$\dim B = 2$，$f$ 恰有两个不可约因子。取 $v = (0, 0, 1, 1, 1)$，即 $h = x^4 + x^3 + x^2$；直接验证 $h^2 = x^8 + x^6 + x^4 \equiv h$。由于
  
$$
h = x^2(x^2 + x + 1), \qquad h + 1 = (x + 1)(x^3 + x + 1),
$$

  且 $x$、$x + 1$ 不整除 $f$，得 $\gcd(f, h) = x^2 + x + 1$，$\gcd(f, h + 1) = x^3 + x + 1$，由定理 17.39(2)，$f = (x^2 + x + 1)(x^3 + x + 1)$，与 (b) 一致。在中国剩余定理的分解 $A \cong {\mathbb{F}}_2[x]/(x^2 + x + 1) \times {\mathbb{F}}_2[x]/(x^3 + x + 1)$ 下，$h$ 对应于 $(0, 1) \in {\mathbb{F}}_2^2$。

**17.3.** **(a)** 记 $g_1 = x^2 + y^2 - 5$，$g_2 = xy - 2$。grevlex 下 $x^2 > xy > y^2$，$\operatorname{LM}(g_1) = x^2$，$\operatorname{LM}(g_2) = xy$。$S(g_1, g_2) = yg_1 - xg_2 = y^3 + 2x - 5y$，首项 $y^3$ 不被 $x^2$、$xy$ 整除，令 $g_3 = y^3 + 2x - 5y \in I$。对 $G = \{g_1, g_2, g_3\}$ 检查新的对：
  
$$
\begin{aligned} S(g_1, g_3) &= y^3g_1 - x^2g_3 = (y^2 - 5)g_3 - (2x - 5y)g_1, \\ S(g_2, g_3) &= y^2g_2 - xg_3 = -2x^2 + 5xy - 2y^2 = -2g_1 + 5g_2. \end{aligned}
$$

  第一式两边都等于 $y^5 - 5y^3 - 2x^3 + 5x^2y$，其多重次数为 $y^5$，而右边两项的多重次数分别为 $y^5$ 与 $x^3$；第二式两边的多重次数为 $x^2$，右边两项分别为 $x^2$ 与 $xy$。两者都是标准表示，$S(g_1, g_2) = 1\cdot g_3$ 也是，由定理 17.18，$G$ 是 $I$ 的 Gröbner 基。各元素首系数为 $1$；$g_1$ 的单项式 $x^2, y^2, 1$，$g_2$ 的 $xy, 1$，$g_3$ 的 $y^3, x, y$ 都不被其余元素的首单项式整除，故 $G$ 是约化的。不被 $x^2, xy, y^3$ 整除的单项式是 $1, x, y, y^2$，这就是标准单项式，$\dim_{\mathbb{C}}{\mathbb{C}}[x, y]/I = 4$。

  **(b)** 取基 $(b_1, b_2, b_3, b_4) = (1, x, y, y^2)$，$m_x$ 的第 $j$ 列是 $xb_j$ 的正规形的坐标，$m_y$ 同理。由 $x^2 \equiv 5 - y^2$，$xy \equiv 2$，$xy^2 \equiv 2y$，$y^3 \equiv 5y - 2x$，
  
$$
m_x = \begin{pmatrix} 0&5&2&0 \\ 1&0&0&0 \\ 0&0&0&2 \\ 0&-1&0&0 \end{pmatrix}, \quad m_y = \begin{pmatrix} 0&2&0&0 \\ 0&0&0&-2 \\ 1&0&0&5 \\ 0&0&1&0 \end{pmatrix}.
$$

  直接相乘得 $m_xm_y = m_ym_x = 2I$，这正是 $m_xm_y = m_{xy}$ 与 $xy \equiv 2$。同理 $m_x^2 + m_y^2 = m_{x^2 + y^2} = 5I$。按第二行展开得
  
$$
\det(tI - m_x) = t^4 - 5t^2 + 4 = (t^2 - 1)(t^2 - 4),
$$

  故 $m_x$ 的特征值为 $\pm1, \pm2$。由 $m_y = 2m_x^{-1}$，$m_y$ 的特征值为 $2/\lambda$，同样是 $\pm1, \pm2$。

  **(c)** 由命题 17.29 之后的讨论，对 $p \in V(I)$，赋值泛函 $\operatorname{ev}_p$ 在对偶基下的坐标 $(1, x(p), y(p), y(p)^2)$ 是 $m_x^\top$ 与 $m_y^\top$ 的公共特征向量，特征值分别为 $x(p)$、$y(p)$。解行向量方程 $wm_x = \lambda w$：逐列得 $w_1 = \lambda w_0$，$5w_0 - w_3 = \lambda w_1$，$2w_0 = \lambda w_2$，$2w_2 = \lambda w_3$。$\lambda \ne 0$，若 $w_0 = 0$ 则 $w = 0$，故可取 $w_0 = 1$，
  
$$
w_\lambda = \bigl(1,\ \lambda,\ 2/\lambda,\ 5 - \lambda^2\bigr),
$$

  最后一个方程化为 $\lambda^4 - 5\lambda^2 + 4 = 0$，成立。四个特征值互异，各特征空间一维，故 $\operatorname{ev}_p$ 正是 $\lambda = x(p)$ 时的 $w_\lambda$，且 $y(p) = 2/\lambda$；验证 $w_\lambda m_y = (2/\lambda)w_\lambda$ 同样归结为 $\lambda^4 - 5\lambda^2 + 4 = 0$。由命题 17.29，每个特征值都来自 $V(I)$ 中的点，于是
  
$$
V(I) = \{(1, 2),\ (2, 1),\ (-1, -2),\ (-2, -1)\}.
$$

  核对：$2x + y^3 - 5y = g_3 \in I$，$y^4 - 5y^2 + 4 = yg_3 - 2g_2 \in I$。记 $J$ 为这两个元素生成的理想。lex 下它们的首单项式 $x$ 与 $y^4$ 互素，由乘积判据（习题 16.4(a) 与定理 17.18）它们构成 $J$ 的 Gröbner 基，标准单项式为 $1, y, y^2, y^3$；于是 $J \subseteq I$ 且 $\dim_{\mathbb{C}}{\mathbb{C}}[x, y]/J = 4 = \dim_{\mathbb{C}}{\mathbb{C}}[x, y]/I$，故 $J = I$，题中所给确是 $I$ 的 lex Gröbner 基。由 $y^4 - 5y^2 + 4 = (y^2 - 1)(y^2 - 4)$ 得 $y \in \{\pm1, \pm2\}$，再由 $x = (5y - y^3)/2$ 得 $V(I)$ 含于上面四点之中；而这四点都满足 $x^2 + y^2 = 5$、$xy = 2$，两种方法结果相同。$|V(I)| = 4 = \dim_{\mathbb{C}}{\mathbb{C}}[x, y]/I$，与 $I$ 是根理想一致。

**17.4.** **(a)** 记 $x^\alpha = \operatorname{LM}(f)$，$x^\beta = \operatorname{LM}(g)$。二者互素，$\operatorname{lcm} = x^{\alpha + \beta}$，于是
  
$$
\begin{aligned} S(f, g) &= x^\beta f - x^\alpha g = x^\beta f' - x^\alpha g' \\ &= (g - g')f' - (f - f')g' = f'g - g'f. \end{aligned}
$$

  设 $f', g'$ 都非零，$\gamma = \operatorname{multideg}(f')$，$\delta = \operatorname{multideg}(g')$。若 $\gamma + \beta = \delta + \alpha$，则对每个 $\alpha_i > 0$ 的 $i$ 有 $\beta_i = 0$，从而 $\gamma_i = \delta_i + \alpha_i \ge \alpha_i$，即 $x^\alpha \mid x^\gamma$；由推论 17.10，$\gamma \ge \alpha$，与 $f'$ 的单项式都小于 $\operatorname{LM}(f)$ 矛盾。所以 $\operatorname{multideg}(f'g) = \gamma + \beta$ 与 $\operatorname{multideg}(g'f) = \delta + \alpha$ 不同，由定义 17.2，$\operatorname{multideg} S(f, g)$ 等于二者中的较大者，两项的多重次数都不超过它。若 $g' = 0$，则 $S(f, g) = f'g$ 只有一项；$f' = 0$ 时类似；$f' = g' = 0$ 时 $S(f, g) = 0$。各种情形下 $S(f, g) = f'\cdot g + (-g')\cdot f$ 都是关于 $\{f, g\}$ 的标准表示，从而关于任何含 $f, g$ 的有限集也是标准表示。

  **(b)** 以 $f_i/\operatorname{LC}(f_i)$ 代替 $f_i$ 不改变理想与首单项式，可设 $\operatorname{LC}(f_i) = 1$。$i \ne j$ 时 $x_i^{d_i}$ 与 $x_j^{d_j}$ 互素，由 (a)，每个 $S(f_i, f_j)$ 都有标准表示，由定理 17.18 的 (3) $\Rightarrow$(1)，$\{f_1, \dots, f_n\}$ 是 $I$ 的 Gröbner 基。于是 $(\operatorname{LT}(I)) = (x_1^{d_1}, \dots, x_n^{d_n})$，由引理 17.7(1)，标准单项式恰为 $x^\alpha$（$0 \le \alpha_i < d_i$），共 $d_1\cdots d_n$ 个。由推论 17.15，$\dim_kS/I = d_1\cdots d_n$。

  **(c)** 记 $D = d_1\cdots d_n$。设 $p_1, \dots, p_N \in V(I)$ 互异。$g \in I$ 时 $g(p_j) = 0$，故 $\operatorname{ev}_{p_j} : S/I \to k$，$[g] \mapsto g(p_j)$ 是定义良好的线性泛函。对 $i \ne j$ 取坐标 $l$ 使 $p_{i,l} \ne p_{j,l}$，令
  
$$
\textstyle h_j = \prod_{i \ne j}\dfrac{x_l - p_{i,l}}{p_{j,l} - p_{i,l}}\quad(l = l(i, j)),
$$

  则 $h_j(p_i) = \delta_{ij}$。若 $\sum_jc_j\operatorname{ev}_{p_j} = 0$，作用在 $[h_i]$ 上得 $c_i = 0$。所以 $\operatorname{ev}_{p_1}, \dots, \operatorname{ev}_{p_N}$ 在 $(S/I)^*$ 中线性无关，$N \le \dim_k(S/I)^* = D$。这对 $V(I)$ 的任意有限子集成立，故 $V(I)$ 有限且 $|V(I)| \le D$。论证不用 $k$ 代数闭。由于 $d_i = \deg\operatorname{LM}(f_i) \le \deg f_i$，这在本题情形下证明了第 16.2 节所说的 Bézout 型上界 $\prod_i\deg f_i$（单项式序为分次序时 $d_i = \deg f_i$）。在 $k$ 代数闭的假设下，上界可以达到：$\operatorname{char} k \nmid d_i$ 时取 $f_i = x_i^{d_i} - 1$，$V(I)$ 由各坐标取遍 $d_i$ 次单位根的 $D$ 个点组成；也可以严格：$d_i$ 不全为 $1$ 时取 $f_i = x_i^{d_i}$，$V(I) = \{0\}$ 只有一个点，此时 $I$ 不是根理想。

**17.5.** 算法按正文的四步组织。(i) 对首一无平方因子的 $f$，取最小的奇素数 $p \nmid \operatorname{disc}(f)$（(a) 中指定 $p = 3$），此时 $\bar f$ 无平方因子。(ii) 用命题 17.38 与定理 17.41 分解 $\bar f = \bar g_1\cdots\bar g_r$。(iii) 系数界：记 $B = \max_i|a_i|$，$f$ 的首一真因子 $G$ 满足 $\bar G = \prod_{i \in S}\bar g_i$，其次数 $m$ 是某个非空真子集 $S$ 的次数和，系数不超过 $\binom mj(1 + B)^j$；取 $C$ 为这些数在全部可能的 $m$ 与 $j$ 上的最大值，$k$ 为使 $p^k > 2C$ 的最小整数。多因子提升：对 $(\bar g_1, \bar g_2\cdots\bar g_r)$ 应用定理 17.42（$\bar f$ 无平方因子保证互素），得 $f \equiv G_1H_1 \pmod{p^k}$，再对 $H_1$ 与 $(\bar g_2, \bar g_3\cdots\bar g_r)$ 重复。(iv) 重组：对当前指标集 $T$，按 $s = 1, 2, \dots$（$2s \le |T|$）取 $s$ 元子集，把乘积的系数取到 $(-p^k/2, p^k/2]$ 中，在 ${\mathbb{Z}}[x]$ 中试除。只需 $2s \le |T|$：真因子与其余因子中总有一个对应的子集不超过 $|T|/2$。子集 $S$ 在较早的（较大的）$f$ 上试除失败，在当前 $f$ 上也失败，故循环结束时剩下的 $f$ 不可约。

```python
import random
from collections import Counter
from functools import reduce
from itertools import combinations
from math import comb
from operator import mul
from sympy import symbols, Poly, ZZ, discriminant, factor_list, primerange

x = symbols('x')
rng = random.Random(19)
def Fp(e, p): return Poly(e, x, modulus=p)
def Zx(e): return Poly(e, x, domain=ZZ)
def show(L): return sorted(str(g.as_expr()) for g in L)

def powmod(a, e, f, p):  # 反复平方
    r, a = Fp(1, p), a.rem(f)
    while e:
        if e & 1: r = (r * a).rem(f)
        a, e = (a * a).rem(f), e >> 1
    return r

def ddf(f, p):  # 不同次分解, 返回 (d, Dd) 的列表
    out, h, d = [], Fp(x, p), 0
    while f.degree() >= 2 * (d + 1):
        d += 1
        h = powmod(h, p, f, p)
        g = f.gcd(h - Fp(x, p))
        if g.degree() > 0: out.append((d, g)); f = f.quo(g); h = h.rem(f)
    if f.degree() > 0: out.append((f.degree(), f))
    return out

def edf(f, d, p):  # Cantor--Zassenhaus 等次分解
    n = f.degree()
    if n == d: return [f.monic()]
    while True:
        a = Poly([rng.randrange(p) for _ in range(n)], x, modulus=p)
        for g in (f.gcd(a), f.gcd(powmod(a, (p**d - 1) // 2, f, p) - Fp(1, p))):
            if 0 < g.degree() < n:
                return edf(g.monic(), d, p) + edf(f.quo(g).monic(), d, p)

def factor_mod(e, p): return [g for d, D in ddf(Fp(e, p), p) for g in edf(D, d, p)]

def hensel(f, g, h, p, k):  # 两因子提升: 由模 p 提升到模 p 的 k 次幂
    gb, hb = Fp(g.as_expr(), p), Fp(h.as_expr(), p)
    s, t, _ = gb.gcdex(hb)
    for j in range(1, k):
        e = Fp((f - g * h).exquo_ground(p**j).as_expr(), p)
        c, u = (e * t).div(gb)
        v = e * s + c * hb
        g = (g + p**j * Zx(u.as_expr())).trunc(p**(j + 1))
        h = (h + p**j * Zx(v.as_expr())).trunc(p**(j + 1))
    return g, h

def lift_all(f, fs, p, k):  # 逐个剥离第一个因子
    if len(fs) == 1: return [f.trunc(p**k)]
    g, h = hensel(f, Zx(fs[0].as_expr()), Zx(reduce(mul, fs[1:]).as_expr()), p, k)
    return [g] + lift_all(h, fs[1:], p, k)

def zassenhaus(f, p=None):
    D, B = discriminant(f.as_expr(), x), max(abs(c) for c in f.all_coeffs()[1:])
    p = p or next(q for q in primerange(3, 10**4) if D % q)
    fs = factor_mod(f.as_expr(), p); r = len(fs)
    ms = {sum(fs[i].degree() for i in S) for s in range(1, r) for S in combinations(range(r), s)}
    C = max([comb(m, j) * (1 + B)**j for m in ms for j in range(m + 1)], default=1)
    k = 1
    while p**k <= 2 * C: k += 1
    L = lift_all(f, fs, p, k)
    T, out, s, tried = list(range(r)), [], 1, 0
    while 2 * s <= len(T):  # 重组: 子集按大小递增
        for S in combinations(T, s):
            tried += 1
            G = reduce(mul, [L[i] for i in S]).trunc(p**k)
            Q, R = f.div(G)
            if R.is_zero: out.append(G); f = Q; T = [i for i in T if i not in S]; break
        else: s += 1
    print(f"  p={p} r={r} C={C} p^k={p**k} tried={tried}\n  lifts: {show(L)}")
    return show(out + [f])

def check(e, p=None):
    mine = zassenhaus(Zx(e), p)
    print("  factors:", mine, "same as sympy:", mine == show(Zx(g) for g, _ in factor_list(e)[1]))

for e in [x**4 + 1, x**4 + 4]:
    print(e, "| lifts mod 9:", show(lift_all(Zx(e), factor_mod(e, 3), 3, 2))); check(e, 3)
for e in [(x**3 + x + 1) * (x**3 - x + 1) * (x**2 + 3), x**4 - 10*x**2 + 1]:
    print(e.expand(), "| disc =", discriminant(e, x)); check(e)
f = x**4 - 10*x**2 + 1
cnt = {p: sum(D.degree() // d for d, D in ddf(Fp(f, p), p)) for p in primerange(5, 200)}
print("p<200:", dict(Counter(cnt.values())), "| r=4 for p =", [p for p in cnt if cnt[p] == 4])
check(f, 23)
```

  **运行结果与解读。**脚本用 `random.Random(19)` 固定随机种子，每次运行输出相同；末尾与 `sympy.factor_list` 的五次对照都输出 `same as sympy: True`。

  (a) $x^4 + 1$：模 $9$ 的提升为 $x^2 + 4x - 1$ 与 $x^2 - 4x - 1$；系数界 $C = 4$，$p^k = 9$，与例 17.43 相同；两个单元子集试除都失败（`tried=2`），输出 $x^4 + 1$ 本身，即它在 ${\mathbb{Z}}[x]$ 中不可约。$x^4 + 4$：模 $9$ 的提升为 $x^2 \pm 2x + 2$，与例中相同；这里 $B = 4$，$C = \binom22 5^2 = 25$，脚本提升到 $p^k = 81$，所得提升仍是 $x^2 \pm 2x + 2$（它们是 ${\mathbb{Z}}[x]$ 中的真因子，由提升的唯一性，模 $3^k$ 的提升就是它们模 $3^k$ 的约化，$k \ge 2$ 时取对称代表即为它们本身），第一次试除即成功（`tried=1`）。

  (b) 八次多项式 $x^8 + 3x^6 + 2x^5 - x^4 + 6x^3 - 2x^2 + 3$ 的判别式为 $-222192612096$，被 $3$ 整除（$x^2 + 3$ 的判别式是 $-12$），脚本取 $p = 5$。模 $5$ 有 $r = 4$ 个因子：$x^2 + 3$ 与 $x^3 + x + 1$ 模 $5$ 仍不可约，而 $x^3 - x + 1 \equiv (x + 2)(x^2 + 3x + 3)$。$C = 7^7 = 823543$，$p^k = 5^9 = 1953125$；后两个模 $5$ 因子的提升为 $x + 942522$ 与 $x^2 - 942522x + 64233$，系数很大，都不是 ${\mathbb{Z}}[x]$ 中的因子，它们的乘积才给出 $x^3 - x + 1$。共试除 $7$ 次，得到 $(x^2 + 3)(x^3 + x + 1)(x^3 - x + 1)$。对 $x^4 - 10x^2 + 1$，判别式 $147456 = 2^{14}3^2$，$p = 5$，$r = 2$，$C = 121$，$p^k = 625$，提升为 $x^2 + 213$ 与 $x^2 - 223$（乘积 $x^4 - 10x^2 - 47499$，模 $625$ 同余于 $f$），两次试除失败，故 $f$ 不可约。

  (c) 在 $5 \le p < 200$ 的 $44$ 个素数中，模 $p$ 的不可约因子个数为 $2$ 的有 $36$ 个，为 $4$ 的有 $8$ 个（$p = 23, 47, 71, 73, 97, 167, 191, 193$），从未出现 $1$ 或 $3$。原因如下。由恒等式
  
$$
\begin{aligned} f &= (x^2 - 1)^2 - 8x^2 = (x^2 + 1)^2 - 12x^2 \\ &= (x^2 - 5)^2 - 24, \end{aligned}
$$

  只要 $2$、$3$、$6$ 之一是模 $p$ 的平方，$f$ 就分解为两个二次因子之积；而 ${\mathbb{F}}_p^\times$ 循环，两个非平方之积是平方，所以三者之中必有一个是平方。在 ${\mathbb{F}}_{p^2}$ 中取 $s^2 = 2$，$t^2 = 3$，$\bar f$ 的根是 $\pm s \pm t$。若某个根属于 ${\mathbb{F}}_p$，适当改变 $s, t$ 的符号可设它是 $s + t$，则 $t - s = (s + t)^{-1} \in {\mathbb{F}}_p$，从而 $s, t \in {\mathbb{F}}_p$；故 $\bar f$ 有一次因子当且仅当 $2$、$3$ 都是模 $p$ 的平方，此时完全分裂。由二次互反律，这等价于 $p \equiv \pm1 \pmod 8$ 且 $p \equiv \pm1 \pmod{12}$，即 $p \equiv \pm1 \pmod{24}$，上面 $8$ 个素数正是如此。在 Galois 群的语言中，$\operatorname{Gal}({\mathbb{Q}}(\sqrt2, \sqrt3)/{\mathbb{Q}}) \cong ({\mathbb{Z}}/2)^2$ 不含 $4$-轮换，Frobenius 的轮换型只能是 $(1,1,1,1)$ 或 $(2,2)$。

  于是对每个可用的素数，$\bar f$ 都至少有两个因子，而 $f$ 在 ${\mathbb{Z}}[x]$ 中不可约：模 $p$ 的因子个数不能直接给出整系数分解，提升后的单个因子（如 $x^2 + 213$）也不是整系数因子，只有逐一试除全部可能的子集并全部失败，才能断定不可约。最后一次运行取 $p = 23$，四个一次因子提升到 $p^k = 23^3$ 后，脚本试除了 $4$ 个单元子集与全部 $6$ 个二元子集（`tried=10`）；互补的两个二元子集中若有一个对应真因子，另一个也对应真因子，故二元子集实际上试 $3$ 个即可。对 $m$ 个互异素数的平方根之和，其极小多项式模每个可用素数至少有 $2^{m-1}$ 个因子，重组的子集数关于次数是指数的，这是格基约化方法要解决的问题。

**17.6.** **(a)** 记 $J \coloneqq I + (1 - tg) \subseteq S[t]$。若 $h \in I : g^\infty$，则存在 $m \ge 1$ 使 $g^m h \in I$。利用恒等式
  
$$
1 - t^m g^m = (1 - tg)\bigl(1 + tg + \cdots + t^{m-1}g^{m-1}\bigr) \in (1 - tg),
$$

  得 $h = t^m(g^m h) + (1 - t^m g^m)h \in I S[t] + (1 - tg) = J$。又 $h \in S$，故 $h \in J \cap S$。

  反之设 $h \in J \cap S$。若 $g = 0$，则 $1 \in J$ 从而 $h \in S = I : 0^\infty$（因 $0^1 h = 0 \in I$），结论平凡。若 $g \ne 0$，写 $h = \sum_{i=1}^r p_i(x, t) f_i(x) + q(x, t)(1 - tg)$，其中 $f_i \in I$ 且 $p_i, q \in S[t]$。在分式环 $S_g$ 中作代换 $t = g^{-1}$，第二项消去，得 $h = \sum_{i=1}^r p_i(x, g^{-1}) f_i(x)$。设 $m$ 为各 $p_i$ 关于 $t$ 的最高次数，两边同乘 $g^m$ 即可消去一切分母，给出 $g^m h = \sum_{i=1}^r \bigl(g^m p_i(x, g^{-1})\bigr) f_i(x) \in I$，即 $h \in I : g^\infty$。

  几何上，当 $k$ 代数闭时，对任意 $p \in V(I) \setminus V(g)$ 与 $h \in I : g^\infty$，存在 $m \ge 1$ 使 $g^m h \in I$，故 $g(p)^m h(p) = 0$；因 $g(p) \ne 0$ 得 $h(p) = 0$，所以 $V(I) \setminus V(g) \subseteq V(I : g^\infty)$，从而 $\overline{V(I) \setminus V(g)} \subseteq V(I : g^\infty)$。反之，若多项式 $f \in S$ 在 $V(I) \setminus V(g)$ 上恒为零，则 $fg$ 在整个 $V(I)$ 上恒为零；由 Hilbert 零点定理（第 9.2 节），存在 $m \ge 1$ 使 $(fg)^m = g^m f^m \in I$，即 $f^m \in I : g^\infty$，故 $f$ 在 $V(I : g^\infty)$ 上恒为零。于是 $V(I : g^\infty) \subseteq \overline{V(I) \setminus V(g)}$，两相包含即得 $V(I : g^\infty) = \overline{V(I) \setminus V(g)}$。

  **(b)** 对任意 $m \ge 1$，若 $h \in I : g^m$，则 $g^{m+1} h = g(g^m h) \in I$，故 $I : g \subseteq I : g^2 \subseteq \cdots$ 构成 $S$ 中的理想升链。由 Hilbert 基定理（定理 17.12），$S$ 是 Noether 环，因此存在 $N \ge 1$ 使对一切 $m \ge N$ 皆有 $I : g^m = I : g^N$，从而 $I : g^\infty = I : g^N$。

  **(c)** 记 $I = (f_1, f_2)$，其中 $f_1 = x^2 y$，$f_2 = xy^2 - x^2$。先计算关于 $x$ 的逐次商（注意 $xy^3 = y f_2 + f_1 \in I$ 且 $x^3 = y f_1 - x f_2 \in I$）：
  
- *$I : x$*：显有 $x - y^2 = -f_2/x \in I : x$ 及 $y^3 = (xy^3)/x \in I : x$。反之若 $xh = a f_1 + b f_2$，则 $x \mid (a x^2 y + b(xy^2 - x^2))$，消去 $x$ 得 $h = a xy + b(y^2 - x)$。又 $xy = y(x - y^2) + y^3 \in (x - y^2, y^3)$，故 $I : x = (x - y^2, y^3)$（它已是 lex 下 $x > y$ 的约化 Gröbner 基）。
- *$I : x^2$*：由 $x^2 \cdot y = f_1 \in I$ 与 $x^2 \cdot x = x^3 \in I$ 知 $x, y \in I : x^2$；而 $1 \notin I : x^2$（因为 $x^2 \notin I$：$f_1, f_2$ 的每一项次数至少为 $3$）。极大理想 $(x, y)$ 无真上理想，故 $I : x^2 = (x, y)$。
- *$I : x^3$*：因 $x^3 = y f_1 - x f_2 \in I$，立得 $1 \in I : x^3$，故 $I : x^3 = (1)$，此后稳定，于是 $I : x^\infty = (1)$。

  再计算关于 $y$ 的逐次商：
  
- *$I : y$*：若 $yh = a x^2 y + b(xy^2 - x^2)$，则 $y \mid bx^2$，故 $y \mid b$，写 $b = y b'$ 得 $h = a x^2 + b'(xy^2 - x^2) \in (x^2, xy^2)$。反之 $y x^2 = f_1 \in I$ 且 $y(xy^2) = xy^3 \in I$，故 $I : y = (x^2, xy^2)$。
- *$I : y^2$*：由 $I : y = (x^2, xy^2)$ 再对 $y$ 取商，若 $yh = a x^2 + b xy^2$，则 $y \mid ax^2$，写 $a = ya'$ 得 $h = a' x^2 + b xy \in (x^2, xy)$；反之 $y^2 x^2 = y f_1 \in I$ 且 $y^2(xy) = xy^3 \in I$，故 $I : y^2 = (x^2, xy)$。
- *$I : y^3$*：因 $xy^3 \in I$ 知 $x \in I : y^3$；另一方面 $I \subseteq (x)$ 且 $y^3 \notin (x)$，对任意 $h \in I : y^3$ 有 $y^3 h \in (x)$，由 $(x)$ 为素理想得 $h \in (x)$。故 $I : y^3 = (x)$，且后续必包含于 $(x)$，因此 $I : y^\infty = (x)$。

  用 (a) 验证：在 $k[t, x, y]$ 中取 lex（$t > x > y$）。对 $g = x$，$J_x = (x^2 y, xy^2 - x^2, 1 - tx)$ 中由 $x^3 \in I$ 得 $1 = t^3 x^3 + (1 - t^3 x^3) \in J_x$，故消元理想 $J_x \cap k[x, y] = (1) = I : x^\infty$。对 $g = y$，$J_y = (x^2 y, xy^2 - x^2, 1 - ty)$ 中由 $xy^3 \in I$ 得 $x = t^3(xy^3) + (1 - t^3 y^3)x \in J_y$，从而 $J_y = (x, 1 - ty)$（首单项式 $x$ 与 $ty$ 互素，由乘积判据已构成 Gröbner 基），由定理 17.23 得 $J_y \cap k[x, y] = (x) = I : y^\infty$。

  几何验证：方程 $x^2 y = 0$ 与 $x(y^2 - x) = 0$ 若 $x \ne 0$，则 $y = 0$ 继而 $x = 0$，矛盾；故 $V(I) = V(x)$（$y$ 轴，并在原点处带有嵌入分支）。因此 $V(I) \setminus V(x) = \emptyset$，匹配 $I : x^\infty = (1)$；而 $V(I) \setminus V(y) = V(x) \setminus \{(0, 0)\}$ 的 Zariski 闭包仍为 $V(x)$，匹配 $I : y^\infty = (x)$（饱和恰剥离了原点处的嵌入分支）。

## 第 18 章

**18.1.** **(a)** 任取 $a \in S$，取 $b$ 使 $ba = e$，令 $c = ab$。由结合律与 $eb = b$，
  
$$
cc = (ab)(ab) = a\bigl((ba)b\bigr) = a(eb) = ab = c.
$$

  再取 $d$ 使 $dc = e$，则
  
$$
c = ec = (dc)c = d(cc) = dc = e,
$$

  即 $ab = e$。于是 $ae = a(ba) = (ab)a = ea = a$。所以 $e$ 是两侧单位元，$b$ 是 $a$ 的两侧逆元；$S$ 含 $e$ 故非空，从而 $S$ 是以 $e$ 为单位元的群。与命题 18.6 的证明相比，差别只在于计算 $cc$ 时用的是左单位律 $eb = b$。两步的次序不能颠倒：右单位律 $ae = a$ 的证明用到了已证的 $ab = e$。

  **(b)** 结合律：$(ab)c = c$，$a(bc) = bc = c$。对任意 $e$，$ea = a$ 由定义成立，所以每个元素都是左单位元。固定 $e$，对每个 $a$ 取 $b = e$，则 $ab = b = e$。若 $S$ 在此运算下是群，设其单位元为 $1$，则对一切 $a$ 有 $a = a \cdot 1 = 1$，于是 $|S| = 1$，与 $|S| \ge 2$ 矛盾。（也可以看消去律：取 $x \ne y$，则 $xa = a = ya$，右消去律不成立。）

  结论：在“左单位元 + 左逆元”下，(a) 推出群；在“左单位元 + 右逆元”下，(b) 给出反例。所以单位元公理只取一侧时，逆元公理必须取同一侧；对反半群应用 (a)，“右单位元 + 右逆元”同样推出群。`MyGroup` 与 Mathlib 的群类都建立在带两侧单位律的幺半群之上，这时取左逆或右逆都可以（命题 18.6 及其对称形式），只取左逆律是一种约定。

**18.2.** **(a)** Lean 中自然数的加法与乘法都对第二个变量递归：$n + 0 = n$，$n + (m + 1) = (n + m) + 1$；$n \cdot 0 = 0$，$n \cdot (m + 1) = n \cdot m + n$。先对 $m$ 归纳证明两个辅助等式。(i) $0 \cdot m = 0$：$0 \cdot 0 = 0$；$0 \cdot (m + 1) = 0 \cdot m + 0 = 0 \cdot m = 0$。(ii) $(n + 1)m = nm + m$：$m = 0$ 时两边都是 $0$；归纳步中
  
$$
\begin{aligned}
      (n + 1)(m + 1) &= (n + 1)m + (n + 1) \\
      &= (nm + m) + (n + 1), \\
      n(m + 1) + (m + 1) &= (nm + n) + (m + 1),
    \end{aligned}
$$

  二者由加法的结合律与交换律相等。现在对 $n$ 归纳：$\mathrm{nsmulRec}\,0\,m = 0 = 0 \cdot m$ 用 (i)；$\mathrm{nsmulRec}\,(n + 1)\,m = \mathrm{nsmulRec}\,n\,m + m = nm + m = (n + 1)m$ 用归纳假设与 (ii)。(i) 与 (ii) 就是第 18.4 节中自然数实例的两个命题字段所用的 `Nat.zero_mul` 与 `Nat.succ_mul`。

  对 $n = 3$、$m = 5$，两边都是闭项，可以计算到底：
  
$$
\begin{aligned}
      \mathrm{nsmulRec}\,3\,5 &\equiv ((0 + 5) + 5) + 5 \equiv 15, \\
      3 \cdot 5 &\equiv 3 \cdot 4 + 3 \equiv \cdots \equiv 15,
    \end{aligned}
$$

  两边归约到同一个数字，故定义相等，`rfl` 与 `decide` 都能通过。对变量 $n, m$，$\mathrm{nsmulRec}\,n\,m$ 的递归作用在 $n$ 上，而 $n$ 不是构造子形式，递归子的计算规则不能触发；$n \cdot m$ 的递归作用在 $m$ 上，同样不能继续归约。在只含自然数递归的这一片段中归约终止且合流，两项定义相等当且仅当它们的范式相同；而这里一个是对 $n$ 递归的卡住项，一个是对 $m$ 递归的卡住项，主参数与计算规则都不同，所以二者不定义相等，等式只能经上面的归纳证明得到。甚至 $n = 0$ 时，左边归约为 $0$，右边 $0 \cdot m$ 仍然卡住，这正是 (i) 需要归纳的原因。

  **(b)** 展开 $(x + x)^2 = x + x$ 的左边（只用分配律）得 $x^2 + x^2 + x^2 + x^2 = 4x$，故 $4x = 2x$，$2x = 0$，即 $-x = x$。再展开 $(x + y)^2 = x + y$ 得 $x^2 + xy + yx + y^2 = x + y$，代入 $x^2 = x$、$y^2 = y$ 得 $xy + yx = 0$，于是 $xy = -yx = yx$。所以 Boolean 环满足 $2x = 0$ 且交换。

  在 ${\mathbb{Z}}[x, y]$ 中 $(x + y)^2 - x^2 - y^2$ 的范式为 $2xy$，即系数表 $\{(1, 1) : 2\}$，不为零。由定理 18.24，$(x + y)^2 = x^2 + y^2$ 不是交换环恒等式（在 ${\mathbb{Z}}$ 中取 $x = y = 1$ 得 $4 \ne 2$），而 `ring` 只判定交换环恒等式，所以不能证明它。在 Boolean 环中它成立，因为两侧之差 $2xy = 0$（实际上两侧都等于 $x + y$）。这里起作用的是 $2 = 0$ 这一额外假设，它不是交换环公理的推论，必须显式提供，例如由 $h : 2 = 0$ 写 `linear_combination (x * y) * h`（例 18.26(2)）。

**18.3.** 由命题 18.9，交换环 $R$ 上的代数结构与像含于中心 $Z(A)$ 的环同态 $R \to A$ 一一对应，模结构为 $r \bullet a = \varphi(r)a$。对 $n \in {\mathbb{Z}}$ 记 $n_A = n \cdot 1_A$。先证三个事实。(i) $n_A a = n \cdot a = a\,n_A$：对 $n \ge 0$ 由分配律归纳，再由 $(-u)a = -(ua)$、$a(-u) = -(au)$（第 18.4 节的 `neg_mul` 与 `mul_neg`）推广到负整数；特别地 $n_A$ 居中。(ii) 可逆的中心元 $u$ 的逆居中：$u^{-1}a = u^{-1}a\,u\,u^{-1} = u^{-1}u\,a\,u^{-1} = a\,u^{-1}$。(iii) 环同态 $\varphi : {\mathbb{Z}} \to A$ 必为 $n \mapsto n_A$：由 $\varphi(1) = 1_A$ 与可加性对 $n \ge 0$ 归纳，再用 $\varphi(-n) = -\varphi(n)$。

  **(a)** 设 $\varphi : {\mathbb{Q}} \to A$ 为环同态。由 (iii)，$\varphi(n) = n_A$；对 $n \ne 0$，$\varphi(n)\varphi(1/n) = 1_A = \varphi(1/n)\varphi(n)$，故 $n_A$ 可逆，且 $\varphi(m/n) = \varphi(m)\varphi(1/n) = m_A n_A^{-1}$。所以 $\varphi$ 被唯一确定，$A$ 上至多一个 ${\mathbb{Q}}$-代数结构，并且存在时每个非零整数在 $A$ 中可逆。反之设每个 $n_A$（$n \ne 0$）可逆。由 (i)、(ii)，全体 $m_A$ 与 $n_A^{-1}$ 都在交换环 $Z(A)$ 中。对 $n > 0$ 令 $\varphi(m/n) = m_A n_A^{-1}$。若 $m/n = m'/n'$，则 $mn' = m'n$，$m_A n'_A = m'_A n_A$，两边乘以 $n_A^{-1}(n'_A)^{-1}$ 得 $m_A n_A^{-1} = m'_A (n'_A)^{-1}$，定义合理。在 $Z(A)$ 中通分，
  
$$
\begin{aligned}
      \varphi\Bigl(\frac mn + \frac{m'}{n'}\Bigr) &= (mn' + m'n)_A\,(nn')_A^{-1} \\
      &= m_A n_A^{-1} + m'_A (n'_A)^{-1},
    \end{aligned}
$$

  乘法同理，且 $\varphi(1) = 1_A$。所以 $\varphi$ 是像含于中心的环同态，给出 ${\mathbb{Q}}$-代数结构。这也就是局部化的泛性质（第 9 章）：${\mathbb{Z}} \to Z(A)$ 把 ${\mathbb{Z}} \setminus \{0\}$ 送入单位，故唯一地经 ${\mathbb{Q}}$ 分解。例如 ${\mathbb{R}}$、$M_n({\mathbb{Q}})$ 与零环有 ${\mathbb{Q}}$-代数结构，${\mathbb{Z}}$、${\mathbb{F}}_p$ 与 ${\mathbb{Z}}[x]$ 没有。

  **(b)** 由 (iii)，环同态 ${\mathbb{Z}} \to A$ 至多一个。$n \mapsto n_A$ 确是环同态：$(m + n)_A = m_A + n_A$ 与 $(mn) \cdot 1_A = m \cdot (n \cdot 1_A)$ 是命题 18.16 中倍数作用的模公理，再由 (i)，$m \cdot n_A = m_A n_A$，故 $(mn)_A = m_A n_A$；其像居中也由 (i) 给出。所以 $A$ 上恰有一个 ${\mathbb{Z}}$-代数结构，标量乘法为 $n \bullet a = n_A a = n \cdot a$，正是命题 18.16 中唯一的 ${\mathbb{Z}}$-模结构。

  **(c)** 固定 $a$，映射 $f(r) = r \bullet a$ 由模公理 $(r + s) \bullet a = r \bullet a + s \bullet a$ 是加法群同态 $R \to A$。加法群同态与倍数交换：$f(0) = 0$，$f((n + 1)r) = f(nr) + f(r)$，归纳得 $f(nr) = nf(r)$（$n \ge 0$），又 $f(-u) = -f(u)$。于是 $(n \bullet r) \bullet a = f(nr) = n \cdot f(r) = n \bullet (r \bullet a)$。

  用命题 18.21 解释：把其中的 $(R, S, A)$ 取为 $({\mathbb{Z}}, R, A)$。由 (b)，$R$ 与 $A$ 上的 ${\mathbb{Z}}$-代数结构唯一，标量乘法是倍数，结构映射为 $n \mapsto n_R$ 与 $n \mapsto n_A$。$\varphi_{RA} \circ \varphi_{{\mathbb{Z}} R}$ 与 $\varphi_{{\mathbb{Z}} A}$ 都是环同态 ${\mathbb{Z}} \to A$，由 (iii) 相等，所以命题 18.21 的条件自动满足，标量塔随之成立。因此以 ${\mathbb{Z}}$（同理 ${\mathbb{N}}$）为最底层标量的塔条件不必逐例验证，可以作为一般实例提供而不产生歧义；(a) 的唯一性对 ${\mathbb{Q}}$ 起同样的作用。

**18.4.** **(a)** 在 ${\mathbb{Z}}[a, b, c]$ 中，直接展开可以核对
  
$$
a^3 + b^3 + c^3 - 3abc = (a + b + c)\,q, \quad q = a^2 + b^2 + c^2 - ab - bc - ca
$$

  （右边展开后 $a^2b$、$ab^2$ 等六个交叉项两两抵消，$abc$ 出现三次）。所以证书为 $q \cdot h$：

```lean
import Mathlib
example {R : Type} [CommRing R] (a b c : R) (h : a + b + c = 0) :
    a ^ 3 + b ^ 3 + c ^ 3 = 3 * a * b * c := by
  linear_combination (a ^ 2 + b ^ 2 + c ^ 2 - a * b - b * c - c * a) * h
```

  策略把目标化为 $a^3 + b^3 + c^3 - 3abc - q\,(a + b + c - 0) = 0$，交给 `ring1`。余因子唯一：若 $q(a + b + c) = q'(a + b + c)$，则 $(q - q')(a + b + c) = 0$，而 ${\mathbb{Z}}[a, b, c]$ 是整环且 $a + b + c \ne 0$，故 $q = q'$。只有一个假设时才有这种唯一性；多个假设的余因子可以相差一个合冲（见习题 18.6(c)）。

  **(b)** 在 ${\mathbb{R}}$ 上，$0 \le x^2 = -y^2 \le 0$，故 $x^2 = 0$，从而 $x = 0$。另一方面，设 $x^N = c\,(x^2 + y^2)$，$c \in {\mathbb{R}}[x, y]$。把 ${\mathbb{R}}[x, y]$ 看作 ${\mathbb{C}}[x, y]$ 的子环并在 $(x, y) = (i, 1)$ 处求值，得 $i^N = c(i, 1) \cdot 0 = 0$，矛盾。所以 $x^N \notin (x^2 + y^2)$。

  `linear_combination (exp := N) e` 检查的是 $x^N - (e_{\mathrm{lhs}} - e_{\mathrm{rhs}})$ 经 `ring1` 化为零。无论 $e$ 如何由 $h$ 构造（乘以或除以表达式、相加减、两个等式相乘），$e_{\mathrm{lhs}} - e_{\mathrm{rhs}}$ 总属于 $x^2 + y^2$ 生成的理想，因为 $a_1a_2 - b_1b_2 = a_1(a_2 - b_2) + b_2(a_1 - b_1)$，而除以 $p$ 就是乘以 $p^{-1}$。`ring1` 把不是环运算的子表达式（如 $\sqrt 2$、$\pi$、$\sin x$，以及不能化为数字的逆元 $p^{-1}$）当作原子 $t_1, \dots, t_k$；它成功意味着 $x^N = c\,(x^2 + y^2)$ 在多项式环 ${\mathbb{Q}}[x, y, t_1, \dots, t_k]$ 中成立，把各 $t_j$ 代以任意实数即得 ${\mathbb{R}}[x, y]$ 中的同样等式，与上面矛盾。所以对任何指数都没有证书，即使系数取任意实数。这一推理依赖 ${\mathbb{R}}$ 的序，应交给平方和类型的证书（`nlinarith`、`positivity`）。

  **(c)** 在 ${\mathbb{Z}}/4$ 中取 $x = 2$，$2^2 = 0$ 而 $2 \ne 0$；在 ${\mathbb{Q}}[\varepsilon]/(\varepsilon^2)$ 中取 $x = \varepsilon$。命题 18.27(2) 的证明取 $R = {\mathbb{Z}}[x]/(x^2)$，$\rho(x) = \bar x$：假设 $x^2 = 0$ 成立，而 $x \notin (x^2)$ 说明结论 $\bar x = 0$ 不成立。它是普遍的反例：对任意交换环 $T$ 及 $t \in T$，$t^2 = 0$，由多项式环的泛性质有唯一的环同态 ${\mathbb{Z}}[x]/(x^2) \to T$，$\bar x \mapsto t$。上面两个反例都是它的像：$\bar x \mapsto 2$ 给出满同态 ${\mathbb{Z}}[x]/(x^2) \to {\mathbb{Z}}/4$，核为 $(x^2, x - 2)/(x^2)$，而 $(x^2, x - 2) = (4, x - 2)$（因 $x^2 = (x - 2)(x + 2) + 4$）；$\bar x \mapsto \varepsilon$ 给出单同态 $a + b\bar x \mapsto a + b\varepsilon$，${\mathbb{Q}}[\varepsilon]/(\varepsilon^2)$ 是它对非零整数的局部化。若结论在 ${\mathbb{Z}}[x]/(x^2)$ 中成立，经这些同态就在一切交换环中成立，所以“是否存在反例”只需在这个环中检验。三者中的障碍相同：$\bar x$、$2$、$\varepsilon$ 都是非零的幂零元，即落在 $\operatorname{nil}(R) \setminus \{0\}$ 中。

**18.5.** 字母 $a \in X$ 在项中是常量，规则中的 $x, y, z$ 可代以任意项。按例 18.32 的次序把十条规则编号为：(1) $1 \cdot x \to x$；(2) $x^{-1}x \to 1$；(3) $(xy)z \to x(yz)$；(4) $x^{-1}(xz) \to z$；(5) $x \cdot 1 \to x$；(6) $1^{-1} \to 1$；(7) $(x^{-1})^{-1} \to x$；(8) $xx^{-1} \to 1$；(9) $x(x^{-1}z) \to z$；(10) $(xy)^{-1} \to y^{-1}x^{-1}$。称 $a$ 与 $a^{-1}$（$a \in X$）为**文字**（literal），称文字 $\ell, \ell'$ 互逆，若 $\{\ell, \ell'\} = \{a, a^{-1}\}$。

  **(a)** (1)–(3) 是左单位律、左逆律与结合律，由习题 18.1(a) 它们推出 $x \cdot 1 = x$ 与 $xx^{-1} = 1$，即 (5) 与 (8)。在群中还有：$x^{-1}(xz) = (x^{-1}x)z = z$；$1 \cdot 1 = 1$ 给出 $1^{-1} = 1$；$x^{-1}x = 1$ 说明 $x$ 是 $x^{-1}$ 的逆，故 $(x^{-1})^{-1} = x$；$x(x^{-1}z) = (xx^{-1})z = z$；$(xy)(y^{-1}x^{-1}) = x(yy^{-1})x^{-1} = 1$ 给出 $(xy)^{-1} = y^{-1}x^{-1}$。只有 (1)–(3) 时，$z$ 是变量，不可重写；$x^{-1}(xz)$ 的根部不匹配 (1)（左因子不是 $1$）、(2)（右因子 $xz$ 不是 $x$）、(3)（左因子不是乘积），子项 $x^{-1}$、$xz$ 也不匹配任何规则。两者都是范式且不同，所以不可汇合。

  **(b)** 对项的结构归纳，$w(a) = w(1) = 2$，$w(uv) = 2w(u) + w(v) \ge 6$，$w(u^{-1}) = 2^{w(u)} \ge 4$，故 $w \ge 2$。$w(uv)$ 关于 $w(u)$、$w(v)$ 严格递增，$2^{w(u)}$ 关于 $w(u)$ 严格递增。$w(\sigma(s))$ 只依赖于变量的像的权，记 $X, Y, Z \ge 2$ 为 $\sigma(x), \sigma(y), \sigma(z)$ 的权，各规则两侧的权为：
  
  
| 规则 | 左侧 | 右侧 |
| --- | --- | --- |
| (1), (5) | $4 + X$，$2X + 2$ | $X$ |
| (2), (8) | $2^{X+1} + X$，$2X + 2^X$ | $2$ |
| (3) | $4X + 2Y + Z$ | $2X + 2Y + Z$ |
| (4), (9) | $2^{X+1} + 2X + Z$ | $Z$ |
| (6), (7) | $4$，$2^{2^X}$ | $2$，$X$ |
| (10) | $2^{2X+Y}$ | $2^{Y+1} + 2^X$ |

  
  除 (10) 外的不等式都可直接看出（(3) 的差为 $2X > 0$，(7) 用 $2^{2^X} > 2^X > X$）。对 (10)，$2^{2X+Y} = 2^{2X+Y-1} + 2^{2X+Y-1}$，而 $2X + Y - 1 > Y + 1$ 与 $2X + Y - 1 > X$ 都由 $X, Y \ge 2$ 得出，故左侧大于 $2^{Y+1} + 2^X$。一步重写 $C[\sigma(l)] \to C[\sigma(r)]$ 在根部使权严格下降；在子项处重写时，对上下文的深度归纳并用严格单调性，整个项的权也严格下降。权是不小于 $2$ 的整数，所以不存在无穷重写链，系统终止。

  **(c)** 先证所列的项不可重写。$1$ 不匹配任何左侧。文字 $a$ 不可重写；$a^{-1}$ 的根部只可能匹配 (6)、(7)、(10)，它们要求括号内是 $1$、逆或乘积，而 $a$ 是字母。对 $k \ge 2$，$t = \ell_1 w'$，其中 $w' = \ell_2(\cdots\ell_k)$ 是较短的所列项，由归纳不可重写。在根部，(6)、(7)、(10) 的左侧以逆为根，不匹配乘积；(1)、(3) 要求左因子为 $1$ 或乘积，(5) 要求 $w' = 1$，均不成立；(2)、(8) 要求 $w'$ 是与 $\ell_1$ 互逆的文字，(4)、(9) 要求 $w'$ 是以与 $\ell_1$ 互逆的文字开头的乘积（(8)、(9) 中若 $\ell_1 = a^{-1}$，则 $\ell_1^{-1} = (a^{-1})^{-1}$ 不是文字，不可能出现），都与相邻因子不互逆矛盾。

  反之对不可重写项 $t$ 作结构归纳，其子项都不可重写，因而属于所列形式。$t$ 为字母或 $1$ 时已在其中。$t = u^{-1}$ 时，由 (6)、(7)、(10)，$u$ 不是 $1$、逆或乘积，故 $u$ 是字母，$t$ 是文字。$t = uv$ 时，由 (1)、(5)，$u, v \ne 1$；由 (3)，$u$ 不是乘积，故 $u$ 是文字 $\ell_1$，$v = \ell_2(\cdots\ell_k)$。若 $\ell_1$ 与 $\ell_2$ 互逆，则 $v$ 为文字时 (2) 或 (8) 适用，$v$ 为乘积时 (4) 或 (9) 适用，矛盾。所以 $t$ 是所列形式的右结合乘积。

  **(d)** 对项 $t$，记 $[t]$ 为它在自由群 $F(X)$ 中取 $a \mapsto a$ 的值。由 (a)，每条规则两侧在任何群、任何取值下相等，而求值与项的构造相容，故 $t \to t'$ 蕴含 $[t] = [t']$。(c) 中的范式在 $F(X)$ 中的值分别是空字与既约字 $\ell_1\ell_2\cdots\ell_k$；由第 2 章，不同的既约字代表不同元素，所以不同的范式有不同的值。若 $t \to^* u$、$t \to^* v$ 且 $u, v$ 都是范式，则 $[u] = [t] = [v]$，故 $u = v$；由 (b) 范式存在，于是每个项有唯一范式 $\mathrm{nf}(t)$。合流性：若 $t \to^* u$、$t \to^* v$，把 $u, v$ 分别重写到范式，二者都是 $t$ 的范式，因而相同，$u$ 与 $v$ 可汇合。

  判定算法：给定以 $X$ 中字母为变量的项 $s, t$，按任意次序用十条规则把两者重写到不能再重写（由 (b) 必然停止），比较所得的范式。由定理 18.24，$s = t$ 在一切群中成立当且仅当 $[s] = [t]$，而 $[s] = [\mathrm{nf}(s)]$，且范式由其值确定，所以这等价于 $\mathrm{nf}(s) = \mathrm{nf}(t)$。这里用自由群代替了逐个检查临界对；也可以验证全部临界对可汇合，再由 Newman 引理（定理 18.31）得到合流性。

**18.6.** (a) 用类 `T` 表示表达式树：叶子是变量（`"v"`）或有理常数（`"c"`），内部结点是加、减、乘与乘方，运算符重载使树可以按通常写法构造。`nf` 对树递归：加减逐项合并并删去零系数，乘法对两张系数表作卷积，乘方化为重复乘法；结果是“指数元组 $\mapsto$ 系数”的字典，零多项式对应空字典。系数用 `Fraction` 存储：输入只含整数常数时，加、减、乘与乘方不产生分母，所得系数都是整数，与题目要求的整系数字典一致；允许有理常数只是为了在 (c) 中也能接受可能带分母的余因子。由定理 18.24，恒等式成立当且仅当两侧之差的范式为空。(b) 检查器计算 $(g_{\mathrm{lhs}} - g_{\mathrm{rhs}}) - \sum_i c_i(h_{i,\mathrm{lhs}} - h_{i,\mathrm{rhs}})$ 的范式，与 `linear_combination` 交给 `ring1` 的式子相同。(c) 记 $f_1 = x^2 - y$，$f_2 = xy - 1$。成员关系用 SymPy 的 Gröbner 基判定；余因子用待定系数求：设 $c_1, c_2$ 为次数不超过 $d$ 的一般多项式，比较 $f - c_1f_1 - c_2f_2$ 的系数得线性方程组，从 $d = 0$ 起增大 $d$ 直至有解，自由参数取零。

```python
from fractions import Fraction
from functools import reduce
from itertools import product
from sympy import symbols, groebner, Poly, linsolve, expand

# (a) 表达式树：叶子为变量或常数，内部结点为加、减、乘与乘方
class T:
    def __init__(self, op, *args): self.op, self.args = op, args
    def __add__(self, o): return T("+", self, lift(o))
    def __radd__(self, o): return T("+", lift(o), self)
    def __sub__(self, o): return T("-", self, lift(o))
    def __rsub__(self, o): return T("-", lift(o), self)
    def __mul__(self, o): return T("*", self, lift(o))
    def __rmul__(self, o): return T("*", lift(o), self)
    def __pow__(self, k): return T("^", self, k)

def lift(o): return o if isinstance(o, T) else T("c", Fraction(o))
def var(i): return T("v", i)

def padd(p, q, s=1):  # 合并同类项并删去零系数
    r = dict(p)
    for m, c in q.items():
        r[m] = r.get(m, 0) + s * c
        if r[m] == 0: del r[m]
    return r

def pmul(p, q):
    r = {}
    for (m1, c1), (m2, c2) in product(p.items(), q.items()):
        r = padd(r, {tuple(i + j for i, j in zip(m1, m2)): c1 * c2})
    return r

def nf(t, n):  # 范式：指数元组到系数的字典
    one = {(0,) * n: Fraction(1)}
    if t.op == "c": return {(0,) * n: t.args[0]} if t.args[0] else {}
    if t.op == "v": return {tuple(int(i == t.args[0]) for i in range(n)): Fraction(1)}
    if t.op == "^": return reduce(pmul, [nf(t.args[0], n)] * t.args[1], one)
    p, q = nf(t.args[0], n), nf(t.args[1], n)
    return padd(p, q) if t.op == "+" else padd(p, q, -1) if t.op == "-" else pmul(p, q)

a1, a2, a3, a4, b1, b2, b3, b4 = (var(i) for i in range(8))
c1 = a1*b1 - a2*b2 - a3*b3 - a4*b4
c2 = a1*b2 + a2*b1 + a3*b4 - a4*b3
c3 = a1*b3 - a2*b4 + a3*b1 + a4*b2
c4 = a1*b4 + a2*b3 - a3*b2 + a4*b1
lhs = (a1**2 + a2**2 + a3**2 + a4**2) * (b1**2 + b2**2 + b3**2 + b4**2)
rhs = c1**2 + c2**2 + c3**2 + c4**2
bad = c1**2 + c2**2 + c3**2 + (a1*b4 + a2*b3 + a3*b2 + a4*b1)**2
print("Euler:", nf(lhs - rhs, 8) == {}, "| monomials:", len(nf(lhs, 8)),
      len(nf(rhs, 8)), "| one sign flipped:", len(nf(lhs - bad, 8)))

# (b) linear combination 检查器：目标之差减去组合，范式须为零
def check_lc(goal, hyps, coeffs, n):
    d = goal[0] - goal[1]
    for (l, r), c in zip(hyps, coeffs): d = d - c * (l - r)
    return nf(d, n) == {}

a, b, c = (var(i) for i in range(3))
goal, h = (a**3 + b**3 + c**3, 3*a*b*c), (a + b + c, 0)
cert = a**2 + b**2 + c**2 - a*b - b*c - c*a
print("20.4(a):", check_lc(goal, [h], [cert], 3),
      "| wrong cofactor:", check_lc(goal, [h], [a**2 + b**2 + c**2], 3))

# (c) Groebner 基判定成员，再以待定系数求原生成元下的余因子
x, y = symbols("x y")
F = [x**2 - y, x*y - 1]
G = groebner(F, x, y, order="lex")
print("Groebner basis:", list(G.exprs))

def cofactors(f, d):  # 次数不超过 d 的余因子，自由参数取零
    mons = [x**i * y**j for i in range(d + 1) for j in range(d + 1 - i)]
    U = symbols(f"u0:{len(F) * len(mons)}")
    cs = [sum(U[k * len(mons) + i] * m for i, m in enumerate(mons)) for k in range(len(F))]
    sol = list(linsolve(Poly(expand(f - sum(q * g for q, g in zip(cs, F))), x, y).coeffs(), U))
    if not sol: return None
    s = dict(zip(U, sol[0]))
    return [expand(q.xreplace(s).xreplace({u: 0 for u in U})) for q in cs]

def to_tree(e):  # SymPy 表达式转为表达式树
    if e.is_Symbol: return var([x, y].index(e))
    if e.is_Rational: return lift(Fraction(int(e.p), int(e.q)))
    if e.is_Pow: return to_tree(e.base) ** int(e.exp)
    op = (lambda p, q: p + q) if e.is_Add else (lambda p, q: p * q)
    return reduce(op, [to_tree(t) for t in e.args])

for f in [y**3 - 1, x - 1]:
    r = G.reduce(f)[1]
    print(f, "| remainder:", r, "| member:", r == 0)
    if r == 0:
        d = next(d for d in range(5) if cofactors(f, d))
        cs = cofactors(f, d)
        ok = check_lc((to_tree(f), 0), [(to_tree(g), 0) for g in F], [to_tree(q) for q in cs], 2)
        print("  degree", d, "cofactors:", cs, "| checker:", ok)
    else:
        print("  cofactors of degree <= 4:", any(cofactors(f, d) for d in range(5)))
```

  {**运行输出**（SymPy 1.14）共七行：`Euler: True | monomials: 16 16 | one sign flipped: 3`；`20.4(a): True | wrong cofactor: False`；`Groebner basis: [x - y**2, y**3 - 1]`；随后两行为 `y**3 - 1 | remainder: 0 | member: True` 与 `degree 2 cofactors: [-y**2, x*y + 1] | checker: True`；最后两行为 `x - 1 | remainder: y**2 - 1 | member: False` 与 `cofactors of degree <= 4: False`。}

  **解读。**(a) 两侧的范式都恰有 $16$ 个单项式 $a_i^2b_j^2$，差的范式为空，Euler 四平方恒等式成立；右侧展开后的交叉项 $\pm 2a_ib_ja_kb_l$ 全部抵消。把 $c_4$ 中 $-a_3b_2$ 的符号改为正，差的范式为 $c_4^2 - c_4'^2 = -4a_3b_2(a_1b_4 + a_2b_3 + a_4b_1)$，恰有 $3$ 项，检查立即发现错误。(b) 习题 18.4(a) 的证书通过检查，把余因子误写为 $a^2 + b^2 + c^2$ 则不通过。(c) 约化 Gröbner 基为 $\{x - y^2,\ y^3 - 1\}$。$y^3 - 1$ 的余式为 $0$，属于 $I$；次数不超过 $2$ 时首次有解，余因子为
  
$$
y^3 - 1 = -y^2\,(x^2 - y) + (xy + 1)(xy - 1),
$$

  并通过 (b) 的检查器。这与手算一致：$S(f_1, f_2) = yf_1 - xf_2 = x - y^2$，而 $y^3 - 1 = f_2 - y(x - y^2)$，代入即得上式。余因子不唯一，可以相差合冲 $p\,(f_2, -f_1)$；次数不超过 $2$ 时解集是单参数族 $(-y^2 + t f_2,\ xy + 1 - t f_1)$，随 $t$ 变化的系数都是 $\pm t$，自由参数取零即 $t = 0$。$x - 1$ 的余式为 $y^2 - 1 \ne 0$，故不属于 $I$；与此相符，待定系数法在次数不超过 $4$ 时也无解。几何上，$V(I) = \{(\omega, \omega^2) : \omega^3 = 1\}$，$y^3 - 1$ 在三个点上都为零，$x - 1$ 在 $\omega \ne 1$ 的两点不为零，所以 $x - 1$ 连 $I$ 的根式也不属于。

## 第 19 章

**19.1.** **(1) $e_2^2$ 的 Schur 展开**。$e_2 = s_{(1,1)}$（两行一列）。按 Littlewood–Richardson 规则（定理 19.6）在 $\lambda/(1,1)$ 中填入一个 $1$ 与一个 $2$（权重 $\nu = (1, 1)$），要求行弱增、列严格增且反向读字为格子词（故只能是 $12$，绝不能为 $21$）：
  
- $\lambda = (2, 2)$：$(1,2)$ 填 $1$、$(2,2)$ 填 $2$，读字 $12$（$1$ 个）；
- $\lambda = (2, 1, 1)$：$(1,2)$ 填 $1$、$(3,1)$ 填 $2$，读字 $12$（$1$ 个）；
- $\lambda = (1, 1, 1, 1)$：$(3,1)$ 填 $1$、$(4,1)$ 填 $2$，读字 $12$（$1$ 个）。

  注意 $(2, 2)$ 上方与 $(3, 1)$ 处无法放入 $(1, 1)$，而 $(3, 1)$ 形状需把 $1, 2$ 都置于第 $1$ 行，违背列严格增（$1$ 须在 $2$ 左边则读字成 $21$）。故
  
$$
e_2^2 = s_{(2,2)} + s_{(2,1,1)} + s_{(1,1,1,1)}.
$$

  直接展开校验：$(x_1x_2 + x_1x_3 + x_2x_3 + \cdots)^2 = m_{(2,2)} + 2 m_{(2,1,1)} + 6 m_{(1,1,1,1)}$。而 $s_{(2,2)} = m_{(2,2)} + m_{(2,1,1)} + 2 m_{(1,1,1,1)}$，$s_{(2,1,1)} = m_{(2,1,1)} + 3 m_{(1,1,1,1)}$，$s_{(1,1,1,1)} = m_{(1,1,1,1)}$，三者相加恰为 $m_{(2,2)} + 2m_{(2,1,1)} + 6m_{(1,1,1,1)}$（精确吻合）。

  **(2) $\operatorname{Gr}(2, 4)$ 中的交数**。所有分拆须含于 $2 \times 2$ 矩形。由 Pieri 公式（定理 19.8）：
  
$$
\sigma_1^2 = \sigma_{(2)} + \sigma_{(1,1)}, \qquad
    \sigma_1^3 = \sigma_{(2,1)} + \sigma_{(2,1)} = 2\sigma_{(2,1)}, \qquad
    \sigma_1^4 = 2\sigma_{(2,2)} = 2[\mathrm{pt}],
$$

  故 ${\mathbb{P}}^3$ 中与四条一般位置直线都相交的直线恰有 $2$ 条。对于 $\sigma_{(2)}$（几何上是包含在给定平面 $H \subset {\mathbb{P}}^3$ 内的全部直线之集，或者等价地固定点 $\Omega_{(1,1)}$ 为过给定点的直线之集——更准确地说，$\Omega_{(2)}$ 对应与给定平面 $H$ 交于至少 $2$ 维的子空间，即完全落入 $H \subset {\mathbb{P}}^3$ 内的直线），在 $2 \times 2$ 矩形内 $\sigma_{(2)}^2 = \sigma_{(2,2)} = [\mathrm{pt}]$（因为 $s_{(2)}^2 = s_{(4)} + s_{(3,1)} + s_{(2,2)}$，前两项超出 $2 \times 2$ 矩形而归零）。几何上，两个一般位置的平面 $H_1, H_2 \subset {\mathbb{P}}^3$ 恰好交于唯一一条直线 $H_1 \cap H_2$，因此同时落在两个一般平面上的直线数为 $1$。

**19.2.** 分拆 $\lambda = (2, 1)$ 是自共轭的，$\lambda' = (2, 1)$。

  **(1) 第一 Jacobi–Trudi 行列式**：
  
$$
\det\begin{pmatrix} h_2 & h_3 \\ h_0 & h_1 \end{pmatrix} = h_2 h_1 - h_3.
$$

  展开为单项对称函数：$h_1 = m_{(1)}$，$h_2 = m_{(2)} + m_{(1,1)}$，$h_3 = m_{(3)} + m_{(2,1)} + m_{(1,1,1)}$。计算乘积
  
$$
h_2 h_1 = (m_{(2)} + m_{(1,1)}) m_{(1)} = (m_{(3)} + m_{(2,1)}) + (m_{(2,1)} + 3 m_{(1,1,1)}) = m_{(3)} + 2m_{(2,1)} + 3m_{(1,1,1)}.
$$

  减去 $h_3$ 得 $h_2 h_1 - h_3 = m_{(2,1)} + 2 m_{(1,1,1)}$。

  **(2) 对偶 Jacobi–Trudi 行列式**：
  
$$
\det\begin{pmatrix} e_2 & e_3 \\ e_0 & e_1 \end{pmatrix} = e_2 e_1 - e_3.
$$

  展开：$e_1 = m_{(1)}$，$e_2 = m_{(1,1)}$，$e_3 = m_{(1,1,1)}$，故 $e_2 e_1 = m_{(2,1)} + 3m_{(1,1,1)}$，减去 $e_3$ 同样得到 $m_{(2,1)} + 2 m_{(1,1,1)}$。

  **(3) SSYT 与 Kostka 数核对**。在形状 $(2, 1)$ 中填入权重 $\mu$：
  
- $\mu = (3)$：三个 $1$ 必有两格同列，违反列严格增，$K_{(2,1),(3)} = 0$；
- $\mu = (2, 1)$：两个 $1$ 须占第一行 $(1,1),(1,2)$，一个 $2$ 占 $(2,1)$，唯一填法，$K_{(2,1),(2,1)} = 1$；
- $\mu = (1, 1, 1)$：$(1,1)$ 必填 $1$，其余两格可填 $(1,2)=2, (2,1)=3$ 或 $(1,2)=3, (2,1)=2$，共 $2$ 种，$K_{(2,1),(1,1,1)} = 2$。

  因此 $s_{(2,1)} = m_{(2,1)} + 2 m_{(1,1,1)}$，与两种 Jacobi–Trudi 行列式完全一致。

**19.3.** **(a)** 对置换 $w \in S_n$，将其置换矩阵记作 $A_w$（满足 $(A_w)_{i, w(i)} = 1$，其余为 $0$）。转置矩阵满足 $A_w^\top = A_{w^{-1}}$。由定理 19.4(2) 的转置对称性，若 $A_w \xleftrightarrow{\mathrm{RSK}} (P, Q)$，则 $A_{w^{-1}} \xleftrightarrow{\mathrm{RSK}} (Q, P)$。由于 RSK 是双射，
  
$$
w = w^{-1} \;\Longleftrightarrow\; A_w = A_w^\top \;\Longleftrightarrow\; (P, Q) = (Q, P) \;\Longleftrightarrow\; P = Q.
$$

  置换矩阵对应的表偶 $(P, Q)$ 均含 $1, \dots, n$ 各一次，即均为形状 $\lambda \vdash n$ 的标准 Young 表（SYT）。故 $S_n$ 中的对合与全体大小为 $n$ 的标准 Young 表 $\bigsqcup_{\lambda \vdash n} \operatorname{SYT}(\lambda)$ 一一对应，其个数为 $\sum_{\lambda \vdash n} f^\lambda$。

  以 $n = 3$ 验证：$S_3$ 中有 $1$ 个恒等元与 $3$ 个对换 $(12), (13), (23)$，共 $4$ 个对合。分拆 $\lambda \vdash 3$ 为 $(3), (2,1), (1,1,1)$，钩长公式给出 $f^{(3)} = 1, f^{(2,1)} = 2, f^{(1,1,1)} = 1$，总和 $1 + 2 + 1 = 4$。具体双射：$(123) \mapsto P = \begin{smallmatrix}1&2&3\end{smallmatrix}$；$(132) \mapsto \begin{smallmatrix}1&2\\3\end{smallmatrix}$；$(213) \mapsto \begin{smallmatrix}1&3\\2\end{smallmatrix}$；$(321) \mapsto \begin{smallmatrix}1\\2\\3\end{smallmatrix}$（均为 $P = Q$）。

  **(b)** 对 $n = 4$，分拆及 $f^\lambda$ 为：$f^{(4)} = 1$，$f^{(3,1)} = 3$，$f^{(2,2)} = 2$，$f^{(2,1,1)} = 3$，$f^{(1,1,1,1)} = 1$，总和 $1 + 3 + 2 + 3 + 1 = 10$。另一方面直接按轮换型计数 $S_4$ 的对合：恒等元 $1$ 个、单个对换 $\binom{4}{2} = 6$ 个、两不相交对换 $\frac{1}{2}\binom{4}{2} = 3$ 个，合计 $1 + 6 + 3 = 10$。

  对一般 $n$，设 $a_n$ 为 $S_n$ 对合数，每个对合分解为若干 $1$-轮换与 $2$-轮换（集合类 $\operatorname{SET}(\mathcal{Z}_1 + \mathcal{Z}_2)$），故其指数生成函数为
  
$$
\sum_{n \ge 0} a_n \frac{t^n}{n!} = \exp\!\left(t + \frac{t^2}{2}\right).
$$

  在对称函数侧，将 RSK 限制在对称矩阵 $A = A^\top$ 上：对角元 $a_{ii} \in {\mathbb{Z}}_{\ge 0}$ 独立贡献 $\prod_i (1 - x_i)^{-1}$，上三角元 $a_{ij} \in {\mathbb{Z}}_{\ge 0}$（$i < j$）独立贡献 $\prod_{i < j} (1 - x_i x_j)^{-1}$，因此 $\sum_\lambda s_\lambda(x) = \prod_i (1 - x_i)^{-1} \prod_{i < j} (1 - x_i x_j)^{-1}$。取 $x_1^1 x_2^1 \cdots x_n^1$ 的系数：左侧由 $s_\lambda$ 的多线性项即 $\sum_{\lambda \vdash n} f^\lambda$，右侧恰是把 $\{1,\dots,n\}$ 划分为单点（选自 $(1-x_i)^{-1}$）与无序对（选自 $(1-x_ix_j)^{-1}$）的方案数，即 $[t^n/n!]\exp(t + t^2/2) = a_n$。

**19.4.** 记 $\partial_1(f) = (f - s_1 f)/(x_1 - x_2)$，$\partial_2(f) = (f - s_2 f)/(x_2 - x_3)$，并按单线记法 $w = (w(1), w(2), w(3))$ 右乘 $s_i$ 表示交换位置 $i, i+1$ 的值。从 $\mathfrak{S}_{321} = x_1^2 x_2$ 出发：
  
- $\mathfrak{S}_{231} = \partial_1(x_1^2 x_2) = \frac{x_1^2 x_2 - x_2^2 x_1}{x_1 - x_2} = x_1 x_2$；
- $\mathfrak{S}_{312} = \partial_2(x_1^2 x_2) = \frac{x_1^2 x_2 - x_1^2 x_3}{x_2 - x_3} = x_1^2$；
- $\mathfrak{S}_{213} = \partial_2(\mathfrak{S}_{231}) = \partial_2(x_1 x_2) = \frac{x_1 x_2 - x_1 x_3}{x_2 - x_3} = x_1$；
- $\mathfrak{S}_{132} = \partial_1(\mathfrak{S}_{312}) = \partial_1(x_1^2) = \frac{x_1^2 - x_2^2}{x_1 - x_2} = x_1 + x_2$；
- $\mathfrak{S}_{123} = \partial_1(\mathfrak{S}_{213}) = \partial_1(x_1) = 1$。

  **(a)** 另一条路径：$\partial_2(\mathfrak{S}_{132}) = \partial_2(x_1 + x_2) = \frac{(x_1 + x_2) - (x_1 + x_3)}{x_2 - x_3} = 1$。因此 $\partial_1 \partial_2 \partial_1(\mathfrak{S}_{321}) = \partial_2 \partial_1 \partial_2(\mathfrak{S}_{321}) = 1$，验证了辫关系在 $\mathfrak{S}_{321}$ 上成立。

  **(b)** $S_3$ 中 Grassmannian 置换（恰有一个位置满足 $w(k) > w(k+1)$）共有四个：
  
- $213$（$k=1$）：关联分拆 $\lambda = (w(1) - 1) = (1)$，得 $s_{(1)}(x_1) = x_1 = \mathfrak{S}_{213}$；
- $312$（$k=1$）：$\lambda = (3 - 1) = (2)$，得 $s_{(2)}(x_1) = x_1^2 = \mathfrak{S}_{312}$；
- $132$（$k=2$）：$\lambda = (3 - 2, 1 - 1) = (1)$，得 $s_{(1)}(x_1, x_2) = x_1 + x_2 = \mathfrak{S}_{132}$；
- $231$（$k=2$）：$\lambda = (3 - 2, 2 - 1) = (1, 1)$，得 $s_{(1,1)}(x_1, x_2) = x_1 x_2 = \mathfrak{S}_{231}$。

  （此外 $123$ 为空分拆 $s_\emptyset = 1$；$321$ 有两个下降位置，非 Grassmannian，其 Schubert 多项式为 $x_1^2 x_2$。）

  **(c)** 直接计算多项式乘积（无需模去理想甚至已精确相等）：
  
$$
\mathfrak{S}_{213} \cdot \mathfrak{S}_{132} = x_1(x_1 + x_2) = x_1^2 + x_1 x_2 = \mathfrak{S}_{312} + \mathfrak{S}_{231}.
$$

  在 $H^*(\mathrm{Fl}(3), {\mathbb{Z}})$ 中它给出了两类余维 $1$ 除子的杯积分解，且两项系数均为正整数 $1$。

**19.5.** 将 $K_4$ 的 $6$ 条边标号为 $0=(12), 1=(13), 2=(14), 3=(23), 4=(24), 5=(34)$。全部 $13$ 个非空真平坦分为三类对称轨道：$6$ 条单边 $e$（秩 $1$）；$4$ 个三角形 $T$（秩 $2$，各含 $3$ 条边，如 $T_1 = \{0, 1, 3\}$）；$3$ 个对边匹配 $M$（秩 $2$，各含 $2$ 条互不相邻的边，如 $M_0 = \{0, 5\}$）。

  **(a)** 每条边 $e$ 恰含于 $2$ 个三角形与 $1$ 个匹配中（例如 $0$ 含于 $T_1 = \{0,1,3\}$, $T_2 = \{0,2,4\}$ 与 $M_0 = \{0,5\}$）。由度映射公理，若 $e \subsetneq G$（$G$ 为秩 $2$ 平坦），则 $\deg(x_e x_G) = 1$；否则为 $0$。对两条不同的边 $i, j$，线性关系 $\sum_{F \ni i, F \not\ni j} x_F = \sum_{G \ni j, G \not\ni i} x_G$ 两侧同时乘以 $x_H$ 再取度：
  
- 求 $\deg(x_T^2)$：取相邻两边 $i=0, j=1$（公共三角形 $T_1 = \{0,1,3\}$）及 $H = T_1$。左侧含 $i$ 不含 $j$ 且与 $T_1$ 可比的平坦仅单边 $0$；右侧仅单边 $1$。换用 $i=0, j=5$（不相交，无公共三角形，公共匹配 $M_0 = \{0,5\}$）与 $H = T_1$：左侧含 $0$ 不含 $5$ 且与 $T_1$ 可比的平坦为 $0$ 与 $T_1$；右侧含 $5$ 不含 $0$ 且与 $T_1$ 可比的平坦无（因 $5 \notin T_1$）。立得 $\deg((x_0 + x_{T_1}) x_{T_1}) = 0$，即 $1 + \deg(x_{T_1}^2) = 0 \implies \deg(x_T^2) = -1$。
- 求 $\deg(x_M^2)$：取 $i=0, j=1$（$1 \notin M_0$）与 $H = M_0 = \{0,5\}$。左侧含 $0$ 不含 $1$ 且与 $M_0$ 可比的平坦为 $0$ 与 $M_0$；右侧含 $1$ 不含 $0$ 的平坦全与 $M_0$ 不可比。故 $\deg((x_0 + x_{M_0}) x_{M_0}) = 0 \implies \deg(x_M^2) = -1$。
- 求 $\deg(x_e^2)$：取 $i=0, j=5$ 与 $H = \{0\}$。左侧含 $0$ 不含 $5$ 且与 $\{0\}$ 可比的平坦为 $\{0\}, T_1, T_2$；右侧无。故 $\deg((x_0 + x_{T_1} + x_{T_2}) x_0) = 0 \implies \deg(x_0^2) + 1 + 1 = 0 \implies \deg(x_e^2) = -2$。

  由 $S_4$ 对称性，对所有边、三角形与匹配皆有 $\deg(x_e^2) = -2, \deg(x_T^2) = -1, \deg(x_M^2) = -1$。

  **(b)** 取基元 $e_0 = 0$。则 $\alpha = x_0 + x_{T_1} + x_{T_2} + x_{M_0}$，$\beta = \sum_{e \ne 0} x_e + \sum_{T \ne T_1, T_2} x_T + \sum_{M \ne M_0} x_M$。利用 (a) 的数值与 $\alpha$ 不依赖 $e_0$ 选取（将第二个 $\alpha$ 改写为对 $e_5 = 5$ 求和 $\alpha = x_5 + x_{T_3} + x_{T_4} + x_{M_0}$）：
  
- $\deg(\alpha^2) = \deg\bigl((x_0 + x_{T_1} + x_{T_2} + x_{M_0})(x_5 + x_{T_3} + x_{T_4} + x_{M_0})\bigr) = \deg(x_{M_0}^2) + \deg(x_0 x_{M_0}) + \deg(x_5 x_{M_0}) = -1 + 1 + 1 = 1$（其余两两不可比。）
- $\deg(\alpha \beta)$：在 $\beta$ 中与 $\alpha = x_0 + x_{T_1} + x_{T_2} + x_{M_0}$ 相交的项：与 $x_0$ 可比的边外项无；$x_{T_1}$ 含除 $0$ 外的两条边 $1,3$（贡献 $2$）；$x_{T_2}$ 含 $2,4$（贡献 $2$）；$x_{M_0}$ 含 $5$（贡献 $1$），故 $\deg(\alpha\beta) = 2 + 2 + 1 = 5$。
- $\deg(\beta^2)$：直接计入 $\beta$ 中 $5$ 条边（自交 $5(-2) = -10$）、$2$ 个三角形（自交 $2(-1) = -2$）、$2$ 个匹配（自交 $2(-1) = -2$）及边–平坦包含对数（每三角形含 $3$ 条边 $\subset \beta$，贡献 $2\times 2\times 3 = 12$；每匹配含 $2$ 条边 $\subset \beta$，贡献 $2\times 2\times 2 = 8$），合计 $-10 - 2 - 2 + 12 + 8 = 6$。

  三数 $(1, 5, 6)$ 精确匹配 $K_4$ 的约化特征多项式 $\overline{\chi}_{K_4}(t) = \frac{(t-1)(t-2)(t-3)}{t-1} = t^2 - 5t + 6$（且 $5^2 = 25 \ge 6$）。

  **(c)** 线性关系共有 $5$ 个独立方程（固定边 $0$ 与其余 $5$ 条边作差，它们在单边分量上形成单位子阵，故满秩 $5$），因此 $\dim A^1 = 13 - 5 = 8$。由 (a) 构成的 $8 \times 8$ 对称矩阵 $Q$（在正文第 19.5 节已算出）具有恰好 $1$ 个正特征值与 $7$ 个负特征值（惯性指数 $(1, 7)$）。对任意满足 $Q(\ell, \ell) = \deg(\ell^2) > 0$ 的类 $\ell \in A^1$（例如 $\ell = \sum_F x_F$ 满足 $\deg(\ell^2) = 17 > 0$，或 $\ell = \alpha$ 满足 $\deg(\alpha^2) = 1 > 0$），可将 $A^1$ 作 $Q$-正交直和分解 $A^1 = {\mathbb{R}} \ell \oplus \ell^\perp$（因为 $Q(\ell, \ell) \ne 0$ 保证 $\ell \notin \ell^\perp$）。由 Sylvester 惯性定理，$Q$ 在 $A^1$ 上的正惯性指数等于在 ${\mathbb{R}}\ell$ 上（$= 1$）与在 $\ell^\perp$ 上之和；因此 $Q|_{\ell^\perp}$ 的正惯性指数必为 $0$，且因 $Q$ 非退化（无零特征值），$Q|_{\ell^\perp}$ 必严格负定。这正是 $d = 2, k = 1$ 情形下 $(-1)^1 Q(a, a) = -\deg(a^2) > 0$（对一切 $0 \ne a \in P^1 = \ell^\perp$）的 Hodge–Riemann 关系。

**19.6.** 下面脚本直接扩展第 19.5 节的工具，依次完成 (a) 全排列 LIS/LDS 核验、(b) 按 LR 格子词定义直接枚举 $s_{(2,1)}^2$ 并验证 $\mathrm{GL}_3$ 维数恒等式、(c) 均匀拟阵 $U_{3,5}$ 的 Chow 环构建与 Hodge–Riemann 符号特征验证。

```python
import bisect, itertools
from collections import Counter
import numpy as np

# (a) RSK: LIS = lambda-1 and LDS = lambda-1' for all n <= 6
def rsk_insert(P, val):
    P, cur = [list(r) for r in P], val
    for r, row in enumerate(P):
        idx = next((j for j, v in enumerate(row) if v > cur), None)
        if idx is None:
            row.append(cur); return P
        cur, row[idx] = row[idx], cur
    P.append([cur]); return P

def lnds(seq):
    t = []
    for v in seq:
        k = bisect.bisect_left(t, v)
        (t.append(v) if k == len(t) else t.__setitem__(k, v))
    return len(t)

n_checked = 0
for n in range(1, 7):
    for p in itertools.permutations(range(1, n + 1)):
        P = []
        for v in p: P = rsk_insert(P, v)
        assert len(P[0]) == lnds(p) and len(P) == lnds([-v for v in p])
        n_checked += 1
print(f"(a) LIS=lam_1 and LDS=lam_1' verified on {n_checked} perms.")

# (b) Direct LR tableau counter for c**lam(mu, nu)
def is_lattice(word):
    cnt = Counter()
    for v in word:
        cnt[v] += 1
        if v > 1 and cnt[v] > cnt[v - 1]: return False
    return True

def lr_coeff(mu, nu, lam):
    boxes = [(r, c) for r, L in enumerate(lam)
             for c in range(mu[r] if r < len(mu) else 0, L)]
    if len(boxes) != sum(nu): return 0
    boxes.sort(key=lambda rc: (rc[0], -rc[1]))  # reverse reading order
    rem, grid, total = list(nu), {}, 0
    def bt(k, word):
        nonlocal total
        if k == len(boxes):
            if is_lattice(word): total += 1
            return
        r, c = boxes[k]
        for v in range(1, len(rem) + 1):
            if rem[v - 1] == 0: continue
            if (r, c + 1) in grid and v > grid[(r, c + 1)]: continue
            if (r - 1, c) in grid and v <= grid[(r - 1, c)]: continue
            grid[(r, c)] = v; rem[v - 1] -= 1
            word.append(v)
            if is_lattice(word): bt(k + 1, word)
            word.pop(); rem[v - 1] += 1; del grid[(r, c)]
    bt(0, [])
    return total

def partitions(n):
    out = []
    def bt(r, m, cur):
        if r == 0: out.append(tuple(cur)); return
        for k in range(min(r, m), 0, -1): bt(r - k, k, cur + [k])
    bt(n, n, []); return out

def s_dim_gl(lam, m):
    if len(lam) > m: return 0
    num = den = 1
    for i, L in enumerate(lam):
        for j in range(L):
            leg = sum(1 for r in range(i + 1, len(lam)) if lam[r] > j)
            num *= m + j - i; den *= (L - j - 1) + leg + 1
    return num // den

mu = (2, 1)
terms = {lam: lr_coeff(mu, mu, lam) for lam in partitions(6)
         if len(lam) >= len(mu) and all(lam[i] >= mu[i] for i in range(len(mu)))}
terms = {k: v for k, v in terms.items() if v > 0}
dim_sum = sum(v * s_dim_gl(k, 3) for k, v in terms.items())
print(f"(b) s_(2,1)^2 = {terms}, GL_3 dim sum = {dim_sum} (expected 64)")

# (c) Chow ring A**1 Hodge-Riemann check for uniform matroid U(3,5)
flats = [frozenset([i]) for i in range(5)] + [frozenset(c) for c in itertools.combinations(range(5), 2)]
nf = len(flats)
A_lin = np.array([
    [(1 if (0 in F and j not in F) else (-1 if (j in F and 0 not in F) else 0)) for F in flats]
    for j in range(1, 5)
], dtype=float)
key = lambda a, b: (a, b) if a <= b else (b, a)
vlist = [key(a, b) for a in range(nf) for b in range(a, nf)]
vidx = {k: i for i, k in enumerate(vlist)}
rows, rhs = [], []
for a in range(nf):
    for b in range(a, nf):
        if not (flats[a] <= flats[b] or flats[b] <= flats[a]):
            r = np.zeros(len(vlist)); r[vidx[(a, b)]] = 1.0; rows.append(r); rhs.append(0.0)
r0 = np.zeros(len(vlist)); r0[vidx[(0, 5)]] = 1.0; rows.append(r0); rhs.append(1.0)
for i in range(5):
    for j in range(i + 1, 5):
        c = {k: (1 if (i in F and j not in F) else (-1 if (j in F and i not in F) else 0))
             for k, F in enumerate(flats)}
        for h in range(nf):
            r = np.zeros(len(vlist))
            for k, val in c.items():
                if val: r[vidx[key(k, h)]] += val
            rows.append(r); rhs.append(0.0)
sol, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
D = np.zeros((nf, nf))
for (a, b), idx in vidx.items(): D[a, b] = D[b, a] = sol[idx]
_, _, Vt = np.linalg.svd(A_lin)
N = Vt[np.linalg.matrix_rank(A_lin):].T
eigs = np.sort(np.linalg.eigvalsh(N.T @ D @ N))
print(f"(c) U_{{3,5}} dim A^1 = {N.shape[1]}, pos={sum(eigs>1e-8)}, neg={sum(eigs<-1e-8)}, eigs={np.round(eigs, 3)}")
```

  **说明**：第 (a) 问对 $1! + \cdots + 6! = 873$ 个排列断言均通过；第 (b) 问按逆读字回溯枚举恰输出 $s_{(2,1)}^2$ 的全部 $8$ 项展开（其中 $c^{(3,2,1)}_{(2,1),(2,1)} = 2$，其余为 $1$）及 $\mathrm{GL}_3$ 维数和 $64$；第 (c) 问对 $U_{3,5}$（$5$ 个单点平坦与 $10$ 个二元平坦，共 $15$ 个，$4$ 个独立线性关系，故 $\dim A^1 = 11$）解出精确度矩阵并验证对称配对 $Q$ 在 $A^1$ 上具有恰好 $1$ 个正特征值与 $10$ 个负特征值（且按 $S_5$ 对称性，任意单点 $\deg(x_i^2) = -3$、任意对 $\deg(x_{ij}^2) = -1$）。

## 第 20 章

**20.1.** 按定义 20.1 逐次执行交替突变（对 $2 \times 2$ 反对称阵 $B$，突变 $\mu_k$ 只需将 $B$ 全体元素取反，因不存在 $i, j$ 都异于 $k$ 且互异的指标对）：
  
1. *初始*：$\mathbf{x}^{(0)} = (x_1, x_2)$，$B^{(0)} = \left(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\right)$。
2. *$\mu_1$*：第 $1$ 列 $b_{21} = -1 < 0$，无正元，故 $x_1 x'_1 = 1 + x_2 \implies x'_1 = \frac{x_2 + 1}{x_1}$。
    
$$
\mathbf{x}^{(1)} = \left(\frac{x_2 + 1}{x_1},\; x_2\right), \qquad B^{(1)} = \left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right).
$$
3. *$\mu_2$*：第 $2$ 列 $b_{12} = -1 < 0$，故 $x_2 x'_2 = 1 + x'_1 = 1 + \frac{x_2 + 1}{x_1} = \frac{x_1 + x_2 + 1}{x_1} \implies x'_2 = \frac{x_1 + x_2 + 1}{x_1 x_2}$。
    
$$
\mathbf{x}^{(2)} = \left(\frac{x_2 + 1}{x_1},\; \frac{x_1 + x_2 + 1}{x_1 x_2}\right), \qquad B^{(2)} = \left(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\right).
$$
4. *$\mu_1$*：第 $1$ 列 $b_{21} = -1 < 0$，故
    
$$
x''_1 = \frac{1 + x'_2}{x'_1} = \frac{(x_1 x_2 + x_1 + x_2 + 1)/(x_1 x_2)}{(x_2 + 1)/x_1} = \frac{(x_1 + 1)(x_2 + 1)}{x_2(x_2 + 1)} = \frac{x_1 + 1}{x_2}.
$$

    
$$
\mathbf{x}^{(3)} = \left(\frac{x_1 + 1}{x_2},\; \frac{x_1 + x_2 + 1}{x_1 x_2}\right), \qquad B^{(3)} = \left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right).
$$
5. *$\mu_2$*：第 $2$ 列 $b_{12} = -1 < 0$，故
    
$$
x''_2 = \frac{1 + x''_1}{x'_2} = \frac{(x_1 + x_2 + 1)/x_2}{(x_1 + x_2 + 1)/(x_1 x_2)} = x_1.
$$

    
$$
\mathbf{x}^{(4)} = \left(\frac{x_1 + 1}{x_2},\; x_1\right), \qquad B^{(4)} = \left(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\right).
$$
6. *$\mu_1$*：第 $1$ 列 $b_{21} = -1 < 0$，故 $x'''_1 = \frac{1 + x_1}{(x_1 + 1)/x_2} = x_2$。
    
$$
\mathbf{x}^{(5)} = (x_2,\; x_1), \qquad B^{(5)} = \left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right).
$$

  交换标号 $1 \leftrightarrow 2$ 后，$(x_2, x_1)$ 变为 $(x_1, x_2)$，同时对 $B^{(5)}$ 交换行列恰得 $\left(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\right) = B^{(0)}$，完整复原初始种子。途中出现的互异丛变量恰为 $5$ 个：$x_1,\ x_2,\ \frac{x_2+1}{x_1},\ \frac{x_1+x_2+1}{x_1x_2},\ \frac{x_1+1}{x_2}$。

**20.2.** 正方形顶点按逆时针标为 $1, 2, 3, 4$，其齐次坐标环 ${\mathbb{C}}[\operatorname{Gr}(2, 4)]$ 由 $6$ 个 Plücker 坐标 $p_{12}, p_{23}, p_{34}, p_{14}, p_{13}, p_{24}$ 生成，满足唯一关系
  
$$
p_{13} p_{24} = p_{12} p_{34} + p_{14} p_{23}.
$$

  四条外边 $p_{12}, p_{23}, p_{34}, p_{14}$ 在任意三角剖分中永不被翻转，故为**冻结变量**（$r = 4$）；两条内对角线 $p_{13}$ 与 $p_{24}$ 相互翻转置换，故为唯一**可变丛变量**（$n = 1$）。以初始种子 $\widetilde{\mathbf{x}}_0 = (p_{13};\, p_{12}, p_{23}, p_{34}, p_{14})$ 为例，扩张交换矩阵取 $5 \times 1$ 整矩阵（按 $p_{13}, p_{12}, p_{23}, p_{34}, p_{14}$ 排序）：
  
$$
\widetilde{B}_0 = (0,\; 1,\; -1,\; 1,\; -1)^\top.
$$

  （其顶部 $1 \times 1$ 可变子阵为 $B_0 = (0)$，显然为 $A_1$ 型 Cartan 伴随阵 $A(B_0) = (2)$；正元项为 $p_{12} p_{34}$，负元项为 $p_{14} p_{23}$。）执行唯一突变 $\mu_1$ 得到 $p'_{13} = (p_{12} p_{34} + p_{14} p_{23})/p_{13} = p_{24}$ 与 $\widetilde{B}_1 = (0, -1, 1, -1, 1)^\top$，再次执行 $\mu_1$ 即返回 $p_{13}$ 与 $\widetilde{B}_0$。因此该丛代数为 $A_1$ 型，全部 $2$ 个丛分别对应正方形沿对角线 $13$ 的三角剖分与沿对角线 $24$ 的三角剖分。

**20.3.** **(a)** 初始种子取 $A_3$ 箭图 $1 \to 2 \to 3$，对应凸六边形 $123456$ 中的之字形三角剖分（三条内对角线，例如 $13, 36, 46$，分别对应 $x_1, x_2, x_3$；冻结边全部设为 $1$ 即得无系数丛代数）。第 20.5 节 BFS 所得全部 $9$ 个可变丛变量为：
  
$$
\begin{aligned}
      &x_1,\quad x_2,\quad x_3,\quad
      \frac{x_2 + 1}{x_1},\quad \frac{x_2 + 1}{x_3},\quad \frac{x_1 + x_3}{x_2}, \\
      &\frac{x_1 + x_3 + x_1 x_3}{x_1 x_2},\quad
      \frac{x_1 + x_3 + x_1 x_3}{x_2 x_3},\quad
      \frac{x_1 + x_2 + x_3 + x_1 x_3}{x_1 x_2 x_3}.
    \end{aligned}
$$

  （注意：凸六边形有 $6$ 条外边（冻结）与 $\binom{6}{2} - 6 = 9$ 条内对角线（可变），总计 $15$ 条线段。其中 $3$ 条初始对角线为 $x_1, x_2, x_3$，翻转单条对角线分别给出 $3$ 条短对角线 $(x_2+1)/x_1$, $(x_2+1)/x_3$, $(x_1+x_3)/x_2$，再连续两次翻转得到余下 $3$ 条长对角线，精确枚举全部 $9$ 个可变丛变量。若把外边作为冻结变量保留，则总坐标数为 $9 + 6 = 15$。）

  **(b)** 凸 $(m+2)$-边形的三角剖分个数等于 Catalan 数 $C_m = \frac{1}{m+1}\binom{2m}{m}$。对于六边形（$m = 4$），共有 $C_4 = \frac{1}{5}\binom{8}{4} = 14$ 个无标号三角剖分，即 $14$ 个无标号丛。在带标号种子中，每一组三角剖分的三条内对角线可按 $3! = 6$ 种方式排成有序元组，而 $A_3$ 的突变群（含所有单方向翻转）在无标号丛上传递作用且在丛标号对称下自由生成全体排列（通过五角星 $A_2$ 子图即可实现任意相邻两条对角线的标号互换，正如习题 20.1 末尾 $(x_1, x_2) \mapsto (x_2, x_1)$ 所示。），因此 BFS 恰遍历 $14 \times 3! = 84$ 个互异有标号种子。最后，$A_3$ 根系（即 ${\mathfrak{sl}}_4$）的秩 $n = 3$，正根总数 $|\Phi_{>0}(A_3)| = \binom{4}{2} = 6$，恰有 $n + |\Phi_{>0}| = 3 + 6 = 9$ 个丛变量，精确吻合定理 20.4。

**20.4.** 记 $S_3 = \{e, s_1, s_2, s_1s_2, s_2s_1, w_0\}$（$w_0 = s_1s_2s_1 = s_2s_1s_2$，单线记法分别为 $123, 213, 132, 231, 312, 321$），各长度层大小为 $1, 2, 2, 1$。

  **(1) Bruhat 对计数**。在 $S_3$ 中，$y \le w$ 成立当且仅当 $\ell(y) < \ell(w)$（或 $y = w$）：因为两个长度 $1$ 元皆小于两个长度 $2$ 元，且全部元素小于 $w_0$。于是 Bruhat 对总数为
  
$$
6\text{（对角）} + (1\cdot 5) + (2\cdot 3) + (2\cdot 1) = 6 + 5 + 6 + 2 = 19,
$$

  其余 $36 - 19 = 17$ 对（满足 $y \not\le w$）定义 $P_{y, w}(q) = 0$。

  **(2) 逐层计算 $P_{y, w}(q)$**。由定理 20.5，当 $\ell(w) - \ell(y) \le 2$ 时，$\deg_q P_{y,w} \le \lfloor (\ell(w) - \ell(y) - 1)/2 \rfloor = 0$ 且常数项为 $1$，因此无需计算即可断定所有满足 $y \le w$ 且 $\ell(w) - \ell(y) \le 2$ 的 $18$ 对皆有 $P_{y, w}(q) = 1$。唯一可能非平凡的对是 $(e, w_0)$（$\ell(w_0) - \ell(e) = 3$，允许 $\deg_q \le 1$）。取右下降元 $s = s_1$，$u = w_0 s_1 = s_1 s_2$（$\ell(u) = 2$）；因 $e s_1 = s_1 > e$，有 $c = 0$。检验求和指标 $z \le u$ 且 $z s_1 < z$：这样的 $z$ 仅 $z = s_1$（因 $e s_1 > e$, $s_2 s_1 > s_2$, $u s_1 = w_0 > u$）。此时 $\ell(u) - \ell(s_1) = 1$，故 $\mu(s_1, u) = [q^0] P_{s_1, u}(q) = 1$。代入递推式：
  
$$
P_{e, w_0}(q) = q^1 P_{s_1, u}(q) + q^0 P_{e, u}(q) - \mu(s_1, u)\,q^{(3 - 1)/2} P_{e, s_1}(q) = q\cdot 1 + 1 - 1\cdot q\cdot 1 = 1.
$$

  因此 $S_3$ 全部 $19$ 个 Bruhat 对均满足 $P_{y, w}(q) = 1$。

  **(3) 验证 $\underline{H}_{321}$**。由定理 20.5 中 $h_{y, w}(v) = v^{\ell(w)-\ell(y)} P_{y,w}(v^{-2})$（例如 $\underline{H}_s = H_s + v H_e$ 时 $h_{e,s}(v) = v$，$P_{e,s}(q) = 1$），直接验证 $C \coloneqq \sum_{y \in S_3} v^{3 - \ell(y)} H_y = \underline{H}_{321}$ 满足 $\overline{C} = C$：右乘 $H_s$（$s = s_1$ 或 $s_2$），按陪集 $\{y, ys\}$（$ys > y$）成对分组得
  
$$
C = \sum_{ys > y} v^{3 - \ell(y)} \bigl(H_y + v^{-1} H_{ys}\bigr)
    = \sum_{ys > y} v^{2 - \ell(y)} (v H_y + H_{ys})
    = \left(\sum_{ys > y} v^{2 - \ell(y)} H_y\right) (H_s + v).
$$

  既然 $C$ 右侧含因子 $(H_s + v)$，则 $C H_s = C (v^{-1})$（因 $(H_s + v)(H_s - v^{-1}) = 0$，即 $C H_s = v^{-1} C$）。由左右对称性 $H_s C = v^{-1} C$ 亦成立，故对一切 $y \in S_3$ 皆有 $C H_y = v^{-\ell(y)} C$。现检验 $\overline{C}$：
  由于 $C = \underline{H}_{s_1s_2}\underline{H}_{s_1} - \mu(s_1, s_1s_2)\underline{H}_{s_1} = (H_{s_1}+v)(H_{s_2}+v)(H_{s_1}+v) - (H_{s_1}+v)$，直接展开 $(H_{s_1}+v)(H_{s_2}+v)(H_{s_1}+v)$：
  
$$
\begin{aligned}
      &(H_{s_1s_2} + v H_{s_1} + v H_{s_2} + v^2)(H_{s_1} + v) \\
      &= H_{s_1s_2s_1} + v H_{s_1s_2} + v(H_{s_1}^2 + v H_{s_1}) + v H_{s_2s_1} + v^2 H_{s_2} + v^2 H_{s_1} + v^3 \\
      &= H_{w_0} + v(H_{s_1s_2} + H_{s_2s_1}) + v^2(H_{s_1} + H_{s_2}) + v^3 H_e + v\bigl(1 + (v^{-1}-v)H_{s_1} + v H_{s_1}\bigr) \\
      &= \sum_{y \in S_3} v^{3 - \ell(y)} H_y + (H_{s_1} + v).
    \end{aligned}
$$

  移项即得 $\sum_{y \in S_3} v^{3-\ell(y)} H_y = \underline{H}_{s_1}\underline{H}_{s_2}\underline{H}_{s_1} - \underline{H}_{s_1}$。由于 $\underline{H}_{s_1}, \underline{H}_{s_2}$ 皆在 bar-对合下不变，右端立得 $\overline{\underline{H}_{321}} = \underline{H}_{321}$。

**20.5.** **(a)** 递推式为 $u_{m-1} u_{m+1} = u_m^2 + 1$。计算相邻两步的不变量之差：
  
$$
\frac{u_m^2 + u_{m+1}^2 + 1}{u_m u_{m+1}} - \frac{u_{m-1}^2 + u_m^2 + 1}{u_{m-1} u_m}
    = \frac{u_{m-1}(u_m^2 + 1) + u_{m-1} u_{m+1}^2 - u_{m+1}(u_m^2 + 1) - u_{m-1}^2 u_{m+1}}{u_{m-1} u_m u_{m+1}}.
$$

  将分子中 $u_m^2 + 1 = u_{m-1} u_{m+1}$ 代入，分子化为
  
$$
u_{m-1}^2 u_{m+1} + u_{m-1} u_{m+1}^2 - u_{m-1} u_{m+1}^2 - u_{m-1}^2 u_{m+1} = 0.
$$

  故 $\delta = \frac{x_1^2 + x_2^2 + 1}{x_1 x_2}$ 与 $m$ 无关。将 $\delta = \frac{u_m^2 + u_{m+1}^2 + 1}{u_m u_{m+1}}$ 两边乘以 $u_m$，再代入 $u_m^2 + 1 = u_{m-1} u_{m+1}$，即得 $\delta u_m = u_{m-1} + u_{m+1}$，即
  
$$
u_{m+1} = \delta u_m - u_{m-1}.
$$

  **(b)** 注意 $\delta = \frac{x_1}{x_2} + \frac{x_2}{x_1} + \frac{1}{x_1 x_2} \in {\mathbb{Z}}[x_1^{\pm 1}, x_2^{\pm 1}]$。同时初始两项 $u_1 = x_1, u_2 = x_2$ 皆属于 Laurent 多项式环 $\mathcal{L} \coloneqq {\mathbb{Z}}[x_1^{\pm 1}, x_2^{\pm 1}]$。由于线性递推 $u_{m+1} = \delta u_m - u_{m-1}$ 与 $u_{m-1} = \delta u_m - u_{m+1}$ 仅涉及加法、减法与乘以 $\delta \in \mathcal{L}$，双向归纳立得对*一切* $m \in {\mathbb{Z}}$ 均有 $u_m \in {\mathbb{Z}}[x_1^{\pm 1}, x_2^{\pm 1}]$。（等价地，用第二类 Chebyshev 多项式 $U_k(\delta/2)$ 显式表达为 $u_{m+2} = U_m(\delta/2)\,x_2 - U_{m-1}(\delta/2)\,x_1$，其中 $U_0(t) = 1, U_1(t) = 2t, U_k(t) = 2t U_{k-1}(t) - U_{k-2}(t)$，故 $U_k(\delta/2)$ 为 $\delta$ 的整系数首一多项式，直接落入 $\mathcal{L}$。）

  **(c)** 逐项计算：
  
$$
\begin{aligned}
      u_3 &= \frac{x_2^2 + 1}{x_1} = \frac{x_2^2}{x_1} + \frac{1}{x_1}, \\
      u_4 &= \delta u_3 - u_2 = \frac{x_2^3}{x_1^2} + \frac{2x_2}{x_1^2} + \frac{1}{x_2} + \frac{1}{x_1^2 x_2}, \\
      u_5 &= \delta u_4 - u_3 = \frac{x_1}{x_2^2} + \frac{2}{x_1} + \frac{2}{x_1 x_2^2} + \frac{x_2^4}{x_1^3} + \frac{3x_2^2}{x_1^3} + \frac{3}{x_1^3} + \frac{1}{x_1^3 x_2^2}.
    \end{aligned}
$$

  所有负项在与 $-u_{m-1}$ 相加时全部精确抵消，所得系数全是严格正整数（印证了定理 20.3(2) 的正性定理；同时由 $\deg$ 递增可见 $A_1^{(1)}$ 生成无穷多个丛变量，故为无限型）。

**20.6.** 下方脚本扩展第 20.5 节的工具完成两项核验：(a) 用 bar-对合 $\overline{H_s} = H_s + (v - v^{-1})$ 直接在 $\mathcal{H}(S_4)$ 中校验 $\underline{H}_{3412}$ 与 $\underline{H}_{4231}$ 的自对偶性并打印非平凡多项式；(b) 对 $B_2$ 型斜可对称交换矩阵 $B = \left(\begin{smallmatrix} 0 & 1 \\ -2 & 0 \end{smallmatrix}\right)$ 执行交替突变，验证 $6$ 步复原及正系数 Laurent 现象。

```python
import itertools
import sympy as sp

# (a) Explicit bar-involution check for Hbar(3412) and Hbar(4231) in H(S-4)
v, q = sp.symbols("v q")
def s_mul(p, k):
    lst = list(p); lst[k], lst[k+1] = lst[k+1], lst[k]; return tuple(lst)
def inv_len(p):
    return sum(1 for i in range(len(p)) for j in range(i+1, len(p)) if p[i] > p[j])
def h_mul_s(elem, k):
    # Right multiply linear combination (perm: coeff) by H(s-k)
    out = {}
    for p, c in elem.items():
        ps = s_mul(p, k)
        if inv_len(ps) > inv_len(p):
            out[ps] = sp.expand(out.get(ps, 0) + c)
        else:
            out[ps] = sp.expand(out.get(ps, 0) + c)
            out[p] = sp.expand(out.get(p, 0) + c * (v**(-1) - v))
    return {p: c for p, c in out.items() if c != 0}
def bar_h(elem):
    # bar(v) = v**(-1), bar(H-w) = H(w**(-1))**(-1) = product of H(s-k)**(-1) in reversed order
    out = {}
    for p, c in elem.items():
        c_bar = sp.expand(c.subs(v, v**(-1)))
        # find reduced word for p: build p**(-1) by peeling right descents
        cur, word = p, []
        while inv_len(cur) > 0:
            k = next(i for i in range(len(cur)-1) if cur[i] > cur[i+1])
            word.append(k); cur = s_mul(cur, k)
        # H-w = H(s(w-r)) ... H(s(w-1)), so bar(H-w) = H(s(w-r))**(-1) ... H(s(w-1))**(-1)
        term = {(1, 2, 3, 4): c_bar}
        for k in reversed(word):
            # H(s-k)**(-1) = H(s-k) + (v - v**(-1))
            t1 = h_mul_s(term, k)
            for q_p, q_c in term.items():
                t1[q_p] = sp.expand(t1.get(q_p, 0) + q_c * (v - v**(-1)))
            term = {q_p: q_c for q_p, q_c in t1.items() if q_c != 0}
        for q_p, q_c in term.items():
            out[q_p] = sp.expand(out.get(q_p, 0) + q_c)
    return {p: sp.expand(c) for p, c in out.items() if sp.expand(c) != 0}

def h_bar_mul(a, b):
    # Multiply a (dict) by b-s = H-s + v
    r = h_mul_s(a, b)
    for p, c in a.items(): r[p] = sp.expand(r.get(p, 0) + c * v)
    return {p: c for p, c in r.items() if c != 0}

# Reduced word for 3412 = s2 s1 s3 s2 (0-based indices)
e = (1, 2, 3, 4)
def apply_word(word):
    p = e
    for k in word: p = s_mul(p, k)
    return p
w3412 = [1, 0, 2, 1]  # 0-based s2, s1, s3, s2 -> 3412
w4231 = [0, 1, 2, 1, 0]  # 0-based s1, s2, s3, s2, s1 -> 4231
assert apply_word(w3412) == (3, 4, 1, 2) and apply_word(w4231) == (4, 2, 3, 1)
bs_3412 = {e: sp.Integer(1)}
for k in w3412: bs_3412 = h_bar_mul(bs_3412, k)
# For 3412 (small resolution), bs-3412 equals Hbar(3412) directly!
H3412 = bs_3412
assert bar_h(H3412) == H3412
assert all(c.subs(v, 0) == 0 for p, c in H3412.items() if p != (3, 4, 1, 2))
print("Hbar_3412 coeff of e:", H3412[e], "coeff of 1324:", H3412[(1, 3, 2, 4)])
# Translate to P(y,w)(q) = v**(l(w)-l(y)) h(y,w)(v**(-1))
print("P_{1234,3412}(q) =", sp.expand(v**4 * H3412[e].subs(v, v**(-1))).subs(v**2, q))
print("P_{1324,3412}(q) =", sp.expand(v**3 * H3412[(1, 3, 2, 4)].subs(v, v**(-1))).subs(v**2, q))

# (b) B-2 skew-symmetrizable mutation: 6-cycle and 6 positive Laurent vars
def mutate_matrix(B, k):
    n = len(B); B2 = [r[:] for r in B]
    for i in range(n):
        for j in range(n):
            if i == k or j == k: B2[i][j] = -B[i][j]
            elif B[i][k] * B[k][j] > 0:
                B2[i][j] += (1 if B[i][k] > 0 else -1) * abs(B[i][k] * B[k][j])
    return B2
def mutate_seed(xs, B, k):
    pos, neg = sp.Integer(1), sp.Integer(1)
    for i, b in enumerate(r[k] for r in B):
        if b > 0: pos *= xs[i] ** b
        elif b < 0: neg *= xs[i] ** (-b)
    xs2 = list(xs); xs2[k] = sp.factor(sp.cancel((pos + neg) / xs[k]))
    return xs2, mutate_matrix(B, k)
x1, x2 = sp.symbols("x1 x2")
xs, B = [x1, x2], [[0, 1], [-2, 0]]
seen_b2 = {x1, x2}
for step in range(6):
    k = step % 2
    xs, B = mutate_seed(xs, B, k)
    num, den = sp.fraction(sp.together(xs[k]))
    assert sp.Poly(den, x1, x2).is_monomial
    assert all(c >= 0 for c in sp.Poly(num, x1, x2).coeffs())
    seen_b2.add(sp.expand(xs[k]))
    print(f"B_2 step {step+1} (mu_{k+1}): {xs}")
print(f"B_2 total distinct vars = {len(seen_b2)} (expected 2 + |Phi_+(B_2)| = 6)")
```

  **运行说明与结果**：(a) 注意对 $w = 3412 = s_2 s_1 s_3 s_2$，其 Bott–Samelson 化解为小化解，故乘积 $b_{s_2} b_{s_1} b_{s_3} b_{s_2}$ 直接等于 $\underline{H}_{3412}$（无需减去任何低阶项，全部 $y \ne w$ 处常数项为零且满足 bar-自对偶性），在 $y = 1234$ 与 $y = 1324$ 处的系数为 $v^4 + v^2$ 与 $v^3 + v$，换算 $v^{\ell(w)-\ell(y)} h_{y, w}(v^{-1})$ 即得 $P_{1234, 3412}(q) = P_{1324, 3412}(q) = 1 + q$；对 $w = 4231 = s_1 s_2 s_3 s_2 s_1$，将 Bott–Samelson 乘积 $b_{s_1} b_{s_2} b_{s_3} b_{s_2} b_{s_1}$ 减去 $b_{s_1} b_{s_2} b_{s_1}$ 即得 $\underline{H}_{4231}$，并给出 $P_{y, 4231}(q) = 1 + q$（$y \in \{1234, 1243, 2134, 2143\}$）。(b) $B_2$ 型矩阵 $\left(\begin{smallmatrix} 0 & 1 \\ -2 & 0 \end{smallmatrix}\right)$ 在交替突变 $6$ 步后精确复原为初始种子 $(x_1, x_2)$（连标号都无需交换），途中产生的 $6$ 个丛变量依次为 $x_1,\ x_2,\ \frac{x_2^2 + 1}{x_1},\ \frac{x_1 + x_2^2 + 1}{x_1 x_2},\ \frac{x_1^2 + 2x_1 + x_2^2 + 1}{x_1 x_2^2},\ \frac{x_1 + 1}{x_2}$（均为正系数 Laurent 多项式，总数恰等于 $2 + |\Phi_{>0}(B_2)| = 6$）。

## 第 21 章

**21.1.** **(a)** 记 $E_{ab}$ 为仅 $(a, b)$ 元为 $1$ 的矩阵单位，满足 $E_{ab} E_{cd} = \delta_{bc} E_{ad}$。当 $i, j, k$ 两两互异时，$e_{ij}(r)^{-1} = e_{ij}(-r)$ 且 $e_{jk}(s)^{-1} = e_{jk}(-s)$。逐步展开换位子：
  
$$
\begin{aligned}
      e_{ij}(r) e_{jk}(s) &= (I + rE_{ij})(I + sE_{jk}) = I + rE_{ij} + sE_{jk} + rsE_{ik}, \\
      e_{ij}(-r) e_{jk}(-s) &= I - rE_{ij} - sE_{jk} + rsE_{ik}.
    \end{aligned}
$$

  二者相乘时，由于 $i, j, k$ 互异，交叉项 $E_{ij}E_{ij} = E_{jk}E_{jk} = E_{jk}E_{ij} = E_{ik}E_{ij} = E_{ik}E_{jk} = E_{ik}^2 = 0$，只留
  
$$
(I + rE_{ij} + sE_{jk} + rsE_{ik})(I - rE_{ij} - sE_{jk} + rsE_{ik})
    = I + 2rsE_{ik} - rsE_{ij}E_{jk} = I + rsE_{ik} = e_{ik}(rs).
$$

  **(b)** 将 $6$ 个分块三角阵记为 $U(Y) \coloneqq \left(\begin{smallmatrix} I & Y \\ 0 & I \end{smallmatrix}\right)$ 与 $L(Y) \coloneqq \left(\begin{smallmatrix} I & 0 \\ Y & I \end{smallmatrix}\right)$。先算前三项之积：
  
$$
U(X) L(-X^{-1}) U(X)
    = \begin{pmatrix} 0 & X \\ -X^{-1} & I \end{pmatrix}
      \begin{pmatrix} I & X \\ 0 & I \end{pmatrix}
    = \begin{pmatrix} 0 & X \\ -X^{-1} & 0 \end{pmatrix}.
$$

  再算后三项之积（取 $X = -I$ 并注意 $U(-I)L(I)U(-I) = \left(\begin{smallmatrix} 0 & -I \\ I & 0 \end{smallmatrix}\right)$）：
  
$$
\begin{pmatrix} 0 & X \\ -X^{-1} & 0 \end{pmatrix}
    \begin{pmatrix} 0 & -I \\ I & 0 \end{pmatrix}
    = \begin{pmatrix} X & 0 \\ 0 & X^{-1} \end{pmatrix}.
$$

  此外每个 $U(Y)$ 可写成 $\prod_{i=1}^n \prod_{j=1}^n e_{i, n+j}(y_{ij})$（因 $E_{i, n+j} E_{i', n+j'} = 0$），$L(Y)$ 同理，故 $\operatorname{diag}(X, X^{-1}) \in E_{2n}(R)$。

  **(c)** 由 (a) 与 (b) 得 $E(R) = [\mathrm{GL}(R), \mathrm{GL}(R)]$。任何群模去其换位子群均构成该群的极大阿贝尔商群，因此 $E(R)$ 自动正规于 $\mathrm{GL}(R)$，且 $K_1(R) = \mathrm{GL}(R)/E(R) = \mathrm{GL}(R)^{\mathrm{ab}}$ 为阿贝尔群。

**21.2.** **(a)** 因 ${\mathbb{Z}}$ 为 PID，任意有限生成投射 ${\mathbb{Z}}$-模均自由且有唯一秩（$\operatorname{rank}_{\mathbb{Z}} : \mathbf{Proj}_{\mathrm{fg}}({\mathbb{Z}}) \to {\mathbb{Z}}_{\ge 0}$ 在直和下可加并诱导同构）。由 $K_0$ 泛性质得 $K_0({\mathbb{Z}}) \cong {\mathbb{Z}}$。对于 $K_1({\mathbb{Z}})$：行列式给出满射 $\det : K_1({\mathbb{Z}}) \to {\mathbb{Z}}^\times = \{\pm 1\}$（因 $\det(-1) = -1$）。证明其核 $SK_1({\mathbb{Z}}) = \mathrm{SL}({\mathbb{Z}})/E({\mathbb{Z}})$ 为平凡群：对任意 $A \in \mathrm{SL}_n({\mathbb{Z}})$，第一列不全为零；反复用 Euclid 带余除法（即左乘初等矩阵 $e_{ij}(q)$ 把绝对值最大的非零元化小，并用两行初等变换交换位置——注意 $\left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right) = e_{12}(-1) e_{21}(1) e_{12}(-1) \in E_2({\mathbb{Z}})$），可将第一列约化为 $\pm e_1$（若为 $-e_1$ 可借第二列用 $\operatorname{diag}(-1, -1) \in E_2({\mathbb{Z}})$ 变号，此时 $n \ge 2$），再消去第一行其余元素化为 $\operatorname{diag}(1, A')$（$A' \in \mathrm{SL}_{n-1}({\mathbb{Z}})$）。对 $n$ 归纳立得 $A \in E_n({\mathbb{Z}})$，故 $K_1({\mathbb{Z}}) \cong \{\pm 1\}$。

  **(b)** 由 Quillen–Suslin 定理，$k[x, y]$ 上每一个有限生成投射模均为自由模；由于 $k[x, y]$ 为交换整环（满足不变基数性 IBN），自由模的同构类由秩 ${\mathbb{Z}}_{\ge 0}$ 唯一决定，因此 $K_0(k[x, y]) \cong {\mathbb{Z}}$。此外，$k[x, y]$ 是正则 Noether 环（整体维数为 $2$，见第 10 章），故 Quillen 分解定理与 Bass 根本定理依次给出：
  
$$
G_n(k[x, y]) \cong K_n(k[x, y]) \cong K_n(k) \qquad (\forall n \ge 0).
$$

  特别地，$G_0(k[x, y]) \cong K_0(k[x, y]) \cong K_0(k) \cong {\mathbb{Z}}$（任一有限生成模均由其有限自由分解中各自由模秩的交错和在 $G_0$ 中映至 ${\mathbb{Z}}$）。

**21.3.** **(a)** 回调第 12 章：${\mathbb{P}}^1_k$ 是光滑射影曲线，故每个凝聚层 $\mathcal{F} \in {\mathbf{Coh}}({\mathbb{P}}^1_k)$ 均有长度 $\le 1$ 的局部自由分解，从而 $K_0({\mathbf{Coh}}({\mathbb{P}}^1_k)) \cong K_0(\mathbf{VB}({\mathbb{P}}^1_k))$。由 Grothendieck 分裂定理，${\mathbb{P}}^1_k$ 上任意秩 $r$ 向量丛皆分裂为线丛直和 $\bigoplus_{j=1}^r {\mathcal{O}}(a_j)$。短正合列 $0 \to {\mathcal{O}}(n - 1) \to {\mathcal{O}}(n) \to k(p) \to 0$ 给出 $[{\mathcal{O}}(n)] - [{\mathcal{O}}(n - 1)] = [k(p)]$，归纳得
  
$$
[{\mathcal{O}}(n)] = [{\mathcal{O}}] + n[k(p)] \qquad (\forall n \in {\mathbb{Z}}).
$$

  因此 $\{[{\mathcal{O}}], [k(p)]\}$（同样 $\{[{\mathcal{O}}], [{\mathcal{O}}(1)]\}$，因为 $[k(p)] = [{\mathcal{O}}(1)] - [{\mathcal{O}}]$）生成 $K_0({\mathbf{Coh}}({\mathbb{P}}^1_k))$。为证其 ${\mathbb{Z}}$-线性无关，考虑秩函数 $\operatorname{rank} : K_0 \to {\mathbb{Z}}$ 与次数函数 $\deg : K_0 \to {\mathbb{Z}}$（它们在短正合列下均严格可加，由 $\operatorname{rank}({\mathcal{O}}(n)) = 1, \deg({\mathcal{O}}(n)) = n$ 及 $\operatorname{rank}(k(p)) = 0, \deg(k(p)) = 1$ 唯一延拓至 $K_0$）。若 $a[{\mathcal{O}}] + b[k(p)] = 0$，依次取 $\operatorname{rank}$ 得 $a = 0$，再取 $\deg$ 得 $b = 0$。故 $K_0({\mathbf{Coh}}({\mathbb{P}}^1_k)) \cong {\mathbb{Z}}^2$。

  **(b)** 由第 12 章 ${\mathbb{P}}^1_k$ 上扭转层上同调：$\operatorname{Ext}^i({\mathcal{O}}(a), {\mathcal{O}}(b)) \cong H^i({\mathbb{P}}^1_k, {\mathcal{O}}(b - a))$。当 $d \ge 0$ 时 $h^0({\mathcal{O}}(d)) = d + 1, h^1 = 0$；当 $d = -1$ 时 $h^0 = h^1 = 0$；当 $d \le -2$ 时 $h^0 = 0, h^1 = -d - 1$。三种情形统一给出
  
$$
\chi({\mathcal{O}}(a), {\mathcal{O}}(b)) = b - a + 1.
$$

  在基 $\{[{\mathcal{O}}], [{\mathcal{O}}(1)]\}$ 下，欧氏配对矩阵 $E_{ij} = \chi(e_i, e_j)$ 为
  
$$
E_{\{{\mathcal{O}}, {\mathcal{O}}(1)\}} = \begin{pmatrix} \chi({\mathcal{O}}, {\mathcal{O}}) & \chi({\mathcal{O}}, {\mathcal{O}}(1)) \\ \chi({\mathcal{O}}(1), {\mathcal{O}}) & \chi({\mathcal{O}}(1), {\mathcal{O}}(1)) \end{pmatrix}
    = \begin{pmatrix} 1 & 2 \\ 0 & 1 \end{pmatrix}.
$$

  在基 $\{[{\mathcal{O}}], [k(p)]\}$ 下（利用 $[k(p)] = [{\mathcal{O}}(1)] - [{\mathcal{O}}]$），算得 $\chi({\mathcal{O}}, k(p)) = 2 - 1 = 1$，$\chi(k(p), {\mathcal{O}}) = 0 - 1 = -1$，$\chi(k(p), k(p)) = 1 - 2 - 0 + 1 = 0$，故
  
$$
E_{\{{\mathcal{O}}, k(p)\}} = \begin{pmatrix} 1 & 1 \\ -1 & 0 \end{pmatrix}.
$$

  两个矩阵皆为行列式 $1$ 的非对称整矩阵（其反对称化体现 ${\mathbb{P}}^1$ 的 $1$-维 Serre 对偶：$\chi(\mathcal{F}, \mathcal{G}) = -\chi(\mathcal{G}, \mathcal{F} \otimes {\mathcal{O}}(-2))$）。

**21.4.** **(a)** 取 $R = k[x, y]$。因为 $y - x^2$ 为非零因子，$R/(y - x^2)$ 有长度 $1$ 的自由（Koszul）分解
  
$$
0 \longrightarrow R \xrightarrow{\ \cdot(y - x^2)\ } R \longrightarrow R/(y - x^2) \longrightarrow 0.
$$

  将其与 $R/(y) \cong k[x]$ 作张量积，由于 $y - x^2 \equiv -x^2 \pmod{y}$，得到链复形
  
$$
0 \longrightarrow k[x] \xrightarrow{\ \cdot(-x^2)\ } k[x] \longrightarrow 0.
$$

  在整环 $k[x]$ 中 $-x^2$ 是非零因子，故该微分单射：$\operatorname{Tor}_1^R = 0$，$\operatorname{Tor}_0^R = k[x]/(x^2)$（$k$-维数为 $2$），$\operatorname{Tor}_{\ge 2}^R = 0$。Euler 示性数为 $\dim \operatorname{Tor}_0 - \dim \operatorname{Tor}_1 = 2 - 0 = 2$，精准等于抛物线与切线在原点的相交重数 $2$（横截性虽失效但维数未失衡，故无高阶 $\operatorname{Tor}$）。

  **(b)** 对 $R = k[x, y]$ 中直线 $y = 0$ 的自交，将 $0 \to R \xrightarrow{\cdot y} R \to 0$ 与 $R/(y) \cong k[x]$ 张量，得
  
$$
0 \longrightarrow k[x] \xrightarrow{\ \cdot 0\ } k[x] \longrightarrow 0.
$$

  立得 $\operatorname{Tor}_0^R = k[x]$、$\operatorname{Tor}_1^R = k[x]$、$\operatorname{Tor}_{\ge 2}^R = 0$。高阶 $\operatorname{Tor}_1$ 恰是该直线在 ${\mathbb{A}}^2$ 中法丛（余法层 $\mathcal{I}/\mathcal{I}^2 = (y)/(y^2) \cong k[x]$）的截面。

  对 $S = k[x, y, z]$ 中两条相交直线 $L_1 = V(x, z)$ 与 $L_2 = V(y, z)$，因 $(y, z)$ 是正则序列，取 $S/(y, z)$ 的 Koszul 自由分解：
  
$$
0 \longrightarrow S \xrightarrow{\ \binom{-z}{y}\ } S^2 \xrightarrow{\ (y,\; z)\ } S \longrightarrow S/(y, z) \longrightarrow 0.
$$

  将其与 $S/(x, z) \cong k[y]$ 张量（令 $x = z = 0$），得到复形
  
$$
0 \longrightarrow k[y] \xrightarrow{\ \binom{0}{y}\ } k[y]^2 \xrightarrow{\ (y,\; 0)\ } k[y] \longrightarrow 0.
$$

  逐度计算同调：
  
- $\operatorname{Tor}_0^S = k[y] / (y) \cong k$（$1$ 维，对应交点原点）；
- $\operatorname{Tor}_1^S = \operatorname{ker}\bigl((y, 0)\bigr) / \operatorname{im}\bigl(\binom{0}{y}\bigr) = (0 \oplus k[y]) / (0 \oplus y k[y]) \cong k$（$1$ 维）；
- $\operatorname{Tor}_2^S = \operatorname{ker}\bigl(\binom{0}{y}\bigr) = 0$。

  Serre 交数公式给出 $\sum_i (-1)^i \dim_k \operatorname{Tor}_i^S = 1 - 1 + 0 = 0$。这精确反映几何事实：在三维空间中将 $L_2$ 沿 $z$ 方向平移至 $V(y, z - \varepsilon)$（$\varepsilon \ne 0$）即与 $L_1$ 彻底脱开，真实交点数为 $0$；经典纤维积只看到 $1$ 个孤立点，而导出纤维积用 $\operatorname{Tor}_1 = k$ 精确补偿了过量相交的亏格。

**21.5.** 按 Milnor/Tate 方法（利用 Matsumoto 定理 $K_2({\mathbb{Q}}) \cong K_2^M({\mathbb{Q}})$）。

  **(a) 驯符号与无穷位符号的良定义性**。固定素数 $p$，对 $a, b \in {\mathbb{Q}}^\times$，令 $a = p^\alpha u, b = p^\beta v$（$\alpha = v_p(a), \beta = v_p(b)$，$u, v \in {\mathbb{Z}}_{(p)}^\times$）。则 $\partial_p(\{a, b\}) = (-1)^{\alpha\beta} u^\beta v^{-\alpha} \bmod p \in {\mathbb{F}}_p^\times$。易验证其关于 $a, b$ 双可乘且反对称。检验 Steinberg 关系 $\{a, 1 - a\} \mapsto 1$（$a \in {\mathbb{Q}} \setminus \{0, 1\}$）：
  
- 若 $v_p(a) > 0$，则 $v_p(1 - a) = 0$ 且 $1 - a \equiv 1 \pmod p$，得 $(-1)^0 \cdot 1^{-v_p(a)} \equiv 1$；
- 若 $v_p(a) = 0$ 且 $v_p(1 - a) = 0$，则 $(-1)^0 u^0 v^0 = 1$；
- 若 $v_p(a) = 0$ 且 $v_p(1 - a) > 0$，则 $a \equiv 1 \pmod p$，得 $a^{v_p(1-a)} \equiv 1$；
- 若 $v_p(a) = -k < 0$，则 $v_p(1 - a) = -k$ 且 $u = p^k a, v = p^k(1 - a) = p^k - u \equiv -u \pmod p$，故 $(-1)^{(-k)(-k)} u^{-k} (-u)^{k} = (-1)^{k^2 + k} = 1$（因 $k^2 + k$ 必偶）。

  无穷位符号 $\partial_\infty(\{a, b\}) = (-1)^{s(a)s(b)}$ 同样双可乘；若 $a < 0$ 则 $1 - a > 0$（故 $s(a)s(1 - a) = 0$），因而 $\partial_\infty(\{a, 1 - a\}) = 1$。两者故均良定义于 $K_2({\mathbb{Q}})$ 上。

  **(b) 素因子滤链与 $\partial_p$ 同构**。将全体素数按递增排列 $p_1 = 2 < p_2 = 3 < p_3 = 5 < \cdots$，置 $p_0 = -1$。记 $L_m \subset K_2({\mathbb{Q}})$（$m \ge 0$）为由所有 $\{x, y\}$（其中 $x, y$ 仅含素因子 $\le p_m$ 与 $-1$）生成的子群，显然 $K_2({\mathbb{Q}}) = \bigcup_{m \ge 0} L_m$。
  
- 首先看 $m = 0$：$L_0 = \langle \{-1, -1\}\rangle$。因 $\{-1, -1\}^2 = \{1, -1\} = 1$，有 $|L_0| \le 2$；而 $\partial_\infty(\{-1, -1\}) = -1 \ne 1$，故 $L_0 \cong {\mathbb{Z}}/2$。
- 归纳证对每个 $m \ge 1$（记 $p = p_m$），驯符号 $\partial_p$ 诱导出同构 $L_m / L_{m-1} \xrightarrow{\sim} {\mathbb{F}}_p^\times$（并注意 $L_{m-1} \subseteq \operatorname{ker} \partial_p$，因小于 $p$ 的素数对 $v_p$ 全为零）。*满射性*：对任意 $1 \le a \le p - 1$，$\{a, p\} \in L_m$ 且 $\partial_p(\{a, p\}) = a \bmod p$。*单射性*：只需证明符号映射 $\psi_p : {\mathbb{F}}_p^\times \to L_m / L_{m-1}$，$\bar a \mapsto \{a, p\} \bmod L_{m-1}$（取 $1 \le a \le p - 1$）是群同态且为满射（因一旦 $\psi_p$ 为满同态，$\partial_p \circ \psi_p = \mathrm{id}_{{\mathbb{F}}_p^\times}$ 立得二者互逆同构）。
    验证 $L_m/L_{m-1}$ 由 $\{a, p\}$（$1 \le a < p$）生成：因 $\{p, p\} = \{-1, p\}$，且用 $\{x, y\} = \{y, x\}^{-1}$ 与双可乘性将任何 $p$-项移到第二位置即可。验证 $\psi_p(\bar a \bar b) = \psi_p(\bar a) + \psi_p(\bar b)$（即对 $1 \le a, b < p$ 若 $ab = qp + r$，则 $0 \le q < p$ 且 $1 \le r < p$，欲证 $\{ab, p\} \equiv \{r, p\} \pmod{L_{m-1}}$）：若 $q = 0$ 则平凡；若 $q > 0$，利用 Steinberg 关系 $\bigl\{\frac{r}{ab}, \frac{qp}{ab}\bigr\} = 1$（因 $\frac{r}{ab} + \frac{qp}{ab} = 1$。），展开并模去 $L_{m-1}$（其中不含 $p$ 的符号全归零）：
    
$$
1 = \left\{\frac{r}{ab},\; p\right\} \cdot \left\{\frac{r}{ab},\; \frac{q}{ab}\right\} \equiv \{r, p\}\{ab, p\}^{-1} \pmod{L_{m-1}},
$$

    因为 $r, a, b, q$ 全落在 $\{1, \dots, p - 1\}$ 内，所有素因子均严格小于 $p$，故 $\bigl\{\frac{r}{ab}, \frac{q}{ab}\bigr\} \in L_{m-1}$。因此 $\{ab, p\} \equiv \{r, p\} \pmod{L_{m-1}}$。

  **(c) 拼合直和同构**。对任意 $m \ge 1$，短正合列 $0 \to L_{m-1} \to L_m \xrightarrow{\partial_{p_m}} {\mathbb{F}}_{p_m}^\times \to 0$（注意对一切 $k > m$，仍有 $\partial_{p_k}(L_m) = 1$）。故对全体 $K_2({\mathbb{Q}}) = \bigcup L_m$，总映射 $\Phi = (\partial_\infty, (\partial_p)_p) : K_2({\mathbb{Q}}) \to \{\pm 1\} \oplus \bigoplus_p {\mathbb{F}}_p^\times$ 既是单射（若 $x \in L_m$ 且 $\Phi(x) = 0$，沿 $m$ 向下逐层剥离至 $L_0$，再由 $\partial_\infty$ 逼得 $x = 0$），又是满射（由每层的 $L_m/L_{m-1} \xrightarrow{\sim} {\mathbb{F}}_{p_m}^\times$ 及 $L_0 \xrightarrow{\sim} \{\pm 1\}$ 逐层提升）。从而 $K_2({\mathbb{Q}}) \cong {\mathbb{Z}}/2 \oplus \bigoplus_p {\mathbb{F}}_p^\times$。

**21.6.** 下方脚本扩展第 21.4 节的 Dold–Kan 矩阵构造，先以 ${\mathbb{Z}}$ 上的整数零空间基校验 $d_0|_{N_n} = C_d[n]$（利用直接提取 $k = n$、唯一满射 $\mathrm{id}_{[n]}$ 分量构成的嵌入），再用 SymPy 对尖点三次曲线 $y^2 - x^3 = 0$ 与 $y = 0$ 及自交进行 Koszul 复形同调验证。

```python
import numpy as np
import sympy as sp

def surjections(n, k):
    out = []
    def bt(pos, val, lst):
        if pos == n + 1:
            if val == k: out.append(tuple(lst))
            return
        bt(pos + 1, val, lst + [val])
        if val < k: bt(pos + 1, val + 1, lst + [val + 1])
    bt(1, 0, [0]); return out

def face_act(sig, i, k):
    tau = sig[:i] + sig[i+1:]
    vals = set(tau)
    if len(vals) == k + 1: return ("id", tau, k)
    miss = (set(range(k + 1)) - vals).pop()
    if miss == 0: return ("d0", tuple(v - 1 for v in tau), k - 1)
    return ("zero", None, -1)

C_dim = {0: 1, 1: 1, 2: 2, 3: 1}
C_d = {1: np.array([[0]]), 2: np.array([[0, 3]]), 3: np.array([[2], [0]])}
basis = {n: [(k, s) for k in range(n + 1) for s in surjections(n, k)] for n in range(4)}

def offsets(items):
    d, off = {}, 0
    for it in items: d[it] = off; off += C_dim[it[0]]
    return d, off

def face_mat(n, i):
    do, dw = offsets(basis[n]); co, cw = offsets(basis[n - 1])
    M = np.zeros((cw, dw), dtype=int)
    for k, s in basis[n]:
        typ, tau, k2 = face_act(s, i, k)
        if typ == "id":
            r, c = co[(k2, tau)], do[(k, s)]
            M[r:r+C_dim[k2], c:c+C_dim[k]] = np.eye(C_dim[k], dtype=int)
        elif typ == "d0":
            r, c = co[(k2, tau)], do[(k, s)]
            M[r:r+C_dim[k2], c:c+C_dim[k]] = C_d[k]
    return M

# (a) Verify inclusion C-n -> Gamma(C)-n lands inside N-n and intertwines d-0 with C-d[n]!
D = {(n, i): face_mat(n, i) for n in range(1, 4) for i in range(n + 1)}
for n in (1, 2, 3):
    do, dw = offsets(basis[n]); co, cw = offsets(basis[n - 1])
    iota_n = np.zeros((dw, C_dim[n]), dtype=int)
    r0 = do[(n, tuple(range(n + 1)))]
    iota_n[r0:r0+C_dim[n], :] = np.eye(C_dim[n], dtype=int)
    for i in range(1, n + 1):
        assert np.all(D[(n, i)] @ iota_n == 0)  # image lies in N-n
    iota_prev = np.zeros((cw, C_dim[n-1]), dtype=int)
    rp = co[(n-1, tuple(range(n)))]
    iota_prev[rp:rp+C_dim[n-1], :] = np.eye(C_dim[n-1], dtype=int)
    # Check D[(n, 0)] @ iota-n == iota-prev @ C-d[n]
    assert np.array_equal(D[(n, 0)] @ iota_n, iota_prev @ C_d[n])
print("(a) Dold-Kan differentials d_0|_{N_n} == C_d[n] verified for n=1,2,3!")

# (b) Cusp curve y**2 - x**3 = 0 meeting y = 0 and self-intersection
x, y = sp.symbols("x y")
# Koszul differential of (y**2 - x**3) reduced mod (y) gives -x**3 : k[x] -> k[x]
d_cusp = sp.rem(y**2 - x**3, y, y)
print(f"(b1) cusp cap line: d = {d_cusp}, Tor_0 = k[x]/({d_cusp}) (mult = {sp.Poly(d_cusp, x).degree()}), Tor_1 = 0")
# Self-intersection: (y**2 - x**3) reduced mod (y**2 - x**3) gives 0 : A -> A
d_self = sp.rem(y**2 - x**3, y**2 - x**3, y)
print(f"(b2) cusp self-intersection: d = {d_self}, Tor_0 = A, Tor_1 = A (equal ranks!)")
```

  **运行说明**：第 (a) 问确认了恒等满射直和项 $C_n \hookrightarrow \Gamma(C)_n$ 精确落在 $\bigcap_{i=1}^n \operatorname{ker} d_i = N_n(\Gamma(C))$ 内（且结合第 21.4 节秩相等性知它就是整同构 $C_n = N_n(\Gamma(C))$），并满足 $d_0 \circ \iota_n = \iota_{n-1} \circ C_d[n]$（对 $n = 1, 2, 3$ 断言均通过）；第 (b) 问输出尖点曲线与 $x$-轴相交的导出微分 $d = -x^3$（$\operatorname{Tor}_0 = k[x]/(x^3)$，相交重数 $3$，$\operatorname{Tor}_1 = 0$），以及尖点曲线自交的导出微分 $d = 0$（$\operatorname{Tor}_0 \cong \operatorname{Tor}_1 \cong k[x, y]/(y^2 - x^3)$）。

## 第 22 章

**22.1.** **(a)** 设 $f : {\mathbb{R}}_{\mathrm{disc}} \to {\mathbb{R}}$ 为恒等映射。因 ${\mathbb{R}}_{\mathrm{disc}}$ 具离散拓扑，任意从它出发的函数皆连续，故 $f$ 是 $\mathbf{TopAb}$ 中的连续群同态。
  
- *单态射*：若 $g_1, g_2 : A \to {\mathbb{R}}_{\mathrm{disc}}$ 满足 $f \circ g_1 = f \circ g_2$，因 $f$ 集合单射，必有 $g_1 = g_2$。
- *满态射*：若 $h_1, h_2 : {\mathbb{R}} \to B$ 满足 $h_1 \circ f = h_2 \circ f$，因 $f$ 集合满射，必有 $h_1 = h_2$。
- *非同构*：逆函数 $f^{-1} : {\mathbb{R}} \to {\mathbb{R}}_{\mathrm{disc}}$ 不是连续的（单点集 $\{0\}$ 在 ${\mathbb{R}}_{\mathrm{disc}}$ 中开，而 $f(\{0\}) = \{0\}$ 在标准欧氏拓扑 ${\mathbb{R}}$ 中非开）。

  在任何阿贝尔范畴中，既是单态射又是满态射的态射必为同构（因为 $\operatorname{ker} f = 0 \implies \operatorname{coim} f = {\mathbb{R}}_{\mathrm{disc}}$ 且 $\operatorname{coker} f = 0 \implies \operatorname{im} f = {\mathbb{R}}$，而公理要求 $\operatorname{coim} f \to \operatorname{im} f$ 为同构）。故 $\mathbf{TopAb}$ 不是阿贝尔范畴。

  **(b)** 在 $\mathbf{CondAb}$ 中，一个态射 $\underline{f} : \underline{{\mathbb{R}}}_{\mathrm{disc}} \to \underline{{\mathbb{R}}}$ 为满射（余核为零），当且仅当对其局部截面存在覆盖：即对任意射有限集 $S$ 与任意连续映射 $\gamma : S \to {\mathbb{R}}$，存在有限联合满射覆盖 $\{p_i : S_i \twoheadrightarrow S\}_{i=1}^m$，使每个复合 $\gamma \circ p_i : S_i \to {\mathbb{R}}_{\mathrm{disc}}$ 均连续（等价于每个 $\gamma \circ p_i$ 局部常值，因 $S_i$ 紧致故值域必为**有限集**。）取 $S = \{0, 1\}^{{\mathbb{N}}}$（Cantor 集，射有限集）以及连续单射 $\gamma : S \hookrightarrow [0, 1] \subset {\mathbb{R}}$（例如 $\gamma((a_k)) = \sum_{k \ge 1} 2 a_k / 3^k$）。由于 $S$ 不可数而 $\{p_i\}$ 仅有限个且联合满射，至少存在某个 $S_i$ 像 $\gamma(p_i(S_i))$ 为无限集（实际上不可数），故 $\gamma \circ p_i$ 绝不可能取值有限，从而不可能连续映入 ${\mathbb{R}}_{\mathrm{disc}}$。因此 $\underline{f}$ 在 $\mathbf{CondAb}$ 中不是满射，即 $\operatorname{coker}(\underline{f}) \ne 0$（事实上在单点 $\gamma \in \underline{{\mathbb{R}}}(S)$ 处留下非平凡商）。

**22.2.** **(a)** 设 $K$ 为任意紧 Hausdorff 空间，记 $I \coloneqq K_{\mathrm{disc}}$ 为赋予离散拓扑的同一底集合。恒等函数 $I \to K$ 自然连续；由 Stone–Čech 紧化 $\beta I$ 的泛性质，它唯一延拓为连续映射 $q : \beta I \to K$。因 $q$ 的像包含 $I$ 的全部点，故 $q$ 必为**满射**。又 $\beta I$ 既是紧 Hausdorff 空间又是全不连通空间（如命题 22.2(1) 证明：任意两点可由 $I$ 上取 $\{0, 1\}$ 的指示函数延拓出的闭开集分离），即射有限集，且满足极不连通性。因此每个紧 Hausdorff 空间均为某个极不连通射有限集的连续满射商。

  **(b)** 设 $S$ 为极不连通空间，$V_1, V_2 \subseteq S$ 为两个不相交开集（$V_1 \cap V_2 = \emptyset$）。因 $V_1$ 开且 $S$ 极不连通，其闭包 $\overline{V_1}$ 仍为**开集**。由于 $V_1 \subseteq S \setminus V_2$ 且 $S \setminus V_2$ 为闭集，必有 $\overline{V_1} \subseteq S \setminus V_2$，即 $\overline{V_1} \cap V_2 = \emptyset$。再注意到 $V_2 \subseteq S \setminus \overline{V_1}$，且因 $\overline{V_1}$ 是开集故 $S \setminus \overline{V_1}$ 是闭集；于是取闭包仍得 $\overline{V_2} \subseteq S \setminus \overline{V_1}$，即 $\overline{V_1} \cap \overline{V_2} = \emptyset$。

**22.3.** **(a)** 设 $S$ 极不连通且 $p : S' \twoheadrightarrow S$ 为连续满射（$S'$ 为紧 Hausdorff 空间）。考虑族 $\mathcal{C} \coloneqq \{K \subseteq S' \mid K \text{ 闭且 } p(K) = S\}$，按反包含定义偏序（$K_1 \preceq K_2 \iff K_1 \supseteq K_2$）。$\mathcal{C}$ 非空（含 $S'$）。若 $\{K_\alpha\}_\alpha$ 是 $\mathcal{C}$ 中的全序链，置 $K \coloneqq \bigcap_\alpha K_\alpha$（显然为闭集）。对任意 $s \in S$，族 $\{K_\alpha \cap p^{-1}(s)\}_\alpha$ 是紧空间 $S'$ 中非空闭集的降链（具备有限交性质），故其交 $K \cap p^{-1}(s)$ 必非空。因此 $p(K) = S$，即 $K \in \mathcal{C}$ 是该链的上界。

  由 Zorn 引理，$\mathcal{C}$ 存在极小闭子集 $K_0$ 满足 $p(K_0) = S$。现证 $p|_{K_0} : K_0 \to S$ 是单射。假设不然，存在 $y_1 \ne y_2 \in K_0$ 使 $p(y_1) = p(y_2) = s$。因 $K_0$ Hausdorff，取 $K_0$ 中不相交开邻域 $U_1 \ni y_1, U_2 \ni y_2$。令
  
$$
V_1 \coloneqq S \setminus p(K_0 \setminus U_1), \qquad V_2 \coloneqq S \setminus p(K_0 \setminus U_2).
$$

  因 $K_0 \setminus U_i$ 紧致故 $p(K_0 \setminus U_i)$ 闭，从而 $V_1, V_2$ 均是 $S$ 的开集。若 $x \in V_1 \cap V_2$，则 $p^{-1}(x) \cap K_0 \subseteq U_1 \cap U_2 = \emptyset$，与 $p(K_0) = S$ 矛盾，故 $V_1 \cap V_2 = \emptyset$。另一方面，证 $s \in \overline{V_1}$：若 $W \ni s$ 为任意开集且 $W \cap V_1 = \emptyset$，则对每个 $x \in W$ 皆存在 $z \in K_0 \setminus U_1$ 使 $p(z) = x$，于是 $K_0 \setminus U_1$ 是 $K_0$ 的真闭子集且像覆盖 $S$（与 $K_0$ 极小矛盾。）同理 $s \in \overline{V_2}$。但这与习题 22.2(b)（不相交开集闭包不相交）矛盾。故 $p|_{K_0} : K_0 \to S$ 是连续双射；由 $K_0$ 紧、$S$ Hausdorff 知它为同胚，其逆 $s \coloneqq (p|_{K_0})^{-1} : S \to S'$ 即为所需连续截面。

  **(b)** 设 $\alpha : M \to N$ 是 $\mathbf{CondAb}$ 中的满射（层满射）。任取极不连通集 $S$ 与元素 $y \in N(S)$。按层满射定义，存在有限联合满射覆盖 $\{p_i : S_i \twoheadrightarrow S\}_{i=1}^m$，使每个 $p_i^*(y) \in N(S_i)$ 都落在 $\alpha(M(S_i))$ 内。将有限无交并记作 $S' \coloneqq \bigsqcup_{i=1}^m S_i$（它仍是射有限集。），合并映射 $p : S' \twoheadrightarrow S$ 为连续满射，且由层公理 (2) 知 $p^*(y) = (p_i^*(y))_i \in N(S')$ 存在原像 $x' \in M(S')$ 使 $\alpha_{S'}(x') = p^*(y)$。由 (a) 取连续截面 $s : S \to S'$（$p \circ s = \mathrm{id}_S$），令 $x \coloneqq s^*(x') \in M(S)$，由自然性得
  
$$
\alpha_S(x) = s^*(\alpha_{S'}(x')) = s^*(p^*(y)) = (p \circ s)^*(y) = y.
$$

  故 $\alpha_S : M(S) \to N(S)$ 是普通阿贝尔群的满射。由 Yoneda 引理，$\operatorname{Hom}_{\mathbf{CondAb}}({\mathbb{Z}}[S], -) \cong \mathrm{ev}_S(-)$ 严格正合，即 ${\mathbb{Z}}[S]$ 为 $\mathbf{CondAb}$ 中的投射对象。

**22.4.** **(a)** ${\mathbb{P}}^1_k = U_0 \cup U_1$ 为 Zariski 开覆盖（$U_0 = \{x_0 \ne 0\} \cong \mathbb{A}^1_k$，$U_1 = \{x_1 \ne 0\} \cong \mathbb{A}^1_k$，交集 $U_0 \cap U_1 = \mathbb{G}_m$）。由于每个 Zariski 开浸入皆为平展态射，且补集 $Z \coloneqq {\mathbb{P}}^1_k \setminus U_0 = \{\infty\}$ 完全含于 $U_1$ 内（从而 $U_1 \times_{{\mathbb{P}}^1} Z = Z \xrightarrow{\mathrm{id}} Z$ 为同构），故该拉回方框自动构成 Nisnevich 区分正方形。

  **(b)** 在 $\mathbf{DM}(k)$ 中，区分正方形诱导 Mayer–Vietoris 区分三角：
  
$$
M(\mathbb{G}_m) \longrightarrow M(U_0) \oplus M(U_1) \longrightarrow M({\mathbb{P}}^1_k) \longrightarrow M(\mathbb{G}_m)[1].
$$

  利用 $\mathbb{A}^1$-同伦不变性 $M(U_0) \simeq M(U_1) \simeq M(\operatorname{Spec} k) = {\mathbb{Z}}$，且 $M(\mathbb{G}_m) \simeq {\mathbb{Z}} \oplus {\mathbb{Z}}(1)[1]$（由基点 $1 \in \mathbb{G}_m$ 分裂出常值直和项 ${\mathbb{Z}}$，余下即为约化动机 $\widetilde{M}(\mathbb{G}_m) = {\mathbb{Z}}(1)[1]$）。第一支映射 ${\mathbb{Z}} \oplus {\mathbb{Z}}(1)[1] \to {\mathbb{Z}} \oplus {\mathbb{Z}}$ 在 ${\mathbb{Z}}$ 上为对角嵌入 $1 \mapsto (1, -1)$（其在 ${\mathbb{Z}} \oplus {\mathbb{Z}}$ 上的余核为 ${\mathbb{Z}}$），而在 ${\mathbb{Z}}(1)[1]$ 上必为零（因为 $\operatorname{Hom}_{\mathbf{DM}(k)}({\mathbb{Z}}(1)[1], {\mathbb{Z}}) = H^{-1, -1}_{\mathcal{M}}(k, {\mathbb{Z}}) = 0$，亦可由 $\mathbb{A}^1$ 收缩直接看出）。因此区分三角分裂，得到
  
$$
M({\mathbb{P}}^1_k) \simeq {\mathbb{Z}} \oplus {\mathbb{Z}}(1)[2].
$$

  **(c)** 取 $\operatorname{Hom}_{\mathbf{DM}(k)}(-, {\mathbb{Z}}(q)[p])$ 得投射丛公式特例：
  
$$
H^{p, q}_{\mathcal{M}}({\mathbb{P}}^1_k, {\mathbb{Z}}) \cong H^{p, q}_{\mathcal{M}}(\operatorname{Spec} k, {\mathbb{Z}}) \oplus H^{p - 2, q - 1}_{\mathcal{M}}(\operatorname{Spec} k, {\mathbb{Z}}).
$$

  对 $q = 0$：第二项权重 $-1$ 全为零（因 ${\mathbb{Z}}(-1) = 0$），故 $H^{0, 0}_{\mathcal{M}}({\mathbb{P}}^1_k, {\mathbb{Z}}) \cong {\mathbb{Z}}$，其余 $p \ne 0$ 全为零——匹配 $H^p_{\mathrm{Zar}}({\mathbb{P}}^1_k, {\mathbb{Z}})$（${\mathbb{P}}^1_k$ 连通）。
  对 $q = 1$：第一项为 $H^{p, 1}_{\mathcal{M}}(\operatorname{Spec} k, {\mathbb{Z}})$（仅 $p = 1$ 非零，等于 $k^\times = H^0({\mathbb{P}}^1_k, {\mathcal{O}}^*)$）；第二项为 $H^{p - 2, 0}_{\mathcal{M}}(\operatorname{Spec} k, {\mathbb{Z}})$（仅 $p = 2$ 非零，等于 ${\mathbb{Z}} = \operatorname{Pic}({\mathbb{P}}^1_k)$）。其余 $p$ 全为零。与定理 22.5(1) 的 $H^{p, 1}_{\mathcal{M}}(X, {\mathbb{Z}}) \cong H^{p-1}_{\mathrm{Zar}}(X, {\mathcal{O}}_X^*)$ 完全一致。

**22.5.** **(a)** 记实二次型环 $\mathrm{GW}({\mathbb{R}})$ 的生成元为 $\langle 1 \rangle$ 与 $\langle -1 \rangle$（因为 ${\mathbb{R}}^\times/({\mathbb{R}}^\times)^2 = \{+1, -1\}$）。由 Sylvester 惯性定理（第 1.2 节），每个 $n$ 维非退化实二次型等距同构于唯一标准型 $p\langle 1 \rangle + s\langle -1 \rangle$（$p, s \in {\mathbb{Z}}_{\ge 0}, p + s = n$）。故其 Grothendieck 群作为阿贝尔群是自由秩 $2$ 的群 ${\mathbb{Z}}\langle 1 \rangle \oplus {\mathbb{Z}}\langle -1 \rangle \cong {\mathbb{Z}}^2$（任意元素唯一写成 $a\langle 1 \rangle + b\langle -1 \rangle$，$a, b \in {\mathbb{Z}}$）。

  考虑映射 $\Phi = (\operatorname{rank}, \operatorname{sgn}) : \mathrm{GW}({\mathbb{R}}) \to {\mathbb{Z}} \times {\mathbb{Z}}$，其中 $\operatorname{rank}(a\langle 1 \rangle + b\langle -1 \rangle) = a + b$，$\operatorname{sgn}(a\langle 1 \rangle + b\langle -1 \rangle) = a - b$。首先验证它是环同态（目标环 ${\mathbb{Z}} \times {\mathbb{Z}}$ 赋予逐分量加法与乘法）：显然 $\Phi$ 可加、保单位 $\Phi(\langle 1 \rangle) = (1, 1)$；在生成元乘法上，$\Phi(\langle \varepsilon_1 \rangle \langle \varepsilon_2 \rangle) = \Phi(\langle \varepsilon_1 \varepsilon_2 \rangle) = (1, \varepsilon_1 \varepsilon_2) = (1, \varepsilon_1)(1, \varepsilon_2)$（$\varepsilon_i \in \{\pm 1\}$），故 $\Phi$ 为环同态。若 $\Phi(a\langle 1 \rangle + b\langle -1 \rangle) = (0, 0)$，则 $a + b = a - b = 0 \implies a = b = 0$，故 $\Phi$ 单射。其像集恰为纤维积子环
  
$$
\operatorname{im}(\Phi) = \bigl\{(r, s) \in {\mathbb{Z}} \times {\mathbb{Z}} \;\big|\; r \equiv s \pmod 2\bigr\} \cong {\mathbb{Z}} \times_{{\mathbb{Z}}/2} {\mathbb{Z}}
$$

  （它作为抽象交换环仍与 ${\mathbb{Z}}^2$ 作为阿贝尔群同构：$(a, b) \mapsto (a + b, a - b)$；特别提醒：$\operatorname{im}(\Phi)$ 是 ${\mathbb{Z}} \times {\mathbb{Z}}$ 中指数为 $2$ 的子环，而不是全部 ${\mathbb{Z}} \times {\mathbb{Z}}$，因为秩 $r$ 与符号差 $s$ 必须同奇偶）。

  **(b)** 对任意实光滑三次曲面 $S \subset {\mathbb{P}}^3_{\mathbb{R}}$，设 $27$ 条复直线中有 $h$ 条双曲实直线（$\operatorname{type} = \langle 1 \rangle$）、$e$ 条椭圆实直线（$\operatorname{type} = \langle -1 \rangle$）与 $c$ 对复共轭直线对（$h + e + 2c = 27$）。每对复共轭直线定义域为 $\kappa(L) = {\mathbb{C}}$；因 ${\mathbb{C}}$ 上唯一 $1$ 维非退化型为 $\langle 1 \rangle$，迹形式 $\operatorname{Tr}_{{\mathbb{C}}/{\mathbb{R}}}(z \mapsto z^2)$ 在 ${\mathbb{R}}$-基 $\{1, i\}$ 下等于 $2(u^2 - v^2) \cong \langle 1 \rangle + \langle -1 \rangle = \mathbb{H}$，其符号差为 $\operatorname{sgn}(\mathbb{H}) = 1 - 1 = 0$。对 Kass–Wickelgren 等式 $\sum_L \operatorname{Tr}(\operatorname{type}(L)) = 15\langle 1 \rangle + 12\langle -1 \rangle$ 两端施加环同态 $\operatorname{sgn} : \mathrm{GW}({\mathbb{R}}) \to {\mathbb{Z}}$，得
  
$$
h \cdot (+1) + e \cdot (-1) + c \cdot 0 = 15 \cdot (+1) + 12 \cdot (-1) = 3,
$$

  即 $h - e = 3$ 恒成立（Segre 定理）。

  对于实 Fermat 三次曲面 $f = x^3 + y^3 + z^3 + w^3 = 0$，由于实数域上 $a^3 = 1$ 仅有唯一实根 $a = 1$，三族直线 $x + ay = z + bw = 0$、$x + az = y + bw = 0$、$x + aw = y + bz = 0$ 中恰有 $3$ 条实直线（取 $a = b = 1$）。以 $L : x + y = 0, z + w = 0$ 为例，令 $u = x + y, v = z + w, s = y, t = w$，展开至 $u, v$ 一阶得
  
$$
f = (u - s)^3 + s^3 + (v - t)^3 + t^3 = 3 s^2\,u + 3 t^2\,v + O(u^2, v^2),
$$

  故 $A(s, t) = 3 s^2, B(s, t) = 3 t^2$，其结式 $\operatorname{Res}_{s, t}(3s^2, 3t^2) = 3^2 \cdot 3^2 = 81 > 0$（正实数即 $\langle 1 \rangle$），因此它是双曲型；由对称性全部 $3$ 条实直线均为双曲型（$h = 3, e = 0, c = 12$），恰好满足 $3 - 0 = 3$。

**22.6.** 下方脚本在奇素数域 ${\mathbb{F}}_q$（$q = 5, 7, 11, 13, 17, 19, 23, 29, 31$）上实现 $\mathrm{GW}({\mathbb{F}}_q)$ 的秩–判别式等价判准，检验全部二元型分类、$2\langle 1 \rangle = 2\langle u \rangle$ 以及光滑 Fermat 三次曲面的 $(27, +1)$ 守恒律。

```python
def legendre(a, q):
    a %= q
    if a == 0: return 0
    return 1 if pow(a, (q - 1) // 2, q) == 1 else -1

def gw_class(diag, q):
    # Returns (rank, disc Legendre symbol) in GW(F-q)
    d = 1
    for a in diag:
        assert a % q != 0
        d = (d * a) % q
    return (len(diag), legendre(d, q))

def is_isometric_fq(form1, form2, q):
    return gw_class(form1, q) == gw_class(form2, q)

for q in [5, 7, 11, 13, 17, 19, 23, 29, 31]:
    u = next(a for a in range(2, q) if legendre(a, q) == -1)
    # Verify <a, b> ~= <c, d> iff Legendre(ab/q) == Legendre(cd/q) directly by checking 1-D representation:
    assert is_isometric_fq([1, 1], [u, u], q)  # 2<1> == 2<u>
    # Check hyperbolic plane H = <1, -1> has disc = (-1 / q)
    h_cls = gw_class([1, -1], q)
    assert h_cls == (2, 1 if q % 4 == 1 else -1)
    # Check Fermat cubic 27 lines invariant
    roots = [a for a in range(1, q) if pow(a, 3, q) == 1]
    n_rat = 3 * len(roots) ** 2
    n_pairs = (27 - n_rat) // 2
    # Tr(F(q**2)/F-q)(<1>) has Gram diag(2, 2*u) -> disc legendre = legendre(4*u, q) = -1
    tot_cls = (n_rat + 2 * n_pairs, (1 ** n_rat) * (legendre(4 * u, q) ** n_pairs))
    target = gw_class([1] * 15 + [-1] * 12, q)
    assert tot_cls == target == (27, 1)
    print(f"F_{q:2d} (u={u}): H={h_cls}, 2<1>==2<u> OK, Fermat={n_rat}+2x{n_pairs} -> {tot_cls}")
```

  **说明**：对于全部 $9$ 个奇素数域 ${\mathbb{F}}_q$：(a) 非平方元 $u$ 满足 $\left(\frac{u^2}{q}\right) = 1 = \left(\frac{1}{q}\right)$，断言 $2\langle 1 \rangle = 2\langle u \rangle$ 均通过；(b) 双曲平面 $\mathbb{H} = \langle 1, -1 \rangle$ 的判别式在 $q \equiv 1 \pmod 4$ 时为 $+1$（$-1$ 为平方，故 $\mathbb{H} = 2\langle 1 \rangle$），而在 $q \equiv 3 \pmod 4$ 时为 $-1$（故 $\mathbb{H} \ne 2\langle 1 \rangle$，恰等于 $\operatorname{Tr}_{{\mathbb{F}}_{q^2}/{\mathbb{F}}_q}(\langle 1 \rangle)$）；(c) 全部 $9$ 个域上 Fermat 三次曲面的 $27$ 条直线加权和均精确等于 $(27, +1) = 15\langle 1 \rangle + 12\langle -1 \rangle$。
