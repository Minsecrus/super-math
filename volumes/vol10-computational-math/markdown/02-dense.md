# 第 2 章 稠密矩阵分解与非线性方程组求解

> [!TIP] 从三角消元到正交投影，再到非线性的局部线性化
> 将两条近乎共线的观测列放入设计矩阵 $A\in{\mathbb{R}}^{m\times n}$，若直接构造正规方程 $A^T A x = A^T b$，矩阵条件数会从 $\kappa_2(A)$ 骤然平方为 $\kappa_2(A)^2$：双精度下只要 $\kappa_2(A)\gtrsim 10^8$，较弱方向在构造 $A^T A$ 时即会被舍入噪声淹没。相反，采用正交变换（Householder 反射、Givens 旋转或 SVD）直接作用于 $A$ 本身，既保持欧氏长度与内积不变，又避免对条件数平方。
>
> 矩阵分解的本质是把一般线性算子化归为三角阵、对角阵或拟上三角阵，而现代非线性求解器则是把非线性映射 $F(x)=0$ 或残差向量 $r(x)$ 在每一步局部线性化，交由稠密矩阵分解器求解核心子问题。本章按三条主线展开：
>
> 1. **线性方程与最小二乘的稳定分解**：建立部分选主元 LU、对称正定 Cholesky 与 Householder/Givens 正交 QR 分解，定量刻画最小二乘问题的条件数与正规方程退化机制；
> 2. **奇异值最佳低秩逼近与特征值病态性**：在谱范数与 Frobenius 范数下完整证明 Eckart–Young–Mirsky 定理，剖析 Hessenberg 位移 QR 迭代，并以伪谱揭示非正规矩阵特征值的剧烈敏感度；
> 3. **非线性方程组与非线性最小二乘**：证明 Newton 法的局部二次收敛，引入 Newton–Kantorovich 半局部判据、同伦延拓以及具有信赖域谱滤波机制的 Levenberg–Marquardt 方法。

## 2.1 选主元 LU、Cholesky、正交 QR 与最小二乘条件数

求解稠密非奇异线性方程组 $Ax=b$（$A\in{\mathbb{R}}^{n\times n}$）的基本策略是将 $A$ 分解为若干易于回代或正交求逆的因子之积。在有限精度下，选主元与正交性决定了算法是否满足第 1 章的后向稳定性。

> [!NOTE] 定义 2.1（部分选主元 LU 分解与增长因子）
> 设 $A\in{\mathbb{R}}^{n\times n}$ 非奇异。高斯消元第 $k$ 步（$k=1,\dots,n-1$）在当前列未消元子列 $a^{(k)}_{k:n,k}$ 中选取绝对值最大的元素作为主元，通过行交换将其置入 $(k,k)$ 位置，此策略称为**部分选主元**（partial pivoting）。随后以**消元乘子**
>
> $$
> \ell_{ik} \coloneqq \frac{a^{(k)}_{ik}}{a^{(k)}_{kk}}, \qquad i = k+1,\dots,n,
> $$
>
> 消去第 $k$ 列主元以下分量，自动保证 $|\ell_{ik}|\le 1$。经 $n-1$ 步后得到分解 $P A = L U$，其中 $P$ 为置换矩阵，$L$ 为单位下三角矩阵（$|L_{ij}|\le 1$），$U$ 为上三角矩阵。定义**元素增长因子** $\rho_n \coloneqq \frac{\max_{i,j,k}|a^{(k)}_{ij}|}{\max_{i,j}|A_{ij}|}$。

部分选主元 LU 分解的算术代价约为 $\frac{2}{3}n^3$ 次浮点运算，回代仅需 $2n^2$ 次，因此面对 $m$ 个不同右端项时只需一次分解即可摊销成本。按第 1 章的 $\gamma_k$ 误差框架，计算因子满足 $\widehat{L}\widehat{U} = PA + \Delta A$ 且 $\|\Delta A\|_\infty \le O(n^2 \rho_n u)\|A\|_\infty$。尽管极端构造矩阵可使 $\rho_n = 2^{n-1}$，但在实际问题中部分选主元几乎总维持 $\rho_n = O(n^{1/2})$，使 LU 兼具速度与事实上的后向稳定性。

当系数矩阵对称正定（SPD）时，不仅无需选主元，还可将存储与计算量同时减半。

> [!IMPORTANT] 定理 2.2（Cholesky 分解的存在唯一性与稳定性）
> 设 $A\in{\mathbb{R}}^{n\times n}$ 对称正定（即 $A^T=A$ 且对所有非零 $x\in{\mathbb{R}}^n$ 有 $x^T A x > 0$）。则存在*唯一*的对角元严格为正的下三角矩阵 $L\in{\mathbb{R}}^{n\times n}$，使得 $A = L L^T$。该分解的算术代价约为 $\frac{1}{3}n^3$ 次浮点运算；此外，因对角元满足 $\sum_{j=1}^i L_{ij}^2 = A_{ii}$，元素自动受控（$\|L\|_F^2 = \operatorname{Tr}(A)$），精确消元的增长因子为 $1$。浮点分解只要顺利完成就具有后向稳定性，但接近奇异的正定矩阵也可能因舍入产生非正主元。

**证明.** 先对维数 $n$ 归纳证明存在性。当 $n=1$ 时，$A=(a_{11})$ 且 $a_{11}>0$，取 $L=(\sqrt{a_{11}})$ 即得。设结论对 $n-1$ 阶对称正定矩阵成立，将 $n$ 阶矩阵 $A$ 分块写作

$$
A = \begin{pmatrix} \alpha & v^T \\ v & C \end{pmatrix},
  \qquad \alpha > 0,\ v\in{\mathbb{R}}^{n-1},\ C\in{\mathbb{R}}^{(n-1)\times(n-1)}.
$$

由 $e_1^T A e_1 = \alpha > 0$ 可令 $\ell_{11} = \sqrt{\alpha} > 0$ 与 $w = v/\ell_{11}$。直接分块乘法验证得

$$
A = \begin{pmatrix} \ell_{11} & 0 \\ w & I_{n-1} \end{pmatrix}
      \begin{pmatrix} 1 & 0 \\ 0 & S \end{pmatrix}
      \begin{pmatrix} \ell_{11} & w^T \\ 0 & I_{n-1} \end{pmatrix},
  \qquad S \coloneqq C - \frac{v v^T}{\alpha}. \tag{2.1}
$$

下证 Schur 补 $S$ 对称正定。显然 $S^T=S$。对任意非零 $y\in{\mathbb{R}}^{n-1}$，构造 $z \coloneqq (-v^T y / \alpha,\, y^T)^T \in {\mathbb{R}}^n\setminus\{0\}$，代入二次型得

$$
y^T S y
  = y^T C y - \frac{(v^T y)^2}{\alpha}
  = \alpha\Bigl(-\frac{v^T y}{\alpha}\Bigr)^2 + 2\Bigl(-\frac{v^T y}{\alpha}\Bigr) v^T y + y^T C y
  = z^T A z > 0.
$$

于是 $S$ 为 $n-1$ 阶对称正定矩阵，由归纳假设存在对角元全正的下三角阵 $L_2$ 使 $S = L_2 L_2^T$。代入 (2.1) 并令 $L \coloneqq \begin{pmatrix} \ell_{11} & 0 \\ w & L_2 \end{pmatrix}$，即得 $A = L L^T$ 且 $L$ 下三角、对角元全正。

再证唯一性。设 $A = L_1 L_1^T = L_2 L_2^T$，其中 $L_1,L_2$ 均下三角且对角元全正，因而均可逆。改写为 $L_1^{-1} L_2 = L_1^T L_2^{-T}$。左端是两个下三角矩阵之积，仍为下三角矩阵；右端是两个上三角矩阵之积，仍为上三角矩阵。故 $D \coloneqq L_1^{-1} L_2$ 必为对角矩阵，且其对角元 $d_i = (L_2)_{ii}/(L_1)_{ii} > 0$。另一方面 $D^T = (L_1^T L_2^{-T})^T = L_2^{-1} L_1 = D^{-1}$，即 $d_i^2 = 1$。结合 $d_i > 0$ 得 $D = I_n$，从而 $L_1 = L_2$。 $\blacksquare$

对于超定线性最小二乘问题 $\min_{x\in{\mathbb{R}}^n}\|Ax-b\|_2$（$A\in{\mathbb{R}}^{m\times n},\ m\ge n$）及特征值约化，核心数值积木是两类初等正交变换。

> [!NOTE] 定义 2.3（Householder 反射与 Givens 旋转）
> 1. 给定非零向量 $v\in{\mathbb{R}}^m$，**Householder 反射矩阵**定义为 $H(v) \coloneqq I_m - \frac{2}{v^T v} v v^T$。欲将非零向量 $x\in{\mathbb{R}}^m$ 反射至首坐标轴 $\pm\|x\|_2 e_1$，选取反射向量
>
> $$
> v \coloneqq x + \operatorname{sign}(x_1)\|x\|_2 e_1,
>     \qquad
>     \operatorname{sign}(x_1) \coloneqq \begin{cases} 1, & x_1\ge 0, \\ -1, & x_1<0, \end{cases} \tag{2.2}
> $$
>
>   以避免首分量计算 $x_1 - \|x\|_2$ 时的灾难性相消。
> 2. 给定下标 $1\le i<j\le m$ 与满足 $c^2+s^2=1$ 的实数 $(c,s)$，**Givens 旋转矩阵** $G(i,j,c,s)\in{\mathbb{R}}^{m\times m}$ 在 $(i,i),(j,j)$ 位置为 $c$，$(i,j)$ 为 $s$，$(j,i)$ 为 $-s$，其余与 $I_m$ 相同。左乘 $G(i,j,c,s)$ 仅改动第 $i,j$ 两行，取 $r=\sqrt{a^2+b^2},\ c=a/r,\ s=b/r$ 可将二维子向量 $(a,b)^T$ 旋转为 $(r,0)^T$，适合稀疏、带状或 Hessenberg 矩阵的局部消零与逐行更新。

> [!IMPORTANT] 命题 2.4（Householder 反射正交性与 QR 分解）
> 设 $v\neq 0$ 为式 (2.2) 定义的 Householder 向量。则：
>
> 1. $H(v)$ 对称、正交且对合（$H^T = H,\ H^2 = I_m$），行列式 $\det H(v) = -1$，且精确满足 $H(v)x = -\operatorname{sign}(x_1)\|x\|_2 e_1$。
> 2. 对任意 $A\in{\mathbb{R}}^{m\times n}$（$m\ge n$），依次左乘至多 $n$ 个作用在递减尾子空间上的 Householder 反射 $H_n\cdots H_1$，可在 $2mn^2 - \frac{2}{3}n^3$ 次浮点运算（主项）内以反射向量隐式存储 $Q$，得到**完全 QR 分解** $A = QR$ 与**精简 QR 分解** $A = Q_1 R_1$，其中 $Q = H_1\cdots H_n\in{\mathbb{R}}^{m\times m}$ 正交，$Q_1\in{\mathbb{R}}^{m\times n}$ 满足 $Q_1^T Q_1 = I_n$，$R_1\in{\mathbb{R}}^{n\times n}$ 上三角。
> 3. 与第 1 章陷阱中的 Gram–Schmidt 不同，Householder QR 在浮点下无条件保持机器精度正交性 $\|\widehat{Q}^T\widehat{Q}-I\|_2 = O(mn u)$，且严格后向稳定。

**证明.** (1) 令 $P \coloneqq \frac{vv^T}{v^T v}$，易见 $P^T=P$ 且 $P^2 = P$。故 $H^T = I-2P^T = H$，且 $H^T H = H^2 = (I-2P)^2 = I - 4P + 4P^2 = I$。由于 $Hv = -v$ 且对所有 $u\perp v$ 有 $Hu = u$，特征值为一个 $-1$ 与 $m-1$ 个 $1$，从而 $\det H = -1$。记 $\alpha \coloneqq -\operatorname{sign}(x_1)\|x\|_2$，则 $v = x - \alpha e_1$，计算内积得

$$
v^T v = \|x\|_2^2 - 2\alpha x_1 + \alpha^2 = 2\alpha^2 - 2\alpha x_1 = 2(\|x\|_2^2 - \alpha x_1) = 2 v^T x.
$$

注意由 $\alpha$ 的符号选取必有 $-\alpha x_1 = |x_1|\|x\|_2 \ge 0$，绝无相消。代入反射公式立得 $H(v)x = x - \frac{2v^T x}{v^T v}v = x - v = \alpha e_1 = -\operatorname{sign}(x_1)\|x\|_2 e_1$。

(2) 对 $k=1,\dots,n$ 归纳：第 $k$ 步对当前矩阵第 $k$ 列的尾部子向量 $x^{(k)} = A^{(k-1)}_{k:m,k}\in{\mathbb{R}}^{m-k+1}$ 构造 $m-k+1$ 阶 Householder 反射 $\widetilde{H}_k$ 将其第 $2$ 至末分量全部清零，若尾向量已为零则取恒等变换。将所得变换嵌入为分块对角正交阵 $H_k = \operatorname{diag}(I_{k-1}, \widetilde{H}_k)$。左乘 $H_k$ 不破坏前 $k-1$ 列已形成的上三角结构（因前 $k-1$ 列在第 $k:m$ 行全为零）。执行 $n$ 步后 $R = H_n\cdots H_1 A$ 上三角，记 $Q = H_1\cdots H_n$，因各 $H_k$ 对称正交故 $Q$ 正交且 $A = QR$。左乘 $H_k$ 对剩余 $n-k+1$ 列仅用两次矩阵-向量运算 $w = v^T B$ 与 $B \leftarrow B - \frac{2}{v^T v}v w$，每步耗 $4(m-k)(n-k)$ 次运算，求和 $\sum_{k=1}^n 4(m-k)(n-k) \approx 2mn^2 - \frac{2}{3}n^3$。

(3) 单步反射 $\operatorname{fl}(H_k B)$ 的正交性仅取决于局部向量归一化与一次秩一更新，与矩阵整体条件数 $\kappa_2(A)$ 无关；多个近似正交矩阵乘积的误差线性累加为 $O(mn u)$，不发生 Gram–Schmidt 的失正交放大。 $\blacksquare$

有了 Householder QR，我们可以严格比较正交投影法与正规方程在最小二乘问题中的精度差异。

> [!IMPORTANT] 定理 2.5（最小二乘解的 QR 求解、一阶灵敏度与正规方程 $\kappa_2(A)^2$ 退化）
> 设 $A\in{\mathbb{R}}^{m\times n}$（$m\ge n$）列满秩，$b\in{\mathbb{R}}^m$。记最优解 $x^* = \operatorname*{arg\,min}_x\|Ax-b\|_2$ 与最优残差 $r \coloneqq b - Ax^*$。则：
>
> 1. $x^*$ 唯一满足正规方程 $A^T A x^* = A^T b$；若 $A = Q\begin{pmatrix}R_1\\ 0\end{pmatrix}$ 为完全 QR 分解，令 $Q^T b = \begin{pmatrix}c_1\\ c_2\end{pmatrix}$（$c_1\in{\mathbb{R}}^n$），则 $x^*$ 等价于求解上三角系统 $R_1 x^* = c_1$，且最小残差范数为 $\|r\|_2 = \|c_2\|_2$。
> 2. 进一步假设 $A^T b \neq 0$，从而 $x^*\neq 0$ 且 $b\neq 0$，并由此良定义残差角 $\theta\in[0,\pi/2)$ 满足 $\cos\theta = \frac{\|Ax^*\|_2}{\|b\|_2} > 0$。当系数矩阵与右端同时受微小扰动 $(A+\Delta A, b+\Delta b)$ 且相对扰动满足 $\frac{\|\Delta A\|_2}{\|A\|_2}\le\varepsilon$、$\frac{\|\Delta b\|_2}{\|b\|_2}\le\varepsilon$ 且 $\kappa_2(A)\varepsilon \ll 1$ 时，扰动解 $\widehat{x}$ 的一阶相对误差界为
>
> $$
> \frac{\|\widehat{x} - x^*\|_2}{\|x^*\|_2}
>     \le \varepsilon\left(
>       \kappa_2(A)\Bigl(1 + \frac{\|b\|_2}{\|A\|_2\|x^*\|_2}\Bigr)
>       + \kappa_2(A)^2\,\frac{\|r\|_2}{\|A\|_2\|x^*\|_2}
>     \right) + O(\varepsilon^2). \tag{2.3}
> $$
> 3. 在 $A^T b \neq 0$ 下，若通过*显式构造*正规方程 $A^T A x = A^T b$ 并用 Cholesky 求解，算子条件数会被人为平方为 $\kappa_2(A^T A) = \kappa_2(A)^2$；即便原问题为零残差相容系统 $r=0$、其固有灵敏度仅为 $\kappa_2(A)$，相对前向误差仍恶化为 $O(\kappa_2(A)^2 u)$。相反，Householder QR 具有 $O(u)$ 级后向稳定性，只要残差满足小残差尺度条件 $\frac{\|r\|_2}{\|A\|_2\|x^*\|_2} = O\bigl(\kappa_2(A)^{-1}\bigr)$，便能严格保持 $O(\kappa_2(A)u)$ 的相对前向精度；零残差问题正是这一条件的特例。

**证明.** (1) 目标函数 $\frac{1}{2}\|Ax-b\|_2^2$ 为严格凸二次函数（因 $A$ 列满秩故 $A^T A \succ 0$），一阶充要条件即 $A^T(Ax^*-b)=0$。利用正交矩阵 $Q$ 的保范性：

$$
\|Ax - b\|_2^2 = \|Q^T(Ax - b)\|_2^2 = \|R_1 x - c_1\|_2^2 + \|c_2\|_2^2.
$$

由于 $A$ 列满秩蕴含 $R_1$ 可逆，极小值唯一在 $R_1 x^* = c_1$ 处取得，此时 $\|r\|_2 = \|c_2\|_2$。

(2) 由于 $A^T A$ 可逆且 $A^T b \neq 0$，由正规方程可知 $x^* = (A^T A)^{-1}A^T b \neq 0$，从而 $Ax^*\neq 0$ 且 $b\neq 0$，残差角 $\theta\in[0,\pi/2)$ 良定义。记 $\Delta x \coloneqq \widehat{x} - x^*$。扰动解满足正规方程 $(A+\Delta A)^T\bigl(b+\Delta b - (A+\Delta A)(x^*+\Delta x)\bigr) = 0$。展开并利用 $A^T r = 0$，忽略 $O(\varepsilon^2)$ 高阶小项得 $A^T A\,\Delta x = A^T(\Delta b - \Delta A\,x^*) + (\Delta A)^T r + O(\varepsilon^2)$。左乘 $(A^T A)^{-1}$ 并记伪逆 $A^+ \coloneqq (A^T A)^{-1} A^T$，注意到 $\|A^+\|_2 = \sigma_n(A)^{-1}$ 且 $\|(A^T A)^{-1}\|_2 = \sigma_n(A)^{-2}$，故

$$
\Delta x = A^+(\Delta b - \Delta A\,x^*) + (A^T A)^{-1}(\Delta A)^T r + O(\varepsilon^2).
$$

两边取欧氏范数并利用 $\kappa_2(A) = \|A\|_2 \|A^+\|_2$：

$$
\begin{aligned}
\|\Delta x\|_2
  &\le \|A^+\|_2\bigl(\|\Delta b\|_2 + \|\Delta A\|_2\|x^*\|_2\bigr)
     + \|A^+\|_2^2\,\|\Delta A\|_2\|r\|_2 + O(\varepsilon^2) \\
  &\le \varepsilon\left(
      \kappa_2(A)\frac{\|b\|_2}{\|A\|_2} + \kappa_2(A)\|x^*\|_2
      + \kappa_2(A)^2\frac{\|r\|_2}{\|A\|_2}
    \right) + O(\varepsilon^2).
\end{aligned}
$$

因 $\|x^*\|_2 > 0$，两边除以 $\|x^*\|_2$ 即得式 (2.3)。特别地，当 $r=0$ 时，$\kappa_2(A)^2$ 项完全消失，真实敏感度仅随 $\kappa_2(A)$ 线性增长。

(3) 显式计算 Gram 矩阵 $G = \operatorname{fl}(A^T A)$ 引入扰动 $\|\Delta G\|_2 = O(u\|A\|_2^2)$。对扰动正规方程 $(A^T A + \Delta G)\widehat{x} = A^T b$ 应用第 1 章习题 1.5 的线性系统扰动界，误差因子为 $\kappa_2(A^T A)\frac{\|\Delta G\|_2}{\|A^T A\|_2} = O(\kappa_2(A)^2 u)$，与残差 $r$ 是否为零无关。反之，Householder QR 计算解等价于对满足 $\varepsilon = O(u)$ 的微扰数据 $(A+\Delta A, b+\Delta b)$ 精确求解最小二乘问题；由三角不等式有 $\frac{\|b\|_2}{\|A\|_2\|x^*\|_2} \le 1 + \frac{\|r\|_2}{\|A\|_2\|x^*\|_2}$，故当 $\frac{\|r\|_2}{\|A\|_2\|x^*\|_2} = O\bigl(\kappa_2(A)^{-1}\bigr)$ 时，将其与 $\varepsilon = O(u)$ 代入式 (2.3) 立得相对前向误差为 $O(\kappa_2(A)u)$。 $\blacksquare$

#### 例 2.6（直线拟合斜率灵敏度与 Läuchli 矩阵的正规方程退化）

考虑两个刻画尺度退化的基准实例：

1. **两点直线斜率的条件数**：在极近自变量 $x_1 = 1,\ x_2 = 1+\varepsilon$（$\varepsilon=10^{-4}$）处观测到 $y_1 = 2,\ y_2 = 2+\varepsilon$，拟合直线 $y = a + bx$，精确截距与斜率均为 $a=1,\ b=1$。若 $y_2$ 仅受 $\eta = 10^{-6}$ 的微小扰动，斜率估计立刻变为 $1 + \eta/\varepsilon = 1.01$（相对误差 $1\%$，放大 $10^4$ 倍）。作变量中心化与归一化 $s = \frac{x - (1+\varepsilon/2)}{\varepsilon/2}\in\{-1,1\}$ 后，设计矩阵两列正交等长，线性系统条件数降为 $1$；但由归一化斜率恢复原斜率仍需除以 $\varepsilon/2$。这表明恰当的坐标变换能消除算法内部的数值放大，却无法凭空创造观测采样本身缺乏的信息。
2. **Läuchli 矩阵的正规方程退化**：设 $A = \begin{pmatrix} \mathbf{1}_n^T \\ \varepsilon I_n \end{pmatrix}\in{\mathbb{R}}^{(n+1)\times n}$，其中 $\varepsilon = 10^{-8}$。其最大奇异值为 $\sqrt{n+\varepsilon^2}\approx\sqrt{n}$，其余 $n-1$ 个奇异值均为 $\varepsilon$，故 $\kappa_2(A)\approx\sqrt{n}/\varepsilon\sim 10^8$，双精度下 QR 分解仍可保留约 $8$ 位有效数字。但 $A^T A = \mathbf{1}_n\mathbf{1}_n^T + \varepsilon^2 I_n$；在双精度下 $\varepsilon^2 = 10^{-16} < u = 2^{-53}\approx 1.11\times 10^{-16}$，于是 $\operatorname{fl}(1 + \varepsilon^2) = 1$。计算出的 $\operatorname{fl}(A^T A) = \mathbf{1}_n\mathbf{1}_n^T$ 退化为秩 $1$ 奇异矩阵，Cholesky 因子分解因非正定而中断。

表 2.1 汇总了稠密矩阵核心分解的计算复杂度、数值稳定性与适用边界。




**表 2.1：五类核心稠密矩阵分解的算术代价、稳定性与适用场景**


| 分解类型 | 典型代价 | 稳定性特征 | 主要适用场景 |
| --- | --- | --- | --- |
| 部分选主元 LU | $\frac{2}{3}n^3$ | 依赖增长因子 $\rho_n$，实用稳定 | 一般非奇异方阵 $Ax=b$ |
| Cholesky | $\frac{1}{3}n^3$ | 分解成功时后向稳定（$\rho_n=1$） | 对称正定方程与 Hessian 求解 |
| Householder QR | $2mn^2-\frac{2}{3}n^3$ | 无条件后向稳定，正交误差 $O(u)$ | 稠密最小二乘、基正交化 |
| Givens QR | $3mn^2-n^3$ | 无条件后向稳定 | 稀疏/Hessenberg 局部消零、流式更新 |
| SVD | $O(mn^2)$ | 无条件后向稳定，精度最高 | 秩亏最小二乘、最佳低秩逼近、伪逆 |

## 2.2 奇异值分解、最佳低秩逼近与特征值伪谱病态性

相比依赖方阵与相似不变性的特征值分解，奇异值分解适用于任意长宽的实或复矩阵，直接刻画矩阵在欧氏几何下的主轴拉伸与低秩结构（有限维矩阵 SVD 亦是卷三第 12 章习题 12.3 中紧算子奇异值分解的特例）。

> [!NOTE] 定义 2.7（奇异值分解、Moore–Penrose 伪逆与数值秩）
> 设 $A\in{\mathbb{R}}^{m\times n}$，记 $p\coloneqq\min(m,n)$。存在正交矩阵 $U=[u_1,\dots,u_m]\in{\mathbb{R}}^{m\times m}$、$V=[v_1,\dots,v_n]\in{\mathbb{R}}^{n\times n}$ 以及对角矩阵 $\Sigma=\operatorname{diag}(\sigma_1,\dots,\sigma_p)\in{\mathbb{R}}^{m\times n}$（满足 $\sigma_1\ge\sigma_2\ge\cdots\ge\sigma_p\ge 0$），使得
>
> $$
> A = U \Sigma V^T = \sum_{i=1}^{r} \sigma_i u_i v_i^T,
> $$
>
> 其中 $r = \operatorname{rank}(A)$ 为正奇异值个数，$\sigma_i$ 称为**奇异值**，$u_i,v_i$ 分别称为左、右奇异向量。由此可得：
>
> 1. **范数与条件数**：$\|A\|_2 = \sigma_1$，$\|A\|_F = \bigl(\sum_{i=1}^r \sigma_i^2\bigr)^{1/2}$；列满秩时 $\kappa_2(A) = \sigma_1/\sigma_n$。
> 2. **Moore–Penrose 伪逆**：$A^+ \coloneqq \sum_{i=1}^r \sigma_i^{-1} v_i u_i^T$，对任意 $b\in{\mathbb{R}}^m$ 给出最小范数最小二乘解 $x^+ = A^+ b$。
> 3. **数值 $\tau$-秩**：给定容差 $\tau>0$，定义 $\operatorname{rank}_\tau(A) \coloneqq \#\{i : \sigma_i > \tau\} = \min\{\operatorname{rank}(B) : \|A-B\|_2 \le \tau\}$。

奇异值截断广泛应用于数据压缩、降维与第 4 章的随机数值线性代数，其理论基础是下面的双范数最优性定理。

> [!IMPORTANT] 定理 2.8（Eckart–Young–Mirsky 最佳低秩逼近定理）
> 设 $A = \sum_{i=1}^r \sigma_i u_i v_i^T \in {\mathbb{R}}^{m\times n}$ 为奇异值分解，$0\le k < r$。定义截断秩 $k$ 矩阵 $A_k \coloneqq \sum_{i=1}^k \sigma_i u_i v_i^T$。则对所有满足 $\operatorname{rank}(B)\le k$ 的矩阵 $B\in{\mathbb{R}}^{m\times n}$，同时成立谱范数与 Frobenius 范数最优性：
>
> $$
> \begin{align*}
> \|A - B\|_2 &\ge \|A - A_k\|_2 = \sigma_{k+1}, \tag{2.4}\\
>   \|A - B\|_F &\ge \|A - A_k\|_F = \left(\sum_{j=k+1}^{r} \sigma_j^2\right)^{1/2}. \tag{2.5}
> \end{align*}
> $$

**证明.** 首先直接由 $A - A_k = \sum_{j=k+1}^r \sigma_j u_j v_j^T$ 得 $\|A - A_k\|_2 = \sigma_{k+1}$ 与 $\|A - A_k\|_F^2 = \sum_{j=k+1}^r \sigma_j^2$。

**谱范数下界 (2.4)**：任取 $\operatorname{rank}(B)\le k$。由秩-零化度定理，$\dim\ker(B) = n - \operatorname{rank}(B) \ge n - k$。记前 $k+1$ 个右奇异向量张成的子空间 $W_{k+1} \coloneqq \operatorname{span}\{v_1,\dots,v_{k+1}\}$（维数为 $k+1$）。因 $\dim\ker(B) + \dim W_{k+1} \ge (n-k)+(k+1) = n+1 > n$，交空间 $\ker(B)\cap W_{k+1}$ 必含非零向量，取其中单位向量 $x = \sum_{j=1}^{k+1} c_j v_j$（$\sum_{j=1}^{k+1} c_j^2 = 1$）。因为 $Bx = 0$，直接计算得

$$
\|A - B\|_2^2 \ge \|(A - B)x\|_2^2 = \|Ax\|_2^2
  = \sum_{j=1}^{k+1} \sigma_j^2 c_j^2
  \ge \sigma_{k+1}^2 \sum_{j=1}^{k+1} c_j^2 = \sigma_{k+1}^2,
$$

开方即得 (2.4)。

**Frobenius 范数下界 (2.5)**：我们证明更强的逐奇异值控制不等式：对所有 $1\le i\le r-k$，均有

$$
\sigma_i(A - B) \ge \sigma_{i+k}(A). \tag{2.6}
$$

回忆 Courant–Fischer 极小极大原理（卷九第 6 章）：$\sigma_i(M) = \min_{\dim S = n-i+1}\max_{x\in S,\,\|x\|_2=1}\|Mx\|_2$。对 $M = A-B$，任取维数为 $n-i+1$ 的子空间 $S\subseteq{\mathbb{R}}^n$，考虑交子空间 $S_0 \coloneqq S\cap \ker(B)$，其维数满足 $\dim S_0 \ge (n-i+1) + (n-k) - n = n - (i+k) + 1$。由于对所有 $x\in S_0$ 皆有 $Bx=0$，再由极小极大原理立得

$$
\max_{\substack{x\in S\\ \|x\|_2=1}} \|(A-B)x\|_2
  \ge \max_{\substack{x\in S_0\\ \|x\|_2=1}} \|Ax\|_2
  \ge \sigma_{i+k}(A).
$$

对所有 $n-i+1$ 维子空间 $S$ 取下确界即证 (2.6)。最后将 (2.6) 两边平方并对 $i=1,\dots,r-k$ 求和：

$$
\|A - B\|_F^2 = \sum_{i=1}^{\min(m,n)} \sigma_i(A-B)^2
  \ge \sum_{i=1}^{r-k} \sigma_i(A-B)^2
  \ge \sum_{i=1}^{r-k} \sigma_{i+k}(A)^2
  = \sum_{j=k+1}^{r} \sigma_j(A)^2,
$$

从而证得 (2.5)。 $\blacksquare$

转向方阵特征值问题 $Ax=\lambda x$（$A\in{\mathbb{C}}^{n\times n}$）。由 Abel–Ruffini 定理（卷四第 8 章），$n\ge 5$ 时不存在有限步根式求根算法，因此任意通用特征值求解器本质上必为迭代算法。数值上应避免求特征多项式系数（见下例），而直接通过正交/酉相似变换将矩阵收敛至上三角形态。

> [!NOTE] 定义 2.9（Schur 分解、Hessenberg 约化与带位移 QR 迭代）
> 1. 任意方阵 $A\in{\mathbb{C}}^{n\times n}$ 均存在**Schur 分解** $A = Q T Q^*$，其中 $Q$ 酉、$T$ 上三角且主对角元为 $A$ 的全部特征值。若 $A\in{\mathbb{R}}^{n\times n}$，则存在实正交阵 $Q$ 使 $A = Q T Q^T$ 为**实 Schur 形**，其主对角由 $1\times 1$ 块（实特征值）与 $2\times 2$ 块（共轭复特征值对）构成。
> 2. **两阶段 QR 特征值算法**：第一阶段用 $n-2$ 个双侧 Householder 相似变换 $H = Q_0^T A Q_0$ 将 $A$ 有限步精确约化为**上 Hessenberg 矩阵**（第一副对角线以下全零，代价 $\frac{10}{3}n^3$，对称时成为三对角阵，代价 $\frac{4}{3}n^3$）。第二阶段执行**带位移 QR 迭代**：
>
> $$
> H_k - \mu_k I = Q_k R_k, \qquad H_{k+1} = R_k Q_k + \mu_k I = Q_k^T H_k Q_k.
> $$
>
>   其中每步仅需 $O(n^2)$ 次运算（用 $n-1$ 个 Givens 旋转即可完成 Hessenberg 的 QR 分解并保持 Hessenberg 结构）。位移 $\mu_k$ 常取右下角 Rayleigh 位移 $(H_k)_{nn}$ 或右下 $2\times 2$ 块的靠近 $(H_k)_{nn}$ 的特征值（**Wilkinson 位移**），其中 Wilkinson 位移对实对称三对角阵保证全局收敛，通常具有局部三次收敛速度；对非对称实矩阵则用 Francis 隐式双位移“追赶凸起”（bulge chasing）避免复数算术。当某副对角元 $|h_{j,j-1}|\le u(|h_{j-1,j-1}|+|h_{jj}|)$ 时将其置零并分裂（deflation）降阶。

特征值算法的后向稳定性能保证算得的特征值是微扰矩阵 $A+E$（$\|E\|_2 = O(u\|A\|_2)$）的精确特征值，但这是否意味着特征值本身准确？下面的定理与伪谱概念给出了本质回答。

> [!IMPORTANT] 命题 2.10（Bauer–Fike 定理与 $\varepsilon$-伪谱等价刻画）
> 设 $A\in{\mathbb{C}}^{n\times n}$，记其谱为 $\Lambda(A)$，预解算子为 $R(z) \coloneqq (zI-A)^{-1}$（约定 $z\in\Lambda(A)$ 时 $\|R(z)\|_2 = +\infty$）。
>
> 1. **Bauer–Fike 扰动界**：若 $A = V\Lambda V^{-1}$ 可对角化，则对任意扰动 $E\in{\mathbb{C}}^{n\times n}$ 及 $A+E$ 的任意特征值 $\tilde\lambda$，必存在 $\lambda\in\Lambda(A)$ 满足
>
> $$
> |\tilde\lambda - \lambda| \le \kappa_2(V)\,\|E\|_2. \tag{2.7}
> $$
>
>   特别地，当 $A$ 为正规矩阵（$A^*A = AA^*$）时可取酉矩阵 $V$，故 $\kappa_2(V)=1$，特征值扰动不超过 $\|E\|_2$。
> 2. **$\varepsilon$-伪谱的等价定义**：对任意 $\varepsilon > 0$，如下两个复平面子集严格相等，统称为 $A$ 的**$\varepsilon$-伪谱** $\Lambda_\varepsilon(A)$：
>
> $$
> \Lambda_\varepsilon(A)
>     \coloneqq \bigl\{z\in{\mathbb{C}} : \|(zI - A)^{-1}\|_2 \ge \varepsilon^{-1}\bigr\}
>     = \bigcup_{\|E\|_2 \le \varepsilon} \Lambda(A + E).
> $$

**证明.** (1) 若 $\tilde\lambda\in\Lambda(A)$，则 (2.7) 左端为 $0$ 平凡成立。若 $\tilde\lambda\notin\Lambda(A)$，则 $\tilde\lambda I - A$ 可逆；因 $\tilde\lambda I - (A+E) = (\tilde\lambda I - A)\bigl(I - (\tilde\lambda I - A)^{-1} E\bigr)$ 奇异，必有矩阵 $I - (\tilde\lambda I - A)^{-1} E$ 奇异，从而

$$
1 \le \|(\tilde\lambda I - A)^{-1} E\|_2
  \le \|V(\tilde\lambda I - \Lambda)^{-1} V^{-1}\|_2 \|E\|_2
  \le \kappa_2(V)\,\|(\tilde\lambda I - \Lambda)^{-1}\|_2 \|E\|_2.
$$

因对角阵逆的谱范数恰为 $\max_{\lambda\in\Lambda(A)} |\tilde\lambda - \lambda|^{-1} = \bigl(\min_{\lambda\in\Lambda(A)} |\tilde\lambda - \lambda|\bigr)^{-1}$，整理即得 (2.7)。

(2) 若 $z\in\Lambda(A)$，显然两侧均包含 $z$（取 $E=0$）。设 $z\notin\Lambda(A)$。

$(\supseteq)$ 设存在 $\|E\|_2\le \varepsilon$ 使 $z\in\Lambda(A+E)$，则存在单位向量 $v$ 满足 $(zI-A)v = Ev$。于是 $v = (zI-A)^{-1}Ev$，取范数得 $1 = \|v\|_2 \le \|(zI-A)^{-1}\|_2 \|E\|_2 \le \|(zI-A)^{-1}\|_2 \varepsilon$，即 $\|(zI-A)^{-1}\|_2 \ge \varepsilon^{-1}$。

$(\subseteq)$ 设 $\|(zI-A)^{-1}\|_2 \ge \varepsilon^{-1}$，等价于最小奇异值 $\sigma_{\min}(zI-A) \le \varepsilon$。取 $zI-A$ 对应 $\sigma_{\min}$ 的单位左、右奇异向量 $u,v$，满足 $(zI-A)v = \sigma_{\min} u$。构造秩一扰动矩阵 $E \coloneqq \sigma_{\min} u v^*$，则 $\|E\|_2 = \sigma_{\min} \le \varepsilon$，且

$$
(A + E)v = Av + \sigma_{\min} u (v^* v) = Av + (zI - A)v = z v.
$$

因 $v\neq 0$，故 $z\in\Lambda(A+E)$，命题证毕。 $\blacksquare$

#### 例 2.11（两个经典病态反例：Wilkinson 多项式与非正规 Jordan 块伪谱敏感性）

1. **Wilkinson 多项式的根病态性**：定义 $20$ 次多项式 $w(x) \coloneqq \prod_{k=1}^{20}(x-k) = x^{20} - 210 x^{19} + \cdots + 20!$，其全部 $20$ 个根良分离地分布于 $1,2,\dots,20$。若仅将 $x^{19}$ 的系数 $-210$ 施加相对量级约 $10^{-9}$ 的微扰 $\delta a_{19} = -2^{-23}\approx -1.19\times 10^{-7}$，由隐函数微分可知单根 $r_j=j$ 的一阶移动为

$$
\Delta r_j \approx -\frac{j^{19}\,\delta a_{19}}{w'(j)} = -\frac{j^{19}\,\delta a_{19}}{(j-1)!\,(20-j)!\,(-1)^{20-j}}.
$$

  对 $j=15$，灵敏度因子 $\frac{15^{19}}{14!\,5!}\approx 2.1\times 10^9$。结果不仅 $r_{15}$ 发生显著漂移，高阶非线性效应还使 $r_{10},\dots,r_{19}$ 分裂为五对复共轭根（虚部达 $\pm 2.8\mathrm{i}$）。这表明在数值计算中应避免“先求特征多项式再求根”的途径。
2. **非正规 Jordan 块的伪谱敏感性**：设 $J_n$ 为第一超对角线全为 $1$ 的幂零 Jordan 块。其特征值全为零，而在左下角加入扰动 $E=\delta e_n e_1^T$ 后，特征多项式变为 $z^n-\delta$。当 $\delta$ 遍历 $|\delta|\le\varepsilon$ 时，扰动后的特征值恰好扫过半径为 $\varepsilon^{1/n}$ 的闭圆盘，故该圆盘包含在 $\Lambda_\varepsilon(J_n)$ 中。取 $n=16$、$\varepsilon=10^{-16}$，圆盘半径为 $0.1$，扰动被放大了 $15$ 个数量级。另一方面，由 $J_{16}^{16}=0$，当 $|z|\ge 0.11$ 时有

$$
\|(zI-J_{16})^{-1}\|_2
    \le \sum_{k=1}^{16}|z|^{-k}
    \le \frac{0.11^{-16}}{1-0.11}<10^{16}.
$$

  因此整个伪谱都落在半径为 $0.11$ 的圆盘内。

> [!WARNING] 非正规矩阵与特征值后向误差的错觉
> 对正规矩阵（如实对称阵），微小特征残差 $\|Ax-\lambda x\|_2 \le \delta\|x\|_2$ 立即蕴含存在真特征值满足 $|\lambda-\lambda_*|\le\delta$。但对高度非正规矩阵（如对流占优离散算子、伴随矩阵或 Jordan 块），即便某算法把特征方程残差压至 $10^{-15}$，算得的特征值仍可能完全失真，因为 $\Lambda_{10^{-15}}(A)$ 在复平面上可以覆盖极广的区域。此类问题的诊断标准绝非单一谱 $\Lambda(A)$，而应借助正交不变的 Schur 分解与 $\varepsilon$-伪谱等高线共同刻画。

### 2.2.1 矩阵函数 $f(A)$ 与 Sylvester / Lyapunov 矩阵方程

在线性微分方程求解、控制论稳定性分析（第 14 章）以及指数积分器（第 7 章）中，核心算子不仅包括求逆与特征值分解，还包括计算一般解析**矩阵函数**（matrix function）$f(A)$（尤以矩阵指数 $\exp(A)$ 最为关键）以及求解线性矩阵方程。

> [!NOTE] 定义 2.12（矩阵函数 $f(A)$、Sylvester 方程与 Lyapunov 方程）
> 1. **矩阵函数**：设 $A\in{\mathbb{C}}^{n\times n}$，标量函数 $f$ 在包含谱 $\Lambda(A)$ 的开区域 $\Omega\subseteq{\mathbb{C}}$ 内解析。在 $\Omega$ 中取一条围绕 $\Lambda(A)$ 的正向简单闭曲线 $\Gamma$，或当 $\Omega$ 不连通时取有限条互不相交的正向简单闭曲线之并，使得 $\Gamma$ 及其所围内部完全包含于 $\Omega$ 且覆盖全部谱点 $\Lambda(A)$，则由 Cauchy 积分公式定义
>
> $$
> f(A) \coloneqq \frac{1}{2\pi\mathrm{i}} \oint_{\Gamma} f(z)\,(zI - A)^{-1}\,\mathrm{d} z.
> $$
>
>   该定义与多项式 Hermite 插值及 Jordan 块导数公式严格一致，满足相似不变性 $f(S A S^{-1}) = S f(A) S^{-1}$ 与交换律 $A f(A) = f(A) A$。特别地，**矩阵指数**（matrix exponential）定义为 $\exp(A) \coloneqq \sum_{k=0}^\infty \frac{A^k}{k!}$。
> 2. **Sylvester 方程与 Lyapunov 方程**：给定 $A\in{\mathbb{C}}^{m\times m},\ B\in{\mathbb{C}}^{n\times n},\ C\in{\mathbb{C}}^{m\times n}$，未知矩阵 $X\in{\mathbb{C}}^{m\times n}$ 的线性方程
>
> $$
> A X + X B = C \tag{2.8}
> $$
>
>   称为 **Sylvester 方程**（Sylvester equation）。当 $m=n$、在 (2.8) 中取 $(A^T, A, -Q)$（$A\in{\mathbb{R}}^{n\times n},\ Q=Q^T$）且记未知矩阵为 $P$ 时，特化为连续时间 **Lyapunov 方程**（Lyapunov equation）
>
> $$
> A^T P + P A = -Q \tag{2.9}
> $$
>
>   （对称地，取 $(A, A^T, -Q)$ 则得对偶可控性 Lyapunov 方程 $A W + W A^T = -Q$），它是第 14 章线性系统二次 Lyapunov 函数与可控/可观 Gram 矩阵的代数基础。

计算 $\exp(A)$ 绝不可直接对幂级数截断：若 $A$ 含大负特征值（如 $\lambda = -30$），级数中间项 $\frac{30^k}{k!}$ 高达 $10^{12}$ 而真值 $e^{-30}\approx 10^{-13}$，灾难性相消会彻底摧毁全部双精度有效数字。标准高精度算法利用指数半群性质将范数先缩至 $O(1)$ 再平方还原。

> [!IMPORTANT] 命题 2.13（矩阵指数的缩放-平方 Padé 逼近（Scaling-and-Squaring Padé））
> 对 $m\ge 1$，令 $R_{m,m}(z) \coloneqq q_m(z)^{-1} p_m(z)$ 为 $e^z$ 的 $[m/m]$ 阶对角 Padé 有理逼近，其中
>
> $$
> p_m(z) = \sum_{j=0}^{m} \frac{(2m-j)!\,m!}{(2m)!\,j!\,(m-j)!}\,z^j,
>   \qquad
>   q_m(z) = p_m(-z),
> $$
>
> 其截断误差首项为 $e^z - R_{m,m}(z) = (-1)^m \frac{(m!)^2}{(2m)!(2m+1)!} z^{2m+1} + O(z^{2m+2})$。**缩放-平方 Padé 算法**（scaling-and-squaring Padé method）选取非负整数 $s$ 使缩放矩阵 $B \coloneqq 2^{-s} A$ 满足 $\|B\|_1 \le \theta_m$（例如双精度下常用 $m=13,\ \theta_{13}\approx 5.37$），计算 $R_{m,m}(B) = q_m(B)^{-1} p_m(B)$，再经 $s$ 次连续矩阵平方输出 $\widehat{E} \coloneqq \bigl(R_{m,m}(B)\bigr)^{2^s}$。则当 $\|B\|_1$ 充分小使 $R_{m,m}(B)$ 非奇异且可取主对数时，存在与 $A$ 可交换的扰动 $\Delta A$ 使
>
> $$
> \widehat{E} = \exp(A + \Delta A),
>   \qquad
>   \frac{\|\Delta A\|_1}{\|A\|_1} \le c_m\,\|2^{-s} A\|_1^{2m}, \tag{2.10}
> $$
>
> 其中 $c_m \approx \frac{(m!)^2}{(2m)!(2m+1)!}$。对 $m=13$，选定 $\theta_{13}$ 即可保证 $c_{13}\theta_{13}^{26} \le u$，整套算法仅需 $6$ 次矩阵乘（通过 Paterson–Stockmeyer 奇偶多项式求值）、$1$ 次 LU 求解与 $s$ 次平方。

**证明.** 记误差函数 $h_{2m+1}(z) \coloneqq \log\bigl(e^{-z} R_{m,m}(z)\bigr)$。由于 $R_{m,m}(z) = e^z\bigl(1 + (-1)^{m+1} \frac{(m!)^2}{(2m)!(2m+1)!} z^{2m+1} + O(z^{2m+2})\bigr)$，当 $|z|\le \theta_m$（落于 $q_m$ 与 $p_m$ 全部零点圆盘内部）时，$h_{2m+1}(z) = \sum_{k=2m+1}^\infty \alpha_k z^k$ 绝对收敛，且系数界给出 $\|h_{2m+1}(B)\|_1 \le \sum_{k=2m+1}^\infty |\alpha_k|\,\|B\|_1^k \le c_m \|B\|_1^{2m+1}$。令 $\Delta B \coloneqq h_{2m+1}(B)$，因 $B$ 与 $\Delta B$ 可交换，有 $R_{m,m}(B) = \exp(B)\exp(\Delta B) = \exp(B + \Delta B)$。连续平方 $s$ 次即得

$$
\widehat{E} = \bigl(\exp(B + \Delta B)\bigr)^{2^s} = \exp\bigl(2^s B + 2^s \Delta B\bigr) = \exp(A + \Delta A),
$$

其中 $\Delta A \coloneqq 2^s \Delta B$ 满足 $\|\Delta A\|_1 \le 2^s c_m \|2^{-s} A\|_1^{2m+1} = c_m \|2^{-s} A\|_1^{2m}\,\|A\|_1$，证毕。 $\blacksquare$

对于一般矩阵方程 (2.8) 与一般解析函数 $f(A)$，正交 Schur 分解将问题完全化归为稳定、可逐块回代的三角结构。

> [!IMPORTANT] 定理 2.14（Bartels–Stewart 算法与 Schur–Parlett 矩阵函数递推）
> 1. **Sylvester 方程唯一性与 Bartels–Stewart 算法**：方程 $AX + XB = C$ 对任意右端 $C\in{\mathbb{C}}^{m\times n}$ 存在唯一解，当且仅当 $\Lambda(A)\cap\Lambda(-B) = \emptyset$（即对一切特征值 $\lambda\in\Lambda(A),\ \mu\in\Lambda(B)$ 均有 $\lambda+\mu\neq 0$）。**Bartels–Stewart 算法**（Bartels–Stewart algorithm）先求 Schur 分解 $A = U T_A U^*$、$B = V T_B V^*$，令 $\widetilde{X} \coloneqq U^* X V,\ \widetilde{C} \coloneqq U^* C V$，将方程化为三角形式 $T_A \widetilde{X} + \widetilde{X} T_B = \widetilde{C}$。按列序号 $j=1,\dots,n$ 依次求解上三角系统
>
> $$
> \bigl(T_A + (T_B)_{jj} I_m\bigr)\,\widetilde{x}_j
>     = \widetilde{c}_j - \sum_{k=1}^{j-1} (T_B)_{kj}\,\widetilde{x}_k, \tag{2.11}
> $$
>
>   最终还原 $X = U \widetilde{X} V^*$（实矩阵采用实 Schur 形式，对 $2\times 2$ 对角块解 $2m\times 2m$ 耦合上三角系统），总算术代价为 $O(m^3 + n^3)$。特别地，对 Lyapunov 方程 (2.9)，若 $A$ 为 Hurwitz 稳定阵（所有特征值满足 $\operatorname{Re}\lambda < 0$），则唯一解可显式表为 $P = \int_0^\infty e^{A^T t} Q e^{A t}\,\mathrm{d} t$，且 $Q\succ 0$ 蕴含 $P\succ 0$。
> 2. **Schur–Parlett 分块递推**：计算一般解析矩阵函数 $f(A)$ 时，先求**重排分块 Schur 分解** $A = Q T Q^*$，使聚集于阈值 $\delta$ 内的相近特征值归入同一对角块 $T_{ii}$ 而不同块间谱严格分离（$\Lambda(T_{ii})\cap\Lambda(T_{jj})=\emptyset,\ i\neq j$）。令 $F \coloneqq f(T)$（同样为分块上三角阵）。对角块 $F_{ii} = f(T_{ii})$ 可在谱均值 $\sigma_i = \frac{1}{n_i}\operatorname{Tr}(T_{ii})$处展开 Taylor 级数求值，分块时须使收敛圆覆盖块内全部特征值；各超对角块 $F_{ij}$（$i<j$）按超对角线层 $j-i = 1,2,\dots$ 依次解 Sylvester 方程
>
> $$
> T_{ii} F_{ij} - F_{ij} T_{jj}
>     = F_{ii} T_{ij} - T_{ij} F_{jj}
>       + \sum_{k=i+1}^{j-1} \bigl(F_{ik} T_{kj} - T_{ik} F_{kj}\bigr), \tag{2.12}
> $$
>
>   最后输出 $f(A) = Q F Q^*$。

**证明.** (1) 将矩阵按列拉直，方程 $AX+XB=C$ 等价于线性系统 $(I_n\otimes A + B^T\otimes I_m)\operatorname{vec}(X) = \operatorname{vec}(C)$。利用 Schur 分解 $A = U T_A U^*$、$B = V T_B V^*$，算子 $(V^T\otimes U^*)(I_n\otimes A + B^T\otimes I_m)(\overline{V}\otimes U) = I_n\otimes T_A + T_B^T\otimes I_m$ 为块下三角矩阵（其对角块 $T_A + (T_B)_{jj}I_m$ 均为上三角阵），全部特征值恰为 $\lambda_i(A)+\mu_j(B)$（$1\le i\le m,\ 1\le j\le n$），故唯一可解当且仅当 $\Lambda(A)\cap\Lambda(-B)=\emptyset$。将 $U T_A U^* X + X V T_B V^* = C$ 左乘 $U^*$、右乘 $V$ 即得 $T_A \widetilde{X} + \widetilde{X} T_B = \widetilde{C}$，取第 $j$ 列并利用 $T_B$ 上三角性（$(T_B)_{kj}=0$ 对 $k>j$）立得式 (2.11)；每步系数矩阵 $T_A + (T_B)_{jj} I_m$ 主对角元为 $\lambda_i(A)+\mu_j(B)\neq 0$，直接回代即解。对于 Hurwitz 阵 $A$，积分 $P = \int_0^\infty e^{A^T t} Q e^{A t}\,\mathrm{d} t$ 指数绝对收敛，直接分部积分验算：

$$
A^T P + P A = \int_0^\infty \frac{\mathrm{d}}{\mathrm{d} t}\bigl(e^{A^T t} Q e^{A t}\bigr)\,\mathrm{d} t
  = \Bigl[e^{A^T t} Q e^{A t}\Bigr]_0^\infty = -Q,
$$

且对任意非零 $x\in{\mathbb{R}}^n$，若 $Q\succ 0$ 则 $x^T P x = \int_0^\infty (e^{At}x)^T Q (e^{At}x)\,\mathrm{d} t > 0$。

(2) 由 $f(A) = Q f(T) Q^*$，且 $T$ 分块上三角蕴含多项式与 Cauchy 积分 $(zI-T)^{-1}$ 均分块上三角，故 $F = f(T)$ 分块上三角且对角块为 $F_{ii} = f(T_{ii})$。比较交换恒等式 $T F = F T$ 的第 $(i,j)$ 块（$i<j$）：

$$
\sum_{k=i}^{j} T_{ik} F_{kj} = \sum_{k=i}^{j} F_{ik} T_{kj}.
$$

将 $k=i$ 与 $k=j$ 两项移至左端与右端整理，即得 Sylvester 方程 (2.12)。由 (1)，块间谱不相交保证各方程唯一可解。对于非正规块，灵敏度取决于映射 $Y\mapsto T_{ii}Y-YT_{jj}$ 的最小奇异值，仅凭特征值间距无法控制逆算子范数。 $\blacksquare$

### 2.2.2 广义特征值问题与 QZ 算法

在有限元结构振动（$K x = \lambda M x$，刚度阵与质量阵）、广义主成分分析与控制理论描述符系统中，特征值问题以**矩阵束**（matrix pencil）$(A,B)$ 的**广义特征值问题**（generalized eigenvalue problem）形式出现：

$$
A x = \lambda B x, \qquad A, B\in{\mathbb{C}}^{n\times n},\ x\neq 0. \tag{2.13}
$$

若 $B$ 奇异，问题可能包含无穷大特征值（对应 $B x = 0,\ Ax\neq 0$）；即使 $B$ 非奇异，显式求逆形成 $B^{-1}A$ 也会在 $\kappa_2(B)\gg 1$ 时引发严重舍入损失，并破坏对称性。

> [!IMPORTANT] 命题 2.15（对称正定束 Cholesky 约化与一般矩阵束 QZ 算法）
> 1. **对称正定束约化**：设 $A = A^T\in{\mathbb{R}}^{n\times n}$ 且 $B = B^T \succ 0$。对 $B$ 作 Cholesky 分解 $B = L L^T$ 并令 $y \coloneqq L^T x$，则式 (2.13) 等价于标准实对称特征值问题
>
> $$
> \widetilde{A} y = \lambda y, \qquad \widetilde{A} \coloneqq L^{-1} A L^{-T}.
> $$
>
>   由此立知全部广义特征值皆为实数，且存在完备的 $B$-正交特征向量基满足 $x_i^T B x_j = \delta_{ij}$ 与 $x_i^T A x_j = \lambda_i \delta_{ij}$。但当 $\kappa_2(B)\gg 1$ 时，$\widetilde{A}$ 构造步骤误差按 $\kappa_2(B) u$ 放大，须谨慎监测。
> 2. **广义 Schur 分解与 QZ 算法**：对任意一般矩阵束 $(A,B)\in{\mathbb{C}}^{n\times n}\times{\mathbb{C}}^{n\times n}$，存在酉矩阵 $Q, Z\in{\mathbb{C}}^{n\times n}$ 使得 $S \coloneqq Q^* A Z$ 与 $T \coloneqq Q^* B Z$ 同时为上三角矩阵（称为**广义 Schur 分解**，generalized Schur decomposition；实矩阵束则有实正交阵 $Q,Z$ 使 $S$ 为拟上三角、$T$ 为上三角）。在复上三角形式下，正则矩阵束的广义特征值由对角元比值给出：$\lambda_i = S_{ii}/T_{ii}$（若 $T_{ii}=0$ 且 $S_{ii}\neq 0$ 则为 $\lambda_i=\infty$；若 $S_{ii}=T_{ii}=0$ 则束为奇异束）。**QZ 算法**（QZ algorithm）分两阶段正交实现：(a) 先用正交等价变换将 $B$ 化为上三角，再交替以左侧 Givens 旋转消去 $A$ 下三角元素并以右侧 Givens 旋转恢复 $B$ 的上三角性，有限步将 $(A,B)$ 约化为**Hessenberg–三角形式**（$H$ 上 Hessenberg、$T$ 上三角）；(b) 对 $(H,T)$ 执行隐式双位移 QZ 追赶凸起迭代，当 $T$ 可逆时等价于对 $H T^{-1}$ 作隐式 QR 迭代，若 $T$ 有零对角元则先分离无穷特征值，总代价 $O(n^3)$ 且无条件后向稳定，计算结果满足 $Q^*(A+\Delta A)Z = \widehat{S},\ Q^*(B+\Delta B)Z = \widehat{T}$ 且 $\|\Delta A\|_F = O(u\|A\|_F),\ \|\Delta B\|_F = O(u\|B\|_F)$。

**证明.** (1) 将 $B = L L^T$ 与 $x = L^{-T} y$ 代入 $A x = \lambda B x$，左乘 $L^{-1}$ 即得 $L^{-1} A L^{-T} y = \lambda y$。因 $\widetilde{A}^T = \widetilde{A}$，由实对称谱定理存在正交特征阵 $Y=[y_1,\dots,y_n]$ 满足 $Y^T Y = I_n$ 与 $Y^T \widetilde{A} Y = \Lambda$。还原 $X = L^{-T} Y$，立得 $X^T B X = Y^T L^{-1} L L^T L^{-T} Y = I_n$ 及 $X^T A X = \Lambda$。

(2) 对复矩阵束广义 Schur 存在性作归纳证明（$n=1$ 平凡）。若存在标量 $\mu$ 使 $\det(A-\mu B)=0$（或 $B$ 奇异取 $\beta=0,\ \alpha=1$），必存在非零对 $(\alpha,\beta)\neq(0,0)$ 与单位向量 $z_1$ 满足 $\beta A z_1 = \alpha B z_1$。取首列为 $z_1$ 的酉阵 $Z_1$，令 $w$ 为 $A z_1, B z_1$ 中非零者的单位化方向（若皆零则任取单位向量）并扩充为首列为 $w$ 的酉阵 $Q_1$。因 $A z_1, B z_1$ 均与 $w$ 共线，$Q_1^* A Z_1$ 与 $Q_1^* B Z_1$ 的第一列除 $(1,1)$ 元外全为零。对其右下角 $(n-1)\times(n-1)$ 子束应用归纳假设即完成广义 Schur 构造。QZ 算法的每步均仅作左右酉/正交变换，无矩阵求逆，故满足严格双矩阵后向稳定性。 $\blacksquare$

> **注 2.16（实用 SVD 计算：Golub–Kahan 双对角化与隐式零位移 QR）**：
尽管 SVD 在理论上与 $A^T A$ 的特征值分解等价，但由定理 2.5 可知显式构造 $A^T A$ 可能使小奇异值 $\sigma_i < \sqrt{u}\sigma_1$ 彻底淹没于舍入误差。工业标准 **Golub–Kahan–Reinsch SVD 算法**完全避开 $A^T A$，分两阶段执行：(1) **双对角化约化**：对 $A\in{\mathbb{R}}^{m\times n}$（$m\ge n$）交替施以左侧与右侧 Householder 反射，在 $4mn^2 - \frac{4}{3}n^3$ 次运算内将 $A$ 正交化归为上双对角矩阵 $B = U_0^T A V_0$（仅主对角与第一超对角非零）；(2) **隐式双对角 QR 迭代**：通过 Givens 旋转在双对角阵 $B$ 上直接追赶凸起，隐式实现对称三对角阵 $B^T B$ 的 Wilkinson 位移 QR（在接近零奇异值时采用 Demmel–Kahan 隐式零位移步骤），可高相对精度地计算双对角阵的极小奇异值。原矩阵的奇异值精度还受到第一阶段约化误差的限制。第 3 章的稀疏最小二乘算法 LSQR 正是该双对角化过程在大型稀疏矩阵上的 Krylov 化版本。

## 2.3 非线性方程组、同伦延拓与非线性最小二乘

当方程化为非线性映射 $F:{\mathbb{R}}^n\to{\mathbb{R}}^n$ 的求根问题 $F(x)=0$，或超定残差 $r:{\mathbb{R}}^n\to{\mathbb{R}}^m$（$m\ge n$）的最小二乘拟合 $\min_x \frac{1}{2}\|r(x)\|_2^2$ 时，稠密矩阵分解构成每步局部线性化模型的核心求解步骤。

> [!NOTE] 定义 2.17（Newton 线性化、全局阻尼与同伦延拓）
> 设 $F:{\mathbb{R}}^n\to{\mathbb{R}}^n$ 连续可微，Jacobian 矩阵为 $J_F(x)\in{\mathbb{R}}^{n\times n}$。
>
> 1. **Newton 迭代**：在当前点 $x_k$ 作一阶 Taylor 线性化 $F(x_k)+J_F(x_k)p = 0$，通过选主元 LU（或 QR）解线性方程 $J_F(x_k)p_k = -F(x_k)$，并更新 $x_{k+1} = x_k + \alpha_k p_k$。纯 Newton 取 $\alpha_k=1$；为实现全局收敛，引入评价函数 $\phi(x) \coloneqq \frac{1}{2}\|F(x)\|_2^2$，由于 $\nabla\phi(x_k)^T p_k = (J_F(x_k)^T F(x_k))^T(-J_F(x_k)^{-1}F(x_k)) = -\|F(x_k)\|_2^2 < 0$，Newton 方向恒为 $\phi$ 的严格下降方向，可通过 Armijo 回溯线搜索选取步长 $\alpha_k\in(0,1]$。
> 2. **同伦延拓**（homotopy continuation）：当强非线性使局部线性化无合适初值时，构造易解辅助映射 $G(x)=0$（初解 $x(0)$ 已知）与单参数同伦 $H(x, t) \coloneqq t F(x) + (1-t) G(x) = 0$（$t\in[0,1]$）。沿正则解曲线 $(x(s), t(s))$ 微分得 Davidenko 微分方程 $H_x \dot{x} + H_t \dot{t} = 0$。采用**预测-校正**框架：切向预测一步后以 Newton 法拉回流形 $H=0$；若在折点（turning point）处 $H_x$ 奇异，则引入弧长约束 $\|\dot{x}\|_2^2 + \dot{t}^2 = 1$ 的伪弧长延拓，使增广 Jacobian $\begin{pmatrix}H_x & H_t \\ \dot{x}^T & \dot{t}\end{pmatrix}$ 保持满秩平滑越过折点。

下面的定理一方面给出 Newton 法在单根邻域的严格二次收敛证明，另一方面陈述无须预知根存在性的半局部 Newton–Kantorovich 判据。

> [!IMPORTANT] 定理 2.18（Newton 法的局部二次收敛与 Newton–Kantorovich 定理）
> 设 $F:U\subseteq{\mathbb{R}}^n\to{\mathbb{R}}^n$ 在开集 $U$ 上连续可微，且 $J_F$ 满足 $L$-Lipschitz 连续：$\|J_F(x)-J_F(y)\|_2 \le L\|x-y\|_2$（$\forall x,y\in U$）。
>
> 1. **局部二次收敛**：设 $x^*\in U$ 为单根，即 $F(x^*)=0$ 且 $J_F(x^*)$ 非奇异，记 $\beta \coloneqq \|J_F(x^*)^{-1}\|_2$。取半径 $\delta > 0$ 使闭球 $\overline{B}_\delta(x^*)\subseteq U$ 且 $\delta < \frac{1}{2\beta L}$。则对任意初值 $x_0\in \overline{B}_\delta(x^*)$，纯 Newton 序列 $x_{k+1}=x_k - J_F(x_k)^{-1}F(x_k)$ 良定义、始终留在 $\overline{B}_\delta(x^*)$ 内，且满足二次收敛估计
>
> $$
> \|x_{k+1} - x^*\|_2 \le \beta L\,\|x_k - x^*\|_2^2, \qquad \forall k\ge 0. \tag{2.14}
> $$
> 2. **Newton–Kantorovich 半局部定理**：若仅在初值 $x_0$ 处已知 $J_F(x_0)$ 可逆，$\|J_F(x_0)^{-1}\|_2\le\beta_0$，首步步长 $\|J_F(x_0)^{-1}F(x_0)\|_2\le \eta_0$，且无量纲判据 $h_0 \coloneqq \beta_0 L \eta_0 \le \frac{1}{2}$，定义无奇点半径 $r_- \coloneqq \frac{2\eta_0}{1+\sqrt{1-2h_0}}$；当 $h_0 > 0$ 时它等价于 $\frac{1-\sqrt{1-2h_0}}{h_0}\eta_0$，而当 $L=0$ 或 $\eta_0=0$ 导致 $h_0=0$ 时则直接给出 $r_- = \eta_0$。只要 $\overline{B}_{r_-}(x_0)\subseteq U$，则无需预先假设根存在，Newton 迭代即保证良定义并收敛至 $\overline{B}_{r_-}(x_0)$ 内的唯一根 $x^*$，满足初值界 $\|x_0 - x^*\|_2 \le r_- \le 2\eta_0$ 以及对一切 $k\ge 1$ 成立的先验误差界 $\|x_k - x^*\|_2 \le \frac{(2h_0)^{2^k - 1}}{2^{k-1}}\eta_0$（该半局部判据与卷三第 3 章压缩映射及 Newton 迭代代码相互印证）。

**证明.** 证明 (1)。记误差 $e_k \coloneqq x_k - x^*$，对 $k$ 归纳证明 $\|e_k\|_2 \le \delta$ 且 (2.14) 成立。初始步 $\|e_0\|_2 \le \delta$ 已知。设第 $k$ 步满足 $\|e_k\|_2\le\delta$。首先由 Lipschitz 条件得

$$
\|J_F(x^*)^{-1}\bigl(J_F(x_k) - J_F(x^*)\bigr)\|_2
  \le \beta L \|e_k\|_2 \le \beta L \delta < \frac{1}{2}.
$$

由 Banach 扰动引理（第 1 章习题 1.5），$J_F(x_k) = J_F(x^*)\bigl(I + J_F(x^*)^{-1}(J_F(x_k)-J_F(x^*))\bigr)$ 非奇异，且其逆一致有界：

$$
\|J_F(x_k)^{-1}\|_2 \le \frac{\beta}{1 - \beta L\|e_k\|_2} < 2\beta. \tag{2.15}
$$

接着利用 $F(x^*)=0$ 与微积分基本定理写出误差递推式：

$$
\begin{aligned}
e_{k+1}
  &= e_k - J_F(x_k)^{-1}\bigl(F(x_k) - F(x^*)\bigr) \\
  &= J_F(x_k)^{-1}\bigl(J_F(x_k)e_k - (F(x_k) - F(x^*))\bigr) \\
  &= J_F(x_k)^{-1}\int_0^1 \bigl(J_F(x_k) - J_F(x^* + t e_k)\bigr) e_k\,\mathrm{d} t.
\end{aligned}
$$

结合 (2.15) 与 $J_F$ 的 $L$-Lipschitz 连续性取范数：

$$
\begin{aligned}
\|e_{k+1}\|_2
  &\le \|J_F(x_k)^{-1}\|_2 \int_0^1 L(1-t)\|e_k\|_2^2\,\mathrm{d} t \\
  &\le 2\beta \cdot \frac{L}{2}\|e_k\|_2^2 = \beta L \|e_k\|_2^2.
\end{aligned}
$$

最后由 $\beta L \delta < \frac{1}{2}$ 立得 $\|e_{k+1}\|_2 \le (\beta L\delta)\|e_k\|_2 < \frac{1}{2}\|e_k\|_2 < \delta$，归纳完成且 $x_k\to x^*$ 二次收敛（有效数字每步翻倍）。对于 (2)，通过标量优函数 $q(t) \coloneqq \frac{1}{2}L t^2 - \frac{1}{\beta_0}t + \frac{\eta_0}{\beta_0}$ 构造单调递增标量序列 $t_{k+1} = t_k - q(t_k)/q'(t_k)$ 控制 $\|x_{k+1}-x_k\|_2 \le t_{k+1}-t_k$，因 $h_0\le\frac{1}{2}$ 保证 $q$ 有实根 $r_-$，故 $\{x_k\}$ 为 Cauchy 列并收敛至根 $x^*$。 $\blacksquare$

当观测数 $m$ 大于参数维数 $n$ 时，通常不存在精确零点，需转向非线性最小二乘拟合。

> [!NOTE] 定义 2.19（Gauss–Newton 法与 Levenberg–Marquardt 方法）
> 设光滑残差映射 $r:{\mathbb{R}}^n\to{\mathbb{R}}^m$（$m\ge n$），目标是极小化 $\phi(x) \coloneqq \frac{1}{2}\|r(x)\|_2^2$。记 Jacobian 矩阵 $J(x)\coloneqq J_r(x)\in{\mathbb{R}}^{m\times n}$，则精确梯度与 Hessian 为
>
> $$
> \nabla\phi(x) = J(x)^T r(x),
>   \qquad
>   \nabla^2\phi(x) = J(x)^T J(x) + \sum_{i=1}^{m} r_i(x)\,\nabla^2 r_i(x). \tag{2.16}
> $$
>
>
> 1. **Gauss–Newton 法**：忽略含二阶导数的残差项 $\sum_i r_i \nabla^2 r_i$，以线性化最小二乘子问题 $p_k^{\mathrm{GN}} \coloneqq \operatorname*{arg\,min}_{p\in{\mathbb{R}}^n} \frac{1}{2}\|r(x_k) + J(x_k) p\|_2^2$ 生成更新步（等价于解 $(J_k^T J_k)p = -J_k^T r_k$，数值上用 QR 求解）。在小残差（$\|r(x^*)\|_2\approx 0$）且 $J(x^*)$ 列满秩时接近二次收敛。
> 2. **Levenberg–Marquardt 方法**（LM）：为防止 $J_k$ 病态或步长过大，引入阻尼参数 $\lambda_k > 0$，求解正则化线性最小二乘
>
> $$
> p_k^{\mathrm{LM}}
>     \coloneqq \operatorname*{arg\,min}_{p\in{\mathbb{R}}^n} \frac{1}{2}\left\|
>       \begin{pmatrix} J_k \\ \sqrt{\lambda_k}\,I_n \end{pmatrix} p
>       + \begin{pmatrix} r_k \\ 0 \end{pmatrix}
>     \right\|_2^2, \tag{2.17}
> $$
>
>   其正规方程为 $(J_k^T J_k + \lambda_k I_n)p = -J_k^T r_k$。实现上直接对 $(m+n)\times n$ 增广矩阵做 Householder QR（或利用 $J_k$ 的 QR 后用 Givens 旋转消去 $\sqrt{\lambda_k}I_n$），避免 $J_k^T J_k$ 的条件数平方。迭代中计算**信赖域增益比**
>
> $$
> \rho_k \coloneqq \frac{\phi(x_k) - \phi(x_k + p_k)}{m_k(0) - m_k(p_k)},
>     \qquad m_k(p) \coloneqq \frac{1}{2}\|r_k + J_k p\|_2^2.
> $$
>
>   若 $\rho_k > 0$ 则接受步长，且当 $\rho_k$ 接近 $1$ 时减小 $\lambda_k$ 以加速进入 Gauss–Newton 区；否则拒绝步长并增大 $\lambda_k$ 收缩步幅。

下面的命题揭示了 Levenberg–Marquardt 阻尼参数的双重几何与谱意义：它既是球面信赖域约束的精确 Lagrange 乘子，又是对病态奇异方向实施的 Tikhonov 谱滤波。

> [!IMPORTANT] 命题 2.20（Levenberg–Marquardt 的信赖域最优性与谱滤波机制）
> 固定当前点处的 $r\in{\mathbb{R}}^m$ 与 $J\in{\mathbb{R}}^{m\times n}$，记局部模型 $m(p) \coloneqq \frac{1}{2}\|r + Jp\|_2^2$。
>
> 1. **信赖域全局最优性**：若存在 $\lambda\ge 0$ 与向量 $p\in{\mathbb{R}}^n$ 满足
>
> $$
> (J^T J + \lambda I_n) p = -J^T r,
>     \qquad \|p\|_2 \le \Delta,
>     \qquad \lambda(\|p\|_2 - \Delta) = 0,
> $$
>
>   则 $p$ 是信赖域子问题 $\min_{\|v\|_2\le \Delta} m(v)$ 的全局极小解。
> 2. **奇异谱滤波与增益上界**：设 $J = \sum_{i=1}^n \sigma_i u_i v_i^T$ 为精简 SVD（$\sigma_i\ge 0$）。对任意 $\lambda > 0$，LM 步具有显式展开
>
> $$
> p(\lambda) = -\sum_{i=1}^{n} \frac{\sigma_i}{\sigma_i^2 + \lambda}\,(u_i^T r)\,v_i. \tag{2.18}
> $$
>
>   每个奇异方向的滤波增益满足一致上界 $\frac{\sigma_i}{\sigma_i^2 + \lambda} \le \frac{1}{2\sqrt{\lambda}}$；当 $\lambda\to 0^+$ 时 $p(\lambda)\to -J^+ r$（最小范数 Gauss–Newton 步），当 $\lambda\to+\infty$ 时 $p(\lambda) = -\frac{1}{\lambda} J^T r + O(\lambda^{-2})$（沿负梯度的小步最速下降）。

**证明.** (1) 构造加罚二次函数 $\widetilde{m}(v) \coloneqq m(v) + \frac{\lambda}{2}\|v\|_2^2$。因 $J^T J + \lambda I_n$ 半正定，$\widetilde{m}$ 全局凸，其梯度为 $\nabla\widetilde{m}(v) = (J^T J + \lambda I_n)v + J^T r$。由假设 $\nabla\widetilde{m}(p) = 0$，故 $p$ 是 $\widetilde{m}$ 的全局极小点，即对任意满足 $\|v\|_2\le\Delta$ 的 $v$ 有 $\widetilde{m}(v)\ge\widetilde{m}(p)$。移项并利用互补松弛条件 $\lambda(\|p\|_2-\Delta)=0$（若 $\lambda>0$ 则 $\|p\|_2=\Delta\ge\|v\|_2$）：

$$
m(v) - m(p) \ge \frac{\lambda}{2}\bigl(\|p\|_2^2 - \|v\|_2^2\bigr) \ge 0.
$$

因此 $p$ 在球 $\|v\|_2\le\Delta$ 上全局极小化 $m$。

(2) 将 $J = U\Sigma V^T$（$U^T U = I_n$）代入 $(J^T J + \lambda I_n)p = -J^T r$，得 $V(\Sigma^2 + \lambda I_n)V^T p = -V\Sigma U^T r$。左乘 $V(\Sigma^2+\lambda I_n)^{-1}V^T$ 立得 (2.18)。由初等不等式 $(\sigma_i - \sqrt{\lambda})^2 \ge 0$ 展开即得 $\sigma_i^2 + \lambda \ge 2\sigma_i\sqrt{\lambda}$，故 $\frac{\sigma_i}{\sigma_i^2+\lambda}\le \frac{1}{2\sqrt{\lambda}}$（等号在 $\sigma_i=\sqrt{\lambda}$ 处取得）。极限行为直接由式 (2.18) 令 $\lambda\to 0^+$ 与 $\lambda\to+\infty$ 读出。 $\blacksquare$

#### 例 2.21（大残差与近奇异 Jacobian 下 Gauss–Newton 失速与 LM 修复）

考虑两类典型的非线性最小二乘陷阱：

1. **大残差发散**：一维拟合模型 $r_1(x) = x + 1,\ r_2(x) = \gamma x^2 + x - 1$，驻点在 $x^*=0$（此时 $r(0)=(1,-1)^T$ 非零）。计算得 $J(0)^T J(0) = 2$，二阶残差曲率项 $\sum r_i(0)r_i''(0) = (-1)(2\gamma) = -2\gamma$，精确 Hessian 为 $\phi''(0)=2(1-\gamma)$（只要 $\gamma<1$，$x^*=0$ 即为严格局部极小点）。Gauss–Newton 在 $x^*=0$ 邻域的一阶渐近迭代因子为 $\bigl|(J^T J)^{-1}\sum r_i r_i''\bigr| = |\gamma|$：当 $\gamma = 0.9$ 时降为极慢线性收敛；若取大负曲率 $\gamma<-1$（例如 $\gamma=-2$，此时 $\phi''(0)=6>0$ 且 $x^*=0$ 为唯一全局极小点），大残差二阶项使 $|\gamma|>1$，纯 Gauss–Newton 步围绕极小点振荡发散，而 LM 通过阻尼项 $\lambda I$ 与增益比拒绝机制强制保证目标函数单调下降。
2. **指数衰减参数拟合**：拟合 $y_i \approx \theta_0 e^{-\theta_1 t_i}\cos(\theta_2 t_i + \theta_3)$ 时，远离真值处的 Jacobian 矩阵常高度病态（如 $\theta_0\approx 0$ 处关于 $\theta_1,\theta_2,\theta_3$ 的偏导同时退化）。纯 Gauss–Newton 会沿近零奇异方向产生过大越界步，而 LM 的谱滤波器 (2.18) 自动把小奇异方向压回安全步幅，在逼近最优解后将 $\lambda\to 0$ 恢复快速收敛。

> [!WARNING] 重根退化与大残差线性化陷阱
> 定理 2.18 的局部二次收敛依赖 $J_F(x^*)$ 非奇异。对重根方程 $f(x)=(x-1)^2=0$，Newton 迭代满足 $x_{k+1}-1=\frac12(x_k-1)$，仅有线性收敛。若用展开式 $x^2-2x+1$ 求值，$O(u)$ 的绝对舍入误差就可能掩盖距根 $O(\sqrt{u})$ 处的函数值。在非线性最小二乘中，Gauss–Newton 法忽略了 $\sum_i r_i\nabla^2 r_i$，这项曲率在极小点处若不可忽略，迭代可能只线性收敛，甚至失去局部稳定性。

## 2.4 数值实验：手写 Householder QR、位移 Hessenberg QR 与 LM 求解器

本节用纯 Python（NumPy / SciPy）构建三合一数值实验，逐项验证本章的核心分解与算法机制（工业生产中稠密分解由 `LAPACK` 分块 BLAS-3 内核执行，非线性最小二乘由 `scipy.optimize.least_squares` 封装）：

1. 从零实现 Householder QR 求解器，在 $\varepsilon=10^{-7}, 10^{-8}, 10^{-10}$ 的 Läuchli 病态矩阵上对比正规方程与 Householder QR 的相对解误差及正交性 $\max_{i,j}|(Q^TQ-I)_{ij}|$；
2. 从零实现上 Hessenberg 正交约化与 Wilkinson 位移 QR 特征值迭代，验证对 $6\times 6$ 实对称阵的精确特征值恢复，并量化 $12\times 12$ 非正规 Jordan 块在 $10^{-12}$ 扰动下的伪谱敏感性；
3. 从零实现基于增广 QR 的 Levenberg–Marquardt 求解器，拟合含噪阻尼余弦模型 $\theta_0 e^{-\theta_1 t}\cos(\theta_2 t+\theta_3)$，核验一阶最优性 $\|J^Tr\|_\infty$ 并与 SciPy 结果交叉校验。

### 手写 Householder QR、位移 Hessenberg QR 与增广 QR 版 LM 求解器

```python
import numpy as np
from scipy.optimize import least_squares

# 1. 手写 Householder QR 对比正规方程 (Lauchli 病态矩阵)
def householder_qr(A):
    m, n = A.shape
    R = A.astype(float).copy()
    Q = np.eye(m)
    for k in range(n):
        x = R[k:, k]
        s = 1.0 if x[0] >= 0.0 else -1.0
        v = x.copy()
        v[0] += s * np.linalg.norm(x)
        if not np.any(v):
            continue
        beta = 2.0 / np.dot(v, v)
        R[k:, k:] -= beta * np.outer(v, v @ R[k:, k:])
        Q[:, k:] -= beta * np.outer(Q[:, k:] @ v, v)
    return Q, R

x_true = np.array([1.23, -2.47, 3.19, -4.51])
nx = np.linalg.norm(x_true)
for eps in (1e-7, 1e-8, 1e-10):
    A = np.vstack([np.ones(4), eps * np.eye(4)])
    b = A @ x_true
    Q, R = householder_qr(A)
    x_qr = np.linalg.solve(R[:4, :4], (Q.T @ b)[:4])
    e_qr = np.linalg.norm(x_qr - x_true) / nx
    ort = np.max(np.abs(Q.T @ Q - np.eye(5)))
    try:
        L = np.linalg.cholesky(A.T @ A)
        y = np.linalg.solve(L, A.T @ b)
        x_ne = np.linalg.solve(L.T, y)
        ne_s = f"{np.linalg.norm(x_ne - x_true) / nx:.2e}"
    except np.linalg.LinAlgError:
        ne_s = "FAIL"
    assert e_qr < 1e-6 and ort < 1e-14
    print(f"e={eps:.0e}: QR={e_qr:.2e} "
          f"ort={ort:.1e} NE={ne_s}")

# 2. 手写 Hessenberg 约化 + Wilkinson 位移 QR 与伪谱炸裂
def hessenberg_reduce(A):
    n = A.shape[0]
    H = A.astype(float).copy()
    for k in range(n - 2):
        x = H[k + 1:, k]
        s = 1.0 if x[0] >= 0.0 else -1.0
        v = x.copy()
        v[0] += s * np.linalg.norm(x)
        nv = np.dot(v, v)
        if nv == 0.0:
            continue
        beta = 2.0 / nv
        H[k + 1:, k:] -= beta * np.outer(v, v @ H[k + 1:, k:])
        H[:, k + 1:] -= beta * np.outer(H[:, k + 1:] @ v, v)
    return np.triu(H, -1)

def shifted_qr_eigs(A, max_iter=200):
    H = hessenberg_reduce(A)
    n = H.shape[0]
    eigs, m = [], n
    for _ in range(max_iter):
        if m == 0:
            break
        if m == 1:
            eigs.append(H[0, 0])
            break
        sub = abs(H[m - 1, m - 2])
        scl = abs(H[m - 2, m - 2]) + abs(H[m - 1, m - 1])
        if sub <= 1e-13 * scl:
            eigs.append(H[m - 1, m - 1])
            m -= 1
            continue
        # Wilkinson 位移: 右下 2x2 块靠近末尾对角元的特征值
        a, b_ = H[m - 2, m - 2], H[m - 2, m - 1]
        c, d = H[m - 1, m - 2], H[m - 1, m - 1]
        tr, det = a + d, a * d - b_ * c
        disc = tr * tr - 4.0 * det
        if disc >= 0.0:
            r1 = 0.5 * (tr + np.sqrt(disc))
            r2 = 0.5 * (tr - np.sqrt(disc))
            mu = r1 if abs(r1 - d) < abs(r2 - d) else r2
        else:
            mu = d
        Q, R = np.linalg.qr(H[:m, :m] - mu * np.eye(m))
        H[:m, :m] = R @ Q + mu * np.eye(m)
    return np.sort(np.real(eigs))

rng = np.random.default_rng(7)
B = rng.normal(size=(6, 6))
S = B + B.T  # 实对称测试阵检验特征值精度
my_ev = shifted_qr_eigs(S)
ref_ev = np.sort(np.linalg.eigvalsh(S))
ev_err = np.max(np.abs(my_ev - ref_ev))
assert ev_err < 1e-12
print(f"Shifted QR eig err (6x6 sym): {ev_err:.2e}")

# 12x12 非正规 Jordan 块伪谱炸裂
J12 = np.diag(np.ones(11), 1)
J12_pert = J12.copy()
J12_pert[-1, 0] = 1e-12
max_rad = np.max(np.abs(np.linalg.eigvals(J12_pert)))
assert abs(max_rad - 0.1) < 1e-12
print(f"Jordan-12 pert=1e-12 -> max|eig|={max_rad:.4f}")

# 3. 手写增广 QR 版 Levenberg-Marquardt 非线性最小二乘
t = np.linspace(0.0, 4.0, 41)
th_true = np.array([2.5, 0.45, 3.2, 0.4])
y_obs = (th_true[0] * np.exp(-th_true[1] * t)
         * np.cos(th_true[2] * t + th_true[3])
         + 0.01 * rng.normal(size=t.size))

def res_fn(th):
    a, b_, w, ph = th
    return a * np.exp(-b_ * t) * np.cos(w * t + ph) - y_obs

def jac_fn(th):
    a, b_, w, ph = th
    e = np.exp(-b_ * t)
    cs, sn = np.cos(w * t + ph), np.sin(w * t + ph)
    return np.column_stack([e * cs, -a * t * e * cs,
                            -a * t * e * sn, -a * e * sn])

def lm_solve(th0, lam=1e-2, tol=1e-12, max_it=80):
    th = th0.astype(float).copy()
    k = len(th)
    for it in range(1, max_it + 1):
        r, J = res_fn(th), jac_fn(th)
        if np.max(np.abs(J.T @ r)) < tol:
            break
        aug_A = np.vstack([J, np.sqrt(lam) * np.eye(k)])
        aug_b = np.concatenate([-r, np.zeros(k)])
        Q, R = householder_qr(aug_A)
        p = np.linalg.solve(R[:k, :], (Q.T @ aug_b)[:k])
        r_new = res_fn(th + p)
        lin = r + J @ p
        pred = 0.5 * (np.dot(r, r) - np.dot(lin, lin))
        act = 0.5 * (np.dot(r, r) - np.dot(r_new, r_new))
        if act > 0.0 and pred > 0.0:
            th = th + p
            fac = 0.3 if act / pred > 0.75 else 0.7
            lam = max(lam * fac, 1e-12)
        else:
            lam = min(lam * 5.0, 1e8)
    return th, it

th0 = np.array([1.8, 0.2, 2.8, 0.1])
th_lm, iters = lm_solve(th0)
sp = least_squares(res_fn, th0, jac=jac_fn, method="lm",
                   ftol=1e-14, xtol=1e-14, gtol=1e-14)
opt = np.max(np.abs(jac_fn(th_lm).T @ res_fn(th_lm)))
diff_sp = np.linalg.norm(th_lm - sp.x)
assert opt < 1e-11 and diff_sp < 1e-10
print(f"LM it={iters:2d} |J^Tr|={opt:.2e} "
      f"diff_sp={diff_sp:.2e}")
print(f"LM fit: [{th_lm[0]:.4f}, {th_lm[1]:.4f}, "
      f"{th_lm[2]:.4f}, {th_lm[3]:.4f}]")
```

**实际运行输出与解读**：

```text
e=1e-07: QR=1.44e-16 ort=3.3e-16 NE=5.66e-03
e=1e-08: QR=2.16e-16 ort=3.3e-16 NE=FAIL
e=1e-10: QR=2.16e-16 ort=4.4e-16 NE=FAIL
Shifted QR eig err (6x6 sym): 5.33e-15
Jordan-12 pert=1e-12 -> max|eig|=0.1000
LM it=12 |J^Tr|=3.75e-13 diff_sp=3.38e-15
LM fit: [2.5021, 0.4496, 3.1989, 0.4015]
```

实验结果验证了本章的三个核心结论：(1) 在 Läuchli 病态矩阵上，当 $\varepsilon=10^{-7}$ 时正规方程相对误差已恶化至 $5.66\times 10^{-3}$，至 $\varepsilon=10^{-8}$ 与 $10^{-10}$ 时 $\operatorname{fl}(A^TA)$ 退化为奇异矩阵导致 Cholesky 分解中断，而手写 Householder QR 在三种情形下均维持 $3.3\times 10^{-16}\sim 4.4\times 10^{-16}$ 级正交性并保持 $2.16\times 10^{-16}$ 级求解精度；(2) 手写 Hessenberg 约化配 Wilkinson 位移 QR 迭代以 $5.33\times 10^{-15}$ 误差恢复 $6\times 6$ 对称阵的全部特征值，而 $12\times 12$ 非正规 Jordan 块仅在 $(12,1)$ 处受 $10^{-12}$ 扰动便产生半径为 $0.1000$ 的特征值偏移；(3) 增广 QR 版 LM 求解器从偏离真值较远的初值仅用 $12$ 步即稳健收敛，一阶最优性 $\|J^Tr\|_\infty = 3.75\times 10^{-13}$，与 `scipy.optimize.least_squares` 的差仅为 $3.38\times 10^{-15}$。

> [!NOTE] 多维视角与跨卷贯通：正交不变量、局部线性化与高维延拓
> 稠密矩阵分解与非线性求解是第十卷的核心计算基础，向前承接代数与分析，向后支撑稀疏、随机与优化算法：
>
> 1. **代数与几何接口**：Householder/Givens 正交群作用对应卷四第 1 章的欧氏等距群 $O(n)$；定理 2.8 的 SVD 低秩分解则是双边正交坐标下的极值几何刻画。
> 2. **稀疏与随机化接口**：定义 2.9 的 Hessenberg 约化将在第 3 章通过 Arnoldi/Lanczos 迭代延拓到百万维稀疏矩阵的 Krylov 子空间；Eckart–Young 截断界则是第 4 章随机化 SVD 与张量列车误差评估的精确基准。
> 3. **优化与可微编程接口**：定理 2.18 的 Newton–Kantorovich 论证是卷三第 3 章 Banach 压缩定理的二阶深化；式 (2.17) 的 Levenberg–Marquardt 阻尼思想直接演化为第 12 章的拟 Newton 曲率近似、卷七第 5 章的 Fisher–Rao 自然梯度（KL 信赖域最速下降）以及第 17 章的神经网络梯度流分析。

## 本章习题

1. **2.1** **[基础]**  求对称三对角矩阵 $A = \begin{pmatrix} 4 & -2 & 0 \\ -2 & 5 & -2 \\ 0 & -2 & 5 \end{pmatrix}$ 的精确 Cholesky 因子 $L$（$A=LL^T$），并验证每一步消元后的 Schur 补均严格对称正定。
2. **2.2** **[基础]**  对 $3\times 3$ 对角阵 $A=\operatorname{diag}(5,3,1)$，求其最佳秩 $1$ 逼近在谱范数与 Frobenius 范数下的精确误差；证明在 Frobenius 范数下最佳秩 $1$ 逼近唯一，而在谱范数下存在无穷多个最佳秩 $1$ 逼近。
3. **2.3** **[进阶]**  设非零向量 $x\in{\mathbb{R}}^m$。证明按式 (2.2) 构造的反射向量 $v = x + \operatorname{sign}(x_1)\|x\|_2 e_1$ 满足 $\|v\|_2^2 \ge 2\|x\|_2^2$；相反，若错取符号 $v_- = x - \operatorname{sign}(x_1)\|x\|_2 e_1$，当 $x = (1,\, 10^{-8})^T$ 时说明双精度浮点求值如何产生灾难性相消并破坏 $H(v_-)x$ 的清零精度。
4. **2.4** **[进阶]**  考察 $2\times 2$ 幂零 Jordan 块 $J = \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix}$。显式计算其预解算子 $(zI-J)^{-1}$ 的谱范数 $\|(zI-J)^{-1}\|_2$（对任意 $z\neq 0$），并据此确定其 $\varepsilon$-伪谱 $\Lambda_\varepsilon(J)$ 的精确几何半径，说明为何其半径按 $\sqrt{\varepsilon}$ 而非 $\varepsilon$ 缩放。
5. **2.5** **[挑战]**  对标量方程 $f(x) = x^2 - a = 0$（$a>0$），证明任意正初值 $x_0>0$ 均给出全局二次收敛的 Newton 序列，并推导精确误差恒等式 $x_{k+1}-\sqrt{a} = \frac{(x_k-\sqrt{a})^2}{2x_k}$。再考察重根方程 $g(x) = (x-1)^m = 0$（整数 $m\ge 2$），证明标准 Newton 迭代退化为渐近因子 $1-\frac{1}{m}$ 的线性收敛，而修正迭代 $x_{k+1} = x_k - m\frac{g(x_k)}{g'(x_k)}$ 可重新恢复局部二次收敛。
6. **2.6** **[编程]**  编写自包含 Python 程序完成两项数值诊断：（a）对 $5\times 4$ Läuchli 矩阵按 $\varepsilon\in\{10^{-5}, 10^{-7}, 10^{-8}, 10^{-10}\}$ 扫描，对比正规方程、Householder QR 与 SVD 求解最小二乘的相对误差，精确定位正规方程失效的阈值 $\varepsilon\sim\sqrt{u}$；（b）构造 $20$ 次 Wilkinson 多项式 $w(x)=\prod_{k=1}^{20}(x-k)$ 的伴随矩阵，对 $x^{19}$ 系数施加 $-2^{-23}$ 扰动后计算特征值，输出实部偏移量与最大虚部以印证多项式求根的极端病态性。
