# 第 6 章 具体线性代数：消元、体积、特征值与二次型

> [!TIP] 矩阵不是数字方格，而是空间的线性变形
> 在 ${\mathbb{R}}^2, {\mathbb{R}}^3, {\mathbb{R}}^n$ 中，一个 $m \times n$ 矩阵 $A$ 描述的是一台保持加法与数乘的几何机器：它把输入向量 $x \in {\mathbb{R}}^n$ 变为输出向量 $Ax \in {\mathbb{R}}^m$。从这条视角出发，高斯消元刻画了机器压扁了哪些方向，行列式衡量了面积与体积的缩放倍数，特征分解则找出了只伸缩不旋转的“主轴”。本章衔接卷四·第 1 章（多重线性、Clifford 与标准型）与卷十·第 2 章（数值线代与 SVD）。

## 6.1 高斯消元、秩与四大基本子空间

### 6.1.1 行阶梯形与 $LU$ 分解直觉

解线性方程组 $Ax = b$ 的核心操作只有三种**初等行变换**：(1) 交换两行；(2) 用非零常数乘某一行；(3) 把某一行的倍数加到另一行。它们都可逆，故不改变解集。

例如，消去方程组

$$
A = \begin{pmatrix} 1 & 2 & 1 \\ 2 & 5 & 0 \\ -1 & -1 & 4 \end{pmatrix}
$$

的下三角部分：依次做 $R_2 \leftarrow R_2 - 2R_1$、$R_3 \leftarrow R_3 + R_1$，再做 $R_3 \leftarrow R_3 - R_2$，得到上三角矩阵 $U$。若把每次消元用到的乘子（分别是 $2, -1, 1$）按位置记录进单位下三角矩阵 $L$，恰好有 $A = LU$：

$$
L = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ -1 & 1 & 1 \end{pmatrix}, \qquad
  U = \begin{pmatrix} 1 & 2 & 1 \\ 0 & 1 & -2 \\ 0 & 0 & 7 \end{pmatrix}.
$$

（直接相乘即可核验。）这就是 **$LU$ 分解**的本质：消元过程可以存档，以后换一个右端项 $b$ 时，只需解一次前代 $Ly = b$ 与一次回代 $Ux = y$，不必重做消元。

继续把每个非零行的首个非零元（称为**主元**, pivot）化为 $1$ 并把主元所在列的其余位置清零，便得到唯一的**简化行阶梯形**（RREF）。

### 6.1.2 线性无关、基、维数与秩–零化度定理

设 $V$ 是 ${\mathbb{R}}^n$ 的非空子空间（对加法与数乘封闭，必含零向量）。称向量组 $v_1, \dots, v_k$：

- **张成**（span）$V$：若每个 $v \in V$ 都可写成 $c_1 v_1 + \cdots + c_k v_k$（$c_i \in {\mathbb{R}}$）；
- **线性无关**（linearly independent）：若 $c_1 v_1 + \cdots + c_k v_k = 0$ 唯一推出 $c_1 = \cdots = c_k = 0$（即没有哪个向量能被其余向量线性凑出）；
- 构成 $V$ 的一组**基**（basis）：若既张成 $V$ 又线性无关。同一个子空间的任意两组基包含完全相同的向量个数，这个数字称为**维数** $\dim V$。

对 $m \times n$ 矩阵 $A$，其 RREF 中非零主元的个数称为**秩**（rank），记作 $r = \operatorname{rank} A$。每一列要么是**主元列**（共 $r$ 列），要么是**自由列**（共 $n - r$ 列）。齐次方程组 $Ax = 0$ 的解集称为**零空间** $\ker A$（或 $N(A)$）：每个自由变量都可以任意取值为 $1$（其余自由变量取 $0$），再由各主元行唯一反解出对应主元变量，从而生成恰好 $n - r$ 个线性无关的“特解基向量”。

> [!IMPORTANT] 定理 6.1（秩–零化度定理）
> 对任意 $m \times n$ 实矩阵 $A$，有
>
> $$
> \operatorname{rank} A + \dim\ker A = n.
> $$
>
>   更一般地，线性映射 $T : V \to W$（$V$ 有限维）满足 $\dim\operatorname{im} T + \dim\ker T = \dim V$。

**证明.** 记 $r = \operatorname{rank} A$ 为 RREF 中主元列个数。因为初等行变换等价于左乘可逆矩阵，不改变 $Ax = 0$ 的解集，也不改变列之间的线性关系。RREF 的 $r$ 个主元列是标准基向量 $e_1, \dots, e_r$，显线性无关，而每个自由列都是前若干主元列的线性组合，故 $\operatorname{im} A$ 的维数恰为 $r$。在 $Ax = 0$ 的 RREF 系统中，将第 $j$ 个自由变量设为 $1$、其余自由变量设为 $0$，唯一解出一个向量 $s_j \in \ker A$（$j = 1, \dots, n - r$）。这些 $s_j$ 在自由变量坐标处构成单位阵，故线性无关；且任意解向量 $x \in \ker A$ 在自由变量位置的值设为 $\alpha_j$ 时，$x - \sum \alpha_j s_j$ 的所有自由坐标为 $0$，回代迫使其主元坐标也为 $0$，故 $x = \sum \alpha_j s_j$。因此 $\dim\ker A = n - r$，相加即得 $n$。 $\blacksquare$

### 6.1.3 四大基本子空间的正交格局

任意 $m \times n$ 矩阵 $A$ 联系着四个核心子空间：输入空间 ${\mathbb{R}}^n$ 中的**行空间** $C(A^\top)$ 与**零空间** $N(A)$，以及输出空间 ${\mathbb{R}}^m$ 中的**列空间** $C(A)$ 与**左零空间** $N(A^\top)$。它们的维数与垂直关系极为对称：

- $\dim C(A) = \dim C(A^\top) = r$（行秩等于列秩，因为主元个数同时数出独立行与独立列）；
- $\dim N(A) = n - r$，且 $N(A) = C(A^\top)^\perp$：方程 $Ax = 0$ 按行展开正是“$A$ 的每一行与 $x$ 的点积都为 $0$”；
- $\dim N(A^\top) = m - r$，且 $N(A^\top) = C(A)^\perp$：方程 $A^\top y = 0$ 即 $y^\top A = 0$，表示“$y$ 与 $A$ 的每一列垂直”。

![矢量示意图](./figures/tikz-32e73aa890.svg)

线性映射 $A$ 的真实动作是一幅清爽的画面：它先把零空间分量全部压成 $0$，再把行空间一对一、满射地送到列空间。

## 6.2 矩阵乘法、基变换与行列式有向体积

### 6.2.1 矩阵作为线性变换、复合与相似矩阵

对标准基向量 $e_1, \dots, e_n$，矩阵乘法 $A e_j$ 恰好提取出 $A$ 的第 $j$ 列。因此**矩阵的每一列就是对应标准基向量变换后的去向**。例如平面逆时针旋转角 $\theta$ 的矩阵，只需看 $(1, 0) \mapsto (\cos\theta, \sin\theta)$ 与 $(0, 1) \mapsto (-\sin\theta, \cos\theta)$，立得

$$
R_\theta = \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix}.
$$

先做变换 $B$ 再做变换 $A$，复合映射 $x \mapsto A(Bx)$ 对应的矩阵就是乘积 $AB$（因此矩阵乘法天然满足结合律，却一般不满足交换律，因为三维旋转先后顺序不同结果不同）。

如果换一组新基 $p_1, \dots, p_n$（把它们作为列拼成可逆矩阵 $P$），同一向量的新坐标 $c$ 与旧坐标 $x$ 满足 $x = Pc$。那么线性变换 $x \mapsto Ax$ 在新基下的坐标变换为 $c \mapsto P^{-1} A (Pc) = (P^{-1} A P) c$。形如 $B = P^{-1} A P$ 的矩阵称为**相似**（similar）：它们代表*同一个线性变换*在不同坐标系下的记账方式，因而具有完全相同的秩、迹 $\operatorname{tr} A = \sum a_{ii}$、行列式与特征值。

### 6.2.2 行列式：有向面积与有向体积缩放因子

在 ${\mathbb{R}}^2$ 中，由列向量 $u = (a, c)^\top$ 与 $v = (b, d)^\top$ 围成的平行四边形的有向面积为

$$
\det\begin{pmatrix} a & b \\ c & d \end{pmatrix} = ad - bc.
$$

当把 $(u, v)$ 逆时针排布时结果为正，翻面（镜像反转定向）时为负，两向量共线压扁时为 $0$。在 ${\mathbb{R}}^n$ 中，**行列式** $\det A$ 是唯一满足以下三条公理的函数：(1) 对每一列保持线性；(2) 若有两列相同则 $\det A = 0$（由此推得交换两列反号）；(3) 单位阵 $\det I = 1$。它的几何意义是：**矩阵 $A$ 将任意区域的 $n$ 维有向体积乘以因子 $\det A$**。

![矢量示意图](./figures/tikz-5c04d912c2.svg)

这一几何画面立刻给出乘法公式 $\det(AB) = \det A \cdot \det B$：先做 $B$ 把体积缩放 $\det B$ 倍，再做 $A$ 把已缩放的体积继续乘以 $\det A$ 倍（代数上可借助初等矩阵分解验证：三种初等行变换分别对应乘数、交换变号与行倍加不变）。

具体计算采用**按行（或列）余子式展开**：记 $M_{ij}$ 为删去第 $i$ 行第 $j$ 列后的 $(n-1)\times(n-1)$ 行列式，代数余子式 $C_{ij} \coloneqq (-1)^{i+j} M_{ij}$，则

$$
\det A = \sum_{j=1}^n a_{ij} C_{ij}.
$$

（对于上/下三角矩阵，主对角线元素乘积即行列式，因此大矩阵求行列式通常先用高斯消元化三角，比余子式展开快得多。）

当 $\det A \neq 0$ 时，线性方程组 $Ax = b$ 有唯一解，且可用 **Cramer 法则**直接写出第 $j$ 个分量：记 $A_j(b)$ 为将 $A$ 的第 $j$ 列替换为 $b$ 后的矩阵，将 $b = \sum_{k=1}^n x_k a_k$ 代入并利用行列式按列多线性及重列为零：

$$
\det A_j(b) = \det\bigl(a_1, \dots, \sum_{k=1}^n x_k a_k, \dots, a_n\bigr) = x_j \det A
  \;\Longrightarrow\; x_j = \frac{\det A_j(b)}{\det A}.
$$

## 6.3 内积、特征分解、实对称阵与二次型

### 6.3.1 正交投影、Gram–Schmidt 正交化与最小二乘

在 ${\mathbb{R}}^n$ 中，标准内积（点积）$u \cdot v \coloneqq u^\top v = \sum_{i=1}^n u_i v_i$ 引出长度 $\|u\| \coloneqq \sqrt{u \cdot u}$。当 $u \cdot v = 0$ 时称两向量**正交**（垂直）。向量 $b$ 沿非零向量 $a$ 的正交投影为

$$
\operatorname{proj}_a(b) \coloneqq \frac{a^\top b}{a^\top a}\, a
$$

（校验误差 $b - \operatorname{proj}_a(b)$ 与 $a$ 的点积恰为 $0$）。

给定一组线性无关向量 $v_1, \dots, v_k$，反复减掉它在前面已正交化向量方向上的投影，就能构造出一组两两垂直且张成同一子空间的**标准正交基** $q_1, \dots, q_k$（**Gram–Schmidt 正交化**）：

$$
u_j \coloneqq v_j - \sum_{i=1}^{j-1} (q_i^\top v_j)\, q_i, \qquad q_j \coloneqq \frac{u_j}{\|u_j\|} \qquad (j = 1, \dots, k).
$$

（线性无关保证了每个 $u_j \neq 0$，不会除以零。）

当超定方程组 $Ax = b$（方程多于未知数）无精确解时，目标转为寻找**最小二乘解** $\hat{x}$，使误差长度 $\|b - A\hat{x}\|$ 最小。几何上，$A\hat{x}$ 必须是 $b$ 在列空间 $C(A)$ 上的正交投影，这意味着残差向量 $b - A\hat{x}$ 必须垂直于 $A$ 的所有列，即位于左零空间 $N(A^\top)$ 中：

$$
A^\top(b - A\hat{x}) = 0 \;\Longleftrightarrow\; A^\top A \hat{x} = A^\top b.
$$

这就是**正规方程**（normal equations）。若 $A$ 的列线性无关，则 $A^\top A$ 可逆（若 $A^\top A z = 0$，左乘 $z^\top$ 得 $\|Az\|^2 = 0 \implies Az = 0 \implies z = 0$），从而唯一解为 $\hat{x} = (A^\top A)^{-1} A^\top b$。

### 6.3.2 特征值、特征向量与实对称阵谱定理

若非零向量 $v \in {\mathbb{R}}^n$（或 ${\mathbb{C}}^n$）满足 $Av = \lambda v$，称 $\lambda$ 为 $A$ 的**特征值**（eigenvalue），$v$ 为对应的**特征向量**（eigenvector）：矩阵作用在 $v$ 上只做 $\lambda$ 倍伸缩而不改变其所在直线。该方程等价于 $(A - \lambda I)v = 0$ 有非零解，即特征多项式

$$
p_A(\lambda) \coloneqq \det(A - \lambda I) = 0.
$$

由 Vieta 公式对比特征多项式系数，立得两条不变量关系：

$$
\sum_{i=1}^n \lambda_i = \operatorname{tr} A, \qquad \prod_{i=1}^n \lambda_i = \det A.
$$

若 $n \times n$ 矩阵 $A$ 拥有 $n$ 个线性无关的特征向量 $v_1, \dots, v_n$（拼成可逆阵 $P$），则 $AP = P\Lambda$（$\Lambda = \operatorname{diag}(\lambda_1, \dots, \lambda_n)$），即 $A = P\Lambda P^{-1}$（**可对角化**），从而高次幂轻松计算为 $A^k = P\Lambda^k P^{-1}$。

> [!IMPORTANT] 定理 6.2（实对称矩阵谱定理）
> 设 $A$ 是 $n \times n$ 实对称矩阵（$A^\top = A$）。则：
>
> 1. $A$ 的所有特征值均为**实数**；
> 2. 属于不同特征值的特征向量彼此**正交**；
> 3. 存在正交矩阵 $Q$（满足 $Q^\top Q = I$）与实对角矩阵 $\Lambda$，使得
>
> $$
> A = Q \Lambda Q^\top.
> $$

**证明.** 这里完整证明 (1) 与 (2)，并给出 (3) 的归纳构造。

  **(1)** 设 $Av = \lambda v$（$v \in {\mathbb{C}}^n \setminus \{0\}, \lambda \in {\mathbb{C}}$）。因 $A$ 为实矩阵，$\bar{A} = A$。用共轭转置 $v^* = \bar{v}^\top$ 算两遍 $v^* A v$：

$$
\lambda (v^* v) = v^*(Av) = (A^\top v)^* v = (Av)^* v = (\lambda v)^* v = \bar{\lambda}(v^* v).
$$

  因 $v \neq 0$，故 $v^* v = \sum |v_i|^2 > 0$，消去得 $\lambda = \bar{\lambda}$，即 $\lambda \in {\mathbb{R}}$。

  **(2)** 设 $Av_1 = \lambda_1 v_1$、$Av_2 = \lambda_2 v_2$（$\lambda_1 \neq \lambda_2$）。利用 $A^\top = A$：

$$
\lambda_1 (v_1^\top v_2) = (Av_1)^\top v_2 = v_1^\top A^\top v_2 = v_1^\top (Av_2) = \lambda_2 (v_1^\top v_2).
$$

  即 $(\lambda_1 - \lambda_2)(v_1^\top v_2) = 0$。因 $\lambda_1 \neq \lambda_2$，只能 $v_1^\top v_2 = 0$。

  **(3)** 对阶数 $n$ 归纳：$n = 1$ 平凡。设对 $n - 1$ 阶成立。由代数基本定理及 (1)，$A$ 至少有一个实特征值 $\lambda_1$，取单位特征向量 $q_1$。把 $q_1$ 扩充为 ${\mathbb{R}}^n$ 的标准正交基，拼成正交矩阵 $Q_1 = (q_1, W)$。因 $A$ 对称，对任意与 $q_1$ 垂直的向量 $w$，有 $q_1^\top (Aw) = (Aq_1)^\top w = \lambda_1 q_1^\top w = 0$，即正交补 $q_1^\perp$ 也在 $A$ 下封闭。因此 $Q_1^\top A Q_1 = \begin{pmatrix} \lambda_1 & 0 \\ 0 & B \end{pmatrix}$，其中 $B$ 为 $(n - 1)\times(n - 1)$ 实对称矩阵。由归纳假设将 $B$ 正交对角化后回拼即得 $A = Q\Lambda Q^\top$。 $\blacksquare$

### 6.3.3 二次型、正定性与 Sylvester 判据

形如 $Q(x) \coloneqq x^\top A x = \sum_{i,j} a_{ij} x_i x_j$（其中 $A$ 取为实对称矩阵）的二次齐次函数称为**二次型**（quadratic form）。利用谱定理 $A = Q\Lambda Q^\top$，作正交坐标旋转 $y = Q^\top x$，交叉项全部消失：

$$
Q(x) = y^\top \Lambda y = \lambda_1 y_1^2 + \lambda_2 y_2^2 + \cdots + \lambda_n y_n^2.
$$

若对一切 $x \neq 0$ 都有 $x^\top A x > 0$，称 $A$ **正定**（positive definite）。由上式立知：$A$ 正定 $\iff$ 所有特征值 $\lambda_i > 0$。实际判别常无需算特征值，而用 **Sylvester 顺序主子式判据**：$A$ 正定，当且仅当左上角 $1\times 1, 2\times 2, \dots, n\times n$ 全部**顺序主子式** $\Delta_k > 0$。一般地，将二次型化为平方和 $c_1 z_1^2 + \cdots + c_n z_n^2$ 后，正系数、负系数与零系数的个数 $(n_+, n_-, n_0)$ 与可逆换元方式无关（**Sylvester 惯性定理**，详见卷四·第 1 章）。

## 6.4 代码镜像：消元、投影、体积与对称阵主轴

### NumPy：最小二乘投影、行列式面积与 $2\times 2$ 对称阵主轴旋转

下方脚本验证本章四个核心计算：$LU$ 乘法恢复原矩阵、超定系统的最小二乘解与残差正交性、行列式乘法法则，以及用 `np.linalg.eigh` 求二次型 $3x^2 + 2xy + 3y^2 = 1$ 的主轴与半轴长度。

```python
import numpy as np

A = np.array([[1.0, 2.0, 1.0],
              [2.0, 5.0, 0.0],
              [-1.0, -1.0, 4.0]])
L = np.array([[1.0, 0.0, 0.0],
              [2.0, 1.0, 0.0],
              [-1.0, 1.0, 1.0]])
U = np.array([[1.0, 2.0, 1.0],
              [0.0, 1.0, -2.0],
              [0.0, 0.0, 7.0]])
print("LU error:", np.max(np.abs(L @ U - A)))

# 最小二乘拟合 y = c0 + c1*t 到 (0,1), (1,2), (2,2.5), (3,4.1)
t = np.array([0.0, 1.0, 2.0, 3.0])
y = np.array([1.0, 2.0, 2.5, 4.1])
M = np.column_stack([np.ones_like(t), t])
coef = np.linalg.solve(M.T @ M, M.T @ y)
resid = y - M @ coef
print("LS coef:", np.round(coef, 4), "M^T r norm:", f"{np.linalg.norm(M.T @ resid):.2e}")

# 行列式乘法法则
B = np.array([[2.0, 1.0], [1.0, 3.0]])
C = np.array([[0.0, -1.0], [2.0, 1.0]])
print("det(BC) vs det(B)det(C):", np.linalg.det(B @ C), np.linalg.det(B) * np.linalg.det(C))

# 实对称二次型的主轴分解
S = np.array([[3.0, 1.0], [1.0, 3.0]])
vals, vecs = np.linalg.eigh(S)
print("eigs:", vals, "semi-axes:", np.round(1.0 / np.sqrt(vals), 4))
print("Q^T Q - I max:", f"{np.max(np.abs(vecs.T @ vecs - np.eye(2))):.2e}")
```

  **运行结果与观察**：`LU` 重构误差为 $0$；最小二乘给出拟合直线 $y = 0.93 + 0.98t$，残差与设计矩阵各列正交（$\|M^\top r\| \approx 10^{-15}$）；$\det(BC) = \det B \det C = 10$；对称阵 $S$ 的特征值为 $2$ 与 $4$，对应椭圆长短半轴为 $1/\sqrt{2} \approx 0.7071$ 与 $1/2 = 0.5$，且特征向量阵正交。

> [!WARNING] 矩阵代数中容易犯错的三处习惯
> (1) **假设矩阵乘法可交换**：展开 $(A + B)^2$ 得到的是 $A^2 + AB + BA + B^2$，一般不等于 $A^2 + 2AB + B^2$；
>   (2) **混淆 $\det(A + B)$ 与 $\det A + \det B$**：行列式仅对*单列*线性，对整体矩阵满足 $\det(cA) = c^n \det A$（而非 $c\det A$）；
>   (3) **以为任意矩阵都能对角化**：剪切矩阵 $\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix}$ 虽有重特征值 $1$，但只有一个独立特征向量 $(1, 0)^\top$，无法对角化（卷四·第 1 章引出 Jordan 标准型处理此类情形）。

> [!NOTE] 从具体线代走向卷四、卷五与卷十
> 本章的线性变形、秩–零化度与行列式体积在卷四·第 1 章升级为抽象向量空间、外代数与标准型，在卷五·第 3 章升格为微分形式与有向积分；正交投影与特征分解则在卷十·第 2–4 章演化为 QR、奇异值分解（SVD）与随机低秩逼近的核心引擎。

## 本章习题

1. **6.1** **[基础]**
    将矩阵 $A = \begin{pmatrix} 1 & 2 & 1 & 3 \\ 2 & 4 & 3 & 8 \\ 1 & 2 & 2 & 5 \end{pmatrix}$ 化为简化行阶梯形（RREF），写出 $\operatorname{rank} A$、$\dim\ker A$，并分别给出四大基本子空间 $C(A)$、$C(A^\top)$、$N(A)$、$N(A^\top)$ 的一组基。
2. **6.2** **[基础]**
    设二维变换 $A = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$。
    (a) 求 $A$ 将单位正方形变换后的平行四边形面积，以及 $A^{-1}$；
    (b) 在特征基 $P = \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}$ 下计算相似矩阵 $P^{-1} A P$，并由此求出 $A^{10}$。
3. **6.3** **[进阶]**
    对 ${\mathbb{R}}^3$ 中三个线性无关向量 $v_1 = (1, 1, 0)^\top$、$v_2 = (1, 0, 1)^\top$、$v_3 = (0, 1, 1)^\top$ 依次执行 Gram–Schmidt 正交化，写出标准正交基 $q_1, q_2, q_3$，并验证两两内积为 $0$ 且范数为 $1$。
4. **6.4** **[进阶]**
    (a) 设 $A = \begin{pmatrix} 4 & 1 \\ 2 & 3 \end{pmatrix}$，求其特征值、特征向量与对角化表达式 $A = P\Lambda P^{-1}$，并写出 $A^n$ 的通项公式；
    (b) 用逆否或反证法验证：若 $A$ 为 $2 \times 2$ 矩阵且 $\det(A - \lambda I) = (\lambda - c)^2$，当 $A \neq cI$ 时 $A$ 不可对角化。
5. **6.5** **[挑战]**
    （**正定性的 Sylvester $2\times 2$ 完整刻画与二次型极值**）对于实对称矩阵 $A = \begin{pmatrix} a & b \\ b & c \end{pmatrix}$，通过直接配方证明以下三条等价：
    (1) 对所有 $(x, y) \neq (0, 0)$ 有 $ax^2 + 2bxy + cy^2 > 0$；
    (2) 顺序主子式 $a > 0$ 且 $ac - b^2 > 0$；
    (3) $A$ 的两个特征值 $\lambda_1, \lambda_2$ 均为正数。
    最后证明一般实对称阵的 Rayleigh 商界：$\lambda_{\min} \le \frac{x^\top A x}{x^\top x} \le \lambda_{\max}$（$x \neq 0$）。
6. **6.6** **[编程]**
    编写 Python（NumPy）脚本完成三项检验：(a) 构造一个 $4 \times 6$、秩为 $3$ 的随机矩阵，验证秩–零化度定理及 $N(A)$ 与 $C(A^\top)$ 正交（内积误差近 $0$）；(b) 自己手写 Gram–Schmidt 函数处理 $4$ 个随机 ${\mathbb{R}}^4$ 向量，对比 $Q^\top Q$ 与单位阵 $I_4$；(c) 在 $20$ 对随机 $5 \times 5$ 矩阵上验证 $\det(AB) = \det A \det B$ 与 $\operatorname{tr}(AB) = \operatorname{tr}(BA)$。
