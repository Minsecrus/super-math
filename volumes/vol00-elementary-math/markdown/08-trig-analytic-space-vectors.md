# 第 8 章 三角、解析几何与空间向量

> [!TIP] 用单位圆、二次型与向量把零散公式一次打通
> 三角恒等式、圆锥曲线方程与三维解析几何往往被拆成大量需要死记的公式。借助前几章的工具，它们各自只需一个统一源头：三角和差倍半公式全部来自平面旋转矩阵乘法 $R_{\alpha+\beta} = R_\alpha R_\beta$；椭圆、抛物线与双曲线统一在焦点–准线离心率定义与二次型正交旋转之下；空间直线、平面与体积则全部由点积、叉积与混合积承载。本章直接衔接第 12 章多元微积分与卷五第 1–5 章。

## 8.1 三角恒等变换的统一推导

### 8.1.1 弧度制、单位圆与旋转矩阵导出和差倍半公式

在单位圆（半径 $R = 1$）上，将从正 $x$ 轴逆时针转过弧长 $\theta$ 称为**弧度**（radian；整圆 $360^\circ = 2\pi$），终端点坐标即定义 $(\cos\theta, \sin\theta)$，并令 $\tan\theta \coloneqq \sin\theta / \cos\theta$。勾股关系立刻给出 $\cos^2\theta + \sin^2\theta = 1$，奇偶对称给出 $\cos(-\theta) = \cos\theta$、$\sin(-\theta) = -\sin\theta$。

第 6 章已写下平面旋转矩阵 $R_\theta$。先旋转 $\beta$ 再旋转 $\alpha$ 显然等于一次性旋转 $\alpha + \beta$，即 $R_{\alpha+\beta} = R_\alpha R_\beta$（这也完全等价于复数乘法 $e^{i(\alpha+\beta)} = e^{i\alpha} e^{i\beta}$）：

$$
\begin{pmatrix} \cos(\alpha+\beta) & -\sin(\alpha+\beta) \\ \sin(\alpha+\beta) & \cos(\alpha+\beta) \end{pmatrix}
  = \begin{pmatrix} \cos\alpha & -\sin\alpha \\ \sin\alpha & \cos\alpha \end{pmatrix}
    \begin{pmatrix} \cos\beta & -\sin\beta \\ \sin\beta & \cos\beta \end{pmatrix}.
$$

直接读出第一列，一次得到全部和角公式（将 $\beta$ 换为 $-\beta$ 即得差角公式）：

$$
\begin{aligned}
\cos(\alpha \pm \beta) &= \cos\alpha\cos\beta \mp \sin\alpha\sin\beta, \\
  \sin(\alpha \pm \beta) &= \sin\alpha\cos\beta \pm \cos\alpha\sin\beta.
\end{aligned}
$$

随后所有常用变形都是两行代换的推论：

1. **倍角与降幂**：令 $\beta = \alpha$ 得 $\sin 2\alpha = 2\sin\alpha\cos\alpha$ 与 $\cos 2\alpha = \cos^2\alpha - \sin^2\alpha = 2\cos^2\alpha - 1 = 1 - 2\sin^2\alpha$；解出平方得 $\cos^2\alpha = \frac{1 + \cos 2\alpha}{2}$、$\sin^2\alpha = \frac{1 - \cos 2\alpha}{2}$。
2. **积化和差**：将 $\sin(\alpha+\beta)$ 与 $\sin(\alpha-\beta)$ 相加除以 $2$，得 $\sin\alpha\cos\beta = \frac{1}{2}[\sin(\alpha+\beta) + \sin(\alpha-\beta)]$；同理对 $\cos(\alpha\pm\beta)$ 相加减得 $\cos\alpha\cos\beta = \frac{1}{2}[\cos(\alpha+\beta) + \cos(\alpha-\beta)]$ 与 $\sin\alpha\sin\beta = \frac{1}{2}[\cos(\alpha-\beta) - \cos(\alpha+\beta)]$。
3. **正切和角**：$\tan(\alpha \pm \beta) = \frac{\tan\alpha \pm \tan\beta}{1 \mp \tan\alpha\tan\beta}$（分子分母同除 $\cos\alpha\cos\beta$）。

### 8.1.2 正弦定理、余弦定理与反三角函数主值

在边长为 $a, b, c$、对角为 $A, B, C$、外接圆半径为 $R$ 的 $\triangle ABC$ 中：

- **正弦定理**：$\frac{a}{\sin A} = \frac{b}{\sin B} = \frac{c}{\sin C} = 2R$。证法：作过 $B$ 的外接圆直径 $BD = 2R$，当 $A$ 为锐角时 $\angle D = \angle A$ 且 $\angle BCD = 90^\circ$，故 $a = BC = 2R\sin D = 2R\sin A$（钝角时 $\angle D = \pi - A$，仍有 $\sin D = \sin A$；直角时 $a = 2R$）。
- **余弦定理**：$c^2 = a^2 + b^2 - 2ab\cos C$。证法：记向量 $\mathbf{u} = \overrightarrow{CB}$、$\mathbf{v} = \overrightarrow{CA}$，则 $\overrightarrow{AB} = \mathbf{u} - \mathbf{v}$。直接平方：


$$
c^2 = \|\mathbf{u} - \mathbf{v}\|^2 = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2 - 2\mathbf{u}\cdot\mathbf{v} = a^2 + b^2 - 2ab\cos C.
$$

由于三角函数具有周期性，须截出单调区间才能定义反函数（**主值分支**）：

- $\arcsin : [-1, 1] \to [-\frac{\pi}{2}, \frac{\pi}{2}]$；
- $\arccos : [-1, 1] \to [0, \pi]$；
- $\arctan : (-\infty, +\infty) \to (-\frac{\pi}{2}, \frac{\pi}{2})$。

注意在非主值区间上 $\arcsin(\sin x)$ 未必等于 $x$（例如 $\arcsin(\sin\frac{5\pi}{6}) = \frac{\pi}{6}$）。

## 8.2 圆锥曲线的统一焦点–准线与二次方程视角

### 8.2.1 离心率统一定义与极坐标形式

给定平面上一个定点 $F$（**焦点**, focus）、一条不过 $F$ 的定直线 $\ell$（**准线**, directrix）与正常数 $e > 0$（**离心率**, eccentricity），定义轨迹

$$
\mathcal{C}_e \coloneqq \bigl\{P \mid PF = e \cdot d(P, \ell)\bigr\}.
$$

按照 $e$ 与 $1$ 的大小关系，三类圆锥曲线被一次收编：

- $0 < e < 1$：**椭圆**（ellipse），标准形 $\frac{x^2}{a^2} + \frac{y^2}{b^2} = 1$（$a > b > 0, c = \sqrt{a^2 - b^2}, e = c/a$），等价于两焦点距离之和 $PF_1 + PF_2 = 2a$；
- $e = 1$：**抛物线**（parabola），标准形 $y^2 = 4px$（焦点 $(p, 0)$、准线 $x = -p$）；
- $e > 1$：**双曲线**（hyperbola），标准形 $\frac{x^2}{a^2} - \frac{y^2}{b^2} = 1$（$c = \sqrt{a^2 + b^2}, e = c/a$），等价于两焦点距离之差 $|PF_1 - PF_2| = 2a$。

以焦点 $F$ 为极点，取准线 $x=d$（$d>0$），记半通径 $p\coloneqq ed$。由定义 $r=e|d-r\cos\theta|$。在准线靠焦点一侧的半平面 $x<d$ 内，解得

$$
r=\frac{p}{1+e\cos\theta}.
$$

取正的向径，这个方程给出整条椭圆、整条抛物线或双曲线靠近 $F$ 的一支。双曲线的另一支位于 $x>d$，相应地有 $r=p/(e\cos\theta-1)$。前一个方程在卷八第 1 章中直接描述 Kepler 行星轨道与散射双曲线轨迹。

**光学反射性质**：在三类曲线上任意一点 $P$ 作切线，焦点光线均满足“入射角等于反射角”：
(1) 抛物线：来自焦点 $F$ 的光线经曲线反射后，严格平行于对称轴射出；
(2) 椭圆：从一个焦点 $F_1$ 发出的光线经反射后必汇集至另一焦点 $F_2$（因为若在切线 $\ell_T$ 上取异于 $P$ 的点 $Q$，则 $QF_1 + QF_2 > PF_1 + PF_2 = 2a$，说明 $P$ 使到 $F_1, F_2$ 总路程最短，由 Fermat 反射原理两连线与切线等角）；
(3) 双曲线：从一焦点射向近支的光线经反射后，反向延长线必穿过另一焦点。

### 8.2.2 一般二次曲线的判别式与主轴旋转

平面上一般二次曲线写作

$$
Ax^2 + Bxy + Cy^2 + Dx + Ey + F = 0 \qquad (A, B, C \text{ 不全为 } 0).
$$

把二次齐次部分写成矩阵二次型 $(x, y) M (x, y)^\top$，其中实对称矩阵为 $M = \begin{pmatrix} A & B/2 \\ B/2 & C \end{pmatrix}$。由第 6 章实对称阵谱定理，存在正交旋转矩阵 $Q = R_\theta$ 使 $Q^\top M Q = \operatorname{diag}(\lambda_1, \lambda_2)$，从而在新坐标 $(u, v)$ 下交叉项 $xy$ 完全消失：

$$
\lambda_1 u^2 + \lambda_2 v^2 + D' u + E' v + F = 0.
$$

注意旋转不改变行列式 $\det M = AC - \frac{B^2}{4} = \lambda_1 \lambda_2$，故**判别式 $\Delta \coloneqq B^2 - 4AC = -4\lambda_1 \lambda_2$** 是刚体不变量，直接分类非退化曲线：

- $B^2 - 4AC < 0$（$\lambda_1, \lambda_2$ 同号）：**椭圆型**（圆、椭圆，或退化为一点/空集）；
- $B^2 - 4AC = 0$（其一特征值为 $0$）：**抛物型**（抛物线，或退化为两平行/重合直线/空集）；
- $B^2 - 4AC > 0$（$\lambda_1, \lambda_2$ 异号）：**双曲型**（双曲线，或退化为两相交直线）。

直接展开旋转代换可得消交叉项角 $\theta$ 满足 $(A - C)\sin 2\theta = B\cos 2\theta$（即 $B \neq 0$ 时 $\cot 2\theta = \frac{A - C}{B}$）。

## 8.3 空间向量、叉积、混合积与柱/球坐标

### 8.3.1 点积、叉积与混合积

在右手系 ${\mathbb{R}}^3$ 中，设 $u = (u_1, u_2, u_3)$ 与 $v = (v_1, v_2, v_3)$，夹角为 $\theta \in [0, \pi]$：

- **点积**：$u \cdot v = u_1 v_1 + u_2 v_2 + u_3 v_3 = \|u\|\,\|v\|\cos\theta$（刻画投影与垂直）。
- **叉积**（cross product）：用形式行列式定义


$$
u \times v \coloneqq \det\begin{pmatrix} \mathbf{i} & \mathbf{j} & \mathbf{k} \\ u_1 & u_2 & u_3 \\ v_1 & v_2 & v_3 \end{pmatrix}
    = (u_2 v_3 - u_3 v_2,\; u_3 v_1 - u_1 v_3,\; u_1 v_2 - u_2 v_1).
$$

  几何上，$u \times v$ 垂直于 $u$ 与 $v$ 所在平面，指向遵循右手定则，长度 $\|u \times v\| = \|u\|\,\|v\|\sin\theta$ 恰等于以 $u, v$ 为邻边的平行四边形面积；且反对称：$v \times u = -(u \times v)$。
- **混合积**：$u \cdot (v \times w) = \det(u, v, w)$，绝对值等于三向量张成的**平行六面体体积**，符号刻画手性定向（因此轮换不变：$u\cdot(v\times w) = v\cdot(w\times u) = w\cdot(u\times v)$）。

两条高频代数恒等式（证法见习题 8.5）：

1. **Lagrange 恒等式**：$\|u \times v\|^2 + (u \cdot v)^2 = \|u\|^2 \|v\|^2$（正对应 $\sin^2\theta + \cos^2\theta = 1$）；
2. **向量三重积**：$u \times (v \times w) = (u \cdot w)\,v - (u \cdot v)\,w$（注意叉积*不满足*结合律）。

### 8.3.2 空间直线、平面与柱/球坐标

- **平面方程**：过点 $P_0$、法向量为 $n = (A, B, C) \neq 0$ 的平面为 $n \cdot (P - P_0) = 0$，即 $Ax + By + Cz + D = 0$。任意点 $Q$ 到该平面的距离等于 $\overrightarrow{P_0 Q}$ 在法向上的投影长度：$d = \frac{|n \cdot (Q - P_0)|}{\|n\|} = \frac{|Ax_Q + By_Q + Cz_Q + D|}{\sqrt{A^2 + B^2 + C^2}}$。
- **直线方程**：过点 $P_0$、方向向量为 $v \neq 0$ 的直线为参数式 $P(t) = P_0 + tv$（$t \in {\mathbb{R}}$）。点 $Q$ 到该直线的距离为 $d = \frac{\|(Q - P_0) \times v\|}{\|v\|}$（即平行四边形面积除以底边长）。
- **柱坐标 $(r, \theta, z)$**：$x = r\cos\theta,\; y = r\sin\theta,\; z = z$（$r \ge 0,\; \theta \in [0, 2\pi)$）。
- **球坐标 $(\rho, \varphi, \theta)$**（数学标准约定：$\rho$ 为到原点距离，$\varphi \in [0, \pi]$ 为与正 $z$ 轴的**天顶角**，$\theta \in [0, 2\pi)$ 为 $xy$ 平面投影与正 $x$ 轴的**方位角**）：


$$
x = \rho\sin\varphi\cos\theta, \qquad y = \rho\sin\varphi\sin\theta, \qquad z = \rho\cos\varphi.
$$

![矢量示意图](./figures/tikz-5ed5769eef.svg)

## 8.4 代码：二次曲线主轴旋转与向量三重积

### NumPy：二次曲线判别分类、主轴旋转与向量恒等式核验

下方脚本对二次曲线 $5x^2 - 4xy + 5y^2 = 18$ 自动计算判别式、正交旋转矩阵与半轴长；随后在随机三维向量上检验 Lagrange 恒等式、BAC–CAB 向量三重积与球坐标往返变换。

```python
import math, numpy as np

# 1) 二次曲线判别与主轴旋转
A, B, C, rhs = 5.0, -4.0, 5.0, 18.0
disc = B * B - 4 * A * C
M = np.array([[A, B / 2], [B / 2, C]])
vals, Q = np.linalg.eigh(M)
Q[:, 1] *= np.sign(np.linalg.det(Q))  # 取正定向的主轴
semi_axes = np.sqrt(rhs / vals)
kind = "ellipse" if disc < 0 else ("parabola" if abs(disc) < 1e-12 else "hyperbola")
print(f"disc={disc} ({kind}), eigs={vals}, semi-axes={np.round(semi_axes, 4)}")
print("rotation check Q^T M Q:\n", np.round(Q.T @ M @ Q, 6))

# 2) Lagrange 与 BAC-CAB 恒等式
rng = np.random.default_rng(11)
u, v, w = rng.normal(size=(3, 3))
lag_lhs = np.linalg.norm(np.cross(u, v)) ** 2 + np.dot(u, v) ** 2
lag_rhs = np.dot(u, u) * np.dot(v, v)
baccab = np.cross(u, np.cross(v, w)) - (np.dot(u, w) * v - np.dot(u, v) * w)
print("Lagrange err:", f"{abs(lag_lhs - lag_rhs):.2e}",
      "BAC-CAB err:", f"{np.linalg.norm(baccab):.2e}")

# 3) 球坐标往返转换
x, y, z = 1.0, -math.sqrt(3.0), 2.0
rho = math.sqrt(x*x + y*y + z*z)
phi = math.acos(z / rho)
theta = math.atan2(y, x) % (2 * math.pi)
rec = (rho * math.sin(phi) * math.cos(theta),
       rho * math.sin(phi) * math.sin(theta),
       rho * math.cos(phi))
print("spherical:", tuple(round(v, 4) for v in (rho, phi, theta)))
print("round-trip err:", f"{max(abs(a - b) for a, b in zip((x, y, z), rec)):.2e}")
```

  **运行结果与观察**：判别式 $B^2 - 4AC = -84 < 0$（椭圆），矩阵 $M$ 特征值为 $3$ 与 $7$，主轴方程为 $\frac{u^2}{6} + \frac{v^2}{18/7} = 1$（半轴约为 $2.4495$ 与 $1.6036$）；Lagrange 与 BAC–CAB 误差均在 $10^{-15}$ 量级；点 $(1, -\sqrt{3}, 2)$ 的球坐标约为 $(\sqrt{8}, \pi/4, 5\pi/3)$，重构误差为浮点零。

> [!WARNING] 球坐标约定与叉积非结合性
> (1) **数学与物理球坐标符号互换**：数学教材通常以 $\varphi$ 记天顶角（与 $z$ 轴夹角）、$\theta$ 记方位角，而部分物理教材正好相反。读跨卷公式（如卷八）时，需先核对体积元中含 $\sin$ 的是哪一个角度；
>   (2) **叉积既不交换也不结合**：例如 $\mathbf{i} \times (\mathbf{i} \times \mathbf{j}) = \mathbf{i} \times \mathbf{k} = -\mathbf{j}$，而 $(\mathbf{i} \times \mathbf{i}) \times \mathbf{j} = \mathbf{0}$。

> [!NOTE] 从三角/解析几何走向卷五、卷八与卷十
> 本章的旋转矩阵 $R_\theta$ 是卷五第 2、4 章李群 $\mathrm{SO}(2)/\mathrm{SO}(3)$ 的二维原型；圆锥曲线极坐标方程直连卷八第 1 章二体 Kepler 问题；叉积与混合积在卷四第 1 章和卷五第 3 章升格为外代数 $\Lambda^2 {\mathbb{R}}^3$ 与体积微分形式 $\mathrm{d} x \wedge \mathrm{d} y \wedge \mathrm{d} z$；球坐标体积元则在下一卷级数与第 12 章重积分中直接亮相。

## 本章习题

1. **8.1** **[基础]**
    利用和差角公式：(a) 计算 $\cos 15^\circ$ 与 $\tan 75^\circ$ 的精确根式值；(b) 证明 $\sin\alpha + \sin\beta = 2\sin\frac{\alpha+\beta}{2}\cos\frac{\alpha-\beta}{2}$。
2. **8.2** **[基础]**
    在 $\triangle ABC$ 中，已知边 $a = 5,\; b = 7$、夹角 $C = 60^\circ$。用余弦定理求第三边 $c$，用正弦定理求外接圆半径 $R$，再用面积公式 $S = \frac{1}{2}ab\sin C$ 与 Heron 公式 $\sqrt{s(s-a)(s-b)(s-c)}$ 双重核验面积。
3. **8.3** **[进阶]**
    (a) 设焦点为 $F = (c, 0)$，准线为 $\ell : x = a^2 / c$（$a > c > 0$），离心率 $e = c / a \in (0, 1)$。从统一定义 $PF = e \cdot d(P, \ell)$ 出发，化简推导标准椭圆方程 $\frac{x^2}{a^2} + \frac{y^2}{b^2} = 1$（其中 $b^2 = a^2 - c^2$）；
    (b) 验证抛物线 $y^2 = 4px$（$p > 0$）上任一点 $P = (x_0, y_0)$（$y_0 \neq 0$）处的切线 $y_0 y = 2p(x + x_0)$ 与 $x$ 轴交于 $Q = (-x_0, 0)$，并据此证明焦点光线反射后平行于 $x$ 轴（提示：比较 $PF$ 与 $QF$ 的长度说明 $\triangle PQF$ 为等腰三角形）。
4. **8.4** **[进阶]**
    用判别式 $B^2 - 4AC$ 判断下列两条二次曲线的类型，并通过正交旋转消去 $xy$ 项，写出各自的标准方程：
    (a) $xy = 1$；
    (b) $x^2 - 4xy + 4y^2 - 6x + 12y + 5 = 0$（提示：二次部分是完全平方，检查是否退化）。
5. **8.5** **[挑战]**
    (a) 直接展开坐标证明 Lagrange 恒等式 $\|u \times v\|^2 + (u \cdot v)^2 = \|u\|^2\|v\|^2$；
    (b) 推导向量三重积公式 $u \times (v \times w) = (u \cdot w)v - (u \cdot v)w$（可验证在标准基或旋转至 $v$ 沿 $x$ 轴、$w$ 在 $xy$ 平面下的坐标），并一行推出 **Jacobi 恒等式**：

$$
u \times (v \times w) + v \times (w \times u) + w \times (u \times v) = \mathbf{0}.
$$

    (c) 写出两条不平行的异面直线 $L_1 : P_1 + t v_1$ 与 $L_2 : P_2 + s v_2$ 的最短距离公式 $d = \frac{|(P_2 - P_1)\cdot(v_1 \times v_2)|}{\|v_1 \times v_2\|}$ 并说明几何依据。
6. **8.6** **[编程]**
    编写 Python（NumPy）脚本完成三项核验：(a) 用统一的 $2\times 2$ 实对称阵特征分解函数分别分类并化简 $xy = 1$、$3x^2 + 2xy + 3y^2 = 8$ 与 $x^2 - 2xy + y^2 - 4x = 0$；(b) 在 $20$ 组随机三维向量三元组上验证 Jacobi 恒等式误差接近 $0$；(c) 计算异面直线 $L_1(t) = (0, 0, 0) + t(1, 0, 0)$ 与 $L_2(s) = (1, 1, 2) + s(0, 1, 1)$ 的理论距离，并用数值极小化 $\min_{t,s}\|L_1(t) - L_2(s)\|$ 交叉核对。
