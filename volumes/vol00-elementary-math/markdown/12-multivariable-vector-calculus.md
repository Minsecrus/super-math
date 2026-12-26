# 第 12 章 多元微积分与矢量分析直觉

> [!TIP] 从一维斜率到梯度、Jacobian、环量与通量
> 走向多维空间时，一维的“导数是一个数”升级为**梯度向量**与 **Jacobian 矩阵**；一维的“换元乘导数”升级为乘以**局部体积缩放因子** $|\det J|$；而微积分基本定理 $\int_a^b f' = f(b) - f(a)$ 则分裂并升格为 Green、Stokes 与 Gauss 三大定理——它们都在表达同一句话：*区域边界上的累积量，等于区域内部变化率（散度或旋度）的总和*。本章直连卷三第 3、5、15–16 章、卷五第 3 章与卷八《超级数学物理》。

## 12.1 偏导、全微分、梯度与极值优化

### 12.1.1 偏导存在未必连续、全微分与梯度最速上升

对多元函数 $f(x, y)$，固定 $y$ 对 $x$ 求导得到**偏导数** $f_x = \frac{\partial f}{\partial x}$；它只沿坐标轴方向试探变化率，因此**两个偏导数都存在甚至不够保证连续**。经典反例是

$$
f(x, y) \coloneqq \begin{cases}
    \dfrac{xy}{x^2 + y^2}, & (x, y) \neq (0, 0), \\
    0, & (x, y) = (0, 0).
  \end{cases}
$$

沿着 $x$ 轴（$y = 0$）或 $y$ 轴（$x = 0$），函数恒为 $0$，故 $f_x(0, 0) = f_y(0, 0) = 0$。然而沿对角线 $y = x$ 逼近原点时，$f(x, x) = \frac{x^2}{2x^2} = \frac{1}{2} \neq 0$，函数在原点甚至不连续。

真正可靠的“高维可导”是**可微**（存在最佳切平面逼近）：

$$
f(\mathbf{x} + \mathbf{h}) = f(\mathbf{x}) + \nabla f(\mathbf{x}) \cdot \mathbf{h} + o(\|\mathbf{h}\|),
$$

其中**梯度**（gradient）$\nabla f \coloneqq (f_{x_1}, \dots, f_{x_n})^\top$（若所有偏导数连续，则必可微）。沿单位向量 $\mathbf{u}$ 的**方向导数**为

$$
D_{\mathbf{u}} f(\mathbf{x}) = \nabla f(\mathbf{x}) \cdot \mathbf{u} = \|\nabla f(\mathbf{x})\|\cos\theta.
$$

在梯度非零处，由 $|\cos\theta| \le 1$ 立得两个核心几何事实：(1) **梯度指向函数上升最快的方向**，最大上升率即 $\|\nabla f\|$；(2) **梯度垂直于等值面（等高线）**（因沿等值面移动方向导数为 $0$）。

对于复合映射 $\mathbf{x} \xmapsto{f} \mathbf{y} \xmapsto{g} \mathbf{z}$，**多元链式法则**在矩阵视角下十分简洁：Jacobian 矩阵直接相乘 $D(g \circ f)(\mathbf{x}) = Dg(f(\mathbf{x}))\,Df(\mathbf{x})$。

### 12.1.2 Hessian 判别与 Lagrange 乘子法

将光滑函数 $f : {\mathbb{R}}^n \to {\mathbb{R}}$ 在驻点 $\mathbf{x}_0$（满足 $\nabla f(\mathbf{x}_0) = \mathbf{0}$）附近做二阶 Taylor 展开，线性项消失，主导项恰好是第 6 章的实对称矩阵二次型：

$$
f(\mathbf{x}_0 + \mathbf{h}) = f(\mathbf{x}_0) + \frac{1}{2}\mathbf{h}^\top H_f(\mathbf{x}_0)\,\mathbf{h} + o(\|\mathbf{h}\|^2),
  \qquad (H_f)_{ij} \coloneqq \frac{\partial^2 f}{\partial x_i \partial x_j}.
$$

对称矩阵 $H_f$ 称为 **Hessian 矩阵**。由第 6 章正定性与 Sylvester 判据：在二维情形记 $D \coloneqq f_{xx} f_{yy} - f_{xy}^2 = \det H_f$：

- $D > 0$ 且 $f_{xx} > 0$（正定）：严格局部**极小点**；
- $D > 0$ 且 $f_{xx} < 0$（负定）：严格局部**极大点**；
- $D < 0$（特征值一正一负）：**鞍点**（一方向上翘、另一方向下弯）；
- $D = 0$：二阶信息不足，须看更高阶项。

若带有等式约束 $g(\mathbf{x}) = c$（$\nabla g \neq \mathbf{0}$），极值点 $\mathbf{x}^*$ 沿约束曲面任意切向的方向导数都必须为 $0$，即 $\nabla f(\mathbf{x}^*)$ 垂直于约束切空间。而这条法线由 $\nabla g(\mathbf{x}^*)$ 张成，所以 $\nabla f(\mathbf{x}^*)$ 必是它的一个倍数。这就是 **Lagrange 乘子法**：

$$
\nabla f(\mathbf{x}^*) = \lambda\,\nabla g(\mathbf{x}^*), \qquad g(\mathbf{x}^*) = c.
$$

（例如在 $x^2 + y^2 = 2$ 上最大化 $f(x, y) = xy$：联立 $(y, x) = \lambda(2x, 2y)$ 与约束得 $x = \pm y = \pm 1$，最大值 $1$、最小值 $-1$。它在卷十优化论中推广为 KKT 条件。）

## 12.2 重积分、Jacobian 换元与常用坐标系

### 12.2.1 Fubini 迭代积分与 Jacobian 换元公式

对闭矩形上的连续函数，或更一般地，对绝对可积函数，重积分可以拆成逐个变量的**迭代积分**，且积分次序可以交换（**Fubini 定理**，严格测度版本见卷三第 4 章）。例如 $\int_0^1 \int_x^1 e^{y^2}\,\mathrm{d} y\,\mathrm{d} x$ 内层无初等原函数，但画出三角形区域 $0 \le x \le y \le 1$ 并交换次序为 $\int_0^1 \int_0^y e^{y^2}\,\mathrm{d} x\,\mathrm{d} y = \int_0^1 y e^{y^2}\,\mathrm{d} y = \frac{e - 1}{2}$ 便一行算出。

用光滑坐标变换 $(u,v)\mapsto(x(u,v),y(u,v))$ 将 $U$ 一一映到 $D$ 上时，参数空间里一个微小矩形 $\mathrm{d} u \times \mathrm{d} v$ 经局部线性映射（Jacobian 矩阵 $J = \frac{\partial(x, y)}{\partial(u, v)}$）变成一个微平行四边形，由第 6 章行列式的几何意义，其面积恰好被乘以缩放因子 $|\det J|$。故**重积分换元公式**为：

$$
\iint_D f(x, y)\,\mathrm{d} x\,\mathrm{d} y = \iint_U f\bigl(x(u, v), y(u, v)\bigr)\left|\det\frac{\partial(x, y)}{\partial(u, v)}\right|\mathrm{d} u\,\mathrm{d} v
$$

（三维同理）。直接计算三个最常用的 Jacobian：

- **极坐标** $(r, \theta)$：$\det\begin{pmatrix} \cos\theta & -r\sin\theta \\ \sin\theta & r\cos\theta \end{pmatrix} = r \implies \mathrm{d} x\,\mathrm{d} y = r\,\mathrm{d} r\,\mathrm{d}\theta$；
- **柱坐标** $(r, \theta, z)$：$\mathrm{d} x\,\mathrm{d} y\,\mathrm{d} z = r\,\mathrm{d} r\,\mathrm{d}\theta\,\mathrm{d} z$；
- **球坐标** $(\rho, \varphi, \theta)$（按第 8 章数学约定）：$\det\frac{\partial(x,y,z)}{\partial(\rho,\varphi,\theta)} = \rho^2\sin\varphi \implies \mathrm{d} V = \rho^2\sin\varphi\,\mathrm{d}\rho\,\mathrm{d}\varphi\,\mathrm{d}\theta$（见习题 12.4）。

### 12.2.2 Gauss 积分 $\int_{-\infty}^{\infty} e^{-x^2}\,\mathrm{d} x = \sqrt{\pi}$

函数 $e^{-x^2}$ 没有初等原函数，但将其平方转为二维极坐标重积分便可精确求值：记 $I \coloneqq \int_{-\infty}^\infty e^{-x^2}\,\mathrm{d} x > 0$，则

$$
I^2 = \left(\int_{-\infty}^\infty e^{-x^2}\,\mathrm{d} x\right)\left(\int_{-\infty}^\infty e^{-y^2}\,\mathrm{d} y\right)
      = \iint_{{\mathbb{R}}^2} e^{-(x^2 + y^2)}\,\mathrm{d} x\,\mathrm{d} y
      = \int_0^{2\pi}\!\!\int_0^\infty e^{-r^2} r\,\mathrm{d} r\,\mathrm{d}\theta
      = 2\pi \left[-\frac{1}{2}e^{-r^2}\right]_0^\infty = \pi.
$$

开方即得 $I = \sqrt{\pi}$（它是第 14 章正态分布密度归一化常数 $\frac{1}{\sqrt{2\pi}}$ 的直接来源）。

## 12.3 曲线/曲面积分与 Green、Gauss、Stokes 定理

### 12.3.1 散度、旋度与保守场

设三维向量场 $\mathbf{F} = (P, Q, R)$（二次连续可微），记微分算子 $\nabla = (\partial_x, \partial_y, \partial_z)$：

- **散度**（divergence）：$\operatorname{div}\mathbf{F} \coloneqq \nabla\cdot\mathbf{F} = P_x + Q_y + R_z$，刻画某点处**单位体积的净流出通量**（正为“源”，负为“汇”）。
- **旋度**（curl）：$\operatorname{curl}\mathbf{F} \coloneqq \nabla\times\mathbf{F} = (R_y - Q_z,\; P_z - R_x,\; Q_x - P_y)$，刻画流体在该点绕各轴旋转的**微观环量面密度**（二维平面场 $(P, Q)$ 的标量旋度为 $Q_x - P_y$）。

由二阶混合偏导交换（Clairaut 定理：$f_{xy} = f_{yx}$），立即得出两条恒等式：

$$
\operatorname{curl}(\nabla f) = \mathbf{0}, \qquad \operatorname{div}(\operatorname{curl}\mathbf{F}) = 0.
$$

若向量场满足 $\mathbf{F} = \nabla f$（$f$ 称为**势函数**），则沿任意从 $A$ 到 $B$ 的分段光滑曲线 $C$，曲线积分满足**路径无关**：$\int_C \mathbf{F}\cdot\mathrm{d}\mathbf{r} = f(B) - f(A)$（特别地任何闭路环量为 $0$），称 $\mathbf{F}$ 为**保守场**。反过来，若积分与路径无关，固定起点、把终点当作变量，所得积分就是势函数。若只知道旋度为零，区域的形状就很要紧了。在**单连通**区域上，无旋场必为保守场。在穿孔平面 ${\mathbb{R}}^2 \setminus \{(0, 0)\}$ 上，漩涡场 $\mathbf{F}(x, y) = \bigl(\frac{-y}{x^2+y^2}, \frac{x}{x^2+y^2}\bigr)$ 处处满足 $Q_x - P_y = 0$，但绕原点单位圆逆时针一周积分等于 $2\pi \neq 0$（它是卷五第 3 章 de Rham 上同调 $H^1({\mathbb{R}}^2 \setminus \{0\}) \cong {\mathbb{R}}$ 的标志性例子）。

### 12.3.2 Green、Stokes 与 Gauss 定理的统一图景

以下三大定理将一维微积分基本定理推向任意维边界（均要求边界取一致的正定向）：




**表 12.1：微积分基本定理家族的统一“边界 = 内部导数”结构**


| 定理名称 | 维度与几何对象 | 核心恒等式 |
| --- | --- | --- |
| Newton–Leibniz | 1D 区间 $[a, b]$ | $\int_a^b f'(x)\,\mathrm{d} x = f(b) - f(a)$ |
| Green 定理 | 2D 平面区域 $D$，沿 $\partial D$ 走时区域在左 | $\oint_{\partial D} (P\,\mathrm{d} x + Q\,\mathrm{d} y) = \iint_D (Q_x - P_y)\,\mathrm{d} A$ |
| Stokes 定理 | 3D 曲面 $S$，右手定则边界 $\partial S$ | $\oint_{\partial S} \mathbf{F}\cdot\mathrm{d}\mathbf{r} = \iint_S (\operatorname{curl}\mathbf{F})\cdot\mathrm{d}\mathbf{S}$ |
| Gauss 散度定理 | 3D 实体 $\Omega$，外法向边界 $\partial\Omega$ | $\oiint_{\partial\Omega} \mathbf{F}\cdot\mathrm{d}\mathbf{S} = \iiint_\Omega (\operatorname{div}\mathbf{F})\,\mathrm{d} V$ |

![矢量示意图](./figures/tikz-17bc015622.svg)

**Green 定理证明要点（以矩形 $[a, b] \times [c, d]$ 为例）.** 对右侧拆开两项，各自用一次微积分基本定理：

$$
\begin{aligned}
\iint_R Q_x\,\mathrm{d} x\,\mathrm{d} y &= \int_c^d \bigl(Q(b, y) - Q(a, y)\bigr)\,\mathrm{d} y = \int_{\text{右边}\uparrow} Q\,\mathrm{d} y + \int_{\text{左边}\downarrow} Q\,\mathrm{d} y, \\
    \iint_R (-P_y)\,\mathrm{d} x\,\mathrm{d} y &= \int_a^b \bigl(P(x, c) - P(x, d)\bigr)\,\mathrm{d} x = \int_{\text{底边}\rightarrow} P\,\mathrm{d} x + \int_{\text{顶边}\leftarrow} P\,\mathrm{d} x.
\end{aligned}
$$

  两式相加正好拼出沿矩形逆时针一周的 $\oint_{\partial R}(P\,\mathrm{d} x + Q\,\mathrm{d} y)$。一般区域切分成许多细小网格后，相邻小块的公共内边方向相反、积分悉数抵消，仅留下区域的边界，外圈逆时针、内圈顺时针。 $\blacksquare$

（这四条公式在卷五第 3 章使用微分形式统一压缩为一行：$\int_{\partial M}\omega = \int_M \mathrm{d}\omega$。）

## 12.4 代码：环量/旋度验证、球坐标体积元与 Lagrange 乘子

### NumPy：Green 定理数值核验、球体积元与约束最值

下方脚本在单位正方形 $[0, 1]^2$ 上检验向量场 $\mathbf{F}(x, y) = (x^2 y,\; x^3 + y^2)$ 的边界逆时针环量与内部旋度面积分一致；用球坐标网格数值积分求单位球体积并对比 $4\pi/3$；用梯度平行条件核对圆周 $x^2 + y^2 = 5$ 上 $f(x, y) = x + 2y$ 的最大值。

```python
import math, numpy as np

# 1) 单位正方形上的 Green 定理数值核验
t = np.linspace(0.0, 1.0, 2001)
dt = t[1] - t[0]
def trap(arr):
    return float(np.trapezoid(arr, dx=dt))
# 四边逆时针: 底(y=0,dx), 右(x=1,dy), 顶(y=1,-dx), 左(x=0,-dy)
circ = (trap(t**2 * 0.0)
        + trap(1.0**3 + t**2)
        - trap(t**2 * 1.0)
        - trap(0.0**3 + t**2))
# 理论二重积分值为 2/3
x_g, y_g = np.meshgrid(t[::10], t[::10], indexing="ij")
area_int = float(np.trapezoid(np.trapezoid(2.0 * x_g**2, dx=10*dt, axis=0), dx=10*dt))
print(f"Green: circ={circ:.8f}, area_curl={area_int:.8f}, exact=2/3={2/3:.8f}")

# 2) 球坐标体积元分离积分
r = np.linspace(0, 1, 101)
phi = np.linspace(0, math.pi, 101)
th = np.linspace(0, 2 * math.pi, 101)
vol = (np.trapezoid(r**2, r)
       * np.trapezoid(np.sin(phi), phi)
       * np.trapezoid(np.ones_like(th), th))
print(f"unit ball vol={vol:.8f} vs 4pi/3={4*math.pi/3:.8f}")

# 3) Lagrange 乘子约束最值验证
# (1, 2) = lambda * (2x, 2y) => (x, y) = (1, 2), max = 5
angs = np.linspace(0, 2 * math.pi, 10000)
vals = math.sqrt(5) * np.cos(angs) + 2 * math.sqrt(5) * np.sin(angs)
print(f"Lagrange max exact=5.0, grid max={np.max(vals):.6f}")
```

  **运行结果与观察**：Green 定理左端环量与右端旋度面积分均与 $2/3 \approx 0.66666667$ 吻合，网格误差在 $10^{-5}$ 量级以内；球坐标三重分离积分得到单位球体积 $\approx 4.1887$（理论 $4\pi/3 \approx 4.18879020$）；圆周上采样 $10000$ 点验证 $x + 2y$ 最大值为 $5$（于 $(1, 2)$ 处取到）。

> [!WARNING] 多元微积分中的三类高频误区
> (1) **偏导存在即以为可微或连续**：如 $xy/(x^2+y^2)$ 在原点偏导皆为 $0$ 却不连续；
>   (2) **重积分换元漏掉 Jacobian 因子**：极坐标必乘 $r$、球坐标必乘 $\rho^2\sin\varphi$；
>   (3) **无条件断言“$\operatorname{curl}\mathbf{F} = \mathbf{0} \implies$ 保守场”**：若定义域存在“洞”（非单连通，如挖去原点的平面或挖去 $z$ 轴的空间），闭路环量仍可能非零。

> [!NOTE] 从多元微积分走向卷三、卷五、卷八与卷十
> 本章的全微分、Hessian 与 Lagrange 乘子在卷三第 3、15 章升格为 Banach 空间 Fréchet 微分与变分法，在卷十中成为梯度下降、Newton 法与约束优化的核心语言；Fubini 与 Jacobian 在卷三第 4 章由 Lebesgue 测度严格化；Green/Stokes/Gauss 定理在卷五第 3 章化为流形上的广义 Stokes 定理，并支撑卷八中电磁学 Maxwell 方程与流体守恒律。

## 本章习题

1. **12.1** **[基础]**
    设 $f(x, y) = x^2 y + e^{xy}$。
    (a) 求在点 $(1, 0)$ 处的梯度 $\nabla f(1, 0)$ 与切平面方程；
    (b) 求沿向量 $\mathbf{v} = (3, 4)$ 方向的方向导数，并指出上升最快的单位方向与最大变化率。
2. **12.2** **[基础]**
    找出二元函数 $f(x, y) = x^3 + y^3 - 3xy$ 的全部驻点，并用 Hessian 行列式 $D = f_{xx} f_{yy} - f_{xy}^2$ 逐个判定它们是局部极小、局部极大还是鞍点。
3. **12.3** **[进阶]**
    用 Lagrange 乘子法求函数 $f(x, y, z) = xyz$ 在第一卦限约束椭球面 $\frac{x^2}{a^2} + \frac{y^2}{b^2} + \frac{z^2}{c^2} = 1$（$a, b, c > 0$）上的最大值，再用 AM–GM 不等式交叉验证结果。
4. **12.4** **[进阶]**
    (a) 交换积分次序并精确计算 $\int_0^1 \int_x^1 e^{y^2}\,\mathrm{d} y\,\mathrm{d} x$；
    (b) 完整写出球坐标变换 $x = \rho\sin\varphi\cos\theta,\; y = \rho\sin\varphi\sin\theta,\; z = \rho\cos\varphi$ 的 $3\times 3$ Jacobian 矩阵并计算其行列式 $\rho^2\sin\varphi$；据此求单位球上半球的质量（密度 $\mu = z$）。
5. **12.5** **[挑战]**
    （**穿孔平面漩涡与 Gauss 散度定理**）
    (a) 考察 ${\mathbb{R}}^2 \setminus \{(0, 0)\}$ 上的向量场 $\mathbf{F}(x, y) = \bigl(\frac{-y}{x^2+y^2},\; \frac{x}{x^2+y^2}\bigr)$。直接求偏导验证在每一点 $(x, y) \neq (0, 0)$ 均有 $Q_x - P_y = 0$，但沿单位圆 $x^2 + y^2 = 1$ 逆时针一周的环量 $\oint \mathbf{F}\cdot\mathrm{d}\mathbf{r} = 2\pi$；
    (b) 对向量场 $\mathbf{G}(x, y, z) = (x^3, y^3, z^3)$，利用 Gauss 散度定理计算它穿过单位球面 $S^2$（外法向）的总通量（提示：可用球面对称性 $\iint_{S^2} x^4\,\mathrm{d} S = \iint_{S^2} y^4\,\mathrm{d} S = \iint_{S^2} z^4\,\mathrm{d} S$ 交叉验算）。
6. **12.6** **[编程]**
    编写 Python（NumPy）脚本完成三项检验：(a) 在单位圆盘上用 Green 定理验证 $\mathbf{F}(x, y) = (-y^3, x^3)$ 的边界环量与内部旋度积分（理论值均为 $3\pi/2$）；(b) 验证穿孔漩涡场沿圆心在 $(0, 0)$ 半径 $1$ 的圆周积分为 $2\pi$，而沿圆心在 $(2, 0)$ 半径 $1$（不包原点）的圆周积分为 $0$；(c) 用蒙特卡洛（$200000$ 点）估计单位球体积，核对与 $4\pi/3$ 的相对误差。
