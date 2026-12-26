# 第 13 章 初等常微分方程与建模原型

> [!TIP] 用变化率方程刻画增长、振荡、阻尼与衰减
> 自然界很少直接告诉我们“位置 $x(t)$ 是多少”，它更常给出一条关于**瞬时变化率**的规律（例如加速度等于合力除以质量、人口增速正比于当前人口）。常微分方程（ODE）将这类局部变化规律积分回全局轨迹。本章聚焦最核心的可解原型、能量守恒与相图几何，避免陷入冷门凑微分技巧；严格存在唯一性与混沌理论见卷三第 3、14 章。

## 13.1 一阶常微分方程与方向场直觉

### 13.1.1 可分离变量、积分因子与 Logistic 增长

**(1) 可分离变量**：形如 $\frac{\mathrm{d} y}{\mathrm{d} t} = g(t) h(y)$ 的方程，将变量分离为 $\frac{\mathrm{d} y}{h(y)} = g(t)\,\mathrm{d} t$ 两边积分（注意额外检验平衡解 $h(y^*) = 0$）。例如：

- **指数增长/衰变**：$y' = ky \implies y(t) = y_0 e^{kt}$；
- **Newton 冷却定律**：$T' = -k(T - T_{\mathrm{env}}) \implies T(t) = T_{\mathrm{env}} + (T_0 - T_{\mathrm{env}})e^{-kt}$；
- **Logistic 增长**（受资源环境承载力 $K$ 限制的种群模型）：


$$
\frac{\mathrm{d} y}{\mathrm{d} t} = ry\!\left(1 - \frac{y}{K}\right) \qquad (r, K > 0).
$$

  拆分部分分式 $\frac{1}{y(1 - y/K)} = \frac{1}{y} + \frac{1/K}{1 - y/K}$ 积分，得到经典的 S 形曲线：

$$
y(t) = \frac{K}{1 + \left(\frac{K}{y_0} - 1\right)e^{-rt}} \qquad (y_0 > 0).
$$

  它从初值 $y_0$ 平滑趋近承载力 $K$；当 $y_0 < K/2$ 时，增速在半饱和处 $y = K/2$ 达到峰值（曲线拐点）。

**(2) 一阶线性方程与积分因子**：对于一般一阶线性方程 $y' + p(t)y = q(t)$，构造**积分因子**（integrating factor）

$$
\mu(t) \coloneqq \exp\!\left(\int p(t)\,\mathrm{d} t\right).
$$

因 $\mu'(t) = \mu(t) p(t)$，两边同乘 $\mu(t)$ 后左端恰好反向合并为乘积导数：

$$
\bigl(\mu(t) y(t)\bigr)' = \mu(t) y' + \mu(t) p(t) y = \mu(t) q(t).
$$

两边积分即得通解 $y(t) = \frac{1}{\mu(t)}\left(\int \mu(t) q(t)\,\mathrm{d} t + C\right)$。

### 13.1.2 方向场、平衡稳定性与 Euler 折线

即使方程 $y' = f(t, y)$ 无法求出初等解，也可以在 $(t, y)$ 平面网格上按斜率 $f(t, y)$ 画出短线段，构成**方向场**（slope field）：任何解曲线在所经之处都必须与小线段相切。对于不含显式时间 $t$ 的自治方程 $y' = f(y)$，零点 $f(y^*) = 0$ 是水平常值解（**平衡解**）：

- 若 $f'(y^*) < 0$（下方增速正、上方增速负），附近解均向 $y^*$ 靠拢，称**渐近稳定**（如图中 $y = 1$）；
- 若 $f'(y^*) > 0$（下方降、上方升），附近解均远离 $y^*$，称**不稳定**（如图中 $y = 0$）。

![矢量示意图](./figures/tikz-11d8660889.svg)

沿方向场用固定步长 $h$ 反复走切线折步，便得到最简单的数值解法——**显式 Euler 方法**：$y_{n+1} = y_n + h f(t_n, y_n)$（全局误差为 $O(h)$）。

## 13.2 常系数二阶线性 ODE：振荡、阻尼与共振

### 13.2.1 特征方程三情形

考察常系数齐次二阶线性方程 $a y'' + b y' + c y = 0$（$a \neq 0$）。试探指数解 $y(t) = e^{rt}$，消去 $e^{rt} \neq 0$ 得**特征方程** $ar^2 + br + c = 0$。按判别式 $\Delta = b^2 - 4ac$ 恰好分为三类，通解都含两个独立任意常数 $C_1, C_2$；当 $a, b, c > 0$ 时，它们依次描述过阻尼、临界阻尼与欠阻尼振动：

1. **两个互异实根 $r_1, r_2$（$\Delta > 0$，过阻尼）**：$y(t) = C_1 e^{r_1 t} + C_2 e^{r_2 t}$。
2. **二重实根 $r = -\frac{b}{2a}$（$\Delta = 0$，临界阻尼）**：$y(t) = (C_1 + C_2 t)e^{rt}$。（直接求导代回即可验证 $t e^{rt}$ 确实是第二个独立解。）
3. **共轭复根 $\alpha \pm i\beta$（$\Delta < 0$，$\beta > 0$，欠阻尼振荡）**：借助第 11 章 Euler 公式 $e^{(\alpha + i\beta)t} = e^{\alpha t}(\cos\beta t + i\sin\beta t)$ 取实部与虚部，得实通解：

$$
y(t) = e^{\alpha t}(C_1\cos\beta t + C_2\sin\beta t).
$$

### 13.2.2 非齐次方程、共振与机械/电路能量视角

对于非齐次方程 $a y'' + b y' + c y = g(t)$，线性性保证**通解 = 齐次通解 + 一个特解** $y_p(t)$。当右端项为多项式、指数或正弦余弦时，用**待定系数法**猜同形特解。

尤其重要的物理现象是**共振**（resonance）：考虑无阻尼弹簧受简谐驱动 $y'' + \omega_0^2 y = F_0\cos(\omega t)$。

- 当驱动频率 $\omega \neq \omega_0$ 时，猜 $y_p = A\cos(\omega t)$ 解出 $y_p(t) = \frac{F_0}{\omega_0^2 - \omega^2}\cos(\omega t)$（振幅有限，靠近 $\omega_0$ 时急剧增大）；
- 当驱动频率恰好等于固有频率 $\omega = \omega_0$ 时，普通 $\cos(\omega_0 t)$ 已落在齐次解空间内，须乘上因子 $t$ 试探 $y_p = t(A\cos\omega_0 t + B\sin\omega_0 t)$，解得 $y_p(t) = \frac{F_0}{2\omega_0} t\sin(\omega_0 t)$——**振幅随时间线性无界增长**。

弹簧–质点系统 $m\ddot{x} + c\dot{x} + kx = F(t)$ 与串联 RLC 电路 $L\ddot{q} + R\dot{q} + \frac{1}{C}q = V(t)$ 遵从完全相同的数学方程（质量 $m \leftrightarrow$ 电感 $L$，阻尼 $c \leftrightarrow$ 电阻 $R$，劲度 $k \leftrightarrow$ 电容倒数 $1/C$）。在自由运动（$F = 0$）下定义总机械能 $E(t) \coloneqq \frac{1}{2}m\dot{x}^2 + \frac{1}{2}kx^2$，求导并代入方程立得

$$
\frac{\mathrm{d} E}{\mathrm{d} t} = \dot{x}(m\ddot{x} + kx) = -c\dot{x}^2 \le 0.
$$

当阻尼 $c = 0$ 时能量严格守恒（对应相平面圆/椭圆轨道）；当 $c > 0$ 时能量持续耗散，轨道趋于平衡点，欠阻尼时绕平衡点盘旋趋近。这直接衔接卷八第 1 章的 Lagrange 与 Hamilton 力学。

## 13.3 二维线性系统相图初探

### 13.3.1 化为一阶系统与迹–行列式相图分类

任意二阶方程都能降为一阶向量组：令 $x_1 = x,\; x_2 = \dot{x}$，则 $m\ddot{x} + c\dot{x} + kx = 0$ 化为 $\dot{\mathbf{x}} = A\mathbf{x}$，其中 $A = \begin{pmatrix} 0 & 1 \\ -k/m & -c/m \end{pmatrix}$。

对于一般 $2 \times 2$ 实矩阵系统 $\dot{\mathbf{x}} = A\mathbf{x}$，若 $A$ 有两个独立特征向量 $\mathbf{v}_1, \mathbf{v}_2$（特征值 $\lambda_1, \lambda_2$），通解直接为 $\mathbf{x}(t) = c_1 e^{\lambda_1 t}\mathbf{v}_1 + c_2 e^{\lambda_2 t}\mathbf{v}_2$。特征方程为 $\lambda^2 - \tau\lambda + \Delta = 0$，其中 $\tau \coloneqq \operatorname{tr} A = \lambda_1 + \lambda_2$、$\Delta \coloneqq \det A = \lambda_1 \lambda_2$。曲线 $\Delta = 0$、$\tau^2 = 4\Delta$ 与半轴 $\tau = 0,\ \Delta > 0$ 划分 $(\tau, \Delta)$ 平面，各区域对应如下典型相图：

- $\Delta < 0$（$\lambda_1 < 0 < \lambda_2$）：**鞍点**（saddle，沿一特征方向吸引、另一方向排斥，不稳定）；
- $\Delta > 0,\; \tau^2 > 4\Delta$（同号实根）：**节点**（node；$\tau < 0$ 稳定汇，$\tau > 0$ 不稳定源）；
- $\Delta > 0,\; \tau^2 < 4\Delta,\; \tau \neq 0$（共轭复根）：**焦点/螺旋**（spiral；$\tau < 0$ 内旋稳定，$\tau > 0$ 外旋不稳定）；
- $\Delta > 0,\; \tau = 0$（纯虚根 $\pm i\omega$）：**中心**（center，封闭椭圆周期轨）。

![矢量示意图](./figures/tikz-f1bfd8a636.svg)

### 13.3.2 捕食者–猎物（Lotka–Volterra）守恒量直觉

非线性系统一般无法写闭式解，但有时能找出沿轨道不变的**守恒量**（首次积分）。经典的 Lotka–Volterra 模型刻画猎物数量 $x(t) > 0$ 与捕食者数量 $y(t) > 0$ 的消长：

$$
\dot{x} = \alpha x - \beta xy, \qquad \dot{y} = \delta xy - \gamma y \qquad (\alpha, \beta, \gamma, \delta > 0).
$$

相除消去时间 $t$ 得可分离方程 $\frac{\mathrm{d} y}{\mathrm{d} x} = \frac{y(\delta x - \gamma)}{x(\alpha - \beta y)}$，分离变量并积分：

$$
\left(\delta - \frac{\gamma}{x}\right)\mathrm{d} x + \left(\beta - \frac{\alpha}{y}\right)\mathrm{d} y = 0
  \;\Longrightarrow\;
  H(x, y) \coloneqq \delta x - \gamma\ln x + \beta y - \alpha\ln y = C.
$$

从共存平衡点 $(\gamma/\delta,\alpha/\beta)$ 沿任一射线走向坐标轴或无穷远，严格凸的 $H$ 从最小值一路增至无穷大（见习题 13.5）。所以每条高于最小值的等高线都是环绕平衡点的光滑闭曲线。沿这条曲线，速度大小连续且处处为正，有一个正的下界，故种群状态在有限时间内转完一圈，随后**周期性地循环**。

## 13.4 代码：Euler 与 RK4 能量漂移、Logistic 与共振

### Python：简谐振子能量漂移（Euler vs RK4）、Logistic 与共振包络

下方脚本在简谐振子 $\ddot{x} + x = 0$（初值 $x(0) = 1, v(0) = 0$，守恒能量 $E = \frac{1}{2}(x^2 + v^2) = 0.5$）上对比前向 Euler 法与经典四阶 Runge–Kutta（RK4）在 $t \in [0, 20]$ 内的能量变化；同时验证 Logistic 解析解与共振振幅线性增长。

```python
import math

def f_ho(x, v):
    return v, -x

def simulate_ho(method, dt=0.05, steps=400):
    x, v = 1.0, 0.0
    for _ in range(steps):
        if method == "euler":
            dx, dv = f_ho(x, v)
            x, v = x + dt * dx, v + dt * dv
        else:  # RK4
            k1x, k1v = f_ho(x, v)
            k2x, k2v = f_ho(x + 0.5*dt*k1x, v + 0.5*dt*k1v)
            k3x, k3v = f_ho(x + 0.5*dt*k2x, v + 0.5*dt*k2v)
            k4x, k4v = f_ho(x + dt*k3x, v + dt*k3v)
            x += (dt / 6.0) * (k1x + 2*k2x + 2*k3x + k4x)
            v += (dt / 6.0) * (k1v + 2*k2v + 2*k3v + k4v)
    return x, v, 0.5 * (x * x + v * v)

xe, ve, Ee = simulate_ho("euler")
xr, vr, Er = simulate_ho("rk4")
print(f"t=20 Euler: E={Ee:.4f} (drift={Ee-0.5:+.4f}), E0*(1+dt^2)^N={0.5*(1+0.05**2)**400:.4f}")
print(f"t=20 RK4  : E={Er:.10f} (drift={Er-0.5:+.2e})")
print(f"t=20 exact: x={math.cos(20):.6f}, rk4_x={xr:.6f}")

# Logistic 模型 K=10, r=1, y0=1 在 t=0, 2, 5
for t in (0.0, 2.0, 5.0):
    y = 10.0 / (1.0 + 9.0 * math.exp(-t))
    print(f"Logistic t={t:.0f}: y={y:.4f}")
# 共振解 y=t sin(t)/2 与包络的接触点
for k in range(3):
    t = (k + 0.5) * math.pi
    print(f"t={t:.4f}: |y|={abs(t * math.sin(t) / 2):.4f}")
```

  **运行结果与观察**：在 $t = 20$（约 $3.2$ 个周期）后，前向 Euler 的总能量从 $0.5$ 虚假增长至约 $1.36$（每步切线都朝椭圆外侧偏出），而 RK4 的能量漂移仅为 $-4.34\times 10^{-8}$，位置精度与 $\cos(20)$ 吻合至小数点后五位；Logistic 曲线从 $y(0) = 1$ 平滑升至 $y(2) \approx 4.5085$、$y(5) \approx 9.4283$ 逼近承载力 $10$。共振解在 $t=\pi/2,3\pi/2,5\pi/2$ 处依次碰到上下包络，位移的绝对值均为 $t/2$。

> [!WARNING] ODE 求解与建模中的两处常见陷阱
> (1) **非齐次特解忘乘 $t$**：例如解 $y'' + y = \cos t$ 时，若仍设 $y_p = A\cos t + B\sin t$，代入左端恒为 $0$ 无解；必须检查驱动项是否出现在齐次解中，若出现则乘以 $t$（重根乘 $t^2$）；
>   (2) **用前向 Euler 长期模拟守恒力学系统**：显式 Euler 每步都沿圆周外切线飞出一点，长时间必定产生虚假能量显著增长（卷十中引入保结构的辛 Euler / Störmer–Verlet 积分器解决该问题）。

> [!NOTE] 从初等 ODE 走向卷三、卷八与卷十
> 本章的线性系统与相图分类在卷三第 14 章升格为 Hartman–Grobman 线性化、中心流形、极限环与混沌理论；弹簧能量与 Lotka–Volterra 守恒量在卷八第 1 章汇入 Hamilton 力学与 Noether 守恒律；Euler 与 RK4 的误差及能量漂移则直连卷十的刚性 ODE 与辛积分器。

## 本章习题

1. **13.1** **[基础]**
    (a) 用积分因子法求初值问题 $y' + 2y = e^{-t},\; y(0) = 3$ 的精确解；
    (b) 一杯刚冲好的 $90^\circ\mathrm{C}$ 热茶置于 $20^\circ\mathrm{C}$ 室温下，按 Newton 冷却定律 $T' = -k(T - 20)$，$10$ 分钟后降至 $55^\circ\mathrm{C}$，求冷却常数 $k$ 以及温度降至 $28.75^\circ\mathrm{C}$ 所需的总时间。
2. **13.2** **[基础]**
    求解以下三个常系数二阶线性 ODE 的初值问题（均给定 $y(0) = 1,\; y'(0) = 0$）：
    (a) $y'' + 5y' + 6y = 0$（过阻尼）；
    (b) $y'' + 4y' + 4y = 0$（临界阻尼）；
    (c) $y'' + 2y' + 5y = 0$（欠阻尼）。
3. **13.3** **[进阶]**
    (a) 设种群沿 S 形曲线增长，记 $y(0)=y_0$。用分离变量和部分分式法推导 Logistic 方程 $y' = ry(1 - y/K)$ 的解 $y(t) = \frac{K}{1 + (K/y_0 - 1)e^{-rt}}$，并证明二阶导 $y'' = 0$ 恰在 $y = K/2$ 处（增速最大点）；
    (b) 画出并分析自治方程 $y' = y(1 - y)(y - 2)$ 的三个平衡解 $y^* = 0, 1, 2$，判定各自是稳定还是不稳定。
4. **13.4** **[进阶]**
    考虑受迫简谐振子 $y'' + \omega_0^2 y = \cos(\omega t)$（初始静止：$y(0) = y'(0) = 0$）。
    (a) 当 $\omega \neq \omega_0$ 时求出精确解（并写成拍频形式 $\frac{2}{\omega_0^2 - \omega^2}\sin\frac{(\omega_0-\omega)t}{2}\sin\frac{(\omega_0+\omega)t}{2}$）；
    (b) 令 $\omega \to \omega_0$ 取极限，并与直接用待定系数法求得的共振解 $y(t) = \frac{t}{2\omega_0}\sin(\omega_0 t)$ 核对一致。
5. **13.5** **[挑战]**
    (a) 用特征分解求解二维线性系统 $\dot{\mathbf{x}} = \begin{pmatrix} 1 & 2 \\ 2 & 1 \end{pmatrix}\mathbf{x}$ 的通解，依据 $(\tau, \Delta)$ 判定原点类型并写出稳定与不稳定特征直线；
    (b) 验证 Lotka–Volterra 守恒量 $H(x, y) = \delta x - \gamma\ln x + \beta y - \alpha\ln y$ 沿任意正象限解轨迹满足 $\frac{\mathrm{d}}{\mathrm{d} t} H(x(t), y(t)) \equiv 0$，并用第 12 章 Hessian 判别证明平衡点 $(x^*, y^*) = (\gamma/\delta, \alpha/\beta)$ 是 $H$ 的严格极小点。
6. **13.6** **[编程]**
    编写 Python 脚本完成两项长期积分实验：(a) 对简谐振子 $\ddot{x} + x = 0$（$x(0)=1, v(0)=0, \Delta t = 0.05$）运行 $t \in [0, 50]$，对比前向 Euler、辛 Euler（先更新 $v_{n+1} = v_n - \Delta t\,x_n$，再用新速度更新 $x_{n+1} = x_n + \Delta t\,v_{n+1}$）与 RK4 的最大能量偏差 $|E(t) - 0.5|$；(b) 用 RK4 模拟 Lotka–Volterra 系统（$\alpha=1, \beta=0.5, \gamma=0.8, \delta=0.4$，初值 $(3, 1)$）至 $t = 30$，验证守恒量 $H(x, y)$ 漂移量极小。
