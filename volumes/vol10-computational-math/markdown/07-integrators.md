# 第 7 章 刚性 ODE、DAE、数值 SDE 与辛几何积分器

> [!TIP] 多尺度刚性、长期辛守恒与随机路径微积分
> 时间演化的数值离散绝非单纯追逐局部 Taylor 截断阶数，而是必须尊重微分方程的内在几何与概率结构。三类物理与统计动力学提出了截然不同的数值保真诉求：
>
> 1. **刚性多尺度与代数约束**：化学反应动力学与热扩散半离散常微分方程同时包含毫秒级衰减的快瞬态与小时级演化的慢流形。即便快瞬态早已肉眼不可见，显式 Runge–Kutta 法仍被迫采用极小步长，否则舍入误差会迅速放大至溢出；而在带有代数守恒约束的微分代数方程（DAE）中，不满足相容初值或指标过高的格式更会产生显著数值漂移。
> 2. **哈密顿系统长期保真**：天体力学与分子动力学须模拟成千上万个周期。经典四阶 Runge–Kutta（RK4）虽单步极准，却可能因人工耗散而出现能量与角动量漂移；而二阶辛 Störmer–Verlet 格式每步仅算一次力场，在适当的固定步长和解析性条件下，能在很长时间内近似保持修正哈密顿量。
> 3. **随机微积分与布朗路径**：在 Itô 随机微分方程中，布朗增量满足二次变差 $(\mathrm{d} W_t)^2=\mathrm{d} t$，改变了 Taylor 展开的阶数计数。最直观的 Euler–Maruyama 格式在同路径均方根误差意义下一般为 $1/2$ 阶，在分布期望弱收敛意义下达 $1$ 阶；对光滑的标量单噪声方程，补上二重 Itô 积分修正（Milstein 格式）可将强收敛提至 $1$ 阶。
>
> 本章系统建立刚性 A/L-稳定性与 DAE 指标、保辛几何积分与后向修正能量，以及数值 SDE 的强/弱收敛与均方稳定理论。

## 7.1 Runge–Kutta、多步法、刚性稳定性与 DAE 指标

考虑初值问题 $y'(t)=f(t,y(t))$，$y(t_0)=y_0\in{\mathbb{R}}^d$。在固定步长 $h>0$ 下，单步多级方法通过在步内布置内部级点实现高阶精度与大稳定域。

> [!NOTE] 定义 7.1（Runge–Kutta 方法、稳定函数与 A/L-稳定性）
> 由系数矩阵 $A=(a_{ij})\in{\mathbb{R}}^{s\times s}$、权重 $b=(b_1,\dots,b_s)^T$ 与节点 $c=(c_1,\dots,c_s)^T$（满足 $c_i=\sum_j a_{ij}$）刻画的 $s$ 级 **Runge–Kutta（RK）方法**按如下格式推进：
>
> $$
> Y_i = y_n + h\sum_{j=1}^s a_{ij} f(t_n+c_j h, Y_j),\qquad
>   y_{n+1} = y_n + h\sum_{i=1}^s b_i f(t_n+c_i h, Y_i).
> $$
>
> 若 $A$ 严格下三角，称为显式 RK；否则为隐式 RK。将其作用于 Dahlquist 线性测试方程 $y'=\lambda y$（$\lambda\in{\mathbb{C}}$），记无量纲步长 $z\coloneqq h\lambda$，消去级值 $Y=(I-zA)^{-1}\mathbf{1}\,y_n$ 后得 $y_{n+1}=R(z)y_n$，其中有理函数
>
> $$
> R(z) \coloneqq 1 + z\,b^T(I - zA)^{-1}\mathbf{1}
>   = \frac{\det\bigl(I - zA + z\mathbf{1}b^T\bigr)}{\det(I - zA)} \tag{7.1}
> $$
>
> 称为该方法的**稳定函数**（stability function）。
>
> 1. **绝对稳定域**定义为 $\mathcal{S} \coloneqq \{z\in{\mathbb{C}} : |R(z)|\le 1\}$。
> 2. 若左半复平面 ${\mathbb{C}}^- \coloneqq \{z\in{\mathbb{C}} : \operatorname{Re}z\le 0\}\subseteq\mathcal{S}$，称该方法 **A-稳定**（A-stable）。
> 3. 若方法 A-稳定且进一步满足 $\lim_{\operatorname{Re}z\to -\infty} R(z) = 0$，称其 **L-稳定**（L-stable）。

当系统 Jacobian 的特征值在左半平面跨度极大（如 $\lambda_1=-1,\ \lambda_2=-10^6$）时，称方程具有**刚性**（stiffness）。下面的定理对比了四类代表性 RK 方法的刚性稳定品质。

> [!IMPORTANT] 定理 7.2（显式 RK 局限与隐式 Euler、中点法、Radau IIA 的 A/L-稳定性）
> 对定义 7.1 的单步 RK 方法：
>
> 1. 任意相容的显式 $s$ 级 RK 方法（$\sum_{i=1}^s b_i=1$）的稳定函数 $R(z)$ 均为次数介于 $1$ 与 $s$ 之间的非常数多项式，其绝对稳定域 $\mathcal{S}$ 必有界，故绝不可能 A-稳定；
> 2. 隐式 Euler 法（$R(z)=\frac{1}{1-z}$）既 A-稳定又 L-稳定；
> 3. 隐式中点法与梯形法（$R(z)=\frac{1+z/2}{1-z/2}$）A-稳定，但不 L-稳定（$\lim_{|z|\to\infty} R(z) = -1$）；
> 4. 两级三阶 Radau IIA 方法
>
> $$
> A = \begin{pmatrix} 5/12 & -1/12 \\ 3/4 & 1/4 \end{pmatrix},
>     \qquad
>     b^T = \Bigl(\frac{3}{4},\, \frac{1}{4}\Bigr),
>     \qquad
>     c = \Bigl(\frac{1}{3},\, 1\Bigr)^T
> $$
>
>   具有稳定函数 $R(z)=\frac{1+z/3}{1 - 2z/3 + z^2/6}$，同时严格满足 A-稳定与 L-稳定。

**证明.** (1) 当 $A$ 严格下三角时，$A^s=0$ 幂零，故 $(I-zA)^{-1}=\sum_{k=0}^{s-1} z^k A^k$，代入 (7.1) 并由相容性 $b^T\mathbf{1}=1$ 知 $R(z)=1+z+\cdots$ 是次数介于 $1$ 与 $s$ 之间的非常数多项式。当 $|z|\to\infty$ 时 $|R(z)|\to\infty$，因此 $\mathcal{S}$ 必有界，无法包含 ${\mathbb{C}}^-$。

(2) 对隐式 Euler 法，当 $\operatorname{Re}z\le 0$ 时 $|1-z|^2 = (1-\operatorname{Re}z)^2 + (\operatorname{Im}z)^2 \ge 1$，故 $|R(z)| = |1-z|^{-1} \le 1$（A-稳定）；且当 $\operatorname{Re}z\to -\infty$ 时 $|1-z|^{-1}\to 0$（L-稳定）。

(3) 对 $R(z)=\frac{1+z/2}{1-z/2}$，比较分母与分子模平方之差：

$$
|1 - z/2|^2 - |1 + z/2|^2 = -2\operatorname{Re}z \ge 0,\qquad \forall z\in{\mathbb{C}}^-.
$$

且极点 $z=2$ 位于右半平面，故 $|R(z)|\le 1$ 在 ${\mathbb{C}}^-$ 处处成立（A-稳定）；但 $\lim_{\operatorname{Re}z\to -\infty} R(z) = -1 \neq 0$，故不 L-稳定，极刚性分量会以 $(-1)^n$ 交替振荡而难以迅速阻尼。

(4) 对两级 Radau IIA，直接计算

$$
\det(I-zA) = \Bigl(1-\frac{5z}{12}\Bigr)\Bigl(1-\frac{z}{4}\Bigr) + \frac{3z^2}{48}
  = 1 - \frac{2}{3}z + \frac{1}{6}z^2,
$$

且 $\mathbf{1}b^T - A = \begin{pmatrix}1/3 & 1/3 \\ 0 & 0\end{pmatrix}$，故 $\det(I - zA + z\mathbf{1}b^T) = 1 + \frac{z}{3}$，由此式 (7.1) 给出 $R(z) = \frac{1+z/3}{1 - 2z/3 + z^2/6}$。分母零点为 $z = 2\pm i\sqrt{2}$，均严格位于右半平面（$\operatorname{Re}z = 2 > 0$），故 $R(z)$ 在 ${\mathbb{C}}^-$ 上解析且 $\lim_{|z|\to\infty} R(z) = 0$。检验虚轴 $z=i\omega$（$\omega\in{\mathbb{R}}$）：

$$
\begin{aligned}
|1 - \tfrac{2}{3}i\omega - \tfrac{1}{6}\omega^2|^2 - |1 + \tfrac{1}{3}i\omega|^2
  &= \Bigl(1-\frac{\omega^2}{6}\Bigr)^2 + \frac{4\omega^2}{9} - \Bigl(1+\frac{\omega^2}{9}\Bigr) \\
  &= \frac{\omega^4}{36} \ge 0,
\end{aligned}
$$

即在边界 $i{\mathbb{R}}$ 上 $|R(i\omega)|\le 1$。由复分析最大模原理（卷三第 7 章），在全左半平面 ${\mathbb{C}}^-$ 必有 $|R(z)|\le 1$；结合 $\lim_{|z|\to\infty} R(z)=0$，同时证得 A-稳定与 L-稳定。 $\blacksquare$

另一大类经典方法是复用历史时刻信息的**线性多步法**（LMM）：$\sum_{j=0}^k \alpha_j y_{n+j} = h\sum_{j=0}^k \beta_j f(t_{n+j}, y_{n+j})$（$\alpha_k=1$），其生成多项式记为 $\rho(\zeta)\coloneqq\sum_{j=0}^k \alpha_j \zeta^j$ 与 $\sigma(\zeta)\coloneqq\sum_{j=0}^k \beta_j \zeta^j$。多步法收敛的基石是**零稳定性**（根条件：$\rho(\zeta)=0$ 的所有根满足 $|\zeta|\le 1$，且单位圆上的根均为单根），而在精度与刚性稳定性之间存在固有的代数阶数限制。

> [!IMPORTANT] 定理 7.3（Dahlquist 第一与第二稳定障碍）
> 对 $k$ 步线性多步法：
>
> 1. **第一障碍**：零稳定的 $k$ 步 LMM 的相容阶 $p$ 满足 $p\le k+2$（$k$ 为偶数）、$p\le k+1$（$k$ 为奇数）；若为显式（$\beta_k=0$）则必有 $p\le k$。
> 2. **第二障碍**：任意 A-稳定的线性多步法必为隐式且其阶数不超过 $2$（$p\le 2$）；在所有二阶 A-稳定 LMM 中，梯形法具有绝对值最小的归一化误差常数 $C_3=-\frac{1}{12}$。

Dahlquist 第二障碍解释了数值计算中的两项关键设计选择：其一，向后差分公式（BDF）在 $k\le 2$ 时 A-稳定，而高阶 BDF3–BDF6 只能退而求其次追求包含负实轴楔形区域的 $A(\alpha)$-稳定性（且 BDF7 起丧失零稳定性）；其二，隐式 Runge–Kutta 家族（如 Radau IIA 与 Gauss–Legendre）不受第二障碍约束，可以构造出任意高阶的 A-稳定方法，其中 Radau IIA 还具有 L-稳定性。下面的命题展示达到第二障碍阶数上界的二阶向后差分法 BDF2。

> [!IMPORTANT] 命题 7.4（BDF2 的零稳定性与 A/L-稳定性）
> 二步向后差分公式（BDF2）$\frac{3}{2}y_{n+2}-2y_{n+1}+\frac{1}{2}y_n = h f(t_{n+2}, y_{n+2})$ 是二阶、零稳定且同时满足 A-稳定与 L-稳定的线性多步法（这里对多步法用全部特征根的最大模代替单步稳定函数的模来定义 L-稳定性）。

**证明.** 其生成多项式为 $\rho(\zeta)=\frac{3}{2}\zeta^2-2\zeta+\frac{1}{2}=\frac{1}{2}(\zeta-1)(3\zeta-1)$ 与 $\sigma(\zeta)=\zeta^2$。$\rho(\zeta)=0$ 的根为 $\zeta_1=1$（单根）与 $\zeta_2=\frac{1}{3}$（位于单位圆内部），故满足零稳定根条件。将其作用于测试方程 $y'=\lambda y$（$z=h\lambda$），特征方程为 $\rho(\zeta)-z\sigma(\zeta)=0$，即边界轨迹曲线 $z(\theta) = \frac{\rho(e^{i\theta})}{\sigma(e^{i\theta})} = \frac{3}{2}-2e^{-i\theta}+\frac{1}{2}e^{-2i\theta}$。利用倍角公式 $\cos(2\theta)=2\cos^2\theta-1$ 计算实部：

$$
\operatorname{Re}z(\theta)
  = \frac{3}{2} - 2\cos\theta + \frac{1}{2}(2\cos^2\theta - 1)
  = (1 - \cos\theta)^2 \ge 0.
$$

因而稳定域边界位于右半平面 $\operatorname{Re}z\ge 0$，且仅在 $\theta\equiv 0\pmod{2\pi}$ 时于原点 $z=0$ 触及虚轴。当 $\operatorname{Re}z\to -\infty$ 时特征方程 $(\frac{3}{2}-z)\zeta^2 - 2\zeta + \frac{1}{2}=0$ 的两个根均趋于 $0$（位于单位圆内），由根对参数的连续性，在连通区域 ${\mathbb{C}}^-\setminus\{0\}$ 上特征根皆严格满足 $|\zeta|<1$（而在 $z=0$ 处由前述零稳定性为单根 $\zeta_1=1$ 与 $\zeta_2=\frac{1}{3}$），且 $\operatorname{Re}z\to -\infty$ 时两根均趋于零，故 BDF2 同时 A-稳定与 L-稳定。 $\blacksquare$

当刚性参数趋于无穷大（奇异摄动极限 $\varepsilon\to 0$）时，快变量微分方程退化为纯代数约束，系统演化为**微分代数方程（DAE）**。

> [!NOTE] 定义 7.5（半显式 DAE、代数变量与微分指标）
> 形如
>
> $$
> y' = f(y, z), \qquad 0 = g(y, z) \tag{7.2}
> $$
>
> 的系统称为**半显式微分代数方程**，其中 $y(t)\in{\mathbb{R}}^{d_y}$ 为微分变量，$z(t)\in{\mathbb{R}}^{d_z}$ 为**代数变量**。将其转化为关于 $(y,z)$ 的显式常微分方程组所需对代数方程 $g(y,z)=0$ 沿解轨线求时间导数的最少次数，称为该 DAE 的**微分指标**（differentiation index）：
>
> 1. **指标 $1$**：若偏 Jacobian $\partial_z g(y,z)$ 沿轨线可逆，只需对 $g(y,z)=0$ 求导一次即得 $z' = -(\partial_z g)^{-1}(\partial_y g)f(y,z)$。此时初值必须满足**相容条件** $g(y_0,z_0)=0$；采用隐式 Euler 或 Radau IIA 在每步同时联立求解离散差分与 $g(y_{n+1},z_{n+1})=0$ 即可稳定推进。
> 2. **高指标（指标 $\ge 2$）**：以刚性单摆为例，位置 $(x,y)$ 与 Lagrange 乘子 $\lambda$ 满足 $x''=-\lambda x,\ y''=-\lambda y - g$ 及长度约束 $x^2+y^2-L^2=0$。一次求导得速度正交约束 $x x'+y y'=0$（隐含约束）；二次求导得 $(x')^2+(y')^2 - \lambda L^2 - g y = 0$（消出 $\lambda$）；三次求导方得 $\lambda'$ 的显式 ODE，故单摆为**指标 $3$** DAE。高指标 DAE 对舍入与插值误差极其敏感，工程上常先降指标（如 Baumgarte 稳定或 Gear–Gupta–Leimkuhler 投影）后再离散。

#### 例 7.6（指标 $1$ DAE 的相容初值与无相消隐式推进）

考虑半显式指标 $1$ 系统 $y'=-z,\ 0=z-y^2$（$g_z\equiv 1$ 恒可逆，消去 $z$ 得精确解 $y(t)=(y_0^{-1}+t)^{-1}$）。若误取不相容初值 $(y_0,z_0)=(1,0)$，虽然 $y_0=1$，但 $z_0=0\neq y_0^2=1$ 违背约束流形，必须先投影修正为相容初值 $(1,1)$。采用隐式 Euler 法同时离散微分与代数方程得 $y_+ = y - hz_+,\ z_+ = y_+^2$，即二次方程 $h y_+^2 + y_+ - y = 0$。在 $y>0$ 时选取与旧值连续的正根，并仿照第 1 章避免相消的共轭改写：

$$
y_+ = \frac{-1 + \sqrt{1+4hy}}{2h}
      = \frac{2y}{1 + \sqrt{1+4hy}},
  \qquad z_+ = y_+^2.
$$

当 $h\to 0^+$ 时，前者分子面临 $1-1$ 灾难性相消，后者分母恒大于 $2$ 且无任何相消，同时在每一步严格将代数残差 $|z_+-y_+^2|$ 保持在机器精度量级。

#### 例 7.7（刚性显式发散与隐式中点振荡对照）

考察线性非齐次刚性方程 $y' = -1000(y - \cos t) - \sin t$，$y(0)=2$，其精确解为 $y(t)=e^{-1000t}+\cos t$：初始瞬态 $e^{-1000t}$ 在 $t=0.01$ 时已衰减至 $e^{-10}\approx 4.5\times 10^{-5}$，此后解沿慢流形 $\cos t$ 平稳运动。若取固定步长 $h=0.05$（此时 $z = h\lambda = -50$）：

- 显式 Euler 放大因子为 $1+z = -49$，仅推进 $10$ 步误差即增长至 $49^{10}\approx 7.98\times 10^{16}$ 而严重发散（稳定门槛为 $h < 0.002$）；
- 隐式中点法虽然 A-稳定，但其放大因子为 $R(-50)=\frac{-24}{26}\approx -0.923$，至 $t=1$（$20$ 步后）初始瞬态仍残留 $(-0.923)^{20}\approx 0.202$ 的大幅伪振荡；
- L-稳定的隐式 Euler（$R(-50)=\frac{1}{51}$）与两级 Radau IIA（$R(-50)\approx -0.035$）迅速衰减刚性瞬态，在 $t=1$ 处误差分别降至 $1.39\times 10^{-5}$ 与 $2.06\times 10^{-7}$。

### 7.1.1 指数积分器、IMEX 与算子分裂法

在半离散偏微分方程（如反应扩散方程、Navier–Stokes 或非线性 Schrödinger 方程）中，常微分方程组往往天然呈现**半线性刚性结构**：$y'(t) = L y(t) + N(y(t))$，其中线性算子 $L$ 含高阶空间微分因而高度刚性，非线性项 $N(y)$ 则相对非刚性。若对全系统施以隐式 RK/BDF，每步均须解大型非线性方程组；而利用算子结构则可衍生出三类高效专门算法。

> [!NOTE] 定义 7.8（指数时间差分（ETD / $\varphi$-函数）、IMEX 与算子分裂）
> 考虑半线性刚性系统 $y' = L y + N(y)$（或一般加性分解 $y' = f_A(y) + f_B(y)$，子流记作 $\Phi_h^A,\ \Phi_h^B$）：
>
> 1. **指数时间差分（ETD）与 $\varphi$-函数**：由常数变易公式得精确积分恒等式
>
> $$
> y(t_n + h) = e^{hL} y(t_n) + \int_0^h e^{(h-\tau)L} N\bigl(y(t_n+\tau)\bigr)\,\mathrm{d}\tau.
> $$
>
>   定义一族整函数 **$\varphi$-函数**（$\varphi$-functions）：$\varphi_0(z) \coloneqq e^z$，对 $k\ge 1$ 令
>
> $$
> \varphi_k(z) \coloneqq \frac{1}{(k-1)!}\int_0^1 e^{(1-\theta)z}\,\theta^{k-1}\,\mathrm{d}\theta
>     = \sum_{j=0}^{\infty} \frac{z^j}{(j+k)!}, \tag{7.3}
> $$
>
>   满足递推 $z\varphi_{k+1}(z) = \varphi_k(z) - \frac{1}{k!}$。将 $N(y(t_n+\tau))$ 近似为常值 $N(y_n)$ 得一阶**指数 Euler（ETD1）格式**
>
> $$
> y_{n+1} = e^{hL} y_n + h\,\varphi_1(hL) N(y_n);
> $$
>
>   以两级预测-校正插值 $N$ 得二阶 **ETD2RK**：先算 $Y_2 = e^{hL} y_n + h\varphi_1(hL)N(y_n)$，再更新 $y_{n+1} = Y_2 + h\varphi_2(hL)\bigl(N(Y_2)-N(y_n)\bigr)$。ETD 精确积分刚性线性部分 $L$，完全摆脱其显式步长限制；对大规模稀疏矩阵 $L$，算子作用 $\varphi_k(hL)v$ 无需显式构造矩阵，直接由第 3 章命题 3.8 的 Krylov 矩阵函数逼近高效求得。
> 2. **隐式-显式方法（IMEX）**：对刚性线性项 $L$ 采用隐式离散、对非刚性项 $N$ 采用显式离散，每步仅解一次*线性*方程组而免除非线性 Newton 迭代。典型例子包括一阶 **IMEX-Euler** $(I - hL)y_{n+1} = y_n + h N(y_n)$ 与二阶 **Crank–Nicolson / Adams–Bashforth（CNAB）**：
>
> $$
> \Bigl(I - \frac{h}{2}L\Bigr) y_{n+1}
>     = \Bigl(I + \frac{h}{2}L\Bigr) y_n + \frac{h}{2}\bigl(3 N(y_n) - N(y_{n-1})\bigr).
> $$
> 3. **Lie–Trotter 与 Strang 算子分裂**：将系统拆为可分别高效求解的子系统 $y' = f_A(y)$ 与 $y' = f_B(y)$，定义一阶 **Lie–Trotter 分裂** $\Phi_h^{\mathrm{LT}} \coloneqq \Phi_h^B \circ \Phi_h^A$ 与对称二阶 **Strang 分裂** $\Phi_h^{\mathrm{Strang}} \coloneqq \Phi_{h/2}^A \circ \Phi_h^B \circ \Phi_{h/2}^A$（第 7.2 节的 Störmer–Verlet 即其在可分离哈密顿系统上的重要特例）。

算子分裂的精确局部截断阶数与误差首项完全由算子对易子及 Baker–Campbell–Hausdorff（BCH）公式刻画。

> [!IMPORTANT] 命题 7.9（BCH 展开与 Lie–Trotter / Strang 分裂阶数条件）
> 设线性算子（或光滑向量场李导数）$A, B$ 记对易子 $[A,B] \coloneqq AB - BA$。利用 Baker–Campbell–Hausdorff 公式 $e^{hA}e^{hB} = \exp\bigl(h(A+B) + \frac{h^2}{2}[A,B] + \frac{h^3}{12}([A,[A,B]]-[B,[A,B]]) + O(h^4)\bigr)$，在小步长 $h$ 下成立：
>
> 1. **Lie–Trotter 分裂（$1$ 阶）**：
>
> $$
> e^{hB} e^{hA}
>     = \exp\!\left(h(A+B) + \frac{h^2}{2}[B,A] + O(h^3)\right),
> $$
>
>   局部误差为 $O(h^2)$、全局精度为 $1$ 阶（当且仅当 $[A,B]=0$ 时分裂精确无误差）。
> 2. **Strang 对称分裂（$2$ 阶）**：对称复合的对数中全部偶数次幂项消失，满足
>
> $$
> \begin{aligned}
>     e^{\frac{h}{2}A} e^{hB} e^{\frac{h}{2}A}
>     = \exp\!\Bigl( & h(A+B) + O(h^5) \\
>       & + h^3\Bigl(\frac{1}{12}[B,[B,A]] - \frac{1}{24}[A,[A,B]]\Bigr)\Bigr),
>   \end{aligned} \tag{7.4}
> $$
>
>   因而局部截断误差为 $O(h^3)$、全局收敛阶至少为 $2$ 阶：当三阶主导误差对易子 $\frac{1}{12}[B,[B,A]] - \frac{1}{24}[A,[A,B]]$ 非零时，全局收敛阶恰为 $2$ 阶；若该三阶项抵消，由于对数展开中偶次幂系数恒为零，全局收敛阶自动提升至至少 $4$ 阶；特别地，当 $[A,B]=0$ 或二步幂零条件 $[A,[A,B]]=[B,[B,A]]=0$ 成立时，该对称分裂精确无误差。

**证明.** (1) 直接对 $e^{hB} e^{hA}$ 应用 BCH 公式即得。

(2) 对三项乘积按 $h$ 的幂次展开至 $O(h^3)$：

$$
\begin{aligned}
e^{\frac{h}{2}A} e^{hB} e^{\frac{h}{2}A}
  &= \Bigl(I + \frac{h}{2}A + \frac{h^2}{8}A^2 + \frac{h^3}{48}A^3\Bigr)
     \Bigl(I + hB + \frac{h^2}{2}B^2 + \frac{h^3}{6}B^3\Bigr) \\
  &\quad\times\Bigl(I + \frac{h}{2}A + \frac{h^2}{8}A^2 + \frac{h^3}{48}A^3\Bigr) + O(h^4).
\end{aligned}
$$

收集各次幂项：一阶项为 $h(A+B)$；二阶项为 $h^2\bigl(\frac{1}{2}A^2 + \frac{1}{2}AB + \frac{1}{2}BA + \frac{1}{2}B^2\bigr) = \frac{h^2}{2}(A+B)^2$，与 $e^{h(A+B)}$ 的二阶项完全一致。比较三阶项与 $\frac{h^3}{6}(A+B)^3$ 之差：

$$
\begin{aligned}
&\text{系数差} =
  \Bigl(\frac{1}{8}-\frac{1}{6}\Bigr)(A^2 B + B A^2)
  + \Bigl(\frac{1}{4}-\frac{1}{6}\Bigr) A B A \\
  &\qquad\quad + \Bigl(\frac{1}{4}-\frac{1}{6}\Bigr)(A B^2 + B^2 A)
  + \Bigl(0 - \frac{1}{6}\Bigr) B A B \\
  &= -\frac{1}{24}(A^2 B - 2 A B A + B A^2)
     + \frac{1}{12}(B^2 A - 2 B A B + A B^2) \\
  &= -\frac{1}{24}[A,[A,B]] + \frac{1}{12}[B,[B,A]].
\end{aligned}
$$

又因对称复合满足时间可逆性 $\Phi_{-h}^{\mathrm{Strang}}\circ \Phi_h^{\mathrm{Strang}} = I$，其有效指数生成元 $\Omega(h)$ 必满足 $\Omega(-h)=-\Omega(h)$，故仅含奇数次幂，四阶项自动消失，式 (7.4) 得证。若需构造三阶或四阶以上分裂（如 Yoshida 四阶对称复合 $\Phi_{\gamma_1 h}^{\mathrm{Strang}}\circ\Phi_{\gamma_2 h}^{\mathrm{Strang}}\circ\Phi_{\gamma_1 h}^{\mathrm{Strang}}$，$\gamma_1=(2-2^{1/3})^{-1},\ \gamma_2 = 1 - 2\gamma_1 < 0$），Sheng–Suzuki 定理证明任何三阶及以上实系数分裂必然包含负时间子步长，因此适用于时间可逆的哈密顿或色散系统，却不能直接用于不可逆的抛物型热扩散算子。 $\blacksquare$

## 7.2 辛几何积分器与修正哈密顿量

与耗散的刚性系统截然相反，经典力学中的保守系统由相空间上的哈密顿流驱动，其核心不变量是辛 $2$-形式与能量。

> [!NOTE] 定义 7.10（哈密顿系统与辛积分器）
> 设光滑**哈密顿量** $H:{\mathbb{R}}^{2d}\to{\mathbb{R}}$ 依赖于广义坐标 $q\in{\mathbb{R}}^d$ 与共轭动量 $p\in{\mathbb{R}}^d$，记 $z=(q^T,p^T)^T$ 与标准辛矩阵 $J \coloneqq \begin{pmatrix}0 & I_d \\ -I_d & 0\end{pmatrix}$（满足 $J^T=-J=J^{-1}$）。正则**哈密顿方程**为
>
> $$
> q' = \nabla_p H(q,p),\qquad p' = -\nabla_q H(q,p)
>   \quad\Longleftrightarrow\quad z' = J\nabla H(z). \tag{7.5}
> $$
>
> 称光滑单步离散映射 $\Phi_h: {\mathbb{R}}^{2d}\to{\mathbb{R}}^{2d}$ 是一个**辛积分器**（symplectic integrator），若其 Jacobian 矩阵 $D\Phi_h(z)$ 处处保持标准辛双线性型：
>
> $$
> \bigl(D\Phi_h(z)\bigr)^T J\, D\Phi_h(z) = J,
>   \qquad \forall z\in{\mathbb{R}}^{2d}. \tag{7.6}
> $$

由 $\det\bigl((D\Phi_h)^T J D\Phi_h\bigr) = (\det D\Phi_h)^2 \det J = \det J$（及连续依赖于 $h\to 0$ 得 $\det D\Phi_0 = 1$），任何辛映射自动严格保持相空间体积 $\det D\Phi_h(z)\equiv 1$（离散 Liouville 定理）；在 $d=1$ 维情形，保辛等价于精确保持相平面面积。

> [!IMPORTANT] 定理 7.11（Störmer–Verlet 与隐式中点法的保辛性）
> 1. 对可分离哈密顿量 $H(q,p)=T(p)+V(q)$（$T,V\in C^3$），**速度 Störmer–Verlet 格式**（蛙跳法）
>
> $$
> \begin{aligned}
>       p_{n+1/2} &= p_n - \tfrac{h}{2}\nabla V(q_n), \\
>       q_{n+1} &= q_n + h\nabla T(p_{n+1/2}), \\
>       p_{n+1} &= p_{n+1/2} - \tfrac{h}{2}\nabla V(q_{n+1})
>     \end{aligned} \tag{7.7}
> $$
>
>   是显式、时间对称（$\Phi_{-h}\circ\Phi_h=\mathrm{id}$）、二阶精度且严格保辛的积分器。
> 2. 对任意一般（未必可分离）光滑哈密顿量 $H\in C^2({\mathbb{R}}^{2d})$，**隐式中点法**
>
> $$
> z_{n+1} = z_n + h\,J\nabla H\Bigl(\frac{z_n + z_{n+1}}{2}\Bigr)
> $$
>
>   在充分小步长下严格保辛且时间对称。

**证明.** (1) 将式 (7.7) 识别为两个精确子流的 Strang 对称复合 $\Phi_h^{\mathrm{SV}} = \Phi_{h/2}^V \circ \Phi_h^T \circ \Phi_{h/2}^V$，其中势能踢步 $\Phi_\tau^V(q,p)=(q,\, p-\tau\nabla V(q))$ 与动能漂移 $\Phi_\tau^T(q,p)=(q+\tau\nabla T(p),\, p)$ 的 Jacobian 分别为

$$
D\Phi_\tau^V = \begin{pmatrix} I_d & 0 \\ -\tau\nabla^2 V(q) & I_d \end{pmatrix},
  \qquad
  D\Phi_\tau^T = \begin{pmatrix} I_d & \tau\nabla^2 T(p) \\ 0 & I_d \end{pmatrix}.
$$

因 Hessian 矩阵 $S_V\coloneqq\nabla^2 V(q)$ 对称（$S_V^T=S_V$），直接展开验证：

$$
(D\Phi_\tau^V)^T J\, D\Phi_\tau^V
  = \begin{pmatrix} I & -\tau S_V \\ 0 & I \end{pmatrix}
    \begin{pmatrix} 0 & I \\ -I & 0 \end{pmatrix}
    \begin{pmatrix} I & 0 \\ -\tau S_V & I \end{pmatrix}
  = \begin{pmatrix} \tau(S_V-S_V^T) & I \\ -I & 0 \end{pmatrix} = J.
$$

同理 $(D\Phi_\tau^T)^T J\, D\Phi_\tau^T = J$。因为满足 (7.6) 的映射的复合仍满足该式（链式法则 $(AB)^T J (AB) = B^T(A^T J A)B = J$），故 $\Phi_h^{\mathrm{SV}}$ 严格保辛。时间对称性由 $(\Phi_{h/2}^V)^{-1}=\Phi_{-h/2}^V$ 与 $(\Phi_h^T)^{-1}=\Phi_{-h}^T$ 直接推出；由 $\Phi_{-h}\circ\Phi_h=\mathrm{id}$，任何相容时间对称单步法的单步局部误差首项 $\Phi_h(z)-\varphi_h(z)=C(z)h^{p+1}+O(h^{p+2})$ 必满足 $\bigl(1+(-1)^{p+1}\bigr)C(z)=0$（等价地，单步映射的形式对数仅含奇数次 $h$），故精度阶 $p$ 必为偶数（此处为二阶）。

(2) 记 $\bar{z}\coloneqq\frac{z_n+z_{n+1}}{2}$ 与对称 Hessian 矩阵 $S\coloneqq\nabla^2 H(\bar{z})=S^T$。对隐式中点方程两端关于 $z_n$ 求全微分得

$$
D\Phi_h - I = \frac{h}{2} J S\,(I + D\Phi_h)
  \;\Longrightarrow\;
  \Bigl(I - \frac{h}{2}JS\Bigr)D\Phi_h = I + \frac{h}{2}JS.
$$

记 $M \coloneqq \frac{h}{2}JS$，由 $J^T=-J$、$J^2=-I$ 与 $S^T=S$ 易验 $(JM)^T = (-\frac{h}{2}S)^T = -\frac{h}{2}S = JM$，即 $M^T J = -JM$。于是 $D\Phi_h = (I-M)^{-1}(I+M)$（Cayley 变换）满足

$$
\begin{aligned}
(D\Phi_h)^T J\, D\Phi_h
  &= (I+M^T)(I-M^T)^{-1} J (I-M)^{-1}(I+M) \\
  &= (I+M^T) J (I+M)^{-1}(I-M)^{-1}(I+M) \\
  &= (I+M^T) J (I-M)^{-1} = J(I-M)(I-M)^{-1} = J,
\end{aligned}
$$

其中利用了 $J(I+M)=(I-M^T)J$ 与可交换性 $(I+M)(I-M)=(I-M)(I+M)$，证毕。 $\blacksquare$

更一般地，任意 $s$ 级隐式 RK 方法保辛的代数充分条件是 $b_i a_{ij}+b_j a_{ji}=b_i b_j$（所有 Gauss–Legendre 配点 RK 方法均满足此条件；$s=1$ 时即隐式中点法）。那么，辛积分器既不精确守恒原能量 $H$，为何能在极长时间内杜绝能量漂移？答案在于后向误差分析中的**修正哈密顿量**。

> [!IMPORTANT] 定理 7.12（谐振子修正哈密顿量精确守恒与角动量守恒）
> 1. 对一维谐振子 $H(q,p)=\frac{1}{2}(p^2+\omega^2 q^2)$，当步长满足 $0 < \omega h < 2$ 时，速度 Verlet 格式 (7.7) 在忽略舍入误差下每一步都*精确守恒*正定二次**修正哈密顿量**：
>
> $$
> \widetilde{H}_h(q,p)
>     \coloneqq \frac{1}{2}p^2 + \frac{1}{2}\omega^2\Bigl(1 - \frac{\omega^2 h^2}{4}\Bigr)q^2. \tag{7.8}
> $$
>
>   因而轨道全局有界，且真实能量误差对一切 $n\ge 0$ 一致有界：$|H(q_n,p_n)-H(q_0,p_0)| = O(h^2)$，无长期单调漂移。
> 2. 对平面中心力场 $H(q,p)=\frac{1}{2}\|p\|_2^2 + U(\|q\|_2)$（如开普勒万有引力 $U(r)=-r^{-1}$），速度 Verlet 每步*精确守恒*离散**角动量** $L(q,p) \coloneqq q_1 p_2 - q_2 p_1$。

**证明.** (1) 令 $\theta \coloneqq \omega h\in(0,2)$，记 $a \coloneqq 1-\frac{\theta^2}{2}$ 与 $b \coloneqq 1-\frac{\theta^2}{4} > 0$。消去 (7.7) 中的半步动量 $p_{1/2}=p - \frac{h}{2}\omega^2 q$，得单步线性递推：

$$
q_+ = a q + h p, \qquad
  p_+ = -\omega^2 h b\, q + a p.
$$

计算新一步的 $p_+^2 + \omega^2 b\, q_+^2$：交叉项为 $2(-\omega^2 h a b + \omega^2 h a b)qp = 0$ 精确抵消。余项为

$$
p_+^2 + \omega^2 b\, q_+^2
  = (a^2 + \theta^2 b)\,p^2 + \omega^2 b\,(a^2 + \theta^2 b)\,q^2.
$$

核对括号系数：

$$
a^2 + \theta^2 b
  = \Bigl(1 - \frac{\theta^2}{2}\Bigr)^2 + \theta^2\Bigl(1 - \frac{\theta^2}{4}\Bigr)
  = 1 - \theta^2 + \frac{\theta^4}{4} + \theta^2 - \frac{\theta^4}{4} = 1.
$$

故 $\widetilde{H}_h(q_+,p_+) = \widetilde{H}_h(q,p)$ 恒成立。因 $b>0$，等能线为紧椭圆，故 $q_n^2 \le \frac{2\widetilde{H}_h(q_0,p_0)}{\omega^2 b}$ 对一切 $n$ 一致有界；而 $H(q,p) - \widetilde{H}_h(q,p) = \frac{\omega^4 h^2}{8}q^2$，立得 $|H(q_n,p_n)-H(q_0,p_0)| \le \frac{\omega^2 h^2}{4b}\widetilde{H}_h(q_0,p_0) = O(h^2)$。

(2) 对中心力势 $V(q)=U(\|q\|_2)$，梯度 $\nabla V(q) = \frac{U'(\|q\|_2)}{\|q\|_2} q$ 严格沿径向平行于 $q$。在 (7.7) 的三个子步中：势能踢步 $p\mapsto p + c\,q$ 对 $q\times p = q_1 p_2 - q_2 p_1$ 的增量为 $c\,(q\times q)=0$；动能漂移 $q\mapsto q + h p$ 的增量为 $h\,(p\times p)=0$。故每步严格保持 $L(q_{n+1},p_{n+1})=L(q_n,p_n)$。 $\blacksquare$

对于解析哈密顿系统，若固定步长 $h$ 足够小，数值轨道留在解析域的紧子集中，则解析的 $p$ 阶辛积分器通常可作后向误差分析。形式修正哈密顿量 $\widetilde{H}_h = H + h^p H_{p+1} + h^{p+1}H_{p+2} + \cdots$ 未必收敛。适当截断后，其时间 $h$ 流与数值单步映射的差可达 $O(e^{-c/h})$，故在 $T\le e^{c'/h}$（$0<c'<c$）内，真实能量误差仍为 $O(h^p)$。

#### 例 7.13（反例：RK4 在开普勒轨道上的长期能量与角动量漂移）

考察单位引力参数开普勒二体问题 $q'=p,\ p'=-q/\|q\|_2^3$，初值 $q_0=(1,0)^T,\ p_0=(0,1)^T$（精确解为单位圆轨道，周期 $2\pi$，能量 $E=-\frac{1}{2}$，角动量 $L=1$）。取每周期 $64$ 步模拟 $1000$ 圈（共 $64000$ 步）：

- **经典四阶 RK4**：其稳定函数在虚轴上的模长为 $|R_{\mathrm{RK4}}(iy)| = \sqrt{1 - y^6/72 + y^8/576} < 1$（小 $y$），说明在线性振子上存在微小耗散。对非线性开普勒问题直接数值积分千圈之后，尽管单圈误差极小，累积能量漂移仍线性攀升至 $8.04\times 10^{-4}$，角动量亦同步漂移 $8.0\times 10^{-4}$，轨道不可逆地向中心螺旋收缩；
- **二阶速度 Verlet**：复用上一步末端加速度后每步仅需 $1$ 次引力求值（RK4 需 $4$ 次），千圈全程最大能量偏差始终保持在 $1.14\times 10^{-5}$ 以内（末端为 $3.56\times 10^{-6}$），角动量守恒误差达到机器精度 $1.8\times 10^{-15}$。

> [!WARNING] 能量守恒不等于相位精确
> 辛积分器保能量不漂移，并不意味着长期轨迹坐标自动准确。以定理 7.12 的单位谐振子（$\omega=1$）为例，单步转移矩阵的迹为 $2a = 2-h^2$，故每步离散旋转角为 $\tilde{\theta} = \arccos(1 - h^2/2) = h + \frac{h^3}{24} + O(h^5)$，相对频率偏差为 $\frac{h^2}{24}$。经过时间 $T=Nh$ 后，累积**相位误差**达 $\Delta\theta \approx \frac{T h^2}{24}$——即便能量误差始终很小，经过足够长的时间，数值质点仍可能与真实质点完全反相。因此评估长期动力学必须同时监控能量、不变量与相位误差，且对高偏心率轨道须在近心点加密或采用辛自适应时间变换。

## 7.3 数值随机微分方程：强/弱收敛与均方稳定性

本节先针对标量状态与单一标准布朗运动驱动，考察自治 Itô 随机微分方程（SDE，见卷七第 3 章），多维推广与 Lévy 面积障碍则留待本节末注 7.18 展开：

$$
\mathrm{d} X_t = a(X_t)\,\mathrm{d} t + b(X_t)\,\mathrm{d} W_t,
  \qquad t\in[0,T],\quad X_0 = x_0, \tag{7.9}
$$

其中 $W_t$ 为标准布朗运动，在均匀网格 $t_n=nh$（$h=T/N$）上的独立高斯增量记为 $\Delta W_n \coloneqq W_{t_{n+1}}-W_{t_n}\sim\mathcal{N}(0,h)$。由于布朗样本路径几乎处处不可微且二次变差 $(\mathrm{d} W_t)^2 = \mathrm{d} t$，数值 SDE 同时区分逐路径的**强误差**与分布期望意义下的**弱误差**。

> [!NOTE] 定义 7.14（Euler–Maruyama、Milstein 格式与强/弱收敛阶）
> 沿同一条离散**布朗路径** $\{\Delta W_n\}_{n=0}^{N-1}$，定义两种核心显式格式：
>
> 1. **Euler–Maruyama 格式**（EM）：
>
> $$
> \widehat{X}_{n+1} = \widehat{X}_n + a(\widehat{X}_n)h + b(\widehat{X}_n)\Delta W_n. \tag{7.10}
> $$
> 2. **Milstein 格式**（假定扩散系数 $b\in C^1$）：
>
> $$
> \widehat{X}_{n+1} = \widehat{X}_n + a(\widehat{X}_n)h + b(\widehat{X}_n)\Delta W_n
>     + \frac{1}{2}b(\widehat{X}_n)b'(\widehat{X}_n)\bigl((\Delta W_n)^2 - h\bigr). \tag{7.11}
> $$
> 3. **强收敛阶与弱收敛阶**：若存在与 $h$ 无关的常数 $C>0$ 使终点 $T=Nh$ 处满足
>
> $$
> e_{\mathrm{strong}}(h) \coloneqq \Bigl(\mathbb{E}\bigl[|\widehat{X}_N - X_T|^2\bigr]\Bigr)^{1/2} \le C h^{\gamma_s},
> $$
>
>   称格式具有**强收敛阶** $\gamma_s$（此处 $\widehat{X}_N$ 与 $X_T$ 必须由同一条布朗路径驱动）；若对任意多项式增长的光滑测试函数 $\varphi\in C_P^{2(\gamma_w+1)}({\mathbb{R}})$ 均有
>
> $$
> e_{\mathrm{weak}}(h) \coloneqq \bigl|\mathbb{E}[\varphi(\widehat{X}_N)] - \mathbb{E}[\varphi(X_T)]\bigr| \le C_\varphi h^{\gamma_w},
> $$
>
>   称格式具有**弱收敛阶** $\gamma_w$。

Milstein 修正项中的系数 $\frac{1}{2}((\Delta W_n)^2-h)$ 来源于 Itô 二重随机积分。

> [!IMPORTANT] 引理 7.15（Itô 二重随机积分恒等式）
> 对标准布朗运动 $W_s$ 与任意区间 $[t, t+h]$，记 $\Delta W \coloneqq W_{t+h}-W_t$，则几乎必然成立
>
> $$
> \int_t^{t+h} (W_s - W_t)\,\mathrm{d} W_s = \frac{1}{2}\bigl((\Delta W)^2 - h\bigr). \tag{7.12}
> $$

**证明.** 对过程 $Y_s \coloneqq W_s - W_t$（$\mathrm{d} Y_s = \mathrm{d} W_s,\ (\mathrm{d} Y_s)^2 = \mathrm{d} s$）与光滑函数 $f(y)=\frac{1}{2}y^2$ 应用 Itô 公式（卷七第 3 章）：

$$
\mathrm{d}\Bigl(\frac{1}{2}(W_s-W_t)^2\Bigr)
  = f'(Y_s)\,\mathrm{d} W_s + \frac{1}{2}f''(Y_s)\,\mathrm{d} s
  = (W_s - W_t)\,\mathrm{d} W_s + \frac{1}{2}\,\mathrm{d} s.
$$

从 $s=t$ 积分至 $s=t+h$，左端为 $\frac{1}{2}(\Delta W)^2 - 0$，移项即得 (7.12)。 $\blacksquare$

借助该引理，可直接由 Itô–Taylor 展开读出 EM 与 Milstein 强/弱收敛阶的精确来源，并在几何布朗运动上给出无渐近含糊的闭式验证。

> [!IMPORTANT] 定理 7.16（Itô–Taylor 展开与 EM / Milstein 强弱收敛阶）
> 设一维单噪声 SDE (7.9) 的漂移与扩散系数 $a,b$ 光滑且满足全局 Lipschitz 与有界导数条件。
>
> 1. 在单步区间 $[t,t+h]$ 上，精确解满足 **Itô–Taylor 展开**：
>
> $$
> X_{t+h} = X_t + a(X_t)h + b(X_t)\Delta W
>     + \frac{1}{2}b(X_t)b'(X_t)\bigl((\Delta W)^2 - h\bigr) + R_{\mathrm{loc}}, \tag{7.13}
> $$
>
>   其中余项满足 $|\mathbb{E}[R_{\mathrm{loc}}\mid\mathcal{F}_t]|=O(h^2)$ 且 $\mathbb{E}[R_{\mathrm{loc}}^2\mid\mathcal{F}_t]=O(h^3)$。
> 2. **Euler–Maruyama** 丢弃了条件均值为零、条件方差为 $\tfrac12[b(X_t)b'(X_t)]^2h^2$ 的修正项 $\frac{1}{2}bb'((\Delta W)^2-h)$，故一般仅具全局**强收敛阶 $1/2$**（$O(h^{1/2})$），而全局**弱收敛阶为 $1$**（$O(h)$）。
> 3. **Milstein 格式**保留了该修正项，将局部均方误差压至 $O(h^3)$，从而将全局**强收敛阶提升至 $1$**（$O(h)$）；特别地，当扩散系数为加性常数（$b'(x)\equiv 0$）时，EM 与 Milstein 重合且自动达到强 $1$ 阶。

**证明.** (1) 由积分形式 $X_{t+h}=X_t+\int_t^{t+h} a(X_s)\,\mathrm{d} s + \int_t^{t+h} b(X_s)\,\mathrm{d} W_s$，对被积函数 $b(X_s)$ 应用 Itô 公式得

$$
b(X_s) = b(X_t) + \int_t^s \mathcal{L}_0 b(X_u)\,\mathrm{d} u + \int_t^s b'(X_u)b(X_u)\,\mathrm{d} W_u,
$$

其中 $\mathcal{L}_0 b \coloneqq a b' + \frac{1}{2}b^2 b''$。代入随机积分并将 $b'(X_u)b(X_u)$ 在 $u=t$ 处冻结为主项，结合引理 7.15 得

$$
\begin{aligned}
\int_t^{t+h} b(X_s)\,\mathrm{d} W_s
  &= b(X_t)\Delta W + b(X_t)b'(X_t)\int_t^{t+h}(W_s-W_t)\,\mathrm{d} W_s + R_1 \\
  &= b(X_t)\Delta W + \frac{1}{2}b(X_t)b'(X_t)\bigl((\Delta W)^2 - h\bigr) + R_1.
\end{aligned}
$$

利用 Itô 等距性，逐项核对 $R_{\mathrm{loc}}$ 中全部剩余多重积分（含 $\int\int\mathrm{d} s\,\mathrm{d} s$、$\int\int\mathrm{d} s\,\mathrm{d} W_s$、$\int\int\mathrm{d} W_s\,\mathrm{d} s$ 与三重 $\int\int\int\mathrm{d} W\mathrm{d} W\mathrm{d} W$）：带纯 $\mathrm{d} s$ 的二重积分为 $O(h^2)$，混合与三重 Itô 积分期望均为零且二阶矩为 $O(h^3)$，由此证得 (7.13)。

(2)–(3) 记单步局部截断误差为 $\xi_n$。由离散 Gronwall 不等式（结合全局 Lipschitz 条件）：若局部均值误差 $|\mathbb{E}[\xi_n\mid\mathcal{F}_{t_n}]|=O(h^{p_1})$ 且局部均方误差 $\mathbb{E}[\xi_n^2\mid\mathcal{F}_{t_n}]=O(h^{2p_2})$，则 $N=T/h$ 步鞅项按平方和累加贡献 $N\cdot O(h^{2p_2}) = O(h^{2p_2-1})$，漂移偏差按线性累加贡献 $(N\cdot O(h^{p_1}))^2 = O(h^{2p_1-2})$，从而全局均方根强误差为 $O(h^{\min(p_1-1,\, p_2-1/2)})$。对 EM，丢弃的 Milstein 项满足 $\mathbb{E}[(\Delta W)^2-h]=0$ 与 $\mathbb{E}[((\Delta W)^2-h)^2]=3h^2-2h^2+h^2=2h^2$，故 $p_1=2,\ p_2=1$，强阶为 $\min(1,\frac{1}{2})=\frac{1}{2}$；对弱误差，令 $u(t,x)=\mathbb{E}[\varphi(X_T^{t,x})]$ 为从 $(t,x)$ 出发的终值期望。将 $u(t+h,x+a(x)h+b(x)\Delta W)$ 作 Taylor 展开并取期望，利用高斯奇数阶矩为零、四阶矩为 $3h^2$，得到 $u(t,x)+h(\partial_t u+\mathcal{L}_0u)(t,x)+O(h^2)$。由 Kolmogorov 后向方程，一阶项为零。余项常数至多随 $x$ 多项式增长，由 EM 的有界矩估计和逐步望远镜求和得全局弱误差 $O(h)$。对 Milstein，保留二重积分后 $p_1=2,\ p_2=\frac{3}{2}$，故强阶跃升至 $\min(1,1)=1$。

为给出不依赖渐近常数的精确印证，考察纯乘性几何布朗运动 $\mathrm{d} X_t = X_t\,\mathrm{d} W_t$（$X_0=1, T=1, h=1/N$），其精确解为 $X_1 = \exp(W_1 - \frac{1}{2})$，精确二阶矩 $\mathbb{E}[X_1^2]=e$。记单步增量 $Z=\Delta W\sim\mathcal{N}(0,h)$、精确乘子 $D=e^{Z-h/2}$、EM 乘子 $E=1+Z$。直接计算得 $\mathbb{E}[E^2]=1+h$，且由高斯测度平移（$\mathbb{E}[g(Z)e^{Z-h/2}]=\mathbb{E}[g(Z+h)]$）得 $\mathbb{E}[DE] = \mathbb{E}[1+Z+h] = 1+h$。利用各步独立性立得精确闭式误差：

$$
\mathbb{E}\bigl[(X_1 - \widehat{X}_N^{\mathrm{EM}})^2\bigr]
  = \mathbb{E}[D^2]^N - 2\mathbb{E}[DE]^N + \mathbb{E}[E^2]^N
  = e - (1+h)^N.
$$

展开 $(1+h)^{1/h} = e(1-\frac{h}{2}+O(h^2))$ 即见：EM 的精确强误差首项为 $\sqrt{\frac{eh}{2}} = \Theta(h^{1/2})$，而针对 $\varphi(x)=x^2$ 的精确弱误差恰为 $e-(1+h)^N = \frac{eh}{2}+O(h^2) = \Theta(h)$。（Milstein 的强误差渐近首项 $\sqrt{e/6}\,h$ 见习题 7.5。） $\blacksquare$

正如刚性 ODE 需考察绝对稳定域，含乘性噪声的 SDE 必须考察离散二阶矩是否保持衰减。

> [!IMPORTANT] 命题 7.17（线性乘性 SDE 的均方稳定性）
> 考虑实常数线性测试 SDE $\mathrm{d} X_t = \lambda X_t\,\mathrm{d} t + \mu X_t\,\mathrm{d} W_t$（$X_0=1,\ \lambda,\mu\in{\mathbb{R}}$）。
>
> 1. 精确解二阶矩满足 $\mathbb{E}[X_t^2] = e^{(2\lambda+\mu^2)t}$，故连续系统均方渐近稳定当且仅当 $2\lambda + \mu^2 < 0$；
> 2. Euler–Maruyama 格式的二阶矩满足 $\mathbb{E}[\widehat{X}_{n+1}^2] = \bigl((1+\lambda h)^2 + \mu^2 h\bigr)\mathbb{E}[\widehat{X}_n^2]$，其在 $2\lambda+\mu^2<0$ 下均方渐近稳定当且仅当步长满足
>
> $$
> 0 < h < \frac{-(2\lambda + \mu^2)}{\lambda^2}. \tag{7.14}
> $$

**证明.** (1) 对 $f(x)=x^2$ 应用 Itô 公式得 $\mathrm{d}(X_t^2) = (2\lambda+\mu^2)X_t^2\,\mathrm{d} t + 2\mu X_t^2\,\mathrm{d} W_t$。取期望消去鞅项得 $\frac{\mathrm{d}}{\mathrm{d} t}\mathbb{E}[X_t^2] = (2\lambda+\mu^2)\mathbb{E}[X_t^2]$，解出 $\mathbb{E}[X_t^2]=e^{(2\lambda+\mu^2)t}$。

(2) 离散单步为 $\widehat{X}_{n+1} = (1+\lambda h + \mu\Delta W_n)\widehat{X}_n$。因 $\Delta W_n$ 独立于 $\widehat{X}_n$ 且 $\mathbb{E}[\Delta W_n]=0,\ \mathbb{E}[(\Delta W_n)^2]=h$，平方取期望得

$$
\mathbb{E}[\widehat{X}_{n+1}^2]
  = \mathbb{E}\bigl[(1+\lambda h+\mu\Delta W_n)^2\bigr]\,\mathbb{E}[\widehat{X}_n^2]
  = \bigl((1+\lambda h)^2 + \mu^2 h\bigr)\,\mathbb{E}[\widehat{X}_n^2].
$$

要求放大因子严格小于 $1$：$(1+\lambda h)^2 + \mu^2 h < 1 \iff h(\lambda^2 h + 2\lambda + \mu^2) < 0$。当 $2\lambda+\mu^2<0$（必然 $\lambda<0$）且 $h>0$ 时，该不等式等价于 (7.14)。 $\blacksquare$

可见乘性噪声 $\mu^2$ 直接压缩了原本属于确定性漂移的稳定步长上限 $2/|\lambda|$。

> **注 7.18（多维 Stratonovich SDE 与 Lévy 面积障碍）**：
考虑由 $m$ 维独立布朗运动 $W=(W^{(1)},\dots,W^{(m)})^T$ 驱动的 $d$ 维 Itô SDE：$\mathrm{d} X_t = a(X_t)\,\mathrm{d} t + \sum_{r=1}^m b_r(X_t)\,\mathrm{d} W_t^{(r)}$。取中点 Riemann 和得到的 **Stratonovich 随机微分方程**写作 $\mathrm{d} X_t = \tilde{a}(X_t)\,\mathrm{d} t + \sum_{r=1}^m b_r(X_t)\circ\mathrm{d} W_t^{(r)}$，其与 Itô 形式的等价漂移修正为 $\tilde{a}_i = a_i - \frac{1}{2}\sum_{r=1}^m\sum_{k=1}^d b_{k,r}\frac{\partial b_{i,r}}{\partial x_k}$。Stratonovich 微积分服从经典链式法则，因而在李群、球面与随机哈密顿系统等流形约束保结构积分（如随机中点法）中处于核心地位。

然而在多维强 $1$ 阶 Milstein 展开中，会出现非对角二重随机积分 $I_{r,s} \coloneqq \int_t^{t+h}(W_u^{(r)}-W_t^{(r)})\,\mathrm{d} W_u^{(s)}$（$r\neq s$），其可分解为对称部分与反对称的 **Lévy 面积**（Lévy area）$A_{r,s} \coloneqq \frac{1}{2}(I_{r,s}-I_{s,r})$：

$$
I_{r,s} = \frac{1}{2}\Delta W^{(r)}\Delta W^{(s)} + A_{r,s} \qquad (r\neq s).
$$

当且仅当扩散向量场满足**交换噪声条件**（commutativity condition）$[b_r, b_s] \coloneqq (Db_s)b_r - (Db_r)b_s \equiv 0$ 时，Lévy 面积项彼此抵消，仅用高斯增量 $\Delta W$ 即可达强 $1$ 阶；对一般非交换多维噪声，为达到强 $1$ 阶必须显式模拟条件于 $\Delta W$ 的 Lévy 面积（如借助布朗桥 Fourier 级数截断），这是多维强收敛 SDE 数值分析中的本质复杂度障碍。

> [!WARNING] 强误差的同路径耦合与弱误差的退化测试函数
> 实测数值 SDE 收敛阶极易踩入两个隐蔽误区：
>
> 1. **未耦合布朗路径**：强误差度量的是*同一条*样本路径上的终值偏差。若对粗步长 $h$ 与细步长 $h/2$ 分别独立抽样高斯随机数，混合项 $\mathbb{E}[X_T \widehat{X}_N]$ 会退化为 $\mathbb{E}[X_T]\mathbb{E}[\widehat{X}_N]$，强误差始终停留在 $O(1)$ 而无法随 $h\to 0$ 衰减。正确做法是先在最细网格生成独立增量，再逐层将相邻细增量求和合并为粗网格增量。
> 2. **线性测试函数掩盖弱误差**：对无漂移几何布朗运动 $\mathrm{d} X_t=X_t\,\mathrm{d} W_t$，精确解与 EM 数值解的一阶矩均恒等于初值 $X_0$，若仅以 $\varphi(x)=x$ 检验弱误差会得到恒为零的假象；必须选用非线性测试函数（如 $\varphi(x)=x^2$）或带非零漂移的方程，方能测出真实的弱收敛阶。

表 7.1 总结了本章三类核心数值积分器的适用场景与结构性质。




**表 7.1：刚性 ODE、哈密顿系统与数值 SDE 核心积分器性质对比**


| 积分格式 | 阶数与类型 | 关键结构性质 | 典型适用对象 |
| --- | --- | --- | --- |
| 隐式 Euler / Radau IIA | $1$ / $3$ 阶隐式 RK | A-稳定且 L-稳定；强阻尼瞬态 | 刚性 ODE 与指标 $1$ DAE |
| Störmer–Verlet | $2$ 阶显式分裂 | 保辛、时间对称、保中心力角动量 | 可分离哈密顿长期仿真 |
| 隐式中点法 | $2$ 阶隐式 RK | A-稳定（非 L）、一般哈密顿保辛 | 非可分离保守系统 |
| EM / Milstein | 强 $1/2,1$ / 弱 $1$ | 须同路径耦合检验；受均方稳定限 | 金融、滤波与 Langevin 采样 |

## 7.4 数值实验：刚性发散、开普勒辛守恒与 SDE 收敛阶实测

本节用纯 NumPy 编写三合一数值验证程序（固定随机种子 `71`），完整量化本章三大理论现象：

1. **刚性方程四种格式对比**：在例 7.7 的刚性问题 $y'=-1000(y-\cos t)-\sin t$ 上以 $h=0.05$（$z=-50$）对比显式 Euler、隐式 Euler、隐式中点法与两级 Radau IIA，实证显式发散、非 L-稳定振荡与 L-稳定高阶阻尼；
2. **开普勒二体问题千圈长期积分**：以每圈 $64$ 步推进 $1000$ 圈，对比经典 RK4 与辛速度 Verlet 的最大能量误差、末端能量漂移与角动量守恒精度；
3. **几何布朗运动强/弱收敛阶实测**：对 $\mathrm{d} X_t = 0.5 X_t\,\mathrm{d} t + 0.8 X_t\,\mathrm{d} W_t$（$X_0=1, T=1$）在 $25000$ 条耦合细网格布朗路径上合并增量，实测 EM 强阶 $1/2$、Milstein 强阶 $1$ 与 EM 弱阶 $1$ 的对数回归斜率。

### 刚性 ODE 稳定性、开普勒 RK4 vs Verlet 能量漂移与 GBM 强弱收敛阶

```python
import numpy as np

# 1. 刚性 ODE: y'=-1000(y-cos t)-sin t, y(0)=2, h=0.05
lam, h, T = -1000.0, 0.05, 1.0
steps = int(round(T / h))
y_ex = np.exp(lam * T) + np.cos(T)

ye = 2.0
for n in range(10):
    tn = n * h
    ye += h * (lam * (ye - np.cos(tn)) - np.sin(tn))

yi, ym, yr = 2.0, 2.0, 2.0
A_r = np.array([[5.0 / 12.0, -1.0 / 12.0], [0.75, 0.25]])
c_r = np.array([1.0 / 3.0, 1.0])
M_r = np.eye(2) - h * lam * A_r
for n in range(steps):
    t1, tm = (n + 1) * h, (n + 0.5) * h
    g1 = -lam * np.cos(t1) - np.sin(t1)
    gm = -lam * np.cos(tm) - np.sin(tm)
    yi = (yi + h * g1) / (1.0 - h * lam)
    ym = (ym * (1.0 + 0.5 * h * lam) + h * gm) / (
        1.0 - 0.5 * h * lam
    )
    ts = n * h + c_r * h
    gs = -lam * np.cos(ts) - np.sin(ts)
    rhs_r = yr * np.ones(2) + h * (A_r @ gs)
    yr = np.linalg.solve(M_r, rhs_r)[1]

print(f"Stiff h={h}: EE(10)={abs(ye):.2e}")
print(f"  IE={abs(yi - y_ex):.2e} Mid={abs(ym - y_ex):.2e} "
      f"Radau={abs(yr - y_ex):.2e}")
assert abs(ye) > 1e15 and abs(ym - y_ex) > 0.1
assert abs(yr - y_ex) < 1e-6

# 2. 开普勒二体问题 1000 圈: RK4 vs 辛速度 Verlet
def acc(q):
    r2 = q[0] * q[0] + q[1] * q[1]
    return -q / (r2 * np.sqrt(r2))

def run_kepler(meth, n_orb=1000, sp=64):
    dt = 2.0 * np.pi / sp
    q, p = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    max_e, a = 0.0, acc(q)
    for _ in range(n_orb * sp):
        if meth == "verlet":
            p = p + 0.5 * dt * a
            q = q + dt * p
            a = acc(q)
            p = p + 0.5 * dt * a
        else:
            k1q, k1p = p, acc(q)
            k2q = p + 0.5 * dt * k1p
            k2p = acc(q + 0.5 * dt * k1q)
            k3q = p + 0.5 * dt * k2p
            k3p = acc(q + 0.5 * dt * k2q)
            k4q, k4p = p + dt * k3p, acc(q + dt * k3q)
            q = q + (dt / 6.0) * (k1q + 2*k2q + 2*k3q + k4q)
            p = p + (dt / 6.0) * (k1p + 2*k2p + 2*k3p + k4p)
        e = abs(
            0.5 * np.dot(p, p) - 1.0 / np.linalg.norm(q) + 0.5
        )
        max_e = max(max_e, e)
    dL = abs((q[0] * p[1] - q[1] * p[0]) - 1.0)
    return max_e, e, dL

rk_m, rk_e, rk_L = run_kepler("rk4")
vv_m, vv_e, vv_L = run_kepler("verlet")
print(f"Kepler RK4: maxE={rk_m:.2e} endE={rk_e:.2e} "
      f"dL={rk_L:.1e}")
print(f"Kepler VV : maxE={vv_m:.2e} endE={vv_e:.2e} "
      f"dL={vv_L:.1e}")
assert rk_e > 50.0 * vv_m and vv_L < 1e-13

# 3. 几何布朗运动 EM vs Milstein 强/弱收敛斜率实测
rng = np.random.default_rng(71)
M_p, N_f, mu, sig = 25000, 512, 0.5, 0.8
dW_f = rng.normal(size=(M_p, N_f)) / np.sqrt(N_f)
X_ex = np.exp((mu - 0.5 * sig**2) + sig * dW_f.sum(axis=1))
Ns = (32, 64, 128, 256)
hs = [1.0 / n for n in Ns]
se_l, sm_l, we_l = [], [], []
for n in Ns:
    dt = 1.0 / n
    dW = dW_f.reshape(M_p, n, -1).sum(axis=2)
    X_em = np.prod(1.0 + mu * dt + sig * dW, axis=1)
    mil_step = (1.0 + mu * dt + sig * dW
                + 0.5 * sig**2 * (dW * dW - dt))
    X_mil = np.prod(mil_step, axis=1)
    se = float(np.sqrt(np.mean((X_em - X_ex) ** 2)))
    sm = float(np.sqrt(np.mean((X_mil - X_ex) ** 2)))
    we = float(abs(np.mean(X_em - X_ex)))
    se_l.append(se)
    sm_l.append(sm)
    we_l.append(we)
    print(f"GBM N={n:3d}: EMs={se:.2e} "
          f"Mils={sm:.2e} EMw={we:.2e}")

p_es = float(np.polyfit(np.log(hs), np.log(se_l), 1)[0])
p_ms = float(np.polyfit(np.log(hs), np.log(sm_l), 1)[0])
p_ew = float(np.polyfit(np.log(hs), np.log(we_l), 1)[0])
print(f"Slopes: EMs={p_es:.2f} "
      f"Mils={p_ms:.2f} EMw={p_ew:.2f}")
assert abs(p_es - 0.5) < 0.08 and abs(p_ms - 1.0) < 0.08
assert abs(p_ew - 1.0) < 0.12
```

**实际运行输出与解读**：

```text
Stiff h=0.05: EE(10)=7.98e+16
  IE=1.39e-05 Mid=2.02e-01 Radau=2.06e-07
Kepler RK4: maxE=8.04e-04 endE=8.04e-04 dL=8.0e-04
Kepler VV : maxE=1.14e-05 endE=3.56e-06 dL=1.8e-15
GBM N= 32: EMs=1.86e-01 Mils=4.46e-02 EMw=7.02e-03
GBM N= 64: EMs=1.29e-01 Mils=2.24e-02 EMw=3.93e-03
GBM N=128: EMs=9.21e-02 Mils=1.12e-02 EMw=2.02e-03
GBM N=256: EMs=6.57e-02 Mils=5.65e-03 EMw=1.04e-03
Slopes: EMs=0.50 Mils=0.99 EMw=0.92
```

实验结果从三个维度印证了本章理论：(1) 在刚性问题 $z=-50$ 下，显式 Euler $10$ 步发散至 $7.98\times 10^{16}$，仅 A-稳定而非 L-稳定的隐式中点法仍残留 $0.202$ 的大幅交替振荡，而 L-稳定的隐式 Euler 与两级 Radau IIA 分别以 $1.39\times 10^{-5}$ 与 $2.06\times 10^{-7}$ 的误差追踪慢流形；(2) 开普勒千圈仿真中，RK4 能量与角动量同步单调漂移至 $8.04\times 10^{-4}$（$\mathrm{maxE}=\mathrm{endE}$），而二阶辛 Verlet 仅凭四分之一引力求值量，将全程最大能量误差控制在 $1.14\times 10^{-5}$（末端为 $3.56\times 10^{-6}$）并将角动量守恒误差保持在机器精度 $1.8\times 10^{-15}$；(3) 几何布朗运动的同路径回归给出 EM 强收敛斜率 $0.50$、Milstein 强收敛斜率 $0.99$ 与 EM 弱收敛斜率 $0.92$，定量验证定理 7.16。

> [!NOTE] 多维视角与跨卷贯通：结构保持、随机采样与最优控制
> 时间离散格式的选择反映出动力系统的几何与概率结构，并直接支撑本卷后续的核心算法：
>
> 1. **微分几何与随机分析接口**：保辛条件 (7.6) 正是卷五第 8 章辛流形上拉回保 $2$-形式 $\Phi_h^*\omega = \omega$ 的坐标表达；而引理 7.15 的 Itô 二重积分直接脱胎于卷七第 3 章布朗运动二次变差理论。
> 2. **与偏微分方程接口**：第 8 章在将抛物型热扩散或对流扩散 PDE 半离散为高维刚性常微分方程组（线方法）时，A/L-稳定性直接决定隐式时间推进（如 Crank–Nicolson vs BDF/Radau）是否抑制高频空间振荡。
> 3. **与 MCMC 采样及扩散生成模型接口**：第 15 章的哈密顿蒙特卡洛（HMC）核心推进步骤正是定理 7.11 的蛙跳 Verlet 辛积分器（利用保体积与时间可逆性使 Metropolis 接受公式无需额外 Jacobian 因子，接受率仍取决于能量误差）；而无调整 Langevin 采样（LMC）与第 16 章得分扩散生成模型，本质上就是对 Langevin/逆时 SDE 执行 Euler–Maruyama 及其高阶指数/预测-校正离散。

## 本章习题

1. **7.1** **[基础]**  求显式 Euler 法求解刚性测试方程 $y'=-1000y$ 时使数值解严格衰减的步长范围；再分别计算显式 Euler、隐式 Euler、隐式中点法与两级 Radau IIA 在 $z=-50$ 处的稳定函数值 $R(-50)$，定量解释例 7.7 的行为差异。
2. **7.2** **[基础]**  验证梯形法 $y_{n+1}=y_n+\frac{h}{2}(f(t_n,y_n)+f(t_{n+1},y_{n+1}))$ 的稳定函数为 $R(z)=\frac{1+z/2}{1-z/2}$，直接证明其绝对稳定域恰好为整个闭左半平面 $\mathcal{S}={\mathbb{C}}^-$，且在虚轴上严格满足 $|R(i\omega)|=1$（无人工耗散）。
3. **7.3** **[进阶]**  考察单位谐振子 $q'=p,\ p'=-q$ 在稳定性临界步长 $h=2$ 处采用速度 Verlet 格式 (7.7) 的演化。写出单步 $2\times 2$ 转移矩阵及其 Jordan 标准型，推导第 $n$ 步的精确闭式解 $q_n=(-1)^n(q_0-2n p_0)$，并判断当 $p_0\neq 0$ 时解是否有界。
4. **7.4** **[进阶]**  对线性乘性 SDE $\mathrm{d} X_t = -2X_t\,\mathrm{d} t + X_t\,\mathrm{d} W_t$（$X_0=1$），求精确二阶矩 $\mathbb{E}[X_t^2]$ 的衰减率与 Euler–Maruyama 格式的均方稳定步长范围 $(0, h_{\max})$；与无噪声确定性方程 $y'=-2y$ 的显式 Euler 稳定上限 $h<1$ 对照，说明乘性噪声对稳定域的压缩效应。
5. **7.5** **[挑战]**  设 $\Delta W\sim\mathcal{N}(0,h)$，定义 Milstein 修正量 $I_{1,1}\coloneqq\frac{1}{2}((\Delta W)^2-h)$。(1) 精确计算 $\mathbb{E}[I_{1,1}]$ 与 $\mathbb{E}[I_{1,1}^2]$；(2) 对几何布朗运动 $\mathrm{d} X_t = X_t\,\mathrm{d} W_t$（$X_0=1,\ T=1,\ h=1/N$），仿照定理 7.16 的证明，推导 Milstein 格式的精确闭式均方强误差 $\mathbb{E}[(X_1-\widehat{X}_N^{\mathrm{Mil}})^2] = e - (1+h+\frac{1}{2}h^2)^N$，并由此求得渐近强误差首项 $\sqrt{e/6}\,h$。
6. **7.6** **[编程]**  编写自包含 Python 程序（固定随机种子）：(1) 用隐式 Euler 法求解指标 $1$ 半显式 DAE $y'=-z,\ z=y^2$（相容初值 $y_0=1, z_0=1$，精确解 $y(t)=\frac{1}{1+t}$），采用避免相消的求根分支 $y_+ = \frac{2y}{1+\sqrt{1+4hy}}$ 在 $h\in\{0.1, 0.05, 0.025\}$ 上验证 $O(h)$ 收敛阶与代数约束精确满足；(2) 对习题 7.4 的 SDE $\mathrm{d} X_t = -2X_t\,\mathrm{d} t + X_t\,\mathrm{d} W_t$ 在 $h=0.5$（稳定区内）与 $h=0.85$（越过均方边界 $0.75$）分别模拟 $40000$ 条路径推进 $8$ 步，将经验二阶矩与理论公式 $((1-2h)^2+h)^8$ 对照验证。
