# 第 14 章 最优控制、多臂老虎机与强化学习数学

> [!TIP] 面向未来的决策计价：从经典控制到不确定环境下的试错学习
> 设一台精密设备当前处于可运行状态：若今日继续超负荷运转，可立即获利 $3$ 单位随后报废停机；若立即停机检修，今日仅净获 $1$ 单位，但明日仍保持完好状态。设未来收益按**折扣因子** $\gamma\in[0,1)$ 折现。当 $\gamma=0.5$ 时，反复检修的无限期现值仅为 $1/(1-0.5)=2 < 3$，最优决策是立即变现；而当 $\gamma=0.9$ 时，反复检修的现值跃升至 $1/(1-0.9)=10 > 3$，短期让利换取状态延续反而占绝对优势。
>
> 这一简单权衡折射出序贯决策数学的三大核心维度，也是本章的逻辑主线：
>
> 1. **动力学已知的连续与离散最优控制**：用动态规划推导 Hamilton–Jacobi–Bellman（HJB）偏微分方程，沿最优轨线提炼 Pontryagin 极大值原理，并在 LQR 线性二次系统中得到闭式 Riccati 反馈律；
> 2. **无状态但环境未知的多臂老虎机**：面对探索与利用冲突，在随机环境中建立 UCB1 置信上界的对数与间隙无关遗憾界以及 Thompson 采样的贝叶斯遗憾界，在对抗环境中用重要性加权证明 EXP3 的 $O(\sqrt{KT\ln K})$ 遗憾界；
> 3. **状态转移与未知环境耦合的强化学习**：证明 Bellman 算子的 $\gamma$-压缩性与策略迭代单调收敛，推导无偏策略梯度定理，并以 Baird 死亡三角揭示离策略、自举与线性逼近联用时的发散机理。

## 14.1 确定性与随机最优控制：Pontryagin、HJB 与 LQR

当系统状态随时间连续或离散演化、且动力学方程与代价结构已知时，最优控制理论通过值函数与协态变量将无限维函数空间上的泛函极值转化为微分方程或递推方程。

> [!NOTE] 定义 14.1（连续时间随机最优控制问题与值函数）
> 在固定有限时域 $[0,T]$ 上，考虑受控随机微分方程（卷七第 3 章）
>
> $$
> \mathrm{d} X_s = b(s, X_s, u_s)\,\mathrm{d} s + \sigma(s, X_s, u_s)\,\mathrm{d} W_s,
>   \qquad X_t = x \in {\mathbb{R}}^n, \tag{14.1}
> $$
>
> 其中 $W_s$ 为 $m$ 维标准布朗运动，控制过程 $u_s\in U\subseteq{\mathbb{R}}^k$ 为容许适应过程。给定运行代价率 $\ell:[0,T]\times{\mathbb{R}}^n\times U\to{\mathbb{R}}$ 与**终端成本**（terminal cost）$g:{\mathbb{R}}^n\to{\mathbb{R}}$，定义从时刻 $t$、状态 $x$ 出发的总期望代价与**最优值函数**：
>
> $$
> J(t,x;u) \coloneqq \mathbb{E}_{t,x}\!\left[\int_t^T \ell(s,X_s,u_s)\,\mathrm{d} s + g(X_T)\right],
>   \quad
>   V(t,x) \coloneqq \inf_{u} J(t,x;u).
> $$
>
> 当扩散矩阵 $\sigma\equiv 0$ 时，(14.1) 退化为确定性常微分控制系统 $\dot{x}(s) = b(s,x(s),u(s))$。

Bellman 动态规划原理指出，最优轨迹的任意后半段对中间状态依然最优，即对任意 $h\in(0,T-t]$ 有

$$
V(t,x) = \inf_u \mathbb{E}_{t,x}\!\left[\int_t^{t+h} \ell(s,X_s,u_s)\,\mathrm{d} s + V(t+h, X_{t+h})\right].
$$

对光滑值函数沿 (14.1) 施行 Itô 展开并令 $h\to 0^+$，即得 HJB 方程；反之，若已知 HJB 方程的经典解，可通过下述验证定理直接确立全局最优性。

> [!IMPORTANT] 定理 14.2（HJB 验证定理与 Pontryagin 极大值原理）
> 记受控扩散生成元为 $\mathcal{L}^u \phi(t,x) \coloneqq b(t,x,u)^T \nabla_x \phi + \frac{1}{2}\operatorname{Tr}\!\bigl(\sigma\sigma^T \nabla^2_{xx}\phi\bigr)$。
>
> 1. **HJB 验证定理**：设 $v\in C^{1,2}([0,T]\times{\mathbb{R}}^n)$ 满足**Hamilton–Jacobi–Bellman（HJB）方程**
>
> $$
> -\partial_t v(t,x) = \inf_{u\in U}\bigl\{\ell(t,x,u) + \mathcal{L}^u v(t,x)\bigr\},
>     \qquad v(T,x) = g(x). \tag{14.2}
> $$
>
>   记 $\mathcal{K}$ 为使随机积分 $\int_t^\cdot \nabla_x v(s,X_s)^T \sigma(s,X_s,u_s)\,\mathrm{d} W_s$ 成为**真鞅**（例如在二次增长与平方可积条件下）的容许适应控制类，并在定义 $V$ 时对这类控制取下确界。则对一切 $u\in\mathcal{K}$ 均有 $v(t,x)\le J(t,x;u)$；若存在反馈律 $u^*(t,x)$ 逐点达到 (14.2) 右端下确界且闭环方程诱导唯一强解满足 $u^*\in\mathcal{K}$，则 $v = V$ 且 $u^*$ 在 $\mathcal{K}$ 中全局最优。
> 2. **Pontryagin 极大值原理**：在确定性情形（$\sigma\equiv 0$）下，定义 Hamilton 函数 $H(t,x,u,p) \coloneqq p^T b(t,x,u) - \ell(t,x,u)$。若 $b,\ell$ 对状态连续可微，且在最优轨迹 $x^*(t)$ 邻域内 $V\in C^2$，令**协态**（costate）为 $p(t) \coloneqq -\nabla_x V(t,x^*(t))$，则沿最优轨线满足正则方程与逐点极大值条件：
>
> $$
> \dot{p}(t) = -\nabla_x H\bigl(t,x^*(t),u^*(t),p(t)\bigr),
>     \qquad
>     p(T) = -\nabla g(x^*(T)), \tag{14.3}
> $$
>
>   且对几乎处处的 $t\in[0,T]$ 有 $u^*(t)\in\operatorname*{arg\,max}_{u\in U} H\bigl(t,x^*(t),u,p(t)\bigr)$。

**证明.** (1) 在真鞅容许控制类 $\mathcal{K}$ 下，对 $v(s,X_s)$ 施以 Itô 公式并结合 (14.2) 推出 $v(t,x)\le J(t,x;u)$ 及反馈律 $u^*$ 逐点取等的完整验证过程见卷七第 3 章的 HJB 光滑验证定理，此处径直调用，并将证明重心留给本定理新增的确定性 Pontryagin 极大值原理。

(2) 当 $\sigma\equiv 0$ 时，HJB 方程化为 $\partial_t V(t,x) + \inf_{u\in U}\{\ell(t,x,u) + b(t,x,u)^T \nabla_x V(t,x)\} = 0$。代入 $p = -\nabla_x V$，最小化 $\ell - p^T b$ 等价于最大化 $H(t,x,u,p) = p^T b - \ell$。沿最优轨线积分 HJB 不等式，由总成本等于初始最优值，非负余项必几乎处处为零。对这样的时刻固定 $u^*=u^*(t)$，记 $F(t,x) \coloneqq \partial_t V(t,x) + \ell(t,x,u^*) + b(t,x,u^*)^T \nabla_x V(t,x)$。由 $F(t,x)\ge 0$ 且在 $x=x^*(t)$ 处取最小值 $0$，其关于 $x$ 的梯度在 $x^*(t)$ 处必为零：

$$
\nabla_x \partial_t V + \nabla_x \ell + (\nabla_x b)^T \nabla_x V + (\nabla^2_{xx} V)\, b = 0,
$$

其中 $(\nabla_x b)_{ij} = \partial b_i/\partial x_j$。注意到沿最优轨线 $\frac{\mathrm{d}}{\mathrm{d} t}\nabla_x V(t,x^*(t)) = \partial_t \nabla_x V + (\nabla^2_{xx} V)\,b$，立得

$$
\dot{p}(t) = -\frac{\mathrm{d}}{\mathrm{d} t}\nabla_x V(t,x^*(t))
  = \nabla_x \ell + (\nabla_x b)^T \nabla_x V
  = -\nabla_x\bigl(p^T b - \ell\bigr)
  = -\nabla_x H,
$$

而终端条件 $V(T,x)=g(x)$ 直接给出 $p(T)=-\nabla g(x^*(T))$。 $\blacksquare$

即使 $V$ 不可微（如最优控制发生开关切换），Pontryagin 极大值原理借助针状变分仍作为必要条件成立，但它仅刻画平稳轨线而不能直接保证全局最优；相比之下，HJB 的非光滑情形则由卷三第 17 章的粘性解理论处理。在线性动力学与二次代价这一经典特例中，值函数精确保持二次型，HJB 方程闭合为矩阵微分或递推方程。

> [!IMPORTANT] 定理 14.3（离散与连续 LQR 与 Riccati 方程）
> 1. **离散有限时域 LQR**：考虑线性系统 $x_{t+1} = A x_t + B u_t$（$t=0,\dots,N-1$），二次代价为
>
> $$
> J_0(x_0; u) = \sum_{t=0}^{N-1}\bigl(x_t^T Q x_t + u_t^T R u_t\bigr) + x_N^T Q_f x_N,
> $$
>
>   其中 $Q, Q_f \succeq 0$ 对称半正定，$R \succ 0$ 对称正定。则每步最优值函数均为二次型 $V_t(x) = x^T P_t x$，其中对称半正定矩阵 $P_t$ 按终端 $P_N = Q_f$ 满足**离散时间 Riccati 递推**
>
> $$
> P_t = Q + A^T P_{t+1} A - A^T P_{t+1} B\bigl(R + B^T P_{t+1} B\bigr)^{-1} B^T P_{t+1} A, \tag{14.4}
> $$
>
>   唯一最优控制为线性状态反馈 $u_t^* = -K_t x_t$，增益矩阵 $K_t \coloneqq (R + B^T P_{t+1} B)^{-1} B^T P_{t+1} A$。若 $(A,B)$ 可镇定且 $(A, Q^{1/2})$ 可检测，则 $N\to\infty$ 时 $P_t$ 收敛至**离散代数 Riccati 方程（DARE）**的唯一半正定稳定解 $P_\infty$，且闭环矩阵 $A-BK_\infty$ 的谱半径严格小于 $1$。
> 2. **连续无限时域 LQR**：对 $\dot{x} = Ax + Bu$ 与代价 $\int_0^\infty (x^T Q x + u^T R u)\,\mathrm{d} t$，在可镇定与可检测条件下，最优反馈为 $u^* = -R^{-1} B^T P x$，其中 $P\succeq 0$ 为**连续代数 Riccati 方程（CARE）**
>
> $$
> A^T P + P A - P B R^{-1} B^T P + Q = 0 \tag{14.5}
> $$
>
>   的唯一稳定解，闭环矩阵 $A - B R^{-1} B^T P$ 的所有特征值实部严格为负。

**证明.** 对离散有限时域 LQR 按时间 $t = N, N-1, \dots, 0$ 作逆向数学归纳。当 $t=N$ 时，显然 $V_N(x) = x^T Q_f x = x^T P_N x$ 且 $P_N = Q_f \succeq 0$。假设 $V_{t+1}(x) = x^T P_{t+1} x$ 且 $P_{t+1}\succeq 0$，则由动态规划方程，

$$
\begin{aligned}
V_t(x)
  &= \min_{u\in{\mathbb{R}}^k}\Bigl\{x^T Q x + u^T R u + (Ax+Bu)^T P_{t+1}(Ax+Bu)\Bigr\} \\
  &= \min_{u\in{\mathbb{R}}^k}\Bigl\{x^T(Q + A^T P_{t+1} A)x + 2 u^T (B^T P_{t+1} A) x + u^T S_t u\Bigr\},
\end{aligned}
$$

其中 $S_t \coloneqq R + B^T P_{t+1} B$。因为 $R\succ 0$ 且 $P_{t+1}\succeq 0$，故 $S_t \succeq R \succ 0$ 严格正定可逆。关于 $u$ 配方（等价于令梯度 $2 S_t u + 2 B^T P_{t+1} A x = 0$），得唯一极小点

$$
u_t^* = -S_t^{-1} B^T P_{t+1} A x = -K_t x.
$$

代回目标函数立即得到 $V_t(x) = x^T P_t x$，其中 $P_t$ 恰由 (14.4) 给出。此外，由于 $u_t^*=-K_t x$ 满足 $x^T P_t x = x^T(Q + K_t^T R K_t)x + (Ax - BK_t x)^T P_{t+1}(Ax - BK_t x) \ge 0$ 对任意 $x$ 成立，故 $P_t$ 对称半正定，归纳完成。对连续情形，将 $V(x)=x^T P x$ 代入稳态 HJB 方程 $0 = \min_u\{x^T Q x + u^T R u + 2 x^T P (Ax+Bu)\}$，关于 $u$ 配方得 $u^* = -R^{-1}B^T P x$，整理对称部分即得 (14.5)，闭环 Lyapunov 方程 $(A-BK)^T P + P(A-BK) = -(Q + K^T R K)$ 结合可检测性保证所有闭环特征值实部为负。 $\blacksquare$

#### 例 14.4（倒立摆在直立平衡点附近的 LQR 镇定）

无量纲化倒立摆在直立平衡点 $\theta=0$ 附近的线性化方程为 $\ddot{\theta} = \theta + u$。取状态 $x=(\theta, \dot{\theta})^T$，则

$$
A = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix},
  \qquad
  B = \begin{pmatrix} 0 \\ 1 \end{pmatrix}.
$$

开环矩阵 $A$ 的特征值为 $\pm 1$，存在不稳定模态 $+1$；而可控性矩阵 $[B, AB] = \bigl(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\bigr)$ 满秩，故系统完全可控。取 $Q = I_2, R = 1$，设对称正定解 $P = \bigl(\begin{smallmatrix} p_{11} & p_{12} \\ p_{12} & p_{22} \end{smallmatrix}\bigr)$ 代入 CARE (14.5)：

$$
2p_{12} - p_{12}^2 + 1 = 0, \qquad
  p_{11} + p_{22} - p_{12}p_{22} = 0, \qquad
  2p_{12} - p_{22}^2 + 1 = 0.
$$

第二式和正定性给出 $p_{12}=1+p_{11}/p_{22}>1$，再由第一式得 $p_{12} = 1 + \sqrt{2}$；第三式给出 $p_{22} = \sqrt{2p_{12}+1} = \sqrt{3 + 2\sqrt{2}} = 1 + \sqrt{2}$；第二式给出 $p_{11} = (p_{12}-1)p_{22} = \sqrt{2}(1+\sqrt{2}) = 2 + \sqrt{2}$。因此最优反馈律为 $u^* = -(1+\sqrt{2})(\theta + \dot{\theta})$，闭环特征多项式为 $\lambda^2 + (1+\sqrt{2})\lambda + \sqrt{2} = 0$，两个特征值均为负实数（约 $-1.414$ 与 $-1.000$），成功镇定倒立摆。

> [!WARNING] 局部线性化与全局稳定性
> 线性化闭环特征值通常只保证局部稳定。对上例的非线性摆 $\ddot{\theta}=\sin\theta+u$，若角度取实数且控制不限幅，令 $k=1+\sqrt{2}$，采用反馈 $u=-k(\theta+\dot\theta)$。取 $E=\dot\theta^2/2+k\theta^2/2+\cos\theta-1$，由 $1-\cos\theta\le\theta^2/2$ 知 $E$ 正定且径向无界。沿轨线 $\dot E=-k\dot\theta^2$，而 $\dot\theta=0$ 中的不变轨线须满足 $\sin\theta=k\theta$，只有原点。由 LaSalle 不变性原理得到全局渐近稳定。执行器限幅或角度按模 $2\pi$ 处理时需另行分析。

### 14.1.1 经典线性系统、频域鲁棒控制与 Kalman–LQG 分离原理

在进入最优代价设计（如 LQR）之前，经典控制理论首先回答三个更根本的结构性问题：输入能否把状态驱动到任意目标（可控性）、输出能否反推全部内部状态（可观性），以及当物理模型存在未建模高频动态或有界扰动时闭环系统是否依然保持鲁棒稳定。

> [!IMPORTANT] 定理 14.5（Kalman 可控/可观秩判据、PBH 谱检验与极点配置）
> 考虑连续时间线性时不变（LTI）系统 $\dot{x} = A x + B u,\ y = C x$（$A\in{\mathbb{R}}^{n\times n},\ B\in{\mathbb{R}}^{n\times m},\ C\in{\mathbb{R}}^{p\times n}$），状态演化由第 2 章的矩阵指数 $e^{At}$ 给出：$x(T) = e^{AT}x(0) + \int_0^T e^{A(T-t)}B u(t)\,\mathrm{d} t$。定义**可控性矩阵**与**可观性矩阵**：
>
> $$
> \mathcal{C}(A, B) \coloneqq \begin{pmatrix} B & A B & \cdots & A^{n-1} B \end{pmatrix},
>   \qquad
>   \mathcal{O}(A, C) \coloneqq \begin{pmatrix} C \\ C A \\ \vdots \\ C A^{n-1} \end{pmatrix}.
> $$
>
>
> 1. **可控性等价刻画**：下列四个命题等价：(a) 对任意初态与终态均存在有限时间控制使其在 $[0,T]$ 内可达（完全可控）；(b) **Kalman 秩条件** $\operatorname{rank}\mathcal{C}(A,B) = n$；(c) 对任意 $T>0$，**可控性 Gram 矩阵** $W_c(T) \coloneqq \int_0^T e^{At} B B^T e^{A^T t}\,\mathrm{d} t \succ 0$（若 $A$ Hurwitz 稳定，则无限时域 Gram 矩阵 $W_c$ 恰为第 2 章 Lyapunov 方程 $A W_c + W_c A^T = -B B^T$ 的唯一正定解）；(d) **Popov–Belevitch–Hautus（PBH）谱判据**：对一切 $\lambda\in{\mathbb{C}}$ 均有 $\operatorname{rank}[\lambda I - A,\; B] = n$（等价于不存在非零左特征向量 $v^* A = \lambda v^*$ 使 $v^* B = 0$）。若 PBH 条件仅对一切不稳定模态 $\operatorname{Re}\lambda\ge 0$ 成立，称 $(A,B)$ **可镇定**（stabilizable）。
> 2. **可观性与对偶原理**：$(A,C)$ 完全可观（由 $y(t)$ 唯一重构 $x(0)$）当且仅当 $\operatorname{rank}\mathcal{O}(A,C) = n$，当且仅当对一切 $\lambda\in{\mathbb{C}}$ 有 $\operatorname{rank}\binom{\lambda I - A}{C} = n$，精确对偶于 $(A^T, C^T)$ 可控（仅对 $\operatorname{Re}\lambda\ge 0$ 成立称为**可检测**，detectable）。
> 3. **极点配置定理**（pole placement）：$(A,B)$ 完全可控当且仅当对任意共轭成对的 $n$ 个目标复特征值 $\{\mu_1,\dots,\mu_n\}$，均存在实状态反馈增益矩阵 $K\in{\mathbb{R}}^{m\times n}$ 使得闭环矩阵满足 $\Lambda(A - B K) = \{\mu_1,\dots,\mu_n\}$。

**证明.** 仅证 (1) 中核心等价链（(2) 由转置对偶立得；(3) 在单输入情形经可控规范形与 Ackermann 公式直接构造）。首先由 Cayley–Hamilton 定理，$A^k$（$k\ge n$）及矩阵指数 $e^{At} = \sum_{k=0}^{n-1}\alpha_k(t) A^k$ 均为 $I,A,\dots,A^{n-1}$ 的线性组合。若存在非零向量 $v\in{\mathbb{R}}^n$ 使 $v^T W_c(T) v = \int_0^T \|B^T e^{A^T t} v\|_2^2\,\mathrm{d} t = 0$，则 $v^T e^{At} B \equiv 0$；在 $t=0$ 处连续求导 $0,1,\dots,n-1$ 次得 $v^T A^k B = 0$，即 $v^T \mathcal{C}(A,B) = 0$，反之亦然，故 $W_c(T)\succ 0 \iff \operatorname{rank}\mathcal{C}(A,B)=n$。当 $W_c(T)\succ 0$ 时，显式控制 $u(t) = B^T e^{A^T(T-t)} W_c(T)^{-1}\bigl(x_T - e^{AT}x_0\bigr)$ 精确驱动系统到达 $x_T$。反之，若 $v^T W_c(T)v=0$ 且 $v\ne0$，则从零初态出发的所有可达点均与 $v$ 正交，故不完全可控。

再证 Kalman $\iff$ PBH：若 PBH 失效，存在非零左特征向量 $v^*\in{\mathbb{C}}^n$ 使 $v^* A = \lambda v^*$ 且 $v^* B = 0$，则 $v^* A^k B = \lambda^k v^* B = 0$ 对一切 $k$ 成立，故 $v^* \mathcal{C}(A,B) = 0$，秩小于 $n$。反之，若 $\operatorname{rank}\mathcal{C}(A,B)<n$，则可控子空间 $\mathcal{R} \coloneqq \operatorname{range}\mathcal{C}(A,B)$ 是 $A$-不变真子空间；因而 $\mathcal{R}^\perp\neq\{0\}$ 是 $A^T$-不变非零子空间，必包含 $A^T$ 的至少一个复特征向量 $v$（满足 $v^* A = \lambda v^*$），且因 $\operatorname{range}(B)\subseteq\mathcal{R}$ 必有 $v^* B = 0$，从而 PBH 失效。 $\blacksquare$

除状态空间视角外，频域传递函数为闭环稳定性裕度与抗模型不确定性的**鲁棒控制**（robust control）提供了最直接的定量框架，并与第 11 章的半定规划线性矩阵不等式（LMI）无缝衔接。

> [!IMPORTANT] 定理 14.6（Nyquist 稳定判据、$H_2/H_\infty$ 范数、小增益定理与有界实引理）
> 对 LTI 系统 $\dot{x} = Ax + Bw,\ y = Cx + Dw$，定义其**传递函数矩阵** $G(s) \coloneqq C(sI - A)^{-1} B + D$；若 $A$ 为 Hurwitz 稳定阵，记 $G\in\mathcal{RH}_\infty$。
>
> 1. **Bode 图与 Nyquist 稳定性判据**：对单输入单输出（SISO）单位负反馈闭环 $T(s) = \frac{L(s)}{1 + L(s)}$（假设闭环良定且无隐藏的不稳定模态，开环为真有理传递函数 $L(s)$， 在虚轴无极点、在开右半复平面有 $P$ 个极点），频率响应 $L(\mathrm{i}\omega)$ 的幅频与相频对数曲线称为 **Bode 图**（刻画增益裕度与相位裕度）。由复分析幅角原理（卷三第 7 章），闭环系统内部稳定当且仅当沿 $\omega\in(-\infty,\infty)$ 绘制的 **Nyquist 曲线** $L(\mathrm{i}\omega)$ 不经过临界点 $-1+\mathrm{i}0$，且按顺时针方向环绕 $-1+\mathrm{i}0$ 的圈数 $N$ 精确等于 $-P$（特别地，当开环稳定 $P=0$ 时，闭环稳定当且仅当 Nyquist 曲线不包围 $-1$）。
> 2. **$H_2$ 与 $H_\infty$ 系统范数**：对 $G\in\mathcal{RH}_\infty$，定义
>
> $$
> \|G\|_{H_2} \coloneqq \left(\frac{1}{2\pi}\int_{-\infty}^{\infty}\operatorname{Tr}\bigl(G(\mathrm{i}\omega)^* G(\mathrm{i}\omega)\bigr)\,\mathrm{d}\omega\right)^{1/2}
>     = \sqrt{\operatorname{Tr}(B^T P_o B)}\quad (D=0),
> $$
>
>   （$P_o$ 为 Lyapunov 方程 $A^T P_o + P_o A = -C^T C$ 之解，刻画白噪声输入下的稳态输出方差），以及最坏情形能量增益 **$H_\infty$ 范数**：
>
> $$
> \|G\|_{H_\infty}
>     \coloneqq \sup_{\omega\in{\mathbb{R}}} \sigma_{\max}\bigl(G(\mathrm{i}\omega)\bigr)
>     = \sup_{w\in L^2([0,\infty))\setminus\{0\}} \frac{\|G w\|_{L^2}}{\|w\|_{L^2}}.
> $$
> 3. **小增益定理（Small-Gain Theorem）**：设 $G, \Delta \in \mathcal{RH}_\infty$ 构成反馈互联 $e_1 = u_1 + \Delta e_2,\ e_2 = u_2 + G e_1$。若满足 $\|G\|_{H_\infty}\|\Delta\|_{H_\infty} < 1$，则闭环反馈系统对一切满足 $\|\Delta\|_{H_\infty} < 1/\|G\|_{H_\infty}$ 的扰动均保持 $L^2$ 鲁棒稳定。
> 4. **有界实引理（Bounded-Real Lemma LMI）**：对最小实现 $(A,B,C,D)$ 与给定增益界 $\gamma>0$，$A$ 为 Hurwitz 稳定阵且 $\|G\|_{H_\infty} < \gamma$，当且仅当存在对称正定矩阵 $P \succ 0$ 满足如下线性矩阵不等式（可用第 11 章 SDP 求解器直接求解）：
>
> $$
> \begin{pmatrix}
>       A^T P + P A + C^T C & P B + C^T D \\
>       B^T P + D^T C & D^T D - \gamma^2 I
>     \end{pmatrix} \prec 0. \tag{14.6}
> $$

**证明.** 仅证 (3) 与 (4) 的充分性（(1) 直接对特征函数 $1+L(s)$ 沿右半平面半圆围道应用幅角原理 $Z - P = N$ 令不稳定零点数 $Z=0$ 即得；(2) 的 $H_2$ 表达由 Plancherel 定理化为 $\int_0^\infty \operatorname{Tr}(B^T e^{A^T t}C^T C e^{At}B)\,\mathrm{d} t = \operatorname{Tr}(B^T P_o B)$）。

对 (3)，在 $L^2$ 空间中反馈方程消去 $e_2$ 得 $(I - \Delta G)e_1 = u_1 + \Delta u_2$。由于算子范数 $\|\Delta G\|_{L^2\to L^2} \le \|\Delta\|_{H_\infty}\|G\|_{H_\infty} < 1$，Neumann 级数保证 $(I-\Delta G)^{-1}$ 有界存在且 $\|e_1\|_{L^2} \le (1-\|\Delta\|_{H_\infty}\|G\|_{H_\infty})^{-1}(\|u_1\|_{L^2}+\|\Delta\|_{H_\infty}\|u_2\|_{L^2})$，故闭环增益有界稳定。

对 (4)（充分性），设存在 $P\succ 0$ 满足 (14.6)，则存在 $\varepsilon>0$ 使该分块矩阵 $\preceq -\varepsilon I$。首先左上角块满足 $A^T P + P A \preceq -C^T C - \varepsilon I \prec 0$，由 Lyapunov 稳定性知 $A$ 必为 Hurwitz 稳定阵。其次沿零初值（$x(0)=0$）轨迹对二次储能函数 $V(x) \coloneqq x^T P x$ 求导，展开直接核对得

$$
\begin{aligned}
&\frac{\mathrm{d}}{\mathrm{d} t}(x^T P x) + \|y\|_2^2 - \gamma^2 \|w\|_2^2 \\
  &\quad = \begin{pmatrix} x \\ w \end{pmatrix}^T
    \begin{pmatrix}
      A^T P + P A + C^T C & P B + C^T D \\
      B^T P + D^T C & D^T D - \gamma^2 I
    \end{pmatrix}
    \begin{pmatrix} x \\ w \end{pmatrix} \\
  &\quad \le -\varepsilon\bigl(\|x\|_2^2 + \|w\|_2^2\bigr).
\end{aligned}
$$

从 $t=0$ 积分至 $\infty$（利用 $x(0)=0$ 及 $x(\infty)=0$ 对所有 $w\in L^2$ 成立），立得 $\|y\|_{L^2}^2 \le (\gamma^2 - \varepsilon)\|w\|_{L^2}^2$，故 $\|G\|_{H_\infty} \le \sqrt{\gamma^2 - \varepsilon} < \gamma$。 $\blacksquare$

当系统存在过程噪声与部分含噪测量（无法直接观测完整状态 $x_t$）时，需要把状态估计器与反馈控制器联合起来；在线性高斯二次设定下，这两项任务呈现出高度简洁的精确解耦结构。

> [!IMPORTANT] 定理 14.7（离散线性卡尔曼滤波、EKF/UKF 与 LQG 分离原理）
> 考虑离散线性高斯随机控制系统
>
> $$
> x_{t+1} = A x_t + B u_t + w_t, \qquad y_t = C x_t + v_t,
> $$
>
> 其中 $x_0\sim\mathcal{N}(\mu_0,\Sigma_0)$、过程噪声 $w_t\sim\mathcal{N}(0,W)$ 与测量噪声 $v_t\sim\mathcal{N}(0,V)$（$V\succ 0$）在各时刻彼此独立，$u_t$ 只依赖已获得的观测与控制历史，记观测与控制历史 $\mathcal{Y}_t \coloneqq \{y_0,\dots,y_t, u_0,\dots,u_{t-1}\}$。
>
> 1. **离散线性卡尔曼滤波**（Kalman filter）：条件后验分布精确保持高斯 $x_t\mid\mathcal{Y}_t \sim \mathcal{N}(\widehat{x}_{t|t}, \Sigma_{t|t})$，按“预测–更新”两步递推：
>
> $$
> \begin{aligned}
> \text{预测：}\quad & \widehat{x}_{t|t-1} = A\widehat{x}_{t-1|t-1} + B u_{t-1}, \\
>     & \Sigma_{t|t-1} = A\Sigma_{t-1|t-1}A^T + W, \\
>     \text{更新：}\quad & L_t = \Sigma_{t|t-1} C^T(C\Sigma_{t|t-1}C^T + V)^{-1}, \\
>     & \widehat{x}_{t|t} = \widehat{x}_{t|t-1} + L_t(y_t - C\widehat{x}_{t|t-1}),
> \end{aligned}
> $$
>
>   后验协方差更新为 $\Sigma_{t|t} = (I - L_t C)\Sigma_{t|t-1}$（可写为对偶 DARE，当 $(A,C)$ 可检测且 $(A,W^{1/2})$ 可镇定时收敛至稳态增益 $L_\infty$）。对非线性系统 $x_{t+1}=f(x_t,u_t)+w_t,\ y_t=h(x_t)+v_t$：**扩展卡尔曼滤波（EKF）**用一阶 Jacobian 局部线性化近似协方差传播；**无迹卡尔曼滤波（UKF）**则借助 $2n+1$ 个确定性 Sigma 点直接穿过非线性映射以二阶精度逼近均值与协方差，并与第 10 章高维集合卡尔曼滤波（EnKF）自然衔接。
> 2. **LQG 分离原理**（Linear–Quadratic–Gaussian separation principle）：在仅依 $\mathcal{Y}_t$ 决策的输出反馈下，极小化有限时域期望二次代价 $\mathbb{E}\bigl[\sum_{t=0}^{N-1}(x_t^T Q x_t + u_t^T R u_t) + x_N^T Q_f x_N\bigr]$ 的唯一最优控制律满足**确定性等价**：
>
> $$
> u_t^* = -K_t\,\widehat{x}_{t|t}, \tag{14.7}
> $$
>
>   其中 $K_t$ 恰为定理 14.3 的确定性 LQR 反馈增益（完全不依赖噪声协方差 $W,V$），而 $\widehat{x}_{t|t}$ 恰为卡尔曼最优状态估计（完全不依赖代价矩阵 $Q,R$）。另考虑用上一步信息形成预测值 $\widehat{x}_t=\widehat{x}_{t|t-1}$ 的反馈结构。在稳态预测观测器 $\widehat{x}_{t+1} = A\widehat{x}_t + B u_t + L(y_t - C\widehat{x}_t)$ （稳态 Kalman 预测增益为 $L=A L_\infty$）与反馈 $u_t = -K\widehat{x}_t$ 下，联合状态与估计误差 $e_t \coloneqq x_t - \widehat{x}_t$ 满足分块上三角闭环动力学
>
> $$
> \begin{pmatrix} x_{t+1} \\ e_{t+1} \end{pmatrix}
>     = \begin{pmatrix} A - B K & B K \\ 0 & A - L C \end{pmatrix}
>       \begin{pmatrix} x_t \\ e_t \end{pmatrix}
>       + \begin{pmatrix} w_t \\ w_t - L v_t \end{pmatrix}, \tag{14.8}
> $$
>
>   故闭环特征值精确分解为控制器极点与观测器极点之并：$\Lambda_{\mathrm{cl}} = \Lambda(A - B K)\cup\Lambda(A - L C)$。

**证明.** 卡尔曼更新步即第 10 章定理 10.11 的条件高斯公式。现证分离原理 (14.7) 与 (14.8)：首先将 $u_t = -K(x_t - e_t)$ 代入 $x_{t+1}$ 与 $e_{t+1} = x_{t+1} - \widehat{x}_{t+1}$：

$$
\begin{aligned}
x_{t+1} &= A x_t - B K(x_t - e_t) + w_t = (A - B K)x_t + B K e_t + w_t, \\
  e_{t+1} &= (A x_t + B u_t + w_t) - \bigl(A\widehat{x}_t + B u_t + L(C x_t + v_t - C\widehat{x}_t)\bigr) \\
          &= (A - L C)e_t + w_t - L v_t,
\end{aligned}
$$

即得 (14.8)，其分块上三角结构立推特征值分离。对动态规划最优性，逆向归纳证 $V_t(\mathcal{Y}_t) = \mathbb{E}[x_t^T P_t x_t\mid\mathcal{Y}_t] + c_t$，其中 $P_t$ 满足确定性 Riccati 递推 (14.4)，$c_t$ 与控制序列无关。核心在于估计误差 $e_t = x_t - \widehat{x}_{t|t}$ 零均值且条件正交于 $\mathcal{Y}_t$，且协方差 $\Sigma_{t|t} = \operatorname{Cov}(e_t\mid\mathcal{Y}_t)$ 仅由 $(A,C,W,V,\Sigma_0)$ 递推决定而*独立于控制 $u_t$*（无对偶控制效应）。因此 Bellman 方程中关于 $u_t$ 的二次期望展开为

$$
\mathbb{E}\bigl[x_t^T Q x_t + u_t^T R u_t + (Ax_t+Bu_t+w_t)^T P_{t+1}(Ax_t+Bu_t+w_t)\mid\mathcal{Y}_t\bigr]
$$

按 $x_t = \widehat{x}_{t|t} + e_t$ 拆解后，含 $u_t$ 的项仅取决于 $\widehat{x}_{t|t}$：$u_t^T(R+B^T P_{t+1} B)u_t + 2 u_t^T B^T P_{t+1} A\widehat{x}_{t|t}$，其余含 $\Sigma_{t|t}$ 与 $W$ 的迹项完全独立于 $u_t$，配方即得唯一最优解 $u_t^* = -K_t\widehat{x}_{t|t}$。 $\blacksquare$

> **注 14.8（模型预测控制（MPC）的递归可行性与终端稳定保证）**：
对于带显式状态与输入约束（$x_k\in\mathcal{X},\ u_k\in\mathcal{U}$）的非线性或受限线性系统，**模型预测控制（MPC）**在每个采样时刻 $t$ 基于当前状态 $x_t$ 在线求解有限时域 $N$ 步受限最优控制问题（第 11–13 章的 QP/NLP），仅执行首步控制 $u_t^* = u_{0|t}^*$，并在下一时刻滚动重算。为避免有限预测视野引发闭环失稳，标准稳定性设计引入**终端不变集** $\mathcal{X}_f\subseteq\mathcal{X}$、局部镇定律 $\kappa_f(x)$ 与**终端代价** $V_f(x)$（如 LQR 二次型 $x^T P x$），约束预测终点 $x_{N|t}\in\mathcal{X}_f$，要求终端控制可行、保持该集合不变且在 $\mathcal{X}_f$ 上满足控制 Lyapunov 下降条件 $V_f(f(x,\kappa_f(x))) - V_f(x) \le -\ell(x,\kappa_f(x))$。将 $t$ 时刻最优序列尾部补接 $\kappa_f(x_{N|t}^*)$ 构成 $t+1$ 时刻的可行候选解，既保证了**递归可行性**，又直接导出最优代价函数的严格 Lyapunov 递减 $J_N^*(x_{t+1}) \le J_N^*(x_t) - \ell(x_t, u_t^*)$，若阶段代价以状态的正定函数为下界、$J_N^*$ 在原点连续且正定，并且模型准确、初始问题可行，即可推出相应可行域内原点的渐近稳定。

## 14.2 多臂老虎机：UCB、Thompson 采样与对抗 EXP3

当决策者不知道各动作的收益分布、且每轮仅能观测*所选动作*的标量回报（称为**老虎机反馈**，bandit feedback）时，系统退化为无状态但信息不完全的在线学习问题，核心矛盾变为探索与利用的精确量化。

> [!NOTE] 定义 14.9（随机与对抗多臂老虎机及遗憾分解）
> 设有 $K\ge 2$ 条臂、总时域 $T\ge K$。在每轮 $t=1,\dots,T$，算法根据历史 $\mathcal{F}_{t-1}$ 选择臂 $A_t\in\{1,\dots,K\}$。
>
> 1. **随机老虎机**：臂 $i$ 的回报独立同分布于支集在 $[0,1]$ 的未知分布 $\nu_i$，均值 $\mu_i$，记最优均值 $\mu^* \coloneqq \max_i \mu_i$ 与次优间隙 $\Delta_i \coloneqq \mu^* - \mu_i$。定义 $N_i(t) \coloneqq \sum_{s=1}^t \mathbf{1}_{\{A_s=i\}}$，则**期望遗憾**满足精确分解恒等式
>
> $$
> \operatorname{Regret}_T \coloneqq T\mu^* - \mathbb{E}\!\left[\sum_{t=1}^T X_t\right]
>     = \sum_{i=1}^K \Delta_i\,\mathbb{E}[N_i(T)]. \tag{14.9}
> $$
> 2. **盲对抗老虎机**：对手在博弈开始前预先固定全部损失矩阵 $(\ell_{t,i})_{t\le T, i\le K} \in [0,1]^{T\times K}$，算法每轮观测所选臂损失 $\ell_{t,A_t}$，期望遗憾定义为与事后最优单臂之差：
>
> $$
> \operatorname{Regret}_T^{\mathrm{adv}}
>     \coloneqq \mathbb{E}\!\left[\sum_{t=1}^T \ell_{t,A_t}\right] - \min_{1\le i\le K}\sum_{t=1}^T \ell_{t,i}.
> $$

随机环境中，面对不确定性保持乐观（optimism in the face of uncertainty）引导我们构造**置信上界**算法 `UCB1`：前 $K$ 轮各拉每臂一次；对 $t = K+1,\dots,T$，记 $\widehat{\mu}_i(t-1)$ 为臂 $i$ 截至第 $t-1$ 轮的经验均值，选择使置信上界最大的臂

$$
A_t \in \operatorname*{arg\,max}_{1\le i\le K}\left\{\widehat{\mu}_i(t-1) + \sqrt{\frac{2\ln t}{N_i(t-1)}}\right\}. \tag{14.10}
$$

下面的定理完整证明 `UCB1` 同时拥有对数阶实例依赖界与 $\widetilde{O}(\sqrt{KT})$ 极小极大界。

> [!IMPORTANT] 定理 14.10（UCB1 的实例依赖与极小极大遗憾界）
> 对任意回报取值于 $[0,1]$ 的 $K$ 臂随机老虎机与任意 $T\ge K$，规则 (14.10) 满足：
>
> 1. **实例依赖遗憾界**：对每条次优臂 $i$（$\Delta_i > 0$）有 $\mathbb{E}[N_i(T)] \le \frac{8\ln T}{\Delta_i^2} + 2$，从而
>
> $$
> \operatorname{Regret}_T \le \sum_{i:\Delta_i>0}\left(\frac{8\ln T}{\Delta_i} + 2\Delta_i\right).
> $$
> 2. **极小极大（间隙无关）遗憾界**：对所有实例一致成立
>
> $$
> \operatorname{Regret}_T \le 4\sqrt{2 K T \ln T} + 2K.
> $$

**证明.** (1) 不妨设臂 $1$ 最优（$\mu_1=\mu^*$），固定任意次优臂 $i$（$\Delta_i>0$），并令 $\widehat{\mu}_{j,s}$ 表示臂 $j$ 前 $s$ 次独立观测的样本均值。取整数阈值 $m \coloneqq \bigl\lceil \frac{8\ln T}{\Delta_i^2}\bigr\rceil \ge 1$。因为初始化阶段臂 $i$ 已被拉动 $1$ 次，在后续所有轮次中至多有 $m-1$ 次拉动发生在 $N_i(t-1) < m$ 时，故有确定性不等式

$$
N_i(T) \le m + \sum_{t=K+1}^T \mathbf{1}_{\{A_t = i,\; N_i(t-1)\ge m\}}.
$$

当事件 $\{A_t = i,\; N_i(t-1)\ge m\}$ 发生时，记 $s_1 = N_1(t-1)\in\{1,\dots,t-1\}$，$s = N_i(t-1)\in\{m,\dots,t-1\}$，由 (14.10) 必有

$$
\widehat{\mu}_{i,s} + \sqrt{\frac{2\ln t}{s}}
  \ge \widehat{\mu}_{1,s_1} + \sqrt{\frac{2\ln t}{s_1}}.
$$

该不等式成立蕴含如下三事件至少其一发生：

$$
E_1:\ \widehat{\mu}_{1,s_1} + \sqrt{\frac{2\ln t}{s_1}} \le \mu_1,\qquad
  E_2:\ \widehat{\mu}_{i,s} - \sqrt{\frac{2\ln t}{s}} \ge \mu_i,
$$

以及 $E_3:\ \mu_1 - \mu_i < 2\sqrt{\frac{2\ln t}{s}}$（否则三者皆假直接推出 $\widehat{\mu}_{i,s}+\sqrt{\frac{2\ln t}{s}} < \mu_i + 2\sqrt{\frac{2\ln t}{s}} \le \mu_1 < \widehat{\mu}_{1,s_1}+\sqrt{\frac{2\ln t}{s_1}}$，矛盾）。然而因 $s \ge m \ge \frac{8\ln T}{\Delta_i^2} \ge \frac{8\ln t}{\Delta_i^2}$，有 $2\sqrt{\frac{2\ln t}{s}} \le \Delta_i = \mu_1-\mu_i$，故事件 $E_3$ 恒为空集。

对 $s_1\in\{1,\dots,t-1\}$ 与 $s\in\{m,\dots,t-1\}$ 取并界，并对取值于 $[0,1]$ 的独立同分布样本应用 Hoeffding 不等式（卷七第 4 章将给出完整证明：$\mathbb{P}(\widehat{\mu}_{j,r}-\mu_j\ge \varepsilon)\le e^{-2r\varepsilon^2}$），得

$$
\begin{aligned}
\mathbb{P}\bigl(A_t = i,\; N_i(t-1)\ge m\bigr)
  &\le \sum_{s_1=1}^{t-1} e^{-2 s_1 \cdot \frac{2\ln t}{s_1}}
     + \sum_{s=m}^{t-1} e^{-2 s \cdot \frac{2\ln t}{s}} \\
  &\le 2(t-1)\,t^{-4} < 2 t^{-3}.
\end{aligned}
$$

对 $t=K+1,\dots,T$ 求和并利用单调积分估计 $\sum_{t=2}^\infty t^{-3} \le \frac{1}{8} + \int_2^\infty x^{-3}\,\mathrm{d} x = \frac{1}{4}$，立得

$$
\mathbb{E}[N_i(T)] \le m + 2\sum_{t=2}^T t^{-3}
  < \left(\frac{8\ln T}{\Delta_i^2} + 1\right) + \frac{1}{2}
  < \frac{8\ln T}{\Delta_i^2} + 2.
$$

代入遗憾分解 (14.9) 即证 (1)。

(2) 任取阈值 $\Delta > 0$，将所有臂按 $\Delta_i \le \Delta$ 与 $\Delta_i > \Delta$ 拆分：

$$
\operatorname{Regret}_T
  = \sum_{i:\Delta_i\le \Delta}\Delta_i \mathbb{E}[N_i(T)] + \sum_{i:\Delta_i>\Delta}\Delta_i \mathbb{E}[N_i(T)]
  \le \Delta T + \frac{8K\ln T}{\Delta} + 2K,
$$

其中第一项利用 $\sum_i N_i(T) = T$，最后一项利用 $\Delta_i \le 1$。选取平衡阈值 $\Delta = \sqrt{\frac{8K\ln T}{T}}$，即得 $\operatorname{Regret}_T \le 4\sqrt{2KT\ln T} + 2K$。 $\blacksquare$

与确定性乐观索引 `UCB1` 并驾齐驱的是贝叶斯随机化策略——**Thompson 采样**：为每条臂的未知参数 $\theta_i$ 赋予先验分布，第 $t$ 轮从联合后验分布抽取一组样本 $\widetilde{\theta}(t)\sim \Pi(\cdot\mid\mathcal{F}_{t-1})$，直接选择抽样均值最大的臂 $A_t = \operatorname*{arg\,max}_i \mu(\widetilde{\theta}_i(t))$。例如 Bernoulli 臂配共轭 $\mathrm{Beta}(\alpha_i,\beta_i)$ 先验，成功则 $\alpha_i\gets\alpha_i+1$，失败则 $\beta_i\gets\beta_i+1$。

> [!IMPORTANT] 命题 14.11（Thompson 采样的后验概率匹配与贝叶斯遗憾分解）
> 设环境参数 $\theta$ 从先验 $\Pi_0$ 抽取，最优臂记为 $I^*(\theta)$。则在每轮 $t$，Thompson 采样选臂 $A_t$ 与真实最优臂 $I^*$ 条件于历史 $\mathcal{F}_{t-1}$ 同分布：
>
> $$
> \mathbb{P}(A_t = i \mid \mathcal{F}_{t-1}) = \mathbb{P}(I^* = i \mid \mathcal{F}_{t-1}),
>   \qquad \forall i\in\{1,\dots,K\}.
> $$
>
> 据此，对任意 $\mathcal{F}_{t-1}$-可测置信上界函数族 $U_t(i)$，贝叶斯期望遗憾满足精确分解
>
> $$
> \mathbb{E}[\operatorname{Regret}_T]
>   = \sum_{t=1}^T \mathbb{E}\!\Bigl[\bigl(\mu_{I^*} - U_t(I^*)\bigr) + \bigl(U_t(A_t) - \mu_{A_t}\bigr)\Bigr].
> $$

**证明.** 条件于 $\mathcal{F}_{t-1}$，抽样参数 $\widetilde{\theta}(t)$ 与真实参数 $\theta$ 具有完全相同的后验分布 $\Pi(\cdot\mid\mathcal{F}_{t-1})$，故 $A_t = I^*(\widetilde{\theta}(t))$ 与 $I^* = I^*(\theta)$ 条件同分布。因而对任意 $\mathcal{F}_{t-1}$-可测函数 $U_t(\cdot)$，有 $\mathbb{E}[U_t(A_t)\mid\mathcal{F}_{t-1}] = \mathbb{E}[U_t(I^*)\mid\mathcal{F}_{t-1}]$。在 $\mu_{I^*} - \mu_{A_t}$ 中插入并减去 $U_t(I^*)$，再用全期望公式替换为 $U_t(A_t)$，累加 $t=1,\dots,T$ 即得恒等式。对未抽过的臂取 $U_t(i)=1$，其余取经验均值加 $\sqrt{2\ln T/N_i(t-1)}$ 并截至 $1$。由 Hoeffding 不等式对各臂各样本数取并界，以至少 $1-2KT^{-3}$ 的概率所有经验均值误差都不超过对应置信半径。此事件上第一项非正，第二项的和至多为 $K+4\sqrt{2\ln T}\sum_i\sqrt{N_i(T)}$，由 Cauchy–Schwarz 得贝叶斯遗憾为 $O(\sqrt{KT\ln T})$（失败事件贡献至多 $4K/T^2$）。 $\blacksquare$

当环境并非独立同分布、甚至由对手针对性地安排各臂损失时，确定性算法将面临根本性失效。

> [!IMPORTANT] 命题 14.12（确定性算法在盲对抗环境中的线性遗憾下界）
> 对任意确定性 $K$ 臂老虎机算法 $\mathcal{A}$，均存在盲对抗损失序列 $(\ell_{t,i})\in\{0,1\}^{T\times K}$，使其累积遗憾满足
>
> $$
> \operatorname{Regret}_T^{\mathrm{adv}}(\mathcal{A}) \ge \left(1 - \frac{1}{K}\right)T.
> $$

**证明.** 由于 $\mathcal{A}$ 不含内部随机性，对手可在博弈前离线完整模拟 $\mathcal{A}$ 在“每轮观测损失恒为 $1$”时的确定性选臂序列 $a_1,\dots,a_T$，并预先固定损失矩阵为 $\ell_{t,a_t}=1$、$\ell_{t,j}=0$（$j\neq a_t$）。于是 $\mathcal{A}$ 每轮均承受损失 $1$，总损失为 $T$；另一方面，所有 $K$ 条臂的总损失之和恰为 $\sum_{i=1}^K\sum_{t=1}^T \ell_{t,i} = T$，故必存在某条固定臂 $i^*$ 的总损失不超过 $T/K$，从而遗憾至少为 $T - T/K = (1-1/K)T$。 $\blacksquare$

由此可见，要在对抗环境中获得次线性遗憾，算法必须引入随机化探索，其基石是**EXP3**（指数权重探索与利用）。初始化权重 $w_{1,i}=1$；第 $t$ 轮按概率 $p_{t,i} = w_{t,i}/W_t$（$W_t\coloneqq\sum_{j=1}^K w_{t,j}$）抽取 $A_t\sim p_t$，观测 $\ell_{t,A_t}\in[0,1]$ 后构造重要性加权损失估计并作乘法更新：

$$
\widehat{\ell}_{t,i} \coloneqq \frac{\mathbf{1}_{\{A_t=i\}}}{p_{t,i}}\,\ell_{t,i},
  \qquad
  w_{t+1,i} \coloneqq w_{t,i}\exp\bigl(-\eta\,\widehat{\ell}_{t,i}\bigr), \tag{14.11}
$$

其中 $\eta>0$ 为学习率。

> [!IMPORTANT] 定理 14.13（EXP3 对抗多臂老虎机遗憾界）
> 对任意盲对抗损失序列 $(\ell_{t,i})\in[0,1]^{T\times K}$ 与任意学习率 $\eta>0$，由式 (14.11) 定义的 EXP3 算法的期望遗憾满足
>
> $$
> \operatorname{Regret}_T^{\mathrm{adv}} \le \frac{\ln K}{\eta} + \frac{\eta K T}{2}.
> $$
>
> 特别地，取 $\eta = \sqrt{\frac{2\ln K}{K T}}$ 时，有 $\operatorname{Regret}_T^{\mathrm{adv}} \le \sqrt{2 K T \ln K}$。

**证明.** 第一步，考察总权重对数 $\ln(W_{T+1}/W_1)$ 的上下界。对任意固定比较臂 $i^*\in\{1,\dots,K\}$，因 $w_{1,i}=1$ 故 $W_1 = K$，且 $W_{T+1} \ge w_{T+1,i^*} = \exp\!\bigl(-\eta\sum_{t=1}^T \widehat{\ell}_{t,i^*}\bigr)$，从而得到确定性下界

$$
\ln\frac{W_{T+1}}{W_1}
  \ge -\eta\sum_{t=1}^T \widehat{\ell}_{t,i^*} - \ln K. \tag{14.12}
$$

另一方面，因为 $\eta\,\widehat{\ell}_{t,i} \ge 0$，利用初等不等式 $e^{-x} \le 1 - x + \frac{1}{2}x^2$（$x\ge 0$）以及 $\ln(1+u)\le u$，对每轮单步比值有

$$
\begin{aligned}
\ln\frac{W_{t+1}}{W_t}
  &= \ln\!\left(\sum_{i=1}^K p_{t,i} e^{-\eta\widehat{\ell}_{t,i}}\right) \\
  &\le \ln\!\left(1 - \eta\sum_{i=1}^K p_{t,i}\widehat{\ell}_{t,i}
       + \frac{\eta^2}{2}\sum_{i=1}^K p_{t,i}\widehat{\ell}_{t,i}^2\right) \\
  &\le -\eta\sum_{i=1}^K p_{t,i}\widehat{\ell}_{t,i}
     + \frac{\eta^2}{2}\sum_{i=1}^K p_{t,i}\widehat{\ell}_{t,i}^2.
\end{aligned}
$$

第二步，对 $t=1,\dots,T$ 裂项求和并与 (14.12) 合并，整理移项得

$$
\sum_{t=1}^T \sum_{i=1}^K p_{t,i}\widehat{\ell}_{t,i}
  - \sum_{t=1}^T \widehat{\ell}_{t,i^*}
  \le \frac{\ln K}{\eta}
    + \frac{\eta}{2}\sum_{t=1}^T \sum_{i=1}^K p_{t,i}\widehat{\ell}_{t,i}^2.
$$

注意左端第一项恰等于 $\sum_{t=1}^T \ell_{t,A_t}$。第三步，对历史 $\mathcal{F}_{t-1}$ 取条件期望（此时 $p_{t,i}>0$ 已确定）：

$$
\begin{aligned}
\mathbb{E}[\widehat{\ell}_{t,i}\mid\mathcal{F}_{t-1}]
  &= p_{t,i}\cdot\frac{\ell_{t,i}}{p_{t,i}} = \ell_{t,i}, \\
  \mathbb{E}\!\left[\sum_{i=1}^K p_{t,i}\widehat{\ell}_{t,i}^2 \,\middle|\, \mathcal{F}_{t-1}\right]
  &= \sum_{i=1}^K p_{t,i}\cdot p_{t,i}\cdot\frac{\ell_{t,i}^2}{p_{t,i}^2}
   = \sum_{i=1}^K \ell_{t,i}^2 \le K.
\end{aligned}
$$

取全期望后即得 $\mathbb{E}[\sum_{t=1}^T \ell_{t,A_t}] - \sum_{t=1}^T \ell_{t,i^*} \le \frac{\ln K}{\eta} + \frac{\eta K T}{2}$。由于 $i^*$ 任意，取最小即证；令两项相等得最优学习率 $\eta = \sqrt{\frac{2\ln K}{KT}}$，代入得 $\sqrt{2KT\ln K}$。 $\blacksquare$

#### 例 14.14（有限时域中的探索净值：仅剩两步时的贝叶斯临界点）

设有两台 Bernoulli 机器：甲的成功率已知为 $p\in(0.5, 2/3)$；乙的未知成功率 $\theta\sim\mathrm{Uniform}(0,1)$ 在试验前抽定并保持不变。若仅剩 $1$ 步，乙的预测成功率为 $\frac{1}{2}<p$，必选甲。但若剩余 $2$ 步：

- 先选甲不提供关于 $\theta$ 的任何信息，第二步仍选甲，总期望回报为 $2p$；
- 先选乙以各 $\frac{1}{2}$ 概率成功或失败：成功后 $\theta\sim\mathrm{Beta}(2,1)$，预测成功率为 $\frac{2}{3}>p$，故第二步继续选乙；失败后 $\theta\sim\mathrm{Beta}(1,2)$，预测成功率为 $\frac{1}{3}<p$，故第二步改选甲。由此总期望回报为

$$
V_B = \frac{1}{2}\Bigl(1 + \frac{2}{3}\Bigr) + \frac{1}{2}(0 + p) = \frac{5}{6} + \frac{p}{2}.
$$

令 $V_B = 2p$ 解得临界值 $p^* = \frac{5}{9}\approx 0.5556$。当 $p=0.55 < 5/9$ 时，$V_B = \frac{133}{120}$ 严格优于 $2p = \frac{132}{120}$：首步探索付出的即时机会成本 $p - \frac{1}{2} = 0.05$，被第二步成功后带来的信息期权收益 $\frac{1}{2}(\frac{2}{3}-p) = \frac{7}{120}$ 严格覆盖。这精炼地揭示了贝叶斯动态规划中“信息本身具有现金价值”的本质。

## 14.3 MDP、Bellman 压缩性、值/策略迭代与策略梯度

当动作不仅影响即时奖励，还改变下一时刻的状态分布时，老虎机推广为 Markov 决策过程（MDP）。

> [!NOTE] 定义 14.15（有限折扣 MDP 与 Bellman 算子）
> 无限时域折扣 MDP 为五元组 $(\mathcal{S}, \mathcal{A}, P, r, \gamma)$，其中 $\mathcal{S}, \mathcal{A}$ 为有限状态与动作集，$P(s'\mid s,a)$ 为转移概率核，$r:\mathcal{S}\times\mathcal{A}\to[-R_{\max},R_{\max}]$ 为有界期望奖励，$\gamma\in[0,1)$ 为折扣因子。对平稳随机策略 $\pi(a\mid s)$，状态值函数与动作值函数定义为
>
> $$
> v^\pi(s) \coloneqq \mathbb{E}^\pi\!\left[\sum_{t=0}^\infty \gamma^t r(S_t,A_t)\,\middle|\, S_0=s\right],
>   \qquad
>   q^\pi(s,a) \coloneqq r(s,a) + \gamma\sum_{s'} P(s'\mid s,a) v^\pi(s').
> $$
>
> 在值空间 ${\mathbb{R}}^{|\mathcal{S}|}$ 上定义**策略评价算子** $T^\pi$ 与**Bellman 最优算子** $T$：
>
> $$
> \begin{aligned}
> (T^\pi v)(s) &\coloneqq \sum_{a\in\mathcal{A}}\pi(a\mid s)\!\left(r(s,a) + \gamma\sum_{s'\in\mathcal{S}}P(s'\mid s,a)v(s')\right), \\
>   (T v)(s) &\coloneqq \max_{a\in\mathcal{A}}\!\left(r(s,a) + \gamma\sum_{s'\in\mathcal{S}}P(s'\mid s,a)v(s')\right).
> \end{aligned}
> $$
>
> 简记 $r^\pi(s) \coloneqq \sum_a \pi(a\mid s)r(s,a)$ 与 $P^\pi(s'\mid s) \coloneqq \sum_a \pi(a\mid s)P(s'\mid s,a)$，则 $T^\pi v = r^\pi + \gamma P^\pi v$。

> [!IMPORTANT] 定理 14.16（Bellman $\gamma$-压缩性、值迭代与策略迭代收敛）
> 对任意有限折扣 MDP（$\gamma\in[0,1)$）：
>
> 1. **压缩与唯一不动点**：$T^\pi$ 与 $T$ 在无穷范数 $\|\cdot\|_\infty$ 下均为 $\gamma$-压缩算子；由 Banach 压缩映射定理（卷三第 3 章），二者分别存在唯一不动点 $v^\pi$ 与最优值函数 $v^* = \max_\pi v^\pi$。
> 2. **值迭代停机与贪心策略误差界**：对任意近似值向量 $v\in{\mathbb{R}}^{|\mathcal{S}|}$，记其贪心策略为 $\pi_v(s)\in\operatorname*{arg\,max}_a\{r(s,a)+\gamma\sum_{s'}P(s'\mid s,a)v(s')\}$，则
>
> $$
> \|v - v^*\|_\infty \le \frac{\|T v - v\|_\infty}{1-\gamma},
>     \qquad
>     \|v^{\pi_v} - v^*\|_\infty \le \frac{2\gamma}{1-\gamma}\|v - v^*\|_\infty. \tag{14.13}
> $$
> 3. **策略迭代单调有限收敛**：从任意确定性策略 $\pi_0$ 出发，交替执行策略评价——解线性系统 $(I-\gamma P^{\pi_k})v^{\pi_k} = r^{\pi_k}$——与带平局保持规则的贪心改进：在每个状态 $s$ 处选取 $\pi_{k+1}(s)\in\operatorname*{arg\,max}_a\{r(s,a)+\gamma\sum_{s'}P(s'\mid s,a)v^{\pi_k}(s')\}$，且当原动作 $\pi_k(s)$ 已达到该最大值时维持 $\pi_{k+1}(s)=\pi_k(s)$ 不变。则值函数逐坐标单调不降 $v^{\pi_{k+1}}\ge v^{\pi_k}$，且至多经有限步必停机并收敛至全局最优策略 $\pi^*$。

**证明.** (1) 对任意 $v,w\in{\mathbb{R}}^{|\mathcal{S}|}$ 与每个状态 $s$，利用 $|\max_a f(a) - \max_a g(a)| \le \max_a |f(a)-g(a)|$ 及转移概率非负和为 $1$：

$$
\begin{aligned}
|(Tv)(s) - (Tw)(s)|
  &\le \gamma \max_{a\in\mathcal{A}}\left|\sum_{s'} P(s'\mid s,a)\bigl(v(s')-w(s')\bigr)\right| \\
  &\le \gamma \|v - w\|_\infty.
\end{aligned}
$$

对 $s$ 取最大即得 $\|Tv - Tw\|_\infty \le \gamma\|v-w\|_\infty$；同理 $\|T^\pi v - T^\pi w\|_\infty \le \gamma\|v-w\|_\infty$。因为 $({\mathbb{R}}^{|\mathcal{S}|},\|\cdot\|_\infty)$ 完备，压缩映射定理给出唯一不动点 $v^\pi = T^\pi v^\pi$ 与 $v^* = T v^*$。对任意策略 $\pi$，由 $T^\pi v^* \le T v^* = v^*$ 及 $T^\pi$ 保序性（$u\le w\implies T^\pi u \le T^\pi w$），递推得 $(T^\pi)^k v^* \le v^*$；令 $k\to\infty$ 得 $v^\pi \le v^*$。而对 $v^*$ 的贪心策略 $\pi^*$ 满足 $T^{\pi^*} v^* = T v^* = v^*$，故 $v^{\pi^*} = v^* = \max_\pi v^\pi$。

(2) 对第一式，插入 $Tv$ 用三角不等式：

$$
\|v - v^*\|_\infty \le \|v - Tv\|_\infty + \|Tv - Tv^*\|_\infty
  \le \|Tv - v\|_\infty + \gamma\|v - v^*\|_\infty,
$$

移项除以 $1-\gamma$ 即证。对第二式，注意到贪心策略定义确保 $T^{\pi_v} v = Tv$，于是

$$
\begin{aligned}
\|v^* - v^{\pi_v}\|_\infty
  &= \|T v^* - T^{\pi_v} v^{\pi_v}\|_\infty \\
  &\le \|T v^* - T v\|_\infty + \|T^{\pi_v} v - T^{\pi_v} v^{\pi_v}\|_\infty \\
  &\le \gamma\|v^* - v\|_\infty + \gamma\|v - v^{\pi_v}\|_\infty \\
  &\le 2\gamma\|v^* - v\|_\infty + \gamma\|v^* - v^{\pi_v}\|_\infty,
\end{aligned}
$$

移项除以 $1-\gamma$ 即得第二式。

(3) 由贪心定义 $T^{\pi_{k+1}} v^{\pi_k} = T v^{\pi_k} \ge T^{\pi_k} v^{\pi_k} = v^{\pi_k}$。重复应用保序算子 $T^{\pi_{k+1}}$ 得 $(T^{\pi_{k+1}})^m v^{\pi_k} \ge v^{\pi_k}$，令 $m\to\infty$ 即得 $v^{\pi_{k+1}} \ge v^{\pi_k}$。若 $v^{\pi_{k+1}} = v^{\pi_k}$，则 $v^{\pi_k} \le T v^{\pi_k} = T^{\pi_{k+1}} v^{\pi_k} = T^{\pi_{k+1}} v^{\pi_{k+1}} = v^{\pi_{k+1}} = v^{\pi_k}$，由此不仅有 $T v^{\pi_k} = v^{\pi_k}$ 进而由不动点唯一性得 $v^{\pi_k}=v^*$，而且在每个状态 $s$ 处均有 $(T^{\pi_k} v^{\pi_k})(s) = (T v^{\pi_k})(s)$，即原动作 $\pi_k(s)$ 已达最大值，按平局保持规则立得 $\pi_{k+1}=\pi_k$ 并终止。反之，只要 $\pi_{k+1}\neq\pi_k$，值函数就至少在一个状态上严格增大，故在停机前绝不会重复访问同一策略；由有限确定性策略总数 $|\mathcal{A}|^{|\mathcal{S}|}$ 有限，策略迭代必经有限步停机于全局最优策略 $\pi^*$。 $\blacksquare$

当状态或动作空间庞大甚至连续时，显式维护值表不再可行，转向直接优化参数化可微策略 $\pi_\theta(a\mid s)$（$\theta\in{\mathbb{R}}^d$）。令目标函数为给定初始状态分布 $\rho_0$ 下的期望折扣回报 $J(\theta) \coloneqq \sum_s \rho_0(s) v^{\pi_\theta}(s)$。表面上看，$\nabla_\theta J(\theta)$ 似乎需要通过未知环境转移核 $P$ 对稳态状态分布求导，而下面这一定理直接消除了状态分布导数项。

> [!IMPORTANT] 定理 14.17（策略梯度定理与基线方差缩减）
> 设策略 $\pi_\theta(a\mid s)>0$ 对所有 $(s,a)$ 关于 $\theta$ 连续可微。定义策略 $\pi_\theta$ 的归一化折扣状态访问分布
>
> $$
> d_\gamma^{\pi_\theta}(s) \coloneqq (1-\gamma)\sum_{t=0}^\infty \gamma^t\,\mathbb{P}^{\pi_\theta}(S_t = s \mid S_0\sim\rho_0).
> $$
>
> 则对任意仅依赖于状态的**基线函数**（baseline）$b:\mathcal{S}\to{\mathbb{R}}$，均精确成立
>
> $$
> \nabla_\theta J(\theta)
>   = \frac{1}{1-\gamma}\,\mathbb{E}_{s\sim d_\gamma^{\pi_\theta},\; a\sim\pi_\theta(\cdot\mid s)}
>     \!\Bigl[\nabla_\theta \ln \pi_\theta(a\mid s)\,\bigl(q^{\pi_\theta}(s,a) - b(s)\bigr)\Bigr]. \tag{14.14}
> $$

**证明.** 简记 $\pi = \pi_\theta$，对恒等式 $v^\pi(s) = \sum_a \pi(a\mid s) q^\pi(s,a)$ 关于 $\theta$ 求梯度，并代入 $q^\pi(s,a) = r(s,a) + \gamma\sum_{s'} P(s'\mid s,a)v^\pi(s')$（注意 $r,P$ 与 $\theta$ 无关）：

$$
\begin{aligned}
\nabla_\theta v^\pi(s)
  &= \sum_a \Bigl[\nabla_\theta \pi(a\mid s)\,q^\pi(s,a) + \pi(a\mid s)\,\nabla_\theta q^\pi(s,a)\Bigr] \\
  &= \underbrace{\sum_a \nabla_\theta \pi(a\mid s)\,q^\pi(s,a)}_{\eqqcolon \phi(s)}
   + \gamma \sum_{s'} P^\pi(s'\mid s)\,\nabla_\theta v^\pi(s').
\end{aligned}
$$

以向量形式写出，即 $(I - \gamma P^\pi)\nabla_\theta v^\pi = \phi$。由于 $\gamma\in[0,1)$ 且 $P^\pi$ 为行随机矩阵，Neumann 级数展开 $(I-\gamma P^\pi)^{-1} = \sum_{t=0}^\infty \gamma^t (P^\pi)^t$ 绝对收敛，故对所有 $s$ 有

$$
\nabla_\theta v^\pi(s) = \sum_{t=0}^\infty \gamma^t \sum_{x\in\mathcal{S}} \bigl((P^\pi)^t\bigr)_{s,x}\,\phi(x).
$$

两端以 $\rho_0(s)$ 加权求和，注意到 $\sum_s \rho_0(s)((P^\pi)^t)_{s,x} = \mathbb{P}^\pi(S_t=x\mid S_0\sim\rho_0)$，立得

$$
\nabla_\theta J(\theta)
  = \frac{1}{1-\gamma}\sum_{x\in\mathcal{S}} d_\gamma^\pi(x)\sum_{a\in\mathcal{A}} \nabla_\theta \pi(a\mid x)\,q^\pi(x,a).
$$

利用对数导数恒等式 $\nabla_\theta \pi = \pi\,\nabla_\theta \ln\pi$，并检验任意基线 $b(x)$ 的附加项：

$$
\sum_{a\in\mathcal{A}} \pi(a\mid x)\,\nabla_\theta \ln\pi(a\mid x)\,b(x)
  = b(x)\,\nabla_\theta\!\left(\sum_{a\in\mathcal{A}}\pi(a\mid x)\right)
  = b(x)\,\nabla_\theta 1 = 0.
$$

两式相减即证 (14.14)。既然基线 $b(s)$ 不改变期望梯度，对固定状态 $s$ 极小化单步估计的迹方差等价于极小化二阶矩 $\mathbb{E}_{a\sim\pi_\theta(\cdot\mid s)}\bigl[\|\nabla_\theta\ln\pi_\theta(a\mid s)\|_2^2\,(q^\pi(s,a)-b(s))^2\bigr]$，令其关于 $b(s)$ 求导为零在得分二阶矩非零时即得唯一最小方差基线（若为零则任意基线都等效）

$$
b^*(s)
  = \frac{\mathbb{E}_{a\sim\pi_\theta}\bigl[\|\nabla_\theta\ln\pi_\theta(a\mid s)\|_2^2\, q^\pi(s,a)\bigr]}
         {\mathbb{E}_{a\sim\pi_\theta}\bigl[\|\nabla_\theta\ln\pi_\theta(a\mid s)\|_2^2\bigr]}.
$$

实践中常以状态价值函数 $b(s)=v^\pi(s)$ 作为易于估计的近似基线，使加权因子成为优势函数 $A^\pi(s,a)=q^\pi(s,a)-v^\pi(s)$；该选择可完全消除与状态相关的公共回报偏移并在多数高偏置回报场景下有效降噪，但并非一般意义下的最小方差基线，甚至不保证对一切策略皆优于零基线。例如在单状态二动作问题中取 $q=(1,0)$ 与 logistic 策略 $\pi_\theta(a_1)=p\in(0,1)$，直接计算可得 $\operatorname{Var}(g;b=v^\pi)-\operatorname{Var}(g;b=0)=p^2(1-p)(3p-2)$，当 $p>\frac{2}{3}$ 时减去 $v^\pi$ 反而增大方差，而上述最优基线给出 $b^*=1-p$ 并使该例方差严格归零。 $\blacksquare$

当试图把值函数估计（时序差分 TD 学习）推广到函数逼近与离策略数据时，压缩映射保证不再成立，构成强化学习中最典型的数值失稳现象。

#### 例 14.18（Baird 星形反例与“死亡三角”TD 发散）

构造含 $7$ 个状态、$2$ 个动作（虚线与实线）的折扣 MDP，奖励处处为零（$r\equiv 0$），折扣因子 $\gamma=0.99$：

- **动力学与策略**：虚线动作等概率均匀跳至状态 $1,\dots,6$；实线动作确定性跳至状态 $7$。行为策略 $b$ 以概率 $\frac{6}{7}$ 选虚线、$\frac{1}{7}$ 选实线，从而采样平稳分布 $d_b$ 在全部 $7$ 个状态上均匀（各占 $\frac{1}{7}$）；目标策略 $\pi$ 始终选实线，故 $P^\pi$ 将任意状态均映至状态 $7$，其真实值函数恒为 $v^\pi \equiv 0$。
- **线性特征**：参数 $w\in{\mathbb{R}}^8$，特征矩阵 $\Phi\in{\mathbb{R}}^{7\times 8}$ 定义近似值为 $v_w(i) = 2w_i + w_8$（$i=1,\dots,6$）与 $v_w(7) = w_7 + 2w_8$。注意 $\Phi$ 行满秩，且 $w=0$ 精确表示真实值函数 $v^\pi\equiv 0$。

然而在均匀采样分布 $D_b = \frac{1}{7}I_7$ 下执行期望半梯度 TD 更新（即沿 Bellman 误差方向仅对当前值求导而不对自举目标求导）

$$
w_{k+1} = w_k + \alpha\,\Phi^T D_b\bigl(\gamma P^\pi - I\bigr)\Phi\,w_k
  \eqqcolon (I + \alpha M)\,w_k,
$$

可以显式计算矩阵 $M = \Phi^T D_b(\gamma P^\pi - I)\Phi$ 的特征值。仅考察共享权重方向 $w=e_8$，因为 $v_w(7) = w_7 + 2w_8$ 中 $w_8$ 系数为 $2$，经 $\gamma P^\pi$ 回传给全部 $6$ 个上部状态后产生正向强化 $\gamma\cdot 2w_8$，而每个上部状态自身特征 $w_8$ 系数仅为 $1$。直接谱分析表明，$M$ 具有五重负特征值 $-4/7$、一重零特征值（对应特征零空间 $\ker\Phi$）以及两个严格正实特征值 $+0.0222$ 与 $\lambda_{\max}(M) \approx +0.2393$。因而对*任意正步长* $\alpha > 0$，迭代阵 $I+\alpha M$ 的谱半径均严格大于 $1$。虽然严格落入稳定不变子空间或零空间的特殊初值不会发散——例如 $w_0=(1,-1,0,0,0,0,0,0)^T$ 在 $0<\alpha<7/2$ 下指数收敛至零，而 $w_0=(1,1,1,1,1,1,4,-2)^T\in\ker\Phi$ 对一切 $\alpha>0$ 恒定不动——但对几乎所有一般初值而言，只要其在正特征方向上具有非零分量，例如经典测试初值 $w_0=(1,1,1,1,1,1,10,1)^T$，参数向量 $\|w_k\|_2$ 便必呈指数级发散至无穷大。

> [!WARNING] 死亡三角：离策略、自举与函数逼近不可兼得的稳定性
> 例 14.18 中的三个要素——**函数逼近**（跨状态共享参数 $w_8$）、**自举**（TD 以 $\gamma v_w(S')$ 作目标而非完整蒙特卡洛回报）与**离策略采样**（$D_b \neq D_\pi$）——合称**死亡三角**。改变其中一个环节往往有助于恢复稳定：若改为表格型（$\Phi=I$），Bellman 算子在 $\|\cdot\|_\infty$ 下严格压缩；若目标链有严格正的平稳分布且在策略采样（$D_b = D_\pi$），习题 14.5 证明投影算子 $\Pi_{D_\pi} T^\pi$ 在 $\|\cdot\|_{D_\pi}$ 下保持 $\gamma$-压缩。本例的 $d_\pi$ 集中于状态 $7$，在策略采样只能约束这一状态的预测值。若改用双时间尺度梯度 TD（如 TDC）直接极小化投影 Bellman 误差，在数据覆盖、特征满列秩等适当条件下亦可在离策略下恢复收敛。

### 14.3.1 时序差分随机逼近收敛与 Actor–Critic / TRPO / PPO

虽然离策略、自举与函数逼近构成的“死亡三角”会破坏收敛，但在适当的表格结构或在策略采样条件下，无模型时序差分（TD）与 Q-Learning 均可通过随机逼近理论严格证明收敛；而在高维连续控制中，将值函数评价器与信赖域策略更新结合，构成了现代深度强化学习的核心方法论。

> [!IMPORTANT] 定理 14.19（Robbins–Monro 随机逼近：Q-Learning 与在策略线性 TD(0) 收敛定理）
> 在有限折扣 MDP $(\mathcal{S}, \mathcal{A}, P, r, \gamma)$（$\gamma\in[0,1)$）中，设样本奖励条件二阶矩一致有界，学习率在观测本次转移和奖励之前确定，且序列 $\{\alpha_t\}$ 满足 **Robbins–Monro 随机逼近条件**：
>
> $$
> \alpha_t \ge 0, \qquad
>   \sum_{t=0}^{\infty} \alpha_t = \infty, \qquad
>   \sum_{t=0}^{\infty} \alpha_t^2 < \infty. \tag{14.15}
> $$
>
>
> 1. **表格型 Q-Learning 几乎必然收敛**：沿任意探索行为轨迹观测转移 $(s_t, a_t, r_t, s_{t+1})$，执行无模型离策略更新
>
> $$
> Q_{t+1}(s_t, a_t)
>     = (1 - \alpha_t) Q_t(s_t, a_t)
>       + \alpha_t\Bigl(r_t + \gamma\max_{a'\in\mathcal{A}} Q_t(s_{t+1}, a')\Bigr).
> $$
>
>   只要每个状态–动作对 $(s,a)$ 被访问无穷多次且对应步长满足 (14.15)，由 Bellman 最优算子的 $\|\cdot\|_\infty$ 严格 $\gamma$-压缩性（定理 14.16）及异步随机逼近定理，$Q_t$ 几乎必然收敛至唯一最优动作值函数 $q^*$。
> 2. **在策略线性 TD(0) 的负定性与 Tsitsiklis–Van Roy 收敛定理**：取确定性非增步长，设策略 $\pi$ 诱导遍历 Markov 链，具有严格正平稳分布 $d_\pi > 0$（记对角权阵 $D_\pi \coloneqq \operatorname{diag}(d_\pi)$ 及加权范数 $\|v\|_{D_\pi}^2 \coloneqq v^T D_\pi v$）。采用满列秩线性特征逼近 $v_w = \Phi w$（$\Phi\in{\mathbb{R}}^{|\mathcal{S}|\times d}$），沿策略 $\pi$ 自身采样的转移执行 **TD(0) 更新**：
>
> $$
> w_{t+1} = w_t + \alpha_t\,\bigl(r_t + \gamma \phi(s_{t+1})^T w_t - \phi(s_t)^T w_t\bigr)\,\phi(s_t).
> $$
>
>   则其期望更新漂移矩阵 $A_{\mathrm{TD}} \coloneqq \Phi^T D_\pi (\gamma P^\pi - I)\Phi$ 严格满足负定二次型界
>
> $$
> w^T A_{\mathrm{TD}} w \le -(1 - \gamma)\,\|\Phi w\|_{D_\pi}^2 < 0,
>     \qquad \forall w\in{\mathbb{R}}^d\setminus\{0\}. \tag{14.16}
> $$
>
>   因而在 Robbins–Monro 条件 (14.15) 下，$w_t$ 几乎必然收敛至唯一投影 Bellman 不动点 $w^* = -A_{\mathrm{TD}}^{-1}\Phi^T D_\pi r^\pi$（满足 $\Phi w^* = \Pi_{D_\pi} T^\pi(\Phi w^*)$），且极限逼近误差满足与最优线性投影可比的稳健界
>
> $$
> \|\Phi w^* - v^\pi\|_{D_\pi}
>     \le \frac{1}{\sqrt{1 - \gamma^2}}\,\bigl\|\Pi_{D_\pi} v^\pi - v^\pi\bigr\|_{D_\pi}. \tag{14.17}
> $$

**证明.** 仅证 (2) 中的负定界 (14.16) 与极限误差界 (14.17)（与例 14.18 离策略发散形成对照；由 (14.16) 结合有界噪声与 Robbins–Monro 条件即可经由 ODE 随机逼近法得出 $w_t\to w^*$ 几乎必然收敛）。首先利用平稳分布性质 $d_\pi^T P^\pi = d_\pi^T$ 与 Jensen 不等式验证 $P^\pi$ 在 $\|\cdot\|_{D_\pi}$ 下非扩张：对任意 $v\in{\mathbb{R}}^{|\mathcal{S}|}$，

$$
\begin{aligned}
\|P^\pi v\|_{D_\pi}^2
  &= \sum_{s\in\mathcal{S}} d_\pi(s)\left(\sum_{s'\in\mathcal{S}} P^\pi(s'\mid s)\,v(s')\right)^2 \\
  &\le \sum_{s\in\mathcal{S}} d_\pi(s) \sum_{s'\in\mathcal{S}} P^\pi(s'\mid s)\,v(s')^2
   = \sum_{s'\in\mathcal{S}} d_\pi(s')\,v(s')^2 = \|v\|_{D_\pi}^2.
\end{aligned}
$$

对任意 $w\neq 0$，令 $v \coloneqq \Phi w \neq 0$（因 $\Phi$ 列满秩），应用 $D_\pi$-内积 Cauchy–Schwarz 不等式得

$$
w^T A_{\mathrm{TD}} w
  = \gamma \langle v, P^\pi v\rangle_{D_\pi} - \|v\|_{D_\pi}^2
  \le \gamma \|v\|_{D_\pi}\|P^\pi v\|_{D_\pi} - \|v\|_{D_\pi}^2
  \le -(1 - \gamma)\|v\|_{D_\pi}^2 < 0,
$$

即证 (14.16)（而离策略例 14.18 正因 $d_b^T P^\pi \neq d_b^T$ 破坏了 $\|P^\pi\|_{D_b}\le 1$ 才出现正特征值）。其次，由于 $\Phi w^* = \Pi_{D_\pi} T^\pi(\Phi w^*)$ 且 $v^\pi = T^\pi v^\pi$，记 $v_{\mathrm{proj}} \coloneqq \Pi_{D_\pi} v^\pi$。因 $\Phi w^* - v_{\mathrm{proj}} \in \operatorname{range}(\Phi)$ 与 $v_{\mathrm{proj}} - v^\pi$ 在 $D_\pi$-内积下正交，勾股定理给出

$$
\|\Phi w^* - v^\pi\|_{D_\pi}^2
  = \|\Phi w^* - v_{\mathrm{proj}}\|_{D_\pi}^2 + \|v_{\mathrm{proj}} - v^\pi\|_{D_\pi}^2.
$$

又由 $\Pi_{D_\pi}$ 的 $D_\pi$-非扩张性与 $T^\pi$ 的 $D_\pi$-$\gamma$-压缩性（$\|T^\pi u - T^\pi v\|_{D_\pi} = \gamma\|P^\pi(u-v)\|_{D_\pi} \le \gamma\|u-v\|_{D_\pi}$），有

$$
\|\Phi w^* - v_{\mathrm{proj}}\|_{D_\pi}
  = \bigl\|\Pi_{D_\pi}\bigl(T^\pi(\Phi w^*) - T^\pi v^\pi\bigr)\bigr\|_{D_\pi}
  \le \gamma\|\Phi w^* - v^\pi\|_{D_\pi}.
$$

平方代入勾股等式移项整理，即得 $(1-\gamma^2)\|\Phi w^* - v^\pi\|_{D_\pi}^2 \le \|v_{\mathrm{proj}} - v^\pi\|_{D_\pi}^2$，开方证毕 (14.17)。 $\blacksquare$

在策略梯度方法中，若以单条轨迹的完整蒙特卡洛回报估计 $q^{\pi_\theta}(s,a)$（REINFORCE），梯度方差极大；而盲目跨出过大的参数步长则会导致策略分布剧烈偏移、采集数据崩溃。现代深度强化学习通过**行动者–评论家（Actor–Critic）**与**信赖域策略优化（TRPO / PPO）**系统解决了这两个难题。

> [!IMPORTANT] 定理 14.20（性能差引理、Actor–Critic 与信赖域策略优化（TRPO / PPO））
> 1. **Actor–Critic 与广义优势估计（GAE）**：维护参数化策略（行动者）$\pi_\theta$ 与值函数估计（评论家）$V_\phi$。记单步时序差分残差 $\delta_t \coloneqq r(S_t,A_t) + \gamma V_\phi(S_{t+1}) - V_\phi(S_t)$，定义指数加权的**广义优势估计**（GAE）：
>
> $$
> \widehat{A}_t^{\mathrm{GAE}(\gamma,\lambda)}
>     \coloneqq \sum_{\ell=0}^{\infty} (\gamma\lambda)^\ell\,\delta_{t+\ell},
>     \qquad \lambda\in[0,1].
> $$
>
>   参数 $\lambda$ 在低方差单步 TD（$\lambda=0$）与蒙特卡洛回报减去基线（$\lambda=1$）间连续权衡。后一估计在给定状态动作时的条件期望为 $q^\pi(s,a)-V_\phi(s)$，仅当基线准确时才等于真实优势，但固定状态基线不改变策略梯度的期望；在双时间尺度随机逼近下（评论家步长 $\beta_t$ 远大于行动者步长 $\alpha_t$，即 $\alpha_t/\beta_t\to 0$），评论家准静态追踪当前策略值函数，驱动行动者沿近似策略梯度稳步上升。
> 2. **性能差引理（Performance Difference Lemma）**：对任意两个平稳策略 $\pi,\ \tilde{\pi}$，其期望折扣回报之差精确满足
>
> $$
> J(\tilde{\pi}) - J(\pi)
>     = \frac{1}{1 - \gamma}\,\mathbb{E}_{s\sim d_\gamma^{\tilde{\pi}},\; a\sim\tilde{\pi}(\cdot\mid s)}
>       \bigl[A^\pi(s, a)\bigr], \tag{14.18}
> $$
>
>   其中 $A^\pi(s,a) \coloneqq q^\pi(s,a) - v^\pi(s)$ 为旧策略 $\pi$ 的优势函数。
> 3. **信赖域策略优化（TRPO）与近端策略优化（PPO）**：设旧策略对各动作赋予正概率，在式 (14.18) 中将难以采样的 $d_\gamma^{\tilde{\pi}}$ 替换为旧策略分布 $d_\gamma^{\pi_{\mathrm{old}}}$，定义局部代理优势目标
>
> $$
> L_{\pi_{\mathrm{old}}}(\pi_\theta)
>     \coloneqq \mathbb{E}_{s\sim d_\gamma^{\pi_{\mathrm{old}}},\; a\sim\pi_{\mathrm{old}}}\!\left[
>       r_t(\theta)\,A^{\pi_{\mathrm{old}}}(s,a)\right],
>     \qquad
>     r_t(\theta) \coloneqq \frac{\pi_\theta(a\mid s)}{\pi_{\mathrm{old}}(a\mid s)}.
> $$
>
>   结合 Pinsker 不等式可证精确单调改进下界 $J(\pi_\theta) \ge J(\pi_{\mathrm{old}}) + \frac{1}{1-\gamma}L_{\pi_{\mathrm{old}}}(\pi_\theta) - C\,D_{\mathrm{KL}}^{\max}(\pi_{\mathrm{old}}\|\pi_\theta)$（$C = \frac{4\gamma\max_{s,a}|A^{\pi_{\mathrm{old}}}(s,a)|}{(1-\gamma)^2}$）。**TRPO** 求解带 KL 散度信赖域约束的子问题
>
> $$
> \max_\theta\; L_{\pi_{\mathrm{old}}}(\pi_\theta)
>     \qquad\text{s.t.}\qquad
>     \mathbb{E}_{s\sim d_\gamma^{\pi_{\mathrm{old}}}}\!\Bigl[\mathrm{KL}\bigl(\pi_{\mathrm{old}}(\cdot\mid s)\,\|\,\pi_\theta(\cdot\mid s)\bigr)\Bigr] \le \delta,
> $$
>
>   将目标线性化并对 KL 作二阶近似，当 Fisher 矩阵 $F$ 正定且目标梯度 $g\ne0$ 时，得到自然梯度步 $\sqrt{2\delta/(g^T F^{-1} g)}\,F^{-1}g$（以第 3 章共轭梯度与第 1 章 Fisher–向量积无矩阵求解，并呼应卷七第 5 章信息几何自然梯度）。**PPO** 则以一阶悲观截断代理目标替代昂贵的二阶 KL 约束：
>
> $$
> L^{\mathrm{CLIP}}(\theta)
>     \coloneqq \mathbb{E}_t\!\Bigl[\min\!\Bigl(r_t(\theta)\widehat{A}_t,\;
>       \operatorname{clip}\bigl(r_t(\theta),\, 1-\epsilon,\, 1+\epsilon\bigr)\widehat{A}_t\Bigr)\Bigr], \tag{14.19}
> $$
>
>   当优势为正且比率超过 $1+\epsilon$ 或优势为负且比率低于 $1-\epsilon$ 时自动截断梯度，无需矩阵求逆即以一阶随机梯度实现稳健的信赖域式策略改进。

**证明.** 仅证性能差引理 (14.18)。沿新策略 $\tilde{\pi}$ 产生的轨迹 $\{(S_t,A_t)\}_{t\ge 0}$（$S_0\sim\rho_0$），利用 $q^\pi(S_t,A_t) = \mathbb{E}[r(S_t,A_t) + \gamma v^\pi(S_{t+1})\mid S_t,A_t]$ 与全期望公式展开望远镜级数：

$$
\begin{aligned}
\mathbb{E}^{\tilde{\pi}}\!\left[\sum_{t=0}^{\infty} \gamma^t A^\pi(S_t, A_t)\right]
  &= \mathbb{E}^{\tilde{\pi}}\!\left[\sum_{t=0}^{\infty} \gamma^t\bigl(r(S_t,A_t) + \gamma v^\pi(S_{t+1}) - v^\pi(S_t)\bigr)\right] \\
  &= \mathbb{E}^{\tilde{\pi}}\!\left[\sum_{t=0}^{\infty} \gamma^t r(S_t,A_t)\right]
     - \mathbb{E}_{S_0\sim\rho_0}\bigl[v^\pi(S_0)\bigr] \\
  &= J(\tilde{\pi}) - J(\pi).
\end{aligned}
$$

其中级数因奖励有界与 $\gamma\in[0,1)$ 绝对收敛，中间项 $\gamma^{t+1}v^\pi(S_{t+1})$ 逐一精确裂项相消。再由折扣访问分布定义 $d_\gamma^{\tilde{\pi}}(s) = (1-\gamma)\sum_{t=0}^\infty \gamma^t \mathbb{P}^{\tilde{\pi}}(S_t=s)$ 改写左端即证 (14.18)。对于 TRPO 与 PPO，当 $\theta=\theta_{\mathrm{old}}$ 时 $L_{\pi_{\mathrm{old}}}(\pi_{\mathrm{old}})=0$ 且 $\nabla_\theta L_{\pi_{\mathrm{old}}}|_{\theta_{\mathrm{old}}} = (1-\gamma)\nabla_\theta J(\theta_{\mathrm{old}})$，故精确代理在旧策略处与真实策略梯度成比例。上述下界控制的是各状态 KL 的最大值，实际 TRPO 的平均 KL 约束及 PPO 的样本截断都不能单独保证每步真实回报单调增加。 $\blacksquare$

## 14.4 数值实验：倒立摆离散 LQR、老虎机遗憾与 Baird 反例

本节以纯 Python（NumPy / SciPy，固定随机种子）搭建三合一数值实验，系统验证本章全部核心定理与反例：

1. **倒立摆离散 LQR**：用矩阵指数对例 14.4 作零阶保持离散化（$\Delta t=0.05$），比较逆向 Riccati 递推 (14.4)（$N=300$）与代数 Riccati 求解器 `solve_discrete_are` 的一致性，核查闭环谱半径 $<1$ 及状态镇定；
2. **随机与对抗老虎机对比**：在 $4$ 臂随机 Bernoulli 环境与命题 14.12 构造的盲对抗环境下同台对比 `UCB1`、Beta–Bernoulli Thompson 采样与 `EXP3` 的累积遗憾；
3. **表格 MDP 与 Baird 死亡三角**：在开篇维修 MDP 上验证值迭代与精确策略梯度上升的一致收敛，并在 Baird $7$ 状态反例中直接测出 $M$ 的正特征值与半梯度 TD 的指数发散。

### 倒立摆离散 LQR、三类老虎机遗憾对比与 Baird 死亡三角复现

```python
import numpy as np
from scipy.linalg import expm, solve_discrete_are

rng = np.random.default_rng(14)

# 1. 倒立摆 ZOH 离散 LQR: 有限时域 Riccati 递推 vs DARE
dt = 0.05
Ac = np.array([[0.0, 1.0], [1.0, 0.0]])
Bc = np.array([[0.0], [1.0]])
M_aug = np.zeros((3, 3))
M_aug[:2, :2], M_aug[:2, 2:] = Ac * dt, Bc * dt
Ed = expm(M_aug)
Ad, Bd = Ed[:2, :2], Ed[:2, 2:]
Qd, Rd = dt * np.eye(2), np.array([[dt]])

P_rec = Qd.copy()
for _ in range(300):
    S = Rd + Bd.T @ P_rec @ Bd
    K_rec = np.linalg.solve(S, Bd.T @ P_rec @ Ad)
    P_rec = Qd + Ad.T @ P_rec @ Ad - Ad.T @ P_rec @ Bd @ K_rec

P_are = solve_discrete_are(Ad, Bd, Qd, Rd)
S_are = Rd + Bd.T @ P_are @ Bd
K_are = np.linalg.solve(S_are, Bd.T @ P_are @ Ad)
rho_cl = np.max(np.abs(np.linalg.eigvals(Ad - Bd @ K_are)))
x = np.array([0.2, 0.0])
for _ in range(120):
    x = (Ad - Bd @ K_are) @ x
diff_P = np.linalg.norm(P_rec - P_are)
assert diff_P < 1e-8 and rho_cl < 1.0
print(f"LQR: |P_rec-P_are|={diff_P:.2e}, rho={rho_cl:.4f}")
print(f"LQR closed-loop |x_120|={np.linalg.norm(x):.2e}")

# 2. 随机环境与盲对抗环境: UCB1 vs Thompson vs EXP3
def make_adv_rewards(T, K):
    # 离线模拟 UCB1 观测全 0 回报时的选臂序列, 构造盲对抗回报
    rew = np.ones((T, K))
    n_u = np.zeros(K)
    for t in range(T):
        a = t if t < K else int(
            np.argmax(np.sqrt(2.0 * np.log(t + 1) / n_u))
        )
        rew[t, a] = 0.0
        n_u[a] += 1.0
    return rew

def run_bandits(mode, T=3000, trials=20):
    K = 4
    mu = np.array([0.80, 0.50, 0.35, 0.20])
    eta = np.sqrt(2.0 * np.log(K) / (K * T))
    adv_rew = make_adv_rewards(T, K)
    reg = {"UCB1": 0.0, "TS": 0.0, "EXP3": 0.0}
    for _ in range(trials):
        if mode == "stoch":
            rew = (rng.random((T, K)) < mu).astype(float)
            opt = T * mu.max()
        else:
            rew = adv_rew
            opt = rew.sum(axis=0).max()
        # UCB1
        n_u, s_u, tot_u = np.zeros(K), np.zeros(K), 0.0
        for t in range(T):
            nu_s = np.maximum(n_u, 1.0)
            rad = np.sqrt(2.0 * np.log(t + 1) / nu_s)
            ucb = s_u / nu_s + rad
            a = t if t < K else int(np.argmax(ucb))
            r = rew[t, a]
            n_u[a] += 1.0
            s_u[a] += r
            tot_u += r
        reg["UCB1"] += opt - tot_u
        # Beta-Bernoulli Thompson Sampling
        al, be, tot_t = np.ones(K), np.ones(K), 0.0
        for t in range(T):
            a = int(np.argmax(rng.beta(al, be)))
            r = rew[t, a]
            al[a] += r
            be[a] += 1.0 - r
            tot_t += r
        reg["TS"] += opt - tot_t
        # EXP3 (损失 = 1 - 回报)
        logw, tot_e = np.zeros(K), 0.0
        for t in range(T):
            lw = logw - logw.max()
            p = np.exp(lw)
            p /= p.sum()
            a = int(rng.choice(K, p=p))
            r = rew[t, a]
            logw[a] -= eta * (1.0 - r) / p[a]
            tot_e += r
        reg["EXP3"] += opt - tot_e
    return {k: v / trials for k, v in reg.items()}

rs = run_bandits("stoch")
ra = run_bandits("adv")
exp3_bd = np.sqrt(2.0 * 4 * 3000 * np.log(4))
assert rs["TS"] < rs["UCB1"] < rs["EXP3"]
assert ra["EXP3"] < exp3_bd and ra["UCB1"] >= 2250.0
print(f"Stoch Reg: UCB1={rs['UCB1']:.1f} TS={rs['TS']:.1f} "
      f"EXP3={rs['EXP3']:.1f}")
print(f"Adv   Reg: UCB1={ra['UCB1']:.1f} TS={ra['TS']:.1f} "
      f"EXP3={ra['EXP3']:.1f}")
print(f"EXP3 theory bound={exp3_bd:.1f}")

# 3. 维修 MDP (值迭代 vs 策略梯度) + Baird 死亡三角反例
gam = 0.9
v_vi = 0.0
for _ in range(300):
    v_vi = max(3.0, 1.0 + gam * v_vi)
th = 0.0
for _ in range(80):
    p = 1.0 / (1.0 + np.exp(-th))
    num = p * (1.0 - p) * (3.0 * gam - 2.0)
    grad_v = num / (1.0 - gam * p) ** 2
    th += 2.0 * grad_v
p_pg = 1.0 / (1.0 + np.exp(-th))
v_pg = (3.0 - 2.0 * p_pg) / (1.0 - gam * p_pg)
assert abs(v_vi - 10.0) < 1e-10 and abs(v_pg - 10.0) < 1e-2
print(f"Maint MDP: VI={v_vi:.4f} PG={v_pg:.4f} p={p_pg:.4f}")

# Baird 7 状态反例: 半梯度期望 TD 矩阵特征值与权重发散
Phi = np.zeros((7, 8))
for i in range(6):
    Phi[i, i], Phi[i, 7] = 2.0, 1.0
Phi[6, 6], Phi[6, 7] = 1.0, 2.0
P_pi = np.zeros((7, 7))
P_pi[:, 6] = 1.0
M_td = Phi.T @ ((0.99 * P_pi - np.eye(7)) / 7.0) @ Phi
lam_max = np.max(np.linalg.eigvals(M_td).real)
w = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 10.0, 1.0])
norms = [np.linalg.norm(w)]
for k in range(1, 201):
    w = w + 0.05 * (M_td @ w)
    if k in (50, 200):
        norms.append(np.linalg.norm(w))
assert lam_max > 0.2 and norms[-1] > 10.0 * norms[0]
print(f"Baird TD: lam_max={lam_max:.4f} |w0|={norms[0]:.2f} "
      f"|w200|={norms[-1]:.1f}")
```

**实际运行输出与解读**：

```text
LQR: |P_rec-P_are|=3.21e-12, rho=0.9512
LQR closed-loop |x_120|=2.23e-03
Stoch Reg: UCB1=87.0 TS=23.4 EXP3=116.8
Adv   Reg: UCB1=2250.0 TS=8.3 EXP3=3.0
EXP3 theory bound=182.4
Maint MDP: VI=10.0000 PG=9.9938 p=0.9999
Baird TD: lam_max=0.2393 |w0|=10.34 |w200|=431.3
```

实验结果从三个维度精确印证了本章理论：(1) 离散 LQR 逆向 Riccati 递推在 $300$ 步后与 DARE 精确解误差降至 $3.21\times 10^{-12}$，闭环谱半径为 $0.9512 < 1$，倒立摆偏差经 $120$ 步（$6\,\mathrm{s}$）缩至 $2.23\times 10^{-3}$；(2) 随机环境中，Thompson 采样（遗憾 $23.4$）与 `UCB1`（$87.0$）均显著优于保守对抗算法 `EXP3`（$116.8$）；而在盲对抗环境中，确定性 `UCB1` 恰好触及命题 14.12 的线性下界 $\frac{3}{4}T=2250.0$，而随机化 `EXP3` 的遗憾仅为 $3.0$，远低于理论最坏上界 $182.4$；(3) 维修 MDP 上值迭代收敛至 $10.0000$、策略梯度升至 $9.9938$（$p=0.9999$），而 Baird 反例中半梯度算子 $M$ 存在正特征值 $0.2393$，使 $\|w_k\|_2$ 仅在 $200$ 步内就从 $10.34$ 增至 $431.3$。

> [!NOTE] 多维视角与跨卷贯通：最优控制、在线学习与动态规划的统一
> 本章串联起经典控制论、统计在线学习与现代强化学习，并与全书前后章节构成深刻呼应：
>
> 1. **分析与随机微分方程接口**：HJB 方程是卷三第 17 章粘性解理论与卷七第 3 章 Itô 随机控制的直接驱动源；Bellman 算子的 $\gamma$-压缩性是卷三第 3 章 Banach 不动点定理的典范应用，并与本卷第 1 章不动点隐式微分构成紧密对偶。
> 2. **优化与对偶接口**：EXP3 算法的指数权重更新本质上是单纯形上带负熵正则的在线镜像下降（第 12 章），而 LQR 有限时域问题等价于带等式约束的严格凸二次规划（第 11 章），其协态变量 $p_t$ 正是动力学约束的 Lagrange 乘子。
> 3. **高维概率与采样接口**：`UCB1` 的置信区间推导直接依赖卷七第 4 章的 Hoeffding 与亚高斯集中不等式；Thompson 采样在大规模非共轭后验下的高效实现，则有赖第 15 章的 MCMC 与 Langevin 变分推断算法。

## 本章习题

1. **14.1** **[基础]**  考虑标量连续时间 LQR 问题：$\dot{x} = a x + b u$（$b\neq 0$），目标为最小化 $\int_0^\infty (q x^2 + r u^2)\,\mathrm{d} t$（$q>0, r>0$）。写出连续代数 Riccati 方程，求出唯一正定稳定解 $P>0$、最优状态反馈律 $u^* = -Kx$ 与闭环特征值，并验证对 $a=b=q=r=1$ 的特例结果。
2. **14.2** **[基础]**  在有限折扣 MDP 中设 $\gamma = 0.95$。利用定理 14.16 的误差界，分别求出：（a）保证值函数误差 $\|v - v^*\|_\infty \le 0.01$ 所需的 Bellman 残差阈值 $\|Tv - v\|_\infty$；（b）保证由 $v$ 提取的贪心策略满足 $\|v^{\pi_v} - v^*\|_\infty \le 0.02$ 所需的残差阈值。
3. **14.3** **[进阶]**  设对抗老虎机某轮选择概率向量为 $p_t\in\Delta_K$（所有 $p_{t,i}>0$），损失向量 $\ell_t\in[0,1]^K$ 固定。证明重要性加权估计 $\widehat{\ell}_{t,i} = \mathbf{1}_{\{A_t=i\}}\ell_{t,i}/p_{t,i}$ 的无偏性，计算其精确条件方差 $\operatorname{Var}(\widehat{\ell}_{t,i}\mid\mathcal{F}_{t-1})$，并分析为何当 $p_{t,i}$ 极小时引入 $\gamma$-均匀探索混合 $p'_{t,i}=(1-\gamma)p_{t,i}+\gamma/K$ （按 $p'_t$ 抽样并用 $p'_{t,i}$ 作分母）能压制小概率臂的方差，说明估计是否仍无偏，并估计混合前后单步期望损失的差。
4. **14.4** **[进阶]**  对章首的维修 MDP（运行获利 $3$ 后终止，检修获利 $1$ 并留在本状态，折扣因子 $\gamma=0.9$），考虑参数化平稳策略：以概率 $p(\theta) = (1+e^{-\theta})^{-1}$ 选择检修、$1-p(\theta)$ 选择运行至停机。先直接求闭式值函数 $v(\theta)$ 及其导数 $\frac{\mathrm{d} v}{\mathrm{d}\theta}$，再在 $\theta=0$（即 $p=\frac{1}{2}$）处用定理 14.17 的式 (14.14) 逐项核对，验证两者精确相等。
5. **14.5** **[挑战]**  设固定平稳策略 $\pi$ 诱导的有限 Markov 链不可约且具有严格正平稳分布 $d^\pi$（即 $(d^\pi)^T P^\pi = (d^\pi)^T$，$d^\pi(s)>0$）。令 $D_\pi \coloneqq \operatorname{diag}(d^\pi)$，定义加权内积 $\langle u,v\rangle_{D_\pi} \coloneqq u^T D_\pi v$ 与范数 $\|u\|_{D_\pi} \coloneqq \sqrt{u^T D_\pi u}$。证明：（a）策略评价算子 $T^\pi$ 在 $\|\cdot\|_{D_\pi}$ 下为 $\gamma$-压缩；（b）若 $\Pi_{D_\pi}$ 是到线性子空间 $\mathcal{V}=\operatorname{range}(\Phi)$ 的 $D_\pi$-正交投影，则投影 Bellman 算子 $\Pi_{D_\pi} T^\pi$ 仍为 $\gamma$-压缩；（c）构造一个 $2$ 状态反例说明若将平稳权重 $d^\pi$ 换为非平稳离策略权重 $w$，则 $T^\pi$ 在 $\|\cdot\|_W$ 下可能扩张（从而解释 Baird 反例的深层根源）。
6. **14.6** **[编程]**  编写自包含 Python 程序完成两项定量对比：(a) 在例 14.4 的连续倒立摆 LQR 中，将控制权重 $R$ 由 $1$ 增至 $4$，调用 SciPy 的 `solve_continuous_are` 核验 Riccati 残差、闭环特征值以及角度增益变为 $1+\frac{\sqrt{5}}{2}$ 的解析结论；(b) 在例 14.18 的 Baird 反例上，从经典初值 $w_0=(1,1,1,1,1,1,10,1)^T$ 出发、取步长 $\alpha=0.05$，对比离策略半梯度 TD 与残差梯度法——即直接最小化均方 Bellman 误差 $\frac{1}{2}\|\Phi w - \gamma P^\pi\Phi w\|_{D_b}^2$ 的梯度迭代——的权重范数演化，输出第 $0, 100, 400$ 步的 $\|w_k\|_2$ 与残差 $\|\Phi w - \gamma P^\pi\Phi w\|_{D_b}$。
