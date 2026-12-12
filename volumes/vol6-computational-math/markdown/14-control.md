# 第 14 章 最优控制、多臂老虎机与强化学习数学

> [!TIP] 面向未来的决策计价：从经典控制到不确定环境下的试错学习
> 设一台精密设备当前处于可运行状态：若今日继续超负荷运转，可立即获利 $3$ 单位随后报废停机；若立即停机检修，今日仅净获 $1$ 单位，但明日仍保持完好状态。设未来收益按**折扣因子** $\gamma\in[0,1)$ 折现。当 $\gamma=0.5$ 时，反复检修的无限期现值仅为 $1/(1-0.5)=2 < 3$，最优决策是立即变现；而当 $\gamma=0.9$ 时，反复检修的现值跃升至 $1/(1-0.9)=10 > 3$，短期让利换取状态延续反而占绝对优势。
>
> 这一简单权衡折射出序贯决策数学的三大核心维度，也是本章的逻辑主线：
>
> 1. **动力学已知的连续与离散最优控制**：用动态规划推导 Hamilton–Jacobi–Bellman（HJB）偏微分方程，沿最优轨线提炼 Pontryagin 极大值原理，并在 LQR 线性二次系统中得到闭式 Riccati 反馈律；
> 2. **无状态但环境未知的多臂老虎机**：面对探索与利用冲突，在随机环境中建立 UCB1 置信上界与 Thompson 采样的对数与极小极大遗憾界，在对抗环境中用重要性加权证明 EXP3 的 $O(\sqrt{KT\ln K})$ 遗憾界；
> 3. **状态转移与未知环境耦合的强化学习**：证明 Bellman 算子的 $\gamma$-压缩性与策略迭代单调收敛，推导无偏策略梯度定理，并以 Baird 死亡三角揭示离策略、自举与线性逼近联用时的发散机理。

## 14.1 确定性与随机最优控制：Pontryagin、HJB 与 LQR

当系统状态随时间连续或离散演化、且动力学方程与代价结构已知时，最优控制理论通过值函数与协态变量将无限维函数空间上的泛函极值转化为微分方程或递推方程。

> [!NOTE] 定义 14.1（连续时间随机最优控制问题与值函数）
> 在固定有限时域 $[0,T]$ 上，考虑受控随机微分方程（卷二·第 21 章）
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

对光滑值函数沿 (14.1) 施行 It\^o 展开并令 $h\to 0^+$，即得 HJB 方程；反之，若已知 HJB 方程的经典解，可通过下述验证定理直接确立全局最优性。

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
>   记 $\mathcal{K}$ 为使随机积分 $\int_t^\cdot \nabla_x v(s,X_s)^T \sigma(s,X_s,u_s)\,\mathrm{d} W_s$ 成为**真鞅**（例如在二次增长与平方可积条件下）的容许适应控制类（与卷二·第 21 章定理 21.11 一致）。则对一切 $u\in\mathcal{K}$ 均有 $v(t,x)\le J(t,x;u)$；若存在反馈律 $u^*(t,x)$ 逐点达到 (14.2) 右端下确界且闭环方程诱导唯一强解满足 $u^*\in\mathcal{K}$，则 $v = V$ 且 $u^*$ 在 $\mathcal{K}$ 中全局最优。
> 2. **Pontryagin 极大值原理**：在确定性情形（$\sigma\equiv 0$）下，定义 Hamilton 函数 $H(t,x,u,p) \coloneqq p^T b(t,x,u) - \ell(t,x,u)$。若最优轨迹 $x^*(t)$ 邻域内 $V\in C^2$，令**协态**（costate）为 $p(t) \coloneqq -\nabla_x V(t,x^*(t))$，则沿最优轨线满足正则方程与逐点极大值条件：
>
> $$
> \dot{p}(t) = -\nabla_x H\bigl(t,x^*(t),u^*(t),p(t)\bigr),
>     \qquad
>     p(T) = -\nabla g(x^*(T)), \tag{14.3}
> $$
>
>   且对所有 $t\in[0,T]$ 有 $u^*(t)\in\operatorname*{arg\,max}_{u\in U} H\bigl(t,x^*(t),u,p(t)\bigr)$。

**证明.** (1) 在真鞅容许控制类 $\mathcal{K}$ 下，对 $v(s,X_s)$ 施以 It\^o 公式并结合 (14.2) 推出 $v(t,x)\le J(t,x;u)$ 及反馈律 $u^*$ 逐点取等的完整验证过程见卷二·第 21 章（定理 21.11），此处径直调用，并将证明重心留给本定理新增的确定性 Pontryagin 极大值原理。

(2) 当 $\sigma\equiv 0$ 时，HJB 方程化为 $\partial_t V(t,x) + \inf_{u\in U}\{\ell(t,x,u) + b(t,x,u)^T \nabla_x V(t,x)\} = 0$。代入 $p = -\nabla_x V$，最小化 $\ell - p^T b$ 等价于最大化 $H(t,x,u,p) = p^T b - \ell$，且记 $F(t,x) \coloneqq \partial_t V(t,x) + \ell(t,x,u^*) + b(t,x,u^*)^T \nabla_x V(t,x)$。由 $F(t,x)\ge 0$ 且在 $x=x^*(t)$ 处取最小值 $0$，其关于 $x$ 的梯度在 $x^*(t)$ 处必为零：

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

即使 $V$ 不可微（如最优控制发生开关切换），Pontryagin 极大值原理借助针状变分仍作为必要条件成立，但它仅刻画平稳轨线而不能直接保证全局最优；相比之下，HJB 的非光滑情形则由卷二·第 17 章的粘性解理论处理。在线性动力学与二次代价这一经典特例中，值函数精确保持二次型，HJB 方程闭合为矩阵微分或递推方程。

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

由正定性及第一式得 $p_{12} = 1 + \sqrt{2}$；第三式给出 $p_{22} = \sqrt{2p_{12}+1} = \sqrt{3 + 2\sqrt{2}} = 1 + \sqrt{2}$；第二式给出 $p_{11} = (p_{12}-1)p_{22} = \sqrt{2}(1+\sqrt{2}) = 2 + \sqrt{2}$。因此最优反馈律为 $u^* = -(1+\sqrt{2})(\theta + \dot{\theta})$，闭环特征多项式为 $\lambda^2 + (1+\sqrt{2})\lambda + \sqrt{2} = 0$，两个特征值均为负实数（约 $-1.414$ 与 $-1.000$），成功镇定倒立摆。

> [!WARNING] 局部线性化镇定与全局非线性失效
> 例 14.4 的闭环特征值严格位于左半平面，仅保证真实非线性摆 $\ddot{\theta} = \sin\theta + u$ 在 $\theta=0$ 的某个局部吸引域内渐近稳定。当初始倾角过大（例如从下垂位置 $\theta=\pi$ 起摆）或执行器存在幅值饱和 $|u|\le u_{\max}$ 时，线性反馈律可能无法克服重力矩甚至引发发散，必须借助全局能量整形控制或基于轨迹优化的非线性模型预测控制（MPC）。

## 14.2 多臂老虎机：UCB、Thompson 采样与对抗 EXP3

当决策者不知道各动作的收益分布、且每轮仅能观测*所选动作*的标量回报（称为**老虎机反馈**，bandit feedback）时，系统退化为无状态但信息不完全的在线学习问题，核心矛盾变为探索与利用的精确量化。

> [!NOTE] 定义 14.5（随机与对抗多臂老虎机及遗憾分解）
> 设有 $K\ge 2$ 条臂、总时域 $T\ge K$。在每轮 $t=1,\dots,T$，算法根据历史 $\mathcal{F}_{t-1}$ 选择臂 $A_t\in\{1,\dots,K\}$。
>
> 1. **随机老虎机**：臂 $i$ 的回报独立同分布于支集在 $[0,1]$ 的未知分布 $\nu_i$，均值 $\mu_i$，记最优均值 $\mu^* \coloneqq \max_i \mu_i$ 与次优间隙 $\Delta_i \coloneqq \mu^* - \mu_i$。定义 $N_i(t) \coloneqq \sum_{s=1}^t \mathbf{1}_{\{A_s=i\}}$，则**期望遗憾**满足精确分解恒等式
>
> $$
> \operatorname{Regret}_T \coloneqq T\mu^* - \mathbb{E}\!\left[\sum_{t=1}^T X_t\right]
>     = \sum_{i=1}^K \Delta_i\,\mathbb{E}[N_i(T)]. \tag{14.6}
> $$
> 2. **盲对抗老虎机**：对手在博弈开始前预先固定全部损失矩阵 $(\ell_{t,i})_{t\le T, i\le K} \in [0,1]^{T\times K}$，算法每轮观测所选臂损失 $\ell_{t,A_t}$，期望遗憾定义为与事后最优单臂之差：
>
> $$
> \operatorname{Regret}_T^{\mathrm{adv}}
>     \coloneqq \mathbb{E}\!\left[\sum_{t=1}^T \ell_{t,A_t}\right] - \min_{1\le i\le K}\sum_{t=1}^T \ell_{t,i}.
> $$

随机环境中，面对不确定性保持乐观（optimism in the face of uncertainty）引导我们构造**置信上界**算法 `UCB1`：前 $K$ 轮各拉每臂一次；对 $t = K+1,\dots,T$，记 $\widehat{\mu}_i(t-1)$ 为臂 $i$ 截至第 $t-1$ 轮的经验均值，选择使置信上界最大的臂

$$
A_t \in \operatorname*{arg\,max}_{1\le i\le K}\left\{\widehat{\mu}_i(t-1) + \sqrt{\frac{2\ln t}{N_i(t-1)}}\right\}. \tag{14.7}
$$

下面的定理完整证明 `UCB1` 同时拥有对数阶实例依赖界与 $\widetilde{O}(\sqrt{KT})$ 极小极大界。

> [!IMPORTANT] 定理 14.6（UCB1 的实例依赖与极小极大遗憾界）
> 对任意回报取值于 $[0,1]$ 的 $K$ 臂随机老虎机与任意 $T\ge K$，规则 (14.7) 满足：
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

当事件 $\{A_t = i,\; N_i(t-1)\ge m\}$ 发生时，记 $s_1 = N_1(t-1)\in\{1,\dots,t-1\}$，$s = N_i(t-1)\in\{m,\dots,t-1\}$，由 (14.7) 必有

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

对 $s_1\in\{1,\dots,t-1\}$ 与 $s\in\{m,\dots,t-1\}$ 取并界，并对取值于 $[0,1]$ 的独立同分布样本应用 Hoeffding 不等式（第 15 章将给出完整证明：$\mathbb{P}(\widehat{\mu}_{j,r}-\mu_j\ge \varepsilon)\le e^{-2r\varepsilon^2}$），得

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

代入遗憾分解 (14.6) 即证 (1)。

(2) 任取阈值 $\Delta > 0$，将所有臂按 $\Delta_i \le \Delta$ 与 $\Delta_i > \Delta$ 拆分：

$$
\operatorname{Regret}_T
  = \sum_{i:\Delta_i\le \Delta}\Delta_i \mathbb{E}[N_i(T)] + \sum_{i:\Delta_i>\Delta}\Delta_i \mathbb{E}[N_i(T)]
  \le \Delta T + \frac{8K\ln T}{\Delta} + 2K,
$$

其中第一项利用 $\sum_i N_i(T) = T$，最后一项利用 $\Delta_i \le 1$。选取平衡阈值 $\Delta = \sqrt{\frac{8K\ln T}{T}}$，即得 $\operatorname{Regret}_T \le 4\sqrt{2KT\ln T} + 2K$。 $\blacksquare$

与确定性乐观索引 `UCB1` 并驾齐驱的是贝叶斯随机化策略——**Thompson 采样**：为每条臂的未知参数 $\theta_i$ 赋予先验分布，第 $t$ 轮从当前后验分布独立抽取样本 $\widetilde{\theta}_i(t)\sim \Pi_i(\cdot\mid\mathcal{F}_{t-1})$，直接选择抽样均值最大的臂 $A_t = \operatorname*{arg\,max}_i \mu(\widetilde{\theta}_i(t))$。例如 Bernoulli 臂配共轭 $\mathrm{Beta}(\alpha_i,\beta_i)$ 先验，成功则 $\alpha_i\gets\alpha_i+1$，失败则 $\beta_i\gets\beta_i+1$。

> [!IMPORTANT] 命题 14.7（Thompson 采样的后验概率匹配与贝叶斯遗憾分解）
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

**证明.** 条件于 $\mathcal{F}_{t-1}$，抽样参数 $\widetilde{\theta}(t)$ 与真实参数 $\theta$ 具有完全相同的后验分布 $\Pi(\cdot\mid\mathcal{F}_{t-1})$，故 $A_t = I^*(\widetilde{\theta}(t))$ 与 $I^* = I^*(\theta)$ 条件同分布。因而对任意 $\mathcal{F}_{t-1}$-可测函数 $U_t(\cdot)$，有 $\mathbb{E}[U_t(A_t)\mid\mathcal{F}_{t-1}] = \mathbb{E}[U_t(I^*)\mid\mathcal{F}_{t-1}]$。在 $\mu_{I^*} - \mu_{A_t}$ 中插入并减去 $U_t(I^*)$，再用全期望公式替换为 $U_t(A_t)$，累加 $t=1,\dots,T$ 即得恒等式。取 $U_t(i)$ 为 Hoeffding 置信上界立得贝叶斯遗憾亦为 $O(\sqrt{KT\ln T})$。 $\blacksquare$

当环境并非独立同分布、甚至由对手针对性地安排各臂损失时，确定性算法将面临根本性失效。

> [!IMPORTANT] 命题 14.8（确定性算法在盲对抗环境中的线性遗憾下界）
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
  w_{t+1,i} \coloneqq w_{t,i}\exp\bigl(-\eta\,\widehat{\ell}_{t,i}\bigr), \tag{14.8}
$$

其中 $\eta>0$ 为学习率。

> [!IMPORTANT] 定理 14.9（EXP3 对抗多臂老虎机遗憾界）
> 对任意盲对抗损失序列 $(\ell_{t,i})\in[0,1]^{T\times K}$ 与任意学习率 $\eta>0$，由式 (14.8) 定义的 EXP3 算法的期望遗憾满足
>
> $$
> \operatorname{Regret}_T^{\mathrm{adv}} \le \frac{\ln K}{\eta} + \frac{\eta K T}{2}.
> $$
>
> 特别地，取 $\eta = \sqrt{\frac{2\ln K}{K T}}$ 时，有 $\operatorname{Regret}_T^{\mathrm{adv}} \le \sqrt{2 K T \ln K}$。

**证明.** 第一步，考察总权重对数 $\ln(W_{T+1}/W_1)$ 的上下界。对任意固定比较臂 $i^*\in\{1,\dots,K\}$，因 $w_{1,i}=1$ 故 $W_1 = K$，且 $W_{T+1} \ge w_{T+1,i^*} = \exp\!\bigl(-\eta\sum_{t=1}^T \widehat{\ell}_{t,i^*}\bigr)$，从而得到确定性下界

$$
\ln\frac{W_{T+1}}{W_1}
  \ge -\eta\sum_{t=1}^T \widehat{\ell}_{t,i^*} - \ln K. \tag{14.9}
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

第二步，对 $t=1,\dots,T$ 裂项求和并与 (14.9) 合并，整理移项得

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

#### 例 14.10（有限时域中的探索净值：仅剩两步时的贝叶斯临界点）

设有两台 Bernoulli 机器：甲的成功率已知为 $p\in(0.5, 2/3)$；乙的未知成功率 $\theta\sim\mathrm{Uniform}(0,1)$ 在试验前抽定并保持不变。若仅剩 $1$ 步，乙的预测成功率为 $\frac{1}{2}<p$，必选甲。但若剩余 $2$ 步：

- 先选甲不提供关于 $\theta$ 的任何信息，第二步仍选甲，总期望回报为 $2p$；
- 先选乙以各 $\frac{1}{2}$ 概率成功或失败：成功后 $\theta\sim\mathrm{Beta}(2,1)$，预测成功率为 $\frac{2}{3}>p$，故第二步继续选乙；失败后 $\theta\sim\mathrm{Beta}(1,2)$，预测成功率为 $\frac{1}{3}<p$，故第二步改选甲。由此总期望回报为

$$
V_B = \frac{1}{2}\Bigl(1 + \frac{2}{3}\Bigr) + \frac{1}{2}(0 + p) = \frac{5}{6} + \frac{p}{2}.
$$

令 $V_B = 2p$ 解得临界值 $p^* = \frac{5}{9}\approx 0.5556$。当 $p=0.55 < 5/9$ 时，$V_B = \frac{133}{120}$ 严格优于 $2p = \frac{132}{120}$：首步探索付出的即时机会成本 $p - \frac{1}{2} = 0.05$，被第二步成功后带来的信息期权收益 $\frac{1}{2}(\frac{2}{3}-p) = \frac{7}{120}$ 严格覆盖。这精炼地揭示了贝叶斯动态规划（如 Gittins 指标与 Thompson 采样）中“信息本身具有现金价值”的本质。

## 14.3 MDP、Bellman 压缩性、值/策略迭代与策略梯度

当动作不仅影响即时奖励，还改变下一时刻的状态分布时，老虎机推广为 Markov 决策过程（MDP）。

> [!NOTE] 定义 14.11（有限折扣 MDP 与 Bellman 算子）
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

> [!IMPORTANT] 定理 14.12（Bellman $\gamma$-压缩性、值迭代与策略迭代收敛）
> 对任意有限折扣 MDP（$\gamma\in[0,1)$）：
>
> 1. **压缩与唯一不动点**：$T^\pi$ 与 $T$ 在无穷范数 $\|\cdot\|_\infty$ 下均为 $\gamma$-压缩算子；由 Banach 压缩映射定理（卷二·第 3 章），二者分别存在唯一不动点 $v^\pi$ 与最优值函数 $v^* = \max_\pi v^\pi$。
> 2. **值迭代停机与贪心策略误差界**：对任意近似值向量 $v\in{\mathbb{R}}^{|\mathcal{S}|}$，记其贪心策略为 $\pi_v(s)\in\operatorname*{arg\,max}_a\{r(s,a)+\gamma\sum_{s'}P(s'\mid s,a)v(s')\}$，则
>
> $$
> \|v - v^*\|_\infty \le \frac{\|T v - v\|_\infty}{1-\gamma},
>     \qquad
>     \|v^{\pi_v} - v^*\|_\infty \le \frac{2\gamma}{1-\gamma}\|v - v^*\|_\infty. \tag{14.10}
> $$
> 3. **策略迭代单调有限收敛**：从任意确定性策略 $\pi_0$ 出发，交替执行策略评价（解线性系统 $(I-\gamma P^{\pi_k})v^{\pi_k} = r^{\pi_k}$）与贪心改进（$\pi_{k+1} = \pi_{v^{\pi_k}}$），则逐坐标单调不降 $v^{\pi_{k+1}}\ge v^{\pi_k}$，且至多经有限步必收敛至全局最优策略 $\pi^*$。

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

(3) 由贪心定义 $T^{\pi_{k+1}} v^{\pi_k} = T v^{\pi_k} \ge T^{\pi_k} v^{\pi_k} = v^{\pi_k}$。重复应用保序算子 $T^{\pi_{k+1}}$ 得 $(T^{\pi_{k+1}})^m v^{\pi_k} \ge v^{\pi_k}$，令 $m\to\infty$ 即得 $v^{\pi_{k+1}} \ge v^{\pi_k}$。若 $v^{\pi_{k+1}} = v^{\pi_k}$，则 $T v^{\pi_k} = T^{\pi_{k+1}} v^{\pi_k} = T^{\pi_{k+1}} v^{\pi_{k+1}} = v^{\pi_{k+1}} = v^{\pi_k}$，由不动点唯一性必有 $v^{\pi_k}=v^*$。因有限确定性策略总数 $|\mathcal{A}|^{|\mathcal{S}|}$ 有限且严格改进不可循环，策略迭代必于有限步终止于最优解。 $\blacksquare$

当状态或动作空间庞大甚至连续时，显式维护值表不再可行，转向直接优化参数化可微策略 $\pi_\theta(a\mid s)$（$\theta\in{\mathbb{R}}^d$）。令目标函数为给定初始状态分布 $\rho_0$ 下的期望折扣回报 $J(\theta) \coloneqq \sum_s \rho_0(s) v^{\pi_\theta}(s)$。表面上看，$\nabla_\theta J(\theta)$ 似乎需要通过未知环境转移核 $P$ 对稳态状态分布求导，而下面这一定理直接消除了状态分布导数项。

> [!IMPORTANT] 定理 14.13（策略梯度定理与基线方差缩减）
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
>     \!\Bigl[\nabla_\theta \ln \pi_\theta(a\mid s)\,\bigl(q^{\pi_\theta}(s,a) - b(s)\bigr)\Bigr]. \tag{14.11}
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

两式相减即证 (14.11)。特别地，取基线 $b(s)=v^\pi(s)$ 时，$q^\pi(s,a)-v^\pi(s)$ 即为优势函数 $A^\pi(s,a)$，它在不引入偏差的前提下显著降低蒙特卡洛梯度估计的方差。 $\blacksquare$

当试图把值函数估计（时序差分 TD 学习）推广到函数逼近与离策略数据时，压缩映射保证不再成立，构成强化学习中最典型的数值失稳现象。

#### 例 14.14（Baird 星形反例与“死亡三角”TD 发散）

构造含 $7$ 个状态、$2$ 个动作（虚线与实线）的折扣 MDP，奖励处处为零（$r\equiv 0$），折扣因子 $\gamma=0.99$：

- **动力学与策略**：虚线动作等概率均匀跳至状态 $1,\dots,6$；实线动作确定性跳至状态 $7$。行为策略 $b$ 以概率 $\frac{6}{7}$ 选虚线、$\frac{1}{7}$ 选实线，从而采样平稳分布 $d_b$ 在全部 $7$ 个状态上均匀（各占 $\frac{1}{7}$）；目标策略 $\pi$ 始终选实线，故 $P^\pi$ 将任意状态均映至状态 $7$，其真实值函数恒为 $v^\pi \equiv 0$。
- **线性特征**：参数 $w\in{\mathbb{R}}^8$，特征矩阵 $\Phi\in{\mathbb{R}}^{7\times 8}$ 定义近似值为 $v_w(i) = 2w_i + w_8$（$i=1,\dots,6$）与 $v_w(7) = w_7 + 2w_8$。注意 $\Phi$ 行满秩，且 $w=0$ 精确表示真实值函数 $v^\pi\equiv 0$。

然而，在均匀采样分布 $D_b = \frac{1}{7}I_7$ 下执行期望半梯度 TD 更新（即沿 Bellman 误差方向仅对当前值求导而不对自举目标求导）

$$
w_{k+1} = w_k + \alpha\,\Phi^T D_b\bigl(\gamma P^\pi - I\bigr)\Phi\,w_k
  \eqqcolon (I + \alpha M)\,w_k,
$$

可以显式计算矩阵 $M = \Phi^T D_b(\gamma P^\pi - I)\Phi$ 的特征值。对向量 $u = (1,1,1,1,1,1,1,1)^T$（或 $w$ 在共享权重 $w_8$ 方向），因为 $v_w(7) = w_7 + 2w_8$ 中 $w_8$ 系数为 $2$，经 $\gamma P^\pi$ 回传给全部 $6$ 个上部状态后产生正向强化 $\gamma\cdot 2w_8$，而每个上部状态自身特征 $w_8$ 系数仅为 $1$。直接计算可知 $M$ 具有严格正实特征值 $\lambda_{\max}(M) \approx +0.2393 > 0$，因而对*任意正步长* $\alpha > 0$，迭代阵 $I+\alpha M$ 谱半径严格大于 $1$，参数向量 $\|w_k\|_2$ 必呈指数级发散至无穷大。

> [!WARNING] 死亡三角：离策略、自举与函数逼近不可兼得的稳定性
> 例 14.14 中的三个要素——**函数逼近**（跨状态共享参数 $w_8$）、**自举**（TD 以 $\gamma v_w(S')$ 作目标而非完整蒙特卡洛回报）与**离策略采样**（$D_b \neq D_\pi$）——合称**死亡三角**。三者缺一即可恢复稳定：若改为表格型（$\Phi=I$），Bellman 算子在 $\|\cdot\|_\infty$ 下严格压缩；若改为在策略平稳采样（$D_b = D_\pi$），习题 14.5 证明投影算子 $\Pi_{D_\pi} T^\pi$ 在 $\|\cdot\|_{D_\pi}$ 下保持 $\gamma$-压缩；若改用双时间尺度梯度 TD（如 TDC）直接极小化投影 Bellman 误差，亦可在离策略下恢复收敛。

## 14.4 数值镜像：倒立摆离散 LQR、老虎机遗憾与 Baird 反例

本节以纯 Python（NumPy / SciPy，固定随机种子）搭建三合一数值实验，系统验证本章全部核心定理与反例：

1. **倒立摆离散 LQR**：用矩阵指数对例 14.4 作零阶保持离散化（$\Delta t=0.05$），比较逆向 Riccati 递推 (14.4)（$N=300$）与代数 Riccati 求解器 `solve_discrete_are` 的一致性，核查闭环谱半径 $<1$ 及状态镇定；
2. **随机与对抗老虎机对比**：在 $4$ 臂随机 Bernoulli 环境与命题 14.8 构造的盲对抗环境下同台对比 `UCB1`、Beta–Bernoulli Thompson 采样与 `EXP3` 的累积遗憾；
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

实验结果从三个维度精确印证了本章理论：(1) 离散 LQR 逆向 Riccati 递推在 $300$ 步后与 DARE 精确解误差降至 $3.21\times 10^{-12}$，闭环谱半径为 $0.9512 < 1$，倒立摆偏差经 $120$ 步（$6\,\mathrm{s}$）缩至 $2.23\times 10^{-3}$；(2) 随机环境中，Thompson 采样（遗憾 $23.4$）与 `UCB1`（$87.0$）均显著优于保守对抗算法 `EXP3`（$116.8$）；而在盲对抗环境中，确定性 `UCB1` 恰好触及命题 14.8 的线性下界 $\frac{3}{4}T=2250.0$，而随机化 `EXP3` 的遗憾仅为 $3.0$，远低于理论最坏上界 $182.4$；(3) 维修 MDP 上值迭代收敛至 $10.0000$、策略梯度升至 $9.9938$（$p=0.9999$），而 Baird 反例中半梯度算子 $M$ 存在正特征值 $0.2393$，使 $\|w_k\|_2$ 仅在 $200$ 步内就从 $10.34$ 增至 $431.3$。

> [!NOTE] 多维视角与跨卷贯通：最优控制、在线学习与动态规划的统一
> 本章串联起经典控制论、统计在线学习与现代强化学习，并与全书前后章节构成深刻呼应：
>
> 1. **分析与随机微分方程接口**：HJB 方程是卷二·第 17 章粘性解理论与卷二·第 21 章 It\^o 随机控制的直接驱动源；Bellman 算子的 $\gamma$-压缩性是卷二·第 3 章 Banach 不动点定理的典范应用，并与本卷第 1 章不动点隐式微分构成紧密对偶。
> 2. **优化与对偶接口**：EXP3 算法的指数权重更新本质上是单纯形上带负熵正则的在线镜像下降（第 12 章），而 LQR 有限时域问题等价于带等式约束的严格凸二次规划（第 11 章），其协态变量 $p_t$ 正是动力学约束的 Lagrange 乘子。
> 3. **高维概率与采样接口**：`UCB1` 的置信区间推导直接依赖第 15 章的 Hoeffding 与亚高斯集中不等式；Thompson 采样在大规模非共轭后验下的高效实现，则有赖第 16 章的 MCMC 与 Langevin 变分推断算法。

## 本章习题

1. **14.1** **[基础]**  考虑标量连续时间 LQR 问题：$\dot{x} = a x + b u$（$b\neq 0$），目标为最小化 $\int_0^\infty (q x^2 + r u^2)\,\mathrm{d} t$（$q>0, r>0$）。写出连续代数 Riccati 方程，求出唯一正定稳定解 $P>0$、最优状态反馈律 $u^* = -Kx$ 与闭环特征值，并验证对 $a=b=q=r=1$ 的特例结果。
2. **14.2** **[基础]**  在有限折扣 MDP 中设 $\gamma = 0.95$。利用定理 14.12 的误差界，分别求出：（a）保证值函数误差 $\|v - v^*\|_\infty \le 0.01$ 所需的 Bellman 残差阈值 $\|Tv - v\|_\infty$；（b）保证由 $v$ 提取的贪心策略满足 $\|v^{\pi_v} - v^*\|_\infty \le 0.02$ 所需的残差阈值。
3. **14.3** **[进阶]**  设对抗老虎机某轮选择概率向量为 $p_t\in\Delta_K$（所有 $p_{t,i}>0$），损失向量 $\ell_t\in[0,1]^K$ 固定。证明重要性加权估计 $\widehat{\ell}_{t,i} = \mathbf{1}_{\{A_t=i\}}\ell_{t,i}/p_{t,i}$ 的无偏性，计算其精确条件方差 $\operatorname{Var}(\widehat{\ell}_{t,i}\mid\mathcal{F}_{t-1})$，并分析为何当 $p_{t,i}$ 极小时引入 $\gamma$-均匀探索混合 $p'_{t,i}=(1-\gamma)p_{t,i}+\gamma/K$ 能压制方差却引入 $O(\gamma)$ 偏差。
4. **14.4** **[进阶]**  对章首的维修 MDP（运行获利 $3$ 后终止，检修获利 $1$ 并留在本状态，折扣因子 $\gamma=0.9$），考虑参数化平稳策略：以概率 $p(\theta) = (1+e^{-\theta})^{-1}$ 选择检修、$1-p(\theta)$ 选择运行至停机。先直接求闭式值函数 $v(\theta)$ 及其导数 $\frac{\mathrm{d} v}{\mathrm{d}\theta}$，再在 $\theta=0$（即 $p=\frac{1}{2}$）处用定理 14.13 的式 (14.11) 逐项核对，验证两者精确相等。
5. **14.5** **[挑战]**  设固定平稳策略 $\pi$ 诱导的有限 Markov 链不可约且具有严格正平稳分布 $d^\pi$（即 $(d^\pi)^T P^\pi = (d^\pi)^T$，$d^\pi(s)>0$）。令 $D_\pi \coloneqq \operatorname{diag}(d^\pi)$，定义加权内积 $\langle u,v\rangle_{D_\pi} \coloneqq u^T D_\pi v$ 与范数 $\|u\|_{D_\pi} \coloneqq \sqrt{u^T D_\pi u}$。证明：（a）策略评价算子 $T^\pi$ 在 $\|\cdot\|_{D_\pi}$ 下为 $\gamma$-压缩；（b）若 $\Pi_{D_\pi}$ 是到线性子空间 $\mathcal{V}=\operatorname{range}(\Phi)$ 的 $D_\pi$-正交投影，则投影 Bellman 算子 $\Pi_{D_\pi} T^\pi$ 仍为 $\gamma$-压缩；（c）构造一个 $2$ 状态反例说明若将平稳权重 $d^\pi$ 换为非平稳离策略权重 $w$，则 $T^\pi$ 在 $\|\cdot\|_W$ 下可能扩张（从而解释 Baird 反例的深层根源）。
6. **14.6** **[编程]**  编写自包含 Python 程序完成两项定量对比：（a）在例 14.4 的连续倒立摆 LQR 中，将控制权重 $R$ 由 $1$ 增至 $4$，用 `scipy.linalg.solve_continuous_are` 核验 Riccati 残差、闭环特征值以及角度增益变为 $1+\frac{\sqrt{5}}{2}$ 的解析结论；（b）在例 14.14 的 Baird 反例上对比离策略半梯度 TD（发散）与残差梯度法（直接最小化均方 Bellman 误差 $\frac{1}{2}\|\Phi w - \gamma P^\pi\Phi w\|_{D_b}^2$）的权重范数演化，输出第 $0, 100, 400$ 步的 $\|w_k\|_2$ 与残差。
