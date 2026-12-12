# 第 20 章 深度学习与科学机器学习的数学理论

> [!TIP] 过参数化泛化机制与物理方程的神经算子化
> 在现代深度学习中，拥有数百万乃至数千亿参数的神经网络能够以零训练误差完全记住训练集，却依然在未见测试集上取得良好泛化——这与经典统计的偏差–方差 U 形权衡以及第 19 章的一致收敛直觉正面冲突。究竟是什么机制让梯度下降在无穷多个零误差插值解中选出了泛化良好的解？而在科学计算前沿，当我们试图用神经网络直接逼近偏微分方程（PDE）的解场乃至整个输入–解算子时，又如何从有限配点残差严格推出连续能量误差界，并实现跨网格分辨率的零样本泛化？
>
> 作为全卷的收官之章，本章融合优化动力学、随机矩阵谱论、Wasserstein 梯度流与数值 PDE 稳定性理论，系统讨论深度学习与科学机器学习的三项核心理论：
>
> 1. **宽度极限与特征学习**：对比神经切线核（NTK）惰性区与平均场 Wasserstein 梯度流区，严格证明无限宽 NTK 的核冻结与指数收敛，并以最大更新参数化（$\mu$P）标定跨宽度一致的特征演化尺度；
> 2. **隐式偏置与双下降**：证明线性插值的最小范数隐式偏置与逻辑/指数损失的最大间隔隐式偏置，推导无岭回归在 $p/n\to 1$ 处的精确方差发散公式，阐明双下降尖峰与良性过拟合的谱机理；
> 3. **物理信息学习与神经算子**：建立椭圆 PDE 上 PINN 的稳定性–求积误差分解定理，剖析高频谱偏置陷阱，并形式化 DeepONet 与 Fourier 神经算子（FNO）的分辨率无关算子学习结构。

## 20.1 神经切线核（NTK）、平均场极限与最大更新参数化

设参数化神经网络 $f_\theta:{\mathbb{R}}^d\to{\mathbb{R}}$（参数 $\theta\in{\mathbb{R}}^P$）在训练集 $\{(x_i,y_i)\}_{i=1}^n$ 上最小化经验平方损失 $L(\theta)\coloneqq\frac{1}{2}\|f_\theta(X)-y\|_2^2$，其中 $f_\theta(X)\coloneqq(f_\theta(x_1),\dots,f_\theta(x_n))^T\in{\mathbb{R}}^n$。将动力学从庞大的参数空间投影至 $n$ 维输出空间，核心对象便是神经切线核。

> [!NOTE] 定义 20.1（梯度流与经验神经切线核（NTK））
> 记网络输出关于参数的 Jacobian 矩阵为 $J_\theta \coloneqq \partial_\theta f_\theta(X)\in{\mathbb{R}}^{n\times P}$，残差向量为 $r(t)\coloneqq f_{\theta(t)}(X)-y$。定义**经验神经切线核**（NTK）及其 Gram 矩阵为
>
> $$
> k_\theta(x,x') \coloneqq \bigl\langle \nabla_\theta f_\theta(x),\, \nabla_\theta f_\theta(x')\bigr\rangle,
>   \qquad
>   K_\theta \coloneqq J_\theta J_\theta^T \in {\mathbb{R}}^{n\times n}. \tag{20.1}
> $$
>
> 沿连续时间**梯度流** $\dot\theta(t) = -\nabla_\theta L(\theta(t)) = -J_{\theta(t)}^T r(t)$，由链式法则立得输出残差的封闭演化方程：
>
> $$
> \dot{r}(t) = J_{\theta(t)}\dot\theta(t) = -K_{\theta(t)}\, r(t). \tag{20.2}
> $$

矩阵 $K_\theta = J_\theta J_\theta^T$ 恒为对称半正定。如果 $K_{\theta(t)}$ 在训练过程中几乎不变（被“冻结”在初值 $K_{\theta(0)}$），非线性神经网络的训练就退化为在固定核 $K_{\theta(0)}$ 上的线性核岭/核梯度回归。下面定理严格揭示：在标准 $m^{-1/2}$ 初始化缩放下，只要隐层宽度 $m\to\infty$，核冻结必然发生。

> [!IMPORTANT] 定理 20.2（无限宽两层网络 NTK 冻结与指数收敛）
> 考察固定外层符号权重 $a_j\in\{-1,+1\}$、仅训练隐藏权重 $W=[w_1,\dots,w_m]\in{\mathbb{R}}^{d\times m}$ 的两层网络（采用 NTK 标度）：
>
> $$
> f_W(x) \coloneqq \frac{1}{\sqrt{m}}\sum_{j=1}^m a_j\,\sigma(w_j^T x),
> $$
>
> 其中激活函数 $\sigma\in C^2({\mathbb{R}})$ 满足 $|\sigma'(z)|\le B_1,\, |\sigma''(z)|\le B_2$，输入满足 $\|x_i\|_2\le 1$（$i=1,\dots,n$）。设初始核矩阵满足最小特征值下界 $\lambda_{\min}(K_{W(0)}) \ge 2\lambda_0 > 0$。则：
>
> 1. 在任意区间 $[0,T]$ 上，只要保持 $\lambda_{\min}(K_{W(t)})\ge \lambda_0$，残差必按指数速率衰减：$\|r(t)\|_2 \le e^{-\lambda_0 t}\|r(0)\|_2$；
> 2. 只要宽度满足 $m > \bigl(\frac{2 n^{3/2} B_1^2 B_2 \|r(0)\|_2}{\lambda_0^2}\bigr)^2$，则对*所有时间* $t\ge 0$ 同时成立：每个神经元位移被压制在微观尺度
>
> $$
> \|w_j(t) - w_j(0)\|_2 \le \frac{\sqrt{n}\, B_1 \|r(0)\|_2}{\lambda_0\sqrt{m}} = O(m^{-1/2}), \tag{20.3}
> $$
>
>   核漂移满足 $\|K_{W(t)} - K_{W(0)}\|_F \le \frac{2 n^{3/2} B_1^2 B_2 \|r(0)\|_2}{\lambda_0\sqrt{m}} = O(m^{-1/2}) < \lambda_0$，从而全局指数收敛 $\|r(t)\|_2 \le e^{-\lambda_0 t}\|r(0)\|_2 \to 0$ 对一切 $t\ge 0$ 无条件成立。

**证明.** (1) 对半范数平方 $\frac{1}{2}\|r(t)\|_2^2$ 求导并代入 (20.2) 与 Rayleigh 商下界：

$$
\frac{\mathrm{d}}{\mathrm{d} t}\left(\frac{1}{2}\|r(t)\|_2^2\right)
  = r(t)^T \dot{r}(t)
  = -r(t)^T K_{W(t)} r(t)
  \le -\lambda_0 \|r(t)\|_2^2.
$$

由 Gronwall 引理立得 $\|r(t)\|_2^2 \le e^{-2\lambda_0 t}\|r(0)\|_2^2$，开方即得 $\|r(t)\|_2 \le e^{-\lambda_0 t}\|r(0)\|_2$。

(2) 定义停时 $T^* \coloneqq \inf\{t\ge 0 : \lambda_{\min}(K_{W(t)}) \le \lambda_0\}$（由连续性 $T^*>0$）。对任意 $t\in[0,T^*]$，第 $j$ 个神经元的梯度为 $\nabla_{w_j} L(W) = \frac{a_j}{\sqrt{m}}\sum_{i=1}^n r_i \sigma'(w_j^T x_i) x_i$。由 Cauchy–Schwarz 不等式与 $\|x_i\|_2\le 1$，

$$
\|\dot{w}_j(s)\|_2
  \le \frac{1}{\sqrt{m}}\sum_{i=1}^n |r_i(s)|\, B_1
  \le \frac{\sqrt{n}\, B_1}{\sqrt{m}}\|r(s)\|_2
  \le \frac{\sqrt{n}\, B_1}{\sqrt{m}} e^{-\lambda_0 s}\|r(0)\|_2.
$$

从 $0$ 到 $t$ 积分立得位移界 (20.3)：

$$
\|w_j(t)-w_j(0)\|_2
  \le \int_0^t \|\dot{w}_j(s)\|_2\,\mathrm{d} s
  \le \frac{\sqrt{n}\, B_1 \|r(0)\|_2}{\lambda_0\sqrt{m}} \eqqcolon R_m.
$$

其次估计核漂移：由于 $(K_W)_{ik} = \frac{1}{m}\sum_{j=1}^m \sigma'(w_j^T x_i)\sigma'(w_j^T x_k) x_i^T x_k$，对任意 $(i,k)$，由 $|\sigma'(u)\sigma'(v) - \sigma'(u_0)\sigma'(v_0)| \le B_1 B_2(|u-u_0| + |v-v_0|)$ 及 $|(w_j(t)-w_j(0))^T x_i| \le R_m$，有

$$
\bigl|(K_{W(t)})_{ik} - (K_{W(0)})_{ik}\bigr|
  \le \frac{1}{m}\sum_{j=1}^m 2 B_1 B_2 R_m = 2 B_1 B_2 R_m.
$$

对 $n^2$ 个元素求 Frobenius 范数即得

$$
\|K_{W(t)} - K_{W(0)}\|_2
  \le \|K_{W(t)} - K_{W(0)}\|_F
  \le 2 n B_1 B_2 R_m
  = \frac{2 n^{3/2} B_1^2 B_2 \|r(0)\|_2}{\lambda_0\sqrt{m}}
  < \lambda_0.
$$

由 Weyl 特征值微扰定理立得 $\lambda_{\min}(K_{W(t)}) \ge 2\lambda_0 - \|K_{W(t)}-K_{W(0)}\|_2 > \lambda_0$，与 $T^*<\infty$ 处 $\lambda_{\min}(K_{W(T^*)})=\lambda_0$ 矛盾。故必有 $T^*=+\infty$，全部估计对一切 $t\ge 0$ 恒成立。 $\blacksquare$

当 $m\to\infty$ 时，定理 20.2 虽保证了非凸网络的全局零误差收敛，却带来结构性局限：每个神经元仅偏移 $O(m^{-1/2})$，模型被限制在初始一阶 Taylor 展开的线性核空间中——称为**惰性训练**（lazy training），无法实现非线性的**特征学习**。如何让宽网络在 $m\to\infty$ 极限下仍发生 $O(1)$ 的宏观特征演化？答案在于改变缩放幂次，进入**平均场极限**与**最大更新参数化**（$\mu$P）。

> [!NOTE] 定义 20.3（平均场极限、Wasserstein 梯度流与 $\mu$P）
> 1. **平均场参数化**：将两层网络的输出缩放由 $m^{-1/2}$ 改为经验平均 $1/m$：
>
> $$
> f(\rho; x) \coloneqq \frac{1}{m}\sum_{j=1}^m \Phi(x; \omega_j) = \int \Phi(x; \omega)\,\mathrm{d}\rho(\omega),
>     \qquad \rho = \frac{1}{m}\sum_{j=1}^m \delta_{\omega_j}, \tag{20.4}
> $$
>
>   其中 $\omega_j=(a_j,w_j)\in{\mathbb{R}}^{d+1}$ 为粒子参数，$\Phi(x;\omega)=a\sigma(w^T x)$。对风险泛函 $\mathcal{L}(\rho)\coloneqq\frac{1}{2}\mathbb{E}_{(X,Y)}[(f(\rho;X)-Y)^2]$，沿按宽度放大 $m$ 倍学习率的梯度流 $\dot\omega_j = -m\nabla_{\omega_j}\mathcal{L}(\rho_t)$ 演化，每个粒子受力为 $-\nabla_\omega \psi(\rho_t;\omega_j)$，其中欧氏第一变分为 $\psi(\rho;\omega) \coloneqq \frac{\delta\mathcal{L}}{\delta\rho}(\rho)(\omega) = \mathbb{E}[(f(\rho;X)-Y)\Phi(X;\omega)]$。
> 2. **最大更新参数化**（$\mu$P）：对深层宽度为 $m$ 的多层网络，按层分别设定初始化方差、乘子与学习率的宽度幂次（如输入层初始化 $O(1)$、学习率 $O(1)$；隐藏层初始化方差 $O(m^{-1})$、学习率 $O(m^{-1})$；输出层初始化方差 $O(m^{-2})$ 或 $O(m^{-1})$ 加 $1/m$ 输出乘子），使所有中间层的激活值与单步特征更新 $\Delta h_\ell$ 在 $m\to\infty$ 极限下同时保持 $\Theta(1)$ 非退化量级，避免 NTK 惰性退化或梯度爆炸。

> [!IMPORTANT] 命题 20.4（平均场粒子动力学与 Wasserstein 梯度流等价性）
> 在定义 20.3 的平均场标度下，经验参数分布 $\rho_t^{(m)} \coloneqq \frac{1}{m}\sum_{j=1}^m \delta_{\omega_j(t)}$ 在分布（弱）意义下精确满足风险泛函 $\mathcal{L}(\rho)$ 的第 17 章 Wasserstein 梯度流方程：
>
> $$
> \partial_t \rho_t = \operatorname{div}_\omega\!\left(\rho_t\,\nabla_\omega \frac{\delta\mathcal{L}}{\delta\rho}(\rho_t)\right), \tag{20.5}
> $$
>
> 且当 $m\to\infty$ 时，若初始粒子独立同分布于 $\rho_0$，则 $\rho_t^{(m)}$ 弱收敛至确定性 PDE (20.5) 的解 $\rho_t$，每个神经元在有限时间内发生 $\Theta(1)$ 宏观位移并沿负泛函梯度方向重塑特征表示。

**证明.** 由 $\mathcal{L}(\rho^{(m)}) = \frac{1}{2}\mathbb{E}\bigl[(\frac{1}{m}\sum_{k=1}^m \Phi(X;\omega_k) - Y)^2\bigr]$，直接求偏导得 $\nabla_{\omega_j}\mathcal{L}(\rho^{(m)}) = \frac{1}{m}\mathbb{E}[(f(\rho^{(m)};X)-Y)\nabla_\omega\Phi(X;\omega_j)] = \frac{1}{m}\nabla_\omega\psi(\rho^{(m)};\omega_j)$。乘以时间缩放因子 $m$，粒子常微分方程化为 $\dot\omega_j(t) = -\nabla_\omega\psi(\rho_t^{(m)};\omega_j(t))$。对任意光滑紧支检验函数 $\zeta\in C_c^\infty({\mathbb{R}}^{d+1})$，计算配对导数：

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t}\int \zeta(\omega)\,\mathrm{d}\rho_t^{(m)}(\omega)
  &= \frac{1}{m}\sum_{j=1}^m \bigl\langle\nabla\zeta(\omega_j(t)),\, \dot\omega_j(t)\bigr\rangle \\
  &= -\int \bigl\langle\nabla\zeta(\omega),\, \nabla_\omega\psi(\rho_t^{(m)};\omega)\bigr\rangle\,\mathrm{d}\rho_t^{(m)}(\omega),
\end{aligned}
$$

这恰是连续性方程 $\partial_t\rho_t^{(m)} + \operatorname{div}_\omega\bigl(\rho_t^{(m)}(-\nabla_\omega\psi)\bigr) = 0$（即 (20.5)）的弱形式。由于 $v_t(\omega)=-\nabla_\omega\psi(\rho_t;\omega)$ 量级为 $O(1)$（不含 $m^{-1/2}$ 衰减），粒子发生宏观位移并实现非线性特征学习。 $\blacksquare$

从两层推广至深度为 $L$、宽度为 $m$ 的全连接网络 $h^{(\ell+1)} = W^{(\ell+1)}\sigma(h^{(\ell)}) + b^{(\ell+1)}$，能否在初始化避免信号指数衰减或爆炸，同时在训练中兼顾特征学习，完全取决于各层初始化方差与学习率的宽度幂次匹配。

> [!IMPORTANT] 命题 20.5（深层网络前向方差传播与临界初始化）
> 设第 $\ell$ 层权重独立初始化为 $W_{ij}^{(\ell)}\sim\mathcal{N}(0, \sigma_w^2/m)$、偏置 $b_i^{(\ell)}\sim\mathcal{N}(0, \sigma_b^2)$。在无限宽极限 $m\to\infty$ 下，由中心极限定理，各隐层预激活分量渐近独立同分布于 $\mathcal{N}(0, q^{(\ell)})$，其方差满足确定性递推：
>
> $$
> q^{(\ell+1)} = \sigma_w^2\,\mathbb{E}_{Z\sim\mathcal{N}(0,1)}\!\left[\sigma\!\left(\sqrt{q^{(\ell)}}\,Z\right)^2\right] + \sigma_b^2. \tag{20.6}
> $$
>
> 特别地，对 ReLU 激活 $\sigma(z)=\max(0,z)$（$\sigma_b=0$），因 $\mathbb{E}[(Z)_+^2]=\frac{1}{2}$，递推化为 $q^{(\ell+1)} = \frac{\sigma_w^2}{2}q^{(\ell)}$，唯一非退化临界初始化方差为 $\sigma_w^2 = 2$（即 He 初始化）；若再按 $\mu$P 规则将输出层权重方差缩至 $O(m^{-2})$ 并将隐藏层学习率取为 $\Theta(m^{-1})$、输入层学习率取为 $\Theta(1)$，则全部隐层激活变动 $\Delta h^{(\ell)} = \Theta(1)$ 在任意深度与宽度下皆实现稳定特征学习。

**证明.** 条件于第 $\ell$ 层预激活 $h^{(\ell)}\in{\mathbb{R}}^m$，第 $\ell+1$ 层分量 $h_i^{(\ell+1)} = \sum_{j=1}^m W_{ij}^{(\ell+1)}\sigma(h_j^{(\ell)}) + b_i^{(\ell+1)}$ 为条件零均值高斯变量，其条件方差为 $\frac{\sigma_w^2}{m}\sum_{j=1}^m \sigma(h_j^{(\ell)})^2 + \sigma_b^2$。当 $m\to\infty$ 时，由大数定律该经验均值几乎必然收敛至 $\sigma_w^2\mathbb{E}[\sigma(\sqrt{q^{(\ell)}}Z)^2] + \sigma_b^2$，即得 (20.6)。对 ReLU 激活，由标准正态对称性 $\mathbb{E}[\max(0,Z)^2] = \frac{1}{2}\mathbb{E}[Z^2] = \frac{1}{2}$，故 $\sigma_w^2=2$ 为方差既不指数爆炸也不指数消逝的唯一临界点。 $\blacksquare$

#### 例 20.6（反例：NTK 惰性区的特征学习盲区与正齐次尺度效应）

(1) **单一指标函数的维数灾难**：设高维输入 $x\sim\mathcal{N}(0,I_d)$，目标为低维单指标函数 $f^*(x) = (u^T x)^k$（$u\in S^{d-1}$ 未知，$k\ge 2$）。旋转不变的固定无限宽 NTK 核只能用全体 $k$ 阶球谐多项式展开 $f^*$，对应特征值规模为 $\Theta(d^{-k})$，故核岭回归需要 $n=\Omega(d^k)$ 样本才能学会 $f^*$；相反，平均场 / $\mu$P 特征学习网络可在训练中令神经元权重 $w_j$ 主动对齐真实方向 $u$，将样本复杂度从 $d^k$ 降至 $O(d)$。
(2) **单神经元重参数化与核尺度**：考察 $f_{a,b}(x)=a\max(0,bx)$ 在单样本 $(x,y)=(2,1)$ 上。对参数 $(1,1)$ 与 $(1/4,4)$，两者预测函数在全实轴完全一致，但单点 NTK $K=4(a^2+b^2)$ 分别为 $8$ 与 $64.25$。用同一学习率 $\eta=0.05$ 做欧氏梯度更新，前者满足 $\eta < 2/K=0.25$ 稳定收敛，后者违背 $2/64.25\approx 0.031$ 立刻震荡发散。

## 20.2 过参数化泛化：隐式偏置、双下降与良性过拟合

当参数维数 $p$ 超过样本数 $n$ 时，存在一个 $(p-n)$ 维仿射子空间上的无穷多解均达到零经验损失。梯度下降为何不选出一个泛化极差的插值解？答案在于算法本身的**隐式偏置**（implicit bias）。

> [!IMPORTANT] 定理 20.7（梯度下降的最小范数与最大间隔隐式偏置）
> 1. **回归最小范数偏置**：设欠定线性系统 $Xw=y$（$X\in{\mathbb{R}}^{n\times p},\,y\in\operatorname{range}(X)$）。从 $w^{(0)}=0$ 出发对 $\frac{1}{2}\|Xw-y\|_2^2$ 执行梯度下降 $w^{(k+1)}=w^{(k)}-\eta X^T(Xw^{(k)}-y)$（$0<\eta<2/\|X\|_2^2$），则 $w^{(k)}$ 收敛至唯一最小欧氏范数插值解 $w^\dagger = \operatorname*{arg\,min}_{Xw=y}\|w\|_2$。
> 2. **分类最大间隔偏置**：设二分类数据 $\{(x_i,y_i)\}_{i=1}^n$（$y_i\in\{\pm 1\}$）线性可分，记最大几何间隔与唯一最大间隔单位方向为
>
> $$
> \gamma^* \coloneqq \max_{\|u\|_2=1}\min_{1\le i\le n} y_i x_i^T u > 0,
>     \qquad
>     u^* \coloneqq \operatorname*{arg\,max}_{\|u\|_2=1}\min_{1\le i\le n} y_i x_i^T u.
> $$
>
>   考虑对数指数损失 $G(w) \coloneqq \log\bigl(\frac{1}{n}\sum_{i=1}^n e^{-y_i x_i^T w}\bigr)$（大间隔渐近等价于逻辑回归损失）的梯度流 $\dot{w}(t) = -\nabla G(w(t))$。则参数范数发散 $\|w(t)\|_2\to\infty$，且其归一化方向收敛至**最大间隔分类器**：
>
> $$
> \lim_{t\to\infty}\min_{1\le i\le n} y_i x_i^T \frac{w(t)}{\|w(t)\|_2} = \gamma^*,
>     \qquad
>     \lim_{t\to\infty}\frac{w(t)}{\|w(t)\|_2} = u^*. \tag{20.7}
> $$

**证明.** (1) 作薄奇异值分解 $X = U\Sigma V^T$（仅保留正奇异值 $\sigma_j>0$）。每步更新增量落入 $\operatorname{range}(X^T)=\operatorname{range}(V)$，由 $w^{(0)}=0$ 归纳知 $w^{(k)}\in\operatorname{range}(V)$ 恒与 $\ker(X)$ 正交。沿第 $j$ 个右奇异向量坐标 $c_j^{(k)}\coloneqq v_j^T w^{(k)}$ 满足 $c_j^{(k+1)}=(1-\eta\sigma_j^2)c_j^{(k)}+\eta\sigma_j u_j^T y$。因 $|1-\eta\sigma_j^2|<1$，迭代线性收敛至 $c_j^*=u_j^T y/\sigma_j$，即 $w^\infty = V\Sigma^{-1}U^T y$ 满足 $Xw^\infty=UU^T y=y$。任一其他插值解皆形如 $w^\infty + h$（$h\in\ker X\perp w^\infty$），由勾股定理 $\|w^\infty+h\|_2^2 = \|w^\infty\|_2^2 + \|h\|_2^2$ 即证唯一最小范数性。

(2) 计算梯度 $\nabla G(w) = -\sum_{i=1}^n \alpha_i(w) y_i x_i$，其中软最大权重 $\alpha_i(w) \coloneqq \frac{e^{-y_i x_i^T w}}{\sum_j e^{-y_j x_j^T w}} > 0$ 且 $\sum_{i=1}^n\alpha_i(w)=1$。利用最大间隔单位向量 $u^*$ 与 Cauchy–Schwarz 不等式得梯度范数一致正下界：

$$
\|\nabla G(w)\|_2
  \ge \bigl\langle -\nabla G(w),\, u^*\bigr\rangle
  = \sum_{i=1}^n \alpha_i(w)\,(y_i x_i^T u^*)
  \ge \gamma^* > 0. \tag{20.8}
$$

再由 Log-Sum-Exp 夹逼恒等式 $\max_i z_i - \log n \le \log(\frac{1}{n}\sum_i e^{z_i}) \le \max_i z_i$（取 $z_i=-y_i x_i^T w$），有 $-\log n - \min_i y_i x_i^T w \le G(w) \le -\min_i y_i x_i^T w$。沿梯度流 $\frac{\mathrm{d}}{\mathrm{d} t}G(w(t)) = -\|\nabla G(w(t))\|_2^2$，积分并应用 (20.8) 得

$$
\begin{aligned}
\min_{1\le i\le n} y_i x_i^T w(t)
  &\ge -G(w(t)) - \log n
   = -G(w(0)) - \log n + \int_0^t \|\nabla G(w(s))\|_2^2\,\mathrm{d} s \\
  &\ge \gamma^* \int_0^t \|\nabla G(w(s))\|_2\,\mathrm{d} s - C_0
   \ge (\gamma^*)^2 t - C_0,
\end{aligned}
$$

其中 $C_0 \coloneqq G(w(0)) + \log n$。由此 $\min_i y_i x_i^T w(t)\to +\infty$，从而 $\|w(t)\|_2\to +\infty$。另一方面，由三角不等式（速度积分为弧长上界），

$$
\|w(t)\|_2 \le \|w(0)\|_2 + \int_0^t \|\dot{w}(s)\|_2\,\mathrm{d} s
  = \|w(0)\|_2 + \int_0^t \|\nabla G(w(s))\|_2\,\mathrm{d} s.
$$

两式相除并令 $t\to\infty$（记 $L(t)\coloneqq\int_0^t\|\nabla G(w(s))\|_2\,\mathrm{d} s \ge \gamma^* t\to\infty$）：

$$
\gamma^*
  \ge \min_{1\le i\le n} y_i x_i^T \frac{w(t)}{\|w(t)\|_2}
  \ge \frac{\gamma^* L(t) - C_0}{\|w(0)\|_2 + L(t)}
  \xrightarrow{t\to\infty} \gamma^*.
$$

由于硬间隔最大化问题在单位球面上由严格凸性（等价于 $\min_{y_i x_i^T w\ge 1}\frac{1}{2}\|w\|_2^2$）存在唯一最大间隔方向 $u^*$，紧致性立刻迫使 $\frac{w(t)}{\|w(t)\|_2}\to u^*$，证毕。 $\blacksquare$

当带噪声的回归模型沿着参数维数 $p$ 穿越插值阈值 $p=n$ 时，最小范数插值解的测试风险呈现出违背传统直觉的**双下降**（double descent）曲线：在欠参数区先降后升，在 $p=n$ 处出现发散峰，进入过参数区 $p>n$ 后则再度下降。下面的精确计算完整揭示了其随机矩阵机理。

> [!IMPORTANT] 定理 20.8（无岭最小范数插值的精确双下降与 $p/n\to 1$ 方差发散）
> 设设计矩阵 $X\in{\mathbb{R}}^{n\times p}$ 的元素独立同分布于 $\mathcal{N}(0,1)$，观测模型为 $y = X\theta^* + \xi$（噪声 $\xi\sim\mathcal{N}(0,\sigma^2 I_n)$ 独立于 $X$）。记最小 $\ell_2$ 范数插值/最小二乘估计为 $\widehat\theta \coloneqq X^\dagger y$，其在独立新样本 $x_{\mathrm{new}}\sim\mathcal{N}(0,I_p)$ 上的期望超额预测风险为 $R(\widehat\theta) \coloneqq \mathbb{E}_{X,\xi}\|\widehat\theta - \theta^*\|_2^2$。则：
>
> $$
> R(\widehat\theta) = \begin{cases}
>     \displaystyle \sigma^2 \frac{p}{n - p - 1}, & p \le n - 2\quad\text{（欠参数区）}, \\[9pt]
>     \displaystyle +\infty, & |p - n| \le 1\quad\text{（插值发散阈值）}, \\[6pt]
>     \displaystyle \|\theta^*\|_2^2\!\left(1 - \frac{n}{p}\right) + \sigma^2 \frac{n}{p - n - 1}, & p \ge n + 2\quad\text{（过参数区）}.
>   \end{cases} \tag{20.9}
> $$
>
> 进一步，若改用岭回归 $\widehat\theta_\lambda = (X^T X + \lambda I_p)^{-1} X^T y$（$\lambda>0$），给定 $X$（正奇异值 $\sigma_j$），方差项由 $\sigma^2\sum_j \sigma_j^{-2}$ 平滑为 $\sigma^2\sum_j \frac{\sigma_j^2}{(\sigma_j^2+\lambda)^2} \le \frac{\sigma^2\min(n,p)}{4\lambda}$，从而消除了 $p=n$ 处的奇异尖峰。

**证明.** 利用第 15 章高斯矩阵几乎必然行/列满秩性质，分两区计算期望风险（由 $\mathbb{E}[\xi]=0$，偏差与方差交叉项为 $0$）。

**欠参数区（$p\le n-2$）**：$\widehat\theta = (X^T X)^{-1}X^T y = \theta^* + (X^T X)^{-1}X^T\xi$ 无偏，故风险纯为方差：

$$
R(\widehat\theta) = \sigma^2 \mathbb{E}\bigl[\operatorname{Tr}\bigl((X^T X)^{-1}\bigr)\bigr].
$$

计算逆 Wishart 矩阵 $(X^T X)^{-1}$ 的第 $j$ 个对角元：由分块矩阵求逆公式，$[(X^T X)^{-1}]_{jj} = \|P_{\perp,-j} X_{\cdot j}\|_2^{-2}$，其中 $P_{\perp,-j}$ 是向其余 $p-1$ 列正交补空间（维数为 $n-(p-1)=n-p+1$）的正交投影。因 $X_{\cdot j}\sim\mathcal{N}(0,I_n)$ 独立于其余列，由旋转不变性知 $\|P_{\perp,-j} X_{\cdot j}\|_2^2 \sim \chi_{n-p+1}^2$。利用第 18 章的逆卡方期望公式 $\mathbb{E}[\chi_k^{-2}] = \frac{1}{k-2}$（$k>2$），令 $k=n-p+1\ge 3$ 得每个对角元期望为 $\frac{1}{n-p-1}$，对 $j=1,\dots,p$ 求和即得 $\sigma^2\frac{p}{n-p-1}$。

**过参数区（$p\ge n+2$）**：$\widehat\theta = X^T(X X^T)^{-1}(X\theta^* + \xi) = P_X\theta^* + X^T(XX^T)^{-1}\xi$，其中 $P_X \coloneqq X^T(XX^T)^{-1}X$ 是向 $X$ 的 $n$ 维行空间的正交投影。方差项为

$$
\sigma^2 \mathbb{E}\bigl[\operatorname{Tr}\bigl(X^T(XX^T)^{-2}X\bigr)\bigr]
  = \sigma^2 \mathbb{E}\bigl[\operatorname{Tr}\bigl((XX^T)^{-1}\bigr)\bigr]
  = \sigma^2\frac{n}{p - n - 1}
$$

（行列对称互换 $n$ 与 $p$）。偏差项为 $\mathbb{E}[\|(I_p - P_X)\theta^*\|_2^2] = \|\theta^*\|_2^2 - \mathbb{E}[(\theta^*)^T P_X \theta^*]$。因 $X$ 分布右正交不变，随机投影阵 $\mathbb{E}[P_X]$ 与一切正交矩阵交换，必为标量阵 $c I_p$；两端取迹得 $p c = \mathbb{E}[\operatorname{Tr}(P_X)] = n$，故 $c = \frac{n}{p}$，即偏差项精确为 $\|\theta^*\|_2^2(1-\frac{n}{p})$。

当 $|p-n|\le 1$ 时，$k = |p-n|+1\le 2$ 使 $\mathbb{E}[\chi_k^{-2}]=+\infty$，导致插值阈值处方差发散。最后，岭回归估计噪声项为 $V\operatorname{diag}(\frac{\sigma_j}{\sigma_j^2+\lambda})U^T\xi$，条件方差为 $\sigma^2\sum_j \frac{\sigma_j^2}{(\sigma_j^2+\lambda)^2}$；由均值不等式 $\sigma_j^2+\lambda \ge 2\sqrt{\lambda}\sigma_j$，每一项均一致有界于 $\frac{1}{4\lambda}$，尖峰随之消失。 $\blacksquare$

在定理 20.8 的各向同性设计下，当 $p\to\infty$ 时方差虽趋于 $0$，但偏差 $\|\theta^*\|_2^2(1-n/p)\to\|\theta^*\|_2^2$ 并不消失。那么，何时才能在*零训练误差插值噪声*的同时，让偏差与方差*双双趋于零*（即**良性过拟合**）？

> [!IMPORTANT] 命题 20.9（良性过拟合的协方差有效秩谱机理）
> 设高维输入 $x\sim\mathcal{N}(0,\Sigma)$，协方差特征值按降序排为 $\lambda_1\ge \lambda_2\ge\cdots\ge 0$。对截断指标 $k < n$，定义尾部有效秩 $r_k(\Sigma) \coloneqq \frac{\sum_{j>k}\lambda_j}{\lambda_{k+1}}$ 与 $R_k(\Sigma) \coloneqq \frac{(\sum_{j>k}\lambda_j)^2}{\sum_{j>k}\lambda_j^2}$。高维最小范数插值器实现**良性过拟合**（即 $R(\widehat\theta)\to 0$ 而训练残差恒为 $0$）的几何条件为：存在低维信号子空间 $k\ll n$，使前 $k$ 个大特征值承载真实信号（保证低偏差），同时尾空间具有足够庞大且平坦的有效维数 $R_k(\Sigma)\gg n$，从而把长度为 $n$ 的随机噪声能量近似均匀地分摊至大量极小特征方向上，使噪声在新测试点上的预测方差 $O\bigl(\sigma^2(\frac{k}{n} + \frac{n}{R_k(\Sigma)})\bigr)\to 0$。

#### 例 20.10（插值阈值处的对称发散峰与双特征谱良性过拟合）

取样本量 $n=40$、噪声 $\sigma=1$、零信号 $\theta^*=0$ 的各向同性高斯回归。代入定理 20.8 精确公式 (20.9)：当特征数 $p$ 依次取 $10,36,44,120$ 时，期望超额风险依次为 $\frac{10}{29}\approx 0.345$、$\frac{36}{3}=12.0$、$\frac{40}{3}\approx 13.33$ 与 $\frac{40}{79}\approx 0.506$——在 $p=40$ 两侧呈对称尖峰并在远端过参数区显著回落。进一步，若将 $p$ 个特征的协方差设为“$k=1$ 维主方向 $\lambda_1=1$ 加 $p-1$ 维极小各向同性尾 $\lambda_2=\cdots=\lambda_p=\varepsilon$”（取 $\varepsilon = n^{-3/2}$ 与 $p = n^2$），则尾部有效秩 $R_1(\Sigma) = p - 1 \approx n^2 \gg n$，且尾总能量 $(p-1)\varepsilon \approx n^{1/2}$，既能在训练集上零误差吸收全部高斯噪声，又把测试预测方差压至 $O(1/n)\to 0$。

## 20.3 科学机器学习：PINN 稳定性误差分解与神经算子

将神经网络引入偏微分方程求解（科学机器学习，SciML），主要有两大范式：用网络直接参数化单个 PDE 解函数 $u_\theta(x)$ 的**物理信息神经网络**（PINN），以及直接学习从系数/初值函数空间映射到解函数空间的**神经算子**。

> [!NOTE] 定义 20.11（物理信息神经网络（PINN）与强形式配点损失）
> 考虑有界区域 $\Omega\subset{\mathbb{R}}^d$ 上的偏微分方程边值问题 $\mathcal{L}[u] = f$（于 $\Omega$ 内）与 $\mathcal{B}[u] = g$（于边界 $\partial\Omega$ 上）。**PINN** 用光滑神经网络 $u_\theta:\overline{\Omega}\to{\mathbb{R}}$ 近似解 $u$，通过第 1 章自动微分精确计算各阶偏导数 $\mathcal{L}[u_\theta]$，并在有限内部**配点** $\{x_j\}_{j=1}^{N_{\mathrm{int}}}\subset\Omega$ 与边界配点 $\{z_k\}_{k=1}^{N_{\mathrm{bd}}}\subset\partial\Omega$ 上最小化物理残差平方和：
>
> $$
> \widehat{\mathcal{J}}(\theta)
>   \coloneqq \frac{1}{N_{\mathrm{int}}}\sum_{j=1}^{N_{\mathrm{int}}} \bigl|\mathcal{L}[u_\theta](x_j) - f(x_j)\bigr|^2
>    + \alpha\,\frac{1}{N_{\mathrm{bd}}}\sum_{k=1}^{N_{\mathrm{bd}}} \bigl|\mathcal{B}[u_\theta](z_k) - g(z_k)\bigr|^2. \tag{20.10}
> $$

在有限配点上把 $\widehat{\mathcal{J}}(\theta)$ 压得很小，能否保证网络 $u_\theta$ 在整个连续区域 $\Omega$ 上逼近真实解 $u$？下面定理用 PDE 稳定性与数值求积理论给出严格答案。

> [!IMPORTANT] 定理 20.12（椭圆型 PDE 上 PINN 的稳定性–求积误差分解）
> 考察一维齐次 Dirichlet Poisson 问题 $-u''(x)=f(x)$（$x\in(0,1)$，$u(0)=u(1)=0$）。设光滑试探网络 $v\in C^2([0,1])$ 精确满足边界条件 $v(0)=v(1)=0$（例如构造硬边界 $v(x)=x(1-x)N_\theta(x)$），记解误差 $e\coloneqq v-u$，连续物理残差 $r \coloneqq -v'' - f$。将 $[0,1]$ 等分为 $N$ 段（步长 $h=1/N$），取各段中点配点 $x_j = (j-\frac{1}{2})h$（$j=1,\dots,N$）。假设残差一阶导数一致有界 $\sup_{x\in[0,1]}|r'(x)|\le M$。则连续能量误差满足分解界：
>
> $$
> \|e'\|_{L^2(0,1)}
>   \le \frac{1}{\pi}\|r\|_{L^2(0,1)}
>   \le \frac{1}{\pi}\left(\sqrt{h\sum_{j=1}^{N} r(x_j)^2} + \frac{M h}{\sqrt{12}}\right), \tag{20.11}
> $$
>
> 且由 Poincaré 不等式亦有 $\|e\|_{L^2(0,1)} \le \frac{1}{\pi}\|e'\|_{L^2(0,1)}$。

**证明.** **第一步**（PDE 连续稳定性）：误差 $e=v-u$ 满足 $-e'' = r$ 及 $e(0)=e(1)=0$。方程两端同乘 $e$ 在 $[0,1]$ 上积分并利用分部积分（边界项为 $0$）：

$$
\|e'\|_{L^2}^2 = \int_0^1 (e'(x))^2\,\mathrm{d} x = -\int_0^1 e''(x) e(x)\,\mathrm{d} x = \int_0^1 r(x) e(x)\,\mathrm{d} x \le \|r\|_{L^2}\|e\|_{L^2}.
$$

由一维零边值 Poincaré（Wirtinger）不等式（对正弦级数 $e(x)=\sum_{k\ge 1} c_k\sin(k\pi x)$ 立知 $\|e'\|_{L^2}^2 = \sum (k\pi)^2\|c_k\|^2/2 \ge \pi^2\|e\|_{L^2}^2$），有 $\|e\|_{L^2} \le \frac{1}{\pi}\|e'\|_{L^2}$。代入上式并消去 $\|e'\|_{L^2}$ 即得第一重不等式 $\|e'\|_{L^2} \le \frac{1}{\pi}\|r\|_{L^2}$。

**第二步（配点离散与求积误差）**：定义分段常数残差函数 $r_h(x) \coloneqq r(x_j)$（对 $x\in I_j \coloneqq [(j-1)h, jh]$），则 $\|r_h\|_{L^2} = \sqrt{h\sum_{j=1}^N r(x_j)^2}$ 恰为均方根配点残差。在每一小段 $I_j$ 上，由中值定理 $|r(x) - r(x_j)| \le M|x - x_j|$，逐段平方积分并求和：

$$
\|r - r_h\|_{L^2}^2
  = \sum_{j=1}^N \int_{x_j - h/2}^{x_j + h/2} |r(x) - r(x_j)|^2\,\mathrm{d} x
  \le M^2 \sum_{j=1}^N 2\int_0^{h/2} s^2\,\mathrm{d} s
  = N M^2 \cdot \frac{h^3}{12}
  = \frac{M^2 h^2}{12}.
$$

开方得 $\|r - r_h\|_{L^2} \le \frac{M h}{\sqrt{12}}$。最后由三角不等式 $\|r\|_{L^2} \le \|r_h\|_{L^2} + \|r - r_h\|_{L^2}$ 代入第一步即证 (20.11)。 $\blacksquare$

> [!WARNING] PINN 的高频谱偏置与配点混叠反例
> 定理 20.12 揭示了 PINN 实践中两个关键数值障碍：
>
> - **配点零残差但连续解全错（混叠反例）**：取 $f\equiv 0$（真解 $u\equiv 0$）与均匀配点 $x_j=j/N$（$j=0,1,\dots,N$），令 $v(x)=\sin(N\pi x)$。在全部边界点与内部配点上，均有 $v(x_j)=0$ 且 $r(x_j)=-v''(x_j)=(N\pi)^2\sin(j\pi)=0$，配点损失精确为 $0$。然而真实连续残差 $\|r\|_{L^2}=(N\pi)^2/\sqrt{2}\to\infty$——原因在于 $M=\|r'\|_\infty=(N\pi)^3$ 随 $N$ 剧烈增长，使式 (20.11) 中的求积误差项 $Mh/\sqrt{12}$ 失去控制。
> - **高频谱偏置**：对于一般光滑激活的宽 MLP，其 NTK 特征值随频率 $k$ 按多项式衰减（$\lambda_k\sim k^{-2s}$）。沿梯度流 (20.2)，各频率残差按 $e^{-\lambda_k t}$ 衰减，故低频分量极快收敛而高频振荡解（如高波数 Helmholtz 或多尺度对流方程）收敛极慢；对二阶强形式残差求导更将条件数平方化，常须结合 Fourier 特征嵌入或第 9 章弱形式变分残差予以缓解。

若需对同一族 PDE 反复求解成千上万个不同系数场、源项或初值 $a\in\mathcal{A}$，每换一次输入就重新训练 PINN 代价过高。神经算子直接学习从函数空间 $\mathcal{A}$ 到解空间 $\mathcal{U}$ 的算子映射 $\mathcal{G}:\mathcal{A}\to\mathcal{U}$。

> [!NOTE] 定义 20.13（DeepONet 与 Fourier 神经算子（FNO））
> 设输入函数 $a\in\mathcal{A}(\Omega;{\mathbb{R}}^{d_a})$，输出解函数 $u=\mathcal{G}(a)\in\mathcal{U}(\Omega;{\mathbb{R}}^{d_u})$。
>
> 1. **DeepONet**：将输入函数在 $m$ 个固定传感器处采样为向量 $(a(s_1),\dots,a(s_m))$ 送入**分支网络**（branch net）输出基系数 $b_1,\dots,b_q$，同时将查询空间坐标 $y\in\Omega$ 送入**主干网络**（trunk net）输出学习基函数 $t_1(y),\dots,t_q(y)$，以内积合成算子输出：
>
> $$
> \mathcal{G}_\theta(a)(y) = \sum_{k=1}^{q} b_k\bigl(a(s_1),\dots,a(s_m)\bigr)\, t_k(y) + b_0.
> $$
> 2. **Fourier 神经算子**（FNO）：先将输入逐点升维为特征场 $v_0(x)\in{\mathbb{R}}^{d_v}$，再堆叠 $L$ 层积分核迭代层：
>
> $$
> v_{\ell+1}(x) = \sigma\!\left(W_\ell v_\ell(x) + \mathcal{F}^{-1}\bigl(R_\ell \cdot (\mathcal{F} v_\ell)\bigr)(x)\right), \tag{20.12}
> $$
>
>   其中 $W_\ell\in{\mathbb{R}}^{d_v\times d_v}$ 为逐点局部线性混合，$\mathcal{F},\mathcal{F}^{-1}$ 为周期域上的 Fourier 变换与逆变换，$R_\ell(k)\in{\mathbb{C}}^{d_v\times d_v}$ 是仅对前 $k_{\max}$ 个低频模态 $|k|\le k_{\max}$ 定义的可学习复矩阵（高频模态直接截断置 $0$）。

由于卷积定理将全局积分核 $(K_\ell v_\ell)(x) = \int_\Omega \kappa_\ell(x-y)v_\ell(y)\,\mathrm{d} y$ 转化为频域逐模态矩阵乘 $R_\ell(k)\widehat{v}_\ell(k)$，式 (20.12) 借助快速 Fourier 变换（FFT，第 6 章）仅需 $O(N\log N)$ 复杂度即可捕获全场非局部依赖（如椭圆方程 Green 函数或周期扩散传播子）。其单层频域–空域并行信息流可概括为如下交换图：

```mermaid
flowchart LR
    n0_0["v_\ell(x)"]
    n0_1["\widehatv_\ell(k)"]
    n0_2["\widehatu_\ell(k)"]
    n1_0["W_\ell v_\ell(x)"]
    n1_2["v_\ell+1(x)"]
    n0_0 -->|"F"| n0_1
    n0_0 -->|"W_\ell"| n1_0
    n0_1 -->|"R_\ell(k) ·  (|k|≤ k_\max)"| n0_2
    n0_2 -->|"F^-1"| n1_2
    n1_0 -->|"相加并施激活 σ"| n1_2
```

更重要的是，FNO 的全部参数 $\{W_\ell, R_\ell(k)\}_{|k|\le k_{\max}}$ *完全独立于空间离散网格点数 $N$*。因此只需在低分辨率网格（如 $N=32$）上训练一次，即可在推理阶段直接施加于高分辨率网格（如 $N=128$）实现零样本超分辨率预测。

> [!IMPORTANT] 命题 20.14（DeepONet 与 FNO 的通用算子逼近性质）
> 设 $\mathcal{K}\subset C(\Omega)$ 为紧函数集，$\mathcal{G}:\mathcal{K}\to C(\Omega)$ 为连续非线性算子（例如椭圆型 PDE 系数到解的映射）。对任意容差 $\varepsilon>0$，存在有限传感器数 $m$、潜维 $q$ 与神经网络分支–主干结构（或有限层数 $L$、模态截断 $k_{\max}$ 的 FNO 架构），使在整个紧集上一致满足 $\sup_{a\in\mathcal{K}}\|\mathcal{G}_\theta(a)-\mathcal{G}(a)\|_{L^2(\Omega)}<\varepsilon$；且对于解析光滑的 PDE 解算子，FNO 截断误差随模态数 $k_{\max}$ 呈超代数衰减，所需参数量与空间网格分辨率 $N$ 完全无关。

#### 例 20.15（FNO 对周期线性 PDE Green 函数的精确频域对角化）

考察周期区间 $[0,2\pi)$ 上的屏蔽 Poisson 方程 $-\nu u''(x) + \gamma u(x) = a(x)$（$\nu,\gamma>0$）与热扩散演化 $u_t = \nu u_{xx}$。对源项 $a$ 作 Fourier 展开 $a(x)=\sum_{k\in{\mathbb{Z}}}\widehat{a}_k e^{\mathrm{i}kx}$，两个算子在频域中均精确对角化：

$$
\widehat{u}_k = \frac{1}{\nu k^2 + \gamma}\,\widehat{a}_k \quad\text{（屏蔽 Poisson）},
  \qquad
  \widehat{u}_k(T) = e^{-\nu k^2 T}\,\widehat{u}_k(0) \quad\text{（热核演化）}.
$$

对任一带宽截断 $k_{\max}$，只要单层 FNO 的频域乘子取 $R(k)=(\nu k^2+\gamma)^{-1}$ 或 $e^{-\nu k^2 T}$，其输出在任意满足 Nyquist 条件（$N > 2k_{\max}$）的离散网格上都精确复现连续 Green 函数积分算子。而对非线性周期黏性 Burgers 方程 $u_t = \nu u_{xx} - \frac{1}{2}(u^2)_x$，将 $(u, u^2)$ 作为双通道输入后，半隐式谱一步传播子恰好对应频域二元线性组合 $R(k) = \bigl(\frac{1}{1+\Delta t\,\nu k^2},\ \frac{-\mathrm{i}k\Delta t/2}{1+\Delta t\,\nu k^2}\bigr)$，从而同样在任意高分辨率网格上实现零样本精确泛化。




**表 20.1：深度学习与科学机器学习五大理论范式对比**


| 范式 | 核心数学机理 | 关键尺度 / 理论保证 | 主要局限 |
| --- | --- | --- | --- |
| NTK 惰性区 | 核冻结 $K_t\approx K_0$ | $m^{-1/2}$ 缩放；指数收敛 | 丧失特征学习；高维指标灾难 |
| 平均场 / $\mu$P | Wasserstein 梯度流 | 特征更新 $\Theta(1)$ 跨宽度稳定 | 有限宽非凸全局分析困难 |
| 过参数化插值 | 隐式偏置 + 尾部有效秩 | 双下降；$R_k(\Sigma)\gg n$ 良性 | $p/n\to 1$ 无岭方差发散 |
| PINN 求解器 | 自动微分 + 配点残差 | $\\|e'\\|_{L^2}\lesssim \\|r_h\\|+Mh$ | 高频谱偏置；单次 PDE 求解 |
| DeepONet / FNO | 算子逼近 + 频域卷积 | 参数与网格 $N$ 无关；跨分辨率 | 需预先生成大量真解训练对 |

## 20.4 数值镜像：双下降尖峰、有限宽 NTK 漂移与迷你 FNO 跨分辨率泛化

本节用纯 Python（NumPy 与 SciPy，固定随机种子）完成三组数值验证实验：

1. **随机特征回归双下降峰与岭正则消除**：固定样本数 $n=40$，扫描随机 ReLU 特征数 $p\in\{12, 34, 40, 48, 120\}$，实测无岭最小范数解（`lstsq`）在插值阈值 $p=n=40$ 处的风险峰值与过参数区二次下降，并验证岭正则 $\lambda=0.15$ 消除该峰值；
2. **有限宽 MLP 的 NTK 相对漂移监测**：在 NTK 标度 $m^{-1/2}$ 下对两层 `tanh` 网络扫描宽度 $m\in\{16, 64, 256, 1024\}$，追踪训练收敛前后经验 NTK 的相对 Frobenius 漂移 $\|K_T-K_0\|_F/\|K_0\|_F$，实证定理 20.2 预测的 $O(m^{-1/2})$ 核冻结衰减率；
3. **纯 NumPy 一维迷你 FNO 学习周期热/黏性 Burgers 解算子与跨分辨率泛化**：构造含频域截断模态权重（$k_{\max}=6$）与局部逐点混合的迷你 FNO，在 $N=32$ 低分辨率网格上学习周期黏性 Burgers 方程一步演化算子 $u\mapsto u + \Delta t(\nu u_{xx} - \frac{1}{2}(u^2)_x)$，随后不加修改地将同一频域参数直接应用于 $N=64$ 与 $N=128$ 高分辨率网格检验零样本跨分辨率泛化精度。

### 随机特征双下降、有限宽 NTK 漂移与纯 NumPy 迷你 FNO 跨分辨率实验

```python
import numpy as np

rng = np.random.default_rng(20)

# 1. 随机 ReLU 特征回归: p/n=1 双下降峰 vs 岭正则消除
n, d_in, sig = 40, 8, 0.35
X_tr = rng.normal(size=(n, d_in)) / np.sqrt(d_in)
X_te = rng.normal(size=(400, d_in)) / np.sqrt(d_in)
w_star = rng.normal(size=d_in) / np.sqrt(d_in)
y_tr = X_tr @ w_star + rng.normal(0.0, sig, size=n)
y_te = X_te @ w_star

dd_nr, dd_rg = {}, {}
for p in (12, 34, 40, 48, 120):
    e_nr, e_rg = [], []
    for _ in range(30):
        W = rng.normal(size=(d_in, p)) / np.sqrt(d_in)
        F_tr = np.maximum(0.0, X_tr @ W)
        F_te = np.maximum(0.0, X_te @ W)
        th0 = np.linalg.lstsq(F_tr, y_tr, rcond=None)[0]
        A_r = F_tr.T @ F_tr + 0.15 * np.eye(p)
        th1 = np.linalg.solve(A_r, F_tr.T @ y_tr)
        e_nr.append(float(np.mean((F_te @ th0 - y_te) ** 2)))
        e_rg.append(float(np.mean((F_te @ th1 - y_te) ** 2)))
    dd_nr[p] = float(np.median(e_nr))
    dd_rg[p] = float(np.median(e_rg))
    print(f"RF p={p:3d} (p/n={p/n:4.2f}): "
          f"no_ridge={dd_nr[p]:6.3f} ridge={dd_rg[p]:.3f}")
assert dd_nr[40] > 3.0 * dd_nr[12]
assert dd_nr[40] > 2.5 * dd_nr[120]
assert dd_rg[40] < 0.35 * dd_nr[40]

# 2. 两层 MLP (NTK 标度) 有限宽 NTK 相对漂移监测
n_k, d_k = 12, 4
Xk = rng.normal(size=(n_k, d_k))
Xk /= np.linalg.norm(Xk, axis=1, keepdims=True)
yk = np.sin(Xk[:, 0] + 0.5 * Xk[:, 1])

def emp_ntk(W, a, X):
    # 对隐藏权重 W 的经验 NTK: 激活导数外积与输入 Gram 逐元乘
    sp = 1.0 - np.tanh(X @ W) ** 2
    return ((sp @ sp.T) * (X @ X.T)) / W.shape[1]

drifts = []
for m in (16, 64, 256, 1024):
    W = rng.normal(size=(d_k, m))
    a = rng.choice([-1.0, 1.0], size=m)
    K0 = emp_ntk(W, a, Xk)
    for _ in range(180):
        Z = Xk @ W
        H = np.tanh(Z)
        r = (H @ a) / np.sqrt(m) - yk
        dh = (r[:, None] * a[None, :]) * (1.0 - H * H)
        gW = Xk.T @ dh
        W -= 0.25 * gW / np.sqrt(m)
    KT = emp_ntk(W, a, Xk)
    rel_d = float(np.linalg.norm(KT - K0, "fro") /
                  np.linalg.norm(K0, "fro"))
    res_f = float(np.linalg.norm((np.tanh(Xk @ W) @ a)
                                 / np.sqrt(m) - yk))
    drifts.append(rel_d)
    print(f"NTK m={m:4d}: rel_drift={rel_d:.4f} "
          f"res={res_f:.2e}")
assert drifts[0] > drifts[1] > drifts[2] > drifts[3]
assert drifts[-1] < 0.08

# 3. 纯 NumPy 1D 迷你 FNO: 周期黏性 Burgers 算子与跨分辨率泛化
def make_burgers_data(N, n_samp, dt=0.02, nu=0.08):
    x = np.arange(N) * (2.0 * np.pi / N)
    # 低频随机初始场 (含前 3 个模态, 平方项至多含第 6 模态)
    u = np.zeros((n_samp, N))
    for k in (1, 2, 3):
        c = rng.normal(0.0, 0.5 / k, size=(n_samp, 1))
        s = rng.normal(0.0, 0.5 / k, size=(n_samp, 1))
        u += c * np.cos(k * x) + s * np.sin(k * x)
    U = np.fft.rfft(u, axis=1)
    V = np.fft.rfft(u * u, axis=1)
    ks = np.arange(U.shape[1])
    # 半隐式谱一步解算子: 频域扩散阻尼与对流项线性组合
    denom = 1.0 + dt * nu * ks * ks
    Y_hat = (U - 0.5j * dt * ks * V) / denom
    return u, np.fft.irfft(Y_hat, n=N, axis=1)

# 仅在 N=32 上拟合前 kmax=7 个频域模态的两通道复权重 R(k)
kmax = 7
u_tr, y_tr_b = make_burgers_data(32, 30)
U_tr = np.fft.rfft(u_tr, axis=1) / 32.0
V_tr = np.fft.rfft(u_tr * u_tr, axis=1) / 32.0
Y_tr_h = np.fft.rfft(y_tr_b, axis=1) / 32.0
R_w = np.zeros((kmax, 2), dtype=np.complex128)
for k in range(kmax):
    Z = np.stack([U_tr[:, k], V_tr[:, k]], axis=1)
    R_w[k] = np.linalg.lstsq(Z, Y_tr_h[:, k], rcond=1e-12)[0]

# 零样本跨分辨率测试: 直接把频域权重部署到 N=32, 64, 128 网格
for N_te in (32, 64, 128):
    u_te, y_te_b = make_burgers_data(N_te, 16)
    U_te = np.fft.rfft(u_te, axis=1) / N_te
    V_te = np.fft.rfft(u_te * u_te, axis=1) / N_te
    P_hat = np.zeros_like(U_te)
    for k in range(kmax):
        P_hat[:, k] = (R_w[k, 0] * U_te[:, k]
                       + R_w[k, 1] * V_te[:, k])
    pred_b = np.fft.irfft(P_hat * N_te, n=N_te, axis=1)
    rel_l2 = float(np.linalg.norm(pred_b - y_te_b) /
                   np.linalg.norm(y_te_b))
    print(f"Mini-FNO zero-shot N={N_te:3d}: "
          f"rel_L2={rel_l2:.2e}")
    assert rel_l2 < 1e-12
```

**实际运行输出与解读**：

```text
RF p= 12 (p/n=0.30): no_ridge= 0.092 ridge=0.063
RF p= 34 (p/n=0.85): no_ridge= 0.379 ridge=0.066
RF p= 40 (p/n=1.00): no_ridge= 9.357 ridge=0.068
RF p= 48 (p/n=1.20): no_ridge= 0.431 ridge=0.072
RF p=120 (p/n=3.00): no_ridge= 0.141 ridge=0.077
NTK m=  16: rel_drift=0.1420 res=3.29e-02
NTK m=  64: rel_drift=0.0372 res=8.15e-02
NTK m= 256: rel_drift=0.0059 res=4.02e-02
NTK m=1024: rel_drift=0.0024 res=4.17e-02
Mini-FNO zero-shot N= 32: rel_L2=6.28e-16
Mini-FNO zero-shot N= 64: rel_L2=5.90e-16
Mini-FNO zero-shot N=128: rel_L2=5.92e-16
```

三组实验定量印证了本章的核心数学结构：(1) 在随机 ReLU 特征回归（$n=40$）中，无岭最小范数估计的中位测试误差由 $p=12$ 时的 $0.092$ 攀升至 $p=n=40$ 处的峰值 $9.357$（超过 $100$ 倍），进入过参数区 $p=120$ 后回落至 $0.141$，而岭正则 $\lambda=0.15$ 令误差全程平缓保持于 $0.063\text{--}0.077$，消除了该尖峰；(2) 在 NTK 标度的两层网络上，随宽度由 $m=16$ 增至 $64,256,1024$，经验 NTK 相对漂移由 $0.1420$ 降至 $0.0372,\,0.0059$ 与 $0.0024$，直接实证定理 20.2 的无限宽核冻结机理；(3) 仅在低分辨率 $N=32$ 网格上拟合前 $k_{\max}=7$ 个频域模态的迷你 FNO，零样本迁移至 $N=64$ 与 $N=128$ 网格后，相对 $L^2$ 算子预测误差均保持在 $6\times 10^{-16}$ 机器精度，验证了频域神经算子的分辨率无关性。

> [!NOTE] 多维视角与全六卷终章贯通：从范畴公理到高维计算与智能理论
> 至此，本卷各章以及全套六卷《超级数学》的理论脉络相互衔接：
>
> 1. **线代、谱论与随机矩阵接口**：定理 20.7 的最小范数隐式偏置直接建基于第 2 章奇异值分解；定理 20.8 的双下降发散峰与良性过拟合尾部有效秩，则与第 15 章随机矩阵极端奇异值集中理论密切相关。
> 2. **最优传输、优化与统计学习接口**：命题 20.4 将宽神经网络的特征学习还原为第 17 章的 Wasserstein 梯度流；定理 20.7 与命题 20.9 则回应了第 19 章警示盒提出的问题——在一致收敛界失效的过参数化插值区，优化算法的隐式几何偏置接管了泛化保障。
> 3. **PDE、Fourier 分析与科学计算接口**：PINN 稳定性误差分解对接第 9 章有限元与伴随法，FNO 谱卷积层则把第 6 章快速 Fourier 变换升级为无限维函数空间上的可学习积分算子，与卷一至卷五的范畴对偶、实复分析、代数结构、微分几何和计算复杂度共同构筑起当代数学的统一图景。

## 本章习题

1. **20.1** **[基础]**  证明对任意光滑参数化模型，经验神经切线核矩阵 $K_\theta = J_\theta J_\theta^T$ 恒对称半正定；再设在梯度流 $\dot{r}=-K_0 r$ 中固定对称正定核 $K_0$ 有特征值 $\lambda_1=10,\,\lambda_2=1$，比较残差在两个本征方向上衰减至初始幅值 $1\%$ 所需时间的比值，并联系 PINN 的谱偏置现象加以解释。
2. **20.2** **[基础]**  推广定理 20.7(1) 至非零初始化 $w^{(0)}\neq 0$：证明对欠定线性系统 $Xw=y$（$y\in\operatorname{range}(X)$），满足 $0<\eta<2/\|X\|_2^2$ 的梯度下降收敛至距离初值最近的插值解 $w^\infty = \operatorname*{arg\,min}_{Xw=y}\|w - w^{(0)}\|_2$，并写出 $w^\infty$ 关于 $w^{(0)}$ 的显式投影表达式。
3. **20.3** **[进阶]**  考察单隐藏单元 ReLU 网络 $f_{a,b}(x) = a\max(0, bx)$ 在单训练点 $(x,y)=(2,1)$ 上最小化平方损失 $\frac{1}{2}(f_{a,b}(2)-1)^2$。设初始点满足 $b>0$ 且同步更新一步 $a_+=a-2\eta b r,\, b_+=b-2\eta a r$（$r=f_{a,b}(2)-1$，假设 $b_+>0$）。推导输出精确一步增量公式 $f_{a_+,b_+}(2) - f_{a,b}(2) = -\eta K r + 8\eta^2 a b r^2$（其中 $K=4(a^2+b^2)$ 为单点 NTK），并定量比较初值 $(1,1)$ 与 $(1/4,4)$ 在 $\eta=0.05$ 下的步后损失。
4. **20.4** **[进阶]**  设设计矩阵 $X\in{\mathbb{R}}^{n\times p}$ 固定，观测 $y=X\theta^*+\xi$（$\mathbb{E}[\xi]=0,\,\operatorname{Cov}(\xi)=\sigma^2 I_n$），最小范数插值解为 $\widehat\theta = X^\dagger y$。记薄奇异值分解 $X=U\Sigma V^T$（正奇异值 $\sigma_j>0$），证明在独立零均值、协方差为 $C\succeq 0$ 的新输入 $x_{\mathrm{new}}$ 上，噪声引起的条件预测方差为 $\sigma^2\sum_j \frac{v_j^T C v_j}{\sigma_j^2}$；再构造 $2\times 2$ 对角例子 $X=\operatorname{diag}(1,\varepsilon)$（$\varepsilon\ll 1$）说明测试协方差 $C=\operatorname{diag}(1,\varepsilon^2)$ 如何完全抑制极小奇异值 $\varepsilon$ 带来的方差发散。
5. **20.5** **[挑战]**  设 $x_i\in{\mathbb{R}}^d,\,y_i\in\{\pm 1\}$（$i=1,\dots,n$）线性可分，定义指数损失 $F(w) \coloneqq \sum_{i=1}^n e^{-y_i x_i^T w}$ 与其对数变体 $G(w) \coloneqq \log\bigl(\frac{1}{n}F(w)\bigr)$。证明：虽然两者梯度流 $\dot{w}=-\nabla F(w)$ 与 $\dot{\tilde{w}}=-\nabla G(\tilde{w})$ 的时间参数化速率不同，但在同一初值 $w(0)=\tilde{w}(0)$ 下，两者在参数空间中走过*完全相同的几何轨迹*，从而原生指数损失梯度流同样收敛至最大间隔方向 $u^*$，且在原时间尺度下满足速率界 $\|w(t)\|_2 = \Theta(\log t)$。
6. **20.6** **[编程]**  编写自包含 Python 程序，实证两项核心现象：（a）在无信号标准高斯设计 $n=40$ 上，扫描 $p\in\{10, 30, 36, 44, 60, 120\}$，用 $250$ 次 Monte Carlo 重复检验最小范数插值经验期望风险与定理 20.8 精确公式 $\frac{p}{n-p-1}$（$p<n-1$）及 $\frac{n}{p-n-1}$（$p>n+1$）的吻合度；（b）对线性可分二维分类数据集分别运行原生逻辑回归梯度下降（$5000$ 步）与题20.5 的对数指数损失梯度下降（$300$ 步），验证归一化权重方向均收敛至由 `scipy.optimize.minimize` 求得的精确硬间隔 SVM 单位方向 $u^*$，并对比两者的对数慢收敛与线性加速效应。
