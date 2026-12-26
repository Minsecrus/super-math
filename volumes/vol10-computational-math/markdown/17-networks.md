# 第 17 章 深度学习与科学机器学习的数学理论

> [!TIP] 过参数化泛化机制与物理方程的神经算子化
> 在现代深度学习中，拥有数百万乃至数千亿参数的神经网络能够以零训练误差完全记住训练集，却依然在未见测试集上取得良好泛化——这与经典统计的偏差–方差 U 形权衡以及卷七第 6 章的一致收敛直觉正面冲突。究竟是什么机制让梯度下降在无穷多个零误差插值解中选出了泛化良好的解？而在科学计算前沿，当我们试图用神经网络直接逼近偏微分方程（PDE）的解场乃至整个输入–解算子时，又如何从有限配点残差严格推出连续能量误差界，并实现跨网格分辨率的零样本泛化？
>
> 作为全卷的收官之章，本章融合逼近论、优化动力学、随机矩阵谱论、Wasserstein 梯度流、组合图论与数值 PDE 稳定性理论，系统建立深度学习与科学机器学习的数学骨架：
>
> 1. **表达能力、宽度极限与特征学习**：证明 Cybenko/Hornik 通用逼近定理与深浅网络指数级深度分离，对比神经切线核（NTK）惰性区与平均场 Wasserstein 梯度流区，并以最大更新参数化（$\mu$P）标定跨宽度一致的特征演化尺度；
> 2. **过参数化泛化、自适应优化与神经标度律**：证明最小范数与最大间隔隐式偏置、无岭回归精确双下降与良性过拟合谱机理，剖析自适应优化器 Adam 与稳定性边缘（EoS）的自稳定动力学，并由核/数据谱幂律衰减推导计算最优神经标度律；
> 3. **现代架构理论与科学机器学习**：建立 Transformer 自注意力（核平滑、球面粒子流、双指数秩坍缩与上下文内隐式梯度下降）与图神经网络（MPNN 与 $1$-WL/$k$-WL 表达能力层次）的严格理论，并推导椭圆 PDE 上 PINN 的稳定性–求积误差分解及 DeepONet/FNO 神经算子的跨分辨率泛化机制。

## 17.1 通用逼近、神经切线核（NTK）、平均场极限与最大更新参数化

### 17.1.1 通用逼近定理与深度分离

分析神经网络训练动力学之前，首先回答最基本的表达能力问题：单隐层网络究竟能逼近哪些函数？增加网络深度相对增加宽度又带来了何种本质的定量优势？

> [!IMPORTANT] 定理 17.1（Cybenko–Hornik 通用逼近定理）
> 设激活函数 $\sigma\in C({\mathbb{R}})$ 为非多项式函数（特别包括任意连续 S 型函数 $\lim_{t\to-\infty}\sigma(t)=0,\,\lim_{t\to+\infty}\sigma(t)=1$ 以及 ReLU 函数 $\sigma(t)=\max(0,t)$）。对任意紧致子集 $K\subset{\mathbb{R}}^d$，单隐层神经网络函数类
>
> $$
> \mathcal{N}_1(\sigma)
>   \coloneqq \left\{x\mapsto \sum_{j=1}^{m} a_j\,\sigma(w_j^T x + b_j) : m\in{\mathbb{N}},\ a_j,b_j\in{\mathbb{R}},\ w_j\in{\mathbb{R}}^d\right\}
> $$
>
> 在连续函数空间 $(C(K), \|\cdot\|_\infty)$ 中稠密：即对任意 $f\in C(K)$ 与容差 $\varepsilon>0$，存在有限宽度单隐层网络 $g\in\mathcal{N}_1(\sigma)$ 使 $\sup_{x\in K}|f(x)-g(x)| < \varepsilon$。

**证明.** 先证连续 S 型情形。反设 $\overline{\mathcal{N}_1(\sigma)} \neq C(K)$。由 Hahn–Banach 分离定理（卷三第 11 章）与 Riesz–Markov 表示定理（卷三第 5 章），存在非零有限带号正则 Borel 测度 $\mu\in\mathcal{M}(K)$ 湮灭整个子空间 $\mathcal{N}_1(\sigma)$，即对一切 $w\in{\mathbb{R}}^d,\, b\in{\mathbb{R}}$ 均有 $\int_K \sigma(w^T x + b)\,\mathrm{d}\mu(x) = 0$。对任意给定 $w\in{\mathbb{R}}^d,\, b\in{\mathbb{R}}$ 与缩放参数 $\lambda > 0$，函数 $x\mapsto\sigma(\lambda(w^T x + b) + c)$ 一致有界，当 $\lambda\to+\infty$ 时逐点收敛至 $\mathbf{1}_{\{w^T x+b>0\}} + \sigma(c)\mathbf{1}_{\{w^T x+b=0\}}$。应用控制收敛定理（并令 $c\to-\infty$ 消去超平面项）立得对一切开半空间均有 $\mu(\{x\in K : w^T x + b > 0\}) = 0$，进而对任意一维有界连续函数 $h$ 均有 $\int_K h(w^T x)\,\mathrm{d}\mu(x) = 0$。特别地取 $h(t) = e^{\mathrm{i}t}$ 即得 $\mu$ 的 Fourier 变换 $\widehat{\mu}(w) = \int_K e^{\mathrm{i}w^T x}\,\mathrm{d}\mu(x) \equiv 0$（$\forall w\in{\mathbb{R}}^d$），迫使 $\mu = 0$，矛盾。（对 ReLU 激活，只需用差分 $\sigma(t+1)-\sigma(t)$ 构造连续分段线性 S 型函数即可直接归约至上证。）
对一般连续非多项式 $\sigma$，设 $\sigma_\delta$ 为其与紧支撑光滑磨光核的卷积。因为卷积可在紧区间上一致地用有限和逼近，$\sigma_\delta(w^Tx+b)$ 属于网络类的闭包。任给整数 $r\ge1$，必有 $\delta>0$ 及 $b$ 使 $\sigma_\delta^{(r)}(b)\ne0$，否则全部 $\sigma_\delta$ 都是次数小于 $r$ 的多项式，其局部一致极限 $\sigma$ 亦然。对 $\sigma_\delta(b+t w^Tx)$ 在 $t=0$ 处作 $r$ 阶差商，在 $K$ 上一致取极限，得 $(w^Tx)^r$ 也在闭包中。常数可令 $w=0$ 得到。由极化恒等式，闭包包含全部多项式，再用 Stone–Weierstrass 定理即得结论。 $\blacksquare$

尽管单隐层宽网络理论上可逼近任意连续函数，其所需神经元数却可能随目标复杂度或输入维数呈指数爆炸。下面的深度分离定理定量确立了深度复合相对浅层加宽的指数级表达优势。

> [!IMPORTANT] 定理 17.2（深度分离定理：深层复合对浅层宽度的指数级优势）
> 1. **一维锯齿复合的指数深度分离**（Telgarsky）：在 $[0,1]$ 上定义三角波函数 $\tau(x) \coloneqq \max(0, 2x) - 2\max(0, 2x - 1)$（$x\in[0,1]$ 时取值于 $[0,1]$，恰由 $2$ 个 ReLU 单元构成）。其 $k$ 重复合 $\tau^{\circ k} = \tau\circ\cdots\circ\tau$ 可由深度 $L=k+1$（$k$ 个隐层）、每层宽度至多 $2$（总参数 $O(k)$）的深层 ReLU 网络精确表示；相反，任何单隐层（两层）宽度为 $m$ 的 ReLU 网络 $g$ 满足下界
>
> $$
> \int_0^1 \bigl|\tau^{\circ k}(x) - g(x)\bigr|\,\mathrm{d} x
>     \ge \frac{1}{4}\!\left(1 - \frac{m}{2^{k-1}}\right). \tag{17.1}
> $$
>
>   因此欲使 $L^1$ 逼近误差严格小于 $1/8$，浅层网络至少需要指数级宽度 $m > 2^{k-2} = \Omega(2^k)$。
> 2. **高维径向函数的三层–两层深度分离**（Eldan–Shamir）：在 ${\mathbb{R}}^d$ 上存在特定的输入概率测度 $\mu$ 与光滑径向函数 $f_d(x) = \psi(\|x\|_2)$，使 $f_d$ 在 $L^2({\mathbb{R}}^d,\mu)$ 度量下可由三层（双隐层）多项式宽度 $\mathrm{poly}(d)$ 的 ReLU 网络以常数精度逼近，但任意两层（单隐层）网络欲在同一 $L^2({\mathbb{R}}^d,\mu)$ 空间达到该常数精度均至少需要指数宽度 $\exp(\Omega(d))$。

**(1) 的完整证明.** $\tau^{\circ k}$ 将 $[0,1]$ 均分为 $2^{k-1}$ 个长度为 $2^{1-k}$ 的帐篷子区间 $J_r = [(r-1)2^{1-k}, r 2^{1-k}]$（$r=1,\dots,2^{k-1}$），在每个 $J_r$ 上先从 $0$ 线性升至中点值 $1$ 再线性降至 $0$。宽度为 $m$ 的单隐层 ReLU 网络 $g$ 在 $[0,1]$ 上是连续分段仿射函数，至多含有 $m$ 个折点，故至少有 $2^{k-1} - m$ 个帐篷区间 $J_r$ 内部不含任何折点（即 $g$ 在该 $J_r$ 上为纯仿射函数 $\ell(x)=ax+b$）。

将任一此类 $J_r$ 仿射缩放至 $[0,1]$，帐篷化为对称函数 $T(u) = 1 - |2u - 1|$。由对称性 $T(u)=T(1-u)$ 与三角不等式，令常数 $c \coloneqq \frac{1}{2}(\ell(u)+\ell(1-u)) = \ell(1/2)$，有 $|T(u)-\ell(u)| + |T(1-u)-\ell(1-u)| \ge 2|T(u)-c|$，故

$$
\int_0^1 |T(u) - \ell(u)|\,\mathrm{d} u
  \ge \int_0^1 |T(u) - c|\,\mathrm{d} u
  = 2\int_0^{1/2} |2u - c|\,\mathrm{d} u
  = \int_0^1 |v - c|\,\mathrm{d} v
  \ge \frac{1}{4}
$$

（当 $c=1/2$ 时取等）。缩放回长度为 $2^{1-k}$ 的 $J_r$，每个无折点区间至少贡献 $\frac{1}{4}\cdot 2^{1-k}$ 的 $L^1$ 误差。对至少 $2^{k-1}-m$ 个此类区间求和即证 (17.1)。 $\blacksquare$

### 17.1.2 神经切线核（NTK）、平均场极限与最大更新参数化

设参数化神经网络 $f_\theta:{\mathbb{R}}^d\to{\mathbb{R}}$（参数 $\theta\in{\mathbb{R}}^P$）在训练集 $\{(x_i,y_i)\}_{i=1}^n$ 上最小化经验平方损失 $L(\theta)\coloneqq\frac{1}{2}\|f_\theta(X)-y\|_2^2$，其中 $f_\theta(X)\coloneqq(f_\theta(x_1),\dots,f_\theta(x_n))^T\in{\mathbb{R}}^n$。将动力学从庞大的参数空间投影至 $n$ 维输出空间，核心对象便是神经切线核。

> [!NOTE] 定义 17.3（梯度流与经验神经切线核（NTK））
> 记网络输出关于参数的 Jacobian 矩阵为 $J_\theta \coloneqq \partial_\theta f_\theta(X)\in{\mathbb{R}}^{n\times P}$，残差向量为 $r(t)\coloneqq f_{\theta(t)}(X)-y$。定义**经验神经切线核**（NTK）及其 Gram 矩阵为
>
> $$
> k_\theta(x,x') \coloneqq \bigl\langle \nabla_\theta f_\theta(x),\, \nabla_\theta f_\theta(x')\bigr\rangle,
>   \qquad
>   K_\theta \coloneqq J_\theta J_\theta^T \in {\mathbb{R}}^{n\times n}. \tag{17.2}
> $$
>
> 沿连续时间**梯度流** $\dot\theta(t) = -\nabla_\theta L(\theta(t)) = -J_{\theta(t)}^T r(t)$，由链式法则立得输出残差的封闭演化方程：
>
> $$
> \dot{r}(t) = J_{\theta(t)}\dot\theta(t) = -K_{\theta(t)}\, r(t). \tag{17.3}
> $$

矩阵 $K_\theta = J_\theta J_\theta^T$ 恒为对称半正定。如果 $K_{\theta(t)}$ 在训练过程中几乎不变（被“冻结”在初值 $K_{\theta(0)}$），非线性神经网络的训练就退化为在固定核 $K_{\theta(0)}$ 上的核梯度流。下面定理严格揭示：在标准 $m^{-1/2}$ 初始化缩放下，若初始残差有界且核有一致正谱隙，则随隐层宽度 $m\to\infty$，核冻结必然发生。

> [!IMPORTANT] 定理 17.4（无限宽两层网络 NTK 冻结与指数收敛）
> 考察固定外层符号权重 $a_j\in\{-1,+1\}$、仅训练隐藏权重 $W=[w_1,\dots,w_m]\in{\mathbb{R}}^{d\times m}$ 的两层网络（采用 NTK 标度）：
>
> $$
> f_W(x) \coloneqq \frac{1}{\sqrt{m}}\sum_{j=1}^m a_j\,\sigma(w_j^T x),
> $$
>
> 其中激活函数 $\sigma\in C^2({\mathbb{R}})$ 满足 $|\sigma'(z)|\le B_1,\, |\sigma''(z)|\le B_2$，输入满足 $\|x_i\|_2\le 1$（$i=1,\dots,n$）。设初始核矩阵满足最小特征值下界 $\lambda_{\min}(K_{W(0)}) \ge 2\lambda_0 > 0$。则：
>
> 1. 在任意区间 $[0,T]$ 上，只要保持 $\lambda_{\min}(K_{W(t)})\ge \lambda_0$，残差必按指数速率衰减：$\|r(t)\|_2 \le e^{-\lambda_0 t}\|r(0)\|_2$；
> 2. 只要宽度满足 $m > \bigl(\frac{2 n^{3/2} B_1^2 B_2 \|r(0)\|_2}{\lambda_0^2}\bigr)^2$，则对*所有时间* $t\ge 0$ 同时成立每个神经元的位移上界
>
> $$
> \|w_j(t) - w_j(0)\|_2 \le \frac{\sqrt{n}\, B_1 \|r(0)\|_2}{\lambda_0\sqrt{m}}, \tag{17.4}
> $$
>
>   且核漂移满足 $\|K_{W(t)} - K_{W(0)}\|_F \le \frac{2 n^{3/2} B_1^2 B_2 \|r(0)\|_2}{\lambda_0\sqrt{m}} < \lambda_0$，从而全局指数收敛 $\|r(t)\|_2 \le e^{-\lambda_0 t}\|r(0)\|_2 \to 0$ 对一切 $t\ge 0$ 无条件成立。特别地，若采用对称随机初始化，例如独立抽取 $a_j\sim\mathrm{Unif}\{-1,+1\}$ 与 $w_j(0)\sim\mathcal{N}(0,I_d)$，且无限宽极限 NTK 严格正定，则以高概率成立与宽度 $m$ 无关的量级控制 $\|r(0)\|_2 = O(1)$ 与 $\lambda_0 = \Omega(1)$；由此充分大的宽度 $m$ 自动满足上述门槛，神经元位移与核漂移均按 $O(m^{-1/2})$ 衰减。

**证明.** (1) 对半范数平方 $\frac{1}{2}\|r(t)\|_2^2$ 求导并代入 (17.3) 与 Rayleigh 商下界：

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

从 $0$ 到 $t$ 积分立得位移界 (17.4)：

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

当 $m\to\infty$ 时，定理 17.4 虽保证了非凸网络的全局零误差收敛，却带来结构性局限：每个神经元仅偏移 $O(m^{-1/2})$，模型被限制在初始一阶 Taylor 展开的线性核空间中——称为**惰性训练**（lazy training），无法实现非线性的**特征学习**。如何让宽网络在 $m\to\infty$ 极限下仍发生 $O(1)$ 的宏观特征演化？答案在于改变缩放幂次，进入**平均场极限**与**最大更新参数化**（$\mu$P）。

> [!NOTE] 定义 17.5（平均场极限、Wasserstein 梯度流与 $\mu$P）
> 1. **平均场参数化**：将两层网络的输出缩放由 $m^{-1/2}$ 改为经验平均 $1/m$：
>
> $$
> f(\rho; x) \coloneqq \frac{1}{m}\sum_{j=1}^m \Phi(x; \omega_j) = \int \Phi(x; \omega)\,\mathrm{d}\rho(\omega),
>     \qquad \rho = \frac{1}{m}\sum_{j=1}^m \delta_{\omega_j}, \tag{17.5}
> $$
>
>   其中 $\omega_j=(a_j,w_j)\in{\mathbb{R}}^{d+1}$ 为粒子参数，$\Phi(x;\omega)=a\sigma(w^T x)$。对风险泛函 $\mathcal{L}(\rho)\coloneqq\frac{1}{2}\mathbb{E}_{(X,Y)}[(f(\rho;X)-Y)^2]$，沿按宽度放大 $m$ 倍学习率的梯度流 $\dot\omega_j = -m\nabla_{\omega_j}\mathcal{L}(\rho_t)$ 演化，每个粒子受力为 $-\nabla_\omega \psi(\rho_t;\omega_j)$，其中欧氏第一变分为 $\psi(\rho;\omega) \coloneqq \frac{\delta\mathcal{L}}{\delta\rho}(\rho)(\omega) = \mathbb{E}[(f(\rho;X)-Y)\Phi(X;\omega)]$。
> 2. **最大更新参数化**（$\mu$P）：对深层宽度为 $m$ 的多层网络，按层分别设定初始化方差、乘子与学习率的宽度幂次——在无显式乘子的标准形式下，输入层、隐藏层、输出层初始化方差分别取 $\Theta(1),\,\Theta(m^{-1}),\,\Theta(m^{-2})$（输出层亦等价于方差 $\Theta(1)$ 加 $1/m$ 输出乘子）；配 SGD 时三层学习率分别取 $\Theta(m),\,\Theta(1),\,\Theta(m^{-1})$，配逐坐标归一化的 Adam（第 17.2.2 节）且稳定项相对各层梯度尺度足够小时则取 $\Theta(1),\,\Theta(m^{-1}),\,\Theta(m^{-1})$。在固定深度、非退化输入与梯度下，这些规则旨在让中间层的激活值与单步特征更新 $\Delta h_\ell$ 在 $m\to\infty$ 极限下同时保持 $\Theta(1)$ 非退化量级，避免 NTK 惰性退化或梯度爆炸。

> [!IMPORTANT] 命题 17.6（平均场粒子动力学与 Wasserstein 梯度流等价性）
> 在定义 17.5 的平均场标度下，假设特征可微且期望可逐项求导。经验参数分布 $\rho_t^{(m)} \coloneqq \frac{1}{m}\sum_{j=1}^m \delta_{\omega_j(t)}$ 在分布（弱）意义下精确满足风险泛函 $\mathcal{L}(\rho)$ 的第 16 章 Wasserstein 梯度流方程：
>
> $$
> \partial_t \rho_t = \operatorname{div}_\omega\!\left(\rho_t\,\nabla_\omega \frac{\delta\mathcal{L}}{\delta\rho}(\rho_t)\right), \tag{17.6}
> $$
>
> 在固定时间段 $[0,T]$ 上，若速度场 $v(\omega,\rho)=-\nabla_\omega\psi(\rho;\omega)$ 对粒子位置和测度（用 $W_2$ 度量）一致 Lipschitz，初始粒子独立同分布于 $\rho_0\in\mathcal{P}_2$，则 $\rho_t^{(m)}$ 几乎必然一致收敛至确定性方程 (17.6) 的解 $\rho_t$，距离取 $W_2$。

**证明.** 由 $\mathcal{L}(\rho^{(m)}) = \frac{1}{2}\mathbb{E}\bigl[(\frac{1}{m}\sum_{k=1}^m \Phi(X;\omega_k) - Y)^2\bigr]$，直接求偏导得 $\nabla_{\omega_j}\mathcal{L}(\rho^{(m)}) = \frac{1}{m}\mathbb{E}[(f(\rho^{(m)};X)-Y)\nabla_\omega\Phi(X;\omega_j)] = \frac{1}{m}\nabla_\omega\psi(\rho^{(m)};\omega_j)$。乘以时间缩放因子 $m$，粒子常微分方程化为 $\dot\omega_j(t) = -\nabla_\omega\psi(\rho_t^{(m)};\omega_j(t))$。对任意光滑紧支检验函数 $\zeta\in C_c^\infty({\mathbb{R}}^{d+1})$，计算配对导数：

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t}\int \zeta(\omega)\,\mathrm{d}\rho_t^{(m)}(\omega)
  &= \frac{1}{m}\sum_{j=1}^m \bigl\langle\nabla\zeta(\omega_j(t)),\, \dot\omega_j(t)\bigr\rangle \\
  &= -\int \bigl\langle\nabla\zeta(\omega),\, \nabla_\omega\psi(\rho_t^{(m)};\omega)\bigr\rangle\,\mathrm{d}\rho_t^{(m)}(\omega),
\end{aligned}
$$

这恰是连续性方程 $\partial_t\rho_t^{(m)} + \operatorname{div}_\omega\bigl(\rho_t^{(m)}(-\nabla_\omega\psi)\bigr) = 0$（即 (17.6)）的弱形式。为比较两个解，从初始最优耦合出发沿各自的特征线演化，令 $D(t)=\mathbb{E}\|\omega_t-\tilde\omega_t\|_2^2$。以 $L$ 记 Lipschitz 常数，利用 $W_2^2(\rho_t,\tilde\rho_t)\le D(t)$，得 $D'(t)\le 4L D(t)$。特征线法按测度路径作不动点迭代（同样的估计在短时间内给出压缩）得到唯一解。故 $W_2(\rho_t^{(m)},\rho_t)\le e^{2Lt}W_2(\rho_0^{(m)},\rho_0)$。由大数定律，初始经验测度弱收敛且二阶矩收敛，右端趋于零。此标度允许粒子发生宏观位移，但若初始残差为零，所有粒子都会静止。 $\blacksquare$

从两层推广至深度为 $L$、宽度为 $m$ 的全连接网络 $h^{(\ell+1)} = W^{(\ell+1)}\sigma(h^{(\ell)}) + b^{(\ell+1)}$，能否在初始化避免信号指数衰减或爆炸，同时在训练中兼顾特征学习，与各层初始化方差与学习率的宽度幂次匹配密切相关。

> [!IMPORTANT] 命题 17.7（深层网络前向方差传播与临界初始化）
> 设第 $\ell$ 层权重独立初始化为 $W_{ij}^{(\ell)}\sim\mathcal{N}(0, \sigma_w^2/m)$、偏置 $b_i^{(\ell)}\sim\mathcal{N}(0, \sigma_b^2)$。设深度固定，起始层的经验二阶激活矩收敛至有限常数，激活连续且至多多项式增长。在无限宽极限 $m\to\infty$ 下，各后续隐层任意固定数目的预激活分量渐近独立同分布于 $\mathcal{N}(0, q^{(\ell)})$，其方差满足确定性递推：
>
> $$
> q^{(\ell+1)} = \sigma_w^2\,\mathbb{E}_{Z\sim\mathcal{N}(0,1)}\!\left[\sigma\!\left(\sqrt{q^{(\ell)}}\,Z\right)^2\right] + \sigma_b^2. \tag{17.7}
> $$
>
> 特别地，对 ReLU 激活 $\sigma(z)=\max(0,z)$（$\sigma_b=0$），因 $\mathbb{E}[(Z)_+^2]=\frac{1}{2}$，递推化为 $q^{(\ell+1)} = \frac{\sigma_w^2}{2}q^{(\ell)}$，唯一非退化临界初始化方差为 $\sigma_w^2 = 2$（即 He 初始化）。该结论刻画初始化时的前向方差，无法据此断言 $\mu$P 在任意深度、宽度与步长下都能稳定训练。

**证明.** 条件于第 $\ell$ 层预激活 $h^{(\ell)}\in{\mathbb{R}}^m$，第 $\ell+1$ 层分量 $h_i^{(\ell+1)} = \sum_{j=1}^m W_{ij}^{(\ell+1)}\sigma(h_j^{(\ell)}) + b_i^{(\ell+1)}$ 为条件零均值高斯变量，其条件方差为 $\frac{\sigma_w^2}{m}\sum_{j=1}^m \sigma(h_j^{(\ell)})^2 + \sigma_b^2$。当 $m\to\infty$ 时，由大数定律该经验均值几乎必然收敛至 $\sigma_w^2\mathbb{E}[\sigma(\sqrt{q^{(\ell)}}Z)^2] + \sigma_b^2$，即得 (17.7)。对 ReLU 激活，由标准正态对称性 $\mathbb{E}[\max(0,Z)^2] = \frac{1}{2}\mathbb{E}[Z^2] = \frac{1}{2}$，故 $\sigma_w^2=2$ 为方差既不指数爆炸也不指数消逝的唯一临界点。 $\blacksquare$

#### 例 17.8（反例：NTK 惰性区的特征学习盲区与正齐次尺度效应）

(1) **单指标函数与固定核的局限**：取 $d\ge2$，$x\sim\mathcal N(0,I_d)$，目标为 $f_u(x)=(u^T x)^2$，未知方向 $u$ 在单位球面上均匀分布。给定 $n$ 个与 $u$ 独立的高斯输入，固定核回归的预测属于由这 $n$ 个核截面张成的空间（假设截面平方可积）。将该空间投影到无迹对称二次型空间，维数仍至多为 $n$，而后者维数为 $D=d(d+1)/2-1$。目标在该空间的分量为 $x^T(uu^T-I_d/d)x$，平方范数为 $2(1-1/d)$。它在各正交方向的平均能量相同，因为对无迹对称阵 $A$ 有 $\mathbb{E}_x[(x^TAx)^2]=2\operatorname{Tr}(A^2)$ 和 $\mathbb{E}_u[(u^TAu)^2]=2\operatorname{Tr}(A^2)/(d(d+2))$（后式可由标准高斯向量的半径与方向独立得到）。所以平均平方误差至少为 $2(1-1/d)(1-n/D)$。
若直接拟合未知方向，则 $2d-1$ 个无噪声样本几乎必然足以确定目标函数。若 $v$ 给出相同观测，则每个输入都垂直于 $u-v$ 或 $u+v$，其中一组至少含 $d$ 个输入，而任意 $d$ 个高斯输入几乎必然张成全空间，故 $v=\pm u$。这说明学习方向的潜在优势，具体训练算法能否恢复该方向仍须另证。
(2) **单神经元重参数化与核尺度**：用 $f_{a,b}(x)=a\max(0,bx)$ 拟合单个样本 $(2,1)$，取平方损失 $L=\frac{1}{2}(f_{a,b}(2)-1)^2$。初值 $(1,1)$ 与 $(1/4,4)$ 给出相同的预测函数，单点 NTK $K=4(a^2+b^2)$ 却分别为 $8$ 与 $64.25$。取学习率 $\eta=0.05$，同步更新两个参数。第一步后，前者的损失由 $0.5$ 降至 $0.1922$，后者升至约 $2.4035$（习题 17.3）。后者经历数次振荡，第 $17$ 步达到 $(a,b)\approx(-0.2111,-0.0085)$。此时 $b<0$，神经元对该样本失活，梯度为零，损失停在 $0.5$。

## 17.2 过参数化泛化、自适应优化与神经标度律

### 17.2.1 隐式偏置、双下降与良性过拟合

在行满秩线性回归中，当参数维数 $p$ 超过样本数 $n$ 时，存在一个 $(p-n)$ 维仿射子空间上的无穷多解均达到零经验损失。梯度下降为何不选出一个泛化极差的插值解？答案在于算法本身的**隐式偏置**（implicit bias）。

> [!IMPORTANT] 定理 17.9（梯度下降的最小范数与最大间隔隐式偏置）
> 1. **回归最小范数偏置**：设欠定线性系统 $Xw=y$（$X\in{\mathbb{R}}^{n\times p},\,y\in\operatorname{range}(X)$）。从 $w^{(0)}=0$ 出发对 $\frac{1}{2}\|Xw-y\|_2^2$ 执行梯度下降 $w^{(k+1)}=w^{(k)}-\eta X^T(Xw^{(k)}-y)$（$0<\eta<2/\|X\|_2^2$），则 $w^{(k)}$ 收敛至唯一最小欧氏范数插值解 $w^\dagger = \operatorname*{arg\,min}_{Xw=y}\|w\|_2$。
> 2. **分类最大间隔偏置**：设二分类数据 $\{(x_i,y_i)\}_{i=1}^n$（$y_i\in\{\pm 1\}$）线性可分，记最大几何间隔与唯一最大间隔单位方向为
>
> $$
> \gamma^* \coloneqq \max_{\|u\|_2=1}\min_{1\le i\le n} y_i x_i^T u > 0,
>     \qquad
>     u^* \coloneqq \operatorname*{arg\,max}_{\|u\|_2=1}\min_{1\le i\le n} y_i x_i^T u.
> $$
>
>   考虑对数指数损失 $G(w) \coloneqq \log\bigl(\frac{1}{n}\sum_{i=1}^n e^{-y_i x_i^T w}\bigr)$（各样本间隔均趋于正无穷时，平均逻辑损失渐近等于 $e^{G(w)}$）的梯度流 $\dot{w}(t) = -\nabla G(w(t))$。则参数范数发散 $\|w(t)\|_2\to\infty$，且其归一化方向收敛至**最大间隔分类器**：
>
> $$
> \lim_{t\to\infty}\min_{1\le i\le n} y_i x_i^T \frac{w(t)}{\|w(t)\|_2} = \gamma^*,
>     \qquad
>     \lim_{t\to\infty}\frac{w(t)}{\|w(t)\|_2} = u^*. \tag{17.8}
> $$

**证明.** (1) 作薄奇异值分解 $X = U\Sigma V^T$（仅保留正奇异值 $\sigma_j>0$）。每步更新增量落入 $\operatorname{range}(X^T)=\operatorname{range}(V)$，由 $w^{(0)}=0$ 归纳知 $w^{(k)}\in\operatorname{range}(V)$ 恒与 $\ker(X)$ 正交。沿第 $j$ 个右奇异向量坐标 $c_j^{(k)}\coloneqq v_j^T w^{(k)}$ 满足 $c_j^{(k+1)}=(1-\eta\sigma_j^2)c_j^{(k)}+\eta\sigma_j u_j^T y$。因 $|1-\eta\sigma_j^2|<1$，迭代线性收敛至 $c_j^*=u_j^T y/\sigma_j$，即 $w^\infty = V\Sigma^{-1}U^T y$ 满足 $Xw^\infty=UU^T y=y$。任一其他插值解皆形如 $w^\infty + h$（$h\in\ker X\perp w^\infty$），由勾股定理 $\|w^\infty+h\|_2^2 = \|w^\infty\|_2^2 + \|h\|_2^2$ 即证唯一最小范数性。

(2) 计算梯度 $\nabla G(w) = -\sum_{i=1}^n \alpha_i(w) y_i x_i$，其中软最大权重 $\alpha_i(w) \coloneqq \frac{e^{-y_i x_i^T w}}{\sum_j e^{-y_j x_j^T w}} > 0$ 且 $\sum_{i=1}^n\alpha_i(w)=1$。利用最大间隔单位向量 $u^*$ 与 Cauchy–Schwarz 不等式得梯度范数一致正下界：

$$
\|\nabla G(w)\|_2
  \ge \bigl\langle -\nabla G(w),\, u^*\bigr\rangle
  = \sum_{i=1}^n \alpha_i(w)\,(y_i x_i^T u^*)
  \ge \gamma^* > 0. \tag{17.9}
$$

再由 Log-Sum-Exp 夹逼恒等式 $\max_i z_i - \log n \le \log(\frac{1}{n}\sum_i e^{z_i}) \le \max_i z_i$（取 $z_i=-y_i x_i^T w$），有 $-\log n - \min_i y_i x_i^T w \le G(w) \le -\min_i y_i x_i^T w$。沿梯度流 $\frac{\mathrm{d}}{\mathrm{d} t}G(w(t)) = -\|\nabla G(w(t))\|_2^2$，积分并应用 (17.9) 得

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

带噪回归的风险常在插值阈值附近出现尖峰。下面的高斯模型可精确分离偏差与方差，揭示双下降中的这一机制。这里每个维度下模型均正确设定，欠参数区的风险随 $p$ 增大而上升。若要出现更早的第一段下降，还可考虑随维度增加而减小的模型逼近误差。

> [!IMPORTANT] 定理 17.10（无岭最小范数插值的精确双下降与 $p/n\to 1$ 方差发散）
> 设设计矩阵 $X\in{\mathbb{R}}^{n\times p}$ 的元素独立同分布于 $\mathcal{N}(0,1)$，观测模型为 $y = X\theta^* + \xi$（噪声 $\xi\sim\mathcal{N}(0,\sigma^2 I_n)$，$\sigma>0$，独立于 $X$）。记最小 $\ell_2$ 范数插值/最小二乘估计为 $\widehat\theta \coloneqq X^\dagger y$，其在独立新样本 $x_{\mathrm{new}}\sim\mathcal{N}(0,I_p)$ 上的期望超额预测风险为 $R(\widehat\theta) \coloneqq \mathbb{E}_{X,\xi}\|\widehat\theta - \theta^*\|_2^2$。则：
>
> $$
> R(\widehat\theta) = \begin{cases}
>     \displaystyle \sigma^2 \frac{p}{n - p - 1}, & p \le n - 2\quad\text{（欠参数区）}, \\[9pt]
>     \displaystyle +\infty, & |p - n| \le 1\quad\text{（插值发散阈值）}, \\[6pt]
>     \displaystyle \|\theta^*\|_2^2\!\left(1 - \frac{n}{p}\right) + \sigma^2 \frac{n}{p - n - 1}, & p \ge n + 2\quad\text{（过参数区）}.
>   \end{cases} \tag{17.10}
> $$
>
> 进一步，若改用岭回归 $\widehat\theta_\lambda = (X^T X + \lambda I_p)^{-1} X^T y$（$\lambda>0$），给定 $X$（正奇异值 $\sigma_j$），方差项由 $\sigma^2\sum_j \sigma_j^{-2}$ 平滑为 $\sigma^2\sum_j \frac{\sigma_j^2}{(\sigma_j^2+\lambda)^2} \le \frac{\sigma^2\min(n,p)}{4\lambda}$，从而消除了 $p=n$ 处的奇异尖峰。

**证明.** 利用卷七第 4 章高斯矩阵几乎必然行/列满秩性质，分两区计算期望风险（由 $\mathbb{E}[\xi]=0$，偏差与方差交叉项为 $0$）。

**欠参数区（$p\le n-2$）**：$\widehat\theta = (X^T X)^{-1}X^T y = \theta^* + (X^T X)^{-1}X^T\xi$ 无偏，故风险纯为方差：

$$
R(\widehat\theta) = \sigma^2 \mathbb{E}\bigl[\operatorname{Tr}\bigl((X^T X)^{-1}\bigr)\bigr].
$$

计算逆 Wishart 矩阵 $(X^T X)^{-1}$ 的第 $j$ 个对角元：由分块矩阵求逆公式，$[(X^T X)^{-1}]_{jj} = \|P_{\perp,-j} X_{\cdot j}\|_2^{-2}$，其中 $P_{\perp,-j}$ 是向其余 $p-1$ 列正交补空间（维数为 $n-(p-1)=n-p+1$）的正交投影。因 $X_{\cdot j}\sim\mathcal{N}(0,I_n)$ 独立于其余列，由旋转不变性知 $\|P_{\perp,-j} X_{\cdot j}\|_2^2 \sim \chi_{n-p+1}^2$。利用卷七第 5 章的逆卡方期望公式 $\mathbb{E}[\chi_k^{-2}] = \frac{1}{k-2}$（$k>2$），令 $k=n-p+1\ge 3$ 得每个对角元期望为 $\frac{1}{n-p-1}$，对 $j=1,\dots,p$ 求和即得 $\sigma^2\frac{p}{n-p-1}$。

**过参数区（$p\ge n+2$）**：$\widehat\theta = X^T(X X^T)^{-1}(X\theta^* + \xi) = P_X\theta^* + X^T(XX^T)^{-1}\xi$，其中 $P_X \coloneqq X^T(XX^T)^{-1}X$ 是向 $X$ 的 $n$ 维行空间的正交投影。方差项为

$$
\sigma^2 \mathbb{E}\bigl[\operatorname{Tr}\bigl(X^T(XX^T)^{-2}X\bigr)\bigr]
  = \sigma^2 \mathbb{E}\bigl[\operatorname{Tr}\bigl((XX^T)^{-1}\bigr)\bigr]
  = \sigma^2\frac{n}{p - n - 1}
$$

（行列对称互换 $n$ 与 $p$）。偏差项为 $\mathbb{E}[\|(I_p - P_X)\theta^*\|_2^2] = \|\theta^*\|_2^2 - \mathbb{E}[(\theta^*)^T P_X \theta^*]$。因 $X$ 分布右正交不变，随机投影阵 $\mathbb{E}[P_X]$ 与一切正交矩阵交换，必为标量阵 $c I_p$；两端取迹得 $p c = \mathbb{E}[\operatorname{Tr}(P_X)] = n$，故 $c = \frac{n}{p}$，即偏差项精确为 $\|\theta^*\|_2^2(1-\frac{n}{p})$。

当 $|p-n|\le 1$ 时，$k = |p-n|+1\le 2$ 使 $\mathbb{E}[\chi_k^{-2}]=+\infty$，导致插值阈值处方差发散。最后，岭回归估计噪声项为 $V\operatorname{diag}(\frac{\sigma_j}{\sigma_j^2+\lambda})U^T\xi$，条件方差为 $\sigma^2\sum_j \frac{\sigma_j^2}{(\sigma_j^2+\lambda)^2}$；由均值不等式 $\sigma_j^2+\lambda \ge 2\sqrt{\lambda}\sigma_j$，每一项均一致有界于 $\frac{1}{4\lambda}$，尖峰随之消失。 $\blacksquare$

在定理 17.10 的各向同性设计下，当 $p\to\infty$ 时方差虽趋于 $0$，但偏差 $\|\theta^*\|_2^2(1-n/p)\to\|\theta^*\|_2^2$ 并不消失。那么，何时才能在*零训练误差插值噪声*的同时，让偏差与方差*双双趋于零*（即**良性过拟合**）？

> [!IMPORTANT] 命题 17.11（良性过拟合的协方差有效秩谱机理）
> 设 $x\sim\mathcal N(0,\Sigma)$，特征值降序排列，在特征基中写 $\Sigma=\operatorname{diag}(\Lambda,D)$，其中 $\Lambda$ 含前 $k$ 个特征值。记 $\rho_k=\operatorname{Tr} D>0$，$r_k=\rho_k/\lambda_{k+1}$，$R_k=\rho_k^2/\operatorname{Tr}(D^2)$。沿用上述独立高斯噪声模型，设信号仅在前 $k$ 维，$\beta=\Lambda^{1/2}\theta^*_{1:k}$ 的范数有界。一组充分条件是 $k=o(n)$，$\delta=\rho_k/(n\lambda_k)\to0$，$r_k\ge Cn$（$C$ 为充分大的常数）且 $n/R_k\to0$。此时以趋于一的概率，最小范数插值器的条件超额预测风险满足
>
> $$
> \mathbb{E}_\xi[\|\Sigma^{1/2}(\widehat\theta-\theta^*)\|_2^2\mid X]
>   =O\!\left(\delta^2+\sigma^2\left(\frac{k}{n}+\frac{n}{R_k}\right)\right)\to0 .
> $$

**证明.** 写 $X=[Z\Lambda^{1/2},H]$，其中 $Z$ 为标准高斯矩阵，$H$ 各行独立服从 $\mathcal N(0,D)$，记 $A=HH^T$。以趋于一的概率，$Z^TZ$ 的谱位于 $[n/2,2n]$，$A$ 的谱位于 $[\rho_k/2,2\rho_k]$，且 $\operatorname{Tr}(HDH^T)\le2n\operatorname{Tr}(D^2)$。前两项可分别对单位球的 $1/4$-网使用高斯平方和集中：固定单位向量 $v$ 时 $v^TAv$ 为权重 $\lambda_j$（$j>k$）的独立卡方和，相对偏差超过 $1/4$ 的概率至多 $2e^{-c\min(R_k,r_k)}$，足以控制至多 $9^n$ 个网点；$Z^TZ$ 同理。第三项由方差 $2n\operatorname{Tr}(D^4)$ 及 Chebyshev 不等式得到。
由最小范数公式，$\widehat\beta=\Lambda^{1/2}\widehat\theta_{1:k}=B Z^TA^{-1}y$，其中 $B=(Z^TA^{-1}Z+\Lambda^{-1})^{-1}$。故 $\|B\|_2=O(\rho_k/n)$，头部偏差 $-B\Lambda^{-1}\beta$ 范数为 $O(\delta)$，噪声系数矩阵 $B Z^TA^{-1}$ 的谱范数为 $O(n^{-1/2})$、秩至多为 $k$，给出方差 $O(\sigma^2 k/n)$。
尾部估计为 $H^TA^{-1}(y-Z\widehat\beta)=H^T(XX^T)^{-1}y$。由第一式及 $\|D^{1/2}H^TA^{-1}\|_2^2\le 2\lambda_{k+1}/\rho_k$，尾部预测偏差平方为 $O(n\delta^2/r_k)$。由第二式及 $XX^T\succeq A$，预测方差至多 $4\sigma^2\operatorname{Tr}(HDH^T)/\rho_k^2=O(\sigma^2 n/R_k)$。相加即证。 $\blacksquare$

#### 例 17.12（插值阈值处的双侧发散峰与双特征谱良性过拟合）

取样本量 $n=40$、噪声 $\sigma=1$、零信号 $\theta^*=0$ 的各向同性高斯回归。代入定理 17.10 精确公式 (17.10)：当特征数 $p$ 依次取 $10,36,44,120$ 时，期望超额风险依次为 $\frac{10}{29}\approx 0.345$、$\frac{36}{3}=12.0$、$\frac{40}{3}\approx 13.33$ 与 $\frac{40}{79}\approx 0.506$——在 $p=40$ 两侧均急剧攀升形成双侧发散尖峰，且右侧 $R(n+\Delta)=\frac{n}{\Delta-1}$ 略高于左侧 $R(n-\Delta)=\frac{n-\Delta}{\Delta-1}$ 而不呈镜像对称，进入远端过参数区后则显著回落。进一步，若将 $p$ 个特征的协方差设为“$k=1$ 维主方向 $\lambda_1=1$ 加 $p-1$ 维极小各向同性尾 $\lambda_2=\cdots=\lambda_p=\varepsilon$”（取 $\varepsilon = n^{-3/2}$ 与 $p = n^2$），则尾部有效秩 $r_1(\Sigma)=R_1(\Sigma) = p - 1 \approx n^2 \gg n$，且尾总能量 $\rho_1 = (p-1)\varepsilon \approx n^{1/2} \ll n\lambda_1$，从而既保证头部信号收缩偏差趋零，又能在训练集上零误差吸收全部高斯噪声并把测试预测方差压至 $O(1/n)\to 0$。

### 17.2.2 自适应优化器（Adam）与稳定性边缘

在大规模深度学习（尤其是 Transformer 预训练）中，各层与各参数坐标的梯度尺度及 Hessian 曲率往往跨越数个数量级。标准固定步长梯度下降难以兼顾不同块曲率，实践与理论因而聚焦于按坐标自适应预条件的 **Adam** 算法，以及有限步长非线性训练中反常却普遍存在的**稳定性边缘**（Edge of Stability）现象。

> [!IMPORTANT] 命题 17.13（Adam 自适应预条件、SignGD 极限与非收敛警示）
> 给定第 $t$ 步随机梯度 $g_t\in{\mathbb{R}}^P$、指数滑动衰减系数 $\beta_1,\beta_2\in[0,1)$ 与数值稳定项 $\epsilon > 0$，**Adam 优化器**维护一阶动量 $m_t$ 与二阶逐坐标平方矩 $v_t$：
>
> $$
> \begin{aligned}
>   m_t &= \beta_1 m_{t-1} + (1-\beta_1) g_t,
>   \qquad
>   v_t = \beta_2 v_{t-1} + (1-\beta_2) g_t^{\odot 2}, \\
>   \theta_t &= \theta_{t-1} - \eta\,\frac{\widehat{m}_t}{\sqrt{\widehat{v}_t} + \epsilon},
> \end{aligned} \tag{17.11}
> $$
>
> 其中偏差校正项为 $\widehat{m}_t \coloneqq m_t/(1-\beta_1^t)$、$\widehat{v}_t \coloneqq v_t/(1-\beta_2^t)$（$\odot$ 与除、开方均逐坐标运算）。
>
> 1. **SignGD 极限与 $\ell_\infty$ 最速下降**：当 $\beta_1=\beta_2=0$ 且 $\epsilon\to 0^+$ 时，式 (17.11) 退化为符号梯度下降 $\theta_t = \theta_{t-1} - \eta\operatorname{sign}(g_t)$，它精确对应 $\ell_\infty$ 球约束下的最速下降方向 $\operatorname*{arg\,min}_{\|u\|_\infty\le 1}\langle g_t, u\rangle$。若使用同一矩阵缩放整个梯度历史 $\widetilde{g}_t = D g_t$（$D\succ 0$ 为正对角阵），则 Adam（$\epsilon=0$，矩估计从零启动，分母非零）的每步更新量 $-\eta\,\widehat{m}_t/\sqrt{\widehat{v}_t}$ 完全不变（梯度尺度不变性）。这是因为一阶矩与二阶矩分别左乘 $D$ 与 $D^2$。
> 2. **在线凸非收敛性与修正**：当 $\beta_2$ 过小导致二阶矩 $v_t$ 快速遗忘罕见大梯度时，存在一维在线凸问题使 Adam 步长有效扩大并违背遗憾收敛（Reddi–Kale–Kumar 反例）；可通过单调化历史二阶矩（AMSGrad：$v_t^{\max} = \max(v_{t-1}^{\max}, v_t)$）配合适当步长与动量条件得到遗憾界。仅把固定的 $\beta_2<1$ 调大并不能排除全部反例。在施加权重衰减时，**AdamW** 将权重衰减从预条件梯度中解耦（直接执行 $\theta_t \gets (1-\eta\lambda)\theta_{t-1} - \eta\,\widehat{m}_t/(\sqrt{\widehat{v}_t}+\epsilon)$），使各坐标按同一比例收缩，一般不等于对加了 $\ell_2$ 惩罚的损失应用 Adam。

全批量梯度下降 $\theta_{t+1}=\theta_t-\eta\nabla L(\theta_t)$ 在二次目标上沿曲率 $S>2/\eta$ 的方向将非零误差乘以 $1-\eta S<-1$。对非线性目标，局部锐度 $S(\theta)=\lambda_{\max}(\nabla^2 L(\theta))$ 越过该阈值并不能单独判定轨迹是否发散。

#### 例 17.14（稳定性边缘（Edge of Stability）与三次自稳定机理）

在光滑非线性神经网络上以固定步长 $\eta$ 运行全批量梯度下降时，有些轨迹会经历两个阶段：(1) **渐进锐化**（progressive sharpening），锐度 $S(\theta_t)$ 随训练逐渐上升直至触及临界阈值 $2/\eta$；(2) **稳定性边缘（EoS）**，当 $S(\theta_t) \ge 2/\eta$，迭代并不发散，而是沿最大特征向量 $u_1$ 产生有界振荡，锐度 $S(\theta_t)$ 在 $2/\eta$ 上下小幅徘徊，同时训练损失虽非单调但长期持续下降。

考虑局部模型 $L(z,x)=L_0(z)+S(z)x^2/2$，其中 $x$ 是高曲率方向坐标，$z$ 是其余坐标，$S(z)>0$。更新 $x_{t+1}=(1-\eta S(z_t))x_t$ 在 $S(z_t)>2/\eta$ 时会放大非零振幅，而 $z$ 的更新除 $-\eta\nabla L_0(z_t)$ 外还包含三阶耦合带来的项

$$
-\frac{\eta}{2}\,x_t^2\,\nabla S(z_t).
$$

这一项在一阶近似下使 $S$ 减小，振幅越大，反馈越强。若锐度回到 $0<S<2/\eta$，振荡就会衰减。能否实现这种自稳定还取决于其他方向的漂移与步长。例如 $S$ 为常数且超过阈值时，上述反馈为零。

### 17.2.3 神经标度律与数据/核谱幂律衰减

现代大规模深度学习（尤其是大语言模型）呈现出跨越多达数个数量级的平滑幂律经验规律：测试交叉熵损失随模型参数量 $N$、训练数据量 $D$ 与总算力 $C$ 呈稳定幂律下降。这一**神经标度律**（neural scaling laws）既服从约束优化的算力分配律，又能从高维核与数据的谱幂律衰减中获得第一性原理推导。

> [!IMPORTANT] 命题 17.15（计算最优神经标度律与核谱幂律推导）
> 1. **算力最优参数–数据分配**：设超额测试损失遵循可加幂律分解
>
> $$
> L(N, D) = L_\infty + A\, N^{-\alpha_N} + B\, D^{-\alpha_D} \tag{17.12}
> $$
>
>   （$L_\infty$ 为数据内在不可约熵，$A,B,\alpha_N,\alpha_D > 0$），且单遍训练总浮点算力近似满足 $C \approx c_0 N D$（对标准密集 Transformer，$c_0 \approx 6$）。在固定算力预算 $C$ 下极小化 (17.12)，由 Lagrange 乘子法立得最优模型规模、最优数据量与最优超额损失的精确幂律：
>
> $$
> \begin{aligned}
> N^*(C) &\propto C^{\frac{\alpha_D}{\alpha_N + \alpha_D}},
>     \qquad
>     D^*(C) \propto C^{\frac{\alpha_N}{\alpha_N + \alpha_D}}, \\
>     L(N^*, D^*) - L_\infty &\propto C^{-\frac{\alpha_N \alpha_D}{\alpha_N + \alpha_D}}.
> \end{aligned}
> $$
>
>   特别地，当 $\alpha_N \approx \alpha_D$ 时，参数量与数据量应按*相同比例* $N^*, D^* \propto C^{1/2}$ 同步扩张（即算力最优缩放律）。
> 2. **从数据/核谱衰减推导幂律指数**：考虑高维核回归或随机特征模型，设总体协方差（或核积分算子）特征值按幂律衰减 $\lambda_k \asymp k^{-a}$（$a > 1$），真实目标函数在特征基上的展开能量按幂律衰减 $\lambda_k (w_k^*)^2 \asymp k^{-b}$（$b > 1$，这里分析按谱截断的理想化模型）。
>
> - **模型容量截断**：假设用 $N$ 个参数仅解析前 $N$ 个主特征模态，截断尾和给出逼近误差 $\sum_{k>N}\lambda_k (w_k^*)^2 \asymp \sum_{k>N} k^{-b} \asymp N^{-(b-1)}$，故模型标度指数为 $\alpha_N = b - 1$；
> - **样本统计误差**：给定 $D$ 个带噪样本（方差 $\sigma^2 > 0$），平衡有效截断模态 $k_{\mathrm{eff}}$ 的平方偏差 $k_{\mathrm{eff}}^{-(b-1)}$ 与方差 $\sigma^2 k_{\mathrm{eff}} / D$ 得 $k_{\mathrm{eff}} \asymp D^{1/b}$，导出数据标度指数 $\alpha_D = \frac{b-1}{b}$（与卷七第 6 章的非参数极小极大率 $D^{-\frac{2\beta}{2\beta+d}}$ 在 $2\beta/d = b-1$ 处精确重合；无噪时若还能稳定解析与 $D$ 成正比的模态，截断模型才给出 $\alpha_D=b-1$）。

## 17.3 现代架构数学理论与科学机器学习

### 17.3.1 Transformer 与自注意力机制的数学理论

与仅处理定长向量或局部卷积邻域的传统网络不同，**Transformer** 在不使用位置编码与顺序掩码时，通过**自注意力**（self-attention）在序列全部词元之间建立置换等变的全局动态耦合。从数学视角看，自注意力同时是数据依赖的核平滑算子、球面上的相互作用粒子系统，以及能够在前向推理中隐式执行梯度下降的元学习器。

> [!NOTE] 定义 17.16（缩放点积自注意力与球面相互作用粒子流）
> 设输入词元矩阵为 $X = [x_1,\dots,x_T]^T \in {\mathbb{R}}^{T\times d}$，查询、键、值投影矩阵分别为 $W_Q, W_K\in{\mathbb{R}}^{d\times d_k}$ 与 $W_V\in{\mathbb{R}}^{d\times d_v}$，逆温度 $\beta \coloneqq d_k^{-1/2}$。
>
> 1. **自注意力作为核平滑**：单头缩放点积自注意力定义为
>
> $$
> \begin{aligned}
>     \mathrm{Attn}(X)_i
>     &\coloneqq \sum_{j=1}^{T} P_{ij}(X)\, W_V^T x_j, \\
>     P_{ij}(X)
>     &\coloneqq \frac{\exp\!\bigl(\beta \langle W_Q^T x_i,\, W_K^T x_j\rangle\bigr)}{\sum_{\ell=1}^{T}\exp\!\bigl(\beta \langle W_Q^T x_i,\, W_K^T x_\ell\rangle\bigr)}.
>   \end{aligned} \tag{17.13}
> $$
>
>   矩阵 $P(X) = (P_{ij}(X))$ 为依赖数据的行随机 Markov 转移阵（各行和为 $1$），故 (17.13) 正是卷七第 6 章 Nadaraya–Watson 核回归在学习内积核上的非对称推广；多头注意力则是多个平行子空间核平滑的线性拼接。
> 2. **球面相互作用粒子动力学**：考虑查询、键投影均为恒等的简化模型，每个残差小步后用 $x\mapsto x/\|x\|_2$ 归一化（标准 LayerNorm 还涉及中心化等操作）。令步长趋于零，词元经验测度 $\mu_t = \frac{1}{T}\sum_{i=1}^T \delta_{x_i(t)}$ 的演化遵循球面切空间上的相互作用常微分方程：
>
> $$
> \dot{x}_i(t)
>     = \operatorname{Proj}_{T_{x_i} S^{d-1}}\!\left(\sum_{j=1}^{T} \frac{e^{\beta\langle x_i, x_j\rangle}}{\sum_{\ell=1}^T e^{\beta\langle x_i, x_\ell\rangle}}\, V x_j\right).
> $$
>
>   当值矩阵 $V = I_d$ 且以常数 $T$ 替代行相关分母时，该系统恰是球面交互能量 $\mathcal{E}(\mu) \coloneqq -\frac{1}{2\beta}\iint_{S^{d-1}\times S^{d-1}} e^{\beta\langle x,y\rangle}\,\mathrm{d}\mu(x)\mathrm{d}\mu(y)$ 在球面 Wasserstein 几何下的梯度流（若采用全局对称分母 $\frac{1}{T}\sum_{a,b}e^{\beta\langle x_a,x_b\rangle}$，则对应对数能量 $-\frac{1}{2\beta}\log\iint e^{\beta\langle x,y\rangle}\,\mathrm{d}\mu\mathrm{d}\mu$），解释了深层注意力词元自发聚簇（亚稳态聚类）的动力学行为。

纯自注意力层对各词元的值作加权平均。当词元彼此足够接近时，各行注意力权重也趋于一致，使词元之间的差异随深度迅速减小。

> [!IMPORTANT] 定理 17.17（纯自注意力的双指数秩坍缩）
> 设词元矩阵 $X\in{\mathbb{R}}^{T\times d}$，记行均值投影阵 $J \coloneqq \frac{1}{T}\mathbf{1}\mathbf{1}^T$ 与去中心化残差矩阵 $X_\perp \coloneqq (I_T - J) X$（衡量 $X$ 距共识子空间 $\{\mathbf{1} c^T : c\in{\mathbb{R}}^d\}$ 的 Frobenius 距离）。考察纯自注意力迭代 $X^{(\ell+1)} = P(X^{(\ell)}) X^{(\ell)} W_V$。设常数 $M>0$ 使各层权重满足 $\beta\|W_Q W_K^T\|_2 \|W_V\|_2 \le M$，则单层迭代满足三次估计
>
> $$
> \bigl\|X_\perp^{(\ell+1)}\bigr\|_F
>   \le M\,\bigl\|X_\perp^{(\ell)}\bigr\|_F^3. \tag{17.14}
> $$
>
> 若初值满足 $\gamma_0 \coloneqq \sqrt{M}\,\|X_\perp^{(0)}\|_F < 1$，则词元矩阵到共识子空间的距离随层数 $L$ 按**双指数速度**衰减，
>
> $$
> \bigl\|X_\perp^{(L)}\bigr\|_F \le M^{-1/2}\,\gamma_0^{3^L}.
> $$

**证明.** 记 $A \coloneqq W_Q W_K^T$，将第 $i$ 个词元分解为 $x_i = \bar{x} + \tilde{x}_i$（其中 $\bar{x} = \frac{1}{T}\sum_j x_j$，$\tilde{x}_i^T$ 为 $X_\perp$ 的第 $i$ 行）。第 $i$ 行注意力 logits 为

$$
s_{ij} \coloneqq \beta x_i^T A x_j
  = \underbrace{\beta(\bar{x}^T A \bar{x} + \tilde{x}_i^T A \bar{x})}_{\text{与 } j \text{ 无关}}
    + \beta\bar{x}^T A \tilde{x}_j + \beta\tilde{x}_i^T A \tilde{x}_j.
$$

因 $\mathrm{Softmax}$ 对每个向量加上常数偏移不变，故 $P_{i,\cdot} = \mathrm{Softmax}\bigl(u + \delta_i\bigr)$，其中向量 $u_j \coloneqq \beta\bar{x}^T A\tilde{x}_j$ 完全不依赖行指标 $i$，而 $(\delta_i)_j \coloneqq \beta\tilde{x}_i^T A\tilde{x}_j$。令与行指标无关的基准概率分布 $q \coloneqq \mathrm{Softmax}(u)$。由于 $\mathrm{Softmax}(z)$ 的 Jacobian 矩阵 $\operatorname{diag}(p) - p p^T \preceq \operatorname{diag}(p) \preceq I_T$ 谱范数不超过 $1$，故 $\mathrm{Softmax}$ 是 $\ell_2$-到-$\ell_2$ 的 $1$-Lipschitz 映射，从而

$$
\|P_{i,\cdot} - q\|_2
  \le \|\delta_i\|_2
  = \beta\,\|X_\perp A^T \tilde{x}_i\|_2
  \le \beta\|A\|_2\,\|\tilde{x}_i\|_2\,\|X_\perp\|_F.
$$

对 $i=1,\dots,T$ 平方求和并开方，得 $\|P - \mathbf{1} q^T\|_F \le \beta\|A\|_2 \|X_\perp\|_F^2$。最后，注意到行随机阵满足 $P\mathbf{1}=\mathbf{1}$ 且 $(I_T - J)\mathbf{1}=0$，故 $(I_T - J)\mathbf{1}q^T = 0$ 且 $P X = P(\mathbf{1}\bar{x}^T + X_\perp) = \mathbf{1}\bar{x}^T + P X_\perp$，直接算得

$$
\begin{aligned}
\bigl\|(I_T - J) P X W_V\bigr\|_F
  &= \bigl\|(I_T - J)(P - \mathbf{1}q^T) X_\perp W_V\bigr\|_F \\
  &\le \|P - \mathbf{1}q^T\|_F\,\|X_\perp\|_F\,\|W_V\|_2
   \le \beta\|A\|_2\|W_V\|_2\,\|X_\perp\|_F^3,
\end{aligned}
$$

即证 (17.14)；递推 $L$ 次即得双指数衰减 $\gamma_0^{3^L}$。 $\blacksquare$

在标准 Transformer 块 $X^{(\ell+1)} = \mathrm{LN}\bigl(X^{(\ell)} + \mathrm{Attn}(X^{(\ell)})\bigr)$ 中，残差连接保留了一条直接传递词元差异的路径，纯自注意力的三次估计因而不再直接适用。层归一化也会影响词元的可分性。例如，若归一化前的两行满足 $z_2=z_1+c\mathbf{1}_d$，则减去各自行均值后两行完全相同，后续共享参数的逐词元 MLP 也无法将它们区分开。

自注意力架构的一项重要涌现能力是**上下文学习**（in-context learning, ICL）：无需更新模型权重，仅将若干输入–标签演示对拼入提示词（prompt），前向传播即可准确预测新查询的标签。下面的构造揭示：线性自注意力层在前向传播中精确模拟了对上下文损失的梯度下降。

> [!IMPORTANT] 命题 17.18（上下文学习作为隐式梯度下降）
> 给定上下文回归演示集 $\{(x_i, y_i)\}_{i=1}^n$ 与查询向量 $x_{\mathrm{query}}\in{\mathbb{R}}^d$，将其打包为 $(d+1)\times(n+1)$ 提示词矩阵
>
> $$
> E^{(0)} \coloneqq \begin{pmatrix}
>     x_1 & \cdots & x_n & x_{\mathrm{query}} \\
>     -y_1 & \cdots & -y_n & 0
>   \end{pmatrix}.
> $$
>
> 考虑 $L$ 层带上下文掩码（仅对前 $n$ 列演示词元求和）的残差线性自注意力更新：
>
> $$
> E^{(\ell+1)}
>   = E^{(\ell)} + W_P W_V E^{(\ell)} M_{\mathrm{ctx}} \frac{(W_K E^{(\ell)})^T (W_Q E^{(\ell)})}{n},
> $$
>
> 其中掩码矩阵 $M_{\mathrm{ctx}} \coloneqq \operatorname{diag}(1,\dots,1,0)$。选取分块权重矩阵 $W_Q^T W_K = \bigl(\begin{smallmatrix} I_d & 0 \\ 0 & 0 \end{smallmatrix}\bigr)$ 与 $W_P W_V = \bigl(\begin{smallmatrix} 0 & 0 \\ 0 & -\eta \end{smallmatrix}\bigr)$（$\eta > 0$）。则前向传递 $L$ 层后，输出矩阵 $E^{(L)}$ 的右下角（查询标签槽位）精确等于从零出发对上下文经验平方损失 $\widehat{L}_{\mathrm{ctx}}(w) \coloneqq \frac{1}{2n}\sum_{i=1}^n (\langle w, x_i\rangle - y_i)^2$ 执行 $L$ 步步长为 $\eta$ 的梯度下降所得预测 $\langle w^{(L)}, x_{\mathrm{query}}\rangle$。

**证明.** 对 $\ell$ 归纳证明：$E^{(\ell)}$ 的前 $d$ 行恒为 $[x_1,\dots,x_n,x_{\mathrm{query}}]$，最后一行（记作 $[r_1^{(\ell)},\dots,r_n^{(\ell)}, r_{n+1}^{(\ell)}]$）满足 $r_j^{(\ell)} = \langle w^{(\ell)}, x_j\rangle - y_j$（$1\le j\le n$）与 $r_{n+1}^{(\ell)} = \langle w^{(\ell)}, x_{\mathrm{query}}\rangle$，其中 $w^{(0)}=0$、$w^{(\ell+1)} = w^{(\ell)} - \eta\nabla\widehat{L}_{\mathrm{ctx}}(w^{(\ell)})$。$\ell=0$ 时按初值构造直接成立。由分块矩阵乘法，前 $d$ 行增量为零，最后一行第 $j$ 列按如下更新：

$$
\begin{aligned}
r_j^{(\ell+1)}
  &= r_j^{(\ell)} - \frac{\eta}{n}\sum_{i=1}^{n} r_i^{(\ell)}\langle x_i, x_j\rangle \\
  &= r_j^{(\ell)} + \left\langle -\frac{\eta}{n}\sum_{i=1}^{n} \bigl(\langle w^{(\ell)}, x_i\rangle - y_i\bigr) x_i,\; x_j\right\rangle.
\end{aligned}
$$

记括号内增量向量为 $\Delta w^{(\ell)} = -\eta\nabla\widehat{L}_{\mathrm{ctx}}(w^{(\ell)})$，则 $w^{(\ell+1)} = w^{(\ell)} + \Delta w^{(\ell)}$，立得对 $j\le n$ 有 $r_j^{(\ell+1)} = \langle w^{(\ell+1)}, x_j\rangle - y_j$，对查询位 $j=n+1$ 有 $r_{n+1}^{(\ell+1)} = \langle w^{(\ell+1)}, x_{\mathrm{query}}\rangle$，归纳完成。（若允许 $W_Q^T W_K$ 学习一般对称正定块 $M$，则实现带预条件矩阵 $M$ 的预处理梯度下降。） $\blacksquare$

### 17.3.2 图神经网络（MPNN）与 Weisfeiler–Leman 表达能力定理

当数据自然呈现为不规则拓扑图（如分子图、社交网络或有限元网格）时，神经网络必须尊重顶点重排的置换等变性。**消息传递图神经网络**（MPNN）的图区分能力与经典图论中的 **Weisfeiler–Leman（WL）颜色细化测试**存在精确代数等价。

> [!NOTE] 定义 17.19（消息传递图神经网络（MPNN）与 $1$-WL 颜色细化）
> 设带节点初始特征的图 $G=(V,E,\{x_v\}_{v\in V})$，记节点 $v$ 的邻域为 $N(v)$，多重集记作 $\{\!\{\cdot\}\!\}$。
>
> 1. **消息传递图神经网络**（MPNN）：自 $h_v^{(0)} = x_v$ 出发，逐层按邻域多重集置换不变聚合与更新生成节点嵌入，最终汇总为图级表示：
>
> $$
> \begin{aligned}
>     h_v^{(\ell+1)}
>     &= \mathrm{UPD}^{(\ell)}\!\left(h_v^{(\ell)},\;
>         \mathrm{AGG}^{(\ell)}\bigl(\{\!\{h_u^{(\ell)} : u\in N(v)\}\!\}\bigr)\right), \\
>     h_G &= \mathrm{READOUT}\bigl(\{\!\{h_v^{(L)} : v\in V\}\!\}\bigr).
>   \end{aligned} \tag{17.15}
> $$
> 2. **$1$-WL 颜色细化测试**（$1$-dimensional Weisfeiler–Leman test）：自 $c_v^{(0)} = x_v$ 起，用全局单射哈希函数迭代更新颜色 $c_v^{(\ell+1)} = \mathrm{HASH}\bigl(c_v^{(\ell)},\, \{\!\{c_u^{(\ell)} : u\in N(v)\}\!\}\bigr)$；若两图 $G,H$ 在第 $\ell$ 轮后的颜色多重集不同，则判定为非同构。

> [!IMPORTANT] 定理 17.20（MPNN 与 Weisfeiler–Leman（$1$-WL / $k$-WL）表达能力定理）
> 1. **$1$-WL 表达能力上界**：任意 $L$ 层消息传递神经网络 (17.15) 的区分能力均严格不超过 $L$ 轮 $1$-WL 测试：若对两节点（或两图）满足 $c_v^{(L)} = c_w^{(L)}$（或颜色多重集相等），则必有 $h_v^{(L)} = h_w^{(L)}$（及 $h_G = h_H$）。特别地，任何标准 MPNN 均无法区分 $1$-WL 等价的非同构图（例如初始颜色全相同时，单 $6$-圈 $C_6$ 与两个不交三角形 $C_3\sqcup C_3$ 皆为 $2$-正则图，每轮 $1$-WL 对全部顶点赋予完全相同颜色）。
> 2. **图同构网络（GIN）达到 $1$-WL 上界**：若聚合、更新及图级读出对实际出现的输入均为单射，上述归纳也可反向进行，故 MPNN 与 $1$-WL 的区分能力相同。对有限标签、图规模有界的图族，可将各轮颜色编码为独热向量，取无理数 $\epsilon$，则 $(1+\epsilon)h_v+\sum_{u\in N(v)}h_u$ 的非整数分量标识自身颜色，余下的邻居计数确定整个多重集。GIN 用 MLP 将该向量映到下一轮独热编码即可。每轮可能输入有限，投影到一条使各点互异的直线，再用 ReLU 分段线性插值便可精确实现。单靠通用逼近定理不能保证在无限可数标签集上同时实现这种编码。均值或最大值聚合则可能丢失重数信息。
> 3. **高阶 $k$-WL 严格层次**：将颜色细化从单顶点推广至全体 $k$-元组 $V^k$（$k\ge2$ 时初色记录相等与邻接关系，每轮按坐标分别汇总用任意顶点替换该坐标所得的颜色多重集，再与旧色一起编码），形成严格递增的表达能力层次
>
> $$
> 1\text{-WL} = 2\text{-WL} < 3\text{-WL} < \cdots < k\text{-WL}.
> $$
>
>   高阶 $k$-GNN 与置换等变张量网络可匹配 $k$-WL 表达能力（如 $3$-WL 即可数三角形并区分 $C_6$ 与 $C_3\sqcup C_3$），代价是需表示 $|V|^k$ 个元组，每轮逐元组枚举替换点需 $O(k|V|^{k+1})$ 次访问；而 Cai–Fürer–Immerman 图族表明对任意固定 $k$，仍存在 $k$-WL 无法区分的非同构图对。

**(1) 的归纳证明.** 对层数 $\ell = 0,1,\dots,L$ 归纳证明：存在仅依赖参数与层数的函数 $\varphi_\ell$ 使 $h_v^{(\ell)} = \varphi_\ell(c_v^{(\ell)})$。$\ell=0$ 时 $h_v^{(0)} = x_v = c_v^{(0)}$ 直接成立。假设第 $\ell$ 层成立；因 $\mathrm{HASH}$ 单射，由 $c_v^{(\ell+1)}$ 可唯一反推出二元组 $\bigl(c_v^{(\ell)}, \{\!\{c_u^{(\ell)} : u\in N(v)\}\!\}\bigr)$，进而通过 $\varphi_\ell$ 唯一确定 $\bigl(h_v^{(\ell)}, \{\!\{h_u^{(\ell)} : u\in N(v)\}\!\}\bigr)$，从而唯一确定 $h_v^{(\ell+1)} = \mathrm{UPD}^{(\ell)}(\cdots) \eqqcolon \varphi_{\ell+1}(c_v^{(\ell+1)})$。由此 $1$-WL 颜色相同必蕴含 MPNN 嵌入完全一致。 $\blacksquare$

### 17.3.3 科学机器学习：PINN 稳定性误差分解与神经算子

将神经网络引入偏微分方程求解（科学机器学习，SciML），主要有两大范式：用网络直接参数化单个 PDE 解函数 $u_\theta(x)$ 的**物理信息神经网络**（PINN），以及直接学习从系数/初值函数空间映射到解函数空间的**神经算子**。

> [!NOTE] 定义 17.21（物理信息神经网络（PINN）与强形式配点损失）
> 考虑有界区域 $\Omega\subset{\mathbb{R}}^d$ 上的偏微分方程边值问题 $\mathcal{L}[u] = f$（于 $\Omega$ 内）与 $\mathcal{B}[u] = g$（于边界 $\partial\Omega$ 上）。**PINN** 用光滑神经网络 $u_\theta:\overline{\Omega}\to{\mathbb{R}}$ 近似解 $u$，通过第 1 章自动微分精确计算各阶偏导数 $\mathcal{L}[u_\theta]$，并在有限内部**配点** $\{x_j\}_{j=1}^{N_{\mathrm{int}}}\subset\Omega$ 与边界配点 $\{z_k\}_{k=1}^{N_{\mathrm{bd}}}\subset\partial\Omega$ 上最小化物理残差平方和：
>
> $$
> \widehat{\mathcal{J}}(\theta)
>   \coloneqq \frac{1}{N_{\mathrm{int}}}\sum_{j=1}^{N_{\mathrm{int}}} \bigl|\mathcal{L}[u_\theta](x_j) - f(x_j)\bigr|^2
>    + \alpha\,\frac{1}{N_{\mathrm{bd}}}\sum_{k=1}^{N_{\mathrm{bd}}} \bigl|\mathcal{B}[u_\theta](z_k) - g(z_k)\bigr|^2. \tag{17.16}
> $$

在有限配点上把 $\widehat{\mathcal{J}}(\theta)$ 压得很小，能否保证网络 $u_\theta$ 在整个连续区域 $\Omega$ 上逼近真实解 $u$？下面定理用 PDE 稳定性与数值求积理论给出严格答案。

> [!IMPORTANT] 定理 17.22（椭圆型 PDE 上 PINN 的稳定性–求积误差分解）
> 考察一维齐次 Dirichlet Poisson 问题 $-u''(x)=f(x)$（$x\in(0,1)$，$u(0)=u(1)=0$）。设光滑试探网络 $v\in C^2([0,1])$ 精确满足边界条件 $v(0)=v(1)=0$（例如构造硬边界 $v(x)=x(1-x)N_\theta(x)$），记解误差 $e\coloneqq v-u$，连续物理残差 $r \coloneqq -v'' - f$。将 $[0,1]$ 等分为 $N$ 段（步长 $h=1/N$），取各段中点配点 $x_j = (j-\frac{1}{2})h$（$j=1,\dots,N$）。假设残差一阶导数一致有界 $\sup_{x\in[0,1]}|r'(x)|\le M$。则连续能量误差满足分解界：
>
> $$
> \|e'\|_{L^2(0,1)}
>   \le \frac{1}{\pi}\|r\|_{L^2(0,1)}
>   \le \frac{1}{\pi}\left(\sqrt{h\sum_{j=1}^{N} r(x_j)^2} + \frac{M h}{\sqrt{12}}\right), \tag{17.17}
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

开方得 $\|r - r_h\|_{L^2} \le \frac{M h}{\sqrt{12}}$。最后由三角不等式 $\|r\|_{L^2} \le \|r_h\|_{L^2} + \|r - r_h\|_{L^2}$ 代入第一步即证 (17.17)。 $\blacksquare$

> [!WARNING] PINN 的高频谱偏置与配点混叠反例
> 定理 17.22 揭示了 PINN 实践中两个关键数值障碍：
>
> - **配点零残差但连续解全错（混叠反例）**：取 $f\equiv 0$（真解 $u\equiv 0$）与均匀配点 $x_j=(j-1/2)/N$（$j=1,\dots,N$），令 $v(x)=\sin(2N\pi x)$。在全部边界点与内部配点上，均有 $v(x_j)=0$ 且 $r(x_j)=-v''(x_j)=(2N\pi)^2\sin((2j-1)\pi)=0$，配点损失精确为 $0$。然而真实连续残差 $\|r\|_{L^2}=(2N\pi)^2/\sqrt{2}\to\infty$——原因在于 $M=\|r'\|_\infty=(2N\pi)^3$ 随 $N$ 剧烈增长，使式 (17.17) 中的求积误差项 $Mh/\sqrt{12}$ 失去控制。
> - **高频谱偏置**：宽 MLP 的 NTK 特征值随频率 $k$ 迅速衰减，但具体衰减律取决于激活函数的非线性与光滑阶数。线性或多项式激活虽无限光滑，却只诱导有限秩核，高阶频率特征值恒为零而无法拟合高频分量；具有有限光滑阶的非多项式激活在单位球面 $S^{d-1}$ 上诱导出多项式幂律衰减的 NTK 谱，例如标准 ReLU 网络的高频非零特征值满足 $\lambda_k\asymp k^{-d}$，而正整数次幂激活 $\mathrm{ReLU}^p$ 满足 $\lambda_k\asymp k^{-(d+2p-2)}$；对于 $\tanh$ 或 $\mathrm{erf}$ 等无限光滑解析激活，高频特征值更呈超多项式乃至指数级骤降。在冻结核且相应频率正好是核本征模态时，式 (17.3) 给出残差衰减因子 $e^{-\lambda_k t}$。对 PINN 还须看残差核：例如在周期域上，若输出核在 Fourier 基中对角，施加 $-\partial_{xx}$ 后残差核的特征值为 $k^4\lambda_k$，高频衰减可能被部分抵消。可结合 Fourier 特征嵌入或弱形式残差调节各模态的训练尺度。

若需对同一族 PDE 反复求解成千上万个不同系数场、源项或初值 $a\in\mathcal{A}$，每换一次输入就重新训练 PINN 代价过高。神经算子直接学习从函数空间 $\mathcal{A}$ 到解空间 $\mathcal{U}$ 的算子映射 $\mathcal{G}:\mathcal{A}\to\mathcal{U}$。

> [!NOTE] 定义 17.23（DeepONet 与 Fourier 神经算子（FNO））
> 设输入函数 $a\in\mathcal{A}(\Omega;{\mathbb{R}}^{d_a})$，输出解函数 $u=\mathcal{G}(a)\in\mathcal{U}(\Omega;{\mathbb{R}}^{d_u})$。
>
> 1. **DeepONet**：将输入函数在 $m$ 个固定传感器处采样为向量 $(a(s_1),\dots,a(s_m))$ 送入**分支网络**（branch net）输出基系数 $b_1,\dots,b_q$，同时将查询空间坐标 $y\in\Omega$ 送入**主干网络**（trunk net）输出学习基函数 $t_1(y),\dots,t_q(y)$，以内积合成算子输出：
>
> $$
> \mathcal{G}_\theta(a)(y) = \sum_{k=1}^{q} b_k\bigl(a(s_1),\dots,a(s_m)\bigr)\, t_k(y) + b_0.
> $$
> 2. **Fourier 神经算子**（FNO）：先将输入函数值与空间坐标拼接，经逐点升维映射 $P$ 提升为特征场 $v_0(x) = P(a(x), x)\in{\mathbb{R}}^{d_v}$，再堆叠 $L$ 层频域–空域积分核迭代层：
>
> $$
> v_{\ell+1}(x) = \sigma\!\left(W_\ell v_\ell(x) + b_\ell + \mathcal{F}^{-1}\bigl(R_\ell \cdot (\mathcal{F} v_\ell)\bigr)(x)\right), \tag{17.18}
> $$
>
>   最后经逐点投影 $Q$ 输出解场 $u(x) = Q(v_L(x))$。其中 $W_\ell\in{\mathbb{R}}^{d_v\times d_v}$ 与 $b_\ell\in{\mathbb{R}}^{d_v}$ 为逐点局部仿射混合，$\mathcal{F},\mathcal{F}^{-1}$ 为周期域上的 Fourier 变换与逆变换，$R_\ell(k)\in{\mathbb{C}}^{d_v\times d_v}$ 是仅对前 $k_{\max}$ 个低频模态 $|k|\le k_{\max}$ 定义的可学习复矩阵，为保持实值取 $R_\ell(-k)=\overline{R_\ell(k)}$，频域分支的高频模态截断置零。在升维输入中并入空间坐标 $x$ 打破了纯卷积层的严格平移等变性，使网络得以逼近含空间变化系数或非齐次源项的一般算子；当目标算子本身平移等变时，亦可省略坐标通道。

由于卷积定理将全局积分核 $(K_\ell v_\ell)(x) = \int_\Omega \kappa_\ell(x-y)v_\ell(y)\,\mathrm{d} y$ 转化为频域逐模态矩阵乘 $R_\ell(k)\widehat{v}_\ell(k)$，式 (17.18) 借助快速 Fourier 变换（FFT，第 6 章）仅需 $O(N\log N)$ 复杂度即可捕获全场非局部依赖（如椭圆方程 Green 函数或周期扩散传播子）。其单层频域–空域并行信息流可概括为如下交换图：

![矢量示意图](./figures/tikz-3196e24222.svg)

更重要的是，FNO 的全部参数 $\{P, Q, W_\ell, b_\ell, R_\ell(k)\}_{|k|\le k_{\max}}$ *完全独立于空间离散网格点数 $N$*。因此可在低分辨率网格（如 $N=32$）上训练一次，即可在推理阶段直接施加于高分辨率网格（如 $N=128$）作零样本超分辨率预测，误差还取决于截断、混叠和所学权重。

> [!IMPORTANT] 命题 17.24（DeepONet 与 FNO 的通用算子逼近性质）
> 设 $\Omega$ 为紧周期域，激活为连续非多项式函数，$\mathcal{K}\subset C(\Omega)$ 为紧函数集，$\mathcal{G}:\mathcal{K}\to C(\Omega)$ 为连续非线性算子，例如椭圆型 PDE 系数到解的映射。对任意容差 $\varepsilon>0$，存在有限传感器数 $m$、潜维 $q$ 与神经网络分支–主干结构的 DeepONet，以及在周期域上带坐标升维 $v_0(x)=P(a(x),x)$、有限层数 $L$ 与模态截断 $k_{\max}$ 的 FNO 架构，使在整个紧集上一致满足 $\sup_{a\in\mathcal{K}}\|\mathcal{G}_\theta(a)-\mathcal{G}(a)\|_{L^2(\Omega)}<\varepsilon$；若解族各阶空间 Sobolev 范数分别一致有界，其 Fourier 投影误差随截断频率超代数衰减。网络拟合和离散化还会引入其他误差。

#### 例 17.25（FNO 对周期线性 PDE Green 函数的精确频域对角化）

考察周期区间 $[0,2\pi)$ 上的屏蔽 Poisson 方程 $-\nu u''(x) + \gamma u(x) = a(x)$（$\nu,\gamma>0$）与热扩散演化 $u_t = \nu u_{xx}$。对源项 $a$ 作 Fourier 展开 $a(x)=\sum_{k\in{\mathbb{Z}}}\widehat{a}_k e^{\mathrm{i}kx}$，两个算子在频域中均精确对角化：

$$
\widehat{u}_k = \frac{1}{\nu k^2 + \gamma}\,\widehat{a}_k \quad\text{（屏蔽 Poisson）},
  \qquad
  \widehat{u}_k(T) = e^{-\nu k^2 T}\,\widehat{u}_k(0) \quad\text{（热核演化）}.
$$

对任一带宽截断 $k_{\max}$，对带限于 $|k|\le k_{\max}$ 的输入，令网络仅保留线性频域分支，乘子取 $R(k)=(\nu k^2+\gamma)^{-1}$ 或 $e^{-\nu k^2 T}$，其输出在任意满足 Nyquist 条件（$N > 2k_{\max}$）的离散网格上都精确复现连续 Green 函数积分算子。一般输入还存在截断及可能的采样混叠。对非线性周期黏性 Burgers 方程 $u_t = \nu u_{xx} - \frac{1}{2}(u^2)_x$，将 $(u, u^2)$ 作为双通道输入后，半隐式谱一步传播子恰好对应频域二元线性组合 $R(k) = \bigl(\frac{1}{1+\Delta t\,\nu k^2},\ \frac{-\mathrm{i}k\Delta t/2}{1+\Delta t\,\nu k^2}\bigr)$，当 $u$ 的带宽至多为 $k_{\max}/2$ 时，两通道均带限于截断范围内，可在 $N>2k_{\max}$ 的网格上精确复现这个离散时间步。




**表 17.1：深度学习与科学机器学习核心理论范式对比**


| 范式 | 核心数学机理 | 关键尺度 / 理论保证 | 主要局限 |
| --- | --- | --- | --- |
| 逼近与深度分离 | Hahn–Banach + 锯齿复合 | $C(K)$ 稠密；深度指数省宽 | 仅刻画表达存在性，非优化保证 |
| NTK / $\mu$P | 核冻结 vs Wasserstein 流 | $m^{-1/2}$ 惰性；$\mu$P 允许常阶更新 | 惰性区失特征学习；有限宽分析难 |
| 插值 / EoS / 标度 | 隐式偏置、$S\approx 2/\eta$、谱衰减 | 双下降；等指数时 $N^*,D^*\propto C^{1/2}$ | 无岭 $p/n\to 1$ 发散；Adam 需稳健 $\beta_2$ |
| Transformer / GNN | 核粒子流、ICL 隐式 GD、WL | 纯注意力局部 $3^L$ 坍缩；GIN $= 1$-WL | $O(T^2)$ 注意力；高阶 $k$-WL 状态数 $O(\|V\|^k)$ |
| PINN / FNO | 配点残差 + 频域谱卷积 | $\\|e'\\|_{L^2}\lesssim\\|r_h\\|+Mh$；跨分辨率 | 高频谱偏置；FNO 受截断与混叠影响 |

## 17.4 数值实验：双下降尖峰、有限宽 NTK 漂移与迷你 FNO 跨分辨率泛化

本节用纯 Python（NumPy 与 SciPy，固定随机种子）完成三组数值验证实验：

1. **随机特征回归双下降峰与岭正则消除**：固定样本数 $n=40$，扫描随机 ReLU 特征数 $p\in\{12, 34, 40, 48, 120\}$，实测无岭最小范数解（`lstsq`）在插值阈值 $p=n=40$ 处的风险峰值与过参数区二次下降，并验证岭正则 $\lambda=0.15$ 消除该峰值；
2. **有限宽 MLP 的 NTK 相对漂移监测**：在 NTK 标度 $m^{-1/2}$ 下对两层 `tanh` 网络扫描宽度 $m\in\{16, 64, 256, 1024\}$，追踪180 步离散梯度下降前后经验 NTK 的相对 Frobenius 漂移 $\|K_T-K_0\|_F/\|K_0\|_F$，与定理 17.4 的连续时间核冻结趋势作对照；
3. **纯 NumPy 一维迷你 FNO 学习周期黏性 Burgers 解算子与跨分辨率泛化**：构造含非负频域截断模态权重（$0\le k\le 6$，共 $7$ 个模态）的双通道迷你 FNO，在 $N=32$ 低分辨率网格上学习周期黏性 Burgers 方程半隐式谱一步演化算子 $u\mapsto (I - \Delta t\,\nu\partial_{xx})^{-1}\bigl(u - \frac{\Delta t}{2}(u^2)_x\bigr)$，随后不加修改地将同一频域参数直接应用于 $N=64$ 与 $N=128$ 高分辨率网格检验零样本跨分辨率泛化精度。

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

# 仅在 N=32 上拟合前 kmax=7 个非负频域模态 (k=0..6) 的两通道复权重 R(k)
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

三组实验定量印证了本章的核心数学结构：(1) 在随机 ReLU 特征回归（$n=40$）中，无岭最小范数估计的中位测试误差由 $p=12$ 时的 $0.092$ 攀升至 $p=n=40$ 处的峰值 $9.357$（超过 $100$ 倍），进入过参数区 $p=120$ 后回落至 $0.141$，而岭正则 $\lambda=0.15$ 令误差全程平缓保持于 $0.063\text{--}0.077$，消除了该尖峰；(2) 在 NTK 标度的两层网络上，随宽度由 $m=16$ 增至 $64,256,1024$，经验 NTK 相对漂移由 $0.1420$ 降至 $0.0372,\,0.0059$ 与 $0.0024$，与定理 17.4 的无限宽核冻结趋势相符；(3) 仅在低分辨率 $N=32$ 网格上拟合前 $7$ 个非负频域模态（$0\le k\le 6$）的迷你 FNO，零样本迁移至 $N=64$ 与 $N=128$ 网格后，相对 $L^2$ 算子预测误差均保持在 $6\times 10^{-16}$ 机器精度，这里 $u$ 只含前三阶频率，$u^2$ 至多六阶，训练与测试都没有超出保留的频带。实验验证了这一带限输入族上一步谱格式的跨网格复现，未检验新高频输入或多步演化。

> [!NOTE] 多维视角与全书终章贯通：从范畴公理到高维计算与智能理论
> 至此，本卷各章以及全套《超级数学》的理论脉络相互衔接：
>
> 1. **线代、谱论与随机矩阵接口**：定理 17.9 的最小范数隐式偏置直接建基于第 2 章奇异值分解；定理 17.10 的双下降发散峰与良性过拟合尾部有效秩，则与卷七第 4 章随机矩阵极端奇异值集中理论密切相关。
> 2. **最优传输、优化与统计学习接口**：命题 17.6 与定义 17.16 将宽神经网络的特征学习与特定对称球面注意力演化统一还原为第 16 章的 Wasserstein 梯度流；定理 17.9、命题 17.11 与神经标度律（命题 17.15）则与卷七第 6 章非参数 Sobolev 速率及过参数化一致收敛失效深度呼应。
> 3. **图论、PDE 与科学计算接口**：MPNN 的 $1$-WL/$k$-WL 表达能力层次直接衔接卷九图论与计算复杂性；PINN 稳定性误差分解对接第 9 章有限元与伴随法，FNO 谱卷积层则把第 6 章快速 Fourier 变换升级为无限维函数空间上的可学习积分算子，与卷一至卷九的范畴对偶、实复分析、代数结构、微分几何和计算复杂度共同构筑起当代数学的统一图景。

## 本章习题

1. **17.1** **[基础]**  证明对任意光滑参数化模型，经验神经切线核矩阵 $K_\theta = J_\theta J_\theta^T$ 恒对称半正定；再设在梯度流 $\dot{r}=-K_0 r$ 中固定对称正定核 $K_0$ 有特征值 $\lambda_1=10,\,\lambda_2=1$，比较残差在两个本征方向上衰减至初始幅值 $1\%$ 所需时间的比值，并联系 PINN 的谱偏置现象加以解释。
2. **17.2** **[基础]**  推广定理 17.9(1) 至非零初始化 $w^{(0)}\neq 0$：证明对欠定线性系统 $Xw=y$（$y\in\operatorname{range}(X)$），满足 $0<\eta<2/\|X\|_2^2$ 的梯度下降收敛至距离初值最近的插值解 $w^\infty = \operatorname*{arg\,min}_{Xw=y}\|w - w^{(0)}\|_2$，并写出 $w^\infty$ 关于 $w^{(0)}$ 的显式投影表达式。
3. **17.3** **[进阶]**  考察单隐藏单元 ReLU 网络 $f_{a,b}(x) = a\max(0, bx)$ 在单训练点 $(x,y)=(2,1)$ 上最小化平方损失 $\frac{1}{2}(f_{a,b}(2)-1)^2$。设初始点满足 $b>0$ 且同步更新一步 $a_+=a-2\eta b r,\, b_+=b-2\eta a r$（$r=f_{a,b}(2)-1$，假设 $b_+>0$）。推导输出精确一步增量公式 $f_{a_+,b_+}(2) - f_{a,b}(2) = -\eta K r + 8\eta^2 a b r^2$（其中 $K=4(a^2+b^2)$ 为单点 NTK），并定量比较初值 $(1,1)$ 与 $(1/4,4)$ 在 $\eta=0.05$ 下的步后损失。
4. **17.4** **[进阶]**  设设计矩阵 $X\in{\mathbb{R}}^{n\times p}$ 固定，观测 $y=X\theta^*+\xi$（$\mathbb{E}[\xi]=0,\,\operatorname{Cov}(\xi)=\sigma^2 I_n$），最小范数最小二乘解为 $\widehat\theta = X^\dagger y$。记薄奇异值分解 $X=U\Sigma V^T$（正奇异值 $\sigma_j>0$），证明在独立零均值、协方差为 $C\succeq 0$ 的新输入 $x_{\mathrm{new}}$ 上，噪声引起的条件预测方差为 $\sigma^2\sum_j \frac{v_j^T C v_j}{\sigma_j^2}$；再构造 $2\times 2$ 对角例子 $X=\operatorname{diag}(1,\varepsilon)$（$\varepsilon\ll 1$）说明测试协方差 $C=\operatorname{diag}(1,\varepsilon^2)$ 如何完全抑制极小奇异值 $\varepsilon$ 带来的方差发散。
5. **17.5** **[挑战]**  设 $x_i\in{\mathbb{R}}^d,\,y_i\in\{\pm 1\}$（$i=1,\dots,n$）线性可分，定义指数损失 $F(w) \coloneqq \sum_{i=1}^n e^{-y_i x_i^T w}$ 与其对数变体 $G(w) \coloneqq \log\bigl(\frac{1}{n}F(w)\bigr)$。证明：虽然两者梯度流 $\dot{w}=-\nabla F(w)$ 与 $\dot{\tilde{w}}=-\nabla G(\tilde{w})$ 的时间参数化速率不同，但在同一初值 $w(0)=\tilde{w}(0)$ 下，两者在参数空间中走过*完全相同的几何轨迹*，从而原生指数损失梯度流同样收敛至最大间隔方向 $u^*$，且在原时间尺度下满足速率界 $\|w(t)\|_2 = \Theta(\log t)$。
6. **17.6** **[编程]**  编写自包含 Python 程序，实证两项核心现象：（a）在无信号标准高斯设计 $n=40$ 上，扫描 $p\in\{10, 30, 36, 44, 60, 120\}$，用 $250$ 次 Monte Carlo 重复检验伪逆估计 $\widehat\theta=X^\dagger y$ 在欠参数普通最小二乘区 $p<n-1$ 与过参数最小范数插值区 $p>n+1$ 的经验期望风险，并与定理 17.10 精确公式 $\frac{p}{n-p-1}$ 及 $\frac{n}{p-n-1}$ 对比；（b）对线性可分二维分类数据集分别运行固定步长逻辑损失梯度下降（$5000$ 步）、指数损失梯度下降（$5000$ 步）与对数指数损失梯度下降（$300$ 步），验证三者的归一化权重方向均收敛至由 `scipy.optimize.minimize` 求得的精确硬间隔 SVM 单位方向 $u^*$，对比逻辑/指数损失的对数范数增长与对数指数损失的线性范数增长，并检验离散步长与有限 $w$ 下不同轨迹如何偏离题17.5 中的连续时间流同轨性。
