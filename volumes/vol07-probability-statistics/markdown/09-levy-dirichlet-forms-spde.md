# 第 9 章 Lévy 过程、Dirichlet 型与奇异 SPDE 正则性结构

> [!TIP] 融合跳跃扩散、对称能量型与非经典重正化随机偏微分方程
> 本章将第 1、3 章的 Lévy 基础与粗糙路径进一步推向现代随机分析深水区：完整推导 Lévy–It\^o 路径分解与涨落理论（Wiener–Hopf），建立 Beurling–Deny Dirichlet 型与非局部热核估计，并以 Hairer 正则性结构与 Gubinelli–Imkeller–Perkowski 仿控制微积分为蓝本勾勒奇异 SPDE（KPZ 与 $\Phi^4_3$）的重正化机制（衔接卷八·第 14 章）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 9.1 Lévy–It\^o 分解、涨落理论与稳定过程

- TODO：无限可分分布、Lévy 测度积条件 $\int(1\wedge x^2)\nu(\mathrm{d} x)<\infty$、Lévy–Khintchine 指数与 Lévy–It\^o 三分量分解（确定漂移 + 布朗 + 补偿跳跃鞅，完整主干）。
- TODO：下属过程（Subordinators）、Wiener–Hopf 因子分解（上确界与首达时规律）、谱负 Lévy 过程与 $\alpha$-稳定过程（$\alpha\in(0,2)$）自相似标度。

## 9.2 Dirichlet 型、Beurling–Deny 分解与热核估计

- TODO：闭对称 Markov 型 $(\mathcal{E}, \mathcal{F})$、对应自伴生成元与半群（回调卷三·第 12、16 章）；Beurling–Deny 局部/跳跃/杀灭三分分解。
- TODO：容量、拟连续修正、Fukushima 半鞅分解（超越 It\^o！），以及散度型椭圆算子 Aronson 高斯热核界与 $\alpha$-稳定跳跃核重尾双边界。

## 9.3 奇异 SPDE、Wick 重正化与正则性结构

- TODO：线性随机热方程（SHE）正则性标度（$d=1$ 连续，$d\ge 2$ 分布！）与 $\Phi^4_2, \Phi^4_3$, KPZ 非线性项病态乘积障碍；亚临界性（Subcriticality）幂次计数。
- TODO：Da Prato–Debussche 技巧完整解 $\Phi^4_2$（Wick 抵消项 $-\infty\cdot u$）；Hairer 正则性结构三元组 $(A, T, G)$、重构定理（Reconstruction Theorem）、Model 重正化群（BPHZ 回调卷八·第 14 章）与 $\Phi^4_3$ 局部适定性鸟瞰。

## 9.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) Chambers–Mallows–Stuck 算法模拟对称 $\alpha$-稳定 Lévy 过程（$\alpha=1.0, 1.5, 2.0$）对比首达时密度与重尾；(b) 求解 1D 随机热方程与 2D 截断 $\Phi^4_2$ 格点 Langevin 方程，可视化 Wick 抵消常数 $C_N \sim \ln N$ 对消除网格依赖性的决定作用。
- TODO（习题，对应 `_sol_09.tex`）：(1) 易：验证 Cauchy 过程（$\alpha=1$）恰为独立布朗运动时间变换 $B_{\tau_t}$（$\tau_t$ 为 $1/2$-稳定下属过程）；(2) 易：计算 Lévy–Khintchine 指数在泊松/复合泊松/Gamma 过程下的显式形式；(3) 中：验证分数 Laplacian $-(-\Delta)^{\alpha/2}$ 对应纯跳跃 Dirichlet 型 $\iint \frac{(u(x)-u(y))^2}{|x-y|^{d+\alpha}}\,\mathrm{d} x\mathrm{d} y$；(4) 中：计算 2D 高斯自由场截断方差 $\mathbb{E}[X_N(0)^2] = \Theta(\ln N)$ 说明为何 $:\!X_N^2\!:$ 须减去发散常数；(5) 难：证明亚临界条件对 1D KPZ 方程（空间白噪声）成立而 2D KPZ 处于临界；(6) 编：数值核验 $1/2$-稳定下属过程首达时间分布与 Lévy 分布密度一致。
