# 第 13 章 Schramm–Loewner 演化（SLE）、高斯自由场（GFF）与 Liouville 量子引力

> [!TIP] 以共形随机曲线与对数关联随机分布刻画二维临界几何
> 本章将复分析共形映射（卷三·第 7 章）与随机分析（第 3 章）合铸为 21 世纪概率论最璀璨的二维临界理论：证明 Schramm 分类定理推出 $\mathrm{SLE}_\kappa$ 家族、建立 Rohde–Schramm 曲线存在性与三段相图，以 Berestycki–Powell 讲义为主线展开二维高斯自由场（GFF）及与 $\mathrm{SLE}_4$ 等高线的精确耦合，最后深入 Gaussian Multiplicative Chaos（GMC）与 Liouville 量子引力（LQG）/KPZ 维数关系。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 13.1 Loewner 微分方程与 $\mathrm{SLE}_\kappa$ 相图

- TODO：弦向与径向 Loewner 映射 $g_t'(z)$ 微分方程 $\partial_t g_t(z) = \frac{2}{g_t(z) - W_t}$；Schramm 原理（域 Markov 性 + 共形不变性 $\implies W_t = \sqrt{\kappa} B_t$）。
- TODO：Rohde–Schramm 定理（几乎必然由连续曲线生成，用 GFF/Hölder 估计证法）；$\mathrm{SLE}_\kappa$ 三相图（$\kappa\le 4$ 简单曲线、$4<\kappa<8$ 自交不自穿、$\kappa\ge 8$ 空间填充）与 Beffara Hausdorff 维数 $\min(1+\kappa/8, 2)$。
- TODO：标志性模型字典：$\kappa=2$ LERW、$\kappa=8/3$ 自避游走（限制性质）、$\kappa=3$ Ising 边界、$\kappa=4$ GFF 等高线、$\kappa=6$ 渗流边界（局部性，回调第 12 章）、$\kappa=8$ 均匀生成树 Peano 曲线；Lawler–Schramm–Werner 证明布朗运动外边界维数 $4/3$。

## 13.2 二维高斯自由场（GFF）与局部集耦合

- TODO：Dirichlet 内积 $(f, g)_\nabla = \frac{1}{2\pi}\int \nabla f\cdot\nabla g$、Sobolev 空间 $H_0^1(D)$ 与负阶随机分布构造（对数发散 Green 核 $G_D(x,y) \sim -\ln|x-y|$）。
- TODO：共形不变性、空间/域 Markov 性与圆平均过程（恰好是一维布朗运动！）。
- TODO：Schramm–Sheffield 等高线定理（$\mathrm{SLE}_4$ 与 GFF 边界 $\pm\lambda$ 耦合）及 Miller–Sheffield 虚几何（Imaginary Geometry：流线 $e^{ih/\chi}$ 统一所有 $\mathrm{SLE}_\kappa$）。

## 13.3 Liouville 量子引力（LQG）与随机平面地图

- TODO：Kahane Gaussian Multiplicative Chaos（GMC）临界/亚临界测度 $\mu_\gamma(\mathrm{d} z) = \lim_\varepsilon \varepsilon^{\gamma^2/2} e^{\gamma h_\varepsilon(z)}\,\mathrm{d} z$（$\gamma \in (0, 2)$）及共形坐标变换律（中心荷 $Q = 2/\gamma + \gamma/2$）。
- TODO：KPZ 缩放关系（量子维数 vs 欧氏维数）、Duplantier–Miller–Sheffield 配对树（Mating-of-Trees）与布朗地图（$\gamma = \sqrt{8/3}$）的 LQG 等价定理鸟瞰。

## 13.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 用离散逆狭缝共形映射迭代 $f_k(z) = \sqrt{(z - \Delta W)^2 - 4\Delta t} + \Delta W$ 实时绘制 $\mathrm{SLE}_\kappa$（$\kappa = 2, 8/3, 4, 6$）典型样本路径并估计盒维数对照 $1 + \kappa/8$；(b) 在 $128\times 128$ 网格用离散 Dirichlet Laplacian（FFT 正弦变换）精确采样 2D GFF 并计算其圆平均协方差与 GMC $\gamma$-厚点质量分布。
- TODO（习题，对应 `_sol_13.tex`）：(1) 易：解驱动常数 $W_t \equiv 0$ 与线性漂移 $W_t = c t$ 的 Loewner 方程显式轨迹；(2) 易：验证 $\mathrm{SLE}_\kappa$ 满足布朗缩放不变性（$g_{\lambda^2 t}(\lambda z)/\lambda$）；(3) 中：验证二维 GFF 的圆平均过程 $h_\varepsilon(z)$ 对 $t = -\ln\varepsilon$ 是标准布朗运动（Green 核计算）；(4) 中：用 It\^o 公式验证 $\mathrm{SLE}_\kappa$ 局域性 Martingale 条件推出唯一值 $\kappa = 6$（与渗流对应）；(5) 难：证明 $\gamma$-GMC 在 $\gamma < 2$ 时厚点 $T_\gamma = \{z : h_\varepsilon(z)/\ln(1/\varepsilon) \to \gamma\}$ 的 Hausdorff 维数为 $2 - \gamma^2/2$（启发+二阶矩核心）；(6) 编：计算 $\kappa = 8/3$ 样本在上半平面撞击小凸起弧段的限制性概率误差。
